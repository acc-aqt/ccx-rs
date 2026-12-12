//! `.dat` writer reproducing ccx's Fortran-formatted output (printout.f, printoutnode.f,
//! printoutint.f, printoutface.f).

use std::fmt::Write as _;

use crate::analysis::{self, ContactElementResult, IntegrationPointResult, StepResult};
use crate::elements::{self, composite};
use crate::material::{self, cross, dot};
use crate::model::{
    ContactOutput, ContactPair, ContactPrint, ElementOutput, ElementPrint, Model, NodeOutput,
    NodePrint, PrintRequest, SectionPrint, Step, Totals, to_local,
};
use crate::{contact, frd};

/// Appends the step header, which ccx writes before solving a step that has print requests
/// (calinput.f).
pub fn write_step_start(out: &mut String, step_number: usize, step: &Step) {
    if !step.prints.is_empty() {
        write_step_header(out, step_number);
    }
}

/// Appends one increment's print output at total time `time` (resultsprint.f). Writes nothing
/// for a step without print requests.
pub fn write_increment(
    out: &mut String,
    model: &Model,
    increment: usize,
    time: f64,
    step: &Step,
    result: &StepResult,
) {
    if step.prints.is_empty() {
        return;
    }
    writeln!(
        out,
        "\n                                INCREMENT {increment:>5}\n"
    )
    .unwrap();
    let mut sections = Vec::new();
    let mut contact_forces = Vec::new();
    for request in &step.prints {
        match request {
            PrintRequest::Node(request) => write_node_print(out, model, request, time, result),
            PrintRequest::Element(request) => {
                write_element_print(out, model, request, time, step, result);
            }
            PrintRequest::Section(section) => sections.push(section),
            PrintRequest::Contact(request) => match request.output {
                ContactOutput::Force { pair } => contact_forces.push(pair),
                _ => write_contact_print(out, model, request, time, result),
            },
        }
    }
    write_section_prints(out, model, &sections, time, result);
    // ccx resultsprint.f: the contact forces come last (printoutcontact.f).
    for pair in contact_forces {
        let elements = result.contact.iter().filter(|element| element.pair == pair);
        write_contact_forces(out, &model.contact_pairs[pair], time, elements);
    }
}

/// printoutcontact.f: the force the contact elements of a pair put on its slave surface. The
/// contact stresses of each element act on the area its slave integration point stands for:
/// the pressure against the master normal, the shear stresses along the two tangents of the
/// master face turned round.
fn write_contact_forces<'a>(
    out: &mut String,
    pair: &ContactPair,
    time: f64,
    elements: impl Iterator<Item = &'a ContactElementResult>,
) {
    let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
    let (mut centre, mut normal) = ([0.0; 3], [0.0; 3]);
    let mut area = 0.0;
    for element in elements {
        let [t1, t2] = contact::tangential_directions(element.normal);
        let df: [f64; 3] = std::array::from_fn(|i| {
            (element.pressure * element.normal[i]
                - element.shear[0] * t1[i]
                - element.shear[1] * t2[i])
                * element.area
        });
        let dm = cross(element.position, df);
        for i in 0..3 {
            force[i] += df[i];
            moment[i] += dm[i];
            centre[i] += element.position[i] * element.area;
            normal[i] -= element.normal[i] * element.area;
        }
        area += element.area;
    }
    let centre = centre.map(|c| c / area);
    let normal = normal.map(|n| n / area);
    let about_centre = cross(centre, force);
    let centre_moment: [f64; 3] = std::array::from_fn(|i| moment[i] - about_centre[i]);
    let normal_force = dot(force, normal);
    let shear = norm(std::array::from_fn(|i| force[i] - normal_force * normal[i]));
    let row = |values: &[f64]| format!("  {}", e13_6_columns(values));
    let [f1, f2, f3] = force;
    let [m1, m2, m3] = moment;
    let [c1, c2, c3] = centre;
    let [n1, n2, n3] = normal;
    writeln!(
        out,
        "\n\n statistics for slave set {}, master set {} and time {}\n",
        pair.slave,
        pair.master,
        e14_7(time)
    )
    .unwrap();
    writeln!(
        out,
        "   total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)\n"
    )
    .unwrap();
    writeln!(out, "{}\n", row(&[f1, f2, f3, m1, m2, m3])).unwrap();
    writeln!(out, "   center of gravity and mean normal\n").unwrap();
    writeln!(out, "{}\n", row(&[c1, c2, c3, n1, n2, n3])).unwrap();
    writeln!(out, "   moment about the center of gravity(mx,my,mz)\n").unwrap();
    writeln!(out, "{}\n", row(&centre_moment)).unwrap();
    writeln!(
        out,
        "   area,  normal force (+ = tension) and shear force (size)\n"
    )
    .unwrap();
    writeln!(out, "{}", row(&[area, normal_force, shear])).unwrap();
}

/// printoutface.f: the section prints after all node and element prints, from the nodal
/// stresses (extrapolated and averaged as in the .frd).
fn write_section_prints(
    out: &mut String,
    model: &Model,
    sections: &[&SectionPrint],
    time: f64,
    result: &StepResult,
) {
    if sections.is_empty() {
        return;
    }
    let stress = frd::nodal_average(model, result, |p| p.stress);
    for section in sections {
        let s = SurfaceStatistics::integrate(model, &model.surfaces[&section.surface], &stress);
        write_surface_statistics(out, &section.surface, time, &s);
    }
}

/// Totals over a surface (printoutface.f): force and moment about the origin of the
/// traction `stress · n`, area, centre of gravity and mean normal.
struct SurfaceStatistics {
    force: [f64; 3],
    moment: [f64; 3],
    area: f64,
    centre: [f64; 3],
    normal: [f64; 3],
}

impl SurfaceStatistics {
    fn integrate(model: &Model, faces: &[(usize, usize)], stress: &[[f64; 6]]) -> Self {
        let mut s = SurfaceStatistics {
            force: [0.0; 3],
            moment: [0.0; 3],
            area: 0.0,
            centre: [0.0; 3],
            normal: [0.0; 3],
        };
        for &(id, face) in faces {
            let element = &model.elements[model.element_index[&id]];
            let coords = analysis::element_coords(model, element);
            let (face_nodes, samples) = elements::face_samples(element.kind, &coords, face);
            for sample in samples {
                let mut t = [0.0; 6];
                for (n_a, &local) in sample.shape.iter().zip(face_nodes) {
                    for (t_k, s_k) in t.iter_mut().zip(stress[element.nodes[local]]) {
                        *t_k += n_a * s_k;
                    }
                }
                let [xx, yy, zz, xy, xz, yz] = t;
                let tensor = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
                let n = sample.normal;
                let w = sample.weight;
                let df: [f64; 3] = std::array::from_fn(|i| dot(tensor[i], n) * w);
                let x = sample.position;
                let dm = cross(x, df);
                let size = norm(n);
                for i in 0..3 {
                    s.force[i] += df[i];
                    s.moment[i] += dm[i];
                    s.centre[i] += x[i] * size * w;
                    s.normal[i] += n[i] * w;
                }
                s.area += size * w;
            }
        }
        for i in 0..3 {
            s.centre[i] /= s.area;
            s.normal[i] /= s.area;
        }
        s
    }
}

fn write_surface_statistics(out: &mut String, surface: &str, time: f64, s: &SurfaceStatistics) {
    let row = |values: &[f64]| format!("  {}", e13_6_columns(values));
    let [f, n] = [s.force, s.normal];
    let cg_moment = cross(s.centre, f);
    let moment: [f64; 3] = std::array::from_fn(|i| s.moment[i] - cg_moment[i]);
    let normal_force = dot(f, n);
    let shear = norm(std::array::from_fn(|i| f[i] - normal_force * n[i]));
    let torque = dot(moment, n);
    let bending = norm(std::array::from_fn(|i| moment[i] - torque * n[i]));
    let [f1, f2, f3] = f;
    let [m1, m2, m3] = s.moment;
    let [c1, c2, c3] = s.centre;
    let [n1, n2, n3] = n;
    writeln!(
        out,
        "\n\n\n statistics for surface set {surface} and time {}\n",
        e14_7(time)
    )
    .unwrap();
    writeln!(
        out,
        "   total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)\n"
    )
    .unwrap();
    writeln!(out, "{}\n", row(&[f1, f2, f3, m1, m2, m3])).unwrap();
    writeln!(out, "   center of gravity and mean normal\n").unwrap();
    writeln!(out, "{}\n", row(&[c1, c2, c3, n1, n2, n3])).unwrap();
    writeln!(out, "   moment about the center of gravity(mx,my,mz)\n").unwrap();
    writeln!(out, "{}\n", row(&moment)).unwrap();
    writeln!(out, "   area, normal force (+ = tension), shear force (size), torque and bending moment (size)\n").unwrap();
    writeln!(
        out,
        "{}",
        row(&[s.area, normal_force, shear, torque, bending])
    )
    .unwrap();
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Appends what ccx writes for a `*NO ANALYSIS` step: the step header if the step has print
/// requests (calinput.f), but no increment and no print output.
pub fn write_no_analysis_step(out: &mut String, step_number: usize, step: &Step) {
    write_step_start(out, step_number, step);
}

fn write_step_header(out: &mut String, step_number: usize) {
    writeln!(out, "\n                        S T E P {step_number:>7}\n").unwrap();
}

fn write_element_print(
    out: &mut String,
    model: &Model,
    request: &ElementPrint,
    time: f64,
    step: &Step,
    result: &StepResult,
) {
    match request.output {
        ElementOutput::InternalEnergy => {
            let titles = ["internal energy (element, energy)", "total internal energy"];
            let values = &result.element_energies;
            return write_element_totals(out, model, request, time, titles, values);
        }
        ElementOutput::Volume => {
            let titles = ["volume (element, volume)", "total volume"];
            let values = &result.element_volumes;
            return write_element_totals(out, model, request, time, titles, values);
        }
        _ => {}
    }
    let title = match request.output {
        ElementOutput::Stress => "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)",
        ElementOutput::Strain => "strains (elem, integ.pnt.,exx,eyy,ezz,exy,exz,eyz)",
        // ccx's format has no blank before `for set` here (printout.f).
        ElementOutput::EquivalentPlasticStrain => "equivalent plastic strain (elem, integ.pnt.,pe)",
        ElementOutput::StateVariables => "internal state variables (elem, integ.pnt.,values)",
        ElementOutput::Coordinates => "global coordinates (elem, integ.pnt.,x,y,z)",
        ElementOutput::Centrifugal => "centrifugal force(element,omega square)",
        ElementOutput::EnergyDensity => "internal energy density (elem, integ.pnt.,energy)",
        ElementOutput::InternalEnergy | ElementOutput::Volume => unreachable!("written above"),
    };
    let blank = match request.output {
        ElementOutput::EquivalentPlasticStrain => "",
        _ => " ",
    };
    writeln!(
        out,
        "\n {title}{blank}for set {} and time {}\n",
        request.set,
        e14_7(time)
    )
    .unwrap();
    let ids = &model.element_sets[&request.set];
    match request.output {
        ElementOutput::Stress => {
            write_point_tensors(out, model, request, ids, result, |p| p.stress)
        }
        ElementOutput::Strain => {
            write_point_tensors(out, model, request, ids, result, |p| p.strain)
        }
        ElementOutput::EquivalentPlasticStrain => {
            write_point_scalars(out, model, ids, result, |p| p.equivalent_plastic_strain())
        }
        ElementOutput::EnergyDensity => write_point_scalars(out, model, ids, result, |p| p.energy),
        ElementOutput::StateVariables => write_state_variables(out, model, ids, result),
        ElementOutput::Coordinates => write_point_coordinates(out, model, ids),
        ElementOutput::Centrifugal => write_centrifugal_speeds(out, step, ids),
        ElementOutput::InternalEnergy | ElementOutput::Volume => unreachable!("written above"),
    }
}

/// printout.f, printoutelem.f: a value of each element of the set (ELSE, EVOL), `values`
/// in `Model::elements` order, unless TOTALS=ONLY, and with TOTALS=YES or ONLY their sum.
/// `titles` name the rows and the total.
fn write_element_totals(
    out: &mut String,
    model: &Model,
    request: &ElementPrint,
    time: f64,
    [rows_title, total_title]: [&str; 2],
    values: &[f64],
) {
    let set = &request.set;
    let time = e14_7(time);
    let rows = request.totals != Totals::Only;
    if rows {
        writeln!(out, "\n {rows_title} for set {set} and time {time}\n").unwrap();
    }
    let mut total = 0.0;
    for id in &model.element_sets[set] {
        let value = values[model.element_index[id]];
        total += value;
        if rows {
            writeln!(out, "{id:>10}{}", e13_6_columns(&[value])).unwrap();
        }
    }
    if request.totals != Totals::No {
        writeln!(out, "\n {total_title} for set {set} and time {time}\n").unwrap();
        writeln!(out, "      {}", e13_6_columns(&[total])).unwrap();
    }
}

/// printout.f, printoutelem.f: one row per contact element. With surface-to-surface contact
/// it is named by the element and the face of its slave face, so the rows of a face share
/// their ids; with node-to-surface contact by its slave node. CELS has a total as ELSE has;
/// with TOTALS=ONLY ccx prints nothing for CDIS and CSTR.
fn write_contact_print(
    out: &mut String,
    model: &Model,
    request: &ContactPrint,
    time: f64,
    result: &StepResult,
) {
    let time = e14_7(time);
    let (title, columns, values): (_, _, fn(&ContactElementResult) -> Vec<f64>) =
        match request.output {
            ContactOutput::Displacement => {
                ("relative contact displacement", "normal,tang1,tang2", |e| {
                    vec![e.clearance, e.slip[0], e.slip[1]]
                })
            }
            ContactOutput::Stress => ("contact stress", "press,tang1,tang2", |e| {
                vec![e.pressure, e.shear[0], e.shear[1]]
            }),
            ContactOutput::SpringEnergy => ("contact spring energy", "energy", |e| vec![e.energy]),
            ContactOutput::Force { .. } => unreachable!("written by write_contact_forces"),
        };
    let slave = if model.node_to_surface_contact() {
        "slave node"
    } else {
        "slave element+face"
    };
    if request.totals != Totals::Only {
        // ccx's format has no blank between `time` and the field.
        writeln!(
            out,
            "\n {title} ({slave},{columns}) for all contact elements and time{time}\n"
        )
        .unwrap();
        for element in &result.contact {
            let ids = match element.slave_node {
                Some(node) => format!("{node:>10}"),
                None => format!("{:>10} {:>10}", element.element, element.face),
            };
            writeln!(out, "{ids}{}", e13_6_columns(&values(element))).unwrap();
        }
    }
    if request.output == ContactOutput::SpringEnergy && request.totals != Totals::No {
        let total: f64 = result.contact.iter().map(|element| element.energy).sum();
        writeln!(out, "\n total contact spring energy for time {time}\n").unwrap();
        writeln!(out, "      {}", e13_6_columns(&[total])).unwrap();
    }
}

/// printoutint.f: one row per integration point, in the element's material axes unless
/// GLOBAL=YES, then marked with the orientation name as Fortran `1x,a20`.
fn write_point_tensors(
    out: &mut String,
    model: &Model,
    request: &ElementPrint,
    ids: &[usize],
    result: &StepResult,
    tensor: impl Fn(&IntegrationPointResult) -> [f64; 6],
) {
    for &id in ids {
        let element_index = model.element_index[&id];
        let layers = model.composite_layers(id);
        let points = &result.integration_points[element_index];
        for (index, point) in points.iter().enumerate() {
            let axes = match layers {
                [] => model.elements[element_index].orientation,
                layers => layers[index * layers.len() / points.len()].axes,
            };
            let orientation = axes.filter(|_| !request.global);
            let orientation = orientation.map(|index| &model.orientations[index]);
            let global = tensor(point);
            let (values, suffix) = match orientation {
                Some(o) => (
                    material::tensor_to_local(&global, &o.axes),
                    format!(" {:<20.20}", o.name),
                ),
                None => (global, String::new()),
            };
            writeln!(
                out,
                "{id:>10} {:>3}{}{suffix}",
                index + 1,
                e13_6_columns(&values)
            )
            .unwrap();
        }
    }
}

/// printoutint.f: one value of each integration point (PEEQ, ENER).
fn write_point_scalars(
    out: &mut String,
    model: &Model,
    ids: &[usize],
    result: &StepResult,
    scalar: impl Fn(&IntegrationPointResult) -> f64,
) {
    for &id in ids {
        let points = &result.integration_points[model.element_index[&id]];
        for (index, point) in points.iter().enumerate() {
            let value = scalar(point);
            writeln!(out, "{id:>10} {:>3}{}", index + 1, e13_6_columns(&[value])).unwrap();
        }
    }
}

/// printoutint.f: every state variable of the model for each integration point on one line,
/// zero where the law of the point keeps fewer.
fn write_state_variables(out: &mut String, model: &Model, ids: &[usize], result: &StepResult) {
    let count = material::state_variables(model);
    for &id in ids {
        let points = &result.integration_points[model.element_index[&id]];
        for (index, point) in points.iter().enumerate() {
            let values: Vec<f64> = (0..count).map(|i| point.state_variable(i)).collect();
            writeln!(out, "{id:>10} {:>3}{}", index + 1, e13_6_columns(&values)).unwrap();
        }
    }
}

/// printoutint.f: integration point coordinates, always global and never marked with an
/// orientation name.
fn write_point_coordinates(out: &mut String, model: &Model, ids: &[usize]) {
    for &id in ids {
        let element = &model.elements[model.element_index[&id]];
        let coords = analysis::element_coords(model, element);
        let points = match model.composite_layers(id) {
            [] => elements::integration_point_coordinates(element.kind, &coords),
            layers => {
                let thicknesses: Vec<f64> = layers.iter().map(|layer| layer.thickness).collect();
                composite::integration_point_coordinates(element.kind, &coords, &thicknesses)
            }
        };
        for (index, point) in points.iter().enumerate() {
            writeln!(out, "{id:>10} {:>3}{}", index + 1, e13_6_columns(point)).unwrap();
        }
    }
}

/// printoutelem.f: the amplitude-scaled speed squared of each element's CENTRIF load.
fn write_centrifugal_speeds(out: &mut String, step: &Step, ids: &[usize]) {
    for &id in ids {
        let speed_squared = step.centrifugal.get(&id).map_or(0.0, |c| c.speed_squared);
        writeln!(out, "{id:>10}{}", e13_6_columns(&[speed_squared])).unwrap();
    }
}

fn write_node_print(
    out: &mut String,
    model: &Model,
    request: &NodePrint,
    time: f64,
    result: &StepResult,
) {
    let nodes = &model.node_sets[&request.set];
    let time = e14_7(time);
    let (title, values) = match request.output {
        NodeOutput::Displacement => ("displacements (vx,vy,vz)", &result.displacements),
        NodeOutput::ReactionForce => ("forces (fx,fy,fz)", &result.forces),
    };
    let print_rows = request.output == NodeOutput::Displacement || request.totals != Totals::Only;
    if print_rows {
        writeln!(out, "\n {title} for set {} and time {time}\n", request.set).unwrap();
        for &node in nodes {
            // printoutnode.f: transformed nodes in local axes, marked `1x,a1` "L".
            let local = model.local_axes(node).filter(|_| !request.global);
            let (row, suffix) = match local {
                Some(axes) => (to_local(&axes, values[node]), " L"),
                None => (values[node], ""),
            };
            writeln!(out, "{node:>10}{}{suffix}", e13_6_columns(&row)).unwrap();
        }
    }
    if request.output == NodeOutput::ReactionForce && request.totals != Totals::No {
        let mut total = [0.0; 3];
        for &node in nodes {
            for (sum, value) in total.iter_mut().zip(values[node]) {
                *sum += value;
            }
        }
        writeln!(
            out,
            "\n total force (fx,fy,fz) for set {} and time {time}\n",
            request.set
        )
        .unwrap();
        writeln!(out, "      {}", e13_6_columns(&total)).unwrap();
    }
}

fn e13_6_columns(values: &[f64]) -> String {
    values.iter().map(|v| format!(" {}", e13_6(*v))).collect()
}

/// Fortran `1p,e13.6`: `-1.234567E-04`, right-aligned in 13 columns.
pub fn e13_6(value: f64) -> String {
    let text = format!("{value:.6E}");
    let (mantissa, exponent) = text.split_once('E').expect("exponent form");
    let exponent: i32 = exponent.parse().expect("integer exponent");
    format!(
        "{:>13}",
        format!("{mantissa}{}", fortran_exponent(exponent))
    )
}

/// Fortran `e14.7` (no scale factor): `0.1000000E+01`, right-aligned in 14 columns.
pub fn e14_7(value: f64) -> String {
    format!("{:>14}", fortran_e(value, 7))
}

/// Fortran `e` editing without scale factor and with `digits` decimals: `0.1000000E+01`.
pub fn fortran_e(value: f64, digits: usize) -> String {
    if value == 0.0 {
        return format!("0.{:0<digits$}E+00", "");
    }
    let text = format!("{:.*E}", digits - 1, value.abs());
    let (mantissa, exponent) = text.split_once('E').expect("exponent form");
    let exponent: i32 = exponent.parse::<i32>().expect("integer exponent") + 1;
    let digits = mantissa.replace('.', "");
    let sign = if value < 0.0 { "-" } else { "" };
    format!("{sign}0.{digits}{}", fortran_exponent(exponent))
}

/// gfortran drops the `E` when the exponent needs three digits.
fn fortran_exponent(exponent: i32) -> String {
    let sign = if exponent < 0 { '-' } else { '+' };
    if exponent.abs() > 99 {
        format!("{sign}{:03}", exponent.abs())
    } else {
        format!("E{sign}{:02}", exponent.abs())
    }
}
