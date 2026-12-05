//! `.dat` writer reproducing ccx's Fortran-formatted output (printout.f, printoutnode.f,
//! printoutint.f).

use std::fmt::Write as _;

use crate::analysis::{self, StepResult};
use crate::elements;
use crate::material;
use crate::model::{
    ElementOutput, ElementPrint, Model, NodeOutput, NodePrint, PrintRequest, Step, Totals, to_local,
};

/// Appends one step's print output. Writes nothing for a step without print requests.
pub fn write_step(
    out: &mut String,
    model: &Model,
    step_number: usize,
    time: f64,
    step: &Step,
    result: &StepResult,
) {
    if step.prints.is_empty() {
        return;
    }
    write_step_header(out, step_number);
    writeln!(
        out,
        "\n                                INCREMENT {:>5}\n",
        1
    )
    .unwrap();
    for request in &step.prints {
        match request {
            PrintRequest::Node(request) => write_node_print(out, model, request, time, result),
            PrintRequest::Element(request) => {
                write_element_print(out, model, request, time, result);
            }
        }
    }
}

/// Appends what ccx writes for a `*NO ANALYSIS` step: the step header if the step has print
/// requests (calinput.f), but no increment and no print output.
pub fn write_no_analysis_step(out: &mut String, step_number: usize, step: &Step) {
    if !step.prints.is_empty() {
        write_step_header(out, step_number);
    }
}

fn write_step_header(out: &mut String, step_number: usize) {
    writeln!(out, "\n                        S T E P {step_number:>7}\n").unwrap();
}

fn write_element_print(
    out: &mut String,
    model: &Model,
    request: &ElementPrint,
    time: f64,
    result: &StepResult,
) {
    let title = match request.output {
        ElementOutput::Stress => "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)",
        ElementOutput::Strain => "strains (elem, integ.pnt.,exx,eyy,ezz,exy,exz,eyz)",
        ElementOutput::Coordinates => "global coordinates (elem, integ.pnt.,x,y,z)",
    };
    writeln!(
        out,
        "\n {title} for set {} and time {}\n",
        request.set,
        e14_7(time)
    )
    .unwrap();
    for &id in &model.element_sets[&request.set] {
        let element_index = model.element_index[&id];
        let element = &model.elements[element_index];
        if request.output == ElementOutput::Coordinates {
            // printoutint.f: always global, never marked with an orientation name.
            let coords = analysis::element_coords(model, element);
            let points = elements::integration_point_coordinates(element.kind, &coords);
            for (index, point) in points.iter().enumerate() {
                writeln!(out, "{id:>10} {:>3}{}", index + 1, e13_6_columns(point)).unwrap();
            }
            continue;
        }
        let orientation = element
            .orientation
            .filter(|_| !request.global)
            .map(|index| &model.orientations[index]);
        for (index, point) in result.integration_points[element_index].iter().enumerate() {
            let global = match request.output {
                ElementOutput::Stress => &point.stress,
                ElementOutput::Strain => &point.strain,
                ElementOutput::Coordinates => unreachable!("written above"),
            };
            let (values, suffix) = match orientation {
                // printoutint.f: material axes, then the name as Fortran `1x,a20`.
                Some(o) => (
                    material::tensor_to_local(global, &o.axes),
                    format!(" {:<20.20}", o.name),
                ),
                None => (*global, String::new()),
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
    if value == 0.0 {
        return format!("{:>14}", "0.0000000E+00");
    }
    let text = format!("{:.6E}", value.abs());
    let (mantissa, exponent) = text.split_once('E').expect("exponent form");
    let exponent: i32 = exponent.parse::<i32>().expect("integer exponent") + 1;
    let digits = mantissa.replace('.', "");
    let sign = if value < 0.0 { "-" } else { "" };
    format!(
        "{:>14}",
        format!("{sign}0.{digits}{}", fortran_exponent(exponent))
    )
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
