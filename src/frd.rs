//! ASCII `.frd` writer reproducing ccx's output (frd.c, frdheader.c): header, node and
//! element blocks once, then per step one result block per requested field.

use std::borrow::Cow;
use std::fmt::Write as _;

use crate::analysis::{ContactElementResult, IntegrationPointResult, StepResult};
use crate::contact;
use crate::elements::{self, ElementType, Family, composite};
use crate::error_estimator;
use crate::expansion::{layered_solid_nodes, take_mean_over_thickness, take_section_forces};
use crate::material;
use crate::model::{CIRCLE_TO_WEDGE, Element, ElementId, Model, NodeId, Step, to_local};

/// The `.frd` file being built: header and mesh first, then per-step result blocks.
pub struct FrdWriter {
    out: String,
    /// Nodes connected to at least one element (ccx `inum != 0`); only these are written,
    /// except by [`FrdWriter::write_unconverged`].
    used_nodes: Vec<usize>,
    /// Number of result blocks written so far (ccx `icounter`).
    blocks: usize,
    /// Number of output events so far, over all steps (ccx `kode`), whether or not they wrote
    /// a block.
    kode: usize,
    /// Increment number within its step of the current output event (ccx `iinc`).
    increment: usize,
    /// The displacements of the last output event, which ccx holds in `vold` when it writes a
    /// linear step: the end of the step before. Kept for section forces only.
    previous_displacements: Vec<[f64; 3]>,
}

impl FrdWriter {
    pub fn new(model: &Model, heading: &[String]) -> Self {
        let mut used = vec![false; model.nodes.len()];
        for index in 0..model.elements.len() {
            if model.composite_layers(model.elements[index].id).is_empty() || !model.expanded_output
            {
                let (_, nodes) = file_element(model, index);
                for node in nodes {
                    used[node] = true;
                }
            }
            for (_, nodes) in layer_solids(model, index) {
                for node in nodes {
                    used[node] = true;
                }
            }
        }
        let used_nodes = (0..used.len()).filter(|&n| used[n]).collect();
        let mut writer = FrdWriter {
            out: String::new(),
            used_nodes,
            blocks: 0,
            kode: 0,
            increment: 0,
            previous_displacements: vec![[0.0; 3]; model.nodes.len()],
        };
        writer.write_header(model, heading);
        writer.write_nodes(model);
        writer.write_elements(model);
        writer
    }

    /// Appends the result blocks of one output event: increment `increment` of step
    /// `step_number`, at total time `time`.
    pub fn write_increment(
        &mut self,
        model: &Model,
        (step_number, increment): (usize, usize),
        time: f64,
        step: &Step,
        result: &StepResult,
    ) {
        self.kode += 1;
        self.increment = increment;
        let files = step.files;
        if files.displacement {
            let values = output_axes(model, &result.displacements, files.displacement_local);
            self.write_vector_block(step_number, time, "DISP", 'D', &values);
        }
        if files.stress {
            let mut stress = nodal_average(model, result, |p| p.stress);
            if model.section_forces {
                // ccx takes the end faces where `vold` puts them: in a nonlinear step at the
                // solution, in a linear one at the end of the step before (results.c).
                let geometry = if step.nonlinear() {
                    &result.displacements
                } else {
                    &self.previous_displacements
                };
                take_section_forces(model, geometry, &mut stress);
            }
            self.write_tensor_block(step_number, time, "STRESS", 'S', &stress);
        }
        if files.strain {
            let strain = nodal_average(model, result, |p| p.strain);
            self.write_tensor_block(step_number, time, "TOSTRAIN", 'E', &strain);
        }
        if files.reaction_force {
            let forces = file_forces(model, &result.forces);
            let values = output_axes(model, &forces, files.reaction_force_local);
            self.write_vector_block(step_number, time, "FORC", 'F', &values);
        }
        if files.equivalent_plastic_strain {
            let strain = nodal_average(model, result, |p| {
                [p.equivalent_plastic_strain(), 0.0, 0.0, 0.0, 0.0, 0.0]
            });
            let strain: Vec<f64> = strain.iter().map(|value| value[0]).collect();
            self.write_scalar_block(step_number, time, "PE", "PE", &strain);
        }
        if files.contact {
            if model.node_to_surface_contact() {
                self.write_contact_elements(step_number, time, &result.contact);
            } else {
                let values = contact::nodal_values(model, &result.contact);
                self.write_contact_block(step_number, time, &values);
            }
        }
        if files.state_variables {
            let components: Vec<Vec<f64>> = (0..material::state_variables(model))
                .map(|index| {
                    nodal_average(model, result, |p| {
                        [p.state_variable(index), 0.0, 0.0, 0.0, 0.0, 0.0]
                    })
                    .iter()
                    .map(|value| value[0])
                    .collect()
                })
                .collect();
            self.write_state_block(step_number, time, &components);
        }
        if files.stress_error {
            let error = error_estimator::stress_error(model, result);
            self.write_scalar_block(step_number, time, "ERROR", "STR(%)", &error);
        }
        if model.section_forces {
            self.previous_displacements
                .clone_from(&result.displacements);
        }
    }

    /// Appends ccx's output event for a run that stops without converging (storeresidual.f):
    /// the last iterate (DISP) and its residual forces (FORC) of increment `increment` of step
    /// `step_number`, at the total time the attempt aimed at, written for every node but the
    /// mode nodes of the elements, or in a deck with structural elements for the nodes of the
    /// other output events.
    /// The file is then left as [`FrdWriter::stop`] leaves it.
    pub fn write_unconverged(
        &mut self,
        model: &Model,
        (step_number, increment): (usize, usize),
        time: f64,
        displacements: &[[f64; 3]],
        residual: &[[f64; 3]],
    ) {
        self.kode += 1;
        self.increment = increment;
        if model.structural_elements.is_empty() {
            let mut written: Vec<bool> = model.nodes.iter().map(Option::is_some).collect();
            for &node in model.elements.iter().flat_map(Element::mode_nodes) {
                written[node] = false;
            }
            self.used_nodes = (0..written.len()).filter(|&n| written[n]).collect();
        }
        self.write_vector_block(step_number, time, "DISP", 'D', displacements);
        self.write_vector_block(
            step_number,
            time,
            "FORC",
            'F',
            &file_forces(model, residual),
        );
    }

    pub fn finish(mut self) -> String {
        self.out.push_str(" 9999\n");
        self.out
    }

    /// The file as ccx leaves it when it stops after a `*NO ANALYSIS` step
    /// (stopwithout201.f) or on an error: without the closing ` 9999`.
    pub fn stop(self) -> String {
        self.out
    }

    /// The file as ccx leaves it when a run stops on an error: like [`FrdWriter::stop`], or
    /// empty before the first output event, since ccx writes the header and mesh with it
    /// (frd.c).
    pub fn abort(self) -> String {
        if self.kode == 0 {
            String::new()
        } else {
            self.stop()
        }
    }

    /// `1C`, one `1U` line per `*HEADING` line, the `1U` metadata and `1UMAT` lines.
    fn write_header(&mut self, model: &Model, heading: &[String]) {
        let (date, clock) = date_and_time();
        let out = &mut self.out;
        writeln!(out, "    1C").unwrap();
        for line in heading {
            writeln!(out, "    1U{line:<66}").unwrap();
        }
        let user_line =
            |key: &str, value: &str| format!("    1U{:<66}", format!("{key:<18}{value}"));
        writeln!(out, "{}", user_line("USER", "")).unwrap();
        writeln!(out, "{}", user_line("DATE", &format!("{date:<20}"))).unwrap();
        writeln!(out, "{}", user_line("TIME", &clock)).unwrap();
        writeln!(out, "{}", user_line("HOST", "")).unwrap();
        writeln!(out, "{}", user_line("PGM", "CalculiX")).unwrap();
        let version = concat!("ccx-rs ", env!("CARGO_PKG_VERSION"));
        writeln!(out, "{}", user_line("VERSION", version)).unwrap();
        writeln!(out, "{}", user_line("COMPILETIME", "")).unwrap();
        writeln!(out, "{}", user_line("DIR", "")).unwrap();
        writeln!(out, "{}", user_line("DBN", "")).unwrap();
        // ccx stores a surface interaction as a material, after the materials.
        let materials = model.materials.iter().map(|material| &material.name);
        let interactions = model.surface_interactions.iter().map(|i| &i.name);
        for (index, name) in materials.chain(interactions).enumerate() {
            writeln!(out, "    1UMAT{:>5}{:<58}", index + 1, name).unwrap();
        }
    }

    fn write_nodes(&mut self, model: &Model) {
        let out = &mut self.out;
        writeln!(out, "    2C{:>30}{:>38}", self.used_nodes.len(), 1).unwrap();
        for &node in &self.used_nodes {
            let coords = model.node(node).expect("used node is defined");
            writeln!(out, " -1{node:>10}{}", e12_5_columns(&coords)).unwrap();
        }
        writeln!(out, " -3").unwrap();
    }

    /// Elements in ascending number, as ccx stores them by number. The solids of the layers of
    /// composite shells stand in place of these, with numbers from the highest one of the deck
    /// on; the header counts the shells.
    fn write_elements(&mut self, model: &Model) {
        let mut order: Vec<usize> = (0..model.elements.len()).collect();
        order.sort_by_key(|&index| model.elements[index].id);
        writeln!(self.out, "    3C{:>30}{:>38}", order.len(), 1).unwrap();
        let mut highest = order.last().map_or(0, |&index| model.elements[index].id);
        for index in order {
            let element = &model.elements[index];
            let layers = model.composite_layers(element.id);
            let first = element.material.expect("validated section");
            if layers.is_empty() {
                let (code, nodes) = file_element(model, index);
                self.write_element(element.id, code, first, &nodes);
            }
            for (layer, (code, nodes)) in layers.iter().zip(layer_solids(model, index)) {
                highest += 1;
                // frd.c: each solid of an S6 has the material of the lowest layer.
                let material = match element.kind {
                    ElementType::C3D15 => first,
                    _ => layer.material,
                };
                self.write_element(highest, code, material, &nodes);
            }
        }
        writeln!(self.out, " -3").unwrap();
    }

    /// One element, with the material of this index in the model.
    fn write_element(&mut self, id: ElementId, code: u8, material: usize, nodes: &[NodeId]) {
        let out = &mut self.out;
        writeln!(out, " -1{id:>10}{code:>5}{:>5}{:>5}", 0, material + 1).unwrap();
        for line in nodes.chunks(10) {
            write!(out, " -2").unwrap();
            for node in line {
                write!(out, "{node:>10}").unwrap();
            }
            writeln!(out).unwrap();
        }
    }

    /// `1PSTEP` and `100CL` lines (frdheader.c) for a block over all used nodes.
    fn write_block_header(&mut self, step_number: usize, time: f64) {
        let records = self.used_nodes.len();
        self.write_block_header_of(step_number, time, records);
    }

    /// The header of a block of `records` records.
    fn write_block_header_of(&mut self, step_number: usize, time: f64, records: usize) {
        self.blocks += 1;
        let out = &mut self.out;
        writeln!(
            out,
            "    1PSTEP{:>14}{:>12}{:>12}{:>12}{:10}",
            "", self.blocks, self.increment, step_number, ""
        )
        .unwrap();
        writeln!(
            out,
            "  100CL{:>5}{}{:>12}{:12}{:>10}{:>5}{:>12}",
            100 + self.kode,
            frd_time(time),
            records,
            "",
            0,
            self.kode,
            1
        )
        .unwrap();
    }

    /// DISP (`D1..D3`) or FORC (`F1..F3`) block.
    fn write_vector_block(
        &mut self,
        step_number: usize,
        time: f64,
        name: &str,
        prefix: char,
        values: &[[f64; 3]],
    ) {
        self.write_block_header(step_number, time);
        let out = &mut self.out;
        writeln!(out, " -4  {name:<8}{:>5}{:>5}", 4, 1).unwrap();
        for component in 1..=3 {
            writeln!(
                out,
                " -5  {:<8}{:>5}{:>5}{component:>5}{:>5}",
                format!("{prefix}{component}"),
                1,
                2,
                0
            )
            .unwrap();
        }
        writeln!(out, " -5  ALL         1    2    0    0    1ALL").unwrap();
        for &node in &self.used_nodes {
            writeln!(out, " -1{node:>10}{}", e12_5_columns(&values[node])).unwrap();
        }
        writeln!(out, " -3").unwrap();
    }

    /// STRESS (`SXX..SZX`) or TOSTRAIN (`EXX..EZX`) block; tensors are given in the
    /// internal order xx, yy, zz, xy, xz, yz and written as xx, yy, zz, xy, yz, zx.
    fn write_tensor_block(
        &mut self,
        step_number: usize,
        time: f64,
        name: &str,
        prefix: char,
        values: &[[f64; 6]],
    ) {
        const COMPONENTS: [(&str, u8, u8); 6] = [
            ("XX", 1, 1),
            ("YY", 2, 2),
            ("ZZ", 3, 3),
            ("XY", 1, 2),
            ("YZ", 2, 3),
            ("ZX", 3, 1),
        ];
        self.write_block_header(step_number, time);
        let out = &mut self.out;
        writeln!(out, " -4  {name:<8}{:>5}{:>5}", 6, 1).unwrap();
        for (label, i, j) in COMPONENTS {
            writeln!(
                out,
                " -5  {:<8}{:>5}{:>5}{i:>5}{j:>5}",
                format!("{prefix}{label}"),
                1,
                4
            )
            .unwrap();
        }
        for &node in &self.used_nodes {
            let v = values[node];
            writeln!(
                out,
                " -1{node:>10}{}",
                e12_5_columns(&[v[0], v[1], v[2], v[3], v[5], v[4]])
            )
            .unwrap();
        }
        writeln!(out, " -3").unwrap();
    }

    /// A block of one value per node: ERROR (`STR(%)`, the estimated stress error) or PE
    /// (`PE`, the equivalent plastic strain).
    fn write_scalar_block(
        &mut self,
        step_number: usize,
        time: f64,
        name: &str,
        component: &str,
        values: &[f64],
    ) {
        self.write_block_header(step_number, time);
        let out = &mut self.out;
        writeln!(out, " -4  {name:<8}{:>5}{:>5}", 1, 1).unwrap();
        writeln!(out, " -5  {component:<8}{:>5}{:>5}{:>5}{:>5}", 1, 1, 0, 0).unwrap();
        for &node in &self.used_nodes {
            writeln!(out, " -1{node:>10}{}", e12_5_columns(&[values[node]])).unwrap();
        }
        writeln!(out, " -3").unwrap();
    }

    /// CONTACT block: clearance, slips, pressure and shear stresses at the nodes.
    fn write_contact_block(&mut self, step_number: usize, time: f64, values: &[[f64; 6]]) {
        self.write_block_header(step_number, time);
        self.write_contact_components();
        let out = &mut self.out;
        for &node in &self.used_nodes {
            writeln!(out, " -1{node:>10}{}", e12_5_columns(&values[node])).unwrap();
        }
        writeln!(out, " -3").unwrap();
    }

    /// CONTACT block of node-to-surface contact (frd.c): one record per contact element,
    /// named by its slave node, from the last element to the first; slave nodes without a
    /// contact element and all other nodes have none.
    fn write_contact_elements(
        &mut self,
        step_number: usize,
        time: f64,
        elements: &[ContactElementResult],
    ) {
        self.write_block_header_of(step_number, time, elements.len());
        self.write_contact_components();
        let out = &mut self.out;
        for element in elements.iter().rev() {
            let node = element.slave_node.expect("node-to-surface contact");
            let [slip1, slip2] = element.slip;
            let [shear1, shear2] = element.shear;
            let values = [
                element.clearance,
                slip1,
                slip2,
                element.pressure,
                shear1,
                shear2,
            ];
            writeln!(out, " -1{node:>10}{}", e12_5_columns(&values)).unwrap();
        }
        writeln!(out, " -3").unwrap();
    }

    fn write_contact_components(&mut self) {
        let out = &mut self.out;
        writeln!(out, " -4  CONTACT     6    1").unwrap();
        for name in ["COPEN", "CSLIP1", "CSLIP2", "CPRESS", "CSHEAR1", "CSHEAR2"] {
            writeln!(out, " -5  {name:<8}    1    1    0    0").unwrap();
        }
    }

    /// SDV block (`SDV1..`): the state variables, one list of nodal values per variable. A
    /// node's values continue on ` -2` records after every six.
    fn write_state_block(&mut self, step_number: usize, time: f64, components: &[Vec<f64>]) {
        self.write_block_header(step_number, time);
        let out = &mut self.out;
        writeln!(out, " -4  SDV       {:>3}    1", components.len()).unwrap();
        for number in 1..=components.len() {
            writeln!(out, " -5  SDV{number:<3}      1    1    0    0").unwrap();
        }
        for &node in &self.used_nodes {
            let values: Vec<f64> = components.iter().map(|values| values[node]).collect();
            let mut record = format!(" -1{node:>10}");
            for line in values.chunks(6) {
                writeln!(out, "{record}{}", e12_5_columns(line)).unwrap();
                record = format!(" -2{:10}", "");
            }
        }
        writeln!(out, " -3").unwrap();
    }
}

/// The element with this index in the model as the file holds it: its `.frd` element type and
/// its nodes in the order of the `-2` lines. A structural element has its original nodes, or
/// with `OUTPUT=3D` those of its solid.
fn file_element(model: &Model, index: usize) -> (u8, Vec<NodeId>) {
    match model.structural_elements.get(&index) {
        Some(element) if !model.expanded_output => {
            let mut nodes = element.nodes.clone();
            if matches!(element.spec.family, Family::Truss | Family::Beam) {
                // The middle node of a T3D3, B32 or B32R element comes last (frd.c).
                nodes[1..].reverse();
            }
            (element.spec.frd_code, nodes)
        }
        _ => {
            let element = &model.elements[index];
            let spec = element.kind.spec();
            let nodes = spec.frd_node_order.iter().map(|&i| element.nodes[i]);
            (spec.frd_code, nodes.collect())
        }
    }
}

/// The solids of the layers of the element with this index in the model, as [`file_element`]
/// gives an element, from the bottom up; none unless it is a composite shell.
fn layer_solids(model: &Model, index: usize) -> Vec<(u8, Vec<NodeId>)> {
    let Some(shell) = model.structural_elements.get(&index) else {
        return Vec::new();
    };
    let spec = shell.spec.solid.spec();
    let solid = |number| {
        let nodes = layered_solid_nodes(shell.spec, &shell.layer_nodes(number));
        let nodes = spec.frd_node_order.iter().map(|&i| nodes[i]);
        (spec.frd_code, nodes.collect())
    };
    (0..shell.layers.len()).map(solid).collect()
}

/// The forces as written: in a deck with axisymmetric elements, shown on their original nodes,
/// those of the full circle (ccx frd.c).
fn file_forces<'a>(model: &Model, forces: &'a [[f64; 3]]) -> Cow<'a, [[f64; 3]]> {
    if model.expanded_output || !model.axisymmetric() {
        return Cow::Borrowed(forces);
    }
    let of_circle = |force: &[f64; 3]| force.map(|f| f * CIRCLE_TO_WEDGE);
    Cow::Owned(forces.iter().map(of_circle).collect())
}

/// Nodal vectors as written: global, or with `local` (`GLOBAL=NO`) transformed nodes in their
/// local axes (frdvector.c).
fn output_axes(model: &Model, values: &[[f64; 3]], local: bool) -> Vec<[f64; 3]> {
    values
        .iter()
        .enumerate()
        .map(
            |(node, &value)| match model.local_axes(node).filter(|_| local) {
                Some(axes) => to_local(&axes, value),
                None => value,
            },
        )
        .collect()
}

/// ccx extrapolate.f: each element extrapolates its integration-point values to its nodes;
/// those of a layer of a composite shell to the nodes of its solid, and none to the expanded
/// nodes; a node gets the plain mean over the elements containing it, and unless the output shows the
/// expanded nodes an original node of structural elements the mean of its expanded nodes over
/// the thickness. Indexed by node id.
pub(crate) fn nodal_average(
    model: &Model,
    result: &StepResult,
    pick: impl Fn(&IntegrationPointResult) -> [f64; 6],
) -> Vec<[f64; 6]> {
    let mut sums = vec![[0.0; 6]; model.nodes.len()];
    let mut counts = vec![0_u32; model.nodes.len()];
    let mut add = |nodes: &[NodeId], values: Vec<[f64; 6]>| {
        for (&node, value) in nodes.iter().zip(values) {
            for (sum, v) in sums[node].iter_mut().zip(value) {
                *sum += v;
            }
            counts[node] += 1;
        }
    };
    let elements = model.elements.iter().zip(&result.integration_points);
    for (index, (element, points)) in elements.enumerate() {
        let at_points: Vec<[f64; 6]> = points.iter().map(&pick).collect();
        match model.structural_elements.get(&index) {
            Some(shell) if !shell.layers.is_empty() => {
                let layers = at_points.chunks(points.len() / shell.layers.len());
                for (number, at_points) in layers.enumerate() {
                    let nodes = layered_solid_nodes(shell.spec, &shell.layer_nodes(number));
                    add(
                        &nodes,
                        composite::extrapolate_layer(element.kind, at_points),
                    );
                }
            }
            _ => {
                let values = elements::extrapolate_to_nodes(element.kind, &at_points);
                add(&element.nodes, values);
            }
        }
    }
    for (sum, &count) in sums.iter_mut().zip(&counts) {
        if count > 0 {
            for v in sum.iter_mut() {
                *v /= f64::from(count);
            }
        }
    }
    if !model.expanded_output {
        take_mean_over_thickness(model, &mut sums);
    }
    sums
}

/// frdheader.c: 10 significant digits for 1 <= time < 1e10, else `%12.5E`.
fn frd_time(time: f64) -> String {
    if time > 0.0 && (0.0..10.0).contains(&time.log10()) {
        let decimals = 10 - (time.log10().floor() as usize + 1);
        format!("{time:>12.decimals$}")
    } else {
        c_e12_5(time)
    }
}

fn e12_5_columns(values: &[f64]) -> String {
    values
        .iter()
        .map(|&v| c_e12_5(f64::from(v as f32)))
        .collect()
}

/// C `%12.5E`: ` 1.23457E-04`.
fn c_e12_5(value: f64) -> String {
    let text = format!("{value:.5E}");
    let (mantissa, exponent) = text.split_once('E').expect("exponent form");
    let exponent: i32 = exponent.parse().expect("integer exponent");
    let sign = if exponent < 0 { '-' } else { '+' };
    format!("{:>12}", format!("{mantissa}E{sign}{:02}", exponent.abs()))
}

/// Current UTC date as `dd.month.yyyy` and time as `hh:mm:ss` (ccx writes local time;
/// the values are informational only).
fn date_and_time() -> (String, String) {
    const MONTHS: [&str; 12] = [
        "january",
        "february",
        "march",
        "april",
        "may",
        "june",
        "july",
        "august",
        "september",
        "october",
        "november",
        "december",
    ];
    let seconds = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let (days, of_day) = (seconds / 86_400, seconds % 86_400);
    // Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
    let z = days as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let day_of_era = z - era * 146_097;
    let year_of_era =
        (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let mp = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = year_of_era + era * 400 + i64::from(month <= 2);
    (
        format!("{day:02}.{}.{year}", MONTHS[month as usize - 1]),
        format!(
            "{:02}:{:02}:{:02}",
            of_day / 3600,
            of_day % 3600 / 60,
            of_day % 60
        ),
    )
}
