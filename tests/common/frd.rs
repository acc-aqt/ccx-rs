//! Strict reader for ASCII ccx `.frd` files and the spec's accuracy gate.
//!
//! Every line that is not a numeric data row is kept verbatim, so `compare` checks the
//! record layout byte for byte (except run-dependent `1U` values such as DATE and TIME).
//! Numeric rows are parsed by fixed columns (`%3s%10d` + `%12.5E` fields).

use super::gate_tolerance;

#[derive(Debug, Clone, PartialEq)]
pub struct FrdFile {
    /// `1C` and `1U` lines.
    pub header: Vec<String>,
    /// The `2C` line.
    pub node_header: String,
    pub nodes: Vec<FrdRow>,
    /// The `3C` line and its `-1`/`-2` element records, verbatim.
    pub elements: Vec<String>,
    pub results: Vec<FrdResult>,
    /// False if the file stops without the ` 9999` end marker, as ccx leaves it after a
    /// `*NO ANALYSIS` step.
    pub ended: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FrdRow {
    pub node: usize,
    pub values: Vec<f64>,
}

/// One result block: `1PSTEP`, `100CL`, `-4`, `-5` lines and the nodal rows.
#[derive(Debug, Clone, PartialEq)]
pub struct FrdResult {
    pub step_line: String,
    pub cl_line: String,
    /// The `-4` line and the `-5` component lines, verbatim.
    pub definition: Vec<String>,
    pub rows: Vec<FrdRow>,
}

impl FrdResult {
    /// Field name from the `-4` line, e.g. `DISP`, `STRESS`, `ERROR`.
    pub fn name(&self) -> &str {
        self.definition[0][5..13].trim()
    }

    /// Step number from the `1PSTEP` line.
    pub fn step(&self) -> usize {
        self.step_line[48..60].trim().parse().expect("step number")
    }

    /// Increment number within the step from the `1PSTEP` line.
    pub fn increment(&self) -> usize {
        self.step_line[36..48]
            .trim()
            .parse()
            .expect("increment number")
    }

    /// The `100CL` line around its time field, which [`compare_increments`] holds to the gate.
    fn cl_line_without_time(&self) -> (&str, &str) {
        (&self.cl_line[..12], &self.cl_line[24..])
    }

    /// Step time from the `100CL` line.
    pub fn time(&self) -> f64 {
        self.cl_line[12..24].trim().parse().expect("time value")
    }
}

impl FrdFile {
    /// The block `name` of step `step` (1-based).
    pub fn result(&self, step: usize, name: &str) -> &FrdResult {
        self.results
            .iter()
            .find(|r| r.step() == step && r.name() == name)
            .unwrap_or_else(|| panic!("no {name} block for step {step}"))
    }

    pub fn result_names(&self) -> Vec<(usize, String)> {
        self.results
            .iter()
            .map(|r| (r.step(), r.name().to_string()))
            .collect()
    }
}

const VALUE_WIDTH: usize = 12;

pub fn parse(text: &str) -> Result<FrdFile, String> {
    let lines: Vec<&str> = text
        .strip_suffix('\n')
        .ok_or("file must end with a newline")?
        .split('\n')
        .collect();
    let mut cursor = Cursor { lines, at: 0 };

    let mut header = vec![cursor.expect(|l| l == "    1C", "1C line")?.to_string()];
    while cursor.peek().is_some_and(|l| l.starts_with("    1U")) {
        header.push(cursor.next()?.to_string());
    }

    let node_header = cursor
        .expect(|l| l.starts_with("    2C"), "2C node block")?
        .to_string();
    let nodes = cursor.rows()?;
    cursor.expect(|l| l == " -3", "-3 after nodes")?;

    let mut elements = vec![
        cursor
            .expect(|l| l.starts_with("    3C"), "3C element block")?
            .to_string(),
    ];
    while cursor
        .peek()
        .is_some_and(|l| l.starts_with(" -1") || l.starts_with(" -2"))
    {
        elements.push(cursor.next()?.to_string());
    }
    cursor.expect(|l| l == " -3", "-3 after elements")?;

    let mut results = Vec::new();
    while cursor.peek().is_some_and(|l| l.starts_with("    1PSTEP")) {
        let step_line = cursor.next()?.to_string();
        let cl_line = cursor
            .expect(|l| l.starts_with("  100CL"), "100CL line")?
            .to_string();
        let mut definition = vec![
            cursor
                .expect(|l| l.starts_with(" -4  "), "-4 line")?
                .to_string(),
        ];
        while cursor.peek().is_some_and(|l| l.starts_with(" -5  ")) {
            definition.push(cursor.next()?.to_string());
        }
        let rows = cursor.rows()?;
        cursor.expect(|l| l == " -3", "-3 after result rows")?;
        results.push(FrdResult {
            step_line,
            cl_line,
            definition,
            rows,
        });
    }
    let ended = cursor.peek().is_some();
    if ended {
        cursor.expect(|l| l == " 9999", "9999 end marker")?;
    }
    if let Some(extra) = cursor.peek() {
        return Err(format!(
            "line {}: text after 9999: {extra:?}",
            cursor.at + 1
        ));
    }
    Ok(FrdFile {
        header,
        node_header,
        nodes,
        elements,
        results,
        ended,
    })
}

struct Cursor<'a> {
    lines: Vec<&'a str>,
    at: usize,
}

impl<'a> Cursor<'a> {
    fn peek(&self) -> Option<&'a str> {
        self.lines.get(self.at).copied()
    }

    fn next(&mut self) -> Result<&'a str, String> {
        let line = self.peek().ok_or("unexpected end of file")?;
        self.at += 1;
        Ok(line)
    }

    fn expect(&mut self, ok: impl Fn(&str) -> bool, what: &str) -> Result<&'a str, String> {
        let line_number = self.at + 1;
        let line = self.next()?;
        if ok(line) {
            Ok(line)
        } else {
            Err(format!("line {line_number}: expected {what}, got {line:?}"))
        }
    }

    fn rows(&mut self) -> Result<Vec<FrdRow>, String> {
        let mut rows = Vec::new();
        while self.peek().is_some_and(|l| l.starts_with(" -1")) {
            let line_number = self.at + 1;
            let line = self.next()?;
            let mut row = parse_row(line).map_err(|e| format!("line {line_number}: {e}"))?;
            let mut last = row.values.len();
            // A block of more than six components continues on `-2` lines of up to six.
            while self.peek().is_some_and(|l| l.starts_with(" -2")) {
                let line_number = self.at + 1;
                let line = self.next()?;
                let more = parse_continuation(line, last)
                    .map_err(|e| format!("line {line_number}: {e}"))?;
                last = more.len();
                row.values.extend(more);
            }
            rows.push(row);
        }
        Ok(rows)
    }
}

/// Most values on one line of a result row.
const VALUES_PER_LINE: usize = 6;

/// The values of a `-2` line, which continues a line of `before` values.
fn parse_continuation(line: &str, before: usize) -> Result<Vec<f64>, String> {
    if before != VALUES_PER_LINE {
        return Err(format!("-2 line after a line of {before} values: {line:?}"));
    }
    if line.get(3..13) != Some("          ") {
        return Err(format!("-2 line without ten blanks: {line:?}"));
    }
    parse_values(line)
}

fn parse_row(line: &str) -> Result<FrdRow, String> {
    let id_text = line.get(3..13).ok_or("row shorter than %3s%10d")?;
    let node: usize = id_text
        .trim()
        .parse()
        .map_err(|_| format!("bad node id in {line:?}"))?;
    if format!("{node:>10}") != id_text {
        return Err(format!("node id not %10d: {line:?}"));
    }
    let values = parse_values(line)?;
    Ok(FrdRow { node, values })
}

/// The `%12.5E` columns after the 13-character start of a `-1` or `-2` line.
fn parse_values(line: &str) -> Result<Vec<f64>, String> {
    let rest = &line[13..];
    if rest.is_empty()
        || !rest.len().is_multiple_of(VALUE_WIDTH)
        || rest.len() > VALUES_PER_LINE * VALUE_WIDTH
    {
        return Err(format!("values are not %12.5E columns: {line:?}"));
    }
    (0..rest.len() / VALUE_WIDTH)
        .map(|k| {
            let token = &rest[k * VALUE_WIDTH..(k + 1) * VALUE_WIDTH];
            if !is_e12_5(token) {
                return Err(format!("{token:?} is not %12.5E in {line:?}"));
            }
            token
                .trim()
                .parse::<f64>()
                .map_err(|_| format!("bad number {token:?}"))
        })
        .collect()
}

/// C `%12.5E`: ` 1.23457E-04` or `-1.23457E+04`.
fn is_e12_5(token: &str) -> bool {
    let b = token.as_bytes();
    b.len() == 12
        && (b[0] == b' ' || b[0] == b'-')
        && b[1].is_ascii_digit()
        && b[2] == b'.'
        && b[3..8].iter().all(u8::is_ascii_digit)
        && b[8] == b'E'
        && (b[9] == b'+' || b[9] == b'-')
        && b[10..12].iter().all(u8::is_ascii_digit)
}

/// `1U` keys whose values change from run to run or name the program build.
const VOLATILE_USER_KEYS: [&str; 4] = ["DATE", "TIME", "VERSION", "COMPILETIME"];

/// Structural equality of every non-numeric line (byte for byte, except volatile `1U`
/// values), same node ids per row, and the spec's accuracy gate per result block
/// (field, step): `max|a-b| <= relative max|b| + 1e-12`, `relative` = 1e-6 unless a
/// tolerance decision loosens it.
///
/// `.frd` values are single precision printed with 6 significant digits, so a
/// difference of one unit in the last printed digit is round-off of the printing, not
/// of the result; it is allowed on top of the gate.
pub fn compare(actual: &FrdFile, reference: &FrdFile, relative: f64) -> Result<(), String> {
    let user_keys = |f: &FrdFile| -> Vec<String> {
        f.header
            .iter()
            .map(|l| {
                let key = l.get(6..).unwrap_or("").split(' ').next().unwrap_or("");
                if VOLATILE_USER_KEYS.contains(&key) {
                    key.to_string()
                } else {
                    l.clone()
                }
            })
            .collect()
    };
    if user_keys(actual) != user_keys(reference) {
        return Err(format!(
            "header lines differ:\n{:#?}\n reference\n{:#?}",
            actual.header, reference.header
        ));
    }
    if actual.node_header != reference.node_header {
        return Err(format!(
            "node block header {:?} vs reference {:?}",
            actual.node_header, reference.node_header
        ));
    }
    compare_rows(
        &actual.nodes,
        &reference.nodes,
        relative,
        0.0,
        Scales::Block,
    )
    .map_err(|e| format!("node block: {e}"))?;
    if actual.elements != reference.elements {
        return Err(format!(
            "element block differs:\n{}\n reference\n{}",
            actual.elements.join("\n"),
            reference.elements.join("\n")
        ));
    }
    compare_increments(actual, reference, relative)?;
    if actual.result_names() != reference.result_names() {
        return Err(format!(
            "result blocks {:?}\n reference {:?}",
            actual.result_names(),
            reference.result_names()
        ));
    }
    if actual.ended != reference.ended {
        return Err(format!(
            "9999 end marker present: {} vs reference {}",
            actual.ended, reference.ended
        ));
    }
    for (a, b) in actual.results.iter().zip(&reference.results) {
        let context = format!(
            "step {}, increment {}, {} block",
            b.step(),
            b.increment(),
            b.name()
        );
        if a.step_line != b.step_line || a.cl_line_without_time() != b.cl_line_without_time() {
            return Err(format!(
                "{context}: {:?} vs reference {:?}",
                (&a.step_line, &a.cl_line),
                (&b.step_line, &b.cl_line)
            ));
        }
        if a.definition != b.definition {
            return Err(format!(
                "{context}: definition {:?} vs reference {:?}",
                a.definition, b.definition
            ));
        }
        compare_rows(
            &a.rows,
            &b.rows,
            relative,
            noise_floor(b.name()),
            Scales::of(b.name()),
        )
        .map_err(|e| format!("{context}: {e}"))?;
    }
    Ok(())
}

/// Same written increments (step, increment number) in the same order, at times within the
/// gate: an increment size that follows from the solution (a `CETOL` cutback) equals ccx's
/// only as closely as the solution does.
fn compare_increments(actual: &FrdFile, reference: &FrdFile, relative: f64) -> Result<(), String> {
    let increments = |f: &FrdFile| {
        let mut list: Vec<(usize, usize, f64)> = Vec::new();
        for r in &f.results {
            let increment = (r.step(), r.increment(), r.time());
            if list.last() != Some(&increment) {
                list.push(increment);
            }
        }
        list
    };
    let (actual, reference) = (increments(actual), increments(reference));
    let numbers = |list: &[(usize, usize, f64)]| -> Vec<(usize, usize)> {
        list.iter().map(|&(s, i, _)| (s, i)).collect()
    };
    if numbers(&actual) != numbers(&reference) {
        return Err(format!(
            "increments (step, increment) {:?}\n reference {:?}",
            numbers(&actual),
            numbers(&reference)
        ));
    }
    for (&(step, increment, a), &(_, _, b)) in actual.iter().zip(&reference) {
        if (a - b).abs() > gate_tolerance(relative, b.abs()) {
            return Err(format!(
                "step {step}, increment {increment}: time {a} vs reference {b}"
            ));
        }
    }
    Ok(())
}

/// What a block may differ by on top of the gate. The stress error estimate (in percent) is a
/// heuristic factor times the relative spread of a principal stress over the integration
/// points of an element; under uniform stress that spread is what the iterations left of it,
/// which no two solvers share.
fn noise_floor(block: &str) -> f64 {
    if block == "ERROR" { 1e-9 } else { 0.0 }
}

/// Which values of a block share a scale: the largest reference value the gate is relative to.
#[derive(Clone, Copy)]
enum Scales {
    /// One scale for the block.
    Block,
    /// One scale per component.
    Component,
    /// One scale per three components.
    Triple,
}

impl Scales {
    fn of(block: &str) -> Self {
        match block {
            // `*EL FILE` SDV. The components are the state variables of the material laws,
            // quantities of different size (a hardening stress next to a slip).
            "SDV" => Scales::Component,
            // `*CONTACT FILE`. The relative displacements (COPEN, CSLIP1, CSLIP2) and the
            // stresses (CPRESS, CSHEAR1, CSHEAR2), which the `.dat` file has in two blocks.
            "CONTACT" => Scales::Triple,
            _ => Scales::Block,
        }
    }

    /// The index of the scale of `component` (0-based).
    fn index(self, component: usize) -> usize {
        match self {
            Scales::Block => 0,
            Scales::Component => component,
            Scales::Triple => component / 3,
        }
    }
}

/// The gate on the rows of a block, each value against the largest reference value of its
/// scale.
fn compare_rows(
    actual: &[FrdRow],
    reference: &[FrdRow],
    relative: f64,
    floor: f64,
    scales: Scales,
) -> Result<(), String> {
    let ids = |rows: &[FrdRow]| -> Vec<(usize, usize)> {
        rows.iter().map(|r| (r.node, r.values.len())).collect()
    };
    if ids(actual) != ids(reference) {
        return Err(format!(
            "rows (node, value count) {:?}\n reference {:?}",
            ids(actual),
            ids(reference)
        ));
    }
    let components = reference.iter().map(|r| r.values.len()).max().unwrap_or(0);
    let scale_of = |component: usize| scales.index(component);
    let mut max_ref = vec![0.0_f64; scale_of(components.max(1) - 1) + 1];
    for row in reference {
        for (component, value) in row.values.iter().enumerate() {
            let scale = scale_of(component);
            max_ref[scale] = max_ref[scale].max(value.abs());
        }
    }
    for (ra, rb) in actual.iter().zip(reference) {
        for (component, (va, vb)) in ra.values.iter().zip(&rb.values).enumerate() {
            let tolerance = gate_tolerance(relative, max_ref[scale_of(component)]) + floor;
            let excess = (va - vb).abs() - last_digit_unit(*va).max(last_digit_unit(*vb));
            if excess > tolerance {
                return Err(format!(
                    "node {}: {va:e} vs reference {vb:e} exceeds {tolerance:e} \
                     (+ one printed digit)",
                    rb.node
                ));
            }
        }
    }
    Ok(())
}

/// Value of one unit in the last digit of `%12.5E` for `value`.
fn last_digit_unit(value: f64) -> f64 {
    if value == 0.0 {
        return 0.0;
    }
    10f64.powi(value.abs().log10().floor() as i32 - 5)
}
