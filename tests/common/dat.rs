//! Strict reader for ccx `.dat` files and the spec's accuracy gate.
//!
//! The reader accepts only the exact ccx layout (blank lines, header templates, column
//! widths), so a successful parse plus `compare` gives both structural and numeric equality.

use std::fmt::Write as _;

use super::gate_tolerance;

#[derive(Debug, Clone, PartialEq)]
pub struct DatFile {
    /// Every written increment in file order; a step with several increments has one entry
    /// per increment.
    pub increments: Vec<DatIncrement>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DatIncrement {
    pub step: u32,
    /// `None` for the last step of a job ccx stopped after a `*NO ANALYSIS` step: its header
    /// is the end of the file.
    pub increment: Option<u32>,
    pub blocks: Vec<DatBlock>,
}

/// One printed table, e.g. `displacements (vx,vy,vz)` for a set at a time.
#[derive(Debug, Clone, PartialEq)]
pub struct DatBlock {
    pub kind: String,
    pub set: String,
    pub time: f64,
    pub rows: Vec<DatRow>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DatRow {
    pub ids: Vec<i64>,
    /// Width of the text before the first value column (encodes the id format).
    pub prefix_width: usize,
    pub values: Vec<f64>,
    /// Verbatim text after the last value column (e.g. ` L` or an orientation name).
    pub suffix: String,
}

impl DatFile {
    /// The block `kind` for `set` in the increment at `index` (file order, 0-based).
    pub fn block(&self, index: usize, kind: &str, set: &str) -> &DatBlock {
        self.increments[index]
            .blocks
            .iter()
            .find(|b| b.kind == kind && b.set == set)
            .unwrap_or_else(|| panic!("no block '{kind}' for set {set} in increment index {index}"))
    }
}

const VALUE_WIDTH: usize = 14;

pub fn parse(text: &str) -> Result<DatFile, String> {
    let mut lines: Vec<&str> = text.split('\n').collect();
    if lines.last() == Some(&"") {
        lines.pop();
    }
    let mut increments: Vec<DatIncrement> = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        if let Some(statistics) = STATISTICS.iter().find(|s| s.starts_at(&lines, i)) {
            let increment = increments
                .last_mut()
                .ok_or("statistics before first S T E P header")?;
            i = statistics.parse(&lines, i, &mut increment.blocks)?;
            continue;
        }
        expect_blank(&lines, i)?;
        i += 1;
        let line = get(&lines, i)?;
        if let Some(step) = parse_step_header(line) {
            expect_blank(&lines, i + 1)?;
            if i + 2 == lines.len() {
                increments.push(DatIncrement {
                    step,
                    increment: None,
                    blocks: Vec::new(),
                });
                break;
            }
            expect_blank(&lines, i + 2)?;
            let increment = parse_increment(get(&lines, i + 3)?).ok_or_else(|| {
                format!(
                    "line {}: expected INCREMENT line, got {:?}",
                    i + 4,
                    lines[i + 3]
                )
            })?;
            expect_blank(&lines, i + 4)?;
            increments.push(DatIncrement {
                step,
                increment: Some(increment),
                blocks: Vec::new(),
            });
            i += 5;
            continue;
        }
        if let Some(increment) = parse_increment(line) {
            let step = increments
                .last()
                .ok_or("INCREMENT line before first S T E P header")?
                .step;
            expect_blank(&lines, i + 1)?;
            increments.push(DatIncrement {
                step,
                increment: Some(increment),
                blocks: Vec::new(),
            });
            i += 2;
            continue;
        }
        let (kind, set, time) =
            parse_block_header(line).map_err(|e| format!("line {}: {e}", i + 1))?;
        expect_blank(&lines, i + 1)?;
        i += 2;
        let mut rows = Vec::new();
        while i < lines.len() && !lines[i].is_empty() {
            rows.push(parse_row(lines[i]).map_err(|e| format!("line {}: {e}", i + 1))?);
            i += 1;
        }
        let increment = increments
            .last_mut()
            .ok_or("block before first S T E P header")?;
        increment.blocks.push(DatBlock {
            kind,
            set,
            time,
            rows,
        });
    }
    Ok(DatFile { increments })
}

/// A statistics section: a header naming what it is for and the time, then parts of a
/// subheading and one row each.
struct Statistics {
    /// Blank lines before the header.
    blank_lines: usize,
    /// The header up to the name of what the statistics are for.
    header: &'static str,
    /// The subheadings, in order.
    parts: [&'static str; 4],
}

const STATISTICS: [Statistics; 2] = [
    // `*SECTION PRINT` (printoutface.f).
    Statistics {
        blank_lines: 3,
        header: " statistics for surface set ",
        parts: [
            "   total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)",
            "   center of gravity and mean normal",
            "   moment about the center of gravity(mx,my,mz)",
            "   area, normal force (+ = tension), shear force (size), torque and bending moment (size)",
        ],
    },
    // `*CONTACT PRINT` CF of one contact pair (printoutcontact.f), named
    // `<slave>, master set <master>`.
    Statistics {
        blank_lines: 2,
        header: " statistics for slave set ",
        parts: [
            "   total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)",
            "   center of gravity and mean normal",
            "   moment about the center of gravity(mx,my,mz)",
            "   area,  normal force (+ = tension) and shear force (size)",
        ],
    },
];

impl Statistics {
    /// The blank lines, then the header.
    fn starts_at(&self, lines: &[&str], i: usize) -> bool {
        lines.get(i..=i + self.blank_lines).is_some_and(|l| {
            l[..self.blank_lines].iter().all(|line| line.is_empty())
                && l[self.blank_lines].starts_with(self.header)
        })
    }

    /// One statistics section starting at line `i`: each part becomes a one-row block named
    /// `statistics: <part>`, its set the name in the header. Returns the line after the
    /// section.
    fn parse(&self, lines: &[&str], i: usize, blocks: &mut Vec<DatBlock>) -> Result<usize, String> {
        let mut i = i + self.blank_lines;
        let header = lines[i];
        let (set, time) = header[self.header.len()..]
            .split_once(" and time ")
            .ok_or_else(|| format!("line {}: no time in header: {header:?}", i + 1))?;
        let time = parse_time(time).map_err(|e| format!("line {}: {e}", i + 1))?;
        i += 1;
        for part in self.parts {
            expect_blank(lines, i)?;
            if get(lines, i + 1)? != part {
                return Err(format!(
                    "line {}: expected {part:?}, got {:?}",
                    i + 2,
                    lines[i + 1]
                ));
            }
            expect_blank(lines, i + 2)?;
            let row = parse_row(get(lines, i + 3)?).map_err(|e| format!("line {}: {e}", i + 4))?;
            blocks.push(DatBlock {
                kind: format!("statistics: {}", part.trim()),
                set: set.to_string(),
                time,
                rows: vec![row],
            });
            i += 4;
        }
        Ok(i)
    }
}

fn get<'a>(lines: &[&'a str], i: usize) -> Result<&'a str, String> {
    lines
        .get(i)
        .copied()
        .ok_or_else(|| format!("unexpected end of file at line {}", i + 1))
}

fn expect_blank(lines: &[&str], i: usize) -> Result<(), String> {
    match get(lines, i)? {
        "" => Ok(()),
        other => Err(format!(
            "line {}: expected blank line, got {other:?}",
            i + 1
        )),
    }
}

fn parse_step_header(line: &str) -> Option<u32> {
    let n: u32 = line
        .strip_prefix("                        S T E P ")?
        .trim()
        .parse()
        .ok()?;
    (line == format!("                        S T E P {n:>7}")).then_some(n)
}

fn parse_increment(line: &str) -> Option<u32> {
    let n: u32 = line
        .strip_prefix("                                INCREMENT ")?
        .trim()
        .parse()
        .ok()?;
    (line == format!("                                INCREMENT {n:>5}")).then_some(n)
}

/// The block kinds ccx writes without a blank before `for set` (printoutint.f).
const KINDS_WITHOUT_BLANK: [&str; 1] = ["equivalent plastic strain (elem, integ.pnt.,pe)"];

/// The set of a `*CONTACT PRINT` block of CDIS, CSTR or CELS, which ccx writes for all contact
/// elements of the model (printout.f).
pub const ALL_CONTACT_ELEMENTS: &str = "all contact elements";

/// The header of the CELS total up to its time; it names no set (printout.f).
const CONTACT_ENERGY_TOTAL_HEADER: &str = "total contact spring energy for time ";

fn parse_block_header(line: &str) -> Result<(String, String, f64), String> {
    let body = line
        .strip_prefix(' ')
        .ok_or("header must start with one blank")?;
    // Written without a blank between `time` and the e14.7 field.
    if let Some((kind, time_text)) = body.split_once(" for all contact elements and time") {
        let time = parse_time(time_text)?;
        return Ok((kind.to_string(), ALL_CONTACT_ELEMENTS.to_string(), time));
    }
    if let Some(time_text) = body.strip_prefix(CONTACT_ENERGY_TOTAL_HEADER) {
        let kind = CONTACT_ENERGY_TOTAL_HEADER.trim_end_matches(" for time ");
        let time = parse_time(time_text)?;
        return Ok((kind.to_string(), ALL_CONTACT_ELEMENTS.to_string(), time));
    }
    let (kind, rest) = body
        .split_once("for set ")
        .ok_or_else(|| format!("not a block header: {line:?}"))?;
    let kind = match kind.strip_suffix(' ') {
        Some(kind) if !KINDS_WITHOUT_BLANK.contains(&kind) => kind,
        None if KINDS_WITHOUT_BLANK.contains(&kind) => kind,
        _ => return Err(format!("not a block header: {line:?}")),
    };
    let (set, time_text) = rest
        .split_once(" and time ")
        .ok_or_else(|| format!("no time in header: {line:?}"))?;
    Ok((kind.to_string(), set.to_string(), parse_time(time_text)?))
}

/// The e14.7 time field that ends a block header.
fn parse_time(time_text: &str) -> Result<f64, String> {
    if time_text.len() != 14 {
        return Err(format!("time field must be e14.7, got {time_text:?}"));
    }
    parse_fortran_real(time_text.trim()).ok_or_else(|| format!("bad time {time_text:?}"))
}

fn is_e13_6(token: &str) -> bool {
    let unsigned = token.strip_prefix('-').unwrap_or(token);
    let b = unsigned.as_bytes();
    let mantissa_ok = b.len() >= 8
        && b[0].is_ascii_digit()
        && b[1] == b'.'
        && b[2..8].iter().all(u8::is_ascii_digit);
    let exponent = &unsigned[8.min(unsigned.len())..];
    let exponent_ok = match exponent.strip_prefix('E') {
        Some(e) => {
            e.len() == 3
                && (e.starts_with('+') || e.starts_with('-'))
                && e[1..].bytes().all(|c| c.is_ascii_digit())
        }
        None => {
            exponent.len() == 4
                && (exponent.starts_with('+') || exponent.starts_with('-'))
                && exponent[1..].bytes().all(|c| c.is_ascii_digit())
        }
    };
    mantissa_ok && exponent_ok
}

fn parse_fortran_real(token: &str) -> Option<f64> {
    if let Ok(v) = token.parse() {
        return Some(v);
    }
    let split = token.rfind(['+', '-']).filter(|&p| p > 0)?;
    format!("{}E{}", &token[..split], &token[split..])
        .parse()
        .ok()
}

fn parse_row(line: &str) -> Result<DatRow, String> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    let n_ids = tokens
        .iter()
        .take_while(|t| t.parse::<i64>().is_ok())
        .count();
    let n_values = tokens[n_ids..].iter().take_while(|t| is_e13_6(t)).count();
    if n_values == 0 {
        return Err(format!("row without values: {line:?}"));
    }
    let ids = tokens[..n_ids].iter().map(|t| t.parse().unwrap()).collect();
    let values_end = find_values_end(line, &tokens[..n_ids + n_values])?;
    let prefix_width = values_end - VALUE_WIDTH * n_values;
    let mut expected = String::new();
    for token in &tokens[n_ids..n_ids + n_values] {
        write!(expected, " {token:>13}").unwrap();
    }
    if line.get(prefix_width..values_end) != Some(expected.as_str()) {
        return Err(format!("value columns are not (1x,e13.6): {line:?}"));
    }
    let values = tokens[n_ids..n_ids + n_values]
        .iter()
        .map(|t| parse_fortran_real(t).ok_or_else(|| format!("bad number {t:?}")))
        .collect::<Result<_, _>>()?;
    Ok(DatRow {
        ids,
        prefix_width,
        values,
        suffix: line[values_end..].to_string(),
    })
}

fn find_values_end(line: &str, tokens: &[&str]) -> Result<usize, String> {
    let mut pos = 0;
    for token in tokens {
        pos = line[pos..]
            .find(token)
            .map(|p| p + pos + token.len())
            .ok_or("token not found")?;
    }
    Ok(pos)
}

/// Spec accuracy gate per block (field, set, increment): `max|a-b| <= relative max|b| + 1e-12`
/// (`relative` = 1e-6 unless a tolerance decision loosens it),
/// plus structural equality of the written increments (same steps and increment numbers),
/// block headers and times, row ids, layout and suffixes.
/// A `total force` block is gated against the larger of its own magnitude and the reference
/// `forces` (RF) of the same set in the increment: on a set mixing free and fixed nodes the
/// total cancels to round-off noise, whose size follows the reactions, not the total.
pub fn compare(actual: &DatFile, reference: &DatFile, relative: f64) -> Result<(), String> {
    let numbers = |f: &DatFile| -> Vec<(u32, Option<u32>)> {
        f.increments.iter().map(|i| (i.step, i.increment)).collect()
    };
    if numbers(actual) != numbers(reference) {
        return Err(format!(
            "increments (step, increment) {:?}\n reference {:?}",
            numbers(actual),
            numbers(reference)
        ));
    }
    for (a, b) in actual.increments.iter().zip(&reference.increments) {
        let context = match b.increment {
            Some(n) => format!("step {}, increment {n}", b.step),
            None => format!("step {}", b.step),
        };
        let headers = |i: &DatIncrement| {
            i.blocks
                .iter()
                .map(|b| (b.kind.clone(), b.set.clone()))
                .collect::<Vec<_>>()
        };
        if headers(a) != headers(b) {
            return Err(format!(
                "{context}: blocks {:?}\n reference {:?}",
                headers(a),
                headers(b)
            ));
        }
        for (ba, bb) in a.blocks.iter().zip(&b.blocks) {
            compare_block(ba, bb, reaction_scale(b, bb), relative)
                .map_err(|e| format!("{context}, '{}' for set {}: {e}", bb.kind, bb.set))?;
        }
    }
    Ok(())
}

/// Largest |RF| of the reference `forces` block for the set of a `total force` block, if any.
fn reaction_scale(increment: &DatIncrement, block: &DatBlock) -> f64 {
    if block.kind != "total force (fx,fy,fz)" {
        return 0.0;
    }
    increment
        .blocks
        .iter()
        .filter(|b| b.kind == "forces (fx,fy,fz)" && b.set == block.set)
        .flat_map(|b| b.rows.iter().flat_map(|r| r.values.iter()))
        .fold(0.0, |max, v| max.max(v.abs()))
}

fn compare_block(
    a: &DatBlock,
    b: &DatBlock,
    scale_floor: f64,
    relative: f64,
) -> Result<(), String> {
    if (a.time - b.time).abs() > gate_tolerance(relative, b.time.abs()) {
        return Err(format!("time {} vs reference {}", a.time, b.time));
    }
    if a.rows.len() != b.rows.len() {
        return Err(format!(
            "{} rows, reference has {}",
            a.rows.len(),
            b.rows.len()
        ));
    }
    // One scale for the block, or one per column where the columns are different quantities.
    let by_column = b.kind == STATE_VARIABLES;
    let scales = match by_column {
        true => b.rows.iter().map(|r| r.values.len()).max().unwrap_or(0),
        false => 1,
    };
    let mut max_ref = vec![0.0_f64; scales];
    let mut max_diff = vec![0.0_f64; scales];
    for (ra, rb) in a.rows.iter().zip(&b.rows) {
        if ra.ids != rb.ids
            || ra.prefix_width != rb.prefix_width
            || ra.suffix != rb.suffix
            || ra.values.len() != rb.values.len()
        {
            return Err(format!("row layout differs: {ra:?}\n reference {rb:?}"));
        }
        for (column, (va, vb)) in ra.values.iter().zip(&rb.values).enumerate() {
            let scale = if by_column { column } else { 0 };
            max_ref[scale] = max_ref[scale].max(vb.abs());
            max_diff[scale] = max_diff[scale].max((va - vb).abs());
        }
    }
    for (scale, (max_ref, max_diff)) in max_ref.into_iter().zip(max_diff).enumerate() {
        let tolerance = gate_tolerance(relative, max_ref.max(scale_floor));
        if max_diff > tolerance {
            let column = match by_column {
                true => format!(" in column {}", scale + 1),
                false => String::new(),
            };
            return Err(format!(
                "max|a-b| = {max_diff:e} exceeds {tolerance:e}{column}"
            ));
        }
    }
    Ok(())
}

/// The block of `*EL PRINT` SDV. Its columns are the state variables of the material laws,
/// quantities of different size (a hardening stress next to a slip), so each column is gated
/// against its own largest reference value.
const STATE_VARIABLES: &str = "internal state variables (elem, integ.pnt.,values)";
