//! The nonlinear static procedure (`*STEP, NLGEOM`) through the in-process entry point:
//! consistency with the linear solution and analytical answers.

mod common;

use common::in_memory::{solve_text, succeeded};

/// The Timoshenko cantilever deck of tests/decks with `step_parameters` on its `*STEP` card
/// and every concentrated load and prescribed displacement scaled by `scale`.
fn cantilever(step_parameters: &str, scale: f64) -> String {
    let path = common::repo_path("tests/decks/cantilever_c3d20r_n2.inp");
    let text = std::fs::read_to_string(path).expect("read cantilever deck");
    let mut lines = Vec::new();
    // Index of the value field on the data lines of the current card, if it is scaled.
    let mut value_field = None;
    for line in text.lines() {
        if line.starts_with('*') {
            value_field = match line {
                "*CLOAD" => Some(2),
                "*BOUNDARY" => Some(3),
                _ => None,
            };
        }
        let mut fields: Vec<String> = line.split(',').map(str::to_string).collect();
        if line == "*STEP" {
            lines.push(format!("*STEP{step_parameters}"));
        } else if let Some(index) = value_field.filter(|&i| i < fields.len()) {
            let value: f64 = fields[index].trim().parse().expect("value");
            fields[index] = format!("{:e}", value * scale);
            lines.push(fields.join(","));
        } else {
            lines.push(line.to_string());
        }
    }
    lines.join("\n") + "\n"
}

fn max_abs(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, |m, v| m.max(v.abs()))
}

#[test]
fn a_small_load_under_nlgeom_gives_the_linear_solution() {
    let scale = 1e-6;
    let linear = succeeded(solve_text("linear.inp", &cantilever("", scale)));
    let nonlinear = succeeded(solve_text("nlgeom.inp", &cantilever(",NLGEOM", scale)));
    let (u_lin, u_nl) = (
        &linear.steps[0].result.displacements,
        &nonlinear.steps[0].result.displacements,
    );
    let size = max_abs(u_lin.iter().flatten().copied());
    assert!(size > 0.0);
    let difference = max_abs(
        u_lin
            .iter()
            .flatten()
            .zip(u_nl.iter().flatten())
            .map(|(a, b)| a - b),
    );
    assert!(
        difference <= 1e-6 * size,
        "max |u_nlgeom - u_linear| = {difference:e}, max |u| = {size:e}"
    );
}
