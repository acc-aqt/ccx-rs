//! Reader of ccx's status file (`.sta`): one row per attempt of an increment. The status file
//! is a diagnostic: it is not gated, and only explains a gate failure of a nonlinear deck.

/// One attempt of an increment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Attempt {
    pub step: u32,
    pub increment: u32,
    /// 1 for the first attempt; each cutback adds one.
    pub attempt: u32,
    /// False for an attempt that was abandoned (ccx marks it `U`).
    pub converged: bool,
    pub iterations: u32,
}

/// The attempts of a status file, in file order.
pub fn parse(text: &str) -> Result<Vec<Attempt>, String> {
    text.lines()
        .skip(2)
        .filter(|line| !line.trim().is_empty())
        .map(|line| parse_row(line).ok_or_else(|| format!("unreadable row {line:?}")))
        .collect()
}

fn parse_row(line: &str) -> Option<Attempt> {
    let mut fields = line.split_whitespace();
    let step = fields.next()?.parse().ok()?;
    let increment = fields.next()?.parse().ok()?;
    let attempt = fields.next()?;
    let converged = !attempt.ends_with('U');
    Some(Attempt {
        step,
        increment,
        attempt: attempt.trim_end_matches('U').parse().ok()?,
        converged,
        iterations: fields.next()?.parse().ok()?,
    })
}

/// The attempts of both solvers side by side, with the first row that differs marked, or a
/// line saying that all rows match. None if neither run has a nonlinear step: a linear step is
/// one attempt of one iteration.
pub fn iteration_table(actual: &[Attempt], reference: &[Attempt]) -> Option<String> {
    let linear = |a: &Attempt| a.increment == 1 && a.attempt == 1 && a.iterations == 1;
    if actual.iter().chain(reference).all(linear) {
        return None;
    }
    if actual == reference {
        return Some(format!(
            "attempts and iterations (.sta): all {} rows equal ccx 2.24's, so the difference \
             is not in the iterations",
            reference.len()
        ));
    }
    let cell = |row: Option<&Attempt>| match row {
        Some(a) => format!(
            "{:>4} {:>5} {:>3}{} {:>4}",
            a.step,
            a.increment,
            a.attempt,
            if a.converged { ' ' } else { 'U' },
            a.iterations
        ),
        None => format!("{:>19}", "-"),
    };
    let heading = "step   inc att  itrs";
    let mut lines = vec![
        "attempts and iterations (.sta; U: attempt abandoned):".to_string(),
        format!("  {:<19} | {:<19}", "ccx-rs", "ccx 2.24"),
        format!("  {heading:<19} | {heading:<19}"),
    ];
    let mut marked = false;
    for index in 0..actual.len().max(reference.len()) {
        let (a, r) = (actual.get(index), reference.get(index));
        let mark = if a != r && !marked {
            marked = true;
            "  <-- first difference"
        } else {
            ""
        };
        lines.push(format!("  {} | {}{mark}", cell(a), cell(r)));
    }
    Some(lines.join("\n"))
}
