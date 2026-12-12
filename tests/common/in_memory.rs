//! Decks run through the in-process entry point `ccx_rs::analyze`, held in memory.

use ccx_rs::{Analysis, DeckSource, Result};

/// Analyzes `deck` held in memory under the name `main`.
pub fn solve_text(main: &str, deck: &str) -> Result<Analysis> {
    solve_text_with_files(main, deck, &[])
}

/// Like `solve_text`, plus extra in-memory files (e.g. for `*INCLUDE`) by name.
pub fn solve_text_with_files(main: &str, deck: &str, files: &[(&str, &str)]) -> Result<Analysis> {
    let source = DeckSource::in_memory(std::iter::once((main, deck)).chain(files.iter().copied()));
    ccx_rs::analyze(&source, main)
}

/// Analyzes `tests/decks/<name>.inp` with the files of `tests/decks/<name>/` available as
/// `<name>/<file>`, the names its `*INCLUDE` cards use.
pub fn solve_stored_deck(name: &str) -> Result<Analysis> {
    let main = format!("{name}.inp");
    let mut files = vec![(main.clone(), read(&format!("tests/decks/{main}")))];
    let support = super::repo_path(&format!("tests/decks/{name}"));
    if support.is_dir() {
        for entry in std::fs::read_dir(&support).expect("read include dir") {
            let file_name = entry.expect("dir entry").file_name();
            let file_name = file_name.to_string_lossy();
            let include = format!("{name}/{file_name}");
            files.push((include.clone(), read(&format!("tests/decks/{include}"))));
        }
    }
    ccx_rs::analyze(&DeckSource::in_memory(files), &main)
}

fn read(relative: &str) -> String {
    std::fs::read_to_string(super::repo_path(relative))
        .unwrap_or_else(|e| panic!("cannot read {relative}: {e}"))
}

/// Unwraps a successful analysis, panicking with the error otherwise.
pub fn succeeded(result: Result<Analysis>) -> Analysis {
    result.unwrap_or_else(|error| panic!("expected success, got:\n{error}"))
}

/// Asserts that the analysis failed with an error whose message contains every needle.
pub fn assert_fails_with(result: Result<Analysis>, needles: &[&str]) {
    let message = match result {
        Ok(analysis) => panic!(
            "expected failure, got {} solved steps",
            analysis.steps.len()
        ),
        Err(error) => error.to_string(),
    };
    for needle in needles {
        assert!(
            message.contains(needle),
            "error lacks {needle:?}:\n{message}"
        );
    }
}

/// Asserts that `deck`, analyzed in memory, fails with an error that contains every needle.
pub fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("deck.inp", deck), needles);
}

/// Asserts that both analyses solved the same steps with bit-identical results.
pub fn assert_same_results(actual: &Analysis, expected: &Analysis) {
    assert_eq!(actual.steps.len(), expected.steps.len(), "number of steps");
    for (a, e) in actual.steps.iter().zip(&expected.steps) {
        let step = e.number;
        assert_eq!(a.number, e.number);
        assert_eq!(a.total_time, e.total_time, "step {step} total time");
        assert_eq!(
            a.result.displacements, e.result.displacements,
            "step {step} displacements"
        );
        assert_eq!(a.result.forces, e.result.forces, "step {step} forces");
        let stresses = |result: &ccx_rs::StepResult| -> Vec<([f64; 6], [f64; 6])> {
            result
                .integration_points
                .iter()
                .flatten()
                .map(|point| (point.stress, point.strain))
                .collect()
        };
        assert_eq!(
            stresses(&a.result),
            stresses(&e.result),
            "step {step} integration-point stress and strain"
        );
    }
}
