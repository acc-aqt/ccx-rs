//! ccx's status file (`<job>.sta`): one row per attempt of an increment, with its iterations.
//! It is a diagnostic and is not gated; a gate failure of a nonlinear deck shows it next to
//! ccx 2.24's.

mod common;

use std::path::Path;

fn reference_sta(name: &str) -> String {
    let path = common::repo_path(&format!("tests/reference/{name}.sta"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn assert_status_file_equals_ccx(name: &str) {
    let run = common::run_stored_deck(name);
    assert_eq!(run.sta_text(), reference_sta(name), "{name}");
}

/// Runs `tests/decks/<name>.inp` against a copy of its reference output in which one `.dat`
/// row is missing and the status file has gone through `doctor_sta`; returns the gate's error.
fn gate_failure(name: &str, doctor_sta: impl Fn(&str) -> String) -> String {
    let reference = tempfile::tempdir().expect("create temp dir");
    let stored = |suffix: &str| {
        let path = common::repo_path(&format!("tests/reference/{name}.{suffix}"));
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
    };
    let write = |suffix: &str, text: String| write_reference(reference.path(), name, suffix, &text);
    let dat = stored("dat");
    let (without_last_row, _) = dat.trim_end().rsplit_once('\n').expect("several lines");
    write("dat", format!("{without_last_row}\n"));
    write("frd", stored("frd"));
    write("sta", doctor_sta(&stored("sta")));
    let run = common::run_stored_deck(name);
    common::compare_with_reference(&run, reference.path()).expect_err("the gate must fail")
}

fn write_reference(dir: &Path, name: &str, suffix: &str, text: &str) {
    std::fs::write(dir.join(format!("{name}.{suffix}")), text).expect("write reference");
}

#[test]
fn a_gate_failure_of_a_nonlinear_deck_shows_both_iteration_tables_and_the_first_difference() {
    // The reference claims 4 iterations in increment 3 of step 1, where both solvers take 6.
    let error = gate_failure("nlgeom_amplitudes", |sta| {
        let doctored = sta.replace("1          3     1     6", "1          3     1     4");
        assert_ne!(doctored, sta);
        doctored
    });
    assert!(
        error.contains(".dat differs from ccx 2.24 reference"),
        "{error}"
    );
    let marked: Vec<&str> = error
        .lines()
        .filter(|line| line.contains("first difference"))
        .collect();
    assert_eq!(
        marked,
        ["     1     3   1     6 |    1     3   1     4  <-- first difference"],
        "{error}"
    );
    // The rows before and after it are there for both solvers, unmarked.
    assert!(
        error.contains("     1     2   1     5 |    1     2   1     5\n"),
        "{error}"
    );
    assert!(
        error.contains("     2     1   1     7 |    2     1   1     7\n"),
        "{error}"
    );
}

#[test]
fn a_gate_failure_with_equal_iterations_says_so() {
    let error = gate_failure("nlgeom_amplitudes", str::to_string);
    assert!(error.contains("all 8 rows equal ccx 2.24's"), "{error}");
    assert!(!error.contains("first difference"), "{error}");
}

#[test]
fn a_gate_failure_shows_a_cutback_the_reference_does_not_have() {
    // The reference lacks the two abandoned attempts of step 2, increment 1.
    let error = gate_failure("nlgeom_output_frequency", |sta| {
        sta.lines()
            .filter(|line| !line.contains("U "))
            .map(|line| format!("{line}\n"))
            .collect()
    });
    assert!(
        error.contains("     2     1   1U   10 |    2     1   3     7  <-- first difference"),
        "{error}"
    );
    // The last rows of ccx-rs have no counterpart.
    assert!(error.ends_with('-'), "{error}");
}

#[test]
fn a_gate_failure_of_a_linear_deck_has_no_iteration_table() {
    let error = gate_failure("c3d8_single_cload", str::to_string);
    assert!(error.contains(".dat differs"), "{error}");
    assert!(!error.contains("iterations"), "{error}");
}

#[test]
fn linear_steps_are_one_attempt_of_one_iteration_each() {
    assert_status_file_equals_ccx("multistep_op");
}

/// The suite deck mohr2: in three of its increments the law cannot return the stress at the
/// displacements the attempt starts from. ccx goes on with the tangent of the point before,
/// and the attempt takes four iterations until the law asks again and it is abandoned.
#[test]
fn an_attempt_that_starts_with_a_law_asking_for_a_cutback_takes_the_iterations_of_ccx() {
    let reference = common::repo_path("tests/suite/reference/mohr2.sta");
    assert_eq!(
        common::run_suite_deck("mohr2").sta_text(),
        std::fs::read_to_string(reference).unwrap()
    );
}

/// Every increment of a nonlinear step has a row with its iterations. A cutback is an attempt
/// above 1; an abandoned attempt is marked `U`, also the one that stops the run.
///
/// contact_repetitive_pattern is left out off aarch64, where the ccx 2.24 reference was made:
/// the iteration at which its attempt that never settles is abandoned depends on round-off.
/// Decks ahead of scope are left out too: ccx-rs rejects them.
#[test]
fn every_hand_written_deck_writes_the_status_file_of_ccx() {
    let mut names: Vec<String> = std::fs::read_dir(common::repo_path("tests/decks"))
        .expect("read tests/decks")
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "inp"))
        .map(|path| path.file_stem().unwrap().to_string_lossy().into_owned())
        .filter(|name| cfg!(target_arch = "aarch64") || name != "contact_repetitive_pattern")
        .filter(|name| !common::DECKS_AHEAD_OF_SCOPE.contains(&name.as_str()))
        .collect();
    names.sort();
    let differing: Vec<String> = names
        .iter()
        .filter_map(|name| {
            let actual = common::run_stored_deck(name).sta_text();
            let reference = reference_sta(name);
            (actual != reference).then(|| format!("{name}:\n{actual}--- ccx 2.24:\n{reference}"))
        })
        .collect();
    assert!(differing.is_empty(), "{}", differing.join("\n"));
}
