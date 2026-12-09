//! Choosing the linear solver at run time: `CCX_RS_SOLVER` and `CCX_RS_PASTIX_ORDERING`.

mod common;

fn run_with(env: &[(&str, &str)]) -> common::JobRun {
    common::run_stored_deck_with("c3d8_single_cload", &["--timing"], env)
}

fn assert_fails_naming(run: &common::JobRun, needles: &[&str]) {
    assert_eq!(run.exit_code, Some(201), "{}", run.stderr);
    for needle in needles {
        assert!(
            run.stderr.contains(needle),
            "no {needle:?} in:\n{}",
            run.stderr
        );
    }
}

#[test]
fn an_unknown_linear_solver_names_the_variable_and_the_allowed_values() {
    let run = run_with(&[("CCX_RS_SOLVER", "spooles")]);
    assert_fails_naming(&run, &["CCX_RS_SOLVER", "spooles", "faer", "pastix"]);
}

#[test]
fn an_unknown_pastix_ordering_names_the_variable_and_the_allowed_values() {
    let run = run_with(&[("CCX_RS_PASTIX_ORDERING", "metis")]);
    assert_fails_naming(
        &run,
        &["CCX_RS_PASTIX_ORDERING", "metis", "ccx-rs", "scotch"],
    );
}

#[cfg(not(feature = "pastix"))]
#[test]
fn pastix_without_the_feature_names_the_missing_feature() {
    for ordering in ["ccx-rs", "scotch"] {
        let run = run_with(&[
            ("CCX_RS_SOLVER", "pastix"),
            ("CCX_RS_PASTIX_ORDERING", ordering),
        ]);
        assert_fails_naming(&run, &["CCX_RS_SOLVER=pastix", "`pastix` Cargo feature"]);
    }
}

#[test]
fn the_timing_report_names_the_linear_solver() {
    for env in [&[][..], &[("CCX_RS_SOLVER", "faer")][..]] {
        let run = common::run_stored_deck_unsetting(
            "c3d20r_pressure",
            &["--timing"],
            env,
            &["CCX_RS_SOLVER", "CCX_RS_PASTIX_ORDERING"],
        );
        common::assert_run_matches_ccx("c3d20r_pressure", &run);
        let report = run.stderr.split_once(" ccx-rs timing").unwrap().1;
        assert!(report.contains("\n   linear_solver     faer\n"), "{report}");
        assert!(!report.contains("ordering"), "{report}");
    }
}

#[cfg(feature = "pastix")]
#[test]
fn the_timing_report_names_pastix_scotch_and_its_fill() {
    let env = [
        ("CCX_RS_SOLVER", "pastix"),
        ("CCX_RS_PASTIX_ORDERING", "scotch"),
    ];
    let run = common::run_stored_deck_with("c3d20r_pressure", &["--timing"], &env);
    common::assert_run_matches_ccx("c3d20r_pressure", &run);
    let report = run.stderr.split_once(" ccx-rs timing").unwrap().1;
    assert!(report.contains("\n   linear_solver   pastix\n"), "{report}");
    assert!(report.contains("\n   ordering        scotch\n"), "{report}");
    let nnz_l: usize = report
        .lines()
        .find_map(|line| line.trim().strip_prefix("nnz_l"))
        .expect("an nnz_l line")
        .trim()
        .parse()
        .unwrap();
    assert!(nnz_l > 0, "{report}");
}
