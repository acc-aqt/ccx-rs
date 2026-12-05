//! The .dat accuracy gate used for every ccx comparison (tests/common/dat.rs).

mod common;

use common::dat;

fn rf_with_totals(rf_node_2: &str, total_x: &str) -> String {
    format!(
        "
                        S T E P       1


                                INCREMENT     1


 forces (fx,fy,fz) for set NALL and time  0.1000000E+01

         1  1.000000E+01  0.000000E+00  0.000000E+00
         2 {rf_node_2}  0.000000E+00  0.000000E+00

 total force (fx,fy,fz) for set NALL and time  0.1000000E+01

       {total_x}  0.000000E+00  0.000000E+00"
    )
}

fn compare(actual: &str, reference: &str) -> Result<(), String> {
    dat::compare(
        &dat::parse(actual).unwrap(),
        &dat::parse(reference).unwrap(),
        common::GATE_RELATIVE,
    )
}

#[test]
fn totals_of_a_set_whose_reactions_cancel_are_gated_against_the_reaction_scale() {
    // Free and fixed nodes in one set: the total is round-off noise in both solvers.
    let reference = rf_with_totals("-1.000000E+01", " 1.776357E-15");
    let actual = rf_with_totals("-1.000000E+01", "-5.329071E-12");
    assert_eq!(compare(&actual, &reference), Ok(()));
}

#[test]
fn totals_that_differ_beyond_the_reaction_scale_still_fail() {
    let reference = rf_with_totals("-1.000000E+01", " 1.776357E-15");
    let actual = rf_with_totals("-1.000000E+01", " 2.000000E-04");
    let error = compare(&actual, &reference).unwrap_err();
    assert!(error.contains("total force"), "{error}");
}

/// What ccx writes for a `*NO ANALYSIS` step with print requests.
const NO_ANALYSIS_STEP: &str = "\n                        S T E P       1\n\n";

#[test]
fn a_no_analysis_step_header_is_the_end_of_the_file() {
    let file = dat::parse(NO_ANALYSIS_STEP).unwrap();
    assert_eq!(file.steps.len(), 1);
    assert_eq!(file.steps[0].increment, None);
    assert!(file.steps[0].blocks.is_empty());
}

#[test]
fn a_no_analysis_step_differs_from_a_solved_one() {
    let solved = "\n                        S T E P       1\n\n\n                                INCREMENT     1\n\n";
    let error = compare(solved, NO_ANALYSIS_STEP).unwrap_err();
    assert!(error.contains("step/increment"), "{error}");
}
