//! `*NO ANALYSIS` steps: the model is read and checked but nothing is solved, and like ccx 2.24
//! the job stops after such a step.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// A unit C3D8 cube without any boundary condition: its stiffness matrix is singular.
const FREE_CUBE: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
";

const NO_ANALYSIS_STEP: &str =
    "*STEP\n*NO ANALYSIS\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n";

#[test]
fn a_no_analysis_step_solves_nothing_so_a_singular_model_still_runs() {
    let analysis = succeeded(solve_text(
        "noan.inp",
        &format!("{FREE_CUBE}{NO_ANALYSIS_STEP}"),
    ));
    assert!(analysis.steps.is_empty());
}

#[test]
fn like_ccx_a_later_static_step_is_not_run() {
    // ccx 2.24 stops after a *NO ANALYSIS step, so the singular *STATIC step never fails.
    let deck = format!(
        "{FREE_CUBE}{NO_ANALYSIS_STEP}*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n"
    );
    let analysis = succeeded(solve_text("noan2.inp", &deck));
    assert!(analysis.steps.is_empty());
}

#[test]
fn a_later_step_is_still_checked() {
    let deck =
        format!("{FREE_CUBE}{NO_ANALYSIS_STEP}*STEP\n*STATIC\n*CLOAD\nNOPE,3,1.\n*END STEP\n");
    assert_fails_with(solve_text("noan3.inp", &deck), &["NOPE", "line 26"]);
}

#[test]
fn no_analysis_outside_a_step_is_an_error() {
    let deck = format!("{FREE_CUBE}*NO ANALYSIS\n{NO_ANALYSIS_STEP}");
    assert_fails_with(
        solve_text("noan4.inp", &deck),
        &["*NO ANALYSIS is only allowed inside a *STEP", "line 16"],
    );
}

#[test]
fn no_analysis_takes_no_parameters() {
    let deck = format!("{FREE_CUBE}{NO_ANALYSIS_STEP}").replace("*NO ANALYSIS", "*NO ANALYSIS,X=1");
    assert_fails_with(
        solve_text("noan5.inp", &deck),
        &["X", "*NOANALYSIS", "line 17"],
    );
}

#[test]
fn no_analysis_takes_no_data_lines() {
    let deck =
        format!("{FREE_CUBE}{NO_ANALYSIS_STEP}").replace("*NO ANALYSIS\n", "*NO ANALYSIS\n1.\n");
    assert_fails_with(solve_text("noan6.inp", &deck), &["*NOANALYSIS", "line 18"]);
}

#[test]
fn binary_prints_ccx_s_warning_and_notice_on_stdout() {
    let run = common::run_deck("noan", &format!("{FREE_CUBE}{NO_ANALYSIS_STEP}"));
    assert!(run.succeeded(), "{}", run.stderr);
    let expected = " STEP            1\n\n *WARNING: no analysis option was chosen\n \
                    No analysis was selected\n";
    assert!(run.stdout.contains(expected), "stdout:\n{}", run.stdout);
}
