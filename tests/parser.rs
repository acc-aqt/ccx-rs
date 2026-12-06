//! Input reader behaviour: decks that use reader features give the same results as their
//! flattened equivalent, and bad input fails with keyword and line. Run in process with
//! in-memory decks; the binary is only used for exit codes and printed text.

mod common;

use ccx_rs::Diagnostic;
use common::in_memory::{
    assert_fails_with, assert_same_results, solve_stored_deck, solve_text, solve_text_with_files,
    succeeded,
};

fn assert_same_results_as_flat_deck(name: &str) {
    let flat = succeeded(solve_stored_deck("parser_sets"));
    let analysis = succeeded(solve_stored_deck(name));
    assert_same_results(&analysis, &flat);
}

#[test]
fn nested_includes_give_the_same_results_as_the_flat_deck() {
    assert_same_results_as_flat_deck("parser_include");
}

#[test]
fn case_blanks_comments_heading_and_whitelist_give_the_same_results_as_the_flat_deck() {
    assert_same_results_as_flat_deck("parser_syntax");
}

/// The in-process comparisons above cannot see print requests, which only show in the
/// `.dat`; this binary run catches a misparsed `*NODE PRINT` written with mixed case, blanks
/// and parameters spread over nested includes.
#[test]
fn binary_prints_the_same_dat_for_the_syntax_and_include_variants_as_for_the_flat_deck() {
    let flat = common::run_stored_deck("parser_sets");
    assert!(flat.succeeded(), "parser_sets failed:\n{}", flat.stderr);
    for name in ["parser_syntax", "parser_include"] {
        let run = common::run_stored_deck(name);
        assert!(run.succeeded(), "{name} failed:\n{}", run.stderr);
        assert_eq!(run.dat_text(), flat.dat_text(), "{name} vs parser_sets");
    }
}

/// A complete valid deck;`{MODEL}` and `{STEP}` mark where tests splice extra cards.
const DECK: &str = "\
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
*NSET,NSET=FIX
1,4,5,8
*BOUNDARY
FIX,1,3
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
{MODEL}*STEP
*STATIC
{STEP}*CLOAD
7,3,1.
*NODE PRINT,NSET=NALL
U
*END STEP
";

fn deck(model: &str, step: &str) -> String {
    DECK.replace("{MODEL}", model).replace("{STEP}", step)
}

/// Line number of the first card spliced in at `{MODEL}`.
const MODEL_LINE: usize = 20;

#[test]
fn real_fields_longer_than_ccx_reads_are_read_in_full_with_a_warning() {
    // 21 characters: ccx 2.24 would read only "-9.52380952380952e-0" = -9.52.
    let long = succeeded(solve_text(
        "long.inp",
        &deck("", "*CLOAD\n7,1,-9.52380952380952e-05\n"),
    ));
    let short = succeeded(solve_text(
        "long.inp",
        &deck("", "*CLOAD\n7,1,-9.52380952380952e-5\n"),
    ));
    assert_same_results(&long, &short);
    let [Diagnostic::Warning(warning)] = long.diagnostics.as_slice() else {
        panic!("expected one warning, got {:?}", long.diagnostics);
    };
    for needle in [
        "*WARNING reading input, line 23 of long.inp",
        "-9.52380952380952E-05",
        "ccx 2.24 would truncate it to -9.52380952380952E-0",
    ] {
        assert!(
            warning.contains(needle),
            "warning lacks {needle:?}:\n{warning}"
        );
    }
    assert!(short.diagnostics.is_empty(), "{:?}", short.diagnostics);
}

#[test]
fn the_error_test_deck_is_valid() {
    succeeded(solve_text("valid.inp", &deck("", "")));
}

#[test]
fn unsupported_keyword_in_an_included_file_names_file_keyword_and_line() {
    let result = solve_text_with_files(
        "job.inp",
        &deck("*INCLUDE,INPUT=inc/a.inp\n", ""),
        &[
            ("inc/a.inp", "*INCLUDE,INPUT=inc/b.inp\n"),
            ("inc/b.inp", "** comment\n\n*Surface Interaction,Name=X\n"),
        ],
    );
    assert_fails_with(
        result,
        &[
            "unsupported keyword *SURFACEINTERACTION",
            "line 3 of inc/b.inp",
        ],
    );
}

#[test]
fn keywords_match_exactly_not_by_ccx_prefix() {
    let result = solve_text(
        "prefix.inp",
        &deck("", "").replace("*STATIC\n", "*STATICS\n"),
    );
    assert_fails_with(
        result,
        &["unsupported keyword *STATICS", "line 21 of prefix.inp"],
    );
}

#[test]
fn unsupported_parameter_names_parameter_keyword_and_line() {
    let result = solve_text("param.inp", &deck("", "").replace("*STEP", "*STEP,NLGEOM"));
    assert_fails_with(
        result,
        &[
            "unsupported parameter NLGEOM on *STEP",
            "line 20 of param.inp",
        ],
    );
}

#[test]
fn missing_include_file_names_file_and_line() {
    let result = solve_text("inc.inp", &deck("*INCLUDE,INPUT=nope.inp\n", ""));
    let line = format!("line {MODEL_LINE} of inc.inp");
    assert_fails_with(result, &["cannot open include file nope.inp", &line]);
}

#[test]
fn undefined_set_reference_is_an_error() {
    let result = solve_text("set.inp", &deck("*NSET,NSET=A\nFIX,LATER\n", ""));
    let line = format!("line {} of set.inp", MODEL_LINE + 1);
    assert_fails_with(result, &["node set LATER has not been defined yet", &line]);
}

#[test]
fn node_beyond_the_highest_node_id_in_a_set_is_an_error() {
    let result = solve_text("big.inp", &deck("*NSET,NSET=A\n9\n", ""));
    assert_fails_with(result, &["node 9 in set A is not defined"]);
}

#[test]
fn restart_read_is_unsupported() {
    let result = solve_text("restart.inp", &deck("*RESTART,READ\n", ""));
    assert_fails_with(result, &["unsupported keyword *RESTART"]);
}

#[test]
fn more_than_sixteen_fields_on_a_line_is_an_error() {
    let fields = vec!["1"; 17].join(",");
    let result = solve_text(
        "fields.inp",
        &deck(&format!("*NSET,NSET=A\n{fields}\n"), ""),
    );
    assert_fails_with(result, &["more than 16 fields"]);
}

#[test]
fn heading_after_the_first_step_is_an_error() {
    let result = solve_text("heading.inp", &deck("", "*HEADING\ntext\n"));
    assert_fails_with(result, &["*HEADING is only allowed before the first *STEP"]);
}

#[test]
fn whitelisted_keywords_are_accepted_silently() {
    let analysis = succeeded(solve_stored_deck("parser_syntax"));
    assert!(
        analysis.diagnostics.is_empty(),
        "whitelisted keywords must not warn: {:?}",
        analysis.diagnostics
    );
}

#[test]
fn data_lines_before_the_first_keyword_are_ignored_like_ccx() {
    let plain = succeeded(solve_text("plain.inp", &deck("", "")));
    let lead = succeeded(solve_text(
        "lead.inp",
        &format!(">**\njunk,1,2\n{}", deck("", "")),
    ));
    assert_same_results(&lead, &plain);
}

#[test]
fn equation_with_a_node_set_as_first_term_repeats_it_for_every_node_like_ccx() {
    let explicit = deck("*EQUATION\n2\n7,3,1.,3,3,-1.\n2\n6,3,1.,3,3,-1.\n", "");
    let with_set = deck("*NSET,NSET=TOP\n7,6\n*EQUATION\n2\nTOP,3,1.,3,3,-1.\n", "");
    let reference = succeeded(solve_text("explicit.inp", &explicit));
    let analysis = succeeded(solve_text("eqset.inp", &with_set));
    assert_same_results(&analysis, &reference);
}

#[test]
fn elastic_type_values_match_by_ccx_prefix() {
    let text = std::fs::read_to_string(common::repo_path("tests/decks/c3d8_ortho_orientation.inp"))
        .unwrap();
    let ortho = succeeded(solve_text("ortho.inp", &text));
    let orthotropic = succeeded(solve_text(
        "orthotropic.inp",
        &text.replace("TYPE=ORTHO", "TYPE=ORTHOTROPIC"),
    ));
    assert_same_results(&orthotropic, &ortho);
}

/// The binary reads include files from disk relative to the job directory, prints input
/// errors on stderr and exits with ccx's failure code 201.
#[test]
fn binary_reports_an_error_in_an_included_file_on_stderr_with_exit_code_201() {
    let run = common::run_deck_with_files(
        "job",
        &deck("*INCLUDE,INPUT=inc/a.inp\n", ""),
        &[
            ("inc/a.inp", "*INCLUDE,INPUT=inc/b.inp\n"),
            ("inc/b.inp", "** comment\n\n*Surface Interaction,Name=X\n"),
        ],
    );
    assert_eq!(run.exit_code, Some(201), "stdout:\n{}", run.stdout);
    for needle in [
        "*ERROR reading input, line 3 of inc/b.inp: unsupported keyword *SURFACEINTERACTION",
        "card: *SURFACEINTERACTION,NAME=X",
    ] {
        assert!(
            run.stderr.contains(needle),
            "stderr lacks {needle:?}:\n{}",
            run.stderr
        );
    }
}

#[test]
fn binary_prints_reader_infos_on_stdout_and_warnings_on_stderr() {
    let run = common::run_deck(
        "long",
        &deck(
            "",
            "*CLOAD\n7,1,-9.52380952380952e-05\n*CLOAD,OP=NEW\n7,2,0.\n",
        ),
    );
    assert!(run.succeeded(), "{}", run.stderr);
    let info = common::op_new_notice("*CLOAD");
    assert!(run.stdout.contains(&info), "stdout:\n{}", run.stdout);
    assert!(!run.stderr.contains("*INFO"), "stderr:\n{}", run.stderr);
    assert!(
        run.stderr
            .contains("*WARNING reading input, line 23 of long.inp"),
        "stderr:\n{}",
        run.stderr
    );
    assert!(!run.stdout.contains("*WARNING"), "stdout:\n{}", run.stdout);
}

fn deck_with_static(parameters: &str) -> String {
    deck("", "").replace("*STATIC\n", &format!("*STATIC{parameters}\n"))
}

#[test]
fn iterative_solvers_give_the_direct_solution_with_a_warning() {
    let spooles = succeeded(solve_text(
        "solver.inp",
        &deck_with_static(",SOLVER=SPOOLES"),
    ));
    assert!(spooles.diagnostics.is_empty(), "{:?}", spooles.diagnostics);
    for (parameters, value) in [
        (",SOLVER=ITERATIVE SCALING", "ITERATIVESCALING"),
        (",SOLVER=ITERATIVE CHOLESKY", "ITERATIVECHOLESKY"),
    ] {
        let iterative = succeeded(solve_text("solver.inp", &deck_with_static(parameters)));
        assert_same_results(&iterative, &spooles);
        let [Diagnostic::Warning(warning)] = iterative.diagnostics.as_slice() else {
            panic!(
                "{parameters}: expected one warning, got {:?}",
                iterative.diagnostics
            );
        };
        for needle in [
            "*WARNING reading input, line 21 of solver.inp",
            &format!("*STATIC SOLVER={value}"),
            "ccx-rs solves the system directly",
        ] {
            assert!(
                warning.contains(needle),
                "warning lacks {needle:?}:\n{warning}"
            );
        }
    }
}

#[test]
fn unsupported_static_options_name_the_option_and_line() {
    for (parameters, message) in [
        (",SOLVER=FOO", "unsupported *STATIC SOLVER=FOO"),
        (",DIRECT", "DIRECT"),
        (",TIME RESET", "TIMERESET"),
        (",TOTAL TIME AT START=1.", "TOTALTIMEATSTART"),
    ] {
        assert_fails_with(
            solve_text("static.inp", &deck_with_static(parameters)),
            &[message, "*STATIC", "line 21 of static.inp"],
        );
    }
}
