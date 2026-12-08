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
            ("inc/b.inp", "** comment\n\n*Design Variables,Type=X\n"),
        ],
    );
    assert_fails_with(
        result,
        &[
            "unsupported keyword *DESIGNVARIABLES",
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
    let result = solve_text(
        "param.inp",
        &deck("", "").replace("*STEP", "*STEP,PERTURBATION"),
    );
    assert_fails_with(
        result,
        &[
            "unsupported parameter PERTURBATION on *STEP",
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
            ("inc/b.inp", "** comment\n\n*Design Variables,Type=X\n"),
        ],
    );
    assert_eq!(run.exit_code, Some(201), "stdout:\n{}", run.stdout);
    for needle in [
        "*ERROR reading input, line 3 of inc/b.inp: unsupported keyword *DESIGNVARIABLES",
        "card: *DESIGNVARIABLES,TYPE=X",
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
        (",TIME RESET", "TIMERESET"),
        (",TOTAL TIME AT START=1.", "TOTALTIMEATSTART"),
    ] {
        assert_fails_with(
            solve_text("static.inp", &deck_with_static(parameters)),
            &[message, "*STATIC", "line 21 of static.inp"],
        );
    }
}

#[test]
fn static_data_lines_are_checked_as_ccx_checks_them() {
    for (data, message) in [
        ("-1.,1.", "initial increment size is negative"),
        ("0.,-1.", "step size is negative"),
        ("2.,1.", "initial increment size exceeds step size"),
        ("a,1.", "field 1 is not a number"),
    ] {
        assert_fails_with(
            solve_text("static.inp", &deck_with_static(&format!("\n{data}"))),
            &[message, "static.inp"],
        );
    }
}

/// The valid deck with `step_parameters` on `*STEP`, `static_card` (with its data lines)
/// for `*STATIC` and `step` spliced into the step.
fn nlgeom_deck(step_parameters: &str, static_card: &str, step: &str) -> String {
    deck("", step)
        .replace("*STEP\n", &format!("*STEP{step_parameters}\n"))
        .replace("*STATIC\n", &format!("{static_card}\n"))
}

/// The valid deck with the user material LIN_ISO_EL in place of `*ELASTIC`, and no NLGEOM.
fn user_material_deck(step: &str) -> String {
    deck("", step)
        .replace("*ELASTIC\n", "*USER MATERIAL,CONSTANTS=2\n")
        .replace("STEEL", "LIN_ISO_EL")
}

#[test]
fn a_nonlinear_material_makes_a_step_without_nlgeom_nonlinear() {
    let analysis = succeeded(solve_text("umat.inp", &user_material_deck("")));
    let [Diagnostic::Warning(warning)] = analysis.diagnostics.as_slice() else {
        panic!("expected one warning, got {:?}", analysis.diagnostics);
    };
    assert!(warning.contains("in a nonlinear step"), "{warning}");
    let network_pressure = "*BOUNDARY\n1,2,2,1.\n*DLOAD\n1,P2NP,1\n";
    assert_fails_with(
        solve_text("umat.inp", &user_material_deck(network_pressure)),
        &["unsupported pressure load (*DLOAD PnNP) in a nonlinear step"],
    );
}

#[test]
fn elastic_after_a_user_material_without_constants_is_the_law_in_a_nonlinear_step() {
    // ccx elastics.f overwrites the material kind; the card still makes the step nonlinear.
    let cards = "*USER MATERIAL,CONSTANTS=2\n*ELASTIC\n";
    let replaced = deck("", "")
        .replace("*ELASTIC\n", cards)
        .replace("STEEL", "CIARLET_ELEL");
    let replaced = succeeded(solve_text("umat.inp", &replaced));
    let user = succeeded(solve_text("umat.inp", &user_material_deck("")));
    assert_same_results(&replaced, &user);
    let [Diagnostic::Warning(warning)] = replaced.diagnostics.as_slice() else {
        panic!("expected one warning, got {:?}", replaced.diagnostics);
    };
    assert!(warning.contains("in a nonlinear step"), "{warning}");
}

#[test]
fn a_user_material_without_nlgeom_gives_the_results_of_the_same_elastic_constants() {
    let elastic = succeeded(solve_text("elastic.inp", &deck("", "")));
    let user = succeeded(solve_text("umat.inp", &user_material_deck("")));
    let (expected, actual) = (
        &elastic.steps[0].result.displacements,
        &user.steps[0].result.displacements,
    );
    let size = expected
        .iter()
        .flatten()
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(size > 0.0);
    for (a, e) in actual.iter().flatten().zip(expected.iter().flatten()) {
        assert!((a - e).abs() < 1e-9 * size, "{a} against {e}");
    }
}

#[test]
fn nlgeom_step_options_that_are_not_supported_yet_are_errors() {
    let network_pressure = "*BOUNDARY\n1,2,2,1.\n*DLOAD\n1,P2NP,1\n";
    let body_load_amplitude = "*DLOAD,AMPLITUDE=A1\nEALL,BX,1.\n";
    for (step_parameters, static_card, step, message) in [
        (
            ",NLGEOM",
            "*STATIC",
            network_pressure,
            "unsupported pressure load (*DLOAD PnNP) in a nonlinear step",
        ),
        (
            ",NLGEOM",
            "*STATIC",
            body_load_amplitude,
            "unsupported amplitude on a *DLOAD body load in a nonlinear step",
        ),
        (
            ",NLGEOM,INC=x",
            "*STATIC",
            "",
            "INC=X is not a nonnegative integer",
        ),
    ] {
        let text = nlgeom_deck(step_parameters, static_card, step)
            .replace("*STEP", "*AMPLITUDE,NAME=A1\n0.,0.,1.,1.\n*STEP");
        assert_fails_with(solve_text("nlgeom.inp", &text), &[message, "nlgeom.inp"]);
    }
}

#[test]
fn output_cards_take_only_frequency_inside_a_step() {
    for (model, step, message) in [
        (
            "",
            "*OUTPUT,FREQUENCYF=2\n",
            "unsupported parameter FREQUENCYF on *OUTPUT",
        ),
        ("", "*OUTPUT,FREQUENCY=x\n", "FREQUENCY=X is not an integer"),
        ("*OUTPUT,FREQUENCY=2\n", "", "*OUTPUT"),
    ] {
        assert_fails_with(
            solve_text("output.inp", &deck(model, step)),
            &[message, "output.inp"],
        );
    }
}

#[test]
fn a_centrif_load_removed_by_op_new_does_not_stop_a_later_nlgeom_step() {
    let first = deck("", "*DLOAD\nEALL,CENTRIF,1e6,0.,0.,0.,0.,0.,1.\n")
        .replace("210000.,0.3\n", "210000.,0.3\n*DENSITY\n7.8e-9\n");
    let removing = deck("", "*DLOAD,OP=NEW\n1,P2,0.\n");
    let removing = &removing[removing.find("*STEP").unwrap()..];
    let later = deck("", "");
    let later = later[later.find("*STEP").unwrap()..].replace("*STEP", "*STEP,NLGEOM");
    let text = first.clone() + removing + &later;
    succeeded(solve_text("centrif_removed.inp", &text));
    // In the step that removes it, the load ramps down from its old value (ccx tempload.f).
    let text = first + &removing.replace("*STEP", "*STEP,NLGEOM");
    assert_fails_with(
        solve_text("centrif_ramped.inp", &text),
        &["unsupported *DLOAD CENTRIF in a nonlinear step"],
    );
}

#[test]
fn controls_other_than_time_incrementation_are_errors_in_a_deck_with_a_nonlinear_step() {
    for (card, message) in [
        (
            "*CONTROLS,PARAMETERS=FIELD\n0.005,0.01\n",
            "unsupported *CONTROLS PARAMETERS=FIELD in a deck with a nonlinear step",
        ),
        (
            "*CONTROLS,PARAMETERS=CONTACT\n0.001,0.1,100,60\n",
            "unsupported *CONTROLS PARAMETERS=CONTACT in a deck with a nonlinear step",
        ),
        (
            "*CONTROLS,RESET\n",
            "unsupported *CONTROLS RESET in a deck with a nonlinear step",
        ),
        (
            "*CONTROLS\n",
            "*CONTROLS without PARAMETERS= in a deck with a nonlinear step",
        ),
    ] {
        let linear = succeeded(solve_text("linear.inp", &deck("", "")));
        let analysis = succeeded(solve_text("controls.inp", &deck(card, "")));
        assert_same_results(&analysis, &linear);
        let text = nlgeom_deck(",NLGEOM", "*STATIC", "").replace("*STEP", &format!("{card}*STEP"));
        assert_fails_with(
            solve_text("controls.inp", &text),
            &[message, "line 20 of controls.inp"],
        );
    }
}

#[test]
fn line_search_controls_are_read_in_a_deck_with_a_nonlinear_step() {
    // ccx runs its line search with surface-to-surface contact only.
    let plain = succeeded(solve_text(
        "plain.inp",
        &nlgeom_deck(",NLGEOM", "*STATIC", ""),
    ));
    let controls = "*CONTROLS,PARAMETERS=LINE SEARCH\n,1.,1.,\n";
    let text = nlgeom_deck(",NLGEOM", "*STATIC", controls);
    let analysis = succeeded(solve_text("controls.inp", &text));
    assert_same_results(&analysis, &plain);
}

#[test]
fn line_search_controls_take_one_line_of_five_numbers() {
    for (data, message) in [
        (
            "4,0.25,1.01,1.,1.,3.\n",
            "field 6 is beyond the five fields",
        ),
        ("4,0.25\n4,0.25\n", "takes at most one data line"),
        ("4,X\n", "controls.inp"),
    ] {
        let card = format!("*CONTROLS,PARAMETERS=LINE SEARCH\n{data}");
        assert_fails_with(
            solve_text("controls.inp", &deck(&card, "")),
            &[message, "controls.inp"],
        );
    }
}

#[test]
fn time_incrementation_controls_are_checked_as_ccx_checks_them() {
    for (card, message) in [
        (
            "*CONTROLS,PARAMETERS=TIME INCREMENTATION\n4,8,-9\n",
            "field 3 must not be negative",
        ),
        (
            "*CONTROLS,PARAMETERS=TIME INCREMENTATION\n4,8,9,16,10,4,0,5,7\n",
            "field 9 is beyond the eight fields",
        ),
        (
            "*CONTROLS,PARAMETERS=TIME INCREMENTATION\n4\n0.25\n1\n",
            "takes at most two data lines",
        ),
    ] {
        assert_fails_with(
            solve_text("controls.inp", &deck(card, "")),
            &[message, "controls.inp"],
        );
    }
}

#[test]
fn time_incrementation_controls_leave_a_linear_step_unchanged() {
    let linear = succeeded(solve_text("linear.inp", &deck("", "")));
    let controls = "*CONTROLS,PARAMETERS=TIME INCREMENTATION\n,,,,,3\n0.5,,,,,,2.\n";
    let analysis = succeeded(solve_text("controls.inp", &deck(controls, "")));
    assert_same_results(&analysis, &linear);
}

#[test]
fn minimum_and_maximum_increments_are_checked_as_ccx_checks_them() {
    let text = nlgeom_deck(",NLGEOM", "*STATIC\n0.5,1.,,0.25", "");
    let analysis = succeeded(solve_text("maximum.inp", &text));
    assert_eq!(analysis.steps[0].increment, 4);
    assert!(
        analysis
            .diagnostics
            .iter()
            .any(|d| matches!(d, Diagnostic::Warning(w) if w.contains("initial increment exceeds the maximum"))),
        "{:?}",
        analysis.diagnostics
    );
    for data in ["0.5,1.,-0.1", "0.5,1.,,-1."] {
        let text = nlgeom_deck(",NLGEOM", &format!("*STATIC\n{data}"), "");
        assert_fails_with(
            solve_text("negative.inp", &text),
            &["unsupported negative minimum or maximum increment"],
        );
    }
}

#[test]
fn direct_increments_need_no_minimum_or_maximum_check() {
    let text = nlgeom_deck(",NLGEOM", "*STATIC,DIRECT\n0.5,1.,0.1,1.", "");
    let analysis = succeeded(solve_text("direct.inp", &text));
    assert_eq!(analysis.steps[0].increment, 2);
}

#[test]
fn nlgeom_no_after_an_nlgeom_step_is_an_error() {
    let one_step = deck("", "");
    let two_steps = one_step.clone() + &one_step[one_step.find("*STEP").unwrap()..];
    let text = two_steps.replacen("*STEP\n", "*STEP,NLGEOM\n", 1).replacen(
        "*STEP\n",
        "*STEP,NLGEOM=NO\n",
        1,
    );
    assert_fails_with(
        solve_text("nlgeom_no.inp", &text),
        &[
            "unsupported NLGEOM=NO after a step with NLGEOM",
            "line 27 of nlgeom_no.inp",
        ],
    );
}

#[test]
fn step_amplitude_ramp_and_step_are_read_and_others_are_errors() {
    let linear = succeeded(solve_text("linear.inp", &deck("", "")));
    for value in ["RAMP", "STEP", "step"] {
        let text = deck("", "").replace("*STEP\n", &format!("*STEP,AMPLITUDE={value}\n"));
        let analysis = succeeded(solve_text("step_amplitude.inp", &text));
        assert_same_results(&analysis, &linear);
    }
    let text = deck("", "").replace("*STEP\n", "*STEP,AMPLITUDE=SMOOTH\n");
    assert_fails_with(
        solve_text("smooth.inp", &text),
        &[
            "unsupported AMPLITUDE=SMOOTH on *STEP",
            "line 20 of smooth.inp",
        ],
    );
}

#[test]
fn cload_time_delay_needs_an_amplitude_and_a_number() {
    let model = "*AMPLITUDE,NAME=A1\n0.,0.,1.,1.\n";
    for (card, message) in [
        (
            "*CLOAD,TIME DELAY=1.\n7,1,1.\n",
            "TIME DELAY must be preceded by the AMPLITUDE parameter",
        ),
        (
            "*CLOAD,AMPLITUDE=A1,TIME DELAY=x\n7,1,1.\n",
            "TIME DELAY=X is not a number",
        ),
        ("*CLOAD,AMPLITUDE=A1,TIME DELAY\n7,1,1.\n", "TIME DELAY="),
    ] {
        assert_fails_with(
            solve_text("delay.inp", &deck(model, card)),
            &[message, "line 24 of delay.inp"],
        );
    }
}

/// The valid deck with the material `cards` in place of `*ELASTIC` (line 17) and a load the
/// soft material carries.
fn rubber_deck(cards: &str) -> String {
    deck("", "")
        .replace("*ELASTIC\n210000.,0.3\n", cards)
        .replace("7,3,1.", "7,3,0.01")
}

#[test]
fn hyperelastic_and_hyperfoam_switch_nlgeom_on_and_say_so() {
    for (cards, keyword) in [
        ("*HYPERELASTIC,NEO HOOKE\n1.92505,0.026\n", "*HYPERELASTIC"),
        ("*HYPERFOAM,N=2\n2.,2.5,0.5,-2.,0.1,0.2\n", "*HYPERFOAM"),
    ] {
        let text = rubber_deck(cards);
        let analysis = succeeded(solve_text("rubber.inp", &text));
        let [Diagnostic::Info(notice), Diagnostic::Warning(_)] = analysis.diagnostics.as_slice()
        else {
            panic!(
                "expected a notice and a warning: {:?}",
                analysis.diagnostics
            );
        };
        assert_eq!(
            *notice,
            format!(
                " *INFO reading {keyword}: nonlinear geometric\n       effects are turned on\n"
            )
        );
        assert_fails_with(
            solve_text("rubber.inp", &text.replace("*STEP\n", "*STEP,NLGEOM=NO\n")),
            &["unsupported NLGEOM=NO", "line 20 of rubber.inp"],
        );
    }
}

#[test]
fn a_zero_hyperelastic_compressibility_is_replaced_as_in_ccx_with_a_warning() {
    // 0.1 / mu1 and 0.1 / (2 C10)
    for (zero, replaced) in [
        (
            "*HYPERELASTIC,OGDEN,N=1\n4.,2.163,0.\n",
            "*HYPERELASTIC,OGDEN,N=1\n4.,2.163,0.025\n",
        ),
        (
            "*HYPERELASTIC,NEO HOOKE\n2.\n",
            "*HYPERELASTIC,NEO HOOKE\n2.,0.025\n",
        ),
    ] {
        let analysis = succeeded(solve_text("rubber.inp", &rubber_deck(zero)));
        let expected = succeeded(solve_text("rubber.inp", &rubber_deck(replaced)));
        assert_same_results(&analysis, &expected);
        let warning = analysis
            .diagnostics
            .iter()
            .find_map(|diagnostic| match diagnostic {
                Diagnostic::Warning(warning) if warning.contains("*HYPERELASTIC") => Some(warning),
                _ => None,
            })
            .expect("a warning about the compressibility");
        for needle in ["line 17 of rubber.inp", "D1 = 2.5000e-2", "0.475"] {
            assert!(warning.contains(needle), "{warning}");
        }
        let silent = expected
            .diagnostics
            .iter()
            .all(|diagnostic| !matches!(diagnostic, Diagnostic::Warning(w) if w.contains("D1")));
        assert!(silent, "{:?}", expected.diagnostics);
    }
}

#[test]
fn nlgeom_no_before_any_nlgeom_step_is_a_linear_step() {
    let linear = succeeded(solve_text("linear.inp", &deck("", "")));
    let text = deck("", "").replace("*STEP\n", "*STEP,NLGEOM=NO\n");
    assert_same_results(&succeeded(solve_text("no.inp", &text)), &linear);
}

#[test]
fn a_nonlinear_static_card_without_data_line_warns_that_ccx_uses_its_defaults() {
    let text = nlgeom_deck(",NLGEOM", "*STATIC", "");
    let analysis = succeeded(solve_text("defaults.inp", &text));
    let [Diagnostic::Warning(warning)] = analysis.diagnostics.as_slice() else {
        panic!("expected one warning, got {:?}", analysis.diagnostics);
    };
    assert!(warning.contains("line 21 of defaults.inp"), "{warning}");
    assert!(warning.contains("one increment of 1"), "{warning}");
}

#[test]
fn el_file_position_has_no_effect_and_warns_as_in_ccx() {
    let plain = succeeded(solve_text("position.inp", &deck("", "*EL FILE\nS\n")));
    for position in ["AVERAGED AT NODES", "NODES", "INTEGRATION POINTS"] {
        let text = deck("", &format!("*EL FILE, POSITION={position}\nS\n"));
        let analysis = succeeded(solve_text("position.inp", &text));
        assert_same_results(&analysis, &plain);
        let [Diagnostic::Warning(warning)] = analysis.diagnostics.as_slice() else {
            panic!("expected one warning, got {:?}", analysis.diagnostics);
        };
        for needle in [
            "of position.inp",
            "POSITION= has no effect",
            "values at the nodes",
        ] {
            assert!(warning.contains(needle), "{warning}");
        }
    }
}

#[test]
fn nlgeom_on_visco_has_no_effect_and_warns_as_in_ccx() {
    let visco = |parameters: &str| {
        let step = "*BOUNDARY\n5,3,3,0.001\n";
        deck("", step).replace(
            "*STATIC\n",
            &format!("*VISCO,CETOL=1.e-4{parameters}\n1.,1.\n"),
        )
    };
    let plain = succeeded(solve_text("visco.inp", &visco("")));
    let analysis = succeeded(solve_text("visco.inp", &visco(",NLGEOM")));
    assert_same_results(&analysis, &plain);
    let [Diagnostic::Warning(warning)] = analysis.diagnostics.as_slice() else {
        panic!("expected one warning, got {:?}", analysis.diagnostics);
    };
    for needle in ["of visco.inp", "*VISCO: NLGEOM has no effect"] {
        assert!(warning.contains(needle), "{warning}");
    }
}
