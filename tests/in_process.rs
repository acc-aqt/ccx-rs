//! The in-process entry point: decks held in memory, results in full f64.

mod common;

use ccx_rs::{DeckSource, Diagnostic, Error};

/// One unit C3D8 cube; the nodes come from `mesh.inp`.
const MAIN: &str = "\
*INCLUDE,INPUT=mesh.inp
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*BOUNDARY
1,1,3
4,1,1
4,3,3
5,1,2
8,1,1
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*STEP
*STATIC
*CLOAD
2,1,0.25
3,1,0.25
6,1,0.25
7,1,0.25
*END STEP
";

const MESH: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
";

fn source(main: &str) -> DeckSource {
    DeckSource::in_memory([("job.inp", main), ("mesh.inp", MESH)])
}

#[test]
fn a_deck_in_memory_with_an_include_gives_the_exact_uniaxial_displacements() {
    let analysis = ccx_rs::analyze(&source(MAIN), "job.inp").expect("deck runs");

    assert!(analysis.diagnostics.is_empty());
    assert_eq!(analysis.steps.len(), 1);
    let step = &analysis.steps[0];
    assert_eq!(step.number, 1);
    assert_eq!(step.total_time, 1.0);
    // Unit stress on a unit cube: u = (x, -nu y, -nu z) / E.
    let strain = 1.0 / 210000.0;
    let u = step.result.displacements[7];
    let exact = [strain, -0.3 * strain, -0.3 * strain];
    for (value, exact) in u.iter().zip(exact) {
        assert!(
            (value - exact).abs() <= 1e-13 * strain,
            "u(7) = {u:?}, exact {exact:e}"
        );
    }
}

#[test]
fn the_internal_energy_of_a_uniaxially_stretched_block_is_its_closed_form_value() {
    let analysis = ccx_rs::analyze(&source(MAIN), "job.inp").expect("deck runs");

    // Unit stress on a unit cube: U = sigma^2 / (2 E) V.
    let exact = 1.0 / (2.0 * 210000.0);
    let energies = &analysis.steps[0].result.element_energies;
    assert_eq!(energies.len(), 1);
    assert!(
        (energies[0] - exact).abs() <= 1e-12 * exact,
        "U = {:e}, exact {exact:e}",
        energies[0]
    );
}

#[test]
fn a_missing_include_is_an_input_error_naming_file_and_line() {
    let source = DeckSource::in_memory([("job.inp", MAIN)]);

    let error = ccx_rs::analyze(&source, "job.inp").expect_err("mesh.inp is missing");

    match &error {
        Error::Input {
            file,
            line,
            message,
            ..
        } => {
            assert_eq!((file.as_str(), *line), ("job.inp", 1));
            assert!(
                message.starts_with("cannot open include file mesh.inp: "),
                "{message}"
            );
        }
        other => panic!("expected an input error, got {other:?}"),
    }
}

#[test]
fn a_missing_main_deck_is_an_io_error() {
    let error = ccx_rs::analyze(&source(MAIN), "other.inp").expect_err("no such deck");

    assert!(
        error
            .to_string()
            .starts_with("*ERROR: cannot open input file other.inp: "),
        "{error}"
    );
}

#[test]
fn op_new_after_the_first_cload_of_a_step_is_reported_as_an_info_diagnostic() {
    let deck = MAIN.replace("*END STEP", "*CLOAD,OP=NEW\n7,1,0.\n*END STEP");

    let analysis = ccx_rs::analyze(&source(&deck), "job.inp").expect("deck runs");

    assert_eq!(
        analysis.diagnostics,
        [Diagnostic::Info(common::op_new_notice("*CLOAD"))]
    );
}

#[test]
fn a_peeq_request_without_a_plastic_material_is_dropped_with_a_warning_diagnostic() {
    let deck = MAIN.replace("*END STEP", "*EL FILE\nPEEQ\n*END STEP");

    let analysis = ccx_rs::analyze(&source(&deck), "job.inp").expect("deck runs");

    match analysis.diagnostics.as_slice() {
        [Diagnostic::Warning(message)] => assert!(
            message.starts_with("the output of the equivalent plastic strain (PEEQ) is dropped"),
            "{message}"
        ),
        other => panic!("expected one warning, got {other:?}"),
    }
}

#[test]
fn a_real_field_longer_than_ccx_reads_is_reported_as_a_warning_diagnostic() {
    let deck = MAIN.replace("210000.,0.3", "210000.,0.3000000000000000000");

    let analysis = ccx_rs::analyze(&source(&deck), "job.inp").expect("deck runs");

    match analysis.diagnostics.as_slice() {
        [Diagnostic::Warning(message)] => assert!(
            message.starts_with("*WARNING reading input, line 12 of job.inp: field 2"),
            "{message}"
        ),
        other => panic!("expected one warning, got {other:?}"),
    }
}

#[test]
fn the_state_variables_of_a_plastic_point_are_in_the_result_and_an_elastic_point_has_none() {
    let elastic = ccx_rs::analyze(&source(MAIN), "job.inp").expect("deck runs");
    for point in &elastic.steps[0].result.integration_points[0] {
        assert!(point.state.is_empty());
    }

    // Uniaxial stress 1 on a material that yields at 0.5 and hardens with slope 10: the
    // equivalent plastic strain is (1 - 0.5) / 10, and the plastic strain is isochoric.
    let plastic = MAIN.replace("210000.,0.3\n", "210000.,0.3\n*PLASTIC\n0.5,0.\n1.5,0.1\n");
    let analysis = ccx_rs::analyze(&source(&plastic), "job.inp").expect("deck runs");
    let points = &analysis.steps.last().unwrap().result.integration_points[0];
    assert_eq!(points.len(), 8);
    for point in points {
        let expected = [0.05, 0.05, -0.025, -0.025];
        assert_eq!(point.state.len(), 13);
        for (actual, expected) in point.state.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-9, "{:?}", point.state);
        }
        assert!(point.state[4..].iter().all(|value| value.abs() < 1e-12));
    }
}

/// The largest difference between the displacements of the last step of two analyses,
/// relative to the largest displacement of `linear`.
fn displacement_difference(looped: &ccx_rs::Analysis, linear: &ccx_rs::Analysis) -> f64 {
    let end = |analysis: &ccx_rs::Analysis| {
        let step = analysis.steps.last().expect("a solved step");
        step.result.displacements.concat()
    };
    let (looped, linear) = (end(looped), end(linear));
    assert_eq!(looped.len(), linear.len());
    let scale = linear.iter().fold(0.0, |m: f64, u| m.max(u.abs()));
    let difference = looped
        .iter()
        .zip(&linear)
        .fold(0.0, |m: f64, (a, b)| m.max((a - b).abs()));
    difference / scale
}

/// `(increment, attempt, converged)` of every attempt of the analysis.
fn attempts(analysis: &ccx_rs::Analysis) -> Vec<(usize, usize, bool)> {
    analysis
        .attempts
        .iter()
        .map(|a| (a.increment, a.attempt, a.converged))
        .collect()
}

fn with_contact_trigger(deck: &str) -> ccx_rs::Analysis {
    ccx_rs::analyze_with_contact_trigger(&source(deck), "job.inp").expect("deck runs")
}

fn linear_solution() -> ccx_rs::Analysis {
    ccx_rs::analyze(&source(MAIN), "job.inp").expect("deck runs")
}

#[test]
fn a_deck_without_nlgeom_and_without_contact_is_one_linear_solve() {
    let analysis = linear_solution();

    assert!(analysis.diagnostics.is_empty());
    assert_eq!(attempts(&analysis), [(1, 1, true)]);
    assert_eq!(analysis.attempts[0].iterations, 1);
}

#[test]
fn the_contact_trigger_without_nlgeom_gives_the_linear_solution_in_one_increment() {
    let looped = with_contact_trigger(MAIN);

    // Only the nonlinear procedure warns about its default increment.
    match looped.diagnostics.as_slice() {
        [Diagnostic::Warning(message)] => assert!(
            message.contains("*STATIC without a data line in a nonlinear step"),
            "{message}"
        ),
        other => panic!("expected one warning, got {other:?}"),
    }
    assert_eq!(attempts(&looped), [(1, 1, true)]);
    let difference = displacement_difference(&looped, &linear_solution());
    assert!(difference <= 1e-12, "relative difference {difference:e}");
}

#[test]
fn the_contact_trigger_without_nlgeom_gives_the_linear_solution_in_fixed_increments() {
    let deck = MAIN.replace("*STATIC\n", "*STATIC,DIRECT\n0.25,1.\n");

    let looped = with_contact_trigger(&deck);

    assert_eq!(
        attempts(&looped),
        [(1, 1, true), (2, 1, true), (3, 1, true), (4, 1, true)]
    );
    assert_eq!(looped.steps.len(), 1);
    assert_eq!(looped.steps[0].increment, 4);
    let difference = displacement_difference(&looped, &linear_solution());
    assert!(difference <= 1e-12, "relative difference {difference:e}");
}

#[test]
fn the_contact_trigger_without_nlgeom_gives_the_linear_solution_with_automatic_increments() {
    let deck = MAIN.replace("*STATIC\n", "*STATIC\n0.1,1.\n");

    let looped = with_contact_trigger(&deck);

    let attempts = attempts(&looped);
    assert!(attempts.len() > 1, "{attempts:?}");
    assert!(attempts.iter().all(|&(_, _, converged)| converged));
    assert_eq!(looped.steps.len(), 1);
    assert_eq!(looped.steps[0].increment, attempts.len());
    assert_eq!(looped.steps[0].total_time, 1.0);
    let difference = displacement_difference(&looped, &linear_solution());
    assert!(difference <= 1e-12, "relative difference {difference:e}");
}

#[test]
fn the_contact_trigger_without_nlgeom_ramps_displacements_and_pressures_to_the_linear_solution() {
    // A non-uniform state: a prescribed displacement, a face pressure and one nodal force.
    let loads = "*BOUNDARY\n6,1,1,1.e-6\n*DLOAD\n1,P2,3.\n*CLOAD\n7,3,0.25\n*END STEP";
    let deck = MAIN.replace("*END STEP", loads);
    let linear = ccx_rs::analyze(&source(&deck), "job.inp").expect("deck runs");

    for increments in ["*STATIC,DIRECT\n0.25,1.\n", "*STATIC\n0.1,1.\n"] {
        let looped = with_contact_trigger(&deck.replace("*STATIC\n", increments));

        assert!(looped.attempts.len() > 1);
        let difference = displacement_difference(&looped, &linear);
        assert!(difference <= 1e-12, "relative difference {difference:e}");
        let forces = |analysis: &ccx_rs::Analysis| analysis.steps[0].result.forces.concat();
        for (looped, linear) in forces(&looped).iter().zip(forces(&linear)) {
            assert!((looped - linear).abs() <= 1e-10, "{looped:e} {linear:e}");
        }
    }
}

#[test]
fn the_contact_trigger_changes_nothing_in_a_step_with_nlgeom() {
    let deck = MAIN
        .replace("*STEP\n", "*STEP,NLGEOM\n")
        .replace("*STATIC\n", "*STATIC\n0.5,1.\n")
        .replace("0.25", "2500.");
    let nlgeom = ccx_rs::analyze(&source(&deck), "job.inp").expect("deck runs");

    let looped = with_contact_trigger(&deck);

    assert_eq!(looped.attempts, nlgeom.attempts);
    assert_eq!(
        looped.steps[0].result.displacements,
        nlgeom.steps[0].result.displacements
    );
    // Large-deformation kinematics: not 10000 times the linear solution.
    let mut linear = linear_solution();
    for u in &mut linear.steps[0].result.displacements {
        *u = u.map(|value| 1e4 * value);
    }
    assert!(displacement_difference(&looped, &linear) > 1e-4);
}
