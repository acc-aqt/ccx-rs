//! Surface-to-surface penalty contact through the in-process entry point.

mod common;

use common::in_memory::{assert_fails_with, solve_stored_deck, solve_text, succeeded};

/// The contact patch test: a block of 3x3 C3D8 elements pressed with the pressure 100 onto a
/// block of 2x2, both 1 x 1 x 0.5 of the same material (E = 210000) and free to widen. The
/// pressure crosses the non-matching meshes as it is: the stress is uniaxial and uniform, and
/// the blocks close in on each other by the pressure over the slope 1e7 of the
/// pressure-overclosure.
#[test]
fn a_uniform_pressure_crosses_two_non_matching_meshes_unchanged() {
    let analysis = succeeded(solve_stored_deck("contact_c3d8_nonmatching"));

    let iterations: Vec<usize> = analysis.attempts.iter().map(|a| a.iterations).collect();
    assert_eq!(iterations, [2]);
    let result = &analysis.steps[0].result;
    assert_eq!(result.integration_points.len(), 4 + 9);
    for point in result.integration_points.iter().flatten() {
        let expected = [0.0, 0.0, -100.0, 0.0, 0.0, 0.0];
        for (actual, expected) in point.stress.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-6, "{:?}", point.stress);
        }
    }
    // Node 132 is a corner of the loaded face, at (1, 1, 1).
    let shortening = 2.0 * 100.0 * 0.5 / 210000.0;
    let overclosure = 100.0 / 1e7;
    let top = result.displacements[132][2];
    assert!(
        (top + shortening + overclosure).abs() < 1e-11,
        "{top:e} vs {:e}",
        -shortening - overclosure
    );
}

/// In the same patch test every contact element carries the pressure 100 at the clearance
/// -100 / 1e7, and the springs together hold half the pressure times the overclosure on the
/// contact area 1.
#[test]
fn the_contact_elements_of_the_patch_test_carry_the_uniform_pressure() {
    let analysis = succeeded(solve_stored_deck("contact_c3d8_nonmatching"));

    let contact = &analysis.steps[0].result.contact;
    assert!(!contact.is_empty());
    for element in contact {
        assert!((101..=109).contains(&element.element), "{element:?}");
        assert_eq!(element.face, 1);
        assert!((element.pressure - 100.0).abs() < 1e-6, "{element:?}");
        assert!((element.clearance + 1e-5).abs() < 1e-13, "{element:?}");
        assert_eq!((element.slip, element.shear), ([0.0; 2], [0.0; 2]));
    }
    let energy: f64 = contact.iter().map(|element| element.energy).sum();
    assert!((energy - 0.5 * 100.0 * 1e-5).abs() < 1e-10, "{energy:e}");
}

/// With a ten times steeper pressure-overclosure the deck whose contact opens over a part of
/// the surface ends its step with contact elements in tension. ccx appends a zero-size
/// increment there; ccx-rs has not ported that and says so.
#[test]
fn a_run_that_reaches_a_rule_that_is_not_ported_stops_naming_the_rule() {
    let path = common::repo_path("tests/decks/contact_partial_opening.inp");
    let deck = std::fs::read_to_string(path).unwrap();
    let behavior = "PRESSURE-OVERCLOSURE=LINEAR\n1.e6\n";
    assert!(deck.contains(behavior));
    let steeper = deck.replace(behavior, "PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n");

    assert_fails_with(
        solve_text("job.inp", &steeper),
        &[
            "*ERROR in step 1, increment 1",
            "tension in the contact area at the end of the step",
            "zero-size increment",
            "not ported",
        ],
    );
}
