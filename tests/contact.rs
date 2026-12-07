//! Surface-to-surface penalty contact through the in-process entry point.

mod common;

use common::in_memory::{solve_stored_deck, solve_text, succeeded};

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

/// The deck whose contact opens over a part of the surface, on a ten times steeper
/// pressure-overclosure, ends its step with contact elements in tension: a second increment
/// of a millionth of the step follows, as in ccx, and both are written.
#[test]
fn a_step_that_ends_with_contact_in_tension_is_followed_by_a_zero_size_increment() {
    let analysis = succeeded(solve_stored_deck("contact_tension_at_step_end"));

    let attempts: Vec<(usize, usize, f64)> = analysis
        .attempts
        .iter()
        .map(|a| (a.increment, a.iterations, a.increment_time))
        .collect();
    assert_eq!(attempts, [(1, 32, 1.0), (2, 11, 1e-6)]);
}

/// The same deck under NLGEOM and a hundred times the pressure: in iteration 51 the residual
/// is above its smallest so far while the number of contact elements has stopped changing
/// and the corrections are small. ccx 2.24 removes contact elements at random there (40
/// become 33) and iterates on; ccx-rs reattempts the increment at the same size.
#[test]
fn iterations_stuck_with_a_stable_number_of_contact_elements_are_reattempted() {
    let path = common::repo_path("tests/decks/contact_partial_opening.inp");
    let deck = std::fs::read_to_string(path).unwrap();
    for changed in ["*STEP\n", ",P4,20.\n"] {
        assert!(deck.contains(changed));
    }
    let deck = deck
        .replace("*STEP\n", "*STEP,NLGEOM\n")
        .replace(",P4,20.\n", ",P4,2000.\n");

    let analysis = succeeded(solve_text("job.inp", &deck));

    let attempts: Vec<(usize, usize, bool, f64)> = analysis.attempts[..2]
        .iter()
        .map(|a| (a.attempt, a.iterations, a.converged, a.increment_time))
        .collect();
    assert_eq!(attempts[0], (1, 51, false, 1.0));
    assert_eq!((attempts[1].0, attempts[1].3), (2, 1.0));
}
