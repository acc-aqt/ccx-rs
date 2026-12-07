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

/// A column of two unit cubes (C3D20, E = 210000) clamped at the bottom, whose top is moved
/// by `{TOP}`. `{UPPER}` are the lower nodes of the upper cube and `{TIE}` the cards between
/// the cubes: the cubes share their nodes there, or are tied.
const COLUMN: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,0.5,0,0
10,1,0.5,0
11,0.5,1,0
12,0,0.5,0
13,0.5,0,1
14,1,0.5,1
15,0.5,1,1
16,0,0.5,1
17,0,0,0.5
18,1,0,0.5
19,1,1,0.5
20,0,1,0.5
25,0,0,2
26,1,0,2
27,1,1,2
28,0,1,2
33,0.5,0,2
34,1,0.5,2
35,0.5,1,2
36,0,0.5,2
37,0,0,1.5
38,1,0,1.5
39,1,1,1.5
40,0,1,1.5
105,0,0,1
106,1,0,1
107,1,1,1
108,0,1,1
113,0.5,0,1
114,1,0.5,1
115,0.5,1,1
116,0,0.5,1
*ELEMENT,TYPE=C3D20,ELSET=EALL
1,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
16,17,18,19,20
2,{UPPER},25,26,27,28,{UPPER_MIDSIDE},
33,34,35,36,37,38,39,40
*NSET,NSET=BOTTOM
1,2,3,4,9,10,11,12
*NSET,NSET=TOP
25,26,27,28,33,34,35,36
*BOUNDARY
BOTTOM,1,3
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
{TIE}*STEP
*STATIC
*BOUNDARY
{TOP}
*END STEP
";

const TIE: &str = "\
*SURFACE,NAME=SLAVE
2,S1
*SURFACE,NAME=MASTER
1,S2
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED
{SLOPE}
*FRICTION
1.e30,{SLOPE}
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
";

fn one_block(top: &str) -> ccx_rs::Analysis {
    let deck = COLUMN
        .replace("{UPPER}", "5,6,7,8")
        .replace("{UPPER_MIDSIDE}", "13,14,15,16")
        .replace("{TIE}", "")
        .replace("{TOP}", top);
    succeeded(solve_text("one.inp", &deck))
}

fn two_tied_blocks(top: &str, slope: &str) -> ccx_rs::Analysis {
    let deck = COLUMN
        .replace("{UPPER}", "105,106,107,108")
        .replace("{UPPER_MIDSIDE}", "113,114,115,116")
        .replace("{TIE}", &TIE.replace("{SLOPE}", slope))
        .replace("{TOP}", top);
    succeeded(solve_text("tied.inp", &deck))
}

/// The largest difference of the displacements at the nodes of the lower cube and at the
/// upper nodes of the upper one, and of the stresses, between two analyses of the column.
fn largest_differences(a: &ccx_rs::Analysis, b: &ccx_rs::Analysis) -> (f64, f64) {
    let (a, b) = (&a.steps[0].result, &b.steps[0].result);
    let nodes = (1..=20).chain(25..=28).chain(33..=40);
    let displacement = nodes
        .flat_map(|node| (0..3).map(move |i| (node, i)))
        .map(|(node, i)| (a.displacements[node][i] - b.displacements[node][i]).abs())
        .fold(0.0, f64::max);
    let stresses = |result: &ccx_rs::StepResult| -> Vec<f64> {
        let points = result.integration_points.iter().flatten();
        points.flat_map(|point| point.stress).collect()
    };
    let stress = stresses(a)
        .iter()
        .zip(stresses(b))
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    (displacement, stress)
}

/// Two tied blocks behave as the one block they would be with shared nodes, up to what the
/// penalty springs give way: under tension and under shear (with the bending that comes with
/// it) the stresses reach about 5000, so with a slope of 1e11 in both directions the
/// surfaces part by about 5e-8 against a displacement of 0.01; with a slope a hundred times
/// smaller, a hundred times more.
#[test]
fn two_tied_blocks_under_tension_and_under_shear_behave_as_one_block() {
    let loads = [
        ("tension", "TOP,3,3,0.01"),
        ("shear", "TOP,1,1,0.01\nTOP,2,3,0."),
    ];
    for (load, top) in loads {
        let whole = one_block(top);
        let (displacement, stress) = largest_differences(&two_tied_blocks(top, "1.e11"), &whole);
        assert!(
            displacement < 2e-7,
            "{load}: displacements differ by {displacement:e}"
        );
        assert!(stress < 0.1, "{load}: stresses differ by {stress:e}");

        let (softer, _) = largest_differences(&two_tied_blocks(top, "1.e9"), &whole);
        let ratio = softer / displacement;
        assert!(
            (50.0..200.0).contains(&ratio),
            "{load}: {softer:e} vs {displacement:e}"
        );
    }
}

/// A tied surface carries tension, and its contact elements report the shear stress as the
/// stick slope times the tangential displacement.
#[test]
fn the_contact_elements_of_tied_blocks_carry_tension_and_shear() {
    let lifted = two_tied_blocks("TOP,3,3,0.01", "1.e9");
    let contact = &lifted.steps[0].result.contact;
    assert!(!contact.is_empty());
    for element in contact {
        assert!(
            element.pressure < -100.0 && element.clearance > 0.0,
            "{element:?}"
        );
        assert!(
            (element.pressure + 1e9 * element.clearance).abs() < 1e-6,
            "{element:?}"
        );
    }

    let sheared = two_tied_blocks("TOP,1,1,0.01\nTOP,2,3,0.", "1.e9");
    let contact = &sheared.steps[0].result.contact;
    // The master normal is +z: the first direction ccx reports along is x, the second -y.
    let mean = contact.iter().map(|e| e.shear[0]).sum::<f64>() / contact.len() as f64;
    assert!(mean > 100.0, "mean shear stress {mean}");
    for element in contact {
        for (shear, slip) in element.shear.iter().zip(element.slip) {
            assert!((shear - 1e9 * slip).abs() < 1e-6, "{element:?}");
        }
    }
}
