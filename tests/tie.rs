//! `*TIE`: known answers through the in-process entry point, and the card in the reader.
//! What ccx-rs does not handle is an error naming it (ADR 0002).

mod common;

use ccx_rs::Diagnostic;
use common::contact::{CONTACT_LINE, assert_check_passes, two_cubes};
use common::in_memory::{assert_fails_with, solve_text, succeeded};

const SLAVE: &str = "*SURFACE,NAME=SLAVE,TYPE=NODE\n11\n12\n13\n14\n";
const TIE: &str = "*TIE,NAME=T1\nSLAVE,MASTER\n";

fn tied(cards: &str) -> String {
    two_cubes(&format!("{SLAVE}{cards}"), "")
}

fn warnings(diagnostics: &[Diagnostic]) -> Vec<&str> {
    let warnings = diagnostics
        .iter()
        .filter_map(|diagnostic| match diagnostic {
            Diagnostic::Warning(message) => Some(message.as_str()),
            Diagnostic::Info(_) => None,
        });
    warnings.collect()
}

#[test]
fn two_matching_meshes_tied_together_give_the_result_of_the_single_mesh() {
    // The single mesh: the upper cube stands on the nodes 5 to 8 of the lower one.
    let single = two_cubes("", "").replace("2,11,12,13,14,", "2,5,6,7,8,");
    let single = succeeded(solve_text("single.inp", &single));
    let tied = succeeded(solve_text("tied.inp", &tied(TIE)));

    let (single, tied) = (&single.steps[0].result, &tied.steps[0].result);
    let largest = (single.displacements.iter().flatten()).fold(0.0_f64, |m, u| m.max(u.abs()));
    assert!(largest > 1e-4);
    let close = |a: [f64; 3], b: [f64; 3]| (0..3).all(|i| (a[i] - b[i]).abs() < 1e-7 * largest);
    for node in (1..=8).chain(15..=18) {
        let (expected, actual) = (single.displacements[node], tied.displacements[node]);
        assert!(
            close(actual, expected),
            "node {node}: {actual:?} vs {expected:?}"
        );
    }
    for (slave, master) in (11..=14).zip(5..=8) {
        let (expected, actual) = (single.displacements[master], tied.displacements[slave]);
        assert!(
            close(actual, expected),
            "node {slave}: {actual:?} vs {expected:?}"
        );
    }
}

/// A unit cube of one C3D8 element under a block of 2 x 2 elements, whose nine lower nodes
/// are tied to the top of the cube; the top of the block is pulled with the traction 100.
/// Every slave face lies in the one master face, so the tied meshes can stretch uniformly.
const REFINED_BLOCK_ON_A_CUBE: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
11,0,0,1
12,.5,0,1
13,1,0,1
14,0,.5,1
15,.5,.5,1
16,1,.5,1
17,0,1,1
18,.5,1,1
19,1,1,1
21,0,0,2
22,.5,0,2
23,1,0,2
24,0,.5,2
25,.5,.5,2
26,1,.5,2
27,0,1,2
28,.5,1,2
29,1,1,2
*ELEMENT,TYPE=C3D8,ELSET=LOWER
1,1,2,3,4,5,6,7,8
*ELEMENT,TYPE=C3D8,ELSET=UPPER
2,11,12,15,14,21,22,25,24
3,12,13,16,15,22,23,26,25
4,14,15,18,17,24,25,28,27
5,15,16,19,18,25,26,29,28
*ELSET,ELSET=EALL
LOWER,UPPER
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=MASTER
1,S2
*SURFACE,NAME=SLAVE
UPPER,S1
*TIE,NAME=T1
SLAVE,MASTER
*BOUNDARY
1,1,3
2,2,3
3,3,3
4,3,3
*STEP
*STATIC
*DLOAD
UPPER,P2,-100.
*END STEP
";

#[test]
fn a_refined_mesh_tied_to_a_coarse_one_stretches_uniformly_under_a_uniform_traction() {
    let analysis = succeeded(solve_text("patch.inp", REFINED_BLOCK_ON_A_CUBE));

    assert!(warnings(&analysis.diagnostics).is_empty());
    let (young, poisson, traction) = (210000.0, 0.3, 100.0);
    let strain = traction / young;
    let result = &analysis.steps[0].result;
    let coordinates = REFINED_BLOCK_ON_A_CUBE.lines().skip(1).take(26);
    for line in coordinates {
        let fields: Vec<f64> = line.split(',').map(|f| f.parse().unwrap()).collect();
        let (node, [x, y, z]) = (fields[0] as usize, [fields[1], fields[2], fields[3]]);
        let expected = [-poisson * strain * x, -poisson * strain * y, strain * z];
        let actual = result.displacements[node];
        for i in 0..3 {
            let error = (actual[i] - expected[i]).abs();
            assert!(
                error < 1e-7 * strain,
                "node {node}: {actual:?} vs {expected:?}"
            );
        }
    }
    for point in result.integration_points.iter().flatten() {
        let expected = [0.0, 0.0, traction, 0.0, 0.0, 0.0];
        for i in 0..6 {
            let error = (point.stress[i] - expected[i]).abs();
            assert!(error < 1e-6 * traction, "{:?}", point.stress);
        }
    }
}

#[test]
fn a_tie_is_read_wherever_its_card_stands_before_the_first_step() {
    let deck = two_cubes(&format!("{SLAVE}{TIE}"), "");
    let moved = deck.replace(TIE, "");
    assert_ne!(moved, deck);
    assert_check_passes("tie_first", &format!("{TIE}{moved}"));
}

#[test]
fn a_tie_with_a_tolerance_and_without_adjusting_is_in_scope() {
    let tie = "*TIE,NAME=T1,POSITION TOLERANCE=0.1,ADJUST=NO\nSLAVE,MASTER\n";
    assert_check_passes("tie_options", &tied(tie));
}

#[test]
fn an_unreferenced_surface_interaction_leaves_a_tied_deck_linear() {
    let interaction = "\
*SURFACE INTERACTION,NAME=SI1
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED
1.e7
*FRICTION
1.e30,1.e7
";
    let analysis = succeeded(solve_text("si.inp", &tied(&format!("{TIE}{interaction}"))));
    let plain = succeeded(solve_text("plain.inp", &tied(TIE)));

    let [attempt] = &analysis.attempts[..] else {
        panic!("{:?}", analysis.attempts);
    };
    assert_eq!(attempt.iterations, 1);
    common::in_memory::assert_same_results(&analysis, &plain);
}

#[test]
fn a_dof_of_a_slave_node_fixed_in_the_first_step_keeps_its_boundary_condition_with_a_warning() {
    let deck = two_cubes(&format!("{SLAVE}{TIE}"), "*BOUNDARY\n11,1,1,0.002\n");
    let analysis = succeeded(solve_text("fixed.inp", &deck));

    let [warning] = warnings(&analysis.diagnostics)[..] else {
        panic!("{:?}", analysis.diagnostics);
    };
    assert!(warning.contains("*TIE T1"), "{warning}");
    assert!(warning.contains("DOF 1 of node 11"), "{warning}");
    let displacements = &analysis.steps[0].result.displacements;
    assert_eq!(displacements[11][0], 0.002);
    assert!((displacements[5][0] - 0.002).abs() > 1e-4);
    assert!((displacements[11][2] - displacements[5][2]).abs() < 1e-12);
}

#[test]
fn a_cyclic_symmetry_tie_is_an_error_naming_its_epic() {
    let tie = "*TIE,NAME=T1,CYCLIC SYMMETRY\nSLAVE,MASTER\n";
    let line = format!("line {}", CONTACT_LINE + 5);
    assert_fails_with(
        solve_text("cyclic.inp", &tied(tie)),
        &["*TIE, CYCLIC SYMMETRY", "epic K", &line],
    );
}

#[test]
fn a_tie_parameter_that_is_not_handled_is_an_error_naming_it() {
    for (parameters, needle) in [
        ("NAME=T1,MULTISTAGE", "MULTISTAGE"),
        ("NAME=T1,ADJUST=YES", "unsupported *TIE ADJUST=YES"),
        (
            "NAME=T1,POSITION TOLERANCE=WIDE",
            "POSITION TOLERANCE=WIDE is not a number",
        ),
        ("POSITION TOLERANCE=0.1", "*TIE requires NAME="),
    ] {
        let tie = format!("*TIE,{parameters}\nSLAVE,MASTER\n");
        let line = format!("line {}", CONTACT_LINE + 5);
        assert_fails_with(solve_text("tie.inp", &tied(&tie)), &[needle, &line]);
    }
}

#[test]
fn a_tie_needs_one_line_with_a_slave_surface_and_a_master_surface_of_faces() {
    for (data, needle) in [
        (
            "",
            "*TIE needs one data line: slave surface, master surface",
        ),
        ("SLAVE,MASTER\nSLAVE,MASTER\n", "*TIE needs one data line"),
        ("NONE,MASTER\n", "surface NONE is not defined"),
        ("SLAVE,NONE\n", "surface NONE is not defined"),
        (
            "MASTER,SLAVE\n",
            "master surface SLAVE is not a surface of element faces",
        ),
    ] {
        let tie = format!("*TIE,NAME=T1\n{data}");
        assert_fails_with(solve_text("tie.inp", &tied(&tie)), &[needle]);
    }
}

#[test]
fn a_slave_node_with_a_transform_and_a_boundary_condition_in_the_first_step_is_an_error() {
    let transform = "*NSET,NSET=TURNED\n11\n*TRANSFORM,NSET=TURNED\n1,1,0,-1,1,0\n";
    let deck = two_cubes(
        &format!("{SLAVE}{transform}{TIE}"),
        "*BOUNDARY\n11,1,1,0.002\n",
    );
    assert_fails_with(
        solve_text("turned.inp", &deck),
        &["*TIE T1", "slave node 11", "*TRANSFORM"],
    );

    let free = two_cubes(&format!("{SLAVE}{transform}{TIE}"), "");
    succeeded(solve_text("free.inp", &free));
}

#[test]
fn a_tie_inside_a_step_is_an_error() {
    let deck = two_cubes(SLAVE, TIE);
    assert_fails_with(
        solve_text("late.inp", &deck),
        &["*TIE must be placed before the first *STEP"],
    );
}
