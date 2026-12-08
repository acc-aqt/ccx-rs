//! `*DISTRIBUTING COUPLING` with its `DCOUP3D` element: known answers through the in-process
//! entry point, and the cards in the reader. What ccx-rs does not handle is an error naming
//! it (ADR 0002).

mod common;

use common::contact::assert_check_passes;
use common::in_memory::{assert_fails_with, solve_text, succeeded};

const COUPLING: &str = "*DISTRIBUTING COUPLING,ELSET=EREF\nTOP,1.\n";

/// A unit cube of one C3D8 element whose top nodes 5 to 8 are coupled to the reference node
/// 9, which carries the load `LOAD` in direction 3. `{cards}` stands before the step.
fn cube(cards: &str, support: &str) -> String {
    format!(
        "\
*ELEMENT,TYPE=DCOUP3D,ELSET=EREF
2,9
*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,3.,4.,5.
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
{cards}*NSET,NSET=TOP
5,6,7,8
*BOUNDARY
{support}*STEP
*STATIC
*CLOAD
9,3,{LOAD}
*END STEP
"
    )
}

const LOAD: f64 = 100.0;
/// The supports of a cube that is free to contract sideways.
const STATICALLY_DETERMINATE: &str = "1,1,3\n2,2,3\n3,3,3\n4,3,3\n";
const CLAMPED: &str = "1,1,3\n2,1,3\n3,1,3\n4,1,3\n";

#[test]
fn a_load_on_the_reference_node_stretches_a_cube_coupled_with_equal_weights_uniformly() {
    let analysis = succeeded(solve_text(
        "cube.inp",
        &cube(COUPLING, STATICALLY_DETERMINATE),
    ));

    let (young, poisson) = (210000.0, 0.3);
    let strain = LOAD / young;
    let result = &analysis.steps[0].result;
    for point in result.integration_points.iter().flatten() {
        let expected = [0.0, 0.0, LOAD, 0.0, 0.0, 0.0];
        for i in 0..6 {
            let error = (point.stress[i] - expected[i]).abs();
            assert!(error < 1e-9 * LOAD, "{:?}", point.stress);
        }
    }
    // The reference node moves as the mean of the top nodes, which is the centre of the top.
    let expected = [-poisson * strain * 0.5, -poisson * strain * 0.5, strain];
    let actual = result.displacements[9];
    for i in 0..3 {
        let error = (actual[i] - expected[i]).abs();
        assert!(error < 1e-9 * strain, "{actual:?} vs {expected:?}");
    }
}

#[test]
fn the_load_on_the_reference_node_reaches_the_coupled_nodes_in_proportion_to_their_weights() {
    let coupling = "*DISTRIBUTING COUPLING,ELSET=EREF\n5,1.\n6,2.\n7,3.\n8,-1.\n";
    let analysis = succeeded(solve_text("cube.inp", &cube(coupling, CLAMPED)));

    let result = &analysis.steps[0].result;
    let weights = [(5, 1.0), (6, 2.0), (7, 3.0), (8, -1.0)];
    for (node, weight) in weights {
        let expected = [0.0, 0.0, LOAD * weight / 5.0];
        let actual = result.forces[node];
        for i in 0..3 {
            let error = (actual[i] - expected[i]).abs();
            assert!(error < 1e-9 * LOAD, "node {node}: {actual:?}");
        }
    }
    let weighted = |i: usize| -> f64 {
        let displacements = weights.map(|(node, weight)| weight * result.displacements[node][i]);
        displacements.iter().sum::<f64>() / 5.0
    };
    let reference = result.displacements[9];
    assert!(reference[2] > 1e-5, "{reference:?}");
    for i in 0..3 {
        let error = (reference[i] - weighted(i)).abs();
        assert!(error < 1e-9 * reference[2], "{reference:?}");
    }
}

#[test]
fn a_coupling_is_read_before_the_sets_and_nodes_it_names_are_defined() {
    // In `cube` the DCOUP3D element stands before its node and the coupling before its set.
    assert_check_passes("coupling_first", &cube(COUPLING, CLAMPED));
}

#[test]
fn a_solid_section_on_the_coupling_element_is_accepted() {
    let section = "*SOLID SECTION,ELSET=EREF,MATERIAL=STEEL\n";
    let with = succeeded(solve_text(
        "with.inp",
        &cube(&format!("{COUPLING}{section}"), CLAMPED),
    ));
    let without = succeeded(solve_text("without.inp", &cube(COUPLING, CLAMPED)));

    common::in_memory::assert_same_results(&with, &without);
}

fn assert_rejected(cards: &str, needles: &[&str]) {
    assert_fails_with(solve_text("cube.inp", &cube(cards, CLAMPED)), needles);
}

#[test]
fn a_coupling_names_the_set_of_one_coupling_element() {
    assert_rejected(
        "*DISTRIBUTING COUPLING\nTOP,1.\n",
        &["*DISTRIBUTINGCOUPLING", "ELSET"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=NONE\nTOP,1.\n",
        &["element set NONE is not defined"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EALL\nTOP,1.\n",
        &["element 1 is not a DCOUP3D element"],
    );
    let two = "*ELEMENT,TYPE=DCOUP3D,ELSET=EREF\n3,9\n";
    assert_rejected(
        &format!("{two}{COUPLING}"),
        &["element set EREF must hold one element"],
    );
}

#[test]
fn a_parameter_the_coupling_does_not_have_is_an_error() {
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF,ORIENTATION=OR1\nTOP,1.\n",
        &["ORIENTATION"],
    );
}

#[test]
fn a_coupling_needs_nodes_with_weights() {
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\n",
        &["at least one coupled node"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\nTOP\n",
        &["expected a node or node set and its weight"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\n12,1.\n",
        &["node 12 is not defined"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\nLID,1.\n",
        &["node set LID is not defined"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\n5,0.\n6,1.\n",
        &["the weight of node 5", "is zero"],
    );
}

#[test]
fn a_node_coupled_twice_by_one_card_is_an_error() {
    // ccx 2.24 keeps both terms and then loses a part of the load.
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\nTOP,1.\n7,2.\n",
        &["node 7 is listed twice"],
    );
    assert_rejected(
        "*DISTRIBUTING COUPLING,ELSET=EREF\nTOP,1.\n9,2.\n",
        &["the reference node 9 is one of the coupled nodes"],
    );
}

#[test]
fn the_first_coupled_node_cannot_be_the_dependent_node_of_another_constraint() {
    let equation = "*EQUATION\n2\n5,2,1.,6,2,-1.\n";
    assert_rejected(
        &format!("{equation}{COUPLING}"),
        &["DOF 2 of node 5", "already the dependent DOF"],
    );
    let second =
        "*ELEMENT,TYPE=DCOUP3D,ELSET=EREF2\n3,9\n*DISTRIBUTING COUPLING,ELSET=EREF2\n5,1.\n6,1.\n";
    assert_rejected(&format!("{COUPLING}{second}"), &["DOF 1 of node 5"]);
}

#[test]
fn a_coupling_in_a_step_is_an_error() {
    let deck = cube("", CLAMPED).replace("*CLOAD", &format!("{COUPLING}*CLOAD"));
    assert_fails_with(
        solve_text("cube.inp", &deck),
        &["*DISTRIBUTING COUPLING must be placed before the first *STEP"],
    );
}

#[test]
fn a_coupling_element_is_no_solid_element() {
    assert_rejected(
        "*ELEMENT,TYPE=DCOUP3D,ELSET=EREF\n3,9,8\n",
        &["element 3 needs 1 node"],
    );
    assert_rejected(
        "*ELEMENT,TYPE=DCOUP3D\n1,9\n",
        &["element 1 is defined twice"],
    );
    assert_rejected(
        &format!("{COUPLING}*SURFACE,NAME=S\nEREF,S1\n"),
        &["element set EREF holds the DCOUP3D element 2"],
    );
    let print = "*EL PRINT,ELSET=EREF\nS\n*CLOAD";
    assert_fails_with(
        solve_text(
            "cube.inp",
            &cube(COUPLING, CLAMPED).replace("*CLOAD", print),
        ),
        &["element set EREF holds the DCOUP3D element 2"],
    );
    let load = "*DLOAD\nEREF,P1,1.\n*CLOAD";
    assert_fails_with(
        solve_text("cube.inp", &cube(COUPLING, CLAMPED).replace("*CLOAD", load)),
        &["element set EREF holds the DCOUP3D element 2"],
    );
}
