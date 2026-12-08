//! `*RIGID BODY`: known answers through the in-process entry point, and the card in the
//! reader. What ccx-rs does not handle is an error naming it
//! (ADR 0002).

mod common;

use common::contact::assert_check_passes;
use common::in_memory::{assert_fails_with, solve_stored_deck, solve_text, succeeded};

/// A unit cube of one C3D8 element, the node 9 above the centre of its top face and the node
/// 10 away from it. The cards of `before` stand before the step, those of `step` in it.
fn cube(before: &str, step: &str) -> String {
    format!(
        "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,.5,.5,2
10,3,4,5
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*NSET,NSET=BOTTOM
1,2,3,4
*NSET,NSET=TOP
5,6,7,8
*NSET,NSET=CUBE
BOTTOM,TOP
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
{before}*STEP
*STATIC
{step}*END STEP
"
    )
}

/// Line number of the first card put in at `before`.
const BEFORE_LINE: usize = 24;

const TOP_IS_RIGID: &str = "*RIGID BODY,NSET=TOP,REF NODE=9,ROT NODE=10\n";
const BOTTOM_IS_FIXED: &str = "*BOUNDARY\nBOTTOM,1,3\n";

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[test]
fn a_moment_on_the_rotation_node_bends_a_beam_as_beam_theory_says() {
    // tests/decks/rigid_body_moment.inp: a beam of 1 x 1 x 4 with Poisson's ratio zero, its
    // end face rigid, the moment 100 about x on the rotation node 22.
    let (young, length, moment, second_moment) = (210000.0, 4.0, 100.0, 1.0 / 12.0);
    let rotation = moment * length / (young * second_moment);
    let deflection = -moment * length * length / (2.0 * young * second_moment);

    let analysis = succeeded(solve_stored_deck("rigid_body_moment"));

    let result = &analysis.steps[0].result;
    let close = |actual: [f64; 3], expected: [f64; 3]| {
        (0..3).all(|i| (actual[i] - expected[i]).abs() < 1e-9 * rotation)
    };
    let (handle, turn) = (result.displacements[21], result.displacements[22]);
    assert!(close(turn, [rotation, 0.0, 0.0]), "{turn:?}");
    assert!(close(handle, [0.0, deflection, 0.0]), "{handle:?}");
    // The end face stays plane: node 7 lies at (1/2, 1/2, 0) from the reference node.
    let corner = result.displacements[7];
    let expected = [0.0, deflection, 0.5 * rotation];
    assert!(close(corner, expected), "{corner:?}");
    // The bending stress −M·y/I at the integration points, y = ±1/(2√3) from the axis.
    let stress = moment / second_moment / (2.0 * 3.0_f64.sqrt());
    for point in result.integration_points.iter().flatten() {
        assert!((point.stress[2].abs() - stress).abs() < 1e-8 * stress);
        for i in [0, 1, 3, 4, 5] {
            assert!(point.stress[i].abs() < 1e-8 * stress, "{:?}", point.stress);
        }
    }
}

#[test]
fn a_body_that_is_rigid_as_a_whole_moves_with_its_two_nodes_without_stress() {
    let (translation, rotation) = ([0.01, -0.02, 0.03], [0.001, 0.002, -0.003]);
    let rigid = "*RIGID BODY,NSET=CUBE,REF NODE=9,ROT NODE=10\n";
    let moved = "*BOUNDARY\n9,1,1,0.01\n9,2,2,-0.02\n9,3,3,0.03\n\
                 10,1,1,0.001\n10,2,2,0.002\n10,3,3,-0.003\n";

    let analysis = succeeded(solve_text("rigid.inp", &cube(rigid, moved)));

    let result = &analysis.steps[0].result;
    let corners = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    for (index, at) in corners.iter().enumerate() {
        let arm = [at[0] - 0.5, at[1] - 0.5, at[2] - 2.0];
        let turned = cross(rotation, arm);
        let actual = result.displacements[index + 1];
        for i in 0..3 {
            let expected = translation[i] + turned[i];
            assert!((actual[i] - expected).abs() < 1e-14, "node {}", index + 1);
        }
    }
    for point in result.integration_points.iter().flatten() {
        assert!(point.stress.iter().all(|s| s.abs() < 1e-8), "{point:?}");
    }
}

#[test]
fn a_force_on_the_reference_node_is_carried_by_the_supports() {
    let load = "*CLOAD\n9,1,30.\n9,3,-70.\n";
    let deck = cube(&format!("{TOP_IS_RIGID}{BOTTOM_IS_FIXED}"), load);

    let analysis = succeeded(solve_text("force.inp", &deck));

    let result = &analysis.steps[0].result;
    let reaction: [f64; 3] =
        std::array::from_fn(|i| (1..=4).map(|node| result.forces[node][i]).sum::<f64>());
    for (actual, expected) in reaction.iter().zip([-30.0, 0.0, 70.0]) {
        assert!((actual - expected).abs() < 1e-9, "{reaction:?}");
    }
    // The force acts a unit above the top face, so it also turns the body about y.
    assert!(result.displacements[10][1] > 1e-6);
    assert!(result.displacements[9][0] > result.displacements[7][0]);
}

#[test]
fn a_rigid_body_may_name_a_node_set_that_is_defined_after_it() {
    let late = "*RIGID BODY,NSET=LATE,REF NODE=9,ROT NODE=10\n*NSET,NSET=LATE\n5,6,7,8\n";
    assert_check_passes("rigid_late_set", &cube(late, ""));
}

#[test]
fn a_rigid_body_keeps_its_node_distances_after_a_finite_rotation() {
    // The top face is twisted by 0.4 rad about z against the fixed bottom face. An MPC that
    // stays linearised at the input coordinates would stretch the diagonals of the top face
    // by the factor √(1 + 0.4²), 7.7 %.
    let twist = "*BOUNDARY\n10,1,2\n10,3,3,0.4\n";
    let deck = cube(&format!("{TOP_IS_RIGID}{BOTTOM_IS_FIXED}"), twist);
    let deck = deck.replace("*STEP\n", "*STEP,NLGEOM\n");

    let analysis = succeeded(solve_text("twist.inp", &deck));

    let displacements = &analysis.steps[0].result.displacements;
    let corners = [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let moved: Vec<[f64; 3]> = (5..=8)
        .map(|node| std::array::from_fn(|i| corners[node - 5][i] + displacements[node][i]))
        .collect();
    let distance = |a: [f64; 3], b: [f64; 3]| {
        let squares = (0..3).map(|i| (a[i] - b[i]).powi(2));
        squares.sum::<f64>().sqrt()
    };
    for first in 0..4 {
        for second in first + 1..4 {
            let before = distance(corners[first], corners[second]);
            let after = distance(moved[first], moved[second]);
            assert!(
                (after - before).abs() < 1e-12,
                "nodes {} and {}: {before} apart before, {after} after",
                first + 5,
                second + 5
            );
        }
    }
    // The face has turned by the angle on the rotation node about the reference node,
    // which stays on the axis above the centre of the face.
    assert!((displacements[10][2] - 0.4).abs() < 1e-15);
    let (sin, cos) = 0.4_f64.sin_cos();
    let centre = [0.5 + displacements[9][0], 0.5 + displacements[9][1]];
    for (corner, moved) in corners.iter().zip(&moved) {
        let arm = [corner[0] - 0.5, corner[1] - 0.5];
        let expected = [
            centre[0] + cos * arm[0] - sin * arm[1],
            centre[1] + sin * arm[0] + cos * arm[1],
        ];
        assert!((moved[0] - expected[0]).abs() < 1e-12, "{moved:?}");
        assert!((moved[1] - expected[1]).abs() < 1e-12, "{moved:?}");
    }
}

#[test]
fn a_rigid_body_whose_reference_node_another_mpc_governs_is_an_error_in_a_nonlinear_step() {
    // ccx makes the MPCs anew in every iteration then (cascade.c, `icascade` 2).
    let tied = "*EQUATION\n2\n9,1,1.,2,1,-1.\n";
    let deck = cube(&format!("{TOP_IS_RIGID}{tied}{BOTTOM_IS_FIXED}"), "");
    assert_check_passes("rigid_tied", &deck);

    let nonlinear = deck.replace("*STEP\n", "*STEP,NLGEOM\n");
    assert_fails_with(
        solve_text("nlgeom.inp", &nonlinear),
        &[
            "node 9 in direction 1",
            "the nonlinear MPC of a *RIGID BODY or a *COUPLING with *KINEMATIC",
            "depend on each other",
            "nonlinear step",
        ],
    );
}

#[test]
fn a_rigid_body_in_a_deck_with_a_contact_pair_is_an_error() {
    let cards = "\
*SURFACE,NAME=SLAVE
2,S1
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
*NODE
20,.5,.5,3
21,5,5,5
*RIGID BODY,NSET=UNDER,REF NODE=20,ROT NODE=21
";
    assert_fails_with(
        solve_text("contact.inp", &common::contact::two_cubes(cards, "")),
        &[
            "*RIGID BODY is not supported in a deck with a *CONTACT PAIR",
            &format!("line {}", common::contact::CONTACT_LINE + 10),
        ],
    );
}

#[test]
fn a_rigid_body_inside_a_step_is_an_error() {
    assert_fails_with(
        solve_text("in_step.inp", &cube(BOTTOM_IS_FIXED, TOP_IS_RIGID)),
        &[
            "*RIGID BODY must be placed before the first *STEP",
            &format!("line {}", BEFORE_LINE + 4),
        ],
    );
}

#[test]
fn what_a_rigid_body_card_asks_for_beyond_its_three_parameters_is_an_error() {
    let line = format!("line {BEFORE_LINE}");
    let cases = [
        (
            "*RIGID BODY,ELSET=EALL,REF NODE=9,ROT NODE=10\n",
            "ELSET",
            line.as_str(),
        ),
        (
            "*RIGID BODY,PINNSET=TOP,REF NODE=9,ROT NODE=10\n",
            "PINNSET",
            &line,
        ),
        (
            "*RIGID BODY,NSET=TOP,ROT NODE=10\n",
            "*RIGIDBODY requires REFNODE=",
            &line,
        ),
        (
            "*RIGID BODY,NSET=TOP,REF NODE=9\n",
            "*RIGIDBODY requires ROTNODE=",
            &line,
        ),
        (
            "*RIGID BODY,REF NODE=9,ROT NODE=10\n",
            "*RIGIDBODY requires NSET=",
            &line,
        ),
        (
            "*RIGID BODY,NSET=NONE,REF NODE=9,ROT NODE=10\n",
            "node set NONE is not defined",
            &line,
        ),
        (
            "*RIGID BODY,NSET=TOP,REF NODE=11,ROT NODE=10\n",
            "REF NODE=11: node 11 is not defined",
            &line,
        ),
        (
            "*RIGID BODY,NSET=TOP,REF NODE=9,ROT NODE=N10\n",
            "ROT NODE=N10 is not a positive node number",
            &line,
        ),
        (
            "*RIGID BODY,NSET=TOP,REF NODE=9,ROT NODE=9\n",
            "node 9 is both the REF NODE and the ROT NODE",
            &line,
        ),
        (
            "*RIGID BODY,NSET=TOP,REF NODE=9,ROT NODE=10\n5,6\n",
            "unexpected data line for *RIGIDBODY",
            &format!("line {}", BEFORE_LINE + 1),
        ),
    ];
    for (card, message, line) in cases {
        let result = solve_text("card.inp", &cube(card, ""));
        assert_fails_with(result, &[message, line]);
    }
}

#[test]
fn a_rigid_body_node_that_another_constraint_card_already_governs_is_an_error() {
    let equation = "*EQUATION\n2\n7,2,1.,3,2,-1.\n";
    assert_fails_with(
        solve_text("taken.inp", &cube(&format!("{equation}{TOP_IS_RIGID}"), "")),
        &[
            "node 7 of the rigid body is the dependent DOF of an equation in direction 2",
            &format!("line {}", BEFORE_LINE + 3),
        ],
    );
    let transform = "*TRANSFORM,NSET=TOP\n1,1,0,-1,1,0\n";
    assert_fails_with(
        solve_text(
            "turned.inp",
            &cube(&format!("{transform}{TOP_IS_RIGID}"), ""),
        ),
        &[
            "node 5 of the rigid body has a *TRANSFORM",
            &format!("line {}", BEFORE_LINE + 2),
        ],
    );
    // As in ccx, which stops in cascade.c.
    let fixed = "*BOUNDARY\n7,3,3\n";
    let deck = cube(&format!("{TOP_IS_RIGID}{BOTTOM_IS_FIXED}{fixed}"), "");
    assert_fails_with(
        solve_text("fixed.inp", &deck),
        &["node 7 in direction 3 is the dependent DOF of an equation"],
    );
}
