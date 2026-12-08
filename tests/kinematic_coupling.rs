//! `*COUPLING` with `*KINEMATIC`: known answers through the in-process entry point, and the
//! cards in the reader. What ccx-rs does not handle is an
//! error naming it (ADR 0002).

mod common;

use common::contact::assert_check_passes;
use common::in_memory::{assert_fails_with, assert_same_results, solve_text, succeeded};

/// A unit cube of one C3D8 element and the node 9 above the centre of its top face, the
/// surface TOP (nodes 5 to 8). The cards of `before` stand before the step, those of `step`
/// in it.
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
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*NSET,NSET=BOTTOM
1,2,3,4
*NSET,NSET=REF
9
*SURFACE,NAME=TOP
1,S2
*SURFACE,NAME=TOPNODES,TYPE=NODE
8
7
6
5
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
const BEFORE_LINE: usize = 28;

const TOP_FOLLOWS: &str = "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1\n*KINEMATIC\n1,3\n";
const BOTTOM_IS_FIXED: &str = "*BOUNDARY\nBOTTOM,1,3\n";

const CORNERS: [[f64; 3]; 8] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [1.0, 1.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [1.0, 0.0, 1.0],
    [1.0, 1.0, 1.0],
    [0.0, 1.0, 1.0],
];

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Asserts that every node of the cube moved by `translation` and by `rotation` about the
/// reference node, and that the cube is free of stress.
fn assert_cube_moved_rigidly(
    result: &ccx_rs::StepResult,
    translation: [f64; 3],
    rotation: [f64; 3],
) {
    for (index, at) in CORNERS.iter().enumerate() {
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
fn a_boundary_on_dofs_4_to_6_of_the_reference_node_turns_the_surface_about_it() {
    // Nothing but the coupling holds the cube, so it follows the surface without stress.
    let (translation, rotation) = ([0.01, -0.02, 0.03], [0.001, 0.002, -0.003]);
    let moved = "*BOUNDARY\n9,1,1,0.01\n9,2,2,-0.02\n9,3,3,0.03\n\
                 9,4,4,0.001\n9,5,5,0.002\n9,6,6,-0.003\n";

    let analysis = succeeded(solve_text("turned.inp", &cube(TOP_FOLLOWS, moved)));

    let result = &analysis.steps[0].result;
    assert_cube_moved_rigidly(result, translation, rotation);
    assert_eq!(result.displacements[9], translation);
}

#[test]
fn a_boundary_range_across_dofs_3_and_4_is_split_between_translation_and_rotation() {
    let moved = "*BOUNDARY\n9,1,5\n9,6,6,0.01\n";

    let analysis = succeeded(solve_text("hinge.inp", &cube(TOP_FOLLOWS, moved)));

    assert_cube_moved_rigidly(&analysis.steps[0].result, [0.0; 3], [0.0, 0.0, 0.01]);
}

#[test]
fn a_load_on_dofs_4_to_6_of_the_reference_node_is_a_moment_the_supports_carry() {
    let moment = [40.0, 0.0, -25.0];
    let load = "*CLOAD\n9,4,40.\n9,6,-25.\n";
    let deck = cube(&format!("{TOP_FOLLOWS}{BOTTOM_IS_FIXED}"), load);

    let analysis = succeeded(solve_text("moment.inp", &deck));

    let result = &analysis.steps[0].result;
    let mut force = [0.0; 3];
    let mut about_reference = [0.0; 3];
    for node in 1..=4 {
        let at = CORNERS[node - 1];
        let arm = [at[0] - 0.5, at[1] - 0.5, at[2] - 2.0];
        let turning = cross(arm, result.forces[node]);
        for i in 0..3 {
            force[i] += result.forces[node][i];
            about_reference[i] += turning[i];
        }
    }
    for i in 0..3 {
        assert!(force[i].abs() < 1e-9, "{force:?}");
        assert!(
            (about_reference[i] + moment[i]).abs() < 1e-9,
            "{about_reference:?}"
        );
    }
    // The surface turns with the moment about x; the reference node does not move sideways
    // under a pure moment about the axis through it.
    assert!(result.displacements[8][2] > result.displacements[5][2]);
}

#[test]
fn the_reference_node_may_be_a_node_set_of_one_node_and_the_surface_one_of_nodes() {
    let by_name = "*COUPLING,REF NODE=REF,SURFACE=TOPNODES,CONSTRAINT NAME=C1\n*KINEMATIC\n1,3\n";
    let load = "*CLOAD\n9,2,30.\n9,5,-70.\n";
    let solve = |coupling: &str| {
        let deck = cube(&format!("{coupling}{BOTTOM_IS_FIXED}"), load);
        succeeded(solve_text("named.inp", &deck))
    };

    assert_same_results(&solve(by_name), &solve(TOP_FOLLOWS));
}

#[test]
fn all_three_local_directions_of_an_orientation_hold_the_surface_as_the_global_ones_do() {
    let (translation, rotation) = ([0.01, -0.02, 0.03], [0.001, 0.002, -0.003]);
    let moved = "*BOUNDARY\n9,1,1,0.01\n9,2,2,-0.02\n9,3,3,0.03\n\
                 9,4,4,0.001\n9,5,5,0.002\n9,6,6,-0.003\n";
    let systems = [
        "*ORIENTATION,NAME=OR\n3,2,2,4,-3.5,-2.5\n",
        "*ORIENTATION,NAME=OR,SYSTEM=CYLINDRICAL\n2,.3,0,2,.3,1\n",
    ];
    for system in systems {
        let coupling = "*COUPLING,REF NODE=9,SURFACE=TOP,ORIENTATION=OR,CONSTRAINT NAME=C1\n\
                        *KINEMATIC\n1,2\n3\n";

        let deck = cube(&format!("{system}{coupling}"), moved);
        let analysis = succeeded(solve_text("oriented.inp", &deck));

        assert_cube_moved_rigidly(&analysis.steps[0].result, translation, rotation);
    }
}

#[test]
fn only_the_tangential_direction_of_a_cylindrical_system_carries_a_torque() {
    // The axis runs through the reference node. The surface follows it around the axis
    // only, so a force or a moment across the axis on the reference node meets no
    // stiffness, and the torque arrives at the supports.
    let coupling = "*ORIENTATION,NAME=CYL,SYSTEM=CYLINDRICAL\n.5,.5,0,.5,.5,1\n\
                    *COUPLING,REF NODE=9,SURFACE=TOP,ORIENTATION=CYL,CONSTRAINT NAME=C1\n\
                    *KINEMATIC\n2\n";
    let step = "*BOUNDARY\n9,1,5\n*CLOAD\n9,6,12.\n";
    let deck = cube(&format!("{coupling}{BOTTOM_IS_FIXED}"), step);

    let analysis = succeeded(solve_text("torque.inp", &deck));

    let result = &analysis.steps[0].result;
    let torque: f64 = (1..=4)
        .map(|node| {
            let at = CORNERS[node - 1];
            cross([at[0] - 0.5, at[1] - 0.5, 0.0], result.forces[node])[2]
        })
        .sum();
    assert!((torque + 12.0).abs() < 1e-9, "{torque}");
    // By symmetry the corners of the top face turn about the axis by the same amount.
    let turn = |node: usize| {
        let at = CORNERS[node - 1];
        cross([at[0] - 0.5, at[1] - 0.5, 0.0], result.displacements[node])[2]
    };
    assert!(turn(5) > 1e-6);
    for node in 6..=8 {
        assert!((turn(node) - turn(5)).abs() < 1e-12 * turn(5));
    }
}

#[test]
fn a_coupling_may_stand_after_the_cards_that_load_its_reference_node() {
    // ccx reads *COUPLING before *BOUNDARY, wherever it stands before the first step.
    let late = format!("*BOUNDARY\n9,4,6\n{TOP_FOLLOWS}");
    assert_check_passes("coupling_late", &cube(&late, ""));
}

#[test]
fn a_kinematic_coupling_swings_a_body_about_its_reference_node_by_a_finite_angle() {
    // Nothing but the coupling holds the cube, so it follows the surface without stress: a
    // rotation by half a radian about the axis z through the reference node. A coupling
    // that stays linearised at the input coordinates would stretch the surface by 12 %.
    let swung = "*BOUNDARY\n9,1,5\n9,6,6,0.5\n";
    let deck = cube(TOP_FOLLOWS, swung).replace("*STEP\n", "*STEP,NLGEOM\n");

    let analysis = succeeded(solve_text("swung.inp", &deck));

    let result = &analysis.steps[0].result;
    let (sin, cos) = 0.5_f64.sin_cos();
    for (index, at) in CORNERS.iter().enumerate() {
        let arm = [at[0] - 0.5, at[1] - 0.5];
        let expected = [
            cos * arm[0] - sin * arm[1] - arm[0],
            sin * arm[0] + cos * arm[1] - arm[1],
            0.0,
        ];
        let actual = result.displacements[index + 1];
        for i in 0..3 {
            let error = (actual[i] - expected[i]).abs();
            assert!(error < 1e-9, "node {}: {actual:?}", index + 1);
        }
    }
    for point in result.integration_points.iter().flatten() {
        assert!(point.stress.iter().all(|s| s.abs() < 1e-3), "{point:?}");
    }
}

#[test]
fn a_kinematic_coupling_with_an_orientation_is_an_error_in_a_nonlinear_step() {
    // Its MPCs along the local directions depend on the rigid body MPCs of the duplicates.
    let coupling = "*ORIENTATION,NAME=OR\n3,2,2,4,-3.5,-2.5\n\
                    *COUPLING,REF NODE=9,SURFACE=TOP,ORIENTATION=OR,CONSTRAINT NAME=C1\n\
                    *KINEMATIC\n1,3\n";
    let deck = cube(&format!("{coupling}{BOTTOM_IS_FIXED}"), "");
    let nonlinear = deck.replace("*STEP\n", "*STEP,NLGEOM\n");
    assert_fails_with(
        solve_text("nlgeom.inp", &nonlinear),
        &["depend on each other", "nonlinear step"],
    );
}

#[test]
fn a_coupling_inside_a_step_is_an_error() {
    assert_fails_with(
        solve_text("in_step.inp", &cube(BOTTOM_IS_FIXED, TOP_FOLLOWS)),
        &[
            "*COUPLING must be placed before the first *STEP",
            &format!("line {}", BEFORE_LINE + 4),
        ],
    );
}

#[test]
fn a_distributing_coupling_is_an_error() {
    let coupling = "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1\n*DISTRIBUTING\n4,6\n";
    assert_fails_with(
        solve_text("distributing.inp", &cube(coupling, "")),
        &[
            "unsupported keyword *DISTRIBUTING",
            &format!("line {}", BEFORE_LINE + 1),
        ],
    );
}

#[test]
fn a_coupling_card_and_its_kind_must_follow_each_other() {
    let line = |offset: usize| format!("line {}", BEFORE_LINE + offset);
    let header = "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1\n";
    let cases = [
        (
            format!("{header}{BOTTOM_IS_FIXED}*KINEMATIC\n1,3\n"),
            "*COUPLING must be followed by *KINEMATIC or *DISTRIBUTING",
            line(0),
        ),
        (
            format!("{BOTTOM_IS_FIXED}*KINEMATIC\n1,3\n"),
            "*KINEMATIC must follow a *COUPLING card",
            line(2),
        ),
        (
            format!("{TOP_FOLLOWS}*KINEMATIC\n1,3\n"),
            "*KINEMATIC must follow a *COUPLING card",
            line(3),
        ),
    ];
    for (cards, message, line) in cases {
        let result = solve_text("sequence.inp", &cube(&cards, ""));
        assert_fails_with(result, &[message, &line]);
    }
    // The last card of a file.
    let deck = cube("", "");
    let (model, _) = deck.split_once("*STEP").unwrap();
    assert_fails_with(
        solve_text("last.inp", &format!("{model}{header}")),
        &[
            "*COUPLING must be followed by *KINEMATIC or *DISTRIBUTING",
            &line(0),
        ],
    );
}

#[test]
fn what_a_coupling_card_asks_for_beyond_what_is_handled_is_an_error() {
    let line = |offset: usize| format!("line {}", BEFORE_LINE + offset);
    let kind = "*KINEMATIC\n1,3\n";
    let cases = [
        (
            "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1,CYCLIC SYMMETRY\n",
            "CYCLICSYMMETRY",
        ),
        (
            "*COUPLING,REF NODE=9,SURFACE=TOP\n",
            "*COUPLING requires CONSTRAINTNAME=",
        ),
        (
            "*COUPLING,SURFACE=TOP,CONSTRAINT NAME=C1\n",
            "*COUPLING requires REFNODE=",
        ),
        (
            "*COUPLING,REF NODE=9,CONSTRAINT NAME=C1\n",
            "*COUPLING requires SURFACE=",
        ),
        (
            "*COUPLING,REF NODE=11,SURFACE=TOP,CONSTRAINT NAME=C1\n",
            "REF NODE=11: node 11 is not defined",
        ),
        (
            "*COUPLING,REF NODE=NONE,SURFACE=TOP,CONSTRAINT NAME=C1\n",
            "REF NODE=NONE: node set NONE is not defined",
        ),
        (
            "*COUPLING,REF NODE=BOTTOM,SURFACE=TOP,CONSTRAINT NAME=C1\n",
            "REF NODE=BOTTOM: exactly one node is allowed in the node set, it has 4",
        ),
        (
            "*COUPLING,REF NODE=9,SURFACE=NONE,CONSTRAINT NAME=C1\n",
            "surface NONE is not defined",
        ),
        (
            "*COUPLING,REF NODE=9,SURFACE=TOP,ORIENTATION=NONE,CONSTRAINT NAME=C1\n",
            "orientation NONE is not defined",
        ),
        (
            "*COUPLING,REF NODE=5,SURFACE=TOP,CONSTRAINT NAME=C1\n",
            "the reference node 5 is a node of the surface",
        ),
    ];
    for (card, message) in cases {
        let result = solve_text("card.inp", &cube(&format!("{card}{kind}"), ""));
        let at = if message.starts_with("the reference node") {
            line(1)
        } else {
            line(0)
        };
        assert_fails_with(result, &[message, &at]);
    }
    let with_data = "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1\n1,3\n";
    assert_fails_with(
        solve_text("data.inp", &cube(&format!("{with_data}{kind}"), "")),
        &["unexpected data line for *COUPLING", &line(1)],
    );
    let twice = "*COUPLING,REF NODE=9,SURFACE=TOPNODES,CONSTRAINT NAME=C2\n*KINEMATIC\n1\n";
    assert_fails_with(
        solve_text("twice.inp", &cube(&format!("{TOP_FOLLOWS}{twice}"), "")),
        &["node 9 is the reference node of two couplings", &line(3)],
    );
}

#[test]
fn the_lines_of_a_kinematic_card_name_dofs_1_to_3() {
    let header = "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1\n";
    let line = |offset: usize| format!("line {}", BEFORE_LINE + offset);
    let cases = [
        ("*KINEMATIC\n", "*KINEMATIC needs a data line", line(1)),
        ("*KINEMATIC\n1,4\n", "range 1..4 of *KINEMATIC", line(2)),
        ("*KINEMATIC\n0,2\n", "range 0..2 of *KINEMATIC", line(2)),
        ("*KINEMATIC\n3,2\n", "range 3..2 of *KINEMATIC", line(2)),
        (
            "*KINEMATIC\n1,2,3\n",
            "the first DOF and the last DOF only",
            line(2),
        ),
        ("*KINEMATIC,TYPE=X\n1\n", "TYPE", line(1)),
    ];
    for (kind, message, line) in cases {
        let result = solve_text("dofs.inp", &cube(&format!("{header}{kind}"), ""));
        assert_fails_with(result, &[message, &line]);
    }
}

#[test]
fn a_surface_node_that_another_constraint_card_already_governs_is_an_error() {
    let equation = "*EQUATION\n2\n7,2,1.,3,2,-1.\n";
    // ccx reads *COUPLING first, so its *EQUATION would be the one to fail; either way the
    // DOF has two constraints.
    let result = solve_text("taken.inp", &cube(&format!("{equation}{TOP_FOLLOWS}"), ""));
    assert_fails_with(result, &["node 7", "direction 2"]);
    let transform = "*TRANSFORM,NSET=BOTTOM\n1,1,0,-1,1,0\n*TRANSFORM,NSET=REF\n1,1,0,-1,1,0\n";
    assert_fails_with(
        solve_text(
            "turned.inp",
            &cube(&format!("{transform}{TOP_FOLLOWS}"), ""),
        ),
        &[
            "node 9 of the coupling has a *TRANSFORM",
            &format!("line {}", BEFORE_LINE + 5),
        ],
    );
    // As in ccx, which stops in cascade.c.
    let fixed = "*BOUNDARY\n7,3,3\n";
    let deck = cube(&format!("{TOP_FOLLOWS}{BOTTOM_IS_FIXED}{fixed}"), "");
    assert_fails_with(
        solve_text("fixed.inp", &deck),
        &["node 7 in direction 3 is the dependent DOF of an equation"],
    );
}

#[test]
fn dofs_4_to_6_on_a_node_that_is_no_reference_node_of_a_kinematic_coupling_are_an_error() {
    let needle = "unsupported degree of freedom 5 on node 7, which is not the reference node";
    for step in ["*BOUNDARY\n7,4,6\n", "*CLOAD\n7,5,1.\n"] {
        let result = solve_text("rotation.inp", &cube(TOP_FOLLOWS, step));
        let needle = if step.starts_with("*CLOAD") {
            needle
        } else {
            &needle.replace(" 5 ", " 4 ")
        };
        assert_fails_with(result, &[needle, &format!("line {}", BEFORE_LINE + 6)]);
    }
    for step in ["*BOUNDARY\n9,4,7\n", "*CLOAD\n9,7,1.\n", "*CLOAD\n9,0,1.\n"] {
        let result = solve_text("range.inp", &cube(TOP_FOLLOWS, step));
        assert_fails_with(
            result,
            &[
                "unsupported degree of freedom",
                &format!("line {}", BEFORE_LINE + 6),
            ],
        );
    }
}

#[test]
fn a_cylindrical_orientation_is_for_a_coupling_only() {
    let system = "*ORIENTATION,NAME=CYL,SYSTEM=CYLINDRICAL\n.5,.5,0,.5,.5,1\n";
    assert_check_passes("cylindrical_unused", &cube(system, ""));
    let section = "*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL,ORIENTATION=CYL\n";
    assert_fails_with(
        solve_text("material.inp", &cube(&format!("{system}{section}"), "")),
        &[
            "orientation CYL is cylindrical",
            "supported for a *COUPLING only",
            &format!("line {}", BEFORE_LINE + 2),
        ],
    );
    let cases = [
        (
            "*ORIENTATION,NAME=CYL,SYSTEM=CYLINDRICAL\n.5,.5,0,.5,.5,1\n1,20.\n",
            "SYSTEM=CYLINDRICAL",
        ),
        (
            "*ORIENTATION,NAME=CYL,SYSTEM=CYLINDRICAL\n.5,.5,0,.5,.5,0\n",
            "axis points",
        ),
        (
            "*ORIENTATION,NAME=CYL,SYSTEM=SPHERICAL\n.5,.5,0,.5,.5,1\n",
            "SYSTEM=SPHERICAL",
        ),
        (
            "*ORIENTATION,NAME=CYL,SYSTEM=CYLINDRICAL\n.5,.5,0,.5,.5,1\n\
             *ORIENTATION,NAME=CYL\n1,0,0,0,1,0\n",
            "orientation CYL is defined twice",
        ),
    ];
    for (cards, message) in cases {
        assert_fails_with(solve_text("system.inp", &cube(cards, "")), &[message]);
    }
}
