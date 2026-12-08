//! `*MPC` MEANROT, in a step that does not iterate and under NLGEOM: known answers through
//! the in-process entry point, and the card in the reader. What ccx-rs does not handle is an error naming
//! it (ADR 0002).

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// A unit cube of one C3D8 element. The coordinates of node 9 are the z axis, node 10 lies
/// at the centre of the top face and node 11 at the origin. The cards of `before` stand
/// before the step, those of `step` in it.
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
9,0,0,1
10,.5,.5,1
11,0,0,0
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*NSET,NSET=BOTTOM
1,2,3,4
*NSET,NSET=TOP
5,6,7,8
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
const BEFORE_LINE: usize = 23;

const TOP_TURNS_ABOUT_Z: &str = "*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,9\n";
const BOTTOM_IS_FIXED: &str = "*BOUNDARY\nBOTTOM,1,3\n";

/// The positions of the nodes 5 to 8 from the z axis through their centre.
const ARMS: [[f64; 2]; 4] = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]];

/// The mean rotation of the nodes 5 to 8 about z: per node (z × p)·(u − ū) / |p|².
fn mean_rotation_of_the_top(displacements: &[[f64; 3]]) -> f64 {
    let top = &displacements[5..=8];
    let mean: [f64; 2] = std::array::from_fn(|i| top.iter().map(|u| u[i]).sum::<f64>() / 4.0);
    let turn = |(u, p): (&[f64; 3], &[f64; 2])| {
        (-p[1] * (u[0] - mean[0]) + p[0] * (u[1] - mean[1])) / (p[0] * p[0] + p[1] * p[1])
    };
    top.iter().zip(&ARMS).map(turn).sum::<f64>() / 4.0
}

#[test]
fn a_prescribed_mean_rotation_twists_the_cube_by_that_angle() {
    let angle = 1e-3;
    let deck = cube(
        &format!("{BOTTOM_IS_FIXED}{TOP_TURNS_ABOUT_Z}"),
        "*BOUNDARY\n9,1,1,1.e-3\n",
    );

    let analysis = succeeded(solve_text("twist.inp", &deck));

    let result = &analysis.steps[0].result;
    let actual = mean_rotation_of_the_top(&result.displacements);
    assert!((actual - angle).abs() < 1e-12 * angle, "{actual:e}");
    assert_eq!(result.displacements[9], [angle, 0.0, 0.0]);
    // The reaction on the angle is the twisting moment: its work is the internal energy.
    let moment = result.forces[9][0];
    let energy: f64 = result.element_energies.iter().sum();
    assert!(moment > 0.0);
    assert!(
        (moment * angle / 2.0 - energy).abs() < 1e-10 * energy,
        "{moment:e} {energy:e}"
    );
}

#[test]
fn a_moment_on_the_axis_node_is_carried_by_the_supports_as_that_moment() {
    let deck = cube(
        &format!("{BOTTOM_IS_FIXED}{TOP_TURNS_ABOUT_Z}"),
        "*CLOAD\n9,1,50.\n",
    );

    let analysis = succeeded(solve_text("moment.inp", &deck));

    let result = &analysis.steps[0].result;
    // The moment about z of the reactions on the bottom nodes, and their resultant.
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let reactions = || corners.iter().zip(&result.forces[1..=4]);
    let moment: f64 = reactions().map(|(x, f)| x[0] * f[1] - x[1] * f[0]).sum();
    assert!((moment + 50.0).abs() < 1e-9, "{moment}");
    for direction in 0..3 {
        let resultant: f64 = reactions().map(|(_, f)| f[direction]).sum();
        assert!(resultant.abs() < 1e-9, "{resultant}");
    }
    assert!(mean_rotation_of_the_top(&result.displacements) > 1e-6);
}

/// The mean of the angles the nodes 5 to 8 have turned by about the z axis through their
/// centre: the angle between where a node was and where it is from that axis.
fn mean_finite_rotation_of_the_top(displacements: &[[f64; 3]]) -> f64 {
    let top = &displacements[5..=8];
    let mean: [f64; 2] = std::array::from_fn(|i| top.iter().map(|u| u[i]).sum::<f64>() / 4.0);
    let turn = |(u, p): (&[f64; 3], &[f64; 2])| {
        let x = [p[0] + u[0] - mean[0], p[1] + u[1] - mean[1]];
        (p[0] * x[1] - p[1] * x[0]).atan2(p[0] * x[0] + p[1] * x[1])
    };
    top.iter().zip(&ARMS).map(turn).sum::<f64>() / 4.0
}

#[test]
fn a_prescribed_mean_rotation_under_nlgeom_turns_the_top_by_that_finite_angle() {
    let angle = 0.5;
    let deck = cube(
        &format!("{BOTTOM_IS_FIXED}{TOP_TURNS_ABOUT_Z}"),
        "*BOUNDARY\n9,1,1,0.5\n",
    )
    .replace("*STEP\n", "*STEP,NLGEOM\n");

    let analysis = succeeded(solve_text("twist.inp", &deck));

    let result = &analysis.steps[0].result;
    let actual = mean_finite_rotation_of_the_top(&result.displacements);
    assert!((actual - angle).abs() < 1e-6 * angle, "{actual:e}");
    // The MPC of the step that does not iterate counts the displacement across the arm,
    // which is the sine of the angle for a node that keeps its distance from the axis.
    let linear = mean_rotation_of_the_top(&result.displacements);
    assert!((linear - angle).abs() > 1e-2 * angle, "{linear:e}");
}

#[test]
fn a_mean_rotation_under_nlgeom_that_shares_a_dof_with_another_mpc_is_an_error() {
    let equation = "*EQUATION\n2\n6,1,1.,2,1,-1.\n";
    let deck = cube(
        &format!("{BOTTOM_IS_FIXED}{equation}{TOP_TURNS_ABOUT_Z}"),
        "*BOUNDARY\n9,1,1,0.5\n",
    );
    succeeded(solve_text("linear.inp", &deck));

    let nonlinear = deck.replace("*STEP\n", "*STEP,NLGEOM\n");

    assert_fails_with(
        solve_text("nlgeom.inp", &nonlinear),
        &["node 6 in direction 1", "nonlinear MPC", "another MPC"],
    );
}

#[test]
fn an_mpc_inside_a_step_is_an_error() {
    assert_fails_with(
        solve_text("in_step.inp", &cube(BOTTOM_IS_FIXED, TOP_TURNS_ABOUT_Z)),
        &[
            "*MPC must be placed before the first *STEP",
            &format!("line {}", BEFORE_LINE + 4),
        ],
    );
}

#[test]
fn the_mpc_types_other_than_meanrot_are_errors_naming_the_type() {
    for kind in ["USER", "DISTANCE"] {
        let card = format!("*MPC\n{kind},5,6,7,8\n");
        assert_fails_with(
            solve_text("kind.inp", &cube(&card, "")),
            &[
                &format!("unsupported *MPC type {kind}"),
                &format!("line {}", BEFORE_LINE + 1),
            ],
        );
    }
}

#[test]
fn what_an_mpc_card_holds_beyond_a_mean_rotation_of_nodes_is_an_error() {
    let card_line = format!("line {BEFORE_LINE}");
    let data_line = format!("line {}", BEFORE_LINE + 1);
    let cases = [
        (
            "*MPC,USER\nMEANROT,5,5,5,6,6,6,9\n",
            "unsupported parameter USER on *MPC",
            &card_line,
        ),
        ("*MPC\n", "*MPC needs a data line", &card_line),
        (
            "*MPC\nMEANROT,5,5,5,6,6,9\n",
            "needs each node three times and then the axis node, got 6 nodes",
            &card_line,
        ),
        (
            "*MPC\nMEANROT,5,5,6,6,6,5,9\n",
            "needs each node three times in a row, got 5, 5, 6",
            &card_line,
        ),
        (
            "*MPC\nMEANROT,5,5,5,6,6,6,5,5,5,9\n",
            "node 5 is listed twice in the mean rotation",
            &card_line,
        ),
        (
            "*MPC\nMEANROT,5,5,5,6,6,6,9,9,9,9\n",
            "node 9 is listed twice in the mean rotation",
            &card_line,
        ),
        (
            "*MPC\nMEANROT,9\n",
            "*MPC MEANROT has no nodes besides the axis node",
            &card_line,
        ),
        (
            "*MPC\nMEANROT,5,5,5,6,6,6,12\n",
            "node 12 is not defined",
            &data_line,
        ),
        ("*MPC\nMEANROT,TOP,9\n", "TOP", &data_line),
        (
            "*MPC\nMEANROT,5,5,5,6,6,6,11\n",
            "the coordinates of node 11, the rotation axis, are zero",
            &card_line,
        ),
        (
            "*MPC\nMEANROT,5,5,5,7,7,7,10,10,10,9\n",
            "node 10 lies on the rotation axis through the centre of the nodes",
            &card_line,
        ),
    ];
    for (card, message, line) in cases {
        let result = solve_text("card.inp", &cube(card, ""));
        assert_fails_with(result, &[message, line]);
    }
}

#[test]
fn a_mean_rotation_without_a_node_that_can_hold_its_dependent_dof_is_an_error() {
    let fixed = "*BOUNDARY\nTOP,1,3\n";
    assert_fails_with(
        solve_text(
            "fixed.inp",
            &cube(&format!("{fixed}{TOP_TURNS_ABOUT_Z}"), ""),
        ),
        &[
            "no DOF of the nodes of the mean rotation starting with node 5 can be the dependent \
             DOF",
            &format!("line {}", BEFORE_LINE + 2),
        ],
    );
    let transform = "*TRANSFORM,NSET=TOP\n1,1,0,-1,1,0\n";
    assert_fails_with(
        solve_text(
            "turned.inp",
            &cube(&format!("{transform}{TOP_TURNS_ABOUT_Z}"), ""),
        ),
        &[
            "node 5 of the mean rotation has a *TRANSFORM",
            &format!("line {}", BEFORE_LINE + 3),
        ],
    );
}

#[test]
fn the_nodes_of_an_mpc_may_continue_on_the_next_lines() {
    let one_line = cube(
        &format!("{BOTTOM_IS_FIXED}{TOP_TURNS_ABOUT_Z}"),
        "*CLOAD\n9,1,50.\n",
    );
    let wrapped = one_line.replace(
        "MEANROT,5,5,5,6,6,6,7,7,7,8,8,8,9\n",
        "MEANROT,5,5,5,6,6,\n6,7,7,7,\n8,8,8,9\n",
    );
    assert_ne!(wrapped, one_line);

    let one_line = succeeded(solve_text("one.inp", &one_line));
    let wrapped = succeeded(solve_text("wrapped.inp", &wrapped));

    let displacements =
        |analysis: &ccx_rs::Analysis| analysis.steps[0].result.displacements.clone();
    assert_eq!(displacements(&wrapped), displacements(&one_line));
}

#[test]
fn a_mean_rotation_in_a_deck_with_a_contact_pair_is_an_error() {
    // ccx makes the MPCs anew in every iteration of a step with contact.
    let cards = "\
*NODE
99,0,0,1
*SURFACE,NAME=SLAVE
2,S1
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
*MPC
MEANROT,11,11,11,12,12,12,13,13,13,14,14,14,99
";
    assert_fails_with(
        solve_text("contact.inp", &common::contact::two_cubes(cards, "")),
        &[
            "*MPC MEANROT is not supported in a deck with a *CONTACT PAIR",
            &format!("line {}", common::contact::CONTACT_LINE + 9),
        ],
    );
}
