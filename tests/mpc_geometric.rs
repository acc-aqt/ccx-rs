//! `*MPC` BEAM, STRAIGHT and PLANE: known answers through the in-process entry point, and
//! the card in the reader. What ccx-rs does not handle is an error naming it (ADR 0002).

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// The nodes of the unit cube of one C3D20 element, by node id, and the node 21 above it.
const NODES: [[f64; 3]; 22] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [1.0, 1.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [1.0, 0.0, 1.0],
    [1.0, 1.0, 1.0],
    [0.0, 1.0, 1.0],
    [0.5, 0.0, 0.0],
    [1.0, 0.5, 0.0],
    [0.5, 1.0, 0.0],
    [0.0, 0.5, 0.0],
    [0.5, 0.0, 1.0],
    [1.0, 0.5, 1.0],
    [0.5, 1.0, 1.0],
    [0.0, 0.5, 1.0],
    [0.0, 0.0, 0.5],
    [1.0, 0.0, 0.5],
    [1.0, 1.0, 0.5],
    [0.0, 1.0, 0.5],
    [1.0, 1.0, 3.0],
];

/// A soft unit cube of one C3D20 element with its bottom face fixed, and the fixed node 21
/// at (1, 1, 3). The cards of `before` stand before the step, those of `step` in it.
fn cube(before: &str, step: &str) -> String {
    let nodes = NODES.iter().enumerate().skip(1);
    let nodes: String = nodes
        .map(|(id, [x, y, z])| format!("{id},{x},{y},{z}\n"))
        .collect();
    format!(
        "\
*NODE,NSET=NALL
{nodes}*ELEMENT,TYPE=C3D20,ELSET=EALL
1,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
16,17,18,19,20
*NSET,NSET=BOTTOM
1,2,3,4,9,10,11,12
*NSET,NSET=TOP
5,6,7,8,13,14,15,16
*MATERIAL,NAME=SOFT
*ELASTIC
1000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=SOFT
*BOUNDARY
BOTTOM,1,3
21,1,3
{before}*STEP
*STATIC
{step}*END STEP
"
    )
}

/// Line number of the first card put in at `before`.
const BEFORE_LINE: usize = 37;

/// Where the nodes are with `displacements`.
fn moved(displacements: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let nodes = NODES.iter().zip(displacements);
    nodes
        .map(|(at, u)| std::array::from_fn(|i| at[i] + u[i]))
        .collect()
}

fn minus(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

#[test]
fn a_beam_mpc_keeps_the_distance_of_two_nodes_that_swing_far() {
    // Node 7 hangs 2 below the fixed node 21 and is pulled sideways. The step has no
    // NLGEOM: the card makes it iterate.
    let deck = cube("*MPC\nBEAM,7,21\n", "*CLOAD\n7,1,60.\n7,2,-25.\n");

    let analysis = succeeded(solve_text("beam.inp", &deck));

    let displacements = &analysis.steps[0].result.displacements;
    let at = moved(displacements);
    let distance = length(minus(at[7], at[21]));
    assert!((distance - 2.0).abs() < 1e-6, "{distance}");
    // On a circle of radius 2 a node that goes sideways also goes up: an MPC linearised at
    // the input would hold it at its height.
    let [x, y, z] = displacements[7];
    assert!(x > 0.2 && y < -0.05, "{:?}", displacements[7]);
    let rise = 2.0 - (4.0 - x * x - y * y).sqrt();
    assert!((z - rise).abs() < 1e-6, "{z} {rise}");
    assert!(
        analysis
            .attempts
            .iter()
            .all(|attempt| attempt.iterations > 2)
    );
}

#[test]
fn a_straight_mpc_keeps_a_node_on_the_line_through_two_nodes_that_move_far() {
    // The midside node 13 of the top edge from node 5 to node 6, which is bent down and
    // sideways at its end.
    let deck = cube(
        "*MPC\nSTRAIGHT,5,6,13\n",
        "*CLOAD\n6,3,-20.\n6,2,12.\n13,3,10.\n",
    );

    let analysis = succeeded(solve_text("straight.inp", &deck));

    let displacements = &analysis.steps[0].result.displacements;
    let at = moved(displacements);
    let (line, to_node) = (minus(at[6], at[5]), minus(at[13], at[5]));
    let off = length(cross(line, to_node)) / length(line);
    assert!(off < 1e-6, "{off}");
    // The line has turned by more than a small angle.
    let turned = length(cross(line, [1.0, 0.0, 0.0])) / length(line);
    assert!(turned > 0.1, "{turned}");
    // Without the MPC the node is far from the line.
    let free = succeeded(solve_text(
        "free.inp",
        &deck.replace("*MPC\nSTRAIGHT,5,6,13\n", ""),
    ));
    let at = moved(&free.steps[0].result.displacements);
    let (line, to_node) = (minus(at[6], at[5]), minus(at[13], at[5]));
    assert!(length(cross(line, to_node)) / length(line) > 0.01);
}

#[test]
fn a_plane_mpc_keeps_nodes_in_the_plane_of_three_nodes_that_move_far() {
    // The top face, as a node set, with forces that tilt and warp it.
    let deck = cube(
        "*MPC\nPLANE,TOP\n",
        "*CLOAD\n6,3,-15.\n7,3,20.\n7,1,10.\n15,3,-10.\n",
    );

    let analysis = succeeded(solve_text("plane.inp", &deck));

    // How far the other nodes of the face are from the plane of the nodes 5, 6 and 7.
    let off_plane = |displacements: &[[f64; 3]]| -> f64 {
        let at = moved(displacements);
        let normal = cross(minus(at[6], at[5]), minus(at[7], at[5]));
        let others = [8, 13, 14, 15, 16].map(|node| dot(minus(at[node], at[5]), normal).abs());
        others.into_iter().fold(0.0, f64::max) / length(normal)
    };
    let displacements = &analysis.steps[0].result.displacements;
    let off = off_plane(displacements);
    assert!(off < 1e-6, "{off}");
    // The plane has tilted by more than a small angle.
    let at = moved(displacements);
    let normal = cross(minus(at[6], at[5]), minus(at[7], at[5]));
    let tilted = length(cross(normal, [0.0, 0.0, 1.0])) / length(normal);
    assert!(tilted > 0.1, "{tilted}");
    // Without the MPC the face warps.
    let free = succeeded(solve_text(
        "free.inp",
        &deck.replace("*MPC\nPLANE,TOP\n", ""),
    ));
    assert!(off_plane(&free.steps[0].result.displacements) > 0.01);
}

#[test]
fn nodes_of_a_geometric_mpc_may_be_given_over_several_lines_and_as_sets() {
    let on_one_line = cube("*MPC\nPLANE,5,6,7,8,13,14,15,16\n", "*CLOAD\n7,3,50.\n");
    let broken = "*NSET,NSET=REST\n16,13,14,15\n*MPC\nPLANE,5,6,\n7,8,\nREST\n";
    let over_lines = cube(broken, "*CLOAD\n7,3,50.\n");

    let expected = succeeded(solve_text("one.inp", &on_one_line));
    let actual = succeeded(solve_text("lines.inp", &over_lines));

    let displacements =
        |analysis: &ccx_rs::Analysis| analysis.steps[0].result.displacements.clone();
    assert_eq!(displacements(&actual), displacements(&expected));
}

#[test]
fn what_a_geometric_mpc_cannot_be_made_from_is_an_error() {
    let card_line = format!("line {BEFORE_LINE}");
    let data_line = format!("line {}", BEFORE_LINE + 1);
    let transform = "*TRANSFORM,NSET=TOP\n1,1,0,-1,1,0\n";
    let cases = [
        (
            "*MPC\nBEAM,7\n",
            "*MPC BEAM needs two nodes, got 1",
            &card_line,
        ),
        (
            "*MPC\nBEAM,7,21,6\n",
            "*MPC BEAM needs two nodes, got 3",
            &card_line,
        ),
        (
            "*MPC\nSTRAIGHT,5,6\n",
            "*MPC STRAIGHT needs the two nodes of the line and at least one more node, got 2",
            &card_line,
        ),
        (
            "*MPC\nPLANE,5,6,7\n",
            "*MPC PLANE needs the three nodes of the plane and at least one more node, got 3",
            &card_line,
        ),
        ("*MPC\nBEAM,7,7\n", "node 7 is listed twice", &card_line),
        (
            "*MPC\nSTRAIGHT,5,6,13,5\n",
            "node 5 is listed twice",
            &card_line,
        ),
        ("*MPC\nBEAM,7,99\n", "node 99 is not defined", &data_line),
        (
            "*MPC\nPLANE,NOWHERE\n",
            "node set NOWHERE is not defined",
            &data_line,
        ),
        (
            "*MPC\nPLANE,5,13,6,7\n",
            "the nodes 5, 13 and 6 lie on one line and give no plane",
            &card_line,
        ),
        (
            "*EQUATION\n2\n13,2,1.,5,2,-1.\n*MPC\nSTRAIGHT,5,6,13\n",
            "node 13 in direction 2 is the dependent DOF of another MPC already",
            &format!("line {}", BEFORE_LINE + 3),
        ),
    ];
    for (cards, message, line) in cases {
        assert_fails_with(solve_text("mpc.inp", &cube(cards, "")), &[message, line]);
    }
    assert_fails_with(
        solve_text(
            "mpc.inp",
            &cube(&format!("{transform}*MPC\nBEAM,7,21\n"), ""),
        ),
        &["node 7 of the *MPC has a *TRANSFORM, which is not supported"],
    );
}

#[test]
fn nodes_at_one_place_give_no_beam_and_no_line() {
    let same_place = "*NODE\n22,1,1,3\n";
    for (cards, message) in [
        ("*MPC\nBEAM,21,22\n", "the nodes 21 and 22 lie at one place"),
        (
            "*MPC\nSTRAIGHT,21,22,7\n",
            "the nodes 21 and 22 lie at one place",
        ),
    ] {
        let deck = cube(&format!("{same_place}{cards}"), "");
        assert_fails_with(solve_text("mpc.inp", &deck), &[message]);
    }
}

#[test]
fn a_geometric_mpc_in_a_deck_with_a_contact_pair_is_an_error() {
    // ccx makes the MPCs anew in every iteration of a step with contact.
    let cards = "\
*SURFACE,NAME=SLAVE
2,S1
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
*MPC
BEAM,1,2
";
    assert_fails_with(
        solve_text("contact.inp", &common::contact::two_cubes(cards, "")),
        &[
            "*MPC BEAM is not supported in a deck with a *CONTACT PAIR",
            &format!("line {}", common::contact::CONTACT_LINE + 7),
        ],
    );
}

#[test]
fn a_geometric_mpc_makes_every_step_iterate_with_nlgeom() {
    // A cube that is turned by a quarter of a turn about z in a step without NLGEOM would
    // be stretched by small-strain kinematics; with NLGEOM a rigid body motion is free of
    // stress. The node 21 above the corner node 7 turns with the cube, so that the BEAM MPC
    // between the two changes nothing else.
    let quarter_turn: String = (1..=21)
        .flat_map(|node| {
            let [x, y, _] = NODES[node];
            let (to_x, to_y) = (-y - x, x - y);
            [
                format!("{node},1,1,{to_x}\n"),
                format!("{node},2,2,{to_y}\n"),
            ]
        })
        .collect();
    let step = format!("*BOUNDARY\n{quarter_turn}");
    let second = format!("*STEP\n*STATIC\n{step}*END STEP\n");
    let deck = format!("{}{second}", cube("*MPC\nBEAM,7,21\n", &step));

    let analysis = succeeded(solve_text("turn.inp", &deck));

    assert_eq!(analysis.steps.len(), 2);
    for step in &analysis.steps {
        let points = step.result.integration_points.iter().flatten();
        let largest = points
            .flat_map(|point| point.stress)
            .fold(0.0, |largest: f64, stress| largest.max(stress.abs()));
        assert!(largest < 1e-6, "step {}: stress {largest}", step.number);
    }
    // Without the card the steps are linear, and the turn stretches the cube.
    let linear = succeeded(solve_text(
        "linear.inp",
        &deck.replace("*MPC\nBEAM,7,21\n", ""),
    ));
    let points = linear.steps[0].result.integration_points.iter().flatten();
    assert!(
        points
            .flat_map(|point| point.stress)
            .any(|stress| stress.abs() > 100.0)
    );
}

#[test]
fn a_step_with_nlgeom_switched_off_after_a_geometric_mpc_is_an_error() {
    let deck = cube("*MPC\nBEAM,7,21\n", "").replace("*STEP\n", "*STEP,NLGEOM=NO\n");
    assert_fails_with(
        solve_text("no.inp", &deck),
        &["unsupported NLGEOM=NO after a step with NLGEOM or a card that switches NLGEOM on"],
    );
}

#[test]
fn a_beam_mpc_whose_nodes_come_to_be_farthest_apart_in_another_direction_is_an_error() {
    // Node 21 is put at (2, 1, 2.05) from the corner node 7 at (1, 1, 1) and lowered: from
    // then on the two are farther apart in x than in z, where ccx 2.24 takes another
    // dependent DOF and does not converge any more.
    let deck = cube("*MPC\nBEAM,7,21\n", "*BOUNDARY\n21,3,3,-0.2\n")
        .replace("21,1,1,3\n", "21,2,1,2.05\n");
    assert_fails_with(
        solve_text("turn.inp", &deck),
        &[
            "the nodes 7 and 21 of an *MPC BEAM, farthest apart in direction 3 in the input, \
             have come to be farthest apart in direction 1",
            "ccx 2.24 does not converge",
        ],
    );
}
