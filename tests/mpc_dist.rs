//! `*MPC` DIST: known answers through the in-process entry point, and the card in the
//! reader. What ccx-rs does not handle is an error naming it (ADR 0002).

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// The distance the nodes 7 and 3 may come apart to: they start 1 apart.
const LIMIT: f64 = 1.05;

/// A soft unit cube of one C3D8 element with its bottom face fixed, and the node 9 whose
/// first coordinate is [`LIMIT`]. The cards of `before` stand before the steps; each load
/// of `loads` is one step of ten equal increments that brings the pull on every node of
/// the top face to it.
fn cube(before: &str, loads: &[f64]) -> String {
    let steps: String = loads
        .iter()
        .map(|load| {
            format!(
                "*STEP,NLGEOM\n*STATIC,DIRECT\n.1,1.\n*BOUNDARY\n9,1,1,0.\n*CLOAD\nTOP,3,{load}\n\
                 *END STEP\n"
            )
        })
        .collect();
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
9,{LIMIT},0,0
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*NSET,NSET=BOTTOM
1,2,3,4
*NSET,NSET=TOP
5,6,7,8
*MATERIAL,NAME=SOFT
*ELASTIC
1000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=SOFT
*BOUNDARY
BOTTOM,1,3
{before}{steps}"
    )
}

/// Line number of the first card put in at `before`.
const BEFORE_LINE: usize = 23;

const DIST: &str = "*MPC\nDIST,7,7,7,3,3,3,9\n";

/// How far the nodes 7 and 3 are apart at the end of each step.
fn distances(analysis: &ccx_rs::Analysis) -> Vec<f64> {
    let steps = analysis.steps.iter();
    steps
        .map(|step| {
            let [x, y, z] = step.result.displacements[7];
            (x * x + y * y + (1.0 + z) * (1.0 + z)).sqrt()
        })
        .collect()
}

#[test]
fn two_nodes_pulled_apart_stop_at_the_distance_of_a_dist_mpc_and_move_freely_below_it() {
    // A light pull, a pull that would bring the nodes far beyond the distance, and the
    // light pull again.
    let loads = [5.0, 40.0, 5.0];

    let limited = succeeded(solve_text("dist.inp", &cube(DIST, &loads)));
    let free = succeeded(solve_text("free.inp", &cube("", &loads)));

    let (limited_apart, free_apart) = (distances(&limited), distances(&free));
    assert!(free_apart[0] < LIMIT - 0.02, "{free_apart:?}");
    assert!(free_apart[1] > LIMIT + 0.05, "{free_apart:?}");
    assert!((limited_apart[1] - LIMIT).abs() < 1e-6, "{limited_apart:?}");
    // The cube is elastic: below the distance it is where it is without the card, before
    // the MPC was linked and after it was freed again.
    for step in [0, 2] {
        let nodes = 1..=8;
        for node in nodes {
            let limited = limited.steps[step].result.displacements[node];
            let free = free.steps[step].result.displacements[node];
            for (limited, free) in limited.iter().zip(free) {
                assert!(
                    (limited - free).abs() < 2e-5,
                    "step {} node {node}: {limited} {free}",
                    step + 1
                );
            }
        }
    }
}

#[test]
fn a_dist_mpc_makes_every_step_iterate_with_nlgeom() {
    let with_nlgeom = cube(DIST, &[5.0]);
    let without = with_nlgeom.replace("*STEP,NLGEOM", "*STEP");

    let expected = succeeded(solve_text("nlgeom.inp", &with_nlgeom));
    let actual = succeeded(solve_text("card.inp", &without));

    assert_eq!(actual.attempts.len(), 10);
    assert_eq!(
        actual.steps[0].result.displacements,
        expected.steps[0].result.displacements
    );
}

#[test]
fn what_a_dist_mpc_cannot_be_made_from_is_an_error() {
    let card_line = format!("line {BEFORE_LINE}");
    let data_line = format!("line {}", BEFORE_LINE + 1);
    let needs = "*MPC DIST needs the first node three times, the second node three times and \
                 the node with the distance";
    let cases = [
        ("*MPC\nDIST,7,7,7,3,3,3\n", needs, &card_line),
        ("*MPC\nDIST,7,7,7,3,3,3,9,9\n", needs, &card_line),
        ("*MPC\nDIST,7,7,6,3,3,3,9\n", needs, &card_line),
        ("*MPC\nDIST,7,7,7,3,2,3,9\n", needs, &card_line),
        (
            "*MPC\nDIST,7,7,7,7,7,7,9\n",
            "*MPC DIST needs two nodes, got node 7 twice",
            &card_line,
        ),
        (
            "*MPC\nDIST,7,7,7,3,3,3,3\n",
            "node 3, whose first coordinate is the distance of the *MPC DIST, is one of the \
             two nodes it keeps together",
            &card_line,
        ),
        (
            "*NODE\n10,1,1,1\n*MPC\nDIST,7,7,7,10,10,10,9\n",
            "the nodes 7 and 10 of an *MPC DIST lie at one place",
            &format!("line {}", BEFORE_LINE + 2),
        ),
        (
            "*MPC\nDIST,7,7,7,3,3,3,99\n",
            "node 99 is not defined",
            &data_line,
        ),
        (
            "*MPC\nDIST,TOP,TOP,TOP,3,3,3,9\n",
            "*MPC DIST takes node numbers, got TOP",
            &data_line,
        ),
        (
            "*EQUATION\n2\n7,3,1.,5,3,-1.\n*MPC\nDIST,7,7,7,3,3,3,9\n",
            "node 7 in direction 3 is the dependent DOF of another MPC already",
            &format!("line {}", BEFORE_LINE + 3),
        ),
        (
            "*TRANSFORM,NSET=TOP\n1,1,0,-1,1,0\n*MPC\nDIST,7,7,7,3,3,3,9\n",
            "node 7 of the *MPC has a *TRANSFORM, which is not supported",
            &format!("line {}", BEFORE_LINE + 3),
        ),
    ];
    for (cards, message, line) in cases {
        assert_fails_with(
            solve_text("mpc.inp", &cube(cards, &[5.0])),
            &[message, line],
        );
    }
}

#[test]
fn a_dist_mpc_whose_limit_node_is_not_fixed_in_a_step_is_an_error() {
    // ccx asks for the *BOUNDARY on DOF 1 of the node with the distance; without it the MPC
    // never holds.
    let deck = cube(DIST, &[5.0]).replace("*BOUNDARY\n9,1,1,0.\n", "");

    assert_fails_with(
        solve_text("free.inp", &deck),
        &["node 9, which holds the distance of an *MPC DIST, has no *BOUNDARY on its DOF 1"],
    );

    let both = cube(DIST, &[5.0]).replace("9,1,1,0.", "9,1,2,0.");

    assert_fails_with(
        solve_text("both.inp", &both),
        &["has a *BOUNDARY or an MPC on its DOF 2, which a free MPC needs for itself"],
    );
}

#[test]
fn a_dist_mpc_in_a_deck_with_a_contact_pair_is_an_error() {
    // ccx makes the MPCs anew in every iteration of a step with contact.
    let cards = "\
*NODE
99,1.5,0,0
*SURFACE,NAME=SLAVE
2,S1
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
*MPC
DIST,1,1,1,2,2,2,99
";
    assert_fails_with(
        solve_text("contact.inp", &common::contact::two_cubes(cards, "")),
        &[
            "*MPC DIST is not supported in a deck with a *CONTACT PAIR",
            &format!("line {}", common::contact::CONTACT_LINE + 9),
        ],
    );
}
