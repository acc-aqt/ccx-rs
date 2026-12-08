//! `*COUPLING` with `*DISTRIBUTING`: known answers through the in-process entry point, and
//! the cards in the reader. What ccx-rs does not handle is an error naming it (ADR 0002).

mod common;

use common::in_memory::{assert_fails_with, assert_same_results, solve_text, succeeded};

/// The position of the reference node 13.
const REFERENCE: [f64; 3] = [0.3, 0.9, 1.7];

/// The nodes 7 to 12 of the surface TOP, a rectangle of 2 by 1 at z = 1.
const TOP: [(usize, [f64; 3]); 6] = [
    (7, [0.0, 0.0, 1.0]),
    (8, [1.0, 0.0, 1.0]),
    (9, [2.0, 0.0, 1.0]),
    (10, [0.0, 1.0, 1.0]),
    (11, [1.0, 1.0, 1.0]),
    (12, [2.0, 1.0, 1.0]),
];

/// Two unit cubes of one C3D8 element each, side by side along x and fixed at the bottom,
/// and the node 13 beside the centre of their top faces, the surface TOP. The cards of
/// `before` stand before the step, those of `step` in it.
fn block(before: &str, step: &str) -> String {
    format!(
        "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,2,0,0
4,0,1,0
5,1,1,0
6,2,1,0
7,0,0,1
8,1,0,1
9,2,0,1
10,0,1,1
11,1,1,1
12,2,1,1
13,.3,.9,1.7
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,5,4,7,8,11,10
2,2,3,6,5,8,9,12,11
*NSET,NSET=BOTTOM
1,2,3,4,5,6
*NSET,NSET=REF
13
*SURFACE,NAME=TOP
EALL,S2
*SURFACE,NAME=TOPNODES,TYPE=NODE
7
8
9
10
11
12
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*BOUNDARY
BOTTOM,1,3
{before}*STEP
*STATIC
{step}*END STEP
"
    )
}

/// Line number of the first card put in at `before`.
const BEFORE_LINE: usize = 37;

const TOP_IS_LOADED: &str =
    "*COUPLING,REF NODE=13,SURFACE=TOP,CONSTRAINT NAME=C1\n*DISTRIBUTING\n4,6\n";

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The sum of the forces on the nodes of TOP and their moment about the reference node.
fn resultant(result: &ccx_rs::StepResult) -> ([f64; 3], [f64; 3]) {
    let mut force = [0.0; 3];
    let mut moment = [0.0; 3];
    for (node, at) in TOP {
        let arm: [f64; 3] = std::array::from_fn(|i| at[i] - REFERENCE[i]);
        let turning = cross(arm, result.forces[node]);
        for i in 0..3 {
            force[i] += result.forces[node][i];
            moment[i] += turning[i];
        }
    }
    (force, moment)
}

fn assert_close(actual: [f64; 3], expected: [f64; 3]) {
    for i in 0..3 {
        assert!(
            (actual[i] - expected[i]).abs() < 1e-10,
            "{actual:?} is not {expected:?}"
        );
    }
}

#[test]
fn the_nodal_forces_sum_to_the_force_and_the_moment_on_the_reference_node() {
    let load = "*CLOAD\n13,1,10.\n13,2,-20.\n13,3,30.\n13,4,5.\n13,5,-7.\n13,6,11.\n";

    let analysis = succeeded(solve_text("resultant.inp", &block(TOP_IS_LOADED, load)));

    let result = &analysis.steps[0].result;
    let (force, moment) = resultant(result);
    assert_close(force, [10.0, -20.0, 30.0]);
    assert_close(moment, [5.0, -7.0, 11.0]);
    // Nothing is left on the reference node, and nothing holds or moves it.
    assert_eq!(result.forces[13], [0.0; 3]);
    assert_eq!(result.displacements[13], [0.0; 3]);
}

#[test]
fn a_moment_is_passed_on_only_if_its_dof_is_listed() {
    let coupling = "*COUPLING,REF NODE=13,SURFACE=TOP,CONSTRAINT NAME=C1\n*DISTRIBUTING\n1,5\n";
    let listed = "*CLOAD\n13,4,5.\n13,5,-7.\n";

    let analysis = succeeded(solve_text("listed.inp", &block(coupling, listed)));

    let (force, moment) = resultant(&analysis.steps[0].result);
    assert_close(force, [0.0; 3]);
    assert_close(moment, [5.0, -7.0, 0.0]);
    assert_fails_with(
        solve_text("unlisted.inp", &block(coupling, "*CLOAD\n13,6,11.\n")),
        &[
            "unsupported degree of freedom 6 on node 13, the reference node of a *COUPLING \
             with *DISTRIBUTING: only a *CLOAD on a DOF listed under *DISTRIBUTING is passed on",
            &format!("line {}", BEFORE_LINE + 6),
        ],
    );
}

#[test]
fn forces_are_passed_on_without_a_line_under_distributing() {
    let coupling = "*COUPLING,REF NODE=13,SURFACE=TOP,CONSTRAINT NAME=C1\n*DISTRIBUTING\n";
    let load = "*CLOAD\n13,2,-20.\n";

    let analysis = succeeded(solve_text("forces.inp", &block(coupling, load)));

    let (force, moment) = resultant(&analysis.steps[0].result);
    assert_close(force, [0.0, -20.0, 0.0]);
    assert_close(moment, [0.0; 3]);
}

#[test]
fn with_an_orientation_the_dofs_of_the_load_are_its_local_directions() {
    // Local 1 is global y, local 2 is global -x, local 3 is global z.
    let coupling = "*ORIENTATION,NAME=OR\n0,1,0,-1,0,0\n\
                    *COUPLING,REF NODE=13,SURFACE=TOP,ORIENTATION=OR,CONSTRAINT NAME=C1\n\
                    *DISTRIBUTING\n4,6\n";
    let load = "*CLOAD\n13,1,10.\n13,3,30.\n13,5,-7.\n";

    let analysis = succeeded(solve_text("oriented.inp", &block(coupling, load)));

    let (force, moment) = resultant(&analysis.steps[0].result);
    assert_close(force, [0.0, 10.0, 30.0]);
    assert_close(moment, [7.0, 0.0, 0.0]);
}

#[test]
fn a_load_on_a_node_set_that_holds_the_reference_node_is_passed_on() {
    let solve = |load: &str| succeeded(solve_text("set.inp", &block(TOP_IS_LOADED, load)));

    assert_same_results(&solve("*CLOAD\nREF,3,30.\n"), &solve("*CLOAD\n13,3,30.\n"));
}

#[test]
fn a_load_on_the_reference_node_adds_to_one_on_a_node_of_the_surface() {
    let load = "*CLOAD\n7,1,4.\n13,1,10.\n";

    let analysis = succeeded(solve_text("added.inp", &block(TOP_IS_LOADED, load)));

    let (force, _) = resultant(&analysis.steps[0].result);
    assert_close(force, [14.0, 0.0, 0.0]);
}

#[test]
fn a_distributing_coupling_runs_in_a_step_with_nlgeom_with_the_forces_of_the_input() {
    let deck = block(TOP_IS_LOADED, "*CLOAD\n13,3,30.\n13,6,11.\n");
    let nonlinear = deck.replace("*STEP\n", "*STEP,NLGEOM\n");
    assert_ne!(nonlinear, deck);

    let analysis = succeeded(solve_text("nlgeom.inp", &nonlinear));

    let (force, moment) = resultant(&analysis.steps[0].result);
    for i in 0..3 {
        assert!((force[i] - [0.0, 0.0, 30.0][i]).abs() < 1e-6, "{force:?}");
        assert!((moment[i] - [0.0, 0.0, 11.0][i]).abs() < 1e-6, "{moment:?}");
    }
}

#[test]
fn what_a_distributing_coupling_asks_for_beyond_what_is_handled_is_an_error() {
    let line = |offset: usize| format!("line {}", BEFORE_LINE + offset);
    let header = "*COUPLING,REF NODE=13,SURFACE=TOP,CONSTRAINT NAME=C1\n";
    let kinematic = "*COUPLING,REF NODE=13,SURFACE=TOP,CONSTRAINT NAME=C2\n*KINEMATIC\n1,3\n";
    let cases = [
        (
            "*COUPLING,REF NODE=13,SURFACE=TOPNODES,CONSTRAINT NAME=C1\n*DISTRIBUTING\n4,6\n"
                .to_string(),
            "surface TOPNODES is a surface of nodes: *DISTRIBUTING needs one of element faces",
            line(1),
        ),
        (
            format!("{header}*DISTRIBUTING,CYCLIC SYMMETRY\n4,6\n"),
            "unsupported parameter CYCLICSYMMETRY on *DISTRIBUTING",
            line(1),
        ),
        (
            format!("{header}*DISTRIBUTING\n0,6\n"),
            "unsupported degree of freedom range 0..6 of *DISTRIBUTING: the DOFs are 1 to 6",
            line(2),
        ),
        (
            format!("{header}*DISTRIBUTING\n4,7\n"),
            "unsupported degree of freedom range 4..7 of *DISTRIBUTING: the DOFs are 1 to 6",
            line(2),
        ),
        (
            format!("{header}*DISTRIBUTING\n5,4\n"),
            "unsupported degree of freedom range 5..4 of *DISTRIBUTING: the last DOF is below \
             the first",
            line(2),
        ),
        (
            format!("{header}*DISTRIBUTING\n4,6,1\n"),
            "*DISTRIBUTING: a line holds the first DOF and the last DOF only",
            line(2),
        ),
        (
            format!("{header}*DISTRIBUTING\nX\n"),
            "field 1 is not an integer: X",
            line(2),
        ),
        (
            format!("*BOUNDARY\n13,1,3\n*DISTRIBUTING\n4,6\n{TOP_IS_LOADED}"),
            "*DISTRIBUTING must follow a *COUPLING card",
            line(2),
        ),
        (
            format!("{TOP_IS_LOADED}{TOP_IS_LOADED}"),
            "node 13 is the reference node of two couplings, which is not supported",
            line(3),
        ),
        (
            format!("{TOP_IS_LOADED}{kinematic}"),
            "node 13 is the reference node of two couplings, which is not supported",
            line(3),
        ),
        (
            format!("{kinematic}{TOP_IS_LOADED}"),
            "node 13 is the reference node of two couplings, which is not supported",
            line(3),
        ),
        (
            format!("*TRANSFORM,NSET=REF\n1,0,0,0,1,0\n{TOP_IS_LOADED}"),
            "node 13 of the coupling has a *TRANSFORM, which is not supported",
            line(3),
        ),
        (
            format!("*NSET,NSET=ONE\n9\n*TRANSFORM,NSET=ONE\n1,0,0,0,1,0\n{TOP_IS_LOADED}"),
            "node 9 of the coupling has a *TRANSFORM, which is not supported",
            line(5),
        ),
    ];
    for (cards, message, line) in cases {
        let result = solve_text("unsupported.inp", &block(&cards, ""));
        assert_fails_with(result, &[message, &line]);
    }
}

#[test]
fn a_rotation_of_the_reference_node_of_a_distributing_coupling_is_an_error() {
    assert_fails_with(
        solve_text("rotation.inp", &block(TOP_IS_LOADED, "*BOUNDARY\n13,4,6\n")),
        &[
            "unsupported degree of freedom 4 on node 13, the reference node of a *COUPLING \
             with *DISTRIBUTING: only a *CLOAD on a DOF listed under *DISTRIBUTING is passed on",
            &format!("line {}", BEFORE_LINE + 6),
        ],
    );
}
