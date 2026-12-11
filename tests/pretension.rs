//! `*PRE-TENSION SECTION` through the in-process entry point: what a preload does to the
//! section, and the errors for what is not supported.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// Three CPE4 squares in a row along x, 0.2 thick, held unevenly at both ends so that the
/// stress varies over the height, and cut by a section between the first two. `step` holds
/// the cards of the step.
fn row(step: &str) -> String {
    format!(
        "*NODE,NSET=NALL\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n\
         5,0,1,0\n6,1,1,0\n7,2,1,0\n8,3,1,0\n20,0,0,0\n\
         *ELEMENT,TYPE=CPE4,ELSET=EALL\n1,1,2,6,5\n2,2,3,7,6\n3,3,4,8,7\n\
         *MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n*SOLID SECTION,ELSET=EALL,MATERIAL=M\n0.2\n\
         *BOUNDARY\n1,1,2\n5,1\n4,1,2\n\
         *SURFACE,NAME=S\n1,S2\n*PRE-TENSION SECTION,SURFACE=S,NODE=20\n1.,0.,0.\n\
         *STEP\n*STATIC\n{step}*END STEP\n"
    )
}

/// Per element the stress in x, evenly weighted over its integration points: that over any
/// section across the square, by the virtual displacement that moves all nodes of one side.
fn mean_stress_in_x(deck: &str) -> Vec<f64> {
    let analysis = succeeded(solve_text("row.inp", deck));
    let elements = &analysis.steps[0].result.integration_points;
    let mean = elements.iter().map(|points| {
        let sum: f64 = points.iter().map(|point| point.stress[0]).sum();
        sum / points.len() as f64
    });
    mean.collect()
}

#[test]
fn a_preload_given_as_a_force_is_the_resultant_across_the_section() {
    let deck = row("*CLOAD\n20,1,7.\n");
    for stress in mean_stress_in_x(&deck) {
        let resultant = stress * 0.2;
        assert!((resultant - 7.0).abs() < 1e-10, "{resultant}");
    }
    let analysis = succeeded(solve_text("row.inp", &deck));
    let points = &analysis.steps[0].result.integration_points[2];
    let spread = (points[0].stress[0] - points[2].stress[0]).abs();
    assert!(spread > 1.0, "the stress does not vary: {spread}");
}

#[test]
fn a_preload_given_as_a_displacement_is_the_overlap_of_the_two_sides() {
    let deck = row("*BOUNDARY\n20,1,1,0.01\n");
    let analysis = succeeded(solve_text("row.inp", &deck));
    let result = &analysis.steps[0].result;
    // The nodes 21 and 22 are those of element 1 at the section.
    for (partner, node) in [(21, 2), (22, 6)] {
        let [x, y] =
            [0, 1].map(|dof| result.displacements[partner][dof] - result.displacements[node][dof]);
        assert!((x - 0.01).abs() < 1e-14, "{x}");
        assert!(y.abs() < 1e-14, "{y}");
    }
    let resultants = mean_stress_in_x(&deck);
    assert!(
        resultants.iter().all(|&stress| stress > 1.0),
        "{resultants:?}"
    );
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("row.inp", deck), needles);
}

#[test]
fn a_section_that_is_not_supported_is_an_error() {
    let deck = row("");
    let with = |from: &str, to: &str| {
        assert!(deck.contains(from), "{from}");
        deck.replace(from, to)
    };
    assert_rejected(&with(",NODE=20", ""), &["NODE"]);
    assert_rejected(&with(",NODE=20", ",NODE=99"), &["NODE=99", "not defined"]);
    assert_rejected(&with("SURFACE=S,", "SURFACE=T,"), &["surface T"]);
    assert_rejected(&with("SURFACE=S,", "ELEMENT=1,"), &["element 1", "B31"]);
    assert_rejected(
        &with("SURFACE=S,", "ELEMENT=EALL,"),
        &["EALL", "one element"],
    );
    assert_rejected(&with(",NODE=20", ",NODE=NALL"), &["NALL", "one node"]);
    assert_rejected(
        &with("SURFACE=S,", "SURFACE=S,ELEMENT=1,"),
        &["SURFACE", "ELEMENT"],
    );
    assert_rejected(&with("SURFACE=S,", ""), &["SURFACE", "ELEMENT"]);
    assert_rejected(
        &with("*STEP\n", "*STEP\n*PRE-TENSION SECTION,SURFACE=S,NODE=20\n"),
        &["*PRE-TENSION SECTION must be placed before the first *STEP"],
    );
}

#[test]
fn a_surface_of_a_plane_element_takes_no_load_and_prints_no_force() {
    for card in [
        "*DSLOAD\nS,P,1.\n",
        "*DLOAD\nS,P2,1.\n",
        "*SECTION PRINT,SURFACE=S,NAME=N\nSOF\n",
    ] {
        assert_rejected(
            &row(card),
            &["surface S holds a face of the CPE4 element 1"],
        );
    }
}

#[test]
fn a_section_of_plane_stress_or_solid_elements_is_an_error() {
    assert_rejected(&row("").replace("CPE4", "CPS4"), &["CPS4 element 1"]);
    let deck = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n9,0,0,0\n\
                *ELEMENT,TYPE=C3D4,ELSET=E\n1,1,2,3,4\n\
                *SURFACE,NAME=S\n1,S1\n*PRE-TENSION SECTION,SURFACE=S,NODE=9\n0.,0.,1.\n";
    assert_rejected(deck, &["element 1", "not supported"]);
}
