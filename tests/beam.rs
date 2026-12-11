//! Beam elements through the in-process entry point: a cantilever under an end moment, and
//! the errors for what is not supported.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

const YOUNG: f64 = 1000.0;
const LENGTH: f64 = 4.0;
const ELEMENTS: usize = 4;
/// The section: its size along the direction of the section and across it.
const SECTION: [f64; 2] = [0.2, 0.1];

/// A cantilever of `element_type` elements along x, held at x = 0, with `section` and `step`
/// cards. Nodes count from 1 every half element.
fn cantilever(element_type: &str, section: &str, step: &str) -> String {
    let nodes: String = (0..=2 * ELEMENTS)
        .map(|i| {
            let x = LENGTH * i as f64 / (2 * ELEMENTS) as f64;
            format!("{},{x},0,0\n", i + 1)
        })
        .collect();
    let elements: String = (0..ELEMENTS)
        .map(|e| {
            let first = 2 * e + 1;
            let [middle, last] = [first + 1, first + 2];
            if element_type.starts_with("B32") {
                format!("{},{first},{middle},{last}\n", e + 1)
            } else {
                // Two elements a half element long, numbered like their first nodes.
                format!("{first},{first},{middle}\n{middle},{middle},{last}\n")
            }
        })
        .collect();
    format!(
        "*NODE,NSET=NALL\n{nodes}*ELEMENT,TYPE={element_type},ELSET=EALL\n{elements}\
         *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.\n{section}*BOUNDARY\n1,1,6\n\
         *STEP\n*STATIC\n{step}*END STEP\n"
    )
}

fn rectangle() -> String {
    let [a, b] = SECTION;
    format!("*BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=RECT\n{a},{b}\n0.,0.,1.\n")
}

/// A moment about the direction of the section (z) bends the beam in the plane x-y to a
/// circle: v = M x² / (2 E I) with I = a b³ / 12 for the size b across it. The moment acts on
/// the corners of the end section only, which shows a little along the beam.
#[test]
fn a_cantilever_bends_to_a_circle_under_an_end_moment() {
    const MOMENT: f64 = 1e-3;
    let [a, b] = SECTION;
    let inertia = a * b.powi(3) / 12.0;
    let end = 2 * ELEMENTS + 1;
    for element_type in ["B32", "B32R"] {
        let step = format!("*CLOAD\n{end},6,{MOMENT}\n");
        let deck = cantilever(element_type, &rectangle(), &step);
        let analysis = succeeded(solve_text("beam.inp", &deck));
        let displacements = &analysis.steps[0].result.displacements;
        for node in [ELEMENTS + 1, end] {
            let x = LENGTH * (node - 1) as f64 / (2 * ELEMENTS) as f64;
            let expected = MOMENT * x * x / (2.0 * YOUNG * inertia);
            let actual = displacements[node][1];
            assert!(
                (actual / expected - 1.0).abs() < 1e-5,
                "{element_type}: {actual} instead of {expected} at x = {x}"
            );
        }
    }
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("beam.inp", deck), needles);
}

#[test]
fn a_circular_section_on_a_linear_beam_is_an_error() {
    let circle = "*BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=CIRC\n0.2\n";
    for element_type in ["B31", "B31R"] {
        let deck = cantilever(element_type, circle, "");
        assert_rejected(&deck, &["line", "circular section", "B32"]);
    }
}

#[test]
fn what_beam_sections_do_not_support_is_an_error() {
    for (from, to, needle) in [
        ("SECTION=RECT", "SECTION=PIPE", "SECTION=PIPE"),
        ("SECTION=RECT", "SECTION=BOX", "SECTION=BOX"),
        ("SECTION=RECT", "SECTION=RECT,OFFSET1=0.5", "OFFSET1"),
        (
            "SECTION=RECT",
            "SECTION=RECT,NODAL THICKNESS",
            "NODALTHICKNESS",
        ),
    ] {
        let deck = cantilever("B32", &rectangle().replace(from, to), "");
        assert_rejected(&deck, &["line", needle]);
    }
}

#[test]
fn beams_that_meet_at_an_angle_are_an_error() {
    let deck = cantilever("B31", &rectangle(), "").replace("9,4,0,0", "9,3.5,1,0");
    assert_rejected(&deck, &["beam elements", "node 8", "knot"]);
}

#[test]
fn coordinates_of_the_points_of_b32r_elements_are_an_error() {
    let step = "*EL PRINT,ELSET=EALL\nCOORD\n";
    let deck = cantilever("B32R", &rectangle(), step);
    assert_rejected(&deck, &["line", "COORD", "B32R"]);
}

/// ccx 2.24 makes MPCs with zero coefficients when a step fixes a rotation of a beam again
/// after the boundary conditions were taken away with OP=NEW.
#[test]
fn fixing_a_rotation_again_after_op_new_is_an_error() {
    let step = "*END STEP\n*STEP\n*STATIC\n*BOUNDARY,OP=NEW\n1,1,6\n";
    let deck = cantilever("B32", &rectangle(), step);
    assert_rejected(&deck, &["line", "DOF 4 of node 1", "OP=NEW"]);
}

#[test]
fn loads_on_beams_but_concentrated_ones_are_errors() {
    for card in ["*DLOAD\nEALL,GRAV,9.81,0.,0.,-1.\n", "*DLOAD\n1,P1,1.\n"] {
        let deck = cantilever("B32", &rectangle(), card);
        assert_rejected(&deck, &["line", "B32 element"]);
    }
}
