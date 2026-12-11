//! Truss elements through the in-process entry point: a bar in tension, and the errors for
//! what is not supported.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

const YOUNG: f64 = 1000.0;
const AREA: f64 = 0.04;
const FORCE: f64 = 3.0;

/// A bar from (0,0,0) to `end`, held at its start and along its axis, pulled at its end by
/// `FORCE`.
fn bar(element_type: &str, end: [f64; 3]) -> String {
    let [x, y, z] = end;
    let length = (x * x + y * y + z * z).sqrt();
    let [fx, fy, fz] = end.map(|x| FORCE * x / length);
    // Two more bars across the first one hold its end.
    let (a, b) = if x.abs() > 0.5 * length {
        ([y, -x, 0.0], [z, 0.0, -x])
    } else {
        ([y, -x, 0.0], [0.0, z, -y])
    };
    let point = |v: [f64; 3]| format!("{},{},{}", x + v[0], y + v[1], z + v[2]);
    let held = if z == 0.0 {
        format!("*NODE\n4,{}\n", point(a))
    } else {
        format!("*NODE\n4,{}\n5,{}\n", point(a), point(b))
    };
    let across = if z == 0.0 {
        "2,2,4\n"
    } else {
        "2,2,4\n3,2,5\n"
    };
    let (held_dof3, kind) = if z == 0.0 {
        ("2,3\n4,1,3\n", "T2D2")
    } else {
        ("4,1,3\n5,1,3\n", "T3D2")
    };
    format!(
        "*NODE\n1,0,0,0\n2,{x},{y},{z}\n{held}\
         *ELEMENT,TYPE={element_type},ELSET=EALL\n1,1,2\n\
         *ELEMENT,TYPE={kind},ELSET=EALL\n{across}\
         *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.3\n\
         *SOLID SECTION,ELSET=EALL,MATERIAL=M\n{AREA}\n\
         *BOUNDARY\n1,1,3\n{held_dof3}\
         *STEP\n*STATIC\n*CLOAD\n2,1,{fx}\n2,2,{fy}\n2,3,{fz}\n*END STEP\n"
    )
}

fn assert_close(actual: f64, expected: f64, scale: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-9 * scale,
        "{what}: {actual} instead of {expected}"
    );
}

#[test]
fn a_bar_in_tension_has_the_stress_f_over_a_and_stretches_by_fl_over_ea() {
    for (element_type, end) in [
        ("T2D2", [5.0, 0.0, 0.0]),
        ("T2D2", [3.0, 4.0, 0.0]),
        ("T3D2", [2.0, 3.0, 6.0]),
        ("T3D2", [6.0, -2.0, 3.0]),
    ] {
        let analysis = succeeded(solve_text("truss.inp", &bar(element_type, end)));
        let result = &analysis.steps[0].result;
        let length = end.iter().map(|x| x * x).sum::<f64>().sqrt();
        let axis = end.map(|x| x / length);
        let what = format!("{element_type} to {end:?}");

        let stretch = FORCE * length / (YOUNG * AREA);
        for (actual, along) in result.displacements[2].iter().zip(axis) {
            assert_close(*actual, stretch * along, stretch, &what);
        }
        for (actual, along) in result.forces[1].iter().zip(axis) {
            assert_close(*actual, -FORCE * along, FORCE, &what);
        }
        let stress = FORCE / AREA;
        let [a, b, c] = axis;
        for point in &result.integration_points[0] {
            let expected = [a * a, b * b, c * c, a * b, a * c, b * c];
            for (actual, expected) in point.stress.iter().zip(expected) {
                assert_close(*actual, stress * expected, stress, &what);
            }
        }
    }
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("truss.inp", deck), needles);
}

fn inclined_bar() -> String {
    bar("T3D2", [2.0, 3.0, 6.0])
}

#[test]
fn a_section_needs_the_area_of_its_trusses() {
    let section = format!("MATERIAL=M\n{AREA}\n");
    for other in [
        "MATERIAL=M\n",
        "MATERIAL=M\n0.\n",
        "MATERIAL=M,NODAL THICKNESS\n",
    ] {
        let deck = inclined_bar().replace(&section, other);
        assert_rejected(&deck, &["element 1", "truss", "area"]);
    }
}

#[test]
fn a_nonlinear_step_is_an_error() {
    let deck = inclined_bar().replace("*STEP\n", "*STEP,NLGEOM\n");
    let line = deck.lines().position(|line| line == "1,1,2").unwrap() + 1;
    let line = format!("line {line} of");
    assert_rejected(&deck, &["T3D2 element 1", "nonlinear step", &line]);
}

#[test]
fn a_load_on_the_element_is_an_error() {
    let deck = inclined_bar().replace("*END STEP", "*DLOAD\n1,P1,1.\n*END STEP");
    assert_rejected(&deck, &["T3D2 element 1"]);
}

#[test]
fn a_truss_without_length_is_an_error() {
    let deck = inclined_bar().replace("\n1,0,0,0\n", "\n1,2,3,6\n");
    assert_rejected(&deck, &["T3D2 element 1", "no direction"]);
}

/// A bar in the plane with a triangle of `element_type` at its end, held at its other nodes.
fn with_triangle(element_type: &str, section: &str) -> String {
    let deck = bar("T2D2", [3.0, 4.0, 0.0]);
    deck.replace(
        "*MATERIAL",
        &format!(
            "*NODE\n21,9,4,0\n22,9,9,0\n\
             *ELEMENT,TYPE={element_type},ELSET=EP\n9,2,21,22\n*MATERIAL"
        ),
    )
    .replace(
        "*BOUNDARY\n1,1",
        &format!("*{section},ELSET=EP,MATERIAL=M\n0.1\n*BOUNDARY\n21,1,3\n22,1,3\n1,1"),
    )
}

#[test]
fn a_membrane_at_a_node_of_a_truss_is_an_error() {
    let deck = with_triangle("M3D3", "MEMBRANE SECTION");
    assert_rejected(&deck, &["M3D3 and T2D2 elements share node 2"]);
}

#[test]
fn a_truss_moves_with_a_plane_element_at_its_node() {
    let analysis = succeeded(solve_text(
        "truss.inp",
        &with_triangle("CPS3", "SOLID SECTION"),
    ));
    let result = &analysis.steps[0].result;
    // The triangle holds the loaded node as well.
    let alone = bar("T2D2", [3.0, 4.0, 0.0]);
    let alone = succeeded(solve_text("truss.inp", &alone));
    let along = |u: [f64; 3]| 0.6 * u[0] + 0.8 * u[1];
    let (joined, alone) = (
        along(result.displacements[2]),
        along(alone.steps[0].result.displacements[2]),
    );
    assert!(0.0 < joined && joined < alone, "{joined} {alone}");
    // The stress in the truss is that of its elongation.
    let axial = YOUNG * joined / 5.0;
    let point = &result.integration_points[0][0].stress;
    assert_close(point[0] + point[1], axial, axial, "axial stress");
}
