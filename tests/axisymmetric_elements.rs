//! Axisymmetric elements through the in-process entry point: the Lamé cylinder, what their
//! wedge of two degrees does to the loads, plane sections and forces of the deck, and the
//! errors for what is not supported.

mod common;

use std::fmt::Write as _;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// Four elements through the wall of a cylinder 1 <= r <= 2 that cannot stretch along its axis,
/// under a pressure of 100 on the bore.
fn cylinder(element_type: &str) -> String {
    let mut deck = String::from("*NODE,NSET=NALL\n");
    for layer in 0..3 {
        for i in 0..=8 {
            let r = 1.0 + 0.125 * f64::from(i);
            let y = 0.0625 * f64::from(layer);
            writeln!(deck, "{},{r},{y},0", 10 * layer + i + 1).unwrap();
        }
    }
    writeln!(deck, "*ELEMENT,TYPE={element_type},ELSET=EALL").unwrap();
    for e in 0..4 {
        let n = 2 * e + 1;
        let (a, b, c, d) = (n, n + 2, n + 22, n + 20);
        writeln!(
            deck,
            "{},{a},{b},{c},{d},{},{},{},{}",
            e + 1,
            n + 1,
            n + 12,
            n + 21,
            n + 10
        )
        .unwrap();
    }
    deck.push_str(
        "*MATERIAL,NAME=M\n*ELASTIC\n210000.,0.3\n*SOLID SECTION,ELSET=EALL,MATERIAL=M\n\
         *BOUNDARY\nNALL,2,2\n*STEP\n*STATIC\n*DLOAD\n1,P4,100.\n*END STEP\n",
    );
    deck
}

#[test]
fn a_cylinder_under_pressure_widens_like_the_lame_solution() {
    // A = p a^2 / (b^2 - a^2), B = A b^2, u = (1 + nu) / E ((1 - 2 nu) A r + B / r).
    let (a, b) = (100.0 / 3.0, 400.0 / 3.0);
    let exact = |r: f64| 1.3 / 210_000.0 * (0.4 * a * r + b / r);
    for element_type in ["CAX8", "CAX8R"] {
        let analysis = succeeded(solve_text("cylinder.inp", &cylinder(element_type)));
        let displacements = &analysis.steps[0].result.displacements;
        for (node, r) in [(1, 1.0), (21, 1.0), (5, 1.5), (9, 2.0)] {
            let error = displacements[node][0] / exact(r) - 1.0;
            assert!(error.abs() < 1e-3, "{element_type} node {node}: {error}");
        }
    }
}

/// A ring of one CAX4 element, held along its lower edge and loaded by 360 along the axis, and
/// beside it a plane stress square, pulled by 2. `section` is the data line of the square.
fn ring_and_square(section: &str, files: &str) -> String {
    format!(
        "*NODE,NSET=NALL\n1,1,0,0\n2,2,0,0\n3,2,1,0\n4,1,1,0\n\
         11,0,0,0\n12,1,0,0\n13,1,1,0\n14,0,1,0\n\
         *ELEMENT,TYPE=CAX4,ELSET=RING\n1,1,2,3,4\n*ELEMENT,TYPE=CPS4,ELSET=SQUARE\n2,11,12,13,14\n\
         *MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n*SOLID SECTION,ELSET=RING,MATERIAL=M\n\
         *SOLID SECTION,ELSET=SQUARE,MATERIAL=M\n{section}\
         *BOUNDARY\n1,2\n2,2\n11,1,2\n12,2\n*STEP\n*STATIC\n*CLOAD\n3,2,180.\n4,2,180.\n\
         13,2,1.\n14,2,1.\n{files}*END STEP\n"
    )
}

#[test]
fn the_forces_are_those_of_the_wedge_and_the_frd_file_shows_those_of_the_circle() {
    let analysis = succeeded(solve_text("ring.inp", &ring_and_square("", "")));
    let forces = &analysis.steps[0].result.forces;
    let reaction = forces[1][1] + forces[2][1];
    assert!((reaction + 2.0).abs() < 1e-10, "{reaction}");

    let reaction_in_file = |files: &str, nodes: &[usize]| {
        let run = common::run_deck("ring", &ring_and_square("", files));
        assert!(run.succeeded(), "{}", run.stderr);
        let frd = run.frd_text();
        let block = &frd[frd.find("FORC").expect("FORC block")..];
        let force = |node: &usize| -> f64 {
            let start = format!(" -1{node:>10}");
            let line = block.lines().find(|line| line.starts_with(&start));
            line.expect("node")[25..37].trim().parse().expect("number")
        };
        nodes.iter().map(force).sum::<f64>()
    };
    let in_2d = reaction_in_file("*NODE FILE\nRF\n", &[1, 2]);
    assert!((in_2d + 360.0).abs() < 1e-2, "{in_2d}");
    // The expanded nodes of nodes 1 and 2.
    let in_3d = reaction_in_file("*NODE FILE,OUTPUT=3D\nRF\n", &[15, 17, 18, 20]);
    assert!((in_3d + 2.0).abs() < 1e-4, "{in_3d}");
}

#[test]
fn the_thickness_of_a_plane_section_is_divided_like_the_loads_unless_it_is_the_default() {
    // u = F / (E t) with the force 2 / 180.
    for (section, thickness) in [("0.5\n", 0.5 / 180.0), ("0.\n", 1.0), ("", 1.0)] {
        let analysis = succeeded(solve_text("ring.inp", &ring_and_square(section, "")));
        let actual = analysis.steps[0].result.displacements[13][1];
        let expected = 2.0 / 180.0 / (1000.0 * thickness);
        assert!((actual / expected - 1.0).abs() < 1e-10, "{section}{actual}");
    }
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("ring.inp", deck), needles);
}

#[test]
fn a_thickness_for_a_set_of_axisymmetric_and_other_elements_is_an_error() {
    let both =
        "*ELSET,ELSET=BOTH\nRING,SQUARE\n*SOLID SECTION,ELSET=BOTH,MATERIAL=M\n0.5\n*BOUNDARY";
    let deck = ring_and_square("", "").replace("*BOUNDARY", both);
    assert_rejected(&deck, &["*SOLIDSECTION", "axisymmetric"]);
}

#[test]
fn nodal_thickness_in_a_deck_with_axisymmetric_elements_is_an_error() {
    let deck = ring_and_square("", "").replace(
        "ELSET=SQUARE,MATERIAL=M\n",
        "ELSET=SQUARE,MATERIAL=M,NODAL THICKNESS\n*NODAL THICKNESS\nNALL,0.5\n",
    );
    assert_rejected(&deck, &["NODAL THICKNESS", "axisymmetric", "line 18 of"]);
}

#[test]
fn elements_of_other_families_in_a_deck_with_axisymmetric_ones_are_errors() {
    let membrane = ring_and_square("0.5\n", "")
        .replace("CPS4", "M3D4")
        .replace(
            "*SOLID SECTION,ELSET=SQUARE",
            "*MEMBRANE SECTION,ELSET=SQUARE",
        );
    assert_rejected(&membrane, &["axisymmetric", "M3D4 element 2", "line 13 of"]);
    let plane_strain = ring_and_square("", "")
        .replace("CPS4", "CPE4")
        .replace("2,11,12,13,14", "2,11,12,3,14");
    assert_rejected(&plane_strain, &["CAX4", "CPE4", "node 3"]);
}

#[test]
fn other_distributed_loads_on_axisymmetric_elements_are_errors() {
    for (load, message) in [
        ("RING,P5,1.", "no edge 5"),
        ("RING,GRAV,9.81,0.,-1.,0.", "CAX4 element 1"),
        ("RING,BY,1.", "CAX4 element 1"),
        ("SQUARE,CENTRIF,1.,0.,0.,0.,0.,1.,0.", "CPS4 element 2"),
    ] {
        let deck = ring_and_square("", &format!("*DLOAD\n{load}\n"));
        assert_rejected(&deck, &[message]);
    }
}
