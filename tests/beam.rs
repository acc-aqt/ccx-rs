//! Beam elements through the in-process entry point: a cantilever under an end moment, its
//! section forces and volume, and the errors for what is not supported.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};
use common::run_deck;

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

/// The deflections at the middle and the end of a cantilever of B32R elements with `section`
/// under a moment about `dof` at its end, with those of beam theory for the second moment of
/// area `inertia`. The ends of a hollow section are held and loaded through the corners of the
/// square around it, and the section deforms there: the cantilever is up to 0.11% softer, in
/// ccx 2.24 as well.
fn assert_bends_like_beam_theory(section: &str, dof: usize, inertia: f64) {
    const MOMENT: f64 = 1e-3;
    let end = 2 * ELEMENTS + 1;
    let step = format!("*CLOAD\n{end},{dof},{MOMENT}\n");
    let deck = cantilever("B32R", section, &step);
    let analysis = succeeded(solve_text("beam.inp", &deck));
    let displacements = &analysis.steps[0].result.displacements;
    let across = if dof == 6 { 1 } else { 2 };
    for node in [ELEMENTS + 1, end] {
        let x = LENGTH * (node - 1) as f64 / (2 * ELEMENTS) as f64;
        let expected = MOMENT * x * x / (2.0 * YOUNG * inertia);
        let actual = displacements[node][across].abs();
        assert!(
            (actual / expected - 1.0).abs() < 2e-3,
            "{section}: {actual} instead of {expected} at x = {x} under a moment about {dof}"
        );
    }
}

/// A pipe bends with I = pi (r^4 - r_i^4) / 4 about any axis.
#[test]
fn a_pipe_bends_like_beam_theory() {
    let [outer, wall] = [0.1, 0.02];
    let inner: f64 = outer - wall;
    let inertia = std::f64::consts::PI * (outer.powi(4) - inner.powi(4)) / 4.0;
    let section =
        format!("*BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=PIPE\n{outer},{wall}\n0.,0.,1.\n");
    for dof in [5, 6] {
        assert_bends_like_beam_theory(&section, dof, inertia);
    }
}

/// The second moment of area of a box about its centroid, along the first of `[size, other]`:
/// a rectangle `size` x `other` with the walls `[low, high]` across `size` and
/// `[other_low, other_high]` across `other`, less the hole.
fn box_inertia(
    size: f64,
    other: f64,
    [low, high]: [f64; 2],
    [other_low, other_high]: [f64; 2],
) -> f64 {
    let hole = [size - low - high, other - other_low - other_high];
    let hole_middle = (low - high) / 2.0;
    let area = size * other - hole[0] * hole[1];
    let centroid = -hole[0] * hole[1] * hole_middle / area;
    let outer = other * size.powi(3) / 12.0 + size * other * centroid.powi(2);
    let inner =
        hole[1] * hole[0].powi(3) / 12.0 + hole[0] * hole[1] * (hole_middle - centroid).powi(2);
    outer - inner
}

/// A box with walls of four thicknesses: t1 to t4 at +1, +2, -1 and -2 of the section. ccx
/// puts the points on the middle lines of the walls, which is exact for thin walls only: at
/// these, 1% of the box, it costs less than the ends do.
#[test]
fn a_box_bends_like_beam_theory() {
    let [a, b] = [0.2, 0.1];
    let walls = [0.002, 0.001, 0.003, 0.0015];
    let [t1, t2, t3, t4] = walls;
    let section = format!(
        "*BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=BOX\n{a},{b},{t1},{t2},{t3},{t4}\n0.,0.,1.\n"
    );
    // The first direction of the section is z: a moment about y bends the box across a.
    assert_bends_like_beam_theory(&section, 5, box_inertia(a, b, [t3, t1], [t4, t2]));
    assert_bends_like_beam_theory(&section, 6, box_inertia(b, a, [t4, t2], [t3, t1]));
}

/// The section forces of a cantilever of B32R elements loaded at its end across the beam, as
/// `*EL FILE` writes them on the original nodes: no axial force or torsion, the load as shear
/// force, and the moment of the load about the section. The `.frd` holds the forces along the
/// two directions of the section and along the beam, then the moments about the beam and about
/// the two directions of the section. The load bends the beam far, but a linear step takes the
/// sections where they were at its start, as ccx does.
#[test]
fn section_forces_of_a_cantilever_are_those_of_statics() {
    const LOAD: f64 = 1e-3;
    let end = 2 * ELEMENTS + 1;
    let step =
        format!("*CLOAD\n{end},2,{LOAD}\n*NODE FILE,OUTPUT=2D\nU\n*EL FILE,SECTION FORCES\nS\n");
    let run = run_deck("beam", &cantilever("B32R", &rectangle(), &step));
    assert!(run.succeeded(), "{}", run.stderr);
    let frd = run.frd();
    let stress = frd.result(1, "STRESS");
    assert_eq!(stress.rows.len(), end);
    for row in &stress.rows {
        let x = LENGTH * (row.node - 1) as f64 / (2 * ELEMENTS) as f64;
        let v = &row.values;
        let at = format!("node {}: {v:?}", row.node);
        assert!(v[2].abs() < 1e-3 * LOAD, "axial force at {at}");
        assert!(v[3].abs() < 1e-3 * LOAD * LENGTH, "torsion at {at}");
        let shear = v[0].hypot(v[1]);
        assert!((shear / LOAD - 1.0).abs() < 1e-3, "shear force at {at}");
        let bending = v[4].hypot(v[5]);
        let moment = LOAD * (LENGTH - x);
        assert!(
            (bending - moment).abs() < 1e-3 * LOAD * LENGTH,
            "bending moment at {at}"
        );
    }
}

#[test]
fn section_forces_need_the_output_on_the_original_nodes() {
    let step = "*EL FILE,SECTION FORCES\nS\n";
    let deck = cantilever("B32", &rectangle(), step);
    assert_rejected(&deck, &["line", "SECTION FORCES", "OUTPUT=3D"]);
    let step = "*EL FILE,OUTPUT=3D,SECTION FORCES\nS\n";
    let deck = cantilever("B32", &rectangle(), step);
    assert_rejected(&deck, &["line", "SECTION FORCES", "OUTPUT=3D"]);
}

/// `EVOL` on `*EL PRINT`: the volume of each beam, that of its section times its length,
/// and with `TOTALS=YES` their sum.
#[test]
fn the_volume_of_beams_is_their_section_times_their_length() {
    let step = "*EL PRINT,ELSET=EALL,TOTALS=YES\nEVOL\n";
    let run = run_deck("beam", &cantilever("B32R", &rectangle(), step));
    assert!(run.succeeded(), "{}", run.stderr);
    let dat = run.dat_text();
    let [a, b] = SECTION;
    let each = a * b * LENGTH / ELEMENTS as f64;
    let rows: String = (1..=ELEMENTS)
        .map(|id| format!("{id:>10}  {each:.6E}\n"))
        .collect();
    let expected = format!(
        " volume (element, volume) for set EALL and time  0.1000000E+01\n\n{rows}\n \
         total volume for set EALL and time  0.1000000E+01\n\n        {:.6E}",
        each * ELEMENTS as f64
    )
    .replace("E-", "E-0");
    assert!(dat.contains(&expected), "{dat}\nlacks\n{expected}");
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
fn pipes_and_boxes_on_other_beams_than_b32r_are_an_error() {
    let pipe = "*BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=PIPE\n0.1,0.02\n";
    let box_section =
        "*BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=BOX\n0.2,0.1,0.02,0.01,0.02,0.01\n";
    for element_type in ["B31", "B31R", "B32"] {
        for (section, name) in [(pipe, "SECTION=PIPE"), (box_section, "SECTION=BOX")] {
            let deck = cantilever(element_type, section, "");
            assert_rejected(&deck, &["line", element_type, name, "B32R"]);
        }
    }
}

/// ccx reads the first four characters; ccx-rs matches the name exactly (ADR 0002).
#[test]
fn a_section_name_that_only_starts_like_a_supported_one_is_an_error() {
    for name in ["RECTANGULAR", "CIRCLE", "PIPES", "BOXED"] {
        let section = rectangle().replace("SECTION=RECT", &format!("SECTION={name}"));
        let deck = cantilever("B32R", &section, "");
        assert_rejected(&deck, &[&format!("unsupported SECTION={name}")]);
    }
}

#[test]
fn nodal_thickness_on_a_pipe_or_box_is_an_error() {
    let section = rectangle().replace("SECTION=RECT", "SECTION=PIPE,NODAL THICKNESS");
    let deck = cantilever("B32R", &section, "");
    assert_rejected(&deck, &["line", "NODAL THICKNESS", "PIPE"]);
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
