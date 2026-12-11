//! Membrane elements through the in-process entry point: uniaxial tension per element type,
//! and the errors for what is not supported.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

const YOUNG: f64 = 1000.0;
const NU: f64 = 0.3;
const STRETCH: f64 = 1e-3;
const THICKNESS: f64 = 0.2;

const VERTICES: &str = "1,0,0,0\n2,2,0,0\n3,2,1,0\n4,0,1,0\n";
const MIDSIDES: &str = "5,1,0,0\n6,2,0.5,0\n7,1,1,0\n8,0,0.5,0\n";

/// A rectangle of 2 by 1 with symmetry at x=0 and y=0, stretched along x and free to narrow
/// along y and in its thickness.
fn rectangle(element_type: &str, nodes: &str, elements: &str) -> String {
    format!(
        "*NODE,NSET=NALL\n{nodes}*NSET,NSET=LEFT\n{left}\n*NSET,NSET=RIGHT\n{right}\n\
         *NSET,NSET=LOWER\n{lower}\n\
         *ELEMENT,TYPE={element_type},ELSET=EALL\n{elements}\
         *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},{NU}\n\
         *MEMBRANE SECTION,ELSET=EALL,MATERIAL=M,OFFSET=0.\n{THICKNESS}\n\
         *BOUNDARY\nLEFT,1\nLOWER,2\nNALL,3\n\
         *STEP\n*STATIC\n*BOUNDARY\nRIGHT,1,1,{end}\n*END STEP\n",
        left = if nodes.contains("\n8,") {
            "1,4,8"
        } else {
            "1,4"
        },
        right = if nodes.contains("\n6,") {
            "2,3,6"
        } else {
            "2,3"
        },
        lower = if nodes.contains("\n5,") {
            "1,2,5"
        } else {
            "1,2"
        },
        end = 2.0 * STRETCH,
    )
}

fn assert_close(actual: f64, expected: f64, scale: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-11 * scale,
        "{what}: {actual} instead of {expected}"
    );
}

fn assert_uniaxial_stress(analysis: &ccx_rs::Analysis, what: &str) {
    let points = analysis.steps[0].result.integration_points.iter().flatten();
    for point in points {
        let stress = [YOUNG * STRETCH, 0.0, 0.0, 0.0, 0.0, 0.0];
        for (actual, expected) in point.stress.iter().zip(stress) {
            assert_close(*actual, expected, YOUNG * STRETCH, what);
        }
    }
}

#[test]
fn a_stretched_membrane_is_in_plane_stress() {
    let quadratic = [VERTICES, MIDSIDES].concat();
    for (element_type, nodes, elements) in [
        ("M3D4", VERTICES, "1,1,2,3,4\n"),
        ("M3D4R", VERTICES, "1,1,2,3,4\n"),
        ("M3D8", &quadratic, "1,1,2,3,4,5,6,7,8\n"),
    ] {
        let deck = rectangle(element_type, nodes, elements);
        let analysis = succeeded(solve_text("membrane.inp", &deck));
        let result = &analysis.steps[0].result;
        for node in [3, 4] {
            let narrowing = result.displacements[node][1];
            assert_close(narrowing, -NU * STRETCH, STRETCH, element_type);
        }
        assert_uniaxial_stress(&analysis, element_type);
        let pull = result.forces[2][0] + result.forces[3][0];
        let pull = pull
            + if nodes == VERTICES {
                0.0
            } else {
                result.forces[6][0]
            };
        assert_close(pull, YOUNG * STRETCH * THICKNESS, 1.0, element_type);
    }
}

/// Every node is held in the plane: the middle nodes at a vertex that several quadratic
/// membranes share are in no MPC, so such elements do not pass the test above, and an M3D8R
/// with straight edges has a mechanism.
#[test]
fn a_quadratic_membrane_held_at_every_node_is_in_plane_stress() {
    let triangle = "1,0,0,0\n2,2,0,0\n3,0,1,0\n4,1,0,0\n5,1,0.5,0\n6,0,0.5,0\n";
    let quad = "1,0,0,0\n2,1,0,0\n3,1.1,0.9,0\n4,0,1,0\n\
                5,0.5,0,0\n6,1.05,0.5,0\n7,0.55,0.95,0\n8,0,0.5,0\n";
    for (element_type, nodes, count) in [("M3D6", triangle, 6), ("M3D8R", quad, 8)] {
        let ids: Vec<String> = (1..=count).map(|id| id.to_string()).collect();
        let mut boundary = String::from("*BOUNDARY\nNALL,3\n");
        for line in nodes.lines() {
            let fields: Vec<f64> = line.split(',').map(|f| f.parse().unwrap()).collect();
            let (id, ux, uy) = (fields[0], STRETCH * fields[1], -NU * STRETCH * fields[2]);
            boundary += &format!("{id},1,1,{ux}\n{id},2,2,{uy}\n");
        }
        let deck = format!(
            "*NODE,NSET=NALL\n{nodes}*ELEMENT,TYPE={element_type},ELSET=EALL\n1,{}\n\
             *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},{NU}\n\
             *MEMBRANE SECTION,ELSET=EALL,MATERIAL=M\n{THICKNESS}\n\
             *STEP\n*STATIC\n{boundary}*END STEP\n",
            ids.join(",")
        );
        let analysis = succeeded(solve_text("membrane.inp", &deck));
        assert_uniaxial_stress(&analysis, element_type);
    }
}

/// The top of an M3D3 element turns against its bottom without any strain at its points, so
/// the stiffness matrix is singular but for round-off.
#[test]
fn a_stretched_m3d3_membrane_is_in_plane_stress() {
    let deck = rectangle("M3D3", VERTICES, "1,1,2,3\n2,1,3,4\n");
    let analysis = succeeded(solve_text("membrane.inp", &deck));
    for node in [3, 4] {
        let narrowing = analysis.steps[0].result.displacements[node][1];
        assert_close(narrowing, -NU * STRETCH, STRETCH, "M3D3");
    }
    assert_uniaxial_stress(&analysis, "M3D3");
}

/// M3D3 elements and, apart from them, one quadratic membrane that is held at every node.
fn m3d3_and(element_type: &str) -> String {
    let nodes = "11,0,3,0\n12,1,3,0\n13,1,4,0\n14,0,4,0\n\
                 15,0.5,3,0\n16,1,3.5,0\n17,0.5,4,0\n18,0,3.5,0\n";
    rectangle("M3D3", VERTICES, "1,1,2,3\n2,1,3,4\n").replace(
        "*MATERIAL",
        &format!(
            "*NODE,NSET=NHELD\n{nodes}*ELEMENT,TYPE={element_type},ELSET=EALL\n\
             3,11,12,13,14,15,16,17,18\n*BOUNDARY\nNHELD,1,3\n*MATERIAL"
        ),
    )
}

/// The motion without stiffness of M3D8R can show in the results.
#[test]
fn m3d3_elements_in_a_deck_with_m3d8r_are_singular() {
    let analysis = succeeded(solve_text("membrane.inp", &m3d3_and("M3D8")));
    let narrowing = analysis.steps[0].result.displacements[3][1];
    assert_close(narrowing, -NU * STRETCH, STRETCH, "M3D3 and M3D8");
    assert_rejected(&m3d3_and("M3D8R"), &["singular"]);
}

#[test]
fn elements_other_than_m3d3_that_are_not_held_are_singular() {
    let unheld = square().replace("LEFT,1\n", "");
    let unheld = unheld.replace("*BOUNDARY\nRIGHT,1,1,0.002\n", "*CLOAD\n3,1,1.\n");
    assert!(unheld.contains("*CLOAD"));
    assert_rejected(&unheld, &["singular"]);
    let plane = unheld
        .replace("M3D4", "CPS4")
        .replace("MEMBRANE", "SOLID")
        .replace(",OFFSET=0.", "");
    assert_rejected(&plane, &["singular"]);
}

fn square() -> String {
    rectangle("M3D4", VERTICES, "1,1,2,3,4\n")
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("membrane.inp", deck), needles);
}

#[test]
fn a_section_needs_a_positive_thickness_and_nothing_else() {
    let section = format!("{THICKNESS}\n*BOUNDARY");
    let with = |line: &str| square().replace(&section, &format!("{line}*BOUNDARY"));
    assert_rejected(&with(""), &["one data line with the thickness"]);
    assert_rejected(&with("0.1\n0.2\n"), &["one data line with the thickness"]);
    assert_rejected(&with("0.1,0.2\n"), &["thickness only"]);
    assert_rejected(&with("0.\n"), &["not positive"]);
}

#[test]
fn an_option_of_the_section_that_is_not_supported_is_an_error() {
    let with = |options: &str| square().replace("OFFSET=0.", options);
    assert_rejected(&with("OFFSET=0.5"), &["*MEMBRANE SECTION", "OFFSET=0.5"]);
    for option in ["COMPOSITE", "NODAL THICKNESS", "ORIENTATION=O"] {
        let name = option.split('=').next().unwrap().replace(' ', "");
        assert_rejected(&with(option), &[&name]);
    }
}

#[test]
fn membranes_and_membrane_sections_belong_together() {
    let deck = square().replace("*MEMBRANE SECTION", "*SOLID SECTION");
    assert_rejected(&deck, &["element 1", "*MEMBRANE SECTION"]);
    let deck = square().replace("TYPE=M3D4", "TYPE=CPE4");
    assert_rejected(&deck, &["element 1 is not a membrane element"]);
}

#[test]
fn a_distributed_load_is_an_error() {
    let deck = square().replace("*END STEP", "*DLOAD\n1,P1,1.\n*END STEP");
    assert_rejected(&deck, &["M3D4 element 1"]);
}

#[test]
fn a_plane_element_at_a_node_of_a_membrane_is_an_error() {
    let deck = square().replace(
        "*MATERIAL",
        "*NODE\n5,1,2,0\n*ELEMENT,TYPE=CPE3,ELSET=EP\n2,4,3,5\n*MATERIAL",
    );
    let deck = deck.replace(
        "*BOUNDARY\nLEFT",
        "*SOLID SECTION,ELSET=EP,MATERIAL=M\n*BOUNDARY\nLEFT",
    );
    assert_rejected(&deck, &["share node 4"]);
}
