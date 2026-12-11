//! Shell elements through the in-process entry point: a patch in tension, a plate against the
//! same plate of solids, and the errors for what is not supported.

mod common;

use std::fmt::Write as _;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

const YOUNG: f64 = 1000.0;

/// A square of side 2 with the thickness 0.1 in the plane x=y, held against rigid motion and
/// pulled along z by a strain of 1e-3.
fn pulled_square(element_type: &str, elements: &str) -> String {
    format!(
        "*NODE,NSET=NALL\n1,0,0,0\n2,1.5,1.5,0\n3,1.5,1.5,2\n4,0,0,2\n5,.75,.75,0\n\
         6,1.5,1.5,1\n7,.75,.75,2\n8,0,0,1\n9,.75,.75,1\n*NSET,NSET=LOWER\n1,2,5\n\
         *NSET,NSET=UPPER\n3,4,7\n\
         *ELEMENT,TYPE={element_type},ELSET=EALL\n{elements}\
         *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.3\n\
         *SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.1\n\
         *BOUNDARY\nLOWER,3\n1,1,2\n4,1,2\n*EQUATION\n2\n2,1,1.,2,2,-1.\n\
         *STEP\n*STATIC\n*BOUNDARY\nUPPER,3,3,0.002\n*END STEP\n"
    )
}

/// One S8R element is left out: its expansion has motions without stiffness.
#[test]
fn a_pulled_plate_is_in_uniaxial_stress() {
    for (element_type, elements) in [
        ("S3", "1,1,2,3\n2,1,3,4\n"),
        ("S4", "1,1,2,3,4\n"),
        ("S4R", "1,1,2,3,4\n"),
        ("S6", "1,1,2,3,5,6,9\n2,1,3,4,9,7,8\n"),
        ("S8", "1,1,2,3,4,5,6,7,8\n"),
    ] {
        let analysis = succeeded(solve_text(
            "shell.inp",
            &pulled_square(element_type, elements),
        ));
        for point in analysis.steps[0].result.integration_points.iter().flatten() {
            for (actual, expected) in point.stress.iter().zip([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]) {
                assert!(
                    (actual - expected).abs() < 1e-9,
                    "{element_type}: {:?}",
                    point.stress
                );
            }
        }
    }
}

const LENGTH: f64 = 10.0;
const WIDTH: f64 = 2.0;
const THICKNESS: f64 = 0.5;
const FORCE: f64 = 0.1;
const ELEMENTS: usize = 8;

/// The grid points (column, row) of a quadratic element with its lowest ones at `column`.
const QUAD8: [[usize; 2]; 8] = [
    [0, 0],
    [2, 0],
    [2, 2],
    [0, 2],
    [1, 0],
    [2, 1],
    [1, 2],
    [0, 1],
];

fn node(column: usize, row: usize, layer: usize) -> usize {
    1 + column + 100 * row + 1000 * layer
}

fn node_card(layers: std::ops::RangeInclusive<usize>) -> String {
    let mut card = "*NODE\n".to_string();
    for layer in layers {
        for row in 0..=2 {
            for column in 0..=2 * ELEMENTS {
                let x = column as f64 * LENGTH / (2 * ELEMENTS) as f64;
                let y = row as f64 * WIDTH / 2.0;
                let z = (layer as f64 - 2.0) * THICKNESS / 4.0;
                writeln!(card, "{},{x},{y},{z}", node(column, row, layer)).unwrap();
            }
        }
    }
    card
}

/// The deflection at the middle of a strip of `elements`, hinged at the ends of its middle
/// plane, whose nodes are those of layer 2, and bent by a force spread over its middle line.
fn deflection(elements: &str) -> f64 {
    let mut held = String::new();
    let mut loads = String::new();
    for (row, share) in [(0, 1.0), (1, 4.0), (2, 1.0)] {
        writeln!(
            held,
            "{},1,3\n{},2,3",
            node(0, row, 2),
            node(2 * ELEMENTS, row, 2)
        )
        .unwrap();
        writeln!(
            loads,
            "{},3,{}",
            node(ELEMENTS, row, 2),
            FORCE * share / 6.0
        )
        .unwrap();
    }
    let deck = format!(
        "{elements}*MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.3\n*BOUNDARY\n{held}\
         *STEP\n*STATIC\n*CLOAD\n{loads}*END STEP\n"
    );
    let section = deck.find("*BOUNDARY").expect("a boundary");
    let (head, tail) = deck.split_at(section);
    let card = if elements.contains("TYPE=S") {
        format!("*SHELL SECTION,ELSET=EALL,MATERIAL=M\n{THICKNESS}\n")
    } else {
        "*SOLID SECTION,ELSET=EALL,MATERIAL=M\n".to_string()
    };
    let analysis = succeeded(solve_text("strip.inp", &format!("{head}{card}{tail}")));
    analysis.steps[0].result.displacements[node(ELEMENTS, 1, 2)][2]
}

fn solid_strip() -> String {
    let mut deck = node_card(0..=4) + "*ELEMENT,TYPE=C3D20,ELSET=EALL\n";
    for (id, (column, layer)) in (0..ELEMENTS)
        .flat_map(|e| [(2 * e, 0), (2 * e, 2)])
        .enumerate()
    {
        let at = |points: &[[usize; 2]], up: usize| -> Vec<usize> {
            let points = points.iter();
            points
                .map(|[c, r]| node(column + c, *r, layer + up))
                .collect()
        };
        let (vertices, midsides) = QUAD8.split_at(4);
        let nodes = [
            at(vertices, 0),
            at(vertices, 2),
            at(midsides, 0),
            at(midsides, 2),
            at(vertices, 1),
        ];
        let nodes: Vec<String> = nodes.concat().iter().map(usize::to_string).collect();
        let (first, second) = nodes.split_at(10);
        writeln!(
            deck,
            "{},{},\n{}",
            id + 1,
            first.join(","),
            second.join(",")
        )
        .unwrap();
    }
    deck
}

fn shell_strip(element_type: &str) -> String {
    let mut deck = node_card(2..=2) + &format!("*ELEMENT,TYPE={element_type},ELSET=EALL\n");
    for element in 0..ELEMENTS {
        let nodes = QUAD8.map(|[c, r]| node(2 * element + c, r, 2).to_string());
        writeln!(deck, "{},{}", element + 1, nodes.join(",")).unwrap();
    }
    deck
}

#[test]
fn a_plate_of_shells_bends_as_one_of_solids() {
    let solid = deflection(&solid_strip());
    // As a beam, whose Poisson effect across is free.
    let inertia = WIDTH * THICKNESS.powi(3) / 12.0;
    let beam = FORCE * LENGTH.powi(3) / (48.0 * YOUNG * inertia);
    assert!(
        (solid / beam - 1.0).abs() < 0.03,
        "{solid} as a beam {beam}"
    );
    let shell = deflection(&shell_strip("S8"));
    assert!((shell / solid - 1.0).abs() < 0.01, "{shell} to {solid}");
}

fn square() -> String {
    pulled_square("S4", "1,1,2,3,4\n")
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("shell.inp", deck), needles);
}

#[test]
fn options_of_the_section_that_are_not_supported_are_errors() {
    let with =
        |option: &str| square().replace("MATERIAL=M\n0.1", &format!("MATERIAL=M,{option}\n0.1"));
    assert_rejected(&with("ORIENTATION=O"), &["orientation O is not defined"]);
    let distributed = with("ORIENTATION=O").replace(
        "*MATERIAL,",
        "*DISTRIBUTION,NAME=D\n,1,0,0,0,1,0\n1,0,1,0,1,0,0\n*ORIENTATION,NAME=O\nD\n*MATERIAL,",
    );
    assert_rejected(&distributed, &["orientation O", "*DISTRIBUTION", "line"]);
    assert_rejected(&with("COMPOSITE"), &["*SHELLSECTION", "COMPOSITE"]);
    assert_rejected(&with("OFFSET=X"), &["OFFSET=X is not a number"]);
    for data in ["", "0.\n", "-1.\n", "0.1,3\n", "0.1\n0.2\n"] {
        let deck = square().replace("MATERIAL=M\n0.1\n", &format!("MATERIAL=M\n{data}"));
        assert_rejected(&deck, &["line", "thickness"]);
    }
}

#[test]
fn shells_and_shell_sections_belong_together() {
    let deck = square().replace("*SHELL SECTION", "*SOLID SECTION");
    assert_rejected(&deck, &["element 1", "*SHELL SECTION"]);
    let deck = square().replace("TYPE=S4", "TYPE=M3D4");
    assert_rejected(&deck, &["element 1 is not a shell element"]);
}

#[test]
fn nodal_thickness_still_needs_the_data_line_that_ccx_reads() {
    let deck = square().replace("MATERIAL=M\n0.1\n", "MATERIAL=M,NODAL THICKNESS\n");
    assert_rejected(&deck, &["*SHELL SECTION", "data line"]);
}

#[test]
fn a_section_in_a_step_is_an_error() {
    let deck = square().replace(
        "*STATIC\n",
        "*STATIC\n*SHELL SECTION,ELSET=EALL,MATERIAL=M\n1.\n",
    );
    assert_rejected(&deck, &["*SHELL SECTION", "line"]);
}

#[test]
fn rotations_and_moments_are_errors() {
    for card in ["*BOUNDARY\n3,4,4", "*CLOAD\n3,4,1."] {
        let deck = square().replace("*STATIC\n", &format!("*STATIC\n{card}\n"));
        assert_rejected(&deck, &["degree of freedom 4 on node 3"]);
    }
}

#[test]
fn loads_and_surfaces_on_shells_are_errors() {
    for card in ["*DLOAD\nEALL,P1,1.", "*DLOAD\nEALL,GRAV,1.,0,0,1"] {
        let deck = square().replace("*STATIC\n", &format!("*STATIC\n{card}\n"));
        assert_rejected(&deck, &["line"]);
    }
    let deck = square().replace("*MATERIAL", "*SURFACE,NAME=S\nEALL,S1\n*MATERIAL");
    assert_rejected(&deck, &["surface on the S4 element 1"]);
}

#[test]
fn a_pressure_on_shells_and_other_elements_is_an_error() {
    let deck = square()
        .replace(
            "*NSET,NSET=LOWER",
            "*NODE\n11,5,0,0\n12,6,0,0\n13,5,1,0\n*NSET,NSET=LOWER",
        )
        .replace(
            "*SHELL SECTION",
            "*ELEMENT,TYPE=M3D3,ELSET=SKIN\n2,11,12,13\n*ELSET,ELSET=BOTH\nEALL,SKIN\n\
             *MEMBRANE SECTION,ELSET=SKIN,MATERIAL=M\n1.\n*SHELL SECTION",
        )
        .replace("*STATIC\n", "*STATIC\n*DLOAD\nBOTH,P,1.\n");
    assert_rejected(&deck, &["pressure P on BOTH", "element 2"]);
}

#[test]
fn local_stresses_at_the_nodes_are_an_error() {
    let deck = square().replace("*END STEP", "*EL FILE,GLOBAL=NO\nS\n*END STEP");
    assert_rejected(&deck, &["GLOBAL=NO", "shell"]);
}

#[test]
fn a_plane_element_at_a_node_of_a_shell_is_an_error() {
    let deck = square()
        .replace("1.5,1.5,0\n", "1.5,0,0\n")
        .replace("3,1.5,1.5,2\n4,0,0,2", "3,1.5,2,0\n4,0,2,0")
        .replace(
            "*MATERIAL",
            "*ELEMENT,TYPE=CPS3,ELSET=FLAT\n2,1,2,3\n*SOLID SECTION,ELSET=FLAT,MATERIAL=M\n*MATERIAL",
        );
    assert_rejected(&deck, &["S4 and CPS3 elements share node 1"]);
}
