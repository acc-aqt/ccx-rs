//! Shell elements through the in-process entry point: a patch in tension, a plate against the
//! same plate of solids, a strip under an edge moment, and the errors for what is not supported.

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
    assert_rejected(&with("OFFSET=X"), &["OFFSET=X is not a number"]);
    for data in ["", "0.\n", "-1.\n", "0.1,3\n", "0.1\n0.2\n"] {
        let deck = square().replace("MATERIAL=M\n0.1\n", &format!("MATERIAL=M\n{data}"));
        assert_rejected(&deck, &["line", "thickness"]);
    }
}

/// A square of one S8R element with a composite section of the layers `layers`.
fn composite(parameters: &str, layers: &str) -> String {
    pulled_square("S8R", "1,1,2,3,4,5,6,7,8\n").replace(
        "*SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.1\n",
        &format!("*SHELL SECTION,ELSET=EALL,COMPOSITE{parameters}\n{layers}"),
    )
}

/// Pulled along the plate, each layer of a symmetric composite is strained alike and carries the
/// stress of its own material.
#[test]
fn the_layers_of_a_pulled_composite_plate_carry_the_stress_of_their_material() {
    let deck = pulled_square("S6", "1,1,2,3,5,6,9\n2,1,3,4,9,7,8\n").replace(
        "*SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.1\n",
        &format!(
            "*MATERIAL,NAME=STIFF\n*ELASTIC\n{},0.3\n\
             *SHELL SECTION,ELSET=EALL,COMPOSITE\n0.03,,M\n0.04,,STIFF\n0.03,,M\n",
            3.0 * YOUNG
        ),
    );
    let analysis = succeeded(solve_text("composite.inp", &deck));
    for points in &analysis.steps[0].result.integration_points {
        assert_eq!(points.len(), 18);
        for (index, point) in points.iter().enumerate() {
            let expected = if index / 6 == 1 { 3.0 } else { 1.0 };
            let expected = [0.0, 0.0, expected, 0.0, 0.0, 0.0];
            for (actual, expected) in point.stress.iter().zip(expected) {
                assert!(
                    (actual - expected).abs() < 1e-9,
                    "{index}: {:?}",
                    point.stress
                );
            }
        }
    }
}

#[test]
fn what_composite_sections_do_not_take_is_an_error() {
    assert_rejected(
        &pulled_square("S8", "1,1,2,3,4,5,6,7,8\n")
            .replace("MATERIAL=M\n0.1\n", "COMPOSITE\n.05,,M\n.05,,M\n"),
        &["element 1 is not an S6 or S8R element"],
    );
    let layers = ".05,,M\n.05,,M\n";
    assert_rejected(&composite(",NODAL THICKNESS", layers), &["NODALTHICKNESS"]);
    assert_rejected(&composite(",MATERIAL=M", layers), &["MATERIAL"]);
    assert_rejected(
        &composite("", ".05,1,M\n.05,,M\n"),
        &["line", "second field"],
    );
    assert_rejected(
        &composite("", ".05,,M\n.05,,M,,1\n"),
        &["line", "orientation only"],
    );
    assert_rejected(&composite("", ".05,,M\n0.,,M\n"), &["line", "thickness 0"]);
    assert_rejected(&composite("", ".05,,M\n.05,,X\n"), &["line", "material X"]);
    assert_rejected(&composite("", ".05,,M\n.05,,M,O\n"), &["orientation O"]);
    assert_rejected(&composite("", ""), &["a data line per layer"]);
    let twice = composite("", layers).replacen(
        "*BOUNDARY",
        "*SHELL SECTION,ELSET=EALL,MATERIAL=M\n.1\n*BOUNDARY",
        1,
    );
    assert_rejected(
        &twice,
        &["a second section for the composite shell element 1"],
    );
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

/// A clamped strip under a moment at its other end bends to a circle: w = M x² / (2 E I).
/// Without a Poisson effect the quadratic shells hold this exactly.
#[test]
fn a_clamped_plate_strip_bends_to_a_circle_under_an_edge_moment() {
    const MOMENT: f64 = 0.1;
    let mut held = String::new();
    let mut loads = String::new();
    for (row, share) in [(0, 1.0), (1, 4.0), (2, 1.0)] {
        writeln!(held, "{},1,6", node(0, row, 2)).unwrap();
        let end = node(2 * ELEMENTS, row, 2);
        writeln!(loads, "{end},5,{}", MOMENT * share / 6.0).unwrap();
    }
    let inertia = WIDTH * THICKNESS.powi(3) / 12.0;
    let deck = format!(
        "{}*MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.\n\
         *SHELL SECTION,ELSET=EALL,MATERIAL=M\n{THICKNESS}\n*BOUNDARY\n{held}\
         *STEP\n*STATIC\n*CLOAD\n{loads}*END STEP\n",
        shell_strip("S8")
    );
    let analysis = succeeded(solve_text("strip.inp", &deck));
    let displacements = &analysis.steps[0].result.displacements;
    for (column, row) in [(ELEMENTS, 1), (ELEMENTS, 2), (2 * ELEMENTS, 0)] {
        let along = LENGTH * column as f64 / (2 * ELEMENTS) as f64;
        // The moment about y lowers the end.
        let expected = -MOMENT * along.powi(2) / (2.0 * YOUNG * inertia);
        let actual = displacements[node(column, row, 2)][2];
        assert!(
            (actual / expected - 1.0).abs() < 1e-6,
            "{actual} instead of {expected} at {along}"
        );
    }
}

#[test]
fn rotations_and_moments_at_nodes_without_rotations_are_errors() {
    let solid = "*NODE\n11,0,0,-1\n12,1,0,-1\n13,0,1,-1\n14,0,0,-2\n\
                 *ELEMENT,TYPE=C3D4,ELSET=SOLID\n2,11,13,12,14\n\
                 *SOLID SECTION,ELSET=SOLID,MATERIAL=M\n*MATERIAL";
    for card in ["*BOUNDARY\n11,4,4", "*CLOAD\n11,4,1."] {
        let deck = square().replace("*STATIC\n", &format!("*STATIC\n{card}\n"));
        let deck = deck.replace("*MATERIAL", solid);
        assert_rejected(&deck, &["line", "degree of freedom 4 on node 11"]);
    }
}

#[test]
fn loads_and_surfaces_on_shells_are_errors() {
    for card in ["*DLOAD\nEALL,P1,1.", "*DLOAD\nEALL,GRAV,1.,0,0,1"] {
        let deck = square().replace("*STATIC\n", &format!("*STATIC\n{card}\n"));
        assert_rejected(&deck, &["line"]);
    }
    let surface = square().replace("*MATERIAL", "*SURFACE,NAME=S\nEALL,S1\n*MATERIAL");
    let deck = surface.replace("*STATIC\n", "*STATIC\n*DLOAD\nS,P,1.\n");
    assert_rejected(&deck, &["surface S holds a face of the S4 element 1"]);
    let deck = square().replace("*MATERIAL", "*SURFACE,NAME=S\nEALL,S7\n*MATERIAL");
    assert_rejected(&deck, &["element 1 has no face 7"]);
}

/// The hand-written deck `name` of a shell on a block, with more surfaces and its contact pair
/// replaced.
fn shell_on_a_block(name: &str, surfaces: &str, pair: &str) -> String {
    let path = common::repo_path(&format!("tests/decks/{name}.inp"));
    let deck = std::fs::read_to_string(path).expect("read the deck");
    let deck = deck.replace(
        "*SURFACE INTERACTION",
        &format!("{surfaces}*SURFACE INTERACTION"),
    );
    let (head, tail) = deck.split_once("*CONTACT PAIR").expect("a contact pair");
    let (_, rest) = tail.split_once("*STEP").expect("a step");
    format!("{head}{pair}*STEP{rest}")
}

#[test]
fn contact_other_than_between_shells_and_solids_is_an_error() {
    let surfaces = "*SURFACE,NAME=OTHERSHELL\n101,S2\n*SURFACE,NAME=SBOTTOM\n1,S1\n\
                    *SURFACE,NAME=MIXED\n101,S1\n5,S2\n*SURFACE,NAME=NODES,TYPE=NODE\n\
                    NSHELL\n";
    let pair = |kind: &str, line: &str| {
        format!("*CONTACT PAIR,INTERACTION=SI,TYPE={kind} TO SURFACE\n{line}\n")
    };
    let needles = [
        "*CONTACT PAIR in a deck with structural elements",
        "shell faces",
    ];
    let tied =
        |line: &str| shell_on_a_block("contact_shell_tied", surfaces, &pair("SURFACE", line));
    for line in [
        "SSHELL,OTHERSHELL",
        "SBOTTOM,SSOLID",
        "MIXED,SSOLID",
        "SSOLID,MIXED",
    ] {
        assert_rejected(&tied(line), &needles);
    }
    for line in ["SSHELL,SSOLID", "NODES,SSOLID", "SSOLID,SSHELL"] {
        let deck = shell_on_a_block("contact_shell_master", surfaces, &pair("NODE", line));
        // With the tension value that node-to-surface contact needs.
        assert_rejected(&deck.replace("1.E6,,", "1.E6,1.,"), &needles);
    }
    succeeded(solve_text("shell.inp", &tied("SSHELL,SSOLID")));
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

/// Two flanges at a right angle that a knot joins along their common edge, through which
/// the edge is turned by `angle` about y in ten increments.
fn turned_flanges(angle: f64) -> String {
    format!(
        "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,1,0,1\n6,1,1,1\n\
         *ELEMENT,TYPE=S4,ELSET=EALL\n1,1,2,3,4\n2,2,5,6,3\n\
         *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.3\n\
         *SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.1\n\
         *STEP,NLGEOM,INC=100\n*STATIC\n0.1,1.\n\
         *BOUNDARY\n2,1,4\n2,5,5,{angle}\n2,6,6\n3,1,4\n3,5,5,{angle}\n3,6,6\n*END STEP\n"
    )
}

#[test]
fn a_knot_turned_by_a_large_rotation_keeps_its_shape() {
    let angle = 1.5_f64;
    let analysis = succeeded(solve_text("knot.inp", &turned_flanges(angle)));
    let result = &analysis.steps[0].result;
    // About y the flanges turn without stress: node 5 one above node 2, node 1 one before.
    // The iterations stop short of the exact rotation by a few 1e-9.
    let (sin, cos) = angle.sin_cos();
    for (node, expected) in [(5, [sin, 0.0, cos - 1.0]), (1, [1.0 - cos, 0.0, sin])] {
        let actual = result.displacements[node];
        for (actual, expected) in actual.iter().zip(expected) {
            assert!(
                (actual - expected).abs() < 1e-7,
                "node {node}: {actual} {expected}"
            );
        }
    }
    for point in result.integration_points.iter().flatten() {
        let largest = point.stress.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
        assert!(largest < 1e-6 * YOUNG, "{:?}", point.stress);
    }
}

#[test]
fn normals_that_are_not_supported_are_errors() {
    let with = |lines: &str| square().replace("*MATERIAL", &format!("*NORMAL\n{lines}*MATERIAL"));
    assert_rejected(&with("7,1,0,0,1\n"), &["element 7 is not defined"]);
    assert_rejected(&with("1,1,0,0,0\n"), &["normal is zero"]);
    let truss = with("2,11,0,0,1\n").replace(
        "*SHELL SECTION",
        "*NODE\n11,5,0,0\n12,6,0,0\n*ELEMENT,TYPE=T3D2,ELSET=BAR\n2,11,12\n\
         *SOLID SECTION,ELSET=BAR,MATERIAL=M\n0.01\n*SHELL SECTION",
    );
    assert_rejected(&truss, &["T3D2 element 2"]);
    let in_step = square().replace("*STATIC\n", "*STATIC\n*NORMAL\n1,1,0,0,1\n");
    assert_rejected(&in_step, &["*NORMAL", "before the first *STEP"]);
}

#[test]
fn a_normal_at_a_node_that_is_not_the_elements_is_dropped_with_a_warning() {
    let deck = square().replace("*MATERIAL", "*NORMAL\n1,9,0,0,1\n*MATERIAL");
    let analysis = succeeded(solve_text("shell.inp", &deck));
    let warnings: Vec<_> = (analysis.diagnostics.iter())
        .filter_map(|d| match d {
            ccx_rs::Diagnostic::Warning(w) => Some(w.as_str()),
            ccx_rs::Diagnostic::Info(_) => None,
        })
        .collect();
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("node 9 does not belong to element 1")),
        "{warnings:?}"
    );
}
