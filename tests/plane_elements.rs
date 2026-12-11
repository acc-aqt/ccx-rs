//! Plane strain and plane stress elements through the in-process entry point: a patch test per
//! element type, loads on the elements, and the errors for what is not supported.

mod common;

use std::fmt::Write as _;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

const YOUNG: f64 = 1000.0;
const NU: f64 = 0.3;
/// The strains exx, eyy and exy (tensor component) of the linear field.
const STRAIN: [f64; 3] = [1e-3, -4e-4, 3e-4];
/// Relative to the size of the field.
const TOLERANCE: f64 = 1e-12;

fn field([x, y]: [f64; 2]) -> [f64; 3] {
    let [exx, eyy, exy] = STRAIN;
    [exx * x + exy * y, exy * x + eyy * y, 0.0]
}

/// A patch of the unit square: four distorted quadrilaterals around an interior node, each
/// cut in two for triangles, with midside nodes for a quadratic type.
struct Patch {
    nodes: Vec<[f64; 2]>,
    elements: Vec<Vec<usize>>,
}

fn patch(vertices: usize, quadratic: bool) -> Patch {
    let mut nodes = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            nodes.push([0.5 * i as f64, 0.5 * j as f64]);
        }
    }
    nodes[4] = [0.57, 0.44];
    let mut elements = Vec::new();
    for first in [1, 2, 4, 5] {
        let quad = [first, first + 1, first + 4, first + 3];
        if vertices == 4 {
            elements.push(quad.to_vec());
        } else {
            elements.push(vec![quad[0], quad[1], quad[2]]);
            elements.push(vec![quad[0], quad[2], quad[3]]);
        }
    }
    if quadratic {
        for element in &mut elements {
            for k in 0..vertices {
                let (a, b) = (
                    nodes[element[k] - 1],
                    nodes[element[(k + 1) % vertices] - 1],
                );
                let middle = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                let known = nodes.iter().position(|&node| node == middle);
                let index = known.unwrap_or_else(|| {
                    nodes.push(middle);
                    nodes.len() - 1
                });
                element.push(index + 1);
            }
        }
    }
    Patch { nodes, elements }
}

/// The patch with the linear field prescribed on its edges only.
fn patch_deck(element_type: &str, patch: &Patch) -> String {
    let mut deck = String::from("*NODE,NSET=NALL\n");
    let mut boundary = String::from("*BOUNDARY\n");
    for (index, &[x, y]) in patch.nodes.iter().enumerate() {
        let id = index + 1;
        writeln!(deck, "{id},{x},{y},0").unwrap();
        if [x, y].iter().any(|&c| c == 0.0 || c == 1.0) {
            let [u, v, _] = field([x, y]);
            writeln!(boundary, "{id},1,1,{u}\n{id},2,2,{v}").unwrap();
        }
    }
    writeln!(deck, "*ELEMENT,TYPE={element_type},ELSET=EALL").unwrap();
    for (index, nodes) in patch.elements.iter().enumerate() {
        let ids: Vec<String> = nodes.iter().map(ToString::to_string).collect();
        writeln!(deck, "{},{}", index + 1, ids.join(",")).unwrap();
    }
    write!(
        deck,
        "*MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},{NU}\n*SOLID SECTION,ELSET=EALL,MATERIAL=M\n0.2\n\
         *STEP\n*STATIC\n{boundary}*END STEP\n"
    )
    .unwrap();
    deck
}

fn assert_close(actual: f64, expected: f64, scale: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= TOLERANCE * scale,
        "{what}: {actual} instead of {expected}"
    );
}

/// The strain and stress of the linear field, with no strain (CPE) or no stress (CPS) in z.
fn plane_state(element_type: &str) -> ([f64; 6], [f64; 6]) {
    let [exx, eyy, exy] = STRAIN;
    let ezz = if element_type.starts_with("CPS") {
        -NU / (1.0 - NU) * (exx + eyy)
    } else {
        0.0
    };
    let lambda = YOUNG * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
    let two_mu = YOUNG / (1.0 + NU);
    let normal = |e: f64| lambda * (exx + eyy + ezz) + two_mu * e;
    (
        [exx, eyy, ezz, exy, 0.0, 0.0],
        [
            normal(exx),
            normal(eyy),
            normal(ezz),
            two_mu * exy,
            0.0,
            0.0,
        ],
    )
}

fn assert_patch_reproduces_the_field(element_type: &str, vertices: usize, quadratic: bool) {
    let patch = patch(vertices, quadratic);
    let deck = patch_deck(element_type, &patch);
    let analysis = succeeded(solve_text("patch.inp", &deck));
    let result = &analysis.steps[0].result;
    for (index, &node) in patch.nodes.iter().enumerate() {
        for (dof, expected) in field(node).into_iter().enumerate() {
            let actual = result.displacements[index + 1][dof];
            let what = format!("{element_type}: u{} of node {}", dof + 1, index + 1);
            assert_close(actual, expected, 1e-3, &what);
        }
    }
    let (strain, stress) = plane_state(element_type);
    assert_eq!(result.integration_points.len(), patch.elements.len());
    for point in result.integration_points.iter().flatten() {
        for k in 0..6 {
            assert_close(point.strain[k], strain[k], 1e-3, element_type);
            assert_close(point.stress[k], stress[k], 1.0, element_type);
        }
    }
}

#[test]
fn linear_elements_reproduce_a_constant_strain() {
    assert_patch_reproduces_the_field("CPE3", 3, false);
    assert_patch_reproduces_the_field("CPE4", 4, false);
    assert_patch_reproduces_the_field("CPE4R", 4, false);
    assert_patch_reproduces_the_field("CPS3", 3, false);
    assert_patch_reproduces_the_field("CPS4", 4, false);
    assert_patch_reproduces_the_field("CPS4R", 4, false);
}

#[test]
fn quadratic_elements_reproduce_a_constant_strain() {
    assert_patch_reproduces_the_field("CPE6", 3, true);
    assert_patch_reproduces_the_field("CPE8", 4, true);
    assert_patch_reproduces_the_field("CPE8R", 4, true);
    assert_patch_reproduces_the_field("CPS6", 3, true);
    assert_patch_reproduces_the_field("CPS8", 4, true);
    assert_patch_reproduces_the_field("CPS8R", 4, true);
}

/// One CPE4 element; `section` is the rest of its section card and its data line, `step` the
/// cards of the step.
fn square(section: &str, step: &str) -> String {
    format!(
        "*NODE,NSET=NALL\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n\
         *ELEMENT,TYPE=CPE4,ELSET=EALL\n1,1,2,3,4\n*MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n\
         *SOLID SECTION,ELSET=EALL,MATERIAL=M{section}\n*BOUNDARY\n1,1,2\n2,2\n\
         *STEP\n*STATIC\n*CLOAD\n3,2,1.\n4,2,1.\n{step}*END STEP\n"
    )
}

/// The displacement of node 3 in y of the deck.
fn stretch(deck: &str) -> f64 {
    let analysis = succeeded(solve_text("square.inp", deck));
    analysis.steps[0].result.displacements[3][1]
}

#[test]
fn the_thickness_is_one_unless_the_section_gives_it() {
    // Uniaxial tension in plane strain: u = (1 - nu^2) F / (E t) with F = 2.
    let of_thickness = |t: f64| (1.0 - NU * NU) * 2.0 / (YOUNG * t);
    for (section, thickness) in [
        ("", 1.0),
        (",OFFSET=0.\n", 1.0),
        ("\n0.", 1.0),
        (",OFFSET=0\n0.25", 0.25),
    ] {
        let actual = stretch(&square(section, ""));
        assert_close(actual, of_thickness(thickness), 1e-2, section);
    }
}

/// Two unit squares in a row along x, 0.2 and 0.5 thick and without Poisson effect, pulled by
/// a total force of 1: every part stretches by its own uniform strain.
#[test]
fn elements_of_different_thickness_carry_the_same_force() {
    for element_type in ["CPE4", "CPS4", "CPS4R"] {
        let deck = format!(
            "*NODE,NSET=NALL\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,0,1,0\n5,1,1,0\n6,2,1,0\n\
             *ELEMENT,TYPE={element_type},ELSET=E1\n1,1,2,5,4\n\
             *ELEMENT,TYPE={element_type},ELSET=E2\n2,2,3,6,5\n\
             *MATERIAL,NAME=M\n*ELASTIC\n{YOUNG},0.\n\
             *SOLID SECTION,ELSET=E1,MATERIAL=M\n0.2\n\
             *SOLID SECTION,ELSET=E2,MATERIAL=M\n0.5\n\
             *BOUNDARY\n1,1,2\n4,1\n*STEP\n*STATIC\n*CLOAD\n3,1,0.5\n6,1,0.5\n*END STEP\n"
        );
        let analysis = succeeded(solve_text("strip.inp", &deck));
        let displacements = &analysis.steps[0].result.displacements;
        let first = 1.0 / (YOUNG * 0.2);
        let second = first + 1.0 / (YOUNG * 0.5);
        for (node, expected) in [(2, first), (5, first), (3, second), (6, second)] {
            assert_close(displacements[node][0], expected, 1e-2, element_type);
        }
    }
}

#[test]
fn the_reaction_of_an_original_node_is_that_of_its_expanded_nodes() {
    let deck = square("\n0.2", "");
    let analysis = succeeded(solve_text("square.inp", &deck));
    let forces = &analysis.steps[0].result.forces;
    for node in [1, 2] {
        assert_close(forces[node][1], -1.0, 1.0, "reaction");
    }
}

fn assert_rejected(deck: &str, needles: &[&str]) {
    assert_fails_with(solve_text("square.inp", deck), needles);
}

#[test]
fn a_deck_outside_the_plane_z_0_is_an_error() {
    let deck = square("", "").replace("3,1,1,0\n", "3,1,1,0.1\n");
    assert_rejected(&deck, &["node 3", "z=0.1", "2D elements", "plane z=0"]);
}

#[test]
fn an_offset_that_is_not_zero_is_an_error() {
    let deck = square(",OFFSET=0.5\n0.2", "");
    assert_rejected(&deck, &["*SOLID SECTION", "OFFSET=0.5"]);
}

#[test]
fn a_thickness_that_is_negative_or_not_alone_is_an_error() {
    assert_rejected(&square("\n-0.2", ""), &["negative"]);
    assert_rejected(&square("\n0.2,0.3", ""), &["thickness only"]);
    assert_rejected(&square("\n0.2\n0.3", ""), &["one data line"]);
}

/// The `.frd` file of the deck without its header, which holds the time of the run.
fn frd_of(deck: &str) -> String {
    let run = common::run_deck("square", deck);
    assert!(run.succeeded(), "{}", run.stderr);
    let frd = run.frd_text();
    frd[frd.find("    2C").expect("node block")..].to_string()
}

#[test]
fn the_last_output_parameter_of_the_first_step_decides_for_every_file_card() {
    let original = " -1         1    9    0    1\n -2         1         2         3         4\n";
    let solid = " -1         1    1    0    1\n \
                 -2         5         8        11        14         7        10        13        16\n";
    for (step, element) in [
        ("*NODE FILE\nU\n", original),
        ("*NODE FILE,OUTPUT=2D\nU\n", original),
        ("*NODE FILE,OUTPUT=3D\nU\n*EL FILE,OUTPUT=2D\nE\n", original),
        ("*NODE FILE,OUTPUT=3D\nU\n", solid),
        ("*NODE FILE,OUTPUT=2D\nU\n*EL FILE,OUTPUT=3D\nE\n", solid),
        ("*NODE FILE,OUTPUT=3D\nU\n*EL FILE\nE\n", solid),
    ] {
        let frd = frd_of(&square("", step));
        assert!(frd.contains(element), "{step}{frd}");
    }
}

#[test]
fn output_after_the_first_step_changes_nothing_but_gives_a_warning() {
    for (first, later) in [
        ("", ",OUTPUT=3D"),
        (",OUTPUT=2D", ",OUTPUT=3D"),
        (",OUTPUT=3D", ",OUTPUT=2D"),
    ] {
        let deck = |later: &str| {
            let step = format!(
                "*NODE FILE{first}\nU,RF\n*END STEP\n\
                 *STEP\n*STATIC\n*NODE FILE{later}\nU,RF\n*EL FILE\nE\n"
            );
            square("", &step)
        };
        assert_eq!(frd_of(&deck(later)), frd_of(&deck("")), "{first} {later}");
        let analysis = succeeded(solve_text("square.inp", &deck(later)));
        let warnings = format!("{:?}", analysis.diagnostics);
        assert!(
            warnings.contains("no effect in all but the first step"),
            "{warnings}"
        );
    }
}

#[test]
fn a_deck_without_file_requests_runs() {
    let analysis = succeeded(solve_text("square.inp", &square("", "")));
    assert_eq!(analysis.steps.len(), 1);
}

#[test]
fn the_parameter_output_needs_structural_elements() {
    let deck = "*NODE\n1,0,0,0\n*STEP\n*STATIC\n*NODE FILE,OUTPUT=3D\nU\n*END STEP\n";
    assert_rejected(deck, &["OUTPUT=", "without structural elements"]);
}

#[test]
fn a_distributed_load_is_an_error() {
    for load in ["1,P1,1.", "EALL,GRAV,9.81,0.,-1.,0."] {
        let step = format!("*DLOAD\n{load}\n");
        assert_rejected(&square("", &step), &["CPE4 element 1"]);
    }
}

/// Every edge of a plane stress element takes a pressure: that of one square under a unit
/// pressure on all its edges shrinks it evenly.
#[test]
fn a_pressure_acts_on_each_edge_of_a_plane_stress_element() {
    let deck = square("\n0.2", "").replace("CPE4", "CPS4").replace(
        "*CLOAD\n3,2,1.\n4,2,1.\n",
        "*DLOAD\nEALL,P1,1.\nEALL,P2,1.\n1,P3,1.\n1,P4,1.\n",
    );
    let analysis = succeeded(solve_text("square.inp", &deck));
    let strain = -(1.0 - NU) / YOUNG;
    let displacements = &analysis.steps[0].result.displacements;
    assert_close(displacements[3][0], strain, 1e-3, "u1");
    assert_close(displacements[3][1], strain, 1e-3, "u2");
}

#[test]
fn other_distributed_loads_on_plane_stress_elements_are_errors() {
    for (load, message) in [
        ("1,P5,1.", "no edge 5"),
        ("1,P1NP,3", "CPS4 element 1"),
        ("EALL,GRAV,9.81,0.,-1.,0.", "CPS4 element 1"),
        ("EALL,BX,1.", "CPS4 element 1"),
    ] {
        let deck = square("", &format!("*DLOAD\n{load}\n")).replace("CPE4", "CPS4");
        assert_rejected(&deck, &[message]);
    }
}

#[test]
fn a_pressure_on_a_set_of_plane_and_solid_elements_is_an_error() {
    let solid = "*NODE\n11,5,0,0\n12,6,0,0\n13,5,1,0\n14,5,0,1\n\
                 *ELEMENT,TYPE=C3D4,ELSET=EALL\n2,11,12,13,14\n*MATERIAL";
    let deck = square("", "*DLOAD\nEALL,P1,1.\n").replace("CPE4", "CPS4");
    assert_rejected(&deck.replace("*MATERIAL", solid), &["EALL", "solid"]);
}

#[test]
fn plane_strain_and_plane_stress_elements_at_a_node_are_an_error() {
    let deck = square("", "").replace(
        "*MATERIAL",
        "*NODE\n5,2,0,0\n6,2,1,0\n*ELEMENT,TYPE=CPS4,ELSET=EALL\n2,2,5,6,3\n*MATERIAL",
    );
    assert_rejected(&deck, &["CPE4", "CPS4", "node 2"]);
}

#[test]
fn a_solid_element_at_a_node_of_a_plane_element_is_an_error() {
    let deck = square("", "").replace(
        "*MATERIAL",
        "*NODE\n9,0,0,1\n*ELEMENT,TYPE=C3D4,ELSET=EALL\n2,1,2,3,9\n*MATERIAL",
    );
    assert_rejected(&deck, &["node 1", "solid element 2"]);
}

/// Where the line `text` stands in the deck, as an error names it.
fn line_of(deck: &str, text: &str) -> String {
    let index = deck.lines().position(|line| line.starts_with(text));
    format!("line {} of", index.expect("line") + 1)
}

#[test]
fn an_orientation_or_a_transform_is_an_error_at_its_card() {
    let deck = square(",ORIENTATION=O\n0.2", "")
        .replace("*BOUNDARY", "*ORIENTATION,NAME=O\n0,1,0,1,0,0\n*BOUNDARY");
    let line = line_of(&deck, "*SOLID SECTION");
    assert_rejected(&deck, &["*ORIENTATION", "CPE4 element 1", &line]);
    let deck = square("", "").replace("*MATERIAL", "*TRANSFORM,NSET=NALL\n0,1,0,1,0,0\n*MATERIAL");
    let line = line_of(&deck, "*TRANSFORM");
    assert_rejected(&deck, &["*TRANSFORM", "node 1", &line]);
}

#[test]
fn unsupported_constraint_cards_are_errors_at_their_line() {
    for (card, data) in [
        (
            "*CONTACT PAIR,INTERACTION=I,TYPE=SURFACE TO SURFACE",
            "SA,SB",
        ),
        ("*TIE,NAME=T", "SA,SB"),
        ("*COUPLING,REF NODE=1,SURFACE=SA,CONSTRAINT NAME=C", ""),
        ("*MPC", "BEAM,1,2"),
        ("*RIGID BODY,NSET=NALL,REF NODE=1,ROT NODE=2", ""),
    ] {
        let deck = square("", "").replace("*BOUNDARY", &format!("{card}\n{data}\n*BOUNDARY"));
        let name = card.split(',').next().unwrap();
        let deck = if name == "*COUPLING" {
            deck.replace("*BOUNDARY", "*KINEMATIC\n1,3\n*BOUNDARY")
        } else {
            deck
        };
        let line = line_of(&deck, name);
        assert_rejected(&deck, &[name, "structural elements", &line]);
    }
}

#[test]
fn an_equation_across_the_plane_is_an_error_at_its_line() {
    for (terms, node) in [
        ("3,1,1.,4,3,-1.", "node 4"),
        ("NALL,3,1.,4,1,-1.", "node 1"),
    ] {
        let equation = format!("*EQUATION\n 2\n{terms}\n*BOUNDARY");
        let deck = square("", "").replace("*BOUNDARY", &equation);
        assert_rejected(&deck, &["*EQUATION", node, &line_of(&deck, " 2")]);
    }
}

#[test]
fn a_node_without_a_nodal_thickness_is_an_error_at_the_section() {
    let deck = square(",NODAL THICKNESS\n*NODAL THICKNESS\n1,0.2", "");
    let line = line_of(&deck, "*SOLID SECTION");
    assert_rejected(&deck, &["node 2 of the CPE4 element 1", &line]);
}
