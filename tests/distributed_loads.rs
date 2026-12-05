//! *SURFACE / *DLOAD behaviour beyond the stored ccx comparisons in ccx_reference.rs.

mod common;

fn run_stored_deck(name: &str) -> common::JobRun {
    let deck = std::fs::read_to_string(common::repo_path(&format!("tests/decks/{name}.inp")))
        .expect("read deck");
    let run = common::run_deck(name, &deck);
    assert!(run.succeeded(), "{name} failed:\n{}", run.stderr);
    run
}

#[test]
fn pressure_by_surface_name_equals_pressure_by_element_face_label() {
    let by_element = run_stored_deck("c3d8_pressure_elements");
    let by_surface = run_stored_deck("c3d8_pressure_surface");
    assert_eq!(by_element.dat_text(), by_surface.dat_text());
}

const MESH: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*BOUNDARY
1,1,3
2,1,3
3,1,3
4,1,3
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
";

fn run_with(model_extra: &str, loads: &str) -> common::JobRun {
    let deck = format!(
        "{MESH}{model_extra}*STEP\n*STATIC\n*DLOAD\n{loads}\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n"
    );
    common::run_deck("dload", &deck)
}

fn assert_fails_with(run: &common::JobRun, needles: &[&str]) {
    assert!(
        !run.succeeded(),
        "expected failure, stdout:\n{}",
        run.stdout
    );
    for needle in needles {
        assert!(
            run.stderr.contains(needle),
            "stderr lacks {needle:?}:\n{}",
            run.stderr
        );
    }
}

#[test]
fn gravity_without_density_is_an_error() {
    let run = run_with("", "EALL,GRAV,9810.,0.,0.,-1.");
    assert_fails_with(&run, &["GRAV", "STEEL", "*DENSITY"]);
}

#[test]
fn pressure_on_undefined_set_or_surface_names_it_and_its_line() {
    let run = run_with("", "NOPE,P2,1.");
    assert_fails_with(&run, &["NOPE", "line 24 of dload.inp"]);
}

#[test]
fn pressure_on_a_face_the_element_lacks_is_an_error() {
    let run = run_with("", "1,P7,1.");
    assert_fails_with(&run, &["face 7", "line 24 of dload.inp"]);
}

#[test]
fn node_surfaces_are_rejected() {
    let run = run_with("*SURFACE,NAME=S,TYPE=NODE\n5\n", "S,P,1.");
    assert_fails_with(&run, &["TYPE=NODE", "line 21 of dload.inp"]);
}

/// A node in no element, whose DOF 2 carries the pressure of a PxNP load (ccx tempload.f).
const PRESSURE_NODE: &str = "*NODE,NSET=NALL\n9,5,5,5\n*SURFACE,NAME=TOP\n1,S2\n";

fn run_with_pressure_node(dload: &str, boundary: &str) -> common::JobRun {
    let deck = format!(
        "{MESH}{PRESSURE_NODE}*STEP\n*STATIC\n*DLOAD\n{dload}\n*BOUNDARY{boundary}\n\
         *NODE PRINT,NSET=NALL\nU\n*EL PRINT,ELSET=EALL\nS\n*END STEP\n"
    );
    common::run_deck("dload", &deck)
}

fn assert_same_results(a: &common::JobRun, b: &common::JobRun) {
    assert!(a.succeeded(), "{}", a.stderr);
    assert!(b.succeeded(), "{}", b.stderr);
    assert_eq!(a.dat_text(), b.dat_text());
}

#[test]
fn network_pressure_equals_pressure_with_the_boundary_value_of_its_node() {
    let by_value = run_with_pressure_node("EALL,P2,-3.", "\n9,2,2,-3.");
    for dload in ["EALL,P2NP,9", "1,P2NP,9", "TOP,P5NP,9"] {
        assert_same_results(&run_with_pressure_node(dload, "\n9,2,2,-3."), &by_value);
    }
}

#[test]
fn network_pressure_adds_to_a_pressure_on_the_same_face() {
    assert_same_results(
        &run_with_pressure_node("EALL,P2NP,9\nEALL,P2,1.", "\n9,2,2,-3."),
        &run_with_pressure_node("EALL,P2,-2.", "\n9,2,2,-3."),
    );
}

#[test]
fn network_pressure_takes_the_boundary_value_at_the_end_of_the_step() {
    let deck = format!(
        "{MESH}{PRESSURE_NODE}*BOUNDARY\n9,2,2,7.\n*STEP\n*STATIC\n*DLOAD\nEALL,P2NP,9\n\
         *BOUNDARY\n9,2,2,-3.\n*NODE PRINT,NSET=NALL\nU\n*EL PRINT,ELSET=EALL\nS\n*END STEP\n"
    );
    assert_same_results(
        &common::run_deck("dload", &deck),
        &run_with_pressure_node("EALL,P2,-3.", "\n9,2,2,-3."),
    );
}

#[test]
fn network_pressure_without_a_boundary_on_dof_2_is_an_error() {
    let run = run_with_pressure_node("EALL,P2NP,9", "\n9,1,1,-3.");
    assert_fails_with(
        &run,
        &["P2NP", "node 9", "degree of freedom 2", "fluid network"],
    );
}

#[test]
fn network_pressure_on_an_undefined_node_is_an_error() {
    let run = run_with_pressure_node("EALL,P2NP,99", "\n9,2,2,-3.");
    assert_fails_with(&run, &["node 99 is not defined", "line 28 of dload.inp"]);
}

#[test]
fn network_pressure_node_must_be_an_integer() {
    let run = run_with_pressure_node("EALL,P2NP,-3.", "\n9,2,2,-3.");
    assert_fails_with(&run, &["not an integer", "line 28 of dload.inp"]);
}

#[test]
fn network_pressure_with_a_fixed_boundary_is_an_error() {
    let run = run_with_pressure_node("EALL,P2NP,9", ",FIXED\n9,2,2");
    assert_fails_with(&run, &["P2NP", "node 9", "FIXED"]);
}
