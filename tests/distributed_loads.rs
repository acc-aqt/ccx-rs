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

#[test]
fn dsload_pressure_on_a_surface_equals_dload_pressure_by_element_face_label() {
    let by_element = run_stored_deck("c3d8_pressure_elements");
    let surface_deck = common::repo_path("tests/decks/c3d8_pressure_surface.inp");
    let deck = std::fs::read_to_string(surface_deck)
        .expect("read deck")
        .replace("*DLOAD", "*DSLOAD");
    let by_dsload = common::run_deck("c3d8_pressure_elements", &deck);
    assert!(
        by_dsload.succeeded(),
        "*DSLOAD failed:\n{}",
        by_dsload.stderr
    );
    assert_eq!(by_dsload.dat_text(), by_element.dat_text());
}

const SURFACE_S: &str = "*SURFACE,NAME=S\nEALL,S2\n";

fn solve_steps(model_extra: &str, steps: &[&str]) -> ccx_rs::Result<ccx_rs::Analysis> {
    let steps: String = steps
        .iter()
        .map(|loads| format!("*STEP\n*STATIC\n{loads}\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n"))
        .collect();
    common::in_memory::solve_text("dsload.inp", &format!("{MESH}{model_extra}{steps}"))
}

#[test]
fn dsload_op_new_replaces_the_dload_pressures_of_the_previous_step() {
    let with_dsload = solve_steps(SURFACE_S, &["*DLOAD\n1,P2,1.", "*DSLOAD,OP=NEW\nS,P,2."]);
    let with_dload = solve_steps("", &["*DLOAD\n1,P2,1.", "*DLOAD,OP=NEW\n1,P2,2."]);
    common::in_memory::assert_same_results(
        &common::in_memory::succeeded(with_dsload),
        &common::in_memory::succeeded(with_dload),
    );
}

#[test]
fn dsload_amplitude_scales_the_pressure_like_dload() {
    let amplitude = "*AMPLITUDE,NAME=A\n0.,0.,1.,0.5\n";
    let with_dsload = solve_steps(
        &format!("{amplitude}{SURFACE_S}"),
        &["*DSLOAD,AMPLITUDE=A\nS,P,2."],
    );
    let with_dload = solve_steps(amplitude, &["*DLOAD,AMPLITUDE=A\n1,P2,2."]);
    common::in_memory::assert_same_results(
        &common::in_memory::succeeded(with_dsload),
        &common::in_memory::succeeded(with_dload),
    );
}

#[test]
fn dsload_labels_other_than_p_are_unsupported() {
    for label in ["P2", "P1NU", "PNU", "GRAV", "TRSHR"] {
        let result = solve_steps(SURFACE_S, &[&format!("*DSLOAD\nS,{label},1.")]);
        common::in_memory::assert_fails_with(
            result,
            &[
                &format!("unsupported *DSLOAD label {label}"),
                "line 26 of dsload.inp",
            ],
        );
    }
}

#[test]
fn dsload_needs_a_defined_surface() {
    for target in ["NOPE", "EALL", "1"] {
        let result = solve_steps(SURFACE_S, &[&format!("*DSLOAD\n{target},P,1.")]);
        common::in_memory::assert_fails_with(
            result,
            &[
                &format!("surface {target} is not defined"),
                "line 26 of dsload.inp",
            ],
        );
    }
}

#[test]
fn dsload_parameters_other_than_op_and_amplitude_are_unsupported() {
    for parameter in [
        "TIME DELAY=1.",
        "LOAD CASE=1",
        "SECTOR=1",
        "SUBMODEL",
        "STEP=1",
        "DATASET=1",
    ] {
        let name = parameter.split('=').next().unwrap().replace(' ', "");
        let result = solve_steps(SURFACE_S, &[&format!("*DSLOAD,{parameter}\nS,P,1.")]);
        common::in_memory::assert_fails_with(
            result,
            &[
                &format!("unsupported parameter {name} on *DSLOAD"),
                "line 25 of dsload.inp",
            ],
        );
    }
}

#[test]
fn dsload_with_an_undefined_amplitude_is_an_error() {
    let result = solve_steps(SURFACE_S, &["*DSLOAD,AMPLITUDE=NOPE\nS,P,1."]);
    common::in_memory::assert_fails_with(
        result,
        &["amplitude NOPE is not defined", "line 25 of dsload.inp"],
    );
}
