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
fn a_surface_of_nodes_carries_no_pressure() {
    // ccx keeps the surfaces of nodes apart from the surfaces of element faces.
    let run = run_with("*SURFACE,NAME=S,TYPE=NODE\n5\n", "S,P,1.");
    assert_fails_with(
        &run,
        &[
            "element set or surface S is not defined",
            "line 26 of dload.inp",
        ],
    );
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

const DENSITY: &str = "*DENSITY\n7.85E-3\n";

#[test]
fn centrifugal_load_without_density_is_an_error() {
    let run = run_with("", "EALL,CENTRIF,1.E4,0.,0.,0.,0.,0.,1.");
    assert_fails_with(&run, &["CENTRIF", "STEEL", "*DENSITY"]);
}

#[test]
fn centrifugal_load_with_a_zero_axis_is_an_error() {
    let run = run_with(DENSITY, "EALL,CENTRIF,1.E4,0.,0.,0.,0.,0.,0.");
    assert_fails_with(
        &run,
        &["CENTRIF needs a non-zero axis", "line 26 of dload.inp"],
    );
}

#[test]
fn centrifugal_load_with_missing_axis_fields_is_an_error() {
    let run = run_with(DENSITY, "EALL,CENTRIF,1.E4,0.,0.,0.");
    assert_fails_with(&run, &["line 26 of dload.inp"]);
}

/// ccx applies one CENTRIF load per element, picked by set name order; ccx-rs does not
/// guess. Same set with another axis: a second load on the same elements.
#[test]
fn element_in_two_centrifugal_loads_is_an_error() {
    let run = run_with(
        DENSITY,
        "EALL,CENTRIF,1.E4,0.,0.,0.,0.,0.,1.\nEALL,CENTRIF,1.E4,0.,0.,0.,1.,0.,0.",
    );
    assert_fails_with(&run, &["element 1", "more than one CENTRIF"]);
}

/// ccx bodyadd.f: a repeat is the same load only if the old point lies on the new axis line
/// in the +axis direction from the new point.
#[test]
fn centrifugal_repeat_with_its_point_beyond_the_old_one_is_a_second_load() {
    let same = run_with(
        DENSITY,
        "EALL,CENTRIF,1.E4,0.,0.,0.,0.,0.,1.\nEALL,CENTRIF,1.E4,0.,0.,-3.,0.,0.,1.",
    );
    assert!(same.succeeded(), "{}", same.stderr);
    let other = run_with(
        DENSITY,
        "EALL,CENTRIF,1.E4,0.,0.,0.,0.,0.,1.\nEALL,CENTRIF,1.E4,0.,0.,3.,0.,0.,1.",
    );
    assert_fails_with(&other, &["more than one CENTRIF"]);
}

#[test]
fn volume_forces_need_no_density() {
    let run = run_with("", "EALL,BX,1.\n1,BY,2.\nEALL,BZ,-1.");
    assert!(run.succeeded(), "{}", run.stderr);
}

#[test]
fn volume_forces_on_a_surface_are_an_error() {
    let run = run_with("*SURFACE,NAME=S\n1,S2\n", "S,BX,1.");
    assert_fails_with(
        &run,
        &["element set S is not defined", "line 26 of dload.inp"],
    );
}

#[test]
fn unsupported_body_load_labels_are_errors() {
    for label in ["BXNU", "CENTRIFP", "NEWTON", "CORIO"] {
        let run = run_with(DENSITY, &format!("EALL,{label},1.,0.,0.,0.,0.,0.,1."));
        assert_fails_with(
            &run,
            &[
                &format!("unsupported *DLOAD label {label}"),
                "line 26 of dload.inp",
            ],
        );
    }
}

const CENT_BLOCK: &str = "centrifugal force(element,omega square)";

fn cent_rows(loads: &str) -> Vec<(Vec<i64>, Vec<f64>)> {
    let deck =
        format!("{MESH}{DENSITY}*STEP\n*STATIC\n{loads}*EL PRINT,ELSET=EALL\nS,CENT\n*END STEP\n");
    let run = common::run_deck("cent", &deck);
    assert!(run.succeeded(), "cent failed:\n{}", run.stderr);
    run.dat()
        .block(0, CENT_BLOCK, "EALL")
        .rows
        .iter()
        .map(|row| (row.ids.clone(), row.values.clone()))
        .collect()
}

#[test]
fn el_print_cent_prints_the_centrifugal_speed_squared() {
    let rows = cent_rows("*DLOAD\nEALL,CENTRIF,2.5E3,0.,0.,0.,0.,0.,1.\n");
    assert_eq!(rows, vec![(vec![1], vec![2.5e3])]);
}

#[test]
fn el_print_cent_prints_zero_without_a_centrifugal_load() {
    let rows = cent_rows("*CLOAD\n7,3,1.\n");
    assert_eq!(rows, vec![(vec![1], vec![0.0])]);
}
