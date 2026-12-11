//! Error behaviour: bad or unsupported input must fail with a message naming the problem.
//! Run in process with in-memory decks; the binary is only used for the command line.

mod common;

use common::in_memory::{assert_fails_with, solve_text};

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
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
";

#[test]
fn missing_boundary_conditions_report_a_singular_system() {
    let deck =
        format!("{MESH}*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n");
    assert_fails_with(solve_text("free.inp", &deck), &["singular"]);
}

#[test]
fn partially_supported_model_reports_a_singular_system() {
    // Only z is held on the bottom face: x/y translation and z-rotation stay free.
    let deck = format!(
        "{MESH}*BOUNDARY\n1,3\n2,3\n3,3\n4,3\n*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n"
    );
    assert_fails_with(solve_text("partial.inp", &deck), &["singular"]);
}

#[test]
fn a_run_stopped_by_a_solver_error_keeps_the_output_written_before_it() {
    // ccx writes its .dat and .frd as it goes (the .frd header with the first output), so an
    // error leaves the earlier steps' output and no closing 9999.
    let first =
        "*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*NODE FILE\nU\n*END STEP\n";
    let singular = "*STEP\n*STATIC\n*BOUNDARY,OP=NEW\n1,1,1\n*END STEP\n";
    let run = common::run_deck("stopped", &format!("{MESH}{FIXED_BOTTOM}{first}{singular}"));
    assert_eq!(run.exit_code, Some(201), "{}", run.stderr);
    assert!(run.stderr.contains("singular"), "{}", run.stderr);
    // Step 2 has only the header ccx writes before solving a step with print requests.
    let printed: Vec<_> = run
        .dat()
        .increments
        .iter()
        .filter(|i| !i.blocks.is_empty())
        .map(|i| i.step)
        .collect();
    assert_eq!(printed, [1]);
    let frd = run.frd_text();
    assert!(frd.contains("DISP"), "{frd}");
    assert!(!frd.contains(" 9999"), "{frd}");

    let run = common::run_deck("stopped", &format!("{MESH}{FIXED_BOTTOM}{singular}"));
    assert_eq!(run.exit_code, Some(201), "{}", run.stderr);
    assert_eq!(run.frd_text(), "");
}

#[test]
fn unsupported_keyword_names_keyword_and_line() {
    let deck = format!("{MESH}*BOUNDARY\n1,1,3\n*FOOBAR,X=1\n1.,2.\n*STEP\n*STATIC\n*END STEP\n");
    assert_fails_with(solve_text("unknown.inp", &deck), &["*FOOBAR", "line 18"]);
}

#[test]
fn unsupported_element_type_names_type_and_line() {
    let deck = MESH.replace("TYPE=C3D8,", "TYPE=B21,");
    assert_fails_with(solve_text("elem.inp", &deck), &["B21", "line 10"]);
}

const FIXED_BOTTOM: &str = "*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n";

#[test]
fn undefined_amplitude_is_an_input_error() {
    let deck =
        format!("{MESH}{FIXED_BOTTOM}*STEP\n*STATIC\n*CLOAD,AMPLITUDE=NOPE\n7,3,1.\n*END STEP\n");
    assert_fails_with(solve_text("noamp.inp", &deck), &["NOPE", "line 23"]);
}

#[test]
fn repeated_load_with_another_amplitude_in_one_step_is_an_input_error() {
    let deck = format!(
        "{MESH}*AMPLITUDE,NAME=A\n0.,0.,1.,1.\n{FIXED_BOTTOM}*STEP\n*STATIC\n\
         *CLOAD,AMPLITUDE=A\n7,3,1.\n*CLOAD\n7,3,1.\n*END STEP\n"
    );
    assert_fails_with(solve_text("twoamp.inp", &deck), &["amplitude", "line 27"]);
}

const STEP: &str = "*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n";

#[test]
fn equation_referencing_a_missing_node_names_node_and_line() {
    let deck = format!("{MESH}*BOUNDARY\n1,1,3\n*EQUATION\n2\n7,3,1.,99,3,-1.\n{STEP}");
    assert_fails_with(
        solve_text("eqnode.inp", &deck),
        &["node 99", "line 20 of eqnode.inp"],
    );
}

#[test]
fn equation_with_too_few_terms_is_reported() {
    let deck = format!("{MESH}*BOUNDARY\n1,1,3\n*EQUATION\n3\n7,3,1.,6,3,-1.\n{STEP}");
    assert_fails_with(
        solve_text("eqshort.inp", &deck),
        &["incomplete", "line 19 of eqshort.inp"],
    );
}

#[test]
fn dependent_dof_used_by_two_equations_is_reported() {
    let deck =
        format!("{MESH}*BOUNDARY\n1,1,3\n*EQUATION\n2\n7,3,1.,6,3,-1.\n2\n7,3,1.,8,3,-1.\n{STEP}");
    assert_fails_with(
        solve_text("eqtwice.inp", &deck),
        &[
            "DOF 3 of node 7 is already the dependent DOF of an MPC",
            "line 21 of eqtwice.inp",
        ],
    );
}

#[test]
fn boundary_condition_on_a_dependent_dof_is_reported() {
    let deck = format!("{MESH}*BOUNDARY\n1,1,3\n7,3\n*EQUATION\n2\n7,3,1.,6,3,-1.\n{STEP}");
    assert_fails_with(
        solve_text("eqspc.inp", &deck),
        &["node 7 in direction 3", "boundary condition"],
    );
}

#[test]
fn degenerate_cyclic_equations_are_reported() {
    let deck =
        format!("{MESH}*BOUNDARY\n1,1,3\n*EQUATION\n2\n7,3,1.,6,3,-1.\n2\n6,3,1.,7,3,-1.\n{STEP}");
    assert_fails_with(
        solve_text("eqcycle.inp", &deck),
        &["coefficient of the dependent DOF", "node 6"],
    );
}

#[test]
fn zero_coefficient_on_the_dependent_dof_is_reported() {
    let deck = format!("{MESH}*BOUNDARY\n1,1,3\n*EQUATION\n2\n7,3,0.,6,3,-1.\n{STEP}");
    assert_fails_with(
        solve_text("eqzero.inp", &deck),
        &["coefficient of the dependent DOF", "node 7"],
    );
}

#[test]
fn equation_inside_a_step_is_reported() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n*STEP\n*STATIC\n*EQUATION\n2\n7,3,1.,6,3,-1.\n*END STEP\n"
    );
    assert_fails_with(
        solve_text("eqstep.inp", &deck),
        &["before the first *STEP", "line 20 of eqstep.inp"],
    );
}

#[test]
fn unsupported_el_print_output_names_label_and_line() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*EL PRINT,ELSET=EALL\nS,ELKE\n*END STEP\n"
    );
    assert_fails_with(solve_text("elke.inp", &deck), &["ELKE", "line 24"]);
}

#[test]
fn el_print_ener_with_a_material_that_is_not_linear_elastic_is_reported() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*EL PRINT,ELSET=EALL\nS,ENER\n*END STEP\n"
    )
    .replace("210000.,0.3\n", "210000.,0.3\n*PLASTIC\n200.,0.\n");
    assert_fails_with(
        solve_text("ener.inp", &deck),
        &[
            "*EL PRINT output ENER",
            "material STEEL",
            "*PLASTIC",
            "line 26 of ener.inp",
        ],
    );
}

#[test]
fn el_print_ener_with_a_material_without_a_law_is_reported() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*EL PRINT,ELSET=EALL\nS,ENER\n*END STEP\n"
    )
    .replace("*ELASTIC\n210000.,0.3\n", "");
    assert_fails_with(
        solve_text("ener.inp", &deck),
        &[
            "*EL PRINT output ENER",
            "material STEEL",
            "has no law",
            "line 22 of ener.inp",
        ],
    );
}

#[test]
fn el_print_ener_first_asked_for_in_a_later_step_that_iterates_is_reported() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*END STEP\n*STEP,NLGEOM\n*STATIC\n*EL PRINT,ELSET=EALL\nENER\n*END STEP\n"
    );
    assert_fails_with(
        solve_text("ener.inp", &deck),
        &[
            "energy output requests must be specified in the first step",
            "step 2 is the first with ENER on *EL PRINT",
        ],
    );
}

#[test]
fn unsupported_el_file_output_names_label_and_line() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*EL FILE\nS,ENER\n*END STEP\n"
    );
    assert_fails_with(solve_text("ener.inp", &deck), &["ENER", "line 24"]);
}

#[test]
fn node_file_restricted_to_a_node_set_is_not_supported_yet() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*NODE FILE,NSET=NALL\nU\n*END STEP\n"
    );
    assert_fails_with(solve_text("nset.inp", &deck), &["NSET", "line 23"]);
}

#[test]
fn el_print_of_undefined_element_set_fails() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n*EL PRINT,ELSET=NOPE\nS\n*END STEP\n"
    );
    assert_fails_with(solve_text("noset.inp", &deck), &["NOPE", "line 23"]);
}

#[test]
fn solid_section_with_undefined_orientation_fails() {
    let deck = MESH.replace(",MATERIAL=STEEL", ",MATERIAL=STEEL,ORIENTATION=OR9")
        + "*STEP\n*STATIC\n*END STEP\n";
    assert_fails_with(solve_text("noori.inp", &deck), &["OR9", "line 15"]);
}

/// A cylindrical orientation is for a `*COUPLING` (tests/kinematic_coupling.rs) and a
/// `*SHELL SECTION` only.
#[test]
fn cylindrical_orientation_of_a_material_is_rejected_as_unsupported() {
    let deck = MESH.replace(",MATERIAL=STEEL", ",MATERIAL=STEEL,ORIENTATION=CYL")
        + "*ORIENTATION,NAME=CYL,SYSTEM=C\n0,0,0,0,0,1\n*STEP\n*STATIC\n*END STEP\n";
    assert_fails_with(
        solve_text("cyl.inp", &deck),
        &["orientation CYL is cylindrical", "SYSTEM=C", "line 15"],
    );
}

#[test]
fn unknown_elastic_type_is_rejected() {
    let deck = MESH.replace("*ELASTIC\n", "*ELASTIC,TYPE=HYPER\n") + "*STEP\n*STATIC\n*END STEP\n";
    assert_fails_with(solve_text("hyper.inp", &deck), &["TYPE=HYPER", "line 13"]);
}

const ANISO_LINES: [&str; 3] = [
    "1.,2.,3.,4.,5.,6.,7.,8.",
    "9.,10.,11.,12.,13.,14.,15.,16.",
    "17.,18.,19.,20.,21.",
];

fn aniso_deck(lines: &[&str]) -> String {
    let elastic = format!("*ELASTIC,TYPE=ANISO\n{}\n", lines.join("\n"));
    MESH.replace("*ELASTIC\n210000.,0.3\n", &elastic) + "*STEP\n*STATIC\n*END STEP\n"
}

#[test]
fn incomplete_aniso_definition_is_reported() {
    assert_fails_with(
        solve_text("aniso.inp", &aniso_deck(&ANISO_LINES[..2])),
        &["*ELASTIC", "TYPE=ANISO", "three data lines", "line 13"],
    );
}

#[test]
fn aniso_line_with_too_few_constants_is_reported() {
    let short_first = ["1.,2.,3.,4.,5.,6.,7.", ANISO_LINES[1], ANISO_LINES[2]];
    assert_fails_with(
        solve_text("aniso.inp", &aniso_deck(&short_first)),
        &["constants", "line 14"],
    );
    let short_second = [ANISO_LINES[0], "9.", ANISO_LINES[2]];
    assert_fails_with(
        solve_text("aniso.inp", &aniso_deck(&short_second)),
        &["constants", "line 15"],
    );
    let short_last = [ANISO_LINES[0], ANISO_LINES[1], "17.,18.,19.,20."];
    assert_fails_with(
        solve_text("aniso.inp", &aniso_deck(&short_last)),
        &["constants", "line 16"],
    );
}

#[test]
fn aniso_temperature_table_is_unsupported() {
    let two_temperatures = [
        ANISO_LINES[0],
        ANISO_LINES[1],
        "17.,18.,19.,20.,21.,0.",
        ANISO_LINES[0],
        ANISO_LINES[1],
        "17.,18.,19.,20.,21.,100.",
    ];
    assert_fails_with(
        solve_text("aniso.inp", &aniso_deck(&two_temperatures)),
        &["temperature tables are unsupported", "line 13"],
    );
}

#[test]
fn parallel_orientation_points_fail() {
    let deck = format!("{MESH}*ORIENTATION,NAME=BAD\n1,0,0,2,0,0\n*STEP\n*STATIC\n*END STEP\n");
    assert_fails_with(solve_text("par.inp", &deck), &["parallel", "line 17"]);
}

#[test]
fn bad_command_line_prints_the_usage() {
    let dir = tempfile::tempdir().unwrap();
    for args in [&[][..], &["-i"][..], &["-i", "job", "--verbose"][..]] {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_ccx-rs"))
            .args(args)
            .current_dir(dir.path())
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(201), "{args:?}");
        assert_eq!(
            String::from_utf8_lossy(&out.stderr),
            "usage: ccx-rs [--check] -i <jobname> [--timing]\n",
            "{args:?}"
        );
    }
}

#[test]
fn missing_input_file_fails() {
    let dir = tempfile::tempdir().unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_ccx-rs"))
        .args(["-i", "nope"])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("nope.inp"));
}

#[test]
fn fixed_on_cload_and_dload_is_an_unsupported_parameter() {
    for (keyword, line) in [("*CLOAD,FIXED", "7,3,1."), ("*DLOAD,FIXED", "1,P2,1.")] {
        let deck = format!("{MESH}{FIXED_BOTTOM}*STEP\n*STATIC\n{keyword}\n{line}\n*END STEP\n");
        assert_fails_with(
            solve_text("fixedload.inp", &deck),
            &["unsupported parameter FIXED on", "line 23"],
        );
    }
}

#[test]
fn transform_after_the_first_step_is_reported() {
    let deck = format!("{MESH}*BOUNDARY\n1,1,3\n{STEP}*TRANSFORM,NSET=NALL\n1.,0.,0.,0.,1.,0.\n");
    assert_fails_with(
        solve_text("trstep.inp", &deck),
        &["*TRANSFORM must be placed before the first *STEP"],
    );
}

#[test]
fn transform_on_an_undefined_node_set_is_reported() {
    let deck = format!("{MESH}*TRANSFORM,NSET=NOPE\n1.,0.,0.,0.,1.,0.\n*BOUNDARY\n1,1,3\n{STEP}");
    assert_fails_with(
        solve_text("trset.inp", &deck),
        &["node set NOPE", "line 16 of trset.inp"],
    );
}

#[test]
fn degenerate_transforms_are_reported() {
    let parallel =
        format!("{MESH}*TRANSFORM,NSET=NALL\n1.,0.,0.,2.,0.,0.\n*BOUNDARY\n1,1,3\n{STEP}");
    assert_fails_with(solve_text("trpar.inp", &parallel), &["not parallel"]);
    let axis =
        format!("{MESH}*TRANSFORM,NSET=NALL,TYPE=C\n1.,1.,0.,1.,1.,0.\n*BOUNDARY\n1,1,3\n{STEP}");
    assert_fails_with(solve_text("traxis.inp", &axis), &["must differ"]);
}

const DEFAULT_LINE: &str = ",1.,0.,0.,0.,1.,0.\n";

#[test]
fn distribution_parameters_other_than_name_are_unsupported() {
    for parameter in ["TABLE=T1", "LOCATION=ELEMENT"] {
        let deck = format!("{MESH}*DISTRIBUTION,NAME=DI,{parameter}\n{DEFAULT_LINE}{STEP}");
        let name = parameter.split('=').next().unwrap();
        assert_fails_with(
            solve_text("distpar.inp", &deck),
            &[name, "*DISTRIBUTION", "line 16"],
        );
    }
}

#[test]
fn distribution_lines_naming_undefined_elements_or_sets_fail() {
    for (entry, message) in [("9", "element 9"), ("NOPE", "element set NOPE")] {
        let deck =
            format!("{MESH}*DISTRIBUTION,NAME=DI\n{DEFAULT_LINE}{entry},0.,1.,0.,1.,0.,0.\n{STEP}");
        assert_fails_with(solve_text("distel.inp", &deck), &[message, "line 18"]);
    }
}

#[test]
fn degenerate_distribution_axes_fail() {
    let deck = format!("{MESH}*DISTRIBUTION,NAME=DI\n,1.,0.,0.,2.,0.,0.\n{STEP}");
    assert_fails_with(
        solve_text("distpar.inp", &deck),
        &["not parallel", "line 17"],
    );
}

#[test]
fn orientation_naming_an_undefined_distribution_fails() {
    let deck = format!("{MESH}*ORIENTATION,NAME=OR\nDI\n{STEP}");
    assert_fails_with(
        solve_text("nodist.inp", &deck),
        &["distribution DI", "line 17"],
    );
}

#[test]
fn a_distribution_used_by_two_orientations_fails() {
    let deck = format!(
        "{MESH}*DISTRIBUTION,NAME=DI\n{DEFAULT_LINE}*ORIENTATION,NAME=OR1\nDI\n\
         *ORIENTATION,NAME=OR2\nDI\n{STEP}"
    );
    assert_fails_with(
        solve_text("twice.inp", &deck),
        &["distribution DI", "already used", "line 21"],
    );
}

#[test]
fn extra_rotation_of_a_distribution_orientation_is_unsupported() {
    let deck = format!(
        "{MESH}*DISTRIBUTION,NAME=DI\n{DEFAULT_LINE}*ORIENTATION,NAME=OR\nDI\n3,20.\n{STEP}"
    );
    assert_fails_with(
        solve_text("distrot.inp", &deck),
        &["extra rotation", "distribution", "line 20"],
    );
}

#[test]
fn cylindrical_orientation_of_a_distribution_is_unsupported() {
    let deck = format!(
        "{MESH}*DISTRIBUTION,NAME=DI\n{DEFAULT_LINE}*ORIENTATION,NAME=OR,SYSTEM=C\nDI\n{STEP}"
    );
    assert_fails_with(solve_text("distcyl.inp", &deck), &["SYSTEM=C", "line 18"]);
}

#[test]
fn frequency_that_is_not_an_integer_is_an_error() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n\
         *NODE FILE,FREQUENCY=2.5\nU\n*END STEP\n"
    );
    assert_fails_with(
        solve_text("frequency.inp", &deck),
        &["FREQUENCY=2.5 is not an integer", "line 23"],
    );
}

#[test]
fn el_print_time_points_are_unsupported() {
    let deck = format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n\
         *EL PRINT,ELSET=EALL,TIME POINTS=T1\nCENT\n*END STEP\n"
    );
    assert_fails_with(
        solve_text("elprint.inp", &deck),
        &["unsupported parameter TIMEPOINTS on *ELPRINT", "line 23"],
    );
}

/// `MESH` with the material `name` defined by `cards` in place of the steel `*ELASTIC`; the
/// first of `cards` is on line 13.
fn mesh_with_material(name: &str, cards: &str) -> String {
    MESH.replace("*ELASTIC\n210000.,0.3\n", cards)
        .replace("STEEL", name)
}

#[test]
fn a_user_material_whose_name_selects_no_built_in_law_names_the_material_and_its_line() {
    let mesh = mesh_with_material("MY_OWN_LAW", "*USER MATERIAL,CONSTANTS=2\n210000.,0.3\n");
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("umat.inp", &deck),
        &[
            "user material MY_OWN_LAW",
            "selects no built-in law",
            "line 13 of umat.inp",
        ],
    );
}

#[test]
fn a_user_material_selecting_a_built_in_law_ccx_rs_lacks_names_the_law() {
    let mesh = mesh_with_material(
        "COMPRESSION_ONLY_1",
        "*USER MATERIAL,CONSTANTS=2\n210000.,0.3\n",
    );
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("umat.inp", &deck),
        &[
            "user material COMPRESSION_ONLY_1",
            "built-in law COMPRESSION_ONLY is not supported",
            "line 13",
        ],
    );
}

#[test]
fn a_user_material_with_fewer_constants_than_its_law_needs_is_an_error() {
    let mesh = mesh_with_material("LIN_ISO_EL", "*USER MATERIAL,CONSTANTS=1\n210000.\n");
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("umat.inp", &deck),
        &["LIN_ISO_EL needs the two constants E, nu", "line 13"],
    );
}

#[test]
fn a_user_material_with_a_temperature_table_is_unsupported() {
    let mesh = mesh_with_material(
        "LIN_ISO_EL",
        "*USER MATERIAL,CONSTANTS=2\n210000.,0.3,0.\n200000.,0.3,100.\n",
    );
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("umat.inp", &deck),
        &["temperature tables are unsupported", "line 13"],
    );
}

#[test]
fn deformation_plasticity_with_a_temperature_table_is_unsupported() {
    let mesh = mesh_with_material(
        "HY",
        "*DEFORMATION PLASTICITY\n190000.,.34,900.,12.,0.45,0.\n180000.,.34,800.,12.,0.45,100.\n",
    );
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("defplas.inp", &deck),
        &["temperature tables are unsupported", "line 13"],
    );
}

#[test]
fn deformation_plasticity_constants_the_law_cannot_be_evaluated_with_are_an_error() {
    for line in ["190000.,.34,900.,12.,0.", "190000.,.34,0.,12.,0.45"] {
        let mesh = mesh_with_material("HY", &format!("*DEFORMATION PLASTICITY\n{line}\n"));
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(
            solve_text("defplas.inp", &deck),
            &["invalid Ramberg-Osgood constants", "line 14"],
        );
    }
}

#[test]
fn deformation_plasticity_switches_nlgeom_on_so_a_step_cannot_switch_it_off() {
    let mesh = mesh_with_material("HY", "*DEFORMATION PLASTICITY\n190000.,.34,900.,12.,0.45\n");
    let step = STEP.replace("*STEP\n", "*STEP,NLGEOM=NO\n");
    let deck = format!("{mesh}{FIXED_BOTTOM}{step}");
    assert_fails_with(
        solve_text("defplas.inp", &deck),
        &["unsupported NLGEOM=NO after a step with NLGEOM"],
    );
}

#[test]
fn a_material_with_neither_elastic_nor_another_law_is_an_error() {
    let mesh = mesh_with_material("STEEL", "*DENSITY\n7.8e-9\n");
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("nolaw.inp", &deck),
        &[
            "material STEEL has no law",
            "*DEFORMATION PLASTICITY, *ELASTIC, *HYPERELASTIC, *HYPERFOAM or *USER MATERIAL",
        ],
    );
}

#[test]
fn a_user_material_without_constants_and_without_elastic_has_no_law() {
    let mesh = mesh_with_material("LIN_ISO_EL", "*USER MATERIAL,CONSTANTS=2\n");
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("nolaw.inp", &deck),
        &["material LIN_ISO_EL has no law"],
    );
}

#[test]
fn a_hyperelastic_model_ccx_rs_does_not_solve_names_the_card_and_the_model() {
    for (card, model) in [
        (
            "*HYPERELASTIC,MOONEY-RIVLIN\n1.,0.5,0.01\n",
            "MOONEY-RIVLIN",
        ),
        ("*HYPERELASTIC,ARRUDA-BOYCE\n1.,7.,0.01\n", "ARRUDA-BOYCE"),
        (
            "*HYPERELASTIC,REDUCED POLYNOMIAL\n1.,0.01\n",
            "REDUCEDPOLYNOMIAL",
        ),
        ("*HYPERELASTIC,YEOH\n1.,0.,0.,0.01,0.01,0.01\n", "YEOH"),
        // hyperelastics.f: without a model the card is a polynomial of order 1.
        ("*HYPERELASTIC\n1.,0.5,0.01\n", "POLYNOMIAL"),
    ] {
        let deck = format!("{}{FIXED_BOTTOM}{STEP}", mesh_with_material("HY", card));
        assert_fails_with(
            solve_text("rubber.inp", &deck),
            &["unsupported *HYPERELASTIC model", model, "line 13"],
        );
    }
}

#[test]
fn a_hyperelastic_or_hyperfoam_order_ccx_rs_does_not_solve_names_the_card_and_the_order() {
    for (card, message) in [
        (
            "*HYPERELASTIC,OGDEN,N=2\n1.,2.,1.,-2.,0.01,0.01\n",
            "unsupported *HYPERELASTIC, OGDEN, N=2",
        ),
        (
            "*HYPERELASTIC,OGDEN,N=3\n1.,2.,1.,-2.,1.,3.,0.01,0.01\n0.01\n",
            "unsupported *HYPERELASTIC, OGDEN, N=3",
        ),
        (
            "*HYPERELASTIC,NEO HOOKE,N=2\n1.,0.01\n",
            "unsupported *HYPERELASTIC, NEOHOOKE, N=2",
        ),
        ("*HYPERFOAM,N=1\n1.,2.,0.1\n", "unsupported *HYPERFOAM, N=1"),
        // hyperfoams.f: N=1 is the default.
        ("*HYPERFOAM\n1.,2.,0.1\n", "unsupported *HYPERFOAM, N=1"),
        (
            "*HYPERFOAM,N=3\n1.,2.,1.,-2.,1.,3.,0.1,0.1\n0.1\n",
            "unsupported *HYPERFOAM, N=3",
        ),
    ] {
        let deck = format!("{}{FIXED_BOTTOM}{STEP}", mesh_with_material("HY", card));
        assert_fails_with(solve_text("rubber.inp", &deck), &[message, "line 13"]);
    }
}

#[test]
fn a_hyperelastic_or_hyperfoam_temperature_table_is_unsupported() {
    for card in [
        "*HYPERELASTIC,NEO HOOKE\n1.9,0.026,0.\n1.8,0.026,100.\n",
        "*HYPERELASTIC,OGDEN,N=1\n3.5,2.2,0.,0.\n3.4,2.2,0.,100.\n",
        "*HYPERFOAM,N=2\n0.16,8.9,2.3e-5,-4.8,0.,0.,0.\n0.15,8.9,2.3e-5,-4.8,0.,0.,100.\n",
    ] {
        let deck = format!("{}{FIXED_BOTTOM}{STEP}", mesh_with_material("HY", card));
        assert_fails_with(
            solve_text("rubber.inp", &deck),
            &["temperature tables are unsupported", "line 13"],
        );
    }
}

#[test]
fn more_constants_than_a_hyperelastic_or_hyperfoam_model_has_are_an_error() {
    for (card, message) in [
        (
            "*HYPERELASTIC,NEO HOOKE\n1.9,0.026,0.,5.\n",
            "expected the 2 constants of *HYPERELASTIC, NEOHOOKE",
        ),
        (
            "*HYPERFOAM,N=2\n0.16,8.9,2.3e-5,-4.8,0.,0.,0.,5.\n",
            "expected the 6 constants of *HYPERFOAM, N=2",
        ),
    ] {
        let deck = format!("{}{FIXED_BOTTOM}{STEP}", mesh_with_material("HY", card));
        assert_fails_with(solve_text("rubber.inp", &deck), &[message, "line 14"]);
    }
}

#[test]
fn mohr_coulomb_needs_isotropic_elastic_before_it_and_a_hardening_card_after_it() {
    for (cards, message) in [
        (
            "*MOHR COULOMB\n20.,0.\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "*MOHR COULOMB must follow the isotropic *ELASTIC of its material",
        ),
        (
            "*ELASTIC,TYPE=ORTHO\n500.,157.2,400.,157.2,157.2,300.,126.2,126.2\n126.2\n\
             *MOHR COULOMB\n20.,0.\n",
            "*MOHR COULOMB must follow the isotropic *ELASTIC of its material",
        ),
        (
            "*ELASTIC\n210000.,0.3\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "*MOHR COULOMB HARDENING must follow the *MOHR COULOMB of its material",
        ),
        (
            "*ELASTIC\n210000.,0.3\n*MOHR COULOMB\n20.,0.\n",
            "material SOIL has a *MOHR COULOMB without *MOHR COULOMB HARDENING",
        ),
    ] {
        let mesh = mesh_with_material("SOIL", cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("soil.inp", &deck), &[message]);
    }
}

#[test]
fn mohr_coulomb_data_ccx_rs_cannot_use_is_an_error() {
    for (cards, message) in [
        (
            "*MOHR COULOMB\n20.,0.,20.\n25.,0.,100.\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "*MOHR COULOMB needs exactly one data line (temperature tables are unsupported)",
        ),
        (
            "*MOHR COULOMB\n0.,0.\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "the friction angle of *MOHR COULOMB must lie between 0 and 90 degrees",
        ),
        (
            "*MOHR COULOMB\n20.,90.\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "the dilation angle of *MOHR COULOMB must lie between -90 and 90 degrees",
        ),
        (
            "*MOHR COULOMB\n20.,0.\n*MOHR COULOMB HARDENING\n10.,0.,20.\n20.,1.,100.\n",
            "temperature tables are unsupported",
        ),
        (
            "*MOHR COULOMB\n20.,0.\n*MOHR COULOMB HARDENING\n10.,0.1\n20.,0.1\n",
            "the plastic strains of *MOHR COULOMB HARDENING must increase",
        ),
        (
            "*MOHR COULOMB,DEPENDENCIES=1\n20.,0.\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "DEPENDENCIES",
        ),
    ] {
        let mesh = mesh_with_material("SOIL", &format!("*ELASTIC\n210000.,0.3\n{cards}"));
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("soil.inp", &deck), &[message]);
    }
}

#[test]
fn plastic_hardening_ccx_rs_cannot_use_names_the_card_and_the_value() {
    for (parameter, value) in [
        ("HARDENING=USER", "USER"),
        ("HARDENING=JOHNSON COOK", "JOHNSONCOOK"),
    ] {
        let cards = format!("*ELASTIC\n210000.,0.3\n*PLASTIC,{parameter}\n800.,0.\n");
        let mesh = mesh_with_material("STEEL", &cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(
            solve_text("plastic.inp", &deck),
            &[
                &format!("unsupported *PLASTIC HARDENING={value}"),
                "line 15 of plastic.inp",
            ],
        );
    }
}

/// As in ccx 2.24 (cyclichardenings.f): the card is an error unless the `*PLASTIC` of its
/// material gave a kinematic curve and no isotropic curve is there yet.
#[test]
fn cyclic_hardening_needs_a_plastic_card_without_an_isotropic_curve_before_it() {
    for cards in [
        "*ELASTIC\n210000.,0.3\n*CYCLIC HARDENING\n800.,0.\n",
        "*ELASTIC\n210000.,0.3\n*PLASTIC\n800.,0.\n*CYCLIC HARDENING\n800.,0.\n",
        "*ELASTIC\n210000.,0.3\n*PLASTIC,HARDENING=ISOTROPIC\n800.,0.\n\
         *CYCLIC HARDENING\n800.,0.\n",
        "*ELASTIC\n210000.,0.3\n*PLASTIC,HARDENING=COMBINED\n800.,0.\n\
         *CYCLIC HARDENING\n800.,0.\n*CYCLIC HARDENING\n800.,0.\n",
        "*ELASTIC,TYPE=ORTHO\n500.,157.2,400.,157.2,157.2,300.,126.2,126.2\n126.2\n\
         *PLASTIC\n800.,0.\n*CYCLIC HARDENING\n800.,0.\n",
        "*ELASTIC,TYPE=ORTHO\n500.,157.2,400.,157.2,157.2,300.,126.2,126.2\n126.2\n\
         *CREEP\n1.e-10,5.,0.\n*CYCLIC HARDENING\n800.,0.\n",
    ] {
        let mesh = mesh_with_material("STEEL", cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(
            solve_text("plastic.inp", &deck),
            &["*CYCLIC HARDENING must follow the *PLASTIC, HARDENING=COMBINED of its material"],
        );
    }
}

#[test]
fn a_cyclic_hardening_curve_ccx_rs_cannot_use_is_an_error() {
    for (lines, message) in [
        ("", "*CYCLIC HARDENING needs at least one data line"),
        (
            "800.,0.,20.\n700.,0.,100.\n",
            "temperature tables are unsupported",
        ),
    ] {
        let cards = format!(
            "*ELASTIC\n210000.,0.3\n*PLASTIC,HARDENING=KINEMATIC\n800.,0.\n\
             *CYCLIC HARDENING\n{lines}"
        );
        let mesh = mesh_with_material("STEEL", &cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("plastic.inp", &deck), &[message]);
    }
}

#[test]
fn plastic_needs_isotropic_or_orthotropic_elastic_before_it_in_its_material() {
    for (cards, message) in [
        ("*PLASTIC\n800.,0.\n", "*PLASTIC must follow the *ELASTIC"),
        (
            "*ELASTIC,TYPE=ANISO\n500.,157.2,400.,157.2,157.2,300.,0.,0.\n\
             0.,126.2,0.,0.,0.,0.,126.2,0.\n0.,0.,0.,0.,126.2\n\
             *PLASTIC\n800.,0.\n",
            "*PLASTIC on *ELASTIC, TYPE=ANISO is not supported",
        ),
    ] {
        let mesh = mesh_with_material("STEEL", cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("plastic.inp", &deck), &[message]);
    }
}

#[test]
fn a_plastic_hardening_curve_ccx_rs_cannot_use_is_an_error() {
    for (lines, message) in [
        ("", "*PLASTIC needs at least one data line"),
        (
            "800.,0.,20.\n700.,0.,100.\n",
            "temperature tables are unsupported",
        ),
        (
            "800.,0.\n900.,0.1\n950.,0.1\n",
            "the plastic strains of *PLASTIC must increase",
        ),
    ] {
        let cards = format!("*ELASTIC\n210000.,0.3\n*PLASTIC\n{lines}");
        let mesh = mesh_with_material("STEEL", &cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("plastic.inp", &deck), &[message]);
    }
}

#[test]
fn a_creep_law_other_than_norton_names_the_card_and_the_value() {
    let cards = "*ELASTIC\n210000.,0.3\n*CREEP,LAW=USER\n";
    let mesh = mesh_with_material("STEEL", cards);
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("creep.inp", &deck),
        &["unsupported *CREEP LAW=USER", "line 15 of creep.inp"],
    );
}

#[test]
fn creep_needs_isotropic_or_orthotropic_elastic_before_it_in_its_material() {
    for (cards, message) in [
        ("*CREEP\n1.e-10,5.,0.\n", "*CREEP must follow the *ELASTIC"),
        (
            "*ELASTIC,TYPE=ANISO\n500.,157.2,400.,157.2,157.2,300.,0.,0.\n\
             0.,126.2,0.,0.,0.,0.,126.2,0.\n0.,0.,0.,0.,126.2\n\
             *CREEP\n1.e-10,5.,0.\n",
            "*CREEP on *ELASTIC, TYPE=ANISO is not supported",
        ),
    ] {
        let mesh = mesh_with_material("STEEL", cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("creep.inp", &deck), &[message]);
    }
}

#[test]
fn creep_constants_ccx_rs_cannot_use_are_an_error() {
    for (lines, message) in [
        ("", "*CREEP needs one data line A, n, m"),
        (
            "1.e-10,5.,0.,20.\n2.e-10,5.,0.,100.\n",
            "temperature tables are unsupported",
        ),
        ("0.,5.,0.\n", "*CREEP: A of the Norton law must be positive"),
        (
            "1.e-10,0.,0.\n",
            "*CREEP: n of the Norton law must be positive",
        ),
    ] {
        let cards = format!("*ELASTIC\n210000.,0.3\n*CREEP\n{lines}");
        let mesh = mesh_with_material("STEEL", &cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("creep.inp", &deck), &[message]);
    }
}

const CREEPING_STEEL: &str = "*ELASTIC\n210000.,0.3\n*CREEP\n1.e-10,5.,0.\n";

#[test]
fn visco_needs_a_positive_cetol() {
    let mesh = mesh_with_material("STEEL", CREEPING_STEEL);
    for (card, message) in [
        ("*VISCO", "*VISCO needs CETOL= with a positive value"),
        (
            "*VISCO,CETOL=0.",
            "*VISCO needs CETOL= with a positive value",
        ),
        ("*VISCO,CETOL=x", "CETOL=X is not a number"),
        ("*VISCO,CETOL=1.e-4,FOO", "unsupported parameter FOO"),
    ] {
        let step = STEP.replace("*STATIC", card);
        let deck = format!("{mesh}{FIXED_BOTTOM}{step}");
        assert_fails_with(solve_text("visco.inp", &deck), &[message, "visco.inp"]);
    }
}

/// ccx applies the loads of a `*VISCO` step in full at its start; only the ramp amplitude of
/// `*STEP, AMPLITUDE=RAMP` would ramp them.
#[test]
fn a_visco_step_with_the_ramp_amplitude_is_unsupported() {
    let mesh = mesh_with_material("STEEL", CREEPING_STEEL);
    let step = STEP
        .replace("*STEP", "*STEP,AMPLITUDE=RAMP")
        .replace("*STATIC", "*VISCO,CETOL=1.e-4");
    let deck = format!("{mesh}{FIXED_BOTTOM}{step}");
    assert_fails_with(
        solve_text("visco.inp", &deck),
        &["unsupported *STEP, AMPLITUDE=RAMP with *VISCO"],
    );
}

#[test]
fn a_visco_time_period_ccx_only_complains_about_is_an_error() {
    let mesh = mesh_with_material("STEEL", CREEPING_STEEL);
    for (line, message) in [
        ("0.,1.", "*VISCO: initial increment size must be positive"),
        ("0.1,0.", "*VISCO: step size must be positive"),
        ("2.,1.", "*VISCO: initial increment size exceeds step size"),
    ] {
        let step = STEP.replace("*STATIC", &format!("*VISCO,CETOL=1.e-4\n{line}"));
        let deck = format!("{mesh}{FIXED_BOTTOM}{step}");
        assert_fails_with(solve_text("visco.inp", &deck), &[message]);
    }
}

const SINGLE_CRYSTAL_CREEP: &str =
    "*USER MATERIAL,CONSTANTS=7\n135468.,68655.,201207.,1550.,3.89,980.,3.89\n";

#[test]
fn a_depvar_smaller_than_the_state_of_its_user_material_names_the_card_and_the_value() {
    // ccx does not check the value and writes past the end of its state array.
    for cards in [
        format!("{SINGLE_CRYSTAL_CREEP}*DEPVAR\n23\n"),
        format!("*DEPVAR\n23\n{SINGLE_CRYSTAL_CREEP}"),
    ] {
        let mesh = mesh_with_material("SINGLE_CRYSTAL_CREEP", &cards);
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(
            solve_text("depvar.inp", &deck),
            &[
                "*DEPVAR 23",
                "user material SINGLE_CRYSTAL_CREEP keeps 24 state variables",
                "of depvar.inp",
            ],
        );
    }
}

#[test]
fn a_user_material_that_keeps_state_needs_a_depvar() {
    let mesh = mesh_with_material("SINGLE_CRYSTAL_CREEP", SINGLE_CRYSTAL_CREEP);
    let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
    assert_fails_with(
        solve_text("depvar.inp", &deck),
        &[
            "user material SINGLE_CRYSTAL_CREEP keeps 24 state variables",
            "has no *DEPVAR",
        ],
    );
}

#[test]
fn a_depvar_ccx_rs_cannot_read_names_the_card_and_its_line() {
    for (cards, message) in [
        ("*DEPVAR\n", "needs one data line"),
        ("*DEPVAR\n24\n30\n", "needs one data line"),
        ("*DEPVAR\n-1\n", "not a nonnegative integer"),
        ("*DEPVAR\n2.5\n", "not a nonnegative integer"),
        ("*DEPVAR,DELETE\n24\n", "unsupported parameter DELETE"),
    ] {
        let mesh = mesh_with_material("STEEL", &format!("*ELASTIC\n210000.,0.3\n{cards}"));
        let deck = format!("{mesh}{FIXED_BOTTOM}{STEP}");
        assert_fails_with(solve_text("depvar.inp", &deck), &[message, "*DEPVAR"]);
    }
}
