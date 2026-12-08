//! `ccx-rs --check -i job`: decide whether a deck is within the supported feature set
//! without solving it (used to classify the CalculiX test suite).

mod common;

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

fn files_written(run: &common::JobRun) -> Vec<String> {
    let mut files: Vec<String> = std::fs::read_dir(run.dir.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| !name.ends_with(".inp"))
        .collect();
    files.sort();
    files
}

#[test]
fn supported_deck_passes_the_check_without_solving_or_writing_results() {
    // No boundary conditions: a full run would fail as singular, the check must not solve.
    let deck =
        format!("{MESH}*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n");
    let run = common::run_deck_with_args("ok", &deck, &["--check"]);
    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
    assert!(files_written(&run).is_empty(), "{:?}", files_written(&run));
}

#[test]
fn unsupported_keyword_fails_the_check_with_the_reader_message() {
    let deck = format!("{MESH}*STEP\n*FREQUENCY\n10\n*END STEP\n");
    let run = common::run_deck_with_args("freq", &deck, &["--check"]);
    assert_eq!(run.exit_code, Some(201));
    assert!(
        run.stderr.contains("unsupported keyword *FREQUENCY") && run.stderr.contains("line 17"),
        "stderr:\n{}",
        run.stderr
    );
    assert!(files_written(&run).is_empty(), "{:?}", files_written(&run));
}

fn static_step(parameters: &str) -> String {
    format!(
        "{MESH}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC{parameters}\n*CLOAD\n7,3,1.\n*END STEP\n"
    )
}

#[test]
fn direct_solver_choices_are_in_scope() {
    for parameters in ["", ",SOLVER=SPOOLES", ",SOLVER=PARDISO", ",SOLVER=PASTIX"] {
        let run = common::run_deck_with_args("direct", &static_step(parameters), &["--check"]);
        assert!(run.succeeded(), "{parameters}: {}", run.stderr);
        assert!(!run.stderr.contains("*WARNING"), "stderr:\n{}", run.stderr);
    }
}

#[test]
fn iterative_solvers_are_in_scope_with_a_warning() {
    for parameters in [",SOLVER=ITERATIVE SCALING", ",SOLVER=ITERATIVE CHOLESKY"] {
        let run = common::run_deck_with_args("iterative", &static_step(parameters), &["--check"]);
        assert!(run.succeeded(), "{parameters}: {}", run.stderr);
        assert!(
            run.stderr
                .contains("*WARNING reading input, line 22 of iterative.inp"),
            "stderr:\n{}",
            run.stderr
        );
    }
}

#[test]
fn unknown_solvers_are_out_of_scope() {
    let run = common::run_deck_with_args("unknown", &static_step(",SOLVER=FOO"), &["--check"]);
    assert_eq!(run.exit_code, Some(201));
    assert!(
        run.stderr.contains("unsupported *STATIC SOLVER=FOO") && run.stderr.contains("line 22"),
        "stderr:\n{}",
        run.stderr
    );
}

fn deck_with_material(cards: &str, steps: &str) -> String {
    let mesh = MESH.replace("*ELASTIC\n210000.,0.3\n", cards);
    format!("{mesh}*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n{steps}")
}

fn assert_out_of_scope(job: &str, deck: &str, needles: &[&str]) {
    let run = common::run_deck_with_args(job, deck, &["--check"]);
    assert_eq!(run.exit_code, Some(201), "stderr:\n{}", run.stderr);
    for needle in needles {
        assert!(run.stderr.contains(needle), "{needle}:\n{}", run.stderr);
    }
}

const PLASTIC: &str = "*ELASTIC\n210000.,0.3\n*PLASTIC\n200.,0.\n";
const VISCO_AFTER_STATIC: &str = "*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*END STEP\n\
     *STEP\n*VISCO,CETOL=1.e-4\n1.,1.\n*END STEP\n";

/// ccx incplas_lin.f measures the creep strain error of a `*PLASTIC` material without
/// `*CREEP` from values it never set, so its increments cannot be followed.
#[test]
fn plastic_without_creep_in_a_visco_step_without_nlgeom_is_out_of_scope() {
    assert_out_of_scope(
        "plastic",
        &deck_with_material(PLASTIC, VISCO_AFTER_STATIC),
        &[
            "material STEEL",
            "*PLASTIC without *CREEP",
            "*VISCO",
            "step 2",
            "NLGEOM",
        ],
    );
}

const ORTHO: &str = "*ELASTIC,TYPE=ORTHO\n500.,157.2,400.,157.2,157.2,300.,126.2,126.2\n126.2\n";
const ORIENTED_SECTION: &str = "*ORIENTATION,NAME=OR1\n1.,1.,0.,-1.,1.,0.\n\
     *SOLID SECTION,ELSET=EALL,MATERIAL=STEEL,ORIENTATION=OR1\n";
const STATIC_STEPS: &str = "*STEP\n*STATIC\n*CLOAD\n7,3,1.\n*END STEP\n\
     *STEP\n*STATIC\n*CLOAD\n7,3,2.\n*END STEP\n";

fn oriented(deck: &str) -> String {
    deck.replace(
        "*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL\n",
        ORIENTED_SECTION,
    )
}

/// ccx applies the orientation twice there (umat_abaqusnl_total.f and ortho_plas.f), which
/// ccx-rs does not do: the deck is out of scope from its input, not at the first evaluation.
#[test]
fn orthotropic_plasticity_or_creep_with_an_orientation_under_nlgeom_is_out_of_scope() {
    for (law, cards) in [
        ("*PLASTIC", "*PLASTIC\n200.,0.\n"),
        ("*CREEP", "*CREEP\n1.e-10,5.,0.\n"),
    ] {
        let steps = STATIC_STEPS.replacen(
            "*STEP\n*STATIC\n*CLOAD\n7,3,2.",
            "*STEP,NLGEOM\n*STATIC\n*CLOAD\n7,3,2.",
            1,
        );
        let deck = oriented(&deck_with_material(&format!("{ORTHO}{cards}"), &steps));
        assert_out_of_scope(
            "ortho",
            &deck,
            &[
                "material STEEL",
                &format!("{law} on orthotropic *ELASTIC"),
                "*ORIENTATION",
                "NLGEOM",
                "step 2",
            ],
        );
    }
}

#[test]
fn orthotropic_plasticity_with_an_orientation_is_in_scope_without_nlgeom() {
    let deck = oriented(&deck_with_material(
        &format!("{ORTHO}*PLASTIC\n200.,0.\n"),
        STATIC_STEPS,
    ));
    let run = common::run_deck_with_args("ortho", &deck, &["--check"]);
    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
}

/// No deck compares these laws in a `*VISCO` step with ccx, so they are not accepted there.
#[test]
fn a_law_no_deck_checks_in_a_visco_step_is_out_of_scope() {
    for (cards, law) in [
        (
            "*DEFORMATION PLASTICITY\n210000.,0.3,800.,12.,0.4\n",
            "*DEFORMATION PLASTICITY",
        ),
        ("*HYPERELASTIC,NEO HOOKE\n80.,0.002\n", "*HYPERELASTIC"),
        ("*HYPERFOAM,N=2\n0.16,2.,0.012,-2.,0.,0.\n", "*HYPERFOAM"),
        (
            "*ELASTIC\n21000.,0.26\n*MOHR COULOMB\n25.,5.\n*MOHR COULOMB HARDENING\n10.,0.\n",
            "*MOHR COULOMB",
        ),
        (
            "*USER MATERIAL,CONSTANTS=2\n210000.,0.3\n",
            "*USER MATERIAL",
        ),
        (
            &format!("{ORTHO}*PLASTIC\n200.,0.\n"),
            "*PLASTIC on orthotropic *ELASTIC",
        ),
    ] {
        let deck = deck_with_material(cards, VISCO_AFTER_STATIC).replace("STEEL", "LIN_ISO_EL_1");
        assert_out_of_scope(
            "visco",
            &deck,
            &["material LIN_ISO_EL_1", law, "in a *VISCO step", "step 2"],
        );
    }
}

#[test]
fn creep_and_linear_elasticity_are_in_scope_in_a_visco_step() {
    for cards in [
        "*ELASTIC\n210000.,0.3\n",
        "*ELASTIC\n210000.,0.3\n*CREEP\n1.e-10,5.,0.\n",
        "*ELASTIC\n210000.,0.3\n*PLASTIC,HARDENING=KINEMATIC\n200.,0.\n*CREEP\n1.e-10,5.,0.\n",
        &format!("{ORTHO}*CREEP\n1.e-10,5.,0.\n"),
        &format!("{ORTHO}*PLASTIC\n200.,0.\n*CREEP\n1.e-10,5.,0.\n"),
    ] {
        let deck = deck_with_material(cards, VISCO_AFTER_STATIC);
        let run = common::run_deck_with_args("visco", &deck, &["--check"]);
        assert!(run.succeeded(), "{cards}: {}", run.stderr);
    }
}

#[test]
fn plastic_without_creep_in_a_visco_step_under_nlgeom_is_in_scope() {
    let steps = VISCO_AFTER_STATIC.replace("*STEP\n", "*STEP,NLGEOM\n");
    let deck = deck_with_material(PLASTIC, &steps);
    let run = common::run_deck_with_args("plastic", &deck, &["--check"]);
    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
}

#[test]
fn mpcs_that_leave_a_dependent_dof_without_coefficient_fail_the_check() {
    // The second equation is the first one with the other DOF as the dependent one.
    let deck = format!(
        "{MESH}*EQUATION\n2\n5,1,1.,6,1,-1.\n2\n6,1,1.,5,1,-1.\n*STEP\n*STATIC\n*END STEP\n"
    );
    let run = common::run_deck_with_args("cycle", &deck, &["--check"]);
    assert_eq!(run.exit_code, Some(201));
    assert!(
        run.stderr
            .contains("the coefficient of the dependent DOF (node 6 in direction 1)"),
        "stderr:\n{}",
        run.stderr
    );
}
