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
