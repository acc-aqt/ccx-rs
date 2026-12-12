//! In-scope decks of the CalculiX test suite (tests/suite/decks, chosen by
//! scripts/classify_test_suite.py via `ccx-rs --check`) compared against stored ccx 2.24 output.
//!
//! Decks in tests/suite/expected_failures.txt may fail; any other failure, and any listed deck
//! that now passes (remove it from the list), fails the test. Decks in
//! tests/suite/tolerances.txt are compared with the relative gate tolerance given there (each a
//! `[[tolerance_decisions]]` entry of docs/ccx-notes.toml). Excluded decks
//! (tests/suite/excluded.txt, job dirs in tests/suite/excluded) are run but not compared.
//! Not-stored decks (tests/suite/not_stored.txt) are not in the repo and not run. Run
//! with `-- --nocapture` for the per-deck listing and the coverage summary.

mod common;

use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

fn suite_decks() -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(common::repo_path("tests/suite/decks"))
        .map(|dir| {
            dir.map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    names
}

/// `name  reason` lines; blank lines and `#` comments are ignored.
fn read_list(relative: &str) -> BTreeMap<String, String> {
    let text = std::fs::read_to_string(common::repo_path(relative))
        .unwrap_or_else(|e| panic!("cannot read {relative}: {e}"));
    text.lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(|line| {
            let (name, reason) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
            (name.to_string(), reason.trim().to_string())
        })
        .collect()
}

/// Relative gate tolerance per deck from tests/suite/tolerances.txt (`name  relative  reason`).
fn gate_tolerances() -> BTreeMap<String, f64> {
    read_list("tests/suite/tolerances.txt")
        .into_iter()
        .map(|(name, rest)| {
            let relative = rest.split_whitespace().next().and_then(|v| v.parse().ok());
            let relative =
                relative.unwrap_or_else(|| panic!("tolerances.txt: {name}: no relative tolerance"));
            (name, relative)
        })
        .collect()
}

/// Runs every deck on all cores; returns the comparison result per deck.
fn run_all(names: &[String]) -> BTreeMap<String, Result<(), String>> {
    let tolerances = gate_tolerances();
    let next = AtomicUsize::new(0);
    let results = Mutex::new(BTreeMap::new());
    let reference_dir = common::repo_path("tests/suite/reference");
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| {
                while let Some(name) = names.get(next.fetch_add(1, Ordering::Relaxed)) {
                    let run = common::run_suite_deck(name);
                    let relative = tolerances
                        .get(name)
                        .copied()
                        .unwrap_or(common::GATE_RELATIVE);
                    let result = common::compare_with_reference_at(&run, &reference_dir, relative);
                    results.lock().unwrap().insert(name.clone(), result);
                }
            });
        }
    });
    results.into_inner().unwrap()
}

fn classification_summary() -> String {
    let text = std::fs::read_to_string(common::repo_path("tests/suite/classification.txt"))
        .expect("read tests/suite/classification.txt (run scripts/classify_test_suite.py)");
    text.lines()
        .skip(1)
        .take_while(|line| line.starts_with('#'))
        .map(|line| line.trim_start_matches('#'))
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn in_scope_test_suite_decks_match_ccx() {
    let names = suite_decks();
    let expected_failures = read_list("tests/suite/expected_failures.txt");
    let stale: Vec<&String> = expected_failures
        .keys()
        .filter(|name| !names.contains(name))
        .collect();
    assert!(
        stale.is_empty(),
        "expected_failures.txt names decks that are not in tests/suite/decks: {stale:?}"
    );

    let results = run_all(&names);
    let mut unexpected = Vec::new();
    let mut passing = 0;
    for (name, result) in &results {
        let expected = expected_failures.contains_key(name);
        let status = match (result, expected) {
            (Ok(()), false) => {
                passing += 1;
                "pass".to_string()
            }
            (Ok(()), true) => {
                unexpected.push(format!(
                    "{name}: passes now, remove it from expected_failures.txt"
                ));
                "UNEXPECTED PASS".to_string()
            }
            (Err(e), true) => format!("expected failure: {e}"),
            (Err(e), false) => {
                unexpected.push(format!("{name}: {e}"));
                format!("FAIL: {e}")
            }
        };
        println!("  {name:<32} {status}");
    }
    println!(
        "CalculiX test suite coverage:{}\n ran {} in-scope decks: {passing} passing, {} expected failures",
        classification_summary(),
        results.len(),
        expected_failures.len()
    );
    assert!(
        unexpected.is_empty(),
        "test-suite regressions:\n{}",
        unexpected.join("\n")
    );
}

#[test]
fn tolerance_decisions_name_in_scope_decks() {
    let names = suite_decks();
    for (name, relative) in gate_tolerances() {
        assert!(
            names.contains(&name),
            "tolerances.txt names {name}, which is not in tests/suite/decks"
        );
        assert!(
            relative > common::GATE_RELATIVE,
            "tolerances.txt: {name} must loosen the gate"
        );
    }
}

/// The NLGEOM decks of epic C. Their status files are compared here once; the status file of a
/// deck is otherwise a diagnostic and not part of the gate.
const NLGEOM_DECKS: [&str; 12] = [
    "beamdelay",
    "beamnld",
    "beamnlmpc",
    "beamnlp",
    "beamp1rotate",
    "beamp2",
    "beamp2rotate",
    "beamptrans",
    "beamwrite",
    "beamwrite2",
    "largerot1",
    "largerot3",
];

fn reference_attempts(name: &str) -> Vec<common::sta::Attempt> {
    let path = common::repo_path(&format!("tests/suite/reference/{name}.sta"));
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{name}: no reference .sta (regenerate it): {e}"));
    common::sta::parse(&text).unwrap_or_else(|e| panic!("{name}: reference .sta: {e}"))
}

#[test]
fn nlgeom_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in NLGEOM_DECKS {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

#[test]
fn nlgeom_decks_of_structural_and_c3d8i_elements_take_the_attempts_and_iterations_of_ccx() {
    for name in ["ax6", "axiplane", "dloadlinI", "shell5"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// membrane2 is left out. The first tangent of its flat membrane is singular out of the plane,
/// so its first step starts from round-off: with the coordinates moved by 1e-12 ccx itself
/// takes from 21 to 33 iterations, some with cutbacks, to the same results.
#[test]
fn membrane_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["membrane1", "membrane3"] {
        let run = common::run_suite_deck(name);
        let actual =
            common::sta::parse(&run.sta_text()).unwrap_or_else(|e| panic!("{name} .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}\n{}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// The decks of the user materials UNDO_NLGEOM_LIN_ISO_EL and UNDO_NLGEOM_LIN_EL, and of
/// `*ELASTIC` after a `*USER MATERIAL` without constants. The tangent of the two laws is not
/// the derivative of their stress, and UNDO_NLGEOM_LIN_EL gives no stress in the linear first
/// iteration: the iteration counts show both.
#[test]
fn stateless_user_material_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["beamp_ciarlet", "largerot2", "largerot4", "largerot5"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

#[test]
fn a_no_analysis_job_writes_the_heading_of_the_status_file_only() {
    let run = common::run_suite_deck("beamnoan");
    let reference = common::repo_path("tests/suite/reference/beamnoan.sta");
    assert_eq!(run.sta_text(), std::fs::read_to_string(reference).unwrap());
    assert_eq!(reference_attempts("beamnoan"), []);
}

/// Target decks (tests/suite/targets.txt) have their ccx 2.24 reference output stored ahead of
/// scope; the gate's readers must accept it, every increment included.
#[test]
fn target_deck_references_are_stored_and_readable() {
    let reference_dir = common::repo_path("tests/suite/reference");
    for name in read_list("tests/suite/targets.txt").keys() {
        common::assert_reference_is_readable(&reference_dir, name);
    }
}

/// Not-stored decks (tests/suite/not_stored.txt) are recorded with a reason, and nothing of
/// them is in the repo: no job dir and no reference output, whether ccx-rs supports them yet
/// or not.
#[test]
fn not_stored_decks_have_a_reason_and_nothing_stored() {
    let not_stored = read_list("tests/suite/not_stored.txt");
    let targets = read_list("tests/suite/targets.txt");
    let excluded = read_list("tests/suite/excluded.txt");
    let classification =
        std::fs::read_to_string(common::repo_path("tests/suite/classification.txt")).unwrap();
    for (name, reason) in &not_stored {
        assert!(!reason.is_empty(), "not_stored.txt: {name} has no reason");
        assert!(
            !targets.contains_key(name) && !excluded.contains_key(name),
            "{name} is a not-stored deck and a target or excluded deck"
        );
        for stored in [
            format!("tests/suite/decks/{name}"),
            format!("tests/suite/reference/{name}.dat"),
            format!("tests/suite/reference/{name}.frd"),
            format!("tests/suite/reference/{name}.sta"),
        ] {
            assert!(
                !common::repo_path(&stored).exists(),
                "{stored} is stored for the not-stored deck {name}"
            );
        }
        let line = classification
            .lines()
            .find(|line| line.split('\t').next() == Some(name))
            .unwrap_or_else(|| panic!("classification.txt does not name {name}"));
        let status = line.split('\t').nth(1);
        assert!(
            status == Some("unsupported") || line == format!("{name}\tnot-stored\t{reason}"),
            "classification.txt: {line:?} (run scripts/classify_test_suite.py)"
        );
    }
    let unlisted: Vec<&str> = classification
        .lines()
        .filter(|line| line.split('\t').nth(1) == Some("not-stored"))
        .filter_map(|line| line.split('\t').next())
        .filter(|name| !not_stored.contains_key(*name))
        .collect();
    assert!(
        unlisted.is_empty(),
        "classified as not-stored but not in not_stored.txt: {unlisted:?}"
    );
}

/// Excluded decks are ill-posed for a comparison with ccx but must still run. A listed deck
/// that ccx-rs does not accept yet is unsupported like any other and has no job dir.
#[test]
fn excluded_test_suite_decks_run() {
    let excluded = read_list("tests/suite/excluded.txt");
    let classification =
        std::fs::read_to_string(common::repo_path("tests/suite/classification.txt")).unwrap();
    for name in excluded.keys() {
        let line = classification
            .lines()
            .find(|line| line.split('\t').next() == Some(name))
            .unwrap_or_else(|| panic!("classification.txt does not name {name}"));
        if line.split('\t').nth(1) == Some("unsupported") {
            continue;
        }
        let run = common::run_job_dir(&format!("tests/suite/excluded/{name}"), name);
        assert!(
            run.succeeded(),
            "excluded deck {name} fails ({:?}):\n{}",
            run.exit_code,
            run.stderr
        );
    }
}

/// beammrlinx_same has mean rotations and a mean-displacement coupling on the same nodes,
/// which leaves a dependent DOF without coefficient: ccx 2.24 substitutes a tiny number and
/// goes on, ccx-rs stops, and check mode has to say so or the deck would count as one that
/// runs.
#[test]
fn beammrlinx_same_is_rejected_for_its_dependent_dof_without_coefficient() {
    let classification =
        std::fs::read_to_string(common::repo_path("tests/suite/classification.txt")).unwrap();
    let line = classification
        .lines()
        .find(|line| line.split('\t').next() == Some("beammrlinx_same"))
        .expect("classification.txt names beammrlinx_same");
    let fields: Vec<&str> = line.split('\t').collect();
    assert_eq!(fields[1], "unsupported", "{line}");
    assert!(
        fields[2].contains("the coefficient of the dependent DOF") && fields[2].contains("is zero"),
        "{line}"
    );
}

/// Kinematic hardening (beampkin; beampd with a prescribed displacement and an automatic
/// step) and combined hardening with `*CYCLIC HARDENING` (beampik), all under NLGEOM with a
/// load reversal in the second step.
#[test]
fn kinematic_and_combined_hardening_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["beampkin", "beampd", "beampik"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

#[test]
fn beampiso_takes_the_attempts_and_iterations_of_ccx() {
    let name = "beampiso";
    let run = common::run_suite_deck(name);
    let actual = common::sta::parse(&run.sta_text()).expect("ccx-rs .sta");
    let reference = reference_attempts(name);
    assert!(
        actual == reference,
        "{name}: {}",
        common::sta::iteration_table(&actual, &reference).unwrap_or_default()
    );
}

/// `*PLASTIC` on `*ELASTIC, TYPE=ORTHO` (ccx ortho_plas.f): isotropic hardening (anipla2;
/// anipla4 with a knee in its curve), kinematic hardening (anipla3) and NLGEOM on a C3D8R
/// with two abandoned attempts (anipla_nl_st).
#[test]
fn orthotropic_plasticity_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["anipla2", "anipla3", "anipla4", "anipla_nl_st"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// The user materials SINGLE_CRYSTAL (sc123, with an `*ORIENTATION` and one attempt abandoned
/// for slow convergence) and SINGLE_CRYSTAL_CREEP (sc123creep), both under NLGEOM.
#[test]
fn single_crystal_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["sc123", "sc123creep"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// Frictionless surface-to-surface contact without NLGEOM on 3360 integration points: 14
/// iterations with the slope 1e15 (hueeber1), 5 with 1e12 and the other pair of surfaces
/// (hueeber4); and one slave face on a larger master face, which prints the energy of its 28
/// contact springs and their total (contactenergy).
#[test]
fn frictionless_contact_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["hueeber1", "hueeber4", "contactenergy"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// Surface-to-surface contact with NLGEOM: the default slope of HARD behaviour (contact4),
/// slave nodes adjusted by a distance (punch1) and by a node set (punch2), and two pairs that
/// share a surface interaction (beamcontact, whose second increment is the 0.001 left of the
/// step). Two cubes tied by surface-to-surface contact and sheared in two increments: a C3D10
/// mesh against a C3D20 mesh, with the slave surface on the C3D10 side (cubef2f1) and on the
/// C3D20 side (cubef2f2).
#[test]
fn nlgeom_and_tied_contact_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in [
        "contact4",
        "punch1",
        "punch2",
        "beamcontact",
        "cubef2f1",
        "cubef2f2",
    ] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// Surface-to-surface contact with friction: a block sheared over two steps, with the
/// statistics of the contact force (contact5), and two cubes pressed together and sheared in
/// one increment (cubes).
#[test]
fn friction_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["contact5", "cubes"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// Contact over several steps: a block slid forth and back with the line search limits of
/// `*CONTROLS` (fricloop, 39 increments), with a friction that `*CHANGE FRICTION` replaces
/// (changefric, 139 increments), and with a tied interaction that `*CHANGE SURFACE BEHAVIOR`
/// makes linear (changesurfbeh).
#[test]
fn decks_that_change_contact_between_steps_take_the_attempts_and_iterations_of_ccx() {
    for (name, increments) in [
        ("fricloop", Some(39)),
        ("changefric", Some(139)),
        ("changesurfbeh", None),
    ] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
        if let Some(increments) = increments {
            assert_eq!(actual.len(), increments, "{name}");
        }
    }
}

/// Node-to-surface contact with NLGEOM: a slave surface of nodes on an exponential
/// pressure-overclosure (contact1) and on a linear one (contact3, contact6), and a slave
/// surface of element faces whose contact output goes to the .frd file (cubespring).
#[test]
fn node_to_surface_contact_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["contact1", "contact3", "contact6", "cubespring"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// Node-to-surface contact with friction: a cube pressed onto a larger one, whose slave
/// nodes lie on edges and nodes of the master faces (friction1), and a sheet between a punch
/// and a die, with plasticity (metalforming).
#[test]
fn node_to_surface_friction_decks_take_the_attempts_and_iterations_of_ccx() {
    for name in ["friction1", "metalforming"] {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}

/// beamcr's first attempt exceeds `CETOL` and is cut back by the creep criterion.
#[test]
fn beamcr_takes_the_attempts_and_iterations_of_ccx() {
    let name = "beamcr";
    let run = common::run_suite_deck(name);
    let actual = common::sta::parse(&run.sta_text()).expect("ccx-rs .sta");
    let reference = reference_attempts(name);
    assert!(actual.iter().any(|attempt| !attempt.converged));
    assert!(
        actual == reference,
        "{name}: {}",
        common::sta::iteration_table(&actual, &reference).unwrap_or_default()
    );
}

/// The decks with nonlinear MPCs in an NLGEOM step (spec #167): the rigid body turned and
/// moved through its two nodes, the kinematic coupling that swings a beam by 1.57 rad, the
/// mean rotation of 0.5 rad that twists a beam, the `*MPC` cards that keep nodes on a line,
/// in a plane and at their distance (beammpc iterates without NLGEOM on its `*STEP`), and
/// the `*MPC` DIST that is linked in step 1 of dist and freed in step 2. The first attempts
/// of hinge and of beamplane diverge and are cut back to four increments of a quarter.
#[test]
fn nonlinear_mpc_decks_take_the_attempts_and_iterations_of_ccx() {
    let decks = [
        "beamrb",
        "beamrb2",
        "hinge",
        "beammr",
        "beamstraight",
        "beamplane",
        "beammpc",
        "dist",
    ];
    for name in decks {
        let run = common::run_suite_deck(name);
        let actual = common::sta::parse(&run.sta_text())
            .unwrap_or_else(|e| panic!("{name}: ccx-rs .sta: {e}"));
        let reference = reference_attempts(name);
        let cut_back = actual.iter().any(|attempt| !attempt.converged);
        let cuts_back = ["hinge", "beamplane"].contains(&name);
        assert_eq!(cut_back, cuts_back, "{name}: cut back");
        assert!(
            actual == reference,
            "{name}: {}",
            common::sta::iteration_table(&actual, &reference).unwrap_or_default()
        );
    }
}
