#![allow(dead_code)]

pub mod contact;
pub mod dat;
pub mod frd;
pub mod in_memory;
pub mod patch;
pub mod sta;

/// The relative part of the spec's accuracy gate.
pub const GATE_RELATIVE: f64 = 1e-6;

/// The spec's accuracy gate: a block passes if `max|a-b| <= gate_tolerance(relative, max|b|)`,
/// with `relative` = [`GATE_RELATIVE`] unless a tolerance decision loosens it for a deck.
pub fn gate_tolerance(relative: f64, scale: f64) -> f64 {
    relative * scale + 1e-12
}

/// ccx's `*INFO` notice for OP=NEW on a card that is not the first of its kind in a step.
pub fn op_new_notice(keyword: &str) -> String {
    format!(
        " *INFO reading {keyword}: OP=NEW only makes sense\n       on the first {keyword} card \
         within a step.\n       No further action is taken.\n"
    )
}

use std::path::{Path, PathBuf};
use std::process::Command;

pub struct JobRun {
    pub dir: tempfile::TempDir,
    pub job: String,
    pub exit_code: Option<i32>,
    pub stdout: String,
    pub stderr: String,
}

impl JobRun {
    pub fn succeeded(&self) -> bool {
        self.exit_code == Some(0)
    }

    pub fn dat_text(&self) -> String {
        let path = self.dir.path().join(format!("{}.dat", self.job));
        std::fs::read_to_string(&path).unwrap_or_else(|e| {
            panic!(
                "cannot read {}: {e}\nstderr:\n{}",
                path.display(),
                self.stderr
            )
        })
    }

    pub fn frd_text(&self) -> String {
        let path = self.dir.path().join(format!("{}.frd", self.job));
        std::fs::read_to_string(&path).unwrap_or_else(|e| {
            panic!(
                "cannot read {}: {e}\nstderr:\n{}",
                path.display(),
                self.stderr
            )
        })
    }

    pub fn sta_text(&self) -> String {
        let path = self.dir.path().join(format!("{}.sta", self.job));
        std::fs::read_to_string(&path).unwrap_or_else(|e| {
            panic!(
                "cannot read {}: {e}\nstderr:\n{}",
                path.display(),
                self.stderr
            )
        })
    }

    pub fn frd(&self) -> frd::FrdFile {
        frd::parse(&self.frd_text()).unwrap_or_else(|e| panic!("ccx-rs .frd is malformed: {e}"))
    }

    pub fn dat(&self) -> dat::DatFile {
        dat::parse(&self.dat_text()).unwrap_or_else(|e| panic!("ccx-rs .dat is malformed: {e}"))
    }
}

pub fn repo_path(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(relative)
}

/// Writes `deck` as `<job>.inp` into a fresh temp dir and runs `ccx-rs -i <job>` there.
pub fn run_deck(job: &str, deck: &str) -> JobRun {
    run_deck_with_files(job, deck, &[])
}

/// Like `run_deck`, plus extra files (e.g. for `*INCLUDE`) at paths relative to the job dir.
pub fn run_deck_with_files(job: &str, deck: &str, files: &[(&str, &str)]) -> JobRun {
    let dir = tempfile::tempdir().expect("create temp dir");
    std::fs::write(dir.path().join(format!("{job}.inp")), deck).expect("write deck");
    for (path, text) in files {
        let path = dir.path().join(path);
        std::fs::create_dir_all(path.parent().unwrap()).expect("create include dir");
        std::fs::write(path, text).expect("write include file");
    }
    run_in(dir, job, &[], &[])
}

/// Writes `deck` as `<job>.inp` into a fresh temp dir and runs `ccx-rs <extra_args> -i <job>`.
pub fn run_deck_with_args(job: &str, deck: &str, extra_args: &[&str]) -> JobRun {
    let dir = tempfile::tempdir().expect("create temp dir");
    std::fs::write(dir.path().join(format!("{job}.inp")), deck).expect("write deck");
    run_in(dir, job, extra_args, &[])
}

/// Runs `ccx-rs <args> -i <job>` in `dir` with extra environment variables.
fn run_in(dir: tempfile::TempDir, job: &str, args: &[&str], env: &[(&str, &str)]) -> JobRun {
    let output = Command::new(env!("CARGO_BIN_EXE_ccx-rs"))
        .args(args)
        .args(["-i", job])
        .envs(env.iter().copied())
        .current_dir(dir.path())
        .output()
        .expect("spawn ccx-rs");
    JobRun {
        dir,
        job: job.to_string(),
        exit_code: output.status.code(),
        stdout: String::from_utf8_lossy(&output.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
    }
}

/// Runs `tests/decks/<name>.inp` (plus the include directory `tests/decks/<name>/`, if any)
/// in a temp dir.
pub fn run_stored_deck(name: &str) -> JobRun {
    run_stored_deck_with(name, &[], &[])
}

/// Like `run_stored_deck`, with extra command-line arguments (before `-i <job>`) and extra
/// environment variables.
pub fn run_stored_deck_with(name: &str, args: &[&str], env: &[(&str, &str)]) -> JobRun {
    let dir = tempfile::tempdir().expect("create temp dir");
    let deck = repo_path(&format!("tests/decks/{name}.inp"));
    std::fs::copy(&deck, dir.path().join(format!("{name}.inp"))).expect("copy deck");
    let support = repo_path(&format!("tests/decks/{name}"));
    if support.is_dir() {
        copy_dir(&support, &dir.path().join(name));
    }
    run_in(dir, name, args, env)
}

fn copy_dir(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).expect("create dir");
    for entry in std::fs::read_dir(from).expect("read dir") {
        let path = entry.expect("dir entry").path();
        let target = to.join(path.file_name().unwrap());
        if path.is_dir() {
            copy_dir(&path, &target);
        } else {
            std::fs::copy(&path, &target).expect("copy file");
        }
    }
}

/// Hand-written decks whose ccx 2.24 reference output is stored before ccx-rs supports them:
/// one for each structural element type of #194 no target deck uses. The ticket that brings a
/// type into scope takes its deck off the list. m3d8r stays: its stiffness matrix is singular,
/// which ccx does not notice and ccx-rs rejects (see the differences in docs/ccx-notes.toml).
pub const DECKS_AHEAD_OF_SCOPE: [&str; 8] = [
    "cax3", "cax4", "cax4r", "cps3", "cps4r", "cps6", "m3d8r", "t3d3",
];

/// Runs `tests/decks/<name>.inp` and compares its .dat and .frd against
/// `tests/reference/<name>.{dat,frd}` (ccx 2.24 output) with the spec's accuracy gate.
pub fn assert_deck_matches_ccx(name: &str) {
    assert_run_matches_ccx(name, &run_stored_deck(name));
}

/// Compares the output of `run` (a run of `tests/decks/<name>.inp`) against the stored
/// ccx 2.24 reference.
pub fn assert_run_matches_ccx(name: &str, run: &JobRun) {
    if let Err(e) = compare_with_reference(run, &repo_path("tests/reference")) {
        panic!("{name}: {e}");
    }
}

/// Checks that `run` succeeded and that its .dat and .frd pass the accuracy gate against
/// `<reference_dir>/<job>.{dat,frd}` (ccx 2.24 output).
pub fn compare_with_reference(run: &JobRun, reference_dir: &Path) -> Result<(), String> {
    compare_with_reference_at(run, reference_dir, GATE_RELATIVE)
}

/// [`compare_with_reference`] with the gate's relative part set to `relative`.
pub fn compare_with_reference_at(
    run: &JobRun,
    reference_dir: &Path,
    relative: f64,
) -> Result<(), String> {
    if !run.succeeded() {
        let first = run.stderr.lines().next().unwrap_or("").to_string();
        let error = format!("ccx-rs failed ({:?}): {first}", run.exit_code);
        return Err(with_iteration_table(error, run, reference_dir));
    }
    compare_outputs(run, reference_dir, relative)
}

/// Checks that the reference output of deck `name` is stored in `reference_dir` and that the
/// gate's readers accept it, every increment included.
pub fn assert_reference_is_readable(reference_dir: &Path, name: &str) {
    let read = |suffix: &str| {
        let path = reference_dir.join(format!("{name}.{suffix}"));
        std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{name}: no reference .{suffix}: {e}"))
    };
    dat::parse(&read("dat")).unwrap_or_else(|e| panic!("{name}: reference .dat: {e}"));
    frd::parse(&read("frd")).unwrap_or_else(|e| panic!("{name}: reference .frd: {e}"));
    sta::parse(&read("sta")).unwrap_or_else(|e| panic!("{name}: reference .sta: {e}"));
}

/// `error` followed by the attempts and iterations of both solvers, if the deck has a nonlinear
/// step and both status files are there. The status file only explains a failure: it never
/// decides one.
fn with_iteration_table(error: String, run: &JobRun, reference_dir: &Path) -> String {
    let attempts = |dir: &Path| {
        let text = std::fs::read_to_string(dir.join(format!("{}.sta", run.job))).ok()?;
        sta::parse(&text).ok()
    };
    let table = attempts(run.dir.path())
        .zip(attempts(reference_dir))
        .and_then(|(actual, reference)| sta::iteration_table(&actual, &reference));
    match table {
        Some(table) => format!("{error}\n{table}"),
        None => error,
    }
}

/// Runs `tests/decks/<name>.inp`, a deck ccx 2.24 stops with exit 201, and checks that ccx-rs
/// stops the same way, with an error containing every needle, and leaves the same .dat and
/// .frd as the stored reference.
pub fn assert_failing_deck_matches_ccx(name: &str, needles: &[&str]) {
    let run = run_stored_deck(name);
    assert_eq!(run.exit_code, Some(201), "{name}: stderr:\n{}", run.stderr);
    for needle in needles {
        assert!(
            run.stderr.contains(needle),
            "{name}: stderr lacks {needle:?}:\n{}",
            run.stderr
        );
    }
    if let Err(e) = compare_outputs(&run, &repo_path("tests/reference"), GATE_RELATIVE) {
        panic!("{name}: {e}");
    }
}

/// The accuracy gate on the .dat and .frd of `run` against `<reference_dir>/<job>.{dat,frd}`.
/// A failure of a deck with a nonlinear step ends with both solvers' iterations.
fn compare_outputs(run: &JobRun, reference_dir: &Path, relative: f64) -> Result<(), String> {
    gate_outputs(run, reference_dir, relative)
        .map_err(|error| with_iteration_table(error, run, reference_dir))
}

fn gate_outputs(run: &JobRun, reference_dir: &Path, relative: f64) -> Result<(), String> {
    let read = |suffix: &str| {
        let path = reference_dir.join(format!("{}.{suffix}", run.job));
        std::fs::read_to_string(&path).map_err(|e| {
            format!(
                "cannot read reference {} (regenerate it): {e}",
                path.display()
            )
        })
    };
    let read_output = |suffix: &str| {
        let path = run.dir.path().join(format!("{}.{suffix}", run.job));
        std::fs::read_to_string(&path).map_err(|e| format!("cannot read ccx-rs {suffix}: {e}"))
    };
    let reference = dat::parse(&read("dat")?).map_err(|e| format!("reference .dat: {e}"))?;
    let actual = dat::parse(&read_output("dat")?).map_err(|e| format!("ccx-rs .dat: {e}"))?;
    dat::compare(&actual, &reference, relative)
        .map_err(|e| format!(".dat differs from ccx 2.24 reference: {e}"))?;
    let reference = frd::parse(&read("frd")?).map_err(|e| format!("reference .frd: {e}"))?;
    let actual = frd::parse(&read_output("frd")?).map_err(|e| format!("ccx-rs .frd: {e}"))?;
    frd::compare(&actual, &reference, relative)
        .map_err(|e| format!(".frd differs from ccx 2.24 reference: {e}"))
}

/// Runs the job dir `tests/suite/decks/<name>/` (deck plus include files, copied unmodified)
/// in a temp dir.
pub fn run_suite_deck(name: &str) -> JobRun {
    run_job_dir(&format!("tests/suite/decks/{name}"), name)
}

/// Runs the job `name` of the job dir `relative` (to the repo root) in a temp dir.
pub fn run_job_dir(relative: &str, name: &str) -> JobRun {
    let dir = tempfile::tempdir().expect("create temp dir");
    copy_dir(&repo_path(relative), dir.path());
    run_in(dir, name, &[], &[])
}
