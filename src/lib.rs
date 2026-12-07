//! ccx-rs: a Rust reimplementation of CalculiX (static analysis, linear and NLGEOM, solid elements).
//! Usage: `ccx-rs -i job [--timing]` reads `job.inp` and writes `job.dat`, `job.frd` and the
//! status file `job.sta` (attempts and iterations per increment);
//! `--timing` prints wall-clock time per phase to stderr. The solver uses `OMP_NUM_THREADS` threads
//! (default: all cores), like ccx.
//! `ccx-rs --check -i job` only reads the deck: exit 0 iff it is within the supported
//! feature set (nothing is solved or written).

mod analysis;
mod constraints;
mod contact;
mod dat;
mod elements;
mod error;
mod error_estimator;
mod frd;
mod input;
mod material;
mod model;
mod nonlinear;
mod ordering;
mod solver;
mod sta;
mod timing;

use std::time::{Duration, Instant};

pub use analysis::{Attempt, ContactElementResult, IntegrationPointResult, SolvedStep, StepResult};
use analysis::{StepEvent, StepOutcome};
pub use error::{Error, Result};
use input::Trigger;
pub use input::{DeckSource, Diagnostic, Handling, KEYWORDS, Keyword};
pub use model::ElementType;
use solver::FaerCholesky;
use timing::{PhaseTimes, timed};

/// Runs ccx-rs with the command-line arguments (without the program name).
pub fn run(args: Vec<String>) -> Result<()> {
    let start = Instant::now();
    let options = Options::parse(&args)?;
    let threads = solver_threads();
    if threads > 1 {
        // Fails only if the pool already exists, which cannot happen this early.
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global();
    }
    let solver = FaerCholesky::new(threads);
    let mut times = PhaseTimes::default();
    let job = &options.job;
    let input_path = format!("{job}.inp");
    let mut diagnostics = Vec::new();
    let deck = timed(&mut times.parse, || {
        input::read_deck(&DeckSource::file_system(), &input_path, &mut diagnostics)
    });
    print_diagnostics(&diagnostics);
    let deck = deck?;
    if options.check_only {
        println!(" {input_path}: all keywords, parameters and element types are supported");
        return Ok(());
    }

    let mut dat = String::new();
    let mut status = sta::HEADER.to_string();
    let mut frd = timed(&mut times.write, || {
        frd::FrdWriter::new(&deck.model, &deck.heading)
    });
    let mut step_writing = Duration::ZERO;
    let mut stopped = false;
    let outcome = analysis::run_steps(&deck, &solver, &mut times, |event| {
        match event {
            StepEvent::Started(number, step) => {
                let procedure = match step.procedure {
                    model::Procedure::Visco => "Visco",
                    _ => "Static",
                };
                println!(" STEP {number:>12}\n\n {procedure} analysis was selected\n");
                dat::write_step_start(&mut dat, number, step);
            }
            StepEvent::Increment(StepOutcome { step, solved }) => timed(&mut step_writing, || {
                let SolvedStep {
                    number,
                    increment,
                    total_time,
                    result,
                } = solved;
                dat::write_increment(&mut dat, &deck.model, increment, total_time, step, &result);
                frd.write_increment(&deck.model, (number, increment), total_time, step, &result);
            }),
            StepEvent::Attempt(attempt) => sta::write_attempt(&mut status, &attempt),
            StepEvent::NoAnalysis(number, step) => {
                println!(
                    " STEP {number:>12}\n\n *WARNING: no analysis option was chosen\n \
                     No analysis was selected\n"
                );
                dat::write_no_analysis_step(&mut dat, number, step);
                stopped = true;
            }
            StepEvent::Unconverged(number, best) => timed(&mut step_writing, || {
                frd.write_unconverged(
                    &deck.model,
                    (number, best.number),
                    best.total_time,
                    &best.displacements,
                    &best.residual,
                );
            }),
        }
        Ok(())
    });
    times.write += step_writing;
    // Like ccx, which writes its output as it goes, a run stopped by an error leaves the
    // output written so far, without the closing ` 9999` of the .frd. The status file then
    // ends with the abandoned attempt.
    timed(&mut times.write, || {
        write_file(&format!("{job}.dat"), &dat)?;
        write_file(&format!("{job}.sta"), &status)?;
        let frd = if outcome.is_err() {
            frd.abort()
        } else if stopped {
            frd.stop()
        } else {
            frd.finish()
        };
        write_file(&format!("{job}.frd"), &frd)
    })?;
    outcome?;
    println!(" Job finished");
    if options.timing {
        eprint!("\n{}", times.report(threads, start.elapsed()));
    }
    Ok(())
}

/// The result of [`analyze`]: what the binary would report, as data.
#[derive(Debug)]
pub struct Analysis {
    /// The reader's `*INFO` and `*WARNING` messages, in the order they arose.
    pub diagnostics: Vec<Diagnostic>,
    /// The solved steps, in deck order: the last increment of each.
    pub steps: Vec<SolvedStep>,
    /// Every attempt of an increment, in the order of the status file. A linear step is one
    /// attempt of one iteration.
    pub attempts: Vec<Attempt>,
}

/// Reads the deck `main` (and its `*INCLUDE` files) from `source` and solves every step,
/// without writing files or printing anything. Fails with the error the binary would report.
pub fn analyze(source: &DeckSource, main: &str) -> Result<Analysis> {
    analyze_as(source, main, Trigger::Deck)
}

/// [`analyze`] with every step solved as ccx solves the steps of a model with a contact pair:
/// by the nonlinear procedure, with small-strain kinematics where the step has no NLGEOM. The
/// deck itself has no contact, so the contact pair acts only as the trigger.
#[doc(hidden)]
pub fn analyze_with_contact_trigger(source: &DeckSource, main: &str) -> Result<Analysis> {
    analyze_as(source, main, Trigger::ContactPair)
}

fn analyze_as(source: &DeckSource, main: &str, trigger: Trigger) -> Result<Analysis> {
    let mut diagnostics = Vec::new();
    let deck = input::read_deck_as(source, main, trigger, &mut diagnostics)?;
    let solver = FaerCholesky::new(solver_threads());
    let mut steps = Vec::new();
    let mut attempts = Vec::new();
    analysis::run_steps(&deck, &solver, &mut PhaseTimes::default(), |event| {
        match event {
            StepEvent::Increment(StepOutcome { solved, .. }) => {
                if steps
                    .last()
                    .is_some_and(|last: &SolvedStep| last.number == solved.number)
                {
                    steps.pop();
                }
                steps.push(solved);
            }
            StepEvent::Attempt(attempt) => attempts.push(attempt),
            _ => {}
        }
        Ok(())
    })?;
    Ok(Analysis {
        diagnostics,
        steps,
        attempts,
    })
}

fn print_diagnostics(diagnostics: &[Diagnostic]) {
    for diagnostic in diagnostics {
        match diagnostic {
            Diagnostic::Info(message) => println!("{message}"),
            Diagnostic::Warning(message) => eprintln!("{message}"),
        }
    }
}

fn write_file(path: &str, contents: &str) -> Result<()> {
    std::fs::write(path, contents).map_err(|e| Error::Io(format!("cannot write {path}: {e}")))
}

/// Solver threads: `OMP_NUM_THREADS` like ccx, else every available core.
fn solver_threads() -> usize {
    std::env::var("OMP_NUM_THREADS")
        .ok()
        .and_then(|value| value.trim().parse().ok())
        .filter(|&n: &usize| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
}

struct Options {
    job: String,
    /// Only read the deck and report whether it is supported.
    check_only: bool,
    /// Print wall-clock time per phase after the run.
    timing: bool,
}

impl Options {
    /// Accepts `-i job` or `-i job.inp`, like ccx, plus optional `--check` and `--timing`.
    fn parse(args: &[String]) -> Result<Self> {
        let usage = || Error::Usage("usage: ccx-rs [--check] -i <jobname> [--timing]".into());
        let mut job = None;
        let mut check_only = false;
        let mut timing = false;
        let mut args = args.iter();
        while let Some(arg) = args.next() {
            match arg.as_str() {
                "-i" if job.is_none() => {
                    let name = args.next().ok_or_else(usage)?;
                    job = Some(name.strip_suffix(".inp").unwrap_or(name).to_string());
                }
                "--check" => check_only = true,
                "--timing" => timing = true,
                _ => return Err(usage()),
            }
        }
        Ok(Self {
            job: job.ok_or_else(usage)?,
            check_only,
            timing,
        })
    }
}
