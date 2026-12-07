//! The nonlinear static procedure (ccx nonlingeo.c): the step is divided into increments, and
//! each increment is solved by Newton-Raphson iterations on the total Lagrangian element
//! states, checked for equilibrium as ccx checks it (checkconvergence.c).
//!
//! Loads and prescribed displacements go linearly from their values at the end of the previous
//! step to their values at the end of this step, or follow their amplitude (ccx tempload.f).
//! Face pressures follow the deformed faces.

mod control;

use std::collections::BTreeMap;

use control::{Convergence, StepSize, Verdict};

use crate::analysis::{self, Attempt, StepResult};
use crate::constraints::DofMap;
use crate::elements::{ElementState, Kinematics};
use crate::error::{Error, Result};
use crate::input::Deck;
use crate::model::{AmplitudeValue, Dof, ElementId, Model, NodeId, Step};
use crate::solver::LinearSolver;
use crate::timing::{PhaseTimes, timed};

/// Where a nonlinear step starts.
pub struct StepStart<'a> {
    /// 1-based step number.
    pub number: usize,
    /// Total time at the start of the step (ccx `ttime`).
    pub total_time: f64,
    /// Displacements at the end of the previous step, by node id (empty: zero).
    pub displacements: &'a [[f64; 3]],
    /// The previous step as it was solved: its loads and prescribed displacements are where
    /// this step's ramps start.
    pub previous: Option<&'a Step>,
}

/// What a step hands on to the next nonlinear step: ccx `qaold`, and the values ccx keeps on
/// the extra node of each transformed node with SPCs (bounadd.f).
#[derive(Debug, Default)]
pub struct Carry {
    /// The average element force of the last iteration.
    average_force: f64,
    /// Per transformed node with SPCs, the values of its extra node, by local direction.
    extra_nodes: BTreeMap<NodeId, [f64; 3]>,
}

impl Carry {
    /// Records the end of any step, linear or not, that started at `start` (displacements by
    /// node id). ccx bounadd.f creates the extra node of a transformed node at its first SPC
    /// with a copy of the node's global displacement; each SPC then leaves its end value on
    /// the extra node, where it stays when the SPC is removed. A local DOF prescribed anew
    /// ramps from that value (spcmatch.f).
    pub fn finish_step(&mut self, model: &Model, step: &Step, start: &[[f64; 3]]) {
        for (&(node, dof), &value) in &step.prescribed_displacements {
            if model.local_axes(node).is_none() {
                continue;
            }
            let extra = self
                .extra_nodes
                .entry(node)
                .or_insert_with(|| start.get(node).copied().unwrap_or_default());
            extra[dof - 1] = value;
        }
    }
}

/// A converged increment: its number in the step, the total time at its end and its results.
pub struct Increment {
    pub number: usize,
    pub total_time: f64,
    pub result: StepResult,
}

/// The best solution of an increment that ends the run without converging (ccx
/// storeresidual.f): the last iterate and its residual forces at the free DOFs, by node id.
pub struct Unconverged {
    pub number: usize,
    /// The total time the failed attempt was aiming at.
    pub total_time: f64,
    pub displacements: Vec<[f64; 3]>,
    pub residual: Vec<[f64; 3]>,
}

/// What a nonlinear step hands out for writing.
pub enum Output {
    /// An attempt of an increment ended, converged or not.
    Attempt(Attempt),
    Converged(Increment),
    /// Handed out just before the step fails with [`Error::NoConvergence`].
    Unconverged(Unconverged),
}

/// Solves a nonlinear step, handing every attempt and the converged increments its output
/// frequency selects to `on_output`, and when the step cannot converge, the best solution
/// before the error.
/// Returns the displacements at the end of the step.
pub fn solve_step(
    deck: &Deck,
    step: &Step,
    start: StepStart<'_>,
    solver: &dyn LinearSolver,
    times: &mut PhaseTimes,
    carry: &mut Carry,
    on_output: &mut dyn FnMut(Output) -> Result<()>,
) -> Result<Vec<[f64; 3]>> {
    let model = &deck.model;
    let mut u = start.displacements.to_vec();
    u.resize(model.nodes.len(), [0.0; 3]);
    let ramp = Ramp::new(deck, step, &start, &u, &carry.extra_nodes)?;
    let incrementation = step.incrementation;
    let period = step.time_period;
    let controls = incrementation.controls;
    let mut convergence = Convergence::new(controls, incrementation.direct, carry.average_force);
    let mut sizes = StepSize::new(
        controls,
        incrementation.direct,
        incrementation.initial / period,
        incrementation.minimum / period,
        incrementation.maximum / period,
    );
    let fail = |increment: usize, message: &str| Error::NoConvergence {
        step: start.number,
        increment,
        message: message.to_string(),
    };
    let mut increment = 0;
    let mut unwritten = 0;
    let mut velocity: Option<Vec<[f64; 3]>> = None;
    while !sizes.finished() {
        if sizes.cutbacks == 0 {
            increment += 1;
        }
        if increment > incrementation.max_increments {
            let message = format!(
                "max. # of increments reached (INC={})",
                incrementation.max_increments
            );
            return Err(fail(increment, &message));
        }
        let size = sizes.size;
        let fraction = sizes.done + size;
        let total_time = start.total_time + fraction * period;
        let increment_time = size * period;
        let prescribed = ramp.prescribed_at(fraction);
        let mut step_at = step.clone();
        step_at.prescribed_displacements = prescribed;
        let dofs = DofMap::new(model, &deck.equations, &step_at)?;

        let mut predicted = u.clone();
        let mut prediction = 0.0;
        if let Some(velocity) = &velocity {
            for (p, v) in predicted.iter_mut().zip(velocity) {
                for (p, v) in p.iter_mut().zip(v) {
                    *p += increment_time * v;
                }
            }
            prediction = max_abs(&dofs.free_values(velocity)) * increment_time;
        }
        convergence.start_attempt(prediction);
        let mut unknowns = dofs.free_values(&predicted);
        let mut trial = dofs.displacements(&unknowns, model.nodes.len());
        // ccx nonlingeo.c (iforbou): in the first increment of a step whose prescribed
        // displacements change, the first iteration is linear, with the internal forces of the
        // prescribed change only: ccx adds them to `f`, which a static step starts at zero, so
        // also in a later step the forces of the previous displacements are left out.
        let linear_start = increment == 1 && ramp.prescribed_change(fraction) > 1e-5;
        let mut states = if linear_start {
            let change: Vec<[f64; 3]> = trial
                .iter()
                .zip(&u)
                .map(|(t, u)| std::array::from_fn(|i| t[i] - u[i]))
                .collect();
            element_states(deck, Kinematics::Small, &change)?
        } else {
            element_states(deck, Kinematics::Large, &trial)?
        };
        let attempt = sizes.cutbacks + 1;
        let mut iteration = 1;
        let outcome = loop {
            // ccx e_c3d.f: pressures act on the geometry the tangent is assembled at, so they
            // lag one iteration and add no load stiffness; on the reference geometry in the
            // linear first iteration.
            let geometry = (!(linear_start && iteration == 1)).then_some(trial.as_slice());
            let external = ramp.external_at(model, fraction, geometry);
            let (matrix, rhs) = timed(&mut times.assemble, || {
                analysis::assemble_states(model, &dofs, &states, &external)
            })?;
            let correction = analysis::solve_tangent(solver, matrix, &rhs, times)?;
            for (x, dx) in unknowns.iter_mut().zip(&correction) {
                *x += dx;
            }
            trial = dofs.displacements(&unknowns, model.nodes.len());
            states = timed(&mut times.recovery, || {
                element_states(deck, Kinematics::Large, &trial)
            })?;
            let residual = analysis::residual(model, &dofs, &states, &external);
            let average_force = average_force(&states);
            carry.average_force = average_force;
            let verdict = convergence.check(
                iteration,
                max_abs(&residual),
                max_abs(&correction),
                average_force,
            );
            let failed = |message| Outcome::Failed(message, residual);
            match verdict {
                Verdict::Continue => iteration += 1,
                Verdict::Converged => {
                    convergence.finish_increment(average_force);
                    sizes.converged(iteration);
                    break Outcome::Converged;
                }
                Verdict::CutBack { factor, .. } => {
                    convergence.cut_back();
                    break match sizes.cut_back(factor) {
                        Ok(()) => Outcome::CutBack,
                        Err(message) => failed(message),
                    };
                }
                Verdict::Stop(message) => break failed(message),
            }
        };
        on_output(Output::Attempt(Attempt {
            step: start.number,
            increment,
            attempt,
            iterations: iteration,
            converged: matches!(outcome, Outcome::Converged),
            total_time,
            step_time: fraction * period,
            increment_time,
        }))?;
        match outcome {
            Outcome::Converged => {}
            // The increment is reattempted from the same start, smaller.
            Outcome::CutBack => continue,
            Outcome::Failed(message, residual) => {
                on_output(Output::Unconverged(Unconverged {
                    number: increment,
                    total_time,
                    displacements: trial,
                    residual: dofs.at_free_dofs(&residual),
                }))?;
                return Err(fail(increment, message));
            }
        }
        velocity = Some(
            trial
                .iter()
                .zip(&u)
                .map(|(t, u)| std::array::from_fn(|i| (t[i] - u[i]) / increment_time))
                .collect(),
        );
        u.clone_from(&trial);
        // ccx nonlingeo.c (jprint): every n-th converged increment and the last one.
        unwritten += 1;
        if unwritten == step.output_frequency || sizes.finished() {
            unwritten = 0;
            on_output(Output::Converged(Increment {
                number: increment,
                total_time,
                result: analysis::result_from_states(model, &dofs, trial, &states),
            }))?;
        }
    }
    Ok(u)
}

/// How an attempt of an increment ended.
enum Outcome {
    Converged,
    CutBack,
    /// The run stops with this message; the residual of the last iteration.
    Failed(&'static str, Vec<f64>),
}

/// Loads and prescribed displacements over the step (ccx tempload.f). Those without an
/// amplitude go linearly from where they were at the end of the previous step (ccx
/// `xforcold`, `xbounold`) to their end values; a DOF prescribed only from this step on starts
/// where ccx spcmatch.f starts it: at its current displacement, or on a transformed node at
/// the value of its extra node (see `Carry::finish_step`). Those with an amplitude are their
/// value times the amplitude at the time of the increment. Face pressures ramp the same way
/// but are turned into forces on the current geometry.
struct Ramp {
    prescribed_start: BTreeMap<(NodeId, Dof), f64>,
    prescribed_end: BTreeMap<(NodeId, Dof), f64>,
    /// The external forces of the loads other than pressures that have no amplitude in this
    /// step.
    external_start: Vec<[f64; 3]>,
    external_end: Vec<[f64; 3]>,
    /// The pressures without an amplitude at the start and end of the step.
    pressure_ramps: BTreeMap<(ElementId, usize), (f64, f64)>,
    prescribed_amplitudes: BTreeMap<(NodeId, Dof), AmplitudeValue>,
    load_amplitudes: BTreeMap<(NodeId, Dof), AmplitudeValue>,
    pressure_amplitudes: BTreeMap<(ElementId, usize), AmplitudeValue>,
    period: f64,
    /// Total time at the start of the step.
    total_time: f64,
}

impl Ramp {
    fn new(
        deck: &Deck,
        step: &Step,
        start: &StepStart<'_>,
        displacements: &[[f64; 3]],
        extra_nodes: &BTreeMap<NodeId, [f64; 3]>,
    ) -> Result<Self> {
        let model = &deck.model;
        let previous = start.previous;
        let prescribed_start = step
            .prescribed_displacements
            .keys()
            .map(|&(node, dof)| {
                let old = previous.and_then(|p| p.prescribed_displacements.get(&(node, dof)));
                // A new extra node gets the node's global displacement, so the first SPC of a
                // transformed node starts at a global component.
                let current = extra_nodes.get(&node).unwrap_or(&displacements[node]);
                let value = old.copied().unwrap_or(current[dof - 1]);
                ((node, dof), value)
            })
            .collect();
        let load_amplitudes = &step.amplitude_values.concentrated_loads;
        let pressure_amplitudes = &step.amplitude_values.pressures;
        // A load with an amplitude does not start from its previous value.
        let without_amplitudes = |step: &Step| {
            let mut ramped = step.clone();
            ramped
                .concentrated_loads
                .retain(|key, _| !load_amplitudes.contains_key(key));
            ramped.pressures.clear();
            analysis::external_forces(model, &ramped)
        };
        let ramped_pressures = |step: Option<&Step>| {
            let mut pressures = step.map(|s| s.pressures.clone()).unwrap_or_default();
            pressures.retain(|key, _| !pressure_amplitudes.contains_key(key));
            pressures
        };
        let pressures_start = ramped_pressures(previous);
        let pressures_end = ramped_pressures(Some(step));
        let pressure_ramps = pressures_start
            .keys()
            .chain(pressures_end.keys())
            .map(|key| {
                let at = |pressures: &BTreeMap<_, f64>| pressures.get(key).copied().unwrap_or(0.0);
                (*key, (at(&pressures_start), at(&pressures_end)))
            })
            .collect();
        let external_start = without_amplitudes(&ramp_start(previous, step))?;
        Ok(Ramp {
            prescribed_start,
            prescribed_end: step.prescribed_displacements.clone(),
            external_start,
            external_end: without_amplitudes(step)?,
            pressure_ramps,
            prescribed_amplitudes: step.amplitude_values.prescribed_displacements.clone(),
            load_amplitudes: load_amplitudes.clone(),
            pressure_amplitudes: pressure_amplitudes.clone(),
            period: step.time_period,
            total_time: start.total_time,
        })
    }

    /// The step time and the total time at `fraction` of the step.
    fn times(&self, fraction: f64) -> (f64, f64) {
        let step_time = fraction * self.period;
        (step_time, self.total_time + step_time)
    }

    fn prescribed_at(&self, fraction: f64) -> BTreeMap<(NodeId, Dof), f64> {
        let (step_time, total_time) = self.times(fraction);
        self.prescribed_end
            .iter()
            .map(|(&key, &end)| {
                let value = match self.prescribed_amplitudes.get(&key) {
                    Some(amplitude) => amplitude.at(step_time, total_time),
                    None => {
                        let start = self.prescribed_start[&key];
                        start + (end - start) * fraction
                    }
                };
                (key, value)
            })
            .collect()
    }

    /// The largest change of a prescribed displacement from the start of the step.
    fn prescribed_change(&self, fraction: f64) -> f64 {
        self.prescribed_at(fraction)
            .iter()
            .map(|(key, value)| (value - self.prescribed_start[key]).abs())
            .fold(0.0, f64::max)
    }

    /// The external forces at `fraction` of the step, with the pressures on the faces
    /// displaced by `geometry` (by node id), or on the undeformed faces.
    fn external_at(
        &self,
        model: &Model,
        fraction: f64,
        geometry: Option<&[[f64; 3]]>,
    ) -> Vec<[f64; 3]> {
        let mut forces: Vec<[f64; 3]> = self
            .external_start
            .iter()
            .zip(&self.external_end)
            .map(|(start, end)| std::array::from_fn(|i| start[i] + (end[i] - start[i]) * fraction))
            .collect();
        let (step_time, total_time) = self.times(fraction);
        for (&key, load) in &self.load_amplitudes {
            let value = load.at(step_time, total_time);
            analysis::add_concentrated_load(model, &mut forces, key, value);
        }
        for (&key, &(start, end)) in &self.pressure_ramps {
            let value = start + (end - start) * fraction;
            analysis::add_pressure(model, &mut forces, key, value, geometry);
        }
        for (&key, load) in &self.pressure_amplitudes {
            let value = load.at(step_time, total_time);
            analysis::add_pressure(model, &mut forces, key, value, geometry);
        }
        forces
    }
}

/// The loads `step` ramps from: those of the previous step (none before the first), except
/// that the body loads of `step` that follow its `*STEP, AMPLITUDE=STEP` start at their end
/// value.
fn ramp_start(previous: Option<&Step>, step: &Step) -> Step {
    let mut start = previous.cloned().unwrap_or_else(|| Step {
        concentrated_loads: BTreeMap::new(),
        pressures: BTreeMap::new(),
        gravity: BTreeMap::new(),
        centrifugal: BTreeMap::new(),
        volume_forces: BTreeMap::new(),
        ..step.clone()
    });
    let full = &step.amplitude_values;
    for (elements, end, start) in [
        (&full.full_gravity, &step.gravity, &mut start.gravity),
        (
            &full.full_volume_forces,
            &step.volume_forces,
            &mut start.volume_forces,
        ),
    ] {
        for element in elements {
            match end.get(element) {
                Some(&value) => start.insert(*element, value),
                None => start.remove(element),
            };
        }
    }
    start
}

fn element_states(
    deck: &Deck,
    kinematics: Kinematics,
    displacements: &[[f64; 3]],
) -> Result<Vec<ElementState>> {
    deck.model
        .elements
        .iter()
        .map(|element| analysis::element_state(&deck.model, element, kinematics, displacements))
        .collect()
}

/// ccx `qa`: the mean absolute element internal force component (resultsmech.f, results.c).
fn average_force(states: &[ElementState]) -> f64 {
    let (sum, count) = states.iter().fold((0.0, 0), |(sum, count), state| {
        let total: f64 = state.forces.iter().map(|f| f.abs()).sum();
        (sum + total, count + state.forces.len())
    });
    if count == 0 { 0.0 } else { sum / count as f64 }
}

fn max_abs(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |m, v| m.max(v.abs()))
}
