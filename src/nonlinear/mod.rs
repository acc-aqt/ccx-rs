//! The nonlinear static procedure (ccx nonlingeo.c): the step is divided into increments, and
//! each increment is solved by Newton-Raphson iterations on the total Lagrangian element
//! states, checked for equilibrium as ccx checks it (checkconvergence.c).
//!
//! Loads and prescribed displacements go linearly from their values at the end of the previous
//! step to their values at the end of this step (ccx tempload.f without amplitudes).

mod control;

use std::collections::BTreeMap;

use control::{Controls, Convergence, Verdict};

use crate::analysis::{self, StepResult};
use crate::constraints::DofMap;
use crate::elements::{ElementState, Kinematics};
use crate::error::{Error, Result};
use crate::input::Deck;
use crate::model::{Dof, Model, NodeId, Step};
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

/// Solves a nonlinear step, handing every converged increment to `on_increment`. Returns
/// the displacements at the end of the step.
pub fn solve_step(
    deck: &Deck,
    step: &Step,
    start: StepStart<'_>,
    solver: &dyn LinearSolver,
    times: &mut PhaseTimes,
    carry: &mut Carry,
    on_increment: &mut dyn FnMut(Increment) -> Result<()>,
) -> Result<Vec<[f64; 3]>> {
    let model = &deck.model;
    let mut u = start.displacements.to_vec();
    u.resize(model.nodes.len(), [0.0; 3]);
    let ramp = Ramp::new(deck, step, start.previous, &u, &carry.extra_nodes)?;
    let incrementation = step.incrementation;
    let period = step.time_period;
    let mut convergence = Convergence::new(
        Controls::default(),
        incrementation.direct,
        carry.average_force,
    );
    let fail = |increment: usize, message: String| Error::NoConvergence {
        step: start.number,
        increment,
        message,
    };
    // ccx's fraction of the step done (theta) and increment size (dtheta).
    let mut done = 0.0;
    let increment_size = incrementation.initial / period;
    let mut size = increment_size;
    let mut increment = 0;
    let mut velocity: Option<Vec<[f64; 3]>> = None;
    while 1.0 - done > 1e-6 {
        increment += 1;
        if increment > incrementation.max_increments {
            return Err(fail(
                increment,
                format!(
                    "max. # of increments reached (INC={})",
                    incrementation.max_increments
                ),
            ));
        }
        let fraction = done + size;
        let increment_time = size * period;
        let prescribed = ramp.prescribed_at(fraction);
        let external = ramp.external_at(fraction);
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
        // prescribed change only.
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
        let mut iteration = 1;
        loop {
            let (matrix, rhs) = timed(&mut times.assemble, || {
                analysis::assemble_states(model, &dofs, &states, &external)
            })?;
            let correction = analysis::solve(solver, matrix, &rhs, times)?;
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
            match convergence.check(
                iteration,
                max_abs(&residual),
                max_abs(&correction),
                average_force,
            ) {
                Verdict::Continue => iteration += 1,
                Verdict::Converged => {
                    convergence.finish_increment(average_force);
                    break;
                }
                Verdict::Stop(message) => return Err(fail(increment, message.to_string())),
                Verdict::CutBack { reason, factor } => {
                    return Err(fail(
                        increment,
                        format!(
                            "{reason}; ccx would reattempt the increment with size {:e}, \
                             which ccx-rs does not support yet",
                            size * factor * period
                        ),
                    ));
                }
            }
        }

        done += size;
        velocity = Some(
            trial
                .iter()
                .zip(&u)
                .map(|(t, u)| std::array::from_fn(|i| (t[i] - u[i]) / increment_time))
                .collect(),
        );
        u.clone_from(&trial);
        on_increment(Increment {
            number: increment,
            total_time: start.total_time + fraction * period,
            result: analysis::result_from_states(model, &dofs, trial, &states),
        })?;
        // DIRECT keeps the increment size; only the last increment is shortened to end the
        // step (checkconvergence.c).
        size = increment_size;
        if size >= 1.0 - done {
            size = 1.0 - done;
        }
    }
    Ok(u)
}

/// Loads and prescribed displacements over the step: linear from where they were at the end
/// of the previous step (ccx `xforcold`, `xbounold`) to their end values. A DOF prescribed
/// only from this step on starts where ccx spcmatch.f starts it: at its current displacement,
/// or on a transformed node at the value of its extra node (see `Carry::finish_step`).
struct Ramp {
    prescribed_start: BTreeMap<(NodeId, Dof), f64>,
    prescribed_end: BTreeMap<(NodeId, Dof), f64>,
    external_start: Vec<[f64; 3]>,
    external_end: Vec<[f64; 3]>,
}

impl Ramp {
    fn new(
        deck: &Deck,
        step: &Step,
        previous: Option<&Step>,
        displacements: &[[f64; 3]],
        extra_nodes: &BTreeMap<NodeId, [f64; 3]>,
    ) -> Result<Self> {
        let model = &deck.model;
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
        let external_start = match previous {
            Some(previous) => analysis::external_forces(model, previous)?,
            None => vec![[0.0; 3]; model.nodes.len()],
        };
        Ok(Ramp {
            prescribed_start,
            prescribed_end: step.prescribed_displacements.clone(),
            external_start,
            external_end: analysis::external_forces(model, step)?,
        })
    }

    fn prescribed_at(&self, fraction: f64) -> BTreeMap<(NodeId, Dof), f64> {
        self.prescribed_end
            .iter()
            .map(|(&key, &end)| {
                let start = self.prescribed_start[&key];
                (key, start + (end - start) * fraction)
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

    fn external_at(&self, fraction: f64) -> Vec<[f64; 3]> {
        self.external_start
            .iter()
            .zip(&self.external_end)
            .map(|(start, end)| std::array::from_fn(|i| start[i] + (end[i] - start[i]) * fraction))
            .collect()
    }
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
