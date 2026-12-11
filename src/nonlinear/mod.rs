//! The nonlinear static procedure (ccx nonlingeo.c): the step is divided into increments, and
//! each increment is solved by Newton-Raphson iterations on the element states, checked for
//! equilibrium as ccx checks it (checkconvergence.c). With NLGEOM the element states are total
//! Lagrangian; without it (a deck with a nonlinear material or a contact pair) they are
//! small-strain.
//!
//! A `*VISCO` step is the same procedure with creep acting in the material laws; its
//! increments must also keep the creep strain error of every integration point within
//! `CETOL`. Its loads and prescribed displacements without an amplitude act at their end
//! values from the start of the step (ccx tempload.f ramps them only in a `*STATIC` step).
//!
//! Loads and prescribed displacements go linearly from their values at the end of the previous
//! step to their values at the end of this step, or follow their amplitude (ccx tempload.f).
//! With NLGEOM face pressures follow the deformed faces.
//!
//! Each integration point keeps the values of the last converged increment (committed); a
//! material law is evaluated from them in every iteration, so an attempt that is cut back
//! leaves nothing behind.
//!
//! The nonlinear MPCs of the deck (those of rigid bodies, kinematic couplings and `*MPC`) are
//! linearised at the displacements of the start of every attempt and of every iteration from
//! the second on, each with what it is violated by as its constant (ccx nonlinmpc.f), and
//! the constraint elimination is made anew from them. The displacements of an iteration
//! satisfy the constraints as linearised before it; the convergence check has no term for
//! them. An MPC that changes its dependent DOF keeps it from then on. An `*MPC` DIST is
//! linked or freed at the start of an attempt only, by the force of its MPC after the last
//! iteration; the increment that starts so does not continue the one before.
//!
//! With a contact pair the contact elements join the element states: made at the start of
//! every increment and anew in every iteration from the second on, with ccx's line search on
//! the correction and its convergence rules for surface-to-surface contact: a reattempt
//! iterates on a softened contact until it converges, the first reattempt of an increment
//! keeps its size, and a step that ends with tension in the contact area gets a zero-size
//! increment appended. From the moment a step has a contact element with friction its
//! tangent is not symmetric and is solved as such, as in ccx.

mod control;

use std::collections::BTreeMap;

use control::{ContactChange, Convergence, StepSize, Verdict};

use crate::analysis::{self, Attempt, Iterate, StepResult};
use crate::constraints::{DofMap, Equations, StepPoint};
use crate::contact::{self, Contact, ContactElement, IncrementTime};
use crate::elements::{ElementState, Kinematics, PointState};
use crate::error::{Error, Result};
use crate::expansion::take_mean_displacements;
use crate::input::Deck;
use crate::material::{Response, Time};
use crate::model::{
    AmplitudeValue, ContactFormulation, Dof, ElementId, Model, NodeId, Procedure, Step,
};
use crate::solver::{BlockMatrix, LinearSolver};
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
    /// The integration points at the end of the last nonlinear step, per element in model
    /// order (ccx `sti`, `eme`, `xstate`); `None` before the first one.
    points: Option<Vec<Vec<PointState>>>,
    /// The contact points at the end of the last nonlinear step and their state.
    contact: contact::Committed,
    /// With nonlinear MPCs: the MPCs as the last nonlinear step linearised them last, which
    /// keeps the dependent DOFs they have changed to (ccx keeps its MPCs as they are).
    equations: Option<Equations>,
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
/// Returns the displacements at the end of the step, as the next one starts from them.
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
    let creep = step.procedure == Procedure::Visco;
    let committed_contact = std::mem::take(&mut carry.contact);
    let mut contact = Contact::new(model, step, committed_contact).map(|contact| ContactStep {
        contact,
        count_before: 0,
    });
    let formulation = contact.as_ref().map(|c| c.contact.formulation());
    let (mut convergence, mut sizes) = controls_of(step, carry.average_force, formulation);
    let fail = |increment: usize, message: &str| Error::NoConvergence {
        step: start.number,
        increment,
        message: message.to_string(),
    };
    let kinematics = if step.nonlinear_geometry {
        Kinematics::Large
    } else {
        Kinematics::Small
    };
    // The MPCs as they were linearised last, over attempts, increments and steps.
    let mut mpcs = (deck.equations.has_nonlinear())
        .then(|| carry.equations.take())
        .map(|carried| carried.unwrap_or_else(|| deck.equations.clone()));
    // ccx `xbounini` in the first increment: what the last step left its MPCs violated by.
    let residuals_at_start = mpcs.as_ref().map(|mpcs| mpcs.residuals().to_vec());
    let residuals_at_start = residuals_at_start.unwrap_or_default();
    let mut new_step = true;
    let mut committed = carry.points.take();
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
        // ccx nonlingeo.c: the nonlinear MPCs are linearised at the start of every attempt.
        let mut violation = 0.0;
        let mut discontinuous = false;
        if let Some(mpcs) = &mut mpcs {
            let point = StepPoint {
                fraction,
                new_step,
                attempt_start: true,
            };
            let linearised = mpcs.linearised_at(model, &u, &step_at, point)?;
            let residuals = linearised.equations.residuals().iter();
            let changes = residuals
                .zip(&residuals_at_start)
                .map(|(now, start)| now - start);
            violation = changes.fold(0.0, |largest: f64, change| largest.max(change.abs()));
            discontinuous = linearised.discontinuous;
            *mpcs = linearised.equations;
            new_step = false;
        }
        let dofs = DofMap::new(model, mpcs.as_ref().unwrap_or(&deck.equations), &step_at)?;

        let contact_time = IncrementTime {
            first_step: start.number == 1,
            start: sizes.done,
            end: fraction,
        };
        let reattempt = sizes.cutbacks > 0;
        if let Some(ContactStep { contact, .. }) = &mut contact {
            contact.start_increment(model, &u, contact_time, reattempt)?;
        }
        // ccx prediction.c (`idiscon`): an increment that starts with an MPC linked or freed
        // starts its iterations where the last one ended.
        let continued = velocity.as_deref().filter(|_| !discontinuous);
        let (predicted, prediction) = predicted(&u, continued, increment_time, &dofs);
        convergence.start_attempt(prediction);
        let unknowns = dofs.free_values(&predicted);
        let trial = dofs.displacements(&unknowns, model.nodes.len());
        let dofs = match &mut mpcs {
            Some(mpcs) => held_from(model, mpcs, dofs, &trial, &step_at)?,
            None => dofs,
        };
        // ccx nonlingeo.c (iforbou): in the first increment of a step whose prescribed
        // displacements change, the first iteration is linear, with the internal forces of the
        // prescribed change only: ccx adds them to `f`, which a static step starts at zero, so
        // also in a later step the forces of the previous displacements are left out.
        // ccx evaluates that iteration with `ielas=1`: the elastic response of every law, at
        // the strain of the start of the increment, and takes its tangent times the linear
        // strain of the change as the stress (resultsmech.f, `iperturb(1)=-1`;
        // `Evaluation::linear_from` in the elements).
        // The value ccx keeps on the extra node of a nonlinear MPC is what the MPC is
        // violated by, so that counts as a prescribed displacement that changes: from what
        // the MPC was linearised with last in the step before.
        let prescribed_change = ramp.prescribed_change(fraction).max(violation);
        let linear_start = increment == 1 && prescribed_change > 1e-5;
        let iterate = Iterate {
            kinematics,
            response: Response::Full,
            time: Time {
                step: fraction * period,
                total: total_time,
                increment: increment_time,
            },
            creep,
            linear_from: None,
        };
        let committed_points = committed.as_deref();
        let states = if linear_start {
            linear_states(deck, &u, &trial, &iterate, committed_points)?
        } else {
            element_states(deck, &trial, &iterate, committed_points)?
        };
        let attempt = sizes.cutbacks + 1;
        let equilibrium = Equilibrium {
            deck,
            dofs: &dofs,
            prescribed: &step_at,
            ramp: &ramp,
            solver,
            iterate: &iterate,
            committed: committed_points,
            fraction,
            contact_time,
            reattempt,
            linear_start,
            direct: incrementation.direct,
            line_search: incrementation.controls.line_search,
        };
        let Iterated {
            outcome,
            iterations: iteration,
            mut trial,
            states,
            contact: contact_elements,
            dofs: renewed,
        } = equilibrium.iterate(
            (unknowns, trial, states),
            (mpcs.as_mut(), contact.as_mut()),
            times,
            &mut carry.average_force,
            &mut convergence,
            &mut sizes,
        )?;
        // ccx resultsforc.c: the forces of the MPCs are those of the last iteration, also of
        // an attempt that is cut back. A DOF no MPC has a term for any more stays where the
        // prediction put it (ccx prediction.c continues every DOF).
        if let Some(mpcs) = &mut mpcs {
            (renewed.as_ref().unwrap_or(&dofs)).keep_inactive(&mut trial, &predicted);
            mpcs.keep_forces(&analysis::internal_forces(
                model,
                &states,
                &contact_elements,
            ));
        }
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
                let dofs = renewed.as_ref().unwrap_or(&dofs);
                take_mean_displacements(model, dofs, &mut trial);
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
        if mpcs.is_some() {
            // ccx linearises the nonlinear MPCs of the next increment there (`vold`).
            take_mean_displacements(model, renewed.as_ref().unwrap_or(&dofs), &mut u);
        }
        if let Some(ContactStep { contact, .. }) = &mut contact {
            contact.commit(&contact_elements);
        }
        // ccx nonlingeo.c (jprint): every n-th converged increment and the last one.
        unwritten += 1;
        if unwritten == step.output_frequency || sizes.finished() {
            unwritten = 0;
            on_output(Output::Converged(Increment {
                number: increment,
                total_time,
                result: analysis::result_from_states(
                    model,
                    renewed.as_ref().unwrap_or(&dofs),
                    trial,
                    &states,
                    &contact_elements,
                ),
            }))?;
        }
        if sizes.finished() {
            take_mean_displacements(model, renewed.as_ref().unwrap_or(&dofs), &mut u);
        }
        // The converged points are what the laws start the next increment from.
        committed = Some(states.into_iter().map(|state| state.points).collect());
    }
    carry.points = committed;
    carry.equations = mpcs;
    if let Some(ContactStep { contact, .. }) = contact {
        carry.contact = contact.into_committed();
    }
    Ok(u)
}

/// The contact pair of a step and what ccx's convergence check keeps of it.
struct ContactStep {
    contact: Contact,
    /// The number of contact elements before they were last made anew (ccx `neold`).
    count_before: usize,
}

impl ContactStep {
    /// ccx nonlingeo.c: from the second iteration of an attempt on the contact elements are
    /// made anew at the displacements `trial`; a change of their number beyond the tolerance
    /// keeps the iteration from converging. With node-to-surface contact they are made anew
    /// up to the eighth iteration only, and any change of their number counts.
    fn renew(
        &mut self,
        model: &Model,
        trial: &[[f64; 3]],
        time: IncrementTime,
        iteration: usize,
        reattempt: bool,
    ) -> ContactChange {
        let node_to_surface = self.contact.formulation() == ContactFormulation::NodeToSurface;
        let frozen = node_to_surface && iteration > LAST_NODE_TO_SURFACE_REGENERATION;
        let mut significant = false;
        if iteration > 1 && !frozen {
            self.count_before = self.contact.count();
            self.contact.regenerate(model, trial, time, reattempt);
            let (before, now) = (self.count_before as f64, self.contact.count() as f64);
            significant = if node_to_surface {
                now != before
            } else {
                now < before * (1.0 - CONTACT_COUNT_TOLERANCE)
                    || now > before * (1.0 + CONTACT_COUNT_TOLERANCE)
            };
        }
        ContactChange {
            significant,
            difference: self.contact.count() as i64 - self.count_before as i64,
        }
    }
}

/// ccx nonlingeo.c: with node-to-surface contact the contact elements are made anew up to
/// this iteration of an attempt and kept as they are from then on.
const LAST_NODE_TO_SURFACE_REGENERATION: usize = 8;

/// ccx `delcon`: the relative change of the number of surface-to-surface contact elements
/// up to which an iteration may converge.
const CONTACT_COUNT_TOLERANCE: f64 = 0.001;

/// The convergence check and the increment sizes of a step, from its controls.
/// `average_force` is the one the previous nonlinear step ended with; `contact` is the
/// formulation of the contact pairs of the model, if it has any.
fn controls_of(
    step: &Step,
    average_force: f64,
    contact: Option<ContactFormulation>,
) -> (Convergence, StepSize) {
    let incrementation = step.incrementation;
    let period = step.time_period;
    let controls = incrementation.controls;
    let creep = step.procedure == Procedure::Visco;
    let convergence = Convergence::new(
        controls,
        incrementation.direct,
        average_force,
        creep.then_some(controls.cetol),
        contact,
    );
    let sizes = StepSize::new(
        controls,
        incrementation.direct,
        (
            incrementation.initial / period,
            incrementation.minimum / period,
            incrementation.maximum / period,
        ),
        contact,
    );
    (convergence, sizes)
}

/// The displacements an increment starts its iterations from: those of the last increment
/// `u` continued at its `velocity`, and the largest predicted change of a free dof.
fn predicted(
    u: &[[f64; 3]],
    velocity: Option<&[[f64; 3]]>,
    increment_time: f64,
    dofs: &DofMap,
) -> (Vec<[f64; 3]>, f64) {
    let mut predicted = u.to_vec();
    let mut prediction = 0.0;
    if let Some(velocity) = velocity {
        for (p, v) in predicted.iter_mut().zip(velocity) {
            for (p, v) in p.iter_mut().zip(v) {
                *p += increment_time * v;
            }
        }
        prediction = max_abs(&dofs.free_values(velocity)) * increment_time;
    }
    (predicted, prediction)
}

/// The displacements by node id as ccx keeps them (`v`) after it has found them for the free
/// unknowns of `dofs`: a DOF of an original node that is not an unknown has the mean over the
/// thickness (map3dto1d2d_v.f, after every iteration), and the MPCs see it there.
fn as_ccx_keeps(model: &Model, dofs: &DofMap, displacements: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let mut kept = displacements.to_vec();
    take_mean_displacements(model, dofs, &mut kept);
    kept
}

/// The constraint elimination for the iterations that follow putting `trial` on the
/// constraints of `dofs`. Where linear and nonlinear MPCs depend on each other the
/// nonlinear ones hold the changes from there on ([`Equations::held_from`]).
fn held_from(
    model: &Model,
    mpcs: &mut Equations,
    dofs: DofMap,
    trial: &[[f64; 3]],
    step: &Step,
) -> Result<DofMap> {
    if !mpcs.nonlinear_depend() {
        return Ok(dofs);
    }
    mpcs.held_from(&as_ccx_keeps(model, &dofs, trial));
    DofMap::new(model, mpcs, step)
}

/// The element states of the linear first iteration of a step: the elastic response to the
/// change from `u` to `trial`, at the strain of `u`.
fn linear_states(
    deck: &Deck,
    u: &[[f64; 3]],
    trial: &[[f64; 3]],
    iterate: &Iterate<'_>,
    committed: Option<&[Vec<PointState>]>,
) -> Result<Vec<ElementState>> {
    let change: Vec<[f64; 3]> = trial
        .iter()
        .zip(u)
        .map(|(t, u)| std::array::from_fn(|i| t[i] - u[i]))
        .collect();
    let linear = Iterate {
        kinematics: Kinematics::Small,
        response: Response::Elastic,
        linear_from: Some(u),
        ..*iterate
    };
    element_states(deck, &change, &linear, committed)
}

/// What the equilibrium iterations of one attempt of an increment are run with.
struct Equilibrium<'a> {
    deck: &'a Deck,
    /// The constraint elimination of the start of the attempt.
    dofs: &'a DofMap,
    /// The step with the prescribed displacements of the end of the increment, which the
    /// elimination is made anew from in every iteration with nonlinear MPCs.
    prescribed: &'a Step,
    ramp: &'a Ramp,
    solver: &'a dyn LinearSolver,
    iterate: &'a Iterate<'a>,
    committed: Option<&'a [Vec<PointState>]>,
    /// The fraction of the step at the end of the increment.
    fraction: f64,
    contact_time: IncrementTime,
    /// Whether this is a reattempt of the increment (ccx `icutb` > 0).
    reattempt: bool,
    /// Whether the first iteration is the linear one of a step that changes its prescribed
    /// displacements.
    linear_start: bool,
    /// Whether the step has fixed increments (DIRECT).
    direct: bool,
    /// The smallest and the largest factor of the line search.
    line_search: (f64, f64),
}

/// How the equilibrium iterations of an attempt ended.
struct Iterated {
    outcome: Outcome,
    iterations: usize,
    /// The displacements, the element states and the contact elements of the last iteration.
    trial: Vec<[f64; 3]>,
    states: Vec<ElementState>,
    contact: Vec<ContactElement>,
    /// The constraint elimination of the last iteration, if it is not that of the start of
    /// the attempt.
    dofs: Option<DofMap>,
}

impl Equilibrium<'_> {
    /// Newton-Raphson iterations from the free values, displacements and element states of the
    /// start of the attempt until the convergence check decides. `carried_force` takes the
    /// average element force of the last iteration. `mpcs` are the MPCs of a deck with
    /// nonlinear ones as they were linearised for the start of the attempt; they are left as
    /// the last iteration linearised them.
    fn iterate(
        &self,
        (mut unknowns, mut trial, mut states): (Vec<f64>, Vec<[f64; 3]>, Vec<ElementState>),
        (mut mpcs, mut contact): (Option<&mut Equations>, Option<&mut ContactStep>),
        times: &mut PhaseTimes,
        carried_force: &mut f64,
        convergence: &mut Convergence,
        sizes: &mut StepSize,
    ) -> Result<Iterated> {
        let Equilibrium { deck, iterate, .. } = *self;
        let model = &deck.model;
        let time = self.contact_time;
        let formulation = contact.as_ref().map(|c| c.contact.formulation());
        let surface_to_surface = formulation == Some(ContactFormulation::SurfaceToSurface);
        let contact_at =
            |contact: &Option<&mut ContactStep>, trial: &[[f64; 3]], softening: f64| {
                contact
                    .as_ref()
                    .map(|c| c.contact.elements(model, trial, time, softening))
                    .unwrap_or_default()
            };
        let mut elements;
        let mut renewed: Option<DofMap> = None;
        let mut iteration = 1;
        let outcome = loop {
            let contact_change = contact
                .as_deref_mut()
                .map(|contact| contact.renew(model, &trial, time, iteration, self.reattempt));
            // ccx `kscale`: a reattempt iterates on a softened contact until it converges.
            let softening = convergence.contact_softening();
            elements = contact_at(&contact, &trial, softening);
            if self.linear_start && iteration == 1 {
                // ccx resultsmech.f leaves the contact forces out of the linear iteration;
                // the contact stiffness is in its matrix.
                for element in &mut elements {
                    element.forces.fill(0.0);
                }
            }
            // ccx nonlingeo.c: from the second iteration on the nonlinear MPCs are linearised
            // at the displacements reached. The residual the iteration is solved from still
            // has the internal forces as the last iteration reduced them (ccx `f`).
            let mut internal = None;
            if let (Some(mpcs), true) = (mpcs.as_deref_mut(), iteration > 1) {
                let previous = renewed.as_ref().unwrap_or(self.dofs);
                // ccx `newstep` is over with the first iteration of the step.
                let point = StepPoint {
                    fraction: self.fraction,
                    new_step: false,
                    attempt_start: false,
                };
                let at = as_ccx_keeps(model, previous, &trial);
                let linearised = mpcs.linearised_at(model, &at, self.prescribed, point)?;
                *mpcs = linearised.equations;
                let mut dofs = DofMap::new(model, mpcs, self.prescribed)?;
                if dofs.same_unknowns(previous)
                    && !mpcs.nonlinear_depend()
                    && !linearised.restructured
                {
                    let unloaded = vec![[0.0; 3]; model.nodes.len()];
                    let reduced =
                        analysis::residual(model, previous, &states, &elements, &unloaded);
                    internal = Some(reduced);
                } else {
                    // A dependent DOF has changed, linear MPCs and nonlinear ones depend on
                    // each other, or an MPC asks for it (ccx `icascade` 1 and 2,
                    // remastruct.c): ccx puts
                    // the displacements on the constraints as they are linearised now and
                    // takes the internal forces there.
                    unknowns = dofs.free_values(&trial);
                    trial = dofs.displacements(&unknowns, model.nodes.len());
                    dofs = held_from(model, mpcs, dofs, &trial, self.prescribed)?;
                    states = timed(&mut times.recovery, || {
                        element_states(deck, &trial, iterate, self.committed)
                    })?;
                }
                renewed = Some(dofs);
            }
            let dofs = renewed.as_ref().unwrap_or(self.dofs);
            // ccx e_c3d.f: under NLGEOM pressures act on the geometry the tangent is assembled
            // at, so they lag one iteration and add no load stiffness; on the reference
            // geometry in the linear first iteration and without NLGEOM.
            let follows =
                iterate.kinematics == Kinematics::Large && !(self.linear_start && iteration == 1);
            let geometry = follows.then_some(trial.as_slice());
            let external = self.ramp.external_at(model, self.fraction, geometry);
            // ccx nonlingeo.c (`nasym`): friction makes the tangent unsymmetric.
            let unsymmetric = contact.as_ref().is_some_and(|c| c.contact.unsymmetric());
            let forces = Forces {
                states: &states,
                contact: &elements,
                external: &external,
                internal: internal.as_deref(),
            };
            let (mut correction, rhs) = if unsymmetric {
                let solve = analysis::solve_unsymmetric;
                self.correction(dofs, forces, solve, times)?
            } else {
                let solve = analysis::solve_tangent;
                self.correction(dofs, forces, solve, times)?
            };
            let at = |unknowns: &[f64], times: &mut PhaseTimes| -> Result<_> {
                let trial = dofs.displacements(unknowns, model.nodes.len());
                let states = timed(&mut times.recovery, || {
                    element_states(deck, &trial, iterate, self.committed)
                })?;
                let elements = contact_at(&contact, &trial, softening);
                let residual = analysis::residual(model, dofs, &states, &elements, &external);
                Ok((trial, states, elements, residual))
            };
            let corrected = |correction: &[f64]| -> Vec<f64> {
                let corrected = unknowns.iter().zip(correction);
                corrected.map(|(x, dx)| x + dx).collect()
            };
            // ccx nonlingeo.c: the line search of static surface-to-surface contact, not in
            // the first iteration: the correction is scaled to where the residual along it,
            // taken as linear between its start and its end, vanishes. ccx takes the largest
            // correction over both the whole and the scaled one (resultsini.c is run on each).
            let mut largest_correction = max_abs(&correction);
            if iteration != 1
                && surface_to_surface
                && contact.as_ref().is_some_and(|c| c.contact.count() > 0)
            {
                let (.., full_residual) = at(&corrected(&correction), times)?;
                let along = |residual: &[f64]| -> f64 {
                    correction.iter().zip(residual).map(|(c, r)| c * r).sum()
                };
                let factor =
                    line_search_factor(along(&rhs), along(&full_residual), self.line_search);
                for dx in &mut correction {
                    *dx *= factor;
                }
                largest_correction = largest_correction.max(max_abs(&correction));
            }
            unknowns = corrected(&correction);
            let residual;
            (trial, states, elements, residual) = at(&unknowns, times)?;
            let average_force = average_force(&states, &elements);
            *carried_force = average_force;
            let verdict = convergence.check(
                iteration,
                max_abs(&residual),
                largest_correction,
                average_force,
                creep_error(&states),
                contact_change,
            );
            let verdict = law_cut_back(verdict, &states, self.direct);
            let failed = |message| Outcome::Failed(message, residual);
            match verdict {
                Verdict::Continue => iteration += 1,
                Verdict::Converged => {
                    convergence.finish_increment(average_force);
                    if let Err(message) = sizes.converged(iteration) {
                        break failed(message);
                    }
                    // ccx looks for tension in the contact area only with surface-to-surface
                    // contact, and only where no pair is tied.
                    if surface_to_surface && contact.as_ref().is_some_and(|c| !c.contact.tied()) {
                        sizes.end_contact_increment(contact::pressure_ratio(&elements));
                    }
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
        Ok(Iterated {
            outcome,
            iterations: iteration,
            trial,
            states,
            contact: elements,
            dofs: renewed,
        })
    }
}

/// What the correction of an iteration is solved from.
#[derive(Clone, Copy)]
struct Forces<'a> {
    states: &'a [ElementState],
    contact: &'a [ContactElement],
    external: &'a [[f64; 3]],
    /// The reduced internal forces, negative, where they are not those of `states` and
    /// `contact` reduced with the constraint elimination of the iteration.
    internal: Option<&'a [f64]>,
}

/// How a tangent assembled as a matrix `M` is solved.
type Solve<M> = fn(&dyn LinearSolver, M, &[f64], &mut PhaseTimes) -> Result<Vec<f64>>;

impl Equilibrium<'_> {
    /// The correction of an iteration and the residual it is solved from, with the tangent
    /// assembled as the matrix `solve` takes.
    fn correction<M: BlockMatrix>(
        &self,
        dofs: &DofMap,
        forces: Forces<'_>,
        solve: Solve<M>,
        times: &mut PhaseTimes,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let Forces {
            states,
            contact,
            external,
            internal,
        } = forces;
        let (matrix, mut rhs) = timed(&mut times.assemble, || {
            analysis::assemble_states(&self.deck.model, dofs, states, contact, external)
        })?;
        if let Some(internal) = internal {
            rhs = analysis::reduced(dofs, external);
            for (r, f) in rhs.iter_mut().zip(internal) {
                *r += f;
            }
        }
        Ok((solve(self.solver, matrix, &rhs, times)?, rhs))
    }
}

/// ccx nonlingeo.c: the factor of the line search from the work of the residual along the
/// correction before it (`before`) and after the whole of it (`after`), within its `limits`.
fn line_search_factor(before: f64, after: f64, limits: (f64, f64)) -> f64 {
    let (smallest, largest) = limits;
    if (before - after).abs() < 1e-30 {
        return 1.0;
    }
    let factor = before / (before - after);
    // Not `clamp`: a deck may give a smallest factor above the largest, which ccx takes as
    // it is.
    if factor > largest {
        largest
    } else if factor < smallest {
        smallest
    } else {
        factor
    }
}

/// ccx checkconvergence.c: unless the iteration converged or stopped the run, a law that asks
/// for a smaller increment (`pnewdt`) has the increment cut back at once by its factor, in
/// place of what the equilibrium check decided; with DIRECT the run stops.
fn law_cut_back(verdict: Verdict, states: &[ElementState], direct: bool) -> Verdict {
    let requested = states
        .iter()
        .filter_map(|state| state.cut_back)
        .reduce(f64::min);
    match requested {
        Some(_) if matches!(verdict, Verdict::Converged | Verdict::Stop(_)) => verdict,
        Some(_) if direct => {
            Verdict::Stop("a material law asked for a smaller increment in a DIRECT step")
        }
        Some(factor) => Verdict::CutBack {
            reason: "requested by a material law",
            factor,
        },
        None => verdict,
    }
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
/// `xforcold`, `xbounold`) to their end values, or in a `*VISCO` step are at their end values
/// throughout; a DOF prescribed only from this step on starts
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
    /// `*VISCO`: what has no amplitude is at its end value from the start of the step.
    stepped: bool,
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
            stepped: step.procedure == Procedure::Visco,
        })
    }

    /// How far what has no amplitude is from its start to its end value at `fraction` of the
    /// step.
    fn ramped(&self, fraction: f64) -> f64 {
        if self.stepped { 1.0 } else { fraction }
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
                        start + (end - start) * self.ramped(fraction)
                    }
                };
                (key, value)
            })
            .collect()
    }

    /// The largest change of a prescribed displacement from the end of the previous step.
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
        let ramped = self.ramped(fraction);
        let mut forces: Vec<[f64; 3]> = self
            .external_start
            .iter()
            .zip(&self.external_end)
            .map(|(start, end)| std::array::from_fn(|i| start[i] + (end[i] - start[i]) * ramped))
            .collect();
        let (step_time, total_time) = self.times(fraction);
        for (&key, load) in &self.load_amplitudes {
            let value = load.at(step_time, total_time);
            analysis::add_concentrated_load(model, &mut forces, key, value);
        }
        for (&key, &(start, end)) in &self.pressure_ramps {
            let value = start + (end - start) * ramped;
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

/// The state of every element at `displacements`, from its points at the start of the
/// increment (`committed`, per element in model order; `None`: undeformed).
///
/// The elements are evaluated by increasing number, as ccx does on one thread, and each is
/// handed the law tangent of the last point of the element before it if that has the same
/// material: what a point whose law asks for a cutback goes on with (resultsmech.f). The
/// first element gets none: ccx has there what an earlier evaluation left in memory.
fn element_states(
    deck: &Deck,
    displacements: &[[f64; 3]],
    iterate: &Iterate<'_>,
    committed: Option<&[Vec<PointState>]>,
) -> Result<Vec<ElementState>> {
    let model = &deck.model;
    let mut by_number: Vec<usize> = (0..model.elements.len()).collect();
    by_number.sort_by_key(|&index| model.elements[index].id);
    let mut states: Vec<Option<ElementState>> = model.elements.iter().map(|_| None).collect();
    let mut before: Option<usize> = None;
    for index in by_number {
        let element = &model.elements[index];
        let previous_tangent = before
            .filter(|&before| {
                let last = model.materials_of(&model.elements[before]);
                last.last() == model.materials_of(element).first()
            })
            .and_then(|before| states[before].as_ref()?.law_tangent.as_ref());
        let points = committed.map(|points| points[index].as_slice());
        let state = analysis::element_state(
            model,
            element,
            displacements,
            iterate,
            points,
            previous_tangent,
        )?;
        states[index] = Some(state);
        before = Some(index);
    }
    Ok(states.into_iter().flatten().collect())
}

/// ccx `qa[3]` (`depvisc`): the largest creep strain error of an integration point.
fn creep_error(states: &[ElementState]) -> f64 {
    states
        .iter()
        .map(|state| state.creep_error)
        .fold(0.0, f64::max)
}

/// ccx `qa`: the mean absolute internal force component of the elements, contact elements
/// included (resultsmech.f, results.c).
fn average_force(states: &[ElementState], contact: &[ContactElement]) -> f64 {
    let forces = states.iter().map(|state| &state.forces);
    let forces = forces.chain(contact.iter().map(|element| &element.forces));
    let (sum, count) = forces.fold((0.0, 0), |(sum, count), forces| {
        let total: f64 = forces.iter().map(|f| f.abs()).sum();
        (sum + total, count + forces.len())
    });
    if count == 0 { 0.0 } else { sum / count as f64 }
}

fn max_abs(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |m, v| m.max(v.abs()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elements::ElementStiffness;

    #[test]
    fn the_line_search_factor_stays_within_the_limits_of_the_controls() {
        // The residual along the correction falls from 1 to -1: it vanishes halfway.
        assert_eq!(line_search_factor(1.0, -1.0, (0.25, 1.01)), 0.5);
        assert_eq!(line_search_factor(1.0, -9.0, (0.25, 1.01)), 0.25);
        assert_eq!(line_search_factor(1.0, 0.5, (0.25, 1.01)), 1.01);
        // changefric and fricloop: both limits 1.
        assert_eq!(line_search_factor(1.0, -1.0, (1.0, 1.0)), 1.0);
        assert_eq!(line_search_factor(1.0, 0.5, (1.0, 1.0)), 1.0);
    }

    fn state(cut_back: Option<f64>) -> ElementState {
        ElementState {
            forces: Vec::new(),
            tangent: ElementStiffness {
                size: 0,
                values: Vec::new(),
            },
            points: Vec::new(),
            cut_back,
            creep_error: 0.0,
            law_tangent: None,
        }
    }

    #[test]
    fn a_law_asking_for_a_cutback_cuts_an_unconverged_iteration_back_by_the_smallest_factor() {
        let states = [state(None), state(Some(0.25)), state(Some(0.1))];
        let verdict = law_cut_back(Verdict::Continue, &states, false);
        assert!(matches!(verdict, Verdict::CutBack { factor, .. } if factor == 0.1));
        let diverged = Verdict::CutBack {
            reason: "divergence",
            factor: 0.5,
        };
        let verdict = law_cut_back(diverged, &states, false);
        assert!(matches!(verdict, Verdict::CutBack { factor, .. } if factor == 0.1));
    }

    #[test]
    fn a_law_asking_for_a_cutback_stops_a_direct_step() {
        let verdict = law_cut_back(Verdict::Continue, &[state(Some(0.25))], true);
        assert!(matches!(verdict, Verdict::Stop(_)));
    }

    #[test]
    fn a_cutback_request_changes_nothing_once_the_iteration_converged_or_stopped() {
        let states = [state(Some(0.25))];
        for verdict in [
            Verdict::Converged,
            Verdict::Stop("too many iterations needed"),
        ] {
            assert_eq!(law_cut_back(verdict.clone(), &states, false), verdict);
        }
        assert_eq!(
            law_cut_back(Verdict::Continue, &[state(None)], false),
            Verdict::Continue
        );
    }
}
