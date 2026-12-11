//! Nonlinear MPCs (ccx nonlinmpc.f): constraints g(u) = 0 that an iterating step linearises
//! anew at its current displacements, at the start of every increment and in every
//! iteration from the second on. A step that does not iterate takes them as the linear MPCs
//! they are at the input coordinates.

use super::coordinates;
use super::distance::DistMpc;
use super::geometric::{BeamMpc, PlaneMpc, StraightMpc};
use super::knot::KnotMpc;
use super::mean_rotation::{self, Cloud};
use super::rigid::RigidMpc;
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId};

/// Where the nodes are now: their coordinates plus `displacements`.
pub(super) fn positions<const N: usize>(
    model: &Model,
    displacements: &[[f64; 3]],
    nodes: [NodeId; N],
) -> [[f64; 3]; N] {
    let from = coordinates(model, nodes);
    std::array::from_fn(|n| std::array::from_fn(|i| from[n][i] + displacements[nodes[n]][i]))
}

/// The direction after `dof`, cyclically.
pub(super) fn next(dof: Dof) -> Dof {
    dof % 3 + 1
}

/// What makes an MPC of the deck nonlinear, by its kind (ccx `labmpc`), with what the kind
/// keeps from one linearisation to the next.
#[derive(Debug, Clone)]
pub(crate) enum NonlinearMpc {
    /// A node of a rigid body or of a kinematic coupling in one direction (ccx RIGID).
    Rigid(RigidMpc),
    /// Two nodes that keep their distance (ccx BEAM).
    Beam(BeamMpc),
    /// A node on the line through two nodes, in one direction (ccx STRAIGHT).
    Straight(StraightMpc),
    /// A node in the plane of three nodes (ccx PLANE).
    Plane(PlaneMpc),
    /// `*MPC` MEANROT, or a rotation or moment on a structural element. What else there is to
    /// know of it is in the terms of its MPC.
    MeanRotation(Cloud),
    /// An expanded node of a knot in one direction (ccx KNOT).
    Knot(KnotMpc),
    /// Two nodes that come no farther apart than a limit (ccx DIST).
    Dist(DistMpc),
    /// A constraint given by what it is at some displacements, for the tests of what all
    /// kinds share.
    #[cfg(test)]
    Given(fn(&[[f64; 3]]) -> Linearisation),
}

impl NonlinearMpc {
    /// The constraint at `displacements` (by node id). `before` is the MPC as it was
    /// linearised last (at first: as the deck gave it) and where in the step the increment
    /// ends. The error is what the kind cannot follow the displacements in.
    pub(crate) fn linearised(
        &mut self,
        model: &Model,
        displacements: &[[f64; 3]],
        before: Before<'_>,
    ) -> Result<Linearisation, String> {
        match self {
            NonlinearMpc::Rigid(mpc) => Ok(mpc.linearised(model, displacements)),
            NonlinearMpc::Beam(mpc) => mpc.linearised(model, displacements),
            NonlinearMpc::Straight(mpc) => mpc.linearised(model, displacements, before.point),
            NonlinearMpc::Plane(mpc) => Ok(mpc.linearised(model, displacements)),
            NonlinearMpc::MeanRotation(cloud) => {
                mean_rotation::linearised(*cloud, model, displacements, before.terms, before.taken)
            }
            NonlinearMpc::Knot(mpc) => Ok(mpc.linearised(model, displacements)),
            NonlinearMpc::Dist(mpc) => mpc.linearised(model, displacements, before),
            #[cfg(test)]
            NonlinearMpc::Given(linearised) => Ok(linearised(displacements)),
        }
    }

    /// The card that makes an MPC of this kind, with its article, for a message.
    pub(crate) fn card(&self) -> &'static str {
        match self {
            NonlinearMpc::Rigid(_) => "a *RIGID BODY or a *COUPLING with *KINEMATIC",
            NonlinearMpc::Beam(_) => "an *MPC BEAM",
            NonlinearMpc::Straight(_) => "an *MPC STRAIGHT",
            NonlinearMpc::Plane(_) => "an *MPC PLANE",
            NonlinearMpc::MeanRotation(Cloud::Card) => "an *MPC MEANROT",
            NonlinearMpc::MeanRotation(Cloud::Section) => "a rotation or moment",
            NonlinearMpc::Knot(_) => "a knot of shells or beams",
            NonlinearMpc::Dist(_) => "an *MPC DIST",
            #[cfg(test)]
            NonlinearMpc::Given(_) => "a test",
        }
    }

    /// Whether the last linearisation changed what the MPC constrains (ccx `idiscon`): the
    /// increment that starts with it does not continue the one before.
    pub(crate) fn switched(&self) -> bool {
        matches!(self, NonlinearMpc::Dist(mpc) if mpc.switched())
    }

    /// Whether linearising the MPC has ccx make the system anew (nonlinmpc.f sets `icascade`
    /// 1): a knot in a plane does so every time.
    pub(crate) fn restructures(&self) -> bool {
        matches!(self, NonlinearMpc::Knot(mpc) if mpc.stretches_in_plane())
    }

    /// Takes the internal force at the dependent DOF of the MPC after an iteration and the
    /// coefficient there, for a kind that goes by the force of its MPC (ccx `fmpc`).
    pub(crate) fn keep_force(&mut self, internal: f64, coefficient: f64) {
        if let NonlinearMpc::Dist(mpc) = self {
            mpc.keep_force(internal, coefficient);
        }
    }
}

/// Where in its step an iterating step linearises its nonlinear MPCs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepPoint {
    /// The fraction of the step at the end of the increment (ccx `reltime`).
    pub fraction: f64,
    /// Whether this is the first linearisation of the step (ccx `newstep`).
    pub new_step: bool,
    /// Whether this is the linearisation at the start of an attempt of an increment, not
    /// that of an iteration (ccx `iit` ≤ 1).
    pub attempt_start: bool,
}

impl StepPoint {
    /// The end of a step that has been linearised before: nothing of what the step started
    /// with is left.
    pub const END: StepPoint = StepPoint {
        fraction: 1.0,
        new_step: false,
        attempt_start: false,
    };
}

/// What a nonlinear MPC is linearised from, besides the displacements.
#[derive(Clone, Copy)]
pub(crate) struct Before<'a> {
    /// The terms of the MPC, the dependent DOF first; none when the card makes the MPC,
    /// before any step.
    pub terms: &'a [EquationTerm],
    /// Whether a DOF cannot become the dependent one: it is the dependent DOF of an MPC or
    /// has a boundary condition in the step.
    pub taken: &'a dyn Fn(NodeId, Dof) -> bool,
    pub point: StepPoint,
}

/// A nonlinear MPC g(u) = 0 at some displacements ū.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Linearisation {
    /// The derivatives of g by the DOFs it depends on as coefficients, the dependent DOF
    /// first. It may be another DOF than the last time (ccx changedepterm.f).
    pub terms: Vec<EquationTerm>,
    /// g(ū): what the constraint is violated by (ccx: the value of the MPC's extra node).
    pub residual: f64,
}

impl Linearisation {
    /// The linear MPC g(ū) + Σ cᵢ·(uᵢ − ūᵢ) = 0 for the displacements u that follow
    /// `displacements` ū. ccx has the same in increments: the changes of the DOFs satisfy
    /// the MPC with the residual as its inhomogeneous term (resultsini.c, `incrementalmpc`).
    pub(crate) fn equation(self, displacements: &[[f64; 3]]) -> Equation {
        let at_start: f64 = self
            .terms
            .iter()
            .map(|term| term.coefficient * displacements[term.node][term.dof - 1])
            .sum();
        Equation {
            terms: self.terms,
            constant: self.residual - at_start,
        }
    }
}
