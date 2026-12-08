//! Nonlinear MPCs (ccx nonlinmpc.f): constraints g(u) = 0 that an iterating step linearises
//! anew at its current displacements, at the start of every increment and in every
//! iteration from the second on. A step that does not iterate takes them as the linear MPCs
//! they are at the input coordinates.

use super::rigid::RigidMpc;
use crate::model::{Equation, EquationTerm, Model};

/// What makes an MPC of the deck nonlinear, by its kind (ccx `labmpc`).
#[derive(Debug, Clone, Copy)]
pub(crate) enum NonlinearMpc {
    /// A node of a rigid body or of a kinematic coupling in one direction (ccx RIGID).
    Rigid(RigidMpc),
    /// A constraint given by what it is at some displacements, for the tests of what all
    /// kinds share.
    #[cfg(test)]
    Given(fn(&[[f64; 3]]) -> Linearisation),
}

impl NonlinearMpc {
    /// The constraint at `displacements` (by node id).
    pub(crate) fn linearised(&self, model: &Model, displacements: &[[f64; 3]]) -> Linearisation {
        match self {
            NonlinearMpc::Rigid(mpc) => mpc.linearised(model, displacements),
            #[cfg(test)]
            NonlinearMpc::Given(linearised) => linearised(displacements),
        }
    }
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
