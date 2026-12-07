//! The material law interface: what an integration point hands to its law and what the law
//! returns (the argument list of ccx mechmodel.f and umat_main.f).
//!
//! Tensors are 6-vectors in global axes, order xx, yy, zz, xy, xz, yz. Strains carry
//! engineering shear (ccx's `emec` holds tensor shear: half of these), and the tangent is the
//! 6x6 matrix for engineering shear (ccx's `stiff(21)` holds its tensor components).

use super::{Axes, ElasticityMatrix};

/// The kinematics of an evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kinematics {
    /// Linear strain and the linear stiffness (ccx without NLGEOM, `iperturb(2)=0`, and ccx's
    /// linear first iteration of an increment whose prescribed displacements change).
    Small,
    /// Total Lagrangian (ccx NLGEOM, `iperturb(2)=1`): Green-Lagrange strain, second
    /// Piola-Kirchhoff stress.
    Large,
}

/// Which response the procedure asks of a law (ccx `ielas`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Response {
    /// The law's stress and consistent tangent, and its new state.
    Full,
    /// The elastic stress and tangent, with the state left as committed (ccx `ielas=1`): the
    /// linear first iteration of an increment whose prescribed displacements change. The
    /// strain is then the one of the start of the increment and the deformation gradient the
    /// one of its end (ccx calctotstrain.f), and only the tangent is used: the stress of the
    /// iteration is the tangent times the linear strain of the displacement change, unless
    /// the law [undoes NLGEOM](MaterialLaw::undoes_nlgeom).
    Elastic,
}

/// The times of an evaluation.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Time {
    /// Step time at the end of the increment (ccx `time`).
    pub step: f64,
    /// Total time at the end of the increment (ccx `ttime + time`).
    pub total: f64,
    /// Size of the increment (ccx `dtime`).
    pub increment: f64,
}

/// An integration point at the start of the increment: the values of the last converged
/// increment (ccx `emeini`, `stiini`, `xikl`, `xstateini`). Zero strain and stress, the unit
/// deformation gradient and zero state before the first increment.
#[derive(Debug, Clone, Copy)]
#[allow(
    dead_code,
    reason = "the laws of epic D (spec #123) read these; `allow` and not `expect`, so that \
              tickets built in parallel merge whichever uses the last one"
)]
pub struct Committed<'a> {
    /// Mechanical strain, engineering shear.
    pub strain: [f64; 6],
    /// The stress the law returned.
    pub stress: [f64; 6],
    pub deformation_gradient: [[f64; 3]; 3],
    pub state: &'a [f64],
}

impl Committed<'static> {
    /// The undeformed, stress-free point of a law without state variables.
    pub const VIRGIN: Self = Committed {
        strain: [0.0; 6],
        stress: [0.0; 6],
        deformation_gradient: IDENTITY,
        state: &[],
    };
}

pub const IDENTITY: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// What a law receives at an integration point.
#[derive(Debug, Clone, Copy)]
#[allow(
    dead_code,
    reason = "the laws of epic D (spec #123) read these; `allow` and not `expect`, so that \
              tickets built in parallel merge whichever uses the last one"
)]
pub struct LawInput<'a> {
    /// Mechanical strain at the end of the increment (ccx `emec`), engineering shear: the
    /// Green-Lagrange strain under [`Kinematics::Large`], the linear strain otherwise.
    pub strain: [f64; 6],
    /// Deformation gradient at the end of the increment (ccx `xkl`), `F[i][j] = dx_i/dX_j`,
    /// under both kinematics.
    pub deformation_gradient: [[f64; 3]; 3],
    pub committed: Committed<'a>,
    pub time: Time,
    /// The material axes at the point (columns in global coordinates), if the element has an
    /// `*ORIENTATION`. Strain, stress and tangent are in global axes: a law with directions
    /// rotates them itself, as ccx's routines do.
    pub orientation: Option<&'a Axes>,
    /// Whether the returned stress is used as second Piola-Kirchhoff stress of a
    /// Green-Lagrange strain (ccx `iperturb(2)`).
    pub kinematics: Kinematics,
    pub response: Response,
    /// Whether creep acts in the step: it is a `*VISCO` step (ccx `nmethod /= 1`). In a
    /// `*STATIC` step a law leaves its creep out.
    pub creep: bool,
}

/// Stress and tangent `dS/dE` of a material at an integration point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MaterialResponse {
    pub stress: [f64; 6],
    pub tangent: ElasticityMatrix,
}

/// A law that cannot give a response.
#[derive(Debug, Clone, PartialEq)]
#[allow(
    dead_code,
    reason = "the laws of epic D (spec #123) read these; `allow` and not `expect`, so that \
              tickets built in parallel merge whichever uses the last one"
)]
pub enum LawFailure {
    /// The increment is to be retried with `factor` times its size (ccx `pnewdt`; every ccx
    /// law that asks uses 0.25). With `*STATIC, DIRECT` the run stops instead. Until the
    /// procedure acts on the request the point contributes `response`: ccx's laws return
    /// early and leave the stress and tangent as they are at that moment (a law gives its
    /// elastic trial stress and tangent; the element takes the tangent of its point before
    /// in place of this one, as ccx is left with that).
    CutBack {
        factor: f64,
        response: Box<MaterialResponse>,
    },
    /// The run stops with this message (ccx `call exit(201)` inside a law).
    Stop(String),
}

/// A material law (ccx mechmodel.f): stress and tangent of an integration point from its
/// deformation, its committed values and the time.
pub trait MaterialLaw {
    /// The number of state variables the law keeps per integration point (ccx `nstate_`).
    fn state_variables(&self) -> usize {
        0
    }

    /// `state` holds the committed state on entry and the state at the end of the increment
    /// on return (ccx `xstate`); its length is [`MaterialLaw::state_variables`]. A law is free
    /// of other effects: it is evaluated again from the same committed values in every
    /// iteration and after a cutback.
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure>;

    /// The strain the point reports and keeps as committed (ccx `eloc`), engineering shear:
    /// the strain it was handed, unless the law works with another strain measure and ccx's
    /// routine overwrites it.
    fn reported_strain(&self, input: &LawInput<'_>) -> [f64; 6] {
        input.strain
    }

    /// What the point adds to the creep criterion of a `*VISCO` step (ccx `depvisc`, compared
    /// with `CETOL`): the difference between the creep strain of the increment and the one
    /// the creep rate at its start would have given. `state` is the state the evaluation of
    /// `input` returned.
    fn creep_error(&self, _input: &LawInput<'_>, _state: &[f64]) -> f64 {
        0.0
    }

    /// Whether the law takes the rotation out of the deformation itself (ccx `nlgeom_undo`):
    /// the linear first iteration then keeps the stress the law returned, where it otherwise
    /// takes the tangent times the linear strain of the displacement change.
    fn undoes_nlgeom(&self) -> bool {
        false
    }

    /// The modulus of C3D8R hourglass control from the tangent the law returned (ccx
    /// `stiff(1)` in hgforce.f and hgstiffness.f): its first component.
    fn hourglass_modulus(&self, tangent: &ElasticityMatrix) -> f64 {
        tangent[0][0]
    }
}
