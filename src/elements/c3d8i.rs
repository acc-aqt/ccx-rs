//! C3D8I: the trilinear hexahedron of C3D8 with three incompatible modes (ccx shape8hu.f,
//! e_c3d.f). Each mode has a node after the eight corners, whose displacement is the mode's
//! amplitude. Integration rule, faces and extrapolation are those of C3D8.

use super::c3d8::{self, Hex8};
use super::isoparametric::{self, Shape};
use super::{BodyForce, ElementState, ElementStiffness, Evaluation};
use crate::material::ElasticityMatrix;

const CORNERS: usize = c3d8::NODES;
const MODES: usize = 3;

struct Hex8Incompatible;

impl Shape for Hex8Incompatible {
    /// Zero for the modes, as in ccx: they take no body force and move no point.
    fn values(&self, point: [f64; 3]) -> Vec<f64> {
        let mut values = Hex8.values(point);
        values.resize(CORNERS + MODES, 0.0);
        values
    }

    /// The modes are `1 - xi^2`, `1 - eta^2` and `1 - zeta^2`.
    fn derivatives(&self, point: [f64; 3]) -> Vec<[f64; 3]> {
        let mut derivatives = Hex8.derivatives(point);
        derivatives.extend((0..MODES).map(|mode| {
            let mut row = [0.0; 3];
            row[mode] = -2.0 * point[mode];
            row
        }));
        derivatives
    }

    /// The Jacobian is that of the corners. The modes take it at the centre of the element,
    /// scaled by the determinant there over the one at the point: their derivatives then
    /// integrate to zero over any element, so that it passes the patch test.
    fn global_derivatives(
        &self,
        coords: &[[f64; 3]],
        point: [f64; 3],
    ) -> Result<(Vec<[f64; 3]>, f64), String> {
        let corners = &coords[..CORNERS];
        let (mut dn, det) = Hex8.global_derivatives(corners, point)?;
        let mut at_centre = Hex8.derivatives([0.0; 3]);
        at_centre.extend_from_slice(&self.derivatives(point)[CORNERS..]);
        let (scaled, _) = isoparametric::det_scaled_derivatives(corners, &at_centre);
        dn.extend(scaled[CORNERS..].iter().map(|g| g.map(|g| g / det)));
        Ok((dn, det))
    }
}

pub fn stiffness(coords: &[[f64; 3]], d: &ElasticityMatrix) -> Result<ElementStiffness, String> {
    isoparametric::stiffness(&Hex8Incompatible, &c3d8::integration_points(), coords, d)
}

pub fn element_state(
    evaluation: &Evaluation<'_>,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<ElementState, String> {
    let rule = c3d8::integration_points();
    isoparametric::element_state(&Hex8Incompatible, &rule, evaluation, coords, u)
}

pub fn body_forces(coords: &[[f64; 3]], force: &BodyForce) -> Result<Vec<f64>, String> {
    isoparametric::body_forces(
        &Hex8Incompatible,
        &c3d8::integration_points(),
        coords,
        force,
    )
}
