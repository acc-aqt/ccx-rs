//! Element kernels. Each element type provides, in global coordinates with DOFs ordered
//! node-major (u1x, u1y, u1z, u2x, ...): its stiffness matrix, its internal forces, tangent and
//! integration-point states (ccx order) at given displacements, the extrapolation of
//! integration-point values to the nodes, and the consistent nodal forces of a face pressure
//! and of a body force.

mod beam;
mod c3d15;
mod c3d20;
mod c3d6;
mod c3d8;
mod c3d8i;
mod c3d8r;
pub mod composite;
mod face;
mod isoparametric;
mod spec;
mod structural;
#[cfg(test)]
mod tests;
mod tet;

pub use beam::{SectionPoints, cross_section_points};
use c3d20::Integration;
pub use face::{Face, FaceSample, FaceShape, QUAD_GAUSS_2X2, QUAD4_CORNERS, sample as face_sample};
pub use spec::{COUPLING_ELEMENT_LABEL, ElementType, ErrorHeuristic, supported_element_labels};
pub use structural::{Family, StructuralSpec};

pub use crate::material::Kinematics;
use crate::material::{Axes, ElasticityMatrix, MaterialLaw, Response, Time, dot};
use crate::model::RotationAxis;
use tet::Tet;

/// Dense row-major element stiffness of size `3 * nodes`. The nodes of a kernel are those of
/// the deck's element and then its mode nodes (`ElementSpec::mode_nodes`).
pub struct ElementStiffness {
    pub size: usize,
    pub values: Vec<f64>,
}

impl ElementStiffness {
    pub fn get(&self, row: usize, col: usize) -> f64 {
        self.values[row * self.size + col]
    }

    #[cfg(test)]
    pub fn times(&self, u: &[f64]) -> Vec<f64> {
        (0..self.size)
            .map(|r| (0..self.size).map(|c| self.get(r, c) * u[c]).sum())
            .collect()
    }
}

/// Fails with `Err(message)` on a degenerate (non-positive Jacobian) element.
/// `hourglass_modulus` (ccx `stiff(1)`) scales C3D8R hourglass control; other types ignore it.
pub fn stiffness(
    kind: ElementType,
    coords: &[[f64; 3]],
    d: &ElasticityMatrix,
    hourglass_modulus: f64,
) -> std::result::Result<ElementStiffness, String> {
    match kind {
        ElementType::C3D8 => c3d8::stiffness(coords, d),
        ElementType::C3D8I => c3d8i::stiffness(coords, d),
        ElementType::C3D8R => c3d8r::stiffness(coords, d, hourglass_modulus),
        ElementType::C3D4 => tet::stiffness(Tet::Linear, coords, d),
        ElementType::C3D10 => tet::stiffness(Tet::Quadratic, coords, d),
        ElementType::C3D6 => c3d6::stiffness(coords, d),
        ElementType::C3D15 => c3d15::stiffness(coords, d),
        ElementType::C3D20 => c3d20::stiffness(Integration::Full, coords, d),
        ElementType::C3D20R => c3d20::stiffness(Integration::Reduced, coords, d),
        ElementType::C3D20RBeam(section) => c3d20::stiffness(Integration::Beam(section), coords, d),
    }
}

/// An integration point at given displacements: its strain (engineering shear), the stress the
/// material law returns for it and the Cauchy stress, global axes, order xx, yy, zz, xy, xz,
/// yz, with the deformation gradient and the law's state variables. Under large deformation:
/// Green-Lagrange strain and second Piola-Kirchhoff stress; under small deformation: linear
/// strain, and the Cauchy stress equals the stress. The point of a converged increment is what
/// the law is handed as committed in the next one.
#[derive(Debug, Clone)]
pub struct PointState {
    pub strain: [f64; 6],
    pub stress: [f64; 6],
    pub cauchy: [f64; 6],
    pub deformation_gradient: [[f64; 3]; 3],
    /// The law's state variables (ccx `xstate`); empty for a law without state.
    pub state: Vec<f64>,
    /// The mechanical strain the law left (ccx `eme`), engineering shear: `strain` for every
    /// law but one that reports another strain than it works with.
    pub mechanical_strain: [f64; 6],
    /// The internal energy per reference volume (ccx `ener`): the work of the stress on the
    /// mechanical strain, summed over the increments by the trapezoidal rule.
    pub energy: f64,
    /// The reference volume the point stands for: its weight times the Jacobian determinant.
    pub volume: f64,
}

/// An element at given displacements: internal forces (node-major), symmetric tangent
/// (material part, the initial-stress part under large deformation, hourglass control for
/// C3D8R) and the state of each integration point in ccx order.
pub struct ElementState {
    pub forces: Vec<f64>,
    pub tangent: ElementStiffness,
    pub points: Vec<PointState>,
    /// The smallest factor by which a law of the element asks to cut the increment back (ccx
    /// `pnewdt`). The forces, the tangent and the points are then of no use.
    pub cut_back: Option<f64>,
    /// The largest contribution of a point to the creep criterion of a `*VISCO` step (ccx
    /// `depvisc`); zero without creep.
    pub creep_error: f64,
    /// The tangent the law gave at the last point: what ccx goes on with at a point whose
    /// law asks for a cutback (see [`Evaluation::previous_tangent`]).
    pub law_tangent: Option<ElasticityMatrix>,
}

/// How an element is evaluated: its law and what the procedure hands to every integration
/// point.
#[derive(Clone, Copy)]
pub struct Evaluation<'a> {
    pub law: &'a dyn MaterialLaw,
    pub kinematics: Kinematics,
    pub response: Response,
    pub time: Time,
    /// Whether creep acts in the step (see `LawInput::creep`).
    pub creep: bool,
    /// The material axes of the element's `*ORIENTATION`.
    pub orientation: Option<&'a Axes>,
    /// The element's points at the start of the increment, in ccx order; `None` before the
    /// first increment (undeformed, stress-free, zero state).
    pub committed: Option<&'a [PointState]>,
    /// In ccx's linear first iteration of an increment (resultsmech.f, `iperturb(1)=-1`):
    /// the element's node-major displacements at the start of the increment. The element is
    /// then evaluated at the change of the displacements, with [`Kinematics::Small`]; each
    /// law is evaluated at the Green-Lagrange strain of the start, and its stress is replaced
    /// by its tangent times the linear strain of the change.
    pub linear_from: Option<&'a [f64]>,
    /// The law tangent of the point ccx evaluated before the first point of this element:
    /// the last point of the element with the next smaller number, when the procedure
    /// evaluates all elements. ccx's laws return without a tangent when they ask for a
    /// cutback, and resultsmech.f goes on with the one left from the point before.
    pub previous_tangent: Option<&'a ElasticityMatrix>,
}

impl<'a> Evaluation<'a> {
    /// The full response of `law` from the undeformed state, at time zero and without an
    /// orientation: all a law without state, directions or time dependence needs.
    #[cfg(test)]
    pub fn new(law: &'a dyn MaterialLaw, kinematics: Kinematics) -> Self {
        Evaluation {
            law,
            kinematics,
            response: Response::Full,
            time: Time::default(),
            creep: false,
            orientation: None,
            committed: None,
            linear_from: None,
            previous_tangent: None,
        }
    }
}

/// Internal forces and tangent at the node-major displacements `u` from the reference
/// coordinates `coords`; the law of `evaluation` gives the stress and its tangent. At `u = 0`
/// both kinematics give `stiffness` with the law's tangent; with `Small` the forces of a
/// linear law are that stiffness times `u`. The hourglass control of C3D8R is scaled by the
/// law's hourglass modulus. Fails with `Err(message)` on a degenerate element or when the law
/// stops the run.
pub fn element_state(
    kind: ElementType,
    coords: &[[f64; 3]],
    u: &[f64],
    evaluation: &Evaluation<'_>,
) -> std::result::Result<ElementState, String> {
    match kind {
        ElementType::C3D8 => c3d8::element_state(evaluation, coords, u),
        ElementType::C3D8I => c3d8i::element_state(evaluation, coords, u),
        ElementType::C3D8R => c3d8r::element_state(evaluation, coords, u),
        ElementType::C3D4 => tet::element_state(Tet::Linear, evaluation, coords, u),
        ElementType::C3D10 => tet::element_state(Tet::Quadratic, evaluation, coords, u),
        ElementType::C3D6 => c3d6::element_state(evaluation, coords, u),
        ElementType::C3D15 => c3d15::element_state(evaluation, coords, u),
        ElementType::C3D20 => c3d20::element_state(Integration::Full, evaluation, coords, u),
        ElementType::C3D20R => c3d20::element_state(Integration::Reduced, evaluation, coords, u),
        ElementType::C3D20RBeam(section) => {
            c3d20::element_state(Integration::Beam(section), evaluation, coords, u)
        }
    }
}

/// Consistent nodal forces (node-major, `3 * nodes`) of a uniform `pressure` on `face`
/// (1-based ccx face number, checked against the type's faces by the reader).
/// Positive pressure pushes into the element; the face is where `coords` puts it (reference
/// or current geometry).
pub fn pressure_forces(
    kind: ElementType,
    coords: &[[f64; 3]],
    face: usize,
    pressure: f64,
) -> Vec<f64> {
    let face = &kind.spec().faces[face - 1];
    match kind {
        ElementType::C3D8 | ElementType::C3D8I => c3d8::pressure_forces(coords, face, pressure),
        ElementType::C3D8R => c3d8r::pressure_forces(coords, face, pressure),
        ElementType::C3D4 => tet::pressure_forces(Tet::Linear, coords, face, pressure),
        ElementType::C3D10 => tet::pressure_forces(Tet::Quadratic, coords, face, pressure),
        ElementType::C3D6 => c3d6::pressure_forces(coords, face, pressure),
        ElementType::C3D15 => c3d15::pressure_forces(coords, face, pressure),
        ElementType::C3D20 => c3d20::pressure_forces(coords, face, pressure),
        ElementType::C3D20R | ElementType::C3D20RBeam(_) => {
            c3d20::pressure_forces(coords, face, pressure)
        }
    }
}

/// A body force per unit volume as a function of position (ccx e_c3d.f): a uniform part
/// (density times gravitational acceleration, plus BX/BY/BZ) and an optional centrifugal one.
#[derive(Debug, Clone, Copy, Default)]
pub struct BodyForce {
    pub uniform: [f64; 3],
    pub rotation: Option<Rotation>,
}

/// Centrifugal force per unit volume `factor * (q - (q . e) e)`, `q = x - point`, with
/// `point` and unit direction `e` of the axis.
#[derive(Debug, Clone, Copy)]
pub struct Rotation {
    /// Density times the rotational speed squared.
    pub factor: f64,
    pub axis: RotationAxis,
}

impl BodyForce {
    #[cfg(test)]
    pub fn uniform(force_per_volume: [f64; 3]) -> Self {
        BodyForce {
            uniform: force_per_volume,
            rotation: None,
        }
    }

    /// The force per unit volume at `x`.
    pub fn at(&self, x: [f64; 3]) -> [f64; 3] {
        let Some(rotation) = &self.rotation else {
            return self.uniform;
        };
        let RotationAxis { point, direction } = rotation.axis;
        let q: [f64; 3] = std::array::from_fn(|i| x[i] - point[i]);
        let along = dot(q, direction);
        std::array::from_fn(|i| self.uniform[i] + rotation.factor * (q[i] - along * direction[i]))
    }
}

/// The integration points ccx printoutface.f uses on `face` (1-based) for section prints,
/// with the face's element-local nodes in face-table order (outward normal). The rules are
/// those of the face pressures.
pub fn face_samples(
    kind: ElementType,
    coords: &[[f64; 3]],
    face: usize,
) -> (&'static [usize], Vec<FaceSample>) {
    let face = &kind.spec().faces[face - 1];
    let face_coords: Vec<[f64; 3]> = face.nodes.iter().map(|&n| coords[n]).collect();
    let samples = face::samples(face.shape, &face_coords, face.points);
    (face.nodes, samples)
}

/// Consistent nodal forces (node-major, `3 * nodes`) of a body force, evaluated at the
/// integration points of the stiffness rule (undeformed geometry).
pub fn body_forces(
    kind: ElementType,
    coords: &[[f64; 3]],
    force: &BodyForce,
) -> std::result::Result<Vec<f64>, String> {
    match kind {
        ElementType::C3D8 => c3d8::body_forces(coords, force),
        ElementType::C3D8I => c3d8i::body_forces(coords, force),
        ElementType::C3D8R => c3d8r::body_forces(coords, force),
        ElementType::C3D4 => tet::body_forces(Tet::Linear, coords, force),
        ElementType::C3D10 => tet::body_forces(Tet::Quadratic, coords, force),
        ElementType::C3D6 => c3d6::body_forces(coords, force),
        ElementType::C3D15 => c3d15::body_forces(coords, force),
        ElementType::C3D20 => c3d20::body_forces(Integration::Full, coords, force),
        ElementType::C3D20R => c3d20::body_forces(Integration::Reduced, coords, force),
        ElementType::C3D20RBeam(section) => {
            c3d20::body_forces(Integration::Beam(section), coords, force)
        }
    }
}

/// Global coordinates of the integration points, in the order of `ElementState::points` (ccx
/// printoutint.f COORD).
pub fn integration_point_coordinates(kind: ElementType, coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    match kind {
        ElementType::C3D8 | ElementType::C3D8I => c3d8::integration_point_coordinates(coords),
        ElementType::C3D8R => c3d8r::integration_point_coordinates(coords),
        ElementType::C3D4 => tet::integration_point_coordinates(Tet::Linear, coords),
        ElementType::C3D10 => tet::integration_point_coordinates(Tet::Quadratic, coords),
        ElementType::C3D6 => c3d6::integration_point_coordinates(coords),
        ElementType::C3D15 => c3d15::integration_point_coordinates(coords),
        ElementType::C3D20 => c3d20::integration_point_coordinates(Integration::Full, coords),
        ElementType::C3D20R => c3d20::integration_point_coordinates(Integration::Reduced, coords),
        ElementType::C3D20RBeam(section) => {
            c3d20::integration_point_coordinates(Integration::Beam(section), coords)
        }
    }
}

/// Tensors given at the integration points (ccx order) extrapolated to the element nodes
/// exactly as ccx extrapolate.f does (before nodal averaging).
pub fn extrapolate_to_nodes(kind: ElementType, at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    match kind {
        ElementType::C3D8 | ElementType::C3D8I => c3d8::extrapolate(at_points),
        ElementType::C3D8R => vec![at_points[0]; 8],
        ElementType::C3D4 => tet::extrapolate(Tet::Linear, at_points),
        ElementType::C3D10 => tet::extrapolate(Tet::Quadratic, at_points),
        ElementType::C3D6 => c3d6::extrapolate(at_points),
        ElementType::C3D15 => c3d15::extrapolate(at_points),
        ElementType::C3D20 => c3d20::extrapolate(Integration::Full, at_points),
        ElementType::C3D20R => c3d20::extrapolate(Integration::Reduced, at_points),
        ElementType::C3D20RBeam(section) => {
            c3d20::extrapolate(Integration::Beam(section), at_points)
        }
    }
}

/// The values of an element's integration points that ccx takes for the stress error: of a B32R
/// beam the first 8, which with a RECT or CIRC section are those of C3D20R (errorestimator.f).
pub fn points_for_nodes<T>(kind: ElementType, points: &[T]) -> &[T] {
    match kind {
        ElementType::C3D20RBeam(_) => &points[..8],
        _ => points,
    }
}

/// `matrix · at_points` per tensor component: row = node, column = integration point.
fn extrapolate_with<const POINTS: usize>(
    matrix: &[[f64; POINTS]],
    at_points: &[[f64; 6]],
) -> Vec<[f64; 6]> {
    matrix
        .iter()
        .map(|weights| {
            let mut value = [0.0; 6];
            for (weight, point) in weights.iter().zip(at_points) {
                for (v, p) in value.iter_mut().zip(point) {
                    *v += weight * p;
                }
            }
            value
        })
        .collect()
}

/// Appends one value per midside node: the mean of its two edge corners (extrapolate.f).
fn push_midside_means(nodes: &mut Vec<[f64; 6]>, edges: &[[usize; 2]]) {
    for &[a, b] in edges {
        let mean = std::array::from_fn(|k| 0.5 * (nodes[a][k] + nodes[b][k]));
        nodes.push(mean);
    }
}
