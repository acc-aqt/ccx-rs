//! Generic isoparametric solid kernels (ccx e_c3d.f, resultsmech.f) for any node count:
//! an element supplies its integration rule and shape functions in natural coordinates.
//! Strain order xx, yy, zz, xy, xz, yz with engineering shear; DOFs node-major.

use super::{BodyForce, ElementState, ElementStiffness, Evaluation, Kinematics, PointState};
use crate::material::{Committed, ElasticityMatrix, LawFailure, LawInput, MaterialResponse};

/// An integration point: natural coordinates and weight.
pub type Point = ([f64; 3], f64);

/// Shape functions N and their natural derivatives dN/d(xi, eta, zeta) at a point.
pub trait Shape {
    fn values(&self, point: [f64; 3]) -> Vec<f64>;
    fn derivatives(&self, point: [f64; 3]) -> Vec<[f64; 3]>;

    /// Global derivatives dN/dx and det J at a point of the element with nodes `coords`; fails
    /// on a non-positive Jacobian like ccx.
    fn global_derivatives(
        &self,
        coords: &[[f64; 3]],
        point: [f64; 3],
    ) -> Result<(Vec<[f64; 3]>, f64), String> {
        global_derivatives(coords, &self.derivatives(point))
    }
}

pub fn stiffness(
    shape: &(impl Shape + ?Sized),
    rule: &[Point],
    coords: &[[f64; 3]],
    d: &ElasticityMatrix,
) -> Result<ElementStiffness, String> {
    let size = 3 * coords.len();
    let mut k = vec![0.0; size * size];
    for &(point, weight) in rule {
        let (dn, det) = shape.global_derivatives(coords, point)?;
        let b: Vec<NodeB> = dn.iter().map(node_b).collect();
        add_material_part(&mut k, &b, d, det, weight);
    }
    mirror_upper_blocks(&mut k, size);
    Ok(ElementStiffness { size, values: k })
}

/// Internal forces and tangent at the node-major displacements `u` (ccx resultsmech.f for
/// the forces and point states, e_c3d.f for the tangent).
pub fn element_state(
    shape: &impl Shape,
    rule: &[Point],
    evaluation: &Evaluation<'_>,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<ElementState, String> {
    layered_element_state(shape, &[(rule, evaluation)], coords, u)
}

/// [`element_state`] of an element that is evaluated in another way at the points of each of
/// its `layers`. The points of the layers follow each other.
pub fn layered_element_state(
    shape: &(impl Shape + ?Sized),
    layers: &[(&[Point], &Evaluation<'_>)],
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<ElementState, String> {
    let points = layers.iter().map(|(rule, _)| rule.len()).sum();
    let mut state = empty_state(coords.len(), points);
    for &(rule, evaluation) in layers {
        for &(point, weight) in rule {
            let (dn, det) = shape.global_derivatives(coords, point)?;
            add_point(&mut state, evaluation, &dn, det, weight, u)?;
        }
    }
    mirror_upper_blocks(&mut state.tangent.values, 3 * coords.len());
    Ok(state)
}

/// The state of an element of `nodes` nodes before any of its `points` is added.
pub(super) fn empty_state(nodes: usize, points: usize) -> ElementState {
    let size = 3 * nodes;
    ElementState {
        forces: vec![0.0; size],
        tangent: ElementStiffness {
            size,
            values: vec![0.0; size * size],
        },
        points: Vec::with_capacity(points),
        cut_back: None,
        creep_error: 0.0,
        law_tangent: None,
    }
}

/// Adds the next integration point, with reference derivatives `dn`, to the forces
/// `f_a = B_a^T S det w` and to the upper block triangle of the tangent: material part
/// `B^T C B`, and under large deformation `B = B(F)` plus the initial-stress part
/// `dN_a S dN_b I`. Returns the law's tangent at the point. A law that asks for a cutback
/// adds its request and the stress it gives meanwhile, with the state left as committed and
/// with the tangent of the point before: ccx's laws return without a tangent, and
/// resultsmech.f goes on with the one left from the point it evaluated last. For the first
/// point of an element that is [`Evaluation::previous_tangent`], and without one the tangent
/// the law gives. A law that stops the run is the error. In a linear first iteration
/// (`Evaluation::linear_from`) `u` is the change of the displacements.
pub(super) fn add_point(
    state: &mut ElementState,
    evaluation: &Evaluation<'_>,
    dn: &[[f64; 3]],
    det: f64,
    weight: f64,
    u: &[f64],
) -> Result<ElasticityMatrix, String> {
    let f = deformation_gradient(dn, u);
    let large = evaluation.kinematics == Kinematics::Large;
    let (b, strain): (Vec<NodeB>, _) = if large {
        let b = dn.iter().map(|g| deformed_node_b(&f, g)).collect();
        (b, green_lagrange(&f))
    } else {
        let b: Vec<NodeB> = dn.iter().map(node_b).collect();
        let strain = linear_strain(&b, u);
        (b, strain)
    };
    let (law_strain, law_f) = law_measures(evaluation, dn, u, strain, f);
    let law = evaluation.law;
    let LawResult {
        response: MaterialResponse {
            mut stress,
            tangent,
        },
        state: law_state,
        reported_strain,
        mechanical_strain,
    } = evaluate_law(state, evaluation, law_strain, law_f)?;
    if evaluation.linear_from.is_some() && !law.undoes_nlgeom() {
        // ... and its stress is replaced by its tangent times the strain of the change,
        // whatever stress the law returned, unless the law set ccx's `nlgeom_undo`.
        stress = tangent.map(|row| row.iter().zip(&strain).map(|(c, e)| c * e).sum());
    }
    add_material_part(&mut state.tangent.values, &b, &tangent, det, weight);
    if large {
        add_initial_stress_part(&mut state.tangent.values, dn, &stress, det * weight);
    }
    add_forces(&mut state.forces, &b, &stress, det, weight);
    state.law_tangent = Some(tangent);
    let committed = evaluation
        .committed
        .map(|points| &points[state.points.len()]);
    state.points.push(PointState {
        strain: reported_strain,
        stress,
        cauchy: if large { cauchy(&f, &stress) } else { stress },
        deformation_gradient: f,
        state: law_state,
        mechanical_strain,
        energy: energy_density(committed, &mechanical_strain, &stress),
        volume: det * weight,
    });
    Ok(tangent)
}

/// ccx resultsmech.f (`ener`): the internal energy per reference volume of a point with the
/// mechanical `strain` and `stress`, which is the energy of the point at the start of the
/// increment (`committed`; `None`: undeformed) plus the work of the increment by the
/// trapezoidal rule, `(stress + committed stress) · (strain - committed strain) / 2`.
fn energy_density(committed: Option<&PointState>, strain: &[f64; 6], stress: &[f64; 6]) -> f64 {
    let Some(start) = committed else {
        return strain.iter().zip(stress).map(|(e, s)| e * s).sum::<f64>() / 2.0;
    };
    let work: f64 = (0..6)
        .map(|i| (strain[i] - start.mechanical_strain[i]) * (stress[i] + start.stress[i]))
        .sum();
    start.energy + work / 2.0
}

/// The strain and the deformation gradient the law is evaluated at, from those of the
/// displacements `u`.
///
/// ccx calctotstrain.f, resultsmech.f (`iperturb(1)=-1`): in a linear first iteration the
/// law sees the Green-Lagrange strain of the start of the increment, whatever the
/// kinematics, and the deformation gradient of all displacements.
fn law_measures(
    evaluation: &Evaluation<'_>,
    dn: &[[f64; 3]],
    u: &[f64],
    strain: [f64; 6],
    f: [[f64; 3]; 3],
) -> ([f64; 6], [[f64; 3]; 3]) {
    match evaluation.linear_from {
        Some(start) => {
            let total: Vec<f64> = u.iter().zip(start).map(|(u, start)| u + start).collect();
            let strain = green_lagrange(&deformation_gradient(dn, start));
            (strain, deformation_gradient(dn, &total))
        }
        None => (strain, f),
    }
}

/// What the law gives at an integration point.
struct LawResult {
    response: MaterialResponse,
    /// The state variables at the end of the increment.
    state: Vec<f64>,
    /// The strain the point reports.
    reported_strain: [f64; 6],
    /// The strain the internal energy is the work on.
    mechanical_strain: [f64; 6],
}

/// Evaluates the law at the next integration point of `state`, from the committed values of
/// that point. A request for a cutback and the creep strain error go to `state`.
fn evaluate_law(
    state: &mut ElementState,
    evaluation: &Evaluation<'_>,
    strain: [f64; 6],
    deformation_gradient: [[f64; 3]; 3],
) -> Result<LawResult, String> {
    let law = evaluation.law;
    let previous = state.law_tangent.as_ref().or(evaluation.previous_tangent);
    let committed = evaluation
        .committed
        .map(|points| &points[state.points.len()]);
    let mut law_state = match committed {
        Some(point) => point.state.clone(),
        None => vec![0.0; law.state_variables()],
    };
    let virgin_state = vec![0.0; law_state.len()];
    let input = LawInput {
        strain,
        deformation_gradient,
        committed: match committed {
            Some(point) => Committed {
                strain: point.strain,
                stress: point.stress,
                deformation_gradient: point.deformation_gradient,
                state: &point.state,
            },
            None => Committed {
                state: &virgin_state,
                ..Committed::VIRGIN
            },
        },
        time: evaluation.time,
        orientation: evaluation.orientation,
        kinematics: evaluation.kinematics,
        response: evaluation.response,
        creep: evaluation.creep,
    };
    let response = match law.evaluate(&input, &mut law_state) {
        Ok(response) => {
            let creep_error = law.creep_error(&input, &law_state);
            state.creep_error = state.creep_error.max(creep_error);
            response
        }
        Err(LawFailure::CutBack { factor, response }) => {
            let smallest = state.cut_back.map_or(factor, |other| other.min(factor));
            state.cut_back = Some(smallest);
            law_state.copy_from_slice(input.committed.state);
            MaterialResponse {
                stress: response.stress,
                tangent: previous.copied().unwrap_or(response.tangent),
            }
        }
        Err(LawFailure::Stop(message)) => return Err(message),
    };
    Ok(LawResult {
        response,
        reported_strain: law.reported_strain(&input),
        mechanical_strain: law.mechanical_strain(&input),
        state: law_state,
    })
}

/// `f_a += B_a^T S det w`.
fn add_forces(forces: &mut [f64], b: &[NodeB], stress: &[f64; 6], det: f64, weight: f64) {
    for (a, ba) in b.iter().enumerate() {
        for i in 0..3 {
            forces[3 * a + i] += (0..6).map(|m| ba[m][i] * stress[m]).sum::<f64>() * det * weight;
        }
    }
}

/// `B u` from the per-node blocks of `B`.
fn linear_strain(b: &[NodeB], u: &[f64]) -> [f64; 6] {
    std::array::from_fn(|m| {
        b.iter()
            .enumerate()
            .flat_map(|(a, ba)| (0..3).map(move |i| ba[m][i] * u[3 * a + i]))
            .sum()
    })
}

/// `K_ab += B_a^T (D B_b) det w` for node pairs `b >= a`.
fn add_material_part(k: &mut [f64], b: &[NodeB], d: &ElasticityMatrix, det: f64, weight: f64) {
    let size = 3 * b.len();
    let db: Vec<NodeB> = b
        .iter()
        .map(|bb| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    (0..6).map(|m| d[i][m] * bb[m][j]).sum::<f64>() * det * weight
                })
            })
        })
        .collect();
    for (a, ba) in b.iter().enumerate() {
        for (bn, dbb) in db.iter().enumerate().skip(a) {
            for r in 0..3 {
                for c in 0..3 {
                    k[(3 * a + r) * size + 3 * bn + c] +=
                        (0..6).map(|i| ba[i][r] * dbb[i][c]).sum::<f64>();
                }
            }
        }
    }
}

/// `K_ab += (dN_a/dX_k S_kl dN_b/dX_l) volume` on the diagonal of each block, `b >= a`.
fn add_initial_stress_part(k: &mut [f64], dn: &[[f64; 3]], stress: &[f64; 6], volume: f64) {
    let size = 3 * dn.len();
    let s = full_tensor(stress);
    for (a, ga) in dn.iter().enumerate() {
        for (bn, gb) in dn.iter().enumerate().skip(a) {
            let value = (0..3)
                .flat_map(|i| (0..3).map(move |j| (i, j)))
                .map(|(i, j)| ga[i] * s[i][j] * gb[j])
                .sum::<f64>()
                * volume;
            for i in 0..3 {
                k[(3 * a + i) * size + 3 * bn + i] += value;
            }
        }
    }
}

/// Copies the upper block triangle into the lower one.
pub(super) fn mirror_upper_blocks(k: &mut [f64], size: usize) {
    for r in 0..size {
        for c in 0..r - r % 3 {
            k[r * size + c] = k[c * size + r];
        }
    }
}

/// `F = I + du/dX`, `F[i][j] = delta_ij + sum_a u_ai dN_a/dX_j`.
fn deformation_gradient(dn: &[[f64; 3]], u: &[f64]) -> [[f64; 3]; 3] {
    let mut f = [[0.0; 3]; 3];
    for (a, g) in dn.iter().enumerate() {
        for i in 0..3 {
            for j in 0..3 {
                f[i][j] += u[3 * a + i] * g[j];
            }
        }
    }
    for (i, row) in f.iter_mut().enumerate() {
        row[i] += 1.0;
    }
    f
}

/// Voigt index pairs in component order xx, yy, zz, xy, xz, yz.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// Green-Lagrange strain `(F^T F - I) / 2` with engineering shear (ccx calctotstrain.f).
fn green_lagrange(f: &[[f64; 3]; 3]) -> [f64; 6] {
    PAIRS.map(|(k, l)| {
        let c: f64 = (0..3).map(|i| f[i][k] * f[i][l]).sum();
        if k == l { 0.5 * (c - 1.0) } else { c }
    })
}

/// Cauchy stress `F S F^T / det F` (ccx resultsmech.f) from the second Piola-Kirchhoff stress.
fn cauchy(f: &[[f64; 3]; 3], stress: &[f64; 6]) -> [f64; 6] {
    let s = full_tensor(stress);
    let (_, volume_ratio) = adjugate3(f);
    PAIRS.map(|(m, n)| {
        (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| f[m][i] * s[i][j] * f[n][j])
            .sum::<f64>()
            / volume_ratio
    })
}

fn full_tensor(voigt: &[f64; 6]) -> [[f64; 3]; 3] {
    let mut full = [[0.0; 3]; 3];
    for (value, &(i, j)) in voigt.iter().zip(&PAIRS) {
        full[i][j] = *value;
        full[j][i] = *value;
    }
    full
}

/// The 6x3 block of the strain-displacement matrix `dE/du_a` for one node at the
/// deformation gradient `f`: row `kl` is `F_ik dN_a/dX_l + F_il dN_a/dX_k` (once for k = l).
fn deformed_node_b(f: &[[f64; 3]; 3], g: &[f64; 3]) -> NodeB {
    PAIRS.map(|(k, l)| {
        std::array::from_fn(|i| {
            if k == l {
                f[i][k] * g[k]
            } else {
                f[i][k] * g[l] + f[i][l] * g[k]
            }
        })
    })
}

/// The 6x3 block of the strain-displacement matrix for one node.
type NodeB = [[f64; 3]; 6];

fn node_b(&[dx, dy, dz]: &[f64; 3]) -> NodeB {
    [
        [dx, 0.0, 0.0],
        [0.0, dy, 0.0],
        [0.0, 0.0, dz],
        [dy, dx, 0.0],
        [dz, 0.0, dx],
        [0.0, dz, dy],
    ]
}

/// `f_a = sum_ip N_a * f(x_ip) * det J * w`, `x_ip = sum_a N_a x_a`.
pub fn body_forces(
    shape: &(impl Shape + ?Sized),
    rule: &[Point],
    coords: &[[f64; 3]],
    force: &BodyForce,
) -> Result<Vec<f64>, String> {
    let mut forces = vec![0.0; 3 * coords.len()];
    for &(point, weight) in rule {
        let (_, det) = shape.global_derivatives(coords, point)?;
        let n = shape.values(point);
        let force_per_volume = force.at(interpolate(&n, coords));
        for (a, n_a) in n.into_iter().enumerate() {
            for j in 0..3 {
                forces[3 * a + j] += force_per_volume[j] * n_a * det * weight;
            }
        }
    }
    Ok(forces)
}

/// `sum_a N_a x_a`: the global position of a point with shape function values `n`.
pub fn interpolate(n: &[f64], coords: &[[f64; 3]]) -> [f64; 3] {
    std::array::from_fn(|j| n.iter().zip(coords).map(|(n_a, x)| n_a * x[j]).sum())
}

/// Global coordinates `x = Σ N_a x_a` of the points of `rule`, in rule order.
pub fn point_coordinates(
    shape: &(impl Shape + ?Sized),
    rule: &[Point],
    coords: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    rule.iter()
        .map(|&(point, _)| interpolate(&shape.values(point), coords))
        .collect()
}

/// See [`Shape::global_derivatives`], from the natural derivatives.
fn global_derivatives(
    coords: &[[f64; 3]],
    local: &[[f64; 3]],
) -> Result<(Vec<[f64; 3]>, f64), String> {
    let (inverse, det) = invert3(&jacobian(coords, local));
    if det < 1e-20 {
        return Err(format!("nonpositive jacobian ({det:e})"));
    }
    let global = local
        .iter()
        .map(|dn| [0, 1, 2].map(|j| (0..3).map(|i| inverse[j][i] * dn[i]).sum()))
        .collect();
    Ok((global, det))
}

/// `det J · dN/dx` and det J (adjugate form, no inversion, no Jacobian check): C3D8R
/// sums these over its points to get the volume-averaged gradient. J is that of the first
/// `coords.len()` functions of `local`.
pub(super) fn det_scaled_derivatives(
    coords: &[[f64; 3]],
    local: &[[f64; 3]],
) -> (Vec<[f64; 3]>, f64) {
    let (adjugate, det) = adjugate3(&jacobian(coords, local));
    let scaled = local
        .iter()
        .map(|dn| [0, 1, 2].map(|j| (0..3).map(|i| adjugate[j][i] * dn[i]).sum()))
        .collect();
    (scaled, det)
}

/// `jacobian[i][j] = d x_j / d xi_i`.
fn jacobian(coords: &[[f64; 3]], local: &[[f64; 3]]) -> [[f64; 3]; 3] {
    let mut jacobian = [[0.0; 3]; 3];
    for (dn, x) in local.iter().zip(coords) {
        for i in 0..3 {
            for j in 0..3 {
                jacobian[i][j] += dn[i] * x[j];
            }
        }
    }
    jacobian
}

fn invert3(m: &[[f64; 3]; 3]) -> ([[f64; 3]; 3], f64) {
    let (adjugate, det) = adjugate3(m);
    (adjugate.map(|row| row.map(|value| value / det)), det)
}

/// Adjugate (transposed cofactor matrix) and determinant: `inverse = adjugate / det`.
fn adjugate3(m: &[[f64; 3]; 3]) -> ([[f64; 3]; 3], f64) {
    let cofactor = |r: usize, c: usize| {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (c1, c2) = ((c + 1) % 3, (c + 2) % 3);
        m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]
    };
    let det = (0..3).map(|c| m[0][c] * cofactor(0, c)).sum::<f64>();
    let mut adjugate = [[0.0; 3]; 3];
    for (r, row) in adjugate.iter_mut().enumerate() {
        for (c, value) in row.iter_mut().enumerate() {
            *value = cofactor(c, r);
        }
    }
    (adjugate, det)
}

/// Strain-displacement matrix, 6 rows of `3 * nodes`.
pub(super) fn b_matrix(dn: &[[f64; 3]]) -> [Vec<f64>; 6] {
    let mut b: [Vec<f64>; 6] = std::array::from_fn(|_| vec![0.0; 3 * dn.len()]);
    for (a, &[dx, dy, dz]) in dn.iter().enumerate() {
        let (ux, uy, uz) = (3 * a, 3 * a + 1, 3 * a + 2);
        b[0][ux] = dx;
        b[1][uy] = dy;
        b[2][uz] = dz;
        b[3][ux] = dy;
        b[3][uy] = dx;
        b[4][ux] = dz;
        b[4][uz] = dx;
        b[5][uy] = dz;
        b[5][uz] = dy;
    }
    b
}
