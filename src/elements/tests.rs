use super::*;
use crate::material::{LawFailure, LawInput, LinearElastic, MaterialResponse, cross, isotropic};
const IDENTITY: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
use crate::model::{IsotropicElastic, RotationAxis};

const YOUNGS_MODULUS: f64 = 210_000.0;

/// Linear elasticity `d` with the hourglass modulus the stiffness tests use.
fn linear_elastic(d: ElasticityMatrix) -> LinearElastic {
    LinearElastic {
        d,
        hourglass_modulus: YOUNGS_MODULUS,
    }
}

fn steel() -> ElasticityMatrix {
    isotropic(IsotropicElastic {
        youngs_modulus: YOUNGS_MODULUS,
        poissons_ratio: 0.3,
    })
}

/// Corner nodes of the reference element in ccx node order, and its volume.
fn reference_corners(kind: ElementType) -> (Vec<[f64; 3]>, f64) {
    match kind {
        ElementType::C3D8
        | ElementType::C3D8R
        | ElementType::C3D8I
        | ElementType::C3D20
        | ElementType::C3D20R
        | ElementType::C3D20RBeam(_) => (
            vec![
                [-1.0, -1.0, -1.0],
                [1.0, -1.0, -1.0],
                [1.0, 1.0, -1.0],
                [-1.0, 1.0, -1.0],
                [-1.0, -1.0, 1.0],
                [1.0, -1.0, 1.0],
                [1.0, 1.0, 1.0],
                [-1.0, 1.0, 1.0],
            ],
            8.0,
        ),
        ElementType::C3D4 | ElementType::C3D10 => (
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            1.0 / 6.0,
        ),
        ElementType::C3D6 | ElementType::C3D15 => (
            vec![
                [0.0, 0.0, -1.0],
                [1.0, 0.0, -1.0],
                [0.0, 1.0, -1.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
            ],
            1.0,
        ),
    }
}

/// Affine map applied to every reference corner (positive determinant, so node order
/// keeps a positive Jacobian).
const STRETCH: [[f64; 3]; 3] = [[2.0, 0.3, 0.1], [0.2, 1.5, -0.2], [0.1, 0.25, 1.3]];
const SHIFT: [f64; 3] = [10.0, -4.0, 2.5];

fn stretch_determinant() -> f64 {
    let m = STRETCH;
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn affine(x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| SHIFT[i] + (0..3).map(|j| STRETCH[i][j] * x[j]).sum::<f64>())
}

/// Element nodes: the mapped corners, nudged per node by `jitter` (zero keeps the element
/// affine), then the midside nodes at the midpoints of their edges.
fn element(kind: ElementType, jitter: f64) -> (Vec<[f64; 3]>, f64) {
    let (corners, reference_volume) = reference_corners(kind);
    let mut coords: Vec<[f64; 3]> = corners
        .iter()
        .enumerate()
        .map(|(n, &x)| {
            let mapped = affine(x);
            let n = n as f64;
            [
                mapped[0] + jitter * (0.7 * n).sin(),
                mapped[1] + jitter * (1.3 * n).cos(),
                mapped[2] + jitter * (0.4 * n + 1.0).sin(),
            ]
        })
        .collect();
    for &[a, b] in kind.spec().midside_edges {
        coords.push(std::array::from_fn(|i| 0.5 * (coords[a][i] + coords[b][i])));
    }
    assert_eq!(coords.len(), kind.spec().nodes);
    push_mode_nodes(kind, &mut coords);
    (coords, reference_volume * stretch_determinant())
}

/// Adds the mode nodes of the element, at the mean of its nodes.
fn push_mode_nodes(kind: ElementType, coords: &mut Vec<[f64; 3]>) {
    let nodes = coords.len() as f64;
    let mean = std::array::from_fn(|i| coords.iter().map(|x| x[i]).sum::<f64>() / nodes);
    coords.resize(coords.len() + kind.spec().mode_nodes, mean);
}

/// The node-major displacements `field(x)` of the element's nodes, with its modes at zero.
fn displacements(
    kind: ElementType,
    coords: &[[f64; 3]],
    field: impl Fn([f64; 3]) -> [f64; 3],
) -> Vec<f64> {
    let (nodes, modes) = coords.split_at(kind.spec().nodes);
    let nodes = nodes.iter().flat_map(|&x| field(x));
    nodes.chain(modes.iter().flat_map(|_| [0.0; 3])).collect()
}

fn unit(axis: usize) -> [f64; 3] {
    std::array::from_fn(|i| f64::from(i == axis))
}

fn rigid_body_modes(kind: ElementType, coords: &[[f64; 3]]) -> Vec<Vec<f64>> {
    let translations = (0..3).map(|axis| displacements(kind, coords, |_| unit(axis)));
    let rotations = (0..3).map(|axis| displacements(kind, coords, |x| cross(unit(axis), x)));
    translations.chain(rotations).collect()
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

#[test]
fn rigid_body_motions_produce_no_elastic_forces() {
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let k = stiffness(kind, &coords, &steel(), YOUNGS_MODULUS).unwrap();
        let scale = k.values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (mode, u) in rigid_body_modes(kind, &coords).iter().enumerate() {
            let forces = k.times(u);
            let relative = norm(&forces) / (scale * norm(u));
            assert!(
                relative < 1e-12,
                "{kind:?} rigid mode {mode}: |K u| / (max|K| |u|) = {relative:e}"
            );
        }
    }
}

#[test]
fn body_forces_add_up_to_the_force_per_volume_times_the_volume() {
    let force_per_volume = [1.5, -2.0, 0.7];
    for kind in ElementType::all() {
        let (coords, volume) = element(kind, 0.0);
        let forces = body_forces(kind, &coords, &BodyForce::uniform(force_per_volume)).unwrap();
        for (axis, per_volume) in force_per_volume.iter().enumerate() {
            let total: f64 = forces.iter().skip(axis).step_by(3).sum();
            let expected = per_volume * volume;
            assert!(
                (total - expected).abs() < 1e-12 * expected.abs(),
                "{kind:?} axis {axis}: total {total}, expected {expected}"
            );
        }
    }
}

/// The centroid of the reference element mapped like its corners.
fn centroid(kind: ElementType) -> [f64; 3] {
    affine(match kind {
        ElementType::C3D4 | ElementType::C3D10 => [0.25, 0.25, 0.25],
        ElementType::C3D6 | ElementType::C3D15 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        _ => [0.0, 0.0, 0.0],
    })
}

/// On an affine element every rule integrates the (linear) centrifugal field exactly:
/// the forces add up to rho omega^2 V times the centroid's offset from the axis.
#[test]
fn centrifugal_forces_add_up_to_the_load_at_the_centroid_times_the_volume() {
    let factor = 3.0;
    let point = [1.0, 2.0, -1.0];
    let axis = [0.0, 0.6, 0.8];
    let force = BodyForce {
        uniform: [0.5, 0.0, -0.25],
        rotation: Some(Rotation {
            factor,
            axis: RotationAxis {
                point,
                direction: axis,
            },
        }),
    };
    for kind in ElementType::all() {
        let (coords, volume) = element(kind, 0.0);
        let forces = body_forces(kind, &coords, &force).unwrap();
        let q: [f64; 3] = std::array::from_fn(|i| centroid(kind)[i] - point[i]);
        let along: f64 = (0..3).map(|i| q[i] * axis[i]).sum();
        for axis_index in 0..3 {
            let total: f64 = forces.iter().skip(axis_index).step_by(3).sum();
            let radial = q[axis_index] - along * axis[axis_index];
            let expected = (force.uniform[axis_index] + factor * radial) * volume;
            assert!(
                (total - expected).abs() < 1e-11 * (factor * volume * 10.0),
                "{kind:?} axis {axis_index}: total {total}, expected {expected}"
            );
        }
    }
}

/// Divergence theorem: over the closed surface, sum_a f_a x_a^T = -p ∫ n x^T dA = -p V I.
/// A flipped face, a wrong face node table or a wrong face area breaks it.
#[test]
fn pressure_on_every_face_balances_like_a_closed_surface() {
    let pressure = 3.0;
    for kind in ElementType::all() {
        let (coords, volume) = element(kind, 0.0);
        let mut moment = [[0.0; 3]; 3];
        for face in 1..=kind.spec().faces.len() {
            let forces = pressure_forces(kind, &coords, face, pressure);
            for (f, x) in forces.chunks(3).zip(&coords) {
                for i in 0..3 {
                    for j in 0..3 {
                        moment[i][j] += f[i] * x[j];
                    }
                }
            }
        }
        for (i, row) in moment.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                let expected = if i == j { -pressure * volume } else { 0.0 };
                assert!(
                    (value - expected).abs() < 1e-12 * pressure * volume,
                    "{kind:?} [{i}][{j}]: {value}, expected {expected}"
                );
            }
        }
    }
}

/// Follower pressure under NLGEOM is the pressure on the current geometry (reference
/// coordinates plus displacements): face 1 (corners 1-2-3-4) of a stretched and rotated hex
/// takes pressure times its deformed area against its deformed outward normal.
#[test]
fn pressure_on_a_deformed_face_acts_on_the_deformed_area_along_the_deformed_normal() {
    let pressure = 3.0;
    let r = rotation([0.48, 0.6, 0.64], 50_f64.to_radians());
    for kind in [
        ElementType::C3D8,
        ElementType::C3D8R,
        ElementType::C3D8I,
        ElementType::C3D20,
        ElementType::C3D20R,
    ] {
        let coords = reference_element(kind);
        let deformed: Vec<[f64; 3]> = coords
            .iter()
            .map(|&x| {
                let stretched = affine(x);
                std::array::from_fn(|i| (0..3).map(|j| r[i][j] * stretched[j]).sum::<f64>())
            })
            .collect();
        let forces = pressure_forces(kind, &deformed, 1, pressure);
        let total: [f64; 3] = std::array::from_fn(|i| forces.chunks(3).map(|f| f[i]).sum::<f64>());
        let edge = |a: usize, b: usize| -> [f64; 3] {
            std::array::from_fn(|i| deformed[b][i] - deformed[a][i])
        };
        // Corners 1-2-3-4 circle the face counterclockwise seen from inside the element.
        let inward_area = cross(edge(0, 1), edge(0, 3));
        for i in 0..3 {
            let expected = pressure * inward_area[i];
            assert!(
                (total[i] - expected).abs() < 1e-12 * pressure * norm(&inward_area),
                "{kind:?} component {i}: {}, expected {expected}",
                total[i]
            );
        }
    }
}

fn reference_element(kind: ElementType) -> Vec<[f64; 3]> {
    let (mut coords, _) = reference_corners(kind);
    for &[a, b] in kind.spec().midside_edges {
        coords.push(std::array::from_fn(|i| 0.5 * (coords[a][i] + coords[b][i])));
    }
    push_mode_nodes(kind, &mut coords);
    coords
}

fn assert_points_eq(kind: ElementType, got: &[[f64; 3]], want: &[[f64; 3]]) {
    assert_eq!(got.len(), want.len(), "{kind:?}");
    for (point, (g, w)) in got.iter().zip(want).enumerate() {
        for i in 0..3 {
            assert!(
                (g[i] - w[i]).abs() < 1e-12,
                "{kind:?} point {point}: {g:?} vs {w:?}"
            );
        }
    }
}

/// On the reference hexahedron and tetrahedron the coordinates are the natural coordinates of
/// the rule: 2x2x2 Gauss points with xi fastest (ccx gauss3d2), or the centroid.
#[test]
fn integration_point_coordinates_of_reference_elements_are_the_rule_points() {
    let g = 1.0 / 3.0_f64.sqrt();
    let gauss2: Vec<[f64; 3]> = (0..8)
        .map(|i| [i & 1, (i >> 1) & 1, (i >> 2) & 1].map(|bit| if bit == 0 { -g } else { g }))
        .collect();
    let cases = [
        (ElementType::C3D8, gauss2.clone()),
        (ElementType::C3D8I, gauss2.clone()),
        (ElementType::C3D20R, gauss2),
        (ElementType::C3D8R, vec![[0.0; 3]]),
        (ElementType::C3D4, vec![[0.25; 3]]),
    ];
    for (kind, want) in cases {
        let got = integration_point_coordinates(kind, &reference_element(kind));
        assert_points_eq(kind, &got, &want);
    }
}

/// The isoparametric map x = Σ N_a(ξ) x_a of an affine element is that affine map applied to
/// the reference element's points.
#[test]
fn integration_point_coordinates_follow_the_isoparametric_mapping() {
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.0);
        let reference = integration_point_coordinates(kind, &reference_element(kind));
        let mapped: Vec<_> = reference.into_iter().map(affine).collect();
        let got = integration_point_coordinates(kind, &coords);
        assert_points_eq(kind, &got, &mapped);
        let u = vec![0.0; 3 * coords.len()];
        assert_eq!(got.len(), large(kind, &coords, &u).points.len(), "{kind:?}");
    }
}

fn large(kind: ElementType, coords: &[[f64; 3]], u: &[f64]) -> ElementState {
    let law = linear_elastic(steel());
    element_state(kind, coords, u, &Evaluation::new(&law, Kinematics::Large)).unwrap()
}

fn max_abs(values: &[f64]) -> f64 {
    values.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
}

#[test]
fn tangent_at_zero_displacement_is_the_linear_stiffness() {
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let linear = stiffness(kind, &coords, &steel(), YOUNGS_MODULUS).unwrap();
        let u = vec![0.0; 3 * coords.len()];
        let state = large(kind, &coords, &u);
        assert_matrices_eq(kind, &state.tangent, &linear);
        assert!(max_abs(&state.forces) == 0.0, "{kind:?}: forces at u = 0");
    }
}

/// What lets C3D8I pass the patch test: however distorted the element, the displacements of
/// its modes do no work on a constant stress.
#[test]
fn a_constant_stress_puts_no_force_on_the_modes_of_c3d8i() {
    let kind = ElementType::C3D8I;
    let (coords, _) = element(kind, 0.3);
    let gradient = [[0.01, 0.02, 0.03], [0.0, -0.02, 0.04], [0.0, 0.0, 0.05]];
    let u = homogeneous(kind, &coords, gradient);
    let forces = small(kind, &coords, &u, &anisotropic_elasticity()).forces;
    let (corners, modes) = forces.split_at(3 * kind.spec().nodes);
    assert!(
        max_abs(modes) < 1e-13 * max_abs(corners),
        "{modes:?} against {corners:?}"
    );
}

fn assert_matrices_eq(kind: ElementType, tangent: &ElementStiffness, linear: &ElementStiffness) {
    let scale = max_abs(&linear.values);
    for (index, (t, k)) in tangent.values.iter().zip(&linear.values).enumerate() {
        assert!(
            (t - k).abs() <= 1e-14 * scale,
            "{kind:?} entry {index}: tangent {t}, linear {k}"
        );
    }
}

/// Rotation by `angle` about the unit vector `axis` (Rodrigues).
fn rotation(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
    let (sin, cos) = angle.sin_cos();
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let skew = match (i, j) {
                (0, 1) => -axis[2],
                (0, 2) => axis[1],
                (1, 0) => axis[2],
                (1, 2) => -axis[0],
                (2, 0) => -axis[1],
                (2, 1) => axis[0],
                _ => 0.0,
            };
            cos * f64::from(i == j) + sin * skew + (1.0 - cos) * axis[i] * axis[j]
        })
    })
}

#[test]
fn large_rigid_rotation_gives_no_strain_stress_or_forces() {
    let r = rotation([0.48, 0.6, 0.64], 70_f64.to_radians());
    let translation = [0.3, -1.2, 2.0];
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let u = displacements(kind, &coords, |x| {
            let rotated: [f64; 3] =
                std::array::from_fn(|i| (0..3).map(|j| r[i][j] * x[j]).sum::<f64>());
            [0, 1, 2].map(|i| rotated[i] - x[i] + translation[i])
        });
        let state = large(kind, &coords, &u);
        for (index, point) in state.points.iter().enumerate() {
            assert!(
                max_abs(&point.strain) < 1e-13,
                "{kind:?} point {index}: strain {:?}",
                point.strain
            );
            for stress in [point.stress, point.cauchy] {
                assert!(
                    max_abs(&stress) < 1e-13 * YOUNGS_MODULUS,
                    "{kind:?} point {index}: stress {stress:?}"
                );
            }
        }
        let scale = max_abs(&state.tangent.values) * max_abs(&u);
        assert!(
            max_abs(&state.forces) < 1e-13 * scale,
            "{kind:?}: forces {:?}",
            state.forces
        );
    }
}

/// The linear evaluation (ccx's linear first iteration of an NLGEOM increment): today's
/// stiffness and forces K u.
#[test]
fn small_kinematics_give_the_linear_stiffness_and_forces() {
    let d = anisotropic_elasticity();
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let u = deformed(&coords);
        let state = small(kind, &coords, &u, &d);
        let linear = stiffness(kind, &coords, &d, YOUNGS_MODULUS).unwrap();
        assert_matrices_eq(kind, &state.tangent, &linear);
        let expected_forces = linear.times(&u);
        let scale = max_abs(&expected_forces);
        for (got, want) in state.forces.iter().zip(&expected_forces) {
            assert!(
                (got - want).abs() < 1e-12 * scale,
                "{kind:?}: {got} vs {want}"
            );
        }
    }
}

fn small(kind: ElementType, coords: &[[f64; 3]], u: &[f64], d: &ElasticityMatrix) -> ElementState {
    let law = linear_elastic(*d);
    element_state(kind, coords, u, &Evaluation::new(&law, Kinematics::Small)).unwrap()
}

/// A linear displacement field u = G x gives the engineering strain of sym(G) at every point,
/// the stress D times it, and that stress as the Cauchy stress.
#[test]
fn small_kinematics_give_the_linear_strain_and_stress_of_a_homogeneous_field() {
    let g = [
        [0.002, 0.001, -0.003],
        [0.004, -0.001, 0.0005],
        [0.0, 0.002, 0.003],
    ];
    let strain = [
        g[0][0],
        g[1][1],
        g[2][2],
        g[0][1] + g[1][0],
        g[0][2] + g[2][0],
        g[1][2] + g[2][1],
    ];
    let d = anisotropic_elasticity();
    let stress = d.map(|row| (0..6).map(|k| row[k] * strain[k]).sum::<f64>());
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let u = homogeneous(kind, &coords, g);
        let state = small(kind, &coords, &u, &d);
        for (index, point) in state.points.iter().enumerate() {
            for k in 0..6 {
                assert!(
                    (point.strain[k] - strain[k]).abs() < 1e-14,
                    "{kind:?} point {index}: strain {:?}",
                    point.strain
                );
                assert!((point.stress[k] - stress[k]).abs() < 1e-11, "{kind:?}");
                assert_eq!(point.cauchy[k], point.stress[k], "{kind:?}");
            }
        }
    }
}

/// Uniaxial stress in x by a stretch `lambda` and the lateral stretch that makes
/// E22 = E33 = -nu E11: St. Venant-Kirchhoff then gives S11 = E E11, E11 = (lambda^2 - 1) / 2,
/// and the Cauchy stress lambda^2 S11 / J with J = lambda * lateral^2.
#[test]
fn uniaxial_stretch_gives_the_st_venant_kirchhoff_stress() {
    let (lambda, nu): (f64, f64) = (1.25, 0.3);
    let e11 = 0.5 * (lambda * lambda - 1.0);
    let lateral = (1.0 - nu * 2.0 * e11).sqrt();
    let stretch = [lambda, lateral, lateral];
    let s11 = YOUNGS_MODULUS * e11;
    let cauchy11 = lambda * lambda * s11 / (lambda * lateral * lateral);
    let expected = [
        ([e11, -nu * e11, -nu * e11, 0.0, 0.0, 0.0], 1.0),
        ([s11, 0.0, 0.0, 0.0, 0.0, 0.0], s11),
        ([cauchy11, 0.0, 0.0, 0.0, 0.0, 0.0], cauchy11),
    ];
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let u = displacements(kind, &coords, |x| {
            [0, 1, 2].map(|i| (stretch[i] - 1.0) * (x[i] - SHIFT[i]))
        });
        let state = large(kind, &coords, &u);
        for (index, point) in state.points.iter().enumerate() {
            let got = [point.strain, point.stress, point.cauchy];
            for (value, (want, scale)) in got.iter().zip(&expected) {
                for k in 0..6 {
                    assert!(
                        (value[k] - want[k]).abs() < 1e-12 * scale,
                        "{kind:?} point {index}: {value:?}, expected {want:?}"
                    );
                }
            }
        }
    }
}

/// A fully anisotropic elasticity (every coupling term nonzero), symmetric positive definite.
fn anisotropic_elasticity() -> ElasticityMatrix {
    let mut d = steel();
    for (r, row) in d.iter_mut().enumerate() {
        for (c, value) in row.iter_mut().enumerate() {
            if r != c {
                *value += 5_000.0 * (1.0 + (r + 2 * c).min(c + 2 * r) as f64);
            }
        }
    }
    d
}

/// A smooth, non-homogeneous deformation (of the modes too) with strains of a few percent: an affine stretch and
/// shear plus a bending-like quadratic part.
fn deformed(coords: &[[f64; 3]]) -> Vec<f64> {
    coords
        .iter()
        .flat_map(|x| {
            let (a, b, c) = (x[0] - SHIFT[0], x[1] - SHIFT[1], x[2] - SHIFT[2]);
            [
                0.04 * a + 0.03 * b + 0.01 * b * c,
                -0.02 * b + 0.05 * c + 0.01 * a * a,
                0.03 * a - 0.01 * c + 0.008 * a * b,
            ]
        })
        .collect()
}

#[test]
fn tangent_is_the_derivative_of_the_internal_forces() {
    let law = linear_elastic(anisotropic_elasticity());
    let evaluate = |kind, coords: &[[f64; 3]], u: &[f64]| {
        element_state(kind, coords, u, &Evaluation::new(&law, Kinematics::Large)).unwrap()
    };
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.15);
        let u = deformed(&coords);
        let state = evaluate(kind, &coords, &u);
        assert!(
            max_abs(&state.points[0].stress) > 1_000.0,
            "{kind:?}: no stress"
        );
        let scale = max_abs(&state.tangent.values);
        let h = 1e-6;
        for col in 0..u.len() {
            let mut plus = u.clone();
            let mut minus = u.clone();
            plus[col] += h;
            minus[col] -= h;
            let f_plus = evaluate(kind, &coords, &plus).forces;
            let f_minus = evaluate(kind, &coords, &minus).forces;
            for row in 0..u.len() {
                let difference = (f_plus[row] - f_minus[row]) / (2.0 * h);
                let tangent = state.tangent.get(row, col);
                assert!(
                    (difference - tangent).abs() < 1e-7 * scale,
                    "{kind:?} [{row}][{col}]: tangent {tangent}, finite difference {difference}"
                );
            }
        }
    }
}

/// A law that hands back what it was given: the stress is the displacement gradient `F - I`
/// (its symmetric part's six components) plus the committed stress, the first state variable
/// counts the increments and the second is the total time.
struct Echo;

impl MaterialLaw for Echo {
    fn state_variables(&self) -> usize {
        2
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let f = &input.deformation_gradient;
        let gradient = [
            f[0][0] - 1.0,
            f[1][1] - 1.0,
            f[2][2] - 1.0,
            f[0][1],
            f[0][2],
            f[1][2],
        ];
        state[0] = input.committed.state[0] + 1.0;
        state[1] = input.time.total;
        Ok(MaterialResponse {
            stress: std::array::from_fn(|i| gradient[i] + input.committed.stress[i]),
            tangent: [[0.0; 6]; 6],
        })
    }
}

/// The displacements of the homogeneous displacement gradient `gradient`.
fn homogeneous(kind: ElementType, coords: &[[f64; 3]], gradient: [[f64; 3]; 3]) -> Vec<f64> {
    displacements(kind, coords, |x| {
        gradient.map(|row| (0..3).map(|j| row[j] * x[j]).sum::<f64>())
    })
}

#[test]
fn a_law_receives_the_deformation_gradient_the_time_and_the_committed_point_of_each_point() {
    let gradient = [[0.01, 0.02, 0.03], [0.0, -0.02, 0.04], [0.0, 0.0, 0.05]];
    let expected = [0.01, -0.02, 0.05, 0.02, 0.03, 0.04];
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.1);
        let u = homogeneous(kind, &coords, gradient);
        let mut evaluation = Evaluation::new(&Echo, Kinematics::Small);
        evaluation.time.total = 3.5;
        let first = element_state(kind, &coords, &u, &evaluation).unwrap();
        for point in &first.points {
            for (actual, expected) in point.stress.iter().zip(expected) {
                assert!((actual - expected).abs() < 1e-12, "{kind:?}: {point:?}");
            }
            assert_eq!(point.state, [1.0, 3.5], "{kind:?}");
        }
        evaluation.committed = Some(&first.points);
        let second = element_state(kind, &coords, &u, &evaluation).unwrap();
        for point in &second.points {
            for (actual, expected) in point.stress.iter().zip(expected) {
                assert!(
                    (actual - 2.0 * expected).abs() < 1e-12,
                    "{kind:?}: {point:?}"
                );
            }
            assert_eq!(point.state, [2.0, 3.5], "{kind:?}");
        }
    }
}

#[test]
fn a_linear_first_iteration_takes_the_tangent_at_the_start_and_the_stress_of_the_change() {
    use crate::material::tangent_check::input_at;
    use crate::model::Hyperelastic;

    // A law whose tangent changes with the strain.
    let law = Hyperelastic::NeoHooke {
        c10: 1.92505,
        d1: 0.026,
    };
    let start = [[0.1, 0.02, 0.0], [0.0, -0.05, 0.03], [0.01, 0.0, 0.08]];
    let change = [[0.02, 0.0, 0.01], [0.03, 0.01, 0.0], [0.0, -0.02, 0.04]];
    // Engineering shear; `quadratic` adds the terms of the Green-Lagrange strain.
    let strain = |g: [[f64; 3]; 3], quadratic: f64| {
        let component = |i: usize, j: usize| {
            let products: f64 = (0..3).map(|k| g[k][i] * g[k][j]).sum();
            g[i][j] + g[j][i] + quadratic * products
        };
        [
            component(0, 0) / 2.0,
            component(1, 1) / 2.0,
            component(2, 2) / 2.0,
            component(0, 1),
            component(0, 2),
            component(1, 2),
        ]
    };
    let tangent = law
        .evaluate(&input_at(strain(start, 1.0), Kinematics::Small), &mut [])
        .unwrap()
        .tangent;
    let change_strain = strain(change, 0.0);
    let expected = tangent.map(|row| {
        row.iter()
            .zip(&change_strain)
            .map(|(a, b)| a * b)
            .sum::<f64>()
    });
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.1);
        let displacements_at_start = homogeneous(kind, &coords, start);
        let evaluation = Evaluation {
            response: Response::Elastic,
            linear_from: Some(&displacements_at_start),
            ..Evaluation::new(&law, Kinematics::Small)
        };
        let u = homogeneous(kind, &coords, change);
        let state = element_state(kind, &coords, &u, &evaluation).unwrap();
        for point in &state.points {
            for (actual, expected) in point.stress.iter().zip(expected) {
                assert!((actual - expected).abs() < 1e-11, "{kind:?}: {point:?}");
            }
        }
    }
}

/// A law that cannot integrate a strain above its limit: it asks for a cutback by a factor
/// that falls with the strain, or stops the run.
struct Limited {
    stops: bool,
}

impl MaterialLaw for Limited {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let strain = input.strain[0];
        let elastic = linear_elastic(steel()).evaluate(input, &mut [])?;
        if strain <= 0.01 {
            return Ok(elastic);
        }
        Err(if self.stops {
            LawFailure::Stop("no solution".to_string())
        } else {
            LawFailure::CutBack {
                factor: 0.0025 / strain,
                response: Box::new(elastic),
            }
        })
    }
}

#[test]
fn an_element_reports_the_smallest_cutback_its_laws_ask_for() {
    let law = Limited { stops: false };
    let evaluation = Evaluation::new(&law, Kinematics::Small);
    let (coords, _) = element(ElementType::C3D8, 0.0);
    let stretch = |strain: f64| {
        let mut gradient = [[0.0; 3]; 3];
        gradient[0][0] = strain;
        homogeneous(ElementType::C3D8, &coords, gradient)
    };
    let within = element_state(ElementType::C3D8, &coords, &stretch(0.005), &evaluation).unwrap();
    assert_eq!(within.cut_back, None);
    // A strain growing along x: the point with the largest strain asks for the smallest factor.
    let u: Vec<f64> = coords
        .iter()
        .flat_map(|x| [0.05 * (x[0] - SHIFT[0]).powi(2), 0.0, 0.0])
        .collect();
    let beyond = element_state(ElementType::C3D8, &coords, &u, &evaluation).unwrap();
    let largest = beyond
        .points
        .iter()
        .fold(0.0_f64, |m, point| m.max(point.strain[0]));
    assert!(largest > 0.01);
    let factor = beyond.cut_back.expect("a cutback request");
    assert!((factor - 0.0025 / largest).abs() < 1e-12, "{factor}");
    assert_eq!(beyond.points.len(), 8);
}

/// A law with half the stiffness of steel that cannot integrate a strain above its limit: it
/// then asks for a cutback and gives the response of steel meanwhile.
struct SoftUntilItsLimit;

impl MaterialLaw for SoftUntilItsLimit {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let elastic = linear_elastic(steel()).evaluate(input, &mut [])?;
        if input.strain[0] > 0.01 {
            return Err(LawFailure::CutBack {
                factor: 0.25,
                response: Box::new(elastic),
            });
        }
        Ok(MaterialResponse {
            stress: elastic.stress.map(|s| 0.5 * s),
            tangent: elastic.tangent.map(|row| row.map(|c| 0.5 * c)),
        })
    }
}

#[test]
fn a_point_whose_law_asks_for_a_cutback_takes_the_tangent_of_the_point_before_it() {
    let law = SoftUntilItsLimit;
    let evaluation = Evaluation::new(&law, Kinematics::Small);
    let (coords, _) = element(ElementType::C3D8, 0.0);
    // A strain growing along x: some points are beyond the limit, and the first is not.
    let u: Vec<f64> = coords
        .iter()
        .flat_map(|x| [0.05 * (x[0] - SHIFT[0]).powi(2), 0.0, 0.0])
        .collect();
    let state = element_state(ElementType::C3D8, &coords, &u, &evaluation).unwrap();
    let beyond: Vec<bool> = state.points.iter().map(|p| p.strain[0] > 0.01).collect();
    assert!(!beyond[0] && beyond.contains(&true), "{beyond:?}");
    assert_eq!(state.cut_back, Some(0.25));
    // So the tangent of the element is the one of the soft law at every point.
    let steel = stiffness(ElementType::C3D8, &coords, &steel(), 0.0).unwrap();
    for (actual, steel) in state.tangent.values.iter().zip(&steel.values) {
        assert!((actual - 0.5 * steel).abs() < 1e-9 * YOUNGS_MODULUS);
    }
}

#[test]
fn a_first_point_whose_law_asks_for_a_cutback_takes_the_tangent_handed_to_the_element() {
    let law = SoftUntilItsLimit;
    let (coords, _) = element(ElementType::C3D8, 0.0);
    // Every point is beyond the limit, so each goes on with the tangent of the one before.
    let mut gradient = [[0.0; 3]; 3];
    gradient[0][0] = 0.02;
    let u = homogeneous(ElementType::C3D8, &coords, gradient);
    let quarter = steel().map(|row| row.map(|c| 0.25 * c));
    let evaluation = Evaluation {
        previous_tangent: Some(&quarter),
        ..Evaluation::new(&law, Kinematics::Small)
    };
    let state = element_state(ElementType::C3D8, &coords, &u, &evaluation).unwrap();
    assert_eq!(state.cut_back, Some(0.25));
    let steel = stiffness(ElementType::C3D8, &coords, &steel(), 0.0).unwrap();
    for (actual, steel) in state.tangent.values.iter().zip(&steel.values) {
        assert!((actual - 0.25 * steel).abs() < 1e-9 * YOUNGS_MODULUS);
    }
}

#[test]
fn a_law_that_stops_the_run_fails_the_element_with_its_message() {
    let law = Limited { stops: true };
    let evaluation = Evaluation::new(&law, Kinematics::Small);
    let (coords, _) = element(ElementType::C3D8, 0.0);
    let mut gradient = [[0.0; 3]; 3];
    gradient[0][0] = 0.02;
    let u = homogeneous(ElementType::C3D8, &coords, gradient);
    let error = element_state(ElementType::C3D8, &coords, &u, &evaluation)
        .err()
        .expect("the element fails");
    assert_eq!(error, "no solution");
}

#[test]
fn the_linear_first_iteration_keeps_the_stress_of_a_law_that_undoes_nlgeom() {
    // A rigid turn as the displacement change: its linear strain is not zero, so the tangent
    // times that strain gives forces, while the stress of the law is zero (ccx nlgeom_undo).
    let turn = rotation([0.0, 0.0, 1.0], 0.3);
    let gradient = std::array::from_fn(|i| std::array::from_fn(|j| turn[i][j] - IDENTITY[i][j]));
    let constants = [YOUNGS_MODULUS, 0.3];
    let undoing = crate::material::user::law("UNDO_NLGEOM_LIN_ISO_EL", &constants).unwrap();
    let plain = crate::material::user::law("LIN_ISO_EL", &constants).unwrap();
    for kind in ElementType::all() {
        let (coords, _) = element(kind, 0.1);
        let u = homogeneous(kind, &coords, gradient);
        let undeformed = vec![0.0; u.len()];
        let forces = |law: &dyn MaterialLaw| {
            let evaluation = Evaluation {
                response: Response::Elastic,
                linear_from: Some(&undeformed),
                ..Evaluation::new(law, Kinematics::Small)
            };
            element_state(kind, &coords, &u, &evaluation)
                .unwrap()
                .forces
        };
        let scale = max_abs(&forces(plain.as_ref()));
        assert!(scale > 1.0, "{kind:?}: {scale}");
        let kept = max_abs(&forces(undoing.as_ref()));
        assert!(kept < 1e-9 * scale, "{kind:?}: {kept} against {scale}");
    }
}
