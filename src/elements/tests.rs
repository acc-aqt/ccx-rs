use super::*;
use crate::material::{cross, isotropic};
use crate::model::{IsotropicElastic, RotationAxis};

const YOUNGS_MODULUS: f64 = 210_000.0;

fn steel() -> ElasticityMatrix {
    isotropic(IsotropicElastic {
        youngs_modulus: YOUNGS_MODULUS,
        poissons_ratio: 0.3,
    })
}

/// Corner nodes of the reference element in ccx node order, and its volume.
fn reference_corners(kind: ElementType) -> (Vec<[f64; 3]>, f64) {
    match kind {
        ElementType::C3D8 | ElementType::C3D8R | ElementType::C3D20 | ElementType::C3D20R => (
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
    for &[a, b] in midside_edges(kind) {
        coords.push(std::array::from_fn(|i| 0.5 * (coords[a][i] + coords[b][i])));
    }
    assert_eq!(coords.len(), kind.node_count());
    (coords, reference_volume * stretch_determinant())
}

fn unit(axis: usize) -> [f64; 3] {
    std::array::from_fn(|i| f64::from(i == axis))
}

fn rigid_body_modes(coords: &[[f64; 3]]) -> Vec<Vec<f64>> {
    let translations = (0..3).map(|axis| coords.iter().flat_map(|_| unit(axis)).collect());
    let rotations = (0..3).map(|axis| coords.iter().flat_map(|x| cross(unit(axis), *x)).collect());
    translations.chain(rotations).collect()
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

#[test]
fn rigid_body_motions_produce_no_elastic_forces() {
    for kind in ElementType::ALL {
        let (coords, _) = element(kind, 0.15);
        let k = stiffness(kind, &coords, &steel(), YOUNGS_MODULUS).unwrap();
        let scale = k.values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (mode, u) in rigid_body_modes(&coords).iter().enumerate() {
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
    for kind in ElementType::ALL {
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
    for kind in ElementType::ALL {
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
    for kind in ElementType::ALL {
        let (coords, volume) = element(kind, 0.0);
        let mut moment = [[0.0; 3]; 3];
        for face in 1..=kind.face_count() {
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

fn reference_element(kind: ElementType) -> Vec<[f64; 3]> {
    let (mut coords, _) = reference_corners(kind);
    for &[a, b] in midside_edges(kind) {
        coords.push(std::array::from_fn(|i| 0.5 * (coords[a][i] + coords[b][i])));
    }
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
    for kind in ElementType::ALL {
        let (coords, _) = element(kind, 0.0);
        let reference = integration_point_coordinates(kind, &reference_element(kind));
        let mapped: Vec<_> = reference.into_iter().map(affine).collect();
        let got = integration_point_coordinates(kind, &coords);
        assert_points_eq(kind, &got, &mapped);
        let u = vec![0.0; 3 * coords.len()];
        assert_eq!(
            got.len(),
            strains(kind, &coords, &u).unwrap().len(),
            "{kind:?}"
        );
    }
}
