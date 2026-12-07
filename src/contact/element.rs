//! The contact element of surface-to-surface penalty contact (ccx springforc_f2f.f,
//! springstiff_f2f.f): one slave integration point and the master face opposite to it.
//!
//! The location in both faces, the master normal and the area the point stands for are fixed
//! for the increment, so the clearance is linear in the nodal positions and the tangent
//! does not depend on them.

use crate::elements::{ElementStiffness, FaceShape, face_sample};
use crate::material::dot;

/// What a contact element is evaluated from, besides the positions of its nodes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct ContactPoint {
    pub slave_shape: FaceShape,
    /// Natural coordinates of the integration point in the slave face.
    pub slave_natural: [f64; 2],
    pub master_shape: FaceShape,
    /// Natural coordinates of its projection onto the master face at the start of the
    /// increment.
    pub master_natural: [f64; 2],
    /// Unit normal of the master face there, pointing out of the master body.
    pub normal: [f64; 3],
    /// The slave area the point stands for (ccx `springarea(1)`).
    pub area: f64,
    /// What is left of the initial penetration (negative), which ccx takes off over the first
    /// step: it is subtracted from the clearance (`springarea(2) * (1 - reltime)`).
    pub penetration: f64,
    /// Slope of the linear pressure-overclosure.
    pub slope: f64,
}

/// A contact element at given nodal positions.
pub(super) struct ContactElementState {
    pub clearance: f64,
    /// Contact pressure; negative (tension) while the element exists with a positive
    /// clearance.
    pub pressure: f64,
    /// Energy of the spring: half the force times the clearance.
    pub energy: f64,
    /// Internal forces, node-major: master nodes, then slave nodes.
    pub forces: Vec<f64>,
    /// Their derivative by the nodal positions, in the same order.
    pub tangent: ElementStiffness,
}

impl ContactPoint {
    /// The distance of the slave point from the master face along the normal at the current
    /// positions of the master and slave face nodes; negative when it penetrates.
    pub fn clearance(&self, master: &[[f64; 3]], slave: &[[f64; 3]]) -> f64 {
        let on_slave = face_sample(self.slave_shape, slave, self.slave_natural, 1.0);
        let on_master = face_sample(self.master_shape, master, self.master_natural, 1.0);
        self.clearance_between(on_slave.position, on_master.position)
    }

    fn clearance_between(&self, slave: [f64; 3], master: [f64; 3]) -> f64 {
        let apart = std::array::from_fn(|i| slave[i] - master[i]);
        dot(apart, self.normal) - self.penetration
    }

    pub fn state(&self, master: &[[f64; 3]], slave: &[[f64; 3]]) -> ContactElementState {
        let on_slave = face_sample(self.slave_shape, slave, self.slave_natural, 1.0);
        let on_master = face_sample(self.master_shape, master, self.master_natural, 1.0);
        let clearance = self.clearance_between(on_slave.position, on_master.position);
        let stiffness = self.area * self.slope;
        // The force on the slave point: along the normal into the master while it penetrates.
        let force = stiffness * clearance;
        // The slave point moves with the slave nodes, its projection with the master nodes.
        let weights: Vec<f64> = on_master
            .shape
            .iter()
            .map(|n| -n)
            .chain(on_slave.shape.iter().copied())
            .collect();
        let size = 3 * weights.len();
        let mut forces = Vec::with_capacity(size);
        for weight in &weights {
            forces.extend(self.normal.map(|n| weight * force * n));
        }
        let mut values = vec![0.0; size * size];
        for (a, weight_a) in weights.iter().enumerate() {
            for (b, weight_b) in weights.iter().enumerate() {
                for i in 0..3 {
                    for j in 0..3 {
                        values[(3 * a + i) * size + 3 * b + j] =
                            weight_a * weight_b * stiffness * self.normal[i] * self.normal[j];
                    }
                }
            }
        }
        ContactElementState {
            clearance,
            pressure: -self.slope * clearance,
            energy: force * clearance / 2.0,
            forces,
            tangent: ElementStiffness { size, values },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contact::test_faces::{self, ALL_SHAPES};

    /// A slave face of `slave` shape above a master face of `master` shape, both warped, with
    /// the slave point 0.01 inside the master.
    fn element(
        slave: FaceShape,
        master: FaceShape,
    ) -> (ContactPoint, Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let master_nodes = test_faces::warped(master);
        let slave_nodes: Vec<[f64; 3]> = test_faces::warped(slave)
            .into_iter()
            .map(|[x, y, z]| [x + 0.02, y - 0.01, 0.1 - z])
            .collect();
        let normal = [0.1, -0.2, 0.97];
        let length = dot(normal, normal).sqrt();
        let point = ContactPoint {
            slave_shape: slave,
            slave_natural: test_faces::interior_points(slave)[0],
            master_shape: master,
            master_natural: test_faces::interior_points(master)[1],
            normal: normal.map(|n| n / length),
            area: 0.3,
            penetration: -0.004,
            slope: 2.0e4,
        };
        (point, master_nodes, slave_nodes)
    }

    fn state_at(
        point: &ContactPoint,
        master: &[[f64; 3]],
        positions: &[f64],
    ) -> ContactElementState {
        let nodes: Vec<[f64; 3]> = positions.chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
        point.state(&nodes[..master.len()], &nodes[master.len()..])
    }

    #[test]
    fn the_force_is_the_pressure_on_the_area_along_the_master_normal() {
        // A unit square slave face 0.01 below a unit square master face in the plane z = 0.
        let master = test_faces::flat(FaceShape::Quad4);
        let slave: Vec<[f64; 3]> = master.iter().map(|&[x, y, _]| [x, y, -0.01]).collect();
        let point = ContactPoint {
            slave_shape: FaceShape::Quad4,
            slave_natural: [0.0, 0.0],
            master_shape: FaceShape::Quad4,
            master_natural: [0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            area: 0.5,
            penetration: 0.0,
            slope: 1000.0,
        };
        let state = point.state(&master, &slave);
        assert!((point.clearance(&master, &slave) + 0.01).abs() < 1e-15);
        assert!((state.pressure - 10.0).abs() < 1e-12);
        // Pressure 10 on area 0.5: 5 in total, a quarter per node; the internal force on a
        // slave node points into the master (+z here is out of the master, the slave is
        // below the face), on a master node the other way.
        for node in 0..8 {
            let expected = if node < 4 { 1.25 } else { -1.25 };
            let force = &state.forces[3 * node..3 * node + 3];
            assert!(force[0].abs() < 1e-12 && force[1].abs() < 1e-12);
            assert!(
                (force[2] - expected).abs() < 1e-12,
                "node {node}: {force:?}"
            );
        }
    }

    #[test]
    fn an_initial_penetration_that_is_still_left_counts_as_clearance() {
        let (mut point, master, slave) = element(FaceShape::Quad4, FaceShape::Quad4);
        point.penetration = 0.0;
        let full = point.clearance(&master, &slave);
        point.penetration = -0.004;
        assert!((point.clearance(&master, &slave) - (full + 0.004)).abs() < 1e-15);
    }

    #[test]
    fn the_forces_are_in_equilibrium() {
        for slave in ALL_SHAPES {
            for master in ALL_SHAPES {
                let (point, master_nodes, slave_nodes) = element(slave, master);
                let state = point.state(&master_nodes, &slave_nodes);
                for direction in 0..3 {
                    let total: f64 = state.forces.iter().skip(direction).step_by(3).sum();
                    let largest = state.forces.iter().fold(0.0_f64, |m, f| m.max(f.abs()));
                    assert!(largest > 1.0, "{slave:?} on {master:?}: no force");
                    assert!(total.abs() < 1e-12 * largest, "{slave:?} on {master:?}");
                }
            }
        }
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_forces_for_each_face_shape() {
        for slave in ALL_SHAPES {
            for master in ALL_SHAPES {
                let (point, master_nodes, slave_nodes) = element(slave, master);
                let positions: Vec<f64> = master_nodes
                    .iter()
                    .chain(&slave_nodes)
                    .flatten()
                    .copied()
                    .collect();
                let state = state_at(&point, &master_nodes, &positions);
                let size = positions.len();
                assert_eq!(state.tangent.size, size);
                let scale = state
                    .tangent
                    .values
                    .iter()
                    .fold(0.0_f64, |m, k| m.max(k.abs()));
                let h = 1e-6;
                for column in 0..size {
                    let shifted = |sign: f64| {
                        let mut moved = positions.clone();
                        moved[column] += sign * h;
                        state_at(&point, &master_nodes, &moved).forces
                    };
                    let (plus, minus) = (shifted(1.0), shifted(-1.0));
                    for row in 0..size {
                        let difference = (plus[row] - minus[row]) / (2.0 * h);
                        let tangent = state.tangent.get(row, column);
                        assert!(
                            (difference - tangent).abs() <= 1e-7 * scale,
                            "{slave:?} on {master:?}, ({row}, {column}): {difference} vs {tangent}"
                        );
                    }
                }
            }
        }
    }
}
