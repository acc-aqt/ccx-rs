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
    /// What holds the point in the tangential directions, if anything does.
    pub stick: Option<Stick>,
}

/// The tangential spring of a contact point that sticks (ccx springforc_f2f.f with
/// `*FRICTION`): its force is the stick slope times the area times the tangential
/// displacement of the slave point against the master face since contact began.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Stick {
    /// Stick slope of `*FRICTION`.
    pub slope: f64,
    /// The slave point less its projection onto the master face in the undeformed model:
    /// the relative displacement is what the two are apart now, less this.
    pub undeformed_apart: [f64; 3],
    /// The state at the start of the increment.
    pub start: PointState,
}

/// The state variables of a contact point (ccx `xstate(1..9)` of a contact spring element).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(super) struct PointState {
    /// The part of the tangential displacement that was slid (ccx `tp`); zero while the
    /// point has only ever stuck.
    pub slid: [f64; 3],
    /// Displacement of the slave point less that of its projection onto the master face.
    pub relative: [f64; 3],
    /// The tangential displacement: the changes of `relative` of all increments, each less
    /// its part along the master normal of its increment.
    pub tangential: [f64; 3],
}

impl PointState {
    pub const SIZE: usize = 9;

    pub fn values(&self) -> [f64; Self::SIZE] {
        let mut values = [0.0; Self::SIZE];
        let parts = [self.slid, self.relative, self.tangential];
        values.copy_from_slice(parts.as_flattened());
        values
    }

    pub fn from_values(values: [f64; Self::SIZE]) -> Self {
        let part = |i: usize| [values[3 * i], values[3 * i + 1], values[3 * i + 2]];
        PointState {
            slid: part(0),
            relative: part(1),
            tangential: part(2),
        }
    }
}

/// A contact element at given nodal positions.
pub(super) struct ContactElementState {
    pub clearance: f64,
    /// Contact pressure; negative (tension) while the element exists with a positive
    /// clearance.
    pub pressure: f64,
    /// The tangential displacement along the two tangential directions of the master
    /// normal (ccx `cstr(2..3)`).
    pub slip: [f64; 2],
    /// The shear stress along them (ccx `cstr(5..6)`).
    pub shear: [f64; 2],
    /// Energy of the spring: half the force times the clearance, and half the shear force
    /// times the tangential displacement it stands for.
    pub energy: f64,
    /// The state variables at these positions; zero without a tangential spring.
    pub point: PointState,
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
        let normal = self.normal;
        // The internal force of the slave point: along the normal out of the master while
        // it penetrates.
        let mut force = normal.map(|n| stiffness * clearance * n);
        let mut energy = stiffness * clearance * clearance / 2.0;
        // Its derivative by the position of the slave point.
        let mut stiffnesses: [[f64; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| stiffness * normal[i] * normal[j]));
        let (mut slip, mut shear, mut point) = ([0.0; 2], [0.0; 2], PointState::default());
        if let Some(stick) = &self.stick {
            let tangential_stiffness = stick.slope * self.area;
            let relative: [f64; 3] = std::array::from_fn(|i| {
                on_slave.position[i] - on_master.position[i] - stick.undeformed_apart[i]
            });
            let change: [f64; 3] = std::array::from_fn(|i| relative[i] - stick.start.relative[i]);
            let along = dot(change, normal);
            let tangential: [f64; 3] =
                std::array::from_fn(|i| stick.start.tangential[i] + change[i] - along * normal[i]);
            let slid = stick.start.slid;
            let elastic: [f64; 3] = std::array::from_fn(|i| tangential[i] - slid[i]);
            let shear_force = elastic.map(|t| tangential_stiffness * t);
            for i in 0..3 {
                force[i] += shear_force[i];
                for j in 0..3 {
                    let identity = if i == j { 1.0 } else { 0.0 };
                    stiffnesses[i][j] += tangential_stiffness * (identity - normal[i] * normal[j]);
                }
            }
            let directions = tangential_directions(normal);
            slip = directions.map(|t| dot(tangential, t));
            shear = directions.map(|t| dot(shear_force, t) / self.area);
            energy += tangential_stiffness * dot(elastic, elastic) / 2.0;
            point = PointState {
                slid,
                relative,
                tangential,
            };
        }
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
            forces.extend(force.map(|f| weight * f));
        }
        let mut values = vec![0.0; size * size];
        for (a, weight_a) in weights.iter().enumerate() {
            for (b, weight_b) in weights.iter().enumerate() {
                for i in 0..3 {
                    for j in 0..3 {
                        values[(3 * a + i) * size + 3 * b + j] =
                            weight_a * weight_b * stiffnesses[i][j];
                    }
                }
            }
        }
        ContactElementState {
            clearance,
            pressure: -self.slope * clearance,
            slip,
            shear,
            energy,
            point,
            forces,
            tangent: ElementStiffness { size, values },
        }
    }
}

/// The two tangential directions ccx reports slips and shear stresses along
/// (springforc_f2f.f): the first is the global x axis less its part along the normal, or the
/// z axis where the normal is the x axis; the second completes the right-handed triad.
fn tangential_directions(normal: [f64; 3]) -> [[f64; 3]; 2] {
    let axis = if 1.0 - normal[0].abs() < 1.5231e-6 {
        2
    } else {
        0
    };
    let mut first: [f64; 3] = std::array::from_fn(|i| -normal[axis] * normal[i]);
    first[axis] += 1.0;
    let length = dot(first, first).sqrt();
    let first = first.map(|t| t / length);
    let second = [
        normal[1] * first[2] - normal[2] * first[1],
        normal[2] * first[0] - normal[0] * first[2],
        normal[0] * first[1] - normal[1] * first[0],
    ];
    [first, second]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contact::test_faces::{self, ALL_SHAPES};

    /// A contact point with the positions of its master and its slave face nodes.
    type Element = (ContactPoint, Vec<[f64; 3]>, Vec<[f64; 3]>);

    /// A slave face of `slave` shape above a master face of `master` shape, both warped, with
    /// the slave point 0.01 inside the master.
    fn element(slave: FaceShape, master: FaceShape) -> Element {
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
            stick: None,
        };
        (point, master_nodes, slave_nodes)
    }

    /// `element` without and with a tangential spring that starts the increment displaced.
    fn elements(slave: FaceShape, master: FaceShape) -> [Element; 2] {
        let frictionless = element(slave, master);
        let mut sticking = frictionless.clone();
        sticking.0.stick = Some(Stick {
            slope: 3.0e4,
            undeformed_apart: [0.01, -0.02, 0.03],
            start: PointState {
                slid: [0.0; 3],
                relative: [0.002, 0.001, -0.003],
                tangential: [0.004, -0.001, 0.0005],
            },
        });
        [frictionless, sticking]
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
            stick: None,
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
                for (point, master_nodes, slave_nodes) in elements(slave, master) {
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
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_forces_for_each_face_shape() {
        for slave in ALL_SHAPES {
            for master in ALL_SHAPES {
                for (point, master_nodes, slave_nodes) in elements(slave, master) {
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

    /// A unit square slave face on a unit square master face in the plane z = 0, tied with
    /// the stick slope 2000 on the area 0.5.
    fn tied_squares(start: PointState) -> (ContactPoint, Vec<[f64; 3]>) {
        let master = test_faces::flat(FaceShape::Quad4);
        let point = ContactPoint {
            slave_shape: FaceShape::Quad4,
            slave_natural: [0.0, 0.0],
            master_shape: FaceShape::Quad4,
            master_natural: [0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            area: 0.5,
            penetration: 0.0,
            slope: 1000.0,
            stick: Some(Stick {
                slope: 2000.0,
                undeformed_apart: [0.0; 3],
                start,
            }),
        };
        (point, master)
    }

    fn moved(nodes: &[[f64; 3]], by: [f64; 3]) -> Vec<[f64; 3]> {
        let moved = nodes.iter().map(|x| std::array::from_fn(|i| x[i] + by[i]));
        moved.collect()
    }

    fn assert_close(actual: &[f64], expected: &[f64]) {
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() < 1e-12, "{actual:?} vs {expected:?}");
        }
    }

    #[test]
    fn a_sticking_point_is_held_against_sliding_and_against_opening() {
        let (point, master) = tied_squares(PointState::default());
        // The slave face slid by 0.003 along x and -0.001 along y, and lifted off by 0.002.
        let slave = moved(&master, [0.003, -0.001, 0.002]);

        let state = point.state(&master, &slave);

        // Tension 1000 * 0.002; shear stress 2000 times the tangential displacement.
        assert_close(&[state.clearance, state.pressure], &[0.002, -2.0]);
        assert_close(&state.slip, &[0.003, -0.001]);
        assert_close(&state.shear, &[6.0, -2.0]);
        // The internal force of the slave point is the stress on the area 0.5, along the
        // displacement: a quarter per slave node, the opposite on the master nodes.
        for node in 0..8 {
            let sign = if node < 4 { -1.0 } else { 1.0 };
            let expected = [6.0, -2.0, 2.0].map(|stress| sign * stress * 0.5 / 4.0);
            assert_close(&state.forces[3 * node..3 * node + 3], &expected);
        }
        // Half of force times displacement in the three directions.
        let energy = 0.5 * 0.5 * (2.0 * 0.002 + 6.0 * 0.003 + 2.0 * 0.001);
        assert_close(&[state.energy], &[energy]);
        assert_close(&state.point.relative, &[0.003, -0.001, 0.002]);
        assert_close(&state.point.tangential, &[0.003, -0.001, 0.0]);
        assert_eq!(state.point.slid, [0.0; 3]);
    }

    #[test]
    fn the_tangential_displacement_goes_on_from_the_start_of_the_increment() {
        // At the start of the increment the points were (0.001, 0.002, 0.0005) apart, of
        // which an earlier increment with another normal counted (0.0015, 0.002, 0.0001) as
        // tangential.
        let start = PointState {
            slid: [0.0; 3],
            relative: [0.001, 0.002, 0.0005],
            tangential: [0.0015, 0.002, 0.0001],
        };
        let (point, master) = tied_squares(start);
        let slave = moved(&master, [0.003, 0.002, 0.0015]);

        let state = point.state(&master, &slave);

        // Only the change in the increment is split by the normal of the increment.
        assert_close(&state.point.tangential, &[0.0035, 0.002, 0.0001]);
        assert_close(&state.slip, &[0.0035, 0.002]);
        assert_close(&state.shear, &[7.0, 4.0]);
    }

    #[test]
    fn the_displacement_is_measured_from_where_the_points_are_in_the_undeformed_model() {
        let (mut point, master) = tied_squares(PointState::default());
        let stick = point.stick.as_mut().unwrap();
        stick.undeformed_apart = [0.25, 0.0, 0.0];
        let slave = moved(&master, [0.25, 0.001, 0.0]);

        let state = point.state(&master, &slave);

        assert_close(&state.slip, &[0.0, 0.001]);
    }

    #[test]
    fn slips_and_shear_stresses_are_reported_along_the_directions_of_ccx() {
        // x less its part along the normal, and normal x first.
        let [first, second] = tangential_directions([0.0, 0.6, 0.8]);
        assert_close(&first, &[1.0, 0.0, 0.0]);
        assert_close(&second, &[0.0, 0.8, -0.6]);
        // Where the normal is the x axis: z, and normal x first.
        let [first, second] = tangential_directions([-1.0, 0.0, 0.0]);
        assert_close(&first, &[0.0, 0.0, 1.0]);
        assert_close(&second, &[0.0, 1.0, 0.0]);
    }
}
