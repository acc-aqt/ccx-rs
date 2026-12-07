//! The contact element of surface-to-surface penalty contact (ccx springforc_f2f.f,
//! springstiff_f2f.f): one slave integration point and the master face opposite to it.
//!
//! The location in both faces, the master normal and the area the point stands for are fixed
//! for the increment, so the clearance is linear in the nodal positions; without friction
//! the tangent does not depend on them.
//!
//! With friction the point also carries a shear force along the master face. It grows with
//! the relative tangential displacement since the point last slid, by the stick slope, up to
//! the friction coefficient times the normal force; beyond that the point slides and what it
//! slid is kept. The tangent of a sliding point is unsymmetric: the shear force follows the
//! normal force, the normal force not the shear.

use crate::elements::{ElementStiffness, FaceShape, face_sample};
use crate::material::{cross, dot};
use crate::model::Friction;

/// What a contact element is evaluated from, besides its nodes.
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
    pub friction: Option<Friction>,
}

/// The nodes of a face: where they are and how far they moved from the undeformed mesh.
pub(super) struct FaceNodes {
    pub positions: Vec<[f64; 3]>,
    pub displacements: Vec<[f64; 3]>,
}

/// The friction state of a slave integration point (ccx `xstate(1..9)` of a contact spring).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct SlipState {
    /// What the point slid so far (ccx `tp`, the plastic slip).
    pub slid: [f64; 3],
    /// The displacement of the slave point minus that of its projection on the master face.
    /// Zero for a point that had no contact element, which is how ccx tells.
    pub relative: [f64; 3],
    /// The relative tangential displacement: `relative` without its parts along the master
    /// normals, summed over the increments.
    pub tangential: [f64; 3],
}

impl SlipState {
    pub const SIZE: usize = 9;

    pub fn values(&self) -> [f64; Self::SIZE] {
        let [a, b, c] = [self.slid, self.relative, self.tangential];
        [a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]]
    }

    pub fn from_values(v: [f64; Self::SIZE]) -> Self {
        SlipState {
            slid: [v[0], v[1], v[2]],
            relative: [v[3], v[4], v[5]],
            tangential: [v[6], v[7], v[8]],
        }
    }

    /// Whether the point had a contact element when the state was stored (ccx
    /// gencontelem_f2f.f).
    pub fn in_contact(&self) -> bool {
        dot(self.relative, self.relative).sqrt() >= 1e-30
    }
}

/// A contact element at given nodal positions.
pub(super) struct ContactElementState {
    pub clearance: f64,
    /// Contact pressure; negative (tension) while the element exists with a positive
    /// clearance.
    pub pressure: f64,
    /// The relative tangential displacement along the two tangents of the master face.
    pub slip: [f64; 2],
    /// The shear stress along the two tangents.
    pub shear: [f64; 2],
    /// Energy of the spring: half the force times the clearance, plus with friction the
    /// elastic energy of the shear force.
    pub energy: f64,
    /// The friction state at these positions; all zero without friction.
    pub slip_state: SlipState,
    /// Internal forces, node-major: master nodes, then slave nodes.
    pub forces: Vec<f64>,
    /// Their derivative by the nodal positions, in the same order; not symmetric where the
    /// point slides.
    pub tangent: ElementStiffness,
}

/// The shear force on the slave point and what it adds to the tangent.
struct Shear {
    force: [f64; 3],
    /// Derivative of the force by the position of the slave point relative to its
    /// projection, row-major.
    tangent: [[f64; 3]; 3],
    energy: f64,
    state: SlipState,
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

    /// The element at the nodes of its master and slave face. `start` is the friction state
    /// of the point at the start of the increment; it is not used without friction.
    pub fn state(
        &self,
        master: &FaceNodes,
        slave: &FaceNodes,
        start: &SlipState,
    ) -> ContactElementState {
        let on_slave = face_sample(self.slave_shape, &slave.positions, self.slave_natural, 1.0);
        let on_master = face_sample(
            self.master_shape,
            &master.positions,
            self.master_natural,
            1.0,
        );
        let clearance = self.clearance_between(on_slave.position, on_master.position);
        let stiffness = self.area * self.slope;
        let n = self.normal;
        // The force on the slave point: along the normal into the master while it penetrates.
        let normal_force = stiffness * clearance;
        let mut force = n.map(|n| normal_force * n);
        let mut point_tangent: [[f64; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| stiffness * n[i] * n[j]));
        let mut energy = normal_force * clearance / 2.0;
        let (mut slip, mut shear_stress) = ([0.0; 2], [0.0; 2]);
        let mut slip_state = SlipState::default();
        if let Some(friction) = self.friction {
            // The displacement of the slave point relative to its projection.
            let moved = |nodes: &FaceNodes, shape: &[f64]| -> [f64; 3] {
                let mut moved = [0.0; 3];
                for (u, weight) in nodes.displacements.iter().zip(shape) {
                    for i in 0..3 {
                        moved[i] += weight * u[i];
                    }
                }
                moved
            };
            let of_slave = moved(slave, &on_slave.shape);
            let of_master = moved(master, &on_master.shape);
            let relative = std::array::from_fn(|i| of_slave[i] - of_master[i]);
            let shear = self.shear(&friction, normal_force.abs(), relative, start);
            for i in 0..3 {
                force[i] += shear.force[i];
                for j in 0..3 {
                    point_tangent[i][j] += shear.tangent[i][j];
                }
            }
            energy += shear.energy;
            let along = tangents(n);
            slip = along.map(|t| dot(shear.state.tangential, t));
            shear_stress = along.map(|t| dot(shear.force, t) / self.area);
            slip_state = shear.state;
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
                            weight_a * weight_b * point_tangent[i][j];
                    }
                }
            }
        }
        ContactElementState {
            clearance,
            pressure: -self.slope * clearance,
            slip,
            shear: shear_stress,
            energy,
            slip_state,
            forces,
            tangent: ElementStiffness { size, values },
        }
    }

    /// ccx springforc_f2f.f, springstiff_f2f.f: Coulomb friction at a point pressed on with
    /// `normal_force`, whose slave point moved by `relative` against its projection on the
    /// master face.
    fn shear(
        &self,
        friction: &Friction,
        normal_force: f64,
        relative: [f64; 3],
        start: &SlipState,
    ) -> Shear {
        let n = self.normal;
        let stiffness = friction.stick_slope * self.area;
        // What the point moved in this increment, without the part along the normal.
        let step: [f64; 3] = std::array::from_fn(|i| relative[i] - start.relative[i]);
        let along = dot(step, n);
        let tangential: [f64; 3] =
            std::array::from_fn(|i| start.tangential[i] + step[i] - along * n[i]);
        let elastic: [f64; 3] = std::array::from_fn(|i| tangential[i] - start.slid[i]);
        let stretch = dot(elastic, elastic).sqrt();
        let trial = stiffness * stretch;
        let limit = friction.coefficient * normal_force;
        let unit = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
        // d(tangential)/d(relative).
        let projector: [[f64; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| unit(i, j) - n[i] * n[j]));
        let mut state = SlipState {
            slid: start.slid,
            relative,
            tangential,
        };
        let (force, tangent, energy);
        if trial < limit || trial <= 0.0 {
            force = elastic.map(|e| stiffness * e);
            tangent = projector.map(|row| row.map(|p| stiffness * p));
            energy = trial * stretch / 2.0;
        } else {
            let direction = elastic.map(|e| e / stretch);
            let slides = (trial - limit) / stiffness;
            force = direction.map(|d| limit * d);
            state.slid = std::array::from_fn(|i| start.slid[i] + slides * direction[i]);
            // The limit follows the normal force, which grows with the penetration by the
            // normal stiffness. ccx takes this derivative also for a point in tension.
            let limit_slope = n.map(|n| -self.area * self.slope * n);
            let turning = stiffness * limit / trial;
            tangent = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let turn: f64 = (0..3)
                        .map(|l| {
                            turning * (unit(i, l) - direction[i] * direction[l]) * projector[l][j]
                        })
                        .sum();
                    turn + friction.coefficient * direction[i] * limit_slope[j]
                })
            });
            energy = limit * limit / (2.0 * stiffness);
        }
        Shear {
            force,
            tangent,
            energy,
            state,
        }
    }
}

/// The two tangents ccx gives a master face with unit normal `n`: the first is the global
/// x axis without its part along the normal, or the z axis where the normal is the x axis;
/// the second is the normal cross the first.
pub(crate) fn tangents(n: [f64; 3]) -> [[f64; 3]; 2] {
    let axis = if 1.0 - n[0].abs() < 1.5231e-6 { 2 } else { 0 };
    let first: [f64; 3] =
        std::array::from_fn(|i| if i == axis { 1.0 } else { 0.0 } - n[axis] * n[i]);
    let length = dot(first, first).sqrt();
    let first = first.map(|t| t / length);
    [first, cross(n, first)]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contact::test_faces::{self, ALL_SHAPES};

    /// Nodes at `positions` that have not moved.
    fn at_rest(positions: &[[f64; 3]]) -> FaceNodes {
        moved(positions, [0.0; 3])
    }

    /// Nodes at `reference` moved by `by`.
    fn moved(reference: &[[f64; 3]], by: [f64; 3]) -> FaceNodes {
        FaceNodes {
            positions: reference
                .iter()
                .map(|x| std::array::from_fn(|i| x[i] + by[i]))
                .collect(),
            displacements: vec![by; reference.len()],
        }
    }

    const NO_SLIP: SlipState = SlipState {
        slid: [0.0; 3],
        relative: [0.0; 3],
        tangential: [0.0; 3],
    };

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
            friction: None,
        };
        (point, master_nodes, slave_nodes)
    }

    /// The element whose nodes, at `reference` in the undeformed mesh (master nodes first),
    /// are at `positions`.
    fn state_at(
        point: &ContactPoint,
        master_count: usize,
        reference: &[f64],
        positions: &[f64],
        start: &SlipState,
    ) -> ContactElementState {
        let nodes = |values: &[f64]| -> Vec<[f64; 3]> {
            values.chunks(3).map(|p| [p[0], p[1], p[2]]).collect()
        };
        let displacements: Vec<f64> = positions
            .iter()
            .zip(reference)
            .map(|(x, r)| x - r)
            .collect();
        let (positions, displacements) = (nodes(positions), nodes(&displacements));
        let face = |range: std::ops::Range<usize>| FaceNodes {
            positions: positions[range.clone()].to_vec(),
            displacements: displacements[range].to_vec(),
        };
        point.state(
            &face(0..master_count),
            &face(master_count..positions.len()),
            start,
        )
    }

    /// Compares the tangent of the element at `positions` with central differences of its
    /// forces; returns the tangent.
    fn assert_tangent_is_the_derivative(
        point: &ContactPoint,
        master_count: usize,
        reference: &[f64],
        positions: &[f64],
        start: &SlipState,
        label: &str,
    ) -> ElementStiffness {
        let state = state_at(point, master_count, reference, positions, start);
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
                let mut moved = positions.to_vec();
                moved[column] += sign * h;
                state_at(point, master_count, reference, &moved, start).forces
            };
            let (plus, minus) = (shifted(1.0), shifted(-1.0));
            for row in 0..size {
                let difference = (plus[row] - minus[row]) / (2.0 * h);
                let tangent = state.tangent.get(row, column);
                assert!(
                    (difference - tangent).abs() <= 1e-7 * scale,
                    "{label}, ({row}, {column}): {difference} vs {tangent}"
                );
            }
        }
        state.tangent
    }

    fn flattened(master: &[[f64; 3]], slave: &[[f64; 3]]) -> Vec<f64> {
        master.iter().chain(slave).flatten().copied().collect()
    }

    /// A unit square slave face 0.01 below a unit square master face in the plane z = 0:
    /// pressure 10 on the area 0.5, so the normal force is 5. With `friction` the stick
    /// slope 200 gives the shear stiffness 100 and the coefficient 0.3 the limit 1.5.
    fn pressed_square(friction: bool) -> (ContactPoint, Vec<[f64; 3]>, Vec<[f64; 3]>) {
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
            friction: friction.then_some(Friction {
                coefficient: 0.3,
                stick_slope: 200.0,
            }),
        };
        (point, master, slave)
    }

    /// The total force on the slave nodes.
    fn force_on_slave(state: &ContactElementState, master_count: usize) -> [f64; 3] {
        let mut total = [0.0; 3];
        for node in state.forces[3 * master_count..].chunks(3) {
            for i in 0..3 {
                total[i] += node[i];
            }
        }
        total
    }

    fn assert_close(actual: [f64; 3], expected: [f64; 3]) {
        for i in 0..3 {
            assert!(
                (actual[i] - expected[i]).abs() < 1e-12,
                "{actual:?} vs {expected:?}"
            );
        }
    }

    #[test]
    fn the_force_is_the_pressure_on_the_area_along_the_master_normal() {
        let (point, master, slave) = pressed_square(false);
        let state = point.state(&at_rest(&master), &at_rest(&slave), &NO_SLIP);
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
        assert_eq!((state.slip, state.shear), ([0.0; 2], [0.0; 2]));
        assert_eq!(state.slip_state, NO_SLIP);
    }

    #[test]
    fn a_point_below_the_friction_limit_sticks_with_the_stick_slope() {
        let (point, master, slave) = pressed_square(true);
        // Shear stiffness 100 times 0.01: 1, below the limit 1.5.
        let state = point.state(
            &at_rest(&master),
            &moved(&slave, [0.01, 0.0, 0.0]),
            &NO_SLIP,
        );

        assert_close(force_on_slave(&state, 4), [1.0, 0.0, -5.0]);
        assert_close(force_on_slave(&state, 0), [0.0; 3]);
        assert!((state.slip[0] - 0.01).abs() < 1e-15 && state.slip[1] == 0.0);
        assert!((state.shear[0] - 2.0).abs() < 1e-12 && state.shear[1] == 0.0);
        assert_eq!(state.slip_state.slid, [0.0; 3]);
        assert_close(state.slip_state.tangential, [0.01, 0.0, 0.0]);
        assert_close(state.slip_state.relative, [0.01, 0.0, 0.0]);
        // Normal spring 5 * 0.01 / 2 and shear spring 1 * 0.01 / 2.
        assert!((state.energy - 0.03).abs() < 1e-14, "{}", state.energy);
    }

    #[test]
    fn a_point_beyond_the_friction_limit_slides_at_the_limit_along_its_displacement() {
        let (point, master, slave) = pressed_square(true);
        // 0.05 along (0.6, 0.8): the trial force 5 is above the limit 1.5.
        let state = point.state(
            &at_rest(&master),
            &moved(&slave, [0.03, 0.04, 0.0]),
            &NO_SLIP,
        );

        assert_close(force_on_slave(&state, 4), [0.9, 1.2, -5.0]);
        // The second tangent is the normal cross the first: z cross x = y.
        assert!((state.shear[0] - 1.8).abs() < 1e-12 && (state.shear[1] - 2.4).abs() < 1e-12);
        assert!((state.slip[0] - 0.03).abs() < 1e-15 && (state.slip[1] - 0.04).abs() < 1e-15);
        // What the spring cannot hold is slid: (5 - 1.5) / 100 along the displacement.
        assert_close(state.slip_state.slid, [0.021, 0.028, 0.0]);
        assert_close(state.slip_state.tangential, [0.03, 0.04, 0.0]);
    }

    #[test]
    fn a_point_that_slid_sticks_again_when_it_is_moved_back() {
        let (point, master, slave) = pressed_square(true);
        let slid = point
            .state(
                &at_rest(&master),
                &moved(&slave, [0.05, 0.0, 0.0]),
                &NO_SLIP,
            )
            .slip_state;
        assert_close(slid.slid, [0.035, 0.0, 0.0]);

        // Back by 0.01: the spring holds 100 * (0.04 - 0.035) = 0.5, still forwards.
        let state = point.state(&at_rest(&master), &moved(&slave, [0.04, 0.0, 0.0]), &slid);

        assert_close(force_on_slave(&state, 4), [0.5, 0.0, -5.0]);
        assert_eq!(state.slip_state.slid, slid.slid);
        assert_close(state.slip_state.tangential, [0.04, 0.0, 0.0]);
    }

    #[test]
    fn the_part_of_a_displacement_along_the_master_normal_is_no_slip() {
        let (point, master, slave) = pressed_square(true);
        let state = point.state(
            &at_rest(&master),
            &moved(&slave, [0.01, 0.0, 0.004]),
            &NO_SLIP,
        );

        assert_close(state.slip_state.tangential, [0.01, 0.0, 0.0]);
        assert_close(state.slip_state.relative, [0.01, 0.0, 0.004]);
        assert!(state.slip_state.in_contact());
        assert!(!NO_SLIP.in_contact());
    }

    #[test]
    fn the_tangents_of_a_master_face_start_from_the_x_axis_or_from_z_where_that_is_the_normal() {
        assert_eq!(
            tangents([0.0, 0.0, 1.0]),
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
        );
        assert_eq!(
            tangents([1.0, 0.0, 0.0]),
            [[0.0, 0.0, 1.0], [0.0, -1.0, 0.0]]
        );
        let n = [0.6, 0.0, 0.8];
        let [first, second] = tangents(n);
        assert_close(first, [0.8, 0.0, -0.6]);
        assert_close(second, [0.0, 1.0, 0.0]);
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
                let state = point.state(&at_rest(&master_nodes), &at_rest(&slave_nodes), &NO_SLIP);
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
                let positions = flattened(&master_nodes, &slave_nodes);
                assert_tangent_is_the_derivative(
                    &point,
                    master_nodes.len(),
                    &positions,
                    &positions,
                    &NO_SLIP,
                    &format!("{slave:?} on {master:?}"),
                );
            }
        }
    }

    /// The warped element with the friction coefficient `coefficient`, its slave face moved
    /// along the master face by `shift` from where the increment started with the state
    /// `start`.
    fn with_friction(
        slave: FaceShape,
        master: FaceShape,
        shift: f64,
        coefficient: f64,
    ) -> (ContactPoint, usize, Vec<f64>, Vec<f64>, SlipState) {
        let (mut point, master_nodes, slave_nodes) = element(slave, master);
        point.friction = Some(Friction {
            coefficient,
            stick_slope: 3.0e3,
        });
        let moved: Vec<[f64; 3]> = slave_nodes
            .iter()
            .map(|&[x, y, z]| [x + shift, y + 0.6 * shift, z + 0.1 * shift])
            .collect();
        // The point penetrates by 0.01 whatever the shapes.
        point.penetration += point.clearance(&master_nodes, &moved) + 0.01;
        let start = SlipState {
            slid: [0.001, -0.002, 0.0003],
            relative: [0.002, 0.001, -0.001],
            tangential: [0.0015, -0.001, 0.0004],
        };
        (
            point,
            master_nodes.len(),
            flattened(&master_nodes, &slave_nodes),
            flattened(&master_nodes, &moved),
            start,
        )
    }

    fn asymmetry(tangent: &ElementStiffness) -> f64 {
        let size = tangent.size;
        let mut largest = 0.0_f64;
        for row in 0..size {
            for column in 0..row {
                largest = largest.max((tangent.get(row, column) - tangent.get(column, row)).abs());
            }
        }
        largest
    }

    #[test]
    fn the_tangent_of_a_sticking_point_is_the_derivative_of_its_forces() {
        for slave in ALL_SHAPES {
            for master in ALL_SHAPES {
                let (point, master_count, reference, positions, start) =
                    with_friction(slave, master, 0.003, 0.9);
                let state = state_at(&point, master_count, &reference, &positions, &start);
                assert_eq!(state.slip_state.slid, start.slid, "the point sticks");
                assert!(
                    state.shear.iter().any(|s| s.abs() > 1.0),
                    "it carries shear"
                );

                let tangent = assert_tangent_is_the_derivative(
                    &point,
                    master_count,
                    &reference,
                    &positions,
                    &start,
                    &format!("sticking, {slave:?} on {master:?}"),
                );
                let scale = tangent.values.iter().fold(0.0_f64, |m, k| m.max(k.abs()));
                assert!(asymmetry(&tangent) < 1e-12 * scale);
            }
        }
    }

    #[test]
    fn the_tangent_of_a_sliding_point_is_the_unsymmetric_derivative_of_its_forces() {
        for slave in ALL_SHAPES {
            for master in ALL_SHAPES {
                let (point, master_count, reference, positions, start) =
                    with_friction(slave, master, 0.02, 0.1);
                let state = state_at(&point, master_count, &reference, &positions, &start);
                assert_ne!(state.slip_state.slid, start.slid, "the point slides");
                assert!(
                    state.clearance < -1e-3,
                    "{slave:?} on {master:?} penetrates"
                );

                let tangent = assert_tangent_is_the_derivative(
                    &point,
                    master_count,
                    &reference,
                    &positions,
                    &start,
                    &format!("sliding, {slave:?} on {master:?}"),
                );
                let scale = tangent.values.iter().fold(0.0_f64, |m, k| m.max(k.abs()));
                assert!(
                    asymmetry(&tangent) > 1e-3 * scale,
                    "{slave:?} on {master:?}"
                );
            }
        }
    }
}
