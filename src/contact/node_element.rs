//! The contact element of node-to-surface penalty contact (ccx springforc_n2f.f,
//! springstiff_n2f.f): one slave node and the master face opposite to it.
//!
//! The node is projected onto the face anew at every evaluation, so its foot and the normal
//! there move with the nodes and the tangent has the terms of that motion.

use std::f64::consts::PI;

use super::projection;
use crate::elements::{ElementStiffness, FaceShape};
use crate::material::{cross, dot};
use crate::model::PressureOverclosure;

/// The pressure-overclosure of a node-to-surface pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Spring {
    /// The pressure is `slope` times the penetration, with the kink at zero clearance
    /// rounded off: at a large clearance the pressure goes to the tension `tension`. A slave
    /// node gets a contact element up to the clearance `clearance` times the root of its
    /// area.
    Linear {
        slope: f64,
        tension: f64,
        clearance: f64,
    },
    /// The pressure is `pressure` at zero clearance and a hundredth of it at the clearance
    /// `clearance`, up to which a slave node gets a contact element.
    Exponential { clearance: f64, pressure: f64 },
}

impl Spring {
    /// The behaviour of an interaction as node-to-surface contact takes it.
    pub fn of(behavior: PressureOverclosure) -> Self {
        match behavior {
            PressureOverclosure::Linear {
                slope,
                tension: Some(tension),
                clearance,
            } => Spring::Linear {
                slope,
                tension,
                clearance,
            },
            PressureOverclosure::Exponential {
                clearance,
                pressure,
            } => Spring::Exponential {
                clearance,
                pressure,
            },
            PressureOverclosure::Linear { tension: None, .. }
            | PressureOverclosure::Tied { .. } => {
                unreachable!("the reader checks the behaviour of a node-to-surface pair")
            }
        }
    }
}

/// What a contact element is evaluated from, besides the positions of its nodes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct NodeContact {
    pub master_shape: FaceShape,
    /// The slave area the node stands for (ccx `springarea(1)`).
    pub area: f64,
    /// What is left of the initial penetration (negative), which ccx takes off over the
    /// first increment: it is subtracted from the clearance (`springarea(2) * (1 - reltime)`).
    pub penetration: f64,
    pub behavior: Spring,
}

/// A contact element at given nodal positions.
pub(super) struct NodeContactState {
    pub clearance: f64,
    /// Contact pressure: the force over the area of the node; with a linear
    /// pressure-overclosure negative (tension) at a positive clearance.
    pub pressure: f64,
    /// Energy of the spring as ccx stores it.
    pub energy: f64,
    /// Internal forces, node-major: master nodes, then the slave node.
    pub forces: Vec<f64>,
    /// Their derivative by the nodal positions, in the same order.
    pub tangent: ElementStiffness,
}

/// The shape functions of a face at a point, with their first derivatives by xi and eta and
/// their second derivatives by xi xi, xi eta and eta eta.
struct Shape {
    value: Vec<f64>,
    first: Vec<[f64; 2]>,
    second: Vec<[f64; 3]>,
}

fn shape(shape: FaceShape, [xi, eta]: [f64; 2]) -> Shape {
    const CORNERS: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let (mut value, mut first, mut second) = (Vec::new(), Vec::new(), Vec::new());
    let mut push = |n: f64, d: [f64; 2], dd: [f64; 3]| {
        value.push(n);
        first.push(d);
        second.push(dd);
    };
    match shape {
        FaceShape::Tri3 => {
            push(1.0 - xi - eta, [-1.0, -1.0], [0.0; 3]);
            push(xi, [1.0, 0.0], [0.0; 3]);
            push(eta, [0.0, 1.0], [0.0; 3]);
        }
        FaceShape::Tri6 => {
            let a = 1.0 - xi - eta;
            push(
                a * (2.0 * a - 1.0),
                [1.0 - 4.0 * a, 1.0 - 4.0 * a],
                [4.0, 4.0, 4.0],
            );
            push(
                xi * (2.0 * xi - 1.0),
                [4.0 * xi - 1.0, 0.0],
                [4.0, 0.0, 0.0],
            );
            push(
                eta * (2.0 * eta - 1.0),
                [0.0, 4.0 * eta - 1.0],
                [0.0, 0.0, 4.0],
            );
            push(4.0 * xi * a, [4.0 * (a - xi), -4.0 * xi], [-8.0, -4.0, 0.0]);
            push(4.0 * xi * eta, [4.0 * eta, 4.0 * xi], [0.0, 4.0, 0.0]);
            push(
                4.0 * eta * a,
                [-4.0 * eta, 4.0 * (a - eta)],
                [0.0, -4.0, -8.0],
            );
        }
        FaceShape::Quad4 => {
            for [a_xi, a_eta] in CORNERS {
                let (p, q) = (1.0 + a_xi * xi, 1.0 + a_eta * eta);
                push(
                    p * q / 4.0,
                    [a_xi * q / 4.0, a_eta * p / 4.0],
                    [0.0, a_xi * a_eta / 4.0, 0.0],
                );
            }
        }
        FaceShape::Quad8 => {
            for [a_xi, a_eta] in CORNERS {
                let (p, q) = (1.0 + a_xi * xi, 1.0 + a_eta * eta);
                let r = a_xi * xi + a_eta * eta - 1.0;
                push(
                    p * q * r / 4.0,
                    [a_xi * q * (r + p) / 4.0, a_eta * p * (r + q) / 4.0],
                    [q / 2.0, a_xi * a_eta * (r + p + q) / 4.0, p / 2.0],
                );
            }
            // The midside nodes in face order: on eta = -1, xi = 1, eta = 1, xi = -1.
            for (index, a) in [-1.0, 1.0, 1.0, -1.0].into_iter().enumerate() {
                if index % 2 == 0 {
                    let q = 1.0 + a * eta;
                    push(
                        (1.0 - xi * xi) * q / 2.0,
                        [-xi * q, a * (1.0 - xi * xi) / 2.0],
                        [-q, -xi * a, 0.0],
                    );
                } else {
                    let p = 1.0 + a * xi;
                    push(
                        p * (1.0 - eta * eta) / 2.0,
                        [a * (1.0 - eta * eta) / 2.0, -eta * p],
                        [0.0, -eta * a, -p],
                    );
                }
            }
        }
    }
    Shape {
        value,
        first,
        second,
    }
}

/// The force of the spring on the area of the node at a clearance (ccx `stiff(1)`), its
/// derivative by the clearance (`stiff(2)`) and its energy.
fn spring(behavior: Spring, area: f64, clearance: f64) -> (f64, f64, f64) {
    match behavior {
        Spring::Exponential { pressure, .. } if pressure.abs() < 1e-30 => (0.0, 0.0, 0.0),
        Spring::Exponential {
            clearance: c0,
            pressure,
        } => {
            let alpha = pressure * area;
            let mut beta = 100.0_f64.ln() / c0;
            // ccx keeps the exponent from overflowing at a deep penetration.
            if -beta * clearance > 23.0 - alpha.ln() {
                beta = (alpha.ln() - 23.0) / clearance;
            }
            let force = (-beta * clearance + alpha.ln()).exp();
            (force, -beta * force, force / beta)
        }
        Spring::Linear { slope, tension, .. } => {
            let eps = tension * PI / slope;
            let share = 0.5 + (-clearance / eps).atan() / PI;
            let force = -area * slope * clearance * share;
            let derivative = -area
                * slope
                * (share - clearance / (PI * eps * (1.0 + (clearance / eps).powi(2))));
            (force, derivative, -force * clearance / 2.0)
        }
    }
}

fn combine(a: f64, x: [f64; 3], b: f64, y: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a * x[i] + b * y[i])
}

impl NodeContact {
    /// The area the node stands for: its slave area, or for a node without one an area
    /// taken from the master face at the positions `master` and the node `slave` (ccx
    /// springforc_n2f.f, which takes half the size of the Jacobian vector for a three-node
    /// face and four times it for every other one).
    pub fn area_at(&self, master: &[[f64; 3]], slave: [f64; 3]) -> f64 {
        if self.area > 0.0 {
            return self.area;
        }
        let foot = projection::project(self.master_shape, master, slave);
        let shape = shape(self.master_shape, foot.natural);
        let (.., jacobian) = jacobian(&shape, master);
        let size = dot(jacobian, jacobian).sqrt();
        match self.master_shape {
            FaceShape::Tri3 => size / 2.0,
            _ => size * 4.0,
        }
    }

    /// The element as ccx assembles it without friction: with the tangent made symmetric.
    pub fn state(&self, master: &[[f64; 3]], slave: [f64; 3]) -> NodeContactState {
        let mut state = self.unsymmetrized(master, slave);
        let size = state.tangent.size;
        let values = &mut state.tangent.values;
        for row in 0..size {
            for column in 0..row {
                let mean = (values[row * size + column] + values[column * size + row]) / 2.0;
                values[row * size + column] = mean;
                values[column * size + row] = mean;
            }
        }
        state
    }

    /// The element with the tangent as springstiff_n2f.f builds it before it takes the
    /// mean with its transpose.
    fn unsymmetrized(&self, master: &[[f64; 3]], slave: [f64; 3]) -> NodeContactState {
        let foot = projection::project(self.master_shape, master, slave);
        let shape = shape(self.master_shape, foot.natural);
        let al: [f64; 3] = std::array::from_fn(|i| slave[i] - foot.position[i]);
        let (along_xi, along_eta, xm) = jacobian(&shape, master);
        let second: [[f64; 3]; 3] = std::array::from_fn(|which| {
            let mut sum = [0.0; 3];
            for (dd, x) in shape.second.iter().zip(master) {
                for i in 0..3 {
                    sum[i] += dd[which] * x[i];
                }
            }
            sum
        });
        let [x_xixi, x_xieta, x_etaeta] = second;
        let terms = master.len();
        let nodes = terms + 1;

        // The change of the foot (xi, eta) with the nodes, from the condition that the node
        // stays above its foot.
        let a11 = -dot(along_xi, along_xi) + dot(al, x_xixi);
        let a12 = -dot(along_xi, along_eta) + dot(al, x_xieta);
        let a22 = -dot(along_eta, along_eta) + dot(al, x_etaeta);
        let determinant = a11 * a22 - a12 * a12;
        let (c11, c12, c22) = (a22 / determinant, -a12 / determinant, a11 / determinant);
        let mut dxi = vec![[0.0; 3]; nodes];
        let mut deta = vec![[0.0; 3]; nodes];
        for node in 0..nodes {
            let (b1, b2) = if node < terms {
                let [d_xi, d_eta] = shape.first[node];
                (
                    combine(shape.value[node], along_xi, -d_xi, al),
                    combine(shape.value[node], along_eta, -d_eta, al),
                )
            } else {
                (along_xi.map(|x| -x), along_eta.map(|x| -x))
            };
            dxi[node] = combine(c11, b1, c12, b2);
            deta[node] = combine(c12, b1, c22, b2);
        }
        // The change of the vector from the foot to the node: `dal[node][j][k]` is the
        // derivative of its component j by the displacement k of the node.
        let dal: Vec<[[f64; 3]; 3]> = (0..nodes)
            .map(|node| {
                let own = if node < terms {
                    -shape.value[node]
                } else {
                    1.0
                };
                std::array::from_fn(|j| {
                    std::array::from_fn(|k| {
                        let moved = -along_xi[j] * dxi[node][k] - along_eta[j] * deta[node][k];
                        if j == k { moved + own } else { moved }
                    })
                })
            })
            .collect();

        let size = dot(xm, xm).sqrt();
        let normal = xm.map(|x| x / size);
        let clearance = dot(al, normal) - self.penetration;
        let area = self.area;
        let (force, force_derivative, energy) = spring(self.behavior, area, clearance);
        // The internal force on the slave node: along the normal into the master while the
        // spring pushes.
        let on_slave = normal.map(|n| -force * n);

        // The change of the Jacobian vector with the nodes: `xmu[node][i][j]` is the
        // derivative of its component i by the displacement j of the node.
        let by_xi = combine(1.0, cross(x_xixi, along_eta), 1.0, cross(along_xi, x_xieta));
        let by_eta = combine(
            1.0,
            cross(along_xi, x_etaeta),
            1.0,
            cross(x_xieta, along_eta),
        );
        let xmu: Vec<[[f64; 3]; 3]> = (0..nodes)
            .map(|node| {
                let mut xmu = [[0.0; 3]; 3];
                if node < terms {
                    let [d_xi, d_eta] = shape.first[node];
                    let turn = combine(d_xi, along_eta, -d_eta, along_xi);
                    xmu[0][1] = turn[2];
                    xmu[1][2] = turn[0];
                    xmu[2][0] = turn[1];
                    xmu[0][2] = -xmu[2][0];
                    xmu[1][0] = -xmu[0][1];
                    xmu[2][1] = -xmu[1][2];
                }
                for i in 0..3 {
                    for j in 0..3 {
                        xmu[i][j] += by_xi[i] * dxi[node][j] + by_eta[i] * deta[node][j];
                    }
                }
                xmu
            })
            .collect();

        let c3 = force_derivative / (size * size);
        let c4 = force / size;
        // `fpu[node][i][j]`: the derivative of component i of the force on the slave node by
        // the displacement j of the node.
        let fpu: Vec<[[f64; 3]; 3]> = (0..nodes)
            .map(|node| {
                let column = |j: usize| -> [f64; 3] { std::array::from_fn(|m| xmu[node][m][j]) };
                let dxmu: [f64; 3] = std::array::from_fn(|j| dot(normal, column(j)));
                let dval: [f64; 3] = std::array::from_fn(|j| {
                    let moved: [f64; 3] = std::array::from_fn(|m| dal[node][m][j]);
                    // ccx takes the clearance less what is left of the initial penetration
                    // here, so with an initial penetration this is not the exact derivative.
                    dot(al, column(j)) - clearance * dxmu[j] + dot(xm, moved)
                });
                std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        -c3 * xm[i] * dval[j] + c4 * (normal[i] * dxmu[j] - xmu[node][i][j])
                    })
                })
            })
            .collect();

        // The slave node counts as a node of the face with the shape function -1.
        let weight = |node: usize| -> (f64, [f64; 2]) {
            if node < terms {
                (shape.value[node], shape.first[node])
            } else {
                (-1.0, [0.0; 2])
            }
        };
        let dofs = 3 * nodes;
        let mut forces = Vec::with_capacity(dofs);
        let mut values = vec![0.0; dofs * dofs];
        for k in 0..nodes {
            let (n, [d_xi, d_eta]) = weight(k);
            forces.extend(on_slave.map(|f| -n * f));
            for l in 0..nodes {
                for i in 0..3 {
                    for j in 0..3 {
                        values[(3 * k + i) * dofs + 3 * l + j] = -n * fpu[l][i][j]
                            - d_xi * on_slave[i] * dxi[l][j]
                            - d_eta * on_slave[i] * deta[l][j];
                    }
                }
            }
        }
        NodeContactState {
            clearance,
            pressure: force / area,
            energy,
            forces,
            tangent: ElementStiffness { size: dofs, values },
        }
    }
}

/// The derivatives of the position on a face by xi and by eta, and their cross product (the
/// Jacobian vector: normal to the face, with the size of the area per unit of xi and eta).
fn jacobian(shape: &Shape, nodes: &[[f64; 3]]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let (mut along_xi, mut along_eta) = ([0.0; 3], [0.0; 3]);
    for ([d_xi, d_eta], x) in shape.first.iter().zip(nodes) {
        for i in 0..3 {
            along_xi[i] += d_xi * x[i];
            along_eta[i] += d_eta * x[i];
        }
    }
    (along_xi, along_eta, cross(along_xi, along_eta))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contact::test_faces::{self, ALL_SHAPES};

    const LINEAR: Spring = Spring::Linear {
        slope: 2.0e4,
        tension: 3.0,
        clearance: 1e-3,
    };
    const EXPONENTIAL: Spring = Spring::Exponential {
        clearance: 0.01,
        pressure: 50.0,
    };

    /// A slave node 0.01 inside a warped master face of `master` shape.
    fn element(master: FaceShape, behavior: Spring) -> (NodeContact, Vec<f64>) {
        let nodes = test_faces::warped(master);
        let natural = test_faces::interior_points(master)[0];
        let foot = crate::elements::face_sample(master, &nodes, natural, 1.0);
        let size = dot(foot.normal, foot.normal).sqrt();
        let slave: [f64; 3] =
            std::array::from_fn(|i| foot.position[i] - 0.01 * foot.normal[i] / size);
        let contact = NodeContact {
            master_shape: master,
            area: 0.3,
            penetration: 0.0,
            behavior,
        };
        let positions = nodes.iter().chain([&slave]).flatten().copied().collect();
        (contact, positions)
    }

    fn at(contact: &NodeContact, positions: &[f64]) -> NodeContactState {
        let nodes: Vec<[f64; 3]> = positions.chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
        let (slave, master) = nodes.split_last().unwrap();
        contact.unsymmetrized(master, *slave)
    }

    #[test]
    fn a_linear_spring_carries_the_slope_times_the_penetration_on_the_area_of_the_node() {
        // A node 0.01 below the middle of a unit square in the plane z = 0, which faces +z.
        let master = test_faces::flat(FaceShape::Quad4);
        let contact = NodeContact {
            master_shape: FaceShape::Quad4,
            area: 0.5,
            penetration: 0.0,
            behavior: Spring::Linear {
                slope: 1000.0,
                tension: 1e-6,
                clearance: 1e-3,
            },
        };
        let state = contact.state(&master, [0.5, 0.5, -0.01]);
        assert!((state.clearance + 0.01).abs() < 1e-15);
        // With a negligible tension value the law is the straight line: 1000 x 0.01.
        assert!((state.pressure - 10.0).abs() < 1e-5, "{}", state.pressure);
        // Pressure 10 on area 0.5: the internal force 5 on the slave node points into the
        // master, a quarter of it on each master node the other way.
        let expected = [1.25, 1.25, 1.25, 1.25, -5.0];
        for (node, expected) in expected.into_iter().enumerate() {
            let force = &state.forces[3 * node..3 * node + 3];
            assert!(force[0].abs() < 1e-9 && force[1].abs() < 1e-9);
            assert!((force[2] - expected).abs() < 1e-5, "node {node}: {force:?}");
        }
        assert!((state.energy - 0.5 * 5.0 * 0.01).abs() < 1e-7);
    }

    #[test]
    fn a_linear_spring_pulls_with_the_tension_value_at_most() {
        // ccx rounds the kink at zero clearance off with an arctangent, so an element that
        // is still open pulls: far away with the tension value.
        let master = test_faces::flat(FaceShape::Quad4);
        let contact = NodeContact {
            master_shape: FaceShape::Quad4,
            area: 1.0,
            penetration: 0.0,
            behavior: Spring::Linear {
                slope: 1e7,
                tension: 3.0,
                clearance: 1e-3,
            },
        };
        let far = contact.state(&master, [0.5, 0.5, 0.1]);
        assert!((far.pressure + 3.0).abs() < 1e-4, "{}", far.pressure);
        let touching = contact.state(&master, [0.5, 0.5, 0.0]);
        assert_eq!(touching.pressure, 0.0);
    }

    #[test]
    fn an_exponential_spring_carries_p0_at_zero_clearance_and_a_hundredth_at_c0() {
        let master = test_faces::flat(FaceShape::Quad4);
        let contact = NodeContact {
            master_shape: FaceShape::Quad4,
            area: 0.25,
            penetration: 0.0,
            behavior: EXPONENTIAL,
        };
        let touching = contact.state(&master, [0.5, 0.5, 0.0]);
        assert!((touching.pressure - 50.0).abs() < 1e-12);
        let open = contact.state(&master, [0.5, 0.5, 0.01]);
        assert!((open.pressure - 0.5).abs() < 1e-12, "{}", open.pressure);
    }

    #[test]
    fn a_node_without_a_slave_area_takes_its_area_from_the_master_face() {
        let contact = |shape| NodeContact {
            master_shape: shape,
            area: 0.0,
            penetration: 0.0,
            behavior: LINEAR,
        };
        // ccx: four times the Jacobian vector (a quarter of the unit square), and half of
        // it on a three-node face (the unit triangle).
        let square = test_faces::flat(FaceShape::Quad4);
        let area = contact(FaceShape::Quad4).area_at(&square, [0.5, 0.5, -0.01]);
        assert!((area - 1.0).abs() < 1e-14);
        let triangle = test_faces::flat(FaceShape::Tri3);
        let area = contact(FaceShape::Tri3).area_at(&triangle, [0.2, 0.2, -0.01]);
        assert!((area - 0.5).abs() < 1e-14);
    }

    #[test]
    fn the_forces_are_in_equilibrium() {
        for master in ALL_SHAPES {
            for behavior in [LINEAR, EXPONENTIAL] {
                let (contact, positions) = element(master, behavior);
                let state = at(&contact, &positions);
                let largest = state.forces.iter().fold(0.0_f64, |m, f| m.max(f.abs()));
                assert!(largest > 1.0, "{master:?}: no force");
                for direction in 0..3 {
                    let total: f64 = state.forces.iter().skip(direction).step_by(3).sum();
                    assert!(total.abs() < 1e-12 * largest, "{master:?} {behavior:?}");
                }
            }
        }
    }

    /// The tangent before ccx takes the mean with its transpose against central differences
    /// of the forces, without an initial penetration (with one ccx's tangent is not the
    /// derivative). ccx finds the foot of the node by a search with the resolution 1e-8 in
    /// the natural coordinates of the face, which bounds how well the differences can agree.
    #[test]
    fn the_tangent_is_the_derivative_of_the_forces_for_each_master_shape_and_behaviour() {
        for master in ALL_SHAPES {
            for behavior in [LINEAR, EXPONENTIAL] {
                let (contact, positions) = element(master, behavior);
                let state = at(&contact, &positions);
                let size = positions.len();
                assert_eq!(state.tangent.size, size);
                let tangent = &state.tangent;
                let scale = tangent.values.iter().fold(0.0_f64, |m, k| m.max(k.abs()));
                let h = 2e-5;
                for column in 0..size {
                    let shifted = |sign: f64| {
                        let mut moved = positions.clone();
                        moved[column] += sign * h;
                        at(&contact, &moved).forces
                    };
                    let (plus, minus) = (shifted(1.0), shifted(-1.0));
                    for row in 0..size {
                        let difference = (plus[row] - minus[row]) / (2.0 * h);
                        let tangent = tangent.get(row, column);
                        assert!(
                            (difference - tangent).abs() <= 5e-5 * scale,
                            "{master:?} {behavior:?}, ({row}, {column}): {difference} vs {tangent}"
                        );
                    }
                }
            }
        }
    }
}
