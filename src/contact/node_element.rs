//! The contact element of node-to-surface penalty contact (ccx springforc_n2f.f,
//! springstiff_n2f.f): one slave node and the master face opposite to it.
//!
//! The node is projected onto the face anew at every evaluation, so its foot and the normal
//! there move with the nodes and the tangent has the terms of that motion.
//!
//! With `*FRICTION` the node is also held in the tangential directions, by the displacement
//! of the node against its foot, until its shear force reaches the friction coefficient times
//! its normal force; it slides from there, and its tangent is no longer symmetric.

use std::f64::consts::PI;

use super::element::{PointState, tangential_directions};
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

/// The tangential spring of a slave node of a pair with `*FRICTION` (ccx springforc_n2f.f):
/// while the node sticks its force is the stick slope times its area times its tangential
/// displacement against the master face, less what the node slid. It slides once that
/// force reaches the friction coefficient times the normal force.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Friction {
    pub coefficient: f64,
    pub stick_slope: f64,
    /// The undeformed positions of the master nodes, then of the slave node.
    pub undeformed: Vec<[f64; 3]>,
    /// The state of the node at the start of the increment.
    pub start: PointState,
}

/// What a contact element is evaluated from, besides the positions of its nodes.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct NodeContact {
    pub master_shape: FaceShape,
    /// The slave area the node stands for (ccx `springarea(1)`).
    pub area: f64,
    /// What is left of the initial penetration (negative), which ccx takes off over the
    /// first increment: it is subtracted from the clearance (`springarea(2) * (1 - reltime)`).
    pub penetration: f64,
    pub behavior: Spring,
    pub friction: Option<Friction>,
}

/// A contact element at given nodal positions.
pub(super) struct NodeContactState {
    pub clearance: f64,
    /// Contact pressure: the force over the area of the node; with a linear
    /// pressure-overclosure negative (tension) at a positive clearance.
    pub pressure: f64,
    /// The tangential displacement along the two tangential directions of the master
    /// normal (ccx `cstr(2..3)`); zero without friction.
    pub slip: [f64; 2],
    /// The shear stress along them (ccx `cstr(5..6)`).
    pub shear: [f64; 2],
    /// Energy of the spring as ccx stores it, with friction including that of the
    /// tangential spring.
    pub energy: f64,
    /// The state variables of the slave node at these positions; zero without friction.
    pub point: PointState,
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
    /// mean with its transpose: what ccx assembles once a step has an element with friction.
    pub fn unsymmetrized(&self, master: &[[f64; 3]], slave: [f64; 3]) -> NodeContactState {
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
        let (force, force_derivative, mut energy) = spring(self.behavior, area, clearance);
        // The internal force on the slave node: along the normal into the master while the
        // spring pushes.
        let mut on_slave = normal.map(|n| -force * n);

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
        let column =
            |node: usize, j: usize| -> [f64; 3] { std::array::from_fn(|m| xmu[node][m][j]) };
        // `dxmu[node][j]`: the derivative of the size of the Jacobian vector.
        let dxmu: Vec<[f64; 3]> = (0..nodes)
            .map(|node| std::array::from_fn(|j| dot(normal, column(node, j))))
            .collect();
        let mut fpu: Vec<[[f64; 3]; 3]> = (0..nodes)
            .map(|node| {
                let column = |j: usize| column(node, j);
                let dxmu = dxmu[node];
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

        let (mut slip, mut shear, mut point) = ([0.0; 2], [0.0; 2], PointState::default());
        if let Some(friction) = &self.friction {
            let stiffness = friction.stick_slope * area;
            let displacement = |node: usize| -> [f64; 3] {
                let current = if node < terms { master[node] } else { slave };
                std::array::from_fn(|i| current[i] - friction.undeformed[node][i])
            };
            // The displacement of the slave node less that of its foot on the master face.
            let mut relative = displacement(terms);
            for (node, weight) in shape.value.iter().enumerate() {
                let moved = displacement(node);
                for i in 0..3 {
                    relative[i] -= weight * moved[i];
                }
            }
            let start = friction.start;
            let change: [f64; 3] = std::array::from_fn(|i| relative[i] - start.relative[i]);
            let along = dot(change, normal);
            let tangential: [f64; 3] =
                std::array::from_fn(|i| start.tangential[i] + change[i] - along * normal[i]);
            let elastic: [f64; 3] = std::array::from_fn(|i| tangential[i] - start.slid[i]);
            let stretch = dot(elastic, elastic).sqrt();
            let trial = stiffness * stretch;
            let limit = friction.coefficient * dot(on_slave, on_slave).sqrt();
            let identity = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
            // `tu[node][i][j]`: the derivative of the tangential displacement, which ccx
            // takes with the foot of the node at rest in the master face.
            let tu: Vec<[[f64; 3]; 3]> = (0..nodes)
                .map(|node| {
                    let own = if node < terms {
                        -shape.value[node]
                    } else {
                        1.0
                    };
                    let dval: [f64; 3] = std::array::from_fn(|j| {
                        dot(change, column(node, j)) - along * dxmu[node][j] + xm[j] * own
                    });
                    std::array::from_fn(|i| {
                        std::array::from_fn(|j| {
                            identity(i, j) * own
                                - (normal[i] * (dval[j] - along * dxmu[node][j])
                                    + along * xmu[node][i][j])
                                    / size
                        })
                    })
                })
                .collect();
            let shear_force: [f64; 3];
            let mut slid = start.slid;
            if trial < limit || trial <= 0.0 {
                shear_force = elastic.map(|e| stiffness * e);
                for (fpu, tu) in fpu.iter_mut().zip(&tu) {
                    for i in 0..3 {
                        for j in 0..3 {
                            fpu[i][j] += stiffness * tu[i][j];
                        }
                    }
                }
                energy += trial * stretch / 2.0;
            } else {
                // The node slides: the force is the limit along the trial force, and what
                // the spring cannot hold is slid.
                let direction = elastic.map(|e| e / stretch);
                shear_force = direction.map(|d| limit * d);
                let more = (trial - limit) / stiffness;
                slid = std::array::from_fn(|i| slid[i] + more * direction[i]);
                let turning = stiffness * limit / trial;
                for (fpu, tu) in fpu.iter_mut().zip(&tu) {
                    // The limit follows the size of the normal force.
                    let normal_force: [f64; 3] = std::array::from_fn(|j| {
                        -(0..3).map(|i| normal[i] * fpu[i][j]).sum::<f64>()
                    });
                    for i in 0..3 {
                        for j in 0..3 {
                            let turned: f64 = (0..3)
                                .map(|l| (identity(i, l) - direction[i] * direction[l]) * tu[l][j])
                                .sum();
                            fpu[i][j] += turning * turned
                                + friction.coefficient * direction[i] * normal_force[j];
                        }
                    }
                }
                energy += limit * limit / (2.0 * stiffness);
            }
            for i in 0..3 {
                on_slave[i] += shear_force[i];
            }
            let directions = tangential_directions(normal);
            slip = directions.map(|t| dot(tangential, t));
            shear = directions.map(|t| dot(shear_force, t) / area);
            point = PointState {
                slid,
                relative,
                tangential,
            };
        }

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
            slip,
            shear,
            energy,
            point,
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
            friction: None,
        };
        let positions = nodes.iter().chain([&slave]).flatten().copied().collect();
        (contact, positions)
    }

    /// `element` with a linear spring and friction of the coefficient `coefficient`. The
    /// slave node has moved against the master face, which has not moved, and starts the
    /// increment with a tangential displacement of which a part was slid.
    fn with_friction(master: FaceShape, coefficient: f64) -> (NodeContact, Vec<f64>) {
        let (mut contact, positions) = element(master, LINEAR);
        let mut undeformed: Vec<[f64; 3]> =
            positions.chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
        let slave = undeformed.last_mut().unwrap();
        *slave = [slave[0] - 0.004, slave[1] + 0.002, slave[2] + 0.001];
        contact.friction = Some(Friction {
            coefficient,
            stick_slope: 3.0e4,
            undeformed,
            start: PointState {
                slid: [0.0004, -0.0002, 0.0001],
                relative: [0.002, 0.001, -0.001],
                tangential: [0.0015, -0.001, 0.0004],
            },
        });
        (contact, positions)
    }

    /// The largest difference between the tangent and central differences of the forces,
    /// as a share of the largest entry of the tangent.
    fn tangent_error(contact: &NodeContact, positions: &[f64]) -> f64 {
        let state = at(contact, positions);
        let size = positions.len();
        assert_eq!(state.tangent.size, size);
        let scale = (state.tangent.values.iter()).fold(0.0_f64, |m, k| m.max(k.abs()));
        let h = 2e-5;
        let mut error = 0.0_f64;
        for column in 0..size {
            let shifted = |sign: f64| {
                let mut moved = positions.to_vec();
                moved[column] += sign * h;
                at(contact, &moved).forces
            };
            let (plus, minus) = (shifted(1.0), shifted(-1.0));
            for row in 0..size {
                let difference = (plus[row] - minus[row]) / (2.0 * h);
                error = error.max((difference - state.tangent.get(row, column)).abs());
            }
        }
        error / scale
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
            friction: None,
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
            friction: None,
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
            friction: None,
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
            friction: None,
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
                let error = tangent_error(&contact, &positions);
                assert!(error <= 5e-5, "{master:?} {behavior:?}: {error}");
            }
        }
    }

    /// The share of the shear force in the friction limit, and whether the node slid.
    fn shear_over_limit(contact: &NodeContact, positions: &[f64]) -> (f64, bool) {
        let state = at(contact, positions);
        let friction = contact.friction.as_ref().unwrap();
        let shear = state.shear[0].hypot(state.shear[1]);
        (
            shear / (friction.coefficient * state.pressure),
            state.point.slid != friction.start.slid,
        )
    }

    /// A node of area 0.5 that is 0.01 inside the unit square in the plane z = 0, where the
    /// tangential directions are x and y, after it went `along_x` along x. Pressure 10
    /// and the friction coefficient 0.5: it slides at the shear stress 5.
    fn moved_along_x(along_x: f64) -> NodeContactState {
        let master = test_faces::flat(FaceShape::Quad4);
        let start = [0.5 - along_x, 0.5, 0.0];
        let contact = NodeContact {
            master_shape: FaceShape::Quad4,
            area: 0.5,
            penetration: 0.0,
            behavior: Spring::Linear {
                slope: 1000.0,
                tension: 1e-6,
                clearance: 1e-3,
            },
            friction: Some(Friction {
                coefficient: 0.5,
                stick_slope: 800.0,
                undeformed: master.iter().copied().chain([start]).collect(),
                start: PointState::default(),
            }),
        };
        contact.unsymmetrized(&master, [0.5, 0.5, -0.01])
    }

    #[test]
    fn a_node_below_the_friction_limit_sticks_with_the_stick_slope() {
        let state = moved_along_x(0.002);

        // The shear stress 800 x 0.002 = 1.6 is below the limit.
        assert!((state.slip[0] - 0.002).abs() < 1e-15 && state.slip[1].abs() < 1e-15);
        assert!((state.shear[0] - 1.6).abs() < 1e-12 && state.shear[1].abs() < 1e-12);
        assert_eq!(state.point.slid, [0.0; 3]);
        assert!((state.point.relative[2] + 0.01).abs() < 1e-15);
        assert!((state.point.tangential[0] - 0.002).abs() < 1e-15);
        assert_eq!(state.point.tangential[2], 0.0);
        // The internal force on the slave node is against its displacement, and the
        // master nodes share its opposite.
        assert!((state.forces[12] - 0.8).abs() < 1e-12);
        assert!((state.forces[0] + 0.2).abs() < 1e-12);
        // Half the shear force 0.8 times the displacement, on top of the normal spring.
        let normal_energy = 0.5 * 5.0 * 0.01;
        assert!((state.energy - normal_energy - 0.5 * 0.8 * 0.002).abs() < 1e-7);
    }

    #[test]
    fn a_node_at_the_friction_limit_slides_at_the_coefficient_times_the_pressure() {
        let state = moved_along_x(0.01);

        // The trial shear stress 800 x 0.01 = 8 is above the limit: the node carries the
        // limit, which stands for a displacement of 5 / 800; the rest is slid.
        assert!((state.shear[0] - 5.0).abs() < 1e-4, "{:?}", state.shear);
        assert!(state.shear[1].abs() < 1e-12);
        assert!((state.slip[0] - 0.01).abs() < 1e-15);
        assert!((state.point.slid[0] - (0.01 - 5.0 / 800.0)).abs() < 1e-8);
        assert!(state.point.slid[1].abs() < 1e-15 && state.point.slid[2].abs() < 1e-15);
    }

    /// With the master face at its undeformed place the tangent of the tangential spring
    /// is exact too: ccx leaves out how the foot of the node moves in the face where it
    /// takes the displacement of the master face there.
    #[test]
    fn the_tangent_is_the_derivative_of_the_forces_of_a_node_that_sticks() {
        for master in ALL_SHAPES {
            let (contact, positions) = with_friction(master, 0.9);
            let (share, slid) = shear_over_limit(&contact, &positions);
            assert!(!slid && share > 0.3 && share < 1.0, "{master:?}: {share}");
            let error = tangent_error(&contact, &positions);
            assert!(error <= 5e-5, "{master:?}: {error}");
        }
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_forces_of_a_node_that_slides() {
        for master in ALL_SHAPES {
            let (contact, positions) = with_friction(master, 0.1);
            let (share, slid) = shear_over_limit(&contact, &positions);
            // The state the increment starts from is not quite tangential to the face.
            assert!(slid && (share - 1.0).abs() < 0.01, "{master:?}: {share}");
            let error = tangent_error(&contact, &positions);
            assert!(error <= 5e-5, "{master:?}: {error}");
        }
    }
}
