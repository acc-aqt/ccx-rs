//! `*RIGID BODY` (ccx rigidbodys.f, rigidmpc.f): every node of the body follows the
//! translation of the reference node and the rotation held on the rotation node.

use super::Equations;
use super::nonlinear::{Linearisation, NonlinearMpc};
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId, RigidBody};

/// Makes the MPCs of `body` and appends them to `equations`: three per node of the body, in
/// the order of its nodes. The reference node and the rotation node get none. The error is
/// the message for the card.
pub(crate) fn fix_to_rigid_body(
    model: &Model,
    equations: &mut Equations,
    body: &RigidBody,
) -> Result<(), String> {
    let followers = body.followers().collect::<Vec<_>>();
    for &node in &followers {
        if let Some(dof) = (1..=3).find(|&dof| equations.is_dependent(node, dof)) {
            return Err(format!(
                "node {node} of the rigid body is the dependent DOF of an equation in \
                 direction {dof}, which is not supported"
            ));
        }
    }
    for node in followers {
        for dof in 1..=3 {
            fix_rigidly(model, equations, body.reference, body.rotation, node, dof);
        }
    }
    Ok(())
}

/// Appends the MPC that makes `dof` of `node` follow the rigid body motion of the nodes
/// `reference` and `rotation`: [`rigid_mpc`] in a step that does not iterate, [`RigidMpc`]
/// in one that does.
pub(super) fn fix_rigidly(
    model: &Model,
    equations: &mut Equations,
    reference: NodeId,
    rotation: NodeId,
    node: NodeId,
    dof: Dof,
) {
    let mpc = RigidMpc {
        reference,
        rotation,
        node,
        dof,
    };
    let linear = rigid_mpc(model, reference, rotation, node, dof);
    equations.push_nonlinear(linear, NonlinearMpc::Rigid(mpc));
}

/// The MPC that makes `dof` of `node`, as the dependent DOF, follow a rigid body motion: the
/// translation u_ref of the node `reference` and the rotation w held on the DOFs 1 to 3 of
/// the node `rotation`. It is u = u_ref + w × (x − x_ref), the rigid body motion linearised
/// at the initial positions x of the node and x_ref of the reference node.
///
/// The terms are those of ccx, in its order: the dependent DOF, `dof` of the reference node,
/// then the DOFs 1 to 3 of the rotation node, of which the one about `dof` has the
/// coefficient zero.
pub(crate) fn rigid_mpc(
    model: &Model,
    reference: NodeId,
    rotation: NodeId,
    node: NodeId,
    dof: Dof,
) -> Equation {
    let position = |node: NodeId| model.node(node).expect("validated node");
    let (at, origin) = (position(node), position(reference));
    let arm: [f64; 3] = std::array::from_fn(|i| at[i] - origin[i]);
    // −(w × arm) in direction `dof`, as coefficients of w.
    let (next, last) = (dof % 3, (dof + 1) % 3);
    let mut about = [0.0; 3];
    about[next] = -arm[last];
    about[last] = arm[next];
    let term = |node, dof, coefficient| EquationTerm {
        node,
        dof,
        coefficient,
    };
    let rotations = (1..=3).map(|axis| term(rotation, axis, about[axis - 1]));
    let translations = [term(node, dof, 1.0), term(reference, dof, -1.0)];
    Equation::homogeneous(translations.into_iter().chain(rotations).collect())
}

/// The constraint of [`rigid_mpc`] for finite rotations (ccx nonlinmpc.f, RIGID):
/// g = u − u_ref − (R(w) − 1)·(x − x_ref) in the direction `dof`, with R the rotation by the
/// angle |w| about the rotation vector w held on the DOFs 1 to 3 of the node `rotation`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RigidMpc {
    pub reference: NodeId,
    pub rotation: NodeId,
    pub node: NodeId,
    pub dof: Dof,
}

impl RigidMpc {
    /// The terms are those of [`rigid_mpc`]; the dependent DOF never changes.
    pub(crate) fn linearised(&self, model: &Model, displacements: &[[f64; 3]]) -> Linearisation {
        let RigidMpc {
            reference,
            rotation,
            node,
            dof,
        } = *self;
        let position = |node: NodeId| model.node(node).expect("validated node");
        let (at, origin) = (position(node), position(reference));
        // ccx has the arm from the node to the reference node.
        let arm: [f64; 3] = std::array::from_fn(|m| origin[m] - at[m]);
        let turn = Rotation::new(displacements[rotation]);
        let row = dof - 1;
        let about: [f64; 3] = std::array::from_fn(|axis| {
            (0..3).map(|m| turn.derivative[row][m][axis] * arm[m]).sum()
        });
        let turned: f64 = (0..3).map(|m| turn.change[row][m] * arm[m]).sum();
        let term = |node, dof, coefficient| EquationTerm {
            node,
            dof,
            coefficient,
        };
        let rotations = (1..=3).map(|axis| term(rotation, axis, about[axis - 1]));
        let translations = [term(node, dof, 1.0), term(reference, dof, -1.0)];
        Linearisation {
            terms: translations.into_iter().chain(rotations).collect(),
            residual: turned - displacements[reference][row] + displacements[node][row],
        }
    }
}

/// The rotation by a rotation vector w (ccx nonlinmpc.f).
struct Rotation {
    /// R(w) − 1.
    change: [[f64; 3]; 3],
    /// ∂R(i, j)/∂w(k) as `derivative[i][j][k]`.
    derivative: [[[f64; 3]; 3]; 3],
}

impl Rotation {
    /// R = cos|w|·1 + (sin|w|/|w|)·[w]× + ((1 − cos|w|)/|w|²)·w⊗w, with ccx's limits of the
    /// factors and of their derivatives for a small angle.
    fn new(w: [f64; 3]) -> Self {
        let angle = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
        let c1 = angle.cos();
        let c2 = if angle > 1e-10 {
            angle.sin() / angle
        } else {
            1.0
        };
        let c3 = if angle > 1e-5 {
            (1.0 - c1) / angle.powi(2)
        } else {
            0.5
        };
        let c4 = -c2;
        let c5 = if angle > 0.00464159 {
            (angle * angle.cos() - angle.sin()) / angle.powi(3)
        } else {
            -1.0 / 3.0
        };
        let c6 = if angle > 0.0031623 {
            (angle * angle.sin() - 2.0 + 2.0 * angle.cos()) / angle.powi(4)
        } else {
            -1.0 / 12.0
        };
        let delta = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
        // [w]×(i, j) = Σ_k e(i, k, j)·w(k).
        let cross = |i: usize, j: usize| (0..3).map(|k| permutation(i, k, j) * w[k]).sum::<f64>();
        let change = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                c1 * delta(i, j) + c2 * cross(i, j) + c3 * w[i] * w[j] - delta(i, j)
            })
        });
        let derivative = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                std::array::from_fn(|k| {
                    c4 * w[k] * delta(i, j)
                        + c5 * w[k] * cross(i, j)
                        + c2 * permutation(i, k, j)
                        + c6 * w[k] * w[i] * w[j]
                        + c3 * (delta(i, k) * w[j] + delta(j, k) * w[i])
                })
            })
        });
        Rotation { change, derivative }
    }
}

/// The permutation symbol e(i, j, k) of the directions 0 to 2.
fn permutation(i: usize, j: usize, k: usize) -> f64 {
    if (i + 1) % 3 == j && (j + 1) % 3 == k {
        1.0
    } else if (i + 2) % 3 == j && (j + 2) % 3 == k {
        -1.0
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::RigidMpc;
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::{Equation, NodeId};

    /// A unit cube of one C3D8 element, the reference node 9 at (0, 1/2, 3) and the rotation
    /// node 10; `cards` stand before the step.
    fn cube(cards: &str) -> String {
        format!(
            "*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,0,.5,3
10,5,5,5
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*NSET,NSET=TOP
5,6,7,8
*MATERIAL,NAME=EL
*ELASTIC
210000.,.3
*SOLID SECTION,ELSET=EALL,MATERIAL=EL
{cards}*STEP
*STATIC
*END STEP
"
        )
    }

    fn read(text: &str) -> Deck {
        let source = DeckSource::in_memory([("rigid.inp", text)]);
        read_deck(&source, "rigid.inp", &mut Vec::new()).unwrap_or_else(|error| panic!("{error}"))
    }

    fn dependents(deck: &Deck) -> Vec<(NodeId, usize)> {
        let equations = deck.equations.as_slice().iter();
        equations
            .map(|equation| (equation.dependent().node, equation.dependent().dof))
            .collect()
    }

    fn terms(equation: &Equation) -> Vec<(NodeId, usize, f64)> {
        let terms = equation.terms.iter();
        terms.map(|t| (t.node, t.dof, t.coefficient)).collect()
    }

    const RIGID_BODY: &str = "*RIGID BODY,NSET=TOP,REF NODE=9,ROT NODE=10\n";

    #[test]
    fn a_node_of_a_rigid_body_follows_the_reference_node_and_the_rotation_about_it() {
        let deck = read(&cube(RIGID_BODY));

        // Node 7 lies at (1, 1/2, −2) from the reference node, so with the rotation w it
        // moves by w × (1, 1/2, −2) = (−2·w2 − w3/2, 2·w1 + w3, w1/2 − w2).
        let equations = deck.equations.as_slice();
        let of_node_7 = equations.iter().filter(|e| e.dependent().node == 7);
        let of_node_7: Vec<_> = of_node_7.map(terms).collect();
        let expected = [
            vec![
                (7, 1, 1.0),
                (9, 1, -1.0),
                (10, 1, 0.0),
                (10, 2, 2.0),
                (10, 3, 0.5),
            ],
            vec![
                (7, 2, 1.0),
                (9, 2, -1.0),
                (10, 1, -2.0),
                (10, 2, 0.0),
                (10, 3, -1.0),
            ],
            vec![
                (7, 3, 1.0),
                (9, 3, -1.0),
                (10, 1, -0.5),
                (10, 2, 1.0),
                (10, 3, 0.0),
            ],
        ];
        assert_eq!(of_node_7, expected);
    }

    #[test]
    fn every_node_of_the_set_gets_three_mpcs_in_the_order_of_the_set() {
        let deck = read(&cube(RIGID_BODY));

        let expected: Vec<_> = (5..=8)
            .flat_map(|node| (1..=3).map(move |dof| (node, dof)))
            .collect();
        assert_eq!(dependents(&deck), expected);
    }

    #[test]
    fn the_reference_node_and_the_rotation_node_in_the_set_get_no_mpc() {
        let cards = "*NSET,NSET=BODY\n7,9,10\n*RIGID BODY,NSET=BODY,REF NODE=9,ROT NODE=10\n";
        let deck = read(&cube(cards));

        assert_eq!(dependents(&deck), [(7, 1), (7, 2), (7, 3)]);
    }

    #[test]
    fn the_card_data_of_a_rigid_body_is_kept_in_the_model() {
        let deck = read(&cube(RIGID_BODY));

        let [body] = deck.model.rigid_bodies.as_slice() else {
            panic!("{:?}", deck.model.rigid_bodies);
        };
        assert_eq!(body.nodes, [5, 6, 7, 8]);
        assert_eq!((body.reference, body.rotation), (9, 10));
    }

    /// Displacements of the cube's nodes with node 7 where the rigid body motion puts it:
    /// a quarter turn about z (rotation vector (0, 0, π/2) on node 10) about the reference
    /// node, which itself moves by (0.3, 0.2, −0.1). The arm (1, 1/2, −2) of node 7 turns
    /// into (−1/2, 1, −2).
    fn quarter_turn(deck: &Deck) -> Vec<[f64; 3]> {
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        displacements[10] = [0.0, 0.0, std::f64::consts::FRAC_PI_2];
        displacements[9] = [0.3, 0.2, -0.1];
        displacements[7] = [0.3 - 1.5, 0.2 + 0.5, -0.1];
        displacements
    }

    fn of_node_7(dof: usize) -> RigidMpc {
        RigidMpc {
            reference: 9,
            rotation: 10,
            node: 7,
            dof,
        }
    }

    #[test]
    fn the_residual_of_a_rigid_mpc_vanishes_for_a_finite_rigid_body_motion() {
        let deck = read(&cube(RIGID_BODY));
        let displacements = quarter_turn(&deck);

        for dof in 1..=3 {
            let residual = of_node_7(dof)
                .linearised(&deck.model, &displacements)
                .residual;
            assert!(residual.abs() < 1e-14, "direction {dof}: {residual}");
        }
    }

    #[test]
    fn the_residual_of_a_rigid_mpc_is_how_far_the_node_is_from_its_place_in_the_body() {
        let deck = read(&cube(RIGID_BODY));
        let mut displacements = quarter_turn(&deck);
        displacements[7][1] += 0.25;

        let residuals = [1, 2, 3].map(|dof| {
            let mpc = of_node_7(dof);
            mpc.linearised(&deck.model, &displacements).residual
        });

        for (residual, expected) in residuals.iter().zip([0.0, 0.25, 0.0]) {
            assert!((residual - expected).abs() < 1e-14, "{residuals:?}");
        }
    }

    #[test]
    fn at_zero_displacements_a_rigid_mpc_is_linearised_as_in_a_step_that_does_not_iterate() {
        let deck = read(&cube(RIGID_BODY));
        let at_rest = vec![[0.0; 3]; deck.model.nodes.len()];

        for dof in 1..=3 {
            let mpc = of_node_7(dof);
            let linear = super::rigid_mpc(&deck.model, 9, 10, 7, dof);
            assert_eq!(mpc.linearised(&deck.model, &at_rest).terms, linear.terms);
        }
    }

    #[test]
    fn the_coefficients_of_a_rigid_mpc_are_the_derivatives_of_its_residual() {
        let deck = read(&cube(RIGID_BODY));
        // Far from a rigid body motion and from the small-rotation branches of ccx.
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        displacements[10] = [0.7, -0.4, 1.1];
        displacements[9] = [0.3, 0.2, -0.1];
        displacements[7] = [0.05, -0.02, 0.4];
        let step = 1e-6;

        for dof in 1..=3 {
            let mpc = of_node_7(dof);
            let residual_at = |node: NodeId, direction: usize, shift: f64| {
                let mut moved = displacements.clone();
                moved[node][direction - 1] += shift;
                mpc.linearised(&deck.model, &moved).residual
            };
            for term in mpc.linearised(&deck.model, &displacements).terms {
                let ahead = residual_at(term.node, term.dof, step);
                let behind = residual_at(term.node, term.dof, -step);
                let difference = (ahead - behind) / (2.0 * step);
                assert!(
                    (difference - term.coefficient).abs() < 1e-8,
                    "MPC of direction {dof}, node {} direction {}: {difference} by \
                     differences, coefficient {}",
                    term.node,
                    term.dof,
                    term.coefficient
                );
            }
        }
    }
}
