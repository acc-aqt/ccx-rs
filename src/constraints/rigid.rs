//! `*RIGID BODY` (ccx rigidbodys.f, rigidmpc.f): every node of the body follows the
//! translation of the reference node and the rotation held on the rotation node.

use super::Equations;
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
            equations.push(rigid_mpc(model, body.reference, body.rotation, node, dof));
        }
    }
    Ok(())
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
    Equation {
        terms: translations.into_iter().chain(rotations).collect(),
    }
}

#[cfg(test)]
mod tests {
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
}
