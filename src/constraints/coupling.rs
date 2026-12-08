//! `*COUPLING` with `*KINEMATIC` (ccx couplings.f, mpcadd.f): the nodes of a surface follow
//! the reference node as a rigid body in the chosen DOFs.

use super::rigid::{RigidMpc, fix_rigidly};
use super::{Equations, SMALL_DEPENDENT_COEFFICIENT, input_position, term};
use crate::model::{Dof, Equation, KinematicCoupling, Model, NodeId, Transform};

/// Components below this get no term (ccx mpcadd.f).
const ZERO_COMPONENT: f64 = 1e-30;

/// `*COUPLING` with `*KINEMATIC` as the two cards give it.
pub(crate) struct KinematicCard {
    /// `REF NODE=`.
    pub reference: NodeId,
    /// The nodes of `SURFACE=`, ascending, each once.
    pub nodes: Vec<NodeId>,
    /// The first and last DOF of each data line of `*KINEMATIC`: global directions, or with
    /// an orientation the local directions at each node.
    pub dofs: Vec<(Dof, Dof)>,
    /// `ORIENTATION=`: the local axes at a point.
    pub orientation: Option<Transform>,
}

/// Makes the hidden nodes and the MPCs of the kinematic coupling of `card`, and adds the
/// coupling to the model. The MPCs are appended to `equations` in ccx's order: with an
/// orientation those of the duplicates first; then line by line of `*KINEMATIC`, node by
/// node. The error is the message for the card.
///
/// With an orientation every node of the surface gets a duplicate, a node made at its
/// position: the duplicates follow the reference node in all DOFs, and the nodes of the
/// surface follow them in the local directions listed.
pub(crate) fn couple_kinematically(
    model: &mut Model,
    equations: &mut Equations,
    card: &KinematicCard,
) -> Result<(), String> {
    let reference = card.reference;
    let rotation = new_node(model, input_position(model, reference));
    let follows = |node, dof| RigidMpc {
        reference,
        rotation,
        node,
        dof,
    };
    let mut duplicates = Vec::new();
    if card.orientation.is_some() {
        for &node in &card.nodes {
            let duplicate = new_node(model, input_position(model, node));
            for dof in 1..=3 {
                fix_rigidly(model, equations, follows(duplicate, dof))?;
            }
            duplicates.push(duplicate);
        }
    }
    for &(first, last) in &card.dofs {
        for (index, &node) in card.nodes.iter().enumerate() {
            for dof in first..=last {
                // ccx leaves out a constraint that has no dependent DOF left, without a word.
                match &card.orientation {
                    None => fix_rigidly(model, equations, follows(node, dof))?,
                    Some(orientation) => {
                        let axes = orientation.axes_at(input_position(model, node));
                        let along = axes.map(|row| row[dof - 1]);
                        let link = local_link(equations, node, duplicates[index], along);
                        let link = link.ok_or_else(|| {
                            format!(
                                "node {node} of the surface cannot follow the reference node \
                                 in the local direction {dof}: its DOFs are already dependent \
                                 DOFs of MPCs, which is not supported"
                            )
                        })?;
                        equations.push(link)?;
                    }
                }
            }
        }
    }
    let coupling = KinematicCoupling {
        reference,
        rotation,
    };
    model.kinematic_couplings.push(coupling);
    Ok(())
}

/// The MPC that makes `node` move like `duplicate`, a node at the same place, along the unit
/// vector `along` (ccx mpcadd.f): Σ along(i)·(u_node(i) − u_duplicate(i)) = 0. The dependent
/// DOF is the DOF of `node` with the largest component that is not a dependent DOF already;
/// the terms follow by falling component, cyclically. `None` if no DOF is left for it.
fn local_link(
    equations: &Equations,
    node: NodeId,
    duplicate: NodeId,
    along: [f64; 3],
) -> Option<Equation> {
    let mut by_size: [Dof; 3] = [1, 2, 3];
    // ccx sorts with dsort.f, which is not stable: among equal components it may pick
    // another DOF than this, which changes the result by round-off only.
    by_size.sort_by(|&a, &b| along[b - 1].abs().total_cmp(&along[a - 1].abs()));
    let dependent = by_size.iter().position(|&dof| {
        !equations.is_dependent(node, dof) && along[dof - 1].abs() >= SMALL_DEPENDENT_COEFFICIENT
    })?;
    let dofs = (0..3).map(|shift| by_size[(dependent + shift) % 3]);
    let dofs = dofs.filter(|&dof| along[dof - 1].abs() >= ZERO_COMPONENT);
    let terms = dofs.flat_map(|dof| {
        let coefficient = along[dof - 1];
        [
            term(node, dof, coefficient),
            term(duplicate, dof, -coefficient),
        ]
    });
    Some(Equation::homogeneous(terms.collect()))
}

/// A node that is not in the deck, with the next free number (ccx: nk+1).
fn new_node(model: &mut Model, at: [f64; 3]) -> NodeId {
    model.nodes.push(Some(at));
    model.nodes.len() - 1
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::{Equation, NodeId};

    /// A unit cube of one C3D8 element and the reference node 9 at (0, 1/2, 3); the surface
    /// TOP is its face z = 1 (nodes 5 to 8). `cards` stand before the step.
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
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*SURFACE,NAME=TOP
1,S2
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
        let source = DeckSource::in_memory([("coupling.inp", text)]);
        read_deck(&source, "coupling.inp", &mut Vec::new())
            .unwrap_or_else(|error| panic!("{error}"))
    }

    fn terms(equation: &Equation) -> Vec<(NodeId, usize, f64)> {
        let terms = equation.terms.iter();
        terms.map(|t| (t.node, t.dof, t.coefficient)).collect()
    }

    fn all_terms(deck: &Deck) -> Vec<Vec<(NodeId, usize, f64)>> {
        deck.equations.as_slice().iter().map(terms).collect()
    }

    const COUPLING: &str = "*COUPLING,REF NODE=9,SURFACE=TOP,CONSTRAINT NAME=C1\n";

    #[test]
    fn the_listed_dofs_of_the_surface_nodes_follow_the_reference_node_and_a_hidden_rotation_node() {
        let deck = read(&cube(&format!("{COUPLING}*KINEMATIC\n3,3\n")));

        // The rotation is held on the new node 10 at the reference node. A surface node at
        // (x, y, −2) from the reference node moves in z by u3 + w1·y − w2·x.
        assert_eq!(deck.model.node(10), Some([0.0, 0.5, 3.0]));
        let follows = |node, x: f64, y: f64| {
            vec![
                (node, 3, 1.0),
                (9, 3, -1.0),
                (10, 1, -y),
                (10, 2, x),
                (10, 3, 0.0),
            ]
        };
        let expected = [
            follows(5, 0.0, -0.5),
            follows(6, 1.0, -0.5),
            follows(7, 1.0, 0.5),
            follows(8, 0.0, 0.5),
        ];
        assert_eq!(all_terms(&deck), expected);
    }

    fn assert_terms(actual: &Equation, expected: &[(NodeId, usize, f64)]) {
        let actual = terms(actual);
        assert_eq!(actual.len(), expected.len(), "{actual:?}");
        for (a, e) in actual.iter().zip(expected) {
            assert_eq!((a.0, a.1), (e.0, e.1), "{actual:?}");
            assert!((a.2 - e.2).abs() < 1e-15, "{actual:?}");
        }
    }

    #[test]
    fn with_an_orientation_the_surface_nodes_are_tied_in_local_directions_to_rigid_duplicates() {
        // The axis of the cylindrical system runs along z through (2, 1/2, 0).
        let cards = "*ORIENTATION,NAME=CYL,SYSTEM=CYLINDRICAL\n2,.5,0,2,.5,1\n\
             *COUPLING,REF NODE=9,SURFACE=TOP,ORIENTATION=CYL,CONSTRAINT NAME=C1\n*KINEMATIC\n2\n";
        let deck = read(&cube(cards));

        // After the rotation node 10 come the duplicates 11 to 14 of the nodes 5 to 8, each
        // with the three MPCs of a rigid body.
        for (duplicate, node) in (11..=14).zip(5..=8) {
            assert_eq!(deck.model.node(duplicate), deck.model.node(node));
        }
        let equations = deck.equations.as_slice();
        assert_eq!(equations.len(), 16);
        let rigid: Vec<_> = equations[..12].iter().map(|e| e.dependent()).collect();
        let expected = (11..=14).flat_map(|node| (1..=3).map(move |dof| (node, dof)));
        assert!(rigid.iter().map(|t| (t.node, t.dof)).eq(expected));
        assert_eq!(terms(&equations[0])[1..3], [(9, 1, -1.0), (10, 1, 0.0)]);
        // Node 5 lies at (−2, −1/2) from the axis, so its tangential direction is
        // (1/2, −2, 0)/√4.25. The DOF with the largest component is the dependent one.
        let length = 4.25_f64.sqrt();
        let (x, y) = (0.5 / length, -2.0 / length);
        let tangential = [(5, 2, y), (11, 2, -y), (5, 1, x), (11, 1, -x)];
        assert_terms(&equations[12], &tangential);
        let dependents: Vec<_> = equations[12..].iter().map(|e| e.dependent().node).collect();
        assert_eq!(dependents, [5, 6, 7, 8]);
    }

    #[test]
    fn a_local_direction_takes_the_largest_component_that_is_still_free_as_dependent_dof() {
        // Local axes 1 and 2 along (3, 2, 2) and (4, −3.5, −2.5): both are largest in x.
        let cards = "*ORIENTATION,NAME=OR\n3,2,2,4,-3.5,-2.5\n\
             *COUPLING,REF NODE=9,SURFACE=TOP,ORIENTATION=OR,CONSTRAINT NAME=C1\n*KINEMATIC\n1,2\n";
        let deck = read(&cube(cards));

        let equations = deck.equations.as_slice();
        let (first, second) = (17.0_f64.sqrt(), 34.5_f64.sqrt());
        let along_1 = [
            (5, 1, 3.0 / first),
            (11, 1, -3.0 / first),
            (5, 2, 2.0 / first),
            (11, 2, -2.0 / first),
            (5, 3, 2.0 / first),
            (11, 3, -2.0 / first),
        ];
        let along_2 = [
            (5, 2, -3.5 / second),
            (11, 2, 3.5 / second),
            (5, 3, -2.5 / second),
            (11, 3, 2.5 / second),
            (5, 1, 4.0 / second),
            (11, 1, -4.0 / second),
        ];
        assert_terms(&equations[12], &along_1);
        assert_terms(&equations[13], &along_2);
    }
}
