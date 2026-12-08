//! `*MPC` MEANROT (ccx usermpc.f): the mean rotation of a cloud of nodes about an axis is
//! the value of DOF 1 of the axis node.

use super::Equations;
use crate::material::{cross, dot};
use crate::model::{Dof, Equation, EquationTerm, MeanRotation, Model, NodeId};

/// A coefficient must be larger than this for its DOF to become the dependent one.
const SMALL_DEPENDENT_COEFFICIENT: f64 = 1e-5;

/// Makes the MPC of `rotation` and appends it to `equations`. With the axis a through the
/// centre of the nodes and pᵢ the position of node i from that axis, the node turns by
/// (a × pᵢ)·uᵢ / |pᵢ|² about it, linearised at the initial positions; the mean displacement
/// of the nodes is taken off uᵢ first. The MPC is Σ (a × pᵢ)/|pᵢ|² · (uᵢ − ū) − n·θ = 0
/// with θ on DOF 1 of the axis node.
///
/// The dependent DOF is that of the largest coefficient of the first node that has a
/// coefficient on a DOF that is free: neither the dependent DOF of an earlier MPC nor
/// `prescribed`. The terms are those of ccx in its order: the dependent DOF, the other two
/// DOFs of its node, the other nodes with their three DOFs, DOF 1 of the axis node. The
/// error is the message for the card.
pub(crate) fn fix_mean_rotation(
    model: &Model,
    equations: &mut Equations,
    rotation: &MeanRotation,
    prescribed: impl Fn(NodeId, Dof) -> bool,
) -> Result<(), String> {
    let nodes = &rotation.nodes;
    let coefficients = coefficients(model, rotation)?;
    let free = |node, dof| !equations.is_dependent(node, dof) && !prescribed(node, dof);
    let largest_free = |(index, &node): (usize, &NodeId)| {
        let candidates = (1..=3).filter(|&dof| free(node, dof));
        let candidates = candidates.map(|dof| (dof, f64::abs(coefficients[index][dof - 1])));
        let candidates = candidates.filter(|&(_, size)| size > SMALL_DEPENDENT_COEFFICIENT);
        // Of equal coefficients ccx takes the first.
        let largest = candidates.reduce(|best, next| if next.1 > best.1 { next } else { best });
        largest.map(|(dof, _)| (index, dof))
    };
    let (first, dependent) = nodes
        .iter()
        .enumerate()
        .find_map(largest_free)
        .ok_or_else(|| {
            format!(
                "no DOF of the nodes of the mean rotation starting with node {} can be the \
                 dependent DOF: each has a boundary condition, is the dependent DOF of an \
                 earlier MPC or has too small a coefficient",
                nodes[0]
            )
        })?;
    let mut order: Vec<usize> = (0..nodes.len()).collect();
    order.swap(0, first);
    let mut dofs = [1, 2, 3];
    dofs.swap(0, dependent - 1);
    let term = |node, dof, coefficient| EquationTerm {
        node,
        dof,
        coefficient,
    };
    let mut terms = Vec::with_capacity(3 * nodes.len() + 1);
    for (place, &index) in order.iter().enumerate() {
        let dofs = if place == 0 { dofs } else { [1, 2, 3] };
        terms.extend(dofs.map(|dof| term(nodes[index], dof, coefficients[index][dof - 1])));
    }
    terms.push(term(rotation.axis_node, 1, -(nodes.len() as f64)));
    equations.push(Equation::homogeneous(terms));
    Ok(())
}

/// The coefficients of the three DOFs of each node of `rotation`.
fn coefficients(model: &Model, rotation: &MeanRotation) -> Result<Vec<[f64; 3]>, String> {
    let position = |node: NodeId| model.node(node).expect("validated node");
    let axis = position(rotation.axis_node);
    let length = dot(axis, axis).sqrt();
    if length < 1e-10 {
        return Err(format!(
            "the coordinates of node {}, the rotation axis, are zero",
            rotation.axis_node
        ));
    }
    let axis = axis.map(|component| component / length);
    let count = rotation.nodes.len() as f64;
    let mut centre = [0.0; 3];
    for &node in &rotation.nodes {
        for (sum, coordinate) in centre.iter_mut().zip(position(node)) {
            *sum += coordinate / count;
        }
    }
    let from_centre = |node| -> [f64; 3] {
        let position = position(node);
        std::array::from_fn(|i| position[i] - centre[i])
    };
    let spread = rotation.nodes.iter().map(|&node| {
        let arm = from_centre(node);
        dot(arm, arm)
    });
    // ccx compares the squared distance from the axis with this length (usermpc.f).
    let close = (spread.sum::<f64>() / count).sqrt() * 1e-10;
    let mut turns = Vec::with_capacity(rotation.nodes.len());
    for &node in &rotation.nodes {
        let arm = from_centre(node);
        let along = dot(arm, axis);
        let arm: [f64; 3] = std::array::from_fn(|i| arm[i] - along * axis[i]);
        let distance_squared = dot(arm, arm);
        if distance_squared < close {
            return Err(format!(
                "node {node} lies on the rotation axis through the centre of the nodes, which \
                 is not supported"
            ));
        }
        turns.push(cross(axis, arm).map(|component| component / distance_squared));
    }
    let mean: [f64; 3] =
        std::array::from_fn(|i| turns.iter().map(|turn| turn[i]).sum::<f64>() / count);
    let coefficients = turns.iter();
    Ok(coefficients
        .map(|turn| std::array::from_fn(|i| turn[i] - mean[i]))
        .collect())
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};

    /// A unit cube of one C3D8 element. The coordinates of the nodes 9 and 10 are axes: z,
    /// and x with the length 2. `cards` stand before the step.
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
9,0,0,1
10,2,0,0
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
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
        let source = DeckSource::in_memory([("meanrot.inp", text)]);
        read_deck(&source, "meanrot.inp", &mut Vec::new()).unwrap_or_else(|error| panic!("{error}"))
    }

    /// The terms of the one MPC of the deck with `cards`.
    fn mpc(cards: &str) -> Vec<(usize, usize, f64)> {
        let deck = read(&cube(cards));
        let [equation] = deck.equations.as_slice() else {
            panic!("{:?}", deck.equations.as_slice());
        };
        let terms = equation.terms.iter();
        terms.map(|t| (t.node, t.dof, t.coefficient)).collect()
    }

    fn assert_terms(actual: &[(usize, usize, f64)], expected: &[(usize, usize, f64)]) {
        let dofs = |terms: &[(usize, usize, f64)]| -> Vec<_> {
            terms.iter().map(|&(node, dof, _)| (node, dof)).collect()
        };
        assert_eq!(dofs(actual), dofs(expected), "{actual:?}");
        for (&(node, dof, actual), &(_, _, expected)) in actual.iter().zip(expected) {
            assert!(
                (actual - expected).abs() < 1e-12,
                "node {node}, DOF {dof}: {actual} instead of {expected}"
            );
        }
    }

    #[test]
    fn the_rotations_of_the_nodes_about_the_axis_through_their_centre_sum_to_the_angle() {
        let terms = mpc("*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,9\n");

        // The nodes are the corners of the top face, each at the distance 1/√2 from the z
        // axis through its centre. A node at p from that axis turns by (z × p)·u / |p|², and
        // the four turns sum to four times the angle on DOF 1 of node 9.
        let expected = [
            (5, 1, 1.0),
            (5, 2, -1.0),
            (5, 3, 0.0),
            (6, 1, 1.0),
            (6, 2, 1.0),
            (6, 3, 0.0),
            (7, 1, -1.0),
            (7, 2, 1.0),
            (7, 3, 0.0),
            (8, 1, -1.0),
            (8, 2, -1.0),
            (8, 3, 0.0),
            (9, 1, -4.0),
        ];
        assert_terms(&terms, &expected);
    }

    #[test]
    fn the_mean_displacement_of_the_nodes_does_not_count_as_rotation() {
        let terms = mpc("*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,9\n");

        // Three corners of the top face about z through their centre (2/3, 1/3): the turns
        // per unit displacement are (3/5, −6/5), (3/2, 3/2) and (−6/5, 3/5), and their mean
        // (3/10, 3/10) is taken off each. The largest coefficient of the first node, the one
        // in direction 2, is the dependent DOF and stands first.
        let expected = [
            (5, 2, -1.5),
            (5, 1, 0.3),
            (5, 3, 0.0),
            (6, 1, 1.2),
            (6, 2, 1.2),
            (6, 3, 0.0),
            (7, 1, -1.5),
            (7, 2, 0.3),
            (7, 3, 0.0),
            (9, 1, -3.0),
        ];
        assert_terms(&terms, &expected);
    }

    #[test]
    fn the_axis_is_the_direction_of_the_coordinates_of_the_axis_node() {
        let terms = mpc("*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,10\n");

        // About x the corners of the top face lie at y = ±1/2 from the axis through their
        // centre and turn by their displacement in z.
        let expected = [
            (5, 3, -2.0),
            (5, 2, 0.0),
            (5, 1, 0.0),
            (6, 1, 0.0),
            (6, 2, 0.0),
            (6, 3, -2.0),
            (7, 1, 0.0),
            (7, 2, 0.0),
            (7, 3, 2.0),
            (8, 1, 0.0),
            (8, 2, 0.0),
            (8, 3, 2.0),
            (10, 1, -4.0),
        ];
        assert_terms(&terms, &expected);
    }

    #[test]
    fn the_dependent_dof_is_on_the_first_node_with_a_dof_that_is_still_free() {
        let cards = "*BOUNDARY\n5,1,2\n*EQUATION\n2\n6,1,1.,7,1,-1.\n\
                     *MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,9\n";
        let deck = read(&cube(cards));

        // Node 5 has boundary conditions in the directions of its two coefficients, and
        // direction 1 of node 6 is the dependent DOF of the *EQUATION: direction 2 of node 6
        // it is. The terms of the nodes 5 and 6 change places.
        let equation = &deck.equations.as_slice()[1];
        let terms: Vec<_> = equation.terms.iter().map(|t| (t.node, t.dof)).collect();
        let expected = [
            (6, 2),
            (6, 1),
            (6, 3),
            (5, 1),
            (5, 2),
            (5, 3),
            (7, 1),
            (7, 2),
            (7, 3),
            (8, 1),
            (8, 2),
            (8, 3),
            (9, 1),
        ];
        assert_eq!(terms, expected);
        assert_eq!(equation.dependent().coefficient, 1.0);
    }

    #[test]
    fn the_card_data_of_a_mean_rotation_is_kept_in_the_model() {
        let deck = read(&cube("*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,9\n"));

        let [rotation] = deck.model.mean_rotations.as_slice() else {
            panic!("{:?}", deck.model.mean_rotations);
        };
        assert_eq!(rotation.nodes, [5, 6, 7, 8]);
        assert_eq!(rotation.axis_node, 9);
    }
}
