//! `*MPC` MEANROT (ccx usermpc.f, umpc_mean_rot.f): the mean rotation of a cloud of nodes
//! about an axis is the value of DOF 1 of the axis node.

use super::nonlinear::{Linearisation, NonlinearMpc};
use super::{Equations, SMALL_DEPENDENT_COEFFICIENT, input_position, term};
use crate::material::{cross, dot};
use crate::model::{Dof, Equation, EquationTerm, MeanRotation, Model, NodeId};

/// Whose mean rotation an MPC is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Cloud {
    /// The nodes of an `*MPC` MEANROT card.
    Card,
    /// The expanded nodes of a structural element at an original node (ccx MEANROTBS). One
    /// on the rotation axis does not count. The last one never has the dependent DOF, so
    /// that the MPCs of the original node can have it.
    Section,
}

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
    let coefficients = coefficients(model, rotation, Cloud::Card)?;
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
    push(
        equations,
        rotation,
        &coefficients,
        first,
        dependent,
        Cloud::Card,
    )
}

/// Makes the MPC that the expanded nodes `rotation` of a structural element turn by the angle
/// on DOF 1 of the axis node on average. Returns `false` and makes none if all of them lie on
/// the rotation axis.
pub(crate) fn fix_section_rotation(
    model: &Model,
    equations: &mut Equations,
    rotation: &MeanRotation,
) -> Result<bool, String> {
    let coefficients = coefficients(model, rotation, Cloud::Section)?;
    let Some((last, others)) = coefficients.split_last() else {
        return Ok(false);
    };
    if coefficients.iter().flatten().all(|&c| c == 0.0) {
        return Ok(false);
    }
    let largest_free = |(index, of_node): (usize, &[f64; 3])| {
        let node = rotation.nodes[index];
        let candidates = (1..=3).filter(|&dof| {
            let coefficient = of_node[dof - 1];
            coefficient.abs() > SMALL_DEPENDENT_COEFFICIENT
                && coefficient * last[dof - 1] <= 0.0
                && !equations.is_dependent(node, dof)
        });
        let size = |dof: Dof| of_node[dof - 1].abs();
        let largest = candidates.reduce(|a, b| if size(b) > size(a) { b } else { a });
        largest.map(|dof| (index, dof))
    };
    let (first, dependent) = others
        .iter()
        .enumerate()
        .find_map(largest_free)
        .ok_or("the other rotations and moments there leave no DOF for it")?;
    push(
        equations,
        rotation,
        &coefficients,
        first,
        dependent,
        Cloud::Section,
    )?;
    Ok(true)
}

/// Appends the MPC with the `coefficients` of the nodes of `rotation`; DOF `dependent` of the
/// node at the place `first` is the dependent one.
fn push(
    equations: &mut Equations,
    rotation: &MeanRotation,
    coefficients: &[[f64; 3]],
    first: usize,
    dependent: Dof,
    cloud: Cloud,
) -> Result<(), String> {
    let nodes = &rotation.nodes;
    let mut order: Vec<usize> = (0..nodes.len()).collect();
    order.swap(0, first);
    let mut dofs = [1, 2, 3];
    dofs.swap(0, dependent - 1);
    let mut terms = Vec::with_capacity(3 * nodes.len() + 1);
    for (place, &index) in order.iter().enumerate() {
        let dofs = if place == 0 { dofs } else { [1, 2, 3] };
        terms.extend(dofs.map(|dof| term(nodes[index], dof, coefficients[index][dof - 1])));
    }
    terms.push(term(rotation.axis_node, 1, -(nodes.len() as f64)));
    equations.push_nonlinear(
        Equation::homogeneous(terms),
        NonlinearMpc::MeanRotation(cloud),
    )
}

/// The mean rotation for finite angles (ccx umpc_mean_rot.f), at `displacements` (by node
/// id): g = Σ asin(a · (pᵢ × xᵢ) / (|pᵢ|·|xᵢ|)) − n·θ, with pᵢ and xᵢ where node i was and
/// is from the axis through the centre of the nodes, so that each node counts with the
/// angle it has turned by, up to a quarter turn.
///
/// `terms` are those of the MPC as it was linearised last, or as [`fix_mean_rotation`] made
/// it: they give the nodes and the dependent DOF. The dependent DOF stays while its
/// coefficient is not small. Else the largest coefficient on a DOF that is not `taken`
/// (the dependent DOF of an MPC or one with a boundary condition) names the new one, which
/// then changes places with the first term. The error is a message.
pub(super) fn linearised(
    cloud: Cloud,
    model: &Model,
    displacements: &[[f64; 3]],
    terms: &[EquationTerm],
    taken: &dyn Fn(NodeId, Dof) -> bool,
) -> Result<Linearisation, String> {
    let (angle, of_nodes) = terms.split_last().expect("an MPC has terms");
    let nodes: Vec<NodeId> = of_nodes.iter().step_by(3).map(|term| term.node).collect();
    let count = nodes.len() as f64;
    let position = |node: NodeId| input_position(model, node);
    let axis = position(angle.node);
    let length = dot(axis, axis).sqrt();
    let axis = axis.map(|component| component / length);
    let mean = |of: &dyn Fn(NodeId) -> [f64; 3]| -> [f64; 3] {
        let sum = nodes.iter().fold([0.0; 3], |sum, &node| {
            let value = of(node);
            std::array::from_fn(|i| sum[i] + value[i])
        });
        sum.map(|component| component / count)
    };
    let centre = mean(&position);
    let shift = mean(&|node| displacements[node]);
    let from_axis = |arm: [f64; 3]| -> [f64; 3] {
        let along = dot(arm, axis);
        std::array::from_fn(|i| arm[i] - along * axis[i])
    };
    let spread: f64 = nodes
        .iter()
        .flat_map(|&node| (0..3).map(move |i| (node, i)))
        .map(|(node, i)| (position(node)[i] - centre[i]).powi(2))
        .sum();
    // Unlike usermpc.f, umpc_mean_rot.f compares with the mean squared distance.
    let close = spread / count * 1e-10;
    let mut coefficients = vec![[0.0; 3]; nodes.len()];
    let mut turned = 0.0;
    for (index, &node) in nodes.iter().enumerate() {
        let at = position(node);
        let was: [f64; 3] = std::array::from_fn(|i| at[i] - centre[i]);
        let is: [f64; 3] = std::array::from_fn(|i| displacements[node][i] - shift[i] + was[i]);
        let (was, is) = (from_axis(was), from_axis(is));
        let was_squared = dot(was, was);
        if was_squared < close {
            if cloud == Cloud::Section {
                continue;
            }
            return Err(format!(
                "node {node} of a mean rotation lies on the rotation axis through the centre \
                 of the nodes, which is not supported"
            ));
        }
        let is_squared = dot(is, is);
        let lengths = (was_squared * is_squared).sqrt();
        let sine = dot(axis, cross(was, is)) / lengths;
        turned += sine.asin();
        let about = cross(axis, was);
        for direction in 0..3 {
            let slope = (about[direction] / lengths - sine * is[direction] / is_squared)
                / (1.0 - sine * sine).sqrt();
            // The mean displacement of the nodes is taken off each.
            for (other, coefficient) in coefficients.iter_mut().enumerate() {
                coefficient[direction] += if other == index {
                    slope * (1.0 - 1.0 / count)
                } else {
                    -slope / count
                };
            }
        }
    }
    let mut terms = terms.to_vec();
    for (place, term) in terms[..3 * nodes.len()].iter_mut().enumerate() {
        term.coefficient = coefficients[place / 3][term.dof - 1];
    }
    let last = terms.len() - 1;
    terms[last].coefficient = -count;
    if terms[0].coefficient.abs() < SMALL_DEPENDENT_COEFFICIENT {
        let place = new_dependent(cloud, &terms[..last], taken)?;
        terms.swap(0, place);
    }
    Ok(Linearisation {
        terms,
        residual: turned - count * displacements[angle.node][0],
    })
}

/// The place among the `terms` of the nodes of a mean rotation of the one that becomes the
/// dependent DOF when the first term cannot stay it: that of the largest coefficient on a
/// DOF that is not `taken`. ccx 2.24 takes it on any node, but then leaves the nodes of the
/// terms as they were and gives them the coefficients of each other (nonlinmpc.f), so here
/// it has to be on the node of the first term.
fn new_dependent(
    cloud: Cloud,
    terms: &[EquationTerm],
    taken: &dyn Fn(NodeId, Dof) -> bool,
) -> Result<usize, String> {
    let first = terms[0];
    let (candidates, last_node) = match cloud {
        Cloud::Card => (terms, &[][..]),
        Cloud::Section => terms.split_at(terms.len() - 3),
    };
    let against_last = |term: &EquationTerm| {
        let of_last = last_node.iter().find(|last| last.dof == term.dof);
        of_last.is_none_or(|last| term.coefficient * last.coefficient <= 0.0)
    };
    let mut largest = SMALL_DEPENDENT_COEFFICIENT;
    let mut place = None;
    for (index, term) in candidates.iter().enumerate().skip(1) {
        if term.coefficient.abs() > largest && against_last(term) && !taken(term.node, term.dof) {
            largest = term.coefficient.abs();
            place = Some(index);
        }
    }
    let place = place.ok_or_else(|| {
        format!(
            "no DOF of the nodes of the mean rotation with node {} can be the dependent DOF \
             at the displacements reached: each has a boundary condition, is the dependent \
             DOF of an MPC or has too small a coefficient",
            first.node
        )
    })?;
    let now = terms[place];
    if now.node != first.node {
        return Err(format!(
            "the dependent DOF of a mean rotation would change from node {} to node {} (the \
             coefficient of direction {} of node {} became too small), which is not \
             supported: only another direction of the same node is",
            first.node, now.node, first.dof, first.node
        ));
    }
    Ok(place)
}

/// The coefficients of the three DOFs of each node of `rotation`.
fn coefficients(
    model: &Model,
    rotation: &MeanRotation,
    cloud: Cloud,
) -> Result<Vec<[f64; 3]>, String> {
    let position = |node: NodeId| input_position(model, node);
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
            if cloud == Cloud::Section {
                turns.push([0.0; 3]);
                continue;
            }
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
    use super::{Cloud, linearised};
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::{Dof, EquationTerm, NodeId};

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

    fn terms_of(terms: &[EquationTerm]) -> Vec<(usize, usize, f64)> {
        let terms = terms.iter();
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

    const TOP_FACE_ABOUT_Z: &str = "*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,9\n";

    fn free(_: NodeId, _: Dof) -> bool {
        false
    }

    /// The displacements that turn the top face of the cube by `angle` about the z axis
    /// through its centre and move it by `shift`, with `angle` on DOF 1 of node 9.
    fn top_face_turned(deck: &Deck, angle: f64, shift: [f64; 3]) -> Vec<[f64; 3]> {
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        let (sin, cos) = angle.sin_cos();
        for (node, displacement) in displacements.iter_mut().enumerate().skip(5).take(4) {
            let at = deck.model.node(node).unwrap();
            let (x, y) = (at[0] - 0.5, at[1] - 0.5);
            let turned = [cos * x - sin * y, sin * x + cos * y];
            *displacement = [turned[0] - x + shift[0], turned[1] - y + shift[1], shift[2]];
        }
        displacements[9][0] = angle;
        displacements
    }

    #[test]
    fn the_residual_of_a_mean_rotation_vanishes_when_the_nodes_turn_by_the_angle() {
        let deck = read(&cube(TOP_FACE_ABOUT_Z));
        let terms = &deck.equations.as_slice()[0].terms;
        let displacements = top_face_turned(&deck, 0.8, [0.3, -0.2, 0.1]);

        let residual = linearised(Cloud::Card, &deck.model, &displacements, terms, &free)
            .unwrap()
            .residual;

        assert!(residual.abs() < 1e-14, "{residual}");
    }

    #[test]
    fn the_residual_of_a_mean_rotation_is_the_sum_of_the_angles_the_nodes_are_ahead_by() {
        let deck = read(&cube(TOP_FACE_ABOUT_Z));
        let terms = &deck.equations.as_slice()[0].terms;
        let mut displacements = top_face_turned(&deck, 0.8, [0.0; 3]);
        displacements[9][0] = 0.5;

        let residual = linearised(Cloud::Card, &deck.model, &displacements, terms, &free)
            .unwrap()
            .residual;

        // Four nodes, each 0.3 ahead of the angle of the axis node.
        assert!((residual - 1.2).abs() < 1e-14, "{residual}");
    }

    #[test]
    fn at_zero_displacements_a_mean_rotation_is_linearised_as_in_a_step_that_does_not_iterate() {
        let cards = "*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,10\n";
        let deck = read(&cube(cards));
        let linear = &deck.equations.as_slice()[0].terms;
        let at_rest = vec![[0.0; 3]; deck.model.nodes.len()];

        let linearisation = linearised(Cloud::Card, &deck.model, &at_rest, linear, &free).unwrap();

        assert_terms(&terms_of(&linearisation.terms), &terms_of(linear));
        assert_eq!(linearisation.residual, 0.0);
    }

    #[test]
    fn the_coefficients_of_a_mean_rotation_are_the_derivatives_of_its_residual() {
        // A skew axis, and the second direction of node 5 as the dependent DOF.
        let cards = "*NODE\n11,1.,2.,3.\n*MPC\nMEANROT,5,5,5,6,6,6,7,7,7,8,8,8,11\n";
        let deck = read(&cube(cards));
        let terms = &deck.equations.as_slice()[0].terms;
        // Far from a rotation of the nodes as one.
        let mut displacements = top_face_turned(&deck, 0.6, [0.1, 0.0, -0.2]);
        displacements[5] = [0.11, -0.07, 0.2];
        displacements[7][2] += 0.3;
        displacements[11] = [0.4, 0.0, 0.0];
        let residual_at = |node: NodeId, dof: Dof, shift: f64| {
            let mut moved = displacements.clone();
            moved[node][dof - 1] += shift;
            let linearisation = linearised(Cloud::Card, &deck.model, &moved, terms, &free);
            linearisation.unwrap().residual
        };
        let step = 1e-6;

        let linearisation =
            linearised(Cloud::Card, &deck.model, &displacements, terms, &free).unwrap();

        let dofs = |terms: &[EquationTerm]| -> Vec<_> {
            terms.iter().map(|term| (term.node, term.dof)).collect()
        };
        assert_eq!(dofs(&linearisation.terms), dofs(terms));
        for term in linearisation.terms {
            let ahead = residual_at(term.node, term.dof, step);
            let behind = residual_at(term.node, term.dof, -step);
            let difference = (ahead - behind) / (2.0 * step);
            assert!(
                (difference - term.coefficient).abs() < 1e-8,
                "node {} direction {}: {difference} by differences, coefficient {}",
                term.node,
                term.dof,
                term.coefficient
            );
        }
    }

    /// Whether a DOF of the nodes 6 to 8 is asked for.
    fn of_another_node(node: NodeId, _: Dof) -> bool {
        node != 5
    }

    #[test]
    fn a_mean_rotation_whose_dependent_dof_loses_its_coefficient_takes_another_dof_of_the_node() {
        let deck = read(&cube(TOP_FACE_ABOUT_Z));
        let terms = &deck.equations.as_slice()[0].terms;
        assert_eq!((terms[0].node, terms[0].dof), (5, 1));
        // Turned back by an eighth of a turn, node 5 stands at (−1/√2, 0) from the centre and
        // turns about z by its displacement in direction 1 no more.
        let displacements = top_face_turned(&deck, -std::f64::consts::FRAC_PI_4, [0.0; 3]);

        let turned = linearised(
            Cloud::Card,
            &deck.model,
            &displacements,
            terms,
            &of_another_node,
        )
        .unwrap();

        let dofs: Vec<_> = turned.terms.iter().map(|t| (t.node, t.dof)).collect();
        assert_eq!(dofs[..4], [(5, 2), (5, 1), (5, 3), (6, 1)]);
        assert!((turned.terms[0].coefficient + 2f64.sqrt()).abs() < 1e-12);
        assert!(turned.terms[1].coefficient.abs() < 1e-12);
    }

    #[test]
    fn a_mean_rotation_keeps_the_dependent_dof_it_has_while_its_coefficient_is_large_enough() {
        let deck = read(&cube(TOP_FACE_ABOUT_Z));
        let mut terms = deck.equations.as_slice()[0].terms.clone();
        // As the last linearisation left them: direction 2 of node 5 first.
        terms.swap(0, 1);
        let at_rest = vec![[0.0; 3]; deck.model.nodes.len()];

        let linearisation = linearised(Cloud::Card, &deck.model, &at_rest, &terms, &free).unwrap();

        let first = linearisation.terms[..2].iter();
        let first: Vec<_> = first.map(|t| (t.node, t.dof, t.coefficient)).collect();
        assert_terms(&first, &[(5, 2, -1.0), (5, 1, 1.0)]);
    }

    #[test]
    fn a_mean_rotation_that_would_take_its_dependent_dof_on_another_node_is_an_error() {
        let deck = read(&cube(TOP_FACE_ABOUT_Z));
        let terms = &deck.equations.as_slice()[0].terms;
        let displacements = top_face_turned(&deck, -std::f64::consts::FRAC_PI_4, [0.0; 3]);
        let taken = |node: NodeId, _: Dof| node == 5;

        let error =
            linearised(Cloud::Card, &deck.model, &displacements, terms, &taken).unwrap_err();

        assert!(
            error.contains("from node 5 to node") && error.contains("not supported"),
            "{error}"
        );
    }

    #[test]
    fn a_mean_rotation_without_a_dof_left_to_depend_on_is_an_error() {
        let deck = read(&cube(TOP_FACE_ABOUT_Z));
        let terms = &deck.equations.as_slice()[0].terms;
        let displacements = top_face_turned(&deck, -std::f64::consts::FRAC_PI_4, [0.0; 3]);
        let taken = |_: NodeId, _: Dof| true;

        let error =
            linearised(Cloud::Card, &deck.model, &displacements, terms, &taken).unwrap_err();

        assert!(error.contains("no DOF"), "{error}");
    }
}
