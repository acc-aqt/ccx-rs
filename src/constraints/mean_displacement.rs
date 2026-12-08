//! `*DISTRIBUTING COUPLING` (ccx distributingcouplings.f): the weighted mean displacement of
//! the coupled nodes is the displacement of the reference node.

use std::collections::HashSet;

use super::{Equations, ZERO_COEFFICIENT};
use crate::model::{Equation, EquationTerm, NodeId};

/// Adds the three MPCs of a mean-displacement coupling to `equations`: per direction,
/// Σ wᵢ·uᵢ − (Σ wᵢ)·u(reference) = 0 over the coupled `nodes` with their weights. The first
/// node is the dependent one. A node is coupled once and the reference node not at all. The
/// error is the message for the card.
pub(crate) fn couple_mean_displacement(
    equations: &mut Equations,
    nodes: &[(NodeId, f64)],
    reference: NodeId,
) -> Result<(), String> {
    let Some(&(dependent, weight)) = nodes.first() else {
        return Err("a distributing coupling needs at least one coupled node".to_string());
    };
    if weight.abs() < ZERO_COEFFICIENT {
        return Err(format!(
            "the weight of node {dependent}, the first coupled node and so the dependent one, \
             is zero"
        ));
    }
    // ccx 2.24 keeps two terms of one DOF in an MPC apart and then loses a part of the load.
    let mut seen = HashSet::from([reference]);
    if let Some(&(node, _)) = nodes.iter().find(|&&(node, _)| !seen.insert(node)) {
        return Err(if node == reference {
            format!("the reference node {node} is one of the coupled nodes")
        } else {
            format!("node {node} is listed twice")
        });
    }
    let total: f64 = nodes.iter().map(|&(_, weight)| weight).sum();
    for dof in 1..=3 {
        if equations.is_dependent(dependent, dof) {
            return Err(format!(
                "DOF {dof} of node {dependent}, the first coupled node, is already the dependent \
                 DOF of an equation"
            ));
        }
        let term = |(node, coefficient)| EquationTerm {
            node,
            dof,
            coefficient,
        };
        let terms = nodes.iter().copied().chain([(reference, -total)]);
        equations.push(Equation {
            terms: terms.map(term).collect(),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};

    /// A unit cube of one C3D8 element and the reference node 9 of the `DCOUP3D` element 2.
    fn cube(cards: &str) -> String {
        format!(
            "\
*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*ELEMENT,TYPE=DCOUP3D,ELSET=EREF
2,9
*NODE
9,.5,.5,2.
*NSET,NSET=TOP
7,8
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

    fn terms(deck: &Deck) -> Vec<Vec<(usize, usize, f64)>> {
        let equations = deck.equations.as_slice().iter();
        equations
            .map(|equation| {
                let terms = equation.terms.iter();
                terms.map(|t| (t.node, t.dof, t.coefficient)).collect()
            })
            .collect()
    }

    #[test]
    fn the_weighted_displacements_of_the_coupled_nodes_sum_to_that_of_the_reference_node() {
        let deck = read(&cube(
            "*DISTRIBUTING COUPLING,ELSET=EREF\n6,2.\nTOP,.5\n5,1.\n",
        ));

        let expected: Vec<Vec<_>> = (1..=3)
            .map(|dof| {
                vec![
                    (6, dof, 2.0),
                    (7, dof, 0.5),
                    (8, dof, 0.5),
                    (5, dof, 1.0),
                    (9, dof, -4.0),
                ]
            })
            .collect();
        assert_eq!(terms(&deck), expected);
    }
}
