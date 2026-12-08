//! The `*MPC` type DIST (ccx usermpc.f, umpc_dist.f): two nodes that come no farther apart
//! than a limit. Below the limit the MPC is free and constrains nothing; at the limit it
//! is linked and keeps the nodes at that distance for as long as it has to pull them
//! together. It is a nonlinear MPC in every step, which the card makes iterate with NLGEOM.

use super::Equations;
use super::geometric::{coordinates, next, positions, push, term};
use super::nonlinear::{Before, Linearisation, NonlinearMpc};
use crate::model::{Dof, Model, NodeId};

/// The place of the term of the limit node among the terms of the MPC.
const LIMIT_TERM: usize = 6;

/// The direction of the limit node a linked MPC has its last term in: the deck fixes it
/// with a `*BOUNDARY`, so the term is nothing and the others are the constraint.
const LINKED: Dof = 1;

/// The direction of the limit node a free MPC has its last term in: a DOF of its own that
/// takes whatever the others leave, so the MPC constrains nothing.
const FREE: Dof = 2;

/// ccx umpc_dist.f: the dependent direction is one the nodes are farther apart in than this.
const APART: f64 = 1e-10;

/// `DIST, a,a,a, b,b,b, c` (ccx usermpc.f): appends the MPC that keeps the nodes `a` and `b`
/// no farther apart than the first coordinate of the node `c`. The error is the message for
/// the card.
pub(crate) fn limit_distance(
    model: &Model,
    equations: &mut Equations,
    [a, b, limit]: [NodeId; 3],
) -> Result<(), String> {
    if a == b {
        return Err(format!("*MPC DIST needs two nodes, got node {a} twice"));
    }
    if limit == a || limit == b {
        return Err(format!(
            "node {limit}, whose first coordinate is the distance of the *MPC DIST, is one of \
             the two nodes it keeps together"
        ));
    }
    push(
        model,
        equations,
        NonlinearMpc::Dist(DistMpc::new(a, b, limit)),
    )
}

/// `DIST, a,a,a, b,b,b, c`: g = |x_a − x_b|² − d² ≤ 0 with x the positions now and d the
/// first coordinate of the node `c`.
///
/// Whether it is linked is in its terms: the last one is the limit node in direction 1
/// (linked) or 2 (free), as in ccx.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct DistMpc {
    a: NodeId,
    b: NodeId,
    limit: NodeId,
    /// The force of the MPC after the last iteration (ccx `fmpc`): the internal force at
    /// its dependent DOF by the coefficient there. A linked MPC with a positive force would
    /// have to push the nodes apart.
    force: f64,
    /// Whether the last linearisation linked or freed the MPC (ccx `idiscon`).
    switched: bool,
}

impl DistMpc {
    pub(crate) fn new(a: NodeId, b: NodeId, limit: NodeId) -> Self {
        DistMpc {
            a,
            b,
            limit,
            force: 0.0,
            switched: false,
        }
    }

    /// Whether the last linearisation linked or freed the MPC.
    pub(crate) fn switched(&self) -> bool {
        self.switched
    }

    /// Takes the internal force at the dependent DOF and the coefficient there as the force
    /// of the MPC.
    pub(crate) fn keep_force(&mut self, internal: f64, coefficient: f64) {
        self.force = internal / coefficient;
    }

    /// The terms are the three of `a`, cyclically from the dependent direction, the three
    /// of `b` and the limit node with the coefficient −1. The dependent direction is the
    /// first from 1 on that the nodes are apart in in the input. ccx takes the next one
    /// when they are no more apart in it in a step, which no deck compared with ccx does:
    /// an error, as a limit node whose DOF 1 the step does not fix or whose DOF 2 is not
    /// free.
    ///
    /// The MPC is linked or freed only at the start of an attempt of an increment, as in
    /// ccx: a free one that has reached the distance is linked and brought back to it, a
    /// linked one whose force is positive is freed. A free MPC has the residual zero.
    pub(crate) fn linearised(
        &mut self,
        model: &Model,
        displacements: &[[f64; 3]],
        before: Before<'_>,
    ) -> Result<Linearisation, String> {
        let DistMpc { a, b, limit, .. } = *self;
        let in_step = !before.terms.is_empty();
        let (mut dependent, linked) = match before.terms {
            [] => (1, false),
            terms => (terms[0].dof, terms[LIMIT_TERM].dof == LINKED),
        };
        if in_step {
            check_limit_node(limit, before.taken)?;
        }
        let [at_a, at_b] = positions(model, displacements, [a, b]);
        let apart: [f64; 3] = std::array::from_fn(|i| at_a[i] - at_b[i]);
        let [[distance, ..]] = coordinates(model, [limit]);
        let beyond = apart.iter().map(|d| d * d).sum::<f64>() - distance * distance;
        let may_switch = before.point.attempt_start;
        let links = if linked {
            !(self.force > 0.0 && may_switch)
        } else {
            beyond >= 0.0 && may_switch
        };
        self.switched = links != linked;
        let mut changes = 0;
        while apart[dependent - 1].abs() <= APART {
            if in_step {
                return Err(format!(
                    "the nodes {a} and {b} of an *MPC DIST are no more apart in direction \
                     {dependent}, the direction of its dependent DOF: a change of the dependent \
                     DOF in a step is not supported"
                ));
            }
            if changes == 2 {
                return Err(format!(
                    "the nodes {a} and {b} of an *MPC DIST lie at one place, where the MPC has \
                     no dependent DOF"
                ));
            }
            dependent = next(dependent);
            changes += 1;
        }
        let of_a = [dependent, next(dependent), next(next(dependent))];
        let of_a = of_a.map(|dof| term(a, dof, 2.0 * apart[dof - 1]));
        let of_b = [1, 2, 3].map(|dof| term(b, dof, -2.0 * apart[dof - 1]));
        let of_limit = term(limit, if links { LINKED } else { FREE }, -1.0);
        Ok(Linearisation {
            terms: of_a.into_iter().chain(of_b).chain([of_limit]).collect(),
            residual: if links { beyond } else { 0.0 },
        })
    }
}

/// The limit node as umpc_dist.f asks for it: DOF 1 fixed by the deck, DOF 2 left alone.
fn check_limit_node(limit: NodeId, taken: &dyn Fn(NodeId, Dof) -> bool) -> Result<(), String> {
    if !taken(limit, LINKED) {
        return Err(format!(
            "node {limit}, which holds the distance of an *MPC DIST, has no *BOUNDARY on its \
             DOF {LINKED} in the step: the MPC could not be linked"
        ));
    }
    if taken(limit, FREE) {
        return Err(format!(
            "node {limit}, which holds the distance of an *MPC DIST, has a *BOUNDARY or an MPC \
             on its DOF {FREE}, which a free MPC needs for itself"
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{DistMpc, FREE, LIMIT_TERM, LINKED};
    use crate::constraints::nonlinear::{Before, Linearisation, StepPoint};
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::EquationTerm;

    /// A unit cube of one C3D8 element, the nodes 9 at (0.2, 0.3, 3) and 10 at (2, 1, 5),
    /// which are √7.73 apart, and the node 11 whose first coordinate is 3.
    fn cube() -> Deck {
        let text = "*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,.2,.3,3
10,2,1,5
11,3,0,0
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*MATERIAL,NAME=EL
*ELASTIC
210000.,.3
*SOLID SECTION,ELSET=EALL,MATERIAL=EL
*STEP
*STATIC
*END STEP
";
        let source = DeckSource::in_memory([("cube.inp", text)]);
        read_deck(&source, "cube.inp", &mut Vec::new()).unwrap_or_else(|error| panic!("{error}"))
    }

    const ATTEMPT_START: StepPoint = StepPoint {
        fraction: 1.0,
        new_step: false,
        attempt_start: true,
    };

    const ITERATION: StepPoint = StepPoint::END;

    fn linearised(
        mpc: &mut DistMpc,
        deck: &Deck,
        displacements: &[[f64; 3]],
        terms: &[EquationTerm],
        point: StepPoint,
    ) -> Linearisation {
        let before = Before {
            terms,
            taken: &|node, dof| (node, dof) == (11, LINKED),
            point,
        };
        mpc.linearised(&deck.model, displacements, before).unwrap()
    }

    fn at_rest(deck: &Deck) -> Vec<[f64; 3]> {
        vec![[0.0; 3]; deck.model.nodes.len()]
    }

    /// Node 10 moved along z to where it is √(3.73 + z²) from node 9.
    fn apart_in_z(deck: &Deck, z: f64) -> Vec<[f64; 3]> {
        let mut displacements = at_rest(deck);
        displacements[10][2] = z - 2.0;
        displacements
    }

    /// The MPC of the nodes 9 and 10 and its terms once it is linked: node 10 was moved
    /// beyond the distance 3 at the start of an attempt.
    fn linked(deck: &Deck) -> (DistMpc, Vec<EquationTerm>) {
        let mut mpc = DistMpc::new(9, 10, 11);
        let free = linearised(&mut mpc, deck, &at_rest(deck), &[], ATTEMPT_START).terms;
        let beyond = apart_in_z(deck, 2.5);
        let terms = linearised(&mut mpc, deck, &beyond, &free, ATTEMPT_START).terms;
        assert_eq!(terms[LIMIT_TERM].dof, LINKED);
        (mpc, terms)
    }

    #[test]
    fn a_dist_mpc_below_its_distance_is_free_with_the_term_of_its_limit_node_in_direction_2() {
        let deck = cube();
        let mut mpc = DistMpc::new(9, 10, 11);

        let free = linearised(&mut mpc, &deck, &at_rest(&deck), &[], ATTEMPT_START);

        assert_eq!(free.residual, 0.0);
        let dofs: Vec<_> = free.terms.iter().map(|t| (t.node, t.dof)).collect();
        let expected = [
            (9, 1),
            (9, 2),
            (9, 3),
            (10, 1),
            (10, 2),
            (10, 3),
            (11, FREE),
        ];
        assert_eq!(dofs, expected);
        let coefficients: Vec<f64> = free.terms.iter().map(|t| t.coefficient).collect();
        let expected = [-3.6, -1.4, -4.0, 3.6, 1.4, 4.0, -1.0];
        for (coefficient, expected) in coefficients.iter().zip(expected) {
            assert!((coefficient - expected).abs() < 1e-14, "{coefficients:?}");
        }
        assert!(!mpc.switched());
    }

    #[test]
    fn a_free_dist_mpc_beyond_its_distance_is_linked_at_the_start_of_an_attempt_only() {
        let deck = cube();
        let mut mpc = DistMpc::new(9, 10, 11);
        let free = linearised(&mut mpc, &deck, &at_rest(&deck), &[], ATTEMPT_START).terms;
        // (1.8, 0.7, 2.5): 9.98 squared, 0.98 beyond the 9 of the distance.
        let beyond = apart_in_z(&deck, 2.5);

        let in_iteration = linearised(&mut mpc, &deck, &beyond, &free, ITERATION);

        assert_eq!(in_iteration.terms[LIMIT_TERM].dof, FREE);
        assert_eq!(in_iteration.residual, 0.0);
        assert!(!mpc.switched());

        let at_start = linearised(&mut mpc, &deck, &beyond, &free, ATTEMPT_START);

        assert_eq!(at_start.terms[LIMIT_TERM].dof, LINKED);
        assert!(
            (at_start.residual - 0.98).abs() < 1e-14,
            "{}",
            at_start.residual
        );
        assert!(mpc.switched());
    }

    #[test]
    fn the_coefficients_of_a_linked_dist_mpc_are_the_derivatives_of_its_residual() {
        let deck = cube();
        let (mut mpc, terms) = linked(&deck);
        let mut displacements = apart_in_z(&deck, 2.5);
        displacements[9] = [0.31, -0.12, 0.2];
        displacements[10][1] = 0.27;
        let mut residual_at = |node: usize, dof: usize, shift: f64| {
            let mut moved = displacements.clone();
            moved[node][dof - 1] += shift;
            linearised(&mut mpc, &deck, &moved, &terms, ITERATION).residual
        };

        let step = 1e-6;
        let differences: Vec<f64> = terms[..LIMIT_TERM]
            .iter()
            .map(|term| {
                let ahead = residual_at(term.node, term.dof, step);
                let behind = residual_at(term.node, term.dof, -step);
                (ahead - behind) / (2.0 * step)
            })
            .collect();

        let now = linearised(&mut mpc, &deck, &displacements, &terms, ITERATION);
        assert_eq!(now.terms[LIMIT_TERM].coefficient, -1.0);
        for (term, difference) in now.terms.iter().zip(differences) {
            assert!(
                (difference - term.coefficient).abs() < 1e-8,
                "node {} direction {}: {difference} by differences, coefficient {}",
                term.node,
                term.dof,
                term.coefficient
            );
        }
    }

    #[test]
    fn a_linked_dist_mpc_stays_linked_below_its_distance_while_its_force_pulls() {
        let deck = cube();
        let (mut mpc, terms) = linked(&deck);
        mpc.keep_force(-4.0, 5.0);

        // (1.8, 0.7, 2.2): 8.57 squared.
        let below = apart_in_z(&deck, 2.2);
        let pulled = linearised(&mut mpc, &deck, &below, &terms, ATTEMPT_START);

        assert_eq!(pulled.terms[LIMIT_TERM].dof, LINKED);
        assert!(
            (pulled.residual + 0.43).abs() < 1e-14,
            "{}",
            pulled.residual
        );
        assert!(!mpc.switched());
    }

    #[test]
    fn a_linked_dist_mpc_whose_force_pushes_is_freed_at_the_start_of_an_attempt_only() {
        let deck = cube();
        let (mut mpc, terms) = linked(&deck);
        // The internal force at the dependent DOF has the sign of its coefficient.
        mpc.keep_force(-4.0, -5.0);
        let at_limit = apart_in_z(&deck, 2.5);

        let in_iteration = linearised(&mut mpc, &deck, &at_limit, &terms, ITERATION);

        assert_eq!(in_iteration.terms[LIMIT_TERM].dof, LINKED);
        assert!(!mpc.switched());

        let at_start = linearised(&mut mpc, &deck, &at_limit, &terms, ATTEMPT_START);

        assert_eq!(at_start.terms[LIMIT_TERM].dof, FREE);
        assert_eq!(at_start.residual, 0.0);
        assert!(mpc.switched());
    }

    #[test]
    fn a_dist_mpc_takes_the_next_direction_its_nodes_are_apart_in_as_the_dependent_one() {
        let deck = cube();
        // The nodes 1 and 5 of the cube are apart in z only.
        let mut mpc = DistMpc::new(5, 1, 11);

        let free = linearised(&mut mpc, &deck, &at_rest(&deck), &[], ATTEMPT_START);

        let dofs: Vec<_> = free.terms.iter().map(|t| (t.node, t.dof)).collect();
        let expected = [(5, 3), (5, 1), (5, 2), (1, 1), (1, 2), (1, 3), (11, FREE)];
        assert_eq!(dofs, expected);
        assert_eq!(free.terms[0].coefficient, 2.0);

        // It keeps the direction when the nodes come apart in the others too.
        let mut displacements = at_rest(&deck);
        displacements[5] = [0.4, 0.3, 0.0];
        let kept = linearised(&mut mpc, &deck, &displacements, &free.terms, ITERATION);
        assert_eq!((kept.terms[0].node, kept.terms[0].dof), (5, 3));
    }

    #[test]
    fn a_dist_mpc_whose_nodes_are_no_more_apart_in_its_dependent_direction_is_an_error() {
        let deck = cube();
        let mut mpc = DistMpc::new(5, 1, 11);
        let free = linearised(&mut mpc, &deck, &at_rest(&deck), &[], ATTEMPT_START).terms;
        let mut displacements = at_rest(&deck);
        displacements[5] = [0.4, 0.0, -1.0];
        let before = Before {
            terms: &free,
            taken: &|node, dof| (node, dof) == (11, LINKED),
            point: ITERATION,
        };

        let error = mpc.linearised(&deck.model, &displacements, before);

        assert_eq!(
            error.unwrap_err(),
            "the nodes 5 and 1 of an *MPC DIST are no more apart in direction 3, the direction \
             of its dependent DOF: a change of the dependent DOF in a step is not supported"
        );
    }

    #[test]
    fn a_dist_mpc_needs_dof_1_of_its_limit_node_fixed_and_dof_2_free_in_the_step() {
        let deck = cube();
        let mut mpc = DistMpc::new(9, 10, 11);
        let free = linearised(&mut mpc, &deck, &at_rest(&deck), &[], ATTEMPT_START).terms;
        let mut error_with = |taken: &dyn Fn(usize, usize) -> bool| {
            let before = Before {
                terms: &free,
                taken,
                point: ATTEMPT_START,
            };
            mpc.linearised(&deck.model, &at_rest(&deck), before)
                .unwrap_err()
        };

        assert_eq!(
            error_with(&|_, _| false),
            "node 11, which holds the distance of an *MPC DIST, has no *BOUNDARY on its DOF 1 \
             in the step: the MPC could not be linked"
        );
        assert_eq!(
            error_with(&|node, _| node == 11),
            "node 11, which holds the distance of an *MPC DIST, has a *BOUNDARY or an MPC on \
             its DOF 2, which a free MPC needs for itself"
        );
    }

    #[test]
    fn a_dist_mpc_whose_nodes_lie_at_one_place_is_an_error() {
        let deck = cube();
        let mut mpc = DistMpc::new(5, 1, 11);
        let mut displacements = at_rest(&deck);
        displacements[5][2] = -1.0;
        let before = Before {
            terms: &[],
            taken: &|_, _| false,
            point: ATTEMPT_START,
        };

        let error = mpc.linearised(&deck.model, &displacements, before);

        assert_eq!(
            error.unwrap_err(),
            "the nodes 5 and 1 of an *MPC DIST lie at one place, where the MPC has no dependent \
             DOF"
        );
    }
}
