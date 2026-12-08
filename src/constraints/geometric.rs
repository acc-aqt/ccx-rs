//! The `*MPC` types BEAM, STRAIGHT and PLANE (ccx beammpc.f, straightmpc.f, planempc.f,
//! nonlinmpc.f): nodes that keep their distance, stay on a straight line or stay in a plane
//! however far they move. ccx gives them no coefficients when it reads the card: they are
//! nonlinear MPCs in every step, which the card makes iterate with NLGEOM.

use super::Equations;
use super::nonlinear::{Before, Linearisation, NonlinearMpc, StepPoint};
use crate::model::{Dof, EquationTerm, Model, NodeId};

/// Where the nodes are in the input.
pub(super) fn coordinates<const N: usize>(model: &Model, nodes: [NodeId; N]) -> [[f64; 3]; N] {
    nodes.map(|node| model.node(node).expect("validated node"))
}

/// Where the nodes are now: their coordinates plus `displacements`.
pub(super) fn positions<const N: usize>(
    model: &Model,
    displacements: &[[f64; 3]],
    nodes: [NodeId; N],
) -> [[f64; 3]; N] {
    let from = coordinates(model, nodes);
    std::array::from_fn(|n| std::array::from_fn(|i| from[n][i] + displacements[nodes[n]][i]))
}

pub(super) fn term(node: NodeId, dof: Dof, coefficient: f64) -> EquationTerm {
    EquationTerm {
        node,
        dof,
        coefficient,
    }
}

/// The direction after `dof`, cyclically.
pub(super) fn next(dof: Dof) -> Dof {
    dof % 3 + 1
}

/// The first direction in which `a` and `b` are farthest apart.
fn farthest_apart(a: [f64; 3], b: [f64; 3]) -> Dof {
    let apart = |dof: Dof| (a[dof - 1] - b[dof - 1]).abs();
    (2..=3).fold(1, |farthest, dof| {
        if apart(dof) > apart(farthest) {
            dof
        } else {
            farthest
        }
    })
}

/// `BEAM, a, b` (ccx beammpc.f): appends the MPC that keeps the two nodes at their distance.
/// The error is the message for the card.
pub(crate) fn keep_distance(
    model: &Model,
    equations: &mut Equations,
    nodes: &[NodeId],
) -> Result<(), String> {
    let &[a, b] = nodes else {
        return Err(format!("*MPC BEAM needs two nodes, got {}", nodes.len()));
    };
    check_each_once(nodes)?;
    let [at_a, at_b] = coordinates(model, [a, b]);
    if at_a == at_b {
        return Err(format!("the nodes {a} and {b} lie at one place"));
    }
    push(
        model,
        equations,
        NonlinearMpc::Beam(BeamMpc::new(model, a, b)),
    )
}

/// `STRAIGHT, a, b, nodes` (ccx straightmpc.f): appends the MPCs that keep every further
/// node on the line through `a` and `b`, two per node: one for each direction but the one
/// `a` and `b` are farthest apart in. The error is the message for the card.
pub(crate) fn keep_on_line(
    model: &Model,
    equations: &mut Equations,
    nodes: &[NodeId],
) -> Result<(), String> {
    let [a, b, others @ ..] = nodes else {
        return Err(straight_needs(nodes.len()));
    };
    if others.is_empty() {
        return Err(straight_needs(nodes.len()));
    }
    check_each_once(nodes)?;
    let [at_a, at_b] = coordinates(model, [*a, *b]);
    if at_a == at_b {
        return Err(format!("the nodes {a} and {b} lie at one place"));
    }
    let along = farthest_apart(at_a, at_b);
    for &node in others {
        for dependent in (1..=3).filter(|&dof| dof != along) {
            let mpc = StraightMpc::new(node, *a, *b, dependent, along);
            push(model, equations, NonlinearMpc::Straight(mpc))?;
        }
    }
    Ok(())
}

fn straight_needs(given: usize) -> String {
    format!("*MPC STRAIGHT needs the two nodes of the line and at least one more node, got {given}")
}

/// `PLANE, a, b, c, nodes` (ccx planempc.f): appends the MPCs that keep every further node
/// in the plane of `a`, `b` and `c`, one per node, in the direction the plane is steepest
/// against. The error is the message for the card.
pub(crate) fn keep_in_plane(
    model: &Model,
    equations: &mut Equations,
    nodes: &[NodeId],
) -> Result<(), String> {
    let [a, b, c, others @ ..] = nodes else {
        return Err(plane_needs(nodes.len()));
    };
    if others.is_empty() {
        return Err(plane_needs(nodes.len()));
    }
    check_each_once(nodes)?;
    let [at_a, at_b, at_c] = coordinates(model, [*a, *b, *c]);
    let from_c = |at: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| at[i] - at_c[i]) };
    let (ac, bc) = (from_c(at_a), from_c(at_b));
    // The components of the normal as ccx takes them; the first of the largest counts.
    let normal = [
        (ac[1] * bc[2] - ac[2] * bc[1]).abs(),
        (ac[0] * bc[2] - ac[2] * bc[0]).abs(),
        (ac[0] * bc[1] - ac[1] * bc[0]).abs(),
    ];
    let steepest = (1..3).fold(0, |steepest, direction| {
        if normal[direction] > normal[steepest] {
            direction
        } else {
            steepest
        }
    });
    if normal[steepest] == 0.0 {
        return Err(format!(
            "the nodes {a}, {b} and {c} lie on one line and give no plane"
        ));
    }
    for &node in others {
        let mpc = PlaneMpc::new(node, [*a, *b, *c], steepest + 1);
        push(model, equations, NonlinearMpc::Plane(mpc))?;
    }
    Ok(())
}

fn plane_needs(given: usize) -> String {
    format!("*MPC PLANE needs the three nodes of the plane and at least one more node, got {given}")
}

fn check_each_once(nodes: &[NodeId]) -> Result<(), String> {
    let twice = |(index, node): (usize, &NodeId)| nodes[..index].contains(node);
    match nodes.iter().enumerate().find(|&at| twice(at)) {
        Some((_, node)) => Err(format!("node {node} is listed twice in the *MPC")),
        None => Ok(()),
    }
}

/// Appends `mpc` with what it is at the input coordinates as its equation. ccx writes no
/// coefficients when it reads the card; the equation gives the MPC its dependent DOF for
/// the cards that follow. ccx leaves out an MPC whose dependent DOF another MPC has, with a
/// warning; here that is an error.
pub(super) fn push(
    model: &Model,
    equations: &mut Equations,
    mut mpc: NonlinearMpc,
) -> Result<(), String> {
    let at_rest = vec![[0.0; 3]; model.nodes.len()];
    let before = Before {
        terms: &[],
        taken: &|_, _| false,
        point: StepPoint::END,
    };
    let linearised = mpc.linearised(model, &at_rest, before)?;
    let equation = linearised.equation(&at_rest);
    let dependent = equation.dependent();
    if equations.is_dependent(dependent.node, dependent.dof) {
        return Err(format!(
            "node {} in direction {} is the dependent DOF of another MPC already",
            dependent.node, dependent.dof
        ));
    }
    equations.push_nonlinear(equation, mpc);
    Ok(())
}

/// `BEAM, a, b`: the nodes `a` and `b` keep their distance, g = |x_a − x_b|² − |X_a − X_b|²
/// with x the positions now and X those of the input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BeamMpc {
    a: NodeId,
    b: NodeId,
    /// The direction the nodes are farthest apart in in the input.
    direction: Dof,
}

impl BeamMpc {
    pub(crate) fn new(model: &Model, a: NodeId, b: NodeId) -> Self {
        let [at_a, at_b] = coordinates(model, [a, b]);
        let direction = farthest_apart(at_a, at_b);
        BeamMpc { a, b, direction }
    }

    /// The dependent DOF is that of `a` in the direction the nodes are farthest apart in,
    /// the terms follow cyclically: the three of `a`, then the three of `b`.
    ///
    /// Nodes that come to be farthest apart in another direction are an error: ccx 2.24
    /// then takes the dependent DOF there without making its equations anew
    /// (nonlinmpc.f sets `kchdep` and not `icascade`), and its iterations do not converge
    /// any more.
    pub(crate) fn linearised(
        &self,
        model: &Model,
        displacements: &[[f64; 3]],
    ) -> Result<Linearisation, String> {
        let BeamMpc { a, b, direction } = *self;
        let [at_a, at_b] = positions(model, displacements, [a, b]);
        let farthest = farthest_apart(at_a, at_b);
        if farthest != direction {
            return Err(format!(
                "the nodes {a} and {b} of an *MPC BEAM, farthest apart in direction {direction} \
                 in the input, have come to be farthest apart in direction {farthest}: ccx 2.24 \
                 does not converge after it has changed the dependent DOF, which is not \
                 supported"
            ));
        }
        let directions = [direction, next(direction), next(next(direction))];
        let twice_apart = |dof: Dof| 2.0 * (at_a[dof - 1] - at_b[dof - 1]);
        let of_a = directions.map(|dof| term(a, dof, twice_apart(dof)));
        let of_b = directions.map(|dof| term(b, dof, -twice_apart(dof)));
        let squared = |a: [f64; 3], b: [f64; 3]| -> f64 {
            let squares = (0..3).map(|i| (a[i] - b[i]).powi(2));
            squares.sum()
        };
        let [from_a, from_b] = coordinates(model, [a, b]);
        Ok(Linearisation {
            terms: of_a.into_iter().chain(of_b).collect(),
            residual: squared(at_a, at_b) - squared(from_a, from_b),
        })
    }
}

/// ccx nonlinmpc.f: a dependent coefficient below this makes the MPC take another dependent
/// direction.
const SMALL_COEFFICIENT: f64 = 1e-5;

/// One of the two MPCs that keep `node` on the straight line through the nodes `a` and `b`
/// (`STRAIGHT, a, b, node, ...`), for the direction `dependent` (j) and the direction
/// `along` (i), which the line is not at right angles to:
/// g = (x_j(p) − x_j(a))·(x_i(a) − x_i(b)) − (x_j(a) − x_j(b))·(x_i(p) − x_i(a)), the line
/// seen along the third direction.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct StraightMpc {
    node: NodeId,
    a: NodeId,
    b: NodeId,
    dependent: Dof,
    along: Dof,
    /// What the MPC was violated by at the start of the step (ccx `xboun` of its extra
    /// node).
    at_step_start: f64,
}

impl StraightMpc {
    pub(crate) fn new(node: NodeId, a: NodeId, b: NodeId, dependent: Dof, along: Dof) -> Self {
        StraightMpc {
            node,
            a,
            b,
            dependent,
            along,
            at_step_start: 0.0,
        }
    }

    /// The terms are the DOFs of the node, of `a` and of `b`, each in the dependent
    /// direction and then in the one along the line. The violation the step starts with is
    /// not taken away at once but in proportion to the step: the residual is what the
    /// increment that ends at `point` has to take away.
    ///
    /// A line that has turned until `a` and `b` are no more apart in the direction `along`
    /// is an error: ccx 2.24 looks for other directions then, and either stops because the
    /// other MPC of the node has the new dependent DOF (changedepterm.f) or writes the
    /// coefficients past the terms of the MPC (nonlinmpc.f).
    pub(crate) fn linearised(
        &mut self,
        model: &Model,
        displacements: &[[f64; 3]],
        point: StepPoint,
    ) -> Result<Linearisation, String> {
        let (node, a, b) = (self.node, self.a, self.b);
        let (dependent, along) = (self.dependent, self.along);
        let [p, at_a, at_b] = positions(model, displacements, [node, a, b]);
        let (i, j) = (along - 1, dependent - 1);
        let c1 = at_a[j] - p[j];
        let c2 = at_a[i] - at_b[i];
        let c3 = at_b[j] - at_a[j];
        let c4 = p[i] - at_a[i];
        let c5 = at_b[i] - p[i];
        let c6 = p[j] - at_b[j];
        if c2.abs() < SMALL_COEFFICIENT {
            return Err(format!(
                "the line through the nodes {a} and {b} of an *MPC STRAIGHT has turned across \
                 direction {along}, in which they were farthest apart in the input: ccx 2.24 \
                 cannot change the dependent DOFs of the MPCs, which is not supported"
            ));
        }
        let violation = -c1 * c2 + c3 * c4;
        if point.new_step {
            self.at_step_start = violation;
        }
        Ok(Linearisation {
            terms: vec![
                term(node, dependent, c2),
                term(node, along, c3),
                term(a, dependent, c5),
                term(a, along, c6),
                term(b, dependent, c4),
                term(b, along, c1),
            ],
            residual: violation - (1.0 - point.fraction) * self.at_step_start,
        })
    }
}

/// The MPC that keeps `node` in the plane of the nodes `a`, `b` and `c`
/// (`PLANE, a, b, c, node, ...`): g = det(x_p − x_c, x_a − x_c, x_b − x_c), six times the
/// volume of the tetrahedron of the four nodes.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PlaneMpc {
    node: NodeId,
    plane: [NodeId; 3],
    /// The directions in the order of the terms of each node, the dependent one first; the
    /// plane turning far enough changes it.
    directions: [Dof; 3],
}

impl PlaneMpc {
    pub(crate) fn new(node: NodeId, plane: [NodeId; 3], dependent: Dof) -> Self {
        PlaneMpc {
            node,
            plane,
            directions: [dependent, next(dependent), next(next(dependent))],
        }
    }

    /// The terms are the three DOFs of the node, of `a`, of `b` and of `c`. A plane that has
    /// turned until it holds the dependent direction makes the MPC take another one (ccx
    /// changedepterm.f).
    pub(crate) fn linearised(
        &mut self,
        model: &Model,
        displacements: &[[f64; 3]],
    ) -> Linearisation {
        let [a, b, c] = self.plane;
        let nodes = [self.node, a, b, c];
        let [at_p, at_a, at_b, at_c] = positions(model, displacements, nodes);
        let directions = self.directions;
        let from_c = |at: [f64; 3]| directions.map(|dof| at[dof - 1] - at_c[dof - 1]);
        let [a1, a2, a3] = [at_p, at_a, at_b].map(from_c);
        // The cofactors of the matrix of the three rows, by row.
        let cofactors = [
            [
                a2[1] * a3[2] - a2[2] * a3[1],
                a3[0] * a2[2] - a2[0] * a3[2],
                a2[0] * a3[1] - a3[0] * a2[1],
            ],
            [
                a3[1] * a1[2] - a1[1] * a3[2],
                a1[0] * a3[2] - a3[0] * a1[2],
                a3[0] * a1[1] - a1[0] * a3[1],
            ],
            [
                a1[1] * a2[2] - a2[1] * a1[2],
                a2[0] * a1[2] - a1[0] * a2[2],
                a1[0] * a2[1] - a1[1] * a2[0],
            ],
        ];
        let of_c: [f64; 3] =
            std::array::from_fn(|k| -(0..3).map(|row| cofactors[row][k]).sum::<f64>());
        let rows = [cofactors[0], cofactors[1], cofactors[2], of_c];
        // The order the directions are written in: as they are, or with the first swapped
        // with the second or the third, whichever has the larger coefficient.
        let mut order = [0, 1, 2];
        if cofactors[0][0].abs() < SMALL_COEFFICIENT {
            let swapped = if cofactors[0][1].abs() > cofactors[0][2].abs() {
                1
            } else {
                2
            };
            order.swap(0, swapped);
            self.directions = order.map(|k| directions[k]);
        }
        let terms = nodes
            .iter()
            .zip(rows)
            .flat_map(|(&node, row)| order.map(|k| term(node, directions[k], row[k])));
        Linearisation {
            terms: terms.collect(),
            residual: (0..3).map(|k| a1[k] * cofactors[0][k]).sum(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{BeamMpc, PlaneMpc, StraightMpc};
    use crate::constraints::nonlinear::{Linearisation, StepPoint};
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::NodeId;

    /// A unit cube of one C3D8 element and the nodes 9 at (0.2, 0.3, 3) and 10 at (2, 1, 5).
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

    /// Displacements of the cube's nodes that have nothing to do with each other.
    fn scattered(deck: &Deck) -> Vec<[f64; 3]> {
        let nodes = 0..deck.model.nodes.len();
        nodes
            .map(|node| {
                let at = node as f64;
                [
                    0.31 * (1.3 * at).sin(),
                    0.27 * (0.7 * at + 1.0).cos(),
                    0.23 * (2.1 * at).sin(),
                ]
            })
            .collect()
    }

    /// Asserts that every coefficient of `linearised` at `displacements` is the derivative
    /// of its residual by the DOF of the term, taken by central differences.
    fn assert_coefficients_are_derivatives(
        displacements: &[[f64; 3]],
        linearised: impl Fn(&[[f64; 3]]) -> Linearisation,
    ) {
        let step = 1e-6;
        let residual_at = |node: NodeId, dof: usize, shift: f64| {
            let mut moved = displacements.to_vec();
            moved[node][dof - 1] += shift;
            linearised(&moved).residual
        };
        for term in linearised(displacements).terms {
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

    fn dofs(linearisation: &Linearisation) -> Vec<(NodeId, usize)> {
        let terms = linearisation.terms.iter();
        terms.map(|term| (term.node, term.dof)).collect()
    }

    #[test]
    fn the_coefficients_of_a_beam_mpc_are_the_derivatives_of_its_residual() {
        let deck = cube();
        let mpc = BeamMpc::new(&deck.model, 1, 10);

        assert_coefficients_are_derivatives(&scattered(&deck), |displacements| {
            mpc.linearised(&deck.model, displacements).unwrap()
        });
    }

    #[test]
    fn the_residual_of_a_beam_mpc_is_the_change_of_the_squared_distance() {
        let deck = cube();
        let mpc = BeamMpc::new(&deck.model, 9, 10);
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        let residual = |displacements: &[[f64; 3]]| {
            let linearised = mpc.linearised(&deck.model, displacements);
            linearised.unwrap().residual
        };

        // Node 10 lies at (1.8, 0.7, 2) from node 9: 7.73 squared.
        assert_eq!(residual(&displacements), 0.0);
        // Both moved alike, then node 10 turned about node 9 into (−0.7, 1.8, 2).
        displacements[9] = [0.4, -0.3, 0.2];
        displacements[10] = [0.4 - 2.5, -0.3 + 1.1, 0.2];
        let turned = residual(&displacements);
        assert!(turned.abs() < 1e-14, "{turned}");
        // Pulled apart along z to (−0.7, 1.8, 3): 9 − 4 more.
        displacements[10][2] += 1.0;
        let pulled = residual(&displacements);
        assert!((pulled - 5.0).abs() < 1e-14, "{pulled}");
    }

    #[test]
    fn a_beam_mpc_depends_on_its_first_node_in_the_direction_the_nodes_are_farthest_apart() {
        let deck = cube();
        let mpc = BeamMpc::new(&deck.model, 9, 10);
        let at_rest = vec![[0.0; 3]; deck.model.nodes.len()];

        let at_rest = mpc.linearised(&deck.model, &at_rest).unwrap();

        let expected = [(9, 3), (9, 1), (9, 2), (10, 3), (10, 1), (10, 2)];
        assert_eq!(dofs(&at_rest), expected);
        let coefficients: Vec<f64> = at_rest.terms.iter().map(|t| t.coefficient).collect();
        let expected = [-4.0, -3.6, -1.4, 4.0, 3.6, 1.4];
        for (coefficient, expected) in coefficients.iter().zip(expected) {
            assert!((coefficient - expected).abs() < 1e-14, "{coefficients:?}");
        }
    }

    #[test]
    fn a_beam_mpc_whose_nodes_come_to_be_farthest_apart_in_another_direction_is_an_error() {
        let deck = cube();
        let mpc = BeamMpc::new(&deck.model, 9, 10);
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        // Turned so that they are farthest apart along y.
        displacements[10] = [0.0, 3.0, -1.5];

        let error = mpc.linearised(&deck.model, &displacements).unwrap_err();

        let expected = "the nodes 9 and 10 of an *MPC BEAM, farthest apart in direction 3 in the \
                        input, have come to be farthest apart in direction 2";
        assert!(error.contains(expected), "{error}");
    }

    /// At the end of an increment that ends the step, after its first linearisation.
    const AT_END: StepPoint = StepPoint::END;

    /// The node 7 on the line through the nodes 9 and 10, in the direction `dependent`,
    /// with the line taken along z.
    fn node_7_on_the_line(dependent: usize) -> StraightMpc {
        StraightMpc::new(7, 9, 10, dependent, 3)
    }

    #[test]
    fn the_coefficients_of_a_straight_mpc_are_the_derivatives_of_its_residual() {
        let deck = cube();

        for dependent in [1, 2] {
            assert_coefficients_are_derivatives(&scattered(&deck), |displacements| {
                let mut mpc = node_7_on_the_line(dependent);
                mpc.linearised(&deck.model, displacements, AT_END).unwrap()
            });
        }
    }

    #[test]
    fn the_residual_of_a_straight_mpc_vanishes_for_a_node_on_the_line_wherever_it_lies() {
        let deck = cube();
        let mut displacements = scattered(&deck);
        // Node 7 at (1, 1, 1) is put where the line through the moved nodes 9 and 10 is
        // three quarters of the way from 9 to 10.
        let moved = |node: usize, coordinates: [f64; 3]| -> [f64; 3] {
            std::array::from_fn(|i| coordinates[i] + displacements[node][i])
        };
        let (from, to) = (moved(9, [0.2, 0.3, 3.0]), moved(10, [2.0, 1.0, 5.0]));
        displacements[7] = std::array::from_fn(|i| from[i] + 0.75 * (to[i] - from[i]) - 1.0);

        for dependent in [1, 2] {
            let mut mpc = node_7_on_the_line(dependent);
            let on_the_line = mpc.linearised(&deck.model, &displacements, AT_END);
            let on_the_line = on_the_line.unwrap();
            assert!(on_the_line.residual.abs() < 1e-14, "{on_the_line:?}");
            assert_eq!(dofs(&on_the_line)[0], (7, dependent));
        }
        // Off the line by 0.5 in x: the MPC of x is violated by that times how far the
        // nodes of the line are apart along z, the MPC of y is not.
        displacements[7][0] += 0.5;
        let along = to[2] - from[2];
        let off = [1, 2].map(|dependent| {
            let mut mpc = node_7_on_the_line(dependent);
            let linearised = mpc.linearised(&deck.model, &displacements, AT_END);
            linearised.unwrap().residual
        });
        assert!((off[0] + 0.5 * along).abs() < 1e-14, "{off:?} {along}");
        assert!(off[1].abs() < 1e-14, "{off:?}");
    }

    #[test]
    fn a_straight_mpc_takes_its_terms_in_the_order_of_ccx() {
        let deck = cube();
        let at_rest = vec![[0.0; 3]; deck.model.nodes.len()];

        let linearised = node_7_on_the_line(1).linearised(&deck.model, &at_rest, AT_END);
        let linearised = linearised.unwrap();

        let expected = [(7, 1), (7, 3), (9, 1), (9, 3), (10, 1), (10, 3)];
        assert_eq!(dofs(&linearised), expected);
        // The dependent coefficient is how far the nodes of the line are apart along z.
        assert_eq!(linearised.terms[0].coefficient, -2.0);
    }

    #[test]
    fn a_straight_mpc_ramps_what_it_is_violated_by_at_the_start_of_a_step_over_the_step() {
        let deck = cube();
        let at_rest = vec![[0.0; 3]; deck.model.nodes.len()];
        let mut mpc = node_7_on_the_line(1);
        let at = |fraction: f64, new_step: bool| StepPoint {
            fraction,
            new_step,
            attempt_start: new_step,
        };

        let mut residual = |displacements: &[[f64; 3]], point: StepPoint| {
            let linearised = mpc.linearised(&deck.model, displacements, point);
            linearised.unwrap().residual
        };

        // Node 7 is not on the line in the input.
        let whole = residual(&at_rest, AT_END);
        assert!(whole.abs() > 1.0, "{whole}");
        // The first increment of a step is to take a quarter of the violation away, ...
        let first = residual(&at_rest, at(0.25, true));
        assert!((first - 0.25 * whole).abs() < 1e-14, "{first}");
        // ... its iterations, and a second attempt with a tenth, too, ...
        let again = residual(&at_rest, at(0.1, false));
        assert!((again - 0.1 * whole).abs() < 1e-14, "{again}");
        // ... and the next step starts from what is left then.
        let mut on_the_way = at_rest.clone();
        on_the_way[7][0] = 0.3;
        let left = residual(&on_the_way, AT_END);
        let next = residual(&on_the_way, at(0.5, true));
        assert!((next - 0.5 * left).abs() < 1e-14, "{next} {left}");
    }

    #[test]
    fn a_straight_mpc_whose_line_has_turned_across_its_direction_is_an_error() {
        let deck = cube();
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        // The nodes 9 and 10 at the same height: the line has no slope against z left.
        displacements[10][2] = -2.0;
        let mut mpc = node_7_on_the_line(1);

        let error = mpc.linearised(&deck.model, &displacements, AT_END);

        let expected = "the line through the nodes 9 and 10 of an *MPC STRAIGHT has turned \
                        across direction 3";
        assert!(error.clone().unwrap_err().contains(expected), "{error:?}");
    }

    /// The node 7 in the plane of the nodes 9, 10 and 3, depending on it in z.
    fn node_7_in_the_plane() -> PlaneMpc {
        PlaneMpc::new(7, [9, 10, 3], 3)
    }

    #[test]
    fn the_coefficients_of_a_plane_mpc_are_the_derivatives_of_its_residual() {
        let deck = cube();

        assert_coefficients_are_derivatives(&scattered(&deck), |displacements| {
            node_7_in_the_plane().linearised(&deck.model, displacements)
        });
    }

    #[test]
    fn a_plane_mpc_takes_its_terms_in_the_order_of_ccx() {
        let deck = cube();

        let linearised = node_7_in_the_plane().linearised(&deck.model, &scattered(&deck));

        let nodes = [7, 9, 10, 3];
        let expected = nodes.map(|node| [(node, 3), (node, 1), (node, 2)]);
        assert_eq!(dofs(&linearised), expected.concat());
    }

    #[test]
    fn the_residual_of_a_plane_mpc_vanishes_for_a_node_in_the_plane_wherever_it_lies() {
        let deck = cube();
        let mut displacements = scattered(&deck);
        let moved = |node: usize, coordinates: [f64; 3]| -> [f64; 3] {
            std::array::from_fn(|i| coordinates[i] + displacements[node][i])
        };
        let a = moved(9, [0.2, 0.3, 3.0]);
        let b = moved(10, [2.0, 1.0, 5.0]);
        let c = moved(3, [1.0, 1.0, 0.0]);
        // Node 7 at (1, 1, 1) is put at c + 0.4·(a − c) − 1.3·(b − c).
        let in_plane: [f64; 3] =
            std::array::from_fn(|i| c[i] + 0.4 * (a[i] - c[i]) - 1.3 * (b[i] - c[i]));
        displacements[7] = std::array::from_fn(|i| in_plane[i] - 1.0);

        let residual = node_7_in_the_plane()
            .linearised(&deck.model, &displacements)
            .residual;

        assert!(residual.abs() < 1e-13, "{residual}");
    }

    #[test]
    fn a_plane_mpc_whose_plane_has_turned_takes_the_direction_it_is_steepest_in() {
        let deck = cube();
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        // The nodes 9, 10 and 3 put at (0, 0, 0), (0, 0, 1) and (2, 1, 0): their plane holds
        // the z axis, so that no z displacement of node 7 brings it into the plane, and its
        // normal is (1, −2, 0) long.
        displacements[9] = [-0.2, -0.3, -3.0];
        displacements[10] = [-2.0, -1.0, -4.0];
        displacements[3] = [1.0, 0.0, 0.0];
        let mut mpc = node_7_in_the_plane();

        let turned = mpc.linearised(&deck.model, &displacements);

        // The directions were z, x, y: ccx swaps the first with the larger of the others.
        let nodes = [7, 9, 10, 3];
        let expected = nodes.map(|node| [(node, 2), (node, 1), (node, 3)]).concat();
        assert_eq!(dofs(&turned), expected);
        assert!(turned.terms[0].coefficient.abs() > 1.0, "{turned:?}");
        // It keeps them, and its coefficients are the derivatives of its residual there.
        displacements[10][0] += 0.3;
        let kept = mpc.linearised(&deck.model, &displacements);
        assert_eq!(dofs(&kept), expected);
        assert_coefficients_are_derivatives(&displacements, |displacements| {
            mpc.clone().linearised(&deck.model, displacements)
        });
    }
}
