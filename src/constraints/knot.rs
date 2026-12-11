//! Knots (ccx gen3dnor.f, knotmpc.f): the expanded nodes at an original node move as one, by
//! a translation, a rotation and a stretch.

use super::nonlinear::{Linearisation, NonlinearMpc};
use super::rigid::Rotation;
use super::{Equations, coordinates, term};
use crate::model::{Dof, Model, NodeId};

/// Ties the expanded node `node` to the knot of the original node `original`, in the
/// directions in which it is not the dependent node of an MPC yet. The error is a message.
pub(crate) fn tie_to_knot(
    model: &Model,
    equations: &mut Equations,
    nodes: KnotNodes,
    node: NodeId,
) -> Result<(), String> {
    for dof in 1..=3 {
        if !equations.is_dependent(node, dof) {
            let mpc = KnotMpc { nodes, node, dof };
            equations.push_at_input(model, NonlinearMpc::Knot(mpc))?;
        }
    }
    Ok(())
}

/// The nodes that hold the motion of a knot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct KnotNodes {
    /// The original node, whose displacement is the translation.
    pub original: NodeId,
    /// Its DOFs 1 to 3 are the rotation vector.
    pub rotation: NodeId,
    /// Its DOF 1 is the stretch, in all directions alike (ccx KNOT1).
    pub expansion: NodeId,
}

/// The MPC that makes `dof` of `node`, as the dependent DOF, follow a knot: the displacement
/// u₀ of the original node, the rotation R by the rotation vector and the stretch e (ccx
/// nonlinmpc.f, KNOT1): g = u − u₀ − ((1 + e)·R − 1)·(x − x₀) in the direction `dof`, with x,
/// x₀ the initial positions of the node and the original node.
#[derive(Debug, Clone, Copy)]
pub(crate) struct KnotMpc {
    nodes: KnotNodes,
    node: NodeId,
    dof: Dof,
}

impl KnotMpc {
    /// The terms are those of ccx, in its order: the dependent DOF, `dof` of the original
    /// node, the stretch, then the DOFs 1 to 3 of the rotation node.
    pub(super) fn linearised(&self, model: &Model, displacements: &[[f64; 3]]) -> Linearisation {
        let KnotNodes {
            original,
            rotation,
            expansion,
        } = self.nodes;
        let (node, dof) = (self.node, self.dof);
        let row = dof - 1;
        let [at, origin] = coordinates(model, [node, original]);
        // ccx has the arm from the node to the original node.
        let arm: [f64; 3] = std::array::from_fn(|m| origin[m] - at[m]);
        let turn = Rotation::new(displacements[rotation]);
        let stretch = 1.0 + displacements[expansion][0];
        let turned: f64 = (0..3).map(|m| turn.change[row][m] * arm[m]).sum::<f64>() + arm[row];
        let about: [f64; 3] = std::array::from_fn(|axis| {
            let parts = (0..3).map(|m| turn.derivative[row][m][axis] * arm[m]);
            stretch * parts.sum::<f64>()
        });
        let mut terms = vec![
            term(node, dof, 1.0),
            term(original, dof, -1.0),
            term(expansion, 1, turned),
        ];
        terms.extend((1..=3).map(|axis| term(rotation, axis, about[axis - 1])));
        Linearisation {
            terms,
            residual: stretch * turned - arm[row] - displacements[original][row]
                + displacements[node][row],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constraints::cascade;

    const NODES: KnotNodes = KnotNodes {
        original: 1,
        rotation: 2,
        expansion: 3,
    };

    /// The original node 1, the nodes 2 and 3 of its knot, and four nodes about it.
    fn model() -> Model {
        let at = [
            [1.0, 2.0, 3.0],
            [0.0; 3],
            [0.0; 3],
            [1.0, 2.0, 3.5],
            [1.0, 2.0, 2.5],
            [1.25, 2.0, 3.0],
            [0.6, 2.3, 3.1],
        ];
        Model {
            nodes: std::iter::once(None).chain(at.map(Some)).collect(),
            ..Model::default()
        }
    }

    fn mpc(node: NodeId, dof: Dof) -> KnotMpc {
        KnotMpc {
            nodes: NODES,
            node,
            dof,
        }
    }

    /// The knot turned by 120 degrees about (1, 1, 1), which takes x to y to z to x, moved and
    /// stretched by a tenth.
    fn turned(model: &Model) -> Vec<[f64; 3]> {
        let mut displacements = vec![[0.0; 3]; model.nodes.len()];
        displacements[1] = [0.1, -0.2, 0.4];
        displacements[2] = [2.0 * std::f64::consts::PI / 3.0 / 3.0_f64.sqrt(); 3];
        displacements[3] = [0.1, 0.0, 0.0];
        let origin = model.node(1).unwrap();
        for node in 4..=7 {
            let at = model.node(node).unwrap();
            let arm: [f64; 3] = std::array::from_fn(|i| at[i] - origin[i]);
            let arm_now = [arm[2], arm[0], arm[1]].map(|x| 1.1 * x);
            displacements[node] =
                std::array::from_fn(|i| displacements[1][i] + arm_now[i] - arm[i]);
        }
        displacements
    }

    #[test]
    fn a_knot_turned_by_a_large_rotation_keeps_its_shape() {
        let model = model();
        let mut equations = Equations::default();
        for node in 4..=7 {
            tie_to_knot(&model, &mut equations, NODES, node).unwrap();
        }
        // Newton on the MPCs alone, with the translation, rotation and stretch held.
        let held = turned(&model);
        let mut displacements = held.clone();
        displacements[4..=7].fill([0.0; 3]);
        let step = crate::model::Step::default();
        let at = super::super::StepPoint::END;
        let equations = equations.linearised_at(&model, &displacements, &step, at);
        for equation in cascade(equations.unwrap().equations.as_slice()).unwrap() {
            let others = equation.independents().iter();
            let others = others.map(|t| t.coefficient * displacements[t.node][t.dof - 1]);
            let value = -(others.sum::<f64>() + equation.constant);
            let dependent = equation.dependent();
            displacements[dependent.node][dependent.dof - 1] = value;
        }
        let distance = |a: NodeId, b: NodeId, at: &[[f64; 3]]| -> f64 {
            let [x, y] = coordinates(&model, [a, b]);
            let parts = (0..3).map(|i| (x[i] + at[a][i] - y[i] - at[b][i]).powi(2));
            parts.sum::<f64>().sqrt()
        };
        let before = vec![[0.0; 3]; model.nodes.len()];
        for a in [1, 4, 5, 6, 7] {
            for b in [4, 5, 6, 7] {
                let (was, is) = (distance(a, b, &before), distance(a, b, &displacements));
                assert!((is - 1.1 * was).abs() < 1e-14, "{a} to {b}: {was}, {is}");
            }
            for (actual, expected) in displacements[a].iter().zip(held[a]) {
                assert!((actual - expected).abs() < 1e-14, "node {a}");
            }
        }
    }

    #[test]
    fn the_coefficients_of_a_knot_are_the_derivatives_of_its_residual() {
        let model = model();
        let mut displacements = turned(&model);
        displacements[2] = [0.7, -0.4, 1.1];
        let step = 1e-6;
        for dof in 1..=3 {
            let mpc = mpc(7, dof);
            let residual_at = |node: NodeId, direction: usize, shift: f64| {
                let mut moved = displacements.clone();
                moved[node][direction - 1] += shift;
                mpc.linearised(&model, &moved).residual
            };
            for term in mpc.linearised(&model, &displacements).terms {
                let ahead = residual_at(term.node, term.dof, step);
                let behind = residual_at(term.node, term.dof, -step);
                let difference = (ahead - behind) / (2.0 * step);
                assert!((difference - term.coefficient).abs() < 1e-8, "{term:?}");
            }
        }
    }
}
