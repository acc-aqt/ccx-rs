//! Knots (ccx gen3dnor.f, knotmpc.f, fillknotmpc.f): the expanded nodes at an original node
//! move as one, by a translation, a rotation and a stretch.

use super::nonlinear::{Linearisation, NonlinearMpc};
use super::rigid::Rotation;
use super::{Equations, coordinates, term};
use crate::material::{cross, symmetric_eigen};
use crate::model::{Dof, Model, NodeId};

/// An eigenvalue of the scatter of the nodes of a knot that is smaller is none: the nodes do
/// not spread in its direction (fillknotmpc.f).
const NO_SCATTER: f64 = 1e-10;

/// Two stretches of a knot in a plane that differ by less are the same: the angle of their
/// directions is no unknown then (nonlinmpc.f).
const SAME_STRETCH: f64 = 1e-10;

/// Ties the expanded node `node` to the knot of the original node `original`, in the
/// directions in which it is not the dependent node of an MPC yet. The error is a message.
pub(crate) fn tie_to_knot(
    model: &Model,
    equations: &mut Equations,
    nodes: KnotNodes,
    stretch: Stretch,
    node: NodeId,
) -> Result<(), String> {
    for dof in 1..=3 {
        if !equations.is_dependent(node, dof) {
            let mpc = KnotMpc {
                nodes,
                stretch,
                node,
                dof,
            };
            equations.push_at_input(model, NonlinearMpc::Knot(mpc))?;
        }
    }
    Ok(())
}

/// How a knot stretches (ccx fillknotmpc.f).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Stretch {
    /// Alike in all directions: DOF 1 of the expansion node is the stretch (ccx KNOT1).
    Uniform,
    /// Within the plane that all its nodes lie in, by a stretch along each of two directions
    /// of it, which turn by an angle (ccx KNOT2): DOF 1 of the expansion node is the angle,
    /// DOFs 2 and 3 are the stretches.
    InPlane {
        /// The normal of the plane (ccx t1).
        normal: [f64; 3],
        /// The direction in the plane in which the nodes spread most (ccx e1).
        first: [f64; 3],
    },
}

impl Stretch {
    /// How the knot whose expanded nodes lie at `points` stretches. A knot of shells alone
    /// stretches uniformly; one with a beam in a plane if its nodes lie in one plane but not
    /// on one line. ccx counts the expanded nodes that no solid has, which lie at the origin.
    pub(crate) fn of(points: &[[f64; 3]], with_beams: bool) -> Self {
        let count = points.len() as f64;
        let mean: [f64; 3] =
            std::array::from_fn(|i| points.iter().map(|x| x[i]).sum::<f64>() / count);
        let scatter = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let products = points.iter().map(|x| (x[i] - mean[i]) * (x[j] - mean[j]));
                products.sum::<f64>()
            })
        });
        let (values, vectors) = symmetric_eigen(scatter);
        let in_plane = values[0] < NO_SCATTER && values[1] >= NO_SCATTER;
        if !(with_beams && in_plane) {
            return Stretch::Uniform;
        }
        let column = |k: usize| -> [f64; 3] { std::array::from_fn(|i| vectors[i][k]) };
        let [normal, second, first] = [0, 1, 2].map(column);
        let turn = cross(first, second);
        let right_handed = (0..3).map(|i| normal[i] * turn[i]).sum::<f64>() >= 0.0;
        let sign = if right_handed { 1.0 } else { -1.0 };
        Stretch::InPlane {
            normal: normal.map(|x| sign * x),
            first,
        }
    }
}

/// The nodes that hold the motion of a knot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct KnotNodes {
    /// The original node, whose displacement is the translation.
    pub original: NodeId,
    /// Its DOFs 1 to 3 are the rotation vector.
    pub rotation: NodeId,
    /// Its DOFs are the stretch, as [`Stretch`] says.
    pub expansion: NodeId,
}

/// The MPC that makes `dof` of `node`, as the dependent DOF, follow a knot: the displacement
/// u₀ of the original node, the rotation R by the rotation vector and the stretch U (ccx
/// nonlinmpc.f): g = u − u₀ − (R·U − 1)·(x − x₀) in the direction `dof`, with x, x₀ the
/// initial positions of the node and the original node. Uniformly U = 1 + e (KNOT1).
#[derive(Debug, Clone, Copy)]
pub(crate) struct KnotMpc {
    nodes: KnotNodes,
    stretch: Stretch,
    node: NodeId,
    dof: Dof,
}

impl KnotMpc {
    /// Whether the knot stretches in a plane (ccx KNOT2).
    pub(super) fn stretches_in_plane(&self) -> bool {
        matches!(self.stretch, Stretch::InPlane { .. })
    }

    /// The terms are those of ccx, in its order: the dependent DOF, `dof` of the original
    /// node, the stretch, then the DOFs 1 to 3 of the rotation node.
    pub(super) fn linearised(&self, model: &Model, displacements: &[[f64; 3]]) -> Linearisation {
        match self.stretch {
            Stretch::Uniform => self.uniform(model, displacements),
            Stretch::InPlane { normal, first } => {
                self.in_plane(model, displacements, normal, first)
            }
        }
    }

    fn uniform(&self, model: &Model, displacements: &[[f64; 3]]) -> Linearisation {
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

    /// U = t·t + U₁₁·e₁e₁ + U₂₂·e₂e₂ + U₁₂·(e₁e₂ + e₂e₁) with the stretches x₂, x₃ along
    /// directions turned by the angle x₁ from e₁ and e₂, squared as in ccx (KNOT2). The terms of the angle and
    /// the stretches come after `dof` of the original node; while the stretches are the same,
    /// the angle has none, as in ccx, which has a zero coefficient there.
    fn in_plane(
        &self,
        model: &Model,
        displacements: &[[f64; 3]],
        normal: [f64; 3],
        first: [f64; 3],
    ) -> Linearisation {
        let KnotNodes {
            original,
            rotation,
            expansion,
        } = self.nodes;
        let (node, dof) = (self.node, self.dof);
        let row = dof - 1;
        let [at, origin] = coordinates(model, [node, original]);
        let arm: [f64; 3] = std::array::from_fn(|m| origin[m] - at[m]);
        let second = cross(normal, first);
        let [angle, along_first, along_second] = displacements[expansion];
        let (x2, x3) = (1.0 + along_first, 1.0 + along_second);
        let (sin, cos) = angle.sin_cos();
        let (sin2, cos2) = (2.0 * angle).sin_cos();
        let difference = x2 * x2 - x3 * x3;
        let dyad = |a: [f64; 3], b: [f64; 3]| -> [[f64; 3]; 3] {
            std::array::from_fn(|i| std::array::from_fn(|j| a[i] * b[j]))
        };
        let [e11, e22, e12] = [
            dyad(first, first),
            dyad(second, second),
            std::array::from_fn(|i| {
                std::array::from_fn(|j| first[i] * second[j] + second[i] * first[j])
            }),
        ];
        let tt = dyad(normal, normal);
        let combine = |parts: [f64; 4]| -> [[f64; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    parts[0] * tt[i][j]
                        + parts[1] * e11[i][j]
                        + parts[2] * e22[i][j]
                        + parts[3] * e12[i][j]
                })
            })
        };
        let stretch = combine([
            1.0,
            (x2 * cos).powi(2) + (x3 * sin).powi(2),
            (x2 * sin).powi(2) + (x3 * cos).powi(2),
            difference * cos * sin,
        ]);
        let by_angle = combine([
            0.0,
            -difference * sin2,
            difference * sin2,
            difference * cos2,
        ]);
        let by_first = combine([0.0, 2.0 * x2 * cos * cos, 2.0 * x2 * sin * sin, x2 * sin2]);
        let by_second = combine([0.0, 2.0 * x3 * sin * sin, 2.0 * x3 * cos * cos, -x3 * sin2]);
        let turn = Rotation::new(displacements[rotation]);
        let turned_row = |m: usize| -> f64 {
            let identity = if m == row { 1.0 } else { 0.0 };
            turn.change[row][m] + identity
        };
        // Row `row` of R·A times the arm.
        let turned = |a: &[[f64; 3]; 3]| -> f64 {
            let applied: [f64; 3] = std::array::from_fn(|l| (0..3).map(|m| a[l][m] * arm[m]).sum());
            (0..3).map(|l| turned_row(l) * applied[l]).sum()
        };
        let stretched: [f64; 3] =
            std::array::from_fn(|l| (0..3).map(|m| stretch[l][m] * arm[m]).sum());
        let about: [f64; 3] = std::array::from_fn(|axis| {
            (0..3)
                .map(|l| turn.derivative[row][l][axis] * stretched[l])
                .sum()
        });
        let mut terms = vec![term(node, dof, 1.0), term(original, dof, -1.0)];
        if (x2 - x3).abs() >= SAME_STRETCH {
            terms.push(term(expansion, 1, turned(&by_angle)));
        }
        terms.push(term(expansion, 2, turned(&by_first)));
        terms.push(term(expansion, 3, turned(&by_second)));
        terms.extend((1..=3).map(|axis| term(rotation, axis, about[axis - 1])));
        Linearisation {
            terms,
            residual: turned(&stretch) - arm[row] - displacements[original][row]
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

    /// In the plane z = 3 through node 1.
    const IN_PLANE: Stretch = Stretch::InPlane {
        normal: [0.0, 0.0, 1.0],
        first: [1.0, 0.0, 0.0],
    };

    fn mpc(node: NodeId, dof: Dof, stretch: Stretch) -> KnotMpc {
        KnotMpc {
            nodes: NODES,
            stretch,
            node,
            dof,
        }
    }

    /// The displacements of the nodes 4 to 7 that the MPCs of the knot give them, with the
    /// translation, rotation and stretch of `held`.
    fn solve(model: &Model, stretch: Stretch, held: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mut equations = Equations::default();
        for node in 4..=7 {
            tie_to_knot(model, &mut equations, NODES, stretch, node).unwrap();
        }
        // Newton on the MPCs alone, with the translation, rotation and stretch held.
        let mut displacements = held.to_vec();
        displacements[4..=7].fill([0.0; 3]);
        let step = crate::model::Step::default();
        let at = super::super::StepPoint::END;
        let equations = equations.linearised_at(model, &displacements, &step, at);
        for equation in cascade(equations.unwrap().equations.as_slice()).unwrap() {
            let others = equation.independents().iter();
            let others = others.map(|t| t.coefficient * displacements[t.node][t.dof - 1]);
            let value = -(others.sum::<f64>() + equation.constant);
            let dependent = equation.dependent();
            displacements[dependent.node][dependent.dof - 1] = value;
        }
        displacements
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
        let held = turned(&model);
        let displacements = solve(&model, Stretch::Uniform, &held);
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
    fn a_knot_in_a_plane_stretches_along_two_turned_directions() {
        // Node 6 lies along x from node 1, node 7 off the plane.
        let model = model();
        let mut held = vec![[0.0; 3]; model.nodes.len()];
        // Stretched by 1.2 and 0.9 along x and y turned by 90 degrees: along x by 0.9, which
        // ccx squares.
        held[3] = [std::f64::consts::FRAC_PI_2, 0.2, -0.1];
        let displacements = solve(&model, IN_PLANE, &held);
        let expected = [0.25 * (0.81 - 1.0), 0.0, 0.0];
        for (actual, expected) in displacements[6].iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-14, "{:?}", displacements[6]);
        }
        // (-0.4, 0.3, 0.1) from node 1: along y by 1.2, not across the plane.
        let expected = [-0.4 * (0.81 - 1.0), 0.3 * (1.44 - 1.0), 0.0];
        for (actual, expected) in displacements[7].iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-14, "{:?}", displacements[7]);
        }
    }

    #[test]
    fn the_angle_of_a_knot_in_a_plane_is_no_unknown_while_its_stretches_are_the_same() {
        let model = model();
        let mut displacements = vec![[0.0; 3]; model.nodes.len()];
        let has_angle = |displacements: &[[f64; 3]]| {
            let terms = mpc(7, 1, IN_PLANE).linearised(&model, displacements).terms;
            terms.iter().any(|t| (t.node, t.dof) == (3, 1))
        };
        assert!(!has_angle(&displacements));
        displacements[3] = [0.0, 0.1, 0.0];
        assert!(has_angle(&displacements));
    }

    #[test]
    fn the_nodes_of_a_knot_with_a_beam_in_one_plane_stretch_in_it() {
        let plane = [
            [0.0, 1.0, 1.0],
            [0.0, -1.0, 1.0],
            [0.0, 3.0, -1.0],
            [0.0, 0.0, 0.0],
        ];
        let Stretch::InPlane { normal, first } = Stretch::of(&plane, true) else {
            panic!("in a plane")
        };
        assert!((normal[0].abs() - 1.0).abs() < 1e-14, "{normal:?}");
        let second = cross(normal, first);
        let turn = cross(first, second);
        assert!((turn[0] * normal[0] - 1.0).abs() < 1e-14, "right-handed");
        assert_eq!(Stretch::of(&plane, false), Stretch::Uniform, "shells alone");
        let line = [[0.0, 0.0, 1.0], [0.0, 0.0, 2.0], [0.0, 0.0, -1.0]];
        assert_eq!(Stretch::of(&line, true), Stretch::Uniform);
        let space = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]];
        assert_eq!(Stretch::of(&space, true), Stretch::Uniform);
    }

    #[test]
    fn the_coefficients_of_a_knot_are_the_derivatives_of_its_residual() {
        let model = model();
        let mut displacements = turned(&model);
        displacements[2] = [0.7, -0.4, 1.1];
        let step = 1e-6;
        let in_plane = (1..=3).map(|dof| (dof, IN_PLANE, [0.3, 0.2, -0.1]));
        let uniform = (1..=3).map(|dof| (dof, Stretch::Uniform, [0.1, 0.0, 0.0]));
        for (dof, stretch, expansion) in uniform.chain(in_plane) {
            displacements[3] = expansion;
            let mpc = mpc(7, dof, stretch);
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
