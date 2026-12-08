//! `*TIE` (ccx tiedcontact.c, gentiedmpc.f): every node of the slave surface is projected onto
//! a face of the master surface and fixed to it by one MPC per direction.

use std::collections::HashSet;

use super::Equations;
use crate::contact::{Master, project, surface_faces};
use crate::error::{Error, Result};
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId, Tie};

/// The in-face tolerance is this fraction of the mean distance from the centre of a master
/// triangle to its first edge.
const IN_FACE_FRACTION: f64 = 0.025;

/// A `POSITION TOLERANCE=` below this stands for the default.
const NO_POSITION_TOLERANCE: f64 = 1e-10;

/// Makes the MPCs of the ties of `model` and appends them to `equations`: per slave node and
/// direction one MPC with that DOF of the slave node as dependent DOF and the nodes of the
/// master face the node is projected onto as the other terms, weighted by the shape functions
/// of the face. Unless the tie says `ADJUST=NO`, the slave node is moved onto the face.
///
/// A slave node is tied if it lies in front of a master triangle, the edges of the triangle
/// moved out by the in-face tolerance, and no further from the plane of that triangle than
/// the position tolerance of the tie, which is the in-face tolerance by default. A DOF of a
/// slave node that is in `prescribed` or is the dependent DOF of an earlier MPC gets no MPC.
/// The warnings name the nodes and DOFs that are left out.
pub(crate) fn tie_slave_nodes(
    model: &mut Model,
    equations: &mut Equations,
    prescribed: &HashSet<(NodeId, Dof)>,
) -> Result<Vec<String>> {
    if model.ties.is_empty() {
        return Ok(Vec::new());
    }
    let position = |node: NodeId| model.node(node).expect("validated node");
    let searches: Vec<_> = model
        .ties
        .iter()
        .map(|tie| {
            let master = Master::new(surface_faces(model, &tie.master));
            let planes = master.flat_planes(position);
            (tie.clone(), slave_nodes(model, tie), master, planes)
        })
        .collect();
    // ccx takes the mean over the master triangles of all ties.
    let distances = || {
        searches
            .iter()
            .flat_map(|(.., planes)| planes.centre_distances())
    };
    let in_face = IN_FACE_FRACTION * distances().sum::<f64>() / distances().count() as f64;

    let mut warnings = Vec::new();
    for (tie, slave_nodes, master, planes) in searches {
        let tolerance = tie
            .position_tolerance
            .filter(|&tolerance| tolerance >= NO_POSITION_TOLERANCE)
            .unwrap_or(in_face);
        let mut left_out = LeftOut::default();
        for node in slave_nodes {
            let at = model.node(node).expect("validated node");
            let Some(triangle) = planes.facing(&master, at, in_face) else {
                left_out.beside.push(node);
                continue;
            };
            let distance = planes.of(triangle).face.distance(at).abs();
            if distance > tolerance {
                left_out.far.push((node, distance));
                continue;
            }
            let face = &master.faces[master.triangles[triangle].face];
            let corners: Vec<[f64; 3]> = (face.nodes.iter())
                .map(|&n| model.node(n).expect("validated node"))
                .collect();
            let foot = project(face.shape, &corners, at);
            if tie.adjust {
                model.nodes[node] = Some(foot.position);
            }
            // ccx turns such a boundary condition into an MPC of its own before the tie.
            if model.local_axes(node).is_some()
                && (1..=3).any(|dof| prescribed.contains(&(node, dof)))
            {
                return Err(Error::Model(format!(
                    "*TIE {}: slave node {node} has a *TRANSFORM and a boundary condition in \
                     the first step, which is not supported",
                    tie.name
                )));
            }
            for dof in 1..=3 {
                if prescribed.contains(&(node, dof)) || equations.is_dependent(node, dof) {
                    left_out.taken.push((node, dof));
                    continue;
                }
                equations.push(mpc(node, dof, &face.nodes, &foot.weights));
            }
        }
        warnings.extend(left_out.warnings(&tie, in_face, tolerance));
    }
    Ok(warnings)
}

/// The MPC that fixes `dof` of the slave node `node`, as the dependent DOF, to the nodes of
/// its master face with their shape functions `weights` at the projection of the node.
fn mpc(node: NodeId, dof: Dof, face_nodes: &[NodeId], weights: &[f64]) -> Equation {
    let slave = EquationTerm {
        node,
        dof,
        coefficient: 1.0,
    };
    let master = face_nodes.iter().zip(weights);
    let master = master.map(|(&node, &weight)| EquationTerm {
        node,
        dof,
        coefficient: -weight,
    });
    Equation::homogeneous(std::iter::once(slave).chain(master).collect())
}

/// The slave nodes of a tie in the order ccx ties them: those of a surface of faces by
/// ascending number, each once (nodestiedface.f), those of a surface of nodes as listed.
fn slave_nodes(model: &Model, tie: &Tie) -> Vec<NodeId> {
    if !model.surfaces.contains_key(&tie.slave) {
        return model.node_surfaces[&tie.slave].clone();
    }
    let mut nodes: Vec<NodeId> = surface_faces(model, &tie.slave)
        .iter()
        .flat_map(|face| face.nodes.iter().copied())
        .collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// What a tie does not cover.
#[derive(Default)]
struct LeftOut {
    /// Slave nodes in front of no master face.
    beside: Vec<NodeId>,
    /// Slave nodes too far from the master face in front of them, with their distance.
    far: Vec<(NodeId, f64)>,
    /// DOFs of slave nodes that already have a boundary condition or are a dependent DOF.
    taken: Vec<(NodeId, Dof)>,
}

impl LeftOut {
    fn warnings(&self, tie: &Tie, in_face: f64, tolerance: f64) -> Vec<String> {
        let name = &tie.name;
        let mut warnings = Vec::new();
        if !self.beside.is_empty() {
            let nodes: Vec<String> = self.beside.iter().map(usize::to_string).collect();
            warnings.push(format!(
                "*WARNING in *TIE {name}: the slave nodes {} are not tied: no master face lies \
                 opposite them (in-face tolerance {in_face:e})",
                nodes.join(", ")
            ));
        }
        if !self.far.is_empty() {
            let nodes: Vec<String> = (self.far.iter())
                .map(|(node, distance)| format!("{node} (distance {distance:e})"))
                .collect();
            warnings.push(format!(
                "*WARNING in *TIE {name}: the slave nodes {} are not tied: they are further \
                 from the master face than the position tolerance {tolerance:e}",
                nodes.join(", ")
            ));
        }
        if !self.taken.is_empty() {
            let dofs: Vec<String> = (self.taken.iter())
                .map(|(node, dof)| format!("DOF {dof} of node {node}"))
                .collect();
            warnings.push(format!(
                "*WARNING in *TIE {name}: no MPC is made for {}: each already has a boundary \
                 condition or is the dependent DOF of an MPC",
                dofs.join(", ")
            ));
        }
        warnings
    }
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, Diagnostic, read_deck};
    use crate::model::{Equation, NodeId};

    /// A unit cube (element 1, nodes 1 to 8) with the master surface `TOP` on its face z = 1,
    /// and above it a block half as wide (element 2, nodes 11 to 18) whose lower nodes 11 to
    /// 14 are the nodal slave surface `FEET`; `lift` is the gap between the two. `cards`
    /// stand before the one step, `step_cards` in it.
    fn two_blocks(lift: f64, cards: &str, step_cards: &str) -> String {
        let (low, high) = (1.0 + lift, 1.5 + lift);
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
11,.25,.25,{low}
12,.75,.25,{low}
13,.75,.75,{low}
14,.25,.75,{low}
15,.25,.25,{high}
16,.75,.25,{high}
17,.75,.75,{high}
18,.25,.75,{high}
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
2,11,12,13,14,15,16,17,18
*SURFACE,NAME=TOP
1,S2
*SURFACE,NAME=FEET,TYPE=NODE
11
12
13
14
*MATERIAL,NAME=EL
*ELASTIC
210000.,.3
*SOLID SECTION,ELSET=EALL,MATERIAL=EL
{cards}*STEP
*STATIC
{step_cards}*END STEP
"
        )
    }

    fn read(text: &str) -> (Deck, Vec<Diagnostic>) {
        let mut diagnostics = Vec::new();
        let source = DeckSource::in_memory([("tie.inp", text)]);
        let deck = read_deck(&source, "tie.inp", &mut diagnostics)
            .unwrap_or_else(|error| panic!("{error}"));
        (deck, diagnostics)
    }

    /// The MPC whose dependent DOF is `dof` of `node`.
    fn mpc_of(deck: &Deck, node: NodeId, dof: usize) -> &Equation {
        let found = deck.equations.as_slice().iter().find(|equation| {
            let dependent = equation.dependent();
            (dependent.node, dependent.dof) == (node, dof)
        });
        found.unwrap_or_else(|| panic!("no MPC with DOF {dof} of node {node} as dependent"))
    }

    const TIE: &str = "*TIE,NAME=T1\nFEET,TOP\n";

    fn warnings(diagnostics: &[Diagnostic]) -> Vec<&str> {
        let warnings = diagnostics
            .iter()
            .filter_map(|diagnostic| match diagnostic {
                Diagnostic::Warning(message) => Some(message.as_str()),
                Diagnostic::Info(_) => None,
            });
        warnings.collect()
    }

    fn dependents(deck: &Deck) -> Vec<(NodeId, usize)> {
        let equations = deck.equations.as_slice().iter();
        equations
            .map(|equation| (equation.dependent().node, equation.dependent().dof))
            .collect()
    }

    #[test]
    fn a_slave_node_is_tied_to_the_nodes_of_the_face_below_it_by_their_shape_functions() {
        let (deck, _) = read(&two_blocks(0.0, TIE, ""));

        assert_eq!(deck.equations.as_slice().len(), 12);
        // Node 11 lies at (1/4, 1/4) of the face with the nodes 5, 6, 7, 8.
        let expected = [
            (11, 1.0),
            (5, -0.5625),
            (6, -0.1875),
            (7, -0.0625),
            (8, -0.1875),
        ];
        for dof in 1..=3 {
            let terms = &mpc_of(&deck, 11, dof).terms;
            assert_eq!(terms.len(), expected.len());
            for (term, (node, coefficient)) in terms.iter().zip(expected) {
                assert_eq!((term.node, term.dof), (node, dof));
                assert!((term.coefficient - coefficient).abs() < 1e-7, "{term:?}");
            }
        }
    }

    // The in-face tolerance of the two blocks: the face z = 1 is cut into the triangles
    // 5-6-8 and 6-7-8, whose centres lie 1/(3√2) and 1/3 from their first edge, so it is
    // 0.025 times the mean of the two, 0.00711.

    #[test]
    fn a_slave_node_is_moved_onto_the_master_face_unless_the_tie_says_adjust_no() {
        let (adjusted, _) = read(&two_blocks(0.005, TIE, ""));
        let kept = "*TIE,NAME=T1,ADJUST=NO\nFEET,TOP\n";
        let (kept, _) = read(&two_blocks(0.005, kept, ""));

        for node in 11..=14 {
            let z = adjusted.model.node(node).unwrap()[2];
            assert!((z - 1.0).abs() < 1e-12, "node {node} at z = {z}");
            assert_eq!(kept.model.node(node).unwrap()[2], 1.005);
        }
        assert_eq!(adjusted.equations.as_slice(), kept.equations.as_slice());
        assert_eq!(kept.equations.as_slice().len(), 12);
    }

    #[test]
    fn a_slave_node_beyond_the_default_tolerance_is_not_tied_and_a_warning_names_it() {
        let (deck, diagnostics) = read(&two_blocks(0.01, TIE, ""));

        assert!(deck.equations.as_slice().is_empty());
        assert_eq!(deck.model.node(11).unwrap()[2], 1.01);
        let [warning] = warnings(&diagnostics)[..] else {
            panic!("{diagnostics:?}");
        };
        assert!(warning.contains("*TIE T1"), "{warning}");
        for node in ["11 (", "12 (", "13 (", "14 ("] {
            assert!(warning.contains(node), "{warning}");
        }
        assert!(warning.contains("not tied"), "{warning}");
    }

    #[test]
    fn position_tolerance_sets_how_far_from_the_master_face_a_slave_node_is_tied() {
        let wide = "*TIE,NAME=T1,POSITION TOLERANCE=0.02\nFEET,TOP\n";
        let (deck, diagnostics) = read(&two_blocks(0.01, wide, ""));
        assert_eq!(deck.equations.as_slice().len(), 12);
        assert!(warnings(&diagnostics).is_empty(), "{diagnostics:?}");

        let narrow = "*TIE,NAME=T1,POSITION TOLERANCE=0.001\nFEET,TOP\n";
        let (deck, _) = read(&two_blocks(0.005, narrow, ""));
        assert!(deck.equations.as_slice().is_empty());
    }

    #[test]
    fn position_tolerance_does_not_reach_a_slave_node_beside_the_master_face() {
        // Node 11 moved 0.1 out over the edge x = 0 of the master face.
        let cards = "*NODE\n11,-.1,.25,1.\n*TIE,NAME=T1,POSITION TOLERANCE=1.\nFEET,TOP\n";
        let (deck, diagnostics) = read(&two_blocks(0.0, cards, ""));

        assert_eq!(deck.equations.as_slice().len(), 9);
        assert!(!dependents(&deck).iter().any(|&(node, _)| node == 11));
        assert_eq!(deck.model.node(11).unwrap(), [-0.1, 0.25, 1.0]);
        let [warning] = warnings(&diagnostics)[..] else {
            panic!("{diagnostics:?}");
        };
        assert!(warning.contains("no master face"), "{warning}");
        assert!(warning.contains("slave nodes 11 "), "{warning}");
    }

    #[test]
    fn a_dof_of_a_slave_node_that_is_prescribed_in_the_first_step_or_dependent_gets_no_mpc() {
        let cards = format!("*EQUATION\n2\n12,1,1.,13,1,-1.\n{TIE}");
        let (deck, diagnostics) = read(&two_blocks(0.0, &cards, "*BOUNDARY\n11,3,3\n"));

        let dependents = dependents(&deck);
        assert_eq!(dependents.len(), 11);
        assert_eq!(dependents[..4], [(12, 1), (11, 1), (11, 2), (12, 2)]);
        assert!(!dependents.contains(&(11, 3)));
        let [warning] = warnings(&diagnostics)[..] else {
            panic!("{diagnostics:?}");
        };
        assert!(
            warning.contains("DOF 3 of node 11, DOF 1 of node 12"),
            "{warning}"
        );
    }

    #[test]
    fn the_nodes_of_a_slave_surface_of_faces_are_tied_once_each_in_ascending_order() {
        // Face S1 of element 2 lists its nodes as 14, 13, 12, 11; S3 shares 11 and 12.
        let cards = "*SURFACE,NAME=SOLE\n2,S1\n2,S3\n*TIE,NAME=T1\nSOLE,TOP\n";
        let (deck, _) = read(&two_blocks(0.0, cards, ""));

        let tied: Vec<NodeId> = dependents(&deck).iter().map(|&(node, _)| node).collect();
        assert_eq!(tied, [11, 11, 11, 12, 12, 12, 13, 13, 13, 14, 14, 14]);
    }

    #[test]
    fn a_surface_of_faces_is_the_slave_if_one_of_nodes_has_the_same_name() {
        let cards = "*SURFACE,NAME=FEET\n2,S1\n*SURFACE,NAME=FEET,TYPE=NODE\n15\n";
        let (deck, _) = read(&two_blocks(0.0, &format!("{cards}{TIE}"), ""));

        assert_eq!(deck.equations.as_slice().len(), 12);
        assert!(!dependents(&deck).iter().any(|&(node, _)| node == 15));
    }
}
