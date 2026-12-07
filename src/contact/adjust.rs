//! `ADJUST=` on `*CONTACT PAIR` (ccx adjustcontactnodes.f): slave nodes are moved onto the
//! master surface before the first step, without strain.

use super::master::Master;
use super::surface_faces;
use crate::model::{Adjust, Model, NodeId};

/// ccx's tolerance on the edge planes when it looks for the master triangle a slave node lies
/// in front of.
const EDGE_TOLERANCE: f64 = 1e-6;

/// Moves the slave nodes of every contact pair with `ADJUST=` onto the master surface: along
/// the normal of the flat master triangle the node lies in front of, onto the plane of that
/// triangle. A node in front of no master triangle stays where it is.
///
/// As in ccx the master triangles of all pairs are the ones of the mesh as the deck gives it,
/// also for a pair whose master nodes an earlier pair has moved.
pub(crate) fn adjust_slave_nodes(model: &mut Model) {
    let position = |node: NodeId| model.node(node).expect("validated node");
    let adjusted: Vec<_> = model
        .contact_pairs
        .iter()
        .filter_map(|pair| {
            let adjust = pair.adjust.clone()?;
            let master = Master::new(surface_faces(model, &pair.master));
            let planes = master.planes(position);
            let mut slave_nodes: Vec<NodeId> = surface_faces(model, &pair.slave)
                .iter()
                .flat_map(|face| face.nodes.iter().copied())
                .collect();
            slave_nodes.sort_unstable();
            slave_nodes.dedup();
            Some((adjust, master, planes, slave_nodes))
        })
        .collect();
    for (adjust, master, planes, slave_nodes) in adjusted {
        for node in slave_nodes {
            let at = model.node(node).expect("validated node");
            let Some(triangle) = planes.facing(&master, at, EDGE_TOLERANCE) else {
                continue;
            };
            let plane = planes.of(triangle).face;
            let distance = plane.distance(at);
            let moves = match &adjust {
                Adjust::Distance(limit) => distance <= *limit,
                Adjust::NodeSet(set) => model.node_sets[set].contains(&node),
            };
            if moves {
                model.nodes[node] =
                    Some(std::array::from_fn(|i| at[i] - distance * plane.normal[i]));
            }
        }
    }
}
