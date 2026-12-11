//! The expansion of membrane elements (ccx gen3dnor.f, gen3dmembrane.f): plates hinged at their
//! original nodes.

use std::collections::{BTreeMap, BTreeSet};

use super::{Place, add_layers, by_element_id, tie, tie_mean};
use crate::constraints::Equations;
use crate::elements::Family;
use crate::error::{Error, Result};
use crate::model::{Layers, Model, NodeId, Step, StructuralElement};

/// A normal that is shorter is none (gen3dnor.f).
const SMALLEST_NORMAL: f64 = 1e-10;

/// A place of a node in a membrane, with the vector from the middle of the membrane to its top.
pub(super) struct MembranePlace {
    place: Place,
    to_top: [f64; 3],
}

/// For each node of membranes its places in them, by ascending element id (gen3dnor.f,
/// gen3dfrom2d.f).
pub(super) fn places(model: &Model) -> Result<BTreeMap<NodeId, Vec<MembranePlace>>> {
    let mut places: BTreeMap<NodeId, Vec<MembranePlace>> = BTreeMap::new();
    for (index, element) in by_element_id(model) {
        if element.spec.family != Family::Membrane {
            continue;
        }
        let nodes = element.nodes.iter();
        let coords: Vec<_> = nodes
            .map(|&node| model.node(node).expect("validated node"))
            .collect();
        for (local, &node) in element.nodes.iter().enumerate() {
            let normal = element.spec.normal(&coords, local);
            let size = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
            if size < SMALLEST_NORMAL {
                return Err(Error::Model(format!(
                    "the {} element {} has no normal at node {node}",
                    element.spec.label, model.elements[index].id
                )));
            }
            let half = 0.5 * element.thickness[local];
            let place = MembranePlace {
                place: (index, local),
                to_top: normal.map(|x| half * (x / size)),
            };
            places.entry(node).or_default().push(place);
        }
    }
    Ok(places)
}

/// Makes the expanded nodes of the membranes at `node`, whose places there are `places`.
pub(super) fn add_nodes(
    model: &mut Model,
    node: NodeId,
    places: &[MembranePlace],
    expanded: &mut BTreeMap<Place, Layers>,
) {
    let at = model.node(node).expect("validated node");
    for membrane in places {
        expanded.insert(membrane.place, add_layers(model, at, membrane.to_top));
    }
    if places.len() > 1 {
        // ccx makes two more nodes here, which it ties nothing to.
        model.add_node(at);
        model.add_node(at);
    }
}

/// The original node moves as the mean of the bottom and the top node (gen3dmembrane.f), a
/// hinge between elements.
pub(super) fn tie_original_nodes(
    element: &StructuralElement,
    equations: &mut Equations,
) -> Result<()> {
    for (&original, layers) in element.nodes.iter().zip(element.expanded.layers()) {
        for dof in 1..=3 {
            tie_mean(equations, &[layers.bottom, layers.top], Some(original), dof)?;
        }
    }
    Ok(())
}

/// At a node of one membrane only the middle node moves with the original node in a DOF with
/// a boundary condition (gen3dboun.f). At a node of several membranes ccx leaves it free.
pub(super) fn tie_middles(model: &Model, equations: &mut Equations, steps: &[Step]) -> Result<()> {
    let mut middles: BTreeMap<NodeId, Vec<NodeId>> = BTreeMap::new();
    for element in model.structural_elements.values() {
        if element.spec.family == Family::Membrane && element.spec.quadratic() {
            let vertices = element.nodes[..element.spec.vertices].iter();
            for (&node, layers) in vertices.zip(element.expanded.layers()) {
                middles.entry(node).or_default().push(layers.middle);
            }
        }
    }
    let first = steps.first().map(|step| &step.prescribed_displacements);
    let mut held = BTreeSet::new();
    for step in steps {
        held.extend(step.prescribed_displacements.keys().copied());
    }
    for (node, dof) in held {
        let Some([middle]) = middles.get(&node).map(Vec::as_slice) else {
            continue;
        };
        if !first.is_some_and(|first| first.contains_key(&(node, dof))) {
            // ccx adds the MPC in that step; here all MPCs hold from the first step on.
            return Err(Error::Model(format!(
                "a *BOUNDARY on node {node} of a quadratic membrane element after the first \
                 step is not supported"
            )));
        }
        tie(equations, *middle, node, dof)?;
    }
    Ok(())
}
