//! The knots of shells and beams that do not share expanded nodes (ccx gen3dnor.f).

use std::collections::BTreeMap;

use super::add_mpc;
use crate::constraints::{Equations, KnotNodes, Stretch, tie_to_knot};
use crate::error::{Error, Result};
use crate::model::{Dof, Model, NodeId, Step};

/// A global axis within 2.6 degrees of the line of a knot is taken for it (gen3dnor.f).
const ALONG_AXIS: f64 = 1e-3;

/// A rotation whose axis has a smaller part along the line of a knot cannot be the dependent
/// one (gen3dnor.f).
const SMALL_PART: f64 = 1e-2;

/// The knots by their original nodes.
pub(super) type Knots = BTreeMap<NodeId, Knot>;

pub(super) struct Knot {
    nodes: KnotNodes,
    stretch: Stretch,
    /// The expanded nodes that the knot ties, also those that no solid uses.
    tied: Vec<NodeId>,
    /// The direction of the line that all of them lie on, if they do: the knot must not turn
    /// about it.
    line: Option<[f64; 3]>,
}

impl Knot {
    /// Makes the nodes of a knot that ties the nodes `tied` to `original`, after which ccx
    /// has one for each of `tied` that holds the constant of its MPCs. How the knot stretches
    /// depends on whether beams meet there and on where `tied` lie.
    pub(super) fn add_nodes(
        model: &mut Model,
        original: NodeId,
        tied: Vec<NodeId>,
        line: Option<[f64; 3]>,
        with_beams: bool,
    ) -> Self {
        let points: Vec<[f64; 3]> = (tied.iter())
            .map(|&node| model.node(node).expect("an expanded node"))
            .collect();
        let stretch = Stretch::of(&points, with_beams);
        let rotation = model.add_node([0.0; 3]);
        let expansion = model.add_node([0.0; 3]);
        for _ in &tied {
            model.add_node([0.0; 3]);
        }
        let nodes = KnotNodes {
            original,
            rotation,
            expansion,
        };
        Self {
            nodes,
            stretch,
            tied,
            line,
        }
    }
}

/// Moves the fixed rotations and the moments at knots to their rotation nodes.
pub(super) fn move_rotations(knots: &Knots, steps: &mut [Step]) {
    for step in steps {
        move_to_rotation_nodes(knots, &mut step.prescribed_displacements);
        move_to_rotation_nodes(knots, &mut step.amplitude_values.prescribed_displacements);
        move_to_rotation_nodes(knots, &mut step.concentrated_loads);
        move_to_rotation_nodes(knots, &mut step.amplitude_values.concentrated_loads);
    }
}

fn move_to_rotation_nodes<V>(knots: &Knots, values: &mut BTreeMap<(NodeId, Dof), V>) {
    let turned = |&&(node, dof): &&(NodeId, Dof)| dof > 3 && knots.contains_key(&node);
    let keys: Vec<(NodeId, Dof)> = values.keys().filter(turned).copied().collect();
    for (node, dof) in keys {
        let value = values.remove(&(node, dof)).expect("a key of the map");
        values.insert((knots[&node].nodes.rotation, dof - 3), value);
    }
}

/// Ties the expanded nodes of the knots, in the steps whose rotations are moved already.
pub(super) fn tie(
    model: &Model,
    equations: &mut Equations,
    knots: &Knots,
    steps: &mut [Step],
) -> Result<()> {
    for knot in knots.values() {
        for &node in &knot.tied {
            tie_to_knot(model, equations, knot.nodes, knot.stretch, node).map_err(Error::Model)?;
        }
        if let Some(line) = knot.line {
            hold_about(equations, knot.nodes.rotation, line, steps)?;
        }
    }
    Ok(())
}

/// Holds the rotation about `line` on the node `rotation`: by a boundary condition if `line`
/// is a global axis, else by an MPC whose dependent DOF has no boundary condition in the first
/// step. If all have one, none is needed.
fn hold_about(
    equations: &mut Equations,
    rotation: NodeId,
    line: [f64; 3],
    steps: &mut [Step],
) -> Result<()> {
    let part = |dof: Dof| line[dof - 1];
    let larger = |a: Dof, b: Dof| if part(b).abs() > part(a).abs() { b } else { a };
    let main = (1..=3).fold(1, larger);
    if (1.0 - part(main).abs()).abs() < ALONG_AXIS {
        for step in steps {
            let held = step.prescribed_displacements.entry((rotation, main));
            held.or_insert(0.0);
        }
        return Ok(());
    }
    let cyclic = |first: Dof| [first, first % 3 + 1, (first + 1) % 3 + 1];
    let usable = |dof: &Dof| {
        let first_step = steps.first();
        let fixed = first_step.is_some_and(|step| {
            step.prescribed_displacements
                .contains_key(&(rotation, *dof))
        });
        !fixed && part(*dof).abs() >= SMALL_PART
    };
    match cyclic(main).into_iter().find(usable) {
        Some(dependent) => {
            let terms = cyclic(dependent).map(|dof| (rotation, dof, part(dof)));
            add_mpc(equations, terms)
        }
        None => Ok(()),
    }
}
