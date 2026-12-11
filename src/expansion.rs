//! The expansion of structural elements (ccx gen3delem.f): each one is replaced by a solid
//! element on expanded nodes, tied by MPCs to its original nodes, before anything is solved.
//! The solver sees solids only; [`take_original_results`] brings its results back.

mod truss;

use std::collections::{BTreeMap, BTreeSet};

use crate::analysis::StepResult;
use crate::constraints::{DofMap, Equations};
use crate::error::{Error, Result};
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId, Step, StructuralElement};

/// Expanded nodes of an original node of a 2D element, in the order ccx numbers them.
const BOTTOM: usize = 0;
const MIDDLE: usize = 1;
const TOP: usize = 2;

/// Thicknesses that differ by less are the same (gen3dnor.f).
const SAME_THICKNESS: f64 = 1e-10;

/// A normal that is shorter is none (gen3dnor.f).
const SMALLEST_NORMAL: f64 = 1e-10;

/// Expands the structural elements of a deck whose cards are all read. Elements keep their
/// ids and places in the model; the MPCs come after those of the deck.
pub fn expand(model: &mut Model, equations: &mut Equations, steps: &mut [Step]) -> Result<()> {
    if model.structural_elements.is_empty() {
        return Ok(());
    }
    check_supported(model, equations)?;
    check_lies_in_plane(model)?;
    truss::check_linear(model, steps)?;
    let differing = number_expanded_nodes(model)?;
    mark_unused_original_dofs(model, equations, &differing, steps);
    replace_by_solids(model);
    join_at_original_nodes(equations, &differing)?;
    tie_outer_nodes(model, equations)?;
    tie_original_nodes(model, equations, steps)?;
    tie_membrane_middles(model, equations, steps)?;
    truss::tie_corners(model, equations)?;
    for step in steps {
        for element in plane_elements(model) {
            for nodes in &element.expanded {
                step.prescribed_displacements
                    .insert((nodes[MIDDLE], 3), 0.0);
            }
        }
    }
    Ok(())
}

/// Fails on what is not handled in a deck with structural elements.
fn check_supported(model: &Model, equations: &Equations) -> Result<()> {
    let cards = [
        (!model.contact_pairs.is_empty(), "*CONTACT PAIR"),
        (!model.ties.is_empty(), "*TIE"),
        (
            !model.kinematic_couplings.is_empty() || !model.distributing_couplings.is_empty(),
            "*COUPLING",
        ),
        (
            !model.coupling_elements.is_empty(),
            "*ELEMENT, TYPE=DCOUP3D",
        ),
        (equations.has_nonlinear(), "*MPC or *RIGID BODY"),
    ];
    if let Some((_, card)) = cards.iter().find(|(used, _)| *used) {
        return Err(Error::Model(format!(
            "{card} in a deck with structural elements is not supported"
        )));
    }

    let with_axisymmetric = model.axisymmetric();
    for (&index, element) in &model.structural_elements {
        if with_axisymmetric && !["CAX", "CPE", "CPS"].contains(&element.spec.family()) {
            return Err(Error::Model(format!(
                "a deck with axisymmetric elements and the {} element {} is not supported",
                element.spec.label, model.elements[index].id
            )));
        }
        if model.elements[index].orientation.is_some() {
            return Err(Error::Model(format!(
                "an *ORIENTATION on the {} element {} is not supported",
                element.spec.label, model.elements[index].id
            )));
        }
    }
    let originals = original_nodes(model);
    if let Some(node) = originals
        .iter()
        .find(|node| model.node_transforms.contains_key(node))
    {
        return Err(Error::Model(format!(
            "a *TRANSFORM on node {node} of a structural element is not supported"
        )));
    }
    let elements = model.elements.iter().enumerate();
    for (_, element) in elements.filter(|(i, _)| !model.structural_elements.contains_key(i)) {
        if let Some(node) = element.nodes.iter().find(|node| originals.contains(node)) {
            return Err(Error::Model(format!(
                "node {node} of the solid element {} also belongs to a structural element, which \
                 is not supported",
                element.id
            )));
        }
    }
    let mut terms = equations.as_slice().iter().flat_map(|e| &e.terms);
    if let Some(term) = terms.find(|term| term.dof == 3 && originals.contains(&term.node)) {
        return Err(Error::Model(format!(
            "an *EQUATION with DOF 3 of node {} of a structural element is not supported",
            term.node
        )));
    }
    Ok(())
}

fn plane_elements(model: &Model) -> impl Iterator<Item = &StructuralElement> {
    let elements = model.structural_elements.values();
    elements.filter(|element| plane(element))
}

fn plane(element: &StructuralElement) -> bool {
    !element.spec.membrane() && !element.spec.truss()
}

fn check_lies_in_plane(model: &Model) -> Result<()> {
    let elements = model.structural_elements.iter();
    for (&index, element) in elements.filter(|(_, element)| plane(element)) {
        for &node in &element.nodes {
            let [_, _, z] = model.node(node).expect("validated node");
            if z != 0.0 {
                return Err(Error::Model(format!(
                    "node {node} of the {} element {} has z={z}, but plane elements must lie in \
                     the plane z=0",
                    element.spec.label, model.elements[index].id
                )));
            }
        }
    }
    Ok(())
}

fn original_nodes(model: &Model) -> BTreeSet<NodeId> {
    let elements = model.structural_elements.values();
    elements.flat_map(|e| e.nodes.iter().copied()).collect()
}

/// Elements share expanded nodes only within a family (gen3dnor.f). Of elements of different
/// families only axisymmetric and plane stress elements may meet at a node. Trusses share none,
/// and may stand at a node of plane elements.
fn check_same_family(model: &Model) -> Result<()> {
    let mut first_at: BTreeMap<NodeId, &StructuralElement> = BTreeMap::new();
    let (trusses, others): (Vec<_>, Vec<_>) =
        (model.structural_elements.values()).partition(|element| element.spec.truss());
    for element in others {
        for &node in &element.nodes {
            let first = first_at.entry(node).or_insert(element).spec;
            let mut families = [first.family(), element.spec.family()];
            families.sort_unstable();
            if families[0] != families[1] && families != ["CAX", "CPS"] {
                return Err(Error::Model(format!(
                    "{} and {} elements share node {node}, which is not supported",
                    first.label, element.spec.label
                )));
            }
        }
    }
    for truss in trusses {
        for node in &truss.nodes {
            if let Some(other) = first_at.get(node).filter(|other| !plane(other)) {
                return Err(Error::Model(format!(
                    "{} and {} elements share node {node}, which is not supported",
                    other.spec.label, truss.spec.label
                )));
            }
        }
    }
    Ok(())
}

/// Makes the expanded nodes: per original node, by ascending id, three new ids from the
/// highest id of the deck on, also where no solid uses the middle one (gen3dnor.f). Plane
/// elements that differ at a node get their own, the highest element first; the others share
/// them. Membranes do not: at a node of several membranes each one has its own, by ascending
/// element id. So does each truss, after the plane elements. Returns the nodes where plane
/// elements differ or meet a truss, each with the middle nodes there.
fn number_expanded_nodes(model: &mut Model) -> Result<Vec<(NodeId, Vec<NodeId>)>> {
    check_same_family(model)?;
    let planes = plane_places(model);
    let membranes = membrane_places(model)?;
    let trusses = truss::cross_sections(model)?;
    let mut expanded: BTreeMap<Place, Vec<NodeId>> = BTreeMap::new();
    let mut differing = Vec::new();
    for node in original_nodes(model) {
        let at = model.node(node).expect("validated node");
        let mut groups: Vec<Place> = Vec::new();
        for &place in planes.get(&node).into_iter().flatten() {
            let mut firsts = groups.iter();
            let first = firsts.find(|&&first| shares_expanded_nodes(model, first, place));
            let nodes = match first {
                Some(first) => expanded[first].clone(),
                None => {
                    groups.push(place);
                    let half = 0.5 * thickness_at(model, place);
                    if model.structural_elements[&place.0].spec.axisymmetric() {
                        add_wedge_layers(model, at, half)
                    } else {
                        add_layers(model, at, [0.0, 0.0, half])
                    }
                }
            };
            expanded.insert(place, nodes);
        }
        let sections = trusses.get(&node).map_or(&[][..], Vec::as_slice);
        for section in sections {
            expanded.insert(section.place, section.add_nodes(model));
        }
        if groups.len() + sections.len() > 1 {
            let middles = groups.iter().map(|place| expanded[place][MIDDLE]);
            differing.push((node, middles.collect()));
        }
        let Some(places) = membranes.get(&node) else {
            continue;
        };
        for &(place, offset) in places {
            expanded.insert(place, add_layers(model, at, offset));
        }
        if places.len() > 1 {
            // ccx makes the rotation and the expansion node of a knot, and ties nothing to
            // them.
            model.add_node(at);
            model.add_node(at);
        }
    }
    for (&index, element) in &mut model.structural_elements {
        let locals = 0..element.nodes.len();
        element.expanded = locals
            .map(|local| expanded[&(index, local)].clone())
            .collect();
    }
    Ok(differing)
}

/// For each node of plane elements its places in them, by descending element id.
fn plane_places(model: &Model) -> BTreeMap<NodeId, Vec<Place>> {
    let mut places: BTreeMap<NodeId, Vec<Place>> = BTreeMap::new();
    for (index, element) in by_element_id(model).into_iter().rev() {
        if !plane(element) {
            continue;
        }
        for (local, &node) in element.nodes.iter().enumerate() {
            places.entry(node).or_default().push((index, local));
        }
    }
    places
}

fn thickness_at(model: &Model, (index, local): Place) -> f64 {
    model.structural_elements[&index].thickness[local]
}

/// Whether two plane elements share their expanded nodes at a node.
fn shares_expanded_nodes(model: &Model, a: Place, b: Place) -> bool {
    let family = |(index, _): Place| model.structural_elements[&index].spec.family();
    let difference = thickness_at(model, a) - thickness_at(model, b);
    family(a) == family(b) && difference.abs() < SAME_THICKNESS
}

/// Where plane elements differ at an original node, the middle node of each moves with it in
/// the plane (gen3dnor.f: a knot without rotation).
fn join_at_original_nodes(
    equations: &mut Equations,
    differing: &[(NodeId, Vec<NodeId>)],
) -> Result<()> {
    for (node, middles) in differing {
        for &middle in middles {
            for dof in 1..=2 {
                tie(equations, middle, *node, dof)?;
            }
        }
    }
    Ok(())
}

/// The bottom, middle and top node at `at`; `offset` leads from the middle to the top.
fn add_layers(model: &mut Model, at: [f64; 3], offset: [f64; 3]) -> Vec<NodeId> {
    [-1.0, 0.0, 1.0]
        .map(|side| model.add_node(std::array::from_fn(|i| at[i] + side * offset[i])))
        .to_vec()
}

/// The bottom, middle and top node at `at` of a wedge about the y axis, its sides at the angle
/// `half` from the middle (gen3dfrom2d.f).
fn add_wedge_layers(model: &mut Model, [x, y, _]: [f64; 3], half: f64) -> Vec<NodeId> {
    let (sin, cos) = half.sin_cos();
    [[x * cos, y, -x * sin], [x, y, 0.0], [x * cos, y, x * sin]]
        .map(|at| model.add_node(at))
        .to_vec()
}

/// An original node of an element: the index of the element and the place of the node in it.
type Place = (usize, usize);

type MembranePlace = (Place, [f64; 3]);

/// For each node of membranes its places in them, by ascending element id, each with the
/// vector from the middle of the membrane to its top (gen3dnor.f, gen3dfrom2d.f).
fn membrane_places(model: &Model) -> Result<BTreeMap<NodeId, Vec<MembranePlace>>> {
    let mut places: BTreeMap<NodeId, Vec<MembranePlace>> = BTreeMap::new();
    for (index, element) in by_element_id(model) {
        if !element.spec.membrane() {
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
            let place = ((index, local), normal.map(|x| half * (x / size)));
            places.entry(node).or_default().push(place);
        }
    }
    Ok(places)
}

/// The structural elements with their indices, by ascending element id.
fn by_element_id(model: &Model) -> Vec<(usize, &StructuralElement)> {
    let elements = model.structural_elements.iter();
    let mut elements: Vec<_> = elements.map(|(&index, element)| (index, element)).collect();
    elements.sort_by_key(|&(index, _)| model.elements[index].id);
    elements
}

/// Gives each structural element the nodes of its solid (gen3dfrom2d.f, gen3dfrom1d.f).
fn replace_by_solids(model: &mut Model) {
    for (&index, element) in &model.structural_elements {
        if element.spec.truss() {
            model.elements[index].nodes = truss::solid_nodes(element);
            continue;
        }
        let (vertices, midsides) = element.expanded.split_at(element.spec.vertices);
        let mut layers = vec![(vertices, BOTTOM), (vertices, TOP)];
        if element.spec.quadratic() {
            layers.extend([(midsides, BOTTOM), (midsides, TOP), (vertices, MIDDLE)]);
        }
        model.elements[index].nodes = layers
            .into_iter()
            .flat_map(|(nodes, layer)| nodes.iter().map(move |expanded| expanded[layer]))
            .collect();
    }
}

/// The bottom and top nodes move with the middle one, in plane stress only in the plane
/// (gen3dfrom2d.f). Linear plane stress elements have no middle nodes to hold them in place
/// over the thickness: their bottom and top nodes move by opposite amounts. The sides of an
/// axisymmetric wedge take the radial displacement of the middle in their own planes; the
/// middle has none across. An original node that elements share is tied once. Membrane: the original node moves as the mean of the
/// bottom and the top node (gen3dmembrane.f), a hinge between elements.
fn tie_outer_nodes(model: &Model, equations: &mut Equations) -> Result<()> {
    for (_, element) in by_element_id(model) {
        if element.spec.membrane() {
            for (&original, nodes) in element.nodes.iter().zip(&element.expanded) {
                for dof in 1..=3 {
                    tie_mean(equations, nodes, original, dof)?;
                }
            }
            continue;
        }
        if !plane(element) {
            continue;
        }
        if element.spec.axisymmetric() {
            let (sin, cos) = (0.5 * element.thickness[0]).sin_cos();
            for nodes in &element.expanded {
                for (side, sin) in [(nodes[BOTTOM], -sin), (nodes[TOP], sin)] {
                    add_tie(equations, (side, 1, 1.0), (nodes[MIDDLE], 1, -cos))?;
                    add_tie(equations, (side, 2, 1.0), (nodes[MIDDLE], 2, -1.0))?;
                    add_tie(equations, (side, 3, 1.0), (nodes[MIDDLE], 1, -sin))?;
                }
            }
            continue;
        }
        let plane_stress = element.spec.plane_stress();
        for nodes in &element.expanded {
            for outer in [nodes[BOTTOM], nodes[TOP]] {
                for dof in 1..=if plane_stress { 2 } else { 3 } {
                    tie(equations, outer, nodes[MIDDLE], dof)?;
                }
                if plane_stress && !element.spec.quadratic() && outer == nodes[BOTTOM] {
                    add_tie(equations, (outer, 3, 1.0), (nodes[TOP], 3, 1.0))?;
                }
            }
        }
    }
    Ok(())
}

/// Ties the mean of `dof` of the bottom and the top node to that of `original` by an MPC.
fn tie_mean(
    equations: &mut Equations,
    expanded: &[NodeId],
    original: NodeId,
    dof: Dof,
) -> Result<()> {
    let term = |node, coefficient| EquationTerm {
        node,
        dof,
        coefficient,
    };
    let terms = vec![
        term(expanded[BOTTOM], 1.0),
        term(expanded[TOP], 1.0),
        term(original, -2.0),
    ];
    let equation = Equation::homogeneous(terms);
    equations.push(equation).map_err(Error::Model)
}

/// The middle node moves with the original node in the in-plane DOFs that a boundary
/// condition, a load or an `*EQUATION` uses (gen3dboun.f, gen3dmpc.f, gen3dforc.f). ccx ties
/// them step by step, here they are tied from the first step on: until a step uses it, such
/// a DOF of the original node follows the middle node.
fn tie_original_nodes(model: &Model, equations: &mut Equations, steps: &[Step]) -> Result<()> {
    let mut middle: BTreeMap<NodeId, NodeId> = BTreeMap::new();
    for element in plane_elements(model) {
        for (&node, expanded) in element.nodes.iter().zip(&element.expanded) {
            middle.insert(node, expanded[MIDDLE]);
        }
    }
    let boundaries = steps.iter().flat_map(|s| s.prescribed_displacements.keys());
    let loads = steps.iter().flat_map(|s| s.concentrated_loads.keys());
    let terms = equations.as_slice().iter().flat_map(|e| &e.terms);
    let used: Vec<(NodeId, Dof)> = boundaries
        .copied()
        .chain(terms.map(|term| (term.node, term.dof)))
        .chain(loads.copied())
        .collect();
    for (node, dof) in used {
        if let Some(&middle) = middle.get(&node)
            && dof <= 2
        {
            tie(equations, middle, node, dof)?;
        }
    }
    Ok(())
}

/// Notes in each step the DOFs of original nodes that only a later step uses. Those in an
/// `*EQUATION` and those of the nodes `differing` are used from the start.
fn mark_unused_original_dofs(
    model: &Model,
    equations: &Equations,
    differing: &[(NodeId, Vec<NodeId>)],
    steps: &mut [Step],
) {
    let originals: BTreeSet<NodeId> = plane_elements(model)
        .flat_map(|element| element.nodes.iter().copied())
        .collect();
    let used_by = |step: &Step| -> Vec<(NodeId, Dof)> {
        let boundaries = step.prescribed_displacements.keys();
        let used = boundaries.chain(step.concentrated_loads.keys()).copied();
        used.filter(|(node, dof)| originals.contains(node) && *dof <= 2)
            .collect()
    };
    let terms = equations.as_slice().iter().flat_map(|e| &e.terms);
    let joined = differing
        .iter()
        .flat_map(|(node, _)| [(*node, 1), (*node, 2)]);
    let mut used: BTreeSet<_> = terms.map(|t| (t.node, t.dof)).chain(joined).collect();
    let mut unused: BTreeSet<_> = steps.iter().flat_map(used_by).collect();
    for step in steps {
        used.extend(used_by(step));
        unused.retain(|dof| !used.contains(dof));
        step.unused_original_dofs = unused.clone();
    }
}

/// At a node of one membrane only the middle node moves with the original node in a DOF with
/// a boundary condition (gen3dboun.f). At a node of several membranes ccx leaves it free.
fn tie_membrane_middles(model: &Model, equations: &mut Equations, steps: &[Step]) -> Result<()> {
    let mut middles: BTreeMap<NodeId, Vec<NodeId>> = BTreeMap::new();
    for element in model.structural_elements.values() {
        if element.spec.membrane() && element.spec.quadratic() {
            let vertices = element.nodes[..element.spec.vertices].iter();
            for (&node, expanded) in vertices.zip(&element.expanded) {
                middles.entry(node).or_default().push(expanded[MIDDLE]);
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

/// Ties `dof` of `node` to that of `to` by an MPC, unless an MPC has it as dependent DOF.
fn tie(equations: &mut Equations, node: NodeId, to: NodeId, dof: Dof) -> Result<()> {
    add_tie(equations, (node, dof, 1.0), (to, dof, -1.0))
}

/// Adds the MPC that the sum of two terms (node, DOF, coefficient) is zero, unless an MPC has
/// the DOF of the first one as dependent DOF.
fn add_tie(
    equations: &mut Equations,
    dependent: (NodeId, Dof, f64),
    independent: (NodeId, Dof, f64),
) -> Result<()> {
    if equations.is_dependent(dependent.0, dependent.1) {
        return Ok(());
    }
    let term = |(node, dof, coefficient)| EquationTerm {
        node,
        dof,
        coefficient,
    };
    let equation = Equation::homogeneous(vec![term(dependent), term(independent)]);
    equations.push(equation).map_err(Error::Model)
}

impl StructuralElement {
    /// The expanded nodes of its original node `local` that the solid has, each with its
    /// weight in the mean over the thickness, or over the corners of a truss (map3dto1d2d.f).
    fn weighted_nodes(&self, local: usize) -> Vec<(NodeId, f64)> {
        if self.spec.truss() {
            let corners = &self.expanded[local][..truss::CORNERS];
            let weight = 1.0 / truss::CORNERS as f64;
            return corners.iter().map(|&node| (node, weight)).collect();
        }
        let &[bottom, middle, top] = self.expanded[local].as_slice() else {
            unreachable!("three layers")
        };
        if self.spec.quadratic() && local < self.spec.vertices {
            let sixth = 1.0 / 6.0;
            vec![(bottom, sixth), (middle, 4.0 * sixth), (top, sixth)]
        } else {
            vec![(bottom, 0.5), (top, 0.5)]
        }
    }
}

/// Gives the original nodes of `result` the results of their expanded nodes: the mean
/// displacement over the thickness ([`take_mean_displacements`]) and the sum of the forces.
/// As in ccx the next step starts from these, so a displacement that it holds with
/// `*BOUNDARY,FIXED` or ramps is the mean.
pub fn take_original_results(model: &Model, dofs: &DofMap, result: &mut StepResult) {
    take_mean_displacements(model, dofs, &mut result.displacements);
    take_sum_over_thickness(model, &mut result.forces);
}

/// Sets the displacement of each original node to the mean over the thickness, but where it
/// is an unknown of the system, because a load or an MPC of this or an earlier step uses it:
/// there the node keeps its own (map3dto1d2d_v.f).
pub fn take_mean_displacements(model: &Model, dofs: &DofMap, displacements: &mut [[f64; 3]]) {
    for (node, mean) in means_over_thickness(model, displacements) {
        for (direction, value) in mean.into_iter().enumerate() {
            if !dofs.keeps_own_value(node, direction) {
                displacements[node][direction] = value;
            }
        }
    }
}

/// Sets the value of each original node to the mean over the thickness (map3dto1d2d.f).
pub fn take_mean_over_thickness<const N: usize>(model: &Model, values: &mut [[f64; N]]) {
    for (node, mean) in means_over_thickness(model, values) {
        values[node] = mean;
    }
}

/// For each original node the mean over the elements at the node of the mean over their
/// thickness. As in ccx each corner of a truss counts like a whole element of another family.
fn means_over_thickness<const N: usize>(
    model: &Model,
    values: &[[f64; N]],
) -> BTreeMap<NodeId, [f64; N]> {
    let mut sums: BTreeMap<NodeId, ([f64; N], f64)> = BTreeMap::new();
    for element in model.structural_elements.values() {
        for (local, &node) in element.nodes.iter().enumerate() {
            let (sum, count) = sums.entry(node).or_insert(([0.0; N], 0.0));
            let counted = if element.spec.truss() {
                truss::CORNERS as f64
            } else {
                1.0
            };
            for (expanded, weight) in element.weighted_nodes(local) {
                for (sum, value) in sum.iter_mut().zip(values[expanded]) {
                    *sum += counted * weight * value;
                }
            }
            *count += counted;
        }
    }
    sums.into_iter()
        .map(|(node, (sum, count))| (node, sum.map(|value| value / count)))
        .collect()
}

/// Sets the value of each original node to the sum over its expanded nodes.
fn take_sum_over_thickness(model: &Model, values: &mut [[f64; 3]]) {
    let mut expanded: BTreeMap<NodeId, BTreeSet<NodeId>> = BTreeMap::new();
    for element in model.structural_elements.values() {
        for (local, &node) in element.nodes.iter().enumerate() {
            let nodes = element.weighted_nodes(local);
            let nodes = nodes.into_iter().map(|(node, _)| node);
            expanded.entry(node).or_default().extend(nodes);
        }
    }
    for (node, nodes) in expanded {
        values[node] = std::array::from_fn(|i| nodes.iter().map(|&n| values[n][i]).sum());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::{Deck, DeckSource, read_deck};

    /// The deck with `nodes`, `elements` (cards), thickness 0.5 and a step with `step` cards.
    fn read(nodes: &str, elements: &str, step: &str) -> std::result::Result<Deck, String> {
        let deck = format!(
            "*NODE,NSET=NALL\n{nodes}{elements}*ELSET,ELSET=EALL,GENERATE\n1,9\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n*SOLID SECTION,ELSET=EALL,MATERIAL=M\n0.5\n\
             *STEP\n*STATIC\n{step}*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
    }

    const TRIANGLES: &str = "1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n";
    /// The elements stand in the deck in descending number.
    const TWO_CPE3: &str = "*ELEMENT,TYPE=CPE3\n2,1,3,4\n1,1,2,3\n";

    /// The MPCs as `dependent node.dof = independent node.dof`.
    fn ties(deck: &Deck) -> Vec<String> {
        let equations = deck.equations.as_slice().iter();
        equations
            .map(|equation| {
                let [a, b] = &equation.terms[..] else {
                    panic!("{equation:?}")
                };
                assert_eq!((a.coefficient, b.coefficient), (1.0, -1.0));
                format!("{}.{} = {}.{}", a.node, a.dof, b.node, b.dof)
            })
            .collect()
    }

    #[test]
    fn each_original_node_gets_three_expanded_nodes_by_ascending_number() {
        let deck = read(TRIANGLES, TWO_CPE3, "").unwrap();
        let model = &deck.model;
        assert_eq!(model.nodes.len(), 5 + 12);
        assert_eq!(model.node(5), Some([0.0, 0.0, -0.25]));
        assert_eq!(model.node(6), Some([0.0, 0.0, 0.0]));
        assert_eq!(model.node(7), Some([0.0, 0.0, 0.25]));
        assert_eq!(model.node(16), Some([0.0, 1.0, 0.25]));
        let nodes = |index: usize| {
            (
                model.elements[index].id,
                model.elements[index].nodes.clone(),
            )
        };
        assert_eq!(nodes(0), (2, vec![5, 11, 14, 7, 13, 16]));
        assert_eq!(nodes(1), (1, vec![5, 8, 11, 7, 10, 13]));
    }

    #[test]
    fn a_quadratic_element_takes_the_middle_nodes_of_its_vertices() {
        // The element of suite deck planestrain2, with the nodes ccx 2.24 writes for it.
        let nodes = "1,1,0,0\n2,0,0,0\n3,0,1,0\n4,1,1,0\n5,1,.5,0\n6,.5,1,0\n7,0,.5,0\n8,.5,0,0\n";
        let element = "*ELEMENT,TYPE=CPE8\n1,1,4,3,2,5,6,7,8\n";
        let deck = read(nodes, element, "").unwrap();
        assert_eq!(
            deck.model.elements[0].nodes,
            [
                9, 18, 15, 12, 11, 20, 17, 14, 21, 24, 27, 30, 23, 26, 29, 32, 10, 19, 16, 13
            ]
        );
    }

    #[test]
    fn outer_nodes_are_tied_to_the_middle_and_used_dofs_to_the_original_node() {
        let step = "*BOUNDARY\n1,1,3\n*CLOAD\n3,2,1.\n";
        let deck = read(TRIANGLES, TWO_CPE3, step).unwrap();
        let mut expected = Vec::new();
        // Element 1 first, then what element 2 adds.
        for middle in [6, 9, 12, 15] {
            for outer in [middle - 1, middle + 1] {
                for dof in 1..=3 {
                    expected.push(format!("{outer}.{dof} = {middle}.{dof}"));
                }
            }
        }
        expected.extend(["6.1 = 1.1", "6.2 = 1.2", "12.2 = 3.2"].map(str::to_string));
        assert_eq!(ties(&deck), expected);
        let prescribed = &deck.steps[0].prescribed_displacements;
        let held = [6, 9, 12, 15].map(|node| prescribed.get(&(node, 3)));
        assert_eq!(held, [Some(&0.0); 4]);
        assert_eq!(prescribed.len(), 3 + 4);
    }

    /// Two M3D3 elements in the plane x=0, the elements in descending number; `step` holds the
    /// cards of the step.
    fn membranes(step: &str) -> Deck {
        let deck = format!(
            "*NODE\n1,0,0,0\n2,0,2,0\n3,0,2,2\n4,0,0,2\n\
             *ELEMENT,TYPE=M3D3,ELSET=EALL\n7,1,3,4\n5,1,2,3\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *MEMBRANE SECTION,ELSET=EALL,MATERIAL=M\n0.5\n*STEP\n*STATIC\n{step}*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).expect("deck reads")
    }

    #[test]
    fn each_membrane_at_a_node_gets_its_own_expanded_nodes_by_ascending_element() {
        // As in suite deck membrane1, where the nodes 10 to 21 of ccx 2.24 are those of the
        // four elements at node 1 and the nodes 22 and 23 those of its knot.
        let model = membranes("").model;
        // Node 1: element 5, element 7, the knot; node 2: element 5; and so on.
        assert_eq!(model.elements[0].id, 7);
        assert_eq!(model.elements[0].nodes, [8, 19, 24, 10, 21, 26]);
        assert_eq!(model.elements[1].nodes, [5, 13, 16, 7, 15, 18]);
        assert_eq!(model.nodes.len(), 5 + 8 + 3 + 8 + 3);
        assert_eq!(model.node(5), Some([-0.25, 0.0, 0.0]));
        assert_eq!(model.node(10), Some([0.25, 0.0, 0.0]));
    }

    #[test]
    fn an_original_node_is_the_mean_of_the_outer_nodes_of_each_membrane() {
        let deck = membranes("*BOUNDARY\n2,1,3\n");
        let equations = deck.equations.as_slice();
        assert_eq!(equations.len(), 6 * 3);
        let terms: Vec<_> = (equations[0].terms.iter())
            .map(|t| (t.node, t.dof, t.coefficient))
            .collect();
        assert_eq!(terms, [(5, 1, 1.0), (7, 1, 1.0), (1, 1, -2.0)]);
        assert_eq!(deck.steps[0].prescribed_displacements.len(), 3);
    }

    #[test]
    fn the_middle_of_a_quadratic_membrane_follows_a_held_node_that_it_has_alone() {
        let deck = |step: &str| {
            let deck = format!(
                "*NODE\n1,0,0\n2,2,0\n3,2,2\n4,0,2\n5,1,0\n6,2,1\n7,1,1\n8,1,2\n9,0,1\n\
                 *ELEMENT,TYPE=M3D6,ELSET=EALL\n1,1,2,3,5,6,7\n2,1,3,4,7,8,9\n\
                 *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
                 *MEMBRANE SECTION,ELSET=EALL,MATERIAL=M\n0.5\n*STEP\n*STATIC\n{step}*END STEP\n"
            );
            let source = DeckSource::in_memory([("job.inp", deck)]);
            read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
        };
        // Node 1 is in both elements, node 5 is a midside node.
        let held = deck("*BOUNDARY\n1,1,3\n2,3,3\n5,1,3\n").unwrap();
        let middle = held.model.structural_elements[&0].expanded[1][MIDDLE];
        let tied: Vec<_> = held.equations.as_slice()[12 * 3..].iter().collect();
        assert_eq!(tied.len(), 1);
        let terms = tied[0].terms.iter().map(|t| (t.node, t.dof, t.coefficient));
        assert_eq!(terms.collect::<Vec<_>>(), [(middle, 3, 1.0), (2, 3, -1.0)]);

        let later = deck("*END STEP\n*STEP\n*STATIC\n*BOUNDARY\n2,3,3\n");
        let error = later.map(|_| ()).unwrap_err();
        assert!(error.contains("node 2"), "{error}");
    }

    /// Two T3D2 elements like those of suite deck truss, in descending number.
    fn trusses() -> Deck {
        let nodes = "1,0,0,0\n2,5,0,5\n3,0,0,10\n";
        read(nodes, "*ELEMENT,TYPE=T3D2\n2,2,3\n1,1,2\n", "").unwrap()
    }

    #[test]
    fn each_truss_at_a_node_gets_its_own_corners_by_ascending_element() {
        // The nodes of the solids are those ccx 2.24 writes for suite deck truss. The area
        // of 0.5 here is not that of the deck.
        let model = trusses().model;
        let corners = |id: usize| model.elements[model.element_index[&id]].mesh_nodes();
        assert_eq!(corners(1), [4, 13, 14, 5, 7, 16, 15, 6]);
        assert_eq!(corners(2), [22, 31, 32, 23, 25, 34, 33, 24]);
        // Four cross-sections of eight nodes and a rotation node, then the mode nodes.
        assert_eq!(model.nodes.len(), 4 + 4 * 9 + 6);
        assert_eq!(model.node(4), Some([0.25, -0.5 * 0.5_f64.sqrt(), -0.25]));
    }

    #[test]
    fn the_corners_of_a_truss_have_the_original_node_as_their_mean_and_do_not_turn() {
        let deck = trusses();
        let equations = deck.equations.as_slice();
        assert_eq!(equations.len(), 4 * 4);
        let mean = &equations[1];
        let terms = mean.terms.iter().map(|t| (t.node, t.dof, t.coefficient));
        assert_eq!(
            terms.collect::<Vec<_>>(),
            [
                (4, 2, 1.0),
                (5, 2, 1.0),
                (6, 2, 1.0),
                (7, 2, 1.0),
                (1, 2, -4.0)
            ]
        );
        // A rotation about the axis breaks the MPC, one about another does not.
        let rotation = &equations[3];
        let violation = |axis: [f64; 3]| -> f64 {
            let terms = rotation.terms.iter();
            let values = terms.map(|t| {
                let x = deck.model.node(t.node).unwrap();
                let turned = crate::material::cross(axis, x);
                t.coefficient * turned[t.dof - 1]
            });
            values.sum()
        };
        assert!(violation([1.0, 0.0, 1.0]).abs() > 1.0);
        assert!(violation([1.0, 0.0, -1.0]).abs() < 1e-12);
        assert!(violation([0.0, 1.0, 0.0]).abs() < 1e-12);
    }

    /// The MPCs that the expansion gives one element, as `node.dof` with their signs.
    fn signed_ties(element: &str) -> Vec<String> {
        let nodes = "1,0,0,0\n2,2,0,0\n3,0,2,0\n4,1,0,0\n5,1,1,0\n6,0,1,0\n";
        let deck = read(nodes, &format!("*ELEMENT,TYPE={element}\n"), "").unwrap();
        let equations = deck.equations.as_slice().iter();
        let terms = equations.map(|equation| {
            let terms = equation.terms.iter();
            let terms = terms.map(|t| format!("{:+}*{}.{}", t.coefficient, t.node, t.dof));
            terms.collect::<Vec<_>>().join(" ")
        });
        terms.collect()
    }

    #[test]
    fn linear_plane_stress_elements_stretch_symmetrically_over_the_thickness() {
        let ties = signed_ties("CPS3\n1,1,2,3");
        assert_eq!(
            ties[..5],
            [
                "+1*7.1 -1*8.1",
                "+1*7.2 -1*8.2",
                "+1*7.3 +1*9.3",
                "+1*9.1 -1*8.1",
                "+1*9.2 -1*8.2",
            ]
        );
        assert_eq!(ties.len(), 3 * 5);
    }

    #[test]
    fn quadratic_plane_stress_elements_are_free_over_the_thickness() {
        let ties = signed_ties("CPS6\n1,1,2,3,4,5,6");
        assert_eq!(ties.len(), 6 * 4);
        assert!(ties.iter().all(|tie| !tie.contains(".3")), "{ties:?}");
    }

    #[test]
    fn an_axisymmetric_element_becomes_a_wedge_of_two_degrees_whose_sides_turn_with_the_middle() {
        let nodes = "1,2,0,0\n2,3,0,0\n3,2,1,0\n";
        // The thickness of the section, 0.5, has no effect.
        let deck = read(nodes, "*ELEMENT,TYPE=CAX3\n1,1,2,3\n", "").unwrap();
        // cos and sin of 1 degree.
        let (cos, sin) = (0.999_847_695_156_391_2, 0.017_452_406_437_283_51);
        for (node, expected) in [
            (4, [2.0 * cos, 0.0, -2.0 * sin]),
            (5, [2.0, 0.0, 0.0]),
            (6, [2.0 * cos, 0.0, 2.0 * sin]),
            (9, [3.0 * cos, 0.0, 3.0 * sin]),
            (12, [2.0 * cos, 1.0, 2.0 * sin]),
        ] {
            let at = deck.model.node(node).unwrap();
            for (actual, expected) in at.into_iter().zip(expected) {
                assert!((actual - expected).abs() < 1e-14, "node {node}: {at:?}");
            }
        }
        // The side nodes 4 and 6 move with node 5 along the radius in their plane.
        let expected = [
            ((4, 1), (5, 1), -cos),
            ((4, 2), (5, 2), -1.0),
            ((4, 3), (5, 1), sin),
            ((6, 1), (5, 1), -cos),
            ((6, 2), (5, 2), -1.0),
            ((6, 3), (5, 1), -sin),
        ];
        let equations = deck.equations.as_slice();
        assert_eq!(equations.len(), 3 * expected.len());
        for (equation, (dependent, independent, coefficient)) in equations.iter().zip(expected) {
            let [a, b] = &equation.terms[..] else {
                panic!("{equation:?}")
            };
            assert_eq!(((a.node, a.dof), a.coefficient), (dependent, 1.0));
            assert_eq!((b.node, b.dof), independent);
            assert!((b.coefficient - coefficient).abs() < 1e-14, "{equation:?}");
        }
        let held = &deck.steps[0].prescribed_displacements;
        let held: Vec<_> = held.keys().copied().collect();
        assert_eq!(held, [(5, 3), (8, 3), (11, 3)]);
    }

    #[test]
    fn elements_share_expanded_nodes_where_their_thickness_is_the_same() {
        // Elements 1 and 3 are 0.5 thick, element 2 is 0.7.
        let deck = format!(
            "*NODE\n{TRIANGLES}5,-1,1,0\n{TWO_CPE3}3,1,4,5\n\
             *ELSET,ELSET=THIN\n1,3\n*ELSET,ELSET=THICK\n2\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n*SOLID SECTION,ELSET=THIN,MATERIAL=M\n0.5\n\
             *SOLID SECTION,ELSET=THICK,MATERIAL=M\n0.7\n\
             *STEP\n*STATIC\n*CLOAD\n1,1,1.\n2,1,1.\n*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        let deck = read_deck(&source, "job.inp", &mut Vec::new()).unwrap();
        let model = &deck.model;
        let nodes = |id: usize| model.elements[model.element_index[&id]].nodes.clone();
        // As in ccx the highest element at a node gets the first numbers: at node 1 element
        // 3, whose nodes element 1 shares, then element 2.
        assert_eq!(nodes(1), [6, 12, 18, 8, 14, 20]);
        assert_eq!(nodes(2), [9, 15, 24, 11, 17, 26]);
        assert_eq!(nodes(3), [6, 21, 27, 8, 23, 29]);
        assert_eq!(model.node(8), Some([0.0, 0.0, 0.25]));
        assert_eq!(model.node(11), Some([0.0, 0.0, 0.35]));
        // Nodes 1, 3 and 4 join elements of both thicknesses, node 2 only has a load.
        let ties = ties(&deck);
        let to_original = ties.iter().filter(|tie| {
            let (_, to) = tie.split_once(" = ").unwrap();
            ["1.", "2.", "3.", "4.", "5."]
                .iter()
                .any(|n| to.starts_with(n))
        });
        let to_original: Vec<&str> = to_original.map(String::as_str).collect();
        assert_eq!(
            to_original,
            [
                "7.1 = 1.1",
                "7.2 = 1.2",
                "10.1 = 1.1",
                "10.2 = 1.2", //
                "16.1 = 3.1",
                "16.2 = 3.2",
                "19.1 = 3.1",
                "19.2 = 3.2", //
                "22.1 = 4.1",
                "22.2 = 4.2",
                "25.1 = 4.1",
                "25.2 = 4.2", //
                "13.1 = 2.1",
            ]
        );
    }

    /// Reads two CPE3 elements whose section has NODAL THICKNESS, and cards after it.
    fn read_with_nodal_thickness(cards: &str) -> std::result::Result<Deck, String> {
        let deck = format!(
            "*NODE,NSET=NALL\n{TRIANGLES}{TWO_CPE3}*ELSET,ELSET=EALL\n1,2\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *SOLID SECTION,ELSET=EALL,MATERIAL=M,NODAL THICKNESS\n{cards}\
             *STEP\n*STATIC\n*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
    }

    #[test]
    fn the_thickness_can_vary_from_node_to_node() {
        let deck = read_with_nodal_thickness("*NODAL THICKNESS\nNALL,0.2\n3,0.4\n").unwrap();
        let model = &deck.model;
        // Both elements have the same thickness at each node, so they share all nodes.
        assert_eq!(model.nodes.len(), 5 + 12);
        assert_eq!(model.node(7), Some([0.0, 0.0, 0.1]));
        assert_eq!(model.node(13), Some([1.0, 1.0, 0.2]));
    }

    #[test]
    fn a_node_without_its_nodal_thickness_is_an_error() {
        for cards in [
            "*NODAL THICKNESS\n1,.2\n2,.2\n4,.2\n",
            "*NODAL THICKNESS\nNALL,.2\n3,0.\n",
        ] {
            let error = read_with_nodal_thickness(cards).unwrap_err();
            assert!(error.contains("node 3 of the CPE3 element"), "{error}");
            assert!(error.contains("*NODAL THICKNESS"), "{error}");
        }
    }

    #[test]
    fn unsupported_uses_of_nodal_thickness_are_errors() {
        let cases = [
            ("0.5\n*NODAL THICKNESS\nNALL,.2\n", "data line"),
            ("*NODAL THICKNESS\nNALL,.2,.2\n", "second thickness"),
            ("*NODAL THICKNESS,DIRECTION=1\nNALL,.2\n", "DIRECTION"),
            ("*NODAL THICKNESS\nNONE,.2\n", "node set NONE"),
            ("*NODAL THICKNESS\n77,.2\n", "node 77"),
        ];
        for (cards, expected) in cases {
            let error = read_with_nodal_thickness(cards).unwrap_err();
            assert!(error.contains(expected), "{error}");
        }
    }

    #[test]
    fn original_nodes_get_the_mean_displacement_and_the_sum_of_the_forces() {
        let deck = read(TRIANGLES, TWO_CPE3, "").unwrap();
        let mut displacements = vec![[0.0; 3]; deck.model.nodes.len()];
        displacements[5] = [1.0, 2.0, 3.0];
        displacements[6] = [100.0; 3];
        displacements[7] = [3.0, 4.0, -3.0];
        let mut forces = displacements.clone();
        take_mean_over_thickness(&deck.model, &mut displacements);
        take_sum_over_thickness(&deck.model, &mut forces);
        assert_eq!(displacements[1], [2.0, 3.0, 0.0]);
        assert_eq!(forces[1], [4.0, 6.0, 0.0]);
    }

    #[test]
    fn quadratic_elements_weigh_the_thickness_by_simpson_at_their_vertices() {
        let nodes = "1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,.5,0,0\n6,1,.5,0\n7,.5,1,0\n8,0,.5,0\n";
        let deck = read(nodes, "*ELEMENT,TYPE=CPE8\n1,1,2,3,4,5,6,7,8\n", "").unwrap();
        // Vertex 1 has the expanded nodes 9 to 11, midside node 5 the nodes 21 to 23.
        let mut values = vec![[0.0; 1]; deck.model.nodes.len()];
        for first in [9, 21] {
            values[first] = [6.0];
            values[first + 1] = [12.0];
            values[first + 2] = [30.0];
        }
        take_mean_over_thickness(&deck.model, &mut values);
        assert!((values[1][0] - 14.0).abs() < 1e-12, "{values:?}");
        assert_eq!(values[5], [18.0]);
    }

    #[test]
    fn elements_that_share_expanded_nodes_count_their_forces_once() {
        let deck = read(TRIANGLES, TWO_CPE3, "").unwrap();
        // Both elements have the original nodes 1 and 3, with the same expanded nodes.
        let mut forces = vec![[1.0; 3]; deck.model.nodes.len()];
        take_sum_over_thickness(&deck.model, &mut forces);
        assert_eq!(forces[1..=4], [[2.0; 3]; 4]);
    }

    #[test]
    fn an_original_node_keeps_its_displacement_where_it_is_an_unknown() {
        let step = "*BOUNDARY\n1,1,2\n*CLOAD\n3,2,0.\n";
        let deck = read(TRIANGLES, TWO_CPE3, step).unwrap();
        let dofs = DofMap::new(&deck.model, &deck.equations, &deck.steps[0]).unwrap();
        let mut displacements = vec![[5.0; 3]; deck.model.nodes.len()];
        displacements[1..=4].fill([7.0; 3]);
        take_mean_displacements(&deck.model, &dofs, &mut displacements);
        assert_eq!(displacements[1], [5.0; 3], "prescribed");
        assert_eq!(displacements[2], [5.0; 3], "not in the system");
        assert_eq!(displacements[3], [5.0, 7.0, 5.0], "loaded in y");
    }
}
