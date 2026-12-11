//! The expansion of structural elements (ccx gen3delem.f): each one is replaced by a solid
//! element on expanded nodes, tied by MPCs to its original nodes, before anything is solved.
//! The solver sees solids only; [`take_original_results`] brings its results back.

mod beam;
mod knot;
mod membrane;
mod results;
mod rotations;
mod section_forces;
mod shell;
mod truss;

use std::collections::{BTreeMap, BTreeSet};

pub use results::{take_mean_displacements, take_mean_over_thickness, take_original_results};
pub use section_forces::take_section_forces;
pub use shell::add_shell_orientations;

use crate::constraints::Equations;
use crate::elements::{Family, StructuralSpec};
use crate::error::{Error, Result};
use crate::model::{
    Dof, Element, ElementId, Equation, EquationTerm, ExpandedNodes, Layers, Model, NodeId, Step,
    StructuralElement,
};
use beam::BeamGroup;
use knot::{Knot, Knots};
use membrane::MembranePlace;
use shell::ShellGroup;
use truss::CrossSection;

/// Thicknesses that differ by less are the same (gen3dnor.f).
const SAME_THICKNESS: f64 = 1e-10;

/// Expands the structural elements of a deck whose cards are all read. Elements keep their
/// ids and places in the model; the MPCs come after those of the deck. Returns warnings.
pub fn expand(
    model: &mut Model,
    equations: &mut Equations,
    steps: &mut [Step],
) -> Result<Vec<String>> {
    if model.structural_elements.is_empty() {
        return Ok(Vec::new());
    }
    check_other_elements(model)?;
    check_lies_in_plane(model)?;
    check_families(model)?;
    let membranes = membrane::places(model)?;
    let shells = shell::groups(model)?;
    let sections = truss::cross_sections(model)?;
    let beams = beam::groups(model)?;
    let (joints, knots) = number_expanded_nodes(model, &membranes, &shells, &sections, &beams);
    knot::move_rotations(&knots, steps);
    knot::tie(model, equations, &knots, steps)?;
    let warnings = rotations::turn_expanded_nodes(model, equations, steps)?;
    mark_unused_original_dofs(model, equations, &joints, &knots, steps);
    replace_by_solids(model);
    tie_joints(equations, &joints)?;
    tie_outer_nodes(model, equations)?;
    tie_original_nodes(model, equations, steps)?;
    membrane::tie_middles(model, equations, steps)?;
    shell::tie_original_nodes(model, equations, &knots, steps)?;
    beam::tie_original_nodes(model, equations, &knots, steps)?;
    truss::tie_corners(model, equations, &sections, steps)?;
    hold_middles_in_plane(model, steps);
    Ok(warnings)
}

/// Fails on elements that are not handled in a deck with structural elements.
fn check_other_elements(model: &Model) -> Result<()> {
    if let Some(id) = model.coupling_elements.keys().min() {
        return Err(Error::Model(format!(
            "the DCOUP3D element {id} in a deck with structural elements is not supported"
        )));
    }
    let mut families: BTreeMap<NodeId, &'static StructuralSpec> = BTreeMap::new();
    for element in model.structural_elements.values() {
        for &node in &element.nodes {
            families.insert(node, element.spec);
        }
    }
    for element in solid_elements(model) {
        for node in &element.nodes {
            let spec = families.get(node);
            if let Some(spec) =
                spec.filter(|spec| !matches!(spec.family, Family::Shell | Family::Beam))
            {
                return Err(Error::Model(format!(
                    "node {node} of the solid element {} also belongs to a {} element, which is \
                     not supported",
                    element.id, spec.label
                )));
            }
        }
    }
    Ok(())
}

/// The elements of the deck that are no structural elements.
fn solid_elements(model: &Model) -> impl Iterator<Item = &Element> {
    let elements = model.elements.iter().enumerate();
    let solids = elements.filter(|(index, _)| !model.structural_elements.contains_key(index));
    solids.map(|(_, element)| element)
}

fn elements_2d(model: &Model) -> impl Iterator<Item = &StructuralElement> {
    let elements = model.structural_elements.values();
    elements.filter(|element| element.spec.family.is_2d())
}

fn check_lies_in_plane(model: &Model) -> Result<()> {
    let elements = model.structural_elements.iter();
    for (&index, element) in elements.filter(|(_, element)| element.spec.family.is_2d()) {
        for &node in &element.nodes {
            let [_, _, z] = model.node(node).expect("validated node");
            if z != 0.0 {
                return Err(Error::Model(format!(
                    "node {node} of the {} element {} has z={z}, but 2D elements must lie in \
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

/// Fails on elements of different families at a node that ccx does not join there.
fn check_families(model: &Model) -> Result<()> {
    let mut first_at: BTreeMap<NodeId, &StructuralElement> = BTreeMap::new();
    let (trusses, others): (Vec<_>, Vec<_>) = (model.structural_elements.values())
        .partition(|element| element.spec.family == Family::Truss);
    for element in others.into_iter().chain(trusses) {
        for &node in &element.nodes {
            let first = first_at.entry(node).or_insert(element).spec;
            if !may_meet(first.family, element.spec.family) {
                return Err(Error::Model(format!(
                    "{} and {} elements share node {node}, which is not supported",
                    first.label, element.spec.label
                )));
            }
        }
    }
    Ok(())
}

/// Whether elements of the two families may share an original node. Of different families
/// they have expanded nodes of their own there (gen3dnor.f), tied by a knot where a shell or
/// beam is one of them.
fn may_meet(a: Family, b: Family) -> bool {
    use Family::*;
    match (a, b) {
        (PlaneStrain, PlaneStrain) | (Membrane, Membrane) => true,
        (Shell, Shell) | (Beam, Beam) | (Truss, Truss) => true,
        (Shell | Truss, Beam) | (Beam, Shell | Truss) => true,
        (PlaneStress | Axisymmetric, PlaneStress | Axisymmetric) => true,
        (PlaneStrain, PlaneStress | Axisymmetric) => false,
        (PlaneStress | Axisymmetric, PlaneStrain) => false,
        (Membrane | Shell | Beam, _) | (_, Membrane | Shell | Beam) => false,
        (Truss, other) | (other, Truss) => other.is_2d(),
    }
}

/// Where 2D elements that have expanded nodes of their own, or a truss and 2D elements, meet.
struct Joint {
    original: NodeId,
    /// The middle node of each group of 2D elements that shares its expanded nodes.
    middles: Vec<NodeId>,
}

/// Makes the expanded nodes: per original node, by ascending id, three new ids from the
/// highest id of the deck on, also where no solid uses the middle one (gen3dnor.f). 2D
/// elements that differ at a node get their own, the highest element first; the others share
/// them. Membranes do not: at a node of several membranes each one has its own, by ascending
/// element id. Shells share them, or each group of them has its own. Beams share eight, or
/// each group of them has its own; each truss has its own, in one order with the beams. Where
/// shells or beams have more than one group, or meet a truss, a knot follows. Returns the
/// joints and the knots.
fn number_expanded_nodes(
    model: &mut Model,
    membranes: &BTreeMap<NodeId, Vec<MembranePlace>>,
    shells: &BTreeMap<NodeId, Vec<ShellGroup>>,
    sections: &BTreeMap<NodeId, Vec<CrossSection>>,
    beams: &BTreeMap<NodeId, Vec<BeamGroup>>,
) -> (Vec<Joint>, Knots) {
    let places = places_2d(model);
    let mut layers: BTreeMap<Place, Layers> = BTreeMap::new();
    let mut section_nodes: BTreeMap<Place, [NodeId; 8]> = BTreeMap::new();
    let mut joints = Vec::new();
    let mut knots = Knots::new();
    let most_layers = shell::most_layers(model);
    for node in original_nodes(model) {
        let mut middles = Vec::new();
        if let Some(places) = places.get(&node) {
            middles = add_2d_nodes(model, node, places, &mut layers);
        }
        let sections = sections.get(&node).map_or(&[][..], Vec::as_slice);
        let beams = beams.get(&node).map_or(&[][..], Vec::as_slice);
        if beams.is_empty() && middles.len() + sections.len() > 1 {
            joints.push(Joint {
                original: node,
                middles,
            });
        }
        if let Some(places) = membranes.get(&node) {
            membrane::add_nodes(model, node, places, &mut layers);
        }
        let shells = shells.get(&node).map_or(&[][..], Vec::as_slice);
        let mut tied: Vec<NodeId> = shells
            .iter()
            .flat_map(|group| group.add_nodes(model, node, most_layers, &mut layers))
            .collect();
        for piece in in_beam_order(beams, sections) {
            match piece {
                BeamPiece::Beams(group) => {
                    tied.extend(group.add_nodes(model, node, &mut section_nodes));
                }
                BeamPiece::Truss(section) => {
                    section_nodes.insert(section.place, section.add_nodes(model));
                }
            }
        }
        let groups = shells.len() + beams.len() + sections.len();
        if !(shells.is_empty() && beams.is_empty()) && groups > 1 {
            let line = if beams.is_empty() {
                shell::common_normal(shells)
            } else {
                None
            };
            let with_beams = !beams.is_empty();
            knots.insert(node, Knot::add_nodes(model, node, tied, line, with_beams));
        }
    }
    for (&index, element) in &mut model.structural_elements {
        let places = (0..element.nodes.len()).map(|local| (index, local));
        element.expanded = match element.spec.family {
            Family::Truss | Family::Beam => {
                ExpandedNodes::CrossSections(places.map(|place| section_nodes[&place]).collect())
            }
            Family::PlaneStrain
            | Family::PlaneStress
            | Family::Axisymmetric
            | Family::Membrane
            | Family::Shell => ExpandedNodes::Layers(places.map(|place| layers[&place]).collect()),
        };
    }
    (joints, knots)
}

/// A group of beams or a truss at a node.
enum BeamPiece<'a> {
    Beams(&'a BeamGroup),
    Truss(&'a CrossSection),
}

/// The groups of beams and the trusses at a node in the order of their expanded nodes: the
/// groups whose second direction `*NORMAL` gives first, then by ascending element id of the
/// truss or the reference of the group (gen3dnor.f).
fn in_beam_order<'a>(beams: &'a [BeamGroup], sections: &'a [CrossSection]) -> Vec<BeamPiece<'a>> {
    let (given, others): (Vec<&BeamGroup>, Vec<&BeamGroup>) =
        beams.iter().partition(|group| group.given);
    let mut by_id: Vec<(ElementId, BeamPiece)> = others
        .into_iter()
        .map(|group| (group.reference, BeamPiece::Beams(group)))
        .chain(sections.iter().map(|s| (s.element, BeamPiece::Truss(s))))
        .collect();
    by_id.sort_by_key(|&(id, _)| id);
    let given = given.into_iter().map(BeamPiece::Beams);
    given
        .chain(by_id.into_iter().map(|(_, piece)| piece))
        .collect()
}

/// Makes the expanded nodes of the 2D elements at `node`, whose places there are `places`.
/// Returns the middle node of each group of them that shares its expanded nodes.
fn add_2d_nodes(
    model: &mut Model,
    node: NodeId,
    places: &[Place],
    expanded: &mut BTreeMap<Place, Layers>,
) -> Vec<NodeId> {
    let at = model.node(node).expect("validated node");
    let mut groups: Vec<Place> = Vec::new();
    for &place in places {
        let mut firsts = groups.iter();
        let layers = match firsts.find(|&&first| shares_expanded_nodes(model, first, place)) {
            Some(first) => expanded[first],
            None => {
                groups.push(place);
                let half = 0.5 * thickness_at(model, place);
                if model.structural_elements[&place.0].spec.family == Family::Axisymmetric {
                    add_wedge_layers(model, at, half)
                } else {
                    add_layers(model, at, [0.0, 0.0, half])
                }
            }
        };
        expanded.insert(place, layers);
    }
    groups.iter().map(|place| expanded[place].middle).collect()
}

/// For each node of 2D elements its places in them, by descending element id.
fn places_2d(model: &Model) -> BTreeMap<NodeId, Vec<Place>> {
    let mut places: BTreeMap<NodeId, Vec<Place>> = BTreeMap::new();
    for (index, element) in by_element_id(model).into_iter().rev() {
        if !element.spec.family.is_2d() {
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

/// Whether two 2D elements share their expanded nodes at a node.
fn shares_expanded_nodes(model: &Model, a: Place, b: Place) -> bool {
    let family = |(index, _): Place| model.structural_elements[&index].spec.family;
    let difference = thickness_at(model, a) - thickness_at(model, b);
    family(a) == family(b) && difference.abs() < SAME_THICKNESS
}

/// The middle node of each group at a joint moves with the original node in the plane
/// (gen3dnor.f).
fn tie_joints(equations: &mut Equations, joints: &[Joint]) -> Result<()> {
    for joint in joints {
        for &middle in &joint.middles {
            for dof in 1..=2 {
                tie(equations, middle, joint.original, dof)?;
            }
        }
    }
    Ok(())
}

/// The bottom, middle and top node at `at`; `offset` leads from the middle to the top.
fn add_layers(model: &mut Model, at: [f64; 3], offset: [f64; 3]) -> Layers {
    let [bottom, middle, top] = [-1.0, 0.0, 1.0]
        .map(|side| model.add_node(std::array::from_fn(|i| at[i] + side * offset[i])));
    Layers {
        bottom,
        middle,
        top,
    }
}

/// The bottom, middle and top node at `at` of a wedge about the y axis, its sides at the angle
/// `half` from the middle (gen3dfrom2d.f).
fn add_wedge_layers(model: &mut Model, [x, y, _]: [f64; 3], half: f64) -> Layers {
    let (sin, cos) = half.sin_cos();
    let [bottom, middle, top] =
        [[x * cos, y, -x * sin], [x, y, 0.0], [x * cos, y, x * sin]].map(|at| model.add_node(at));
    Layers {
        bottom,
        middle,
        top,
    }
}

/// An original node of an element: the index of the element and the place of the node in it.
type Place = (usize, usize);

/// The structural elements with their indices, by ascending element id.
fn by_element_id(model: &Model) -> Vec<(usize, &StructuralElement)> {
    let elements = model.structural_elements.iter();
    let mut elements: Vec<_> = elements.map(|(&index, element)| (index, element)).collect();
    elements.sort_by_key(|&(index, _)| model.elements[index].id);
    elements
}

/// Gives each structural element the nodes of its solid.
fn replace_by_solids(model: &mut Model) {
    for (&index, element) in &model.structural_elements {
        model.elements[index].nodes = match &element.expanded {
            ExpandedNodes::Layers(layers) => layered_solid_nodes(element.spec, layers),
            ExpandedNodes::CrossSections(sections) => truss::solid_nodes(element.spec, sections),
        };
    }
}

/// The nodes of the solid of a 2D element, a membrane, a shell or a layer of one, in its order (gen3dfrom2d.f).
pub fn layered_solid_nodes(spec: &StructuralSpec, layers: &[Layers]) -> Vec<NodeId> {
    let (vertices, midsides) = layers.split_at(spec.vertices);
    let mut nodes: Vec<NodeId> = vertices.iter().map(|at| at.bottom).collect();
    nodes.extend(vertices.iter().map(|at| at.top));
    if spec.quadratic() {
        nodes.extend(midsides.iter().map(|at| at.bottom));
        nodes.extend(midsides.iter().map(|at| at.top));
        nodes.extend(vertices.iter().map(|at| at.middle));
    }
    nodes
}

/// Ties the bottom and top nodes of 2D elements and membranes by MPCs. Where elements share
/// expanded nodes, they are tied once.
fn tie_outer_nodes(model: &Model, equations: &mut Equations) -> Result<()> {
    for (_, element) in by_element_id(model) {
        match element.spec.family {
            Family::PlaneStrain => tie_plane_strain(element, equations)?,
            Family::PlaneStress => tie_plane_stress(element, equations)?,
            Family::Axisymmetric => tie_wedge_sides(element, equations)?,
            Family::Membrane => membrane::tie_original_nodes(element, equations)?,
            Family::Shell | Family::Truss | Family::Beam => {}
        }
    }
    Ok(())
}

/// The bottom and top nodes move with the middle one (gen3dfrom2d.f).
fn tie_plane_strain(element: &StructuralElement, equations: &mut Equations) -> Result<()> {
    for layers in element.expanded.layers() {
        for outer in [layers.bottom, layers.top] {
            for dof in 1..=3 {
                tie(equations, outer, layers.middle, dof)?;
            }
        }
    }
    Ok(())
}

/// The bottom and top nodes move with the middle one in the plane (gen3dfrom2d.f). Linear
/// elements have no middle nodes to hold them in place over the thickness: their bottom and
/// top nodes move by opposite amounts.
fn tie_plane_stress(element: &StructuralElement, equations: &mut Equations) -> Result<()> {
    for &Layers {
        bottom,
        middle,
        top,
    } in element.expanded.layers()
    {
        for dof in 1..=2 {
            tie(equations, bottom, middle, dof)?;
        }
        if !element.spec.quadratic() {
            add_tie(equations, (bottom, 3, 1.0), (top, 3, 1.0))?;
        }
        for dof in 1..=2 {
            tie(equations, top, middle, dof)?;
        }
    }
    Ok(())
}

/// The sides of the wedge take the radial displacement of the middle in their own planes
/// (gen3dfrom2d.f); the middle has none across.
fn tie_wedge_sides(element: &StructuralElement, equations: &mut Equations) -> Result<()> {
    let (sin, cos) = (0.5 * element.thickness[0]).sin_cos();
    for layers in element.expanded.layers() {
        let middle = layers.middle;
        for (side, sin) in [(layers.bottom, -sin), (layers.top, sin)] {
            add_tie(equations, (side, 1, 1.0), (middle, 1, -cos))?;
            add_tie(equations, (side, 2, 1.0), (middle, 2, -1.0))?;
            add_tie(equations, (side, 3, 1.0), (middle, 1, -sin))?;
        }
    }
    Ok(())
}

/// The middle nodes of 2D elements stay in the plane in every step.
fn hold_middles_in_plane(model: &Model, steps: &mut [Step]) {
    for step in steps {
        for layers in elements_2d(model).flat_map(|element| element.expanded.layers()) {
            let held = (layers.middle, 3);
            step.prescribed_displacements.insert(held, 0.0);
        }
    }
}

/// The middle node moves with the original node in the in-plane DOFs that a boundary
/// condition, a load or an `*EQUATION` uses (gen3dboun.f, gen3dmpc.f, gen3dforc.f). ccx ties
/// them step by step, here they are tied from the first step on: until a step uses it, such
/// a DOF of the original node follows the middle node.
fn tie_original_nodes(model: &Model, equations: &mut Equations, steps: &[Step]) -> Result<()> {
    let mut middle: BTreeMap<NodeId, NodeId> = BTreeMap::new();
    for element in elements_2d(model) {
        for (&node, layers) in element.nodes.iter().zip(element.expanded.layers()) {
            middle.insert(node, layers.middle);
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

/// Notes in each step the DOFs of original nodes of 2D elements, shells and beams that only a
/// later step uses. Those in an `*EQUATION`, of the joints, knots and solid elements are used
/// from the start.
fn mark_unused_original_dofs(
    model: &Model,
    equations: &Equations,
    joints: &[Joint],
    knots: &Knots,
    steps: &mut [Step],
) {
    let mut tied_dofs: BTreeMap<NodeId, Dof> = BTreeMap::new();
    for element in model.structural_elements.values() {
        let dofs = match element.spec.family {
            Family::PlaneStrain | Family::PlaneStress | Family::Axisymmetric => 2,
            Family::Shell | Family::Beam => 3,
            Family::Membrane | Family::Truss => continue,
        };
        tied_dofs.extend(element.nodes.iter().map(|&node| (node, dofs)));
    }
    let is_tied = |&(node, dof): &(NodeId, Dof)| tied_dofs.get(&node).is_some_and(|&n| dof <= n);
    let used_by = |step: &Step| -> Vec<(NodeId, Dof)> {
        let boundaries = step.prescribed_displacements.keys();
        let used = boundaries.chain(step.concentrated_loads.keys()).copied();
        used.filter(is_tied).collect()
    };
    let terms = equations.as_slice().iter().flat_map(|e| &e.terms);
    let joined = joints
        .iter()
        .flat_map(|joint| [(joint.original, 1), (joint.original, 2)]);
    let in_solids = solid_elements(model).flat_map(|element| &element.nodes);
    let in_all_directions = in_solids
        .chain(knots.keys())
        .flat_map(|&node| (1..=3).map(move |dof| (node, dof)));
    let terms = terms.map(|term| (term.node, term.dof));
    let mut used: BTreeSet<_> = terms.chain(joined).chain(in_all_directions).collect();
    let mut unused: BTreeSet<_> = steps.iter().flat_map(used_by).collect();
    for step in steps {
        used.extend(used_by(step));
        unused.retain(|dof| !used.contains(dof));
        step.unused_original_dofs = unused.clone();
    }
}

/// Ties `dof` of `node` to that of `to` by an MPC, unless an MPC has it as dependent DOF.
fn tie(equations: &mut Equations, node: NodeId, to: NodeId, dof: Dof) -> Result<()> {
    add_tie(equations, (node, dof, 1.0), (to, dof, -1.0))
}

/// A term of an MPC: node, DOF and coefficient.
type Term = (NodeId, Dof, f64);

/// Adds the MPC that the sum of two terms is zero, unless an MPC has the DOF of the first one
/// as dependent DOF.
fn add_tie(equations: &mut Equations, dependent: Term, independent: Term) -> Result<()> {
    if equations.is_dependent(dependent.0, dependent.1) {
        return Ok(());
    }
    add_mpc(equations, [dependent, independent])
}

/// Adds the MPC that the mean of `dof` of `nodes` is that of `original`, or zero.
fn tie_mean(
    equations: &mut Equations,
    nodes: &[NodeId],
    original: Option<NodeId>,
    dof: Dof,
) -> Result<()> {
    let count = nodes.len() as f64;
    let nodes = nodes.iter().map(|&node| (node, dof, 1.0));
    add_mpc(
        equations,
        nodes.chain(original.map(|node| (node, dof, -count))),
    )
}

/// Adds the MPC that the sum of the terms is zero; the first one has the dependent DOF.
fn add_mpc(equations: &mut Equations, terms: impl IntoIterator<Item = Term>) -> Result<()> {
    let terms = terms
        .into_iter()
        .map(|(node, dof, coefficient)| EquationTerm {
            node,
            dof,
            coefficient,
        });
    let equation = Equation::homogeneous(terms.collect());
    equations.push(equation).map_err(Error::Model)
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};

    /// The deck with `nodes`, `elements` (cards), thickness 0.5 and a step with `step` cards.
    pub(super) fn read(
        nodes: &str,
        elements: &str,
        step: &str,
    ) -> std::result::Result<Deck, String> {
        let deck = format!(
            "*NODE,NSET=NALL\n{nodes}{elements}*ELSET,ELSET=EALL,GENERATE\n1,9\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n*SOLID SECTION,ELSET=EALL,MATERIAL=M\n0.5\n\
             *STEP\n*STATIC\n{step}*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
    }

    pub(super) const TRIANGLES: &str = "1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n";
    /// The elements stand in the deck in descending number.
    pub(super) const TWO_CPE3: &str = "*ELEMENT,TYPE=CPE3\n2,1,3,4\n1,1,2,3\n";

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
        // four elements at node 1, and the nodes 22 and 23 are tied to nothing.
        let model = membranes("").model;
        // Node 1: element 5, element 7, two more; node 2: element 5; and so on.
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
        let middle = held.model.structural_elements[&0].expanded.layers()[1].middle;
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
        // Four cross-sections of eight nodes and an axis node, then the mode nodes.
        assert_eq!(model.nodes.len(), 4 + 4 * 9 + 6);
        assert_eq!(model.node(4), Some([0.25, -0.5 * 0.5_f64.sqrt(), -0.25]));
    }

    /// Beams of `element_type` along z with a section of 0.5 along x and 0.25 along y.
    fn beams(element_type: &str, elements: &str) -> Deck {
        let deck = format!(
            "*NODE,NSET=NALL\n1,0,0,0\n2,0,0,5\n3,0,0,10\n\
             *ELEMENT,TYPE={element_type},ELSET=EALL\n{elements}\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *BEAM SECTION,ELSET=EALL,MATERIAL=M,SECTION=RECT\n0.5,0.25\n1.,0.,0.\n\
             *STEP\n*STATIC\n*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).unwrap()
    }

    #[test]
    fn beams_that_share_a_node_share_its_eight_expanded_nodes() {
        // The nodes are those ccx 2.24 writes for these elements (jobname.12d).
        let model = beams("B31", "2,2,3\n1,1,2\n").model;
        let nodes = |id: usize| model.elements[model.element_index[&id]].mesh_nodes();
        assert_eq!(nodes(1), [4, 12, 13, 5, 7, 15, 14, 6]);
        assert_eq!(nodes(2), [12, 20, 21, 13, 15, 23, 22, 14]);
        assert_eq!(model.node(4), Some([-0.25, 0.125, 0.0]));
        assert_eq!(model.node(22), Some([0.25, -0.125, 10.0]));
        let model = beams("B32", "1,1,2,3\n").model;
        assert_eq!(
            model.elements[0].mesh_nodes(),
            [
                4, 20, 21, 5, 7, 23, 22, 6, 12, 24, 13, 8, 15, 26, 14, 10, 11, 27, 25, 9
            ]
        );
    }

    /// The number of terms of each MPC of a deck that stands alone, as read: a knot of
    /// beams has six where it stretches alike in all directions (ccx KNOT1), seven where it
    /// stretches in a plane (KNOT2).
    fn term_counts(deck: String) -> Vec<usize> {
        let source = DeckSource::in_memory([("job.inp", deck)]);
        let deck = read_deck(&source, "job.inp", &mut Vec::new()).unwrap();
        let equations = deck.equations.as_slice().iter();
        equations.map(|equation| equation.terms.len()).collect()
    }

    /// Two B31 elements along z of different sections, which meet at z = `joint`.
    fn joined_beams(joint: f64) -> String {
        let [a, b, c] = [joint - 5.0, joint, joint + 5.0];
        format!(
            "*NODE\n1,0,0,{a}\n2,0,0,{b}\n3,0,0,{c}\n*ELEMENT,TYPE=B31,ELSET=E1\n1,1,2\n\
             *ELEMENT,TYPE=B31,ELSET=E2\n2,2,3\n*MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *BEAM SECTION,ELSET=E1,MATERIAL=M,SECTION=RECT\n0.5,0.25\n1.,0.,0.\n\
             *BEAM SECTION,ELSET=E2,MATERIAL=M,SECTION=RECT\n0.4,0.2\n1.,0.,0.\n\
             *STEP\n*STATIC\n*END STEP\n"
        )
    }

    #[test]
    fn a_knot_of_beams_stretches_in_a_plane_where_all_its_nodes_lie_in_one() {
        // Two groups of eight expanded nodes, each tied in three directions. As in ccx 2.24
        // the four unused nodes of each B31 section lie at the origin and count: with the
        // joint at z = 0 all lie in its plane, at z = 5 they do not.
        assert_eq!(term_counts(joined_beams(0.0)), [7; 2 * 8 * 3]);
        assert_eq!(term_counts(joined_beams(5.0)), [6; 2 * 8 * 3]);
        // Quadratic beams have no nodes at the origin.
        let quadratic = joined_beams(5.0)
            .replace(
                "1,0,0,0\n2,0,0,5\n3,0,0,10\n",
                "1,0,0,0\n2,0,0,5\n3,0,0,10\n4,0,0,2.5\n5,0,0,7.5\n",
            )
            .replace("1,1,2\n", "1,1,4,2\n")
            .replace("2,2,3\n", "2,2,5,3\n")
            .replace("B31", "B32");
        assert_eq!(term_counts(quadratic), [7; 2 * 8 * 3]);
    }

    #[test]
    fn the_knots_of_suite_decks_b31nodthi_and_disconnect_stretch_alike_in_all_directions() {
        // In b31nodthi B31 elements of different thickness meet at node 10 at z = 9, in
        // disconnect B31 elements and a truss at node 4, all in the plane z = 0, which holds
        // the origin but not the unused nodes of the sections: both are KNOT1 in ccx 2.24.
        let read = |name: &str| {
            let path = format!(
                "{}/tests/suite/decks/{name}/{name}.inp",
                env!("CARGO_MANIFEST_DIR")
            );
            std::fs::read_to_string(path).unwrap()
        };
        let knots = |counts: Vec<usize>| -> Vec<usize> {
            counts
                .into_iter()
                .filter(|count| (6..=7).contains(count))
                .collect()
        };
        assert_eq!(knots(term_counts(read("b31nodthi"))), [6; 2 * 8 * 3]);
        assert_eq!(knots(term_counts(read("disconnect"))), [6; 8 * 3]);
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
        // A rotation about the axis breaks the MPC, one about another does not. Its angle is
        // on DOF 1 of the axis node, held at zero.
        let rotation = &equations[3];
        let (angle, corners) = rotation.terms.split_last().unwrap();
        assert_eq!((angle.node, angle.dof), (12, 1));
        assert_eq!(deck.steps[0].prescribed_displacements[&(12, 1)], 0.0);
        let violation = |axis: [f64; 3]| -> f64 {
            let terms = corners.iter();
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
}
