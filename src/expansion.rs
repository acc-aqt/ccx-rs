//! The expansion of structural elements (ccx gen3delem.f): each one is replaced by a solid
//! element on expanded nodes, tied by MPCs to its original nodes, before anything is solved.
//! The solver sees solids only; [`take_original_results`] brings its results back.

use std::cmp::Reverse;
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

/// Expands the structural elements of a deck whose cards are all read. Elements keep their
/// ids and places in the model; the MPCs come after those of the deck.
pub fn expand(model: &mut Model, equations: &mut Equations, steps: &mut [Step]) -> Result<()> {
    if model.structural_elements.is_empty() {
        return Ok(());
    }
    check_supported(model, equations)?;
    check_lies_in_plane(model)?;
    let differing = number_expanded_nodes(model)?;
    replace_by_solids(model);
    join_at_original_nodes(equations, &differing)?;
    tie_outer_nodes(model, equations)?;
    tie_original_nodes(model, equations, steps)?;
    for step in steps {
        for element in model.structural_elements.values() {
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

    for (&index, element) in &model.structural_elements {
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
            "an *EQUATION with DOF 3 of node {} of a plane element is not supported",
            term.node
        )));
    }
    Ok(())
}

fn check_lies_in_plane(model: &Model) -> Result<()> {
    for (&index, element) in &model.structural_elements {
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

/// Elements share expanded nodes only within a family (gen3dnor.f).
fn check_same_family(model: &Model) -> Result<()> {
    let mut first_at: BTreeMap<NodeId, &StructuralElement> = BTreeMap::new();
    for element in model.structural_elements.values() {
        for &node in &element.nodes {
            let first = first_at.entry(node).or_insert(element).spec;
            if first.family() != element.spec.family() {
                return Err(Error::Model(format!(
                    "{} and {} elements share node {node}, which is not supported",
                    first.label, element.spec.label
                )));
            }
        }
    }
    Ok(())
}

/// Expanded nodes at an original node, and the element, as its index and the local number of
/// the node, whose thickness they have.
struct SharedNodes {
    first: (usize, usize),
    expanded: [NodeId; 3],
}

/// Makes the expanded nodes: per original node, by ascending id, three new ids from the
/// highest id of the deck on, also where no solid uses the middle one (gen3dnor.f). Elements
/// that differ at a node get their own, the highest element first. Returns the middle and
/// the original node of each of those.
fn number_expanded_nodes(model: &mut Model) -> Result<Vec<(NodeId, NodeId)>> {
    check_same_family(model)?;
    let mut uses: BTreeMap<NodeId, Vec<(usize, usize)>> = BTreeMap::new();
    for (&index, element) in &model.structural_elements {
        for (local, &node) in element.nodes.iter().enumerate() {
            uses.entry(node).or_default().push((index, local));
        }
    }
    let mut differing = Vec::new();
    for (node, mut uses) in uses {
        uses.sort_by_key(|&(index, _)| Reverse(model.elements[index].id));
        let mut groups: Vec<SharedNodes> = Vec::new();
        for (index, local) in uses {
            let element = &model.structural_elements[&index];
            let shared = groups.iter().find(|group| {
                let (first, first_local) = group.first;
                let first = &model.structural_elements[&first];
                shares_expanded_nodes((first, first_local), (element, local))
            });
            let expanded = match shared {
                Some(group) => group.expanded,
                None => {
                    let expanded = add_expanded_nodes(model, node, element.thickness[local]);
                    groups.push(SharedNodes {
                        first: (index, local),
                        expanded,
                    });
                    expanded
                }
            };
            let element = model.structural_elements.get_mut(&index);
            let element = element.expect("a structural element");
            element.expanded.resize(element.nodes.len(), [0; 3]);
            element.expanded[local] = expanded;
        }
        if groups.len() > 1 {
            differing.extend(groups.iter().map(|group| (group.expanded[MIDDLE], node)));
        }
    }
    Ok(differing)
}

/// Whether two elements, each with its local number of a node, share its expanded nodes.
fn shares_expanded_nodes(
    (a, local_a): (&StructuralElement, usize),
    (b, local_b): (&StructuralElement, usize),
) -> bool {
    a.spec.family() == b.spec.family()
        && (a.thickness[local_a] - b.thickness[local_b]).abs() < SAME_THICKNESS
}

fn add_expanded_nodes(model: &mut Model, node: NodeId, thickness: f64) -> [NodeId; 3] {
    let [x, y, _] = model.node(node).expect("validated node");
    let layers = [-0.5 * thickness, 0.0, 0.5 * thickness];
    layers.map(|z| model.add_node([x, y, z]))
}

/// Where elements differ at an original node, the expanded nodes of each move with it in
/// the plane and are free over the thickness (gen3dnor.f: a knot without rotation).
fn join_at_original_nodes(equations: &mut Equations, differing: &[(NodeId, NodeId)]) -> Result<()> {
    for &(middle, node) in differing {
        for dof in 1..=2 {
            tie(equations, middle, node, dof)?;
        }
    }
    Ok(())
}

/// Gives each structural element the nodes of its solid (gen3dfrom2d.f).
fn replace_by_solids(model: &mut Model) {
    for (&index, element) in &model.structural_elements {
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
/// over the thickness: their bottom and top nodes move by opposite amounts. An original node
/// that elements share is tied once.
fn tie_outer_nodes(model: &Model, equations: &mut Equations) -> Result<()> {
    let mut elements: Vec<_> = model.structural_elements.iter().collect();
    elements.sort_by_key(|(index, _)| model.elements[**index].id);
    for (_, element) in elements {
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

/// The middle node moves with the original node in the in-plane DOFs that a boundary
/// condition, a load or an `*EQUATION` uses (gen3dboun.f, gen3dmpc.f, gen3dforc.f). ccx ties
/// them step by step, here they are tied from the first step on: until a step uses it, such
/// a DOF of the original node follows the middle node.
fn tie_original_nodes(model: &Model, equations: &mut Equations, steps: &[Step]) -> Result<()> {
    let mut middle: BTreeMap<NodeId, NodeId> = BTreeMap::new();
    for element in model.structural_elements.values() {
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
    /// weight in the mean over the thickness (map3dto1d2d.f).
    fn weighted_nodes(&self, local: usize) -> Vec<(NodeId, f64)> {
        let [bottom, middle, top] = self.expanded[local];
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
/// For output only: the solver goes on from its own values.
pub fn take_original_results(model: &Model, dofs: &DofMap, result: &mut StepResult) {
    take_mean_displacements(model, dofs, &mut result.displacements);
    take_sum_over_thickness(model, &mut result.forces);
}

/// Sets the displacement of each original node to the mean over the thickness, but where it
/// is an unknown of the system, because a load or an MPC uses it: there the node keeps its
/// own (map3dto1d2d_v.f).
pub fn take_mean_displacements(model: &Model, dofs: &DofMap, displacements: &mut [[f64; 3]]) {
    for (node, mean) in means_over_thickness(model, displacements) {
        for (direction, value) in mean.into_iter().enumerate() {
            if !dofs.is_free(node, direction) {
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
/// thickness.
fn means_over_thickness<const N: usize>(
    model: &Model,
    values: &[[f64; N]],
) -> BTreeMap<NodeId, [f64; N]> {
    let mut sums: BTreeMap<NodeId, ([f64; N], f64)> = BTreeMap::new();
    for element in model.structural_elements.values() {
        for (local, &node) in element.nodes.iter().enumerate() {
            let (sum, count) = sums.entry(node).or_insert(([0.0; N], 0.0));
            for (expanded, weight) in element.weighted_nodes(local) {
                for (sum, value) in sum.iter_mut().zip(values[expanded]) {
                    *sum += weight * value;
                }
            }
            *count += 1.0;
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
