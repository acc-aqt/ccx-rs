//! The expansion of shell elements (ccx gen3dnor.f, gen3dfrom2d.f, gen3dboun.f, gen3dforc.f,
//! gen3dconnect.f): solids whose thickness is along the normal of the shell.

use std::collections::{BTreeMap, BTreeSet};

use super::{
    Knots, Place, SAME_THICKNESS, add_layers, add_mpc, by_element_id, solid_elements, thickness_at,
    tie, tie_mean,
};
use crate::constraints::Equations;
use crate::elements::Family;
use crate::error::{Error, Result};
use crate::material::{Axes, cross, dot, normalized};
use crate::model::{
    Dof, Layers, Model, NodeId, Orientation, ShellOrientation, Step, StructuralElement,
};

/// A normal that is shorter is none (gen3dnor.f).
const SMALLEST_NORMAL: f64 = 1e-10;

/// Shells whose normals have a smaller dot product do not share expanded nodes: 20 degrees
/// (gen3dnor.f).
const SHARED_NORMAL: f64 = 0.939693;

/// The same where `*NORMAL` gives one of the normals, or for shells in one plane: 0.5 degrees
/// (gen3dnor.f).
const SAME_NORMAL: f64 = 0.999962;

/// Offsets that differ by less are the same (gen3dnor.f).
const SAME_OFFSET: f64 = 1e-10;

/// The axis whose projection would be the first one of a shell is normal to it if their dot
/// product is larger: 0.1 degrees by the comment in ccx (gen3dfrom2d.f).
const ALONG_NORMAL: f64 = 0.999_999_999_536;

const GLOBAL_AXES: Axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// The shells at a node that share its expanded nodes.
pub(super) struct ShellGroup {
    places: Vec<Place>,
    normal: [f64; 3],
    /// Whether the shells there are at an angle, but for those of the groups before this one:
    /// the expanded nodes of all do not lie on one line.
    at_an_angle: bool,
    /// The vector from the original node to the middle of the shells.
    to_middle: [f64; 3],
    /// The vector from the middle of the shells to their top.
    to_top: [f64; 3],
}

impl ShellGroup {
    /// The group of the shells at `places`, which are in ascending order of the elements, that
    /// the lowest element is in, and the places left. Where `*NORMAL` gives normals, it is that
    /// of the highest element that has one.
    fn split_off(model: &Model, node: NodeId, places: &[Place]) -> Result<(Self, Vec<Place>)> {
        let given = |&place: &Place| given_normal(model, place);
        let normals = places
            .iter()
            .map(|place| given(place).map_or_else(|| unit_normal(model, node, *place), Ok))
            .collect::<Result<Vec<_>>>()?;
        let with_given = places.iter().rposition(|place| given(place).is_some());
        let reference = with_given.unwrap_or(0);
        let smallest_dot = if with_given.is_some() {
            SAME_NORMAL
        } else {
            SHARED_NORMAL
        };
        let section = |k: usize| {
            let (index, _) = places[k];
            let offset = model.structural_elements[&index].offset;
            (thickness_at(model, places[k]), offset)
        };
        let (thickness, offset) = section(reference);
        let dots: Vec<f64> = normals
            .iter()
            .map(|&normal| dot(normal, normals[reference]))
            .collect();
        let shares = |k: usize| {
            let (other_thickness, other_offset) = section(k);
            k == reference
                || dots[k] > smallest_dot
                    && (other_thickness - thickness).abs() < SAME_THICKNESS
                    && (other_offset - offset).abs() < SAME_OFFSET
        };
        let (members, others): (Vec<usize>, Vec<usize>) =
            (0..places.len()).partition(|&k| shares(k));
        let normal = if with_given.is_some() {
            normals[reference]
        } else {
            let mut sum = [0.0; 3];
            for &k in members.iter().rev() {
                sum = std::array::from_fn(|i| sum[i] + normals[k][i]);
            }
            normalized(sum).expect("the normals are less than 90 degrees apart")
        };
        let parallel = |k: usize| k == reference || dots[k].abs() >= SAME_NORMAL;
        let group = Self {
            normal,
            at_an_angle: !(0..places.len()).all(parallel),
            places: members.into_iter().map(|k| places[k]).collect(),
            to_middle: normal.map(|x| -offset * thickness * x),
            to_top: normal.map(|x| 0.5 * thickness * x),
        };
        Ok((group, others.into_iter().map(|k| places[k]).collect()))
    }

    /// Makes the expanded nodes of the shells at `node` and returns those of the whole
    /// thickness. With a composite shell there are as many for each layer, for the
    /// `most_layers` of any shell of the deck (gen3dnor.f).
    pub(super) fn add_nodes(
        &self,
        model: &mut Model,
        node: NodeId,
        most_layers: usize,
        expanded: &mut BTreeMap<Place, Layers>,
    ) -> [NodeId; 3] {
        let at = model.node(node).expect("validated node");
        let middle = std::array::from_fn(|i| at[i] + self.to_middle[i]);
        let layers = add_layers(model, middle, self.to_top);
        expanded.extend(self.places.iter().map(|&place| (place, layers)));
        let composite = |&(index, _): &Place| !model.structural_elements[&index].layers.is_empty();
        if self.places.iter().any(composite) {
            self.add_layer_nodes(model, middle, most_layers, layers);
        }
        [layers.bottom, layers.middle, layers.top]
    }

    /// Makes the expanded nodes of the layers, `most_layers` times three after those of the
    /// whole thickness, at the heights of the layers of the shells there.
    fn add_layer_nodes(
        &self,
        model: &mut Model,
        middle: [f64; 3],
        most_layers: usize,
        layers: Layers,
    ) {
        for _ in 0..3 * most_layers {
            model.add_node(middle);
        }
        // Where the layers of several shells differ, the highest element counts (gen3dfrom2d.f).
        for &(index, _) in &self.places {
            let mut below = 0.0;
            let total: f64 = layer_thicknesses(model, index).iter().sum();
            for (number, thickness) in layer_thicknesses(model, index).into_iter().enumerate() {
                let nodes = layers.of_layer(number);
                let heights = [below, below + thickness / 2.0, below + thickness];
                for (id, height) in [nodes.bottom, nodes.middle, nodes.top]
                    .into_iter()
                    .zip(heights)
                {
                    let side = 2.0 * height / total - 1.0;
                    model.nodes[id] =
                        Some(std::array::from_fn(|i| middle[i] + side * self.to_top[i]));
                }
                below += thickness;
            }
        }
    }
}

fn layer_thicknesses(model: &Model, index: usize) -> Vec<f64> {
    let layers = model.structural_elements[&index].layers.iter();
    layers.map(|layer| layer.thickness).collect()
}

/// The largest number of layers of a composite shell in the deck; zero without any.
pub(super) fn most_layers(model: &Model) -> usize {
    let elements = model.structural_elements.values();
    elements
        .map(|element| element.layers.len())
        .max()
        .unwrap_or(0)
}

/// The direction of the line that the expanded nodes of all groups at a node lie on, if they
/// do.
pub(super) fn common_normal(groups: &[ShellGroup]) -> Option<[f64; 3]> {
    let on_a_line = !groups.iter().any(|group| group.at_an_angle);
    let last = groups.last().filter(|_| on_a_line);
    last.map(|group| group.normal)
}

/// The normal that `*NORMAL` gives an element at a node.
fn given_normal(model: &Model, (index, local): Place) -> Option<[f64; 3]> {
    let element = &model.structural_elements[&index];
    element.given_normals.get(&local).copied()
}

/// For each node of shells the groups of them there, in the order of their expanded nodes.
pub(super) fn groups(model: &Model) -> Result<BTreeMap<NodeId, Vec<ShellGroup>>> {
    let mut places: BTreeMap<NodeId, Vec<Place>> = BTreeMap::new();
    for (index, element) in shells(model) {
        for (local, &node) in element.nodes.iter().enumerate() {
            places.entry(node).or_default().push((index, local));
        }
    }
    let mut groups: BTreeMap<NodeId, Vec<ShellGroup>> = BTreeMap::new();
    for (node, mut left) in places {
        while !left.is_empty() {
            let (group, others) = ShellGroup::split_off(model, node, &left)?;
            groups.entry(node).or_default().push(group);
            left = others;
        }
    }
    Ok(groups)
}

/// The shells with their indices, by ascending element id.
fn shells(model: &Model) -> impl Iterator<Item = (usize, &StructuralElement)> {
    let elements = by_element_id(model).into_iter();
    elements.filter(|(_, element)| element.spec.family == Family::Shell)
}

fn original_coords(model: &Model, element: &StructuralElement) -> Vec<[f64; 3]> {
    let nodes = element.nodes.iter();
    nodes
        .map(|&node| model.node(node).expect("validated node"))
        .collect()
}

fn unit_normal(model: &Model, node: NodeId, (index, local): Place) -> Result<[f64; 3]> {
    let element = &model.structural_elements[&index];
    let normal = element.spec.normal(&original_coords(model, element), local);
    let size = dot(normal, normal).sqrt();
    if size < SMALLEST_NORMAL {
        return Err(Error::Model(format!(
            "the {} element {} has no normal at node {node}",
            element.spec.label, model.elements[index].id
        )));
    }
    Ok(normal.map(|x| x / size))
}

/// Gives each shell and each layer of one the orientation ccx makes for it, in which its
/// material and the local output are (gen3dfrom2d.f).
pub fn add_shell_orientations(model: &mut Model) {
    let indices: Vec<usize> = shells(model).map(|(index, _)| index).collect();
    for index in indices {
        let shell = &model.structural_elements[&index];
        let own = orientation_in_shell(model, index, shell.orientation.as_ref());
        let of_layers: Vec<Option<Orientation>> = shell
            .layers
            .iter()
            .map(|layer| orientation_in_shell(model, index, layer.orientation.as_ref()))
            .collect();
        model.elements[index].orientation = add_orientation(model, own);
        let of_layers: Vec<Option<usize>> = of_layers
            .into_iter()
            .map(|orientation| add_orientation(model, orientation))
            .collect();
        let shell = model.structural_elements.get_mut(&index).expect("a shell");
        for (layer, axes) in shell.layers.iter_mut().zip(of_layers) {
            layer.axes = axes;
        }
    }
}

/// Adds `orientation`, if there is one, to the model; returns its index.
fn add_orientation(model: &mut Model, orientation: Option<Orientation>) -> Option<usize> {
    model.orientations.push(orientation?);
    Some(model.orientations.len() - 1)
}

/// The orientation of the shell with this index for the `*ORIENTATION` `given`.
fn orientation_in_shell(
    model: &Model,
    index: usize,
    given: Option<&ShellOrientation>,
) -> Option<Orientation> {
    let element = &model.structural_elements[&index];
    let origin = element.spec.at_origin(&original_coords(model, element));
    let (name, axes) = match given {
        Some(given) => (given.name.as_str(), given.axes.axes_at(origin.position)),
        None => ("", GLOBAL_AXES),
    };
    let axes = axes_in_shell(normalized(origin.normal)?, &axes)?;
    let name = format!("{name}_shell_{:010}", model.elements[index].id);
    Some(Orientation { name, axes })
}

/// `axes` turned into the plane with the unit normal `normal`: the first axis is projected on
/// it, or the third one if the first is normal to it.
fn axes_in_shell(normal: [f64; 3], axes: &Axes) -> Option<Axes> {
    let axis = |column: usize| -> [f64; 3] { std::array::from_fn(|i| axes[i][column]) };
    let projected = if dot(axis(0), normal).abs() > ALONG_NORMAL {
        axis(2)
    } else {
        axis(0)
    };
    let across = dot(projected, normal);
    let first = normalized(std::array::from_fn(|i| projected[i] - across * normal[i]))?;
    let second = cross(normal, first);
    Some(std::array::from_fn(|i| [first[i], second[i], normal[i]]))
}

/// The expanded nodes at an original node of shells, for the MPCs of the node.
struct TiedNode {
    layers: Layers,
    /// Whether a solid has the middle node.
    has_middle: bool,
    /// Whether the highest element here is quadratic and has the node as a vertex.
    at_quadratic_vertex: bool,
}

/// Those at the nodes without a knot, which ties them.
fn tied_nodes(model: &Model, knots: &Knots) -> BTreeMap<NodeId, TiedNode> {
    let mut tied: BTreeMap<NodeId, TiedNode> = BTreeMap::new();
    for (_, element) in shells(model) {
        for (local, (&node, &layers)) in element
            .nodes
            .iter()
            .zip(element.expanded.layers())
            .enumerate()
        {
            let at_quadratic_vertex = element.spec.quadratic() && local < element.spec.vertices;
            let before = tied.get(&node).is_some_and(|tied| tied.has_middle);
            let now = TiedNode {
                layers,
                has_middle: before || at_quadratic_vertex,
                at_quadratic_vertex,
            };
            tied.insert(node, now);
        }
    }
    tied.retain(|node, _| !knots.contains_key(node));
    tied
}

/// Ties the expanded nodes to the original node in the DOFs that a solid element, a boundary
/// condition, an `*EQUATION` or a load uses; which of them comes first decides how. ccx does
/// so step by step, here they are tied from the first step on: until a step uses it, such a
/// DOF of the original node follows the expanded nodes.
pub(super) fn tie_original_nodes(
    model: &Model,
    equations: &mut Equations,
    knots: &Knots,
    steps: &[Step],
) -> Result<()> {
    let tied = tied_nodes(model, knots);
    let in_solids = solid_elements(model)
        .flat_map(|element| &element.nodes)
        .flat_map(|&node| (1..=3).map(move |dof| (node, dof)));
    for (node, dof) in in_solids {
        tie_to_mean(equations, &tied, node, dof)?;
    }
    let terms = equations.as_slice().iter().flat_map(|e| &e.terms);
    let mut in_equations: Vec<(NodeId, Dof)> = terms.map(|t| (t.node, t.dof)).collect();
    let mut held = BTreeSet::new();
    for (number, step) in steps.iter().enumerate() {
        for &(node, dof) in step.prescribed_displacements.keys() {
            tie_to_mean(equations, &tied, node, dof)?;
            let Some(at) = tied.get(&node).filter(|at| at.has_middle) else {
                continue;
            };
            if held.insert((node, dof)) && number > 0 {
                // ccx adds the MPC in that step; here all MPCs hold from the first step on.
                return Err(Error::Model(format!(
                    "a *BOUNDARY on node {node} of a quadratic shell element after the first \
                     step is not supported"
                )));
            }
            tie(equations, at.layers.middle, node, dof)?;
        }
        for (node, dof) in in_equations.drain(..) {
            tie_to_mean(equations, &tied, node, dof)?;
        }
        for &(node, dof) in step.concentrated_loads.keys() {
            tie_to_load(equations, &tied, node, dof)?;
        }
    }
    Ok(())
}

/// Adds the MPC that `dof` of `node` is the mean of the bottom and the top node, unless there
/// is one for it.
fn tie_to_mean(
    equations: &mut Equations,
    tied: &BTreeMap<NodeId, TiedNode>,
    node: NodeId,
    dof: Dof,
) -> Result<()> {
    match tied.get(&node) {
        Some(TiedNode { layers, .. }) if !equations.is_dependent(layers.bottom, dof) => {
            tie_mean(equations, &[layers.bottom, layers.top], Some(node), dof)
        }
        _ => Ok(()),
    }
}

/// Adds the MPC by which a force on `dof` of `node` acts on the expanded nodes, unless there is
/// an MPC for it (gen3dforc.f).
fn tie_to_load(
    equations: &mut Equations,
    tied: &BTreeMap<NodeId, TiedNode>,
    node: NodeId,
    dof: Dof,
) -> Result<()> {
    match tied.get(&node) {
        Some(TiedNode {
            layers,
            at_quadratic_vertex: true,
            ..
        }) if !equations.is_dependent(layers.bottom, dof) => add_mpc(
            equations,
            [
                (layers.bottom, dof, -1.0),
                (layers.middle, dof, 4.0),
                (layers.top, dof, -1.0),
                (node, dof, -2.0),
            ],
        ),
        _ => tie_to_mean(equations, tied, node, dof),
    }
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};

    /// Four nodes in the plane z=0, two more that the second element folds up by `rise`.
    fn read(element_type: &str, elements: &str, rise: f64, step: &str) -> Result<Deck, String> {
        read_text(text(element_type, elements, rise, step))
    }

    fn text(element_type: &str, elements: &str, rise: f64, step: &str) -> String {
        format!(
            "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,2,0,{rise}\n6,2,1,{rise}\n\
             *ELEMENT,TYPE={element_type},ELSET=EALL\n{elements}\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.5\n*STEP\n*STATIC\n{step}*END STEP\n"
        )
    }

    fn read_text(deck: String) -> Result<Deck, String> {
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
    }

    /// The elements in descending number.
    const TWO_S4R: &str = "8,2,5,6,3\n3,1,2,3,4\n";

    fn mpcs(deck: &Deck) -> Vec<String> {
        let equations = deck.equations.as_slice().iter();
        let terms = equations.map(|equation| {
            let terms = equation.terms.iter();
            let terms = terms.map(|t| format!("{:+}*{}.{}", t.coefficient, t.node, t.dof));
            terms.collect::<Vec<_>>().join(" ")
        });
        terms.collect()
    }

    #[test]
    fn shells_at_a_node_share_three_expanded_nodes_along_their_mean_normal() {
        // ccx 2.24 writes these nodes for the deck.
        let model = read("S4R", TWO_S4R, 0.2, "").unwrap().model;
        assert_eq!(model.nodes.len(), 7 + 6 * 3);
        assert_eq!(model.elements[0].nodes, [10, 19, 22, 13, 12, 21, 24, 15]);
        assert_eq!(model.elements[1].nodes, [7, 10, 13, 16, 9, 12, 15, 18]);
        // Half the angle of the fold.
        let half = 0.5 * 0.2_f64.atan();
        let top = model.node(12).unwrap();
        let expected = [1.0 - 0.25 * half.sin(), 0.0, 0.25 * half.cos()];
        for (actual, expected) in top.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-15, "{top:?}");
        }
        assert_eq!(model.node(7), Some([0.0, 0.0, -0.25]));
        assert_eq!(model.node(8), Some([0.0, 0.0, 0.0]));
    }

    /// Whether the two shells of `TWO_S4R` share their expanded nodes where they meet.
    fn share(deck: &Deck) -> bool {
        let first_at_node_2 = |id: usize, local: usize| {
            let index = deck.model.element_index[&id];
            deck.model.elements[index].nodes[local]
        };
        first_at_node_2(8, 0) == first_at_node_2(3, 1)
    }

    /// The deck with `card` before its step.
    fn with_card(card: &str, rise: f64) -> Result<Deck, String> {
        read_text(text("S4R", TWO_S4R, rise, "").replace("*STEP\n", &format!("{card}*STEP\n")))
    }

    #[test]
    fn shells_at_more_than_20_degrees_get_a_knot() {
        // 20 degrees are a rise of 0.364.
        assert!(share(&read("S4R", TWO_S4R, 0.363, "").unwrap()));
        assert!(!share(&read("S4R", TWO_S4R, 0.365, "").unwrap()));
    }

    #[test]
    fn where_normals_are_given_shells_at_more_than_half_a_degree_get_a_knot() {
        // The normal (0, 0, 1) of element 3 at nodes 2 and 3 is given. 0.5 degrees are a rise
        // of 0.00872.
        let card = "*NORMAL\n3,2,0.,0.,2.\n3,3,0,0,1\n";
        let near = with_card(card, 0.0086).unwrap();
        assert!(share(&near));
        // They take the given normal, not the mean.
        let nodes = &near.model.elements[near.model.element_index[&3]].nodes;
        let [bottom, top] = [nodes[1], nodes[5]].map(|node| near.model.node(node).unwrap());
        assert_eq!((bottom, top), ([1.0, 0.0, -0.25], [1.0, 0.0, 0.25]));
        assert!(!share(&with_card(card, 0.0088).unwrap()));
        // Given for both, they decide alone.
        let both = format!("{card}8,2,0.0086,0,1\n8,3,0.0086,0,1\n");
        assert!(share(&with_card(&both, 1.0).unwrap()));
    }

    #[test]
    fn the_normal_of_the_highest_element_that_has_one_comes_first() {
        let card = "*NORMAL\n3,2,0,0,1\n8,2,1,0,1\n";
        let model = with_card(card, 0.0).unwrap().model;
        let bottom = |id: usize, local: usize| {
            let index = model.element_index[&id];
            model.elements[index].nodes[local]
        };
        assert!(bottom(8, 0) < bottom(3, 1));
    }

    #[test]
    fn a_knot_takes_the_numbers_after_the_expanded_nodes_it_ties() {
        // As in ccx 2.24 for a deck like it: 10 to 12 and 13 to 15 at node 2, the rotation
        // node 16, the expansion node 17, and a node for each of the six.
        let deck = read("S4R", TWO_S4R, 1.0, "*CLOAD\n2,1,1.\n2,5,1.\n").unwrap();
        let model = &deck.model;
        assert_eq!(model.elements[1].nodes, [7, 10, 24, 38, 9, 12, 26, 40]);
        assert_eq!(model.elements[0].nodes[..2], [13, 41]);
        let mpcs = mpcs(&deck);
        // No tie for the loads, which act on the original node and the rotation node.
        assert_eq!(mpcs.len(), 2 * 6 * 3);
        // The bottom node 10 lies 0.25 below node 2.
        assert_eq!(
            mpcs[..3],
            [
                "+1*10.1 -1*2.1 +0*17.1 +0*16.1 +0.25*16.2 +0*16.3",
                "+1*10.2 -1*2.2 +0*17.1 -0.25*16.1 +0*16.2 +0*16.3",
                "+1*10.3 -1*2.3 +0.25*17.1 +0*16.1 +0*16.2 +0*16.3",
            ]
        );
        let loads: Vec<_> = deck.steps[0].concentrated_loads.keys().copied().collect();
        assert_eq!(loads, [(2, 1), (16, 2)]);
    }

    /// The deck with the thickness 0.7 on element 3 instead of 0.5.
    fn of_two_thicknesses(deck: String) -> Deck {
        let section = "*SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.5\n";
        let other = "*ELSET,ELSET=ONE\n3\n*SHELL SECTION,ELSET=ONE,MATERIAL=M\n0.7\n";
        read_text(deck.replace(section, &format!("{section}{other}"))).unwrap()
    }

    #[test]
    fn a_knot_of_shells_in_a_plane_does_not_turn_about_their_normal() {
        let step = "*BOUNDARY\n2,4,4,0.1\n";
        let deck = of_two_thicknesses(text("S4R", TWO_S4R, 0.0, step));
        assert!(!share(&deck));
        let fixed = &deck.steps[0].prescribed_displacements;
        // The rotation nodes of the knots at nodes 2 and 3.
        let fixed: Vec<_> = fixed.iter().map(|(&key, &value)| (key, value)).collect();
        assert_eq!(fixed, [((16, 1), 0.1), ((16, 3), 0.0), ((30, 3), 0.0)]);
        let at_an_angle = read("S4R", TWO_S4R, 1.0, "").unwrap();
        assert!(at_an_angle.steps[0].prescribed_displacements.is_empty());
    }

    #[test]
    fn a_knot_of_shells_in_a_tilted_plane_is_held_by_an_mpc_on_a_rotation_that_is_free() {
        // All shells in the plane whose normal is (-3, 0, 4)/5.
        let tilted = |step: &str| {
            let deck = text("S4R", TWO_S4R, 1.5, step);
            let deck = deck.replace("2,1,0,0\n3,1,1,0\n", "2,1,0,0.75\n3,1,1,0.75\n");
            of_two_thicknesses(deck)
        };
        let dofs = |deck: &Deck| -> Vec<Vec<(usize, usize)>> {
            let equations = deck.equations.as_slice().iter();
            let own = equations.filter(|e| e.terms.iter().all(|t| t.node == 16));
            let dofs = own.map(|e| e.terms.iter().map(|t| (t.node, t.dof)).collect());
            dofs.collect()
        };
        assert_eq!(dofs(&tilted("")), [[(16, 3), (16, 1), (16, 2)]]);
        let fixed = tilted("*BOUNDARY\n2,6,6\n");
        assert_eq!(dofs(&fixed), [[(16, 1), (16, 2), (16, 3)]]);
        // The rotation about y, whose axis lies in the plane, cannot hold it.
        assert!(dofs(&tilted("*BOUNDARY\n2,4,4\n2,6,6\n")).is_empty());
    }

    #[test]
    fn expanded_nodes_are_tied_to_original_nodes_in_the_dofs_in_use() {
        let deck = read("S4R", TWO_S4R, 0.0, "").unwrap();
        assert_eq!(mpcs(&deck), [""; 0]);
        let step = "*BOUNDARY\n1,1,2\n*CLOAD\n1,2,1.\n6,3,1.\n";
        let deck = read("S4R", TWO_S4R, 0.0, step).unwrap();
        assert_eq!(
            mpcs(&deck),
            [
                "+1*7.1 +1*9.1 -2*1.1",
                "+1*7.2 +1*9.2 -2*1.2",
                "+1*22.3 +1*24.3 -2*6.3",
            ]
        );
    }

    #[test]
    fn a_vertex_of_a_quadratic_shell_is_tied_by_its_middle_node_too() {
        // Node 1 is a vertex, node 2 a midside node of the triangle.
        let step = "*BOUNDARY\n1,1\n2,1\n*CLOAD\n1,3,1.\n2,3,1.\n";
        let deck = read("S6", "1,1,5,4,2,3,6\n", 0.0, step).unwrap();
        assert_eq!(
            mpcs(&deck),
            [
                "+1*7.1 +1*9.1 -2*1.1",
                "+1*8.1 -1*1.1",
                "+1*10.1 +1*12.1 -2*2.1",
                "-1*7.3 +4*8.3 -1*9.3 -2*1.3",
                "+1*10.3 +1*12.3 -2*2.3",
            ]
        );
    }

    #[test]
    fn a_boundary_that_only_a_later_step_has_is_an_error_at_a_vertex_of_a_quadratic_shell() {
        let later = "*END STEP\n*STEP\n*STATIC\n*BOUNDARY\n";
        let read = |node| read("S6", "1,1,5,4,2,3,6\n", 0.0, &format!("{later}{node},1\n"));
        assert!(read(2).is_ok());
        assert!(read(1).unwrap_err().contains("node 1"));
    }

    #[test]
    fn a_shell_node_of_a_solid_is_tied_in_all_directions() {
        let nodes = "*NODE\n11,0,0,-1\n12,1,0,-1\n13,1,1,-1\n14,0,1,-1\n";
        let solid = "*ELEMENT,TYPE=C3D8,ELSET=SOLID\n20,11,12,13,14,1,2,3,4\n\
                     *MATERIAL,NAME=M2\n*ELASTIC\n1.,0.3\n*SOLID SECTION,ELSET=SOLID,MATERIAL=M2\n";
        let deck = read("S4R", &format!("3,2,5,6,3\n{nodes}{solid}"), 0.0, "").unwrap();
        assert_eq!(
            mpcs(&deck)[..4],
            [
                "+1*15.1 +1*17.1 -2*2.1",
                "+1*15.2 +1*17.2 -2*2.2",
                "+1*15.3 +1*17.3 -2*2.3",
                "+1*18.1 +1*20.1 -2*3.1",
            ]
        );
        assert_eq!(deck.equations.as_slice().len(), 6);
    }

    #[test]
    fn a_shell_has_the_x_axis_turned_into_its_plane_as_its_first_axis() {
        let model = read("S3", "1,1,5,4\n", 1.0, "").unwrap().model;
        let orientation = &model.orientations[model.elements[0].orientation.unwrap()];
        assert_eq!(orientation.name, "_shell_0000000001");
        let along = [2.0 / 5.0_f64.sqrt(), 0.0, 1.0 / 5.0_f64.sqrt()];
        for (row, expected) in orientation.axes.iter().zip(along) {
            assert!((row[0] - expected).abs() < 1e-15, "{:?}", orientation.axes);
        }
        assert_eq!(orientation.axes.map(|row| row[1]), [0.0, 1.0, 0.0]);
    }

    /// The axes, by columns, that the triangle 1-5-4 has with the orientation O of `card` on
    /// its section. Its plane rises along x by one in two, its normal is (-1,0,2).
    fn axes_with(card: &str) -> [[f64; 3]; 3] {
        let deck = text("S3", "1,1,5,4\n", 1.0, "")
            .replace("*SHELL SECTION", &format!("{card}*SHELL SECTION"))
            .replace("MATERIAL=M\n0.5", "MATERIAL=M,ORIENTATION=O\n0.5");
        let model = read_text(deck).unwrap().model;
        let orientation = &model.orientations[model.elements[0].orientation.unwrap()];
        assert_eq!(orientation.name, "O_shell_0000000001");
        [0, 1, 2].map(|column| orientation.axes.map(|row| row[column]))
    }

    /// Checks the first axis against the direction `first`, the third one against the normal.
    fn assert_axes(card: &str, first: [f64; 3]) {
        let [x, y, z] = axes_with(card);
        let unit = |v: [f64; 3]| {
            let length = v.iter().map(|c| c * c).sum::<f64>().sqrt();
            v.map(|c| c / length)
        };
        let normal = [-1.0, 0.0, 2.0];
        let second = [-2.0 * first[1], 2.0 * first[0] + first[2], -first[1]];
        for (actual, expected) in [(x, first), (y, second), (z, normal)] {
            for (actual, expected) in actual.iter().zip(unit(expected)) {
                assert!(
                    (actual - expected).abs() < 1e-15,
                    "{card}: {x:?} {y:?} {z:?}"
                );
            }
        }
    }

    #[test]
    fn the_first_axis_of_an_orientation_is_projected_on_the_shell() {
        // (0,1,1) less its part 2/5 (-1,0,2) along the normal.
        assert_axes("*ORIENTATION,NAME=O\n0,1,1,1,0,0\n", [0.4, 1.0, 0.2]);
    }

    #[test]
    fn the_third_axis_of_an_orientation_is_projected_if_the_first_is_along_the_normal() {
        // (-1,0,2) x (0,1,0).
        assert_axes("*ORIENTATION,NAME=O\n-1,0,2,0,1,0\n", [-2.0, 0.0, -1.0]);
    }

    #[test]
    fn a_cylindrical_orientation_is_taken_at_the_origin_of_the_shell() {
        // Radial at node 1 from an axis along z through (0,-3,0).
        let card = "*ORIENTATION,NAME=O,SYSTEM=C\n0,-3,0,0,-3,1\n";
        assert_axes(card, [0.0, 1.0, 0.0]);
    }

    #[test]
    fn an_offset_moves_the_expanded_nodes_against_the_normal_by_parts_of_the_thickness() {
        let with = |offset| format!("MATERIAL=M,OFFSET={offset}\n0.5");
        let deck = text("S4R", TWO_S4R, 0.0, "").replace("MATERIAL=M\n0.5", &with(0.5));
        let model = read_text(deck).unwrap().model;
        let z = [7, 8, 9].map(|node| model.node(node).unwrap()[2]);
        assert_eq!(z, [-0.5, -0.25, 0.0]);
    }

    #[test]
    fn shells_with_different_offsets_at_a_node_get_a_knot() {
        let section = "*SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.5\n";
        let other = "*ELSET,ELSET=ONE\n3\n*SHELL SECTION,ELSET=ONE,MATERIAL=M,OFFSET=0.1\n0.5\n";
        let deck = text("S4R", TWO_S4R, 0.0, "").replace(section, &format!("{section}{other}"));
        assert!(!share(&read_text(deck).unwrap()));
    }
}
