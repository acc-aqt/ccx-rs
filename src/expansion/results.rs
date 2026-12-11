//! The results of the original nodes, from those of their expanded nodes.

use std::collections::{BTreeMap, BTreeSet};

use super::by_element_id;
use super::truss::CORNERS;
use crate::analysis::StepResult;
use crate::constraints::DofMap;
use crate::elements::composite;
use crate::model::{ExpandedNodes, Layers, Model, NodeId, StructuralElement};

impl StructuralElement {
    /// The expanded nodes of its original node `local` that the solid has, each with its
    /// weight in the mean over the thickness, or over the corners of a truss or beam
    /// (map3dto1d2d.f).
    fn weighted_nodes(&self, local: usize) -> Vec<(NodeId, f64)> {
        match &self.expanded {
            ExpandedNodes::CrossSections(sections) => {
                let corners = sections[local][..CORNERS].iter();
                corners.map(|&node| (node, 1.0 / CORNERS as f64)).collect()
            }
            ExpandedNodes::Layers(layers) => {
                let at = layers[local];
                if self.spec.quadratic() && local < self.spec.vertices {
                    let sixth = 1.0 / 6.0;
                    vec![
                        (at.bottom, sixth),
                        (at.middle, 4.0 * sixth),
                        (at.top, sixth),
                    ]
                } else {
                    vec![(at.bottom, 0.5), (at.top, 0.5)]
                }
            }
        }
    }

    /// The expanded nodes of its original node `local` whose forces add up to that of the
    /// node: at an end of a quadratic truss or beam all the nodes of the section, else those
    /// of the mean (map3dto1d2d.f).
    fn summed_nodes(&self, local: usize) -> Vec<NodeId> {
        match &self.expanded {
            ExpandedNodes::CrossSections(sections) if self.spec.quadratic() && local != 1 => {
                sections[local].to_vec()
            }
            _ => (self.weighted_nodes(local).into_iter())
                .map(|(node, _)| node)
                .collect(),
        }
    }

    /// How much it counts in the mean over the elements at a node. ccx counts each corner of
    /// a truss or beam like a whole element of another family (map3dto1d2d.f).
    fn weight(&self) -> f64 {
        match &self.expanded {
            ExpandedNodes::CrossSections(_) => CORNERS as f64,
            ExpandedNodes::Layers(_) => 1.0,
        }
    }
}

/// Gives the original nodes of `result` the results of their expanded nodes: the mean
/// displacement over the thickness ([`take_mean_displacements`]) and the sum of the forces.
/// The nodes of the layers of composite shells get their displacements too.
/// As in ccx the next step starts from these, so a displacement that it holds with
/// `*BOUNDARY,FIXED` or ramps is the mean.
pub fn take_original_results(model: &Model, dofs: &DofMap, result: &mut StepResult) {
    take_mean_displacements(model, dofs, &mut result.displacements);
    take_layer_displacements(model, &mut result.displacements);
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

/// Sets the displacements of the nodes of the layers of composite shells, which no solid of
/// the system has, to those of the shell there (map3dtolayer.f).
fn take_layer_displacements(model: &Model, displacements: &mut [[f64; 3]]) {
    for (index, shell) in by_element_id(model) {
        if shell.layers.is_empty() {
            continue;
        }
        let solid = &model.elements[index];
        let of_solid: Vec<[f64; 3]> = solid.nodes.iter().map(|&n| displacements[n]).collect();
        for (local, outer) in shell.expanded.layers().iter().enumerate() {
            let [xi, eta] = shell.spec.local_coordinates(local);
            let distance = |node| {
                let [a, b] = [outer.bottom, node].map(|n| model.node(n).expect("expanded node"));
                (0..3).map(|i| (b[i] - a[i]).powi(2)).sum::<f64>().sqrt()
            };
            for number in 0..shell.layers.len() {
                let Layers {
                    bottom,
                    middle,
                    top,
                } = outer.of_layer(number);
                for node in [bottom, middle, top] {
                    let zeta = 2.0 * distance(node) / distance(outer.top) - 1.0;
                    displacements[node] =
                        composite::interpolate(solid.kind, [xi, eta, zeta], &of_solid);
                }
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
            let counted = element.weight();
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
            let nodes = element.summed_nodes(local);
            expanded.entry(node).or_default().extend(nodes);
        }
    }
    for (node, nodes) in expanded {
        values[node] = std::array::from_fn(|i| nodes.iter().map(|&n| values[n][i]).sum());
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{TRIANGLES, TWO_CPE3, read};
    use super::*;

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
