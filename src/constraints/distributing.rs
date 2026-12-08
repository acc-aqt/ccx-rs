//! `*COUPLING` with `*DISTRIBUTING` (ccx couplings.f, cloaddistributing.f): a force or a
//! moment on the reference node becomes forces on the nodes of a surface. No constraint is
//! made.

use std::collections::BTreeMap;

use super::input_position;
use crate::elements::face_samples;
use crate::material::{cross, dot, symmetric_eigen};
use crate::model::{DistributingCoupling, Dof, Model, NodeId, NodeShare, Transform};

/// The distributing coupling of the reference node `reference` and the surface of element
/// faces `surface`, from the coordinates of the input: the area weights of the nodes, their
/// weighted centre and the principal axes of the weighted nodes about it. `moments` says
/// which of the DOFs 4, 5 and 6 of the reference node are listed under `*DISTRIBUTING`.
pub(crate) fn distribute_over_surface(
    model: &Model,
    reference: NodeId,
    surface: &str,
    orientation: Option<Transform>,
    moments: [bool; 3],
) -> DistributingCoupling {
    let position = |node: NodeId| input_position(model, node);
    let weights = area_weights(model, surface);
    let mut centre = [0.0; 3];
    for (&node, &weight) in &weights {
        let at = position(node);
        centre = std::array::from_fn(|j| centre[j] + at[j] * weight);
    }
    let arms: Vec<(NodeId, f64, [f64; 3])> = weights
        .iter()
        .map(|(&node, &weight)| (node, weight, sub(position(node), centre)))
        .collect();
    let axes = principal_axes(&arms);
    // The part of an arm across an axis, and the weighted sum of its square per axis.
    let across = |arm: [f64; 3], axis: [f64; 3]| {
        let along = dot(axis, arm);
        std::array::from_fn(|j| arm[j] - along * axis[j])
    };
    let mut inertia = [0.0; 3];
    for &(_, weight, arm) in &arms {
        for k in 0..3 {
            let part: [f64; 3] = across(arm, axes[k]);
            inertia[k] += dot(part, part) * weight;
        }
    }
    let to_reference = sub(position(reference), centre);
    let offset = axes.map(|axis| dot(to_reference, axis));
    let shares = arms.iter().map(|&(node, weight, arm)| {
        let turning: [[f64; 3]; 3] = std::array::from_fn(|k| {
            let turning = cross(axes[k], across(arm, axes[k]));
            turning.map(|component| component * weight / inertia[k])
        });
        let (mut force, mut moment) = ([[0.0; 3]; 3], [[0.0; 3]; 3]);
        for direction in 0..3 {
            let m: [f64; 3] = std::array::from_fn(|k| turning[k][direction]);
            // A force on a reference node off the centre is also a moment about the centre.
            force[direction] = [
                axes[0][direction] * weight + m[1] * offset[2] - m[2] * offset[1],
                axes[1][direction] * weight + m[2] * offset[0] - m[0] * offset[2],
                axes[2][direction] * weight + m[0] * offset[1] - m[1] * offset[0],
            ];
            moment[direction] = m;
        }
        NodeShare {
            node,
            weight,
            force,
            moment,
        }
    });
    DistributingCoupling {
        reference,
        reference_position: position(reference),
        orientation,
        axes,
        shares: shares.collect(),
        moments,
    }
}

impl DistributingCoupling {
    /// The forces on the nodes of the surface that stand for the load `value` on the DOF
    /// `dof` (1 to 6) of the reference node: per node its three global directions, in the
    /// order of ccx (cloaddistributing.f). With an orientation the DOF is a local direction
    /// at the reference node.
    pub fn nodal_forces(&self, dof: Dof, value: f64) -> Vec<((NodeId, Dof), f64)> {
        let direction = (dof - 1) % 3;
        let along = match &self.orientation {
            None => std::array::from_fn(|j| if j == direction { 1.0 } else { 0.0 }),
            Some(orientation) => orientation
                .axes_at(self.reference_position)
                .map(|row| row[direction]),
        };
        let local = self.axes.map(|axis| value * dot(axis, along));
        let mut forces = Vec::with_capacity(3 * self.shares.len());
        for share in &self.shares {
            let coefficients = if dof <= 3 {
                &share.force
            } else {
                &share.moment
            };
            for (global, row) in coefficients.iter().enumerate() {
                forces.push(((share.node, global + 1), dot(local, *row)));
            }
        }
        forces
    }
}

/// The share of the area of the surface that falls to each of its nodes: the integral of
/// its face shape functions with the rule ccx uses, which is the rule of a pressure on the
/// face, over the area of all faces. The corner nodes of quadratic quadrilaterals get
/// negative shares.
fn area_weights(model: &Model, surface: &str) -> BTreeMap<NodeId, f64> {
    let mut areas = BTreeMap::new();
    let mut total = 0.0;
    for &(id, face) in &model.surfaces[surface] {
        let element = &model.elements[model.element_index[&id]];
        let coords: Vec<[f64; 3]> = element
            .nodes
            .iter()
            .map(|&node| input_position(model, node))
            .collect();
        let (local, samples) = face_samples(element.kind, &coords, face);
        let mut nodal = vec![0.0; local.len()];
        for sample in samples {
            let area = sample.weight * dot(sample.normal, sample.normal).sqrt();
            total += area;
            for (share, shape) in nodal.iter_mut().zip(&sample.shape) {
                *share += area * shape;
            }
        }
        for (&index, share) in local.iter().zip(nodal) {
            *areas.entry(element.nodes[index]).or_insert(0.0) += share;
        }
    }
    for area in areas.values_mut() {
        *area /= total;
    }
    areas
}

/// The unit vectors e1, e2, e3 of the weighted nodes with the arms `arms` from their
/// centre: e1 and e2 are the principal axes of the largest and the middle weighted sum of
/// squares, e3 = e1 x e2 (for a plane surface its normal).
fn principal_axes(arms: &[(NodeId, f64, [f64; 3])]) -> [[f64; 3]; 3] {
    let mut spread = [[0.0; 3]; 3];
    for &(_, weight, arm) in arms {
        for j in 0..3 {
            for k in 0..3 {
                spread[j][k] += arm[j] * arm[k] * weight;
            }
        }
    }
    let (_, vectors) = symmetric_eigen(spread);
    let e1 = vectors.map(|row| row[2]);
    let e2 = vectors.map(|row| row[1]);
    [e1, e2, cross(e1, e2)]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|j| a[j] - b[j])
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::{DistributingCoupling, NodeId};

    /// A unit cube of one element of type `kind` and the reference node 30 at `reference`;
    /// the surface TOP is its face z = 1.
    fn cube(kind: &str, reference: &str) -> Deck {
        let (nodes, element) = match kind {
            "C3D8" => ("", "1,1,2,3,4,5,6,7,8"),
            _ => (
                "9,.5,0,0\n10,1,.5,0\n11,.5,1,0\n12,0,.5,0\n13,.5,0,1\n14,1,.5,1\n15,.5,1,1\n\
                 16,0,.5,1\n17,0,0,.5\n18,1,0,.5\n19,1,1,.5\n20,0,1,.5\n",
                "1,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,\n16,17,18,19,20",
            ),
        };
        let text = format!(
            "*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
{nodes}30,{reference}
*ELEMENT,TYPE={kind},ELSET=EALL
{element}
*SURFACE,NAME=TOP
1,S2
*MATERIAL,NAME=EL
*ELASTIC
210000.,.3
*SOLID SECTION,ELSET=EALL,MATERIAL=EL
*COUPLING,REF NODE=30,SURFACE=TOP,CONSTRAINT NAME=C1
*DISTRIBUTING
4,6
*STEP
*STATIC
*END STEP
"
        );
        let source = DeckSource::in_memory([("coupling.inp", text.as_str())]);
        read_deck(&source, "coupling.inp", &mut Vec::new())
            .unwrap_or_else(|error| panic!("{error}"))
    }

    fn coupling(deck: &Deck) -> &DistributingCoupling {
        &deck.model.distributing_couplings[0]
    }

    /// The forces on `nodes` for the load `value` on the DOF `dof` of the reference node.
    fn forces<const N: usize>(deck: &Deck, dof: usize, nodes: [NodeId; N]) -> [[f64; 3]; N] {
        let forces = coupling(deck).nodal_forces(dof, 1.0);
        nodes.map(|node| {
            std::array::from_fn(|direction| {
                let key = (node, direction + 1);
                let found = forces.iter().find(|(at, _)| *at == key);
                found.expect("a force per node and direction").1
            })
        })
    }

    fn assert_close<const N: usize>(actual: [[f64; 3]; N], expected: [[f64; 3]; N]) {
        for (a, e) in actual.iter().flatten().zip(expected.iter().flatten()) {
            assert!((a - e).abs() < 1e-14, "{actual:?} is not {expected:?}");
        }
    }

    #[test]
    fn the_nodes_of_a_linear_face_share_its_area_equally() {
        let deck = cube("C3D8", ".5,.5,3");
        let shares = &coupling(&deck).shares;
        let nodes: Vec<NodeId> = shares.iter().map(|share| share.node).collect();
        assert_eq!(nodes, [5, 6, 7, 8]);
        for share in shares {
            assert!((share.weight - 0.25).abs() < 1e-15, "{share:?}");
        }
    }

    #[test]
    fn the_corners_of_a_quadratic_face_get_negative_shares_of_its_area() {
        // The consistent nodal loads of a uniform pressure on an 8-node face: -1/12 of it
        // on each corner, 1/3 on each midside node.
        let deck = cube("C3D20R", ".5,.5,3");
        for share in &coupling(&deck).shares {
            let expected = if share.node <= 8 {
                -1.0 / 12.0
            } else {
                1.0 / 3.0
            };
            assert!((share.weight - expected).abs() < 1e-15, "{share:?}");
        }
        assert_eq!(coupling(&deck).shares.len(), 8);
    }

    #[test]
    fn a_force_through_the_centre_is_shared_by_area() {
        let deck = cube("C3D8", ".5,.5,3");
        assert_close(forces(&deck, 3, [5, 6, 7, 8]), [[0.0, 0.0, 0.25]; 4]);
    }

    #[test]
    fn a_force_above_the_surface_tilts_it() {
        // The reference node stands 2 above the centre: a unit force along x is a moment of
        // 2 about y at the centre, f_z = -2 x, besides the shared force.
        let deck = cube("C3D8", ".5,.5,3");
        let expected = [
            [0.25, 0.0, 1.0],
            [0.25, 0.0, -1.0],
            [0.25, 0.0, -1.0],
            [0.25, 0.0, 1.0],
        ];
        assert_close(forces(&deck, 1, [5, 6, 7, 8]), expected);
    }

    #[test]
    fn a_moment_about_the_normal_turns_the_nodes_about_the_centre() {
        // f = M (n x r) w / sum(w r^2), with w = 1/4 and r^2 = 1/2 at every node.
        let deck = cube("C3D8", ".5,.5,3");
        let expected = [
            [0.25, -0.25, 0.0],
            [0.25, 0.25, 0.0],
            [-0.25, 0.25, 0.0],
            [-0.25, -0.25, 0.0],
        ];
        assert_close(forces(&deck, 6, [5, 6, 7, 8]), expected);
    }

    #[test]
    fn a_force_beside_the_centre_is_also_a_moment_about_it() {
        // The reference node stands 1/2 beside the centre along -x: a unit force along z is
        // a moment of 1/2 about y at the centre, which unloads the nodes at x = 1.
        let deck = cube("C3D8", "0,.5,3");
        let expected = [
            [0.0, 0.0, 0.5],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.5],
        ];
        assert_close(forces(&deck, 3, [5, 6, 7, 8]), expected);
    }
}
