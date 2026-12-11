//! `*PRE-TENSION SECTION` (ccx pretensionsections.f): the mesh is cut along a surface and the
//! MPCs tie its two sides, up to an offset along the normal that the reference node holds.

use std::collections::BTreeMap;

use super::{Equations, term};
use crate::elements::Family;
use crate::material::cross;
use crate::model::{ElementId, Equation, Model, NodeId, StructuralElement};

/// Components of the normal that are smaller are left out of the MPCs.
const NO_COMPONENT: f64 = 1e-10;

/// Components that are smaller are not taken as dependent.
const SMALL_COMPONENT: f64 = 1e-3;

/// Closer to the x-axis than this cosine, a normal takes its tangent from the y-axis.
const ALONG_X: f64 = 0.95;

/// A node of a pre-tension section, on both of its sides.
#[derive(Clone, Copy)]
struct Split {
    node: NodeId,
    /// The node made for the elements of the surface.
    partner: NodeId,
}

/// Cuts the mesh along the faces: their elements get nodes of their own there. DOF 1 of
/// `reference` is how far the sides overlap along `normal`, by default the mean normal of
/// the faces; they do not move along each other or turn against each other. The error is the
/// message for the card.
pub(crate) fn cut_along(
    model: &mut Model,
    equations: &mut Equations,
    faces: &[(ElementId, usize)],
    normal: Option<[f64; 3]>,
    reference: NodeId,
) -> Result<(), String> {
    for &(id, _) in faces {
        element_of(model, id)?;
    }
    let normal = match normal {
        Some(normal) => normal,
        None => mean_normal(model, faces)?,
    };
    if normal[2].abs() > NO_COMPONENT {
        return Err(format!(
            "the normal of a section of 2D elements must lie in their plane, but its third \
             component is {}",
            normal[2]
        ));
    }
    let splits = split_nodes(model, faces)?;
    tie_sides(equations, &splits, normal, reference)
}

/// The 2D element of a face of a pre-tension section.
fn element_of(model: &Model, id: ElementId) -> Result<&StructuralElement, String> {
    let element = model.structural_element(id);
    let taken = |e: &&StructuralElement| {
        matches!(e.spec.family, Family::PlaneStrain | Family::Axisymmetric)
    };
    element.filter(taken).ok_or_else(|| {
        format!(
            "element {id} of the surface is not a plane strain or axisymmetric element, which \
             is not supported"
        )
    })
}

/// The places of the nodes of edge `edge` in the element: its ends, then its midside node.
fn edge_places(element: &StructuralElement, edge: usize) -> impl Iterator<Item = usize> + use<> {
    let (first, vertices) = (edge - 1, element.spec.vertices);
    let midside = element.spec.quadratic().then_some(vertices + first);
    [first, (first + 1) % vertices].into_iter().chain(midside)
}

/// The mean of the normals at the middles of the faces (calcnormal.f).
fn mean_normal(model: &Model, faces: &[(ElementId, usize)]) -> Result<[f64; 3], String> {
    let mut sum = [0.0; 3];
    for &(id, edge) in faces {
        let normal = edge_normal(model, element_of(model, id)?, edge)
            .ok_or_else(|| format!("edge {edge} of element {id} has no normal"))?;
        for (sum, component) in sum.iter_mut().zip(normal) {
            *sum += component;
        }
    }
    unit(sum).ok_or_else(|| "the normals of the surface cancel out: give the normal".to_string())
}

/// The unit normal of an edge, out of its element. As in ccx that of a quadratic element is
/// normal to the line from its first end to its midside node, which matters where it is curved.
fn edge_normal(model: &Model, element: &StructuralElement, edge: usize) -> Option<[f64; 3]> {
    let nodes = element.nodes.iter();
    let coords: Vec<[f64; 3]> = nodes
        .map(|&node| model.node(node).expect("validated node"))
        .collect();
    let places: Vec<usize> = edge_places(element, edge).collect();
    let (start, end) = (coords[places[0]], coords[*places.last()?]);
    let along = std::array::from_fn(|i| end[i] - start[i]);
    unit(cross(along, element.spec.normal(&coords, places[0])))
}

/// Gives the elements of the faces new nodes there, in the order of the faces.
fn split_nodes(model: &mut Model, faces: &[(ElementId, usize)]) -> Result<Vec<Split>, String> {
    let mut splits: Vec<Split> = Vec::new();
    let mut split_at: BTreeMap<NodeId, usize> = BTreeMap::new();
    let mut made = Vec::new();
    for &(id, edge) in faces {
        let element = element_of(model, id)?;
        let on_edge: Vec<(usize, NodeId)> = edge_places(element, edge)
            .map(|local| (local, element.nodes[local]))
            .collect();
        let index = model.element_index[&id];
        for (local, node) in on_edge {
            if made.contains(&node) {
                return Err(format!(
                    "two faces of element {id} in the surface share a node, which is not \
                     supported"
                ));
            }
            let split = *split_at.entry(node).or_insert_with(|| {
                let at = model.node(node).expect("validated node");
                splits.push(Split {
                    node,
                    partner: model.add_node(at),
                });
                splits.len() - 1
            });
            let partner = splits[split].partner;
            made.push(partner);
            model.elements[index].nodes[local] = partner;
            let element = model.structural_elements.get_mut(&index);
            element.expect("a structural element").nodes[local] = partner;
        }
    }
    Ok(splits)
}

/// Per node of the section an MPC against sliding and one along the normal. Along it the
/// first node gets the offset of the reference node and the others that of the first. ccx
/// multiplies the terms of the first one by the area of the section, which changes nothing.
fn tie_sides(
    equations: &mut Equations,
    splits: &[Split],
    normal: [f64; 3],
    reference: NodeId,
) -> Result<(), String> {
    let tangent = tangent_of(normal);
    let binormal = cross(normal, tangent);
    let [along_normal, along_tangent] = dependent_dofs(normal, tangent, binormal);
    // The displacement along `direction` on the one side less that on the other.
    let overlap = |split: Split, direction: [f64; 3], first: usize, sign: f64| {
        [(split.partner, -sign), (split.node, sign)]
            .into_iter()
            .flat_map(move |(node, sign)| {
                (0..3)
                    .map(move |k| (first + k) % 3)
                    .filter(move |&i| direction[i].abs() > NO_COMPONENT)
                    .map(move |i| term(node, i + 1, sign * direction[i]))
            })
    };
    for &split in splits {
        let sliding = overlap(split, tangent, along_tangent, 1.0);
        equations.push(Equation::homogeneous(sliding.collect()))?;
        let mut terms: Vec<_> = overlap(split, normal, along_normal, 1.0).collect();
        if split.node == splits[0].node {
            terms.push(term(reference, 1, 1.0));
        } else {
            terms.extend(overlap(splits[0], normal, along_normal, -1.0));
        }
        equations.push(Equation::homogeneous(terms))?;
    }
    Ok(())
}

/// A unit vector across the normal.
fn tangent_of(normal: [f64; 3]) -> [f64; 3] {
    let axis = usize::from(normal[0].abs() >= ALONG_X);
    let across = std::array::from_fn(|i| f64::from(u8::from(i == axis)) - normal[axis] * normal[i]);
    unit(across).expect("the axis is not along the normal")
}

/// The components of the normal and the tangent that the MPCs take as dependent: different
/// ones, so that the binormal could take the third.
fn dependent_dofs(normal: [f64; 3], tangent: [f64; 3], binormal: [f64; 3]) -> [usize; 2] {
    const ORDERS: [[usize; 3]; 6] = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let usable = |&&[n, t, b]: &&[usize; 3]| {
        let components = [normal[n], tangent[t], binormal[b]];
        components.iter().all(|c| c.abs() > SMALL_COMPONENT)
    };
    let [n, t, _] = ORDERS
        .iter()
        .find(usable)
        .expect("three vectors at right angles");
    [*n, *t]
}

fn unit(vector: [f64; 3]) -> Option<[f64; 3]> {
    let length = vector.iter().map(|c| c * c).sum::<f64>().sqrt();
    (length > 0.0).then(|| vector.map(|c| c / length))
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, read_deck};
    use crate::model::{Dof, NodeId};

    /// The mesh cut by `surface` with `normal`, a data line or nothing. Node 20 is the
    /// reference node.
    fn read(nodes: &str, elements: &str, surface: &str, normal: &str) -> Result<Deck, String> {
        let deck = format!(
            "*NODE\n{nodes}20,9,9,0\n*ELEMENT,{elements}*ELSET,ELSET=EALL,GENERATE\n1,9\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n*SOLID SECTION,ELSET=EALL,MATERIAL=M\n\
             *SURFACE,NAME=S\n{surface}\n*PRE-TENSION SECTION,SURFACE=S,NODE=20\n{normal}\
             *STEP\n*STATIC\n*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
    }

    /// Two CPE8 elements in a row, as in suite deck pret6.
    fn strip(surface: &str, normal: &str) -> Result<Deck, String> {
        let nodes = "1,0,0,0\n2,1,0,0\n3,2,0,0\n4,0,1,0\n5,1,1,0\n6,2,1,0\n8,.5,0,0\n\
                     9,1.5,0,0\n10,0,.5,0\n11,1,.5,0\n12,2,.5,0\n13,.5,1,0\n14,1.5,1,0\n";
        let elements = "TYPE=CPE8\n1,1,2,5,4,8,11,13,10\n2,2,3,6,5,9,12,14,11\n";
        read(nodes, elements, surface, normal)
    }

    /// The terms of the first MPCs.
    fn mpcs(deck: &Deck, count: usize) -> Vec<Vec<(NodeId, Dof, f64)>> {
        let equations = deck.equations.as_slice()[..count].iter();
        equations
            .map(|e| {
                let terms = e.terms.iter();
                terms.map(|t| (t.node, t.dof, t.coefficient)).collect()
            })
            .collect()
    }

    #[test]
    fn the_elements_of_the_surface_get_nodes_of_their_own_that_mpcs_tie() {
        let deck = strip("1,S2", "").unwrap();
        let nodes = |index: usize| &deck.model.structural_elements[&index].nodes[..];
        assert_eq!(nodes(0), [1, 21, 22, 4, 8, 23, 13, 10]);
        assert_eq!(nodes(1), [2, 3, 6, 5, 9, 12, 14, 11]);
        assert_eq!(deck.model.node(21), Some([1.0, 0.0, 0.0]));
        assert_eq!(deck.model.node(22), Some([1.0, 1.0, 0.0]));
        assert_eq!(deck.model.node(23), Some([1.0, 0.5, 0.0]));
        let first = [(21, 1, -1.0), (2, 1, 1.0)];
        let follows = |partner, node| {
            vec![
                vec![(partner, 2, -1.0), (node, 2, 1.0)],
                vec![
                    (partner, 1, -1.0),
                    (node, 1, 1.0),
                    (21, 1, 1.0),
                    (2, 1, -1.0),
                ],
            ]
        };
        let mut expected = vec![vec![(21, 2, -1.0), (2, 2, 1.0)]];
        expected.push(first.into_iter().chain([(20, 1, 1.0)]).collect());
        expected.extend(follows(22, 5));
        expected.extend(follows(23, 11));
        assert_eq!(mpcs(&deck, 6), expected);
    }

    #[test]
    fn elements_that_share_a_node_of_the_section_share_its_new_node() {
        // The squares 1 and 2 stand on 3; the section runs under both.
        let nodes = "1,0,0,0\n2,2,0,0\n3,2,1,0\n4,1,1,0\n5,0,1,0\n6,0,2,0\n7,1,2,0\n8,2,2,0\n";
        let elements = "TYPE=CPE4\n1,5,4,7,6\n2,4,3,8,7\n";
        let deck = read(nodes, elements, "1,S1\n2,S1", "").unwrap();
        let model = &deck.model;
        assert_eq!(model.structural_elements[&0].nodes, [21, 22, 7, 6]);
        assert_eq!(model.structural_elements[&1].nodes, [22, 23, 8, 7]);
        // The normal is (0, -1, 0), out of the elements.
        let offset = vec![(21, 2, 1.0), (5, 2, -1.0), (20, 1, 1.0)];
        assert_eq!(mpcs(&deck, 2)[1], offset);
    }

    /// The MPCs of a section across `normal`.
    fn oblique(normal: &str) -> Vec<Vec<(NodeId, Dof, f64)>> {
        let nodes = "1,-4,0,0\n2,3,0,0\n3,0,4,0\n";
        let deck = read(nodes, "TYPE=CPE3\n1,1,2,3\n", "1,S2", normal).unwrap();
        mpcs(&deck, 2)
    }

    #[test]
    fn a_normal_that_is_not_given_is_that_of_the_surface() {
        let given = oblique("8.,6.,0.\n");
        for (terms, expected) in given.iter().zip([
            &[(21, 2, 0.8), (21, 1, -0.6), (2, 2, -0.8), (2, 1, 0.6)][..],
            &[
                (21, 1, -0.8),
                (21, 2, -0.6),
                (2, 1, 0.8),
                (2, 2, 0.6),
                (20, 1, 1.0),
            ],
        ]) {
            assert_eq!(terms.len(), expected.len());
            for (term, expected) in terms.iter().zip(expected) {
                assert_eq!((term.0, term.1), (expected.0, expected.1));
                assert!((term.2 - expected.2).abs() < 1e-15, "{term:?}");
            }
        }
        assert_eq!(oblique(""), given);
    }

    #[test]
    fn sections_that_are_not_supported_are_errors() {
        for (surface, normal, message) in [
            ("1,S2", "0.,0.,1.\n", "must lie in their plane"),
            ("1,S2", "0.,0.,0.\n", "normal"),
            ("1,S2", "1.,0.,0.\n1.,0.,0.\n", "one data line"),
            ("1,S1\n1,S2", "", "two faces of element 1"),
            ("1,S5", "", "no edge 5"),
        ] {
            let error = strip(surface, normal).map(|_| ()).unwrap_err();
            assert!(error.contains(message), "{error}");
        }
    }
}
