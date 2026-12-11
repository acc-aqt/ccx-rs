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
    let mut in_plane = false;
    for &(id, face) in faces {
        let element = element_of(model, id)?;
        edge_of(element, id, face)?;
        in_plane |= element.spec.family.is_2d();
    }
    let normal = match normal {
        Some(normal) => normal,
        None => mean_normal(model, faces)?,
    };
    if in_plane && normal[2].abs() > NO_COMPONENT {
        return Err(format!(
            "the normal of a section of 2D elements must lie in their plane, but its third \
             component is {}",
            normal[2]
        ));
    }
    let splits = split_nodes(model, faces)?;
    tie_sides(equations, &splits, normal, reference, !in_plane)
}

/// Ties the two ends of a beam element that a pre-tension section stands in for (ccx
/// pretensionsections.f): DOF 1 of `reference` is how far they come closer along `normal`,
/// by default the direction from the first end to the second. The dependent DOF is that of
/// the largest component of the normal at the second end, else at the first, that no MPC
/// has yet. The error is the message for the card.
pub(crate) fn tie_ends(
    model: &Model,
    equations: &mut Equations,
    ends: [NodeId; 2],
    normal: Option<[f64; 3]>,
    reference: NodeId,
) -> Result<(), String> {
    let [first, second] = ends;
    let normal = match normal {
        Some(normal) => normal,
        None => {
            let [from, to] = ends.map(|node| model.node(node).expect("validated node"));
            unit(std::array::from_fn(|i| to[i] - from[i]))
                .ok_or_else(|| format!("nodes {first} and {second} of the beam coincide"))?
        }
    };
    let mut largest_first = [0, 1, 2];
    largest_first.sort_by(|&a, &b| normal[b].abs().total_cmp(&normal[a].abs()));
    for i in largest_first {
        if normal[i].abs() < NO_COMPONENT {
            continue;
        }
        let (dependent, other, sign) = if !equations.is_dependent(second, i + 1) {
            (second, first, 1.0)
        } else if !equations.is_dependent(first, i + 1) {
            (first, second, -1.0)
        } else {
            continue;
        };
        let along = (0..3).map(|k| (i + k) % 3);
        let along = along.filter(|&k| normal[k].abs() > NO_COMPONENT);
        let mut terms: Vec<_> = along
            .flat_map(|k| {
                [
                    term(dependent, k + 1, sign * normal[k]),
                    term(other, k + 1, -sign * normal[k]),
                ]
            })
            .collect();
        terms.push(term(reference, 1, 1.0));
        return equations.push(Equation::homogeneous(terms));
    }
    Err(format!(
        "all DOFs of nodes {first} and {second} along the normal are already dependent DOFs \
         of MPCs"
    ))
}

/// The plane strain, axisymmetric or shell element of a face of a pre-tension section.
fn element_of(model: &Model, id: ElementId) -> Result<&StructuralElement, String> {
    let element = model.structural_element(id);
    let taken = |e: &&StructuralElement| {
        matches!(
            e.spec.family,
            Family::PlaneStrain | Family::Axisymmetric | Family::Shell
        )
    };
    element.filter(taken).ok_or_else(|| {
        format!(
            "element {id} of the surface is not a plane strain, axisymmetric or shell element, \
             which is not supported"
        )
    })
}

/// The edge of the element that face `face` of a surface is. That of a plane element is its
/// edge; those of a shell are the faces of its expanded solid, 3 and on along its edges.
fn edge_of(element: &StructuralElement, id: ElementId, face: usize) -> Result<usize, String> {
    if element.spec.family != Family::Shell {
        return Ok(face);
    }
    face.checked_sub(2)
        .filter(|&edge| edge >= 1)
        .ok_or_else(|| {
            format!(
                "face S{face} of the shell element {id} is not on an edge, which a pre-tension \
             section must be"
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
    for &(id, face) in faces {
        let element = element_of(model, id)?;
        let edge = edge_of(element, id, face)?;
        let normal = edge_normal(model, element, edge)
            .ok_or_else(|| format!("edge {edge} of element {id} has no normal"))?;
        for (sum, component) in sum.iter_mut().zip(normal) {
            *sum += component;
        }
    }
    unit(sum).ok_or_else(|| "the normals of the surface cancel out: give the normal".to_string())
}

/// The unit normal of an edge, out of its element and across the element's normal at the
/// middle of the edge. As in ccx that of a quadratic element is normal to the line from its
/// first end to its midside node, which matters where it is curved.
fn edge_normal(model: &Model, element: &StructuralElement, edge: usize) -> Option<[f64; 3]> {
    let nodes = element.nodes.iter();
    let coords: Vec<[f64; 3]> = nodes
        .map(|&node| model.node(node).expect("validated node"))
        .collect();
    let places: Vec<usize> = edge_places(element, edge).collect();
    let (start, end) = (coords[places[0]], coords[*places.last()?]);
    let along = std::array::from_fn(|i| end[i] - start[i]);
    let middle = element.spec.vertices + edge - 1;
    unit(cross(along, element.spec.normal(&coords, middle)))
}

/// Gives the elements of the faces new nodes there, in the order of the faces.
fn split_nodes(model: &mut Model, faces: &[(ElementId, usize)]) -> Result<Vec<Split>, String> {
    let mut splits: Vec<Split> = Vec::new();
    let mut split_at: BTreeMap<NodeId, usize> = BTreeMap::new();
    let mut made = Vec::new();
    for &(id, face) in faces {
        let element = element_of(model, id)?;
        let edge = edge_of(element, id, face)?;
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

/// Per node of the section MPCs against sliding, along the tangent and, if `across` (shells),
/// along the binormal too, and one along the normal. Along it the first node gets the offset
/// of the reference node and the others that of the first. ccx multiplies the terms of the
/// first one by the area of the section, which changes nothing.
fn tie_sides(
    equations: &mut Equations,
    splits: &[Split],
    normal: [f64; 3],
    reference: NodeId,
    across: bool,
) -> Result<(), String> {
    let tangent = tangent_of(normal);
    let binormal = cross(normal, tangent);
    let [along_normal, along_tangent, along_binormal] = dependent_dofs(normal, tangent, binormal);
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
        if across {
            let sliding = overlap(split, binormal, along_binormal, 1.0);
            equations.push(Equation::homogeneous(sliding.collect()))?;
        }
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

/// The components of the normal, the tangent and the binormal that the MPCs take as
/// dependent: each a different one.
fn dependent_dofs(normal: [f64; 3], tangent: [f64; 3], binormal: [f64; 3]) -> [usize; 3] {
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
    *ORDERS
        .iter()
        .find(usable)
        .expect("three vectors at right angles")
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
        let section = "*SOLID SECTION,ELSET=EALL,MATERIAL=M\n";
        read_with(section, nodes, elements, surface, normal)
    }

    /// As [`read`], with the section card `section` of the elements.
    fn read_with(
        section: &str,
        nodes: &str,
        elements: &str,
        surface: &str,
        normal: &str,
    ) -> Result<Deck, String> {
        let deck = format!(
            "*NODE\n{nodes}20,9,9,0\n*ELEMENT,{elements}*ELSET,ELSET=EALL,GENERATE\n1,9\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n{section}\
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

    /// Two S8 shells in a row along y, as in suite deck pret7.
    fn shells(surface: &str, normal: &str) -> Result<Deck, String> {
        let nodes = "1,0,2,0\n2,0,1,0\n3,1,1,0\n4,1,2,0\n5,0,1.5,0\n6,.5,1,0\n7,1,1.5,0\n\
                     8,.5,2,0\n9,0,0,0\n10,1,0,0\n11,0,.5,0\n12,.5,0,0\n13,1,.5,0\n";
        let elements = "TYPE=S8\n1,1,2,3,4,5,6,7,8\n2,2,9,10,3,11,12,13,6\n";
        let section = "*SHELL SECTION,ELSET=EALL,MATERIAL=M\n.1\n";
        read_with(section, nodes, elements, surface, normal)
    }

    #[test]
    fn a_section_of_shells_ties_its_sides_in_both_directions_along_it() {
        // S4 is edge 2 of the shell, nodes 2, 3 and 6; the normal is (0, -1, 0), out of it.
        let deck = shells("1,S4", "").unwrap();
        assert_eq!(
            deck.model.structural_elements[&0].nodes[..4],
            [1, 21, 22, 4]
        );
        assert_eq!(deck.model.structural_elements[&0].nodes[5], 23);
        let expected = vec![
            vec![(21, 1, -1.0), (2, 1, 1.0)],
            vec![(21, 3, -1.0), (2, 3, 1.0)],
            vec![(21, 2, 1.0), (2, 2, -1.0), (20, 1, 1.0)],
            vec![(22, 1, -1.0), (3, 1, 1.0)],
            vec![(22, 3, -1.0), (3, 3, 1.0)],
            vec![(22, 2, 1.0), (3, 2, -1.0), (21, 2, -1.0), (2, 2, 1.0)],
        ];
        assert_eq!(mpcs(&deck, 6), expected);
    }

    #[test]
    fn a_section_of_shells_may_lean_out_of_their_plane() {
        let deck = shells("1,S4", "0.,-3.,4.\n").unwrap();
        let normal = &mpcs(&deck, 3)[2];
        let expected = [(21, 2, 0.6), (21, 3, -0.8), (2, 2, -0.6), (2, 3, 0.8)];
        for (term, expected) in normal.iter().zip(expected) {
            assert_eq!((term.0, term.1), (expected.0, expected.1));
            assert!((term.2 - expected.2).abs() < 1e-15, "{term:?}");
        }
    }

    #[test]
    fn the_top_and_bottom_of_a_shell_are_no_section() {
        for face in ["S1", "S2"] {
            let error = shells(&format!("1,{face}"), "").map(|_| ()).unwrap_err();
            assert!(error.contains("edge"), "{error}");
        }
    }

    /// A B31 element from node 1 at the origin to node 2 at (0, 2, 0), cut by a section with
    /// `normal`, after the cards `before`. Node 20 is the reference node.
    fn beam(before: &str, normal: &str) -> Result<Deck, String> {
        let deck = format!(
            "*NODE\n1,0,0,0\n2,0,2,0\n3,1,0,0\n20,9,9,0\n*ELEMENT,TYPE=B31,ELSET=EB\n1,1,2\n\
             *MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *BEAM SECTION,ELSET=EB,MATERIAL=M,SECTION=RECT\n.1,.1\n0.,0.,1.\n{before}\
             *PRE-TENSION SECTION,ELEMENT=1,NODE=20\n{normal}*STEP\n*STATIC\n*END STEP\n"
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new()).map_err(|error| error.to_string())
    }

    #[test]
    fn a_beam_element_gives_way_to_a_tie_between_its_nodes() {
        let deck = beam("", "").unwrap();
        assert!(deck.model.elements.is_empty());
        assert!(deck.model.structural_elements.is_empty());
        assert_eq!(deck.model.element_sets["EB"], []);
        // The normal runs from node 1 to node 2; a positive offset shortens the beam.
        let expected = vec![vec![(2, 2, 1.0), (1, 2, -1.0), (20, 1, 1.0)]];
        assert_eq!(mpcs(&deck, 1), expected);
    }

    #[test]
    fn the_tie_of_a_beam_takes_the_largest_component_of_the_normal_that_is_free() {
        let deck = beam("", "3.,4.,0.\n").unwrap();
        let expected = [
            (2, 2, 0.8),
            (1, 2, -0.8),
            (2, 1, 0.6),
            (1, 1, -0.6),
            (20, 1, 1.0),
        ];
        let terms = &mpcs(&deck, 1)[0];
        assert_eq!(terms.len(), expected.len());
        for (term, expected) in terms.iter().zip(expected) {
            assert_eq!((term.0, term.1), (expected.0, expected.1));
            assert!((term.2 - expected.2).abs() < 1e-15, "{term:?}");
        }
        let taken = "*EQUATION\n2\n2,2,1.,3,2,-1.\n";
        let deck = beam(taken, "").unwrap();
        let expected = vec![(1, 2, -1.0), (2, 2, 1.0), (20, 1, 1.0)];
        assert_eq!(mpcs(&deck, 2)[1], expected);
        let both = "*EQUATION\n2\n2,2,1.,3,2,-1.\n2\n1,2,1.,3,2,-1.\n";
        let error = beam(both, "").map(|_| ()).unwrap_err();
        assert!(error.contains("all DOFs"), "{error}");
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
