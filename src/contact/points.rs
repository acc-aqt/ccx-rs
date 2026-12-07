//! The integration points of a slave face (ccx slavintpoints.f, treatmasterface.f,
//! sutherland_hodgman.f). They depend on the master faces opposite the slave face: the slave
//! face is cut along the edges of every master face it overlaps, each piece is divided into
//! triangles around its centre, and every triangle gets a seven-point rule. So no integration
//! point straddles a master edge, where the master normal jumps.
//!
//! The master faces are found by walking: first the faces opposite the slave nodes, then,
//! over every master edge that cut the slave face (an active edge), the face on its other
//! side.

use std::collections::{BTreeSet, HashSet};

use super::master::{Master, Plane, Planes};
use super::projection::pierce;
use super::{SurfaceFace, corner_natural, unit};
use crate::elements::{FaceShape, face_sample};
use crate::material::{cross, dot};
use crate::model::NodeId;

/// ccx gauss2d6 and weight2d6: seven points in the unit triangle; the weights add up to 1/2.
const TRIANGLE_RULE: [([f64; 2], f64); 7] = [
    ([0.333_333_333_333_333, 0.333_333_333_333_333], 0.1125),
    (
        [0.797_426_985_353_087, 0.101_286_507_323_456],
        0.062_969_590_272_413,
    ),
    (
        [0.101_286_507_323_456, 0.797_426_985_353_087],
        0.062_969_590_272_413,
    ),
    (
        [0.101_286_507_323_456, 0.101_286_507_323_456],
        0.062_969_590_272_413,
    ),
    (
        [0.470_142_064_105_115, 0.059_715_871_789_770],
        0.066_197_076_394_253,
    ),
    (
        [0.059_715_871_789_770, 0.470_142_064_105_115],
        0.066_197_076_394_253,
    ),
    (
        [0.470_142_064_105_115, 0.470_142_064_105_115],
        0.066_197_076_394_253,
    ),
];

/// How far the slave nodes are moved towards the middle of the face before the master face
/// opposite to them is looked up.
const SHRINK: f64 = 0.1;

/// The convex pieces a master face is cut along, as face-local nodes: a six-node face gives
/// four triangles, an eight-node face four triangles and the quadrilateral between them.
fn convex_pieces(shape: FaceShape) -> &'static [&'static [usize]] {
    match shape {
        FaceShape::Tri3 => &[&[0, 1, 2]],
        FaceShape::Quad4 => &[&[0, 1, 2, 3]],
        FaceShape::Tri6 => &[&[0, 3, 5], &[3, 1, 4], &[4, 2, 5], &[3, 4, 5]],
        FaceShape::Quad8 => &[
            &[0, 4, 7],
            &[4, 1, 5],
            &[5, 2, 6],
            &[6, 3, 7],
            &[4, 5, 6, 7],
        ],
    }
}

/// An integration point of a slave face: natural coordinates and weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct SlavePoint {
    pub natural: [f64; 2],
    pub weight: f64,
}

/// The integration points of the slave face `face` opposite the master surface `master`,
/// both at the nodal positions `position`.
pub(super) fn slave_points(
    face: &SurfaceFace,
    master: &Master,
    planes: &Planes,
    position: &dyn Fn(NodeId) -> [f64; 3],
) -> Result<Vec<SlavePoint>, String> {
    let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
    let count = nodes.len();
    let quadratic = matches!(face.shape, FaceShape::Tri6 | FaceShape::Quad8);
    // The outline of the face: with midside nodes, each one after the corner it follows.
    let outline: Vec<[f64; 3]> = if quadratic {
        (0..count / 2)
            .flat_map(|j| [nodes[j], nodes[count / 2 + j]])
            .collect()
    } else {
        nodes.clone()
    };
    let mut middle = [0.0; 3];
    for node in &nodes {
        for i in 0..3 {
            middle[i] += node[i];
        }
    }
    let middle = middle.map(|m| m / count as f64);
    let mean_plane = mean_plane(face.shape, &nodes, middle);
    let outline: Vec<[f64; 3]> = match face.shape {
        FaceShape::Tri3 => outline,
        _ => outline.iter().map(|&p| onto(&mean_plane, p)).collect(),
    };

    let mut cutter = Cutter {
        face,
        nodes: &nodes,
        outline: &outline,
        mean_plane,
        master,
        position,
        active: Vec::new(),
        area: 0.0,
        points: Vec::new(),
    };
    // The master faces opposite the slave nodes, in the order of their element and face
    // numbers; a face that looks the same way as the slave face is not opposite to it.
    let mut opposite: BTreeSet<(usize, usize)> = BTreeSet::new();
    for node in &nodes {
        let moved: [f64; 3] =
            std::array::from_fn(|i| node[i] - 2.0 * SHRINK * (node[i] - middle[i]));
        let Some(triangle) = planes.crossed_by_line(master, moved, mean_plane.normal) else {
            continue;
        };
        let master_face = master.triangles[triangle].face;
        let facing = dot(mean_plane.normal, planes.of(triangle).face.normal);
        if facing < -0.7 {
            opposite.insert((master.faces[master_face].code, master_face));
        }
    }
    let mut covered: HashSet<usize> = HashSet::new();
    for &(_, master_face) in &opposite {
        if covered.insert(master_face) {
            cutter.cut_along(master_face)?;
        }
    }
    while let Some(&(edge, activated_by)) = cutter.active.first() {
        let edge = &master.edges[edge];
        let beyond = if master.triangles[edge.triangle].face == activated_by {
            master.neighbours[edge.triangle][edge.opposite]
        } else {
            Some(edge.triangle)
        };
        let next = beyond
            .map(|triangle| master.triangles[triangle].face)
            .filter(|&master_face| covered.insert(master_face));
        match next {
            Some(master_face) => cutter.cut_along(master_face)?,
            None => {
                cutter.active.remove(0);
            }
        }
    }
    Ok(cutter.points)
}

/// The plane a slave face is cut in: through its middle, normal to the mean of the face
/// normals at its nodes; a three-node face is its own plane.
fn mean_plane(shape: FaceShape, nodes: &[[f64; 3]], middle: [f64; 3]) -> Plane {
    if shape == FaceShape::Tri3 {
        let side = |from: usize, to: usize| -> [f64; 3] {
            std::array::from_fn(|i| nodes[to][i] - nodes[from][i])
        };
        let normal = unit(cross(side(0, 1), side(1, 2)));
        return Plane {
            normal,
            offset: -dot(normal, nodes[0]),
        };
    }
    let mut normal = [0.0; 3];
    for local in 0..nodes.len() {
        let at_node = unit(face_sample(shape, nodes, corner_natural(shape, local), 1.0).normal);
        for i in 0..3 {
            normal[i] += at_node[i];
        }
    }
    let normal = unit(normal);
    Plane {
        normal,
        offset: -dot(normal, middle),
    }
}

/// `point` moved along the normal of `plane` onto it.
fn onto(plane: &Plane, point: [f64; 3]) -> [f64; 3] {
    let distance = plane.distance(point);
    std::array::from_fn(|i| point[i] - distance * plane.normal[i])
}

struct Cutter<'a> {
    face: &'a SurfaceFace,
    /// The nodes of the slave face.
    nodes: &'a [[f64; 3]],
    /// Its outline in the mean plane.
    outline: &'a [[f64; 3]],
    mean_plane: Plane,
    master: &'a Master,
    position: &'a dyn Fn(NodeId) -> [f64; 3],
    /// The active edges, by catalogue number, each with the master face that made it active
    /// (ccx `iactiveline`).
    active: Vec<(usize, usize)>,
    /// The area of the slave face covered so far, in natural coordinates.
    area: f64,
    points: Vec<SlavePoint>,
}

impl Cutter<'_> {
    fn cut_along(&mut self, master_face: usize) -> Result<(), String> {
        let face = &self.master.faces[master_face];
        for piece in convex_pieces(face.shape) {
            let nodes: Vec<NodeId> = piece.iter().map(|&local| face.nodes[local]).collect();
            self.cut_along_piece(master_face, &nodes)?;
        }
        Ok(())
    }

    /// ccx treatmasterface.f: the part of the slave face inside one convex piece of a master
    /// face, divided into triangles with integration points.
    fn cut_along_piece(&mut self, master_face: usize, nodes: &[NodeId]) -> Result<(), String> {
        let piece: Vec<[f64; 3]> = nodes
            .iter()
            .map(|&n| onto(&self.mean_plane, (self.position)(n)))
            .collect();
        let overlap = self.overlap(master_face, nodes, &piece)?;
        if overlap.len() < 3 {
            return Ok(());
        }
        // A triangle is taken as it is; anything larger is fanned out around its centre.
        let (centre, corners) = if overlap.len() == 3 {
            (overlap[2], &overlap[..2])
        } else {
            let mut centre = [0.0; 3];
            for vertex in &overlap {
                for i in 0..3 {
                    centre[i] += vertex[i];
                }
            }
            (centre.map(|c| c / overlap.len() as f64), &overlap[..])
        };
        let triangles = if overlap.len() == 3 { 1 } else { corners.len() };
        let normal = self.mean_plane.normal;
        let natural = |point: [f64; 3]| pierce(self.face.shape, self.nodes, point, normal);
        let c = natural(centre);
        let (whole, slack) = match self.face.shape {
            FaceShape::Quad4 | FaceShape::Quad8 => (4.0, 1e-3),
            FaceShape::Tri3 | FaceShape::Tri6 => (0.5, 1e-4),
        };
        for k in 0..triangles {
            let a = natural(corners[k]);
            let b = natural(corners[(k + 1) % corners.len()]);
            let (p1, p2) = ([a[0] - c[0], a[1] - c[1]], [b[0] - c[0], b[1] - c[1]]);
            let area = p1[1].mul_add(p2[0], -(p1[0] * p2[1])).abs() / 2.0;
            if area < 1e-4 {
                continue;
            }
            // The face is covered: ccx stops looking for further master faces.
            if self.area + area - whole > slack && !self.active.is_empty() {
                self.active.clear();
                return Ok(());
            }
            self.area += area;
            // Fused as in the ccx 2.24 binary: the carry-over of the friction state hangs on
            // the last bit of these coordinates where points lie on the edge of the old ones.
            for ([g1, g2], weight) in TRIANGLE_RULE {
                let at = |i: usize| (1.0 - g1 - g2).mul_add(b[i], g1.mul_add(c[i], g2 * a[i]));
                self.points.push(SlavePoint {
                    natural: [at(0), at(1)],
                    weight: 2.0 * area * weight,
                });
            }
        }
        Ok(())
    }

    /// ccx sutherland_hodgman.f: the outline of the slave face clipped by the edges of the
    /// convex `piece` of a master face, both in the mean plane of the slave face. An edge that
    /// cuts the slave face becomes active, unless it was: then the face on its other side has
    /// been dealt with and it is taken off the list.
    fn overlap(
        &mut self,
        master_face: usize,
        nodes: &[NodeId],
        piece: &[[f64; 3]],
    ) -> Result<Vec<[f64; 3]>, String> {
        let mut vertices = self.outline.to_vec();
        let mut activated = Vec::new();
        let corners = piece.len();
        for first in 0..corners {
            let (second, third) = ((first + 1) % corners, (first + 2) % corners);
            let edge = self.master.edge_between(nodes[first], nodes[second]);
            let along: [f64; 3] = std::array::from_fn(|i| piece[second][i] - piece[first][i]);
            // The plane through the edge, normal to the mean plane, with the piece on its
            // negative side.
            let mut plane = Plane {
                normal: unit(cross(self.mean_plane.normal, along)),
                offset: 0.0,
            };
            plane.offset = -plane.distance(piece[first]);
            if plane.distance(piece[third]) > 0.0 {
                plane = Plane {
                    normal: plane.normal.map(|n| -n),
                    offset: -plane.offset,
                };
            }
            let slot = self.active.partition_point(|&(active, _)| active <= edge);
            let was_active = slot > 0 && self.active[slot - 1].0 == edge;
            if was_active {
                self.active.remove(slot - 1);
            }
            if vertices.len() < 3 {
                continue;
            }
            let mut cuts = false;
            let mut clipped = Vec::new();
            for j in 0..vertices.len() {
                let pa = vertices[(j + vertices.len() - 1) % vertices.len()];
                let pb = vertices[j];
                let (da, db) = (plane.distance(pa), plane.distance(pb));
                if da <= 1e-12 {
                    if db <= 1e-12 {
                        clipped.push(pb);
                        continue;
                    }
                    if da.abs() > 1e-10 {
                        let crossing = crossing(&plane, pa, pb)?;
                        let moved: [f64; 3] = std::array::from_fn(|i| crossing[i] - pa[i]);
                        if dot(moved, moved).sqrt() > 1e-11 {
                            clipped.push(crossing);
                        }
                    }
                    cuts = true;
                } else if db <= 1e-12 {
                    if db.abs() < 1e-10 {
                        clipped.push(pb);
                    } else {
                        clipped.push(crossing(&plane, pa, pb)?);
                        clipped.push(pb);
                    }
                    cuts |= db < 0.0;
                } else {
                    cuts = true;
                }
            }
            if cuts && !was_active {
                self.active.insert(slot, (edge, master_face));
                activated.push(edge);
            }
            vertices = clipped;
        }
        // No overlap after all: the edges this piece made active are not.
        if vertices.len() < 3 {
            self.active.retain(|(edge, _)| !activated.contains(edge));
        }
        Ok(vertices)
    }
}

/// Where the segment from `pa` to `pb` crosses `plane`.
fn crossing(plane: &Plane, pa: [f64; 3], pb: [f64; 3]) -> Result<[f64; 3], String> {
    let along: [f64; 3] = std::array::from_fn(|i| pb[i] - pa[i]);
    let slope = dot(along, plane.normal);
    if slope.abs() < 1e-13 {
        return Err(
            "the edge of a slave face is parallel to the master edge that should cut it"
                .to_string(),
        );
    }
    let fraction = -plane.distance(pa) / slope;
    Ok(std::array::from_fn(|i| pa[i] + fraction * along[i]))
}
