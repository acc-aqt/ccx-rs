//! The master surface of a contact pair as ccx searches it: every face cut into flat
//! triangles (triangucont.f), their neighbours (trianeighbor.f), and per increment the planes
//! that bound each triangle (updatecontpen.f, straighteq3dpen.f).

use std::collections::HashMap;

use super::nearest::Nearest;
use super::{SurfaceFace, corner_natural, unit};
use crate::elements::{FaceShape, face_sample};
use crate::material::{cross, dot};
use crate::model::NodeId;

/// The triangles of a face by its shape, as face-local nodes.
fn face_triangles(shape: FaceShape) -> &'static [[usize; 3]] {
    match shape {
        FaceShape::Tri3 => &[[0, 1, 2]],
        FaceShape::Quad4 => &[[0, 1, 3], [1, 2, 3]],
        FaceShape::Tri6 => &[[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]],
        FaceShape::Quad8 => &[
            [0, 4, 7],
            [4, 1, 5],
            [6, 5, 2],
            [7, 6, 3],
            [7, 4, 6],
            [4, 5, 6],
        ],
    }
}

pub(crate) struct Triangle {
    pub nodes: [NodeId; 3],
    /// Index of the master face it is a part of.
    pub face: usize,
}

/// An edge of the triangulation (ccx `ime`): the first triangle that has it and which of its
/// corners lies opposite.
pub(crate) struct Edge {
    pub triangle: usize,
    pub opposite: usize,
}

pub(crate) struct Master {
    pub faces: Vec<SurfaceFace>,
    pub triangles: Vec<Triangle>,
    /// Per triangle, the triangle across the edge opposite each corner (ccx `imastop`).
    pub neighbours: Vec<[Option<usize>; 3]>,
    /// The edges in the order ccx catalogues them; the slave integration points walk the
    /// master faces in this order.
    pub edges: Vec<Edge>,
    edge_of: HashMap<(NodeId, NodeId), usize>,
}

impl Master {
    pub fn new(faces: Vec<SurfaceFace>) -> Self {
        let triangles: Vec<Triangle> = faces
            .iter()
            .enumerate()
            .flat_map(|(index, face)| {
                face_triangles(face.shape)
                    .iter()
                    .map(move |local| Triangle {
                        nodes: local.map(|n| face.nodes[n]),
                        face: index,
                    })
            })
            .collect();
        let mut neighbours = vec![[None; 3]; triangles.len()];
        let mut edges: Vec<Edge> = Vec::new();
        let mut edge_of = HashMap::new();
        for (index, triangle) in triangles.iter().enumerate() {
            for corner in 0..3 {
                let key = edge_key(triangle.nodes[corner], triangle.nodes[(corner + 1) % 3]);
                let opposite = (corner + 2) % 3;
                match edge_of.get(&key) {
                    Some(&edge) => {
                        let Edge {
                            triangle: first,
                            opposite: first_opposite,
                        } = edges[edge];
                        neighbours[index][opposite] = Some(first);
                        neighbours[first][first_opposite] = Some(index);
                    }
                    None => {
                        edge_of.insert(key, edges.len());
                        edges.push(Edge {
                            triangle: index,
                            opposite,
                        });
                    }
                }
            }
        }
        Master {
            faces,
            triangles,
            neighbours,
            edges,
            edge_of,
        }
    }

    /// The catalogue number of the edge between two nodes of a master face.
    pub fn edge_between(&self, a: NodeId, b: NodeId) -> usize {
        self.edge_of[&edge_key(a, b)]
    }

    /// The triangulation at the nodal positions `position`.
    pub fn planes(&self, position: impl Fn(NodeId) -> [f64; 3]) -> Planes {
        let mut normals: HashMap<NodeId, [f64; 3]> = HashMap::new();
        for face in &self.faces {
            let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
            for (local, &node) in face.nodes.iter().enumerate() {
                let natural = corner_natural(face.shape, local);
                let normal = unit(face_sample(face.shape, &nodes, natural, 1.0).normal);
                let sum = normals.entry(node).or_default();
                for i in 0..3 {
                    sum[i] += normal[i];
                }
            }
        }
        for normal in normals.values_mut() {
            *normal = unit(*normal);
        }
        let mut centres = Vec::with_capacity(self.triangles.len());
        let mut planes = Vec::with_capacity(self.triangles.len());
        for triangle in &self.triangles {
            let corners = triangle.nodes.map(&position);
            centres.push(centre(&corners));
            planes.push(TrianglePlanes::new(
                corners,
                triangle.nodes.map(|n| normals[&n]),
            ));
        }
        Planes {
            centres: Nearest::new(centres),
            planes,
        }
    }

    /// The triangulation at the nodal positions `position` as a tie searches it (ccx
    /// updatecont.f): the edge planes stand perpendicular to their flat triangle.
    pub fn flat_planes(&self, position: impl Fn(NodeId) -> [f64; 3]) -> Planes {
        let corners = self.triangles.iter().map(|t| t.nodes.map(&position));
        let (centres, planes) = corners
            .map(|corners| (centre(&corners), TrianglePlanes::flat(corners)))
            .unzip();
        Planes {
            centres: Nearest::new(centres),
            planes,
        }
    }
}

/// The centre of gravity of a triangle, summed as ccx does.
fn centre(corners: &[[f64; 3]; 3]) -> [f64; 3] {
    let mut centre = corners[0];
    for corner in &corners[1..] {
        for i in 0..3 {
            centre[i] += corner[i];
        }
    }
    centre.map(|c| c / 3.0)
}

fn edge_key(a: NodeId, b: NodeId) -> (NodeId, NodeId) {
    (a.min(b), a.max(b))
}

/// A plane `normal · x + offset = 0`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Plane {
    pub normal: [f64; 3],
    pub offset: f64,
}

impl Plane {
    fn through(normal: [f64; 3], point: [f64; 3]) -> Self {
        Plane {
            normal,
            offset: -dot(normal, point),
        }
    }

    /// Signed distance of `point` from the plane, positive on the side of the normal.
    pub fn distance(&self, point: [f64; 3]) -> f64 {
        dot(self.normal, point) + self.offset
    }
}

/// ccx `straight`: the plane of a triangle, with the normal such that the corners run
/// counterclockwise seen against it, and for each corner the plane through the opposite edge,
/// perpendicular to the mean of the surface normals at the two ends of that edge, with its
/// normal pointing out of the triangle. Neighbouring triangles share these edge planes, so the
/// regions between them cover the space in front of a curved surface without gaps.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TrianglePlanes {
    pub edges: [Plane; 3],
    pub face: Plane,
}

impl TrianglePlanes {
    fn new(corners: [[f64; 3]; 3], normals: [[f64; 3]; 3]) -> Self {
        let side = |from: usize, to: usize| -> [f64; 3] {
            std::array::from_fn(|i| corners[to][i] - corners[from][i])
        };
        // The normal an edge stands for: the mean of the normals at its ends, each made
        // perpendicular to the edge first.
        let edge_normal = |edge: [f64; 3], first: usize, second: usize| {
            let length_squared = dot(edge, edge);
            let across = |normal: [f64; 3]| {
                let along = dot(normal, edge) / length_squared;
                unit(std::array::from_fn(|i| normal[i] - along * edge[i]))
            };
            let (p, q) = (across(normals[first]), across(normals[second]));
            unit(std::array::from_fn(|i| p[i] + q[i]))
        };
        let (p12, p23, p31) = (side(0, 1), side(1, 2), side(2, 0));
        let edge_plane = |edge: [f64; 3], first: usize, second: usize, on: usize| {
            let normal = unit(cross(edge, edge_normal(edge, first, second)));
            Plane::through(normal, corners[on])
        };
        TrianglePlanes {
            edges: [
                edge_plane(p23, 1, 2, 1),
                edge_plane(p31, 2, 0, 2),
                edge_plane(p12, 0, 1, 0),
            ],
            face: Plane::through(unit(cross(p12, p23)), corners[0]),
        }
    }
}

impl TrianglePlanes {
    /// ccx straighteq3d.f: the plane of a triangle and, for each corner, the plane through
    /// the opposite edge perpendicular to the triangle, with its normal pointing out of it.
    fn flat(corners: [[f64; 3]; 3]) -> Self {
        let side = |from: usize, to: usize| -> [f64; 3] {
            std::array::from_fn(|i| corners[to][i] - corners[from][i])
        };
        let (p12, p23, p31) = (side(0, 1), side(1, 2), side(2, 0));
        let normal = unit(cross(p12, p23));
        let edge_plane =
            |edge: [f64; 3], on: usize| Plane::through(unit(cross(edge, normal)), corners[on]);
        TrianglePlanes {
            edges: [edge_plane(p23, 1), edge_plane(p31, 2), edge_plane(p12, 0)],
            face: Plane::through(normal, corners[0]),
        }
    }
}

/// The triangulation of a master surface at given nodal positions.
pub(crate) struct Planes {
    /// Centre of gravity per triangle (ccx `cg`).
    centres: Nearest,
    planes: Vec<TrianglePlanes>,
}

impl Planes {
    pub fn of(&self, triangle: usize) -> &TrianglePlanes {
        &self.planes[triangle]
    }

    /// Per triangle, the distance of its centre of gravity from the plane of its first edge.
    pub fn centre_distances(&self) -> impl Iterator<Item = f64> + '_ {
        let centres = self.centres.points().iter();
        centres
            .zip(&self.planes)
            .map(|(centre, planes)| planes.edges[0].distance(*centre).abs())
    }

    /// The triangle a line through `point` along `direction` crosses (ccx neartriangle.f):
    /// from the nearest triangle on, over the edge whose plane the crossing point lies outside
    /// of, until it lies inside all three.
    pub fn crossed_by_line(
        &self,
        master: &Master,
        point: [f64; 3],
        direction: [f64; 3],
    ) -> Option<usize> {
        if self.planes.is_empty() {
            return None;
        }
        let mut triangle = self.centres.nearest(point);
        'walk: for _ in 0..self.planes.len() {
            let planes = &self.planes[triangle];
            let along = -planes.face.distance(point) / dot(planes.face.normal, direction);
            for (corner, edge) in planes.edges.iter().enumerate() {
                if edge.distance(point) + along * dot(edge.normal, direction) > 1e-10 {
                    triangle = master.neighbours[triangle][corner]?;
                    continue 'walk;
                }
            }
            return Some(triangle);
        }
        None
    }

    /// The triangle `point` lies in front of (ccx gencontelem_f2f.f), with the edge planes
    /// moved out by `tolerance`: from the nearest triangle on, over the first edge whose plane
    /// the point lies outside of. A point between two triangles that send it to each other
    /// belongs to the one reached last.
    pub fn facing(&self, master: &Master, point: [f64; 3], tolerance: f64) -> Option<usize> {
        if self.planes.is_empty() {
            return None;
        }
        let mut triangle = self.centres.nearest(point);
        let mut previous = None;
        let mut visited: Vec<usize> = Vec::new();
        'walk: loop {
            for (corner, edge) in self.planes[triangle].edges.iter().enumerate() {
                if edge.distance(point) > tolerance {
                    let next = master.neighbours[triangle][corner]?;
                    if Some(next) == previous {
                        return Some(triangle);
                    }
                    if visited.contains(&next) || visited.len() == 100 {
                        return None;
                    }
                    visited.push(next);
                    previous = Some(triangle);
                    triangle = next;
                    continue 'walk;
                }
            }
            return Some(triangle);
        }
    }
}
