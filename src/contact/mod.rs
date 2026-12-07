//! Surface-to-surface penalty contact as ccx does it (face-to-face penalty contact:
//! precontact.c, gencontelem_f2f.f, springforc_f2f.f, springstiff_f2f.f).
//!
//! At the start of an increment every slave face gets integration points that depend on the
//! master faces opposite to it, and each point is paired with a master face: its projection
//! onto the face and the normal there stay as they are for the whole increment. A contact
//! element is one such point with a clearance that is not positive. The elements are made
//! anew in every iteration from the pairing of the increment.

mod element;
mod master;
mod points;
mod projection;

use element::ContactPoint;
use master::Master;

use crate::elements::{ElementStiffness, FaceShape, face_sample};
use crate::error::{Error, Result};
use crate::material::dot;
use crate::model::{Model, NodeId, PressureOverclosure};

/// A face of a contact surface.
pub(crate) struct SurfaceFace {
    /// Its nodes in face-table order (outward normal).
    nodes: Vec<NodeId>,
    shape: FaceShape,
    /// Ten times the element number plus the face number: ccx orders faces by it.
    code: usize,
}

/// The natural coordinates of node `local` of a face.
fn corner_natural(shape: FaceShape, local: usize) -> [f64; 2] {
    const TRIANGLE: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [0.5, 0.0],
        [0.5, 0.5],
        [0.0, 0.5],
    ];
    const QUADRILATERAL: [[f64; 2]; 8] = [
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [-1.0, 0.0],
    ];
    match shape {
        FaceShape::Tri3 | FaceShape::Tri6 => TRIANGLE[local],
        FaceShape::Quad4 | FaceShape::Quad8 => QUADRILATERAL[local],
    }
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let length = dot(v, v).sqrt();
    v.map(|x| x / length)
}

/// Where an increment stands in its step.
#[derive(Debug, Clone, Copy)]
pub(crate) struct IncrementTime {
    /// The step is the first of the deck: only there ccx takes an initial penetration off.
    pub first_step: bool,
    /// Fraction of the step done at the start of the increment (ccx `theta`).
    pub start: f64,
    /// Fraction of the step done at its end (ccx `reltime`).
    pub end: f64,
}

/// A contact element at given displacements, as the assembly takes it.
pub(crate) struct ContactElement {
    /// Master face nodes, then slave face nodes.
    pub nodes: Vec<NodeId>,
    /// Internal forces, node-major.
    pub forces: Vec<f64>,
    pub tangent: ElementStiffness,
    /// Contact pressure; negative while the element is in tension.
    pub pressure: f64,
}

/// A slave integration point of the current increment.
struct Point {
    /// Index of its slave face.
    face: usize,
    natural: [f64; 2],
    pairing: Option<Pairing>,
}

/// The master face opposite a slave integration point, as found at the start of the
/// increment.
struct Pairing {
    /// Index of the master face.
    face: usize,
    natural: [f64; 2],
    normal: [f64; 3],
    /// The slave area the point stands for.
    area: f64,
    /// The penetration at the start of the first step, scaled to the start of the step (ccx
    /// `springarea(2)`); it is taken off in proportion to what is left of the step.
    initial_penetration: f64,
}

/// The contact pair of a model during a step.
pub(crate) struct Contact {
    slope: f64,
    slave: Vec<SurfaceFace>,
    master: Master,
    /// The slave integration points of the increment.
    points: Vec<Point>,
    /// The points that have a contact element, in point order.
    elements: Vec<usize>,
}

impl Contact {
    /// The contact pair of `model`, if it has one.
    pub fn new(model: &Model) -> Option<Self> {
        let pair = model.contact_pairs.first()?;
        let interaction = &model.surface_interactions[pair.interaction];
        let Some(PressureOverclosure::Linear { slope }) = interaction.behavior else {
            unreachable!("the reader checks that the interaction of a pair has a behaviour");
        };
        let faces = |surface: &str| -> Vec<SurfaceFace> {
            model.surfaces[surface]
                .iter()
                .map(|&(id, face)| {
                    let element = &model.elements[model.element_index[&id]];
                    let spec = &element.kind.spec().faces[face - 1];
                    SurfaceFace {
                        nodes: spec.nodes.iter().map(|&n| element.nodes[n]).collect(),
                        shape: spec.shape,
                        code: 10 * id + face,
                    }
                })
                .collect()
        };
        Some(Contact {
            slope,
            slave: faces(&pair.slave),
            master: Master::new(faces(&pair.master)),
            points: Vec::new(),
            elements: Vec::new(),
        })
    }

    /// Starts an increment from the displacements `u` of the end of the last one: places the
    /// slave integration points, pairs each with the master face it faces and makes the
    /// contact elements.
    pub fn start_increment(
        &mut self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
    ) -> Result<()> {
        let position = |node: NodeId| position(model, u, node);
        let planes = self.master.planes(position);
        self.points.clear();
        self.elements.clear();
        for (index, face) in self.slave.iter().enumerate() {
            let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
            let points = points::slave_points(face, &self.master, &planes, &position)
                .map_err(|message| Error::Model(format!("contact: {message}")))?;
            for point in points {
                let on_slave = face_sample(face.shape, &nodes, point.natural, 1.0);
                let area = dot(on_slave.normal, on_slave.normal).sqrt() * point.weight;
                // The tolerance lets structures that fit exactly at their borders be found.
                let facing = planes.facing(&self.master, on_slave.position, 1e-3 * area.sqrt());
                let pairing = facing.map(|triangle| {
                    let master_face = self.master.triangles[triangle].face;
                    let face = &self.master.faces[master_face];
                    let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
                    let projection = projection::project(face.shape, &nodes, on_slave.position);
                    let normal =
                        unit(face_sample(face.shape, &nodes, projection.natural, 1.0).normal);
                    let apart: [f64; 3] =
                        std::array::from_fn(|i| on_slave.position[i] - projection.position[i]);
                    let mut clearance = dot(apart, normal);
                    let mut initial_penetration = 0.0;
                    if time.first_step {
                        if clearance < 0.0 {
                            initial_penetration = clearance / (1.0 - time.start);
                        } else if clearance < 1.0 / self.slope {
                            clearance = 0.0;
                        }
                    }
                    clearance -= initial_penetration * (1.0 - time.end);
                    let pairing = Pairing {
                        face: master_face,
                        natural: projection.natural,
                        normal,
                        area,
                        initial_penetration,
                    };
                    (pairing, clearance <= 0.0)
                });
                if matches!(pairing, Some((_, true))) {
                    self.elements.push(self.points.len());
                }
                self.points.push(Point {
                    face: index,
                    natural: point.natural,
                    pairing: pairing.map(|(pairing, _)| pairing),
                });
            }
        }
        Ok(())
    }

    /// Makes the contact elements anew at the displacements `u` of an iteration: one for every
    /// paired point whose clearance is not positive.
    pub fn regenerate(&mut self, model: &Model, u: &[[f64; 3]], time: IncrementTime) {
        let elements = (0..self.points.len())
            .filter(|&index| {
                self.contact_point(index, time).is_some_and(|point| {
                    let (master, slave) = self.faces_of(model, u, index);
                    point.clearance(&master, &slave) <= 0.0
                })
            })
            .collect();
        self.elements = elements;
    }

    /// The number of contact elements.
    pub fn count(&self) -> usize {
        self.elements.len()
    }

    /// The contact elements at the displacements `u`, with the slope of the
    /// pressure-overclosure divided by `softening` (ccx `kscale`).
    pub fn elements(
        &self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        softening: f64,
    ) -> Vec<ContactElement> {
        self.elements
            .iter()
            .map(|&index| {
                let mut point = self
                    .contact_point(index, time)
                    .expect("an element is paired");
                point.slope /= softening;
                let (master, slave) = self.faces_of(model, u, index);
                let state = point.state(&master, &slave);
                let pairing = self.points[index].pairing.as_ref().expect("paired");
                let nodes = self.master.faces[pairing.face]
                    .nodes
                    .iter()
                    .chain(&self.slave[self.points[index].face].nodes)
                    .copied()
                    .collect();
                ContactElement {
                    nodes,
                    forces: state.forces,
                    tangent: state.tangent,
                    pressure: state.pressure,
                }
            })
            .collect()
    }

    fn contact_point(&self, index: usize, time: IncrementTime) -> Option<ContactPoint> {
        let point = &self.points[index];
        let pairing = point.pairing.as_ref()?;
        Some(ContactPoint {
            slave_shape: self.slave[point.face].shape,
            slave_natural: point.natural,
            master_shape: self.master.faces[pairing.face].shape,
            master_natural: pairing.natural,
            normal: pairing.normal,
            area: pairing.area,
            penetration: pairing.initial_penetration * (1.0 - time.end),
            slope: self.slope,
        })
    }

    /// The positions of the master and the slave face nodes of a paired point.
    fn faces_of(
        &self,
        model: &Model,
        u: &[[f64; 3]],
        index: usize,
    ) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let point = &self.points[index];
        let pairing = point.pairing.as_ref().expect("a paired point");
        let positions = |face: &SurfaceFace| -> Vec<[f64; 3]> {
            face.nodes
                .iter()
                .map(|&node| position(model, u, node))
                .collect()
        };
        (
            positions(&self.master.faces[pairing.face]),
            positions(&self.slave[point.face]),
        )
    }
}

fn position(model: &Model, u: &[[f64; 3]], node: NodeId) -> [f64; 3] {
    let x = model.node(node).expect("validated node");
    std::array::from_fn(|i| x[i] + u[node][i])
}

/// ccx negativepressure.f: the smallest contact pressure over the largest; negative when an
/// element is in tension.
pub(crate) fn pressure_ratio(elements: &[ContactElement]) -> f64 {
    let (mut smallest, mut largest) = (0.0, 0.0);
    for element in elements {
        if element.pressure > largest {
            largest = element.pressure;
        } else if element.pressure < smallest {
            smallest = element.pressure;
        }
    }
    smallest / largest
}

#[cfg(test)]
mod test_faces {
    //! Faces for the unit tests of the contact module.

    use crate::elements::FaceShape;

    pub const ALL_SHAPES: [FaceShape; 4] = [
        FaceShape::Tri3,
        FaceShape::Tri6,
        FaceShape::Quad4,
        FaceShape::Quad8,
    ];

    /// The unit triangle or the square [0, 1]² in the plane z = 0, midside nodes in the
    /// middle of their edges.
    pub fn flat(shape: FaceShape) -> Vec<[f64; 3]> {
        let triangle = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let square = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let corners: &[[f64; 3]] = match shape {
            FaceShape::Tri3 | FaceShape::Tri6 => &triangle,
            FaceShape::Quad4 | FaceShape::Quad8 => &square,
        };
        let mut nodes = corners.to_vec();
        if matches!(shape, FaceShape::Tri6 | FaceShape::Quad8) {
            for a in 0..corners.len() {
                let b = (a + 1) % corners.len();
                nodes.push(std::array::from_fn(|i| {
                    (corners[a][i] + corners[b][i]) / 2.0
                }));
            }
        }
        nodes
    }

    /// `flat` tilted, with every node moved a little: twisted or curved where the shape can
    /// be.
    pub fn warped(shape: FaceShape) -> Vec<[f64; 3]> {
        flat(shape)
            .into_iter()
            .enumerate()
            .map(|(node, [x, y, _])| {
                let wobble = 0.03 * ((node * 7) % 5) as f64 - 0.06;
                [
                    x + 0.4 * wobble,
                    y - 0.3 * wobble,
                    0.1 * x + 0.2 * y + wobble,
                ]
            })
            .collect()
    }

    /// Natural coordinates of three points inside a face.
    pub fn interior_points(shape: FaceShape) -> [[f64; 2]; 3] {
        match shape {
            FaceShape::Tri3 | FaceShape::Tri6 => [[0.2, 0.3], [0.6, 0.1], [0.25, 0.25]],
            FaceShape::Quad4 | FaceShape::Quad8 => [[0.3, -0.4], [-0.7, 0.6], [0.0, 0.0]],
        }
    }
}
