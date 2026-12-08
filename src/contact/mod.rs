//! Penalty contact as ccx does it: the two formulations, `surface_to_surface` and
//! `node_to_surface`, behind [`Contact`], and what they share.
mod adjust;
mod element;
mod master;
mod nearest;
mod node_element;
mod node_to_surface;
mod output;
mod points;
mod projection;
mod state;
mod surface_to_surface;

pub(crate) use adjust::adjust_slave_nodes;
use element::PointState;
pub(crate) use element::tangential_directions;
pub(crate) use master::Master;
use node_to_surface::{NodeCommitted, NodeToSurface};
pub(crate) use output::nodal_values;
pub(crate) use projection::project;
use surface_to_surface::{CommittedPoints, SurfaceToSurface};

use crate::analysis::ContactElementResult;

use crate::elements::{ElementStiffness, ElementType, Face, FaceShape};
use crate::error::Result;
use crate::material::dot;
use crate::model::{ContactFormulation, Model, NodeId, Step};

/// A face of a contact surface.
pub(crate) struct SurfaceFace {
    /// Its nodes in face-table order (outward normal).
    pub(crate) nodes: Vec<NodeId>,
    pub(crate) shape: FaceShape,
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

/// The element-local nodes of face `face` (from 1) of an element in the order of ccx's
/// contact routines (gencontelem_f2f.f `ifaceq`, `ifacet`, `ifacew1`, `ifacew2`), which the
/// natural coordinates of a slave integration point refer to. It is the order of the element
/// descriptor (ccx e_c3d.f) except on the last face of a wedge, where the contact routines
/// start two corners later; the order decides in which order ccx numbers the integration
/// points of the face.
pub(crate) fn face_nodes(kind: ElementType, face: usize) -> Vec<usize> {
    let faces = kind.spec().faces;
    let nodes = faces[face - 1].nodes;
    let wedge_last = faces.len() == 5 && face == 5;
    if !wedge_last {
        return nodes.to_vec();
    }
    nodes
        .chunks(4)
        .flat_map(|ring| [ring[2], ring[3], ring[0], ring[1]])
        .collect()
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
    pub result: ContactElementResult,
    /// The state variables of its slave integration point.
    state: PointState,
}

/// What the contact pairs keep from one increment to the next, also to the next step.
#[derive(Debug, Default)]
pub(crate) struct Committed {
    /// What surface-to-surface contact keeps per slave integration point.
    points: CommittedPoints,
    /// What node-to-surface contact keeps per slave node.
    nodes: NodeCommitted,
}

/// The nodes of face `face` (from 1) of element `id` in the order of ccx's contact
/// routines, and its descriptor.
fn element_face(model: &Model, id: usize, face: usize) -> (Vec<NodeId>, &'static Face) {
    let element = &model.elements[model.element_index[&id]];
    let nodes = face_nodes(element.kind, face);
    let nodes = nodes.iter().map(|&n| element.nodes[n]).collect();
    (nodes, &element.kind.spec().faces[face - 1])
}

/// The faces of the surface `name` of `model`.
pub(crate) fn surface_faces(model: &Model, name: &str) -> Vec<SurfaceFace> {
    model.surfaces[name]
        .iter()
        .map(|&(id, face)| {
            let (nodes, spec) = element_face(model, id, face);
            SurfaceFace {
                nodes,
                shape: spec.shape,
                code: 10 * id + face,
            }
        })
        .collect()
}

/// The contact pairs of a model during a step. ccx has one formulation for all pairs of a
/// model.
pub(crate) enum Contact {
    NodeToSurface(NodeToSurface),
    SurfaceToSurface(SurfaceToSurface),
}

impl Contact {
    /// The contact pairs of `model`, if it has any, with their interactions as they hold in
    /// `step` and what the last step left of them.
    pub fn new(model: &Model, step: &Step, committed: Committed) -> Option<Self> {
        if model.node_to_surface_contact() {
            let contact = NodeToSurface::new(model, step, committed.nodes);
            Some(Contact::NodeToSurface(contact))
        } else {
            SurfaceToSurface::new(model, step, committed.points).map(Contact::SurfaceToSurface)
        }
    }

    /// The formulation of the pairs: ccx's convergence rules depend on it.
    pub fn formulation(&self) -> ContactFormulation {
        match self {
            Contact::NodeToSurface(_) => ContactFormulation::NodeToSurface,
            Contact::SurfaceToSurface(_) => ContactFormulation::SurfaceToSurface,
        }
    }

    /// Starts an attempt of an increment from the displacements `u` of the end of the last
    /// one and makes the first contact elements; `reattempt` after a cutback.
    pub fn start_increment(
        &mut self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        reattempt: bool,
    ) -> Result<()> {
        match self {
            Contact::NodeToSurface(contact) => {
                contact.start_increment(model, u, time, reattempt);
                Ok(())
            }
            Contact::SurfaceToSurface(contact) => {
                contact.start_increment(model, u, time, reattempt)
            }
        }
    }

    /// Makes the contact elements anew at the displacements `u` of an iteration.
    /// In a `reattempt` pairs with friction keep the elements of the last increment.
    pub fn regenerate(
        &mut self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        reattempt: bool,
    ) {
        match self {
            Contact::NodeToSurface(contact) => contact.regenerate(model, u, time),
            Contact::SurfaceToSurface(contact) => contact.regenerate(model, u, time, reattempt),
        }
    }

    /// Whether the tangent of the step is to be solved as an unsymmetric matrix.
    pub fn unsymmetric(&self) -> bool {
        match self {
            Contact::NodeToSurface(contact) => contact.unsymmetric(),
            Contact::SurfaceToSurface(contact) => contact.unsymmetric(),
        }
    }

    /// The number of contact elements.
    pub fn count(&self) -> usize {
        match self {
            Contact::NodeToSurface(contact) => contact.count(),
            Contact::SurfaceToSurface(contact) => contact.count(),
        }
    }

    /// Whether a pair is tied; ccx has no tied node-to-surface contact.
    pub fn tied(&self) -> bool {
        match self {
            Contact::NodeToSurface(_) => false,
            Contact::SurfaceToSurface(contact) => contact.tied(),
        }
    }

    /// Keeps the state of the contact points of a converged increment. Node-to-surface
    /// contact keeps the state of its slave nodes whenever its elements are evaluated.
    pub fn commit(&mut self, elements: &[ContactElement]) {
        match self {
            Contact::NodeToSurface(_) => {}
            Contact::SurfaceToSurface(contact) => contact.commit(elements),
        }
    }

    /// What the next step takes over.
    pub fn into_committed(self) -> Committed {
        match self {
            Contact::NodeToSurface(contact) => Committed {
                nodes: contact.into_committed(),
                ..Committed::default()
            },
            Contact::SurfaceToSurface(contact) => Committed {
                points: contact.into_committed(),
                ..Committed::default()
            },
        }
    }

    /// The contact elements at the displacements `u`; with surface-to-surface contact the
    /// slope of the pressure-overclosure is divided by `softening` (ccx `kscale`).
    pub fn elements(
        &self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        softening: f64,
    ) -> Vec<ContactElement> {
        match self {
            Contact::NodeToSurface(contact) => contact.elements(model, u, time),
            Contact::SurfaceToSurface(contact) => contact.elements(model, u, time, softening),
        }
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
    for pressure in elements.iter().map(|element| element.result.pressure) {
        if pressure > largest {
            largest = pressure;
        } else if pressure < smallest {
            smallest = pressure;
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
