//! The fixed facts of each structural element type, one descriptor per type.

use super::face::{FaceShape, QUAD4_CORNERS};
use super::{ElementType, face_sample};

/// How structural elements are expanded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StructuralFamily {
    PlaneStrain,
    Membrane,
}

/// What is fixed for a type of structural element, whatever the mesh.
#[derive(Debug)]
pub struct StructuralSpec {
    /// The `*ELEMENT, TYPE=` value.
    pub label: &'static str,
    pub family: StructuralFamily,
    /// Number of original nodes.
    pub nodes: usize,
    /// Number of corner (vertex) nodes; they come first in the node list.
    pub vertices: usize,
    /// The solid element it expands into.
    pub solid: ElementType,
    /// The ccx `.frd` element type of the element on its original nodes (`OUTPUT=2D`).
    pub frd_code: u8,
}

impl StructuralSpec {
    pub fn from_label(label: &str) -> Option<&'static Self> {
        STRUCTURAL_SPECS.iter().find(|spec| spec.label == label)
    }

    pub fn quadratic(&self) -> bool {
        self.nodes > self.vertices
    }

    /// The vector normal to the element at its original node `local`, of any length
    /// (norshell3.f to norshell8.f). `coords` are those of the original nodes.
    pub fn normal(&self, coords: &[[f64; 3]], local: usize) -> [f64; 3] {
        const TRIANGLE: [[f64; 2]; 6] = [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [0.5, 0.0],
            [0.5, 0.5],
            [0.0, 0.5],
        ];
        const QUAD_MIDSIDES: [[f64; 2]; 4] = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
        let shape = match (self.vertices, self.quadratic()) {
            (3, false) => FaceShape::Tri3,
            (3, true) => FaceShape::Tri6,
            (_, false) => FaceShape::Quad4,
            (_, true) => FaceShape::Quad8,
        };
        let at = match self.vertices {
            3 => TRIANGLE[local],
            _ if local < 4 => QUAD4_CORNERS[local],
            _ => QUAD_MIDSIDES[local - 4],
        };
        face_sample(shape, coords, at, 1.0).normal
    }
}

const fn spec(
    label: &'static str,
    nodes: usize,
    vertices: usize,
    solid: ElementType,
    frd_code: u8,
) -> StructuralSpec {
    StructuralSpec {
        label,
        family: StructuralFamily::PlaneStrain,
        nodes,
        vertices,
        solid,
        frd_code,
    }
}

const fn membrane(spec: StructuralSpec) -> StructuralSpec {
    StructuralSpec {
        family: StructuralFamily::Membrane,
        ..spec
    }
}

/// Every supported structural element type (ccx gen3dfrom2d.f).
pub static STRUCTURAL_SPECS: [StructuralSpec; 12] = [
    spec("CPE3", 3, 3, ElementType::C3D6, 7),
    spec("CPE4", 4, 4, ElementType::C3D8, 9),
    spec("CPE4R", 4, 4, ElementType::C3D8R, 9),
    spec("CPE6", 6, 3, ElementType::C3D15, 8),
    spec("CPE8", 8, 4, ElementType::C3D20, 10),
    spec("CPE8R", 8, 4, ElementType::C3D20R, 10),
    membrane(spec("M3D3", 3, 3, ElementType::C3D6, 7)),
    membrane(spec("M3D4", 4, 4, ElementType::C3D8, 9)),
    membrane(spec("M3D4R", 4, 4, ElementType::C3D8R, 9)),
    membrane(spec("M3D6", 6, 3, ElementType::C3D15, 8)),
    membrane(spec("M3D8", 8, 4, ElementType::C3D20, 10)),
    membrane(spec("M3D8R", 8, 4, ElementType::C3D20R, 10)),
];
