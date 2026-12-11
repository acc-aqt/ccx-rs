//! The fixed facts of each structural element type, one descriptor per type.

use super::face::{FaceShape, QUAD4_CORNERS};
use super::{ElementType, ErrorHeuristic, face_sample};

/// What is fixed for a type of structural element, whatever the mesh.
#[derive(Debug)]
pub struct StructuralSpec {
    /// The `*ELEMENT, TYPE=` value.
    pub label: &'static str,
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

    /// The first three letters of the label (ccx's lakon(1:3)): CPE for plane strain, CPS for
    /// plane stress, CAX for an axisymmetric element, M3D for a membrane, T2D or T3D for a truss.
    pub fn family(&self) -> &'static str {
        &self.label[..3]
    }

    pub fn plane_stress(&self) -> bool {
        self.family() == "CPS"
    }

    pub fn axisymmetric(&self) -> bool {
        self.family() == "CAX"
    }

    pub fn membrane(&self) -> bool {
        self.family() == "M3D"
    }

    pub fn truss(&self) -> bool {
        self.label.starts_with('T')
    }

    pub fn quadratic(&self) -> bool {
        self.nodes > self.vertices
    }

    /// How errorestimator.f converts the spread in the solid of the element: hexahedra of plane
    /// and axisymmetric elements, and M3D4, have heuristics of their own.
    pub fn error_heuristic(&self) -> ErrorHeuristic {
        let plane = !self.membrane() && !self.truss();
        match self.solid {
            ElementType::C3D8 => ErrorHeuristic::Linear(74.074),
            ElementType::C3D20 if plane => ErrorHeuristic::Bilinear {
                knee: 0.325,
                low_slope: 9.538,
                high_slope: 53.695,
                high_offset: 14.351,
            },
            ElementType::C3D20R if plane => ErrorHeuristic::Linear(54.054),
            solid => solid.spec().error_heuristic,
        }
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
        nodes,
        vertices,
        solid,
        frd_code,
    }
}

/// Every supported structural element type (ccx gen3dfrom2d.f, gen3dfrom1d.f).
pub static STRUCTURAL_SPECS: [StructuralSpec; 27] = [
    spec("CAX3", 3, 3, ElementType::C3D6, 7),
    spec("CAX4", 4, 4, ElementType::C3D8, 9),
    spec("CAX4R", 4, 4, ElementType::C3D8R, 9),
    spec("CAX6", 6, 3, ElementType::C3D15, 8),
    spec("CAX8", 8, 4, ElementType::C3D20, 10),
    spec("CAX8R", 8, 4, ElementType::C3D20R, 10),
    spec("CPE3", 3, 3, ElementType::C3D6, 7),
    spec("CPE4", 4, 4, ElementType::C3D8, 9),
    spec("CPE4R", 4, 4, ElementType::C3D8R, 9),
    spec("CPE6", 6, 3, ElementType::C3D15, 8),
    spec("CPE8", 8, 4, ElementType::C3D20, 10),
    spec("CPE8R", 8, 4, ElementType::C3D20R, 10),
    spec("CPS3", 3, 3, ElementType::C3D6, 7),
    spec("CPS4", 4, 4, ElementType::C3D8, 9),
    spec("CPS4R", 4, 4, ElementType::C3D8R, 9),
    spec("CPS6", 6, 3, ElementType::C3D15, 8),
    spec("CPS8", 8, 4, ElementType::C3D20, 10),
    spec("CPS8R", 8, 4, ElementType::C3D20R, 10),
    spec("M3D3", 3, 3, ElementType::C3D6, 7),
    spec("M3D4", 4, 4, ElementType::C3D8, 9),
    spec("M3D4R", 4, 4, ElementType::C3D8R, 9),
    spec("M3D6", 6, 3, ElementType::C3D15, 8),
    spec("M3D8", 8, 4, ElementType::C3D20, 10),
    spec("M3D8R", 8, 4, ElementType::C3D20R, 10),
    spec("T2D2", 2, 2, ElementType::C3D8I, 11),
    spec("T3D2", 2, 2, ElementType::C3D8I, 11),
    spec("T3D3", 3, 2, ElementType::C3D20, 12),
];
