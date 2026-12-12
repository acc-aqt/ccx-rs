//! The fixed facts of each structural element type, one descriptor per type.

use super::face::{FaceSample, FaceShape, QUAD4_CORNERS};
use super::{ElementType, ErrorHeuristic, SectionPoints, face_sample};

/// The families of structural elements, by how they are expanded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Family {
    PlaneStrain,
    PlaneStress,
    Axisymmetric,
    Membrane,
    Shell,
    Truss,
    Beam,
}

impl Family {
    /// Whether these are 2D elements: plane or axisymmetric.
    pub fn is_2d(self) -> bool {
        match self {
            Family::PlaneStrain | Family::PlaneStress | Family::Axisymmetric => true,
            Family::Membrane | Family::Shell | Family::Truss | Family::Beam => false,
        }
    }
}

/// What is fixed for a type of structural element, whatever the mesh.
#[derive(Debug)]
pub struct StructuralSpec {
    /// The `*ELEMENT, TYPE=` value.
    pub label: &'static str,
    pub family: Family,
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

    /// How errorestimator.f converts the spread in the solid of the element: hexahedra of plane
    /// and axisymmetric elements, and M3D4, have heuristics of their own.
    pub fn error_heuristic(&self) -> ErrorHeuristic {
        let is_2d = self.family.is_2d();
        match self.solid {
            ElementType::C3D8 => ErrorHeuristic::Linear(74.074),
            ElementType::C3D20 if is_2d => ErrorHeuristic::Bilinear {
                knee: 0.325,
                low_slope: 9.538,
                high_slope: 53.695,
                high_offset: 14.351,
            },
            ElementType::C3D20R if is_2d => ErrorHeuristic::Linear(54.054),
            solid => solid.spec().error_heuristic,
        }
    }

    /// The vector normal to the element at its original node `local`, of any length
    /// (norshell3.f to norshell8.f). `coords` are those of the original nodes.
    pub fn normal(&self, coords: &[[f64; 3]], local: usize) -> [f64; 3] {
        self.sample(coords, self.local_coordinates(local)).normal
    }

    /// The local coordinates of its original node `local`.
    pub fn local_coordinates(&self, local: usize) -> [f64; 2] {
        const TRIANGLE: [[f64; 2]; 6] = [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [0.5, 0.0],
            [0.5, 0.5],
            [0.0, 0.5],
        ];
        const QUAD_MIDSIDES: [[f64; 2]; 4] = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
        match self.vertices {
            3 => TRIANGLE[local],
            _ if local < 4 => QUAD4_CORNERS[local],
            _ => QUAD_MIDSIDES[local - 4],
        }
    }

    /// The element where its local coordinates are zero: at the centre of a quadrilateral, at
    /// the first node of a triangle. `coords` are those of the original nodes.
    pub fn at_origin(&self, coords: &[[f64; 3]]) -> FaceSample {
        self.sample(coords, [0.0, 0.0])
    }

    fn sample(&self, coords: &[[f64; 3]], at: [f64; 2]) -> FaceSample {
        let shape = match (self.vertices, self.quadratic()) {
            (3, false) => FaceShape::Tri3,
            (3, true) => FaceShape::Tri6,
            (_, false) => FaceShape::Quad4,
            (_, true) => FaceShape::Quad8,
        };
        face_sample(shape, coords, at, 1.0)
    }
}

const fn spec(
    label: &'static str,
    family: Family,
    nodes: usize,
    vertices: usize,
    solid: ElementType,
    frd_code: u8,
) -> StructuralSpec {
    StructuralSpec {
        label,
        family,
        nodes,
        vertices,
        solid,
        frd_code,
    }
}

/// The solid of a B32R beam, until its *BEAM SECTION says otherwise.
const B32R_SOLID: ElementType = ElementType::C3D20RBeam(SectionPoints::Solid);

/// Every supported structural element type (ccx gen3dfrom2d.f, gen3dfrom1d.f).
pub static STRUCTURAL_SPECS: [StructuralSpec; 37] = {
    use Family::*;
    [
        spec("B31", Beam, 2, 2, ElementType::C3D8I, 11),
        spec("B31R", Beam, 2, 2, ElementType::C3D8R, 11),
        spec("B32", Beam, 3, 2, ElementType::C3D20, 12),
        spec("B32R", Beam, 3, 2, B32R_SOLID, 12),
        spec("CAX3", Axisymmetric, 3, 3, ElementType::C3D6, 7),
        spec("CAX4", Axisymmetric, 4, 4, ElementType::C3D8, 9),
        spec("CAX4R", Axisymmetric, 4, 4, ElementType::C3D8R, 9),
        spec("CAX6", Axisymmetric, 6, 3, ElementType::C3D15, 8),
        spec("CAX8", Axisymmetric, 8, 4, ElementType::C3D20, 10),
        spec("CAX8R", Axisymmetric, 8, 4, ElementType::C3D20R, 10),
        spec("CPE3", PlaneStrain, 3, 3, ElementType::C3D6, 7),
        spec("CPE4", PlaneStrain, 4, 4, ElementType::C3D8, 9),
        spec("CPE4R", PlaneStrain, 4, 4, ElementType::C3D8R, 9),
        spec("CPE6", PlaneStrain, 6, 3, ElementType::C3D15, 8),
        spec("CPE8", PlaneStrain, 8, 4, ElementType::C3D20, 10),
        spec("CPE8R", PlaneStrain, 8, 4, ElementType::C3D20R, 10),
        spec("CPS3", PlaneStress, 3, 3, ElementType::C3D6, 7),
        spec("CPS4", PlaneStress, 4, 4, ElementType::C3D8, 9),
        spec("CPS4R", PlaneStress, 4, 4, ElementType::C3D8R, 9),
        spec("CPS6", PlaneStress, 6, 3, ElementType::C3D15, 8),
        spec("CPS8", PlaneStress, 8, 4, ElementType::C3D20, 10),
        spec("CPS8R", PlaneStress, 8, 4, ElementType::C3D20R, 10),
        spec("M3D3", Membrane, 3, 3, ElementType::C3D6, 7),
        spec("M3D4", Membrane, 4, 4, ElementType::C3D8, 9),
        spec("M3D4R", Membrane, 4, 4, ElementType::C3D8R, 9),
        spec("M3D6", Membrane, 6, 3, ElementType::C3D15, 8),
        spec("M3D8", Membrane, 8, 4, ElementType::C3D20, 10),
        spec("M3D8R", Membrane, 8, 4, ElementType::C3D20R, 10),
        spec("S3", Shell, 3, 3, ElementType::C3D6, 7),
        spec("S4", Shell, 4, 4, ElementType::C3D8I, 9),
        spec("S4R", Shell, 4, 4, ElementType::C3D8R, 9),
        spec("S6", Shell, 6, 3, ElementType::C3D15, 8),
        spec("S8", Shell, 8, 4, ElementType::C3D20, 10),
        spec("S8R", Shell, 8, 4, ElementType::C3D20R, 10),
        spec("T2D2", Truss, 2, 2, ElementType::C3D8I, 11),
        spec("T3D2", Truss, 2, 2, ElementType::C3D8I, 11),
        spec("T3D3", Truss, 3, 2, ElementType::C3D20, 12),
    ]
};
