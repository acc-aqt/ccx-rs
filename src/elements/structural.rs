//! The fixed facts of each structural element type, one descriptor per type.

use super::ElementType;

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
    /// plane stress.
    pub fn family(&self) -> &'static str {
        &self.label[..3]
    }

    pub fn plane_stress(&self) -> bool {
        self.family() == "CPS"
    }

    pub fn quadratic(&self) -> bool {
        self.nodes > self.vertices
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

/// Every supported structural element type (ccx gen3dfrom2d.f).
pub static STRUCTURAL_SPECS: [StructuralSpec; 12] = [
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
];
