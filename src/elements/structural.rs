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
}

impl StructuralSpec {
    pub fn from_label(label: &str) -> Option<&'static Self> {
        STRUCTURAL_SPECS.iter().find(|spec| spec.label == label)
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
) -> StructuralSpec {
    StructuralSpec {
        label,
        nodes,
        vertices,
        solid,
    }
}

/// Every supported structural element type (ccx gen3dfrom2d.f).
pub static STRUCTURAL_SPECS: [StructuralSpec; 6] = [
    spec("CPE3", 3, 3, ElementType::C3D6),
    spec("CPE4", 4, 4, ElementType::C3D8),
    spec("CPE4R", 4, 4, ElementType::C3D8R),
    spec("CPE6", 6, 3, ElementType::C3D15),
    spec("CPE8", 8, 4, ElementType::C3D20),
    spec("CPE8R", 8, 4, ElementType::C3D20R),
];
