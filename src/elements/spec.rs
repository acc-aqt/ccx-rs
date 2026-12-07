//! The fixed facts of each element type, one descriptor per type.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElementType {
    C3D8,
    /// Reduced (1-point) integration with hourglass control.
    C3D8R,
    C3D4,
    C3D10,
    C3D6,
    C3D15,
    C3D20,
    C3D20R,
}

/// What is fixed for an element type, whatever the mesh.
#[derive(Debug)]
pub struct ElementSpec {
    pub kind: ElementType,
    /// The `*ELEMENT, TYPE=` value.
    pub label: &'static str,
    pub nodes: usize,
    /// Number of corner (vertex) nodes; they come first in the node list.
    pub vertices: usize,
}

/// Every supported element type, by node count.
static SPECS: [ElementSpec; 8] = [
    ElementSpec {
        kind: ElementType::C3D4,
        label: "C3D4",
        nodes: 4,
        vertices: 4,
    },
    ElementSpec {
        kind: ElementType::C3D6,
        label: "C3D6",
        nodes: 6,
        vertices: 6,
    },
    ElementSpec {
        kind: ElementType::C3D8,
        label: "C3D8",
        nodes: 8,
        vertices: 8,
    },
    ElementSpec {
        kind: ElementType::C3D8R,
        label: "C3D8R",
        nodes: 8,
        vertices: 8,
    },
    ElementSpec {
        kind: ElementType::C3D10,
        label: "C3D10",
        nodes: 10,
        vertices: 4,
    },
    ElementSpec {
        kind: ElementType::C3D15,
        label: "C3D15",
        nodes: 15,
        vertices: 6,
    },
    ElementSpec {
        kind: ElementType::C3D20,
        label: "C3D20",
        nodes: 20,
        vertices: 8,
    },
    ElementSpec {
        kind: ElementType::C3D20R,
        label: "C3D20R",
        nodes: 20,
        vertices: 8,
    },
];

impl ElementType {
    pub fn spec(self) -> &'static ElementSpec {
        match self {
            ElementType::C3D4 => &SPECS[0],
            ElementType::C3D6 => &SPECS[1],
            ElementType::C3D8 => &SPECS[2],
            ElementType::C3D8R => &SPECS[3],
            ElementType::C3D10 => &SPECS[4],
            ElementType::C3D15 => &SPECS[5],
            ElementType::C3D20 => &SPECS[6],
            ElementType::C3D20R => &SPECS[7],
        }
    }

    /// Every supported element type, by node count.
    pub fn all() -> impl Iterator<Item = ElementType> {
        SPECS.iter().map(|spec| spec.kind)
    }

    pub fn from_label(label: &str) -> Option<Self> {
        SPECS
            .iter()
            .find(|spec| spec.label == label)
            .map(|spec| spec.kind)
    }
}
