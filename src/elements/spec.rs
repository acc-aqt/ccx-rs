//! The fixed facts of each element type, one descriptor per type.

use super::beam::SectionPoints;
use super::face::{
    Face, FacePoint, FaceShape, QUAD_GAUSS_1, QUAD_GAUSS_2X2, QUAD_GAUSS_3X3, TRI_GAUSS_1,
    TRI_GAUSS_3,
};
use super::structural::STRUCTURAL_SPECS;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ElementType {
    C3D8,
    /// Reduced (1-point) integration with hourglass control.
    C3D8R,
    /// Incompatible modes against locking in bending.
    C3D8I,
    C3D4,
    C3D10,
    C3D6,
    C3D15,
    C3D20,
    C3D20R,
    /// The C3D20R a B32R beam expands into, with other integration points over the
    /// cross-section.
    C3D20RBeam(SectionPoints),
}

/// The `*ELEMENT, TYPE=` value of the element that names the reference node of a
/// `*DISTRIBUTING COUPLING`. It has one node and nothing else, so it has no `ElementType`.
pub const COUPLING_ELEMENT_LABEL: &str = "DCOUP3D";

/// The `*ELEMENT, TYPE=` values ccx-rs reads.
pub fn supported_element_labels() -> impl Iterator<Item = &'static str> {
    let solids = SPECS.iter().map(|spec| spec.label);
    let structural = STRUCTURAL_SPECS.iter().map(|spec| spec.label);
    solids.chain(structural).chain([COUPLING_ELEMENT_LABEL])
}

/// What is fixed for an element type, whatever the mesh.
#[derive(Debug)]
pub struct ElementSpec {
    pub kind: ElementType,
    /// The `*ELEMENT, TYPE=` value.
    pub label: &'static str,
    /// The nodes the deck gives.
    pub nodes: usize,
    /// The nodes ccx adds to each element for its incompatible modes (genmodes.f): they come
    /// after the deck's nodes and their displacements are unknowns of the system, but they are
    /// not part of the mesh.
    pub mode_nodes: usize,
    /// Number of corner (vertex) nodes; they come first in the node list.
    pub vertices: usize,
    /// The faces addressable by `Pn` / `Sn` labels, in ccx face order.
    pub faces: &'static [Face],
    /// The ccx `.frd` element type.
    pub frd_code: u8,
    /// The element-local nodes in the order of the `.frd` `-2` lines.
    pub frd_node_order: &'static [usize],
    /// Midside nodes as pairs of element-local corner indices (0-based), in node order after
    /// the corners; empty for linear elements.
    pub midside_edges: &'static [[usize; 2]],
    pub error_heuristic: ErrorHeuristic,
}

/// How ccx errorestimator.f converts the relative spread of the dominant principal stress
/// over an element's integration points into a stress error in percent.
#[derive(Debug, Clone, Copy)]
pub enum ErrorHeuristic {
    /// No estimate: the error is zero.
    None,
    /// `slope * spread`.
    Linear(f64),
    /// `low_slope * spread` up to `knee`, `high_slope * spread - high_offset` above it.
    Bilinear {
        knee: f64,
        low_slope: f64,
        high_slope: f64,
        high_offset: f64,
    },
}

/// Faces of one shape and one pressure rule from their node tables.
const fn faces<const NODES: usize, const FACES: usize>(
    tables: &'static [[usize; NODES]; FACES],
    shape: FaceShape,
    points: &'static [FacePoint],
) -> [Face; FACES] {
    let mut faces = [Face {
        nodes: &[],
        shape,
        points,
    }; FACES];
    let mut index = 0;
    while index < FACES {
        faces[index].nodes = &tables[index];
        index += 1;
    }
    faces
}

/// Face node tables (ccx e_c3d.f `ifaceq`, `ifacet`, `ifacew`, 0-based): corners, then
/// midside nodes, ordered for an outward normal.
const HEX8_FACES: [[usize; 4]; 6] = [
    [3, 2, 1, 0],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];
const HEX20_FACES: [[usize; 8]; 6] = [
    [3, 2, 1, 0, 10, 9, 8, 11],
    [4, 5, 6, 7, 12, 13, 14, 15],
    [0, 1, 5, 4, 8, 17, 12, 16],
    [1, 2, 6, 5, 9, 18, 13, 17],
    [2, 3, 7, 6, 10, 19, 14, 18],
    [3, 0, 4, 7, 11, 16, 15, 19],
];
const TET4_FACES: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]];
const TET10_FACES: [[usize; 6]; 4] = [
    [0, 2, 1, 6, 5, 4],
    [0, 1, 3, 4, 8, 7],
    [1, 2, 3, 5, 9, 8],
    [0, 3, 2, 7, 9, 6],
];

/// The pressure rules are those of ccx e_c3d.f: gauss2d2 for C3D8, C3D8I and C3D20R, gauss2d1 for
/// C3D8R, gauss2d3 for C3D20, gauss2d4 for C3D4 and gauss2d5 for C3D10.
const C3D8_FACES: [Face; 6] = faces(&HEX8_FACES, FaceShape::Quad4, &QUAD_GAUSS_2X2);
const C3D8R_FACES: [Face; 6] = faces(&HEX8_FACES, FaceShape::Quad4, &QUAD_GAUSS_1);
const C3D20_FACES: [Face; 6] = faces(&HEX20_FACES, FaceShape::Quad8, &QUAD_GAUSS_3X3);
const C3D20R_FACES: [Face; 6] = faces(&HEX20_FACES, FaceShape::Quad8, &QUAD_GAUSS_2X2);
const C3D4_FACES: [Face; 4] = faces(&TET4_FACES, FaceShape::Tri3, &TRI_GAUSS_1);
const C3D10_FACES: [Face; 4] = faces(&TET10_FACES, FaceShape::Tri6, &TRI_GAUSS_3);

/// A wedge has triangles as faces 1-2 and quads as faces 3-5. C3D6: gauss2d4 and gauss2d1.
const C3D6_FACES: [Face; 5] = {
    let [bottom, top] = faces(&[[0, 2, 1], [3, 4, 5]], FaceShape::Tri3, &TRI_GAUSS_1);
    let [a, b, c] = faces(
        &[[0, 1, 4, 3], [1, 2, 5, 4], [3, 5, 2, 0]],
        FaceShape::Quad4,
        &QUAD_GAUSS_1,
    );
    [bottom, top, a, b, c]
};

/// C3D15: gauss2d5 on the triangles and gauss2d2 on the quads.
const C3D15_FACES: [Face; 5] = {
    let [bottom, top] = faces(
        &[[0, 2, 1, 8, 7, 6], [3, 4, 5, 9, 10, 11]],
        FaceShape::Tri6,
        &TRI_GAUSS_3,
    );
    let [a, b, c] = faces(
        &[
            [0, 1, 4, 3, 6, 13, 9, 12],
            [1, 2, 5, 4, 7, 14, 10, 13],
            [3, 5, 2, 0, 11, 14, 8, 12],
        ],
        FaceShape::Quad8,
        &QUAD_GAUSS_2X2,
    );
    [bottom, top, a, b, c]
};

/// frd.c: the second line lists the z-direction midsides 17-20 before 13-16.
const HEX20_FRD_ORDER: [usize; 20] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16, 17, 18, 19, 12, 13, 14, 15,
];

/// The edge corners of the midside nodes (ccx extrapolate.f `nonei10`, `nonei15`, `nonei20`,
/// 0-based): C3D10 nodes 5..10, C3D15 nodes 7..15, C3D20 nodes 9..20.
const TET10_MIDSIDE_EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];
const WEDGE15_MIDSIDE_EDGES: [[usize; 2]; 9] = [
    [0, 1],
    [1, 2],
    [2, 0],
    [3, 4],
    [4, 5],
    [5, 3],
    [0, 3],
    [1, 4],
    [2, 5],
];
const HEX20_MIDSIDE_EDGES: [[usize; 2]; 12] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [4, 5],
    [5, 6],
    [6, 7],
    [7, 4],
    [0, 4],
    [1, 5],
    [2, 6],
    [3, 7],
];

/// Every supported element type, by node count.
static SPECS: [ElementSpec; 9] = [
    ElementSpec {
        kind: ElementType::C3D4,
        label: "C3D4",
        nodes: 4,
        mode_nodes: 0,
        vertices: 4,
        faces: &C3D4_FACES,
        frd_code: 3,
        frd_node_order: &[0, 1, 2, 3],
        midside_edges: &[],
        // One integration point, so the spread is always zero.
        error_heuristic: ErrorHeuristic::None,
    },
    ElementSpec {
        kind: ElementType::C3D6,
        label: "C3D6",
        nodes: 6,
        mode_nodes: 0,
        vertices: 6,
        faces: &C3D6_FACES,
        frd_code: 2,
        frd_node_order: &[0, 1, 2, 3, 4, 5],
        midside_edges: &[],
        // errorestimator.f has a C3D6 heuristic for thermal errors only.
        error_heuristic: ErrorHeuristic::None,
    },
    ElementSpec {
        kind: ElementType::C3D8,
        label: "C3D8",
        nodes: 8,
        mode_nodes: 0,
        vertices: 8,
        faces: &C3D8_FACES,
        frd_code: 1,
        frd_node_order: &[0, 1, 2, 3, 4, 5, 6, 7],
        midside_edges: &[],
        error_heuristic: ErrorHeuristic::Bilinear {
            knee: 0.157,
            low_slope: 31.847,
            high_slope: 85.324,
            high_offset: 8.396,
        },
    },
    ElementSpec {
        kind: ElementType::C3D8R,
        label: "C3D8R",
        nodes: 8,
        mode_nodes: 0,
        vertices: 8,
        faces: &C3D8R_FACES,
        frd_code: 1,
        frd_node_order: &[0, 1, 2, 3, 4, 5, 6, 7],
        midside_edges: &[],
        // errorestimator.f has no heuristic for C3D8R (and its single point has no spread).
        error_heuristic: ErrorHeuristic::None,
    },
    ElementSpec {
        kind: ElementType::C3D8I,
        label: "C3D8I",
        nodes: 8,
        mode_nodes: 3,
        vertices: 8,
        faces: &C3D8_FACES,
        frd_code: 1,
        frd_node_order: &[0, 1, 2, 3, 4, 5, 6, 7],
        midside_edges: &[],
        error_heuristic: ErrorHeuristic::Bilinear {
            knee: 0.165,
            low_slope: 30.303,
            high_slope: 139.535,
            high_offset: 18.023,
        },
    },
    ElementSpec {
        kind: ElementType::C3D10,
        label: "C3D10",
        nodes: 10,
        mode_nodes: 0,
        vertices: 4,
        faces: &C3D10_FACES,
        frd_code: 6,
        frd_node_order: &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],
        midside_edges: &TET10_MIDSIDE_EDGES,
        error_heuristic: ErrorHeuristic::Linear(30.0),
    },
    ElementSpec {
        kind: ElementType::C3D15,
        label: "C3D15",
        nodes: 15,
        mode_nodes: 0,
        vertices: 6,
        faces: &C3D15_FACES,
        frd_code: 5,
        // frd.c: nodes 1..9,13 | 14,15,10,11,12
        frd_node_order: &[0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 9, 10, 11],
        midside_edges: &WEDGE15_MIDSIDE_EDGES,
        error_heuristic: ErrorHeuristic::Linear(46.189),
    },
    ElementSpec {
        kind: ElementType::C3D20,
        label: "C3D20",
        nodes: 20,
        mode_nodes: 0,
        vertices: 8,
        faces: &C3D20_FACES,
        frd_code: 4,
        frd_node_order: &HEX20_FRD_ORDER,
        midside_edges: &HEX20_MIDSIDE_EDGES,
        error_heuristic: ErrorHeuristic::Bilinear {
            knee: 0.26,
            low_slope: 5.115,
            high_slope: 27.792,
            high_offset: 5.895,
        },
    },
    ElementSpec {
        kind: ElementType::C3D20R,
        label: "C3D20R",
        nodes: 20,
        mode_nodes: 0,
        vertices: 8,
        faces: &C3D20R_FACES,
        frd_code: 4,
        frd_node_order: &HEX20_FRD_ORDER,
        midside_edges: &HEX20_MIDSIDE_EDGES,
        error_heuristic: ErrorHeuristic::Bilinear {
            knee: 0.18,
            low_slope: 20.278,
            high_slope: 74.318,
            high_offset: 9.727,
        },
    },
];

impl ElementType {
    pub fn spec(self) -> &'static ElementSpec {
        match self {
            ElementType::C3D4 => &SPECS[0],
            ElementType::C3D6 => &SPECS[1],
            ElementType::C3D8 => &SPECS[2],
            ElementType::C3D8R => &SPECS[3],
            ElementType::C3D8I => &SPECS[4],
            ElementType::C3D10 => &SPECS[5],
            ElementType::C3D15 => &SPECS[6],
            ElementType::C3D20 => &SPECS[7],
            ElementType::C3D20R | ElementType::C3D20RBeam(_) => &SPECS[8],
        }
    }

    pub fn all() -> impl Iterator<Item = ElementType> {
        let kinds = SPECS.iter().map(|spec| spec.kind);
        kinds.chain([ElementType::C3D20RBeam(SectionPoints::Solid)])
    }

    pub fn from_label(label: &str) -> Option<Self> {
        SPECS
            .iter()
            .find(|spec| spec.label == label)
            .map(|spec| spec.kind)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_descriptor_is_consistent() {
        for spec in &SPECS {
            let label = spec.label;
            assert!(std::ptr::eq(spec.kind.spec(), spec), "{label}: spec()");
            assert_eq!(ElementType::from_label(label), Some(spec.kind), "{label}");

            assert!(spec.vertices <= spec.nodes, "{label}: vertices");
            let midsides = spec.nodes - spec.vertices;
            assert_eq!(spec.midside_edges.len(), midsides, "{label}: midside edges");
            for &[a, b] in spec.midside_edges {
                assert!(
                    a != b && a < spec.vertices && b < spec.vertices,
                    "{label}: edge {a}-{b}"
                );
            }

            for (index, face) in spec.faces.iter().enumerate() {
                let number = index + 1;
                assert!(
                    face.nodes.iter().all(|&n| n < spec.nodes),
                    "{label}: face {number}"
                );
                let (face_nodes, quadratic) = match face.shape {
                    FaceShape::Tri3 => (3, false),
                    FaceShape::Tri6 => (6, true),
                    FaceShape::Quad4 => (4, false),
                    FaceShape::Quad8 => (8, true),
                };
                assert_eq!(face.nodes.len(), face_nodes, "{label}: face {number}");
                assert_eq!(quadratic, midsides > 0, "{label}: face {number}");
            }

            let mut order = spec.frd_node_order.to_vec();
            order.sort_unstable();
            assert!(
                order.into_iter().eq(0..spec.nodes),
                "{label}: frd node order"
            );
        }
    }
}
