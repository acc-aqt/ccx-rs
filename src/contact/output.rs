//! The contact results at the nodes, as ccx writes them to the CONTACT block of the `.frd`
//! for surface-to-surface contact (extrapolatecontact.f).
//!
//! Per slave face the values of its contact elements are fitted by a function that is linear
//! (triangle) or bilinear (quadrilateral) in the face and read off at the corners; a midside
//! node gets the mean of its two corners. A node gets the mean over the slave elements that
//! have a contact element and contain it, whether or not it lies in the slave face: the
//! nodes off the face count with zero.

use super::face_nodes;
use crate::analysis::ContactElementResult;
use crate::elements::FaceShape;
use crate::model::Model;

/// COPEN, CSLIP1, CSLIP2, CPRESS, CSHEAR1, CSHEAR2 by node id; zero at a node of no slave
/// element with a contact element.
pub(crate) fn nodal_values(model: &Model, elements: &[ContactElementResult]) -> Vec<[f64; 6]> {
    let mut sums = vec![[0.0; 6]; model.nodes.len()];
    let mut counts = vec![0_u32; model.nodes.len()];
    let same_face = |a: &ContactElementResult, b: &ContactElementResult| {
        (a.element, a.face) == (b.element, b.face)
    };
    for group in elements.chunk_by(same_face) {
        let element = &model.elements[model.element_index[&group[0].element]];
        let spec = element.kind.spec();
        let shape = spec.faces[group[0].face - 1].shape;
        let face_nodes = face_nodes(element.kind, group[0].face);
        let mut at_nodes = vec![[0.0; 6]; element.nodes.len()];
        for (&local, value) in face_nodes.iter().zip(corner_values(shape, group)) {
            at_nodes[local] = value;
        }
        for &local in &face_nodes[corner_count(shape)..] {
            let [a, b] = spec.midside_edges[local - spec.vertices];
            at_nodes[local] = std::array::from_fn(|k| (at_nodes[a][k] + at_nodes[b][k]) / 2.0);
        }
        for (&node, value) in element.nodes.iter().zip(at_nodes) {
            // ccx stores the two shear stresses in each other's place and writes the block
            // in the component order of a tensor (frd.c `icomptensor`), which swaps them back.
            for (sum, v) in sums[node].iter_mut().zip(value) {
                *sum += v;
            }
            counts[node] += 1;
        }
    }
    for (sum, &count) in sums.iter_mut().zip(&counts) {
        if count > 0 {
            for v in sum.iter_mut() {
                *v /= f64::from(count);
            }
        }
    }
    sums
}

fn corner_count(shape: FaceShape) -> usize {
    match shape {
        FaceShape::Tri3 | FaceShape::Tri6 => 3,
        FaceShape::Quad4 | FaceShape::Quad8 => 4,
    }
}

/// The corner shape functions of a face at `natural` (ccx shape3tri.f, shape4q.f).
fn corner_shape(shape: FaceShape, [xi, et]: [f64; 2]) -> Vec<f64> {
    match shape {
        FaceShape::Tri3 | FaceShape::Tri6 => vec![1.0 - xi - et, xi, et],
        FaceShape::Quad4 | FaceShape::Quad8 => {
            let (xim, xip, etm, etp) = (1.0 - xi, 1.0 + xi, 1.0 - et, 1.0 + et);
            vec![
                xim * etm / 4.0,
                xip * etm / 4.0,
                xip * etp / 4.0,
                xim * etp / 4.0,
            ]
        }
    }
}

const QUAD_CORNERS: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];

/// The values at the corners of a slave face from its contact elements `group`.
///
/// How ccx fits depends on their number: one element gives its values, two their mean, as
/// many as the face has corners (three on a quadrilateral: a plane) are interpolated, more
/// are fitted by least squares. A fitted value outside the range of the element values is
/// set to the bound it passes; one that equals a bound becomes zero, since ccx compares
/// strictly. For one or two elements ccx takes the range from the first element alone, so
/// one element gives zero and two give the values of the first.
fn corner_values(shape: FaceShape, group: &[ContactElementResult]) -> Vec<[f64; 6]> {
    let corners = corner_count(shape);
    let values: Vec<[f64; 6]> = group.iter().map(stored_values).collect();
    let shapes: Vec<Vec<f64>> = group
        .iter()
        .map(|element| corner_shape(shape, element.natural))
        .collect();
    let fitted: Vec<[f64; 6]> = match group.len() {
        1 => vec![values[0]; corners],
        2 => {
            let mean = std::array::from_fn(|k| 0.0 + values[0][k] * 0.5 + values[1][k] * 0.5);
            vec![mean; corners]
        }
        3 if corners == 4 => QUAD_CORNERS
            .iter()
            .map(|&corner| {
                std::array::from_fn(|k| {
                    let point = |j: usize| [group[j].natural[0], group[j].natural[1], values[j][k]];
                    plane_through(point(0), point(1), point(2), corner)
                })
            })
            .collect(),
        count if count == corners => solve(shapes.clone(), values.clone()),
        _ => {
            let mut matrix = vec![vec![0.0; corners]; corners];
            let mut right = vec![[0.0; 6]; corners];
            for (shape, value) in shapes.iter().zip(&values) {
                for k in 0..corners {
                    for l in 0..corners {
                        matrix[k][l] += shape[k] * shape[l];
                    }
                    for (sum, v) in right[k].iter_mut().zip(value) {
                        *sum += shape[k] * v;
                    }
                }
            }
            solve(matrix, right)
        }
    };
    let ranged = if group.len() < 3 {
        &values[..1]
    } else {
        &values[..]
    };
    let bound = |k: usize, pick: fn(f64, f64) -> f64| {
        ranged
            .iter()
            .map(|value| value[k])
            .reduce(pick)
            .expect("a group has an element")
    };
    fitted
        .into_iter()
        .map(|corner| {
            std::array::from_fn(|k| {
                let (largest, smallest) = (bound(k, f64::max), bound(k, f64::min));
                let value = corner[k];
                if smallest > value {
                    smallest
                } else if largest < value {
                    largest
                } else if largest > value && smallest < value {
                    value
                } else {
                    0.0
                }
            })
        })
        .collect()
}

/// ccx `stx(1..6)` of a contact element.
fn stored_values(element: &ContactElementResult) -> [f64; 6] {
    let [slip1, slip2] = element.slip;
    let [shear1, shear2] = element.shear;
    [
        element.clearance,
        slip1,
        slip2,
        element.pressure,
        shear1,
        shear2,
    ]
}

/// ccx plane_eq.f: the height at `(x0, y0)` of the plane through three points, written as
/// `a·x + b·y + c·z = 1`; zero for three points whose plane passes through the origin.
fn plane_through(
    [x1, y1, z1]: [f64; 3],
    [x2, y2, z2]: [f64; 3],
    [x3, y3, z3]: [f64; 3],
    [x0, y0]: [f64; 2],
) -> f64 {
    let d = x1 * y2 * z3 + y1 * z2 * x3 + z1 * x2 * y3 - x1 * z2 * y3 - y1 * x2 * z3 - z1 * y2 * x3;
    if d == 0.0 {
        return 0.0;
    }
    let a = 1.0 / d * (y2 * z3 + y1 * z2 + z1 * y3 - z2 * y3 - y1 * z3 - z1 * y2);
    let b = 1.0 / d * (x1 * z3 + z2 * x3 + z1 * x2 - x1 * z2 - x2 * z3 - z1 * x3);
    let c = 1.0 / d * (x1 * y2 + y1 * x3 + x2 * y3 - x1 * y3 - y1 * x2 - y2 * x3);
    1.0 / c * (1.0 - a * x0 - b * y0)
}

/// Solves `matrix · x = right` for the six columns of `right` by LU decomposition with
/// partial pivoting, in the order of operations of LAPACK's dgesv. A singular matrix leaves
/// `right` as it is, as ccx goes on with after dgesv reports it.
fn solve(mut matrix: Vec<Vec<f64>>, mut right: Vec<[f64; 6]>) -> Vec<[f64; 6]> {
    let size = matrix.len();
    let unsolved = right.clone();
    for column in 0..size {
        let pivot = (column..size)
            .reduce(|best, row| {
                if matrix[row][column].abs() > matrix[best][column].abs() {
                    row
                } else {
                    best
                }
            })
            .expect("a column has a row");
        if matrix[pivot][column] == 0.0 {
            return unsolved;
        }
        matrix.swap(column, pivot);
        right.swap(column, pivot);
        let reciprocal = 1.0 / matrix[column][column];
        for row in column + 1..size {
            matrix[row][column] *= reciprocal;
            let factor = matrix[row][column];
            for k in column + 1..size {
                matrix[row][k] -= factor * matrix[column][k];
            }
        }
    }
    for k in 0..6 {
        for column in 0..size {
            for row in column + 1..size {
                right[row][k] -= right[column][k] * matrix[row][column];
            }
        }
        for column in (0..size).rev() {
            right[column][k] /= matrix[column][column];
            for row in 0..column {
                right[row][k] -= right[column][k] * matrix[row][column];
            }
        }
    }
    right
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A contact element of a face at `natural` with the clearance `clearance` and the
    /// pressure `pressure`.
    fn element(natural: [f64; 2], clearance: f64, pressure: f64) -> ContactElementResult {
        ContactElementResult {
            slave_node: None,
            element: 1,
            face: 1,
            natural,
            pair: 0,
            position: [0.0; 3],
            normal: [0.0, 0.0, 1.0],
            area: 1.0,
            clearance,
            slip: [0.0; 2],
            pressure,
            shear: [0.0; 2],
            energy: 0.0,
        }
    }

    /// Elements at `points` whose clearance is `field` there and whose pressure is ten times
    /// that.
    fn sampled(points: &[[f64; 2]], field: impl Fn([f64; 2]) -> f64) -> Vec<ContactElementResult> {
        points
            .iter()
            .map(|&point| element(point, field(point), 10.0 * field(point)))
            .collect()
    }

    fn assert_close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < 1e-12,
            "{actual} instead of {expected}"
        );
    }

    #[test]
    fn many_elements_of_a_quadrilateral_give_the_bilinear_fit_at_its_corners() {
        let points = [
            [-0.5, -0.5],
            [0.5, -0.5],
            [0.5, 0.5],
            [-0.5, 0.5],
            [0.0, 0.2],
            [-0.9, 0.9],
            [0.9, -0.9],
            [0.9, 0.9],
            [-0.9, -0.9],
        ];
        let field = |[xi, et]: [f64; 2]| 1.0 + 0.5 * xi - 0.25 * et;
        let corners = corner_values(FaceShape::Quad4, &sampled(&points, field));

        // The corners lie outside the points, so each fitted value is cut to the range of the
        // element values: 0.325 at (-0.9, 0.9) to 1.675 at (0.9, -0.9).
        for (corner, expected) in corners.iter().zip([0.75, 1.675, 1.25, 0.325]) {
            assert_close(corner[0], expected);
            assert_close(corner[3], 10.0 * expected);
            assert_eq!([corner[1], corner[2], corner[4], corner[5]], [0.0; 4]);
        }
    }

    #[test]
    fn four_elements_of_a_quadrilateral_and_three_of_a_triangle_are_interpolated() {
        let field = |[xi, et]: [f64; 2]| 2.0 + xi + 3.0 * et;
        let inside = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]];
        let quad = corner_values(FaceShape::Quad8, &sampled(&inside, field));
        // The range of the element values is 0 to 4: the corner values -2 and 6 are cut.
        for (corner, expected) in quad.iter().zip([0.0, 0.0, 4.0, 4.0]) {
            assert_close(corner[0], expected);
        }

        let inside = [[0.2, 0.2], [0.6, 0.2], [0.2, 0.6]];
        let triangle = corner_values(FaceShape::Tri3, &sampled(&inside, field));
        // The values at the corners are 2, 3 and 5; the range is 2.8 to 4.
        for (corner, expected) in triangle.iter().zip([2.8, 3.0, 4.0]) {
            assert_close(corner[0], expected);
        }
    }

    #[test]
    fn three_elements_of_a_quadrilateral_give_the_plane_through_them() {
        let field = |[xi, et]: [f64; 2]| 5.0 + 0.1 * xi + 0.2 * et;
        let points = [[-0.9, -0.9], [0.9, -0.8], [-0.2, 0.95]];
        let corners = corner_values(FaceShape::Quad4, &sampled(&points, field));

        // Range 4.73 to 5.17: only the corners (1, -1) and (-1, 1) lie inside it.
        for (corner, expected) in corners.iter().zip([4.73, 4.9, 5.17, 5.1]) {
            assert_close(corner[0], expected);
        }
    }

    #[test]
    fn one_element_gives_zero_and_two_give_the_values_of_the_first_as_in_ccx() {
        let one = [element([0.0, 0.0], -0.5, 7.0)];
        let two = [
            element([0.0, 0.0], -0.5, 7.0),
            element([0.5, 0.5], -1.5, 9.0),
        ];
        let equal = [
            element([0.0, 0.0], -0.5, 7.0),
            element([0.5, 0.5], -0.5, 9.0),
        ];

        for corner in corner_values(FaceShape::Quad4, &one) {
            assert_eq!(corner, [0.0; 6]);
        }
        for corner in corner_values(FaceShape::Tri6, &two) {
            assert_eq!(corner, [-0.5, 0.0, 0.0, 7.0, 0.0, 0.0]);
        }
        for corner in corner_values(FaceShape::Quad4, &equal) {
            assert_eq!(corner, [0.0, 0.0, 0.0, 7.0, 0.0, 0.0]);
        }
    }
}
