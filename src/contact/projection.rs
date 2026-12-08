//! Where a point meets a face: its orthogonal projection (ccx attach_2d.f) and the point where
//! a line through it pierces the face (attachline.f).
//!
//! ccx finds both by a search on a grid in the square [-1, 1]² that is refined by a factor of
//! ten per level, not by Newton iterations, so the result is a grid point: exact to 1e-8
//! (projection) or 1e-6 (line) of the square. A point outside the face lands on its edge.
//! Triangles are covered by folding the square along its diagonal.

use crate::elements::FaceShape;

/// The projection of a point onto a face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Projection {
    /// Natural coordinates of the projection in the face.
    pub natural: [f64; 2],
    pub position: [f64; 3],
    /// Distance from the point to its projection.
    pub distance: f64,
    /// The shape functions of the face nodes at the projection (ccx `ratio`), in face-table
    /// order; zero beyond the nodes of the face.
    pub weights: [f64; 8],
}

/// The point of the face with nodes `nodes` (face-table order) closest to `point`.
pub(crate) fn project(shape: FaceShape, nodes: &[[f64; 3]], point: [f64; 3]) -> Projection {
    let squared_distance = |xi: f64, eta: f64| {
        let p = position(shape, nodes, xi, eta);
        (point[0] - p[0]).powi(2) + (point[1] - p[1]).powi(2) + (point[2] - p[2]).powi(2)
    };
    let (xi, eta) = grid_search(8, squared_distance);
    Projection {
        natural: natural(shape, xi, eta),
        position: position(shape, nodes, xi, eta),
        distance: squared_distance(xi, eta).sqrt(),
        weights: shape_functions(shape, xi, eta),
    }
}

/// The natural coordinates of the point of the face closest to the line through `point` with
/// the unit direction `direction`.
pub(super) fn pierce(
    shape: FaceShape,
    nodes: &[[f64; 3]],
    point: [f64; 3],
    direction: [f64; 3],
) -> [f64; 2] {
    let (xi, eta) = grid_search(6, |xi, eta| {
        let p = position(shape, nodes, xi, eta);
        let mut along = 0.0;
        for i in 0..3 {
            along += direction[i] * (p[i] - point[i]);
        }
        (p[0] - point[0] - along * direction[0]).powi(2)
            + (p[1] - point[1] - along * direction[1]).powi(2)
            + (p[2] - point[2] - along * direction[2]).powi(2)
    });
    natural(shape, xi, eta)
}

/// The point of the square [-1, 1]² where `distance` is smallest, found as ccx finds it: per
/// level the step shrinks by ten, and the centre walks to its best neighbour on the 3x3 grid
/// until none is closer. Ties keep the point found first, as in ccx.
fn grid_search(levels: usize, mut distance: impl FnMut(f64, f64) -> f64) -> (f64, f64) {
    const NEIGHBOURS: [i32; 3] = [-1, 0, 1];
    let inside = |v: f64| (-1.0..=1.0).contains(&v);
    let (mut xi, mut eta) = (0.0, 0.0);
    let mut smallest = distance(xi, eta);
    let mut step = 1.0;
    for _ in 0..levels {
        step /= 10.0;
        // The last move of the centre: only the neighbours it brings in are new.
        let mut moved: Option<(i32, i32)> = None;
        loop {
            let mut best = None;
            for i in NEIGHBOURS {
                for j in NEIGHBOURS {
                    let new = match moved {
                        None => (i, j) != (0, 0),
                        Some((im, jm)) => (i + im).abs() > 1 || (j + jm).abs() > 1,
                    };
                    let (x, e) = (xi + f64::from(i) * step, eta + f64::from(j) * step);
                    if !new || !inside(x) || !inside(e) {
                        continue;
                    }
                    let d = distance(x, e);
                    if d < smallest {
                        smallest = d;
                        best = Some(((i, j), (x, e)));
                    }
                }
            }
            let Some((direction, centre)) = best else {
                break;
            };
            (xi, eta) = centre;
            moved = Some(direction);
        }
    }
    (xi, eta)
}

/// The natural coordinates of the face at the point `(xi, eta)` of the square: for a
/// triangle the half above the diagonal is folded onto the half below it.
fn natural(shape: FaceShape, xi: f64, eta: f64) -> [f64; 2] {
    match shape {
        FaceShape::Quad4 | FaceShape::Quad8 => [xi, eta],
        FaceShape::Tri3 | FaceShape::Tri6 if xi + eta <= 0.0 => {
            [(xi + 1.0) / 2.0, (eta + 1.0) / 2.0]
        }
        FaceShape::Tri3 | FaceShape::Tri6 => [(1.0 - eta) / 2.0, (1.0 - xi) / 2.0],
    }
}

/// The position of the face at the point `(xi, eta)` of the square.
fn position(shape: FaceShape, nodes: &[[f64; 3]], xi: f64, eta: f64) -> [f64; 3] {
    let ratio = shape_functions(shape, xi, eta);
    let mut p = [0.0; 3];
    for (r, node) in ratio.iter().zip(nodes) {
        for i in 0..3 {
            p[i] += r * node[i];
        }
    }
    p
}

/// The shape functions of the face at the point `(xi, eta)` of the square, written as in ccx
/// distattach_2d.f so that the grid search decides ties as ccx does.
fn shape_functions(shape: FaceShape, xi: f64, eta: f64) -> [f64; 8] {
    let mut ratio = [0.0; 8];
    match shape {
        FaceShape::Tri3 => {
            let [xi, eta] = natural(shape, xi, eta);
            ratio[1] = xi;
            ratio[2] = eta;
            ratio[0] = 1.0 - ratio[1] - ratio[2];
        }
        FaceShape::Quad4 => {
            let (xip, xim) = ((1.0 + xi) / 4.0, (1.0 - xi) / 4.0);
            let (etp, etm) = (1.0 + eta, 1.0 - eta);
            ratio[..4].copy_from_slice(&[xim * etm, xip * etm, xip * etp, xim * etp]);
        }
        FaceShape::Tri6 => {
            let [xi, eta] = natural(shape, xi, eta);
            let a = 1.0 - xi - eta;
            let (a2, xi2, et2) = (2.0 * a, 2.0 * xi, 2.0 * eta);
            ratio[..6].copy_from_slice(&[
                a * (a2 - 1.0),
                xi * (xi2 - 1.0),
                eta * (et2 - 1.0),
                xi2 * a2,
                xi2 * et2,
                et2 * a2,
            ]);
        }
        FaceShape::Quad8 => {
            let (xip, xim) = (1.0 + xi, 1.0 - xi);
            let xim2 = xip * xim / 2.0;
            let (etp, etm) = (1.0 + eta, 1.0 - eta);
            let etm2 = etp * etm / 2.0;
            ratio[4] = xim2 * etm;
            ratio[5] = xip * etm2;
            ratio[6] = xim2 * etp;
            ratio[7] = xim * etm2;
            let (xim, xip) = (xim / 4.0, xip / 4.0);
            ratio[0] = xim * etm * (-xi - etp);
            ratio[1] = xip * etm * (xi - etp);
            ratio[2] = xip * etp * (xi - etm);
            ratio[3] = xim * etp * (-xi - etm);
        }
    }
    ratio
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contact::test_faces::{self, ALL_SHAPES};
    use crate::elements::face_sample;
    use crate::material::dot;

    fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() <= tolerance, "{actual:?} vs {expected:?}");
        }
    }

    fn unit(v: [f64; 3]) -> [f64; 3] {
        let length = dot(v, v).sqrt();
        v.map(|x| x / length)
    }

    #[test]
    fn a_point_above_a_face_projects_onto_the_point_below_it() {
        for shape in ALL_SHAPES {
            let nodes = test_faces::warped(shape);
            for natural in test_faces::interior_points(shape) {
                let foot = face_sample(shape, &nodes, natural, 1.0);
                let normal = unit(foot.normal);
                let point = std::array::from_fn(|i| foot.position[i] + 0.05 * normal[i]);
                let projection = project(shape, &nodes, point);
                assert_close(&projection.natural, &natural, 2e-7);
                assert_close(&projection.position, &foot.position, 2e-7);
                assert!((projection.distance - 0.05).abs() < 1e-9, "{shape:?}");
            }
        }
    }

    #[test]
    fn a_point_beside_a_face_projects_onto_its_edge() {
        // Flat faces in the plane z = 0: the unit triangle and the square [0, 1]².
        for shape in ALL_SHAPES {
            let nodes = test_faces::flat(shape);
            let (point, natural, position, distance) = match shape {
                FaceShape::Tri3 | FaceShape::Tri6 => (
                    [1.0, 1.0, 0.5],
                    [0.5, 0.5],
                    [0.5, 0.5, 0.0],
                    0.75_f64.sqrt(),
                ),
                FaceShape::Quad4 | FaceShape::Quad8 => (
                    [2.0, 0.75, 1.0],
                    [1.0, 0.5],
                    [1.0, 0.75, 0.0],
                    2.0_f64.sqrt(),
                ),
            };
            let projection = project(shape, &nodes, point);
            assert_close(&projection.natural, &natural, 1e-7);
            assert_close(&projection.position, &position, 1e-7);
            assert!((projection.distance - distance).abs() < 1e-9, "{shape:?}");
        }
    }

    #[test]
    fn a_point_beyond_a_corner_projects_onto_the_corner() {
        for shape in ALL_SHAPES {
            let nodes = test_faces::flat(shape);
            let projection = project(shape, &nodes, [-1.0, -2.0, 0.0]);
            assert_close(&projection.position, &[0.0, 0.0, 0.0], 1e-12);
            assert!((projection.distance - 5.0_f64.sqrt()).abs() < 1e-12);
        }
    }

    #[test]
    fn a_line_pierces_a_face_where_it_crosses_it() {
        for shape in ALL_SHAPES {
            let nodes = test_faces::warped(shape);
            for natural in test_faces::interior_points(shape) {
                let foot = face_sample(shape, &nodes, natural, 1.0);
                let direction = unit([0.2, -0.1, 1.0]);
                let point = std::array::from_fn(|i| foot.position[i] - 0.3 * direction[i]);
                assert_close(&pierce(shape, &nodes, point, direction), &natural, 2e-5);
            }
        }
    }
}
