//! Carrying the state variables of the contact points of a slave face from the integration
//! points of one increment to those of the next, which lie elsewhere (ccx interpolatestate.f,
//! interpolateinface.f): the old points are triangulated in the natural coordinates of the
//! face, and a new point gets, per variable, the value of the plane through the three old
//! points of the triangle it lies in.
//!
//! The triangulation is S.W. Sloan's Delaunay triangulation as ccx has it (deltri.f, bsort.f,
//! qsorti.f, delaun.f, triloc.f, edg.f, swap.f). The integration points of a face lie in
//! symmetric patterns with many points on one circle, where the triangulation hangs on the
//! order of insertion and on round-off, so the port keeps ccx's order of operations.
//!
//! That includes the fused multiply-adds (`mul_add`) of the ccx 2.24 binary the references
//! come from, which contracts `a * b + c`. They decide ties: scaled back with a fused
//! multiply-add, old points on the line x = 0 come back a rounding error off it, and only so
//! the plane through three of them whose states are equal keeps a determinant other than zero
//! and with it the state. Without them a point that slid lost its state where ccx keeps it.

use super::element::PointState;

type Values = [f64; PointState::SIZE];

/// The state at the `new` points of a slave face from the `old` points of the face and their
/// states. With fewer than three old points every new point starts from zero, as in ccx.
pub(super) fn interpolate(
    old: &[([f64; 2], PointState)],
    new: &[[f64; 2]],
) -> Result<Vec<PointState>, &'static str> {
    if old.len() <= 2 {
        return Ok(vec![PointState::default(); new.len()]);
    }
    let mut points: Vec<[f64; 2]> = old.iter().map(|(natural, _)| *natural).collect();
    let values: Vec<Values> = old.iter().map(|(_, state)| state.values()).collect();
    let triangles = delaunay(&mut points)?;
    let edges: Vec<[[f64; 3]; 3]> = triangles
        .iter()
        .map(|triangle| edge_lines(triangle.vertices.map(|v| points[v])))
        .collect();
    let centres: Vec<[f64; 2]> = triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|v| points[v]);
            std::array::from_fn(|i| (a[i] + b[i] + c[i]) / 3.0)
        })
        .collect();
    let states = new.iter().map(|&point| {
        let (triangle, point) = locate(&triangles, &edges, &centres, &points, point);
        let [a, b, c] = triangles[triangle].vertices;
        PointState::from_values(std::array::from_fn(|i| {
            plane_value(
                (points[a], values[a][i]),
                (points[b], values[b][i]),
                (points[c], values[c][i]),
                point,
            )
        }))
    });
    Ok(states.collect())
}

/// The triangle a point is taken to lie in, and the point itself or, if it lies in no
/// triangle, the point of that triangle it is moved to (interpolateinface.f).
fn locate(
    triangles: &[Triangle],
    edges: &[[[f64; 3]; 3]],
    centres: &[[f64; 2]],
    points: &[[f64; 2]],
    point: [f64; 2],
) -> (usize, [f64; 2]) {
    let beyond =
        |triangle: usize, edge: usize| -> f64 { signed_distance(&edges[triangle][edge], point) };
    // ccx near2d.f: the triangle with the nearest centre; the first one of equally near ones.
    let squared = |centre: &[f64; 2]| {
        let (dx, dy) = (centre[0] - point[0], centre[1] - point[1]);
        dx * dx + dy * dy
    };
    let mut triangle = 0;
    for (index, centre) in centres.iter().enumerate() {
        if squared(centre) < squared(&centres[triangle]) {
            triangle = index;
        }
    }
    // The walk across the edges the point lies beyond.
    let mut previous = None;
    let mut visited: Vec<usize> = Vec::new();
    let mut found = false;
    'walk: loop {
        for (edge, neighbour) in triangles[triangle].neighbours.iter().enumerate() {
            if beyond(triangle, edge) > 0.0 {
                let Some(next) = *neighbour else {
                    break 'walk;
                };
                if Some(next) == previous {
                    found = true;
                    break 'walk;
                }
                if visited.contains(&next) || visited.len() >= 100 {
                    break 'walk;
                }
                visited.push(next);
                previous = Some(triangle);
                triangle = next;
                continue 'walk;
            }
        }
        found = true;
        break;
    }
    if found {
        return (triangle, point);
    }
    // No triangle holds the point: it is moved onto the edge or the corner of the last
    // triangle of the walk that it lies beyond.
    let distances: [f64; 3] = std::array::from_fn(|edge| beyond(triangle, edge));
    let corner = |local: usize| points[triangles[triangle].vertices[local]];
    let onto = |edge: usize| -> [f64; 2] {
        std::array::from_fn(|i| (-distances[edge]).mul_add(edges[triangle][edge][i], point[i]))
    };
    let moved = if distances[0] > 0.0 {
        if distances[1] > 0.0 {
            corner(2)
        } else if distances[2] > 0.0 {
            corner(1)
        } else {
            onto(0)
        }
    } else if distances[1] > 0.0 {
        if distances[2] > 0.0 {
            corner(0)
        } else {
            onto(1)
        }
    } else {
        onto(2)
    };
    (triangle, moved)
}

fn signed_distance(line: &[f64; 3], point: [f64; 2]) -> f64 {
    line[0].mul_add(point[0], line[1] * point[1]) + line[2]
}

/// The lines through the edges of a triangle (ccx straighteq2d.f): entry `k` is the edge
/// opposite corner `k` as `a x + b y + c = 0` with the unit normal `(a, b)` pointing out of
/// the triangle.
fn edge_lines(corners: [[f64; 2]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|k| {
        let from = corners[(k + 1) % 3];
        let to = corners[(k + 2) % 3];
        let (dx, dy) = (to[0] - from[0], to[1] - from[1]);
        let length = dx.mul_add(dx, dy * dy).sqrt();
        let (a, b) = (dy / length, -(dx / length));
        let offset = a.mul_add(to[0], b * to[1]);
        if a.mul_add(corners[k][0], b * corners[k][1]) - offset > 0.0 {
            [-a, -b, offset]
        } else {
            [a, b, -offset]
        }
    })
}

/// The value at `at` of the plane through three points with their values (ccx plane_eq.f).
/// ccx writes the plane as `a x + b y + c z = 1`, which no plane through the origin fulfils:
/// for such a plane, and so for values that are all zero, it gives zero.
fn plane_value(
    ([x1, y1], z1): ([f64; 2], f64),
    ([x2, y2], z2): ([f64; 2], f64),
    ([x3, y3], z3): ([f64; 2], f64),
    [x0, y0]: [f64; 2],
) -> f64 {
    let d = (y1 * z2) * x3;
    let d = (x1 * y2).mul_add(z3, d);
    let d = (z1 * x2).mul_add(y3, d);
    let d = (-y3).mul_add(x1 * z2, d);
    let d = (-z3).mul_add(y1 * x2, d);
    let d = (-x3).mul_add(y2 * z1, d);
    if d == 0.0 {
        return 0.0;
    }
    let a = y2.mul_add(z3, y1 * z2);
    let a = z1.mul_add(y3, a);
    let a = (-z2).mul_add(y3, a);
    let a = (-z3).mul_add(y1, a) - y2 * z1;
    let b = x1.mul_add(z3, z2 * x3) + z1 * x2 - x1 * z2;
    let b = (-z3).mul_add(x2, b);
    let b = (-x3).mul_add(z1, b);
    let c = y1.mul_add(x3, x1 * y2);
    let c = x2.mul_add(y3, c);
    let c = (-x1).mul_add(y3, c) - y1 * x2;
    let c = (-y2).mul_add(x3, c);
    let inverse = 1.0 / d;
    let (a, b, c) = (a * inverse, b * inverse, c * inverse);
    (-y0).mul_add(b, (-x0).mul_add(a, 1.0)) * (1.0 / c)
}

/// A triangle of the triangulation.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Triangle {
    /// Indices of its corners, counter-clockwise.
    vertices: [usize; 3],
    /// The triangle across the edge opposite each corner; none at the border.
    neighbours: [Option<usize>; 3],
}

const NOT_ADJACENT: &str = "contact state: the triangulation of the slave integration points \
    of the last increment failed";

/// The Delaunay triangulation of `points` (ccx deltri.f). The points come back scaled to the
/// unit square and back, as ccx leaves them for what follows.
fn delaunay(points: &mut [[f64; 2]]) -> Result<Vec<Triangle>, &'static str> {
    let n = points.len();
    // As in the Fortran source, points and triangles are numbered from 1 and 0 stands for
    // "none"; three more points are the corners of a triangle around all of them.
    let mut x = vec![0.0; n + 4];
    let mut y = vec![0.0; n + 4];
    for (index, point) in points.iter().enumerate() {
        x[index + 1] = point[0];
        y[index + 1] = point[1];
    }
    let (mut xmin, mut xmax, mut ymin, mut ymax) = (x[1], x[1], y[1], y[1]);
    for p in 2..=n {
        xmin = xmin.min(x[p]);
        xmax = xmax.max(x[p]);
        ymin = ymin.min(y[p]);
        ymax = ymax.max(y[p]);
    }
    let dmax = (xmax - xmin).max(ymax - ymin);
    let fact = 1.0 / dmax;
    for p in 1..=n {
        x[p] = (x[p] - xmin) * fact;
        y[p] = (y[p] - ymin) * fact;
    }
    let list = insertion_order(&x, &y, n, [xmax - xmin, ymax - ymin], dmax);
    let (v, e, numtri) = triangulate(&mut x, &mut y, &list, n)?;
    for (index, point) in points.iter_mut().enumerate() {
        *point = [
            x[index + 1].mul_add(dmax, xmin),
            y[index + 1].mul_add(dmax, ymin),
        ];
    }
    let triangles = (1..=numtri).map(|t| Triangle {
        vertices: v[t].map(|vertex| vertex - 1),
        // ccx interpolateinface.f turns the neighbours of delaun.f, which are across the
        // edge that starts at a corner, into those opposite a corner.
        neighbours: [e[t][1], e[t][2], e[t][0]].map(|neighbour| neighbour.checked_sub(1)),
    });
    Ok(triangles.collect())
}

/// The order in which the points are inserted (ccx bsort.f): by the bin of a grid over the
/// points, the bins numbered row by row in alternating directions.
fn insertion_order(x: &[f64], y: &[f64], n: usize, extent: [f64; 2], dmax: f64) -> Vec<usize> {
    let ndiv = (n as f64).powf(0.25).round() as i64;
    let factx = ndiv as f64 / (extent[0] * 1.01 / dmax);
    let facty = ndiv as f64 / (extent[1] * 1.01 / dmax);
    let mut bin = vec![0_i64; n + 1];
    for p in 1..=n {
        let i = (y[p] * facty) as i64;
        let j = (x[p] * factx) as i64;
        bin[p] = if i % 2 == 0 {
            i * ndiv + j + 1
        } else {
            (i + 1) * ndiv - j
        };
    }
    let mut list: Vec<usize> = (0..=n).collect();
    sort_by_key(n, &mut list, &bin);
    list
}

/// ccx qsorti.f: sorts `list[1..=n]` by ascending `key[list[i]]`. Not stable; the order of
/// equal keys is the one this quicksort leaves.
fn sort_by_key(n: usize, list: &mut [usize], key: &[i64]) {
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let (mut ll, mut lr) = (1_usize, n);
    loop {
        while ll < lr {
            let (mut nl, mut nr) = (ll, lr);
            let lm = (ll + lr) / 2;
            let guess = key[list[lm]];
            loop {
                while key[list[nl]] < guess {
                    nl += 1;
                }
                while guess < key[list[nr]] {
                    nr -= 1;
                }
                if nl + 1 < nr {
                    list.swap(nl, nr);
                    nl += 1;
                    nr -= 1;
                } else {
                    break;
                }
            }
            if nl <= nr {
                if nl < nr {
                    list.swap(nl, nr);
                }
                nl += 1;
                nr -= 1;
            }
            if nr < lm {
                stack.push((nl, lr));
                lr = nr;
            } else {
                stack.push((ll, nr));
                ll = nl;
            }
        }
        match stack.pop() {
            Some((left, right)) => (ll, lr) = (left, right),
            None => return,
        }
    }
}

type Corners = Vec<[usize; 3]>;

/// ccx delaun.f: inserts the points `list[1..=n]` one by one into a triangle around all of
/// them, swapping diagonals until no point lies inside the circle through the corners of a
/// triangle, and removes the triangles that have a corner of the first triangle. Returns the
/// corners of the triangles, their neighbours across the edge that starts at each corner (0
/// for none) and the number of triangles; both arrays are numbered from 1.
fn triangulate(
    x: &mut [f64],
    y: &mut [f64],
    list: &[usize],
    n: usize,
) -> Result<(Corners, Corners, usize), &'static str> {
    let mut v = vec![[0_usize; 3]; 2 * n + 2];
    let mut e = vec![[0_usize; 3]; 2 * n + 2];
    v[1] = [n + 1, n + 2, n + 3];
    (x[n + 1], y[n + 1]) = (-100000.0, -100000.0);
    (x[n + 2], y[n + 2]) = (100000.0, -100000.0);
    (x[n + 3], y[n + 3]) = (0.0, 100000.0);
    let mut numtri = 1;
    let mut stack: Vec<usize> = Vec::new();
    for &p in &list[1..=n] {
        let (xp, yp) = (x[p], y[p]);
        let t = triangle_holding(xp, yp, x, y, &v, &e, numtri)?;
        let [a, b, c] = e[t];
        let [v1, v2, v3] = v[t];
        v[t] = [p, v1, v2];
        e[t] = [numtri + 2, a, numtri + 1];
        numtri += 1;
        v[numtri] = [p, v2, v3];
        e[numtri] = [t, b, numtri + 1];
        numtri += 1;
        v[numtri] = [p, v3, v1];
        e[numtri] = [numtri - 1, c, t];
        if a != 0 {
            stack.push(t);
        }
        if b != 0 {
            let edge = edge_to(&e, b, t)?;
            e[b][edge] = numtri - 1;
            stack.push(numtri - 1);
        }
        if c != 0 {
            let edge = edge_to(&e, c, t)?;
            e[c][edge] = numtri;
            stack.push(numtri);
        }
        while let Some(l) = stack.pop() {
            let r = e[l][1];
            let erl = edge_to(&e, r, l)?;
            let era = (erl + 1) % 3;
            let erb = (era + 1) % 3;
            let (v1, v2, v3) = (v[r][erl], v[r][era], v[r][erb]);
            if swaps([x[v1], y[v1]], [x[v2], y[v2]], [x[v3], y[v3]], [xp, yp]) {
                let a = e[r][era];
                let b = e[r][erb];
                let c = e[l][2];
                v[l][2] = v3;
                e[l][1] = a;
                e[l][2] = r;
                v[r] = [p, v3, v1];
                e[r] = [l, b, c];
                if a != 0 {
                    let edge = edge_to(&e, a, r)?;
                    e[a][edge] = l;
                    stack.push(l);
                }
                if b != 0 {
                    stack.push(r);
                }
                if c != 0 {
                    let edge = edge_to(&e, c, l)?;
                    e[c][edge] = r;
                }
            }
        }
    }
    if numtri != 2 * n + 1 {
        return Err(NOT_ADJACENT);
    }
    let outer = |corners: &[usize; 3]| corners.iter().any(|&corner| corner > n);
    let total = numtri;
    numtri = 0;
    for t in 1..=total {
        if outer(&v[t]) {
            for i in 0..3 {
                let a = e[t][i];
                if a != 0 {
                    let edge = edge_to(&e, a, t)?;
                    e[a][edge] = 0;
                }
            }
        } else {
            numtri += 1;
            if numtri == t {
                continue;
            }
            for i in 0..3 {
                let a = e[t][i];
                e[numtri][i] = a;
                v[numtri][i] = v[t][i];
                if a != 0 {
                    let edge = edge_to(&e, a, t)?;
                    e[a][edge] = numtri;
                }
            }
        }
    }
    Ok((v, e, numtri))
}

/// ccx triloc.f: the triangle that holds a point, walking from the newest triangle across
/// the edges the point lies to the right of.
fn triangle_holding(
    xp: f64,
    yp: f64,
    x: &[f64],
    y: &[f64],
    v: &[[usize; 3]],
    e: &[[usize; 3]],
    numtri: usize,
) -> Result<usize, &'static str> {
    let mut t = numtri;
    'walk: loop {
        if t == 0 {
            return Err(NOT_ADJACENT);
        }
        for i in 0..3 {
            let v1 = v[t][i];
            let v2 = v[t][(i + 1) % 3];
            if (y[v1] - yp) * (x[v2] - xp) > (x[v1] - xp) * (y[v2] - yp) {
                t = e[t][i];
                continue 'walk;
            }
        }
        return Ok(t);
    }
}

/// ccx edg.f: the edge of triangle `l` that triangle `k` lies across.
fn edge_to(e: &[[usize; 3]], l: usize, k: usize) -> Result<usize, &'static str> {
    e[l].iter().position(|&t| t == k).ok_or(NOT_ADJACENT)
}

/// ccx swap.f: whether the point `p` lies inside the circle through the corners 1, 2, 3 of
/// the triangle across the edge 1-2, so that the diagonal is swapped.
fn swaps([x1, y1]: [f64; 2], [x2, y2]: [f64; 2], [x3, y3]: [f64; 2], [xp, yp]: [f64; 2]) -> bool {
    let (x13, y13) = (x1 - x3, y1 - y3);
    let (x23, y23) = (x2 - x3, y2 - y3);
    let (x1p, y1p) = (x1 - xp, y1 - yp);
    let (x2p, y2p) = (x2 - xp, y2 - yp);
    let cosa = x13.mul_add(x23, y13 * y23);
    let cosb = x1p.mul_add(x2p, y1p * y2p);
    if cosa >= 0.0 && cosb >= 0.0 {
        false
    } else if cosa < 0.0 && cosb < 0.0 {
        true
    } else {
        let sina = x13.mul_add(y23, -(y13 * x23));
        let sinb = y1p.mul_add(x2p, -(x1p * y2p));
        cosb.mul_add(sina, sinb * cosa) < 0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A state whose nine variables are `scale * (k + 1)` for variable `k`.
    fn state(scale: f64) -> PointState {
        PointState::from_values(std::array::from_fn(|k| scale * (k + 1) as f64))
    }

    /// Points spread over the square [-1, 1]² without any regularity, the corners first.
    fn scattered(count: usize) -> Vec<[f64; 2]> {
        let mut points = vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let mut seed = 12345_u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1_u64 << 53) as f64 * 1.9 - 0.95
        };
        while points.len() < count {
            points.push([next(), next()]);
        }
        points
    }

    fn area(triangle: &Triangle, points: &[[f64; 2]]) -> f64 {
        let [a, b, c] = triangle.vertices.map(|v| points[v]);
        ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) / 2.0
    }

    #[test]
    fn the_triangles_cover_the_points_and_no_point_lies_in_the_circle_of_a_triangle() {
        for count in [4, 5, 7, 28, 150] {
            let mut points = scattered(count);
            let triangles = delaunay(&mut points).unwrap();

            let covered: f64 = triangles.iter().map(|t| area(t, &points)).sum();
            assert!((covered - 4.0).abs() < 1e-12, "{count} points: {covered}");
            for triangle in &triangles {
                assert!(area(triangle, &points) > 0.0, "counter-clockwise");
                let [a, b, c] = triangle.vertices.map(|v| points[v]);
                // Centre of the circle through the corners.
                let d = 2.0 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]));
                let square = |p: [f64; 2]| p[0] * p[0] + p[1] * p[1];
                let centre = [
                    (square(a) * (b[1] - c[1])
                        + square(b) * (c[1] - a[1])
                        + square(c) * (a[1] - b[1]))
                        / d,
                    (square(a) * (c[0] - b[0])
                        + square(b) * (a[0] - c[0])
                        + square(c) * (b[0] - a[0]))
                        / d,
                ];
                let from_centre = |p: [f64; 2]| square([p[0] - centre[0], p[1] - centre[1]]);
                let radius = from_centre(a);
                for (index, &point) in points.iter().enumerate() {
                    if !triangle.vertices.contains(&index) {
                        assert!(from_centre(point) > radius * (1.0 - 1e-9), "{count} points");
                    }
                }
            }
        }
    }

    #[test]
    fn neighbours_lie_across_the_edge_opposite_a_corner() {
        let mut points = scattered(40);
        let triangles = delaunay(&mut points).unwrap();

        let mut borders = 0;
        for (index, triangle) in triangles.iter().enumerate() {
            for corner in 0..3 {
                let edge = [(corner + 1) % 3, (corner + 2) % 3].map(|k| triangle.vertices[k]);
                match triangle.neighbours[corner] {
                    Some(other) => {
                        let other = &triangles[other];
                        assert!(edge.iter().all(|vertex| other.vertices.contains(vertex)));
                        assert!(other.neighbours.contains(&Some(index)));
                    }
                    None => borders += 1,
                }
            }
        }
        // 40 points of which the 4 corners span the hull: 4 border edges.
        assert_eq!(borders, 4);
    }

    #[test]
    fn a_state_that_varies_linearly_over_the_face_is_carried_over_exactly() {
        let at = |[x, y]: [f64; 2]| state(1.0 + 0.3 * x - 0.2 * y);
        let old: Vec<([f64; 2], PointState)> =
            scattered(28).into_iter().map(|p| (p, at(p))).collect();
        let new = [[0.1, 0.2], [-0.7, 0.4], [0.9, -0.9], [0.0, 0.0]];

        let states = interpolate(&old, &new).unwrap();

        for (state, point) in states.iter().zip(new) {
            for (actual, expected) in state.values().iter().zip(at(point).values()) {
                assert!((actual - expected).abs() < 1e-12, "{point:?}");
            }
        }
    }

    #[test]
    fn a_point_outside_the_old_points_gets_the_state_of_the_nearest_place_among_them() {
        // A triangle of old points with the values 1, 2 and 4 of the first variable.
        let old = [
            ([0.0, 0.0], state(1.0)),
            ([1.0, 0.0], state(2.0)),
            ([0.0, 1.0], state(4.0)),
        ];
        // Below the first edge, beyond the second corner, and outside the long edge.
        let new = [[0.5, -0.3], [1.5, -0.2], [0.75, 0.75]];

        let states = interpolate(&old, &new).unwrap();

        for (state, expected) in states.iter().zip([1.5, 2.0, 3.0]) {
            assert!((state.slid[0] - expected).abs() < 1e-12, "{state:?}");
        }
    }

    #[test]
    fn a_face_with_fewer_than_three_old_points_starts_from_zero() {
        let old = [([0.0, 0.0], state(1.0)), ([1.0, 0.0], state(2.0))];

        let states = interpolate(&old, &[[0.5, 0.0], [0.2, 0.1]]).unwrap();

        assert_eq!(states, [PointState::default(); 2]);
        assert_eq!(interpolate(&[], &[[0.5, 0.0]]).unwrap().len(), 1);
    }

    #[test]
    fn a_plane_through_the_origin_gives_zero_as_in_ccx() {
        // plane_eq.f writes the plane as a x + b y + c z = 1.
        let through_origin = |[x, y]: [f64; 2]| 2.0 * x - y;
        let corners = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]].map(|p| (p, through_origin(p)));
        let [a, b, c] = corners;
        assert_eq!(plane_value(a, b, c, [0.25, 0.25]), 0.0);
        let unmoved = [[0.5, 0.5], [1.0, 0.0], [0.0, 1.0]].map(|p| (p, 0.0));
        let [a, b, c] = unmoved;
        assert_eq!(plane_value(a, b, c, [0.5, 0.4]), 0.0);
    }
}
