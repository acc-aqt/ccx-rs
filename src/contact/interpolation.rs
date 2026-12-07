//! Carries the friction state of a slave face from the integration points of the last
//! increment to those of the new one (ccx interpolateinface.f): the old points are
//! triangulated in the natural coordinates of the face, and a new point takes the values of
//! the plane through the three old points of the triangle it lies in.
//!
//! The triangulation is S. W. Sloan's Delaunay algorithm as ccx has it (deltri.f, bsort.f,
//! qsorti.f, delaun.f, triloc.f, swap.f, edg.f), ported statement by statement: where four
//! old points lie on a circle, which two triangles they make decides the values in between.
//! Arrays keep ccx's numbering from 1; entry 0 is unused.

use super::element::SlipState;

/// A triangle of old points: its corners, and per corner the triangle beyond the edge
/// opposite to it (0: none).
#[derive(Debug, Clone, Copy, Default)]
struct Triangle {
    corners: [usize; 3],
    beyond: [usize; 3],
}

/// The friction states at the `new` points of a slave face from the states at its `old`
/// points, both given by their natural coordinates. As in ccx a face with fewer than three
/// old points hands nothing on.
pub(super) fn interpolate(old: &[([f64; 2], SlipState)], new: &[[f64; 2]]) -> Vec<SlipState> {
    let count = old.len();
    if count <= 2 {
        return vec![SlipState::default(); new.len()];
    }
    // ccx `coi`, with room for the three corners of the triangle around all points.
    let mut x = vec![0.0; count + 4];
    let mut y = vec![0.0; count + 4];
    for (index, (natural, _)) in old.iter().enumerate() {
        x[index + 1] = natural[0];
        y[index + 1] = natural[1];
    }
    let triangles = triangulate(count, &mut x, &mut y);
    let lines: Vec<[f64; 9]> = triangles
        .iter()
        .map(|t| edge_lines(t.corners.map(|corner| [x[corner], y[corner]])))
        .collect();
    let centres: Vec<[f64; 2]> = triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.corners;
            [(x[a] + x[b] + x[c]) / 3.0, (y[a] + y[b] + y[c]) / 3.0]
        })
        .collect();
    new.iter()
        .map(|&point| {
            let (triangle, at) = locate(point, &triangles, &lines, &centres, &x, &y);
            let corners = triangles[triangle].corners;
            let values = corners.map(|corner| old[corner - 1].1.values());
            let state = std::array::from_fn(|k| {
                let [a, b, c] = corners;
                plane_value(
                    [x[a], y[a], values[0][k]],
                    [x[b], y[b], values[1][k]],
                    [x[c], y[c], values[2][k]],
                    at,
                )
            });
            SlipState::from_values(state)
        })
        .collect()
}

/// The triangle (from 1) a new point is read from, and where: the point itself inside the
/// triangulation, else the nearest point of the triangle the search ended in.
fn locate(
    point: [f64; 2],
    triangles: &[Triangle],
    lines: &[[f64; 9]],
    centres: &[[f64; 2]],
    x: &[f64],
    y: &[f64],
) -> (usize, [f64; 2]) {
    let outside = |triangle: usize, edge: usize| -> f64 {
        let line = &lines[triangle][3 * edge..3 * edge + 3];
        line[0] * point[0] + line[1] * point[1] + line[2]
    };
    // ccx near2d.f: the triangle whose centre is nearest; the first one on a tie.
    let mut triangle = 1;
    let mut nearest = f64::INFINITY;
    for (index, centre) in centres.iter().enumerate().skip(1) {
        let distance = (centre[0] - point[0]).powi(2) + (centre[1] - point[1]).powi(2);
        if distance < nearest {
            nearest = distance;
            triangle = index;
        }
    }
    // Walks over the edges the point is outside of. `visited` is kept sorted as ccx keeps it.
    let mut found = false;
    let mut previous = 0;
    let mut visited: Vec<usize> = Vec::new();
    'walk: loop {
        for (edge, &next) in triangles[triangle].beyond.iter().enumerate() {
            if outside(triangle, edge) > 0.0 {
                if next == 0 {
                    break 'walk;
                }
                if next == previous {
                    found = true;
                    break 'walk;
                }
                let place = visited.partition_point(|&t| t <= next);
                if place > 0 && visited[place - 1] == next {
                    break 'walk;
                }
                if visited.len() == 100 {
                    break 'walk;
                }
                visited.insert(place, next);
                previous = triangle;
                triangle = next;
                continue 'walk;
            } else if edge == 2 {
                found = true;
                break 'walk;
            }
        }
    }
    if found {
        return (triangle, point);
    }
    let corner = |local: usize| {
        let node = triangles[triangle].corners[local];
        [x[node], y[node]]
    };
    let distance: [f64; 3] = std::array::from_fn(|edge| outside(triangle, edge));
    let onto_edge = |edge: usize| {
        let line = &lines[triangle][3 * edge..3 * edge + 2];
        [
            point[0] - distance[edge] * line[0],
            point[1] - distance[edge] * line[1],
        ]
    };
    let at = if distance[0] > 0.0 {
        if distance[1] > 0.0 {
            corner(2)
        } else if distance[2] > 0.0 {
            corner(1)
        } else {
            onto_edge(0)
        }
    } else if distance[1] > 0.0 {
        if distance[2] > 0.0 {
            corner(0)
        } else {
            onto_edge(1)
        }
    } else {
        onto_edge(2)
    };
    (triangle, at)
}

/// ccx straighteq2d.f: per corner the line through the opposite edge as `a x + b y + c = 0`
/// with (a, b) a unit vector pointing out of the triangle.
fn edge_lines(corners: [[f64; 2]; 3]) -> [f64; 9] {
    let mut lines = [0.0; 9];
    // (from, to, opposite corner) of the edges opposite corners 1, 2 and 3.
    for (edge, (from, to, opposite)) in [(1, 2, 0), (2, 0, 1), (0, 1, 2)].into_iter().enumerate() {
        let dx = corners[to][0] - corners[from][0];
        let dy = corners[to][1] - corners[from][1];
        let length = (dx * dx + dy * dy).sqrt();
        let mut a = dy / length;
        let mut b = -dx / length;
        let mut c = -(a * corners[to][0] + b * corners[to][1]);
        if a * corners[opposite][0] + b * corners[opposite][1] + c > 0.0 {
            (a, b, c) = (-a, -b, -c);
        }
        lines[3 * edge..3 * edge + 3].copy_from_slice(&[a, b, c]);
    }
    lines
}

/// ccx plane_eq.f: the height at `at` of the plane through three points (x, y, height), from
/// the plane written as `a x + b y + c z = 1`. A plane through the origin cannot be written
/// so; ccx gives zero for it, and so does this.
fn plane_value(p1: [f64; 3], p2: [f64; 3], p3: [f64; 3], at: [f64; 2]) -> f64 {
    let ([x1, y1, z1], [x2, y2, z2], [x3, y3, z3]) = (p1, p2, p3);
    let d = x1 * y2 * z3 + y1 * z2 * x3 + z1 * x2 * y3 - x1 * z2 * y3 - y1 * x2 * z3 - z1 * y2 * x3;
    if d == 0.0 {
        return 0.0;
    }
    let a = 1.0 / d * (y2 * z3 + y1 * z2 + z1 * y3 - z2 * y3 - y1 * z3 - z1 * y2);
    let b = 1.0 / d * (x1 * z3 + z2 * x3 + z1 * x2 - x1 * z2 - x2 * z3 - z1 * x3);
    let c = 1.0 / d * (x1 * y2 + y1 * x3 + x2 * y3 - x1 * y3 - y1 * x2 - y2 * x3);
    1.0 / c * (1.0 - a * at[0] - b * at[1])
}

/// ccx deltri.f and interpolateinface.f: the Delaunay triangulation of points 1..=count.
/// The coordinates come back scaled to the unit square and back, as ccx leaves them.
/// Returns the triangles from index 1.
fn triangulate(count: usize, x: &mut [f64], y: &mut [f64]) -> Vec<Triangle> {
    let mut list: Vec<usize> = (0..=count).collect();
    let (mut xmin, mut xmax, mut ymin, mut ymax) = (x[1], x[1], y[1], y[1]);
    for p in 2..=count {
        xmin = xmin.min(x[p]);
        xmax = xmax.max(x[p]);
        ymin = ymin.min(y[p]);
        ymax = ymax.max(y[p]);
    }
    let dmax = (xmax - xmin).max(ymax - ymin);
    let fact = 1.0 / dmax;
    for p in 1..=count {
        x[p] = (x[p] - xmin) * fact;
        y[p] = (y[p] - ymin) * fact;
    }
    bin_sort(count, x, y, (xmax - xmin, ymax - ymin, dmax), &mut list);
    let (mut v, mut e, total) = delaunay(count, x, y, &list);
    for p in 1..=count {
        x[p] = x[p] * dmax + xmin;
        y[p] = y[p] * dmax + ymin;
    }
    // delaun.f, the end: drops the triangles that have a corner of the triangle around all
    // points, and closes the numbering.
    let outer = |v: &[[usize; 4]], t: usize| (1..=3).any(|i| v[t][i] > count);
    let mut kept = 0;
    for t in 1..=total {
        if outer(&v, t) {
            for i in 1..=3 {
                let a = e[t][i];
                if a != 0 {
                    let edge = edge_of(a, t, &e);
                    e[a][edge] = 0;
                }
            }
        } else {
            kept += 1;
            for i in 1..=3 {
                let a = e[t][i];
                e[kept][i] = a;
                v[kept][i] = v[t][i];
                if a != 0 {
                    let edge = edge_of(a, t, &e);
                    e[a][edge] = kept;
                }
            }
        }
    }
    // interpolateinface.f turns the neighbours so that each lies opposite its corner.
    let mut triangles = vec![Triangle::default()];
    for t in 1..=kept {
        triangles.push(Triangle {
            corners: [v[t][1], v[t][2], v[t][3]],
            beyond: [e[t][2], e[t][3], e[t][1]],
        });
    }
    triangles
}

/// ccx bsort.f and qsorti.f: orders the points along a path that snakes through a grid of
/// bins, so that each point is inserted near the one before.
fn bin_sort(
    count: usize,
    x: &[f64],
    y: &[f64],
    (width, height, dmax): (f64, f64, f64),
    list: &mut [usize],
) {
    // Fortran: nint(real(n)**0.25d0), with n converted in single precision.
    let ndiv = f64::from(count as f32).powf(0.25).round() as i64;
    let factx = f64::from(ndiv as f32) / (width * 1.01 / dmax);
    let facty = f64::from(ndiv as f32) / (height * 1.01 / dmax);
    let mut key = vec![0_i64; count + 1];
    for p in 1..=count {
        let i = (y[p] * facty) as i64;
        let j = (x[p] * factx) as i64;
        key[p] = if i % 2 == 0 {
            i * ndiv + j + 1
        } else {
            (i + 1) * ndiv - j
        };
    }
    // qsorti.f: an unstable quicksort; its order among equal keys is part of the result.
    let (mut left, mut right) = (1_usize, count);
    let mut stack: Vec<(usize, usize)> = Vec::new();
    loop {
        while left < right {
            let (mut nl, mut nr) = (left, right);
            let middle = (left + right) / 2;
            let guess = key[list[middle]];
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
            if nr < middle {
                stack.push((nl, right));
                right = nr;
            } else {
                stack.push((left, nr));
                left = nl;
            }
        }
        match stack.pop() {
            Some((l, r)) => (left, right) = (l, r),
            None => break,
        }
    }
}

/// The edge (1..=3) of triangle `l` beyond which triangle `k` lies (ccx edg.f).
fn edge_of(l: usize, k: usize, e: &[[usize; 4]]) -> usize {
    (1..=3)
        .find(|&i| e[l][i] == k)
        .expect("triangles of a triangulation that share an edge")
}

/// ccx delaun.f up to its clean-up: inserts the points in the order of `list` into a
/// triangle around all of them. Returns the corners `v` and neighbours `e` of the triangles
/// (edge i of a triangle runs from its corner i to the next) and their number.
fn delaunay(
    count: usize,
    x: &mut [f64],
    y: &mut [f64],
    list: &[usize],
) -> (Vec<[usize; 4]>, Vec<[usize; 4]>, usize) {
    let size = 2 * count + 2;
    let mut v = vec![[0_usize; 4]; size];
    let mut e = vec![[0_usize; 4]; size];
    v[1] = [0, count + 1, count + 2, count + 3];
    x[count + 1] = -100000.0;
    x[count + 2] = 100000.0;
    x[count + 3] = 0.0;
    y[count + 1] = -100000.0;
    y[count + 2] = -100000.0;
    y[count + 3] = 100000.0;
    let mut total = 1;
    let mut stack: Vec<usize> = Vec::new();
    for &p in &list[1..=count] {
        let (xp, yp) = (x[p], y[p]);
        let t = triangle_with(xp, yp, x, y, &v, &e, total);
        let (a, b, c) = (e[t][1], e[t][2], e[t][3]);
        let (v1, v2, v3) = (v[t][1], v[t][2], v[t][3]);
        v[t] = [0, p, v1, v2];
        e[t] = [0, total + 2, a, total + 1];
        total += 1;
        v[total] = [0, p, v2, v3];
        e[total] = [0, t, b, total + 1];
        total += 1;
        v[total] = [0, p, v3, v1];
        e[total] = [0, total - 1, c, t];
        if a != 0 {
            stack.push(t);
        }
        if b != 0 {
            let edge = edge_of(b, t, &e);
            e[b][edge] = total - 1;
            stack.push(total - 1);
        }
        if c != 0 {
            let edge = edge_of(c, t, &e);
            e[c][edge] = total;
            stack.push(total);
        }
        while let Some(l) = stack.pop() {
            let r = e[l][2];
            let erl = edge_of(r, l, &e);
            let era = erl % 3 + 1;
            let erb = era % 3 + 1;
            let (v1, v2, v3) = (v[r][erl], v[r][era], v[r][erb]);
            if swap([x[v1], y[v1]], [x[v2], y[v2]], [x[v3], y[v3]], [xp, yp]) {
                let (a, b, c) = (e[r][era], e[r][erb], e[l][3]);
                v[l][3] = v3;
                e[l][2] = a;
                e[l][3] = r;
                v[r] = [0, p, v3, v1];
                e[r] = [0, l, b, c];
                if a != 0 {
                    let edge = edge_of(a, r, &e);
                    e[a][edge] = l;
                    stack.push(l);
                }
                if b != 0 {
                    stack.push(r);
                }
                if c != 0 {
                    let edge = edge_of(c, l, &e);
                    e[c][edge] = r;
                }
            }
        }
    }
    assert_eq!(total, 2 * count + 1, "the triangulation of {count} points");
    (v, e, total)
}

/// ccx triloc.f: the triangle that holds the point, found by walking from the last one.
fn triangle_with(
    xp: f64,
    yp: f64,
    x: &[f64],
    y: &[f64],
    v: &[[usize; 4]],
    e: &[[usize; 4]],
    total: usize,
) -> usize {
    let mut t = total;
    'walk: loop {
        for i in 1..=3 {
            let v1 = v[t][i];
            let v2 = v[t][i % 3 + 1];
            if (y[v1] - yp) * (x[v2] - xp) > (x[v1] - xp) * (y[v2] - yp) {
                t = e[t][i];
                continue 'walk;
            }
        }
        return t;
    }
}

/// ccx swap.f: whether the point lies inside the circle through the three corners, so that
/// the edge between the first two has to be swapped.
fn swap(p1: [f64; 2], p2: [f64; 2], p3: [f64; 2], p: [f64; 2]) -> bool {
    let (x13, y13) = (p1[0] - p3[0], p1[1] - p3[1]);
    let (x23, y23) = (p2[0] - p3[0], p2[1] - p3[1]);
    let (x1p, y1p) = (p1[0] - p[0], p1[1] - p[1]);
    let (x2p, y2p) = (p2[0] - p[0], p2[1] - p[1]);
    let cosa = x13 * x23 + y13 * y23;
    let cosb = x2p * x1p + y1p * y2p;
    if cosa >= 0.0 && cosb >= 0.0 {
        false
    } else if cosa < 0.0 && cosb < 0.0 {
        true
    } else {
        let sina = x13 * y23 - x23 * y13;
        let sinb = x2p * y1p - x1p * y2p;
        sina * cosb + sinb * cosa < 0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A state whose nine values are planes over the face, none through the origin.
    fn linear_state(natural: [f64; 2]) -> SlipState {
        SlipState::from_values(std::array::from_fn(|k| {
            let k = k as f64;
            0.5 + k + (0.3 - 0.1 * k) * natural[0] + (0.2 * k - 0.7) * natural[1]
        }))
    }

    /// 25 points scattered over the square [-1, 1]².
    fn scattered() -> Vec<[f64; 2]> {
        (0..25)
            .map(|i| {
                let (row, column) = ((i / 5) as f64, (i % 5) as f64);
                [
                    -0.9 + 0.45 * column + 0.07 * ((3 * i) % 4) as f64,
                    -0.9 + 0.45 * row - 0.05 * ((5 * i) % 3) as f64,
                ]
            })
            .collect()
    }

    fn with_states(points: &[[f64; 2]]) -> Vec<([f64; 2], SlipState)> {
        points.iter().map(|&p| (p, linear_state(p))).collect()
    }

    fn assert_states_close(actual: &SlipState, expected: &SlipState, label: &str) {
        for (a, e) in actual.values().iter().zip(expected.values()) {
            assert!((a - e).abs() < 1e-12, "{label}: {actual:?} vs {expected:?}");
        }
    }

    #[test]
    fn a_state_that_is_linear_over_the_face_is_handed_on_unchanged() {
        let old = with_states(&scattered());
        let new = [
            [0.0, 0.0],
            [0.31, -0.42],
            [-0.6, 0.55],
            [0.7, 0.2],
            [-0.2, -0.7],
        ];

        let states = interpolate(&old, &new);

        for (state, &point) in states.iter().zip(&new) {
            assert_states_close(state, &linear_state(point), &format!("{point:?}"));
        }
    }

    #[test]
    fn a_new_point_at_an_old_one_takes_its_state() {
        let points = scattered();
        let old: Vec<([f64; 2], SlipState)> = points
            .iter()
            .enumerate()
            .map(|(index, &p)| {
                let bumpy = std::array::from_fn(|k| 1.0 + ((7 * index + 3 * k) % 11) as f64);
                (p, SlipState::from_values(bumpy))
            })
            .collect();

        let states = interpolate(&old, &points);

        for (index, (state, (_, expected))) in states.iter().zip(&old).enumerate() {
            assert_states_close(state, expected, &format!("point {index}"));
        }
    }

    #[test]
    fn a_new_point_beside_the_old_ones_takes_the_state_at_its_foot_on_their_border() {
        // The old points fill the square [0, 1]²; the new point lies beside an edge.
        let grid: Vec<[f64; 2]> = (0..16)
            .map(|i| [(i % 4) as f64 / 3.0, (i / 4) as f64 / 3.0])
            .collect();
        let old = with_states(&grid);

        let states = interpolate(&old, &[[1.4, 0.45]]);

        assert_states_close(&states[0], &linear_state([1.0, 0.45]), "beside an edge");
    }

    #[test]
    fn a_face_with_fewer_than_three_old_points_hands_nothing_on() {
        let old = with_states(&[[0.1, 0.2], [0.5, 0.5]]);

        let states = interpolate(&old, &[[0.3, 0.3], [0.5, 0.5]]);

        assert_eq!(states, [SlipState::default(); 2]);
        assert!(interpolate(&[], &[[0.0, 0.0]])[0] == SlipState::default());
    }

    #[test]
    fn the_triangles_cover_the_old_points_without_overlap() {
        let points = scattered();
        let mut x = vec![0.0; points.len() + 4];
        let mut y = vec![0.0; points.len() + 4];
        for (index, p) in points.iter().enumerate() {
            (x[index + 1], y[index + 1]) = (p[0], p[1]);
        }

        let triangles = triangulate(points.len(), &mut x, &mut y);

        // The area of the triangles is that of the convex hull, here found by gift wrapping.
        let area: f64 = triangles[1..]
            .iter()
            .map(|t| {
                let [a, b, c] = t.corners.map(|corner| points[corner - 1]);
                ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])).abs() / 2.0
            })
            .sum();
        let start = (0..points.len())
            .min_by(|&a, &b| points[a][0].total_cmp(&points[b][0]))
            .unwrap();
        let (mut hull_area, mut at) = (0.0, start);
        loop {
            let mut next = (at + 1) % points.len();
            for candidate in 0..points.len() {
                let (p, q, r) = (points[at], points[next], points[candidate]);
                if (q[0] - p[0]) * (r[1] - p[1]) - (r[0] - p[0]) * (q[1] - p[1]) < 0.0 {
                    next = candidate;
                }
            }
            hull_area += (points[at][0] * points[next][1] - points[next][0] * points[at][1]) / 2.0;
            at = next;
            if at == start {
                break;
            }
        }
        assert!(
            (area - hull_area.abs()).abs() < 1e-12,
            "{area} vs {hull_area}"
        );
        // Neighbours name each other.
        for (index, triangle) in triangles.iter().enumerate().skip(1) {
            for &other in triangle.beyond.iter().filter(|&&other| other != 0) {
                assert!(triangles[other].beyond.contains(&index));
            }
        }
    }
}
