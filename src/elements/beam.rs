//! The integration points of the C3D20R a B32R beam expands into, over its cross-section
//! (ccx gauss3d13, beamintscheme.f), and their extrapolation to the nodes (extrapolate.f,
//! beamextscheme.f). The points are given by their place along the beam, xi, first.

use super::c3d8::{self, Hex8};
use super::c3d20::{self, Integration};
use super::isoparametric::{Point, Shape};
use super::{ElementType, push_midside_means};

/// The points over the cross-section of a B32R beam, by its `*BEAM SECTION`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SectionPoints {
    /// `SECTION=RECT` or `CIRC`: 5x5 points over the whole solid (gauss3d13).
    Solid,
    /// `SECTION=PIPE`: 8 points on a circle; the ratio of the inner radius to the outer one.
    Pipe { inner_ratio: f64 },
    /// `SECTION=BOX`: 16 points on the middle lines of the walls. `a` is the size along the
    /// first direction of the section, `b` along the second; `walls` are t1 to t4.
    Box { a: f64, b: f64, walls: [f64; 4] },
}

/// ccx's +-1/sqrt(3) along the beam.
fn along() -> [f64; 2] {
    let g = 1.0 / 3f64.sqrt();
    [-g, g]
}

pub(super) fn points(section: SectionPoints) -> Vec<Point> {
    match section {
        SectionPoints::Solid => solid_points(),
        SectionPoints::Pipe { inner_ratio } => pipe_points(inner_ratio),
        SectionPoints::Box { a, b, walls } => box_points(a, b, walls),
    }
}

/// The points over the cross-section of a pipe or a box, those at the first place along the
/// beam (beamintscheme.f), as section forces take them (map3dto1d2d.f).
pub fn cross_section_points(section: SectionPoints) -> Vec<Point> {
    let points = points(section);
    points[..points.len() / 2].to_vec()
}

/// gauss3d13: the points of C3D20R come first, then the others by xi, zeta and eta.
fn solid_points() -> Vec<Point> {
    // ccx gives eta and zeta, and through them the weights, to ten digits only.
    const G2: f64 = 0.5773502692;
    const RULE: [(f64, f64); 5] = [
        (-0.9258200998, 0.197979797979797),
        (-G2, 0.490909090909091),
        (0.0, 0.622222222222222),
        (G2, 0.490909090909091),
        (0.9258200998, 0.197979797979797),
    ];
    let mut points = c3d20::integration_points(Integration::Reduced);
    let xis = [points[0].0[0], points[1].0[0]];
    let own = |at: usize| at == 1 || at == 3;
    for (point, weight) in &mut points {
        *point = [point[0], G2.copysign(point[1]), G2.copysign(point[2])];
        *weight = RULE[1].1 * RULE[1].1;
    }
    for xi in xis {
        for (k, (zeta, along_zeta)) in RULE.into_iter().enumerate() {
            for (j, (eta, along_eta)) in RULE.into_iter().enumerate() {
                if !(own(j) && own(k)) {
                    points.push(([xi, eta, zeta], along_eta * along_zeta));
                }
            }
        }
    }
    points
}

/// The radius of the points of a pipe, as a fraction of the outer radius: where the moment of
/// inertia of the wall is that of the pipe.
fn pipe_radius(inner_ratio: f64) -> f64 {
    ((inner_ratio * inner_ratio + 1.0) / 2.0).sqrt()
}

/// 8 points at a time, a quarter of pi apart from eta on.
fn pipe_points(inner_ratio: f64) -> Vec<Point> {
    let step = std::f64::consts::FRAC_PI_4;
    let radius = pipe_radius(inner_ratio);
    let weight = step * (1.0 - inner_ratio * inner_ratio) / 2.0;
    let around = (0..8).map(|j| {
        let (sin, cos) = (j as f64 * step).sin_cos();
        (radius * cos, radius * sin)
    });
    let around: Vec<(f64, f64)> = around.collect();
    along()
        .into_iter()
        .flat_map(|xi| {
            around
                .iter()
                .map(move |&(eta, zeta)| ([xi, eta, zeta], weight))
        })
        .collect()
}

/// 16 points at a time, round the walls: the corners are points 1, 5, 9 and 13
/// (beamintscheme.f, whose table this is).
fn box_points(a: f64, b: f64, [t1, t2, t3, t4]: [f64; 4]) -> Vec<Point> {
    let section: [(f64, f64, f64); 16] = [
        (
            -(t4 - b) / b,
            -(t1 - a) / a,
            -((((-2.0 * a) + 2.0 * t1 + t3) * t4 + t1 * t2 - 2.0 * b * t1) / (a * b)) / 6.0,
        ),
        (
            -((3.0 * t4 - t2 - 2.0 * b) / b) / 4.0,
            -(t1 - a) / a,
            -((2.0 * t1 * t4 + 2.0 * t1 * t2 - 4.0 * b * t1) / (a * b)) / 3.0,
        ),
        (
            -((t4 - t2) / b) / 2.0,
            -(t1 - a) / a,
            -((t1 * t4 + t1 * t2 - 2.0 * b * t1) / (a * b)) / 3.0,
        ),
        (
            -((t4 - 3.0 * t2 + 2.0 * b) / b) / 4.0,
            -(t1 - a) / a,
            -((2.0 * t1 * t4 + 2.0 * t1 * t2 - 4.0 * b * t1) / (a * b)) / 3.0,
        ),
        (
            (t2 - b) / b,
            -(t1 - a) / a,
            -((t1 * t4 + t2 * t3 + (2.0 * t1 - 2.0 * a) * t2 - 2.0 * b * t1) / (a * b)) / 6.0,
        ),
        (
            (t2 - b) / b,
            ((t3 - 3.0 * t1 + 2.0 * a) / a) / 4.0,
            -((2.0 * t2 * t3 + (2.0 * t1 - 4.0 * a) * t2) / (a * b)) / 3.0,
        ),
        (
            (t2 - b) / b,
            ((t3 - t1) / a) / 2.0,
            -((t2 * t3 + (t1 - 2.0 * a) * t2) / (a * b)) / 3.0,
        ),
        (
            (t2 - b) / b,
            ((3.0 * t3 - t1 - 2.0 * a) / a) / 4.0,
            -((2.0 * t2 * t3 + (2.0 * t1 - 4.0 * a) * t2) / (a * b)) / 3.0,
        ),
        (
            (t2 - b) / b,
            (t3 - a) / a,
            -((t3 * t4 + (2.0 * t2 - 2.0 * b) * t3 + (t1 - 2.0 * a) * t2) / (a * b)) / 6.0,
        ),
        (
            -((t4 - 3.0 * t2 + 2.0 * b) / b) / 4.0,
            (t3 - a) / a,
            -((2.0 * t3 * t4 + (2.0 * t2 - 4.0 * b) * t3) / (a * b)) / 3.0,
        ),
        (
            -((t4 - t2) / b) / 2.0,
            (t3 - a) / a,
            -((t3 * t4 + (t2 - 2.0 * b) * t3) / (a * b)) / 3.0,
        ),
        (
            -((3.0 * t4 - t2 - 2.0 * b) / b) / 4.0,
            (t3 - a) / a,
            -((2.0 * t3 * t4 + (2.0 * t2 - 4.0 * b) * t3) / (a * b)) / 3.0,
        ),
        (
            -(t4 - b) / b,
            (t3 - a) / a,
            -((((-2.0 * a) + t1 + 2.0 * t3) * t4 + (t2 - 2.0 * b) * t3) / (a * b)) / 6.0,
        ),
        (
            -(t4 - b) / b,
            ((3.0 * t3 - t1 - 2.0 * a) / a) / 4.0,
            -(((2.0 * t3 + 2.0 * t1 - 4.0 * a) * t4) / (a * b)) / 3.0,
        ),
        (
            -(t4 - b) / b,
            ((t3 - t1) / a) / 2.0,
            -(((t3 + t1 - 2.0 * a) * t4) / (a * b)) / 3.0,
        ),
        (
            -(t4 - b) / b,
            ((t3 - 3.0 * t1 + 2.0 * a) / a) / 4.0,
            -(((2.0 * t3 + 2.0 * t1 - 4.0 * a) * t4) / (a * b)) / 3.0,
        ),
    ];
    along()
        .into_iter()
        .flat_map(|xi| {
            let points = section.iter();
            points.map(move |&(eta, zeta, weight)| ([xi, eta, zeta], weight))
        })
        .collect()
}

/// Integration-point tensors extrapolated to the 20 nodes (extrapolate.f, beamextscheme.f);
/// the middle nodes take the mean of the corners at the ends of their edges.
pub(super) fn extrapolate(section: SectionPoints, at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    let mut nodal = match section {
        SectionPoints::Solid => c3d8::extrapolate(&at_points[..8]),
        SectionPoints::Pipe { inner_ratio } => {
            c3d8::extrapolate(&pipe_to_c3d20r(pipe_radius(inner_ratio), at_points))
        }
        SectionPoints::Box { a, b, walls } => box_to_corners(a, b, walls, at_points),
    };
    push_midside_means(&mut nodal, ElementType::C3D20R.spec().midside_edges);
    nodal
}

/// The values at the points of C3D20R: at each place along the beam, the mean of the points
/// on the diagonals plus their differences from it, scaled from the circle of the points to
/// the radius of those of C3D20R.
fn pipe_to_c3d20r(radius: f64, at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    let scale = (2.0f64 / 3.0).sqrt() / radius;
    // The diagonal points, 1-based within the 8 at a place along the beam, in the order of
    // those of C3D20R there.
    const DIAGONALS: [usize; 4] = [6, 8, 4, 2];
    let mut values = vec![[0.0; 6]; 8];
    for (at, half) in at_points.chunks(8).take(2).enumerate() {
        let mean: [f64; 6] =
            std::array::from_fn(|k| DIAGONALS.iter().map(|&j| half[j - 1][k]).sum::<f64>() / 4.0);
        for (place, &j) in DIAGONALS.iter().enumerate() {
            values[2 * place + at] =
                std::array::from_fn(|k| mean[k] + (half[j - 1][k] - mean[k]) * scale);
        }
    }
    values
}

/// The corner nodes from the corner points of the walls, by the trilinear interpolation
/// between those points, carried on to the nodes.
fn box_to_corners(
    a: f64,
    b: f64,
    [t1, t2, t3, t4]: [f64; 4],
    at_points: &[[f64; 6]],
) -> Vec<[f64; 6]> {
    // The corner points, 1-based, at the corners of a hexahedron.
    const CORNERS: [usize; 8] = [9, 25, 29, 13, 5, 21, 17, 1];
    let xi = 3f64.sqrt();
    let eta = |sign: f64| -(t4 - t2 + sign * 2.0 * b) / (-2.0 * b + t2 + t4);
    let zeta = |sign: f64| (t3 - t1 + sign * 2.0 * a) / (-2.0 * a + t1 + t3);
    let nodes = [
        [-xi, eta(-1.0), zeta(1.0)],
        [xi, eta(-1.0), zeta(1.0)],
        [xi, eta(1.0), zeta(1.0)],
        [-xi, eta(1.0), zeta(1.0)],
        [-xi, eta(-1.0), zeta(-1.0)],
        [xi, eta(-1.0), zeta(-1.0)],
        [xi, eta(1.0), zeta(-1.0)],
        [-xi, eta(1.0), zeta(-1.0)],
    ];
    nodes
        .iter()
        .map(|&node| {
            let weights = Hex8.values(node);
            std::array::from_fn(|k| {
                let terms = weights.iter().zip(CORNERS);
                terms.map(|(w, j)| w * at_points[j - 1][k]).sum()
            })
        })
        .collect()
}
