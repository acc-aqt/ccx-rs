//! ccx's stress error estimator (errorestimator.f), written to the `.frd` ERROR block
//! whenever `*EL FILE` requests S or ERR (and NOE does not switch it off again).
//!
//! Per element, the spread of the dominant principal stress over the integration points,
//! relative to its largest magnitude, is taken to the element's vertex nodes (maximum over
//! elements) and converted into a stress error in percent by a per-element-type heuristic.

use crate::analysis::StepResult;
use crate::elements::{ErrorHeuristic, points_for_nodes};
use crate::expansion::take_mean_over_thickness;
use crate::model::{Element, Model};

/// Estimated stress error in percent, indexed by node id (zero for unused nodes). Midside
/// nodes get the mean of their edge corners, element by element (later elements win), and the
/// original nodes of structural elements the mean over the thickness, unless the output shows
/// the expanded nodes. Composite shells have none.
pub fn stress_error(model: &Model, result: &StepResult) -> Vec<f64> {
    let mut relative_spread = vec![0.0_f64; model.nodes.len()];
    let is_composite = |element: &Element| !model.composite_layers(element.id).is_empty();
    for (element, points) in model.elements.iter().zip(&result.integration_points) {
        if is_composite(element) {
            continue;
        }
        let points = points_for_nodes(element.kind, points);
        let spread = principal_stress_spread(points.iter().map(|p| p.stress));
        for &node in &element.nodes[..element.kind.spec().vertices] {
            relative_spread[node] = relative_spread[node].max(spread);
        }
    }
    let mut error = vec![[0.0_f64]; model.nodes.len()];
    for (index, element) in model.elements.iter().enumerate() {
        if is_composite(element) {
            continue;
        }
        let spec = element.kind.spec();
        let heuristic = match model.structural_elements.get(&index) {
            Some(structural) => structural.spec.error_heuristic(),
            None => spec.error_heuristic,
        };
        for &node in &element.nodes[..spec.vertices] {
            let estimate = heuristic.percent(relative_spread[node]);
            error[node] = [error[node][0].max(estimate)];
        }
    }
    for element in model.elements.iter().filter(|e| !is_composite(e)) {
        let spec = element.kind.spec();
        for (offset, [a, b]) in spec.midside_edges.iter().enumerate() {
            let midside = element.nodes[spec.vertices + offset];
            let [corner_a, corner_b] = [a, b].map(|&corner| error[element.nodes[corner]][0]);
            error[midside] = [0.5 * (corner_a + corner_b)];
        }
    }
    if !model.expanded_output {
        take_mean_over_thickness(model, &mut error);
    }
    error.into_iter().flatten().collect()
}

impl ErrorHeuristic {
    /// The stress error (%) of the relative spread.
    fn percent(&self, spread: f64) -> f64 {
        match *self {
            ErrorHeuristic::None => 0.0,
            ErrorHeuristic::Linear(slope) => slope * spread,
            ErrorHeuristic::Bilinear {
                knee,
                low_slope,
                high_slope,
                high_offset,
            } => {
                if spread <= knee {
                    low_slope * spread
                } else {
                    high_slope * spread - high_offset
                }
            }
        }
    }
}

/// Relative spread over the integration points of the principal stress that is largest
/// in magnitude (the maximum or the minimum one).
fn principal_stress_spread(stresses: impl Iterator<Item = [f64; 6]>) -> f64 {
    let (mut min1, mut max1) = (1e30_f64, -1e30_f64);
    let (mut min3, mut max3) = (1e30_f64, -1e30_f64);
    for stress in stresses {
        let [smallest, _, largest] = principal_values(stress);
        min1 = min1.min(smallest);
        max1 = max1.max(smallest);
        min3 = min3.min(largest);
        max3 = max3.max(largest);
    }
    let (min, max) = if max3 >= -min1 {
        (min3, max3)
    } else {
        (min1, max1)
    };
    let magnitude = max.abs().max(min.abs());
    if magnitude < 1e-30 {
        0.0
    } else {
        (max - min) / magnitude
    }
}

/// Eigenvalues of the symmetric stress tensor (xx, yy, zz, xy, xz, yz), ascending, by
/// ccx calceigenvalues.f (Simo & Hughes, including its absolute thresholds).
fn principal_values([xx, yy, zz, xy, xz, yz]: [f64; 6]) -> [f64; 3] {
    let v1 = xx + yy + zz;
    let v2 = yy * zz + xx * zz + xx * yy - (yz * yz + xz * xz + xy * xy);
    let v3 = xx * (yy * zz - yz * yz) - xy * (xy * zz - xz * yz) + xz * (xy * yz - xz * yy);
    let bb = v2 - v1 * v1 / 3.0;
    let cc = -2.0 * v1.powi(3) / 27.0 + v1 * v2 / 3.0 - v3;
    let mut values = if bb.abs() <= 1e-10 {
        let value = if cc.abs() > 1e-10 {
            -cc.powf(1.0 / 3.0)
        } else {
            0.0
        };
        [value; 3]
    } else {
        let cm = 2.0 * (-bb / 3.0).sqrt();
        let cn = (3.0 * cc / (cm * bb)).clamp(-1.0, 1.0);
        let tt = (1.0 - cn * cn).sqrt().atan2(cn) / 3.0;
        let pi = std::f64::consts::PI;
        [
            cm * tt.cos(),
            cm * (tt + 2.0 * pi / 3.0).cos(),
            cm * (tt + 4.0 * pi / 3.0).cos(),
        ]
    };
    for value in &mut values {
        *value += v1 / 3.0;
    }
    values.sort_by(f64::total_cmp);
    values
}
