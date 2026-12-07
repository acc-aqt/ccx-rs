//! The finite-difference check of a law's tangent against its stress at one integration
//! point, for the laws whose ccx tangent is the exact derivative.

use super::law::IDENTITY;
use super::{Committed, ElasticityMatrix, Kinematics, LawInput, MaterialLaw, Response, Time};

/// Voigt index pairs in component order xx, yy, zz, xy, xz, yz.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The input of an undeformed-until-now point strained to `strain` (engineering shear), with
/// a deformation gradient that gives this strain, at time zero and without an orientation.
/// Change the other fields as the law under test needs.
pub fn input_at(strain: [f64; 6], kinematics: Kinematics) -> LawInput<'static> {
    LawInput {
        strain,
        deformation_gradient: deformation_gradient(&strain, kinematics),
        committed: Committed::VIRGIN,
        time: Time::default(),
        orientation: None,
        kinematics,
        response: Response::Full,
        creep: false,
    }
}

/// A deformation gradient with the strain `strain`: `I + strain` for the linear strain; for
/// the Green-Lagrange strain the upper triangular `F` with `F^T F = I + 2 E` (the Cholesky
/// factor, which differs from any other such `F` by a rotation).
fn deformation_gradient(strain: &[f64; 6], kinematics: Kinematics) -> [[f64; 3]; 3] {
    let mut tensor = [[0.0; 3]; 3];
    for (value, &(i, j)) in strain.iter().zip(&PAIRS) {
        tensor[i][j] = if i == j { *value } else { value / 2.0 };
        tensor[j][i] = tensor[i][j];
    }
    let mut c = IDENTITY;
    let factor = match kinematics {
        Kinematics::Small => 1.0,
        Kinematics::Large => 2.0,
    };
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] += factor * tensor[i][j];
        }
    }
    if kinematics == Kinematics::Small {
        return c;
    }
    let mut f = [[0.0; 3]; 3];
    for j in 0..3 {
        for i in 0..=j {
            let sum: f64 = (0..i).map(|k| f[k][i] * f[k][j]).sum();
            f[i][j] = if i == j {
                (c[j][j] - sum).sqrt()
            } else {
                (c[i][j] - sum) / f[i][i]
            };
        }
    }
    f
}

/// Asserts that the tangent `law` returns at `input` is the derivative of its stress with
/// respect to the strain ([`stress_derivative`]), within `tolerance` times the largest tangent
/// component.
pub fn assert_tangent_is_the_stress_derivative(
    law: &dyn MaterialLaw,
    input: &LawInput<'_>,
    tolerance: f64,
) {
    let mut state = input.committed.state.to_vec();
    let tangent = law
        .evaluate(input, &mut state)
        .expect("the law gives a response")
        .tangent;
    assert_is_the_derivative(&tangent, &stress_derivative(law, input), tolerance);
}

/// Asserts that `tangent` is `derivative` within `tolerance` times the largest tangent
/// component.
pub fn assert_is_the_derivative(
    tangent: &ElasticityMatrix,
    derivative: &ElasticityMatrix,
    tolerance: f64,
) {
    let scale = tangent
        .iter()
        .flatten()
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    for row in 0..6 {
        for column in 0..6 {
            assert!(
                (derivative[row][column] - tangent[row][column]).abs() <= tolerance * scale,
                "[{row}][{column}]: tangent {}, finite difference {}",
                tangent[row][column],
                derivative[row][column]
            );
        }
    }
}

/// The derivative of the stress of `law` at `input` with respect to the strain, by central
/// differences on the six strain components, the deformation gradient following the strain.
/// Every evaluation starts from the committed state of `input`.
pub fn stress_derivative(law: &dyn MaterialLaw, input: &LawInput<'_>) -> ElasticityMatrix {
    let stress_at = |strain: [f64; 6]| {
        let perturbed = LawInput {
            strain,
            deformation_gradient: deformation_gradient(&strain, input.kinematics),
            ..*input
        };
        let mut state = input.committed.state.to_vec();
        law.evaluate(&perturbed, &mut state)
            .expect("the law gives a response")
            .stress
    };
    let h = 1e-6;
    let mut derivative = [[0.0; 6]; 6];
    for column in 0..6 {
        let mut plus = input.strain;
        let mut minus = input.strain;
        plus[column] += h;
        minus[column] -= h;
        let (s_plus, s_minus) = (stress_at(plus), stress_at(minus));
        for row in 0..6 {
            derivative[row][column] = (s_plus[row] - s_minus[row]) / (2.0 * h);
        }
    }
    derivative
}

/// Asserts that every value of `actual` is within `tolerance` of the one of `expected`.
pub fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
    assert_eq!(actual.len(), expected.len());
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert!(
            (a - e).abs() <= tolerance,
            "[{i}]: {a}, expected {e}\n{actual:?}\n{expected:?}"
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_deformation_gradient_of_a_green_lagrange_strain_has_that_strain() {
        let strain = [0.05, -0.02, 0.03, 0.04, -0.01, 0.02];
        let f = deformation_gradient(&strain, Kinematics::Large);
        for (expected, (k, l)) in strain.into_iter().zip(PAIRS) {
            let c: f64 = (0..3).map(|i| f[i][k] * f[i][l]).sum();
            let actual = if k == l { 0.5 * (c - 1.0) } else { c };
            assert!((actual - expected).abs() < 1e-15, "{k}{l}: {actual}");
        }
    }
}
