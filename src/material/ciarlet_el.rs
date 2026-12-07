use super::law::IDENTITY;
use super::linear_elastic::times;
use super::{
    ElasticityMatrix, LawFailure, LawInput, MaterialLaw, MaterialResponse, PAIRS, Response,
};

/// The user material CIARLET_EL (ccx umat_ciarlet_el.f): the compressible hyperelastic law of
/// Ciarlet from the constants E, nu, with `C = I + 2 E` of the strain it is handed:
/// `S = lambda/2 (det C - 1) C^-1 + mu (I - C^-1)`. It has no state and no directions. The
/// tangent is the exact derivative of the stress.
pub struct CiarletEl {
    lambda: f64,
    mu: f64,
}

impl CiarletEl {
    pub fn new(constants: &[f64]) -> Result<Self, String> {
        let &[youngs_modulus, poissons_ratio, ..] = constants else {
            return Err("CIARLET_EL needs the two constants E, nu".to_string());
        };
        let mu = youngs_modulus / (1.0 + poissons_ratio);
        Ok(CiarletEl {
            lambda: mu * poissons_ratio / (1.0 - 2.0 * poissons_ratio),
            mu: mu / 2.0,
        })
    }

    fn response_at(&self, c: &[[f64; 3]; 3]) -> MaterialResponse {
        let (inverse, det) = inverse_and_determinant(c);
        let pressure_like = 0.5 * self.lambda * (det - 1.0);
        let stress = PAIRS.map(|(i, j)| {
            pressure_like * inverse[i][j] + self.mu * (IDENTITY[i][j] - inverse[i][j])
        });
        let volumetric = self.lambda * det;
        let isochoric = 2.0 * self.mu - self.lambda * (det - 1.0);
        let tangent = PAIRS.map(|(i, j)| {
            PAIRS.map(|(k, l)| {
                volumetric * inverse[i][j] * inverse[k][l]
                    + 0.5
                        * isochoric
                        * (inverse[i][k] * inverse[l][j] + inverse[i][l] * inverse[k][j])
            })
        });
        MaterialResponse { stress, tangent }
    }
}

impl MaterialLaw for CiarletEl {
    /// In the linear first iteration (ccx resultsmech.f) the tangent is the one at the start
    /// of the increment and the stress is that tangent times the strain of the displacement
    /// change, which is the strain the point is handed there.
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        if input.response == Response::Elastic {
            let f = &input.committed.deformation_gradient;
            let c = std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..3).map(|k| f[k][i] * f[k][j]).sum())
            });
            let tangent: ElasticityMatrix = self.response_at(&c).tangent;
            return Ok(MaterialResponse {
                stress: times(&tangent, &input.strain),
                tangent,
            });
        }
        let mut c = IDENTITY;
        for (value, &(i, j)) in input.strain.iter().zip(&PAIRS) {
            c[i][j] += if i == j { 2.0 * value } else { *value };
            c[j][i] = c[i][j];
        }
        Ok(self.response_at(&c))
    }
}

/// The inverse and the determinant of `a`; a zero inverse if the determinant is at most
/// 1e-10 in size, as ccx's `M33INV_DET`, whose flag the routine does not look at.
fn inverse_and_determinant(a: &[[f64; 3]; 3]) -> ([[f64; 3]; 3], f64) {
    let cofactor = |r: usize, c: usize| {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (c1, c2) = ((c + 1) % 3, (c + 2) % 3);
        a[r1][c1] * a[r2][c2] - a[r1][c2] * a[r2][c1]
    };
    let det: f64 = (0..3).map(|c| a[0][c] * cofactor(0, c)).sum();
    if det.abs() <= 1e-10 {
        return ([[0.0; 3]; 3], det);
    }
    let inverse = std::array::from_fn(|i| std::array::from_fn(|j| cofactor(j, i) / det));
    (inverse, det)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::Kinematics;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};

    /// Lame constants of E = 210000, nu = 0.3.
    const LAMBDA: f64 = 121_153.846_153_846_15;
    const MU: f64 = 80_769.230_769_230_77;

    fn steel() -> CiarletEl {
        CiarletEl::new(&[210_000.0, 0.3]).unwrap()
    }

    fn assert_close(actual: &[f64; 6], expected: &[f64; 6], tolerance: f64) {
        for (a, e) in actual.iter().zip(expected) {
            assert!(
                (a - e).abs() < tolerance,
                "{actual:?}, expected {expected:?}"
            );
        }
    }

    #[test]
    fn a_uniaxial_stretch_gives_the_stress_of_ciarlets_law() {
        // Stretch 1.1 along x: C = diag(1.21, 1, 1), det C = 1.21.
        let input = input_at([0.105, 0.0, 0.0, 0.0, 0.0, 0.0], Kinematics::Large);
        let response = steel().evaluate(&input, &mut []).unwrap();
        let lateral = 0.5 * LAMBDA * 0.21;
        let expected = [
            (0.5 * LAMBDA * 0.21 + MU * 0.21) / 1.21,
            lateral,
            lateral,
            0.0,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-8);
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_stress() {
        let strain = [0.03, -0.01, 0.02, 0.015, -0.02, 0.01];
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let input = input_at(strain, kinematics);
            assert_tangent_is_the_stress_derivative(&steel(), &input, 1e-8);
        }
    }

    #[test]
    fn the_linear_first_iteration_is_hookes_law_of_the_strain_from_the_undeformed_point() {
        let input = LawInput {
            response: Response::Elastic,
            ..input_at([0.1, 0.0, 0.0, 0.02, 0.0, 0.0], Kinematics::Small)
        };
        let response = steel().evaluate(&input, &mut []).unwrap();
        let expected = [
            (LAMBDA + 2.0 * MU) * 0.1,
            LAMBDA * 0.1,
            LAMBDA * 0.1,
            MU * 0.02,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-8);
    }

    #[test]
    fn fewer_than_two_constants_do_not_fit_the_law() {
        let message = CiarletEl::new(&[210_000.0]).err();
        assert_eq!(
            message.as_deref(),
            Some("CIARLET_EL needs the two constants E, nu")
        );
    }

    #[test]
    fn a_singular_cauchy_green_tensor_has_the_zero_inverse_of_ccx() {
        // E = -I/2 gives C = 0: only the mu I term of the stress is left.
        let input = input_at([-0.5, -0.5, -0.5, 0.0, 0.0, 0.0], Kinematics::Small);
        let response = steel().evaluate(&input, &mut []).unwrap();
        assert_close(&response.stress, &[MU, MU, MU, 0.0, 0.0, 0.0], 1e-9);
    }
}
