use super::logarithmic::{Stretch, product};
use super::symmetrized;
use super::umat::{SampleUmat, UmatInput};
use super::{LawFailure, LawInput, MaterialLaw, MaterialResponse};

type Matrix = [[f64; 3]; 3];

/// The user material ABAQUSNL (ccx umat_abaqusnl.f): ccx's interface for an Abaqus-style
/// routine at finite strain. The routine gets the corotational logarithmic strain at the
/// start of the increment and its increment, the corotational Cauchy stress at the start and
/// the rotation increment; the corotational Cauchy stress it returns is pulled back to the
/// second Piola-Kirchhoff stress. The routine is ccx's sample umat.f, which makes this the
/// Hencky-type law `S = J U^-1 (D : ln U) U^-1`.
///
/// As in ccx the strain is taken as a Green-Lagrange strain whatever the kinematics, and the
/// tangent is not the derivative of the stress: it is the symmetric part of the derivative
/// times `det F` (umat_abaqusnl.f multiplies by `vj` on top of the `J` of the pull-back).
///
/// ccx rotates strain, stress and tangent into an `*ORIENTATION` and back; that is left out,
/// since it changes nothing for the isotropic sample routine.
pub struct AbaqusNl {
    umat: SampleUmat,
}

impl AbaqusNl {
    pub fn new(constants: &[f64]) -> Result<Self, String> {
        Ok(AbaqusNl {
            umat: SampleUmat::new(constants)?,
        })
    }
}

impl MaterialLaw for AbaqusNl {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let committed = &input.committed;
        let start = Stretch::of(&committed.strain)?;
        let end = Stretch::of(&input.strain)?;
        let start_expansion = expansion(&committed.deformation_gradient, &committed.strain);
        let end_expansion = expansion(&input.deformation_gradient, &input.strain);

        let strain = start.logarithmic_strain();
        let eln = end.logarithmic_strain();
        let start_factor = start_expansion.powi(2) / determinant(&committed.deformation_gradient);
        let output = self.umat.call(&UmatInput {
            stress: start
                .push_forward(&committed.stress)
                .map(|stress| stress * start_factor),
            strain,
            strain_increment: std::array::from_fn(|i| eln[i] - strain[i]),
            rotation_increment: rotation_increment(
                &product(&committed.deformation_gradient, &start.inverse()),
                &product(&input.deformation_gradient, &end.inverse()),
                start_expansion / end_expansion,
            ),
        });

        let vj = determinant(&input.deformation_gradient);
        let tangent = end.tangent(&output.stress, &symmetrized(&output.ddsdde));
        Ok(MaterialResponse {
            stress: end.second_piola_kirchhoff(&output.stress),
            tangent: tangent.map(|row| row.map(|term| vj * term)),
        })
    }
}

/// The isotropic thermal stretch ccx reads off the difference between the deformation
/// gradient and the mechanical strain: `C_total = expansion^2 C_mechanical`, averaged over the
/// diagonal. 1 without thermal strain under NLGEOM.
fn expansion(deformation_gradient: &Matrix, strain: &[f64; 6]) -> f64 {
    let f = deformation_gradient;
    let ratios: f64 = (0..3)
        .map(|i| (0..3).map(|k| f[k][i] * f[k][i]).sum::<f64>() / (2.0 * strain[i] + 1.0))
        .sum();
    (ratios / 3.0).sqrt()
}

/// `drot = R R0^T` times the ratio of the thermal stretches, from the rotations with the
/// thermal stretch still in them (`F U^-1` of the mechanical `U`).
fn rotation_increment(start: &Matrix, end: &Matrix, expansion_ratio: f64) -> Matrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (0..3).map(|k| end[i][k] * start[j][k]).sum::<f64>() * expansion_ratio
        })
    })
}

fn determinant(a: &Matrix) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{assert_is_the_derivative, input_at, stress_derivative};
    use crate::material::{Committed, ElasticityMatrix, Kinematics};

    fn steel() -> AbaqusNl {
        AbaqusNl::new(&[210_000.0, 0.3]).unwrap()
    }

    /// Lame constants of E = 210000, nu = 0.3.
    const LAMBDA: f64 = 121_153.846_153_846_15;
    const MU: f64 = 80_769.230_769_230_77;

    /// The Green-Lagrange strain of the stretches along the global axes.
    fn strain_of(stretches: [f64; 3]) -> [f64; 6] {
        let [xx, yy, zz] = stretches.map(|stretch| (stretch * stretch - 1.0) / 2.0);
        [xx, yy, zz, 0.0, 0.0, 0.0]
    }

    /// A point whose last converged increment ended at another strain.
    fn after_an_increment(strain: [f64; 6]) -> LawInput<'static> {
        let start = input_at([0.02, 0.01, -0.02, 0.03, 0.0, -0.01], Kinematics::Large);
        LawInput {
            committed: Committed {
                strain: start.strain,
                stress: [700.0, 300.0, -100.0, 800.0, 0.0, -250.0],
                deformation_gradient: start.deformation_gradient,
                state: &[],
            },
            ..input_at(strain, Kinematics::Large)
        }
    }

    #[test]
    fn the_stress_is_hookes_law_of_the_logarithmic_strain_pulled_back() {
        let stretches = [1.2_f64, 0.9, 1.5];
        let logarithmic = stretches.map(f64::ln);
        let trace: f64 = logarithmic.iter().sum();
        let jacobian: f64 = stretches.iter().product();
        let expected: [f64; 3] = std::array::from_fn(|i| {
            let cauchy = LAMBDA * trace + 2.0 * MU * logarithmic[i];
            jacobian * cauchy / (stretches[i] * stretches[i])
        });
        let response = steel()
            .evaluate(&after_an_increment(strain_of(stretches)), &mut [])
            .unwrap();
        for (actual, expected) in response.stress.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-8, "{:?}", response.stress);
        }
        assert!(response.stress[3..].iter().all(|shear| shear.abs() < 1e-8));
    }

    /// ccx's tangent of this law is not the derivative of the stress, so the plain check of
    /// `tangent_check` does not apply: the pull-back of a stress that has no potential in `E`
    /// has an unsymmetric derivative, of which ccx keeps the symmetric part, and ccx multiplies
    /// it by `det F`.
    #[test]
    fn the_tangent_is_the_symmetric_part_of_the_stress_derivative_times_the_volume_ratio() {
        for strain in [
            [0.03, -0.01, 0.02, 0.015, -0.02, 0.01],
            [0.3, -0.1, 0.2, 0.15, -0.2, 0.1],
            // two equal stretches, and all three
            strain_of([1.1, 1.1, 0.95]),
            [0.0; 6],
        ] {
            let input = after_an_increment(strain);
            let tangent = steel().evaluate(&input, &mut []).unwrap().tangent;
            let derivative = stress_derivative(&steel(), &input);
            let volume_ratio = determinant(&input.deformation_gradient);
            let expected: ElasticityMatrix = std::array::from_fn(|r| {
                std::array::from_fn(|c| volume_ratio * (derivative[r][c] + derivative[c][r]) / 2.0)
            });
            assert_is_the_derivative(&tangent, &expected, 1e-6);
        }
    }

    #[test]
    fn the_stress_derivative_is_not_symmetric_so_the_tangent_cannot_be_it() {
        let input = after_an_increment([0.3, -0.1, 0.2, 0.15, -0.2, 0.1]);
        let derivative = stress_derivative(&steel(), &input);
        let asymmetry = (derivative[0][1] - derivative[1][0]).abs();
        assert!(asymmetry > 1e-3 * derivative[0][0].abs(), "{asymmetry}");
    }

    #[test]
    fn a_rotation_of_the_deformed_point_does_not_change_the_stress() {
        let input = after_an_increment([0.3, -0.1, 0.2, 0.15, -0.2, 0.1]);
        let quarter_turn = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let turned = LawInput {
            deformation_gradient: product(&quarter_turn, &input.deformation_gradient),
            ..input
        };
        let stress = steel().evaluate(&input, &mut []).unwrap().stress;
        let turned_stress = steel().evaluate(&turned, &mut []).unwrap().stress;
        assert_eq!(stress, turned_stress);
    }

    #[test]
    fn the_rotation_increment_is_the_rotation_between_start_and_end() {
        let quarter_turn = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let start = Stretch::of(&input_at([0.0; 6], Kinematics::Large).strain).unwrap();
        let identity = start.right();
        let drot = rotation_increment(&identity, &quarter_turn, 1.0);
        assert_eq!(drot, quarter_turn);
    }

    #[test]
    fn a_strain_no_deformation_gives_stops_the_run() {
        let failure = steel()
            .evaluate(
                &input_at([-0.6, 0.0, 0.0, 0.0, 0.0, 0.0], Kinematics::Small),
                &mut [],
            )
            .unwrap_err();
        assert!(matches!(failure, LawFailure::Stop(_)), "{failure:?}");
    }
}
