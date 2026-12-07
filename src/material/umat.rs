//! The Abaqus-style material law behind the user materials ABAQUS and ABAQUSNL: ccx's sample
//! `umat.f`. No other can be supplied.

use super::linear_elastic::times;
use super::{ElasticityMatrix, isotropic};
use crate::model::IsotropicElastic;

/// What an Abaqus-style law receives, as far as ccx's interfaces (umat_abaqus.f,
/// umat_abaqusnl.f) convert it from ccx's own measures. 6-vectors are xx, yy, zz, xy, xz, yz
/// with engineering shear strain.
#[derive(Debug, Clone, Copy)]
#[expect(
    dead_code,
    reason = "the sample law reads the strains only. The stress and the rotation increment \
              are converted all the same and stay: the conversions are what a law supplied \
              from outside will need (spec #123, story 29)"
)]
pub struct UmatInput {
    /// Stress at the start of the increment (Abaqus `STRESS` on entry).
    pub stress: [f64; 6],
    /// Strain at the start of the increment (Abaqus `STRAN`).
    pub strain: [f64; 6],
    /// Strain increment (Abaqus `DSTRAN`).
    pub strain_increment: [f64; 6],
    /// Rotation increment (Abaqus `DROT`).
    pub rotation_increment: [[f64; 3]; 3],
}

/// What an Abaqus-style routine returns: the stress at the end of the increment and its
/// Jacobian `ddsdde`.
#[derive(Debug, Clone, Copy)]
pub struct UmatOutput {
    pub stress: [f64; 6],
    pub ddsdde: ElasticityMatrix,
}

/// ccx's sample umat.f: isotropic linear elasticity of the strain at the end of the increment,
/// from the two constants E, nu.
pub struct SampleUmat {
    ddsdde: ElasticityMatrix,
}

impl SampleUmat {
    pub fn new(props: &[f64]) -> Result<Self, String> {
        let &[youngs_modulus, poissons_ratio, ..] = props else {
            return Err("ccx's sample routine umat.f needs the two constants E, nu".to_string());
        };
        Ok(SampleUmat {
            ddsdde: isotropic(IsotropicElastic {
                youngs_modulus,
                poissons_ratio,
            }),
        })
    }

    pub fn call(&self, input: &UmatInput) -> UmatOutput {
        let strain = std::array::from_fn(|i| input.strain[i] + input.strain_increment[i]);
        UmatOutput {
            stress: times(&self.ddsdde, &strain),
            ddsdde: self.ddsdde,
        }
    }
}
