//! The Abaqus-style material routine behind the user materials ABAQUS and ABAQUSNL: ccx's
//! sample `umat.f`. No other routine can be supplied.

use super::linear_elastic::times;
use super::{ElasticityMatrix, isotropic};
use crate::model::IsotropicElastic;

/// What an Abaqus-style routine receives, as far as ccx's interfaces (umat_abaqus.f,
/// umat_abaqusnl.f) convert it from ccx's own measures. 6-vectors are xx, yy, zz, xy, xz, yz
/// with engineering shear strain.
#[derive(Debug, Clone, Copy)]
#[expect(
    dead_code,
    reason = "the interfaces fill in every argument they convert; the sample routine reads the \
              strains only"
)]
pub struct UmatInput {
    /// Stress at the start of the increment (`stress` on entry).
    pub stress: [f64; 6],
    /// Strain at the start of the increment (`stran`).
    pub stran: [f64; 6],
    /// Strain increment (`dstran`).
    pub dstran: [f64; 6],
    /// Rotation increment (`drot`).
    pub drot: [[f64; 3]; 3],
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
        let strain = std::array::from_fn(|i| input.stran[i] + input.dstran[i]);
        UmatOutput {
            stress: times(&self.ddsdde, &strain),
            ddsdde: self.ddsdde,
        }
    }
}

/// The symmetric part of `ddsdde`, which is what ccx keeps of it (its `stiff` has 21 terms).
pub fn symmetrized(ddsdde: &ElasticityMatrix) -> ElasticityMatrix {
    std::array::from_fn(|r| std::array::from_fn(|c| (ddsdde[r][c] + ddsdde[c][r]) / 2.0))
}
