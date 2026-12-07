use super::{
    Axes, ElasticityMatrix, LawFailure, LawInput, MaterialLaw, MaterialResponse, elasticity,
    rotate_to_global,
};
use crate::model::Elastic;

/// Linear elasticity (`*ELASTIC`, ccx linel.f): `stress = D · strain` with `D` in global axes.
/// With the Green-Lagrange strain under NLGEOM this is the St. Venant-Kirchhoff material and
/// the stress is the second Piola-Kirchhoff stress.
pub struct LinearElastic {
    pub d: ElasticityMatrix,
    /// ccx `stiff(1)`, which linel.f leaves as the first stored constant: E for an isotropic
    /// material, else D1111 in global axes.
    pub hourglass_modulus: f64,
}

impl LinearElastic {
    /// `elastic` with its material axes along `orientation` (global axes if `None`). The
    /// constants do not change, so `D` is rotated once here and not at every point.
    pub fn of(elastic: &Elastic, orientation: Option<&Axes>) -> Self {
        let local = elasticity(elastic);
        let d = match orientation {
            Some(axes) => rotate_to_global(&local, axes),
            None => local,
        };
        let hourglass_modulus = match elastic {
            Elastic::Isotropic(isotropic) => isotropic.youngs_modulus,
            Elastic::Orthotropic(_) | Elastic::Anisotropic(_) => d[0][0],
        };
        LinearElastic {
            d,
            hourglass_modulus,
        }
    }
}

impl MaterialLaw for LinearElastic {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        Ok(MaterialResponse {
            stress: times(&self.d, &input.strain),
            tangent: self.d,
        })
    }

    fn hourglass_modulus(&self, _tangent: &ElasticityMatrix) -> f64 {
        self.hourglass_modulus
    }
}

/// `d · strain`.
pub(super) fn times(d: &ElasticityMatrix, strain: &[f64; 6]) -> [f64; 6] {
    d.map(|row| row.iter().zip(strain).map(|(a, b)| a * b).sum())
}
