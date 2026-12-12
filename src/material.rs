//! Material laws (one module per law, behind the interface of `law`) and the elasticity and
//! orientation helpers they share.

mod abaqus;
mod abaqus_nl;
mod ciarlet_el;
mod deformation_plasticity;
mod law;
mod lin_iso_el;
mod linear_elastic;
mod logarithmic;
pub mod logarithmic_total;
mod lu;
mod mohr_coulomb;
mod one_sided;
mod orthotropic_plastic;
mod plastic;
mod rubber;
mod single_crystal;
#[cfg(test)]
pub mod tangent_check;
mod umat;
mod undo_nlgeom;
pub mod user;

use deformation_plasticity::DeformationPlasticity;
pub use law::{
    Committed, Kinematics, LawFailure, LawInput, MaterialLaw, MaterialResponse, Response, Time,
};
pub use linear_elastic::LinearElastic;
pub(crate) use logarithmic::eigen as symmetric_eigen;
use logarithmic_total::AtLogarithmicStrain;
use orthotropic_plastic::OrthotropicPlastic;

use crate::model::{
    AnisotropicConstants, Elastic, IsotropicElastic, LawDefinition, Material, Model,
    OrthotropicConstants,
};

/// 6x6 elasticity matrix, strain order xx, yy, zz, xy, xz, yz with engineering shear.
pub type ElasticityMatrix = [[f64; 6]; 6];

/// Rotation matrix whose columns are the material axes in global coordinates.
pub type Axes = [[f64; 3]; 3];

/// Voigt index pairs in component order xx, yy, zz, xy, xz, yz.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The law of `material` for an element with the material axes `orientation` (ccx
/// mechmodel.f: the dispatch on the material kind). The reader has checked that the material
/// has a law.
pub fn law_of(material: &Material, orientation: Option<&Axes>) -> Box<dyn MaterialLaw> {
    match material.law.as_ref().expect("validated law") {
        LawDefinition::Creep(creep) => Box::new(plastic::Plastic::with_creep(creep)),
        LawDefinition::DeformationPlasticity(constants) => {
            Box::new(AtLogarithmicStrain(DeformationPlasticity::new(*constants)))
        }
        LawDefinition::Elastic(elastic) => Box::new(LinearElastic::of(elastic, orientation)),
        LawDefinition::Hyperelastic(hyperelastic) => Box::new(*hyperelastic),
        LawDefinition::Hyperfoam(hyperfoam) => Box::new(*hyperfoam),
        LawDefinition::MohrCoulomb(mohr_coulomb) => {
            Box::new(mohr_coulomb::MohrCoulomb::new(mohr_coulomb))
        }
        LawDefinition::OrthotropicPlastic(plastic) => {
            Box::new(OrthotropicPlastic::of(plastic, orientation))
        }
        LawDefinition::Plastic(plastic) => Box::new(plastic::Plastic::new(plastic)),
        LawDefinition::User(user) => {
            user::law(&material.name, &user.constants).expect("validated user material")
        }
    }
}

/// The number of state variables ccx keeps and writes for every integration point of `model`
/// (ccx `nstate_`): the largest count over the laws and the `*DEPVAR` of all its materials,
/// used or not. ccx raises the count when it reads a card, so a law that a later card of its
/// material replaced counts as well.
pub fn state_variables(model: &Model) -> usize {
    model
        .materials
        .iter()
        .map(|material| {
            let replaced = material.replaced.iter().map(|law| {
                let before = Material {
                    law: Some(law.clone()),
                    ..material.clone()
                };
                law_of(&before, None).state_variables()
            });
            let law = material
                .law
                .as_ref()
                .map_or(0, |_| law_of(material, None).state_variables());
            replaced.fold(law.max(material.depvar.unwrap_or(0)), usize::max)
        })
        .max()
        .unwrap_or(0)
}

/// Checks that a user material whose law keeps state variables has a `*DEPVAR`.
pub fn check_depvar_given(material: &Material) -> Result<(), String> {
    let (Some(LawDefinition::User(_)), None) = (&material.law, material.depvar) else {
        return Ok(());
    };
    let needed = law_of(material, None).state_variables();
    if needed > 0 {
        return Err(format!(
            "the user material {} keeps {needed} state variables but its material has no \
             *DEPVAR",
            material.name
        ));
    }
    Ok(())
}

/// Checks that the `*DEPVAR` of a user material reserves the state variables its law keeps.
/// ccx does not check this and writes past the end of its state array.
pub fn check_depvar(material: &Material) -> Result<(), String> {
    let (Some(LawDefinition::User(_)), Some(depvar)) = (&material.law, material.depvar) else {
        return Ok(());
    };
    let needed = law_of(material, None).state_variables();
    if depvar < needed {
        return Err(format!(
            "*DEPVAR {depvar} is too small: the user material {} keeps {needed} state variables",
            material.name
        ));
    }
    Ok(())
}

/// Elasticity matrix in the material axes.
pub fn elasticity(elastic: &Elastic) -> ElasticityMatrix {
    match elastic {
        Elastic::Isotropic(iso) => isotropic(*iso),
        Elastic::Orthotropic(constants) => orthotropic(constants),
        Elastic::Anisotropic(constants) => anisotropic(constants),
    }
}

/// ccx linel.f, isotropic case.
pub fn isotropic(elastic: IsotropicElastic) -> ElasticityMatrix {
    let IsotropicElastic {
        youngs_modulus: e,
        poissons_ratio: nu,
    } = elastic;
    let lambda = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = e / (2.0 * (1.0 + nu));
    let mut d = [[0.0; 6]; 6];
    for i in 0..3 {
        d[i][..3].fill(lambda);
        d[i][i] = lambda + 2.0 * mu;
        d[i + 3][i + 3] = mu;
    }
    d
}

/// ccx linel.f, orthotropic case (kode=9).
pub fn orthotropic(c: &OrthotropicConstants) -> ElasticityMatrix {
    let mut d = [[0.0; 6]; 6];
    d[0][..3].copy_from_slice(&[c[0], c[1], c[3]]);
    d[1][..3].copy_from_slice(&[c[1], c[2], c[4]]);
    d[2][..3].copy_from_slice(&[c[3], c[4], c[5]]);
    d[3][3] = c[6];
    d[4][4] = c[7];
    d[5][5] = c[8];
    d
}

/// ccx anisotropic.f: the 21 tensor components to the symmetric Voigt matrix. With
/// engineering shear strain, D[xx][xy] = D1112 and D[xy][xy] = D1212.
pub fn anisotropic(c: &AnisotropicConstants) -> ElasticityMatrix {
    let upper = [
        [c[0], c[1], c[3], c[6], c[10], c[15]],
        [0.0, c[2], c[4], c[7], c[11], c[16]],
        [0.0, 0.0, c[5], c[8], c[12], c[17]],
        [0.0, 0.0, 0.0, c[9], c[13], c[18]],
        [0.0, 0.0, 0.0, 0.0, c[14], c[19]],
        [0.0, 0.0, 0.0, 0.0, 0.0, c[20]],
    ];
    std::array::from_fn(|r| std::array::from_fn(|s| upper[r.min(s)][r.max(s)]))
}

/// ccx elastics.f: `TYPE=ENGINEERING CONSTANTS` (E1, E2, E3, nu12, nu13, nu23, G12, G13,
/// G23) converted to the orthotropic stiffness constants.
pub fn engineering_constants(values: [f64; 9]) -> OrthotropicConstants {
    let [e1, e2, e3, nu12, nu13, nu23, g12, g13, g23] = values;
    let nu21 = nu12 * e2 / e1;
    let nu31 = nu13 * e3 / e1;
    let nu32 = nu23 * e3 / e2;
    let gamma = 1.0 / (1.0 - nu12 * nu21 - nu23 * nu32 - nu31 * nu13 - 2.0 * nu21 * nu32 * nu13);
    [
        e1 * (1.0 - nu23 * nu32) * gamma,
        e1 * (nu21 + nu31 * nu23) * gamma,
        e2 * (1.0 - nu13 * nu31) * gamma,
        e1 * (nu31 + nu21 * nu32) * gamma,
        e2 * (nu32 + nu12 * nu31) * gamma,
        e3 * (1.0 - nu12 * nu21) * gamma,
        g12,
        g13,
        g23,
    ]
}

/// Material-axes elasticity to global axes (ccx linel.f):
/// C_g[ijkl] = sum C[abcd] R_ia R_jb R_kc R_ld, written as D_g = Q D Q^T in Voigt form.
pub fn rotate_to_global(d: &ElasticityMatrix, axes: &Axes) -> ElasticityMatrix {
    let mut q = [[0.0; 6]; 6];
    for (row, &(i, j)) in q.iter_mut().zip(&PAIRS) {
        for (entry, &(a, b)) in row.iter_mut().zip(&PAIRS) {
            *entry = axes[i][a] * axes[j][b];
            if a != b {
                *entry += axes[i][b] * axes[j][a];
            }
        }
    }
    let mut global = [[0.0; 6]; 6];
    for (r, out_row) in global.iter_mut().enumerate() {
        for (c, out) in out_row.iter_mut().enumerate() {
            *out = (0..6)
                .flat_map(|p| (0..6).map(move |s| (p, s)))
                .map(|(p, s)| q[r][p] * d[p][s] * q[c][s])
                .sum();
        }
    }
    global
}

/// Global symmetric tensor (xx, yy, zz, xy, xz, yz; tensor shear) to the material axes:
/// T_local = R^T T R.
pub fn tensor_to_local(tensor: &[f64; 6], axes: &Axes) -> [f64; 6] {
    let mut full = [[0.0; 3]; 3];
    for (value, &(i, j)) in tensor.iter().zip(&PAIRS) {
        full[i][j] = *value;
        full[j][i] = *value;
    }
    PAIRS.map(|(a, b)| {
        (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| axes[i][a] * full[i][j] * axes[j][b])
            .sum()
    })
}

/// ccx transformatrix.f, rectangular system: e1 along a, e2 = b orthogonalised against e1,
/// e3 = e1 x e2. Returns `None` if a and b are degenerate (zero or parallel).
pub fn rectangular_axes(a: [f64; 3], b: [f64; 3]) -> Option<Axes> {
    let e1 = normalized(a)?;
    let along = dot(b, e1);
    let normal_part = [
        b[0] - along * e1[0],
        b[1] - along * e1[1],
        b[2] - along * e1[2],
    ];
    if dot(normal_part, normal_part) <= 1e-20 * dot(b, b) {
        return None;
    }
    let e2 = normalized(normal_part)?;
    let e3 = cross(e1, e2);
    Some([0, 1, 2].map(|i| [e1[i], e2[i], e3[i]]))
}

/// ccx transformatrix.f, cylindrical system with its axis through the points a and b,
/// evaluated at `point`: e3 = axial (a to b), e1 = radial, e2 = e3 x e1 (tangential). On
/// the axis the radial direction is ccx's arbitrary perpendicular. The caller ensures a ≠ b.
pub fn cylindrical_axes(a: [f64; 3], b: [f64; 3], point: [f64; 3]) -> Axes {
    let e3 = normalized(std::array::from_fn(|i| b[i] - a[i])).expect("distinct axis points");
    let radial: [f64; 3] = std::array::from_fn(|i| point[i] - a[i]);
    let along = dot(radial, e3);
    let mut e1: [f64; 3] = std::array::from_fn(|i| radial[i] - along * e3[i]);
    if dot(e1, e1).sqrt() < 1e-10 {
        e1 = if e3[0].abs() > 1e-10 {
            [-e3[1] / e3[0], 1.0, 0.0]
        } else if e3[1].abs() > 1e-10 {
            [0.0, -e3[2] / e3[1], 1.0]
        } else {
            [1.0, 0.0, -e3[0] / e3[2]]
        };
    }
    let e1 = normalized(e1).expect("non-zero radial direction");
    let e2 = cross(e3, e1);
    [0, 1, 2].map(|i| [e1[i], e2[i], e3[i]])
}

/// ccx orientations.f: extra rotation of the system by `degrees` about its local axis
/// `axis` (0-based), applied to e1 and e2 (Rodrigues' formula).
pub fn rotate_about_local_axis(axes: &Axes, axis: usize, degrees: f64) -> Axes {
    let p = [axes[0][axis], axes[1][axis], axes[2][axis]];
    let angle = degrees * std::f64::consts::PI / 180.0;
    let (s, c) = angle.sin_cos();
    let rotation = [
        [
            c + (1.0 - c) * p[0] * p[0],
            -s * p[2] + (1.0 - c) * p[0] * p[1],
            s * p[1] + (1.0 - c) * p[0] * p[2],
        ],
        [
            s * p[2] + (1.0 - c) * p[1] * p[0],
            c + (1.0 - c) * p[1] * p[1],
            -s * p[0] + (1.0 - c) * p[1] * p[2],
        ],
        [
            -s * p[1] + (1.0 - c) * p[2] * p[0],
            s * p[0] + (1.0 - c) * p[2] * p[1],
            c + (1.0 - c) * p[2] * p[2],
        ],
    ];
    let rotated = |column: usize| -> [f64; 3] {
        rotation.map(|row| (0..3).map(|j| row[j] * axes[j][column]).sum())
    };
    rectangular_axes(rotated(0), rotated(1)).expect("rotation keeps the axes orthonormal")
}

/// The symmetric part of a tangent, which is what ccx keeps of one (its `stiff` has 21 terms).
pub fn symmetrized(tangent: &ElasticityMatrix) -> ElasticityMatrix {
    std::array::from_fn(|r| std::array::from_fn(|c| (tangent[r][c] + tangent[c][r]) / 2.0))
}

/// A symmetric tensor with engineering shear (a strain as the elements give it) as one with
/// tensor shear (ccx `emec`), in the component order xx, yy, zz, xy, xz, yz.
pub fn tensor_shear(strain: &[f64; 6]) -> [f64; 6] {
    std::array::from_fn(|i| if i < 3 { strain[i] } else { strain[i] / 2.0 })
}

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn normalized(v: [f64; 3]) -> Option<[f64; 3]> {
    let length = dot(v, v).sqrt();
    (length > 0.0).then(|| v.map(|x| x / length))
}

/// `v` scaled to length 1, or none where it is shorter than `smallest`.
pub fn normalized_at_least(v: [f64; 3], smallest: f64) -> Option<[f64; 3]> {
    let length = dot(v, v).sqrt();
    (length >= smallest).then(|| v.map(|x| x / length))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// D1111, D1122, D2222, D1133, D2233, D3333, D1212, D1313, D2323: all distinct.
    const ORTHOTROPIC: OrthotropicConstants =
        [100.0, 20.0, 90.0, 15.0, 18.0, 80.0, 30.0, 25.0, 35.0];

    fn oblique_axes() -> Axes {
        rectangular_axes([1.0, 2.0, -0.5], [-0.3, 0.4, 1.1]).unwrap()
    }

    fn assert_matrix_eq(actual: &ElasticityMatrix, expected: &ElasticityMatrix, tolerance: f64) {
        for r in 0..6 {
            for c in 0..6 {
                assert!(
                    (actual[r][c] - expected[r][c]).abs() < tolerance,
                    "[{r}][{c}]: {}, expected {}",
                    actual[r][c],
                    expected[r][c]
                );
            }
        }
    }

    #[test]
    fn an_isotropic_material_is_the_same_in_every_orientation() {
        let d = isotropic(IsotropicElastic {
            youngs_modulus: 210_000.0,
            poissons_ratio: 0.3,
        });
        assert_matrix_eq(&rotate_to_global(&d, &oblique_axes()), &d, 1e-9);
    }

    #[test]
    fn a_quarter_turn_about_z_swaps_the_x_and_y_material_directions() {
        // Material axis 1 along global y, axis 2 along global -x, axis 3 along z.
        let axes = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let [
            d1111,
            d1122,
            d2222,
            d1133,
            d2233,
            d3333,
            d1212,
            d1313,
            d2323,
        ] = ORTHOTROPIC;
        let expected = [
            [d2222, d1122, d2233, 0.0, 0.0, 0.0],
            [d1122, d1111, d1133, 0.0, 0.0, 0.0],
            [d2233, d1133, d3333, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, d1212, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, d2323, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, d1313],
        ];
        let global = rotate_to_global(&orthotropic(&ORTHOTROPIC), &axes);
        assert_matrix_eq(&global, &expected, 1e-12);
    }

    #[test]
    fn anisotropic_constants_fill_the_symmetric_voigt_matrix_in_ccx_order() {
        let c: AnisotropicConstants = std::array::from_fn(|i| (i + 1) as f64);
        let expected = [
            [1.0, 2.0, 4.0, 7.0, 11.0, 16.0],
            [2.0, 3.0, 5.0, 8.0, 12.0, 17.0],
            [4.0, 5.0, 6.0, 9.0, 13.0, 18.0],
            [7.0, 8.0, 9.0, 10.0, 14.0, 19.0],
            [11.0, 12.0, 13.0, 14.0, 15.0, 20.0],
            [16.0, 17.0, 18.0, 19.0, 20.0, 21.0],
        ];
        assert_matrix_eq(&anisotropic(&c), &expected, 1e-12);
    }

    #[test]
    fn orthotropic_constants_as_anisotropic_give_the_orthotropic_matrix() {
        let [
            d1111,
            d1122,
            d2222,
            d1133,
            d2233,
            d3333,
            d1212,
            d1313,
            d2323,
        ] = ORTHOTROPIC;
        let mut c = [0.0; 21];
        c[..6].copy_from_slice(&[d1111, d1122, d2222, d1133, d2233, d3333]);
        c[9] = d1212;
        c[14] = d1313;
        c[20] = d2323;
        assert_matrix_eq(&anisotropic(&c), &orthotropic(&ORTHOTROPIC), 1e-12);
    }
}
