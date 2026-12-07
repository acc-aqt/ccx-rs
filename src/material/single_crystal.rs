//! The user materials SINGLE_CRYSTAL (ccx umat_single_crystal.f) and SINGLE_CRYSTAL_CREEP
//! (ccx umat_single_crystal_creep.f): a cubic crystal that slips on twelve octahedral and six
//! cubic slip systems. Both routines split the strain they are handed additively, so under
//! NLGEOM the Green-Lagrange strain is split and the stress is the second Piola-Kirchhoff one.
//!
//! Tensors in here are ccx's: xx, yy, zz, xy, xz, yz with tensor shear.
//!
//! Tangents: both routines take the tangent from the local system of the pass before the
//! converged one. SINGLE_CRYSTAL_CREEP's is the derivative of the stress to about 1e-5 of its
//! largest component. SINGLE_CRYSTAL's is symmetrised, and its local system leaves out how the
//! slip of the increment lowers the kinematic hardening (`cphi`): with delta = 0 it is the
//! symmetric part of the derivative, with the delta of the suite deck sc123 it is off by a few
//! thousandths of its largest component.
//!
//! Not as ccx: an elastic evaluation of SINGLE_CRYSTAL leaves ccx's state array as the
//! evaluation before left it, which may be an iterate of the same increment; here the state
//! stays the committed one.

use super::{
    Axes, ElasticityMatrix, LawFailure, LawInput, MaterialLaw, MaterialResponse, Response,
    orthotropic, rotate_to_global, tensor_to_local,
};

type Tensor = [f64; 6];

const SYSTEMS: usize = 18;
const OCTAHEDRAL: usize = 12;

/// The weights of a double contraction of two tensors stored with tensor shear.
const WEIGHT: Tensor = [1.0, 1.0, 1.0, 2.0, 2.0, 2.0];

/// The slip plane normal and slip direction of each system, in crystal axes (the list at the
/// head of both routines): twelve octahedral systems {111}<110>, then six cubic {100}<110>.
const SLIP_SYSTEMS: [([f64; 3], [f64; 3]); SYSTEMS] = [
    ([1.0, 1.0, 1.0], [1.0, -1.0, 0.0]),
    ([1.0, 1.0, 1.0], [1.0, 0.0, -1.0]),
    ([1.0, 1.0, 1.0], [0.0, 1.0, -1.0]),
    ([1.0, -1.0, 1.0], [0.0, 1.0, 1.0]),
    ([1.0, -1.0, 1.0], [1.0, 0.0, -1.0]),
    ([1.0, -1.0, 1.0], [1.0, 1.0, 0.0]),
    ([1.0, -1.0, -1.0], [0.0, 1.0, -1.0]),
    ([1.0, -1.0, -1.0], [1.0, 0.0, 1.0]),
    ([1.0, -1.0, -1.0], [1.0, 1.0, 0.0]),
    ([1.0, 1.0, -1.0], [0.0, 1.0, 1.0]),
    ([1.0, 1.0, -1.0], [1.0, 0.0, 1.0]),
    ([1.0, 1.0, -1.0], [1.0, -1.0, 0.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, 1.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, -1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, 1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, -1.0]),
    ([0.0, 0.0, 1.0], [1.0, 1.0, 0.0]),
    ([0.0, 0.0, 1.0], [1.0, -1.0, 0.0]),
];

/// The Schmid tensor of a slip system in crystal axes: the symmetric part of direction x
/// normal, both of unit length (ccx's table `xx`, which holds these to 13 digits).
fn schmid_tensor(normal: [f64; 3], direction: [f64; 3]) -> Tensor {
    let length = (super::dot(normal, normal) * super::dot(direction, direction)).sqrt();
    let shear = |i: usize, j: usize| (direction[i] * normal[j] + direction[j] * normal[i]) / 2.0;
    [
        shear(0, 0),
        shear(1, 1),
        shear(2, 2),
        shear(0, 1),
        shear(0, 2),
        shear(1, 2),
    ]
    .map(|component| component / length)
}

/// How the isotropic hardening of system `j` acts on system `i` (ccx's table `h`): fully on
/// itself, weakening the other systems of its family, not at all across the families.
fn interaction(i: usize, j: usize) -> f64 {
    if i == j {
        1.0
    } else if (i < OCTAHEDRAL) == (j < OCTAHEDRAL) {
        -0.1
    } else {
        0.0
    }
}

fn double_dot(a: &Tensor, b: &Tensor) -> f64 {
    (0..6).map(|i| WEIGHT[i] * a[i] * b[i]).sum()
}

fn tensor_shear(strain: &[f64; 6]) -> Tensor {
    std::array::from_fn(|i| strain[i] / WEIGHT[i])
}

/// The cubic crystal at an integration point, in global axes.
struct Crystal {
    elasticity: ElasticityMatrix,
    /// The Schmid tensor of each slip system (ccx `xm`).
    schmid: [Tensor; SYSTEMS],
    /// The elasticity applied to each Schmid tensor (ccx `xmc`).
    schmid_stress: [Tensor; SYSTEMS],
}

impl Crystal {
    /// The crystal with the constants C1111, C1122, C1212 whose axes are `orientation`, or
    /// the global axes without one.
    fn of(constants: [f64; 3], orientation: Option<&Axes>) -> Self {
        let [c1111, c1122, c1212] = constants;
        let cubic = orthotropic(&[
            c1111, c1122, c1111, c1122, c1122, c1111, c1212, c1212, c1212,
        ]);
        let mut schmid = SLIP_SYSTEMS.map(|(normal, direction)| schmid_tensor(normal, direction));
        let mut elasticity = cubic;
        if let Some(axes) = orientation {
            let to_crystal: Axes = std::array::from_fn(|i| std::array::from_fn(|j| axes[j][i]));
            schmid = schmid.map(|tensor| tensor_to_local(&tensor, &to_crystal));
            elasticity = rotate_to_global(&cubic, axes);
        }
        let mut crystal = Crystal {
            elasticity,
            schmid,
            schmid_stress: [[0.0; 6]; SYSTEMS],
        };
        crystal.schmid_stress = schmid.map(|tensor| crystal.stress(&tensor));
        crystal
    }

    fn stress(&self, elastic_strain: &Tensor) -> Tensor {
        self.elasticity
            .map(|row| (0..6).map(|j| WEIGHT[j] * row[j] * elastic_strain[j]).sum())
    }

    /// The shear stress `stress` resolves on each slip system.
    fn resolved(&self, stress: &Tensor) -> [f64; SYSTEMS] {
        self.schmid.map(|schmid| double_dot(&schmid, stress))
    }

    /// The tangent: the elasticity less the slip the systems `active` give way by, `compliance`
    /// being the inverse of the local system at (row, column) of two systems and `sign` the
    /// direction each slips in.
    fn tangent(
        &self,
        active: &[usize],
        sign: &[f64; SYSTEMS],
        compliance: impl Fn(usize, usize) -> f64,
    ) -> ElasticityMatrix {
        let mut tangent = self.elasticity;
        for &i in active {
            for &j in active {
                let factor = compliance(i, j) * sign[i] * sign[j];
                for k in 0..6 {
                    for l in 0..6 {
                        tangent[k][l] -=
                            factor * self.schmid_stress[i][k] * self.schmid_stress[j][l];
                    }
                }
            }
        }
        tangent
    }
}

fn sign(value: f64) -> f64 {
    if value < 0.0 { -1.0 } else { 1.0 }
}

/// The LU factors of a square matrix with row pivoting (LAPACK dgesv as ccx uses it).
struct Factors {
    lu: Vec<Vec<f64>>,
    rows: Vec<usize>,
}

impl Factors {
    /// `None` if the matrix is singular.
    fn of(mut lu: Vec<Vec<f64>>) -> Option<Self> {
        let n = lu.len();
        let mut rows: Vec<usize> = (0..n).collect();
        for k in 0..n {
            let pivot = (k + 1..n).fold(k, |pivot, row| {
                if lu[row][k].abs() > lu[pivot][k].abs() {
                    row
                } else {
                    pivot
                }
            });
            if lu[pivot][k] == 0.0 {
                return None;
            }
            lu.swap(k, pivot);
            rows.swap(k, pivot);
            for i in k + 1..n {
                lu[i][k] /= lu[k][k];
                for j in k + 1..n {
                    lu[i][j] -= lu[i][k] * lu[k][j];
                }
            }
        }
        Some(Factors { lu, rows })
    }

    fn solve(&self, rhs: &[f64]) -> Vec<f64> {
        let n = self.lu.len();
        let mut x: Vec<f64> = self.rows.iter().map(|&row| rhs[row]).collect();
        for i in 1..n {
            for j in 0..i {
                x[i] -= self.lu[i][j] * x[j];
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                x[i] -= self.lu[i][j] * x[j];
            }
            x[i] /= self.lu[i][i];
        }
        x
    }

    /// The inverse, as `inverse[row][column]`.
    fn inverse(&self) -> Vec<Vec<f64>> {
        let n = self.lu.len();
        let mut inverse = vec![vec![0.0; n]; n];
        for column in 0..n {
            let mut unit = vec![0.0; n];
            unit[column] = 1.0;
            for (row, value) in self.solve(&unit).into_iter().enumerate() {
                inverse[row][column] = value;
            }
        }
        inverse
    }
}

fn singular(law: &str) -> LawFailure {
    LawFailure::Stop(format!("the local equations of the law {law} are singular"))
}

/// The local iteration of both routines gives up after this many passes.
const PASSES: usize = 100;

/// The viscoplastic constants of a family of slip systems of SINGLE_CRYSTAL.
#[derive(Debug, Clone, Copy)]
struct Family {
    /// Viscosity: the overstress is `k (slip rate)^(1/n)`.
    k: f64,
    n: f64,
    /// Kinematic hardening modulus and its recovery.
    c: f64,
    d: f64,
    /// How far accumulated slip lowers the kinematic hardening, and how fast.
    phi: f64,
    delta: f64,
    /// Initial critical resolved shear stress.
    r0: f64,
    /// Isotropic hardening: saturation `q` at the rate `b`.
    q: f64,
    b: f64,
}

impl Family {
    fn of(constants: &[f64]) -> Self {
        let [k, n, c, d, phi, delta, r0, q, b] =
            <[f64; 9]>::try_from(constants).expect("nine constants per family");
        Family {
            k,
            n,
            c,
            d,
            phi,
            delta,
            r0,
            q,
            b,
        }
    }
}

/// The user material SINGLE_CRYSTAL (ccx umat_single_crystal.f): viscoplastic slip with a
/// critical resolved shear stress, isotropic hardening that interacts between the systems and
/// kinematic hardening per system.
///
/// State (60, ccx's order): the plastic strain (6, tensor shear), then per slip system the
/// isotropic hardening stress `q1` (18), the kinematic hardening stress `q2` (18) and the
/// accumulated slip (18).
pub struct SingleCrystal {
    elastic: [f64; 3],
    octahedral: Family,
    cubic: Family,
}

const PLASTIC_STRAIN: usize = 0;
const ISOTROPIC_STRESS: usize = 6;
const KINEMATIC_STRESS: usize = 24;
const ACCUMULATED_SLIP: usize = 42;

impl SingleCrystal {
    pub const STATE_VARIABLES: usize = 60;

    pub fn new(constants: &[f64]) -> Result<Self, String> {
        if constants.len() < 21 {
            return Err(format!(
                "needs 21 constants (C1111, C1122, C1212, then K, n, c, d, phi, delta, r0, Q, b \
                 of the octahedral and of the cubic slip systems), got {}",
                constants.len()
            ));
        }
        Ok(SingleCrystal {
            elastic: [constants[0], constants[1], constants[2]],
            octahedral: Family::of(&constants[3..12]),
            cubic: Family::of(&constants[12..21]),
        })
    }

    fn family(&self, system: usize) -> &Family {
        if system < OCTAHEDRAL {
            &self.octahedral
        } else {
            &self.cubic
        }
    }
}

/// The last local system SINGLE_CRYSTAL solved: its factors and where each system then
/// active stood in it.
struct Solved {
    factors: Factors,
    position: [usize; SYSTEMS],
}

impl MaterialLaw for SingleCrystal {
    fn state_variables(&self) -> usize {
        Self::STATE_VARIABLES
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let crystal = Crystal::of(self.elastic, input.orientation);
        let strain = tensor_shear(&input.strain);
        let dtime = input.time.increment;
        let family: [&Family; SYSTEMS] = std::array::from_fn(|i| self.family(i));

        let ep0: Tensor = std::array::from_fn(|i| state[PLASTIC_STRAIN + i]);
        let q10: [f64; SYSTEMS] = std::array::from_fn(|i| state[ISOTROPIC_STRESS + i]);
        let q20: [f64; SYSTEMS] = std::array::from_fn(|i| state[KINEMATIC_STRESS + i]);
        let dg0: [f64; SYSTEMS] = std::array::from_fn(|i| state[ACCUMULATED_SLIP + i]);
        let al10: [f64; SYSTEMS] = std::array::from_fn(|i| -q10[i] / (family[i].b * family[i].q));
        let al20: [f64; SYSTEMS] = std::array::from_fn(|i| -q20[i] / family[i].c);

        let hardening = |q1: &[f64; SYSTEMS], i: usize| -> f64 {
            (0..SYSTEMS).map(|j| interaction(i, j) * q1[j]).sum()
        };

        let trial = crystal.stress(&std::array::from_fn(|i| strain[i] - ep0[i]));
        let resolved = crystal.resolved(&trial);
        let overstress: [f64; SYSTEMS] = std::array::from_fn(|i| {
            (resolved[i] + q20[i]).abs() - family[i].r0 + hardening(&q10, i)
        });
        let mut active = overstress.map(|h| h > 0.0);
        if !active.contains(&true) || input.response == Response::Elastic {
            return Ok(MaterialResponse {
                stress: trial,
                tangent: crystal.elasticity,
            });
        }

        let mut ep = ep0;
        let mut al1 = al10;
        let mut al2 = al20;
        let mut dg = [0.0; SYSTEMS];
        let mut solved: Option<Solved> = None;

        for _ in 0..PASSES {
            let q1: [f64; SYSTEMS] = std::array::from_fn(|i| -family[i].b * family[i].q * al1[i]);
            let q2: [f64; SYSTEMS] = std::array::from_fn(|i| -family[i].c * al2[i]);
            let stress = crystal.stress(&std::array::from_fn(|i| strain[i] - ep[i]));
            let resolved = crystal.resolved(&stress);
            let sg: [f64; SYSTEMS] = std::array::from_fn(|i| sign(resolved[i] + q2[i]));
            let htri: [f64; SYSTEMS] = std::array::from_fn(|i| {
                (resolved[i] + q2[i]).abs()
                    - family[i].r0
                    - family[i].k * (dg[i] / dtime).powf(1.0 / family[i].n)
                    + hardening(&q1, i)
            });
            let cphi: [f64; SYSTEMS] = std::array::from_fn(|i| {
                let f = family[i];
                f.phi + (1.0 - f.phi) * (-f.delta * (dg0[i] + dg[i])).exp()
            });

            // The residuals of the plastic strain and of the two hardening variables of
            // each system, for the slip `slip` of the active systems.
            let residuals = |active: &[bool; SYSTEMS],
                             al1: &[f64; SYSTEMS],
                             al2: &[f64; SYSTEMS],
                             slip: &[f64; SYSTEMS]| {
                let mut r: Tensor = std::array::from_fn(|i| ep0[i] - ep[i]);
                let mut r1: [f64; SYSTEMS] = std::array::from_fn(|i| al10[i] - al1[i]);
                let mut r2: [f64; SYSTEMS] = std::array::from_fn(|i| al20[i] - al2[i]);
                for i in (0..SYSTEMS).filter(|&i| active[i]) {
                    for j in 0..6 {
                        r[j] += crystal.schmid[i][j] * sg[i] * slip[i];
                    }
                    r1[i] += (1.0 - family[i].b * al1[i]) * slip[i];
                    r2[i] += (cphi[i] * sg[i] - family[i].d * al2[i]) * slip[i];
                }
                (r, r1, r2)
            };

            let ddg = loop {
                let (r, r1, r2) = residuals(&active, &al1, &al2, &dg);
                let systems: Vec<usize> = (0..SYSTEMS).filter(|&i| active[i]).collect();

                if systems.iter().all(|&i| htri[i] <= 1e-5) {
                    let norm = (r.iter().map(|x| x * x).sum::<f64>()
                        + systems
                            .iter()
                            .map(|&i| r1[i] * r1[i] + r2[i] * r2[i])
                            .sum::<f64>())
                    .sqrt();
                    if norm <= 1e-10 {
                        state[PLASTIC_STRAIN..PLASTIC_STRAIN + 6].copy_from_slice(&ep);
                        for i in 0..SYSTEMS {
                            state[ISOTROPIC_STRESS + i] = q1[i];
                            state[KINEMATIC_STRESS + i] = q2[i];
                            state[ACCUMULATED_SLIP + i] = dg0[i] + dg[i];
                        }
                        // ccx inverts the system of the pass before, where it stands. A point
                        // that is within the tolerances before any system was solved has
                        // none (ccx then reads an unset matrix): it keeps the elasticity.
                        let tangent = match &solved {
                            Some(solved) => {
                                let inverse = solved.factors.inverse();
                                crystal.tangent(&systems, &sg, |i, j| {
                                    inverse[solved.position[i]][solved.position[j]]
                                })
                            }
                            None => crystal.elasticity,
                        };
                        return Ok(MaterialResponse {
                            stress,
                            tangent: symmetric(&tangent),
                        });
                    }
                }

                let mut position = [0; SYSTEMS];
                for (place, &i) in systems.iter().enumerate() {
                    position[i] = place;
                }
                let aux = |j: usize| (family[j].q + q1[j]) / (1.0 / family[j].b + dg[j]);
                let lhs: Vec<Vec<f64>> = systems
                    .iter()
                    .map(|&i| {
                        systems
                            .iter()
                            .map(|&j| {
                                let coupling =
                                    double_dot(&crystal.schmid[i], &crystal.schmid_stress[j]);
                                let f = family[j];
                                if i != j {
                                    return coupling * sg[i] * sg[j] + interaction(i, j) * aux(j);
                                }
                                // A slip of 1e-10 stands in for none, for a finite gradient.
                                let slip = if dg[i] > 0.0 { dg[i] } else { 1e-10 };
                                coupling
                                    + interaction(i, j) * aux(j)
                                    + (cphi[j] * f.c + f.d * q2[j] * sg[j]) / (1.0 + dg[j] * f.d)
                                    + (slip / dtime).powf(1.0 / f.n - 1.0) * f.k / (f.n * dtime)
                            })
                            .collect()
                    })
                    .collect();
                let rhs: Vec<f64> = systems
                    .iter()
                    .map(|&i| {
                        let f = family[i];
                        let plastic: f64 = (0..6)
                            .map(|j| WEIGHT[j] * crystal.schmid_stress[i][j] * sg[i] * r[j])
                            .sum();
                        let isotropic: f64 = (0..SYSTEMS)
                            .map(|j| {
                                interaction(i, j) * family[j].q / (1.0 / family[j].b + dg[j])
                                    * r1[j]
                            })
                            .sum();
                        let kinematic = f.c * sg[i] / (1.0 + dg[i] * f.d) * r2[i];
                        htri[i] - plastic - isotropic - kinematic
                    })
                    .collect();
                let factors = Factors::of(lhs).ok_or_else(|| singular("SINGLE_CRYSTAL"))?;
                let solution = factors.solve(&rhs);
                solved = Some(Solved { factors, position });
                let mut ddg = [0.0; SYSTEMS];
                for (place, &i) in systems.iter().enumerate() {
                    ddg[i] = solution[place];
                }

                // A system that would slip backwards drops out, and the rest is solved again.
                let mut changed = false;
                for &i in &systems {
                    if dg[i] + ddg[i] < 0.0 {
                        active[i] = false;
                        dg[i] = 0.0;
                        al1[i] = al10[i];
                        al2[i] = al20[i];
                        changed = true;
                    }
                }
                if !changed {
                    break ddg;
                }
            };

            let (mut r, mut r1, mut r2) = residuals(&active, &al1, &al2, &dg);
            for i in (0..SYSTEMS).filter(|&i| active[i]) {
                for j in 0..6 {
                    r[j] += crystal.schmid[i][j] * sg[i] * ddg[i];
                }
                r1[i] += (1.0 - family[i].b * al1[i]) * ddg[i];
                r2[i] += (cphi[i] * sg[i] - family[i].d * al2[i]) * ddg[i];
            }
            for i in 0..6 {
                ep[i] += r[i];
            }
            for i in (0..SYSTEMS).filter(|&i| active[i]) {
                al1[i] += r1[i] / (1.0 + family[i].b * dg[i]);
                al2[i] += r2[i] / (1.0 + family[i].d * dg[i]);
                dg[i] += ddg[i];
            }
        }
        Err(LawFailure::Stop(
            "the user material SINGLE_CRYSTAL found no slip in 100 passes of its local iteration"
                .to_string(),
        ))
    }
}

fn symmetric(matrix: &ElasticityMatrix) -> ElasticityMatrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (matrix[i][j] + matrix[j][i]) / 2.0))
}

/// The user material SINGLE_CRYSTAL_CREEP (ccx umat_single_crystal_creep.f): every slip system
/// creeps at the rate `(resolved shear stress / K)^n`, without a threshold and without
/// hardening, in `*STATIC` steps as well.
///
/// State (24, ccx's order): the creep strain (6, tensor shear), then the accumulated slip of
/// each system (18).
pub struct SingleCrystalCreep {
    elastic: [f64; 3],
    /// K and n of the octahedral and of the cubic slip systems.
    octahedral: (f64, f64),
    cubic: (f64, f64),
}

const CREEP_SLIP: usize = 6;

impl SingleCrystalCreep {
    pub const STATE_VARIABLES: usize = 24;

    pub fn new(constants: &[f64]) -> Result<Self, String> {
        let [
            c1111,
            c1122,
            c1212,
            k_octahedral,
            n_octahedral,
            k_cubic,
            n_cubic,
            ..,
        ] = *constants
        else {
            return Err(format!(
                "needs 7 constants (C1111, C1122, C1212, then K, n of the octahedral and of \
                 the cubic slip systems), got {}",
                constants.len()
            ));
        };
        Ok(SingleCrystalCreep {
            elastic: [c1111, c1122, c1212],
            octahedral: (k_octahedral, n_octahedral),
            cubic: (k_cubic, n_cubic),
        })
    }
}

impl MaterialLaw for SingleCrystalCreep {
    fn state_variables(&self) -> usize {
        Self::STATE_VARIABLES
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let crystal = Crystal::of(self.elastic, input.orientation);
        let strain = tensor_shear(&input.strain);
        let dtime = input.time.increment;
        let (k, n): ([f64; SYSTEMS], [f64; SYSTEMS]) = {
            let of = |i: usize| {
                if i < OCTAHEDRAL {
                    self.octahedral
                } else {
                    self.cubic
                }
            };
            (
                std::array::from_fn(|i| of(i).0),
                std::array::from_fn(|i| of(i).1),
            )
        };

        let ep0: Tensor = std::array::from_fn(|i| state[i]);
        let trial = MaterialResponse {
            stress: crystal.stress(&std::array::from_fn(|i| strain[i] - ep0[i])),
            tangent: crystal.elasticity,
        };
        if input.response == Response::Elastic {
            return Ok(trial);
        }

        let all: Vec<usize> = (0..SYSTEMS).collect();
        let mut ep = ep0;
        let mut dg = [0.0; SYSTEMS];
        let mut factors: Option<Factors> = None;

        for _ in 0..PASSES {
            let stress = crystal.stress(&std::array::from_fn(|i| strain[i] - ep[i]));
            let resolved = crystal.resolved(&stress);
            let htri: [f64; SYSTEMS] = std::array::from_fn(|i| {
                resolved[i].abs() - k[i] * (dg[i] / dtime).powf(1.0 / n[i])
            });
            let sg = resolved.map(sign);
            let mut r: Tensor = std::array::from_fn(|i| ep0[i] - ep[i]);
            for i in 0..SYSTEMS {
                for j in 0..6 {
                    r[j] += crystal.schmid[i][j] * sg[i] * dg[i];
                }
            }

            if let Some(factors) = &factors
                && htri.iter().all(|h| h.abs() <= 1e-3)
            {
                state[..6].copy_from_slice(&ep);
                for i in 0..SYSTEMS {
                    state[CREEP_SLIP + i] += dg[i];
                }
                // ccx inverts the system of the pass before and fills the upper triangle.
                let inverse = factors.inverse();
                let tangent = crystal.tangent(&all, &sg, |i, j| inverse[i][j]);
                return Ok(MaterialResponse {
                    stress,
                    tangent: std::array::from_fn(|i| {
                        std::array::from_fn(|j| tangent[i.min(j)][i.max(j)])
                    }),
                });
            }

            let lhs: Vec<Vec<f64>> = (0..SYSTEMS)
                .map(|i| {
                    (0..SYSTEMS)
                        .map(|j| {
                            let coupling =
                                double_dot(&crystal.schmid[i], &crystal.schmid_stress[j]);
                            if i != j {
                                return coupling * sg[i] * sg[j];
                            }
                            // A slip of 1e-30 stands in for none, for a finite gradient.
                            let slip = if dg[i] > 1e-30 { dg[i] } else { 1e-30 };
                            coupling + (slip / dtime).powf(1.0 / n[i] - 1.0) * k[i] / (n[i] * dtime)
                        })
                        .collect()
                })
                .collect();
            let rhs: Vec<f64> = (0..SYSTEMS)
                .map(|i| {
                    htri[i]
                        - (0..6)
                            .map(|j| WEIGHT[j] * crystal.schmid_stress[i][j] * sg[i] * r[j])
                            .sum::<f64>()
                })
                .collect();
            let solved = Factors::of(lhs).ok_or_else(|| singular("SINGLE_CRYSTAL_CREEP"))?;
            let ddg = solved.solve(&rhs);
            factors = Some(solved);

            for j in 0..6 {
                ep[j] += r[j];
                for i in 0..SYSTEMS {
                    ep[j] += crystal.schmid[i][j] * sg[i] * ddg[i];
                }
            }
            for i in 0..SYSTEMS {
                dg[i] = (dg[i] + ddg[i]).max(0.0);
            }
        }
        Err(LawFailure::CutBack {
            factor: 0.25,
            response: Box::new(trial),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{
        assert_is_the_derivative, assert_tangent_is_the_stress_derivative, input_at,
        stress_derivative,
    };
    use crate::material::{Committed, Kinematics, Time, rectangular_axes};

    /// The constants of the suite deck sc123.
    const SC123: [f64; 21] = [
        135468.0, 68655.0, 201207.0, 1550.0, 3.89, 18.0e4, 1500.0, 1.5, 100.0, 80.0, -80.0, 500.0,
        980.0, 3.89, 9.0e4, 1500.0, 2.0, 100.0, 70.0, -50.0, 400.0,
    ];

    /// The constants of the suite deck sc123creep.
    const SC123CREEP: [f64; 7] = [135468.0, 68655.0, 201207.0, 1550.0, 3.89, 980.0, 3.89];

    fn input(strain: [f64; 6], state: &[f64], increment: f64) -> LawInput<'_> {
        LawInput {
            committed: Committed {
                state,
                ..Committed::VIRGIN
            },
            time: Time {
                step: increment,
                total: increment,
                increment,
            },
            ..input_at(strain, Kinematics::Large)
        }
    }

    fn evaluate(law: &dyn MaterialLaw, input: &LawInput<'_>) -> (MaterialResponse, Vec<f64>) {
        let mut state = input.committed.state.to_vec();
        let response = law.evaluate(input, &mut state).expect("a response");
        (response, state)
    }

    /// Hooke's law of the cubic crystal in its own axes, for a tensor-shear elastic strain.
    fn cubic_stress(constants: &[f64], strain: &Tensor) -> Tensor {
        let (c1111, c1122, c1212) = (constants[0], constants[1], constants[2]);
        let trace = strain[0] + strain[1] + strain[2];
        std::array::from_fn(|i| {
            if i < 3 {
                (c1111 - c1122) * strain[i] + c1122 * trace
            } else {
                2.0 * c1212 * strain[i]
            }
        })
    }

    fn resolved_in_crystal_axes(stress: &Tensor) -> [f64; SYSTEMS] {
        SLIP_SYSTEMS
            .map(|(normal, direction)| double_dot(&schmid_tensor(normal, direction), stress))
    }

    fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
        assert_eq!(actual.len(), expected.len());
        for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
            assert!((a - e).abs() <= tolerance, "[{i}]: {a}, expected {e}");
        }
    }

    const STRETCH: [f64; 6] = [-0.002, -0.001, 0.006, 0.001, 0.0005, -0.0015];

    #[test]
    fn single_crystal_is_elastic_below_the_critical_resolved_shear_stress() {
        let law = SingleCrystal::new(&SC123).unwrap();
        let strain = [-1e-4, -1e-4, 3e-4, 0.0, 0.0, 0.0];
        let virgin = [0.0; 60];
        let (response, state) = evaluate(&law, &input(strain, &virgin, 1.0));
        assert_close(&response.stress, &cubic_stress(&SC123, &strain), 1e-9);
        assert_eq!(state, virgin);
    }

    #[test]
    fn single_crystal_slips_until_each_system_is_on_its_viscous_yield_surface() {
        let law = SingleCrystal::new(&SC123).unwrap();
        let virgin = [0.0; 60];
        let dtime = 2.0;
        let (response, state) = evaluate(&law, &input(STRETCH, &virgin, dtime));

        let ep = &state[..6];
        let elastic: Tensor = std::array::from_fn(|i| tensor_shear(&STRETCH)[i] - ep[i]);
        assert_close(&response.stress, &cubic_stress(&SC123, &elastic), 1e-9);

        let resolved = resolved_in_crystal_axes(&response.stress);
        let mut slipping = 0;
        let mut plastic_strain = [0.0; 6];
        for i in 0..SYSTEMS {
            let f = law.family(i);
            let slip = state[ACCUMULATED_SLIP + i];
            let q1 = state[ISOTROPIC_STRESS + i];
            let q2 = state[KINEMATIC_STRESS + i];
            // Isotropic hardening from a virgin point: al1 = slip / (1 + b slip).
            assert!((q1 + f.b * f.q * slip / (1.0 + f.b * slip)).abs() < 1e-7);
            let radius = (resolved[i] + q2).abs() - f.r0
                + (0..SYSTEMS)
                    .map(|j| interaction(i, j) * state[ISOTROPIC_STRESS + j])
                    .sum::<f64>();
            if slip > 0.0 {
                slipping += 1;
                let viscous = f.k * (slip / dtime).powf(1.0 / f.n);
                assert!(
                    (radius - viscous).abs() < 2e-5,
                    "system {i}: {radius} {viscous}"
                );
                let (normal, direction) = SLIP_SYSTEMS[i];
                let direction_of_slip = sign(resolved[i] + q2);
                for (j, m) in schmid_tensor(normal, direction).iter().enumerate() {
                    plastic_strain[j] += m * direction_of_slip * slip;
                }
            }
        }
        assert!(slipping > 0);
        assert_close(ep, &plastic_strain, 1e-9);
    }

    #[test]
    fn the_elastic_response_of_single_crystal_keeps_the_state() {
        let law = SingleCrystal::new(&SC123).unwrap();
        let (_, slipped) = evaluate(&law, &input(STRETCH, &[0.0; 60], 2.0));
        let elastic = LawInput {
            response: Response::Elastic,
            ..input(STRETCH.map(|e| 2.0 * e), &slipped, 2.0)
        };
        let (response, state) = evaluate(&law, &elastic);
        assert_eq!(state, slipped);
        let strain: Tensor = std::array::from_fn(|i| 2.0 * tensor_shear(&STRETCH)[i] - slipped[i]);
        assert_close(&response.stress, &cubic_stress(&SC123, &strain), 1e-9);
        assert_eq!(response.tangent[3][3], SC123[2]);
    }

    fn matrix(tensor: &Tensor) -> [[f64; 3]; 3] {
        let [xx, yy, zz, xy, xz, yz] = *tensor;
        [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    }

    /// A tensor given in the material axes, in global axes.
    fn to_global(local: &Tensor, axes: &Axes) -> Tensor {
        let m = matrix(local);
        let component = |i: usize, j: usize| -> f64 {
            (0..3)
                .flat_map(|a| (0..3).map(move |b| (a, b)))
                .map(|(a, b)| axes[i][a] * m[a][b] * axes[j][b])
                .sum()
        };
        [
            component(0, 0),
            component(1, 1),
            component(2, 2),
            component(0, 1),
            component(0, 2),
            component(1, 2),
        ]
    }

    fn engineering(tensor: &Tensor) -> [f64; 6] {
        std::array::from_fn(|i| tensor[i] * WEIGHT[i])
    }

    #[test]
    fn the_crystal_axes_rotate_the_response_of_both_laws() {
        let axes = rectangular_axes([-3.0, 0.0, 1.0], [-2.0, 10.0, -6.0]).unwrap();
        let rotated_strain = engineering(&to_global(&tensor_shear(&STRETCH), &axes));
        let laws: [(Box<dyn MaterialLaw>, usize); 2] = [
            (Box::new(SingleCrystal::new(&SC123).unwrap()), 60),
            (Box::new(SingleCrystalCreep::new(&SC123CREEP).unwrap()), 24),
        ];
        for (law, count) in laws {
            let virgin = vec![0.0; count];
            let (in_crystal_axes, state) = evaluate(law.as_ref(), &input(STRETCH, &virgin, 2.0));
            let oriented = LawInput {
                orientation: Some(&axes),
                ..input(rotated_strain, &virgin, 2.0)
            };
            let (response, rotated_state) = evaluate(law.as_ref(), &oriented);
            assert_close(
                &response.stress,
                &to_global(&in_crystal_axes.stress, &axes),
                1e-7,
            );
            let ep: Tensor = std::array::from_fn(|i| state[i]);
            assert_close(&rotated_state[..6], &to_global(&ep, &axes), 1e-12);
            assert_close(&rotated_state[6..], &state[6..], 1e-7);
        }
    }

    #[test]
    fn single_crystal_creep_slips_at_the_power_law_rate_of_the_resolved_shear_stress() {
        let law = SingleCrystalCreep::new(&SC123CREEP).unwrap();
        let dtime = 5.0;
        let (response, state) = evaluate(&law, &input(STRETCH, &[0.0; 24], dtime));

        let elastic: Tensor = std::array::from_fn(|i| tensor_shear(&STRETCH)[i] - state[i]);
        assert_close(&response.stress, &cubic_stress(&SC123CREEP, &elastic), 1e-9);

        let resolved = resolved_in_crystal_axes(&response.stress);
        let mut creep_strain = [0.0; 6];
        for i in 0..SYSTEMS {
            let k = if i < OCTAHEDRAL { 1550.0 } else { 980.0 };
            let slip = state[CREEP_SLIP + i];
            let viscous = k * (slip / dtime).powf(1.0 / 3.89);
            assert!(
                (resolved[i].abs() - viscous).abs() <= 1e-3,
                "system {i}: {} {viscous}",
                resolved[i]
            );
            let (normal, direction) = SLIP_SYSTEMS[i];
            for (j, m) in schmid_tensor(normal, direction).iter().enumerate() {
                creep_strain[j] += m * sign(resolved[i]) * slip;
            }
        }
        assert!(state[CREEP_SLIP..].iter().any(|&slip| slip > 1e-6));
        assert_close(&state[..6], &creep_strain, 1e-9);
    }

    #[test]
    fn single_crystal_creep_adds_the_slip_of_an_increment_to_the_committed_slip() {
        let law = SingleCrystalCreep::new(&SC123CREEP).unwrap();
        let (_, first) = evaluate(&law, &input(STRETCH, &[0.0; 24], 5.0));
        let (_, second) = evaluate(&law, &input(STRETCH, &first, 5.0));
        for i in 0..SYSTEMS {
            assert!(second[CREEP_SLIP + i] >= first[CREEP_SLIP + i]);
        }
        assert!(second[CREEP_SLIP + 1] > 1.2 * first[CREEP_SLIP + 1]);
    }

    #[test]
    fn the_elastic_response_of_single_crystal_creep_keeps_the_state() {
        let law = SingleCrystalCreep::new(&SC123CREEP).unwrap();
        let (_, crept) = evaluate(&law, &input(STRETCH, &[0.0; 24], 5.0));
        let elastic = LawInput {
            response: Response::Elastic,
            ..input(STRETCH, &crept, 5.0)
        };
        let (response, state) = evaluate(&law, &elastic);
        assert_eq!(state, crept);
        let strain: Tensor = std::array::from_fn(|i| tensor_shear(&STRETCH)[i] - crept[i]);
        assert_close(&response.stress, &cubic_stress(&SC123CREEP, &strain), 1e-9);
    }

    #[test]
    fn too_few_constants_do_not_fit_the_laws() {
        let Err(message) = SingleCrystal::new(&SC123[..20]) else {
            panic!("20 constants were accepted");
        };
        assert!(message.contains("needs 21 constants"), "{message}");
        let Err(message) = SingleCrystalCreep::new(&SC123CREEP[..6]) else {
            panic!("6 constants were accepted");
        };
        assert!(message.contains("needs 7 constants"), "{message}");
    }

    /// The constants of sc123 without the loss of kinematic hardening with accumulated slip
    /// (delta = 0 for both families).
    fn without_slip_dependent_hardening() -> [f64; 21] {
        let mut constants = SC123;
        constants[8] = 0.0;
        constants[17] = 0.0;
        constants
    }

    fn symmetric_part(matrix: &ElasticityMatrix) -> ElasticityMatrix {
        std::array::from_fn(|i| std::array::from_fn(|j| (matrix[i][j] + matrix[j][i]) / 2.0))
    }

    #[test]
    fn the_tangent_of_single_crystal_is_the_symmetric_part_of_the_stress_derivative() {
        let law = SingleCrystal::new(&without_slip_dependent_hardening()).unwrap();
        let virgin = [0.0; 60];
        let first = input(STRETCH, &virgin, 2.0);
        let (response, slipped) = evaluate(&law, &first);
        let derivative = stress_derivative(&law, &first);
        assert_is_the_derivative(&response.tangent, &symmetric_part(&derivative), 1e-6);
        assert!(
            (derivative[0][2] - derivative[2][0]).abs() > 1e-5 * response.tangent[0][0],
            "the derivative is symmetric here: the point does not show the symmetrisation"
        );

        let second = input(STRETCH.map(|e| 1.3 * e), &slipped, 2.0);
        let (response, _) = evaluate(&law, &second);
        let derivative = stress_derivative(&law, &second);
        assert_is_the_derivative(&response.tangent, &symmetric_part(&derivative), 1e-5);
    }

    /// ccx's local system leaves out how the accumulated slip of the increment lowers the
    /// kinematic hardening (`cphi`), so with delta > 0 its tangent is not the derivative.
    #[test]
    fn with_slip_dependent_hardening_the_tangent_of_single_crystal_is_near_the_derivative() {
        let law = SingleCrystal::new(&SC123).unwrap();
        let virgin = [0.0; 60];
        let point = input(STRETCH, &virgin, 2.0);
        let (response, _) = evaluate(&law, &point);
        let derivative = symmetric_part(&stress_derivative(&law, &point));
        assert_is_the_derivative(&response.tangent, &derivative, 1e-2);
        let scale = response.tangent[0][0];
        let apart = (0..6)
            .flat_map(|i| (0..6).map(move |j| (i, j)))
            .any(|(i, j)| (response.tangent[i][j] - derivative[i][j]).abs() > 1e-3 * scale);
        assert!(apart, "the tangent is the derivative after all");
    }

    #[test]
    fn the_tangent_of_single_crystal_creep_is_the_derivative_of_the_stress() {
        let law = SingleCrystalCreep::new(&SC123CREEP).unwrap();
        let virgin = [0.0; 24];
        for increment in [0.72, 5.0, 20.0] {
            let first = input(STRETCH, &virgin, increment);
            assert_tangent_is_the_stress_derivative(&law, &first, 5e-5);
            let (_, crept) = evaluate(&law, &first);
            let second = input(STRETCH.map(|e| 1.3 * e), &crept, increment);
            assert_tangent_is_the_stress_derivative(&law, &second, 5e-5);
        }
    }
}
