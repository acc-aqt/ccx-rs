//! The rubber and foam cards: `*HYPERELASTIC` and `*HYPERFOAM` (ccx hyperelastics.f,
//! hyperfoams.f). Both make every step nonlinear and switch geometric nonlinearity on.

use super::cards::{Card, DataLine};
use super::{DeckReader, Diagnostic};
use crate::error::Result;
use crate::model::{Hyperelastic, Hyperfoam, HyperfoamTerm, LawDefinition};

/// The models of hyperelastics.f, as their parameter reads without blanks.
const MODELS: [&str; 8] = [
    "ARRUDA-BOYCE",
    "MOONEY-RIVLIN",
    "NEOHOOKE",
    "OGDEN",
    "POLYNOMIAL",
    "REDUCEDPOLYNOMIAL",
    "VANDERWAALS",
    "YEOH",
];

impl DeckReader {
    /// `*HYPERELASTIC, NEO HOOKE` with `C10, D1` and `*HYPERELASTIC, OGDEN, N=1` with
    /// `mu1, alpha1, D1`, each followed by an optional temperature. Every other model and
    /// order is unsupported. As in ccx, a `D1` below 1e-30 (incompressible) is replaced by
    /// the value that gives a Poisson's ratio of 0.475 with the initial shear modulus, with a
    /// warning.
    pub(super) fn read_hyperelastic(&mut self, card: &Card) -> Result<()> {
        let mut allowed = MODELS.to_vec();
        allowed.push("N");
        card.check_params(&allowed)?;
        // hyperelastics.f: the last model named counts, POLYNOMIAL without one.
        let model = card
            .params
            .iter()
            .rev()
            .map(|p| p.name.as_str())
            .find(|name| MODELS.contains(name))
            .unwrap_or("POLYNOMIAL");
        if !matches!(model, "NEOHOOKE" | "OGDEN") {
            return Err(card.error(format!(
                "unsupported *HYPERELASTIC model {model} (only NEO HOOKE and OGDEN, N=1 are \
                 supported)"
            )));
        }
        let name = format!("*HYPERELASTIC, {model}");
        check_order(card, &name, "1", "1")?;
        let mut hyperelastic = if model == "NEOHOOKE" {
            let data = constants(card, &name, 2)?;
            Hyperelastic::NeoHooke {
                c10: data.real(0)?,
                d1: data.real(1)?,
            }
        } else {
            let data = constants(card, &format!("{name}, N=1"), 3)?;
            Hyperelastic::Ogden {
                mu: data.real(0)?,
                alpha: data.real(1)?,
                d1: data.real(2)?,
            }
        };
        let (d1, initial_shear_modulus) = match &mut hyperelastic {
            Hyperelastic::NeoHooke { c10, d1 } => (d1, 2.0 * *c10),
            Hyperelastic::Ogden { mu, d1, .. } => (d1, *mu),
        };
        if *d1 < 1e-30 {
            *d1 = (0.1 / initial_shear_modulus).max(1e-30);
            self.diagnostics.push(card.warning(format_args!(
                "*HYPERELASTIC: default value D1 = {d1:.4e} was used for the compressibility \
                 coefficient, which corresponds to a Poisson coefficient in the initial state \
                 of 0.475"
            )));
        }
        self.set_rubber_law(card, LawDefinition::Hyperelastic(hyperelastic))
    }

    /// `*HYPERFOAM, N=2` with `mu1, alpha1, mu2, alpha2, nu1, nu2` and an optional
    /// temperature. Every other order is unsupported.
    pub(super) fn read_hyperfoam(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["N"])?;
        // hyperfoams.f: N=1 without the parameter.
        check_order(card, "*HYPERFOAM", "1", "2")?;
        let data = constants(card, "*HYPERFOAM, N=2", 6)?;
        let term = |index: usize| -> Result<HyperfoamTerm> {
            Ok(HyperfoamTerm {
                mu: data.real(2 * index)?,
                alpha: data.real(2 * index + 1)?,
                nu: data.real(4 + index)?,
            })
        };
        let hyperfoam = Hyperfoam {
            terms: [term(0)?, term(1)?],
        };
        self.set_rubber_law(card, LawDefinition::Hyperfoam(hyperfoam))
    }

    fn set_rubber_law(&mut self, card: &Card, law: LawDefinition) -> Result<()> {
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error(format!("{} outside *MATERIAL", card.keyword)))?;
        material.replace_law(Some(law));
        self.history.nonlinear_material(Some(true));
        self.diagnostics.push(Diagnostic::Info(format!(
            " *INFO reading {}: nonlinear geometric\n       effects are turned on\n",
            card.keyword
        )));
        Ok(())
    }
}

/// Fails unless the order `N=` of the card `name` (`default` without the parameter) is
/// `supported`.
fn check_order(card: &Card, name: &str, default: &str, supported: &str) -> Result<()> {
    let order = match card.params.iter().find(|p| p.name == "N") {
        Some(n) => n.value.as_deref().unwrap_or(""),
        None => default,
    };
    if order == supported {
        return Ok(());
    }
    Err(card.error(format!(
        "unsupported {name}, N={order} (only N={supported} is supported)"
    )))
}

/// The one data line of a card `name` with `count` constants and an optional temperature.
fn constants<'a>(card: &'a Card, name: &str, count: usize) -> Result<&'a DataLine> {
    let [data] = card.data.as_slice() else {
        return Err(card.error(format!(
            "{name} needs exactly one data line (temperature tables are unsupported)"
        )));
    };
    if data.fields.len() > count + 1 {
        return Err(data.error(format!(
            "expected the {count} constants of {name} and a temperature"
        )));
    }
    Ok(data)
}
