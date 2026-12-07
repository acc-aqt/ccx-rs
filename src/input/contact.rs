//! The contact cards: `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR` and `*CONTACT PAIR` (ccx
//! surfaceinteractions.f, surfacebehaviors.f, contactpairs.f). All three stand before the
//! first step.

use super::DeckReader;
use super::cards::{Card, parse_fortran_real};
use crate::error::{Error, Result};
use crate::model::{
    Adjust, ContactPair, Elastic, LawDefinition, Model, PressureOverclosure, Procedure, Step,
    SurfaceInteraction,
};

impl DeckReader {
    pub(super) fn read_surface_interaction(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME"])?;
        card.expect_no_data()?;
        let name = card.required_param("NAME")?;
        let interactions = &mut self.model.surface_interactions;
        if interactions.iter().any(|i| i.name == name) {
            return Err(card.error(format!("surface interaction {name} is defined twice")));
        }
        interactions.push(SurfaceInteraction {
            name: name.to_string(),
            behavior: None,
        });
        Ok(())
    }

    /// `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR` with one line `slope[, tension value,
    /// clearance]`; ccx uses the last two for node-to-surface contact only. `HARD` is the
    /// same, and without a positive slope the slope is ccx's default.
    pub(super) fn read_surface_behavior(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PRESSURE-OVERCLOSURE"])?;
        if self.model.surface_interactions.is_empty() {
            return Err(card.error("*SURFACE BEHAVIOR outside *SURFACE INTERACTION"));
        }
        match card.required_param("PRESSURE-OVERCLOSURE")? {
            "LINEAR" => {}
            "HARD" => self.diagnostics.push(card.warning(
                "*SURFACE BEHAVIOR: PRESSURE-OVERCLOSURE=HARD is reduced to linear behaviour, \
                 as in ccx 2.24",
            )),
            kind => return Err(card.error(format!("unsupported PRESSURE-OVERCLOSURE={kind}"))),
        }
        let mut slope = 0.0;
        if let Some(data) = card.data.first() {
            slope = data.real(0)?;
            data.real(1)?;
            data.real(2)?;
        }
        if slope <= 0.0 {
            slope = self.default_slope(card)?;
            self.diagnostics.push(card.warning(format!(
                "*SURFACE BEHAVIOR: the slope must be strictly positive; as in ccx 2.24, 50 \
                 times the first elastic constant of the first material is used: {slope}"
            )));
        }
        let interaction = self.model.surface_interactions.last_mut();
        interaction.expect("checked above").behavior = Some(PressureOverclosure::Linear { slope });
        Ok(())
    }

    /// ccx surfacebehaviors.f: `50 * elcon(1,1,1)`, the first constant of the first material
    /// of the deck.
    fn default_slope(&self, card: &Card) -> Result<f64> {
        let no_default = |reason: String| {
            card.error(format!(
                "*SURFACE BEHAVIOR without a positive slope: ccx's default is 50 times the \
                 first elastic constant of the first material, and {reason}"
            ))
        };
        let material = (self.model.materials.first())
            .ok_or_else(|| no_default("the deck has no material".to_string()))?;
        let first_constant = match &material.law {
            Some(LawDefinition::Elastic(Elastic::Isotropic(elastic))) => elastic.youngs_modulus,
            Some(LawDefinition::Elastic(Elastic::Orthotropic(constants))) => constants[0],
            Some(LawDefinition::Elastic(Elastic::Anisotropic(constants))) => constants[0],
            _ => {
                return Err(no_default(format!(
                    "the first material of the deck, {}, is not linear elastic",
                    material.name
                )));
            }
        };
        Ok(50.0 * first_constant)
    }

    /// `*CONTACT PAIR, INTERACTION=, TYPE=SURFACE TO SURFACE[, ADJUST=][, SMALL SLIDING]` with
    /// a line `slave surface, master surface` per contact pair.
    pub(super) fn read_contact_pair(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["INTERACTION", "TYPE", "ADJUST", "SMALLSLIDING"])?;
        let kind = card.required_param("TYPE")?;
        if kind != "SURFACETOSURFACE" {
            return Err(card.error(format!("unsupported *CONTACT PAIR TYPE={kind}")));
        }
        if card.params.iter().any(|p| p.name == "SMALLSLIDING") {
            self.diagnostics.push(card.warning(
                "*CONTACT PAIR: SMALL SLIDING has no effect with TYPE=SURFACE TO SURFACE, as in \
                 ccx 2.24",
            ));
        }
        let name = card.required_param("INTERACTION")?;
        let interactions = &self.model.surface_interactions;
        let interaction = interactions
            .iter()
            .position(|i| i.name == name)
            .ok_or_else(|| card.error(format!("surface interaction {name} is not defined")))?;
        if interactions[interaction].behavior.is_none() {
            return Err(card.error(format!(
                "surface interaction {name} has no *SURFACE BEHAVIOR"
            )));
        }
        let adjust = self.adjust_of(card)?;
        if card.data.is_empty() {
            return Err(
                card.error("*CONTACT PAIR needs a data line: slave surface, master surface")
            );
        }
        for data in &card.data {
            let surface = |index: usize| {
                let name = data.field(index);
                match self.model.surfaces.contains_key(name) {
                    true => Ok(name.to_string()),
                    false => Err(data.error(format!("surface {name} is not defined"))),
                }
            };
            let pair = ContactPair {
                interaction,
                slave: surface(0)?,
                master: surface(1)?,
                adjust: adjust.clone(),
            };
            self.model.contact_pairs.push(pair);
        }
        self.history.contact_pair();
        Ok(())
    }

    /// `ADJUST=`: a distance, or else the name of a node set (ccx contactpairs.f).
    fn adjust_of(&self, card: &Card) -> Result<Option<Adjust>> {
        if !card.params.iter().any(|p| p.name == "ADJUST") {
            return Ok(None);
        }
        let value = card.required_param("ADJUST")?;
        match parse_fortran_real(value) {
            Some(distance) if distance < 0.0 => {
                Err(card.error(format!("unsupported negative ADJUST={value}")))
            }
            Some(distance) => Ok(Some(Adjust::Distance(distance))),
            None if self.model.node_sets.contains_key(value) => {
                Ok(Some(Adjust::NodeSet(value.to_string())))
            }
            None => Err(card.error(format!("adjust node set {value} is not defined"))),
        }
    }
}

/// Contact is solved in `*STATIC` steps only.
pub(super) fn check_steps(model: &Model, steps: &[Step]) -> Result<()> {
    let visco = steps.iter().any(|step| step.procedure == Procedure::Visco);
    if visco && !model.contact_pairs.is_empty() {
        return Err(Error::Model(
            "*CONTACT PAIR in a deck with a *VISCO step is not supported".to_string(),
        ));
    }
    Ok(())
}
