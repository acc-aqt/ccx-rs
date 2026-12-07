//! The contact cards: `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR`, `*FRICTION` and
//! `*CONTACT PAIR` (ccx surfaceinteractions.f, surfacebehaviors.f, frictions.f,
//! contactpairs.f). All four stand before the first step.

use super::DeckReader;
use super::cards::{Card, parse_fortran_real};
use crate::error::{Error, Result};
use crate::model::{
    Adjust, ContactFormulation, ContactPair, Elastic, Friction, LawDefinition, Model,
    PressureOverclosure, Procedure, Step, SurfaceInteraction,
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
            friction: None,
        });
        Ok(())
    }

    /// `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR` or `TIED` with one line `slope[,
    /// tension value, clearance]`; ccx uses the last two for node-to-surface contact only.
    /// `HARD` is the same as `LINEAR`, and without a positive slope the slope is ccx's default.
    /// `PRESSURE-OVERCLOSURE=EXPONENTIAL` has one line `c0, p0`.
    pub(super) fn read_surface_behavior(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PRESSURE-OVERCLOSURE"])?;
        if self.model.surface_interactions.is_empty() {
            return Err(card.error("*SURFACE BEHAVIOR outside *SURFACE INTERACTION"));
        }
        let kind = card.required_param("PRESSURE-OVERCLOSURE")?;
        match kind {
            "LINEAR" | "TIED" => {}
            "EXPONENTIAL" => {
                let behavior = exponential_behavior(card)?;
                let interaction = self.model.surface_interactions.last_mut();
                interaction.expect("checked above").behavior = Some(behavior);
                return Ok(());
            }
            "HARD" => self.diagnostics.push(card.warning(
                "*SURFACE BEHAVIOR: PRESSURE-OVERCLOSURE=HARD is reduced to linear behaviour, \
                 as in ccx 2.24",
            )),
            kind => return Err(card.error(format!("unsupported PRESSURE-OVERCLOSURE={kind}"))),
        }
        let (mut slope, mut tension, mut clearance) = (0.0, 0.0, 0.0);
        if let Some(data) = card.data.first() {
            slope = data.real(0)?;
            tension = data.real(1)?;
            clearance = data.real(2)?;
        }
        if slope <= 0.0 {
            slope = self.default_slope(card)?;
            self.diagnostics.push(card.warning(format!(
                "*SURFACE BEHAVIOR: the slope must be strictly positive; as in ccx 2.24, 50 \
                 times the first elastic constant of the first material is used: {slope}"
            )));
        }
        // ccx: a clearance constant that is missing or not positive is 1e-3; a tension
        // value that is, the first elastic constant of the first material over 70000.
        let behavior = match kind {
            "TIED" => PressureOverclosure::Tied { slope },
            _ => PressureOverclosure::Linear {
                slope,
                tension: (tension > 0.0).then_some(tension),
                clearance: if clearance > 0.0 { clearance } else { 1e-3 },
            },
        };
        let interaction = self.model.surface_interactions.last_mut();
        interaction.expect("checked above").behavior = Some(behavior);
        Ok(())
    }

    /// `*FRICTION` with lines `friction coefficient, stick slope`, of which the last one
    /// decides (ccx frictions.f).
    pub(super) fn read_friction(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let interaction = self
            .model
            .surface_interactions
            .last_mut()
            .ok_or_else(|| card.error("*FRICTION outside *SURFACE INTERACTION"))?;
        if card.data.is_empty() {
            return Err(
                card.error("*FRICTION needs a data line: friction coefficient, stick slope")
            );
        }
        for data in &card.data {
            let friction = Friction {
                coefficient: data.real(0)?,
                stick_slope: data.real(1)?,
            };
            if friction.coefficient <= 0.0 {
                return Err(data.error("*FRICTION: friction coefficient must be strictly positive"));
            }
            // ccx replaces a stick slope that is not positive by half the first constant of
            // the first material, with a warning.
            if friction.stick_slope <= 0.0 {
                return Err(data.error(
                    "*FRICTION needs a positive stick slope; ccx's default stick slope is not \
                     supported",
                ));
            }
            interaction.friction = Some(friction);
        }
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

    /// `*CONTACT PAIR, INTERACTION=, TYPE=SURFACE TO SURFACE[, ADJUST=][, SMALL SLIDING]` or
    /// `*CONTACT PAIR, INTERACTION=, TYPE=NODE TO SURFACE` with a line `slave surface, master
    /// surface` per contact pair.
    pub(super) fn read_contact_pair(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["INTERACTION", "TYPE", "ADJUST", "SMALLSLIDING"])?;
        let formulation = match card.param("TYPE").filter(|kind| !kind.is_empty()) {
            Some("SURFACETOSURFACE") => ContactFormulation::SurfaceToSurface,
            Some("NODETOSURFACE") => ContactFormulation::NodeToSurface,
            Some(kind) => return Err(card.error(format!("unsupported *CONTACT PAIR TYPE={kind}"))),
            None => {
                return Err(card.error(
                    "*CONTACT PAIR needs TYPE=: ccx 2.24 has no default and stops with \"no \
                     TYPE specified\"",
                ));
            }
        };
        let name = card.param("INTERACTION").unwrap_or_default();
        let interactions = &self.model.surface_interactions;
        let found = interactions.iter().position(|i| i.name == name);
        // ccx has one formulation for all pairs of a model: that of the last card.
        if (self.model.contact_pairs.iter()).any(|pair| pair.formulation != formulation) {
            return Err(card
                .error("*CONTACT PAIR cards with different TYPE= in one deck are not supported"));
        }
        let node_to_surface = formulation == ContactFormulation::NodeToSurface;
        let has = |name: &str| card.params.iter().any(|p| p.name == name);
        if node_to_surface {
            for (name, parameter) in [("ADJUST", "ADJUST="), ("SMALLSLIDING", "SMALL SLIDING")] {
                if has(name) {
                    return Err(card.error(format!(
                        "{parameter} with TYPE=NODE TO SURFACE is not supported"
                    )));
                }
            }
        }
        if has("SMALLSLIDING") {
            self.diagnostics.push(card.warning(
                "*CONTACT PAIR: SMALL SLIDING has no effect with TYPE=SURFACE TO SURFACE, as in \
                 ccx 2.24",
            ));
        }
        let name = card.required_param("INTERACTION")?;
        let interaction = found
            .ok_or_else(|| card.error(format!("surface interaction {name} is not defined")))?;
        let SurfaceInteraction {
            behavior, friction, ..
        } = &interactions[interaction];
        match (behavior, friction) {
            (None, _) => {
                return Err(card.error(format!(
                    "surface interaction {name} has no *SURFACE BEHAVIOR"
                )));
            }
            (Some(PressureOverclosure::Tied { .. }), None) => {
                return Err(card.error(format!(
                    "surface interaction {name}: for contact with PRESSURE-OVERCLOSURE=TIED a \
                     stick slope using the *FRICTION card is mandatory"
                )));
            }
            _ => {}
        }
        check_behavior(
            card,
            formulation,
            behavior.expect("checked above"),
            friction.is_some(),
        )?;
        let adjust = self.adjust_of(card)?;
        if card.data.is_empty() {
            return Err(
                card.error("*CONTACT PAIR needs a data line: slave surface, master surface")
            );
        }
        for data in &card.data {
            let nodal = |name: &str| self.model.node_surfaces.contains_key(name);
            let surface = |index: usize, role: &str, nodes_allowed: bool| {
                let name = data.field(index);
                if self.model.surfaces.contains_key(name) || (nodes_allowed && nodal(name)) {
                    Ok(name.to_string())
                } else if nodal(name) {
                    Err(data.error(format!(
                        "{role} surface {name} is not a surface of element faces"
                    )))
                } else {
                    Err(data.error(format!("surface {name} is not defined")))
                }
            };
            let pair = ContactPair {
                interaction,
                formulation,
                slave: surface(0, "slave", node_to_surface)?,
                master: surface(1, "master", false)?,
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

/// ccx surfacebehaviors.f, exponential.
fn exponential_behavior(card: &Card) -> Result<PressureOverclosure> {
    let [data] = card.data.as_slice() else {
        return Err(card.error(
            "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=EXPONENTIAL needs one data line: c0, p0",
        ));
    };
    let clearance = data.real(0)?;
    let pressure = data.real(1)?;
    if clearance <= 0.0 {
        return Err(data.error("*SURFACE BEHAVIOR: c0 must exceed zero"));
    }
    if pressure < 0.0 {
        return Err(data.error("*SURFACE BEHAVIOR: p0 must not be smaller than zero"));
    }
    Ok(PressureOverclosure::Exponential {
        clearance,
        pressure,
    })
}

/// What a formulation takes of a pressure-overclosure and of `*FRICTION`.
fn check_behavior(
    card: &Card,
    formulation: ContactFormulation,
    behavior: PressureOverclosure,
    friction: bool,
) -> Result<()> {
    match (formulation, behavior) {
        // ccx has no tied behaviour in its node-to-surface contact: such a pair would carry
        // nothing.
        (ContactFormulation::NodeToSurface, PressureOverclosure::Tied { .. }) => {
            Err(card
                .error("PRESSURE-OVERCLOSURE=TIED needs TYPE=SURFACE TO SURFACE on *CONTACT PAIR"))
        }
        (ContactFormulation::NodeToSurface, _) if friction => {
            Err(card.error("*FRICTION with TYPE=NODE TO SURFACE is not supported"))
        }
        (ContactFormulation::SurfaceToSurface, PressureOverclosure::Exponential { .. }) => {
            Err(card.error(
                "PRESSURE-OVERCLOSURE=EXPONENTIAL with TYPE=SURFACE TO SURFACE is not supported",
            ))
        }
        // ccx takes the first elastic constant of the first material over 70000 instead.
        (ContactFormulation::NodeToSurface, PressureOverclosure::Linear { tension: None, .. }) => {
            Err(card.error(
                "node-to-surface contact needs the tension value of the linear \
                 *SURFACE BEHAVIOR (its second constant); ccx's default is not supported",
            ))
        }
        _ => Ok(()),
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

#[cfg(test)]
mod tests {
    use crate::input::{DeckSource, read_deck};
    use crate::model::Friction;

    #[test]
    fn friction_belongs_to_the_interaction_it_follows_and_its_last_line_counts() {
        let deck = "*NODE\n1,0,0,0\n*SURFACE INTERACTION,NAME=SMOOTH\n\
                    *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n\
                    *SURFACE INTERACTION,NAME=ROUGH\n*FRICTION\n0.1,2.e4\n0.2,1.e5\n\
                    *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n*STEP\n*STATIC\n\
                    *END STEP\n";
        let source = DeckSource::in_memory([("job.inp", deck)]);
        let model = read_deck(&source, "job.inp", &mut Vec::new())
            .expect("deck reads")
            .model;

        let friction: Vec<_> = model
            .surface_interactions
            .iter()
            .map(|interaction| interaction.friction)
            .collect();
        assert_eq!(
            friction,
            [
                None,
                Some(Friction {
                    coefficient: 0.2,
                    stick_slope: 1.0e5
                })
            ]
        );
    }
}
