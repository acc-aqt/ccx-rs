//! The contact cards: `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR`, `*FRICTION` and
//! `*CONTACT PAIR` (ccx surfaceinteractions.f, surfacebehaviors.f, frictions.f,
//! contactpairs.f). All four stand before the first step.

use super::DeckReader;
use super::cards::Card;
use crate::error::{Error, Result};
use crate::model::{
    ContactPair, Friction, Model, PressureOverclosure, Procedure, Step, SurfaceInteraction,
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
    pub(super) fn read_surface_behavior(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PRESSURE-OVERCLOSURE"])?;
        let interaction = self
            .model
            .surface_interactions
            .last_mut()
            .ok_or_else(|| card.error("*SURFACE BEHAVIOR outside *SURFACE INTERACTION"))?;
        let kind = card.required_param("PRESSURE-OVERCLOSURE")?;
        if !matches!(kind, "LINEAR" | "TIED") {
            return Err(card.error(format!("unsupported PRESSURE-OVERCLOSURE={kind}")));
        }
        // ccx replaces a missing or non-positive slope by 50 times the first constant of the
        // first material, with a warning.
        let no_slope = || {
            card.error(
                "*SURFACE BEHAVIOR needs one data line with a positive slope; ccx's default \
                 slope is not supported",
            )
        };
        let [data] = card.data.as_slice() else {
            return Err(no_slope());
        };
        let slope = data.real(0)?;
        data.real(1)?;
        data.real(2)?;
        if slope <= 0.0 {
            return Err(no_slope());
        }
        interaction.behavior = Some(match kind {
            "TIED" => PressureOverclosure::Tied { slope },
            _ => PressureOverclosure::Linear { slope },
        });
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

    /// `*CONTACT PAIR, INTERACTION=, TYPE=SURFACE TO SURFACE` with one line `slave surface,
    /// master surface`.
    pub(super) fn read_contact_pair(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["INTERACTION", "TYPE"])?;
        let kind = card.required_param("TYPE")?;
        let surface_to_surface = kind == "SURFACETOSURFACE";
        let name = card.param("INTERACTION").unwrap_or_default();
        let interactions = &self.model.surface_interactions;
        let found = interactions.iter().position(|i| i.name == name);
        let tied = found.is_some_and(|i| {
            matches!(
                interactions[i].behavior,
                Some(PressureOverclosure::Tied { .. })
            )
        });
        // ccx has no tied behaviour in its node-to-surface contact: such a pair would carry
        // nothing.
        if tied && !surface_to_surface {
            return Err(card.error(
                "PRESSURE-OVERCLOSURE=TIED needs TYPE=SURFACE TO SURFACE on *CONTACT PAIR",
            ));
        }
        if !surface_to_surface {
            return Err(card.error(format!("unsupported *CONTACT PAIR TYPE={kind}")));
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
            (Some(PressureOverclosure::Linear { .. }), Some(_)) => {
                return Err(card.error(format!(
                    "surface interaction {name}: *FRICTION with a PRESSURE-OVERCLOSURE other \
                     than TIED is not supported"
                )));
            }
            _ => {}
        }
        let [data] = card.data.as_slice() else {
            return Err(card.error(match card.data.len() {
                0 => "*CONTACT PAIR needs a data line: slave surface, master surface",
                _ => "more than one contact pair is not supported",
            }));
        };
        if !self.model.contact_pairs.is_empty() {
            return Err(card.error("more than one contact pair is not supported"));
        }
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
        };
        self.model.contact_pairs.push(pair);
        self.history.contact_pair();
        Ok(())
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
