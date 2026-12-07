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

    /// `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR` with one line `slope[, tension value,
    /// clearance]`; ccx uses the last two for node-to-surface contact only.
    pub(super) fn read_surface_behavior(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PRESSURE-OVERCLOSURE"])?;
        let interaction = self
            .model
            .surface_interactions
            .last_mut()
            .ok_or_else(|| card.error("*SURFACE BEHAVIOR outside *SURFACE INTERACTION"))?;
        let kind = card.required_param("PRESSURE-OVERCLOSURE")?;
        if kind != "LINEAR" {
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
        interaction.behavior = Some(PressureOverclosure::Linear { slope });
        Ok(())
    }

    /// `*FRICTION` with data lines `friction coefficient, stick slope`; as in ccx the last
    /// line counts.
    pub(super) fn read_friction(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let interaction = self
            .model
            .surface_interactions
            .last_mut()
            .ok_or_else(|| card.error("*FRICTION outside *SURFACE INTERACTION"))?;
        let data = card.data.last().ok_or_else(|| {
            card.error("*FRICTION needs a data line: friction coefficient, stick slope")
        })?;
        let coefficient = data.real(0)?;
        if coefficient <= 0.0 {
            return Err(data.error("friction coefficient must be strictly positive"));
        }
        let stick_slope = data.real(1)?;
        if stick_slope <= 0.0 {
            // ccx then takes half the first constant of the first material, with a warning.
            return Err(data.error(
                "*FRICTION needs a positive stick slope; ccx's default stick slope is not \
                 supported",
            ));
        }
        interaction.friction = Some(Friction {
            coefficient,
            stick_slope,
        });
        Ok(())
    }

    /// `*CONTACT PAIR, INTERACTION=, TYPE=SURFACE TO SURFACE` with one line `slave surface,
    /// master surface`.
    pub(super) fn read_contact_pair(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["INTERACTION", "TYPE"])?;
        let kind = card.required_param("TYPE")?;
        if kind != "SURFACETOSURFACE" {
            return Err(card.error(format!("unsupported *CONTACT PAIR TYPE={kind}")));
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
