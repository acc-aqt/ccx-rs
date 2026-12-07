//! The contact cards: `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR` and `*CONTACT PAIR` (ccx
//! surfaceinteractions.f, surfacebehaviors.f, contactpairs.f). All three stand before the
//! first step.

use super::DeckReader;
use super::cards::Card;
use crate::error::{Error, Result};
use crate::model::{
    ContactFormulation, ContactPair, Model, PressureOverclosure, Procedure, Step,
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
    /// clearance]`, of which ccx uses the last two for node-to-surface contact only, or
    /// `PRESSURE-OVERCLOSURE=EXPONENTIAL` with one line `c0, p0`.
    pub(super) fn read_surface_behavior(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PRESSURE-OVERCLOSURE"])?;
        let interaction = self
            .model
            .surface_interactions
            .last_mut()
            .ok_or_else(|| card.error("*SURFACE BEHAVIOR outside *SURFACE INTERACTION"))?;
        let behavior = match card.required_param("PRESSURE-OVERCLOSURE")? {
            "LINEAR" => linear_behavior(card)?,
            "EXPONENTIAL" => exponential_behavior(card)?,
            kind => return Err(card.error(format!("unsupported PRESSURE-OVERCLOSURE={kind}"))),
        };
        interaction.behavior = Some(behavior);
        Ok(())
    }

    /// `*CONTACT PAIR, INTERACTION=, TYPE=SURFACE TO SURFACE` or `TYPE=NODE TO SURFACE` with
    /// one line `slave surface, master surface`.
    pub(super) fn read_contact_pair(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["INTERACTION", "TYPE"])?;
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
        let name = card.required_param("INTERACTION")?;
        let interactions = &self.model.surface_interactions;
        let interaction = interactions
            .iter()
            .position(|i| i.name == name)
            .ok_or_else(|| card.error(format!("surface interaction {name} is not defined")))?;
        let Some(behavior) = interactions[interaction].behavior else {
            return Err(card.error(format!(
                "surface interaction {name} has no *SURFACE BEHAVIOR"
            )));
        };
        check_behavior(card, formulation, behavior)?;
        let [data] = card.data.as_slice() else {
            return Err(card.error(match card.data.len() {
                0 => "*CONTACT PAIR needs a data line: slave surface, master surface",
                _ => "more than one contact pair is not supported",
            }));
        };
        if !self.model.contact_pairs.is_empty() {
            return Err(card.error("more than one contact pair is not supported"));
        }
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
            slave: surface(0, "slave", formulation == ContactFormulation::NodeToSurface)?,
            master: surface(1, "master", false)?,
        };
        self.model.contact_pairs.push(pair);
        self.history.contact_pair();
        Ok(())
    }
}

/// ccx surfacebehaviors.f, linear: a missing or non-positive slope becomes 50 times the first
/// constant of the first material, a missing or non-positive tension value that constant
/// over 70000 and a missing or non-positive clearance constant 1e-3.
fn linear_behavior(card: &Card) -> Result<PressureOverclosure> {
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
    let tension = data.real(1)?;
    let clearance = data.real(2)?;
    if slope <= 0.0 {
        return Err(no_slope());
    }
    Ok(PressureOverclosure::Linear {
        slope,
        tension: (tension > 0.0).then_some(tension),
        clearance: if clearance > 0.0 { clearance } else { 1e-3 },
    })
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

/// What a formulation takes of a pressure-overclosure.
fn check_behavior(
    card: &Card,
    formulation: ContactFormulation,
    behavior: PressureOverclosure,
) -> Result<()> {
    match (formulation, behavior) {
        (ContactFormulation::SurfaceToSurface, PressureOverclosure::Exponential { .. }) => {
            Err(card.error(
                "PRESSURE-OVERCLOSURE=EXPONENTIAL with TYPE=SURFACE TO SURFACE is not supported",
            ))
        }
        // ccx takes the first constant of the first material over 70000 instead.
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
