//! `*PRE-TENSION SECTION`.

use super::DeckReader;
use super::cards::Card;
use super::steps::unit_vector;
use crate::constraints::cut_along;
use crate::error::Result;

impl DeckReader {
    /// `*PRE-TENSION SECTION, SURFACE=, NODE=` with at most one line, the normal (ccx
    /// pretensionsections.f).
    pub(super) fn read_pretension_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["SURFACE", "NODE"])?;
        let name = card.required_param("SURFACE")?;
        let faces = self.model.surfaces.get(name).cloned();
        let faces = faces
            .ok_or_else(|| card.error(format!("surface {name} of element faces is not defined")))?;
        let reference = self.reference_node(card, "NODE", "NODE")?;
        self.check_constraint_node(reference, "the pre-tension section")
            .map_err(|message| card.error(message))?;
        let normal = match card.data.as_slice() {
            [] => None,
            [line] => Some(unit_vector(
                line,
                0,
                "the normal of a *PRE-TENSION SECTION must not be zero",
            )?),
            _ => {
                return Err(
                    card.error("*PRE-TENSION SECTION takes at most one data line, the normal")
                );
            }
        };
        cut_along(
            &mut self.model,
            &mut self.equations,
            &faces,
            normal,
            reference,
        )
        .map_err(|message| card.error(message))
    }
}
