//! `*MOHR COULOMB` and `*MOHR COULOMB HARDENING` (ccx mohrcoulombs.f,
//! mohrcoulombhardenings.f). Both make every step nonlinear.

use super::DeckReader;
use super::cards::Card;
use super::materials::read_hardening_curve;
use crate::error::Result;
use crate::model::{Elastic, LawDefinition, MohrCoulomb};

impl DeckReader {
    /// `*MOHR COULOMB`: one line `friction angle, dilation angle[, temperature]`, in degrees,
    /// after the isotropic `*ELASTIC` of the material. ccx takes any angles; the ones its
    /// routine cannot be evaluated with are an error here.
    pub(super) fn read_mohr_coulomb(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*MOHR COULOMB outside *MATERIAL"))?;
        let Some(LawDefinition::Elastic(Elastic::Isotropic(elastic))) = material.law else {
            return Err(
                card.error("*MOHR COULOMB must follow the isotropic *ELASTIC of its material")
            );
        };
        let [data] = card.data.as_slice() else {
            return Err(card.error(
                "*MOHR COULOMB needs exactly one data line (temperature tables are unsupported)",
            ));
        };
        let (friction_angle, dilation_angle) = (data.real(0)?, data.real(1)?);
        if friction_angle <= 0.0 || friction_angle >= 90.0 {
            return Err(
                data.error("the friction angle of *MOHR COULOMB must lie between 0 and 90 degrees")
            );
        }
        if dilation_angle <= -90.0 || dilation_angle >= 90.0 {
            return Err(data
                .error("the dilation angle of *MOHR COULOMB must lie between -90 and 90 degrees"));
        }
        material.law = Some(LawDefinition::MohrCoulomb(MohrCoulomb {
            elastic,
            friction_angle,
            dilation_angle,
            cohesion: Vec::new(),
        }));
        self.history.nonlinear_material(None);
        Ok(())
    }

    /// `*MOHR COULOMB HARDENING`: lines `cohesion, equivalent plastic strain[, temperature]`
    /// after the `*MOHR COULOMB` of the material.
    pub(super) fn read_mohr_coulomb_hardening(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let law = self.model.materials.last_mut().map(|m| &mut m.law);
        let Some(Some(LawDefinition::MohrCoulomb(mohr_coulomb))) = law else {
            return Err(
                card.error("*MOHR COULOMB HARDENING must follow the *MOHR COULOMB of its material")
            );
        };
        mohr_coulomb.cohesion = read_hardening_curve(card, "*MOHR COULOMB HARDENING")?;
        self.history.nonlinear_material(None);
        Ok(())
    }
}
