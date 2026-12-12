//! `*PRE-TENSION SECTION`.

use std::collections::HashMap;

use super::DeckReader;
use super::cards::Card;
use super::steps::unit_vector;
use crate::constraints::{cut_along, tie_ends};
use crate::elements::Family;
use crate::error::Result;
use crate::model::{ElementId, NodeId, shift_after};

impl DeckReader {
    /// `*PRE-TENSION SECTION, SURFACE= or ELEMENT=, NODE=` with at most one line, the normal
    /// (ccx pretensionsections.f). `ELEMENT=` names a B31 element, which the section replaces.
    pub(super) fn read_pretension_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["SURFACE", "ELEMENT", "NODE"])?;
        let reference = self.pretension_reference(card)?;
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
        match (card.param("SURFACE"), card.param("ELEMENT")) {
            (Some(surface), None) => self.cut_surface(card, surface, normal, reference),
            (None, Some(element)) => self.replace_beam(card, element, normal, reference),
            _ => Err(card
                .error("*PRE-TENSION SECTION takes either SURFACE= or ELEMENT=, and one of them")),
        }
    }

    /// `NODE=`: a node, or a node set with one node.
    fn pretension_reference(&self, card: &Card) -> Result<NodeId> {
        let value = card.required_param("NODE")?;
        if value.parse::<i64>().is_ok() {
            return self.reference_node(card, "NODE", "NODE");
        }
        let nodes = self.model.node_sets.get(value);
        let nodes = nodes.ok_or_else(|| card.error(format!("node set {value} is not defined")))?;
        match nodes.as_slice() {
            [node] => Ok(*node),
            _ => Err(card.error(format!(
                "node set {value} of NODE= must hold one node, but holds {}",
                nodes.len()
            ))),
        }
    }

    fn cut_surface(
        &mut self,
        card: &Card,
        name: &str,
        normal: Option<[f64; 3]>,
        reference: NodeId,
    ) -> Result<()> {
        let faces = self.model.surfaces.get(name).cloned();
        let faces = faces
            .ok_or_else(|| card.error(format!("surface {name} of element faces is not defined")))?;
        cut_along(
            &mut self.model,
            &mut self.equations,
            &faces,
            normal,
            reference,
        )
        .map_err(|message| card.error(message))
    }

    /// Takes the B31 element out of the model and ties its ends instead, as ccx does.
    fn replace_beam(
        &mut self,
        card: &Card,
        value: &str,
        normal: Option<[f64; 3]>,
        reference: NodeId,
    ) -> Result<()> {
        let id = self.pretension_element(card, value)?;
        let element = self.model.structural_element(id);
        let ends = match element {
            Some(element) if element.spec.label.starts_with("B31") => {
                [element.nodes[0], element.nodes[1]]
            }
            _ => {
                return Err(card.error(format!(
                    "element {id} of ELEMENT= is not a B31 element, which a pre-tension \
                     section needs"
                )));
            }
        };
        for node in ends {
            self.check_constraint_node(node, "the pre-tension section")
                .map_err(|message| card.error(message))?;
        }
        let model = &self.model;
        tie_ends(model, &mut self.equations, ends, normal, reference)
            .map_err(|message| card.error(message))?;
        self.remove_element(id);
        Ok(())
    }

    /// `ELEMENT=`: an element, or an element set with one element.
    fn pretension_element(&self, card: &Card, value: &str) -> Result<ElementId> {
        if let Ok(id) = value.parse::<ElementId>() {
            if !self.model.has_element(id) {
                return Err(card.error(format!("element {id} of ELEMENT= is not defined")));
            }
            return Ok(id);
        }
        let ids = self.model.element_sets.get(value);
        let ids = ids.ok_or_else(|| card.error(format!("element set {value} is not defined")))?;
        match ids.as_slice() {
            [id] => Ok(*id),
            _ => Err(card.error(format!(
                "element set {value} of ELEMENT= must hold one element, but holds {}",
                ids.len()
            ))),
        }
    }

    /// Takes the element out of the model and of what the reader keeps of it.
    fn remove_element(&mut self, id: ElementId) {
        let Some(index) = self.model.remove_element(id) else {
            return;
        };
        let distributed = std::mem::take(&mut self.distributed_elements);
        self.distributed_elements = shift_after(distributed, index);
        let nodal = std::mem::take(&mut self.with_nodal_thickness);
        self.with_nodal_thickness = shift_after(nodal, index);
        let rotating = self.model.structural_elements.values();
        let rotating = rotating.filter(|e| matches!(e.spec.family, Family::Shell | Family::Beam));
        let mut nodes = HashMap::new();
        for element in rotating {
            nodes.extend(
                element
                    .nodes
                    .iter()
                    .map(|&node| (node, element.spec.family)),
            );
        }
        self.rotating_nodes = nodes;
    }
}
