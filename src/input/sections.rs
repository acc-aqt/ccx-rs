//! The sections of shells and beams, `*SHELL SECTION` (also composite) and `*BEAM SECTION`,
//! and the cards that give them values per node: `*NORMAL` and `*NODAL THICKNESS`.

use std::rc::Rc;

use super::cards::{Card, DataLine};
use super::materials::offset_param;
use super::{DeckReader, positive_id};
use crate::elements::{Family, SectionPoints};
use crate::error::Result;
use crate::material::{self, normalized};
use crate::model::{
    BeamSection, BeamShape, CompositeLayer, ElementId, ElementType, ShellOrientation,
};

/// A direction that is shorter is none (beamsections.f).
const SMALLEST_DIRECTION: f64 = 1e-10;

impl DeckReader {
    /// `*NODAL THICKNESS`: one line `node or node set, thickness, second thickness` each, the
    /// second one for beams only; a later one replaces an earlier one.
    pub(super) fn read_nodal_thickness(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        for data in &card.data {
            if data.fields.iter().skip(3).any(|field| !field.is_empty()) {
                return Err(data.error("*NODAL THICKNESS has two thicknesses at most"));
            }
            let second = match data.fields.get(2).filter(|field| !field.is_empty()) {
                Some(_) => Some(data.real(2)?),
                None => None,
            };
            let thickness = (data.real(1)?, second);
            let field = &data.fields[0];
            let nodes = if field.parse::<i64>().is_ok() {
                vec![positive_id(data, 0)?]
            } else {
                let set = self.model.node_sets.get(field);
                set.ok_or_else(|| data.error(format!("node set {field} is not defined")))?
                    .clone()
            };
            for node in nodes {
                if self.model.node(node).is_none() {
                    return Err(data.error(format!("node {node} is not defined")));
                }
                self.nodal_thickness.insert(node, thickness);
            }
        }
        Ok(())
    }

    /// `*NORMAL` (ccx normals.f): lines `element, node, x, y, z` with the normal of a shell at
    /// one of its nodes, or the second direction of the section of a beam; a later one
    /// replaces an earlier one.
    pub(super) fn read_normal(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        for data in &card.data {
            let id = positive_id(data, 0)?;
            let node = positive_id(data, 1)?;
            // ccx takes a missing component as zero.
            let component = |index: usize| match data.fields.get(index) {
                Some(field) if !field.is_empty() => data.real(index),
                _ => Ok(0.0),
            };
            let direction = [data.real(2)?, component(3)?, component(4)?];
            let Some(normal) = normalized(direction) else {
                return Err(data.error("the normal is zero"));
            };
            let Some(&index) = self.model.element_index.get(&id) else {
                return Err(data.error(format!("element {id} is not defined")));
            };
            let element = &self.model.elements[index];
            let label = element.kind.spec().label;
            let Some(local) = element.nodes.iter().position(|&n| n == node) else {
                return Err(data.error(format!("node {node} does not belong to element {id}")));
            };
            match self.model.structural_elements.get_mut(&index) {
                Some(element) if matches!(element.spec.family, Family::Shell | Family::Beam) => {
                    element.given_normals.insert(local, normal);
                }
                Some(other) => {
                    return Err(data.error(format!(
                        "a normal of the {} element {id} is not supported",
                        other.spec.label
                    )));
                }
                None => {
                    return Err(data.error(format!(
                        "a normal of the {label} element {id} is not supported"
                    )));
                }
            }
        }
        Ok(())
    }

    /// Gives the elements whose section has `NODAL THICKNESS` the thickness of their nodes.
    /// The sections and the thicknesses may stand in any order.
    pub(super) fn apply_nodal_thickness(&mut self) -> Result<()> {
        if let Some(card) = self.with_nodal_thickness.values().next()
            && self.model.axisymmetric()
        {
            return Err(card.error(
                "NODAL THICKNESS on a section in a deck with axisymmetric elements is not \
                 supported",
            ));
        }
        for (index, card) in &self.with_nodal_thickness {
            let Some(element) = self.model.structural_elements.get_mut(index) else {
                continue;
            };
            let beam = element.spec.family == Family::Beam;
            let id = self.model.elements[*index].id;
            for (local, node) in element.nodes.iter().enumerate() {
                let (first, second) = self.nodal_thickness.get(node).copied().unwrap_or_default();
                let needed = if beam { 2 } else { 1 };
                let given = [first, second.unwrap_or(0.0)];
                if let Some(number) = (0..needed).find(|&k| given[k] <= 0.0) {
                    let which = ["a positive thickness", "a positive second thickness"][number];
                    return Err(card.error(format!(
                        "node {node} of the {} element {id} needs {which} from *NODAL THICKNESS",
                        element.spec.label
                    )));
                }
                if !beam && second.is_some() {
                    return Err(card.error(format!(
                        "node {node} of the {} element {id} has a second thickness from *NODAL \
                         THICKNESS, which only beams have",
                        element.spec.label
                    )));
                }
                element.thickness[local] = first;
                if beam {
                    element.second_thickness[local] = given[1];
                }
            }
        }
        Ok(())
    }

    /// `*SHELL SECTION` (ccx shellsections.f).
    pub(super) fn read_shell_section(&mut self, card: &Card) -> Result<()> {
        if card.params.iter().any(|p| p.name == "COMPOSITE") {
            self.read_composite_section(card)
        } else {
            self.read_plain_shell_section(card)
        }
    }

    /// `*SHELL SECTION` with one material: one data line with the thickness. With `NODAL
    /// THICKNESS` ccx takes the next line as that data line whatever it is, and ignores it.
    fn read_plain_shell_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[
            "ELSET",
            "MATERIAL",
            "ORIENTATION",
            "OFFSET",
            "NODALTHICKNESS",
        ])?;
        let offset = offset_param(card, "OFFSET")?.unwrap_or(0.0);
        let orientation = self.shell_orientation(card, card.param("ORIENTATION"))?;
        let nodal_thickness = card.params.iter().any(|p| p.name == "NODALTHICKNESS");
        let material = self.section_material(card)?;
        let ids = self.section_elements(card)?;
        let [line] = card.data.as_slice() else {
            return Err(card.error(
                "*SHELL SECTION needs one data line with the thickness, also with NODAL \
                 THICKNESS, where it has no effect",
            ));
        };
        if line.fields.len() != 1 {
            return Err(line.error("the data line of *SHELL SECTION holds the thickness only"));
        }
        let thickness = line.real(0)?;
        if thickness <= 0.0 && !nodal_thickness {
            return Err(line.error(format!("the thickness {thickness} is not positive")));
        }
        let layer = CompositeLayer {
            thickness,
            material,
            orientation,
            axes: None,
        };
        self.give_shell_section(card, &ids, offset, &[layer])?;
        if nodal_thickness {
            let card = Rc::new(card.clone());
            for id in &ids {
                let index = self.model.element_index[id];
                self.with_nodal_thickness.insert(index, Rc::clone(&card));
            }
        }
        Ok(())
    }

    /// `*SHELL SECTION, COMPOSITE`: one data line `thickness, , material, orientation` per
    /// layer, from the bottom up. A layer without an orientation has that of the line before,
    /// the first one that of the card.
    fn read_composite_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET", "COMPOSITE", "ORIENTATION", "OFFSET"])?;
        let offset = offset_param(card, "OFFSET")?.unwrap_or(0.0);
        let mut orientation = self.shell_orientation(card, card.param("ORIENTATION"))?;
        let mut layers = Vec::new();
        for line in &card.data {
            let field = |index: usize| line.fields.get(index).map_or("", String::as_str);
            if !field(1).is_empty() {
                return Err(
                    line.error("the second field of a layer, which ccx ignores, must be blank")
                );
            }
            if line.fields.iter().skip(4).any(|field| !field.is_empty()) {
                return Err(line.error(
                    "the data line of a layer holds the thickness, a blank field, the material \
                     and the orientation only",
                ));
            }
            let thickness = line.real(0)?;
            if thickness <= 0.0 {
                return Err(line.error(format!("the thickness {thickness} is not positive")));
            }
            let material = self
                .material_named(field(2))
                .ok_or_else(|| line.error(format!("material {} is not defined", field(2))))?;
            let named = Some(field(3)).filter(|name| !name.is_empty());
            if named.is_some() {
                orientation = self.shell_orientation(card, named)?;
            }
            layers.push(CompositeLayer {
                thickness,
                material,
                orientation: orientation.clone(),
                axes: None,
            });
        }
        if layers.is_empty() {
            return Err(card.error("*SHELL SECTION, COMPOSITE needs a data line per layer"));
        }
        let ids = self.section_elements(card)?;
        for &id in &ids {
            let spec = self
                .model
                .structural_element(id)
                .map(|element| element.spec);
            if !spec.is_some_and(|spec| ["S6", "S8R"].contains(&spec.label)) {
                return Err(card.error(format!(
                    "*SHELL SECTION: element {id} is not an S6 or S8R element, the only ones \
                     that may be COMPOSITE"
                )));
            }
        }
        self.give_shell_section(card, &ids, offset, &layers)
    }

    /// Gives the shells `ids` a section of `layers`, from the bottom up; of one layer it is an
    /// ordinary shell.
    fn give_shell_section(
        &mut self,
        card: &Card,
        ids: &[ElementId],
        offset: f64,
        layers: &[CompositeLayer],
    ) -> Result<()> {
        let mut composites = ids.iter();
        if let Some(id) = composites.find(|&&id| !self.model.composite_layers(id).is_empty()) {
            // ccx would keep those layers of the first section that the second one lacks.
            return Err(card.error(format!(
                "a second section for the composite shell element {id} is not supported"
            )));
        }
        let thickness = layers.iter().map(|layer| layer.thickness).sum();
        for &id in ids {
            let index = self.model.element_index.get(&id).copied();
            let element = index.and_then(|i| self.model.structural_elements.get_mut(&i));
            let shell = element.filter(|element| element.spec.family == Family::Shell);
            let (Some(index), Some(element)) = (index, shell) else {
                return Err(card.error(format!(
                    "*SHELL SECTION: element {id} is not a shell element"
                )));
            };
            element.thickness.fill(thickness);
            element.offset = offset;
            element.orientation = layers[0].orientation.clone();
            if layers.len() > 1 {
                element.layers = layers.to_vec();
            }
            self.with_nodal_thickness.remove(&index);
            self.model.elements[index].material = Some(layers[0].material);
        }
        Ok(())
    }

    /// `*BEAM SECTION` (ccx beamsections.f, beamgeneralsections.f): one data line with the
    /// sizes of the section (see [`section_sizes`]); then the first direction, if it is not -z.
    /// With `NODAL THICKNESS` ccx takes the first data line whatever it is, and ignores it. A
    /// first direction replaces the `*NORMAL` before it.
    pub(super) fn read_beam_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[
            "ELSET",
            "MATERIAL",
            "SECTION",
            "OFFSET1",
            "OFFSET2",
            "NODALTHICKNESS",
        ])?;
        // ccx reads the first four characters; names match exactly here (ADR 0002).
        let shape = match card.required_param("SECTION")? {
            "RECT" => BeamShape::Rectangle,
            "CIRC" => BeamShape::Circle,
            "PIPE" => BeamShape::Pipe,
            "BOX" => BeamShape::Box,
            other => return Err(card.error(format!("unsupported SECTION={other}"))),
        };
        let offsets = [
            offset_param(card, "OFFSET1")?.unwrap_or(0.0),
            offset_param(card, "OFFSET2")?.unwrap_or(0.0),
        ];
        let nodal_thickness = card.params.iter().any(|p| p.name == "NODALTHICKNESS");
        let material = self.section_material(card)?;
        let ids = self.section_elements(card)?;
        let (line, direction) = match card.data.as_slice() {
            [line] => (line, None),
            [line, second] => (line, Some(beam_direction(second)?)),
            _ => {
                return Err(card.error(
                    "*BEAM SECTION needs one data line with the thicknesses and may have \
                     another one with the first direction of the section",
                ));
            }
        };
        let solid = matches!(shape, BeamShape::Rectangle | BeamShape::Circle);
        if nodal_thickness && !solid {
            return Err(card.error(format!(
                "NODAL THICKNESS on a *BEAM SECTION of SECTION={} is not supported",
                card.required_param("SECTION")?
            )));
        }
        let ([thickness, second_thickness], points) = if nodal_thickness {
            ([0.0; 2], SectionPoints::Solid)
        } else {
            section_sizes(shape, line)?
        };
        for id in ids {
            let index = self.model.element_index.get(&id).copied();
            let element = index.and_then(|i| self.model.structural_elements.get_mut(&i));
            let beam = element.filter(|element| element.spec.family == Family::Beam);
            let (Some(index), Some(element)) = (index, beam) else {
                return Err(
                    card.error(format!("*BEAM SECTION: element {id} is not a beam element"))
                );
            };
            if shape == BeamShape::Circle && !element.spec.quadratic() {
                return Err(card.error(format!(
                    "the {} element {id} is a linear beam, which cannot have a circular \
                     section: use B32 or B32R",
                    element.spec.label
                )));
            }
            if points != SectionPoints::Solid {
                if element.spec.label != "B32R" {
                    return Err(card.error(format!(
                        "the {} element {id} cannot have a *BEAM SECTION of SECTION={}: only \
                         B32R can",
                        element.spec.label,
                        card.required_param("SECTION")?
                    )));
                }
                self.model.elements[index].kind = ElementType::C3D20RBeam(points);
            }
            element.thickness.fill(thickness);
            element.second_thickness = vec![second_thickness; element.nodes.len()];
            if direction.is_some() {
                element.given_normals.clear();
            }
            element.beam = Some(BeamSection {
                shape,
                offsets,
                direction: direction.unwrap_or([0.0, 0.0, -1.0]),
            });
            self.model.elements[index].material = Some(material);
            if nodal_thickness {
                self.with_nodal_thickness
                    .insert(index, Rc::new(card.clone()));
            } else {
                self.with_nodal_thickness.remove(&index);
            }
        }
        Ok(())
    }

    /// The orientation with the name `name`, if one is given, for the shells of `card`.
    fn shell_orientation(
        &self,
        card: &Card,
        name: Option<&str>,
    ) -> Result<Option<ShellOrientation>> {
        let Some(name) = name else {
            return Ok(None);
        };
        Ok(Some(ShellOrientation {
            name: name.to_string(),
            axes: self.named_axes(card, name, "a *SHELL SECTION")?,
        }))
    }
}

/// The thicknesses of the solid of a beam section, in its first and second direction, and the
/// points over it, from its data line: of RECT and CIRC the thickness in the first direction
/// and, if it differs, the one in the second; of PIPE the outer radius and the wall thickness;
/// of BOX the sizes a and b in the two directions and the walls t1 to t4
/// (beamgeneralsections.f, beamintscheme.f).
fn section_sizes(shape: BeamShape, line: &DataLine) -> Result<([f64; 2], SectionPoints)> {
    let count = match shape {
        BeamShape::Rectangle | BeamShape::Circle | BeamShape::Pipe => 2,
        BeamShape::Box => 6,
    };
    let mut beyond = line.fields.iter().skip(count);
    if beyond.any(|field| !field.is_empty()) {
        return Err(line.error(format!("this *BEAM SECTION has {count} sizes at most")));
    }
    let given = match shape {
        BeamShape::Rectangle | BeamShape::Circle if line.fields.len() == 1 => 1,
        _ => count,
    };
    let sizes = (0..given)
        .map(|i| line.real(i))
        .collect::<Result<Vec<f64>>>()?;
    if let Some(size) = sizes.iter().find(|&&size| size <= 0.0) {
        return Err(line.error(format!("the size {size} of the section is not positive")));
    }
    Ok(match (shape, sizes.as_slice()) {
        (BeamShape::Pipe, &[radius, wall]) => {
            if wall > radius {
                return Err(line.error(format!(
                    "the wall {wall} of the pipe is thicker than its radius {radius}"
                )));
            }
            let inner_ratio = (radius - wall) / radius;
            ([2.0 * radius; 2], SectionPoints::Pipe { inner_ratio })
        }
        (BeamShape::Box, &[a, b, t1, t2, t3, t4]) => {
            if t1 + t3 >= a || t2 + t4 >= b {
                return Err(line.error("the walls of the box fill it"));
            }
            let walls = [t1, t2, t3, t4];
            ([a, b], SectionPoints::Box { a, b, walls })
        }
        (_, &[thickness]) => ([thickness; 2], SectionPoints::Solid),
        (_, &[thickness, second]) => ([thickness, second], SectionPoints::Solid),
        _ => unreachable!("the sizes are counted"),
    })
}

/// The unit vector on the second data line of a `*BEAM SECTION`.
fn beam_direction(line: &DataLine) -> Result<[f64; 3]> {
    if line.fields.iter().skip(3).any(|field| !field.is_empty()) {
        return Err(line.error("the first direction of a *BEAM SECTION has three components"));
    }
    let direction = [line.real(0)?, line.real(1)?, line.real(2)?];
    material::normalized_at_least(direction, SMALLEST_DIRECTION)
        .ok_or_else(|| line.error("the first direction of the *BEAM SECTION is zero"))
}
