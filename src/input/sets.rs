//! The mesh cards: `*NODE`, `*ELEMENT`, `*NSET`, `*ELSET` and `*SURFACE`.

use std::collections::BTreeMap;

use super::cards::{Card, DataLine};
use super::{DeckReader, positive_id};
use crate::elements::{COUPLING_ELEMENT_LABEL, Family, StructuralSpec};
use crate::error::Result;
use crate::model::{
    CIRCLE_TO_WEDGE, Element, ElementId, ElementType, ExpandedNodes, StructuralElement,
};

/// The thickness of a plane element whose section gives none (gen3delem.f).
pub(super) const DEFAULT_THICKNESS: f64 = 1.0;

/// The angle of the wedge that stands for an axisymmetric element, its thickness in ccx
/// (solidsections.f).
const WEDGE_ANGLE: f64 = 2.0 * std::f64::consts::PI / CIRCLE_TO_WEDGE;

impl DeckReader {
    pub(super) fn read_nodes(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NSET"])?;
        let set = card.param("NSET").map(str::to_string);
        for data in &card.data {
            let id = positive_id(data, 0)?;
            let coords = [data.real(1)?, data.real(2)?, data.real(3)?];
            if self.model.nodes.len() <= id {
                self.model.nodes.resize(id + 1, None);
            }
            self.model.nodes[id] = Some(coords);
            if let Some(set) = &set {
                self.model
                    .node_sets
                    .entry(set.clone())
                    .or_default()
                    .push(id);
            }
        }
        Ok(())
    }

    pub(super) fn read_elements(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["TYPE", "ELSET"])?;
        let label = card.required_param("TYPE")?;
        if label == COUPLING_ELEMENT_LABEL {
            return self.read_coupling_elements(card);
        }
        let structural = StructuralSpec::from_label(label);
        let kind = structural
            .map(|spec| spec.solid)
            .or_else(|| ElementType::from_label(label))
            .ok_or_else(|| card.error(format!("unsupported element type {label}")))?;
        let node_count = structural.map_or(kind.spec().nodes, |spec| spec.nodes);
        let set = card.param("ELSET").map(str::to_string);
        let conflicting = structural.and_then(|spec| self.without_axisymmetric(spec));
        let mut lines = card.data.iter();
        while let Some(first) = lines.next() {
            let id = positive_id(first, 0)?;
            let mut nodes = Vec::with_capacity(node_count);
            let mut current = first;
            let mut field = 1;
            while nodes.len() < node_count {
                if field >= current.fields.len() {
                    current = lines.next().ok_or_else(|| {
                        first.error(format!("element {id} needs {node_count} nodes"))
                    })?;
                    field = 0;
                    continue;
                }
                let node = positive_id(current, field)?;
                if self.model.node(node).is_none() {
                    return Err(current.error(format!("element {id} uses undefined node {node}")));
                }
                nodes.push(node);
                field += 1;
            }
            if self.model.has_element(id) {
                return Err(first.error(format!("element {id} is defined twice")));
            }
            self.model
                .element_index
                .insert(id, self.model.elements.len());
            if let Some(spec) = structural {
                if let Some(other) = conflicting {
                    return Err(first.error(format!(
                        "the {label} element {id} in a deck with {other} elements is not \
                         supported: only plane elements may stand beside axisymmetric ones"
                    )));
                }
                if matches!(spec.family, Family::Shell | Family::Beam) {
                    // elements.f: the default for the output of the whole deck.
                    self.model.expanded_output = true;
                    let families = &mut self.rotating_nodes;
                    families.extend(nodes.iter().map(|&node| (node, spec.family)));
                }
                if spec.family == Family::Truss {
                    // ccx makes the mean rotation of its ends anew in every iteration.
                    self.nonlinear_only.get_or_insert_with(|| {
                        first.error(format!(
                            "the {label} element {id} in a deck with a nonlinear step is not \
                             supported"
                        ))
                    });
                }
                let thickness = if spec.family == Family::Axisymmetric {
                    WEDGE_ANGLE
                } else {
                    DEFAULT_THICKNESS
                };
                let element = StructuralElement {
                    spec,
                    nodes: nodes.clone(),
                    thickness: vec![thickness; node_count],
                    second_thickness: Vec::new(),
                    offset: 0.0,
                    orientation: None,
                    beam: None,
                    layers: Vec::new(),
                    given_normals: BTreeMap::new(),
                    expanded: ExpandedNodes::Layers(Vec::new()),
                };
                let index = self.model.elements.len();
                self.model.structural_elements.insert(index, element);
            }
            self.model.elements.push(Element {
                id,
                kind,
                nodes,
                material: None,
                orientation: None,
            });
            if let Some(set) = &set {
                self.model
                    .element_sets
                    .entry(set.clone())
                    .or_default()
                    .push(id);
            }
        }
        Ok(())
    }

    /// `*ELEMENT, TYPE=DCOUP3D`: one line `element, reference node` per element.
    /// The type of an element read so far that may not stand in one deck with those of type
    /// `spec`: of the two, one is axisymmetric and the other a membrane or a truss.
    fn without_axisymmetric(&self, spec: &StructuralSpec) -> Option<&'static str> {
        let mut read = self.model.structural_elements.values();
        let other = read.find(|read| {
            let (a, b) = (spec.family, read.spec.family);
            (a == Family::Axisymmetric && !b.is_2d()) || (b == Family::Axisymmetric && !a.is_2d())
        })?;
        Some(other.spec.label)
    }

    fn read_coupling_elements(&mut self, card: &Card) -> Result<()> {
        for data in &card.data {
            let id = positive_id(data, 0)?;
            if data.fields.len() != 2 {
                return Err(data.error(format!("element {id} needs 1 node")));
            }
            let node = positive_id(data, 1)?;
            if self.model.node(node).is_none() {
                return Err(data.error(format!("element {id} uses undefined node {node}")));
            }
            if self.model.has_element(id) {
                return Err(data.error(format!("element {id} is defined twice")));
            }
            self.model.coupling_elements.insert(id, node);
            if let Some(set) = card.param("ELSET") {
                let sets = &mut self.model.element_sets;
                sets.entry(set.to_string()).or_default().push(id);
            }
        }
        Ok(())
    }

    /// `*NSET`/`*ELSET` (ccx noelsets.f). Sets are ordered lists with duplicates; re-opening
    /// a set appends; a set name in a data line copies that set's current contents (a
    /// reference to the set itself is ignored).
    pub(super) fn read_set(&mut self, card: &Card, kind: SetKind) -> Result<()> {
        let name_param = kind.parameter();
        card.check_params(&[name_param, "GENERATE"])?;
        let name = card.required_param(name_param)?.to_string();
        let generate = card.params.iter().any(|p| p.name == "GENERATE");
        let mut ids = Vec::new();
        for data in &card.data {
            if generate {
                ids.extend(self.generated_set_ids(data, kind, &name)?);
            } else {
                for index in 0..data.fields.len() {
                    ids.extend(self.listed_set_ids(data, index, kind, &name)?);
                }
            }
        }
        let sets = match kind {
            SetKind::Node => &mut self.model.node_sets,
            SetKind::Element => &mut self.model.element_sets,
        };
        // ccx drops a newly opened set that received no entries.
        if !ids.is_empty() || sets.contains_key(&name) {
            sets.entry(name).or_default().extend(ids);
        }
        Ok(())
    }

    /// A GENERATE line `first, last[, increment=1]`. As in ccx, `last` beyond the highest
    /// id is clamped; element ids inside the range that are not defined are skipped.
    fn generated_set_ids(&self, data: &DataLine, kind: SetKind, set: &str) -> Result<Vec<usize>> {
        let first = positive_id(data, 0)?;
        let last = data.int(1)?;
        let increment = if data.field(2).is_empty() {
            1
        } else {
            data.int(2)?
        };
        let highest = self.highest_id(kind);
        if first > highest {
            return Err(data.error(format!(
                "start value {first} of set {set} exceeds the highest {} id {highest}",
                kind.noun()
            )));
        }
        let increment = usize::try_from(increment)
            .ok()
            .filter(|&inc| inc > 0)
            .ok_or_else(|| data.error(format!("increment of set {set} must be positive")))?;
        let last = usize::try_from(last).unwrap_or(0).min(highest);
        Ok((first..=last)
            .step_by(increment)
            .filter(|&id| kind == SetKind::Node || self.model.has_element(id))
            .collect())
    }

    /// One field of a non-GENERATE line: an id, or else the name of a set of the same kind.
    fn listed_set_ids(
        &self,
        data: &DataLine,
        index: usize,
        kind: SetKind,
        set: &str,
    ) -> Result<Vec<usize>> {
        let field = data.field(index);
        if field.is_empty() {
            return Ok(Vec::new());
        }
        if field.parse::<i64>().is_err() {
            if field == set {
                return Ok(Vec::new());
            }
            let sets = match kind {
                SetKind::Node => &self.model.node_sets,
                SetKind::Element => &self.model.element_sets,
            };
            return sets.get(field).cloned().ok_or_else(|| {
                data.error(format!(
                    "{} set {field} has not been defined yet",
                    kind.noun()
                ))
            });
        }
        let id = positive_id(data, index)?;
        // Node ids up to the highest node id stay in the set even if undefined (ccx prints
        // them with zero results); element sets only hold defined elements.
        let defined = match kind {
            SetKind::Node => id <= self.highest_id(kind),
            SetKind::Element => self.model.has_element(id),
        };
        if !defined {
            return Err(data.error(format!("{} {id} in set {set} is not defined", kind.noun())));
        }
        Ok(vec![id])
    }

    fn highest_id(&self, kind: SetKind) -> usize {
        match kind {
            SetKind::Node => self.model.nodes.len().saturating_sub(1),
            SetKind::Element => {
                let model = &self.model;
                let ids = model
                    .element_index
                    .keys()
                    .chain(model.coupling_elements.keys());
                ids.copied().max().unwrap_or(0)
            }
        }
    }

    pub(super) fn read_surface(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME", "TYPE"])?;
        let name = card.required_param("NAME")?.to_string();
        match card.param("TYPE") {
            None | Some("ELEMENT") => {}
            Some("NODE") => return self.read_node_surface(card, name),
            Some(kind) => return Err(card.error(format!("unsupported *SURFACE TYPE={kind}"))),
        }
        let mut faces = Vec::new();
        for data in &card.data {
            let label = data.field(1);
            let face = label
                .strip_prefix('S')
                .and_then(|digit| digit.parse::<usize>().ok())
                .ok_or_else(|| data.error(format!("unsupported surface face label {label}")))?;
            for id in self.any_target_elements(data)? {
                self.check_surface_face(data, id, face)?;
                faces.push((id, face));
            }
        }
        // A repeated *SURFACE with the same name extends it (ccx surfaces.f).
        self.model.surfaces.entry(name).or_default().extend(faces);
        Ok(())
    }

    /// Face n of a plane strain or axisymmetric element is its edge n (ccx surfaces.f). Face n
    /// of a shell is face n of the solid that its expansion makes: 1 the bottom, 2 the top
    /// and 3 on its edges. The other structural elements have no faces for a surface.
    fn check_surface_face(&self, data: &DataLine, id: ElementId, face: usize) -> Result<()> {
        if self.is_shell(id) {
            return self.check_face(data, id, face);
        }
        let element = self.model.structural_element(id);
        let takes_faces = |e: &&StructuralElement| {
            matches!(e.spec.family, Family::PlaneStrain | Family::Axisymmetric)
        };
        match element.filter(takes_faces) {
            Some(element) if !(1..=element.spec.vertices).contains(&face) => Err(data.error(
                format!("the {} element {id} has no edge {face}", element.spec.label),
            )),
            Some(_) => Ok(()),
            None => {
                self.check_all_solid(data, &[id])?;
                self.check_face(data, id, face)
            }
        }
    }

    /// `*SURFACE, TYPE=NODE`: one node or node set per line (ccx surfaces.f).
    fn read_node_surface(&mut self, card: &Card, name: String) -> Result<()> {
        let mut nodes = Vec::new();
        for data in &card.data {
            if data.fields.iter().skip(1).any(|field| !field.is_empty()) {
                return Err(data.error("*SURFACE, TYPE=NODE: only one entry per line allowed"));
            }
            let field = data.field(0);
            if field.parse::<i64>().is_err() {
                let set = self.model.node_sets.get(field).ok_or_else(|| {
                    data.error(format!("node set {field} has not been defined yet"))
                })?;
                nodes.extend(set);
                continue;
            }
            let id = positive_id(data, 0)?;
            if self.model.node(id).is_none() {
                return Err(data.error(format!("node {id} in surface {name} is not defined")));
            }
            nodes.push(id);
        }
        self.model
            .node_surfaces
            .entry(name)
            .or_default()
            .extend(nodes);
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SetKind {
    Node,
    Element,
}

impl SetKind {
    fn parameter(self) -> &'static str {
        match self {
            SetKind::Node => "NSET",
            SetKind::Element => "ELSET",
        }
    }

    fn noun(self) -> &'static str {
        match self {
            SetKind::Node => "node",
            SetKind::Element => "element",
        }
    }
}
