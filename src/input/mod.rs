//! Turns a deck into a typed `Deck`. Every keyword, parameter or element type not handled
//! here is a hard error naming it and its line; `KEYWORDS` lists what is handled or skipped.
//! Keyword and parameter names match exactly (blank-stripped, uppercase), not by ccx's
//! prefix rule, so e.g. `*STATICXYZ` is an error rather than `*STATIC`.

mod cards;
mod history;
mod loads;
mod source;

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use crate::constraints::Equations;
use crate::error::{Error, Result};
use crate::material::{self, Axes};
use crate::model::{
    Amplitude, AnisotropicConstants, Dof, Elastic, Element, ElementId, ElementOutput, ElementPrint,
    ElementType, EquationTerm, IsotropicElastic, LoadAmplitude, Material, Model, NodeId,
    NodeOutput, NodePrint, Orientation, RotationAxis, SectionPrint, Step, Totals, Transform,
    TransformKind,
};
use cards::{Card, DataLine, parse_fortran_real};
use history::{
    CentrifugalLoad, Definitions, DistributedLoads, ElementFileLabel, Gravity, NetworkPressure, Op,
    Request, StaticFields, StepAmplitude, StepHistory,
};
pub use source::DeckSource;

/// A parsed deck: the model, its equations and its steps, ready for analysis.
#[derive(Debug)]
pub struct Deck {
    pub model: Model,
    /// `*EQUATION` constraints in input order, in global directions.
    pub equations: Equations,
    pub steps: Vec<Step>,
    /// `*HEADING` lines: case and blanks kept, at most 66 characters each (for the .frd).
    pub heading: Vec<String>,
}

/// A message from reading the deck that does not stop the run.
#[derive(Debug, Clone, PartialEq)]
pub enum Diagnostic {
    /// A ccx `*INFO` notice; the binary prints it on stdout.
    Info(String),
    /// A `*WARNING`; the binary prints it on stderr.
    Warning(String),
}

/// The reader's diagnostics, in the order they arise. Clones share one log. A long real
/// field is reported from inside `DataLine::real`, which dozens of card readers call, and the
/// warning must land between the step history's `*INFO` notices in deck order; handing the log
/// to every data line and to the step history keeps those call sites unchanged.
#[derive(Debug, Clone, Default)]
struct DiagnosticLog(Rc<RefCell<Vec<Diagnostic>>>);

impl DiagnosticLog {
    fn push(&self, diagnostic: Diagnostic) {
        self.0.borrow_mut().push(diagnostic);
    }

    fn take(&self) -> Vec<Diagnostic> {
        std::mem::take(&mut self.0.borrow_mut())
    }
}

/// Reads the deck `path` and its `*INCLUDE` files from `source`. The diagnostics found up to
/// the end of reading, or up to the error, are appended to `diagnostics`.
pub fn read_deck(
    source: &DeckSource,
    path: &str,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<Deck> {
    let log = DiagnosticLog::default();
    let deck = read_logged_deck(source, path, &log);
    diagnostics.extend(log.take());
    deck
}

fn read_logged_deck(source: &DeckSource, path: &str, log: &DiagnosticLog) -> Result<Deck> {
    let mut heading = Vec::new();
    let mut seen_step = false;
    let mut cards = Vec::new();
    for card in cards::read_cards(source, path, log)? {
        match card.keyword.as_str() {
            "*HEADING" => {
                card.check_params(&[])?;
                if seen_step {
                    return Err(card.error("*HEADING is only allowed before the first *STEP"));
                }
                heading.extend(card.data.iter().map(|d| d.fields[0].clone()));
                continue;
            }
            "*STEP" => seen_step = true,
            "*TRANSFORM" if seen_step => {
                return Err(card.error("*TRANSFORM must be placed before the first *STEP"));
            }
            _ => {}
        }
        if let Some((order, read)) = ordered_reader(&card)? {
            cards.push((order, read, card));
        }
    }
    cards.sort_by_key(|(order, ..)| *order);
    let mut reader = DeckReader {
        model: Model::default(),
        equations: Equations::default(),
        history: StepHistory::new(log.clone()),
        distributions: Vec::new(),
        distributed_elements: HashMap::new(),
        diagnostics: log.clone(),
        nonlinear_only: None,
    };
    for (_, Reader(read), card) in &cards {
        read(&mut reader, card)?;
    }
    let mut deck = reader.finish()?;
    deck.heading = heading;
    Ok(deck)
}

/// How the reader treats a keyword.
#[derive(Debug, Clone, Copy)]
pub enum Handling {
    /// Read by `read` in ccx's processing order: cards are processed by ascending `order`
    /// (keystart.f: NODE, ELEMENT, NSET, ELSET, SURFACE, TRANSFORM, MATERIAL, ORIENTATION, ...,
    /// AMPLITUDE, ..., then the rest in file order), keeping file order within one value. Gaps
    /// leave room for categories ccx-rs does not support yet.
    Ordered { order: u8, read: Reader },
    /// Handled while reading the file, before ordering (`*HEADING`, `*INCLUDE`).
    BeforeOrdering,
    /// Skipped with its data lines because it cannot affect a supported analysis: ccx ignores
    /// it or uses it only for features (heat transfer, dynamics, fluids, electromagnetics,
    /// restart files, nonlinear increment control) whose activating keywords are themselves
    /// unsupported.
    Skipped,
    /// Skipped like `Skipped` when the card meets the condition, otherwise unsupported
    /// (`*RESTART` only with WRITE and without READ).
    SkippedIf(SkipCondition),
}

/// Reads one card of an `Ordered` keyword into the deck.
#[derive(Debug, Clone, Copy)]
pub struct Reader(fn(&mut DeckReader, &Card) -> Result<()>);

/// When a `SkippedIf` card is skipped rather than unsupported.
#[derive(Debug, Clone, Copy)]
pub struct SkipCondition(fn(&Card) -> bool);

/// A keyword ccx-rs accepts; every keyword not in `KEYWORDS` is a hard error.
pub struct Keyword {
    /// Blank-stripped uppercase name, e.g. `*SOLIDSECTION`.
    pub name: &'static str,
    pub handling: Handling,
    /// Not a keyword of its own (the bare `*` card), so left out of feature listings.
    pub hidden: bool,
}

impl Keyword {
    const fn new(name: &'static str, handling: Handling) -> Self {
        Keyword {
            name,
            handling,
            hidden: false,
        }
    }

    const fn ordered(
        name: &'static str,
        order: u8,
        read: fn(&mut DeckReader, &Card) -> Result<()>,
    ) -> Self {
        Keyword::new(
            name,
            Handling::Ordered {
                order,
                read: Reader(read),
            },
        )
    }

    const fn before_ordering(name: &'static str) -> Self {
        Keyword::new(name, Handling::BeforeOrdering)
    }

    const fn skipped(name: &'static str) -> Self {
        Keyword::new(name, Handling::Skipped)
    }

    const fn skipped_if(name: &'static str, condition: fn(&Card) -> bool) -> Self {
        Keyword::new(name, Handling::SkippedIf(SkipCondition(condition)))
    }

    const fn hidden(self) -> Self {
        Keyword {
            hidden: true,
            ..self
        }
    }
}

/// Every keyword ccx-rs handles or skips. It drives both the processing order and the
/// reader dispatch.
pub const KEYWORDS: &[Keyword] = &[
    Keyword::ordered("*NODE", 0, DeckReader::read_nodes),
    Keyword::ordered("*ELEMENT", 10, DeckReader::read_elements),
    Keyword::ordered("*NSET", 20, |r, card| r.read_set(card, SetKind::Node)),
    Keyword::ordered("*ELSET", 30, |r, card| r.read_set(card, SetKind::Element)),
    Keyword::ordered("*SURFACE", 40, DeckReader::read_surface),
    Keyword::ordered("*TRANSFORM", 50, DeckReader::read_transform),
    Keyword::ordered("*MATERIAL", 60, DeckReader::read_material),
    Keyword::ordered("*ELASTIC", 60, DeckReader::read_elastic),
    Keyword::ordered("*DENSITY", 60, DeckReader::read_density),
    Keyword::ordered("*DISTRIBUTION", 65, DeckReader::read_distribution),
    Keyword::ordered("*ORIENTATION", 70, DeckReader::read_orientation),
    Keyword::ordered("*AMPLITUDE", 80, DeckReader::read_amplitude),
    Keyword::ordered("*SOLIDSECTION", 100, DeckReader::read_solid_section),
    Keyword::ordered("*BOUNDARY", 100, DeckReader::read_boundary),
    Keyword::ordered("*EQUATION", 100, DeckReader::read_equation),
    Keyword::ordered("*STEP", 100, DeckReader::read_step),
    Keyword::ordered("*STATIC", 100, DeckReader::read_static),
    Keyword::ordered("*NOANALYSIS", 100, DeckReader::read_no_analysis),
    Keyword::ordered("*CLOAD", 100, DeckReader::read_cload),
    Keyword::ordered("*DLOAD", 100, DeckReader::read_dload),
    Keyword::ordered("*DSLOAD", 100, DeckReader::read_dsload),
    Keyword::ordered("*NODEPRINT", 100, DeckReader::read_node_print),
    Keyword::ordered("*ELPRINT", 100, DeckReader::read_element_print),
    Keyword::ordered("*NODEFILE", 100, DeckReader::read_node_file),
    Keyword::ordered("*ELFILE", 100, DeckReader::read_element_file),
    Keyword::ordered("*SECTIONPRINT", 100, DeckReader::read_section_print),
    Keyword::ordered("*ENDSTEP", 100, DeckReader::read_end_step),
    Keyword::ordered("*CONTROLS", 100, DeckReader::read_controls),
    Keyword::ordered("*OUTPUT", 100, DeckReader::read_output),
    Keyword::before_ordering("*HEADING"),
    Keyword::before_ordering("*INCLUDE"),
    Keyword::skipped("*").hidden(),
    Keyword::skipped("*PART"),
    Keyword::skipped("*ENDPART"),
    Keyword::skipped("*ASSEMBLY"),
    Keyword::skipped("*ENDASSEMBLY"),
    Keyword::skipped("*INSTANCE"),
    Keyword::skipped("*ENDINSTANCE"),
    Keyword::skipped("*MEMBRANE"),
    Keyword::skipped("*EXPANSION"),
    Keyword::skipped("*CONDUCTIVITY"),
    Keyword::skipped("*SPECIFICHEAT"),
    Keyword::skipped("*PHYSICALCONSTANTS"),
    Keyword::skipped("*DAMPING"),
    Keyword::skipped("*FLUIDCONSTANTS"),
    Keyword::skipped("*SPECIFICGASCONSTANT"),
    Keyword::skipped("*ELECTRICALCONDUCTIVITY"),
    Keyword::skipped("*MAGNETICPERMEABILITY"),
    Keyword::skipped_if("*RESTART", is_restart_write_only),
];

/// The processing order and reader of a card that is read in processing order; `None` if the
/// card is skipped or was already handled while reading the file, and an "unsupported keyword"
/// error if ccx-rs does not handle it.
fn ordered_reader(card: &Card) -> Result<Option<(u8, Reader)>> {
    let unsupported = || card.error(format!("unsupported keyword {}", card.keyword));
    let keyword = KEYWORDS
        .iter()
        .find(|k| k.name == card.keyword)
        .ok_or_else(unsupported)?;
    match keyword.handling {
        Handling::Ordered { order, read } => Ok(Some((order, read))),
        Handling::SkippedIf(SkipCondition(skip)) if !skip(card) => Err(unsupported()),
        Handling::SkippedIf(_) | Handling::Skipped | Handling::BeforeOrdering => Ok(None),
    }
}

/// ccx reads at most eight fields of a `*CONTROLS` data line and ignores the rest.
fn expect_at_most_eight_fields(line: &DataLine) -> Result<()> {
    match line
        .fields
        .iter()
        .skip(8)
        .position(|field| !field.is_empty())
    {
        Some(index) => Err(line.error(format!(
            "*CONTROLS: field {} is beyond the eight fields of the line",
            index + 9
        ))),
        None => Ok(()),
    }
}

fn is_restart_write_only(card: &Card) -> bool {
    card.params.iter().any(|p| p.name == "WRITE") && !card.params.iter().any(|p| p.name == "READ")
}

struct DeckReader {
    model: Model,
    equations: Equations,
    /// What carries over from step to step, and the finished steps.
    history: StepHistory,
    diagnostics: DiagnosticLog,
    distributions: Vec<Distribution>,
    /// Element index → (distribution, entry) of the line that listed it last (ccx
    /// distributions.f: a negative `ielorien`).
    distributed_elements: HashMap<usize, (usize, usize)>,
    /// The error for the first card that is unsupported only in a deck with a nonlinear step.
    nonlinear_only: Option<Error>,
}

/// `*DISTRIBUTION`: one set of rectangular axes per data line, the first being the default.
struct Distribution {
    name: String,
    entries: Vec<Axes>,
    /// Index in `Model::orientations` of the first entry, once an `*ORIENTATION` uses the
    /// distribution (the entries are then orientations named after it, in entry order).
    first_orientation: Option<usize>,
}

impl DeckReader {
    fn finish(self) -> Result<Deck> {
        let steps = self.history.finish().map_err(Error::Model)?;
        if let Some(error) = self.nonlinear_only
            && steps.iter().any(|step| step.nonlinear_geometry)
        {
            return Err(error);
        }
        for element in &self.model.elements {
            let material = element.material.ok_or_else(|| {
                Error::Model(format!("element {} has no *SOLID SECTION", element.id))
            })?;
            if self.model.materials[material].elastic.is_none() {
                let name = &self.model.materials[material].name;
                return Err(Error::Model(format!("material {name} has no *ELASTIC")));
            }
        }
        let density_loads = steps.iter().flat_map(|step| {
            let gravity = step.gravity.keys().map(|id| (id, "GRAV"));
            gravity.chain(step.centrifugal.keys().map(|id| (id, "CENTRIF")))
        });
        for (id, label) in density_loads {
            let element = &self.model.elements[self.model.element_index[id]];
            let material = self.model.material_of(element);
            if material.density.is_none() {
                return Err(Error::Model(format!(
                    "element {id} has a {label} load but material {} has no *DENSITY",
                    material.name
                )));
            }
        }
        Ok(Deck {
            model: self.model,
            equations: self.equations,
            steps,
            heading: Vec::new(),
        })
    }

    fn read_nodes(&mut self, card: &Card) -> Result<()> {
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

    fn read_elements(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["TYPE", "ELSET"])?;
        let label = card.required_param("TYPE")?;
        let kind = ElementType::from_label(label)
            .ok_or_else(|| card.error(format!("unsupported element type {label}")))?;
        let set = card.param("ELSET").map(str::to_string);
        let mut lines = card.data.iter();
        while let Some(first) = lines.next() {
            let id = positive_id(first, 0)?;
            let mut nodes = Vec::with_capacity(kind.node_count());
            let mut current = first;
            let mut field = 1;
            while nodes.len() < kind.node_count() {
                if field >= current.fields.len() {
                    current = lines.next().ok_or_else(|| {
                        first.error(format!("element {id} needs {} nodes", kind.node_count()))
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
            if self
                .model
                .element_index
                .insert(id, self.model.elements.len())
                .is_some()
            {
                return Err(first.error(format!("element {id} is defined twice")));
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

    /// `*NSET`/`*ELSET` (ccx noelsets.f). Sets are ordered lists with duplicates; re-opening
    /// a set appends; a set name in a data line copies that set's current contents (a
    /// reference to the set itself is ignored).
    fn read_set(&mut self, card: &Card, kind: SetKind) -> Result<()> {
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
            .filter(|&id| kind == SetKind::Node || self.model.element_index.contains_key(&id))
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
            SetKind::Element => self.model.element_index.contains_key(&id),
        };
        if !defined {
            return Err(data.error(format!("{} {id} in set {set} is not defined", kind.noun())));
        }
        Ok(vec![id])
    }

    fn highest_id(&self, kind: SetKind) -> usize {
        match kind {
            SetKind::Node => self.model.nodes.len().saturating_sub(1),
            SetKind::Element => self.model.element_index.keys().copied().max().unwrap_or(0),
        }
    }

    fn read_surface(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME", "TYPE"])?;
        let name = card.required_param("NAME")?.to_string();
        if let Some(kind) = card.param("TYPE")
            && kind != "ELEMENT"
        {
            return Err(card.error(format!("unsupported *SURFACE TYPE={kind}")));
        }
        let mut faces = Vec::new();
        for data in &card.data {
            let label = data.field(1);
            let face = label
                .strip_prefix('S')
                .and_then(|digit| digit.parse::<usize>().ok())
                .ok_or_else(|| data.error(format!("unsupported surface face label {label}")))?;
            for id in self.target_elements(data)? {
                self.check_face(data, id, face)?;
                faces.push((id, face));
            }
        }
        // A repeated *SURFACE with the same name extends it (ccx surfaces.f).
        self.model.surfaces.entry(name).or_default().extend(faces);
        Ok(())
    }

    /// `*TRANSFORM, NSET=, TYPE=R|C` with one line `a1,a2,a3,b1,b2,b3` (ccx transforms.f).
    fn read_transform(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NSET", "TYPE"])?;
        let set = card.required_param("NSET")?;
        let kind = match card.param("TYPE") {
            None => TransformKind::Rectangular,
            Some(t) if t.starts_with('R') => TransformKind::Rectangular,
            Some(t) if t.starts_with('C') => TransformKind::Cylindrical,
            Some(other) => return Err(card.error(format!("unsupported *TRANSFORM TYPE={other}"))),
        };
        let [data] = card.data.as_slice() else {
            return Err(card.error("*TRANSFORM needs exactly one data line a1,a2,a3,b1,b2,b3"));
        };
        let a = [data.real(0)?, data.real(1)?, data.real(2)?];
        let b = [data.real(3)?, data.real(4)?, data.real(5)?];
        match kind {
            TransformKind::Rectangular if material::rectangular_axes(a, b).is_none() => {
                return Err(
                    data.error("transform vectors a and b must be non-zero and not parallel")
                );
            }
            TransformKind::Cylindrical if a == b => {
                return Err(
                    data.error("the two axis points of a cylindrical transform must differ")
                );
            }
            _ => {}
        }
        let nodes = self
            .model
            .node_sets
            .get(set)
            .ok_or_else(|| card.error(format!("node set {set} is not defined")))?;
        let index = self.model.transforms.len();
        for &node in nodes {
            self.model.node_transforms.insert(node, index);
        }
        self.model.transforms.push(Transform { kind, a, b });
        Ok(())
    }

    fn read_material(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME"])?;
        card.expect_no_data()?;
        let name = card.required_param("NAME")?.to_string();
        if self.model.materials.iter().any(|m| m.name == name) {
            return Err(card.error(format!("material {name} is defined twice")));
        }
        self.model.materials.push(Material {
            name,
            elastic: None,
            density: None,
        });
        Ok(())
    }

    fn read_elastic(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["TYPE"])?;
        let elastic = match card.param("TYPE") {
            None => read_isotropic(card)?,
            Some(kind) if kind.starts_with("ISO") => read_isotropic(card)?,
            // elastics.f compares fixed-length prefixes of the value.
            Some(kind) if kind.starts_with("ORTHO") => {
                Elastic::Orthotropic(read_nine_constants(card)?)
            }
            Some(kind) if kind.starts_with("ENGINEERINGCONSTANTS") => {
                Elastic::Orthotropic(material::engineering_constants(read_nine_constants(card)?))
            }
            Some(kind) if kind.starts_with("ANISO") => {
                Elastic::Anisotropic(read_anisotropic_constants(card)?)
            }
            Some(kind) => return Err(card.error(format!("unsupported *ELASTIC TYPE={kind}"))),
        };
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*ELASTIC outside *MATERIAL"))?;
        material.elastic = Some(elastic);
        Ok(())
    }

    fn read_density(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*DENSITY outside *MATERIAL"))?;
        let [data] = card.data.as_slice() else {
            return Err(card.error(
                "*DENSITY needs exactly one data line (temperature tables are unsupported)",
            ));
        };
        if !data.field(1).is_empty() {
            return Err(data.error("temperature-dependent density is not supported"));
        }
        material.density = Some(data.real(0)?);
        Ok(())
    }

    /// `*DISTRIBUTION, NAME=`: lines `element or element set, a, b` (ccx distributions.f);
    /// the first line, with an empty element field, is the default. A later line overrides an
    /// earlier one for the elements it lists.
    fn read_distribution(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME"])?;
        let name = card.required_param("NAME")?.to_string();
        if self.distributions.iter().any(|d| d.name == name) {
            return Err(card.error(format!("distribution {name} is defined twice")));
        }
        if card.data.is_empty() {
            return Err(card.error("*DISTRIBUTION needs at least one data line"));
        }
        let index = self.distributions.len();
        let mut entries = Vec::with_capacity(card.data.len());
        for data in &card.data {
            for element in self.distribution_elements(data)? {
                self.distributed_elements
                    .insert(element, (index, entries.len()));
            }
            entries.push(rectangular_axes_from(data, 1)?);
        }
        self.distributions.push(Distribution {
            name,
            entries,
            first_orientation: None,
        });
        Ok(())
    }

    /// Element indices of a distribution line: none for an empty field or 0, else the
    /// element with that number or the elements of that set.
    fn distribution_elements(&self, data: &DataLine) -> Result<Vec<usize>> {
        let field = data.field(0);
        if field.is_empty() {
            return Ok(Vec::new());
        }
        if let Ok(id) = field.parse::<i64>() {
            if id <= 0 {
                return Ok(Vec::new());
            }
            let index = usize::try_from(id)
                .ok()
                .and_then(|id| self.model.element_index.get(&id))
                .ok_or_else(|| data.error(format!("element {id} is not defined")))?;
            return Ok(vec![*index]);
        }
        let ids = self
            .model
            .element_sets
            .get(field)
            .ok_or_else(|| data.error(format!("element set {field} is not defined")))?;
        Ok(ids.iter().map(|id| self.model.element_index[id]).collect())
    }

    /// `*ORIENTATION, NAME=, SYSTEM=R`: points a and b on local axes 1 and 2, or the name of a
    /// `*DISTRIBUTION` whose entries become orientations of this name; then an optional line
    /// `axis, angle` for an extra rotation about that local axis.
    fn read_orientation(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME", "SYSTEM", "DEFINITION"])?;
        let name = card.required_param("NAME")?.to_string();
        if let Some(system) = card.param("SYSTEM")
            && !system.starts_with('R')
        {
            return Err(card.error(format!("unsupported *ORIENTATION SYSTEM={system}")));
        }
        if card.param("DEFINITION").is_some_and(|d| d != "COORDINATES") {
            return Err(card.error("only DEFINITION=COORDINATES is supported"));
        }
        if self.model.orientations.iter().any(|o| o.name == name) {
            return Err(card.error(format!("orientation {name} is defined twice")));
        }
        let (points, rotation) = match card.data.as_slice() {
            [points] => (points, None),
            [points, rotation] => (points, Some(rotation)),
            _ => return Err(card.error("*ORIENTATION needs one or two data lines")),
        };
        // orientations.f: a first field that is not a number names a distribution.
        let field = points.field(0);
        if !field.is_empty() && points.real(0).is_err() {
            if let Some(line) = rotation {
                // ccx 2.24 converts the angle to radians again for every entry.
                return Err(line.error(
                    "an extra rotation of an *ORIENTATION using a distribution is not supported",
                ));
            }
            let distribution = self
                .distributions
                .iter_mut()
                .find(|d| d.name == field)
                .ok_or_else(|| points.error(format!("distribution {field} is not defined")))?;
            if distribution.first_orientation.is_some() {
                return Err(points.error(format!(
                    "distribution {field} is already used by another *ORIENTATION"
                )));
            }
            distribution.first_orientation = Some(self.model.orientations.len());
            for &axes in &distribution.entries {
                let name = name.clone();
                self.model.orientations.push(Orientation { name, axes });
            }
            return Ok(());
        }
        let mut axes = rectangular_axes_from(points, 0)?;
        if let Some(line) = rotation {
            let axis = line.int(0)?;
            if !(1..=3).contains(&axis) {
                return Err(line.error(format!("rotation axis must be 1, 2 or 3, got {axis}")));
            }
            axes = material::rotate_about_local_axis(&axes, axis as usize - 1, line.real(1)?);
        }
        self.model.orientations.push(Orientation { name, axes });
        Ok(())
    }

    fn read_solid_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET", "MATERIAL", "ORIENTATION"])?;
        card.expect_no_data()?;
        let orientation = match card.param("ORIENTATION") {
            None => None,
            Some(name) => Some(
                self.model
                    .orientations
                    .iter()
                    .position(|o| o.name == name)
                    .ok_or_else(|| card.error(format!("orientation {name} is not defined")))?,
            ),
        };
        let set = card.required_param("ELSET")?;
        let material_name = card.required_param("MATERIAL")?;
        let material = self
            .model
            .materials
            .iter()
            .position(|m| m.name == material_name)
            .ok_or_else(|| card.error(format!("material {material_name} is not defined")))?;
        let ids = self
            .model
            .element_sets
            .get(set)
            .ok_or_else(|| card.error(format!("element set {set} is not defined")))?;
        for id in ids {
            let index = self.model.element_index[id];
            // solidsections.f: an element listed in the distribution of the section's
            // orientation gets its own entry; every other element the first (default) one.
            let own = orientation.and_then(|default| {
                let &(distribution, entry) = self.distributed_elements.get(&index)?;
                let own = self.distributions[distribution].first_orientation? + entry;
                let orientations = &self.model.orientations;
                (orientations[own].name == orientations[default].name).then_some(own)
            });
            let element = &mut self.model.elements[index];
            element.material = Some(material);
            element.orientation = own.or(orientation);
        }
        Ok(())
    }

    fn read_amplitude(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME", "TIME", "DEFINITION"])?;
        let name = card.required_param("NAME")?.to_string();
        let total_time = match card.param("TIME") {
            None => false,
            Some("TOTALTIME") => true,
            Some(other) => return Err(card.error(format!("unsupported TIME={other}"))),
        };
        if let Some(definition) = card.param("DEFINITION")
            && definition != "TABULAR"
        {
            return Err(card.error(format!("unsupported DEFINITION={definition}")));
        }
        let mut values = Vec::new();
        for data in &card.data {
            if data.fields.len() % 2 != 0 {
                return Err(data.error("*AMPLITUDE data must be (time, amplitude) pairs"));
            }
            for index in 0..data.fields.len() {
                values.push(data.real(index)?);
            }
        }
        let points: Vec<(f64, f64)> = values.chunks(2).map(|p| (p[0], p[1])).collect();
        if points.is_empty() {
            return Err(card.error(format!("amplitude {name} has no data points")));
        }
        if points.windows(2).any(|w| w[1].0 <= w[0].0) {
            return Err(card.error(format!("amplitude {name}: times must increase")));
        }
        self.history
            .define_amplitude(name, Amplitude { points, total_time })
            .map_err(|message| card.error(message))
    }

    fn read_boundary(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["OP", "AMPLITUDE", "FIXED"])?;
        let op = op_param(card)?;
        let amplitude = self.amplitude_param(card)?;
        // ccx bounadd.f: FIXED takes the value from the displacement at the end of the
        // previous step (vold), ignoring any value on the data line.
        let fixed = card.params.iter().any(|p| p.name == "FIXED");
        if fixed && amplitude.is_some() {
            return Err(card.error("AMPLITUDE together with FIXED is not supported"));
        }
        let mut definitions = Vec::new();
        for data in &card.data {
            let nodes = self.target_nodes(data)?;
            let first = data.int(1)?;
            let last = if data.field(2).is_empty() {
                first
            } else {
                data.int(2)?
            };
            if !(1..=3).contains(&first) || !(first..=3).contains(&last) {
                return Err(data.error(format!(
                    "unsupported degree of freedom range {first}..{last}"
                )));
            }
            let value = if fixed { 0.0 } else { data.real(3)? };
            for node in nodes {
                for dof in first..=last {
                    definitions.push(((node, dof as Dof), value));
                }
            }
        }
        let definitions = Definitions::Boundaries {
            values: definitions,
            fixed,
        };
        self.history
            .apply(op, amplitude, definitions)
            .map_err(|message| card.error(message))
    }

    /// Line 1: number of terms; then (node, dof, coefficient) triples, any number per line,
    /// until all terms are read. The first term is the dependent DOF.
    fn read_equation(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        if self.history.in_history_part() {
            return Err(card.error("*EQUATION must be placed before the first *STEP"));
        }
        let mut lines = card.data.iter();
        while let Some(header) = lines.next() {
            let count = header.int(0)?;
            if count < 1 || header.fields.len() > 1 {
                return Err(header.error(format!(
                    "the first line of an equation must hold only its number of terms (>= 1), got {}",
                    header.fields.join(",")
                )));
            }
            let count = count as usize;
            let mut terms = Vec::with_capacity(count);
            // ccx equations.f: a node set in place of the first node repeats the equation for
            // every node of the set (other terms unchanged).
            let mut set_nodes = None;
            while terms.len() < count {
                let data = lines.next().ok_or_else(|| {
                    header.error(format!(
                        "equation is incomplete: {count} terms announced, {} given",
                        terms.len()
                    ))
                })?;
                if data.fields.len() % 3 != 0 || terms.len() + data.fields.len() / 3 > count {
                    return Err(data.error(format!(
                        "expected (node, dof, coefficient) triples completing {count} terms"
                    )));
                }
                for triple in 0..data.fields.len() / 3 {
                    let first = 3 * triple;
                    let node = if terms.is_empty() && data.field(first).parse::<i64>().is_err() {
                        let nodes = self.equation_set_nodes(data, first)?;
                        let node = nodes[0];
                        set_nodes = Some(nodes);
                        node
                    } else {
                        self.equation_node(data, first)?
                    };
                    terms.push(equation_term(data, first, node)?);
                }
            }
            for node in set_nodes.unwrap_or_else(|| vec![terms[0].node]) {
                terms[0].node = node;
                self.equations
                    .add(&self.model, &terms)
                    .map_err(|message| header.error(message))?;
            }
        }
        Ok(())
    }

    fn equation_node(&self, data: &DataLine, first: usize) -> Result<NodeId> {
        let node = positive_id(data, first)?;
        if self.model.node(node).is_none() {
            return Err(data.error(format!("equation references undefined node {node}")));
        }
        Ok(node)
    }

    fn equation_set_nodes(&self, data: &DataLine, first: usize) -> Result<Vec<NodeId>> {
        let name = data.field(first);
        let nodes = self
            .model
            .node_sets
            .get(name)
            .ok_or_else(|| data.error(format!("node set {name} is not defined")))?;
        if let Some(&node) = nodes.iter().find(|&&n| self.model.node(n).is_none()) {
            return Err(data.error(format!("equation references undefined node {node}")));
        }
        Ok(nodes.clone())
    }

    fn read_step(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["INC", "INCF", "NLGEOM", "AMPLITUDE"])?;
        card.expect_no_data()?;
        // ccx steps.f: any NLGEOM value but NO turns geometric nonlinearity on.
        let nlgeom = card
            .params
            .iter()
            .find(|p| p.name == "NLGEOM")
            .map(|p| p.value.as_deref() != Some("NO"));
        let max_increments = card
            .param("INC")
            .map(|text| {
                text.parse::<usize>()
                    .map_err(|_| card.error(format!("INC={text} is not a nonnegative integer")))
            })
            .transpose()?;
        let amplitude = match card.param("AMPLITUDE") {
            None | Some("RAMP") => StepAmplitude::Ramp,
            Some("STEP") => StepAmplitude::Step,
            Some(other) => {
                return Err(card.error(format!("unsupported AMPLITUDE={other} on *STEP")));
            }
        };
        self.history
            .begin_step(nlgeom, max_increments, amplitude)
            .map_err(|message| card.error(message))
    }

    fn read_static(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["SOLVER", "DIRECT"])?;
        // ccx's direct solvers all give the same results. Its iterative ones converge to the
        // same solution only within their tolerance, so ccx-rs solves directly and says so.
        match card.param("SOLVER") {
            None | Some("SPOOLES" | "PARDISO" | "PASTIX") => {}
            Some(solver @ ("ITERATIVESCALING" | "ITERATIVECHOLESKY")) => {
                self.diagnostics.push(card.warning(format_args!(
                    "*STATIC SOLVER={solver}: ccx 2.24 solves the system iteratively; ccx-rs \
                     solves the system directly, so results differ from ccx within its iterative \
                     solver's tolerance"
                )));
            }
            Some(other) => return Err(card.error(format!("unsupported *STATIC SOLVER={other}"))),
        }
        // Checked before the time period is read, so a misplaced *STATIC is reported before
        // any error or warning from its data line.
        self.history
            .check_in_step(&card.keyword)
            .map_err(|message| card.error(message))?;
        let data = card
            .data
            .first()
            .map(|data| -> Result<[f64; 4]> {
                Ok([data.real(0)?, data.real(1)?, data.real(2)?, data.real(3)?])
            })
            .transpose()?;
        if data.is_none() && self.history.nonlinear_geometry() {
            self.diagnostics.push(card.warning(
                "*STATIC without a data line in a nonlinear step: one increment of 1 in a step \
                 time period of 1 (ccx's defaults)",
            ));
        }
        let direct = card
            .params
            .iter()
            .any(|p| p.name == "DIRECT" && p.value.as_deref() != Some("NO"));
        let warnings = self
            .history
            .static_procedure(StaticFields { data, direct })
            .map_err(|message| card.error(message))?;
        for warning in warnings {
            self.diagnostics.push(card.warning(warning));
        }
        Ok(())
    }

    fn read_no_analysis(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        card.expect_no_data()?;
        self.history
            .no_analysis_procedure()
            .map_err(|message| card.error(message))
    }

    fn read_cload(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["OP", "AMPLITUDE", "TIMEDELAY"])?;
        let op = op_param(card)?;
        let mut amplitude = self.amplitude_param(card)?;
        if card.params.iter().any(|p| p.name == "TIMEDELAY") {
            let text = card
                .param("TIMEDELAY")
                .filter(|text| !text.is_empty())
                .ok_or_else(|| card.error("TIME DELAY= needs a value"))?;
            let delay = parse_fortran_real(text)
                .ok_or_else(|| card.error(format!("TIME DELAY={text} is not a number")))?;
            let amplitude = amplitude.as_mut().ok_or_else(|| {
                card.error("TIME DELAY must be preceded by the AMPLITUDE parameter")
            })?;
            amplitude.delay = delay;
        }
        let mut definitions = Vec::new();
        for data in &card.data {
            let nodes = self.target_nodes(data)?;
            let dof = data.int(1)?;
            if !(1..=3).contains(&dof) {
                return Err(data.error(format!("unsupported degree of freedom {dof}")));
            }
            let value = data.real(2)?;
            definitions.extend(nodes.into_iter().map(|node| ((node, dof as Dof), value)));
        }
        let definitions = Definitions::ConcentratedLoads(definitions);
        self.history
            .apply(op, amplitude, definitions)
            .map_err(|message| card.error(message))
    }

    fn read_dload(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["OP", "AMPLITUDE"])?;
        let op = op_param(card)?;
        let amplitude = self.amplitude_param(card)?;
        let mut pressures = Vec::new();
        let mut network_pressures = Vec::new();
        let mut gravity = Vec::new();
        let mut centrifugal = Vec::new();
        let mut volume_forces = Vec::new();
        for data in &card.data {
            let label = data.field(1);
            if label == "GRAV" {
                let direction = gravity_direction(data)?;
                gravity.push(Gravity {
                    target: data.field(0).to_string(),
                    direction,
                    elements: self.target_elements(data)?,
                    magnitude: data.real(2)?,
                });
                continue;
            }
            if label == "CENTRIF" {
                let direction = unit_vector(data, 6, "CENTRIF needs a non-zero axis direction")?;
                centrifugal.push(CentrifugalLoad {
                    target: data.field(0).to_string(),
                    axis: RotationAxis {
                        point: [data.real(3)?, data.real(4)?, data.real(5)?],
                        direction,
                    },
                    elements: self.target_elements(data)?,
                    speed_squared: data.real(2)?,
                });
                continue;
            }
            if let Some(direction) = ["BX", "BY", "BZ"].iter().position(|&l| l == label) {
                let magnitude = data.real(2)?;
                let elements = self.target_elements(data)?;
                volume_forces.extend(elements.into_iter().map(|id| ((id, direction), magnitude)));
                continue;
            }
            // PnNP: field 3 is a node instead of a magnitude (ccx dloads.f).
            let (face_label, network_node) = match label.strip_suffix("NP") {
                Some(face_label) if face_label.len() == 2 => {
                    (face_label, Some(self.network_pressure_node(data)?))
                }
                _ => (label, None),
            };
            let face = face_label
                .strip_prefix('P')
                .map(|digit| digit.parse::<usize>().ok());
            let faces = match (face, self.dload_target(data)?) {
                (Some(Some(face)), DloadTarget::Elements(ids)) => {
                    for &id in &ids {
                        self.check_face(data, id, face)?;
                    }
                    ids.into_iter().map(|id| (id, face)).collect()
                }
                // On a surface the face comes from the surface; a digit after P is ignored (ccx dloads.f).
                (Some(_), DloadTarget::Surface(faces)) => faces,
                _ => return Err(data.error(format!("unsupported *DLOAD label {label}"))),
            };
            match network_node {
                Some(node) => {
                    network_pressures.extend(faces.into_iter().map(|face| NetworkPressure {
                        face,
                        label: label.to_string(),
                        node,
                    }))
                }
                None => {
                    let magnitude = data.real(2)?;
                    pressures.extend(faces.into_iter().map(|key| (key, magnitude)));
                }
            }
        }
        let definitions = Definitions::DistributedLoads(DistributedLoads {
            pressures,
            network_pressures,
            gravity,
            centrifugal,
            volume_forces,
        });
        self.history
            .apply(op, amplitude, definitions)
            .map_err(|message| card.error(message))
    }

    /// `*DSLOAD`: ccx reads it with the `*DLOAD` routine (dloads.f); ccx-rs takes only a
    /// uniform pressure P on a facial surface.
    fn read_dsload(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["OP", "AMPLITUDE"])?;
        let op = op_param(card)?;
        let amplitude = self.amplitude_param(card)?;
        let mut pressures = Vec::new();
        for data in &card.data {
            let label = data.field(1);
            if label != "P" {
                return Err(data.error(format!("unsupported *DSLOAD label {label}")));
            }
            let magnitude = data.real(2)?;
            let surface = data.field(0);
            let faces = self
                .model
                .surfaces
                .get(surface)
                .ok_or_else(|| data.error(format!("surface {surface} is not defined")))?;
            pressures.extend(faces.iter().map(|&key| (key, magnitude)));
        }
        let definitions = Definitions::DistributedLoads(DistributedLoads {
            pressures,
            ..DistributedLoads::default()
        });
        self.history
            .apply(op, amplitude, definitions)
            .map_err(|message| card.error(message))
    }

    fn read_node_print(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NSET", "TOTALS", "GLOBAL", "FREQUENCY"])?;
        let set = card.required_param("NSET")?.to_string();
        if !self.model.node_sets.contains_key(&set) {
            return Err(card.error(format!("node set {set} is not defined")));
        }
        let totals = match card.param("TOTALS") {
            None | Some("NO") => Totals::No,
            Some("YES") => Totals::Yes,
            Some("ONLY") => Totals::Only,
            Some(other) => return Err(card.error(format!("unsupported TOTALS={other}"))),
        };
        // ccx nodeprints.f defaults to the local axes of transformed nodes.
        let global = global_param(card, false)?;
        let mut prints = Vec::new();
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                let output = match label.as_str() {
                    "U" => NodeOutput::Displacement,
                    "RF" => NodeOutput::ReactionForce,
                    other => {
                        return Err(data.error(format!("unsupported *NODE PRINT output {other}")));
                    }
                };
                prints.push(NodePrint {
                    set: set.clone(),
                    output,
                    totals,
                    global,
                });
            }
        }
        self.add_request(card, Request::NodePrint(prints))
    }

    fn read_element_print(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET", "GLOBAL", "FREQUENCY"])?;
        let set = card.required_param("ELSET")?.to_string();
        if !self.model.element_sets.contains_key(&set) {
            return Err(card.error(format!("element set {set} is not defined")));
        }
        // ccx elprints.f defaults to the material axes of oriented elements.
        let global = global_param(card, false)?;
        let mut prints = Vec::new();
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                let output = match label.as_str() {
                    "S" => ElementOutput::Stress,
                    "E" => ElementOutput::Strain,
                    "COORD" => ElementOutput::Coordinates,
                    "CENT" => ElementOutput::Centrifugal,
                    other => {
                        return Err(data.error(format!("unsupported *EL PRINT output {other}")));
                    }
                };
                prints.push(ElementPrint {
                    set: set.clone(),
                    output,
                    global,
                });
            }
        }
        self.add_request(card, Request::ElementPrint(prints))
    }

    /// `*SECTION PRINT` (ccx sectionprints.f): SOF and SOM, and SOAREA, which ccx stores as
    /// SOF, all print the same statistics of the surface.
    fn read_section_print(&mut self, card: &Card) -> Result<()> {
        self.history
            .check_in_step(&card.keyword)
            .map_err(|message| card.error(message))?;
        card.check_params(&["SURFACE", "NAME"])?;
        let surface = card.required_param("SURFACE")?.to_string();
        card.required_param("NAME")?;
        if !self.model.surfaces.contains_key(&surface) {
            return Err(card.error(format!("surface {surface} is not defined")));
        }
        let mut prints = Vec::new();
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                if !matches!(label.as_str(), "SOF" | "SOM" | "SOAREA") {
                    return Err(data.error(format!("unsupported *SECTION PRINT output {label}")));
                }
                prints.push(SectionPrint {
                    surface: surface.clone(),
                });
            }
        }
        self.add_request(card, Request::SectionPrint(prints))
    }

    fn read_node_file(&mut self, card: &Card) -> Result<()> {
        // ccx noelfiles.f defaults to global axes; the setting belongs to each label.
        let (labels, global) = file_labels(card, &["U", "RF"])?;
        let labels = labels
            .iter()
            .map(|label| match label.as_str() {
                "U" => NodeOutput::Displacement,
                _ => NodeOutput::ReactionForce,
            })
            .collect();
        let request = Request::NodeFile {
            labels,
            local: !global,
        };
        self.add_request(card, request)
    }

    fn read_element_file(&mut self, card: &Card) -> Result<()> {
        let (labels, _) = file_labels(card, &["S", "E", "ERR", "NOE"])?;
        let labels = labels
            .iter()
            .map(|label| match label.as_str() {
                "S" => ElementFileLabel::Stress,
                "E" => ElementFileLabel::Strain,
                "ERR" => ElementFileLabel::StressError,
                _ => ElementFileLabel::NoStressError,
            })
            .collect();
        self.add_request(card, Request::ElementFile(labels))
    }

    fn read_end_step(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        card.expect_no_data()?;
        self.history
            .end_step()
            .map_err(|message| card.error(message))
    }

    /// `*CONTROLS`: only `PARAMETERS=TIME INCREMENTATION`, with up to two data lines of
    /// eight fields; a blank field keeps the current value. Any other `*CONTROLS` card only
    /// acts in a nonlinear step: it is an error if the deck has one (see `finish`).
    fn read_controls(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PARAMETERS", "RESET"])?;
        let unsupported = if card.params.iter().any(|p| p.name == "RESET") {
            Some("unsupported *CONTROLS RESET".to_string())
        } else {
            match card.param("PARAMETERS") {
                Some("TIMEINCREMENTATION") => None,
                Some(other) => Some(format!("unsupported *CONTROLS PARAMETERS={other}")),
                None => Some("*CONTROLS without PARAMETERS=".to_string()),
            }
        };
        if let Some(message) = unsupported {
            let message = format!("{message} in a deck with a nonlinear step");
            self.nonlinear_only.get_or_insert(card.error(message));
            return Ok(());
        }
        if let Some(extra) = card.data.get(2) {
            return Err(extra
                .error("*CONTROLS, PARAMETERS=TIME INCREMENTATION takes at most two data lines"));
        }
        let mut integers = [None; 8];
        let mut reals = [None; 8];
        if let Some(line) = card.data.first() {
            expect_at_most_eight_fields(line)?;
            for (index, slot) in integers.iter_mut().enumerate() {
                if !line.field(index).is_empty() {
                    let value = line.int(index)?;
                    *slot = Some(usize::try_from(value).map_err(|_| {
                        line.error(format!("field {} must not be negative", index + 1))
                    })?);
                }
            }
        }
        if let Some(line) = card.data.get(1) {
            expect_at_most_eight_fields(line)?;
            for (index, slot) in reals.iter_mut().enumerate() {
                if !line.field(index).is_empty() {
                    *slot = Some(line.real(index)?);
                }
            }
        }
        self.history.time_incrementation(integers, reals);
        Ok(())
    }

    /// Adds a print or file card's requests, honouring its `FREQUENCY=` (ccx nodeprints.f,
    /// elprints.f, noelfiles.f): n > 0 sets the output frequency of the job, 0 skips the
    /// card's data lines, and a negative value is ignored.
    fn add_request(&mut self, card: &Card, request: Request) -> Result<()> {
        let request = match self.read_frequency(card)? {
            Some(0) => request.without_data(),
            _ => request,
        };
        self.history
            .add_request(request)
            .map_err(|message| card.error(message))
    }

    /// `*OUTPUT` (ccx outputs.f): `FREQUENCY=` as on the print and file cards. ccx ignores
    /// FIELD and HISTORY with a warning.
    fn read_output(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["FREQUENCY", "FIELD", "HISTORY"])?;
        card.expect_no_data()?;
        self.history
            .check_in_step("*OUTPUT")
            .map_err(|message| card.error(message))?;
        self.read_frequency(card)?;
        Ok(())
    }

    /// The card's `FREQUENCY=`: n > 0 sets the output frequency of the job; a negative value
    /// is ignored.
    fn read_frequency(&mut self, card: &Card) -> Result<Option<usize>> {
        let Some(text) = card.param("FREQUENCY") else {
            return Ok(None);
        };
        let frequency = text
            .parse::<i64>()
            .map_err(|_| card.error(format!("FREQUENCY={text} is not an integer")))?;
        let frequency = usize::try_from(frequency).ok();
        if let Some(n) = frequency.filter(|&n| n > 0) {
            self.history.set_output_frequency(n);
        }
        Ok(frequency)
    }

    /// `AMPLITUDE=` of a load/BC card; the amplitude must exist.
    fn amplitude_param(&self, card: &Card) -> Result<Option<LoadAmplitude>> {
        let Some(name) = card.param("AMPLITUDE") else {
            return Ok(None);
        };
        let amplitude = self
            .history
            .amplitude(name)
            .ok_or_else(|| card.error(format!("amplitude {name} is not defined")))?;
        Ok(Some(LoadAmplitude {
            amplitude,
            delay: 0.0,
        }))
    }

    /// Field 1 of a load/BC line: a node number, or else a node set name.
    fn target_nodes(&self, data: &DataLine) -> Result<Vec<NodeId>> {
        let field = data.field(0);
        if let Ok(id) = field.parse::<usize>() {
            if self.model.node(id).is_none() {
                return Err(data.error(format!("node {id} is not defined")));
            }
            return Ok(vec![id]);
        }
        self.model
            .node_sets
            .get(field)
            .cloned()
            .ok_or_else(|| data.error(format!("node set {field} is not defined")))
    }

    /// Field 3 of a *DLOAD PnNP line: the node whose DOF 2 gives the pressure.
    fn network_pressure_node(&self, data: &DataLine) -> Result<NodeId> {
        let id = data.int(2)?;
        match usize::try_from(id) {
            Ok(id) if self.model.node(id).is_some() => Ok(id),
            _ => Err(data.error(format!("node {id} is not defined"))),
        }
    }

    fn check_face(&self, data: &DataLine, id: ElementId, face: usize) -> Result<()> {
        let kind = self.model.elements[self.model.element_index[&id]].kind;
        if !(1..=kind.face_count()).contains(&face) {
            return Err(data.error(format!("element {id} has no face {face}")));
        }
        Ok(())
    }

    /// Field 1 of a *DLOAD line: an element number, an element set name or, failing
    /// that, a surface name (ccx dloads.f).
    fn dload_target(&self, data: &DataLine) -> Result<DloadTarget> {
        let field = data.field(0);
        if field.parse::<usize>().is_ok() || self.model.element_sets.contains_key(field) {
            return self.target_elements(data).map(DloadTarget::Elements);
        }
        self.model
            .surfaces
            .get(field)
            .map(|faces| DloadTarget::Surface(faces.clone()))
            .ok_or_else(|| data.error(format!("element set or surface {field} is not defined")))
    }

    /// Field 1 of an element-load line: an element number, or else an element set name.
    fn target_elements(&self, data: &DataLine) -> Result<Vec<ElementId>> {
        let field = data.field(0);
        if let Ok(id) = field.parse::<usize>() {
            if !self.model.element_index.contains_key(&id) {
                return Err(data.error(format!("element {id} is not defined")));
            }
            return Ok(vec![id]);
        }
        self.model
            .element_sets
            .get(field)
            .cloned()
            .ok_or_else(|| data.error(format!("element set {field} is not defined")))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SetKind {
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

enum DloadTarget {
    Elements(Vec<ElementId>),
    Surface(Vec<(ElementId, usize)>),
}

/// Unit gravity direction from fields 4-6 of a GRAV line (ccx bodyadd.f normalises it).
fn gravity_direction(data: &DataLine) -> Result<[f64; 3]> {
    unit_vector(data, 3, "GRAV needs a non-zero direction")
}

/// The vector in the three fields from 0-based `first` on, normalised (ccx dloads.f,
/// bodyadd.f); fails with `message` if it is zero.
fn unit_vector(data: &DataLine, first: usize, message: &str) -> Result<[f64; 3]> {
    let vector = [
        data.real(first)?,
        data.real(first + 1)?,
        data.real(first + 2)?,
    ];
    let length = vector.iter().map(|c| c * c).sum::<f64>().sqrt();
    if length == 0.0 {
        return Err(data.error(message));
    }
    Ok(vector.map(|c| c / length))
}

/// `*ELASTIC` (TYPE=ISO): one line `E, nu[, T]`.
fn read_isotropic(card: &Card) -> Result<Elastic> {
    let [data] = card.data.as_slice() else {
        return Err(
            card.error("*ELASTIC needs exactly one data line (temperature tables are unsupported)")
        );
    };
    let elastic = IsotropicElastic {
        youngs_modulus: data.real(0)?,
        poissons_ratio: data.real(1)?,
    };
    if elastic.youngs_modulus <= 0.0
        || elastic.poissons_ratio >= 0.5
        || elastic.poissons_ratio <= -1.0
    {
        return Err(data.error("invalid isotropic constants (need E > 0, -1 < nu < 0.5)"));
    }
    Ok(Elastic::Isotropic(elastic))
}

/// Rectangular axes from points a and b in the six fields starting at `first`.
fn rectangular_axes_from(data: &DataLine, first: usize) -> Result<Axes> {
    let point = |offset: usize| -> Result<[f64; 3]> {
        Ok([
            data.real(first + offset)?,
            data.real(first + offset + 1)?,
            data.real(first + offset + 2)?,
        ])
    };
    material::rectangular_axes(point(0)?, point(3)?)
        .ok_or_else(|| data.error("orientation points a and b must be non-zero and not parallel"))
}

/// `*ELASTIC, TYPE=ORTHO | ENGINEERING CONSTANTS` (ccx elastics.f): eight constants on the
/// first line, the ninth and an optional temperature on the second.
fn read_nine_constants(card: &Card) -> Result<[f64; 9]> {
    let [first, second] = card.data.as_slice() else {
        return Err(card.error(
            "*ELASTIC needs exactly two data lines for nine constants \
             (temperature tables are unsupported)",
        ));
    };
    if first.fields.len() > 8 || second.fields.len() > 2 {
        return Err(first.error("expected 8 constants on the first line and the 9th on the next"));
    }
    let mut values = [0.0; 9];
    for (index, value) in values[..8].iter_mut().enumerate() {
        *value = first.real(index)?;
    }
    values[8] = second.real(0)?;
    Ok(values)
}

/// `*ELASTIC, TYPE=ANISO` (ccx elastics.f): constants 1-8, 9-16 and 17-21 on three lines,
/// an optional temperature after the 21st.
fn read_anisotropic_constants(card: &Card) -> Result<AnisotropicConstants> {
    let [first, second, third] = card.data.as_slice() else {
        return Err(card.error(
            "*ELASTIC, TYPE=ANISO needs exactly three data lines for 21 constants \
             (temperature tables are unsupported)",
        ));
    };
    let mut values = [0.0; 21];
    for (line, range, fields) in [
        (first, 0..8, 8..=8),
        (second, 8..16, 2..=8),
        (third, 16..21, 5..=6),
    ] {
        if !fields.contains(&line.fields.len()) {
            return Err(line.error(format!(
                "expected constants {}-{} of TYPE=ANISO on this line",
                range.start + 1,
                range.end
            )));
        }
        for (index, value) in range.clone().enumerate() {
            values[value] = line.real(index)?;
        }
    }
    Ok(values)
}

/// `OP=NEW` or `OP=MOD` (the default).
fn op_param(card: &Card) -> Result<Op> {
    match card.param("OP") {
        None | Some("MOD") => Ok(Op::Mod),
        Some("NEW") => Ok(Op::New),
        Some(other) => Err(card.error(format!("unsupported OP={other}"))),
    }
}

/// One `node, dof, coefficient` triple of an `*EQUATION` line, starting at field `first`.
fn equation_term(data: &DataLine, first: usize, node: NodeId) -> Result<EquationTerm> {
    let dof = data.int(first + 1)?;
    if !(1..=3).contains(&dof) {
        return Err(data.error(format!("unsupported degree of freedom {dof} in *EQUATION")));
    }
    Ok(EquationTerm {
        node,
        dof: dof as Dof,
        coefficient: data.real(first + 2)?,
    })
}

/// Output labels of a `*NODE FILE` / `*EL FILE` card, each one of `supported`, and its
/// `GLOBAL=` setting (default YES).
fn file_labels(card: &Card, supported: &[&str]) -> Result<(Vec<String>, bool)> {
    card.check_params(&["GLOBAL", "FREQUENCY"])?;
    let global = global_param(card, true)?;
    let mut labels = Vec::new();
    for data in &card.data {
        for label in data.fields.iter().filter(|f| !f.is_empty()) {
            if !supported.contains(&label.as_str()) {
                return Err(data.error(format!("unsupported {} output {label}", card.keyword)));
            }
            labels.push(label.clone());
        }
    }
    Ok((labels, global))
}

/// `GLOBAL=YES|NO`, or `default` without the parameter.
fn global_param(card: &Card, default: bool) -> Result<bool> {
    match card.param("GLOBAL") {
        None => Ok(default),
        Some("YES") => Ok(true),
        Some("NO") => Ok(false),
        Some(other) => Err(card.error(format!("unsupported GLOBAL={other}"))),
    }
}

fn positive_id(data: &DataLine, index: usize) -> Result<usize> {
    let value = data.int(index)?;
    usize::try_from(value)
        .ok()
        .filter(|&id| id > 0)
        .ok_or_else(|| {
            data.error(format!(
                "field {} must be a positive id, got {value}",
                index + 1
            ))
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn order(name: &str) -> u8 {
        match KEYWORDS.iter().find(|k| k.name == name).map(|k| k.handling) {
            Some(Handling::Ordered { order, .. }) => order,
            other => panic!("{name}: {other:?}"),
        }
    }

    #[test]
    fn keywords_follow_ccx_processing_order() {
        assert!(order("*NODE") < order("*ELEMENT"));
        assert!(order("*ELEMENT") < order("*NSET"));
        assert!(order("*NSET") < order("*ELSET"));
        assert!(order("*MATERIAL") == order("*ELASTIC"));
        assert!(order("*AMPLITUDE") < order("*STEP"));
        assert_eq!(order("*STATIC"), order("*ENDSTEP"));
    }

    #[test]
    fn keyword_names_are_unique() {
        let mut names: Vec<_> = KEYWORDS.iter().map(|k| k.name).collect();
        names.sort();
        let before = names.len();
        names.dedup();
        assert_eq!(names.len(), before);
    }
}
