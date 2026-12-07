//! Turns a deck into a typed `Deck`. Every keyword, parameter or element type not handled
//! here is a hard error naming it and its line; `KEYWORDS` lists what is handled or skipped.
//! Keyword and parameter names match exactly (blank-stripped, uppercase), not by ccx's
//! prefix rule, so e.g. `*STATICXYZ` is an error rather than `*STATIC`.

mod cards;
mod history;
mod loads;
mod materials;
mod requests;
mod sets;
mod source;
mod steps;

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use crate::constraints::Equations;
use crate::error::{Error, Result};
use crate::material::Axes;
use crate::model::{Dof, EquationTerm, Model, NodeId, Step};
use cards::{Card, DataLine};
use history::{Definitions, StepHistory};
use sets::SetKind;
pub use source::DeckSource;
use steps::op_param;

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
