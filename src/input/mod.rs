//! Turns a deck into a typed `Deck`. Every keyword, parameter or element type not handled
//! here is a hard error naming it and its line; `KEYWORDS` lists what is handled or skipped.
//! Keyword and parameter names match exactly (blank-stripped, uppercase), not by ccx's
//! prefix rule, so e.g. `*STATICXYZ` is an error rather than `*STATIC`.

mod cards;
mod contact;
mod couplings;
mod equations;
mod history;
mod hyperelastic;
mod loads;
mod materials;
mod mohr_coulomb;
mod pretension;
mod requests;
mod sections;
mod sets;
mod source;
mod steps;

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;

use crate::constraints::{Equations, cascade, tie_slave_nodes};
use crate::elements::{COUPLING_ELEMENT_LABEL, Family};
use crate::error::{Error, Result};
use crate::expansion::{add_shell_orientations, expand};
use crate::material::Axes;
use crate::model::{
    ElementId, ElementOutput, LawDefinition, Material, Model, NodeId, PrintRequest, Step,
};
use cards::{Card, DataLine};
use history::StepHistory;
use sets::SetKind;
pub use source::DeckSource;

/// A parsed deck: the model, its equations and its steps, ready for analysis.
#[derive(Debug)]
pub struct Deck {
    pub model: Model,
    /// The MPCs in global directions: those of the constraint cards read before the steps
    /// (`*EQUATION`, `*DISTRIBUTING COUPLING`, `*RIGID BODY`, `*COUPLING` with `*KINEMATIC`,
    /// `*MPC`) in ccx's order of reading them, then those of the ties.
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
    let mut changes = contact::ChangeCards::default();
    let mut couplings = couplings::CouplingSequence::default();
    let mut cards = Vec::new();
    for card in cards::read_cards(source, path, log)? {
        couplings.next(&card)?;
        if let Some(read) = changes.reader_of(&card.keyword) {
            cards.push((100, read, card));
            continue;
        }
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
            keyword if seen_step => {
                if let Some(name) = before_first_step(keyword) {
                    let message = format!("{name} must be placed before the first *STEP");
                    return Err(card.error(message));
                }
            }
            _ => {}
        }
        if let Some((order, read)) = ordered_reader(&card)? {
            cards.push((order, read, card));
        }
    }
    couplings.finish()?;
    cards.sort_by_key(|(order, ..)| *order);
    let mut reader = DeckReader {
        model: Model::default(),
        equations: Equations::default(),
        history: StepHistory::new(log.clone()),
        distributions: Vec::new(),
        distributed_elements: HashMap::new(),
        diagnostics: log.clone(),
        nonlinear_only: None,
        without_contact: None,
        changing: None,
        coupling: None,
        nodal_thickness: HashMap::new(),
        with_nodal_thickness: BTreeMap::new(),
        rotating_nodes: HashMap::new(),
    };
    for (_, Reader(read), card) in &cards {
        read(&mut reader, card)?;
    }
    let mut deck = reader.finish()?;
    deck.heading = heading;
    Ok(deck)
}

/// The cards that are read before the steps wherever they stand in the file, by their name
/// with blanks: their place has to be checked while the file is read.
fn before_first_step(keyword: &str) -> Option<&'static str> {
    match keyword {
        "*TRANSFORM" => Some("*TRANSFORM"),
        "*EQUATION" => Some("*EQUATION"),
        "*MPC" => Some("*MPC"),
        "*RIGIDBODY" => Some("*RIGID BODY"),
        "*DISTRIBUTINGCOUPLING" => Some("*DISTRIBUTING COUPLING"),
        "*PRE-TENSIONSECTION" => Some("*PRE-TENSION SECTION"),
        "*TIE" => Some("*TIE"),
        "*SURFACEINTERACTION" => Some("*SURFACE INTERACTION"),
        "*SURFACEBEHAVIOR" => Some("*SURFACE BEHAVIOR"),
        "*FRICTION" => Some("*FRICTION"),
        "*CONTACTPAIR" => Some("*CONTACT PAIR"),
        "*NODALTHICKNESS" => Some("*NODAL THICKNESS"),
        "*BEAMSECTION" => Some("*BEAM SECTION"),
        "*SHELLSECTION" => Some("*SHELL SECTION"),
        "*NORMAL" => Some("*NORMAL"),
        "*COUPLING" => Some("*COUPLING"),
        _ => None,
    }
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
    Keyword::ordered("*CREEP", 60, DeckReader::read_creep),
    Keyword::ordered("*CYCLICHARDENING", 60, DeckReader::read_cyclic_hardening),
    Keyword::ordered("*ELASTIC", 60, DeckReader::read_elastic),
    Keyword::ordered(
        "*DEFORMATIONPLASTICITY",
        60,
        DeckReader::read_deformation_plasticity,
    ),
    Keyword::ordered("*DENSITY", 60, DeckReader::read_density),
    Keyword::ordered("*DEPVAR", 60, DeckReader::read_depvar),
    Keyword::ordered("*HYPERELASTIC", 60, DeckReader::read_hyperelastic),
    Keyword::ordered("*HYPERFOAM", 60, DeckReader::read_hyperfoam),
    Keyword::ordered("*MOHRCOULOMB", 60, DeckReader::read_mohr_coulomb),
    Keyword::ordered(
        "*MOHRCOULOMBHARDENING",
        60,
        DeckReader::read_mohr_coulomb_hardening,
    ),
    Keyword::ordered("*PLASTIC", 60, DeckReader::read_plastic),
    Keyword::ordered("*USERMATERIAL", 60, DeckReader::read_user_material),
    Keyword::ordered("*DISTRIBUTION", 65, DeckReader::read_distribution),
    Keyword::ordered("*ORIENTATION", 70, DeckReader::read_orientation),
    Keyword::ordered("*TIE", 72, DeckReader::read_tie),
    Keyword::ordered(
        "*SURFACEINTERACTION",
        75,
        DeckReader::read_surface_interaction,
    ),
    Keyword::ordered("*SURFACEBEHAVIOR", 75, DeckReader::read_surface_behavior),
    Keyword::ordered("*FRICTION", 75, DeckReader::read_friction),
    Keyword::ordered("*AMPLITUDE", 80, DeckReader::read_amplitude),
    Keyword::ordered("*CONTACTPAIR", 90, DeckReader::read_contact_pair),
    Keyword::ordered("*COUPLING", 95, DeckReader::read_coupling),
    Keyword::ordered("*KINEMATIC", 95, DeckReader::read_kinematic),
    Keyword::ordered("*DISTRIBUTING", 95, DeckReader::read_distributing),
    Keyword::ordered("*CHANGEFRICTION", 100, DeckReader::read_change_friction),
    Keyword::ordered(
        "*CHANGESURFACEBEHAVIOR",
        100,
        DeckReader::read_change_surface_behavior,
    ),
    Keyword::ordered("*SOLIDSECTION", 100, DeckReader::read_solid_section),
    Keyword::ordered("*NODALTHICKNESS", 100, DeckReader::read_nodal_thickness),
    Keyword::ordered("*MEMBRANESECTION", 100, DeckReader::read_membrane_section),
    Keyword::ordered("*BEAMSECTION", 100, DeckReader::read_beam_section),
    Keyword::ordered("*SHELLSECTION", 100, DeckReader::read_shell_section),
    Keyword::ordered("*NORMAL", 100, DeckReader::read_normal),
    Keyword::ordered("*BOUNDARY", 100, DeckReader::read_boundary),
    Keyword::ordered("*EQUATION", 100, DeckReader::read_equation),
    Keyword::ordered(
        "*DISTRIBUTINGCOUPLING",
        100,
        DeckReader::read_distributing_coupling,
    ),
    Keyword::ordered("*RIGIDBODY", 100, DeckReader::read_rigid_body),
    Keyword::ordered("*MPC", 100, DeckReader::read_mpc),
    Keyword::ordered(
        "*PRE-TENSIONSECTION",
        100,
        DeckReader::read_pretension_section,
    ),
    Keyword::ordered("*STEP", 100, DeckReader::read_step),
    Keyword::ordered("*STATIC", 100, DeckReader::read_static),
    Keyword::ordered("*VISCO", 100, DeckReader::read_visco),
    Keyword::ordered("*NOANALYSIS", 100, DeckReader::read_no_analysis),
    Keyword::ordered("*CLOAD", 100, DeckReader::read_cload),
    Keyword::ordered("*DLOAD", 100, DeckReader::read_dload),
    Keyword::ordered("*DSLOAD", 100, DeckReader::read_dsload),
    Keyword::ordered("*NODEPRINT", 100, DeckReader::read_node_print),
    Keyword::ordered("*ELPRINT", 100, DeckReader::read_element_print),
    Keyword::ordered("*NODEFILE", 100, DeckReader::read_node_file),
    Keyword::ordered("*ELFILE", 100, DeckReader::read_element_file),
    Keyword::ordered("*SECTIONPRINT", 100, DeckReader::read_section_print),
    Keyword::ordered("*CONTACTPRINT", 100, DeckReader::read_contact_print),
    Keyword::ordered("*CONTACTFILE", 100, DeckReader::read_contact_file),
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
    /// The error of the first card that is not handled in a deck with a contact pair.
    without_contact: Option<Error>,
    /// The surface interaction the last `*CHANGE FRICTION` or `*CHANGE SURFACE BEHAVIOR`
    /// card names, by its index in the model.
    changing: Option<usize>,
    /// The last `*COUPLING` card, until the card after it is read.
    coupling: Option<couplings::CouplingCard>,
    /// The thicknesses that `*NODAL THICKNESS` gives nodes: the first and the second one, for
    /// beams.
    nodal_thickness: HashMap<NodeId, (f64, Option<f64>)>,
    /// The elements, by index, whose section has `NODAL THICKNESS`, with the section's card.
    with_nodal_thickness: BTreeMap<usize, Rc<Card>>,
    /// The nodes of the shell and beam elements, which have the DOFs 4 to 6, each with the
    /// family.
    rotating_nodes: HashMap<NodeId, Family>,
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
    /// The elements of the set `name` for a card that takes solid elements; the error is the
    /// message for the card.
    fn solid_element_set(&self, name: &str) -> std::result::Result<&Vec<ElementId>, String> {
        let sets = &self.model.element_sets;
        let ids = sets
            .get(name)
            .ok_or_else(|| format!("element set {name} is not defined"))?;
        let coupling = |id: &&ElementId| self.model.coupling_elements.contains_key(id);
        match ids.iter().find(coupling) {
            Some(id) => Err(format!(
                "element set {name} holds the {COUPLING_ELEMENT_LABEL} element {id}"
            )),
            None => Ok(ids),
        }
    }

    fn finish(mut self) -> Result<Deck> {
        self.apply_nodal_thickness()?;
        let mut steps = self.history.finish().map_err(Error::Model)?;
        drop_equivalent_plastic_strain(&self.model, &mut steps, &self.diagnostics);
        requests::check_energy_requested_from_start(&steps)?;
        if let Some(error) = self.nonlinear_only
            && steps.iter().any(Step::nonlinear)
        {
            return Err(error);
        }
        if let Some(error) = self.without_contact
            && !self.model.contact_pairs.is_empty()
        {
            return Err(error);
        }
        for element in &self.model.elements {
            let materials = self.model.materials_of(element);
            if materials.is_empty() {
                let message = format!("element {} has no *SOLID SECTION", element.id);
                return Err(Error::Model(message));
            }
            for material in materials {
                materials::check_law(&self.model.materials[material])?;
            }
        }
        add_shell_orientations(&mut self.model);
        materials::check_laws_in_steps(&self.model, &steps)?;
        contact::check_steps(&self.model, &steps)?;
        let density_loads = steps.iter().flat_map(|step| {
            let gravity = step.gravity.keys().map(|id| (id, "GRAV"));
            gravity.chain(step.centrifugal.keys().map(|id| (id, "CENTRIF")))
        });
        for (id, label) in density_loads {
            let element = &self.model.elements[self.model.element_index[id]];
            for material in self.model.materials_of(element) {
                let material = &self.model.materials[material];
                if material.density.is_none() {
                    return Err(Error::Model(format!(
                        "element {id} has a {label} load but material {} has no *DENSITY",
                        material.name
                    )));
                }
            }
        }
        let mut model = self.model;
        let mut equations = self.equations;
        for warning in expand(&mut model, &mut equations, &mut steps)? {
            self.diagnostics.push(Diagnostic::Warning(warning));
        }
        model.add_mode_nodes();
        // ccx makes the MPCs of the ties once the cards of the first step are read
        // (CalculiX.c), so the boundary conditions of that step count as taken DOFs.
        let prescribed = steps.first().map(|step| &step.prescribed_displacements);
        let prescribed = prescribed
            .into_iter()
            .flat_map(|values| values.keys().copied());
        let warnings = tie_slave_nodes(&mut model, &mut equations, &prescribed.collect())?;
        for warning in warnings {
            self.diagnostics.push(Diagnostic::Warning(warning));
        }
        // Check mode must see MPCs that cannot be solved for their dependent DOFs: every
        // step meets the same error when it eliminates them.
        cascade(equations.as_slice())?;
        if steps.iter().any(Step::nonlinear) {
            equations.check_nonlinear_apart().map_err(Error::Model)?;
        }
        crate::contact::adjust_slave_nodes(&mut model);
        Ok(Deck {
            model,
            equations,
            steps,
            heading: Vec::new(),
        })
    }
}

/// ccx calinput.f: without a material card that keeps an equivalent plastic strain (ccx
/// `iplas`, set when the card is read and kept when a later card replaces the law), the
/// requests for it are dropped with a warning.
fn drop_equivalent_plastic_strain(model: &Model, steps: &mut [Step], diagnostics: &DiagnosticLog) {
    let kept = model
        .materials
        .iter()
        .flat_map(Material::laws_read)
        .any(|law| {
            matches!(
                law,
                LawDefinition::Creep(_)
                    | LawDefinition::DeformationPlasticity(_)
                    | LawDefinition::MohrCoulomb(_)
                    | LawDefinition::OrthotropicPlastic(_)
                    | LawDefinition::Plastic(_)
            )
        });
    if kept {
        return;
    }
    let requested = |print: &PrintRequest| {
        matches!(
            print,
            PrintRequest::Element(print)
                if print.output == ElementOutput::EquivalentPlasticStrain
        )
    };
    let mut dropped = false;
    for step in steps {
        dropped |= step.files.equivalent_plastic_strain || step.prints.iter().any(requested);
        step.files.equivalent_plastic_strain = false;
        step.prints.retain(|print| !requested(print));
    }
    if dropped {
        diagnostics.push(Diagnostic::Warning(
            "the output of the equivalent plastic strain (PEEQ) is dropped: no material of the \
             deck is plastic or creeps"
                .to_string(),
        ));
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
        assert!(order("*ORIENTATION") < order("*TIE"));
        assert!(order("*TIE") < order("*SURFACEINTERACTION"));
        assert_eq!(order("*DISTRIBUTINGCOUPLING"), order("*EQUATION"));
        assert_eq!(order("*MPC"), order("*BOUNDARY"));
        assert!(order("*AMPLITUDE") < order("*STEP"));
        assert!(order("*CONTACTPAIR") < order("*COUPLING"));
        assert_eq!(order("*COUPLING"), order("*KINEMATIC"));
        assert!(order("*COUPLING") < order("*BOUNDARY"));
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
