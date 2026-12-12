//! The output request cards: `*NODE PRINT`, `*EL PRINT`, `*SECTION PRINT`, `*CONTACT PRINT`,
//! `*NODE FILE`, `*EL FILE`, `*CONTACT FILE` and `*OUTPUT`.

use super::DeckReader;
use super::cards::Card;
use super::history::{ElementFileLabel, Request};
use crate::elements::Family;
use crate::error::{Error, Result};
use crate::model::{
    ContactOutput, ContactPrint, ElementId, ElementOutput, ElementPrint, ElementType,
    LawDefinition, NodeOutput, NodePrint, PrintRequest, SectionPrint, Step, Totals,
};

impl DeckReader {
    pub(super) fn read_node_print(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NSET", "TOTALS", "GLOBAL", "FREQUENCY"])?;
        let set = card.required_param("NSET")?.to_string();
        if !self.model.node_sets.contains_key(&set) {
            return Err(card.error(format!("node set {set} is not defined")));
        }
        let totals = totals_param(card)?;
        // ccx nodeprints.f defaults to the local axes of transformed nodes.
        let global = global_param(card, false)?;
        let mut prints = Vec::new();
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                let output = match label.as_str() {
                    "U" => NodeOutput::Displacement,
                    "RF" => NodeOutput::ReactionForce,
                    "NT" => {
                        self.diagnostics.push(card.warning(NO_TEMPERATURES));
                        continue;
                    }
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

    pub(super) fn read_element_print(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET", "TOTALS", "GLOBAL", "FREQUENCY"])?;
        let set = card.required_param("ELSET")?.to_string();
        self.solid_element_set(&set)
            .map_err(|message| card.error(message))?;
        let totals = totals_param(card)?;
        // ccx elprints.f defaults to the material axes of oriented elements.
        let global = global_param(card, false)?;
        let mut prints = Vec::new();
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                let output = match label.as_str() {
                    "S" => ElementOutput::Stress,
                    "E" => ElementOutput::Strain,
                    "PEEQ" => ElementOutput::EquivalentPlasticStrain,
                    label if CONVERTED_TO_PEEQ.contains(&label) => {
                        self.diagnostics
                            .push(card.warning(converted_to_peeq(label)));
                        ElementOutput::EquivalentPlasticStrain
                    }
                    "SDV" => ElementOutput::StateVariables,
                    "COORD" => {
                        self.check_point_coordinates(&set)
                            .map_err(|message| data.error(message))?;
                        ElementOutput::Coordinates
                    }
                    "CENT" => ElementOutput::Centrifugal,
                    "ELSE" => ElementOutput::InternalEnergy,
                    "EVOL" => ElementOutput::Volume,
                    "ENER" => {
                        self.check_energy_density(&set)
                            .map_err(|message| data.error(message))?;
                        ElementOutput::EnergyDensity
                    }
                    other => {
                        return Err(data.error(format!("unsupported *EL PRINT output {other}")));
                    }
                };
                prints.push(ElementPrint {
                    set: set.clone(),
                    output,
                    totals,
                    global,
                });
            }
        }
        self.add_request(card, Request::ElementPrint(prints))
    }

    /// ccx finds the first 8 of the 50 points of a B32R beam only and prints anything for the
    /// others (printoutint.f). The error is the message for the card.
    fn check_point_coordinates(&self, set: &str) -> std::result::Result<(), String> {
        let is_beam = |id: &&ElementId| {
            let element = self.model.element_index.get(id);
            element.is_some_and(|&index| {
                matches!(self.model.elements[index].kind, ElementType::C3D20RBeam(_))
            })
        };
        match self.model.element_sets[set].iter().find(is_beam) {
            Some(id) => Err(format!(
                "COORD on *EL PRINT for the B32R element {id} is not supported"
            )),
            None => Ok(()),
        }
    }

    /// ENER on `*EL PRINT` for the element set `set` is written for linear elastic material;
    /// the error is the message for the card.
    fn check_energy_density(&self, set: &str) -> std::result::Result<(), String> {
        for id in &self.model.element_sets[set] {
            let element = &self.model.elements[self.model.element_index[id]];
            let materials = self.model.materials_of(element);
            if materials.is_empty() {
                return Err(format!(
                    "{ENERGY_DENSITY}: element {id} has no *SOLID SECTION before this card"
                ));
            }
            for material in materials {
                let material = &self.model.materials[material];
                let has = match &material.law {
                    Some(LawDefinition::Elastic(_)) => continue,
                    Some(law) => law.cards(),
                    None => "no law",
                };
                return Err(format!(
                    "{ENERGY_DENSITY} is supported for linear elastic material only, and \
                     material {} of element {id} has {has}",
                    material.name
                ));
            }
        }
        Ok(())
    }

    /// `*SECTION PRINT` (ccx sectionprints.f): SOF and SOM, and SOAREA, which ccx stores as
    /// SOF, all print the same statistics of the surface.
    pub(super) fn read_section_print(&mut self, card: &Card) -> Result<()> {
        self.history
            .check_in_step(&card.keyword)
            .map_err(|message| card.error(message))?;
        card.check_params(&["SURFACE", "NAME"])?;
        let surface = card.required_param("SURFACE")?.to_string();
        card.required_param("NAME")?;
        self.solid_surface(&surface)
            .map_err(|message| card.error(message))?;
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

    pub(super) fn read_node_file(&mut self, card: &Card) -> Result<()> {
        // ccx noelfiles.f defaults to global axes; the setting belongs to each label.
        let (labels, global) =
            file_labels(card, &["U", "RF", "NT"], &["GLOBAL", "FREQUENCY", "OUTPUT"])?;
        self.read_file_nodes(card)?;
        if labels.iter().any(|label| label == "NT") {
            self.diagnostics.push(card.warning(NO_TEMPERATURES));
        }
        let labels = labels
            .iter()
            .filter_map(|label| match label.as_str() {
                "U" => Some(NodeOutput::Displacement),
                "RF" => Some(NodeOutput::ReactionForce),
                _ => None,
            })
            .collect();
        let request = Request::NodeFile {
            labels,
            local: !global,
        };
        self.add_request(card, request)
    }

    pub(super) fn read_element_file(&mut self, card: &Card) -> Result<()> {
        let supported = [&["S", "E", "PEEQ", "SDV", "ERR", "NOE"], CONVERTED_TO_PEEQ].concat();
        let parameters = ["GLOBAL", "FREQUENCY", "POSITION", "OUTPUT", "SECTIONFORCES"];
        let (labels, global) = file_labels(card, &supported, &parameters)?;
        if !global && self.model.has_shells() {
            return Err(card.error(
                "GLOBAL=NO on *EL FILE in a deck with shell elements, where ccx writes local \
                 stresses and strains, is not supported",
            ));
        }
        self.read_file_nodes(card)?;
        if card.params.iter().any(|p| p.name == "SECTIONFORCES") {
            self.read_section_forces(card)?;
        }
        // ccx noelfiles.f does not know the parameter and warns; its .frd holds values at the
        // nodes whatever the deck asks for.
        if card.params.iter().any(|p| p.name == "POSITION") {
            self.diagnostics.push(card.warning(
                "*EL FILE: POSITION= has no effect, as in ccx 2.24, which does not recognize the \
                 parameter: the .frd file holds values at the nodes",
            ));
        }
        let labels = labels
            .iter()
            .map(|label| match label.as_str() {
                "S" => ElementFileLabel::Stress,
                "E" => ElementFileLabel::Strain,
                "PEEQ" => ElementFileLabel::EquivalentPlasticStrain,
                "SDV" => ElementFileLabel::StateVariables,
                "ERR" => ElementFileLabel::StressError,
                "NOE" => ElementFileLabel::NoStressError,
                label => {
                    self.diagnostics
                        .push(card.warning(converted_to_peeq(label)));
                    ElementFileLabel::EquivalentPlasticStrain
                }
            })
            .collect();
        self.add_request(card, Request::ElementFile(labels))
    }

    /// `SECTION FORCES` (ccx noelfiles.f): beams and trusses write their section forces in
    /// place of the stresses, on their original nodes, so the output must be `OUTPUT=2D` once
    /// the card is read. ccx drops the parameter without a word when `OUTPUT=3D` follows it on
    /// the card; here that is the error as well.
    fn read_section_forces(&mut self, card: &Card) -> Result<()> {
        let mut elements = self.model.structural_elements.values();
        if !elements.any(|element| matches!(element.spec.family, Family::Beam | Family::Truss)) {
            return Err(card.error(
                "SECTION FORCES in a deck without beam or truss elements is not supported",
            ));
        }
        if self.model.expanded_output {
            return Err(card.error(
                "SECTION FORCES and OUTPUT=3D are mutually exclusive, as in ccx: the output of \
                 the deck must be set to OUTPUT=2D on this or an earlier file card of the \
                 first step",
            ));
        }
        self.model.section_forces = true;
        Ok(())
    }

    /// `OUTPUT=` of a file card (ccx noelfiles.f): the last one in the first step holds for
    /// every file card of the deck.
    fn read_file_nodes(&mut self, card: &Card) -> Result<()> {
        if !card.params.iter().any(|p| p.name == "OUTPUT") {
            return Ok(());
        }
        if self.model.structural_elements.is_empty() {
            return Err(card.error(format!(
                "OUTPUT= on {} in a deck without structural elements is not supported",
                card.keyword
            )));
        }
        let expanded = match card.param("OUTPUT") {
            Some("2D") => false,
            Some("3D") => true,
            other => {
                let value = other.unwrap_or_default();
                return Err(card.error(format!("unsupported OUTPUT={value}")));
            }
        };
        if self.history.in_first_step() {
            self.model.expanded_output = expanded;
        } else if expanded != self.model.expanded_output {
            self.diagnostics.push(card.warning(
                "OUTPUT= on a file card has no effect in all but the first step, as in ccx",
            ));
        }
        Ok(())
    }

    /// `*CONTACT PRINT` (ccx contactprints.f): CDIS, CSTR and CELS for every contact element,
    /// whatever `NSET=` says, and CF for the contact pair whose surfaces `SLAVE=` and
    /// `MASTER=` name.
    /// ccx reads the first four characters of a label; the names it documents are accepted.
    pub(super) fn read_contact_print(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["TOTALS", "FREQUENCY", "SLAVE", "MASTER", "NSET"])?;
        self.check_contact_pair(card, "*CONTACT PRINT")?;
        // ccx contactprints.f does not know the parameter and warns.
        if card.params.iter().any(|p| p.name == "NSET") {
            self.diagnostics.push(card.warning(
                "*CONTACT PRINT: NSET= has no effect, as in ccx 2.24, which does not recognize \
                 the parameter and prints every contact element",
            ));
        }
        let totals = totals_param(card)?;
        let surfaces = (card.param("SLAVE"), card.param("MASTER"));
        let pair =
            self.model.contact_pairs.iter().position(|pair| {
                surfaces == (Some(pair.slave.as_str()), Some(pair.master.as_str()))
            });
        let mut prints = Vec::new();
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                let output = match label.as_str() {
                    "CDIS" | "CDISP" => ContactOutput::Displacement,
                    "CSTR" | "CSTRE" | "CSTRESS" => ContactOutput::Stress,
                    "CELS" => ContactOutput::SpringEnergy,
                    "CF" if self.model.node_to_surface_contact() => {
                        return Err(data.error(
                            "*CONTACT PRINT: CF with node-to-surface contact is not supported",
                        ));
                    }
                    "CF" => ContactOutput::Force {
                        pair: pair.ok_or_else(|| {
                            data.error("*CONTACT PRINT: no existing contact pair defined")
                        })?,
                    },
                    other => {
                        return Err(
                            data.error(format!("unsupported *CONTACT PRINT output {other}"))
                        );
                    }
                };
                prints.push(ContactPrint { output, totals });
            }
        }
        self.add_request(card, Request::ContactPrint(prints))
    }

    /// `*CONTACT FILE` (ccx noelfiles.f): CDIS and CSTR, each of which asks for the whole
    /// CONTACT block.
    pub(super) fn read_contact_file(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["FREQUENCY"])?;
        self.check_contact_pair(card, "*CONTACT FILE")?;
        let mut block = false;
        for data in &card.data {
            for label in data.fields.iter().filter(|f| !f.is_empty()) {
                if !CONTACT_FILE_LABELS.contains(&label.as_str()) {
                    return Err(data.error(format!("unsupported *CONTACT FILE output {label}")));
                }
                block = true;
            }
        }
        self.add_request(card, Request::ContactFile { block })
    }

    /// Without a contact pair ccx writes headers without rows; ccx-rs does not.
    fn check_contact_pair(&self, card: &Card, name: &str) -> Result<()> {
        if self.model.contact_pairs.is_empty() {
            return Err(card.error(format!(
                "{name} in a deck without a *CONTACT PAIR is not supported"
            )));
        }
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
    pub(super) fn read_output(&mut self, card: &Card) -> Result<()> {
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
}

/// ccx calinput.f: without temperatures it drops a request for them with a warning.
const NO_TEMPERATURES: &str =
    "the output NT is requested, but there are no temperatures: it is not written, as in ccx";

const CONTACT_FILE_LABELS: &[&str] = &["CDIS", "CDISP", "CSTR", "CSTRE", "CSTRESS"];

/// The labels of `*EL PRINT` and `*EL FILE` that ccx converts into PEEQ with a warning
/// (elprints.f, noelfiles.f).
const CONVERTED_TO_PEEQ: &[&str] = &["PE", "CEEQ"];

fn converted_to_peeq(label: &str) -> String {
    format!(
        "the output {label} is the equivalent plastic strain PEEQ: ccx makes no distinction \
         between PEEQ, CEEQ, CE and PE"
    )
}

/// Output labels of a `*NODE FILE` / `*EL FILE` card, each one of `supported`, and its
/// `GLOBAL=` setting (default YES). `parameters` are the ones the card may carry.
fn file_labels(
    card: &Card,
    supported: &[&str],
    parameters: &[&str],
) -> Result<(Vec<String>, bool)> {
    card.check_params(parameters)?;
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

/// `TOTALS=YES|ONLY|NO` of a print card; without the parameter no totals.
fn totals_param(card: &Card) -> Result<Totals> {
    match card.param("TOTALS") {
        None | Some("NO") => Ok(Totals::No),
        Some("YES") => Ok(Totals::Yes),
        Some("ONLY") => Ok(Totals::Only),
        Some(other) => Err(card.error(format!("unsupported TOTALS={other}"))),
    }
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

const ENERGY_DENSITY: &str = "*EL PRINT output ENER";
/// ccx CalculiX.c: the internal energy sums the work of every increment, so a nonlinear step
/// cannot be the first to ask for an energy after an earlier step. ccx stops there with an
/// error.
pub(super) fn check_energy_requested_from_start(steps: &[Step]) -> Result<()> {
    let request = |step: &Step| {
        step.prints.iter().find_map(|print| match print {
            PrintRequest::Element(print) if print.output == ElementOutput::InternalEnergy => {
                Some("ELSE on *EL PRINT")
            }
            PrintRequest::Element(print) if print.output == ElementOutput::EnergyDensity => {
                Some("ENER on *EL PRINT")
            }
            PrintRequest::Contact(print) if print.output == ContactOutput::SpringEnergy => {
                Some("CELS on *CONTACT PRINT")
            }
            _ => None,
        })
    };
    let first = steps
        .iter()
        .enumerate()
        .find_map(|(index, step)| request(step).map(|label| (index, label)));
    match first {
        Some((first, label)) if first > 0 && steps[first].nonlinear() => {
            Err(Error::Model(format!(
                "in nonlinear calculations energy output requests must be specified in the \
                 first step, and step {} is the first with {label}",
                first + 1
            )))
        }
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use crate::input::{DeckSource, read_deck};
    use crate::model::{ElementOutput, PrintRequest, Totals};

    /// One C3D8 cube with a step holding `card`.
    fn deck_with(card: &str) -> String {
        format!(
            "*NODE,NSET=NALL\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n\
             8,0,1,1\n*ELEMENT,TYPE=C3D8,ELSET=EALL\n1,1,2,3,4,5,6,7,8\n*MATERIAL,NAME=STEEL\n\
             *ELASTIC\n210000.,0.3\n*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL\n*BOUNDARY\n\
             1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n{card}\n*END STEP\n"
        )
    }

    /// The (output, totals) of the element prints of the step with `card`.
    fn element_prints(card: &str) -> Vec<(ElementOutput, Totals)> {
        let source = DeckSource::in_memory([("job.inp", deck_with(card))]);
        let deck = read_deck(&source, "job.inp", &mut Vec::new()).expect("deck reads");
        deck.steps[0]
            .prints
            .iter()
            .map(|print| match print {
                PrintRequest::Element(print) => (print.output, print.totals),
                other => panic!("not an element print: {other:?}"),
            })
            .collect()
    }

    #[test]
    fn a_request_for_nt_is_dropped_with_a_warning() {
        for (cards, prints, displacement) in [
            ("*NODE PRINT,NSET=NALL\nNT,U", 1, false),
            ("*NODE PRINT,NSET=NALL\nNT", 0, false),
            ("*NODE FILE\nU,NT,RF", 0, true),
            ("*NODE FILE\nNT", 0, false),
        ] {
            let source = DeckSource::in_memory([("job.inp", deck_with(cards))]);
            let mut diagnostics = Vec::new();
            let deck = read_deck(&source, "job.inp", &mut diagnostics).expect("deck reads");
            let step = &deck.steps[0];
            assert_eq!(step.prints.len(), prints, "{cards}");
            assert_eq!(step.files.displacement, displacement, "{cards}");
            assert_eq!(step.files.reaction_force, displacement, "{cards}");
            let warnings = format!("{diagnostics:?}");
            assert!(warnings.contains("no temperatures"), "{cards}: {warnings}");
        }
    }

    fn read_error(card: &str) -> String {
        let source = DeckSource::in_memory([("job.inp", deck_with(card))]);
        read_deck(&source, "job.inp", &mut Vec::new())
            .map(|_| ())
            .expect_err("deck is rejected")
            .to_string()
    }

    #[test]
    fn el_print_else_is_the_internal_energy_without_totals() {
        assert_eq!(
            element_prints("*EL PRINT,ELSET=EALL\nELSE"),
            [(ElementOutput::InternalEnergy, Totals::No)]
        );
    }

    #[test]
    fn el_print_ener_is_the_internal_energy_density() {
        assert_eq!(
            element_prints("*EL PRINT,ELSET=EALL\nS,ENER"),
            [
                (ElementOutput::Stress, Totals::No),
                (ElementOutput::EnergyDensity, Totals::No)
            ]
        );
    }

    #[test]
    fn el_print_totals_applies_to_every_output_of_the_card() {
        assert_eq!(
            element_prints("*EL PRINT,ELSET=EALL,TOTALS=YES\nS,ELSE"),
            [
                (ElementOutput::Stress, Totals::Yes),
                (ElementOutput::InternalEnergy, Totals::Yes)
            ]
        );
        assert_eq!(
            element_prints("*EL PRINT,ELSET=EALL,TOTALS=ONLY\nELSE"),
            [(ElementOutput::InternalEnergy, Totals::Only)]
        );
        assert_eq!(
            element_prints("*EL PRINT,ELSET=EALL,TOTALS=NO\nELSE"),
            [(ElementOutput::InternalEnergy, Totals::No)]
        );
    }

    #[test]
    fn an_el_print_totals_value_ccx_does_not_know_is_an_error_naming_it_and_its_line() {
        let error = read_error("*EL PRINT,ELSET=EALL,TOTALS=SOME\nELSE");

        assert!(error.contains("unsupported TOTALS=SOME"), "{error}");
        assert!(error.contains("line 23 of job.inp"), "{error}");
    }

    /// A first step without an energy request and a second step with one.
    fn deck_with_energy_from_step_two(second_step: &str) -> String {
        deck_with("*NODE PRINT,NSET=NALL\nU").replace(
            "*END STEP\n",
            &format!("*END STEP\n{second_step}\n*STATIC\n*EL PRINT,ELSET=EALL\nELSE\n*END STEP\n"),
        )
    }

    #[test]
    fn an_energy_request_that_starts_in_a_later_nonlinear_step_is_an_error_as_in_ccx() {
        let deck = deck_with_energy_from_step_two("*STEP,NLGEOM");
        let source = DeckSource::in_memory([("job.inp", deck)]);

        let error = read_deck(&source, "job.inp", &mut Vec::new())
            .map(|_| ())
            .expect_err("deck is rejected")
            .to_string();

        assert!(
            error.contains(
                "in nonlinear calculations energy output requests must be specified in the \
                 first step, and step 2 is the first with ELSE"
            ),
            "{error}"
        );
    }

    #[test]
    fn an_energy_request_may_start_in_a_later_linear_step() {
        let deck = deck_with_energy_from_step_two("*STEP");
        let source = DeckSource::in_memory([("job.inp", deck)]);

        let deck = read_deck(&source, "job.inp", &mut Vec::new()).expect("deck reads");

        assert_eq!(deck.steps[1].prints.len(), 2);
    }

    #[test]
    fn the_other_whole_element_outputs_of_el_print_are_still_errors_naming_label_and_line() {
        for label in ["ELKE", "EMAS", "EBHE"] {
            let error = read_error(&format!("*EL PRINT,ELSET=EALL,TOTALS=YES\n{label}"));

            assert!(
                error.contains(&format!("unsupported *EL PRINT output {label}")),
                "{error}"
            );
            assert!(error.contains("line 24 of job.inp"), "{error}");
        }
    }
}

#[cfg(test)]
mod contact_tests {
    use crate::input::{DeckSource, read_deck};
    use crate::model::{ContactOutput, PrintRequest, Step, Totals};

    /// Two C3D8 cubes on top of each other with a surface-to-surface contact pair and a step
    /// holding `cards`.
    fn deck_with(cards: &str) -> String {
        format!(
            "*NODE,NSET=NALL\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n\
             8,0,1,1\n11,0,0,1\n12,1,0,1\n13,1,1,1\n14,0,1,1\n15,0,0,2\n16,1,0,2\n17,1,1,2\n\
             18,0,1,2\n*ELEMENT,TYPE=C3D8,ELSET=EALL\n1,1,2,3,4,5,6,7,8\n\
             2,11,12,13,14,15,16,17,18\n*MATERIAL,NAME=STEEL\n*ELASTIC\n210000.,0.3\n\
             *SOLID SECTION,ELSET=EALL,MATERIAL=STEEL\n*SURFACE,NAME=SLAVE\n2,S1\n\
             *SURFACE,NAME=MASTER\n1,S2\n*SURFACE INTERACTION,NAME=SI\n\
             *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n\
             *CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE\nSLAVE,MASTER\n*BOUNDARY\n\
             1,1,3\n2,1,3\n3,1,3\n4,1,3\n*STEP\n*STATIC\n{cards}\n*END STEP\n"
        )
    }

    /// Line number of the first card put into the step.
    const CARD_LINE: usize = 41;

    fn steps(deck: String) -> Vec<Step> {
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new())
            .expect("deck reads")
            .steps
    }

    fn contact_prints(step: &Step) -> Vec<(ContactOutput, Totals)> {
        step.prints
            .iter()
            .filter_map(|print| match print {
                PrintRequest::Contact(print) => Some((print.output, print.totals)),
                _ => None,
            })
            .collect()
    }

    fn read_error(deck: String) -> String {
        let source = DeckSource::in_memory([("job.inp", deck)]);
        read_deck(&source, "job.inp", &mut Vec::new())
            .map(|_| ())
            .expect_err("deck is rejected")
            .to_string()
    }

    #[test]
    fn contact_print_reads_the_displacement_the_stress_and_the_spring_energy() {
        let steps = steps(deck_with("*CONTACT PRINT\nCDIS,CSTR\nCELS"));

        assert_eq!(
            contact_prints(&steps[0]),
            [
                (ContactOutput::Displacement, Totals::No),
                (ContactOutput::Stress, Totals::No),
                (ContactOutput::SpringEnergy, Totals::No)
            ]
        );
    }

    #[test]
    fn contact_print_reads_the_force_statistics_of_the_pair_named_by_slave_and_master() {
        let steps = steps(deck_with(
            "*CONTACT PRINT,SLAVE=SLAVE,MASTER=MASTER\nCF,CSTR",
        ));

        assert_eq!(
            contact_prints(&steps[0]),
            [
                (ContactOutput::Force { pair: 0 }, Totals::No),
                (ContactOutput::Stress, Totals::No)
            ]
        );
    }

    #[test]
    fn force_statistics_need_the_surfaces_of_a_contact_pair_as_in_ccx() {
        for card in [
            "*CONTACT PRINT\nCF",
            "*CONTACT PRINT,SLAVE=SLAVE\nCF",
            "*CONTACT PRINT,MASTER=MASTER\nCF",
            "*CONTACT PRINT,SLAVE=MASTER,MASTER=SLAVE\nCF",
            "*CONTACT PRINT,SLAVE=SLAVE,MASTER=NONE\nCF",
        ] {
            let error = read_error(deck_with(card));

            assert!(
                error.contains("*CONTACT PRINT: no existing contact pair defined"),
                "{card}: {error}"
            );
            let line = CARD_LINE + 1;
            assert!(
                error.contains(&format!("line {line} of job.inp")),
                "{error}"
            );
        }
    }

    #[test]
    fn the_longer_variable_names_ccx_accepts_are_the_same_outputs() {
        let print = steps(deck_with(
            "*CONTACT PRINT\nCDISP,CSTRE,CSTRESS\n*CONTACT FILE\nCDISP",
        ));

        assert_eq!(
            contact_prints(&print[0]),
            [
                (ContactOutput::Displacement, Totals::No),
                (ContactOutput::Stress, Totals::No),
                (ContactOutput::Stress, Totals::No)
            ]
        );
        assert!(print[0].files.contact);
        for label in ["CSTR", "CSTRE", "CSTRESS", "CDIS"] {
            let file = steps(deck_with(&format!("*CONTACT FILE\n{label}")));
            assert!(file[0].files.contact, "{label}");
        }
    }

    #[test]
    fn contact_print_totals_applies_to_every_output_of_the_card() {
        let yes = steps(deck_with("*CONTACT PRINT,TOTALS=YES\nCDIS,CELS"));
        let only = steps(deck_with("*CONTACT PRINT,TOTALS=ONLY\nCELS"));

        assert_eq!(
            contact_prints(&yes[0]),
            [
                (ContactOutput::Displacement, Totals::Yes),
                (ContactOutput::SpringEnergy, Totals::Yes)
            ]
        );
        assert_eq!(
            contact_prints(&only[0]),
            [(ContactOutput::SpringEnergy, Totals::Only)]
        );
    }

    #[test]
    fn a_step_without_a_contact_file_card_has_no_contact_block() {
        let steps = steps(deck_with("*CONTACT PRINT\nCDIS"));

        assert!(!steps[0].files.contact);
    }

    /// `deck_with(first)` followed by a second step holding `second`.
    fn two_steps(first: &str, second: &str) -> String {
        deck_with(first).replace(
            "*END STEP\n",
            &format!("*END STEP\n*STEP\n*STATIC\n{second}\n*END STEP\n"),
        )
    }

    #[test]
    fn contact_requests_carry_over_until_a_card_of_their_kind_replaces_them() {
        let first = "*NODE PRINT,NSET=NALL\nU\n*CONTACT PRINT\nCDIS,CSTR\n*CONTACT FILE\nCDIS";
        let kept = steps(two_steps(first, "*NODE PRINT,NSET=NALL\nRF"));
        let replaced = steps(two_steps(
            first,
            "*CONTACT PRINT\nCDISP\n*CONTACT PRINT\nCSTR",
        ));
        let dropped = steps(two_steps(first, "*CONTACT PRINT\n*CONTACT FILE"));

        assert_eq!(contact_prints(&kept[1]).len(), 2);
        assert!(kept[1].files.contact);
        assert_eq!(
            contact_prints(&replaced[1]),
            [
                (ContactOutput::Displacement, Totals::No),
                (ContactOutput::Stress, Totals::No)
            ]
        );
        // The node print of the first step is kept: a contact card replaces contact requests.
        assert_eq!(replaced[1].prints.len(), 3);
        assert!(contact_prints(&dropped[1]).is_empty());
        assert!(!dropped[1].files.contact);
    }

    #[test]
    fn frequency_on_a_contact_card_sets_the_output_frequency_of_the_job() {
        let print = steps(deck_with("*CONTACT PRINT,FREQUENCY=3\nCDIS"));
        let file = steps(deck_with("*CONTACT FILE,FREQUENCY=4\nCDIS"));
        let none = steps(deck_with(
            "*CONTACT PRINT,FREQUENCY=0\nCDIS\n*CONTACT FILE,FREQUENCY=0\nCDIS",
        ));

        assert_eq!(print[0].output_frequency, 3);
        assert_eq!(file[0].output_frequency, 4);
        assert!(contact_prints(&none[0]).is_empty());
        assert!(!none[0].files.contact);
        assert_eq!(none[0].output_frequency, 1);
    }

    #[test]
    fn contact_outputs_ccx_rs_does_not_write_are_errors_naming_label_and_line() {
        for (card, label) in [
            ("*CONTACT PRINT", "CFN"),
            ("*CONTACT PRINT", "CFS"),
            ("*CONTACT PRINT", "CNUM"),
            ("*CONTACT PRINT", "PCON"),
            ("*CONTACT PRINT", "CSTRAIN"),
            ("*CONTACT FILE", "CELS"),
            ("*CONTACT FILE", "PCON"),
            ("*CONTACT FILE", "CF"),
        ] {
            let error = read_error(deck_with(&format!("{card}\n{label}")));

            assert!(
                error.contains(&format!("unsupported {card} output {label}")),
                "{error}"
            );
            let line = CARD_LINE + 1;
            assert!(
                error.contains(&format!("line {line} of job.inp")),
                "{error}"
            );
        }
    }

    #[test]
    fn contact_card_parameters_ccx_rs_does_not_handle_are_errors() {
        for (card, parameter) in [
            ("*CONTACT PRINT,TIME POINTS=T1\nCDIS", "TIMEPOINTS"),
            ("*CONTACT PRINT,GLOBAL=YES\nCDIS", "GLOBAL"),
            ("*CONTACT FILE,TOTALS=YES\nCDIS", "TOTALS"),
            ("*CONTACT FILE,TIME POINTS=T1\nCDIS", "TIMEPOINTS"),
            ("*CONTACT FILE,GLOBAL=NO\nCDIS", "GLOBAL"),
        ] {
            let error = read_error(deck_with(card));

            assert!(
                error.contains(&format!("unsupported parameter {parameter} on *CONTACT")),
                "{error}"
            );
            assert!(
                error.contains(&format!("line {CARD_LINE} of job.inp")),
                "{error}"
            );
        }
        let error = read_error(deck_with("*CONTACT PRINT,TOTALS=SOME\nCELS"));
        assert!(error.contains("unsupported TOTALS=SOME"), "{error}");
        let error = read_error(deck_with("*CONTACT FILE,FREQUENCY=1.5\nCDIS"));
        assert!(error.contains("FREQUENCY=1.5 is not an integer"), "{error}");
    }

    #[test]
    fn contact_output_stays_an_unsupported_keyword() {
        let error = read_error(deck_with("*CONTACT OUTPUT\nCDIS"));

        assert!(
            error.contains("unsupported keyword *CONTACTOUTPUT"),
            "{error}"
        );
    }

    #[test]
    fn contact_cards_outside_a_step_or_in_a_deck_without_a_contact_pair_are_errors() {
        let outside = deck_with("").replace("*STEP\n", "*CONTACT PRINT\nCDIS\n*STEP\n");
        let error = read_error(outside);
        assert!(
            error.contains("*CONTACTPRINT is only allowed inside a *STEP"),
            "{error}"
        );

        for card in ["*CONTACT PRINT", "*CONTACT FILE"] {
            let no_pair = deck_with(&format!("{card}\nCDIS")).replace(
                "*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE\nSLAVE,MASTER\n",
                "",
            );
            let error = read_error(no_pair);
            assert!(
                error.contains(&format!("{card} in a deck without a *CONTACT PAIR")),
                "{error}"
            );
        }
    }

    #[test]
    fn a_spring_energy_request_that_starts_in_a_later_step_is_an_error_as_in_ccx() {
        let error = read_error(two_steps(
            "*NODE PRINT,NSET=NALL\nU",
            "*CONTACT PRINT\nCELS",
        ));

        assert!(
            error.contains(
                "in nonlinear calculations energy output requests must be specified in the \
                 first step, and step 2 is the first with CELS on *CONTACT PRINT"
            ),
            "{error}"
        );
    }
}
