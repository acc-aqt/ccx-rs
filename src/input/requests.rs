//! The output request cards: `*NODE PRINT`, `*EL PRINT`, `*SECTION PRINT`, `*NODE FILE`,
//! `*EL FILE` and `*OUTPUT`.

use super::DeckReader;
use super::cards::Card;
use super::history::{ElementFileLabel, Request};
use crate::error::Result;
use crate::model::{ElementOutput, ElementPrint, NodeOutput, NodePrint, SectionPrint, Totals};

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
        if !self.model.element_sets.contains_key(&set) {
            return Err(card.error(format!("element set {set} is not defined")));
        }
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
                    "COORD" => ElementOutput::Coordinates,
                    "CENT" => ElementOutput::Centrifugal,
                    "ELSE" => ElementOutput::InternalEnergy,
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

    /// `*SECTION PRINT` (ccx sectionprints.f): SOF and SOM, and SOAREA, which ccx stores as
    /// SOF, all print the same statistics of the surface.
    pub(super) fn read_section_print(&mut self, card: &Card) -> Result<()> {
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

    pub(super) fn read_node_file(&mut self, card: &Card) -> Result<()> {
        // ccx noelfiles.f defaults to global axes; the setting belongs to each label.
        let (labels, global) = file_labels(card, &["U", "RF"], &["GLOBAL", "FREQUENCY"])?;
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

    pub(super) fn read_element_file(&mut self, card: &Card) -> Result<()> {
        let supported = [&["S", "E", "PEEQ", "SDV", "ERR", "NOE"], CONVERTED_TO_PEEQ].concat();
        let (labels, _) = file_labels(card, &supported, &["GLOBAL", "FREQUENCY", "POSITION"])?;
        // ccx noelfiles.f does not know the parameter and warns; its .frd holds values at the
        // nodes whatever the deck asks for.
        match card.param("POSITION") {
            None => {}
            Some("AVERAGEDATNODES") => self.diagnostics.push(card.warning(
                "*EL FILE: POSITION=AVERAGED AT NODES has no effect, as in ccx 2.24, which does \
                 not recognize the parameter",
            )),
            Some(other) => {
                return Err(card.error(format!("unsupported POSITION={other} on *EL FILE")));
            }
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
        for label in ["ENER", "ELKE", "EVOL", "EMAS", "EBHE"] {
            let error = read_error(&format!("*EL PRINT,ELSET=EALL,TOTALS=YES\n{label}"));

            assert!(
                error.contains(&format!("unsupported *EL PRINT output {label}")),
                "{error}"
            );
            assert!(error.contains("line 24 of job.inp"), "{error}");
        }
    }
}
