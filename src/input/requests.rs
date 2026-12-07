//! The output request cards: `*NODE PRINT`, `*EL PRINT`, `*SECTION PRINT`, `*NODE FILE`,
//! `*EL FILE` and `*OUTPUT`.

use super::DeckReader;
use super::cards::Card;
use super::history::{ElementFileLabel, Request};
use crate::error::Result;
use crate::model::{
    ElementOutput, ElementPrint, LawDefinition, NodeOutput, NodePrint, SectionPrint, Totals,
};

/// The labels of the equivalent plastic strain on `*EL PRINT` and `*EL FILE`. ccx has one
/// such output, the first state variable of each integration point, and rewrites the other
/// spellings to PEEQ with a warning (elprints.f, noelfiles.f).
const EQUIVALENT_PLASTIC_STRAIN_LABELS: &[&str] = &["PEEQ"];

impl DeckReader {
    pub(super) fn read_node_print(&mut self, card: &Card) -> Result<()> {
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

    pub(super) fn read_element_print(&mut self, card: &Card) -> Result<()> {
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
                    label if EQUIVALENT_PLASTIC_STRAIN_LABELS.contains(&label) => {
                        if !self.has_equivalent_plastic_strain(card) {
                            continue;
                        }
                        ElementOutput::EquivalentPlasticStrain
                    }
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

    pub(super) fn read_element_file(&mut self, card: &Card) -> Result<()> {
        let supported = [&["S", "E", "ERR", "NOE"], EQUIVALENT_PLASTIC_STRAIN_LABELS].concat();
        let (labels, _) = file_labels(card, &supported)?;
        let mut file_labels = Vec::new();
        for label in &labels {
            file_labels.push(match label.as_str() {
                "S" => ElementFileLabel::Stress,
                "E" => ElementFileLabel::Strain,
                "ERR" => ElementFileLabel::StressError,
                "NOE" => ElementFileLabel::NoStressError,
                _ if self.has_equivalent_plastic_strain(card) => {
                    ElementFileLabel::EquivalentPlasticStrain
                }
                _ => continue,
            });
        }
        self.add_request(card, Request::ElementFile(file_labels))
    }

    /// Whether a material of the deck has an equivalent plastic strain to report (material
    /// cards are read before the output requests). Without one ccx drops a PEEQ request
    /// with a warning (calinput.f), and so does this, for the request on `card`.
    fn has_equivalent_plastic_strain(&self, card: &Card) -> bool {
        let plastic = self
            .model
            .materials
            .iter()
            .filter_map(|material| material.law.as_ref())
            .any(LawDefinition::has_equivalent_plastic_strain);
        if !plastic {
            self.diagnostics.push(card.warning(
                "PEEQ output requested, yet no material has an equivalent plastic strain; \
                 the request is dropped",
            ));
        }
        plastic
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
