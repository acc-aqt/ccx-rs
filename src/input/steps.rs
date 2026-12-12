//! The step cards: `*STEP`, `*STATIC`, `*VISCO`, `*NO ANALYSIS`, `*CONTROLS` and `*END STEP`, and the
//! load cards `*AMPLITUDE`, `*CLOAD`, `*DLOAD` and `*DSLOAD` with their target lookups.

use super::DeckReader;
use super::cards::{Card, DataLine, parse_fortran_real};
use super::history::{
    CentrifugalLoad, Definitions, DistributedLoads, Gravity, NetworkPressure, Op, StaticFields,
    StepAmplitude,
};
use crate::elements::Family;
use crate::error::Result;
use crate::model::{Amplitude, ElementId, LoadAmplitude, NodeId, RotationAxis};

impl DeckReader {
    pub(super) fn read_amplitude(&mut self, card: &Card) -> Result<()> {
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

    pub(super) fn read_step(&mut self, card: &Card) -> Result<()> {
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
        let explicit_ramp = card.param("AMPLITUDE") == Some("RAMP");
        self.history
            .begin_step(nlgeom, max_increments, amplitude, explicit_ramp)
            .map_err(|message| card.error(message))
    }

    pub(super) fn read_static(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["SOLVER", "DIRECT"])?;
        let fields = self.read_static_fields(card, "*STATIC")?;
        let warnings = self
            .history
            .static_procedure(fields)
            .map_err(|message| card.error(message))?;
        for warning in warnings {
            self.diagnostics.push(card.warning(warning));
        }
        Ok(())
    }

    /// `*VISCO` (ccx viscos.f): the `*STATIC` card with `CETOL=`.
    pub(super) fn read_visco(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["SOLVER", "DIRECT", "CETOL", "NLGEOM"])?;
        if card.params.iter().any(|p| p.name == "NLGEOM") {
            self.diagnostics.push(card.warning(
                "*VISCO: NLGEOM has no effect, as in ccx 2.24, which reads it on *STEP only",
            ));
        }
        let cetol = card
            .param("CETOL")
            .map(|text| {
                parse_fortran_real(text)
                    .ok_or_else(|| card.error(format!("CETOL={text} is not a number")))
            })
            .transpose()?;
        let fields = self.read_static_fields(card, "*VISCO")?;
        let warnings = self
            .history
            .visco_procedure(fields, cetol)
            .map_err(|message| card.error(message))?;
        for warning in warnings {
            self.diagnostics.push(card.warning(warning));
        }
        Ok(())
    }

    /// What `*STATIC` and `*VISCO` (`keyword`) share: `SOLVER=`, `DIRECT` and the data line.
    fn read_static_fields(&mut self, card: &Card, keyword: &str) -> Result<StaticFields> {
        // ccx's direct solvers all give the same results. Its iterative ones converge to the
        // same solution only within their tolerance, so ccx-rs solves directly and says so.
        match card.param("SOLVER") {
            None | Some("SPOOLES" | "PARDISO" | "PASTIX") => {}
            Some(solver @ ("ITERATIVESCALING" | "ITERATIVECHOLESKY")) => {
                self.diagnostics.push(card.warning(format_args!(
                    "{keyword} SOLVER={solver}: ccx 2.24 solves the system iteratively; ccx-rs \
                     solves the system directly, so results differ from ccx within its iterative \
                     solver's tolerance"
                )));
            }
            Some(other) => {
                return Err(card.error(format!("unsupported {keyword} SOLVER={other}")));
            }
        }
        // Checked before the time period is read, so a misplaced card is reported before any
        // error or warning from its data line.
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
        if data.is_none() && self.history.nonlinear() {
            self.diagnostics.push(card.warning(format_args!(
                "{keyword} without a data line in a nonlinear step: one increment of 1 in a \
                 step time period of 1 (ccx's defaults)"
            )));
        }
        let direct = card
            .params
            .iter()
            .any(|p| p.name == "DIRECT" && p.value.as_deref() != Some("NO"));
        Ok(StaticFields { data, direct })
    }

    pub(super) fn read_no_analysis(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        card.expect_no_data()?;
        self.history
            .no_analysis_procedure()
            .map_err(|message| card.error(message))
    }

    pub(super) fn read_cload(&mut self, card: &Card) -> Result<()> {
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
        let divisor = self.model.circle_divisor();
        let mut definitions = Vec::new();
        for data in &card.data {
            let nodes = self.target_nodes(data)?;
            let dof = data.int(1)?;
            let value = data.real(2)? / divisor;
            for node in nodes {
                match self.distributed_load(node, dof, value) {
                    Some(forces) => definitions.extend(forces),
                    None => definitions.push((self.loaded_dof(data, node, dof)?, value)),
                }
            }
        }
        let definitions = Definitions::ConcentratedLoads(definitions);
        self.history
            .apply(op, amplitude, definitions)
            .map_err(|message| card.error(message))
    }

    pub(super) fn read_dload(&mut self, card: &Card) -> Result<()> {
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
                    elements: self.gravity_elements(data)?,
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
                    elements: self.centrifugal_elements(data)?,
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
                    let pressed = self.pressed_faces(data, &ids, face)?;
                    if network_node.is_some() {
                        self.check_all_solid(data, &ids)?;
                    }
                    pressed
                }
                (Some(None), DloadTarget::Elements(ids))
                    if label == "P" && ids.iter().any(|&id| self.is_shell(id)) =>
                {
                    self.pressed_shells(data, &ids)?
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
    pub(super) fn read_dsload(&mut self, card: &Card) -> Result<()> {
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
                .solid_surface(surface)
                .map_err(|message| data.error(message))?;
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

    pub(super) fn read_end_step(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        card.expect_no_data()?;
        self.history
            .end_step()
            .map_err(|message| card.error(message))
    }

    /// `*CONTROLS`: `PARAMETERS=TIME INCREMENTATION`, with up to two data lines of eight
    /// fields, and `PARAMETERS=LINE SEARCH`; a blank field keeps the current value. Any other
    /// `*CONTROLS` card only acts in a nonlinear step: it is an error if the deck has one (see
    /// `finish`).
    pub(super) fn read_controls(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["PARAMETERS", "RESET"])?;
        let unsupported = if card.params.iter().any(|p| p.name == "RESET") {
            Some("unsupported *CONTROLS RESET".to_string())
        } else {
            match card.param("PARAMETERS") {
                Some("TIMEINCREMENTATION") => None,
                Some("LINESEARCH") => return self.read_line_search_controls(card),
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

    /// `*CONTROLS, PARAMETERS=LINE SEARCH` with one line `nls, smallest factor, largest
    /// factor, fls, etls`. ccx 2.24 names the second and third field the other way round
    /// (controlss.f) and uses them as read here (nonlingeo.c); the other three do not act in
    /// its line search of penalty contact.
    fn read_line_search_controls(&mut self, card: &Card) -> Result<()> {
        if let Some(extra) = card.data.get(1) {
            return Err(
                extra.error("*CONTROLS, PARAMETERS=LINE SEARCH takes at most one data line")
            );
        }
        let Some(line) = card.data.first() else {
            return Ok(());
        };
        if let Some(index) = line
            .fields
            .iter()
            .skip(5)
            .position(|field| !field.is_empty())
        {
            return Err(line.error(format!(
                "*CONTROLS: field {} is beyond the five fields of the line",
                index + 6
            )));
        }
        let mut values = [None; 5];
        for (index, slot) in values.iter_mut().enumerate() {
            if !line.field(index).is_empty() {
                *slot = Some(line.real(index)?);
            }
        }
        let [_nls, smallest, largest, _fls, _etls] = values;
        self.history.line_search(smallest, largest);
        Ok(())
    }

    /// `AMPLITUDE=` of a load/BC card; the amplitude must exist.
    pub(super) fn amplitude_param(&self, card: &Card) -> Result<Option<LoadAmplitude>> {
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
    pub(super) fn target_nodes(&self, data: &DataLine) -> Result<Vec<NodeId>> {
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

    pub(super) fn check_face(&self, data: &DataLine, id: ElementId, face: usize) -> Result<()> {
        let kind = self.model.elements[self.model.element_index[&id]].kind;
        if !(1..=kind.spec().faces.len()).contains(&face) {
            return Err(data.error(format!("element {id} has no face {face}")));
        }
        Ok(())
    }

    /// Field 1 of a *DLOAD line: an element number, an element set name or, failing
    /// that, a surface name (ccx dloads.f).
    fn dload_target(&self, data: &DataLine) -> Result<DloadTarget> {
        let field = data.field(0);
        if field.parse::<usize>().is_ok() || self.model.element_sets.contains_key(field) {
            return self.any_target_elements(data).map(DloadTarget::Elements);
        }
        if !self.model.surfaces.contains_key(field) {
            return Err(data.error(format!("element set or surface {field} is not defined")));
        }
        self.solid_surface(field)
            .map(|faces| DloadTarget::Surface(faces.to_vec()))
            .map_err(|message| data.error(message))
    }

    /// The faces of a surface for a card that takes none of structural elements; the error
    /// is the message for the card.
    pub(super) fn solid_surface(
        &self,
        name: &str,
    ) -> std::result::Result<&[(ElementId, usize)], String> {
        let faces = self.model.surfaces.get(name);
        let faces = faces.ok_or_else(|| format!("surface {name} is not defined"))?;
        let mut elements = faces
            .iter()
            .filter_map(|&(id, _)| Some((id, self.model.structural_element(id)?)));
        match elements.next() {
            Some((id, element)) => Err(format!(
                "surface {name} holds a face of the {} element {id}, which is not supported here",
                element.spec.label
            )),
            None => Ok(faces),
        }
    }

    /// The faces of the solids that a pressure on face `face` of the elements acts on. Face n
    /// of a plane stress or an axisymmetric element is its edge n (ccx dloads.f), which its
    /// expansion makes face n + 2 of the solid.
    fn pressed_faces(
        &self,
        data: &DataLine,
        ids: &[ElementId],
        face: usize,
    ) -> Result<Vec<(ElementId, usize)>> {
        let plane = |id: &ElementId| {
            let element = self.model.structural_element(*id)?;
            let pressed = match element.spec.family {
                Family::PlaneStress | Family::Axisymmetric => true,
                Family::PlaneStrain
                | Family::Membrane
                | Family::Shell
                | Family::Truss
                | Family::Beam => false,
            };
            pressed.then_some(element.spec)
        };
        // ccx takes the faces of every element of a set to be those of the first one.
        if ids.iter().any(|id| plane(id).is_some()) && ids.iter().any(|id| plane(id).is_none()) {
            return Err(data.error(format!(
                "a pressure on {}, which holds plane stress or axisymmetric elements and solid \
                 or other elements, is not supported",
                data.field(0)
            )));
        }
        let mut faces = Vec::new();
        for &id in ids {
            match plane(&id) {
                Some(spec) if (1..=spec.vertices).contains(&face) => faces.push((id, face + 2)),
                Some(spec) => {
                    return Err(data.error(format!(
                        "the {} element {id} has no edge {face}",
                        spec.label
                    )));
                }
                None => {
                    self.check_all_solid(data, &[id])?;
                    self.check_face(data, id, face)?;
                    faces.push((id, face));
                }
            }
        }
        Ok(faces)
    }

    /// The faces of the solids that a pressure P on shells acts on: their bottoms, so that it
    /// pushes along the normal (ccx dloads.f).
    fn pressed_shells(
        &self,
        data: &DataLine,
        ids: &[ElementId],
    ) -> Result<Vec<(ElementId, usize)>> {
        // ccx takes every element of a set to be of the kind of the first one.
        if let Some(id) = ids.iter().find(|&&id| !self.is_shell(id)) {
            return Err(data.error(format!(
                "a pressure P on {}, which holds shell elements, is not supported on its other \
                 element {id}",
                data.field(0)
            )));
        }
        Ok(ids.iter().map(|&id| (id, 1)).collect())
    }

    pub(super) fn is_shell(&self, id: ElementId) -> bool {
        let element = self.model.structural_element(id);
        element.is_some_and(|element| element.spec.family == Family::Shell)
    }

    /// Field 1 of a GRAV line, which must not name structural elements other than shells and
    /// trusses.
    fn gravity_elements(&self, data: &DataLine) -> Result<Vec<ElementId>> {
        let ids = self.any_target_elements(data)?;
        let weighed = |id: ElementId| {
            let element = self.model.structural_element(id);
            element.is_some_and(|e| matches!(e.spec.family, Family::Shell | Family::Truss))
        };
        let others: Vec<ElementId> = ids.iter().copied().filter(|&id| !weighed(id)).collect();
        self.check_all_solid(data, &others)?;
        Ok(ids)
    }

    /// Field 1 of a CENTRIF line, which must not name structural elements other than
    /// axisymmetric ones.
    fn centrifugal_elements(&self, data: &DataLine) -> Result<Vec<ElementId>> {
        let ids = self.any_target_elements(data)?;
        for &id in &ids {
            let element = self.model.structural_element(id);
            if !element.is_some_and(|element| element.spec.family == Family::Axisymmetric) {
                self.check_all_solid(data, &[id])?;
            }
        }
        Ok(ids)
    }

    /// Field 1 of an element-load line, which must not name structural elements.
    fn target_elements(&self, data: &DataLine) -> Result<Vec<ElementId>> {
        let ids = self.any_target_elements(data)?;
        self.check_all_solid(data, &ids)?;
        Ok(ids)
    }

    /// Field 1 of an element-load line: an element number, or else an element set name.
    pub(super) fn any_target_elements(&self, data: &DataLine) -> Result<Vec<ElementId>> {
        let field = data.field(0);
        let ids = if let Ok(id) = field.parse::<usize>() {
            if !self.model.element_index.contains_key(&id) {
                return Err(data.error(format!("element {id} is not defined")));
            }
            vec![id]
        } else {
            self.solid_element_set(field)
                .cloned()
                .map_err(|message| data.error(message))?
        };
        Ok(ids)
    }

    pub(super) fn check_all_solid(&self, data: &DataLine, ids: &[ElementId]) -> Result<()> {
        for &id in ids {
            if let Some(element) = self.model.structural_element(id) {
                return Err(data.error(format!(
                    "a load or surface on the {} element {id} is not supported",
                    element.spec.label
                )));
            }
        }
        Ok(())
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
pub(super) fn unit_vector(data: &DataLine, first: usize, message: &str) -> Result<[f64; 3]> {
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

/// `OP=NEW` or `OP=MOD` (the default).
pub(super) fn op_param(card: &Card) -> Result<Op> {
    match card.param("OP") {
        None | Some("MOD") => Ok(Op::Mod),
        Some("NEW") => Ok(Op::New),
        Some(other) => Err(card.error(format!("unsupported OP={other}"))),
    }
}

#[cfg(test)]
mod tests {
    use crate::input::{DeckSource, read_deck};
    use crate::model::Step;

    fn steps_of(step_cards: [&str; 2]) -> Vec<Step> {
        let step = |cards: &str| format!("*STEP,NLGEOM\n*STATIC\n{cards}*END STEP\n");
        let deck = format!(
            "*NODE\n1,0,0,0\n{}{}",
            step(step_cards[0]),
            step(step_cards[1])
        );
        let source = DeckSource::in_memory([("job.inp", deck.as_str())]);
        let deck = read_deck(&source, "job.inp", &mut Vec::new()).expect("deck reads");
        deck.steps
    }

    #[test]
    fn line_search_controls_set_the_limits_of_the_line_search_factor_from_their_step_on() {
        // ccx controlss.f and nonlingeo.c: field 2 is the lower limit, field 3 the upper one.
        let limits = |cards| -> Vec<(f64, f64)> {
            let steps = steps_of(cards);
            let limits = steps
                .iter()
                .map(|step| step.incrementation.controls.line_search);
            limits.collect()
        };

        assert_eq!(limits(["", ""]), [(0.25, 1.01), (0.25, 1.01)]);
        assert_eq!(
            limits(["", "*CONTROLS,PARAMETERS=LINE SEARCH\n,1.,1.,\n"]),
            [(0.25, 1.01), (1.0, 1.0)]
        );
        assert_eq!(
            limits(["*CONTROLS,PARAMETERS=LINE SEARCH\n4,0.5\n", ""]),
            [(0.5, 1.01), (0.5, 1.01)]
        );
        assert_eq!(
            limits(["*CONTROLS,PARAMETERS=LINE SEARCH\n,,2.,1.,0.5\n", ""]),
            [(0.25, 2.0), (0.25, 2.0)]
        );
        assert_eq!(
            limits(["*CONTROLS,PARAMETERS=LINE SEARCH\n", ""]),
            [(0.25, 1.01), (0.25, 1.01)]
        );
    }
}
