//! Everything that carries over from step to step (ccx boundarys.f, cloads.f, dloads.f,
//! nodeprints.f, elprints.f, noelfiles.f, CalculiX.c): loads and boundaries with OP=NEW/MOD
//! and amplitudes, FIXED declarations, print and file requests, and the total time.
//! Card readers parse fields and hand their definitions over; a Step comes out at its end.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use super::loads::{Amplitudes, BodyLoadKind, BodyLoadSlots, LoadDatabase};
use super::{Diagnostic, DiagnosticLog};
use crate::model::{
    Amplitude, AmplitudeValues, ContactPrint, Controls, Dof, ElementId, ElementPrint, FileRequests,
    Incrementation, LoadAmplitude, NodeId, NodeOutput, NodePrint, PrintRequest, Procedure,
    RotationAxis, SectionPrint, Step, SurfaceInteraction,
};

/// `OP=` of a load or boundary card.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// Removes what earlier steps defined; honoured only on the first card of its kind in a
    /// step.
    New,
    Mod,
}

/// The definitions of one load or boundary card, by card kind.
pub enum Definitions {
    /// `*BOUNDARY`; `fixed` (`FIXED`): the DOFs keep the displacement at the end of the
    /// previous step, and the values are ignored.
    Boundaries {
        values: Vec<((NodeId, Dof), f64)>,
        fixed: bool,
    },
    /// `*CLOAD`.
    ConcentratedLoads(Vec<((NodeId, Dof), f64)>),
    /// `*DLOAD` and `*DSLOAD`.
    DistributedLoads(DistributedLoads),
}

/// `*DLOAD`: face pressures per (element, 1-based face), gravity and centrifugal loads,
/// and BX/BY/BZ per (element, 0-based direction).
#[derive(Default)]
pub struct DistributedLoads {
    pub pressures: Vec<((ElementId, usize), f64)>,
    pub network_pressures: Vec<NetworkPressure>,
    pub gravity: Vec<Gravity>,
    pub centrifugal: Vec<CentrifugalLoad>,
    pub volume_forces: Vec<((ElementId, usize), f64)>,
}

/// One `*DLOAD CENTRIF` line.
pub struct CentrifugalLoad {
    /// The target as written: element set name or element number.
    pub target: String,
    pub axis: RotationAxis,
    pub elements: Vec<ElementId>,
    pub speed_squared: f64,
}

/// A `*DLOAD PnNP` face load: the face pressure is the value of DOF 2 of `node` (ccx
/// tempload.f). Only a `*BOUNDARY` on that DOF is supported, not a fluid network pressure.
pub struct NetworkPressure {
    pub face: (ElementId, usize),
    /// The label as written, e.g. `P2NP`.
    pub label: String,
    pub node: NodeId,
}

/// One `*DLOAD GRAV` line.
pub struct Gravity {
    /// The target as written: element set name or element number.
    pub target: String,
    pub direction: [f64; 3],
    pub elements: Vec<ElementId>,
    pub magnitude: f64,
}

/// The requests of one print or file card, by card kind.
pub enum Request {
    NodePrint(Vec<NodePrint>),
    ElementPrint(Vec<ElementPrint>),
    /// `*NODE FILE` labels; `local`: `GLOBAL=NO`.
    NodeFile {
        labels: Vec<NodeOutput>,
        local: bool,
    },
    ElementFile(Vec<ElementFileLabel>),
    SectionPrint(Vec<SectionPrint>),
    ContactPrint(Vec<ContactPrint>),
    /// `*CONTACT FILE`; `block`: a label asks for the CONTACT block.
    ContactFile {
        block: bool,
    },
}

/// A `*EL FILE` label.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElementFileLabel {
    /// `S`, which also turns on the stress error estimate.
    Stress,
    /// `E`.
    Strain,
    /// `PEEQ` or `PE`.
    EquivalentPlasticStrain,
    /// `SDV`.
    StateVariables,
    /// `ERR`.
    StressError,
    /// `NOE`: turns the stress error estimate off.
    NoStressError,
}

/// A card kind for the rule "only the first card of its kind in a step honours OP=NEW or
/// replaces the requests of earlier steps".
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CardKind {
    Boundary,
    ConcentratedLoad,
    DistributedLoad,
    NodePrint,
    ElementPrint,
    NodeFile,
    ElementFile,
    SectionPrint,
    ContactPrint,
    ContactFile,
}

impl CardKind {
    /// The card's keyword as the reader matches it.
    fn keyword(self) -> &'static str {
        match self {
            CardKind::Boundary => "*BOUNDARY",
            CardKind::ConcentratedLoad => "*CLOAD",
            CardKind::DistributedLoad => "*DLOAD",
            CardKind::NodePrint => "*NODEPRINT",
            CardKind::ElementPrint => "*ELPRINT",
            CardKind::NodeFile => "*NODEFILE",
            CardKind::ElementFile => "*ELFILE",
            CardKind::SectionPrint => "*SECTIONPRINT",
            CardKind::ContactPrint => "*CONTACTPRINT",
            CardKind::ContactFile => "*CONTACTFILE",
        }
    }

    /// The card's name in ccx's OP=NEW notice.
    fn notice_name(self) -> &'static str {
        match self {
            CardKind::DistributedLoad => "*DLOAD or *DSLOAD",
            kind => kind.keyword(),
        }
    }
}

impl Definitions {
    fn kind(&self) -> CardKind {
        match self {
            Definitions::Boundaries { .. } => CardKind::Boundary,
            Definitions::ConcentratedLoads(_) => CardKind::ConcentratedLoad,
            Definitions::DistributedLoads(_) => CardKind::DistributedLoad,
        }
    }
}

impl Request {
    /// The card with its data lines skipped, as ccx does for `FREQUENCY=0`: it stores no
    /// request but still replaces the requests of its kind from earlier steps.
    pub fn without_data(self) -> Request {
        match self {
            Request::NodePrint(_) => Request::NodePrint(Vec::new()),
            Request::ElementPrint(_) => Request::ElementPrint(Vec::new()),
            Request::NodeFile { local, .. } => Request::NodeFile {
                labels: Vec::new(),
                local,
            },
            Request::ElementFile(_) => Request::ElementFile(Vec::new()),
            Request::SectionPrint(_) => Request::SectionPrint(Vec::new()),
            Request::ContactPrint(_) => Request::ContactPrint(Vec::new()),
            Request::ContactFile { .. } => Request::ContactFile { block: false },
        }
    }

    fn kind(&self) -> CardKind {
        match self {
            Request::NodePrint(_) => CardKind::NodePrint,
            Request::ElementPrint(_) => CardKind::ElementPrint,
            Request::NodeFile { .. } => CardKind::NodeFile,
            Request::ElementFile(_) => CardKind::ElementFile,
            Request::SectionPrint(_) => CardKind::SectionPrint,
            Request::ContactPrint(_) => CardKind::ContactPrint,
            Request::ContactFile { .. } => CardKind::ContactFile,
        }
    }
}

/// Per-direction values keyed by (element, 0-based direction) as one vector per element.
fn per_element(values: BTreeMap<(ElementId, usize), f64>) -> BTreeMap<ElementId, [f64; 3]> {
    let mut result = BTreeMap::new();
    for ((id, direction), value) in values {
        result.entry(id).or_insert([0.0; 3])[direction] += value;
    }
    result
}

/// The message for a card that is only allowed inside a step.
fn outside_step(keyword: &str) -> String {
    format!("{keyword} is only allowed inside a *STEP")
}

#[derive(Default)]
pub struct StepHistory {
    amplitudes: Amplitudes,
    /// Loads and boundaries as currently defined.
    loads: LoadDatabase,
    body_load_slots: BodyLoadSlots,
    /// `*DLOAD PnNP` loads currently defined, per (element, face).
    network_pressures: BTreeMap<(ElementId, usize), NetworkPressure>,
    /// `*BOUNDARY,FIXED` DOFs currently defined, with the number of steps finished when they
    /// were defined: their value is the displacement at the end of that step (0: zero).
    fixed_boundaries: BTreeMap<(NodeId, Dof), usize>,
    /// The rotations that `*BOUNDARY, OP=NEW` removed after the step that fixed them.
    removed_rotations: BTreeSet<(NodeId, Dof)>,
    /// Print requests in input order (ccx keeps node and element requests in one list).
    prints: Vec<PrintRequest>,
    files: FileRequests,
    /// The last `FREQUENCY=n` (n > 0) read on a print or file card; `None`: 1 (ccx jout,
    /// never reset by a step).
    output_frequency: Option<usize>,
    /// Sum of the periods of the finished steps.
    total_time: f64,
    /// Set by the first `*STEP, NLGEOM` and kept for every later step (ccx steps.f); a
    /// material card may set or reset it before the first step.
    nonlinear_geometry: bool,
    /// A material card made every step nonlinear (ccx `iperturb(1)=3`).
    nonlinear_material: bool,
    /// The model has a contact pair (ccx `iperturb(1)=2`).
    contact: bool,
    finished: Vec<Step>,
    /// The card kinds seen since the last `*STEP` (before the first one: in the model part).
    kinds_seen: Vec<CardKind>,
    open_step: Option<OpenStep>,
    /// The constants of the automatic incrementation, as the last `*CONTROLS` left them.
    controls: Controls,
    /// The surface interactions the `*CHANGE` cards have changed so far, by their index in
    /// the model.
    changed_interactions: BTreeMap<usize, SurfaceInteraction>,
    diagnostics: DiagnosticLog,
}

struct OpenStep {
    time_period: f64,
    /// `*STEP, AMPLITUDE=STEP`: the amplitude of the step's load and boundary cards that name
    /// none.
    default_amplitude: Option<LoadAmplitude>,
    procedure: Option<Procedure>,
    incrementation: Incrementation,
    /// `*STEP, AMPLITUDE=RAMP` was given.
    explicit_ramp: bool,
}

/// `*STEP, AMPLITUDE=`: how the step's load and boundary cards without an amplitude apply
/// their values in a nonlinear step (ccx steps.f).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepAmplitude {
    /// Linear from the value at the end of the previous step: the default.
    Ramp,
    /// The full value from the start of the step.
    Step,
}

/// The fields of a `*STATIC` card: `None` without a data line, else the initial increment,
/// time period, minimum and maximum increment as read (blank: 0).
pub struct StaticFields {
    pub data: Option<[f64; 4]>,
    pub direct: bool,
}

impl StepHistory {
    pub fn new(diagnostics: DiagnosticLog) -> Self {
        StepHistory {
            diagnostics,
            ..StepHistory::default()
        }
    }

    /// The finished steps; fails if a step is still open or there is none.
    pub fn finish(self) -> Result<Vec<Step>, String> {
        if self.open_step.is_some() {
            return Err("the last *STEP has no *END STEP".into());
        }
        if self.finished.is_empty() {
            return Err("the deck contains no *STEP".into());
        }
        Ok(self.finished)
    }

    pub fn define_amplitude(&mut self, name: String, amplitude: Amplitude) -> Result<(), String> {
        if self.amplitudes.contains_key(&name) {
            return Err(format!("amplitude {name} is defined twice"));
        }
        self.amplitudes.insert(name, Arc::new(amplitude));
        Ok(())
    }

    pub fn amplitude(&self, name: &str) -> Option<Arc<Amplitude>> {
        self.amplitudes.get(name).cloned()
    }

    /// Fails with the message for a `keyword` card outside a step.
    pub fn check_in_step(&self, keyword: &str) -> Result<(), String> {
        match self.open_step {
            Some(_) => Ok(()),
            None => Err(outside_step(keyword)),
        }
    }

    /// `*STEP` with its NLGEOM parameter (`Some(false)`: `NLGEOM=NO`), `INC=` and
    /// `AMPLITUDE=`; `explicit_ramp`: the card says `AMPLITUDE=RAMP`.
    pub fn begin_step(
        &mut self,
        nlgeom: Option<bool>,
        max_increments: Option<usize>,
        amplitude: StepAmplitude,
        explicit_ramp: bool,
    ) -> Result<(), String> {
        if self.open_step.is_some() {
            return Err("*STEP inside an open step (missing *END STEP)".into());
        }
        match nlgeom {
            Some(true) => self.nonlinear_geometry = true,
            // ccx then still runs its nonlinear procedure, with small-strain elements.
            Some(false) if self.nonlinear_geometry => {
                return Err(
                    "unsupported NLGEOM=NO after a step with NLGEOM or a card that \
                            switches NLGEOM on"
                        .into(),
                );
            }
            Some(false) | None => {}
        }
        self.loads.begin_step();
        self.kinds_seen.clear();
        let mut incrementation = Incrementation::default();
        if let Some(max) = max_increments {
            incrementation.max_increments = max;
        }
        // ccx steps.f: AMPLITUDE=STEP is the built-in amplitude that is 1 at all times;
        // AMPLITUDE=RAMP applies values as if no amplitude were given (tempload.f).
        let default_amplitude = (amplitude == StepAmplitude::Step).then(|| LoadAmplitude {
            amplitude: Arc::new(Amplitude {
                points: vec![(0.0, 1.0), (1e20, 1.0)],
                total_time: false,
            }),
            delay: 0.0,
        });
        self.open_step = Some(OpenStep {
            time_period: 1.0,
            default_amplitude,
            procedure: None,
            incrementation,
            explicit_ramp,
        });
        Ok(())
    }

    /// True if the open step and every later one are solved by the nonlinear procedure: a
    /// step has had NLGEOM, or the deck has a nonlinear material or a contact pair.
    pub fn nonlinear(&self) -> bool {
        self.nonlinear_geometry || self.nonlinear_material || self.contact
    }

    /// The model has a contact pair: every step is solved by the nonlinear procedure (ccx
    /// contactpairs.f sets `iperturb(1)=2`). Unlike a nonlinear material it leaves NLGEOM as
    /// it is: without NLGEOM the steps keep small-strain kinematics.
    pub fn contact_pair(&mut self) {
        self.contact = true;
    }

    /// A material card that makes every step of the deck nonlinear (ccx's material readers
    /// set `iperturb(1)=3`). With `nlgeom`, the card also switches geometric nonlinearity on
    /// (`Some(true)`: ccx hyperelastics.f, hyperfoams.f, deformationplasticitys.f) or off
    /// (`Some(false)`: usermaterials.f) for the steps to come; a later `*STEP, NLGEOM`
    /// switches it on again. Material cards are read before the first step.
    pub fn nonlinear_material(&mut self, nlgeom: Option<bool>) {
        self.nonlinear_material = true;
        if let Some(nlgeom) = nlgeom {
            self.nonlinear_geometry = nlgeom;
        }
    }

    /// An `*MPC` card of a type that is nonlinear in every step (ccx mpcs.f, usermpc.f set
    /// `iperturb(2)=1` and `iperturb(1)=2`): every step of the deck is solved by the
    /// nonlinear procedure with NLGEOM. The card is read before the first step.
    pub fn nonlinear_mpc(&mut self) {
        self.nonlinear_geometry = true;
    }

    /// `*STATIC` with ccx's defaults and checks (statics.f). Returns ccx's warnings.
    pub fn static_procedure(&mut self, fields: StaticFields) -> Result<Vec<String>, String> {
        let open = self
            .open_step
            .as_mut()
            .ok_or_else(|| outside_step("*STATIC"))?;
        open.procedure = Some(Procedure::Static);
        open.incrementation.direct = fields.direct;
        let Some([initial, period, minimum, maximum]) = fields.data else {
            open.time_period = 1.0;
            open.incrementation.initial = 1.0;
            return Ok(Vec::new());
        };
        if period < 0.0 {
            return Err("*STATIC: step size is negative".into());
        }
        let period = if period == 0.0 { 1.0 } else { period };
        if initial < 0.0 {
            return Err("*STATIC: initial increment size is negative".into());
        }
        let mut initial = if initial == 0.0 { period } else { initial };
        if initial > period {
            return Err("*STATIC: initial increment size exceeds step size".into());
        }
        let mut warnings = Vec::new();
        let incrementation = &mut open.incrementation;
        if fields.direct {
            incrementation.minimum = minimum;
            incrementation.maximum = maximum;
        } else {
            if minimum < 0.0 || maximum < 0.0 {
                return Err("unsupported negative minimum or maximum increment on *STATIC".into());
            }
            incrementation.minimum = if minimum < 1e-6 * period {
                let changed = initial.min(1e-6 * period);
                if minimum != 0.0 {
                    warnings.push(format!(
                        "*STATIC: the minimum increment {minimum:e} is smaller than 1e-6 times \
                         the step time; it is changed to {changed:e}"
                    ));
                }
                changed
            } else {
                minimum
            };
            incrementation.maximum = if maximum < 1e-10 { 1e30 } else { maximum };
            if initial > incrementation.maximum {
                initial = incrementation.maximum;
                warnings.push(format!(
                    "*STATIC: the initial increment exceeds the maximum increment; it is reduced \
                     to {initial:e}"
                ));
            }
        }
        open.time_period = period;
        open.incrementation.initial = initial;
        Ok(warnings)
    }

    /// `*VISCO` with ccx's defaults (viscos.f). `cetol` is its `CETOL=`, which like ccx's
    /// stays in effect for the `*VISCO` steps to come. Where ccx only prints an error text
    /// for the time period and goes on, this is an error.
    pub fn visco_procedure(
        &mut self,
        fields: StaticFields,
        cetol: Option<f64>,
    ) -> Result<Vec<String>, String> {
        if let Some(cetol) = cetol {
            self.controls.cetol = cetol;
        }
        if self.controls.cetol <= 0.0 {
            return Err("*VISCO needs CETOL= with a positive value".into());
        }
        let open = self
            .open_step
            .as_mut()
            .ok_or_else(|| outside_step("*VISCO"))?;
        // ccx tempload.f ramps a load without amplitude only in a *STATIC step; the ramp
        // amplitude of *STEP, AMPLITUDE=RAMP would ramp the loads of this step's cards.
        if open.explicit_ramp {
            return Err("unsupported *STEP, AMPLITUDE=RAMP with *VISCO".into());
        }
        open.procedure = Some(Procedure::Visco);
        let incrementation = &mut open.incrementation;
        incrementation.direct = fields.direct;
        let Some([initial, period, minimum, maximum]) = fields.data else {
            open.time_period = 1.0;
            incrementation.initial = 1.0;
            incrementation.minimum = 1e-5;
            return Ok(Vec::new());
        };
        if period <= 0.0 {
            return Err("*VISCO: step size must be positive".into());
        }
        if initial <= 0.0 {
            return Err("*VISCO: initial increment size must be positive".into());
        }
        if initial > period {
            return Err("*VISCO: initial increment size exceeds step size".into());
        }
        let mut warnings = Vec::new();
        if fields.direct {
            incrementation.minimum = minimum;
            incrementation.maximum = maximum;
        } else {
            if minimum < 0.0 || maximum < 0.0 {
                return Err("unsupported negative minimum or maximum increment on *VISCO".into());
            }
            incrementation.minimum = if minimum < 1e-6 * period {
                let changed = initial.min(1e-6 * period);
                if minimum != 0.0 {
                    warnings.push(format!(
                        "*VISCO: the minimum increment {minimum:e} is smaller than 1e-6 times \
                         the step time; it is changed to {changed:e}"
                    ));
                }
                changed
            } else {
                minimum
            };
            incrementation.maximum = if maximum < 1e-10 { 1e30 } else { maximum };
            // viscos.f leaves such an initial increment as it is.
            if initial > incrementation.maximum {
                return Err(
                    "unsupported initial increment above the maximum increment on *VISCO".into(),
                );
            }
        }
        open.time_period = period;
        open.incrementation.initial = initial;
        Ok(warnings)
    }

    /// `*CONTROLS, PARAMETERS=TIME INCREMENTATION` (controlss.f): `integers` are i0 ir ip ic
    /// il ig is ia, `reals` df dc db da ds dh dd wg; a `None` keeps the current value. ccx's
    /// is, ds, dh and wg do not act in a static mechanical step, and da only in a `*VISCO`
    /// step.
    pub fn time_incrementation(&mut self, integers: [Option<usize>; 8], reals: [Option<f64>; 8]) {
        let c = &mut self.controls;
        let [i0, ir, ip, ic, il, ig, _is, ia] = integers;
        let [df, dc, db, da, _ds, _dh, dd, _wg] = reals;
        for (value, field) in [
            (i0, &mut c.i0),
            (ir, &mut c.ir),
            (ip, &mut c.ip),
            (ic, &mut c.ic),
            (il, &mut c.il),
            (ig, &mut c.ig),
            (ia, &mut c.ia),
        ] {
            if let Some(value) = value {
                *field = value;
            }
        }
        for (value, field) in [
            (df, &mut c.df),
            (dc, &mut c.dc),
            (db, &mut c.db),
            (da, &mut c.da),
            (dd, &mut c.dd),
        ] {
            if let Some(value) = value {
                *field = value;
            }
        }
    }

    /// `*CONTROLS, PARAMETERS=LINE SEARCH` (controlss.f): the smallest and the largest factor
    /// of the line search; a `None` keeps the current value.
    pub fn line_search(&mut self, smallest: Option<f64>, largest: Option<f64>) {
        let limits = &mut self.controls.line_search;
        limits.0 = smallest.unwrap_or(limits.0);
        limits.1 = largest.unwrap_or(limits.1);
    }

    /// The surface interaction `index` as an earlier `*CHANGE` card left it, if one changed it.
    pub fn changed_interaction(&self, index: usize) -> Option<&SurfaceInteraction> {
        self.changed_interactions.get(&index)
    }

    /// `*CHANGE FRICTION`, `*CHANGE SURFACE BEHAVIOR`: the surface interaction `index` is
    /// `interaction` from the open step on.
    pub fn change_interaction(&mut self, index: usize, interaction: SurfaceInteraction) {
        self.changed_interactions.insert(index, interaction);
    }

    /// `*NO ANALYSIS`, which like ccx noanalysiss.f resets the step time period to 1.
    pub fn no_analysis_procedure(&mut self) -> Result<(), String> {
        let open = self
            .open_step
            .as_mut()
            .ok_or_else(|| outside_step("*NO ANALYSIS"))?;
        open.time_period = 1.0;
        open.procedure = Some(Procedure::NoAnalysis);
        Ok(())
    }

    /// The nodes of the rotations fixed in earlier steps that `*BOUNDARY, OP=NEW` would remove.
    pub fn removable_rotations(&self) -> impl Iterator<Item = NodeId> + '_ {
        let removable = !self.finished.is_empty() && !self.kinds_seen.contains(&CardKind::Boundary);
        let boundaries = removable.then(|| self.loads.boundaries.keys());
        let rotations = boundaries.into_iter().flatten().filter(|&(_, dof)| dof > 3);
        rotations.map(|(node, _)| node)
    }

    /// True if the `*BOUNDARY` cards read so far prescribe `dof` of `node`.
    pub fn has_boundary(&self, node: NodeId, dof: Dof) -> bool {
        self.loads.boundaries.contains(&(node, dof))
    }

    /// Applies one load or boundary card. Only `*BOUNDARY` is allowed outside a step.
    pub fn apply(
        &mut self,
        op: Op,
        amplitude: Option<LoadAmplitude>,
        definitions: Definitions,
    ) -> Result<(), String> {
        let kind = definitions.kind();
        if kind != CardKind::Boundary {
            self.check_in_step(kind.keyword())?;
        }
        // A FIXED boundary holds its value from the start of the step either way.
        let fixed = matches!(definitions, Definitions::Boundaries { fixed: true, .. });
        let default = self
            .open_step
            .as_ref()
            .and_then(|s| s.default_amplitude.clone());
        let amplitude = match amplitude {
            None if !fixed => default,
            amplitude => amplitude,
        };
        let clear = self.first_of_kind(kind) && op == Op::New;
        if op == Op::New && !clear {
            self.op_new_ignored(kind);
        }
        let loads = &mut self.loads;
        match definitions {
            Definitions::Boundaries { values, fixed } => {
                if clear {
                    if !self.finished.is_empty() {
                        let rotations = loads.boundaries.keys().filter(|&(_, dof)| dof > 3);
                        self.removed_rotations.extend(rotations);
                    }
                    loads.boundaries.clear();
                    self.fixed_boundaries.clear();
                }
                // ccx would make a second MPC for the same rotation, on no DOF that is left.
                let again = values
                    .iter()
                    .find(|(key, _)| self.removed_rotations.contains(key));
                if let Some(((node, dof), _)) = again {
                    return Err(format!(
                        "fixing DOF {dof} of node {node}, a rotation, again after *BOUNDARY, \
                         OP=NEW in a step after the one that fixed it is not supported"
                    ));
                }
                for (key, value) in values {
                    loads.boundaries.define(key, value, amplitude.clone())?;
                    if fixed {
                        self.fixed_boundaries.insert(key, self.finished.len());
                    } else {
                        self.fixed_boundaries.remove(&key);
                    }
                }
            }
            Definitions::ConcentratedLoads(values) => {
                if clear {
                    loads.concentrated_loads.clear();
                }
                for (key, value) in values {
                    loads
                        .concentrated_loads
                        .define(key, value, amplitude.clone())?;
                }
            }
            Definitions::DistributedLoads(DistributedLoads {
                pressures,
                network_pressures,
                gravity,
                centrifugal,
                volume_forces,
            }) => {
                // OP=NEW on *DLOAD removes pressures and body loads, but not BX/BY/BZ
                // (ccx 2.24 dloads.f zeroes only labels starting with P or I).
                if clear {
                    loads.pressures.clear();
                    self.network_pressures.clear();
                    loads.gravity.clear();
                    loads.centrifugal.zero();
                }
                for (key, value) in pressures {
                    loads.pressures.define(key, value, amplitude.clone())?;
                }
                // ccx loadaddp.f keeps the node of a repeated definition; the card's
                // amplitude is not used, the boundary's own amplitude applies.
                for load in network_pressures {
                    self.network_pressures.entry(load.face).or_insert(load);
                }
                for g in gravity {
                    let kind = BodyLoadKind::Gravity {
                        direction: g.direction,
                    };
                    let slot = self.body_load_slots.slot(&g.target, kind, g.elements);
                    loads.gravity.define(slot, g.magnitude, amplitude.clone())?;
                }
                for c in centrifugal {
                    let kind = BodyLoadKind::Centrifugal(c.axis);
                    let slot = self.body_load_slots.slot(&c.target, kind, c.elements);
                    loads
                        .centrifugal
                        .define(slot, c.speed_squared, amplitude.clone())?;
                }
                for (key, value) in volume_forces {
                    loads.volume_forces.define(key, value, amplitude.clone())?;
                }
            }
        }
        Ok(())
    }

    /// `FREQUENCY=n` with n > 0 on a print or file card: from now on the output of every
    /// step is written every n-th increment.
    pub fn set_output_frequency(&mut self, frequency: usize) {
        self.output_frequency = Some(frequency);
    }

    /// Adds the requests of one print or file card. The first card of its kind in a step
    /// replaces the requests of that kind from earlier steps; otherwise they carry over.
    pub fn add_request(&mut self, request: Request) -> Result<(), String> {
        let kind = request.kind();
        self.check_in_step(kind.keyword())?;
        let replace = self.first_of_kind(kind);
        match request {
            Request::NodePrint(prints) => {
                if replace {
                    self.prints.retain(|p| !matches!(p, PrintRequest::Node(_)));
                }
                self.prints
                    .extend(prints.into_iter().map(PrintRequest::Node));
            }
            Request::ElementPrint(prints) => {
                if replace {
                    self.prints
                        .retain(|p| !matches!(p, PrintRequest::Element(_)));
                }
                self.prints
                    .extend(prints.into_iter().map(PrintRequest::Element));
            }
            Request::SectionPrint(prints) => {
                if replace {
                    self.prints
                        .retain(|p| !matches!(p, PrintRequest::Section(_)));
                }
                // ccx sectionprints.f keeps one request per surface (SOM is stored as SOF).
                for print in prints {
                    if !self
                        .prints
                        .iter()
                        .any(|p| matches!(p, PrintRequest::Section(known) if *known == print))
                    {
                        self.prints.push(PrintRequest::Section(print));
                    }
                }
            }
            Request::ContactPrint(prints) => {
                if replace {
                    self.prints
                        .retain(|p| !matches!(p, PrintRequest::Contact(_)));
                }
                self.prints
                    .extend(prints.into_iter().map(PrintRequest::Contact));
            }
            Request::ContactFile { block } => {
                self.files.contact = block || (self.files.contact && !replace);
            }
            Request::NodeFile { labels, local } => {
                if replace {
                    self.files.displacement = false;
                    self.files.reaction_force = false;
                }
                let files = &mut self.files;
                for label in labels {
                    match label {
                        NodeOutput::Displacement => {
                            files.displacement = true;
                            files.displacement_local = local;
                        }
                        NodeOutput::ReactionForce => {
                            files.reaction_force = true;
                            files.reaction_force_local = local;
                        }
                    }
                }
            }
            Request::ElementFile(labels) => {
                if replace {
                    self.files.stress = false;
                    self.files.strain = false;
                    self.files.equivalent_plastic_strain = false;
                    self.files.state_variables = false;
                    self.files.stress_error = false;
                }
                let files = &mut self.files;
                for label in labels {
                    match label {
                        ElementFileLabel::Stress => {
                            files.stress = true;
                            files.stress_error = true;
                        }
                        ElementFileLabel::Strain => files.strain = true,
                        ElementFileLabel::EquivalentPlasticStrain => {
                            files.equivalent_plastic_strain = true;
                        }
                        ElementFileLabel::StateVariables => files.state_variables = true,
                        ElementFileLabel::StressError => files.stress_error = true,
                        ElementFileLabel::NoStressError => files.stress_error = false,
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether no step of the deck is finished yet.
    pub fn in_first_step(&self) -> bool {
        self.finished.is_empty()
    }

    /// Closes the open step, with every load and boundary at its end-of-step value.
    pub fn end_step(&mut self) -> Result<(), String> {
        let open = self.open_step.take().ok_or("*END STEP without *STEP")?;
        let procedure = open
            .procedure
            .ok_or("step has no procedure (only *STATIC, *VISCO and *NO ANALYSIS are supported)")?;
        let step_time = open.time_period;
        let end_time = self.total_time + step_time;
        let loads = &self.loads;
        let prescribed_displacements = loads.boundaries.values_at_step_end(step_time, end_time);
        let mut pressures = loads.pressures.values_at_step_end(step_time, end_time);
        for load in self.network_pressures.values() {
            let value = self.network_pressure(load, &prescribed_displacements)?;
            *pressures.entry(load.face).or_insert(0.0) += value;
        }
        let step_amplitude = open.default_amplitude.as_ref();
        let (full_gravity, full_volume_forces) = match step_amplitude {
            Some(amplitude) => (
                loads
                    .gravity
                    .keys_following(amplitude)
                    .flat_map(|slot| self.body_load_slots.elements(slot).iter().copied())
                    .collect(),
                loads
                    .volume_forces
                    .keys_following(amplitude)
                    .map(|(element, _)| element)
                    .collect(),
            ),
            None => Default::default(),
        };
        let amplitude_values = AmplitudeValues {
            prescribed_displacements: loads
                .boundaries
                .amplitude_values()
                .into_iter()
                .filter(|(key, _)| !self.fixed_boundaries.contains_key(key))
                .collect(),
            concentrated_loads: loads.concentrated_loads.amplitude_values(),
            pressures: loads.pressures.amplitude_values(),
            full_gravity,
            full_volume_forces,
        };
        let step = Step {
            unused_original_dofs: Default::default(),
            later_mpcs: Default::default(),
            procedure,
            time_period: step_time,
            nonlinear_geometry: self.nonlinear_geometry,
            nonlinear_material: self.nonlinear_material,
            contact: self.contact,
            incrementation: Incrementation {
                controls: self.controls,
                ..open.incrementation
            },
            prescribed_displacements,
            fixed_displacements: self.fixed_boundaries.clone(),
            concentrated_loads: loads
                .concentrated_loads
                .values_at_step_end(step_time, end_time),
            amplitude_values,
            pressures,
            gravity: self
                .body_load_slots
                .accelerations(&loads.gravity.values_at_step_end(step_time, end_time)),
            centrifugal: self
                .body_load_slots
                .centrifugal(&loads.centrifugal.values_at_step_end(step_time, end_time))?,
            volume_forces: per_element(loads.volume_forces.values_at_step_end(step_time, end_time)),
            prints: self.prints.clone(),
            files: self.files,
            output_frequency: self.output_frequency.unwrap_or(1),
            changed_interactions: self.changed_interactions.clone(),
        };
        if self.nonlinear() {
            self.check_nonlinear_loads(&step, step_amplitude)?;
        }
        self.loads.freeze_step_amplitudes(step_time);
        self.total_time = end_time;
        self.finished.push(step);
        Ok(())
    }

    /// Fails on the loads the nonlinear procedure does not handle yet. Body loads may follow
    /// the step's `step_amplitude` (AMPLITUDE=STEP), which keeps them at their full value.
    fn check_nonlinear_loads(
        &self,
        step: &Step,
        step_amplitude: Option<&LoadAmplitude>,
    ) -> Result<(), String> {
        let loads = &self.loads;
        if !self.network_pressures.is_empty() {
            return Err("unsupported pressure load (*DLOAD PnNP) in a nonlinear step".into());
        }
        // A CENTRIF load zeroed by OP=NEW keeps its slot; it acts only while it is nonzero,
        // here or at the end of the previous step, from where it ramps down.
        let spinning = |step: &Step| step.centrifugal.values().any(|c| c.speed_squared != 0.0);
        if spinning(step) || self.finished.last().is_some_and(spinning) {
            return Err("unsupported *DLOAD CENTRIF in a nonlinear step".into());
        }
        if loads.body_loads_use_amplitudes_other_than(step_amplitude) {
            return Err("unsupported amplitude on a *DLOAD body load in a nonlinear step".into());
        }
        Ok(())
    }

    /// The face pressure of a PnNP load: the value the `*BOUNDARY` on DOF 2 of its node
    /// prescribes at the end of the step (ccx tempload.f).
    fn network_pressure(
        &self,
        load: &NetworkPressure,
        prescribed: &BTreeMap<(NodeId, Dof), f64>,
    ) -> Result<f64, String> {
        let (label, node) = (&load.label, load.node);
        if self.fixed_boundaries.contains_key(&(node, 2)) {
            return Err(format!(
                "*DLOAD {label}: unsupported *BOUNDARY,FIXED on degree of freedom 2 of \
                 node {node}"
            ));
        }
        prescribed.get(&(node, 2)).copied().ok_or_else(|| {
            format!(
                "*DLOAD {label}: node {node} has no *BOUNDARY on degree of freedom 2 \
                 (fluid network pressures are not supported)"
            )
        })
    }

    /// Records a card of `kind`; true if it is the first one since the last `*STEP`.
    fn first_of_kind(&mut self, kind: CardKind) -> bool {
        if self.kinds_seen.contains(&kind) {
            return false;
        }
        self.kinds_seen.push(kind);
        true
    }

    /// ccx honours OP=NEW only on the first card of its kind in a step and says so.
    fn op_new_ignored(&self, kind: CardKind) {
        let keyword = kind.notice_name();
        self.diagnostics.push(Diagnostic::Info(format!(
            " *INFO reading {keyword}: OP=NEW only makes sense\n       on the first {keyword} card \
             within a step.\n       No further action is taken.\n"
        )));
    }
}
