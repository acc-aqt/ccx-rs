//! Linear static step: assembly with eliminated constraints, solve, reaction forces,
//! stress recovery.

use std::collections::{BTreeSet, HashMap};

use crate::constraints::{Affine, DofMap, Equations};
use crate::contact::ContactElement;
use crate::elements::{
    self, BodyForce, ElementState, ElementStiffness, ElementType, Evaluation, Family, Kinematics,
    PointState, Rotation, composite,
};
use crate::error::{Error, Result};
use crate::expansion::take_original_results;
use crate::input::Deck;
use crate::material::{self, Axes, ElasticityMatrix, LinearElastic, Response, Time};
use crate::model::{
    CompositeLayer, Dof, Element, ElementId, LawDefinition, Material, Model, NodeId, Procedure,
    Step, to_global, to_local,
};
use crate::nonlinear;
use crate::solver::{BlockMatrix, LinearSolver, SolverError, SymmetricMatrix, UnsymmetricMatrix};
use crate::timing::{PhaseTimes, timed};

/// Nodal results indexed by node id (unused ids hold zeros).
#[derive(Debug)]
pub struct StepResult {
    pub displacements: Vec<[f64; 3]>,
    /// Assembled element internal forces K·u at every node (ccx `fn`), global axes.
    pub forces: Vec<[f64; 3]>,
    /// Per element (in `Model::elements` order), per integration point in ccx order.
    pub integration_points: Vec<Vec<IntegrationPointResult>>,
    /// The internal energy of each element (in `Model::elements` order; ccx ELSE): its energy
    /// per reference volume integrated over the element.
    pub element_energies: Vec<f64>,
    /// The volume of each element in the reference configuration (in `Model::elements`
    /// order; ccx EVOL): the sum of the volumes its integration points stand for.
    pub element_volumes: Vec<f64>,
    /// The contact elements of the increment in the order ccx makes them: by slave face, then
    /// by slave integration point; with node-to-surface contact by slave node.
    pub contact: Vec<ContactElementResult>,
}

/// A contact element at the end of an increment, as ccx stores it for output (`stx` and
/// `ener` of a contact spring element).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactElementResult {
    /// With node-to-surface contact the slave node of the element; the element, the face
    /// and the natural coordinates below are not used then.
    pub slave_node: Option<NodeId>,
    /// The element of the slave face.
    pub element: ElementId,
    /// The face of that element, from 1.
    pub face: usize,
    /// Natural coordinates of the slave integration point in the face.
    pub natural: [f64; 2],
    /// Index of its contact pair in the model.
    pub pair: usize,
    /// Where the slave integration point is.
    pub position: [f64; 3],
    /// Unit normal of the master face opposite to it, pointing out of the master body; zero
    /// with node-to-surface contact, which does not report it.
    pub normal: [f64; 3],
    /// The slave area the point stands for.
    pub area: f64,
    /// Distance of the slave point from the master face (ccx CDIS normal, COPEN); negative
    /// where it penetrates.
    pub clearance: f64,
    /// Relative tangential displacements along the two tangents of the master face.
    pub slip: [f64; 2],
    /// Contact pressure (ccx CSTR press, CPRESS); negative while the element is in tension.
    pub pressure: f64,
    /// Shear stresses along the two tangents.
    pub shear: [f64; 2],
    /// What ccx prints as the energy of the contact spring (CELS): for the n-th contact
    /// element of the increment the energy at its n-th slave integration point, which is
    /// this element's own only if every point before it has a contact element.
    pub energy: f64,
}

/// Components xx, yy, zz, xy, xz, yz, global axes.
#[derive(Debug, Clone)]
pub struct IntegrationPointResult {
    pub stress: [f64; 6],
    /// Tensor shear components (ccx `eei`), not engineering shear.
    pub strain: [f64; 6],
    /// The state variables of the point's material law, in ccx's order for that law (ccx
    /// `xstate`); empty for a law without state.
    pub state: Vec<f64>,
    /// The internal energy per reference volume (ccx `ener`, output ENER).
    pub energy: f64,
}

impl IntegrationPointResult {
    /// The equivalent plastic strain (ccx output PEEQ): the first state variable of every
    /// law that keeps one, zero for a law without state.
    pub fn equivalent_plastic_strain(&self) -> f64 {
        self.state_variable(0)
    }

    /// State variable `index` (from 0) as ccx writes it: zero where the point's law has fewer
    /// state variables than the model ([`crate::material::state_variables`]).
    pub fn state_variable(&self, index: usize) -> f64 {
        self.state.get(index).copied().unwrap_or(0.0)
    }
}

/// One written increment of a step of the deck (a linear step has one).
#[derive(Debug)]
pub struct SolvedStep {
    /// 1-based step number.
    pub number: usize,
    /// 1-based increment number within the step.
    pub increment: usize,
    /// Total time at the end of the increment (the step time periods before the step plus the
    /// step time of the increment).
    pub total_time: f64,
    /// Displacements and forces indexed by node id; integration-point results per element,
    /// in the order the elements are defined in the deck.
    pub result: StepResult,
}

/// A solved increment together with the step as it was solved (FIXED values filled in).
pub struct StepOutcome<'a> {
    pub step: &'a Step,
    pub solved: SolvedStep,
}

/// One attempt of an increment, as ccx's status file reports it. A linear step is one attempt
/// of one iteration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Attempt {
    /// 1-based step number.
    pub step: usize,
    /// 1-based increment number within the step.
    pub increment: usize,
    /// 1 for the first attempt of the increment; each cutback adds one.
    pub attempt: usize,
    pub iterations: usize,
    /// False for an attempt that was abandoned: cut back, or the one that stops the run.
    pub converged: bool,
    /// The total time, the step time and the size the attempt aims at.
    pub total_time: f64,
    pub step_time: f64,
    pub increment_time: f64,
}

/// What [`run_steps`] reports to its caller, step by step.
pub enum StepEvent<'a> {
    /// The step with this 1-based number is about to be solved.
    Started(usize, &'a Step),
    /// An attempt of an increment ended, converged or not.
    Attempt(Attempt),
    /// An increment of the step converged and is to be written.
    Increment(StepOutcome<'a>),
    /// The step with this 1-based number cannot converge: the best solution of the failing
    /// increment, to be written before [`run_steps`] returns the error.
    Unconverged(usize, nonlinear::Unconverged),
    /// The step with this 1-based number is a `*NO ANALYSIS` step. Nothing is solved, and
    /// like ccx (linstatic.c, stopwithout201.f) no later step is run.
    NoAnalysis(usize, &'a Step),
}

/// Solves the deck's steps in order, reporting each step's start and written increments to
/// `on_event`, and adding the time per solution phase to `times`. A step solves linearly,
/// or by the nonlinear procedure where ccx would use its nonlinear driver (NLGEOM, or a deck
/// with a nonlinear material or a contact pair). Stops at
/// the first error, from a step or from `on_event`, and after a `*NO ANALYSIS` step. The deck
/// itself is not changed.
pub fn run_steps(
    deck: &Deck,
    solver: &dyn LinearSolver,
    times: &mut PhaseTimes,
    mut on_event: impl FnMut(StepEvent<'_>) -> Result<()>,
) -> Result<()> {
    let mut fixed = FixedDisplacements::default();
    let mut total_time = 0.0;
    let mut previous: Option<Step> = None;
    let mut carry = nonlinear::Carry::default();
    for (index, step) in deck.steps.iter().enumerate() {
        let number = index + 1;
        if step.procedure == Procedure::NoAnalysis {
            return on_event(StepEvent::NoAnalysis(number, step));
        }
        on_event(StepEvent::Started(number, step))?;
        let resolved = fixed.resolve(&deck.model, step);
        let step = resolved.as_ref().unwrap_or(step);
        let displacements = if step.nonlinear() {
            let start = nonlinear::StepStart {
                number,
                total_time,
                displacements: &fixed.previous,
                previous: previous.as_ref(),
            };
            nonlinear::solve_step(
                deck,
                step,
                start,
                solver,
                times,
                &mut carry,
                &mut |output| {
                    on_event(match output {
                        nonlinear::Output::Attempt(attempt) => StepEvent::Attempt(attempt),
                        nonlinear::Output::Converged(inc) => {
                            let solved = SolvedStep {
                                number,
                                increment: inc.number,
                                total_time: inc.total_time,
                                result: inc.result,
                            };
                            StepEvent::Increment(StepOutcome { step, solved })
                        }
                        nonlinear::Output::Unconverged(best) => {
                            StepEvent::Unconverged(number, best)
                        }
                    })
                },
            )?
        } else {
            let result = solve_static_step(deck, step, solver, times)?;
            let displacements = result.displacements.clone();
            let solved = SolvedStep {
                number,
                increment: 1,
                total_time: total_time + step.time_period,
                result,
            };
            on_event(StepEvent::Increment(StepOutcome { step, solved }))?;
            on_event(StepEvent::Attempt(Attempt {
                step: number,
                increment: 1,
                attempt: 1,
                iterations: 1,
                converged: true,
                total_time: total_time + step.time_period,
                step_time: step.time_period,
                increment_time: step.time_period,
            }))?;
            displacements
        };
        carry.finish_step(&deck.model, step, &fixed.previous);
        fixed.finish_step(&displacements);
        total_time += step.time_period;
        previous = Some(step.clone());
    }
    Ok(())
}

/// Values of `*BOUNDARY,FIXED` DOFs (ccx bounadd.f: the displacement at the end of the step
/// before the one defining them), kept while later steps still refer to them. On a
/// transformed node the DOF is local, and so is the component it keeps (as ccx 2.24 does).
#[derive(Default)]
struct FixedDisplacements {
    finished_steps: usize,
    previous: Vec<[f64; 3]>,
    values: HashMap<((NodeId, Dof), usize), f64>,
}

impl FixedDisplacements {
    /// A copy of the step with the values of its FIXED DOFs filled in, if it has any.
    fn resolve(&mut self, model: &Model, step: &Step) -> Option<Step> {
        if step.fixed_displacements.is_empty() {
            return None;
        }
        let mut resolved = step.clone();
        let previous = &self.previous;
        for (&key, &source) in &step.fixed_displacements {
            debug_assert!(source <= self.finished_steps);
            let (node, dof) = key;
            let value = *self.values.entry((key, source)).or_insert_with(|| {
                previous
                    .get(node)
                    .map_or(0.0, |&u| match model.local_axes(node) {
                        Some(axes) => to_local(&axes, u)[dof - 1],
                        None => u[dof - 1],
                    })
            });
            resolved.prescribed_displacements.insert(key, value);
        }
        Some(resolved)
    }

    fn finish_step(&mut self, displacements: &[[f64; 3]]) {
        self.finished_steps += 1;
        self.previous = displacements.to_vec();
    }
}

fn solve_static_step(
    deck: &Deck,
    step: &Step,
    solver: &dyn LinearSolver,
    times: &mut PhaseTimes,
) -> Result<StepResult> {
    let model = &deck.model;
    let (dofs, matrix, rhs) = timed(&mut times.assemble, || {
        assemble(model, &deck.equations, step)
    })?;
    let solution = if tolerates_singular_stiffness(model) {
        solve_tangent(solver, matrix, &rhs, times)?
    } else {
        solve(solver, matrix, &rhs, times)?
    };
    timed(&mut times.recovery, || recover(model, &dofs, &solution))
}

/// Whether a linear step is solved although its stiffness may be singular, as ccx does for
/// every deck. The expanded nodes of an M3D3 element always have a motion without stiffness,
/// which the results do not show. Those of an M3D8R can have one that the results show.
fn tolerates_singular_stiffness(model: &Model) -> bool {
    let has_membrane = |solid| {
        let mut elements = model.structural_elements.values();
        elements.any(|e| e.spec.family == Family::Membrane && e.spec.solid == solid)
    };
    has_membrane(ElementType::C3D6) && !has_membrane(ElementType::C3D20R)
}

pub(crate) fn solve(
    solver: &dyn LinearSolver,
    matrix: SymmetricMatrix,
    rhs: &[f64],
    times: &mut PhaseTimes,
) -> Result<Vec<f64>> {
    solver.solve(matrix, rhs, times).map_err(solver_error)
}

/// [`solve`] for a stiffness that may be indefinite, such as a tangent, or singular but for
/// round-off.
pub(crate) fn solve_tangent(
    solver: &dyn LinearSolver,
    matrix: SymmetricMatrix,
    rhs: &[f64],
    times: &mut PhaseTimes,
) -> Result<Vec<f64>> {
    solver
        .solve_indefinite(matrix, rhs, times)
        .map_err(solver_error)
}

/// Solves with a tangent stiffness that is not symmetric: sliding friction.
pub(crate) fn solve_unsymmetric(
    solver: &dyn LinearSolver,
    matrix: UnsymmetricMatrix,
    rhs: &[f64],
    times: &mut PhaseTimes,
) -> Result<Vec<f64>> {
    solver
        .solve_unsymmetric(matrix, rhs, times)
        .map_err(solver_error)
}

fn solver_error(error: SolverError) -> Error {
    match error {
        SolverError::Singular => Error::Singular,
        SolverError::Failed(message) => Error::SolverFailed(message),
    }
}

/// The reduced system TᵀKT·u_free = Tᵀ(f − K·u_p).
fn assemble<M: BlockMatrix>(
    model: &Model,
    equations: &Equations,
    step: &Step,
) -> Result<(DofMap, M, Vec<f64>)> {
    let dofs = DofMap::new(model, equations, step)?;
    let mut rhs = vec![0.0; dofs.count];
    let matrix = assemble_matrix(
        model,
        &dofs,
        |element| element_stiffness(model, element),
        &[],
        Some(&mut rhs),
    )?;
    add_nodal(&dofs, &mut rhs, &external_forces(model, step)?);
    Ok((dofs, matrix, rhs))
}

/// The reduced tangent TᵀK_T·T of the element states and the contact elements, and the
/// reduced residual Tᵀ(f_ext − f_int). The symmetric matrix takes the upper triangle of each
/// element tangent, so it is for symmetric tangents only.
pub(crate) fn assemble_states<M: BlockMatrix>(
    model: &Model,
    dofs: &DofMap,
    states: &[ElementState],
    contact: &[ContactElement],
    external: &[[f64; 3]],
) -> Result<(M, Vec<f64>)> {
    let mut tangents = states.iter().map(|state| &state.tangent);
    let matrix = assemble_matrix(
        model,
        dofs,
        |_| Ok(tangents.next().expect("one state per element")),
        contact,
        None,
    )?;
    Ok((matrix, residual(model, dofs, states, contact, external)))
}

/// The reduced residual Tᵀ(f_ext − f_int) of the element states and the contact elements.
pub(crate) fn residual(
    model: &Model,
    dofs: &DofMap,
    states: &[ElementState],
    contact: &[ContactElement],
    external: &[[f64; 3]],
) -> Vec<f64> {
    let mut nodal = external.to_vec();
    let elements = model.elements.iter().zip(states);
    let elements = elements.map(|(element, state)| (&element.nodes, &state.forces));
    let contact = contact.iter().map(|c| (&c.nodes, &c.forces));
    for (nodes, forces) in elements.chain(contact) {
        let negative: Vec<f64> = forces.iter().map(|f| -f).collect();
        scatter(&mut nodal, nodes, &negative);
    }
    let mut rhs = vec![0.0; dofs.count];
    add_nodal(dofs, &mut rhs, &nodal);
    rhs
}

/// The reduced vector Tᵀ·f of the nodal vector `nodal` (by node id).
pub(crate) fn reduced(dofs: &DofMap, nodal: &[[f64; 3]]) -> Vec<f64> {
    let mut rhs = vec![0.0; dofs.count];
    add_nodal(dofs, &mut rhs, nodal);
    rhs
}

/// TᵀKT over the elements in model order, with K from `element_matrix`, and then over the
/// contact elements, each one more group of unknowns; with `offsets`, also subtracts Tᵀ·K·u_p
/// from it.
fn assemble_matrix<M: BlockMatrix, K: std::borrow::Borrow<ElementStiffness>>(
    model: &Model,
    dofs: &DofMap,
    mut element_matrix: impl FnMut(&Element) -> Result<K>,
    contact: &[ContactElement],
    mut offsets: Option<&mut [f64]>,
) -> Result<M> {
    let groups = model.elements.iter().map(|element| &element.nodes);
    let groups: Vec<&Vec<NodeId>> = groups.chain(contact.iter().map(|c| &c.nodes)).collect();
    let element_unknowns: Vec<Vec<usize>> = groups
        .iter()
        .map(|nodes| {
            let mut unknowns: Vec<usize> = node_expansions(dofs, nodes)
                .iter()
                .flat_map(|affine| affine.terms.iter().map(|&(eq, _)| eq))
                .collect();
            unknowns.sort_unstable();
            unknowns.dedup();
            unknowns
        })
        .collect();
    let positions = dofs
        .unknown_nodes()
        .iter()
        .map(|&node| model.node(node).expect("validated node"))
        .collect();
    let mut matrix = M::from_groups(&element_unknowns, positions);
    // Position of an unknown within the current element's unknowns.
    let mut local = vec![0; dofs.count];
    let mut block = Vec::new();
    for (index, (nodes, unknowns)) in groups.iter().zip(&element_unknowns).enumerate() {
        let element_k;
        let k = match model.elements.get(index) {
            Some(element) => {
                element_k = element_matrix(element)?;
                element_k.borrow()
            }
            None => &contact[index - model.elements.len()].tangent,
        };
        let expansions = node_expansions(dofs, nodes);
        for (p, &eq) in unknowns.iter().enumerate() {
            local[eq] = p;
        }
        let m = unknowns.len();
        block.clear();
        block.resize(m * m, 0.0);
        // Element contribution to TᵀKT and to −Tᵀ·K·u_p.
        for (r, row) in expansions.iter().enumerate() {
            for (c, col) in expansions.iter().enumerate() {
                let k_rc = k.get(r, c);
                for &(i, a) in &row.terms {
                    for &(j, b) in &col.terms {
                        block[local[i] * m + local[j]] += a * b * k_rc;
                    }
                    if let Some(rhs) = offsets.as_deref_mut() {
                        rhs[i] -= a * k_rc * col.offset;
                    }
                }
            }
        }
        matrix.add_block(unknowns, &block);
    }
    Ok(matrix)
}

/// Adds Tᵀ·f of the nodal vector `nodal` (by node id) to the reduced vector `rhs`.
fn add_nodal(dofs: &DofMap, rhs: &mut [f64], nodal: &[[f64; 3]]) {
    for (node, force) in nodal.iter().enumerate() {
        for (direction, &value) in force.iter().enumerate() {
            // Loads on inactive or prescribed DOFs have no effect, as in ccx.
            for &(eq, coefficient) in &dofs.expansion(node, direction).terms {
                rhs[eq] += coefficient * value;
            }
        }
    }
}

/// Expansion of each DOF of the nodes (node-major) in terms of the free unknowns.
fn node_expansions<'a>(dofs: &'a DofMap, nodes: &[NodeId]) -> Vec<&'a Affine> {
    nodes
        .iter()
        .flat_map(|&node| (0..3).map(move |direction| dofs.expansion(node, direction)))
        .collect()
}

fn recover(model: &Model, dofs: &DofMap, solution: &[f64]) -> Result<StepResult> {
    let displacements = dofs.displacements(solution, model.nodes.len());
    let states = model
        .elements
        .iter()
        .map(|element| element_state(model, element, &displacements, &Iterate::LINEAR, None, None))
        .collect::<Result<Vec<_>>>()?;
    Ok(result_from_states(model, dofs, displacements, &states, &[]))
}

/// The internal forces of the element states and the contact elements, by node id.
pub(crate) fn internal_forces(
    model: &Model,
    states: &[ElementState],
    contact: &[ContactElement],
) -> Vec<[f64; 3]> {
    let mut forces = vec![[0.0; 3]; model.nodes.len()];
    for (element, state) in model.elements.iter().zip(states) {
        scatter(&mut forces, &element.nodes, &state.forces);
    }
    for element in contact {
        scatter(&mut forces, &element.nodes, &element.forces);
    }
    forces
}

/// The results at `displacements` from the element states and the contact elements there:
/// internal forces as reaction forces (with the equation reactions), Cauchy stress and strain
/// per point, and the original nodes of structural elements with their output values.
pub(crate) fn result_from_states(
    model: &Model,
    dofs: &DofMap,
    displacements: Vec<[f64; 3]>,
    states: &[ElementState],
    contact: &[ContactElement],
) -> StepResult {
    let mut forces = internal_forces(model, states, contact);
    let mut integration_points = Vec::with_capacity(model.elements.len());
    let mut element_energies = Vec::with_capacity(model.elements.len());
    let mut element_volumes = Vec::with_capacity(model.elements.len());
    for state in states {
        integration_points.push(state.points.iter().map(output_point).collect());
        element_energies.push(state.points.iter().map(|p| p.energy * p.volume).sum());
        element_volumes.push(state.points.iter().map(|p| p.volume).sum());
    }
    dofs.add_equation_reactions(&mut forces);
    let mut result = StepResult {
        displacements,
        forces,
        integration_points,
        element_energies,
        element_volumes,
        contact: contact.iter().map(|element| element.result).collect(),
    };
    take_original_results(model, dofs, &mut result);
    result
}

/// Nodal external forces (concentrated loads plus element face and body loads), by node id.
pub(crate) fn external_forces(model: &Model, step: &Step) -> Result<Vec<[f64; 3]>> {
    let mut forces = vec![[0.0; 3]; model.nodes.len()];
    for (&(node, dof), &value) in &step.concentrated_loads {
        add_concentrated_load(model, &mut forces, (node, dof), value);
    }
    for (&key, &pressure) in &step.pressures {
        add_pressure(model, &mut forces, key, pressure, None);
    }
    let loaded: BTreeSet<ElementId> = step
        .gravity
        .keys()
        .chain(step.centrifugal.keys())
        .chain(step.volume_forces.keys())
        .copied()
        .collect();
    for id in loaded {
        let element = &model.elements[model.element_index[&id]];
        let coords = element_coords(model, element);
        let f = match model.composite_layers(id) {
            [] => {
                let force = body_force(step, element, model.material_of(element));
                elements::body_forces(element.kind, &coords, &force)
            }
            layers => {
                let layers: Vec<(f64, BodyForce)> = layers
                    .iter()
                    .map(|layer| {
                        let material = &model.materials[layer.material];
                        (layer.thickness, body_force(step, element, material))
                    })
                    .collect();
                composite::body_forces(element.kind, &coords, &layers)
            }
        };
        let f = f.map_err(|e| element_error(element, e))?;
        scatter(&mut forces, &element.nodes, &f);
    }
    Ok(forces)
}

/// Adds the forces of a face pressure to the nodal forces. With `displacements` (by node id)
/// the pressure acts on the displaced face (ccx e_c3d.f under NLGEOM), else on the
/// undeformed one.
pub(crate) fn add_pressure(
    model: &Model,
    forces: &mut [[f64; 3]],
    (id, face): (ElementId, usize),
    pressure: f64,
    displacements: Option<&[[f64; 3]]>,
) {
    let element = &model.elements[model.element_index[&id]];
    let mut coords = element_coords(model, element);
    if let Some(u) = displacements {
        for (x, &node) in coords.iter_mut().zip(&element.nodes) {
            for (x, u) in x.iter_mut().zip(u[node]) {
                *x += u;
            }
        }
    }
    let f = elements::pressure_forces(element.kind, &coords, face, pressure);
    scatter(forces, &element.nodes, &f);
}

/// Adds a concentrated load to the nodal forces. On a transformed node the load acts in
/// local direction `dof` of the undeformed node (ccx mafillsmforc.f).
pub(crate) fn add_concentrated_load(
    model: &Model,
    forces: &mut [[f64; 3]],
    (node, dof): (NodeId, Dof),
    value: f64,
) {
    match model.local_axes(node) {
        Some(axes) => {
            let mut local = [0.0; 3];
            local[dof - 1] = value;
            for (sum, f) in forces[node].iter_mut().zip(to_global(&axes, local)) {
                *sum += f;
            }
        }
        None => forces[node][dof - 1] += value,
    }
}

/// The body force per unit volume of `material` in an element (ccx mafillsm.f, e_c3d.f): density times
/// gravity and centrifugal acceleration, plus BX/BY/BZ. ccx drops a centrifugal load whose
/// density times speed squared is not positive.
fn body_force(step: &Step, element: &Element, material: &Material) -> BodyForce {
    let density = material.density.unwrap_or(0.0);
    let gravity = step.gravity.get(&element.id).copied().unwrap_or_default();
    let volume_force = step
        .volume_forces
        .get(&element.id)
        .copied()
        .unwrap_or_default();
    let rotation = step
        .centrifugal
        .get(&element.id)
        .map(|c| Rotation {
            factor: density * c.speed_squared,
            axis: c.axis,
        })
        .filter(|r| r.factor > 0.0);
    BodyForce {
        uniform: std::array::from_fn(|i| density * gravity[i] + volume_force[i]),
        rotation,
    }
}

fn scatter(forces: &mut [[f64; 3]], nodes: &[NodeId], element_forces: &[f64]) {
    for (a, &node) in nodes.iter().enumerate() {
        for direction in 0..3 {
            forces[node][direction] += element_forces[3 * a + direction];
        }
    }
}

pub(crate) fn element_coords(model: &Model, element: &Element) -> Vec<[f64; 3]> {
    element
        .nodes
        .iter()
        .map(|&n| model.node(n).expect("validated node"))
        .collect()
}

/// The material axes of the element's `*ORIENTATION`.
fn element_orientation<'a>(model: &'a Model, element: &Element) -> Option<&'a Axes> {
    element
        .orientation
        .map(|index| &model.orientations[index].axes)
}

/// The material axes of a layer of a composite shell.
fn layer_orientation<'a>(model: &'a Model, layer: &CompositeLayer) -> Option<&'a Axes> {
    layer.axes.map(|index| &model.orientations[index].axes)
}

fn element_error(element: &Element, message: String) -> Error {
    Error::Model(format!("element {}: {message}", element.id))
}

/// The stiffness of an element in a linear step, whose materials are all linear elastic: no
/// other law reaches the direct path.
fn element_stiffness(model: &Model, element: &Element) -> Result<ElementStiffness> {
    let coords = element_coords(model, element);
    let stiffness = match model.composite_layers(element.id) {
        [] => {
            let orientation = element_orientation(model, element);
            let law = linear_elastic(model.material_of(element), orientation);
            elements::stiffness(element.kind, &coords, &law.d, law.hourglass_modulus)
        }
        layers => {
            let layers: Vec<(f64, ElasticityMatrix)> = layers
                .iter()
                .map(|layer| {
                    let material = &model.materials[layer.material];
                    let law = linear_elastic(material, layer_orientation(model, layer));
                    (layer.thickness, law.d)
                })
                .collect();
            composite::stiffness(element.kind, &coords, &layers)
        }
    };
    stiffness.map_err(|e| element_error(element, e))
}

fn linear_elastic(material: &Material, orientation: Option<&Axes>) -> LinearElastic {
    let Some(LawDefinition::Elastic(elastic)) = &material.law else {
        unreachable!("a linear step has linear-elastic materials only");
    };
    LinearElastic::of(elastic, orientation)
}

fn element_displacements(element: &Element, displacements: &[[f64; 3]]) -> Vec<f64> {
    element
        .nodes
        .iter()
        .flat_map(|&n| displacements[n])
        .collect()
}

/// What a procedure hands to every element when it evaluates them at given displacements.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Iterate<'a> {
    pub kinematics: Kinematics,
    pub response: Response,
    pub time: Time,
    /// Whether creep acts in the step (see `LawInput::creep`).
    pub creep: bool,
    /// In ccx's linear first iteration of an increment: the displacements at its start. The
    /// elements are then evaluated at the change of the displacements (see
    /// `Evaluation::linear_from`).
    pub linear_from: Option<&'a [[f64; 3]]>,
}

impl Iterate<'_> {
    /// The recovery of a linear step.
    const LINEAR: Self = Iterate {
        kinematics: Kinematics::Small,
        response: Response::Full,
        time: Time {
            step: 0.0,
            total: 0.0,
            increment: 0.0,
        },
        creep: false,
        linear_from: None,
    };
}

/// ccx resultsmech.f: the element's internal forces (ccx `fn`) and integration-point states
/// at the nodal displacements, from the law of its material. `committed` are its points at
/// the start of the increment (`None`: undeformed), `previous_tangent` the law tangent of the
/// point evaluated before its first one (see `Evaluation::previous_tangent`).
pub(crate) fn element_state(
    model: &Model,
    element: &Element,
    displacements: &[[f64; 3]],
    iterate: &Iterate<'_>,
    committed: Option<&[PointState]>,
    previous_tangent: Option<&ElasticityMatrix>,
) -> Result<ElementState> {
    let linear_from = iterate
        .linear_from
        .map(|start| element_displacements(element, start));
    let evaluation = |law, orientation| Evaluation {
        law,
        kinematics: iterate.kinematics,
        response: iterate.response,
        time: iterate.time,
        creep: iterate.creep,
        orientation,
        committed,
        linear_from: linear_from.as_deref(),
        previous_tangent,
    };
    let coords = element_coords(model, element);
    let displacements = element_displacements(element, displacements);
    let state = match model.composite_layers(element.id) {
        [] => {
            let orientation = element_orientation(model, element);
            let law = material::law_of(model.material_of(element), orientation);
            let evaluation = evaluation(law.as_ref(), orientation);
            elements::element_state(element.kind, &coords, &displacements, &evaluation)
        }
        layers => {
            let laws: Vec<_> = layers
                .iter()
                .map(|layer| {
                    let orientation = layer_orientation(model, layer);
                    let law = material::law_of(&model.materials[layer.material], orientation);
                    (law, orientation)
                })
                .collect();
            let layers: Vec<(f64, Evaluation)> = layers
                .iter()
                .zip(&laws)
                .map(|(layer, (law, axes))| (layer.thickness, evaluation(law.as_ref(), *axes)))
                .collect();
            composite::element_state(element.kind, &coords, &displacements, &layers)
        }
    };
    state.map_err(|e| element_error(element, e))
}

/// Output values of an integration point: the Cauchy stress, the strain with tensor shear
/// (ccx `eei`), the law's state variables and the internal energy density.
fn output_point(point: &PointState) -> IntegrationPointResult {
    let mut strain = point.strain;
    for shear in &mut strain[3..] {
        *shear /= 2.0;
    }
    IntegrationPointResult {
        stress: point.cauchy,
        strain,
        state: point.state.clone(),
        energy: point.energy,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input;
    use crate::solver::FaerCholesky;

    /// (step number, total time, displacements) of every step of a deck in tests/decks.
    fn analyze_deck(name: &str) -> Vec<(usize, f64, Vec<[f64; 3]>)> {
        let path = format!("{}/tests/decks/{name}.inp", env!("CARGO_MANIFEST_DIR"));
        let source = input::DeckSource::file_system();
        let deck = input::read_deck(&source, &path, &mut Vec::new()).unwrap();
        let solver = FaerCholesky::new(1);
        let mut times = PhaseTimes::default();
        let mut outcomes = Vec::new();
        run_steps(&deck, &solver, &mut times, |event| {
            if let StepEvent::Increment(StepOutcome { solved, .. }) = event {
                outcomes.push((
                    solved.number,
                    solved.total_time,
                    solved.result.displacements,
                ));
            }
            Ok(())
        })
        .unwrap();
        outcomes
    }

    /// A solver that notes of every system it is given whether it is unsymmetric.
    struct Counting {
        solver: FaerCholesky,
        unsymmetric: std::cell::RefCell<Vec<bool>>,
    }

    impl LinearSolver for Counting {
        fn solve(
            &self,
            matrix: SymmetricMatrix,
            rhs: &[f64],
            times: &mut PhaseTimes,
        ) -> std::result::Result<Vec<f64>, SolverError> {
            self.unsymmetric.borrow_mut().push(false);
            self.solver.solve(matrix, rhs, times)
        }

        fn solve_indefinite(
            &self,
            matrix: SymmetricMatrix,
            rhs: &[f64],
            times: &mut PhaseTimes,
        ) -> std::result::Result<Vec<f64>, SolverError> {
            self.unsymmetric.borrow_mut().push(false);
            self.solver.solve_indefinite(matrix, rhs, times)
        }

        fn solve_unsymmetric(
            &self,
            matrix: UnsymmetricMatrix,
            rhs: &[f64],
            times: &mut PhaseTimes,
        ) -> std::result::Result<Vec<f64>, SolverError> {
            self.unsymmetric.borrow_mut().push(true);
            self.solver.solve_unsymmetric(matrix, rhs, times)
        }
    }

    /// Of every system a deck in tests/decks is solved with, in order, whether it is
    /// unsymmetric.
    fn solves_of(name: &str) -> Vec<bool> {
        let path = format!("{}/tests/decks/{name}.inp", env!("CARGO_MANIFEST_DIR"));
        let source = input::DeckSource::file_system();
        let deck = input::read_deck(&source, &path, &mut Vec::new()).unwrap();
        let solver = Counting {
            solver: FaerCholesky::new(1),
            unsymmetric: Default::default(),
        };
        run_steps(&deck, &solver, &mut PhaseTimes::default(), |_| Ok(())).unwrap();
        solver.unsymmetric.into_inner()
    }

    /// How many symmetric and how many unsymmetric systems a deck in tests/decks is solved
    /// with.
    fn systems_of(name: &str) -> (usize, usize) {
        let solves = solves_of(name);
        let unsymmetric = solves.iter().filter(|&&unsymmetric| unsymmetric).count();
        (solves.len() - unsymmetric, unsymmetric)
    }

    #[test]
    fn contact_without_friction_and_tied_contact_are_solved_as_symmetric_systems() {
        for name in ["contact_c3d8_nonmatching", "contact_tied"] {
            let (symmetric, unsymmetric) = systems_of(name);
            assert!(symmetric > 0, "{name}");
            assert_eq!(unsymmetric, 0, "{name}");
        }
    }

    #[test]
    fn contact_with_friction_is_solved_as_unsymmetric_systems_once_it_has_an_element() {
        // Fifteen iterations in all (the status file of ccx). The surfaces touch from the
        // start, so already the first one has contact elements.
        assert_eq!(systems_of("contact_friction_block"), (0, 15));
    }

    #[test]
    fn node_to_surface_contact_with_friction_is_solved_as_unsymmetric_systems() {
        // Twenty-five iterations in all (the status file of ccx).
        assert_eq!(systems_of("contact_n2s_friction_block"), (0, 25));
        // Without friction the tangent of its contact elements is made symmetric.
        let (symmetric, unsymmetric) = systems_of("contact_n2s_partial_opening");
        assert!(symmetric > 0);
        assert_eq!(unsymmetric, 0);
    }

    #[test]
    fn the_solver_follows_the_interaction_from_tied_to_friction_and_back_step_by_step() {
        // The iterations of the status file of ccx: 4 in step 1 and 4 in step 4, where the
        // surfaces are tied; 9 in step 2 and 11 in step 3, where they have friction and
        // contact elements from the first iteration on.
        let expected = [vec![false; 4], vec![true; 20], vec![false; 4]].concat();
        assert_eq!(solves_of("contact_change_surface_behavior"), expected);
    }

    #[test]
    fn a_model_assembled_into_the_unsymmetric_matrix_gives_the_symmetric_displacements() {
        let path = format!(
            "{}/tests/decks/cantilever_c3d8_n4.inp",
            env!("CARGO_MANIFEST_DIR")
        );
        let source = input::DeckSource::file_system();
        let deck = input::read_deck(&source, &path, &mut Vec::new()).unwrap();
        let (model, step) = (&deck.model, &deck.steps[0]);
        let solver = FaerCholesky::new(1);
        let mut times = PhaseTimes::default();

        let (dofs, matrix, rhs) =
            assemble::<SymmetricMatrix>(model, &deck.equations, step).unwrap();
        assert!(dofs.count > 1000, "{} unknowns", dofs.count);
        let solution = solver.solve(matrix, &rhs, &mut times).unwrap();
        let symmetric = recover(model, &dofs, &solution).unwrap().displacements;

        let (dofs, matrix, rhs) =
            assemble::<UnsymmetricMatrix>(model, &deck.equations, step).unwrap();
        let solution = solver.solve_unsymmetric(matrix, &rhs, &mut times).unwrap();
        let unsymmetric = recover(model, &dofs, &solution).unwrap().displacements;

        let largest = symmetric
            .iter()
            .flatten()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        assert!(largest > 0.0);
        for (node, (u, s)) in unsymmetric.iter().zip(&symmetric).enumerate() {
            for direction in 0..3 {
                let (u, s) = (u[direction], s[direction]);
                assert!(
                    (u - s).abs() <= 1e-11 * largest,
                    "node {node}, direction {direction}: {u} vs {s}"
                );
            }
        }
    }

    #[test]
    fn outcomes_come_in_step_order_with_total_time_at_step_end() {
        let outcomes = analyze_deck("boundary_fixed");
        let numbers: Vec<_> = outcomes.iter().map(|o| o.0).collect();
        let times: Vec<_> = outcomes.iter().map(|o| o.1).collect();
        assert_eq!(numbers, [1, 2, 3]);
        assert_eq!(times, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn fixed_dofs_hold_the_displacement_at_the_end_of_the_step_before_their_definition() {
        let outcomes = analyze_deck("boundary_fixed");
        let u = |step: usize, node: usize| outcomes[step - 1].2[node];
        // Declared in step 2: held at the step-1 values, in step 2 and still in step 3.
        assert_eq!(u(2, 121), u(1, 121));
        assert_eq!(u(3, 121)[..2], u(1, 121)[..2]);
        assert_eq!(u(2, 123)[1], u(1, 123)[1]);
        assert_eq!(u(3, 123)[1], u(1, 123)[1]);
        // Declared in step 3: held at the step-2 value.
        assert_eq!(u(3, 119)[0], u(2, 119)[0]);
        // A plain *BOUNDARY in step 3 replaces FIXED on node 121, dof 3.
        assert_eq!(u(3, 121)[2], 0.001);
        // Declared in the model definition or step 1: zero.
        assert_eq!(u(1, 103), [0.0; 3]);
        assert_ne!(u(1, 121), [0.0; 3]);
    }
}
