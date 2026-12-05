//! Linear static step: assembly with eliminated constraints, solve, reaction forces,
//! stress recovery.

use std::collections::{BTreeSet, HashMap};

use crate::constraints::{Affine, DofMap, Equations};
use crate::elements::{self, BodyForce, ElementStiffness, Rotation};
use crate::error::{Error, Result};
use crate::input::Deck;
use crate::material::{self, ElasticityMatrix};
use crate::model::{
    Dof, Elastic, Element, ElementId, Model, NodeId, Procedure, Step, to_global, to_local,
};
use crate::solver::{LinearSolver, SolverError, SymmetricMatrix};
use crate::timing::{PhaseTimes, timed};

/// Nodal results indexed by node id (unused ids hold zeros).
#[derive(Debug)]
pub struct StepResult {
    pub displacements: Vec<[f64; 3]>,
    /// Assembled element internal forces K·u at every node (ccx `fn`), global axes.
    pub forces: Vec<[f64; 3]>,
    /// Per element (in `Model::elements` order), per integration point in ccx order.
    pub integration_points: Vec<Vec<IntegrationPointResult>>,
}

/// Components xx, yy, zz, xy, xz, yz, global axes.
#[derive(Debug, Clone, Copy)]
pub struct IntegrationPointResult {
    pub stress: [f64; 6],
    /// Tensor shear components (ccx `eei`), not engineering shear.
    pub strain: [f64; 6],
}

/// One solved step of the deck.
#[derive(Debug)]
pub struct SolvedStep {
    /// 1-based step number.
    pub number: usize,
    /// Total time at the end of the step (sum of the step time periods so far).
    pub total_time: f64,
    /// Displacements and forces indexed by node id; integration-point results per element,
    /// in the order the elements are defined in the deck.
    pub result: StepResult,
}

/// A solved step together with the step as it was solved (FIXED values filled in).
pub struct StepOutcome<'a> {
    pub step: &'a Step,
    pub solved: SolvedStep,
}

/// What [`run_steps`] reports to its caller, step by step.
pub enum StepEvent<'a> {
    /// The step with this 1-based number is about to be solved.
    Started(usize),
    Finished(StepOutcome<'a>),
    /// The step with this 1-based number is a `*NO ANALYSIS` step. Nothing is solved, and
    /// like ccx (linstatic.c, stopwithout201.f) no later step is run.
    NoAnalysis(usize, &'a Step),
}

/// Solves the deck's steps in order, reporting each step's start and outcome to
/// `on_event`, and adding the time per solution phase to `times`. Stops at the first error,
/// from a step or from `on_event`, and after a `*NO ANALYSIS` step. The deck itself is not
/// changed.
pub fn run_steps(
    deck: &Deck,
    solver: &dyn LinearSolver,
    times: &mut PhaseTimes,
    mut on_event: impl FnMut(StepEvent<'_>) -> Result<()>,
) -> Result<()> {
    let mut fixed = FixedDisplacements::default();
    let mut total_time = 0.0;
    for (index, step) in deck.steps.iter().enumerate() {
        let number = index + 1;
        if step.procedure == Procedure::NoAnalysis {
            return on_event(StepEvent::NoAnalysis(number, step));
        }
        on_event(StepEvent::Started(number))?;
        let resolved = fixed.resolve(&deck.model, step);
        let step = resolved.as_ref().unwrap_or(step);
        let result = solve_static_step(deck, step, solver, times)?;
        fixed.finish_step(&result.displacements);
        total_time += step.time_period;
        let solved = SolvedStep {
            number,
            total_time,
            result,
        };
        on_event(StepEvent::Finished(StepOutcome { step, solved }))?;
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
    let solution = solver.solve(matrix, &rhs, times).map_err(|e| match e {
        SolverError::Singular => Error::Singular,
        SolverError::Failed(message) => Error::SolverFailed(message),
    })?;
    timed(&mut times.recovery, || recover(model, &dofs, &solution))
}

/// The reduced system TᵀKT·u_free = Tᵀ(f − K·u_p).
fn assemble(
    model: &Model,
    equations: &Equations,
    step: &Step,
) -> Result<(DofMap, SymmetricMatrix, Vec<f64>)> {
    let dofs = DofMap::new(model, equations, step)?;
    let element_unknowns: Vec<Vec<usize>> = model
        .elements
        .iter()
        .map(|element| {
            let mut unknowns: Vec<usize> = element_expansions(&dofs, element)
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
    let mut matrix = SymmetricMatrix::from_groups(&element_unknowns, positions);
    let mut rhs = vec![0.0; dofs.count];
    // Position of an unknown within the current element's unknowns.
    let mut local = vec![0; dofs.count];
    let mut block = Vec::new();
    for (element, unknowns) in model.elements.iter().zip(&element_unknowns) {
        let k = element_stiffness(model, element)?;
        let expansions = element_expansions(&dofs, element);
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
                    rhs[i] -= a * k_rc * col.offset;
                }
            }
        }
        matrix.add_block(unknowns, &block);
    }

    for (node, force) in external_forces(model, step)?.iter().enumerate() {
        for (direction, &value) in force.iter().enumerate() {
            // Loads on inactive or prescribed DOFs have no effect, as in ccx.
            for &(eq, coefficient) in &dofs.expansion(node, direction).terms {
                rhs[eq] += coefficient * value;
            }
        }
    }

    Ok((dofs, matrix, rhs))
}

/// Expansion of each element DOF (node-major) in terms of the free unknowns.
fn element_expansions<'a>(dofs: &'a DofMap, element: &Element) -> Vec<&'a Affine> {
    element
        .nodes
        .iter()
        .flat_map(|&node| (0..3).map(move |direction| dofs.expansion(node, direction)))
        .collect()
}

fn recover(model: &Model, dofs: &DofMap, solution: &[f64]) -> Result<StepResult> {
    let displacements: Vec<[f64; 3]> = (0..model.nodes.len())
        .map(|node| std::array::from_fn(|direction| dofs.displacement(node, direction, solution)))
        .collect();
    let mut forces = internal_forces(model, &displacements)?;
    dofs.add_equation_reactions(&mut forces);
    let integration_points = model
        .elements
        .iter()
        .map(|element| integration_point_results(model, element, &displacements))
        .collect::<Result<_>>()?;
    Ok(StepResult {
        displacements,
        forces,
        integration_points,
    })
}

/// Nodal external forces (concentrated loads plus element face and body loads), by node id.
fn external_forces(model: &Model, step: &Step) -> Result<Vec<[f64; 3]>> {
    let mut forces = vec![[0.0; 3]; model.nodes.len()];
    for (&(node, dof), &value) in &step.concentrated_loads {
        // On a transformed node the load acts in local direction `dof` (ccx mafillsmforc.f).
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
    for (&(id, face), &pressure) in &step.pressures {
        let element = &model.elements[model.element_index[&id]];
        let f = elements::pressure_forces(
            element.kind,
            &element_coords(model, element),
            face,
            pressure,
        );
        scatter(&mut forces, element, &f);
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
        let force = body_force(model, step, element);
        let f = elements::body_forces(element.kind, &element_coords(model, element), &force)
            .map_err(|e| element_error(element, e))?;
        scatter(&mut forces, element, &f);
    }
    Ok(forces)
}

/// The body force per unit volume of an element (ccx mafillsm.f, e_c3d.f): density times
/// gravity and centrifugal acceleration, plus BX/BY/BZ. ccx drops a centrifugal load whose
/// density times speed squared is not positive.
fn body_force(model: &Model, step: &Step, element: &Element) -> BodyForce {
    let density = model.material_of(element).density.unwrap_or(0.0);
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
            point: c.point,
            axis: c.axis,
        })
        .filter(|r| r.factor > 0.0);
    BodyForce {
        uniform: std::array::from_fn(|i| density * gravity[i] + volume_force[i]),
        rotation,
    }
}

fn scatter(forces: &mut [[f64; 3]], element: &Element, element_forces: &[f64]) {
    for (a, &node) in element.nodes.iter().enumerate() {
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

/// Elasticity of the element's material in global axes (rotated by its orientation, if any).
pub fn element_elasticity(model: &Model, element: &Element) -> ElasticityMatrix {
    let elastic = model.material_of(element).elastic;
    let local = material::elasticity(&elastic.expect("validated elastic"));
    match element.orientation {
        Some(index) => material::rotate_to_global(&local, &model.orientations[index].axes),
        None => local,
    }
}

fn element_error(element: &Element, message: String) -> Error {
    Error::Model(format!("element {}: {message}", element.id))
}

/// ccx `stiff(1)`, the first stored elastic constant: E for isotropic material, else
/// D1111 of the elasticity `d` in global axes.
fn hourglass_modulus(model: &Model, element: &Element, d: &ElasticityMatrix) -> f64 {
    match model
        .material_of(element)
        .elastic
        .as_ref()
        .expect("validated elastic")
    {
        Elastic::Isotropic(isotropic) => isotropic.youngs_modulus,
        Elastic::Orthotropic(_) | Elastic::Anisotropic(_) => d[0][0],
    }
}

fn element_stiffness(model: &Model, element: &Element) -> Result<ElementStiffness> {
    let d = element_elasticity(model, element);
    let coords = element_coords(model, element);
    let hourglass = hourglass_modulus(model, element, &d);
    elements::stiffness(element.kind, &coords, &d, hourglass).map_err(|e| element_error(element, e))
}

fn element_displacements(element: &Element, displacements: &[[f64; 3]]) -> Vec<f64> {
    element
        .nodes
        .iter()
        .flat_map(|&n| displacements[n])
        .collect()
}

/// ccx resultsmech.f/linel.f: stress = D * engineering strain; printed strain uses tensor shear.
fn integration_point_results(
    model: &Model,
    element: &Element,
    displacements: &[[f64; 3]],
) -> Result<Vec<IntegrationPointResult>> {
    let d = element_elasticity(model, element);
    let u = element_displacements(element, displacements);
    let strains = elements::strains(element.kind, &element_coords(model, element), &u)
        .map_err(|e| element_error(element, e))?;
    Ok(strains
        .into_iter()
        .map(|engineering| {
            let stress = d.map(|row| row.iter().zip(&engineering).map(|(a, b)| a * b).sum());
            let mut strain = engineering;
            for shear in &mut strain[3..] {
                *shear /= 2.0;
            }
            IntegrationPointResult { stress, strain }
        })
        .collect())
}

fn internal_forces(model: &Model, displacements: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
    let mut forces = vec![[0.0; 3]; displacements.len()];
    for element in &model.elements {
        let k = element_stiffness(model, element)?;
        scatter(
            &mut forces,
            element,
            &k.times(&element_displacements(element, displacements)),
        );
    }
    Ok(forces)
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
            if let StepEvent::Finished(StepOutcome { solved, .. }) = event {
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
