//! Constraint elimination: every displacement DOF is expressed as an affine combination of
//! the free unknowns, u = T·u_free + u_p (SPCs give u_p, MPCs give rows of T). Assembly
//! then forms TᵀKT and Tᵀ(f − K·u_p), as ccx does implicitly (mastruct.c, mafillsm.f).

mod coupling;
mod distributing;
mod mean_displacement;
mod mean_rotation;
mod rigid;
mod tie;

pub(crate) use coupling::couple_kinematically;
pub(crate) use distributing::distribute_over_surface;
pub(crate) use mean_displacement::couple_mean_displacement;
pub(crate) use mean_rotation::fix_mean_rotation;
pub(crate) use rigid::fix_to_rigid_body;
pub(crate) use tie::tie_slave_nodes;

use std::collections::{HashMap, HashSet};

use crate::error::{Error, Result};
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId, Step};

/// Independent terms with a smaller coefficient are dropped after cascading (cascade.c).
const ZERO_COEFFICIENT: f64 = 1e-10;

/// u = Σ coefficient·u_free[equation] + offset.
#[derive(Debug, Clone, Default)]
pub struct Affine {
    pub terms: Vec<(usize, f64)>,
    pub offset: f64,
}

#[derive(Debug, Clone, Copy)]
enum DofKind {
    /// Not part of the system (no element, no active equation): displacement 0, loads ignored.
    Inactive,
    Free(usize),
    Prescribed(f64),
    /// Dependent DOF of the equation with this index in `DofMap::equations`.
    Dependent(usize),
}

pub struct DofMap {
    kinds: Vec<[DofKind; 3]>,
    expansions: Vec<[Affine; 3]>,
    /// Equations after cascading: no independent term is the dependent DOF of an equation.
    /// After construction, without their terms on hidden nodes.
    equations: Vec<Equation>,
    in_element: Vec<bool>,
    pub count: usize,
}

impl DofMap {
    pub fn new(model: &Model, equations: &Equations, step: &Step) -> Result<Self> {
        let spcs = SpcSet::new(model, equations, step)?;
        let node_count = model.nodes.len() + spcs.hidden_nodes;
        let equations = cascade(spcs.equations.as_slice())?;
        let mut in_element = vec![false; node_count];
        for element in &model.elements {
            for &node in &element.nodes {
                in_element[node] = true;
            }
        }

        let mut active: Vec<[bool; 3]> = in_element.iter().map(|&a| [a; 3]).collect();
        // mastruct.c: in input order, an equation activates all its DOFs if at least one is
        // already active; otherwise all of them stay inactive.
        for equation in &equations {
            if equation.terms.iter().any(|t| active[t.node][t.dof - 1]) {
                for t in &equation.terms {
                    active[t.node][t.dof - 1] = true;
                }
            }
        }

        let mut kinds = vec![[DofKind::Inactive; 3]; node_count];
        for (node, slots) in active.iter().enumerate() {
            for (direction, &is_active) in slots.iter().enumerate() {
                if is_active {
                    kinds[node][direction] = DofKind::Free(0);
                }
            }
        }
        for &((node, dof), value) in &spcs.prescribed {
            kinds[node][dof - 1] = DofKind::Prescribed(value);
        }
        for (index, equation) in equations.iter().enumerate() {
            let EquationTerm { node, dof, .. } = *equation.dependent();
            if matches!(kinds[node][dof - 1], DofKind::Prescribed(_)) {
                return Err(Error::Model(format!(
                    "node {node} in direction {dof} is the dependent DOF of an equation \
                     and also has a boundary condition"
                )));
            }
            if active[node][dof - 1] {
                kinds[node][dof - 1] = DofKind::Dependent(index);
            }
        }
        let mut count = 0;
        for slot in kinds.iter_mut().flatten() {
            if let DofKind::Free(eq) = slot {
                *eq = count;
                count += 1;
            }
        }

        let mut map = DofMap {
            expansions: Vec::new(),
            kinds,
            equations,
            in_element,
            count,
        };
        map.expansions = (0..model.nodes.len())
            .map(|node| std::array::from_fn(|direction| map.expand(node, direction)))
            .collect();
        map.drop_hidden_nodes(model.nodes.len());
        Ok(map)
    }

    /// Hidden nodes only carry the values of transformed SPCs into the expansions. Once those
    /// are built, they are dropped, so that no node id beyond the model's shows.
    fn drop_hidden_nodes(&mut self, model_nodes: usize) {
        self.kinds.truncate(model_nodes);
        self.in_element.truncate(model_nodes);
        for equation in &mut self.equations {
            equation.terms.retain(|term| term.node < model_nodes);
        }
    }

    fn expand(&self, node: NodeId, direction: usize) -> Affine {
        match self.kinds[node][direction] {
            DofKind::Inactive => Affine::default(),
            DofKind::Free(eq) => Affine {
                terms: vec![(eq, 1.0)],
                offset: 0.0,
            },
            DofKind::Prescribed(value) => Affine {
                terms: Vec::new(),
                offset: value,
            },
            DofKind::Dependent(index) => {
                let equation = &self.equations[index];
                let scale = -1.0 / equation.dependent().coefficient;
                let mut result = Affine::default();
                for term in equation.independents() {
                    // Cascading guarantees independents are never dependent DOFs.
                    let inner = self.expand(term.node, term.dof - 1);
                    let factor = scale * term.coefficient;
                    result
                        .terms
                        .extend(inner.terms.iter().map(|&(eq, c)| (eq, factor * c)));
                    result.offset += factor * inner.offset;
                }
                result
            }
        }
    }

    /// The node of each free unknown, by unknown index.
    pub fn unknown_nodes(&self) -> Vec<NodeId> {
        let mut nodes = vec![0; self.count];
        for (node, slots) in self.kinds.iter().enumerate() {
            for slot in slots {
                if let DofKind::Free(eq) = *slot {
                    nodes[eq] = node;
                }
            }
        }
        nodes
    }

    /// The displacement of (node, direction 0..3) in terms of the free unknowns.
    pub fn expansion(&self, node: NodeId, direction: usize) -> &Affine {
        &self.expansions[node][direction]
    }

    /// The free unknowns taken from nodal displacements (by node id).
    pub fn free_values(&self, displacements: &[[f64; 3]]) -> Vec<f64> {
        let mut values = vec![0.0; self.count];
        for (node, slots) in self.kinds.iter().enumerate() {
            for (direction, slot) in slots.iter().enumerate() {
                if let DofKind::Free(eq) = *slot {
                    values[eq] = displacements[node][direction];
                }
            }
        }
        values
    }

    /// Values of the free unknowns placed at their DOFs, zero elsewhere (by node id): the
    /// inverse of [`DofMap::free_values`].
    pub fn at_free_dofs(&self, values: &[f64]) -> Vec<[f64; 3]> {
        self.kinds
            .iter()
            .map(|slots| {
                std::array::from_fn(|direction| match slots[direction] {
                    DofKind::Free(eq) => values[eq],
                    _ => 0.0,
                })
            })
            .collect()
    }

    /// The displacements of the first `nodes` node ids for the free unknowns `solution`.
    pub fn displacements(&self, solution: &[f64], nodes: usize) -> Vec<[f64; 3]> {
        (0..nodes)
            .map(|node| {
                std::array::from_fn(|direction| self.displacement(node, direction, solution))
            })
            .collect()
    }

    pub fn displacement(&self, node: NodeId, direction: usize, solution: &[f64]) -> f64 {
        let affine = self.expansion(node, direction);
        affine.offset
            + affine
                .terms
                .iter()
                .map(|&(eq, c)| c * solution[eq])
                .sum::<f64>()
    }

    /// ccx resultsforc.c: nodes in no element receive the equation reactions
    /// −cₖ·λ with λ = f(dependent)/c(dependent); element nodes keep their element forces.
    pub fn add_equation_reactions(&self, forces: &mut [[f64; 3]]) {
        for equation in &self.equations {
            let dependent = equation.dependent();
            let lambda = forces[dependent.node][dependent.dof - 1] / dependent.coefficient;
            for term in equation.independents() {
                if !self.in_element[term.node] {
                    forces[term.node][term.dof - 1] -= term.coefficient * lambda;
                }
            }
            if !self.in_element[dependent.node] {
                forces[dependent.node][dependent.dof - 1] = 0.0;
            }
        }
    }
}

/// A transformed term's coefficient below this is dropped from an `*EQUATION`, and is not
/// eligible for the dependent side of an `*EQUATION` or a transformed SPC.
const SMALL_DEPENDENT_COEFFICIENT: f64 = 1e-5;

/// The deck's MPCs in the order ccx makes them, every term in global DOFs: the `*EQUATION`
/// constraints, added through `add`, which does the rewrite of transformed-node terms, and
/// the MPCs the other constraint cards generate, added through `push`.
#[derive(Debug, Clone, Default)]
pub struct Equations {
    list: Vec<Equation>,
    dependents: HashSet<(NodeId, Dof)>,
}

impl Equations {
    pub fn as_slice(&self) -> &[Equation] {
        &self.list
    }

    /// Whether an MPC has `dof` of `node` as its dependent DOF.
    pub fn is_dependent(&self, node: NodeId, dof: Dof) -> bool {
        self.dependents.contains(&(node, dof))
    }

    /// Adds an `*EQUATION` as written in the deck (terms in local DOFs on transformed nodes
    /// of `model`). Equations must be added in deck order: the rewrite of a transformed
    /// dependent term depends on the earlier ones. The error is the message for the deck line.
    pub fn add(
        &mut self,
        model: &Model,
        terms: &[EquationTerm],
    ) -> std::result::Result<(), String> {
        let terms = self.expand_transformed_terms(model, terms)?;
        let dependent = terms[0];
        if self.is_dependent(dependent.node, dependent.dof) {
            return Err(format!(
                "node {} in direction {} is the dependent DOF of two different equations",
                dependent.node, dependent.dof
            ));
        }
        self.push(Equation { terms });
        Ok(())
    }

    /// Adds an MPC as it is: its terms in global DOFs, the dependent DOF first. The caller
    /// sees to it that no earlier MPC has that dependent DOF.
    pub fn push(&mut self, equation: Equation) {
        let dependent = equation.dependent();
        self.dependents.insert((dependent.node, dependent.dof));
        self.list.push(equation);
    }

    /// ccx equations.f: a term c·u_local(dir) on a transformed node becomes Σ_j c·a(j,dir)·u_j
    /// (global directions starting at dir, small |a| dropped). For the first term the global
    /// direction that comes first is the dependent one: the first from dir on that is not the
    /// dependent DOF of an earlier equation and has a coefficient that is not small.
    fn expand_transformed_terms(
        &self,
        model: &Model,
        terms: &[EquationTerm],
    ) -> std::result::Result<Vec<EquationTerm>, String> {
        let mut expanded = Vec::with_capacity(terms.len());
        for (index, term) in terms.iter().enumerate() {
            let Some(axes) = model.local_axes(term.node) else {
                expanded.push(*term);
                continue;
            };
            let column = term.dof - 1;
            let usable =
                |direction: usize| axes[direction][column].abs() >= SMALL_DEPENDENT_COEFFICIENT;
            let mut start = column;
            if index == 0 {
                start = (0..3)
                    .map(|k| (column + k) % 3)
                    .find(|&direction| {
                        usable(direction) && !self.is_dependent(term.node, direction + 1)
                    })
                    .ok_or_else(|| {
                        format!(
                            "the local direction {} of node {} cannot be the dependent side of \
                         an equation: all its global DOFs are used by other equations",
                            term.dof, term.node
                        )
                    })?;
            }
            expanded.extend(
                (0..3)
                    .map(|k| (start + k) % 3)
                    .filter(|&direction| usable(direction))
                    .map(|direction| EquationTerm {
                        node: term.node,
                        dof: direction + 1,
                        coefficient: term.coefficient * axes[direction][column],
                    }),
            );
        }
        Ok(expanded)
    }
}

/// The step's SPCs with those on transformed nodes rewritten as in ccx bounadd.f: an SPC
/// u_local(i) = value becomes the equation Σ_j a(j,i)·u_j − u_i(hidden) = 0 plus the SPC
/// u_i(hidden) = value on a hidden node (one per transformed node, ids after the model's).
struct SpcSet {
    prescribed: Vec<((NodeId, Dof), f64)>,
    /// The model's equations followed by the generated ones.
    equations: Equations,
    hidden_nodes: usize,
}

/// Coefficients below this are dropped from a transformed SPC's equation.
const NEGLIGIBLE_COEFFICIENT: f64 = 1e-30;

impl SpcSet {
    fn new(model: &Model, equations: &Equations, step: &Step) -> Result<Self> {
        let mut set = SpcSet {
            prescribed: Vec::new(),
            equations: equations.clone(),
            hidden_nodes: 0,
        };
        let mut hidden: HashMap<NodeId, NodeId> = HashMap::new();
        for (&(node, dof), &value) in &step.prescribed_displacements {
            let Some(axes) = model.local_axes(node) else {
                set.prescribed.push(((node, dof), value));
                continue;
            };
            let hidden_node = *hidden.entry(node).or_insert_with(|| {
                set.hidden_nodes += 1;
                model.nodes.len() + set.hidden_nodes - 1
            });
            let column = dof - 1;
            // Global directions by decreasing |a(j,i)|; the first free one is dependent.
            let mut order = [0, 1, 2];
            order.sort_by(|&p, &q| axes[q][column].abs().total_cmp(&axes[p][column].abs()));
            let first = (0..3)
                .find(|&k| {
                    let direction = order[k];
                    axes[direction][column].abs() >= SMALL_DEPENDENT_COEFFICIENT
                        && !set.equations.is_dependent(node, direction + 1)
                })
                .ok_or_else(|| {
                    Error::Model(format!(
                        "the boundary condition on node {node} in local direction {dof} cannot \
                         be applied: all global DOFs of the node are dependent DOFs of other \
                         equations or have too small a coefficient"
                    ))
                })?;
            let mut terms: Vec<EquationTerm> = (0..3)
                .map(|k| order[(first + k) % 3])
                .filter(|&direction| axes[direction][column].abs() >= NEGLIGIBLE_COEFFICIENT)
                .map(|direction| EquationTerm {
                    node,
                    dof: direction + 1,
                    coefficient: axes[direction][column],
                })
                .collect();
            terms.push(EquationTerm {
                node: hidden_node,
                dof,
                coefficient: -1.0,
            });
            set.equations.push(Equation { terms });
            set.prescribed.push(((hidden_node, dof), value));
        }
        Ok(set)
    }
}

/// Rewrites the equations so that no independent term is the dependent DOF of an equation
/// (ccx cascade.c), merging repeated DOFs and dropping vanishing independent terms. This is
/// Gauss-Jordan elimination of the dependent DOFs in input order, so equations that refer to
/// each other's dependents, cyclically or not (several transformed SPCs on one node, *EQUATIONs
/// on transformed nodes), are resolved exactly. ccx's repeated substitution reaches the same
/// equations; a cycle that leaves a zero dependent coefficient is an error (ccx only warns).
pub fn cascade(equations: &[Equation]) -> Result<Vec<Equation>> {
    let mut equations: Vec<Equation> = equations.iter().map(merged).collect();
    let dependent_of: HashMap<(NodeId, Dof), usize> = equations
        .iter()
        .enumerate()
        .map(|(index, e)| ((e.dependent().node, e.dependent().dof), index))
        .collect();
    for index in 0..equations.len() {
        // Equations before `index` are free of each other's dependents; substituting them
        // never brings one of those dependents back.
        while let Some((position, source)) = equations[index]
            .independents()
            .iter()
            .enumerate()
            .find_map(|(k, t)| match dependent_of.get(&(t.node, t.dof)) {
                Some(&s) if s < index => Some((k + 1, s)),
                _ => None,
            })
        {
            equations[index] = substituted(&equations[index], position, &equations[source]);
        }
        let d = *equations[index].dependent();
        if d.coefficient.abs() < ZERO_COEFFICIENT {
            return Err(Error::Model(format!(
                "the coefficient of the dependent DOF (node {} in direction {}) of an equation \
                 is zero (after substituting dependent DOFs of other equations)",
                d.node, d.dof
            )));
        }
        for earlier in 0..index {
            if let Some(position) = equations[earlier]
                .independents()
                .iter()
                .position(|t| (t.node, t.dof) == (d.node, d.dof))
            {
                equations[earlier] =
                    substituted(&equations[earlier], position + 1, &equations[index]);
            }
        }
    }
    Ok(equations)
}

/// `equation` with its term at `position` replaced by that DOF's expression from `source`
/// (whose dependent DOF it is).
fn substituted(equation: &Equation, position: usize, source: &Equation) -> Equation {
    let mut terms = equation.terms.clone();
    let replaced = terms.remove(position);
    let factor = -replaced.coefficient / source.dependent().coefficient;
    terms.extend(source.independents().iter().map(|t| EquationTerm {
        coefficient: factor * t.coefficient,
        ..*t
    }));
    merged(&Equation { terms })
}

fn merged(equation: &Equation) -> Equation {
    let mut terms: Vec<EquationTerm> = Vec::with_capacity(equation.terms.len());
    for term in &equation.terms {
        match terms
            .iter_mut()
            .find(|t| t.node == term.node && t.dof == term.dof)
        {
            Some(existing) => existing.coefficient += term.coefficient,
            None => terms.push(*term),
        }
    }
    let independents = terms.split_off(1);
    terms.extend(
        independents
            .into_iter()
            .filter(|t| t.coefficient.abs() >= ZERO_COEFFICIENT),
    );
    Equation { terms }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Element, ElementType, Transform, TransformKind, to_local};

    const TOLERANCE: f64 = 1e-12;

    /// A model with one C3D4 element on nodes 1..=4 and no constraints.
    fn tetrahedron() -> Model {
        let mut model = Model {
            nodes: vec![
                None,
                Some([1.0, 1.0, 0.0]),
                Some([2.0, 0.0, 0.0]),
                Some([0.0, 2.0, 0.0]),
                Some([0.0, 0.0, 2.0]),
            ],
            ..Model::default()
        };
        model.elements.push(Element {
            id: 1,
            kind: ElementType::C3D4,
            nodes: vec![1, 2, 3, 4],
            material: None,
            orientation: None,
        });
        model
    }

    fn transform(model: &mut Model, node: NodeId, kind: TransformKind, a: [f64; 3], b: [f64; 3]) {
        model.transforms.push(Transform { kind, a, b });
        model
            .node_transforms
            .insert(node, model.transforms.len() - 1);
    }

    /// Local axes e1 = (x+y)/√2, e2 = (−x+y)/√2, e3 = z.
    fn rotate_45_degrees(model: &mut Model, node: NodeId) {
        transform(
            model,
            node,
            TransformKind::Rectangular,
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        );
    }

    fn term(node: NodeId, dof: Dof, coefficient: f64) -> EquationTerm {
        EquationTerm {
            node,
            dof,
            coefficient,
        }
    }

    /// The equations of `model`, each added as written.
    fn equations(model: &Model, written: &[&[EquationTerm]]) -> Equations {
        let mut equations = Equations::default();
        for terms in written {
            equations.add(model, terms).unwrap();
        }
        equations
    }

    /// Distinct values for the free unknowns.
    fn solution(map: &DofMap) -> Vec<f64> {
        (0..map.count).map(|i| 0.1 + 0.37 * i as f64).collect()
    }

    fn displacement(map: &DofMap, node: NodeId, solution: &[f64]) -> [f64; 3] {
        std::array::from_fn(|direction| map.displacement(node, direction, solution))
    }

    /// The displacement of a transformed node in its local axes.
    fn local_displacement(map: &DofMap, model: &Model, node: NodeId, solution: &[f64]) -> [f64; 3] {
        to_local(
            &model.local_axes(node).unwrap(),
            displacement(map, node, solution),
        )
    }

    fn assert_close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < TOLERANCE,
            "{actual} differs from {expected}"
        );
    }

    #[test]
    fn a_cascade_ties_every_dependent_to_the_last_independent() {
        let model = tetrahedron();
        let equations = equations(
            &model,
            &[
                &[term(1, 1, 1.0), term(2, 1, -1.0)],
                &[term(2, 1, 2.0), term(3, 1, -4.0)],
            ],
        );
        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();
        let s = solution(&map);

        let u3 = map.displacement(3, 0, &s);
        assert_ne!(u3, 0.0);
        assert_close(map.displacement(2, 0, &s), 2.0 * u3);
        assert_close(map.displacement(1, 0, &s), 2.0 * u3);
    }

    #[test]
    fn an_equation_on_a_transformed_node_holds_in_its_local_axes() {
        let mut model = tetrahedron();
        rotate_45_degrees(&mut model, 1);
        let equations = equations(&model, &[&[term(1, 1, 1.0), term(2, 1, -1.0)]]);
        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();
        let s = solution(&map);

        let local = local_displacement(&map, &model, 1, &s);
        assert_close(local[0], map.displacement(2, 0, &s));
    }

    #[test]
    fn an_equation_with_a_transformed_independent_term_holds_in_its_local_axes() {
        let mut model = tetrahedron();
        rotate_45_degrees(&mut model, 1);
        let equations = equations(&model, &[&[term(2, 1, 1.0), term(1, 2, 2.0)]]);
        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();
        let s = solution(&map);

        let local = local_displacement(&map, &model, 1, &s);
        assert_ne!(local[1], 0.0);
        assert_close(map.displacement(2, 0, &s), -2.0 * local[1]);
    }

    #[test]
    fn a_cylindrical_spc_prescribes_the_radial_displacement() {
        let mut model = tetrahedron();
        transform(
            &mut model,
            1,
            TransformKind::Cylindrical,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
        );
        let mut step = Step::default();
        step.prescribed_displacements.insert((1, 1), 0.5);
        let map = DofMap::new(&model, &Equations::default(), &step).unwrap();
        let s = solution(&map);

        assert_close(local_displacement(&map, &model, 1, &s)[0], 0.5);
    }

    #[test]
    fn an_equation_and_an_spc_on_one_transformed_node_both_hold() {
        let mut model = tetrahedron();
        rotate_45_degrees(&mut model, 1);
        let equations = equations(&model, &[&[term(1, 1, 1.0), term(2, 1, -1.0)]]);
        let mut step = Step::default();
        step.prescribed_displacements.insert((1, 2), 0.25);
        let map = DofMap::new(&model, &equations, &step).unwrap();
        let s = solution(&map);

        let local = local_displacement(&map, &model, 1, &s);
        assert_close(local[0], map.displacement(2, 0, &s));
        assert_close(local[1], 0.25);
    }

    #[test]
    fn hidden_nodes_of_transformed_spcs_stay_out_of_the_interface() {
        let mut model = tetrahedron();
        rotate_45_degrees(&mut model, 1);
        let mut step = Step::default();
        step.prescribed_displacements.insert((1, 1), 0.5);
        let map = DofMap::new(&model, &Equations::default(), &step).unwrap();

        assert!(map.unknown_nodes().iter().all(|&n| n < model.nodes.len()));
        let mut forces = vec![[1.0; 3]; model.nodes.len()];
        map.add_equation_reactions(&mut forces);
        assert_eq!(forces, vec![[1.0; 3]; model.nodes.len()]);
    }

    #[test]
    fn a_dependent_dof_with_a_prescribed_displacement_is_rejected() {
        let model = tetrahedron();
        let equations = equations(&model, &[&[term(1, 1, 1.0), term(2, 1, -1.0)]]);
        let mut step = Step::default();
        step.prescribed_displacements.insert((1, 1), 0.0);

        let Err(Error::Model(message)) = DofMap::new(&model, &equations, &step) else {
            panic!("expected a model error");
        };
        assert_eq!(
            message,
            "node 1 in direction 1 is the dependent DOF of an equation and also has a boundary \
             condition"
        );
    }

    #[test]
    fn two_equations_with_one_dependent_dof_are_rejected() {
        let model = tetrahedron();
        let mut equations = equations(&model, &[&[term(1, 1, 1.0), term(2, 1, -1.0)]]);

        assert_eq!(
            equations.add(&model, &[term(1, 1, 2.0), term(3, 1, -1.0)]),
            Err("node 1 in direction 1 is the dependent DOF of two different equations".into())
        );
        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();
        let s = solution(&map);
        assert_close(map.displacement(1, 0, &s), map.displacement(2, 0, &s));
        assert_ne!(map.displacement(1, 0, &s), map.displacement(3, 0, &s));
    }

    #[test]
    fn a_transformed_dependent_skips_global_dofs_that_are_already_dependent() {
        let mut model = tetrahedron();
        // Local axis 1 has no x component, so its dependent is global y; local axis 2 starts
        // at y, which is then taken, and must move on to z.
        transform(
            &mut model,
            1,
            TransformKind::Rectangular,
            [0.0, 1.0, 1.0],
            [1.0, 1.0, 0.0],
        );
        let mut equations = equations(
            &model,
            &[
                &[term(1, 1, 1.0), term(2, 1, -1.0)],
                &[term(1, 2, 1.0), term(3, 1, -1.0)],
            ],
        );
        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();
        let s = solution(&map);

        let local = local_displacement(&map, &model, 1, &s);
        assert_close(local[0], map.displacement(2, 0, &s));
        assert_close(local[1], map.displacement(3, 0, &s));
        assert_eq!(
            equations.add(&model, &[term(1, 1, 1.0), term(4, 1, -1.0)]),
            Err(
                "the local direction 1 of node 1 cannot be the dependent side of an equation: \
                 all its global DOFs are used by other equations"
                    .into()
            )
        );
    }
}
