//! Constraint elimination: every displacement DOF is expressed as an affine combination of
//! the free unknowns, u = T·u_free + u_p (SPCs give u_p, MPCs give rows of T). Assembly
//! then forms TᵀKT and Tᵀ(f − K·u_p), as ccx does implicitly (mastruct.c, mafillsm.f).

mod coupling;
mod distance;
mod distributing;
mod geometric;
mod knot;
mod mean_displacement;
mod mean_rotation;
mod nonlinear;
mod pretension;
mod rigid;
mod tie;

pub(crate) use coupling::{KinematicCard, couple_kinematically};
pub(crate) use distance::limit_distance;
pub(crate) use distributing::distribute_over_surface;
pub(crate) use knot::{KnotNodes, Stretch, tie_to_knot};
pub(crate) use mean_displacement::couple_mean_displacement;
pub(crate) use mean_rotation::{fix_mean_rotation, fix_section_rotation};
pub(crate) use pretension::{cut_along, tie_ends};
pub(crate) use rigid::fix_to_rigid_body;
pub(crate) use tie::tie_slave_nodes;

use std::collections::{BTreeSet, HashMap, HashSet};

use crate::error::{Error, Result};
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId, Step};
pub(crate) use geometric::{keep_distance, keep_in_plane, keep_on_line};
use mean_rotation::Cloud;
pub use nonlinear::StepPoint;
use nonlinear::{Before, NonlinearMpc};

/// Independent terms with a smaller coefficient are dropped after cascading (cascade.c).
const ZERO_COEFFICIENT: f64 = 1e-10;

/// The smallest coefficient ccx lets a dependent DOF have when it picks one (equations.f,
/// bounadd.f, mpcadd.f, usermpc.f) or keeps one (nonlinmpc.f). A transformed term's
/// coefficient below this is also dropped from an `*EQUATION`.
const SMALL_DEPENDENT_COEFFICIENT: f64 = 1e-5;

fn term(node: NodeId, dof: Dof, coefficient: f64) -> EquationTerm {
    EquationTerm {
        node,
        dof,
        coefficient,
    }
}

/// Where `node` is in the input. The cards have checked that it is defined.
fn input_position(model: &Model, node: NodeId) -> [f64; 3] {
    model.node(node).expect("validated node")
}

/// Where the nodes are in the input.
fn coordinates<const N: usize>(model: &Model, nodes: [NodeId; N]) -> [[f64; 3]; N] {
    nodes.map(|node| input_position(model, node))
}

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
    /// The MPCs after cascading: no independent term is the dependent DOF of an MPC.
    /// After construction, without their terms on hidden nodes.
    equations: Vec<Equation>,
    in_element: Vec<bool>,
    unused_original_dofs: BTreeSet<(NodeId, Dof)>,
    pub count: usize,
}

impl DofMap {
    pub fn new(model: &Model, equations: &Equations, step: &Step) -> Result<Self> {
        let spcs = SpcSet::new(model, equations, step)?;
        let node_count = model.nodes.len() + spcs.hidden_nodes;
        let equations = spcs
            .equations
            .cascaded(|&(node, dof)| step.later_mpcs.contains(&(node, dof)))?;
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
                    "node {node} in direction {dof} is the dependent DOF of an MPC \
                     and also has a boundary condition"
                )));
            }
            // mastruct.c: also where all DOFs of the equation were inactive, because a later
            // equation may have activated the independent ones.
            kinds[node][dof - 1] = DofKind::Dependent(index);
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
            unused_original_dofs: step.unused_original_dofs.clone(),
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
                // A homogeneous MPC starts from 0 and not from −0, which the results would show.
                let offset = if equation.constant == 0.0 {
                    0.0
                } else {
                    scale * equation.constant
                };
                let mut result = Affine {
                    terms: Vec::new(),
                    offset,
                };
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

    /// Whether the free unknowns of `other` are the same DOFs with the same numbers, so
    /// that a reduced vector of one is a reduced vector of the other.
    pub fn same_unknowns(&self, other: &DofMap) -> bool {
        let unknown = |kind: &DofKind| match *kind {
            DofKind::Free(eq) => Some(eq),
            _ => None,
        };
        let unknowns = |map: &DofMap| -> Vec<Option<usize>> {
            map.kinds.iter().flatten().map(unknown).collect()
        };
        self.count == other.count && unknowns(self) == unknowns(other)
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

    /// Whether the displacement of (original node, direction 0..3) is a free unknown for ccx,
    /// so that the output shows it and not the mean over the thickness.
    pub fn keeps_own_value(&self, node: NodeId, direction: usize) -> bool {
        matches!(self.kinds[node][direction], DofKind::Free(_))
            && !self.unused_original_dofs.contains(&(node, direction + 1))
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

    /// Gives every DOF that is not part of the system the displacement it has in `before`
    /// (both by node id): ccx leaves such a DOF where it was. It has one from an MPC that
    /// had a term for it and has none now, as an `*MPC` DIST that was linked.
    pub fn keep_inactive(&self, displacements: &mut [[f64; 3]], before: &[[f64; 3]]) {
        let nodes = displacements.iter_mut().zip(before).zip(&self.kinds);
        for ((now, before), kinds) in nodes {
            for direction in 0..3 {
                if matches!(kinds[direction], DofKind::Inactive) {
                    now[direction] = before[direction];
                }
            }
        }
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

/// The deck's MPCs in the order ccx makes them, every term in global DOFs: the `*EQUATION`
/// constraints, added through `add`, which does the rewrite of transformed-node terms, and
/// the MPCs the other constraint cards generate, added through `push` and `push_at_input`.
#[derive(Debug, Clone, Default)]
pub struct Equations {
    list: Vec<Equation>,
    dependents: HashSet<(NodeId, Dof)>,
    /// The nonlinear MPCs among them, by their place in the list.
    nonlinear: Vec<(usize, NonlinearMpc)>,
    /// What each nonlinear MPC was violated by when it was linearised last (ccx `xbounact`
    /// of its extra node); zero before the first time.
    residuals: Vec<f64>,
    /// Σ c·u of each MPC at the displacements u it holds the changes from: those it was
    /// linearised at last, or put on the constraints since ([`Equations::held_from`]); none
    /// before.
    linearised_from: Vec<f64>,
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
        self.push(Equation::homogeneous(terms))
    }

    /// Adds an MPC as it is: its terms in global DOFs, the dependent DOF first. That an
    /// earlier MPC has that dependent DOF is an error; ccx leaves such an MPC out, with a
    /// warning or without one. The error is the message for the card.
    pub fn push(&mut self, equation: Equation) -> std::result::Result<(), String> {
        let dependent = equation.dependent();
        if !self.dependents.insert((dependent.node, dependent.dof)) {
            return Err(format!(
                "DOF {} of node {} is already the dependent DOF of an MPC",
                dependent.dof, dependent.node
            ));
        }
        self.list.push(equation);
        Ok(())
    }

    /// Adds an MPC that an iterating step linearises anew at its displacements; `equation`
    /// is what it is at the input coordinates, for a step that does not iterate.
    pub(crate) fn push_nonlinear(
        &mut self,
        equation: Equation,
        mpc: NonlinearMpc,
    ) -> std::result::Result<(), String> {
        let index = self.list.len();
        self.push(equation)?;
        self.nonlinear.push((index, mpc));
        self.residuals.push(0.0);
        Ok(())
    }

    /// Adds a nonlinear MPC with its linearisation at the input coordinates as its equation
    /// there: what a step that does not iterate solves with, and what gives the MPC its
    /// dependent DOF for the cards that follow.
    pub(crate) fn push_at_input(
        &mut self,
        model: &Model,
        mut mpc: NonlinearMpc,
    ) -> std::result::Result<(), String> {
        let at_rest = vec![[0.0; 3]; model.nodes.len()];
        let before = Before {
            terms: &[],
            taken: &|_, _| false,
            point: StepPoint::END,
        };
        let linearisation = mpc.linearised(model, &at_rest, before)?;
        self.push_nonlinear(linearisation.equation(&at_rest), mpc)
    }

    /// The MPCs cascaded ([`cascade`]), without those whose dependent DOF is `left_out`.
    ///
    /// ccx evaluates a linear MPC for the displacements and a nonlinear one for their
    /// changes since its linearisation, or since the displacements were last put on the
    /// constraints (resultsini.c). It carries what a nonlinear MPC was
    /// violated by as a term on an extra node, which cascading puts into the linear MPCs
    /// that depend on it: those hold for the displacements with that constant, not with the
    /// one the nonlinear MPC has for the changes.
    fn cascaded(&self, left_out: impl Fn(&(NodeId, Dof)) -> bool) -> Result<Vec<Equation>> {
        let kept = |equation: &&Equation| {
            let dependent = equation.dependent();
            !left_out(&(dependent.node, dependent.dof))
        };
        if !self.nonlinear_depend() {
            let list: Vec<Equation> = self.list.iter().filter(kept).cloned().collect();
            return cascade(&list);
        }
        let mut for_displacements = self.list.clone();
        let mut for_changes = self.list.clone();
        let mut linear = vec![true; self.list.len()];
        for (index, at) in self.linearised_from.iter().enumerate() {
            for_changes[index].constant = -at;
        }
        for (&(index, _), &residual) in self.nonlinear.iter().zip(&self.residuals) {
            for_displacements[index].constant = residual;
            for_changes[index].constant = self.list[index].constant;
            linear[index] = false;
        }
        let kept_only = |list: Vec<Equation>| -> Vec<Equation> {
            list.into_iter().filter(|e| kept(&e)).collect()
        };
        let mut cascaded = cascade(&kept_only(for_displacements))?;
        let for_changes = cascade(&kept_only(for_changes))?;
        let linear = (self.list.iter().zip(linear)).filter(|(e, _)| kept(e));
        for ((equation, changes), (_, linear)) in cascaded.iter_mut().zip(for_changes).zip(linear) {
            if !linear {
                equation.constant = changes.constant;
            }
        }
        Ok(cascaded)
    }

    /// What each nonlinear MPC was violated by when it was linearised last, in their order.
    pub fn residuals(&self) -> &[f64] {
        &self.residuals
    }

    /// Whether an iterating step has MPCs to linearise anew.
    pub fn has_nonlinear(&self) -> bool {
        !self.nonlinear.is_empty()
    }

    /// Where a nonlinear MPC and another MPC depend on each other: one of the two has the
    /// dependent DOF of the other among its terms. Each as the place of the MPC with that
    /// term, the term, and the place of the other.
    fn nonlinear_dependences(&self) -> Vec<(usize, EquationTerm, usize)> {
        let nonlinear: HashSet<usize> = self.nonlinear.iter().map(|&(index, _)| index).collect();
        let dependent_of: HashMap<(NodeId, Dof), usize> = (self.list.iter().enumerate())
            .map(|(index, e)| ((e.dependent().node, e.dependent().dof), index))
            .collect();
        let equations = self.list.iter().enumerate();
        let terms =
            equations.flat_map(|(index, e)| e.independents().iter().map(move |t| (index, *t)));
        let dependences = terms.filter_map(|(index, term)| {
            let other = *dependent_of.get(&(term.node, term.dof))?;
            Some((index, term, other))
        });
        dependences
            .filter(|(index, _, other)| nonlinear.contains(index) || nonlinear.contains(other))
            .collect()
    }

    /// Whether a nonlinear MPC and another MPC depend on each other. ccx makes all MPCs anew
    /// in every iteration then (cascade.c, `icascade` 2).
    pub fn nonlinear_depend(&self) -> bool {
        !self.nonlinear_dependences().is_empty()
    }

    /// An iterating step takes its nonlinear MPCs apart from every other MPC: that they
    /// depend on each other is an error naming the DOF and the cards of the nonlinear MPCs.
    /// Only the knots and rotations of structural elements may, with each other and with
    /// linear MPCs.
    pub fn check_nonlinear_apart(&self) -> std::result::Result<(), String> {
        let of_expansion = |mpc: &NonlinearMpc| {
            matches!(
                mpc,
                NonlinearMpc::Knot(_) | NonlinearMpc::MeanRotation(Cloud::Section)
            )
        };
        let card_of: HashMap<usize, &str> = (self.nonlinear.iter())
            .filter(|(_, mpc)| !of_expansion(mpc))
            .map(|(index, mpc)| (*index, mpc.card()))
            .collect();
        for (index, term, other) in self.nonlinear_dependences() {
            if !card_of.contains_key(&index) && !card_of.contains_key(&other) {
                continue;
            }
            let dependent = self.list[index].dependent();
            let with_term = match card_of.get(&index) {
                Some(card) => format!("the nonlinear MPC of {card}"),
                None => "the MPC".to_string(),
            };
            let with_dependent = match card_of.get(&other) {
                Some(card) => format!("the nonlinear MPC of {card}"),
                None => "another MPC".to_string(),
            };
            return Err(format!(
                "node {} in direction {} is a term of {with_term} whose dependent DOF is \
                 node {} in direction {}, and the dependent DOF of {with_dependent}, so that \
                 they depend on each other, which is not supported in a deck with a \
                 nonlinear step",
                term.node, term.dof, dependent.node, dependent.dof
            ));
        }
        Ok(())
    }

    /// The MPCs of an iterating step whose solution so far is `displacements` (by node id),
    /// ccx nonlinmpc.f: every nonlinear MPC linearised there, with what it is violated by
    /// as its constant, so that the displacements that follow satisfy the linearised
    /// constraint. The linear MPCs are as they are.
    ///
    /// What a nonlinear MPC keeps from one linearisation to the next that is not in its
    /// terms (what it started the step with) goes on in the equations returned.
    ///
    /// A nonlinear MPC is linearised from what it is in `self`, so the MPCs of an iteration
    /// are made from those of the iteration before, for the increment that ends at `point`
    /// of the step. It may come back with another dependent
    /// DOF, which is none with a boundary condition in `step`; that it is the dependent DOF
    /// of another MPC already is an error, as in ccx (changedepterm.f).
    pub fn linearised_at(
        &self,
        model: &Model,
        displacements: &[[f64; 3]],
        step: &Step,
        point: StepPoint,
    ) -> Result<LinearisedMpcs> {
        let mut equations = self.clone();
        let mut discontinuous = false;
        let mut restructured = false;
        let dof_of = |equation: &Equation| (equation.dependent().node, equation.dependent().dof);
        for (slot, (index, mpc)) in self.nonlinear.iter().enumerate() {
            let index = *index;
            let mut mpc = mpc.clone();
            let taken = |node, dof| {
                equations.is_dependent(node, dof)
                    || step.prescribed_displacements.contains_key(&(node, dof))
            };
            let before = Before {
                terms: &equations.list[index].terms,
                taken: &taken,
                point,
            };
            let linearisation =
                (mpc.linearised(model, displacements, before)).map_err(Error::Model)?;
            discontinuous |= mpc.switched();
            restructured |= mpc.restructures();
            equations.nonlinear[slot].1 = mpc;
            equations.residuals[slot] = linearisation.residual;
            let equation = linearisation.equation(displacements);
            let (before, now) = (dof_of(&equations.list[index]), dof_of(&equation));
            if before != now {
                equations.dependents.remove(&before);
                if !equations.dependents.insert(now) {
                    return Err(Error::Model(format!(
                        "the dependent DOF of a nonlinear MPC cannot be changed from node {} in \
                         direction {} to node {} in direction {}, which is the dependent DOF of \
                         another MPC",
                        before.0, before.1, now.0, now.1
                    )));
                }
            }
            equations.list[index] = equation;
        }
        equations.linearised_from = (equations.list.iter())
            .map(|equation| value_at(equation, displacements))
            .collect();
        Ok(LinearisedMpcs {
            equations,
            discontinuous,
            restructured,
        })
    }

    /// The MPCs from `displacements` (by node id) on, where an iteration has put the
    /// displacements on the constraints: every MPC holds the changes from there, each
    /// nonlinear one with its residual taken up. ccx resultsini.c evaluates a nonlinear MPC
    /// for the changes since the last displacements (`vold`), and not since it was
    /// linearised. The two differ where linear and nonlinear MPCs depend on each other: a
    /// linear MPC holds the displacements, so putting them on the constraints leaves the
    /// nonlinear MPC violated as the cascaded constraints see it.
    pub fn held_from(&mut self, displacements: &[[f64; 3]]) {
        self.linearised_from = (self.list.iter())
            .map(|equation| value_at(equation, displacements))
            .collect();
        for &(index, _) in &self.nonlinear {
            self.list[index].constant = -self.linearised_from[index];
        }
    }

    /// Gives every nonlinear MPC the internal force at its dependent DOF (`internal`, by
    /// node id) after an iteration: ccx resultsforc.c keeps the force of each MPC, which
    /// decides whether a linked `*MPC` DIST is freed.
    pub fn keep_forces(&mut self, internal: &[[f64; 3]]) {
        for (index, mpc) in &mut self.nonlinear {
            let dependent = self.list[*index].dependent();
            let at_dependent = internal[dependent.node][dependent.dof - 1];
            mpc.keep_force(at_dependent, dependent.coefficient);
        }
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

/// The MPCs of an iterating step at some displacements ([`Equations::linearised_at`]).
pub struct LinearisedMpcs {
    pub equations: Equations,
    /// Whether an MPC changed what it constrains (ccx `idiscon`): the increment that starts
    /// here does not continue the one before.
    pub discontinuous: bool,
    /// Whether an MPC has ccx make the system anew (`icascade` 1), which puts the
    /// displacements on the constraints as they are linearised now.
    pub restructured: bool,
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
                         be applied: all global DOFs of the node are dependent DOFs of MPCs \
                         or have too small a coefficient"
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
            let pushed = set.equations.push(Equation::homogeneous(terms));
            pushed.map_err(Error::Model)?;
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
    // Per DOF, the equations before `index` that have it, or had it, as an independent term.
    let mut holders: HashMap<(NodeId, Dof), Vec<usize>> = HashMap::new();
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
        for earlier in holders.remove(&(d.node, d.dof)).unwrap_or_default() {
            if let Some(position) = equations[earlier]
                .independents()
                .iter()
                .position(|t| (t.node, t.dof) == (d.node, d.dof))
            {
                equations[earlier] =
                    substituted(&equations[earlier], position + 1, &equations[index]);
                // What it has gained are terms of `index`.
                for t in equations[index].independents() {
                    holders.entry((t.node, t.dof)).or_default().push(earlier);
                }
            }
        }
        for t in equations[index].independents() {
            holders.entry((t.node, t.dof)).or_default().push(index);
        }
    }
    Ok(equations)
}

/// Σ c·u of the terms of `equation` at `displacements` (by node id).
fn value_at(equation: &Equation, displacements: &[[f64; 3]]) -> f64 {
    let terms = equation.terms.iter();
    terms
        .map(|t| t.coefficient * displacements[t.node][t.dof - 1])
        .sum()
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
    merged(&Equation {
        terms,
        constant: equation.constant + factor * source.constant,
    })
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
    Equation {
        terms,
        constant: equation.constant,
    }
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

    #[test]
    fn an_equation_acts_once_a_later_one_activates_its_independent_dof() {
        let mut model = tetrahedron();
        model.nodes.extend([Some([0.0; 3]); 2]);
        // Nodes 5 and 6 are in no element; only the second equation links node 6 to one.
        let equations = equations(
            &model,
            &[
                &[term(5, 1, 1.0), term(6, 1, -2.0)],
                &[term(1, 1, 1.0), term(6, 1, -1.0)],
            ],
        );
        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();
        let solution = solution(&map);
        let driven = displacement(&map, 5, &solution)[0];
        assert_ne!(driven, 0.0);
        assert_close(driven, 2.0 * displacement(&map, 1, &solution)[0]);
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
            "node 1 in direction 1 is the dependent DOF of an MPC and also has a boundary \
             condition"
        );
    }

    #[test]
    fn two_equations_with_one_dependent_dof_are_rejected() {
        let model = tetrahedron();
        let mut equations = equations(&model, &[&[term(1, 1, 1.0), term(2, 1, -1.0)]]);

        assert_eq!(
            equations.add(&model, &[term(1, 1, 2.0), term(3, 1, -1.0)]),
            Err("DOF 1 of node 1 is already the dependent DOF of an MPC".into())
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

    /// u2 = u1 as the MPC of the deck, with node 1 as the dependent node. Linearised, it
    /// is violated by 0.5 and has node 2 as the dependent node.
    fn with_a_nonlinear_mpc(model: &Model) -> Equations {
        let mut equations = equations(model, &[]);
        let at_input = Equation::homogeneous(vec![term(1, 1, 1.0), term(2, 1, -1.0)]);
        let linearised = |_: &[[f64; 3]]| nonlinear::Linearisation {
            terms: vec![term(2, 1, -2.0), term(1, 1, 2.0)],
            residual: 0.5,
        };
        let pushed = equations.push_nonlinear(at_input, NonlinearMpc::Given(linearised));
        pushed.unwrap();
        equations
    }

    #[test]
    fn a_step_that_does_not_iterate_takes_a_nonlinear_mpc_as_it_is_at_the_input() {
        let model = tetrahedron();
        let equations = with_a_nonlinear_mpc(&model);

        let map = DofMap::new(&model, &equations, &Step::default()).unwrap();

        assert!(equations.has_nonlinear());
        let s = solution(&map);
        assert_close(map.displacement(1, 0, &s), map.displacement(2, 0, &s));
    }

    #[test]
    fn a_linearised_mpc_holds_for_the_changes_with_its_residual_as_inhomogeneous_term() {
        let model = tetrahedron();
        let equations = with_a_nonlinear_mpc(&model);
        let mut reached = vec![[0.0; 3]; model.nodes.len()];
        (reached[1][0], reached[2][0]) = (0.2, 0.1);

        let linearised = equations
            .linearised_at(&model, &reached, &Step::default(), StepPoint::END)
            .unwrap();

        assert_eq!(linearised.equations.residuals(), [0.5]);
        // 0.5 + 2·(u1 − 0.2) − 2·(u2 − 0.1) = 0.
        let map = DofMap::new(&model, &linearised.equations, &Step::default()).unwrap();
        let s = solution(&map);
        assert_close(
            map.displacement(2, 0, &s),
            map.displacement(1, 0, &s) + 0.15,
        );
    }

    #[test]
    fn a_linear_mpc_on_the_dependent_dof_of_a_linearised_one_holds_for_the_displacements() {
        let model = tetrahedron();
        let mut equations = with_a_nonlinear_mpc(&model);
        equations
            .add(&model, &[term(3, 1, 1.0), term(2, 1, -1.0)])
            .unwrap();
        let mut reached = vec![[0.0; 3]; model.nodes.len()];
        (reached[1][0], reached[2][0]) = (0.2, 0.1);

        let linearised = equations
            .linearised_at(&model, &reached, &Step::default(), StepPoint::END)
            .unwrap();

        // The nonlinear MPC holds for the changes: u2 = u1 + 0.15. ccx (resultsini.c) takes
        // the linear u3 = u2, with it substituted, for the displacements: 0.5 + 2·u1 − 2·u3 = 0.
        let map = DofMap::new(&model, &linearised.equations, &Step::default()).unwrap();
        let s = solution(&map);
        let u1 = map.displacement(1, 0, &s);
        assert_close(map.displacement(2, 0, &s), u1 + 0.15);
        assert_close(map.displacement(3, 0, &s), u1 + 0.25);
    }

    #[test]
    fn a_nonlinear_mpc_cascaded_with_a_linear_one_holds_the_changes_from_the_displacements_kept() {
        let model = tetrahedron();
        // The linear u3 = u4 − u2 with u4 held at 0, and a nonlinear MPC on u2 with a term
        // on u3: each has the dependent DOF of the other.
        let mut equations = equations(
            &model,
            &[&[term(3, 1, 1.0), term(2, 1, 1.0), term(4, 1, -1.0)]],
        );
        let at_input = Equation::homogeneous(vec![term(2, 1, 1.0), term(1, 1, -1.0)]);
        let linearised = |_: &[[f64; 3]]| nonlinear::Linearisation {
            terms: vec![term(2, 1, -2.0), term(1, 1, 2.0), term(3, 1, 1.0)],
            residual: 0.5,
        };
        let pushed = equations.push_nonlinear(at_input, NonlinearMpc::Given(linearised));
        pushed.unwrap();
        let mut step = Step::default();
        step.prescribed_displacements.insert((4, 1), 0.0);
        let mut reached = vec![[0.0; 3]; model.nodes.len()];
        (reached[1][0], reached[2][0]) = (0.2, 0.1);
        let mut equations = equations
            .linearised_at(&model, &reached, &step, StepPoint::END)
            .unwrap()
            .equations;
        let map = DofMap::new(&model, &equations, &step).unwrap();
        let mut kept = map.displacements(&map.free_values(&reached), model.nodes.len());
        // ccx keeps another value on a DOF that is not an unknown, as the mean over the
        // thickness on an original node (map3dto1d2d_v.f).
        let held = 0.03;
        kept[4][0] = held;

        equations.held_from(&kept);

        // ccx resultsini.c takes the changes since the displacements it keeps for the
        // nonlinear MPC, the linear one substituted for the changes too:
        // −2·Δu2 + 2·Δu1 + Δu3 = 0 with Δu3 = Δu4 − Δu2, where Δu4 = −0.03.
        let map = DofMap::new(&model, &equations, &step).unwrap();
        let s = solution(&map);
        let u1 = map.displacement(1, 0, &s);
        let changes = 2.0 * (u1 - kept[1][0]) - held;
        assert_close(map.displacement(2, 0, &s), kept[2][0] + changes / 3.0);
        // The linear MPC holds the displacements, with the nonlinear one there and its
        // residual: −2·u2 + 2·u1 + u3 + 0.5 = 0 with u3 = −u2.
        assert_close(map.displacement(3, 0, &s), -(2.0 * u1 + 0.5) / 3.0);
    }

    #[test]
    fn a_nonlinear_mpc_that_changes_its_dependent_dof_is_eliminated_for_the_new_one() {
        let model = tetrahedron();
        let equations = with_a_nonlinear_mpc(&model);
        let at_rest = vec![[0.0; 3]; model.nodes.len()];
        let before = DofMap::new(&model, &equations, &Step::default()).unwrap();

        let linearised = equations
            .linearised_at(&model, &at_rest, &Step::default(), StepPoint::END)
            .unwrap()
            .equations;

        assert!(linearised.is_dependent(2, 1) && !linearised.is_dependent(1, 1));
        let map = DofMap::new(&model, &linearised, &Step::default()).unwrap();
        assert!(!map.same_unknowns(&before));
        // Node 1 is an unknown now: its value is free, and node 2 follows it.
        let mut step = Step::default();
        step.prescribed_displacements.insert((1, 1), 3.0);
        let map = DofMap::new(&model, &linearised, &step).unwrap();
        assert_close(map.displacement(2, 0, &solution(&map)), 3.25);
    }

    #[test]
    fn a_nonlinear_mpc_cannot_take_the_dependent_dof_of_another_mpc() {
        let model = tetrahedron();
        let mut equations = equations(&model, &[&[term(2, 1, 1.0), term(3, 1, -1.0)]]);
        let at_input = Equation::homogeneous(vec![term(1, 1, 1.0), term(2, 1, -1.0)]);
        let linearised = |_: &[[f64; 3]]| nonlinear::Linearisation {
            terms: vec![term(2, 1, -1.0), term(1, 1, 1.0)],
            residual: 0.0,
        };
        let pushed = equations.push_nonlinear(at_input, NonlinearMpc::Given(linearised));
        pushed.unwrap();
        let at_rest = vec![[0.0; 3]; model.nodes.len()];

        let Err(error) =
            equations.linearised_at(&model, &at_rest, &Step::default(), StepPoint::END)
        else {
            panic!("expected an error");
        };

        let message = error.to_string();
        assert!(message.contains("node 1 in direction 1 to node 2 in direction 1"));
        assert!(
            message.contains("dependent DOF of another MPC"),
            "{message}"
        );
    }

    #[test]
    fn nonlinear_mpcs_that_other_mpcs_depend_on_are_named() {
        let model = tetrahedron();
        let mut apart = with_a_nonlinear_mpc(&model);
        apart
            .add(&model, &[term(3, 1, 1.0), term(4, 1, -1.0)])
            .unwrap();
        assert_eq!(apart.check_nonlinear_apart(), Ok(()));

        let mut joined = with_a_nonlinear_mpc(&model);
        joined
            .add(&model, &[term(3, 1, 1.0), term(1, 1, -1.0)])
            .unwrap();
        let message = joined.check_nonlinear_apart().unwrap_err();
        assert!(message.contains("node 1 in direction 1"), "{message}");

        let mut linear = equations(&model, &[&[term(1, 1, 1.0), term(2, 1, -1.0)]]);
        linear
            .add(&model, &[term(3, 1, 1.0), term(1, 1, -1.0)])
            .unwrap();
        assert_eq!(linear.check_nonlinear_apart(), Ok(()));
    }

    #[test]
    fn a_cascade_carries_the_constants_of_the_equations_it_substitutes() {
        // u1 = u2 + 1 and u2 = u3 + 2, so u1 = u3 + 3.
        let first = Equation {
            terms: vec![term(1, 1, 1.0), term(2, 1, -1.0)],
            constant: -1.0,
        };
        let second = Equation {
            terms: vec![term(2, 1, 2.0), term(3, 1, -2.0)],
            constant: -4.0,
        };

        let cascaded = cascade(&[first, second]).unwrap();

        assert_eq!(cascaded[0].terms, [term(1, 1, 1.0), term(3, 1, -1.0)]);
        assert_close(cascaded[0].constant, -3.0);
    }
}
