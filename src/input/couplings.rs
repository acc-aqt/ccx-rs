//! `*COUPLING` and the card that follows it, `*KINEMATIC` or `*DISTRIBUTING`.

use super::DeckReader;
use super::cards::{Card, DataLine};
use crate::constraints::{couple_kinematically, distribute_over_surface};
use crate::contact::surface_faces;
use crate::error::{Error, Result};
use crate::model::{Dof, KinematicCoupling, NodeId, Transform, TransformKind};

/// A `*COUPLING` card, kept until the card after it says what kind of coupling it is.
pub(super) struct CouplingCard {
    /// `CONSTRAINT NAME=`.
    name: String,
    /// `REF NODE=`.
    reference: NodeId,
    /// `SURFACE=`.
    surface: String,
    /// `ORIENTATION=`.
    orientation: Option<Transform>,
    /// The error for the card if it has `ORIENTATION=`, is followed by `*KINEMATIC` and the
    /// deck has a nonlinear step.
    oriented_in_nonlinear_step: Option<Error>,
}

/// The keywords of the cards that may follow `*COUPLING`. ccx reads them as lines of it.
const COUPLING_KINDS: [&str; 2] = ["*KINEMATIC", "*DISTRIBUTING"];

/// Checks, in file order, that a `*COUPLING` card is followed by the card that gives its
/// kind (ccx couplings.f).
#[derive(Default)]
pub(super) struct CouplingSequence {
    /// The error for the last card, if it was a `*COUPLING` card.
    open: Option<Error>,
}

impl CouplingSequence {
    pub(super) fn next(&mut self, card: &Card) -> Result<()> {
        if let Some(error) = self.open.take()
            && !COUPLING_KINDS.contains(&card.keyword.as_str())
        {
            return Err(error);
        }
        if card.keyword == "*COUPLING" {
            let message = "*COUPLING must be followed by *KINEMATIC or *DISTRIBUTING";
            self.open = Some(card.error(message));
        }
        Ok(())
    }

    pub(super) fn finish(self) -> Result<()> {
        self.open.map_or(Ok(()), Err)
    }
}

impl DeckReader {
    /// `*COUPLING, REF NODE=, SURFACE=, CONSTRAINT NAME=[, ORIENTATION=]` (ccx couplings.f).
    pub(super) fn read_coupling(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["REFNODE", "SURFACE", "CONSTRAINTNAME", "ORIENTATION"])?;
        card.expect_no_data()?;
        let name = card.required_param("CONSTRAINTNAME")?.to_string();
        let reference = self.coupling_reference_node(card)?;
        let surface = card.required_param("SURFACE")?;
        let model = &self.model;
        if !model.node_surfaces.contains_key(surface) && !model.surfaces.contains_key(surface) {
            return Err(card.error(format!("surface {surface} is not defined")));
        }
        let coupled = model.rotation_node(reference).is_some()
            || model.distributing_coupling(reference).is_some();
        if coupled {
            return Err(card.error(format!(
                "node {reference} is the reference node of two couplings, which is not supported"
            )));
        }
        let orientation = match card.param("ORIENTATION") {
            None => None,
            Some(name) => Some(self.coupling_orientation(card, name)?),
        };
        let oriented_in_nonlinear_step = orientation.is_some().then(|| {
            card.error(format!(
                "ORIENTATION= on the *COUPLING {name} with *KINEMATIC is not supported in a deck \
                 with a nonlinear step: its MPCs along the local directions depend on the \
                 nonlinear MPCs that make the surface follow the reference node"
            ))
        });
        self.coupling = Some(CouplingCard {
            name,
            reference,
            surface: surface.to_string(),
            orientation,
            oriented_in_nonlinear_step,
        });
        Ok(())
    }

    /// The local axes the orientation `name` gives a coupling (ccx keeps the points a and b
    /// of the card, for a rectangular system after its extra rotation: orientations.f).
    fn coupling_orientation(&self, card: &Card, name: &str) -> Result<Transform> {
        let model = &self.model;
        if let Some(system) = model
            .cylindrical_orientations
            .iter()
            .find(|o| o.name == name)
        {
            return Ok(Transform {
                kind: TransformKind::Cylindrical,
                a: system.a,
                b: system.b,
            });
        }
        let mut systems = model.orientations.iter().filter(|o| o.name == name);
        let system = systems.next();
        let system =
            system.ok_or_else(|| card.error(format!("orientation {name} is not defined")))?;
        if systems.next().is_some() {
            return Err(card.error(format!(
                "orientation {name} uses a *DISTRIBUTION, which is not supported for a *COUPLING"
            )));
        }
        Ok(Transform {
            kind: TransformKind::Rectangular,
            a: system.axes.map(|row| row[0]),
            b: system.axes.map(|row| row[1]),
        })
    }

    /// `REF NODE=` of a `*COUPLING` card: a node number, or else a node set of one node.
    fn coupling_reference_node(&self, card: &Card) -> Result<NodeId> {
        let value = card.required_param("REFNODE")?;
        let Ok(number) = value.parse::<i64>() else {
            let nodes = self.model.node_sets.get(value);
            let nodes = nodes.ok_or_else(|| {
                card.error(format!("REF NODE={value}: node set {value} is not defined"))
            })?;
            let [node] = nodes.as_slice() else {
                return Err(card.error(format!(
                    "REF NODE={value}: exactly one node is allowed in the node set, it has {}",
                    nodes.len()
                )));
            };
            return Ok(*node);
        };
        let node = NodeId::try_from(number).ok();
        let node = node.filter(|&node| self.model.node(node).is_some());
        node.ok_or_else(|| card.error(format!("REF NODE={value}: node {value} is not defined")))
    }

    /// `*KINEMATIC` after `*COUPLING`: each line `first DOF[, last DOF]` makes the surface
    /// follow the reference node in these DOFs. The MPCs are made here, from the initial
    /// geometry, which is what ccx solves with in a step that does not iterate.
    pub(super) fn read_kinematic(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let coupling = self.coupling.take();
        let coupling =
            coupling.ok_or_else(|| card.error("*KINEMATIC must follow a *COUPLING card"))?;
        if card.data.is_empty() {
            return Err(card.error("*KINEMATIC needs a data line: first DOF[, last DOF]"));
        }
        if let Some(error) = coupling.oriented_in_nonlinear_step {
            self.nonlinear_only.get_or_insert(error);
        }
        let dofs = card.data.iter().map(kinematic_dofs);
        let coupling = KinematicCoupling {
            name: coupling.name,
            reference: coupling.reference,
            rotation: coupling.reference,
            nodes: self.surface_nodes(&coupling.surface),
            dofs: dofs.collect::<Result<_>>()?,
            orientation: coupling.orientation,
            duplicates: Vec::new(),
        };
        let reference = coupling.reference;
        if coupling.nodes.contains(&reference) {
            return Err(card.error(format!(
                "the reference node {reference} is a node of the surface, which is not supported"
            )));
        }
        self.check_no_transform(card, coupling.nodes.iter().chain([&reference]))?;
        couple_kinematically(&mut self.model, &mut self.equations, coupling)
            .map_err(|message| card.error(message))?;
        let message = "*COUPLING with *KINEMATIC is not supported in a deck with a *CONTACT PAIR";
        self.without_contact.get_or_insert(card.error(message));
        Ok(())
    }

    /// `*DISTRIBUTING` after `*COUPLING`: a `*CLOAD` on the reference node becomes forces on
    /// the nodes of the surface. Each line `first DOF[, last DOF]` lists moments (DOFs 4 to
    /// 6) that are passed on; forces always are (ccx couplings.f).
    pub(super) fn read_distributing(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let coupling = self.coupling.take();
        let coupling =
            coupling.ok_or_else(|| card.error("*DISTRIBUTING must follow a *COUPLING card"))?;
        let CouplingCard {
            name,
            reference,
            surface,
            orientation,
            ..
        } = coupling;
        if self.model.node_surfaces.contains_key(&surface) {
            return Err(card.error(format!(
                "surface {surface} is a surface of nodes: *DISTRIBUTING needs one of element faces"
            )));
        }
        let mut coupling =
            distribute_over_surface(&self.model, name, reference, &surface, orientation);
        let nodes = coupling.shares.iter().map(|share| &share.node);
        self.check_no_transform(card, nodes.chain([&reference]))?;
        for data in &card.data {
            for dof in distributed_moments(data)? {
                coupling.moments[dof - 4] = true;
            }
        }
        self.model.distributing_couplings.push(coupling);
        Ok(())
    }

    /// ccx takes no `*TRANSFORM` on a node of a coupling.
    fn check_no_transform<'a>(
        &self,
        card: &Card,
        mut nodes: impl Iterator<Item = &'a NodeId>,
    ) -> Result<()> {
        match nodes.find(|node| self.model.node_transforms.contains_key(node)) {
            Some(node) => Err(card.error(format!(
                "node {node} of the coupling has a *TRANSFORM, which is not supported"
            ))),
            None => Ok(()),
        }
    }

    /// The nodes of a surface for a coupling, ascending and each once: of the surface of
    /// nodes of this name, or else of the surface of element faces (ccx couplings.f).
    fn surface_nodes(&self, surface: &str) -> Vec<NodeId> {
        let mut nodes = match self.model.node_surfaces.get(surface) {
            Some(nodes) => nodes.clone(),
            None => surface_faces(&self.model, surface)
                .into_iter()
                .flat_map(|face| face.nodes)
                .collect(),
        };
        nodes.sort_unstable();
        nodes.dedup();
        nodes
    }

    /// The forces on the nodes of a surface that stand for the load `value` on the DOF `dof`
    /// of `node` on a `*CLOAD` line, if `node` is the reference node of a distributing
    /// coupling that passes this DOF on (ccx cloads.f): nothing is left on the node itself.
    pub(super) fn distributed_load(
        &self,
        node: NodeId,
        dof: i64,
        value: f64,
    ) -> Option<Vec<((NodeId, Dof), f64)>> {
        let coupling = self.model.distributing_coupling(node)?;
        let passed_on = match dof {
            1..=3 => true,
            4..=6 => coupling.moments[dof as usize - 4],
            _ => false,
        };
        passed_on.then(|| coupling.nodal_forces(dof as Dof, value))
    }

    /// The node and its DOF 1 to 3 that stand for the DOF `dof` of `node` on a `*BOUNDARY`
    /// or `*CLOAD` line: the DOFs 4 to 6 of the reference node of a kinematic coupling are
    /// the DOFs 1 to 3 of its rotation node (ccx bounadd.f, forcadd.f).
    pub(super) fn translational_dof(
        &self,
        data: &DataLine,
        node: NodeId,
        dof: i64,
    ) -> Result<(NodeId, Dof)> {
        match dof {
            1..=3 => Ok((node, dof as Dof)),
            4..=6 => match self.model.rotation_node(node) {
                Some(rotation) => Ok((rotation, dof as Dof - 3)),
                None if self.model.distributing_coupling(node).is_some() => {
                    Err(data.error(format!(
                        "unsupported degree of freedom {dof} on node {node}, the reference node \
                         of a *COUPLING with *DISTRIBUTING: only a *CLOAD on a DOF listed under \
                         *DISTRIBUTING is passed on"
                    )))
                }
                None => Err(data.error(format!(
                    "unsupported degree of freedom {dof} on node {node}, which is not the \
                     reference node of a *COUPLING with *KINEMATIC"
                ))),
            },
            _ => Err(data.error(format!("unsupported degree of freedom {dof}"))),
        }
    }
}

/// The DOFs 4 to 6 in the range of a line of `*DISTRIBUTING`.
fn distributed_moments(data: &DataLine) -> Result<std::ops::RangeInclusive<Dof>> {
    let first = data.int(0)?;
    let last = if data.field(1).is_empty() {
        first
    } else {
        data.int(1)?
    };
    if data.fields.iter().skip(2).any(|field| !field.is_empty()) {
        return Err(data.error("*DISTRIBUTING: a line holds the first DOF and the last DOF only"));
    }
    if first < 1 || last > 6 {
        return Err(data.error(format!(
            "unsupported degree of freedom range {first}..{last} of *DISTRIBUTING: the DOFs \
             are 1 to 6"
        )));
    }
    if last < first {
        return Err(data.error(format!(
            "unsupported degree of freedom range {first}..{last} of *DISTRIBUTING: the last DOF \
             is below the first"
        )));
    }
    Ok(first.max(4) as Dof..=last as Dof)
}

/// The first and last DOF of a line of `*KINEMATIC`.
fn kinematic_dofs(data: &DataLine) -> Result<(Dof, Dof)> {
    let first = data.int(0)?;
    let last = if data.field(1).is_empty() {
        first
    } else {
        data.int(1)?
    };
    if data.fields.iter().skip(2).any(|field| !field.is_empty()) {
        return Err(data.error("*KINEMATIC: a line holds the first DOF and the last DOF only"));
    }
    if !(1..=3).contains(&first) || !(first..=3).contains(&last) {
        return Err(data.error(format!(
            "unsupported degree of freedom range {first}..{last} of *KINEMATIC: the DOFs are 1 to 3"
        )));
    }
    Ok((first as Dof, last as Dof))
}
