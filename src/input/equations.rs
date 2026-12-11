//! The constraint cards: `*BOUNDARY`, `*EQUATION`, `*TIE`, `*DISTRIBUTING COUPLING`,
//! `*RIGID BODY` and `*MPC`.

use super::cards::{Card, DataLine, parse_fortran_real};
use super::history::{Definitions, Op};
use super::steps::op_param;
use super::{DeckReader, positive_id};
use crate::constraints::{
    Equations, couple_mean_displacement, fix_mean_rotation, fix_to_rigid_body, keep_distance,
    keep_in_plane, keep_on_line, limit_distance,
};
use crate::elements::{COUPLING_ELEMENT_LABEL, Family};
use crate::error::Result;
use crate::model::{Dof, EquationTerm, MeanRotation, Model, NodeId, RigidBody, Tie};

impl DeckReader {
    pub(super) fn read_boundary(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["OP", "AMPLITUDE", "FIXED"])?;
        let op = op_param(card)?;
        let amplitude = self.amplitude_param(card)?;
        // ccx bounadd.f: FIXED takes the value from the displacement at the end of the
        // previous step (vold), ignoring any value on the data line.
        let fixed = card.params.iter().any(|p| p.name == "FIXED");
        if fixed && amplitude.is_some() {
            return Err(card.error("AMPLITUDE together with FIXED is not supported"));
        }
        let mut definitions = Vec::new();
        for data in &card.data {
            let nodes = self.target_nodes(data)?;
            let first = data.int(1)?;
            let last = if data.field(2).is_empty() {
                first
            } else {
                data.int(2)?
            };
            if !(1..=6).contains(&first) || !(first..=6).contains(&last) {
                return Err(data.error(format!(
                    "unsupported degree of freedom range {first}..{last}"
                )));
            }
            let value = if fixed { 0.0 } else { data.real(3)? };
            for node in nodes {
                for dof in first..=last {
                    let key = self.loaded_dof(data, node, dof)?;
                    if fixed && key.1 > 3 {
                        return Err(data.error("FIXED cannot be used for rotations"));
                    }
                    definitions.push((key, value));
                }
            }
        }
        if op == Op::New {
            // ccx removes the SPCs of the angles too, but goes on setting those of shells at
            // their places in its list (gen3dboun.f), whatever they are by then.
            let shell = |node: &NodeId| self.rotating_nodes.get(node) == Some(&Family::Shell);
            if let Some(node) = self.history.removable_rotations().find(shell) {
                return Err(card.error(format!(
                    "OP=NEW after a step with a rotation of a shell, at node {node}, is not \
                     supported"
                )));
            }
        }
        let definitions = Definitions::Boundaries {
            values: definitions,
            fixed,
        };
        self.history
            .apply(op, amplitude, definitions)
            .map_err(|message| card.error(message))
    }

    /// `*TIE, NAME=[, POSITION TOLERANCE=][, ADJUST=NO]` with one line `slave surface, master
    /// surface` (ccx ties.f). The MPCs are made once the deck is read.
    pub(super) fn read_tie(&mut self, card: &Card) -> Result<()> {
        if card.params.iter().any(|p| p.name == "CYCLICSYMMETRY") {
            return Err(card.error("unsupported *TIE, CYCLIC SYMMETRY (epic K, issue #64)"));
        }
        card.check_params(&["NAME", "POSITIONTOLERANCE", "ADJUST"])?;
        self.check_no_structural_elements(card, "*TIE")?;
        let name = card.required_param("NAME")?.to_string();
        let adjust = match card.param("ADJUST") {
            None => true,
            Some("NO") => false,
            Some(value) => return Err(card.error(format!("unsupported *TIE ADJUST={value}"))),
        };
        let position_tolerance = match card.param("POSITIONTOLERANCE") {
            None => None,
            Some(value) => Some(parse_fortran_real(value).ok_or_else(|| {
                card.error(format!("POSITION TOLERANCE={value} is not a number"))
            })?),
        };
        let [data] = card.data.as_slice() else {
            return Err(card.error("*TIE needs one data line: slave surface, master surface"));
        };
        let (slave, master) = (data.field(0), data.field(1));
        let faces = &self.model.surfaces;
        let nodes = &self.model.node_surfaces;
        if !faces.contains_key(slave) && !nodes.contains_key(slave) {
            return Err(data.error(format!("surface {slave} is not defined")));
        }
        if !faces.contains_key(master) {
            let message = if nodes.contains_key(master) {
                format!("master surface {master} is not a surface of element faces")
            } else {
                format!("surface {master} is not defined")
            };
            return Err(data.error(message));
        }
        self.model.ties.push(Tie {
            name,
            slave: slave.to_string(),
            master: master.to_string(),
            adjust,
            position_tolerance,
        });
        Ok(())
    }

    /// `*DISTRIBUTING COUPLING, ELSET=` with lines `node or node set, weight` (ccx
    /// distributingcouplings.f). The element set holds the one `DCOUP3D` element whose node
    /// is the reference node.
    pub(super) fn read_distributing_coupling(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET"])?;
        let set = card.required_param("ELSET")?;
        let elements = &self.model.element_sets;
        let elements = elements
            .get(set)
            .ok_or_else(|| card.error(format!("element set {set} is not defined")))?;
        let [element] = elements.as_slice() else {
            return Err(card.error(format!(
                "element set {set} must hold one element, the {COUPLING_ELEMENT_LABEL} element \
                 of the reference node"
            )));
        };
        let reference = *self.model.coupling_elements.get(element).ok_or_else(|| {
            card.error(format!(
                "element {element} is not a {COUPLING_ELEMENT_LABEL} element"
            ))
        })?;
        let mut nodes = Vec::new();
        for data in &card.data {
            if data.fields.len() != 2 || data.field(1).is_empty() {
                return Err(data.error("expected a node or node set and its weight"));
            }
            let weight = data.real(1)?;
            for node in self.target_nodes(data)? {
                if self.model.node(node).is_none() {
                    return Err(data.error(format!("node {node} is not defined")));
                }
                nodes.push((node, weight));
            }
        }
        couple_mean_displacement(&mut self.equations, &nodes, reference)
            .map_err(|message| card.error(message))
    }

    /// `*RIGID BODY, NSET=, REF NODE=, ROT NODE=` (ccx rigidbodys.f). Its MPCs are made here,
    /// from the initial geometry, which is what ccx solves with in a step that does not
    /// iterate.
    pub(super) fn read_rigid_body(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NSET", "REFNODE", "ROTNODE"])?;
        self.check_no_structural_elements(card, "*RIGID BODY")?;
        card.expect_no_data()?;
        let set = card.required_param("NSET")?;
        let nodes = self.model.node_sets.get(set);
        let nodes = nodes.ok_or_else(|| card.error(format!("node set {set} is not defined")))?;
        let body = RigidBody {
            nodes: nodes.clone(),
            reference: self.reference_node(card, "REFNODE", "REF NODE")?,
            rotation: self.reference_node(card, "ROTNODE", "ROT NODE")?,
        };
        if body.reference == body.rotation {
            let node = body.reference;
            return Err(card.error(format!(
                "node {node} is both the REF NODE and the ROT NODE, which is not supported"
            )));
        }
        for &node in body.nodes.iter().chain(&[body.reference, body.rotation]) {
            self.check_constraint_node(node, "the rigid body")
                .map_err(|message| card.error(message))?;
        }
        fix_to_rigid_body(&self.model, &mut self.equations, &body)
            .map_err(|message| card.error(message))?;
        self.reject_with_contact(card, "*RIGID BODY");
        Ok(())
    }

    /// The node the parameter `name` of the card gives (`label` is its name with the
    /// blank).
    pub(super) fn reference_node(&self, card: &Card, name: &str, label: &str) -> Result<NodeId> {
        let value = card.required_param(name)?;
        let node = value.parse::<NodeId>().ok().filter(|&node| node > 0);
        let node = node
            .ok_or_else(|| card.error(format!("{label}={value} is not a positive node number")))?;
        if self.model.node(node).is_none() {
            return Err(card.error(format!("{label}={node}: node {node} is not defined")));
        }
        Ok(node)
    }

    /// `*MPC` (ccx mpcs.f): the first field of the first line is the type, the fields after
    /// it, over any number of lines, are its nodes. What they mean depends on the type.
    pub(super) fn read_mpc(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        self.check_no_structural_elements(card, "*MPC")?;
        let Some(first) = card.data.first() else {
            return Err(card.error("*MPC needs a data line: its type and its nodes"));
        };
        let fields = card.data.iter().enumerate().flat_map(|(line, data)| {
            let skipped = usize::from(line == 0);
            (skipped..data.fields.len()).map(move |index| (data, index))
        });
        let fields: Vec<_> = fields.collect();
        match first.field(0) {
            "MEANROT" => self.read_mean_rotation(card, &fields),
            "BEAM" => self.read_geometric_mpc(card, &fields, "BEAM", keep_distance),
            "STRAIGHT" => self.read_geometric_mpc(card, &fields, "STRAIGHT", keep_on_line),
            "PLANE" => self.read_geometric_mpc(card, &fields, "PLANE", keep_in_plane),
            "DIST" => self.read_distance_mpc(card, &fields),
            kind => Err(first.error(format!("unsupported *MPC type {kind}"))),
        }
    }

    /// `DIST, a,a,a, b,b,b, c` (ccx usermpc.f): the two nodes, each three times, and the
    /// node whose first coordinate is the distance they may come apart to. The card makes
    /// every step of the deck iterate with NLGEOM.
    fn read_distance_mpc(&mut self, card: &Card, fields: &[(&DataLine, usize)]) -> Result<()> {
        let mut nodes = Vec::with_capacity(fields.len());
        for &(data, index) in fields {
            let field = data.field(index);
            if field.is_empty() {
                continue;
            }
            if field.parse::<i64>().is_err() {
                return Err(data.error(format!("*MPC DIST takes node numbers, got {field}")));
            }
            let node = positive_id(data, index)?;
            self.check_constraint_node(node, "the *MPC")
                .map_err(|message| data.error(message))?;
            nodes.push(node);
        }
        let &[a, a2, a3, b, b2, b3, limit] = nodes.as_slice() else {
            return Err(card.error(dist_needs(&nodes)));
        };
        if [a2, a3] != [a, a] || [b2, b3] != [b, b] {
            return Err(card.error(dist_needs(&nodes)));
        }
        limit_distance(&self.model, &mut self.equations, [a, b, limit])
            .map_err(|message| card.error(message))?;
        self.history.nonlinear_mpc();
        self.reject_with_contact(card, "*MPC DIST");
        Ok(())
    }

    /// `BEAM`, `STRAIGHT` or `PLANE` and its nodes (ccx mpcs.f): each field is a node or a
    /// node set, whose nodes ccx takes in the order of its card. `keep` makes the MPCs of the
    /// type. The card makes every step of the deck iterate with NLGEOM.
    fn read_geometric_mpc(
        &mut self,
        card: &Card,
        fields: &[(&DataLine, usize)],
        kind: &str,
        keep: fn(&Model, &mut Equations, &[NodeId]) -> std::result::Result<(), String>,
    ) -> Result<()> {
        let mut nodes = Vec::with_capacity(fields.len());
        for &(data, index) in fields {
            let field = data.field(index);
            if field.is_empty() {
                continue;
            }
            let of_field = match field.parse::<NodeId>() {
                Ok(_) => vec![positive_id(data, index)?],
                Err(_) => {
                    let set = self.model.node_sets.get(field);
                    set.ok_or_else(|| data.error(format!("node set {field} is not defined")))?
                        .clone()
                }
            };
            for node in of_field {
                self.check_constraint_node(node, "the *MPC")
                    .map_err(|message| data.error(message))?;
                nodes.push(node);
            }
        }
        keep(&self.model, &mut self.equations, &nodes).map_err(|message| card.error(message))?;
        self.history.nonlinear_mpc();
        self.reject_with_contact(card, &format!("*MPC {kind}"));
        Ok(())
    }

    /// `MEANROT, n1,n1,n1, n2,n2,n2, ..., axis node` (ccx usermpc.f): each node stands three
    /// times, once per direction, and the last node gives the axis and holds the angle. The
    /// MPC is made here from the initial geometry, which is what ccx solves with in a step
    /// that does not iterate.
    fn read_mean_rotation(&mut self, card: &Card, fields: &[(&DataLine, usize)]) -> Result<()> {
        let mut nodes = Vec::with_capacity(fields.len());
        for &(data, index) in fields {
            let node = positive_id(data, index)?;
            self.check_constraint_node(node, "the mean rotation")
                .map_err(|message| data.error(message))?;
            nodes.push(node);
        }
        let Some((&axis_node, triples)) = nodes.split_last().filter(|(_, n)| n.len() % 3 == 0)
        else {
            return Err(card.error(format!(
                "*MPC MEANROT needs each node three times and then the axis node, got {} nodes",
                nodes.len()
            )));
        };
        let mut rotation = MeanRotation {
            nodes: Vec::with_capacity(triples.len() / 3),
            axis_node,
        };
        for triple in triples.chunks(3) {
            let node = triple[0];
            if triple.iter().any(|&other| other != node) {
                return Err(card.error(format!(
                    "*MPC MEANROT needs each node three times in a row, got {}, {}, {}",
                    triple[0], triple[1], triple[2]
                )));
            }
            if node == axis_node || rotation.nodes.contains(&node) {
                return Err(card.error(format!("node {node} is listed twice in the mean rotation")));
            }
            rotation.nodes.push(node);
        }
        if rotation.nodes.is_empty() {
            return Err(card.error("*MPC MEANROT has no nodes besides the axis node"));
        }
        let prescribed = |node, dof| self.history.has_boundary(node, dof);
        fix_mean_rotation(&self.model, &mut self.equations, &rotation, prescribed)
            .map_err(|message| card.error(message))?;
        self.reject_with_contact(card, "*MPC MEANROT");
        Ok(())
    }

    /// Line 1: number of terms; then (node, dof, coefficient) triples, any number per line,
    /// until all terms are read. The first term is the dependent DOF.
    pub(super) fn read_equation(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let mut lines = card.data.iter();
        while let Some(header) = lines.next() {
            let count = header.int(0)?;
            if count < 1 || header.fields.len() > 1 {
                return Err(header.error(format!(
                    "the first line of an equation must hold only its number of terms (>= 1), got {}",
                    header.fields.join(",")
                )));
            }
            let count = count as usize;
            let mut terms = Vec::with_capacity(count);
            // ccx equations.f: a node set in place of the first node repeats the equation for
            // every node of the set (other terms unchanged).
            let mut set_nodes = None;
            while terms.len() < count {
                let data = lines.next().ok_or_else(|| {
                    header.error(format!(
                        "equation is incomplete: {count} terms announced, {} given",
                        terms.len()
                    ))
                })?;
                if data.fields.len() % 3 != 0 || terms.len() + data.fields.len() / 3 > count {
                    return Err(data.error(format!(
                        "expected (node, dof, coefficient) triples completing {count} terms"
                    )));
                }
                for triple in 0..data.fields.len() / 3 {
                    let first = 3 * triple;
                    let node = if terms.is_empty() && data.field(first).parse::<i64>().is_err() {
                        let nodes = self.equation_set_nodes(data, first)?;
                        let node = nodes[0];
                        set_nodes = Some(nodes);
                        node
                    } else {
                        self.equation_node(data, first)?
                    };
                    terms.push(equation_term(data, first, node)?);
                }
            }
            for node in set_nodes.unwrap_or_else(|| vec![terms[0].node]) {
                terms[0].node = node;
                let mut along_z = terms.iter().filter(|term| term.dof == 3);
                let no_rotations = |node| {
                    let mut elements = self.model.structural_elements.values();
                    elements.any(|e| {
                        !matches!(e.spec.family, Family::Shell | Family::Beam)
                            && e.nodes.contains(&node)
                    })
                };
                if let Some(term) = along_z.find(|term| no_rotations(term.node)) {
                    return Err(header.error(format!(
                        "an *EQUATION with DOF 3 of node {} of a structural element other than \
                         a shell or beam is not supported",
                        term.node
                    )));
                }
                self.equations
                    .add(&self.model, &terms)
                    .map_err(|message| header.error(message))?;
            }
        }
        Ok(())
    }

    /// Checks a node of a constraint card, `owner` being what it is a node of: it is defined
    /// and has no `*TRANSFORM`, which ccx takes on none of them. The error is the message
    /// for the card or its line.
    pub(super) fn check_constraint_node(
        &self,
        node: NodeId,
        owner: &str,
    ) -> std::result::Result<(), String> {
        if self.model.node(node).is_none() {
            return Err(format!("node {node} is not defined"));
        }
        if self.model.node_transforms.contains_key(&node) {
            return Err(format!(
                "node {node} of {owner} has a *TRANSFORM, which is not supported"
            ));
        }
        Ok(())
    }

    /// Fails on `card`, named `name`, in a deck with structural elements.
    pub(super) fn check_no_structural_elements(&self, card: &Card, name: &str) -> Result<()> {
        if self.model.structural_elements.is_empty() {
            return Ok(());
        }
        Err(card.error(format!(
            "{name} in a deck with structural elements is not supported"
        )))
    }

    /// Makes `what`, the card `card` with its nonlinear MPCs, an error in a deck with a
    /// contact pair: ccx makes all MPCs anew in every iteration there.
    pub(super) fn reject_with_contact(&mut self, card: &Card, what: &str) {
        let message = format!("{what} is not supported in a deck with a *CONTACT PAIR");
        self.without_contact.get_or_insert(card.error(message));
    }

    fn equation_node(&self, data: &DataLine, first: usize) -> Result<NodeId> {
        let node = positive_id(data, first)?;
        if self.model.node(node).is_none() {
            return Err(data.error(format!("equation references undefined node {node}")));
        }
        Ok(node)
    }

    fn equation_set_nodes(&self, data: &DataLine, first: usize) -> Result<Vec<NodeId>> {
        let name = data.field(first);
        let nodes = self
            .model
            .node_sets
            .get(name)
            .ok_or_else(|| data.error(format!("node set {name} is not defined")))?;
        if let Some(&node) = nodes.iter().find(|&&n| self.model.node(n).is_none()) {
            return Err(data.error(format!("equation references undefined node {node}")));
        }
        Ok(nodes.clone())
    }
}

fn dist_needs(nodes: &[NodeId]) -> String {
    let given: Vec<String> = nodes.iter().map(|node| node.to_string()).collect();
    format!(
        "*MPC DIST needs the first node three times, the second node three times and the node \
         with the distance, got {}",
        given.join(", ")
    )
}

/// One `node, dof, coefficient` triple of an `*EQUATION` line, starting at field `first`.
fn equation_term(data: &DataLine, first: usize, node: NodeId) -> Result<EquationTerm> {
    let dof = data.int(first + 1)?;
    if !(1..=3).contains(&dof) {
        return Err(data.error(format!("unsupported degree of freedom {dof} in *EQUATION")));
    }
    Ok(EquationTerm {
        node,
        dof: dof as Dof,
        coefficient: data.real(first + 2)?,
    })
}
