//! The material cards: `*MATERIAL`, `*CREEP`, `*DEFORMATION PLASTICITY`, `*ELASTIC`, `*USER MATERIAL`, `*DENSITY`, `*DISTRIBUTION`,
//! `*ORIENTATION` and `*SOLID SECTION`, and `*TRANSFORM`, which reads the same rectangular axes.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::cards::{Card, DataLine, parse_fortran_real};
use super::sets::DEFAULT_THICKNESS;
use super::{DeckReader, Distribution, positive_id};
use crate::elements::{Family, SectionPoints};
use crate::error::{Error, Result};
use crate::material::{self, Axes, normalized};
use crate::model::{
    AnisotropicConstants, BeamSection, BeamShape, CompositeLayer, Creep, CylindricalOrientation,
    Elastic, ElementId, ElementType, HardeningPoint, IsotropicElastic, LawDefinition, Material,
    Model, Norton, Orientation, OrthotropicPlastic, Plastic, Procedure, RambergOsgood,
    ShellOrientation, Step, Transform, TransformKind, UserMaterial,
};

/// A direction that is shorter is none (beamsections.f).
const SMALLEST_DIRECTION: f64 = 1e-10;

impl DeckReader {
    /// `*TRANSFORM, NSET=, TYPE=R|C` with one line `a1,a2,a3,b1,b2,b3` (ccx transforms.f).
    pub(super) fn read_transform(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NSET", "TYPE"])?;
        let set = card.required_param("NSET")?;
        let kind = match card.param("TYPE") {
            None => TransformKind::Rectangular,
            Some(t) if t.starts_with('R') => TransformKind::Rectangular,
            Some(t) if t.starts_with('C') => TransformKind::Cylindrical,
            Some(other) => return Err(card.error(format!("unsupported *TRANSFORM TYPE={other}"))),
        };
        let [data] = card.data.as_slice() else {
            return Err(card.error("*TRANSFORM needs exactly one data line a1,a2,a3,b1,b2,b3"));
        };
        let a = [data.real(0)?, data.real(1)?, data.real(2)?];
        let b = [data.real(3)?, data.real(4)?, data.real(5)?];
        match kind {
            TransformKind::Rectangular if material::rectangular_axes(a, b).is_none() => {
                return Err(
                    data.error("transform vectors a and b must be non-zero and not parallel")
                );
            }
            TransformKind::Cylindrical if a == b => {
                return Err(
                    data.error("the two axis points of a cylindrical transform must differ")
                );
            }
            _ => {}
        }
        let nodes = self
            .model
            .node_sets
            .get(set)
            .ok_or_else(|| card.error(format!("node set {set} is not defined")))?;
        let index = self.model.transforms.len();
        for &node in nodes {
            if self.model.is_original_node(node) {
                return Err(card.error(format!(
                    "a *TRANSFORM on node {node} of a structural element is not supported"
                )));
            }
            self.model.node_transforms.insert(node, index);
        }
        self.model.transforms.push(Transform { kind, a, b });
        Ok(())
    }

    pub(super) fn read_material(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME"])?;
        card.expect_no_data()?;
        let name = card.required_param("NAME")?.to_string();
        if self.model.materials.iter().any(|m| m.name == name) {
            return Err(card.error(format!("material {name} is defined twice")));
        }
        self.model.materials.push(Material::new(name));
        Ok(())
    }

    /// `*USER MATERIAL, CONSTANTS=n` (ccx usermaterials.f): the constants eight to a line. The
    /// start of the material's name selects one of ccx's built-in laws; a name that selects
    /// none is an error, as no user code is loaded. The card makes every step nonlinear and
    /// resets NLGEOM, as in ccx. Without a data line the card takes the law the material had
    /// and gives none: a following `*ELASTIC` is then the law (ccx elastics.f overwrites the
    /// material kind), and without one the material has no law.
    pub(super) fn read_user_material(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["CONSTANTS"])?;
        let count = card.required_param("CONSTANTS")?;
        let count: usize = count
            .parse()
            .map_err(|_| card.error(format!("CONSTANTS={count} is not a nonnegative integer")))?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*USER MATERIAL outside *MATERIAL"))?;
        material.replace_law(None);
        self.history.nonlinear_material(Some(false));
        if card.data.is_empty() {
            return Ok(());
        }
        let constants = read_user_constants(card, count)?;
        material::user::law(&material.name, &constants).map_err(|message| card.error(message))?;
        material.law = Some(LawDefinition::User(UserMaterial { constants }));
        material::check_depvar(material).map_err(|message| card.error(message))
    }

    /// `*DEPVAR` (ccx depvars.f): one line with the number of state variables per integration
    /// point. ccx takes the largest value of the deck for every point; ccx-rs also checks it
    /// against the law of the card's own user material.
    pub(super) fn read_depvar(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*DEPVAR outside *MATERIAL"))?;
        let [data] = card.data.as_slice() else {
            return Err(card.error("*DEPVAR needs one data line: the number of state variables"));
        };
        let text = data.field(0);
        let count: usize = text
            .parse()
            .map_err(|_| data.error(format!("*DEPVAR {text} is not a nonnegative integer")))?;
        material.depvar = Some(count.max(material.depvar.unwrap_or(0)));
        material::check_depvar(material).map_err(|message| card.error(message))
    }

    /// `*DEFORMATION PLASTICITY` (ccx deformationplasticitys.f): one line
    /// `E, nu, sigma0, n, alpha[, T]`. The card makes every step nonlinear and switches
    /// NLGEOM on, as in ccx.
    pub(super) fn read_deformation_plasticity(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*DEFORMATION PLASTICITY outside *MATERIAL"))?;
        let [data] = card.data.as_slice() else {
            return Err(card.error(
                "*DEFORMATION PLASTICITY needs exactly one data line (temperature tables are \
                 unsupported)",
            ));
        };
        let constants = RambergOsgood {
            youngs_modulus: data.real(0)?,
            poissons_ratio: data.real(1)?,
            yield_stress: data.real(2)?,
            exponent: data.real(3)?,
            yield_offset: data.real(4)?,
        };
        let RambergOsgood {
            youngs_modulus: e,
            poissons_ratio: nu,
            yield_stress,
            exponent,
            yield_offset,
        } = constants;
        if e <= 0.0 || nu >= 0.5 || nu <= -1.0 {
            return Err(data.error("invalid elastic constants (need E > 0, -1 < nu < 0.5)"));
        }
        if yield_stress <= 0.0 || exponent < 1.0 || yield_offset <= 0.0 {
            return Err(data.error(
                "invalid Ramberg-Osgood constants (need yield stress > 0, exponent >= 1, \
                 yield offset > 0)",
            ));
        }
        material.replace_law(Some(LawDefinition::DeformationPlasticity(constants)));
        self.history.nonlinear_material(Some(true));
        Ok(())
    }

    pub(super) fn read_elastic(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["TYPE"])?;
        let elastic = match card.param("TYPE") {
            None => read_isotropic(card)?,
            Some(kind) if kind.starts_with("ISO") => read_isotropic(card)?,
            // elastics.f compares fixed-length prefixes of the value.
            Some(kind) if kind.starts_with("ORTHO") => {
                Elastic::Orthotropic(read_nine_constants(card)?)
            }
            Some(kind) if kind.starts_with("ENGINEERINGCONSTANTS") => {
                Elastic::Orthotropic(material::engineering_constants(read_nine_constants(card)?))
            }
            Some(kind) if kind.starts_with("ANISO") => {
                Elastic::Anisotropic(read_anisotropic_constants(card)?)
            }
            Some(kind) => return Err(card.error(format!("unsupported *ELASTIC TYPE={kind}"))),
        };
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*ELASTIC outside *MATERIAL"))?;
        material.replace_law(Some(LawDefinition::Elastic(elastic)));
        Ok(())
    }

    /// `*PLASTIC` (ccx plastics.f) on the isotropic or orthotropic `*ELASTIC` of the material:
    /// lines `yield stress, equivalent plastic strain[, temperature]` at one temperature. They
    /// are the isotropic hardening curve, or with `HARDENING=KINEMATIC` or `COMBINED` (which
    /// ccx does not tell apart) the kinematic one. The card makes every step nonlinear.
    pub(super) fn read_plastic(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["HARDENING"])?;
        let kinematic = match card.param("HARDENING") {
            None | Some("ISOTROPIC") => false,
            Some("KINEMATIC" | "COMBINED") => true,
            Some(hardening) => {
                return Err(card.error(format!("unsupported *PLASTIC HARDENING={hardening}")));
            }
        };
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*PLASTIC outside *MATERIAL"))?;
        let law = match material.law {
            Some(LawDefinition::Elastic(Elastic::Isotropic(elastic))) => {
                let (isotropic, kinematic) = read_hardening(card, kinematic)?;
                LawDefinition::Plastic(Plastic {
                    elastic,
                    isotropic,
                    kinematic,
                })
            }
            Some(LawDefinition::Elastic(Elastic::Orthotropic(elastic))) => {
                let (isotropic, kinematic) = read_hardening(card, kinematic)?;
                LawDefinition::OrthotropicPlastic(OrthotropicPlastic {
                    elastic,
                    isotropic,
                    kinematic,
                    creep: None,
                })
            }
            Some(LawDefinition::Elastic(Elastic::Anisotropic(_))) => {
                return Err(card.error("*PLASTIC on *ELASTIC, TYPE=ANISO is not supported"));
            }
            _ => return Err(card.error("*PLASTIC must follow the *ELASTIC of its material")),
        };
        material.law = Some(law);
        self.history.nonlinear_material(None);
        Ok(())
    }

    /// `*CYCLIC HARDENING` (ccx cyclichardenings.f): the isotropic hardening curve of a
    /// material whose `*PLASTIC` gave the kinematic one, which makes its hardening combined.
    /// As in ccx that is `HARDENING=KINEMATIC` as well as `COMBINED`.
    pub(super) fn read_cyclic_hardening(&mut self, card: &Card) -> Result<()> {
        const MISPLACED: &str =
            "*CYCLIC HARDENING must follow the *PLASTIC, HARDENING=COMBINED of its material";
        card.check_params(&[])?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*CYCLIC HARDENING outside *MATERIAL"))?;
        let isotropic = match &mut material.law {
            Some(LawDefinition::Plastic(plastic)) => &mut plastic.isotropic,
            Some(LawDefinition::OrthotropicPlastic(plastic)) => &mut plastic.isotropic,
            _ => return Err(card.error(MISPLACED)),
        };
        if !isotropic.is_empty() {
            return Err(card.error(MISPLACED));
        }
        *isotropic = read_hardening_curve(card, "*CYCLIC HARDENING")?;
        Ok(())
    }

    /// `*CREEP` (ccx creeps.f) with the Norton law on the isotropic or orthotropic `*ELASTIC`
    /// of the material, after its `*PLASTIC` if it has one: one line `A, n, m[, temperature]`.
    /// Without `*PLASTIC` the material gets ccx's yield stress of zero. The card makes every
    /// step nonlinear.
    pub(super) fn read_creep(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["LAW"])?;
        if let Some(law) = card.param("LAW")
            && law != "NORTON"
        {
            return Err(card.error(format!("unsupported *CREEP LAW={law}")));
        }
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*CREEP outside *MATERIAL"))?;
        let no_yield_stress = || {
            [0.0, 10e10]
                .map(|strain| HardeningPoint {
                    strain,
                    stress: 0.0,
                })
                .to_vec()
        };
        let law = match &material.law {
            Some(LawDefinition::Plastic(plastic)) => LawDefinition::Creep(Creep {
                plastic: plastic.clone(),
                norton: read_norton(card)?,
            }),
            Some(LawDefinition::OrthotropicPlastic(plastic)) if plastic.creep.is_none() => {
                LawDefinition::OrthotropicPlastic(OrthotropicPlastic {
                    creep: Some(read_norton(card)?),
                    ..plastic.clone()
                })
            }
            Some(LawDefinition::Elastic(Elastic::Isotropic(elastic))) => {
                LawDefinition::Creep(Creep {
                    plastic: Plastic {
                        elastic: *elastic,
                        isotropic: no_yield_stress(),
                        kinematic: Vec::new(),
                    },
                    norton: read_norton(card)?,
                })
            }
            Some(LawDefinition::Elastic(Elastic::Orthotropic(elastic))) => {
                LawDefinition::OrthotropicPlastic(OrthotropicPlastic {
                    elastic: *elastic,
                    isotropic: no_yield_stress(),
                    kinematic: Vec::new(),
                    creep: Some(read_norton(card)?),
                })
            }
            Some(LawDefinition::Elastic(Elastic::Anisotropic(_))) => {
                return Err(card.error("*CREEP on *ELASTIC, TYPE=ANISO is not supported"));
            }
            _ => {
                return Err(card.error(
                    "*CREEP must follow the *ELASTIC, or the *ELASTIC and *PLASTIC, of its \
                     material",
                ));
            }
        };
        material.law = Some(law);
        self.history.nonlinear_material(None);
        Ok(())
    }

    pub(super) fn read_density(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        let material = self
            .model
            .materials
            .last_mut()
            .ok_or_else(|| card.error("*DENSITY outside *MATERIAL"))?;
        let [data] = card.data.as_slice() else {
            return Err(card.error(
                "*DENSITY needs exactly one data line (temperature tables are unsupported)",
            ));
        };
        if !data.field(1).is_empty() {
            return Err(data.error("temperature-dependent density is not supported"));
        }
        material.density = Some(data.real(0)?);
        Ok(())
    }

    /// `*DISTRIBUTION, NAME=`: lines `element or element set, a, b` (ccx distributions.f);
    /// the first line, with an empty element field, is the default. A later line overrides an
    /// earlier one for the elements it lists.
    pub(super) fn read_distribution(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME"])?;
        let name = card.required_param("NAME")?.to_string();
        if self.distributions.iter().any(|d| d.name == name) {
            return Err(card.error(format!("distribution {name} is defined twice")));
        }
        if card.data.is_empty() {
            return Err(card.error("*DISTRIBUTION needs at least one data line"));
        }
        let index = self.distributions.len();
        let mut entries = Vec::with_capacity(card.data.len());
        for data in &card.data {
            for element in self.distribution_elements(data)? {
                self.distributed_elements
                    .insert(element, (index, entries.len()));
            }
            entries.push(rectangular_axes_from(data, 1)?);
        }
        self.distributions.push(Distribution {
            name,
            entries,
            first_orientation: None,
        });
        Ok(())
    }

    /// Element indices of a distribution line: none for an empty field or 0, else the
    /// element with that number or the elements of that set.
    fn distribution_elements(&self, data: &DataLine) -> Result<Vec<usize>> {
        let field = data.field(0);
        if field.is_empty() {
            return Ok(Vec::new());
        }
        if let Ok(id) = field.parse::<i64>() {
            if id <= 0 {
                return Ok(Vec::new());
            }
            let index = usize::try_from(id)
                .ok()
                .and_then(|id| self.model.element_index.get(&id))
                .ok_or_else(|| data.error(format!("element {id} is not defined")))?;
            return Ok(vec![*index]);
        }
        let ids = self
            .solid_element_set(field)
            .map_err(|message| data.error(message))?;
        Ok(ids.iter().map(|id| self.model.element_index[id]).collect())
    }

    /// `*ORIENTATION, NAME=, SYSTEM=R`: points a and b on local axes 1 and 2, or the name of a
    /// `*DISTRIBUTION` whose entries become orientations of this name; then an optional line
    /// `axis, angle` for an extra rotation about that local axis. With `SYSTEM=C`: the points
    /// a and b on the axis of a cylindrical system, which only a `*COUPLING` and a
    /// `*SHELL SECTION` may use.
    pub(super) fn read_orientation(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["NAME", "SYSTEM", "DEFINITION"])?;
        let name = card.required_param("NAME")?.to_string();
        let unsupported =
            |system: &str| card.error(format!("unsupported *ORIENTATION SYSTEM={system}"));
        let cylindrical = match card.param("SYSTEM") {
            None => None,
            Some(system) if system.starts_with('R') => None,
            Some(system) if system.starts_with('C') => Some(system),
            Some(system) => return Err(unsupported(system)),
        };
        if card.param("DEFINITION").is_some_and(|d| d != "COORDINATES") {
            return Err(card.error("only DEFINITION=COORDINATES is supported"));
        }
        let model = &self.model;
        let names = model.orientations.iter().map(|o| &o.name);
        let mut names = names.chain(model.cylindrical_orientations.iter().map(|o| &o.name));
        if names.any(|defined| *defined == name) {
            return Err(card.error(format!("orientation {name} is defined twice")));
        }
        if let Some(system) = cylindrical {
            // A distribution holds rectangular axes; ccx allows the extra rotation for a
            // rectangular system only.
            let [data] = card.data.as_slice() else {
                return Err(unsupported(system));
            };
            if data.real(0).is_err() {
                return Err(unsupported(system));
            }
            let a = [data.real(0)?, data.real(1)?, data.real(2)?];
            let b = [data.real(3)?, data.real(4)?, data.real(5)?];
            if a == b {
                let message = "the two axis points of a cylindrical orientation must differ";
                return Err(data.error(message));
            }
            let orientation = CylindricalOrientation { name, a, b };
            self.model.cylindrical_orientations.push(orientation);
            return Ok(());
        }
        let (points, rotation) = match card.data.as_slice() {
            [points] => (points, None),
            [points, rotation] => (points, Some(rotation)),
            _ => return Err(card.error("*ORIENTATION needs one or two data lines")),
        };
        // orientations.f: a first field that is not a number names a distribution.
        let field = points.field(0);
        if !field.is_empty() && points.real(0).is_err() {
            if let Some(line) = rotation {
                // ccx 2.24 converts the angle to radians again for every entry.
                return Err(line.error(
                    "an extra rotation of an *ORIENTATION using a distribution is not supported",
                ));
            }
            let distribution = self
                .distributions
                .iter_mut()
                .find(|d| d.name == field)
                .ok_or_else(|| points.error(format!("distribution {field} is not defined")))?;
            if distribution.first_orientation.is_some() {
                return Err(points.error(format!(
                    "distribution {field} is already used by another *ORIENTATION"
                )));
            }
            distribution.first_orientation = Some(self.model.orientations.len());
            for &axes in &distribution.entries {
                let name = name.clone();
                self.model.orientations.push(Orientation { name, axes });
            }
            return Ok(());
        }
        let mut axes = rectangular_axes_from(points, 0)?;
        if let Some(line) = rotation {
            let axis = line.int(0)?;
            if !(1..=3).contains(&axis) {
                return Err(line.error(format!("rotation axis must be 1, 2 or 3, got {axis}")));
            }
            axes = material::rotate_about_local_axis(&axes, axis as usize - 1, line.real(1)?);
        }
        self.model.orientations.push(Orientation { name, axes });
        Ok(())
    }

    pub(super) fn read_solid_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[
            "ELSET",
            "MATERIAL",
            "ORIENTATION",
            "OFFSET",
            "NODALTHICKNESS",
        ])?;
        check_zero_offset(card, "*SOLID SECTION")?;
        let nodal_thickness = card.params.iter().any(|p| p.name == "NODALTHICKNESS");
        let cylindrical = &self.model.cylindrical_orientations;
        if let Some(name) = card.param("ORIENTATION")
            && cylindrical.iter().any(|o| o.name == name)
        {
            return Err(card.error(format!(
                "orientation {name} is cylindrical (*ORIENTATION, SYSTEM=CYLINDRICAL), which \
                 is supported for a *COUPLING and a *SHELL SECTION only"
            )));
        }
        let orientation = match card.param("ORIENTATION") {
            None => None,
            Some(name) => Some(
                self.model
                    .orientations
                    .iter()
                    .position(|o| o.name == name)
                    .ok_or_else(|| card.error(format!("orientation {name} is not defined")))?,
            ),
        };
        let material = self.section_material(card)?;
        let ids = self.section_elements(card)?;
        let membrane = |id: &&ElementId| {
            let element = self.model.structural_element(**id);
            element.is_some_and(|element| element.spec.family == Family::Membrane)
        };
        if let Some(id) = ids.iter().find(membrane) {
            return Err(card.error(format!(
                "element {id} is a membrane element, which needs a *MEMBRANE SECTION"
            )));
        }
        let shell = |id: &&ElementId| {
            let element = self.model.structural_element(**id);
            element.is_some_and(|element| element.spec.family == Family::Shell)
        };
        if let Some(id) = ids.iter().find(shell) {
            return Err(card.error(format!(
                "element {id} is a shell element, which needs a *SHELL SECTION"
            )));
        }
        let beam = |id: &&ElementId| {
            let element = self.model.structural_element(**id);
            element.is_some_and(|element| element.spec.family == Family::Beam)
        };
        if let Some(id) = ids.iter().find(beam) {
            return Err(card.error(format!(
                "element {id} is a beam element, which needs a *BEAM SECTION"
            )));
        }
        let structural = ids
            .iter()
            .any(|&id| self.model.structural_element(id).is_some());
        if nodal_thickness && !structural {
            return Err(
                card.error("NODAL THICKNESS on a section without plane elements is not supported")
            );
        }
        let truss = |id: &&ElementId| {
            let element = self.model.structural_element(**id);
            element.is_some_and(|element| element.spec.family == Family::Truss)
        };
        if let Some(id) = ids.iter().find(truss) {
            let area = card.data.first().map(|line| line.real(0)).transpose()?;
            if nodal_thickness || area.is_none_or(|area| area <= 0.0) {
                return Err(card.error(format!(
                    "element {id} is a truss, whose section needs a data line with a positive \
                     cross-section area"
                )));
            }
        }
        let thickness = if structural && !nodal_thickness {
            section_thickness(card, self.model.circle_divisor())?
        } else {
            card.expect_no_data()?;
            None
        };
        if thickness.is_some() && self.model.axisymmetric() {
            self.check_one_kind_of_section(card, &ids)?;
        }
        let nodal_thickness = nodal_thickness.then(|| Rc::new(card.clone()));
        // A section on a DCOUP3D element is accepted and has no effect (ccx calinput.f: the
        // element needs no material).
        for id in ids {
            let Some(&index) = self.model.element_index.get(&id) else {
                continue;
            };
            // solidsections.f: an element listed in the distribution of the section's
            // orientation gets its own entry; every other element the first (default) one.
            let own = orientation.and_then(|default| {
                let &(distribution, entry) = self.distributed_elements.get(&index)?;
                let own = self.distributions[distribution].first_orientation? + entry;
                let orientations = &self.model.orientations;
                (orientations[own].name == orientations[default].name).then_some(own)
            });
            let element = &mut self.model.elements[index];
            element.material = Some(material);
            element.orientation = own.or(orientation);
            if element.orientation.is_some()
                && let Some(structural) = self.model.structural_elements.get(&index)
            {
                return Err(card.error(format!(
                    "an *ORIENTATION on the {} element {id} is not supported",
                    structural.spec.label
                )));
            }
            if let Some(card) = &nodal_thickness {
                self.with_nodal_thickness.insert(index, Rc::clone(card));
            } else if thickness.is_some() {
                self.with_nodal_thickness.remove(&index);
            }
            if let Some(thickness) = thickness
                && let Some(element) = self.model.structural_elements.get_mut(&index)
                && element.spec.family != Family::Axisymmetric
            {
                let truss = element.spec.family == Family::Truss;
                element
                    .thickness
                    .fill(if truss { thickness.sqrt() } else { thickness });
            }
        }
        Ok(())
    }

    /// In a deck with axisymmetric elements ccx decides by the first element of a section's set
    /// what becomes of the thickness (solidsections.f).
    fn check_one_kind_of_section(&self, card: &Card, ids: &[ElementId]) -> Result<()> {
        let kinds: BTreeSet<Option<bool>> = ids
            .iter()
            .map(|&id| Some(self.model.structural_element(id)?.spec.family == Family::Axisymmetric))
            .collect();
        if kinds.len() > 1 {
            return Err(card.error(
                "a thickness for a set that holds axisymmetric elements and others, or plane \
                 and solid elements in a deck with axisymmetric ones, is not supported",
            ));
        }
        Ok(())
    }

    /// `*NODAL THICKNESS`: one line `node or node set, thickness, second thickness` each, the
    /// second one for beams only; a later one replaces an earlier one.
    pub(super) fn read_nodal_thickness(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        for data in &card.data {
            if data.fields.iter().skip(3).any(|field| !field.is_empty()) {
                return Err(data.error("*NODAL THICKNESS has two thicknesses at most"));
            }
            let second = match data.fields.get(2).filter(|field| !field.is_empty()) {
                Some(_) => Some(data.real(2)?),
                None => None,
            };
            let thickness = (data.real(1)?, second);
            let field = &data.fields[0];
            let nodes = if field.parse::<i64>().is_ok() {
                vec![positive_id(data, 0)?]
            } else {
                let set = self.model.node_sets.get(field);
                set.ok_or_else(|| data.error(format!("node set {field} is not defined")))?
                    .clone()
            };
            for node in nodes {
                if self.model.node(node).is_none() {
                    return Err(data.error(format!("node {node} is not defined")));
                }
                self.nodal_thickness.insert(node, thickness);
            }
        }
        Ok(())
    }

    /// `*NORMAL` (ccx normals.f): lines `element, node, x, y, z` with the normal of a shell at
    /// one of its nodes, or the second direction of the section of a beam; a later one
    /// replaces an earlier one.
    pub(super) fn read_normal(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[])?;
        for data in &card.data {
            let id = positive_id(data, 0)?;
            let node = positive_id(data, 1)?;
            // ccx takes a missing component as zero.
            let component = |index: usize| match data.fields.get(index) {
                Some(field) if !field.is_empty() => data.real(index),
                _ => Ok(0.0),
            };
            let direction = [data.real(2)?, component(3)?, component(4)?];
            let Some(normal) = normalized(direction) else {
                return Err(data.error("the normal is zero"));
            };
            let Some(&index) = self.model.element_index.get(&id) else {
                return Err(data.error(format!("element {id} is not defined")));
            };
            let element = &self.model.elements[index];
            let Some(local) = element.nodes.iter().position(|&n| n == node) else {
                let message =
                    format!("node {node} does not belong to element {id}: the normal is discarded");
                self.diagnostics.push(data.warning(message));
                continue;
            };
            match self.model.structural_elements.get_mut(&index) {
                Some(element) if matches!(element.spec.family, Family::Shell | Family::Beam) => {
                    element.given_normals.insert(local, normal);
                }
                Some(other) => {
                    return Err(data.error(format!(
                        "a normal of the {} element {id} is not supported",
                        other.spec.label
                    )));
                }
                None => {
                    let message = format!("a normal of the 3D element {id} has no effect");
                    self.diagnostics.push(data.warning(message));
                }
            }
        }
        Ok(())
    }

    /// Gives the elements whose section has `NODAL THICKNESS` the thickness of their nodes.
    /// The sections and the thicknesses may stand in any order.
    pub(super) fn apply_nodal_thickness(&mut self) -> Result<()> {
        if let Some(card) = self.with_nodal_thickness.values().next()
            && self.model.axisymmetric()
        {
            return Err(card.error(
                "NODAL THICKNESS on a section in a deck with axisymmetric elements is not \
                 supported",
            ));
        }
        for (index, card) in &self.with_nodal_thickness {
            let Some(element) = self.model.structural_elements.get_mut(index) else {
                continue;
            };
            let beam = element.spec.family == Family::Beam;
            let id = self.model.elements[*index].id;
            for (local, node) in element.nodes.iter().enumerate() {
                let (first, second) = self.nodal_thickness.get(node).copied().unwrap_or_default();
                let needed = if beam { 2 } else { 1 };
                let given = [first, second.unwrap_or(0.0)];
                if let Some(number) = (0..needed).find(|&k| given[k] <= 0.0) {
                    let which = ["a positive thickness", "a positive second thickness"][number];
                    return Err(card.error(format!(
                        "node {node} of the {} element {id} needs {which} from *NODAL THICKNESS",
                        element.spec.label
                    )));
                }
                if !beam && second.is_some() {
                    return Err(card.error(format!(
                        "node {node} of the {} element {id} has a second thickness from *NODAL \
                         THICKNESS, which only beams have",
                        element.spec.label
                    )));
                }
                element.thickness[local] = first;
                if beam {
                    element.second_thickness[local] = given[1];
                }
            }
        }
        Ok(())
    }

    /// `*MEMBRANE SECTION` (ccx membranesections.f): one data line with the thickness.
    pub(super) fn read_membrane_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET", "MATERIAL", "OFFSET"])?;
        check_zero_offset(card, "*MEMBRANE SECTION")?;
        let material = self.section_material(card)?;
        let ids = self.section_elements(card)?;
        let [line] = card.data.as_slice() else {
            return Err(card.error("*MEMBRANE SECTION needs one data line with the thickness"));
        };
        if line.fields.len() != 1 {
            return Err(line.error("the data line of *MEMBRANE SECTION holds the thickness only"));
        }
        let thickness = line.real(0)?;
        if thickness <= 0.0 {
            return Err(line.error(format!("the thickness {thickness} is not positive")));
        }
        for id in ids {
            let index = self.model.element_index.get(&id).copied();
            let element = index.and_then(|i| self.model.structural_elements.get_mut(&i));
            let membrane = element.filter(|element| element.spec.family == Family::Membrane);
            let (Some(index), Some(element)) = (index, membrane) else {
                return Err(card.error(format!(
                    "*MEMBRANE SECTION: element {id} is not a membrane element"
                )));
            };
            element.thickness.fill(thickness);
            self.model.elements[index].material = Some(material);
        }
        Ok(())
    }

    /// `*SHELL SECTION` (ccx shellsections.f).
    pub(super) fn read_shell_section(&mut self, card: &Card) -> Result<()> {
        if card.params.iter().any(|p| p.name == "COMPOSITE") {
            self.read_composite_section(card)
        } else {
            self.read_plain_shell_section(card)
        }
    }

    /// `*SHELL SECTION` with one material: one data line with the thickness. With `NODAL
    /// THICKNESS` ccx takes the next line as that data line whatever it is, and ignores it.
    fn read_plain_shell_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[
            "ELSET",
            "MATERIAL",
            "ORIENTATION",
            "OFFSET",
            "NODALTHICKNESS",
        ])?;
        let offset = offset_param(card, "OFFSET")?.unwrap_or(0.0);
        let orientation = self.shell_orientation(card, card.param("ORIENTATION"))?;
        let nodal_thickness = card.params.iter().any(|p| p.name == "NODALTHICKNESS");
        let material = self.section_material(card)?;
        let ids = self.section_elements(card)?;
        let [line] = card.data.as_slice() else {
            return Err(card.error(
                "*SHELL SECTION needs one data line with the thickness, also with NODAL \
                 THICKNESS, where it has no effect",
            ));
        };
        if line.fields.len() != 1 {
            return Err(line.error("the data line of *SHELL SECTION holds the thickness only"));
        }
        let thickness = line.real(0)?;
        if thickness <= 0.0 && !nodal_thickness {
            return Err(line.error(format!("the thickness {thickness} is not positive")));
        }
        let layer = CompositeLayer {
            thickness,
            material,
            orientation,
            axes: None,
        };
        self.give_shell_section(card, &ids, offset, &[layer])?;
        if nodal_thickness {
            let card = Rc::new(card.clone());
            for id in &ids {
                let index = self.model.element_index[id];
                self.with_nodal_thickness.insert(index, Rc::clone(&card));
            }
        }
        Ok(())
    }

    /// `*SHELL SECTION, COMPOSITE`: one data line `thickness, , material, orientation` per
    /// layer, from the bottom up. A layer without an orientation has that of the line before,
    /// the first one that of the card.
    fn read_composite_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&["ELSET", "COMPOSITE", "ORIENTATION", "OFFSET"])?;
        let offset = offset_param(card, "OFFSET")?.unwrap_or(0.0);
        let mut orientation = self.shell_orientation(card, card.param("ORIENTATION"))?;
        let mut layers = Vec::new();
        for line in &card.data {
            let field = |index: usize| line.fields.get(index).map_or("", String::as_str);
            if !field(1).is_empty() {
                return Err(
                    line.error("the second field of a layer, which ccx ignores, must be blank")
                );
            }
            if line.fields.iter().skip(4).any(|field| !field.is_empty()) {
                return Err(line.error(
                    "the data line of a layer holds the thickness, a blank field, the material \
                     and the orientation only",
                ));
            }
            let thickness = line.real(0)?;
            if thickness <= 0.0 {
                return Err(line.error(format!("the thickness {thickness} is not positive")));
            }
            let material = self
                .material_named(field(2))
                .ok_or_else(|| line.error(format!("material {} is not defined", field(2))))?;
            let named = Some(field(3)).filter(|name| !name.is_empty());
            if named.is_some() {
                orientation = self.shell_orientation(card, named)?;
            }
            layers.push(CompositeLayer {
                thickness,
                material,
                orientation: orientation.clone(),
                axes: None,
            });
        }
        if layers.is_empty() {
            return Err(card.error("*SHELL SECTION, COMPOSITE needs a data line per layer"));
        }
        let ids = self.section_elements(card)?;
        for &id in &ids {
            let spec = self
                .model
                .structural_element(id)
                .map(|element| element.spec);
            if !spec.is_some_and(|spec| ["S6", "S8R"].contains(&spec.label)) {
                return Err(card.error(format!(
                    "*SHELL SECTION: element {id} is not an S6 or S8R element, the only ones \
                     that may be COMPOSITE"
                )));
            }
        }
        self.give_shell_section(card, &ids, offset, &layers)
    }

    /// Gives the shells `ids` a section of `layers`, from the bottom up; of one layer it is an
    /// ordinary shell.
    fn give_shell_section(
        &mut self,
        card: &Card,
        ids: &[ElementId],
        offset: f64,
        layers: &[CompositeLayer],
    ) -> Result<()> {
        let mut composites = ids.iter();
        if let Some(id) = composites.find(|&&id| !self.model.composite_layers(id).is_empty()) {
            // ccx would keep those layers of the first section that the second one lacks.
            return Err(card.error(format!(
                "a second section for the composite shell element {id} is not supported"
            )));
        }
        let thickness = layers.iter().map(|layer| layer.thickness).sum();
        for &id in ids {
            let index = self.model.element_index.get(&id).copied();
            let element = index.and_then(|i| self.model.structural_elements.get_mut(&i));
            let shell = element.filter(|element| element.spec.family == Family::Shell);
            let (Some(index), Some(element)) = (index, shell) else {
                return Err(card.error(format!(
                    "*SHELL SECTION: element {id} is not a shell element"
                )));
            };
            element.thickness.fill(thickness);
            element.offset = offset;
            element.orientation = layers[0].orientation.clone();
            if layers.len() > 1 {
                element.layers = layers.to_vec();
            }
            self.with_nodal_thickness.remove(&index);
            self.model.elements[index].material = Some(layers[0].material);
        }
        Ok(())
    }

    /// `*BEAM SECTION` (ccx beamsections.f, beamgeneralsections.f): one data line with the
    /// sizes of the section (see [`section_sizes`]); then the first direction, if it is not -z.
    /// With `NODAL THICKNESS` ccx takes the first data line whatever it is, and ignores it. A
    /// first direction replaces the `*NORMAL` before it.
    pub(super) fn read_beam_section(&mut self, card: &Card) -> Result<()> {
        card.check_params(&[
            "ELSET",
            "MATERIAL",
            "SECTION",
            "OFFSET1",
            "OFFSET2",
            "NODALTHICKNESS",
        ])?;
        // ccx reads the first four characters.
        let shape = match card.required_param("SECTION")? {
            section if section.starts_with("RECT") => BeamShape::Rectangle,
            section if section.starts_with("CIRC") => BeamShape::Circle,
            section if section.starts_with("PIPE") => BeamShape::Pipe,
            section if section.starts_with("BOX") => BeamShape::Box,
            other => return Err(card.error(format!("unsupported SECTION={other}"))),
        };
        let offsets = [
            offset_param(card, "OFFSET1")?.unwrap_or(0.0),
            offset_param(card, "OFFSET2")?.unwrap_or(0.0),
        ];
        let nodal_thickness = card.params.iter().any(|p| p.name == "NODALTHICKNESS");
        let material = self.section_material(card)?;
        let ids = self.section_elements(card)?;
        let (line, direction) = match card.data.as_slice() {
            [line] => (line, None),
            [line, second] => (line, Some(beam_direction(second)?)),
            _ => {
                return Err(card.error(
                    "*BEAM SECTION needs one data line with the thicknesses and may have \
                     another one with the first direction of the section",
                ));
            }
        };
        let solid = matches!(shape, BeamShape::Rectangle | BeamShape::Circle);
        if nodal_thickness && !solid {
            return Err(card.error(format!(
                "NODAL THICKNESS on a *BEAM SECTION of SECTION={} is not supported",
                card.required_param("SECTION")?
            )));
        }
        let ([thickness, second_thickness], points) = if nodal_thickness {
            ([0.0; 2], SectionPoints::Solid)
        } else {
            section_sizes(shape, line)?
        };
        for id in ids {
            let index = self.model.element_index.get(&id).copied();
            let element = index.and_then(|i| self.model.structural_elements.get_mut(&i));
            let beam = element.filter(|element| element.spec.family == Family::Beam);
            let (Some(index), Some(element)) = (index, beam) else {
                return Err(
                    card.error(format!("*BEAM SECTION: element {id} is not a beam element"))
                );
            };
            if shape == BeamShape::Circle && !element.spec.quadratic() {
                return Err(card.error(format!(
                    "the {} element {id} is a linear beam, which cannot have a circular \
                     section: use B32 or B32R",
                    element.spec.label
                )));
            }
            if points != SectionPoints::Solid {
                if element.spec.label != "B32R" {
                    return Err(card.error(format!(
                        "the {} element {id} cannot have a *BEAM SECTION of SECTION={}: only \
                         B32R can",
                        element.spec.label,
                        card.required_param("SECTION")?
                    )));
                }
                self.model.elements[index].kind = ElementType::C3D20RBeam(points);
            }
            element.thickness.fill(thickness);
            element.second_thickness = vec![second_thickness; element.nodes.len()];
            if direction.is_some() {
                element.given_normals.clear();
            }
            element.beam = Some(BeamSection {
                shape,
                offsets,
                direction: direction.unwrap_or([0.0, 0.0, -1.0]),
            });
            self.model.elements[index].material = Some(material);
            if nodal_thickness {
                self.with_nodal_thickness
                    .insert(index, Rc::new(card.clone()));
            } else {
                self.with_nodal_thickness.remove(&index);
            }
        }
        Ok(())
    }

    /// The orientation with the name `name`, if one is given, for the shells of `card`.
    fn shell_orientation(
        &self,
        card: &Card,
        name: Option<&str>,
    ) -> Result<Option<ShellOrientation>> {
        let Some(name) = name else {
            return Ok(None);
        };
        Ok(Some(ShellOrientation {
            name: name.to_string(),
            axes: self.named_axes(card, name, "a *SHELL SECTION")?,
        }))
    }

    /// The index of the material that `MATERIAL=` of a section card names.
    fn section_material(&self, card: &Card) -> Result<usize> {
        let name = card.required_param("MATERIAL")?;
        self.material_named(name)
            .ok_or_else(|| card.error(format!("material {name} is not defined")))
    }

    fn material_named(&self, name: &str) -> Option<usize> {
        let mut materials = self.model.materials.iter();
        materials.position(|material| material.name == name)
    }

    /// The elements in the set that `ELSET=` of a section card names.
    fn section_elements(&self, card: &Card) -> Result<Vec<ElementId>> {
        let set = card.required_param("ELSET")?;
        let ids = self.model.element_sets.get(set).cloned();
        ids.ok_or_else(|| card.error(format!("element set {set} is not defined")))
    }
}

/// The thicknesses of the solid of a beam section, in its first and second direction, and the
/// points over it, from its data line: of RECT and CIRC the thickness in the first direction
/// and, if it differs, the one in the second; of PIPE the outer radius and the wall thickness;
/// of BOX the sizes a and b in the two directions and the walls t1 to t4
/// (beamgeneralsections.f, beamintscheme.f).
fn section_sizes(shape: BeamShape, line: &DataLine) -> Result<([f64; 2], SectionPoints)> {
    let count = match shape {
        BeamShape::Rectangle | BeamShape::Circle | BeamShape::Pipe => 2,
        BeamShape::Box => 6,
    };
    let mut beyond = line.fields.iter().skip(count);
    if beyond.any(|field| !field.is_empty()) {
        return Err(line.error(format!("this *BEAM SECTION has {count} sizes at most")));
    }
    let given = match shape {
        BeamShape::Rectangle | BeamShape::Circle if line.fields.len() == 1 => 1,
        _ => count,
    };
    let sizes = (0..given)
        .map(|i| line.real(i))
        .collect::<Result<Vec<f64>>>()?;
    if let Some(size) = sizes.iter().find(|&&size| size <= 0.0) {
        return Err(line.error(format!("the size {size} of the section is not positive")));
    }
    Ok(match (shape, sizes.as_slice()) {
        (BeamShape::Pipe, &[radius, wall]) => {
            if wall > radius {
                return Err(line.error(format!(
                    "the wall {wall} of the pipe is thicker than its radius {radius}"
                )));
            }
            let inner_ratio = (radius - wall) / radius;
            ([2.0 * radius; 2], SectionPoints::Pipe { inner_ratio })
        }
        (BeamShape::Box, &[a, b, t1, t2, t3, t4]) => {
            if t1 + t3 >= a || t2 + t4 >= b {
                return Err(line.error("the walls of the box fill it"));
            }
            let walls = [t1, t2, t3, t4];
            ([a, b], SectionPoints::Box { a, b, walls })
        }
        (_, &[thickness]) => ([thickness; 2], SectionPoints::Solid),
        (_, &[thickness, second]) => ([thickness, second], SectionPoints::Solid),
        _ => unreachable!("the sizes are counted"),
    })
}

/// The unit vector on the second data line of a `*BEAM SECTION`.
fn beam_direction(line: &DataLine) -> Result<[f64; 3]> {
    if line.fields.iter().skip(3).any(|field| !field.is_empty()) {
        return Err(line.error("the first direction of a *BEAM SECTION has three components"));
    }
    let direction = [line.real(0)?, line.real(1)?, line.real(2)?];
    let size = material::dot(direction, direction).sqrt();
    if size < SMALLEST_DIRECTION {
        return Err(line.error("the first direction of the *BEAM SECTION is zero"));
    }
    Ok(direction.map(|x| x / size))
}

/// Only zero is taken: ccx 2.24 ignores OFFSET= on `*SOLID SECTION` with a warning, and no
/// deck checks another value on `*MEMBRANE SECTION`.
fn check_zero_offset(card: &Card, name: &str) -> Result<()> {
    match offset_param(card, "OFFSET")? {
        None | Some(0.0) => Ok(()),
        Some(offset) => Err(card.error(format!("{name}: OFFSET={offset} is not zero"))),
    }
}

/// `OFFSET=` of a section card.
fn offset_param(card: &Card, name: &str) -> Result<Option<f64>> {
    if !card.params.iter().any(|p| p.name == name) {
        return Ok(None);
    }
    let text = card.param(name).unwrap_or_default();
    let offset = parse_fortran_real(text).filter(|_| !text.is_empty());
    match offset {
        Some(_) => Ok(offset),
        None => Err(card.error(format!("{name}={text} is not a number"))),
    }
}

/// The thickness on the data line of a section of plane elements, if it has one, divided by
/// `divisor`. As in ccx a zero counts as the default.
fn section_thickness(card: &Card, divisor: f64) -> Result<Option<f64>> {
    if let Some(extra) = card.data.get(1) {
        return Err(extra.error("*SOLID SECTION takes at most one data line"));
    }
    let Some(line) = card.data.first() else {
        return Ok(None);
    };
    if line.fields.iter().skip(1).any(|field| !field.is_empty()) {
        return Err(line.error("the data line of *SOLID SECTION holds the thickness only"));
    }
    let thickness = line.real(0)?;
    if thickness < 0.0 {
        return Err(line.error(format!("the thickness {thickness} is negative")));
    }
    Ok(Some(if thickness == 0.0 {
        DEFAULT_THICKNESS
    } else {
        thickness / divisor
    }))
}

/// What the material laws in use need from the steps: a law in a step that no deck checks
/// against ccx, or that ccx solves in a way ccx-rs cannot follow, is an error found from the
/// input alone.
/// Checks the law of a material an element uses once the whole deck is read: it has one,
/// and the cards that complete it are there.
pub(super) fn check_law(material: &Material) -> Result<()> {
    let name = &material.name;
    let Some(law) = &material.law else {
        return Err(Error::Model(format!(
            "material {name} has no law: none of *DEFORMATION PLASTICITY, *ELASTIC, \
             *HYPERELASTIC, *HYPERFOAM or *USER MATERIAL with its constants"
        )));
    };
    material::check_depvar_given(material).map_err(Error::Model)?;
    if let LawDefinition::MohrCoulomb(mohr_coulomb) = law
        && mohr_coulomb.cohesion.is_empty()
    {
        return Err(Error::Model(format!(
            "material {name} has a *MOHR COULOMB without *MOHR COULOMB HARDENING"
        )));
    }
    Ok(())
}

pub(super) fn check_laws_in_steps(model: &Model, steps: &[Step]) -> Result<()> {
    let sections: BTreeSet<(usize, bool)> = model
        .elements
        .iter()
        .flat_map(|element| {
            let oriented = element.orientation.is_some();
            let materials = model.materials_of(element);
            materials.into_iter().map(move |index| (index, oriented))
        })
        .collect();
    for (index, step) in steps.iter().enumerate() {
        for &(material, oriented) in &sections {
            let material = &model.materials[material];
            let Some(law) = &material.law else { continue };
            if let Some((situation, reason)) = unsupported_in_step(law, oriented, step) {
                return Err(Error::Model(format!(
                    "material {}: {} is not supported {situation} (step {}): {reason}",
                    material.name,
                    law.cards(),
                    index + 1
                )));
            }
        }
    }
    Ok(())
}

/// The situation in which `step` cannot be solved with `law`, and why.
fn unsupported_in_step(
    law: &LawDefinition,
    oriented: bool,
    step: &Step,
) -> Option<(&'static str, &'static str)> {
    let visco = step.procedure == Procedure::Visco;
    match law {
        // ccx rotates the strain into the material axes in umat_abaqusnl_total.f and the
        // constants in ortho_plas.f.
        LawDefinition::OrthotropicPlastic(_) if oriented && step.nonlinear_geometry => Some((
            "on a section with an *ORIENTATION under NLGEOM",
            "ccx 2.24 applies the orientation twice there, which is not built",
        )),
        // incplas_lin.f:447 takes the creep strain error of every material in a *VISCO step:
        // for kind -51 from a creep strain increment it never set and a state variable 14
        // the material does not have. incplas.f:1038 (NLGEOM) does so for kind -52 only.
        LawDefinition::Plastic(_) if visco && !step.nonlinear_geometry => Some((
            "in a *VISCO step without NLGEOM",
            "ccx 2.24 sizes the increments of such a step by a creep strain increment it \
             never set",
        )),
        // Checked against ccx 2.24 in *VISCO steps by suite or hand-written decks: linear
        // elasticity, Norton creep on isotropic and on orthotropic elasticity, and under
        // NLGEOM plasticity without creep.
        LawDefinition::Elastic(_) | LawDefinition::Creep(_) | LawDefinition::Plastic(_) => None,
        LawDefinition::OrthotropicPlastic(plastic) if plastic.creep.is_some() => None,
        _ if visco => Some((
            "in a *VISCO step",
            "no deck compares this law in a *VISCO step with ccx 2.24",
        )),
        _ => None,
    }
}

/// The `count` constants of `*USER MATERIAL` (ccx usermaterials.f): `count / 8 + 1` lines of
/// eight values, the value after the last constant being the temperature (so a count that is
/// a multiple of eight ends with a line holding the temperature alone).
fn read_user_constants(card: &Card, count: usize) -> Result<Vec<f64>> {
    let lines = count / 8 + 1;
    if card.data.len() != lines {
        return Err(card.error(format!(
            "*USER MATERIAL, CONSTANTS={count} needs {lines} data line(s), eight values to a \
             line (temperature tables are unsupported)"
        )));
    }
    let mut constants = Vec::with_capacity(count);
    for (index, line) in card.data.iter().enumerate() {
        let expected = (count - 8 * index).min(8);
        // The last line may end with the temperature.
        let allowed = if index + 1 == lines { expected + 1 } else { 8 };
        if line.fields.len() < expected || line.fields.len() > allowed {
            return Err(line.error(format!(
                "expected {expected} constants of *USER MATERIAL on this line"
            )));
        }
        for field in 0..expected {
            constants.push(line.real(field)?);
        }
    }
    Ok(constants)
}

/// The most points of a hardening curve ccx keeps as they are (plcopy.f resamples a longer
/// curve).
const HARDENING_POINTS: usize = 200;

/// The curve of a `*PLASTIC` card as `(isotropic, kinematic)`: one of the two is empty.
fn read_hardening(
    card: &Card,
    kinematic: bool,
) -> Result<(Vec<HardeningPoint>, Vec<HardeningPoint>)> {
    let curve = read_hardening_curve(card, "*PLASTIC")?;
    Ok(if kinematic {
        (Vec::new(), curve)
    } else {
        (curve, Vec::new())
    })
}

/// The data lines `stress, equivalent plastic strain[, temperature]` of a hardening curve at
/// one temperature, by increasing plastic strain. `keyword` names the card in messages.
pub(super) fn read_hardening_curve(card: &Card, keyword: &str) -> Result<Vec<HardeningPoint>> {
    let Some(first) = card.data.first() else {
        return Err(card.error(format!("{keyword} needs at least one data line")));
    };
    if card.data.len() > HARDENING_POINTS {
        return Err(card.error(format!(
            "a {keyword} curve of more than {HARDENING_POINTS} points is not supported"
        )));
    }
    let temperature = first.real(2)?;
    let mut curve: Vec<HardeningPoint> = Vec::with_capacity(card.data.len());
    for line in &card.data {
        if line.real(2)? != temperature {
            return Err(line.error(format!(
                "{keyword} at several temperatures (temperature tables are unsupported)"
            )));
        }
        let point = HardeningPoint {
            stress: line.real(0)?,
            strain: line.real(1)?,
        };
        if curve.last().is_some_and(|last| point.strain <= last.strain) {
            return Err(line.error(format!("the plastic strains of {keyword} must increase")));
        }
        curve.push(point);
    }
    Ok(curve)
}

/// `*ELASTIC` (TYPE=ISO): one line `E, nu[, T]`.
fn read_isotropic(card: &Card) -> Result<Elastic> {
    let [data] = card.data.as_slice() else {
        return Err(
            card.error("*ELASTIC needs exactly one data line (temperature tables are unsupported)")
        );
    };
    let elastic = IsotropicElastic {
        youngs_modulus: data.real(0)?,
        poissons_ratio: data.real(1)?,
    };
    if elastic.youngs_modulus <= 0.0
        || elastic.poissons_ratio >= 0.5
        || elastic.poissons_ratio <= -1.0
    {
        return Err(data.error("invalid isotropic constants (need E > 0, -1 < nu < 0.5)"));
    }
    Ok(Elastic::Isotropic(elastic))
}

/// Rectangular axes from points a and b in the six fields starting at `first`.
fn rectangular_axes_from(data: &DataLine, first: usize) -> Result<Axes> {
    let point = |offset: usize| -> Result<[f64; 3]> {
        Ok([
            data.real(first + offset)?,
            data.real(first + offset + 1)?,
            data.real(first + offset + 2)?,
        ])
    };
    material::rectangular_axes(point(0)?, point(3)?)
        .ok_or_else(|| data.error("orientation points a and b must be non-zero and not parallel"))
}

/// `*ELASTIC, TYPE=ORTHO | ENGINEERING CONSTANTS` (ccx elastics.f): eight constants on the
/// first line, the ninth and an optional temperature on the second.
fn read_nine_constants(card: &Card) -> Result<[f64; 9]> {
    let [first, second] = card.data.as_slice() else {
        return Err(card.error(
            "*ELASTIC needs exactly two data lines for nine constants \
             (temperature tables are unsupported)",
        ));
    };
    if first.fields.len() > 8 || second.fields.len() > 2 {
        return Err(first.error("expected 8 constants on the first line and the 9th on the next"));
    }
    let mut values = [0.0; 9];
    for (index, value) in values[..8].iter_mut().enumerate() {
        *value = first.real(index)?;
    }
    values[8] = second.real(0)?;
    Ok(values)
}

/// `*ELASTIC, TYPE=ANISO` (ccx elastics.f): constants 1-8, 9-16 and 17-21 on three lines,
/// an optional temperature after the 21st.
fn read_anisotropic_constants(card: &Card) -> Result<AnisotropicConstants> {
    let [first, second, third] = card.data.as_slice() else {
        return Err(card.error(
            "*ELASTIC, TYPE=ANISO needs exactly three data lines for 21 constants \
             (temperature tables are unsupported)",
        ));
    };
    let mut values = [0.0; 21];
    for (line, range, fields) in [
        (first, 0..8, 8..=8),
        (second, 8..16, 2..=8),
        (third, 16..21, 5..=6),
    ] {
        if !fields.contains(&line.fields.len()) {
            return Err(line.error(format!(
                "expected constants {}-{} of TYPE=ANISO on this line",
                range.start + 1,
                range.end
            )));
        }
        for (index, value) in range.clone().enumerate() {
            values[value] = line.real(index)?;
        }
    }
    Ok(values)
}

/// The data line `A, n, m` of a Norton `*CREEP` card.
fn read_norton(card: &Card) -> Result<Norton> {
    let [line] = card.data.as_slice() else {
        return Err(card.error(if card.data.is_empty() {
            "*CREEP needs one data line A, n, m"
        } else {
            "*CREEP at several temperatures (temperature tables are unsupported)"
        }));
    };
    let norton = Norton {
        a: line.real(0)?,
        n: line.real(1)?,
        m: line.real(2)?,
    };
    if norton.a <= 0.0 {
        return Err(line.error("*CREEP: A of the Norton law must be positive"));
    }
    if norton.n <= 0.0 {
        return Err(line.error("*CREEP: n of the Norton law must be positive"));
    }
    Ok(norton)
}
