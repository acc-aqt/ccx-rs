//! Typed model and step data produced by the input reader.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

pub use crate::elements::ElementType;
use crate::elements::{Family, StructuralSpec};
use crate::material::Axes;

pub type NodeId = usize;
pub type ElementId = usize;

#[derive(Debug, Clone)]
pub struct Element {
    pub id: ElementId,
    pub kind: ElementType,
    /// The nodes the deck gives, then the mode nodes ([`Model::add_mode_nodes`]).
    pub nodes: Vec<NodeId>,
    /// Index into `Model::materials`, assigned by `*SOLID SECTION`; of a composite shell that
    /// of its lowest layer.
    pub material: Option<usize>,
    /// Index into `Model::orientations`, assigned by `*SOLID SECTION, ORIENTATION=`; of a
    /// composite shell that of its lowest layer.
    pub orientation: Option<usize>,
}

impl Element {
    /// The nodes of the mesh: without the mode nodes.
    pub fn mesh_nodes(&self) -> &[NodeId] {
        &self.nodes[..self.kind.spec().nodes]
    }

    /// The nodes that hold the amplitudes of the incompatible modes.
    pub fn mode_nodes(&self) -> &[NodeId] {
        &self.nodes[self.kind.spec().nodes..]
    }
}

/// A structural element of the deck. Its place in `Model::elements` holds the solid element
/// that replaces it, with the id of the deck; before the expansion that has the original nodes.
#[derive(Debug, Clone)]
pub struct StructuralElement {
    pub spec: &'static StructuralSpec,
    /// Its original nodes.
    pub nodes: Vec<NodeId>,
    /// The thickness at each original node; of a truss the side of its square cross-section,
    /// of a beam the thickness in the first direction of its section.
    pub thickness: Vec<f64>,
    /// Of a beam the thickness in the second direction of its section at each original node;
    /// empty for any other element.
    pub second_thickness: Vec<f64>,
    /// `OFFSET=` of a shell: how far its middle lies from its original nodes against its normal,
    /// in thicknesses.
    pub offset: f64,
    /// `ORIENTATION=` of a shell, from which the orientation of the element is made.
    pub orientation: Option<ShellOrientation>,
    /// The section of a beam, once its `*BEAM SECTION` is read.
    pub beam: Option<BeamSection>,
    /// The layers of a composite shell, from the bottom up; empty for any other element.
    pub layers: Vec<CompositeLayer>,
    /// The unit normals that `*NORMAL` gives a shell, or the second direction of the section
    /// that it gives a beam, by the place of the node in `nodes`.
    pub given_normals: BTreeMap<usize, [f64; 3]>,
    pub expanded: ExpandedNodes,
}

impl StructuralElement {
    /// The expanded nodes of layer `number` (from 0) at each original node.
    pub fn layer_nodes(&self, number: usize) -> Vec<Layers> {
        let nodes = self.expanded.layers().iter();
        nodes.map(|at| at.of_layer(number)).collect()
    }
}

/// A layer of a composite shell: a data line of `*SHELL SECTION, COMPOSITE`.
#[derive(Debug, Clone)]
pub struct CompositeLayer {
    pub thickness: f64,
    /// Index into `Model::materials`.
    pub material: usize,
    /// The `*ORIENTATION` of the layer, from which that at `axes` is made.
    pub orientation: Option<ShellOrientation>,
    /// Index into `Model::orientations`; `None` until the whole deck is read.
    pub axes: Option<usize>,
}

/// The `*ORIENTATION` that a `*SHELL SECTION` names.
#[derive(Debug, Clone)]
pub struct ShellOrientation {
    pub name: String,
    pub axes: Transform,
}

/// `*BEAM SECTION`: the cross-section of a beam besides its first thickness.
#[derive(Debug, Clone, Copy)]
pub struct BeamSection {
    pub shape: BeamShape,
    /// `OFFSET1=` and `OFFSET2=`: how far the middle of the section lies from the original
    /// node against its first and second direction, in thicknesses.
    pub offsets: [f64; 2],
    /// The first direction, which the cross-section is turned to as far as it goes across the
    /// beam.
    pub direction: [f64; 3],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BeamShape {
    /// `SECTION=RECT`.
    Rectangle,
    /// `SECTION=CIRC`: an ellipse with the two thicknesses as its diameters.
    Circle,
    /// `SECTION=PIPE`: in a square with the outer diameter as its sides.
    Pipe,
    /// `SECTION=BOX`: walls round a rectangle.
    Box,
}

/// The expanded nodes of each original node of a structural element.
#[derive(Debug, Clone)]
pub enum ExpandedNodes {
    /// Of a 2D element, a membrane or a shell. Empty before the expansion, for any element.
    Layers(Vec<Layers>),
    /// Of a truss or beam: the cross-section at each original node, its corners first.
    CrossSections(Vec<[NodeId; 8]>),
}

impl ExpandedNodes {
    /// Those of a 2D element, a membrane or a shell; none for a truss or beam.
    pub fn layers(&self) -> &[Layers] {
        match self {
            ExpandedNodes::Layers(layers) => layers,
            ExpandedNodes::CrossSections(_) => &[],
        }
    }

    /// Those of a truss or beam; none for any other element.
    pub fn cross_sections(&self) -> &[[NodeId; 8]] {
        match self {
            ExpandedNodes::Layers(_) => &[],
            ExpandedNodes::CrossSections(sections) => sections,
        }
    }
}

/// The expanded nodes of an original node over the thickness.
#[derive(Debug, Clone, Copy)]
pub struct Layers {
    pub bottom: NodeId,
    pub middle: NodeId,
    pub top: NodeId,
}

impl Layers {
    /// Those of layer `number` (from 0) of composite shells, if these are those of the whole
    /// thickness. Their numbers follow (gen3dnor.f).
    pub fn of_layer(self, number: usize) -> Layers {
        let shift = 3 * (number + 1);
        Layers {
            bottom: self.bottom + shift,
            middle: self.middle + shift,
            top: self.top + shift,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct IsotropicElastic {
    pub youngs_modulus: f64,
    pub poissons_ratio: f64,
}

/// ccx elcon(1..9) order: D1111, D1122, D2222, D1133, D2233, D3333, D1212, D1313, D2323
/// (material axes, engineering shear moduli for the last three).
pub type OrthotropicConstants = [f64; 9];

/// ccx elcon(1..21) order of the tensor components in material axes: D1111, D1122, D2222,
/// D1133, D2233, D3333, D1112, D2212, D3312, D1212, D1113, D2213, D3313, D1213, D1313,
/// D1123, D2223, D3323, D1223, D1323, D2323.
pub type AnisotropicConstants = [f64; 21];

#[derive(Debug, Clone, Copy)]
pub enum Elastic {
    Isotropic(IsotropicElastic),
    /// `TYPE=ORTHO`; `TYPE=ENGINEERING CONSTANTS` is converted to this form when read.
    Orthotropic(OrthotropicConstants),
    /// `TYPE=ANISO`.
    Anisotropic(AnisotropicConstants),
}

/// `*HYPERELASTIC`: the strain energy potentials of rubber-like materials that ccx-rs solves
/// (ccx hyperelastics.f, rubber.f).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Hyperelastic {
    /// `NEO HOOKE`: `U = C10 (I1b - 3) + (J - 1)^2 / D1`, `I1b` the first reduced invariant.
    NeoHooke { c10: f64, d1: f64 },
    /// `OGDEN, N=1`: `U = 2 mu / alpha^2 (lb1^alpha + lb2^alpha + lb3^alpha - 3) +
    /// (J - 1)^2 / D1`, in the reduced principal stretches.
    Ogden { mu: f64, alpha: f64, d1: f64 },
}

/// One term of the `*HYPERFOAM` strain energy potential.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HyperfoamTerm {
    pub mu: f64,
    pub alpha: f64,
    pub nu: f64,
}

/// `*HYPERFOAM, N=2` (ccx hyperfoams.f, rubber.f): `U = sum 2 mu / alpha^2 (l1^alpha +
/// l2^alpha + l3^alpha - 3 + (J^(-alpha beta) - 1) / beta)` with `beta = nu / (1 - 2 nu)`, in
/// the principal stretches.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hyperfoam {
    pub terms: [HyperfoamTerm; 2],
}

/// `*USER MATERIAL`: the constants of the card. The law is one of ccx's built-in laws,
/// selected by the start of the material's name (see `material::user`).
#[derive(Debug, Clone, PartialEq)]
pub struct UserMaterial {
    pub constants: Vec<f64>,
}

/// A point of a hardening curve: the yield stress at an equivalent plastic strain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HardeningPoint {
    pub strain: f64,
    pub stress: f64,
}

/// `*PLASTIC` on isotropic `*ELASTIC` (ccx material kind -51).
#[derive(Debug, Clone)]
pub struct Plastic {
    pub elastic: IsotropicElastic,
    /// The isotropic hardening curve, by increasing plastic strain: the data of `*PLASTIC`
    /// with isotropic hardening, or of `*CYCLIC HARDENING` (combined hardening). Empty for
    /// kinematic hardening.
    pub isotropic: Vec<HardeningPoint>,
    /// The kinematic hardening curve: the data of `*PLASTIC, HARDENING=KINEMATIC` or
    /// `COMBINED`. Empty for isotropic hardening.
    pub kinematic: Vec<HardeningPoint>,
}

/// `*MOHR COULOMB` with `*MOHR COULOMB HARDENING` on isotropic `*ELASTIC` (ccx material kind
/// -53).
#[derive(Debug, Clone)]
pub struct MohrCoulomb {
    pub elastic: IsotropicElastic,
    /// In degrees.
    pub friction_angle: f64,
    /// In degrees.
    pub dilation_angle: f64,
    /// The cohesion against the equivalent plastic strain, by increasing plastic strain; empty
    /// until `*MOHR COULOMB HARDENING` is read.
    pub cohesion: Vec<HardeningPoint>,
}

/// The Norton law of `*CREEP`: the equivalent creep strain rate is `a q^n t^m`, with `q` the
/// von Mises stress above the yield stress and `t` the total time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Norton {
    pub a: f64,
    pub n: f64,
    pub m: f64,
}

/// `*CREEP` on isotropic `*ELASTIC`, with or without `*PLASTIC` (ccx material kind -52).
#[derive(Debug, Clone)]
pub struct Creep {
    /// The plastic part; without a `*PLASTIC` card a yield stress of zero (ccx creeps.f).
    pub plastic: Plastic,
    pub norton: Norton,
}

/// `*PLASTIC`, Norton `*CREEP` or both on `*ELASTIC, TYPE=ORTHO` or `ENGINEERING CONSTANTS`
/// (ccx material kind -54): orthotropic elasticity with von Mises plasticity and creep.
#[derive(Debug, Clone)]
pub struct OrthotropicPlastic {
    pub elastic: OrthotropicConstants,
    /// The hardening curves, as on [`Plastic`]; a yield stress of zero without plasticity.
    pub isotropic: Vec<HardeningPoint>,
    pub kinematic: Vec<HardeningPoint>,
    pub creep: Option<Norton>,
}

/// `*DEFORMATION PLASTICITY`: the constants of the Ramberg-Osgood law
/// `E eps = sigma + alpha (|sigma| / sigma0)^(n-1) sigma`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RambergOsgood {
    pub youngs_modulus: f64,
    pub poissons_ratio: f64,
    /// `sigma0`.
    pub yield_stress: f64,
    /// `n`.
    pub exponent: f64,
    /// `alpha`.
    pub yield_offset: f64,
}

/// What defines the law of a material: the data of the card that set ccx's material kind
/// (`nelcon(1)`) last. A card that builds on another one (as `*PLASTIC` on `*ELASTIC`) takes
/// the other's data into its own variant.
#[derive(Debug, Clone)]
pub enum LawDefinition {
    /// `*CREEP`.
    Creep(Creep),
    /// `*DEFORMATION PLASTICITY`.
    DeformationPlasticity(RambergOsgood),
    /// `*ELASTIC`: linear elasticity.
    Elastic(Elastic),
    /// `*HYPERELASTIC`.
    Hyperelastic(Hyperelastic),
    /// `*HYPERFOAM`.
    Hyperfoam(Hyperfoam),
    /// `*MOHR COULOMB`.
    MohrCoulomb(MohrCoulomb),
    /// `*PLASTIC` or `*CREEP` on orthotropic `*ELASTIC`.
    OrthotropicPlastic(OrthotropicPlastic),
    /// `*PLASTIC`.
    Plastic(Plastic),
    /// `*USER MATERIAL`.
    User(UserMaterial),
}

impl LawDefinition {
    /// The cards that define the law, for messages.
    pub fn cards(&self) -> &'static str {
        match self {
            LawDefinition::Creep(_) => "*CREEP",
            LawDefinition::DeformationPlasticity(_) => "*DEFORMATION PLASTICITY",
            LawDefinition::Elastic(_) => "*ELASTIC",
            LawDefinition::Hyperelastic(_) => "*HYPERELASTIC",
            LawDefinition::Hyperfoam(_) => "*HYPERFOAM",
            LawDefinition::MohrCoulomb(_) => "*MOHR COULOMB",
            LawDefinition::OrthotropicPlastic(plastic) if plastic.creep.is_some() => {
                "*CREEP on orthotropic *ELASTIC"
            }
            LawDefinition::OrthotropicPlastic(_) => "*PLASTIC on orthotropic *ELASTIC",
            LawDefinition::Plastic(_) => "*PLASTIC without *CREEP",
            LawDefinition::User(_) => "*USER MATERIAL",
        }
    }
}

#[derive(Debug, Clone)]
pub struct Material {
    pub name: String,
    /// `None` until a card defines the law; the reader rejects an element whose material
    /// has none.
    pub law: Option<LawDefinition>,
    pub density: Option<f64>,
    /// `*DEPVAR`: the number of state variables the deck reserves per integration point. A
    /// user material that keeps state needs at least its own count here.
    pub depvar: Option<usize>,
    /// The laws a later card of the material replaced. ccx counts the state variables and
    /// the equivalent plastic strain of a law when it reads its card and keeps both for the
    /// output of the deck, whatever becomes of the law.
    pub replaced: Vec<LawDefinition>,
}

impl Material {
    /// A material with no law and no density yet.
    pub fn new(name: String) -> Self {
        Material {
            name,
            law: None,
            density: None,
            depvar: None,
            replaced: Vec::new(),
        }
    }

    /// Gives the material the law of a card that does not build on the law it has (`None`:
    /// takes its law away).
    pub fn replace_law(&mut self, law: Option<LawDefinition>) {
        self.replaced.extend(std::mem::replace(&mut self.law, law));
    }

    /// The law of the material and the laws it replaced.
    pub fn laws_read(&self) -> impl Iterator<Item = &LawDefinition> {
        self.law.iter().chain(&self.replaced)
    }
}

/// Rectangular material axes (ccx transformatrix.f): columns of `axes` are the local unit
/// vectors e1, e2, e3 in global coordinates.
#[derive(Debug, Clone)]
pub struct Orientation {
    pub name: String,
    pub axes: Axes,
}

/// `*ORIENTATION, SYSTEM=CYLINDRICAL`: local 1 is radial, 2 tangential and 3 axial about the
/// axis through the points a and b. Only a `*COUPLING` and a `*SHELL SECTION` may use it.
#[derive(Debug, Clone, PartialEq)]
pub struct CylindricalOrientation {
    pub name: String,
    pub a: [f64; 3],
    pub b: [f64; 3],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TransformKind {
    /// Local axes from the vectors a and b (e1 along a, e2 in the a-b plane).
    Rectangular,
    /// Axis through the points a and b; local 1 = radial, 2 = tangential, 3 = axial.
    Cylindrical,
}

/// `*TRANSFORM`: local nodal axes for SPCs, concentrated loads and nodal output. Also the
/// local axes of a `*COUPLING` or a `*SHELL SECTION` with an orientation.
#[derive(Debug, Clone, PartialEq)]
pub struct Transform {
    pub kind: TransformKind,
    pub a: [f64; 3],
    pub b: [f64; 3],
}

impl Transform {
    /// Columns are the local unit vectors e1, e2, e3 in global coordinates at `point`
    /// (ccx transformatrix.f).
    pub fn axes_at(&self, point: [f64; 3]) -> Axes {
        match self.kind {
            TransformKind::Rectangular => {
                crate::material::rectangular_axes(self.a, self.b).expect("validated transform")
            }
            TransformKind::Cylindrical => crate::material::cylindrical_axes(self.a, self.b, point),
        }
    }
}

/// The full circle over the wedge of two degrees that stands for it in a deck with
/// axisymmetric elements (ccx `iaxial`).
pub const CIRCLE_TO_WEDGE: f64 = 180.0;

/// Sets keep ccx semantics: input order, duplicates kept.
#[derive(Debug, Default)]
pub struct Model {
    /// Indexed by node id; `None` for unused ids.
    pub nodes: Vec<Option<[f64; 3]>>,
    pub elements: Vec<Element>,
    /// The deck's structural elements by their index in `elements`.
    pub structural_elements: BTreeMap<usize, StructuralElement>,
    /// `OUTPUT=3D`: the `.frd` file shows the solids and expanded nodes of the structural
    /// elements, not the elements on their original nodes (`OUTPUT=2D`). The default in a deck
    /// with shells or beams.
    pub expanded_output: bool,
    /// `SECTION FORCES` on an `*EL FILE` card of any step: the stress block shows the section
    /// forces and moments of beams and trusses on their original nodes (ccx `filab(3)(5:5)`,
    /// which no later card resets).
    pub section_forces: bool,
    pub element_index: HashMap<ElementId, usize>,
    /// The `DCOUP3D` elements by their reference node, which is all they are: they have no
    /// stiffness and no output, so they are kept out of `elements`.
    pub coupling_elements: HashMap<ElementId, NodeId>,
    pub node_sets: HashMap<String, Vec<NodeId>>,
    pub element_sets: HashMap<String, Vec<ElementId>>,
    /// Element-face surfaces: (element, 1-based face), input order, duplicates kept.
    pub surfaces: HashMap<String, Vec<(ElementId, usize)>>,
    /// `*SURFACE, TYPE=NODE`: surfaces of nodes, input order, duplicates kept. ccx keeps them
    /// apart from the element-face surfaces, so one name may stand for one of each.
    pub node_surfaces: HashMap<String, Vec<NodeId>>,
    pub materials: Vec<Material>,
    pub orientations: Vec<Orientation>,
    pub cylindrical_orientations: Vec<CylindricalOrientation>,
    pub transforms: Vec<Transform>,
    /// Index into `transforms` per transformed node (the last `*TRANSFORM` naming it wins).
    pub node_transforms: HashMap<NodeId, usize>,
    pub surface_interactions: Vec<SurfaceInteraction>,
    pub contact_pairs: Vec<ContactPair>,
    pub ties: Vec<Tie>,
    pub kinematic_couplings: Vec<KinematicCoupling>,
    pub distributing_couplings: Vec<DistributingCoupling>,
}

/// `*RIGID BODY`: the nodes move as one body with the reference node and the rotation node.
#[derive(Debug, Clone, PartialEq)]
pub struct RigidBody {
    /// The nodes of `NSET=`, in the order of the set.
    pub nodes: Vec<NodeId>,
    /// `REF NODE=`: its displacement is the translation of the body.
    pub reference: NodeId,
    /// `ROT NODE=`: its DOFs 1 to 3 hold the rotation of the body about the reference node.
    pub rotation: NodeId,
}

impl RigidBody {
    /// The nodes that follow the body: its nodes without the reference and rotation node.
    pub fn followers(&self) -> impl Iterator<Item = NodeId> + '_ {
        let nodes = self.nodes.iter().copied();
        nodes.filter(|&node| node != self.reference && node != self.rotation)
    }
}

/// `*COUPLING` with `*KINEMATIC`: the nodes of the surface follow the reference node as a
/// rigid body in the DOFs listed, by MPCs. What the cards that follow need of it.
#[derive(Debug, Clone, PartialEq)]
pub struct KinematicCoupling {
    /// `REF NODE=`: its displacement is the translation of the surface.
    pub reference: NodeId,
    /// The node made for the card, at the position of the reference node: its DOFs 1 to 3
    /// hold the rotation about the reference node. The DOFs 4 to 6 of the reference node
    /// on `*BOUNDARY` and `*CLOAD` stand for them.
    pub rotation: NodeId,
}

/// `*COUPLING` with `*DISTRIBUTING`: a load on the reference node is spread over the nodes
/// of the surface as forces. It constrains nothing.
#[derive(Debug, Clone, PartialEq)]
pub struct DistributingCoupling {
    /// `REF NODE=`.
    pub reference: NodeId,
    pub reference_position: [f64; 3],
    /// `ORIENTATION=`: the local axes in which the DOFs of a load on the reference node
    /// are read.
    pub orientation: Option<Transform>,
    /// The unit vectors e1, e2, e3 of the surface: the principal axes of its weighted nodes
    /// about their weighted centre.
    pub axes: [[f64; 3]; 3],
    /// The nodes of `SURFACE=`, ascending, each once.
    pub shares: Vec<NodeShare>,
    /// Whether the DOFs 4, 5 and 6 of the reference node are listed under `*DISTRIBUTING`.
    /// A force on its DOFs 1 to 3 is always distributed.
    pub moments: [bool; 3],
}

/// What a node of the surface of a distributing coupling gets of a load on its reference
/// node (ccx `coeffc`).
#[derive(Debug, Clone, PartialEq)]
pub struct NodeShare {
    pub node: NodeId,
    /// Its share of the area of the surface; the shares sum to 1.
    pub weight: f64,
    /// Per global direction, the force on the node for a unit force on the reference node
    /// along e1, e2 and e3.
    pub force: [[f64; 3]; 3],
    /// Per global direction, the force on the node for a unit moment on the reference node
    /// about e1, e2 and e3.
    pub moment: [[f64; 3]; 3],
}

/// `*MPC` MEANROT: the mean rotation of the nodes about an axis through their centre.
#[derive(Debug, Clone, PartialEq)]
pub struct MeanRotation {
    /// The nodes whose mean rotation it is, in the order of the card.
    pub nodes: Vec<NodeId>,
    /// The last node of the card: its coordinates are the direction of the axis and its
    /// DOF 1 holds the mean rotation, an angle.
    pub axis_node: NodeId,
}

/// `*TIE`: the nodes of the slave surface (the first one on the card) are fixed to the master
/// surface by MPCs.
#[derive(Debug, Clone, PartialEq)]
pub struct Tie {
    pub name: String,
    /// A surface of element faces or one of nodes: if both have the name, that of faces.
    pub slave: String,
    pub master: String,
    /// Whether the slave nodes are moved onto the master surface (not with `ADJUST=NO`).
    pub adjust: bool,
    /// `POSITION TOLERANCE=`: the largest distance from the master surface at which a slave
    /// node is tied; `None` for ccx's default.
    pub position_tolerance: Option<f64>,
}

/// `*SURFACE INTERACTION`: a named set of contact properties.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceInteraction {
    pub name: String,
    /// Its `*SURFACE BEHAVIOR`; a contact pair needs one.
    pub behavior: Option<PressureOverclosure>,
    /// Its `*FRICTION`.
    pub friction: Option<Friction>,
}

/// `*FRICTION`: the shear stress a contact point takes while it sticks is `stick_slope` times
/// its tangential displacement, up to `coefficient` times the contact pressure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Friction {
    pub coefficient: f64,
    pub stick_slope: f64,
}

/// `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=`: the contact pressure as a function of the
/// clearance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PressureOverclosure {
    /// The pressure is `slope` times the penetration. Node-to-surface contact rounds the
    /// kink at zero clearance off: `tension` is the tension it lets the pressure go to at a
    /// large clearance (`None`: not given), and a slave node gets a contact element up to
    /// the clearance `clearance` times the root of its area.
    Linear {
        slope: f64,
        tension: Option<f64>,
        clearance: f64,
    },
    /// As `Linear`, but the surfaces also hold together in tension and never slide: the
    /// stick slope of `*FRICTION` holds them in the tangential directions.
    Tied { slope: f64 },
    /// The pressure is `pressure` at zero clearance and a hundredth of it at the clearance
    /// `clearance`, exponential in between and beyond.
    Exponential { clearance: f64, pressure: f64 },
}

/// `*CONTACT PAIR, TYPE=`: how the slave surface is kept out of the master surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactFormulation {
    /// One contact element per slave node.
    NodeToSurface,
    /// One contact element per integration point of the slave faces.
    SurfaceToSurface,
}

/// `*CONTACT PAIR`: the slave surface (the first one on the card) may not penetrate the
/// master surface.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactPair {
    /// Index into `Model::surface_interactions`.
    pub interaction: usize,
    pub formulation: ContactFormulation,
    /// A surface of element faces, or with [`ContactFormulation::NodeToSurface`] one of
    /// nodes: if both have the name, that of nodes.
    pub slave: String,
    pub master: String,
    pub adjust: Option<Adjust>,
}

/// `ADJUST=` on `*CONTACT PAIR`: the slave nodes that are moved onto the master surface
/// before the first step.
#[derive(Debug, Clone, PartialEq)]
pub enum Adjust {
    /// The nodes that are no further from the master surface than this, and all that
    /// penetrate it.
    Distance(f64),
    /// The nodes of this node set.
    NodeSet(String),
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EquationTerm {
    pub node: NodeId,
    pub dof: Dof,
    pub coefficient: f64,
}

/// Linear multi-point constraint Σ cᵢ·uᵢ + constant = 0. The first term is the
/// dependent DOF, which is eliminated from the system (ccx convention).
///
/// The constant is zero for every MPC of the deck. A nonlinear MPC that an iterating step
/// linearises at its current displacements has one: ccx holds it as the value of an extra
/// node at the end of the MPC (nonlinmpc.f).
#[derive(Debug, Clone, PartialEq)]
pub struct Equation {
    pub terms: Vec<EquationTerm>,
    pub constant: f64,
}

impl Equation {
    /// Σ cᵢ·uᵢ = 0.
    pub fn homogeneous(terms: Vec<EquationTerm>) -> Self {
        Equation {
            terms,
            constant: 0.0,
        }
    }

    pub fn dependent(&self) -> &EquationTerm {
        &self.terms[0]
    }

    pub fn independents(&self) -> &[EquationTerm] {
        &self.terms[1..]
    }
}

impl Model {
    /// Whether the contact of the model is node-to-surface. ccx has one formulation for
    /// all pairs of a model, and writes the contact output of the two differently.
    pub fn node_to_surface_contact(&self) -> bool {
        self.contact_pairs
            .iter()
            .any(|pair| pair.formulation == ContactFormulation::NodeToSurface)
    }

    /// The node that holds the rotation of the kinematic coupling with the reference node
    /// `reference`.
    pub fn rotation_node(&self, reference: NodeId) -> Option<NodeId> {
        let mut couplings = self.kinematic_couplings.iter();
        let coupling = couplings.find(|coupling| coupling.reference == reference)?;
        Some(coupling.rotation)
    }

    /// The distributing coupling with the reference node `reference`.
    pub fn distributing_coupling(&self, reference: NodeId) -> Option<&DistributingCoupling> {
        let mut couplings = self.distributing_couplings.iter();
        couplings.find(|coupling| coupling.reference == reference)
    }

    /// Whether `id` is an element of the deck, of any type.
    pub fn has_element(&self, id: ElementId) -> bool {
        self.element_index.contains_key(&id) || self.coupling_elements.contains_key(&id)
    }

    /// Takes the element `id` out of the model and its element sets; the elements after it
    /// move up by one place. Returns its place.
    pub fn remove_element(&mut self, id: ElementId) -> Option<usize> {
        let index = self.element_index.remove(&id)?;
        self.elements.remove(index);
        for place in self.element_index.values_mut() {
            *place -= usize::from(*place > index);
        }
        self.structural_elements =
            shift_after(std::mem::take(&mut self.structural_elements), index);
        for members in self.element_sets.values_mut() {
            members.retain(|&member| member != id);
        }
        Some(index)
    }

    /// Whether the deck has an axisymmetric element, which makes loads, plane sections and
    /// reaction forces those of a wedge ([`CIRCLE_TO_WEDGE`]).
    pub fn axisymmetric(&self) -> bool {
        let mut elements = self.structural_elements.values();
        elements.any(|element| element.spec.family == Family::Axisymmetric)
    }

    /// What ccx divides the concentrated loads and the thicknesses of plane sections of the
    /// deck by: those of the circle become those of the wedge.
    pub fn circle_divisor(&self) -> f64 {
        if self.axisymmetric() {
            CIRCLE_TO_WEDGE
        } else {
            1.0
        }
    }

    /// The structural element with the id `id`.
    pub fn structural_element(&self, id: ElementId) -> Option<&StructuralElement> {
        self.structural_elements.get(self.element_index.get(&id)?)
    }

    /// The layers of the composite shell with the id `id`, from the bottom up; none for any
    /// other element.
    pub fn composite_layers(&self, id: ElementId) -> &[CompositeLayer] {
        let element = self.structural_element(id);
        element.map_or(&[], |element| &element.layers)
    }

    /// The indices of the materials of `element`: one per layer of a composite shell, from the
    /// bottom up. None for an element without a section.
    pub fn materials_of(&self, element: &Element) -> Vec<usize> {
        match self.composite_layers(element.id) {
            [] => element.material.into_iter().collect(),
            layers => layers.iter().map(|layer| layer.material).collect(),
        }
    }

    /// Whether the deck has a shell element.
    pub fn has_shells(&self) -> bool {
        let mut elements = self.structural_elements.values();
        elements.any(|element| element.spec.family == Family::Shell)
    }

    /// Whether `node` is an original node of a structural element.
    pub fn is_original_node(&self, node: NodeId) -> bool {
        let mut elements = self.structural_elements.values();
        elements.any(|element| element.nodes.contains(&node))
    }

    pub fn node(&self, id: NodeId) -> Option<[f64; 3]> {
        self.nodes.get(id).copied().flatten()
    }

    /// Adds a node that is not in the deck, with the next free number (ccx: nk+1).
    pub fn add_node(&mut self, at: [f64; 3]) -> NodeId {
        self.nodes.push(Some(at));
        self.nodes.len() - 1
    }

    /// ccx genmodes.f, at the end of gen3delem.f: gives the elements with incompatible modes
    /// their mode nodes, at the mean of their corners, by ascending element number. Every
    /// other node must have its number by then.
    pub fn add_mode_nodes(&mut self) {
        let mut order: Vec<usize> = (0..self.elements.len()).collect();
        order.sort_by_key(|&index| self.elements[index].id);
        for index in order {
            let spec = self.elements[index].kind.spec();
            if spec.mode_nodes == 0 {
                continue;
            }
            let mut centre = [0.0; 3];
            for &node in self.elements[index].mesh_nodes() {
                let x = self.node(node).expect("validated node");
                for (sum, x) in centre.iter_mut().zip(x) {
                    *sum += x / spec.nodes as f64;
                }
            }
            for _ in 0..spec.mode_nodes {
                let node = self.add_node(centre);
                self.elements[index].nodes.push(node);
            }
        }
    }

    /// Local axes of a node with a `*TRANSFORM` (columns e1, e2, e3 in global coordinates).
    pub fn local_axes(&self, id: NodeId) -> Option<Axes> {
        let transform = &self.transforms[*self.node_transforms.get(&id)?];
        Some(transform.axes_at(self.node(id).unwrap_or_default()))
    }

    /// The material assigned to `element` by its `*SOLID SECTION` (checked by the reader).
    pub fn material_of(&self, element: &Element) -> &Material {
        &self.materials[element.material.expect("validated section")]
    }
}

/// Global components of `axes`·local (local vector given in the axes' coordinates).
pub fn to_global(axes: &Axes, local: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|j| axes[i][j] * local[j]).sum())
}

/// Components of the global vector `global` along the columns of `axes`.
pub fn to_local(axes: &Axes, global: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|j| (0..3).map(|i| axes[i][j] * global[i]).sum())
}

/// A map by element place without the element at `removed`, the places after it moved up by
/// one ([`Model::remove_element`]).
pub fn shift_after<V, M>(map: impl IntoIterator<Item = (usize, V)>, removed: usize) -> M
where
    M: FromIterator<(usize, V)>,
{
    let kept = map.into_iter().filter(|&(index, _)| index != removed);
    kept.map(|(index, value)| (index - usize::from(index > removed), value))
        .collect()
}

/// A displacement DOF: 1, 2 or 3 (x, y, z).
pub type Dof = usize;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NodeOutput {
    Displacement,
    ReactionForce,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Totals {
    No,
    Yes,
    Only,
}

#[derive(Debug, Clone)]
pub struct NodePrint {
    pub set: String,
    pub output: NodeOutput,
    pub totals: Totals,
    /// `GLOBAL=YES`; otherwise transformed nodes print in their local axes.
    pub global: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElementOutput {
    Stress,
    Strain,
    /// PEEQ or PE: the equivalent plastic strain, the first state variable of the law. ccx writes
    /// this one scalar for PEEQ, PE, CE and CEEQ alike (elprints.f).
    EquivalentPlasticStrain,
    /// SDV: all state variables of each integration point ([`crate::material::state_variables`]
    /// of them).
    StateVariables,
    /// COORD: global coordinates of the integration points.
    Coordinates,
    /// CENT: the element's centrifugal speed squared, one row per element.
    Centrifugal,
    /// ELSE: the element's internal energy, one row per element.
    InternalEnergy,
    /// EVOL: the element's volume in the reference configuration, one row per element.
    Volume,
    /// ENER: the internal energy per reference volume at the integration points.
    EnergyDensity,
}

#[derive(Debug, Clone)]
pub struct ElementPrint {
    pub set: String,
    pub output: ElementOutput,
    /// `TOTALS=`: the total over the set, after the rows (`Yes`) or in their place (`Only`).
    /// Only [`ElementOutput::InternalEnergy`] and [`ElementOutput::Volume`] have a total; ccx prints the other outputs the
    /// same whatever the value (printout.f).
    pub totals: Totals,
    /// `GLOBAL=YES`; otherwise elements with an orientation print in their material axes.
    pub global: bool,
}

/// `*SECTION PRINT` SOF/SOM: force and moment statistics over an element-face surface.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SectionPrint {
    pub surface: String,
}

/// What `*CONTACT PRINT` prints per contact element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactOutput {
    /// CDIS: the clearance and the relative tangential displacements.
    Displacement,
    /// CSTR: the contact pressure and the shear stresses.
    Stress,
    /// CELS: the energy of the contact spring.
    SpringEnergy,
    /// CF: the statistics of the contact force of one contact pair (an index into
    /// `Model::contact_pairs`), named on the card by `SLAVE=` and `MASTER=`.
    Force { pair: usize },
}

/// One output of a `*CONTACT PRINT` card: a row per contact element of the model, or the
/// force statistics of a contact pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ContactPrint {
    pub output: ContactOutput,
    /// `TOTALS=`: for [`ContactOutput::SpringEnergy`] the total over the contact elements,
    /// after the rows (`Yes`) or in their place (`Only`). The other outputs have no total:
    /// ccx prints them the same with `Yes` and not at all with `Only` (printout.f).
    pub totals: Totals,
}

/// `.dat` print requests; ccx keeps all requests in one list (prlab) and writes node, element
/// and contact prints in that order, then the section prints in theirs (printout.f, then
/// printoutface.f).
#[derive(Debug, Clone)]
pub enum PrintRequest {
    Node(NodePrint),
    Element(ElementPrint),
    Section(SectionPrint),
    Contact(ContactPrint),
}

/// `.frd` output requests. ccx writes the blocks in a fixed order (DISP, STRESS,
/// TOSTRAIN, FORC, PE, SDV, CONTACT, ERROR), independent of the request order.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FileRequests {
    /// `*NODE FILE` U.
    pub displacement: bool,
    /// `*NODE FILE` RF.
    pub reaction_force: bool,
    /// `GLOBAL=NO` on the card requesting U: transformed nodes are written in local axes.
    pub displacement_local: bool,
    /// `GLOBAL=NO` on the card requesting RF.
    pub reaction_force_local: bool,
    /// `*EL FILE` S.
    pub stress: bool,
    /// `*EL FILE` E.
    pub strain: bool,
    /// `*EL FILE` PEEQ or PE: the equivalent plastic strain (PE block).
    pub equivalent_plastic_strain: bool,
    /// `*EL FILE` SDV: the state variables of the material laws (SDV block).
    pub state_variables: bool,
    /// The stress error estimate (ERROR block): `*EL FILE` ERR, also turned on by S and off
    /// by NOE, label by label (ccx noelfiles.f).
    pub stress_error: bool,
    /// `*CONTACT FILE` CDIS or CSTR: either one asks for the whole CONTACT block.
    pub contact: bool,
}

/// The analysis a step runs: its procedure card.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Procedure {
    #[default]
    Static,
    /// `*VISCO`: a static step in which creep acts, with the creep criterion `CETOL` on the
    /// size of its increments. In a deck without a nonlinear material and without NLGEOM it
    /// is solved as the linear static step, as in ccx.
    Visco,
    /// `*NO ANALYSIS`: nothing is solved, and like ccx the job stops after the step.
    NoAnalysis,
}

/// The rotation axis of a `*DLOAD CENTRIF` load.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RotationAxis {
    /// A point on the axis.
    pub point: [f64; 3],
    /// Unit direction of the axis.
    pub direction: [f64; 3],
}

/// The `*DLOAD CENTRIF` load of an element at the end of a step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Centrifugal {
    /// Rotational speed squared (amplitude applied).
    pub speed_squared: f64,
    pub axis: RotationAxis,
}

/// `*AMPLITUDE`: piecewise linear in time, constant beyond the first and last points (ccx
/// identamta.f).
#[derive(Debug, Clone, PartialEq)]
pub struct Amplitude {
    pub points: Vec<(f64, f64)>,
    /// `TIME=TOTAL TIME`: evaluated at the total time instead of the step time.
    pub total_time: bool,
}

impl Amplitude {
    pub fn value_at(&self, time: f64) -> f64 {
        let (first, last) = (self.points[0], self.points[self.points.len() - 1]);
        if time <= first.0 {
            return first.1;
        }
        if time >= last.0 {
            return last.1;
        }
        let i = self
            .points
            .iter()
            .position(|p| p.0 > time)
            .expect("inside range");
        let ((t0, a0), (t1, a1)) = (self.points[i - 1], self.points[i]);
        a0 + (a1 - a0) * (time - t0) / (t1 - t0)
    }
}

/// The amplitude a load or boundary card applies: `AMPLITUDE=` with its `TIME DELAY=`, or
/// the step's `*STEP, AMPLITUDE=STEP`.
#[derive(Debug, Clone)]
pub struct LoadAmplitude {
    pub amplitude: Arc<Amplitude>,
    /// ccx reads the amplitude this much earlier (tempload.f).
    pub delay: f64,
}

impl PartialEq for LoadAmplitude {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.amplitude, &other.amplitude) && self.delay == other.delay
    }
}

impl LoadAmplitude {
    /// The factor at `step_time` into a step ending, or being at, `total_time`.
    pub fn factor(&self, step_time: f64, total_time: f64) -> f64 {
        let time = if self.amplitude.total_time {
            total_time
        } else {
            step_time
        };
        self.amplitude.value_at(time - self.delay)
    }
}

/// A load or boundary value that follows its amplitude over a nonlinear step: ccx tempload.f
/// applies `value` times the amplitude at the increment's time, without ramping from the
/// value of the previous step.
#[derive(Debug, Clone, PartialEq)]
pub struct AmplitudeValue {
    /// The value as given, without the amplitude.
    pub value: f64,
    pub amplitude: LoadAmplitude,
}

impl AmplitudeValue {
    pub fn at(&self, step_time: f64, total_time: f64) -> f64 {
        self.value * self.amplitude.factor(step_time, total_time)
    }
}

/// The values of a step that follow an amplitude, by load kind.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AmplitudeValues {
    pub prescribed_displacements: BTreeMap<(NodeId, Dof), AmplitudeValue>,
    pub concentrated_loads: BTreeMap<(NodeId, Dof), AmplitudeValue>,
    /// Face pressures per (element, 1-based face).
    pub pressures: BTreeMap<(ElementId, usize), AmplitudeValue>,
    /// Elements whose GRAV or BX/BY/BZ load follows the step's `*STEP, AMPLITUDE=STEP`: it
    /// acts at its end value from the start of the step instead of ramping.
    pub full_gravity: BTreeSet<ElementId>,
    pub full_volume_forces: BTreeSet<ElementId>,
}

/// How a nonlinear step is divided into increments (`*STATIC` and `*STEP INC=`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Incrementation {
    /// The initial increment, in step time; with `direct`, the size of every increment.
    pub initial: f64,
    /// `*STATIC, DIRECT`: fixed increments, no automatic control.
    pub direct: bool,
    /// The smallest and largest automatic increment, in step time (ccx `tmin`, `tmax`).
    pub minimum: f64,
    pub maximum: f64,
    /// `*STEP, INC=`: the most increments the step may take.
    pub max_increments: usize,
    /// The constants of the incrementation in effect for the step (`*CONTROLS`).
    pub controls: Controls,
}

impl Default for Incrementation {
    /// ccx's defaults: one increment of 1, at most 100 increments (steps.f), the bounds of
    /// `*STATIC` without a data line (statics.f).
    fn default() -> Self {
        Incrementation {
            initial: 1.0,
            direct: false,
            minimum: 1e-6,
            maximum: 1e30,
            max_increments: 100,
            controls: Controls::default(),
        }
    }
}

/// The constants of the check and of the automatic incrementation (ccx `ctrl`, defaults of
/// ini_cal.c; `*CONTROLS, PARAMETERS=TIME INCREMENTATION` sets i0 to ia and df to dd). Like
/// ccx's they persist from step to step until changed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Controls {
    /// From this iteration on, a rising residual is divergence (`i0`).
    pub i0: usize,
    /// From this iteration on, the number of iterations to convergence is estimated (`ir`).
    pub ir: usize,
    /// Up to this iteration the residual tolerance is `ran`, after it `rap` (`ip`).
    pub ip: usize,
    /// Most iterations of an increment (`ic`).
    pub ic: usize,
    /// An increment converging in more iterations leaves the size of the next one and the
    /// count of easy increments as they are (`il`); ccx shrinks it by `db` only with contact.
    pub il: usize,
    /// Increments converging in at most this many iterations, twice in a row, make the next
    /// one larger (`ig`).
    pub ig: usize,
    /// Most cutbacks of one increment (`ia`).
    pub ia: usize,
    /// Cutback factor after divergence (`df`).
    pub df: f64,
    /// Cutback factor after too slow convergence (`dc`).
    pub dc: f64,
    /// Size factor of the next increment after more than `il` iterations (`db`), used by ccx
    /// only in contact analyses.
    pub db: f64,
    /// Safety factor of the cutback after the creep criterion `cetol` was exceeded (`da`).
    pub da: f64,
    /// Size factor of the next increment after fast convergence (`dd`).
    pub dd: f64,
    /// Residual tolerance, a fraction of the time-averaged force (`ran`, `rap`).
    pub ran: f64,
    pub rap: f64,
    /// Correction tolerance, a fraction of the largest correction (`can`).
    pub can: f64,
    /// Below this fraction of the time-averaged force, forces count as zero (`ea`); then the
    /// correction tolerance is `cae`.
    pub ea: f64,
    pub cae: f64,
    /// Residual tolerance of the alternative test (`ral`).
    pub ral: f64,
    /// Initial (`qa0`) or fixed (`qau`) time-averaged force, if positive.
    pub qa0: f64,
    pub qau: f64,
    /// `*VISCO, CETOL=`: the largest creep strain error an increment of a `*VISCO` step may
    /// have (ccx `ctrl(40)`); not positive until a `*VISCO` card gives it.
    pub cetol: f64,
    /// The smallest and the largest factor the line search of surface-to-surface contact
    /// scales a correction by (ccx `sminls`, `smaxls`).
    pub line_search: (f64, f64),
}

impl Default for Controls {
    fn default() -> Self {
        Controls {
            i0: 4,
            ir: 8,
            ip: 9,
            ic: 16,
            il: 10,
            ig: 4,
            ia: 5,
            df: 0.25,
            dc: 0.5,
            db: 0.75,
            da: 0.85,
            dd: 1.5,
            ran: 0.005,
            rap: 0.02,
            can: 0.01,
            ea: 1e-5,
            cae: 1e-3,
            ral: 1e-8,
            qa0: 0.0,
            qau: 0.0,
            cetol: -1.0,
            line_search: (0.25, 1.01),
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct Step {
    pub procedure: Procedure,
    /// Step time period of `*STATIC` or `*VISCO` (output time).
    pub time_period: f64,
    /// Geometric nonlinearity (ccx `iperturb(2)=1`): `*STEP, NLGEOM` on this step or an
    /// earlier one. Without it the kinematics are small-strain.
    pub nonlinear_geometry: bool,
    /// The deck has a card that makes every step nonlinear (ccx `iperturb(1)=3`): a material
    /// card other than `*ELASTIC` and `*DENSITY`.
    pub nonlinear_material: bool,
    /// The model has a contact pair (ccx `iperturb(1)=2`, contactpairs.f): the step is solved
    /// by the nonlinear procedure, with the kinematics `nonlinear_geometry` selects.
    pub contact: bool,
    /// Increments of a nonlinear step; unused by a linear one.
    pub incrementation: Incrementation,
    /// SPCs active in the step with their end-of-step values (amplitudes applied).
    pub prescribed_displacements: BTreeMap<(NodeId, Dof), f64>,
    /// `*BOUNDARY,FIXED` DOFs (also in `prescribed_displacements` with value 0, resolved
    /// during analysis): held at the displacement at the end of the given step (1-based;
    /// 0: zero).
    pub fixed_displacements: BTreeMap<(NodeId, Dof), usize>,
    /// The DOFs of original nodes that only a later step uses. ccx ties them to the model in
    /// that step; until then it writes the mean over the thickness for them.
    pub unused_original_dofs: BTreeSet<(NodeId, Dof)>,
    /// The dependent DOFs of the MPCs that ccx makes in a later step only.
    pub later_mpcs: BTreeSet<(NodeId, Dof)>,
    /// Concentrated loads active in the step, end-of-step values (amplitudes applied).
    pub concentrated_loads: BTreeMap<(NodeId, Dof), f64>,
    /// The prescribed displacements and concentrated loads above that follow an amplitude,
    /// for the nonlinear procedure (not FIXED DOFs).
    pub amplitude_values: AmplitudeValues,
    /// Uniform face pressure per (element, 1-based face); positive pushes into the element.
    pub pressures: BTreeMap<(ElementId, usize), f64>,
    /// Gravitational acceleration vector per element (`*DLOAD GRAV`, magnitude times unit direction).
    pub gravity: BTreeMap<ElementId, [f64; 3]>,
    /// Centrifugal load per element (`*DLOAD CENTRIF`), at most one per element.
    pub centrifugal: BTreeMap<ElementId, Centrifugal>,
    /// Force per unit volume per element (`*DLOAD BX/BY/BZ`), not scaled by the density.
    pub volume_forces: BTreeMap<ElementId, [f64; 3]>,
    pub prints: Vec<PrintRequest>,
    pub files: FileRequests,
    /// The `.dat` and `.frd` output is written every this many converged increments, and
    /// for the last increment of the step (ccx jout: one value for the job, set by the last
    /// `FREQUENCY=n` on a print or file card read so far; default 1).
    pub output_frequency: usize,
    /// The surface interactions that `*CHANGE FRICTION` and `*CHANGE SURFACE BEHAVIOR` of
    /// this step or an earlier one have changed, as they hold in this step, by their index in
    /// `Model::surface_interactions`.
    pub changed_interactions: BTreeMap<usize, SurfaceInteraction>,
}

impl Step {
    /// The surface interaction `index` of `model` as it holds in this step.
    pub fn surface_interaction<'a>(
        &'a self,
        model: &'a Model,
        index: usize,
    ) -> &'a SurfaceInteraction {
        self.changed_interactions
            .get(&index)
            .unwrap_or(&model.surface_interactions[index])
    }

    /// Solved by the nonlinear procedure, in increments and iterations (ccx nonlingeo.c),
    /// and not by the direct linear static step.
    pub fn nonlinear(&self) -> bool {
        self.nonlinear_geometry || self.nonlinear_material || self.contact
    }
}

#[cfg(test)]
mod tests {
    use crate::input::{DeckSource, read_deck};

    /// Two elements joined at four nodes, the one with the higher number first in the deck.
    #[test]
    fn mode_nodes_follow_the_highest_node_of_the_deck_by_ascending_element_number() {
        let deck = "*NODE\n1,0,0,0\n2,2,0,0\n3,2,2,0\n4,0,2,0\n5,0,0,2\n6,2,0,2\n7,2,2,2\n\
                    8,0,2,2\n9,0,0,4\n10,2,0,4\n11,2,2,4\n12,0,2,4\n40,9,9,9\n\
                    *ELEMENT,TYPE=C3D8I,ELSET=EALL\n7,5,6,7,8,9,10,11,12\n3,1,2,3,4,5,6,7,8\n\
                    *MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n\
                    *SOLID SECTION,ELSET=EALL,MATERIAL=M\n*STEP\n*STATIC\n*END STEP\n";
        let source = DeckSource::in_memory([("bricks.inp", deck)]);
        let model = read_deck(&source, "bricks.inp", &mut Vec::new())
            .unwrap()
            .model;
        let [upper, lower] = &model.elements[..] else {
            panic!("two elements");
        };
        assert_eq!((lower.id, lower.mode_nodes()), (3, &[41, 42, 43][..]));
        assert_eq!((upper.id, upper.mode_nodes()), (7, &[44, 45, 46][..]));
        assert_eq!(upper.mesh_nodes(), [5, 6, 7, 8, 9, 10, 11, 12]);
        assert_eq!(model.node(42), Some([1.0, 1.0, 1.0]));
        assert_eq!(model.node(44), Some([1.0, 1.0, 3.0]));
    }
}
