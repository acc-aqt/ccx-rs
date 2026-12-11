//! `*USER MATERIAL`: ccx's built-in laws, selected by the start of the material name (ccx
//! umat_main.f). No user code is loaded.

use super::MaterialLaw;
use super::abaqus::Abaqus;
use super::abaqus_nl::AbaqusNl;
use super::ciarlet_el::CiarletEl;
use super::lin_iso_el::LinIsoEl;
use super::one_sided::OneSided;
use super::single_crystal::{SingleCrystal, SingleCrystalCreep};
use super::undo_nlgeom::{UndoNlgeomLinEl, UndoNlgeomLinIsoEl};

/// Builds a law from the constants of the card, or says why they do not fit it.
type Build = fn(&[f64]) -> Result<Box<dyn MaterialLaw>, String>;

/// The name prefixes of umat_main.f in the order it tests them (ABAQUSNL before ABAQUS,
/// SINGLE_CRYSTAL_CREEP before SINGLE_CRYSTAL), each with the law ccx-rs has for it. A ticket
/// that adds a law fills in its own line.
const BUILT_IN_LAWS: [(&str, Option<Build>); 16] = [
    (
        "ABAQUSNL",
        Some(|constants| boxed(AbaqusNl::new(constants))),
    ),
    ("ABAQUS", Some(|constants| boxed(Abaqus::new(constants)))),
    ("ANISO_CREEP", None),
    (
        "CIARLET_EL",
        Some(|constants| boxed(CiarletEl::new(constants))),
    ),
    (
        "COMPRESSION_ONLY",
        Some(|constants| boxed(OneSided::compression_only(constants))),
    ),
    ("ELASTIC_FIBER", None),
    ("JOHNSONCOOK", None),
    ("LIN_EL_COROT", None),
    (
        "LIN_ISO_EL",
        Some(|constants| boxed(LinIsoEl::new(constants))),
    ),
    ("IDEAL_GAS", None),
    (
        "SINGLE_CRYSTAL_CREEP",
        Some(|constants| boxed(SingleCrystalCreep::new(constants))),
    ),
    (
        "SINGLE_CRYSTAL",
        Some(|constants| boxed(SingleCrystal::new(constants))),
    ),
    (
        "TENSION_ONLY",
        Some(|constants| boxed(OneSided::tension_only(constants))),
    ),
    ("USER", None),
    (
        "UNDO_NLGEOM_LIN_EL",
        Some(|constants| boxed(UndoNlgeomLinEl::new(constants))),
    ),
    (
        "UNDO_NLGEOM_LIN_ISO_EL",
        Some(|constants| boxed(UndoNlgeomLinIsoEl::new(constants))),
    ),
];

fn boxed<L: MaterialLaw + 'static>(law: Result<L, String>) -> Result<Box<dyn MaterialLaw>, String> {
    law.map(|law| Box::new(law) as Box<dyn MaterialLaw>)
}

/// The built-in law the material name `name` (uppercase) selects, with the `constants` of its
/// `*USER MATERIAL` card. Fails with a message naming the material if the name selects no
/// built-in law, one ccx-rs does not have, or the constants do not fit the law.
pub fn law(name: &str, constants: &[f64]) -> Result<Box<dyn MaterialLaw>, String> {
    let selected = BUILT_IN_LAWS
        .iter()
        .find(|(prefix, _)| name.starts_with(prefix));
    match selected {
        Some((_, Some(build))) => {
            build(constants).map_err(|message| format!("user material {name}: {message}"))
        }
        Some((prefix, None)) => Err(format!(
            "unsupported user material {name}: the built-in law {prefix} is not supported"
        )),
        None => Err(format!(
            "unsupported user material {name}: its name selects no built-in law, and user \
             code is not loaded"
        )),
    }
}
