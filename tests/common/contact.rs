//! What the tests of contact share: the deck the reader tests put their contact cards in,
//! and the constants of the friction decks.

use super::run_deck_with_args;

/// Two unit cubes, the upper one resting on the lower one, with the master surface on the
/// lower one and the node set UNDER of two nodes of the upper one. `{CONTACT}` marks where
/// the tests put their surface and contact cards and `{STEP}` extra step cards.
const TWO_CUBES: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
11,0,0,1
12,1,0,1
13,1,1,1
14,0,1,1
15,0,0,2
16,1,0,2
17,1,1,2
18,0,1,2
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
2,11,12,13,14,15,16,17,18
*NSET,NSET=BOTTOM
1,2,3,4
*NSET,NSET=TOP
15,16,17,18
*NSET,NSET=UNDER
11,12
*BOUNDARY
BOTTOM,1,3
TOP,1,2
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=MASTER
1,S2
{CONTACT}*STEP
*STATIC
{STEP}*BOUNDARY
TOP,3,3,-0.001
*NODE PRINT,NSET=NALL
U
*END STEP
";

/// Line number of the first card put in at `{CONTACT}`.
pub const CONTACT_LINE: usize = 36;

pub fn two_cubes(contact: &str, step: &str) -> String {
    TWO_CUBES
        .replace("{CONTACT}", contact)
        .replace("{STEP}", step)
}

pub fn assert_check_passes(job: &str, deck: &str) {
    let run = run_deck_with_args(job, deck, &["--check"]);
    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
}

/// The friction coefficient and the stick slope of `*FRICTION` in the decks
/// contact_friction_* and contact_n2s_friction_*.
pub const FRICTION_COEFFICIENT: f64 = 0.2;
pub const STICK_SLOPE: f64 = 1.0e5;
/// ccx ends the iterations of an increment once the largest residual force is below 0.5 % of
/// the average force, so that is how well the forces of a converged increment balance.
pub const BALANCE: f64 = 5e-3;
