//! The cards of node-to-surface contact in the reader: `*SURFACE, TYPE=NODE`,
//! `*CONTACT PAIR, TYPE=NODE TO SURFACE` and the pressure-overclosures it takes. What ccx-rs
//! does not handle is an error naming it (ADR 0002).

mod common;

use common::in_memory::{assert_fails_with, solve_text};

/// Two unit cubes, the upper one resting on the lower one; `{CONTACT}` marks where the tests
/// put the surface and contact cards.
const DECK: &str = "\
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
*BOUNDARY
TOP,3,3,-0.001
*NODE PRINT,NSET=NALL
U
*END STEP
";

/// Line number of the first card put in at `{CONTACT}`.
const CONTACT_LINE: usize = 36;

const SLAVE: &str = "\
*SURFACE,NAME=SLAVE,TYPE=NODE
UNDER
13
14
";

const INTERACTION: &str = "\
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7,3.
";

const PAIR: &str = "\
*CONTACT PAIR,INTERACTION=SI,TYPE=NODE TO SURFACE
SLAVE,MASTER
";

fn deck(contact: &str) -> String {
    DECK.replace("{CONTACT}", contact)
}

fn assert_check_passes(job: &str, deck: &str) {
    let run = common::run_deck_with_args(job, deck, &["--check"]);
    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
}

#[test]
fn a_node_to_surface_pair_with_a_slave_surface_of_nodes_and_node_sets_is_in_scope() {
    assert_check_passes("n2s", &deck(&format!("{SLAVE}{INTERACTION}{PAIR}")));
}

#[test]
fn a_node_to_surface_pair_takes_a_slave_surface_of_element_faces() {
    let slave = "*SURFACE,NAME=SLAVE\n2,S1\n";
    assert_check_passes("faces", &deck(&format!("{slave}{INTERACTION}{PAIR}")));
}

#[test]
fn the_clearance_constant_of_the_linear_behaviour_is_read() {
    let interaction = INTERACTION.replace("1.e7,3.", "1.e7,3.,0.002");
    assert_check_passes("c0", &deck(&format!("{SLAVE}{interaction}{PAIR}")));
}

#[test]
fn an_exponential_pressure_overclosure_is_in_scope_for_node_to_surface() {
    let interaction = INTERACTION
        .replace("LINEAR", "EXPONENTIAL")
        .replace("1.e7,3.", "1.e-4,10.");
    assert_check_passes("exp", &deck(&format!("{SLAVE}{interaction}{PAIR}")));
}

#[test]
fn the_constants_of_the_exponential_behaviour_are_checked_as_in_ccx() {
    for (data, needle) in [
        ("0.,10.\n", "c0 must exceed zero"),
        ("1.e-4,-1.\n", "p0 must not be smaller than zero"),
        ("", "needs one data line: c0, p0"),
    ] {
        let interaction = INTERACTION
            .replace("LINEAR", "EXPONENTIAL")
            .replace("1.e7,3.\n", data);
        assert_fails_with(
            solve_text("exp.inp", &deck(&format!("{SLAVE}{interaction}{PAIR}"))),
            &["*SURFACE BEHAVIOR", needle],
        );
    }
}

#[test]
fn an_exponential_pressure_overclosure_with_surface_to_surface_is_unsupported() {
    let interaction = INTERACTION
        .replace("LINEAR", "EXPONENTIAL")
        .replace("1.e7,3.", "1.e-4,10.");
    let slave = "*SURFACE,NAME=SLAVE\n2,S1\n";
    let pair = PAIR.replace("NODE TO SURFACE", "SURFACE TO SURFACE");
    assert_fails_with(
        solve_text("exp.inp", &deck(&format!("{slave}{interaction}{pair}"))),
        &["PRESSURE-OVERCLOSURE=EXPONENTIAL with TYPE=SURFACE TO SURFACE is not supported"],
    );
}

#[test]
fn a_linear_behaviour_without_a_tension_value_is_unsupported_for_node_to_surface() {
    // ccx takes the first constant of the first material over 70000 then.
    for data in ["1.e7", "1.e7,0."] {
        let interaction = INTERACTION.replace("1.e7,3.", data);
        assert_fails_with(
            solve_text("tension.inp", &deck(&format!("{SLAVE}{interaction}{PAIR}"))),
            &[
                "node-to-surface contact needs the tension value",
                "ccx's default is not supported",
                &format!("line {} of tension.inp", CONTACT_LINE + 7),
            ],
        );
    }
}

#[test]
fn a_contact_pair_without_type_is_an_error_as_in_ccx() {
    // ccx 2.24 stops with "no TYPE specified" (contactpairs.f): the card has no default.
    let pair = PAIR.replace(",TYPE=NODE TO SURFACE", "");
    assert_fails_with(
        solve_text("type.inp", &deck(&format!("{SLAVE}{INTERACTION}{pair}"))),
        &[
            "*CONTACT PAIR needs TYPE=",
            "ccx 2.24 has no default",
            &format!("line {} of type.inp", CONTACT_LINE + 7),
        ],
    );
}

#[test]
fn a_surface_of_nodes_takes_one_node_or_node_set_per_line() {
    for (surface, needle) in [
        (
            "*SURFACE,NAME=SLAVE,TYPE=NODE\n11,12\n",
            "only one entry per line",
        ),
        (
            "*SURFACE,NAME=SLAVE,TYPE=NODE\nNONE\n",
            "node set NONE has not been defined yet",
        ),
        (
            "*SURFACE,NAME=SLAVE,TYPE=NODE\n99\n",
            "node 99 in surface SLAVE is not defined",
        ),
        (
            "*SURFACE,NAME=SLAVE,TYPE=CUTTING PLANE\n11\n",
            "unsupported *SURFACE TYPE=CUTTINGPLANE",
        ),
    ] {
        assert_fails_with(
            solve_text("nodes.inp", &deck(&format!("{surface}{INTERACTION}{PAIR}"))),
            &[needle],
        );
    }
}

#[test]
fn a_surface_of_nodes_is_no_master_surface_and_no_slave_surface_of_surface_to_surface() {
    let nodal_master = "*SURFACE,NAME=NODES,TYPE=NODE\nBOTTOM\n";
    let pair = PAIR.replace(",MASTER", ",NODES");
    assert_fails_with(
        solve_text(
            "master.inp",
            &deck(&format!("{SLAVE}{nodal_master}{INTERACTION}{pair}")),
        ),
        &["master surface NODES is not a surface of element faces"],
    );
    let pair = PAIR.replace("NODE TO SURFACE", "SURFACE TO SURFACE");
    assert_fails_with(
        solve_text("slave.inp", &deck(&format!("{SLAVE}{INTERACTION}{pair}"))),
        &["slave surface SLAVE is not a surface of element faces"],
    );
}

#[test]
fn adjust_and_small_sliding_are_unsupported_for_node_to_surface() {
    for (parameter, needle) in [
        (
            ",ADJUST=0.01",
            "ADJUST= with TYPE=NODE TO SURFACE is not supported",
        ),
        (
            ",SMALL SLIDING",
            "SMALL SLIDING with TYPE=NODE TO SURFACE is not supported",
        ),
    ] {
        let pair = PAIR.replace("\nSLAVE", &format!("{parameter}\nSLAVE"));
        assert_fails_with(
            solve_text("pair.inp", &deck(&format!("{SLAVE}{INTERACTION}{pair}"))),
            &[needle, &format!("line {} of pair.inp", CONTACT_LINE + 7)],
        );
    }
}

#[test]
fn a_deck_with_both_formulations_is_unsupported() {
    // ccx solves every pair with the formulation of the last card.
    let faces = "*SURFACE,NAME=FACES\n2,S1\n";
    let other = "*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE\nFACES,MASTER\n";
    assert_fails_with(
        solve_text(
            "mixed.inp",
            &deck(&format!("{SLAVE}{faces}{INTERACTION}{PAIR}{other}")),
        ),
        &[
            "*CONTACT PAIR cards with different TYPE= in one deck are not supported",
            &format!("line {} of mixed.inp", CONTACT_LINE + 11),
        ],
    );
}

#[test]
fn a_tied_behaviour_is_unsupported_for_node_to_surface() {
    let tied = "*SURFACE INTERACTION,NAME=SI\n\
                *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED\n1.e7\n\
                *FRICTION\n1.e30,1.e6\n";
    assert_fails_with(
        solve_text("tied.inp", &deck(&format!("{SLAVE}{tied}{PAIR}"))),
        &["PRESSURE-OVERCLOSURE=TIED needs TYPE=SURFACE TO SURFACE"],
    );
}

#[test]
fn friction_is_in_scope_for_node_to_surface_with_either_pressure_overclosure() {
    let friction = "*FRICTION\n0.2,1.e5\n";
    let linear = format!("{INTERACTION}{friction}");
    assert_check_passes("linear", &deck(&format!("{SLAVE}{linear}{PAIR}")));
    let exponential = "*SURFACE INTERACTION,NAME=SI\n\
                       *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=EXPONENTIAL\n0.01,10.\n";
    let exponential = format!("{exponential}{friction}");
    assert_check_passes("exponential", &deck(&format!("{SLAVE}{exponential}{PAIR}")));
}
