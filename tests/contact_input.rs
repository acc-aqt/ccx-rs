//! The contact cards of the reader: `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR` and
//! `*CONTACT PAIR`. What ccx-rs does not handle is an error naming it (ADR 0002).

mod common;

use common::in_memory::{assert_fails_with, solve_text};

/// Two unit cubes, the upper one resting on the lower one; `{CONTACT}` marks where the tests
/// put the contact cards and `{STEP}` extra step cards.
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
*BOUNDARY
BOTTOM,1,3
TOP,1,2
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=SLAVE
2,S1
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
const CONTACT_LINE: usize = 36;

const INTERACTION: &str = "\
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
";

const PAIR: &str = "\
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
";

fn deck(contact: &str, step: &str) -> String {
    DECK.replace("{CONTACT}", contact).replace("{STEP}", step)
}

fn assert_check_passes(job: &str, deck: &str) {
    let run = common::run_deck_with_args(job, deck, &["--check"]);
    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
}

#[test]
fn a_surface_to_surface_pair_with_linear_pressure_overclosure_is_in_scope() {
    assert_check_passes("pair", &deck(&format!("{INTERACTION}{PAIR}"), ""));
}

#[test]
fn the_tension_value_and_the_clearance_of_the_linear_behaviour_are_read_and_unused() {
    // ccx uses them for node-to-surface contact only (surfacebehaviors.f).
    let interaction = INTERACTION.replace("1.e7", "1.e7,3.,0.002");
    assert_check_passes("constants", &deck(&format!("{interaction}{PAIR}"), ""));
}

#[test]
fn the_contact_cards_are_read_before_the_steps_wherever_they_stand_among_the_model_cards() {
    // ccx reads all *SURFACE INTERACTION cards before *CONTACT PAIR (keystart.f).
    assert_check_passes("order", &deck(&format!("{PAIR}{INTERACTION}"), ""));
}

#[test]
fn a_contact_pair_without_type_is_an_error_as_in_ccx() {
    let pair = PAIR.replace(",TYPE=SURFACE TO SURFACE", "");
    assert_fails_with(
        solve_text("type.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
        &[
            "*CONTACTPAIR requires TYPE=",
            &format!("line {} of type.inp", CONTACT_LINE + 3),
        ],
    );
}

#[test]
fn contact_formulations_other_than_surface_to_surface_are_unsupported() {
    for kind in [
        "NODE TO SURFACE",
        "MORTAR",
        "LINMORTAR",
        "PGLINMORTAR",
        "MASSLESS",
    ] {
        let pair = PAIR.replace("SURFACE TO SURFACE", kind);
        let stripped = kind.replace(' ', "");
        assert_fails_with(
            solve_text("kind.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
            &[
                &format!("unsupported *CONTACT PAIR TYPE={stripped}"),
                &format!("line {} of kind.inp", CONTACT_LINE + 3),
            ],
        );
    }
}

#[test]
fn contact_pair_parameters_ccx_rs_does_not_handle_are_errors() {
    for parameter in ["SMALL SLIDING", "ADJUST=0.01", "LINEAR"] {
        let pair = PAIR.replace("*CONTACT PAIR", &format!("*CONTACT PAIR,{parameter}"));
        let name = parameter.split('=').next().unwrap().replace(' ', "");
        assert_fails_with(
            solve_text("param.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
            &[&format!("unsupported parameter {name} on *CONTACTPAIR")],
        );
    }
}

#[test]
fn pressure_overclosure_other_than_linear_and_tied_is_unsupported() {
    for kind in ["TABULAR", "EXPONENTIAL", "HARD"] {
        let interaction = INTERACTION.replace("LINEAR", kind);
        assert_fails_with(
            solve_text("behavior.inp", &deck(&format!("{interaction}{PAIR}"), "")),
            &[
                &format!("unsupported PRESSURE-OVERCLOSURE={kind}"),
                &format!("line {} of behavior.inp", CONTACT_LINE + 1),
            ],
        );
    }
}

#[test]
fn a_linear_behaviour_without_a_positive_slope_is_unsupported() {
    // ccx replaces a missing or non-positive slope by a default taken from the first material.
    for interaction in [
        INTERACTION.replace("1.e7\n", ""),
        INTERACTION.replace("1.e7", "0."),
    ] {
        assert_fails_with(
            solve_text("slope.inp", &deck(&format!("{interaction}{PAIR}"), "")),
            &["*SURFACE BEHAVIOR", "slope", "positive"],
        );
    }
}

const TIED: &str = "\
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED
1.e7
*FRICTION
1.e30,1.e6
";

#[test]
fn a_tied_surface_to_surface_pair_with_the_stick_slope_of_friction_is_in_scope() {
    assert_check_passes("tied", &deck(&format!("{TIED}{PAIR}"), ""));
    // The cards of an interaction may stand in either order.
    let friction_first = "\
*SURFACE INTERACTION,NAME=SI
*FRICTION
1.e30,1.e6
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED
1.e7
";
    assert_check_passes("order", &deck(&format!("{PAIR}{friction_first}"), ""));
}

#[test]
fn a_tied_pair_without_friction_is_an_error_as_in_ccx() {
    // ccx stops in springforc_f2f.f: "a stick slope using the *FRICTION card is mandatory".
    let tied = TIED.replace("*FRICTION\n1.e30,1.e6\n", "");
    assert_fails_with(
        solve_text("stick.inp", &deck(&format!("{tied}{PAIR}"), "")),
        &[
            "PRESSURE-OVERCLOSURE=TIED",
            "a stick slope using the *FRICTION card is mandatory",
            &format!("line {} of stick.inp", CONTACT_LINE + 3),
        ],
    );
}

#[test]
fn a_tied_node_to_surface_pair_is_an_error() {
    let pair = PAIR.replace("SURFACE TO SURFACE", "NODE TO SURFACE");
    assert_fails_with(
        solve_text("tied.inp", &deck(&format!("{TIED}{pair}"), "")),
        &[
            "PRESSURE-OVERCLOSURE=TIED needs TYPE=SURFACE TO SURFACE",
            &format!("line {} of tied.inp", CONTACT_LINE + 5),
        ],
    );
}

#[test]
fn friction_with_a_behaviour_other_than_tied_is_unsupported() {
    let sliding = format!("{INTERACTION}*FRICTION\n0.2,1.e5\n");
    assert_fails_with(
        solve_text("sliding.inp", &deck(&format!("{sliding}{PAIR}"), "")),
        &[
            "*FRICTION with a PRESSURE-OVERCLOSURE other than TIED is not supported",
            &format!("line {} of sliding.inp", CONTACT_LINE + 5),
        ],
    );
}

#[test]
fn a_friction_card_needs_an_interaction_a_positive_coefficient_and_a_positive_stick_slope() {
    assert_fails_with(
        solve_text("orphan.inp", &deck("*FRICTION\n1.e30,1.e6\n", "")),
        &["*FRICTION outside *SURFACE INTERACTION"],
    );
    // ccx: "friction coefficient must be strictly positive".
    let cases = [
        (
            "0.,1.e6\n",
            "friction coefficient must be strictly positive",
        ),
        // ccx replaces a stick slope that is not positive by a default from the first material.
        ("1.e30,0.\n", "stick slope"),
        ("1.e30\n", "stick slope"),
        ("", "needs a data line"),
    ];
    for (data, needle) in cases {
        let tied = TIED.replace("1.e30,1.e6\n", data);
        assert_fails_with(
            solve_text("friction.inp", &deck(&format!("{tied}{PAIR}"), "")),
            &["*FRICTION", needle],
        );
    }
}

#[test]
fn every_line_of_a_friction_card_is_checked_as_in_ccx() {
    let tied = TIED.replace("1.e30,1.e6\n", "0.,0.\n1.e30,1.e6\n");
    assert_fails_with(
        solve_text("lines.inp", &deck(&format!("{tied}{PAIR}"), "")),
        &["friction coefficient must be strictly positive"],
    );
}

#[test]
fn a_surface_behavior_needs_a_surface_interaction_and_a_pressure_overclosure() {
    let behavior = "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n";
    assert_fails_with(
        solve_text("orphan.inp", &deck(behavior, "")),
        &["*SURFACE BEHAVIOR outside *SURFACE INTERACTION"],
    );
    let interaction = INTERACTION.replace(",PRESSURE-OVERCLOSURE=LINEAR", "");
    assert_fails_with(
        solve_text("none.inp", &deck(&interaction, "")),
        &["*SURFACEBEHAVIOR requires PRESSURE-OVERCLOSURE="],
    );
}

#[test]
fn a_contact_pair_must_name_a_defined_interaction_with_a_behaviour_and_two_surfaces() {
    let cases = [
        (
            PAIR.replace("=SI,", "=OTHER,"),
            "surface interaction OTHER is not defined",
        ),
        (
            PAIR.replace("SLAVE,", "NONE,"),
            "surface NONE is not defined",
        ),
        (
            PAIR.replace(",MASTER", ",NONE"),
            "surface NONE is not defined",
        ),
        (PAIR.replace("SLAVE,MASTER\n", ""), "needs a data line"),
    ];
    for (pair, needle) in cases {
        assert_fails_with(
            solve_text("names.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
            &[needle],
        );
    }
    let bare = "*SURFACE INTERACTION,NAME=SI\n";
    assert_fails_with(
        solve_text("bare.inp", &deck(&format!("{bare}{PAIR}"), "")),
        &["surface interaction SI has no *SURFACE BEHAVIOR"],
    );
}

#[test]
fn a_second_contact_pair_is_unsupported() {
    let pair = format!("{PAIR}MASTER,SLAVE\n");
    assert_fails_with(
        solve_text("two.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
        &["more than one contact pair is not supported"],
    );
}

#[test]
fn contact_cards_inside_a_step_are_errors() {
    for (card, keyword) in [
        (PAIR, "*CONTACT PAIR"),
        ("*FRICTION\n1.e30,1.e6\n", "*FRICTION"),
        ("*SURFACE INTERACTION,NAME=LATE\n", "*SURFACE INTERACTION"),
        (
            "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n",
            "*SURFACE BEHAVIOR",
        ),
    ] {
        assert_fails_with(
            solve_text("step.inp", &deck(INTERACTION, card)),
            &[
                &format!("{keyword} must be placed before the first *STEP"),
                &format!("line {} of step.inp", CONTACT_LINE + 5),
            ],
        );
    }
}

#[test]
fn contact_keywords_outside_the_scope_stay_unsupported_keywords() {
    for (card, keyword) in [
        (
            "*CLEARANCE,MASTER=MASTER,SLAVE=SLAVE,VALUE=0.1\n",
            "*CLEARANCE",
        ),
        ("*CONTACT DAMPING\n0.1\n", "*CONTACTDAMPING"),
    ] {
        assert_fails_with(
            solve_text(
                "scope.inp",
                &deck(&format!("{INTERACTION}{card}{PAIR}"), ""),
            ),
            &[&format!("unsupported keyword {keyword}")],
        );
    }
}

#[test]
fn a_contact_pair_in_a_deck_with_a_visco_step_is_unsupported() {
    let deck = deck(&format!("{INTERACTION}{PAIR}"), "")
        .replace("*STATIC\n", "*VISCO,CETOL=1.e-4\n1.,1.\n");
    assert_fails_with(
        solve_text("visco.inp", &deck),
        &["*CONTACT PAIR in a deck with a *VISCO step is not supported"],
    );
}
