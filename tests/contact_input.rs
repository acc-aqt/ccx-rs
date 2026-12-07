//! The contact cards of the reader: `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR`, `*FRICTION`
//! and `*CONTACT PAIR`. What ccx-rs does not handle is an error naming it (ADR 0002).

mod common;

use ccx_rs::Diagnostic;
use common::in_memory::{assert_fails_with, assert_same_results, solve_text, succeeded};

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
            "*CONTACT PAIR needs TYPE=",
            &format!("line {} of type.inp", CONTACT_LINE + 3),
        ],
    );
}

#[test]
fn contact_formulations_other_than_surface_to_surface_are_unsupported() {
    for kind in ["MORTAR", "LINMORTAR", "PGLINMORTAR", "MASSLESS"] {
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
fn the_linear_parameter_of_a_contact_pair_is_unsupported() {
    let pair = PAIR.replace("*CONTACT PAIR", "*CONTACT PAIR,LINEAR");
    assert_fails_with(
        solve_text("param.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
        &["unsupported parameter LINEAR on *CONTACTPAIR"],
    );
}

#[test]
fn small_sliding_on_a_surface_to_surface_pair_has_no_effect_and_warns_as_in_ccx() {
    let plain = succeeded(solve_text(
        "sliding.inp",
        &deck(&format!("{INTERACTION}{PAIR}"), ""),
    ));
    let pair = PAIR.replace("*CONTACT PAIR", "*CONTACT PAIR,SMALL SLIDING");
    let analysis = succeeded(solve_text(
        "sliding.inp",
        &deck(&format!("{INTERACTION}{pair}"), ""),
    ));

    assert_same_results(&analysis, &plain);
    let [warning] = contact_warnings(&analysis)[..] else {
        panic!("expected one warning, got {:?}", analysis.diagnostics);
    };
    for needle in [
        &format!("line {} of sliding.inp", CONTACT_LINE + 3),
        "*CONTACT PAIR: SMALL SLIDING has no effect with TYPE=SURFACE TO SURFACE",
    ] {
        assert!(warning.contains(needle), "{warning}");
    }
}

/// ccx contactprints.f does not know NSET= and warns; it prints every contact element.
#[test]
fn nset_on_contact_print_has_no_effect_and_warns_as_in_ccx() {
    let contact = format!("{INTERACTION}{PAIR}");
    let plain = common::run_deck("nset", &deck(&contact, "*CONTACT PRINT\nCDIS,CSTR\n"));
    // No slave node is in the set BOTTOM.
    let card = "*CONTACT PRINT,NSET=BOTTOM\nCDIS,CSTR\n";
    let run = common::run_deck("nset", &deck(&contact, card));

    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
    assert!(run.dat_text().contains("contact stress"));
    assert_eq!(run.dat_text(), plain.dat_text());
    let warning = (run.stderr.lines())
        .find(|line| line.contains("*CONTACT PRINT"))
        .unwrap_or_else(|| panic!("no warning:\n{}", run.stderr));
    for needle in [
        "*WARNING",
        &format!("line {} of nset.inp", CONTACT_LINE + 7),
        "NSET= has no effect",
        "every contact element",
    ] {
        assert!(warning.contains(needle), "{warning}");
    }
    assert!(!plain.stderr.contains("*CONTACT PRINT"), "{}", plain.stderr);
}

#[test]
fn adjust_takes_a_distance_that_is_not_negative_or_a_defined_node_set() {
    for (value, needle) in [
        ("-0.01", "unsupported negative ADJUST=-0.01"),
        ("NONE", "adjust node set NONE is not defined"),
        ("", "*CONTACTPAIR requires ADJUST="),
    ] {
        let pair = PAIR.replace("*CONTACT PAIR", &format!("*CONTACT PAIR,ADJUST={value}"));
        assert_fails_with(
            solve_text("adjust.inp", &deck(&format!("{INTERACTION}{pair}"), "")),
            &[needle, &format!("line {} of adjust.inp", CONTACT_LINE + 3)],
        );
    }
    for value in ["0.01", "1.e-2", "BOTTOM"] {
        let pair = PAIR.replace("*CONTACT PAIR", &format!("*CONTACT PAIR,ADJUST={value}"));
        assert_check_passes("adjust", &deck(&format!("{INTERACTION}{pair}"), ""));
    }
}

#[test]
fn a_tabular_pressure_overclosure_is_unsupported() {
    let interaction = INTERACTION.replace("LINEAR", "TABULAR");
    assert_fails_with(
        solve_text("behavior.inp", &deck(&format!("{interaction}{PAIR}"), "")),
        &[
            "unsupported PRESSURE-OVERCLOSURE=TABULAR",
            &format!("line {} of behavior.inp", CONTACT_LINE + 1),
        ],
    );
}

/// The warnings of an analysis about `*SURFACE BEHAVIOR` and `*CONTACT PAIR`.
fn contact_warnings(analysis: &ccx_rs::Analysis) -> Vec<&str> {
    analysis
        .diagnostics
        .iter()
        .filter_map(|diagnostic| match diagnostic {
            Diagnostic::Warning(warning) => Some(warning.as_str()),
            Diagnostic::Info(_) => None,
        })
        .filter(|warning| {
            warning.contains("*SURFACE BEHAVIOR") || warning.contains("*CONTACT PAIR")
        })
        .collect()
}

#[test]
fn hard_pressure_overclosure_is_reduced_to_linear_with_a_warning_as_in_ccx() {
    let linear = succeeded(solve_text(
        "hard.inp",
        &deck(&format!("{INTERACTION}{PAIR}"), ""),
    ));
    assert_eq!(contact_warnings(&linear), [""; 0]);
    let interaction = INTERACTION.replace("LINEAR", "HARD");
    let hard = succeeded(solve_text(
        "hard.inp",
        &deck(&format!("{interaction}{PAIR}"), ""),
    ));

    assert_same_results(&hard, &linear);
    let [warning] = contact_warnings(&hard)[..] else {
        panic!("expected one warning, got {:?}", hard.diagnostics);
    };
    for needle in [
        &format!("line {} of hard.inp", CONTACT_LINE + 1),
        "PRESSURE-OVERCLOSURE=HARD is reduced to linear behaviour",
    ] {
        assert!(warning.contains(needle), "{warning}");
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
fn a_behaviour_without_a_positive_slope_takes_50_times_the_youngs_modulus_of_the_first_material() {
    // The first material of the deck is STEEL with E = 210000 (ccx surfacebehaviors.f:
    // 50 * elcon(1,1,1)).
    let explicit = INTERACTION.replace("1.e7", "1.05e7");
    let expected = succeeded(solve_text(
        "slope.inp",
        &deck(&format!("{explicit}{PAIR}"), ""),
    ));
    let rubber = "*MATERIAL,NAME=SOFT\n*ELASTIC\n10.,0.3\n";
    for (interaction, kinds) in [
        (INTERACTION.replace("1.e7\n", ""), 1),
        (INTERACTION.replace("1.e7", "0."), 1),
        (INTERACTION.replace("1.e7", "-1.,3."), 1),
        (INTERACTION.replace("LINEAR\n1.e7\n", "HARD\n"), 2),
        (format!("{rubber}{}", INTERACTION.replace("1.e7\n", "")), 1),
    ] {
        let analysis = succeeded(solve_text(
            "slope.inp",
            &deck(&format!("{interaction}{PAIR}"), ""),
        ));

        assert_same_results(&analysis, &expected);
        let warnings = contact_warnings(&analysis);
        assert_eq!(warnings.len(), kinds, "{warnings:?}");
        let warning = warnings.last().unwrap();
        for needle in [
            "of slope.inp",
            "*SURFACE BEHAVIOR: the slope must be strictly positive",
            "50 times the first elastic constant of the first material is used: 10500000",
        ] {
            assert!(warning.contains(needle), "{warning}");
        }
    }
}

#[test]
fn the_default_slope_needs_a_first_material_that_is_linear_elastic() {
    let rubber = "*MATERIAL,NAME=RUBBER\n*HYPERELASTIC,NEO HOOKE\n1.,0.01\n";
    let text = deck(&format!("{INTERACTION}{PAIR}"), "")
        .replace("1.e7\n", "")
        .replace(
            "*MATERIAL,NAME=STEEL",
            &format!("{rubber}*MATERIAL,NAME=STEEL"),
        );
    assert_fails_with(
        solve_text("first.inp", &text),
        &[
            "*SURFACE BEHAVIOR without a positive slope",
            "the first material of the deck, RUBBER, is not linear elastic",
        ],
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
fn friction_with_a_coefficient_and_a_stick_slope_is_in_scope() {
    let interaction = format!("{INTERACTION}*FRICTION\n0.2,1.e5\n");
    assert_check_passes("friction", &deck(&format!("{interaction}{PAIR}"), ""));
}

#[test]
fn friction_needs_a_surface_interaction_a_data_line_and_no_parameters() {
    assert_fails_with(
        solve_text("orphan.inp", &deck("*FRICTION\n0.2,1.e5\n", "")),
        &["*FRICTION outside *SURFACE INTERACTION"],
    );
    let no_data = format!("{INTERACTION}*FRICTION\n");
    assert_fails_with(
        solve_text("data.inp", &deck(&format!("{no_data}{PAIR}"), "")),
        &["*FRICTION needs a data line: friction coefficient, stick slope"],
    );
    let parameter = format!("{INTERACTION}*FRICTION,TAUMAX=1.\n0.2,1.e5\n");
    assert_fails_with(
        solve_text("parameter.inp", &deck(&format!("{parameter}{PAIR}"), "")),
        &["unsupported parameter TAUMAX on *FRICTION"],
    );
}

#[test]
fn friction_inside_a_step_is_an_error() {
    // ccx takes it there only after *CHANGE FRICTION.
    assert_fails_with(
        solve_text(
            "step.inp",
            &deck(&format!("{INTERACTION}{PAIR}"), "*FRICTION\n0.2,1.e5\n"),
        ),
        &["*FRICTION must be placed before the first *STEP"],
    );
}

const ROUGH: &str = "*FRICTION\n0.2,1.e5\n";

/// The deck with a second step of the cards `step`, after `model` cards.
fn two_step_deck(model: &str, step: &str) -> String {
    let deck = deck(model, "");
    format!("{deck}*STEP\n*STATIC\n{step}*END STEP\n")
}

/// Line number of the first card put into the second step of `two_step_deck` when the model
/// cards are an interaction with friction and a pair.
const SECOND_STEP_LINE: usize = CONTACT_LINE + 16;

#[test]
fn change_friction_in_a_step_is_in_scope() {
    let model = format!("{INTERACTION}{ROUGH}{PAIR}");
    let change = "*CHANGE FRICTION,INTERACTION=SI\n*FRICTION\n0.3,1.e4\n";
    assert_check_passes("change", &two_step_deck(&model, change));
}

#[test]
fn change_friction_needs_a_step_and_a_defined_interaction() {
    let model = format!("{INTERACTION}{ROUGH}{PAIR}");
    let outside = format!("{model}*CHANGE FRICTION,INTERACTION=SI\n");
    assert_fails_with(
        solve_text("outside.inp", &deck(&outside, "")),
        &[
            "*CHANGE FRICTION is only allowed inside a *STEP",
            &format!("line {} of outside.inp", CONTACT_LINE + 7),
        ],
    );
    for (card, needle) in [
        (
            "*CHANGE FRICTION,INTERACTION=OTHER\n",
            "surface interaction OTHER is not defined",
        ),
        (
            "*CHANGE FRICTION\n",
            "*CHANGEFRICTION requires INTERACTION=",
        ),
        (
            "*CHANGE FRICTION,INTERACTION=SI,NAME=X\n",
            "unsupported parameter NAME on *CHANGEFRICTION",
        ),
    ] {
        assert_fails_with(
            solve_text("change.inp", &two_step_deck(&model, card)),
            &[needle, &format!("line {SECOND_STEP_LINE} of change.inp")],
        );
    }
    let data = "*CHANGE FRICTION,INTERACTION=SI\n0.3,1.e4\n";
    assert_fails_with(
        solve_text("data.inp", &two_step_deck(&model, data)),
        &["unexpected data line for *CHANGEFRICTION"],
    );
}

#[test]
fn the_friction_card_of_a_change_is_checked_like_that_of_an_interaction() {
    let model = format!("{INTERACTION}{ROUGH}{PAIR}");
    for (friction, needle) in [
        ("*FRICTION\n", "*FRICTION needs a data line"),
        (
            "*FRICTION\n0.,1.e4\n",
            "friction coefficient must be strictly positive",
        ),
        ("*FRICTION\n0.3\n", "*FRICTION needs a positive stick slope"),
    ] {
        let change = format!("*CHANGE FRICTION,INTERACTION=SI\n{friction}");
        assert_fails_with(
            solve_text("change.inp", &two_step_deck(&model, &change)),
            &[needle, "change.inp"],
        );
    }
}

#[test]
fn a_friction_card_in_a_step_needs_a_change_friction_card_in_that_step() {
    // ccx forgets the *CHANGE FRICTION card at the end of its step (calinput.f).
    let model = format!("{INTERACTION}{ROUGH}{PAIR}");
    let change = "*CHANGE FRICTION,INTERACTION=SI\n*FRICTION\n0.3,1.e4\n";
    let later = format!(
        "{}*STEP\n*STATIC\n{ROUGH}*END STEP\n",
        two_step_deck(&model, change)
    );
    assert_fails_with(
        solve_text("later.inp", &later),
        &["*FRICTION must be placed before the first *STEP"],
    );
}

#[test]
fn change_surface_behavior_in_a_step_is_in_scope() {
    let model = format!("{INTERACTION}{ROUGH}{PAIR}").replace("LINEAR", "TIED");
    let change = "*CHANGE SURFACE BEHAVIOR,INTERACTION=SI\n\
                  *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n";
    assert_check_passes("change", &two_step_deck(&model, change));
}

#[test]
fn change_surface_behavior_needs_a_step_and_a_defined_interaction() {
    let model = format!("{INTERACTION}{ROUGH}{PAIR}");
    let outside = format!("{model}*CHANGE SURFACE BEHAVIOR,INTERACTION=SI\n");
    assert_fails_with(
        solve_text("outside.inp", &deck(&outside, "")),
        &[
            "*CHANGE SURFACE BEHAVIOR is only allowed inside a *STEP",
            &format!("line {} of outside.inp", CONTACT_LINE + 7),
        ],
    );
    for (card, needle) in [
        (
            "*CHANGE SURFACE BEHAVIOR,INTERACTION=OTHER\n",
            "surface interaction OTHER is not defined",
        ),
        (
            "*CHANGE SURFACE BEHAVIOR\n",
            "*CHANGESURFACEBEHAVIOR requires INTERACTION=",
        ),
        (
            "*CHANGE SURFACE BEHAVIOR,INTERACTION=SI,NAME=X\n",
            "unsupported parameter NAME on *CHANGESURFACEBEHAVIOR",
        ),
    ] {
        assert_fails_with(
            solve_text("change.inp", &two_step_deck(&model, card)),
            &[needle, &format!("line {SECOND_STEP_LINE} of change.inp")],
        );
    }
}

#[test]
fn a_changed_interaction_must_suit_the_contact_pairs_that_use_it() {
    let model = format!("{INTERACTION}{PAIR}");
    for (behavior, needle) in [
        (
            "TIED\n1.e7\n",
            "for contact with PRESSURE-OVERCLOSURE=TIED a stick slope using the *FRICTION card \
             is mandatory",
        ),
        (
            "EXPONENTIAL\n0.01,1.\n",
            "PRESSURE-OVERCLOSURE=EXPONENTIAL with TYPE=SURFACE TO SURFACE is not supported",
        ),
        ("TABULAR\n", "unsupported PRESSURE-OVERCLOSURE=TABULAR"),
    ] {
        let change = format!(
            "*CHANGE SURFACE BEHAVIOR,INTERACTION=SI\n\
             *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE={behavior}"
        );
        assert_fails_with(
            solve_text("change.inp", &two_step_deck(&model, &change)),
            &[
                needle,
                &format!("line {} of change.inp", SECOND_STEP_LINE - 1),
            ],
        );
    }
}

#[test]
fn a_surface_behavior_card_in_a_step_needs_a_change_surface_behavior_card_in_that_step() {
    // *CHANGE FRICTION does not open the step for *SURFACE BEHAVIOR.
    let model = format!("{INTERACTION}{ROUGH}{PAIR}");
    let change = "*CHANGE FRICTION,INTERACTION=SI\n\
                  *SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7\n";
    assert_fails_with(
        solve_text("change.inp", &two_step_deck(&model, change)),
        &["*SURFACE BEHAVIOR must be placed before the first *STEP"],
    );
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

#[test]
fn force_statistics_of_a_node_to_surface_pair_are_unsupported() {
    // A linear behaviour needs its tension value with node to surface.
    let interaction = INTERACTION.replace("1.e7\n", "1.e7,1.\n");
    let pair = PAIR.replace("SURFACE TO SURFACE", "NODE TO SURFACE");
    assert!(interaction != INTERACTION && pair != PAIR);
    assert_fails_with(
        solve_text(
            "force.inp",
            &deck(
                &format!("{interaction}{pair}"),
                "*CONTACT PRINT,SLAVE=SLAVE,MASTER=MASTER\nCF\n",
            ),
        ),
        &["*CONTACT PRINT: CF with node-to-surface contact is not supported"],
    );
}
