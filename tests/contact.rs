//! Surface-to-surface penalty contact through the in-process entry point.

mod common;

use common::in_memory::{solve_stored_deck, solve_text, succeeded};

/// The contact patch test: a block of 3x3 C3D8 elements pressed with the pressure 100 onto a
/// block of 2x2, both 1 x 1 x 0.5 of the same material (E = 210000) and free to widen. The
/// pressure crosses the non-matching meshes as it is: the stress is uniaxial and uniform, and
/// the blocks close in on each other by the pressure over the slope 1e7 of the
/// pressure-overclosure.
#[test]
fn a_uniform_pressure_crosses_two_non_matching_meshes_unchanged() {
    let analysis = succeeded(solve_stored_deck("contact_c3d8_nonmatching"));

    let iterations: Vec<usize> = analysis.attempts.iter().map(|a| a.iterations).collect();
    assert_eq!(iterations, [2]);
    let result = &analysis.steps[0].result;
    assert_eq!(result.integration_points.len(), 4 + 9);
    for point in result.integration_points.iter().flatten() {
        let expected = [0.0, 0.0, -100.0, 0.0, 0.0, 0.0];
        for (actual, expected) in point.stress.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-6, "{:?}", point.stress);
        }
    }
    // Node 132 is a corner of the loaded face, at (1, 1, 1).
    let shortening = 2.0 * 100.0 * 0.5 / 210000.0;
    let overclosure = 100.0 / 1e7;
    let top = result.displacements[132][2];
    assert!(
        (top + shortening + overclosure).abs() < 1e-11,
        "{top:e} vs {:e}",
        -shortening - overclosure
    );
}

/// In the same patch test every contact element carries the pressure 100 at the clearance
/// -100 / 1e7, and the springs together hold half the pressure times the overclosure on the
/// contact area 1.
#[test]
fn the_contact_elements_of_the_patch_test_carry_the_uniform_pressure() {
    let analysis = succeeded(solve_stored_deck("contact_c3d8_nonmatching"));

    let contact = &analysis.steps[0].result.contact;
    assert!(!contact.is_empty());
    for element in contact {
        assert!((101..=109).contains(&element.element), "{element:?}");
        assert_eq!(element.face, 1);
        assert!((element.pressure - 100.0).abs() < 1e-6, "{element:?}");
        assert!((element.clearance + 1e-5).abs() < 1e-13, "{element:?}");
        assert_eq!((element.slip, element.shear), ([0.0; 2], [0.0; 2]));
    }
    let energy: f64 = contact.iter().map(|element| element.energy).sum();
    assert!((energy - 0.5 * 100.0 * 1e-5).abs() < 1e-10, "{energy:e}");
}

/// The deck whose contact opens over a part of the surface, on a ten times steeper
/// pressure-overclosure, ends its step with contact elements in tension: a second increment
/// of a millionth of the step follows, as in ccx, and both are written.
#[test]
fn a_step_that_ends_with_contact_in_tension_is_followed_by_a_zero_size_increment() {
    let analysis = succeeded(solve_stored_deck("contact_tension_at_step_end"));

    let attempts: Vec<(usize, usize, f64)> = analysis
        .attempts
        .iter()
        .map(|a| (a.increment, a.iterations, a.increment_time))
        .collect();
    assert_eq!(attempts, [(1, 32, 1.0), (2, 11, 1e-6)]);
}

/// The same deck under NLGEOM and a hundred times the pressure: in iteration 51 the residual
/// is above its smallest so far while the number of contact elements has stopped changing
/// and the corrections are small. ccx 2.24 removes contact elements at random there (40
/// become 33) and iterates on; ccx-rs reattempts the increment at the same size.
#[test]
fn iterations_stuck_with_a_stable_number_of_contact_elements_are_reattempted() {
    let path = common::repo_path("tests/decks/contact_partial_opening.inp");
    let deck = std::fs::read_to_string(path).unwrap();
    for changed in ["*STEP\n", ",P4,20.\n"] {
        assert!(deck.contains(changed));
    }
    let deck = deck
        .replace("*STEP\n", "*STEP,NLGEOM\n")
        .replace(",P4,20.\n", ",P4,2000.\n");

    let analysis = succeeded(solve_text("job.inp", &deck));

    let attempts: Vec<(usize, usize, bool, f64)> = analysis.attempts[..2]
        .iter()
        .map(|a| (a.attempt, a.iterations, a.converged, a.increment_time))
        .collect();
    assert_eq!(attempts[0], (1, 51, false, 1.0));
    assert_eq!((attempts[1].0, attempts[1].3), (2, 1.0));
}

/// Three unit cubes of E = 210000 on top of each other, free to widen, the top pressed down by
/// 0.001. `{PAIRS}` marks the contact pair cards between them.
const STACK: &str = "\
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
21,0,0,2
22,1,0,2
23,1,1,2
24,0,1,2
25,0,0,3
26,1,0,3
27,1,1,3
28,0,1,3
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
2,11,12,13,14,15,16,17,18
3,21,22,23,24,25,26,27,28
*BOUNDARY
1,1,3
2,2,3
3,3,3
4,3,3
11,1,2
12,2,2
21,1,2
22,2,2
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=LOWER_SLAVE
2,S1
*SURFACE,NAME=LOWER_MASTER
1,S2
*SURFACE,NAME=UPPER_SLAVE
3,S1
*SURFACE,NAME=UPPER_MASTER
2,S2
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
{PAIRS}*STEP
*STATIC
*BOUNDARY
25,3,3,-0.001
26,3,3,-0.001
27,3,3,-0.001
28,3,3,-0.001
*END STEP
";

/// Two contact pairs with one surface interaction act as two springs in series with the
/// three cubes: the pressure is the shortening over the sum of the compliances, in every
/// contact element of both pairs.
#[test]
fn two_contact_pairs_share_one_surface_interaction() {
    let pressure = 0.001 / (3.0 / 210000.0 + 2.0 / 1e7);
    let one_card = "\
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
LOWER_SLAVE,LOWER_MASTER
UPPER_SLAVE,UPPER_MASTER
";
    let two_cards = "\
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
LOWER_SLAVE,LOWER_MASTER
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
UPPER_SLAVE,UPPER_MASTER
";
    for pairs in [one_card, two_cards] {
        let analysis = succeeded(solve_text("stack.inp", &STACK.replace("{PAIRS}", pairs)));

        let contact = &analysis.steps[0].result.contact;
        let slave_elements: Vec<usize> = contact.iter().map(|element| element.element).collect();
        let (lower, upper) = (
            slave_elements.iter().filter(|&&e| e == 2).count(),
            slave_elements.iter().filter(|&&e| e == 3).count(),
        );
        assert!(lower > 0 && lower == upper, "{slave_elements:?}");
        assert!(slave_elements.is_sorted(), "{slave_elements:?}");
        for element in contact {
            assert!(
                (element.pressure - pressure).abs() < 1e-6 * pressure,
                "{element:?} vs {pressure}"
            );
        }
    }
}

/// Two unit cubes of E = 210000, free to widen, the lower face of the upper one at the height
/// `{Z}` above the lower one (1 is touching); its top is pressed down by 0.001. `{ADJUST}`
/// marks the parameters of the contact pair and `{MODEL}` further model cards.
const CUBES_APART: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
11,0,0,{Z}
12,1,0,{Z}
13,1,1,{Z}
14,0,1,{Z}
15,0,0,2
16,1,0,2
17,1,1,2
18,0,1,2
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
2,11,12,13,14,15,16,17,18
*NSET,NSET=LOWER_FACE
11,12,13,14
*NSET,NSET=ELSEWHERE
1,2,3,4,15,16,17,18
*BOUNDARY
1,1,3
2,2,3
3,3,3
4,3,3
11,1,2
12,2,2
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=SLAVE
2,S1
*SURFACE,NAME=MASTER
1,S2
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e7
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE{ADJUST}
SLAVE,MASTER
*STEP
*STATIC
*BOUNDARY
15,3,3,-0.001
16,3,3,-0.001
17,3,3,-0.001
18,3,3,-0.001
*END STEP
";

fn cubes_apart(z: &str, adjust: &str) -> String {
    CUBES_APART.replace("{Z}", z).replace("{ADJUST}", adjust)
}

/// The pressure between the two cubes when the upper one has been moved onto the lower one
/// without strain: two cubes of height 1 and the contact spring in series, shortened by 0.001.
const PRESSURE_OF_ADJUSTED_CUBES: f64 = 0.001 / (2.0 / 210000.0 + 1.0 / 1e7);

fn assert_uniform_contact_pressure(analysis: &ccx_rs::Analysis, pressure: f64) {
    let contact = &analysis.steps[0].result.contact;
    assert!(!contact.is_empty());
    for element in contact {
        assert!(
            (element.pressure - pressure).abs() < 1e-6 * pressure,
            "{element:?} vs {pressure}"
        );
    }
}

#[test]
fn adjust_with_a_distance_moves_the_slave_nodes_within_it_onto_the_master_surface() {
    let analysis = succeeded(solve_text(
        "adjust.inp",
        &cubes_apart("1.004", ",ADJUST=0.005"),
    ));

    assert_uniform_contact_pressure(&analysis, PRESSURE_OF_ADJUSTED_CUBES);
}

#[test]
fn adjust_with_a_distance_leaves_the_slave_nodes_further_away_where_they_are() {
    let analysis = succeeded(solve_text(
        "adjust.inp",
        &cubes_apart("1.004", ",ADJUST=0.003"),
    ));

    let result = &analysis.steps[0].result;
    assert!(result.contact.is_empty(), "{:?}", result.contact);
    for (node, moved) in result.displacements.iter().enumerate().skip(11).take(4) {
        assert!((moved[2] + 0.001).abs() < 1e-12, "node {node}: {moved:?}");
    }
}

#[test]
fn adjust_moves_the_slave_nodes_that_penetrate_the_master_surface_whatever_the_distance() {
    let analysis = succeeded(solve_text(
        "adjust.inp",
        &cubes_apart("0.996", ",ADJUST=0."),
    ));

    assert_uniform_contact_pressure(&analysis, PRESSURE_OF_ADJUSTED_CUBES);
}

#[test]
fn adjust_with_a_node_set_moves_the_slave_nodes_of_the_set_however_far_they_are() {
    let analysis = succeeded(solve_text(
        "adjust.inp",
        &cubes_apart("1.3", ",ADJUST=LOWER_FACE"),
    ));

    assert_uniform_contact_pressure(&analysis, PRESSURE_OF_ADJUSTED_CUBES);
}

#[test]
fn adjust_with_a_node_set_leaves_the_slave_nodes_outside_the_set_where_they_are() {
    let analysis = succeeded(solve_text(
        "adjust.inp",
        &cubes_apart("1.004", ",ADJUST=ELSEWHERE"),
    ));

    let result = &analysis.steps[0].result;
    assert!(result.contact.is_empty(), "{:?}", result.contact);
    for node in [1, 2, 3, 4, 15, 16, 17, 18] {
        let expected = if node > 10 { -0.001 } else { 0.0 };
        let moved = result.displacements[node][2];
        assert!((moved - expected).abs() < 1e-12, "node {node}: {moved:e}");
    }
}

/// The nodes of the node set `name` of a stored deck.
fn node_set(deck: &str, name: &str) -> Vec<usize> {
    let path = common::repo_path(&format!("tests/decks/{deck}.inp"));
    let text = std::fs::read_to_string(path).unwrap();
    let header = format!("*NSET,NSET={name}\n");
    let start = text.find(&header).expect("the node set") + header.len();
    text[start..]
        .lines()
        .take_while(|line| !line.starts_with('*'))
        .flat_map(|line| line.split(','))
        .filter(|field| !field.trim().is_empty())
        .map(|field| field.trim().parse().unwrap())
        .collect()
}

/// What the deck contact_friction_block gives at the end of step `step` (from 1): the force
/// along x that holds the top of the block, the force along x the contact elements take
/// from the block, and the contact elements.
fn friction_block(step: usize) -> (f64, f64, Vec<ccx_rs::ContactElementResult>) {
    let analysis = succeeded(solve_stored_deck("contact_friction_block"));
    let result = &analysis.steps[step - 1].result;
    let top = node_set("contact_friction_block", "UPTOP");
    let holding: f64 = top.iter().map(|&node| result.forces[node][0]).sum();
    // The master normal is +z, so the first tangent is the x axis.
    let contact: f64 = (result.contact.iter())
        .map(|element| element.shear[0] * element.area)
        .sum();
    (holding, contact, result.contact.clone())
}

/// The normal force of contact_friction_block: the pressure 100 on the top of area 1.
const NORMAL_FORCE: f64 = 100.0;
const FRICTION_COEFFICIENT: f64 = 0.2;
const STICK_SLOPE: f64 = 1.0e5;
/// ccx ends the iterations of an increment once the largest residual force is below 0.5 % of
/// the average force, so that is how well the forces of a converged increment balance.
const BALANCE: f64 = 5e-3;

/// A block pressed onto a base and pulled sideways by less than friction can hold sticks:
/// the shear stress of every contact point is the stick slope times its tangential
/// displacement and below the friction coefficient times its pressure, and together the
/// points hold what pulls at the top of the block.
#[test]
fn a_block_pulled_sideways_below_the_friction_limit_sticks() {
    let (holding, contact, elements) = friction_block(2);

    assert!(holding > 1.0, "the top is pulled: {holding}");
    assert!(
        holding < 0.9 * FRICTION_COEFFICIENT * NORMAL_FORCE,
        "{holding}"
    );
    assert!(
        (holding - contact).abs() < BALANCE * holding,
        "{holding} at the top, {contact} in the contact"
    );
    let pressed: f64 = elements.iter().map(|e| e.pressure * e.area).sum();
    assert!(
        (pressed - NORMAL_FORCE).abs() < BALANCE * NORMAL_FORCE,
        "{pressed}"
    );
    for element in &elements {
        let [shear, across] = element.shear;
        assert!(
            (shear - STICK_SLOPE * element.slip[0]).abs() < 1e-9 * shear.abs(),
            "{element:?}"
        );
        assert!(
            across.abs() < 1e-6 && element.slip[1].abs() < 1e-11,
            "{element:?}"
        );
        assert!(
            shear.abs() < FRICTION_COEFFICIENT * element.pressure,
            "{element:?}"
        );
    }
}

/// Pulled further the block slides: every contact point carries the friction coefficient
/// times its pressure against the motion, so the force at the top is the friction
/// coefficient times the normal force however far the block is moved.
#[test]
fn a_block_pulled_sideways_slides_at_the_friction_coefficient_times_the_normal_force() {
    let (holding, contact, elements) = friction_block(3);

    let limit = FRICTION_COEFFICIENT * NORMAL_FORCE;
    assert!(
        (holding - limit).abs() < BALANCE * limit,
        "{holding} vs {limit}"
    );
    assert!((holding - contact).abs() < BALANCE * limit);
    let pressed: f64 = elements.iter().map(|e| e.pressure * e.area).sum();
    // The master faces tilt a little, so the first tangent is not quite the x axis.
    assert!((contact - FRICTION_COEFFICIENT * pressed).abs() < 1e-6 * limit);
    for element in &elements {
        let limit = FRICTION_COEFFICIENT * element.pressure;
        let [shear, across] = element.shear;
        assert!(shear > 0.0, "{element:?}");
        assert!(
            (shear.hypot(across) - limit).abs() < 1e-6 * limit,
            "{element:?}"
        );
        // It slid: the spring holds only the elastic part of the displacement.
        assert!(element.slip[0] > 2.0 * limit / STICK_SLOPE, "{element:?}");
    }
}

/// Moved back, the block slides the other way with the same force: the points remember
/// what they slid from one increment and one step to the next.
#[test]
fn a_block_pulled_back_slides_the_other_way() {
    let (holding, _, elements) = friction_block(4);

    let limit = FRICTION_COEFFICIENT * NORMAL_FORCE;
    assert!(
        (holding + limit).abs() < BALANCE * limit,
        "{holding} vs {limit}"
    );
    for element in &elements {
        let limit = FRICTION_COEFFICIENT * element.pressure;
        let [shear, across] = element.shear;
        assert!(shear < 0.0, "{element:?}");
        // Where the pressure rose while the block moved back a point may still stick.
        assert!(shear.hypot(across) < (1.0 + 1e-6) * limit, "{element:?}");
    }
}
