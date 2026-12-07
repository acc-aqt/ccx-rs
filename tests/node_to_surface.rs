//! Node-to-surface penalty contact through the in-process entry point.

mod common;

use std::f64::consts::PI;

use common::in_memory::{solve_stored_deck, solve_text, succeeded};

/// Two unit cubes of E = 210000 and nu = 0.3 that cannot widen, the upper one resting on the
/// lower one through a node-to-surface pair and pressed down by the pressure `{PRESSURE}` on
/// its top. Each of the four slave nodes stands for a quarter of the contact area 1.
/// `{BEHAVIOR}` marks the pressure-overclosure.
const CUBES: &str = "\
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
*BOUNDARY
NALL,1,2
BOTTOM,3,3
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=SLAVE
2,S1
*SURFACE,NAME=MASTER
1,S2
*SURFACE INTERACTION,NAME=SI
{BEHAVIOR}
*CONTACT PAIR,INTERACTION=SI,TYPE=NODE TO SURFACE
SLAVE,MASTER
*STEP
*STATIC
*DLOAD
2,P2,{PRESSURE}
*END STEP
";

/// The stiffness of the cubes in the direction of the load: they cannot widen.
const CONSTRAINED_MODULUS: f64 = 210000.0 * 0.7 / (1.3 * 0.4);

fn pressed_cubes(behavior: &str, pressure: f64) -> ccx_rs::Analysis {
    let deck = CUBES
        .replace("{BEHAVIOR}", behavior)
        .replace("{PRESSURE}", &format!("{pressure:e}"));
    succeeded(solve_text("cubes.inp", &deck))
}

/// What ccx's convergence criteria leave of the residual forces, as a share of the result.
const TOLERANCE: f64 = 1e-4;

/// Every slave node carries the pressure at the clearance `clearance` of the law, and the top
/// of the upper cube comes down by the shortening of both cubes and the penetration.
fn assert_carries(analysis: &ccx_rs::Analysis, pressure: f64, clearance: f64) {
    let result = &analysis.steps[0].result;
    let slaves: Vec<_> = result.contact.iter().map(|e| e.slave_node).collect();
    assert_eq!(slaves, [Some(11), Some(12), Some(13), Some(14)]);
    for element in &result.contact {
        assert!(
            (element.pressure - pressure).abs() < TOLERANCE * pressure,
            "{element:?}"
        );
        assert!(
            (element.clearance - clearance).abs() < TOLERANCE * clearance.abs(),
            "{element:?}"
        );
    }
    let expected = -2.0 * pressure / CONSTRAINED_MODULUS + clearance;
    for top in [15, 16, 17, 18].map(|node| result.displacements[node][2]) {
        assert!(
            (top - expected).abs() < TOLERANCE * expected.abs(),
            "{top:e} vs {expected:e}"
        );
    }
}

/// The exponential law is p0 at zero clearance and p0 / 100 at the clearance c0: a hundred
/// times p0 is reached at the penetration c0.
#[test]
fn a_block_pressed_on_another_penetrates_it_as_the_exponential_law_says() {
    let behavior = "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=EXPONENTIAL\n0.01,10.";

    let analysis = pressed_cubes(behavior, 1000.0);

    assert_carries(&analysis, 1000.0, -0.01);
}

/// The linear law of node-to-surface contact is K d (1/2 + atan(d / eps) / pi) at the
/// penetration d, with eps = tension pi / K: at d = eps the pressure is 3/4 K eps.
#[test]
fn a_block_pressed_on_another_penetrates_it_as_the_linear_law_says() {
    let behavior = "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.e7,40.";
    let eps = 40.0 * PI / 1e7;

    let analysis = pressed_cubes(behavior, 0.75 * 1e7 * eps);

    assert_carries(&analysis, 0.75 * 1e7 * eps, -eps);
}

/// The decks contact_n2s_friction_*: the friction coefficient and the stick slope of their
/// `*FRICTION`, and the first node of the block, which lies on the base.
const FRICTION_COEFFICIENT: f64 = 0.2;
const STICK_SLOPE: f64 = 1.0e5;
const FIRST_BLOCK_NODE: usize = 101;
/// ccx ends the iterations of an increment once the largest residual force is below 0.5 % of
/// the average force, so that is how well the forces of a converged increment balance.
const BALANCE: f64 = 5e-3;

/// What the stored deck `name` gives at the end of step `step` (from 1): the force along x
/// that holds the top of the block, and the contact elements.
fn friction_block(name: &str, step: usize) -> (f64, Vec<ccx_rs::ContactElementResult>) {
    let analysis = succeeded(solve_stored_deck(name));
    let result = &analysis.steps[step - 1].result;
    // Of the block only the nodes of its top are held along x.
    let holding = (result.forces.iter().skip(FIRST_BLOCK_NODE))
        .map(|force| force[0])
        .sum();
    (holding, result.contact.clone())
}

/// The force along x the contact elements take from the block (the master normal is +z, so
/// the first tangent is the x axis), and the friction coefficient times the normal forces
/// of the slave nodes. A slave node that is still open pulls with the tension of the
/// linear pressure-overclosure, and as in ccx its friction limit is that of this force.
fn shear_and_limit(elements: &[ccx_rs::ContactElementResult]) -> (f64, f64) {
    let shear = elements.iter().map(|e| e.shear[0] * e.area).sum();
    let limit = (elements.iter())
        .map(|e| FRICTION_COEFFICIENT * e.pressure.abs() * e.area)
        .sum();
    (shear, limit)
}

/// The stick/slip test of surface-to-surface contact (tests/contact.rs) with a
/// node-to-surface pair: a block pressed onto a base and pulled sideways by less than
/// friction can hold sticks. The shear stress of a slave node that sticks is the stick
/// slope times its tangential displacement, and together the nodes hold what pulls at the
/// top of the block.
#[test]
fn a_block_on_slave_nodes_pulled_sideways_below_the_friction_limit_sticks() {
    let (holding, elements) = friction_block("contact_n2s_friction_block", 2);

    let (shear, limit) = shear_and_limit(&elements);
    assert!(holding > 1.0, "the top is pulled: {holding}");
    assert!(holding < 0.5 * limit, "{holding} of {limit}");
    assert!(
        (holding - shear).abs() < BALANCE * holding,
        "{holding} at the top, {shear} in the contact"
    );
    assert_eq!(elements.len(), 16);
    for element in &elements {
        let limit = FRICTION_COEFFICIENT * element.pressure.abs();
        let size = element.shear[0].hypot(element.shear[1]);
        assert!(size < limit, "{element:?}");
        for (shear, slip) in element.shear.iter().zip(element.slip) {
            assert!(
                (shear - STICK_SLOPE * slip).abs() < 1e-9 * size,
                "{element:?}"
            );
        }
    }
}

/// Pulled further the block slides: every slave node carries the friction coefficient times
/// its normal force against the motion, however far the block is moved.
#[test]
fn a_block_on_slave_nodes_pulled_sideways_slides_at_the_friction_coefficient_times_the_normal_force()
 {
    let (holding, elements) = friction_block("contact_n2s_friction_block", 3);

    let (shear, limit) = shear_and_limit(&elements);
    assert!(
        (holding - shear).abs() < BALANCE * limit,
        "{holding} vs {shear}"
    );
    assert!(
        (holding - limit).abs() < BALANCE * limit,
        "{holding} vs {limit}"
    );
    for element in &elements {
        let limit = FRICTION_COEFFICIENT * element.pressure.abs();
        let [shear, across] = element.shear;
        assert!(shear > 0.0, "{element:?}");
        assert!(
            (shear.hypot(across) - limit).abs() < 1e-6 * limit,
            "{element:?}"
        );
        // It slid: the spring holds only a part of the displacement.
        assert!(element.slip[0] > 1.05 * limit / STICK_SLOPE, "{element:?}");
    }
}

/// Moved back, the block slides the other way with the same force: the slave nodes remember
/// what they slid from one increment to the next.
#[test]
fn a_block_on_slave_nodes_pulled_back_slides_the_other_way() {
    let (holding, elements) = friction_block("contact_n2s_friction_back", 2);

    let (shear, limit) = shear_and_limit(&elements);
    assert!(
        (holding - shear).abs() < BALANCE * limit,
        "{holding} vs {shear}"
    );
    assert!(
        (holding + limit).abs() < BALANCE * limit,
        "{holding} vs {limit}"
    );
    for element in &elements {
        let limit = FRICTION_COEFFICIENT * element.pressure.abs();
        let [shear, across] = element.shear;
        assert!(shear < 0.0, "{element:?}");
        assert!(
            (shear.hypot(across) - limit).abs() < 1e-6 * limit,
            "{element:?}"
        );
    }
}
