//! Node-to-surface penalty contact through the in-process entry point.

mod common;

use std::f64::consts::PI;

use common::in_memory::{solve_text, succeeded};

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
