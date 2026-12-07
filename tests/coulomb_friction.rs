//! A block on a base at the Coulomb limit (#155), for both contact formulations: the decks
//! contact_coulomb_block and contact_n2s_coulomb_block of `scripts/gen_contact_decks.py`, run
//! through the binary and read increment by increment from the `.dat` file.
//!
//! An elastic block (1 x 1 x 0.25, E = 210000, nu = 0) is pressed onto a fixed base by the
//! pressure 100 on its top, so the normal force is 100. Its top is then moved along x under
//! displacement control. While the block sticks, the interface gives way by the shear stress
//! over the stick slope 1000, and the blocks themselves hardly at all (their shear stiffness
//! G A / h is 420000 and 214200 against 1000 x 1 of the interface): the force that holds the
//! top is all but stick slope x area x displacement. It cannot exceed the friction coefficient
//! 0.05 times the normal force, which it reaches at the displacement 0.005: from there on the
//! block slides and the force stays.

mod common;

use common::dat::{ALL_CONTACT_ELEMENTS, DatFile};

const NORMAL_FORCE: f64 = 100.0;
const FRICTION_COEFFICIENT: f64 = 0.05;
const STICK_SLOPE: f64 = 1000.0;
const AREA: f64 = 1.0;
/// The force at the top once the block slides.
const LIMIT: f64 = FRICTION_COEFFICIENT * NORMAL_FORCE;
/// The displacement of the top at the end of step 1 and of the ten increments of step 2.
const DISPLACEMENTS: [f64; 11] = [
    1.0e-3, 1.9e-3, 2.8e-3, 3.7e-3, 4.6e-3, 5.5e-3, 6.4e-3, 7.3e-3, 8.2e-3, 9.1e-3, 1.0e-2,
];
/// The shear compliance of the blocks in series with the interface, h / (G A) of each, is
/// 0.7 % of that of the interface; the block also rocks on the base. Together they may take
/// this part off the stick slope.
const ELASTIC_PART: f64 = 0.02;
/// ccx ends the iterations of an increment once the largest residual force is below 0.5 % of
/// the average force, so that is how well the forces of a converged increment balance. The
/// surface of the base also tilts by about 1e-4 under the block, which turns that part of the
/// normal force against the force at the top.
const BALANCE: f64 = 5e-3;

/// Whether every contact point slides once the top has moved by `moved`. The force at the
/// top acts 0.25 above the interface, so the pressure leans to one side: by 6 x 5 x 0.25 over
/// the section modulus 1, 7.5 % of the mean, and the points with more pressure slide later.
fn all_points_slide(moved: f64) -> bool {
    (1.0 - ELASTIC_PART) * STICK_SLOPE * AREA * moved >= 1.15 * LIMIT
}

fn solved(name: &str) -> DatFile {
    let run = common::run_stored_deck(name);
    assert!(run.succeeded(), "ccx-rs failed on {name}:\n{}", run.stderr);
    let dat = run.dat();
    assert_eq!(dat.increments.len(), DISPLACEMENTS.len(), "{name}");
    dat
}

/// The forces along x and z that hold the top of the block in the increment at `index`.
fn holding(dat: &DatFile, index: usize) -> (f64, f64) {
    let total = &dat.block(index, "total force (fx,fy,fz)", "UPTOP").rows[0];
    (total.values[0], total.values[2])
}

/// Before the block slides the force at the top follows the stick slope; after, it is the
/// friction coefficient times the normal force, however far the top is moved.
fn assert_sticks_along_the_stick_slope_and_slides_at_the_limit(name: &str, dat: &DatFile) {
    for (index, &moved) in DISPLACEMENTS.iter().enumerate() {
        let (force, pressed) = holding(dat, index);
        assert!(
            (pressed + NORMAL_FORCE).abs() < 1e-6 * NORMAL_FORCE,
            "{name}, increment index {index}: normal force {pressed}"
        );
        let rigid = STICK_SLOPE * AREA * moved;
        if rigid < LIMIT {
            assert!(
                force < rigid && force > (1.0 - ELASTIC_PART) * rigid,
                "{name}, increment index {index}: {force} along the stick slope, {rigid} \
                 without the elasticity of the blocks"
            );
        } else {
            assert!(
                (force - LIMIT).abs() < BALANCE * LIMIT,
                "{name}, increment index {index}: {force} while sliding, limit {LIMIT}"
            );
        }
    }
}

/// The shear stress of every contact point: never above the friction coefficient times its
/// pressure, equal to it and against the motion once all points slide. A
/// slave node of a node-to-surface pair that is still open pulls with the tension of the
/// linear pressure-overclosure, and its limit is that of this force.
fn assert_shear_stress_is_bounded_by_the_friction_law(name: &str, dat: &DatFile) {
    let kind = if name.contains("n2s") {
        "contact stress (slave node,press,tang1,tang2)"
    } else {
        "contact stress (slave element+face,press,tang1,tang2)"
    };
    for (index, &moved) in DISPLACEMENTS.iter().enumerate() {
        let sliding = all_points_slide(moved);
        let rows = &dat.block(index, kind, ALL_CONTACT_ELEMENTS).rows;
        assert!(!rows.is_empty());
        for row in rows {
            let [pressure, shear, across] = row.values[..] else {
                panic!("{name}: {row:?}")
            };
            let limit = FRICTION_COEFFICIENT * pressure.abs();
            let size = shear.hypot(across);
            if sliding {
                assert!(shear > 0.0, "{name}, increment index {index}: {row:?}");
                // Six printed digits of each value.
                assert!(
                    (size - limit).abs() < 1e-5 * limit,
                    "{name}, increment index {index}: {row:?}"
                );
            } else {
                assert!(
                    size <= (1.0 + 1e-5) * limit,
                    "{name}, increment index {index}: {row:?}"
                );
            }
        }
    }
}

#[test]
fn a_block_in_surface_to_surface_contact_sticks_along_the_stick_slope_and_slides_at_the_coulomb_limit()
 {
    let name = "contact_coulomb_block";
    let dat = solved(name);
    assert_sticks_along_the_stick_slope_and_slides_at_the_limit(name, &dat);
    assert_shear_stress_is_bounded_by_the_friction_law(name, &dat);
}

/// The contact forces (CF) of the pair are what holds the top of the block: the total force
/// on the slave surface is opposite to it, and its shear part is the friction coefficient
/// times its normal part once all points slide.
#[test]
fn the_total_contact_force_of_the_block_equals_the_force_at_its_top() {
    let dat = solved("contact_coulomb_block");
    let pair = "SLAVE, master set MASTER";
    for (index, &moved) in DISPLACEMENTS.iter().enumerate() {
        let (force, pressed) = holding(&dat, index);
        let total = dat.block(
            index,
            "statistics: total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)",
            pair,
        );
        let [fx, _, fz] = total.rows[0].values[..3] else {
            panic!("{total:?}")
        };
        assert!(
            (fx + force).abs() < BALANCE * force,
            "increment index {index}: contact force {fx} along x, {force} at the top"
        );
        assert!(
            (fz + pressed).abs() < BALANCE * NORMAL_FORCE,
            "increment index {index}: contact force {fz} along z, {pressed} at the top"
        );
        let parts = dat.block(
            index,
            "statistics: area,  normal force (+ = tension) and shear force (size)",
            pair,
        );
        let [area, normal, shear] = parts.rows[0].values[..] else {
            panic!("{parts:?}")
        };
        assert!(
            (area - AREA).abs() < 1e-3,
            "increment index {index}: {area}"
        );
        assert!(
            (normal + NORMAL_FORCE).abs() < 1e-4 * NORMAL_FORCE,
            "increment index {index}: {normal}"
        );
        if all_points_slide(moved) {
            assert!(
                (shear - FRICTION_COEFFICIENT * normal.abs()).abs() < 1e-5 * LIMIT,
                "increment index {index}: shear force {shear}, normal force {normal}"
            );
        }
    }
}

/// ccx prints no contact forces (CF) for a node-to-surface pair, so the deck asks for none.
#[test]
fn a_block_on_a_node_to_surface_pair_sticks_along_the_stick_slope_and_slides_at_the_coulomb_limit()
{
    let name = "contact_n2s_coulomb_block";
    let dat = solved(name);
    assert_sticks_along_the_stick_slope_and_slides_at_the_limit(name, &dat);
    assert_shear_stress_is_bounded_by_the_friction_law(name, &dat);
}
