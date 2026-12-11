//! A fast subset of the shell benchmarks, the Scordelis-Lo roof and the pinched cylinder, as decks
//! from bench/benchmarks.py (`scripts/gen_benchmark_decks.py`), run through ccx-rs and checked
//! against stored ccx 2.24 output. The whole series run in bench/accuracy.py.

mod common;

/// The deflection of the free edge of the roof at the middle of its length, from MacNeal and
/// Harder, "A proposed standard set of problems to test finite element accuracy", Finite
/// Elements in Analysis and Design 1, 1985.
const ROOF_DEFLECTION: f64 = 0.3024;

#[test]
fn s8r_on_a_four_by_four_scordelis_lo_roof_is_within_one_percent() {
    let run = common::run_stored_deck("scordelis_lo_roof_s8r_n4");
    assert!(run.succeeded(), "ccx-rs failed:\n{}", run.stderr);
    let dat = run.dat();
    let deflection = -dat.block(0, "displacements (vx,vy,vz)", "PROBE").rows[0].values[2];
    let ratio = deflection / ROOF_DEFLECTION;
    assert!((ratio - 1.0).abs() < 0.01, "ratio {ratio}");
}

#[test]
fn benchmark_scordelis_lo_roof_s8r_n4_matches_ccx() {
    common::assert_deck_matches_ccx("scordelis_lo_roof_s8r_n4");
}

#[test]
fn benchmark_scordelis_lo_roof_s4_n8_matches_ccx() {
    common::assert_deck_matches_ccx("scordelis_lo_roof_s4_n8");
}

#[test]
fn benchmark_pinched_cylinder_s4r_n8_matches_ccx() {
    common::assert_deck_matches_ccx("pinched_cylinder_s4r_n8");
}

#[test]
fn benchmark_pinched_cylinder_s6_n4_matches_ccx() {
    common::assert_deck_matches_ccx("pinched_cylinder_s6_n4");
}
