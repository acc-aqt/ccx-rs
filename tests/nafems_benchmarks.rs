//! Fast subset of the NAFEMS LE1 / LE10 (#18) and R0031/1 (#158) benchmarks: coarse decks from
//! bench/benchmarks.py (`scripts/gen_benchmark_decks.py`) run through ccx-rs, checked against
//! the NAFEMS target values and against stored ccx 2.24 output. The refinement series to the
//! 2% (LE1, LE10) and 5% (R0031/1) criteria run in bench/accuracy.py.

mod common;

use common::frd::FrdFile;

/// NAFEMS LE1 target: hoop stress syy at D = (2, 0) on the inner ellipse, MPa.
const LE1_SYY_AT_D: f64 = 92.7;
/// NAFEMS LE10 target: syy at D = (2, 0, 0.3) on the loaded top face, MPa.
const LE10_SYY_AT_D: f64 = -5.38;
/// NAFEMS R0031/1 target: sxx at E = (25, 5, 0), bottom face under the load line, MPa.
const R0031_1_SXX_AT_E: f64 = 683.9;
/// NAFEMS R0031/1 target: interlaminar shear szx on the interface of plies 1 and 2 (z = 0.1),
/// published at D = (25, 5, 0.1) and read here at mid shear span (17.5, 5, 0.1), MPa.
const R0031_1_SZX_ON_INTERFACE: f64 = -4.1;
/// NAFEMS R0031/1 target: deflection uz at E = (25, 5, 0), mm.
const R0031_1_UZ_AT_E: f64 = -1.06;

/// Mean .frd nodal syy over the nodes at (2, 0) in plan whose z satisfies `select_z`.
fn syy_at_d(frd: &FrdFile, select_z: impl Fn(f64) -> bool) -> f64 {
    let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
    let picked: Vec<usize> = frd
        .nodes
        .iter()
        .filter(|n| close(n.values[0], 2.0) && close(n.values[1], 0.0) && select_z(n.values[2]))
        .map(|n| n.node)
        .collect();
    assert!(!picked.is_empty(), "no node at D");
    let stress = frd.result(1, "STRESS");
    let total: f64 = stress
        .rows
        .iter()
        .filter(|r| picked.contains(&r.node))
        .map(|r| r.values[1])
        .sum();
    total / picked.len() as f64
}

fn relative_error(name: &str, exact: f64, select_z: impl Fn(f64) -> bool) -> f64 {
    let run = common::run_stored_deck(name);
    assert!(run.succeeded(), "ccx-rs failed on {name}:\n{}", run.stderr);
    (syy_at_d(&run.frd(), select_z) - exact) / exact.abs()
}

#[test]
fn le1_coarse_c3d20_hoop_stress_at_d_is_within_two_percent() {
    let error = relative_error("nafems_le1_c3d20_n4", LE1_SYY_AT_D, |_| true);
    assert!(error.abs() < 0.02, "LE1 C3D20 n=4: error {error}");
}

#[test]
fn le1_coarse_cps8_hoop_stress_at_d_is_within_two_percent() {
    let error = relative_error("nafems_le1_plane_stress_cps8_n4", LE1_SYY_AT_D, |_| true);
    assert!(error.abs() < 0.02, "LE1 CPS8 n=4: error {error}");
}

#[test]
fn le10_coarse_c3d20_stress_at_d_is_within_five_percent() {
    let error = relative_error("nafems_le10_c3d20_n2", LE10_SYY_AT_D, |z| {
        (z - 0.3).abs() < 1e-9
    });
    assert!(error.abs() < 0.05, "LE10 C3D20 n=2: error {error}");
}

/// Relative error of component `component` of the .frd block `block` at the node at `point`
/// of the coarse R0031/1 deck.
fn r0031_1_error(block: &str, component: usize, point: [f64; 3], exact: f64) -> f64 {
    let name = "nafems_r0031_1_c3d20_n1";
    let run = common::run_stored_deck(name);
    assert!(run.succeeded(), "ccx-rs failed on {name}:\n{}", run.stderr);
    let frd = run.frd();
    let at_point = |n: &&common::frd::FrdRow| (0..3).all(|d| (n.values[d] - point[d]).abs() < 1e-9);
    let node = frd
        .nodes
        .iter()
        .find(at_point)
        .expect("no node at the point")
        .node;
    let rows = &frd.result(1, block).rows;
    let value = rows
        .iter()
        .find(|r| r.node == node)
        .expect("no row for the node")
        .values[component];
    (value - exact) / exact.abs()
}

#[test]
fn r0031_1_coarse_c3d20_bending_stress_at_e_is_within_two_percent() {
    let error = r0031_1_error("STRESS", 0, [25.0, 5.0, 0.0], R0031_1_SXX_AT_E);
    assert!(error.abs() < 0.02, "R0031/1 C3D20 n=1 sxx: error {error}");
}

/// One element through each thin ply: the nodal value on the interface is 20.3% low. It is
/// 5.4% low with two elements and 1.0% with four (bench/results/accuracy.csv).
#[test]
fn r0031_1_coarse_c3d20_interlaminar_shear_at_mid_shear_span_is_within_25_percent() {
    let error = r0031_1_error("STRESS", 5, [17.5, 5.0, 0.1], R0031_1_SZX_ON_INTERFACE);
    assert!(error.abs() < 0.25, "R0031/1 C3D20 n=1 szx: error {error}");
}

#[test]
fn r0031_1_coarse_c3d20_deflection_at_e_is_within_half_a_percent() {
    let error = r0031_1_error("DISP", 2, [25.0, 5.0, 0.0], R0031_1_UZ_AT_E);
    assert!(error.abs() < 0.005, "R0031/1 C3D20 n=1 uz: error {error}");
}

#[test]
fn benchmark_nafems_r0031_1_c3d20_n1_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_r0031_1_c3d20_n1");
}

#[test]
fn benchmark_nafems_le1_c3d20_n4_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_le1_c3d20_n4");
}

#[test]
fn benchmark_nafems_le1_c3d8_n4_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_le1_c3d8_n4");
}

#[test]
fn benchmark_nafems_le1_plane_stress_cps4_n4_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_le1_plane_stress_cps4_n4");
}

#[test]
fn benchmark_nafems_le1_plane_stress_cps8_n4_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_le1_plane_stress_cps8_n4");
}

#[test]
fn benchmark_nafems_le10_c3d20_n2_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_le10_c3d20_n2");
}

#[test]
fn benchmark_nafems_le10_c3d10_n1_matches_ccx() {
    common::assert_deck_matches_ccx("nafems_le10_c3d10_n1");
}
