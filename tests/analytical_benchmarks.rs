//! Fast subset of the analytical benchmarks (#16): coarse decks from bench/benchmarks.py
//! (`scripts/gen_benchmark_decks.py`) run through ccx-rs and checked against the closed-form
//! solutions. The full refinement series, rates and ccx comparison run in bench/accuracy.py.
//! The exact values below are written out from beam theory / elasticity, independently of the
//! generator.

mod common;

use common::frd::FrdFile;

/// Timoshenko cantilever: L = 5, H = B = 1, E = 210000, nu = 0, end shear P = 100.
const CANTILEVER_TIP: f64 =
    100.0 * 125.0 / (3.0 * 210_000.0 / 12.0) + 100.0 * 5.0 / (5.0 / 6.0 * 105_000.0);
const CANTILEVER_ROOT_STRESS: f64 = -100.0 * 5.0 * 0.5 * 12.0;

/// Bar under self-weight: L = 4, A = 1 x 1, E = 210000, nu = 0.3, rho g = 7.85e-3 * 9810.
const RHO_G: f64 = 7.85e-3 * 9810.0;
const BAR_TIP: f64 = -RHO_G * (16.0 - 0.3 * 0.5) / (2.0 * 210_000.0);
const BAR_SUPPORT_STRESS: f64 = RHO_G * 4.0;

struct Outcome {
    dat: common::dat::DatFile,
    frd: FrdFile,
}

fn run(name: &str) -> Outcome {
    let run = common::run_stored_deck(name);
    assert!(run.succeeded(), "ccx-rs failed on {name}:\n{}", run.stderr);
    Outcome {
        dat: run.dat(),
        frd: run.frd(),
    }
}

fn relative_error(value: f64, exact: f64) -> f64 {
    (value - exact) / exact.abs()
}

/// Mean nodal sxx (.frd) over the nodes whose coordinates satisfy `select`.
fn mean_sxx(frd: &FrdFile, select: impl Fn([f64; 3]) -> bool) -> f64 {
    let stress = frd.result(1, "STRESS");
    let picked: Vec<usize> = frd
        .nodes
        .iter()
        .filter(|n| select([n.values[0], n.values[1], n.values[2]]))
        .map(|n| n.node)
        .collect();
    assert!(!picked.is_empty(), "no node selected");
    let total: f64 = stress
        .rows
        .iter()
        .filter(|r| picked.contains(&r.node))
        .map(|r| r.values[0])
        .sum();
    total / picked.len() as f64
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn cantilever(name: &str) -> (f64, f64) {
    let out = run(name);
    let tip = &out.dat.block(0, "displacements (vx,vy,vz)", "TIPLINE").rows;
    let deflection = tip.iter().map(|r| r.values[1]).sum::<f64>() / tip.len() as f64;
    let total = &out.dat.block(0, "total force (fx,fy,fz)", "ROOT").rows[0].values;
    assert!(
        (total[1] + 100.0).abs() < 1e-4,
        "root reaction {total:?} must balance P"
    );
    let root_stress = mean_sxx(&out.frd, |[x, y, _]| close(x, 0.0) && close(y, 0.5));
    (
        relative_error(deflection, CANTILEVER_TIP),
        relative_error(root_stress, CANTILEVER_ROOT_STRESS),
    )
}

fn gravity_bar(name: &str) -> (f64, f64) {
    let out = run(name);
    let tip = out.dat.block(0, "displacements (vx,vy,vz)", "TIP").rows[0].values[0];
    let support = mean_sxx(&out.frd, |[x, _, _]| close(x, 4.0));
    (
        relative_error(tip, BAR_TIP),
        relative_error(support, BAR_SUPPORT_STRESS),
    )
}

#[test]
fn c3d8_cantilever_tip_deflection_converges_quadratically() {
    let (coarse, _) = cantilever("cantilever_c3d8_n2");
    let (fine, _) = cantilever("cantilever_c3d8_n4");
    let rate = (coarse / fine).abs().log2();
    assert!(rate > 1.7, "observed rate {rate} (errors {coarse}, {fine})");
    assert!(fine.abs() < 0.035, "n=4 tip error {fine}");
}

#[test]
fn c3d20r_cantilever_matches_timoshenko_on_a_coarse_mesh() {
    let (tip, root) = cantilever("cantilever_c3d20r_n2");
    assert!(tip.abs() < 1e-4, "tip error {tip}");
    assert!(root.abs() < 1e-4, "root stress error {root}");
}

#[test]
fn c3d10_cantilever_with_one_cell_through_the_depth_is_within_one_percent() {
    let (tip, root) = cantilever("cantilever_c3d10_n1");
    assert!(tip.abs() < 0.01, "tip error {tip}");
    assert!(root.abs() < 0.05, "root stress error {root}");
}

#[test]
fn quadratic_elements_reproduce_the_self_weight_solution() {
    for name in ["gravity_bar_c3d20_n1", "gravity_bar_c3d15_n1"] {
        let (tip, support) = gravity_bar(name);
        assert!(tip.abs() < 1e-6, "{name}: tip error {tip}");
        assert!(
            support.abs() < 1e-4,
            "{name}: support stress error {support}"
        );
    }
}

/// Lamé cylinder, plane strain: a = 1, b = 2, internal pressure p = 100, E = 210000, nu = 0.3.
/// sr = A - B/r^2, st = A + B/r^2 with A = p a^2/(b^2 - a^2) = 100/3, B = A b^2 = 400/3;
/// u_r = (1 + nu)/E ((1 - 2 nu) A r + B/r).
const LAME_HOOP_INNER: f64 = 500.0 / 3.0;
const LAME_RADIAL_INNER: f64 = -100.0;
const LAME_UR_INNER: f64 = 1.3 / 210_000.0 * (0.4 * 100.0 / 3.0 + 400.0 / 3.0);

/// Relative errors of (u_r, sr, st) averaged over the inner-surface nodes (r = 1).
fn lame(name: &str) -> (f64, f64, f64) {
    lame_errors(&run(name))
}

fn lame_errors(out: &Outcome) -> (f64, f64, f64) {
    let disp = out.frd.result(1, "DISP");
    let stress = out.frd.result(1, "STRESS");
    let value = |rows: &[common::frd::FrdRow], node: usize| -> Vec<f64> {
        rows.iter().find(|r| r.node == node).unwrap().values.clone()
    };
    let (mut ur, mut sr, mut st, mut count) = (0.0, 0.0, 0.0, 0.0);
    for node in &out.frd.nodes {
        let (x, y) = (node.values[0], node.values[1]);
        let r = x.hypot(y);
        if (r - 1.0).abs() > 1e-6 {
            continue;
        }
        let (c, s) = (x / r, y / r);
        let u = value(&disp.rows, node.node);
        let t = value(&stress.rows, node.node);
        ur += u[0] * c + u[1] * s;
        sr += t[0] * c * c + t[1] * s * s + 2.0 * t[3] * c * s;
        st += t[0] * s * s + t[1] * c * c - 2.0 * t[3] * c * s;
        count += 1.0;
    }
    assert!(count > 0.0, "no inner-surface node");
    (
        relative_error(ur / count, LAME_UR_INNER),
        relative_error(sr / count, LAME_RADIAL_INNER),
        relative_error(st / count, LAME_HOOP_INNER),
    )
}

#[test]
fn c3d20_lame_cylinder_matches_the_closed_form_on_a_coarse_curved_mesh() {
    let (ur, sr, st) = lame("lame_c3d20_n4");
    assert!(ur.abs() < 1e-4, "u_r error {ur}");
    assert!(st.abs() < 0.015, "hoop stress error {st}");
    assert!(sr.abs() < 0.06, "radial stress error {sr}");
}

#[test]
fn c3d20_lame_cylinder_loaded_by_dsload_on_a_bore_surface_matches_the_closed_form() {
    let deck = std::fs::read_to_string(common::repo_path("tests/decks/lame_c3d20_n4.inp"))
        .expect("read deck");
    let (before, after) = deck
        .split_once("*STEP\n*STATIC\n*DLOAD\n")
        .expect("one *DLOAD");
    let (pressures, rest) = after
        .split_once("*NODE PRINT")
        .expect("*NODE PRINT after *DLOAD");
    let bore_elements: Vec<&str> = pressures
        .lines()
        .map(|line| line.strip_suffix(",P6,100").expect("bore pressure line"))
        .collect();
    let deck = format!(
        "{before}*ELSET,ELSET=BOREELEMENTS\n{}\n*SURFACE,NAME=BORESURFACE\nBOREELEMENTS,S6\n\
         *STEP\n*STATIC\n*DSLOAD\nBORESURFACE,P,100\n*NODE PRINT{rest}",
        bore_elements.join(",")
    );
    let run = common::run_deck("lame_dsload", &deck);
    assert!(run.succeeded(), "ccx-rs failed:\n{}", run.stderr);
    let (ur, sr, st) = lame_errors(&Outcome {
        dat: run.dat(),
        frd: run.frd(),
    });
    assert!(ur.abs() < 1e-4, "u_r error {ur}");
    assert!(st.abs() < 0.015, "hoop stress error {st}");
    assert!(sr.abs() < 0.06, "radial stress error {sr}");
}

#[test]
fn c3d8_lame_cylinder_converges_toward_the_closed_form() {
    let (ur_coarse, sr_coarse, st_coarse) = lame("lame_c3d8_n4");
    let (ur_fine, sr_fine, st_fine) = lame("lame_c3d8_n8");
    let rate = (ur_coarse / ur_fine).abs().log2();
    assert!(
        rate > 1.7,
        "u_r rate {rate} (errors {ur_coarse}, {ur_fine})"
    );
    assert!(ur_fine.abs() < 0.005, "n=8 u_r error {ur_fine}");
    assert!(
        st_fine.abs() < st_coarse.abs() && sr_fine.abs() < sr_coarse.abs(),
        "bore stress errors must drop: hoop {st_coarse} -> {st_fine}, radial {sr_coarse} -> {sr_fine}"
    );
}
