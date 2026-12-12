//! Bending of C3D8I against C3D8, and a fast subset of the distorted-mesh and locking benchmarks (#156): the coarse meshes of
//! MacNeal and Harder ("A proposed standard set of problems to test finite element accuracy",
//! Finite Elements in Analysis and Design 1, 1985) and Cook's membrane, as decks from
//! bench/benchmarks.py (`scripts/gen_benchmark_decks.py`), run through ccx-rs and checked
//! against the reference values of the papers and against stored ccx 2.24 output. The reference
//! values below are written out from the papers, independently of the generator. Every element
//! type and mesh shape runs in bench/accuracy.py.

mod common;

use std::fmt::Write as _;

/// Table 3 of the paper, tip displacement along the unit load: straight beam.
const STRAIGHT_EXTENSION: f64 = 3.0e-5;
const STRAIGHT_IN_PLANE: f64 = 0.1081;
const STRAIGHT_OUT_OF_PLANE: f64 = 0.4321;
/// Table 3: curved beam.
const CURVED_IN_PLANE: f64 = 0.08734;
const CURVED_OUT_OF_PLANE: f64 = 0.5022;
/// Table 3: twisted beam.
const TWISTED_IN_PLANE: f64 = 0.005424;
const TWISTED_OUT_OF_PLANE: f64 = 0.001754;
/// Table 5(c): radial displacement of the bore of the thick cylinder (inner radius 3, outer
/// radius 9, E = 1000, unit pressure, plane strain) at nu = 0.4999,
/// (1 + nu) p a ((1 - 2 nu) a^2 + b^2) / (E (b^2 - a^2)) = 5.0623e-3.
const CYLINDER_BORE: f64 = 1.4999 * 3.0 * (0.0002 * 9.0 + 81.0) / (1000.0 * 72.0);
/// Cook's membrane: converged plane-stress deflection at (48, 52).
const COOK_DEFLECTION: f64 = 23.96;

fn run(name: &str) -> common::JobRun {
    let run = common::run_stored_deck(name);
    assert!(run.succeeded(), "ccx-rs failed on {name}:\n{}", run.stderr);
    run
}

/// Per step of the deck, the (node, direction, force) lines of its `*CLOAD,OP=NEW` card.
fn step_loads(name: &str) -> Vec<Vec<(i64, usize, f64)>> {
    let deck = std::fs::read_to_string(common::repo_path(&format!("tests/decks/{name}.inp")))
        .expect("read deck");
    let mut steps = Vec::new();
    let mut in_cload = false;
    for line in deck.lines() {
        if line.starts_with('*') {
            in_cload = line == "*CLOAD,OP=NEW";
            if in_cload {
                steps.push(Vec::new());
            }
        } else if in_cload {
            let fields: Vec<&str> = line.split(',').collect();
            let force = (
                fields[0].parse().expect("node"),
                fields[1].parse::<usize>().expect("direction") - 1,
                fields[2].parse().expect("force"),
            );
            steps.last_mut().expect("a step").push(force);
        }
    }
    steps
}

/// Per step, the displacement the unit tip load works on: sum of F_i u_i over the nodes of
/// the end section, divided by the reference value.
fn tip_ratios(name: &str, references: &[f64]) -> Vec<f64> {
    let dat = run(name).dat();
    let loads = step_loads(name);
    assert_eq!(loads.len(), references.len(), "{name}: one step per load");
    loads
        .iter()
        .zip(references)
        .enumerate()
        .map(|(step, (forces, reference))| {
            let rows = &dat.block(step, "displacements (vx,vy,vz)", "TIP").rows;
            let total: f64 = forces.iter().map(|(_, _, force)| force).sum();
            assert!((total - 1.0).abs() < 1e-9, "{name}: unit load, got {total}");
            let work: f64 = forces
                .iter()
                .map(|&(node, direction, force)| {
                    let row = rows
                        .iter()
                        .find(|r| r.ids[0] == node)
                        .expect("loaded node is printed");
                    force * row.values[direction]
                })
                .sum();
            work / reference
        })
        .collect()
}

fn assert_ratio(what: &str, ratio: f64, expected: f64, tolerance: f64) {
    assert!(
        (ratio - expected).abs() <= tolerance,
        "{what}: ratio {ratio}, expected {expected} +- {tolerance}"
    );
}

/// Table 8(b) of the paper has 0.994, 0.886 and 0.920 for its HEX20, the standard
/// isoparametric brick with full integration, on the trapezoidal mesh.
#[test]
fn c3d20_on_the_trapezoidal_straight_beam_gives_the_ratios_of_the_paper() {
    let ratios = tip_ratios(
        "mh_straight_beam_trapezoidal_c3d20_n1",
        &[STRAIGHT_EXTENSION, STRAIGHT_IN_PLANE, STRAIGHT_OUT_OF_PLANE],
    );
    assert_ratio("extension", ratios[0], 0.994, 0.001);
    assert_ratio("in-plane shear", ratios[1], 0.886, 0.001);
    assert_ratio("out-of-plane shear", ratios[2], 0.920, 0.001);
}

/// Table 9 has 1.006 in plane for HEX20(R); out of plane it has 0.959, ccx-rs and ccx 0.943.
#[test]
fn c3d20r_on_the_curved_beam_matches_the_paper_in_plane_and_is_within_six_percent_out_of_plane() {
    let ratios = tip_ratios(
        "mh_curved_beam_c3d20r_n1",
        &[CURVED_IN_PLANE, CURVED_OUT_OF_PLANE],
    );
    assert_ratio("in-plane shear", ratios[0], 1.006, 0.001);
    assert_ratio("out-of-plane shear", ratios[1], 1.0, 0.06);
}

/// Table 10 has 0.991 and 0.995 for HEX20.
#[test]
fn c3d20_on_the_twisted_beam_gives_the_ratios_of_the_paper() {
    let ratios = tip_ratios(
        "mh_twisted_beam_c3d20_n1",
        &[TWISTED_IN_PLANE, TWISTED_OUT_OF_PLANE],
    );
    assert_ratio("in-plane shear", ratios[0], 0.991, 0.001);
    assert_ratio("out-of-plane shear", ratios[1], 0.995, 0.001);
}

/// Mean radial displacement of the bore (the displacement there is radial) over the reference.
fn cylinder_ratio(name: &str) -> f64 {
    let dat = run(name).dat();
    let rows = &dat.block(0, "displacements (vx,vy,vz)", "BORE").rows;
    let mean = rows
        .iter()
        .map(|r| r.values[0].hypot(r.values[1]))
        .sum::<f64>()
        / rows.len() as f64;
    mean / CYLINDER_BORE
}

#[test]
fn c3d20r_reproduces_the_nearly_incompressible_cylinder() {
    assert!((CYLINDER_BORE - 5.0623e-3).abs() < 5e-8);
    assert_ratio(
        "bore displacement",
        cylinder_ratio("mh_cylinder_nu4999_c3d20r_n1"),
        1.0,
        1e-4,
    );
}

/// The fully integrated linear brick locks in volume, in ccx-rs as in ccx 2.24.
#[test]
fn c3d8_locks_on_the_nearly_incompressible_cylinder() {
    let ratio = cylinder_ratio("mh_cylinder_nu4999_c3d8_n1");
    assert!(
        ratio > 0.0 && ratio < 0.1,
        "bore displacement ratio {ratio}"
    );
}

#[test]
fn c3d20_on_a_four_by_four_cooks_membrane_is_within_two_percent() {
    let dat = run("cooks_membrane_c3d20_n4").dat();
    let rows = &dat.block(0, "displacements (vx,vy,vz)", "C").rows;
    let deflection = rows.iter().map(|r| r.values[1]).sum::<f64>() / rows.len() as f64;
    assert_ratio("deflection at C", deflection / COOK_DEFLECTION, 1.0, 0.02);
}

/// C3D8 reaches less than a tenth of the two shear displacements on this mesh
/// (bench/REPORT-locking.md).
#[test]
fn c3d8i_on_the_rectangular_straight_beam_is_within_three_percent() {
    let ratios = tip_ratios(
        "mh_straight_beam_rectangular_c3d8i_n1",
        &[STRAIGHT_EXTENSION, STRAIGHT_IN_PLANE, STRAIGHT_OUT_OF_PLANE],
    );
    for (what, ratio) in ["extension", "in-plane", "out-of-plane"].iter().zip(ratios) {
        assert_ratio(what, ratio, 1.0, 0.03);
    }
}

#[test]
fn cps8r_on_a_four_by_four_cooks_membrane_is_within_two_percent() {
    let dat = run("cooks_membrane_plane_stress_cps8r_n4").dat();
    let deflection = dat.block(0, "displacements (vx,vy,vz)", "C").rows[0].values[1];
    assert_ratio("deflection at C", deflection / COOK_DEFLECTION, 1.0, 0.02);
}

/// Tip deflection over that of the Euler-Bernoulli beam of a cantilever of length 20 and unit
/// square section, one element thick and ten long, under the end moment `E I kappa`.
fn bent_strip_ratio(element_type: &str) -> f64 {
    const ELEMENTS: usize = 10;
    const LENGTH: f64 = 20.0;
    const YOUNGS_MODULUS: f64 = 1000.0;
    const CURVATURE: f64 = 1e-3;
    let mut deck = String::from("*NODE\n");
    for i in 0..=ELEMENTS {
        let x = LENGTH * i as f64 / ELEMENTS as f64;
        for (corner, (y, z)) in [(0, 0), (1, 0), (1, 1), (0, 1)].into_iter().enumerate() {
            writeln!(deck, "{},{x},{y},{z}", 4 * i + corner + 1).unwrap();
        }
    }
    writeln!(deck, "*ELEMENT,TYPE={element_type},ELSET=EALL").unwrap();
    for i in 0..ELEMENTS {
        let n = 4 * i;
        let (near, far) = ([n + 1, n + 2, n + 3, n + 4], [n + 5, n + 6, n + 7, n + 8]);
        let ids: Vec<String> = near.iter().chain(&far).map(ToString::to_string).collect();
        writeln!(deck, "{},{}", i + 1, ids.join(",")).unwrap();
    }
    let tip = 4 * ELEMENTS;
    // The moment E I kappa, I = 1/12, as a couple of forces on the edges z = 0 and z = 1.
    let force = YOUNGS_MODULUS * CURVATURE / 12.0 / 2.0;
    write!(
        deck,
        "*BOUNDARY\n1,1,3\n2,1,1\n2,3,3\n3,1,1\n4,1,1\n\
         *MATERIAL,NAME=M\n*ELASTIC\n{YOUNGS_MODULUS},0.3\n\
         *SOLID SECTION,ELSET=EALL,MATERIAL=M\n*STEP\n*STATIC\n*CLOAD\n\
         {},1,{force}\n{},1,{force}\n{},1,-{force}\n{},1,-{force}\n*END STEP\n",
        tip + 1,
        tip + 2,
        tip + 3,
        tip + 4,
    )
    .unwrap();
    let analysis = common::in_memory::succeeded(common::in_memory::solve_text("strip.inp", &deck));
    let displacements = &analysis.steps[0].result.displacements;
    let deflection = displacements[tip + 1][2];
    deflection / (CURVATURE * LENGTH * LENGTH / 2.0)
}

#[test]
fn c3d8i_bends_like_a_beam_where_c3d8_locks() {
    assert_ratio("C3D8I", bent_strip_ratio("C3D8I"), 1.0, 0.01);
    let locked = bent_strip_ratio("C3D8");
    assert!(locked > 0.0 && locked < 0.5, "C3D8: ratio {locked}");
}

#[test]
fn benchmark_mh_straight_beam_rectangular_c3d8i_n1_matches_ccx() {
    common::assert_deck_matches_ccx("mh_straight_beam_rectangular_c3d8i_n1");
}

#[test]
fn benchmark_cooks_membrane_plane_stress_cps8r_n4_matches_ccx() {
    common::assert_deck_matches_ccx("cooks_membrane_plane_stress_cps8r_n4");
}

#[test]
fn benchmark_mh_straight_beam_trapezoidal_c3d20_n1_matches_ccx() {
    common::assert_deck_matches_ccx("mh_straight_beam_trapezoidal_c3d20_n1");
}

#[test]
fn benchmark_mh_curved_beam_c3d20r_n1_matches_ccx() {
    common::assert_deck_matches_ccx("mh_curved_beam_c3d20r_n1");
}

#[test]
fn benchmark_mh_twisted_beam_c3d20_n1_matches_ccx() {
    common::assert_deck_matches_ccx("mh_twisted_beam_c3d20_n1");
}

#[test]
fn benchmark_mh_cylinder_nu4999_c3d20r_n1_matches_ccx() {
    common::assert_deck_matches_ccx("mh_cylinder_nu4999_c3d20r_n1");
}

#[test]
fn benchmark_mh_cylinder_nu4999_c3d8_n1_matches_ccx() {
    common::assert_deck_matches_ccx("mh_cylinder_nu4999_c3d8_n1");
}

#[test]
fn benchmark_cooks_membrane_c3d20_n4_matches_ccx() {
    common::assert_deck_matches_ccx("cooks_membrane_c3d20_n4");
}
