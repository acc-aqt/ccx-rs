//! `*SECTION PRINT` SOF/SOM (ccx sectionprints.f, printoutface.f): reading the card, and the
//! section forces and moments it prints checked against statics.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

const MESH: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE,NAME=TOP
1,S2
*BOUNDARY
1,1,3
2,1,3
3,1,3
4,1,3
";

/// The deck with `card` (keyword line and data) inside a static step; the card is on line 25.
fn deck_with(card: &str) -> String {
    format!("{MESH}*STEP\n*STATIC\n{card}\n*END STEP\n")
}

#[test]
fn sof_and_som_on_an_element_surface_are_accepted() {
    for labels in ["SOF", "SOM", "SOF,SOM", "SOAREA"] {
        let deck = deck_with(&format!("*SECTION PRINT,SURFACE=TOP,NAME=SP1\n{labels}"));
        succeeded(solve_text("sp.inp", &deck));
    }
}

#[test]
fn section_print_outside_a_step_is_an_error() {
    let deck =
        format!("{MESH}*SECTION PRINT,SURFACE=TOP,NAME=SP1\nSOF\n*STEP\n*STATIC\n*END STEP\n");
    assert_fails_with(
        solve_text("sp.inp", &deck),
        &["*SECTIONPRINT is only allowed inside a *STEP", "line 23"],
    );
}

#[test]
fn section_print_requires_surface_and_name() {
    let no_surface = deck_with("*SECTION PRINT,NAME=SP1\nSOF");
    assert_fails_with(
        solve_text("sp.inp", &no_surface),
        &["*SECTIONPRINT requires SURFACE=", "line 25"],
    );
    let no_name = deck_with("*SECTION PRINT,SURFACE=TOP\nSOF");
    assert_fails_with(
        solve_text("sp.inp", &no_name),
        &["*SECTIONPRINT requires NAME=", "line 25"],
    );
}

#[test]
fn an_undefined_surface_is_an_error() {
    let deck = deck_with("*SECTION PRINT,SURFACE=NOPE,NAME=SP1\nSOF");
    assert_fails_with(
        solve_text("sp.inp", &deck),
        &["surface NOPE is not defined", "line 25"],
    );
}

#[test]
fn unsupported_section_print_outputs_are_errors() {
    for label in ["DRAG", "FLUX", "S"] {
        let deck = deck_with(&format!("*SECTION PRINT,SURFACE=TOP,NAME=SP1\nSOF,{label}"));
        assert_fails_with(
            solve_text("sp.inp", &deck),
            &[
                &format!("unsupported *SECTION PRINT output {label}"),
                "line 26",
            ],
        );
    }
}

#[test]
fn unsupported_section_print_parameters_are_errors() {
    for (parameter, name) in [
        ("FREQUENCYF=2", "FREQUENCYF"),
        ("TIME POINTS=T1", "TIMEPOINTS"),
    ] {
        let deck = deck_with(&format!(
            "*SECTION PRINT,SURFACE=TOP,NAME=SP1,{parameter}\nSOF"
        ));
        assert_fails_with(
            solve_text("sp.inp", &deck),
            &[
                &format!("unsupported parameter {name} on *SECTIONPRINT"),
                "line 25",
            ],
        );
    }
}

/// The `area, normal force, shear force, torque, bending moment` row of `surface`.
fn section_resultants(dat: &common::dat::DatFile, surface: &str) -> [f64; 5] {
    let kind = "statistics: area, normal force (+ = tension), shear force (size), torque and \
                bending moment (size)";
    let values = &dat.block(0, kind, surface).rows[0].values;
    values.as_slice().try_into().expect("five values")
}

fn run_dat(name: &str) -> common::dat::DatFile {
    let run = common::run_stored_deck(name);
    assert!(run.succeeded(), "ccx-rs failed on {name}:\n{}", run.stderr);
    run.dat()
}

fn assert_relative(value: f64, exact: f64, limit: f64, what: &str) {
    let error = (value - exact).abs() / exact.abs();
    assert!(
        error < limit,
        "{what}: {value} vs {exact} (relative error {error:e})"
    );
}

/// Timoshenko cantilever (L = 5, end shear P = 100) cut at x = 2: beam theory gives the
/// shear force P and the bending moment P (L - x) = 300 on the cross section. C3D20R
/// (quadratic nodal stresses) gets both within 1e-4 on a 2 x 2 section; the linear
/// elements' convergence is in the bench series `cantilever_sections`.
#[test]
fn cantilever_section_force_is_the_tip_load_and_moment_is_p_times_lever_arm() {
    let deck = "cantilever_sections_c3d20r_n2";
    let [area, normal, shear, torque, bending] = section_resultants(&run_dat(deck), "CUT");
    assert_relative(area, 1.0, 1e-12, "area");
    assert!(normal.abs() < 1e-6 * 100.0, "normal force {normal}");
    assert!(torque.abs() < 1e-6 * 300.0, "torque {torque}");
    assert_relative(shear, 100.0, 1e-4, "shear force");
    assert_relative(bending, 300.0, 1e-4, "bending moment");
}

/// A C3D10 bar under a uniform end traction 50 on a 1 x 1 section: the stress is uniform,
/// so every cross section carries the applied load as tension, without shear. The 1e-5
/// left over comes from ccx's rounded C3D10 extrapolation literals, which ccx-rs copies.
#[test]
fn bar_in_tension_section_force_equals_the_applied_load() {
    let dat = run_dat("section_print_bar_c3d10");
    for surface in ["SUPPORT", "MIDDLE"] {
        let [area, normal, shear, torque, bending] = section_resultants(&dat, surface);
        assert_relative(area, 1.0, 1e-12, surface);
        assert_relative(normal, 50.0, 2e-5, surface);
        for (what, value) in [("shear", shear), ("torque", torque), ("bending", bending)] {
            assert!(value.abs() < 1e-9, "{surface}: {what} {value}");
        }
    }
}
