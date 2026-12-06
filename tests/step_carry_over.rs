//! What carries over from step to step: loads and boundaries with OP=NEW/MOD, FIXED,
//! amplitudes over total time, and print and file requests. Decks are held in memory; the
//! print and file requests only show in the output files, so those run the binary.

mod common;

use ccx_rs::{Analysis, Diagnostic};

const E: f64 = 210000.0;

/// A unit C3D8 cube held on its symmetry planes x=0, y=0 and z=0; free otherwise.
const MODEL: &str = "\
*NODE,NSET=NALL
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*NSET,NSET=XMAX
2,3,6,7
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*BOUNDARY
1,1,3
4,1,1
4,3,3
5,1,2
8,1,1
";

/// The symmetry boundaries of `MODEL`, to restate after `*BOUNDARY,OP=NEW`.
const SYMMETRY: &str = "\
1,1,3
4,1,1
4,3,3
5,1,2
8,1,1
";

fn solve_steps(steps: &str) -> Analysis {
    common::in_memory::succeeded(common::in_memory::solve_text(
        "job.inp",
        &format!("{MODEL}{steps}"),
    ))
}

/// The x displacement of node 7 (on the loaded face x=1) in each step.
fn tip_displacements(analysis: &Analysis) -> Vec<f64> {
    analysis
        .steps
        .iter()
        .map(|step| step.result.displacements[7][0])
        .collect()
}

/// Asserts each step's tip displacement equals that of a uniaxial pull with total force
/// `forces[i]` on the face x=1 (u = F / E).
fn assert_pulled_by(analysis: &Analysis, forces: &[f64]) {
    let tips = tip_displacements(analysis);
    assert_eq!(tips.len(), forces.len(), "step count");
    for (step, (tip, force)) in tips.iter().zip(forces).enumerate() {
        let exact = force / E;
        assert!(
            (tip - exact).abs() <= 1e-12 / E,
            "step {}: u = {tip:e}, exact {exact:e} (tips {tips:?})",
            step + 1
        );
    }
}

fn op_new_notice(keyword: &str) -> Diagnostic {
    Diagnostic::Info(common::op_new_notice(keyword))
}

#[test]
fn cloads_carry_over_add_within_a_step_and_are_replaced_in_a_later_step() {
    let analysis = solve_steps(
        "\
*STEP
*STATIC
*CLOAD
XMAX,1,0.25
*END STEP
*STEP
*STATIC
*END STEP
*STEP
*STATIC
*CLOAD
XMAX,1,0.5
*CLOAD
XMAX,1,0.25
*END STEP
*STEP
*STATIC
*CLOAD,OP=MOD
XMAX,1,0.125
*END STEP
",
    );

    assert!(analysis.diagnostics.is_empty());
    assert_pulled_by(&analysis, &[1.0, 1.0, 3.0, 0.5]);
}

#[test]
fn cload_op_new_removes_the_loads_of_earlier_steps() {
    let analysis = solve_steps(
        "\
*STEP
*STATIC
*CLOAD
2,1,0.25
3,1,0.25
6,1,0.25
7,1,0.25
*END STEP
*STEP
*STATIC
*CLOAD,OP=NEW
*END STEP
*STEP
*STATIC
*CLOAD,OP=NEW
XMAX,1,0.5
*END STEP
",
    );

    assert_pulled_by(&analysis, &[1.0, 0.0, 2.0]);
}

#[test]
fn dload_op_new_removes_pressures_and_gravity_alike() {
    let analysis = solve_steps(
        "\
*DENSITY
1.
*STEP
*STATIC
*DLOAD
1,P4,-1.
*END STEP
*STEP
*STATIC
*DLOAD,OP=NEW
*END STEP
",
    );

    // Face 4 of a C3D8 is x=1; a negative pressure pulls it outwards.
    assert_pulled_by(&analysis, &[1.0, 0.0]);
}

#[test]
fn boundary_op_mod_replaces_a_value_and_op_new_removes_earlier_boundaries() {
    let analysis = solve_steps(&format!(
        "\
*STEP
*STATIC
*BOUNDARY
XMAX,1,1,0.001
*END STEP
*STEP
*STATIC
*BOUNDARY,OP=MOD
XMAX,1,1,0.002
*END STEP
*STEP
*STATIC
*END STEP
*STEP
*STATIC
*BOUNDARY,OP=NEW
{SYMMETRY}*END STEP
"
    ));

    assert_eq!(tip_displacements(&analysis), [0.001, 0.002, 0.002, 0.0]);
}

#[test]
fn fixed_holds_the_displacement_at_the_end_of_the_previous_step() {
    let analysis = solve_steps(
        "\
*STEP
*STATIC
*CLOAD
XMAX,1,0.25
*END STEP
*STEP
*STATIC
*BOUNDARY,FIXED
XMAX,1,1
*CLOAD,OP=MOD
XMAX,1,0.5
*END STEP
*STEP
*STATIC
*CLOAD,OP=MOD
XMAX,1,0.75
*END STEP
*STEP
*STATIC
*BOUNDARY,OP=MOD
XMAX,1,1,0.001
*END STEP
",
    );

    let tips = tip_displacements(&analysis);
    assert_pulled_by(&analysis, &[1.0, 1.0, 1.0, E * 0.001]);
    // The value is copied, not recomputed: bit-for-bit the step 1 displacement.
    assert_eq!(tips[1].to_bits(), tips[0].to_bits());
    assert_eq!(tips[2].to_bits(), tips[0].to_bits());
}

#[test]
fn boundary_op_new_removes_fixed_boundaries() {
    let analysis = solve_steps(&format!(
        "\
*STEP
*STATIC
*CLOAD
XMAX,1,0.25
*END STEP
*STEP
*STATIC
*BOUNDARY,FIXED
XMAX,1,1
*END STEP
*STEP
*STATIC
*BOUNDARY,OP=NEW
{SYMMETRY}*CLOAD,OP=MOD
XMAX,1,0.5
*END STEP
"
    ));

    assert_pulled_by(&analysis, &[1.0, 1.0, 2.0]);
}

#[test]
fn total_time_amplitudes_follow_the_total_time_over_steps() {
    let analysis = solve_steps(
        "\
*AMPLITUDE,NAME=RAMP,TIME=TOTAL TIME
0.,0.,4.,1.
*STEP
*STATIC
0.1,1.
*CLOAD,AMPLITUDE=RAMP
XMAX,1,1.
*END STEP
*STEP
*STATIC
0.1,2.
*END STEP
*STEP
*STATIC
0.1,1.
*END STEP
",
    );

    let total_times: Vec<f64> = analysis.steps.iter().map(|s| s.total_time).collect();
    assert_eq!(total_times, [1.0, 3.0, 4.0]);
    // RAMP is 1/4, 3/4 and 1 at total times 1, 3 and 4.
    assert_pulled_by(&analysis, &[1.0, 3.0, 4.0]);
}

#[test]
fn time_delay_shifts_the_amplitude_of_a_concentrated_load_back_in_time() {
    let analysis = solve_steps(
        "\
*AMPLITUDE,NAME=RAMP,TIME=TOTAL TIME
0.,0.,4.,1.
*AMPLITUDE,NAME=STEPRAMP
0.,0.,4.,1.
*STEP
*STATIC
0.1,1.
*CLOAD,AMPLITUDE=RAMP,TIME DELAY=1.
XMAX,1,1.
*END STEP
*STEP
*STATIC
0.1,2.
*END STEP
*STEP
*STATIC
0.1,1.
*CLOAD,OP=NEW,AMPLITUDE=STEPRAMP,TIME DELAY=-2.
XMAX,1,1.
*END STEP
",
    );

    // RAMP is 0 and 1/2 at total times 1-1 and 3-1, STEPRAMP 3/4 at step time 1+2.
    assert_pulled_by(&analysis, &[0.0, 2.0, 3.0]);
}

#[test]
fn step_time_amplitudes_keep_their_end_of_step_value_in_later_steps() {
    let analysis = solve_steps(
        "\
*AMPLITUDE,NAME=HALF
0.,0.,2.,1.
*STEP
*STATIC
0.1,1.
*CLOAD,AMPLITUDE=HALF
XMAX,1,1.
*END STEP
*STEP
*STATIC
0.1,2.
*END STEP
",
    );

    // HALF is 1/2 at the end of step 1; step 2 is 2 long but keeps that value.
    assert_pulled_by(&analysis, &[2.0, 2.0]);
}

#[test]
fn op_new_on_a_later_card_of_its_kind_in_a_step_is_ignored_with_a_notice() {
    let analysis = solve_steps(
        "\
*DENSITY
1.
*STEP
*STATIC
*CLOAD
XMAX,1,0.25
*CLOAD,OP=NEW
XMAX,1,0.25
*BOUNDARY
2,2,2,0.
*BOUNDARY,OP=NEW
2,2,2,0.
*DLOAD
1,P4,-1.
*DLOAD,OP=NEW
EALL,GRAV,0.,1.,0.,0.
*END STEP
",
    );

    assert_eq!(
        analysis.diagnostics,
        [
            op_new_notice("*CLOAD"),
            op_new_notice("*BOUNDARY"),
            op_new_notice("*DLOAD or *DSLOAD"),
        ]
    );
    assert_pulled_by(&analysis, &[3.0]);
}

/// Print and file requests over four steps: set in step 1, carried in step 2, node requests
/// replaced in step 3 and element requests replaced in step 4.
const REQUESTS: &str = "\
*STEP
*STATIC
*CLOAD
XMAX,1,0.25
*NODE PRINT,NSET=NALL
U
*EL PRINT,ELSET=EALL
S
*NODE FILE
U
*EL FILE
S
*END STEP
*STEP
*STATIC
*END STEP
*STEP
*STATIC
*NODE PRINT,NSET=XMAX
RF
*NODE PRINT,NSET=NALL
U
*NODE FILE
RF
*END STEP
*STEP
*STATIC
*EL PRINT,ELSET=EALL
E
*EL FILE
E
*END STEP
";

/// The leading word of each `.dat` block kind with its set, per increment (one per step in these linear decks).
fn dat_blocks(run: &common::JobRun) -> Vec<Vec<String>> {
    run.dat()
        .increments
        .iter()
        .map(|step| {
            step.blocks
                .iter()
                .map(|b| format!("{} {}", b.kind.split(' ').next().unwrap(), b.set))
                .collect()
        })
        .collect()
}

#[test]
fn the_first_print_request_of_a_kind_in_a_step_replaces_earlier_ones_otherwise_they_carry_over() {
    let run = common::run_deck("requests", &format!("{MODEL}{REQUESTS}"));

    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
    // A replaced kind is removed and its new requests appended, after the carried ones.
    assert_eq!(
        dat_blocks(&run),
        [
            vec!["displacements NALL", "stresses EALL"],
            vec!["displacements NALL", "stresses EALL"],
            vec!["stresses EALL", "forces XMAX", "displacements NALL"],
            vec!["forces XMAX", "displacements NALL", "strains EALL"],
        ]
    );
}

#[test]
fn the_first_file_request_of_a_kind_in_a_step_replaces_earlier_ones_otherwise_they_carry_over() {
    let run = common::run_deck("requests", &format!("{MODEL}{REQUESTS}"));

    assert!(run.succeeded(), "stderr:\n{}", run.stderr);
    let names = |step: usize| -> Vec<String> {
        run.frd()
            .result_names()
            .into_iter()
            .filter(|(s, _)| *s == step)
            .map(|(_, name)| name)
            .collect()
    };
    assert_eq!(names(1), ["DISP", "STRESS", "ERROR"]);
    assert_eq!(names(2), ["DISP", "STRESS", "ERROR"]);
    assert_eq!(names(3), ["STRESS", "FORC", "ERROR"]);
    assert_eq!(names(4), ["TOSTRAIN", "FORC"]);
}
