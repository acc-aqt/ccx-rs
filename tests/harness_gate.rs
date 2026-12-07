//! The .dat and .frd accuracy gates used for every ccx comparison (tests/common/dat.rs,
//! tests/common/frd.rs).

mod common;

use common::{dat, frd};

fn rf_with_totals(rf_node_2: &str, total_x: &str) -> String {
    format!(
        "
                        S T E P       1


                                INCREMENT     1


 forces (fx,fy,fz) for set NALL and time  0.1000000E+01

         1  1.000000E+01  0.000000E+00  0.000000E+00
         2 {rf_node_2}  0.000000E+00  0.000000E+00

 total force (fx,fy,fz) for set NALL and time  0.1000000E+01

       {total_x}  0.000000E+00  0.000000E+00"
    )
}

fn compare(actual: &str, reference: &str) -> Result<(), String> {
    dat::compare(
        &dat::parse(actual).unwrap(),
        &dat::parse(reference).unwrap(),
        common::GATE_RELATIVE,
    )
}

#[test]
fn totals_of_a_set_whose_reactions_cancel_are_gated_against_the_reaction_scale() {
    // Free and fixed nodes in one set: the total is round-off noise in both solvers.
    let reference = rf_with_totals("-1.000000E+01", " 1.776357E-15");
    let actual = rf_with_totals("-1.000000E+01", "-5.329071E-12");
    assert_eq!(compare(&actual, &reference), Ok(()));
}

#[test]
fn totals_that_differ_beyond_the_reaction_scale_still_fail() {
    let reference = rf_with_totals("-1.000000E+01", " 1.776357E-15");
    let actual = rf_with_totals("-1.000000E+01", " 2.000000E-04");
    let error = compare(&actual, &reference).unwrap_err();
    assert!(error.contains("total force"), "{error}");
}

fn state_variables(strain: &str) -> String {
    format!(
        "
                        S T E P       1


                                INCREMENT     1


 internal state variables (elem, integ.pnt.,values) for set EALL and time  0.1000000E+01

         5   1  1.000000E+02 {strain}
"
    )
}

/// The state variables of a law are different quantities (a hardening stress of 100 next to
/// a slip of 2e-4), so each column is gated against its own largest value.
#[test]
fn state_variables_are_gated_component_by_component() {
    let reference = state_variables(" 2.000000E-04");
    assert_eq!(compare(&reference, &reference), Ok(()));
    let error = compare(&state_variables(" 2.000100E-04"), &reference).unwrap_err();
    assert!(error.contains("internal state variables"), "{error}");
}

/// What ccx writes for a `*NO ANALYSIS` step with print requests.
const NO_ANALYSIS_STEP: &str = "\n                        S T E P       1\n\n";

#[test]
fn a_no_analysis_step_header_is_the_end_of_the_file() {
    let file = dat::parse(NO_ANALYSIS_STEP).unwrap();
    assert_eq!(file.increments.len(), 1);
    assert_eq!(file.increments[0].increment, None);
    assert!(file.increments[0].blocks.is_empty());
}

#[test]
fn a_no_analysis_step_differs_from_a_solved_one() {
    let solved = "\n                        S T E P       1\n\n\n                                INCREMENT     1\n\n";
    let error = compare(solved, NO_ANALYSIS_STEP).unwrap_err();
    assert!(error.contains("increments"), "{error}");
}

/// ccx 2.24 output of the suite deck beamptrans, trimmed to its first three increments of
/// step 2: a later increment of a step starts with a bare `INCREMENT n` line.
const BEAMPTRANS_DAT: &str = "
                        S T E P       1


                                INCREMENT     1


 displacements (vx,vy,vz) for set N1 and time  0.1000000E+01

         5 -6.949969E-03 -6.949969E-03 -1.352023E-03

                        S T E P       2


                                INCREMENT     1


 displacements (vx,vy,vz) for set N1 and time  0.1100000E+01

         5 -5.530395E-03 -6.980016E-03 -1.216297E-03

                                INCREMENT     2


 displacements (vx,vy,vz) for set N1 and time  0.1200000E+01

         5 -4.110709E-03 -7.010030E-03 -1.080858E-03

                                INCREMENT     3


 displacements (vx,vy,vz) for set N1 and time  0.1350000E+01

         5 -1.980964E-03 -7.054987E-03 -8.782343E-04
";

#[test]
fn every_increment_of_a_step_is_read_with_its_time() {
    let file = dat::parse(BEAMPTRANS_DAT).unwrap();
    let increments: Vec<(u32, Option<u32>, f64)> = file
        .increments
        .iter()
        .map(|inc| (inc.step, inc.increment, inc.blocks[0].time))
        .collect();
    assert_eq!(
        increments,
        [
            (1, Some(1), 1.0),
            (2, Some(1), 1.1),
            (2, Some(2), 1.2),
            (2, Some(3), 1.35)
        ]
    );
    assert_eq!(
        file.increments[3].blocks[0].rows[0].values,
        [-1.980964e-3, -7.054987e-3, -8.782343e-4]
    );
}

#[test]
fn a_multi_increment_step_matches_itself() {
    assert_eq!(compare(BEAMPTRANS_DAT, BEAMPTRANS_DAT), Ok(()));
}

#[test]
fn a_missing_increment_fails_the_gate() {
    let (without_last, _) = BEAMPTRANS_DAT
        .split_once("\n                                INCREMENT     3\n")
        .unwrap();
    let error = compare(without_last, BEAMPTRANS_DAT).unwrap_err();
    assert!(error.contains("increments"), "{error}");
}

#[test]
fn a_differing_increment_time_fails_the_gate() {
    let shifted = BEAMPTRANS_DAT.replace("0.1350000E+01", "0.1400000E+01");
    let error = compare(&shifted, BEAMPTRANS_DAT).unwrap_err();
    assert!(error.contains("increment 3"), "{error}");
    assert!(error.contains("time 1.4 vs reference 1.35"), "{error}");
}

/// One DISP block of the suite deck beamp2 (ccx 2.24), node 5 only.
fn beamp2_disp_block(block: u32, increment: u32, time: &str, row: &str) -> String {
    [
        format!("    1PSTEP{block:>26}{increment:>12}           1          "),
        format!(
            "  100CL  10{block}{time}         261                     0    {block}           1"
        ),
        " -4  DISP        4    1".to_string(),
        " -5  D1          1    2    1    0".to_string(),
        " -5  D2          1    2    2    0".to_string(),
        " -5  D3          1    2    3    0".to_string(),
        " -5  ALL         1    2    0    0    1ALL".to_string(),
        format!(" -1         5{row}"),
        " -3".to_string(),
    ]
    .join("\n")
}

/// The ccx 2.24 .frd of beamp2 trimmed to one node, one element and the DISP blocks of its
/// first step, which has two increments.
fn beamp2_frd(blocks: &[String]) -> String {
    let mesh = [
        "    1C",
        "    2C                             1                                     1",
        " -1         5 0.00000E+00 0.00000E+00 8.00000E+00",
        " -3",
        "    3C                             1                                     1",
        " -1         1    4    0    1",
        " -2         5",
        " -3",
    ];
    let mut lines: Vec<String> = mesh.iter().map(|l| l.to_string()).collect();
    lines.extend(blocks.iter().cloned());
    lines.push(" 9999\n".to_string());
    lines.join("\n")
}

fn frd_increment_1() -> String {
    beamp2_disp_block(1, 1, " 5.00000E-01", "-2.02767E-05 4.38597E-02 3.94598E-03")
}

fn frd_increment_2(time: &str) -> String {
    beamp2_disp_block(2, 2, time, "-4.02325E-05 8.77453E-02 7.60284E-03")
}

fn compare_frd(actual: &str, reference: &str) -> Result<(), String> {
    frd::compare(
        &frd::parse(actual).unwrap(),
        &frd::parse(reference).unwrap(),
        common::GATE_RELATIVE,
    )
}

#[test]
fn frd_increments_of_one_step_match_themselves() {
    let reference = beamp2_frd(&[frd_increment_1(), frd_increment_2(" 1.000000000")]);
    assert_eq!(compare_frd(&reference, &reference), Ok(()));
}

#[test]
fn a_missing_frd_increment_fails_the_gate() {
    let reference = beamp2_frd(&[frd_increment_1(), frd_increment_2(" 1.000000000")]);
    let actual = beamp2_frd(&[frd_increment_1()]);
    let error = compare_frd(&actual, &reference).unwrap_err();
    assert!(error.contains("increments"), "{error}");
}

/// An SDV block of two state variables at node 5, the second on the scale of a strain.
fn frd_state_variables(strain: &str) -> String {
    let block = [
        "    1PSTEP                         1           1           1          ",
        "  100CL  101 1.000000000         261                     0    1           1",
        " -4  SDV         2    1",
        " -5  SDV1        1    1    0    0",
        " -5  SDV2        1    1    0    0",
    ]
    .join("\n");
    beamp2_frd(&[format!("{block}\n -1         5 1.00000E+02{strain}\n -3")])
}

#[test]
fn frd_state_variables_are_gated_component_by_component() {
    let reference = frd_state_variables(" 2.00000E-04");
    assert_eq!(compare_frd(&reference, &reference), Ok(()));
    // One unit in the last printed digit stays inside the gate.
    let last_digit = frd_state_variables(" 2.00001E-04");
    assert_eq!(compare_frd(&last_digit, &reference), Ok(()));
    let error = compare_frd(&frd_state_variables(" 2.00100E-04"), &reference).unwrap_err();
    assert!(error.contains("SDV"), "{error}");
}

#[test]
fn a_differing_frd_increment_time_fails_the_gate() {
    let reference = beamp2_frd(&[frd_increment_1(), frd_increment_2(" 1.000000000")]);
    let actual = beamp2_frd(&[frd_increment_1(), frd_increment_2(" 9.00000E-01")]);
    let error = compare_frd(&actual, &reference).unwrap_err();
    assert!(error.contains("increment 2"), "{error}");
    assert!(error.contains("time 0.9 vs reference 1"), "{error}");
}
