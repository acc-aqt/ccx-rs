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

const STEP_1_INCREMENT_1: &str = "
                        S T E P       1


                                INCREMENT     1

";

/// `blocks` after the header of step 1, increment 1.
fn in_increment_1(blocks: &str) -> String {
    format!("{STEP_1_INCREMENT_1}{blocks}")
}

/// The gate on a `.dat` file with one increment: the file matches itself; one changed value
/// (`value` replaced by `changed`), the missing row `row` and another increment number fail.
fn assert_dat_block_is_gated(
    reference: &str,
    kind: &str,
    (value, changed): (&str, &str),
    row: &str,
) {
    assert_eq!(compare(reference, reference), Ok(()));
    assert_eq!(
        reference.matches(value).count(),
        1,
        "{value:?} is not unique"
    );
    let error = compare(&reference.replacen(value, changed, 1), reference).unwrap_err();
    assert!(
        error.contains(kind) && error.contains("max|a-b|"),
        "{error}"
    );
    assert_eq!(reference.matches(row).count(), 1, "{row:?} is not unique");
    let error = compare(&reference.replacen(row, "", 1), reference).unwrap_err();
    assert!(error.contains(kind) && error.contains("rows"), "{error}");
    let renumbered = reference.replacen("INCREMENT     1", "INCREMENT     2", 1);
    let error = compare(&renumbered, reference).unwrap_err();
    assert!(error.contains("increments"), "{error}");
}

/// The CDIS and CSTR blocks of the suite deck friction1 (ccx 2.24), trimmed to three slave
/// nodes each.
const FRICTION1_CONTACT_PRINT: &str = "
 relative contact displacement (slave node,normal,tang1,tang2) for all contact elements and time 0.1000000E+01

       126 -1.363436E-05  4.791598E-05  4.788053E-05
       127 -1.229703E-05  4.638650E-05  2.388496E-05
       130 -1.229720E-05  2.390788E-05  4.636578E-05

 contact stress (slave node,press,tang1,tang2) for all contact elements and time 0.1000000E+01

       126  1.333483E+02  2.252051E+00  2.250385E+00
       127  1.199761E+02  2.180166E+00  1.122593E+00
       130  1.199778E+02  1.123670E+00  2.179192E+00
";

#[test]
fn relative_contact_displacements_are_gated() {
    let reference = in_increment_1(FRICTION1_CONTACT_PRINT);
    let file = dat::parse(&reference).unwrap();
    let block = file.block(
        0,
        "relative contact displacement (slave node,normal,tang1,tang2)",
        dat::ALL_CONTACT_ELEMENTS,
    );
    assert_eq!(block.time, 1.0);
    assert_eq!(block.rows[1].ids, [127]);
    assert_eq!(
        block.rows[1].values,
        [-1.229703e-5, 4.638650e-5, 2.388496e-5]
    );
    assert_dat_block_is_gated(
        &reference,
        "relative contact displacement",
        ("4.638650E-05", "4.638750E-05"),
        "       130 -1.229720E-05  2.390788E-05  4.636578E-05\n",
    );
}

#[test]
fn contact_stresses_are_gated() {
    assert_dat_block_is_gated(
        &in_increment_1(FRICTION1_CONTACT_PRINT),
        "contact stress (slave node,press,tang1,tang2)",
        ("1.199761E+02", "1.199961E+02"),
        "       130  1.199778E+02  1.123670E+00  2.179192E+00\n",
    );
}

/// The ELSE and CELS blocks of the suite deck contactenergy (ccx 2.24) with their totals, the
/// contact spring energy trimmed to three integration points of slave face 3 of element 2.
const CONTACTENERGY_ENERGIES: &str = "
 internal energy (element, energy) for set EALL and time  0.1000000E+01

         1  3.809524E-05
         2  1.904772E-04

 total internal energy for set EALL and time  0.1000000E+01

        2.285724E-04

 contact spring energy (slave element+face,energy) for all contact elements and time 0.1000000E+01

         2          3  1.125006E-06
         2          3  6.296991E-07
         2          3  6.619741E-07

 total contact spring energy for time  0.1000000E+01

        2.000010E-05
";

#[test]
fn contact_spring_energies_are_gated() {
    let reference = in_increment_1(CONTACTENERGY_ENERGIES);
    let file = dat::parse(&reference).unwrap();
    let block = file.block(
        0,
        "contact spring energy (slave element+face,energy)",
        dat::ALL_CONTACT_ELEMENTS,
    );
    assert_eq!(block.rows[2].ids, [2, 3]);
    assert_eq!(block.rows[2].values, [6.619741e-7]);
    assert_dat_block_is_gated(
        &reference,
        "contact spring energy (slave element+face,energy)",
        ("6.296991E-07", "6.297991E-07"),
        "         2          3  6.619741E-07\n",
    );
}

#[test]
fn the_total_contact_spring_energy_is_gated() {
    let reference = in_increment_1(CONTACTENERGY_ENERGIES);
    let file = dat::parse(&reference).unwrap();
    let block = file.block(0, "total contact spring energy", dat::ALL_CONTACT_ELEMENTS);
    assert_eq!(block.time, 1.0);
    assert!(block.rows[0].ids.is_empty());
    assert_eq!(block.rows[0].values, [2.000010e-5]);
    assert_dat_block_is_gated(
        &reference,
        "total contact spring energy",
        ("2.000010E-05", "2.000110E-05"),
        "        2.000010E-05\n",
    );
}

/// The .dat of the suite deck contact5 (ccx 2.24) without its first total force block: the CF
/// statistics of a contact pair follow a block of another kind.
const CONTACT5_DAT: &str = "
                        S T E P       1


                                INCREMENT     1


 total force (fx,fy,fz) for set NFIX and time  0.1000000E+01

        3.026943E-01  6.054093E-01  2.500000E+01


 statistics for slave set SSLAV, master set SMAST and time  0.1000000E+01

   total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)

    3.026943E-01  6.054093E-01  2.500000E+01  1.209191E+01 -1.229596E+01  1.513575E-01

   center of gravity and mean normal

    4.999820E-01  4.999640E-01  9.998468E-01  1.477360E-18  1.230919E-17 -1.000000E+00

   moment about the center of gravity(mx,my,mz)

    1.981246E-01 -9.905948E-02  1.115596E-10

   area,  normal force (+ = tension) and shear force (size)

    2.500000E-01 -2.500000E+01  6.768635E-01
";

#[test]
fn the_contact_force_statistics_of_a_pair_are_gated() {
    let reference = CONTACT5_DAT;
    let file = dat::parse(reference).unwrap();
    let pair = "SSLAV, master set SMAST";
    let kinds: Vec<&str> = file.increments[0]
        .blocks
        .iter()
        .filter(|block| block.set == pair)
        .map(|block| block.kind.as_str())
        .collect();
    assert_eq!(
        kinds,
        [
            "statistics: total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)",
            "statistics: center of gravity and mean normal",
            "statistics: moment about the center of gravity(mx,my,mz)",
            "statistics: area,  normal force (+ = tension) and shear force (size)",
        ]
    );
    let area = file.block(0, kinds[3], pair);
    assert_eq!(area.time, 1.0);
    assert_eq!(area.rows[0].values, [0.25, -25.0, 0.6768635]);

    assert_eq!(compare(reference, reference), Ok(()));
    // A part is gated like any block, against its largest value: here the moment 0.198.
    let changed = reference.replacen("-9.905948E-02", "-9.906048E-02", 1);
    let error = compare(&changed, reference).unwrap_err();
    assert!(
        error.contains("moment about the center of gravity") && error.contains("max|a-b|"),
        "{error}"
    );
    // Every part of the statistics has exactly one row.
    let row = "    1.981246E-01 -9.905948E-02  1.115596E-10\n";
    assert_eq!(reference.matches(row).count(), 1);
    let error = dat::parse(&reference.replacen(row, "", 1)).unwrap_err();
    assert!(error.contains("row without values"), "{error}");
    let renumbered = reference.replacen("INCREMENT     1", "INCREMENT     2", 1);
    let error = compare(&renumbered, reference).unwrap_err();
    assert!(error.contains("increments"), "{error}");
}

/// The CONTACT block of the suite deck cubes (ccx 2.24) at three slave nodes, as increment
/// `increment` of step 1.
fn cubes_contact_block(increment: u32, rows: &[&str]) -> String {
    let mut lines = vec![
        format!("    1PSTEP                         3{increment:>12}           1          "),
        "  100CL  101 1.000000000          40                     0    1           1".to_string(),
        " -4  CONTACT     6    1".to_string(),
        " -5  COPEN       1    1    0    0".to_string(),
        " -5  CSLIP1      1    1    0    0".to_string(),
        " -5  CSLIP2      1    1    0    0".to_string(),
        " -5  CPRESS      1    1    0    0".to_string(),
        " -5  CSHEAR1     1    1    0    0".to_string(),
        " -5  CSHEAR2     1    1    0    0".to_string(),
    ];
    lines.extend(rows.iter().map(|row| row.to_string()));
    lines.push(" -3".to_string());
    lines.join("\n")
}

const CUBES_CONTACT_ROWS: [&str; 3] = [
    " -1        21-1.00327E-05 1.60949E-05 1.60949E-05 1.00327E+02 1.60949E+00 1.60949E+00",
    " -1        22-1.00327E-05 1.60949E-05-1.60949E-05 1.00327E+02 1.60949E+00-1.60949E+00",
    " -1        29-1.00327E-05 1.60949E-05 1.30036E-17 1.00327E+02 1.60949E+00 1.30040E-12",
];

#[test]
fn the_frd_contact_block_is_read() {
    let file = frd::parse(&beamp2_frd(&[cubes_contact_block(1, &CUBES_CONTACT_ROWS)])).unwrap();
    let block = file.result(1, "CONTACT");
    let components: Vec<&str> = block.definition[1..]
        .iter()
        .map(|line| line[5..13].trim())
        .collect();
    assert_eq!(
        components,
        ["COPEN", "CSLIP1", "CSLIP2", "CPRESS", "CSHEAR1", "CSHEAR2"]
    );
    assert_eq!(block.rows[2].node, 29);
    assert_eq!(
        block.rows[2].values,
        [
            -1.00327e-5,
            1.60949e-5,
            1.30036e-17,
            100.327,
            1.60949,
            1.30040e-12
        ]
    );
}

#[test]
fn the_frd_contact_block_is_gated() {
    let reference = beamp2_frd(&[cubes_contact_block(1, &CUBES_CONTACT_ROWS)]);
    assert_eq!(compare_frd(&reference, &reference), Ok(()));

    let changed_pressure = reference.replacen(" 1.00327E+02", " 1.00337E+02", 1);
    let error = compare_frd(&changed_pressure, &reference).unwrap_err();
    assert!(error.contains("CONTACT block: node 21"), "{error}");

    let missing_row = beamp2_frd(&[cubes_contact_block(1, &CUBES_CONTACT_ROWS[..2])]);
    let error = compare_frd(&missing_row, &reference).unwrap_err();
    assert!(error.contains("CONTACT block: rows"), "{error}");

    let renumbered = beamp2_frd(&[cubes_contact_block(2, &CUBES_CONTACT_ROWS)]);
    let error = compare_frd(&renumbered, &reference).unwrap_err();
    assert!(error.contains("increments"), "{error}");
}

/// A clearance of 1e-5 next to a pressure of 100: against the largest value of the block the
/// clearances and slips would not be compared at all. They are gated against the largest
/// relative displacement, the stresses against the largest stress.
#[test]
fn the_frd_contact_block_gates_displacements_and_stresses_separately() {
    let reference = beamp2_frd(&[cubes_contact_block(1, &CUBES_CONTACT_ROWS)]);
    let changed_clearance = reference.replacen("-1.00327E-05", "-1.00427E-05", 1);
    let error = compare_frd(&changed_clearance, &reference).unwrap_err();
    assert!(error.contains("CONTACT block: node 21"), "{error}");
    // Round-off noise of a component stays inside the gate of that component.
    let noise = reference.replacen(" 1.30040E-12", "-2.71051E-13", 1);
    assert_eq!(compare_frd(&noise, &reference), Ok(()));
}

#[test]
fn the_total_internal_energy_is_gated() {
    let reference = in_increment_1(CONTACTENERGY_ENERGIES);
    let file = dat::parse(&reference).unwrap();
    let block = file.block(0, "total internal energy", "EALL");
    assert!(block.rows[0].ids.is_empty());
    assert_eq!(block.rows[0].values, [2.285724e-4]);
    assert_dat_block_is_gated(
        &reference,
        "total internal energy",
        ("2.285724E-04", "2.285824E-04"),
        "        2.285724E-04\n",
    );
}
