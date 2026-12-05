//! Orthotropic block in uniaxial tension: a unit cube under a unit traction on x=1 with
//! rollers on x=0, y=0, z=0 must reproduce the closed-form compliance solution
//! (eps_1 = s/E1, eps_2 = -nu12 s/E1, eps_3 = -nu13 s/E1 along the material axes).
//! Constants are chosen so every exact value is representable in the 7 printed digits.

mod common;

const STRESS: f64 = 1.0;
const E1: f64 = 1000.0;
const E2: f64 = 500.0;
const E3: f64 = 800.0;
const NU12: f64 = 0.25;
const NU13: f64 = 0.125;
const NU23: f64 = 0.25;

const STRESS_BLOCK: &str = "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)";
const STRAIN_BLOCK: &str = "strains (elem, integ.pnt.,exx,eyy,ezz,exy,exz,eyz)";

fn block_deck(orientation: &str, section_extra: &str, print_options: &str) -> String {
    format!(
        "*NODE,NSET=NALL\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n\
         *ELEMENT,TYPE=C3D8,ELSET=EALL\n1,1,2,3,4,5,6,7,8\n\
         *BOUNDARY\n1,1,3\n4,1\n4,3\n5,1,2\n8,1\n2,2,3\n3,3\n6,2\n\
         *MATERIAL,NAME=LAMINA\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n\
         {E1},{E2},{E3},{NU12},{NU13},{NU23},300.,200.,\n100.\n\
         {orientation}\
         *SOLID SECTION,ELSET=EALL,MATERIAL=LAMINA{section_extra}\n\
         *STEP\n*STATIC\n*CLOAD\n2,1,0.25\n3,1,0.25\n6,1,0.25\n7,1,0.25\n\
         *NODE PRINT,NSET=NALL\nU\n*EL PRINT,ELSET=EALL{print_options}\nS,E\n*END STEP\n"
    )
}

fn assert_every_point(dat: &common::dat::DatFile, kind: &str, exact: [f64; 6], suffix: &str) {
    let block = dat.block(0, kind, "EALL");
    assert_eq!(block.rows.len(), 8, "{kind}");
    let scale = exact.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for row in &block.rows {
        assert_eq!(row.suffix, suffix, "{kind} row suffix");
        for (got, want) in row.values.iter().zip(exact) {
            assert!(
                (got - want).abs() <= 1e-10 * scale,
                "{kind}, point {}: {:?} vs closed form {exact:?}",
                row.ids[1],
                row.values
            );
        }
    }
}

fn run_block(deck: &str) -> common::dat::DatFile {
    let run = common::run_deck("block", deck);
    assert!(run.succeeded(), "ccx-rs failed:\n{}", run.stderr);
    run.dat()
}

#[test]
fn orthotropic_block_in_tension_along_material_axis_1_matches_closed_form_compliance() {
    let dat = run_block(&block_deck("", "", ""));
    let strain = [
        STRESS / E1,
        -NU12 * STRESS / E1,
        -NU13 * STRESS / E1,
        0.0,
        0.0,
        0.0,
    ];
    assert_every_point(&dat, STRESS_BLOCK, [STRESS, 0.0, 0.0, 0.0, 0.0, 0.0], "");
    assert_every_point(&dat, STRAIN_BLOCK, strain, "");

    let displacements = dat.block(0, "displacements (vx,vy,vz)", "NALL");
    let node_7 = displacements.rows.iter().find(|r| r.ids[0] == 7).unwrap();
    for (got, want) in node_7.values.iter().zip(&strain[..3]) {
        assert!(
            (got - want).abs() <= 1e-10 * strain[0],
            "{:?}",
            node_7.values
        );
    }
}

/// Material axes rotated 90 degrees about z: local 1 = global y, local 2 = -global x, so the
/// global x load is uniaxial tension along material axis 2.
const QUARTER_TURN: &str = "*ORIENTATION,NAME=TURN\n0.,1.,0.,-1.,0.,0.\n";

fn axis_2_tension_local_strain() -> [f64; 6] {
    let nu21 = NU12 * E2 / E1;
    [
        -nu21 * STRESS / E2,
        STRESS / E2,
        -NU23 * STRESS / E2,
        0.0,
        0.0,
        0.0,
    ]
}

#[test]
fn rotated_orthotropic_block_follows_axis_2_compliance_and_prints_in_material_axes() {
    let dat = run_block(&block_deck(QUARTER_TURN, ",ORIENTATION=TURN", ""));
    let suffix = format!(" {:<20}", "TURN");
    assert_every_point(
        &dat,
        STRESS_BLOCK,
        [0.0, STRESS, 0.0, 0.0, 0.0, 0.0],
        &suffix,
    );
    assert_every_point(&dat, STRAIN_BLOCK, axis_2_tension_local_strain(), &suffix);
}

#[test]
fn rotated_orthotropic_block_prints_global_axes_with_global_yes() {
    let dat = run_block(&block_deck(
        QUARTER_TURN,
        ",ORIENTATION=TURN",
        ",GLOBAL=YES",
    ));
    let [e1, e2, e3, ..] = axis_2_tension_local_strain();
    assert_every_point(&dat, STRESS_BLOCK, [STRESS, 0.0, 0.0, 0.0, 0.0, 0.0], "");
    assert_every_point(&dat, STRAIN_BLOCK, [e2, e1, e3, 0.0, 0.0, 0.0], "");
}

/// A distribution whose element entry carries the quarter turn (its default entry does not)
/// gives the same output as the single `*ORIENTATION` with that turn.
#[test]
fn distribution_giving_every_element_the_same_axes_equals_a_single_orientation() {
    let single = run_block(&block_deck(QUARTER_TURN, ",ORIENTATION=TURN", ""));
    for element in ["1", "EALL"] {
        let distribution = format!(
            "*DISTRIBUTION,NAME=DI\n,1.,0.,0.,0.,1.,0.\n{element},0.,1.,0.,-1.,0.,0.\n\
             *ORIENTATION,NAME=TURN\nDI\n"
        );
        let distributed = run_block(&block_deck(&distribution, ",ORIENTATION=TURN", ""));
        assert_eq!(distributed, single, "element entry {element}");
    }
}
