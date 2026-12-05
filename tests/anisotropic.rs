//! `*ELASTIC, TYPE=ANISO`: 21 constants in ccx order (D1111, D1122, D2222, D1133, D2233,
//! D3333, D1112, D2212, D3312, D1212, D1113, D2213, D3313, D1213, D1313, D1123, D2223,
//! D3323, D1223, D1323, D2323), checked against TYPE=ORTHO, a patch test and a rotation done
//! by hand.

mod common;

use std::fmt::Write as _;

use common::in_memory::{assert_same_results, solve_text, succeeded};

/// Fully populated, positive definite (diagonally dominant), all constants distinct.
const ANISO: [f64; 21] = [
    300000., 110000., 320000., 130000., 140000., 350000., 16000., 17000., 18000., 90000., 20000.,
    21000., 22000., 23000., 95000., 25000., 26000., 27000., 28000., 29000., 100000.,
];

/// The 21 constants as `*ELASTIC, TYPE=ANISO` data lines (8 + 8 + 5).
fn aniso_lines(c: &[f64; 21]) -> String {
    let line = |values: &[f64]| {
        values
            .iter()
            .map(|v| format!("{v:e}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    format!(
        "{}\n{}\n{}\n",
        line(&c[..8]),
        line(&c[8..16]),
        line(&c[16..])
    )
}

/// Voigt matrix (xx, yy, zz, xy, xz, yz; engineering shear) of the ccx constants.
fn voigt(c: &[f64; 21]) -> [[f64; 6]; 6] {
    let upper = [
        [c[0], c[1], c[3], c[6], c[10], c[15]],
        [0.0, c[2], c[4], c[7], c[11], c[16]],
        [0.0, 0.0, c[5], c[8], c[12], c[17]],
        [0.0, 0.0, 0.0, c[9], c[13], c[18]],
        [0.0, 0.0, 0.0, 0.0, c[14], c[19]],
        [0.0, 0.0, 0.0, 0.0, 0.0, c[20]],
    ];
    std::array::from_fn(|r| std::array::from_fn(|s| upper[r.min(s)][r.max(s)]))
}

const ORTHO_DECK: &str = "tests/decks/c3d8_ortho_orientation.inp";
const ORTHO_ELASTIC: &str = "*ELASTIC,TYPE=ORTHO\n\
    150000.,40000.,90000.,30000.,20000.,60000.,25000.,15000.,\n10000.,0.\n";

#[test]
fn orthotropic_constants_entered_as_aniso_give_identical_results() {
    let text = std::fs::read_to_string(common::repo_path(ORTHO_DECK)).unwrap();
    assert!(text.contains(ORTHO_ELASTIC));
    let mut c = [0.0; 21];
    for (index, value) in [
        (0, 150000.),
        (1, 40000.),
        (2, 90000.),
        (3, 30000.),
        (4, 20000.),
        (5, 60000.),
        (9, 25000.),
        (14, 15000.),
        (20, 10000.),
    ] {
        c[index] = value;
    }
    let aniso = format!("*ELASTIC,TYPE=ANISO\n{}", aniso_lines(&c));
    let without_orientation = |deck: &str| deck.replace(",ORIENTATION=OR1", "");
    for ortho in [text.clone(), without_orientation(&text)] {
        let expected = succeeded(solve_text("ortho.inp", &ortho));
        let actual = succeeded(solve_text(
            "aniso.inp",
            &ortho.replace(ORTHO_ELASTIC, &aniso),
        ));
        assert_same_results(&actual, &expected);
    }
}

fn node_id(i: usize, j: usize, k: usize) -> usize {
    1 + i + 3 * (j + 3 * k)
}

/// 2x2x2 C3D8 mesh of the unit cube with the interior node moved off centre: the linear
/// field `u = grad · x` is prescribed on the 26 outer nodes.
fn patch_deck(element_type: &str, grad: &[[f64; 3]; 3], material: &str) -> String {
    let mut nodes = String::from("*NODE,NSET=NALL\n");
    let mut elements = format!("*ELEMENT,TYPE={element_type},ELSET=EALL\n");
    let mut boundary = String::from("*BOUNDARY\n");
    for k in 0..3 {
        for j in 0..3 {
            for i in 0..3 {
                let id = node_id(i, j, k);
                let x = if id == node_id(1, 1, 1) {
                    [0.55, 0.45, 0.6]
                } else {
                    [i as f64 * 0.5, j as f64 * 0.5, k as f64 * 0.5]
                };
                writeln!(nodes, "{id},{},{},{}", x[0], x[1], x[2]).unwrap();
                if id != node_id(1, 1, 1) {
                    for (dof, row) in grad.iter().enumerate() {
                        let u: f64 = (0..3).map(|m| row[m] * x[m]).sum();
                        writeln!(boundary, "{id},{},{},{u:e}", dof + 1, dof + 1).unwrap();
                    }
                }
                if i < 2 && j < 2 && k < 2 {
                    let corners = [
                        node_id(i, j, k),
                        node_id(i + 1, j, k),
                        node_id(i + 1, j + 1, k),
                        node_id(i, j + 1, k),
                        node_id(i, j, k + 1),
                        node_id(i + 1, j, k + 1),
                        node_id(i + 1, j + 1, k + 1),
                        node_id(i, j + 1, k + 1),
                    ];
                    let ids: Vec<String> = corners.iter().map(ToString::to_string).collect();
                    writeln!(elements, "{},{}", 1 + i + 2 * (j + 2 * k), ids.join(",")).unwrap();
                }
            }
        }
    }
    format!(
        "{nodes}{elements}{boundary}*MATERIAL,NAME=M\n{material}\
         *SOLID SECTION,ELSET=EALL,MATERIAL=M\n*STEP\n*STATIC\n*END STEP\n"
    )
}

#[test]
fn aniso_patch_stress_equals_c_times_strain_under_a_linear_displacement_field() {
    let grad = [
        [1.0e-3, 2.0e-4, -3.0e-4],
        [-1.0e-4, -5.0e-4, 4.0e-4],
        [2.5e-4, 1.5e-4, 7.0e-4],
    ];
    let strain: [f64; 6] = [
        grad[0][0],
        grad[1][1],
        grad[2][2],
        0.5 * (grad[0][1] + grad[1][0]),
        0.5 * (grad[0][2] + grad[2][0]),
        0.5 * (grad[1][2] + grad[2][1]),
    ];
    let engineering: [f64; 6] =
        std::array::from_fn(|i| if i < 3 { strain[i] } else { 2.0 * strain[i] });
    let d = voigt(&ANISO);
    let stress: [f64; 6] = std::array::from_fn(|r| (0..6).map(|s| d[r][s] * engineering[s]).sum());
    let scale = stress.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let material = format!("*ELASTIC,TYPE=ANISO\n{}", aniso_lines(&ANISO));

    for (element_type, points) in [("C3D8", 8), ("C3D8R", 1)] {
        let analysis = succeeded(solve_text(
            "patch.inp",
            &patch_deck(element_type, &grad, &material),
        ));
        let result = &analysis.steps[0].result;
        assert_eq!(result.integration_points.len(), 8);
        for (element, element_points) in result.integration_points.iter().enumerate() {
            assert_eq!(element_points.len(), points, "{element_type}");
            for point in element_points {
                for c in 0..6 {
                    assert!(
                        (point.stress[c] - stress[c]).abs() <= 1e-12 * scale,
                        "{element_type} element {}: stress {:?} vs C·ε {stress:?}",
                        element + 1,
                        point.stress
                    );
                    assert!(
                        (point.strain[c] - strain[c]).abs() <= 1e-12 * 1e-3,
                        "{element_type} element {}: strain {:?} vs {strain:?}",
                        element + 1,
                        point.strain
                    );
                }
            }
        }
    }
}

/// The constants in global axes for material axes turned 90 degrees about z (local 1 =
/// global y, local 2 = -global x, local 3 = z): C_xxxx = D2222, C_xxxy = -D2221, ... each
/// global x index maps to local 2 with a sign flip.
fn quarter_turn_about_z(c: &[f64; 21]) -> [f64; 21] {
    let d = |n: usize| c[n - 1];
    [
        d(3),
        d(2),
        d(1),
        d(5),
        d(4),
        d(6),
        -d(8),
        -d(7),
        -d(9),
        d(10),
        -d(17),
        -d(16),
        -d(18),
        d(19),
        d(21),
        d(12),
        d(11),
        d(13),
        -d(14),
        -d(20),
        d(15),
    ]
}

#[test]
fn aniso_with_an_orientation_equals_the_constants_rotated_by_hand() {
    let text = std::fs::read_to_string(common::repo_path(ORTHO_DECK)).unwrap();
    let with_material = |constants: &[f64; 21], orientation: &str| {
        text.replace(
            ORTHO_ELASTIC,
            &format!("*ELASTIC,TYPE=ANISO\n{}", aniso_lines(constants)),
        )
        .replace(
            "0.8660254037844387,0.5,0.,-0.5,0.8660254037844387,0.\n",
            "0.,1.,0.,-1.,0.,0.\n",
        )
        .replace(",ORIENTATION=OR1", orientation)
    };
    let rotated = succeeded(solve_text(
        "rotated.inp",
        &with_material(&ANISO, ",ORIENTATION=OR1"),
    ));
    let by_hand = succeeded(solve_text(
        "by_hand.inp",
        &with_material(&quarter_turn_about_z(&ANISO), ""),
    ));
    assert_same_results(&rotated, &by_hand);
}

#[test]
fn aniso_type_matches_by_ccx_prefix_and_ignores_a_single_temperature() {
    let deck = |elastic: &str| patch_deck("C3D8", &[[1e-3, 0.0, 0.0], [0.0; 3], [0.0; 3]], elastic);
    let lines = aniso_lines(&ANISO);
    let aniso = succeeded(solve_text(
        "aniso.inp",
        &deck(&format!("*ELASTIC,TYPE=ANISO\n{lines}")),
    ));
    let with_temperature = format!("{},293.\n", lines.trim_end());
    for variant in [
        format!("*ELASTIC,TYPE=ANISOTROPIC\n{lines}"),
        format!("*ELASTIC,TYPE=ANISO\n{with_temperature}"),
    ] {
        assert_same_results(
            &succeeded(solve_text("variant.inp", &deck(&variant))),
            &aniso,
        );
    }
}

#[test]
fn like_ccx_a_short_second_aniso_line_reads_its_missing_constants_as_zero() {
    // ccx 2.24 needs only constants 9 and 10 on the second line and reads 11-16 as 0
    // (elastics.f; checked by running ccx 2.24 on the suite deck aniso both ways).
    let deck = |elastic: &str| patch_deck("C3D8", &[[1e-3, 0.0, 0.0], [0.0; 3], [0.0; 3]], elastic);
    let mut padded = ANISO;
    padded[10..16].fill(0.0);
    let lines = aniso_lines(&padded);
    let second = format!("{:e},{:e}", ANISO[8], ANISO[9]);
    let mut short: Vec<&str> = lines.lines().collect();
    short[1] = &second;
    assert_same_results(
        &succeeded(solve_text(
            "short.inp",
            &deck(&format!("*ELASTIC,TYPE=ANISO\n{}\n", short.join("\n"))),
        )),
        &succeeded(solve_text(
            "padded.inp",
            &deck(&format!("*ELASTIC,TYPE=ANISO\n{lines}")),
        )),
    );
}
