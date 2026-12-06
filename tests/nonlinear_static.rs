//! The nonlinear static procedure (`*STEP, NLGEOM`) through the in-process entry point:
//! consistency with the linear solution and analytical answers.

mod common;

use common::in_memory::{assert_fails_with, solve_text, succeeded};

/// The Timoshenko cantilever deck of tests/decks with `step_parameters` on its `*STEP` card
/// and every concentrated load and prescribed displacement scaled by `scale`.
fn cantilever(step_parameters: &str, scale: f64) -> String {
    let path = common::repo_path("tests/decks/cantilever_c3d20r_n2.inp");
    let text = std::fs::read_to_string(path).expect("read cantilever deck");
    let mut lines = Vec::new();
    // Index of the value field on the data lines of the current card, if it is scaled.
    let mut value_field = None;
    for line in text.lines() {
        if line.starts_with('*') {
            value_field = match line {
                "*CLOAD" => Some(2),
                "*BOUNDARY" => Some(3),
                _ => None,
            };
        }
        let mut fields: Vec<String> = line.split(',').map(str::to_string).collect();
        if line == "*STEP" {
            lines.push(format!("*STEP{step_parameters}"));
        } else if let Some(index) = value_field.filter(|&i| i < fields.len()) {
            let value: f64 = fields[index].trim().parse().expect("value");
            fields[index] = format!("{:e}", value * scale);
            lines.push(fields.join(","));
        } else {
            lines.push(line.to_string());
        }
    }
    lines.join("\n") + "\n"
}

fn max_abs(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, |m, v| m.max(v.abs()))
}

#[test]
fn a_small_load_under_nlgeom_gives_the_linear_solution() {
    let scale = 1e-6;
    let linear = succeeded(solve_text("linear.inp", &cantilever("", scale)));
    let nonlinear = succeeded(solve_text("nlgeom.inp", &cantilever(",NLGEOM", scale)));
    let (u_lin, u_nl) = (
        &linear.steps[0].result.displacements,
        &nonlinear.steps[0].result.displacements,
    );
    let size = max_abs(u_lin.iter().flatten().copied());
    assert!(size > 0.0);
    let difference = max_abs(
        u_lin
            .iter()
            .flatten()
            .zip(u_nl.iter().flatten())
            .map(|(a, b)| a - b),
    );
    assert!(
        difference <= 1e-6 * size,
        "max |u_nlgeom - u_linear| = {difference:e}, max |u| = {size:e}"
    );
}

/// Corners of the unit cube in C3D8 node order.
const CUBE: [[f64; 3]; 8] = [
    [0., 0., 0.],
    [1., 0., 0.],
    [1., 1., 0.],
    [0., 1., 0.],
    [0., 0., 1.],
    [1., 0., 1.],
    [1., 1., 1.],
    [0., 1., 1.],
];

/// Displacement of `x` under a rotation by `angle` about the z axis.
fn rotation_displacement(x: [f64; 3], angle: f64) -> [f64; 3] {
    let (s, c) = angle.sin_cos();
    [c * x[0] - s * x[1] - x[0], s * x[0] + c * x[1] - x[1], 0.0]
}

#[test]
fn a_large_prescribed_rotation_gives_no_stress() {
    let angle = 40f64.to_radians();
    let mut deck = String::from("*NODE,NSET=NALL\n");
    for (i, x) in CUBE.iter().enumerate() {
        deck += &format!("{},{},{},{}\n", i + 1, x[0], x[1], x[2]);
    }
    deck += "*ELEMENT,TYPE=C3D8,ELSET=EALL\n1,1,2,3,4,5,6,7,8\n\
             *MATERIAL,NAME=STEEL\n*ELASTIC\n210000.,0.3\n\
             *SOLID SECTION,ELSET=EALL,MATERIAL=STEEL\n\
             *STEP,NLGEOM\n*STATIC\n1.,1.\n*BOUNDARY\n";
    // The face x = 0 turns rigidly; the other nodes are free.
    for node in [1, 4, 5, 8] {
        let u = rotation_displacement(CUBE[node - 1], angle);
        for (dof, value) in u.iter().enumerate() {
            deck += &format!("{node},{0},{0},{value:e}\n", dof + 1);
        }
    }
    deck += "*END STEP\n";

    let analysis = succeeded(solve_text("rotation.inp", &deck));
    let result = &analysis.steps[0].result;
    for (node, x) in CUBE.iter().enumerate() {
        let exact = rotation_displacement(*x, angle);
        let u = result.displacements[node + 1];
        let error = max_abs(u.iter().zip(exact).map(|(a, b)| a - b));
        assert!(
            error < 1e-9,
            "node {}: u = {u:?}, rigid {exact:?}",
            node + 1
        );
    }
    let stress = max_abs(
        result
            .integration_points
            .iter()
            .flatten()
            .flat_map(|point| point.stress.into_iter().chain(point.strain)),
    );
    assert!(
        stress < 1e-6,
        "max |stress or strain component| = {stress:e}"
    );
}

#[test]
fn a_step_needing_more_increments_than_inc_allows_stops_naming_step_and_increment() {
    let deck = cantilever(",NLGEOM,INC=2", 1.0).replace("*STATIC\n", "*STATIC,DIRECT\n0.25,1.\n");
    assert_fails_with(
        solve_text("inc.inp", &deck),
        &[
            "step 1, increment 3",
            "max. # of increments reached (INC=2)",
        ],
    );
}

/// A unit cube on symmetry supports under a pressure p on its three free faces: the pressure
/// follows the deformed faces, so the homogeneous stretch λ makes the Cauchy stress -p in
/// every direction. St. Venant-Kirchhoff: S = 3K (λ² - 1)/2, σ = S/λ, so
/// 3K λ² + 2 p λ - 3K = 0. A pressure on the undeformed faces would give S λ = -p instead
/// (λ = 0.879 here, against 0.905). As in ccx the pressure lags one iteration, so the
/// converged state is only as close as the residual tolerance (0.5% of the mean force).
#[test]
fn a_follower_pressure_compresses_a_cube_to_the_closed_form_stretch() {
    let (youngs_modulus, poissons_ratio, pressure): (f64, f64, f64) = (1000.0, 0.3, 250.0);
    let bulk = youngs_modulus / (3.0 * (1.0 - 2.0 * poissons_ratio));
    let stretch = (-pressure + (pressure * pressure + 9.0 * bulk * bulk).sqrt()) / (3.0 * bulk);
    assert!(stretch < 0.91, "the deformation is large");

    let mut deck = String::from("*NODE,NSET=NALL\n");
    for (i, x) in CUBE.iter().enumerate() {
        deck += &format!("{},{},{},{}\n", i + 1, x[0], x[1], x[2]);
    }
    deck += &format!(
        "*ELEMENT,TYPE=C3D8,ELSET=EALL\n1,1,2,3,4,5,6,7,8\n\
         *MATERIAL,NAME=SOFT\n*ELASTIC\n{youngs_modulus},{poissons_ratio}\n\
         *SOLID SECTION,ELSET=EALL,MATERIAL=SOFT\n\
         *BOUNDARY\n1,1,3\n2,2,3\n3,3,3\n4,1,1\n4,3,3\n5,1,2\n6,2,2\n8,1,1\n\
         *STEP,NLGEOM\n*STATIC\n*DLOAD\n1,P2,{pressure}\n1,P4,{pressure}\n1,P5,{pressure}\n\
         *END STEP\n"
    );

    let analysis = succeeded(solve_text("follower.inp", &deck));
    let result = &analysis.steps[0].result;
    for (node, x) in CUBE.iter().enumerate() {
        let u = result.displacements[node + 1];
        for i in 0..3 {
            let exact = (stretch - 1.0) * x[i];
            assert!(
                (u[i] - exact).abs() < 5e-3 * exact.abs().max(0.1),
                "node {} u{}: {}, closed form {exact}",
                node + 1,
                i + 1,
                u[i]
            );
        }
    }
    for point in result.integration_points.iter().flatten() {
        for (i, &s) in point.stress.iter().enumerate() {
            let exact = if i < 3 { -pressure } else { 0.0 };
            assert!(
                (s - exact).abs() < 5e-3 * pressure,
                "stress {i}: {s}, closed form {exact}"
            );
        }
    }
}
