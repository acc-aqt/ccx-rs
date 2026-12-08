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
    gravity_bar_errors(run(name))
}

fn gravity_bar_errors(out: Outcome) -> (f64, f64) {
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

/// The cantilever with its end shear on a reference node, coupled to the end face with the
/// consistent nodal loads of the shear as weights: the reference node has the Timoshenko
/// deflection, and the root carries the load.
#[test]
fn a_cantilever_loaded_through_a_reference_node_matches_timoshenko() {
    let deflection = |name: &str| {
        let out = run(name);
        let reference = &out.dat.block(0, "displacements (vx,vy,vz)", "REF").rows;
        let total = &out.dat.block(0, "total force (fx,fy,fz)", "ROOT").rows[0].values;
        assert!(
            (total[1] + 100.0).abs() < 1e-4,
            "root reaction {total:?} must balance P"
        );
        relative_error(reference[0].values[1], CANTILEVER_TIP)
    };

    let tip = deflection("coupled_cantilever_c3d20r_n2");
    assert!(tip.abs() < 1e-4, "C3D20R tip error {tip}");
    let tip = deflection("coupled_cantilever_c3d8_n4");
    assert!(tip.abs() < 0.035, "C3D8 tip error {tip}");
}

/// Elastica of a cantilever under a tip load of fixed direction with P L^2 / (E I) = 2
/// (Bisshopp and Drucker 1945, tabulated by Mattiasson 1981): v/L = 0.49346, u/L = -0.16064.
/// L = 10; the slender solid beam (L/H = 20) adds about 0.2% of shear and extension.
#[test]
fn nlgeom_cantilever_follows_the_elastica_under_a_large_tip_load() {
    let out = run("elastica_cantilever_c3d20r_n2");
    let tip = &out.dat.block(0, "displacements (vx,vy,vz)", "TIPLINE").rows;
    let mean = |i: usize| tip.iter().map(|r| r.values[i]).sum::<f64>() / tip.len() as f64;
    let deflection = relative_error(mean(1), 4.9346);
    let shortening = relative_error(mean(0), -1.6064);
    assert!(deflection.abs() < 0.01, "tip deflection error {deflection}");
    assert!(shortening.abs() < 0.01, "tip shortening error {shortening}");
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

/// BX is a force per unit volume (not scaled by the density): BX = -rho g on the hanging
/// bar is its self-weight.
#[test]
fn volume_force_bx_reproduces_the_self_weight_solution() {
    let name = "gravity_bar_c3d20_n1";
    let deck = std::fs::read_to_string(common::repo_path(&format!("tests/decks/{name}.inp")))
        .expect("read deck");
    let grav = "EALL,GRAV,9810,-1.,0.,0.";
    assert!(deck.contains(grav), "{name} no longer has the GRAV line");
    let deck = deck.replace(grav, &format!("EALL,BX,{}", -RHO_G));
    let run = common::run_deck("bx_bar", &deck);
    assert!(run.succeeded(), "ccx-rs failed:\n{}", run.stderr);
    let (tip, support) = gravity_bar_errors(Outcome {
        dat: run.dat(),
        frd: run.frd(),
    });
    assert!(tip.abs() < 1e-6, "tip error {tip}");
    assert!(support.abs() < 1e-4, "support stress error {support}");
}

/// Bar rotating about the z axis through its end x = 0: L = 4, A = 1 x 1, E = 210000,
/// nu = 0, rho w^2 = 7.85e-3 * 1e4. Axial stress rho w^2 (L^2 - x^2) / 2, free-end
/// displacement rho w^2 L^3 / (3E).
const RHO_OMEGA2: f64 = 7.85e-3 * 1.0e4;

fn rotating_bar_stress(x: f64) -> f64 {
    RHO_OMEGA2 * (16.0 - x * x) / 2.0
}

#[test]
fn rotating_bar_has_the_axial_stress_of_the_closed_form() {
    let out = run("rotating_bar_c3d20_n2");
    for x in [0.0, 1.0, 2.0, 3.0] {
        let stress = mean_sxx(&out.frd, |[px, _, _]| close(px, x));
        let error = relative_error(stress, rotating_bar_stress(x));
        assert!(error.abs() < 0.01, "sxx at x = {x}: error {error}");
    }
    let tip = &out.dat.block(0, "displacements (vx,vy,vz)", "TIP").rows;
    let mean = tip.iter().map(|r| r.values[0]).sum::<f64>() / tip.len() as f64;
    let exact = RHO_OMEGA2 * 64.0 / (3.0 * 210_000.0);
    let error = relative_error(mean, exact);
    assert!(error.abs() < 1e-4, "tip displacement error {error}");
}

/// Rotating hollow disk, plane strain (Timoshenko): a = 1, b = 2, E = 210000, nu = 0.3,
/// rho w^2 = 7.85e-3 * 1e4; K = (3 - 2 nu) / (8 (1 - nu)), c = (1 + 2 nu) / (3 - 2 nu).
/// sr = K rho w^2 (a^2 + b^2 - a^2 b^2 / r^2 - r^2),
/// st = K rho w^2 (a^2 + b^2 + a^2 b^2 / r^2 - c r^2); at the bore sr = 0 and
/// u_r = a (1 + nu) (1 - nu) st / E.
const DISK_K: f64 = 2.4 / 5.6 * RHO_OMEGA2;
const DISK_HOOP_BORE: f64 = DISK_K * (1.0 + 4.0 + 4.0 - 1.6 / 2.4);
const DISK_UR_BORE: f64 = 1.3 * 0.7 * DISK_HOOP_BORE / 210_000.0;
/// sr at mid-wall r = 1.5.
const DISK_RADIAL_MIDWALL: f64 = DISK_K * (1.0 + 4.0 - 4.0 / 2.25 - 2.25);

/// Mean nodal (sr, st) over the nodes at radius `r` and mean u_r there (.frd).
fn polar_means(out: &Outcome, radius: f64) -> (f64, f64, f64) {
    let disp = out.frd.result(1, "DISP");
    let stress = out.frd.result(1, "STRESS");
    let value = |rows: &[common::frd::FrdRow], node: usize| -> Vec<f64> {
        rows.iter().find(|r| r.node == node).unwrap().values.clone()
    };
    let (mut ur, mut sr, mut st, mut count) = (0.0, 0.0, 0.0, 0.0);
    for node in &out.frd.nodes {
        let (x, y) = (node.values[0], node.values[1]);
        let r = x.hypot(y);
        if (r - radius).abs() > 1e-6 {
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
    assert!(count > 0.0, "no node at r = {radius}");
    (ur / count, sr / count, st / count)
}

/// Relative errors of the bore u_r, the bore hoop stress and the mid-wall radial stress.
fn rotating_disk(name: &str) -> (f64, f64, f64) {
    let out = run(name);
    let (ur, _, st) = polar_means(&out, 1.0);
    let (_, sr, _) = polar_means(&out, 1.5);
    (
        relative_error(ur, DISK_UR_BORE),
        relative_error(st, DISK_HOOP_BORE),
        relative_error(sr, DISK_RADIAL_MIDWALL),
    )
}

#[test]
fn c3d20_rotating_disk_matches_the_closed_form_on_a_coarse_curved_mesh() {
    let (ur, st, sr) = rotating_disk("rotating_disk_c3d20_n4");
    assert!(ur.abs() < 1e-4, "bore u_r error {ur}");
    assert!(st.abs() < 0.01, "bore hoop stress error {st}");
    assert!(sr.abs() < 0.06, "mid-wall radial stress error {sr}");
}

#[test]
fn c3d8_rotating_disk_converges_toward_the_closed_form() {
    let coarse = rotating_disk("rotating_disk_c3d8_n4");
    let fine = rotating_disk("rotating_disk_c3d8_n8");
    let rate = (coarse.0 / fine.0).abs().log2();
    assert!(rate > 1.7, "u_r rate {rate} (errors {coarse:?}, {fine:?})");
    assert!(fine.0.abs() < 0.005, "n=8 u_r error {}", fine.0);
    assert!(
        fine.1.abs() < coarse.1.abs() && fine.2.abs() < coarse.2.abs(),
        "stress errors must drop: {coarse:?} -> {fine:?}"
    );
}

/// Lamé cylinder, plane strain: a = 1, b = 2, internal pressure p = 100, E = 210000, nu = 0.3.
/// sr = A - B/r^2, st = A + B/r^2 with A = p a^2/(b^2 - a^2) = 100/3, B = A b^2 = 400/3;
/// u_r = (1 + nu)/E ((1 - 2 nu) A r + B/r).
const LAME_HOOP_INNER: f64 = 500.0 / 3.0;
const LAME_RADIAL_INNER: f64 = -100.0;
const LAME_UR_INNER: f64 = 1.3 / 210_000.0 * (0.4 * 100.0 / 3.0 + 400.0 / 3.0);

const LAME: (f64, f64, f64) = (LAME_UR_INNER, LAME_RADIAL_INNER, LAME_HOOP_INNER);

/// Relative errors of (u_r, sr, st) averaged over the inner-surface nodes (r = 1).
fn lame(name: &str) -> (f64, f64, f64) {
    lame_errors(&run(name), LAME)
}

/// Relative errors of the last .frd increment's (u_r, sr, st) at the bore against `exact`.
fn lame_errors(out: &Outcome, exact: (f64, f64, f64)) -> (f64, f64, f64) {
    let last = |name: &str| {
        let mut results = out.frd.results.iter().rev();
        results.find(|r| r.name() == name).expect("result block")
    };
    let (disp, stress) = (last("DISP"), last("STRESS"));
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
        relative_error(ur / count, exact.0),
        relative_error(sr / count, exact.1),
        relative_error(st / count, exact.2),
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
    let (ur, sr, st) = lame_errors(
        &Outcome {
            dat: run.dat(),
            frd: run.frd(),
        },
        LAME,
    );
    assert!(ur.abs() < 1e-4, "u_r error {ur}");
    assert!(st.abs() < 0.015, "hoop stress error {st}");
    assert!(sr.abs() < 0.06, "radial stress error {sr}");
}

/// The Lame cylinder (E = 1000, nu = 0.3) inflated by a follower pressure p = 80 under
/// NLGEOM: the plane-strain large-deformation St. Venant-Kirchhoff solution, integrated
/// numerically (`inflated_cylinder` in bench/benchmarks.py), has u_r = 0.165146 and Cauchy
/// st = 209.285 at the bore (linear theory: 0.15253 and 133.3), and sr = -p. The pressure
/// lags one iteration as in ccx, which leaves u_r about 0.2% short on any mesh.
const INFLATED: (f64, f64, f64) = (0.165_146_334_8, -80.0, 209.285_388_7);

#[test]
fn nlgeom_cylinder_inflated_by_a_follower_pressure_matches_the_large_deformation_solution() {
    let (ur, sr, st) = lame_errors(&run("inflated_cylinder_c3d20_n4"), INFLATED);
    assert!(ur.abs() < 0.005, "u_r error {ur}");
    assert!(st.abs() < 0.015, "hoop stress error {st}");
    assert!(sr.abs() < 0.1, "radial stress error {sr}");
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

/// Two concentric cylinders (1 <= r <= 1.5 and 1.5 <= r <= 2, E = 210000, nu = 0.3) in
/// frictionless contact, the inner one under p = 2000 on its bore: one Lamé cylinder from
/// r = 1 to r = 2, with A = p a^2 / (c^2 - a^2) = 2000/3 and B = A c^2 = 4 A. The contact
/// pressure is -sr(1.5) = B/2.25 - A, the hoop stress at the bore A + B and the radial
/// displacement of the outer surface (1 + nu)/E (0.4 A c + B/c).
const CYLINDERS_A: f64 = 2000.0 / 3.0;
const CYLINDERS_CONTACT_PRESSURE: f64 = CYLINDERS_A * (4.0 / 2.25 - 1.0);
const CYLINDERS_HOOP_BORE: f64 = 5.0 * CYLINDERS_A;
const CYLINDERS_UR_OUTER: f64 = 1.3 / 210_000.0 * (0.8 + 2.0) * CYLINDERS_A;

/// Relative errors of the concentric-cylinder deck `name` at level 4: the mean of the
/// contact stress over the slave integration points, the contact pressure from the forces
/// that hold the outer cylinder on x = 0 and y = 0 (a uniform pressure on the quarter of
/// the interface pushes it with pressure x radius x thickness along x and along y), the
/// hoop stress at the bore and the radial displacement of the outer surface.
fn concentric_cylinders(name: &str) -> [f64; 4] {
    let out = run(name);
    let contact = out.dat.block(
        0,
        "contact stress (slave element+face,press,tang1,tang2)",
        common::dat::ALL_CONTACT_ELEMENTS,
    );
    let pressure =
        contact.rows.iter().map(|row| row.values[0]).sum::<f64>() / contact.rows.len() as f64;
    let held = |set: &str, axis: usize| {
        let total = out.dat.block(0, "total force (fx,fy,fz)", set);
        total.rows[0].values[axis].abs()
    };
    let thickness = 0.5 / 4.0;
    let resultant = (held("OUTERX0", 0) + held("OUTERY0", 1)) / (2.0 * 1.5 * thickness);
    let (_, _, hoop) = polar_means(&out, 1.0);
    let (ur, _, _) = polar_means(&out, 2.0);
    [
        relative_error(pressure, CYLINDERS_CONTACT_PRESSURE),
        relative_error(resultant, CYLINDERS_CONTACT_PRESSURE),
        relative_error(hoop, CYLINDERS_HOOP_BORE),
        relative_error(ur, CYLINDERS_UR_OUTER),
    ]
}

/// The pair behaves as one cylinder whichever of the two carries the slave surface. The
/// penalty (slope 1e9) leaves the pressure 2.5e-5 low; the curved faces of the two meshes
/// differ by 1e-5, so the contact stress scatters from point to point at this level.
#[test]
fn two_concentric_cylinders_in_contact_have_the_stresses_of_one_lame_cylinder() {
    for name in [
        "concentric_cylinders_c3d20_n4",
        "concentric_cylinders_outer_slave_c3d20_n4",
    ] {
        let [pressure, resultant, hoop, ur] = concentric_cylinders(name);
        assert!(
            pressure.abs() < 0.04,
            "{name}: contact pressure error {pressure}"
        );
        assert!(
            resultant.abs() < 1e-4,
            "{name}: resultant error {resultant}"
        );
        assert!(hoop.abs() < 0.005, "{name}: hoop stress error {hoop}");
        assert!(ur.abs() < 1e-4, "{name}: displacement error {ur}");
    }
}

/// The two cylinders joined by a tie, the outer one as the slave: the same Lamé cylinder,
/// with the radial stress sr(1.5) = A - B/2.25 at the interface. The curved faces of the
/// quadratic elements keep the slave nodes within ccx's default tolerance; on the flat faces
/// of the linear ones they are tied through the POSITION TOLERANCE of the deck.
#[test]
fn two_tied_cylinders_have_the_stresses_of_one_lame_cylinder() {
    let radial_interface = CYLINDERS_A * (1.0 - 4.0 / 2.25);

    let out = run("tied_cylinders_c3d20_n4");
    let (_, _, hoop) = polar_means(&out, 1.0);
    let (_, radial, _) = polar_means(&out, 1.5);
    let (ur, _, _) = polar_means(&out, 2.0);
    let hoop = relative_error(hoop, CYLINDERS_HOOP_BORE);
    let radial = relative_error(radial, radial_interface);
    let ur = relative_error(ur, CYLINDERS_UR_OUTER);
    assert!(hoop.abs() < 0.005, "hoop stress error {hoop}");
    assert!(radial.abs() < 0.02, "interface stress error {radial}");
    assert!(ur.abs() < 2e-4, "displacement error {ur}");

    let out = run("tied_cylinders_c3d8_n4");
    let (ur, _, _) = polar_means(&out, 2.0);
    let ur = relative_error(ur, CYLINDERS_UR_OUTER);
    assert!(ur.abs() < 0.01, "C3D8 displacement error {ur}");
}

/// Cantilever with a rigid end face: L = 5, H = B = 1, E = 210000, nu = 0, the moment
/// M = 100 on the rotation node. Pure bending with the curvature M / (E I): the rotation of
/// the face, the deflection of the reference node and the stress of the top fibre.
const RIGID_END_CURVATURE: f64 = 100.0 * 12.0 / 210_000.0;
const RIGID_END_ROTATION: f64 = RIGID_END_CURVATURE * 5.0;
const RIGID_END_DEFLECTION: f64 = RIGID_END_CURVATURE * 12.5;
const RIGID_END_FIBRE_STRESS: f64 = -100.0 * 0.5 * 12.0;

/// Relative errors of the rotation, the deflection and the fibre stress.
fn rigid_end_moment(name: &str) -> (f64, f64, f64) {
    let out = run(name);
    // The reference node, then the rotation node: neither is part of an element.
    let handles = &out.dat.block(0, "displacements (vx,vy,vz)", "HANDLES").rows;
    let (deflection, rotation) = (handles[0].values[1], handles[1].values[2]);
    let stress = mean_sxx(&out.frd, |[x, y, _]| close(x, 0.0) && close(y, 0.5));
    (
        relative_error(rotation, RIGID_END_ROTATION),
        relative_error(deflection, RIGID_END_DEFLECTION),
        relative_error(stress, RIGID_END_FIBRE_STRESS),
    )
}

/// The inextensible elastica in pure bending: a beam of length L = 10 whose end is turned by
/// θ = π/2 is an arc of radius L/θ, so its end moves by L(sin θ/θ − 1) along the beam and by
/// L(1 − cos θ)/θ across it, and the moment is E·I·θ/L with I = 0.5⁴/12. The slender solid
/// beam (L/H = 20) differs from it by about 0.3 %.
#[test]
fn a_rigid_end_face_turned_by_a_quarter_turn_rolls_a_cantilever_into_an_arc() {
    let theta = std::f64::consts::FRAC_PI_2;
    let (shortening, deflection) = (10.0 * (1.0 / theta - 1.0), 10.0 / theta);
    let moment = 210_000.0 * 0.5_f64.powi(4) / 12.0 * theta / 10.0;
    for name in ["rigid_end_roll_c3d20r_n2", "rigid_end_roll_c3d10_n1"] {
        let out = run(name);
        // The reference node, then the rotation node: neither is part of an element.
        let moved = &out.dat.block(0, "displacements (vx,vy,vz)", "HANDLES").rows;
        let reactions = &out.dat.block(0, "forces (fx,fy,fz)", "HANDLES").rows;
        let errors = [
            relative_error(moved[0].values[0], shortening),
            relative_error(moved[0].values[1], deflection),
            relative_error(reactions[1].values[2], moment),
        ];
        assert!(errors.iter().all(|e| e.abs() < 0.005), "{name}: {errors:?}");
        // The face has turned by the angle that is prescribed on the rotation node.
        assert!((moved[1].values[2] - theta).abs() < 1e-6, "{name}");
    }
}

/// On that arc the section at half length has turned by θ/2 = π/4: a `*MPC` MEANROT over its
/// nodes holds that angle on its axis node, where the MPC of a step that does not iterate
/// would count sin(π/4).
#[test]
fn the_mean_rotation_of_the_middle_section_of_the_rolled_up_cantilever_is_an_eighth_turn() {
    for name in [
        "mean_rotation_roll_c3d20r_n2",
        "mean_rotation_roll_c3d10_n1",
    ] {
        let out = run(name);
        let axis = &out.dat.block(0, "displacements (vx,vy,vz)", "AXIS").rows;
        let error = relative_error(axis[0].values[0], std::f64::consts::FRAC_PI_4);
        assert!(error.abs() < 0.005, "{name}: {error}");
    }
}

/// A bar of unit section and length 4 pulled by 24000 through a rigid link (`*MPC` BEAM) on
/// the centre of its end face, which a `*MPC` PLANE keeps plane: uniaxial stress with the
/// stretch λ of the St. Venant-Kirchhoff law, E·(λ² − 1)/2·λ = F. The far end of the link,
/// 2 along and 0.5 across from the bar end, is moved across by another 0.5 and stays √4.25
/// away. The Cauchy stress is the force on the section contracted by 1 − ν·(λ² − 1).
#[test]
fn a_bar_pulled_through_a_link_that_swings_stretches_as_the_closed_form_says() {
    let (youngs_modulus, force): (f64, f64) = (210_000.0, 24_000.0);
    let mut stretch: f64 = 1.0;
    for _ in 0..50 {
        let pull = youngs_modulus * (stretch * stretch - 1.0) / 2.0 * stretch;
        let slope = youngs_modulus * (3.0 * stretch * stretch - 1.0) / 2.0;
        stretch -= (pull - force) / slope;
    }
    let bar_end = (stretch - 1.0) * 4.0;
    let anchor = bar_end + (4.25_f64 - 1.0).sqrt() - 2.0;
    let stress = force / (1.0 - 0.3 * (stretch * stretch - 1.0));
    for name in ["linked_bar_c3d8_n2", "linked_bar_c3d10_n1"] {
        let out = run(name);
        // The centre of the end face, then the anchor, which is no part of an element.
        let moved = &out.dat.block(0, "displacements (vx,vy,vz)", "HANDLES").rows;
        let points = &out
            .dat
            .block(
                0,
                "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)",
                "EALL",
            )
            .rows;
        let mut errors = vec![
            relative_error(moved[0].values[0], bar_end),
            relative_error(moved[1].values[0], anchor),
        ];
        errors.extend(
            points
                .iter()
                .map(|point| relative_error(point.values[0], stress)),
        );
        let largest = errors
            .iter()
            .fold(0.0, |largest: f64, e| largest.max(e.abs()));
        assert!(largest < 1e-5, "{name}: {largest:e}");
    }
}

/// A bar of unit section and length 4 without lateral contraction, pulled by the traction
/// 30000 on its end face, whose middle half a `*MPC` DIST on every node of the section x = 3
/// keeps from stretching by more than 0.1: uniaxial stress in each part, the middle half
/// with the stretch 1.05 and the stress E·(λ² − 1)/2·λ of the St. Venant-Kirchhoff law, the
/// quarters outside with the stretch of that law under the traction.
#[test]
fn a_bar_whose_middle_half_is_kept_from_stretching_is_stressed_as_the_closed_form_says() {
    let (youngs_modulus, traction): (f64, f64) = (210_000.0, 30_000.0);
    let stress_at = |stretch: f64| youngs_modulus * (stretch * stretch - 1.0) / 2.0 * stretch;
    let mut stretch: f64 = 1.0;
    for _ in 0..50 {
        let slope = youngs_modulus * (3.0 * stretch * stretch - 1.0) / 2.0;
        stretch -= (stress_at(stretch) - traction) / slope;
    }
    let end = (stretch - 1.0) * 2.0 + 0.1;
    let limited = stress_at(1.05);
    for name in ["limited_bar_c3d8_n2", "limited_bar_c3d6_n1"] {
        let out = run(name);
        let moved = &out.dat.block(0, "displacements (vx,vy,vz)", "END").rows;
        let points = &out
            .dat
            .block(
                0,
                "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)",
                "MIDDLE",
            )
            .rows;
        let moved = moved.iter().map(|node| relative_error(node.values[0], end));
        let points = points
            .iter()
            .map(|point| relative_error(point.values[0], limited));
        let largest = moved
            .chain(points)
            .fold(0.0, |largest: f64, e| largest.max(e.abs()));
        assert!(largest < 1e-5, "{name}: {largest:e}");
    }
}

#[test]
fn a_moment_on_the_rotation_node_of_a_rigid_end_face_bends_a_cantilever_as_beam_theory_says() {
    // Quadratic elements hold the quadratic displacement of pure bending: print precision.
    let (rotation, deflection, stress) = rigid_end_moment("rigid_end_moment_c3d20r_n2");
    assert!(rotation.abs() < 1e-6, "rotation error {rotation}");
    assert!(deflection.abs() < 1e-6, "deflection error {deflection}");
    assert!(stress.abs() < 1e-4, "fibre stress error {stress}");

    // C3D8 is too stiff in bending, by 3 % at four elements through the depth.
    let (rotation, deflection, _) = rigid_end_moment("rigid_end_moment_c3d8_n4");
    assert!(
        rotation < 0.0 && rotation > -0.04,
        "rotation error {rotation}"
    );
    assert!((deflection - rotation).abs() < 1e-6);
}

/// Mean nodal displacement (.frd) in direction `component` over the nodes whose coordinates
/// satisfy `select`.
fn mean_displacement(frd: &FrdFile, component: usize, select: impl Fn([f64; 3]) -> bool) -> f64 {
    let displacement = frd.result(1, "DISP");
    let picked: Vec<usize> = frd
        .nodes
        .iter()
        .filter(|n| select([n.values[0], n.values[1], n.values[2]]))
        .map(|n| n.node)
        .collect();
    assert!(!picked.is_empty(), "no node selected");
    let rows = displacement.rows.iter();
    let rows = rows.filter(|r| picked.contains(&r.node));
    rows.map(|r| r.values[component]).sum::<f64>() / picked.len() as f64
}

/// Relative errors of the rotation of the end face, the deflection of the end of the neutral
/// axis and the fibre stress of the beam of the rigid-end benchmark, with nu = 0.3, bent by
/// the moment M = 100 on DOF 6 of the reference node of a kinematic coupling that keeps the
/// end face plane. Pure bending with the curvature M / (E I), as above.
fn coupling_end_moment(name: &str) -> (f64, f64, f64) {
    let out = run(name);
    let along = mean_displacement(&out.frd, 0, |[x, y, _]| close(x, 5.0) && close(y, 0.5));
    let deflection = mean_displacement(&out.frd, 1, |[x, y, z]| {
        close(x, 5.0) && close(y, 0.0) && close(z, 0.0)
    });
    let stress = mean_sxx(&out.frd, |[x, y, _]| close(x, 0.0) && close(y, 0.5));
    (
        relative_error(-along / 0.5, RIGID_END_ROTATION),
        relative_error(deflection, RIGID_END_DEFLECTION),
        relative_error(stress, RIGID_END_FIBRE_STRESS),
    )
}

#[test]
fn a_moment_on_dof_6_of_the_reference_node_of_a_kinematic_coupling_bends_a_beam_as_beam_theory_says()
 {
    // Quadratic elements hold the quadratic displacement of pure bending: print precision.
    let (rotation, deflection, stress) = coupling_end_moment("coupling_end_moment_c3d20r_n2");
    assert!(rotation.abs() < 1e-5, "rotation error {rotation}");
    assert!(deflection.abs() < 1e-5, "deflection error {deflection}");
    assert!(stress.abs() < 1e-4, "fibre stress error {stress}");

    // C3D8 is too stiff in bending, by 3 % at four elements through the depth.
    let (rotation, deflection, _) = coupling_end_moment("coupling_end_moment_c3d8_n4");
    assert!(
        rotation < 0.0 && rotation > -0.04,
        "rotation error {rotation}"
    );
    assert!((deflection - rotation).abs() < 1e-3);
}

/// Relative errors of the rotation and the deflection of the cross section x = 3 and of the
/// fibre stress at the root of that beam, bent by the moment M = 100 on DOF 6 of the
/// reference node of a distributing coupling on its end face. The coupling keeps nothing
/// plane and its nodal forces are not the consistent loads of the bending stress, but two
/// depths away from the end the beam is in pure bending (Saint-Venant).
fn distributing_end_moment(name: &str) -> (f64, f64, f64) {
    let out = run(name);
    let along = mean_displacement(&out.frd, 0, |[x, y, _]| close(x, 3.0) && close(y, 0.5));
    let deflection = mean_displacement(&out.frd, 1, |[x, y, z]| {
        close(x, 3.0) && close(y, 0.0) && close(z, 0.0)
    });
    let stress = mean_sxx(&out.frd, |[x, y, _]| close(x, 0.0) && close(y, 0.5));
    (
        relative_error(-along / 0.5, RIGID_END_CURVATURE * 3.0),
        relative_error(deflection, RIGID_END_CURVATURE * 4.5),
        relative_error(stress, RIGID_END_FIBRE_STRESS),
    )
}

#[test]
fn a_moment_on_the_reference_node_of_a_distributing_coupling_bends_a_beam_as_beam_theory_says() {
    // What is left of the end effect at two elements through the depth is below 0.02 %.
    let (rotation, deflection, stress) =
        distributing_end_moment("distributing_end_moment_c3d20r_n2");
    assert!(rotation.abs() < 2e-4, "rotation error {rotation}");
    assert!(deflection.abs() < 1e-4, "deflection error {deflection}");
    assert!(stress.abs() < 1e-4, "fibre stress error {stress}");

    // C3D8 is too stiff in bending, by 3 % at four elements through the depth.
    let (rotation, deflection, _) = distributing_end_moment("distributing_end_moment_c3d8_n4");
    assert!(
        rotation < 0.0 && rotation > -0.04,
        "rotation error {rotation}"
    );
    assert!((deflection - rotation).abs() < 1e-3);
}

/// The mean rotation of the cross section x = 2 of that cantilever, held on the axis node of
/// a `*MPC` MEANROT: in pure bending every node of the section turns by the curvature times x.
const SECTION_ROTATION: f64 = RIGID_END_CURVATURE * 2.0;

#[test]
fn the_mean_rotation_of_a_cross_section_in_pure_bending_is_the_curvature_times_its_distance() {
    let rotation = |name: &str| {
        let out = run(name);
        let axis = &out.dat.block(0, "displacements (vx,vy,vz)", "AXIS").rows;
        relative_error(axis[0].values[0], SECTION_ROTATION)
    };
    // Quadratic elements hold the quadratic displacement of pure bending: print precision.
    let error = rotation("mean_rotation_bending_c3d20r_n2");
    assert!(error.abs() < 1e-6, "rotation error {error}");

    // C3D8 is too stiff in bending, by 3 % at four elements through the depth.
    let error = rotation("mean_rotation_bending_c3d8_n4");
    assert!(error < 0.0 && error > -0.04, "rotation error {error}");
}

/// Hertz contact of a sphere (R = 10) on a flat of the same material (E = 210000, nu = 0.3)
/// under F = 15: with E* = E / (2 (1 - nu^2)), a^3 = 3 F R / (4 E*) and
/// p0 = 3 F / (2 pi a^2).
const HERTZ_RADIUS: f64 = 0.099_159_62;
const HERTZ_PEAK_PRESSURE: f64 = 728.388_2;

/// Relative errors of the contact radius and the peak pressure of the Hertz deck `name`,
/// read from the nodal normal stress on the surface of the sphere: p(r)^2 falls linearly in
/// r^2 from p0^2 to zero at r = a, so both follow from the line through p^2 over r^2
/// (least squares over the nodes with p above half the largest).
fn hertz(name: &str) -> (f64, f64) {
    let out = run(name);
    let stress = out.frd.result(1, "STRESS");
    // The sphere is the second body, numbered after the flat; it overlaps the flat by 2e-4.
    let first_of_sphere = out.frd.nodes.len() / 2;
    let surface: Vec<(f64, f64)> = out.frd.nodes[first_of_sphere..]
        .iter()
        .filter_map(|node| {
            let r2 = node.values[0].powi(2) + node.values[1].powi(2);
            let on_sphere = 10.0 - (100.0 - r2).sqrt() - 2.0e-4;
            let row = stress.rows.iter().find(|row| row.node == node.node)?;
            ((node.values[2] - on_sphere).abs() < 1e-9).then_some((r2, -row.values[2]))
        })
        .collect();
    let largest = surface.iter().map(|&(_, p)| p).fold(0.0, f64::max);
    let points: Vec<(f64, f64)> = surface
        .iter()
        .filter(|&&(_, p)| p >= 0.5 * largest)
        .map(|&(r2, p)| (r2, p * p))
        .collect();
    assert!(points.len() >= 3, "too few nodes in contact");
    let count = points.len() as f64;
    let mean_x = points.iter().map(|p| p.0).sum::<f64>() / count;
    let mean_y = points.iter().map(|p| p.1).sum::<f64>() / count;
    let slope = points
        .iter()
        .map(|p| (p.0 - mean_x) * (p.1 - mean_y))
        .sum::<f64>()
        / points.iter().map(|p| (p.0 - mean_x).powi(2)).sum::<f64>();
    let at_centre = mean_y - slope * mean_x;
    (
        relative_error((-at_centre / slope).sqrt(), HERTZ_RADIUS),
        relative_error(at_centre.sqrt(), HERTZ_PEAK_PRESSURE),
    )
}

#[test]
fn c3d20_sphere_pressed_on_a_flat_has_the_contact_radius_and_peak_pressure_of_hertz() {
    let (radius, pressure) = hertz("hertz_c3d20_n4");
    assert!(radius.abs() < 0.03, "contact radius error {radius}");
    assert!(pressure.abs() < 0.02, "peak pressure error {pressure}");
}

/// Lamé sphere: a = 1, b = 2, E = 210000, nu = 0.3, internal pressure p = 100. With
/// C = p a^3 / (b^3 - a^3) = 100 / 7 at the bore: sr = C (1 - 8) = -p, st = C (1 + 8 / 2) and
/// u_r = a (st (1 - nu) - nu sr) / E, the hoop strain times the radius.
const SPHERE_RADIAL_STRESS: f64 = -100.0;
const SPHERE_HOOP_STRESS: f64 = 500.0 / 7.0;
const SPHERE_UR: f64 = (SPHERE_HOOP_STRESS * 0.7 - 0.3 * SPHERE_RADIAL_STRESS) / 210_000.0;

/// Means of (u_r, sr, st) over the nodes of a sphere deck at the radius `radius` (.frd): sr
/// along the radius, st the mean of the two stresses across it.
fn spherical_means(out: &Outcome, radius: f64) -> (f64, f64, f64) {
    let (disp, stress) = (out.frd.result(1, "DISP"), out.frd.result(1, "STRESS"));
    let value = |rows: &[common::frd::FrdRow], node: usize| -> Vec<f64> {
        rows.iter().find(|r| r.node == node).unwrap().values.clone()
    };
    let (mut ur, mut sr, mut st, mut count) = (0.0, 0.0, 0.0, 0.0);
    for node in &out.frd.nodes {
        let r = node.values[..3].iter().map(|c| c * c).sum::<f64>().sqrt();
        if (r - radius).abs() > 1e-6 {
            continue;
        }
        let n = [node.values[0] / r, node.values[1] / r, node.values[2] / r];
        let u = value(&disp.rows, node.node);
        let t = value(&stress.rows, node.node);
        let radial = t[0] * n[0] * n[0]
            + t[1] * n[1] * n[1]
            + t[2] * n[2] * n[2]
            + 2.0 * (t[3] * n[0] * n[1] + t[4] * n[1] * n[2] + t[5] * n[2] * n[0]);
        ur += u[0] * n[0] + u[1] * n[1] + u[2] * n[2];
        sr += radial;
        st += (t[0] + t[1] + t[2] - radial) / 2.0;
        count += 1.0;
    }
    assert!(count > 0.0, "no node at r = {radius}");
    (ur / count, sr / count, st / count)
}

/// Relative errors of (u_r, sr, st) of the sphere deck `name` at the bore (r = 1).
fn lame_sphere(name: &str) -> (f64, f64, f64) {
    let (ur, sr, st) = spherical_means(&run(name), 1.0);
    (
        relative_error(ur, SPHERE_UR),
        relative_error(sr, SPHERE_RADIAL_STRESS),
        relative_error(st, SPHERE_HOOP_STRESS),
    )
}

/// Two elements through the wall: the displacement is within 1%, the bore stresses (a field
/// with gradient 3.4 p per unit radius) are extrapolated from the first element.
#[test]
fn c3d20_lame_sphere_sector_held_by_equations_approaches_the_closed_form() {
    let (ur, sr, st) = lame_sphere("lame_sphere_c3d20_n2");
    assert!(ur.abs() < 0.01, "u_r error {ur}");
    assert!(sr.abs() < 0.25, "radial stress error {sr}");
    assert!(st.abs() < 0.12, "hoop stress error {st}");
}

/// The .frd row of result `name` at the node at `point`.
fn nodal(out: &Outcome, name: &str, point: [f64; 3]) -> Vec<f64> {
    let at = |n: &&common::frd::FrdRow| (0..3).all(|i| (n.values[i] - point[i]).abs() < 1e-9);
    let node = out.frd.nodes.iter().find(at).expect("node at the point");
    let rows = &out.frd.result(1, name).rows;
    let row = rows.iter().find(|r| r.node == node.node).expect("row");
    row.values.clone()
}

/// Plate with a hole of radius a = 1 under S = 100 along x (Kirsch), plane strain, E = 210000,
/// nu = 0.3: the hoop stress on the hole is 3 S across the load and -S on its axis, where the
/// hole moves outward by S a (kappa + 1) 3 / (8 G) with kappa = 3 - 4 nu and G = E / 2.6.
#[test]
fn c3d20_plate_with_a_hole_has_the_stress_concentration_of_kirsch() {
    let out = run("kirsch_c3d20_n4");
    let across = relative_error(nodal(&out, "STRESS", [0.0, 1.0, 0.0])[0], 300.0);
    let on_axis = relative_error(nodal(&out, "STRESS", [1.0, 0.0, 0.0])[1], -100.0);
    let exact = 100.0 * 2.8 * 3.0 / (8.0 * 210_000.0 / 2.6);
    let moved = relative_error(nodal(&out, "DISP", [1.0, 0.0, 0.0])[0], exact);
    assert!(across.abs() < 0.01, "hoop stress error at 90 deg {across}");
    assert!(on_axis.abs() < 0.03, "hoop stress error at 0 deg {on_axis}");
    assert!(moved.abs() < 1e-3, "radial displacement error {moved}");
}

/// Saint-Venant torsion of a square bar of side 1, G = 210000 / 2.6, twisted by 1e-3 per unit
/// length (Timoshenko and Goodier, art. 109, with a = b; sums over odd n):
/// T = G theta (1 - 192/pi^5 sum tanh(n pi/2)/n^5) / 3 and
/// tau_max = G theta (1 - 8/pi^2 sum 1/(n^2 cosh(n pi/2))).
#[test]
fn c3d20_twisted_square_bar_has_the_torque_and_shear_stress_of_saint_venant() {
    use std::f64::consts::PI;
    let odd = || (1..200).step_by(2).map(f64::from);
    let torque_series: f64 = odd().map(|n| (n * PI / 2.0).tanh() / n.powi(5)).sum();
    let shear_series: f64 = odd().map(|n| 1.0 / (n * n * (n * PI / 2.0).cosh())).sum();
    let g_theta = 210_000.0 / 2.6 * 1.0e-3;
    let exact_torque = g_theta * (1.0 - 192.0 / PI.powi(5) * torque_series) / 3.0;
    let exact_shear = g_theta * (1.0 - 8.0 / (PI * PI) * shear_series);

    let out = run("torsion_c3d20_n4");
    let reactions = &out.dat.block(0, "forces (fx,fy,fz)", "TOP").rows;
    let torque: f64 = reactions
        .iter()
        .map(|row| {
            let node = out.frd.nodes.iter().find(|n| n.node as i64 == row.ids[0]);
            let at = &node.expect("node of the reaction").values;
            at[0] * row.values[1] - at[1] * row.values[0]
        })
        .sum();
    let shear = nodal(&out, "STRESS", [0.5, 0.0, 0.0])[4];
    let (torque, shear) = (
        relative_error(torque, exact_torque),
        relative_error(shear, exact_shear),
    );
    assert!(torque.abs() < 2e-3, "torque error {torque}");
    assert!(shear.abs() < 0.04, "largest shear stress error {shear}");
}

/// Rotation by `degrees` about the axis (1, 2, 2) / 3 through the origin (Rodrigues).
fn rotated(point: [f64; 3], degrees: f64) -> [f64; 3] {
    let axis = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
    let (sin, cos) = degrees.to_radians().sin_cos();
    let along: f64 = (0..3).map(|i| axis[i] * point[i]).sum();
    let cross = [
        axis[1] * point[2] - axis[2] * point[1],
        axis[2] * point[0] - axis[0] * point[2],
        axis[0] * point[1] - axis[1] * point[0],
    ];
    std::array::from_fn(|i| cos * point[i] + sin * cross[i] + (1.0 - cos) * along * axis[i])
}

fn largest(block: &common::dat::DatBlock) -> f64 {
    let values = block.rows.iter().flat_map(|row| &row.values);
    values.fold(0.0, |largest, value| value.abs().max(largest))
}

/// A block 2 x 1 x 1 of 2 x 2 x 2 cells (E = 210000, nu = 0.3) turned under NLGEOM about the
/// axis (1, 2, 2) / 3 through its corner at the origin, by 240 degrees in 24 steps of one
/// increment each: the nodes of the face x = 0 get the displacements of the rotation, the
/// others are free. A rigid rotation strains nothing, so the free nodes follow it and the
/// held face needs no force. After every step that holds within what the convergence
/// criteria of the iterations leave (1e-5 of the size of the block and of its modulus; a
/// linear strain measure would give strains of the order of 1). After a 25th step that
/// holds the block, in which the iterations go on, the stresses, the strains and the
/// reactions are zero to round-off: the displacements are given with 12 digits, which
/// leaves a strain of 1e-12.
#[test]
fn nlgeom_rigid_rotation_by_240_degrees_leaves_every_element_type_free_of_stress() {
    const STRESS: &str = "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)";
    const STRAIN: &str = "strains (elem, integ.pnt.,exx,eyy,ezz,exy,exz,eyz)";
    const YOUNG: f64 = 210_000.0;
    for kind in [
        "c3d8", "c3d8r", "c3d20", "c3d20r", "c3d4", "c3d10", "c3d6", "c3d15",
    ] {
        let name = format!("rigid_rotation_{kind}_n2");
        let out = run(&name);
        assert_eq!(out.dat.increments.len(), 25, "{name}: one increment a step");
        for step in 0..25 {
            let degrees = 10.0 * (step + 1).min(24) as f64;
            let moved = out.dat.block(step, "displacements (vx,vy,vz)", "NALL");
            assert_eq!(moved.rows.len(), out.frd.nodes.len());
            for row in &moved.rows {
                let node = out.frd.nodes.iter().find(|n| n.node as i64 == row.ids[0]);
                let at = &node.expect("node of the displacement").values;
                let exact = rotated([at[0], at[1], at[2]], degrees);
                for i in 0..3 {
                    let error = row.values[i] - (exact[i] - at[i]);
                    assert!(
                        error.abs() < 1e-5,
                        "{name}, {degrees} degrees: node {} is off the rotation by {error}",
                        row.ids[0]
                    );
                }
            }
            let reaction = largest(out.dat.block(step, "forces (fx,fy,fz)", "HELD"));
            let zero = if step == 24 { 1e-10 } else { 1e-5 };
            assert!(
                reaction < zero * YOUNG,
                "{name}, step {}: reaction {reaction}",
                step + 1
            );
        }
        let strain = largest(out.dat.block(24, STRAIN, "EALL"));
        let stress = largest(out.dat.block(24, STRESS, "EALL"));
        assert!(strain < 1e-10, "{name}: strain {strain}");
        assert!(stress < 1e-10 * YOUNG, "{name}: stress {stress}");
    }
}

/// Cantilever bent into a circle under NLGEOM: L = 10, section 0.1 x 0.1, E = 210000,
/// nu = 0, so E I = 1.75. The end face is turned to its place on the arc in 24 steps and
/// held at a quarter, a half and a full circle (the increments at index 6, 13 and 26).
/// Bernoulli-Euler: the arc of angle phi has the curvature phi / L, the bending moment
/// E I phi / L and lifts mid span by (1 - cos(phi / 2)) L / phi. The strain reaches 3.1% on
/// the full circle, where the solid carries 0.2% less moment than the beam.
#[test]
fn nlgeom_cantilever_bent_into_a_circle_carries_the_moment_of_its_curvature() {
    use std::f64::consts::PI;
    let name = "cantilever_circle_c3d20r_n1";
    let out = run(name);
    let height = |node: i64| {
        let at = out.frd.nodes.iter().find(|n| n.node as i64 == node);
        at.expect("root node").values[1]
    };
    assert_eq!(out.dat.increments.len(), 27, "one increment a step");
    for (index, angle) in [(6, PI / 2.0), (13, PI), (26, 2.0 * PI)] {
        let reactions = &out.dat.block(index, "forces (fx,fy,fz)", "ROOT").rows;
        let moment: f64 = reactions
            .iter()
            .map(|row| height(row.ids[0]) * row.values[0])
            .sum();
        let mid = &out.dat.block(index, "displacements (vx,vy,vz)", "MID").rows;
        let lift = mid.iter().map(|row| row.values[1]).sum::<f64>() / mid.len() as f64;
        let moment = relative_error(moment, 1.75 * angle / 10.0);
        let lift = relative_error(lift, (1.0 - (angle / 2.0).cos()) * 10.0 / angle);
        assert!(moment.abs() < 0.005, "moment error {moment} at {angle}");
        assert!(lift.abs() < 0.001, "mid-span lift error {lift} at {angle}");
    }
}

/// Elastic-perfectly plastic sphere (Hill): a = 1, b = 2, E = 210000, nu = 0.3, Y = 300,
/// yielded from the bore to c = 1.6 by p = 2 Y ln(c/a) + (2 Y/3)(1 - c^3/b^3). Outside c it
/// is a Lame sphere with st - sr = Y at c: u(b) = (1 - nu) Y c^3 / (E b^2) and
/// st(b) = Y c^3 / b^3; inside, st = sr + Y, so st(a) = Y - p.
#[test]
fn c3d20r_sphere_yielded_to_a_radius_inside_the_wall_approaches_hills_solution() {
    let c3 = 1.6_f64.powi(3);
    let pressure = 600.0 * (1.6_f64.ln() + (1.0 - c3 / 8.0) / 3.0);
    let out = run("plastic_sphere_c3d20r_n4");
    let (ur, _, outer_hoop) = spherical_means(&out, 2.0);
    let (_, _, bore_hoop) = spherical_means(&out, 1.0);
    let ur = relative_error(ur, 0.7 * 300.0 * c3 / (210_000.0 * 4.0));
    let outer_hoop = relative_error(outer_hoop, 300.0 * c3 / 8.0);
    let bore_hoop = relative_error(bore_hoop, 300.0 - pressure);
    assert!(ur.abs() < 0.01, "outer u_r error {ur}");
    assert!(
        outer_hoop.abs() < 0.01,
        "outer hoop stress error {outer_hoop}"
    );
    assert!(bore_hoop.abs() < 0.06, "bore hoop stress error {bore_hoop}");
}

const STRESSES: &str = "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)";

/// The mean sxx of the integration points of set EALL in each printed increment (.dat).
fn mean_sxx_per_increment(out: &Outcome) -> Vec<f64> {
    (0..out.dat.increments.len())
        .map(|index| {
            let rows = &out.dat.block(index, STRESSES, "EALL").rows;
            rows.iter().map(|r| r.values[0]).sum::<f64>() / rows.len() as f64
        })
        .collect()
}

/// A bar in uniaxial stress cycled between the logarithmic strains +-e = 0.003: E = 210000,
/// yield stress Y = 200, kinematic hardening of slope Hk = 20000 and isotropic hardening of
/// slope `hi`, H = Hk + Hi and Et = E H / (E + H). First loading: s1 = Y + Et (e - Y/E).
/// At a reversal the plastic strain is ep = e - s/E, the back stress X = Hk ep and the yield
/// stress R = Y + Hi p (p: accumulated plastic strain); the bar yields back at X -+ R, after
/// the strain 2 R / E, and follows Et over the remaining 2 e - 2 R / E.
fn cyclic_bar_stresses(hi: f64) -> [f64; 3] {
    let (e, y, hk, strain) = (210_000.0, 200.0, 20_000.0, 0.003);
    let et = e * (hk + hi) / (e + hk + hi);
    let s1 = y + et * (strain - y / e);
    let ep1 = strain - s1 / e;
    let r1 = y + hi * ep1;
    let s2 = hk * ep1 - r1 - et * (2.0 * strain - 2.0 * r1 / e);
    let ep2 = -strain - s2 / e;
    let r2 = y + hi * (ep1 + (ep1 - ep2));
    let s3 = hk * ep2 + r2 + et * (2.0 * strain - 2.0 * r2 / e);
    [s1, s2, s3]
}

fn assert_cyclic_bar(name: &str, exact: [f64; 3]) {
    let stresses = mean_sxx_per_increment(&run(name));
    assert_eq!(stresses.len(), 3, "{name}: one printed increment per step");
    for (step, (stress, exact)) in stresses.iter().zip(exact).enumerate() {
        // Under NLGEOM the law is a finite-strain one: it differs from the small-strain
        // closed form by terms of the order of the strain.
        let error = relative_error(*stress, exact);
        assert!(
            error.abs() < 1e-3,
            "{name}: step {} error {error}",
            step + 1
        );
    }
}

/// Kinematic hardening alone: the yield surface keeps its size, so the bar yields back
/// after 2 Y and the stress at both reversals is the one of the first loading.
#[test]
fn kinematically_hardening_bar_yields_back_early_and_returns_to_the_same_stress() {
    let exact = cyclic_bar_stresses(0.0);
    assert!((exact[0] - 237.391_304).abs() < 1e-6 && (exact[1] + exact[0]).abs() < 1e-9);
    assert_cyclic_bar("cyclic_bar_kinematic_c3d8_n1", exact);
}

/// Combined hardening (Hi = 10000 by *CYCLIC HARDENING): the yield surface grows, so the
/// stress is larger at every reversal.
#[test]
fn bar_with_combined_hardening_reaches_a_larger_stress_at_every_reversal() {
    let exact = cyclic_bar_stresses(10_000.0);
    assert!(exact[0] < -exact[1] && -exact[1] < exact[2]);
    assert_cyclic_bar("cyclic_bar_combined_c3d8r_n1", exact);
}

/// A bar held at the strain 1e-3 relaxes by Norton creep, d(eps_c)/dt = A s^n with
/// A = 1e-14, n = 5: ds/dt = -E A s^n from s0 = 210, so s(t)^-4 = s0^-4 + 4 E A t. The error
/// left at t = 1 is the one of ccx's implicit time integration with CETOL = 1e-8.
#[test]
fn bar_held_at_a_fixed_strain_relaxes_by_norton_creep() {
    let exact = (210.0_f64.powi(-4) + 4.0 * 210_000.0 * 1.0e-14).powf(-0.25);
    let stresses = mean_sxx_per_increment(&run("creep_relaxation_c3d8_n1"));
    assert_eq!(stresses.len(), 1, "only the last increment is printed");
    let error = relative_error(stresses[0], exact);
    assert!(error.abs() < 2e-3, "relaxed stress error {error}");
}

/// The Lame cylinder (a = 1, b = 2, p = 100) after its stresses have been redistributed by
/// Norton creep with n = 5 (Bailey), k = (b/a)^(2/n) - 1:
/// st = p ((2 - n)/n (b/r)^(2/n) + 1) / k and st - sr = (2 p / n) (b/r)^(2/n) / k.
#[test]
fn c3d20r_cylinder_creeps_to_the_steady_stresses_of_the_norton_law() {
    let power = 2.0_f64.powf(0.4);
    let k = power - 1.0;
    let out = run("creep_cylinder_c3d20r_n4");
    let (_, bore_radial, bore_hoop) = polar_means(&out, 1.0);
    let (_, _, outer_hoop) = polar_means(&out, 2.0);
    let difference = relative_error(bore_hoop - bore_radial, 40.0 * power / k);
    let bore_hoop = relative_error(bore_hoop, 100.0 * (1.0 - 0.6 * power) / k);
    let outer_hoop = relative_error(outer_hoop, 100.0 * 0.4 / k);
    assert!(
        bore_hoop.abs() < 0.025,
        "bore hoop stress error {bore_hoop}"
    );
    assert!(
        outer_hoop.abs() < 0.01,
        "outer hoop stress error {outer_hoop}"
    );
    assert!(difference.abs() < 0.01, "bore st - sr error {difference}");
}

/// The mean row of the .frd result `name` of step `step` over the nodes that satisfy `select`.
fn mean_nodal(
    out: &Outcome,
    step: usize,
    name: &str,
    select: impl Fn([f64; 3]) -> bool,
) -> Vec<f64> {
    let picked: Vec<usize> = out
        .frd
        .nodes
        .iter()
        .filter(|n| select([n.values[0], n.values[1], n.values[2]]))
        .map(|n| n.node)
        .collect();
    assert!(!picked.is_empty(), "no node selected");
    let rows = &out.frd.result(step, name).rows;
    let rows: Vec<_> = rows.iter().filter(|r| picked.contains(&r.node)).collect();
    (0..rows[0].values.len())
        .map(|i| rows.iter().map(|r| r.values[i]).sum::<f64>() / rows.len() as f64)
        .collect()
}

/// The principal Cauchy stresses of a rubber or foam law at three principal stretches.
type PrincipalStresses = fn([f64; 3]) -> [f64; 3];

/// *HYPERELASTIC, NEO HOOKE with C10 = 0.5, D1 = 0.2: U = C10 (I1 J^(-2/3) - 3) + (J - 1)^2/D1,
/// s_i = 2 C10 J^(-5/3) (l_i^2 - I1/3) + 2 (J - 1)/D1.
fn neo_hooke(l: [f64; 3]) -> [f64; 3] {
    let j = l[0] * l[1] * l[2];
    let mean = l.iter().map(|s| s * s).sum::<f64>() / 3.0;
    l.map(|s| j.powf(-5.0 / 3.0) * (s * s - mean) + 2.0 * (j - 1.0) / 0.2)
}

/// *HYPERELASTIC, OGDEN, N=1 with mu = 1, alpha = 3, D1 = 0.2:
/// U = 2 mu/alpha^2 (sum (l_i J^(-1/3))^alpha - 3) + (J - 1)^2/D1,
/// s_i = 2 mu/(alpha J) ((l_i J^(-1/3))^alpha - their mean) + 2 (J - 1)/D1.
fn ogden(l: [f64; 3]) -> [f64; 3] {
    let j = l[0] * l[1] * l[2];
    let powers = l.map(|s| (s * j.powf(-1.0 / 3.0)).powi(3));
    let mean = powers.iter().sum::<f64>() / 3.0;
    powers.map(|p| 2.0 / (3.0 * j) * (p - mean) + 2.0 * (j - 1.0) / 0.2)
}

/// *HYPERFOAM, N=2 with (mu, alpha, nu) = (1, 2, 0.1) and (0.3, 4, 0.2), beta = nu/(1 - 2 nu):
/// U = sum 2 mu/alpha^2 (sum l_i^alpha - 3 + (J^(-alpha beta) - 1)/beta),
/// s_i = sum 2 mu/(alpha J) (l_i^alpha - J^(-alpha beta)).
fn hyperfoam(l: [f64; 3]) -> [f64; 3] {
    let j = l[0] * l[1] * l[2];
    l.map(|s| {
        [(1.0, 2.0, 0.1_f64), (0.3, 4.0, 0.2)]
            .iter()
            .map(|&(mu, alpha, nu): &(f64, f64, f64)| {
                let beta = nu / (1.0 - 2.0 * nu);
                2.0 * mu / (alpha * j) * (s.powf(alpha) - j.powf(-alpha * beta))
            })
            .sum()
    })
}

/// Three unit cubes in homogeneous deformations, compared with the stresses of the law:
/// simple shear g = 0.4 (cube at x in [0, 1]), stretch 0.8 between rigid walls ([2, 3]) and
/// stretch 1.25 in uniaxial stress ([4, 5]). Simple shear has the stretches
/// sqrt(1 + g^2/4) +- g/2 and 1; its stress is coaxial with b = F F^T, so with
/// w = sqrt(4 + g^2): sxy = (s1 - s2)/w, sxx = (s1 + s2)/2 + (s1 - s2) g/(2 w). The lateral
/// stretch of the bar in uniaxial stress is the root of its lateral stress.
fn assert_homogeneous_deformations(name: &str, law: PrincipalStresses) {
    let g = 0.4_f64;
    let w = (4.0 + g * g).sqrt();
    let [s1, s2, _] = law([(w + g) / 2.0, (w - g) / 2.0, 1.0]);
    let confined = law([0.8, 1.0, 1.0]);
    let (mut low, mut high) = (0.5, 1.5);
    for _ in 0..100 {
        let middle = (low + high) / 2.0;
        if law([1.25, middle, middle])[1] < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let uniaxial = law([1.25, low, low]);

    let out = run(name);
    let cube = |origin: f64| {
        mean_nodal(&out, 1, "STRESS", |[x, _, _]| {
            (x - origin - 0.5).abs() < 1.0
        })
    };
    let (sheared, squeezed, pulled) = (cube(0.0), cube(2.0), cube(4.0));
    for (what, value, exact) in [
        ("shear stress", sheared[3], (s1 - s2) / w),
        (
            "normal stress in shear",
            sheared[0],
            (s1 + s2) / 2.0 + (s1 - s2) * g / (2.0 * w),
        ),
        ("confined axial stress", squeezed[0], confined[0]),
        ("confined lateral stress", squeezed[1], confined[1]),
        ("uniaxial stress", pulled[0], uniaxial[0]),
    ] {
        let error = relative_error(value, exact);
        assert!(error.abs() < 1e-4, "{name}: {what} error {error}");
    }
    assert!(
        pulled[1].abs() < 1e-5,
        "{name}: lateral stress of the pulled cube {}",
        pulled[1]
    );
}

#[test]
fn neo_hooke_cubes_have_the_stresses_of_the_strain_energy() {
    // J = 1 in simple shear: sxy = 2 C10 g.
    let w = 4.16_f64.sqrt();
    let [s1, s2, _] = neo_hooke([(w + 0.4) / 2.0, (w - 0.4) / 2.0, 1.0]);
    assert!(((s1 - s2) / w - 0.4).abs() < 1e-12);
    assert_homogeneous_deformations("hyperelastic_neo_hooke_c3d8_n1", neo_hooke);
}

#[test]
fn ogden_cubes_have_the_stresses_of_the_strain_energy() {
    assert_homogeneous_deformations("hyperelastic_ogden_c3d20_n1", ogden);
}

#[test]
fn hyperfoam_cubes_have_the_stresses_of_the_strain_energy() {
    assert_homogeneous_deformations("hyperfoam_c3d10_n1", hyperfoam);
}

/// *MOHR COULOMB without hardening in plane strain: E = 50000, nu = 0.3, phi = 30 deg,
/// psi = 10 deg, c = 10, confining pressure s3 = 100, shortened by 2%. Compression positive:
/// s1 = k s3 + 2 c sqrt(k) with k = (1 + sin phi)/(1 - sin phi) = 3, and the stress across
/// the plane is nu (s1 + s3). Per unit of plastic shortening the cube widens by
/// m = (1 + sin psi)/(1 - sin psi); the elastic strains are those of the failure stress.
#[test]
fn confined_mohr_coulomb_cube_fails_at_the_stress_of_the_envelope_and_dilates() {
    let (s3, nu, e) = (100.0, 0.3, 50_000.0);
    let s1 = 3.0 * s3 + 2.0 * 10.0 * 3.0_f64.sqrt();
    let sz = nu * (s1 + s3);
    let elastic_shortening = (s1 - nu * (s3 + sz)) / e;
    let elastic_widening = -(s3 - nu * (s1 + sz)) / e;
    let sine = 10.0_f64.to_radians().sin();
    let widening = elastic_widening + (1.0 + sine) / (1.0 - sine) * (0.02 - elastic_shortening);

    let out = run("mohr_coulomb_compression_c3d8_n1");
    let points = &out.dat.block(1, STRESSES, "EALL").rows;
    let stress: Vec<f64> = (0..3)
        .map(|i| points.iter().map(|r| r.values[i]).sum::<f64>() / points.len() as f64)
        .collect();
    let moved = mean_nodal(&out, 2, "DISP", |[_, y, _]| close(y, 1.0));
    let axial = relative_error(stress[0], -s1);
    let lateral = relative_error(stress[1], -s3);
    let across = relative_error(stress[2], -sz);
    let widening = relative_error(moved[1], widening);
    assert!(axial.abs() < 1e-4, "failure stress error {axial}");
    assert!(lateral.abs() < 1e-4, "confining stress error {lateral}");
    assert!(across.abs() < 1e-4, "out-of-plane stress error {across}");
    assert!(
        widening.abs() < 1e-5,
        "lateral displacement error {widening}"
    );
}
