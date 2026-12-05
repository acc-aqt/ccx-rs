//! Patch tests run in-process: each test file builds its mesh, these helpers write the rest of
//! the deck, solve it at full f64 precision and compare against the exact linear field.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use ccx_rs::StepResult;

pub const E: f64 = 1000.0;
/// Uniaxial stress applied on the face x=1 by the uniaxial patch tests.
pub const STRESS: f64 = 1.0;
/// Largest error allowed relative to the field's scale: a few hundred ulps, so any real
/// discrepancy (a wrong weight or shape function derivative) shows up.
pub const TOLERANCE: f64 = 1e-13;

/// Nodes by id and elements as node lists; element `i` gets id `i + 1`.
pub struct PatchMesh {
    pub nodes: BTreeMap<usize, [f64; 3]>,
    pub elements: Vec<Vec<usize>>,
}

/// Writes `*NSET,NSET=<name>` with `ids`, eight per line.
pub fn nset(deck: &mut String, name: &str, ids: impl IntoIterator<Item = usize>) {
    let ids: Vec<String> = ids.into_iter().map(|id| id.to_string()).collect();
    writeln!(deck, "*NSET,NSET={name}").unwrap();
    for chunk in ids.chunks(8) {
        writeln!(deck, "{}", chunk.join(",")).unwrap();
    }
}

/// Id of node `(i, j, k)` of the 3x3x3 grid of [`hex_cube_mesh`].
pub fn hex_node_id(i: usize, j: usize, k: usize) -> usize {
    1 + i + 3 * (j + 3 * k)
}

/// 2x2x2 C3D8 mesh of the unit cube on a regular 3x3x3 node grid, with the nodes in `moved`
/// placed at the given coordinates instead.
pub fn hex_cube_mesh(moved: &BTreeMap<usize, [f64; 3]>) -> PatchMesh {
    let mut nodes = BTreeMap::new();
    let mut elements = Vec::new();
    for k in 0..3 {
        for j in 0..3 {
            for i in 0..3 {
                let id = hex_node_id(i, j, k);
                let regular = [i as f64 * 0.5, j as f64 * 0.5, k as f64 * 0.5];
                nodes.insert(id, *moved.get(&id).unwrap_or(&regular));
                if i < 2 && j < 2 && k < 2 {
                    elements.push(vec![
                        hex_node_id(i, j, k),
                        hex_node_id(i + 1, j, k),
                        hex_node_id(i + 1, j + 1, k),
                        hex_node_id(i, j + 1, k),
                        hex_node_id(i, j, k + 1),
                        hex_node_id(i + 1, j, k + 1),
                        hex_node_id(i + 1, j + 1, k + 1),
                        hex_node_id(i, j + 1, k + 1),
                    ]);
                }
            }
        }
    }
    PatchMesh { nodes, elements }
}

/// The `*ELASTIC` card of an isotropic material with Young's modulus `E` and Poisson's ratio `nu`.
pub fn isotropic(nu: f64) -> String {
    format!("*ELASTIC\n{E},{nu}\n")
}

/// The deck: nodes, elements, the model-level `boundary` cards, material `M` defined by the
/// `material` cards (e.g. [`isotropic`]) and one static step with the `step` cards.
pub fn patch_deck(
    element_type: &str,
    mesh: &PatchMesh,
    material: &str,
    boundary: &str,
    step: &str,
) -> String {
    let mut deck = String::from("*NODE,NSET=NALL\n");
    for (id, [x, y, z]) in &mesh.nodes {
        writeln!(deck, "{id},{x},{y},{z}").unwrap();
    }
    writeln!(deck, "*ELEMENT,TYPE={element_type},ELSET=EALL").unwrap();
    for (index, nodes) in mesh.elements.iter().enumerate() {
        let ids: Vec<String> = nodes.iter().map(ToString::to_string).collect();
        let (first, rest) = ids.split_at(ids.len().min(15));
        write!(deck, "{},{}", index + 1, first.join(",")).unwrap();
        if rest.is_empty() {
            deck.push('\n');
        } else {
            writeln!(deck, ",\n{}", rest.join(",")).unwrap();
        }
    }
    write!(
        deck,
        "{boundary}*MATERIAL,NAME=M\n{material}*SOLID SECTION,ELSET=EALL,MATERIAL=M\n\
         *STEP\n*STATIC\n{step}*END STEP\n"
    )
    .unwrap();
    deck
}

/// Solves the uniaxial patch: symmetry planes x=0, y=0 and z=0 held normal, and `loads`
/// (the step's load cards) applying a uniform tension `STRESS` on x=1. Displacements,
/// the reaction on x=0 and every integration point's stress and strain must be exact.
pub fn assert_patch_reproduces_uniaxial_field(
    element_type: &str,
    mesh: &PatchMesh,
    nu: f64,
    loads: &str,
    points_per_element: usize,
) {
    let mut boundary = String::new();
    let on_plane = |axis: usize| {
        mesh.nodes
            .iter()
            .filter(move |(_, x)| x[axis] == 0.0)
            .map(|(&id, _)| id)
    };
    nset(&mut boundary, "XMIN", on_plane(0));
    nset(&mut boundary, "YMIN", on_plane(1));
    nset(&mut boundary, "ZMIN", on_plane(2));
    boundary.push_str("*BOUNDARY\nXMIN,1\nYMIN,2\nZMIN,3\n");
    let result = solve(&patch_deck(
        element_type,
        mesh,
        &isotropic(nu),
        &boundary,
        loads,
    ));

    let strain = STRESS / E;
    for (&id, &[x, y, z]) in &mesh.nodes {
        let exact = [strain * x, -nu * strain * y, -nu * strain * z];
        assert_close(
            &format!("U at node {id}"),
            &result.displacements[id],
            &exact,
            strain,
        );
    }

    let mut reaction = [0.0; 3];
    for id in on_plane(0) {
        for (sum, f) in reaction.iter_mut().zip(result.forces[id]) {
            *sum += f;
        }
    }
    assert_close(
        "reaction total on x=0",
        &reaction,
        &[-STRESS, 0.0, 0.0],
        STRESS,
    );

    let stress = [STRESS, 0.0, 0.0, 0.0, 0.0, 0.0];
    let strain = [strain, -nu * strain, -nu * strain, 0.0, 0.0, 0.0];
    assert_integration_points(&result, mesh, points_per_element, stress, strain);
}

/// Solves the displacement patch: the linear field `u = strain · x` prescribed on the
/// `boundary` nodes, no loads. Every displacement and integration point must be exact.
pub fn assert_patch_is_exact(
    element_type: &str,
    mesh: &PatchMesh,
    boundary: &[usize],
    strain: [[f64; 3]; 3],
    nu: f64,
    points_per_element: usize,
) {
    assert!(boundary.len() < mesh.nodes.len(), "no free nodes");
    let exact_displacement = |x: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|i| (0..3).map(|j| strain[i][j] * x[j]).sum())
    };
    // Values print in full (ccx-rs warns that ccx would truncate fields over 20 characters,
    // but reads them whole), so the prescribed field is exactly `strain · x` in f64.
    let mut cards = String::from("*BOUNDARY\n");
    for id in boundary {
        for (dof, value) in exact_displacement(mesh.nodes[id]).iter().enumerate() {
            writeln!(cards, "{id},{},{},{value:e}", dof + 1, dof + 1).unwrap();
        }
    }
    let result = solve(&patch_deck(element_type, mesh, &isotropic(nu), &cards, ""));

    let scale = strain.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    for (&id, &x) in &mesh.nodes {
        let exact = exact_displacement(x);
        assert_close(
            &format!("U at node {id}"),
            &result.displacements[id],
            &exact,
            scale,
        );
    }

    let lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = E / (2.0 * (1.0 + nu));
    let trace = strain[0][0] + strain[1][1] + strain[2][2];
    let stress: [[f64; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| 2.0 * mu * strain[i][j] + if i == j { lambda * trace } else { 0.0 })
    });
    let voigt = |t: [[f64; 3]; 3]| [t[0][0], t[1][1], t[2][2], t[0][1], t[0][2], t[1][2]];
    assert_integration_points(
        &result,
        mesh,
        points_per_element,
        voigt(stress),
        voigt(strain),
    );
}

fn solve(deck: &str) -> StepResult {
    let analysis = super::in_memory::succeeded(super::in_memory::solve_text("patch.inp", deck));
    let [step] = <[_; 1]>::try_from(analysis.steps).expect("one step");
    step.result
}

fn assert_integration_points(
    result: &StepResult,
    mesh: &PatchMesh,
    points_per_element: usize,
    stress: [f64; 6],
    strain: [f64; 6],
) {
    assert_eq!(result.integration_points.len(), mesh.elements.len());
    let scale = |t: [f64; 6]| t.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for (index, points) in result.integration_points.iter().enumerate() {
        assert_eq!(points.len(), points_per_element, "element {}", index + 1);
        for (p, point) in points.iter().enumerate() {
            let at = format!("element {} point {}", index + 1, p + 1);
            assert_close(
                &format!("stress at {at}"),
                &point.stress,
                &stress,
                scale(stress),
            );
            assert_close(
                &format!("strain at {at}"),
                &point.strain,
                &strain,
                scale(strain),
            );
        }
    }
}

/// `max |got - want| <= TOLERANCE * scale`.
fn assert_close(what: &str, got: &[f64], want: &[f64], scale: f64) {
    let error = got
        .iter()
        .zip(want)
        .fold(0.0_f64, |m, (g, w)| m.max((g - w).abs()));
    assert!(
        error <= TOLERANCE * scale,
        "{what}: {got:?} vs exact {want:?} (error {:.1e} of scale)",
        error / scale
    );
}
