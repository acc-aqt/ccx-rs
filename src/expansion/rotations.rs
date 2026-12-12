//! Rotations and moments, on the DOFs 4 to 6 of original nodes (ccx gen3dboun.f,
//! gen3dforc.f): the expanded nodes turn by the value of DOF 1 of a new node on average.

use std::collections::BTreeMap;

use super::beam;
use super::truss::CORNERS;
use crate::constraints::{Equations, fix_section_rotation};
use crate::elements::Family;
use crate::error::{Error, Result};
use crate::material::{cross, dot, normalized};
use crate::model::{
    AmplitudeValue, Dof, Equation, LoadAmplitude, MeanRotation, Model, NodeId, Step,
};

/// A fixed rotation whose axis has a larger dot product with the normal of the shell has no
/// effect: 2.6 degrees (gen3dboun.f).
const ALONG_NORMAL: f64 = 0.999;

/// A fixed rotation whose axis has a larger dot product with that of an angle belongs to it
/// alone (gen3dboun.f).
const SAME_AXIS: f64 = 0.9999;

/// The part of a rotation in an angle is none if it is smaller.
const NO_PART: f64 = 1e-10;

/// The expanded nodes at an original node that has rotations.
struct Turned {
    /// Those that the mean rotation is of, in ccx's order.
    nodes: [NodeId; 2],
    normal: [f64; 3],
}

/// An angle in the plane of a shell by which its expanded nodes turn.
struct Angle {
    axis: [f64; 3],
    /// Its DOF 1 is the angle.
    node: NodeId,
    /// The amplitude of the rotation that made it, which ccx keeps.
    amplitude: Option<LoadAmplitude>,
}

/// Makes the mean rotation MPCs of the rotations and moments of all steps, which then are on
/// the DOFs 1 of new nodes. Returns warnings about the moments without effect. ccx makes the
/// MPCs step by step, here they hold from the first step on: until a step uses it, the angle
/// is free.
pub(super) fn turn_expanded_nodes(
    model: &mut Model,
    equations: &mut Equations,
    steps: &mut [Step],
) -> Result<Vec<String>> {
    let turned = turned_nodes(model);
    turn_beams(model, equations, steps)?;
    let mut angles: BTreeMap<NodeId, Vec<Angle>> = BTreeMap::new();
    let mut moments: BTreeMap<(NodeId, Dof), Option<NodeId>> = BTreeMap::new();
    let mut warnings = Vec::new();
    for step in steps {
        for (node, mut rotations) in take_rotations(model, step) {
            let angles = angles.entry(node).or_default();
            let at = &turned[&node];
            rotations.retain(|rotation| dot(rotation.axis, at.normal).abs() <= ALONG_NORMAL);
            add_angles(model, equations, node, at, angles, &rotations)?;
            fix_angles(step, node, angles, &rotations)?;
        }
        for key in rotational(step.concentrated_loads.keys()) {
            let on = match moments.get(&key) {
                Some(&on) => on,
                None => {
                    let on = add_moment(model, equations, key, &turned[&key.0])?;
                    if on.is_none() {
                        warnings.push(no_mean_rotation(key));
                    }
                    moments.insert(key, on);
                    on
                }
            };
            move_key(&mut step.concentrated_loads, key, on);
            move_key(&mut step.amplitude_values.concentrated_loads, key, on);
        }
    }
    Ok(warnings)
}

/// Makes the mean rotation MPCs of the rotations and moments of beams: one of the corners of the
/// cross-section for each, which then is on DOF 1 of a new node.
fn turn_beams(model: &mut Model, equations: &mut Equations, steps: &mut [Step]) -> Result<()> {
    let mut corners: BTreeMap<NodeId, Vec<NodeId>> = BTreeMap::new();
    for (_, element) in beam::beams(model) {
        for (&node, section) in element.nodes.iter().zip(element.expanded.cross_sections()) {
            let in_order = section[..CORNERS].iter().rev();
            corners.insert(node, in_order.copied().collect());
        }
    }
    let of_beams = |(node, _): &(NodeId, Dof)| corners.contains_key(node);
    let mut fixed: BTreeMap<(NodeId, Dof), NodeId> = BTreeMap::new();
    let mut loaded: BTreeMap<(NodeId, Dof), NodeId> = BTreeMap::new();
    for number in 0..steps.len() {
        for key in rotational(
            steps[number]
                .prescribed_displacements
                .keys()
                .filter(|k| of_beams(k)),
        ) {
            let made = equations.as_slice().len();
            let angle = angle_of(model, equations, &corners, &mut fixed, key, "rotation")?;
            from_step(steps, number, &equations.as_slice()[made..]);
            beam::keep_edges_straight(model, equations, steps, key.0, number)?;
            let step = &mut steps[number];
            move_key(&mut step.prescribed_displacements, key, Some(angle));
            let amplitudes = &mut step.amplitude_values.prescribed_displacements;
            move_key(amplitudes, key, Some(angle));
        }
        for key in rotational(
            steps[number]
                .concentrated_loads
                .keys()
                .filter(|k| of_beams(k)),
        ) {
            let made = equations.as_slice().len();
            let angle = angle_of(model, equations, &corners, &mut loaded, key, "moment")?;
            from_step(steps, number, &equations.as_slice()[made..]);
            let step = &mut steps[number];
            move_key(&mut step.concentrated_loads, key, Some(angle));
            move_key(
                &mut step.amplitude_values.concentrated_loads,
                key,
                Some(angle),
            );
        }
    }
    Ok(())
}

/// The node of the angle of `key`, a rotation or moment of a beam, made unless `angles` has it.
fn angle_of(
    model: &mut Model,
    equations: &mut Equations,
    corners: &BTreeMap<NodeId, Vec<NodeId>>,
    angles: &mut BTreeMap<(NodeId, Dof), NodeId>,
    key: (NodeId, Dof),
    what: &str,
) -> Result<NodeId> {
    if let Some(&angle) = angles.get(&key) {
        return Ok(angle);
    }
    let axis = rotation_axis(model, key);
    let angle = add_angle(model, equations, &corners[&key.0], axis)
        .and_then(|angle| angle.ok_or_else(|| "its axis holds all corners".to_string()))
        .map_err(|reason| cannot_turn(what, key.0, &reason))?;
    angles.insert(key, angle);
    Ok(angle)
}

/// Leaves the MPCs `made` for the step with the number `step` out of the steps before it: ccx
/// makes the MPCs of a rotation or moment of a beam when it reads the step (gen3dboun.f,
/// gen3dforc.f), and in a nonlinear step even an MPC that holds nothing changes the iterations.
fn from_step(steps: &mut [Step], step: usize, made: &[Equation]) {
    for earlier in &mut steps[..step] {
        let dependents = made.iter().map(Equation::dependent);
        let dependents = dependents.map(|term| (term.node, term.dof));
        earlier.later_mpcs.extend(dependents);
    }
}

/// ccx usermpc.f.
fn no_mean_rotation((node, dof): (NodeId, Dof)) -> String {
    format!(
        "*WARNING: no MPC is generated for the mean rotation in node {node} and direction {dof}: the \
         moment is about the normal of the shell and has no effect"
    )
}

fn turned_nodes(model: &Model) -> BTreeMap<NodeId, Turned> {
    let elements = model.structural_elements.values();
    let shells = elements.filter(|element| element.spec.family == Family::Shell);
    let places = shells.flat_map(|shell| shell.nodes.iter().zip(shell.expanded.layers()));
    let turned = places.map(|(&node, layers)| {
        let [top, bottom] =
            [layers.top, layers.bottom].map(|node| model.node(node).expect("an expanded node"));
        let normal = normalized(std::array::from_fn(|i| top[i] - bottom[i]));
        let turned = Turned {
            nodes: [layers.top, layers.bottom],
            normal: normal.expect("a shell has a thickness"),
        };
        (node, turned)
    });
    turned.collect()
}

fn rotational<'a>(keys: impl Iterator<Item = &'a (NodeId, Dof)>) -> Vec<(NodeId, Dof)> {
    keys.copied().filter(|&(_, dof)| dof > 3).collect()
}

/// Moves the value of `key` to DOF 1 of the node `to`, or drops it.
fn move_key<V>(values: &mut BTreeMap<(NodeId, Dof), V>, key: (NodeId, Dof), to: Option<NodeId>) {
    if let Some(value) = values.remove(&key)
        && let Some(node) = to
    {
        values.insert((node, 1), value);
    }
}

/// A fixed rotation.
struct Rotation {
    axis: [f64; 3],
    value: f64,
    amplitude: Option<AmplitudeValue>,
}

/// Takes the fixed rotations out of `step`, by node.
fn take_rotations(model: &Model, step: &mut Step) -> BTreeMap<NodeId, Vec<Rotation>> {
    let mut rotations: BTreeMap<NodeId, Vec<Rotation>> = BTreeMap::new();
    for key in rotational(step.prescribed_displacements.keys()) {
        let values = &mut step.prescribed_displacements;
        let value = values.remove(&key).expect("a key of the map");
        let amplitudes = &mut step.amplitude_values.prescribed_displacements;
        rotations.entry(key.0).or_default().push(Rotation {
            axis: rotation_axis(model, key),
            value,
            amplitude: amplitudes.remove(&key),
        });
    }
    rotations
}

/// The axis of a rotation or moment: global, or a local one of a transformed node.
fn rotation_axis(model: &Model, (node, dof): (NodeId, Dof)) -> [f64; 3] {
    match model.local_axes(node) {
        Some(axes) => std::array::from_fn(|i| axes[i][dof - 4]),
        None => std::array::from_fn(|i| if i + 4 == dof { 1.0 } else { 0.0 }),
    }
}

/// Makes the angles at `node` that `rotations` need besides `angles`: one about the part of
/// the first rotation in the plane of the shell, and one across it. None of the rotations is
/// about the normal.
fn add_angles(
    model: &mut Model,
    equations: &mut Equations,
    node: NodeId,
    turned: &Turned,
    angles: &mut Vec<Angle>,
    rotations: &[Rotation],
) -> Result<()> {
    let normal = turned.normal;
    for Rotation {
        axis, amplitude, ..
    } in rotations
    {
        let along = dot(*axis, normal);
        let new = match angles.as_slice() {
            [] => normalized(std::array::from_fn(|i| axis[i] - along * normal[i])),
            [first] if dot(*axis, first.axis) <= SAME_AXIS => normalized(cross(normal, first.axis)),
            _ => continue,
        };
        let new = new.expect("axes across the normal");
        let angle = add_angle(model, equations, &turned.nodes, new)
            .and_then(|made| made.ok_or_else(|| "its axis is the normal of the shell".to_string()));
        angles.push(Angle {
            axis: new,
            node: angle.map_err(|reason| cannot_turn("rotation", node, &reason))?,
            amplitude: amplitude.as_ref().map(|value| value.amplitude.clone()),
        });
    }
    Ok(())
}

fn cannot_turn(what: &str, node: NodeId, reason: &str) -> Error {
    Error::Model(format!(
        "a {what} at node {node} of a shell or beam is not supported: {reason}"
    ))
}

/// The new node of an angle, or none if all expanded nodes lie on its axis.
fn add_angle(
    model: &mut Model,
    equations: &mut Equations,
    nodes: &[NodeId],
    axis: [f64; 3],
) -> std::result::Result<Option<NodeId>, String> {
    let rotation = MeanRotation {
        nodes: nodes.to_vec(),
        axis_node: model.add_node(axis),
    };
    let made = fix_section_rotation(model, equations, &rotation)?;
    Ok(made.then_some(rotation.axis_node))
}

/// The new node a moment is on, or none if it has no effect.
fn add_moment(
    model: &mut Model,
    equations: &mut Equations,
    key: (NodeId, Dof),
    turned: &Turned,
) -> Result<Option<NodeId>> {
    let axis = rotation_axis(model, key);
    add_angle(model, equations, &turned.nodes, axis)
        .map_err(|reason| cannot_turn("moment", key.0, &reason))
}

/// Gives the angles at `node` their values in `step`.
fn fix_angles(
    step: &mut Step,
    node: NodeId,
    angles: &mut [Angle],
    rotations: &[Rotation],
) -> Result<()> {
    for k in 0..angles.len() {
        let mut value = 0.0;
        let mut unscaled = 0.0;
        for rotation in rotations {
            let part = part_in(angles, k, rotation.axis);
            value += part * rotation.value;
            let amplitude = rotation.amplitude.as_ref();
            let given = amplitude.map_or(rotation.value, |amplitude| amplitude.value);
            unscaled += part * given;
            let same =
                amplitude.map(|amplitude| &amplitude.amplitude) == angles[k].amplitude.as_ref();
            if !same && given != 0.0 && part.abs() > NO_PART {
                return Err(cannot_turn(
                    "rotation",
                    node,
                    "its amplitude differs from that of the first rotation there",
                ));
            }
        }
        let angle = &mut angles[k];
        let key = (angle.node, 1);
        step.prescribed_displacements.insert(key, value);
        if let Some(amplitude) = angle.amplitude.clone() {
            let frozen = !amplitude.amplitude.total_time;
            let given = AmplitudeValue {
                value: unscaled,
                amplitude,
            };
            let amplitudes = &mut step.amplitude_values.prescribed_displacements;
            amplitudes.insert(key, given);
            if frozen {
                angle.amplitude = None;
            }
        }
    }
    Ok(())
}

/// The part of a rotation about `axis` that the angle `k` takes.
fn part_in(angles: &[Angle], k: usize, axis: [f64; 3]) -> f64 {
    let in_first = dot(axis, angles[0].axis);
    match k {
        0 => in_first,
        _ if in_first > SAME_AXIS => 0.0,
        _ => dot(axis, angles[k].axis),
    }
}

#[cfg(test)]
mod tests {
    use crate::input::{Deck, DeckSource, Diagnostic, read_deck};
    use crate::model::{Equation, Step};

    /// A square S4R element of thickness 0.5, whose normal is `rise` in x to 1 in z, as
    /// steps with the cards `steps`.
    fn read(rise: f64, steps: &[&str]) -> Result<(Deck, Vec<Diagnostic>), String> {
        let steps = steps.iter();
        let steps: String = steps
            .map(|cards| format!("*STEP\n*STATIC\n{cards}*END STEP\n"))
            .collect();
        let deck = format!(
            "*NODE\n1,0,0,0\n2,1,0,{z}\n3,1,1,{z}\n4,0,1,0\n*AMPLITUDE,NAME=A\n0,0,1,.5\n\
             *ELEMENT,TYPE=S4R,ELSET=EALL\n1,1,2,3,4\n*MATERIAL,NAME=M\n*ELASTIC\n1.,0.3\n\
             *SHELL SECTION,ELSET=EALL,MATERIAL=M\n0.5\n{steps}",
            z = -rise
        );
        let source = DeckSource::in_memory([("job.inp", deck)]);
        let mut diagnostics = Vec::new();
        let deck = read_deck(&source, "job.inp", &mut diagnostics);
        deck.map(|deck| (deck, diagnostics))
            .map_err(|error| error.to_string())
    }

    fn deck(rise: f64, steps: &[&str]) -> Deck {
        read(rise, steps)
            .unwrap_or_else(|error| panic!("{error}"))
            .0
    }

    /// The expanded nodes of node 1 are 5 and 7; the first new node is the one after those
    /// of node 4.
    const FIRST_ANGLE: usize = 17;

    fn fixed(step: &Step) -> Vec<((usize, usize), f64)> {
        let fixed = step.prescribed_displacements.iter();
        fixed.map(|(&key, &value)| (key, value)).collect()
    }

    fn assert_close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < 1e-14,
            "{actual} instead of {expected}"
        );
    }

    fn terms(equation: &Equation) -> Vec<(usize, usize, f64)> {
        let terms = equation.terms.iter();
        terms.map(|t| (t.node, t.dof, t.coefficient)).collect()
    }

    #[test]
    fn a_fixed_rotation_turns_the_top_and_the_bottom_node_by_the_angle_on_a_new_node() {
        let deck = deck(0.0, &["*BOUNDARY\n1,4,4,0.1\n"]);

        assert_eq!(fixed(&deck.steps[0]), [((FIRST_ANGLE, 1), 0.1)]);
        assert_eq!(deck.model.node(FIRST_ANGLE), Some([1.0, 0.0, 0.0]));
        let [equation] = deck.equations.as_slice() else {
            panic!("{:?}", deck.equations.as_slice());
        };
        // About x the top, 0.25 above the middle, turns by -u_y / 0.25: the sum of the two
        // rotations is twice the angle. The mean displacement is off, as they are opposite.
        let expected = [
            (7, 2, -4.0),
            (7, 1, 0.0),
            (7, 3, 0.0),
            (5, 1, 0.0),
            (5, 2, 4.0),
            (5, 3, 0.0),
            (FIRST_ANGLE, 1, -2.0),
        ];
        assert_eq!(terms(equation), expected);
    }

    #[test]
    fn rotations_about_all_axes_give_two_angles_in_the_plane_of_the_shell() {
        // The normal is (3, 0, 4)/5: the x axis is 0.8 in the plane, along (4, 0, -3)/5. The
        // other angle is about the normal times that, y.
        let deck = deck(0.75, &["*BOUNDARY\n1,4,4,0.1\n1,5,5,0.2\n1,6,6,0.3\n"]);

        let first = deck.model.node(FIRST_ANGLE).unwrap();
        let second = deck.model.node(FIRST_ANGLE + 1).unwrap();
        for (actual, expected) in first.iter().zip([0.8, 0.0, -0.6]) {
            assert_close(*actual, expected);
        }
        for (actual, expected) in second.iter().zip([0.0, 1.0, 0.0]) {
            assert_close(*actual, expected);
        }
        let values = &deck.steps[0].prescribed_displacements;
        assert_close(values[&(FIRST_ANGLE, 1)], 0.8 * 0.1 - 0.6 * 0.3);
        assert_close(values[&(FIRST_ANGLE + 1, 1)], 0.2);
        assert_eq!(values.len(), 2);
        assert_eq!(deck.equations.as_slice().len(), 2);
    }

    #[test]
    fn a_fixed_rotation_within_2_6_degrees_of_the_normal_has_no_effect_and_no_warning() {
        let rotation = ["*BOUNDARY\n1,6,6,0.1\n"];
        let (deck, diagnostics) = read(2.5_f64.to_radians().tan(), &rotation).unwrap();
        assert!(fixed(&deck.steps[0]).is_empty());
        assert!(deck.equations.as_slice().is_empty());
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        let angle = 2.6_f64.to_radians();
        let (deck, _) = read(angle.tan(), &rotation).unwrap();
        let [((_, 1), value)] = fixed(&deck.steps[0])[..] else {
            panic!("{:?}", fixed(&deck.steps[0]));
        };
        assert_close(value, 0.1 * angle.sin());
    }

    #[test]
    fn each_step_gives_the_angles_their_values_anew() {
        let steps = ["*BOUNDARY\n1,4,5,0.1\n", "", "*BOUNDARY\n1,5,5,0.3\n"];
        let deck = deck(0.0, &steps);
        let at = |x: f64, y: f64| [((FIRST_ANGLE, 1), x), ((FIRST_ANGLE + 1, 1), y)];
        assert_eq!(fixed(&deck.steps[0]), at(0.1, 0.1));
        assert_eq!(fixed(&deck.steps[1]), at(0.1, 0.1));
        assert_eq!(fixed(&deck.steps[2]), at(0.1, 0.3));
        assert_eq!(deck.equations.as_slice().len(), 2);
    }

    #[test]
    fn a_moment_is_on_the_new_node_about_its_own_axis() {
        let deck = deck(0.75, &["*CLOAD\n1,4,2.\n", "*CLOAD\n1,4,3.\n"]);
        assert_eq!(deck.model.node(FIRST_ANGLE), Some([1.0, 0.0, 0.0]));
        for (step, moment) in deck.steps.iter().zip([2.0, 3.0]) {
            let loads: Vec<_> = step.concentrated_loads.iter().collect();
            assert_eq!(loads, [(&(FIRST_ANGLE, 1), &moment)]);
        }
        assert_eq!(deck.equations.as_slice().len(), 1);
    }

    #[test]
    fn a_moment_about_the_normal_is_dropped_with_one_warning() {
        let moment = "*CLOAD\n1,6,2.\n";
        let (deck, diagnostics) = read(0.0, &[moment, moment]).unwrap();
        assert!(deck.steps[0].concentrated_loads.is_empty());
        assert!(deck.equations.as_slice().is_empty());
        let [Diagnostic::Warning(warning)] = diagnostics.as_slice() else {
            panic!("{diagnostics:?}");
        };
        assert!(warning.contains("node 1 and direction 6"), "{warning}");
        // Only exactly about it.
        let angle = 0.01_f64.to_radians();
        let (deck, _) = read(angle.tan(), &[moment]).unwrap();
        assert_eq!(deck.steps[0].concentrated_loads.len(), 1);
    }

    #[test]
    fn more_rotations_and_moments_than_the_top_node_can_take_are_an_error() {
        // ccx leaves out what it cannot make an MPC for.
        let both = "*BOUNDARY\n1,5,5,0.1\n*CLOAD\n1,5,1.\n";
        let error = read(0.0, &[both]).unwrap_err();
        assert!(
            error.contains("moment at node 1") && error.contains("no DOF"),
            "{error}"
        );
    }

    #[test]
    fn rotations_of_a_node_with_different_amplitudes_are_an_error() {
        let with =
            |other: &str| format!("*BOUNDARY,AMPLITUDE=A\n1,4,4,0.1\n*BOUNDARY\n1,6,6,{other}\n");
        let error = read(0.75, &[&with("0.1")]).unwrap_err();
        assert!(error.contains("amplitude"), "{error}");
        let same = deck(0.75, &[&with("0.")]);
        assert_close(fixed(&same.steps[0])[0].1, 0.8 * 0.1 * 0.5);
        // ccx keeps the amplitude of the step that made the angle.
        let later = [
            "*BOUNDARY\n1,4,4,0.1\n",
            "*BOUNDARY,AMPLITUDE=A\n1,4,4,0.1\n",
        ];
        assert!(read(0.0, &later).unwrap_err().contains("amplitude"));
    }

    #[test]
    fn op_new_after_a_step_with_a_rotation_is_an_error() {
        let error = read(0.0, &["*BOUNDARY\n1,4,4\n", "*BOUNDARY,OP=NEW\n1,1\n"]).unwrap_err();
        assert!(
            error.contains("OP=NEW") && error.contains("node 1"),
            "{error}"
        );
        assert!(read(0.0, &["*BOUNDARY,OP=NEW\n1,4,4\n", ""]).is_ok());
    }

    #[test]
    fn a_rotation_cannot_be_fixed_where_it_is() {
        let error = read(0.0, &["", "*BOUNDARY,FIXED\n1,4,4\n"]).unwrap_err();
        assert!(error.contains("FIXED"), "{error}");
    }
}
