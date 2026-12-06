//! The load/BC tables of the step history, with ccx's repeat rules and static amplitude
//! scaling (boundarys.f, cloads.f, dloads.f, tempload.f, CalculiX.c).

use std::collections::{BTreeMap, HashMap};

use crate::material::dot;
use crate::model::{Centrifugal, Dof, ElementId, NodeId, RotationAxis};

/// `*AMPLITUDE`: piecewise linear in time, constant beyond the first and last points.
#[derive(Debug, Clone)]
pub struct Amplitude {
    pub points: Vec<(f64, f64)>,
    /// `TIME=TOTAL TIME`: evaluated at the total time instead of the step time.
    pub total_time: bool,
}

impl Amplitude {
    pub fn value_at(&self, time: f64) -> f64 {
        let (first, last) = (self.points[0], self.points[self.points.len() - 1]);
        if time <= first.0 {
            return first.1;
        }
        if time >= last.0 {
            return last.1;
        }
        let i = self
            .points
            .iter()
            .position(|p| p.0 > time)
            .expect("inside range");
        let ((t0, a0), (t1, a1)) = (self.points[i - 1], self.points[i]);
        a0 + (a1 - a0) * (time - t0) / (t1 - t0)
    }
}

pub type Amplitudes = HashMap<String, Amplitude>;

/// What a repeated definition of an existing key does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Repeat {
    /// `*BOUNDARY`: the new value replaces the old one.
    Replace,
    /// `*CLOAD`/`*DLOAD`: within one step values add up; in a later step the first
    /// definition replaces the old value.
    AddWithinStep,
}

#[derive(Debug, Clone)]
struct Entry {
    value: f64,
    amplitude: Option<String>,
    defined_in_step: bool,
}

/// One kind of load or BC, keyed by e.g. (node, dof).
#[derive(Debug, Clone)]
pub struct LoadTable<K> {
    entries: BTreeMap<K, Entry>,
    repeat: Repeat,
}

impl<K: Ord + Copy> LoadTable<K> {
    pub fn new(repeat: Repeat) -> Self {
        LoadTable {
            entries: BTreeMap::new(),
            repeat,
        }
    }

    pub fn begin_step(&mut self) {
        for entry in self.entries.values_mut() {
            entry.defined_in_step = false;
        }
    }

    /// `OP=NEW`. ccx removes SPCs but only zeroes loads; a zeroed load behaves exactly like
    /// a removed one (the next definition replaces it), so both are removed here.
    pub fn clear(&mut self) {
        self.entries.clear();
    }

    /// `OP=NEW` where zeroed entries still matter (a zeroed CENTRIF still claims its
    /// elements in ccx mafillsm.f): the values become 0 and the keys stay.
    pub fn zero(&mut self) {
        for entry in self.entries.values_mut() {
            entry.value = 0.0;
            entry.amplitude = None;
        }
    }

    pub fn define(&mut self, key: K, value: f64, amplitude: Option<String>) -> Result<(), String> {
        match self.entries.get_mut(&key) {
            Some(entry) if self.repeat == Repeat::AddWithinStep && entry.defined_in_step => {
                if entry.amplitude != amplitude {
                    return Err("a load given twice in one step must use the same amplitude".into());
                }
                entry.value += value;
            }
            _ => {
                self.entries.insert(
                    key,
                    Entry {
                        value,
                        amplitude,
                        defined_in_step: true,
                    },
                );
            }
        }
        Ok(())
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn uses_amplitudes(&self) -> bool {
        self.entries.values().any(|entry| entry.amplitude.is_some())
    }

    /// Values at the end of a step of length `step_time` ending at `total_time`.
    pub fn values_at_step_end(
        &self,
        amplitudes: &Amplitudes,
        step_time: f64,
        total_time: f64,
    ) -> BTreeMap<K, f64> {
        self.entries
            .iter()
            .map(|(key, entry)| (*key, scaled(entry, amplitudes, step_time, total_time)))
            .collect()
    }

    /// End of step (CalculiX.c): step-time amplitudes are dropped and their values frozen at
    /// the end-of-step value; total-time amplitudes stay attached.
    pub fn freeze_step_amplitudes(&mut self, amplitudes: &Amplitudes, step_time: f64) {
        for entry in self.entries.values_mut() {
            if let Some(name) = &entry.amplitude
                && !amplitudes[name].total_time
            {
                entry.value *= amplitudes[name].value_at(step_time);
                entry.amplitude = None;
            }
        }
    }
}

fn scaled(entry: &Entry, amplitudes: &Amplitudes, step_time: f64, total_time: f64) -> f64 {
    match &entry.amplitude {
        None => entry.value,
        Some(name) => {
            let amplitude = &amplitudes[name];
            let time = if amplitude.total_time {
                total_time
            } else {
                step_time
            };
            entry.value * amplitude.value_at(time)
        }
    }
}

/// Every load/BC table of the deck. A new load kind adds a table here and to
/// `begin_step`/`freeze_step_amplitudes`.
#[derive(Debug, Clone)]
pub struct LoadDatabase {
    pub boundaries: LoadTable<(NodeId, Dof)>,
    pub concentrated_loads: LoadTable<(NodeId, Dof)>,
    /// `*DLOAD Pn` per (element, 1-based face).
    pub pressures: LoadTable<(ElementId, usize)>,
    /// `*DLOAD GRAV` magnitude per body-load slot (see `BodyLoadSlots`).
    pub gravity: LoadTable<usize>,
    /// `*DLOAD CENTRIF` rotational speed squared per body-load slot.
    pub centrifugal: LoadTable<usize>,
    /// `*DLOAD BX/BY/BZ` per (element, 0-based direction).
    pub volume_forces: LoadTable<(ElementId, usize)>,
}

impl Default for LoadDatabase {
    fn default() -> Self {
        LoadDatabase {
            boundaries: LoadTable::new(Repeat::Replace),
            concentrated_loads: LoadTable::new(Repeat::AddWithinStep),
            pressures: LoadTable::new(Repeat::AddWithinStep),
            gravity: LoadTable::new(Repeat::AddWithinStep),
            centrifugal: LoadTable::new(Repeat::AddWithinStep),
            volume_forces: LoadTable::new(Repeat::AddWithinStep),
        }
    }
}

impl LoadDatabase {
    pub fn begin_step(&mut self) {
        self.boundaries.begin_step();
        self.concentrated_loads.begin_step();
        self.pressures.begin_step();
        self.gravity.begin_step();
        self.centrifugal.begin_step();
        self.volume_forces.begin_step();
    }

    pub fn uses_amplitudes(&self) -> bool {
        self.boundaries.uses_amplitudes()
            || self.concentrated_loads.uses_amplitudes()
            || self.pressures.uses_amplitudes()
            || self.gravity.uses_amplitudes()
            || self.centrifugal.uses_amplitudes()
            || self.volume_forces.uses_amplitudes()
    }

    pub fn freeze_step_amplitudes(&mut self, amplitudes: &Amplitudes, step_time: f64) {
        self.boundaries
            .freeze_step_amplitudes(amplitudes, step_time);
        self.concentrated_loads
            .freeze_step_amplitudes(amplitudes, step_time);
        self.pressures.freeze_step_amplitudes(amplitudes, step_time);
        self.gravity.freeze_step_amplitudes(amplitudes, step_time);
        self.centrifugal
            .freeze_step_amplitudes(amplitudes, step_time);
        self.volume_forces
            .freeze_step_amplitudes(amplitudes, step_time);
    }
}

/// A body load is identified, as in ccx bodyadd.f, by its target as written (element set
/// name or element number), its kind and its axis: a repeat of the same load adds to (or, in
/// a later step, replaces) the magnitude; any other is a separate load. GRAV loads are the
/// same if their unit directions are; CENTRIF loads if their axes are the same line (the
/// repeat's point and direction replace the old ones).
#[derive(Debug, Default)]
pub struct BodyLoadSlots {
    slots: Vec<BodyLoadSlot>,
}

#[derive(Debug)]
struct BodyLoadSlot {
    target: String,
    kind: BodyLoadKind,
    elements: Vec<ElementId>,
}

/// The kind of a body load with its axis.
#[derive(Debug, Clone, Copy)]
pub enum BodyLoadKind {
    /// GRAV with its unit direction.
    Gravity { direction: [f64; 3] },
    /// CENTRIF with its rotation axis.
    Centrifugal(RotationAxis),
}

impl BodyLoadKind {
    /// True if `self` repeats the existing load `old` (ccx bodyadd.f tolerances).
    fn repeats(&self, old: &BodyLoadKind) -> bool {
        let parallel = |a: [f64; 3], b: [f64; 3]| (dot(a, b) - 1.0).abs() <= 1e-10;
        match (*self, *old) {
            (BodyLoadKind::Gravity { direction }, BodyLoadKind::Gravity { direction: d }) => {
                parallel(direction, d)
            }
            (BodyLoadKind::Centrifugal(axis), BodyLoadKind::Centrifugal(old)) => {
                let offset: [f64; 3] = std::array::from_fn(|i| old.point[i] - axis.point[i]);
                let distance = dot(offset, offset).sqrt();
                parallel(axis.direction, old.direction)
                    && (distance <= 1e-10 || parallel(offset.map(|c| c / distance), old.direction))
            }
            _ => false,
        }
    }
}

impl BodyLoadSlots {
    /// Index of the slot for this target and load, created if new.
    pub fn slot(
        &mut self,
        target: &str,
        kind: BodyLoadKind,
        mut elements: Vec<ElementId>,
    ) -> usize {
        // ccx tests set membership per element, so a duplicate set entry counts once.
        elements.sort_unstable();
        elements.dedup();
        if let Some(index) = self
            .slots
            .iter()
            .position(|s| s.target == target && kind.repeats(&s.kind))
        {
            self.slots[index].kind = kind;
            return index;
        }
        self.slots.push(BodyLoadSlot {
            target: target.to_string(),
            kind,
            elements,
        });
        self.slots.len() - 1
    }

    /// Acceleration vector per element from the magnitude of each GRAV slot.
    pub fn accelerations(
        &self,
        magnitudes: &BTreeMap<usize, f64>,
    ) -> BTreeMap<ElementId, [f64; 3]> {
        let mut result = BTreeMap::new();
        for (&index, &magnitude) in magnitudes {
            let slot = &self.slots[index];
            let BodyLoadKind::Gravity { direction } = slot.kind else {
                unreachable!("the gravity table holds GRAV slots only");
            };
            for &id in &slot.elements {
                let total: &mut [f64; 3] = result.entry(id).or_insert([0.0; 3]);
                for (t, d) in total.iter_mut().zip(direction) {
                    *t += magnitude * d;
                }
            }
        }
        result
    }

    /// The centrifugal load per element from the speed squared of each CENTRIF slot. ccx
    /// applies one CENTRIF load per element, the last in set name order (mafillsm.f), but
    /// prints the first (printoutelem.f); an element in two loads is unsupported.
    pub fn centrifugal(
        &self,
        speeds_squared: &BTreeMap<usize, f64>,
    ) -> Result<BTreeMap<ElementId, Centrifugal>, String> {
        let mut result = BTreeMap::new();
        for (&index, &speed_squared) in speeds_squared {
            let slot = &self.slots[index];
            let BodyLoadKind::Centrifugal(axis) = slot.kind else {
                unreachable!("the centrifugal table holds CENTRIF slots only");
            };
            let load = Centrifugal {
                speed_squared,
                axis,
            };
            for &id in &slot.elements {
                if result.insert(id, load).is_some() {
                    return Err(format!(
                        "element {id} is in more than one CENTRIF load (unsupported)"
                    ));
                }
            }
        }
        Ok(result)
    }
}
