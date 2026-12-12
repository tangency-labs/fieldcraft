//! The fields' sweeps on a device (a GPU crate above this layer, #1463).
//!
//! Both fields smooth each level of the hierarchy by Gauss–Seidel sweeps over its colour phases
//! ([`super::cross_field`], [`super::position`]): within a phase no two vertices are neighbours, and a vertex's update reads
//! only the other colours' state, so a phase is one data-parallel step with no races. A device
//! holds one level's flat arrays ([`DeviceLevel`]: normals, points, the weighted neighbour rows,
//! the phases, and for the position field each vertex's lattice axes and pin) and its state (the
//! directions, or the lattice points), and runs it phase by phase ([`FieldDevice::phase`]), in
//! place. The host keeps everything else: the hierarchy, the coarsest level's start, the carry
//! from one level to the next, the sweep caps, the tolerance and cancelling between sweeps, so a
//! device run is the CPU's sweeps with the updates computed elsewhere. [`reference_update`] is
//! that update in double precision: the CPU sweeps call it themselves, so it is the CPU field's,
//! exactly.
//!
//! An application registers the device ([`register_field_device`]); `"backend": "gpu"` of
//! `mesh.shell` asks for it ([`super::FieldBackend::Device`]), and without one the fields refuse.
//! The CPU stays the default and the reference: a device is deterministic on itself and agrees
//! with it within the tolerance its tests state. Levels smaller than
//! [`super::FieldOptions::device_min_vertices`] stay on the CPU, where a dispatch costs more than
//! the work. Values a constraint fixes never come back from the device: a curve's direction is not
//! in any phase, and a lattice point on a curve is put back on its line in double precision, so
//! curves stay hard constraints exactly.

use std::sync::OnceLock;

use super::position::{Axes, moved as position_moved, update as position_update};
use super::{Level, Pin, X};
use crate::{Error, Result};

type P = [f64; 3];

/// Which field a level is smoothed for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Field {
    /// The orientation (cross) field: the state is one unit direction per vertex
    /// ([`super::cross_field`]).
    Orientation,
    /// The position field: the state is one lattice point per vertex, of a lattice of spacing
    /// `size` ([`super::position`]).
    Position { size: f64 },
}

/// One level of the hierarchy as a device takes it: flat arrays per vertex, the weighted
/// neighbour rows, and the colour phases.
pub struct DeviceLevel<'a> {
    level: &'a Level,
    phases: &'a [Vec<u32>],
    kind: Kind<'a>,
}

#[derive(Clone, Copy)]
enum Kind<'a> {
    Orientation,
    Position { axes: Axes<'a>, size: f64 },
}

impl<'a> DeviceLevel<'a> {
    pub(super) fn orientation(level: &'a Level, phases: &'a [Vec<u32>]) -> DeviceLevel<'a> {
        DeviceLevel { level, phases, kind: Kind::Orientation }
    }

    pub(super) fn position(level: &'a Level, phases: &'a [Vec<u32>], axes: Axes<'a>, size: f64) -> DeviceLevel<'a> {
        DeviceLevel { level, phases, kind: Kind::Position { axes, size } }
    }

    pub fn field(&self) -> Field {
        match self.kind {
            Kind::Orientation => Field::Orientation,
            Kind::Position { size, .. } => Field::Position { size },
        }
    }

    /// Vertices of the level.
    pub fn len(&self) -> usize {
        self.level.len()
    }

    pub fn is_empty(&self) -> bool {
        self.level.len() == 0
    }

    /// Unit normals: the tangent plane each vertex's state lies in.
    pub fn normals(&self) -> &[P] {
        &self.level.normals
    }

    /// The vertices' places (the position field's; on a coarse level, the area-weighted mean of
    /// the points it merges).
    pub fn points(&self) -> &[P] {
        &self.level.points
    }

    /// The weighted neighbour rows: vertex `v`'s neighbours and weights are
    /// `items[start[v]..start[v + 1]]`, in the order the update visits them.
    pub fn rows(&self) -> (&[usize], &[(u32, f64)]) {
        (&self.level.graph.start, &self.level.graph.items)
    }

    /// The colour phases in sweep order, each the vertices it moves, ascending. A vertex in no
    /// phase keeps its state.
    pub fn phases(&self) -> &[Vec<u32>] {
        self.phases
    }

    /// The position field's lattice axes at `v`: its direction `o` and `n × o` (`None` for the
    /// orientation field).
    pub fn axes(&self, v: u32) -> Option<(P, P)> {
        match self.kind {
            Kind::Orientation => None,
            Kind::Position { axes, .. } => Some(axes.of(v)),
        }
    }

    /// Where the position field's lattice must pass at `v`.
    pub fn pin(&self, v: u32) -> Pin {
        self.level.pin(v)
    }

    /// The vertices the phases move.
    pub(super) fn free(&self) -> usize {
        self.phases.iter().map(Vec::len).sum()
    }
}

/// Vertex `v`'s new state on `level` from the state `state` of every vertex, in double
/// precision, and how far it moved (the orientation field: 1 − cos of the turn, the cross's
/// representatives considered; the position field: the move in lattice steps squared, whole
/// steps left out). What a device computes for a vertex of a phase, and what the CPU sweeps do.
pub fn reference_update(level: &DeviceLevel, state: &[P], v: u32) -> (P, f64) {
    let old = state.get(v as usize).copied();
    match level.kind {
        Kind::Orientation => {
            let d = level.level.update(v, state);
            (d, super::moved(old.unwrap_or(X), d, level.level.normal(v)))
        }
        Kind::Position { axes, size } => {
            let p = position_update(level.level, v, axes, state, size);
            let (o, o1) = axes.of(v);
            (p, position_moved(old.unwrap_or(p), p, o, o1, size))
        }
    }
}

/// A device that runs the fields' colour phases.
pub trait FieldDevice {
    /// For reports: the adapter, such as `NVIDIA GeForce RTX 4070 (Vulkan)`.
    fn name(&self) -> String;
    /// Take `level` and the state of its vertices, replacing the level held before.
    fn load(&mut self, level: &DeviceLevel, state: &[P]) -> Result<()>;
    /// Run phase `phase` of the level held: every vertex of [`DeviceLevel::phases`]`[phase]`
    /// updated against the state as the device holds it, in place. `level` is the level loaded,
    /// for a device that reads it where it is (a GPU reads its own copy).
    fn phase(&mut self, level: &DeviceLevel, phase: usize) -> Result<()>;
    /// The sum of the moves ([`reference_update`]'s second value) of the vertices the phases
    /// moved since the level was loaded or this was last asked, each vertex's last move counted
    /// once (one sweep's, read after each sweep).
    fn moved(&mut self) -> Result<f64>;
    /// The state of `level`'s vertices (the level loaded) as the device holds it: directions of
    /// unit length in their tangent planes, lattice points in theirs (a device of lower precision
    /// puts its values back there in double precision). The device may let the level go.
    fn state(&mut self, level: &DeviceLevel) -> Result<Vec<P>>;
}

/// Makes a device for one run of the fields.
pub type FieldFactory = dyn Fn() -> Result<Box<dyn FieldDevice>> + Send + Sync;

static FACTORY: OnceLock<Box<FieldFactory>> = OnceLock::new();

/// Register the process's field device (an application does this once at start; a second
/// registration is ignored).
pub fn register_field_device(factory: Box<FieldFactory>) {
    let _ = FACTORY.set(factory);
}

/// The registered field device's factory, if an application registered one.
pub fn field_device_factory() -> Option<&'static FieldFactory> {
    FACTORY.get().map(|b| b.as_ref())
}

/// Why the device backend is refused in a build with no device.
const NO_DEVICE: &str = "this build has no GPU for the shell's fields (no field device is registered): mesh with `backend: \"cpu\"`";

/// The device a run asks for: none for the CPU backend, else the registered one (an error when
/// the build has none, or it cannot open).
pub(crate) fn open(backend: super::FieldBackend) -> Result<Option<Box<dyn FieldDevice>>> {
    match backend {
        super::FieldBackend::Cpu => Ok(None),
        super::FieldBackend::Device => {
            let factory = field_device_factory().ok_or_else(|| Error::Unsupported(NO_DEVICE.into()))?;
            factory().map(Some)
        }
    }
}

/// What one level's sweeps did.
pub(super) struct Swept {
    pub sweeps: usize,
    pub settled: bool,
    /// The last sweep's mean move.
    pub change: f64,
    /// Whether the device ran them.
    pub on_device: bool,
}

/// `level`'s sweeps, on `device` when one is given and the level has at least `min_vertices`
/// vertices, else on the CPU. The state of the vertices no phase moves is never read back.
pub(super) fn smooth(
    device: Option<&mut Box<dyn FieldDevice>>,
    min_vertices: usize,
    level: &DeviceLevel,
    state: &mut [P],
    max_sweeps: usize,
    tolerance: f64,
) -> Result<Swept> {
    let free = level.free();
    let Some(device) = device.filter(|_| level.len() >= min_vertices && free > 0 && max_sweeps > 0) else {
        let (sweeps, settled, change) = super::sweeps(level.phases, state, max_sweeps, tolerance, |v, read| reference_update(level, read, v))?;
        return Ok(Swept { sweeps, settled, change, on_device: false });
    };
    // Loading packs and uploads the level: not for a cancelled command.
    fieldcraft_model::progress::check()?;
    device.load(level, state)?;
    let (sweeps, settled, change) = super::settle(free, max_sweeps, tolerance, || {
        for (k, phase) in level.phases.iter().enumerate() {
            if !phase.is_empty() {
                device.phase(level, k)?;
            }
        }
        let total = device.moved()?;
        // A sum of 1 − cos or of squares: a negative one would pass for settled.
        if !(total.is_finite() && total >= 0.0) {
            return Err(Error::Failed(format!("{}: a sweep's moves add up to {total}", device.name())));
        }
        Ok(total)
    })?;
    // The read-back can wait long on a device: not started for a cancelled command, nor its
    // result taken.
    fieldcraft_model::progress::check()?;
    let back = device.state(level)?;
    fieldcraft_model::progress::check()?;
    if back.len() != state.len() {
        return Err(Error::Failed(format!("{} returned {} values for {} vertices", device.name(), back.len(), state.len())));
    }
    for &v in level.phases.iter().flatten() {
        let (Some(slot), Some(&x)) = (state.get_mut(v as usize), back.get(v as usize)) else { continue };
        if !x.iter().all(|c| c.is_finite()) {
            return Err(Error::Failed(format!("{}: vertex {v}'s value is not a number", device.name())));
        }
        *slot = x;
    }
    Ok(Swept { sweeps, settled, change, on_device: true })
}

#[cfg(test)]
mod tests;
