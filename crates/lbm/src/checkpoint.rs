//! CPU restart state, streamed without cloning population or output arrays.
//!
//! The host owns file confinement, atomic replacement and the identity of the original
//! model/settings. The solver owns this versioned binary state and its shape checks. Numbers
//! retain their IEEE bits; signed populations are valid and are never required to be positive.

use std::io::{Read, Write};

use crate::{Error, Result};

/// Summary of a checkpointed run's extension on resume (`extend: true`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Extension {
    pub resumed_from: u64,
    pub original_steps: u64,
    pub new_steps: u64,
    pub original_history_every: u64,
    pub new_history_every: u64,
    pub kept_frames: usize,
    pub added_frames: usize,
    pub planned_frames: u64,
    /// The saved run had already stopped as steady, and still does: no step is added.
    pub steady: bool,
}

/// An explicit checkpoint destination. A host must validate identity before invoking `restore`
/// and publish a save atomically only after `write` succeeds. No filesystem is used by LBM.
pub trait Store {
    fn every(&self) -> u64;
    /// Whether resuming from this store may extend the step's planned length (`setup.steps`).
    fn extend(&self) -> bool {
        false
    }
    /// Called once when resuming a checkpoint with `extend: true`, recording the original and
    /// new lengths and schedules.
    fn extended(&mut self, _info: Extension) {}
    /// Conservative solver-state bound checked before loading output/history arrays.
    fn checked_memory(&mut self, _bytes: u64) {}
    fn load(&mut self, restore: &mut dyn FnMut(&mut dyn Read) -> Result<u64>) -> Result<bool>;
    fn save(&mut self, step: u64, write: &mut dyn FnMut(&mut dyn Write) -> Result<()>) -> Result<()>;
}

#[doc(hidden)]
pub trait Archive {
    fn loading(&self) -> bool;
    fn bytes(&mut self, value: &mut [u8]) -> Result<()>;
}

pub(crate) struct Reader<'a>(pub &'a mut dyn Read);
pub(crate) struct Writer<'a>(pub &'a mut dyn Write);

impl Archive for Reader<'_> {
    fn loading(&self) -> bool {
        true
    }
    fn bytes(&mut self, value: &mut [u8]) -> Result<()> {
        self.0.read_exact(value).map_err(|e| Error::Invalid(format!("checkpoint read: {e}")))
    }
}
impl Archive for Writer<'_> {
    fn loading(&self) -> bool {
        false
    }
    fn bytes(&mut self, value: &mut [u8]) -> Result<()> {
        self.0.write_all(value).map_err(|e| Error::Invalid(format!("checkpoint write: {e}")))
    }
}

pub(crate) fn u64(a: &mut dyn Archive, value: &mut u64) -> Result<()> {
    let mut bytes = value.to_le_bytes();
    a.bytes(&mut bytes)?;
    *value = u64::from_le_bytes(bytes);
    Ok(())
}
pub(crate) fn boolean(a: &mut dyn Archive, value: &mut bool) -> Result<()> {
    let mut bytes = [u8::from(*value)];
    a.bytes(&mut bytes)?;
    *value = match bytes {
        [0] => false,
        [1] => true,
        _ => return Err(Error::Invalid("checkpoint boolean is invalid".into())),
    };
    Ok(())
}
pub(crate) fn f64(a: &mut dyn Archive, value: &mut f64) -> Result<()> {
    let mut bits = value.to_bits();
    u64(a, &mut bits)?;
    let read = f64::from_bits(bits);
    if !read.is_finite() {
        return Err(Error::Invalid("checkpoint contains a non-finite number".into()));
    }
    *value = read;
    Ok(())
}
pub(crate) fn fixed(a: &mut dyn Archive, value: u64) -> Result<()> {
    let mut read = value;
    u64(a, &mut read)?;
    if read != value {
        return Err(Error::Invalid("checkpoint topology or settings differ from this flow".into()));
    }
    Ok(())
}
pub(crate) fn count(a: &mut dyn Archive, value: usize, max: usize) -> Result<usize> {
    let mut read = value as u64;
    u64(a, &mut read)?;
    usize::try_from(read).ok().filter(|n| *n <= max).ok_or_else(|| Error::Limit("checkpoint array exceeds its expected bound".into()))
}
pub(crate) fn resize<T: Default>(values: &mut Vec<T>, len: usize) -> Result<()> {
    if len > values.len() {
        values.try_reserve_exact(len - values.len()).map_err(|_| Error::Limit("not enough memory for checkpoint state".into()))?;
    }
    values.resize_with(len, T::default);
    Ok(())
}
pub(crate) fn doubles(a: &mut dyn Archive, values: &mut Vec<f64>, expected: usize) -> Result<()> {
    fixed(a, expected as u64)?;
    if a.loading() {
        resize(values, expected)?;
    }
    if values.len() != expected {
        return Err(Error::Invalid("checkpoint state array has the wrong length".into()));
    }
    for value in values {
        f64(a, value)?;
    }
    Ok(())
}
pub(crate) fn vectors<const N: usize>(a: &mut dyn Archive, values: &mut Vec<[f64; N]>, expected: usize) -> Result<()>
where
    [f64; N]: Default,
{
    fixed(a, expected as u64)?;
    if a.loading() {
        resize(values, expected)?;
    }
    if values.len() != expected {
        return Err(Error::Invalid("checkpoint state array has the wrong length".into()));
    }
    for value in values {
        for v in value {
            f64(a, v)?;
        }
    }
    Ok(())
}

pub(crate) fn singles(a: &mut dyn Archive, values: &mut Vec<f32>, expected: usize) -> Result<()> {
    fixed(a, expected as u64)?;
    if a.loading() {
        resize(values, expected)?;
    }
    if values.len() != expected {
        return Err(Error::Invalid("checkpoint field has the wrong length".into()));
    }
    for v in values {
        let mut bytes = v.to_le_bytes();
        a.bytes(&mut bytes)?;
        *v = f32::from_le_bytes(bytes);
        if !v.is_finite() {
            return Err(Error::Invalid("checkpoint field is non-finite".into()));
        }
    }
    Ok(())
}

/// What a run's memory check counted for its frames, histories and monitor windows. An extended
/// run keeps what its shorter lengths recorded beside what its schedule still adds, more than a
/// run of its length alone: [`Room::admit`] checks that before the saved arrays are read.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Room {
    /// Bytes counted for the run, and the bound on them.
    pub needed: u64,
    pub max_memory: u64,
    pub max_frame_bytes: u64,
    /// Frames, history samples and monitor windows counted, and the bytes each takes.
    pub frames: u64,
    pub frame_bytes: u64,
    pub samples: u64,
    pub sample_bytes: u64,
    pub windows: u64,
    pub window_bytes: u64,
}

impl Room {
    /// The bytes a run keeping `frames`, `samples` and `windows` needs, refused over a bound.
    fn admit(&self, frames: u64, samples: u64, windows: u64) -> Result<u64> {
        let frame_bytes = frames.saturating_mul(self.frame_bytes);
        if frame_bytes > self.max_frame_bytes {
            return Err(Error::Limit(format!(
                "the extended run keeps {frames} frames, those of its shorter length included, which need {}, above the cap of {}: extend it by less, or start a new run with fewer frames",
                crate::memory::megabytes(frame_bytes),
                crate::memory::megabytes(self.max_frame_bytes)
            )));
        }
        let needed = self
            .needed
            .saturating_add(frames.saturating_sub(self.frames).saturating_mul(self.frame_bytes))
            .saturating_add(samples.saturating_sub(self.samples).saturating_mul(self.sample_bytes))
            .saturating_add(windows.saturating_sub(self.windows).saturating_mul(self.window_bytes));
        if needed > self.max_memory {
            return Err(Error::Limit(format!(
                "the extended CPU checkpoint run needs up to {needed} bytes with the frames, histories and monitor windows of its shorter length; memory bound is {}: extend it by less, or start a new run",
                self.max_memory
            )));
        }
        Ok(needed)
    }
}

/// Most length extensions recorded in one checkpointed run.
const MAX_SEGMENTS: usize = 1024;

/// One schedule segment of a checkpointed run: from `from_step` onward, frames and histories
/// follow the schedule for `total_steps`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Segment {
    pub from_step: u64,
    pub total_steps: u64,
}

pub(crate) fn frame_step(total: u64, planned: u64, j: u64) -> u64 {
    j.saturating_mul(total).saturating_add(planned / 2) / planned.max(1)
}

fn expected_frame_steps(segments: &[Segment], k: u64, frames: u32, finished: bool) -> Vec<u64> {
    let mut steps = Vec::new();
    for (idx, seg) in segments.iter().enumerate() {
        let end = segments.get(idx + 1).map_or(k, |next| next.from_step);
        let planned = u64::from(frames).min(seg.total_steps).max(1);
        if idx == 0 {
            steps.push(0);
        }
        for j in 1..=planned {
            let s = frame_step(seg.total_steps, planned, j);
            if s > seg.from_step && s <= end {
                steps.push(s);
            }
        }
    }
    if finished && steps.last().copied() != Some(k) {
        steps.push(k);
    }
    steps
}

fn expected_history_steps(segments: &[Segment], k: u64) -> Result<Vec<u64>> {
    let mut steps = Vec::new();
    let cap = usize::try_from(k).unwrap_or(usize::MAX).saturating_add(1).min(crate::Limits::MAX_STEPS as usize + 1);
    for (idx, seg) in segments.iter().enumerate() {
        let end = segments.get(idx + 1).map_or(k, |next| next.from_step);
        let every = seg.total_steps.div_ceil(crate::solve::MAX_HISTORY).max(1);
        let mut m = (seg.from_step / every).saturating_add(1).saturating_mul(every);
        while m <= end {
            if steps.len() >= cap {
                return Err(Error::Limit("checkpoint history exceeds its expected bound".into()));
            }
            steps.push(m);
            m = m.saturating_add(every);
        }
        if end == seg.total_steps && end > seg.from_step && !end.is_multiple_of(every) {
            if steps.len() >= cap {
                return Err(Error::Limit("checkpoint history exceeds its expected bound".into()));
            }
            steps.push(end);
        }
    }
    Ok(steps)
}

/// The time-loop state is borrowed: saving it never copies the saved frames or histories.
pub(crate) struct RunState<'a> {
    pub segments: &'a mut Vec<Segment>,
    pub validity: &'a mut Vec<crate::validity::Sample>,
    pub k: &'a mut u64,
    /// Last event of the ordinary loop, excluding the additional storage boundaries.
    pub last_event: &'a mut u64,
    pub next_frame: &'a mut u64,
    pub finished: &'a mut bool,
    pub frames: &'a mut Vec<crate::solve::Frame>,
    pub times: &'a mut Vec<f64>,
    pub forces: &'a mut Vec<Vec<[f64; 3]>>,
    pub heats: &'a mut Vec<Vec<f64>>,
    /// Every conducting solid's radiation history, when one radiates (none otherwise, so a run
    /// without radiation writes what it always wrote).
    pub radiated: &'a mut Vec<Vec<f64>>,
    pub zones: &'a mut Vec<crate::solve::ZoneHistory>,
    pub monitor: &'a mut Option<crate::steady::Monitor>,
    pub surface: &'a mut Option<crate::solve::SurfaceHistory>,
}

impl RunState<'_> {
    pub fn archive(&mut self, a: &mut dyn Archive, setup: &crate::Setup, extend: bool, room: &mut Room) -> Result<Option<Extension>> {
        let tag_v7 = u64::from_le_bytes(*b"FCRST7\0\0");
        let tag_v8 = u64::from_le_bytes(*b"FCRST8\0\0");
        if a.loading() {
            let mut tag = 0u64;
            u64(a, &mut tag)?;
            if tag == tag_v7 {
                if extend {
                    return Err(Error::Invalid(
                        "legacy FCRST7 checkpoint cannot be extended; resume without `extend` at the original length or start a new checkpoint"
                            .into(),
                    ));
                }
                *self.segments = vec![Segment { from_step: 0, total_steps: setup.steps }];
            } else if tag == tag_v8 {
                let mut dt_bits = 0u64;
                u64(a, &mut dt_bits)?;
                if dt_bits != setup.time_step.to_bits() {
                    return Err(Error::Invalid(format!(
                        "the checkpoint was solved with a time step of {} s and this run would take {} s: a resumed run keeps its time step; set the step's `time_step` to the checkpoint's",
                        f64::from_bits(dt_bits),
                        setup.time_step
                    )));
                }
                let seg_len = count(a, 0, MAX_SEGMENTS)?;
                if seg_len == 0 {
                    return Err(Error::Invalid("checkpoint schedule has no segments".into()));
                }
                self.segments.clear();
                self.segments.try_reserve_exact(seg_len).map_err(|_| Error::Limit("not enough memory for checkpoint schedule".into()))?;
                let max_total = setup.steps.max(crate::Limits::MAX_STEPS);
                for _ in 0..seg_len {
                    let (mut from_step, mut total_steps) = (0u64, 0u64);
                    u64(a, &mut from_step)?;
                    u64(a, &mut total_steps)?;
                    if total_steps == 0 || total_steps > max_total {
                        return Err(Error::Invalid("checkpoint schedule step count is out of range".into()));
                    }
                    self.segments.push(Segment { from_step, total_steps });
                }
                if self.segments.first().is_none_or(|s| s.from_step != 0)
                    || self.segments.windows(2).any(|w| {
                        w.get(1).zip(w.first()).is_some_and(|(b, a)| {
                            b.from_step == 0 || b.from_step < a.from_step || b.from_step > a.total_steps || b.total_steps <= a.total_steps
                        })
                    })
                {
                    return Err(Error::Invalid("checkpoint schedule segments are invalid".into()));
                }
            } else {
                return Err(Error::Invalid("checkpoint topology or settings differ from this flow".into()));
            }
        } else {
            fixed(a, tag_v8)?;
            fixed(a, setup.time_step.to_bits())?;
            let _ = count(a, self.segments.len(), MAX_SEGMENTS)?;
            for seg in &*self.segments {
                let (mut from_step, mut total_steps) = (seg.from_step, seg.total_steps);
                u64(a, &mut from_step)?;
                u64(a, &mut total_steps)?;
            }
        }
        let last_seg = self.segments.last().copied().ok_or_else(|| Error::Invalid("checkpoint schedule has no segments".into()))?;
        let last_total = last_seg.total_steps;
        if a.loading() {
            if !extend && setup.steps != last_total {
                return Err(Error::Invalid(format!(
                    "checkpoint run length ({last_total} steps) differs from this step ({} steps); pass `extend: true` to extend",
                    setup.steps
                )));
            }
            if extend && setup.steps < last_total {
                return Err(Error::Invalid(format!(
                    "cannot shorten a checkpointed run on resume with `extend` ({last_total} steps to {} steps)",
                    setup.steps
                )));
            }
        }
        u64(a, self.k)?;
        if *self.k == 0 || *self.k > last_total || *self.k < last_seg.from_step {
            return Err(Error::Invalid("checkpoint step is outside this run".into()));
        }
        u64(a, self.last_event)?;
        if *self.last_event > *self.k {
            return Err(Error::Invalid("checkpoint reporting event is beyond its saved step".into()));
        }
        u64(a, self.next_frame)?;
        boolean(a, self.finished)?;
        let planned = u64::from(setup.frames).min(last_total).max(1);
        let scheduled = (1..=planned).take_while(|j| frame_step(last_total, planned, *j) <= *self.k).count();
        if *self.next_frame != scheduled as u64 + 1 {
            return Err(Error::Invalid("checkpoint frame cursor differs from its step".into()));
        }
        if a.loading() && (self.segments.len() > 1 || setup.steps > last_total) {
            let mut planned = self.segments.clone();
            if setup.steps > last_total {
                planned.push(Segment { from_step: *self.k, total_steps: setup.steps });
            }
            let first_total = planned.first().map_or(setup.steps, |s| s.total_steps);
            let window = self.monitor.as_ref().map(|m| m.window_of(first_total, setup.time_step)).transpose()?;
            room.needed = room.admit(
                expected_frame_steps(&planned, setup.steps, setup.frames, false).len() as u64,
                expected_history_steps(&planned, setup.steps)?.len() as u64,
                window.map_or(0, |w| setup.steps / w + 1),
            )?;
        }
        let frame_steps = expected_frame_steps(self.segments, *self.k, setup.frames, *self.finished);
        let expected_frames = frame_steps.len();
        fixed(a, expected_frames as u64)?;
        if a.loading() {
            self.frames.clear();
        }
        resize(self.frames, expected_frames)?;
        for (f, &step) in self.frames.iter_mut().zip(&frame_steps) {
            fixed(a, step)?;
            f.step = step;
            fixed(a, (step as f64 * setup.time_step).to_bits())?;
            f.time = step as f64 * setup.time_step;
            fixed(a, setup.grid.len() as u64)?;
            if a.loading() {
                resize(&mut f.velocity, setup.grid.len())?;
            }
            if f.velocity.len() != setup.grid.len() {
                return Err(Error::Invalid("checkpoint velocity field has the wrong length".into()));
            }
            for v in &mut f.velocity {
                for c in v {
                    let mut b = c.to_le_bytes();
                    a.bytes(&mut b)?;
                    *c = f32::from_le_bytes(b);
                    if !c.is_finite() {
                        return Err(Error::Invalid("checkpoint velocity is non-finite".into()));
                    }
                }
            }
            singles(a, &mut f.pressure, setup.grid.len())?;
            singles(a, &mut f.temperature, if setup.thermal.is_some() { setup.grid.len() } else { 0 })?;
            singles(a, &mut f.fill, if setup.surface.is_some() { setup.grid.len() } else { 0 })?;
            f64(a, &mut f.mass)?;
        }
        let history_steps = expected_history_steps(self.segments, *self.k)?;
        let samples = history_steps.len();
        doubles(a, self.times, samples)?;
        for (time, step) in self.times.iter().zip(&history_steps) {
            if time.to_bits() != (*step as f64 * setup.time_step).to_bits() {
                return Err(Error::Invalid("checkpoint history time differs from its step".into()));
            }
        }
        fixed(a, self.forces.len() as u64)?;
        for h in self.forces.iter_mut() {
            vectors(a, h, samples)?;
        }
        fixed(a, self.heats.len() as u64)?;
        for h in self.heats.iter_mut().chain(self.radiated.iter_mut()) {
            doubles(a, h, samples)?;
        }
        fixed(a, self.zones.len() as u64)?;
        for h in self.zones.iter_mut() {
            doubles(a, &mut h.flow, samples)?;
            doubles(a, &mut h.pressure, samples)?;
            doubles(a, &mut h.fan_rise, if h.fan || h.actuator_disk { samples } else { 0 })?;
        }
        fixed(a, u64::from(self.surface.is_some()))?;
        if let Some(s) = self.surface.as_mut() {
            vectors(a, &mut s.min, samples)?;
            vectors(a, &mut s.max, samples)?;
            doubles(a, &mut s.volume, samples)?;
        }
        fixed(a, u64::from(self.monitor.is_some()))?;
        if let Some(m) = self.monitor.as_mut() {
            m.checkpoint(a, setup, *self.k, *self.finished, self.segments)?;
        } else if *self.finished {
            return Err(Error::Invalid("checkpoint has an early stop without a steady rule".into()));
        }
        let len = count(a, self.validity.len(), crate::validity::MAX_SAMPLES)?;
        if a.loading() {
            resize(self.validity, len)?;
        }
        let mut previous = None;
        for s in self.validity.iter_mut() {
            u64(a, &mut s.step)?;
            boolean(a, &mut s.invalid)?;
            f64(a, &mut s.density_min)?;
            f64(a, &mut s.density_max)?;
            f64(a, &mut s.density_departure)?;
            f64(a, &mut s.mach_min)?;
            f64(a, &mut s.mach_max)?;
            if s.step > *self.k || previous.is_some_and(|p| s.step <= p) || !s.valid() {
                return Err(Error::Invalid("checkpoint validity sample is invalid".into()));
            }
            previous = Some(s.step);
        }
        if a.loading() && extend {
            let old_every = last_total.div_ceil(crate::solve::MAX_HISTORY).max(1);
            let new_every = setup.steps.div_ceil(crate::solve::MAX_HISTORY).max(1);
            let kept_frames = self.frames.len();
            if setup.steps > last_total {
                if self.segments.len() >= MAX_SEGMENTS {
                    return Err(Error::Limit("checkpoint has too many length extensions".into()));
                }
                self.segments.push(Segment { from_step: *self.k, total_steps: setup.steps });
                if let Some(m) = self.monitor.as_mut() {
                    *self.finished = m.extend(setup, *self.k, *self.finished)?;
                }
            }
            let new_planned = u64::from(setup.frames).min(setup.steps).max(1);
            let new_scheduled = (1..=new_planned).take_while(|j| frame_step(setup.steps, new_planned, *j) <= *self.k).count();
            *self.next_frame = new_scheduled as u64 + 1;
            let added_frames = if *self.finished { 0 } else { (new_planned as usize).saturating_sub(new_scheduled) };
            return Ok(Some(Extension {
                resumed_from: *self.k,
                original_steps: last_total,
                new_steps: setup.steps,
                original_history_every: old_every,
                new_history_every: new_every,
                kept_frames,
                added_frames,
                planned_frames: new_planned,
                steady: *self.finished,
            }));
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::{FluidResult, solve_fluid_checkpointed};
    use crate::steady::StopReason;
    use crate::{Limits, solve_fluid};
    use fieldcraft_model::{Averaging, BoxFaces, FaceCondition, Fluid, FluidDomain, Material, Model, Procedure, Steady, Step};

    /// The time step of [`shear`], and its steady window (16 steps, a sample every 2).
    const DT: f64 = 0.025;
    const WINDOW: f64 = 16.0 * DT;

    /// One checkpoint in memory; `stop` interrupts the run right after that many saves.
    #[derive(Default)]
    struct Kept {
        bytes: Vec<u8>,
        every: u64,
        resume: bool,
        extend: bool,
        stop: usize,
        extension: Option<Extension>,
        checked: u64,
    }

    impl Store for Kept {
        fn every(&self) -> u64 {
            self.every
        }
        fn extend(&self) -> bool {
            self.extend
        }
        fn extended(&mut self, info: Extension) {
            self.extension = Some(info);
        }
        fn checked_memory(&mut self, bytes: u64) {
            self.checked = bytes;
        }
        fn load(&mut self, restore: &mut dyn FnMut(&mut dyn Read) -> Result<u64>) -> Result<bool> {
            if self.resume {
                restore(&mut self.bytes.as_slice())?;
            }
            Ok(self.resume)
        }
        fn save(&mut self, _: u64, write: &mut dyn FnMut(&mut dyn Write) -> Result<()>) -> Result<()> {
            let mut bytes = Vec::new();
            write(&mut bytes)?;
            self.bytes = bytes;
            self.stop = self.stop.wrapping_sub(1);
            if self.stop == 0 { Err(Error::Invalid("interrupted".into())) } else { Ok(()) }
        }
    }

    /// Shear flow from rest under a moving wall, 1 × 8 × 1 cells.
    fn shear(steps: u64, steady: Option<Steady>) -> Model {
        let mut m = Model::default();
        m.add_material("Oil", Material { density: Some(1.0), fluid: Some(Fluid::Newtonian { viscosity: 0.1 }), ..Material::default() }).unwrap();
        let mut faces = BoxFaces::default();
        for f in [&mut faces.x_min, &mut faces.x_max, &mut faces.z_min, &mut faces.z_max] {
            *f = FaceCondition::Periodic {};
        }
        faces.y_max = FaceCondition::MovingWall { velocity: [0.1, 0.0, 0.0] };
        let domain = FluidDomain {
            material: "Oil".into(),
            min: [0.0; 3],
            max: [0.125, 1.0, 0.125],
            spacing: 0.125,
            faces,
            obstacles: vec![],
            surfaces: vec![],
            initial_velocity: [0.0; 3],
            acceleration: [0.0; 3],
            tolerance: None,
            thermal: None,
            porous: vec![],
            fans: vec![],
            actuator_disks: vec![],
            baffles: vec![],
            free_surface: None,
            layers: vec![],
            refinement: vec![],
        };
        m.add_fluid_domain("Gap", domain).unwrap();
        let p = Procedure::Fluid {
            domain: "Gap".into(),
            end_time: None,
            steps: Some(steps),
            time_step: Some(DT),
            frames: 4,
            magic: None,
            sigma: None,
            collision: None,
            turbulence: None,
            steady,
            walls: Default::default(),
            inlet_ramp: None,
            trace_bulk_one: false,
        };
        m.add_step(Step::new("Run", p), None).unwrap();
        m
    }

    fn rule(tolerance: f64, min_time: Option<f64>, start: Option<f64>) -> Option<Steady> {
        let averaging = start.map(|start| Averaging { start });
        Some(Steady { monitors: vec![], tolerance, window: Some(WINDOW), min_time, divergence: None, averaging })
    }

    fn solve(m: &Model, store: &mut Kept) -> Result<FluidResult> {
        solve_fluid_checkpointed(m, None, &[], &Limits::default(), store)
    }

    fn whole(m: &Model) -> FluidResult {
        solve_fluid(m, None, &[], &Limits::default()).unwrap()
    }

    /// Run `steady` over `short` steps to its end, extend it to `long`, interrupt that at its first
    /// save (step 17, between two samples when `short` is 16) and resume it without `extend`.
    fn in_parts(steady: &Option<Steady>, short: u64, long: u64) -> (FluidResult, FluidResult) {
        let mut store = Kept { every: 17, ..Kept::default() };
        let first = solve(&shear(short, steady.clone()), &mut store).unwrap();
        (store.resume, store.extend, store.stop) = (true, true, 1);
        assert!(solve(&shear(long, steady.clone()), &mut store).is_err(), "interrupted");
        (store.extend, store.stop) = (false, 0);
        (first, solve(&shear(long, steady.clone()), &mut store).unwrap())
    }

    #[test]
    fn an_extended_run_ends_with_the_uninterrupted_runs_fields_and_forces() {
        let (_, extended) = in_parts(&None, 16, 64);
        let full = whole(&shear(64, None));
        assert_eq!(extended.frames.last(), full.frames.last());
        assert_eq!((extended.history_times, extended.forces), (full.history_times, full.forces));
        assert_eq!(extended.frames.iter().map(|f| f.step).collect::<Vec<_>>(), [0, 4, 8, 12, 16, 32, 48, 64]);
    }

    #[test]
    fn an_averaging_start_beyond_the_first_end_is_kept_by_the_extension() {
        // The start (step 24) is clamped to the first run's end, whose last sample is averaged there.
        let steady = rule(1e-9, None, Some(24.0 * DT));
        let (first, extended) = in_parts(&steady, 16, 64);
        assert_eq!(first.steady.unwrap().averages[0].samples, 1);
        let full = whole(&shear(64, steady));
        assert!(full.steady.as_ref().unwrap().averages[0].samples > 1);
        assert_eq!(extended.steady, full.steady, "the start-up never enters the averages");
        assert_eq!(extended.frames.last(), full.frames.last());
    }

    #[test]
    fn a_minimum_time_beyond_the_first_end_is_kept_by_the_extension() {
        // Loose enough to be steady from the third window on; the minimum (step 96) is clamped to 64.
        let steady = rule(0.9, Some(96.0 * DT), None);
        let (first, extended) = in_parts(&steady, 64, 160);
        assert_eq!((first.stats.steps, first.steady.unwrap().reason), (64, StopReason::Steady));
        let full = whole(&shear(160, steady));
        assert!((96..160).contains(&full.stats.steps), "{}", full.stats.steps);
        assert_eq!((extended.stats.steps, &extended.steady), (full.stats.steps, &full.steady));
        assert_eq!(extended.frames.last(), full.frames.last());
    }

    #[test]
    fn a_run_that_stopped_as_steady_stays_stopped_and_says_so() {
        let steady = rule(0.9, None, None);
        let mut store = Kept { every: 1000, ..Kept::default() };
        let first = solve(&shear(160, steady.clone()), &mut store).unwrap();
        assert!(first.stats.steps < 160);
        (store.resume, store.extend) = (true, true);
        let again = solve(&shear(320, steady), &mut store).unwrap();
        assert_eq!((again.stats.steps, &again.frames), (first.stats.steps, &first.frames));
        let extension = store.extension.unwrap();
        assert!(extension.steady && extension.added_frames == 0, "{extension:?}");
    }

    #[test]
    fn the_frames_and_windows_an_extension_keeps_count_against_the_caps() {
        let mut store = Kept { every: 1000, ..Kept::default() };
        let steady = rule(1e-9, None, None);
        solve(&shear(16, steady.clone()), &mut store).unwrap();
        let alone = store.checked;
        (store.resume, store.extend) = (true, true);
        // Frames 0, 4, 8, 12, 16, then 32, 48, 64: eight, where a run of 64 steps keeps five.
        let m = shear(64, steady);
        let frame = crate::memory::Memory::estimate(&m, None, crate::backend::Choice::Cpu).unwrap().frame_bytes / 5;
        let mut limits = Limits { max_frame_bytes: 8 * frame - 1, ..Limits::default() };
        let refused = solve_fluid_checkpointed(&m, None, &[], &limits, &mut store).unwrap_err().to_string();
        assert!(refused.contains("8 frames") && refused.contains("cap"), "{refused}");
        limits.max_frame_bytes += 1;
        assert_eq!(solve_fluid_checkpointed(&m, None, &[], &limits, &mut store).unwrap().frames.len(), 8);
        assert!(store.checked >= alone + 3 * frame, "{} after {alone}", store.checked);
        let room = Room { needed: 100, max_memory: 159, max_frame_bytes: 1000, windows: 2, window_bytes: 10, ..Room::default() };
        assert_eq!(room.admit(0, 0, 7).unwrap(), 150);
        assert!(room.admit(0, 0, 8).unwrap_err().to_string().contains("memory bound"));
    }

    #[test]
    fn a_state_saved_before_run_lengths_were_recorded_resumes_but_cannot_be_extended() {
        let mut store = Kept { every: 15, stop: 2, ..Kept::default() };
        assert!(solve(&shear(40, None), &mut store).is_err(), "interrupted");
        // FCRST7 is the same state without the time step and the one schedule segment.
        let mut legacy = b"FCRST7\0\0".to_vec();
        legacy.extend_from_slice(&store.bytes[40..]);
        store.bytes.clone_from(&legacy);
        store.resume = true;
        store.stop = 0;
        assert_eq!(solve(&shear(40, None), &mut store).unwrap(), whole(&shear(40, None)));
        store.bytes = legacy;
        store.extend = true;
        assert!(solve(&shear(80, None), &mut store).unwrap_err().to_string().contains("FCRST7"));
    }
}
