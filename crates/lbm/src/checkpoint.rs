//! CPU restart state, streamed without cloning population or output arrays.
//!
//! The host owns file confinement, atomic replacement and the identity of the original
//! model/settings. The solver owns this versioned binary state and its shape checks. Numbers
//! retain their IEEE bits; signed populations are valid and are never required to be positive.

use std::io::{Read, Write};

use crate::{Error, Result};

/// An explicit checkpoint destination. A host must validate identity before invoking `restore`
/// and publish a save atomically only after `write` succeeds. No filesystem is used by LBM.
pub trait Store {
    fn every(&self) -> u64;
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

/// Counts what would be written.
#[derive(Default)]
pub(crate) struct Counter {
    pub bytes: u64,
}
impl Archive for Counter {
    fn loading(&self) -> bool {
        false
    }
    fn bytes(&mut self, value: &mut [u8]) -> Result<()> {
        self.bytes = self.bytes.saturating_add(value.len() as u64);
        Ok(())
    }
}

/// The bytes [`RunState::archive`] writes at the setup's last step, for a run no steady rule stopped: known before the
/// run, so the disk can be checked first. A change to the layout there changes this too (`tests/checkpoint.rs` compares
/// the two). `measured`: whether the flow has liquid whose validity is recorded.
pub(crate) fn final_state_bytes(setup: &crate::Setup, flow: &dyn crate::Backend, monitor: Option<&crate::steady::Monitor>, measured: bool) -> u64 {
    const WORD: u64 = 8;
    let array = |len: u64, bytes: u64| WORD.saturating_add(len.saturating_mul(bytes));
    let (total, cells) = (setup.steps, setup.grid.len() as u64);
    let frames = u64::from(setup.frames).min(total).max(1);
    let every = total.div_ceil(crate::solve::MAX_HISTORY).max(1);
    let samples = total.div_ceil(every);
    let groups = flow.groups().len() as u64;
    let solids = setup.thermal.as_ref().map_or(&[][..], |t| t.solids.as_slice());
    let radiated = if solids.iter().any(|s| s.radiation.is_some()) { solids.len() as u64 } else { 0 };
    let heats = if setup.thermal.is_some() { groups } else { 0 };
    // The step, the time, the four fields and the mass.
    let frame = 3 * WORD
        + array(cells, 12)
        + array(cells, 4)
        + array(if setup.thermal.is_some() { cells } else { 0 }, 4)
        + array(if setup.surface.is_some() { cells } else { 0 }, 4);
    let zones: u64 = setup.zones.iter().map(|z| 2 * array(samples, 8) + array(if z.is_fan() || z.is_actuator_disk() { samples } else { 0 }, 8)).sum();
    let surface = if setup.surface.is_some() { 2 * array(samples, 24) + array(samples, 8) } else { 0 };
    let sample = monitor.map(|m| m.setup.sample);
    // The layout tag, the step, the last event, the frame cursor and whether the run finished.
    (4 * WORD + 1)
        .saturating_add(array(frames + 1, frame))
        .saturating_add(array(samples, 8))
        .saturating_add(array(groups, array(samples, 24)))
        .saturating_add(array(heats + radiated, array(samples, 8)))
        .saturating_add(WORD + zones)
        .saturating_add(WORD + surface)
        .saturating_add(WORD + monitor.map_or(0, |m| m.final_bytes(setup)))
        .saturating_add(array(if measured { crate::validity::Sampler::planned(total, frames, sample, false) } else { 0 }, 6 * WORD + 1))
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

/// The time-loop state is borrowed: saving it never copies the saved frames or histories.
pub(crate) struct RunState<'a> {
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
    /// The health samples, when the run takes them (nothing is written without, so such a run writes what it always wrote).
    pub watch: Option<&'a mut crate::health::Watch>,
}

impl RunState<'_> {
    pub fn archive(&mut self, a: &mut dyn Archive, setup: &crate::Setup) -> Result<()> {
        fixed(a, u64::from_le_bytes(*b"FCRST8\0\0"))?; // The layout tag: a change to the saved state changes it.
        u64(a, self.k)?;
        if *self.k == 0 || *self.k > setup.steps {
            return Err(Error::Invalid("checkpoint step is outside this run".into()));
        }
        u64(a, self.last_event)?;
        if *self.last_event > *self.k {
            return Err(Error::Invalid("checkpoint reporting event is beyond its saved step".into()));
        }
        u64(a, self.next_frame)?;
        boolean(a, self.finished)?;
        let total = setup.steps;
        let planned = u64::from(setup.frames).min(total).max(1);
        let frame_step = |j: u64| (j * total + planned / 2) / planned;
        let scheduled = (1..=planned).take_while(|j| frame_step(*j) <= *self.k).count();
        if *self.next_frame != scheduled as u64 + 1 {
            return Err(Error::Invalid("checkpoint frame cursor differs from its step".into()));
        }
        let final_extra = *self.finished && *self.k != frame_step(scheduled as u64);
        let expected_frames = 1 + scheduled + usize::from(final_extra);
        fixed(a, expected_frames as u64)?;
        if a.loading() {
            self.frames.clear();
        }
        resize(self.frames, expected_frames)?;
        for (i, f) in self.frames.iter_mut().enumerate() {
            let step = if final_extra && i + 1 == expected_frames { *self.k } else { frame_step(i as u64) };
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
        let every = total.div_ceil(crate::solve::MAX_HISTORY).max(1);
        // One more where the run ends between two that were due: at its last step or a steady rule's stop.
        let ended = *self.k == total || *self.finished;
        let samples = (*self.k / every + u64::from(ended && !self.k.is_multiple_of(every))) as usize;
        doubles(a, self.times, samples)?;
        for (i, time) in self.times.iter().enumerate() {
            let step = (((i as u64) + 1) * every).min(*self.k);
            if time.to_bits() != (step as f64 * setup.time_step).to_bits() {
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
            m.checkpoint(a, setup, *self.k, *self.finished)?;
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
        if let Some(w) = self.watch.as_mut() {
            w.archive(a, *self.k)?;
        }
        Ok(())
    }
}
