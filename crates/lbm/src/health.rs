//! Health samples of a run: how far the flow is from the limits the scheme holds in, read every so many steps, with
//! limits that warn or stop. Nothing is sampled unless asked for, and sampling only reads: a run that is not stopped
//! gives the same bits.
//!
//! Each sample takes, over the fluid cells, the largest local Mach number √3·|u| and the largest density departure
//! |ρ − 1| (lattice units), with their cells, and in a closed box the drift of the total mass from the start.
//!
//! **Growth.** A linear instability of the scheme grows as exp(σ t) on top of the flow (J. D. Sterling and S. Chen,
//! *Stability analysis of lattice Boltzmann methods*, J. Comput. Phys. 123:196–206, 1996). The largest Mach number is
//! then M(t) = a + b exp(σ t) with a, b, σ > 0, whose logarithm rises and is convex: its slope never falls. A start-up
//! following a power of time, or a growth that settles, has a slope that falls. So the rule fits ln M over the last
//! samples by least squares, over the older and the newer half, and calls the growth sustained when every sample is
//! above the one before and the newer slope is at least the older one. It then carries the newer slope on to the step
//! where M reaches its limit, and stops when that step is within the horizon.
//!
//! A physical instability (vortex shedding setting in) also starts exponentially, then settles. The horizon tells the
//! two apart: by default it is the span of the samples fitted, so the line is never carried further ahead than it was
//! measured.

use crate::backend::Backend;
use crate::checkpoint::{Archive, boolean, count, f64, fixed, resize, u64};
use crate::setup::{MAX_LATTICE_SPEED, Setup};
use crate::{Error, Result};

/// Most samples a run may take: as many as its histories.
pub const MAX_SAMPLES: u64 = crate::solve::MAX_HISTORY;
/// Samples a run takes when the caller names no interval. A sample reads every cell once, less work than a time step, so
/// they cost under 1 % of a run of 10,000 steps.
pub const DEFAULT_SAMPLES: u64 = 100;
/// Samples the growth rule fits when the caller names no number: the fewest, in two equal halves, that a flow only
/// fluctuating about a constant does not set in rising order by chance. n independent values rise throughout once in n!
/// (every order is as likely), so in [`DEFAULT_SAMPLES`] samples 8 do it in 0.2 % of runs, and 6 in 13 %.
pub const DEFAULT_WINDOW: usize = 8;
/// Fewest samples it may fit: a slope over each half.
pub const MIN_WINDOW: usize = 4;
/// Most samples it may fit. It fits them again at every sample, so a run of [`MAX_SAMPLES`] adds up at most 10⁷ terms.
pub const MAX_WINDOW: usize = 1000;

/// The local Mach number the time loop itself stops at ([`MAX_LATTICE_SPEED`]).
pub fn hard_mach() -> f64 {
    MAX_LATTICE_SPEED * 3f64.sqrt()
}

/// What to do when a quantity passes a value.
#[derive(Debug, Clone, Copy, Default, PartialEq, serde::Serialize)]
pub struct Limit {
    pub warn: Option<f64>,
    pub stop: Option<f64>,
}

/// The growth rule on the largest local Mach number (module docs).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct Growth {
    /// Samples fitted.
    pub window: usize,
    /// How many steps ahead the Mach number may reach its limit before the run stops; the span of the samples fitted
    /// when `None`.
    pub horizon: Option<u64>,
}

/// What to sample and when to act.
#[derive(Debug, Clone, Copy, Default, PartialEq, serde::Serialize)]
pub struct Health {
    /// Steps between samples; [`DEFAULT_SAMPLES`] in the run when `None`.
    pub every: Option<u64>,
    pub mach: Limit,
    pub density: Limit,
    /// The change of the total mass over the mass at the start; only in a box nothing flows into or out of.
    pub mass: Limit,
    pub growth: Option<Growth>,
}

/// A sampled quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Quantity {
    Mach,
    Density,
    Mass,
}

impl Quantity {
    pub const ALL: [Quantity; 3] = [Quantity::Mach, Quantity::Density, Quantity::Mass];

    pub fn id(self) -> &'static str {
        match self {
            Quantity::Mach => "mach",
            Quantity::Density => "density",
            Quantity::Mass => "mass",
        }
    }

    fn label(self) -> &'static str {
        match self {
            Quantity::Mach => "the largest local Mach number",
            Quantity::Density => "the largest density departure",
            Quantity::Mass => "the drift of the total mass",
        }
    }
}

/// A value, where and when it was sampled. The mass belongs to no cell.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Extreme {
    pub value: f64,
    pub cell: Option<usize>,
    pub step: u64,
}

/// One quantity over the run.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Track {
    pub limit: Limit,
    pub largest: Option<Extreme>,
    /// The first sample past the warn limit, and how many were.
    pub first_warned: Option<u64>,
    pub warned: u64,
}

/// Why the run was stopped.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stop {
    pub quantity: Quantity,
    pub at: Extreme,
    pub limit: f64,
    /// For the growth rule: the rate per step, and the step the limit would be reached at.
    pub growth: Option<(f64, u64)>,
}

impl Stop {
    pub fn message(&self) -> String {
        let (what, value, step) = (self.quantity.label(), self.at.value, self.at.step);
        match self.growth {
            Some((rate, crossing)) => format!(
                "{what}, {value:.4} at step {step}, grows exponentially ({rate:.2e} per step) and would reach {:.4} at step {crossing}",
                self.limit
            ),
            None => format!("{what} is {value:.4e} at step {step}, past its stop limit {:e}", self.limit),
        }
    }
}

/// What the samples of a run found.
#[derive(Debug, Clone, PartialEq)]
pub struct Report {
    pub every: u64,
    pub samples: u64,
    /// In the order of [`Quantity::ALL`].
    pub tracks: [Track; 3],
    pub stop: Option<Stop>,
}

impl Report {
    /// A warning for every quantity that passed its warn limit.
    pub fn warnings(&self) -> Vec<String> {
        Quantity::ALL
            .iter()
            .zip(&self.tracks)
            .filter_map(|(q, t)| {
                let (first, limit) = (t.first_warned?, t.limit.warn?);
                Some(format!("health: {} passed {limit:e} at step {first}, and in {} of {} samples", q.label(), t.warned, self.samples))
            })
            .collect()
    }
}

/// The samples of a run under way.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Watch {
    growth: Option<Growth>,
    report: Report,
    /// The total mass at the start, in a closed box.
    start_mass: Option<f64>,
    /// The last samples of the largest Mach number, for the growth rule: at most its window.
    recent: Vec<(u64, f64)>,
}

impl Watch {
    /// The samples `health` asks for on `setup`, its numbers checked, on the flow before its first step.
    pub fn new(health: &Health, setup: &Setup, flow: &mut dyn Backend) -> Result<Watch> {
        let steps = setup.steps;
        let every = health.every.unwrap_or_else(|| steps.div_ceil(DEFAULT_SAMPLES).max(1));
        if every == 0 || every > steps {
            return Err(Error::Invalid(format!("health samples need an interval of 1 to {steps} steps (the run's length), not {every}")));
        }
        if steps / every > MAX_SAMPLES {
            return Err(Error::Limit(format!(
                "a health sample every {every} steps makes more than {MAX_SAMPLES}: take one every {}",
                steps.div_ceil(MAX_SAMPLES)
            )));
        }
        for (q, l) in Quantity::ALL.iter().zip([health.mach, health.density, health.mass]) {
            if [l.warn, l.stop].into_iter().flatten().any(|v| !(v.is_finite() && v > 0.0)) {
                return Err(Error::Invalid(format!("a health limit on {} must be a positive number", q.label())));
            }
            if l.warn.zip(l.stop).is_some_and(|(warn, stop)| warn >= stop) {
                return Err(Error::Invalid(format!("the warn limit on {} must be below its stop limit", q.label())));
            }
        }
        if health.mach.stop.is_some_and(|v| v >= hard_mach()) {
            return Err(Error::Invalid(format!("the run already stops at a local Mach number of {:.4}: give a stop limit below it", hard_mach())));
        }
        if let Some(g) = health.growth {
            if !(MIN_WINDOW..=MAX_WINDOW).contains(&g.window) {
                return Err(Error::Invalid(format!("the growth rule fits {MIN_WINDOW} to {MAX_WINDOW} samples, not {}", g.window)));
            }
            if g.window as u64 > steps / every {
                return Err(Error::Invalid(format!(
                    "the growth rule fits {} samples and the run takes only {}: sample more often",
                    g.window,
                    steps / every
                )));
            }
            if g.horizon == Some(0) {
                return Err(Error::Invalid("the growth rule's horizon must be at least one step".into()));
            }
        }
        let open = fieldcraft_model::BoxFace::ALL.iter().any(|f| crate::memory::is_open(setup.domain.faces.get(*f)));
        let closed = !open && setup.surface.is_none();
        if !closed && health.mass != Limit::default() {
            return Err(Error::Invalid(
                "a health limit on the mass needs a box without inlets, outlets or a free surface: elsewhere the mass changes with the flow".into(),
            ));
        }
        let track = |limit| Track { limit, ..Track::default() };
        Ok(Watch {
            growth: health.growth,
            report: Report { every, samples: 0, tracks: [track(health.mach), track(health.density), track(health.mass)], stop: None },
            start_mass: if closed { Some(flow.mass()?).filter(|m| m.is_finite() && *m > 0.0) } else { None },
            recent: Vec::new(),
        })
    }

    pub fn report(self) -> Report {
        self.report
    }

    pub fn warnings(&self) -> Vec<String> {
        self.report.warnings()
    }

    /// The first sample after step `k`.
    pub fn next(&self, k: u64) -> u64 {
        (k / self.report.every + 1).saturating_mul(self.report.every)
    }

    pub fn samples_at(&self, k: u64) -> bool {
        k.is_multiple_of(self.report.every)
    }

    /// Sample the flow after step `k`; the reason to stop, when there is one.
    pub fn sample(&mut self, flow: &mut dyn Backend, k: u64) -> Result<Option<Stop>> {
        let fields = flow.fields()?;
        let mut mach = Extreme { step: k, ..Extreme::default() };
        let mut density = mach;
        for (cell, (rho, u)) in fields.density.iter().zip(&fields.velocity).enumerate() {
            if !flow.is_fluid(cell) || fields.fill.get(cell).is_some_and(|f| *f <= 0.0) {
                continue;
            }
            // The first of equal cells. A value that is not a number is for the time loop's own guard.
            let m = (3.0 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2])).sqrt();
            if m.is_finite() && (mach.cell.is_none() || m > mach.value) {
                (mach.value, mach.cell) = (m, Some(cell));
            }
            let d = (rho - 1.0).abs();
            if d.is_finite() && (density.cell.is_none() || d > density.value) {
                (density.value, density.cell) = (d, Some(cell));
            }
        }
        let mass = match self.start_mass {
            Some(start) => Some(Extreme { value: (flow.mass()? - start).abs() / start, cell: None, step: k }).filter(|e| e.value.is_finite()),
            None => None,
        };
        self.report.samples += 1;
        let mut stop = None;
        let now = [mach.cell.map(|_| mach), density.cell.map(|_| density), mass];
        for ((quantity, track), at) in Quantity::ALL.into_iter().zip(&mut self.report.tracks).zip(now) {
            let Some(at) = at else { continue };
            if track.largest.is_none_or(|l| at.value > l.value) {
                track.largest = Some(at);
            }
            if track.limit.warn.is_some_and(|w| at.value > w) {
                track.first_warned.get_or_insert(k);
                track.warned += 1;
            }
            if let Some(limit) = track.limit.stop.filter(|s| at.value > *s && stop.is_none()) {
                stop = Some(Stop { quantity, at, limit, growth: None });
            }
        }
        if let Some(g) = self.growth {
            if self.recent.len() >= g.window {
                self.recent.remove(0);
            }
            self.recent.push((k, mach.value));
            let limit = self.report.tracks[0].limit.stop.unwrap_or_else(hard_mach);
            if stop.is_none()
                && self.recent.len() == g.window
                && let Some((rate, crossing)) = sustained_growth(&self.recent, limit, g.horizon)
            {
                stop = Some(Stop { quantity: Quantity::Mach, at: mach, limit, growth: Some((rate, crossing)) });
            }
        }
        self.report.stop = stop;
        Ok(stop)
    }

    /// Save or restore what the samples so far found (`crate::checkpoint`). The limits are the caller's: a run resumes with
    /// those it was started with.
    pub fn archive(&mut self, a: &mut dyn Archive, k: u64) -> Result<()> {
        fixed(a, self.report.every)?;
        u64(a, &mut self.report.samples)?;
        if self.report.samples != k / self.report.every {
            return Err(Error::Invalid("checkpoint health sample count differs from its step".into()));
        }
        let step = |a: &mut dyn Archive, v: &mut u64| {
            u64(a, v)?;
            if *v > k { Err(Error::Invalid("checkpoint health sample is beyond its step".into())) } else { Ok(()) }
        };
        for t in &mut self.report.tracks {
            let mut present = t.largest.is_some();
            boolean(a, &mut present)?;
            if present {
                let mut e = t.largest.unwrap_or_default();
                f64(a, &mut e.value)?;
                step(a, &mut e.step)?;
                let mut has_cell = e.cell.is_some();
                boolean(a, &mut has_cell)?;
                let mut cell = e.cell.unwrap_or(0) as u64;
                u64(a, &mut cell)?;
                e.cell = if has_cell { usize::try_from(cell).ok() } else { None };
                t.largest = Some(e);
            } else {
                t.largest = None;
            }
            let mut warned = t.first_warned.is_some();
            boolean(a, &mut warned)?;
            let mut first = t.first_warned.unwrap_or(0);
            step(a, &mut first)?;
            t.first_warned = warned.then_some(first);
            u64(a, &mut t.warned)?;
        }
        let mut closed = self.start_mass.is_some();
        boolean(a, &mut closed)?;
        let mut mass = self.start_mass.unwrap_or(0.0);
        f64(a, &mut mass)?;
        self.start_mass = closed.then_some(mass).filter(|m| *m > 0.0);
        let len = count(a, self.recent.len(), self.growth.map_or(0, |g| g.window))?;
        if a.loading() {
            resize(&mut self.recent, len)?;
        }
        for (at, mach) in &mut self.recent {
            step(a, at)?;
            f64(a, mach)?;
        }
        Ok(())
    }
}

/// The slope of the least-squares line through `samples`' (step, ln value), steps from the first one's.
fn log_slope(samples: &[(u64, f64)]) -> f64 {
    let first = samples.first().map_or(0, |s| s.0);
    let points = || samples.iter().map(|(k, v)| (k.saturating_sub(first) as f64, libm::log(*v)));
    let n = samples.len().max(1) as f64;
    let (x0, y0) = points().fold((0.0, 0.0), |(x, y), p| (x + p.0 / n, y + p.1 / n));
    let (xy, xx) = points().fold((0.0, 0.0), |(xy, xx), (x, y)| (xy + (x - x0) * (y - y0), xx + (x - x0) * (x - x0)));
    xy / xx
}

/// Whether `samples` (step, value) grow as an exponential on a base does (module docs), and would reach `limit` within
/// `horizon` steps of the last one (the span of the samples when `None`): the newer rate and the step of the crossing.
fn sustained_growth(samples: &[(u64, f64)], limit: f64, horizon: Option<u64>) -> Option<(f64, u64)> {
    let (&(first, start), &(last, value)) = (samples.first()?, samples.last()?);
    if start <= 0.0 || samples.windows(2).any(|w| matches!(w, [a, b] if a.1 >= b.1)) {
        return None;
    }
    let half = samples.len() / 2;
    let older = log_slope(samples.get(..half)?);
    let newer = log_slope(samples.get(samples.len() - half..)?);
    // Not a number (a half of one sample) is no growth.
    if !(older > 0.0 && newer >= older) {
        return None;
    }
    let ahead = (libm::log(limit / value) / newer).max(0.0);
    let horizon = horizon.unwrap_or_else(|| last.saturating_sub(first));
    (ahead <= horizon as f64).then(|| (newer, last.saturating_add(ahead.ceil() as u64)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first stop the rule makes over a series sampled every 10 steps, with its window of 8.
    fn first_stop(value: impl Fn(f64) -> f64, samples: u64, horizon: Option<u64>) -> Option<(u64, u64)> {
        let all: Vec<(u64, f64)> = (0..samples).map(|i| (10 * i, value(10.0 * i as f64))).collect();
        all.windows(DEFAULT_WINDOW).find_map(|w| sustained_growth(w, hard_mach(), horizon).map(|(_, at)| (w[DEFAULT_WINDOW - 1].0, at)))
    }

    #[test]
    fn a_growing_mode_on_a_base_flow_is_stopped_before_it_reaches_the_limit() {
        for (base, seed, rate) in [(0.1, 1e-6, 0.02), (0.25, 1e-4, 0.03), (0.01, 1e-9, 0.01)] {
            let reaches = libm::log((hard_mach() - base) / seed) / rate;
            let (step, at) = first_stop(|t| base + seed * libm::exp(rate * t), 4000, None).unwrap();
            assert!((step as f64) < reaches && at > step, "{base} {seed} {rate}: {step} {at} {reaches}");
            // A longer horizon stops sooner.
            let (sooner, _) = first_stop(|t| base + seed * libm::exp(rate * t), 4000, Some(300)).unwrap();
            assert!(sooner < step, "{sooner} {step}");
        }
    }

    #[test]
    fn start_ups_steady_flows_and_growth_that_settles_go_on() {
        let settles = |base: f64, size: f64, rate: f64| move |t: f64| base + size / (1.0 + 1e8 * libm::exp(-2.0 * rate * t)).sqrt();
        for (rate, base, size) in [(0.001, 0.08, 0.05), (0.01, 0.08, 0.05), (0.03, 0.1, 0.15)] {
            assert_eq!(first_stop(settles(base, size, rate), 2000, None), None, "{rate} {base} {size}");
        }
        for power in [0.5, 1.0, 2.0] {
            let end = 2000.0f64;
            assert_eq!(first_stop(|t| 0.8 * ((t + 10.0) / end).powf(power), 190, Some(10_000)), None, "{power}");
        }
        assert_eq!(first_stop(|_| 0.1, 100, Some(10_000)), None);
        assert_eq!(first_stop(|t| 0.1 + 0.01 * libm::sin(t), 100, Some(100)), None);
        assert_eq!(first_stop(|_| 0.0, 100, None), None);
    }
}
