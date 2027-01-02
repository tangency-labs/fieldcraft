//! Heat budgets over a window of saved frames: a fluid step's energy balance, and what a heat exchanger's two streams
//! exchange.
//!
//! **The window** holds the saved frames between two times. A quantity `q` known at their times is averaged by the
//! trapezoidal rule, `q̄ = (1/T) Σ ½ (q_i + q_{i+1}) (t_{i+1} − t_i)`; a wall's recorded power is averaged the same way over
//! its own, finer, history. A mixed temperature is that of all the mass that passed: `Σ ṁ T / Σ ṁ` over the window.
//!
//! **The energy balance** is the first law for the fluid at constant c_p and no work (Incropera, DeWitt, Bergman &
//! Lavine, *Fundamentals of Heat and Mass Transfer*, 6th ed. 2007, §1.3, eq. 1.11c),
//!
//! `dE/dt = Σ_in ṁ c_p (T − T_ref) − Σ_out ṁ c_p (T − T_ref) − Σ_walls Q`, `E = Σ_cells ρ c_p ΔV (T − T_ref)`,
//!
//! with `Q` the heat a wall takes from the fluid, conducting solids' faces included. `T_ref` is one temperature over the
//! window, the mixed one of what enters, so it cancels wherever mass is conserved. What the terms leave over is the
//! residual. It holds what they do not measure: conduction through the open faces, transport between the saved
//! frames, the fluid cut off at curved walls and the lattice's weak compressibility.
//!
//! **The exchanger** (same book, §§11.3–11.4): with `C = ṁ c_p`, `C_min` the smaller, the effectiveness is the heat
//! exchanged over the most that could be, `ε = C_min |ΔT|_min / (C_min (T_h,i − T_c,i))`, the temperature change of the
//! stream with `C_min` over the inlets' difference. The log-mean temperature difference is
//! `(ΔT_1 − ΔT_2) / ln(ΔT_1 / ΔT_2)` with the two ends' differences, and `NTU = U A / C_min = |ΔT|_min / ΔT_lm`.

use crate::ports::{Port, Stream, interpolate};
use crate::{Error, FluidResult, Frame, Result};
use fieldcraft_model::BoxFace;

/// The saved frames averaged over, each with its share of the window (the shares add to 1).
#[derive(Debug, Clone, PartialEq)]
pub struct Window {
    pub from: f64,
    pub to: f64,
    pub frames: Vec<(usize, f64)>,
}

/// One direction through an open face, averaged over a window.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct StreamMean {
    pub volume_flow: f64,
    pub mass_flow: Option<f64>,
    /// The mixed temperature of what passed (kelvin); None without flow.
    pub temperature: Option<f64>,
}

/// An open face's streams averaged over a window.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PortMean {
    pub face: BoxFace,
    pub inflow: StreamMean,
    pub outflow: StreamMean,
}

/// A fluid step's heat budget over a window; powers in watts.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyBalance {
    pub window: Window,
    /// The temperature advected heat is measured from (kelvin).
    pub reference: f64,
    /// Per open face: the heat carried in and out, above the reference.
    pub ports: Vec<(PortMean, f64, f64)>,
    /// Per recorded wall, in the result's order: the heat it takes from the fluid.
    pub walls: Vec<f64>,
    /// The rate at which the fluid's heat grows; None for a window of one frame, which cannot tell.
    pub storage: Option<f64>,
    /// In minus out, walls and storage.
    pub residual: f64,
    /// The residual over the larger of all the heat given to the fluid and all it gave up; None when no heat moves.
    pub fraction: Option<f64>,
}

/// `values` at `times` averaged from `from` to `to`, linear between the samples; None beyond them.
fn mean_over(times: &[f64], values: &[f64], from: f64, to: f64) -> Option<f64> {
    let (first, last) = (interpolate(times, values, from)?, interpolate(times, values, to)?);
    if to <= from {
        return Some(first);
    }
    let inside = times.iter().zip(values).filter(|(t, _)| **t > from && **t < to).map(|(t, v)| (*t, *v));
    let (mut at, mut sum) = ((from, first), 0.0);
    for next in inside.chain([(to, last)]) {
        sum += 0.5 * (at.1 + next.1) * (next.0 - at.0);
        at = next;
    }
    Some(sum / (to - from)).filter(|v| v.is_finite())
}

fn stream_mean(streams: impl Iterator<Item = (f64, Stream)>) -> StreamMean {
    let mut out = StreamMean { mass_flow: Some(0.0), ..StreamMean::default() };
    let (mut weight, mut sum) = (0.0, 0.0);
    for (share, s) in streams {
        out.volume_flow += share * s.volume_flow;
        out.mass_flow = out.mass_flow.zip(s.mass_flow).map(|(a, b)| a + share * b);
        if let Some(t) = s.temperature {
            weight += share * s.weight;
            sum += share * s.weight * t;
        }
    }
    out.temperature = (weight > 0.0).then(|| sum / weight);
    out
}

impl FluidResult {
    /// The saved frames from `from` to `to` (seconds). Without either, the last two frames the wall histories reach, which
    /// say how the end of the run still changes (or the last one); without one of them, from the first or to the last
    /// frame.
    pub fn window(&self, from: Option<f64>, to: Option<f64>) -> Result<Window> {
        let times: Vec<f64> = self.frames.iter().map(|f| f.time).collect();
        let (Some(first), Some(last)) = (times.first().copied(), times.last().copied()) else {
            return Err(Error::Invalid("the result has no saved frames".into()));
        };
        if times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|w| w[0] >= w[1]) {
            return Err(Error::Invalid("the saved frames are not in the order of their times".into()));
        }
        let (from, to) = match (from, to) {
            (None, None) => {
                let recorded = self.history_times.first().copied().unwrap_or(first);
                (times.iter().rev().nth(1).copied().filter(|t| *t >= recorded).unwrap_or(last), last)
            }
            (a, b) => (a.unwrap_or(first), b.unwrap_or(last)),
        };
        let inside: Vec<(usize, f64)> = times.iter().copied().enumerate().filter(|(_, t)| *t >= from && *t <= to).collect();
        let (Some(&(_, start)), Some(&(_, end))) = (inside.first(), inside.last()) else {
            return Err(Error::Invalid(format!("no saved frame lies between {from} s and {to} s; the frames run from {first} s to {last} s")));
        };
        let share = |i: usize| {
            if end <= start {
                return 1.0;
            }
            let at = |k: usize| inside.get(k).map(|(_, t)| *t);
            let (before, after) = (i.checked_sub(1).and_then(at).unwrap_or(start), at(i + 1).unwrap_or(end));
            0.5 * (after - before) / (end - start)
        };
        Ok(Window { from: start, to: end, frames: inside.iter().enumerate().map(|(i, (k, _))| (*k, share(i))).collect() })
    }

    /// The open faces' streams averaged over `window`.
    pub fn mean_ports(&self, window: &Window) -> Result<Vec<PortMean>> {
        let frames = window.frames.iter().map(|(k, share)| Ok((*share, self.ports(*k)?))).collect::<Result<Vec<(f64, Vec<Port>)>>>()?;
        let faces: Vec<BoxFace> = frames.first().map(|(_, p)| p.iter().map(|p| p.face).collect()).unwrap_or_default();
        Ok(faces
            .into_iter()
            .enumerate()
            .map(|(i, face)| {
                let of = |pick: fn(&Port) -> Stream| stream_mean(frames.iter().filter_map(|(share, p)| Some((*share, pick(p.get(i)?)))));
                PortMean { face, inflow: of(|p| p.inflow), outflow: of(|p| p.outflow) }
            })
            .collect())
    }

    /// The fluid's heat in `frame` above `reference` (kelvin), joules.
    fn heat_content(&self, frame: &Frame, density: f64, specific_heat: f64, reference: f64) -> Result<f64> {
        if frame.temperature.len() != self.solid.len() || !(frame.density.is_empty() || frame.density.len() == self.solid.len()) {
            return Err(Error::Invalid("the energy balance needs complete saved temperatures".into()));
        }
        let shift = self.temperature_reference - reference;
        let sum: f64 = (0..self.solid.len())
            .filter(|c| self.solid.get(*c) == Some(&false))
            .map(|c| {
                let t = frame.temperature.get(c).copied().map_or(f64::NAN, f64::from);
                frame.density.get(c).copied().map_or(density, f64::from) * (t + shift)
            })
            .sum();
        Ok(sum * specific_heat * fieldcraft_model::powi(self.grid.spacing, 3))
    }

    /// The fluid's heat budget over `window`.
    pub fn energy_balance(&self, window: &Window) -> Result<EnergyBalance> {
        let properties = self.port_properties.and_then(|p| Some((p.density, p.specific_heat?)));
        let Some((density, specific_heat)) = properties.filter(|_| !self.heat.is_empty()) else {
            return Err(Error::Invalid("the energy balance needs a flow solved with heat, its wall heat and its specific heat".into()));
        };
        if self.surface.is_some() {
            return Err(Error::Invalid("the energy balance of a free-surface flow is not supported yet".into()));
        }
        let ports = self.mean_ports(window)?;
        let entering = ports.iter().filter_map(|p| Some((p.inflow.mass_flow?, p.inflow.temperature?)));
        let (mass, sum) = entering.fold((0.0, 0.0), |(m, s), (mass, t)| (m + mass, s + mass * t));
        let reference = if mass > 0.0 { sum / mass } else { self.temperature_reference };
        let carried = |s: &StreamMean| s.mass_flow.zip(s.temperature).map_or(0.0, |(m, t)| m * specific_heat * (t - reference));
        let ports: Vec<(PortMean, f64, f64)> = ports.into_iter().map(|p| (p, carried(&p.inflow), carried(&p.outflow))).collect();
        let walls = self
            .heat
            .iter()
            .map(|w| {
                mean_over(&self.history_times, &w.power, window.from, window.to).ok_or_else(|| {
                    let (first, last) = (self.history_times.first().copied(), self.history_times.last().copied());
                    Error::Invalid(match (first, last) {
                        (Some(first), _) if window.from < first => {
                            format!("the window starts at {} s, before the wall heat is recorded: start it at {first} s or later", window.from)
                        }
                        (_, Some(last)) if window.to > last => {
                            format!("the window ends at {} s, after the last record of the wall heat: end it at {last} s or earlier", window.to)
                        }
                        _ => "the wall heat's records are missing or not finite in the window".into(),
                    })
                })
            })
            .collect::<Result<Vec<f64>>>()?;
        let ends = window.frames.first().zip(window.frames.last()).filter(|_| window.to > window.from);
        let storage = match ends.and_then(|(a, b)| self.frames.get(a.0).zip(self.frames.get(b.0))) {
            Some((a, b)) => {
                let content = |f: &Frame| self.heat_content(f, density, specific_heat, reference);
                Some((content(b)? - content(a)?) / (window.to - window.from))
            }
            None => None,
        };
        let terms = ports.iter().flat_map(|(_, i, o)| [*i, -o]).chain(walls.iter().map(|q| -q)).chain(storage.map(|s| -s));
        let (gained, lost) = terms.fold((0.0, 0.0), |(g, l), t| if t > 0.0 { (g + t, l) } else { (g, l - t) });
        let (residual, scale) = (gained - lost, f64::max(gained, lost));
        if !residual.is_finite() {
            return Err(Error::Invalid("the saved fields give an energy balance that is not finite".into()));
        }
        Ok(EnergyBalance { window: window.clone(), reference, ports, walls, storage, residual, fraction: (scale > 0.0).then(|| residual / scale) })
    }
}

/// One side of an exchanger: its temperatures (kelvin) and its heat capacity rate `ṁ c_p` (W/K), or None for a side
/// held at one temperature (a condensing or boiling fluid, a surface): its capacity rate has no limit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Side {
    pub inlet: f64,
    pub outlet: f64,
    pub capacity_rate: Option<f64>,
}

/// How the streams run past each other: which ends' temperatures face each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Arrangement {
    Counterflow,
    Parallel,
}

/// What an exchanger's streams exchange.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Exchanger {
    /// The heat the hot stream gives and the cold one takes (W); None for a side held at one temperature.
    pub hot_duty: Option<f64>,
    pub cold_duty: Option<f64>,
    /// `C_min / C_max`; 0 against a held side.
    pub capacity_ratio: f64,
    pub effectiveness: f64,
    /// None where the streams' temperatures cross or meet: a log mean needs both ends' differences above zero.
    pub log_mean_difference: Option<f64>,
    /// Transfer units `U A / C_min`, from the log-mean difference.
    pub transfer_units: Option<f64>,
}

/// `(a − b) / ln(a / b)`; None unless both are above zero.
fn log_mean(a: f64, b: f64) -> Option<f64> {
    if !(a > 0.0 && b > 0.0) {
        return None;
    }
    // x / ln(1 + x) tends to 1: equal ends give their own difference.
    let x = (a - b) / b;
    let mean = if x == 0.0 {
        b
    } else if x > -0.5 {
        b * x / libm::log1p(x)
    } else {
        // Far apart, x rounds toward −1; the logarithms themselves are then as good.
        (a - b) / (libm::log(a) - libm::log(b))
    };
    (mean > 0.0 && mean.is_finite()).then_some(mean)
}

/// The exchange between `hot` and `cold`. Refused: a hot inlet that is not warmer than the cold one, both sides held,
/// or a side without flow.
pub fn exchanger(hot: Side, cold: Side, arrangement: Arrangement) -> Result<Exchanger> {
    let values = [hot.inlet, hot.outlet, cold.inlet, cold.outlet];
    if values.iter().any(|t| !t.is_finite()) || [hot, cold].iter().any(|s| s.capacity_rate.is_some_and(|c| !(c > 0.0 && c.is_finite()))) {
        return Err(Error::Invalid("an exchanger's streams need a flow and finite temperatures".into()));
    }
    let across = hot.inlet - cold.inlet;
    if !(across > 0.0) {
        return Err(Error::Invalid(format!("the hot inlet ({} K) must be warmer than the cold one ({} K)", hot.inlet, cold.inlet)));
    }
    let (cooled, heated) = (hot.inlet - hot.outlet, cold.outlet - cold.inlet);
    let (change, capacity_ratio) = match (hot.capacity_rate, cold.capacity_rate) {
        (None, None) => return Err(Error::Invalid("one side at least must be a stream: both are held at a temperature".into())),
        (Some(_), None) => (cooled, 0.0),
        (None, Some(_)) => (heated, 0.0),
        (Some(h), Some(c)) if h <= c => (cooled, h / c),
        (Some(h), Some(c)) => (heated, c / h),
    };
    let (one, other) = match arrangement {
        Arrangement::Counterflow => (hot.inlet - cold.outlet, hot.outlet - cold.inlet),
        Arrangement::Parallel => (across, hot.outlet - cold.outlet),
    };
    let log_mean_difference = log_mean(one, other);
    Ok(Exchanger {
        hot_duty: hot.capacity_rate.map(|c| c * cooled),
        cold_duty: cold.capacity_rate.map(|c| c * heated),
        capacity_ratio,
        effectiveness: change / across,
        log_mean_difference,
        transfer_units: log_mean_difference.map(|d| change / d),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The counterflow network of docs/solvers/heat-exchanger.md: C 2 and 1 W/K, UA 1 W/K, inlets 343.15 and 293.15 K.
    /// Its outlet temperatures come from the ε–NTU closed form, so ε and NTU must come back, and both duties agree.
    #[test]
    fn a_counterflow_network_gives_back_its_effectiveness_and_transfer_units() {
        let (n, r) = (1.0, 0.5);
        let e = libm::exp(-n * (1.0 - r));
        let effectiveness = (1.0 - e) / (1.0 - r * e);
        let duty = effectiveness * 50.0;
        assert!((duty - 28.236_670_080_320_81).abs() < 1e-12);
        let hot = Side { inlet: 343.15, outlet: 343.15 - duty / 2.0, capacity_rate: Some(2.0) };
        let cold = Side { inlet: 293.15, outlet: 293.15 + duty, capacity_rate: Some(1.0) };
        let x = exchanger(hot, cold, Arrangement::Counterflow).unwrap();
        assert!((x.effectiveness - effectiveness).abs() < 1e-12 && x.capacity_ratio == 0.5, "{x:?}");
        assert!((x.transfer_units.unwrap() - n).abs() < 1e-12, "{x:?}");
        assert!((x.hot_duty.unwrap() - duty).abs() < 1e-11 && (x.cold_duty.unwrap() - duty).abs() < 1e-11, "{x:?}");
    }

    /// The limits: equal capacity rates (ε = N / (1 + N), both ends' differences equal), a parallel exchanger
    /// (ε = (1 − e^{−N (1 + r)}) / (1 + r)) and a side held at one temperature (ε = 1 − e^{−N}).
    #[test]
    fn balanced_parallel_and_held_exchangers_follow_their_closed_forms() {
        let n = 1.5;
        let side = |inlet: f64, change: f64, c: Option<f64>| Side { inlet, outlet: inlet + change, capacity_rate: c };
        let check = |x: Exchanger, e: f64| {
            assert!((x.effectiveness - e).abs() < 1e-12 && (x.transfer_units.unwrap() - n).abs() < 1e-11, "{x:?} against {e}");
        };
        let e = n / (1.0 + n);
        check(exchanger(side(400.0, -100.0 * e, Some(3.0)), side(300.0, 100.0 * e, Some(3.0)), Arrangement::Counterflow).unwrap(), e);
        let r = 0.25;
        let e = (1.0 - libm::exp(-n * (1.0 + r))) / (1.0 + r);
        check(exchanger(side(400.0, -100.0 * e, Some(1.0)), side(300.0, 25.0 * e, Some(4.0)), Arrangement::Parallel).unwrap(), e);
        let e = 1.0 - libm::exp(-n);
        for arrangement in [Arrangement::Counterflow, Arrangement::Parallel] {
            let x = exchanger(side(400.0, 0.0, None), side(300.0, 100.0 * e, Some(2.0)), arrangement).unwrap();
            assert_eq!((x.hot_duty, x.capacity_ratio), (None, 0.0));
            check(x, e);
        }
    }

    #[test]
    fn exchangers_refuse_what_exchanges_nothing_and_crossed_temperatures_have_no_log_mean() {
        let stream = |inlet: f64, outlet: f64| Side { inlet, outlet, capacity_rate: Some(1.0) };
        let held = Side { inlet: 350.0, outlet: 350.0, capacity_rate: None };
        let run = |a, b| exchanger(a, b, Arrangement::Parallel);
        assert!(run(stream(300.0, 300.0), stream(300.0, 300.0)).is_err());
        assert!(run(held, Side { inlet: 300.0, ..held }).is_err());
        assert!(run(stream(f64::NAN, 300.0), stream(290.0, 300.0)).is_err());
        assert!(run(Side { capacity_rate: Some(0.0), ..held }, stream(290.0, 300.0)).is_err());
        let x = run(stream(400.0, 340.0), stream(300.0, 360.0)).unwrap();
        assert_eq!((x.log_mean_difference, x.transfer_units), (None, None));
    }

    /// Ends 16 decades apart: (1100 − 5.684e-14) / ln(1100 / 5.684e-14) = 1100 / 37.5015.
    #[test]
    fn a_log_mean_of_ends_far_apart_is_not_zero() {
        for (a, b) in [(5.684e-14, 1100.0), (1100.0, 5.684e-14)] {
            assert!((log_mean(a, b).unwrap() - 29.332).abs() < 0.01, "{:?}", log_mean(a, b));
        }
        assert_eq!(log_mean(300.0, 300.0), Some(300.0));
    }

    #[test]
    fn a_history_is_averaged_between_and_at_its_samples() {
        let (t, v) = ([1.0, 2.0, 4.0], [0.0, 2.0, 6.0]);
        assert_eq!(mean_over(&t, &v, 1.0, 4.0), Some(3.0));
        assert_eq!(mean_over(&t, &v, 1.5, 3.0), Some((0.5 * 1.5 + 3.0) / 1.5));
        assert_eq!(mean_over(&t, &v, 3.0, 3.0), Some(4.0));
        assert_eq!(mean_over(&t, &v, 0.5, 3.0), None);
    }
}
