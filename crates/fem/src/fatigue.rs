//! Stress-life (S-N) fatigue at a material point: the scalar stress measures of a stress tensor,
//! rainflow cycle counting of a load history, the S-N curve's life at a stress amplitude, mean
//! stress corrections, Palmgren–Miner damage and the safety factor against the endurance limit.
//!
//! The loading is proportional: every stress is the reference stress σ_ref of one linear static
//! solution times a load factor λ(t). A signed scalar measure m of σ_ref then gives the stress
//! history m λ(t), and the cycles of that history are the cycles of λ(t) scaled by m: rainflow
//! counting looks only at ranges, so a negative m reverses the history and keeps its ranges.
//! Cycles are counted once on the load factors ([`rainflow`], [`rainflow_repeated`]) and read at
//! every node with its own m ([`assess`]). Non-proportional (multiaxial) loading, strain-life and
//! critical-plane methods are outside this module. A material is read as its S-N data and its
//! strengths ([`Properties`]): S_u and S_y are the material's own `strength`, not part of its
//! fatigue data.
//!
//! Sources, each formula as stated there:
//! - **S-N curve.** Basquin's relation in reversals, σ_a = σ_f′ (2N)^b: O. H. Basquin, *The
//!   exponential law of endurance tests*, Proc. ASTM 10 (1910) 625–630; N. E. Dowling, *Mechanical
//!   Behavior of Materials*, 4th ed., Pearson, 2013, chapter 9. Inverted, N = ½ (σ_a/σ_f′)^(1/b).
//!   A tabulated curve is a straight line between its points on log-log axes (Basquin's relation
//!   piece by piece); beyond its ends the end segments are extended. Below the endurance limit the
//!   life is infinite (the knee of a steel's curve).
//! - **Below the knee** ([`Knee`]) an assessment may instead go on along the slope k₁ the curve has
//!   above it, or along a second branch N = N_k (σ_k/σ)^k₂ from the knee, for small cycles that do
//!   damage once larger ones have started it (E. Haibach, *Modifizierte lineare
//!   Schadensakkumulations-Hypothese*, LBF Technische Mitteilung 50/70, Darmstadt, 1970, who takes
//!   k₂ = 2k₁ − 1; E. Haibach, *Betriebsfestigkeit*, 3rd ed., Springer, 2006).
//! - **Mean stress.** The equivalent fully reversed amplitude σ_ar a cycle of amplitude σ_a and
//!   mean σ_m > 0 is read at (Dowling, chapter 9; J. A. Bannantine, J. J. Comer, J. L. Handrock,
//!   *Fundamentals of Metal Fatigue Analysis*, Prentice Hall, 1990, chapter 2): Goodman
//!   σ_ar = σ_a / (1 − σ_m/S_u), Gerber σ_ar = σ_a / (1 − (σ_m/S_u)²), Soderberg
//!   σ_ar = σ_a / (1 − σ_m/S_y). A mean at or past the strength is a static failure. A compressive
//!   mean (σ_m ≤ 0) is given no benefit: σ_ar = σ_a, the conservative choice for the lines, which
//!   were drawn through tensile means (R. G. Budynas, J. K. Nisbett, *Shigley's Mechanical
//!   Engineering Design*, 10th ed., McGraw-Hill, 2015, the chapter on fatigue failure from variable loading). The lines are Goodman's (J. Goodman,
//!   *Mechanics Applied to Engineering*, Longmans, Green, London, 1899), Gerber's (W. Gerber, Z.
//!   Bayer. Architekten- u. Ingenieur-Vereins 6 (1874) 101–110) and Soderberg's (C. R. Soderberg,
//!   *Factor of safety and working stress*, Trans. ASME 52 (APM-52-2) (1930) 13–28).
//!   Smith–Watson–Topper (SWT): σ_ar = √(σ_max σ_a) with σ_max = σ_a + σ_m (K. N. Smith, P. Watson,
//!   T. H. Topper, *A stress-strain function for the fatigue of metals*, J. Materials 5(4) (1970)
//!   767–778, in its stress-life form as in Dowling, chapter 9). It needs no strength. It is read
//!   at every mean, a compressive one included (the parameter itself falls with σ_max); a cycle
//!   whose σ_max is not tensile does no damage (σ_ar = 0).
//! - **Safety factor** against the endurance limit S_e: the factor n that scales the cycle (its
//!   amplitude and mean together) onto the failure line (Shigley, the fatigue failure criteria for fluctuating stress, n_f):
//!   no correction n = S_e/σ_a; Goodman 1/n = σ_a/S_e + σ_m/S_u; Soderberg 1/n = σ_a/S_e + σ_m/S_y;
//!   Gerber n = ½ (S_u/σ_m)² (σ_a/S_e) [−1 + √(1 + (2 σ_m S_e/(S_u σ_a))²)]; with a compressive
//!   mean n = S_e/σ_a; SWT n = S_e/√(σ_max σ_a) (the cycle scaled so that √(σ_max σ_a) = S_e).
//!   A history's factor is its worst cycle's.
//! - **Rainflow counting.** T. Matsuishi, T. Endo, *Fatigue of metals subjected to varying
//!   stress*, Japan Soc. Mech. Eng., 1968; the three-point procedure of ASTM E1049-85 (2017),
//!   *Standard Practices for Cycle Counting in Fatigue Analysis* ([`rainflow`]); for a
//!   repeating history, S. D. Downing, D. F. Socie, *Simple rainflow counting algorithms*, Int. J.
//!   Fatigue 4 (1982) 31–40, their method for a repeating history: the history starts at its largest peak or deepest
//!   valley (whichever is larger in magnitude) and runs round to it again, so every cycle closes
//!   ([`rainflow_repeated`]).
//! - **Damage.** The Palmgren–Miner linear rule, D = Σ nᵢ/Nᵢ, failure at D = 1: M. A. Miner,
//!   *Cumulative damage in fatigue*, J. Appl. Mech. 12 (1945) A159–A164.

use fieldcraft_model::{BelowKnee, Fatigue, MeanStress, SnCurve, Strength, StressMeasure};

use crate::{Error, Result, principal, von_mises};

/// A counted cycle of a load history: its range (largest less smallest value), its mean and how
/// many times it is counted (1 for a full cycle, ½ for a half cycle).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cycle {
    pub range: f64,
    pub mean: f64,
    pub count: f64,
}

impl Cycle {
    fn between(a: f64, b: f64, count: f64) -> Cycle {
        Cycle { range: (a - b).abs(), mean: 0.5 * (a + b), count }
    }
}

/// The size of the tie band in units of the rounding error of the principal stresses: the
/// principal stresses of [`fieldcraft_fem::principal`](crate::principal) come from a trace, a
/// determinant and an arccosine of an `f64` tensor, each carrying a few units of
/// [`f64::EPSILON`] of the largest stress magnitude, so two principal stresses that differ by
/// no more than 16 of them (a safe margin over those few) are equal as far as the arithmetic
/// can tell. The count is a bound on the arithmetic of `principal`, not a physical tolerance.
pub const SIGN_TIE_ULPS: f64 = 16.0;

/// The scalar stress `measure` takes of the stress `t` (xx, yy, zz, xy, xz, yz), signed. The sign
/// is that of the principal stress of largest magnitude. Where the largest tensile and the largest
/// compressive principal stress cannot be told apart in magnitude, to within
/// [`SIGN_TIE_ULPS`] rounding errors of the larger (exact pure shear, whose two principal stresses
/// the arithmetic returns equal and opposite only to rounding), the state counts as tensile:
/// tension is the conservative side for every correction here, and without it rounding noise
/// would set the sign. A state with no tensile principal stress is compressive. A state that
/// is genuinely, if slightly, compressive-dominant (beyond that band) reads compressive: the
/// sign is discontinuous at the tie, as it is for any sign of a signed measure.
pub fn measure(measure: StressMeasure, t: &[f64; 6]) -> f64 {
    let [hi, _, lo] = principal(t);
    let tensile = hi.abs() >= lo.abs() || tied(hi, lo);
    match measure {
        StressMeasure::SignedVonMises => {
            let v = von_mises(t);
            if tensile { v } else { -v }
        }
        StressMeasure::MaxAbsPrincipal => {
            if tensile {
                hi
            } else {
                lo
            }
        }
    }
}

/// Whether the largest tensile and the largest compressive principal stress cannot be told apart in
/// magnitude ([`SIGN_TIE_ULPS`]).
fn tied(hi: f64, lo: f64) -> bool {
    let band = SIGN_TIE_ULPS * f64::EPSILON * hi.abs().max(lo.abs());
    hi > 0.0 && lo < 0.0 && (hi.abs() - lo.abs()).abs() <= band
}

/// Whether the stress `t` is at the tie of the sign rule of [`measure`]: pure shear, to rounding.
/// There the sign means nothing: the reversed stress is pure shear too, and reads tensile as well,
/// because its two planes of largest principal stress have changed places. [`assess`] then takes
/// each cycle on the plane where its mean is tensile.
pub fn sign_tie(t: &[f64; 6]) -> bool {
    let [hi, _, lo] = principal(t);
    tied(hi, lo)
}

/// The peaks and valleys of `series`, in order: a point between two others on a monotonic run
/// is dropped, and repeated values are kept once. The first and last points are kept.
pub fn reversals(series: &[f64]) -> Vec<f64> {
    turning(&samples(series)).iter().map(|p| p.value).collect()
}

/// A value of a load history and its place in it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// The position in the history, from 0.
    pub index: usize,
    pub value: f64,
}

/// How a rainflow count came to a cycle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Closure {
    /// A full cycle: the history came back past its start.
    Closed,
    /// Half a cycle that holds the history's starting point (ASTM E1049's rule for it).
    Start,
    /// Half a cycle left open at the end of the history.
    Residual,
}

/// One cycle of a rainflow count, before equal ones are combined.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Occurrence {
    pub cycle: Cycle,
    /// The two samples its range is between, in the order the load passes them (of a run of
    /// equal values, the first).
    pub from: Sample,
    pub to: Sample,
    pub closure: Closure,
    /// In a block that repeats: the range, or the one that closes it, runs from the end of one
    /// block into the next.
    pub across_join: bool,
}

impl Occurrence {
    fn new(from: Sample, to: Sample, closure: Closure) -> Occurrence {
        let count = if closure == Closure::Closed { 1.0 } else { 0.5 };
        Occurrence { cycle: Cycle::between(from.value, to.value, count), from, to, closure, across_join: false }
    }
}

fn samples(series: &[f64]) -> Vec<Sample> {
    series.iter().enumerate().map(|(index, value)| Sample { index, value: *value }).collect()
}

/// [`reversals`], each with its place.
fn turning(series: &[Sample]) -> Vec<Sample> {
    let mut out: Vec<Sample> = Vec::with_capacity(series.len());
    for &x in series {
        match out.as_mut_slice() {
            [.., last] if last.value == x.value => {}
            // Compared, not multiplied: the product of two tiny steps rounds to 0.
            [.., a, b] if (a.value < b.value && b.value < x.value) || (a.value > b.value && b.value > x.value) => *b = x,
            _ => out.push(x),
        }
    }
    out
}

/// Ranges counted by the three-point rule: each point of `points` is pushed and, while the most
/// recent range X is at least the one before it, Y, Y is counted and removed. `once` applies ASTM
/// E1049's starting-point rule (a Y holding the history's first point is counted as half a cycle
/// and only that point is removed); without it every Y is a full cycle of a block that repeats.
/// The ranges left over are half cycles.
fn three_point(points: &[Sample], once: bool) -> Vec<Occurrence> {
    let mut cycles = Vec::new();
    let mut stack: Vec<Sample> = Vec::with_capacity(points.len());
    for &p in points {
        stack.push(p);
        while let [.., a, b, c] = stack.as_slice() {
            let (x, y) = ((c.value - b.value).abs(), (b.value - a.value).abs());
            if x < y {
                break;
            }
            let (a, b, c) = (*a, *b, *c);
            let n = stack.len();
            if once && n == 3 {
                cycles.push(Occurrence::new(a, b, Closure::Start));
                stack.remove(0);
            } else {
                // The points are in the order the load passes them, so an earlier place after a
                // later one is in the next block.
                let across_join = !once && (b.index <= a.index || c.index <= b.index);
                cycles.push(Occurrence { across_join, ..Occurrence::new(a, b, Closure::Closed) });
                stack.truncate(n - 3);
                stack.push(c);
            }
        }
    }
    cycles.extend(stack.windows(2).filter_map(|w| match w {
        [a, b] => Some(Occurrence::new(*a, *b, Closure::Residual)),
        _ => None,
    }));
    cycles
}

/// The cycles of [`rainflow`] one by one, in the order they are counted.
pub fn rainflow_occurrences(series: &[f64]) -> Vec<Occurrence> {
    three_point(&turning(&samples(series)), true)
}

/// Rainflow cycles of a history that happens once (the three-point procedure of ASTM E1049-85): full cycles where
/// they close, the ranges left at the end as half cycles. Equal cycles are combined
/// ([`combine`]).
pub fn rainflow(series: &[f64]) -> Vec<Cycle> {
    combine(rainflow_occurrences(series).iter().map(|o| o.cycle).collect())
}

/// The cycles of [`rainflow_repeated`] one by one, in the order they are counted.
pub fn rainflow_repeated_occurrences(series: &[f64]) -> Vec<Occurrence> {
    let points = turning(&samples(series));
    let start = points.iter().enumerate().fold(None, |best: Option<(usize, f64)>, (i, p)| match best {
        Some((_, b)) if p.value.abs() <= b => best,
        _ => Some((i, p.value.abs())),
    });
    let Some((k, _)) = start else { return Vec::new() };
    let (head, tail) = points.split_at(k);
    let closed: Vec<Sample> = tail.iter().chain(head).chain(tail.first()).copied().collect();
    // Nothing is left but the starting point; anything else would be counted as a half cycle.
    three_point(&turning(&closed), false)
}

/// Rainflow cycles of one block of a history that repeats (Downing & Socie's method for a repeating history): the
/// block is rotated to start at its value of largest magnitude and closed back to it, so every
/// cycle is a full one, the block's join included. Equal cycles are combined.
pub fn rainflow_repeated(series: &[f64]) -> Vec<Cycle> {
    combine(rainflow_repeated_occurrences(series).iter().map(|o| o.cycle).collect())
}

/// The cycles with every set of equal ones (the same range and mean) made one with their counts
/// summed, largest range first (then lowest mean): a repeated block reads the curve once per
/// distinct cycle.
pub fn combine(mut cycles: Vec<Cycle>) -> Vec<Cycle> {
    cycles.retain(|c| c.range > 0.0);
    // The counts are summed smallest first, so the total does not depend on the order of the rows
    // (a large count would otherwise absorb small ones that follow it).
    cycles.sort_by(|a, b| b.range.total_cmp(&a.range).then(a.mean.total_cmp(&b.mean)).then(a.count.total_cmp(&b.count)));
    let mut out: Vec<Cycle> = Vec::with_capacity(cycles.len());
    for c in cycles {
        match out.last_mut() {
            Some(last) if last.range == c.range && last.mean == c.mean => last.count += c.count,
            _ => out.push(c),
        }
    }
    out
}

/// The smallest life the curve gives: half a cycle (one reversal), the static end of Basquin's
/// relation (2N = 1 at σ_a = σ_f′). A cycle beyond it is a static failure.
pub const MIN_LIFE: f64 = 0.5;

/// The life the S-N curve gives at an equivalent fully reversed amplitude.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Life {
    /// Cycles to failure, at least [`MIN_LIFE`]; infinite at or below the endurance limit.
    pub cycles: f64,
    /// The amplitude is at or beyond the curve's static end (or the mean at or past the
    /// strength): failure in the first reversal, not fatigue.
    pub static_failure: bool,
    /// The amplitude is beyond a tabulated curve's points: its end segment was extended.
    pub extrapolated: bool,
}

/// ln(x / y) for positive `x` and `y`, from their difference when they are close: there the quotient
/// rounds to a few units around 1, and its logarithm keeps few digits or none.
fn log_ratio(x: f64, y: f64) -> f64 {
    if x < 2.0 * y && y < 2.0 * x { libm::log1p((x - y) / y) } else { libm::log(x / y) }
}

/// The cycles to failure the curve of `f` gives at the equivalent fully reversed amplitude
/// `amplitude` (≥ 0).
pub fn life(f: &Fatigue, amplitude: f64) -> Life {
    let infinite = Life { cycles: f64::INFINITY, static_failure: false, extrapolated: false };
    if !(amplitude > 0.0) || f.endurance_limit.is_some_and(|e| amplitude <= e) {
        return infinite;
    }
    if amplitude == f64::INFINITY {
        return Life { cycles: MIN_LIFE, static_failure: true, extrapolated: false };
    }
    let (cycles, extrapolated) = match &f.curve {
        SnCurve::Basquin { coefficient, exponent } => (0.5 * libm::pow(amplitude / coefficient, 1.0 / exponent), false),
        SnCurve::Table { points } => {
            // The segment holding the amplitude, else the end segment beyond it.
            let mut segments = points.windows(2).filter_map(|w| if let [a, b] = w { Some((a, b)) } else { None });
            let inside = segments.clone().find(|(a, b)| amplitude <= a.amplitude && amplitude >= b.amplitude);
            let above = points.first().is_some_and(|p| amplitude > p.amplitude);
            let pick = inside.or_else(|| if above { segments.next() } else { segments.next_back() });
            let Some((a, b)) = pick else { return infinite };
            // How far along the segment, on log axes.
            let along = log_ratio(amplitude, a.amplitude) / log_ratio(b.amplitude, a.amplitude);
            (a.cycles * libm::pow(b.cycles / a.cycles, along), inside.is_none())
        }
    };
    if !(cycles > MIN_LIFE) {
        return Life { cycles: MIN_LIFE, static_failure: true, extrapolated };
    }
    Life { cycles, static_failure: false, extrapolated }
}

/// What a fatigue assessment reads of a material: its S-N data and its strengths (the material's
/// own `strength`: the ultimate strength S_u of the Goodman and Gerber corrections and of the
/// static check of the peak, the yield strength S_y of the Soderberg correction).
#[derive(Debug, Clone, PartialEq)]
pub struct Properties {
    pub fatigue: Fatigue,
    pub strength: Option<Strength>,
    /// How the life is read below the curve's knee, where the assessment says so.
    pub knee: Option<Knee>,
}

/// The knee of an S-N curve and how the life goes on below it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Knee {
    /// The fully reversed stress amplitude of the knee, and the curve's life there.
    pub amplitude: f64,
    pub cycles: f64,
    /// The inverse slope exponent k₁ of the curve just above the knee: N ∝ σ^(−k₁).
    pub above: f64,
    /// The exponent at and below the knee, N = `cycles` (`amplitude`/σ)^`below`; `None`: no damage.
    pub below: Option<f64>,
    /// The amplitude at and below which there is no damage after all.
    pub cutoff: Option<f64>,
}

/// A knee stated by the assessment is the material's endurance limit when it is within this
/// fraction of it (the same number typed in two units).
const SAME_KNEE: f64 = 1e-9; // unit-factors: relative to the endurance limit

impl Properties {
    /// A material's data, read below the knee by `rule`; the error says why the rule does not
    /// fit the data.
    pub fn with_rule(fatigue: &Fatigue, strength: Option<Strength>, rule: &BelowKnee) -> std::result::Result<Properties, String> {
        let amplitude = match (rule.knee(), fatigue.endurance_limit) {
            (Some(k), Some(e)) if (k - e).abs() > SAME_KNEE * e => {
                return Err("the assessment's `knee` is not the material's endurance limit: leave `knee` out to use the material's".into());
            }
            (_, Some(e)) => e,
            (Some(k), None) => k,
            (None, None) => return Err("it has no endurance limit to take as the knee: give the assessment's rule below the knee a `knee`".into()),
        };
        let at_knee = Fatigue { endurance_limit: Some(amplitude), ..fatigue.clone() };
        at_knee.validate().map_err(|_| {
            "the `knee` is not on its S-N curve: it lies below the curve's amplitude at the short-life end and, for a table, not above the last point".to_string()
        })?;
        if rule.cutoff().is_some_and(|c| c >= amplitude) {
            return Err("the `cutoff` is not below the knee".into());
        }
        let open = Fatigue { endurance_limit: None, ..fatigue.clone() };
        let above = match &fatigue.curve {
            SnCurve::Basquin { exponent, .. } => -1.0 / exponent,
            SnCurve::Table { points } => match points.as_slice() {
                [.., a, b] => libm::log(b.cycles / a.cycles) / log_ratio(a.amplitude, b.amplitude),
                _ => f64::NAN,
            },
        };
        let cycles = life(&open, amplitude).cycles;
        if !(cycles.is_finite() && cycles > MIN_LIFE && above.is_finite() && above > 0.0) {
            return Err("its S-N curve gives no finite fatigue life at the knee".into());
        }
        let below = match rule {
            BelowKnee::Cutoff { .. } => None,
            BelowKnee::Continue { .. } => Some(above),
            BelowKnee::SecondSlope { exponent, .. } => Some(*exponent),
        };
        // A stress below the knee does damage now, so the material has no endurance limit.
        let fatigue = if below.is_some() { open } else { at_knee };
        Ok(Properties { fatigue, strength, knee: Some(Knee { amplitude, cycles, above, below, cutoff: rule.cutoff() }) })
    }

    /// The life at the equivalent fully reversed amplitude `amplitude` (≥ 0): the curve's
    /// ([`life`]), or at and below the knee what its rule gives.
    pub fn life(&self, amplitude: f64) -> Life {
        match self.knee {
            Some(k) if amplitude <= k.amplitude => {
                let cycles = match k.below {
                    Some(exponent) if amplitude > 0.0 && k.cutoff.is_none_or(|c| amplitude > c) => {
                        if amplitude == k.amplitude {
                            k.cycles
                        } else {
                            // In logarithms: the ratio of a tiny amplitude to the knee can overflow
                            // before the exponent is taken. Nearby amplitudes take `log_ratio`'s
                            // log1p, which keeps the digits the difference of two logarithms loses.
                            let near = k.amplitude < 2.0 * amplitude && amplitude < 2.0 * k.amplitude;
                            let log_knee = if near { log_ratio(k.amplitude, amplitude) } else { libm::log(k.amplitude) - libm::log(amplitude) };
                            libm::exp(libm::log(k.cycles) + exponent * log_knee)
                        }
                    }
                    _ => f64::INFINITY,
                };
                Life { cycles, static_failure: false, extrapolated: false }
            }
            _ => life(&self.fatigue, amplitude),
        }
    }

    /// The ultimate tensile strength S_u, where the material states one.
    pub fn ultimate(&self) -> Option<f64> {
        self.strength.and_then(|s| s.ultimate)
    }

    /// The tensile yield strength S_y, where the material states one.
    pub fn yield_strength(&self) -> Option<f64> {
        self.strength.map(|s| s.yield_strength)
    }
}

/// Whether `f` has the strengths `correction` needs; the error names what is missing.
pub fn check(f: &Properties, correction: MeanStress) -> std::result::Result<(), String> {
    match correction {
        MeanStress::Uncorrected => Ok(()),
        MeanStress::Goodman | MeanStress::Gerber if f.ultimate().is_none() => {
            Err(format!("the {} correction needs the material's ultimate strength", correction.id()))
        }
        MeanStress::Soderberg if f.yield_strength().is_none() => Err("the Soderberg correction needs the material's yield strength".into()),
        _ => Ok(()),
    }
}

/// The equivalent fully reversed amplitude σ_ar of a cycle of amplitude `amplitude` (≥ 0) and
/// mean `mean` under `correction`; `None` when the mean reaches the strength the correction is
/// drawn to (a static failure). A strength the correction needs and `f` lacks is an error.
pub fn equivalent_amplitude(f: &Properties, correction: MeanStress, amplitude: f64, mean: f64) -> Result<Option<f64>> {
    check(f, correction).map_err(Error::Invalid)?;
    if correction == MeanStress::Swt {
        let max = amplitude + mean;
        return Ok(Some(if max > 0.0 { (max * amplitude).sqrt() } else { 0.0 }));
    }
    if mean <= 0.0 {
        return Ok(Some(amplitude));
    }
    let strength = |s: Option<f64>| s.ok_or_else(|| Error::Invalid("a strength is missing".into()));
    let reduction = match correction {
        MeanStress::Uncorrected | MeanStress::Swt => return Ok(Some(amplitude)),
        MeanStress::Goodman => 1.0 - mean / strength(f.ultimate())?,
        MeanStress::Gerber => 1.0 - (mean / strength(f.ultimate())?).powi(2),
        MeanStress::Soderberg => 1.0 - mean / strength(f.yield_strength())?,
    };
    Ok((reduction > 0.0).then(|| amplitude / reduction))
}

/// The factor that scales a cycle (amplitude and mean together) onto the endurance limit's
/// failure line of `correction`: above 1 the cycle is below the endurance limit. Infinite for a
/// cycle with no amplitude and no tensile mean; `None` without an endurance limit.
pub fn safety_factor(f: &Properties, correction: MeanStress, amplitude: f64, mean: f64) -> Result<Option<f64>> {
    check(f, correction).map_err(Error::Invalid)?;
    let Some(se) = f.fatigue.endurance_limit else { return Ok(None) };
    let plain = if amplitude > 0.0 { se / amplitude } else { f64::INFINITY };
    if correction == MeanStress::Swt {
        let product = (amplitude + mean) * amplitude;
        return Ok(Some(if product > 0.0 { se / product.sqrt() } else { f64::INFINITY }));
    }
    if mean <= 0.0 {
        return Ok(Some(plain));
    }
    let strength = |s: Option<f64>| s.ok_or_else(|| Error::Invalid("a strength is missing".into()));
    Ok(Some(match correction {
        MeanStress::Uncorrected | MeanStress::Swt => plain,
        MeanStress::Goodman => 1.0 / (amplitude / se + mean / strength(f.ultimate())?),
        MeanStress::Soderberg => 1.0 / (amplitude / se + mean / strength(f.yield_strength())?),
        MeanStress::Gerber => {
            let su = strength(f.ultimate())?;
            if amplitude > 0.0 {
                let x = 2.0 * mean * se / (su * amplitude);
                // The root of (σm/Su)² n² + (σa/Se) n − 1 = 0, as 2 Se / (σa (1 + √(1 + x²))): the
                // textbook form has √(1 + x²) − 1, which cancels to 0 for a small mean.
                2.0 * se / (amplitude * (1.0 + (1.0 + x * x).sqrt()))
            } else {
                su / mean
            }
        }
    }))
}

/// The fatigue of one material point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    /// Palmgren–Miner damage of one block (one cycle of a constant amplitude loading).
    pub damage: f64,
    /// Blocks (cycles of a constant amplitude loading) to failure, 1 / damage: infinite with
    /// no damage, and 0 for a static failure (see [`Point::static_failure`]).
    pub life: f64,
    /// The safety factor against the endurance limit (its worst cycle's, at most
    /// [`Point::strength_factor`]); `None` without an endurance limit.
    pub safety_factor: Option<f64>,
    /// The ultimate strength over the history's peak stress where the peak reaches it (so at most
    /// 1), whether or not the material has an endurance limit; `None` elsewhere.
    pub strength_factor: Option<f64>,
    /// The governing cycle (the one with the largest equivalent amplitude): its stress
    /// amplitude (the stress factor applied), mean and equivalent fully reversed amplitude
    /// (infinite for a static failure).
    pub amplitude: f64,
    pub mean: f64,
    pub equivalent: f64,
    /// A static failure: some cycle's equivalent amplitude is beyond the curve's static end or its
    /// mean is past the strength, or the history's peak stress reaches the ultimate strength
    /// (checked whenever the material has one, whatever the correction). The life is then 0,
    /// the damage at least 1/[`MIN_LIFE`] and the safety factor, where there is one, at most 1.
    pub static_failure: bool,
    /// Some cycle was read on an extended end segment of a tabulated curve.
    pub extrapolated: bool,
    /// The cycles' damage above the knee, and at and below it, where the assessment states a rule
    /// there ([`Knee`]); their sum is `damage`, save where a static failure raises that.
    pub branches: Option<[f64; 2]>,
}

impl Point {
    /// log₁₀ of the life for display: a static failure (life 0) is shown at the shortest life,
    /// [`MIN_LIFE`]; any other life is shown as it is, one below half a block included (a block
    /// of several cycles can wear out in less than one pass), and an infinite life stays infinite.
    pub fn log10_life(&self) -> f64 {
        libm::log10(if self.static_failure { MIN_LIFE } else { self.life })
    }
}

/// What one load factor cycle does at a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CycleStress {
    /// The stress amplitude and mean, stress factor included.
    pub amplitude: f64,
    pub mean: f64,
    /// The equivalent fully reversed amplitude the curve is read at; infinite where the mean
    /// reaches the strength of the correction.
    pub equivalent: f64,
    pub life: Life,
}

/// The stress and life of the load factor cycle `c` at a point whose reference stress measure is
/// `m`, at the tie of its sign or not ([`sign_tie`]).
pub fn cycle_stress(f: &Properties, correction: MeanStress, stress_factor: f64, (m, tie): (f64, bool), c: &Cycle) -> Result<CycleStress> {
    let amplitude = stress_factor * 0.5 * c.range * m.abs();
    let mean = stress_factor * if tie { (c.mean * m).abs() } else { c.mean * m };
    let (equivalent, life) = match equivalent_amplitude(f, correction, amplitude, mean)? {
        Some(e) => (e, f.life(e)),
        None => (f64::INFINITY, Life { cycles: MIN_LIFE, static_failure: true, extrapolated: false }),
    };
    Ok(CycleStress { amplitude, mean, equivalent, life })
}

/// The fatigue at a point whose reference stress measure is `m`, under the load factor
/// `cycles` (from [`rainflow`], [`rainflow_repeated`] or one constant amplitude cycle) of a
/// history whose smallest and largest load factors are `extent` (min, max), with every stress,
/// amplitude and mean alike, multiplied by `stress_factor` (the result is linear in the load).
/// The peak tensile stress `stress_factor · m · λ` over the history is checked against the
/// ultimate strength when the material has one. `tie` says the reference stress is pure shear
/// ([`sign_tie`]): its sign means nothing, so every cycle's mean, and the peak, are taken as tensile
/// whichever way the load acts, and a load factor and its negative give the same result. A measure
/// that is not a finite number is an error.
///
/// With no cycles (a steady load: every load factor the same, so `extent` is (λ, λ)) the steady
/// stress is read as a cycle of no amplitude at the mean λ: it does no damage, but its mean is
/// checked against the strength of the correction (a static failure past it) and gives the
/// safety factor, the limits of a cycle whose amplitude vanishes (Goodman and Gerber S_u/σ_m,
/// Soderberg S_y/σ_m, infinite without a correction, with SWT or with a compressive mean).
pub fn assess(
    f: &Properties,
    correction: MeanStress,
    stress_factor: f64,
    (m, tie): (f64, bool),
    cycles: &[Cycle],
    extent: (f64, f64),
) -> Result<Point> {
    check(f, correction).map_err(Error::Invalid)?;
    if !m.is_finite() {
        return Err(Error::Invalid(format!("the stress measure {m} is not a finite number")));
    }
    let mut out = Point {
        damage: 0.0,
        life: f64::INFINITY,
        safety_factor: f.fatigue.endurance_limit.map(|_| f64::INFINITY),
        strength_factor: None,
        amplitude: 0.0,
        mean: 0.0,
        equivalent: -1.0,
        static_failure: false,
        extrapolated: false,
        branches: f.knee.map(|_| [0.0; 2]),
    };
    // A steady load: one cycle of no range at its load factor, counted no times (no damage).
    let steady = [Cycle { range: 0.0, mean: 0.5 * (extent.0 + extent.1), count: 0.0 }];
    let cycles = if cycles.is_empty() { &steady[..] } else { cycles };
    for c in cycles {
        let CycleStress { amplitude, mean, equivalent, life } = cycle_stress(f, correction, stress_factor, (m, tie), c)?;
        out.damage += c.count / life.cycles;
        if let (Some([above, below]), Some(k)) = (out.branches.as_mut(), f.knee) {
            *(if equivalent <= k.amplitude { below } else { above }) += c.count / life.cycles;
        }
        out.static_failure |= life.static_failure;
        out.extrapolated |= life.extrapolated;
        if let (Some(n), Some(worst)) = (safety_factor(f, correction, amplitude, mean)?, out.safety_factor.as_mut()) {
            *worst = worst.min(n);
        }
        if equivalent > out.equivalent {
            (out.amplitude, out.mean, out.equivalent) = (amplitude, mean, equivalent);
        }
    }
    if out.equivalent < 0.0 {
        out.equivalent = 0.0;
    }
    // The peak tensile stress of the history against the ultimate strength: a static overload
    // needs no range (a constant load has none), and a cycle with a small mean can still peak
    // past the strength.
    let peak = stress_factor * if tie { (m * extent.0).abs().max((m * extent.1).abs()) } else { (m * extent.0).max(m * extent.1) };
    if let Some(su) = f.ultimate()
        && peak >= su
    {
        out.static_failure = true;
        let n = su / peak;
        out.strength_factor = Some(n);
        out.safety_factor = out.safety_factor.map(|s| s.min(n));
    }
    // However it was found: half a cycle at the shortest life would add only half of this.
    if out.static_failure {
        out.damage = out.damage.max(1.0 / MIN_LIFE);
    }
    out.life = if out.static_failure {
        0.0
    } else if out.damage > 0.0 {
        1.0 / out.damage
    } else {
        f64::INFINITY
    };
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::SnPoint;

    /// Illustrative strengths in MPa: S_y = 600, S_u = 800.
    const STRENGTH: Strength = Strength { yield_strength: 600.0, ultimate: Some(800.0) };

    /// An illustrative steel-like material in MPa (round numbers, not a real material's data).
    fn basquin(endurance: Option<f64>) -> Properties {
        Properties {
            fatigue: Fatigue { curve: SnCurve::Basquin { coefficient: 1000.0, exponent: -0.1 }, endurance_limit: endurance },
            strength: Some(STRENGTH),
            knee: None,
        }
    }

    /// #1900's second check: 0, 1, −1, 0 happens once as three half cycles, and repeated as one full
    /// cycle between the peak and the valley; each says which samples it is between.
    #[test]
    fn occurrences_name_their_samples() {
        let short = |o: &[Occurrence]| o.iter().map(|o| (o.from.index, o.to.index, o.cycle.count, o.closure, o.across_join)).collect::<Vec<_>>();
        let series = [0.0, 1.0, -1.0, 0.0];
        let (start, residual, closed) = (Closure::Start, Closure::Residual, Closure::Closed);
        assert_eq!(short(&rainflow_occurrences(&series)), [(0, 1, 0.5, start, false), (1, 2, 0.5, residual, false), (2, 3, 0.5, residual, false)]);
        // From the peak (sample 1) to the valley (2), closed by the peak of the next block.
        assert_eq!(short(&rainflow_repeated_occurrences(&series)), [(1, 2, 1.0, closed, true)]);
        // A small cycle inside the block, its plateau and the point on the way left out.
        let series = [0.0, 3.0, 1.0, 1.0, 2.0, 0.5, -3.0];
        assert_eq!(short(&rainflow_repeated_occurrences(&series)), [(2, 4, 1.0, closed, false), (1, 6, 1.0, closed, true)]);
        // Combined, they are the count.
        for series in [&[0.0, 5.0, 1.0, 4.0, 1.0, 4.0, -2.0, 3.0, 0.0][..], &[1.0], &[], &[2.0, 2.0]] {
            for (all, combined) in
                [(rainflow_occurrences(series), rainflow(series)), (rainflow_repeated_occurrences(series), rainflow_repeated(series))]
            {
                assert_eq!(combine(all.iter().map(|o| o.cycle).collect()), combined);
                for o in all {
                    assert_eq!((series[o.from.index], series[o.to.index]), (o.from.value, o.to.value));
                }
            }
        }
    }

    /// #1901's synthetic knee: 100 MPa at 10⁶ cycles with an inverse slope of 3 above it (a table
    /// from 1000 MPa at 10³), and 10⁵ fully reversed cycles at 50 MPa. By hand: no damage with a
    /// cutoff; N = 8·10⁶ and D = 0.0125 on the same slope; N = 32·10⁶ and D = 0.003125 on a
    /// second branch of slope 5. At the knee both give 10⁶ cycles, the cutoff none.
    #[test]
    fn the_rule_below_the_knee_gives_the_damage_by_hand() {
        let points = vec![SnPoint { cycles: 1e3, amplitude: 1000.0 }, SnPoint { cycles: 1e6, amplitude: 100.0 }];
        let table = Fatigue { curve: SnCurve::Table { points: points.clone() }, endurance_limit: Some(100.0) };
        // The same curve in reversals: b = −1/3, σ_f′ = 100 (2·10⁶)^(1/3).
        let basquin = SnCurve::Basquin { coefficient: 100.0 * 2e6f64.cbrt(), exponent: -1.0 / 3.0 };
        let line = Fatigue { curve: basquin, endurance_limit: None };
        let (knee, source) = (Some(100.0), None);
        let rules = [
            (BelowKnee::Cutoff { knee, source: source.clone() }, 0.0, f64::INFINITY),
            (BelowKnee::Continue { knee, cutoff: None, source: source.clone() }, 0.0125, 1e6),
            (BelowKnee::SecondSlope { exponent: 5.0, knee, cutoff: None, source: source.clone() }, 0.003125, 1e6),
        ];
        for data in [&table, &line] {
            for (rule, damage, at_knee) in &rules {
                let f = Properties::with_rule(data, None, rule).unwrap();
                let k = f.knee.unwrap();
                assert!(close(k.above, 3.0, 1e-12) && close(k.cycles, 1e6, 1e-12), "{k:?}");
                let cycles = [Cycle { range: 2.0, mean: 0.0, count: 1e5 }];
                let p = assess(&f, MeanStress::Uncorrected, 1.0, (50.0, false), &cycles, (-1.0, 1.0)).unwrap();
                assert!(close(p.damage, *damage, 1e-12), "{rule:?}: {}", p.damage);
                assert_eq!(p.branches, Some([0.0, p.damage]));
                assert_eq!(p.safety_factor.is_some(), *damage == 0.0, "an endurance safety factor only with a cutoff");
                let n = f.life(100.0).cycles;
                assert!(n == *at_knee || close(n, *at_knee, 1e-12), "{rule:?} at the knee: {n}");
                // Above the knee the curve is as it was.
                assert!(close(f.life(200.0).cycles, 1.25e5, 1e-12));
            }
        }
        // A tiny amplitude whose ratio to the knee overflows: 10⁶ · (10³¹²)^0.001 ≈ 2.051·10⁶.
        let slow = BelowKnee::SecondSlope { exponent: 0.001, knee, cutoff: None, source: None };
        let f = Properties::with_rule(&table, None, &slow).unwrap();
        assert!(close(f.life(1e-310).cycles, 2.0512e6, 1e-3), "{}", f.life(1e-310).cycles);
        // A close amplitude on a steep slope: the points 10³ and 10⁶ cycles at 100(1 + 10⁻⁸) and 100 give
        // m = ln 10³ / ln(1 + 10⁻⁸) ≈ 6.9·10⁸. At a = 100 − 10⁻⁹ the life is 10⁶·exp(m·ln(100/a)); a
        // difference of the two logarithms would be off by about 10⁻⁷ relative there, log1p is not.
        let steep_amplitude: f64 = 100.0 * (1.0 + 1e-8);
        let steep = vec![SnPoint { cycles: 1e3, amplitude: steep_amplitude }, SnPoint { cycles: 1e6, amplitude: 100.0 }];
        let steep = Fatigue { curve: SnCurve::Table { points: steep }, endurance_limit: Some(100.0) };
        let continuing = BelowKnee::Continue { knee, cutoff: None, source: None };
        let f = Properties::with_rule(&steep, None, &continuing).unwrap();
        let a: f64 = 100.0 - 1e-9;
        let m = 1000f64.ln() / ((steep_amplitude - 100.0) / 100.0).ln_1p();
        let expected = 1e6 * (m * ((100.0 - a) / a).ln_1p()).exp();
        assert!(close(f.life(a).cycles, expected, 1e-9), "{} vs {expected}", f.life(a).cycles);
        // The second branch is the curve with the branch's points added to the table.
        let second = Properties::with_rule(&table, None, &rules[2].0).unwrap();
        let mut long = points;
        long.push(SnPoint { cycles: 1e11, amplitude: 10.0 });
        let long = Fatigue { curve: SnCurve::Table { points: long }, endurance_limit: None };
        for s in [99.0, 80.0, 50.0, 20.0, 10.0, 300.0] {
            assert!(close(second.life(s).cycles, life(&long, s).cycles, 1e-12), "{s}");
        }
        // A cutoff below the knee ends the branch, itself included.
        let ended = BelowKnee::SecondSlope { exponent: 5.0, knee: None, cutoff: Some(50.0), source: None };
        let ended = Properties::with_rule(&table, None, &ended).unwrap();
        assert_eq!(ended.life(50.0).cycles, f64::INFINITY);
        assert!(ended.life(50.1).cycles.is_finite() && ended.life(0.0).cycles == f64::INFINITY);
        // The rule reads the corrected amplitude: 90 MPa with a mean of 400 is 180 by Goodman.
        let f = Properties::with_rule(&table, Some(STRENGTH), &rules[2].0).unwrap();
        let cycles = [Cycle { range: 180.0, mean: 400.0, count: 1.0 }];
        let p = assess(&f, MeanStress::Goodman, 1.0, (1.0, false), &cycles, (310.0, 490.0)).unwrap();
        assert!(close(p.equivalent, 180.0, 1e-12) && p.branches == Some([p.damage, 0.0]) && p.damage > 0.0, "{p:?}");
        // Rules that do not fit the data.
        for (data, rule) in [
            (&line, BelowKnee::Continue { knee: None, cutoff: None, source: None }),
            (&table, BelowKnee::Continue { knee: Some(90.0), cutoff: None, source: None }),
            (&table, BelowKnee::Continue { knee: None, cutoff: Some(100.0), source: None }),
            (&line, BelowKnee::Cutoff { knee: Some(1e6), source: None }),
        ] {
            assert!(Properties::with_rule(data, None, &rule).is_err(), "{rule:?}");
        }
    }

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs().max(1e-300)
    }

    /// Basquin's relation read both ways: the life at σ_f′ (2N)^b is N, and the cycle form
    /// S = A N^b with A = σ_f′ 2^b is the same curve.
    #[test]
    fn the_basquin_curve_is_reproduced_exactly() {
        let f = basquin(None).fatigue;
        for n in [1.0f64, 10.0, 1e3, 1e5, 1e7, 1e9] {
            let s = 1000.0 * (2.0 * n).powf(-0.1);
            let l = life(&f, s);
            assert!(close(l.cycles, n, 1e-12) && !l.static_failure, "{n}: {l:?}");
            let a = 1000.0 * 2f64.powf(-0.1);
            assert!(close(a * n.powf(-0.1), s, 1e-14));
        }
        // At σ_f′ the life is one reversal, above it a static failure.
        assert_eq!(life(&f, 1000.0).cycles, MIN_LIFE);
        assert!(life(&f, 1500.0).static_failure && life(&f, 1500.0).cycles == MIN_LIFE);
        // No endurance limit: the curve goes on; with one, infinite at and below it.
        assert!(life(&f, 100.0).cycles.is_finite());
        let e = basquin(Some(300.0)).fatigue;
        assert_eq!(life(&e, 300.0).cycles, f64::INFINITY);
        assert_eq!(life(&e, 299.0).cycles, f64::INFINITY);
        assert!(life(&e, 301.0).cycles.is_finite());
        assert_eq!(life(&e, 0.0).cycles, f64::INFINITY);
        assert_eq!(life(&f, f64::NAN).cycles, f64::INFINITY);
    }

    /// A tabulated curve is exact at its points and a straight line between them on log-log
    /// axes: at the geometric mean of two amplitudes the life is the geometric mean of theirs.
    #[test]
    fn a_table_interpolates_on_log_log_axes() {
        let f = Fatigue {
            curve: SnCurve::Table {
                points: vec![
                    SnPoint { cycles: 1e3, amplitude: 500.0 },
                    SnPoint { cycles: 1e5, amplitude: 300.0 },
                    SnPoint { cycles: 1e7, amplitude: 200.0 },
                ],
            },
            endurance_limit: None,
        };
        for (n, s) in [(1e3, 500.0), (1e5, 300.0), (1e7, 200.0)] {
            assert!(close(life(&f, s).cycles, n, 1e-12), "{s}");
        }
        let mid = life(&f, (300.0f64 * 200.0).sqrt());
        assert!(close(mid.cycles, 1e6, 1e-12) && !mid.extrapolated, "{mid:?}");
        // Beyond the ends: the end segments extended, and said so.
        let low = life(&f, 150.0);
        let slope = (1e7f64 / 1e5).ln() / (200.0f64 / 300.0).ln();
        assert!(close(low.cycles, 1e7 * (150.0f64 / 200.0).powf(slope), 1e-12) && low.extrapolated);
        assert!(life(&f, 600.0).extrapolated);
        let with_limit = Fatigue { endurance_limit: Some(180.0), ..f };
        assert_eq!(life(&with_limit, 170.0).cycles, f64::INFINITY);
    }

    /// Gerber's safety factor is stable for a mean far below the amplitude. The textbook form
    /// n = (S_u/σ_m)² (σ_a/S_e)/2 · (√(1+x²) − 1) loses every digit when x² is below the rounding
    /// error (it gave 0 for σ_m ≤ 1e-6 σ_a, and so for the mean 5.5e-17 of a six-sample sine
    /// history); the limit as σ_m → 0 is S_e/σ_a, and as σ_a → 0 it is S_u/σ_m.
    #[test]
    fn gerber_safety_factor_is_stable_for_a_tiny_mean() {
        let f = basquin(Some(300.0));
        let n = |a: f64, m: f64| safety_factor(&f, MeanStress::Gerber, a, m).unwrap().unwrap();
        for m in [5.55e-17, 1e-12, 1e-6, 1e-5] {
            assert!(close(n(150.0, m), 2.0, 1e-9), "mean {m}: {}", n(150.0, m));
        }
        // From the closed form n = 2 S_e / (σ_a (1 + √(1 + x²))), x = 2 σ_m S_e / (S_u σ_a), at σ_m = 0.01.
        assert!(close(n(150.0, 0.01), 1.999_999_998_75, 1e-12), "{}", n(150.0, 0.01));
        // The limit of no amplitude, and a point on Gerber's parabola n σ_a/S_e + (n σ_m/S_u)² = 1.
        assert!(close(n(1e-12, 200.0), 800.0 / 200.0, 1e-9));
        let k = n(150.0, 200.0);
        assert!(close(k * 150.0 / 300.0 + (k * 200.0 / 800.0).powi(2), 1.0, 1e-14));
    }

    /// The mean stress corrections against their formulas, and the safety factor's point on each
    /// failure line: (n σ_a, n σ_m) satisfies the line's equation.
    #[test]
    fn mean_stress_corrections_follow_their_formulas() {
        let f = basquin(Some(300.0));
        let (su, sy, se) = (800.0, 600.0, 300.0);
        let (a, m) = (150.0, 200.0);
        let eq = |c| equivalent_amplitude(&f, c, a, m).unwrap().unwrap();
        assert_eq!(eq(MeanStress::Uncorrected), a);
        assert!(close(eq(MeanStress::Goodman), a / (1.0 - m / su), 1e-15));
        assert!(close(eq(MeanStress::Gerber), a / (1.0 - (m / su).powi(2)), 1e-15));
        assert!(close(eq(MeanStress::Soderberg), a / (1.0 - m / sy), 1e-15));
        // SWT: σ_max = 350, σ_ar = √(350 · 150) = √52500.
        assert!(close(eq(MeanStress::Swt), 52500.0f64.sqrt(), 1e-15));
        // Hand values: Goodman 150/0.75 = 200, Gerber 150/0.9375 = 160, Soderberg 150/(2/3) = 225.
        assert!(close(eq(MeanStress::Goodman), 200.0, 1e-14));
        assert!(close(eq(MeanStress::Gerber), 160.0, 1e-14));
        assert!(close(eq(MeanStress::Soderberg), 225.0, 1e-14));
        let n = |c| safety_factor(&f, c, a, m).unwrap().unwrap();
        assert!(close(n(MeanStress::Uncorrected), se / a, 1e-15));
        let g = n(MeanStress::Goodman);
        assert!(close(g * a / se + g * m / su, 1.0, 1e-14), "{g}");
        let s = n(MeanStress::Soderberg);
        assert!(close(s * a / se + s * m / sy, 1.0, 1e-14), "{s}");
        let p = n(MeanStress::Gerber);
        assert!(close(p * a / se + (p * m / su).powi(2), 1.0, 1e-13), "{p}");
        // Hand values: Goodman 1/(0.5 + 0.25) = 4/3; Soderberg 1/(0.5 + 1/3) = 1.2.
        assert!(close(g, 4.0 / 3.0, 1e-14) && close(s, 1.2, 1e-14));
        // SWT's safety factor: the scaled cycle reaches √(σ_max σ_a) = S_e at n = S_e/√52500.
        let w = n(MeanStress::Swt);
        assert!(close(w * w * 52500.0, se * se, 1e-14) && close(w, se / 52500.0f64.sqrt(), 1e-15), "{w}");
        // A fully reversed cycle (σ_m = 0) is read at its own amplitude, as without a correction.
        assert!(close(equivalent_amplitude(&f, MeanStress::Swt, a, 0.0).unwrap().unwrap(), a, 1e-15));
        // A cycle whose σ_max is not tensile (σ_m ≤ −σ_a) does no damage under SWT.
        assert_eq!(equivalent_amplitude(&f, MeanStress::Swt, a, -a).unwrap(), Some(0.0));
        assert_eq!(equivalent_amplitude(&f, MeanStress::Swt, a, -2.0 * a).unwrap(), Some(0.0));
        assert_eq!(safety_factor(&f, MeanStress::Swt, a, -a).unwrap(), Some(f64::INFINITY));
        // Needs no strength.
        let bare = Properties { strength: None, ..f.clone() };
        assert!(equivalent_amplitude(&bare, MeanStress::Swt, a, m).is_ok());
        // Gerber's parabola lies outside Goodman's line, Goodman outside Soderberg's.
        assert!(p > g && g > s);
        // A compressive mean is given no benefit.
        for c in [MeanStress::Goodman, MeanStress::Gerber, MeanStress::Soderberg] {
            assert_eq!(equivalent_amplitude(&f, c, a, -m).unwrap(), Some(a));
            assert!(close(safety_factor(&f, c, a, -m).unwrap().unwrap(), se / a, 1e-15));
        }
        // A mean at or past the strength: static failure.
        assert_eq!(equivalent_amplitude(&f, MeanStress::Goodman, a, su).unwrap(), None);
        assert_eq!(equivalent_amplitude(&f, MeanStress::Soderberg, a, 700.0).unwrap(), None);
        // A static mean with no amplitude: Goodman and Gerber reach S_u at n = S_u/σ_m.
        assert!(close(safety_factor(&f, MeanStress::Gerber, 0.0, 400.0).unwrap().unwrap(), 2.0, 1e-15));
        assert!(close(safety_factor(&f, MeanStress::Goodman, 0.0, 400.0).unwrap().unwrap(), 2.0, 1e-15));
        assert_eq!(safety_factor(&f, MeanStress::Goodman, 0.0, 0.0).unwrap(), Some(f64::INFINITY));
        // Missing strengths are named; no endurance limit, no safety factor.
        let bare = Properties { strength: None, ..f.clone() };
        assert!(equivalent_amplitude(&bare, MeanStress::Goodman, a, m).unwrap_err().to_string().contains("ultimate strength"));
        assert!(equivalent_amplitude(&bare, MeanStress::Soderberg, a, m).unwrap_err().to_string().contains("yield strength"));
        assert_eq!(safety_factor(&basquin(None), MeanStress::Goodman, a, m).unwrap(), None);
    }

    /// The example history of ASTM E1049-85 (2017) for rainflow counting, as widely reproduced in
    /// the open literature (the standard itself was not read; these are those counts, each redone
    /// by hand with the three-point procedure): −2, 1, −3, 5,
    /// −1, 3, −4, 4, −2 counts as half a cycle of range 3, one and a half of 4, half of 6, one of 8
    /// and half of 9.
    #[test]
    fn rainflow_counts_the_astm_e1049_example() {
        let history = [-2.0, 1.0, -3.0, 5.0, -1.0, 3.0, -4.0, 4.0, -2.0];
        let by_range = |cycles: &[Cycle]| {
            let mut out: Vec<(f64, f64)> = Vec::new();
            for c in cycles {
                match out.iter_mut().find(|(r, _)| *r == c.range) {
                    Some((_, n)) => *n += c.count,
                    None => out.push((c.range, c.count)),
                }
            }
            out.sort_by(|a, b| a.0.total_cmp(&b.0));
            out
        };
        let once = rainflow(&history);
        assert_eq!(by_range(&once), [(3.0, 0.5), (4.0, 1.5), (6.0, 0.5), (8.0, 1.0), (9.0, 0.5)]);
        // Each cycle's mean by hand: 3 from −2 to 1; 4 from 1 to −3 (half) and −1 to 3 (full); 8
        // from −3 to 5 and −4 to 4 (halves); 9 from 5 to −4; 6 from 4 to −2.
        let mut means: Vec<(f64, f64, f64)> = once.iter().map(|c| (c.range, c.mean, c.count)).collect();
        means.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        assert_eq!(means, [(3.0, -0.5, 0.5), (4.0, -1.0, 0.5), (4.0, 1.0, 1.0), (6.0, 1.0, 0.5), (8.0, 0.0, 0.5), (8.0, 1.0, 0.5), (9.0, 0.5, 0.5)]);
        // Eight reversals make four cycles.
        assert_eq!(once.iter().map(|c| c.count).sum::<f64>(), 4.0);
        // Repeated as a block (Downing & Socie's method for a repeating history, counted by hand from the largest
        // value, 5: 5, −1, 3, −4, 4, −2, 1, −3, 5): full cycles of 4 (−1 to 3), 3 (−2 to 1), 7
        // (4 to −3) and 9 (5 to −4).
        let repeated = rainflow_repeated(&history);
        assert!(repeated.iter().all(|c| c.count == 1.0), "{repeated:?}");
        assert_eq!(by_range(&repeated), [(3.0, 1.0), (4.0, 1.0), (7.0, 1.0), (9.0, 1.0)]);
    }

    /// Counting does not depend on the sign or the scale of the history (a node whose measure is
    /// negative sees the reversed history), drops non-reversals and plateaus, and closes a
    /// repeated block wherever it starts.
    #[test]
    fn rainflow_is_invariant_and_counts_every_reversal() {
        let history = [0.0, 2.0, 1.0, 1.0, 3.0, 3.5, -2.0, 0.5, -1.0, 4.0, 0.0];
        assert_eq!(reversals(&history), [0.0, 2.0, 1.0, 3.5, -2.0, 0.5, -1.0, 4.0, 0.0]);
        let once = rainflow(&history);
        let flipped: Vec<f64> = history.iter().map(|x| -2.5 * x).collect();
        let scaled = rainflow(&flipped);
        assert_eq!(once.len(), scaled.len());
        let mut a: Vec<(f64, f64)> = once.iter().map(|c| (2.5 * c.range, c.count)).collect();
        let mut b: Vec<(f64, f64)> = scaled.iter().map(|c| (c.range, c.count)).collect();
        a.sort_by(|x, y| x.0.total_cmp(&y.0));
        b.sort_by(|x, y| x.0.total_cmp(&y.0));
        for ((ra, na), (rb, nb)) in a.iter().zip(&b) {
            assert!(close(*ra, *rb, 1e-14) && na == nb);
        }
        // Once: half a cycle per reversal (9 points, 8 reversals: 4 cycles).
        assert_eq!(once.iter().map(|c| c.count).sum::<f64>(), 4.0);
        // Repeated: every cycle full, the largest range max − min, and a rotation of the block
        // counts the same.
        let r = rainflow_repeated(&history);
        assert!(r.iter().all(|c| c.count.fract() == 0.0));
        assert_eq!(r.first().map(|c| c.range), Some(6.0));
        let rotated: Vec<f64> = history[3..].iter().chain(&history[..3]).copied().collect();
        assert_eq!(rainflow_repeated(&rotated), r);
        // Nothing to count.
        assert!(rainflow(&[1.0, 1.0]).is_empty() && rainflow_repeated(&[2.0]).is_empty() && rainflow(&[]).is_empty());
        assert_eq!(rainflow(&[0.0, 1.0]), [Cycle { range: 1.0, mean: 0.5, count: 0.5 }]);
        assert_eq!(rainflow_repeated(&[0.0, 1.0]), [Cycle { range: 1.0, mean: 0.5, count: 1.0 }]);
    }

    /// Miner's sum of a two-block history against the hand calculation: n₁ cycles at ±1 and n₂ at
    /// ±0.5 times a reference stress, repeated, damage n₁/N₁ + n₂/N₂ per block.
    #[test]
    fn miner_sums_a_two_block_history() {
        let f = basquin(None);
        let (n1, n2) = (3, 5);
        let mut history = Vec::new();
        for _ in 0..n1 {
            history.extend([1.0, -1.0]);
        }
        for _ in 0..n2 {
            history.extend([0.5, -0.5]);
        }
        let cycles = rainflow_repeated(&history);
        assert_eq!(cycles, [Cycle { range: 2.0, mean: 0.0, count: 3.0 }, Cycle { range: 1.0, mean: 0.0, count: 5.0 }]);
        let m = 400.0;
        let p = assess(&f, MeanStress::Goodman, 1.0, (m, false), &cycles, (-1.0, 1.0)).unwrap();
        let big = 0.5 * (400.0f64 / 1000.0).powf(-10.0);
        let small = 0.5 * (200.0f64 / 1000.0).powf(-10.0);
        let hand = 3.0 / big + 5.0 / small;
        assert!(close(p.damage, hand, 1e-12) && close(p.life, 1.0 / hand, 1e-12), "{p:?}");
        assert_eq!((p.amplitude, p.mean, p.equivalent), (400.0, 0.0, 400.0));
        // The stress factor scales every amplitude (not the mean).
        let k = assess(&f, MeanStress::Goodman, 1.5, (m, false), &cycles, (-1.0, 1.0)).unwrap();
        let hand = 3.0 / life(&f.fatigue, 600.0).cycles + 5.0 / life(&f.fatigue, 300.0).cycles;
        assert!(close(k.damage, hand, 1e-12));
        // A constant amplitude cycle: the damage of one cycle is 1/N.
        let one = assess(&f, MeanStress::Uncorrected, 1.0, (-m, false), &[Cycle { range: 2.0, mean: 0.0, count: 1.0 }], (-1.0, 1.0)).unwrap();
        assert!(close(one.life, big, 1e-12));
        assert_eq!(one.safety_factor, None);
        // No cycles: no damage.
        assert_eq!(assess(&f, MeanStress::Goodman, 1.0, (m, false), &[], (-1.0, 1.0)).unwrap().life, f64::INFINITY);
    }

    /// The measures of simple stress states: uniaxial tension and compression keep their sign,
    /// pure shear counts as tensile, a biaxial state takes its larger principal stress.
    #[test]
    fn stress_measures_are_signed() {
        let tension = [100.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let compression = tension.map(|x| -x);
        let shear = [0.0, 0.0, 0.0, 50.0, 0.0, 0.0];
        for m in [StressMeasure::SignedVonMises, StressMeasure::MaxAbsPrincipal] {
            assert!(close(measure(m, &tension), 100.0, 1e-14));
            assert!(close(measure(m, &compression), -100.0, 1e-14));
            assert!(measure(m, &shear) > 0.0);
        }
        assert!(close(measure(StressMeasure::SignedVonMises, &shear), 50.0 * 3f64.sqrt(), 1e-12));
        assert!(close(measure(StressMeasure::MaxAbsPrincipal, &shear), 50.0, 1e-12));
        let biaxial = [-120.0, 40.0, 0.0, 0.0, 0.0, 0.0];
        assert!(close(measure(StressMeasure::MaxAbsPrincipal, &biaxial), -120.0, 1e-14));
        assert!(close(measure(StressMeasure::SignedVonMises, &biaxial), -von_mises(&biaxial), 1e-14));
    }

    /// The sign of the signed measures at pure shear does not flip with rounding: a shear of 200
    /// with a normal stress of a few rounding errors of it (±1e-13, ±5e-14) or none is tensile on
    /// both sides of the tie, so the damage from zero load is the same on both (it was 11.5 times
    /// longer for a compressive tie under Goodman, and SWT gave none); a state that is plainly
    /// compressive-dominant (σ_xx = −2 against τ = 200) reads compressive, and so does one only
    /// 1e-6 past the tie, which is a physical difference and not noise.
    #[test]
    fn the_sign_of_a_signed_measure_is_stable_at_pure_shear() {
        let f = basquin(None);
        let stress = |sxx: f64| [sxx, 0.0, 0.0, 200.0, 0.0, 0.0];
        let from_zero = [Cycle { range: 1.0, mean: 0.5, count: 1.0 }];
        let damage = |sxx: f64, m: StressMeasure, c: MeanStress| {
            let v = measure(m, &stress(sxx));
            (v, assess(&f, c, 1.0, (v, sign_tie(&stress(sxx))), &from_zero, (0.0, 1.0)).unwrap().damage)
        };
        for m in [StressMeasure::SignedVonMises, StressMeasure::MaxAbsPrincipal] {
            for c in [MeanStress::Goodman, MeanStress::Swt] {
                let reference = damage(0.0, m, c);
                assert!(reference.0 > 0.0 && reference.1 > 0.0, "{m:?} {c:?}: {reference:?}");
                for sxx in [1e-13, -1e-13, 5e-14, -5e-14] {
                    let got = damage(sxx, m, c);
                    assert!(got.0 > 0.0 && close(got.1, reference.1, 1e-9), "{m:?} {c:?} {sxx}: {got:?} against {reference:?}");
                }
                assert!(damage(-1e-6, m, c).0 < 0.0, "{m:?} {c:?}: 1e-6 past the tie is a different state");
                assert!(damage(-2.0, m, c).0 < 0.0, "{m:?} {c:?}: plainly compressive");
            }
        }
        // An all-compressive state is compressive however close its two largest principal stresses.
        assert!(measure(StressMeasure::SignedVonMises, &[-200.0, -199.9, 0.0, 0.0, 0.0, 0.0]) < 0.0);
    }

    /// A static overload needs no cycle: a constant load whose mean is past the ultimate strength
    /// is a static failure (life 0, safety factor below 1), and so is a cycle that peaks there.
    /// The stress factor scales the mean as well as the amplitude.
    #[test]
    fn a_static_overload_and_a_peak_at_the_strength_are_failures() {
        let f = basquin(Some(300.0));
        // No cycles (max = min): a mean of 1000 against S_u = 800.
        let p = assess(&f, MeanStress::Goodman, 1.0, (1000.0, false), &[], (1.0, 1.0)).unwrap();
        assert!(p.static_failure && p.life == 0.0 && p.damage >= 2.0, "{p:?}");
        assert!(close(p.safety_factor.unwrap(), 0.8, 1e-15), "{p:?}");
        // Without an endurance limit there is no safety factor against one, and the strength over the
        // peak is still reported; just under the strength is no failure.
        let p = assess(&basquin(None), MeanStress::Swt, 1.0, (800.0, false), &[], (1.0, 1.0)).unwrap();
        assert!(p.static_failure && p.safety_factor.is_none() && p.strength_factor == Some(1.0), "{p:?}");
        assert!(!assess(&f, MeanStress::Goodman, 1.0, (799.0, false), &[], (1.0, 1.0)).unwrap().static_failure);
        // σ_a = 900, σ_m = 100 (peak 1000, past S_u = 800), whatever the correction.
        for corr in [MeanStress::Uncorrected, MeanStress::Goodman, MeanStress::Gerber, MeanStress::Soderberg, MeanStress::Swt] {
            let c = [Cycle { range: 2.0, mean: 1.0 / 9.0, count: 1.0 }];
            let p = assess(&f, corr, 1.0, (900.0, false), &c, (-1.0 + 1.0 / 9.0, 1.0 + 1.0 / 9.0)).unwrap();
            assert!(p.static_failure && p.life == 0.0, "{corr:?}: {p:?}");
        }
        // Peak below the strength: no static failure, a finite life.
        let c = [Cycle { range: 2.0, mean: 0.0, count: 1.0 }];
        let ok = assess(&f, MeanStress::Goodman, 1.0, (350.0, false), &c, (-1.0, 1.0)).unwrap();
        assert!(!ok.static_failure && ok.life > 0.0 && ok.life.is_finite(), "{ok:?}");
        // The shortest life is shown at half a cycle, not at minus infinity.
        let failed = assess(&f, MeanStress::Goodman, 1.0, (1000.0, false), &[], (1.0, 1.0)).unwrap();
        assert!(close(failed.log10_life(), 0.5f64.log10(), 1e-15));
        // The stress factor multiplies amplitude and mean alike: R = 0 at 200, factor 2, Goodman:
        // σ_a = σ_m = 200, σ_ar = 200 / (1 − 200/800) = 266.67 (amplitude only gave 228.6).
        let r0 = [Cycle { range: 1.0, mean: 0.5, count: 1.0 }];
        let k = assess(&f, MeanStress::Goodman, 2.0, (200.0, false), &r0, (0.0, 1.0)).unwrap();
        assert!((k.mean - 200.0).abs() < 1e-12 && (k.amplitude - 200.0).abs() < 1e-12, "{k:?}");
        assert!(close(k.equivalent, 200.0 / 0.75, 1e-14), "{k:?}");
    }

    /// Pure shear reversed is pure shear: a pulse from zero load does the same damage whichever way
    /// it acts, under every correction, and its peak is checked the same. A state off the tie keeps
    /// its sign.
    #[test]
    fn a_load_and_its_reverse_are_the_same_at_pure_shear() {
        let f = basquin(Some(50.0));
        let shear = [0.0, 0.0, 0.0, 200.0, 0.0, 0.0];
        assert!(sign_tie(&shear) && sign_tie(&shear.map(|x| -x)));
        assert!(!sign_tie(&[200.0, 0.0, 0.0, 0.0, 0.0, 0.0]) && !sign_tie(&[-1e-6, 0.0, 0.0, 200.0, 0.0, 0.0]) && !sign_tie(&[0.0; 6]));
        let pulse = |to: f64| ([Cycle { range: 1.0, mean: 0.5 * to, count: 1.0 }], (to.min(0.0), to.max(0.0)));
        for measure_of in [StressMeasure::SignedVonMises, StressMeasure::MaxAbsPrincipal] {
            let m = measure(measure_of, &shear);
            for c in [MeanStress::Uncorrected, MeanStress::Goodman, MeanStress::Gerber, MeanStress::Soderberg, MeanStress::Swt] {
                let of = |to: f64, k: f64, tie: bool| {
                    let (cycles, extent) = pulse(to);
                    assess(&f, c, k, (m, tie), &cycles, extent).unwrap()
                };
                let (forward, back) = (of(1.0, 1.0, true), of(-1.0, 1.0, true));
                assert_eq!(forward, back, "{measure_of:?} {c:?}");
                assert!(forward.damage > 0.0 && forward.mean > 0.0, "{measure_of:?} {c:?}: {forward:?}");
                assert!(of(-1.0, 5.0, true).static_failure, "the peak past the strength is found for a negative factor");
                assert!(of(-1.0, 1.0, false).mean < 0.0, "off the tie the sign stays");
            }
        }
    }

    /// A static failure in half a cycle (a history counted once) has the damage of one found any
    /// other way, at least 2.
    #[test]
    fn a_static_failure_in_half_a_cycle_has_the_full_damage() {
        let f = Properties { strength: None, ..basquin(None) };
        let p = assess(&f, MeanStress::Uncorrected, 1.0, (4000.0, false), &rainflow(&[0.0, 1.0]), (0.0, 1.0)).unwrap();
        assert!(p.static_failure && p.damage == 2.0 && p.life == 0.0, "{p:?}");
    }

    /// A monotonic run is one range however small its steps, and a table with two points a rounding
    /// error or two apart still interpolates between their lives.
    #[test]
    fn tiny_steps_and_close_table_points_keep_their_digits() {
        assert_eq!(reversals(&[0.0, 1e-170, 2e-170]), [0.0, 2e-170]);
        assert_eq!(reversals(&[0.0, -1e-170, -2e-170, 1e-170]), [0.0, -2e-170, 1e-170]);
        let (hi, lo) = (650_000_000.0f64, 649_999_999.999_999_8f64);
        let mid = 649_999_999.999_999_9f64;
        assert!(hi > mid && mid > lo, "three neighbouring numbers");
        let curve = SnCurve::Table { points: vec![SnPoint { cycles: 1e3, amplitude: hi }, SnPoint { cycles: 1e6, amplitude: lo }] };
        let f = Fatigue { curve, endurance_limit: None };
        assert!(close(life(&f, mid).cycles, 1e3 * 1e3f64.sqrt(), 1e-6), "{:?}", life(&f, mid));
    }

    /// A steady load (R = 1: no cycle survives the counting) is read as a cycle of no amplitude at
    /// its mean: no damage, and the safety factor and the static check of the correction at that
    /// mean. Each correction's result is the limit of a cycle at the same mean whose amplitude
    /// vanishes. At a mean of 400 (S_u = 800, S_y = 600, S_e = 300): Goodman and Gerber
    /// S_u/σ_m = 2, Soderberg S_y/σ_m = 1.5, no correction and SWT infinite. At 700 Soderberg's mean
    /// is past S_y, a static failure with or without the vanishing cycle; Goodman's is not.
    #[test]
    fn a_steady_load_is_read_as_a_cycle_of_no_amplitude() {
        let f = basquin(Some(300.0));
        let all = [MeanStress::Uncorrected, MeanStress::Goodman, MeanStress::Gerber, MeanStress::Soderberg, MeanStress::Swt];
        let steady = |c: MeanStress, m: f64| assess(&f, c, 1.0, (m, false), &[], (1.0, 1.0)).unwrap();
        let tiny = |c: MeanStress, m: f64, e: f64| {
            assess(&f, c, 1.0, (m, false), &[Cycle { range: 2.0 * e, mean: 1.0, count: 1.0 }], (1.0 - e, 1.0 + e)).unwrap()
        };
        for (c, n) in all.into_iter().zip([f64::INFINITY, 2.0, 2.0, 1.5, f64::INFINITY]) {
            let p = steady(c, 400.0);
            assert!(p.damage == 0.0 && p.life == f64::INFINITY && !p.static_failure, "{c:?}: {p:?}");
            assert_eq!((p.amplitude, p.mean, p.equivalent), (0.0, 400.0, 0.0), "{c:?}");
            let got = p.safety_factor.unwrap();
            assert!(if n.is_finite() { close(got, n, 1e-15) } else { got == n }, "{c:?}: {got} against {n}");
            for e in [1e-6, 1e-9, 1e-12] {
                let q = tiny(c, 400.0, e);
                let near = q.safety_factor.unwrap();
                // Infinite: S_e/σ_a without a correction, S_e/√(σ_max σ_a) with SWT, both unbounded.
                assert!(if n.is_finite() { close(near, n, 10.0 * e) } else { near > 0.5 / e.sqrt() }, "{c:?} {e}: {near} against {n}");
                assert!(q.damage == 0.0 && !q.static_failure, "{c:?} {e}: {q:?}");
            }
            // Past S_y and below S_u: Soderberg's mean is a static failure, steady or not.
            let (p, q) = (steady(c, 700.0), tiny(c, 700.0, 1e-9));
            assert_eq!(p.static_failure, c == MeanStress::Soderberg, "{c:?}: {p:?}");
            assert_eq!(p.static_failure, q.static_failure, "{c:?}: {p:?} against {q:?}");
            if p.static_failure {
                assert!(p.life == 0.0 && p.damage == 2.0 && q.life == 0.0, "{c:?}: {p:?}");
                assert!(close(p.safety_factor.unwrap(), 600.0 / 700.0, 1e-15) && p.equivalent == f64::INFINITY, "{c:?}: {p:?}");
            }
        }
        // A compressive steady mean has no tensile mean to correct: infinite under every correction.
        for c in all {
            assert_eq!(steady(c, -400.0).safety_factor, Some(f64::INFINITY), "{c:?}");
        }
        // The stress factor scales the steady mean, and pure shear reads it as tensile whichever way
        // the load acts.
        let p = assess(&f, MeanStress::Goodman, 2.0, (100.0, true), &[], (-1.0, -1.0)).unwrap();
        assert!(close(p.safety_factor.unwrap(), 4.0, 1e-15) && p.mean == 200.0, "{p:?}");
        // Without an endurance limit there is no safety factor, and still no damage.
        let p = assess(&basquin(None), MeanStress::Goodman, 1.0, (400.0, false), &[], (1.0, 1.0)).unwrap();
        assert!(p.safety_factor.is_none() && p.damage == 0.0 && p.life == f64::INFINITY, "{p:?}");
    }

    /// The life shown on a log scale is the life itself, one below half a block included: three
    /// cycles of 0.605 cycles' life each ([−1, 1, −1, 1, −1, 1] times 100 against σ_f′ = 110,
    /// b = −0.5, N = ½ (100/110)^(−2)) give 0.2017 blocks, log₁₀ −0.695, not the half-cycle floor
    /// of a static failure (−0.301).
    #[test]
    fn a_life_below_half_a_block_is_shown_as_it_is() {
        let f = Properties {
            fatigue: Fatigue { curve: SnCurve::Basquin { coefficient: 110.0, exponent: -0.5 }, endurance_limit: None },
            strength: None,
            knee: None,
        };
        let cycles = rainflow_repeated(&[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0]);
        assert_eq!(cycles, [Cycle { range: 2.0, mean: 0.0, count: 3.0 }]);
        let p = assess(&f, MeanStress::Uncorrected, 1.0, (100.0, false), &cycles, (-1.0, 1.0)).unwrap();
        let n = 0.5 * 1.1f64.powi(2);
        assert!(!p.static_failure && close(p.life, n / 3.0, 1e-14), "{p:?}");
        assert!(close(p.log10_life(), (n / 3.0).log10(), 1e-14), "{}", p.log10_life());
        assert!(p.log10_life() < MIN_LIFE.log10());
        // A static failure is still shown at the shortest life, and an infinite life stays infinite.
        let failed = Point { life: 0.0, static_failure: true, ..p };
        assert_eq!(failed.log10_life(), MIN_LIFE.log10());
        assert_eq!(Point { life: f64::INFINITY, damage: 0.0, ..p }.log10_life(), f64::INFINITY);
    }

    /// Static failures and hostile numbers give a defined result, never a panic or NaN damage.
    #[test]
    fn static_failures_and_hostile_values_stay_defined() {
        let f = basquin(Some(300.0));
        let p = assess(&f, MeanStress::Goodman, 1.0, (900.0, false), &[Cycle { range: 1.0, mean: 1.0, count: 1.0 }], (0.5, 1.5)).unwrap();
        assert!(p.static_failure && p.damage == 2.0 && p.life == 0.0 && p.equivalent == f64::INFINITY, "{p:?}");
        let reversed = [Cycle { range: 2.0, mean: 0.0, count: 1.0 }];
        for m in [f64::NAN, f64::INFINITY, -f64::INFINITY] {
            assert!(assess(&f, MeanStress::Uncorrected, 1.0, (m, false), &reversed, (-1.0, 1.0)).is_err(), "{m}");
        }
        let huge = assess(&f, MeanStress::Uncorrected, 1.0, (1e300, false), &reversed, (-1.0, 1.0)).unwrap();
        assert!(huge.static_failure && huge.damage == 2.0, "{huge:?}");
        assert!(assess(&basquin(None), MeanStress::Soderberg, 1.0, (1.0, false), &[], (-1.0, 1.0)).is_ok());
        let bare = Properties { strength: None, ..basquin(None) };
        assert!(assess(&bare, MeanStress::Soderberg, 1.0, (1.0, false), &[], (-1.0, 1.0)).is_err(), "checked even without cycles");
    }

    /// Rows alike are added up the same whatever their order: a large count put first no longer
    /// absorbs the half cycles that follow it (1e15 + 0.5 × 99 990 gave 1e16 in input order).
    #[test]
    fn combine_sums_equal_rows_independently_of_their_order() {
        let row = |count: f64| Cycle { range: 2.0, mean: 0.0, count };
        let mut big_first: Vec<Cycle> = (0..10).map(|_| row(1e15)).collect();
        big_first.extend((0..99_990).map(|_| row(0.5)));
        let mut small_first = big_first.clone();
        small_first.reverse();
        let total = |cycles: Vec<Cycle>| combine(cycles).iter().map(|c| c.count).sum::<f64>();
        // The half cycles are kept: the total is the ten large counts plus 49 995, rounded to the
        // doubles near 1e16 (two units apart there), the same in either order.
        assert_eq!(total(big_first), 1.0000000000049996e16);
        assert_eq!(total(small_first), 1.0000000000049996e16);
    }
}
