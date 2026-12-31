//! Reproducible random samples of independent, bounded inputs.
//!
//! **The generator** is counter-based SplitMix64: sample `id` of an input is output number `id` of
//! the SplitMix64 stream (G. L. Steele Jr., D. Lea and C. H. Flood, "Fast splittable pseudorandom
//! number generators", OOPSLA 2014, 453–472) whose start is mixed from the seed and the input's
//! name. A value therefore depends on the seed, the name and the id alone: more samples, another
//! order of solving or another input beside it change none of the ones already drawn.
//!
//! **The distributions** are drawn by inversion, x = F⁻¹(u) (L. Devroye, *Non-Uniform Random
//! Variate Generation*, Springer 1986, §II.2), u from the stream's upper 52 bits, strictly
//! between 0 and 1.

use serde::Deserialize;

use crate::{EngineError, Result};

/// The generator and the version of what is drawn from it: a change to any value drawn changes it.
pub(super) const GENERATOR: &str = "splitmix64-inversion/1";

/// SplitMix64's increment, the odd integer nearest 2⁶⁴ / φ (Steele, Lea and Flood §4).
const GAMMA: u64 = 0x9e37_79b9_7f4a_7c15;

/// SplitMix64's output function.
fn mix(z: u64) -> u64 {
    let z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The start of an input's stream.
fn start(seed: u64, name: &str) -> u64 {
    name.bytes().fold(mix(seed.wrapping_add(GAMMA)), |h, b| mix(h.wrapping_add(GAMMA) ^ u64::from(b)))
}

/// u of sample `id`, strictly between 0 and 1: 52 bits and a half, which 53 hold exactly.
fn uniform(start: u64, id: u64) -> f64 {
    let bits = mix(start.wrapping_add(id.wrapping_mul(GAMMA))) >> 12;
    (bits as f64 + 0.5) / (1u64 << 52) as f64
}

#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub(super) enum Distribution {
    Uniform {
        low: f64,
        high: f64,
    },
    Triangular {
        low: f64,
        mode: f64,
        high: f64,
    },
    /// A normal distribution cut to its bounds and scaled back to one.
    Normal {
        mean: f64,
        deviation: f64,
        low: f64,
        high: f64,
    },
}

/// The halvings that reach neighbouring numbers from any finite bounds: the width starts below
/// 2^1024, and the spacing of numbers near zero is 2^-1074.
const NORMAL_HALVINGS: usize = 2200;

/// A value's standard score, (x − mean) / deviation, divided before the subtraction so that bounds
/// far apart do not overflow.
fn standard(x: f64, mean: f64, deviation: f64) -> f64 {
    x / deviation - mean / deviation
}

/// The probability a standard normal variable has between `a` and `b`, a ≤ b, taken from the tail
/// the two are in so that it does not cancel.
fn normal_between(a: f64, b: f64) -> f64 {
    let tail = |z: f64| 0.5 * libm::erfc(z * std::f64::consts::FRAC_1_SQRT_2);
    if a > 0.0 { tail(a) - tail(b) } else { tail(-b) - tail(-a) }
}

impl Distribution {
    pub(super) fn bounds(&self) -> (f64, f64) {
        match *self {
            Distribution::Uniform { low, high } | Distribution::Triangular { low, high, .. } | Distribution::Normal { low, high, .. } => (low, high),
        }
    }

    /// Why the distribution cannot be drawn from, naming the parameter.
    fn problem(&self) -> Option<(&'static str, &'static str)> {
        let (low, high) = self.bounds();
        if !(low.is_finite() && high.is_finite() && (high - low).is_finite()) {
            return Some(("high", "the bounds must be finite numbers"));
        }
        if low >= high {
            return Some(("high", "must be above `low`"));
        }
        match *self {
            Distribution::Triangular { mode, .. } if !(low..=high).contains(&mode) => Some(("mode", "must lie within the bounds")),
            Distribution::Normal { deviation, .. } if !(deviation.is_finite() && deviation > 0.0) => Some(("deviation", "must be above zero")),
            Distribution::Normal { mean, .. } if !mean.is_finite() => Some(("mean", "must be a finite number")),
            Distribution::Normal { mean, deviation, .. } => {
                let mass = normal_between(standard(low, mean, deviation), standard(high, mean, deviation));
                (!(mass.is_finite() && mass > 0.0)).then_some(("mean", "is so far from the bounds that nothing falls between them"))
            }
            _ => None,
        }
    }

    /// F⁻¹(u), within the bounds.
    fn at(&self, u: f64) -> f64 {
        let (low, high) = self.bounds();
        let x = match *self {
            Distribution::Uniform { .. } => low + u * (high - low),
            Distribution::Triangular { mode, .. } => {
                let (width, rise) = (high - low, mode - low);
                if u * width < rise { low + (u * rise).sqrt() * width.sqrt() } else { high - ((1.0 - u) * (high - mode)).sqrt() * width.sqrt() }
            }
            // By bisection down to neighbouring numbers: F rises throughout.
            Distribution::Normal { mean, deviation, .. } => {
                let z = |x: f64| standard(x, mean, deviation);
                let wanted = u * normal_between(z(low), z(high));
                let (mut below, mut above) = (low, high);
                for _ in 0..NORMAL_HALVINGS {
                    let middle = below + 0.5 * (above - below);
                    if middle <= below || middle >= above {
                        break;
                    }
                    if normal_between(z(low), z(middle)) < wanted { below = middle } else { above = middle }
                }
                above
            }
        };
        x.clamp(low, high)
    }
}

/// One uncertain input.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Input {
    pub(super) name: String,
    /// The unit its numbers are in, kept beside them as it was given.
    #[serde(default)]
    pub(super) unit: String,
    pub(super) distribution: Distribution,
}

/// A checked random sample: what every one of its values follows from.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Sample {
    pub(super) seed: u64,
    pub(super) count: usize,
    pub(super) inputs: Vec<Input>,
}

/// The most samples, inputs and values (samples × inputs) of a study.
pub(super) const MAX_SAMPLES: usize = 100_000;
pub(super) const MAX_INPUTS: usize = 20;
const MAX_VALUES: usize = 500_000;
/// The longest input name or unit, in characters.
const MAX_TEXT: usize = 64;
/// The largest seed: JSON readers that keep numbers as doubles hold every integer up to it.
pub(super) const MAX_SEED: u64 = (1 << 53) - 1;

impl Sample {
    /// Checks the parts; `path` is where they stand in the command's parameters.
    pub(super) fn new(path: &str, seed: u64, count: usize, inputs: Vec<Input>) -> Result<Sample> {
        if seed > MAX_SEED {
            return Err(EngineError::invalid(format!("{path}seed"), format!("is at most {MAX_SEED}")));
        }
        if count == 0 || count > MAX_SAMPLES {
            return Err(EngineError::invalid(format!("{path}count"), format!("is from 1 to {MAX_SAMPLES}")));
        }
        if inputs.is_empty() || inputs.len() > MAX_INPUTS {
            return Err(EngineError::invalid(format!("{path}inputs"), format!("holds 1 to {MAX_INPUTS} inputs")));
        }
        if count.saturating_mul(inputs.len()) > MAX_VALUES {
            return Err(EngineError::invalid(
                format!("{path}count"),
                format!("{count} samples of {} inputs are over {MAX_VALUES} values", inputs.len()),
            ));
        }
        for (i, input) in inputs.iter().enumerate() {
            let at = |key: &str| format!("{path}inputs/{i}/{key}");
            for (key, text) in [("name", &input.name), ("unit", &input.unit)] {
                if text.chars().count() > MAX_TEXT || text.chars().any(|c| c.is_control() || c == ',' || c == '"') {
                    return Err(EngineError::invalid(at(key), format!("is at most {MAX_TEXT} characters, without commas, quotes or line ends")));
                }
            }
            if input.name.trim().is_empty() {
                return Err(EngineError::invalid(at("name"), "is empty"));
            }
            if inputs.iter().take(i).any(|other| other.name == input.name) {
                return Err(EngineError::invalid(at("name"), format!("`{}` is given twice; the inputs are independent", input.name)));
            }
            if let Some((key, why)) = input.distribution.problem() {
                return Err(EngineError::invalid(at(&format!("distribution/{key}")), why));
            }
        }
        Ok(Sample { seed, count, inputs })
    }

    /// The inputs' values of every sample, ids 1 to `count` in order.
    pub(super) fn rows(&self) -> impl Iterator<Item = (u64, Vec<f64>)> + '_ {
        let starts: Vec<u64> = self.inputs.iter().map(|i| start(self.seed, &i.name)).collect();
        (1..=self.count as u64).map(move |id| (id, self.inputs.iter().zip(&starts).map(|(i, s)| i.distribution.at(uniform(*s, id))).collect()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first outputs of SplitMix64 from the state 0, as its reference generator gives them.
    #[test]
    fn the_stream_is_splitmix64() {
        assert_eq!([1u64, 2, 3].map(|i| mix(i.wrapping_mul(GAMMA))), [0xe220_a839_7b1d_cdaf, 0x6e78_9e6a_a1b9_65f4, 0x06c4_5d18_8009_454f]);
    }

    /// The Kolmogorov–Smirnov distance of 10 000 values from their distribution stays below its
    /// 0.1 % critical value, 1.95 / √n (N. Smirnov, *Ann. Math. Stat.* 19(2):279–281, 1948).
    #[test]
    fn the_values_follow_their_distributions() {
        let n = 10_000;
        let normal = Distribution::Normal { mean: 1.0, deviation: 2.0, low: 0.0, high: 4.0 };
        let triangular = Distribution::Triangular { low: 0.0, mode: 1.0, high: 4.0 };
        let cumulative: [(Distribution, Box<dyn Fn(f64) -> f64>); 3] = [
            (Distribution::Uniform { low: 0.0, high: 4.0 }, Box::new(|x| x / 4.0)),
            (triangular, Box::new(|x| if x < 1.0 { x * x / 4.0 } else { 1.0 - (4.0 - x) * (4.0 - x) / 12.0 })),
            (normal, Box::new(|x| normal_between(-0.5, (x - 1.0) / 2.0) / normal_between(-0.5, 1.5))),
        ];
        for (distribution, cdf) in cumulative {
            let sample = Sample::new("", 7, n, vec![Input { name: "x".into(), unit: String::new(), distribution }]).unwrap();
            let mut x: Vec<f64> = sample.rows().map(|(_, v)| v[0]).collect();
            x.sort_by(f64::total_cmp);
            let distance = x
                .iter()
                .enumerate()
                .map(|(i, x)| {
                    let f = cdf(*x);
                    (f - i as f64 / n as f64).abs().max(((i + 1) as f64 / n as f64 - f).abs())
                })
                .fold(0.0, f64::max);
            assert!(distance < 1.95 / (n as f64).sqrt(), "{distribution:?}: {distance}");
            assert!(x[0] >= 0.0 && x[n - 1] <= 4.0);
        }
    }

    /// Two inputs of one distribution are not the same numbers, nor related.
    #[test]
    fn inputs_are_independent_of_each_other() {
        let input = |name: &str| Input { name: name.into(), unit: String::new(), distribution: Distribution::Uniform { low: -1.0, high: 1.0 } };
        let n = 10_000;
        let sample = Sample::new("", 7, n, vec![input("a"), input("b")]).unwrap();
        // The correlation of independent uniforms has the deviation 1/√n; four of them.
        let correlation = 3.0 * sample.rows().map(|(_, v)| v[0] * v[1]).sum::<f64>() / n as f64;
        assert!(correlation.abs() < 4.0 / (n as f64).sqrt(), "{correlation}");
    }

    /// A range far out in a normal tail is still drawn from, by its own share of the tail.
    #[test]
    fn a_far_tail_is_drawn_from() {
        let tail = Distribution::Normal { mean: 0.0, deviation: 1.0, low: 10.0, high: 11.0 };
        assert!(tail.problem().is_none());
        let median = tail.at(0.5);
        assert!((normal_between(10.0, median) / normal_between(10.0, 11.0) - 0.5).abs() < 1e-9 && median < 10.1, "{median}");
        assert!(Distribution::Normal { mean: 0.0, deviation: 1.0, low: 100.0, high: 101.0 }.problem().is_some());
    }
}
