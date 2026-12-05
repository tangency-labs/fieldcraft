//! Static (stateless) shaping of axis values: dead zone, response curve, dominant axis.

use crate::DominantAxis;

/// Largest dead zone the shaping functions honour, as a fraction of full scale. Wider values are
/// clamped to it (the same range [`Settings`](crate::Settings) allows), so the rescale divisor
/// `1 - dz` never comes near zero.
pub const MAX_DEAD_ZONE: f64 = 0.5;

/// The dead-zone width actually used: non-finite is no dead zone (like a non-finite `curve` in
/// [`response_curve`]), the rest is clamped to `[0, MAX_DEAD_ZONE]`.
fn clean_width(dz: f64) -> f64 {
    if dz.is_finite() { dz.clamp(0.0, MAX_DEAD_ZONE) } else { 0.0 }
}

/// One-dimensional dead zone with rescale: values inside `+-dz` become 0 and the rest is mapped so
/// the output is continuous at the edge (0 at `|v| = dz`) and still reaches 1 at `|v| = 1`.
///
/// Odd-symmetric and monotone. This is [`radial_dead_zone`] for a single axis. Non-finite `v`
/// gives 0; a hostile `dz` is sanitised (non-finite is 0, the rest is clamped to
/// `[0, `[`MAX_DEAD_ZONE`]`]`), so the result is always finite and exactly 0 at rest.
pub fn dead_zone(v: f64, dz: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    let dz = clean_width(dz);
    let a = v.abs();
    if a <= dz {
        return 0.0;
    }
    // Clamped so the largest finite inputs stay finite (the division can only grow them).
    ((a - dz) / (1.0 - dz)).min(f64::MAX).copysign(v)
}

/// Radial dead zone for one group of three axes (translation or rotation): with `m = |v|`, the group is exactly zero while `m <= dz`, and
/// otherwise every component is scaled by `(m - dz) / (1 - dz) / m`.
///
/// So the dead zone is a sphere, not a cube: a diagonal deflection of magnitude above `dz` moves
/// even when each component is inside it, and the direction of the deflection is kept (no bending
/// toward the axes). The magnitude follows [`dead_zone`] exactly, so the output is continuous at
/// the edge, reaches magnitude 1 at `m = 1`, is exactly 0 at rest and is odd-symmetric
/// (`f(-v) = -f(v)`). A deflection along a single axis gives bit-for-bit the [`dead_zone`] value.
/// Non-finite components count as 0; `dz` is sanitised as in [`dead_zone`].
pub fn radial_dead_zone(v: [f64; 3], dz: f64) -> [f64; 3] {
    let v = v.map(|x| if x.is_finite() { x } else { 0.0 });
    let nonzero = v.iter().filter(|x| **x != 0.0).count();
    if nonzero <= 1 {
        return v.map(|x| dead_zone(x, dz));
    }
    // The norm is `big * r` with `r` in [1, sqrt 3]; it is never formed, so huge finite values
    // can overflow neither the squares nor the norm.
    let dz = clean_width(dz);
    let big = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let r = v.iter().map(|x| (x / big) * (x / big)).sum::<f64>().sqrt();
    // m <= dz, and the gain (m - dz) / (1 - dz) / m = (1 - dz / m) / (1 - dz).
    let dz_over_m = dz / big / r;
    if dz_over_m >= 1.0 {
        return [0.0; 3];
    }
    let k = (1.0 - dz_over_m) / (1.0 - dz);
    v.map(|x| (x * k).clamp(-f64::MAX, f64::MAX))
}

/// Response curve from linear (`curve = 0`) to cubic (`curve = 1`):
/// `f(x) = (1 - curve) |x| + curve |x|^3` with the sign of `x`.
///
/// Odd-symmetric, monotone, `f(0) = 0` and `f(+-1) = +-1`. A cubic gives fine control for small
/// deflections and full speed at the end of the travel. The result is limited to
/// `+-`[`MAX_AXIS`](crate::MAX_AXIS). Non-finite `x` gives 0; `curve` is clamped to `[0, 1]`.
pub fn response_curve(x: f64, curve: f64) -> f64 {
    if !x.is_finite() {
        return 0.0;
    }
    let c = if curve.is_finite() { curve.clamp(0.0, 1.0) } else { 0.0 };
    let a = x.abs();
    (((1.0 - c) * a + c * a * a * a).min(crate::MAX_AXIS)).copysign(x)
}

/// Smooth 0..1 gain that is 0 below `0.6 * thr`, 1 above `min(1.2 * thr, 1)` and a smoothstep in
/// between. Continuous, so switching dominance never makes the output jump.
fn soft_gain(ratio: f64, thr: f64) -> f64 {
    let lo = 0.6 * thr;
    let hi = (1.2 * thr).min(1.0);
    if ratio >= hi {
        1.0
    } else if ratio <= lo {
        0.0
    } else {
        let t = (ratio - lo) / (hi - lo);
        t * t * (3.0 - 2.0 * t)
    }
}

fn norm3(v: &[f64]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn soft_group(v: &mut [f64], thr: f64) {
    let m = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if m > 0.0 {
        for x in v.iter_mut() {
            *x *= soft_gain(x.abs() / m, thr);
        }
    }
}

/// Dominant-axis filtering of `[tx, ty, tz, rx, ry, rz]` (dead zone already applied).
///
/// * `Off`: unchanged.
/// * `Soft`: the weaker of the two groups (translation, rotation) is attenuated by how far it
///   is below the stronger one, then inside each group axes weaker than the strongest axis of
///   the group are attenuated the same way. `thr` is the ratio around which attenuation starts
///   (see `soft_gain`). Smooth, so there is no jitter at the threshold.
/// * `Strongest`: only the single largest axis survives (ties: the first in order).
pub(crate) fn apply_dominance(v: &mut [f64; 6], mode: DominantAxis, thr: f64) {
    match mode {
        DominantAxis::Off => {}
        DominantAxis::Strongest => {
            let mut best = 0;
            for i in 1..6 {
                if v[i].abs() > v[best].abs() {
                    best = i;
                }
            }
            for (i, x) in v.iter_mut().enumerate() {
                if i != best {
                    *x = 0.0;
                }
            }
        }
        DominantAxis::Soft => {
            let (mt, mr) = (norm3(&v[0..3]), norm3(&v[3..6]));
            let m = mt.max(mr);
            if m <= 0.0 {
                return;
            }
            let (gt, gr) = (soft_gain(mt / m, thr), soft_gain(mr / m, thr));
            for x in &mut v[0..3] {
                *x *= gt;
            }
            for x in &mut v[3..6] {
                *x *= gr;
            }
            soft_group(&mut v[0..3], thr);
            soft_group(&mut v[3..6], thr);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_largest_finite_inputs_stay_finite() {
        for dz in [0.0, 0.05, 0.5] {
            assert!(dead_zone(f64::MAX, dz).is_finite() && dead_zone(-f64::MAX, dz) < 0.0);
            let r = radial_dead_zone([f64::MAX, f64::MAX, -f64::MAX], dz);
            assert!(r.iter().all(|x| x.is_finite()), "{r:?}");
            assert!(r[0] > 0.0 && r[2] < 0.0, "moves, direction kept: {r:?}");
        }
        // Ordinary inputs are unchanged by the rewrite of the gain: inside stays 0, the edge is 0.
        assert_eq!(radial_dead_zone([0.03, 0.03, 0.0], 0.05), [0.0; 3]);
        let e = radial_dead_zone([0.6, 0.8, 0.0], 0.5);
        assert!((e[0] - 0.6).abs() < 1e-15 && (e[1] - 0.8).abs() < 1e-15, "magnitude 1 stays 1: {e:?}");
    }

    #[test]
    fn dead_zone_is_continuous_at_the_edge_and_reaches_one() {
        let dz = 0.05;
        assert_eq!(dead_zone(0.05, dz), 0.0);
        assert!(dead_zone(0.05 + 1e-9, dz) < 1e-8);
        assert!((dead_zone(1.0, dz) - 1.0).abs() < 1e-15);
        assert_eq!(dead_zone(-0.04, dz), 0.0);
        assert_eq!(dead_zone(f64::NAN, dz), 0.0);
        assert_eq!(dead_zone(f64::INFINITY, dz), 0.0);
    }

    #[test]
    fn dead_zone_is_odd_and_monotone() {
        let mut last = f64::NEG_INFINITY;
        for i in -1500..=1500 {
            let v = f64::from(i) / 1000.0;
            let y = dead_zone(v, 0.08);
            assert!(y >= last);
            assert_eq!(dead_zone(-v, 0.08), -y);
            last = y;
        }
    }

    #[test]
    fn hostile_dead_zone_width_is_sanitised() {
        assert_eq!(dead_zone(0.5, f64::NAN), 0.5);
        assert_eq!(dead_zone(0.0, -0.1), 0.0);
        assert_eq!(dead_zone(0.3, -0.1), 0.3);
        assert!(dead_zone(2.0, 1.0).is_finite());
        assert_eq!(dead_zone(2.0, 1.0), dead_zone(2.0, MAX_DEAD_ZONE));
        assert!(dead_zone(0.5, f64::INFINITY).is_finite());
        assert_eq!(radial_dead_zone([0.5, 0.5, 0.0], f64::NAN), [0.5, 0.5, 0.0]);
        assert!(radial_dead_zone([2.0, 2.0, 2.0], 1.0).iter().all(|x| x.is_finite()));
    }

    #[test]
    fn radial_dead_zone_is_a_sphere_that_keeps_direction() {
        let dz = 0.05;
        // Each component inside, magnitude outside: moves.
        let out = radial_dead_zone([0.04, 0.04, 0.0], dz);
        assert!(out[0] > 0.0 && out[1] > 0.0 && out[2] == 0.0);
        // Magnitude inside: exact zero.
        assert_eq!(radial_dead_zone([0.025, -0.025, 0.025], dz), [0.0; 3]);
        // Direction kept.
        let out = radial_dead_zone([0.5, 0.1, 0.0], dz);
        assert!((out[0] / out[1] - 5.0).abs() < 1e-12);
        // Magnitude follows the 1-D curve and is continuous at the edge.
        let v = [0.6, -0.48, 0.0]; // |v| = 0.768...
        let m = (0.6f64 * 0.6 + 0.48 * 0.48).sqrt();
        let out = radial_dead_zone(v, dz);
        let om = (out[0] * out[0] + out[1] * out[1]).sqrt();
        assert!((om - dead_zone(m, dz)).abs() < 1e-12);
        let e = dz / 2f64.sqrt();
        assert!(radial_dead_zone([e + 1e-12, e + 1e-12, 0.0], dz).iter().all(|x| x.abs() < 1e-9));
        // Single axis: bit-identical to the 1-D dead zone.
        for x in [-1.5, -0.7, 0.051, 0.3, 1.0] {
            assert_eq!(radial_dead_zone([0.0, x, 0.0], dz), [0.0, dead_zone(x, dz), 0.0]);
        }
        // Odd, finite on hostile input.
        let a = radial_dead_zone([0.3, -0.2, 0.9], dz);
        assert_eq!(radial_dead_zone([-0.3, 0.2, -0.9], dz), a.map(|x| -x));
        assert!(radial_dead_zone([1e300, -1e300, f64::NAN], dz).iter().all(|x| x.is_finite()));
    }

    #[test]
    fn curve_endpoints_monotone_and_odd() {
        for c in [0.0, 0.25, 0.4, 1.0] {
            assert_eq!(response_curve(0.0, c), 0.0);
            assert!((response_curve(1.0, c) - 1.0).abs() < 1e-15);
            assert!((response_curve(-1.0, c) + 1.0).abs() < 1e-15);
            let mut last = f64::NEG_INFINITY;
            for i in -1500..=1500 {
                let x = f64::from(i) / 1000.0;
                let y = response_curve(x, c);
                assert!(y >= last, "c={c} x={x}");
                assert_eq!(response_curve(-x, c), -y);
                assert!(y.abs() <= crate::MAX_AXIS);
                last = y;
            }
        }
        assert_eq!(response_curve(0.5, 0.0), 0.5);
        assert!((response_curve(0.5, 1.0) - 0.125).abs() < 1e-15);
        assert_eq!(response_curve(f64::NAN, 0.5), 0.0);
    }

    #[test]
    fn strongest_keeps_one_axis() {
        let mut v = [0.2, -0.9, 0.4, 0.1, 0.0, 0.3];
        apply_dominance(&mut v, DominantAxis::Strongest, 0.5);
        assert_eq!(v, [0.0, -0.9, 0.0, 0.0, 0.0, 0.0]);
    }

    #[test]
    fn soft_cuts_a_measured_leak_but_keeps_a_diagonal() {
        // Forward push with a 44 % leak into z (the reference traces show 38 to 68 %): the leak is attenuated.
        let mut v = [0.0, 0.9, 0.4, 0.0, 0.0, 0.0];
        apply_dominance(&mut v, DominantAxis::Soft, 0.5);
        assert_eq!(v[1], 0.9);
        assert!(v[2] < 0.4 * 0.5, "leak {}", v[2]);
        // A deliberate diagonal pan is kept whole.
        let mut d = [0.7, 0.0, 0.7, 0.0, 0.0, 0.0];
        apply_dominance(&mut d, DominantAxis::Soft, 0.5);
        assert_eq!(d, [0.7, 0.0, 0.7, 0.0, 0.0, 0.0]);
        // A weak rotation next to a strong translation is dropped; a comparable one is kept.
        let mut w = [0.8, 0.0, 0.0, 0.2, 0.0, 0.0];
        apply_dominance(&mut w, DominantAxis::Soft, 0.5);
        assert_eq!(w[3], 0.0);
        let mut k = [0.8, 0.0, 0.0, 0.7, 0.0, 0.0];
        apply_dominance(&mut k, DominantAxis::Soft, 0.5);
        assert_eq!(k[3], 0.7);
    }

    #[test]
    fn soft_gain_is_continuous_and_monotone() {
        let mut last = 0.0;
        for i in 0..=1000 {
            let g = soft_gain(f64::from(i) / 1000.0, 0.5);
            assert!(g >= last && (0.0..=1.0).contains(&g));
            assert!(g - last < 0.02);
            last = g;
        }
        assert_eq!(last, 1.0);
    }

    #[test]
    fn dominance_on_rest_is_rest() {
        for m in [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest] {
            let mut v = [0.0; 6];
            apply_dominance(&mut v, m, 0.5);
            assert_eq!(v, [0.0; 6]);
        }
    }
}
