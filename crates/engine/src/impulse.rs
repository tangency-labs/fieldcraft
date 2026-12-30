//! The impulse a force history carries, and what is left of it on another time grid.
//!
//! A history of the contact force on a body is known in one of three ways: the **impulse** each
//! interval delivers, the **mean force** over each interval, or the force **sampled** at instants.
//! The three are not interchangeable. An impulse or a mean says nothing of the force inside its
//! interval, so splitting an interval needs an assumption (a uniform force) that the caller makes
//! by name; samples need a rule for the time between them.
//!
//! With the force `F(t)` acting at a fixed point `p`, and a free couple `M(t)`, both in fixed axes,
//! the linear impulse and the angular impulse about a fixed origin `o` are
//!
//! `J = ∫ F dt`, `H = ∫ ((p − o) × F + M) dt = (p − o) × J + ∫ M dt`
//!
//! (J. Peraire, S. Widnall, *Dynamics*, MIT OpenCourseWare 16.07, Fall 2009, lecture notes on
//! impulse and angular impulse). Every history becomes a list of segments on which the force is
//! linear in time, so the integrals over any part of a segment are exact: the trapezoid for `J`,
//! Simpson's rule for the first moment `∫ t F dt`, a quadratic. An interval of the target grid
//! gets the integral over what it overlaps; its mean force is that over its length, given only
//! when the history covers the whole of it. What a history does not cover is unknown, not zero.
//!
//! Equal impulses do not mean an equal response: a mean force has no peak, and moves the pulse's
//! centroid `∫ t F dt / ∫ F dt` within its interval.

use fieldcraft_fem::frame::{cross, dot, sub};

/// Most intervals or samples of a history, and most intervals of the grid it is averaged on.
pub const MAX_INTERVALS: usize = 10_000;

/// How far a force may lean from the pulse's direction, as a share of its size, for the pulse to
/// count as one-directional: the round-off of a direction typed with a double's digits.
const PARALLEL: f64 = 1e-10;

/// A force and a couple (`[fx, fy, fz, mx, my, mz]`), or their impulses.
pub type Wrench = [f64; 6];

/// Part of a history, on which the force and the couple are linear in time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Segment {
    pub start: f64,
    pub end: f64,
    /// The force and couple at the start and at the end.
    pub force: [Wrench; 2],
    /// The impulse of the whole segment (as given, for a history of impulses).
    pub impulse: Wrench,
}

impl Segment {
    /// A uniform force that delivers `impulse` between two instants.
    pub fn of_impulse(start: f64, end: f64, impulse: Wrench) -> Segment {
        let f = impulse.map(|j| j / (end - start));
        Segment { start, end, force: [f, f], impulse }
    }

    /// A force running straight from `a` to `b` (a mean force: `a` twice).
    pub fn of_force(start: f64, end: f64, a: Wrench, b: Wrench) -> Segment {
        Segment { start, end, force: [a, b], impulse: add(&a, &b, 1.0).map(|f| 0.5 * f * (end - start)) }
    }

    fn at(&self, t: f64) -> Wrench {
        let x = (t - self.start) / (self.end - self.start);
        let [a, b] = &self.force;
        std::array::from_fn(|i| a[i] + (b[i] - a[i]) * x)
    }

    /// The impulse and the first moment `∫ t F dt` between `from` and `to`, or `None` when the
    /// segment has no part there.
    fn between(&self, from: f64, to: f64) -> Option<(Wrench, Wrench)> {
        let (a, b) = (self.start.max(from), self.end.min(to));
        if !(b > a) {
            return None;
        }
        let (fa, fb, middle) = (self.at(a), self.at(b), 0.5 * (a + b));
        let fm = self.at(middle);
        let impulse = if a == self.start && b == self.end { self.impulse } else { std::array::from_fn(|i| 0.5 * (fa[i] + fb[i]) * (b - a)) };
        let moment = std::array::from_fn(|i| (b - a) / 6.0 * (a * fa[i] + 4.0 * middle * fm[i] + b * fb[i]));
        Some((impulse, moment))
    }
}

/// `a + k b`.
fn add(a: &Wrench, b: &Wrench, k: f64) -> Wrench {
    std::array::from_fn(|i| a[i] + k * b[i])
}

/// The linear impulse and the angular impulse about an origin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Impulse {
    pub linear: [f64; 3],
    pub angular: [f64; 3],
}

impl Impulse {
    /// Of the force's and the couple's impulse, the force `arm` = p − o from the origin.
    fn new(w: &Wrench, arm: [f64; 3]) -> Impulse {
        let [x, y, z, mx, my, mz] = *w;
        let turn = cross(arm, [x, y, z]);
        Impulse { linear: [x, y, z], angular: [turn[0] + mx, turn[1] + my, turn[2] + mz] }
    }

    /// This one less `other`.
    pub fn less(&self, other: &Impulse) -> Impulse {
        Impulse { linear: sub(self.linear, other.linear), angular: sub(self.angular, other.angular) }
    }

    /// Over the time `dt`: a mean force, and its mean moment about the origin.
    fn over(&self, dt: f64) -> Impulse {
        Impulse { linear: self.linear.map(|v| v / dt), angular: self.angular.map(|v| v / dt) }
    }

    fn is_finite(&self) -> bool {
        self.linear.iter().chain(&self.angular).all(|v| v.is_finite())
    }
}

/// One interval of the target grid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    pub start: f64,
    pub end: f64,
    /// The impulse the history delivers in it, as far as it covers it.
    pub impulse: Impulse,
    /// The mean force and moment about the origin (`linear`, `angular`), when the history covers
    /// the whole interval.
    pub mean: Option<Impulse>,
}

/// A history averaged on a grid.
#[derive(Debug, Clone, PartialEq)]
pub struct Averaged {
    pub cells: Vec<Cell>,
    /// The impulse of the known mean forces.
    pub total: Impulse,
    /// The history's impulse outside the grid.
    pub outside: Impulse,
    /// The time centroid of the mean forces (see [`Checked::centroid`]).
    pub centroid: Option<f64>,
}

/// What [`check`] finds.
#[derive(Debug, Clone, PartialEq)]
pub struct Checked {
    /// The time looked at: the grid's, else the history's.
    pub range: [f64; 2],
    /// The history's impulse in it.
    pub total: Impulse,
    /// The parts of it the history does not cover.
    pub gaps: Vec<[f64; 2]>,
    /// `∫ t F dt / ∫ F dt`, for a history that covers the range with a force along one
    /// direction; `None` otherwise, or when the force inside an interval is not known.
    pub centroid: Option<f64>,
    pub averaged: Option<Averaged>,
}

/// Two instants this close, the round-off of times up to `largest`, are the same.
fn same_instant(largest: f64) -> f64 {
    8.0 * f64::EPSILON * largest
}

/// The impulse of `history` about an origin `arm` = p − o from the force's point, and what is left
/// of it averaged on `grid` (rising instants, when given). `split`: whether the force inside a
/// segment is known, so a grid boundary may cut it.
pub fn check(history: &[Segment], arm: [f64; 3], grid: Option<&[f64]>, split: bool) -> Result<Checked, String> {
    let (Some(first), Some(last)) = (history.first(), history.last()) else {
        return Err("a history has at least one interval".into());
    };
    let times = history.iter().flat_map(|s| [s.start, s.end]).chain(grid.unwrap_or_default().iter().copied());
    let same = same_instant(times.fold(0.0, |m: f64, t| m.max(t.abs())));
    for (i, s) in history.iter().enumerate() {
        if !(s.start.is_finite() && s.end.is_finite() && s.end - s.start > same) {
            return Err(format!("interval {} must end after it starts", i + 1));
        }
        if !s.impulse.iter().chain(s.force.iter().flatten()).all(|v| v.is_finite()) {
            return Err(format!("interval {}: the force it gives is not a finite number", i + 1));
        }
    }
    for (i, w) in history.windows(2).enumerate() {
        if let [a, b] = w
            && b.start < a.end - same
        {
            return Err(format!("interval {} starts before interval {} ends: intervals are in time order and do not overlap", i + 2, i + 1));
        }
    }
    let range = match grid {
        None => [first.start, last.end],
        Some(g) => {
            let ends = grid_ends(g)?;
            if !split {
                refuse_cuts(history, g, same)?;
            }
            ends
        }
    };
    let mut gaps = Vec::new();
    let mut covered = range[0];
    for s in history.iter().filter(|s| s.end > range[0] && s.start < range[1]) {
        if s.start > covered + same {
            gaps.push([covered, s.start]);
        }
        covered = covered.max(s.end);
    }
    if range[1] > covered + same {
        gaps.push([covered, range[1]]);
    }
    let (sum, moment) = integral(history, range[0], range[1]);
    let total = Impulse::new(&sum, arm);
    let direction = if gaps.is_empty() { direction(history, range, &sum) } else { None };
    let along = |w: &Wrench, d: [f64; 3]| dot([w[0], w[1], w[2]], d);
    let centroid = direction.filter(|_| split).map(|d| along(&moment, d) / along(&sum, d)).filter(|t| t.is_finite());

    let averaged = match grid {
        None => None,
        Some(g) => {
            let (mut kept, mut first_moment, mut cells) = ([0.0; 6], [0.0; 6], Vec::with_capacity(g.len().saturating_sub(1)));
            // Segments and gaps are in time order, so each cell starts looking where the last ended.
            let (mut from, mut gap) = (0, 0);
            for w in g.windows(2) {
                let [a, b] = *w else { continue };
                while history.get(from).is_some_and(|s| s.end <= a) {
                    from += 1;
                }
                while gaps.get(gap).is_some_and(|g| g[1] <= a + same) {
                    gap += 1;
                }
                let (j, _) = integral(history.get(from..).unwrap_or_default(), a, b);
                let impulse = Impulse::new(&j, arm);
                let complete = gaps.get(gap).is_none_or(|g| g[0] >= b - same);
                if complete {
                    kept = add(&kept, &j, 1.0);
                    first_moment = add(&first_moment, &j, 0.5 * (a + b));
                }
                cells.push(Cell { start: a, end: b, impulse, mean: complete.then(|| impulse.over(b - a)) });
            }
            let (before, _) = integral(history, f64::NEG_INFINITY, range[0]);
            let (after, _) = integral(history, range[1], f64::INFINITY);
            Some(Averaged {
                cells,
                total: Impulse::new(&kept, arm),
                outside: Impulse::new(&add(&before, &after, 1.0), arm),
                centroid: direction.map(|d| along(&first_moment, d) / along(&kept, d)).filter(|t| t.is_finite()),
            })
        }
    };
    let finite = averaged.as_ref().is_none_or(|a| {
        a.total.is_finite() && a.outside.is_finite() && a.cells.iter().all(|c| c.impulse.is_finite() && c.mean.is_none_or(|m| m.is_finite()))
    });
    if !(finite && total.is_finite()) {
        return Err("the history's impulse is not a finite number".into());
    }
    Ok(Checked { range, total, gaps, centroid, averaged })
}

/// The first and the last boundary of a grid: two or more, rising by more than their round-off.
pub fn grid_ends(grid: &[f64]) -> Result<[f64; 2], String> {
    let (Some(&a), Some(&b)) = (grid.first(), grid.last().filter(|_| grid.len() >= 2)) else {
        return Err("a grid has at least two boundaries".into());
    };
    let same = same_instant(a.abs().max(b.abs()));
    if !grid.iter().all(|t| t.is_finite()) || grid.windows(2).any(|w| matches!(w, [a, b] if !(b - a > same))) {
        return Err("the grid's boundaries must rise".into());
    }
    Ok([a, b])
}

/// Refuse a grid with a boundary inside an interval whose force over time is not known.
fn refuse_cuts(history: &[Segment], grid: &[f64], same: f64) -> Result<(), String> {
    for &t in grid {
        let i = history.partition_point(|s| s.end <= t + same);
        if history.get(i).is_some_and(|s| s.start < t - same) {
            return Err(format!(
                "a grid boundary falls inside interval {}, whose force over time is not known: set `assume_uniform` to share it by duration, or move the boundary to an interval's end",
                i + 1
            ));
        }
    }
    Ok(())
}

/// The impulse and the first moment of the history between two instants.
fn integral(history: &[Segment], from: f64, to: f64) -> (Wrench, Wrench) {
    history
        .iter()
        .take_while(|s| s.start < to)
        .filter_map(|s| s.between(from, to))
        .fold(([0.0; 6], [0.0; 6]), |(j, m), (dj, dm)| (add(&j, &dj, 1.0), add(&m, &dm, 1.0)))
}

/// The unit direction the force keeps over the range, `None` when it has none or leaves it.
fn direction(history: &[Segment], range: [f64; 2], sum: &Wrench) -> Option<[f64; 3]> {
    let total = [sum[0], sum[1], sum[2]];
    let size = dot(total, total).sqrt();
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    let d = total.map(|v| v / size);
    // Each segment is tested at the ends of its part inside the range, not at its own ends.
    let kept = history
        .iter()
        .filter(|s| s.end > range[0] && s.start < range[1])
        .flat_map(|s| {
            let (a, b) = (s.start.max(range[0]), s.end.min(range[1]));
            [s.at(a), s.at(b)]
        })
        .all(|w| {
            let f = [w[0], w[1], w[2]];
            let along = dot(f, d);
            let off = sub(f, d.map(|v| v * along));
            let allowed = PARALLEL * dot(f, f).sqrt();
            along >= -allowed && dot(off, off).sqrt() <= allowed
        });
    kept.then_some(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn y(j: f64) -> Wrench {
        [0.0, j, 0.0, 0.0, 0.0, 0.0]
    }

    /// 2 N·s along +Y over 0–1 ms and 3 N·s over 1–4 ms.
    fn stop() -> Vec<Segment> {
        vec![Segment::of_impulse(0.0, 1e-3, y(2.0)), Segment::of_impulse(1e-3, 4e-3, y(3.0))]
    }

    const ARM: [f64; 3] = [0.2, 0.0, 0.0];

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(1e-3)
    }

    /// The check of issue #2180: the totals survive the coarser grid, the mean forces are 1500 and
    /// 1000 N, and the force's centroid moves from 1.7 to 1.8 ms.
    #[test]
    fn averaging_keeps_the_impulse_and_moves_the_centroid() {
        let c = check(&stop(), ARM, Some(&[0.0, 2e-3, 4e-3]), true).unwrap();
        let a = c.averaged.unwrap();
        let mean: Vec<f64> = a.cells.iter().map(|c| c.mean.unwrap().linear[1]).collect();
        assert!(close(mean[0], 1500.0) && close(mean[1], 1000.0), "{mean:?}");
        for t in [c.total, a.total] {
            assert!(close(t.linear[1], 5.0) && close(t.angular[2], 1.0), "{t:?}");
            assert_eq!([t.linear[0], t.linear[2], t.angular[0], t.angular[1]], [0.0; 4]);
        }
        assert!(close(c.centroid.unwrap(), 1.7e-3) && close(a.centroid.unwrap(), 1.8e-3), "{:?} {:?}", c.centroid, a.centroid);
        assert!(c.gaps.is_empty());
        assert_eq!(a.outside.linear, [0.0; 3]);
        // About the application point the force has no moment; a free couple stays.
        assert_eq!(check(&stop(), [0.0; 3], None, true).unwrap().total.angular, [0.0; 3]);
        let couple = [Segment::of_impulse(0.0, 1e-3, [0.0, 2.0, 0.0, 0.0, 0.0, 0.5])];
        assert!(close(check(&couple, ARM, None, true).unwrap().total.angular[2], 0.9));
    }

    #[test]
    fn what_is_not_covered_is_unknown() {
        let c = check(&stop()[..1], ARM, Some(&[0.0, 5e-4, 2e-3, 4e-3]), true).unwrap();
        assert_eq!(c.gaps, vec![[1e-3, 4e-3]]);
        let a = c.averaged.unwrap();
        // The first interval is covered, the second in part, the last not at all.
        assert!(close(a.cells[0].mean.unwrap().linear[1], 2000.0));
        assert!(a.cells[1].mean.is_none() && close(a.cells[1].impulse.linear[1], 1.0));
        assert!(a.cells[2].mean.is_none() && a.cells[2].impulse.linear == [0.0; 3]);
        assert!(close(c.total.linear[1], 2.0) && close(a.total.linear[1], 1.0));
        assert_eq!((c.centroid, a.centroid), (None, None));
        // A gap inside, and a history beyond the grid.
        let gap = [Segment::of_impulse(0.0, 1.0, y(1.0)), Segment::of_impulse(2.0, 3.0, y(1.0))];
        assert_eq!(check(&gap, ARM, None, true).unwrap().gaps, vec![[1.0, 2.0]]);
        let c = check(&stop(), ARM, Some(&[1e-3, 4e-3]), false).unwrap();
        assert!(close(c.averaged.unwrap().outside.linear[1], 2.0) && close(c.total.linear[1], 3.0));
        assert_eq!(c.centroid, None, "the force inside an interval is not known");
    }

    #[test]
    fn an_interval_is_split_only_by_assumption() {
        let e = check(&stop(), ARM, Some(&[0.0, 2e-3, 4e-3]), false).unwrap_err();
        assert!(e.contains("interval 2") && e.contains("assume_uniform"), "{e}");
        // Boundaries on the intervals' ends cut nothing, to round-off.
        let c = check(&stop(), ARM, Some(&[0.0, 1e-3 * (1.0 + f64::EPSILON), 4e-3]), false).unwrap();
        assert!(c.averaged.unwrap().cells.iter().all(|c| c.mean.is_some()));
    }

    /// A half wave of straight lines: 0 to 100 N and back over 2 s. The trapezoid is exact, and
    /// the centroid is the middle.
    #[test]
    fn linear_segments_integrate_exactly() {
        let ramp = [Segment::of_force(0.0, 1.0, y(0.0), y(100.0)), Segment::of_force(1.0, 2.0, y(100.0), y(0.0))];
        let c = check(&ramp, ARM, Some(&[0.0, 0.5, 2.0]), true).unwrap();
        let a = c.averaged.unwrap();
        assert!(close(c.total.linear[1], 100.0) && close(c.centroid.unwrap(), 1.0));
        assert!(close(a.cells[0].mean.unwrap().linear[1], 25.0) && close(a.cells[1].mean.unwrap().linear[1], 87.5 / 1.5));
        // 12.5 N·s at 0.25 s and 87.5 at 1.25 s.
        assert!(close(a.centroid.unwrap(), 1.125));
    }

    #[test]
    fn a_pulse_that_turns_has_no_centroid() {
        let turns = [Segment::of_impulse(0.0, 1.0, y(2.0)), Segment::of_impulse(1.0, 2.0, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0])];
        assert_eq!(check(&turns, ARM, None, true).unwrap().centroid, None);
        let reverses = [Segment::of_impulse(0.0, 1.0, y(2.0)), Segment::of_impulse(1.0, 2.0, y(-1.0))];
        assert_eq!(check(&reverses, ARM, None, true).unwrap().centroid, None);
        let slanted = [Segment::of_impulse(0.0, 1.0, [0.1, 0.2, 0.3, 0.0, 0.0, 0.0]), Segment::of_impulse(1.0, 2.0, [0.3, 0.6, 0.9, 0.0, 0.0, 0.0])];
        assert!(close(check(&slanted, ARM, None, true).unwrap().centroid.unwrap(), 1.25));
        assert_eq!(check(&[Segment::of_impulse(0.0, 1.0, y(0.0))], ARM, None, true).unwrap().centroid, None);
    }

    #[test]
    fn bad_histories_are_refused() {
        let refused = |h: &[Segment], g: Option<&[f64]>, says: &str| {
            let e = check(h, ARM, g, true).unwrap_err();
            assert!(e.contains(says), "{e}");
        };
        refused(&[], None, "at least one");
        refused(&[Segment::of_impulse(1.0, 1.0, y(1.0))], None, "after it starts");
        refused(&[Segment::of_impulse(2.0, 1.0, y(1.0))], None, "after it starts");
        refused(&[Segment::of_impulse(f64::NAN, 1.0, y(1.0))], None, "after it starts");
        refused(&[Segment::of_impulse(0.0, 1.0, y(f64::INFINITY))], None, "finite");
        refused(&[Segment::of_impulse(0.0, 2.0, y(1.0)), Segment::of_impulse(1.0, 3.0, y(1.0))], None, "overlap");
        refused(&[Segment::of_impulse(2.0, 3.0, y(1.0)), Segment::of_impulse(0.0, 1.0, y(1.0))], None, "time order");
        refused(&[Segment::of_force(0.0, 1.0, y(1e308), y(1e308)), Segment::of_force(1.0, 2.0, y(1e308), y(1e308))], None, "finite");
        refused(&stop(), Some(&[0.0]), "two boundaries");
        refused(&stop(), Some(&[0.0, 0.0]), "rise");
        refused(&stop(), Some(&[0.0, f64::NAN]), "rise");
    }
}
