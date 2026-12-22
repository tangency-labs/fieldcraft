//! The nearest point on a curve's polyline, without comparing every segment.
//!
//! Remeshing and smoothing put every curve vertex back on its curve many times over; scanning a
//! rim of `n` segments for each of its vertices is quadratic. [`Segments`] keeps a binary tree of
//! bounding boxes over runs of consecutive segments (neighbours along a polyline are neighbours in
//! space, so the runs need no sorting) and looks only where a box is as near as the best so far.
//! The answer is the one the scan gives, bit for bit: the nearest segment, the first of them when
//! several are equally near.

use super::{Curve, P};
use crate::tet::geometry::closest_on_segment;
use crate::vec3::{dist, norm};

/// Segments per leaf of the tree.
const LEAF: usize = 8;
/// How much the computed closest point may lie outside its segment's box, relative to the
/// coordinates: `a + t (b − a)` takes three roundings.
const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// The box of no segment.
const EMPTY: (P, P) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);

/// The boxes over a [`Curve`]'s segments.
#[derive(Debug, Clone, Default)]
pub(super) struct Segments {
    /// Node 1 is the root, node `i` has children `2i` and `2i + 1`, and the last `leaves` nodes
    /// are the leaves: leaf `k` holds the segments from `LEAF · k`.
    boxes: Vec<(P, P)>,
    leaves: usize,
}

/// The nearest point found so far.
struct Best {
    distance: f64,
    segment: usize,
    point: P,
}

fn union(a: (P, P), b: (P, P)) -> (P, P) {
    (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k])))
}

/// Segment `i` of `curve` (a closed curve's last one joins its ends).
fn segment(curve: &Curve, i: usize) -> Option<(P, P)> {
    let pts = &curve.points;
    let count = if curve.closed { pts.len() } else { pts.len().saturating_sub(1) };
    if i >= count {
        return None;
    }
    Some((*pts.get(i)?, *pts.get((i + 1) % pts.len())?))
}

impl Segments {
    pub(super) fn new(curve: &Curve) -> Segments {
        let leaves = curve.points.len().div_ceil(LEAF).next_power_of_two();
        let mut boxes = vec![EMPTY; 2 * leaves];
        for (k, slot) in boxes.iter_mut().skip(leaves).enumerate() {
            for (a, b) in (LEAF * k..LEAF * (k + 1)).map_while(|i| segment(curve, i)) {
                let r = ROUNDING * a.iter().chain(&b).fold(0.0f64, |m, x| m.max(x.abs()));
                let ends = union((a, a), (b, b));
                *slot = union(*slot, (ends.0.map(|x| x - r), ends.1.map(|x| x + r)));
            }
        }
        for i in (1..leaves).rev() {
            if let (Some(&a), Some(&b)) = (boxes.get(2 * i), boxes.get(2 * i + 1))
                && let Some(slot) = boxes.get_mut(i)
            {
                *slot = union(a, b);
            }
        }
        Segments { boxes, leaves }
    }

    /// The point of `curve` (the one these boxes are of) nearest `p`; `p` when it has no segment.
    pub(super) fn nearest(&self, curve: &Curve, p: P) -> P {
        let mut best = Best { distance: f64::INFINITY, segment: 0, point: p };
        self.visit(1, curve, p, &mut best);
        best.point
    }

    /// Whether a segment of `curve` (the one these boxes are of) lies within `reach` of `p`; false
    /// for a curve with no segment.
    pub(super) fn within(&self, curve: &Curve, p: P, reach: f64) -> bool {
        self.bound(1, p) <= reach && dist(p, self.nearest(curve, p)) <= reach
    }

    /// No segment under `node` is nearer `p` than this; infinite for an empty node.
    fn bound(&self, node: usize, p: P) -> f64 {
        let &(lo, hi) = self.boxes.get(node).unwrap_or(&EMPTY);
        let d: P = std::array::from_fn(|k| (lo[k] - p[k]).max(p[k] - hi[k]).max(0.0));
        // The norm's own roundings taken off, so the bound is never above the distance computed.
        norm(d) * (1.0 - 8.0 * f64::EPSILON)
    }

    /// Look under `node` (the depth is the tree's, at most the bits of an index).
    fn visit(&self, node: usize, curve: &Curve, p: P, best: &mut Best) {
        // As near as the best still counts: it may hold an earlier segment.
        let bound = self.bound(node, p);
        if !(bound.is_finite() && bound <= best.distance) {
            return;
        }
        if node >= self.leaves {
            let first = LEAF * (node - self.leaves);
            for i in first..first + LEAF {
                let Some((a, b)) = segment(curve, i) else { break };
                let q = closest_on_segment(p, a, b);
                let d = dist(p, q);
                if d < best.distance || (d == best.distance && i < best.segment) {
                    *best = Best { distance: d, segment: i, point: q };
                }
            }
            return;
        }
        let (a, b) = (2 * node, 2 * node + 1);
        let (near, far) = if self.bound(b, p) < self.bound(a, p) { (b, a) } else { (a, b) };
        self.visit(near, curve, p, best);
        self.visit(far, curve, p, best);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every segment compared, the first of the nearest kept.
    fn scan(curve: &Curve, p: P) -> P {
        let mut best = (f64::INFINITY, p);
        for (a, b) in (0..).map_while(|i| segment(curve, i)) {
            let q = closest_on_segment(p, a, b);
            if dist(p, q) < best.0 {
                best = (dist(p, q), q);
            }
        }
        best.1
    }

    fn same(curve: &Curve, queries: &[P]) {
        let index = Segments::new(curve);
        for &p in queries {
            let (a, b) = (index.nearest(curve, p), scan(curve, p));
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "{p:?}: {a:?}, the scan {b:?}");
        }
    }

    #[test]
    fn the_nearest_point_is_the_scan_s_bit_for_bit() {
        // Polylines of every small size and a long one, open and closed, that cross themselves,
        // with points repeated; and queries on them, near them and far off.
        let mut seed = 1u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (seed >> 40) as f64 / (1u64 << 24) as f64 - 0.5
        };
        for n in (0..40).chain([500]) {
            let mut x = [1000.0, -3.0, 0.0];
            let mut points: Vec<P> = Vec::new();
            for k in 0..n {
                if k % 7 != 3 {
                    x = x.map(|c| c + next());
                }
                points.push(x);
            }
            let mut queries: Vec<P> = points.clone();
            queries.extend(points.windows(2).map(|w| crate::vec3::mid(w[0], w[1])));
            queries.extend(points.iter().map(|p| p.map(|c| c + next())).collect::<Vec<_>>());
            queries.extend([[0.0; 3], [1e6, 1e6, -1e6]]);
            for closed in [false, true] {
                same(&Curve { faces: Vec::new(), points: points.clone(), closed }, &queries);
            }
        }
    }

    #[test]
    fn equally_near_segments_give_the_first() {
        // A square about the origin: its four sides are equally near, and so are two at a corner.
        let points = [[1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [-1.0, -1.0, 0.0]];
        // The same square many times over spreads the ties over several leaves.
        let points: Vec<P> = points.iter().cycle().take(4 * 25).copied().collect();
        let curve = Curve { faces: Vec::new(), points, closed: true };
        same(&curve, &[[0.0; 3], [0.0, 0.0, 5.0], [2.0, 2.0, 0.0], [-0.5, 0.5, 0.0]]);
        assert_eq!(Segments::new(&curve).nearest(&curve, [0.0; 3]), [1.0, 0.0, 0.0]);
    }

    #[test]
    fn a_point_that_is_no_number_stays() {
        let curve = Curve { faces: Vec::new(), points: vec![[0.0; 3], [1.0, 0.0, 0.0]], closed: false };
        assert!(Segments::new(&curve).nearest(&curve, [f64::NAN; 3])[0].is_nan());
    }
}
