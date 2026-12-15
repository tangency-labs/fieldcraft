//! The scheme a swept section's region gets, and the interval constraints the scheme needs, so
//! that the counts the interval assignment gives suit the shell mesher, which meshes the region
//! ([`super::section::shell_region`]) and plans its blocks itself:
//!
//! - **Mapped**: one loop with four corners (vertex classification by interior angle, as in
//!   submapping: Whiteley, White, Benzley, Blacker, *Two and three-quarter dimensional meshing
//!   facilitators*, Engineering with Computers 12:144–154, 1996): opposite sides equal.
//! - **Triangle**: one loop with three corners: the counts of the triangle primitive of midpoint
//!   subdivision (Tam and Armstrong, *2D finite element mesh generation by medial axis
//!   subdivision*, Advances in Engineering Software 13(5–6):313–324, 1991; Li, Armstrong, McKeag,
//!   *Quad mesh generation for k-sided faces and hex mesh generation for trivalent polyhedra*,
//!   Finite Elements in Analysis and Design 26(4):279–301, 1997): the loop's count even and each
//!   side shorter than the other two together.
//! - **Annulus**: two smooth loops (no corners), one inside the other: equal counts.
//! - **Disk**: one smooth loop (no corners): a multiple of four, for an O-grid.
//! - **Free**: anything else: even loops.

use std::f64::consts::PI;

use super::interval::Intervals;

type Q = [f64; 2];

/// How close (radians) an interior angle must come to a classification threshold to count as on
/// it. Exact geometry lands on the thresholds (an O-grid's 45° cuts meet straight sides at
/// exactly 135°), and the computed angle is then rounded either way by the last bits of its
/// points: those differ between platforms' `sin`/`cos` and between tessellations, and the
/// scheme must not (#556). An angle within this of a threshold is taken as exactly on it, and
/// on a threshold is smooth, neither a corner nor reflex: that keeps the slot's intended O-grid.
pub(crate) const ANGLE_TOLERANCE: f64 = 1e-9; // unit-factors: an angle in radians

/// The turn (degrees) past which a section's boundary has a corner, as the shell mesher measures
/// it on the region it meshes: 180° less [`is_corner`]'s 135°.
pub(crate) const CORNER_TURN: f64 = 45.0; // degrees

/// A corner: an interior angle clearly below 135° (exactly 135° is not one).
pub(crate) fn is_corner(angle: f64) -> bool {
    angle < 0.75 * PI - ANGLE_TOLERANCE
}

/// A reflex turn no mapped or triangle region can take: clearly above 225°.
pub(crate) fn is_reflex(angle: f64) -> bool {
    angle > 1.25 * PI + ANGLE_TOLERANCE
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Scheme {
    /// Corner positions (curve uses) in the single loop.
    Mapped([usize; 4]),
    /// Corner positions (curve uses) in the single loop.
    Triangle([usize; 3]),
    Annulus,
    Disk,
    Free,
}

/// The interior angle at every curve end of a loop, given each curve use's oriented polyline
/// (with the loop counter-clockwise when `ccw`).
fn angles(lp: &[Vec<Q>], ccw: bool) -> Option<Vec<f64>> {
    let n = lp.len();
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let prev = lp.get((k + n - 1) % n)?;
        let next = lp.get(k)?;
        let (a, o, b) = (*prev.get(prev.len().checked_sub(2)?)?, *next.first()?, *next.get(1)?);
        let (u, v) = ([o[0] - a[0], o[1] - a[1]], [b[0] - o[0], b[1] - o[1]]);
        let turn = crate::vec3::atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1]);
        out.push(PI - if ccw { turn } else { -turn });
    }
    Some(out)
}

fn signed_area(pts: &[Q]) -> f64 {
    let n = pts.len();
    0.5 * (0..n).map(|k| pts[k][0] * pts[(k + 1) % n][1] - pts[(k + 1) % n][0] * pts[k][1]).sum::<f64>()
}

/// Choose the scheme of a region from its loops: per loop, the oriented polyline of each curve
/// use (loop 0 outer).
pub(crate) fn classify(loops: &[Vec<Vec<Q>>]) -> Scheme {
    let ccw = |lp: &Vec<Vec<Q>>| {
        let pts: Vec<Q> = lp.iter().flat_map(|c| c.iter().take(c.len().saturating_sub(1)).copied()).collect();
        signed_area(&pts) > 0.0
    };
    match loops {
        [lp] => {
            let Some(a) = angles(lp, ccw(lp)) else { return Scheme::Free };
            if a.iter().any(|&x| is_reflex(x)) {
                return Scheme::Free;
            }
            let corners: Vec<usize> = (0..a.len()).filter(|&k| a.get(k).is_some_and(|&x| is_corner(x))).collect();
            if corners.is_empty() {
                return Scheme::Disk;
            }
            match corners[..] {
                [a, b, c] => Scheme::Triangle([a, b, c]),
                [a, b, c, d] => Scheme::Mapped([a, b, c, d]),
                _ => Scheme::Free,
            }
        }
        [outer, inner] => {
            let smooth = |lp: &Vec<Vec<Q>>| angles(lp, ccw(lp)).is_some_and(|a| a.iter().all(|&x| !is_corner(x) && !is_reflex(x)));
            if smooth(outer) && smooth(inner) { Scheme::Annulus } else { Scheme::Free }
        }
        _ => Scheme::Free,
    }
}

/// The curve variables of each side of a loop between its corners (positions in increasing
/// order); the last side wraps round to the first corner.
fn loop_sides<T: Copy, const N: usize>(lp: &[T], c: [usize; N]) -> [Vec<T>; N] {
    std::array::from_fn(|k| {
        let (a, b) = (c[k], c.get(k + 1).copied().unwrap_or(c[0] + lp.len()));
        (a..b).filter_map(|i| lp.get(i % lp.len()).copied()).collect()
    })
}

/// The opposite sides of a mapped loop that are one curve each, as uses traversed the same way
/// (the loop runs along one side and back along the other), for carrying a biased seed's
/// spacing across ([`crate::seeds::carry`]).
pub(crate) fn opposite_ties(lp: &[(usize, bool)], scheme: Scheme) -> Vec<[crate::seeds::Use; 2]> {
    let Scheme::Mapped(c) = scheme else { return Vec::new() };
    let [s0, s1, s2, s3] = loop_sides(lp, c);
    [(s0, s2), (s1, s3)]
        .into_iter()
        .filter_map(|(a, b)| match (a.as_slice(), b.as_slice()) {
            ([a], [(b, fwd)]) => Some([*a, (*b, !fwd)]),
            _ => None,
        })
        .collect()
}

/// Add the scheme's constraints on the loops' curve variables.
pub(crate) fn constrain(ia: &mut Intervals, loops: &[Vec<usize>], scheme: Scheme) {
    match scheme {
        Scheme::Mapped(c) => {
            let Some(lp) = loops.first() else { return };
            let [s0, s1, s2, s3] = loop_sides(lp, c);
            ia.equal.push((s0, s2));
            ia.equal.push((s1, s3));
        }
        Scheme::Triangle(c) => {
            // Even, and each side at least two divisions shorter than the other two together
            // (each line from the centre at least one division).
            let Some(lp) = loops.first() else { return };
            let sides = loop_sides(lp, c);
            for k in 0..3 {
                let others = sides[(k + 1) % 3].iter().chain(&sides[(k + 2) % 3]).copied().collect();
                ia.exceed.push((others, sides[k].clone(), 2));
            }
            ia.multiple.push((lp.clone(), 2));
        }
        Scheme::Annulus => {
            if let (Some(o), Some(i)) = (loops.first(), loops.get(1)) {
                ia.equal.push((o.clone(), i.clone()));
                ia.multiple.push((o.clone(), 2));
                ia.at_least.push((o.clone(), 6));
            }
        }
        Scheme::Disk => {
            if let Some(lp) = loops.first() {
                ia.multiple.push((lp.clone(), 4));
                ia.at_least.push((lp.clone(), 8));
            }
        }
        Scheme::Free => {
            let min = if loops.len() > 1 { 6 } else { 4 };
            for lp in loops {
                ia.multiple.push((lp.clone(), 2));
                ia.at_least.push((lp.clone(), min));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An angle of exactly 135°, the threshold, is not a corner however the last bits of its
    /// points round (Windows' `sin` against glibc's, or two tessellations): a trapezoid with one
    /// stays a triangle rather than flipping to mapped when that vertex moves by an ulp (#556).
    #[test]
    fn an_angle_on_the_threshold_is_not_a_corner_whichever_way_it_rounds() {
        // (0, 0) 90°, (3, 0) 45°, (2, 1) 135°, (0, 1) 90°: three corners and a 135° bend.
        let trapezoid = |p: Q| {
            let pts = [[0.0, 0.0], [3.0, 0.0], p, [0.0, 1.0]];
            let curves: Vec<Vec<Q>> = (0..4).map(|k| vec![pts[k], pts[(k + 1) % 4]]).collect();
            classify(&[curves])
        };
        let steps: [fn(f64) -> f64; 3] = [|v| v, f64::next_up, f64::next_down];
        for nx in steps {
            for ny in steps {
                let mut p = [nx(2.0), ny(1.0)];
                // A few ulps further each way as well.
                for _ in 0..3 {
                    assert_eq!(trapezoid(p), Scheme::Triangle([0, 1, 3]), "{p:?}");
                    p = [nx(p[0]), ny(p[1])];
                }
            }
        }
    }
}
