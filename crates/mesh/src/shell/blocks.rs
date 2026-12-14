//! The block rules of a planar face, on its loops' positions: the plane between a right-angled
//! hole and a round one ([`block_cut`]), and the square frame round a round hole of a
//! four-cornered outline ([`frame_cuts`], the O-grid round a hole of medial-axis subdivision:
//! Tam and Armstrong, *2D finite element mesh generation by medial axis subdivision*, Advances in
//! Engineering Software 13(5–6):313–324, 1991). `mesh.shell` applies them to a body's B-rep by
//! splitting its faces.

use crate::vec3::{cross, dot, sub};

type P = [f64; 3];

/// `a` scaled to unit length (`None` for a zero vector).
fn unit(a: P) -> Option<P> {
    let l = dot(a, a).sqrt();
    (l > 0.0).then(|| a.map(|c| c / l))
}

/// A planar face's boundary loops, the widest (its outline) first, each with its corners: where
/// it turns by more than the corner angle, as the mesher finds them, and their indices in it.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceLoops {
    pub loops: Vec<Vec<P>>,
    pub corners: Vec<Vec<P>>,
    pub corner_at: Vec<Vec<usize>>,
}

impl FaceLoops {
    /// The loops `loops` sorted widest first, with their corners where a loop turns by more than
    /// the angle whose cosine is `cos_corner`.
    pub fn of(mut loops: Vec<Vec<P>>, cos_corner: f64) -> FaceLoops {
        let corners = |cycle: &[P]| -> Vec<usize> {
            let k = cycle.len();
            (0..k)
                .filter(|&i| {
                    let (Some(&p), Some(&q), Some(&r)) = (cycle.get((i + k - 1) % k), cycle.get(i), cycle.get((i + 1) % k)) else { return false };
                    let (Some(a), Some(b)) = (unit(sub(q, p)), unit(sub(r, q))) else { return false };
                    dot(a, b) < cos_corner
                })
                .collect()
        };
        let span = |cycle: &[P]| {
            let (lo, hi) = cycle.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| {
                ([0, 1, 2].map(|k| lo[k].min(p[k])), [0, 1, 2].map(|k| hi[k].max(p[k])))
            });
            dot(sub(hi, lo), sub(hi, lo))
        };
        loops.sort_by(|a, b| span(b).total_cmp(&span(a)));
        let corner_at: Vec<Vec<usize>> = loops.iter().map(|l| corners(l)).collect();
        let corners = loops.iter().zip(&corner_at).map(|(l, at)| at.iter().filter_map(|&i| l.get(i).copied()).collect()).collect();
        FaceLoops { loops, corners, corner_at }
    }
}

/// The outline's frame of a face of loops `f` with normal `n`: its first corner and the unit
/// directions along its first side and across it, when the outline has four corners.
pub fn outline_frame(f: &FaceLoops, n: P) -> Option<(P, P, P)> {
    let [c0, c1, _, _] = f.corners.first()?.as_slice() else { return None };
    let u = unit(sub(*c1, *c0))?;
    let nn = unit(n)?;
    Some((*c0, u, cross(u, nn)))
}

/// The extent of `cycle` along unit `d` from `origin`.
pub fn range_along(cycle: &[P], origin: P, d: P) -> (f64, f64) {
    cycle.iter().map(|p| dot(sub(*p, origin), d)).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)))
}

/// The plane between the right-angled hole and the round hole of a face of loops `f` (normal
/// `n`), when the face is a four-cornered outline with those two holes, separated along a side
/// of the outline: a point on it and its normal (along that side).
pub fn block_cut(f: &FaceLoops, n: P) -> Option<(P, P)> {
    // The outline (the widest loop) and its four corners, the window's four, the bore's none.
    let ([_, first, second], [_, one, other]) = (f.loops.as_slice(), f.corners.as_slice()) else { return None };
    let (window, bore) = match (one.len(), other.len()) {
        (4, 0) => (first, second),
        (0, 4) => (second, first),
        _ => return None,
    };
    let (c0, u, v) = outline_frame(f, n)?;
    // Each hole's extent along u and v from the first corner; the holes apart along one of them,
    // the cut half-way between the window and the bore's O-grid frame ([`frame_cuts`]) where they
    // are apart, so the frame stays square round the bore; else half-way between the holes.
    for d in [u, v] {
        let ((w0, w1), (h0, h1)) = (range_along(window, c0, d), range_along(bore, c0, d));
        let (centre, radius) = (0.5 * (h0 + h1), 0.5 * (h1 - h0));
        let (f0, f1) = (centre - FRAME_RADII * radius, centre + FRAME_RADII * radius);
        let (b0, b1) = if w1 < f0 || f1 < w0 { (f0, f1) } else { (h0, h1) };
        let gap = if w1 < b0 {
            Some(0.5 * (w1 + b0))
        } else if b1 < w0 {
            Some(0.5 * (b1 + w0))
        } else {
            None
        };
        if let Some(t) = gap {
            return Some(([0, 1, 2].map(|k| c0[k] + t * d[k]), d));
        }
    }
    None
}

/// How far from a round hole's centre its O-grid's frame lies, in hole radii: the band of rings
/// between the hole and the frame is then as wide as the hole's radius, the O-grid round a hole
/// of medial-axis subdivision (Tam and Armstrong 1991), and the rest of the face is rectangles.
pub const FRAME_RADII: f64 = 2.0;

/// The planes that put a square frame round the round hole of a face of loops `f` (normal `n`),
/// when the face is a four-cornered outline with that one hole: along the outline's sides,
/// [`FRAME_RADII`] hole radii from its centre, each with whether the hole lies on the plane's
/// positive side. A plane the outline does not leave an element's room beyond (`size`) is left
/// out: the frame's side is then the outline's.
pub fn frame_cuts(f: &FaceLoops, n: P, size: f64) -> Option<Frame> {
    let ([outline, hole], [four, none]) = (f.loops.as_slice(), f.corners.as_slice()) else { return None };
    if four.len() != 4 || !none.is_empty() {
        return None;
    }
    let (c0, u, v) = outline_frame(f, n)?;
    let mut cuts = Vec::new();
    let mut middle = [0.0; 2];
    let mut radius = 0.0f64;
    for (k, d) in [u, v].into_iter().enumerate() {
        let ((h0, h1), (o0, o1)) = (range_along(hole, c0, d), range_along(outline, c0, d));
        let (centre, r) = (0.5 * (h0 + h1), 0.5 * (h1 - h0));
        if let Some(m) = middle.get_mut(k) {
            *m = centre;
        }
        radius = radius.max(r);
        for (t, positive) in [(centre - FRAME_RADII * r, true), (centre + FRAME_RADII * r, false)] {
            if t - o0 > size && o1 - t > size {
                cuts.push(([0, 1, 2].map(|k| c0[k] + t * d[k]), d, positive));
            }
        }
    }
    let centre = [0, 1, 2].map(|k| c0[k] + middle[0] * u[k] + middle[1] * v[k]);
    // A whole frame is a square centred on the hole: its corners lie on the diagonals.
    let diagonals = (cuts.len() == 4).then(|| [unit([0, 1, 2].map(|k| u[k] + v[k])), unit([0, 1, 2].map(|k| u[k] - v[k]))]);
    let diagonals = diagonals.and_then(|[a, b]| Some([a?, b?]));
    (!cuts.is_empty()).then_some(Frame { cuts, centre, radius, normal: unit(n)?, diagonals })
}

/// A round hole's O-grid frame ([`frame_cuts`]): the cuts (a point, the plane's normal, and
/// whether the hole lies on its positive side), the hole's centre, radius and axis (the face's
/// normal), and the frame's diagonals when it is whole.
#[derive(Debug, Clone, PartialEq)]
pub struct Frame {
    pub cuts: Vec<(P, P, bool)>,
    pub centre: P,
    pub radius: f64,
    pub normal: P,
    pub diagonals: Option<[P; 2]>,
}
