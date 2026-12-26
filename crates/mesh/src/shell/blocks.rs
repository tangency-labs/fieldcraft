//! The block rules of a planar face, on its loops' positions: the plane between a right-angled
//! hole and a round one ([`block_cut`]), and the square frame round a round hole of a
//! four-cornered outline ([`frame_cuts`], the O-grid round a hole of medial-axis subdivision:
//! Tam and Armstrong, *2D finite element mesh generation by medial axis subdivision*, Advances in
//! Engineering Software 13(5–6):313–324, 1991). `mesh.shell` applies them to a body's B-rep by
//! splitting its faces; a swept section applies them to its arrangement as cuts ([`cuts`]). The
//! cuts of a face: its hole split, else its next frame cut, else its O-grid's cuts from the
//! corners to its round hole, else the lattice lines through the corners of a right-angled face
//! where the face lies on both sides (submapping's virtual edges: Whiteley, White, Benzley and
//! Blacker, *Two and three-quarter dimensional meshing facilitators*, Engineering with Computers
//! 12:144–154, 1996). Each piece is then four-sided.
//!
//! **The whole layout.** Where every frame cut runs from one side of the outline to the opposite
//! one ([`Frame::across`]), `mesh.shell` takes each through the whole face: a layout of up to
//! 3 × 3 blocks that meet corner to corner. Every row and column of blocks is then one chain of
//! opposite sides, which interval assignment gives one count over the whole layout (Tam and
//! Armstrong, *Finite element mesh control by integer programming*, IJNME 36:2581–2605, 1993;
//! Mitchell, *High fidelity interval assignment*, 6th International Meshing Roundtable, 1997), so
//! the grid lines run straight from edge to edge and meet the frame's nodes. A cut that stopped at
//! the frame would leave a block beside it with one side in three pieces, each spaced on its own,
//! facing a side spaced as one, and its grid lines would lean.

use crate::vec3::{add, cross, dot, norm, scale, sub};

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
    let mut across = None;
    let mut middle = [0.0; 2];
    let mut radius = 0.0f64;
    for (k, d) in [u, v].into_iter().enumerate() {
        let ((h0, h1), (o0, o1)) = (range_along(hole, c0, d), range_along(outline, c0, d));
        let (centre, r) = (0.5 * (h0 + h1), 0.5 * (h1 - h0));
        if let Some(m) = middle.get_mut(k) {
            *m = centre;
        }
        radius = radius.max(r);
        if k == 1 {
            across = Some(cuts.len());
        }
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
    let across = across.filter(|&first| cuts.iter().enumerate().all(|(k, &(point, d, _))| runs_through(f, point, d, k >= first, size)));
    (!cuts.is_empty()).then_some(Frame { cuts, across, centre, radius, normal: unit(n)?, diagonals })
}

/// Whether the plane through `point` of unit normal `d` crosses the four-cornered outline of `f`
/// from one side to the opposite one, its first and third sides (its second and fourth when
/// `across`): each of them once, at no less than [`super::POOR_ANGLE`], neither of the others, and
/// every corner further than `size` from the plane. The face on either side of it is then
/// four-sided, with an element's room along each side.
pub(super) fn runs_through(f: &FaceLoops, point: P, d: P, across: bool, size: f64) -> bool {
    let (Some(outline), Some(corners)) = (f.loops.first(), f.corner_at.first()) else { return false };
    let n = outline.len();
    let from_plane = |i: usize| outline.get(i % n.max(1)).map_or(0.0, |&p| dot(sub(p, point), d));
    corners.len() == 4
        && corners.iter().all(|&c| from_plane(c).abs() > size)
        && corners.iter().enumerate().all(|(side, &start)| {
            let end = corners.get((side + 1) % 4).copied().unwrap_or(start);
            // The angle to the plane of each edge of the side that crosses it.
            let crossings: Vec<f64> = (start..start + (end + n - start) % n)
                .filter(|&i| (from_plane(i) > 0.0) != (from_plane(i + 1) > 0.0))
                .filter_map(|i| Some(90.0 - crate::vec3::angle_deg(sub(*outline.get((i + 1) % n)?, *outline.get(i % n)?), d)))
                .collect();
            match crossings.as_slice() {
                [] => (side % 2 == 0) == across,
                [angle] => (side % 2 == 0) != across && angle.abs() >= super::POOR_ANGLE,
                _ => false,
            }
        })
}

/// A round hole's O-grid frame ([`frame_cuts`]): the cuts (a point, the plane's normal, and
/// whether the hole lies on its positive side; those across the outline's first side before those
/// along it), the index of the first cut along it when every cut runs from one side of the outline
/// to the opposite one, so each may split the whole face (`across`), the hole's centre, radius and axis (the face's
/// normal), and the frame's diagonals when it is whole.
#[derive(Debug, Clone, PartialEq)]
pub struct Frame {
    pub cuts: Vec<(P, P, bool)>,
    pub across: Option<usize>,
    pub centre: P,
    pub radius: f64,
    pub normal: P,
    pub diagonals: Option<[P; 2]>,
}

/// The stretches inside the face of loops `f` (normal `n`) of the line through `point` across
/// `normal` (unit, in the plane).
pub fn chord(f: &FaceLoops, n: P, point: P, normal: P) -> Vec<[P; 2]> {
    let Some(nn) = unit(n) else { return Vec::new() };
    let along = cross(nn, normal);
    let mut hits: Vec<(f64, P)> = Vec::new();
    for cycle in &f.loops {
        let k = cycle.len();
        for i in 0..k {
            let (Some(&a), Some(&b)) = (cycle.get(i), cycle.get((i + 1) % k)) else { continue };
            let (sa, sb) = (dot(sub(a, point), normal), dot(sub(b, point), normal));
            if (sa > 0.0) != (sb > 0.0) {
                let t = sa / (sa - sb);
                let x = add(a, scale(sub(b, a), t));
                hits.push((dot(sub(x, point), along), x));
            }
        }
    }
    hits.sort_by(|x, y| x.0.total_cmp(&y.0));
    hits.as_chunks::<2>().0.iter().filter(|w| w[1].0 > w[0].0).map(|w| [w[0].1, w[1].1]).collect()
}

/// Where the ray from `centre` towards `towards` (in the plane of normal `n`) leaves the loop
/// `hole`: its edge (from node `i` to the next) and the fraction along it; the last such edge in
/// the loop's order.
pub fn ray_hit(hole: &[P], centre: P, towards: P, n: P) -> Option<(usize, f64)> {
    let e1 = sub(towards, centre);
    let e2 = cross(n, e1);
    let flat = |p: P| (dot(sub(p, centre), e1), dot(sub(p, centre), e2));
    let mut hit = None;
    for i in 0..hole.len() {
        let (Some(&a), Some(&b)) = (hole.get(i), hole.get((i + 1) % hole.len())) else { continue };
        let ((xa, ya), (xb, yb)) = (flat(a), flat(b));
        // The ray runs along +e1 from the centre: crossing where y changes sign at x > 0.
        if (ya > 0.0) != (yb > 0.0) {
            let t = ya / (ya - yb);
            if xa + t * (xb - xa) > 0.0 {
                hit = Some((i, t));
            }
        }
    }
    hit
}

/// The middle of the box of `points`: a circle's centre whatever its polygon's nodes (their mean
/// leans to where they crowd).
pub fn box_centre(points: impl Iterator<Item = P>) -> P {
    let (lo, hi) = points
        .fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| ([0, 1, 2].map(|k| lo[k].min(p[k])), [0, 1, 2].map(|k| hi[k].max(p[k]))));
    scale(add(lo, hi), 0.5)
}

/// The O-grid's cuts of a face with four corners round one round hole: each corner to the hole,
/// towards its centre (medial-axis subdivision's convex-corner cuts, Tam and Armstrong 1991).
pub fn ring_cuts(f: &FaceLoops, n: P) -> Option<Vec<[P; 2]>> {
    let ([outline, hole], [four, none]) = (f.loops.as_slice(), f.corners.as_slice()) else { return None };
    if four.len() != 4 || !none.is_empty() || outline.is_empty() {
        return None;
    }
    let centre = box_centre(hole.iter().copied());
    let nn = unit(n)?;
    let mut out = Vec::with_capacity(4);
    for &c in four {
        let (i, t) = ray_hit(hole, centre, c, nn)?;
        let (a, b) = (*hole.get(i)?, *hole.get((i + 1) % hole.len())?);
        out.push([c, add(a, scale(sub(b, a), t))]);
    }
    Some(out)
}

/// The frame and corners of loops whose sides all run along two directions at right angles.
pub(super) struct Axes {
    pub origin: P,
    pub eu: P,
    pub ev: P,
    /// The unit normal.
    pub n: P,
    /// Per loop, its corners' coordinates (u, v), in the loop's order.
    pub corners: Vec<Vec<(f64, f64)>>,
}

impl Axes {
    pub fn uv(&self, p: P) -> (f64, f64) {
        let d = sub(p, self.origin);
        (dot(d, self.eu), dot(d, self.ev))
    }

    pub fn at(&self, u: f64, v: f64) -> P {
        add(self.origin, add(scale(self.eu, u), scale(self.ev, v)))
    }
}

/// The axes of `loops` (corners at `corner_at`, normal `n`, any length): the first loop's first
/// corner, the direction towards its second, and across it; `None` unless every side of every
/// loop runs along one of them, each of its points on that line within `tol`.
pub(super) fn axes(loops: &[Vec<P>], corner_at: &[Vec<usize>], n: P, tol: f64) -> Option<Axes> {
    let (first_loop, first_turns) = (loops.first()?, corner_at.first()?);
    let origin = *first_loop.get(*first_turns.first()?)?;
    let along = sub(*first_loop.get(*first_turns.get(1)?)?, origin);
    let (ln, la) = (norm(n), norm(along));
    if !(ln > 0.0 && la > 0.0) {
        return None;
    }
    let n = scale(n, 1.0 / ln);
    let eu = scale(along, 1.0 / la);
    let ev = cross(n, eu);
    let mut axes = Axes { origin, eu, ev, n, corners: Vec::new() };
    for (cycle, turns) in loops.iter().zip(corner_at) {
        let corners: Vec<(f64, f64)> = turns.iter().filter_map(|&i| cycle.get(i)).map(|&p| axes.uv(p)).collect();
        // Each side runs along u or along v, and every node of it lies on that line.
        let k = turns.len();
        for s in 0..k {
            let ((u0, v0), (u1, v1)) = (*corners.get(s)?, *corners.get((s + 1) % k)?);
            let along_u = (v1 - v0).abs() <= tol;
            if along_u == ((u1 - u0).abs() <= tol) {
                return None;
            }
            let (from, to) = (*turns.get(s)?, *turns.get((s + 1) % k)?);
            let len = (to + cycle.len() - from) % cycle.len();
            for j in 0..=len {
                let (u, v) = axes.uv(*cycle.get((from + j) % cycle.len())?);
                if (along_u && (v - v0).abs() > tol) || (!along_u && (u - u0).abs() > tol) {
                    return None;
                }
            }
        }
        axes.corners.push(corners);
    }
    Some(axes)
}

/// The values of `xs` sorted, those within `tol` of the one before left out.
pub(super) fn lines(mut xs: Vec<f64>, tol: f64) -> Vec<f64> {
    xs.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::with_capacity(xs.len());
    for x in xs {
        if out.last().is_none_or(|&l| x - l > tol) {
            out.push(x);
        }
    }
    out
}

/// Whether (u, v) is inside the loops with corners `corners`: inside the outline and out of the
/// holes (even–odd over every loop's polygon; never asked on a line).
pub(super) fn inside(corners: &[Vec<(f64, f64)>], u: f64, v: f64) -> bool {
    let mut inside = false;
    for corners in corners {
        let n = corners.len();
        for i in 0..n {
            let ((u0, v0), (u1, v1)) = (corners[i], corners[(i + 1) % n]);
            if (v0 > v) != (v1 > v) && u < u0 + (v - v0) * (u1 - u0) / (v1 - v0) {
                inside = !inside;
            }
        }
    }
    inside
}

/// The lattice cuts of a right-angled face: along each line through a corner, where the face is
/// on both sides. `None` unless every loop has four corners or more (one loop: six or more) and
/// the face is right-angled ([`axes`]).
pub fn lattice_cuts(f: &FaceLoops, n: P, tol: f64) -> Option<Vec<[P; 2]>> {
    if f.corner_at.iter().any(|t| t.len() < 4) || (f.loops.len() == 1 && f.corner_at.iter().all(|t| t.len() < 6)) {
        return None;
    }
    let axes = axes(&f.loops, &f.corner_at, n, tol)?;
    let us = lines(axes.corners.iter().flatten().map(|c| c.0).collect(), tol);
    let vs = lines(axes.corners.iter().flatten().map(|c| c.1).collect(), tol);
    let cell = |i: usize, j: usize| match (us.get(i), us.get(i + 1), vs.get(j), vs.get(j + 1)) {
        (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) => inside(&axes.corners, 0.5 * (u0 + u1), 0.5 * (v0 + v1)),
        _ => false,
    };
    let mut out = Vec::new();
    // Along each inner u line, the runs of cells in on both its sides; then the v lines.
    for (i, &u) in us.iter().enumerate().take(us.len().saturating_sub(1)).skip(1) {
        let mut j = 0;
        while j + 1 < vs.len() {
            if cell(i - 1, j) && cell(i, j) {
                let start = j;
                while j + 1 < vs.len() && cell(i - 1, j) && cell(i, j) {
                    j += 1;
                }
                out.push([axes.at(u, vs[start]), axes.at(u, vs[j])]);
            } else {
                j += 1;
            }
        }
    }
    for (j, &v) in vs.iter().enumerate().take(vs.len().saturating_sub(1)).skip(1) {
        let mut i = 0;
        while i + 1 < us.len() {
            if cell(i, j - 1) && cell(i, j) {
                let start = i;
                while i + 1 < us.len() && cell(i, j - 1) && cell(i, j) {
                    i += 1;
                }
                out.push([axes.at(us[start], v), axes.at(us[i], v)]);
            } else {
                i += 1;
            }
        }
    }
    Some(out)
}

/// The cuts the block rules make in one face of loops `f` (normal `n`, element size `size`), one
/// rule at a time: its hole split ([`block_cut`]), else its next frame cut ([`frame_cuts`]), else
/// its O-grid's cuts ([`ring_cuts`]), else its lattice ([`lattice_cuts`]); only those that meet the
/// loops steeply ([`meets_steeply`]). `tol`: two lattice lines closer are one.
pub fn cuts(f: &FaceLoops, n: P, size: f64, tol: f64) -> Vec<[P; 2]> {
    let steep = |c: &[P; 2]| meets_steeply(f, c, tol);
    if let Some((point, normal)) = block_cut(f, n) {
        return chord(f, n, point, normal).into_iter().filter(steep).collect();
    }
    // The next frame cut whose chord meets the outline steeply.
    if let Some(frame) = frame_cuts(f, n, size) {
        for &(point, normal, _) in &frame.cuts {
            let pieces = chord(f, n, point, normal);
            if !pieces.is_empty() && pieces.iter().all(steep) {
                return pieces;
            }
        }
    }
    if let Some(c) = ring_cuts(f, n) {
        return c.into_iter().filter(steep).collect();
    }
    lattice_cuts(f, n, tol).unwrap_or_default().into_iter().filter(steep).collect()
}

/// Whether cut `c` meets the loops of `f` at its ends at no less than [`super::POOR_ANGLE`] to
/// them on either side: a cut along a tapered side, within the 20° rule of it, leaves a corner no
/// element can keep. An end on a loop's node is measured against both its sides; `tol`: points
/// closer are one.
pub fn meets_steeply(f: &FaceLoops, c: &[P; 2], tol: f64) -> bool {
    let shallow = |end: P, other: P| {
        let d = sub(other, end);
        f.loops.iter().any(|cycle| {
            let k = cycle.len();
            (0..k).any(|i| {
                let (Some(&a), Some(&b), Some(&before)) = (cycle.get(i), cycle.get((i + 1) % k), cycle.get((i + k - 1) % k)) else {
                    return false;
                };
                let near = |p: P, q: P| dot(sub(p, q), sub(p, q)) <= tol * tol;
                // The directions the loop leaves `end` in: to both sides of the node it is at, or
                // both ways along the segment it lies inside (a node at the segment's far end is
                // the next segment's).
                let leaving: Vec<P> = if near(end, a) {
                    vec![sub(b, a), sub(before, a)]
                } else if !near(end, b) && near(end, closest_on(end, a, b)) {
                    vec![sub(b, end), sub(a, end)]
                } else {
                    Vec::new()
                };
                leaving.into_iter().any(|t| crate::vec3::angle_deg(d, t) < super::POOR_ANGLE)
            })
        })
    };
    let [a, b] = *c;
    !shallow(a, b) && !shallow(b, a)
}

/// The point of segment `a`–`b` nearest `p`.
fn closest_on(p: P, a: P, b: P) -> P {
    let ab = sub(b, a);
    let l = dot(ab, ab);
    let t = if l > 0.0 { (dot(sub(p, a), ab) / l).clamp(0.0, 1.0) } else { 0.0 };
    add(a, scale(ab, t))
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: f64 = 1e-9;

    fn face(loops: &[Vec<[f64; 2]>]) -> FaceLoops {
        FaceLoops::of(loops.iter().map(|l| l.iter().map(|q| [q[0], q[1], 0.0]).collect()).collect(), 45f64.to_radians().cos())
    }

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<[f64; 2]> {
        vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
    }

    fn clockwise(mut l: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        l.reverse();
        l
    }

    fn bore() -> Vec<[f64; 2]> {
        clockwise((0..64).map(|k| std::f64::consts::TAU * f64::from(k) / 64.0).map(|a| [70.0 + 8.0 * a.cos(), 30.0 + 8.0 * a.sin()]).collect())
    }

    fn window() -> Vec<[f64; 2]> {
        clockwise(rect(15.0, 22.5, 35.0, 37.5))
    }

    const N: P = [0.0, 0.0, 1.0];

    /// Each cut as its ends, lowest first.
    fn ends(cuts: &[[P; 2]]) -> Vec<[[f64; 2]; 2]> {
        let mut out: Vec<[[f64; 2]; 2]> = cuts
            .iter()
            .map(|c| {
                let (a, b) = ([c[0][0], c[0][1]], [c[1][0], c[1][1]]);
                if (a[0], a[1]) <= (b[0], b[1]) { [a, b] } else { [b, a] }
            })
            .collect();
        out.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        out
    }

    /// Whether segments `a` and `b` have the same ends within 1e-6, in either order (an end
    /// computed on a crossing is off by the last bits, which can turn the order its sort gives).
    fn close(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> bool {
        let same = |a: [[f64; 2]; 2], b: [[f64; 2]; 2]| (0..2).all(|i| (0..2).all(|k| (a[i][k] - b[i][k]).abs() < 1e-6));
        same(a, b) || same(a, [b[1], b[0]])
    }

    #[test]
    fn an_l_is_cut_on_its_lattice() {
        let f = face(&[vec![[0.0, 0.0], [60.0, 0.0], [60.0, 10.0], [10.0, 10.0], [10.0, 40.0], [0.0, 40.0]]]);
        let c = ends(&cuts(&f, N, 4.0, TOL));
        assert_eq!(c.len(), 2, "{c:?}");
        assert!(close(c[0], [[0.0, 10.0], [10.0, 10.0]]) && close(c[1], [[10.0, 0.0], [10.0, 10.0]]), "{c:?}");
    }

    #[test]
    fn a_plate_with_a_window_and_a_bore_is_cut_between_them() {
        let f = face(&[rect(0.0, 0.0, 100.0, 60.0), window(), bore()]);
        let c = ends(&cuts(&f, N, 4.0, TOL));
        assert_eq!(c.len(), 1, "{c:?}");
        assert!(close(c[0], [[44.5, 0.0], [44.5, 60.0]]), "{c:?}");
    }

    #[test]
    fn a_bore_s_rectangle_takes_its_next_frame_cut() {
        let f = face(&[rect(44.5, 0.0, 100.0, 60.0), bore()]);
        let c = ends(&cuts(&f, N, 4.0, TOL));
        assert_eq!(c.len(), 1, "{c:?}");
        assert!(close(c[0], [[54.0, 0.0], [54.0, 60.0]]), "{c:?}");
    }

    #[test]
    fn a_bore_s_frame_runs_through_a_rectangle() {
        let frame = frame_cuts(&face(&[rect(0.0, 0.0, 100.0, 60.0), bore()]), N, 4.0).unwrap();
        assert_eq!((frame.cuts.len(), frame.across), (4, Some(2)), "{frame:?}");
        // The bore an element's room from the right-hand side: its frame has three sides cut.
        let frame = frame_cuts(&face(&[rect(0.0, 0.0, 88.0, 60.0), bore()]), N, 4.0).unwrap();
        assert_eq!((frame.cuts.len(), frame.across), (3, Some(1)), "{frame:?}");
        // A gentle taper is still crossed from side to side.
        let frame = frame_cuts(&face(&[vec![[0.0, 0.0], [110.0, 0.0], [105.0, 60.0], [5.0, 60.0]], bore()]), N, 4.0).unwrap();
        assert_eq!((frame.cuts.len(), frame.across), (4, Some(2)), "{frame:?}");
    }

    /// A taper that the frame's left-hand cut would leave through: cut through, the outline would
    /// have a three-cornered piece and a five-cornered one.
    #[test]
    fn a_frame_does_not_run_through_a_steep_taper() {
        let frame = frame_cuts(&face(&[vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [58.0, 60.0]], bore()]), N, 4.0).unwrap();
        assert_eq!(frame.across, None, "{frame:?}");
    }

    #[test]
    fn a_bore_s_frame_is_an_o_grid() {
        let f = face(&[rect(54.0, 14.0, 86.0, 46.0), bore()]);
        let c = cuts(&f, N, 4.0, TOL);
        assert_eq!(c.len(), 4, "{c:?}");
        // The polygon's sagitta: how far inside the circle its edges lie.
        let sagitta = 8.0 * (1.0 - (std::f64::consts::PI / 64.0).cos());
        for [corner, end] in c {
            let r = ((end[0] - 70.0).powi(2) + (end[1] - 30.0).powi(2)).sqrt();
            assert!(r <= 8.0 + 1e-9 && r >= 8.0 - sagitta - 1e-9, "{r}");
            // On the diagonal from the corner to the centre.
            let (d, e) = ([corner[0] - 70.0, corner[1] - 30.0], [end[0] - 70.0, end[1] - 30.0]);
            assert!((d[0] * e[1] - d[1] * e[0]).abs() < 1e-6 * 8.0 * 32.0, "{corner:?} {end:?}");
        }
    }

    #[test]
    fn a_window_s_rectangle_is_cut_on_its_lattice() {
        let f = face(&[rect(0.0, 0.0, 44.5, 60.0), window()]);
        assert_eq!(cuts(&f, N, 4.0, TOL).len(), 8);
    }

    #[test]
    fn a_plain_rectangle_is_not_cut() {
        assert!(cuts(&face(&[rect(0.0, 0.0, 10.0, 6.0)]), N, 4.0, TOL).is_empty());
    }
}
