//! The mesh of a swept cross-section: the block cuts of every filled region (the quad mesher's
//! block rules, [`crate::shell::blocks`], laid into the arrangement as curves before interval
//! assignment, so a cut's ends are curve ends with a count on each side), the scheme of every
//! filled region and its interval constraints, then, on the assigned counts, the nodes of every
//! curve (shared by the regions on either side) and each region's elements, from the shell mesher
//! on held curves.

use std::collections::HashMap;

use super::arrangement::{Arrangement, Q};
use super::interval::Intervals;
use super::region::{self, Scheme};
use crate::quad::QuadOptions;
use crate::{Error, Result};

/// A meshed cross-section: its nodes and, per region of the arrangement, its quadrilaterals, its
/// triangles (a quad-dominant section's) and whether it is one grid.
pub(crate) struct Section {
    pub nodes: Vec<Q>,
    pub quads: Vec<Vec<[u32; 4]>>,
    pub tris: Vec<Vec<[u32; 3]>>,
    /// Per region, how the shell mesher meshed it (none for a region not filled).
    pub plans: Vec<Option<RegionPlan>>,
    /// The middle of each element edge along a curve (its two nodes, the smaller first), on the
    /// curve's polyline, and the curve: where a quadratic element's mid-edge node goes in every
    /// layer (onto the curve's wall where that has an exact surface).
    pub mids: HashMap<(u32, u32), (Q, usize)>,
}

/// How the shell mesher meshed a region of a section.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RegionPlan {
    /// Every element is in a grid (mapped, submapped, a ring or a butterfly): none is free.
    pub gridded: bool,
    /// The least scaled Jacobian of its quadrilaterals (1 with none).
    pub least: f64,
    /// The grids it planned and left to the free method, each with why.
    pub left_out: Vec<String>,
}

impl RegionPlan {
    /// Region `r`'s plan in a few words: `3 structured 0.98`, `5 free 0.25 (why)`.
    pub fn describe(&self, r: usize) -> String {
        let how = if self.gridded { "structured" } else { "free" };
        let why = if self.left_out.is_empty() { String::new() } else { format!(" ({})", self.left_out.join("; ")) };
        format!("{r} {how} {:.2}{why}", self.least)
    }
}

/// Rounds of block cuts a region can need: its hole split, four frame cuts, its O-grid or lattice.
pub(crate) const BLOCK_ROUNDS: usize = 1 + 4 + 1;

/// The cuts the quad mesher's block rules make in the filled regions (`used`) of `arr`, one round
/// ([`crate::shell::blocks::cuts`], corners turning by more than [`region::CORNER_TURN`], at the
/// element size `size` at a point inside the region), none ending inside a `locked` curve (a
/// biased seed's: its pieces could not keep the spacing); `tol`: points closer are one.
pub(crate) fn block_cuts(arr: &Arrangement, used: &[bool], locked: &[bool], size: &dyn Fn(Q) -> f64, tol: f64) -> Result<Vec<Vec<Q>>> {
    use crate::shell::blocks::{FaceLoops, cuts, meets_steeply};
    let at = |p: usize| arr.points.get(p).copied().unwrap_or([0.0; 2]);
    let cos_turn = libm::cos(region::CORNER_TURN.to_radians());
    let mut out = Vec::new();
    for (r, region) in arr.regions.iter().enumerate() {
        if !used.get(r).copied().unwrap_or(false) {
            continue;
        }
        let loops: Vec<Vec<[f64; 3]>> = region
            .loops
            .iter()
            .map(|lp| {
                let mut pts = Vec::new();
                for &(c, fwd) in lp {
                    let mut v: Vec<usize> = arr.curves.get(c).map(|x| x.points.clone()).unwrap_or_default();
                    if !fwd {
                        v.reverse();
                    }
                    v.pop();
                    pts.extend(v.into_iter().map(|p| {
                        let q = at(p);
                        [q[0], q[1], 0.0]
                    }));
                }
                pts
            })
            .collect();
        let h = size(super::layered::interior_point(arr, region)?);
        if !(h.is_finite() && h > 0.0) {
            continue;
        }
        let face = FaceLoops::of(loops, cos_turn);
        // A piece of loop shorter than the remesher keeps (4/5 of the size, Botsch and Kobbelt
        // 2004) cannot hold an element edge: a cut ending that near an end of the curve it lands
        // on takes the end, where the cut then stays inside the region.
        let curves: Vec<Vec<Q>> =
            region.loops.iter().flatten().filter_map(|&(c, _)| arr.curves.get(c)).map(|cv| cv.points.iter().map(|&p| at(p)).collect()).collect();
        let reach = crate::shell::COLLAPSE_BELOW * h;
        let xy = |p: [f64; 3]| [p[0], p[1]];
        let lift = |q: Q| [q[0], q[1], 0.0];
        let snap = |end: Q| {
            let on: Vec<Q> = curves
                .iter()
                .filter(|poly| poly.windows(2).any(|w| super::arrangement::seg_dist2(end, w[0], w[1]).0 <= tol * tol))
                .flat_map(|poly| [poly.first().copied(), poly.last().copied()])
                .flatten()
                .collect();
            snap_end(end, &on, tol, reach)
        };
        let loops2: Vec<Vec<Q>> = face.loops.iter().map(|l| l.iter().map(|&p| xy(p)).collect()).collect();
        let region_cuts: Vec<[[f64; 3]; 2]> = cuts(&face, [0.0, 0.0, 1.0], h, tol)
            .into_iter()
            .map(|c| {
                let snapped = c.map(|p| lift(snap(xy(p))));
                if inside_loops(&loops2, xy(snapped[0]), xy(snapped[1]), tol) { snapped } else { c }
            })
            .filter(|c| super::arrangement::d2(xy(c[0]), xy(c[1])) > tol * tol && meets_steeply(&face, c, tol))
            .collect();
        // A cut ending inside a locked curve of the region (not at one of its ends) drops the
        // region's cuts.
        let inside_locked = |p: Q| {
            region.loops.iter().flatten().filter(|&&(c, _)| locked.get(c).copied().unwrap_or(false)).any(|&(c, _)| {
                let Some(curve) = arr.curves.get(c) else { return false };
                let (Some(&first), Some(&last)) = (curve.points.first(), curve.points.last()) else { return false };
                let near_end = super::arrangement::d2(p, at(first)) <= tol * tol || super::arrangement::d2(p, at(last)) <= tol * tol;
                !near_end && curve.points.windows(2).any(|w| super::arrangement::seg_dist2(p, at(w[0]), at(w[1])).0 <= tol * tol)
            })
        };
        if region_cuts.iter().any(|c| c.iter().any(|p| inside_locked([p[0], p[1]]))) {
            continue;
        }
        out.extend(region_cuts.into_iter().map(|c| c.iter().map(|p| [p[0], p[1]]).collect()));
    }
    Ok(out)
}

/// Whether segment `a`–`b` stays inside the loops `loops` between its ends: it crosses no loop
/// segment and passes through no loop point (decided exactly; its own ends, on the loops, are
/// apart).
fn inside_loops(loops: &[Vec<Q>], a: Q, b: Q, tol: f64) -> bool {
    use super::arrangement::{d2, seg_dist2, sign};
    use crate::predicates::Sign;
    let near_end = |p: Q| d2(p, a) <= tol * tol || d2(p, b) <= tol * tol;
    loops.iter().all(|cycle| {
        let n = cycle.len();
        (0..n).all(|i| {
            let (Some(&p), Some(&q)) = (cycle.get(i), cycle.get((i + 1) % n)) else { return true };
            if !near_end(p) && seg_dist2(p, a, b).0 <= tol * tol {
                return false;
            }
            if near_end(p) || near_end(q) {
                return true;
            }
            let side = |x: Q, y: Q, z: Q| sign(x, y, z).unwrap_or(Sign::Zero);
            let opposite = |s: Sign, t: Sign| (s == Sign::Positive && t == Sign::Negative) || (s == Sign::Negative && t == Sign::Positive);
            !(opposite(side(a, b, p), side(a, b, q)) && opposite(side(p, q, a), side(p, q, b)))
        })
    })
}

/// The edge of `loops` (consecutive points, each loop closed) that `p` lies on strictly between
/// its ends, decided exactly.
fn on_loop_edge(loops: &[Vec<Q>], p: Q) -> Result<Option<(Q, Q)>> {
    use crate::predicates::Sign;
    for cycle in loops {
        let n = cycle.len();
        for i in 0..n {
            let (Some(&a), Some(&b)) = (cycle.get(i), cycle.get((i + 1) % n)) else { continue };
            let ab = [b[0] - a[0], b[1] - a[1]];
            let (along_a, along_b) = ((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1], (b[0] - p[0]) * ab[0] + (b[1] - p[1]) * ab[1]);
            if along_a > 0.0 && along_b > 0.0 && crate::predicates::orient2d_finite(a, b, p)? == Sign::Zero {
                return Ok(Some((a, b)));
            }
        }
    }
    Ok(None)
}

/// `p`, or the nearest of `ends` when it lies nearer than `reach` (`p` when it is within `tol` of
/// one already).
fn snap_end(p: Q, ends: &[Q], tol: f64, reach: f64) -> Q {
    match ends.iter().map(|&e| (super::arrangement::d2(p, e), e)).min_by(|x, y| x.0.total_cmp(&y.0)) {
        Some((d, e)) if d > tol * tol && d < reach * reach => e,
        _ => p,
    }
}

/// The scheme of each filled region (`used`), its constraints added to `ia` (one variable per
/// curve of the arrangement, by curve index).
pub(crate) fn schemes(arr: &Arrangement, used: &[bool], ia: &mut Intervals) -> Vec<Scheme> {
    let oriented = |c: usize, fwd: bool| -> Vec<Q> {
        let mut v: Vec<Q> =
            arr.curves.get(c).map(|x| x.points.iter().map(|&p| arr.points.get(p).copied().unwrap_or([0.0; 2])).collect()).unwrap_or_default();
        if !fwd {
            v.reverse();
        }
        v
    };
    let mut schemes: Vec<Scheme> = vec![Scheme::Free; arr.regions.len()];
    for (r, region) in arr.regions.iter().enumerate() {
        if !used.get(r).copied().unwrap_or(false) {
            continue;
        }
        let polylines: Vec<Vec<Vec<Q>>> = region.loops.iter().map(|lp| lp.iter().map(|&(c, f)| oriented(c, f)).collect()).collect();
        let mut scheme = region::classify(&polylines);
        if let (Scheme::Mapped(corners), Some(lp), Some(sides)) = (scheme, region.loops.first(), polylines.first())
            && grid_folds(sides, corners, &|k| lp.get(k).and_then(|&(c, _)| ia.goals.get(c)).copied())
        {
            scheme = Scheme::Free;
        }
        let vars: Vec<Vec<usize>> = region.loops.iter().map(|lp| lp.iter().map(|x| x.0).collect()).collect();
        region::constrain(ia, &vars, scheme);
        if let Some(slot) = schemes.get_mut(r) {
            *slot = scheme;
        }
    }
    schemes
}

/// Whether the transfinite grid of the four-sided loop `curves` (each curve's points, the loop's way;
/// its corners at the starts of the curves `corners`) turns an element over, each side divided evenly
/// into the larger of its own and its opposite side's division goals (`goal`, by curve). The shell
/// mesher leaves such a grid out, so holding the opposite sides to one count would only crowd the
/// shorter one: a web 2 mm wide under a 30 mm flange would be cut as finely across as the flange is
/// long. A loop no grid can be tried on (a curve without a goal, more elements than the mesher's limit)
/// says nothing, and keeps its scheme.
fn grid_folds(curves: &[Vec<Q>], corners: [usize; 4], goal: &dyn Fn(usize) -> Option<f64>) -> bool {
    let n = curves.len();
    let sides: [Vec<usize>; 4] = std::array::from_fn(|k| {
        let (a, b) = (corners[k], corners.get(k + 1).copied().unwrap_or(corners[0] + n));
        (a..b).map(|i| i % n.max(1)).collect()
    });
    let options = QuadOptions::default();
    // A missing goal makes its side's sum not finite.
    let wanted: [f64; 4] = std::array::from_fn(|k| sides[k].iter().map(|&i| goal(i).unwrap_or(f64::NAN)).sum());
    if !wanted.iter().all(|w| w.is_finite()) {
        return false;
    }
    let divisions: [usize; 2] = std::array::from_fn(|k| super::interval::round_goal(wanted[k].max(wanted[k + 2])).max(1.0) as usize);
    // The mesher refuses such a grid only once it is built.
    if divisions[0].saturating_mul(divisions[1]) > options.max_elements {
        return false;
    }
    let (mut boundary, mut starts): (Vec<Q>, [usize; 4]) = (Vec::new(), [0; 4]);
    for (k, side) in sides.iter().enumerate() {
        let divisions = divisions[k % 2];
        let mut line: Vec<[f64; 3]> = Vec::new();
        for q in side.iter().filter_map(|&i| curves.get(i)).flatten() {
            let p = [q[0], q[1], 0.0];
            if line.last() != Some(&p) {
                line.push(p);
            }
        }
        let Ok(points) = crate::size::divide_polyline(&crate::size::UniformSize(1.0), &line, divisions) else { return false };
        starts[k] = boundary.len();
        boundary.extend(points.iter().take(divisions).map(|p| [p[0], p[1]]));
    }
    matches!(crate::quad::mapped_or_fold(&boundary, starts, &options), Ok(Err(_)))
}

/// Each curve's count even, so an all-quadrilateral section ([`shell_section`]) can hold a curve
/// node at every split midpoint: a constraint on every curve of the filled regions.
pub(crate) fn even_curves(arr: &Arrangement, used: &[bool], ia: &mut Intervals) {
    let mut seen = std::collections::BTreeSet::new();
    for (region, _) in arr.regions.iter().zip(used).filter(|(_, u)| **u) {
        for &(c, _) in region.loops.iter().flatten() {
            if seen.insert(c) {
                ia.multiple.push((vec![c], 2));
            }
        }
    }
}

/// The filled regions meshed by the shell mesher ([`crate::shell`]) on the curve counts `counts`
/// (`place(c, n)` gives curve `c`'s `n + 1` points; its ends are the arrangement's points): each
/// region's boundary nodes held as given, so neighbouring regions share them, and its inside
/// paved, mapped, submapped or O-gridded as the shell mesher plans it, at the size of its
/// boundary's spacing. All quadrilaterals (`all_quad`: the shell's split,
/// every curve's count even, each other node the midpoint it holds) or quad-dominant
/// (quadrilaterals and triangles).
pub(crate) fn shell_section(
    arr: &Arrangement,
    used: &[bool],
    counts: &[usize],
    place: &dyn Fn(usize, usize) -> Result<Vec<Q>>,
    all_quad: bool,
    opts: &QuadOptions,
) -> Result<Section> {
    let (mut nodes, curve_nodes) = curve_nodes(arr, counts, place)?;
    let mut mids: HashMap<(u32, u32), (Q, usize)> = HashMap::new();
    for (c, ids) in curve_nodes.iter().enumerate() {
        let poly: Vec<Q> =
            arr.curves.get(c).map(|x| x.points.iter().map(|&p| arr.points.get(p).copied().unwrap_or([0.0; 2])).collect()).unwrap_or_default();
        for w in ids.windows(2) {
            let (Some(a), Some(b)) = (nodes.get(w[0] as usize), nodes.get(w[1] as usize)) else { continue };
            let chord = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            mids.insert((w[0].min(w[1]), w[0].max(w[1])), (on_polyline(&poly, chord), c));
        }
    }
    let oriented = |c: usize, fwd: bool| -> Vec<Q> {
        let mut v: Vec<Q> =
            arr.curves.get(c).map(|x| x.points.iter().map(|&p| arr.points.get(p).copied().unwrap_or([0.0; 2])).collect()).unwrap_or_default();
        if !fwd {
            v.reverse();
        }
        v
    };
    let mut plans: Vec<Option<RegionPlan>> = vec![None; arr.regions.len()];
    let mut region_quads: Vec<Vec<[u32; 4]>> = vec![Vec::new(); arr.regions.len()];
    let mut region_tris: Vec<Vec<[u32; 3]>> = vec![Vec::new(); arr.regions.len()];
    for (r, region) in arr.regions.iter().enumerate() {
        if !used.get(r).copied().unwrap_or(false) {
            continue;
        }
        // Each loop's node ids, from a curve's start, every curve's last node left to the next.
        let mut loops_ids: Vec<Vec<u32>> = Vec::with_capacity(region.loops.len());
        for lp in &region.loops {
            let mut ids = Vec::new();
            for &(c, fwd) in lp {
                let mut seq: Vec<u32> = curve_nodes.get(c).cloned().unwrap_or_default();
                if !fwd {
                    seq.reverse();
                }
                seq.pop();
                ids.extend(seq);
            }
            loops_ids.push(ids);
        }
        let at = |i: u32| nodes.get(i as usize).copied().unwrap_or([0.0; 2]);
        // Each loop's sides: each curve's nodes as placed and its polyline, the loop's way.
        let loops: Vec<Vec<Side>> = region
            .loops
            .iter()
            .map(|lp| {
                lp.iter()
                    .map(|&(c, fwd)| {
                        let mut ids: Vec<u32> = curve_nodes.get(c).cloned().unwrap_or_default();
                        if !fwd {
                            ids.reverse();
                        }
                        Side { nodes: ids.iter().map(|&i| at(i)).collect(), geometry: oriented(c, fwd) }
                    })
                    .collect()
            })
            .collect();
        let m = shell_region(&loops, all_quad, opts).map_err(|e| region_error(r, e))?;
        if let Some(slot) = plans.get_mut(r) {
            *slot = Some(m.plan.clone());
        }
        // The region's boundary nodes are its loops' ids; the rest are new.
        let mut local: Vec<u32> = loops_ids.concat();
        for q in m.nodes.iter().skip(local.len()) {
            nodes.push(*q);
            local.push(u32::try_from(nodes.len() - 1).map_err(|_| Error::Limit("the section has too many nodes".into()))?);
        }
        let map = |v: u32| local.get(v as usize).copied().unwrap_or(0);
        if let Some(slot) = region_quads.get_mut(r) {
            slot.extend(m.quads.iter().map(|q| q.map(map)));
        }
        if let Some(slot) = region_tris.get_mut(r) {
            slot.extend(m.tris.iter().map(|t| t.map(map)));
        }
    }
    Ok(Section { nodes, quads: region_quads, tris: region_tris, plans, mids })
}

/// The point of polyline `poly` nearest `p` (`p` itself for an empty one).
fn on_polyline(poly: &[Q], p: Q) -> Q {
    poly.windows(2)
        .map(|w| {
            let (d, t) = super::arrangement::seg_dist2(p, w[0], w[1]);
            (d, [w[0][0] + t * (w[1][0] - w[0][0]), w[0][1] + t * (w[1][1] - w[0][1])])
        })
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map_or(p, |x| x.1)
}

/// A planar region's mesh from [`shell_region`]: its nodes, the loops' points first in their
/// order, then the inside; its quadrilaterals and triangles, counterclockwise.
pub(crate) struct RegionMesh {
    pub nodes: Vec<Q>,
    pub quads: Vec<[u32; 4]>,
    pub tris: Vec<[u32; 3]>,
    pub plan: RegionPlan,
}

/// One side of a region's loop: a curve's nodes as placed, along the loop, and the curve itself
/// the same way.
pub(crate) struct Side {
    pub nodes: Vec<Q>,
    pub geometry: Vec<Q>,
}

/// Of a cross-section region's spacing, the shortest side it takes ([`shell_region`]): far below
/// what any seed's grading gives (a bias of 1024 over six divisions leaves 0.4 % of the spacing),
/// and far above a sliver's (0.0002 %).
const SLIVER_SIDE: f64 = 1e-4;

/// The shortest side of `loops` when it is a sliver against the spacing `size` ([`SLIVER_SIDE`]).
fn sliver_side(loops: &[Vec<Q>], size: f64) -> Option<f64> {
    let shortest = loops
        .iter()
        .flat_map(|l| (0..l.len()).filter_map(move |i| Some((*l.get(i)?, *l.get((i + 1) % l.len())?))))
        .map(|(a, b)| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt())
        .fold(f64::INFINITY, f64::min);
    (size > 0.0 && shortest < SLIVER_SIDE * size).then_some(shortest)
}

/// The planar region inside `loops` (each a loop's sides; the outer one counterclockwise, the
/// holes clockwise) meshed by the shell mesher ([`crate::shell`]) on the sides as held curves
/// (their nodes as given, their geometry measuring the corners, which turn by more than
/// [`region::CORNER_TURN`]), its inside paved, mapped, submapped, ringed or butterflied as the
/// shell mesher plans it, at the loops' mean spacing. All quadrilaterals (`all_quad`: every side's
/// count even, each other node the midpoint the shell's split holds) or quad-dominant
/// (quadrilaterals and triangles).
pub(crate) fn shell_region(sides: &[Vec<Side>], all_quad: bool, opts: &QuadOptions) -> Result<RegionMesh> {
    use crate::shell::{HeldCurve, ShellInput, ShellKind, ShellOptions, shell_mesh};
    use crate::tet::geometry::AnalyticSurface;
    // Every point as the triangulator snaps it into the exact predicates' domain (a negative zero,
    // or a magnitude below it, is zero), so the held curves' nodes are the soup's points bit for
    // bit.
    let snap = |q: Q| q.map(crate::predicates::snap_to_domain);
    let lift = |q: Q| {
        let [x, y] = snap(q);
        [x, y, 0.0]
    };
    let plane = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] })];
    // The loops' points: their sides' nodes, each side's last left to the next.
    let loops: Vec<Vec<Q>> =
        sides.iter().map(|l| l.iter().flat_map(|s| s.nodes.iter().take(s.nodes.len().saturating_sub(1)).copied()).collect()).collect();
    // The curves the shell holds: every node, or every other one (the rest its midpoints).
    let step = if all_quad { 2 } else { 1 };
    if all_quad && sides.iter().flatten().any(|s| s.nodes.len() % 2 == 0) {
        return Err(Error::Failed("an all-quadrilateral section needs even loops".into()));
    }
    let mut held: Vec<HeldCurve> = Vec::new();
    for s in sides.iter().flatten() {
        let nodes: Vec<[f64; 3]> = s.nodes.iter().step_by(step).map(|&q| lift(q)).collect();
        let mids: Vec<[f64; 3]> = if all_quad { s.nodes.iter().skip(1).step_by(2).map(|&q| lift(q)).collect() } else { Vec::new() };
        held.push(HeldCurve { nodes, mids, geometry: s.geometry.iter().map(|&q| lift(q)).collect() });
    }
    let (mut spacing, mut edges) = (0.0, 0usize);
    for l in &loops {
        let n = l.len();
        for i in 0..n {
            let (Some(&a), Some(&b)) = (l.get(i), l.get((i + 1) % n)) else { continue };
            spacing += ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
            edges += 1;
        }
    }
    // The elements' size: the loops' spacing, which the interval assignment set.
    let size = if edges > 0 { spacing / edges as f64 } else { 0.0 };
    // A side ten thousand times shorter than the spacing (two loop points all but on top of each
    // other) is a sliver of the outlines' arrangement: no seed grades a curve that far, no element
    // can take it, and the shell mesher would grind on it for minutes before failing. Refused at once.
    if let Some(shortest) = sliver_side(&loops, size) {
        return Err(Error::Failed(format!(
            "a cross-section region has a side of {shortest:e}, far below its spacing of {size:e}: a sliver where outlines nearly meet"
        )));
    }
    let coarse: Vec<Vec<Q>> = loops.iter().map(|l| l.iter().copied().step_by(step).collect()).collect();
    let soup = crate::quad::free_tri_mesh(&coarse, &crate::size::UniformSize(size * step as f64), opts)?;
    // The soup's boundary is the loops' points, and no free point of it lies on a held edge
    // (decided exactly): a curve's division points are loop vertices, never free points.
    if soup.boundary_nodes != coarse.iter().map(Vec::len).sum::<usize>() {
        return Err(Error::Failed("a cross-section region's triangulation dropped a point of its loops".into()));
    }
    for p in soup.nodes.iter().skip(soup.boundary_nodes) {
        if let Some((a, b)) = on_loop_edge(&coarse, *p)? {
            return Err(Error::Failed(format!(
                "a free point of a cross-section region, ({:.6}, {:.6}), lies on its held edge from ({:.6}, {:.6}) to ({:.6}, {:.6})",
                p[0], p[1], a[0], a[1], b[0], b[1]
            )));
        }
    }
    let positions: Vec<[f64; 3]> = soup.nodes.iter().map(|&q| lift(q)).collect();
    let tri_face = vec![0u32; soup.triangles.len()];
    let input = ShellInput {
        positions: &positions,
        triangles: &soup.triangles,
        tri_face: &tri_face,
        weld_distance: 0.0,
        analytic: &plane,
        imprint_distance: 0.0,
    };
    let kind = if all_quad { ShellKind::Quad4 } else { ShellKind::QuadDominant };
    let m = shell_mesh(
        &input,
        &ShellOptions { size, kind, held, corner_angle: region::CORNER_TURN, max_elements: opts.max_elements, ..ShellOptions::default() },
    )?;
    let grids = m.report.mapped + m.report.submapped + m.report.o_grids;
    let least = m
        .quads
        .iter()
        .map(|q| crate::quality::shape::quad_scaled_jacobian(q.map(|v| m.points.get(v as usize).copied().unwrap_or([0.0; 3]))))
        .fold(1.0, f64::min);
    let plan = RegionPlan {
        gridded: grids > 0 && m.report.free_elements == 0,
        least,
        left_out: m.report.left_out.iter().map(|(_, why)| why.clone()).collect(),
    };
    // The shell's points: the loops' points where they are exactly, else new after them.
    let mut known: HashMap<[u64; 2], u32> = HashMap::new();
    for (i, q) in loops.iter().flatten().enumerate() {
        known.insert(snap(*q).map(f64::to_bits), u32::try_from(i).map_err(|_| Error::Limit("the region has too many points".into()))?);
    }
    let mut nodes: Vec<Q> = loops.concat();
    let mut local: Vec<u32> = Vec::with_capacity(m.points.len());
    for p in &m.points {
        let q = [p[0], p[1]];
        let id = match known.get(&q.map(f64::to_bits)) {
            Some(&i) => i,
            None => {
                nodes.push(q);
                u32::try_from(nodes.len() - 1).map_err(|_| Error::Limit("the region has too many nodes".into()))?
            }
        };
        local.push(id);
    }
    let map = |v: u32| local.get(v as usize).copied().unwrap_or(0);
    Ok(RegionMesh { nodes, quads: m.quads.iter().map(|q| q.map(map)).collect(), tris: m.triangles.iter().map(|t| t.map(map)).collect(), plan })
}

/// The nodes of every curve on the counts `counts` (`place` as for [`shell_section`]), curve ends
/// shared at the arrangement's points, and each curve's node ids.
fn curve_nodes(arr: &Arrangement, counts: &[usize], place: &dyn Fn(usize, usize) -> Result<Vec<Q>>) -> Result<(Vec<Q>, Vec<Vec<u32>>)> {
    let mut nodes: Vec<Q> = Vec::new();
    let mut point_node: HashMap<usize, u32> = HashMap::new();
    let mut curve_nodes: Vec<Vec<u32>> = Vec::with_capacity(arr.curves.len());
    for (c, curve) in arr.curves.iter().enumerate() {
        let n = counts.get(c).copied().unwrap_or(1);
        let pts = place(c, n)?;
        let mut ids = Vec::with_capacity(pts.len());
        let last = pts.len().saturating_sub(1);
        for (k, p) in pts.iter().enumerate() {
            let end = if k == 0 {
                curve.points.first()
            } else if k == last {
                curve.points.last()
            } else {
                None
            };
            let id = match end {
                Some(&pid) => *point_node.entry(pid).or_insert_with(|| {
                    nodes.push(arr.points.get(pid).copied().unwrap_or([0.0; 2]));
                    nodes.len() as u32 - 1
                }),
                None => {
                    nodes.push(*p);
                    nodes.len() as u32 - 1
                }
            };
            ids.push(id);
        }
        curve_nodes.push(ids);
    }
    Ok((nodes, curve_nodes))
}

fn region_error(r: usize, e: Error) -> Error {
    match e {
        Error::Limit(m) => Error::Limit(m),
        other => Error::Failed(format!("cross-section region {r}: {other}")),
    }
}

#[cfg(test)]
mod tests {
    /// A square region whose bottom side has a sliver 1e-7 long at a corner is refused at once,
    /// naming the sliver, where the shell mesher would grind on it.
    #[test]
    fn a_sliver_side_is_refused_at_once() {
        let side = |pts: &[[f64; 2]]| super::Side { nodes: pts.to_vec(), geometry: pts.to_vec() };
        let loops = vec![vec![
            side(&[[0.0, 0.0], [1e-7, 0.0], [3.0, 0.0], [6.0, 0.0]]),
            side(&[[6.0, 0.0], [6.0, 3.0], [6.0, 6.0]]),
            side(&[[6.0, 6.0], [3.0, 6.0], [0.0, 6.0]]),
            side(&[[0.0, 6.0], [0.0, 3.0], [0.0, 0.0]]),
        ]];
        let e = super::shell_region(&loops, false, &crate::quad::QuadOptions::default()).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("sliver where outlines nearly meet"), "{e}");
    }

    /// A side graded short on purpose (a bias of 1024 over six divisions of a 4 × 2 rectangle) is
    /// no sliver; a side 1e-7 long is.
    #[test]
    fn grading_is_no_sliver() {
        let ratio = 1024f64.powf(0.2);
        let first = 4.0 * (ratio - 1.0) / (ratio.powi(6) - 1.0);
        let mut xs = vec![0.0];
        let mut step = first;
        for _ in 0..6 {
            let next = xs.last().copied().unwrap_or(0.0) + step;
            xs.push(next);
            step *= ratio;
        }
        let mut graded: Vec<[f64; 2]> = xs.iter().map(|&x| [x, 0.0]).collect();
        graded.extend([[4.0, 1.0], [4.0, 2.0], [0.0, 2.0], [0.0, 1.0]]);
        let spacing = 12.0 / graded.len() as f64;
        assert_eq!(super::sliver_side(&[graded], spacing), None);
        let sliver = vec![[0.0, 0.0], [1e-7, 0.0], [6.0, 0.0], [6.0, 6.0], [0.0, 6.0]];
        assert!(super::sliver_side(&[sliver], 3.0).is_some());
    }

    /// A cut ending 0.59 mm from a loop vertex at size 3 ends on the vertex.
    #[test]
    fn a_cut_end_near_a_loop_vertex_takes_it() {
        let ends = [[53.0, 7.0], [125.0, 7.0]];
        let reach = crate::shell::COLLAPSE_BELOW * 3.0;
        assert_eq!(super::snap_end([53.59, 7.0], &ends, 1e-9, reach), [53.0, 7.0]);
        // Farther than the collapse length, and on the vertex already: kept.
        assert_eq!(super::snap_end([56.0, 7.0], &ends, 1e-9, reach), [56.0, 7.0]);
        assert_eq!(super::snap_end([53.0, 7.0], &ends, 1e-9, reach), [53.0, 7.0]);
    }

    /// A point on a loop's edge between its ends is found exactly; one beside it or at an end is not.
    #[test]
    fn a_point_on_a_held_edge_is_found() {
        let square = vec![vec![[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0]]];
        assert_eq!(super::on_loop_edge(&square, [1.0, 0.0]).unwrap(), Some(([0.0, 0.0], [3.0, 0.0])));
        assert_eq!(super::on_loop_edge(&square, [1.0, 1e-12]).unwrap(), None);
        assert_eq!(super::on_loop_edge(&square, [3.0, 0.0]).unwrap(), None);
    }

    /// Opposite sides are held to one count only where their grid is valid: an L-section whose fillet and rounded
    /// toe leave it four corners is no grid at any count, a rectangle and a tapered bar are.
    #[test]
    fn a_four_cornered_section_whose_grid_folds_is_seen() {
        let arc = |c: [f64; 2], r: f64, from: f64, to: f64| -> Vec<[f64; 2]> {
            (0..=12)
                .map(|k| {
                    let a = (from + (to - from) * f64::from(k) / 12.0).to_radians();
                    [c[0] + r * a.cos(), c[1] + r * a.sin()]
                })
                .collect()
        };
        let l = vec![
            vec![[0.0, 0.0], [2.0, 0.0]],
            vec![[2.0, 0.0], [2.0, 22.0]],
            arc([8.0, 22.0], 6.0, 180.0, 90.0),
            vec![[8.0, 28.0], [27.0, 28.0]],
            arc([27.0, 31.0], 3.0, -90.0, 0.0),
            vec![[30.0, 31.0], [30.0, 38.0]],
            vec![[30.0, 38.0], [0.0, 38.0]],
            vec![[0.0, 38.0], [0.0, 0.0]],
        ];
        for size in [7.62, 3.0, 1.0] {
            let goal = |k: usize| l[k].windows(2).map(|w| (w[0][0] - w[1][0]).hypot(w[0][1] - w[1][1])).sum::<f64>() / size;
            let goal = |k: usize| Some(goal(k));
            assert!(super::grid_folds(&l, [0, 1, 6, 7], &goal), "size {size}");
        }
        for top in [4.0, 10.0] {
            let p = [[0.0, 0.0], [10.0, 0.0], [top, 6.0], [0.0, 6.0]];
            let sides: Vec<Vec<[f64; 2]>> = (0..4).map(|k| vec![p[k], p[(k + 1) % 4]]).collect();
            assert!(!super::grid_folds(&sides, [0, 1, 2, 3], &|_| Some(5.0)), "top {top}");
        }
        // No grid is tried where one is over the mesher's limit, or a curve has no goal.
        for goal in [Some(1.0e6), Some(f64::INFINITY), None] {
            assert!(!super::grid_folds(&l, [0, 1, 6, 7], &|_| goal), "{goal:?}");
        }
    }

    /// A cut snapped along a round hole stays a cut only while it keeps out of the hole.
    #[test]
    fn a_snapped_cut_that_crosses_its_region_is_seen() {
        let outer = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let hole: Vec<[f64; 2]> = (0..16)
            .map(|k| {
                let a = -std::f64::consts::TAU * f64::from(k) / 16.0;
                [5.0 + 2.0 * a.cos(), 5.0 + 2.0 * a.sin()]
            })
            .collect();
        let loops = vec![outer, hole.clone()];
        // From the corner to the hole's nearest point: inside. To its far point: through the hole.
        let near = hole[6];
        let far = hole[14];
        assert!(super::inside_loops(&loops, [0.0, 0.0], near, 1e-9), "{near:?}");
        assert!(!super::inside_loops(&loops, [0.0, 0.0], far, 1e-9), "{far:?}");
    }
}
