//! The mesh of a swept cross-section: the scheme of every filled region of the arrangement and its
//! interval constraints, then, on the assigned counts, the nodes of every curve (shared by the
//! regions on either side) and each region's elements, from the shell mesher.

use std::collections::HashMap;

use super::arrangement::{Arrangement, Q};
use super::interval::Intervals;
use super::region::{self, Scheme};
use crate::quad::QuadOptions;
use crate::{Error, Result};

/// A meshed cross-section: its nodes and, per region of the arrangement, its quadrilaterals, its
/// triangles (a quad-dominant section's) and the scheme that made them (free for regions not
/// filled).
pub(crate) struct Section {
    pub nodes: Vec<Q>,
    pub quads: Vec<Vec<[u32; 4]>>,
    pub tris: Vec<Vec<[u32; 3]>>,
    pub schemes: Vec<Scheme>,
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
        let scheme = region::classify(&polylines);
        let vars: Vec<Vec<usize>> = region.loops.iter().map(|lp| lp.iter().map(|x| x.0).collect()).collect();
        region::constrain(ia, &vars, scheme);
        if let Some(slot) = schemes.get_mut(r) {
            *slot = scheme;
        }
    }
    schemes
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
    schemes: Vec<Scheme>,
    counts: &[usize],
    place: &dyn Fn(usize, usize) -> Result<Vec<Q>>,
    all_quad: bool,
    opts: &QuadOptions,
) -> Result<Section> {
    let (mut nodes, curve_nodes) = curve_nodes(arr, counts, place)?;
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
        let loops: Vec<Vec<Q>> = loops_ids.iter().map(|l| l.iter().map(|&i| at(i)).collect()).collect();
        let m = shell_region(&loops, all_quad, opts).map_err(|e| region_error(r, e))?;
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
    Ok(Section { nodes, quads: region_quads, tris: region_tris, schemes })
}

/// A planar region's mesh from [`shell_region`]: its nodes, the loops' points first in their
/// order, then the inside; its quadrilaterals and triangles, counterclockwise.
pub(crate) struct RegionMesh {
    pub nodes: Vec<Q>,
    pub quads: Vec<[u32; 4]>,
    pub tris: Vec<[u32; 3]>,
}

/// The planar region inside `loops` (the outer one counterclockwise, the holes clockwise) meshed
/// by the shell mesher ([`crate::shell`]) on the loops' points, held as given, its inside paved,
/// mapped, submapped or O-gridded as the shell mesher plans it, at the loops' mean spacing. All
/// quadrilaterals (`all_quad`: every loop's count even, each other point the midpoint the shell's
/// split holds) or quad-dominant (quadrilaterals and triangles).
pub(crate) fn shell_region(loops: &[Vec<Q>], all_quad: bool, opts: &QuadOptions) -> Result<RegionMesh> {
    use crate::shell::{HeldCurve, ShellInput, ShellKind, ShellOptions, shell_mesh};
    use crate::tet::geometry::AnalyticSurface;
    let lift = |q: Q| [q[0], q[1], 0.0];
    let plane = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] })];
    // The loops the shell meshes: every point, or every other one (the rest its midpoints).
    let step = if all_quad { 2 } else { 1 };
    if all_quad && loops.iter().any(|l| l.len() % 2 != 0) {
        return Err(Error::Failed("an all-quadrilateral section needs even loops".into()));
    }
    let mut held: Vec<HeldCurve> = Vec::new();
    let (mut spacing, mut edges) = (0.0, 0usize);
    for l in loops {
        let n = l.len();
        for i in (0..n).step_by(step) {
            let (Some(&a), Some(&b)) = (l.get(i), l.get((i + step) % n)) else { continue };
            let mids = if all_quad { l.get((i + 1) % n).map(|&m| vec![lift(m)]).unwrap_or_default() } else { Vec::new() };
            held.push(HeldCurve { nodes: vec![lift(a), lift(b)], mids, geometry: vec![lift(a), lift(b)] });
        }
        for i in 0..n {
            let (Some(&a), Some(&b)) = (l.get(i), l.get((i + 1) % n)) else { continue };
            spacing += ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
            edges += 1;
        }
    }
    // The elements' size: the loops' spacing, which the interval assignment set.
    let size = if edges > 0 { spacing / edges as f64 } else { 0.0 };
    let coarse: Vec<Vec<Q>> = loops.iter().map(|l| l.iter().copied().step_by(step).collect()).collect();
    let soup = crate::quad::free_tri_mesh(&coarse, &crate::size::UniformSize(size * step as f64), opts)?;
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
    let m = shell_mesh(&input, &ShellOptions { size, kind, held, max_elements: opts.max_elements, ..ShellOptions::default() })?;
    // The shell's points: the loops' points where they are exactly, else new after them.
    let mut known: HashMap<[u64; 2], u32> = HashMap::new();
    for (i, q) in loops.iter().flatten().enumerate() {
        known.insert(q.map(f64::to_bits), u32::try_from(i).map_err(|_| Error::Limit("the region has too many points".into()))?);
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
    Ok(RegionMesh { nodes, quads: m.quads.iter().map(|q| q.map(map)).collect(), tris: m.triangles.iter().map(|t| t.map(map)).collect() })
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
