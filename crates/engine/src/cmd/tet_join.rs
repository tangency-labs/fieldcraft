//! One triangulation of the faces where bodies touch, for tetrahedral meshes that conform there.
//!
//! The bodies' faces that touch are found on their tessellations as a bond finds them
//! ([`fieldcraft_fcm::touching`], within [`fieldcraft_fcm_step::bond_tolerance`] of the chordal
//! tolerance). Where one face of a touching pair covers the other whole (the same face of two
//! cells, or a small face on a larger one), the covered face is left out and the bodies' skins
//! are remeshed together at the element size ([`fieldcraft_mesh::shell`]). Before that, each
//! body's tessellation points that lie inside another body's edge split that edge (the
//! T-junctions of two bodies tessellated apart along an edge they share), so every edge the
//! bodies share is one curve of the remesh; the shell mesher then stitches and imprints across
//! bodies, so the covered face's rim is put into the covering face and every face shares its
//! rim's nodes with its neighbours. The covering face's triangles inside that rim then stand for
//! the covered face too, turned to face its body's outside. Both bodies are meshed on these
//! boundaries with the shared faces frozen ([`QualityOptions::frozen_faces`]): no point is put on
//! them and none of their triangles changes, so the tetrahedra on the two sides meet face for
//! face and their nodes merge.
//!
//! Every body's boundary must come out closed. Where one does not, the pairs on the faces at its
//! open edges (else every pair of that body) are refused, each named with why, and the rest are
//! remeshed again: at most one round per pair.
//!
//! [`QualityOptions::frozen_faces`]: fieldcraft_mesh::tet::QualityOptions::frozen_faces

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::{Design, SurfaceMesh};
use fieldcraft_mesh::shell::{DEFAULT_MAX_ELEMENTS, ShellInput, ShellOptions, shell_mesh};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::tet::geometry::closest_on_triangle;

use super::hex::Input;
use crate::{EngineError, Result};

type P = [f64; 3];

/// A point is inside an edge when its parameter is this far from the ends (as stitching takes
/// it).
const INSIDE: f64 = 1e-9; // unit-factors: a fraction of the edge

/// A face of one body (`keep`) whose triangles stand for a face of another (`drop`) it covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Pair {
    keep: (usize, u32),
    drop: (usize, u32),
}

/// What [`share`] did.
#[derive(Debug, Default)]
pub(super) struct Shared {
    /// Per body (in the order of the inputs), the faces to freeze.
    pub(super) frozen: Vec<Vec<u32>>,
    /// Touching face pairs meshed on one triangulation.
    pub(super) pairs: usize,
    /// The touching faces that keep their own triangulations, each with why.
    pub(super) refused: Vec<String>,
}

/// The remeshed boundaries of the bodies a set of pairs involves.
struct Built {
    /// Per body: its triangles (into `points`) and each one's face.
    boundaries: BTreeMap<usize, (Vec<[u32; 3]>, Vec<u32>)>,
    points: Vec<P>,
    /// Free edges the remesh could not put into the faces they lie on.
    left: usize,
}

/// An edge of a body's boundary on other than two triangles.
struct Open {
    body: usize,
    /// The faces of the triangles on it.
    faces: BTreeSet<u32>,
    at: (P, P),
    triangles: usize,
}

/// The area and the rim length of face `f` of `mesh`.
fn face_measure(mesh: &SurfaceMesh, f: u32) -> (f64, f64) {
    let at = |v: u32| mesh.positions.get(v as usize).copied().unwrap_or([0.0; 3]);
    let mut area = 0.0;
    let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for (t, _) in mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, g)| **g == f) {
        let [a, b, c] = t.map(at);
        area += 0.5 * norm(cross(sub(b, a), sub(c, a)));
        for k in 0..3 {
            let (u, v) = (t[k], t[(k + 1) % 3]);
            *uses.entry((u.min(v), u.max(v))).or_default() += 1;
        }
    }
    let rim = uses.iter().filter(|(_, n)| **n == 1).map(|((u, v), _)| norm(sub(at(*v), at(*u)))).sum();
    (area, rim)
}

/// Put one triangulation of the touching faces of `inputs` (meshed at `size`, tessellated within
/// `chordal`) into both bodies' boundaries, and say which faces to freeze. `inputs` change only
/// where faces are shared.
pub(super) fn share(design: &Design, inputs: &mut [Input], size: f64, chordal: f64) -> Result<Shared> {
    let mut out = Shared { frozen: vec![Vec::new(); inputs.len()], ..Shared::default() };
    if inputs.len() < 2 {
        return Ok(out);
    }
    if let Some(b) = inputs.iter().find(|b| !b.seeds.is_empty()) {
        out.refused.push(format!("every touching face: body `{}` has edge seeds, whose nodes a shared triangulation would not keep", b.name));
        return Ok(out);
    }
    let reach = fieldcraft_fcm_step::bond_tolerance(chordal, chordal);
    let pairs = covering_pairs(inputs, reach, chordal)?;
    let name = |(b, f): (usize, u32)| -> String {
        let input = inputs.get(b);
        let face = input.and_then(|i| i.face_names.get(f as usize)).map_or_else(|| f.to_string(), Clone::clone);
        format!("`{face}` of `{}`", input.map_or("?", |i| i.name.as_str()))
    };
    let mut live = vec![true; pairs.len()];
    for _ in 0..=pairs.len() {
        let chosen: Vec<Pair> = pairs.iter().zip(&live).filter(|(_, l)| **l).map(|(p, _)| *p).collect();
        if chosen.is_empty() {
            return Ok(out);
        }
        let built = build(design, inputs, &chosen, size, reach)?;
        let open = open_edges(&built);
        if open.is_empty() {
            install(inputs, built);
            for pair in &chosen {
                for (b, f) in [pair.keep, pair.drop] {
                    if let Some(list) = out.frozen.get_mut(b) {
                        list.push(f);
                    }
                }
            }
            for list in &mut out.frozen {
                list.sort_unstable();
                list.dedup();
            }
            out.pairs = chosen.len();
            return Ok(out);
        }
        // Refuse the pairs on the faces at the open edges; a body whose open edges are on none of
        // its pairs' faces refuses all of its pairs.
        for o in &open {
            let on = |face: (usize, u32)| face.0 == o.body && o.faces.contains(&face.1);
            let mut hit: Vec<usize> = (0..pairs.len()).filter(|&i| live[i] && pairs.get(i).is_some_and(|p| on(p.keep) || on(p.drop))).collect();
            if hit.is_empty() {
                hit = (0..pairs.len()).filter(|&i| live[i] && pairs.get(i).is_some_and(|p| p.keep.0 == o.body || p.drop.0 == o.body)).collect();
            }
            for i in hit {
                let Some(pair) = pairs.get(i) else { continue };
                live[i] = false;
                out.refused.push(format!(
                    "{} and {}: with them shared, body `{}`'s boundary has an edge on {} triangles (at {:?}–{:?}; {} free edges were not put into the faces they lie on)",
                    name(pair.keep),
                    name(pair.drop),
                    inputs.get(o.body).map_or("?", |i| i.name.as_str()),
                    o.triangles,
                    o.at.0,
                    o.at.1,
                    built.left
                ));
            }
        }
    }
    Ok(out)
}

/// The touching pairs of faces of `inputs` where one covers the other whole, each face standing
/// for others or stood for (once), never both.
fn covering_pairs(inputs: &[Input], reach: f64, chordal: f64) -> Result<Vec<Pair>> {
    let mut surfaces = Vec::with_capacity(inputs.len());
    for b in inputs {
        let options = SurfaceOptions { weld_distance: b.mesh.weld_distance, ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&b.mesh.positions, &b.mesh.triangles, &b.mesh.tri_face, &options)
            .map_err(|e| EngineError::context(format!("body `{}`", b.name), e))?;
        surfaces.push(surface);
    }
    let refs: Vec<&BoundarySurface> = surfaces.iter().collect();
    let touches = fieldcraft_fcm::touching(&refs, |_, _| reach, |_| chordal).map_err(fieldcraft_fcm_step::Error::from)?;
    // A face covers the other whole where the area they share is the other's, short of at most
    // a band as wide as the reach along its rim.
    let measure = |(b, f): (usize, u32)| inputs.get(b).map_or((0.0, 0.0), |i| face_measure(&i.mesh, f));
    let mut kept: BTreeSet<(usize, u32)> = BTreeSet::new();
    let mut dropped: BTreeSet<(usize, u32)> = BTreeSet::new();
    let mut pairs = Vec::new();
    for t in &touches {
        let covered = |face: (usize, u32)| {
            let (area, rim) = measure(face);
            (t.area - area).abs() <= reach * rim
        };
        let pair = if covered(t.second) {
            Pair { keep: t.first, drop: t.second }
        } else if covered(t.first) {
            Pair { keep: t.second, drop: t.first }
        } else {
            continue;
        };
        if dropped.contains(&pair.keep) || dropped.contains(&pair.drop) || kept.contains(&pair.drop) {
            continue;
        }
        kept.insert(pair.keep);
        dropped.insert(pair.drop);
        pairs.push(pair);
    }
    Ok(pairs)
}

/// The bodies `pairs` involve remeshed together at `size` with the covered faces left out, and
/// each body's boundary from it.
fn build(design: &Design, inputs: &[Input], pairs: &[Pair], size: f64, reach: f64) -> Result<Built> {
    let involved: BTreeSet<usize> = pairs.iter().flat_map(|p| [p.keep.0, p.drop.0]).collect();
    let dropped: BTreeSet<(usize, u32)> = pairs.iter().map(|p| p.drop).collect();
    let too_many = || EngineError::Params("too many points or faces to share the touching faces".into());
    // One surface of the bodies, faces numbered across them, the covered faces left out.
    let mut soup = SurfaceMesh::default();
    let mut owner: Vec<(usize, u32)> = Vec::new();
    let mut first_face: BTreeMap<usize, u32> = BTreeMap::new();
    let mut analytic = Vec::new();
    for &b in &involved {
        let Some(input) = inputs.get(b) else { continue };
        let base = u32::try_from(soup.positions.len()).map_err(|_| too_many())?;
        let faces = u32::try_from(input.face_names.len()).map_err(|_| too_many())?;
        if let Some(f) = input.mesh.tri_face.iter().find(|f| **f >= faces) {
            return Err(EngineError::Mesh(fieldcraft_mesh::Error::Failed(format!(
                "body `{}`: its tessellation tags a triangle with face {f} of {faces}",
                input.name
            ))));
        }
        let first = u32::try_from(owner.len()).map_err(|_| too_many())?;
        first_face.insert(b, first);
        soup.positions.extend(&input.mesh.positions);
        for (t, &f) in input.mesh.triangles.iter().zip(&input.mesh.tri_face) {
            if !dropped.contains(&(b, f)) {
                soup.triangles.push(t.map(|v| v + base));
                soup.tri_face.push(first + f);
            }
        }
        soup.weld_distance = soup.weld_distance.max(input.mesh.weld_distance);
        owner.extend((0..faces).map(|f| (b, f)));
        let mut surfaces = design.body(&input.name).map(super::mesh::analytic_surfaces).unwrap_or_default();
        surfaces.resize(faces as usize, None);
        analytic.extend(surfaces);
    }
    split_t_junctions(&mut soup, reach)?;
    // The bodies' chords of an edge they share lie up to a tolerance from it each.
    let (soup, _) = fieldcraft_geometry::stitch::stitch(&soup, reach)?;
    let shell = ShellInput {
        positions: &soup.positions,
        triangles: &soup.triangles,
        tri_face: &soup.tri_face,
        weld_distance: soup.weld_distance,
        analytic: &analytic,
        imprint_distance: reach,
    };
    let mesh = shell_mesh(&shell, &ShellOptions { size, max_elements: DEFAULT_MAX_ELEMENTS, ..ShellOptions::default() })
        .map_err(|e| EngineError::context("sharing the touching faces' triangles".to_string(), e))?;

    // Each body's boundary: its own faces, and the covering faces' triangles inside the rims of
    // the faces they cover, turned over.
    let point = |v: u32| mesh.points.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
    let mut boundaries: BTreeMap<usize, (Vec<[u32; 3]>, Vec<u32>)> = involved.iter().map(|&b| (b, (Vec::new(), Vec::new()))).collect();
    for (t, &g) in mesh.triangles.iter().zip(&mesh.tri_face) {
        if let Some(&(b, f)) = owner.get(g as usize)
            && let Some(x) = boundaries.get_mut(&b)
        {
            x.0.push(*t);
            x.1.push(f);
        }
    }
    for pair in pairs {
        let (Some(&first), Some(other)) = (first_face.get(&pair.keep.0), inputs.get(pair.drop.0)) else { continue };
        let keep = first + pair.keep.1;
        let at = |v: u32| other.mesh.positions.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
        let covered: Vec<[P; 3]> =
            other.mesh.triangles.iter().zip(&other.mesh.tri_face).filter(|(_, f)| **f == pair.drop.1).map(|(t, _)| t.map(at)).collect();
        let on_covered = |p: P| covered.iter().any(|&[a, b, c]| norm(sub(closest_on_triangle(p, a, b, c), p)) <= reach);
        let inside: Vec<[u32; 3]> = mesh
            .triangles
            .iter()
            .zip(&mesh.tri_face)
            .filter(|(t, g)| **g == keep && t.iter().all(|&v| on_covered(point(v))))
            .map(|(t, _)| *t)
            .collect();
        if let Some(x) = boundaries.get_mut(&pair.drop.0) {
            for t in inside {
                x.0.push([t[0], t[2], t[1]]);
                x.1.push(pair.drop.1);
            }
        }
    }
    Ok(Built { boundaries, left: mesh.report.imprinted.left, points: mesh.points })
}

/// The edges of each boundary of `built` on other than two triangles.
fn open_edges(built: &Built) -> Vec<Open> {
    let point = |v: u32| built.points.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
    let mut out = Vec::new();
    for (&body, (tris, faces)) in &built.boundaries {
        let mut uses: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
        for (t, &f) in tris.iter().zip(faces) {
            for k in 0..3 {
                let (u, v) = (t[k], t[(k + 1) % 3]);
                uses.entry((u.min(v), u.max(v))).or_default().push(f);
            }
        }
        for ((u, v), on) in uses {
            if on.len() != 2 {
                out.push(Open { body, triangles: on.len(), faces: on.into_iter().collect(), at: (point(u), point(v)) });
            }
        }
    }
    out
}

/// Each body's input mesh replaced by its boundary in `built`.
fn install(inputs: &mut [Input], built: Built) {
    let point = |v: u32| built.points.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
    for (b, (tris, faces)) in built.boundaries {
        let Some(input) = inputs.get_mut(b) else { continue };
        let mut new: BTreeMap<u32, u32> = BTreeMap::new();
        let mut positions: Vec<P> = Vec::new();
        let mut triangles = Vec::with_capacity(tris.len());
        for t in tris {
            triangles.push(t.map(|v| {
                *new.entry(v).or_insert_with(|| {
                    positions.push(point(v));
                    (positions.len() - 1) as u32
                })
            }));
        }
        input.mesh.positions = positions;
        input.mesh.triangles = triangles;
        input.mesh.tri_face = faces;
    }
}

/// Split every edge of `soup` through the points of it that lie inside the edge within `reach`
/// and away from its ends: where bodies tessellated apart share an edge, one has points the
/// other's chord runs past, and the edge is then one curve for both. Each split halves the
/// triangles on the edge through the point (their tags kept), as stitching splits an open edge.
fn split_t_junctions(soup: &mut SurfaceMesh, reach: f64) -> Result<()> {
    let pts = soup.positions.clone();
    let at = |v: u32| pts.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
    // The edges and the triangles on each.
    let mut on: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (t, tri) in soup.triangles.iter().enumerate() {
        for k in 0..3 {
            let (u, v) = (tri[k], tri[(k + 1) % 3]);
            on.entry((u.min(v), u.max(v))).or_default().push(t);
        }
    }
    let used: BTreeSet<u32> = soup.triangles.iter().flatten().copied().collect();
    // A grid of the points, cells as large as the mean edge.
    let mean = on.keys().map(|&(u, v)| norm(sub(at(v), at(u)))).sum::<f64>() / on.len().max(1) as f64;
    let cell = mean.max(reach);
    if !(cell > 0.0 && cell.is_finite()) {
        return Ok(());
    }
    let key = |p: P| p.map(|c| (c / cell).floor() as i64);
    let mut grid: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
    for &v in &used {
        grid.entry(key(at(v))).or_default().push(v);
    }
    // Per edge, the points inside it, by their parameter along it.
    let mut splits: Vec<((u32, u32), Vec<(f64, u32)>)> = Vec::new();
    for &(u, v) in on.keys() {
        let (a, b) = (at(u), at(v));
        let d = sub(b, a);
        let len2 = d.iter().map(|x| x * x).sum::<f64>();
        if !(len2 > 0.0) {
            continue;
        }
        let (lo, hi) = (key([0, 1, 2].map(|k| a[k].min(b[k]) - reach)), key([0, 1, 2].map(|k| a[k].max(b[k]) + reach)));
        let mut inside: Vec<(f64, u32)> = Vec::new();
        for (_, list) in grid.range(lo..=hi) {
            for &w in list {
                let p = at(w);
                if w == u || w == v || (0..3).any(|k| p[k] < a[k].min(b[k]) - reach || p[k] > a[k].max(b[k]) + reach) {
                    continue;
                }
                let s = [0, 1, 2].map(|k| p[k] - a[k]).iter().zip(&d).map(|(x, y)| x * y).sum::<f64>() / len2;
                let foot = [0, 1, 2].map(|k| a[k] + s * d[k]);
                if s > INSIDE && s < 1.0 - INSIDE && norm(sub(p, foot)) <= reach && norm(sub(p, a)) > reach && norm(sub(p, b)) > reach {
                    inside.push((s, w));
                }
            }
        }
        if !inside.is_empty() {
            inside.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            inside.dedup_by_key(|x| x.1);
            splits.push(((u, v), inside));
        }
    }
    // Split each edge at its points in turn, from its first end.
    for ((u, v), inside) in splits {
        let mut from = u;
        for (_, w) in inside {
            let edge = (from.min(v), from.max(v));
            let tris = on.remove(&edge).unwrap_or_default();
            for t in tris {
                let Some(tri) = soup.triangles.get(t).copied() else { continue };
                let Some(k) = (0..3).find(|&k| {
                    let (x, y) = (tri[k], tri[(k + 1) % 3]);
                    (x, y) == (from, v) || (x, y) == (v, from)
                }) else {
                    continue;
                };
                let (s, e, o) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
                if o == w {
                    // A triangle with the point as its own corner on this edge has no area.
                    continue;
                }
                let tag = soup.tri_face.get(t).copied().unwrap_or(0);
                if let Some(slot) = soup.triangles.get_mut(t) {
                    *slot = [s, w, o];
                }
                let t2 = soup.triangles.len();
                soup.triangles.push([w, e, o]);
                soup.tri_face.push(tag);
                // The edges the halves change.
                if let Some(list) = on.get_mut(&(e.min(o), e.max(o))) {
                    list.retain(|&x| x != t);
                    list.push(t2);
                }
                on.entry((s.min(w), s.max(w))).or_default().push(t);
                on.entry((w.min(e), w.max(e))).or_default().push(t2);
                on.entry((w.min(o), w.max(o))).or_default().extend([t, t2]);
            }
            from = w;
        }
    }
    Ok(())
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: P, b: P) -> P {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: P) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
