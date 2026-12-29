//! One triangulation of the faces where bodies touch, for tetrahedral meshes that conform there.
//!
//! Automatic mode shares as many faces as possible. Strict mode uses the same contact search
//! and named sets, but requires every selected pair to pass one joint Tet4 recovery.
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
//! Planar faces that overlap in part are put together first: each one's outline is put into the
//! other ([`fieldcraft_mesh::shell::overlap::remainder`]), the second keeps only its part off the
//! first, and the first's triangles on it stand for the part they share, as above. That part may
//! still cover other faces whole and stand for them: one face of a body often touches several
//! bodies, and a touching pair left out would put two unshared sheets on each other in the remesh.
//!
//! Every body's boundary must come out closed. Where one does not, the pairs on the faces at its
//! open edges (else every pair of that body) are refused, each named with why, and the rest are
//! remeshed again: at most one round per pair. A joint remesh that fails refuses the pairs whose
//! faces lie within an element of where it failed, or else the pair whose addition to those
//! before it fails it (a binary search over the pairs); a pair whose outlines do not separate
//! the overlapping face is refused before. No failure of the sharing
//! fails automatic meshing: the refused pairs keep their own triangulations, reported in `shared`.
//!
//! Nothing is shared while an edge seed lies on one of the bodies: the joint remesh does not
//! place seeds' nodes. A seed on a body elsewhere in the design does not count.
//!
//! [`QualityOptions::frozen_faces`]: fieldcraft_mesh::tet::QualityOptions::frozen_faces

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::{Design, SurfaceMesh};
use fieldcraft_mesh::shell::overlap::Remainder;
use fieldcraft_mesh::shell::{DEFAULT_MAX_ELEMENTS, ShellInput, ShellOptions, shell_mesh};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::tet::geometry::closest_on_triangle;

use fieldcraft_mesh::cdt::CdtOptions;
use fieldcraft_mesh::seeds::{EdgeSeed, meets_surface};
use fieldcraft_mesh::tet::QualityOptions;
use fieldcraft_model::{GeometryRef, SeedConstraint};
use serde_json::Value;

use super::hex::{self, Input};
use super::mesh::{BodyTets, mesh_body};
use super::{seeds, sizes};
use crate::{EngineError, Result, Session};

mod selection;
mod strict;

use selection::Interface;
pub(super) use selection::{MAX_PAIRS, Mode, name_interfaces, selection, targets};

type P = [f64; 3];

/// A face of one body (`keep`) whose triangles stand for a face of another (`drop`) it covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Pair {
    keep: (usize, u32),
    drop: (usize, u32),
    /// The faces overlap in part: `drop` keeps its part off `keep` ([`Remainders`]).
    partial: bool,
}

/// Per face that a partial pair drops, its triangles off the other face: points and triangles.
type Remainders = BTreeMap<(usize, u32), (Vec<P>, Vec<[u32; 3]>)>;

/// What [`share`] did.
#[derive(Debug, Default)]
pub(super) struct Shared {
    /// Per body (in the order of the inputs), the faces to freeze.
    frozen: Vec<Vec<u32>>,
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

pub(super) struct Request<'a> {
    pub(super) params: &'a Value,
    pub(super) names: &'a [String],
    pub(super) cdt: &'a CdtOptions,
    pub(super) options: &'a QualityOptions,
    pub(super) quality: bool,
    pub(super) diagonal: Option<f64>,
}

// Keep per-body hard divisions before the general seed list coalesces coincident curves.
#[derive(Default)]
struct SeedRefs {
    edges: BTreeMap<String, GeometryRef>,
    rim: Vec<(usize, usize, GeometryRef, EdgeSeed)>,
}

fn resolved_seeds(s: &Session, pairs: &[Interface]) -> Result<(Vec<EdgeSeed>, SeedRefs)> {
    let mut faces = BTreeMap::new();
    for (i, pair) in pairs.iter().enumerate() {
        faces.insert(&pair.a, (i, 0));
        faces.insert(&pair.b, (i, 1));
    }
    let mut refs = SeedRefs::default();
    let seeds = seeds::edge_seeds_with_refs(s, |seed, edge, adjacent| {
        if faces.is_empty() {
            return;
        }
        if seed.constraint != SeedConstraint::Free {
            for face in adjacent {
                if let Some(&(pair, side)) = faces.get(face) {
                    refs.rim.push((pair, side, edge.clone(), seed.clone()));
                }
            }
        }
        refs.edges.insert(seed.name.clone(), edge);
    })?;
    Ok((seeds, refs))
}

/// Mesh all selected bodies before replacing any of them. Only automatic sharing may fall
/// back to separate triangulations. Explicit pairs must survive recovery and refinement.
pub(super) fn share(s: &Session, mode: &Mode, request: &Request<'_>) -> Result<(Vec<BodyTets>, Shared)> {
    let p = request.params;
    let strict_pairs = match mode {
        Mode::Together(pairs) => pairs.as_slice(),
        _ => &[],
    };
    let (seeds, refs) = resolved_seeds(s, strict_pairs)?;
    let mut inputs = hex::inputs_for(s, p, request.names, &seeds)?;
    let mut sizing = sizes::sizing(s)?;
    if let Mode::Together(pairs) = mode {
        let graded = sizing.with_graded_bodies(&request.names.iter().map(String::as_str).collect::<Vec<_>>());
        let bodies = strict::recover(s, request, &inputs, pairs, &refs, graded)?;
        return Ok((bodies, Shared { pairs: pairs.len(), ..Shared::default() }));
    }
    // The list has every body's seeds: a body takes those whose edge meets it, its own and those
    // on an edge a body beside it shares, and nothing from a body elsewhere (#2022).
    let given = hex::number(p, "tolerance")?;
    for Input { seeds, mesh, diagonal, .. } in &mut inputs {
        let chordal = given.unwrap_or(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * *diagonal);
        seeds.retain(|seed| meets_surface(seed, &mesh.positions, &mesh.triangles, chordal));
    }
    let shared = match (request.diagonal, s.design.as_deref(), hex::number(p, "size")?, hex::number(p, "tolerance")?) {
        (Some(_), Some(design), Some(size), Some(tolerance)) => {
            let inherited = if p.get("grading").is_some() { request.options.grading } else { sizing.growth };
            sizing = sizing.joint_at(&request.names.iter().map(String::as_str).collect::<Vec<_>>(), inherited);
            match automatic(design, &mut inputs, size, tolerance) {
                Ok(shared) => shared,
                Err(e) if e.is_cancelled() => return Err(e),
                Err(e) => Shared { refused: vec![format!("every touching face: sharing their triangles failed ({e})")], ..Default::default() },
            }
        }
        _ => Shared::default(),
    };
    let several = inputs.len() > 1;
    let mut meshed = Vec::with_capacity(inputs.len());
    for (i, input) in inputs.into_iter().enumerate() {
        let mut options = sizing.tet_options(&input.name, p, request.options);
        options.frozen_faces = shared.frozen.get(i).cloned().unwrap_or_default();
        meshed.push(mesh_body(s.design.as_deref(), p, input, request.cdt, &options, request.quality, several)?);
    }
    Ok((meshed, shared))
}

/// Put one triangulation of the touching faces of `inputs` (meshed at `size`, tessellated within
/// `chordal`) into both bodies' boundaries, and say which faces to freeze. `inputs` change only
/// where faces are shared.
fn automatic(design: &Design, inputs: &mut [Input], size: f64, chordal: f64) -> Result<Shared> {
    let mut out = Shared { frozen: vec![Vec::new(); inputs.len()], ..Shared::default() };
    if inputs.len() < 2 {
        return Ok(out);
    }
    if let Some((b, seed)) = inputs.iter().find_map(|b| Some((b, b.seeds.first()?))) {
        out.refused.push(format!(
            "every touching face: the edge seed {} lies on body `{}`, and a shared triangulation would not keep its nodes",
            seed.describe(),
            b.name
        ));
        return Ok(out);
    }
    let reach = fieldcraft_fcm_step::bond_tolerance(chordal, chordal);
    // Planar faces may overlap in part: their remainders are cut off along each other's outline.
    let analytic: Vec<Vec<Option<fieldcraft_mesh::tet::geometry::AnalyticSurface>>> =
        inputs.iter().map(|i| design.body(&i.name).map(super::mesh::analytic_surfaces).unwrap_or_default()).collect();
    let planar = |(b, f): (usize, u32)| {
        matches!(analytic.get(b).and_then(|a| a.get(f as usize)), Some(Some(fieldcraft_mesh::tet::geometry::AnalyticSurface::Plane { .. })))
    };
    let pairs = covering_pairs(inputs, reach, chordal, &planar)?;
    let name = |(b, f): (usize, u32)| -> String {
        let input = inputs.get(b);
        let face = input.and_then(|i| i.face_names.get(f as usize)).map_or_else(|| f.to_string(), Clone::clone);
        format!("`{face}` of `{}`", input.map_or("?", |i| i.name.as_str()))
    };
    let mut live = vec![true; pairs.len()];
    let mut remainders = Remainders::new();
    for (i, pair) in pairs.iter().enumerate().filter(|(_, p)| p.partial) {
        let face = |(b, f): (usize, u32)| -> (Vec<P>, Vec<[u32; 3]>) {
            let Some(input) = inputs.get(b) else { return (Vec::new(), Vec::new()) };
            let tris = input.mesh.triangles.iter().zip(&input.mesh.tri_face).filter(|(_, g)| **g == f).map(|(t, _)| *t).collect();
            (input.mesh.positions.clone(), tris)
        };
        let ((fp, ft), (gp, gt)) = (face(pair.keep), face(pair.drop));
        let weld = inputs.iter().map(|i| i.mesh.weld_distance).fold(0.0, f64::max);
        let why = match fieldcraft_mesh::shell::overlap::remainder((&fp, &ft), (&gp, &gt), weld, reach, fieldcraft_mesh::shell::DEFAULT_MAX_ELEMENTS)
        {
            Ok(Remainder::Part(points, tris)) => {
                remainders.insert(pair.drop, (points, tris));
                continue;
            }
            Ok(Remainder::Covered) => "they overlap in part, yet no part of the second is off the first".to_string(),
            Ok(Remainder::Unseparated) => {
                "their outlines could not be put into each other (a region of the second lies both on and off the first)".to_string()
            }
            Err(e @ fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => return Err(e.into()),
            Err(e) => format!("putting their outlines into each other failed: {e}"),
        };
        if let Some(l) = live.get_mut(i) {
            *l = false;
        }
        out.refused.push(format!("{} and {}: {why}", name(pair.keep), name(pair.drop)));
    }
    for _ in 0..=pairs.len() {
        let chosen: Vec<Pair> = pairs.iter().zip(&live).filter(|(_, l)| **l).map(|(p, _)| *p).collect();
        if chosen.is_empty() {
            return Ok(out);
        }
        let built = match build(design, inputs, &chosen, &remainders, size, reach)? {
            Ok(built) => built,
            Err(failure) => {
                // The joint remesh failed: the pairs whose faces lie near where it failed (else
                // every pair) keep their own triangulations, and the rest are remeshed again.
                let near = |(b, f): (usize, u32)| {
                    inputs.get(b).is_some_and(|i| {
                        i.mesh.triangles.iter().zip(&i.mesh.tri_face).filter(|(_, g)| **g == f).any(|(t, _)| {
                            let [a, bb, c] = t.map(|v| i.mesh.positions.get(v as usize).copied().unwrap_or([f64::NAN; 3]));
                            failure.at.iter().any(|&p| norm(sub(closest_on_triangle(p, a, bb, c), p)) <= size)
                        })
                    })
                };
                let mut hit: Vec<usize> =
                    (0..pairs.len()).filter(|&i| live[i] && pairs.get(i).is_some_and(|p| near(p.keep) || near(p.drop))).collect();
                if hit.is_empty() {
                    // Where it failed is on no pair's face: the pair that fails the remesh when
                    // added to those before it.
                    let order: Vec<usize> = (0..pairs.len()).filter(|&i| live[i]).collect();
                    hit = first_failing(design, inputs, &pairs, &order, &remainders, size, reach)?.into_iter().collect();
                }
                for i in hit {
                    let Some(pair) = pairs.get(i) else { continue };
                    live[i] = false;
                    out.refused.push(format!("{} and {}: remeshing them together failed ({})", name(pair.keep), name(pair.drop), failure.why));
                }
                continue;
            }
        };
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

/// Shared contact search before automatic keep/drop choices or strict trim validation.
/// The returned face tags belong to the supplied surfaces, including any canonicalization.
fn touching(surfaces: &[&BoundarySurface], chordal: impl Fn(usize) -> f64) -> Result<Vec<fieldcraft_fcm::Touch>> {
    let reach = |a, b| fieldcraft_fcm_step::bond_tolerance(chordal(a), chordal(b));
    Ok(fieldcraft_fcm::touching(surfaces, reach, &chordal).map_err(fieldcraft_fcm_step::Error::from)?)
}

/// The touching pairs of faces of `inputs` where one covers the other whole, then those of
/// planar faces that overlap in part. A face is dropped once at most. One dropped whole stands
/// for nothing; one dropped in part keeps its remainder, which may stand for other faces (and a
/// face standing for others may be dropped in part): the faces that touch it from the other
/// side lie in other bodies or are other faces, so they share no area, and those it stands for
/// lie off the face it is dropped on. Covering pairs are taken first, so a face that both covers
/// one face whole and overlaps another in part takes both.
fn covering_pairs(inputs: &[Input], reach: f64, chordal: f64, planar: &dyn Fn((usize, u32)) -> bool) -> Result<Vec<Pair>> {
    let mut surfaces = Vec::with_capacity(inputs.len());
    for b in inputs {
        let options = SurfaceOptions { weld_distance: b.mesh.weld_distance, ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&b.mesh.positions, &b.mesh.triangles, &b.mesh.tri_face, &options)
            .map_err(|e| EngineError::context(format!("body `{}`", b.name), e))?;
        surfaces.push(surface);
    }
    let refs: Vec<&BoundarySurface> = surfaces.iter().collect();
    let touches = touching(&refs, |_| chordal)?;
    // A face covers the other whole where the area they share is the other's, short of at most
    // a band as wide as the reach along its rim.
    let measure = |(b, f): (usize, u32)| inputs.get(b).map_or((0.0, 0.0), |i| face_measure(&i.mesh, f));
    let covered = |t: &fieldcraft_fcm::Touch, face: (usize, u32)| {
        let (area, rim) = measure(face);
        (t.area - area).abs() <= reach * rim
    };
    let mut kept: BTreeSet<(usize, u32)> = BTreeSet::new();
    // Each dropped face, and whether it was dropped in part.
    let mut dropped: BTreeMap<(usize, u32), bool> = BTreeMap::new();
    let mut pairs = Vec::new();
    for t in &touches {
        let pair = if covered(t, t.second) {
            Pair { keep: t.first, drop: t.second, partial: false }
        } else if covered(t, t.first) {
            Pair { keep: t.second, drop: t.first, partial: false }
        } else {
            continue;
        };
        if dropped.get(&pair.keep) == Some(&false) || dropped.contains_key(&pair.drop) || kept.contains(&pair.drop) {
            continue;
        }
        kept.insert(pair.keep);
        dropped.insert(pair.drop, false);
        pairs.push(pair);
    }
    for t in touches.iter().filter(|t| !covered(t, t.first) && !covered(t, t.second) && planar(t.first) && planar(t.second)) {
        let free = |keep: (usize, u32), drop: (usize, u32)| dropped.get(&keep) != Some(&false) && !dropped.contains_key(&drop);
        let pair = if free(t.first, t.second) {
            Pair { keep: t.first, drop: t.second, partial: true }
        } else if free(t.second, t.first) {
            Pair { keep: t.second, drop: t.first, partial: true }
        } else {
            continue;
        };
        kept.insert(pair.keep);
        dropped.insert(pair.drop, true);
        pairs.push(pair);
    }
    Ok(pairs)
}

/// Of the pairs `order` (indices into `pairs`), all of which together fail the joint remesh, the
/// first whose addition to those before it fails it: a binary search on the prefix that keeps a
/// prefix that remeshes and one that fails, so at most ⌈log₂ n⌉ remeshes. `None` for no pairs.
fn first_failing(
    design: &Design,
    inputs: &[Input],
    pairs: &[Pair],
    order: &[usize],
    remainders: &Remainders,
    size: f64,
    reach: f64,
) -> Result<Option<usize>> {
    // The first `lo` pairs remesh (none do, trivially); the first `hi` fail.
    let (mut lo, mut hi) = (0, order.len());
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        let prefix: Vec<Pair> = order.iter().take(mid).filter_map(|&i| pairs.get(i).copied()).collect();
        match build(design, inputs, &prefix, remainders, size, reach)? {
            Ok(_) => lo = mid,
            Err(_) => hi = mid,
        }
    }
    Ok(hi.checked_sub(1).and_then(|k| order.get(k).copied()))
}

/// The bodies `pairs` involve remeshed together at `size` with the covered faces left out, and
/// each body's boundary from it.
/// Why the joint remesh of [`build`] failed, and the points its error names.
struct Failure {
    why: String,
    at: Vec<P>,
}

fn build(
    design: &Design,
    inputs: &[Input],
    pairs: &[Pair],
    remainders: &Remainders,
    size: f64,
    reach: f64,
) -> Result<std::result::Result<Built, Failure>> {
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
        // A face that overlaps another in part keeps its part off it.
        for pair in pairs.iter().filter(|p| p.partial && p.drop.0 == b) {
            let Some((points, tris)) = remainders.get(&pair.drop) else { continue };
            let base = u32::try_from(soup.positions.len()).map_err(|_| too_many())?;
            soup.positions.extend(points);
            soup.triangles.extend(tris.iter().map(|t| t.map(|v| v + base)));
            soup.tri_face.extend(std::iter::repeat_n(first + pair.drop.1, tris.len()));
        }
        soup.weld_distance = soup.weld_distance.max(input.mesh.weld_distance);
        owner.extend((0..faces).map(|f| (b, f)));
        let mut surfaces = design.body(&input.name).map(super::mesh::analytic_surfaces).unwrap_or_default();
        surfaces.resize(faces as usize, None);
        analytic.extend(surfaces);
    }
    fieldcraft_mesh::shell::overlap::split_t_junctions(&soup.positions, &mut soup.triangles, &mut soup.tri_face, reach)?;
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
    let mesh = match shell_mesh(&shell, &ShellOptions { size, max_elements: DEFAULT_MAX_ELEMENTS, ..ShellOptions::default() }) {
        Ok(mesh) => mesh,
        Err(e @ fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => return Err(e.into()),
        Err(e) => {
            let at = e
                .message()
                .0
                .iter()
                .filter_map(|part| match part {
                    fieldcraft_mesh::message::Part::Point(c) => match c.as_slice() {
                        &[x, y, z] => Some([x, y, z]),
                        _ => None,
                    },
                    _ => None,
                })
                .collect();
            return Ok(Err(Failure { why: e.to_string(), at }));
        }
    };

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
    Ok(Ok(Built { boundaries, left: mesh.report.imprinted.left, points: mesh.points }))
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

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: P, b: P) -> P {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: P) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
