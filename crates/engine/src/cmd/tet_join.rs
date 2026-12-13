//! One triangulation of the faces where bodies touch, for tetrahedral meshes that conform there.
//!
//! The bodies' faces that touch are found on their tessellations as a bond finds them
//! ([`fieldcraft_fcm::touching`], within [`fieldcraft_fcm_step::bond_tolerance`] of the chordal
//! tolerance). Where one face of a touching pair covers the other whole (the same face of two
//! cells, or a small face on a larger one), the covered face is left out and the bodies' skins
//! are remeshed together at the element size ([`fieldcraft_mesh::shell`]): stitched and
//! imprinted across bodies, so the covered face's rim is put into the covering face and every
//! face shares its rim's nodes with its neighbours. The covering face's triangles inside that rim
//! then stand for the covered face too, turned to face its body's outside. Both bodies are
//! meshed on these boundaries with the shared faces frozen ([`QualityOptions::frozen_faces`]):
//! no point is put on them and none of their triangles changes, so the tetrahedra on the two
//! sides meet face for face and their nodes merge. Where a shared boundary would not close a
//! body (an imprint left unfinished), every body keeps its own and the reply says why.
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

/// A face of one body (`keep`) whose triangles stand for a face of another (`drop`) it covers.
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
    /// Why the touching faces keep their own triangulations, when they do.
    pub(super) not_shared: Option<String>,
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
        out.not_shared = Some(format!("body `{}` has edge seeds, whose nodes a shared triangulation would not keep", b.name));
        return Ok(out);
    }
    let reach = fieldcraft_fcm_step::bond_tolerance(chordal, chordal);
    let mut surfaces = Vec::with_capacity(inputs.len());
    for b in inputs.iter() {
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
    let mut pairs: Vec<Pair> = Vec::new();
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
        // A face stands for others or is stood for, never both, and is stood for once.
        if dropped.contains(&pair.keep) || dropped.contains(&pair.drop) || kept.contains(&pair.drop) {
            continue;
        }
        kept.insert(pair.keep);
        dropped.insert(pair.drop);
        pairs.push(pair);
    }
    if pairs.is_empty() {
        return Ok(out);
    }
    let involved: BTreeSet<usize> = pairs.iter().flat_map(|p| [p.keep.0, p.drop.0]).collect();

    // One surface of the bodies involved, faces numbered across them, the covered faces left out.
    let mut soup = SurfaceMesh::default();
    let mut owner: Vec<(usize, u32)> = Vec::new();
    let mut first_face: BTreeMap<usize, u32> = BTreeMap::new();
    let mut analytic = Vec::new();
    for &b in &involved {
        let Some(input) = inputs.get(b) else { continue };
        let base = u32::try_from(soup.positions.len()).map_err(|_| EngineError::Params("too many points to share the touching faces".into()))?;
        let faces = u32::try_from(input.face_names.len()).map_err(|_| EngineError::Params("too many faces".into()))?;
        if let Some(f) = input.mesh.tri_face.iter().find(|f| **f >= faces) {
            return Err(EngineError::Mesh(fieldcraft_mesh::Error::Failed(format!(
                "body `{}`: its tessellation tags a triangle with face {f} of {faces}",
                input.name
            ))));
        }
        first_face.insert(b, owner.len() as u32);
        soup.positions.extend(&input.mesh.positions);
        for (t, &f) in input.mesh.triangles.iter().zip(&input.mesh.tri_face) {
            if !dropped.contains(&(b, f)) {
                soup.triangles.push(t.map(|v| v + base));
                soup.tri_face.push(owner.len() as u32 + f);
            }
        }
        soup.weld_distance = soup.weld_distance.max(input.mesh.weld_distance);
        owner.extend((0..faces).map(|f| (b, f)));
        let mut surfaces = design.body(&input.name).map(super::mesh::analytic_surfaces).unwrap_or_default();
        surfaces.resize(faces as usize, None);
        analytic.extend(surfaces);
    }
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
    for pair in &pairs {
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
    // Every boundary must be closed: each edge on two of its triangles.
    for (&b, (tris, _)) in &boundaries {
        let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        for t in tris {
            for k in 0..3 {
                let (u, v) = (t[k], t[(k + 1) % 3]);
                *uses.entry((u.min(v), u.max(v))).or_default() += 1;
            }
        }
        if let Some(((u, v), n)) = uses.iter().find(|(_, n)| **n != 2) {
            let name = inputs.get(b).map_or("?", |i| i.name.as_str());
            out.not_shared = Some(format!(
                "with the touching faces shared, body `{name}`'s boundary has an edge on {n} triangles (at {:?}–{:?}), so each body keeps its own",
                point(*u),
                point(*v)
            ));
            return Ok(out);
        }
    }
    for (b, (tris, faces)) in boundaries {
        let Some(input) = inputs.get_mut(b) else { continue };
        let mut new: BTreeMap<u32, u32> = BTreeMap::new();
        let mut positions = Vec::new();
        let mut triangles = Vec::with_capacity(tris.len());
        for t in tris {
            let mut r = [0u32; 3];
            for (slot, v) in r.iter_mut().zip(t) {
                let next = u32::try_from(positions.len()).map_err(|_| EngineError::Params("too many points to share the touching faces".into()))?;
                *slot = *new.entry(v).or_insert_with(|| {
                    positions.push(point(v));
                    next
                });
            }
            triangles.push(r);
        }
        input.mesh.positions = positions;
        input.mesh.triangles = triangles;
        input.mesh.tri_face = faces;
    }
    for pair in &pairs {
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
    out.pairs = pairs.len();
    Ok(out)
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
