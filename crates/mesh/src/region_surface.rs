//! A marked piecewise linear complex for a joint Tet4 mesh. Each selected pair owns one
//! triangulation of its planar trimmed domain. The two body-local surfaces use its triangles
//! with opposite orientations and their own CAD tags. Vertex identity is exact in this complex.
//!
//! The planar triangulation uses the Sloan/Ruppert implementation in [`crate::quad`].
//! Coverage is decided by oriented boundary chains and Shewchuk's exact orientation
//! predicates, including the boundary of each hole. Cross-region triangle intersections use
//! Guigue and Devillers (2003) as implemented in [`crate::surface::intersect`].

mod patch;
#[cfg(test)]
mod tests;
mod validate;

use std::collections::{BTreeMap, BTreeSet};

use crate::predicates::{Point3, snap_to_domain};
use crate::surface::{BoundarySurface, SurfaceOptions};
use crate::tet::geometry::AnalyticSurface;
use crate::{Error, Result};

/// One already validated, outward-oriented material region. IDs follow input order from one.
pub struct RegionInput<'a> {
    pub name: &'a str,
    pub surface: &'a BoundarySurface,
    /// Exact CAD support by body-local face tag, or empty for a faceted input.
    pub analytic: &'a [Option<AnalyticSurface>],
    pub size: f64,
}

/// Analytic faces are smooth inside their trims, even when the tessellation is coarse.
pub fn smooth_faces(analytic: &[Option<AnalyticSurface>]) -> Vec<bool> {
    analytic.iter().map(Option::is_some).collect()
}

/// Two fully coincident planar faces, identified by region ID and body-local CAD face tag.
pub struct FacePair<'a> {
    pub name: &'a str,
    pub regions: [u32; 2],
    pub tags: [u32; 2],
}

/// Input to joint constrained Delaunay recovery, with the two CAD sides kept independently.
pub struct RegionSurface {
    pub points: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
    /// Regions on the negative and positive normal sides. Zero is exterior.
    pub sides: Vec<[u32; 2]>,
    /// Outward local surfaces with the original face tags, in input region order.
    pub surfaces: Vec<BoundarySurface>,
    /// For each facet, its triangle in each adjacent local surface (none on the exterior).
    pub local_triangles: Vec<[Option<u32>; 2]>,
    /// The common PLC facets of each selected interface, in input pair order.
    pub pair_facets: Vec<Vec<u32>>,
    /// Ordered PLC vertex IDs on each prescribed edge in seed input order.
    pub seed_chains: Vec<Vec<u32>>,
}

type Tri = [u32; 3];
type Edge = [u32; 2];
type Face = (u32, u32);

fn edge(a: u32, b: u32) -> Edge {
    [a.min(b), a.max(b)]
}

fn index(i: usize) -> Result<u32> {
    u32::try_from(i).map_err(|_| Error::Limit("too many material surface entities".into()))
}

fn internal() -> Error {
    Error::Failed("inconsistent material surface connectivity".into())
}

#[derive(Default)]
struct Points {
    xyz: Vec<[f64; 3]>,
    by_position: BTreeMap<[u64; 3], u32>,
    // CAD samples may include unused interiors of selected faces. Only retained and
    // newly emitted PLC vertices count against this separate budget.
    output: Option<(usize, BTreeSet<u32>)>,
}

impl Points {
    fn insert(&mut self, p: [f64; 3]) -> Result<u32> {
        let p = p.map(snap_to_domain);
        let key = p.map(f64::to_bits);
        if let Some(&v) = self.by_position.get(&key) {
            return Ok(v);
        }
        Point3::try_from(p)?;
        if self.xyz.len() >= fieldcraft_model::MAX_NODES {
            return Err(Error::Limit("too many material surface points".into()));
        }
        let v = index(self.xyz.len())?;
        self.xyz.push(p);
        self.by_position.insert(key, v);
        Ok(v)
    }

    fn remaining(&self) -> usize {
        self.output.as_ref().map_or(fieldcraft_model::MAX_NODES, |(limit, used)| limit - used.len())
    }

    fn require(&self, count: usize) -> Result<()> {
        if count > self.remaining() {
            return Err(Error::Limit(format!("joint surface exceeds max_points ({} remaining)", self.remaining())));
        }
        Ok(())
    }

    fn retain(&mut self, vertex: u32) -> Result<()> {
        if let Some((limit, used)) = &mut self.output
            && !used.contains(&vertex)
        {
            if used.len() == *limit {
                return Err(Error::Limit(format!("joint surface exceeds max_points ({limit})")));
            }
            used.insert(vertex);
        }
        Ok(())
    }

    fn emit(&mut self, p: [f64; 3]) -> Result<u32> {
        let v = self.insert(p)?;
        self.retain(v)?;
        Ok(v)
    }

    fn at(&self, v: u32) -> Result<[f64; 3]> {
        self.xyz.get(v as usize).copied().ok_or_else(internal)
    }
}

fn lookup(t: Tri, map: &[u32]) -> Result<Tri> {
    let v = |i: u32| map.get(i as usize).copied().ok_or_else(internal);
    Ok([v(t[0])?, v(t[1])?, v(t[2])?])
}

/// Facet and side-local CAD tags, with one optional tag for each region (none outside).
struct Facet {
    tri: Tri,
    sides: [u32; 2],
    tags: [Option<u32>; 2],
}

fn context(e: Error, label: &str) -> Error {
    match e {
        Error::Model(_) => e,
        Error::Limit(s) => Error::Limit(format!("{label}: {s}")),
        Error::Measured(k, message) => Error::Measured(k, crate::message![format!("{label}: ")].then(message)),
        _ => Error::Invalid(format!("{label}: {e}")),
    }
}

/// Assemble each selected face pair once, divide its edges at the finer target, and rebuild
/// the adjacent faces on the same edge nodes. A gap or unresolved intersection is an error.
/// `max_facets` bounds the complete PLC; no model is mutated.
pub fn assemble(regions: &[RegionInput<'_>], pairs: &[FacePair<'_>], max_facets: usize) -> Result<RegionSurface> {
    assemble_seeded(regions, pairs, max_facets, &[])
}

/// Assemble with exact or minimum CAD edge divisions. Each seed is associated with its explicitly selected
/// interface (zero-based pair index). Its straight trim segment gets the prescribed spacing
/// in both regions, even if the targets differ. Incompatible prescriptions are named.
pub fn assemble_seeded(
    regions: &[RegionInput<'_>],
    pairs: &[FacePair<'_>],
    max_facets: usize,
    seeds: &[(usize, &crate::seeds::EdgeSeed)],
) -> Result<RegionSurface> {
    assemble_with_controls(regions, pairs, max_facets, fieldcraft_model::MAX_NODES, seeds, None)
}

/// Apply a spatial size field on the shared edges and triangle interiors before either region
/// is tetrahedralized. Each interface still uses the finer target of its two bodies.
pub fn assemble_with_controls(
    regions: &[RegionInput<'_>],
    pairs: &[FacePair<'_>],
    max_facets: usize,
    max_points: usize,
    seeds: &[(usize, &crate::seeds::EdgeSeed)],
    field: Option<&dyn crate::size::SizeField>,
) -> Result<RegionSurface> {
    let max_facets = max_facets.min(fieldcraft_model::MAX_ELEMENTS);
    let max_points = max_points.min(fieldcraft_model::MAX_NODES);
    if max_points == 0 {
        return Err(Error::Limit("joint surface needs a positive max_points".into()));
    }
    if regions.len() < 2 || pairs.is_empty() || max_facets == 0 {
        return Err(Error::Invalid("joint meshing needs at least two regions, an interface and a positive facet limit".into()));
    }
    let mut points = Points::default();
    let mut faces: BTreeMap<Face, Vec<Tri>> = BTreeMap::new();
    let mut total = 0usize;
    let mut corners = BTreeSet::new();
    for (i, input) in regions.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        if !(input.size > 0.0 && input.size.is_finite()) {
            return Err(Error::Invalid(format!("region '{}' needs a finite positive target size", input.name)));
        }
        total = total.saturating_add(input.surface.triangles().len());
        // A selected CAD face's interior tessellation is replaced during assembly. Bound the raw
        // input independently, allowing two input copies per facet at the model's hard limit.
        let input_limit = fieldcraft_model::MAX_ELEMENTS.saturating_mul(2);
        if total > input_limit {
            return Err(Error::Limit(format!("the input region boundaries exceed {input_limit} CAD triangles")));
        }
        let r = index(i + 1)?;
        let ids = input.surface.points().iter().map(|&p| points.insert(p)).collect::<Result<Vec<_>>>()?;
        corners.extend(input.surface.feature_corners().iter().filter_map(|&v| ids.get(v as usize).copied()));
        for (&t, &tag) in input.surface.triangles().iter().zip(input.surface.tri_face()) {
            faces.entry((r, tag)).or_default().push(lookup(t, &ids)?);
        }
    }

    let mut selected = BTreeSet::new();
    let mut patches = Vec::new();
    let mut ridges = patch::Ridges::default();
    let mut pair_names = BTreeSet::new();
    for pair in pairs {
        fieldcraft_model::progress::check()?;
        let body = |r: u32| regions.get(r.checked_sub(1)? as usize);
        let [Some(a), Some(b)] = pair.regions.map(body) else {
            return Err(Error::Invalid(format!("interface '{}' names an unknown region", pair.name)));
        };
        let label = format!("interface '{}' between {} (face {}) and {} (face {})", pair.name, a.name, pair.tags[0], b.name, pair.tags[1]);
        if a.name == b.name || !pair_names.insert(pair.name) || pair.regions[0] == pair.regions[1] {
            return Err(Error::Invalid(format!("{label}: the two regions and interface names must be distinct")));
        }
        let keys = [(pair.regions[0], pair.tags[0]), (pair.regions[1], pair.tags[1])];
        if !keys.iter().all(|k| selected.insert(*k)) {
            return Err(Error::Invalid(format!("{label}: this face already belongs to a selected interface")));
        }
        let [Some(left), Some(right)] = keys.map(|k| faces.get(&k)) else {
            return Err(Error::Invalid(format!("{label}: a selected face has no boundary triangles")));
        };
        let analytic = [(a, pair.tags[0]), (b, pair.tags[1])].map(|(body, tag)| body.analytic.get(tag as usize).copied().flatten());
        let p = patch::Patch::new(&points, [left, right], analytic, a.size.min(b.size), pair.regions, &mut ridges, &corners)
            .map_err(|e| context(e, &label))?;
        patches.push((label, p));
    }
    let aliases = ridges.reconcile(&points, corners)?;
    points.output = Some((max_points, BTreeSet::new()));
    for (&(region, tag), triangles) in &faces {
        if !selected.contains(&(region, tag)) {
            for &v in triangles.iter().flatten() {
                points.retain(aliases.get(&(region, v)).copied().unwrap_or(v))?;
            }
        }
    }
    ridges.retain_native(&mut points)?;
    let mut seed_work = 0usize;
    let mut seeded_edges = Vec::new();
    for &(i, seed) in seeds {
        fieldcraft_model::progress::check()?;
        let (label, patch) = patches.get(i).ok_or_else(|| Error::Invalid(format!("seed '{}' names an unknown interface", seed.name)))?;
        if seed.count >= max_points {
            return Err(Error::Limit(format!("edge seed '{}' exceeds the joint max_points limit", seed.name)));
        }
        seeded_edges.push(patch.seed(&points, &mut ridges, seed, label, max_facets, &mut seed_work).map_err(|e| context(e, label))?);
    }
    let splits = ridges.divide(&mut points, max_facets, field)?;
    let mut chain_budget = max_facets.saturating_mul(3).min(crate::delaunay::MAX_POINTS);
    let seed_chains = seeded_edges.into_iter().map(|(key, edge)| ridges.chain(key, edge, &mut chain_budget)).collect::<Result<_>>()?;
    let mut facets = Vec::new();
    let mut pair_facets = Vec::new();
    for (pair, (label, patch)) in pairs.iter().zip(patches) {
        fieldcraft_model::progress::check()?;
        let ts = patch.triangulate(&mut points, &ridges, max_facets.saturating_sub(facets.len()), field).map_err(|e| context(e, &label))?;
        let mut ids = Vec::with_capacity(ts.len());
        for tri in ts {
            ids.push(index(facets.len())?);
            facets.push(Facet { tri, sides: pair.regions, tags: pair.tags.map(Some) });
        }
        pair_facets.push(ids);
    }
    for ((r, tag), ts) in faces {
        if selected.contains(&(r, tag)) {
            continue;
        }
        for tri in ts {
            let tri = tri.map(|v| aliases.get(&(r, v)).copied().unwrap_or(v));
            let triangles = patch::split_triangle(tri, &splits)?;
            if facets.len().saturating_add(triangles.len()) > max_facets {
                return Err(Error::Limit(format!("material surfaces exceed {max_facets} facets")));
            }
            facets.extend(triangles.into_iter().map(|tri| Facet { tri, sides: [r, 0], tags: [Some(tag), None] }));
        }
    }
    validate::intersections(&points, &facets, &regions.iter().map(|r| r.name).collect::<Vec<_>>())?;
    finish(&points, facets, pair_facets, regions, seed_chains)
}

/// Recheck the finished Tet4 skins after CAD snapping and regional quality changes.
/// The caller has already checked that every paired face has the same oriented triangles.
pub fn verify_finished_regions(regions: &[(&str, &crate::tet::regions::RegionQuality)], pairs: &[FacePair<'_>]) -> Result<()> {
    let mut selected = BTreeMap::new();
    for pair in pairs {
        for side in 0..2 {
            selected.insert((pair.regions[side], pair.tags[side]), (pair, side));
        }
    }
    let mut points = Points::default();
    let mut facets = Vec::new();
    for (i, &(_, region)) in regions.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let id = index(i + 1)?;
        let mesh = region.mesh();
        let mut mapped = BTreeMap::new();
        for f in &mesh.boundary {
            let pair = selected.get(&(id, f.face));
            if pair.is_some_and(|&(_, side)| side == 1) {
                continue;
            }
            if facets.len() >= fieldcraft_model::MAX_ELEMENTS {
                return Err(Error::Limit("finished regional surfaces exceed the facet limit".into()));
            }
            let tet = mesh.elements.get(f.tet as usize).ok_or_else(internal)?;
            let nodes: [u32; 4] = tet.as_slice().try_into().map_err(|_| internal())?;
            if f.opposite >= 4 {
                return Err(internal());
            }
            let triangle = crate::tet::complex::face_toward(nodes, f.opposite as usize);
            let mut point = |v| -> Result<u32> {
                if let Some(&known) = mapped.get(&v) {
                    return Ok(known);
                }
                let p = *mesh.points.get(v as usize).ok_or_else(internal)?;
                let idx = points.insert(p)?;
                mapped.insert(v, idx);
                Ok(idx)
            };
            let tri = [point(triangle[0])?, point(triangle[1])?, point(triangle[2])?];
            let (sides, tags) = pair.map_or(([id, 0], [Some(f.face), None]), |(p, _)| (p.regions, p.tags.map(Some)));
            facets.push(Facet { tri, sides, tags });
        }
    }
    validate::intersections(&points, &facets, &regions.iter().map(|r| r.0).collect::<Vec<_>>())
}

fn finish(
    source: &Points,
    facets: Vec<Facet>,
    pair_facets: Vec<Vec<u32>>,
    regions: &[RegionInput<'_>],
    mut seed_chains: Vec<Vec<u32>>,
) -> Result<RegionSurface> {
    let mut points = Vec::new();
    let mut remap = BTreeMap::new();
    let mut triangles = Vec::with_capacity(facets.len());
    let mut sides = Vec::with_capacity(facets.len());
    let mut local_triangles = Vec::with_capacity(facets.len());
    let mut local = vec![Vec::new(); regions.len()];
    for facet in facets {
        let mut tri = facet.tri;
        for v in &mut tri {
            if let Some(&id) = remap.get(v) {
                *v = id;
            } else {
                let id = index(points.len())?;
                points.push(source.at(*v)?);
                remap.insert(*v, id);
                *v = id;
            }
        }
        let mut ids = [None; 2];
        for (i, slot) in ids.iter_mut().enumerate() {
            if let Some(tag) = facet.tags[i] {
                let r = facet.sides[i].checked_sub(1).ok_or_else(internal)?;
                let ls = local.get_mut(r as usize).ok_or_else(internal)?;
                *slot = Some(index(ls.len())?);
                ls.push((if i == 0 { tri } else { [tri[0], tri[2], tri[1]] }, tag));
            }
        }
        triangles.push(tri);
        sides.push(facet.sides);
        local_triangles.push(ids);
    }
    let mut surfaces = Vec::with_capacity(local.len());
    for (ls, input) in local.into_iter().zip(regions) {
        fieldcraft_model::progress::check()?;
        let mut map = BTreeMap::new();
        let mut xyz = Vec::new();
        let mut ts = Vec::with_capacity(ls.len());
        let mut tags = Vec::with_capacity(ls.len());
        for (mut tri, tag) in ls {
            for v in &mut tri {
                let id = match map.get(v) {
                    Some(&id) => id,
                    None => {
                        let id = index(xyz.len())?;
                        xyz.push(*points.get(*v as usize).ok_or_else(internal)?);
                        map.insert(*v, id);
                        id
                    }
                };
                *v = id;
            }
            ts.push(tri);
            tags.push(tag);
        }
        let options = SurfaceOptions { weld_tolerance: 0.0, weld_distance: 0.0, feature_angle: input.surface.feature_angle() };
        let s = BoundarySurface::new(&xyz, &ts, &tags, &options).map_err(|e| context(e, input.name))?;
        if s.triangles().len() != ts.len() || !s.source_triangle().iter().enumerate().all(|(i, &t)| i == t as usize) {
            return Err(Error::Invalid(format!("region '{}' lost a material surface facet during assembly", input.name)));
        }
        surfaces.push(s.smooth_inside(&smooth_faces(input.analytic)));
    }
    for chain in &mut seed_chains {
        for v in chain {
            *v = *remap.get(v).ok_or_else(internal)?;
        }
    }
    Ok(RegionSurface { points, triangles, sides, surfaces, local_triangles, pair_facets, seed_chains })
}
