//! Generate conforming Tet4 meshes for explicitly paired CAD faces in one transaction.
use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_mesh::cdt::{CdtOptions, tetrahedralize_regions_with_budgets};
use fieldcraft_mesh::region_surface::{FacePair, RegionInput, assemble_with_controls, verify_finished_regions};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_mesh::tet::regions::{finish_region, verify_interface};
use fieldcraft_mesh::tet::{Order, QualityOptions, default_target_size};
use fieldcraft_model::GeometryRef;
use serde_json::Value;

use super::{Input, Interface, Request, SeedRefs};
use crate::cmd::mesh::{self, BodyTets};
use crate::cmd::{hex, sizes};
use crate::{EngineError, Result, Session};

struct Body {
    name: String,
    faces: Vec<String>,
    analytic: Vec<Option<AnalyticSurface>>,
    surface: BoundarySurface,
    options: QualityOptions,
    size: f64,
}

fn prepare(shape: &fieldcraft_geometry::Shape, input: &Input, p: &Value, options: QualityOptions) -> Result<Body> {
    let mesh::TetBoundary { soup, surface, analytic } = mesh::tet_boundary(input, Some(shape), p, true)?;
    let faces = soup
        .faces
        .iter()
        .map(|&i| input.face_names.get(i as usize).cloned().ok_or_else(|| internal("missing CAD face tag")))
        .collect::<Result<_>>()?;
    let size = match options.size {
        Some(h) => h,
        None => default_target_size(surface.points())?,
    };
    Ok(Body { name: input.name.clone(), faces, analytic, surface, options, size })
}

fn cad_face(bodies: &[Body], face: &GeometryRef) -> Result<(u32, u32)> {
    let i = bodies.binary_search_by(|b| b.name.cmp(&face.body)).map_err(|_| EngineError::Params(format!("unknown body `{}`", face.body)))?;
    let body = bodies.get(i).ok_or_else(|| internal("missing CAD body"))?;
    let mut tag = None;
    for (i, name) in body.faces.iter().enumerate() {
        let candidate = GeometryRef::face(&body.name, name)?;
        if face.selects(&candidate) {
            if tag.is_some() || &candidate != face {
                return Err(EngineError::Params(format!(
                    "{face} selects multiple or split CAD faces; choose a complete face by its persistent name"
                )));
            }
            tag = Some(i);
        }
    }
    let tag = tag.ok_or_else(|| EngineError::Params(format!("unknown CAD face {face}")))?;
    if !matches!(body.analytic.get(tag), Some(Some(AnalyticSurface::Plane { .. }))) {
        return Err(EngineError::Params(format!("CAD face {face} needs a planar support for joint Tet4 meshing")));
    }
    Ok((i as u32 + 1, tag as u32))
}

fn internal(message: impl Into<String>) -> EngineError {
    EngineError::Internal { command: "mesh.tet.generate".into(), message: message.into() }
}

fn limit(message: &str) -> EngineError {
    fieldcraft_mesh::Error::Limit(message.into()).into()
}

/// Only joint meshing promises to keep connected regions conforming. Replacing a
/// subset with fresh node labels would sever a connection to a retained element.
fn check_retained_nodes(model: &fieldcraft_model::Model, names: &[String]) -> Result<()> {
    let names: BTreeSet<_> = names.iter().map(String::as_str).collect();
    let tags = model.classification();
    let owner = |e: u32| tags.elements().get(&e)?.region.and_then(|t| tags.entity(t));
    let selected = |e| owner(e).is_some_and(|g| names.contains(g.body.as_str()));
    if model.elements().keys().all(|&e| selected(e)) {
        return Ok(());
    }
    let mut changing = BTreeMap::new();
    for (&e, element) in model.elements().iter().filter(|(e, _)| selected(**e)) {
        for &n in &element.nodes {
            changing.entry(n).or_insert(e);
        }
    }
    for (&e, element) in model.elements().iter().filter(|(e, _)| !selected(**e)) {
        for n in &element.nodes {
            if let Some(&old) = changing.get(n) {
                let body = |e| owner(e).map_or_else(|| format!("element {e}"), |g| format!("body `{}` (element {e})", g.body));
                let action = if owner(e).is_some() {
                    "include the adjoining body and its interface"
                } else {
                    "remove the retained element or disconnect it from the CAD mesh before retrying"
                };
                return Err(EngineError::Params(format!("remeshing would disconnect node {n} of {} from retained {}; {action}", body(old), body(e))));
            }
        }
    }
    Ok(())
}

pub(super) fn recover(
    s: &Session,
    request: &Request<'_>,
    inputs: &[Input],
    pairs: &[Interface],
    refs: &SeedRefs,
    mut sizing: sizes::Sizing,
) -> Result<Vec<BodyTets>> {
    let p = request.params;
    let cdt = request.cdt;
    let quality = request.quality;
    let options = &QualityOptions { max_tets: request.options.max_tets.min(s.limits.max_tets), ..request.options.clone() };
    if options.order != Order::Linear {
        return Err(EngineError::Params("meshing bodies together requires linear Tet4 elements".into()));
    }
    if options.max_tets < inputs.len() {
        return Err(limit("max_tets must allow at least one tetrahedron for each body"));
    }
    check_retained_nodes(&s.model, request.names)?;
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a CAD design first".into()))?;
    if p.get("grading").is_some() {
        sizing.growth = options.grading;
    }
    let mut bodies = Vec::with_capacity(inputs.len());
    for input in inputs {
        let name = &input.name;
        let shape = design.body(name).ok_or_else(|| internal(format!("missing CAD body {name}")))?;
        let mut options = sizing.tet_options(name, p, options);
        options.seeds.clone_from(&input.seeds);
        bodies.push(prepare(shape, input, p, options).map_err(|e| EngineError::context(format!("body {name}"), e))?);
    }
    // Query the actual welded boundaries so contact tags are already canonical.
    let tolerance = hex::number(p, "tolerance")?;
    let chordal = |i| tolerance.unwrap_or_else(|| inputs.get(i).map_or(0.0, |b: &Input| b.diagonal * fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE));
    let surfaces: Vec<_> = bodies.iter().map(|b| &b.surface).collect();
    let candidates: BTreeSet<_> = super::touching(&surfaces, chordal)?
        .into_iter()
        .map(|t| {
            let mut pair = [t.first, t.second];
            pair.sort();
            pair
        })
        .collect();
    let mut marked = Vec::with_capacity(pairs.len());
    let descriptions: Vec<_> = pairs.iter().map(|i| format!("{} ({} and {})", i.name, i.a, i.b)).collect();
    for (i, description) in pairs.iter().zip(&descriptions) {
        let face = |g| cad_face(&bodies, g).map_err(|e| EngineError::context(description, e));
        let ((a, at), (b, bt)) = (face(&i.a)?, face(&i.b)?);
        if !candidates.contains(&[(a as usize - 1, at), (b as usize - 1, bt)]) {
            return Err(EngineError::Params(format!("{description}: the selected CAD faces do not touch on opposite material sides")));
        }
        marked.push(FacePair { name: description.as_str(), regions: [a, b], tags: [at, bt] });
    }
    fieldcraft_model::progress::stage("Joint Tet4: shared boundary", None, "");
    let inputs: Vec<_> = bodies.iter().map(|b| RegionInput { name: &b.name, surface: &b.surface, size: b.size, analytic: &b.analytic }).collect();
    let rim = &refs.rim;
    let constraints: Vec<_> = rim.iter().map(|(i, _, _, seed)| (*i, seed)).collect();
    let largest_body_size = inputs.iter().map(|b| b.size).fold(0.0, f64::max);
    let field = sizing.local_field(largest_body_size)?;
    let plc = assemble_with_controls(
        &inputs,
        &marked,
        // Each final tetrahedron can contribute at most four distinct boundary faces.
        fieldcraft_model::MAX_ELEMENTS.min(options.max_tets.saturating_mul(4)),
        options.max_points,
        &constraints,
        field.as_ref().map(|f| f as &dyn fieldcraft_mesh::size::SizeField),
    )?;
    // Temporary exterior cells count against the same limit as the material cells.
    let available = options.max_points.checked_sub(plc.points.len()).ok_or_else(|| limit("joint surface exceeds max_points"))?;
    let recovery = CdtOptions { max_steiner: cdt.max_steiner.min(available), max_tets: cdt.max_tets.min(options.max_tets) };
    fieldcraft_model::progress::stage("Joint Tet4: boundary recovery", None, "");
    let regions =
        tetrahedralize_regions_with_budgets(&plc.points, &plc.triangles, &plc.sides, &recovery, options.max_tets, quality).map_err(|e| match e {
            fieldcraft_mesh::Error::Limit(message) => limit(&format!("joint CDT: {message}")),
            e => EngineError::context(format!("joint CDT for {}", descriptions.join(", ")), e),
        })?;
    let mut finished = BTreeMap::new();
    let mut stats = BTreeMap::new();
    let mut remaining_tets = options.max_tets;
    let mut remaining_points = options.max_points;
    let mut shared_ids = BTreeSet::new();
    let mut pending = regions.iter().map(|r| r.mesh.tets.len()).sum::<usize>();
    for mut region in regions {
        pending = pending.checked_sub(region.mesh.tets.len()).ok_or_else(|| internal("inconsistent regional tetrahedron count"))?;
        let id = region.region;
        let k = id.checked_sub(1).ok_or_else(|| internal("exterior region in volume mesh"))? as usize;
        let body = bodies.get(k).ok_or_else(|| internal(format!("unassigned volume region {id}")))?;
        let surface = plc.surfaces.get(k).ok_or_else(|| internal(format!("missing boundary of {}", body.name)))?;
        for f in &mut region.mesh.boundary {
            let t = f.triangle as usize;
            f.triangle = plc
                .sides
                .get(t)
                .and_then(|sides| sides.iter().position(|&s| s == id))
                .and_then(|side| plc.local_triangles.get(t)?.get(side).copied().flatten())
                .ok_or_else(|| internal(format!("missing CAD face of region {id} on triangle {t}")))?;
        }
        let tags: Vec<_> = marked.iter().filter_map(|m| m.regions.iter().position(|r| *r == id).map(|side| m.tags[side])).collect();
        let regional_options = QualityOptions {
            max_tets: remaining_tets.checked_sub(pending).ok_or_else(|| limit("joint mesh exceeds max_tets"))?,
            max_points: remaining_points.saturating_add(shared_ids.len()).min(options.max_points),
            ..body.options.clone()
        };
        let result =
            finish_region(surface, &region.mesh, &region.point_ids, &tags, body.analytic.clone(), &regional_options, quality).map_err(|e| {
                EngineError::context(
                    format!(
                        "body `{}`, interfaces {}",
                        body.name,
                        marked.iter().filter(|m| m.regions.contains(&id)).map(|m| m.name).collect::<Vec<_>>().join(", ")
                    ),
                    e,
                )
            })?;
        let already_shared = result.shared_nodes().values().filter(|&v| !shared_ids.insert(*v)).count();
        remaining_points =
            remaining_points.checked_sub(result.mesh().points.len() - already_shared).ok_or_else(|| limit("joint mesh exceeds max_points"))?;
        remaining_tets = remaining_tets.checked_sub(result.mesh().elements.len()).ok_or_else(|| limit("joint mesh exceeds max_tets"))?;
        stats.insert(id, (region.mesh.steiner.len(), region.mesh.stats.cavities, surface.volume()));
        if finished.insert(id, result).is_some() {
            return Err(internal(format!("duplicate volume region {id}")));
        }
    }
    if plc.seed_chains.len() != rim.len() {
        return Err(internal("joint surface is missing one or more prescribed rim chains"));
    }
    // The verified chain count wins over the geometric estimate for the same CAD edge.
    let mut seed_reports = BTreeMap::<u32, BTreeMap<&GeometryRef, (&str, usize, usize)>>::new();
    for ((pair, side, edge, seed), chain) in rim.iter().zip(&plc.seed_chains) {
        let m = marked.get(*pair).ok_or_else(|| internal("missing pair for prescribed rim"))?;
        let region = finished.get(&m.regions[*side]).ok_or_else(|| internal(format!("{}: missing seeded region", m.name)))?;
        let count = region.verify_seed(m.tags[*side], seed, chain).map_err(|e| EngineError::context(m.name, e))?;
        seed_reports.entry(m.regions[*side]).or_default().insert(edge, (&seed.name, seed.count, count));
    }
    for m in &marked {
        let region = |r| finished.get(&r).ok_or_else(|| internal(format!("{}: missing region {r}", m.name)));
        verify_interface(region(m.regions[0])?, m.tags[0], region(m.regions[1])?, m.tags[1]).map_err(|e| EngineError::context(m.name, e))?;
    }
    if quality {
        fieldcraft_model::progress::stage("Joint Tet4: validate final boundaries", None, "");
        let skins = bodies
            .iter()
            .enumerate()
            .map(|(i, b)| {
                let r = finished.get(&(i as u32 + 1)).ok_or_else(|| internal(format!("missing region for {}", b.name)))?;
                Ok((b.name.as_str(), r))
            })
            .collect::<Result<Vec<_>>>()?;
        verify_finished_regions(&skins, &marked)?;
    }
    let mut meshed = Vec::with_capacity(bodies.len());
    for (k, body) in bodies.into_iter().enumerate() {
        let id = k as u32 + 1;
        let (mut mesh, shared_nodes) = finished.remove(&id).ok_or_else(|| internal(format!("body {} has no tetrahedra", body.name)))?.into_parts();
        let mut body_seeds = seed_reports.remove(&id).unwrap_or_default();
        for (name, count, edges) in &mesh.report.seeds {
            let edge = refs.edges.get(name).ok_or_else(|| internal(format!("missing CAD reference for seed {name}")))?;
            body_seeds.entry(edge).or_insert((name, *count, *edges));
        }
        mesh.report.seeds = body_seeds.into_values().map(|(name, count, edges)| (name.to_owned(), count, edges)).collect();
        mesh.report.size = body.size;
        let (steiner, cavities, volume) = stats.remove(&id).ok_or_else(|| internal("missing recovery statistics"))?;
        let mut result = BodyTets::new(body.name, body.faces, mesh, steiner, cavities, volume);
        result.shared_nodes = shared_nodes;
        meshed.push(result);
    }
    Ok(meshed)
}

#[cfg(test)]
mod tests;
