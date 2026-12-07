//! Generate conforming Tet4 meshes for explicitly paired CAD faces in one transaction.
use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_mesh::cdt::{CdtOptions, tetrahedralize_regions_with_budgets};
use fieldcraft_mesh::region_surface::{FacePair, RegionInput, assemble_with_controls, verify_finished_regions};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_mesh::tet::canonical::CanonicalSoup;
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_mesh::tet::regions::{finish_region, verify_interface};
use fieldcraft_mesh::tet::{Order, QualityOptions, default_target_size};
use fieldcraft_model::{Entity, GeometryRef, SeedConstraint, Set};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::cmd::{fresh_labels, hex, replace, seeds, sizes};
use crate::{EngineError, Result, Session};

pub(in crate::cmd) const MAX_PAIRS: usize = hex::MAX_BODIES;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Interface {
    name: String,
    a: GeometryRef,
    b: GeometryRef,
}

pub(super) fn interfaces(p: &Value) -> Result<Option<Vec<Interface>>> {
    let Some(mode) = p.get("meshing") else { return Ok(None) };
    if let Some(key) = mode.as_object().and_then(|object| object.keys().find(|k| !matches!(k.as_str(), "type" | "interfaces"))) {
        return Err(EngineError::Params(format!("unknown body meshing parameter `{key}`")));
    }
    match mode.get("type").and_then(Value::as_str) {
        Some("independent") if mode.get("interfaces").is_none() => Ok(None),
        Some("together") => {
            let rows = mode
                .get("interfaces")
                .and_then(Value::as_array)
                .filter(|r| (1..=MAX_PAIRS).contains(&r.len()))
                .ok_or_else(|| EngineError::Params(format!("select 1 to {MAX_PAIRS} CAD face pairs to mesh together")))?;
            let mut used = BTreeSet::new();
            let mut pairs = Vec::with_capacity(rows.len());
            for row in rows {
                let mut pair: Interface =
                    serde_json::from_value(row.clone()).map_err(|e| EngineError::Params(format!("invalid material interface: {e}")))?;
                fieldcraft_model::check_name("interface set", &pair.name)?;
                if pair.a.body == pair.b.body || !matches!((&pair.a.entity, &pair.b.entity), (Entity::Face(_), Entity::Face(_))) {
                    return Err(EngineError::Params(format!("interface `{}` needs one CAD face from each of two distinct bodies", pair.name)));
                }
                // A fixed visit order also fixes the chosen surface orientation and output labels.
                if pair.b < pair.a {
                    std::mem::swap(&mut pair.a, &mut pair.b);
                }
                for face in [&pair.a, &pair.b] {
                    if !used.insert(face.clone()) {
                        return Err(EngineError::Params(format!("ambiguous interface `{}`: {face} already belongs to a pair", pair.name)));
                    }
                }
                pairs.push(pair);
            }
            pairs.sort_by(|l, r| (&l.a, &l.b).cmp(&(&r.a, &r.b)));
            Ok(Some(pairs))
        }
        _ => Err(EngineError::Params("choose independent or together body meshing; only together accepts interface pairs".into())),
    }
}

fn selected(p: &Value, pairs: &[Interface]) -> Result<Vec<String>> {
    let names: BTreeSet<_> = pairs.iter().flat_map(|i| [&i.a.body, &i.b.body]).cloned().collect();
    if names.len() > hex::MAX_BODIES {
        return Err(EngineError::Params(format!("select at most {} bodies", hex::MAX_BODIES)));
    }
    if let Some(body) = p.get("body")
        && !body.as_str().is_some_and(|b| names.contains(b))
    {
        return Err(EngineError::Params("the selected body must participate in a material interface".into()));
    }
    Ok(names.into_iter().collect())
}

pub(in crate::cmd) fn targets(s: &Session, p: &Value) -> Result<Vec<String>> {
    match interfaces(p)? {
        Some(pairs) => selected(p, &pairs),
        None => replace::body_or_all(s, p),
    }
}

struct Body {
    name: String,
    faces: Vec<String>,
    analytic: Vec<Option<AnalyticSurface>>,
    surface: BoundarySurface,
    options: QualityOptions,
    size: f64,
}

fn prepare(shape: &fieldcraft_geometry::Shape, p: &Value, options: QualityOptions) -> Result<Body> {
    let input = hex::shape_input(shape, hex::number(p, "tolerance")?)?;
    let soup = CanonicalSoup::new(&input.mesh.positions, &input.mesh.triangles, &input.mesh.tri_face)?;
    let analytic = soup.analytic(&super::analytic_surfaces(shape));
    let faces = soup
        .faces
        .iter()
        .map(|&i| input.face_names.get(i as usize).cloned().ok_or_else(|| EngineError::Params("missing CAD face tag".into())))
        .collect::<Result<_>>()?;
    let surface = BoundarySurface::new(&soup.positions, &soup.triangles, &soup.tri_face, &super::surface_options(p, &input.mesh)?)
        .map_err(|e| super::tet_boundary_error(hex::surface_body(&input, e, false)))?
        .smooth_inside(&super::smooth_faces(&analytic));
    let size = match options.size {
        Some(h) => h,
        None => default_target_size(surface.points())?,
    };
    Ok(Body { name: input.name, faces, analytic, surface, options, size })
}

fn cad_face(bodies: &[Body], face: &GeometryRef) -> Result<(u32, u32)> {
    let i = bodies.binary_search_by(|b| b.name.cmp(&face.body)).map_err(|_| EngineError::Params(format!("unknown body `{}`", face.body)))?;
    let body = &bodies[i];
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

/// Resolve hard divisions by CAD edge incidence before comparing the two rims.
fn rim_seeds(s: &Session, pairs: &[Interface]) -> Result<Vec<(usize, usize, fieldcraft_mesh::seeds::EdgeSeed)>> {
    if s.model.seeds().iter().all(|seed| seed.constraint == SeedConstraint::Free) {
        return Ok(Vec::new());
    }
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a CAD design first".into()))?;
    let mut faces = BTreeMap::new();
    for (i, pair) in pairs.iter().enumerate() {
        faces.insert(&pair.a, (i, 0));
        faces.insert(&pair.b, (i, 1));
    }
    let mut out = Vec::new();
    for shape in &design.bodies {
        if !s.model.seeds().iter().any(|seed| seed.on.body == shape.name) || !faces.keys().any(|g| g.body == shape.name) {
            continue;
        }
        let tolerance = shape.size()? * fieldcraft_geometry::EDGE_TOLERANCE;
        for e in shape.edges()? {
            let Some(edge) = seeds::edge_ref(shape, &e) else { continue };
            let adjacent = seeds::edge_faces(shape, &e);
            let Some(seed) = s.model.edge_seed(&edge, &adjacent, e.length()).filter(|s| s.constraint != SeedConstraint::Free) else { continue };
            for f in &adjacent {
                if let Some(&(pair, side)) = faces.get(f) {
                    out.push((pair, side, seeds::mesh_seed(seed, &e, tolerance, format!("{}:{}", shape.name, e.name))));
                }
            }
        }
    }
    Ok(out)
}

/// Tet remeshing allocates fresh labels. A retained element sharing a node with
/// the old mesh would lose its connection, including an already conforming material face.
pub(super) fn check_retained_nodes<'a>(model: &fieldcraft_model::Model, names: impl IntoIterator<Item = &'a str>) -> Result<()> {
    let names: BTreeSet<_> = names.into_iter().collect();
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

pub(super) fn generate(
    s: &mut Session,
    p: &Value,
    pairs: Vec<Interface>,
    cdt: &CdtOptions,
    options: &QualityOptions,
    quality: bool,
) -> Result<Value> {
    if options.order != Order::Linear {
        return Err(EngineError::Params("meshing bodies together requires linear Tet4 elements".into()));
    }
    if p.get("surface").is_some() {
        return Err(hex::refuse_surface(s, p));
    }
    let names = selected(p, &pairs)?;
    check_retained_nodes(&s.model, names.iter().map(String::as_str))?;
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a CAD design first".into()))?;
    let mut sizing = sizes::sizing(s)?;
    if p.get("grading").is_some() {
        sizing.growth = options.grading;
    }
    let seeds = seeds::edge_seeds(s)?;
    let mut bodies = Vec::with_capacity(names.len());
    for name in &names {
        let shape = design.body(name).ok_or_else(|| EngineError::Params(format!("no CAD body `{name}`")))?;
        let mut options = sizing.tet_options(name, p, options);
        options.seeds.clone_from(&seeds);
        bodies.push(prepare(shape, p, options).map_err(|e| EngineError::context(format!("body `{name}`"), e))?);
    }
    let mut sets: BTreeMap<&str, Vec<GeometryRef>> = BTreeMap::new();
    let mut marked = Vec::with_capacity(pairs.len());
    let descriptions: Vec<_> = pairs.iter().map(|i| format!("{} ({} and {})", i.name, i.a, i.b)).collect();
    for (i, description) in pairs.iter().zip(&descriptions) {
        let face = |g| cad_face(&bodies, g).map_err(|e| EngineError::context(description, e));
        let ((a, at), (b, bt)) = (face(&i.a)?, face(&i.b)?);
        marked.push(FacePair { name: description.as_str(), regions: [a, b], tags: [at, bt] });
        sets.entry(&i.name).or_default().extend([i.a.clone(), i.b.clone()]);
    }
    let mut new_sets = BTreeMap::new();
    for (name, refs) in sets {
        let set = Set::of_geometry(refs).normalized()?;
        match s.model.set(name) {
            Some(old) if *old != set => return Err(EngineError::Params(format!("interface set `{name}` already selects different entities"))),
            Some(_) => (),
            None => {
                new_sets.insert(name, set);
            }
        }
    }
    fieldcraft_model::progress::stage("Joint Tet4: shared boundary", None, "");
    let inputs: Vec<_> = bodies.iter().map(|b| RegionInput { name: &b.name, surface: &b.surface, size: b.size }).collect();
    let rim = rim_seeds(s, &pairs)?;
    let constraints: Vec<_> = rim.iter().map(|(i, _, seed)| (*i, seed)).collect();
    let largest_body_size = inputs.iter().map(|b| b.size).fold(0.0, f64::max);
    let field = sizing.local_field(largest_body_size)?;
    let plc = assemble_with_controls(
        &inputs,
        &marked,
        fieldcraft_model::MAX_ELEMENTS,
        options.max_points,
        &constraints,
        field.as_ref().map(|f| f as &dyn fieldcraft_mesh::size::SizeField),
    )?;
    if plc.points.len() > options.max_points {
        return Err(EngineError::Params("joint surface exceeds max_points".into()));
    }
    // The command caps material output. Recovery has its separate budget for the
    // enclosing box and exterior, which the result does not retain.
    let recovery = CdtOptions {
        max_steiner: cdt.max_steiner.min(options.max_points - plc.points.len()),
        max_tets: cdt.max_tets.max(CdtOptions::default().max_tets),
    };
    fieldcraft_model::progress::stage("Joint Tet4: boundary recovery", None, "");
    let regions = tetrahedralize_regions_with_budgets(&plc.points, &plc.triangles, &plc.sides, &recovery, options.max_tets, quality)
        .map_err(|e| EngineError::context(format!("joint CDT for {}", descriptions.join(", ")), e))?;
    let mut finished = BTreeMap::new();
    let mut remaining_tets = options.max_tets;
    let mut remaining_points = options.max_points;
    let mut shared_ids = BTreeSet::new();
    let mut pending = regions.iter().map(|r| r.mesh.tets.len()).sum::<usize>();
    for mut region in regions {
        pending = pending.checked_sub(region.mesh.tets.len()).ok_or_else(|| EngineError::Params("inconsistent regional tetrahedron count".into()))?;
        let id = region.region;
        let k = id.checked_sub(1).ok_or_else(|| EngineError::Params("exterior region in volume mesh".into()))? as usize;
        let body = bodies.get(k).ok_or_else(|| EngineError::Params(format!("unassigned volume region {id}")))?;
        let surface = plc.surfaces.get(k).ok_or_else(|| EngineError::Params(format!("missing boundary of {}", body.name)))?;
        for f in &mut region.mesh.boundary {
            let t = f.triangle as usize;
            f.triangle = plc
                .sides
                .get(t)
                .and_then(|sides| sides.iter().position(|&s| s == id))
                .and_then(|side| plc.local_triangles.get(t)?.get(side).copied().flatten())
                .ok_or_else(|| EngineError::Params(format!("missing CAD face of region {id} on triangle {t}")))?;
        }
        let tags: Vec<_> = marked.iter().filter_map(|m| m.regions.iter().position(|r| *r == id).map(|side| m.tags[side])).collect();
        let regional_options = QualityOptions {
            max_tets: remaining_tets.checked_sub(pending).ok_or_else(|| EngineError::Params("joint mesh exceeds max_tets".into()))?,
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
        remaining_points = remaining_points
            .checked_sub(result.mesh().points.len() - already_shared)
            .ok_or_else(|| EngineError::Params("joint mesh exceeds max_points".into()))?;
        remaining_tets =
            remaining_tets.checked_sub(result.mesh().elements.len()).ok_or_else(|| EngineError::Params("joint mesh exceeds max_tets".into()))?;
        if finished.insert(id, result).is_some() {
            return Err(EngineError::Params(format!("duplicate volume region {id}")));
        }
    }
    if plc.seed_chains.len() != rim.len() {
        return Err(EngineError::Params("joint surface is missing one or more prescribed rim chains".into()));
    }
    let mut seed_reports = BTreeMap::<u32, BTreeMap<&str, (usize, usize)>>::new();
    for ((pair, side, seed), chain) in rim.iter().zip(&plc.seed_chains) {
        let m = &marked[*pair];
        let region = finished.get(&m.regions[*side]).ok_or_else(|| EngineError::Params(format!("{}: missing seeded region", m.name)))?;
        let count = region.verify_seed(m.tags[*side], seed, chain).map_err(|e| EngineError::context(m.name, e))?;
        seed_reports.entry(m.regions[*side]).or_default().insert(&seed.name, (seed.count, count));
    }
    let mut interface_report = Vec::new();
    for (m, pair) in marked.iter().zip(&pairs) {
        let region = |r| finished.get(&r).ok_or_else(|| EngineError::Params(format!("{}: missing region {r}", m.name)));
        let faces =
            verify_interface(region(m.regions[0])?, m.tags[0], region(m.regions[1])?, m.tags[1]).map_err(|e| EngineError::context(m.name, e))?;
        interface_report.push(json!({"name":pair.name,"a":pair.a,"b":pair.b,"triangles":faces}));
    }
    if quality {
        fieldcraft_model::progress::stage("Joint Tet4: validate final boundaries", None, "");
        let skins = bodies
            .iter()
            .enumerate()
            .map(|(i, b)| {
                let r = finished.get(&(i as u32 + 1)).ok_or_else(|| EngineError::Params(format!("missing region for {}", b.name)))?;
                Ok((b.name.as_str(), r))
            })
            .collect::<Result<Vec<_>>>()?;
        verify_finished_regions(&skins, &marked)?;
    }
    let cleared = replace::clear(&mut s.model, names.iter().map(String::as_str));
    let node_count = options.max_points - remaining_points;
    let element_count = options.max_tets - remaining_tets;
    let (first_node, first_element) = fresh_labels(&s.model, node_count, element_count)?;
    let mut next_node = first_node;
    let mut next_element = first_element;
    let mut shared = BTreeMap::new();
    let mut reports = Vec::new();
    let mut volume = 0.0;
    for (k, body) in bodies.iter().enumerate() {
        let id = k as u32 + 1;
        let (mesh, shared_nodes) =
            finished.remove(&id).ok_or_else(|| EngineError::Params(format!("body `{}` has no tetrahedra", body.name)))?.into_parts();
        let mut labels = Vec::with_capacity(mesh.points.len());
        for (i, xyz) in mesh.points.iter().enumerate() {
            let shared_id = shared_nodes.get(&(i as u32));
            let label = if let Some(&label) = shared_id.and_then(|id| shared.get(id)) {
                label
            } else {
                let n = next_node;
                s.model.set_node(n, *xyz)?;
                next_node += 1;
                if let Some(id) = shared_id {
                    shared.insert(*id, n);
                }
                n
            };
            labels.push(label);
        }
        super::add_tet_elements(&mut s.model, &body.name, &body.faces, &mesh, next_element, |v| labels.get(v as usize).copied())?;
        let mut body_seeds = seed_reports.remove(&id).unwrap_or_default();
        for (name, count, edges) in &mesh.report.seeds {
            body_seeds.entry(name).or_insert((*count, *edges));
        }
        let seeds: Vec<_> = body_seeds.into_iter().map(|(name, (count, edges))| json!({"edge":name,"count":count,"mesh_edges":edges})).collect();
        reports.push(json!({"body":body.name,"elements":mesh.elements.len(),"nodes":mesh.points.len(),"first_element":next_element,
            "size":body.size,"volume":mesh.report.volume,"boundary_volume":mesh.report.boundary_volume,
             "seeds": seeds,
            "quality":{"cdt":super::quality_json(&mesh.report.input),"mesh":super::quality_json(&mesh.report.output),
                "unsnapped":mesh.report.unsnapped,"snap_gap":mesh.report.snap_gap,"stopped":mesh.report.stopped}}));
        next_element += mesh.elements.len() as u32;
        volume += mesh.report.volume;
    }
    for (name, set) in new_sets {
        s.model.add_set(name, set)?;
    }
    Ok(cleared.report(s,json!({"meshing":"together","kind":"tet4","nodes":node_count,"elements":element_count,"first_node":first_node,"first_element":first_element,"volume":volume,"bodies":reports,"interfaces":interface_report})))
}

#[cfg(test)]
mod tests;
