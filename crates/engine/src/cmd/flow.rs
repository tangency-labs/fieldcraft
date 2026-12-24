//! `mesh.flow`: a body meshed for two-dimensional flow, a wall layer on the faces it names and
//! free quadrilaterals elsewhere ([`fieldcraft_mesh::flow`]), one hexahedron deep.
//!
//! The body is a straight extrusion of its section: a planar face, the same face opposite it, and
//! sides at right angles to both. The hexahedra's boundary faces are tagged with the body's
//! faces, so a fluid region's rows and the two-dimensional periodic pairing work as on any mesh.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::{FaceSurface, Shape, SurfaceMesh};
use fieldcraft_mesh::flow::{FlowOptions, MAX_GROWTH, MAX_LAYERS, WallLayer, flow_section};
use fieldcraft_mesh::planar::face_boundary;
use fieldcraft_mesh::quad::QuadOptions;
use fieldcraft_mesh::size::SizeField;
use fieldcraft_model::{ElementKind, Entity, GeometryRef};
use serde_json::{Value, json};

use super::extrude::{cross, face_refs, unit};
use super::hex::number;
use super::sizes::DEFAULT_RELATIVE_SIZE;
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const FLOW: CommandSpec = CommandSpec {
    id: "mesh.flow",
    label: "Flow Section Mesh",
    params: r#"{"faces": [{"body": "Air", "face": "F7"}, …] (the side faces that carry the wall layer), "first": 0.02 (the first cell's height off them), "growth": 1.2 (each cell of the layer over the one under it, 1 to 2), "layers": 12 (cells through the layer, 1 to 200; default: until they are as high as the wall's cells are long, fewer where they do not fit), "wall_size": 0.05 (the length of the cells along those faces; default the size there, and at most 15° of a curve), "size": 1.0 (the element size elsewhere; default the global size (mesh.size.global), else 1/25 of the body's bounding-box diagonal; local sizes and the growth of mesh.size.* apply), "body": "Air" (default the faces' body), "face": "F1" (the planar section face; default: the one the body is thinnest behind), "tolerance": 0.002 (chordal tolerance of the tessellation; default a tenth of the first cell, at most 1e-3 of the diagonal), "max_elements": 1000000 (1..=4000000)} — meshes a body that is a straight extrusion of a planar face for two-dimensional flow with the finite-volume solver: layers of hexahedra off the named faces, free quadrilaterals elsewhere, one hex8 deep between the section and the face opposite. Where a named face meets one that is not named (an inlet), the layer runs up to it. Replaces the body's mesh; element faces are tagged with the body's faces. Reports each layer's cells, count and thickness, and the quality"#,
    form: Some(super::forms::FLOW),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: flow,
};

/// The layer's growth when none is given: under the 1.25 the AIAA Drag Prediction Workshop's gridding guidelines set for
/// viscous layers (https://aiaa-dpw.larc.nasa.gov/Workshop4/gridding_guidelines_4.html).
const DEFAULT_GROWTH: f64 = 1.2;
/// The tessellation's chords stay within this fraction of the first cell of the walls.
const CELL_TOLERANCE: f64 = 0.1;
const MAX_ELEMENTS: u64 = 4_000_000;

/// The body the hexahedra fill: `body`, or the first face's.
pub(super) fn flow_body(_: &Session, p: &Value) -> Result<Vec<String>> {
    let name = match p.get("body").filter(|b| !b.is_null()) {
        Some(b) => b.as_str().ok_or_else(|| EngineError::param("body", ProblemKind::NotAName))?.to_string(),
        None => face_refs(p, "faces", true)?.first().map(|f| f.body.clone()).unwrap_or_default(),
    };
    GeometryRef::body(name.as_str())?;
    Ok(vec![name])
}

/// The section's plane: a point of it, its axes, the outward normal, the body's depth behind it
/// and the face opposite.
struct Plane {
    origin: [f64; 3],
    u: [f64; 3],
    v: [f64; 3],
    n: [f64; 3],
    depth: f64,
    opposite: u32,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

impl Plane {
    /// The plane of face `face` when the body is its straight extrusion: every other triangle
    /// stands on the plane, or lies in the one face opposite; the two faces have the same area and
    /// centre, and the body the volume of the prism between them.
    fn of(mesh: &SurfaceMesh, face: u32, normal: [f64; 3], origin: [f64; 3], tolerance: f64) -> Option<Plane> {
        let n = unit(normal)?;
        let t = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let u = unit(cross(n, t))?;
        let v = cross(n, u);
        let height = |p: [f64; 3]| dot(sub(p, origin), n);
        let depth = -mesh.positions.iter().map(|p| height(*p)).fold(f64::INFINITY, f64::min);
        if !(depth > tolerance && depth.is_finite()) {
            return None;
        }
        let (mut here, mut there, mut side, mut volume) = (0.0, 0.0, 0.0, 0.0);
        // The first moments of the two faces in the plane.
        let (mut centre, mut opposite_centre) = ([0.0; 2], [0.0; 2]);
        // The face opposite is the one whose triangles all lie on the plane at the far end. It is known before the sides
        // are looked at, since a sliver of it is seen as narrow as a side is.
        let mut far: BTreeMap<u32, bool> = BTreeMap::new();
        for (t, f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let on = t.iter().all(|i| mesh.positions.get(*i as usize).is_some_and(|p| (height(*p) + depth).abs() <= tolerance));
            *far.entry(*f).or_insert(true) &= on;
        }
        let mut far = far.into_iter().filter(|(f, on)| *on && *f != face).map(|(f, _)| f);
        let (Some(opposite), None) = (far.next(), far.next()) else { return None };
        for (t, f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let [a, b, c] = t.map(|i| mesh.positions.get(i as usize).copied());
            let (a, b, c) = (a?, b?, c?);
            let twice = cross(sub(b, a), sub(c, a));
            let area = 0.5 * dot(twice, twice).sqrt();
            let facing = 0.5 * dot(twice, n);
            volume += dot(sub(a, origin), twice) / 6.0;
            let seen = |p: [f64; 3]| [dot(sub(p, origin), u), dot(sub(p, origin), v)];
            let corners = [seen(a), seen(b), seen(c)];
            let moment = |sum: [f64; 2]| [0, 1].map(|k| sum[k] + area * corners.iter().map(|q| q[k]).sum::<f64>() / 3.0);
            let longest = (0..3).map(|i| distance(corners[i], corners[(i + 1) % 3])).fold(0.0, f64::max);
            if *f == face {
                here += area;
                centre = moment(centre);
            } else if *f == opposite {
                if facing > 0.0 {
                    return None;
                }
                there += area;
                opposite_centre = moment(opposite_centre);
            } else if facing.abs() <= tolerance * longest {
                // A side at right angles to the section is seen edge on, as a sliver along its curve no wider than the
                // tessellation's chords leave it.
                side += area;
            } else {
                return None;
            }
        }
        // The tessellation's chords leave the areas uncertain by its tolerance along the perimeter.
        let slack = 2.0 * tolerance * side / depth + f64::EPSILON.sqrt() * here;
        let prism = (here - there).abs() <= slack
            && (volume - here * depth).abs() <= slack * depth
            && distance(centre.map(|m| m / here), opposite_centre.map(|m| m / there)) <= 2.0 * tolerance;
        prism.then_some(Plane { origin, u, v, n, depth, opposite })
    }

    fn down(&self, p: [f64; 3]) -> [f64; 3] {
        let d = sub(p, self.origin);
        [dot(d, self.u), dot(d, self.v), dot(d, self.n)]
    }

    /// The point of the plane at `xy`, `z` above it.
    fn up(&self, xy: [f64; 2], z: f64) -> [f64; 3] {
        [0, 1, 2].map(|k| self.origin[k] + xy[0] * self.u[k] + xy[1] * self.v[k] + z * self.n[k])
    }
}

/// The section face `wanted`, or the planar face the body is thinnest behind that has `walls` on its sides, with its plane.
fn section(shape: &Shape, mesh: &SurfaceMesh, wanted: Option<&str>, walls: &BTreeSet<u32>, tolerance: f64) -> Result<(u32, Plane)> {
    let surfaces = shape.face_surfaces()?;
    let plane = |f: u32| match surfaces.get(f as usize) {
        Some(Some(FaceSurface::Plane { normal, point })) => Plane::of(mesh, f, *normal, *point, tolerance),
        _ => None,
    };
    if let Some(name) = wanted {
        let f = shape.face_index(name).ok_or_else(|| EngineError::invalid("face", format!("body `{}` has no face `{name}`", shape.name)))?;
        let plane = plane(f).ok_or_else(|| {
            EngineError::invalid("face", format!("body `{}` is not a straight extrusion of face `{name}` up to one face opposite it", shape.name))
        })?;
        return Ok((f, plane));
    }
    (0..surfaces.len() as u32)
        .filter(|f| !walls.contains(f))
        .filter_map(|f| Some((f, plane(f)?)))
        .filter(|(_, p)| !walls.contains(&p.opposite))
        .min_by(|a, b| a.1.depth.total_cmp(&b.1.depth).then(a.0.cmp(&b.0)))
        .ok_or_else(|| {
            EngineError::Params(format!(
                "body `{}` is not a straight extrusion of a planar face with the wall faces on its sides: a flow section has the same face front and back, and sides at right angles to them",
                shape.name
            ))
        })
}

/// The number of hex8's face with the corners `corners`.
fn face_number(corners: [usize; 4]) -> Result<u8> {
    let i = ElementKind::Hex8.faces().iter().position(|f| f.len() == 4 && corners.iter().all(|c| f.contains(c)));
    i.and_then(|i| u8::try_from(i + 1).ok()).ok_or_else(|| EngineError::Params("a hexahedron has no such face".into()))
}

fn flow(s: &mut Session, p: &Value) -> Result<Value> {
    let p = &super::sizes::sized(s, p);
    let refs = face_refs(p, "faces", true)?;
    let body = flow_body(s, p)?.into_iter().next().unwrap_or_default();
    let first = number(p, "first")?.ok_or_else(|| EngineError::param("first", ProblemKind::Required))?;
    let growth = match p.get("growth") {
        None => DEFAULT_GROWTH,
        Some(v) => v
            .as_f64()
            .filter(|g| (1.0..=MAX_GROWTH).contains(g))
            .ok_or_else(|| EngineError::invalid("growth", format!("a number from 1 to {MAX_GROWTH}")))?,
    };
    let layers = match p.get("layers") {
        None => None,
        Some(_) => Some(super::mesh::optional_count(p, "layers", 1, 1..=MAX_LAYERS as u64)?),
    };
    let max_elements = super::mesh::optional_count(p, "max_elements", 1_000_000, 1..=MAX_ELEMENTS)?;
    let shape = s
        .design
        .as_deref()
        .ok_or_else(|| EngineError::Params("open a design first".into()))?
        .body(&body)
        .ok_or_else(|| EngineError::invalid("body", format!("no body `{body}`")))?;
    // The faces that carry the layer, each reference with all its pieces.
    let names: Vec<String> = shape.faces().iter().map(|f| f.name.clone()).collect();
    let mut walls: BTreeSet<u32> = BTreeSet::new();
    for r in &refs {
        if r.body != body || !matches!(r.entity, Entity::Face(_)) {
            return Err(EngineError::invalid("faces", format!("{r} is not a face of body `{body}`")));
        }
        let mut found = false;
        for (i, name) in (0u32..).zip(&names) {
            if r.selects(&GeometryRef::face(body.as_str(), name.as_str())?) {
                walls.insert(i);
                found = true;
            }
        }
        if !found {
            return Err(EngineError::invalid("faces", format!("body `{body}` has no face for {r}")));
        }
    }
    let extent = shape.size()?;
    let least = fieldcraft_mesh::MIN_RELATIVE_TOLERANCE * extent;
    let tolerance = match number(p, "tolerance")? {
        Some(t) if t < least => {
            return Err(crate::units::below_diagonal("tolerance", fieldcraft_mesh::MIN_RELATIVE_TOLERANCE, extent, &format!("body `{body}`'s")));
        }
        Some(t) => t,
        None => (CELL_TOLERANCE * first).min(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * extent).max(least),
    };
    let mesh = shape.tessellate(tolerance)?;
    let wanted = match p.get("face").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(v.as_str().ok_or_else(|| EngineError::param("face", ProblemKind::NotAName))?),
    };
    let (face, plane) = section(shape, &mesh, wanted, &walls, tolerance)?;
    let local: Vec<[f64; 3]> = mesh.positions.iter().map(|q| plane.down(*q)).collect();
    let boundary = face_boundary(&local, &mesh.triangles, &mesh.tri_face, face, mesh.weld_distance).map_err(|e| EngineError::of_body(&body, e))?;
    let around: BTreeSet<u32> = boundary.loops.iter().flatten().filter_map(|c| c.id).collect();
    if let Some(i) = walls.iter().find(|i| !around.contains(i)) {
        let name = |i: u32| names.get(i as usize).cloned().unwrap_or_default();
        return Err(EngineError::invalid("faces", format!("face `{}` is not a side of the section, face `{}`", name(*i), name(face))));
    }

    // Cylinders along the depth: their nodes go onto the exact circle.
    let mut circles: BTreeMap<u32, ([f64; 2], f64)> = BTreeMap::new();
    for (i, surface) in (0u32..).zip(shape.face_surfaces()?) {
        if let Some(FaceSurface::Cylinder { origin, axis, radius }) = surface
            && walls.contains(&i)
            && unit(axis).is_some_and(|a| dot(a, plane.n).abs() > 1.0 - f64::EPSILON.sqrt())
        {
            let c = plane.down(origin);
            circles.insert(i, ([c[0], c[1]], radius));
        }
    }
    let onto = |id: u32, q: [f64; 2]| {
        let (c, r) = circles.get(&id)?;
        let d = [q[0] - c[0], q[1] - c[1]];
        let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
        ((l - r).abs() <= 2.0 * tolerance).then_some([c[0] + d[0] * r / l, c[1] + d[1] * r / l])
    };
    let size = number(p, "size")?.unwrap_or(DEFAULT_RELATIVE_SIZE * extent);
    let sizing = super::sizes::sizing(s)?;
    let field = sizing.field(&body, size)?;
    let in_plane = |q: [f64; 3]| field.size(plane.up([q[0], q[1]], 0.0));
    let options = FlowOptions {
        walls: &walls,
        layer: WallLayer { first, growth, layers, size: number(p, "wall_size")? },
        grading: sizing.growth,
        onto: &onto,
        quad: QuadOptions { max_elements, ..QuadOptions::default() },
    };
    let m = flow_section(&boundary.loops, &in_plane, &options).map_err(|e| EngineError::of_body(&body, e))?;

    // The section's nodes, and the same nodes on the face opposite; each quadrilateral's copy
    // there is the bottom of its hexahedron, whose top is the section.
    let count = m.nodes.len();
    let mut model = s.model.clone();
    let cleared = super::replace::clear(&mut model, [body.as_str()]);
    let (first_node, first_element) = super::fresh_labels(&model, 2 * count, m.quads.len())?;
    for (k, z) in [0.0, -plane.depth].into_iter().enumerate() {
        for (i, xy) in m.nodes.iter().enumerate() {
            model.set_node(first_node + (k * count + i) as u32, plane.up(*xy, z))?;
        }
    }
    let body_tag = model.geometry_tag(&GeometryRef::body(body.as_str())?)?;
    let tag = |model: &mut fieldcraft_model::Model, f: u32| -> Result<u32> {
        let name = names.get(f as usize).ok_or_else(|| EngineError::Params("the section borders an unknown face".into()))?;
        Ok(model.geometry_tag(&GeometryRef::face(body.as_str(), name.as_str())?)?)
    };
    let (front, back) = (tag(&mut model, face)?, tag(&mut model, plane.opposite)?);
    let (bottom, top) = (face_number([0, 1, 2, 3])?, face_number([4, 5, 6, 7])?);
    for (e, q) in m.quads.iter().enumerate() {
        let label = first_element + e as u32;
        let nodes = q.iter().map(|v| first_node + count as u32 + v).chain(q.iter().map(|v| first_node + v)).collect();
        model.set_element(label, ElementKind::Hex8, nodes)?;
        model.tag_element(label, body_tag)?;
        model.tag_element_face(label, bottom, back)?;
        model.tag_element_face(label, top, front)?;
    }
    let side = |k: usize| face_number([k, (k + 1) % 4, 4 + (k + 1) % 4, 4 + k]);
    let sides = [side(0)?, side(1)?, side(2)?, side(3)?];
    let mut tags: BTreeMap<u32, u32> = BTreeMap::new();
    for (e, edge, id) in &m.edges {
        let t = match tags.get(id) {
            Some(t) => *t,
            None => {
                let t = tag(&mut model, *id)?;
                tags.insert(*id, t);
                t
            }
        };
        let number = usize::from(*edge).checked_sub(1).and_then(|k| sides.get(k)).copied();
        let number = number.ok_or_else(|| EngineError::Params("a quadrilateral has no such edge".into()))?;
        model.tag_element_face(first_element + *e as u32, number, t)?;
    }

    let named = |ids: &[u32]| -> Vec<String> { ids.iter().filter_map(|i| names.get(*i as usize)).cloned().collect() };
    let stacks: Vec<Value> = m
        .stacks
        .iter()
        .map(|k| json!({"faces": named(&k.curves), "cells": k.cells, "layers": k.layers, "thickness": k.thickness, "shortened": k.shortened}))
        .collect();
    let warnings: Vec<String> = m
        .stacks
        .iter()
        .filter(|k| k.shortened)
        .map(|k| format!("The wall layer on {} has {} cells: more did not fit before the next wall", named(&k.curves).join(", "), k.layers))
        .collect();
    let (nodes, elements) = (model.nodes().len(), model.elements().len());
    s.model = model;
    let mut reply = json!({
        "body": body,
        "section": names.get(face as usize),
        "opposite": names.get(plane.opposite as usize),
        "depth": plane.depth,
        "kind": ElementKind::Hex8.name(),
        "elements": m.quads.len(),
        "layer_elements": m.layer_quads,
        "new_nodes": 2 * count,
        "wall_layers": stacks,
        "quality": {"min_scaled_jacobian": m.min_scaled_jacobian},
        "nodes": nodes,
        "model_elements": elements,
    });
    if !warnings.is_empty() {
        reply["warnings"] = json!(warnings);
    }
    Ok(cleared.report(s, reply))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::{TempDir, design_file};

    fn open(design: &str) -> (TempDir, Session) {
        let (dir, path) = design_file(&fieldcraft_geometry::script_design(design).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        (dir, s)
    }

    /// The faces of `body` whose surface `pick` accepts.
    fn faces(s: &Session, body: &str, pick: impl Fn(&FaceSurface) -> bool) -> Vec<Value> {
        let b = s.design.as_deref().unwrap().body(body).unwrap();
        let surfaces = b.face_surfaces().unwrap();
        b.faces().iter().zip(surfaces).filter(|(_, f)| f.as_ref().is_some_and(&pick)).map(|(f, _)| json!({"body": body, "face": f.name})).collect()
    }

    fn plane(n: [f64; 3]) -> impl Fn(&FaceSurface) -> bool {
        move |f| matches!(f, FaceSurface::Plane { normal, .. } if (0..3).all(|k| (normal[k] - n[k]).abs() < 1e-9))
    }

    /// The cylinder of the wake sample, meshed from its face alone: a first cell of 0.0195 D, and a case the fluid region
    /// check takes as two-dimensional.
    #[test]
    fn the_sample_cylinder_meshes_for_two_dimensional_flow() {
        let (_dir, mut s) = open(crate::sample::cylinder_wake::DESIGN);
        let hole = faces(&s, "Air", |f| matches!(f, FaceSurface::Cylinder { .. }));
        assert_eq!(hole.len(), 1);
        let params = json!({"faces": hole, "first": 1.95e-4, "wall_size": 2.5e-4, "size": 8e-3});
        let r = s.execute("mesh.flow", &params).unwrap();
        assert!((r["depth"].as_f64().unwrap() - 1e-3).abs() < 1e-12, "{r}");
        let layer = &r["wall_layers"][0];
        assert_eq!((layer["shortened"].as_bool(), r["wall_layers"].as_array().map(Vec::len)), (Some(false), Some(1)), "{r}");
        assert!(layer["cells"].as_u64().unwrap() >= 120, "{r}");
        assert!(r["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.3, "{r}");
        let quality = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(quality["invalid"]["count"], 0, "{quality}");
        // Every wall node is on the exact cylinder, and every first cell 0.0195 D high.
        s.execute("model.set.create", &json!({"name": "wall", "geometry": hole})).unwrap();
        let wall = s.model.resolve_set("wall").unwrap();
        assert_eq!(wall.nodes.len() as u64, 2 * layer["cells"].as_u64().unwrap());
        for n in &wall.nodes {
            let x = s.model.nodes()[n].xyz;
            assert!(((x[0] * x[0] + x[1] * x[1]).sqrt() - 5e-3).abs() < 1e-9, "{x:?}");
        }

        s.execute("model.material.create", &json!({"name": "Air", "density": 1.2, "fluid": {"type": "newtonian", "viscosity": 1.8e-5}})).unwrap();
        let (left, right) = (faces(&s, "Air", plane([-1.0, 0.0, 0.0])), faces(&s, "Air", plane([1.0, 0.0, 0.0])));
        s.execute(
            "model.fluid_region.create",
            &json!({"name": "Wake", "material": "Air", "boundaries": [
                {"faces": left, "condition": {"type": "inflow", "velocity": [0.15, 0.0, 0.0]}},
                {"faces": right, "condition": {"type": "outflow", "pressure": 0}}
            ]}),
        )
        .unwrap();
        let step = fieldcraft_model::steps::FluidFv {
            domain: "Wake".into(),
            end_time: 1.0,
            time_step: None,
            frames: 10,
            frames_from: None,
            ramp: None,
            reference: None,
            probes: vec![],
            vorticity_range: None,
        };
        s.model.add_step(fieldcraft_model::Step::new("Flow", fieldcraft_model::Procedure::FluidFv(step)), None).unwrap();
        let check = s.execute("model.fluid_region.check", &json!({"step": "Flow"})).unwrap();
        assert_eq!(check["ok"], true, "{check}");
        assert!((check["values"]["depth"].as_f64().unwrap() - 1e-3).abs() < 1e-9, "two-dimensional: {check}");
    }

    #[test]
    fn a_channel_layers_both_walls_and_the_section_may_be_named() {
        let design = r#"{"commands": [{"command": "solid.box", "params": {"length": 60, "width": 10, "height": 2, "corner": [0, 0, 0], "body_name": "Duct"}}]}"#;
        let (_dir, mut s) = open(design);
        let mut walls = faces(&s, "Duct", plane([0.0, 1.0, 0.0]));
        walls.extend(faces(&s, "Duct", plane([0.0, -1.0, 0.0])));
        let front = faces(&s, "Duct", plane([0.0, 0.0, 1.0]));
        let params = json!({"faces": walls, "first": 1e-4, "layers": 6, "size": 1e-3, "face": front[0]["face"]});
        let r = s.execute("mesh.flow", &params).unwrap();
        assert_eq!((r["section"].clone(), r["wall_layers"].as_array().map(Vec::len)), (front[0]["face"].clone(), Some(2)), "{r}");
        // Each side's element faces cover it.
        for (k, (n, area)) in
            [([1.0, 0.0, 0.0], 2e-5), ([0.0, 1.0, 0.0], 1.2e-4), ([0.0, 0.0, 1.0], 6e-4), ([0.0, 0.0, -1.0], 6e-4)].into_iter().enumerate()
        {
            let face = faces(&s, "Duct", plane(n));
            let name = format!("side-{k}");
            s.execute("model.set.create", &json!({"name": name, "geometry": face})).unwrap();
            let covered: f64 = s
                .model
                .resolve_set(&name)
                .unwrap()
                .faces
                .iter()
                .map(|f| {
                    let e = &s.model.elements()[&f.element];
                    let q: Vec<[f64; 3]> = e.kind.faces()[usize::from(f.face) - 1].iter().map(|i| s.model.nodes()[&e.nodes[*i]].xyz).collect();
                    let d = cross(sub(q[2], q[0]), sub(q[3], q[1]));
                    0.5 * dot(d, n)
                })
                .sum();
            assert!((covered - area).abs() < 1e-9 * area.max(1e-3), "{n:?}: {covered} vs {area}");
        }
    }

    /// A prism whose sides lean has two equal faces and the volume between them, and is still no straight extrusion.
    #[test]
    fn a_leaning_prism_is_no_extrusion() {
        let prism = |lean: f64, width: f64| {
            let low = [[0.0, 0.0], [1.0, 0.0], [1.0, width], [0.0, width]];
            let positions = [-1.0, 0.0].into_iter().flat_map(|z| low.map(|[x, y]| [x + lean * (z + 1.0), y, z])).collect();
            let quads = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];
            SurfaceMesh {
                positions,
                triangles: quads.iter().flat_map(|q: &[u32; 4]| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect(),
                tri_face: (0..6).flat_map(|f| [f, f]).collect(),
                ..SurfaceMesh::default()
            }
        };
        let of = |lean: f64| Plane::of(&prism(lean, 1.0), 1, [0.0, 0.0, 1.0], [0.0, 0.0, 0.0], 1e-4);
        // A section as narrow as the tolerance still has its face opposite.
        assert!(Plane::of(&prism(0.0, 1e-4), 1, [0.0, 0.0, 1.0], [0.0, 0.0, 0.0], 1e-4).is_some_and(|p| p.opposite == 0));
        assert!(of(0.0).is_some_and(|p| p.opposite == 0 && p.depth == 1.0));
        assert!(of(0.25).is_none() && of(1e-3).is_none());
    }

    #[test]
    fn what_is_no_flow_section_is_refused_by_name() {
        let design = r#"{"commands": [
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 2, "corner": [0, 0, 0], "body_name": "Duct"}},
            {"command": "solid.sphere", "params": {"center": [50, 0, 0], "radius": 5, "body_name": "Ball", "operation": "new"}}
        ]}"#;
        let (_dir, mut s) = open(design);
        let ball = faces(&s, "Ball", |_| true);
        let side = faces(&s, "Duct", plane([0.0, 1.0, 0.0]));
        let front = faces(&s, "Duct", plane([0.0, 0.0, 1.0]));
        let before = s.model.clone();
        for (params, says) in [
            (json!({"faces": ball, "first": 1e-4}), "straight extrusion"),
            (json!({"faces": front, "first": 1e-4, "face": front[0]["face"]}), "not a side"),
            (json!({"faces": side, "first": 1e-4, "body": "Ball"}), "not a face of body"),
            (json!({"faces": side, "first": 1e-4, "face": "nowhere"}), "no face"),
            (json!({"faces": side}), "first"),
            (json!({"faces": side, "first": -1.0}), "first"),
            (json!({"faces": side, "first": 1e-4, "growth": 9.0}), "growth"),
            (json!({"faces": side, "first": 1e-4, "layers": 0}), "layers"),
            (json!({"faces": side, "first": 1e-3, "growth": 1.5, "layers": 30}), "does not fit"),
            (json!({"faces": [], "first": 1e-4}), "faces"),
        ] {
            let e = s.execute("mesh.flow", &params).unwrap_err().to_string();
            assert!(e.contains(says), "{params}: {e}");
        }
        assert_eq!(s.model, before, "a refusal leaves the model as it was");
    }
}
