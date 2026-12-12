//! Pyramid transitions between a tet cell and the hex cells across its partitions (#439).
//!
//! The tet cell is meshed after the hex cells: its cut faces that face hex cells are replaced by
//! a pyramid on every hex element face there ([`fieldcraft_mesh::transition`]), the tetrahedra
//! fill the rest and keep the pyramids' sides, and the pyramids join the hex nodes to the tet
//! nodes. The mesh is conforming across the cut, so no tie is needed there.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_mesh::cdt::{CdtOptions, tetrahedralize};
use fieldcraft_mesh::quality::{Validity, element_validity};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_mesh::tet::{Order, QualityMesh, QualityOptions, quality_mesh};
use fieldcraft_mesh::transition::{Transition, apex_points, pyramid_surface};
use fieldcraft_model::{ElementKind, GeometryRef, Model};
use serde_json::{Value, json};

use super::super::hex::Input;
use super::super::mesh::{BodyTets, add_tets, analytic_surfaces};
use crate::{EngineError, Result};

/// The hex faces cover the cut faces when their areas agree to this fraction.
const AREA_MATCH: f64 = 1e-3; // unit-factors: relative to the cut's area

/// A tet cell meshed against the pyramids on its hex neighbours' faces.
pub(super) struct Pyramids {
    pub(super) tets: BodyTets,
    connectivity: PyramidConnectivity,
    /// The interfaces it makes (reply entries).
    pub(super) interfaces: Vec<Value>,
}

struct PyramidConnectivity {
    /// Existing hex node labels keyed by the tetrahedral points they replace.
    shared: BTreeMap<u32, u32>,
    /// Pyramid nodes in element order, as tetrahedral point indices.
    elements: Vec<Vec<u32>>,
    kind: ElementKind,
}

/// The base name of a cut face (`partition:P:a` of `partition:P:a#1`): its partition and side.
fn cut_of(name: &str) -> Option<(&str, usize)> {
    let base = name.split_once('#').map_or(name, |(b, _)| b);
    let (partition, side) = base.strip_prefix("partition:")?.rsplit_once(':')?;
    Some((partition, usize::from(side == "b")))
}

/// Mesh tet cell `input` with pyramids on the faces of the hex cells `hex` (already in `model`)
/// across its cut faces. `Ok(Err(why))` when there is no such face or the transition cannot be
/// built (the caller meshes the cell plainly and ties it); limits and a cancel are errors.
pub(super) fn mesh_with_pyramids(
    design: &fieldcraft_geometry::Design,
    model: &Model,
    p: &Value,
    input: &Input,
    hex: &[String],
    cdt: &CdtOptions,
    options: &QualityOptions,
    display: &fieldcraft_model::DisplaySystem,
) -> Result<std::result::Result<Pyramids, String>> {
    // The hex element faces across each of the cell's cut faces.
    let sides = super::interfaces::cut_sides(model, hex);
    let mut cut: Vec<u32> = Vec::new();
    let mut quads = Vec::new();
    let mut bases = Vec::new();
    let order = if options.order == Order::Quadratic { 8 } else { 4 };
    let mut interfaces = Vec::new();
    let mut seen: BTreeSet<(String, String)> = BTreeSet::new();
    for (i, name) in input.face_names.iter().enumerate() {
        let Some((partition, side)) = cut_of(name) else { continue };
        let Some(across) = sides.get(partition).and_then(|s| s.get(1 - side)) else { continue };
        if across.is_empty() {
            continue;
        }
        cut.push(i as u32);
        for other in across {
            if !seen.insert((partition.to_string(), other.body.clone())) {
                continue;
            }
            for f in &other.faces {
                let nodes = model.face_nodes(*f).unwrap_or_default();
                let Some(q) = nodes.get(..4).and_then(|corners| <[u32; 4]>::try_from(corners).ok()).filter(|_| nodes.len() == order) else {
                    return Ok(Err(format!("`{}` has cut faces that do not match the tetrahedral mesh order", other.body)));
                };
                quads.push(q);
                bases.push(nodes);
            }
            interfaces.push((partition.to_string(), other.body.clone(), other.faces.len()));
        }
    }
    if quads.is_empty() {
        return Ok(Err("no hex cell faces it across a partition".into()));
    }
    // The hex faces must cover the cut faces exactly (a cut shared with a tet cell, or a hex
    // cell larger than this one, is tied instead).
    let xyz = |n: u32| model.node(n).map(|x| x.xyz).unwrap_or([f64::NAN; 3]);
    let positions: Vec<[[f64; 3]; 4]> = quads.iter().map(|q| q.map(xyz)).collect();
    let quad_area: f64 = positions.iter().map(|q| 0.5 * norm(cross(sub(q[2], q[0]), sub(q[3], q[1])))).sum();
    let m = &input.mesh;
    let cut_area: f64 = m
        .triangles
        .iter()
        .zip(&m.tri_face)
        .filter(|(_, f)| cut.contains(f))
        .map(|(t, _)| {
            let c = t.map(|v| m.positions.get(v as usize).copied().unwrap_or([f64::NAN; 3]));
            0.5 * norm(cross(sub(c[1], c[0]), sub(c[2], c[0])))
        })
        .sum();
    if !((quad_area - cut_area).abs() <= AREA_MATCH * cut_area) {
        return Ok(Err(format!(
            "the hex cells' faces do not cover its cut faces (their areas differ by {:.3} %)",
            100.0 * (quad_area - cut_area).abs() / cut_area
        )));
    }
    let tag = u32::try_from(input.face_names.len()).map_err(|_| EngineError::Params("too many faces".into()))?;
    let welding = super::super::mesh::surface_options(p, m)?;
    let built = || -> fieldcraft_mesh::Result<(QualityMesh, Transition, usize, usize, f64)> {
        let surface = BoundarySurface::new(&m.positions, &m.triangles, &m.tri_face, &welding)?;
        let t = pyramid_surface(&surface, &cut, &positions, tag)?;
        // Already welded: nothing more merges.
        let exact = fieldcraft_mesh::surface::SurfaceOptions { weld_tolerance: 0.0, weld_distance: 0.0, ..welding };
        let region = BoundarySurface::new(&t.positions, &t.triangles, &t.tri_face, &exact)?;
        let tets = tetrahedralize(&region, cdt)?;
        let mut analytic = design.body(&input.name).map(analytic_surfaces).unwrap_or_default();
        analytic.resize(tag as usize, None);
        analytic.push(None);
        let o = QualityOptions { seeds: input.seeds.clone(), frozen_faces: vec![tag], ..options.clone() };
        let mesh = quality_mesh(&region, &tets, analytic, &o)?;
        Ok((mesh, t, tets.steiner.len(), tets.stats.cavities, region.volume()))
    };
    let (mut mesh, transition, steiner, cavities, volume) = match built() {
        Ok(x) => x,
        Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => return Err(EngineError::Model(fieldcraft_model::Error::Cancelled)),
        Err(e) if e.kind() == Some(fieldcraft_mesh::Kind::Limit) => return Err(e.into()),
        Err(e) => return Ok(Err(crate::units::mesh_error_text(&e, display))),
    };
    let connectivity = match pyramid_connectivity(model, &mut mesh, &transition, &bases, tag) {
        Ok(connectivity) => connectivity,
        Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => return Err(fieldcraft_model::Error::Cancelled.into()),
        Err(e) => return Ok(Err(crate::units::mesh_error_text(&e, display))),
    };
    let tets = BodyTets::new(input.name.clone(), input.face_names.clone(), mesh, steiner, cavities, volume);
    let interfaces = interfaces
        .into_iter()
        .map(|(partition, other, faces)| json!({"partition": partition, "cells": [other, input.name], "joined": "pyramids", "pyramids": faces}))
        .collect();
    Ok(Ok(Pyramids { tets, connectivity, interfaces }))
}

fn edge_key(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

/// Match by corner indices so midside nodes keep their identities even when the hex and tet
/// projected an edge differently. The hex owns the base edges and the tets own the apex edges.
fn pyramid_connectivity(
    model: &Model,
    mesh: &mut QualityMesh,
    transition: &Transition,
    bases: &[Vec<u32>],
    internal_tag: u32,
) -> fieldcraft_mesh::Result<PyramidConnectivity> {
    use fieldcraft_mesh::Error;

    let apexes = apex_points(mesh, transition)?;
    let quadratic = mesh.kind == ElementKind::Tet10;
    let kind = if quadratic { ElementKind::Pyramid13 } else { ElementKind::Pyramid5 };
    let mut corners = BTreeMap::new();
    let mut mids = BTreeMap::new();
    for face in mesh.boundary.iter().filter(|f| f.face == internal_tag) {
        let e = mesh.elements.get(face.tet as usize).ok_or_else(|| Error::Failed("pyramid side has no tetrahedron".into()))?;
        for &v in e.iter().take(4) {
            let point = mesh.points.get(v as usize).ok_or_else(|| Error::Failed("pyramid side has an invalid corner".into()))?;
            corners.insert(point.map(f64::to_bits), v);
        }
        if quadratic {
            for &edge in ElementKind::Tet10.edges() {
                let &[a, b, mid] = edge else { return Err(Error::Failed("invalid tet10 edge order".into())) };
                let (Some(&i), Some(&j), Some(&m)) = (e.get(a), e.get(b), e.get(mid)) else {
                    return Err(Error::Failed("pyramid side has a tetrahedron without its midside nodes".into()));
                };
                mids.insert(edge_key(i, j), m);
            }
        }
    }

    let mut shared = BTreeMap::new();
    let mut adjusted = BTreeSet::new();
    let mut elements = Vec::with_capacity(bases.len());
    let mut share = |local: u32, hex: u32| -> fieldcraft_mesh::Result<()> {
        let xyz = model.node(hex).ok_or_else(|| Error::Failed("pyramid base node is missing".into()))?.xyz;
        // Separately meshed hex cells label a node on their common edge twice: the tet node takes
        // the first label, and `join` merges the coincident hex nodes afterwards.
        if let Some(previous) = shared.insert(local, hex).filter(|&previous| previous != hex) {
            if model.node(previous).map(|n| n.xyz) != Some(xyz) {
                return Err(Error::Failed("a transition node has conflicting hex nodes".into()));
            }
            shared.insert(local, previous);
        }
        let point = mesh.points.get_mut(local as usize).ok_or_else(|| Error::Failed("pyramid node is out of range".into()))?;
        if *point != xyz {
            *point = xyz;
            adjusted.insert(local);
        }
        Ok(())
    };
    for (base, apex) in bases.iter().zip(apexes) {
        fieldcraft_model::progress::check()?;
        let mut nodes = Vec::with_capacity(kind.node_count());
        for &hex in base.iter().take(4) {
            let v = model
                .node(hex)
                .and_then(|n| corners.get(&n.xyz.map(f64::to_bits)).copied())
                .ok_or_else(|| Error::Failed("a pyramid base corner is missing from the tet mesh".into()))?;
            share(v, hex)?;
            nodes.push(v);
        }
        nodes.push(apex);
        if quadratic {
            let [a, b, c, d, _] = <[u32; 5]>::try_from(nodes.as_slice()).map_err(|_| Error::Failed("pyramid has an incomplete base".into()))?;
            let base_edges = [[a, b], [b, c], [c, d], [d, a]];
            let side_edges = [a, b, c, d].map(|v| [v, apex]);
            for (i, [u, v]) in base_edges.into_iter().chain(side_edges).enumerate() {
                let mid = mids.get(&edge_key(u, v)).copied().ok_or_else(|| Error::Failed("a pyramid edge is missing from the tet mesh".into()))?;
                if let Some(&hex) = base.get(4 + i) {
                    share(mid, hex)?;
                }
                nodes.push(mid);
            }
        }
        elements.push(nodes);
    }

    if quadratic {
        let validate = |kind, nodes: &[u32]| -> fieldcraft_mesh::Result<()> {
            fieldcraft_model::progress::check()?;
            let xyz = nodes
                .iter()
                .map(|&node| mesh.points.get(node as usize).copied().ok_or_else(|| Error::Failed("pyramid transition point is out of range".into())))
                .collect::<fieldcraft_mesh::Result<Vec<_>>>()?;
            if element_validity(kind, &xyz)?.validity != Validity::Valid {
                return Err(Error::Failed("the quadratic pyramid transition would create an invalid element".into()));
            }
            Ok(())
        };
        for nodes in &elements {
            validate(kind, nodes)?;
        }
        if !adjusted.is_empty() {
            for nodes in &mesh.elements {
                if nodes.iter().any(|n| adjusted.contains(n)) {
                    validate(mesh.kind, nodes)?;
                }
            }
        }
    }
    Ok(PyramidConnectivity { shared, elements, kind })
}

/// Add the cell's tetrahedra and pyramids, sharing their interface nodes with the hex mesh.
pub(super) fn add(model: &mut Model, mut c: Pyramids) -> Result<(usize, usize)> {
    let tag = c.tets.face_names.len() as u32;
    c.tets.mesh.boundary.retain(|b| b.face != tag);
    let (first_node, _) = add_tets(model, &c.tets.name, &c.tets.face_names, &c.tets.mesh)?;
    let PyramidConnectivity { shared, elements, kind } = c.connectivity;
    let merge = shared.iter().map(|(&local, &hex)| (first_node + local, hex)).collect();
    model.merge_nodes(&merge)?;
    let (_, first) = crate::cmd::fresh_labels(model, 0, elements.len())?;
    let body = model.geometry_tag(&GeometryRef::body(c.tets.name.as_str())?)?;
    for (k, nodes) in elements.iter().enumerate() {
        let label = first + k as u32;
        let nodes = nodes.iter().map(|&i| shared.get(&i).copied().unwrap_or(first_node + i)).collect();
        model.set_element(label, kind, nodes)?;
        model.tag_element(label, body)?;
    }
    Ok((c.tets.mesh.elements.len() + elements.len(), c.tets.mesh.points.len() - shared.len()))
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
