//! Unstructured all-hexahedral meshing (`mesh.hex.octree`) of the open design's bodies.

use fieldcraft_mesh::octree::{OctreeEstimate, OctreeHexMesh, OctreeOptions, octree_estimate, octree_hex_mesh_exact};
use fieldcraft_mesh::size::RegionSize;
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_mesh::tet::geometry::Tessellation;
use fieldcraft_model::{ElementKind, GeometryRef, MAX_ELEMENTS};
use serde_json::{Value, json};

use super::hex::{Input, inputs, number, tag_faces};
use super::mesh::optional_count;
use super::sizes::DEFAULT_RELATIVE_SIZE;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const HEX_OCTREE: CommandSpec = CommandSpec {
    id: "mesh.hex.octree",
    label: "Octree Hex Mesh",
    params: r#"{"body": "Body1" or "bodies": ["Body1", "Body2"] (not both, as in mesh.hex.generate; default: every body of the open design; an imported surface, named as a body or by its index as "surface", is refused: triangles without a B-rep are never volume-meshed), "size": 2.0 (element size in the interior, a length; default the global size (mesh.size.global), else 1/25 of the bounding-box diagonal), "tolerance": 0.05 (chordal tolerance of the tessellation, a length; default 1e-3 of the diagonal), "max_depth": 4 (the most refinement levels below the size, each a third, 0..=5; the levels the part's thinnest wall, narrowest face and smallest local size (mesh.size.set) need are found before meshing, and a part that needs more levels or more than max_elements cells fails at once, naming them), "max_elements": 2000000 (1..=10000000; default the session limit; a mesh whose planned grids hold more elements is refused before anything is meshed, with the estimate per body), "attempts": 4 (builds, refining where one failed, 1..=8), "max_sweeps": 300 (optimiser sweeps, 0..=10000), and the boundary options of mesh.tet.generate ("weld", "weld_distance", "feature_angle")} — replaces the meshes of the bodies it meshes (as mesh.tet.generate; other bodies keep theirs) with an unstructured all-hex8 mesh of any part: an adaptive 3-refinement grid (root cells at `size`, refined where the size controls ask for smaller elements) with conforming transition templates, a core inside the part, two boundary layers that capture every B-rep face boundary and sharp edge, and untangling. Every element is proven valid; boundary element faces are tagged with their B-rep faces (named as in geometry.bodies; by index when a face has no name), so sets by geometry resolve. Reports per body the elements, quality, volume and grid statistics (root cell size, levels, the thinnest wall and narrowest face, cells per level after refinement and after closure) and `poor_elements`, the elements still under a scaled Jacobian of 0.1 after the rebuilds, which `warnings` tells of per body (how many, the worst and where, and what to try), as it tells of a mesh whose volume differs from the part's by more than 2 %; with several bodies, `interfaces` (each pair of touching faces: merged where their element faces match node for node, else apart or not conforming, as mesh.hex.generate reports them) and `warnings` (per pair of bodies whose touching faces do not match, so the mesh is cracked there: each body's grid is its own)"#,
    form: Some(super::forms::HEX_OCTREE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_octree,
};

/// Smallest element size, relative to the bounding-box diagonal (the grid's cell count grows
/// with the cube of its inverse).
const MIN_RELATIVE_SIZE: f64 = 1e-3; // unit-factors: relative to the bounding-box diagonal
/// Caps on the options.
const MAX_DEPTH: u64 = 5;
const MAX_ATTEMPTS: u64 = 8;
const MAX_SWEEPS: u64 = 10_000;
const MAX_HEX_ELEMENTS: u64 = 10_000_000;
/// The session default of `max_elements` ([`crate::Limits::max_hex_elements`]).
pub(crate) const DEFAULT_MAX_ELEMENTS: usize = 2_000_000;

/// One body ready for the octree: its boundary surface, the exact faces and curves its boundary
/// vertices go onto (a design body's), and its size field.
struct Prepared {
    input: Input,
    surface: BoundarySurface,
    exact: Option<Tessellation>,
    field: RegionSize,
}

/// The options `p` gives (the session's `max_elements` by default).
fn options(s: &Session, p: &Value) -> Result<OctreeOptions> {
    let defaults = OctreeOptions::default();
    Ok(OctreeOptions {
        max_depth: u8::try_from(optional_count(p, "max_depth", u64::from(defaults.max_depth), 0..=MAX_DEPTH)?).unwrap_or(defaults.max_depth),
        max_elements: optional_count(p, "max_elements", s.limits.max_hex_elements as u64, 1..=MAX_HEX_ELEMENTS)?.min(MAX_ELEMENTS),
        attempts: optional_count(p, "attempts", defaults.attempts as u64, 1..=MAX_ATTEMPTS)?,
        max_sweeps: optional_count(p, "max_sweeps", defaults.max_sweeps as u64, 0..=MAX_SWEEPS)?,
        ..defaults
    })
}

/// The bodies `p` names, each [`Prepared`] at the size `p` gives (the global size, else
/// [`DEFAULT_RELATIVE_SIZE`] of its diagonal; its body control's in place of either).
fn prepare(s: &Session, p: &Value) -> Result<Vec<Prepared>> {
    let size = number(p, "size")?;
    let sizing = super::sizes::sizing(s)?;
    let mut out = Vec::new();
    for b in inputs(s, p)? {
        if !(b.diagonal > 0.0 && b.diagonal.is_finite()) {
            return Err(EngineError::Params(format!("body `{}` has no extent", b.name)));
        }
        let h = sizing.body_size(&b.name, size.unwrap_or(DEFAULT_RELATIVE_SIZE * b.diagonal));
        if h < MIN_RELATIVE_SIZE * b.diagonal {
            return Err(crate::units::below_diagonal("size", MIN_RELATIVE_SIZE, b.diagonal, &format!("body `{}`'s", b.name)));
        }
        let surface_options = super::mesh::surface_options(p, &b.mesh)?;
        // A design body's faces with exact surfaces are smooth inside: a fold of their
        // tessellation is no crease to refine to.
        let shape = s.design.as_ref().and_then(|d| d.body(&b.name));
        let analytic = shape.map(super::mesh::analytic_surfaces).unwrap_or_default();
        let surface = BoundarySurface::new(&b.mesh.positions, &b.mesh.triangles, &b.mesh.tri_face, &surface_options)
            .map_err(|e| EngineError::context(format!("body `{}`", b.name), super::hex::surface_body(&b, e, false)))?
            .smooth_inside(&super::mesh::smooth_faces(&analytic));
        // A design body's boundary vertices go onto its exact faces and curves.
        let exact = shape.map(|shape| Tessellation::new(&surface, analytic.clone()).with_pieces(&surface, super::mesh::pieces(shape, &b.pieces)));
        let field = sizing.field(&b.name, h)?;
        out.push(Prepared { input: b, surface, exact, field });
    }
    Ok(out)
}

/// The planned grid of each body and the elements it holds ([`octree_estimate`]), in the order
/// of `bodies`.
fn estimates(bodies: &[Prepared], options: &OctreeOptions) -> Result<Vec<OctreeEstimate>> {
    bodies
        .iter()
        .map(|b| octree_estimate(&b.surface, b.exact.as_ref(), &b.field, options).map_err(|e| EngineError::of_body(&b.input.name, e)))
        .collect()
}

/// About how many elements the octree mesh of `params` (typed in the session's input units)
/// will have, per body and in all, against its `max_elements`: the planned grids, worked out on a
/// copy of the model in the geometry's frame without meshing; nothing is journalled, undone or
/// reported, for a form's live display. A plan past the limits is the error meshing gives.
pub fn estimate(s: &Session, params: &Value) -> Result<Value> {
    let framed = crate::units::geometry_session(s)?;
    let params = crate::units::geometry_params(s, HEX_OCTREE.id, params)?;
    let p = &super::sizes::sized(&framed, &params);
    let options = options(&framed, p)?;
    let bodies = prepare(&framed, p)?;
    let found = estimates(&bodies, &options)?;
    let mut reply = json!({
        "elements": found.iter().map(|e| e.elements).sum::<usize>(),
        "max_elements": options.max_elements,
        "bodies": bodies.iter().zip(&found).map(|(b, e)| json!({"body": b.input.name, "elements": e.elements, "grid": grid(e)})).collect::<Vec<_>>(),
    });
    crate::units::convert_reply(HEX_OCTREE.id, &mut reply, crate::units::geometry(), s.units())?;
    Ok(reply)
}

/// An estimate's grid, as the reply's `grid` names it.
fn grid(e: &OctreeEstimate) -> Value {
    json!({"cells": e.grid_cells, "root_size": e.root_size, "levels": e.levels, "thinnest_wall": finite(e.thinnest_wall), "narrowest_patch": finite(e.narrowest_patch)})
}

fn hex_octree(s: &mut Session, p: &Value) -> Result<Value> {
    let p = &super::sizes::sized(s, p);
    let options = options(s, p)?;
    let bodies = prepare(s, p)?;
    // Refused before anything is meshed when the planned grids hold more than `max_elements`.
    let found = estimates(&bodies, &options)?;
    let total: usize = found.iter().map(|e| e.elements).sum();
    if total > options.max_elements {
        let each: Vec<String> = bodies.iter().zip(&found).map(|(b, e)| format!("`{}` {}", b.input.name, e.elements)).collect();
        return Err(EngineError::Params(format!(
            "the octree mesh would have about {total} elements ({}), more than `max_elements` ({}): give a larger size, or raise `max_elements`",
            each.join(", "),
            options.max_elements
        )));
    }
    let mut meshes: Vec<(Input, OctreeHexMesh)> = Vec::with_capacity(bodies.len());
    let mut total = 0usize;
    for b in bodies {
        let left = OctreeOptions { max_elements: options.max_elements.saturating_sub(total).max(1), ..options.clone() };
        let mesh = octree_hex_mesh_exact(&b.surface, b.exact.as_ref(), &b.field, &left).map_err(|e| EngineError::of_body(&b.input.name, e))?;
        total += mesh.hexes.len();
        meshes.push((b.input, mesh));
    }
    // Replace the bodies' meshes (replace.rs); other bodies and the definitions stay.
    let mut model = s.model.clone();
    let cleared = super::replace::clear(&mut model, meshes.iter().map(|(b, _)| b.name.as_str()));
    let mut report = Vec::with_capacity(meshes.len());
    let mut warnings: Vec<String> = Vec::new();
    for (b, m) in &meshes {
        let (first_node, first_element) = super::fresh_labels(&model, m.nodes.len(), m.hexes.len())?;
        for (i, xyz) in m.nodes.iter().enumerate() {
            model.set_node(first_node + i as u32, *xyz)?;
        }
        let body_tag = model.geometry_tag(&GeometryRef::body(b.name.as_str())?)?;
        for (i, hx) in m.hexes.iter().enumerate() {
            let l = first_element + i as u32;
            model.set_element(l, ElementKind::Hex8, hx.iter().map(|&i| first_node + i).collect())?;
            model.tag_element(l, body_tag)?;
        }
        tag_faces(&mut model, std::slice::from_ref(b), |_| 0, &m.boundary, first_element)?;
        let r = &m.report;
        report.push(json!({
            "body": b.name,
            "kind": "hex8",
            "elements": m.hexes.len(),
            "nodes": m.nodes.len(),
            "boundary_faces": m.boundary.len(),
            "quality": {"min_scaled_jacobian": r.min_scaled_jacobian, "mean_scaled_jacobian": r.mean_scaled_jacobian},
            "volume": r.volume,
            "surface_volume": r.surface_volume,
            "grid": {"cells": r.grid_cells, "root_size": r.root_size, "levels": r.levels, "thinnest_wall": finite(r.thinnest_wall), "narrowest_patch": finite(r.narrowest_patch), "refined_per_level": r.refined_cells, "closed_per_level": r.closed_cells, "core_elements": r.core_elements, "layer_elements": r.layer_elements, "frame": r.frame},
            "features": {"corners": r.corners, "curves": r.curves, "patches": r.patches},
            "attempts": r.attempts,
            "retries": r.retries.iter().map(|m| crate::units::mesh_text(s, m)).collect::<Vec<_>>(),
            "sweeps": r.sweeps,
            "poor_elements": r.poor_elements,
        }));
        if let Some(poor) = &r.poor {
            warnings.push(format!("body `{}`: {}", b.name, crate::units::mesh_text(s, poor)));
        }
        // A mesh whose volume is off the part's: its boundary stands off the part's surface,
        // where a rebuild moved it (#1488), and every result on it is for another shape.
        // A design body is measured itself: coarse facets hold less than it does, while the mesh's
        // nodes lie on its exact faces.
        let part = s.design.as_ref().and_then(|d| d.body(&b.name)).map(|shape| shape.measure()).transpose()?.map_or(r.surface_volume, |m| m.volume);
        let off = (r.volume - part) / part;
        if off.is_finite() && off.abs() > OFF_PART {
            warnings.push(format!(
                "body `{}`: the mesh's volume is {:.1} % {} than the part's: its boundary stands off the part's surface (#1488); mesh at a smaller size, or with Tet or Structured Hex, and compare",
                b.name,
                100.0 * off.abs(),
                if off > 0.0 { "more" } else { "less" }
            ));
        }
    }
    // Each body has its own grid, so touching bodies rarely meet node for node: they are joined
    // where they do, and the rest is listed and warned of, as the structured hex mesher does.
    let mut reply = json!({"bodies": report});
    if meshes.len() > 1 {
        let names: Vec<String> = meshes.iter().map(|(b, _)| b.name.clone()).collect();
        let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
        // Pair by pair, at the smaller body's own scale, as each body was meshed at its own: a
        // distant or much larger third body widens neither the contact search nor the merge radius
        // of two small touching ones.
        let mut boxes = Vec::with_capacity(names.len());
        for n in &names {
            let shape = design.body(n).ok_or_else(|| EngineError::Params(format!("no body `{n}`")))?;
            let m = shape.measure()?;
            boxes.push((m.bbox_min, m.bbox_max, super::sizes::joint_diagonal([shape])?));
        }
        let mut interfaces = Vec::new();
        for i in 0..names.len() {
            for j in i + 1..names.len() {
                let (Some(a), Some(b), Some(na), Some(nb)) = (boxes.get(i), boxes.get(j), names.get(i), names.get(j)) else { continue };
                let diagonal = a.2.min(b.2);
                // Left out only where the contact search would find nothing either.
                let chordal = super::hex::joint_chordal(p, diagonal)?;
                let reach = fieldcraft_fcm_step::bond_tolerance(chordal, chordal);
                if (0..3).any(|k| a.0[k] > b.1[k] + reach || b.0[k] > a.1[k] + reach) {
                    continue;
                }
                let (found, said) = super::hex::join_bodies(s, &mut model, p, &[na.clone(), nb.clone()], diagonal)?;
                interfaces.extend(found);
                warnings.extend(said);
            }
        }
        reply["interfaces"] = json!(interfaces);
    }
    reply["warnings"] = json!(warnings);
    reply["nodes"] = json!(model.nodes().len());
    reply["elements"] = json!(model.elements().len());
    s.model = model;
    Ok(cleared.report(s, reply))
}

/// The share a mesh's volume may differ from the part's before it is said: a coarse mesh of a curved
/// part cuts its chords by about a percent (a random study of 100 parts: 0.03 to 1.7 %).
const OFF_PART: f64 = 0.02;

/// A measure that may be infinite (no wall, no bounded face) as JSON: `null` when it is.
fn finite(x: f64) -> Value {
    if x.is_finite() { json!(x) } else { Value::Null }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use fieldcraft_geometry::open_design;
    use fieldcraft_geometry::sample::{Plate, plate_design};
    use serde_json::json;

    use crate::Session;

    fn opened() -> Session {
        let plate = Plate::default();
        Session { design: Some(Arc::new(open_design(&plate_design(&plate).unwrap()).unwrap())), ..Session::default() }
    }

    fn bracket() -> Session {
        let bytes = include_bytes!("../../../../docs/recipes/meshing/p9-bracket-complex.sc");
        Session { design: Some(Arc::new(open_design(bytes).unwrap())), ..Session::default() }
    }

    /// The complex bracket meshes at the default size, every element proven valid (its gusset's slope ends on the plate and the wall beside a free side).
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn the_complex_bracket_meshes_at_the_default_size() {
        let mut s = bracket();
        let r = s.execute("mesh.hex.octree", &json!({"body": "Bracket"})).unwrap();
        let n = r["bodies"][0]["elements"].as_u64().unwrap();
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(q["valid"].as_u64(), Some(n), "{q}");
        // The measured 0.08277 truncated: the mesher is deterministic, so less is a change. It is
        // under RETRY_BELOW (0.1), not yet met at the window's concave corners (the padding there,
        // open).
        assert!(r["bodies"][0]["quality"]["min_scaled_jacobian"].as_f64().unwrap() >= 0.082, "{r}");
        // Elements under 0.1 are told of, by body.
        assert!(r["bodies"][0]["poor_elements"].as_u64().unwrap() > 0, "{r}");
        assert!(r["warnings"][0].as_str().is_some_and(|w| w.starts_with("body `Bracket`: ") && w.contains("scaled Jacobian under 0.1")), "{r}");
    }

    #[test]
    fn plate_with_a_hole_meshes_all_hex_and_face_sets_resolve() {
        let mut s = opened();
        let r = s.execute("mesh.hex.octree", &json!({"body": "Body1", "size": 5.0, "max_depth": 2})).unwrap();
        let body = &r["bodies"][0];
        let n = body["elements"].as_u64().unwrap() as usize;
        assert!(n > 50, "{r}");
        assert!(body["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.0, "{r}");
        // Poor elements and the warning go together.
        let poor = body["poor_elements"].as_u64().unwrap();
        assert_eq!(r["warnings"].as_array().map(Vec::len), Some(usize::from(poor > 0)), "{r}");
        assert_eq!(poor > 0, body["quality"]["min_scaled_jacobian"].as_f64().unwrap() < 0.1, "{r}");
        assert_eq!(s.model.element_counts(), vec![(fieldcraft_model::ElementKind::Hex8, n)]);
        let (v, sv) = (body["volume"].as_f64().unwrap(), body["surface_volume"].as_f64().unwrap());
        assert!((v - sv).abs() < 0.02 * sv, "{r}");
        // The certified quality report agrees.
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(q["valid"].as_u64().unwrap() as usize, n);
        // Every boundary face is tagged: the skin of the body set; each named face resolves.
        s.execute("model.set.create", &json!({"name": "skin", "geometry": [{"body": "Body1"}]})).unwrap();
        let skin = s.execute("model.set.resolve", &json!({"name": "skin"})).unwrap();
        assert_eq!(skin["faces"]["count"], body["boundary_faces"], "{skin}");
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        for f in bodies[0]["faces"].as_array().unwrap() {
            let name = f["name"].as_str().unwrap();
            s.execute("model.set.create", &json!({"name": "f", "geometry": [{"body": "Body1", "face": name}]})).unwrap();
            let set = s.execute("model.set.resolve", &json!({"name": "f"})).unwrap();
            assert!(set["faces"]["count"].as_u64().unwrap() > 0, "face {name}: {set}");
            s.execute("model.set.delete", &json!({"name": "f"})).unwrap();
        }
    }

    /// The estimate is worked out without meshing or a step, and a run whose planned grid holds
    /// more elements than `max_elements` is refused up front, naming the estimate.
    #[test]
    fn the_element_estimate_refuses_a_mesh_past_the_cap() {
        let mut s = opened();
        let params = json!({"body": "Body1", "size": 5.0, "max_depth": 2});
        let before = (s.revision(), s.journal.len());
        let e = super::estimate(&s, &params).unwrap();
        assert_eq!((s.revision(), s.journal.len()), before, "the estimate leaves no step");
        let n = e["elements"].as_u64().unwrap();
        assert!(n > 0 && e["bodies"][0]["elements"] == n, "{e}");
        let r = s.execute("mesh.hex.octree", &params).unwrap();
        let meshed = r["bodies"][0]["elements"].as_u64().unwrap();
        assert!(meshed > 0, "{r}");
        let model = s.model.clone();
        // Below the estimate: refused before meshing (by the estimate, or by the plan itself when
        // its grid cells alone pass the cap).
        let cells = e["bodies"][0]["grid"]["cells"].as_u64().unwrap();
        let capped = json!({"body": "Body1", "size": 5.0, "max_depth": 2, "max_elements": n - 1});
        let refused = s.execute("mesh.hex.octree", &capped).unwrap_err().to_string();
        // The estimate names the parameter; the plan says how many cells are allowed.
        let (estimate, plan) = ("`max_elements`".to_string(), format!("{} cells are allowed", n - 1));
        assert!(refused.contains(&estimate) || refused.contains(&plan), "{refused}: neither {estimate:?} nor {plan:?} (estimate {e})");
        if cells < n {
            assert!(
                refused.contains(&format!("about {n} elements")),
                "{refused}: the estimate's {cells} grid cells are under its {n} elements ({e})"
            );
        }
        assert_eq!(s.model, model);
    }

    fn hollow_box() -> Session {
        let bytes = include_bytes!("../../../geometry/tests/designs/solidcraft-0.57.0/hollow-box.solidcraft");
        Session { design: Some(Arc::new(open_design(bytes).unwrap())), ..Session::default() }
    }

    /// The hollow box's 2 mm walls at the default size (about 2.2 mm, two levels to cells of
    /// 0.24 mm) plan the shrunk root whose one level reaches the walls' 2/3 mm exactly.
    #[test]
    fn the_hollow_box_plans_cells_no_smaller_than_its_walls_need() {
        let s = hollow_box();
        let e = super::estimate(&s, &json!({"body": "Case"})).unwrap();
        let g = &e["bodies"][0]["grid"];
        let (root, levels, wall) = (g["root_size"].as_f64().unwrap(), g["levels"].as_i64().unwrap(), g["thinnest_wall"].as_f64().unwrap());
        let finest = root / 3f64.powi(levels as i32);
        assert!((finest - wall / 3.0).abs() < 1e-6 * wall, "{e}");
    }

    /// The hollow box meshes valid on the planned root.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn the_hollow_box_meshes_valid() {
        let mut s = hollow_box();
        let r = s.execute("mesh.hex.octree", &json!({"body": "Case"})).unwrap();
        assert!(r["bodies"][0]["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.0, "{r}");
    }

    #[test]
    fn hostile_params_are_errors_and_change_nothing() {
        let mut s = opened();
        let before = s.model.clone();
        for p in [
            json!({"body": "Body1", "size": 0}),
            json!({"body": "Body1", "size": -1}),
            json!({"body": "Body1", "size": 1e-300}),
            json!({"body": "Body1", "size": "big"}),
            json!({"body": "Body1", "tolerance": 1e-300}),
            json!({"body": "Body1", "tolerance": -1}),
            json!({"body": "Body1", "max_depth": 9}),
            json!({"body": "Body1", "max_depth": -1}),
            json!({"body": "Body1", "max_elements": 0}),
            json!({"body": "Body1", "max_elements": 1e300}),
            json!({"body": "Body1", "attempts": 0}),
            json!({"body": "Body1", "attempts": 100}),
            json!({"body": "Body1", "max_sweeps": "many"}),
            json!({"body": "Body1", "size": 5.0, "max_depth": 2, "max_elements": 10}),
            json!({"body": "Nope"}),
            json!({"body": 7}),
            json!({"surface": 0}),
            json!({"surface": -1}),
            json!({"body": "Body1", "surface": 0}),
        ] {
            let r = s.execute("mesh.hex.octree", &p);
            assert!(r.is_err(), "{p}: {r:?}");
            assert_eq!(s.model, before, "{p}");
        }
        assert!(Session::default().execute("mesh.hex.octree", &json!({})).is_err());
    }

    /// Two touching bodies, each on its own octree grid, are cracked where they touch: the reply
    /// lists their interface and warns of it, as the structured hex mesher's does.
    #[test]
    fn touching_bodies_are_warned_of_where_they_do_not_match() {
        let (_d, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "solid.box", "params": {"body_name": "Base", "corner": [0, 0, 0], "length": 40, "width": 20, "height": 6}},
            {"command": "solid.box", "params": {"body_name": "Web", "corner": [17, 0, 6], "length": 6, "width": 20, "height": 20}}
        ]));
        let r = s.execute("mesh.hex.octree", &json!({"size": 4})).unwrap();
        let warnings = r["warnings"].as_array().unwrap();
        assert_eq!(warnings.len(), 1, "{r}");
        assert!(warnings[0].as_str().unwrap().contains("between `Base` and `Web` do not match node for node"), "{r}");
        assert_eq!(r["interfaces"][0]["joined"], "not conforming", "{r}");
        let d = s.execute("mesh.check.duplicates", &json!({})).unwrap();
        assert!(d["counts"]["cracks"].as_u64().unwrap() > 0, "{d}");
        // One body has nothing to join.
        let one = s.execute("mesh.hex.octree", &json!({"body": "Base", "size": 4})).unwrap();
        assert_eq!(one["warnings"], json!([]), "{one}");
    }

    /// Two cubes 0.2 apart are not joined and not warned of, with or without a third cube far
    /// away: each pair is searched at its own bodies' scale, not the whole selection's.
    #[test]
    fn a_distant_body_does_not_join_two_apart() {
        let cube = |name: &str, x: f64| json!({"command": "solid.box", "params": {"body_name": name, "corner": [x, 0, 0], "length": 10, "width": 10, "height": 10}});
        let apart = |far: bool| {
            let mut script = vec![cube("A", 0.0), cube("B", 10.2)];
            if far {
                script.push(cube("C", 10000.0));
            }
            let (_d, mut s) = super::super::datum::tests::scripted(json!(script));
            let r = s.execute("mesh.hex.octree", &json!({"size": 2.5})).unwrap();
            let joins = r["warnings"].as_array().into_iter().flatten().filter(|w| w.as_str().is_some_and(|t| t.contains("node for node"))).count();
            (r["interfaces"].as_array().map_or(0, Vec::len), joins)
        };
        assert_eq!(apart(false), (0, 0));
        assert_eq!(apart(true), (0, 0));
    }

    /// Bodies a hair apart count as touching as far as the contact search reaches: twice the chordal
    /// tolerance, by default or as given.
    #[test]
    fn the_gap_that_counts_as_touching_follows_the_tolerance() {
        let found = |gap: f64, tolerance: Option<f64>| {
            let cube = |name: &str, x: f64| json!({"command": "solid.box", "params": {"body_name": name, "corner": [x, 0, 0], "length": 10, "width": 10, "height": 10}});
            let (_d, mut s) = super::super::datum::tests::scripted(json!([cube("A", 0.0), cube("B", 10.0 + gap)]));
            let params = tolerance.map_or(json!({"size": 2.5}), |t| json!({"size": 2.5, "tolerance": t}));
            let r = s.execute("mesh.hex.octree", &params).unwrap();
            r["interfaces"].as_array().map_or(0, Vec::len)
        };
        assert_eq!(found(0.019, None), 1);
        assert_eq!(found(0.05, None), 0);
        assert_eq!(found(0.019, Some(0.005)), 0);
    }

    /// A box with rounded upright edges meshed at 10.71 mm comes out 3.8 % larger than the part
    /// (boundary nodes up to 4 mm outside it): said; at 6 mm it is within 0.2 % and nothing is said
    /// (#1488, found by the random meshing study).
    #[test]
    fn a_mesh_off_the_part_s_volume_is_said() {
        let rounded = json!([
            {"command": "solid.box", "params": {"body_name": "P", "corner": [0, 0, 0], "length": 70, "width": 37, "height": 30.5}},
            {"command": "solid.fillet", "params": {"edges": [[0, 0, 15.25], [70, 0, 15.25], [70, 37, 15.25], [0, 37, 15.25]], "radius": 4}}
        ]);
        let said = |size: f64| {
            let (_d, mut s) = super::super::datum::tests::scripted(rounded.clone());
            let r = s.execute("mesh.hex.octree", &json!({"size": size})).unwrap();
            let b = &r["bodies"][0];
            let off = (b["volume"].as_f64().unwrap() - b["surface_volume"].as_f64().unwrap()) / b["surface_volume"].as_f64().unwrap();
            (off, r["warnings"].to_string().contains("the mesh's volume is"))
        };
        let (off, warned) = said(10.71);
        assert!(off > 0.02 && warned, "{off}");
        let (off, warned) = said(6.0);
        assert!(off.abs() < 0.02 && !warned, "{off}");
    }

    /// A ball triangulated coarsely: its facets hold several per cent less than the ball, the mesh's
    /// nodes lie on the exact sphere. That mesh is not off the part, and nothing is said.
    #[test]
    fn a_coarse_tessellation_is_not_taken_for_the_part_s_volume() {
        let ball = json!([{"command": "solid.sphere", "params": {"body_name": "P", "center": [0, 0, 0], "radius": 10}}]);
        let (_d, mut s) = super::super::datum::tests::scripted(ball);
        let r = s.execute("mesh.hex.octree", &json!({"size": 2, "tolerance": 1})).unwrap();
        let b = &r["bodies"][0];
        let (v, facets) = (b["volume"].as_f64().unwrap(), b["surface_volume"].as_f64().unwrap());
        assert!(v > 1.02 * facets, "{v} {facets}");
        assert!(!r["warnings"].to_string().contains("the mesh's volume is"), "{v} {facets} {}", r["warnings"]);
    }
}
