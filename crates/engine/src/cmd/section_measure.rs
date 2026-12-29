//! `view.section.measure`: the connected regions the section view (`view.section`) cuts, with
//! their areas, perimeters, centroids and contours ([`fieldcraft_render::outline`]).
//!
//! It measures the undeformed mesh, or the open design's bodies tessellated within a tolerance.
//! What it finds is a reading: it makes no geometry, and nothing can be applied to it.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_io::ItemKind;
use fieldcraft_render::Vec3;
use fieldcraft_render::outline::{Curve, Cut, Loop, Outline, Region, TooManyLoops, Triangle, mesh_skin, outline, skin};
use fieldcraft_render::section::Plane;
use serde::Deserialize;
use serde_json::{Value, json};

use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most contour points a reply holds.
const MAX_POINTS: usize = 100_000;

/// The finest tessellation of a body, over its size: finer than any contour is read, and a bound
/// on the triangles asked of it.
const FINEST: f64 = 1e-6; // unit-factors: a ratio of two lengths

pub const MEASURE: CommandSpec = CommandSpec {
    id: "view.section.measure",
    label: "Measure Section",
    params: concat!(
        r#"{"of"?: "mesh" | "geometry" (default the mesh, or the design's bodies when there is none), "bodies"?: ["Body1"], "#,
        r#""at"?: [x, y, z], "tolerance"?: 0.01, "contours"?: false}"#,
        " — measures what the section view (view.section) cuts, one entry of `regions` for each connected piece of material, the",
        " largest first: its `area` without the holes, its `perimeter` with them, its `centroid`, and the lengths of its `outer` loop",
        " and `holes`. `at` gives only the region at that point (taken onto the plane), `bodies` only those bodies, and `contours`",
        " each loop's points in order, material on the left seen from the side taken away. Edges between elements are never in a",
        " loop. A cut shell, or a surface that is not closed, is in `open` with a length and no area. Hidden bodies are left out.",
        " `mesh` is the undeformed mesh, by its nodes; `geometry` is the design's bodies as triangles within `tolerance`: a smaller",
        " one comes closer to the area of a curved body. Reads the model and changes nothing"
    ),
    form: Some(super::forms::SECTION_MEASURE),
    kind: CommandKind::Session,
    requires: &[],
    run: measure,
};

#[derive(Deserialize, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
enum Of {
    Mesh,
    Geometry,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Params {
    of: Option<Of>,
    bodies: Option<Vec<String>>,
    at: Option<[f64; 3]>,
    tolerance: Option<f64>,
    contours: Option<bool>,
}

/// An outline, and the design body it is of.
type Found = (Option<String>, Outline);

fn measure(s: &mut Session, p: &Value) -> Result<Value> {
    let p = Params::deserialize(p).map_err(|e| EngineError::Params(e.to_string()))?;
    let plane = s.section.ok_or_else(|| EngineError::Params("there is no section to measure: set one with view.section".into()))?;
    let at = p.at.map(Vec3::from);
    if at.is_some_and(|a| !a.is_finite() || [a.x, a.y, a.z].iter().any(|x| x.abs() > crate::view::MAX_SECTION)) {
        return Err(EngineError::invalid("at", format!("must be finite numbers within ±{}", crate::view::MAX_SECTION)));
    }
    if p.tolerance.is_some_and(|t| !(t > 0.0 && t.is_finite())) {
        return Err(EngineError::invalid("tolerance", "must be a length above 0"));
    }
    let bodies: Option<BTreeSet<String>> = p.bodies.filter(|b| !b.is_empty()).map(|b| b.into_iter().collect());
    let meshed = s.model.elements().values().any(|e| e.kind.dimension() >= 2);
    let of = p.of.unwrap_or(if meshed { Of::Mesh } else { Of::Geometry });
    let mut warnings: Vec<String> = Vec::new();
    let (found, name) = match of {
        Of::Mesh => (of_mesh(s, plane, bodies.as_ref(), &mut warnings)?, "mesh"),
        Of::Geometry => (of_design(s, plane, bodies.as_ref(), p.tolerance, &mut warnings)?, "geometry"),
    };
    let stray: usize = found.iter().map(|(_, o)| o.stray_holes).sum();
    if stray > 0 {
        warnings.push(format!("{stray} loop(s) run round a hole in no material and are left out: a surface is turned inside out"));
    }
    let mut regions: Vec<(Option<&str>, &Region)> = found
        .iter()
        .flat_map(|(body, o)| o.regions.iter().map(move |r| (body.as_deref(), r)))
        .filter(|(_, r)| at.is_none_or(|a| r.contains(&plane, a)))
        .collect();
    // Largest first over all the bodies, as each body's own regions are.
    regions.sort_by(|a, b| b.1.area.total_cmp(&a.1.area));
    if at.is_some() && regions.is_empty() {
        return Err(EngineError::invalid("at", "is not in the material the section cuts"));
    }
    let open: Vec<(Option<&str>, &Curve)> =
        found.iter().flat_map(|(body, o)| o.curves.iter().map(move |c| (body.as_deref(), c))).filter(|_| at.is_none()).collect();
    if !open.is_empty() {
        warnings.push(format!("{} cut(s) enclose no area (shells, or a surface that is not closed): only their lengths are given", open.len()));
    }
    let contours = p.contours.unwrap_or(false);
    let points: usize = regions.iter().flat_map(|(_, r)| std::iter::once(&r.outer).chain(&r.holes)).map(|l| l.points.len()).sum();
    if contours && points > MAX_POINTS {
        return Err(EngineError::Params(format!("the contours have {points} points, more than {MAX_POINTS}: ask for one region with `at`")));
    }
    let area: f64 = regions.iter().map(|(_, r)| r.area).sum();
    let mut reply = json!({
        "origin": xyz(plane.origin),
        "normal": xyz(plane.normal),
        "of": name,
        "area": area,
        "regions": regions.iter().map(|(body, r)| region_json(*body, r, contours)).collect::<Vec<_>>(),
    });
    if let Some(o) = reply.as_object_mut() {
        if !open.is_empty() {
            let curve = |(body, c): &(Option<&str>, &Curve)| named(*body, json!({"length": c.length, "centre": xyz(c.centre), "closed": c.closed}));
            o.insert("open".into(), open.iter().map(curve).collect());
        }
        if !warnings.is_empty() {
            o.insert("warnings".into(), json!(warnings));
        }
    }
    Ok(reply)
}

fn xyz(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// `v` with the design body it is of.
fn named(body: Option<&str>, mut v: Value) -> Value {
    if let (Some(body), Some(o)) = (body, v.as_object_mut()) {
        o.insert("body".into(), body.into());
    }
    v
}

fn region_json(body: Option<&str>, r: &Region, contours: bool) -> Value {
    let ring = |l: &Loop| {
        let mut v = json!({"area": l.area, "length": l.length});
        if let Some(o) = v.as_object_mut().filter(|_| contours) {
            o.insert("points".into(), json!(l.points.iter().map(|p| xyz(*p)).collect::<Vec<_>>()));
        }
        v
    };
    named(
        body,
        json!({
            "area": r.area,
            "perimeter": r.perimeter(),
            "centroid": xyz(r.centroid),
            "outer": ring(&r.outer),
            "holes": r.holes.iter().map(ring).collect::<Vec<_>>(),
        }),
    )
}

fn traced(cut: &Cut, tris: &[Triangle]) -> Result<Outline> {
    outline(cut, tris).map_err(|TooManyLoops| {
        EngineError::Params(format!("the section has more than {} loops: measure fewer `bodies`", fieldcraft_render::outline::MAX_LOOPS))
    })
}

/// The elements shown, of `bodies` when given.
fn of_mesh(s: &Session, plane: Plane, bodies: Option<&BTreeSet<String>>, warnings: &mut Vec<String>) -> Result<Vec<Found>> {
    let hidden = s.hidden_elements();
    let only: Option<BTreeSet<u32>> = match bodies {
        None => None,
        Some(names) => {
            let mut labels = BTreeSet::new();
            for name in names {
                let of_body = s.model.body_elements(name);
                if of_body.is_empty() {
                    return Err(EngineError::invalid("bodies", format!("names `{name}`, which has no mesh")));
                }
                labels.extend(of_body);
            }
            Some(labels)
        }
    };
    let take = |label: u32| !hidden.contains(&label) && only.as_ref().is_none_or(|o| o.contains(&label));
    // The tolerance comes from the nodes of the elements measured, not of every node in the model.
    let measured = s.model.elements().iter().filter(|(label, _)| take(**label)).flat_map(|(_, e)| e.nodes.iter());
    let cut = Cut::new(plane, measured.filter_map(|n| s.model.node(*n)).map(|n| n.xyz.into()));
    let found = mesh_skin(&s.model, &|n| s.model.node(n).map(|n| n.xyz.into()), &take, &cut);
    if found.flattened {
        warnings.push("quadratic elements are cut as flat triangles through their nodes".into());
    }
    let mut o = traced(&cut, &found.solids)?;
    o.curves.extend(skin(&cut, &found.shells));
    Ok(vec![(None, o)])
}

/// The design's bodies shown, or `bodies`, each on its own.
fn of_design(s: &Session, plane: Plane, bodies: Option<&BTreeSet<String>>, tolerance: Option<f64>, warnings: &mut Vec<String>) -> Result<Vec<Found>> {
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("there is no mesh and no open design to measure".into()))?;
    if let Some(name) = bodies.into_iter().flatten().find(|n| design.body(n).is_none()) {
        return Err(EngineError::invalid("bodies", format!("names `{name}`, which the design does not have")));
    }
    let mut out = Vec::new();
    let mut curved = false;
    for body in design.bodies.iter().filter(|b| s.shows(ItemKind::Body, &b.name) && bodies.is_none_or(|names| names.contains(&b.name))) {
        let size = body.size()?;
        let within = tolerance.map_or(size * fieldcraft_geometry::EDGE_TOLERANCE, crate::units::to_geometry_length);
        if tolerance.is_some() && within < size * FINEST {
            return Err(EngineError::invalid("tolerance", "is finer than the body can be measured to: give a larger one"));
        }
        let mut mesh = body.tessellate(within.max(size * FINEST))?;
        // Copies of one point become one: the loops are followed by the points' numbers.
        crate::view::weld_points(&mut mesh.positions, mesh.weld_distance);
        let mut numbers: BTreeMap<[u64; 3], u32> = BTreeMap::new();
        let mut points: Vec<(u32, Vec3)> = Vec::with_capacity(mesh.positions.len());
        for (i, p) in (0u32..).zip(&mesh.positions) {
            // Adding 0 makes −0 and 0 the same bits.
            let n = *numbers.entry(p.map(|x| (x + 0.0).to_bits())).or_insert(i);
            points.push((n, crate::units::geometry_point(*p).into()));
        }
        let cut = Cut::new(plane, points.iter().map(|p| p.1));
        let mut tris: Vec<Triangle> = Vec::new();
        for t in &mesh.triangles {
            let [Some(a), Some(b), Some(c)] = t.map(|i| points.get(i as usize).copied()) else { continue };
            if cut.crosses([a, b, c].iter().map(|p| p.1)) {
                tris.push([a, b, c]);
            }
        }
        if tris.is_empty() {
            continue;
        }
        curved |= body.face_surfaces()?.iter().any(|f| !matches!(f, Some(fieldcraft_geometry::FaceSurface::Plane { .. })));
        // A surface body (a midsurface, `<body>/<name>`) bounds no material: its cut is only lengths,
        // as the mesh's shells are, never a filled region.
        let surface = s.model.midsurfaces().iter().any(|m| body.name == format!("{}/{}", m.body, m.name));
        let outline = if surface {
            let mut o = traced(&cut, &[])?;
            o.curves.extend(skin(&cut, &tris));
            o
        } else {
            traced(&cut, &tris)?
        };
        out.push((Some(body.name.clone()), outline));
    }
    if curved {
        warnings.push("curved faces are cut as flat triangles: a smaller `tolerance` comes closer".into());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 12 × 8 × 4 mm block of 6 × 4 × 2 Hex8 elements (2 mm cubes).
    fn block() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let corners = [[0, 0, 0], [12, 0, 0], [12, 8, 0], [0, 8, 0], [0, 0, 4], [12, 0, 4], [12, 8, 4], [0, 8, 4]];
        s.execute("mesh.block", &json!({"body": "Block", "kind": "hex8", "corners": corners, "divisions": [6, 4, 2]})).unwrap();
        s
    }

    fn close(v: &Value, want: f64) {
        assert!((v.as_f64().unwrap() - want).abs() < 1e-9 * want.abs().max(1.0), "{v} is not {want}");
    }

    /// #1965's block cut at X = 5 mm: 32 mm², 24 mm round and the centroid at (5, 4, 2) mm, in
    /// the display units, with no edge between elements in the loop.
    #[test]
    fn a_block_section_measures_as_its_rectangle() {
        let mut s = block();
        let e = s.execute("view.section.measure", &json!({})).unwrap_err().to_string();
        assert!(e.contains("view.section"), "{e}");
        s.execute("view.section", &json!({"plane": "x", "at": 5})).unwrap();
        let before = (s.journal.len(), s.revision());
        let r = s.execute("view.section.measure", &json!({"contours": true})).unwrap();
        assert_eq!((s.journal.len(), s.revision()), before, "a reading is no edit");
        assert_eq!(r["of"], "mesh");
        assert_eq!(r["regions"].as_array().unwrap().len(), 1, "{r}");
        assert!(r.get("open").is_none() && r.get("warnings").is_none(), "{r}");
        let region = &r["regions"][0];
        close(&r["area"], 32.0);
        close(&region["area"], 32.0);
        close(&region["perimeter"], 24.0);
        for (k, want) in [5.0, 4.0, 2.0].into_iter().enumerate() {
            close(&region["centroid"][k], want);
        }
        let points: Vec<[f64; 3]> = serde_json::from_value(region["outer"]["points"].clone()).unwrap();
        let on = |x: f64, y: f64| (x - y).abs() < 1e-9;
        assert!(points.iter().all(|p| on(p[0], 5.0) && (on(p[1], 0.0) || on(p[1], 8.0) || on(p[2], 0.0) || on(p[2], 4.0))), "{points:?}");
        // On a layer of nodes and the other way round, the same.
        for params in [json!({"plane": "x", "at": 4}), json!({"plane": "x", "at": 4, "flip": true}), json!({"plane": "x", "at": 7.3, "flip": true})] {
            s.execute("view.section", &params).unwrap();
            let r = s.execute("view.section.measure", &json!({})).unwrap();
            close(&r["area"], 32.0);
            close(&r["regions"][0]["perimeter"], 24.0);
        }
    }

    /// The block with a 2 × 2 mm hole along X through its middle: 28 mm² and 32 mm. Two halves
    /// left by a slot are two regions, told apart by a point.
    #[test]
    fn holes_and_separate_regions_are_told_apart() {
        let centre = |s: &Session, e: u32| {
            let nodes = &s.model.elements()[&e].nodes;
            let sum = nodes.iter().fold([0.0; 3], |c, n| {
                let p = s.model.node(*n).unwrap().xyz;
                [c[0] + p[0], c[1] + p[1], c[2] + p[2]]
            });
            sum.map(|x| x * 1e3 / nodes.len() as f64)
        };
        // Cells of 1 mm across the section: the middle four are the hole.
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let corners = [[0, 0, 0], [12, 0, 0], [12, 8, 0], [0, 8, 0], [0, 0, 4], [12, 0, 4], [12, 8, 4], [0, 8, 4]];
        s.execute("mesh.block", &json!({"body": "Block", "kind": "hex8", "corners": corners, "divisions": [3, 8, 4]})).unwrap();
        let within = |s: &Session, z: f64| -> Vec<u32> {
            s.model.elements().keys().copied().filter(|&e| (centre(s, e)[1] - 4.0).abs() < 1.0 && (centre(s, e)[2] - 2.0).abs() < z).collect()
        };
        let hole = within(&s, 1.0);
        assert_eq!(hole.len(), 12);
        for label in hole {
            s.execute("mesh.element.remove", &json!({"label": label})).unwrap();
        }
        s.execute("view.section", &json!({"plane": "x", "at": 5})).unwrap();
        let r = s.execute("view.section.measure", &json!({})).unwrap();
        let region = &r["regions"][0];
        close(&region["area"], 28.0);
        close(&region["perimeter"], 32.0);
        assert_eq!(region["holes"].as_array().unwrap().len(), 1, "{r}");
        close(&region["holes"][0]["area"], 4.0);
        close(&region["centroid"][1], 4.0);
        assert!(s.execute("view.section.measure", &json!({"at": [5, 4, 2]})).is_err(), "in the hole");

        let slot = within(&s, 2.0);
        for label in slot {
            s.execute("mesh.element.remove", &json!({"label": label})).unwrap();
        }
        let r = s.execute("view.section.measure", &json!({})).unwrap();
        assert_eq!(r["regions"].as_array().unwrap().len(), 2, "{r}");
        close(&r["area"], 24.0);
        let one = s.execute("view.section.measure", &json!({"at": [0, 7, 1]})).unwrap();
        assert_eq!(one["regions"].as_array().unwrap().len(), 1);
        close(&one["area"], 12.0);
        close(&one["regions"][0]["centroid"][1], 6.5);
    }

    /// The sample plate (40 × 30 × 10 mm with a Ø10 hole through it along Z): the area across the
    /// hole comes to 40 × 30 − 25π as the tolerance falls.
    #[test]
    fn a_design_section_converges_with_the_tolerance() {
        let (mut s, dir) = super::super::datum::tests::plate();
        s.execute("view.section", &json!({"plane": "z", "at": "5 mm"})).unwrap();
        let exact = 1200.0 - 25.0 * std::f64::consts::PI;
        let mut errors = Vec::new();
        for tolerance in ["0.5 mm", "0.005 mm"] {
            let r = s.execute("view.section.measure", &json!({"tolerance": tolerance})).unwrap();
            assert_eq!(r["of"], "geometry");
            let region = &r["regions"][0];
            assert_eq!(region["holes"].as_array().unwrap().len(), 1, "{r}");
            assert!(region["body"].is_string() && r["warnings"][0].as_str().unwrap().contains("tolerance"), "{r}");
            errors.push((region["area"].as_f64().unwrap() - exact).abs());
        }
        // Facets within t of the circle are off by less than its circumference times t.
        assert!(errors[1] < errors[0] && errors[1] < 10.0 * std::f64::consts::PI * 0.005, "{errors:?}");
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn a_cut_shell_has_a_length_and_no_area() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (label, p) in [(1, [0, 0, 0]), (2, [4, 0, 0]), (3, [4, 3, 0]), (4, [0, 3, 0])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": p})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]})).unwrap();
        s.execute("view.section", &json!({"plane": "x", "at": 1})).unwrap();
        let r = s.execute("view.section.measure", &json!({})).unwrap();
        assert_eq!(r["regions"], json!([]));
        close(&r["area"], 0.0);
        close(&r["open"][0]["length"], 3.0);
        assert_eq!(r["open"][0]["closed"], false);
        assert!(r["warnings"][0].as_str().unwrap().contains("no area"), "{r}");
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = block();
        s.execute("view.section", &json!({"plane": "x", "at": 5})).unwrap();
        for bad in [
            json!({"of": "steam"}),
            json!({"of": "geometry"}),
            json!({"bodies": ["Nope"]}),
            json!({"at": [1e300, 0, 0]}),
            json!({"at": [5, 40, 0]}),
            json!({"at": [0, 0]}),
            json!({"tolerance": 0}),
            json!({"tolerance": -1}),
            json!({"contours": "yes"}),
            json!({"bogus": 1}),
        ] {
            assert!(s.execute("view.section.measure", &bad).is_err(), "{bad}");
        }
        // A hidden body is not measured.
        close(&s.execute("view.section.measure", &json!({"bodies": ["Block"]})).unwrap()["area"], 32.0);
        s.view.hidden.insert(fieldcraft_io::Item { kind: ItemKind::Body, name: "Block".into() });
        assert_eq!(s.execute("view.section.measure", &json!({})).unwrap()["regions"], json!([]));
    }
}
