//! `geometry.remap`: the analysis setup of one design carried to a similar one by a face map the
//! user reviews.
//!
//! Definitions name the design's entities by persistent name, and another design (a later export,
//! a sibling part, a re-imported STEP file) names the same places otherwise, or gives an old name
//! to another place. Opening it keeps the definitions and finds again only what the mesh proves
//! ([`super::names`]); the rest is a decision. This command takes that decision as an explicit
//! map, source entity to target entities, and shows what it would do before it does it. Nothing
//! is matched by likeness: an entity left out of the map keeps its name, reported as `missing`
//! when the design has no such name and as `found` when it has one, which is then the same by
//! name only.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::Design;
use fieldcraft_model::geometry::{Entity, GeometryRef};
use fieldcraft_model::{EntityMap, Model};
use serde::Deserialize;
use serde_json::{Value, json};

use super::names::{Resolver, bodies_for};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most rows of a map, as a form's rows.
const MAX_ROWS: usize = 1000;
/// Most entities one entity maps to.
pub(super) const MAX_TARGETS: usize = 100;
/// Most targets the reply gives a point for: each one tessellates its body.
const MAX_POINTS: usize = 50;

pub const REMAP: CommandSpec = CommandSpec {
    id: "geometry.remap",
    label: "Transfer Setup",
    params: r#"{"map": [{"from": {"body": "Body1", "face": "F2:side"}, "to": [{"body": "Body1", "face": "F7:a"}, {"body": "Body1", "face": "F7:b"}]}] (default: empty, which lists what there is to map), "apply": false, "partial": false} — carries the analysis setup to a similar design by an explicit map from the entities the model names to those of the open design: open the other design first (geometry.open, "model": "keep"), look at the reply without `apply`, then send the map with "apply": true. Without `apply` nothing changes. All rows act at once, so two names can swap and a setup can move to another body. An entity may become several (a face cut in two): a set, a size control, a fluid domain's surfaces and a monitor's faces take them all (a force on the set stays the same total over all its faces, a pressure acts on each); a seed, a mesh plan, a face merge and a face split take one, the last three on the same body, else the map is refused. `from` and `to` are of one kind (body, face, edge or vertex; mapping a body does not map its faces) and every target is in the open design, or on an imported surface. The reply lists every entity the definitions name in `references`: `reference`, `used_by` (the definitions naming it, and those acting on its sets: loads, boundary conditions, sections, contacts, …), `status` ("mapped", "found": not mapped, and the design has this name, though it may be another place; "missing": not mapped, and the design lacks it) and, when mapped, `to` with the `point` at each target's centre (the first 50). Nothing is matched by likeness: what is ambiguous stays `missing` until a row says what it is. `unresolved` counts the missing ones; `apply` is refused while there are any, unless `partial` is true, which leaves them as they are. Applying clears the mesh of the bodies the map names (`replaced`; mesh again), so earlier results are out of date. `uses` counts the uses moved; one undo step"#,
    form: Some(super::forms::REMAP),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: remap,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Row {
    from: GeometryRef,
    to: Vec<GeometryRef>,
}

/// What names each entity: the definitions, and those acting on the sets that hold it.
fn users(model: &Model) -> BTreeMap<GeometryRef, BTreeSet<String>> {
    let mut out: BTreeMap<GeometryRef, BTreeSet<String>> = BTreeMap::new();
    for u in model.name_uses() {
        out.entry(u.reference).or_default().insert(u.owner);
    }
    for (name, set) in model.sets() {
        if set.geometry.is_empty() {
            continue;
        }
        let acting = model.set_users(name);
        for r in &set.geometry {
            out.entry(r.clone()).or_default().extend(acting.iter().cloned());
        }
    }
    out
}

/// Whether the session's geometry has `r`: the open design, or an imported surface of that name
/// (whose faces are numbers in its file, not checked here). A solid a midsurface stands for
/// counts, as it comes back with its faces.
fn present(s: &Session, design: &Design, resolver: &mut Resolver, r: &GeometryRef) -> bool {
    if resolver.has(r) || s.surfaces.iter().any(|x| x.name == r.body) {
        return true;
    }
    bodies_for(design, &r.body).is_empty() && design.bodies.iter().any(|b| b.name != r.body && design.source_of(&b.name) == Some(r.body.as_str()))
}

fn map_of(p: &Value) -> Result<EntityMap> {
    let rows: Vec<Row> = super::opt(p, "map")?.unwrap_or_default();
    if rows.len() > MAX_ROWS {
        return Err(EngineError::invalid("map", format!("at most {MAX_ROWS} rows")));
    }
    let mut map = EntityMap::new();
    for row in rows {
        if row.to.is_empty() || row.to.len() > MAX_TARGETS {
            return Err(EngineError::invalid("map", format!("{} maps to 1 to {MAX_TARGETS} entities", row.from)));
        }
        if map.contains_key(&row.from) {
            return Err(EngineError::invalid("map", format!("{} is mapped twice: give all its targets in one row", row.from)));
        }
        map.insert(row.from, row.to);
    }
    Ok(map)
}

fn remap(s: &mut Session, p: &Value) -> Result<Value> {
    let map = map_of(p)?;
    let apply = super::opt::<bool>(p, "apply")?.unwrap_or(false);
    let partial = super::opt::<bool>(p, "partial")?.unwrap_or(false);
    let design = s.design.clone().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let mut resolver = Resolver::new(&design);
    for to in map.values().flatten() {
        if !present(s, &design, &mut resolver, to) {
            return Err(EngineError::invalid("map", format!("the open design has no {to}")));
        }
    }
    let used = users(&s.model);
    let mut warnings: Vec<String> = map
        .keys()
        .filter(|from| !used.contains_key(*from))
        .map(|from| {
            format!("no definition names {from}: its row changes no definition, though applying it still clears the meshes of the bodies it names")
        })
        .collect();
    let mut sources: BTreeMap<&GeometryRef, usize> = BTreeMap::new();
    for to in map.iter().filter(|(from, _)| used.contains_key(*from)).flat_map(|(_, to)| to) {
        *sources.entry(to).or_default() += 1;
    }
    warnings.extend(sources.iter().filter(|(_, n)| **n > 1).map(|(to, n)| format!("{n} entities become {to}")));

    let (mut references, mut missing, mut found, mut points) = (Vec::new(), Vec::new(), 0usize, 0usize);
    for (r, owners) in &used {
        let mut row = json!({"reference": r, "used_by": owners});
        let status = if let Some(targets) = map.get(r) {
            let mut to = Vec::with_capacity(targets.len());
            for t in targets {
                let mut target = json!({"reference": t});
                if points < MAX_POINTS && t.entity != Entity::Body {
                    points += 1;
                    // An entity without a centre (an imported surface's face) is listed without.
                    if let Ok(centre) = super::geometry::centre(s, &json!({"geometry": [t]}))
                        && let (Some(o), Some(point)) = (target.as_object_mut(), centre.get("point"))
                    {
                        o.insert("point".into(), point.clone());
                    }
                }
                to.push(target);
            }
            if let Some(o) = row.as_object_mut() {
                o.insert("to".into(), json!(to));
            }
            "mapped"
        } else if present(s, &design, &mut resolver, r) {
            found += 1;
            "found"
        } else {
            missing.push(r);
            "missing"
        };
        if let Some(o) = row.as_object_mut() {
            o.insert("status".into(), json!(status));
        }
        references.push(row);
    }
    if found > 0 {
        warnings.push(format!("{found} not mapped are in the design by name only: check that each is still the place meant"));
    }

    if apply
        && !partial
        && let Some(first) = missing.first()
    {
        return Err(EngineError::invalid(
            "map",
            format!(
                "{} of the entities the model names are not in the open design and not mapped, the first {first}: map them, or give `partial` to leave them",
                missing.len()
            ),
        ));
    }
    let unresolved = missing.len();
    // The merges and splits that have to work afterwards, by the names the design's errors give them: those that
    // move, and every one that works now, as one may cut a piece that another makes.
    let onto = |body: &str, face: &str| GeometryRef::face(body, face).is_ok_and(|r| map.contains_key(&r));
    let merges = s.model.face_merges().iter().map(|m| (format!("merge {}", m.name), m.faces.iter().chain(&m.into).any(|f| onto(&m.body, f))));
    let splits = s.model.face_splits().iter().map(|x| (format!("split {}", x.name), onto(&x.body, &x.face)));
    let works = |feature: &str| design.errors.iter().all(|e| e.feature != feature);
    let cutting: Vec<String> = merges.chain(splits).filter(|(feature, moves)| *moves || works(feature)).map(|(feature, _)| feature).collect();
    let uses = if apply { s.model.remap_entities(&map)? } else { s.model.check_remap(&map)? };
    let reply = json!({"applied": apply, "uses": uses, "unresolved": unresolved, "references": references, "warnings": warnings});
    if !apply || map.is_empty() {
        return Ok(reply);
    }
    // The merges and splits that moved cut the design's faces again.
    let mut cleared = super::datum::recut(s)?;
    super::virtual_faces::failures(s, &cutting)?;
    let named: BTreeSet<&str> = map.iter().flat_map(|(from, to)| std::iter::once(from).chain(to)).map(|r| r.body.as_str()).collect();
    let meshed: BTreeSet<String> = s
        .model
        .classification()
        .entities()
        .iter()
        .filter(|g| named.contains(g.body.as_str()) || design.cell_source(&g.body).is_some_and(|b| named.contains(b)))
        .map(|g| g.body.clone())
        .collect();
    cleared.extend(super::replace::clear(&mut s.model, meshed.iter().map(String::as_str)));
    Ok(cleared.report(s, reply))
}

#[cfg(test)]
mod tests {
    use fieldcraft_geometry::FaceSurface;
    use fieldcraft_geometry::sample::{Plate, plate_design};
    use fieldcraft_model::{Divisions, Seed, SeedConstraint};

    use super::*;

    fn open(s: &mut Session, plate: &Plate) {
        let (_dir, path) = crate::tests::design_file(&plate_design(plate).unwrap());
        s.execute("geometry.open", &json!({"path": path})).unwrap();
    }

    fn body(s: &Session) -> String {
        s.design.as_ref().unwrap().bodies[0].name.clone()
    }

    /// The faces of the hole.
    fn hole(s: &Session) -> Vec<Value> {
        let b = &s.design.as_ref().unwrap().bodies[0];
        let surfaces = b.face_surfaces().unwrap();
        let round = b.faces().iter().zip(surfaces).filter(|(_, x)| matches!(x, Some(FaceSurface::Cylinder { .. })));
        round.map(|(f, _)| json!({"body": b.name, "face": f.name})).collect()
    }

    /// The face whose centre is lowest along `axis`.
    fn low(s: &Session, axis: usize) -> Value {
        let b = &s.design.as_ref().unwrap().bodies[0];
        let at = |n: &str| b.face_centre(n).unwrap()[axis];
        let f = b.faces().iter().min_by(|x, y| at(&x.name).total_cmp(&at(&y.name))).unwrap();
        json!({"body": b.name, "face": f.name})
    }

    /// The plate pulled in its hole and held at its left end, on geometry only.
    fn pulled_plate() -> Session {
        let mut s = Session::default();
        open(&mut s, &Plate::default());
        let (hole, left, all) = (hole(&s), low(&s, 0), json!([{"body": body(&s)}]));
        assert_eq!(hole.len(), 1);
        s.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "all", "geometry": all}},
            {"command": "model.set.create", "params": {"name": "hole", "geometry": hole}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [left]}},
            {"command": "model.material.create", "params": {"name": "Al", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Al", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Held", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "Pull", "type": "force", "target": {"set": "hole"}, "vector": [100, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["Held"], "loads": ["Pull"]}},
        ]))
        .unwrap();
        s
    }

    fn row<'a>(r: &'a Value, reference: &Value) -> &'a Value {
        r["references"].as_array().unwrap().iter().find(|x| &x["reference"] == reference).unwrap_or_else(|| panic!("{reference}: {r}"))
    }

    /// A split moved to a face its plane does not cross is refused, and the model and the design
    /// stay as they were.
    #[test]
    fn a_split_that_cannot_follow_is_refused() {
        let mut s = Session::default();
        open(&mut s, &Plate::default());
        let b = &s.design.as_ref().unwrap().bodies[0];
        let z = |n: &str| b.face_centre(n).unwrap()[2];
        let top = b.faces().iter().max_by(|x, y| z(&x.name).total_cmp(&z(&y.name))).unwrap().name.clone();
        let (top, end) = (json!({"body": b.name, "face": top}), low(&s, 0));
        s.execute("geometry.datum", &json!({"name": "Cut", "by": {"type": "offset", "plane": "yz", "offset": 30.3}})).unwrap();
        s.execute("geometry.face.split", &json!({"name": "Band", "face": top, "datum": "Cut"})).unwrap();
        let (model, faces) = (s.model.clone(), s.design.as_ref().unwrap().bodies[0].faces().len());
        let map = json!({"map": [{"from": top, "to": [end]}], "apply": true, "partial": true});
        let e = s.execute("geometry.remap", &map).unwrap_err().to_string();
        assert!(e.contains("split Band"), "{e}");
        assert_eq!(s.model, model);
        assert_eq!(s.design.as_ref().unwrap().bodies[0].faces().len(), faces);

        // Nor is a map under which a split that stays cuts a piece of the one that moves no more: the front face
        // is cut by the first plane, and its pieces lie beside the second.
        s.execute("geometry.datum", &json!({"name": "Low", "by": {"type": "offset", "plane": "zx", "offset": 5}})).unwrap();
        let piece = json!({"body": top["body"], "face": "split:Band:a"});
        s.execute("geometry.face.split", &json!({"name": "Second", "face": piece, "datum": "Low"})).unwrap();
        let (model, front) = (s.model.clone(), low(&s, 1));
        let map = json!({"map": [{"from": top, "to": [front]}], "apply": true, "partial": true});
        let e = s.execute("geometry.remap", &map).unwrap_err().to_string();
        assert!(e.contains("split Second"), "{e}");
        assert_eq!(s.model, model);
    }

    /// The hole is one face in this plate and two halves in the next: the map gives the load's
    /// set both, and the load is still 100 N in all.
    #[test]
    fn a_load_on_a_face_cut_in_two_keeps_its_resultant() {
        let mut s = pulled_plate();
        let whole = hole(&s).remove(0);
        open(&mut s, &Plate { hole_halves: true, ..Default::default() });
        let halves = hole(&s);
        assert_eq!(halves.len(), 2);
        let before = s.model.clone();
        // Nothing is guessed: the hole is missing, with what depends on it, until it is mapped.
        let r = s.execute("geometry.remap", &json!({})).unwrap();
        assert_eq!((&r["applied"], &r["uses"]), (&json!(false), &json!(0)), "{r}");
        let missing = row(&r, &whole);
        assert_eq!(missing["status"], "missing", "{r}");
        assert_eq!(missing["used_by"], json!(["load `Pull`", "set `hole`"]), "{r}");
        assert_eq!(r["unresolved"], 1, "{r}");
        assert_eq!(row(&r, &low(&s, 0))["status"], "found", "{r}");
        let e = s.execute("geometry.remap", &json!({"apply": true})).unwrap_err().to_string();
        assert!(e.contains("not mapped"), "{e}");
        // The preview shows where each half is and changes nothing.
        let map = json!([{"from": whole, "to": halves}]);
        let r = s.execute("geometry.remap", &json!({"map": map})).unwrap();
        assert_eq!((&r["unresolved"], &r["uses"]), (&json!(0), &json!(1)), "{r}");
        let to = row(&r, &whole)["to"].as_array().unwrap();
        assert!(to.len() == 2 && to.iter().all(|t| t["point"].as_array().is_some_and(|p| p.len() == 3)), "{r}");
        assert_eq!(s.model, before);

        let r = s.execute("geometry.remap", &json!({"map": map, "apply": true})).unwrap();
        assert_eq!(r["applied"], true, "{r}");
        assert_eq!(serde_json::to_value(&s.model.sets()["hole"].geometry).unwrap(), json!(halves));
        s.execute("mesh.tet.generate", &json!({"size": 8})).unwrap();
        let r = s.execute("solve.static", &json!({})).unwrap();
        for (total, expected) in [("applied_total", 100.0), ("reaction_total", -100.0)] {
            let x = r[total][0].as_f64().unwrap();
            assert!((x - expected).abs() < 1e-6 * 100.0, "{total}: {r}");
        }
    }

    /// Two names swap in one go; the mesh of the body goes with the names it was made for, and
    /// undo brings all of it back.
    #[test]
    fn names_swap_the_mesh_is_cleared_and_undo_restores() {
        let mut s = pulled_plate();
        s.execute("mesh.tet.generate", &json!({"size": 10})).unwrap();
        let (hole, left) = (hole(&s).remove(0), low(&s, 0));
        let before = s.model.clone();
        let map = json!([{"from": hole, "to": [left]}, {"from": left, "to": [hole]}]);
        let r = s.execute("geometry.remap", &json!({"map": map, "apply": true})).unwrap();
        assert_eq!(r["uses"], 2, "{r}");
        assert_eq!(r["replaced"][0]["body"], json!(body(&s)), "{r}");
        assert!(s.model.elements().is_empty());
        let geometry = |s: &Session, set: &str| serde_json::to_value(&s.model.sets()[set].geometry).unwrap();
        assert_eq!((geometry(&s, "hole"), geometry(&s, "left")), (json!([left]), json!([hole])));
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model, before);
    }

    #[test]
    fn a_map_the_design_cannot_take_is_refused() {
        let mut s = pulled_plate();
        let (hole, left, bottom) = (hole(&s).remove(0), low(&s, 0), low(&s, 2));
        let on = serde_json::from_value(hole.clone()).unwrap();
        s.model.set_seed(Seed::new(on, Divisions::Count(3), None, SeedConstraint::Exact).unwrap()).unwrap();
        let before = s.model.clone();
        let gone = json!({"body": body(&s), "face": "no such face"});
        for (map, why) in [
            (json!([{"from": hole, "to": [gone]}]), "no face no such face"),
            (json!([{"from": hole, "to": []}]), "is required"),
            (json!([{"from": hole, "to": vec![left.clone(); MAX_TARGETS + 1]}]), "at most"),
            (json!([{"from": hole, "to": [left]}, {"from": hole, "to": [bottom]}]), "mapped twice"),
            (json!([{"from": hole, "to": [{"body": body(&s)}]}]), "not of one kind"),
            (json!([{"from": hole, "to": [left, bottom]}]), "seed"),
        ] {
            let e = s.execute("geometry.remap", &json!({"map": map, "apply": true})).unwrap_err().to_string();
            assert!(e.contains(why), "{why}: {e}");
            assert_eq!(s.model, before, "{why}");
        }
        // A row nothing uses is said, not refused.
        let r = s.execute("geometry.remap", &json!({"map": [{"from": bottom, "to": [bottom]}]})).unwrap();
        assert!(r["warnings"].to_string().contains("changes no definition"), "{r}");
    }
}
