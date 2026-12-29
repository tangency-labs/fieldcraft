//! `interaction.bond.find`: where faces of the bodies of the design touch, proposed as bonds.
//!
//! Each body is triangulated within the chordal tolerance `solve.static.grid` takes for it
//! when every parameter is left at its default ([`super::static_grid::default_chordal`]), and
//! the faces of two bodies touch where their triangles meet as a bond of the grid solve finds
//! where it joins ([`fieldcraft_fcm::touching`]), within the tolerance the solve gives a bond
//! of the two that gives none ([`fieldcraft_fcm_step::bond_tolerance`]) unless `tolerance` is
//! given. So the faces this finds are those the solve, left at its defaults, looks for. Faces
//! closer than that and not on each other are taken to touch as well; the reply says how much
//! area each pair shares, for the engineer to judge.
//!
//! With `create`, each pair of bodies that touch becomes two sets of the faces that touch,
//! one of each body, and a bond between them, with the `tolerance` given as its own. A pair
//! with a face that a bond of the model already holds to the other body is left as it is (the
//! solve refuses a face bonded to one body twice), and the reply names that bond. A bond made
//! whose tolerance (the one given, or the default for its two bodies) is above the smallest
//! cells the solve gives either body by default is warned of: the solve refuses a bond
//! tolerance above the smallest cells of the bodies it joins. Those are the default cells,
//! divided where the body's curved faces turn across them as the solve divides them
//! ([`fieldcraft_fcm::finest_cell`]); a body of flat faces keeps them whole.
//! Nothing is created without `create`, and nothing is solved. A cell of a partitioned body
//! may be searched, but `create` refuses it: the solve refuses it as well.
//!
//! A pair of triangles counts where each meets the other, as seen along its own normal, so the
//! faces found are those the solve joins from either body. A face that stands on another, as
//! the wall of a hole on the face the hole ends at, is not found with it, whatever the
//! tolerance: its triangles are seen edge-on within the chordal tolerance.

use std::collections::BTreeSet;

use fieldcraft_geometry::Shape;
use fieldcraft_model::{Bond, GeometryRef, Grip, Set};
use serde_json::{Value, json};

use super::opt;
use super::static_grid::{default_cells, default_chordal};
use crate::requirement::Requirement;
use crate::results::short;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const FIND: CommandSpec = CommandSpec {
    id: "interaction.bond.find",
    label: "Find Bonds",
    params: r#"{"bodies": ["Shaft", "Hub"] (default: every body of the open design but the cells of a partitioned body; a cell named here is searched, and `create` refuses it, as the grid solve does), "tolerance": 0.01 (a length: how far apart faces may be and still touch; default, for each pair of bodies, the tolerance solve.static.grid left at its defaults gives a bond of the two: twice the larger chordal tolerance it triangulates them at), "create": false (true: add, for each pair of bodies that touch, the sets `bond_N_first` and `bond_N_second` of the faces that touch and a bond `bond_N` between them, N the first number all three names are free at; with a `tolerance` given, the bond's own; a pair with a face a bond already holds to the other body is not bonded again, and `bonded_by` names that bond), "grip": "bonded" | "sliding" (of the created bonds; default bonded)} — the pairs of bodies whose faces touch: faces of the two that face each other and lie within the tolerance of each other, each meeting the other as seen along its own normal (a face that stands on the other's, as the wall of a hole on the face the hole ends at, is not found with it), with the area they share (`area`, and per pair of faces under `faces`) and the `tolerance` they were searched within; `tolerance` is the one given (null when none is); `warnings` names each bond created whose tolerance, the one given or the default for its two bodies, is above the smallest cells solve.static.grid left at its defaults gives one of its bodies, a twentieth of its diagonal, divided where its curved faces turn across them (the solve refuses a bond tolerance above the smallest cells of the bodies it joins); nothing is solved"#,
    form: Some(super::forms::BOND_FIND),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: find,
};

/// Bodies triangulated together (in parallel) before their pairs are searched.
const SURFACES_AT_ONCE: usize = 16;

/// The bodies to search: `bodies`, or every body of the design but the cells of a partitioned
/// body (their cut faces are where the cells already are one). Cells named in `bodies` are
/// searched, but not bonded with `create`: the grid solve refuses a cell.
fn bodies<'a>(design: Option<&'a fieldcraft_geometry::Design>, s: &Session, p: &Value, create: bool) -> Result<Vec<&'a Shape>> {
    let Some(design) = design else {
        return Err(EngineError::Params("there is no open design (geometry.open)".into()));
    };
    let shapes: Vec<&Shape> = match opt::<Vec<String>>(p, "bodies")? {
        Some(names) => super::static_grid::design_bodies(design, &s.surfaces, "bodies", &names)?,
        None => design.bodies.iter().filter(|b| design.cell_source(&b.name).is_none_or(|source| source == b.name)).collect(),
    };
    if create && let Some(why) = super::static_grid::partition_cell(design, &shapes) {
        return Err(EngineError::invalid("bodies", format!("{why}; search it without `create`")));
    }
    if shapes.len() < 2 {
        return Err(EngineError::invalid("bodies", format!("faces touch between two bodies at least, and {} are searched", shapes.len())));
    }
    if shapes.len() > fieldcraft_fcm::MAX_PARTS {
        return Err(EngineError::invalid("bodies", format!("at most {} bodies are searched, not {}", fieldcraft_fcm::MAX_PARTS, shapes.len())));
    }
    Ok(shapes)
}

fn find(s: &mut Session, p: &Value) -> Result<Value> {
    let create = opt::<bool>(p, "create")?.unwrap_or(false);
    let grip = opt::<Grip>(p, "grip")?.unwrap_or_default();
    let asked = super::hex::number(p, "tolerance")?;
    // The design is shared, so the model can take the bonds while its bodies are read.
    let design = s.design.clone();
    let shapes = bodies(design.as_deref(), s, p, create)?;
    let n = shapes.len();
    let mut chordal = Vec::with_capacity(n);
    let mut diagonals = Vec::with_capacity(n);
    let mut boxes = Vec::with_capacity(n);
    for shape in &shapes {
        let diagonal = crate::units::geometry_length(shape.size()?);
        if !(diagonal > 0.0 && diagonal.is_finite()) {
            return Err(EngineError::Params(format!("body `{}` has no size", short(&shape.name))));
        }
        chordal.push(default_chordal(diagonal)?);
        diagonals.push(diagonal);
        let m = shape.measure()?;
        boxes.push((crate::units::geometry_point(m.bbox_min), crate::units::geometry_point(m.bbox_max)));
    }
    let of = |body: usize| chordal.get(body).copied().unwrap_or(0.0);
    let tolerance = |first: usize, second: usize| asked.unwrap_or_else(|| fieldcraft_fcm_step::bond_tolerance(of(first), of(second)));
    // Pair by pair, each body's surface triangulated once (bodies whose boxes come within the
    // tolerance of no other's are never triangulated) and let go after its last pair: a body's
    // triangulation at the grid solve's tolerance is fine, and the bodies of an assembly are
    // many (#2037). The search of a pair is the one of all the bodies for that pair.
    let mut partners: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut left = vec![0usize; n];
    for b in 0..n {
        for a in 0..b {
            let (Some(&(lo_a, hi_a)), Some(&(lo_b, hi_b))) = (boxes.get(a), boxes.get(b)) else { continue };
            let reach = tolerance(a, b);
            if (0..3).all(|k| lo_a[k] <= hi_b[k] + reach && lo_b[k] <= hi_a[k] + reach) {
                if let Some(list) = partners.get_mut(b) {
                    list.push(a);
                }
                for body in [a, b] {
                    if let Some(count) = left.get_mut(body) {
                        *count += 1;
                    }
                }
            }
        }
    }
    let mut kept: Vec<Option<fieldcraft_mesh::surface::BoundarySurface>> = (0..n).map(|_| None).collect();
    let mut cells: Vec<Option<(f64, f64)>> = vec![None; n];
    let mut pairs: std::collections::BTreeMap<(usize, usize), fieldcraft_fcm_step::Pair> = std::collections::BTreeMap::new();
    // One budget of looks and face pairs for every pair's search, as for one search of all the
    // bodies.
    let mut budget = fieldcraft_fcm::TouchBudget::default();
    for block in (0..n).step_by(SURFACES_AT_ONCE) {
        // The bodies of this block that have a pair, triangulated together.
        let todo: Vec<usize> = (block..(block + SURFACES_AT_ONCE).min(n)).filter(|&b| left.get(b).is_some_and(|&c| c > 0)).collect();
        let made = fieldcraft_parallel::map(todo.len(), |k| -> Result<(fieldcraft_mesh::surface::BoundarySurface, (f64, f64))> {
            let b = todo.get(k).copied().unwrap_or(0);
            let (Some(shape), Some(&diagonal)) = (shapes.get(b), diagonals.get(b)) else {
                return Err(EngineError::Params("a body went missing".into()));
            };
            let surface = super::static_grid::surface(shape, of(b))?;
            let cell = default_cells(&surface, diagonal)?;
            Ok((surface, cell))
        });
        for (&b, made) in todo.iter().zip(made) {
            let (surface, cell) = made?;
            if let (Some(slot), Some(c)) = (kept.get_mut(b), cells.get_mut(b)) {
                *slot = Some(surface);
                *c = Some(cell);
            }
        }
        for b in block..(block + SURFACES_AT_ONCE).min(n) {
            for &a in partners.get(b).map(Vec::as_slice).unwrap_or_default() {
                if let (Some(Some(sa)), Some(Some(sb))) = (kept.get(a), kept.get(b)) {
                    let ends = [a, b];
                    let found = fieldcraft_fcm_step::touching_pairs_shared(
                        &[sa, sb],
                        |_, _| tolerance(a, b),
                        |i| of(ends.get(i).copied().unwrap_or(a)),
                        &mut budget,
                    )?;
                    if let Some(pair) = found.into_values().next() {
                        pairs.insert((a, b), pair);
                    }
                }
                for body in [a, b] {
                    if let Some(count) = left.get_mut(body) {
                        *count = count.saturating_sub(1);
                        if *count == 0
                            && let Some(slot) = kept.get_mut(body)
                        {
                            *slot = None;
                        }
                    }
                }
            }
        }
    }
    // A face of the triangulation the design does not name (none is expected) is shown by its
    // number, and no set is made of it.
    let named_face = |body: usize, tag: u32| shapes.get(body).and_then(|b| b.faces().get(tag as usize)).map(|f| f.name.clone());
    let face_name = |body: usize, tag: u32| named_face(body, tag).unwrap_or_else(|| format!("face {tag}"));
    let body_name = |body: usize| shapes.get(body).map(|b| b.name.clone()).unwrap_or_default();
    let mut reply_pairs = Vec::with_capacity(pairs.len());
    let mut made = Vec::new();
    let mut next = 1;
    let mut warnings = Vec::new();
    for (&(a, b), pair) in &pairs {
        let side = |body: usize, tags: &BTreeSet<u32>| json!({"body": body_name(body), "faces": tags.iter().map(|t| face_name(body, *t)).collect::<Vec<_>>()});
        let faces: Vec<Value> =
            pair.faces.iter().map(|(f, g, area)| json!({"first": face_name(a, *f), "second": face_name(b, *g), "area": area})).collect();
        let mut entry =
            json!({"first": side(a, &pair.first), "second": side(b, &pair.second), "area": pair.area, "tolerance": tolerance(a, b), "faces": faces});
        if create {
            let refs = |body: usize, tags: &BTreeSet<u32>| -> Result<Vec<GeometryRef>> {
                let mut refs = Vec::with_capacity(tags.len());
                for tag in tags {
                    let face = named_face(body, *tag).ok_or_else(|| {
                        EngineError::Params(format!(
                            "body `{}` has a face {tag} in its triangulation that the design does not name, and a set holds named faces only",
                            short(&body_name(body))
                        ))
                    })?;
                    refs.push(GeometryRef::face(body_name(body), face)?);
                }
                Ok(refs)
            };
            let (first, second) = (refs(a, &pair.first)?, refs(b, &pair.second)?);
            if let Some(by) = bonded_by(s, &first, &body_name(b)).or_else(|| bonded_by(s, &second, &body_name(a))) {
                entry["bonded_by"] = json!(by);
                reply_pairs.push(entry);
                continue;
            }
            let name = free_name(s, &mut next);
            let sets = [format!("{name}_first"), format!("{name}_second")];
            for (set, refs) in [(&sets[0], first), (&sets[1], second)] {
                s.model.add_set(set, Set::of_geometry(refs))?;
            }
            // A tolerance given is the bond's own, so the solve looks as far as the search did.
            let mut bond = Bond::new(&sets[0], &sets[1], grip);
            bond.tolerance = asked;
            s.model.add_bond(&name, bond)?;
            // The solve compares the tolerance it takes with the smallest cells of the two.
            let used = tolerance(a, b);
            let finer = [a, b]
                .into_iter()
                .filter_map(|body| cells.get(body).copied().flatten().map(|cells| (cells, body)))
                .min_by(|x, y| x.0.1.total_cmp(&y.0.1));
            if let Some(((cell, finest), body)) = finer
                && used > finest
            {
                let length = |v: f64| crate::units::shown(s.units(), crate::units::si(), fieldcraft_model::units::Quantity::Length, v);
                let which = if asked.is_some() { "" } else { " (the default for these two bodies)" };
                let cells = if finest < cell {
                    format!("cells of a twentieth of its diagonal, {}, divided where its curved faces turn across them", length(cell))
                } else {
                    "cells of a twentieth of its diagonal".to_string()
                };
                warnings.push(format!(
                    "bond `{name}`: its tolerance, {}{which}, is above {}, the smallest cells solve.static.grid left at its defaults gives body `{}` ({cells}); the solve refuses a bond tolerance above the smallest cells of the bodies it joins, so it refuses this bond: the smallest cells of both must be at least {} (finer cells do not help), or the bond's tolerance smaller",
                    length(used),
                    length(finest),
                    short(&body_name(body)),
                    length(used)
                ));
            }
            entry["bond"] = json!(name);
            made.push(name);
        }
        reply_pairs.push(entry);
    }
    Ok(json!({"tolerance": asked, "pairs": reply_pairs, "created": made, "warnings": warnings}))
}

/// The first bond of the model, by name, that holds one of `faces` to body `other`.
fn bonded_by(s: &Session, faces: &[GeometryRef], other: &str) -> Option<String> {
    let names = |set: &str, f: &dyn Fn(&GeometryRef) -> bool| s.model.set(set).is_some_and(|d| d.geometry.iter().any(f));
    s.model.bonds().iter().find_map(|(name, bond)| {
        let holds = |mine: &str, against: &str| names(against, &|g| g.body == other) && names(mine, &|g| faces.iter().any(|face| g.selects(face)));
        (holds(&bond.first, &bond.second) || holds(&bond.second, &bond.first)).then(|| name.clone())
    })
}

/// The first `bond_N` from N = `next` on that is no bond yet and whose two sets are no sets
/// yet; `next` moves past it. A search only adds names, so a number passed once stays taken,
/// and each number is looked at once over all the bonds a search creates.
fn free_name(s: &Session, next: &mut usize) -> String {
    let taken = |name: &str| {
        s.model.bond(name).is_some() || s.model.set(&format!("{name}_first")).is_some() || s.model.set(&format!("{name}_second")).is_some()
    };
    // Each bond and set takes one number at most, so one of the next bonds + sets + 1 is free;
    // the model holds at most MAX_BONDS bonds, and adding the bond refuses the one past them.
    let last = next.saturating_add(s.model.bonds().len() + s.model.sets().len());
    let n = (*next..=last).find(|n| !taken(&format!("bond_{n}"))).unwrap_or(last);
    *next = n.saturating_add(1);
    format!("bond_{n}")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 20 × 10 × 10 mm `Base`, a 10 × 10 × 5 mm `Cap` on its top from x = 5 mm, and a
    /// `Away` block 20 mm beside it: separate bodies.
    const STACK: &str = r#"{"commands": [
        {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Base"}},
        {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 5, "corner": [5, 0, 10], "operation": "new_body", "touching": "separate", "body_name": "Cap"}},
        {"command": "solid.box", "params": {"length": 5, "width": 5, "height": 5, "corner": [40, 0, 0], "operation": "new_body", "touching": "separate", "body_name": "Away"}}
    ]}"#;

    fn opened() -> (crate::tests::TempDir, Session) {
        let bytes = fieldcraft_geometry::script_design(STACK).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    /// The cap touches the base over 100 mm², and `create` makes their sets and a bond.
    #[test]
    fn find_reports_and_creates_the_touching_bodies() {
        let (_dir, mut s) = opened();
        let bodies: Vec<String> = s.design.as_deref().unwrap().bodies.iter().map(|b| b.name.clone()).collect();
        assert_eq!(bodies.len(), 3, "{bodies:?}");
        let r = s.execute("interaction.bond.find", &json!({})).unwrap();
        let pairs = r["pairs"].as_array().unwrap();
        assert_eq!(pairs.len(), 1, "{r}");
        let pair = &pairs[0];
        let names = [pair["first"]["body"].as_str().unwrap(), pair["second"]["body"].as_str().unwrap()];
        assert!(names.contains(&"Base") && names.contains(&"Cap"), "{r}");
        assert!((pair["area"].as_f64().unwrap() - 100.0).abs() < 1e-6, "mm²: {r}");
        assert_eq!((pair["first"]["faces"].as_array().unwrap().len(), pair["second"]["faces"].as_array().unwrap().len()), (1, 1), "{r}");
        // None given: each pair has its own, the one the solve left at its defaults takes.
        assert!(r["tolerance"].is_null() && pair["tolerance"].as_f64().is_some_and(|t| t > 0.0), "{r}");
        assert!(s.model.bonds().is_empty() && s.model.sets().is_empty(), "nothing is created without `create`");

        let r = s.execute("interaction.bond.find", &json!({"create": true, "grip": "sliding"})).unwrap();
        assert_eq!(r["created"], json!(["bond_1"]), "{r}");
        let bond = s.model.bond("bond_1").unwrap();
        assert_eq!((bond.first.as_str(), bond.second.as_str(), bond.grip), ("bond_1_first", "bond_1_second", Grip::Sliding));
        // With no tolerance given the bond has none: the solve gives it its default.
        assert_eq!(bond.tolerance, None);
        let set = s.model.set("bond_1_first").unwrap();
        assert_eq!(set.geometry.len(), 1);
        // Undo takes back the whole find.
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.bond("bond_1").is_none() && s.model.set("bond_1_first").is_none());
        s.execute("interaction.bond.find", &json!({"create": true})).unwrap();
        // A second find bonds no face twice: it names the bond that holds them.
        let again = s.execute("interaction.bond.find", &json!({"create": true})).unwrap();
        assert_eq!(again["created"], json!([]), "{again}");
        assert_eq!(again["pairs"][0]["bonded_by"], json!("bond_1"), "{again}");
        assert_eq!(s.model.bonds().len(), 1);
    }

    /// Faces 20 mm apart touch within a tolerance of 21 mm and not within 19 mm.
    #[test]
    fn the_tolerance_decides_what_touches() {
        let (_dir, mut s) = opened();
        let r = s.execute("interaction.bond.find", &json!({"bodies": ["Base", "Away"], "tolerance": 19.0})).unwrap();
        assert!(r["pairs"].as_array().unwrap().is_empty(), "{r}");
        let r = s.execute("interaction.bond.find", &json!({"bodies": ["Base", "Away"], "tolerance": 21.0, "create": true})).unwrap();
        assert_eq!(r["pairs"].as_array().unwrap().len(), 1, "{r}");
        // The bond made keeps the tolerance it was found within (21 mm, in metres).
        let kept = s.model.bond("bond_1").unwrap().tolerance;
        assert!(kept.is_some_and(|t| (t - 0.021).abs() < 1e-12), "{kept:?}");
        // Above the default cells of `Away`, a twentieth of its 8.66 mm diagonal: a box's are
        // not divided.
        let said = r["warnings"][0].as_str().unwrap_or_default();
        assert!(said.starts_with("bond `bond_1`: its tolerance, 21 mm, is above 0.433013 mm"), "{r}");
        assert!(said.contains("body `Away` (cells of a twentieth of its diagonal)"), "{r}");
        // Within the cells of both, nothing is said: 0.5 mm is below the 0.75 mm of `Cap`.
        for tolerance in [0.1, 0.5] {
            let mut tried = s.clone();
            let r = tried.execute("interaction.bond.find", &json!({"bodies": ["Base", "Cap"], "tolerance": tolerance, "create": true})).unwrap();
            assert!(r["created"] == json!(["bond_2"]) && r["warnings"] == json!([]), "{tolerance}: {r}");
        }
    }

    /// A curved body's cells are divided, and a tolerance between their sizes is warned of.
    #[test]
    fn the_divided_cells_of_a_curved_body_are_warned_of() {
        // A 2 mm plate on a block, with a hole of 1 mm through it: the default grid divides the
        // plate's cells at the hole.
        let script = r#"{"commands": [
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Base"}},
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 2, "corner": [0, 0, 10], "operation": "new_body", "touching": "separate", "body_name": "Plate"}},
            {"command": "solid.cylinder", "params": {"diameter": 1, "height": 2, "base": [5, 5, 10], "axis": "Z", "operation": "cut", "targets": ["Plate"]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        // The plate's cells of 1.1225 mm (a twentieth of its diagonal) are divided once, to half
        // that; the block's are not.
        let mut tried = s.clone();
        let r = tried.execute("interaction.bond.find", &json!({"tolerance": 0.7, "create": true})).unwrap();
        let said = r["warnings"][0].as_str().unwrap_or_default();
        assert!(said.starts_with("bond `bond_1`: its tolerance, 0.7 mm, is above 0.561249 mm"), "{r}");
        assert!(said.contains("body `Plate` (cells of a twentieth of its diagonal, 1.1225 mm, divided where"), "{r}");
        // Below the divided cells, nothing is said.
        let r = s.execute("interaction.bond.find", &json!({"tolerance": 0.3, "create": true})).unwrap();
        assert!(r["created"] == json!(["bond_1"]) && r["warnings"] == json!([]), "{r}");
    }

    /// The wall of a hole is not found with the face the hole ends at, whatever the tolerance.
    #[test]
    fn the_wall_of_a_hole_does_not_touch_the_face_it_ends_at() {
        // A 2 mm plate on a block, with a hole of 4 mm through it.
        let (_dir, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Base"}},
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 2, "corner": [0, 0, 10], "operation": "new_body", "touching": "separate", "body_name": "Plate"}},
            {"command": "solid.cylinder", "params": {"diameter": 4, "height": 2, "base": [10, 5, 10], "axis": "Z", "operation": "cut", "targets": ["Plate"]}}
        ]));
        // The plate's bottom less the hole, whose facets are inside the circle.
        let ring = 20.0 * 10.0 - std::f64::consts::PI * 2.0 * 2.0;
        for params in [json!({}), json!({"tolerance": 0.1}), json!({"tolerance": 0.7}), json!({"tolerance": 1.9})] {
            let r = s.execute("interaction.bond.find", &params).unwrap();
            let pairs = r["pairs"].as_array().unwrap();
            assert_eq!(pairs.len(), 1, "{params}: {r}");
            let faces = pairs[0]["faces"].as_array().unwrap();
            assert_eq!(faces.len(), 1, "{params}: {r}");
            let area = faces[0]["area"].as_f64().unwrap();
            assert!(area >= ring && area < ring + 0.05, "{params}: {area} mm² against {ring}: {r}");
        }
    }

    /// A bond given no tolerance is warned of where the default for its bodies is too large.
    #[test]
    fn a_default_tolerance_above_the_cells_is_warned_of() {
        // A 0.5 mm cube on a 2.5 m one: twice the big one's chordal tolerance is above the
        // small one's cells of 0.043 mm.
        let script = r#"{"commands": [
            {"command": "solid.box", "params": {"length": 2500, "width": 2500, "height": 2500, "body_name": "Big"}},
            {"command": "solid.box", "params": {"length": 0.5, "width": 0.5, "height": 0.5, "corner": [0, 0, 2500], "operation": "new_body", "touching": "separate", "body_name": "Small"}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("interaction.bond.find", &json!({"create": true})).unwrap();
        assert_eq!(r["created"], json!(["bond_1"]), "{r}");
        assert_eq!(s.model.bond("bond_1").unwrap().tolerance, None);
        let said = r["warnings"][0].as_str().unwrap_or_default();
        assert!(said.contains("(the default for these two bodies)") && said.contains("body `Small`"), "{r}");
        // The app keeps the reply, and so the warning, in view though the model changed.
        assert!(FIND.shows_change_report());
    }

    /// Each bond created takes the first number whose bond and sets are all free.
    #[test]
    fn bonds_take_the_first_free_numbers() {
        let script = r#"{"commands": [
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Low"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 10], "operation": "new_body", "touching": "separate", "body_name": "Middle"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 20], "operation": "new_body", "touching": "separate", "body_name": "High"}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        // Sets that hold numbers 1 and 3 without a bond.
        for name in ["bond_1_first", "bond_3_second"] {
            s.execute("model.set.create", &json!({"name": name, "geometry": [{"body": "Low"}]})).unwrap();
        }
        let r = s.execute("interaction.bond.find", &json!({"create": true})).unwrap();
        assert_eq!(r["created"], json!(["bond_2", "bond_4"]), "{r}");
    }

    /// Cells of a partitioned body are searched when named, and not bonded.
    #[test]
    fn cells_of_a_partitioned_body_are_not_bonded() {
        let (_dir, mut s) = opened();
        s.execute("geometry.datum", &json!({"name": "X10", "by": {"type": "offset", "plane": "yz", "offset": 10}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "P", "datum": "X10", "bodies": ["Base"]})).unwrap();
        let cells = json!(["Base/a", "Base/b"]);
        let r = s.execute("interaction.bond.find", &json!({"bodies": cells})).unwrap();
        assert_eq!(r["pairs"].as_array().map(Vec::len), Some(1), "the cut faces touch: {r}");
        let e = s.execute("interaction.bond.find", &json!({"bodies": cells, "create": true})).unwrap_err().to_string();
        assert!(e.contains("is a cell of the partitioned body `Base`") && e.contains("without `create`"), "{e}");
        assert!(s.model.bonds().is_empty() && s.model.sets().is_empty());
    }

    #[test]
    fn hostile_parameters_are_refused() {
        let (_dir, mut s) = opened();
        for bad in [
            json!({"tolerance": 0}),
            json!({"tolerance": -1}),
            json!({"tolerance": "far"}),
            json!({"bodies": ["Base"]}),
            json!({"bodies": ["Base", "Base"]}),
            json!({"bodies": ["Base", "Nope"]}),
            json!({"bodies": "Base"}),
            json!({"grip": "welded"}),
            json!({"create": "yes"}),
        ] {
            assert!(s.execute("interaction.bond.find", &bad).is_err(), "{bad}");
        }
        assert!(s.model.bonds().is_empty() && s.model.sets().is_empty());
        let mut empty = Session::default();
        assert!(empty.execute("interaction.bond.find", &json!({})).is_err());
    }

    /// Searched pair by pair, the bodies give what one search over all of them gives: a block on
    /// a base, a pin through a plate, and a body far from the rest (#2037).
    #[test]
    fn pairs_match_one_search_over_all_bodies() {
        let (_dir, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 5, "body_name": "Base"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 5, "corner": [0, 0, 5], "operation": "new_body", "body_name": "Cap"}},
            {"command": "solid.cylinder", "params": {"base": [15, 15, -1], "radius": 2, "height": 7, "operation": "cut", "targets": ["Base"]}},
            {"command": "solid.cylinder", "params": {"base": [15, 15, -3], "radius": 2, "height": 11, "operation": "new_body", "body_name": "Pin"}},
            {"command": "solid.box", "params": {"length": 5, "width": 5, "height": 5, "corner": [100, 0, 0], "operation": "new_body", "body_name": "Far"}}
        ]));
        let r = s.execute("interaction.bond.find", &json!({})).unwrap();
        let design = s.design.clone().unwrap();
        let shapes: Vec<&Shape> = design.bodies.iter().collect();
        let chordal: Vec<f64> = shapes.iter().map(|b| default_chordal(crate::units::geometry_length(b.size().unwrap())).unwrap()).collect();
        let surfaces: Vec<_> = shapes.iter().zip(&chordal).map(|(b, c)| super::super::static_grid::surface(b, *c).unwrap()).collect();
        let refs: Vec<_> = surfaces.iter().collect();
        let of = |b: usize| chordal[b];
        let all = fieldcraft_fcm_step::touching_pairs(&refs, |a, b| fieldcraft_fcm_step::bond_tolerance(of(a), of(b)), of).unwrap();
        let pairs = r["pairs"].as_array().unwrap();
        assert_eq!(pairs.len(), all.len(), "{r}");
        for (((a, b), pair), got) in all.iter().zip(pairs) {
            assert_eq!(got["first"]["body"], json!(shapes[*a].name), "{r}");
            assert_eq!(got["second"]["body"], json!(shapes[*b].name), "{r}");
            // The reply is in the display units (mm²), the search in SI.
            let area = got["area"].as_f64().unwrap();
            assert!((area - pair.area * 1e6).abs() <= 1e-9 * area, "{r}");
        }
        assert!(pairs.iter().all(|p| p["first"]["body"] != "Far" && p["second"]["body"] != "Far"), "{r}");
    }
}
