//! `interaction.bond.find`: where faces of the bodies of the design touch, proposed as bonds.
//!
//! Each body is triangulated within the meshers' default chordal tolerance (a part of its
//! bounding-box diagonal), as `solve.static.grid` triangulates it when no finer cells ask for
//! more, and the faces of two bodies touch where their triangles meet as a bond of the grid
//! solve finds where it joins ([`fieldcraft_fcm::touching`]). Each triangulation lies within
//! its chordal tolerance of the body's surface, so where faces of two bodies lie on each other
//! their triangulations are apart by no more than the sum of the two: twice the larger is the
//! tolerance when none is given. Faces closer than that and not on each other are taken to
//! touch as well; the reply says how much area each pair shares, for the engineer to judge.
//!
//! With `create`, each pair of bodies that touch becomes two sets of the faces that touch,
//! one of each body, and a bond between them, with the `tolerance` given as its own; with
//! none given the solve takes twice the larger chordal tolerance it triangulates the two bodies
//! at, which is no larger than this search's unless the solve is given a coarser one. A pair
//! with a face that a bond of the model already holds to the other body is left as it is (the
//! solve refuses a face bonded to one body twice), and the reply names that bond. Nothing is
//! created without `create`, and nothing is solved.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::Shape;
use fieldcraft_model::{Bond, GeometryRef, Grip, Set};
use serde_json::{Value, json};

use super::opt;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const FIND: CommandSpec = CommandSpec {
    id: "interaction.bond.find",
    label: "Find Bonds",
    params: r#"{"bodies": ["Shaft", "Hub"] (default: every body of the open design but the cells of a partitioned body), "tolerance": 0.01 (a length: how far apart faces may be and still touch; default twice the largest chordal tolerance the bodies are triangulated at, 1e-3 of each body's bounding-box diagonal), "create": false (true: add, for each pair of bodies that touch, the sets `bond_N_first` and `bond_N_second` of the faces that touch and a bond `bond_N` between them, N the first number all three names are free at; with a `tolerance` given, the bond's own; a pair with a face a bond already holds to the other body is not bonded again, and `bonded_by` names that bond), "grip": "bonded" | "sliding" (of the created bonds; default bonded)} — the pairs of bodies whose faces touch: faces of the two that face each other and lie within the tolerance of each other, with the area they share (`area`, and per pair of faces under `faces`); `tolerance` is the one used; nothing is solved"#,
    form: Some(super::forms::BOND_FIND),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: find,
};

/// The bodies to search: `bodies`, or every body of the design but the cells of a partitioned
/// body (their cut faces are where the cells already are one).
fn bodies<'a>(design: Option<&'a fieldcraft_geometry::Design>, p: &Value) -> Result<Vec<&'a Shape>> {
    let Some(design) = design else {
        return Err(EngineError::Params("there is no open design (geometry.open)".into()));
    };
    let shapes: Vec<&Shape> = match opt::<Vec<String>>(p, "bodies")? {
        Some(names) => {
            let mut seen = BTreeSet::new();
            let mut out = Vec::with_capacity(names.len());
            for name in &names {
                let shape = design.body(name).ok_or_else(|| EngineError::invalid("bodies", format!("there is no body `{name}`")))?;
                if !seen.insert(name.as_str()) {
                    return Err(EngineError::invalid("bodies", format!("body `{name}` is listed twice")));
                }
                out.push(shape);
            }
            out
        }
        None => design.bodies.iter().filter(|b| design.source_of(&b.name).is_none_or(|source| source == b.name)).collect(),
    };
    if shapes.len() < 2 {
        return Err(EngineError::invalid("bodies", format!("faces touch between two bodies at least, and {} are searched", shapes.len())));
    }
    if shapes.len() > fieldcraft_fcm::MAX_PARTS {
        return Err(EngineError::invalid("bodies", format!("at most {} bodies are searched, not {}", fieldcraft_fcm::MAX_PARTS, shapes.len())));
    }
    Ok(shapes)
}

/// The faces of two bodies that touch, with the area of each pair of faces.
#[derive(Default)]
struct Pair {
    first: BTreeSet<u32>,
    second: BTreeSet<u32>,
    faces: Vec<(u32, u32, f64)>,
    area: f64,
}

fn find(s: &mut Session, p: &Value) -> Result<Value> {
    let create = opt::<bool>(p, "create")?.unwrap_or(false);
    let grip = opt::<Grip>(p, "grip")?.unwrap_or_default();
    let asked = super::hex::number(p, "tolerance")?;
    // The design is shared, so the model can take the bonds while its bodies are read.
    let design = s.design.clone();
    let shapes = bodies(design.as_deref(), p)?;
    let mut surfaces = Vec::with_capacity(shapes.len());
    let mut chordal = 0.0f64;
    for shape in &shapes {
        let diagonal = crate::units::geometry_length(shape.size()?);
        let tolerance = fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * diagonal;
        chordal = chordal.max(tolerance);
        surfaces.push(super::static_grid::surface(shape, tolerance)?);
    }
    let tolerance = asked.unwrap_or(2.0 * chordal);
    let refs: Vec<_> = surfaces.iter().collect();
    let touches = fieldcraft_fcm::touching(&refs, |_, _| tolerance).map_err(fieldcraft_fcm_step::Error::from)?;
    let mut pairs: BTreeMap<(usize, usize), Pair> = BTreeMap::new();
    for t in touches {
        let pair = pairs.entry((t.first.0, t.second.0)).or_default();
        pair.first.insert(t.first.1);
        pair.second.insert(t.second.1);
        pair.faces.push((t.first.1, t.second.1, t.area));
        pair.area += t.area;
    }
    let face_name = |body: usize, tag: u32| -> String {
        shapes.get(body).and_then(|b| b.faces().get(tag as usize)).map(|f| f.name.clone()).unwrap_or_else(|| format!("face {tag}"))
    };
    let body_name = |body: usize| shapes.get(body).map(|b| b.name.clone()).unwrap_or_default();
    let mut reply_pairs = Vec::with_capacity(pairs.len());
    let mut made = Vec::new();
    for (&(a, b), pair) in &pairs {
        let side = |body: usize, tags: &BTreeSet<u32>| json!({"body": body_name(body), "faces": tags.iter().map(|t| face_name(body, *t)).collect::<Vec<_>>()});
        let faces: Vec<Value> =
            pair.faces.iter().map(|(f, g, area)| json!({"first": face_name(a, *f), "second": face_name(b, *g), "area": area})).collect();
        let mut entry = json!({"first": side(a, &pair.first), "second": side(b, &pair.second), "area": pair.area, "faces": faces});
        if create {
            let refs = |body: usize, tags: &BTreeSet<u32>| {
                tags.iter().map(|t| GeometryRef::face(body_name(body), face_name(body, *t))).collect::<fieldcraft_model::Result<Vec<_>>>()
            };
            let (first, second) = (refs(a, &pair.first)?, refs(b, &pair.second)?);
            if let Some(by) = bonded_by(s, &first, &body_name(b)).or_else(|| bonded_by(s, &second, &body_name(a))) {
                entry["bonded_by"] = json!(by);
                reply_pairs.push(entry);
                continue;
            }
            let name = free_name(s, &made);
            let sets = [format!("{name}_first"), format!("{name}_second")];
            for (set, refs) in [(&sets[0], first), (&sets[1], second)] {
                s.model.add_set(set, Set::of_geometry(refs))?;
            }
            // A tolerance given is the bond's own, so the solve looks as far as the search did.
            let mut bond = Bond::new(&sets[0], &sets[1], grip);
            bond.tolerance = asked;
            s.model.add_bond(&name, bond)?;
            entry["bond"] = json!(name);
            made.push(name);
        }
        reply_pairs.push(entry);
    }
    Ok(json!({"tolerance": tolerance, "pairs": reply_pairs, "created": made}))
}

/// The first bond of the model, by name, that holds one of `faces` to body `other`.
fn bonded_by(s: &Session, faces: &[GeometryRef], other: &str) -> Option<String> {
    let names = |set: &str, f: &dyn Fn(&GeometryRef) -> bool| s.model.set(set).is_some_and(|d| d.geometry.iter().any(f));
    s.model.bonds().iter().find_map(|(name, bond)| {
        let holds = |mine: &str, against: &str| names(against, &|g| g.body == other) && names(mine, &|g| faces.iter().any(|face| g.selects(face)));
        (holds(&bond.first, &bond.second) || holds(&bond.second, &bond.first)).then(|| name.clone())
    })
}

/// The first `bond_N` that is no bond yet and whose two sets are no sets yet.
fn free_name(s: &Session, made: &[String]) -> String {
    let taken = |name: &str| {
        s.model.bond(name).is_some()
            || made.iter().any(|m| m == name)
            || s.model.set(&format!("{name}_first")).is_some()
            || s.model.set(&format!("{name}_second")).is_some()
    };
    // The model holds at most MAX_BONDS bonds and as many sets as it may; a number past every
    // name there is is free, and adding the bond refuses the one past MAX_BONDS.
    let most = s.model.bonds().len() + s.model.sets().len() + made.len() + 1;
    (1..=most).map(|n| format!("bond_{n}")).find(|name| !taken(name)).unwrap_or_else(|| format!("bond_{}", most + 1))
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
        // Twice 1e-3 of the larger diagonal, √(20² + 10² + 10²) mm.
        let diagonal = (20.0f64 * 20.0 + 100.0 + 100.0).sqrt();
        assert!((r["tolerance"].as_f64().unwrap() - 2e-3 * diagonal).abs() < 1e-9, "{r}");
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
}
