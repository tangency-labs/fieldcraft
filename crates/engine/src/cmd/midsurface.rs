//! Midsurfaces for shell meshes: `geometry.midsurface` puts the surfaces halfway through a thin
//! solid's walls in its place, each wall's thickness reported for its shell section, and
//! `geometry.midsurface.propose` lists the walls first (read-only).
//!
//! A midsurface is part of the model (`fieldcraft_model::Midsurface`, its walls by the persistent
//! names of their faces); the geometry layer builds it (`fieldcraft_geometry::midsurface`, with
//! SolidCraft's extraction) after the defeatures and partitions and before the face merges and
//! splits, whenever the design is opened or cut again ([`super::datum::partitioned`]), so the
//! meshers, the viewport and the checks all see the surface body.

use fieldcraft_geometry::midsurface::{MidsurfaceReport, Sheet, Uncovered, Wall};
use fieldcraft_geometry::{Design, Shape};
use fieldcraft_model::Midsurface;
use serde::Deserialize;
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const MIDSURFACE: CommandSpec = CommandSpec {
    id: "geometry.midsurface",
    label: "Midsurface",
    params: r#"{"name": "Mid", "body": "Bracket" (a solid), "max_thickness"?: 4 (a length: the thickest wall looked for; default: what takes in every clear wall of the body), "walls"?: [{"a": "F1:+z", "b": "F1:-z"}] (the walls to build, each by its two faces; default: every wall that is clear), "review"?: false (true: the walls that need a decision too)} — turns a thin-walled solid into surfaces for shell meshes: one halfway through each wall, extended or trimmed to meet where walls join, as the surface body `<body>/<name>`. It takes the solid's place in the design (and that of the cells partitions cut the solid into), so mesh.shell, and any command on every body, gets the shells and not the solid too. The walls are flat (parallel or drafted) or cylindrical pairs of faces; geometry.midsurface.propose lists them and says which need a decision. Holes through a wall are kept: take small ones out first with geometry.defeature (one it can only take out virtually stays). Each face is named `mid:<a>&<b>` after its wall's faces (its pieces `…#0`, `…#1`). Kept in the model by persistent face names and built again whenever the design is opened; a wall that is gone, or thicker than `max_thickness`, is listed with the design's errors and the solid stays. The same name again replaces it. The body's mesh goes (`replaced`); sets naming the solid are `stale_sets`; face merges and splits on the solid wait until it is back, and those on the surface body apply (partitions do not cut it: geometry.face.split splits its faces). Replies `body`, `solid`, `area`, `sheets` ([{a, b, faces, place (where it lies on the surface body: bottom, top, side or end; null when curved), thickness, thinnest, thickest, draft in degrees, filled_over (the area of openings that do not go straight through that it is filled over)}]), `thicknesses` ([{thickness, geometry}]: the faces of each thickness as model.set.create takes them, one set and shell section each; a drafted wall's is its mean), `uncovered` (the solid's faces no surface stands for: [{face, reason, gap}], as the proposal lists them, or wall_not_chosen, or rim of a wall not built) and `warnings`. One undo step; geometry.midsurface.delete brings the solid back"#,
    form: Some(super::forms::MIDSURFACE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: midsurface,
};

pub const MIDSURFACE_DELETE: CommandSpec = CommandSpec {
    id: "geometry.midsurface.delete",
    label: "Delete Midsurface",
    params: r#"{"name": "Mid"} — removes a midsurface: the solid (and its partition cells) is back in the design, with its face merges and splits; the surface body's mesh goes (`replaced`), and sets naming its faces are `stale_sets`"#,
    form: Some(super::forms::MIDSURFACE_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Midsurface],
    run: delete,
};

pub const MIDSURFACE_PROPOSE: CommandSpec = CommandSpec {
    id: "geometry.midsurface.propose",
    label: "Propose Midsurface",
    params: r#"{"body": "Bracket", "max_thickness"?: 4 (a length; default: what takes in every clear wall of the body)} — lists the walls of a solid that geometry.midsurface can build (read-only): pairs of flat or cylindrical faces that face each other across material. Replies `walls` ([{a, b, thickness, thinnest, thickest, draft (degrees), area, coverage (the share of the smaller face the two overlap on), aspect (span over thickness), round, clear, notes}]: `clear` when nothing needs a decision, else `notes` say what does, in SolidCraft's words (a length without a unit is in the design's own)), `uncovered`, the faces in no wall ([{face, reason, gap}]: not_plane_or_cylinder, out_of_range (thicker than `max_thickness`), too_thin, no_overlap, too_steep, unchecked or no_facing_face), `rims` (how many faces are the thin ends of walls, which the surfaces stand for), `max_thickness` as used, and `summary`. The walls it lists, as {a, b}, are what geometry.midsurface takes as `walls`"#,
    form: Some(super::forms::MIDSURFACE_PROPOSE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: propose,
};

/// Walls this close in thickness, relative to it, are one thickness.
const SAME_THICKNESS: f64 = 1e-6; // unit-factors: relative to the thickness

/// A wall, by its two faces.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WallFaces {
    a: String,
    b: String,
}

/// What both commands are asked: the solid that `body` is, was cut from or is the midsurface of,
/// and the largest thickness, when given.
fn asked(s: &Session, p: &Value) -> Result<(String, Option<f64>)> {
    let body: String = super::req(p, "body")?;
    let max: Option<f64> = super::opt(p, "max_thickness")?;
    if max.is_some_and(|t| !(t > 0.0 && t <= fieldcraft_model::MAX_COORD)) {
        return Err(EngineError::param("max_thickness", crate::schema::ProblemKind::NotPositive));
    }
    let solid = design(s)?.source_of(&body).map(str::to_string);
    Ok((solid.ok_or_else(|| EngineError::Params(format!("the open design has no body `{}`", fieldcraft_model::short(&body))))?, max))
}

fn design(s: &Session) -> Result<&Design> {
    s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))
}

fn counted(n: usize, what: &str) -> String {
    if n == 1 { format!("1 {what}") } else { format!("{n} {what}s") }
}

fn uncovered_json(u: &[Uncovered]) -> Vec<Value> {
    u.iter().map(|u| json!({"face": u.face, "reason": u.reason, "gap": u.gap})).collect()
}

/// The sheets of `r` by thickness, thinnest first, the faces of each as `model.set.create` takes
/// them.
fn by_thickness(r: &MidsurfaceReport) -> Vec<Value> {
    let mut sheets: Vec<&Sheet> = r.sheets.iter().collect();
    sheets.sort_by(|a, b| a.thickness.total_cmp(&b.thickness));
    let mut groups: Vec<(f64, Vec<Value>)> = Vec::new();
    for sheet in sheets {
        let faces = sheet.faces.iter().map(|f| json!({"body": r.body, "face": f}));
        match groups.last_mut() {
            Some((t, group)) if sheet.thickness - *t <= SAME_THICKNESS * *t => group.extend(faces),
            _ => groups.push((sheet.thickness, faces.collect())),
        }
    }
    groups.into_iter().map(|(thickness, geometry)| json!({"thickness": thickness, "geometry": geometry})).collect()
}

/// Where each sheet of `r` lies on the surface body `surface` ("bottom", "side"; `None` for a
/// curved one), by its first face, as the forms name faces.
fn sheet_places(r: &MidsurfaceReport, surface: &Shape) -> Result<Vec<Option<&'static str>>> {
    let mesh = surface.tessellate(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * surface.size()?)?;
    let places = fieldcraft_geometry::places::face_places(&mesh, surface.faces().len());
    let place = |sheet: &Sheet| sheet.faces.first().and_then(|f| surface.face_index(f)).and_then(|i| places.get(i as usize).copied().flatten());
    Ok(r.sheets.iter().map(place).collect())
}

/// An area (mm²) to [`SIGNIFICANT`] figures, as a message says it.
fn rounded(mm2: f64) -> f64 {
    if !(mm2 > 0.0 && mm2.is_finite()) {
        return mm2;
    }
    let scale = 10f64.powi(SIGNIFICANT - 1 - libm::log10(mm2).floor() as i32);
    (mm2 * scale).round() / scale
}

/// Significant figures of the areas the warnings give.
const SIGNIFICANT: i32 = 3;

/// What the person should know of the surfaces `r` made, each sheet's wall by where it lies
/// (`places`, by sheet).
fn warnings(s: &Session, r: &MidsurfaceReport, places: &[Option<&str>]) -> Vec<String> {
    let unbuilt = r.unbuilt.iter().map(|([a, b], why)| format!("the wall between `{a}` and `{b}` has no surface of its own: {why}"));
    let filled =
        r.sheets.iter().zip(places.iter().chain(std::iter::repeat(&None))).filter(|(sheet, _)| sheet.filled_over > 0.0).map(|(sheet, place)| {
            let wall = place.map_or_else(|| "a curved wall".to_string(), |p| format!("the {p} wall"));
            format!(
                "{wall} was filled over {} of openings that do not go straight through (a boss or pocket stands there): model that part apart",
                crate::units::shown_area(s, rounded(sheet.filled_over))
            )
        });
    let notes = r.sheets.iter().flat_map(|sheet| {
        let [a, b] = &sheet.wall;
        sheet.notes.iter().map(move |n| format!("the surface between `{a}` and `{b}`: {}", crate::units::kernel_text(s, n)))
    });
    unbuilt.chain(filled).chain(notes).collect()
}

fn midsurface(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let (solid, max) = asked(s, p)?;
    let listed: Option<Vec<WallFaces>> = super::opt(p, "walls")?;
    let listed: Option<Vec<[String; 2]>> = listed.map(|w| w.into_iter().map(|w| [w.a, w.b]).collect());
    let review: bool = super::opt(p, "review")?.unwrap_or(false);
    if review && listed.is_some() {
        return Err(EngineError::invalid("review", "goes without `walls`, which names the walls to build"));
    }
    // The walls were chosen here (not named by the caller) and without `review`.
    let listed_by_default = listed.is_none() && !review;
    // The walls named by the caller: a limit does not add others, so no advice to raise it.
    let walls_given = listed.is_some();
    let (walls, max_thickness) = match (listed, max) {
        // Nothing to look for: building them finds them.
        (Some(walls), Some(max)) => (walls, max),
        (Some(walls), None) => (walls, design(s)?.walls(&solid, None)?.max_thickness),
        (None, _) => {
            let found = design(s)?.walls(&solid, max)?;
            let walls: Vec<[String; 2]> = found.walls.iter().filter(|w| review || w.clear).map(|w| w.faces.clone()).collect();
            if walls.is_empty() {
                return Err(EngineError::Params(format!(
                    "`{solid}` has no clear wall to make a surface of ({} to decide, {} in no wall: geometry.midsurface.propose says why); a larger `max_thickness` takes in thicker walls, `walls` or `review` the ones to decide",
                    counted(found.walls.len(), "wall"),
                    counted(found.uncovered.len(), "face"),
                )));
            }
            (walls, found.max_thickness)
        }
    };
    // One of that name before: its surface body may be another solid's.
    let before = s.model.midsurfaces().iter().find(|m| m.name == name).map(|m| format!("{}/{name}", m.body));
    s.model.set_midsurface(Midsurface { name: name.clone(), body: solid.clone(), walls, max_thickness })?;
    let made = format!("{solid}/{name}");
    let mut changed = vec![made.clone(), solid.clone()];
    changed.extend(before.filter(|b| *b != made));
    let reply = json!({"name": name, "body": made, "solid": solid, "max_thickness": max_thickness});
    let mut reply = super::virtual_faces::reapply(s, &[format!("midsurface {name}")], &changed, reply)?;
    let design = design(s)?;
    let surface = design.body(&made);
    let area = surface.map(|b| b.measure()).transpose()?.map(|m| m.area);
    let report = design.midsurfaces().iter().find(|r| r.body == made);
    if let (Some(r), Some(o)) = (report, reply.as_object_mut()) {
        let places = surface.map(|b| sheet_places(r, b)).transpose()?.unwrap_or_default();
        let sheet = |(s, place): (&Sheet, Option<&str>)| {
            let [a, b] = &s.wall;
            json!({"a": a, "b": b, "faces": s.faces, "place": place, "thickness": s.thickness, "thinnest": s.thinnest,
                "thickest": s.thickest, "draft": s.draft, "filled_over": s.filled_over})
        };
        o.insert("area".into(), json!(area));
        o.insert("sheets".into(), r.sheets.iter().zip(places.iter().copied().chain(std::iter::repeat(None))).map(sheet).collect());
        o.insert("thicknesses".into(), by_thickness(r).into());
        o.insert("uncovered".into(), uncovered_json(&r.uncovered).into());
        let mut said = warnings(s, r, &places);
        // A default limit drawn from the clear walls can leave a thicker wall out (a stiffened
        // plate's plate, its faces split by the stiffeners): the shells then miss that part of the
        // solid, so say so, with the thickness that takes it in.
        if max.is_none() && !walls_given {
            let out: Vec<&Uncovered> = r.uncovered.iter().filter(|u| u.reason == "out_of_range").collect();
            let nearest = out.iter().filter_map(|u| u.gap).fold(f64::INFINITY, f64::min);
            if !out.is_empty() {
                let names: Vec<&str> = out.iter().map(|u| u.face.as_str()).collect();
                said.push(format!(
                    "{} of `{solid}` ({}) {} in no surface: the wall behind {} is thicker than the {} the shells take in by default, so the shell model leaves that part of the solid out{}",
                    counted(out.len(), "face"),
                    names.join(", "),
                    if out.len() == 1 { "is" } else { "are" },
                    if out.len() == 1 { "it" } else { "them" },
                    crate::units::shown_length(s, max_thickness),
                    if nearest.is_finite() {
                        format!("; the nearest is {} thick: give `max_thickness` of at least that to take it in (geometry.midsurface.propose lists them)", shown_at_least(s, nearest))
                    } else {
                        String::new()
                    }
                ));
            }
        }
        // A wall that needs a decision is not built by default (`review` or `walls` build it): a
        // closed tube's round wall, say, leaving only its ends. Say so, as for a wall too thick.
        if listed_by_default {
            let open: Vec<&str> = r.uncovered.iter().filter(|u| u.reason == "wall_not_chosen").map(|u| u.face.as_str()).collect();
            if !open.is_empty() {
                said.push(format!(
                    "{} of `{solid}` ({}) {} in no surface: {} on a wall that needs a decision, which is built only when asked, so the shell model leaves that part of the solid out; geometry.midsurface.propose says what to decide, and `review` (or `walls`) builds it",
                    counted(open.len(), "face"),
                    open.join(", "),
                    if open.len() == 1 { "is" } else { "are" },
                    if open.len() == 1 { "it lies" } else { "they lie" },
                ));
            }
        }
        if !said.is_empty()
            && let Some(w) = o.entry("warnings").or_insert_with(|| json!([])).as_array_mut()
        {
            w.extend(said.into_iter().map(Value::from));
        }
    }
    Ok(reply)
}

/// What midsurface `name` made, for its properties: its solid and surface body, each surface's
/// place and thickness, and their area, in the display units; read from the design.
pub fn summary(s: &Session, name: &str) -> Result<Value> {
    let m = s.model.midsurfaces().iter().find(|m| m.name == name).ok_or_else(|| EngineError::Params(format!("no midsurface `{name}`")))?;
    let made = format!("{}/{name}", m.body);
    let design = design(s)?;
    let not_built = || EngineError::Params(format!("midsurface `{name}` is not built: the design's errors say why"));
    let surface = design.body(&made).ok_or_else(not_built)?;
    let r = design.midsurfaces().iter().find(|r| r.body == made).ok_or_else(not_built)?;
    let places = sheet_places(r, surface)?;
    let sheets: Vec<Value> = r.sheets.iter().zip(places).map(|(sheet, place)| json!({"place": place, "thickness": sheet.thickness})).collect();
    let mut reply = json!({"solid": m.body, "body": made, "area": surface.measure()?.area, "sheets": sheets});
    crate::units::convert_reply(MIDSURFACE.id, &mut reply, crate::units::geometry(), s.units())?;
    Ok(reply)
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?;
    let removed = s.model.remove_midsurface(name)?;
    let made = format!("{}/{name}", removed.body);
    let reply = json!({"deleted": name, "body": made, "solid": removed.body});
    super::virtual_faces::reapply(s, &[], &[made], reply)
}

/// What `geometry.midsurface.propose` replies for `params` (typed in the session's input units),
/// in the display units: read from the design, nothing journalled, undone or reported, for a
/// form's live display.
pub fn proposal(s: &Session, params: &Value) -> Result<Value> {
    let params = crate::units::geometry_params(s, MIDSURFACE_PROPOSE.id, params)?;
    let mut reply = walls(s, &params)?;
    crate::units::convert_reply(MIDSURFACE_PROPOSE.id, &mut reply, crate::units::geometry(), s.units())?;
    Ok(reply)
}

fn propose(s: &mut Session, p: &Value) -> Result<Value> {
    walls(s, p)
}

/// The proposal of `p` (in the geometry's frame).
fn walls(s: &Session, p: &Value) -> Result<Value> {
    let (solid, max) = asked(s, p)?;
    let found = design(s)?.walls(&solid, max)?;
    let wall = |w: &Wall| {
        let [a, b] = &w.faces;
        json!({
            "a": a, "b": b,
            "thickness": w.thickness, "thinnest": w.thinnest, "thickest": w.thickest, "draft": w.draft,
            "area": w.area, "coverage": w.coverage, "aspect": w.aspect,
            "round": w.round, "clear": w.clear, "notes": w.notes.iter().map(|n| crate::units::kernel_text(s, n)).collect::<Vec<_>>(),
        })
    };
    let clear = found.walls.iter().filter(|w| w.clear).count();
    let summary = format!(
        "{} on `{solid}`: {clear} clear, {} to decide; {} in no wall",
        counted(found.walls.len(), "wall"),
        found.walls.len() - clear,
        counted(found.uncovered.len(), "face")
    );
    Ok(json!({
        "body": solid,
        "max_thickness": found.max_thickness,
        "walls": found.walls.iter().map(wall).collect::<Vec<_>>(),
        "uncovered": uncovered_json(&found.uncovered),
        "rims": found.rims,
        "faces": found.faces,
        "summary": summary,
    }))
}

/// A length of the geometry (mm) to give as a limit, as the display shows it but rounded up at
/// its precision (six significant digits), so giving the number shown takes in the length itself.
fn shown_at_least(s: &Session, mm: f64) -> String {
    use fieldcraft_model::units::Quantity;
    let shown = crate::units::geometry().to_si(Quantity::Length, mm).and_then(|si| s.units().express(Quantity::Length, si));
    match shown {
        Ok(v) if v.is_finite() && v > 0.0 => {
            let step = libm::pow(10.0, libm::floor(libm::log10(v)) - 5.0);
            // The nearest at that precision, or the next one up when it is below: by more than
            // the few roundings of the conversion, so a length that is a round number stays one.
            let nearest = libm::round(v / step) * step;
            let up = if nearest < v * (1.0 - 4.0 * f64::EPSILON) { nearest + step } else { nearest };
            format!("{} {}", fieldcraft_model::units::format_number(up), s.units().symbol(Quantity::Length))
        }
        _ => crate::units::shown_length(s, mm),
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use serde_json::{Value, json};

    use super::super::datum::tests::scripted;
    use crate::Session;

    /// A tube with closed ends: its round wall needs a decision, so by default only the two
    /// ends are built; the reply says the round wall's faces are in no surface, and `review`
    /// builds it.
    #[test]
    fn a_wall_left_for_a_decision_is_named() {
        let script = json!([
            {"command": "solid.cylinder", "params": {"base": [0.0, 0.0, 0.0], "radius": 50.0, "height": 150.0, "axis": "X", "body_name": "Tank"}},
            {"command": "solid.cylinder", "params": {"base": [4.0, 0.0, 0.0], "radius": 46.0, "height": 142.0, "axis": "X", "operation": "cut", "targets": ["Tank"]}}
        ]);
        let (_d, mut s) = scripted(script.clone());
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Tank"})).unwrap();
        let said = r["warnings"].to_string();
        assert!(said.contains("needs a decision") && said.contains("review"), "{r}");
        let (_d, mut s) = scripted(script);
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Tank", "review": true})).unwrap();
        assert!(!r["warnings"].to_string().contains("needs a decision"), "{r}");
    }

    /// The limit the warning suggests is rounded up, never down: giving it takes the wall in.
    #[test]
    fn the_suggested_limit_is_rounded_up() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let shown = super::shown_at_least(&s, 100.00049);
        let v: f64 = shown.split(' ').next().unwrap().parse().unwrap();
        assert!(v >= 100.00049, "{shown}");
        assert_eq!(super::shown_at_least(&s, 5.0).split(' ').next(), Some("5"));
    }

    /// A plate 5 thick with two T stiffeners of 4: the default limit comes from the clear
    /// walls (4 mm), the plate's faces, split by the stiffeners, are no clear wall, so it is left
    /// out; the reply says so and names the thickness that takes it in, and with that the plate
    /// is in the shells.
    #[test]
    fn a_thicker_wall_left_out_by_the_default_limit_is_named() {
        let bx = |c: [f64; 3], d: [f64; 3], first: bool| {
            let mut p = json!({"corner": c, "length": d[0], "width": d[1], "height": d[2]});
            if first {
                p["body_name"] = json!("Panel");
            } else {
                p["operation"] = json!("join");
                p["targets"] = json!(["Panel"]);
            }
            json!({"command": "solid.box", "params": p})
        };
        let mut script = vec![bx([0.0, 0.0, 0.0], [300.0, 200.0, 5.0], true)];
        for y in [60.0, 140.0] {
            script.push(bx([0.0, y - 2.0, 5.0], [300.0, 4.0, 40.0], false));
            script.push(bx([0.0, y - 20.0, 45.0], [300.0, 40.0, 4.0], false));
        }
        let (_d, mut s) = scripted(Value::Array(script.clone()));
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Panel"})).unwrap();
        let said = r["warnings"].to_string();
        assert!(said.contains("in no surface") && said.contains("max_thickness"), "{r}");
        let script_again = script.clone();
        let (_d, mut s) = scripted(Value::Array(script));
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Panel", "max_thickness": 5.5})).unwrap();
        assert!(r["area"].as_f64().unwrap() > 100_000.0, "{r}");
        assert!(!r["warnings"].to_string().contains("in no surface"), "{r}");
        // Walls named by the caller: a larger limit would not add the plate, so no advice to give one.
        let (_d, mut s) = scripted(Value::Array(script_again));
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let p = s.execute("geometry.midsurface.propose", &json!({"body": "Panel"})).unwrap();
        let clear: Vec<Value> =
            p["walls"].as_array().unwrap().iter().filter(|w| w["clear"] == true).map(|w| json!({"a": w["a"], "b": w["b"]})).collect();
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Panel", "walls": clear})).unwrap();
        assert!(!r["warnings"].to_string().contains("max_thickness"), "{r}");
    }

    fn plate(thickness: f64) -> Value {
        json!([{"command": "solid.box", "params": {"length": 40, "width": 30, "height": thickness, "corner": [0, 0, 0], "body_name": "Plate"}}])
    }

    /// The prism of `profile` (in the XY plane), `length` along z.
    fn prism(name: &str, profile: Value, length: f64) -> Value {
        json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": profile, "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": length, "body_name": name}},
        ])
    }

    /// Legs 40 and 30 long outside, 2 thick, 20 wide.
    fn bracket() -> (crate::tests::TempDir, Session) {
        scripted(prism("Bracket", json!([[0, 0], [40, 0], [40, 2], [2, 2], [2, 30], [0, 30]]), 20.0))
    }

    fn bodies(s: &Session) -> Vec<&str> {
        s.design.as_deref().unwrap().bodies.iter().map(|b| b.name.as_str()).collect()
    }

    /// The least and greatest z of a body's surface.
    fn z_range(s: &Session, body: &str) -> (f64, f64) {
        let mesh = s.design.as_deref().unwrap().body(body).unwrap().tessellate(0.1).unwrap();
        mesh.positions.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p[2]), hi.max(p[2])))
    }

    fn near(v: &Value, expected: f64) -> bool {
        v.as_f64().is_some_and(|v| (v - expected).abs() <= 1e-6 * expected)
    }

    /// Per edge of the mesh of triangles, how many triangles use it.
    fn uses(s: &Session) -> BTreeMap<(u32, u32), usize> {
        let mut out = BTreeMap::new();
        for e in s.model.elements().values() {
            for k in 0..3 {
                let (a, b) = (e.nodes[k], e.nodes[(k + 1) % 3]);
                *out.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        out
    }

    /// How many triangles use each mesh edge that lies along the line `x`, `y` (millimetres).
    fn uses_along(s: &Session, x: f64, y: f64) -> Vec<usize> {
        let on = |n: &u32| {
            let p = s.model.nodes()[n].xyz;
            (p[0] - 1e-3 * x).abs() < 1e-8 && (p[1] - 1e-3 * y).abs() < 1e-8
        };
        uses(s).into_iter().filter(|((a, b), _)| on(a) && on(b)).map(|(_, n)| n).collect()
    }

    /// A 40 × 30 × 2 plate: one wall proposed, its surface 40 · 30 halfway up in the solid's
    /// place, meshed with shells on a set that the reply's faces make; undone and redone, saved
    /// and built again on open, and deleted.
    #[test]
    fn a_plate_becomes_its_middle_surface_and_comes_back() {
        let (dir, mut s) = scripted(plate(2.0));
        let p = s.execute("geometry.midsurface.propose", &json!({"body": "Plate"})).unwrap();
        assert_eq!((p["walls"].as_array().map(Vec::len), p["rims"].as_u64(), p["faces"].as_u64()), (Some(1), Some(4), Some(6)), "{p}");
        let wall = &p["walls"][0];
        assert!(wall["clear"] == true && wall["round"] == false && near(&wall["thickness"], 2.0) && near(&wall["area"], 1200.0), "{p}");
        assert_eq!(p["uncovered"], json!([]), "{p}");
        assert_eq!(bodies(&s), ["Plate"], "a proposal changes nothing");
        // The solid's mesh and a set on it go with it.
        s.execute("mesh.tet.generate", &json!({"body": "Plate", "size": 10})).unwrap();
        s.execute("model.set.create", &json!({"name": "solid", "geometry": [{"body": "Plate", "face": wall["a"]}]})).unwrap();

        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Plate"})).unwrap();
        assert_eq!((r["body"].as_str(), r["solid"].as_str()), (Some("Plate/Mid"), Some("Plate")), "{r}");
        assert_eq!(bodies(&s), ["Plate/Mid"]);
        assert!(near(&r["area"], 1200.0) && near(&r["sheets"][0]["thickness"], 2.0), "{r}");
        assert_eq!((r["replaced"][0]["body"].as_str(), &r["stale_sets"]), (Some("Plate"), &json!(["solid"])), "{r}");
        assert!(r.get("warnings").is_none() && r["uncovered"] == json!([]), "{r}");
        let (lo, hi) = z_range(&s, "Plate/Mid");
        assert!((lo - 1.0).abs() < 1e-9 && (hi - 1.0).abs() < 1e-9, "{lo} to {hi}");
        let mut faces = [wall["a"].as_str().unwrap(), wall["b"].as_str().unwrap()];
        faces.sort_unstable();
        let face = format!("mid:{}&{}", faces[0], faces[1]);
        assert_eq!(r["thicknesses"][0]["geometry"], json!([{"body": "Plate/Mid", "face": face}]), "{r}");

        // Every body meshed: the shells alone, on the set the reply's faces make.
        let m = s.execute("mesh.shell", &json!({"size": 5})).unwrap();
        s.execute("model.set.create", &json!({"name": "t2", "geometry": r["thicknesses"][0]["geometry"]})).unwrap();
        let set = s.execute("model.set.resolve", &json!({"name": "t2"})).unwrap();
        assert!(m["elements"].as_u64().unwrap() > 60 && set["elements"]["count"] == m["elements"], "{m} {set}");

        let file = dir.path().join("mid.fieldcraft");
        s.execute("file.save", &json!({"path": file.to_str().unwrap()})).unwrap();
        let mut t = Session::default();
        let opened = t.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert_eq!((t.model.midsurfaces(), bodies(&t)), (s.model.midsurfaces(), vec!["Plate/Mid"]), "{opened}");
        assert_eq!(t.model.elements(), s.model.elements());

        while !s.model.midsurfaces().is_empty() {
            s.execute("edit.undo", &json!({})).unwrap();
        }
        assert_eq!(bodies(&s), ["Plate"]);
        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(bodies(&s), ["Plate/Mid"]);

        let r = t.execute("geometry.midsurface.delete", &json!({"name": "Mid"})).unwrap();
        assert_eq!((r["replaced"][0]["body"].as_str(), &r["stale_sets"]), (Some("Plate/Mid"), &json!(["t2"])), "{r}");
        assert_eq!(bodies(&t), ["Plate"]);
        assert!(t.model.midsurfaces().is_empty() && t.model.elements().is_empty());
    }

    /// A rib in the corner of a floor and a wall (both 2 thick) meets them in joints that end at
    /// one point, which SolidCraft cannot sew: refused, naming the rib and the defeature that
    /// takes it out, after which the floor and the wall build as one sheet each.
    #[test]
    fn a_rib_in_a_corner_is_refused_with_the_way_to_build_without_it() {
        let (_dir, mut s) = scripted(json!([
            {"command": "solid.box", "params": {"length": 80, "width": 60, "height": 2, "body_name": "Tray"}},
            {"command": "solid.box", "params": {"length": 80, "width": 2, "height": 28, "corner": [0, 58, 2], "operation": "join"}},
            {"command": "solid.box", "params": {"length": 2, "width": 56, "height": 28, "corner": [39, 2, 2], "operation": "join"}},
        ]));
        let e = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Tray"})).unwrap_err().to_string();
        assert!(e.contains("the rib between `F3:") && e.contains("can't be built yet"), "{e}");
        let call: Value = serde_json::from_str(e.split("geometry.defeature ").nth(1).unwrap().split(", and build").next().unwrap()).unwrap();
        assert_eq!(call["features"], json!(["F3"]), "{e}");
        assert_eq!(bodies(&s), ["Tray"], "the solid stays");
        // The rib taken out, the floor and the wall are one sheet each, sewn at their corner:
        // a shell mesh of them has no free edges but the outline.
        s.execute("geometry.defeature", &call).unwrap();
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Tray"})).unwrap();
        assert_eq!((r["body"].as_str(), r["sheets"].as_array().map(Vec::len)), (Some("Tray/Mid"), Some(2)), "{r}");
    }

    /// An L bracket of legs 40 and 30, 2 thick and 20 wide: the two surfaces meet halfway through
    /// the corner, w (L1 + L2 - t) = 1360 in all, which times the thickness is the solid's
    /// volume; one body, one mesh across the corner.
    #[test]
    fn an_l_brackets_surfaces_meet_at_the_corner() {
        let (_dir, mut s) = bracket();
        let volume = s.design.as_deref().unwrap().body("Bracket").unwrap().measure().unwrap().volume;
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Bracket", "max_thickness": 5})).unwrap();
        assert_eq!((r["sheets"].as_array().map(Vec::len), r["thicknesses"].as_array().map(Vec::len)), (Some(2), Some(1)), "{r}");
        assert!(near(&r["area"], 1360.0), "{r}");
        assert!((r["area"].as_f64().unwrap() * 2.0 - volume).abs() < 1e-6 * volume, "{volume}");
        assert_eq!(r["uncovered"], json!([]), "{r}");
        s.execute("mesh.shell", &json!({"size": 4})).unwrap();
        // Along x = y = 1 every mesh edge has a triangle on either leg.
        let corner = uses_along(&s, 1.0, 1.0);
        assert!(corner.len() >= 4 && corner.iter().all(|n| *n == 2), "{corner:?}");
        // A face merge on the surface body applies to it, and is there after a re-open.
        let faces: Vec<Value> = r["thicknesses"][0]["geometry"].as_array().unwrap().clone();
        s.execute("geometry.faces.merge", &json!({"name": "Skin", "faces": faces})).unwrap();
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let o = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!((&o["errors"], &o["warnings"]), (&json!([]), &json!([])), "{o}");
        let faces = s.design.as_deref().unwrap().body("Bracket/Mid").unwrap().faces().iter().map(|f| f.name.clone()).collect::<Vec<_>>();
        assert_eq!(faces, ["merge:Skin"]);
    }

    /// An I beam 100 long (flanges 40 × 4, web 3 thick, 60 tall): 2 · 40 · 100 of flange and
    /// 56 · 100 of web between their middles, grouped by thickness; the three surfaces at each
    /// junction share its nodes.
    #[test]
    fn an_i_beams_thicknesses_are_told_apart_and_its_junctions_conform() {
        let profile = json!([[0, 0], [40, 0], [40, 4], [21.5, 4], [21.5, 56], [40, 56], [40, 60], [0, 60], [0, 56], [18.5, 56], [18.5, 4], [0, 4]]);
        let (_dir, mut s) = scripted(prism("Beam", profile, 100.0));
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Beam"})).unwrap();
        assert!(near(&r["area"], 13600.0), "{r}");
        let groups = r["thicknesses"].as_array().unwrap();
        assert_eq!(groups.len(), 2, "{r}");
        assert!(near(&groups[0]["thickness"], 3.0) && near(&groups[1]["thickness"], 4.0), "{r}");
        assert_eq!((groups[0]["geometry"].as_array().map(Vec::len), groups[1]["geometry"].as_array().map(Vec::len)), (Some(1), Some(4)), "{r}");
        let m = s.execute("mesh.shell", &json!({"size": 10})).unwrap();
        for y in [2.0, 58.0] {
            let junction = uses_along(&s, 20.0, y);
            assert!(junction.len() >= 8 && junction.iter().all(|n| *n == 3), "y = {y}: {junction:?}");
        }
        // One set per thickness covers the mesh.
        let mut elements = 0;
        for (name, group) in ["web", "flanges"].into_iter().zip(groups) {
            s.execute("model.set.create", &json!({"name": name, "geometry": group["geometry"]})).unwrap();
            elements += s.execute("model.set.resolve", &json!({"name": name})).unwrap()["elements"]["count"].as_u64().unwrap();
        }
        assert_eq!(Some(elements), m["elements"].as_u64());
    }

    /// A tube (radii 10 and 8, 50 long): the cylinder of radius 9.
    #[test]
    fn a_tube_becomes_the_cylinder_between_its_faces() {
        let (_dir, mut s) = scripted(json!([
            {"command": "solid.cylinder", "params": {"diameter": 20, "height": 50, "base": [0, 0, 0], "axis": "Z", "body_name": "Tube"}},
            {"command": "solid.cylinder", "params": {"diameter": 16, "height": 50, "base": [0, 0, 0], "axis": "Z", "operation": "cut", "targets": ["Tube"]}},
        ]));
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Tube", "max_thickness": 5})).unwrap();
        let expected = std::f64::consts::TAU * 9.0 * 50.0;
        assert!((r["area"].as_f64().unwrap() - expected).abs() < 2e-3 * expected, "{r}");
        assert_eq!(r["thicknesses"].as_array().map(Vec::len), Some(1), "{r}");
        assert!(near(&r["thicknesses"][0]["thickness"], 2.0), "{r}");
    }

    /// The plate made thicker in the design keeps its surface, halfway through the new wall;
    /// past the midsurface's largest thickness the solid is back and the error says which wall.
    #[test]
    fn a_thicker_wall_moves_the_surface_and_one_past_the_limit_is_an_error() {
        let (_dir, mut s) = scripted(plate(2.0));
        s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Plate", "max_thickness": 4})).unwrap();
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let redesign =
            |t: f64| std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": plate(t)}).to_string()).unwrap()).unwrap();
        redesign(3.0);
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["errors"], json!([]), "{r}");
        let (lo, hi) = z_range(&s, "Plate/Mid");
        assert!((lo - 1.5).abs() < 1e-9 && (hi - 1.5).abs() < 1e-9, "{lo} to {hi}");
        redesign(5.0);
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["errors"][0]["feature"], "midsurface Mid", "{r}");
        let why = r["errors"][0]["message"].as_str().unwrap();
        assert!(why.contains("out_of_range") && why.contains("largest thickness"), "{why}");
        assert_eq!((bodies(&s), s.model.midsurfaces().len()), (vec!["Plate"], 1));
    }

    /// The cells of a partitioned solid give their place to the surfaces, a merge on the solid
    /// waits without an error, and both are back when the midsurface goes.
    #[test]
    fn partitions_and_merges_of_the_solid_wait_for_it() {
        let (_dir, mut s) = bracket();
        let faces: Vec<String> = s
            .design
            .as_deref()
            .unwrap()
            .body("Bracket")
            .unwrap()
            .faces()
            .iter()
            .filter(|f| f.name.contains("side"))
            .map(|f| f.name.clone())
            .collect();
        // Two sides of the profile that touch.
        let face = |k: usize| json!({"body": "Bracket", "face": faces[k]});
        let merged = (1..faces.len()).any(|k| s.execute("geometry.faces.merge", &json!({"name": "Skin", "faces": [face(0), face(k)]})).is_ok());
        assert!(merged, "{faces:?}");
        super::super::datum::tests::cut_at(&mut s, &[(2, 10.0)]);
        assert_eq!(bodies(&s), ["Bracket/a", "Bracket/b"]);
        s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Bracket/a", "max_thickness": 5})).unwrap();
        let design = s.design.as_deref().unwrap();
        assert!(design.errors.is_empty(), "{:?}", design.errors);
        assert_eq!(bodies(&s), ["Bracket/Mid"]);
        // The surface body is the solid's, but no cell of it.
        assert_eq!((design.source_of("Bracket/Mid"), design.cell_source("Bracket/Mid")), (Some("Bracket"), None));
        assert_eq!(design.cell_source("Bracket/b"), Some("Bracket"));
        assert!(design.midsurface_stands_for("Bracket/b") && !design.midsurface_stands_for("Bracket/Mid"));
        // Nor is it called stale when the design is opened again.
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let o = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!((&o["errors"], &o["warnings"], &o["stale"]["references"]), (&json!([]), &json!([]), &json!([])), "{o}");
        s.execute("geometry.midsurface.delete", &json!({"name": "Mid"})).unwrap();
        let design = s.design.as_deref().unwrap();
        assert!(design.errors.is_empty(), "{:?}", design.errors);
        assert_eq!(bodies(&s), ["Bracket/a", "Bracket/b"]);
        assert!(design.body("Bracket/a").unwrap().face_index("merge:Skin").is_some());
    }

    /// The walls to build may be listed, and one left out is told; a name used again replaces its
    /// midsurface; a chunky block waits for a decision.
    #[test]
    fn walls_are_chosen_by_their_faces() {
        let (_dir, mut s) = bracket();
        let p = s.execute("geometry.midsurface.propose", &json!({"body": "Bracket", "max_thickness": 5})).unwrap();
        let long = p["walls"].as_array().unwrap().iter().find(|w| near(&w["area"], 760.0)).unwrap().clone();
        // Either face first.
        let one = json!({"name": "Mid", "body": "Bracket", "max_thickness": 5, "walls": [{"a": long["b"], "b": long["a"]}]});
        let r = s.execute("geometry.midsurface", &one).unwrap();
        assert!(near(&r["area"], 760.0), "{r}");
        let reasons: Vec<&str> = r["uncovered"].as_array().unwrap().iter().filter_map(|u| u["reason"].as_str()).collect();
        assert_eq!(reasons.iter().filter(|r| **r == "wall_not_chosen").count(), 2, "{r}");
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Bracket/Mid", "max_thickness": 5})).unwrap();
        assert!(near(&r["area"], 1360.0) && s.model.midsurfaces().len() == 1, "{r}");

        let (_dir, mut s) = scripted(plate(20.0));
        let refused = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Plate", "max_thickness": 25})).unwrap_err();
        assert!(refused.to_string().contains("1 wall to decide"), "{refused}");
        let p = s.execute("geometry.midsurface.propose", &json!({"body": "Plate", "max_thickness": 25})).unwrap();
        assert!(p["walls"][0]["clear"] == false && p["walls"][0]["notes"][0].as_str().unwrap().contains("chunky"), "{p}");
        let r = s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Plate", "max_thickness": 25, "review": true})).unwrap();
        assert!(near(&r["area"], 1200.0) && near(&r["sheets"][0]["thickness"], 20.0), "{r}");
        assert!(r["warnings"][0].as_str().unwrap().contains("chunky"), "{r}");
    }

    /// The form's quiet proposal is the command's reply in the display units, and leaves no trace.
    #[test]
    fn the_quiet_proposal_is_the_commands_reply() {
        let (_dir, mut s) = scripted(plate(2.0));
        s.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        let before = (s.revision(), s.journal.len(), s.undo_depth());
        let quiet = super::proposal(&s, &json!({"body": "Plate"})).unwrap();
        assert_eq!(before, (s.revision(), s.journal.len(), s.undo_depth()));
        let reply = s.execute("geometry.midsurface.propose", &json!({"body": "Plate"})).unwrap();
        for key in ["walls", "uncovered", "max_thickness", "summary", "units"] {
            assert_eq!(quiet[key], reply[key], "{key}");
        }
        assert!(near(&quiet["walls"][0]["thickness"], 2.0 / 25.4) && quiet["units"]["length"] == "in", "{quiet}");
    }

    /// A built midsurface's summary names each surface by where it lies, with its thickness and
    /// the area, in the display units.
    #[test]
    fn a_midsurface_sums_up_its_surfaces() {
        let (_dir, mut s) = bracket();
        s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Bracket", "max_thickness": 5})).unwrap();
        let r = super::summary(&s, "Mid").unwrap();
        assert_eq!((r["solid"].as_str(), r["body"].as_str()), (Some("Bracket"), Some("Bracket/Mid")), "{r}");
        assert!(near(&r["area"], 1360.0) && r["sheets"].as_array().map(Vec::len) == Some(2), "{r}");
        assert!(r["sheets"].as_array().unwrap().iter().all(|w| near(&w["thickness"], 2.0) && w["place"].is_string()), "{r}");
        assert!(super::summary(&s, "Nope").is_err());
        assert!((super::rounded(28.0412) - 28.0).abs() < 1e-9 && (super::rounded(4768.0) - 4770.0).abs() < 1e-9);
    }

    /// SolidCraft's notes write lengths in the geometry's units: shown in the display's.
    #[test]
    fn notes_are_shown_in_the_display_units() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        for (note, shown) in [
            ("spans about 2.0 times its thickness (25.400 mm), below 5.0", "spans about 2.0 times its thickness (1 in), below 5.0"),
            ("they share 645.16 mm² of it", "they share 1 in² of it"),
            ("25.4 to 50.8 mm thick, mean 38.1 mm", "1 in to 2 in thick, mean 1.5 in"),
            ("3 to decide, mm, 4 mmx, 5 mm³ and `F1:+z`", "3 to decide, mm, 4 mmx, 5 mm³ and `F1:+z`"),
        ] {
            assert_eq!(crate::units::kernel_text(&s, note), shown);
        }
        let (_dir, mut s) = scripted(plate(20.0));
        s.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        let p = s.execute("geometry.midsurface.propose", &json!({"body": "Plate", "max_thickness": 1})).unwrap();
        let note = p["walls"][0]["notes"][0].as_str().unwrap();
        assert!(note.contains("chunky") && note.contains(" in)") && !note.contains("mm"), "{p}");
        assert!(near(&p["max_thickness"], 1.0) && near(&p["walls"][0]["thickness"], 20.0 / 25.4), "{p}");
    }

    /// Bad names, bodies, walls and limits are refused and leave the model and design as they were.
    #[test]
    fn bad_midsurfaces_are_refused() {
        let (_dir, mut s) = bracket();
        let face = s.design.as_deref().unwrap().body("Bracket").unwrap().faces()[0].name.clone();
        for p in [
            json!({"name": "Mid", "body": "Nope"}),
            json!({"name": "a", "body": "Bracket"}),
            json!({"name": "b7", "body": "Bracket"}),
            json!({"name": "no good", "body": "Bracket"}),
            json!({"name": "Mid", "body": "Bracket", "max_thickness": 0}),
            json!({"name": "Mid", "body": "Bracket", "max_thickness": -1}),
            json!({"name": "Mid", "body": "Bracket", "max_thickness": 1e300}),
            json!({"name": "Mid", "body": "Bracket", "max_thickness": 1e-9}),
            json!({"name": "Mid", "body": "Bracket", "walls": []}),
            json!({"name": "Mid", "body": "Bracket", "walls": [{"a": face}]}),
            json!({"name": "Mid", "body": "Bracket", "walls": [{"a": face, "b": face}]}),
            json!({"name": "Mid", "body": "Bracket", "walls": [{"a": face, "b": "F99:top"}]}),
            json!({"name": "Mid", "body": "Bracket", "walls": [{"a": face, "b": ""}], "review": true}),
            json!({"name": "Mid", "body": "Bracket", "walls": "all"}),
        ] {
            assert!(s.execute("geometry.midsurface", &p).is_err(), "{p}");
            assert!(s.model.midsurfaces().is_empty() && bodies(&s) == ["Bracket"], "{p}");
        }
        assert!(s.execute("geometry.midsurface.propose", &json!({"body": "Nope"})).is_err());
        assert!(s.execute("geometry.midsurface.delete", &json!({"name": "Mid"})).is_err());
        // A surface body has no walls.
        s.execute("geometry.midsurface", &json!({"name": "Mid", "body": "Bracket", "max_thickness": 5})).unwrap();
        s.execute("geometry.midsurface.delete", &json!({"name": "Mid"})).unwrap();
        assert_eq!(bodies(&s), ["Bracket"]);
    }
}
