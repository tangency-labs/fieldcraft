//! What the viewport hides: `view.hide`, `view.show`, `view.isolate` and `view.show_all`.
//!
//! The hidden items (bodies, imported surfaces, datums, boundary conditions, loads, reference
//! points, couplings) are view state ([`fieldcraft_io::View`]): saved with the model and marking
//! it unsaved, but not a definition, so they are neither journalled nor undone and they leave
//! results current. A hidden item is not drawn, so it cannot be picked either. An item that goes
//! away (deleted, or a body cut into cells) is forgotten.

use std::collections::BTreeSet;

use fieldcraft_io::{Item, ItemKind, MAX_HIDDEN};
use serde_json::Value;

use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const HIDE: CommandSpec = CommandSpec {
    id: "view.hide",
    label: "Hide",
    params: concat!(
        r#"{"items": [{"kind": "body" | "surface" | "datum" | "boundary_condition" | "load" | "reference_point" | "coupling", "name": "Sym"}]}"#,
        " — hides the items in the viewport (and from picking); view state, saved with the model"
    ),
    form: Some(super::forms::VIEW_ITEMS),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, p| change(s, p, Change::Hide),
};

pub const SHOW: CommandSpec = CommandSpec {
    id: "view.show",
    label: "Show",
    params: concat!(
        r#"{"items": [{"kind": "body" | "surface" | "datum" | "boundary_condition" | "load" | "reference_point" | "coupling", "name": "Sym"}]}"#,
        " — shows hidden items again"
    ),
    form: Some(super::forms::VIEW_ITEMS),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, p| change(s, p, Change::Show),
};

pub const ISOLATE: CommandSpec = CommandSpec {
    id: "view.isolate",
    label: "Isolate",
    params: concat!(
        r#"{"items": [{"kind": "body" | "surface" | "datum" | "boundary_condition" | "load" | "reference_point" | "coupling", "name": "Sym"}]}"#,
        " — shows only these items: every other one is hidden (view.show_all brings them back)"
    ),
    form: Some(super::forms::VIEW_ITEMS),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, p| change(s, p, Change::Isolate),
};

pub const SHOW_ALL: CommandSpec = CommandSpec {
    id: "view.show_all",
    label: "Show All",
    params: "{}",
    form: Some(&[]),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, _| {
        s.view.hidden.clear();
        Ok(Value::Null)
    },
};

pub const WIREFRAME: CommandSpec = CommandSpec {
    id: "view.wireframe",
    label: "Wireframe Bodies",
    params: concat!(
        r#"{"bodies": ["Bracket"], "on"?: true}"#,
        " — draws these bodies' meshes as their element edges only (`on` false: shaded again), in every display style,",
        " while the other bodies stay shaded, so what lies behind them is seen. View state: not saved, no edit"
    ),
    form: Some(super::forms::VIEW_WIREFRAME),
    kind: CommandKind::Session,
    requires: &[],
    run: wireframe,
};

fn wireframe(s: &mut Session, p: &Value) -> Result<Value> {
    let bodies: Vec<String> = super::req(p, "bodies")?;
    let on = p.get("on").map_or(Ok(true), |v| v.as_bool().ok_or_else(|| EngineError::Params("`on` must be true or false".into())))?;
    if bodies.len() > MAX_HIDDEN {
        return Err(EngineError::Params(format!("at most {MAX_HIDDEN} bodies")));
    }
    let known: BTreeSet<String> = names(s, ItemKind::Body).into_iter().collect();
    if let Some(b) = bodies.iter().find(|b| !known.contains(*b)) {
        return Err(EngineError::Params(format!("no body `{}`", b.chars().take(100).collect::<String>())));
    }
    for b in bodies {
        if on {
            s.wireframe.insert(b);
        } else {
            s.wireframe.remove(&b);
        }
    }
    Ok(Value::Null)
}

pub const SECTION: CommandSpec = CommandSpec {
    id: "view.section",
    label: "Section View",
    params: concat!(
        r#"{"plane": "x" | "y" | "z", "at"?: 12.5 (along the axis; default the middle of the mesh, or of the model drawn), "flip"?: false} | "#,
        r#"{"origin": [x, y, z], "normal": [nx, ny, nz]} | {"off": true}"#,
        " — cuts the viewport and pictures by a plane: what lies on the side the normal points to (+X, +Y or +Z, or the other with",
        " `flip`) is taken away, and the cut is closed: the mesh's solid elements are sliced on the plane, a contour plot's field",
        " interpolated onto it, and the design's bodies drawn as faces capped in their colours; `off` draws the model whole.",
        " View state: not saved, no edit. Replies the plane (origin and unit normal)"
    ),
    form: Some(super::forms::VIEW_SECTION),
    kind: CommandKind::Session,
    requires: &[],
    run: section,
};

pub const STYLE: CommandSpec = CommandSpec {
    id: "view.style",
    label: "Display Style",
    params: r#"{"style": "shaded_edges" | "shaded" | "wireframe"} — how pictures (MCP screenshots, view.image.save headless, fieldcraft-cli snapshot) draw the model: shaded with element edges (the default), shaded without them, or element edges only. View state: not saved, no edit"#,
    form: Some(super::forms::VIEW_STYLE),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, p| {
        let style: crate::view::Style = super::req(p, "style")?;
        s.style = style;
        Ok(serde_json::json!({ "style": style }))
    },
};

fn section(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_render::Vec3;
    use fieldcraft_render::section::Plane;
    let o = p.as_object().ok_or_else(|| EngineError::Params("an object: {plane, at?, flip?}, {origin, normal} or {off: true}".into()))?;
    if let Some(k) = o.keys().find(|k| !matches!(k.as_str(), "plane" | "at" | "flip" | "origin" | "normal" | "off")) {
        return Err(EngineError::Params(format!(
            "unknown field `{}` (plane, at, flip, origin, normal, off)",
            k.chars().take(40).collect::<String>()
        )));
    }
    if o.get("off").and_then(Value::as_bool) == Some(true) {
        s.section = None;
        return Ok(serde_json::json!({ "off": true }));
    }
    // Lengths arrive in SI (the command's frame converts them from the display units by its
    // form) and the reply's origin goes back the same way (`units::REPLIES`).
    let triple = |key: &str| -> Result<Option<[f64; 3]>> {
        let Some(v) = o.get(key).filter(|v| !v.is_null()) else { return Ok(None) };
        let a: [f64; 3] = serde_json::from_value(v.clone()).map_err(|_| EngineError::Params(format!("`{key}` must be [x, y, z]")))?;
        if a.iter().any(|x| !x.is_finite() || x.abs() > crate::view::MAX_SECTION) {
            return Err(EngineError::Params(format!("`{key}` must be finite numbers within ±{}", crate::view::MAX_SECTION)));
        }
        Ok(Some(a))
    };
    let plane = if let Some(axis) = o.get("plane").filter(|v| !v.is_null()) {
        let axis = axis.as_str().and_then(|a| ["x", "y", "z"].iter().position(|n| n.eq_ignore_ascii_case(a.trim())));
        let axis = axis.ok_or_else(|| EngineError::Params("`plane` must be x, y or z".into()))?;
        let at = match o.get("at").filter(|v| !v.is_null()) {
            Some(v) => {
                Some(v.as_f64().filter(|x| x.abs() <= crate::view::MAX_SECTION).ok_or_else(|| EngineError::Params("`at` must be a number".into()))?)
            }
            None => None,
        };
        let flip = o.get("flip").and_then(Value::as_bool).unwrap_or(false);
        let unit = [Vec3::X, Vec3::Y, Vec3::Z].get(axis).copied().unwrap_or(Vec3::Z);
        let bounds = crate::view::section_bounds(&crate::view::display(s).0);
        crate::view::axis_section(bounds, unit, at, flip)
    } else {
        let (Some(origin), Some(normal)) = (triple("origin")?, triple("normal")?) else {
            return Err(EngineError::Params("give one of `plane` (x, y or z), `origin` and `normal`, or `off`".into()));
        };
        Plane::new(Vec3::from(origin), Vec3::from(normal))
    };
    let plane = plane.ok_or_else(|| EngineError::Params("the section plane needs a normal that is not zero".into()))?;
    let o = plane.origin;
    let reply = serde_json::json!({
        "origin": [o.x, o.y, o.z],
        "normal": [plane.normal.x, plane.normal.y, plane.normal.z],
    });
    s.section = Some(plane);
    Ok(reply)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Change {
    Hide,
    Show,
    Isolate,
}

/// Every item of `kind` the session has, by name.
pub(crate) fn names(s: &Session, kind: ItemKind) -> Vec<String> {
    let m = &s.model;
    match kind {
        ItemKind::Body => s.design.iter().flat_map(|d| d.bodies.iter().map(|b| b.name.clone())).collect(),
        ItemKind::Surface => s.surfaces.iter().map(|x| x.name.clone()).collect(),
        ItemKind::Datum => m.datums().keys().cloned().collect(),
        ItemKind::BoundaryCondition => m.boundary_conditions().keys().cloned().collect(),
        ItemKind::Load => m.loads().keys().cloned().collect(),
        ItemKind::ReferencePoint => m.reference_points().keys().cloned().collect(),
        ItemKind::Coupling => m.couplings().keys().cloned().collect(),
    }
}

fn exists(s: &Session, item: &Item) -> bool {
    let m = &s.model;
    match item.kind {
        ItemKind::Body => s.design.as_ref().is_some_and(|d| d.body(&item.name).is_some()),
        ItemKind::Surface => s.surfaces.iter().any(|x| x.name == item.name),
        ItemKind::Datum => m.datum(&item.name).is_some(),
        ItemKind::BoundaryCondition => m.boundary_conditions().contains_key(&item.name),
        ItemKind::Load => m.loads().contains_key(&item.name),
        ItemKind::ReferencePoint => m.reference_points().contains_key(&item.name),
        ItemKind::Coupling => m.couplings().contains_key(&item.name),
    }
}

/// Forget hidden items and wireframe bodies the session no longer has.
pub(crate) fn forget_missing(s: &mut Session) {
    let bodies: BTreeSet<String> = names(s, ItemKind::Body).into_iter().collect();
    s.wireframe.retain(|b| bodies.contains(b));
    if s.view.hidden.is_empty() {
        return;
    }
    let gone: Vec<Item> = s.view.hidden.iter().filter(|i| !exists(s, i)).cloned().collect();
    for i in gone {
        s.view.hidden.remove(&i);
    }
}

impl Session {
    /// Visible symbols for the analysis setup, or those used by the given results step. `bodies`
    /// names the surfaces `display` draws, in order: a support or load whose set is not on the
    /// mesh yet is drawn on the set's faces of those bodies.
    pub fn glyphs(&self, display: &fieldcraft_render::DisplayMesh, step: Option<&str>, bodies: &[&str]) -> fieldcraft_render::glyphs::Glyphs {
        use fieldcraft_model::Procedure;
        use fieldcraft_model::{Entity, GeometryRef};
        use fieldcraft_render::glyphs::Definition;
        use fieldcraft_render::glyphs::{Located, Place};
        let step = step.map(|name| self.model.step(name));
        let frequency = matches!(step, Some(Some(s)) if matches!(s.procedure, Procedure::Frequency { .. }));
        // Each drawn CAD body's face names, by face tag; an imported surface's faces are named by
        // their tags, read from the reference (never enumerated: a file can declare any count).
        let faces: Vec<Option<Vec<String>>> = bodies
            .iter()
            .map(|b| self.design.as_deref().and_then(|d| d.body(b)).map(|shape| shape.faces().iter().map(|f| f.name.clone()).collect()))
            .collect();
        // The bodies whose nodes will rotate: those a shell or beam section is on.
        let rotating: std::collections::BTreeSet<&str> = self
            .model
            .sections()
            .values()
            .filter(|sec| matches!(sec.kind, fieldcraft_model::SectionKind::Shell { .. } | fieldcraft_model::SectionKind::Beam { .. }))
            .filter_map(|sec| self.model.set(&sec.set))
            .flat_map(|set| set.geometry.iter().map(|g| g.body.as_str()))
            .collect();
        // A body's edges and vertices, looked up once each, only for sets that name them.
        type Wires = (Vec<fieldcraft_geometry::Edge>, Vec<fieldcraft_geometry::Vertex>);
        let wires: std::cell::RefCell<std::collections::BTreeMap<String, Option<Wires>>> = std::cell::RefCell::default();
        // Every edge or vertex of the body `g` selects (an edge's `~k` pieces too).
        let wire = |g: &GeometryRef| -> Vec<Place> {
            let mut cache = wires.borrow_mut();
            let found = cache.entry(g.body.clone()).or_insert_with(|| {
                let shape = self.design.as_deref()?.body(&g.body)?;
                Some((shape.edges().ok()?, shape.vertices().ok()?))
            });
            let Some((edges, vertices)) = found.as_ref() else { return Vec::new() };
            let at = |p: [f64; 3]| fieldcraft_render::Vec3::from(crate::units::geometry_point(p));
            let tag = |entity: Entity| GeometryRef { body: g.body.clone(), entity };
            match &g.entity {
                Entity::Edge(_) => edges
                    .iter()
                    .filter(|e| g.selects(&tag(Entity::Edge(e.name.clone()))))
                    .map(|e| Place::Edge(e.points.iter().map(|p| at(*p)).collect()))
                    .collect(),
                _ => vertices.iter().filter(|v| g.selects(&tag(Entity::Vertex(v.name.clone())))).map(|v| Place::Point(at(v.point))).collect(),
            }
        };
        let locate = |g: &GeometryRef| -> Located {
            let Some(i) = bodies.iter().position(|b| *b == g.body) else { return Located::default() };
            let Ok(surface) = u32::try_from(i) else { return Located::default() };
            let places = match &g.entity {
                Entity::Body => vec![Place::Body(surface)],
                Entity::Face(name) => match faces.get(i) {
                    // Every face the reference selects: a face split into `#k` pieces is all of them.
                    Some(Some(names)) => names
                        .iter()
                        .enumerate()
                        .filter(|(_, f)| g.selects(&GeometryRef { body: g.body.clone(), entity: Entity::Face((*f).clone()) }))
                        .filter_map(|(k, _)| Some(Place::Face { surface, face: u32::try_from(k).ok()? }))
                        .collect(),
                    _ => name.parse::<u32>().map(|face| vec![Place::Face { surface, face }]).unwrap_or_default(),
                },
                Entity::Edge(_) | Entity::Vertex(_) => wire(g),
            };
            Located { places, rotates: rotating.contains(g.body.as_str()) }
        };
        fieldcraft_render::glyphs::Glyphs::from_display_on_geometry(
            &self.model,
            display,
            &|definition, name| {
                let (kind, used) = match definition {
                    Definition::BoundaryCondition => {
                        (ItemKind::BoundaryCondition, step.map(|s| s.is_some_and(|s| s.boundary_conditions.contains(name))))
                    }
                    Definition::Load => (ItemKind::Load, step.map(|s| !frequency && s.is_some_and(|s| s.loads.contains(name)))),
                    Definition::ReferencePoint => (ItemKind::ReferencePoint, None),
                    Definition::Coupling => (ItemKind::Coupling, None),
                    Definition::Step => return step.is_some_and(|s| s.is_none_or(|s| s.name != name)),
                    Definition::Contact | Definition::Tie => return false,
                };
                used == Some(false) || self.view.is_hidden(kind, name)
            },
            Some(&locate),
        )
    }

    /// The elements of the bodies the view hides: hiding a body hides its mesh and its results.
    pub fn hidden_elements(&self) -> std::collections::BTreeSet<u32> {
        self.view.hidden.iter().filter(|i| i.kind == ItemKind::Body).flat_map(|i| self.model.body_elements(&i.name)).collect()
    }

    /// The elements of the bodies the view draws as wireframe (and does not hide).
    pub fn wire_elements(&self) -> std::collections::BTreeSet<u32> {
        self.wireframe.iter().filter(|b| !self.view.is_hidden(ItemKind::Body, b)).flat_map(|b| self.model.body_elements(b)).collect()
    }

    /// Whether the view shows item `name` of `kind`.
    pub fn shows(&self, kind: ItemKind, name: &str) -> bool {
        !self.view.is_hidden(kind, name)
    }
}

fn change(s: &mut Session, p: &Value, how: Change) -> Result<Value> {
    let items: Vec<Item> = super::req(p, "items")?;
    if items.len() > MAX_HIDDEN {
        return Err(EngineError::Params(format!("at most {MAX_HIDDEN} items")));
    }
    if let Some(i) = items.iter().find(|i| !exists(s, i)) {
        let kind = serde_json::to_value(i.kind).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
        return Err(EngineError::Params(format!("no {} `{}`", kind.replace('_', " "), i.name.chars().take(100).collect::<String>())));
    }
    match how {
        Change::Hide => s.view.hidden.extend(items),
        Change::Show => {
            for i in &items {
                s.view.hidden.remove(i);
            }
        }
        Change::Isolate => {
            let keep: BTreeSet<Item> = items.into_iter().collect();
            let all = ItemKind::ALL.into_iter().flat_map(|kind| names(s, kind).into_iter().map(move |name| Item { kind, name }));
            let rest: BTreeSet<Item> = all.filter(|i| !keep.contains(i)).take(MAX_HIDDEN).collect();
            s.view.hidden = rest;
        }
    }
    Ok(Value::Null)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;
    use crate::cmd::datum::tests::plate;

    fn item(kind: ItemKind, name: &str) -> Value {
        json!({"kind": kind, "name": name})
    }

    /// #1177: a meshed body drawn as wireframe is view state like the display style (not saved,
    /// no edit): its elements give edges, marked wire and drawn in every style, and no faces.
    #[test]
    fn a_body_drawn_as_wireframe_is_unsaved_view_state() {
        use crate::view::{Palette, Show, Style, build, display};
        let (mut s, dir) = plate();
        let body = names(&s, ItemKind::Body).remove(0);
        s.execute("mesh.tet.generate", &json!({"body": body, "size": 10})).unwrap();
        let file = dir.join("wire.fieldcraft");
        s.execute("file.save_as", &json!({"path": file.to_str().unwrap()})).unwrap();
        let (journal, revision) = (s.journal.len(), s.revision());
        let shaded = display(&s).0;
        assert!(!shaded.tris.is_empty() && shaded.edges.iter().all(|e| !e.wire));

        s.execute("view.wireframe", &json!({"bodies": [body]})).unwrap();
        // Not saved: the file and the format stay as they are, the model clean.
        assert!(!s.is_dirty());
        assert_eq!((s.journal.len(), s.revision()), (journal, revision));
        let wire = display(&s).0;
        assert!(wire.tris.iter().all(|t| t.wire) && !wire.edges.is_empty() && wire.edges.iter().all(|e| e.wire));
        assert_eq!(wire.nodes.len(), shaded.nodes.len());
        // Its faces are all still there, marked: a results plot over this display colours them as
        // it did, so contours on a wireframe body are unchanged.
        assert_eq!(wire.tris.len(), shaded.tris.len());
        // Its edges are drawn even in the shaded style, which draws no other element edge.
        let p = Palette::LIGHT;
        let lines = build(&wire, Style::Shaded, Show { geometry: false, ..Show::DEFAULT }, &p).lines;
        assert_eq!(lines.len(), wire.edges.len());
        assert!(lines.iter().all(|l| l.color == p.hex));
        assert!(build(&shaded, Style::Shaded, Show { geometry: false, ..Show::DEFAULT }, &p).lines.is_empty());
        // With the geometry shown, its faces stay hidden behind the wire mesh: nothing is filled.
        assert!(build(&wire, Style::ShadedEdges, Show::DEFAULT, &p).tris.is_empty());
        // A section through it closes no cap over the wire body (it would hide what lies behind);
        // through the shaded body it does.
        let mid = wire.bounds.min + (wire.bounds.max - wire.bounds.min) * 0.5;
        let plane = fieldcraft_render::section::Plane::new(mid, fieldcraft_render::Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let caps = |s: &Session, d: &fieldcraft_render::DisplayMesh| {
            let mut scene = build(d, Style::ShadedEdges, Show { geometry: false, ..Show::DEFAULT }, &p);
            crate::view::cut_scene(&mut scene, s, d, Show { geometry: false, ..Show::DEFAULT }, &plane, None, &p);
            scene.tris.len()
        };
        assert_eq!(caps(&s, &wire), 0);
        s.execute("view.wireframe", &json!({"bodies": [body], "on": false})).unwrap();
        assert!(caps(&s, &shaded) > 0);
        s.execute("view.wireframe", &json!({"bodies": [body]})).unwrap();

        // Not kept by the file: opened again, the body is shaded; `on: false` draws it shaded too.
        s.execute("file.save", &json!({})).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert!(t.wireframe.is_empty() && t.view.is_empty() && display(&t).0 == shaded);
        s.execute("view.wireframe", &json!({"bodies": [body], "on": false})).unwrap();
        assert!(s.wireframe.is_empty() && display(&s).0 == shaded);

        // Undo takes away a body made after it was drawn as wireframe: the name is forgotten.
        let bodies = names(&t, ItemKind::Body).len();
        t.execute("geometry.datum", &json!({"name": "Cut", "by": {"type": "offset", "plane": "yz", "offset": 15}})).unwrap();
        t.execute("geometry.partition", &json!({"name": "Halves", "datum": "Cut"})).unwrap();
        let cells = names(&t, ItemKind::Body);
        assert!(cells.len() > bodies, "{cells:?}");
        t.execute("view.wireframe", &json!({"bodies": [cells[0]]})).unwrap();
        t.execute("edit.undo", &json!({})).unwrap();
        assert!(!names(&t, ItemKind::Body).contains(&cells[0]) && t.wireframe.is_empty(), "{:?}", t.wireframe);

        // Refused: a body there is not, `on` not a bool.
        for bad in [json!({"bodies": ["Nope"]}), json!({"bodies": [body], "on": "yes"}), json!({"bodies": "x"})] {
            assert!(t.execute("view.wireframe", &bad).is_err(), "{bad}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hiding_is_saved_view_state_not_an_edit() {
        let (mut s, dir) = plate();
        s.execute("geometry.datum", &json!({"name": "Sym", "by": {"type": "offset", "plane": "zx"}})).unwrap();
        s.execute("geometry.datum.point", &json!({"name": "P", "by": {"type": "coordinates", "point": [1, 2, 3]}})).unwrap();
        let file = dir.join("hide.fieldcraft");
        s.execute("file.save_as", &json!({"path": file.to_str().unwrap()})).unwrap();
        let (journal, revision) = (s.journal.len(), s.revision());
        assert!(!s.is_dirty());

        s.execute("view.hide", &json!({"items": [item(ItemKind::Datum, "Sym")]})).unwrap();
        assert_eq!(s.view.hidden.iter().collect::<Vec<_>>(), [&Item { kind: ItemKind::Datum, name: "Sym".into() }]);
        // Unsaved, but no edit: nothing journalled, the revision (and so any result) unchanged.
        assert!(s.is_dirty());
        assert_eq!((s.journal.len(), s.revision()), (journal, revision));
        // Showing it again is back to the saved state.
        s.execute("view.show", &json!({"items": [item(ItemKind::Datum, "Sym")]})).unwrap();
        assert!(!s.is_dirty());

        // Hidden state survives save and open.
        s.execute("view.hide", &json!({"items": [item(ItemKind::Datum, "Sym")]})).unwrap();
        s.execute("file.save", &json!({})).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert!(t.view.is_hidden(ItemKind::Datum, "Sym") && !t.view.is_hidden(ItemKind::Datum, "P"));
        assert!(!t.is_dirty());

        // Isolate hides every other item; show_all brings them back.
        let body = names(&t, ItemKind::Body).remove(0);
        t.execute("view.isolate", &json!({"items": [item(ItemKind::Datum, "P")]})).unwrap();
        assert!(t.view.is_hidden(ItemKind::Body, &body) && t.view.is_hidden(ItemKind::Datum, "Sym") && !t.view.is_hidden(ItemKind::Datum, "P"));
        t.execute("view.show_all", &json!({})).unwrap();
        assert!(t.view.is_empty());

        // An item deleted is forgotten.
        t.execute("view.hide", &json!({"items": [item(ItemKind::Datum, "P")]})).unwrap();
        t.execute("geometry.datum.delete", &json!({"name": "P"})).unwrap();
        assert!(t.view.is_empty());

        // Unknown items and hostile parameters change nothing.
        for p in [json!({}), json!({"items": "x"}), json!({"items": [item(ItemKind::Load, "Nope")]}), json!({"items": [{"kind": "x", "name": "A"}]})]
        {
            assert!(t.execute("view.hide", &p).is_err(), "{p}");
        }
        assert!(t.view.is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
