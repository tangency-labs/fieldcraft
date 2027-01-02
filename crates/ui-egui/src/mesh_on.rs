//! Select by geometry: the mesh entities on a picked body, face, edge or vertex.
//!
//! With the Select bar's On geometry filter set and a mesh kind picked, a click (or a box) picks
//! geometry of the chosen kind ([`crate::selection::tools::Tool::on_geometry`]: bodies, faces or
//! edges) and selects the mesh entities of the picked kind on it: nodes, elements, element faces
//! or element edges. The menus' Select Mesh on This does the same for one body or face. Both run
//! `mesh.on_geometry`, which finds them through the geometry tags the meshers write, as a set of
//! that geometry resolves; Shift adds and Cmd or Ctrl toggles, as other picks do.

use fieldcraft_model::{ElementEdge, ElementFace, GeometryRef};
use serde_json::{Value, json};

use crate::ModelApp;
use crate::selection::{Filter, Item, Mode};

/// The `kind` of `mesh.on_geometry` that finds the mesh entities `filter` picks (`None` for a
/// geometry kind).
pub fn kind(filter: Filter) -> Option<&'static str> {
    match filter {
        Filter::Nodes => Some("nodes"),
        Filter::Elements => Some("elements"),
        Filter::ElementFaces => Some("faces"),
        Filter::ElementEdges => Some("edges"),
        Filter::Bodies | Filter::Faces | Filter::Edges | Filter::Vertices | Filter::BeamEnds => None,
    }
}

/// The items listed in a `mesh.on_geometry` reply (its list under its `kind`).
pub fn items_of_reply(v: &Value) -> Vec<Item> {
    let Some(kind) = v.get("kind").and_then(Value::as_str) else { return Vec::new() };
    let list = v.get(kind).and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
    let label = |x: &Value| x.as_u64().and_then(|l| u32::try_from(l).ok());
    match kind {
        "nodes" => list.iter().filter_map(label).map(Item::Node).collect(),
        "elements" => list.iter().filter_map(label).map(Item::Element).collect(),
        "faces" => list.iter().filter_map(|f| serde_json::from_value::<ElementFace>(f.clone()).ok()).map(Item::Face).collect(),
        "edges" => list.iter().filter_map(|e| serde_json::from_value::<ElementEdge>(e.clone()).ok()).map(Item::Edge).collect(),
        _ => Vec::new(),
    }
}

/// Whether a `mesh.on_geometry` reply listed only the first of what it found.
fn capped_reply(v: &Value) -> bool {
    v.get("capped").and_then(Value::as_bool) == Some(true)
}

/// The mesh kind Select Mesh on This selects on `on`: the filter's when it is a mesh kind, else
/// the geometry's counterpart (a body's elements, a face's element faces, an edge's element
/// edges, a vertex's nodes).
pub fn kind_on(filter: Filter, on: &GeometryRef) -> Filter {
    if filter.geometry() { Filter::of(&Item::Geometry(on.clone())).counterpart() } else { filter }
}

impl ModelApp {
    /// The kind a click or a box picks: the geometry kind of Select on geometry while the filter
    /// is a mesh kind, else the filter's own.
    pub fn pick_filter(&self) -> Filter {
        self.pick.tool.picks(self.pick.filter)
    }

    /// The mesh entities `filter` picks on the geometry among `picked` (`mesh.on_geometry`), and
    /// whether the reply listed only the first of them (its `capped`); an error in words when
    /// there are none, or the geometry is not on the mesh.
    pub fn mesh_on(&mut self, picked: Vec<Item>, filter: Filter) -> Result<(Vec<Item>, bool), String> {
        let kind = kind(filter).ok_or("pick nodes, elements, element faces or element edges on geometry")?;
        let geometry: Vec<GeometryRef> = picked.into_iter().filter_map(|i| if let Item::Geometry(g) = i { Some(g) } else { None }).collect();
        let Some(first) = geometry.first() else { return Ok((Vec::new(), false)) };
        let on = if geometry.len() == 1 { self.item_words(&Item::Geometry(first.clone())) } else { format!("the {} picked", geometry.len()) };
        // A read of the mesh's tags, quick enough for the window thread: not a command run.
        let reply =
            fieldcraft_engine::mesh_on_geometry(&self.session.model, &json!({"geometry": geometry, "kind": kind})).map_err(|e| e.to_string())?;
        let items = items_of_reply(&reply);
        if items.is_empty() {
            return Err(format!("No {} on {on}", filter.label().to_lowercase()));
        }
        Ok((items, capped_reply(&reply)))
    }

    /// Change the selection by the mesh on `on` ([`kind_on`] the filter), as `mode` says; what
    /// is wrong shows in the status bar.
    pub fn select_mesh_on(&mut self, on: GeometryRef, mode: Mode) {
        let filter = kind_on(self.pick.filter, &on);
        match self.mesh_on(vec![Item::Geometry(on)], filter) {
            Ok((items, capped)) => self.select_found(items, mode, capped),
            Err(e) => self.set_status(e, true),
        }
    }

    /// The picked geometry's mesh of the filter's kind made the selection by `mode` while Select
    /// on geometry picks ([`Self::pick_filter`]); other picks as they are.
    pub(crate) fn select_picked(&mut self, picked: Vec<Item>, mode: Mode) {
        let filter = self.pick.filter;
        if self.pick_filter() == filter {
            self.select(picked, mode);
            return;
        }
        match self.mesh_on(picked, filter) {
            Ok((items, capped)) => self.select_found(items, mode, capped),
            Err(e) => self.set_status(e, true),
        }
    }

    /// What a `mesh.on_geometry` run elsewhere (the palette, the control channel) found becomes
    /// the selection, capped when the reply was.
    pub(crate) fn select_reply(&mut self, v: &Value) {
        let items = items_of_reply(v);
        if items.is_empty() {
            self.clear_selection();
        } else {
            self.select_found(items, Mode::Replace, capped_reply(v));
        }
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;
    use serde_json::json;

    use super::*;

    /// A 2 × 2 × 2 hex8 block `Bar` whose x = 0 face is `root`.
    fn block() -> ModelApp {
        let mut app = ModelApp::new(Session::default());
        let cube = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        app.run("mesh.block", json!({"body": "Bar", "kind": "hex8", "corners": cube, "divisions": [2, 2, 2], "faces": {"6": "root"}})).unwrap();
        app
    }

    fn root() -> GeometryRef {
        GeometryRef::face("Bar", "root").unwrap()
    }

    /// Select Mesh on This takes the filter's mesh kind, or the geometry's counterpart while the
    /// filter is a geometry kind; Shift adds and Ctrl toggles as other picks.
    #[test]
    fn the_mesh_on_a_face_or_body_is_selected_by_kind() {
        let mut app = block();
        app.pick.filter = Filter::Faces;
        app.select_mesh_on(root(), Mode::Replace);
        assert_eq!((app.pick.selection.len(), app.pick.filter), (4, Filter::ElementFaces));
        app.pick.filter = Filter::Nodes;
        app.select_mesh_on(root(), Mode::Replace);
        assert_eq!(app.pick.selection.len(), 9);
        app.pick.filter = Filter::Elements;
        app.select_mesh_on(root(), Mode::Replace);
        assert_eq!(app.pick.selection.len(), 4);
        app.select_mesh_on(GeometryRef::body("Bar").unwrap(), Mode::Add);
        assert_eq!(app.pick.selection.len(), 8);
        app.select_mesh_on(root(), Mode::Remove);
        assert_eq!(app.pick.selection.len(), 4);
        app.select_mesh_on(root(), Mode::Toggle);
        assert_eq!(app.pick.selection.len(), 8);
        // Nothing of the kind, or geometry not on the mesh: the selection stays and the status says why.
        app.pick.filter = Filter::ElementEdges;
        app.select_mesh_on(root(), Mode::Replace);
        assert_eq!(app.pick.selection.len(), 8);
        assert!(app.status.as_ref().is_some_and(|s| s.text.contains("No element edges")), "{:?}", app.status.as_ref().map(|s| &s.text));
        app.select_mesh_on(GeometryRef::face("Bar", "tip").unwrap(), Mode::Replace);
        assert_eq!(app.pick.selection.len(), 8);
    }

    /// While On geometry is set and the filter picks the mesh, picks are of the geometry kind;
    /// with a geometry filter, or none set, they are the filter's own.
    #[test]
    fn on_geometry_picks_geometry_for_a_mesh_kind() {
        let mut app = block();
        app.pick.filter = Filter::ElementFaces;
        assert_eq!(app.pick_filter(), Filter::ElementFaces);
        app.pick.tool.on_geometry = Some(Filter::Faces);
        assert_eq!(app.pick_filter(), Filter::Faces);
        app.select_picked(vec![Item::Geometry(root())], Mode::Replace);
        assert_eq!((app.pick.selection.len(), app.pick.selection.filter()), (4, Some(Filter::ElementFaces)));
        app.pick.filter = Filter::Bodies;
        assert_eq!(app.pick_filter(), Filter::Bodies);
    }

    /// Select Mesh on This is on the menus of a meshed body (its viewport and browser rows), its
    /// mesh row and its tagged faces, not on geometry the mesh does not carry; it selects the
    /// geometry's counterpart while the filter is a geometry kind, else the filter's kind.
    #[test]
    fn select_mesh_on_this_is_on_meshed_geometry() {
        use crate::menu::{Action, Target, apply, items, picked};
        let mut app = block();
        let has = |app: &ModelApp, t: &Target| items(app, t).iter().any(|i| picked(i) == Some(Action::SelectMesh));
        assert!(has(&app, &Target::Body("Bar".into())));
        assert!(has(&app, &Target::Mesh("Bar".into())));
        assert!(has(&app, &Target::SubGeometry(root())));
        assert!(!has(&app, &Target::Body("Other".into())));
        assert!(!has(&app, &Target::SubGeometry(GeometryRef::face("Bar", "tip").unwrap())));
        app.pick.filter = Filter::Faces;
        apply(&mut app, Target::SubGeometry(root()), Action::SelectMesh);
        assert_eq!((app.pick.selection.len(), app.pick.filter), (4, Filter::ElementFaces));
        app.pick.filter = Filter::Bodies;
        apply(&mut app, Target::Body("Bar".into()), Action::SelectMesh);
        assert_eq!((app.pick.selection.len(), app.pick.filter), (8, Filter::Elements));
        app.pick.filter = Filter::Nodes;
        apply(&mut app, Target::Mesh("Bar".into()), Action::SelectMesh);
        assert_eq!(app.pick.selection.len(), 27);
    }

    /// `mesh.on_geometry` run as a command (the palette, the control channel) selects what it
    /// found; a reply that listed only the first of what it found leaves the selection capped.
    #[test]
    fn the_command_selects_what_it_found() {
        let mut app = block();
        app.run("mesh.on_geometry", json!({"geometry": [{"body": "Bar", "face": "root"}], "kind": "nodes"})).unwrap();
        assert_eq!((app.pick.selection.len(), app.pick.filter), (9, Filter::Nodes));
        assert_eq!(items_of_reply(&json!({"kind": "faces", "faces": [{"element": 1, "face": 2}, "x"]})).len(), 1);
        assert!(items_of_reply(&json!({"kind": "bodies", "bodies": [1]})).is_empty());
        assert!(!app.pick.selection.capped());
        app.select_reply(&json!({"kind": "nodes", "count": 2, "nodes": [1, 2], "capped": true}));
        assert!(app.pick.selection.len() == 2 && app.pick.selection.capped(), "a cut-short reply shows as capped");
        app.select_reply(&json!({"kind": "nodes", "count": 2, "nodes": [1, 2], "capped": false}));
        assert!(app.pick.selection.len() == 2 && !app.pick.selection.capped(), "a replacement starts uncapped");
        // Also over a capped selection toggled off, which is empty but still marked.
        let nodes = [crate::selection::Item::Node(1), crate::selection::Item::Node(2)];
        for clear in [false, true] {
            app.select_found(nodes.clone(), Mode::Replace, true);
            app.select_found(nodes.clone(), Mode::Toggle, false);
            assert!(app.pick.selection.is_empty() && app.pick.selection.capped());
            if clear {
                app.clear_selection();
                assert!(!app.pick.selection.capped(), "cleared");
                assert_eq!(app.status.as_ref().map(|s| s.text.as_str()), Some("Selection cleared"));
            }
            app.select_found([nodes[0].clone()], Mode::Replace, false);
            assert!(app.pick.selection.len() == 1 && !app.pick.selection.capped());
        }
    }
}
