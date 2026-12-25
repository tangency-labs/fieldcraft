//! Panel layout persistence, one-time legacy migration, and hostile-payload validation.

use std::collections::BTreeSet;

use solidcraft_panel_layout::{
    ActionSink, Layout, LayoutAction, LayoutEnvelope, LayoutReply, MAX_ENVELOPE_BYTES, MAX_LOGICAL, PanelRegistry, PanelResult, Point, Rule,
    SectionLocation, Size, WorkspaceId, decode, encode, error, preparation_context, validate, with_live_layout,
};
use solidcraft_ui_kit::panel_runtime::{PanelLayoutStore, standalone_header_action};

use super::{ALL_PANEL_IDS, KIND_STUDY, PANEL_BROWSER, PANEL_HISTORY, PANEL_STUDY, STUDY_COLUMN, panel_kind, seeded_default_layout};
use crate::files::{MAX_PREFS_BYTES, Prefs, RawJson};

/// Clamp origin coordinates when projecting a saved `Zone::Window` panel to an in-window
/// `Floating` card on a `native_windows == false` session.
const PROJECTED_ORIGIN_MAX: f32 = 400.0;

/// Result of encoding the live layout for `Prefs::panel_layout`.
pub(crate) enum EncodedLayout {
    Ready(RawJson),
    ExceedsBudget,
    Error,
}

/// Persistence bridge between `WorkspacePanelHost` and `Prefs::panel_layout`.
pub(crate) struct FieldCraftLayoutStore {
    envelope: LayoutEnvelope,
    encoded_bytes: Vec<u8>,
    dirty: bool,
    has_projected_native: bool,
    preserved_native_envelope: Option<LayoutEnvelope>,
}

impl FieldCraftLayoutStore {
    /// Load and validate `prefs.panel_layout`, or seed once from legacy `Prefs` fields.
    ///
    /// When `native_windows == false` and a valid saved layout contains `SectionLocation::Window`
    /// placements, those placements are projected non-destructively to clamped in-window
    /// `Floating` coordinates for the live runtime while retaining the original `Window` envelope
    /// until the user commits an explicit layout change.
    pub(crate) fn load_from_prefs(prefs: &Prefs, registry: &PanelRegistry, native_windows: bool) -> PanelResult<(Layout, Self)> {
        let fallback = seeded_default_layout(registry, prefs)?;
        let fallback_envelope = LayoutEnvelope::new(fallback.clone());

        let Some(raw_value) = &prefs.panel_layout else {
            let encoded_bytes = encode(&fallback_envelope, registry)?;
            return Ok((
                fallback,
                Self { envelope: fallback_envelope, encoded_bytes, dirty: false, has_projected_native: false, preserved_native_envelope: None },
            ));
        };

        match try_decode_validated(raw_value, registry, &fallback) {
            Ok(envelope) => {
                let mut live = envelope.layout.clone();
                let mut has_projected_native = false;
                let mut preserved_native_envelope = None;
                if !native_windows && has_window_location(&live) {
                    preserved_native_envelope = Some(envelope.clone());
                    project_window_to_floating(&mut live, registry)?;
                    has_projected_native = true;
                }
                let live_envelope = if has_projected_native { LayoutEnvelope::new(live.clone()) } else { envelope };
                let encoded_bytes = encode(&live_envelope, registry)?;
                Ok((live, Self { envelope: live_envelope, encoded_bytes, dirty: false, has_projected_native, preserved_native_envelope }))
            }
            Err(reason) => {
                log::warn!("panel_layout invalid; resetting to defaults: {reason}");
                let encoded_bytes = encode(&fallback_envelope, registry)?;
                Ok((
                    fallback,
                    Self { envelope: fallback_envelope, encoded_bytes, dirty: false, has_projected_native: false, preserved_native_envelope: None },
                ))
            }
        }
    }

    pub(crate) fn is_dirty(&self) -> bool {
        self.dirty
    }

    pub(crate) fn mark_dirty(&mut self) {
        self.dirty = true;
        self.preserved_native_envelope = None;
        self.has_projected_native = false;
    }

    pub(crate) fn clear_dirty(&mut self) {
        self.dirty = false;
    }

    /// Return and clear any preserved `Zone::Window` envelope when upgrading an unedited
    /// session from `native_windows == false` to desktop native capability.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn take_preserved_native(&mut self) -> Option<LayoutEnvelope> {
        if self.dirty || !self.has_projected_native {
            return None;
        }
        self.has_projected_native = false;
        self.preserved_native_envelope.take()
    }

    /// Return section reservations from the current layout envelope.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn preparation_reservations(
        &self,
        layout: &Layout,
        registry: &PanelRegistry,
    ) -> PanelResult<BTreeSet<solidcraft_panel_layout::SectionId>> {
        let envelope = with_live_layout(&self.envelope, layout.clone(), registry)?;
        Ok(preparation_context(&envelope)?.sections)
    }

    /// Snapshot the pre-close `Zone::Window` layout into `preserved_native_envelope`
    /// while leaving `dirty` untouched so OS shutdown saves cannot overwrite saved placements.
    /// Retains the first preserved snapshot while one exists so sequential native closes keep all
    /// windows in `Zone::Window`.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn preserve_before_deferred_close(&mut self, pre_close_layout: &Layout, registry: &PanelRegistry) {
        if self.preserved_native_envelope.is_some() {
            return;
        }
        if let Ok(envelope) = with_live_layout(&self.envelope, pre_close_layout.clone(), registry) {
            self.preserved_native_envelope = Some(envelope);
            self.has_projected_native = true;
        }
    }

    /// Replace the cached envelope with `layout` (for example after `reset_layout`).
    pub(crate) fn replace_live(&mut self, layout: &Layout, registry: &PanelRegistry, dirty: bool) -> PanelResult<()> {
        let next = LayoutEnvelope::new(layout.clone());
        let bytes = encode(&next, registry)?;
        self.envelope = next;
        self.encoded_bytes = bytes;
        if dirty {
            self.mark_dirty();
        }
        Ok(())
    }

    /// Project any live `Zone::Window` placements to in-window `Floating` non-destructively
    /// while preserving the original `Zone::Window` envelope until an explicit user edit.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn project_live_to_floating(&mut self, runtime_layout: &Layout, registry: &PanelRegistry) -> PanelResult<Layout> {
        let mut live = runtime_layout.clone();
        if !self.dirty && !self.has_projected_native && has_window_location(&live) {
            let envelope = with_live_layout(&self.envelope, live.clone(), registry)?;
            self.preserved_native_envelope = Some(envelope);
            self.has_projected_native = true;
        }
        if has_window_location(&live) {
            project_window_to_floating(&mut live, registry)?;
        }
        let next_env = LayoutEnvelope::new(live.clone());
        self.encoded_bytes = encode(&next_env, registry)?;
        self.envelope = next_env;
        Ok(live)
    }

    /// Serialize the current layout for `Prefs::panel_layout`.
    ///
    /// If `native_windows == false` projected saved `Zone::Window` placements into `Floating`
    /// and the user has not explicitly moved any panel yet (`!self.dirty`), this writes back the
    /// preserved original `Zone::Window` envelope so unrelated preference saves never discard
    /// desktop multi-monitor coordinates.
    pub(crate) fn encode_prefs_layout(&self, runtime_layout: &Layout, registry: &PanelRegistry) -> EncodedLayout {
        let envelope = if !self.dirty
            && self.has_projected_native
            && let Some(preserved) = &self.preserved_native_envelope
        {
            preserved.clone()
        } else {
            with_live_layout(&self.envelope, runtime_layout.clone(), registry).unwrap_or_else(|_| LayoutEnvelope::new(runtime_layout.clone()))
        };
        let Ok(bytes) = encode(&envelope, registry) else {
            return EncodedLayout::Error;
        };
        if bytes.len() > MAX_PREFS_BYTES as usize {
            log::warn!("panel_layout exceeds {} bytes; omitting from prefs", MAX_PREFS_BYTES);
            return EncodedLayout::ExceedsBudget;
        }
        let Ok(text) = String::from_utf8(bytes) else {
            return EncodedLayout::Error;
        };
        match RawJson::from_json_string(text) {
            Ok(raw) => EncodedLayout::Ready(raw),
            Err(_) => EncodedLayout::Error,
        }
    }

    #[cfg(test)]
    pub(crate) fn to_prefs_value(&self, runtime_layout: &Layout, registry: &PanelRegistry) -> Option<RawJson> {
        match self.encode_prefs_layout(runtime_layout, registry) {
            EncodedLayout::Ready(raw) => Some(raw),
            EncodedLayout::ExceedsBudget | EncodedLayout::Error => None,
        }
    }
}

impl PanelLayoutStore for FieldCraftLayoutStore {
    fn remembered_key(&self, workspace: &WorkspaceId) -> Option<&[u8]> {
        (self.envelope.layout.workspace == *workspace).then_some(self.encoded_bytes.as_slice())
    }

    fn current_envelope(&self, state: &LayoutReply, registry: &PanelRegistry) -> PanelResult<LayoutEnvelope> {
        with_live_layout(&self.envelope, state.layout.clone(), registry)
    }

    fn execute_action(&mut self, action: LayoutAction, sink: &mut dyn ActionSink, registry: &PanelRegistry) -> PanelResult<LayoutReply> {
        if standalone_header_action(&action) {
            return sink.dispatch(action);
        }
        let before_rev = sink.inspect().revision;
        let state = sink.inspect();
        let envelope = self.current_envelope(&state, registry)?;
        let preparation = preparation_context(&envelope)?;
        let reply = sink.dispatch_in_context(action, &preparation)?;
        if let Ok(updated) = with_live_layout(&self.envelope, reply.layout.clone(), registry)
            && let Ok(bytes) = encode(&updated, registry)
        {
            self.envelope = updated;
            self.encoded_bytes = bytes;
            if reply.revision != before_rev {
                self.mark_dirty();
            }
        }
        Ok(reply)
    }
}

fn try_decode_validated(raw_value: &RawJson, registry: &PanelRegistry, fallback: &Layout) -> PanelResult<LayoutEnvelope> {
    let bytes = raw_value.as_bytes();
    let cap = (MAX_PREFS_BYTES as usize).min(MAX_ENVELOPE_BYTES);
    if bytes.len() > cap {
        return Err(error(Rule::CollectionLimit, "panel_layout exceeds byte cap"));
    }
    let migrated = migrate(bytes);
    let outcome = decode(migrated.as_deref().unwrap_or(bytes), registry, fallback)?;
    if let Some(notice) = outcome.notice {
        return Err(notice);
    }
    validate_loaded_envelope(&outcome.envelope, registry)?;
    Ok(outcome.envelope)
}

/// The Results panel's id and kind in layouts saved before the results became Study's tab.
const LEGACY_RESULTS: (&str, &str) = ("results", "fieldcraft.results");

/// The right column's id in layouts saved while Study filled it.
const LEGACY_RIGHT_COLUMN: &str = "col-right";

/// Migrates a layout saved before the dock and the compact Study card: History's placements take
/// the dock's heights ([`history_heights`]), Results becomes Study in its place (its section, size
/// and column), and a Study docked in the old right column gets the compact card's placement
/// ([`compact_study`]); `None` when none applies.
fn migrate(bytes: &[u8]) -> Option<Vec<u8>> {
    let mut raw: serde_json::Value = serde_json::from_slice(bytes).ok()?;
    let layout = raw.get_mut("layout")?;
    let mut changed = false;
    for section in layout.get_mut("sections")?.as_array_mut()?.iter_mut().filter_map(serde_json::Value::as_object_mut) {
        if section.get("tabs").and_then(serde_json::Value::as_array).is_some_and(|t| t.iter().any(|t| *t == PANEL_HISTORY)) {
            changed |= history_heights(section);
        }
    }
    let instances = layout.get_mut("instances")?.as_array_mut()?;
    if let Some(memory) = instances.iter_mut().find(|i| i["id"] == PANEL_HISTORY).and_then(|i| i.get_mut("memory")?.as_object_mut()) {
        changed |= history_heights(memory);
    }
    let has_study = instances.iter().any(|i| i["id"] == PANEL_STUDY);
    let results = if has_study {
        None
    } else {
        instances.iter_mut().find(|i| i["id"] == LEGACY_RESULTS.0 && i["kind"] == LEGACY_RESULTS.1).and_then(serde_json::Value::as_object_mut)
    };
    if let Some(results) = results {
        results.insert("id".into(), PANEL_STUDY.into());
        results.insert("kind".into(), KIND_STUDY.into());
        for section in layout.get_mut("sections")?.as_array_mut()?.iter_mut().filter_map(serde_json::Value::as_object_mut) {
            if let Some(tabs) = section.get_mut("tabs").and_then(serde_json::Value::as_array_mut) {
                tabs.iter_mut().filter(|t| **t == LEGACY_RESULTS.0).for_each(|t| *t = PANEL_STUDY.into());
            }
            if section.get("active").is_some_and(|a| *a == LEGACY_RESULTS.0) {
                section.insert("active".into(), PANEL_STUDY.into());
            }
        }
        changed = true;
    }
    changed |= compact_study(&mut raw);
    changed |= compact_browser(&mut raw);
    if !changed {
        return None;
    }
    serde_json::to_vec(&raw).ok()
}

/// History's heights in a placement saved before the dock (`place`: a section or the panel's
/// memory, with its `location` and `size`): docked at the bottom, or returning there from a native
/// window, a height other than the dock's (the old fixed strip's) takes the folded dock's; floating
/// or in a window, a height under the dock's lane (History's least) rises to it.
fn history_heights(place: &mut serde_json::Map<String, serde_json::Value>) -> bool {
    let folded = f64::from(crate::dock::height(false));
    // The dock's heights are whole points, saved exactly.
    let dock = [folded, f64::from(crate::dock::height(true))];
    let fit = |size: Option<&mut serde_json::Value>, bottom: bool| {
        let Some(size) = size.and_then(serde_json::Value::as_object_mut) else { return false };
        let Some(h) = size.get("height").and_then(serde_json::Value::as_f64) else { return false };
        let to = if bottom && !dock.contains(&h) { folded } else { h.max(f64::from(crate::dock::LANE)) };
        if to == h {
            return false;
        }
        size.insert("height".into(), to.into());
        true
    };
    let location = place.get("location").cloned().unwrap_or_default();
    let mut changed = fit(place.get_mut("size"), location["type"] == "dock" && location["zone"] == "bottom");
    if let Some(back) = place.get_mut("location").and_then(|l| l.get_mut("return_to")).and_then(serde_json::Value::as_object_mut) {
        let bottom = back.get("zone").is_some_and(|z| *z == "bottom");
        changed |= fit(back.get_mut("size"), bottom);
    }
    changed
}

/// The browser's default width before the compact browser: a saved width of exactly this was
/// never chosen by the user, so it follows the new default.
const LEGACY_BROWSER_WIDTH: f64 = 250.0;

/// The left column's name in saved layouts.
const LEFT_COLUMN: &str = "col-left";

/// Moves a left column still at [`LEGACY_BROWSER_WIDTH`] to [`crate::browser::WIDTH`] (the column,
/// its sections and the panels' memories of it); a width the user dragged stays.
fn compact_browser(v: &mut serde_json::Value) -> bool {
    let new = f64::from(crate::browser::WIDTH);
    let mut changed = false;
    let mut retarget = |w: &mut serde_json::Value| {
        if w.as_f64() == Some(LEGACY_BROWSER_WIDTH) {
            *w = new.into();
            changed = true;
        }
    };
    fn walk(v: &mut serde_json::Value, retarget: &mut dyn FnMut(&mut serde_json::Value)) {
        match v {
            serde_json::Value::Object(map) => {
                let in_column = map.get("column").is_some_and(|c| *c == LEFT_COLUMN);
                let the_column = map.get("id").is_some_and(|c| *c == LEFT_COLUMN) && map.contains_key("zone");
                if in_column {
                    if let Some(w) = map.get_mut("column_width") {
                        retarget(w);
                    }
                    if let Some(w) = map.get_mut("size").and_then(|s| s.get_mut("width")) {
                        retarget(w);
                    }
                }
                if the_column && let Some(w) = map.get_mut("width") {
                    retarget(w);
                }
                map.values_mut().for_each(|v| walk(v, retarget));
            }
            serde_json::Value::Array(items) => items.iter_mut().for_each(|v| walk(v, retarget)),
            _ => {}
        }
    }
    walk(v, &mut retarget);
    // The browser follows its rows now: a height kept from the column-filling card is dropped.
    if let Some(layout) = v.get_mut("layout") {
        for section in layout.get_mut("sections").and_then(serde_json::Value::as_array_mut).into_iter().flatten() {
            let holds = section["tabs"].as_array().is_some_and(|t| t.iter().any(|t| *t == PANEL_BROWSER));
            if holds && let Some(s) = section.as_object_mut().filter(|s| s.get("preferred_extent").is_some_and(|e| !e.is_null())) {
                s.insert("preferred_extent".into(), serde_json::Value::Null);
                changed = true;
            }
        }
        for instance in layout.get_mut("instances").and_then(serde_json::Value::as_array_mut).into_iter().flatten() {
            if instance["id"] == PANEL_BROWSER
                && let Some(m) = instance
                    .get_mut("memory")
                    .and_then(serde_json::Value::as_object_mut)
                    .filter(|m| m.get("preferred_extent").is_some_and(|e| !e.is_null()))
            {
                m.insert("preferred_extent".into(), serde_json::Value::Null);
                changed = true;
            }
        }
    }
    changed
}

/// Gives a Study docked in the old right column the compact card's placement: the column becomes
/// [`STUDY_COLUMN`] at [`crate::study::WIDTH`] (every reference to it, dormant ones included), and
/// Study's section and memory drop a dragged height so the card follows its content. Everything
/// else (fold, the Inspector, the other panels) stays as saved; the new column id keeps a later
/// width the user drags. `false` when Study is not in the old column.
fn compact_study(raw: &mut serde_json::Value) -> bool {
    let Some(layout) = raw.get_mut("layout") else { return false };
    let in_old_column = |section: &serde_json::Value| {
        section["column"] == LEGACY_RIGHT_COLUMN && section["tabs"].as_array().is_some_and(|t| t.iter().any(|t| *t == PANEL_STUDY))
    };
    let Some(sections) = layout.get_mut("sections").and_then(serde_json::Value::as_array_mut) else { return false };
    let Some(study) = sections.iter_mut().find(|s| in_old_column(s)).and_then(serde_json::Value::as_object_mut) else { return false };
    study.insert("preferred_extent".into(), serde_json::Value::Null);
    if let Some(memory) = layout
        .get_mut("instances")
        .and_then(serde_json::Value::as_array_mut)
        .and_then(|i| i.iter_mut().find(|i| i["id"] == PANEL_STUDY))
        .and_then(|i| i.get_mut("memory"))
        .and_then(serde_json::Value::as_object_mut)
    {
        memory.insert("preferred_extent".into(), serde_json::Value::Null);
    }
    rename_column(raw, f64::from(crate::study::WIDTH));
    true
}

/// Renames [`LEGACY_RIGHT_COLUMN`] to [`STUDY_COLUMN`] wherever `v` holds it (the columns, the
/// sections, the panels' memories and dock returns, the snapshots), at `width`.
fn rename_column(v: &mut serde_json::Value, width: f64) {
    match v {
        serde_json::Value::Object(map) => {
            let column = map.get("column").is_some_and(|c| *c == LEGACY_RIGHT_COLUMN);
            let listed = map.get("id").is_some_and(|c| *c == LEGACY_RIGHT_COLUMN) && map.contains_key("zone") && map.contains_key("width");
            if column {
                map.insert("column".into(), STUDY_COLUMN.into());
                if map.contains_key("column_width") {
                    map.insert("column_width".into(), width.into());
                }
                if let Some(size) = map.get_mut("size").and_then(serde_json::Value::as_object_mut) {
                    size.insert("width".into(), width.into());
                }
            }
            if listed {
                map.insert("id".into(), STUDY_COLUMN.into());
                map.insert("width".into(), width.into());
            }
            map.values_mut().for_each(|v| rename_column(v, width));
        }
        serde_json::Value::Array(items) => items.iter_mut().for_each(|v| rename_column(v, width)),
        _ => {}
    }
}

fn validate_loaded_envelope(envelope: &LayoutEnvelope, registry: &PanelRegistry) -> PanelResult<()> {
    if !envelope.quarantine.is_empty() {
        return Err(error(Rule::MissingTarget, "panel_layout contains unknown panel kinds"));
    }
    validate(&envelope.layout, registry)?;

    let expected: BTreeSet<&str> = ALL_PANEL_IDS.into_iter().collect();
    let found: BTreeSet<&str> = envelope.layout.instances.iter().map(|i| i.id.0.as_str()).collect();
    if found != expected || envelope.layout.instances.len() != ALL_PANEL_IDS.len() {
        return Err(error(Rule::ExactlyOnce, "panel_layout panel id set mismatch"));
    }

    for col in &envelope.layout.columns {
        if !col.width.is_finite() || col.width <= 0.0 || col.width > MAX_LOGICAL {
            return Err(error(Rule::Bounds, "non-finite or out-of-range column width"));
        }
    }
    for sec in &envelope.layout.sections {
        validate_size(sec.size)?;
        validate_weight(sec.weight)?;
        validate_opt_extent(sec.preferred_extent)?;
        validate_location(&sec.location)?;
    }
    for inst in &envelope.layout.instances {
        if inst.kind.0 != panel_kind(&inst.id.0) {
            return Err(error(Rule::Schema, "panel_layout panel kind mismatch"));
        }
        validate_size(inst.memory.size)?;
        validate_weight(inst.memory.weight)?;
        validate_opt_extent(inst.memory.preferred_extent)?;
        if let Some(w) = inst.memory.column_width
            && (!w.is_finite() || w <= 0.0 || w > MAX_LOGICAL)
        {
            return Err(error(Rule::Bounds, "non-finite or out-of-range memory column width"));
        }
        validate_location(&inst.memory.location)?;
    }
    Ok(())
}

fn validate_size(size: Size) -> PanelResult<()> {
    if !size.width.is_finite()
        || !size.height.is_finite()
        || size.width <= 0.0
        || size.height <= 0.0
        || size.width > MAX_LOGICAL
        || size.height > MAX_LOGICAL
    {
        return Err(error(Rule::Bounds, "non-finite or out-of-range panel size"));
    }
    Ok(())
}

fn validate_weight(weight: f32) -> PanelResult<()> {
    if !weight.is_finite() || !(0.0..=MAX_LOGICAL).contains(&weight) {
        return Err(error(Rule::Bounds, "non-finite or out-of-range panel weight"));
    }
    Ok(())
}

fn validate_opt_extent(extent: Option<f32>) -> PanelResult<()> {
    if let Some(v) = extent
        && (!v.is_finite() || v <= 0.0 || v > MAX_LOGICAL)
    {
        return Err(error(Rule::Bounds, "non-finite or out-of-range preferred extent"));
    }
    Ok(())
}

fn validate_location(loc: &SectionLocation) -> PanelResult<()> {
    match loc {
        SectionLocation::Dock { .. } => Ok(()),
        SectionLocation::Floating { origin } => validate_point(*origin),
        SectionLocation::Window { origin, return_to, .. } => {
            validate_point(*origin)?;
            validate_size(return_to.size)?;
            validate_weight(return_to.weight)?;
            validate_opt_extent(return_to.preferred_extent)?;
            if let Some(w) = return_to.column_width
                && (!w.is_finite() || w <= 0.0 || w > MAX_LOGICAL)
            {
                return Err(error(Rule::Bounds, "non-finite or out-of-range return column width"));
            }
            Ok(())
        }
    }
}

fn validate_point(pt: Point) -> PanelResult<()> {
    if !pt.x.is_finite() || !pt.y.is_finite() || pt.x.abs() > MAX_LOGICAL || pt.y.abs() > MAX_LOGICAL {
        return Err(error(Rule::Bounds, "non-finite or out-of-range point"));
    }
    Ok(())
}

fn has_window_location(layout: &Layout) -> bool {
    layout.sections.iter().any(|s| matches!(s.location, SectionLocation::Window { .. }))
        || layout.instances.iter().any(|i| matches!(i.memory.location, SectionLocation::Window { .. }))
}

fn clamp_floating_origin(origin: Point) -> Point {
    Point {
        x: if origin.x.is_finite() { origin.x.clamp(0.0, PROJECTED_ORIGIN_MAX) } else { 0.0 },
        y: if origin.y.is_finite() { origin.y.clamp(0.0, PROJECTED_ORIGIN_MAX) } else { 0.0 },
    }
}

fn project_window_to_floating(layout: &mut Layout, registry: &PanelRegistry) -> PanelResult<()> {
    for section in &mut layout.sections {
        if let SectionLocation::Window { origin, .. } = section.location {
            section.location = SectionLocation::Floating { origin: clamp_floating_origin(origin) };
            section.column = None;
        }
    }
    for instance in &mut layout.instances {
        if let SectionLocation::Window { origin, .. } = instance.memory.location {
            instance.memory.location = SectionLocation::Floating { origin: clamp_floating_origin(origin) };
            instance.memory.column = None;
            instance.memory.column_index = 0;
            instance.memory.column_width = None;
        }
    }
    validate(layout, registry)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::panels::{PANEL_BROWSER, PANEL_HISTORY, PANEL_INSPECTOR, build_registry};
    use crate::shell::HistoryDock;
    use serde_json::json;
    use solidcraft_panel_layout::{
        ColumnId, Destination, DockReturn, HostCapabilities, HostId, InstanceId, Mutation, SectionId, Zone, next_section_id,
    };

    #[test]
    fn fresh_load_seeds_default_zones_and_split_weights() {
        let reg = build_registry().unwrap();
        let prefs = Prefs::default();
        let (layout, store) = FieldCraftLayoutStore::load_from_prefs(&prefs, &reg, false).unwrap();
        assert!(!store.is_dirty());
        assert_eq!(layout.instances.len(), ALL_PANEL_IDS.len());
        assert_eq!(layout.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap().location.zone(), Zone::Left);
        assert_eq!(layout.containing(&InstanceId::new(PANEL_HISTORY).unwrap()).unwrap().location.zone(), Zone::Bottom);
        let insp = layout.containing(&InstanceId::new(PANEL_INSPECTOR).unwrap()).unwrap();
        let study = layout.containing(&InstanceId::new(PANEL_STUDY).unwrap()).unwrap();
        assert_eq!(insp.location.zone(), Zone::Right);
        assert_eq!(study.location.zone(), Zone::Right);
        assert_eq!(insp.column, study.column);
        assert!((insp.weight - crate::panels::RIGHT_INSPECTOR_WEIGHT).abs() < 1e-6);
        assert!((study.weight - crate::panels::RIGHT_STUDY_WEIGHT).abs() < 1e-6);
    }

    /// A layout saved with the Results panel loads with Study in its place, the rest kept.
    #[test]
    fn a_layout_saved_with_results_gains_study_in_its_place() {
        let reg = build_registry().unwrap();
        let prefs = Prefs { browser_width: 333.0, ..Prefs::default() };
        let (layout, _) = FieldCraftLayoutStore::load_from_prefs(&prefs, &reg, false).unwrap();
        let saved = serde_json::to_string(&LayoutEnvelope::new(layout)).unwrap();
        let old = saved.replace(&format!("\"{PANEL_STUDY}\""), "\"results\"").replace(KIND_STUDY, "fieldcraft.results");
        assert!(old.contains("\"results\"") && !old.contains(&format!("\"{PANEL_STUDY}\"")), "{old}");
        let raw = RawJson::from_json_string(old).unwrap();
        let (loaded, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(raw), ..Prefs::default() }, &reg, false).unwrap();
        let study = loaded.containing(&InstanceId::new(PANEL_STUDY).unwrap()).unwrap();
        let inspector = loaded.containing(&InstanceId::new(PANEL_INSPECTOR).unwrap()).unwrap();
        assert_eq!((study.location.zone(), study.column.clone()), (Zone::Right, inspector.column.clone()));
        let browser = loaded.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap();
        assert!((browser.size.width - 333.0).abs() < 1e-6, "the saved layout is kept, not reset");
    }

    /// A layout v0.10.1 saved (its fixed 40 pt history strip, the Results panel) loads kept, not reset.
    #[test]
    fn a_v0_10_1_layout_carries_over() {
        let reg = build_registry().unwrap();
        let raw = RawJson::from_json_string(include_str!("testdata/layout-v0.10.1.json").to_owned()).unwrap();
        let (loaded, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(raw), ..Prefs::default() }, &reg, false).unwrap();
        let browser = loaded.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap();
        assert!((browser.size.width - 333.0).abs() < 1e-6, "the saved layout is kept, not reset");
        let study = loaded.containing(&InstanceId::new(PANEL_STUDY).unwrap()).unwrap();
        let inspector = loaded.containing(&InstanceId::new(PANEL_INSPECTOR).unwrap()).unwrap();
        assert_eq!((study.location.zone(), study.column.clone()), (Zone::Right, inspector.column.clone()));
        let history = loaded.containing(&InstanceId::new(PANEL_HISTORY).unwrap()).unwrap();
        assert!((history.size.height - crate::dock::height(false)).abs() < 1e-6);
        assert_compact_study(&loaded);
    }

    /// A v0.10.1 layout with History in a native window that returns to the old 40 pt strip loads
    /// kept: the return takes the folded dock's height and the window keeps its own.
    #[test]
    fn a_v0_10_1_native_history_carries_over() {
        let reg = build_registry().unwrap();
        let mut saved: serde_json::Value = serde_json::from_str(include_str!("testdata/layout-v0.10.1.json")).unwrap();
        let window = json!({"type": "window", "host": "win-history", "origin": {"x": 40.0, "y": 60.0},
            "return_to": {"zone": "bottom", "index": 3, "size": {"width": 640.0, "height": 40.0}, "collapsed": false}});
        for section in saved["layout"]["sections"].as_array_mut().unwrap().iter_mut().filter(|s| s["id"] == "sec-history") {
            section["location"] = window.clone();
            section["size"] = json!({"width": 640.0, "height": 300.0});
        }
        for instance in saved["layout"]["instances"].as_array_mut().unwrap().iter_mut().filter(|i| i["id"] == PANEL_HISTORY) {
            instance["memory"]["location"] = window.clone();
            instance["memory"]["size"] = json!({"width": 640.0, "height": 300.0});
        }
        let raw = RawJson::from_json_string(saved.to_string()).unwrap();
        let (loaded, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(raw), ..Prefs::default() }, &reg, true).unwrap();
        let browser = loaded.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap();
        assert!((browser.size.width - 333.0).abs() < 1e-6, "the saved layout is kept, not reset");
        let history = loaded.containing(&InstanceId::new(PANEL_HISTORY).unwrap()).unwrap();
        let SectionLocation::Window { return_to, .. } = &history.location else { panic!("{:?}", history.location) };
        assert!((return_to.size.height - crate::dock::height(false)).abs() < 1e-6, "{return_to:?}");
        assert!((history.size.height - 300.0).abs() < 1e-6, "the window keeps its height: {:?}", history.size);
    }

    /// Study's compact placement: docked right in [`STUDY_COLUMN`], the card's width, no dragged height.
    fn assert_compact_study(layout: &Layout) {
        let study = layout.containing(&InstanceId::new(PANEL_STUDY).unwrap()).unwrap();
        assert_eq!((study.location.zone(), study.column.as_ref().map(|c| c.0.as_str())), (Zone::Right, Some(STUDY_COLUMN)));
        assert_eq!(study.preferred_extent, None);
        let column = layout.columns.iter().find(|c| c.id.0 == STUDY_COLUMN).unwrap();
        assert!((column.width - crate::study::WIDTH).abs() < 1e-6, "{column:?}");
        assert!(!layout.columns.iter().any(|c| c.id.0 == LEGACY_RIGHT_COLUMN));
    }

    /// A layout saved while Study filled the right column (330 pt browser, Study folded with a
    /// dragged height) loads with the compact Study card and the user's other choices kept; the
    /// card's column keeps a width dragged after that.
    #[test]
    fn a_full_height_study_layout_gets_the_compact_card() {
        let reg = build_registry().unwrap();
        let (layout, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { browser_width: 330.0, ..Prefs::default() }, &reg, false).unwrap();
        let mut saved = serde_json::to_value(LayoutEnvelope::new(layout)).unwrap();
        let text = saved.to_string().replace(&format!("\"{STUDY_COLUMN}\""), &format!("\"{LEGACY_RIGHT_COLUMN}\""));
        saved = serde_json::from_str(&text).unwrap();
        for column in saved["layout"]["columns"].as_array_mut().unwrap() {
            if column["id"] == LEGACY_RIGHT_COLUMN {
                column["width"] = json!(310.0);
            }
        }
        for section in saved["layout"]["sections"].as_array_mut().unwrap() {
            if section["active"] == PANEL_STUDY {
                section["collapsed"] = json!(true);
                section["preferred_extent"] = json!(480.0);
            }
        }
        let raw = RawJson::from_json_string(saved.to_string()).unwrap();
        let (loaded, store) = FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(raw), ..Prefs::default() }, &reg, false).unwrap();
        assert_compact_study(&loaded);
        let study = loaded.containing(&InstanceId::new(PANEL_STUDY).unwrap()).unwrap();
        assert!(study.collapsed, "the fold is kept");
        let inspector = loaded.containing(&InstanceId::new(PANEL_INSPECTOR).unwrap()).unwrap();
        assert_eq!(inspector.column, study.column);
        let browser = loaded.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap();
        assert!((browser.size.width - 330.0).abs() < 1e-6, "the browser keeps its width");
        // A width dragged on the compact card survives the next load.
        let mut wider = loaded.clone();
        wider.columns.iter_mut().filter(|c| c.id.0 == STUDY_COLUMN).for_each(|c| c.width = 300.0);
        let raw = store.to_prefs_value(&wider, &reg).unwrap();
        let (again, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(raw), ..Prefs::default() }, &reg, false).unwrap();
        assert_eq!(again.columns.iter().find(|c| c.id.0 == STUDY_COLUMN).map(|c| c.width), Some(300.0));
    }

    /// A browser saved at the old default width takes the new default; one the user dragged keeps
    /// its width.
    #[test]
    fn a_default_width_browser_takes_the_new_default() {
        let reg = build_registry().unwrap();
        let browser_width = |w: f32| {
            let (layout, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { browser_width: w, ..Prefs::default() }, &reg, false).unwrap();
            let raw = RawJson::from_json_string(serde_json::to_string(&LayoutEnvelope::new(layout)).unwrap()).unwrap();
            let (loaded, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(raw), ..Prefs::default() }, &reg, false).unwrap();
            loaded.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap().size.width
        };
        assert!((browser_width(LEGACY_BROWSER_WIDTH as f32) - crate::browser::WIDTH).abs() < 1e-6);
        assert!((browser_width(310.0) - 310.0).abs() < 1e-6, "a dragged width stays");
    }

    #[test]
    fn legacy_prefs_seed_browser_width_and_collapsed_once() {
        let reg = build_registry().unwrap();
        let prefs = Prefs { browser_width: 280.0, browser_collapsed: true, history_dock: HistoryDock::Top, browser_float: true, ..Prefs::default() };
        let (layout, _store) = FieldCraftLayoutStore::load_from_prefs(&prefs, &reg, false).unwrap();
        let browser = layout.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap();
        assert!(browser.collapsed);
        assert!((browser.size.width - 280.0).abs() < 1e-6);
    }

    #[test]
    fn hostile_and_overflow_panel_layouts_recover_to_defaults() {
        let reg = build_registry().unwrap();
        let non_default_prefs = Prefs { browser_width: 340.0, browser_collapsed: true, ..Prefs::default() };
        let fallback_prefs = Prefs { browser_width: 290.0, ..Prefs::default() };
        let expected_fallback = seeded_default_layout(&reg, &fallback_prefs).unwrap();

        let (valid_layout, _) = FieldCraftLayoutStore::load_from_prefs(&non_default_prefs, &reg, false).unwrap();
        let valid_value = serde_json::to_value(LayoutEnvelope::new(valid_layout)).unwrap();
        let valid_raw = RawJson::from_json_string(serde_json::to_string(&valid_value).unwrap()).unwrap();

        // Sanity check: unmodified non-default placement loads as-is instead of falling back.
        let (loaded_valid, valid_store) =
            FieldCraftLayoutStore::load_from_prefs(&Prefs { panel_layout: Some(valid_raw), ..fallback_prefs.clone() }, &reg, false).unwrap();
        assert!(!valid_store.is_dirty());
        let valid_browser = loaded_valid.containing(&InstanceId::new(PANEL_BROWSER).unwrap()).unwrap();
        assert!((valid_browser.size.width - 340.0).abs() < 1e-6);
        assert!(valid_browser.collapsed);

        // 1. Float overflow (1e40 -> f32::INFINITY) on a section size.
        let mut overflow = valid_value.clone();
        overflow["layout"]["sections"][0]["size"]["width"] = json!(1e40);

        // 2. Raw JSON overflow (1e400 -> outside f64 range).
        let mut sentinel_overflow = valid_value.clone();
        sentinel_overflow["layout"]["sections"][0]["size"]["width"] = json!(98765.0);
        let overflow_1e400 = serde_json::to_string(&sentinel_overflow).unwrap().replacen("98765.0", "1e400", 1);
        assert!(overflow_1e400.contains("1e400"));

        // 3. Unknown panel id added.
        let mut unknown_id = valid_value.clone();
        unknown_id["layout"]["instances"][0]["id"] = json!("mystery");

        // 4. Swapped kind between `study` and `inspector`.
        let mut swapped_kinds = valid_value.clone();
        let instances = swapped_kinds["layout"]["instances"].as_array_mut().unwrap();
        let res_idx = instances.iter().position(|i| i["id"] == PANEL_STUDY).unwrap();
        let insp_idx = instances.iter().position(|i| i["id"] == PANEL_INSPECTOR).unwrap();
        let res_kind = instances[res_idx]["kind"].clone();
        instances[res_idx]["kind"] = instances[insp_idx]["kind"].clone();
        instances[insp_idx]["kind"] = res_kind;

        // 5. Negative size.
        let mut negative = valid_value.clone();
        negative["layout"]["sections"][0]["size"]["height"] = json!(-50.0);

        // 6. Oversized payload (> 64 KiB).
        let mut oversized = valid_value;
        oversized["recovery_extra"] = json!("a".repeat(70_000));

        let mut bad_payloads: Vec<RawJson> = [json!("corrupt"), json!([1, 2, 3]), overflow, unknown_id, swapped_kinds, negative, oversized]
            .into_iter()
            .map(|v| RawJson::from_json_string(serde_json::to_string(&v).unwrap()).unwrap())
            .collect();
        bad_payloads.push(RawJson::from_json_string(overflow_1e400).unwrap());

        for bad in bad_payloads {
            let p = Prefs { panel_layout: Some(bad), ..fallback_prefs.clone() };
            let (recovered, store) = FieldCraftLayoutStore::load_from_prefs(&p, &reg, false).unwrap();
            assert!(!store.is_dirty());
            assert_eq!(recovered, expected_fallback);
        }
    }

    #[test]
    fn persisted_native_window_projects_non_destructively_when_native_unavailable() {
        let reg = build_registry().unwrap();
        let (mut layout, _) = FieldCraftLayoutStore::load_from_prefs(&Prefs::default(), &reg, true).unwrap();
        let browser_id = InstanceId::new(PANEL_BROWSER).unwrap();
        let win_loc = SectionLocation::Window {
            host: HostId::new("win-browser").unwrap(),
            origin: Point { x: 1800.0, y: 120.0 },
            return_to: DockReturn {
                zone: Zone::Left,
                index: 0,
                size: Size { width: 250.0, height: 520.0 },
                collapsed: false,
                section: Some(SectionId::new("sec-browser").unwrap()),
                column: Some(ColumnId::new("col-left").unwrap()),
                column_index: 0,
                column_width: Some(250.0),
                weight: 1.0,
                preferred_extent: None,
                extent_priority: 0,
                join: None,
            },
        };
        if let Some(sec) = layout.sections.iter_mut().find(|s| s.tabs.contains(&browser_id)) {
            sec.location = win_loc.clone();
            sec.column = None;
        }
        if let Some(inst) = layout.instances.iter_mut().find(|i| i.id == browser_id) {
            inst.memory.location = win_loc;
            inst.memory.column = None;
            inst.memory.column_width = None;
        }
        let saved_bytes = encode(&LayoutEnvelope::new(layout), &reg).unwrap();
        let saved_val = RawJson::from_json_string(String::from_utf8(saved_bytes).unwrap()).unwrap();

        let prefs = Prefs { panel_layout: Some(saved_val), ..Prefs::default() };
        let (projected, store) = FieldCraftLayoutStore::load_from_prefs(&prefs, &reg, false).unwrap();

        // Presented as clamped in-window Floating.
        let sec = projected.containing(&browser_id).unwrap();
        assert_eq!(sec.location.zone(), Zone::Floating);
        if let SectionLocation::Floating { origin } = sec.location {
            assert!(origin.x <= PROJECTED_ORIGIN_MAX && origin.y <= PROJECTED_ORIGIN_MAX);
        }

        // Unrelated Prefs write-back preserves original Zone::Window coordinates.
        let preserved = store.to_prefs_value(&projected, &reg).unwrap();
        let decoded = decode(preserved.as_bytes(), &reg, &seeded_default_layout(&reg, &Prefs::default()).unwrap()).unwrap();
        assert_eq!(decoded.envelope.layout.containing(&browser_id).unwrap().location.zone(), Zone::Window);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn preserve_before_deferred_close_keeps_first_snapshot_across_sequential_closes() {
        let reg = build_registry().unwrap();
        let (seeded, mut store) = FieldCraftLayoutStore::load_from_prefs(&Prefs::default(), &reg, true).unwrap();
        let caps = HostCapabilities { persistence: true, native_windows: true, max_native_hosts: 8 };
        let mut service = solidcraft_panel_layout::LayoutService::new(reg.clone(), seeded, caps).unwrap();
        let browser_id = InstanceId::new(PANEL_BROWSER).unwrap();
        let history_id = InstanceId::new(PANEL_HISTORY).unwrap();

        let apply_mut = |svc: &mut solidcraft_panel_layout::LayoutService, m: Mutation| {
            let p = svc.prepare(LayoutAction::Apply { expected_revision: None, mutations: vec![m] }).unwrap();
            svc.commit(p).unwrap().layout
        };
        let pop_mut = |svc: &solidcraft_panel_layout::LayoutService, id: &InstanceId, host_name: &str, x: f32| {
            let cur_layout = svc.layout();
            let cur = cur_layout.containing(id).unwrap().clone();
            let zone = cur.location.zone();
            let sec_id = next_section_id(cur_layout).unwrap();
            let return_idx = cur_layout.sections.iter().position(|s| s.id == cur.id).unwrap_or(0);
            let insert_idx = cur_layout.sections.len().saturating_sub(1);
            Mutation::Move {
                instance: id.clone(),
                destination: Destination::NewSection {
                    section: sec_id,
                    index: insert_idx,
                    location: SectionLocation::Window {
                        host: HostId::new(host_name).unwrap(),
                        origin: Point { x, y: 120.0 },
                        return_to: DockReturn {
                            zone,
                            index: return_idx,
                            size: cur.size,
                            collapsed: false,
                            section: Some(cur.id),
                            column: cur.column,
                            column_index: 0,
                            column_width: None,
                            weight: 1.0,
                            preferred_extent: None,
                            extent_priority: 0,
                            join: None,
                        },
                    },
                    size: cur.size,
                },
            }
        };

        let m1 = pop_mut(&service, &browser_id, "win-browser", 2000.0);
        let _ = apply_mut(&mut service, m1);
        let m2 = pop_mut(&service, &history_id, "win-history", 2300.0);
        let two_windows = apply_mut(&mut service, m2);

        store.preserve_before_deferred_close(&two_windows, &reg);

        // Simulate first window redocked before second closes: second call must NOT overwrite first snapshot.
        let after_first_close = apply_mut(&mut service, Mutation::NativeClose { host: HostId::new("win-browser").unwrap() });
        store.preserve_before_deferred_close(&after_first_close, &reg);

        let preserved = store.to_prefs_value(&after_first_close, &reg).unwrap();
        let decoded = decode(preserved.as_bytes(), &reg, &seeded_default_layout(&reg, &Prefs::default()).unwrap()).unwrap();
        assert_eq!(decoded.envelope.layout.containing(&browser_id).unwrap().location.zone(), Zone::Window);
        assert_eq!(decoded.envelope.layout.containing(&history_id).unwrap().location.zone(), Zone::Window);

        store.mark_dirty();
        assert!(store.take_preserved_native().is_none());
    }
}
