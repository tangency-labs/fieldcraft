//! Opening SolidCraft designs (`.solidcraft`): read the design, rebuild its parametric timeline
//! with SolidCraft, and hand back its bodies with persistent face names.
//!
//! The design is rebuilt from its authoritative inputs (sketches, features, parameters); cached
//! display meshes in the file are never used. [`open_design`] takes the file's bytes (reading
//! files is `fieldcraft_io::fs`'s job, which in the browser holds the page's files).

use solidcraft_doc::{Document, Model, naming};
use solidcraft_kernel::{KernelError, guard};

use crate::import_notes::{ReaderIssue, ReaderKind};
use crate::{Face, ImportNotes, Result, Shape};

/// The grid centres are ordered on, relative to their spread (or a body's size).
pub(crate) const GRID: f64 = 1e-6; // unit-factors: relative to the spread

/// Largest design file opened (SolidCraft's own limit).
pub const MAX_DESIGN_BYTES: usize = solidcraft_io::MAX_DESIGN_BYTES;

/// A rebuilt design.
#[derive(Debug, Clone)]
pub struct Design {
    pub name: String,
    /// The bodies at the end of the timeline, in the design's order, placed in the world: bodies of
    /// components moved by their occurrences, one body per placement.
    pub bodies: Vec<Shape>,
    /// Features that failed to rebuild. The design still opens with the bodies the rest made,
    /// as it does in SolidCraft.
    pub errors: Vec<FeatureError>,
    /// The partitions applied ([`Design::partitioned`]), in order; empty for the design as opened.
    pub cuts: Vec<crate::partition::CutReport>,
    /// Part and sub-assembly instances placed from the design's occurrences or STEP tree.
    pub instances: Vec<crate::PartInstance>,
    /// Occurrences left out of [`Design::instances`] (a non-rigid placement), one message each.
    pub instance_warnings: Vec<String>,
    /// The warning of a design saved by a newer SolidCraft that opened ([`open_design`]); empty
    /// for any other.
    pub newer_warnings: Vec<String>,
    /// The instances as opened, before any partition: what [`Design::partitioned`] remaps from.
    pub(crate) source_instances: std::sync::Arc<Vec<crate::PartInstance>>,
    /// The bodies as opened, before any partition: what [`Design::partitioned`] starts from.
    pub(crate) source: std::sync::Arc<Vec<Shape>>,
    /// The bodies as opened with the face merges on them ([`Design::merged`]): what
    /// [`Design::source_body`] and [`Design::features`] describe.
    pub(crate) opened: std::sync::Arc<Vec<Shape>>,
    /// The timeline the design was rebuilt from ([`Design::features`]).
    pub(crate) history: Option<std::sync::Arc<crate::features::History>>,
    /// The defeatures applied ([`Design::defeatured`]) and the design as opened before them.
    pub(crate) defeat: Option<std::sync::Arc<crate::defeature::Applied>>,
    /// What the midsurfaces made ([`Design::midsurfaced`]), in order.
    pub(crate) mids: Vec<crate::midsurface::MidsurfaceReport>,
    /// The midsurfaces last built from [`Design::source`], which partitions and merges do not
    /// change: built once, not at every cut.
    pub(crate) built: std::sync::Arc<Vec<crate::midsurface::Built>>,
}

/// A feature of the design that failed to rebuild.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FeatureError {
    pub feature: String,
    pub message: String,
    /// The bodies that may differ from the design as SolidCraft builds it: those the feature
    /// names, or every body when it names none of them.
    pub bodies: Vec<String>,
}

impl FeatureError {
    /// One line for the person opening the design, naming the bodies it may change.
    pub fn warning(&self) -> String {
        // The message is SolidCraft's own, in the design's units.
        format!("{} failed to build, so {} may differ from the design (SolidCraft: {})", self.feature, quoted(&self.bodies), self.message)
    }
}

fn quoted(bodies: &[String]) -> String {
    match bodies {
        [] => "the design".into(),
        [b] => format!("body \"{b}\""),
        _ => format!("bodies {}", bodies.iter().map(|b| format!("\"{b}\"")).collect::<Vec<_>>().join(", ")),
    }
}

/// The bodies of `bodies` that `feature` names anywhere in its saved form (targets, tools,
/// selections); all of them when it names none.
fn bodies_of(feature: Option<&solidcraft_doc::Feature>, bodies: &[Shape]) -> Vec<String> {
    fn strings<'a>(v: &'a serde_json::Value, out: &mut Vec<&'a str>) {
        match v {
            serde_json::Value::String(s) => out.push(s),
            serde_json::Value::Array(a) => a.iter().for_each(|v| strings(v, out)),
            serde_json::Value::Object(o) => o.values().for_each(|v| strings(v, out)),
            _ => {}
        }
    }
    let value = feature.and_then(|f| serde_json::to_value(f).ok()).unwrap_or_default();
    let mut named = Vec::new();
    strings(&value, &mut named);
    let hit: Vec<String> = bodies.iter().filter(|b| named.contains(&b.name.as_str())).map(|b| b.name.clone()).collect();
    if hit.is_empty() { bodies.iter().map(|b| b.name.clone()).collect() } else { hit }
}

impl Design {
    pub fn body(&self, name: &str) -> Option<&Shape> {
        self.bodies.iter().find(|b| b.name == name)
    }

    /// The body `name` of the design as opened (before any partition), with its merged faces.
    pub fn source_body(&self, name: &str) -> Option<&Shape> {
        self.opened.iter().find(|b| b.name == name)
    }

    /// The body of the design as opened that `name` is, or that partitions cut it from
    /// (`Base` for `Base/a/b1`), or a midsurface stands for (`Base` for `Base/Mid`).
    pub fn source_of(&self, name: &str) -> Option<&str> {
        self.source
            .iter()
            .map(|b| b.name.as_str())
            .filter(|s| name == *s || name.strip_prefix(s).is_some_and(|rest| rest.starts_with('/')))
            .max_by_key(|s| s.len())
    }

    /// The body of the design as opened that `name` is, or that partitions cut it from; `None`
    /// for a surface body a midsurface made (which [`Design::source_of`] tells the solid of) and
    /// for a body the design does not have.
    pub fn cell_source(&self, name: &str) -> Option<&str> {
        let source = self.source_of(name)?;
        let path = name.strip_prefix(source)?;
        path.split('/').skip(1).all(fieldcraft_model::virtual_faces::cell_like).then_some(source)
    }
}

/// The newest design format the pinned SolidCraft reads (and the one it writes).
pub const DESIGN_FORMAT: u32 = solidcraft_doc::format::FORMAT;

/// B-rep CAD files this build reads as one import feature ([`crate::formats::Source::Brep`]):
/// STEP and IGES, and FreeCAD and Rhino in native builds.
pub fn is_exchange_file(path: &str) -> bool {
    crate::formats::source_of(path) == Some(crate::formats::Source::Brep)
}

/// Byte limit for a design source, applied before reading its contents.
pub fn design_file_limit(path: &str) -> usize {
    if is_exchange_file(path) { solidcraft_io::MAX_STEP_BYTES } else { MAX_DESIGN_BYTES }
}

/// Open a geometry source, including a packed model's in-memory copy. SolidCraft's
/// import feature carries the exact bodies of each occurrence already placed in world coordinates.
/// What the reader noted comes back as [`ImportNotes`], to explain in the display units.
pub fn open_geometry(path: &str, bytes: &[u8]) -> Result<(Design, ImportNotes)> {
    if crate::formats::source_of(path) == Some(crate::formats::Source::Triangles) {
        let name = std::path::Path::new(path).file_name().map_or_else(|| path.into(), |n| n.to_string_lossy());
        return Err(crate::Error::Invalid(format!("{}; import it with geometry.import.mesh", crate::formats::no_brep(&name))));
    }
    if !is_exchange_file(path) {
        return open_design(bytes).map(|d| {
            let mut warnings = d.newer_warnings.clone();
            warnings.extend(d.instance_warnings.iter().cloned());
            (d, ImportNotes { warnings, ..ImportNotes::default() })
        });
    }
    let imported = guard("read CAD exchange", || solidcraft_io::step_import_feature(bytes, path).map_err(|e| KernelError::Invalid(e.to_string())))
        .map_err(|e| crate::Error::Invalid(format!("cannot open `{path}`: {e}")))?;
    let skip: Vec<u64> = match &imported.kind {
        solidcraft_doc::FeatureKind::Import { skip, .. } => skip.clone(),
        _ => Vec::new(),
    };
    let mut doc = Document::new(&imported.name);
    let id = doc.add_feature(imported.kind, Some(&imported.name)).map_err(|e| crate::Error::Invalid(format!("import `{path}`: {e}")))?;
    let feature = doc.feature_mut(id).ok_or_else(|| crate::Error::Failed(format!("missing import feature for `{path}`")))?;
    feature.body_names = imported.body_names;
    let mut design = rebuild_with_body_names(&doc, BodyNames::Exchange).map_err(|e| crate::Error::Failed(format!("import `{path}`: {e}")))?;
    if let Some(error) = design.errors.first() {
        return Err(crate::Error::Invalid(format!("cannot build `{path}`: {}", error.message)));
    }
    if design.bodies.is_empty() {
        return Err(crate::Error::Invalid(format!("no bodies in `{path}`")));
    }
    let extracted = crate::instances::from_step(&imported.import, &skip, &design.bodies);
    design.source_instances = std::sync::Arc::new(extracted.instances.clone());
    design.instances = extracted.instances;
    let hidden = design.bodies.iter().zip(imported.invisible).filter(|(_, hidden)| *hidden).map(|(b, _)| b.name.clone()).collect();
    // The reader's findings by kind and part; its warnings carry the same lines after those of
    // an IGES file's conversion, which no finding stands for.
    let issues: Vec<ReaderIssue> = imported.import.report.issues.iter().map(reader_issue).collect();
    let converted = imported.warnings.len().saturating_sub(imported.import.warnings.len());
    let lines = imported.warnings.iter().take(converted).cloned().collect();
    Ok((design, ImportNotes { issues, lines, hidden, warnings: extracted.warnings }))
}

/// SolidCraft's finding as [`ReaderIssue`]: the part by its name in the file, else by its item.
fn reader_issue(i: &solidcraft_kernel::ImportIssue) -> ReaderIssue {
    use solidcraft_kernel::IssueKind as K;
    let kind = match i.kind {
        K::NotImported => ReaderKind::NotImported,
        K::Refused => ReaderKind::Refused,
        K::ImportedAsSurfaces => ReaderKind::ImportedAsSurfaces,
        K::FaceLeftOut => ReaderKind::FaceLeftOut,
        K::OpenBody => ReaderKind::OpenBody,
        K::FacesNotShown => ReaderKind::FacesNotShown,
        K::NeedsRepair => ReaderKind::NeedsRepair,
        K::Repaired => ReaderKind::Repaired,
        K::UnitAssumed => ReaderKind::UnitAssumed,
        K::PositionUnitAssumed => ReaderKind::PositionUnitAssumed,
        K::File => ReaderKind::File,
    };
    let part = match (i.part.trim(), i.item) {
        ("", Some(item)) if kind != ReaderKind::File => Some(format!("#{item}")),
        ("", _) => None,
        (name, _) => Some(name.to_string()),
    };
    ReaderIssue { kind, part, faces: i.faces, times: i.times, detail: i.detail.clone() }
}

/// Container-only blob reference fields written by `solidcraft_io::write_design_container`.
/// In a `.solidcraft` container, `step_blob` and `records_blob` are hydrated on `import` features
/// and `mesh_blob` on entries of `meshes` inside `mesh_import` features; all other nested
/// occurrences (and any occurrence in plain JSON or with a non-reference value) are refused on
/// newer designs.
const CONTAINER_ONLY_KEYS: [&str; 7] = ["step_blob", "records_blob", "mesh_blob", "image_blob", "points_blob", "hdr_blob", "texture_blob"];

#[derive(Clone, Copy, PartialEq, Eq)]
enum ContainerScanCtx {
    Root,
    ComponentsArray,
    ComponentObject,
    FeaturesArray,
    FeatureObject,
    MeshImportMeshesArray,
    MeshImportMeshItem,
    Other,
}

fn find_nested_container_key(
    val: &serde_json::Value,
    path: &str,
    index_path: &str,
    ctx: ContainerScanCtx,
    is_container: bool,
    found: &mut Vec<String>,
    allowed_hydrated: &mut std::collections::BTreeSet<String>,
) {
    use serde_json::Value;
    match val {
        Value::Object(map) => {
            let ftype = map.get("type").and_then(Value::as_str);
            for (k, v) in map {
                if ctx == ContainerScanCtx::Root && !matches!(k.as_str(), "features" | "links" | "components") {
                    continue;
                }
                let inner = if path.is_empty() { k.clone() } else { format!("{path}.{k}") };
                let inner_idx = if index_path.is_empty() { k.clone() } else { format!("{index_path}.{k}") };
                if !path.is_empty() && CONTAINER_ONLY_KEYS.contains(&k.as_str()) {
                    let is_ref = v.as_str().is_some_and(|s| !s.is_empty());
                    let allowed_import_blob = is_container
                        && is_ref
                        && ctx == ContainerScanCtx::FeatureObject
                        && ftype == Some("import")
                        && matches!(k.as_str(), "step_blob" | "records_blob");
                    let allowed_mesh = is_container && is_ref && ctx == ContainerScanCtx::MeshImportMeshItem && k == "mesh_blob";
                    if allowed_import_blob || allowed_mesh {
                        allowed_hydrated.insert(inner);
                        allowed_hydrated.insert(inner_idx);
                    } else {
                        found.push(format!("field `{inner}`"));
                    }
                    continue;
                }
                let next_ctx = match (ctx, k.as_str()) {
                    (ContainerScanCtx::Root | ContainerScanCtx::ComponentObject, "features") => ContainerScanCtx::FeaturesArray,
                    (ContainerScanCtx::Root, "components") => ContainerScanCtx::ComponentsArray,
                    (ContainerScanCtx::FeatureObject, "meshes") if ftype == Some("mesh_import") => ContainerScanCtx::MeshImportMeshesArray,
                    _ => ContainerScanCtx::Other,
                };
                find_nested_container_key(v, &inner, &inner_idx, next_ctx, is_container, found, allowed_hydrated);
            }
        }
        Value::Array(items) => {
            let elem_ctx = match ctx {
                ContainerScanCtx::ComponentsArray => ContainerScanCtx::ComponentObject,
                ContainerScanCtx::FeaturesArray => ContainerScanCtx::FeatureObject,
                ContainerScanCtx::MeshImportMeshesArray => ContainerScanCtx::MeshImportMeshItem,
                _ => ContainerScanCtx::Other,
            };
            for (i, item) in items.iter().enumerate() {
                let label = item.get("name").and_then(Value::as_str).map_or_else(|| i.to_string(), str::to_owned);
                find_nested_container_key(
                    item,
                    &format!("{path}[{label}]"),
                    &format!("{index_path}[{i}]"),
                    elem_ctx,
                    is_container,
                    found,
                    allowed_hydrated,
                );
            }
        }
        _ => {}
    }
}

/// Open a design from its file bytes (a `.solidcraft` container or a JSON design) and rebuild it.
///
/// A design saved by a newer SolidCraft than [`DESIGN_FORMAT`] (`doc.newer_file`) opens with a
/// warning in [`Design::newer_warnings`] when every feature was read and built and nothing left
/// out can change a solid, a placement or a face name; else it is [`crate::Error::NewerDesign`].
///
/// That does not prove the solids are SolidCraft's. A newer format can give a saved value another
/// meaning without a new field (format 96 builds a new extrusion's `touching: one_body` as one
/// body, which format 95 ignores), and a released design does not list such changes: only its
/// number says that there may be some, so the warning asks to compare the bodies.
pub fn open_design(bytes: &[u8]) -> Result<Design> {
    let doc = guard("read design", || solidcraft_io::read_design(bytes).map_err(|e| KernelError::Invalid(format!("not a readable design: {e}"))))
        .map_err(|e| match saved_header(bytes) {
            Some((format, newer)) if format > DESIGN_FORMAT || newer => {
                crate::Error::NewerDesign { format, reads: DESIGN_FORMAT, reason: Some(reader_reason(&e.to_string()).to_owned()) }
            }
            _ => e.into(),
        })?;
    let Some(newer) = &doc.newer_file else { return rebuild(&doc) };
    let is_container = solidcraft_io::is_design_container(bytes);
    let mut raw_top_keys: Option<std::collections::BTreeSet<String>> = None;
    let mut allowed_hydrated = std::collections::BTreeSet::new();
    if let Some(raw_json) = extract_document_json(bytes)
        && let Ok(raw_val) = serde_json::from_slice::<serde_json::Value>(&raw_json)
    {
        if let Some(map) = raw_val.as_object() {
            raw_top_keys = Some(map.keys().cloned().collect());
        }
        let mut nested = Vec::new();
        find_nested_container_key(&raw_val, "", "", ContainerScanCtx::Root, is_container, &mut nested, &mut allowed_hydrated);
        if !nested.is_empty() {
            return Err(crate::Error::NewerDesign { format: newer.format, reads: DESIGN_FORMAT, reason: Some(listed(&nested)) });
        }
    }
    let emptied = check_newer_before_rebuild(&doc, newer, raw_top_keys.as_ref(), &allowed_hydrated)?;
    let mut design = rebuild(&doc)?;
    if let Some(err) = design.errors.first() {
        return Err(crate::Error::NewerDesign {
            format: newer.format,
            reads: DESIGN_FORMAT,
            reason: Some(format!("feature `{}` failed to rebuild: {}", err.feature, err.message)),
        });
    }
    design.newer_warnings = vec![newer_design_warning(newer, &emptied, &allowed_hydrated)];
    Ok(design)
}

/// Why SolidCraft's reader could not read a newer design, without its own advice to update
/// SolidCraft (the person has the newer one; it is FieldCraft that is older).
fn reader_reason(error: &str) -> &str {
    let why = error.split_once("can't read it: ").map_or(error, |(_, why)| why);
    why.strip_suffix(". Update SolidCraft to open it").unwrap_or(why)
}

/// How many names a refusal or a warning lists before it counts the rest.
const LISTED: usize = 5;

fn listed(names: &[String]) -> String {
    let shown = names.iter().take(LISTED).cloned().collect::<Vec<_>>().join("; ");
    match names.len().saturating_sub(LISTED) {
        0 => shown,
        more => format!("{shown}; and {more} more"),
    }
}

/// The container parts that hold no solid of their own: blobs, kept only when something left out
/// (judged by itself) names them, drawings, review pictures and signatures.
const NON_SOLID_PARTS: [&str; 4] = ["blobs/", "drawings/", "markups/", "provenance/"];

/// Refuse a newer design before rebuilding when a feature is unread, or when something left out
/// could change a solid, a placement or a face name. Returns the fields left out that hold only
/// something empty, for the warning.
fn check_newer_before_rebuild(
    doc: &Document,
    newer: &solidcraft_doc::newer_file::NewerFile,
    raw_top_keys: Option<&std::collections::BTreeSet<String>>,
    allowed_hydrated: &std::collections::BTreeSet<String>,
) -> Result<Vec<String>> {
    let refuse = |reason: String| Err(crate::Error::NewerDesign { format: newer.format, reads: DESIGN_FORMAT, reason: Some(reason) });
    for feature in &doc.features {
        if let solidcraft_doc::FeatureKind::NewerFileFeature { raw } = &feature.kind {
            return refuse(format!("unread feature `{}` ({})", feature.name, raw.kind()));
        }
    }
    if let Some(what) = newer.not_understood.iter().find(|what| !is_non_solid_omission(what, raw_top_keys, allowed_hydrated)) {
        return refuse(what.clone());
    }
    // The reader fills in a missing feature list without saying so.
    if doc.features.is_empty() {
        return refuse("no feature of it could be read".into());
    }
    if newer.container.is_some() {
        return refuse("unknown container format".into());
    }
    if let Some((name, _)) = newer.parts.iter().find(|(name, _)| !NON_SOLID_PARTS.iter().any(|known| name.starts_with(known))) {
        return refuse(format!("unknown container part `{name}`"));
    }
    // A development build's design names every unreleased change of its build, used or not.
    let unknown: Vec<String> = newer.unknown_changes.iter().filter(|c| *c != NEWER_DRAWING).map(|c| format!("`{c}`")).collect();
    if !unknown.is_empty() {
        return refuse(format!("format changes this version doesn't know: {}", listed(&unknown)));
    }
    let Dropped { set, empty } = dropped_values(doc)?;
    if !set.is_empty() {
        return refuse(listed(&set));
    }
    Ok(empty)
}

/// The change SolidCraft's reader names for a design whose drawings alone are newer.
const NEWER_DRAWING: &str = "a newer drawing format";

/// Fields the reader dropped without naming them in `NewerFile::not_understood`, which leaves out
/// those that hold `false`, `0` or something empty.
#[derive(Default)]
struct Dropped {
    /// `false` and `0`: SolidCraft leaves a field out while it holds its default, so one saved like
    /// this means something else than no field (as `heal: false` of a deleted face does).
    set: Vec<String>,
    /// An empty text, list or record: nothing recorded yet (a cut's `name_kept_by` until it splits
    /// a body).
    empty: Vec<String>,
}

fn dropped_values(doc: &Document) -> Result<Dropped> {
    use solidcraft_doc::FeatureKind;
    // Without the large payloads, which the comparison does not need.
    let mut light = doc.clone();
    light.drawings.clear();
    light.point_clouds.clear();
    for feature in &mut light.features {
        match &mut feature.kind {
            FeatureKind::Import { step, .. } => *step = "".into(),
            FeatureKind::MeshImport { meshes, .. } => {
                for mesh in meshes {
                    mesh.positions = Vec::new().into();
                    mesh.triangles = Vec::new().into();
                    mesh.corner_normals = Vec::new().into();
                }
            }
            _ => {}
        }
    }
    let read = serde_json::to_value(&light).map_err(|e| crate::Error::Failed(format!("compare the design with its file: {e}")))?;
    let mut saved = read.clone();
    // What the next save would put back is what the reader dropped.
    solidcraft_doc::newer_file::restore(&light, &mut saved);
    let mut dropped = Dropped::default();
    find_dropped(&read, &saved, "", &mut dropped);
    Ok(dropped)
}

fn find_dropped(read: &serde_json::Value, saved: &serde_json::Value, path: &str, dropped: &mut Dropped) {
    use serde_json::Value;
    match (read, saved) {
        (Value::Object(read), Value::Object(saved)) => {
            for (key, value) in saved {
                let known = read.get(key);
                if known == Some(value) || (path.is_empty() && is_non_solid_key(key)) {
                    continue;
                }
                let inner = if path.is_empty() { key.clone() } else { format!("{path}.{key}") };
                match (known, value) {
                    (Some(known), _) => find_dropped(known, value, &inner, dropped),
                    (None, Value::Bool(false)) => dropped.set.push(format!("field `{inner}`")),
                    (None, Value::Number(n)) if n.as_f64() == Some(0.0) => dropped.set.push(format!("field `{inner}`")),
                    (None, Value::String(text)) if text.is_empty() => dropped.empty.push(format!("empty field `{inner}`")),
                    (None, Value::Array(list)) if list.is_empty() => dropped.empty.push(format!("empty field `{inner}`")),
                    (None, Value::Object(record)) if record.is_empty() => dropped.empty.push(format!("empty field `{inner}`")),
                    // `null` is no field; the rest is in `not_understood`.
                    _ => {}
                }
            }
        }
        (Value::Array(read), Value::Array(saved)) => {
            for (i, (read, saved)) in read.iter().zip(saved).enumerate() {
                if read != saved {
                    let name = saved.get("name").and_then(Value::as_str).map_or_else(|| i.to_string(), str::to_owned);
                    find_dropped(read, saved, &format!("{path}[{name}]"), dropped);
                }
            }
        }
        _ => {}
    }
}

/// The warning of a newer design that opened: what its number means, and what was left out.
fn newer_design_warning(
    newer: &solidcraft_doc::newer_file::NewerFile,
    emptied: &[String],
    allowed_hydrated: &std::collections::BTreeSet<String>,
) -> String {
    let mut text = if newer.format > newer.reads_up_to {
        format!(
            "This design was saved by a newer SolidCraft (format {}); this FieldCraft reads up to {}. Every feature was read and built, but a \
             newer format can also change what a saved feature builds: compare the bodies with SolidCraft's before relying on them.",
            newer.format, newer.reads_up_to
        )
    } else {
        "This design holds a drawing saved by a newer SolidCraft.".to_string()
    };
    let is_hydrated = |what: &str| what.strip_prefix("field `").and_then(|s| s.strip_suffix('`')).is_some_and(|p| allowed_hydrated.contains(p));
    let left_out: Vec<String> = newer.not_understood.iter().filter(|what| !is_hydrated(what)).chain(emptied).cloned().collect();
    if !left_out.is_empty() {
        text.push_str(&format!(" Left out: {}.", listed(&left_out)));
    }
    text
}

/// Whether a `NewerFile::not_understood` entry names something that cannot change a rebuilt solid
/// body, component placement, or persistent face name. When in doubt, returns `false`.
fn is_non_solid_omission(
    what: &str,
    raw_top_keys: Option<&std::collections::BTreeSet<String>>,
    allowed_hydrated: &std::collections::BTreeSet<String>,
) -> bool {
    if what.starts_with("drawing `") && what.contains(" (saved by a newer SolidCraft, drawing format ") {
        return true;
    }
    if let Some(rest) = what.strip_prefix("section `")
        && let Some((key, tail)) = rest.split_once("` (")
        && tail.ends_with(')')
    {
        return is_non_solid_key(key);
    }
    if let Some(path) = what.strip_prefix("field `").and_then(|s| s.strip_suffix('`')) {
        if allowed_hydrated.contains(path) {
            return true;
        }
        if raw_top_keys.is_some_and(|keys| keys.contains(path)) {
            return is_non_solid_key(path);
        }
        let root = path.split(['.', '[', '#']).next().unwrap_or("");
        return is_non_solid_key(root);
    }
    false
}

/// Top-level `Document` keys that hold drawings, views, annotations, looks or notes for people.
/// SolidCraft builds and places nothing from them, and FieldCraft reads none of them but a body's
/// look, for its colour (a design's materials are not a model's). The timeline's folders
/// (`timeline_groups`) are not here: a configuration suppresses features by folder.
fn is_non_solid_key(key: &str) -> bool {
    matches!(
        key,
        "drawings"
            | "canvases"
            | "point_clouds"
            | "render"
            | "metadata"
            | "favorites"
            | "param_comments"
            | "user_parameter_groups"
            | "deleted_feature_names"
            | "browser_groups"
            | "browser_order"
            | "named_views"
            | "named_selections"
            | "home_view"
            | "saved_sections"
            | "plane_extents"
            | "view_frame"
            | "notes"
            | "annotations"
            | "welds"
            | "weld_execution_class"
            | "bend_notes"
            | "materials"
            | "file_materials"
            | "user_materials"
            | "appearances"
    )
}

fn extract_document_json(bytes: &[u8]) -> Option<std::borrow::Cow<'_, [u8]>> {
    use std::io::Read;
    if bytes.len() > MAX_DESIGN_BYTES {
        return None;
    }
    if solidcraft_io::is_design_container(bytes) {
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).ok()?;
        let mut out = Vec::new();
        zip.by_name("document.json").ok()?.take(MAX_DESIGN_BYTES as u64).read_to_end(&mut out).ok()?;
        Some(std::borrow::Cow::Owned(out))
    } else {
        Some(std::borrow::Cow::Borrowed(bytes))
    }
}

/// The format a design file says it has (`"format": "solidcraft/N"`) and whether its `format` or
/// `format_pending` is newer than this build, in a JSON design or in a container's `document.json`.
/// Read only when SolidCraft refused the file, to tell a newer design from a broken one.
fn saved_header(bytes: &[u8]) -> Option<(u32, bool)> {
    #[derive(serde::Deserialize)]
    struct Head {
        format: String,
    }
    let json = extract_document_json(bytes)?;
    let head: Head = serde_json::from_slice(&json).ok()?;
    let format = solidcraft_doc::format::version_of(&head.format)?;
    let newer = std::str::from_utf8(&json).ok().is_some_and(solidcraft_doc::format::says_newer);
    Some((format, newer))
}

/// Rebuild an in-memory document (the design half of [`open_design`]).
pub(crate) fn rebuild(doc: &Document) -> Result<Design> {
    rebuild_with_body_names(doc, BodyNames::Design)
}

enum BodyNames {
    Design,
    Exchange,
}

fn rebuild_with_body_names(doc: &Document, naming: BodyNames) -> Result<Design> {
    let model = guard("rebuild design", || {
        let mut m = Model::new();
        m.evaluate(doc);
        Ok(m)
    })?;
    // Placed in the world: a component's bodies through every occurrence of it (an instance is a
    // body of its own, named after its occurrence path), as SolidCraft displays and exports them.
    let state = guard("place components", || {
        solidcraft_doc::world_state(doc, &model.state()).map_err(|e| KernelError::Failed(format!("place components: {e}")))
    })?;
    let mut history = crate::features::History {
        doc: doc.clone(),
        state: model.state(),
        placed_sketches: state.sketches.iter().map(|ss| (ss.feature, ss.clone())).collect(),
        errors: model.results.iter().filter(|r| !r.skipped).filter_map(|r| Some((r.id, r.error.clone()?))).collect(),
        renamed: Vec::new(),
    };
    let mut bodies = Vec::with_capacity(state.bodies.len());
    for b in &state.bodies {
        let faces = guard("name faces", || {
            let names = naming::face_names(b);
            Ok(names
                .iter()
                .enumerate()
                .map(|(i, name)| Face { name: name.clone(), exact: naming::face_name_exact(b, i), members: Vec::new(), kept_surface: None })
                .collect())
        })?;
        let color = doc.model_body_look(b).map(|look| look.color);
        bodies.push(Shape { name: b.name.clone(), body: b.body.clone(), faces, face_map: Vec::new(), cuts: Vec::new(), color });
    }
    // A feature that failed leaves a different solid than SolidCraft's: each one names the bodies
    // it would have changed, so opening never hands back a silently different solid.
    let errors: Vec<FeatureError> = model
        .results
        .iter()
        .filter(|r| !r.skipped)
        .filter_map(|r| {
            let message = r.error.clone()?;
            let bodies = bodies_of(doc.features.iter().find(|f| f.id == r.id), &bodies);
            Some(FeatureError { feature: r.name.clone(), message, bodies })
        })
        .collect();
    // The errors name the bodies as SolidCraft does; they follow the pieces' new names.
    let renamed = match naming {
        BodyNames::Design => number_split_bodies(&mut bodies),
        // A numeric suffix in a CAD product name belongs to the source. It does not identify
        // pieces of a FieldCraft split, and must not change when occurrences move past each other.
        BodyNames::Exchange => Vec::new(),
    };
    let errors = errors
        .into_iter()
        .map(|mut e| {
            for b in &mut e.bodies {
                if let Some((_, new)) = renamed.iter().find(|(old, _)| old == b) {
                    *b = new.clone();
                }
            }
            e
        })
        .collect();
    history.renamed.clone_from(&renamed);
    let extracted = match naming {
        BodyNames::Design => crate::instances::from_solidcraft(doc, &model.state(), &renamed)?,
        BodyNames::Exchange => crate::instances::Extracted { instances: Vec::new(), warnings: Vec::new() },
    };
    Ok(Design {
        name: doc.name.clone(),
        source: std::sync::Arc::new(bodies.clone()),
        opened: std::sync::Arc::new(bodies.clone()),
        bodies,
        errors,
        cuts: Vec::new(),
        source_instances: std::sync::Arc::new(extracted.instances.clone()),
        instances: extracted.instances,
        instance_warnings: extracted.warnings,
        newer_warnings: Vec::new(),
        history: Some(std::sync::Arc::new(history)),
        defeat: None,
        mids: Vec::new(),
        built: Default::default(),
    })
}

/// A body name without the suffixes SolidCraft gives the pieces of a split body: ` (1)` for the
/// new piece and `'` for a piece kept under its old name, any number of times
/// (`Bracket (1) (1)' (1)` → `Bracket`).
pub(crate) fn split_base(name: &str) -> &str {
    let mut s = name;
    loop {
        let t = s.trim_end_matches('\'');
        let t = match t.strip_suffix(')').and_then(|r| r.rsplit_once(" (")) {
            Some((head, n)) if !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()) => head,
            _ => t,
        };
        if t.len() == s.len() || t.is_empty() {
            return s;
        }
        s = t;
    }
}

/// Name the pieces of a body split in the design `<body>.1`, `<body>.2`, … by position, instead
/// of the suffixes the splits stacked up (`Bracket (1) (1)' (1)`), which say nothing about where
/// a piece is. Pieces are ordered by centroid, x first, then y, then z, on a grid of a millionth
/// of their spread, so the names follow the geometry, not the order of the design's timeline. A
/// group is left as it is when one of the new names is a body's name already. The pieces keep
/// the group's places in the list of bodies, in the order of their numbers. Returns each
/// renamed body's (old, new) name.
fn number_split_bodies(bodies: &mut [Shape]) -> Vec<(String, String)> {
    let mut renamed = Vec::new();
    let mut groups: std::collections::BTreeMap<String, Vec<usize>> = std::collections::BTreeMap::new();
    for (i, b) in bodies.iter().enumerate() {
        groups.entry(split_base(&b.name).to_string()).or_default().push(i);
    }
    for (base, mut members) in groups {
        if members.len() < 2 || members.iter().all(|&i| bodies.get(i).is_none_or(|b| b.name == base)) {
            continue;
        }
        let names: Vec<String> = (1..=members.len()).map(|k| format!("{base}.{k}")).collect();
        if bodies.iter().any(|b| names.contains(&b.name)) {
            continue;
        }
        let centroid = |i: usize| bodies.get(i).and_then(|b| b.measure().ok()).map_or([0.0; 3], |m| m.centroid);
        let centres: Vec<[f64; 3]> = members.iter().map(|&i| centroid(i)).collect();
        let spread = (0..3)
            .map(|k| {
                let (lo, hi) = centres.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| (lo.min(c[k]), hi.max(c[k])));
                hi - lo
            })
            .fold(0.0f64, f64::max);
        let grid = if spread.is_finite() && spread > 0.0 { spread * GRID } else { 1.0 };
        let key = |j: usize| centres.get(j).map_or([0; 3], |c| c.map(|v| (v / grid).round() as i64));
        let mut order: Vec<usize> = (0..members.len()).collect();
        order.sort_by_key(|&j| (key(j), j));
        // The group keeps its places in the list, now in the order of the numbers.
        let ordered: Vec<Shape> = order.into_iter().filter_map(|j| members.get(j).and_then(|&i| bodies.get(i)).cloned()).collect();
        members.sort_unstable();
        for ((slot, mut shape), name) in members.into_iter().zip(ordered).zip(names) {
            renamed.push((std::mem::replace(&mut shape.name, name.clone()), name));
            if let Some(b) = bodies.get_mut(slot) {
                *b = shape;
            }
        }
    }
    renamed
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn step_places_both_occurrences_and_preserves_the_faces() {
        let bytes = crate::sample::step_assembly(10.0).unwrap();
        let (d, _) = open_geometry("pair.StP", &bytes).unwrap();
        assert_eq!(d.bodies.len(), 2);
        assert_ne!(d.bodies[0].name, d.bodies[1].name);
        let mut centres = Vec::new();
        for b in &d.bodies {
            assert_eq!(b.faces().len(), 6);
            assert_eq!(b.faces().iter().map(|f| &f.name).collect::<std::collections::BTreeSet<_>>().len(), 6);
            let m = b.measure().unwrap();
            assert!((m.volume - 24.0).abs() < 1e-8);
            centres.push(m.centroid[0]);
        }
        centres.sort_by(f64::total_cmp);
        assert!((centres[0] - 1.0).abs() < 1e-8 && (centres[1] - 11.0).abs() < 1e-8, "{centres:?}");
    }

    #[test]
    fn step_visibility_warning_names_only_the_hidden_body() {
        use solidcraft_kernel::{ExportBody, StepHeader, step_export_bodies};
        let left = crate::block([0.0; 3], [1.0; 3]).unwrap();
        let right = crate::block([2.0; 3], [3.0; 3]).unwrap();
        let solids =
            [ExportBody { name: "Left".into(), body: &left.body, color: None }, ExportBody { name: "Right".into(), body: &right.body, color: None }];
        let text = guard("write two STEP solids", || step_export_bodies(&solids, &StepHeader::default())).unwrap();
        let next = text.lines().filter_map(|l| l.split_once('=')?.0.trim().strip_prefix('#')?.parse::<u64>().ok()).max().unwrap() + 1;
        // Hide each source solid in turn to exercise both positions in the imported body list.
        for name in ["Left", "Right"] {
            let solid = text.lines().find(|line| line.contains(&format!("MANIFOLD_SOLID_BREP('{name}',"))).unwrap();
            let id = solid.split_once('=').unwrap().0.trim();
            let mut hidden = text.clone();
            hidden.insert_str(text.rfind("ENDSEC;").unwrap(), &format!("#{next}=INVISIBILITY(({id}));\n"));
            let (design, notes) = open_geometry("pair.step", hidden.as_bytes()).unwrap();
            let names: Vec<_> = design.bodies.iter().map(|body| body.name.as_str()).collect();
            assert_eq!(names, ["Left", "Right"]);
            assert_eq!(notes.hidden, [name]);
        }
    }

    #[test]
    fn cad_product_names_with_numeric_suffixes_remain_distinct() {
        use solidcraft_kernel::{ExportBody, StepHeader, step_export_bodies};
        let left = crate::block([0.0; 3], [1.0; 3]).unwrap();
        let right = crate::block([2.0; 3], [3.0; 3]).unwrap();
        let solids = [
            ExportBody { name: "Housing (7)".into(), body: &left.body, color: None },
            ExportBody { name: "Housing (3)".into(), body: &right.body, color: None },
        ];
        let text = guard("write numbered products", || step_export_bodies(&solids, &StepHeader::default())).unwrap();
        let (d, _) = open_geometry("housings.step", text.as_bytes()).unwrap();
        assert_eq!(d.bodies.len(), 2);
        assert!(d.body("Housing (7)").unwrap().measure().unwrap().centroid[0] < 1.0);
        assert!(d.body("Housing (3)").unwrap().measure().unwrap().centroid[0] > 2.0);
    }

    #[test]
    fn iges_retains_the_geometry_and_unreadable_exchange_is_an_error() {
        let bytes = crate::sample::iges_block().unwrap();
        let (d, _) = open_geometry("pad.IGS", &bytes).unwrap();
        assert_eq!(d.bodies.len(), 1);
        assert!((d.bodies[0].measure().unwrap().volume - 24.0).abs() < 1e-8);
        for file in ["broken.step", "broken.IGES"] {
            assert!(open_geometry(file, b"malformed geometry").unwrap_err().to_string().contains(file));
        }
    }

    /// The block `Pad` written as STEP, with its first plane's origin moved `by` mm along the
    /// plane's normal: its edges then lie off that face's surface.
    fn moved_face(by: f64) -> String {
        use solidcraft_kernel::{ExportBody, StepHeader, step_export_bodies};
        let pad = crate::block([0.0; 3], [10.0; 3]).unwrap();
        let text =
            guard("write a block", || step_export_bodies(&[ExportBody { name: "Pad".into(), body: &pad.body, color: None }], &StepHeader::default()))
                .unwrap();
        let line = |id: &str| text.lines().find(|l| l.starts_with(&format!("#{id}="))).unwrap();
        let refs = |l: &str| -> Vec<String> { l.split('#').skip(2).map(|r| r.chars().take_while(char::is_ascii_digit).collect()).collect() };
        let plane = text.lines().find(|l| l.contains("=PLANE(")).unwrap();
        let axis = refs(plane);
        let placement = refs(line(&axis[0]));
        let (point, normal) = (line(&placement[0]), line(&placement[1]));
        let numbers =
            |l: &str| -> Vec<f64> { l.rsplit_once('(').unwrap().1.trim_end_matches("));").split(',').map(|x| x.trim().parse().unwrap()).collect() };
        let moved: Vec<String> = numbers(point).iter().zip(numbers(normal)).map(|(p, n)| format!("{:.9}", p + n * by)).collect();
        text.replace(point, &format!("#{}=CARTESIAN_POINT('',({}));", placement[0], moved.join(",")))
    }

    /// The real reader's findings on real files reach the notes by their kind, in plain words:
    /// edges a little off a face (a repair), a face far off its edges (left out, and the solid
    /// read as surfaces), records defined twice and a hidden body (the file as a whole).
    #[test]
    fn reader_findings_on_real_files_become_plain_notes() {
        let mm = fieldcraft_model::DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS);
        let texts = |bytes: &[u8]| -> Vec<(crate::ImportLevel, String)> {
            let (_, notes) = open_geometry("pad.step", bytes).unwrap();
            notes.explain(&mm).into_iter().map(|n| (n.level, n.text)).collect()
        };
        let near = texts(moved_face(0.02).as_bytes());
        assert_eq!(near.len(), 1, "{near:#?}");
        assert_eq!(near[0].0, crate::ImportLevel::Info);
        assert!(near[0].1.starts_with("4 edges in solid Pad lie up to 0.020 mm away from the surfaces they bound"), "{near:#?}");
        let far = texts(moved_face(3.0).as_bytes());
        assert_eq!(far.len(), 2, "{far:#?}");
        assert!(far.iter().all(|(level, _)| *level == crate::ImportLevel::Check), "{far:#?}");
        assert!(far[0].1.starts_with("1 face of solid Pad was left out"), "{far:#?}");
        assert!(far[1].1.starts_with("Solid Pad could not be read as a closed solid"), "{far:#?}");
        let mut text = String::from_utf8(crate::sample::step_assembly(10.0).unwrap()).unwrap();
        let solid = text.lines().find(|l| l.contains("MANIFOLD_SOLID_BREP(")).unwrap().to_string();
        let id = solid.split_once('=').unwrap().0.trim().to_string();
        let next = text.lines().filter_map(|l| l.split_once('=')?.0.trim().strip_prefix('#')?.parse::<u64>().ok()).max().unwrap() + 1;
        text.insert_str(text.rfind("ENDSEC;").unwrap(), &format!("{solid}\n#{next}=INVISIBILITY(({id}));\n"));
        let file = texts(text.as_bytes());
        assert_eq!(file.len(), 2, "{file:#?}");
        assert!(file[0].1.starts_with("2 bodies hidden in the CAD model were included"), "{file:#?}");
        assert!(file[1].1.starts_with("The file defines some of its records twice"), "{file:#?}");
    }

    #[test]
    fn split_suffixes_are_stripped() {
        assert_eq!(split_base("Bracket (1) (1)' (1)"), "Bracket");
        assert_eq!(split_base("Bracket (1)'''"), "Bracket");
        assert_eq!(split_base("Bracket"), "Bracket");
        assert_eq!(split_base("Part (a)"), "Part (a)");
        assert_eq!(split_base("(1)"), "(1)");
        assert_eq!(split_base("'''"), "'''");
    }

    #[cfg(feature = "scripts")]
    /// The corpus bracket, split 29 times in the design, opens as `Bracket.1` … `Bracket.30`,
    /// numbered by position.
    #[test]
    fn pieces_of_a_split_body_are_numbered_by_position() {
        let script = include_str!("../../../tests/corpus/filleted-bracket-blocks/recipe.json");
        let d = open_design(&crate::script_design(script).unwrap()).unwrap();
        let names: Vec<&str> = d.bodies.iter().map(|b| b.name.as_str()).collect();
        let expected: Vec<String> = (1..=30).map(|k| format!("Bracket.{k}")).collect();
        assert_eq!(names, expected.iter().map(String::as_str).collect::<Vec<_>>(), "listed in the order of their numbers");
        let x = |n: &str| d.body(n).unwrap().measure().unwrap().centroid[0];
        assert!(x("Bracket.1") <= x("Bracket.30"));
    }
    use crate::sample::{self, Plate};
    use solidcraft_geom::Vec3Geom;

    fn face_areas(shape: &Shape) -> Vec<f64> {
        let mesh = shape.tessellate(0.01).unwrap();
        let mut areas = vec![0.0; shape.faces().len()];
        for (t, f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let [a, b, c] = t.map(|i| {
                let [x, y, z] = mesh.positions[i as usize];
                solidcore_record::Vec3 { x, y, z }
            });
            areas[*f as usize] += 0.5 * (b - a).cross(c - a).len();
        }
        areas
    }

    #[test]
    fn opens_rebuilds_and_tessellates_a_design() {
        let plate = Plate::default();
        let design = open_design(&sample::plate_design(&plate).unwrap()).unwrap();
        assert!(design.errors.is_empty(), "{:?}", design.errors);
        assert_eq!(design.bodies.len(), 1);
        let body = &design.bodies[0];
        let m = body.measure().unwrap();
        let r = plate.hole_diameter / 2.0;
        let expect = (plate.width * plate.depth - std::f64::consts::PI * r * r) * plate.thickness;
        assert!((m.volume - expect).abs() < 1e-3 * expect, "{} vs {expect}", m.volume);
        // Four sides, top, bottom and the hole (one cylindrical face).
        assert_eq!(m.faces, 7);
        assert_eq!(body.faces().len(), 7);
        let mesh = body.tessellate(0.01).unwrap();
        let mut tags = mesh.tri_face.clone();
        tags.sort_unstable();
        tags.dedup();
        assert_eq!(tags.len(), 7);
        assert!(tags.iter().all(|&t| (t as usize) < body.faces().len()));
        // Every face has its own name.
        let mut names: Vec<&str> = body.faces().iter().map(|f| f.name.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), 7, "{names:?}");
    }

    #[test]
    fn face_names_survive_a_parameter_change() {
        let narrow = Plate::default();
        let wide = Plate { width: 70.0, thickness: 15.0, ..Plate::default() };
        let a = open_design(&sample::plate_design(&narrow).unwrap()).unwrap();
        let b = open_design(&sample::plate_design(&wide).unwrap()).unwrap();
        let (a, b) = (&a.bodies[0], &b.bodies[0]);
        let (area_a, area_b) = (face_areas(a), face_areas(b));
        let pi = std::f64::consts::PI;
        // The hole, one face.
        let hole = |p: &Plate| pi * p.hole_diameter * p.thickness;
        let cap = |p: &Plate| p.width * p.depth - pi * p.hole_diameter * p.hole_diameter / 4.0;
        for face in a.faces() {
            let i = a.face_index(&face.name).unwrap() as usize;
            let j = b.face_index(&face.name).unwrap_or_else(|| panic!("{} is gone after the edit", face.name)) as usize;
            // The same face by name: the hole stays the hole, a cap stays a cap, and a side keeps
            // its own dimension (depth sides grow with the thickness only, width sides with both).
            let (x, y) = (area_a[i], area_b[j]);
            let close = |v: f64, e: f64| (v - e).abs() < 0.02 * e;
            let kind = if close(x, hole(&narrow)) {
                assert!(close(y, hole(&wide)), "{}: {y}", face.name);
                "hole"
            } else if close(x, cap(&narrow)) {
                assert!(close(y, cap(&wide)), "{}: {y}", face.name);
                "cap"
            } else if close(x, narrow.width * narrow.thickness) {
                assert!(close(y, wide.width * wide.thickness), "{}: {y}", face.name);
                "width side"
            } else {
                assert!(close(x, narrow.depth * narrow.thickness), "{}: {x}", face.name);
                assert!(close(y, wide.depth * wide.thickness), "{}: {y}", face.name);
                "depth side"
            };
            assert!(face.exact, "{} ({kind}) is named from geometry", face.name);
        }
    }

    fn container_with_document_json(container: &[u8], mut rewrite: impl FnMut(String) -> String) -> Vec<u8> {
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(container)).unwrap();
        let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        for i in 0..zip.len() {
            let mut part = zip.by_index(i).unwrap();
            let name = part.name().unwrap().to_string();
            let mut data = Vec::new();
            std::io::Read::read_to_end(&mut part, &mut data).unwrap();
            if name == "document.json" {
                let text = String::from_utf8(data).unwrap();
                data = rewrite(text).into_bytes();
            }
            out.start_file(name, zip::write::SimpleFileOptions::default()).unwrap();
            std::io::Write::write_all(&mut out, &data).unwrap();
        }
        out.finish().unwrap().into_inner()
    }

    fn bump_format_json(text: &str, format: u32) -> String {
        let bumped = text.replacen(&format!("\"solidcraft/{DESIGN_FORMAT}\""), &format!("\"solidcraft/{format}\""), 1);
        assert_ne!(bumped, text, "the sample design says its format");
        bumped
    }

    #[test]
    fn a_newer_design_opens_when_all_features_read_and_rebuild() {
        let newer = DESIGN_FORMAT + 1;
        let container = sample::plate_design(&Plate::default()).unwrap();
        let base = open_design(&container).unwrap();
        let text = String::from_utf8(solidcraft_io::write_design(&solidcraft_io::read_design(&container).unwrap()).unwrap()).unwrap();
        let json = bump_format_json(&text, newer);

        let opened_json = open_design(json.as_bytes()).unwrap();
        assert_eq!(opened_json.bodies.len(), base.bodies.len());
        assert_eq!(opened_json.bodies[0].faces(), base.bodies[0].faces());
        assert_eq!(opened_json.newer_warnings.len(), 1);
        assert!(opened_json.newer_warnings[0].contains(&format!("format {newer}")), "{:?}", opened_json.newer_warnings);
        assert!(opened_json.newer_warnings[0].contains(&format!("up to {DESIGN_FORMAT}")), "{:?}", opened_json.newer_warnings);

        let (_, geom_notes) = open_geometry("plate.solidcraft", json.as_bytes()).unwrap();
        assert!(
            geom_notes.warnings.iter().any(|w| w.contains(&format!("format {newer}")) && w.contains(&format!("up to {DESIGN_FORMAT}"))),
            "{geom_notes:?}"
        );

        // The same inside a container, as the desktop app saves it.
        let newer_container = container_with_document_json(&container, |doc| bump_format_json(&doc, newer));
        let opened_container = open_design(&newer_container).unwrap();
        assert_eq!(opened_container.bodies[0].faces(), base.bodies[0].faces());
        assert_eq!(opened_container.newer_warnings.len(), 1);

        // A broken design of a format this build reads is still SolidCraft's own error.
        let broken = text.replacen("\"features\"", "\"features\": 1, \"x\"", 1);
        assert!(matches!(open_design(broken.as_bytes()), Err(crate::Error::Invalid(_))));
    }

    #[test]
    fn a_newer_design_with_an_unknown_feature_is_refused() {
        let newer = DESIGN_FORMAT + 1;
        let container = sample::plate_design(&Plate::default()).unwrap();
        let text = String::from_utf8(solidcraft_io::write_design(&solidcraft_io::read_design(&container).unwrap()).unwrap()).unwrap();
        let mut v: serde_json::Value = serde_json::from_str(&bump_format_json(&text, newer)).unwrap();
        v["features"].as_array_mut().unwrap().push(serde_json::json!({
            "id": 999,
            "name": "FutureLattice",
            "type": "future_lattice",
            "cell": 4.0
        }));
        let err = open_design(v.to_string().as_bytes()).unwrap_err();
        assert!(matches!(err, crate::Error::NewerDesign { format, reads, .. } if format == newer && reads == DESIGN_FORMAT), "{err:?}");
        let msg = err.to_string();
        assert!(msg.contains("FutureLattice") && msg.contains("future_lattice") && msg.contains("Update FieldCraft"), "{msg}");

        // Nested container-only keys inside features are refused, while map keys named `step_blob`
        // outside `features`/`links`/`components` (e.g. `appearances`) stay accepted.
        let nested_blob = refusal(&newer_plate(newer, |v| v["features"][0]["step_blob"] = serde_json::json!(false)));
        assert!(nested_blob.contains("step_blob"), "{nested_blob}");
        let body_named_blob = open_design(&newer_plate(newer, |v| {
            v["appearances"] = serde_json::json!({"step_blob": {"color": [128, 128, 128]}});
        }));
        assert!(body_named_blob.is_ok(), "appearances map key named step_blob must not be refused: {body_named_blob:?}");

        // Literal top-level key containing `.` is classified as an exact key, not split on `.`.
        let dotted_top = refusal(&newer_plate(newer, |v| v["metadata.future_rule"] = serde_json::json!(true)));
        assert!(dotted_top.contains("metadata.future_rule"), "{dotted_top}");

        // Defeaturing a real suppressible feature (and the empty list) preserves newer warnings.
        let opened = open_design(&newer_plate(newer, |_| {})).unwrap();
        let (def_empty, _) = opened.defeatured(&[]).unwrap();
        assert_eq!(def_empty.newer_warnings, opened.newer_warnings);
        let suppressible = opened.features(None).unwrap()[0].features.last().unwrap().id;
        let (def_real, _) = opened.defeatured(&[crate::defeature::Defeature { name: "no_hole".into(), features: vec![suppressible] }]).unwrap();
        assert_eq!(def_real.newer_warnings, opened.newer_warnings);
    }

    #[test]
    fn a_newer_design_with_a_non_solid_omission_opens_with_warning() {
        let newer = DESIGN_FORMAT + 1;
        let container = sample::plate_design(&Plate::default()).unwrap();
        let base = open_design(&container).unwrap();
        let text = String::from_utf8(solidcraft_io::write_design(&solidcraft_io::read_design(&container).unwrap()).unwrap()).unwrap();
        let mut v: serde_json::Value = serde_json::from_str(&bump_format_json(&text, newer)).unwrap();
        v["named_views"] = serde_json::json!({"future_lighting": true});
        let opened = open_design(v.to_string().as_bytes()).unwrap();
        assert_eq!(opened.bodies[0].faces(), base.bodies[0].faces());
        let vol_base = base.bodies[0].measure().unwrap().volume;
        let vol_opened = opened.bodies[0].measure().unwrap().volume;
        assert!((vol_opened - vol_base).abs() < 1e-9);
        assert_eq!(opened.newer_warnings.len(), 1);
        let warn = &opened.newer_warnings[0];
        assert!(
            warn.contains(&format!("format {newer}")) && warn.contains(&format!("up to {DESIGN_FORMAT}")) && warn.contains("named_views"),
            "{warn}"
        );
    }

    #[test]
    fn a_newer_design_with_solid_affecting_unknowns_or_rebuild_errors_is_refused() {
        let newer = DESIGN_FORMAT + 1;
        let container = sample::plate_design(&Plate::default()).unwrap();
        let text = String::from_utf8(solidcraft_io::write_design(&solidcraft_io::read_design(&container).unwrap()).unwrap()).unwrap();

        // Unknown field on a solid-building feature -> refused.
        let mut with_feat_field: serde_json::Value = serde_json::from_str(&bump_format_json(&text, newer)).unwrap();
        with_feat_field["features"][0]["future_taper"] = serde_json::json!(0.1);
        let err = open_design(with_feat_field.to_string().as_bytes()).unwrap_err();
        assert!(matches!(err, crate::Error::NewerDesign { format, .. } if format == newer), "{err:?}");

        // Unknown top-level section -> refused when in doubt.
        let mut with_section: serde_json::Value = serde_json::from_str(&bump_format_json(&text, newer)).unwrap();
        with_section["future_solid_rule"] = serde_json::json!({"strict": true});
        let err = open_design(with_section.to_string().as_bytes()).unwrap_err();
        assert!(matches!(err, crate::Error::NewerDesign { format, .. } if format == newer), "{err:?}");

        // Unknown format_pending at current format -> refused.
        let mut with_pending: serde_json::Value = serde_json::from_str(&text).unwrap();
        with_pending["format_pending"] = serde_json::json!(["future-solid-flag"]);
        let err = open_design(with_pending.to_string().as_bytes()).unwrap_err();
        assert!(matches!(err, crate::Error::NewerDesign { reads, .. } if reads == DESIGN_FORMAT), "{err:?}");

        // All features read, but one fails rebuild -> refused when newer (allowed with design.errors when current).
        let broken_param = text.replacen("\"thickness + 1 mm\"", "\"missing_thickness\"", 1);
        assert_ne!(broken_param, text);
        assert!(!open_design(broken_param.as_bytes()).unwrap().errors.is_empty());
        let newer_broken_param = bump_format_json(&broken_param, newer);
        let err = open_design(newer_broken_param.as_bytes()).unwrap_err();
        assert!(matches!(err, crate::Error::NewerDesign { format, .. } if format == newer), "{err:?}");
        assert!(err.to_string().contains("failed to rebuild"), "{err}");
    }

    #[test]
    fn a_newer_linked_design_opens_when_intact_and_refuses_on_missing_or_unknown_link_data() {
        use solidcraft_kernel::{ExportBody, StepHeader, step_export_bodies};
        let block = crate::block([0.0; 3], [10.0, 20.0, 30.0]).unwrap();
        let step = guard("export linked step", || {
            step_export_bodies(&[ExportBody { name: "LinkedPart".into(), body: &block.body, color: None }], &StepHeader::default())
        })
        .unwrap();

        let mut doc = Document::new("Assembly");
        let id = doc
            .add_feature(
                solidcraft_doc::FeatureKind::Import {
                    file: "part.solidcraft".into(),
                    step: step.into(),
                    components: Vec::new(),
                    skip: Vec::new(),
                    records: None,
                    body_index: None,
                },
                Some("LinkedPart"),
            )
            .unwrap();
        doc.links.insert(1, solidcraft_doc::DesignLink { path: "part.solidcraft".into(), feature: id, ..solidcraft_doc::DesignLink::default() });

        let newer = DESIGN_FORMAT + 1;
        let json = String::from_utf8(solidcraft_io::write_design(&doc).unwrap()).unwrap();
        let newer_json = bump_format_json(&json, newer);
        let opened = open_design(newer_json.as_bytes()).unwrap();
        assert_eq!(opened.bodies.len(), 1);
        assert_eq!(opened.newer_warnings.len(), 1);

        // Container (.solidcraft ZIP) with an Import feature (`step_blob`) and native records
        // (`records_blob`) saved by a newer format opens with one warning (without claiming the
        // hydrated blob references were left out), whereas those keys in plain JSON stay refused.
        let bump_container = |container_bytes: &[u8]| -> Vec<u8> {
            use std::io::{Cursor, Read, Write};
            let mut archive = zip::ZipArchive::new(Cursor::new(container_bytes)).unwrap();
            let mut buf = Cursor::new(Vec::new());
            {
                let mut writer = zip::ZipWriter::new(&mut buf);
                for i in 0..archive.len() {
                    let mut entry = archive.by_index(i).unwrap();
                    let name = entry.name().unwrap().into_owned();
                    let mut data = Vec::new();
                    entry.read_to_end(&mut data).unwrap();
                    if name == "document.json" {
                        let text = String::from_utf8(data).unwrap();
                        data = bump_format_json(&text, newer).into_bytes();
                    }
                    writer.start_file(name, zip::write::SimpleFileOptions::default()).unwrap();
                    writer.write_all(&data).unwrap();
                }
                writer.finish().unwrap();
            }
            buf.into_inner()
        };
        let container_bytes = solidcraft_io::write_design_container(&doc).unwrap();
        let opened_container = open_design(&bump_container(&container_bytes)).unwrap();
        assert_eq!(opened_container.bodies.len(), 1);
        assert_eq!(opened_container.newer_warnings.len(), 1);
        assert!(!opened_container.newer_warnings[0].contains("step_blob"), "{:?}", opened_container.newer_warnings);

        let brep = solidcraft_kernel::brep_record(&block.body).unwrap();
        let rec_body = solidcraft_kernel::RecordBody {
            name: "RecPart".into(),
            path: vec!["rec".into()],
            instance: None,
            color: None,
            paint: None,
            hidden: false,
            placement: None,
            face_origin: (0..brep.faces.len() as u64).collect(),
            brep: Some(brep),
            sheet: false,
            copy_of: None,
            mesh: None,
            unchecked_faces: Vec::new(),
        };
        let rec_tree = vec![solidcraft_kernel::StepNode {
            name: "rec".into(),
            occurrence: None,
            transform: [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]],
            metadata: Default::default(),
            bodies: vec![0],
            items: Vec::new(),
            left_out: Vec::new(),
            children: Vec::new(),
        }];
        let records = std::sync::Arc::new(solidcraft_kernel::ImportRecords::new(vec![rec_body], rec_tree, Vec::new(), "FreeCAD".into()));
        let mut doc_records = Document::new("NativeRecords");
        doc_records
            .add_feature(
                solidcraft_doc::FeatureKind::Import {
                    file: "part.FCStd".into(),
                    step: "".into(),
                    components: Vec::new(),
                    skip: Vec::new(),
                    records: Some(records.into()),
                    body_index: None,
                },
                Some("RecPart"),
            )
            .unwrap();
        let rec_container = solidcraft_io::write_design_container(&doc_records).unwrap();
        let opened_rec = open_design(&bump_container(&rec_container)).unwrap();
        assert_eq!(opened_rec.bodies.len(), 1);
        assert_eq!(opened_rec.newer_warnings.len(), 1);
        assert!(!opened_rec.newer_warnings[0].contains("records_blob"), "{:?}", opened_rec.newer_warnings);

        for blob_key in ["step_blob", "records_blob"] {
            let mut plain_with_blob: serde_json::Value = serde_json::from_str(&newer_json).unwrap();
            plain_with_blob["features"][0][blob_key] = serde_json::json!("blobs/part-0.blob");
            assert!(matches!(open_design(plain_with_blob.to_string().as_bytes()), Err(crate::Error::NewerDesign { format, .. }) if format == newer));
        }

        // Unknown field inside `links` -> refused.
        let mut unknown_link: serde_json::Value = serde_json::from_str(&newer_json).unwrap();
        unknown_link["links"]["1"]["future_link_mode"] = serde_json::json!(true);
        assert!(matches!(open_design(unknown_link.to_string().as_bytes()), Err(crate::Error::NewerDesign { format, .. }) if format == newer));

        // Linked bodies left out of the newer file -> Import fails rebuild -> refused.
        if let solidcraft_doc::FeatureKind::Import { step, .. } = &mut doc.feature_mut(id).unwrap().kind {
            *step = "".into();
        }
        doc.linked_bodies_left_out = true;
        let stripped_newer = bump_format_json(&String::from_utf8(solidcraft_io::write_design(&doc).unwrap()).unwrap(), newer);
        let err = open_design(stripped_newer.as_bytes()).unwrap_err();
        assert!(matches!(err, crate::Error::NewerDesign { format, .. } if format == newer), "{err:?}");
        assert!(err.to_string().contains("LinkedPart"), "{err}");
    }

    /// The plate's design in JSON, said to be of format `format`, changed by `change`.
    fn newer_plate(format: u32, change: impl FnOnce(&mut serde_json::Value)) -> Vec<u8> {
        let container = sample::plate_design(&Plate::default()).unwrap();
        let text = String::from_utf8(solidcraft_io::write_design(&solidcraft_io::read_design(&container).unwrap()).unwrap()).unwrap();
        let mut design: serde_json::Value = serde_json::from_str(&bump_format_json(&text, format)).unwrap();
        change(&mut design);
        design.to_string().into_bytes()
    }

    fn refusal(bytes: &[u8]) -> String {
        match open_design(bytes) {
            Err(e @ crate::Error::NewerDesign { .. }) => e.to_string(),
            other => panic!("not refused as a newer design: {:?}", other.map(|d| d.newer_warnings)),
        }
    }

    /// SolidCraft's reader names a field it drops only when it holds something. A `false` or a `0` that was
    /// written is not the field's default, so on a feature it is refused; an empty list is named in the warning.
    #[test]
    fn a_newer_design_s_dropped_false_or_zero_is_refused_and_an_empty_list_is_named() {
        let newer = DESIGN_FORMAT + 1;
        for value in [serde_json::json!(false), serde_json::json!(0)] {
            let message = refusal(&newer_plate(newer, |v| v["features"][0]["future_rule"] = value.clone()));
            assert!(message.contains("future_rule"), "{value}: {message}");
        }
        let opened = open_design(&newer_plate(newer, |v| v["features"][0]["future_names"] = serde_json::json!([]))).unwrap();
        assert!(opened.newer_warnings[0].contains("future_names"), "{:?}", opened.newer_warnings);
        // One in a section that builds nothing is not looked at.
        assert!(open_design(&newer_plate(newer, |v| v["metadata"] = serde_json::json!({"future_flag": false}))).is_ok());
    }

    /// A newer format can change what a saved value builds without a new field, and the file does not say so: the
    /// warning does, for every design of a newer number.
    #[test]
    fn a_newer_design_s_warning_asks_to_compare_the_bodies() {
        let opened = open_design(&newer_plate(DESIGN_FORMAT + 1, |_| {})).unwrap();
        let [warning] = opened.newer_warnings.as_slice() else { panic!("{:?}", opened.newer_warnings) };
        assert!(warning.contains("compare the bodies"), "{warning}");
        assert!(!warning.contains("Left out"), "{warning}");
    }

    /// A development build lists the changes no release has yet, used or not. One that a feature uses is named by its
    /// field; else the first few names are given and the rest counted.
    #[test]
    fn a_development_build_s_design_is_refused_with_the_changes_it_names() {
        let newer = DESIGN_FORMAT + 4;
        let changes: Vec<String> = (1..=19).map(|i| format!("future-change-{i:02}")).collect();
        let message = refusal(&newer_plate(newer, |v| v["format_pending"] = serde_json::json!(changes)));
        assert!(message.contains("`future-change-01`") && message.contains("and 14 more"), "{message}");
        assert!(!message.contains("future-change-06"), "{message}");
        let message = refusal(&newer_plate(newer, |v| {
            v["format_pending"] = serde_json::json!(changes);
            v["features"].as_array_mut().unwrap().push(serde_json::json!({
                "id": 999, "name": "DeleteFace1", "type": "delete_face", "faces": [[1.0, 2.0, 3.0]], "grow": true, "future_grow_hole": true
            }));
        }));
        assert!(message.contains("features[DeleteFace1].future_grow_hole"), "{message}");
    }

    /// A timeline folder can carry a suppression, and a container part this build doesn't know can hold anything.
    #[test]
    fn a_newer_design_s_unknown_folder_data_or_container_part_is_refused() {
        let newer = DESIGN_FORMAT + 1;
        let message = refusal(&newer_plate(newer, |v| v["timeline_groups"] = serde_json::json!({"future": true})));
        assert!(message.contains("timeline_groups"), "{message}");

        let container = container_with_document_json(&sample::plate_design(&Plate::default()).unwrap(), |doc| bump_format_json(&doc, newer));
        assert!(open_design(&container).is_ok());
        let mut zip = zip::ZipWriter::new_append(std::io::Cursor::new(container)).unwrap();
        zip.start_file("solids/future.bin", zip::write::SimpleFileOptions::default()).unwrap();
        std::io::Write::write_all(&mut zip, b"future").unwrap();
        let message = refusal(&zip.finish().unwrap().into_inner());
        assert!(message.contains("solids/future.bin"), "{message}");
    }

    #[test]
    fn a_newer_design_the_reader_refuses_does_not_ask_to_update_solidcraft() {
        let error = "not a readable design: design: this design was saved by a newer SolidCraft (format 99, this version reads up to 95) and \
                     this version can't read it: two features have id 3. Update SolidCraft to open it";
        assert_eq!(reader_reason(error), "two features have id 3");
        assert_eq!(reader_reason("not a readable design: x"), "not a readable design: x");
    }

    #[test]
    fn hostile_bytes_are_an_error() {
        for bytes in [&b""[..], b"PK\x03\x04", b"{", b"{}", b"\xff\xfe\x00", b"[1,2,3]", br#"{"format":"solidcraft/9999","name":"x"}"#] {
            assert!(open_design(bytes).is_err(), "{bytes:?}");
        }
        assert!(open_design(&vec![b' '; MAX_DESIGN_BYTES + 1]).is_err());
    }
}
