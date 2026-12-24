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
    /// The direction the layers of each printed body stack in, by the body's name in [`Design::source`]: a unit vector
    /// away from the bed its print face lies on, or why the marked face can't be used. Bodies without one are absent.
    pub(crate) print_directions: std::collections::BTreeMap<String, std::result::Result<[f64; 3], String>>,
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

    /// The direction the layers of body `name` stack in, from the print face marked on it in SolidCraft (the flat face
    /// that lies on the printer's bed): a unit vector out of the bed. `None` when it has none; an error says why the
    /// marked face can't be used. A piece a partition cut, and a midsurface, have their source body's.
    pub fn build_direction(&self, name: &str) -> Option<std::result::Result<[f64; 3], &str>> {
        self.print_directions.get(self.source_of(name)?).map(|d| d.as_ref().copied().map_err(String::as_str))
    }

    /// The bodies whose marked print face can't be used, one message each.
    fn print_face_warnings(&self) -> impl Iterator<Item = String> + '_ {
        self.print_directions.iter().filter_map(|(body, d)| {
            d.as_ref().err().map(|e| format!("the print face of body `{body}` can't be used, so it has no build direction: {e}"))
        })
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
            let warnings = d.instance_warnings.iter().cloned().chain(d.print_face_warnings()).collect();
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

/// Open a design from its file bytes (a `.solidcraft` container or a JSON design) and rebuild it.
/// A design of a newer format than [`DESIGN_FORMAT`] is [`crate::Error::NewerDesign`].
pub fn open_design(bytes: &[u8]) -> Result<Design> {
    let doc = guard("read design", || solidcraft_io::read_design(bytes).map_err(|e| KernelError::Invalid(format!("not a readable design: {e}"))))
        .map_err(|e| match saved_format(bytes) {
            Some(format) if format > DESIGN_FORMAT => crate::Error::NewerDesign { format, reads: DESIGN_FORMAT },
            _ => e.into(),
        })?;
    // From v0.40 SolidCraft opens a newer design with what it can read of it (`newer_file`
    // names the rest). FieldCraft still refuses one: a feature this build can't read leaves a
    // different solid, and a model's faces would be named on it.
    if let Some(newer) = &doc.newer_file {
        return Err(crate::Error::NewerDesign { format: newer.format, reads: DESIGN_FORMAT });
    }
    rebuild(&doc)
}

/// The format a design file says it has (`"format": "solidcraft/N"`), in a JSON design or in a
/// container's `document.json`; `None` when the file doesn't say. Read only when SolidCraft
/// refused the file, to tell a newer design from a broken one.
fn saved_format(bytes: &[u8]) -> Option<u32> {
    use std::io::Read;
    #[derive(serde::Deserialize)]
    struct Head {
        format: String,
    }
    if bytes.len() > MAX_DESIGN_BYTES {
        return None;
    }
    let json = if solidcraft_io::is_design_container(bytes) {
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).ok()?;
        let mut out = Vec::new();
        zip.by_name("document.json").ok()?.take(MAX_DESIGN_BYTES as u64).read_to_end(&mut out).ok()?;
        std::borrow::Cow::Owned(out)
    } else {
        std::borrow::Cow::Borrowed(bytes)
    };
    let head: Head = serde_json::from_slice(&json).ok()?;
    solidcraft_doc::format::version_of(&head.format)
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
    let mut printed = Vec::new();
    for b in &state.bodies {
        // Found on the placed body, so an occurrence that is turned has its own direction. The face's normal points out
        // of the body, into the bed; the layers stack the other way.
        if let Some(direction) = guard("find the print face", || Ok(doc.print_face(&state, b).map(|f| f.map_err(|e| e.to_string()))))
            .unwrap_or_else(|e| Some(Err(e.to_string())))
        {
            printed.push((b.name.clone(), direction.map(|f| [f.normal.x, f.normal.y, f.normal.z].map(|c| 0.0 - c))));
        }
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
    let print_directions =
        printed.into_iter().map(|(name, d)| (renamed.iter().find(|(old, _)| *old == name).map_or(name, |(_, new)| new.clone()), d)).collect();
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
        print_directions,
        source_instances: std::sync::Arc::new(extracted.instances.clone()),
        instances: extracted.instances,
        instance_warnings: extracted.warnings,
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

    /// #802: the print face SolidCraft saves gives the body's build direction, away from the bed, also after a
    /// partition; a face that is gone gives a warning, not a direction.
    #[test]
    fn the_print_face_gives_the_build_direction() {
        let bytes = crate::sample::plate_design(&crate::sample::Plate::default()).unwrap();
        let plain = open_design(&bytes).unwrap();
        let name = plain.bodies[0].name.clone();
        assert!(plain.build_direction(&name).is_none());

        for (printed, up) in [([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]), ([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])] {
            let marked = crate::sample::with_print_face(&bytes, printed).unwrap();
            let (design, warnings) = open_geometry("plate.solidcraft", &marked).unwrap();
            assert!(warnings.is_empty(), "{warnings:?}");
            let found = design.build_direction(&name).unwrap().unwrap();
            assert!(found.iter().zip(up).all(|(a, b)| (a - b).abs() < 1e-12), "{found:?}");
            assert_eq!(design.build_direction(&format!("{name}/a")), Some(Ok(found)));
            assert!(design.build_direction("Other").is_none());
        }

        let design = open_design(&crate::sample::with_lost_print_face(&bytes, [1.0, 0.0, 0.0]).unwrap()).unwrap();
        assert!(design.build_direction(&name).unwrap().is_err());
        assert!(design.print_face_warnings().next().unwrap().contains(&name));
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

    #[test]
    fn a_newer_design_asks_for_a_newer_fieldcraft() {
        let newer = DESIGN_FORMAT + 1;
        let container = sample::plate_design(&Plate::default()).unwrap();
        let text = String::from_utf8(solidcraft_io::write_design(&solidcraft_io::read_design(&container).unwrap()).unwrap()).unwrap();
        let json = text.replacen(&format!("\"solidcraft/{DESIGN_FORMAT}\""), &format!("\"solidcraft/{newer}\""), 1);
        assert_ne!(json, text, "the sample design says its format");
        let error = open_design(json.as_bytes()).unwrap_err();
        assert_eq!(error, crate::Error::NewerDesign { format: newer, reads: DESIGN_FORMAT });
        assert_eq!(
            error.to_string(),
            format!(
                "this design was saved by a newer SolidCraft (format {newer}); this FieldCraft reads up to {DESIGN_FORMAT}. Update FieldCraft to open it"
            )
        );
        // The same inside a container, as the desktop app saves it.
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(&container[..])).unwrap();
        let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        for i in 0..zip.len() {
            let mut part = zip.by_index(i).unwrap();
            let name = part.name().unwrap().to_string();
            let mut data = String::new();
            std::io::Read::read_to_string(&mut part, &mut data).unwrap();
            if name == "document.json" {
                data = data.replacen(&format!("\"solidcraft/{DESIGN_FORMAT}\""), &format!("\"solidcraft/{newer}\""), 1);
            }
            out.start_file(name, zip::write::SimpleFileOptions::default()).unwrap();
            std::io::Write::write_all(&mut out, data.as_bytes()).unwrap();
        }
        let container = out.finish().unwrap().into_inner();
        assert_eq!(open_design(&container).unwrap_err(), crate::Error::NewerDesign { format: newer, reads: DESIGN_FORMAT });
        // A broken design of a format this build reads is still SolidCraft's own error.
        let broken = text.replacen("\"features\"", "\"features\": 1, \"x\"", 1);
        assert!(matches!(open_design(broken.as_bytes()), Err(crate::Error::Invalid(_))));
    }

    #[test]
    fn hostile_bytes_are_an_error() {
        for bytes in [&b""[..], b"PK\x03\x04", b"{", b"{}", b"\xff\xfe\x00", b"[1,2,3]", br#"{"format":"solidcraft/9999","name":"x"}"#] {
            assert!(open_design(bytes).is_err(), "{bytes:?}");
        }
        assert!(open_design(&vec![b' '; MAX_DESIGN_BYTES + 1]).is_err());
    }
}
