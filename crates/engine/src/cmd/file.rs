//! Files: open and save `.fc` models (and open the `.fieldcraft` ones of earlier versions), and recover autosaved ones.
//!
//! A saved model refers to its design and imported meshes by path and content hash; opening it
//! opens them again. Paths inside the model file's folder are stored relative to it, so a folder
//! of a model and its design can be moved together. A geometry file that is missing, unreadable
//! or changed since the save does not stop the model from opening: it is reported in the result's
//! `warnings` (sets follow geometry names, so a remesh brings a changed design's mesh up to date).

use std::collections::BTreeMap;
use std::path::{Component, Path, PathBuf};
use std::sync::Arc;

use fieldcraft_geometry::tagged_mesh;
use fieldcraft_geometry::triangles::read_surfaces;
use fieldcraft_geometry::{Design, design_file_limit, open_geometry};
use fieldcraft_io::{Geometry, ModelFile, SourceFile};
use fieldcraft_model::units::Unit;
use serde_json::{Value, json};

use fieldcraft_io::roots::{Access, Roots};

use super::{file_param, opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, next_revision};

/// What opening a file does with it, from its extension: geometry follows SolidCraft's format
/// table ([`fieldcraft_geometry::formats`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpenFileKind {
    /// A model (`.fc`, or `.fieldcraft` from an earlier version) replaces the session (`file.open`).
    Model,
    /// A SolidCraft design or B-rep CAD file (STEP, IGES; FreeCAD and Rhino in native builds)
    /// becomes the geometry (`geometry.open`).
    Design,
    /// A triangle file (3MF, STL, OBJ, PLY, glTF) is added as surfaces (`geometry.import.mesh`).
    Mesh,
    /// A `.msh` orphan mesh replaces the mesh (`mesh.import.orphan`).
    Orphan,
    /// A VTU result grid or PVD time series is displayed on its own sampling mesh.
    Results,
}

impl OpenFileKind {
    /// The kind of a file by its extension (any case); `None` for a file FieldCraft does not open.
    pub fn of(path: &str) -> Option<OpenFileKind> {
        use fieldcraft_geometry::formats::{Source, source_of};
        match source_of(path) {
            Some(Source::Design | Source::Brep) => return Some(OpenFileKind::Design),
            Some(Source::Triangles) => return Some(OpenFileKind::Mesh),
            None => {}
        }
        let ext = Path::new(path).extension()?.to_str()?.to_ascii_lowercase();
        match ext.as_str() {
            model if fieldcraft_io::is_model_extension(model) => Some(OpenFileKind::Model),
            "msh" => Some(OpenFileKind::Orphan),
            "vtu" | "pvtu" | "pvd" => Some(OpenFileKind::Results),
            _ => None,
        }
    }

    /// The engine command that opens this kind of file.
    pub fn command(self) -> &'static str {
        match self {
            OpenFileKind::Model => "file.open",
            OpenFileKind::Design => "geometry.open",
            OpenFileKind::Mesh => "geometry.import.mesh",
            OpenFileKind::Orphan => "mesh.import.orphan",
            OpenFileKind::Results => "results.import.vtu",
        }
    }
}

pub const NEW: CommandSpec = CommandSpec {
    id: "file.new",
    label: "New Model",
    params: r#"{} — starts an empty model in place of the current one: no design, mesh, definitions, results or journal; unsaved changes are discarded (the window asks first) and the undo history starts empty"#,
    form: Some(&[]),
    kind: CommandKind::Session,
    requires: &[],
    run: new_model,
};

pub const OPEN: CommandSpec = CommandSpec {
    id: "file.open",
    label: "Open Model",
    params: r#"{"path": "bracket.fc"} — opens the model (a `.fieldcraft` file from an earlier version opens the same way), its mesh and its journal, and opens its design and imported meshes again from their files (one that is missing or changed is listed in `warnings`; the model still opens; what the CAD reader noted comes back in `import_notes` as geometry.open's, each also a warning), shows the saved view it was saved showing (`view`: its name, the camera the hosts aim at, `pending` until its step is solved) and its saved results (`results` lists each step's, `stale` when it was solved from another definition than the model's: kept and shown as stale, with a warning each); unsaved changes of the current model are discarded and the undo history starts empty. A file of an older format is migrated as it is read (`migrated_from` in the reply; what migrating changed in what it means, such as a mesh of the design in a model of metres, leads `warnings`) and nothing is written; a later format is refused. Names the design no longer has (a SolidCraft that names a face otherwise): a face the mesh lies on is found again by where the mesh is, its edges and vertices through their faces, and every definition follows (`renamed`, and a warning each; the model is then changed, to save); what is not found again is listed in `warnings`, to pick again, and in `stale` (as geometry.open's: `mesh_bodies`, `sets`, `seeds` and `references` [{owner, reference, why}]); `mismatched` lists mesh faces that lie on another face of the design than their name's (a name SolidCraft now gives another face)"#,
    form: Some(super::forms::FILE_OPEN),
    kind: CommandKind::Session,
    requires: &[],
    run: open,
};

pub const SAVE: CommandSpec = CommandSpec {
    id: "file.save",
    label: "Save Model",
    params: r#"{"path"?: "bracket.fc", "results"?: true, "geometry"?: "refer" | "embed"} — saves to `path`, else to the file the model was opened from or last saved to; written atomically, the previous version kept as `<file>.bak`. The file keeps every solved step's latest result with the definition it was solved from and any imported VTU/PVD frames (`results: false` leaves them out: a smaller file, and one that diffs by its text parts). `"geometry": "embed"` also keeps a copy of the design and imported meshes inside the file (`geometry/<file>`, opened when a referenced file is missing: whoever gets the file gets the geometry too), `"refer"` only the references (the default, unless the model's file embeds them); the reply's `contents` says what the file holds. A file there that is not a model of the current format (one this model was migrated from, a later or damaged one, any other file) is first copied to `<stem>.v<N>.<ext>` (`<stem>.backup.<ext>` when it is not a model), never replaced later (`backup` in the reply)"#,
    form: Some(super::forms::FILE_SAVE),
    kind: CommandKind::Session,
    requires: &[],
    run: save,
};

pub const SAVE_AS: CommandSpec = CommandSpec {
    id: "file.save_as",
    label: "Save Model As",
    params: r#"{"path": "bracket.fc", "results"?: true, "geometry"?: "refer" | "embed"} — saves to a new file, which becomes the model's file (`results`, `geometry` and a file there that is not a model of the current format as file.save)"#,
    form: Some(super::forms::FILE_SAVE_AS),
    kind: CommandKind::Session,
    requires: &[],
    run: save_as,
};

pub const RECOVERY_LIST: CommandSpec = CommandSpec {
    id: "file.recovery.list",
    label: "Recoverable Models",
    params: r#"{"dir"?: "…"} — models autosaved by apps that crashed or closed with unsaved changes, newest first, each with its id, path, saved_at, age (seconds) and node and element counts (default folder: FIELDCRAFT_RECOVERY_DIR, a temporary folder in runs driven by automation, else the per-user data folder)"#,
    form: Some(super::forms::RECOVERY_LIST),
    kind: CommandKind::Session,
    requires: &[],
    run: recovery_list,
};

pub const RECOVER: CommandSpec = CommandSpec {
    id: "file.recover",
    label: "Recover Model",
    params: r#"{"id": "…", "dir"?: "…"} — opens an autosaved model (an id from file.recovery.list) with its original file path, as unsaved changes; the autosave stays until file.recovery.discard"#,
    form: Some(super::forms::RECOVER),
    kind: CommandKind::Session,
    requires: &[],
    run: recover,
};

pub const RECOVERY_DISCARD: CommandSpec = CommandSpec {
    id: "file.recovery.discard",
    label: "Discard Recovered Model",
    params: r#"{"id": "…"} or {"all": true}; "dir"?: "…" — deletes autosaves of apps that are no longer running"#,
    form: Some(super::forms::RECOVERY_DISCARD),
    kind: CommandKind::Session,
    requires: &[],
    run: recovery_discard,
};

pub const SAMPLE: CommandSpec = CommandSpec {
    id: "file.sample",
    label: "Open Sample",
    params: r#"{"name": "cantilever"} — opens a sample model (fieldcraft_engine::sample; the list is in docs/examples.md) in place of the current one, unsaved changes discarded; every sample but `parts` is ready to solve (solve.run)"#,
    form: Some(super::forms::SAMPLE),
    kind: CommandKind::Session,
    requires: &[],
    run: open_sample,
};

fn new_model(s: &mut Session, _: &Value) -> Result<Value> {
    let mut empty = Session::default();
    // Nothing to save until a command changes it.
    empty.saved_revision = Some(empty.revision);
    empty.saved_view = empty.view.clone();
    s.replace_with(empty);
    Ok(summary(s, &[]))
}

fn open_sample(s: &mut Session, p: &Value) -> Result<Value> {
    let name: &str = req(p, "name")?;
    let names = || crate::sample::SAMPLES.iter().map(|x| x.name).collect::<Vec<_>>().join(", ");
    let sample = crate::sample::find(name).ok_or_else(|| EngineError::Params(format!("no sample `{name}` (samples: {})", names())))?;
    let mut opened = Session::default();
    if let Some(design) = sample.open_design()? {
        super::instances::sync_model_instances(&mut opened.model, &design, false)?;
        opened.design = Some(Arc::new(design));
    }
    if let Some(prepare) = sample.prepare {
        opened.run_script(&prepare())?;
    }
    let bodies = opened.design.as_ref().map_or(&[][..], |d| d.bodies.as_slice());
    let script = (sample.script)(bodies)?;
    opened.run_script(&script)?;
    // A sample just opened has nothing to save: it opens again the same way.
    opened.saved_revision = Some(opened.revision);
    opened.saved_view = opened.view.clone();
    opened.saved_results = opened.results_stored;
    opened.kept_results = Some(opened.results_stored);
    opened.sample = Some(sample.label);
    s.replace_with(opened);
    let mut reply = summary(s, &[]);
    reply["sample"] = json!(sample.name);
    Ok(reply)
}

/// A file of at most `max` bytes, through FieldCraft's file edge ([`fieldcraft_io::fs`]: the disk,
/// or the page's files in the browser).
pub(crate) fn read_file(path: &str, max: u64) -> Result<Vec<u8>> {
    fieldcraft_io::fs::read_capped(Path::new(path), max).map_err(|e| super::typed_path::explain_missing(path, e).into())
}

/// `path` made absolute against the working folder (as given where there is none).
pub(crate) fn absolute(path: &str) -> String {
    std::path::absolute(path).map(|p| p.to_string_lossy().into_owned()).unwrap_or_else(|_| path.to_string())
}

/// How a geometry path is stored in a file saved in `base`: relative (with `/`) when inside it.
fn stored_path(path: &str, base: Option<&Path>) -> String {
    let relative = base.and_then(|b| Path::new(path).strip_prefix(b).ok()).and_then(|rel| {
        let parts: Option<Vec<&str>> = rel.components().map(|c| if let Component::Normal(s) = c { s.to_str() } else { None }).collect();
        parts.filter(|p| !p.is_empty()).map(|p| p.join("/"))
    });
    relative.unwrap_or_else(|| path.to_string())
}

/// A stored geometry path resolved against the folder of the file that holds it.
fn resolved_path(path: &str, base: Option<&Path>) -> String {
    match base {
        Some(b) if !Path::new(path).is_absolute() => b.join(path).to_string_lossy().into_owned(),
        _ => path.to_string(),
    }
}

/// Open one geometry file again: what it gives, and the source as now read (or as stored, with
/// its path resolved, when it could not be). A file outside the read root of `roots` is not
/// opened. When the file cannot be read and the model embeds a copy of it (`embedded`), the copy
/// is opened instead, with a warning saying so.
fn reopen<T>(
    what: &str,
    stored: &SourceFile,
    base: Option<&Path>,
    roots: &Roots,
    max: u64,
    open: impl Fn(&[u8]) -> fieldcraft_geometry::Result<T>,
    embedded: Option<&[u8]>,
    warnings: &mut Vec<String>,
) -> (Option<T>, SourceFile) {
    let path = resolved_path(stored.path(), base);
    let kept = stored.with_path(path.clone()).unwrap_or_else(|_| stored.clone());
    let read = roots.check(Path::new(&path), Access::Read).map_err(EngineError::from).and_then(|checked| read_file(&checked.to_string_lossy(), max));
    let bytes = match (read, embedded) {
        (Ok(b), _) => b,
        (Err(e), Some(copy)) => {
            warnings.push(format!("{what} `{path}` was not opened ({e}); the copy embedded in the model was opened instead"));
            return match open(copy) {
                Ok(v) => (Some(v), kept),
                Err(e) => {
                    warnings.push(format!("the embedded copy of {what} `{path}` could not be opened ({e}); the model opens without it"));
                    (None, kept)
                }
            };
        }
        (Err(e), None) => {
            warnings.push(format!("{what} `{path}` was not opened ({e}); the model opens without it"));
            return (None, kept);
        }
    };
    let Ok(read) = SourceFile::of(path.clone(), &bytes).and_then(|r| r.with_unit(stored.unit().map(str::to_string))) else { return (None, kept) };
    if read.sha256() != stored.sha256() {
        warnings
            .push(format!("{what} `{path}` changed since the model was saved; sets follow geometry names, so remeshing brings the mesh up to date"));
    }
    match open(&bytes) {
        Ok(v) => (Some(v), read),
        Err(e) => {
            warnings.push(format!("{what} `{path}` could not be opened ({e}); the model opens without it"));
            (None, kept)
        }
    }
}

/// The model expressed in millimetres, as the geometry is (the stored model is in SI).
pub(crate) fn frame_geometry(model: &fieldcraft_model::Model) -> std::result::Result<fieldcraft_model::Model, String> {
    let mm = crate::units::geometry();
    model.converted(&|q, v| mm.express(q, v).ok()).map_err(|e| e.to_string())
}

/// What a saved file keeps besides the model, its mesh, journal and view.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Keep {
    /// Solved and imported results (`results.bin` and `external.bin`).
    pub results: bool,
    /// Copies of the geometry files (`geometry/…`), besides the references to them.
    pub geometry: bool,
}

impl Session {
    /// The bytes of the model file holding this session's model, mesh, journal and view
    /// without result data (for example, in a bug report), with geometry paths inside
    /// `base` (the folder the file goes to) stored relative to it.
    pub fn file_bytes(&self, base: Option<&Path>) -> Result<Vec<u8>> {
        self.file_bytes_with(base, Keep::default())
    }

    /// Recovery snapshots include imported frames, whose source may have moved or changed.
    /// Native solver results follow the existing recovery policy and can be recomputed.
    pub(crate) fn recovery_bytes(&self) -> Result<Vec<u8>> {
        self.package_bytes(None, Keep::default(), self.external_results())
    }

    /// [`Session::file_bytes`], keeping what `keep` says.
    pub fn file_bytes_with(&self, base: Option<&Path>, keep: Keep) -> Result<Vec<u8>> {
        self.package_bytes(base, keep, if keep.results { self.external_results() } else { None })
    }

    fn package_bytes(&self, base: Option<&Path>, keep: Keep, external: Option<&fieldcraft_io::external::Series>) -> Result<Vec<u8>> {
        let stored = |s: &SourceFile| s.with_path(stored_path(s.path(), base));
        let geometry = Geometry {
            design: self.sources.design.as_ref().map(stored).transpose()?,
            meshes: self.sources.meshes.iter().map(stored).collect::<fieldcraft_io::Result<_>>()?,
        };
        let copies = if keep.geometry { self.geometry_copies()? } else { Vec::new() };
        let external_view = match (external, self.external_view.as_ref()) {
            (Some(series), Some(view)) => {
                view.validate(series).map_err(EngineError::Params)?;
                Some(serde_json::to_value(view).map_err(|e| EngineError::Params(format!("cannot save external result view: {e}")))?)
            }
            _ => None,
        };
        let extras = fieldcraft_io::Extras {
            results: if keep.results { self.stored_results() } else { Vec::new() },
            external,
            external_view,
            embed: copies.iter().map(|(sha, b)| (sha.clone(), b.as_slice())).collect(),
            // The settings of steps the model still has.
            run: self.run.iter().filter(|(step, _)| self.model.step(step).is_some()).map(|(k, v)| (k.clone(), *v)).collect(),
        };
        Ok(fieldcraft_io::write_with(&self.model, &geometry, &self.journal, &self.journal_header, &self.view, &extras)?)
    }

    /// The bytes of every geometry file the model is built on, by content hash, to embed: the
    /// copy the model was opened with, else the file read again (it must still be what was
    /// opened).
    fn geometry_copies(&self) -> Result<Vec<(String, Arc<Vec<u8>>)>> {
        let mut out: Vec<(String, Arc<Vec<u8>>)> = Vec::new();
        for source in self.sources.design.iter().chain(&self.sources.meshes) {
            let sha = source.sha256().to_string();
            if out.iter().any(|(s, _)| *s == sha) {
                continue;
            }
            let bytes = match self.embedded.get(&sha) {
                Some(b) => b.clone(),
                None => {
                    let path = self.checked_path(source.path(), Access::Read)?;
                    let bytes = read_file(&path, fieldcraft_io::MAX_GEOMETRY_PART_BYTES)
                        .map_err(|e| EngineError::Params(format!("cannot embed `{}`: {e}", source.path())))?;
                    if fieldcraft_io::sha256_hex(&bytes) != sha {
                        return Err(EngineError::Params(format!(
                            "cannot embed `{}`: it changed since the model opened it (open the geometry again, then save)",
                            source.path()
                        )));
                    }
                    Arc::new(bytes)
                }
            };
            out.push((sha, bytes));
        }
        Ok(out)
    }

    /// A session holding what a file holds, its geometry opened again from the paths it names
    /// (relative ones against `base`) where `roots` lets it read them; problems with the
    /// geometry come back as warnings. The session's own file access is unconfined.
    /// The model's names are brought to the design's ([`super::names::reconcile`]): what was
    /// renamed and what is still stale come back in the report, and as warnings. What the CAD
    /// reader noted on opening the design again comes back as it said it, to explain in the
    /// display units of the session it opens in.
    pub(crate) fn from_file(
        file: ModelFile,
        base: Option<&Path>,
        roots: &Roots,
    ) -> (Session, Vec<String>, super::names::Report, fieldcraft_geometry::ImportNotes) {
        // What migrating an older file changed in what it means comes first.
        let mut warnings = file.notes.clone();
        // The geometry is in millimetres: it is cut and stitched by the model expressed in them.
        let mut framed = match frame_geometry(&file.model) {
            Ok(m) => m,
            Err(e) => {
                warnings.push(format!("the model's lengths cannot be expressed in millimetres ({e}); its partitions and stitches are not applied"));
                fieldcraft_model::Model::default()
            }
        };
        let mut sources = Geometry::default();
        let mut design: Option<Arc<Design>> = None;
        // A packed file's copies of its geometry files, used where a file is missing.
        let embedded: BTreeMap<String, Arc<Vec<u8>>> = file.embedded.into_iter().map(|(sha, b)| (sha, Arc::new(b))).collect();
        let copy = |stored: &SourceFile| stored.embedded().and_then(|_| embedded.get(stored.sha256())).map(|b| b.as_slice());
        let packed = file.geometry.design.iter().chain(&file.geometry.meshes).any(|s| s.embedded().is_some());
        let mut model = file.model;
        let mut names = super::names::Report::default();
        let mut import_notes = fieldcraft_geometry::ImportNotes::default();
        if let Some(stored) = &file.geometry.design {
            let (opened, source) = reopen(
                "design",
                stored,
                base,
                roots,
                design_file_limit(stored.path()) as u64,
                |bytes| open_geometry(stored.path(), bytes),
                copy(stored),
                &mut warnings,
            );
            design = opened.and_then(|(d, notes)| {
                import_notes = notes;
                match super::datum::partitioned(&d, &framed).and_then(|cut| super::names::reconcile(&mut model, Some(&mut framed), &d, cut)) {
                    Ok((cut, report)) => {
                        names = report;
                        Some(Arc::new(cut))
                    }
                    Err(e) => {
                        warnings.push(format!("the design's partitions could not be applied ({e}); the model opens without the design"));
                        None
                    }
                }
            });
            if let Some(d) = &design {
                let stored = model.instances().to_vec();
                if let Err(e) = super::instances::sync_model_instances(&mut model, d, false) {
                    let _ = model.set_instances(Vec::new());
                    warnings.push(format!("the design's instances could not be synced ({e})"));
                }
                names.instances_changed = stored != model.instances();
                warnings.extend(
                    d.errors
                        .iter()
                        .filter(|e| fieldcraft_geometry::virtual_faces::derived(&e.feature))
                        .map(|e| format!("{}: {}", e.feature, e.message)),
                );
            }
            warnings.extend(names.warnings());
            sources.design = Some(source.without_embedded());
        }
        let mut surfaces = Vec::new();
        for stored in &file.geometry.meshes {
            let (opened, source) = reopen(
                "mesh",
                stored,
                base,
                roots,
                tagged_mesh::MAX_FILE_BYTES as u64,
                |b| {
                    let unit =
                        stored.unit().map(Unit::parse).transpose().map_err(|e| fieldcraft_geometry::Error::Invalid(format!("its unit: {e}")))?;
                    read_surfaces(stored.path(), b, unit.as_ref()).map(|read| read.surfaces)
                },
                copy(stored),
                &mut warnings,
            );
            surfaces.extend(opened.into_iter().flatten().map(Arc::new));
            sources.meshes.push(source.without_embedded());
        }
        let external_view = file.external.as_ref().map(|series| {
            if let Some(params) = file.external_view {
                let parsed = serde_json::from_value::<crate::external_view::ExternalView>(params).map_err(|e| e.to_string());
                match parsed.and_then(|view| view.validate(series).map(|()| view)) {
                    Ok(view) => return view,
                    Err(e) => warnings.push(format!("the saved external result view could not be restored: {e}")),
                }
            }
            crate::external_view::ExternalView::initial(series)
        });
        let external_generation = if file.external.is_some() { next_revision() } else { 0 };
        let mut session = Session {
            model,
            saved_external_view: external_view.clone(),
            external_view,
            external_generation,
            saved_external_generation: external_generation,
            external: file.external.map(Arc::new),
            design,
            surfaces,
            sources: sources.clone(),
            journal: file.journal.clone(),
            journal_header: file.journal_header,
            revision: next_revision(),
            saved_view: file.view.clone(),
            view: file.view,
            migration_notes: file.notes,
            embedded,
            pack_geometry: packed,
            saved_run: file.run.clone(),
            run: file.run,
            ..Session::default()
        };
        session.populate_embedded_paths(&sources, &file.journal);
        let (_, failed) = super::stitch::restitch_surfaces(&mut session.surfaces, &framed);
        warnings.extend(failed.into_iter().map(|(n, why)| format!("stitch `{n}`: {why}")));
        // The results come back current when the model is still the one they were solved from.
        warnings.extend(file.results_note);
        for stored in file.results {
            let step = stored.result.step().to_string();
            if !session.keep_stored_result(stored.result.into(), stored.definition) {
                warnings.push(format!(
                    "the results of step `{step}` were solved from another definition than the model's: they are kept, shown as stale; solve again to bring them up to date"
                ));
            }
        }
        (session, warnings, names, import_notes)
    }

    /// Replace this session with `opened`, keeping its undo memory limit, its work caps and its
    /// file access (and where its commands come from); the history starts empty.
    pub(super) fn replace_with(&mut self, mut opened: Session) {
        opened.history = std::mem::take(&mut self.history);
        opened.limits = self.limits;
        opened.file_access = std::mem::take(&mut self.file_access);
        opened.crash_journal = self.crash_journal;
        opened.solver_diagnostics = self.solver_diagnostics.take();
        opened.origin = self.origin;
        opened.usage = self.usage.clone();
        opened.default_units = self.default_units.clone();
        opened.spacemouse = self.spacemouse;
        // The hosts count camera requests across documents.
        opened.camera_requests = self.camera_requests;
        opened.clear_history();
        opened.mark_opened();
        *self = opened;
    }
}

fn summary(s: &Session, warnings: &[String]) -> Value {
    json!({
        "path": s.path,
        "nodes": s.model.nodes().len(),
        "elements": s.model.elements().len(),
        "journal": s.journal.len(),
        "design": s.design.as_ref().map(|d| d.name.clone()),
        "surfaces": s.surfaces.len(),
        "results": s.result_steps().map(|(step, current)| json!({"step": step, "stale": !current})).collect::<Vec<_>>(),
        "external_frames": s.external_results().map_or(0, |data| data.frames.len()),
        "migrated_from": s.migrated_from,
        "warnings": warnings,
    })
}

/// Replace the session with a model file's content; `path` is its own file (geometry
/// paths are relative to its folder), `saved` whether that file holds this content (else the
/// content is an autosave of it). Nothing is written.
fn load(s: &mut Session, bytes: &[u8], path: Option<String>, saved: bool) -> Result<Value> {
    let (file, format) = fieldcraft_io::read_versioned(bytes)?;
    let (mut opened, warnings, names, import_notes) = Session::from_file(file, path.as_deref().and_then(|p| Path::new(p).parent()), &s.file_access);
    // The format of the file at `path`: the one just read, or (an autosave) the one on disk,
    // read only where the session may read. Only an older one is "migrated from"; a save over a
    // later one keeps a copy all the same (fs::save_model decides from the file itself).
    let on_disk = match &path {
        Some(_) if saved => Some(format),
        Some(p) => s.checked_path(p, Access::Read).ok().and_then(|p| fieldcraft_io::fs::format_of_file(Path::new(&p))),
        None => None,
    };
    opened.migrated_from = on_disk.filter(|&f| f < fieldcraft_io::FORMAT_VERSION);
    opened.path = path;
    if saved {
        opened.saved_revision = Some(opened.revision);
        opened.kept_results = Some(opened.results_stored);
    }
    // Names rewritten to the design's are a change: the person saves it, opening writes nothing.
    if names.changed_model() {
        opened.revision = next_revision();
    }
    s.replace_with(opened);
    // The design's import notes in the units the model now shows (its own, else the session's).
    let notes = import_notes.explain(s.units());
    let mut warnings = warnings;
    warnings.extend(notes.iter().map(|n| n.text.clone()).chain(import_notes.warnings));
    // The view the file was saved showing comes back (once its step is solved, when it is not).
    let shown = match s.view.current.clone() {
        Some(name) => match super::views::show_on_open(s, &name) {
            Ok(r) => {
                warnings.extend(r["warnings"].as_array().into_iter().flatten().filter_map(|w| w.as_str().map(str::to_string)));
                json!({"name": name, "pending": r["pending"], "camera": r["camera"]})
            }
            Err(e) => {
                warnings.push(e.to_string());
                Value::Null
            }
        },
        None => Value::Null,
    };
    let mut reply = summary(s, &warnings);
    reply["view"] = shown;
    reply["import_notes"] = json!(notes);
    reply["stale"] = super::geometry::opened_stale(s, &names);
    let names = names.json();
    reply["renamed"] = names["renamed"].clone();
    reply["mismatched"] = names["mismatched"].clone();
    Ok(reply)
}

fn open(s: &mut Session, p: &Value) -> Result<Value> {
    let path = absolute(&file_param(s, p, "path", Access::Read)?);
    let bytes = read_file(&path, fieldcraft_io::MAX_FILE_BYTES)?;
    load(s, &bytes, Some(path.clone()), true).map_err(|e| EngineError::Params(format!("{path}: {e}")))
}

/// What a save of `s` keeps, from its parameters: `results` (by default every step's latest
/// result) and `geometry` (`embed` or `refer`; by default as the model's file was).
fn keep(s: &Session, p: &Value) -> Result<Keep> {
    let geometry = match opt::<String>(p, "geometry")?.as_deref() {
        None => s.pack_geometry,
        Some("embed") => true,
        Some("refer") => false,
        Some(other) => {
            return Err(EngineError::invalid(
                "geometry",
                format!("must be `embed` or `refer`, not `{}`", other.chars().take(40).collect::<String>()),
            ));
        }
    };
    Ok(Keep { results: opt::<bool>(p, "results")?.unwrap_or(true), geometry })
}

/// What a file of `s` saved with `keep` holds, in words: what a person sending it shares.
fn contents(s: &Session, keep: Keep) -> Vec<String> {
    let mut out = vec!["the model definition, its mesh and the commands that built it".to_string()];
    let steps: Vec<&str> = s.result_steps().map(|(n, _)| n).collect();
    if keep.results && !steps.is_empty() {
        let count = if steps.len() == 1 { "1 step".to_string() } else { format!("{} steps", steps.len()) };
        out.push(format!("the results of {count} ({})", steps.join(", ")));
    }
    if keep.results
        && let Some(series) = s.external_results()
    {
        let count = series.frames.len();
        out.push(format!("{count} imported result frame{}", if count == 1 { "" } else { "s" }));
    }
    let named: Vec<&str> = s.sources.design.iter().chain(&s.sources.meshes).map(|f| f.path()).collect();
    if !named.is_empty() && keep.geometry {
        out.push(format!(
            "a copy of its geometry files ({}): whoever gets the file gets the design and meshes too",
            named.iter().map(|p| file_name(p)).collect::<Vec<_>>().join(", ")
        ));
    } else if !named.is_empty() {
        out.push(format!("references to its geometry files, not the files: {}", named.join(", ")));
    }
    out
}

/// Save to `path` (as given by the caller), keeping what `keep` says.
fn save_to(s: &mut Session, path: &str, keep: Keep) -> Result<Value> {
    let target = absolute(path);
    if std::fs::metadata(&target).is_ok_and(|m| !m.is_file()) {
        return Err(EngineError::Params(format!("`{target}` exists and is not a regular file")));
    }
    let bytes = s.file_bytes_with(Path::new(&target).parent(), keep)?;
    let kept = fieldcraft_io::fs::save_model(Path::new(&target), &bytes)?;
    let holds = contents(s, keep);
    s.mark_saved(target.clone());
    s.kept_results = keep.results.then_some(s.results_stored);
    s.pack_geometry = keep.geometry;
    let mut reply = json!({"path": target, "bytes": bytes.len(), "contents": holds});
    if let Some(kept) = kept {
        let name = |p: &Path| p.file_name().map_or_else(|| p.display().to_string(), |n| n.to_string_lossy().into_owned());
        reply["backup"] = json!(kept.to_string_lossy());
        reply["summary"] = json!(format!(
            "saved {} in format {}; the file it replaced is kept as {}",
            name(Path::new(&target)),
            fieldcraft_io::FORMAT_VERSION,
            name(&kept)
        ));
    }
    Ok(reply)
}

fn save(s: &mut Session, p: &Value) -> Result<Value> {
    let path = match p.get("path") {
        Some(_) => file_param(s, p, "path", Access::Write)?,
        None => {
            let own = s.path.as_deref().ok_or_else(|| EngineError::Params("the model has no file yet: give `path` (or use file.save_as)".into()))?;
            s.checked_path(own, Access::Write)?
        }
    };
    let keep = keep(s, p)?;
    save_to(s, &path, keep)
}

fn save_as(s: &mut Session, p: &Value) -> Result<Value> {
    let path = file_param(s, p, "path", Access::Write)?;
    let keep = keep(s, p)?;
    save_to(s, &path, keep)
}

/// The last part of `path`.
fn file_name(path: &str) -> &str {
    path.rsplit(['/', '\\']).next().unwrap_or(path)
}

/// The recovery folder: `dir` (checked for `access`), else the default one (the app's own folder,
/// which no client names, so it is not confined).
fn recovery_dir(s: &Session, p: &Value, access: Access) -> Result<PathBuf> {
    match p.get("dir") {
        Some(_) => Ok(PathBuf::from(file_param(s, p, "dir", access)?)),
        None => {
            crate::autosave::default_dir().ok_or_else(|| EngineError::Params("no recovery folder: set FIELDCRAFT_RECOVERY_DIR or give `dir`".into()))
        }
    }
}

fn recovery_list(s: &mut Session, p: &Value) -> Result<Value> {
    let mut listed = Vec::new();
    for e in fieldcraft_io::recovery::orphans(&recovery_dir(s, p, Access::Read)?) {
        let mut v = serde_json::to_value(&e).map_err(|e| EngineError::Params(e.to_string()))?;
        if let Some(o) = v.as_object_mut() {
            o.insert("age".into(), json!(e.age()));
        }
        listed.push(v);
    }
    Ok(Value::Array(listed))
}

fn recover(s: &mut Session, p: &Value) -> Result<Value> {
    let dir = recovery_dir(s, p, Access::Read)?;
    let (bytes, entry) = fieldcraft_io::recovery::load(&dir, req::<&str>(p, "id")?)?;
    // Recovered work is unsaved until it is saved. Autosaves keep geometry paths absolute.
    load(s, &bytes, entry.path, false)
}

fn recovery_discard(s: &mut Session, p: &Value) -> Result<Value> {
    let dir = recovery_dir(s, p, Access::Write)?;
    if p.get("all").and_then(Value::as_bool) == Some(true) {
        let ids: Vec<String> = fieldcraft_io::recovery::orphans(&dir).into_iter().map(|e| e.id).collect();
        for id in &ids {
            fieldcraft_io::recovery::remove(&dir, id)?;
        }
        return Ok(json!({"discarded": ids}));
    }
    let id = req::<&str>(p, "id")?;
    fieldcraft_io::recovery::remove(&dir, id)?;
    Ok(json!({"discarded": [id]}))
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use fieldcraft_geometry::sample::{Plate, plate_design};
    use serde_json::json;

    use super::*;

    fn dir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fieldcraft-file-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn imported_frames_and_selected_deformation_survive_a_project_round_trip() {
        use fieldcraft_io::external::{Cell, Field, Frame, Grid, Series};
        let frame = |time| Frame {
            displacement_unit: None,
            time,
            grid: Grid { points: vec![[0.0; 3], [1.0, 0.0, 0.0]], cells: vec![Cell { vtk_type: 3, points: vec![0, 1] }] },
            point_data: std::collections::BTreeMap::from([(
                "deflection".into(),
                Field { components: 3, values: vec![0.0, 0.0, 0.0, 0.0, time, 0.0] },
            )]),
            cell_data: Default::default(),
        };
        let series = Series { frames: vec![frame(0.0), frame(0.125)] };
        let base = dir("imported-frames");
        let path = base.join("result.fieldcraft");
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap();
        s.execute("view.save", &json!({"name": "Native stress", "camera": {"yaw": 45.0, "pitch": 15.0, "fit": true}})).unwrap();
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let revision = s.revision();
        s.set_external_results(series.clone()).unwrap();
        assert!(s.is_dirty());
        assert_eq!(s.revision(), revision);
        assert!(s.result("Bend").is_some());
        let view = s.external_view.as_mut().unwrap();
        view.frame = 1;
        view.displacement = Some("deflection".into());
        view.scale = 8.0;
        let selected = view.clone();
        s.execute("file.save", &json!({})).unwrap();
        assert!(!s.is_dirty());
        let mut reopened = Session::default();
        let summary = reopened.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(summary["external_frames"], 2);
        assert_eq!(summary["view"]["name"], "Native stress");
        assert!(summary["view"]["camera"].is_null(), "the imported display fits its own grid");
        assert!(!reopened.is_dirty());
        assert_eq!(reopened.external_results(), Some(&series));
        assert_eq!(reopened.external_view.as_ref(), Some(&selected));
        assert!(reopened.result("Bend").is_some());
        let damaged = base.join("truncated.fieldcraft");
        let bytes = with_part_edited(&std::fs::read(&path).unwrap(), "external.bin", |b| b.truncate(b.len() - 1));
        std::fs::write(&damaged, bytes).unwrap();
        assert!(reopened.execute("file.open", &json!({"path": damaged})).is_err());
        assert_eq!(reopened.external_view.as_ref(), Some(&selected));
        let design = base.join("different.solidcraft");
        std::fs::write(&design, plate_design(&Plate::default()).unwrap()).unwrap();
        reopened.execute("geometry.open", &json!({"path": design, "model": "new"})).unwrap();
        assert!(reopened.external_results().is_none());
        reopened.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(reopened.external_results(), Some(&series));
        assert_eq!(reopened.external_view.as_ref(), Some(&selected));
        reopened.external_view.as_mut().unwrap().scale = 4.0;
        assert!(reopened.is_dirty());
        let lean = base.join("mesh-only.fieldcraft");
        reopened.execute("file.save_as", &json!({"path": lean, "results": false})).unwrap();
        reopened.execute("file.open", &json!({"path": lean})).unwrap();
        assert!(reopened.external_results().is_none() && reopened.external_view.is_none());
        reopened.set_external_results(series).unwrap();
        reopened.execute("file.new", &json!({})).unwrap();
        assert!(reopened.external_results().is_none() && reopened.external_view.is_none());
        assert_eq!(OpenFileKind::of("step.PvTu"), Some(OpenFileKind::Results));
        assert_eq!(OpenFileKind::of("run.PvD"), Some(OpenFileKind::Results));
        assert_eq!(OpenFileKind::of("run.VtU").unwrap().command(), "results.import.vtu");
    }

    /// A `.fieldcraft` file from an earlier version opens as a model, and saving it keeps its own name; `.fc` and
    /// `.fieldcraft` are both models whatever their case.
    #[test]
    fn a_legacy_fieldcraft_file_opens_and_keeps_its_name() {
        for path in ["a.fc", "a.FC", "a.fieldcraft", "a.FieldCraft"] {
            assert_eq!(OpenFileKind::of(path), Some(OpenFileKind::Model), "{path}");
        }
        assert_eq!(OpenFileKind::of("a.fcstd").map(OpenFileKind::command), Some("geometry.open"));
        let d = dir("legacy-extension");
        let mut s = Session::default();
        defined(&mut s);
        let saved = d.join("beam.fc");
        s.execute("file.save_as", &json!({"path": saved})).unwrap();
        let legacy = d.join("beam.fieldcraft");
        std::fs::copy(&saved, &legacy).unwrap();
        let mut opened = Session::default();
        opened.execute("file.open", &json!({"path": legacy})).unwrap();
        assert_eq!(opened.model.nodes(), s.model.nodes());
        opened.execute("mesh.node.add", &json!({"label": 9, "xyz": [2, 0, 0]})).unwrap();
        let r = opened.execute("file.save", &json!({})).unwrap();
        let legacy = legacy.to_string_lossy().into_owned();
        assert_eq!((r["path"].as_str(), opened.path.as_deref()), (Some(legacy.as_str()), Some(legacy.as_str())));
        let back = fieldcraft_io::read(&std::fs::read(&legacy).unwrap()).unwrap();
        assert_eq!(back.model.nodes().len(), s.model.nodes().len() + 1, "the change is in the file it was opened from");
        let _ = std::fs::remove_dir_all(&d);
    }

    fn defined(s: &mut Session) {
        for (i, c) in [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]].iter().enumerate() {
            s.execute("mesh.node.add", &json!({"label": i + 1, "xyz": c})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}})).unwrap();
    }

    /// `file.new` empties the model, its journal and its undo history, and has nothing to save.
    #[test]
    fn new_starts_an_empty_model() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 10_000, "xyz": [0, 0, 0]})).unwrap();
        let r = s.execute("file.new", &json!({})).unwrap();
        assert_eq!((r["nodes"].as_u64(), r["elements"].as_u64(), r["journal"].as_u64()), (Some(0), Some(0), Some(0)), "{r}");
        assert!(s.model.materials().is_empty() && s.model.steps().is_empty() && s.design.is_none() && s.sample.is_none());
        assert!(!s.is_dirty(), "an empty model has nothing to save");
        assert!(s.execute("edit.undo", &json!({})).is_err(), "the undo history starts empty");
    }

    #[test]
    fn step_source_reopens_from_disk_and_from_the_packed_model() {
        let d = dir("step-roundtrip");
        let path = d.join("pair.STP");
        let model = d.join("pair.fieldcraft");
        std::fs::write(&path, fieldcraft_geometry::sample::step_assembly(10.0).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let before = s.execute("geometry.bodies", &json!({})).unwrap();
        assert_eq!(before.as_array().unwrap().len(), 2);
        let first = &s.design.as_ref().unwrap().bodies[0];
        let set = json!({"name":"Contact", "geometry":[{"body":first.name, "face":first.faces()[0].name}]});
        s.execute("model.set.create", &set).unwrap();
        std::fs::write(&path, fieldcraft_geometry::sample::step_assembly(15.0).unwrap()).unwrap();
        let updated = s.execute("geometry.open", &json!({"path":path,"model":"keep"})).unwrap();
        assert_eq!(updated["stale"]["references"], json!([]), "{updated}");
        assert_eq!(updated["stale"]["sets"], json!([]), "{updated}");
        let revised = s.execute("geometry.bodies", &json!({})).unwrap();
        assert_ne!(before, revised, "the second occurrence moved");
        s.execute("file.save_as", &json!({"path":model, "geometry":"embed"})).unwrap();
        for embedded in [false, true] {
            if embedded {
                std::fs::remove_file(&path).unwrap();
            }
            let mut t = Session::default();
            let opened = t.execute("file.open", &json!({"path":model})).unwrap();
            assert!(opened["design"].is_string(), "{opened}");
            assert_eq!(t.execute("geometry.bodies", &json!({})).unwrap(), revised);
            assert_eq!(t.model, s.model);
        }
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn invalid_exchange_records_leave_the_open_design_intact() {
        let d = dir("invalid-exchange");
        let valid = fieldcraft_geometry::sample::step_assembly(10.0).unwrap();
        let good = d.join("original.step");
        std::fs::write(&good, &valid).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path":good})).unwrap();
        let before = s.execute("geometry.bodies", &json!({})).unwrap();

        // Keep the STEP header but truncate the data, or damage entity declarations in the complete file.
        let first_entity = valid.iter().position(|b| *b == b'#').unwrap();
        let mut bad_ids = valid.clone();
        for line in bad_ids.split_mut(|b| *b == b'\n') {
            if line.first() == Some(&b'#') {
                line[0] = b'?';
            }
        }
        // Keep the IGES parameter data but remove the directory section designators (column 73).
        let mut bad_directory = fieldcraft_geometry::sample::iges_block().unwrap();
        for line in bad_directory.split_mut(|b| *b == b'\n') {
            if line.get(72) == Some(&b'D') {
                line[72] = b'?';
            }
        }
        for (name, bytes) in
            [("truncated.step", &valid[..first_entity + 2]), ("mutated.stp", bad_ids.as_slice()), ("directory.iges", bad_directory.as_slice())]
        {
            let path = d.join(name);
            std::fs::write(&path, bytes).unwrap();
            let error = s.execute("geometry.open", &json!({"path":path, "model":"new"})).unwrap_err().to_string();
            assert!(error.contains("cannot open") && error.contains(name), "{error}");
            assert_eq!(s.execute("geometry.bodies", &json!({})).unwrap(), before);
        }
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn exchange_reader_and_visibility_warnings_reach_the_command_reply() {
        let d = dir("exchange-warnings");
        let path = d.join("hidden.step");
        let mut text = String::from_utf8(fieldcraft_geometry::sample::step_assembly(10.0).unwrap()).unwrap();
        let solid = text.lines().find(|l| l.contains("MANIFOLD_SOLID_BREP(")).unwrap();
        let id = solid.split_once('=').unwrap().0.trim();
        let next = text.lines().filter_map(|l| l.split_once('=')?.0.trim().strip_prefix('#')?.parse::<u64>().ok()).max().unwrap() + 1;
        // The reader warns about the repeated definition and keeps the original geometry.
        let records = format!("{solid}\n#{next}=INVISIBILITY(({id}));\n");
        let end = text.rfind("ENDSEC;").unwrap();
        text.insert_str(end, &records);
        std::fs::write(&path, text).unwrap();
        let mut s = Session::default();
        let r = s.execute("geometry.open", &json!({"path":path})).unwrap();
        let warnings: Vec<_> = r["warnings"].as_array().unwrap().iter().map(|w| w.as_str().unwrap()).collect();
        assert!(warnings.iter().any(|w| w.contains("defines some of its records twice")), "{r}");
        assert_eq!(r["bodies"], json!(["Insert", "Insert (2)"]));
        assert!(warnings.iter().any(|w| w.starts_with("2 bodies hidden in the CAD model were included: Insert and Insert (2).")), "{r}");
        assert_eq!(r["import_notes"].as_array().map(Vec::len), Some(2), "{r}");
        // Opening the saved model reads the file again and says the same, details and all.
        let model = d.join("pair.fieldcraft");
        s.execute("file.save_as", &json!({"path": model})).unwrap();
        let reopened = Session::default().execute("file.open", &json!({"path": model})).unwrap();
        assert_eq!(reopened["import_notes"], r["import_notes"], "{reopened}");
        let _ = std::fs::remove_dir_all(d);
    }

    #[cfg(unix)]
    #[test]
    fn confined_step_link_keeps_its_format_when_the_model_reopens() {
        let d = dir("step-link").canonicalize().unwrap();
        let target = d.join("geometry");
        let link = d.join("pair.step");
        let model = d.join("pair.fieldcraft");
        std::fs::write(&target, fieldcraft_geometry::sample::step_assembly(10.0).unwrap()).unwrap();
        std::os::unix::fs::symlink(&target, &link).unwrap();
        let roots = Roots::new(Some(&d), Some(&d)).unwrap();
        let mut s = Session { file_access: roots.clone(), ..Session::default() };
        let opened = s.execute("geometry.open", &json!({"path": link})).unwrap();
        assert_eq!(opened["bodies"], json!(["Insert", "Insert (2)"]));
        s.execute("file.save_as", &json!({"path": model, "geometry": "embed"})).unwrap();
        let saved = fieldcraft_io::read(&std::fs::read(&model).unwrap()).unwrap();
        assert_eq!(saved.geometry.design.as_ref().unwrap().path(), "pair.step");

        let mut reopened = Session { file_access: roots, ..Session::default() };
        let linked = reopened.execute("file.open", &json!({"path": model})).unwrap();
        assert_eq!(linked["warnings"], json!([]));
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        assert_eq!(reopened.execute("geometry.bodies", &json!({})).unwrap(), bodies);
        std::fs::remove_file(&link).unwrap();
        reopened.execute("file.open", &json!({"path": model})).unwrap();
        assert_eq!(reopened.execute("geometry.bodies", &json!({})).unwrap(), bodies);
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn save_and_open_keep_the_model_journal_and_design() {
        let d = dir("roundtrip");
        let design = d.join("plate.solidcraft");
        std::fs::write(&design, plate_design(&Plate::default()).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design})).unwrap();
        defined(&mut s);
        assert!(s.execute("file.save", &json!({})).is_err(), "no file yet, and no dialog");
        let path = d.join("bracket.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        assert!(!s.is_dirty());
        let bytes = std::fs::read(&path).unwrap();
        let file = fieldcraft_io::read(&bytes).unwrap();
        assert_eq!(file.geometry.design.as_ref().unwrap().path(), "plate.solidcraft", "stored next to the model, relative");

        // Saving again keeps the previous version and gives the same bytes.
        s.execute("file.save", &json!({})).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), bytes);
        assert_eq!(std::fs::read(fieldcraft_io::fs::backup_path(&path)).unwrap(), bytes);

        let mut t = Session::default();
        t.execute("mesh.node.add", &json!({"label": 9, "xyz": [0, 0, 0]})).unwrap();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(r["design"], json!(s.design.as_ref().unwrap().name));
        assert_eq!(t.model, s.model);
        assert_eq!(t.journal, s.journal);
        assert_eq!(t.undo_depth(), (0, 0), "a new model's history starts empty");
        assert!(!t.is_dirty());
        assert!(t.design.is_some());

        // The design changed since: the model opens, with a warning.
        std::fs::write(&design, plate_design(&Plate { width: 60.0, ..Plate::default() }).unwrap()).unwrap();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert!(r["warnings"][0].as_str().unwrap().contains("changed since"), "{r}");
        assert!(t.design.is_some());

        // The design is gone: the model opens without it and keeps the reference.
        std::fs::remove_file(&design).unwrap();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert!(r["warnings"][0].as_str().unwrap().contains("not opened"), "{r}");
        assert!(t.design.is_none());
        assert_eq!(t.model, s.model);
        assert_eq!(t.sources.design.as_ref().unwrap().path(), design.to_string_lossy());
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_confined_session_reads_and_writes_only_inside_its_roots() {
        let d = dir("roots");
        let (input, output, outside) = (d.join("in"), d.join("out"), d.join("outside"));
        for f in [&input, &output, &outside] {
            std::fs::create_dir_all(f).unwrap();
        }
        let design = plate_design(&Plate::default()).unwrap();
        std::fs::write(input.join("plate.solidcraft"), &design).unwrap();
        std::fs::write(outside.join("plate.solidcraft"), &design).unwrap();
        let mut s = Session { file_access: Roots::new(Some(&input), Some(&output)).unwrap(), ..Session::default() };
        let refused = |r: Result<Value>| {
            let e = r.unwrap_err().to_string();
            assert!(e.starts_with("automation"), "{e}");
        };
        refused(s.execute("geometry.open", &json!({"path": outside.join("plate.solidcraft")})));
        refused(s.execute("geometry.import.mesh", &json!({"path": outside.join("x.3mf")})));
        refused(s.execute("file.open", &json!({"path": outside.join("x.fieldcraft")})));
        refused(s.execute("file.recovery.list", &json!({"dir": outside})));
        refused(s.execute("file.recovery.discard", &json!({"all": true, "dir": input})));
        s.execute("geometry.open", &json!({"path": input.join("plate.solidcraft")})).unwrap();
        defined(&mut s);
        // A section, so deck.write has all it needs and reaches its path.
        s.execute("model.set.create", &json!({"name": "all", "elements": [1]})).unwrap();
        s.execute("model.section.create", &json!({"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        // Writes go to the write root only: not the read root, not elsewhere.
        refused(s.execute("file.save_as", &json!({"path": input.join("m.fieldcraft")})));
        refused(s.execute("file.save_as", &json!({"path": outside.join("m.fieldcraft")})));
        refused(s.execute("file.save_as", &json!({"path": output.join("../outside/m.fieldcraft")})));
        refused(s.execute("deck.write", &json!({"format": "abaqus", "path": outside.join("m.inp")})));
        let saved = output.join("m.fieldcraft");
        s.execute("file.save_as", &json!({"path": saved})).unwrap();
        assert!(saved.is_file());
        assert_eq!(std::fs::read_dir(&outside).unwrap().count(), 1, "nothing written outside");

        // The roots survive opening a file; a model whose design lies outside the read root
        // opens without it.
        let mut other = Session::default();
        other.execute("geometry.open", &json!({"path": outside.join("plate.solidcraft")})).unwrap();
        other.execute("file.save_as", &json!({"path": input.join("other.fieldcraft")})).unwrap();
        let r = s.execute("file.open", &json!({"path": input.join("other.fieldcraft")})).unwrap();
        assert!(r["warnings"][0].as_str().unwrap().contains("automation path rejected"), "{r}");
        assert!(s.design.is_none());
        assert!(s.file_access.is_confined());
        refused(s.execute("file.save", &json!({})));
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The writers of the format 1 fixtures of `fieldcraft-io` (crates/io/tests/formats/v1).
    const V1_WRITERS: [&str; 5] = ["0.4.0", "0.5.0", "0.6.0", "0.7.0", "develop-2eb3515c"];

    /// The format 1 fixtures `writer` made, copied to a fresh folder.
    fn v1_fixtures(tag: &str, writer: &str) -> PathBuf {
        let d = dir(&format!("{tag}-{writer}"));
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("../io/tests/formats/v1").join(writer);
        for e in std::fs::read_dir(src).unwrap() {
            let p = e.unwrap().path();
            if fieldcraft_io::is_model_path(&p) || p.extension().is_some_and(|x| x == "solidcraft") {
                std::fs::copy(&p, d.join(p.file_name().unwrap())).unwrap();
            }
        }
        d
    }

    /// Every file in `d` with its bytes and modification time.
    fn contents(d: &Path) -> Vec<(String, Vec<u8>, std::time::SystemTime)> {
        let mut all: Vec<_> = std::fs::read_dir(d)
            .unwrap()
            .map(|e| {
                let p = e.unwrap().path();
                (
                    p.file_name().unwrap().to_string_lossy().into_owned(),
                    std::fs::read(&p).unwrap(),
                    std::fs::metadata(&p).unwrap().modified().unwrap(),
                )
            })
            .collect();
        all.sort();
        all
    }

    /// Every `"face"` string anywhere in a model.
    fn face_names(v: &Value, out: &mut BTreeSet<String>) {
        match v {
            Value::Object(m) => {
                for (k, v) in m {
                    match v.as_str() {
                        Some(name) if k == "face" => {
                            out.insert(name.to_string());
                        }
                        _ => face_names(v, out),
                    }
                }
            }
            Value::Array(a) => a.iter().for_each(|v| face_names(v, out)),
            _ => {}
        }
    }

    /// A face name in SolidCraft's current grammar, where a face derived from others names them
    /// in brackets: `F2:inner:F1:+x` (before 2874e78) is `F2:inner(F1:+x)`.
    fn current_face_name(name: &str) -> String {
        let mut parts = name.splitn(3, ':');
        match (parts.next(), parts.next(), parts.next()) {
            (Some(id), Some(kind), Some(rest))
                if id.starts_with('F') && rest.strip_prefix('F').is_some_and(|r| r.starts_with(|c: char| c.is_ascii_digit())) =>
            {
                format!("{id}:{kind}({})", current_face_name(rest))
            }
            _ => name.to_string(),
        }
    }

    /// Every format 1 fixture opens, migrated, as the reader gives it, with its geometry; opening
    /// writes nothing.
    #[test]
    fn format_1_models_open_migrated_and_opening_writes_nothing() {
        for writer in V1_WRITERS {
            format_1_models_of(writer);
        }
    }

    fn format_1_models_of(writer: &str) {
        let d = v1_fixtures("v1-open", writer);
        let before = contents(&d);
        let models: Vec<PathBuf> = before.iter().filter(|f| fieldcraft_io::is_model_path(Path::new(&f.0))).map(|f| d.join(&f.0)).collect();
        assert!(models.len() >= 6, "{writer}");
        for path in &models {
            let mut s = Session::default();
            let r = s.execute("file.open", &json!({"path": path})).unwrap();
            assert_eq!(r["migrated_from"], 1, "{r}");
            // Each face name followed to the design's current name is a warning of its own.
            let (renames, warnings): (Vec<&Value>, Vec<&Value>) = r["warnings"]
                .as_array()
                .unwrap()
                .iter()
                .partition(|w| w.as_str().is_some_and(|w| w.ends_with("save the model to keep the new name")));
            // A mesh of the millimetre design in a model of metres or inches opens with a note
            // saying what changed, kept with the migrated-from note until the first save.
            if ["design-metres", "design-inches", "mixed-metres"].iter().any(|n| path.file_stem().is_some_and(|s| s == *n)) {
                let w = json!(warnings).to_string();
                assert!(w.contains("was made from a SolidCraft design") && w.contains("results will differ"), "{w}");
                assert_eq!(s.migration_notes.len(), 1, "{}", path.display());
            } else {
                assert!(warnings.is_empty(), "{}: {r}", path.display());
            }
            assert_eq!(s.migrated_from, Some(1));
            let file = fieldcraft_io::read(&std::fs::read(path).unwrap()).unwrap();
            // The design's face names the fixture was saved with are followed to SolidCraft's
            // current names (`cmd/names.rs`): exactly the old names it carries are renamed, each to
            // its name in the current grammar, and only then is the model changed (to be saved
            // deliberately). Opening anything else leaves it as the file reads.
            let mut stale = BTreeSet::new();
            face_names(&serde_json::to_value(&file.model).unwrap(), &mut stale);
            stale.retain(|n| current_face_name(n) != *n);
            let renamed: BTreeMap<String, String> = r["renamed"]
                .as_array()
                .unwrap()
                .iter()
                .map(|e| (e["from"]["face"].as_str().unwrap().to_string(), e["to"]["face"].as_str().unwrap().to_string()))
                .collect();
            assert_eq!(renamed.keys().cloned().collect::<BTreeSet<_>>(), stale, "{}: {r}", path.display());
            assert_eq!(renames.len(), renamed.len(), "{}: {r}", path.display());
            for (from, to) in &renamed {
                assert_eq!(*to, current_face_name(from), "{}", path.display());
            }
            assert_eq!(r["stale"]["references"], json!([]), "{}: {r}", path.display());
            assert_eq!(s.is_dirty(), !renamed.is_empty(), "{}: changed exactly when a name was followed", path.display());
            if renamed.is_empty() {
                assert_eq!((&s.model, &s.journal, &s.view), (&file.model, &file.journal, &file.view));
            }
        }
        assert_eq!(contents(&d), before, "opening wrote nothing");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The journal of every migrated fixture replays to its migrated model: the step keeps the
    /// journal's numbers as they were typed and names their units, and replay reads them so.
    #[test]
    fn every_migrated_journal_replays_to_its_migrated_model() {
        // As written, and relabelled into every system (the defaults format 2 filled in mean
        // other numbers in each): bit for bit.
        const SYSTEMS: [Option<&str>; 6] =
            [None, Some("mm-t-s-N-MPa"), Some("m-kg-s-N-Pa"), Some("mm-kg-ms-kN-GPa"), Some("mm-g-ms-N-MPa"), Some("in-lbf-s-psi")];
        let (mut checked, mut worst) = (0, 0.0f64);
        for writer in V1_WRITERS {
            let d = v1_fixtures("v1-replay", writer);
            let mut models: Vec<PathBuf> =
                std::fs::read_dir(&d).unwrap().map(|e| e.unwrap().path()).filter(|p| fieldcraft_io::is_model_path(p)).collect();
            models.sort();
            for original in &models {
                for system in SYSTEMS {
                    let path = match system {
                        None => original.clone(),
                        Some(system) => {
                            let p = d.join(format!("relabelled-{system}.fieldcraft"));
                            std::fs::write(&p, relabelled(&std::fs::read(original).unwrap(), system)).unwrap();
                            p
                        }
                    };
                    let what = format!("{writer} {} as {system:?}", original.display());
                    let mut opened = Session::default();
                    opened.execute("file.open", &json!({"path": path})).unwrap_or_else(|e| panic!("{what}: {e}"));
                    let file = fieldcraft_io::read(&std::fs::read(&path).unwrap()).unwrap();
                    let h = &file.journal_header;
                    let commands: Vec<Value> = file.journal.iter().map(|(c, p)| json!({"command": c, "params": p})).collect();
                    let mut script = json!({"units": h.units, "model_units": h.model_units, "commands": commands});
                    // A design is named relative to the model's folder.
                    for c in script["commands"].as_array_mut().unwrap() {
                        if c["command"] == "geometry.open"
                            && let Some(p) = c["params"]["path"].as_str()
                        {
                            c["params"]["path"] = json!(d.join(p));
                        }
                    }
                    let mut replayed = Session::default();
                    replayed.run_script(&script).unwrap_or_else(|e| {
                        let steps: Vec<String> = file.journal.iter().enumerate().map(|(k, (c, p))| format!("{}: {c} {p}", k + 1)).collect();
                        panic!("{what}: {e}\nits journal:\n{}", steps.join("\n"))
                    });
                    // Bit for bit, but for coordinates a mesher computed after another one on
                    // the same mesh (a relaxation after a tet mesh): it sees the millimetre image
                    // of the stored metres, within an ulp of what 0.7.0 saw.
                    let (mut a, mut b) = (serde_json::to_value(&replayed.model).unwrap(), serde_json::to_value(&opened.model).unwrap());
                    worst = worst.max(settle_coordinates(&mut a, &mut b, ""));
                    settle_prose(&mut a, &mut b, "");
                    // A mesh made from a design is SolidCraft's tessellation of it (and a relaxation
                    // of it records its cells), and a mesh plan lists the design's faces in
                    // SolidCraft's order, all of which the pin
                    // decides: the 0.7.0 files hold the truck kernel's, and SolidCraft v0.40
                    // tessellates and orders the same faces otherwise. Everything else replays
                    // bit for bit.
                    let from_design = script["commands"].as_array().is_some_and(|c| c.iter().any(|c| c["command"] == "geometry.open"));
                    if from_design {
                        for v in [&mut a, &mut b] {
                            for key in ["nodes", "elements", "classification", "mesh_plans", "relaxations"] {
                                v.as_object_mut().map(|m| m.remove(key));
                            }
                        }
                    }
                    if a != b {
                        panic!("{what}: the replay differs at {}", difference(&a, &b, ""));
                    }
                    checked += 1;
                }
            }
            let _ = std::fs::remove_dir_all(&d);
        }
        assert!(checked >= 100, "{checked}");
        // Of models about 0.1 m across: a few ulps.
        assert!(worst < 1e-15, "{worst}");
    }

    /// Where `a` and `b` hold the same node or relaxation coordinate up to 1e-12 (relative to
    /// 1 m), make them equal; the largest such difference.
    fn settle_coordinates(a: &mut Value, b: &mut Value, at: &str) -> f64 {
        let coordinate = at.starts_with("/nodes/") || (at.starts_with("/relaxations/") && (at.contains("/at/") || at.contains("/moved/")));
        match (a, b) {
            (Value::Number(x), Value::Number(y)) if coordinate => {
                let (p, q) = (x.as_f64().unwrap_or(f64::NAN), y.as_f64().unwrap_or(f64::NAN));
                let d = (p - q).abs();
                if d > 0.0 && d < 1e-12 {
                    *x = y.clone();
                    return d;
                }
                0.0
            }
            (Value::Object(x), Value::Object(y)) => {
                x.iter_mut().filter_map(|(k, v)| y.get_mut(k).map(|w| settle_coordinates(v, w, &format!("{at}/{k}")))).fold(0.0, f64::max)
            }
            (Value::Array(x), Value::Array(y)) => {
                x.iter_mut().zip(y.iter_mut()).enumerate().map(|(i, (v, w))| settle_coordinates(v, w, &format!("{at}/{i}"))).fold(0.0, f64::max)
            }
            _ => 0.0,
        }
    }

    /// Where `a` and `b` hold a mesh plan's prose (a feature's note, a cut's or unmapped
    /// feature's reason, the plan's notes), make them equal: the text is this release's wording
    /// and number format, the release that wrote the file had its own; the plan's data is
    /// compared as it is.
    fn settle_prose(a: &mut Value, b: &mut Value, at: &str) {
        let prose = at.starts_with("/mesh_plans/") && (at.ends_with("/note") || at.ends_with("/reason") || at.rsplit('/').nth(1) == Some("notes"));
        match (a, b) {
            (Value::String(x), Value::String(y)) if prose => *x = y.clone(),
            (Value::Object(x), Value::Object(y)) => x.iter_mut().for_each(|(k, v)| {
                if let Some(w) = y.get_mut(k) {
                    settle_prose(v, w, &format!("{at}/{k}"));
                }
            }),
            (Value::Array(x), Value::Array(y)) => {
                x.iter_mut().zip(y.iter_mut()).enumerate().for_each(|(i, (v, w))| settle_prose(v, w, &format!("{at}/{i}")))
            }
            _ => {}
        }
    }

    /// Where `a` and `b` first differ, with both values there.
    fn difference(a: &Value, b: &Value, at: &str) -> String {
        match (a, b) {
            (Value::Object(x), Value::Object(y)) => x.keys().chain(y.keys()).find(|k| x.get(*k) != y.get(*k)).map_or(format!("{at}: (same)"), |k| {
                difference(x.get(k).unwrap_or(&Value::Null), y.get(k).unwrap_or(&Value::Null), &format!("{at}/{k}"))
            }),
            (Value::Array(x), Value::Array(y)) if x.len() == y.len() => x
                .iter()
                .zip(y)
                .enumerate()
                .find(|(_, (p, q))| p != q)
                .map_or(format!("{at}: (same)"), |(i, (p, q))| difference(p, q, &format!("{at}/{i}"))),
            _ => format!("{at}: {a} vs {b}"),
        }
    }

    /// The format 1 file `bytes` declaring `system`: its model's `units` and the journal's
    /// `model.units` say so, the manifest's sizes and hashes follow.
    fn relabelled(bytes: &[u8], system: &str) -> Vec<u8> {
        use std::io::{Read, Write};
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
        let mut parts: Vec<(String, Vec<u8>)> = (0..zip.len())
            .map(|i| {
                let mut f = zip.by_index(i).unwrap();
                let mut b = Vec::new();
                f.read_to_end(&mut b).unwrap();
                (f.name().unwrap().to_string(), b)
            })
            .collect();
        let mut hashes = Vec::new();
        for (name, b) in &mut parts {
            let edited = match name.as_str() {
                "model.json" => {
                    let mut m: Value = serde_json::from_slice(b).unwrap();
                    m["units"] = json!(system);
                    serde_json::to_vec(&m).unwrap()
                }
                "journal.json" => {
                    // A model gets its system from a command (a file of a system names it in
                    // its journal): changed where there is one, the first command otherwise.
                    let mut j: Value = serde_json::from_slice(b).unwrap();
                    let list = j.as_array_mut().unwrap();
                    let mut named = false;
                    for c in list.iter_mut() {
                        if c["command"] == "model.units" {
                            c["params"]["system"] = json!(system);
                            named = true;
                        }
                    }
                    if !named {
                        list.insert(0, json!({"command": "model.units", "params": {"system": system}}));
                    }
                    serde_json::to_vec(&j).unwrap()
                }
                _ => continue,
            };
            hashes.push((name.clone(), json!({"bytes": edited.len(), "sha256": fieldcraft_io::sha256_hex(&edited)})));
            *b = edited;
        }
        let mut manifest: Value = serde_json::from_slice(&parts[0].1).unwrap();
        for (name, h) in hashes {
            manifest["parts"][&name] = h;
        }
        parts[0].1 = serde_json::to_vec(&manifest).unwrap();
        let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        for (name, b) in &parts {
            out.start_file(name, zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored)).unwrap();
            out.write_all(b).unwrap();
        }
        out.finish().unwrap().into_inner()
    }

    /// Replaying a 0.7.0 journal reads a geometry command's numbers as millimetres only in a
    /// model built on a design: a block model of metres moves its nodes in metres, and a command
    /// that acted on a block beside a mesh of the design is refused rather than guessed.
    #[test]
    fn legacy_geometry_commands_replay_in_the_unit_they_were_typed_in() {
        let d = v1_fixtures("v1-legacy", "0.7.0");
        let replay = |name: &str, system: &str, extra: Value| -> Result<Session> {
            let path = d.join(format!("{name}-{system}.fieldcraft"));
            std::fs::write(&path, relabelled(&std::fs::read(d.join(format!("{name}.fieldcraft"))).unwrap(), system)).unwrap();
            let file = fieldcraft_io::read(&std::fs::read(&path).unwrap()).unwrap();
            let mut commands: Vec<Value> = file.journal.iter().map(|(c, p)| json!({"command": c, "params": p})).collect();
            for c in &mut commands {
                if c["command"] == "geometry.open" {
                    c["params"]["path"] = json!(d.join(c["params"]["path"].as_str().unwrap()));
                }
            }
            commands.push(extra);
            let h = &file.journal_header;
            let mut s = Session::default();
            s.run_script(&json!({"units": h.units, "model_units": h.model_units, "commands": commands}))?;
            Ok(s)
        };
        let s = replay(
            "hex-static",
            "m-kg-s-N-Pa",
            json!({"command": "mesh.node.move", "params": {"nodes": [20], "by": [1, 0, 0], "on_geometry": false, "guard": "none"}}),
        )
        .unwrap();
        assert_eq!(s.model.node(20).unwrap().xyz[0], 41.0);
        // Node 1 is the block `Bar`'s (typed in metres) beside the design's `Case`.
        let e = replay(
            "mixed-metres",
            "m-kg-s-N-Pa",
            json!({"command": "mesh.node.move", "params": {"nodes": [1], "by": [1, 0, 0], "on_geometry": false, "guard": "none"}}),
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("from FieldCraft 0.7 acted on node 1 of block body `Bar`, typed in m") && e.contains("cannot be replayed exactly"), "{e}");
        // So is one over the whole mesh, given no target.
        let e = replay("mixed-metres", "m-kg-s-N-Pa", json!({"command": "mesh.node.relax", "params": {"mode": "strong"}})).unwrap_err().to_string();
        assert!(e.contains("acted on every body of the mesh, the block body `Bar` (typed in m)") && e.contains("cannot be replayed exactly"), "{e}");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A fluid model of 0.7.0 typed in kelvin keeps its lattice counting from 0 K (the scheme is
    /// not invariant under a shift of the temperature scale), whatever it is shown in: the same
    /// heat in SI shown in K or in °C.
    #[test]
    fn a_kelvin_fluid_model_solves_as_it_did_whatever_it_is_shown_in() {
        let d = v1_fixtures("v1-fluid", "0.7.0");
        let mut s = Session::default();
        s.execute("file.open", &json!({"path": d.join("fluid-metres.fieldcraft")})).unwrap();
        assert_eq!(s.model.fluid_domain("Duct").and_then(|f| f.thermal.as_ref()).map(|t| t.temperature_zero), Some(0.0));
        let heat = |s: &mut Session| -> Vec<f64> {
            s.execute("solve.fluid", &json!({})).unwrap();
            let Some(crate::StepResult::Fluid(r)) = s.result("Flow").map(|r| r.as_ref()) else { panic!("no fluid result") };
            r.heat.iter().map(|h| *h.power.last().unwrap()).collect()
        };
        let in_kelvin = heat(&mut s);
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        assert_eq!(heat(&mut s), in_kelvin, "how it is shown changes nothing solved");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The first save over a format 1 file keeps a copy of it, says so, and is the only one.
    #[test]
    fn the_first_save_over_a_format_1_file_keeps_it() {
        let d = v1_fixtures("v1-save", "0.7.0");
        let path = d.join("hex-static.fieldcraft");
        let original = std::fs::read(&path).unwrap();
        let mut s = Session::default();
        s.execute("file.open", &json!({"path": path})).unwrap();
        s.execute("model.material.create", &json!({"name": "Alu", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}})).unwrap();
        // Undo back to the migrated state keeps the mark.
        s.execute("edit.undo", &json!({})).unwrap();
        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(s.migrated_from, Some(1));
        let r = s.execute("file.save", &json!({})).unwrap();
        let kept = d.join("hex-static.v1.fieldcraft");
        assert_eq!(r["backup"], json!(kept.to_string_lossy()), "{r}");
        assert!(r["summary"].as_str().unwrap().contains("kept as hex-static.v1.fieldcraft"), "{r}");
        assert_eq!(std::fs::read(&kept).unwrap(), original);
        assert_eq!(s.migrated_from, None);
        assert_eq!(fieldcraft_io::fs::format_of_file(&path), Some(fieldcraft_io::FORMAT_VERSION));
        let r = s.execute("file.save", &json!({})).unwrap();
        assert!(r.get("backup").is_none(), "{r}");
        assert_eq!(std::fs::read(&kept).unwrap(), original, "the copy stays as it was");

        // Save As elsewhere leaves the format 1 original alone and drops the mark.
        let other = d.join("every-kind.fieldcraft");
        let other_bytes = std::fs::read(&other).unwrap();
        s.execute("file.open", &json!({"path": other})).unwrap();
        s.execute("file.save_as", &json!({"path": d.join("copy.fieldcraft")})).unwrap();
        assert_eq!((s.migrated_from, std::fs::read(&other).unwrap()), (None, other_bytes));
        assert!(!d.join("every-kind.v1.fieldcraft").exists());
        let _ = std::fs::remove_dir_all(&d);
    }

    /// Work recovered from an autosave of a migrated model still counts as migrated: the autosave
    /// is format 2, but the file it saves over is format 1.
    #[test]
    fn recovered_work_over_a_format_1_file_keeps_it_too() {
        let d = v1_fixtures("v1-recover", "0.6.0");
        let recovery = d.join("recovery");
        let path = d.join("tet-frequency.fieldcraft");
        let original = std::fs::read(&path).unwrap();
        let mut s = Session::default();
        s.execute("file.open", &json!({"path": path})).unwrap();
        s.execute("model.material.create", &json!({"name": "Alu", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}})).unwrap();
        let mut autosave = crate::autosave::Autosaver::new(&recovery).unwrap();
        assert!(autosave.save(&s).unwrap());
        let id = autosave.id().to_string();
        drop(autosave);
        assert_eq!(std::fs::read(&path).unwrap(), original, "autosaving never touches the model's own file");

        let mut t = Session::default();
        let r = t.execute("file.recover", &json!({"id": id, "dir": recovery})).unwrap();
        assert_eq!(r["migrated_from"], 1, "{r}");
        assert!(t.is_dirty());
        assert_eq!(std::fs::read(&path).unwrap(), original, "recovering writes nothing");
        t.execute("file.save", &json!({})).unwrap();
        assert_eq!(std::fs::read(d.join("tet-frequency.v1.fieldcraft")).unwrap(), original);

        // The file was replaced by a later FieldCraft since the autosave: the work is not
        // "migrated from" it, but a save still keeps it. A confined session reads no file
        // outside its roots to find out.
        let later = {
            use std::io::{Read, Write};
            let mut zip = zip::ZipArchive::new(std::io::Cursor::new(&original)).unwrap();
            let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
            for i in 0..zip.len() {
                let mut f = zip.by_index(i).unwrap();
                let (name, mut b) = (f.name().unwrap().to_string(), Vec::new());
                f.read_to_end(&mut b).unwrap();
                if name == "fieldcraft.json" {
                    b = String::from_utf8(b)
                        .unwrap()
                        .replace("fieldcraft/1", &format!("fieldcraft/{}", fieldcraft_io::FORMAT_VERSION + 1))
                        .into_bytes();
                }
                out.start_file(name, zip::write::SimpleFileOptions::default()).unwrap();
                out.write_all(&b).unwrap();
            }
            out.finish().unwrap().into_inner()
        };
        std::fs::write(&path, &later).unwrap();
        let mut u = Session::default();
        let r = u.execute("file.recover", &json!({"id": id, "dir": recovery})).unwrap();
        assert_eq!(r["migrated_from"], Value::Null, "{r}");
        let r = u.execute("file.save", &json!({})).unwrap();
        assert!(r["backup"].as_str().unwrap().ends_with(&format!("tet-frequency.v{}.fieldcraft", fieldcraft_io::FORMAT_VERSION + 1)), "{r}");
        let elsewhere = d.join("elsewhere");
        std::fs::create_dir_all(&elsewhere).unwrap();
        let mut confined = Session { file_access: Roots::new(Some(&recovery), Some(&elsewhere)).unwrap(), ..Session::default() };
        std::fs::write(&path, &original).unwrap();
        let r = confined.execute("file.recover", &json!({"id": id, "dir": recovery})).unwrap();
        assert_eq!(r["migrated_from"], Value::Null, "the file outside the read root is not read: {r}");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A deck, an STL, a VTU or a CSV aimed at the model's own file is refused; the model stays.
    #[test]
    fn outputs_never_replace_the_model_file() {
        let d = dir("outputs");
        let mut s = Session::default();
        defined(&mut s);
        s.execute("model.set.create", &json!({"name": "all", "elements": [1]})).unwrap();
        s.execute("model.section.create", &json!({"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        s.execute("model.set.create", &json!({"name": "base", "nodes": [1, 2, 3]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "fix", "type": "fixed", "target": {"set": "base"}})).unwrap();
        s.execute("model.step.create", &json!({"name": "Load", "procedure": {"type": "static"}})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": ["fix"]})).unwrap();
        let path = d.join("bracket.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let saved = std::fs::read(&path).unwrap();
        for (id, p) in [("deck.write", json!({"format": "abaqus", "path": path})), ("mesh.export.stl", json!({"path": path}))] {
            let e = s.execute(id, &p).unwrap_err().to_string();
            assert!(e.contains("FieldCraft model") && e.contains("choose another file name"), "{id}: {e}");
            assert_eq!(std::fs::read(&path).unwrap(), saved, "{id}");
        }
        s.execute("deck.write", &json!({"format": "abaqus", "path": d.join("bracket.inp")})).unwrap();
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn hostile_file_params_and_files_change_nothing() {
        let d = dir("hostile");
        let junk = d.join("junk.fieldcraft");
        std::fs::write(&junk, b"PK\x03\x04 not a model").unwrap();
        let mut s = Session::default();
        defined(&mut s);
        let before = (s.model.clone(), s.journal.clone(), s.revision());
        for (id, p) in [
            ("file.open", json!({"path": junk})),
            ("file.open", json!({"path": d})),
            ("file.open", json!({"path": d.join("missing.fieldcraft")})),
            ("file.open", json!({"path": "\u{0}"})),
            ("file.open", json!({"path": 5})),
            ("file.save", json!({"path": ""})),
            ("file.save", json!({"path": d})),
            ("file.save_as", json!({"path": d.join("no/such/dir/a.fieldcraft")})),
            ("file.save_as", json!({"path": "x".repeat(5000)})),
            ("file.save_as", json!({})),
            ("file.recover", json!({"id": "../../etc/passwd", "dir": d})),
            ("file.recover", json!({"dir": d})),
            ("file.recovery.discard", json!({"dir": d})),
            ("file.recovery.list", json!({"dir": 7})),
        ] {
            assert!(s.execute(id, &p).is_err(), "{id} {p}");
            assert_eq!((s.model.clone(), s.journal.clone(), s.revision()), before, "{id} {p}");
        }
        assert_eq!(std::fs::read_dir(&d).unwrap().count(), 1, "nothing written");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The package's entries, by name, in order.
    fn entries_of(bytes: &[u8]) -> Vec<(String, Vec<u8>)> {
        use std::io::Read;
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
        (0..zip.len())
            .map(|i| {
                let mut f = zip.by_index(i).unwrap();
                let mut b = Vec::new();
                f.read_to_end(&mut b).unwrap();
                (f.name().unwrap().to_string(), b)
            })
            .collect()
    }

    fn package_of(entries: &[(String, Vec<u8>)]) -> Vec<u8> {
        use std::io::Write;
        let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        for (name, b) in entries {
            out.start_file(name, zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored)).unwrap();
            out.write_all(b).unwrap();
        }
        out.finish().unwrap().into_inner()
    }

    /// `bytes` with entry `name` edited by `edit` and the manifest left as it was (the edit is damage).
    fn with_entry_edited(bytes: &[u8], name: &str, edit: impl FnOnce(&mut Vec<u8>)) -> Vec<u8> {
        let mut entries = entries_of(bytes);
        edit(&mut entries.iter_mut().find(|(n, _)| n == name).unwrap().1);
        package_of(&entries)
    }

    /// `bytes` with the packed results' root index edited by `edit`, and the manifest's aggregate following it, so
    /// the edit reaches the results reader (as a file another version wrote would).
    fn with_results_edited(bytes: &[u8], edit: impl FnOnce(&mut Value)) -> Vec<u8> {
        let mut entries = entries_of(bytes);
        let root = entries.iter_mut().find(|(n, _)| n == "results/zarr.json").unwrap();
        let mut value: Value = serde_json::from_slice(&root.1).unwrap();
        edit(&mut value);
        root.1 = serde_json::to_vec(&value).unwrap();
        let packed: Vec<(String, Vec<u8>)> =
            entries.iter().filter_map(|(n, b)| n.strip_prefix("results/").map(|k| (k.to_string(), b.clone()))).collect();
        let digest = fieldcraft_io::store::pack_digest(&packed).unwrap();
        let mut manifest: Value = serde_json::from_slice(&entries[0].1).unwrap();
        manifest["parts"]["results/"] = json!({"bytes": digest.bytes, "sha256": digest.sha256, "entries": digest.entries});
        entries[0].1 = serde_json::to_vec(&manifest).unwrap();
        package_of(&entries)
    }

    /// `bytes` with part `name` edited by `edit` and the manifest's size and hash following it.
    fn with_part_edited(bytes: &[u8], name: &str, edit: impl FnOnce(&mut Vec<u8>)) -> Vec<u8> {
        use std::io::{Read, Write};
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
        let mut parts: Vec<(String, Vec<u8>)> = (0..zip.len())
            .map(|i| {
                let mut f = zip.by_index(i).unwrap();
                let mut b = Vec::new();
                f.read_to_end(&mut b).unwrap();
                (f.name().unwrap().to_string(), b)
            })
            .collect();
        let part = parts.iter_mut().find(|(n, _)| n == name).unwrap();
        edit(&mut part.1);
        let entry = json!({"bytes": part.1.len(), "sha256": fieldcraft_io::sha256_hex(&part.1)});
        let mut manifest: Value = serde_json::from_slice(&parts[0].1).unwrap();
        manifest["parts"][name] = entry;
        parts[0].1 = serde_json::to_vec(&manifest).unwrap();
        let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        for (name, b) in &parts {
            out.start_file(name, zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored)).unwrap();
            out.write_all(b).unwrap();
        }
        out.finish().unwrap().into_inner()
    }

    /// Every bit of a step's result (Debug prints every float exactly).
    fn bits(s: &Session, step: &str) -> String {
        format!("{:?}", s.latest_result(step).map(|(r, _)| r))
    }

    #[test]
    fn axisymmetric_magnet_and_coil_reopen_with_total_force_and_meridional_fields() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.execute("mesh.block", &json!({"body":"Domain","kind":"quad4","corners":[[0,-6,0],[6,-6,0],[6,6,0],[0,6,0]],"divisions":[24,48]})).unwrap();
        let mut regions = [Vec::new(), Vec::new(), Vec::new()];
        for j in 0..48 {
            for i in 0..24 {
                let region = if i < 4 && (20..28).contains(&j) {
                    0
                } else if (4..8).contains(&i) && (32..36).contains(&j) {
                    1
                } else {
                    2
                };
                regions[region].push(1 + j * 24 + i);
            }
        }
        for (name, elements) in ["Magnet", "Coil", "Air"].into_iter().zip(regions) {
            s.execute("model.set.create", &json!({"name":name,"elements":elements})).unwrap();
            let em = if name == "Magnet" { json!({"magnetization":[0,1024]}) } else { json!({}) };
            s.execute("model.material.create", &json!({"name":name,"electromagnetic":em})).unwrap();
            s.execute("model.section.create", &json!({"name":name,"set":name,"material":name,"kind":{"type":"axisymmetric"}})).unwrap();
        }
        let nodes: Vec<_> = s.model.nodes().iter().filter(|(_, n)| n.xyz[0] == 6.0 || n.xyz[1].abs() == 6.0).map(|(l, _)| *l).collect();
        s.execute("model.set.create", &json!({"name":"outer","nodes":nodes})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name":"far","type":"magnetic_potential","target":{"set":"outer"},"value":0})).unwrap();
        s.execute("model.load.create", &json!({"name":"Winding","type":"current_density","set":"Coil","density":1024})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name":"Field","procedure":{"type":"magnetostatic"},"boundary_conditions":["far"],"loads":["Winding"]}),
        )
        .unwrap();
        s.execute("model.check", &json!({})).unwrap();
        let reply = s.execute("solve.magnetostatic", &json!({"threads":1})).unwrap();
        assert_eq!(reply["formulation"], "axisymmetric");
        assert_eq!(reply["units"]["energy"], "J");
        let energy = reply["magnetic_energy"].as_f64().unwrap();
        assert!(energy > 0.0);
        assert_eq!(reply["units"]["force"], "N");
        assert_eq!(reply["bodies"][1]["name"], "Magnet", "{reply}");
        let f = reply["bodies"][1]["axial_force"].as_f64().unwrap();
        assert!(f > 0.0 && reply["bodies"][1].get("torque").is_none());
        assert_eq!(reply["bodies"], s.execute("solve.magnetostatic", &json!({"threads":2})).unwrap()["bodies"]);
        assert_eq!(reply["bodies"], s.execute("solve.run", &json!({})).unwrap()["steps"][0]["summary"]["bodies"]);
        let d = dir("aphi");
        let path = d.join("coil.fc");
        s.execute("file.save_as", &json!({"path":path})).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path":path})).unwrap();
        assert_eq!(bits(&t, "Field"), bits(&s, "Field"));
        for field in ["magnetic_potential", "magnetic_field", "magnetic_field_r", "magnetic_field_z"] {
            let p = json!({"step":"Field","field":field});
            assert_eq!(t.execute("results.contour", &p).unwrap(), s.execute("results.contour", &p).unwrap());
            if field == "magnetic_potential" {
                assert_eq!(t.results_report()["contour"]["label"], "Magnetic potential A_phi");
            }
        }
        assert!(t.execute("results.contour", &json!({"field":"magnetic_field_x"})).is_err());
        t.execute("model.units", &json!({"system":"in-lbf-s-psi"})).unwrap();
        let probe = t.execute("solve.probe", &json!({"step":"Field","nodes":[601]})).unwrap();
        assert_eq!(probe["units"]["axial_force"], "lbf");
        let shown_energy = t.units().express(fieldcraft_model::units::Quantity::Energy, energy).unwrap();
        assert_eq!(probe["magnetic_energy"], shown_energy);
        assert_eq!(probe["units"]["magnetic_energy"], "in·lbf");
        assert_eq!(t.results_report()["units"]["magnetic_energy"], "in·lbf");
        assert_eq!(t.results_report()["units"]["axial_force"], "lbf");
        assert_eq!(probe["magnetic_field_components"], json!(["Br", "Bz", "Bphi"]));
        assert_eq!(probe["nodes"][0]["magnetic_field"][0], 0.0);
        let displayed = t.units().express(fieldcraft_model::units::Quantity::Force, f).unwrap();
        assert_eq!(probe["bodies"][1]["axial_force"], displayed);
        let imperial = t.execute("solve.magnetostatic", &json!({})).unwrap();
        assert_eq!(imperial["units"]["force"], "lbf");
        assert_eq!(imperial["bodies"], probe["bodies"]);
        assert_eq!(imperial["magnetic_energy"], probe["magnetic_energy"]);
        std::fs::remove_dir_all(d).unwrap();
    }

    /// Solved results are kept in the file (#644): a fresh session opens them current and shows
    /// them without solving, bit for bit; an edit marks them stale and undo makes them current
    /// again; a file saved with stale results opens them stale; `results: false` leaves them out.
    #[test]
    fn solved_results_reopen_without_solving() {
        let d = dir("results");
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        let path = d.join("beam.fieldcraft");
        s.execute("file.save_as", &json!({"path": path, "results": false})).unwrap();
        let lean = std::fs::read(&path).unwrap();
        assert!(fieldcraft_io::read(&lean).unwrap().results.is_empty(), "`results: false` keeps none");
        assert!(!s.is_dirty() && s.would_lose_results(), "saved, but the file does not have the results");
        s.execute("solve.static", &json!({})).unwrap();
        assert!(s.is_dirty(), "a solve is unsaved: files keep results");
        let r = s.execute("file.save", &json!({})).unwrap();
        assert!(r["contents"].to_string().contains("the results of 2 steps (Bend, Modes)"), "{r}");
        assert!(!s.is_dirty() && !s.would_lose_results());
        // Saved again without them, the file no longer has the results it had.
        let mut without = s.clone();
        without.execute("file.save", &json!({"path": d.join("lean.fieldcraft"), "results": false})).unwrap();
        assert!(!without.is_dirty() && without.would_lose_results());
        assert!(std::fs::read(&path).unwrap().len() > lean.len());

        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(r["results"], json!([{"step": "Bend", "stale": false}, {"step": "Modes", "stale": false}]), "{r}");
        assert_eq!(r["warnings"], json!([]));
        assert!(!t.is_dirty() && !t.would_lose_results(), "opening is not solving");
        for step in ["Bend", "Modes"] {
            assert_eq!(bits(&t, step), bits(&s, step), "{step}");
        }
        // Shown without solving again.
        let shown = t.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap();
        assert_eq!(shown, s.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap());
        assert_eq!(t.execute("results.modes", &json!({"step": "Modes", "mode": 2})).unwrap()["stale"], false);
        assert!(t.execute("results.reactions", &json!({"step": "Bend"})).is_ok());
        // An edit marks them stale; undo brings them back.
        t.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 2000, "poisson": 0}, "density": 1}))
            .unwrap();
        assert_eq!(t.result_steps().collect::<Vec<_>>(), vec![("Bend", false), ("Modes", false)]);
        t.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(t.result_steps().collect::<Vec<_>>(), vec![("Bend", true), ("Modes", true)]);
        // Saved with the model changed since: they open stale, kept and said so.
        t.execute("edit.redo", &json!({})).unwrap();
        t.execute("file.save", &json!({})).unwrap();
        let mut u = Session::default();
        let r = u.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(r["results"], json!([{"step": "Bend", "stale": true}, {"step": "Modes", "stale": true}]), "{r}");
        assert!(r["warnings"].to_string().contains("results of step `Bend` were solved from another definition"), "{r}");
        assert_eq!(bits(&u, "Bend"), bits(&s, "Bend"), "kept as they were");
        assert_eq!(u.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap()["stale"], true);
        // Editing back to the definition they were solved from makes them current.
        u.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1}))
            .unwrap();
        assert_eq!(u.result_steps().collect::<Vec<_>>(), vec![("Bend", true), ("Modes", true)]);
        // Autosaves omit native solver results.
        assert!(fieldcraft_io::read(&u.recovery_bytes().unwrap()).unwrap().results.is_empty());

        // A step of a kind this version does not read: the model opens without that step's results, saying why.
        let later = with_results_edited(&std::fs::read(&path).unwrap(), |root| {
            root["attributes"]["fieldcraft"]["steps"]["Bend"]["kind"] = json!("fluid.vortex");
        });
        let other = d.join("later.fieldcraft");
        std::fs::write(&other, later).unwrap();
        let mut v = Session::default();
        let r = v.execute("file.open", &json!({"path": other})).unwrap();
        assert_eq!(r["results"], json!([{"step": "Modes", "stale": true}]), "{r}");
        assert!(r["warnings"].to_string().contains("fluid.vortex"), "{r}");
        assert_eq!(v.model, t.model);
        // A damaged results entry is a damaged file: refused, the session unchanged.
        let damaged = with_entry_edited(&std::fs::read(&path).unwrap(), "results/zarr.json", |b| b.push(b' '));
        std::fs::write(&other, damaged).unwrap();
        let before = v.model.clone();
        assert!(v.execute("file.open", &json!({"path": other})).unwrap_err().to_string().contains("results/"));
        assert_eq!(v.model, before);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A fluid step (cell fields, histories, heat) and an explicit step (frames, histories,
    /// energies) reopen bit for bit, and their frames, slices and streamlines show without
    /// solving again.
    #[test]
    fn fluid_and_explicit_results_reopen_bit_for_bit() {
        let d = dir("results-kinds");
        let mut fluid = Session::default();
        crate::cmd::solve::tests::heated_couette(&mut fluid);
        fluid.execute("solve.fluid", &json!({})).unwrap();
        let mut explicit = Session::default();
        crate::cmd::solve::tests::explicit_impact(&mut explicit);
        explicit.execute("solve.explicit", &json!({"step": "Impact"})).unwrap();
        for (s, step, name) in [(&mut fluid, "Shear", "couette"), (&mut explicit, "Impact", "impact")] {
            let path = d.join(format!("{name}.fieldcraft"));
            s.execute("file.save_as", &json!({"path": path})).unwrap();
            // Shown in the same units (the explicit model is in SI).
            let mut t = Session { default_units: s.default_units.clone(), ..Session::default() };
            let r = t.execute("file.open", &json!({"path": path})).unwrap();
            assert_eq!(r["results"], json!([{"step": step, "stale": false}]), "{r}");
            assert_eq!(bits(&t, step), bits(s, step), "{step}");
            let frame = json!({"step": step, "frame": 1});
            assert_eq!(t.execute("results.frame", &frame).unwrap(), s.execute("results.frame", &frame).unwrap());
        }
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": d.join("couette.fieldcraft")})).unwrap();
        for (id, p) in [
            ("results.frame", json!({"step": "Shear", "frame": 1})),
            ("results.slice", json!({"step": "Shear", "field": "temperature", "axis": "z"})),
            ("results.streamlines", json!({"step": "Shear", "count": 4})),
            ("solve.probe", json!({"step": "Shear", "points": [[0.06, 0.5, 0.06]]})),
        ] {
            assert_eq!(t.execute(id, &p).unwrap(), fluid.execute(id, &p).unwrap(), "{id}");
        }
        let _ = std::fs::remove_dir_all(&d);
    }

    /// Port metadata survives save/open and a material edit cannot change a saved run's mass
    /// flow. All result kinds are exercised by results_of_this_encoding_read_back.
    #[test]
    fn port_transport_reopens_with_its_solve_time_properties_and_display_units() {
        let d = dir("port-transport");
        let path = d.join("ports.fieldcraft");
        let mut s = Session::default();
        crate::cmd::solve::tests::heated_couette(&mut s);
        let mut flow = crate::flow::tests::channel();
        flow.step = "Shear".into();
        flow.open_faces[0] = true;
        flow.open_faces[1] = true;
        flow.port_properties = Some(fieldcraft_lbm::PortProperties { density: 2.0, specific_heat: Some(5.0) });
        flow.temperature_reference = 273.15;
        for frame in &mut flow.frames {
            frame.temperature = vec![25.0; frame.velocity.len()];
        }
        // The solver's regular serialization keeps the properties too, without an IO envelope.
        let encoded = serde_json::to_value(&flow).unwrap();
        assert_eq!(encoded["port_properties"], json!({"density": 2.0, "specific_heat": 5.0}));
        let decoded: fieldcraft_lbm::FluidResult = serde_json::from_value(encoded).unwrap();
        assert_eq!(decoded, flow);
        s.store_result(crate::StepResult::Fluid(Box::new(flow)));
        let params = json!({"step": "Shear", "frame": 1});
        let before = s.execute("results.frame", &params).unwrap()["ports"].clone();
        assert_eq!(before["units"]["temperature"], "°C");
        assert_eq!(before["faces"][1]["outflow"]["temperature"], 25.0);
        assert!(before["faces"][1]["outflow"]["mass_flow"].as_f64().unwrap() > 0.0);
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(reopened.execute("results.frame", &params).unwrap()["ports"], before);
        assert_eq!(bits(&reopened, "Shear"), bits(&s, "Shear"));
        reopened
            .execute(
                "model.material.edit",
                &json!({"name": "Oil", "density": 100.0,
            "fluid": {"type": "newtonian", "viscosity": 0.1}, "thermal": {"conductivity": 0.1, "specific_heat": 1.0}}),
            )
            .unwrap();
        let stale = reopened.execute("results.frame", &params).unwrap();
        assert_eq!(stale["stale"], true);
        assert_eq!(stale["ports"], before);
        reopened.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let si = reopened.execute("results.frame", &params).unwrap();
        assert_eq!(si["ports"]["units"]["temperature"], "K");
        assert_eq!(si["ports"]["faces"][1]["outflow"]["temperature"], 298.15);
        let early = reopened.execute("results.frame", &json!({"step": "Shear", "frame": 0})).unwrap();
        assert_ne!(early["ports"], si["ports"]);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A buckling step's result is a buckling result (#174): the solve's reply keeps its shape, its
    /// modes plot as load factors, and it reopens from a file bit for bit, as a buckling result.
    #[test]
    fn buckling_results_reopen_as_buckling_results() {
        use crate::results::Kind;
        let d = dir("buckling");
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.create", "params": {"name": "compress", "type": "force", "target": {"set": "tip"}, "vector": [-1, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": {"type": "buckle", "modes": 2}, "boundary_conditions": ["clamp"], "loads": ["compress"]}},
        ])).unwrap();
        let reply = s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
        let mut keys: Vec<&str> = reply.as_object().unwrap().keys().map(String::as_str).collect();
        keys.sort_unstable();
        assert_eq!(keys, ["buckling", "dofs", "equations", "lanczos_vectors", "modes", "step", "warnings"], "{reply}");
        let first = &reply["modes"][0];
        assert_eq!(first["mode"], 1);
        assert!(first["load_factor"].as_f64().is_some_and(|l| l > 0.0), "{reply}");
        assert_eq!(first.as_object().map(|m| m.len()), Some(2), "{reply}");
        assert!(reply["buckling"]["negative"].is_array(), "{reply}");
        assert!(matches!(s.latest_result("Buckle").map(|(r, _)| r.kind()), Some(Kind::Buckling(_))));
        let modes = s.execute("results.modes", &json!({"step": "Buckle", "mode": 1})).unwrap();
        let xy = s.execute("results.xy", &json!({"step": "Buckle", "y": "load_factor"})).unwrap();
        assert_eq!(xy["y"]["values"][0], first["load_factor"], "{xy}");
        assert!(s.execute("results.xy", &json!({"step": "Buckle", "y": "frequency"})).is_err());
        let probe = s.execute("solve.probe", &json!({"step": "Buckle", "nodes": [6], "mode": 1})).unwrap();

        let path = d.join("column.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(r["results"], json!([{"step": "Buckle", "stale": false}]), "{r}");
        assert!(matches!(t.latest_result("Buckle").map(|(r, _)| r.kind()), Some(Kind::Buckling(_))));
        assert_eq!(bits(&t, "Buckle"), bits(&s, "Buckle"));
        assert_eq!(t.execute("results.modes", &json!({"step": "Buckle", "mode": 1})).unwrap(), modes);
        assert_eq!(t.execute("results.xy", &json!({"step": "Buckle", "y": "load_factor"})).unwrap(), xy);
        assert_eq!(t.execute("solve.probe", &json!({"step": "Buckle", "nodes": [6], "mode": 1})).unwrap(), probe);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The cantilever with a harmonic step `Shake` (#881): its tip load swept over 0.8 to 1.2 times
    /// the first natural frequency `f1` in 5 frequencies (the middle one is `f1`), with 2 %
    /// structural damping.
    pub(crate) fn shaken_cantilever(s: &mut Session) -> f64 {
        crate::cmd::solve::tests::cantilever(s);
        let modes = s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let f1 = modes["modes"][0]["frequency"].as_f64().unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Shake", "procedure": {"type": "harmonic", "start_hz": 0.8 * f1, "stop_hz": 1.2 * f1, "points": 5,
                "damping": {"structural": 0.02}}, "boundary_conditions": ["clamp"], "loads": ["push"]}),
        )
        .unwrap();
        f1
    }

    /// A harmonic step (#881) solves with solve.run, plots its tip's frequency response (peaking
    /// at the natural frequency, a quarter cycle behind the load there), and reopens from a file
    /// bit for bit, frames, plot and probe alike.
    #[test]
    fn harmonic_results_plot_against_frequency_and_reopen() {
        use crate::results::Kind;
        let d = dir("harmonic");
        let mut s = Session::default();
        let f1 = shaken_cantilever(&mut s);
        let run = s.execute("solve.run", &json!({})).unwrap();
        let procedures: Vec<(&str, &str)> =
            run["steps"].as_array().unwrap().iter().map(|x| (x["step"].as_str().unwrap(), x["procedure"].as_str().unwrap())).collect();
        assert_eq!(procedures, [("Bend", "static"), ("Modes", "frequency"), ("Shake", "harmonic")], "{run}");
        assert_eq!(run["steps"][2]["summary"]["frequencies"].as_array().map(Vec::len), Some(5), "{run}");
        let solved = s.execute("solve.harmonic", &json!({"step": "Shake"})).unwrap();
        let frequencies: Vec<f64> = solved["frequencies"].as_array().unwrap().iter().map(|f| f.as_f64().unwrap()).collect();
        assert_eq!(frequencies.len(), 5, "{solved}");
        assert!((frequencies[2] / f1 - 1.0).abs() < 1e-12 && (frequencies[4] / (1.2 * f1) - 1.0).abs() < 1e-12, "{solved}");
        assert!((solved["peak"]["frequency"].as_f64().unwrap() / f1 - 1.0).abs() < 1e-12, "the peak is at f1: {solved}");
        assert!(matches!(s.latest_result("Shake").map(|(r, _)| r.kind()), Some(Kind::Harmonic(_))));

        // The tip's amplitude against frequency: one point per frequency, peaking at f1.
        let xy_params = json!({"step": "Shake", "y": {"field": "amplitude", "node": 11}});
        let xy = s.execute("results.xy", &xy_params).unwrap();
        assert_eq!(xy["x"]["axis"], "frequency", "{xy}");
        let x: Vec<f64> = xy["x"]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let y: Vec<f64> = xy["y"]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert_eq!(x, frequencies, "{xy}");
        let peak = (0..y.len()).max_by(|&a, &b| y[a].total_cmp(&y[b]));
        assert_eq!(peak, Some(2), "{xy}");
        assert!(y[2] > 5.0 * y[0] && y[2] > 5.0 * y[4], "a resonance, not a slope: {xy}");

        // At f1 the bending mode lags the load by a quarter cycle: the load pushes along −z, so the
        // tip's z motion leads −z by −π/2, a phase of +π/2 (the other modes add a little in phase).
        let probe = s.execute("solve.probe", &json!({"step": "Shake", "nodes": [11], "frame": 2})).unwrap();
        let node = &probe["nodes"][0];
        let phase_z = node["phase"][2].as_f64().unwrap();
        assert!((phase_z - std::f64::consts::FRAC_PI_2).abs() < 0.05, "{probe}");
        let amplitude: f64 = node["amplitude"].as_array().unwrap().iter().map(|a| a.as_f64().unwrap().powi(2)).sum::<f64>().sqrt();
        assert!((amplitude / y[2] - 1.0).abs() < 1e-12, "the plot's amplitude is the probe's: {probe}");
        assert!((probe["frequency"].as_f64().unwrap() / f1 - 1.0).abs() < 1e-12, "{probe}");
        let frame = s.execute("results.frame", &json!({"step": "Shake", "frame": 2})).unwrap();
        assert!(s.execute("results.frame", &json!({"step": "Shake", "time": 0.5})).is_err(), "a harmonic frame is picked by `frame`");
        assert!(s.execute("results.frame", &json!({"step": "Shake", "frame": 5})).is_err());

        let path = d.join("shaken.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(r["warnings"], json!([]), "{r}");
        assert!(r["results"].as_array().unwrap().contains(&json!({"step": "Shake", "stale": false})), "{r}");
        assert!(matches!(t.latest_result("Shake").map(|(r, _)| r.kind()), Some(Kind::Harmonic(_))));
        assert_eq!(bits(&t, "Shake"), bits(&s, "Shake"));
        assert_eq!(t.execute("results.xy", &xy_params).unwrap(), xy);
        assert_eq!(t.execute("solve.probe", &json!({"step": "Shake", "nodes": [11], "frame": 2})).unwrap(), probe);
        assert_eq!(t.execute("results.frame", &json!({"step": "Shake", "frame": 2})).unwrap(), frame);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The results fixtures: files whose results.bin this version's encoding wrote, one per kind
    /// of result (crates/engine/tests/results/).
    fn results_fixtures() -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/results").join(String::from_utf8_lossy(fieldcraft_io::results::legacy::MAGIC).as_ref())
    }

    /// Files the previous encoding (MCRSLT15) wrote open with their results and no note: this encoding only adds a kind,
    /// and explicit steps default their new rotational/beam fields to empty.
    #[test]
    fn results_of_the_previous_encoding_open() {
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/results/MCRSLT15");
        for (name, steps) in [
            ("cantilever", &["Bend", "Modes"][..]),
            ("couette", &["Shear"]),
            ("impact", &["Impact"]),
            ("blocks", &["Squeeze"]),
            ("harmonic", &["Modes", "Shake"]),
            ("magnetostatic", &["Motor"]),
            ("finite-volume", &["Flow"]),
        ] {
            let bytes = std::fs::read(d.join(format!("{name}.fieldcraft"))).unwrap();
            let file = fieldcraft_io::read(&bytes).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert!(file.results_note.is_none(), "{name}: {:?}", file.results_note);
            let read: Vec<&str> = file.results.iter().map(|r| r.result.step()).collect();
            assert_eq!(read, steps, "{name}");
            for stored in &file.results {
                if let fieldcraft_io::results::Solved::Explicit(r) = &stored.result {
                    assert!(
                        r.frames.iter().all(|f| f.rotation.is_empty() && f.angular_velocity.is_empty() && f.beams.is_empty() && f.shells.is_empty())
                    );
                    assert!(r.history.constraint_moment.is_empty() && r.history.rotation.is_empty() && r.history.angular_velocity.is_empty());
                }
            }
        }
    }

    /// Results this encoding wrote are read by it: a change to the solvers' result types that
    /// would misread them fails here, and is a new results encoding (a new magic, new fixtures).
    #[test]
    fn results_of_this_encoding_read_back() {
        let d = results_fixtures();
        for (name, steps) in [
            ("cantilever", &["Bend", "Modes"][..]),
            ("couette", &["Shear"]),
            ("impact", &["Impact"]),
            ("blocks", &["Squeeze"]),
            ("harmonic", &["Modes", "Shake"]),
            ("magnetostatic", &["Motor"]),
            ("finite-volume", &["Flow"]),
            ("driven", &["Sweep"]),
        ] {
            let bytes = std::fs::read(d.join(format!("{name}.fieldcraft"))).unwrap();
            let file = fieldcraft_io::read(&bytes).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert!(file.results_note.is_none(), "{name}: {:?}", file.results_note);
            let read: Vec<&str> = file.results.iter().map(|r| r.result.step()).collect();
            assert_eq!(read, steps, "{name}");
            for stored in &file.results {
                if let fieldcraft_io::results::Solved::Implicit(fieldcraft_solver::StepResult::Static(r)) = &stored.result
                    && let Some(h) = &r.nonlinear
                {
                    let fields = h.frames.iter().all(|f| f.has_stress() && f.contacts.len() == r.contacts.len());
                    assert!(fields && !r.contacts.is_empty(), "{name}: every frame keeps its stress and contact state");
                }
            }
            let mut s = Session::default();
            s.execute("file.open", &json!({"path": d.join(format!("{name}.fieldcraft"))})).unwrap();
            assert_eq!(s.result_steps().count(), steps.len(), "{name}");
        }
    }

    /// A finite-volume result is saved with its model (kind 8) and opens as the step's current result.
    #[test]
    fn a_finite_volume_result_survives_save_and_open() {
        use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, Reference, StopReason};
        let mut s = crate::fv::case::tests::channel([2, 2, 2]);
        let result = FvResult {
            step: "Flow".into(),
            cells: vec![0, 1, 2],
            nodes: vec![1, 2, 3],
            frames: vec![FvFrame { time: 0.0, velocity: vec![[1.0, 0.0, 0.0]; 3], pressure: vec![0.0, 0.5, -0.5], vorticity: vec![0.0; 3] }],
            history: FvHistory {
                times: vec![0.0],
                groups: vec![ForceGroup { name: "Wall".into(), about: [0.0; 3], forces: vec![[1.0, 0.0, 0.0]], moments: vec![[0.0; 3]] }],
                probes: vec![],
            },
            reference: Some(Reference { density: 1.2, speed: 1.0, length: 1.0, depth: 1.0, drag: [1.0, 0.0, 0.0], lift: [0.0, 0.0, 1.0] }),
            stats: FvStats { cells: 3, steps: 1, dt: 1e-3, sound_speed: 340.0, mach: 0.003, line_bound: 1.0, sweeps: 1, backend: "cpu".into() },
            monitors: vec![],
            warnings: vec![],
            stop: StopReason::Completed {},
            normal: None,
            wall_cells: Vec::new(),
        };
        s.store_result(crate::StepResult::FluidFv(Box::new(result.clone())));
        let d = dir("fv-result");
        s.execute("file.save_as", &json!({"path": d.join("flow.fieldcraft")})).unwrap();
        let mut opened = Session::default();
        opened.execute("file.open", &json!({"path": d.join("flow.fieldcraft")})).unwrap();
        let Some((r, current)) = opened.latest_result("Flow") else { panic!("the finite-volume result opens") };
        assert!(current, "the result is the one solved for this model");
        assert_eq!(r.as_ref(), &crate::StepResult::FluidFv(Box::new(result)));
    }

    /// A driven result is saved with its model (kind `driven`), far field and all, and opens as the
    /// step's current result; one whose S-matrix does not fit its ports is refused by its kind's check.
    #[test]
    fn a_driven_result_survives_save_and_open() {
        use fieldcraft_io::results::SolvedRef;
        use fieldcraft_io::rstore::kinds::check_solved;
        let mut s = Session::default();
        crate::cmd::solve::tests::copper_guide(&mut s);
        s.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        let Some(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(solved))) =
            s.latest_result("Sweep").map(|(r, _)| r.as_ref().clone())
        else {
            panic!("solve.driven keeps its result")
        };
        // A far field beside the S-matrix, as a step its sources drive would hold.
        let mut result = solved.clone();
        result.points[0].far_field = Some(fieldcraft_solver::FarFieldPoint {
            power: 1e-3,
            pattern: vec![fieldcraft_solver::PatternPoint {
                theta: std::f64::consts::FRAC_PI_2,
                phi: 0.0,
                e_theta: [1.0, -0.5],
                e_phi: [0.0, 0.0],
                directivity: Some(1.5),
                cross_section: None,
            }],
        });
        s.store_result(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(result.clone())));
        let d = dir("driven-result");
        s.execute("file.save_as", &json!({"path": d.join("guide.fieldcraft")})).unwrap();
        let mut opened = Session::default();
        opened.execute("file.open", &json!({"path": d.join("guide.fieldcraft")})).unwrap();
        let Some((r, current)) = opened.latest_result("Sweep") else { panic!("the driven result opens") };
        assert!(current, "the result is the one solved for this model");
        assert_eq!(r.as_ref(), &crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(result.clone())));

        let refused = |f: &dyn Fn(&mut fieldcraft_solver::DrivenResult)| {
            let mut bad = result.clone();
            f(&mut bad);
            check_solved(SolvedRef::Implicit(&fieldcraft_solver::StepResult::Driven(bad))).is_err()
        };
        assert!(check_solved(SolvedRef::Implicit(&fieldcraft_solver::StepResult::Driven(result.clone()))).is_ok());
        assert!(
            refused(&|r| {
                r.points[0].s.pop();
            }),
            "an S-matrix a row short"
        );
        assert!(refused(&|r| r.points[0].s[0].push([0.0; 2])), "an S-matrix row too long");
        assert!(refused(&|r| r.points[0].beta.clear()), "no β");
        assert!(refused(&|r| r.points[0].frequency = f64::NAN), "a frequency that is not a number");
        assert!(refused(&|r| r.points[0].frequency = -1.0), "a negative frequency");
        assert!(refused(&|r| r.ports.swap(0, 1)), "ports out of order");
        assert!(refused(&|r| r.ports[0].width = f64::NAN), "a port width that is not a number");
        assert!(refused(&|r| r.ports[1].next_cutoff = Some(f64::INFINITY)), "an infinite next cutoff");
        assert!(refused(&|r| r.points[0].s[0][0] = [f64::NAN, 0.0]), "an S-parameter that is not a number");
        assert!(refused(&|r| r.points[0].beta[0] = Some([1.0, f64::INFINITY])), "an infinite β");
        let direction = |f: fn(&mut fieldcraft_solver::PatternPoint)| {
            move |r: &mut fieldcraft_solver::DrivenResult| {
                if let Some(p) = r.points[0].far_field.as_mut() {
                    f(&mut p.pattern[0]);
                }
            }
        };
        assert!(refused(&direction(|p| p.theta = f64::NAN)), "a far-field θ that is not a number");
        assert!(refused(&direction(|p| p.phi = f64::INFINITY)), "an infinite far-field φ");
        assert!(refused(&direction(|p| p.e_theta = [0.0, f64::NAN])), "a far-field E_θ that is not a number");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// Backwards-compatible loading of `MCRSLT14` and `MCRSLT15` fixtures: every step keeps its
    /// results and explicit steps default their new rotational/beam fields to empty.
    #[test]
    fn mcrslt14_fixtures_read_back_with_defaults() {
        for (dir_name, fixtures) in [
            (
                "MCRSLT14",
                &[
                    ("cantilever", &["Bend", "Modes"][..]),
                    ("couette", &["Shear"]),
                    ("impact", &["Impact"]),
                    ("blocks", &["Squeeze"]),
                    ("harmonic", &["Modes", "Shake"]),
                    ("magnetostatic", &["Motor"]),
                ][..],
            ),
            (
                "MCRSLT15",
                &[
                    ("cantilever", &["Bend", "Modes"][..]),
                    ("couette", &["Shear"]),
                    ("impact", &["Impact"]),
                    ("blocks", &["Squeeze"]),
                    ("harmonic", &["Modes", "Shake"]),
                    ("magnetostatic", &["Motor"]),
                    ("finite-volume", &["Flow"]),
                ][..],
            ),
        ] {
            let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/results").join(dir_name);
            for &(name, steps) in fixtures {
                let bytes = std::fs::read(d.join(format!("{name}.fieldcraft"))).unwrap();
                let file = fieldcraft_io::read(&bytes).unwrap_or_else(|e| panic!("{dir_name}/{name}: {e}"));
                assert!(file.results_note.is_none(), "{dir_name}/{name}: {:?}", file.results_note);
                let read: Vec<&str> = file.results.iter().map(|r| r.result.step()).collect();
                assert_eq!(read, steps, "{dir_name}/{name}");
                for stored in &file.results {
                    if let fieldcraft_io::results::Solved::Explicit(r) = &stored.result {
                        assert!(
                            r.frames
                                .iter()
                                .all(|f| f.rotation.is_empty() && f.angular_velocity.is_empty() && f.beams.is_empty() && f.shells.is_empty())
                        );
                        assert!(r.history.constraint_moment.is_empty() && r.history.rotation.is_empty() && r.history.angular_velocity.is_empty());
                    }
                }
            }
        }
    }

    /// An explicit beam step's rotations, angular velocities, beam section end forces, and
    /// reaction-moment / rotation histories survive `file.save_as` + `file.open` intact.
    #[test]
    fn explicit_beam_results_save_and_load_round_trip() {
        let d = dir("explicit_beam_rt");
        let path = d.join("beam.fc");
        let mut s = Session::default();
        let script = json!([
            {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0.0, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [0.25, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [0.5, 0.0, 0.0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "model.material.create", "params": {
                "name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}, "density": 7850.0
            }},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [3]}},
            {"command": "model.section.create", "params": {
                "name": "Bar", "set": "beam", "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 0.02, "height": 0.04}, "orientation": [0, 1, 0]}
            }},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "mz", "type": "moment", "target": {"set": "tip"}, "vector": [0.0, 0.0, 15.0]}},
            {"command": "model.step.create", "params": {
                "name": "Flex",
                "procedure": {
                    "type": "explicit_dynamic",
                    "end_time": 6.0e-4,
                    "output_interval": 3.0e-4,
                    "history_interval": 2.0e-4,
                    "history_nodes": "tip"
                },
                "boundary_conditions": ["clamp"],
                "loads": ["mz"]
            }}
        ]);
        s.run_script(&script).unwrap();
        s.execute("solve.explicit", &json!({"step": "Flex"})).unwrap();
        let probe_before = s.execute("solve.probe", &json!({"step": "Flex", "nodes": [3], "elements": [1]})).unwrap();
        let hist_before = s.execute("solve.history", &json!({"step": "Flex", "every": 1})).unwrap();
        assert!(probe_before["nodes"][0]["rotation"][2].as_f64().unwrap().abs() > 0.0, "{probe_before}");
        assert!(probe_before["nodes"][0]["angular_velocity"][2].as_f64().unwrap().abs() > 0.0, "{probe_before}");
        assert!(probe_before["elements"][0]["beam"]["ends"].as_array().is_some(), "{probe_before}");
        assert!(!hist_before["constraint_moment"].as_array().unwrap().is_empty(), "{hist_before}");
        assert!(!hist_before["nodes"][0]["rotation"].as_array().unwrap().is_empty(), "{hist_before}");
        assert!(!hist_before["nodes"][0]["angular_velocity"].as_array().unwrap().is_empty(), "{hist_before}");

        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session::default();
        let open = t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(open["warnings"], json!([]), "{open}");
        let probe_after = t.execute("solve.probe", &json!({"step": "Flex", "nodes": [3], "elements": [1]})).unwrap();
        let hist_after = t.execute("solve.history", &json!({"step": "Flex", "every": 1})).unwrap();
        assert_eq!(probe_after, probe_before);
        assert_eq!(hist_after, hist_before);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A fluid frame's density is checked where a file is read: one value per cell, and positive
    /// in every fluid cell (a solid cell's density is not read).
    #[test]
    fn a_saved_fluid_density_is_checked_on_read() {
        use fieldcraft_io::results::SolvedRef;
        use fieldcraft_io::rstore::kinds::check_solved;
        let mut flow = crate::flow::tests::channel();
        let n = flow.grid.len();
        let fluid_cell = flow.solid.iter().position(|s| !s).unwrap();
        let mut density = vec![1.0f32; n];
        density[flow.solid.iter().position(|s| *s).unwrap()] = 0.0;
        flow.frames.last_mut().unwrap().density = density.clone();
        assert!(check_solved(SolvedRef::Fluid(&flow)).is_ok());
        flow.frames.last_mut().unwrap().density = density[1..].to_vec();
        assert!(check_solved(SolvedRef::Fluid(&flow)).is_err(), "one value short");
        density[fluid_cell] = 0.0;
        flow.frames.last_mut().unwrap().density = density;
        assert!(check_solved(SolvedRef::Fluid(&flow)).is_err(), "zero in a fluid cell");
    }

    /// What reading refuses is not written: a density that is infinite (a temperature near zero read
    /// back from a case) makes the save refuse, so no file is saved that will not open.
    #[test]
    fn a_fluid_density_that_would_not_open_is_not_saved() {
        use fieldcraft_io::results::SolvedRef;
        use fieldcraft_io::rstore::kinds::check_solved;
        let mut flow = crate::flow::tests::channel();
        let fluid_cell = flow.solid.iter().position(|s| !s).unwrap();
        let mut density = vec![1.0f32; flow.grid.len()];
        density[fluid_cell] = f32::INFINITY;
        flow.frames.last_mut().unwrap().density = density;
        assert!(check_solved(SolvedRef::Fluid(&flow)).is_err());
        let path = dir("fluid-density").join("flow.fieldcraft");
        let mut s = Session::default();
        s.store_result(crate::StepResult::Fluid(Box::new(flow.clone())));
        let refused = s.execute("file.save_as", &json!({"path": path})).unwrap_err();
        assert!(refused.to_string().contains("density"), "{refused}");
        flow.frames.last_mut().unwrap().density[fluid_cell] = 1.0;
        s.store_result(crate::StepResult::Fluid(Box::new(flow)));
        s.execute("file.save_as", &json!({"path": path})).unwrap();
    }

    /// Older result encodings keep their model definitions and request a new solve.
    #[test]
    fn older_result_encodings_open_without_their_results() {
        let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/results");
        for encoding in [
            "MCRSLT01", "MCRSLT02", "MCRSLT03", "MCRSLT04", "MCRSLT05", "MCRSLT06", "MCRSLT07", "MCRSLT08", "MCRSLT09", "MCRSLT10", "MCRSLT11",
            "MCRSLT12", "MCRSLT13",
        ] {
            for (name, step) in [("cantilever", "Bend"), ("couette", "Shear"), ("impact", "Impact")] {
                let bytes = std::fs::read(fixtures.join(encoding).join(format!("{name}.fieldcraft"))).unwrap();
                let file = fieldcraft_io::read(&bytes).unwrap();
                assert!(file.model.step(step).is_some(), "{encoding}/{name}: model definition retained");
                assert!(file.results.is_empty(), "{encoding}/{name}: older results discarded");
                assert!(file.results_note.as_deref().is_some_and(|note| note.contains(encoding)), "{encoding}/{name}: warning names the encoding");
            }
        }
    }

    /// #647: a model saved with its geometry embedded opens on a machine with nothing else, with
    /// its design, and stays packed; references stay the default, and an embedded copy is used
    /// only where the file a reference names is missing.
    #[test]
    fn a_packed_model_opens_with_its_geometry_and_nothing_else() {
        let d = dir("packed");
        let design = d.join("plate.solidcraft");
        std::fs::write(&design, plate_design(&Plate::default()).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design})).unwrap();
        defined(&mut s);
        let referring = d.join("refer.fieldcraft");
        let r = s.execute("file.save_as", &json!({"path": referring})).unwrap();
        assert!(r["contents"].to_string().contains("references to its geometry files, not the files"), "{r}");
        assert!(fieldcraft_io::read(&std::fs::read(&referring).unwrap()).unwrap().embedded.is_empty(), "references by default");
        let packed = d.join("packed.fieldcraft");
        let r = s.execute("file.save_as", &json!({"path": packed, "geometry": "embed"})).unwrap();
        assert!(r["contents"].to_string().contains("a copy of its geometry files (plate.solidcraft): whoever gets the file gets the design"), "{r}");
        let file = fieldcraft_io::read(&std::fs::read(&packed).unwrap()).unwrap();
        assert_eq!(file.geometry.design.as_ref().and_then(|g| g.embedded()), Some("geometry/plate.solidcraft"));

        // With the design next to it, the design file is opened, not the copy.
        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": packed})).unwrap();
        assert_eq!(r["warnings"], json!([]), "{r}");
        assert!(t.pack_geometry && t.design.is_some());

        // Alone in another folder: the copy, said so.
        let elsewhere = d.join("elsewhere");
        std::fs::create_dir_all(&elsewhere).unwrap();
        let alone = elsewhere.join("packed.fieldcraft");
        std::fs::copy(&packed, &alone).unwrap();
        std::fs::remove_file(&design).unwrap();
        let mut u = Session::default();
        let r = u.execute("file.open", &json!({"path": alone})).unwrap();
        assert!(r["warnings"][0].as_str().unwrap().contains("the copy embedded in the model was opened instead"), "{r}");
        assert_eq!(u.design.as_ref().map(|d| d.bodies.len()), s.design.as_ref().map(|d| d.bodies.len()));
        assert_eq!(u.model, s.model);
        // Saved again it stays packed, from the copy (the design file is gone).
        u.execute("file.save", &json!({})).unwrap();
        let again = fieldcraft_io::read(&std::fs::read(&alone).unwrap()).unwrap();
        assert_eq!(again.embedded, file.embedded);
        // Saved referring, the copy goes; without the design file it then opens without it.
        u.execute("file.save", &json!({"geometry": "refer"})).unwrap();
        let mut v = Session::default();
        let r = v.execute("file.open", &json!({"path": alone})).unwrap();
        assert!(v.design.is_none() && r["warnings"][0].as_str().unwrap().contains("the model opens without it"), "{r}");
        // Nothing to embed from: the design is gone and the session has no copy.
        let e = v.execute("file.save", &json!({"geometry": "embed"})).unwrap_err().to_string();
        assert!(e.contains("cannot embed"), "{e}");
        assert!(v.execute("file.save", &json!({"geometry": "zip"})).is_err());
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The models FieldCraft 0.8.0 and 0.8.1 wrote (format 3, crates/io/tests/formats/v3) open
    /// through the migration chain with their design, imported surface and results. Saving
    /// writes the current format and keeps the original format 3 file.
    #[test]
    fn format_3_models_open_migrated() {
        let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../io/tests/formats/v3");
        for release in ["0.8.0", "0.8.1"] {
            let dir = std::env::temp_dir().join(format!("fieldcraft-format3-{release}-{}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            for name in ["design-mesh-results.fieldcraft", "hollow-box.solidcraft", "probe.3mf"] {
                std::fs::copy(fixtures.join(release).join(name), dir.join(name)).unwrap();
            }
            let path = dir.join("design-mesh-results.fieldcraft");
            let original = std::fs::read(&path).unwrap();
            let mut s = Session::default();
            let r = s.execute("file.open", &json!({"path": path.to_str().unwrap()})).unwrap();
            assert_eq!(r["migrated_from"], 3, "{release}: {r}");
            // 0.8.x saved its results in the MCRSLT05 encoding; since MCRSLT06 they open as every
            // older encoding does: the model kept, the results dropped (solve again), and a warning
            // naming the encoding.
            let warnings = r["warnings"].as_array().cloned().unwrap_or_default();
            assert!(warnings.len() == 1 && warnings[0].as_str().is_some_and(|w| w.contains("MCRSLT05")), "{release}: {r}");
            assert!(s.design.as_ref().is_some_and(|d| d.body("Case").is_some()), "{release}");
            assert_eq!(s.surfaces.iter().map(|t| t.name.as_str()).collect::<Vec<_>>(), ["Probe"], "{release}");
            assert!(!s.model.elements().is_empty(), "{release}");
            assert!(s.result_steps().next().is_none(), "{release}: the MCRSLT05 results are dropped");
            assert_eq!(std::fs::read(&path).unwrap(), original, "{release}: opening writes nothing");
            s.execute("file.save", &json!({})).unwrap();
            assert_eq!(fieldcraft_io::fs::format_of_file(&path), Some(fieldcraft_io::FORMAT_VERSION), "{release}");
            assert_eq!(std::fs::read(dir.join("design-mesh-results.v3.fieldcraft")).unwrap(), original, "{release}: the format 3 file is kept");
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}
