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
    /// Distinct physical materials referenced by the opened design, converted to SI.
    pub(crate) materials: std::sync::Arc<Vec<DesignMaterial>>,
    /// Map from opened body name to index in [`Design::materials`].
    pub(crate) body_materials: std::sync::Arc<std::collections::HashMap<String, usize>>,
}

/// Physical material assigned to one or more bodies of an opened design, converted to SI.
///
/// Mass density (`kg/m³`) is read from SolidCraft's built-in library, a design `UserMaterial`, or
/// a CAD exchange `PhysicalMaterial`. Mechanical, thermal and strength properties come from any
/// `ValidatedCard` attached to a `UserMaterial`; missing elastic constants stay `None` and are
/// never guessed.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignMaterial {
    /// Original material name as stated in the design or CAD file.
    pub name: String,
    /// Mass density in SI (`kg/m³`), or `None` when unknown or invalid in the design.
    pub density_si: Option<f64>,
    /// Engineering material properties in SI (`None` when not even a valid density is present).
    pub material: Option<fieldcraft_model::Material>,
    /// Whether properties came from a CAD engineering card (`ValidatedCard`).
    pub has_card: bool,
    /// What the user has to know of [`DesignMaterial::material`]: a value the design does not
    /// state and where it was taken from, or data of the design it does not carry.
    pub notes: Vec<String>,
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

    /// Distinct physical materials extracted from the opened design (in SI).
    pub fn materials(&self) -> &[DesignMaterial] {
        &self.materials
    }

    /// Physical material assigned to `body` in the opened design (partition cells inherit their
    /// source body's material).
    pub fn body_material(&self, body: &str) -> Option<&DesignMaterial> {
        let idx = self.body_materials.get(body).or_else(|| self.source_of(body).and_then(|src| self.body_materials.get(src)))?;
        self.materials.get(*idx)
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
            let warnings = d.instance_warnings.clone();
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
    let (materials, body_materials) = extract_exchange_materials(&design.bodies, &imported.import, &skip)?;
    design.materials = std::sync::Arc::new(materials);
    design.body_materials = std::sync::Arc::new(body_materials);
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
    let (materials, mut body_mat_slots) = match naming {
        BodyNames::Design => extract_solidcraft_materials(doc, &state, bodies.len())?,
        BodyNames::Exchange => (Vec::new(), Vec::new()),
    };
    // The errors name the bodies as SolidCraft does; they follow the pieces' new names.
    let renamed = match naming {
        BodyNames::Design => number_split_bodies(&mut bodies, &mut body_mat_slots),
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
    let body_materials: std::collections::HashMap<String, usize> =
        bodies.iter().zip(body_mat_slots).filter_map(|(b, slot)| slot.map(|i| (b.name.clone(), i))).collect();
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
        history: Some(std::sync::Arc::new(history)),
        defeat: None,
        mids: Vec::new(),
        built: Default::default(),
        materials: std::sync::Arc::new(materials),
        body_materials: std::sync::Arc::new(body_materials),
    })
}

fn density_unit_g_cm3() -> Result<fieldcraft_model::units::Unit> {
    fieldcraft_model::units::Unit::parse("g/cm^3").map_err(|e| crate::Error::Failed(format!("density unit `g/cm^3`: {e}")))
}

fn density_g_cm3_to_si(g_cm3: f64, unit: &fieldcraft_model::units::Unit) -> Result<f64> {
    fieldcraft_model::units::Quantity::Density
        .to_si(g_cm3, unit)
        .map_err(|e| crate::Error::Failed(format!("design material density {g_cm3} g/cm³: {e}")))
}

fn directional_from_axes(axes: [f64; 3]) -> fieldcraft_model::Directional {
    if axes[0] == axes[1] && axes[1] == axes[2] {
        fieldcraft_model::Directional::Isotropic(axes[0])
    } else {
        fieldcraft_model::Directional::Orthotropic(axes)
    }
}

/// The part of an engineering card a model's material holds.
#[derive(Default)]
struct CardProperties {
    elastic: Option<fieldcraft_model::Elastic>,
    thermal: Option<fieldcraft_model::Thermal>,
    strength: Option<fieldcraft_model::Strength>,
    /// See [`DesignMaterial::notes`].
    notes: Vec<String>,
}

fn card_properties(card: &solidcraft_doc::physical_material::ValidatedCard) -> CardProperties {
    use fieldcraft_model::{Elastic, Strength, Thermal};
    use solidcraft_doc::physical_material::{Elasticity, PropertyData};

    let mut elastic: Option<Elastic> = None;
    let mut yield_strength: Option<f64> = None;
    let mut ultimate: Option<f64> = None;
    let mut conductivity = None;
    let mut expansion = None;
    let mut specific_heat: Option<f64> = None;
    let mut notes = Vec::new();

    for prop in &card.card().properties {
        match &prop.data {
            PropertyData::Elasticity { model } => {
                let candidate = match model {
                    Elasticity::Isotropic { young_modulus_pa, poisson_ratio } => {
                        Elastic::Isotropic { young: *young_modulus_pa, poisson: *poisson_ratio }
                    }
                    Elasticity::Orthotropic { young_moduli_pa, shear_moduli_pa, poisson_ratios, .. } => {
                        let [e1, e2, e3] = *young_moduli_pa;
                        let [g12, g23, g31] = *shear_moduli_pa;
                        let [n12, n23, n31] = *poisson_ratios;
                        // SolidCraft stores [nu12, nu23, nu31]; FieldCraft uses [nu12, nu13, nu23]
                        // with nu13 / E1 = nu31 / E3 and shear moduli [G12, G13, G23].
                        let n13 = if e3.is_finite() && e3 > 0.0 { n31 * e1 / e3 } else { f64::NAN };
                        Elastic::EngineeringConstants { young: [e1, e2, e3], poisson: [n12, n13, n23], shear: [g12, g31, g23] }
                    }
                };
                match candidate.validate() {
                    Ok(()) => elastic = Some(candidate),
                    Err(e) => notes.push(format!("its elastic constants were left out: {e}")),
                }
            }
            PropertyData::YieldStrength { pa } => yield_strength = Some(*pa),
            PropertyData::TensileStrength { pa } => ultimate = Some(*pa),
            PropertyData::ThermalConductivity { w_m_k, .. } => conductivity = Some(directional_from_axes(*w_m_k)),
            PropertyData::ThermalExpansion { per_k, .. } => expansion = Some(directional_from_axes(*per_k)),
            PropertyData::SpecificHeat { j_kg_k } => specific_heat = Some(*j_kg_k),
            // The design weighs its bodies with the density beside the card, not with the card's.
            PropertyData::Density { .. } => {}
            PropertyData::CompressiveStrength { .. } => {
                notes.push("its compressive strength was left out: a material here has no such property".into())
            }
            PropertyData::ShearStrength { .. } => notes.push("its shear strength was left out: a material here has no such property".into()),
            PropertyData::ElongationBreak { .. } => notes.push("its elongation at break was left out: a material here has no such property".into()),
            PropertyData::ProofStress { .. } => notes.push("its proof stress was left out: a material here has no such property".into()),
            PropertyData::Hardness { .. } => notes.push("its hardness was left out: a material here has no such property".into()),
            PropertyData::HeatDeflection { .. } => {
                notes.push("its heat deflection temperature was left out: a material here has no such property".into())
            }
            PropertyData::FlexuralStrength { .. } => notes.push("its flexural strength was left out: a material here has no such property".into()),
            PropertyData::FlexuralModulus { .. } => notes.push("its flexural modulus was left out: a material here has no such property".into()),
            PropertyData::TensileModulus { .. } => notes.push("its tensile modulus was left out: a material here has no such property".into()),
            PropertyData::CompressiveYieldStrength { .. } => {
                notes.push("its compressive yield strength was left out: a material here has no such property".into())
            }
            PropertyData::BearingUltimateStrength { .. } => {
                notes.push("its bearing ultimate strength was left out: a material here has no such property".into())
            }
            PropertyData::BearingYieldStrength { .. } => {
                notes.push("its bearing yield strength was left out: a material here has no such property".into())
            }
            PropertyData::CompressionModulus { .. } => {
                notes.push("its compression modulus was left out: a material here has no such property".into())
            }
            PropertyData::ShearModulus { .. } => notes.push("its shear modulus was left out: a material here has no such property".into()),
        }
    }

    if ultimate.is_some() && yield_strength.is_none() {
        notes.push("its tensile strength was left out: it is kept only beside a yield strength, which the design does not give".into());
    }
    let strength = yield_strength.map(|y| Strength { yield_strength: y, ultimate }).filter(|s| match s.validate() {
        Ok(()) => true,
        Err(e) => {
            notes.push(format!("its strengths were left out: {e}"));
            false
        }
    });
    let thermal = (conductivity.is_some() || specific_heat.is_some() || expansion.is_some())
        .then_some(Thermal { conductivity, specific_heat, expansion, reference_temperature: fieldcraft_model::library::DEFAULT_TEMPERATURE })
        .filter(|t| match t.validate() {
            Ok(()) => true,
            Err(e) => {
                notes.push(format!("its thermal properties were left out: {e}"));
                false
            }
        });
    if thermal.is_some_and(|t| t.expansion.is_some()) {
        notes.push("the design gives no stress-free temperature: its thermal strain is zero at 20 °C, as for a library material".into());
    }
    let directional = |d: Option<fieldcraft_model::Directional>| matches!(d, Some(fieldcraft_model::Directional::Orthotropic(_)));
    if matches!(elastic, Some(Elastic::EngineeringConstants { .. }))
        || thermal.is_some_and(|t| directional(t.conductivity) || directional(t.expansion))
    {
        notes.push("its directional properties act along the global X, Y and Z axes (material axes 1, 2, 3), however its bodies are turned".into());
    }
    CardProperties { elastic, thermal, strength, notes }
}

fn build_design_material(
    doc: Option<&Document>,
    raw_name: &str,
    density_g_cm3: Option<f64>,
    density_unit: &fieldcraft_model::units::Unit,
    note: Option<&str>,
) -> Result<DesignMaterial> {
    let density_si = match density_g_cm3.filter(|d| d.is_finite() && *d > 0.0) {
        Some(d) => Some(density_g_cm3_to_si(d, density_unit)?),
        None => None,
    };
    let card = doc.and_then(|d| d.user_material(raw_name)).and_then(|u| u.physical_card.as_ref());
    let has_card = card.is_some();
    let CardProperties { elastic, thermal, strength, mut notes } = card.map(card_properties).unwrap_or_default();
    notes.extend(note.map(str::to_string));
    let candidate = fieldcraft_model::Material { density: density_si, elastic, strength, thermal, ..fieldcraft_model::Material::default() };
    let material = candidate.validate().ok().map(|()| candidate);
    Ok(DesignMaterial { name: raw_name.to_string(), density_si, material, has_card, notes })
}

/// The materials of `bodies`, which are those of `state`, the design placed in the world: a copy of
/// a component's body is a body of its own there, and stands in another place of the list than in
/// the design's own state.
fn extract_solidcraft_materials(
    doc: &Document,
    state: &solidcraft_doc::ModelState,
    body_count: usize,
) -> Result<(Vec<DesignMaterial>, Vec<Option<usize>>)> {
    if body_count == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let density_unit = density_unit_g_cm3()?;
    // `doc.painted` uses `BodyCreators::indexed(doc)` once in O(B + F), preserving occurrence,
    // component-definition and copy-lineage material inheritance.
    let painted = guard("read materials", || Ok(doc.painted(state)))?;
    // Detect whether `doc.materials` references any unknown/invalid-density name so known-valid
    // large assemblies resolve `None` as "Default" in O(1) without re-indexing history.
    let has_unrecognized = doc
        .materials
        .values()
        .any(|name| !name.trim().eq_ignore_ascii_case(solidcraft_doc::DEFAULT_MATERIAL) && doc.material_density(name).is_none());

    let mut materials: Vec<DesignMaterial> = Vec::new();
    let mut cache: std::collections::HashMap<(String, Option<u64>), usize> = std::collections::HashMap::new();
    let mut slots = vec![None; body_count];

    for (slot, painted_body) in slots.iter_mut().zip(painted.bodies.iter()) {
        let (mat_name, density_g_cm3): (String, Option<f64>) = if let Some(pm) = painted_body.body.material() {
            (pm.name.clone(), Some(pm.density))
        } else if has_unrecognized {
            let assigned = doc.resolved_body_material(&painted_body.name).or_else(|| doc.resolved_body_material(painted_body.definition_name()));
            match assigned {
                Some(name) if !name.trim().eq_ignore_ascii_case(solidcraft_doc::DEFAULT_MATERIAL) => (name.to_string(), None),
                _ => (solidcraft_doc::DEFAULT_MATERIAL.to_string(), Some(solidcraft_doc::DEFAULT_DENSITY)),
            }
        } else {
            (solidcraft_doc::DEFAULT_MATERIAL.to_string(), Some(solidcraft_doc::DEFAULT_DENSITY))
        };

        let key = (mat_name.clone(), density_g_cm3.map(f64::to_bits));
        let idx = match cache.get(&key) {
            Some(&i) => i,
            None => {
                let note = (mat_name == solidcraft_doc::DEFAULT_MATERIAL).then_some(
                    "the design gives its bodies no material: this is SolidCraft's default one, with the density SolidCraft weighs them with",
                );
                let dm = build_design_material(Some(doc), &mat_name, density_g_cm3, &density_unit, note)?;
                let i = materials.len();
                materials.push(dm);
                cache.insert(key, i);
                i
            }
        };
        *slot = Some(idx);
    }
    Ok((materials, slots))
}

fn extract_exchange_materials(
    bodies: &[Shape],
    import: &solidcraft_kernel::StepImport,
    skip: &[u64],
) -> Result<(Vec<DesignMaterial>, std::collections::HashMap<String, usize>)> {
    if bodies.is_empty() {
        return Ok((Vec::new(), std::collections::HashMap::new()));
    }
    let density_unit = density_unit_g_cm3()?;
    let skip: std::collections::BTreeSet<u64> = skip.iter().copied().collect();
    let mut materials: Vec<DesignMaterial> = Vec::new();
    let mut cache: std::collections::HashMap<(String, Option<u64>), usize> = std::collections::HashMap::new();
    let mut body_materials = std::collections::HashMap::with_capacity(bodies.len());
    let mut body_cursor = 0usize;

    for (k, imp_body) in import.bodies.iter().enumerate() {
        if skip.contains(&(k as u64)) {
            continue;
        }
        let Some(shape) = bodies.get(body_cursor) else { break };
        body_cursor += 1;
        let Some(fm) = &imp_body.material else { continue };
        let trimmed_name = fm.name.as_deref().map(str::trim).filter(|s| !s.is_empty());
        let valid_density = fm.density.filter(|d| d.is_finite() && *d > 0.0);
        let (mat_name, density_g_cm3, note) = match (trimmed_name, valid_density) {
            (None, None) => continue,
            (Some(name), Some(d)) => (name.to_string(), Some(d), None),
            // As SolidCraft reads such a file: its built-in material of that name, if there is one.
            (Some(name), None) => {
                let built_in = solidcraft_doc::material_density(name);
                let note = "the file names it without a density: this one is of SolidCraft's built-in material of that name";
                (name.to_string(), built_in, built_in.map(|_| note))
            }
            (None, Some(d)) => ("STEP_Material".to_string(), Some(d), Some("the file gives its density without a name")),
        };
        let key = (mat_name.clone(), density_g_cm3.map(f64::to_bits));
        let idx = match cache.get(&key) {
            Some(&i) => i,
            None => {
                let dm = build_design_material(None, &mat_name, density_g_cm3, &density_unit, note)?;
                let i = materials.len();
                materials.push(dm);
                cache.insert(key, i);
                i
            }
        };
        body_materials.insert(shape.name.clone(), idx);
    }
    Ok((materials, body_materials))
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
fn number_split_bodies(bodies: &mut [Shape], slots: &mut [Option<usize>]) -> Vec<(String, String)> {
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
        let ordered: Vec<(Shape, Option<usize>)> =
            order.into_iter().filter_map(|j| members.get(j).and_then(|&i| Some((bodies.get(i)?.clone(), slots.get(i).copied().flatten())))).collect();
        members.sort_unstable();
        for ((slot, (mut shape, mat_idx)), name) in members.into_iter().zip(ordered).zip(names) {
            renamed.push((std::mem::replace(&mut shape.name, name.clone()), name));
            if let Some(b) = bodies.get_mut(slot) {
                *b = shape;
            }
            if let Some(m) = slots.get_mut(slot) {
                *m = mat_idx;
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

    #[test]
    fn extracts_builtin_default_unknown_and_card_materials_from_design() {
        use fieldcraft_model::{Directional, Elastic, Strength};
        use solidcraft_doc::UserMaterial;
        use solidcraft_doc::physical_material::ValidatedCard;

        let base_bytes = sample::plate_design(&Plate::default()).unwrap();
        let base_doc = solidcraft_io::read_design(&base_bytes).unwrap();
        let body_name = open_design(&base_bytes).unwrap().bodies[0].name.clone();

        // 1. Default unassigned body -> "Default" at SolidCraft's DEFAULT_DENSITY (1.29 g/cm^3 -> 1290 kg/m^3), no elastic constants.
        let d_default = open_design(&base_bytes).unwrap();
        let dm = d_default.body_material(&body_name).unwrap();
        assert_eq!(dm.name, solidcraft_doc::DEFAULT_MATERIAL);
        assert_eq!(dm.density_si, Some(1290.0));
        assert!(!dm.has_card);
        let m = dm.material.as_ref().unwrap();
        assert_eq!(m.density, Some(1290.0));
        assert!(m.elastic.is_none());
        assert!(dm.notes.len() == 1 && dm.notes[0].contains("no material"), "{:?}", dm.notes);

        // 2. Built-in SolidCraft material ("Steel") -> 7850 kg/m^3, no guessed elastic constants.
        let mut doc_steel = base_doc.clone();
        doc_steel.materials.insert(body_name.clone(), "Steel".into());
        let d_steel = open_design(&solidcraft_io::write_design(&doc_steel).unwrap()).unwrap();
        let dm = d_steel.body_material(&body_name).unwrap();
        assert_eq!(dm.name, "Steel");
        assert_eq!(dm.density_si, Some(7850.0));
        assert!(!dm.has_card);
        assert_eq!(dm.material.as_ref().unwrap().density, Some(7850.0));
        assert!(dm.material.as_ref().unwrap().elastic.is_none());

        // 3. Unknown material name -> density_si None, material None (never falls back to Default 1290).
        let mut doc_unknown = base_doc.clone();
        doc_unknown.materials.insert(body_name.clone(), "MysteryAlloy".into());
        let d_unknown = open_design(&solidcraft_io::write_design(&doc_unknown).unwrap()).unwrap();
        let dm = d_unknown.body_material(&body_name).unwrap();
        assert_eq!(dm.name, "MysteryAlloy");
        assert_eq!(dm.density_si, None);
        assert!(dm.material.is_none());

        // 4. Custom UserMaterial with isotropic ValidatedCard (UserMaterial.density overrides card Density).
        let card = ValidatedCard::from_value(&serde_json::json!({
            "schema_version": 1,
            "designation": "EN AW-6061-T6",
            "family": "metal",
            "sources": [{"id": "s1", "title": "Handbook", "kind": "public_reference"}],
            "properties": [
                {"data": {"kind": "density", "kg_m3": 9999.0}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}},
                {"data": {"kind": "elasticity", "model": {"symmetry": "isotropic", "young_modulus_pa": 6.9e10, "poisson_ratio": 0.33}}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}},
                {"data": {"kind": "yield_strength", "pa": 2.75e8}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}},
                {"data": {"kind": "tensile_strength", "pa": 3.10e8}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}},
                {"data": {"kind": "thermal_conductivity", "w_m_k": [167.0, 167.0, 167.0], "axes": "material123"}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}},
                {"data": {"kind": "thermal_expansion", "per_k": [2.36e-5, 2.36e-5, 2.36e-5], "axes": "material123"}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}},
                {"data": {"kind": "specific_heat", "j_kg_k": 896.0}, "source_id": "s1", "conditions": {"temperature_k": 293.15, "state": "T6"}}
            ]
        }))
        .unwrap();
        let mut doc_iso = base_doc.clone();
        doc_iso.user_materials.push(UserMaterial {
            name: "Al 6061-T6".into(),
            density: 2.70,
            origin: None,
            appearance: None,
            physical_card: Some(card),
        });
        doc_iso.materials.insert(body_name.clone(), "Al 6061-T6".into());
        let d_iso = open_design(&solidcraft_io::write_design(&doc_iso).unwrap()).unwrap();
        let dm = d_iso.body_material(&body_name).unwrap();
        assert!(dm.has_card);
        assert_eq!(dm.density_si, Some(2700.0));
        let m = dm.material.as_ref().unwrap();
        assert_eq!(m.density, Some(2700.0));
        assert_eq!(m.elastic, Some(Elastic::Isotropic { young: 6.9e10, poisson: 0.33 }));
        assert_eq!(m.strength, Some(Strength { yield_strength: 2.75e8, ultimate: Some(3.10e8) }));
        let t = m.thermal.as_ref().unwrap();
        assert_eq!(t.conductivity, Some(Directional::Isotropic(167.0)));
        assert_eq!(t.expansion, Some(Directional::Isotropic(2.36e-5)));
        assert_eq!(t.specific_heat, Some(896.0));
        assert_eq!(t.reference_temperature, fieldcraft_model::library::DEFAULT_TEMPERATURE);
        assert!(dm.notes.len() == 1 && dm.notes[0].contains("stress-free temperature"), "{:?}", dm.notes);

        // 5. Orthotropic ValidatedCard maps SolidCraft [nu12, nu23, nu31] / [G12, G23, G31] -> FieldCraft [nu12, nu13, nu23] / [G12, G13, G23].
        let ortho_card = ValidatedCard::from_value(&serde_json::json!({
            "schema_version": 1,
            "designation": "Composite-UD",
            "family": "other",
            "sources": [{"id": "s1", "title": "Test", "kind": "measurement"}],
            "properties": [
                {
                    "data": {
                        "kind": "elasticity",
                        "model": {
                            "symmetry": "orthotropic",
                            "axes": "material123",
                            "young_moduli_pa": [1.4e11, 1.0e10, 1.0e10],
                            "shear_moduli_pa": [5.0e9, 3.8e9, 4.5e9],
                            "poisson_ratios": [0.30, 0.40, 0.02]
                        }
                    },
                    "source_id": "s1",
                    "conditions": {"temperature_k": 293.15, "state": "dry"}
                },
                {"data": {"kind": "tensile_strength", "pa": 1.5e9}, "source_id": "s1"},
                {"data": {"kind": "compressive_strength", "pa": 1.2e9}, "source_id": "s1"}
            ]
        }))
        .unwrap();
        let mut doc_ortho = base_doc;
        doc_ortho.user_materials.push(UserMaterial {
            name: "CFRP".into(),
            density: 1.58,
            origin: None,
            appearance: None,
            physical_card: Some(ortho_card),
        });
        doc_ortho.materials.insert(body_name.clone(), "CFRP".into());
        let d_ortho = open_design(&solidcraft_io::write_design(&doc_ortho).unwrap()).unwrap();
        let dm_ortho = d_ortho.body_material(&body_name).unwrap();
        for told in ["compressive strength was left out", "tensile strength was left out", "global X, Y and Z"] {
            assert!(dm_ortho.notes.iter().any(|n| n.contains(told)), "{told}: {:?}", dm_ortho.notes);
        }
        let m_ortho = dm_ortho.material.as_ref().unwrap();
        assert_eq!(m_ortho.strength, None);
        let expected_n13 = 0.02 * (1.4e11 / 1.0e10);
        assert_eq!(
            m_ortho.elastic,
            Some(Elastic::EngineeringConstants {
                young: [1.4e11, 1.0e10, 1.0e10],
                poisson: [0.30, expected_n13, 0.40],
                shear: [5.0e9, 4.5e9, 3.8e9],
            })
        );
        m_ortho.validate().unwrap();
    }

    /// A placed copy of a component's body has its definition's material, and the bodies after it
    /// in the assembly keep their own.
    #[cfg(feature = "scripts")]
    #[test]
    fn copies_of_a_component_have_its_material_and_shift_no_other_bodys() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Block"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Block", "translate": [100, 0, 0]}},
            {"command": "component.create", "params": {"name": "Pin"}},
            {"command": "solid.box", "params": {"length": 5, "width": 5, "height": 5, "corner": [0, 50, 0], "body_name": "P"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "material.assign", "params": {"bodies": ["B"], "material": "Steel"}},
            {"command": "material.assign", "params": {"bodies": ["P"], "material": "Brass"}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        let mut found: Vec<(i64, &str)> = design
            .bodies
            .iter()
            .map(|b| (b.measure().unwrap().volume.round() as i64, design.body_material(&b.name).map_or("none", |m| m.name.as_str())))
            .collect();
        found.sort_unstable();
        assert_eq!(found, [(125, "Brass"), (1000, "Steel"), (1000, "Steel")]);
    }

    #[test]
    fn exchange_step_material_metadata_is_extracted() {
        use solidcraft_kernel::{PhysicalMaterial, StepHeader, step_export_bodies};

        let box_a = crate::block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]).unwrap();
        let box_b = crate::block([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]).unwrap();
        let b1 = box_a.body.with_material(Some(PhysicalMaterial { name: "Brass".into(), density: 8.5 }));
        let b2 = box_b.body; // unassigned in STEP
        let step_text = step_export_bodies(
            &[
                solidcraft_kernel::ExportBody { name: "PartA".into(), body: &b1, color: None },
                solidcraft_kernel::ExportBody { name: "PartB".into(), body: &b2, color: None },
            ],
            &StepHeader::default(),
        )
        .unwrap();
        let (design, _) = open_geometry("assembly.step", step_text.as_bytes()).unwrap();
        assert_eq!(design.bodies.len(), 2);
        let dm_a = design.body_material(&design.bodies[0].name).unwrap();
        assert_eq!(dm_a.name, "Brass");
        assert_eq!(dm_a.density_si, Some(8500.0));
        assert!(design.body_material(&design.bodies[1].name).is_none());
    }
}
