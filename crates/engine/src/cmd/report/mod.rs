//! `results.report`: deterministic engineering report exporter in Markdown, self-contained HTML5,
//! and JSON.
//!
//! Exports a complete, traceable engineering summary of the model and its current solved steps in
//! the session's active display unit system ([`Session::units`]), reusing
//! [`crate::cmd::extremes::compute_extremes`] so every localized field maximum, minimum, and top-N
//! hotspot matches `results.extremes` verbatim, and computing reaction totals and equilibrium
//! balance using the same conventions as `results.reactions` and `solve.*`.
//!
//! All output is strictly deterministic byte-for-byte (no wall-clock timestamps, no hash-map
//! iteration order), escapes every user- and model-controlled string for HTML5 and GitHub
//! Flavored Markdown, enforces read/write sandbox roots and size/count caps before writing, and
//! writes atomically via [`fieldcraft_io::fs::write_output`].

mod html;
mod inputs;
mod markdown;
mod model;
mod steps;
#[cfg(test)]
mod tests;
mod types;

pub(super) use std::collections::{BTreeMap, BTreeSet};
pub(super) use std::fmt::Write as _;
pub(super) use std::path::{Component, Path, PathBuf};
pub(super) use std::sync::Arc;

pub(super) use fieldcraft_io::roots::Access;
pub(super) use fieldcraft_model::units::{DisplaySystem, Quantity, format_number};
pub(super) use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, ContactSurfaces, CouplingKind, Damage, Diagnostic, Direction, Distribution, Elastic, ElementKind,
    Entity, Fluid, Grip, Hardening, Hyperelastic, InitialPenetration, Integration, Load, Mass, Material, Model, Plastic, Procedure, Section,
    SectionKind, Severity, Spring, Symmetry, Target,
};
pub(super) use serde::Serialize;
pub(super) use serde_json::{Value, json};

pub(super) use crate::cmd::extremes::{ExtremeValue, ExtremesQuery, FieldExtremes, FrameSpec, LocatedExtreme, compute_extremes, is_supported};
pub(super) use crate::cmd::{file_param, typed_path};
pub(super) use crate::requirement::Requirement;
pub(super) use crate::results::{
    BALANCE_TOLERANCE, ElectricField, Field, HarmonicField, Kind, MagneticField, Pick, available_in, fluid_ports, heat_flows, stresses_and_yields,
    unit_of,
};
pub(super) use crate::schema::ProblemKind;
pub(super) use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

use html::*;
use inputs::*;
use markdown::*;
use model::*;
use steps::*;
use types::*;

/// Maximum number of solved steps included in one report.
pub(crate) const MAX_REPORT_STEPS: usize = 100;

/// Maximum number of explicitly requested nodal fields per report.
pub(crate) const MAX_REPORT_FIELDS: usize = 16;

/// Maximum number of explicitly requested named sets per report.
pub(crate) const MAX_REPORT_SETS: usize = 100;

/// Maximum number of top-N extreme locations per field in a report.
pub(crate) const MAX_REPORT_TOP: usize = 20;

/// Maximum number of PNG figures embedded or linked in one report.
pub(crate) const MAX_REPORT_IMAGES: usize = 16;

/// Maximum raw byte size of any single PNG image (16 MiB).
pub(crate) const MAX_IMAGE_BYTES: usize = 16 * 1024 * 1024;

/// Maximum total rendered byte size of one report before writing (64 MiB).
pub(crate) const MAX_REPORT_BYTES: usize = 64 * 1024 * 1024;

/// Maximum byte length of a custom report title.
const MAX_TITLE_BYTES: usize = 256;

/// Maximum byte length of an image caption.
const MAX_CAPTION_BYTES: usize = 256;

/// Standard 8-byte PNG file signature.
const PNG_MAGIC: [u8; 8] = [0x89, b'P', b'N', b'G', 0x0D, 0x0A, 0x1A, 0x0A];

pub const REPORT: CommandSpec = CommandSpec {
    id: "results.report",
    label: "Report",
    params: r#"{"path": "report.html", "format"?: "markdown" | "html" | "json", "steps"?: ["Load"], "title"?: "Cantilever Verification", "fields"?: ["von_mises", "displacement"], "sets"?: ["root", "tip"], "top"?: 1, "images"?: ["view.png" | {"path": "view.png", "caption"?: "Deformed shape"}]} — writes a deterministic engineering report of the model and its current solved steps in Markdown (.md), self-contained HTML5 (.html/.htm with inline CSS and base64-embedded PNGs) or JSON (.json), with all quantities converted to the active display unit system and explicit unit labels. `format` is inferred from `path` when omitted and refused when unknown or mismatched. When `steps` is omitted, every current solved step is included in model order (stale steps are omitted with a warning); explicitly named stale or unsolved steps are refused. `fields` overrides the per-step primary fields (up to 16). `sets` adds per-set reaction sums and per-set field extremes (up to 100); when omitted, static reaction sums default to each step's active boundary-condition sets. `top` (1 to 20, default 1) controls how many distinct maxima/minima locations are reported per field. `images` attaches up to 16 validated PNG files (at most 16 MiB each; total report at most 64 MiB). Output is deterministic byte-for-byte (no timestamps) and written atomically, never overwriting model or CAD files. A read-only session command: not journalled"#,
    form: Some(crate::cmd::forms::RESULTS_REPORT),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: report,
};

fn report(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    // Validate `path` FIRST so form default tests see `ProblemKind::Required` at `"path"`.
    let path = file_param(s, p, "path", Access::Write)?;
    let target = Path::new(&path);
    check_protected_target(target)?;
    let format = parse_format(p, target)?;
    let title = parse_title(s, p)?;
    let top = parse_top(p)?;
    let requested_fields = parse_fields(p)?;
    let requested_sets = parse_sets(&s.model, p)?;
    let image_specs = parse_image_specs(p)?;

    let mut warnings = Vec::new();
    let selected_steps = parse_steps(s, p, &mut warnings)?;

    if let Some(req_fields) = &requested_fields {
        for &f in req_fields {
            if !selected_steps.iter().any(|(_, r)| field_usable_in_step(&s.model, r, f)) {
                return Err(EngineError::invalid("fields", format!("field `{}` is not available in any selected step", f.id())));
            }
        }
    }

    let loaded_images = load_images(s, &image_specs, target, format)?;

    let display = s.units().clone();
    let metadata = build_metadata(s, title, &display);
    let model_summary = build_model_summary(s, &display)?;

    let step_opts =
        StepBuildOptions { requested_fields: requested_fields.as_deref(), requested_sets: requested_sets.as_deref(), top, display: &display };
    let mut step_reports = Vec::with_capacity(selected_steps.len());
    for (step_name, result) in &selected_steps {
        step_reports.push(build_step_report(&s.model, step_name, result, &step_opts)?);
    }

    let report_data = ReportData {
        metadata,
        model: model_summary,
        steps: step_reports,
        images: loaded_images.iter().map(|img| img.meta.clone()).collect(),
        warnings: warnings.clone(),
    };

    let rendered = match format {
        ReportFormat::Json => render_json(&report_data)?,
        ReportFormat::Markdown => render_markdown(&report_data),
        ReportFormat::Html => render_html(&report_data, &loaded_images),
    };

    if rendered.len() > MAX_REPORT_BYTES {
        return Err(EngineError::invalid(
            "path",
            format!("rendered report is {} bytes, exceeding the cap of {} MiB", rendered.len(), MAX_REPORT_BYTES >> 20),
        ));
    }

    fieldcraft_io::fs::write_output(target, rendered.as_bytes())?;

    let step_names: Vec<String> = selected_steps.into_iter().map(|(name, _)| name).collect();
    let reply_units: serde_json::Map<String, Value> = [
        Quantity::Length,
        Quantity::Mass,
        Quantity::Time,
        Quantity::Force,
        Quantity::Moment,
        Quantity::Pressure,
        Quantity::Temperature,
        Quantity::Power,
        Quantity::Energy,
        Quantity::Frequency,
    ]
    .into_iter()
    .filter_map(|q| unit_of(q, &display).map(|sym| (q.name().to_string(), json!(sym))))
    .collect();

    Ok(json!({
        "path": path,
        "format": format.id(),
        "bytes": rendered.len(),
        "steps": step_names,
        "images": loaded_images.len(),
        "display_units": display.label(),
        "units": Value::Object(reply_units),
        "warnings": warnings,
    }))
}
