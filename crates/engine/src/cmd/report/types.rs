use super::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ReportFormat {
    Markdown,
    Html,
    Json,
}

impl ReportFormat {
    pub(super) fn id(self) -> &'static str {
        match self {
            ReportFormat::Markdown => "markdown",
            ReportFormat::Html => "html",
            ReportFormat::Json => "json",
        }
    }

    pub(super) fn parse(text: &str) -> Option<Self> {
        match text {
            "markdown" => Some(ReportFormat::Markdown),
            "html" => Some(ReportFormat::Html),
            "json" => Some(ReportFormat::Json),
            _ => None,
        }
    }

    pub(super) fn from_extension(ext: &str) -> Option<Self> {
        if ext.eq_ignore_ascii_case("md") {
            Some(ReportFormat::Markdown)
        } else if ext.eq_ignore_ascii_case("html") || ext.eq_ignore_ascii_case("htm") {
            Some(ReportFormat::Html)
        } else if ext.eq_ignore_ascii_case("json") {
            Some(ReportFormat::Json)
        } else {
            None
        }
    }

    pub(super) fn expected_extensions(self) -> &'static str {
        match self {
            ReportFormat::Markdown => ".md",
            ReportFormat::Html => ".html or .htm",
            ReportFormat::Json => ".json",
        }
    }
}

pub(super) struct ImageInput {
    pub(super) raw_path: String,
    pub(super) caption: Option<String>,
}

pub(super) struct LoadedImage {
    pub(super) meta: ReportImageEntry,
    pub(super) bytes: Vec<u8>,
}

/// Top-level structured report payload rendered identically to JSON, Markdown, and HTML5.
#[derive(Debug, Clone, Serialize)]
pub(super) struct ReportData {
    pub(super) metadata: ReportMetadata,
    pub(super) model: ModelSummary,
    pub(super) steps: Vec<StepReport>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) images: Vec<ReportImageEntry>,
    pub(super) warnings: Vec<String>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ReportMetadata {
    pub(super) title: String,
    pub(super) fieldcraft_version: String,
    pub(super) unit_system: String,
    pub(super) units: BTreeMap<String, String>,
    pub(super) model_revision: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) model_path: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) sample: Option<String>,
    pub(super) geometry: GeometryProvenance,
    pub(super) generation_note: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct GeometryProvenance {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) design: Option<SourceProvenance>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) meshes: Vec<SourceProvenance>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct SourceProvenance {
    pub(super) path: String,
    pub(super) sha256: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) embedded: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) unit: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ModelSummary {
    pub(super) nodes: usize,
    pub(super) elements: usize,
    pub(super) element_counts: Vec<ElementCount>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) bounding_box: Option<BoundingBox>,
    pub(super) check: ModelCheckSummary,
    pub(super) materials: Vec<MaterialEntry>,
    pub(super) sections: Vec<SectionEntry>,
    pub(super) boundary_conditions: Vec<BoundaryConditionEntry>,
    pub(super) loads: Vec<LoadEntry>,
    pub(super) interactions: Vec<InteractionEntry>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ElementCount {
    pub(super) kind: String,
    pub(super) count: usize,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct BoundingBox {
    pub(super) min: [f64; 3],
    pub(super) max: [f64; 3],
    pub(super) size: [f64; 3],
    pub(super) unit: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ModelCheckSummary {
    pub(super) ready: bool,
    pub(super) errors: usize,
    pub(super) warnings: usize,
    pub(super) diagnostics: Vec<DiagnosticEntry>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct DiagnosticEntry {
    pub(super) severity: String,
    pub(super) subject: String,
    pub(super) message: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct MaterialEntry {
    pub(super) name: String,
    pub(super) summary: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct SectionEntry {
    pub(super) name: String,
    pub(super) set: String,
    pub(super) material: String,
    pub(super) kind: String,
    pub(super) formulation: String,
    pub(super) details: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct BoundaryConditionEntry {
    pub(super) name: String,
    pub(super) kind: String,
    pub(super) target: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) amplitude: Option<String>,
    pub(super) details: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct LoadEntry {
    pub(super) name: String,
    pub(super) kind: String,
    pub(super) target: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) amplitude: Option<String>,
    pub(super) details: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct InteractionEntry {
    pub(super) category: String,
    pub(super) name: String,
    pub(super) details: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct StepReport {
    pub(super) name: String,
    pub(super) procedure: String,
    pub(super) procedure_details: String,
    pub(super) active_boundary_conditions: Vec<String>,
    pub(super) active_loads: Vec<String>,
    pub(super) solver_stats: SolverStats,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) extremes: Vec<FieldExtremes>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) reactions: Option<ReactionSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) nonlinear: Option<NonlinearSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) modal: Option<ModalSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) buckling: Option<BucklingSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) heat: Option<HeatSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) dynamic_energy: Option<DynamicEnergySummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) harmonic: Option<HarmonicSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) cavity: Option<CavitySummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) magnetostatic: Option<MagnetostaticSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) driven: Option<DrivenSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) fluid: Option<FluidLbmSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) fluid_fv: Option<FluidFvSummary>,
    pub(super) warnings: Vec<String>,
}

#[derive(Debug, Clone, Default, Serialize)]
pub(super) struct SolverStats {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) nodes: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) dofs: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) equations: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) factor_entries: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) lanczos_vectors: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) frames: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) increments: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) cells: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) fluid_cells: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) steps: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) order: Option<u8>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) backend: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) stop_reason: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ReactionSummary {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) about: Option<[f64; 3]>,
    pub(super) force_unit: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) moment_unit: Option<String>,
    pub(super) length_unit: String,
    pub(super) sets: Vec<ReactionSetEntry>,
    pub(super) total: ReactionTotalEntry,
    pub(super) reaction_total: [f64; 3],
    pub(super) applied_total: [f64; 3],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) imbalance: Option<[f64; 3]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) relative_imbalance: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) balanced: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) note: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ReactionSetEntry {
    pub(super) set: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) nodes: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) faces: Option<usize>,
    pub(super) force: [f64; 3],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) moment: Option<[f64; 3]>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ReactionTotalEntry {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) nodes: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) faces: Option<usize>,
    pub(super) force: [f64; 3],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) moment: Option<[f64; 3]>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct NonlinearSummary {
    pub(super) increments_total: usize,
    pub(super) increments_converged: usize,
    pub(super) cutbacks: usize,
    pub(super) newton_iterations: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) final_load_factor: Option<f64>,
    pub(super) frames: usize,
    pub(super) critical_points: usize,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) contacts: Vec<NonlinearContactSummary>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct NonlinearContactSummary {
    pub(super) name: String,
    pub(super) force: [f64; 3],
    pub(super) normal_force: f64,
    pub(super) max_penetration: f64,
    pub(super) augmentations: usize,
    pub(super) force_unit: String,
    pub(super) length_unit: String,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ModalSummary {
    pub(super) frequency_unit: String,
    pub(super) mass_unit: String,
    pub(super) inertia_unit: String,
    pub(super) length_unit: String,
    pub(super) total_mass: f64,
    pub(super) total_mass_axis: [f64; 3],
    pub(super) center_of_mass: [f64; 3],
    pub(super) total_inertia: [f64; 3],
    pub(super) modes: Vec<ModalModeEntry>,
    pub(super) cumulative_mass_pct: [f64; 6],
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ModalModeEntry {
    pub(super) mode: usize,
    pub(super) frequency: f64,
    pub(super) eigenvalue: f64,
    pub(super) effective_mass_pct: [f64; 6],
    pub(super) cumulative_mass_pct: [f64; 6],
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct BucklingSummary {
    pub(super) modes: Vec<BucklingModeEntry>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) negative_load_factors: Vec<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) shift: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) below_shift: Option<usize>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct BucklingModeEntry {
    pub(super) mode: usize,
    pub(super) load_factor: f64,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct HeatSummary {
    pub(super) power_unit: String,
    pub(super) time_unit: String,
    pub(super) transient: bool,
    pub(super) frames: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) end_time: Option<f64>,
    pub(super) loads: Vec<HeatLoadFlowEntry>,
    pub(super) applied_total: f64,
    pub(super) reaction_total: f64,
    pub(super) imbalance: f64,
    pub(super) relative_imbalance: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) balanced: Option<bool>,
    pub(super) heat_flows: Value,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct HeatLoadFlowEntry {
    pub(super) name: String,
    pub(super) kind: String,
    pub(super) heat: f64,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct DynamicEnergySummary {
    pub(super) is_implicit_dynamic: bool,
    pub(super) completed: bool,
    pub(super) increments: u64,
    pub(super) initial_increment: f64,
    pub(super) end_time: f64,
    pub(super) total_mass: f64,
    pub(super) frames: usize,
    pub(super) history_samples: usize,
    pub(super) eroded_elements: usize,
    pub(super) time_unit: String,
    pub(super) mass_unit: String,
    pub(super) energy_unit: String,
    pub(super) initial_kinetic: f64,
    pub(super) kinetic: f64,
    pub(super) internal: f64,
    pub(super) hourglass: f64,
    pub(super) viscous: f64,
    pub(super) external: f64,
    pub(super) constraint: f64,
    pub(super) contact: f64,
    pub(super) friction: f64,
    pub(super) plastic: f64,
    pub(super) eroded: f64,
    pub(super) added_kinetic: f64,
    pub(super) balance: f64,
    pub(super) relative_error: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) mass_scaling: Option<MassScalingReport>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct MassScalingReport {
    pub(super) target_increment: f64,
    pub(super) elements: usize,
    pub(super) added_mass: f64,
    pub(super) fraction: f64,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct HarmonicSummary {
    pub(super) frequency_unit: String,
    pub(super) frames: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) min_frequency: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) max_frequency: Option<f64>,
    pub(super) frequencies: Vec<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct CavitySummary {
    pub(super) frequency_unit: String,
    pub(super) order: u8,
    pub(super) null_space: usize,
    pub(super) modes: Vec<CavityModeEntry>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct CavityModeEntry {
    pub(super) mode: usize,
    pub(super) frequency: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) quality: Option<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct MagnetostaticSummary {
    pub(super) force_per_length_unit: String,
    pub(super) torque_per_length_unit: String,
    pub(super) bodies: Vec<MagnetostaticBodyEntry>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct MagnetostaticBodyEntry {
    pub(super) name: String,
    pub(super) force: [f64; 2],
    pub(super) torque: f64,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct DrivenSummary {
    pub(super) frequency_unit: String,
    pub(super) length_unit: String,
    pub(super) order: u8,
    pub(super) ports: Vec<DrivenPortEntry>,
    pub(super) frequency_points: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) min_frequency: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) max_frequency: Option<f64>,
    pub(super) has_far_field: bool,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct DrivenPortEntry {
    pub(super) port: u32,
    pub(super) mode: String,
    pub(super) width: f64,
    pub(super) height: f64,
    pub(super) cutoff: f64,
    pub(super) next_cutoff: f64,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct FluidLbmSummary {
    pub(super) cells: usize,
    pub(super) fluid_cells: usize,
    pub(super) steps: u64,
    pub(super) time_step: f64,
    pub(super) end_time: f64,
    pub(super) velocity_scale: f64,
    pub(super) mach: f64,
    pub(super) backend: String,
    pub(super) frames: usize,
    pub(super) time_unit: String,
    pub(super) velocity_unit: String,
    pub(super) temperature_unit: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) steady_reason: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) ports: Option<Value>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) components: Vec<FluidComponentEntry>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct FluidComponentEntry {
    pub(super) body: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) peak_temperature: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) limit: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) margin: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) ok: Option<bool>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct FluidFvSummary {
    pub(super) cells: u64,
    pub(super) steps: u64,
    pub(super) time_step: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) end_time: Option<f64>,
    pub(super) mach: f64,
    pub(super) backend: String,
    pub(super) stop_reason: String,
    pub(super) frames: usize,
    pub(super) time_unit: String,
    pub(super) force_unit: String,
    pub(super) moment_unit: String,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(super) groups: Vec<FluidFvGroupEntry>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct FluidFvGroupEntry {
    pub(super) name: String,
    pub(super) final_force: [f64; 3],
    pub(super) final_moment: [f64; 3],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) c_d: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) c_l: Option<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct ReportImageEntry {
    pub(super) index: usize,
    pub(super) path: String,
    pub(super) source_path: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) caption: Option<String>,
    pub(super) bytes: usize,
    pub(super) sha256: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) width: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) height: Option<u32>,
}
