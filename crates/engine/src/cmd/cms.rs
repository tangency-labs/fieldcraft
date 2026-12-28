//! `solve.cms`: Craig–Bampton component mode synthesis (CMS) substructure reduction
//! ([`fieldcraft_solver::cms`]).

use std::path::Path;

use fieldcraft_io::roots::Access;
use fieldcraft_model::units::{DisplaySystem, Preset, Quantity};
use fieldcraft_model::{Dofs, Target};
use fieldcraft_solver::{BoundaryDof, CmsInput, CmsResult, MAX_DENSE_EIGEN_DOFS, MassKind, solve_cms};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use super::req;
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Maximum reduced coordinate count (`n_r = n_b + n_m`) allowed for inline `k_reduced`/`m_reduced`
/// matrices in the command reply (128 × 128 = 16 384 entries per matrix, keeping command replies
/// compact; larger reduced systems write to `export`).
pub const MAX_REPLY_MATRIX_DOFS: usize = 128;

/// Maximum number of boundary targets accepted in one `solve.cms` call (matches `SOLVE_CMS`).
pub(super) const MAX_BOUNDARY_TARGETS: usize = 256;

/// Default number of fixed-interface normal modes retained when `modes` is omitted.
const DEFAULT_CMS_MODES: usize = 10;

/// Maximum fixed-interface normal modes accepted in one reduction request (hostile-input ceiling).
pub(super) const MAX_CMS_MODES: usize = 10_000;

pub const CMS: CommandSpec = CommandSpec {
    id: "solve.cms",
    label: "Craig-Bampton CMS Reduction",
    params: r#"{"boundary": [{"set": "tip"}], "boundary_dofs": [1, 2, 6], "modes": 10, "max_hz": 500.0, "step": "Modes", "boundary_conditions": ["fix"], "loads": ["tip_load"], "mass": "consistent|lumped", "check_modes": 6, "include_matrices": false, "include_recovery": false, "export": "substructure.cms.json", "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "max_result_values": 50000000, "threads": 8} — computes a Craig–Bampton component mode synthesis (CMS) substructure reduction (Craig & Bampton 1968; Guyan 1965 when `modes: 0`). Retains the free structural degrees of freedom of `boundary` (sets and/or coupled reference points, optionally filtered by `boundary_dofs` in 1..=6), computes static constraint modes Φ_c = −K_ii⁻¹ K_ib and up to `modes` lowest fixed-interface normal modes Φ_n (optionally capped at `max_hz`) from a single sparse Cholesky factorization of K_ii, and forms the reduced symmetric matrices K_r and M_r (n_r = n_b + n_m). Pass either `step` or explicit `boundary_conditions`/`loads` (internal BCs must hold at zero). Optional `check_modes > 0` verifies the lowest eigenmodes of (K_r, M_r); active mechanical `loads` perform static condensation and full-space recovery. `include_matrices: true` embeds K_r and M_r (scaled in the session's consistent unit preset) in the reply up to 128 reduced DOFs; `export` writes the complete `fieldcraft.cms/1` JSON superelement (adding Φ_c and Φ_n when `include_recovery: true`). A query: not journalled"#,
    form: Some(super::forms::SOLVE_CMS),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection],
    run: run_cms,
};

fn opt_non_null<'a, T: Deserialize<'a>>(p: &'a Value, key: &str) -> Result<Option<T>> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => T::deserialize(v).map(Some).map_err(|e| EngineError::invalid(key, format!("is not valid: {e}"))),
    }
}

/// Consistent-preset conversion factors derived strictly from [`DisplaySystem::express`] (zero
/// hard-coded unit constants), preserving `K_P q_P = ω_P² M_P q_P` and `K_P q_P = f_P` identically
/// across all five consistent presets.
struct PresetScaling {
    preset: Preset,
    sys: DisplaySystem,
    length: f64,
    modal_coord: f64,
    energy: f64,
    mass_energy: f64,
}

impl PresetScaling {
    fn new(preset: Preset) -> Result<PresetScaling> {
        let sys = DisplaySystem::new(preset);
        let express = |q: Quantity| -> Result<f64> {
            sys.express(q, 1.0).map_err(|e| EngineError::Params(format!("cannot convert {} to {}: {e}", q.name(), preset.label())))
        };
        let length = express(Quantity::Length)?;
        let mass = express(Quantity::Mass)?;
        let time = express(Quantity::Time)?;
        let mass_energy = mass * length * length;
        let energy = mass_energy / (time * time);
        Ok(PresetScaling { preset, sys, length, modal_coord: mass.sqrt() * length, energy, mass_energy })
    }

    fn dof_scale(&self, dof: &BoundaryDof) -> f64 {
        if dof.axis.is_rotation() { 1.0 } else { self.length }
    }

    fn reduced_coord_scales(&self, boundary: &[BoundaryDof], n_m: usize) -> Vec<f64> {
        let mut s = Vec::with_capacity(boundary.len() + n_m);
        for d in boundary {
            s.push(self.dof_scale(d));
        }
        s.resize(boundary.len() + n_m, self.modal_coord);
        s
    }

    fn scale_matrix(&self, flat: &[f64], scales: &[f64], numerator: f64, what: &str) -> Result<Vec<Vec<f64>>> {
        let n = scales.len();
        let expected =
            n.checked_mul(n).ok_or_else(|| EngineError::Internal { command: "solve.cms".into(), message: format!("{what}: size overflow") })?;
        if flat.len() != expected {
            return Err(EngineError::Internal {
                command: "solve.cms".into(),
                message: format!("{what}: expected {expected} matrix entries, got {}", flat.len()),
            });
        }
        if n == 0 {
            return Ok(Vec::new());
        }
        Ok(flat.chunks_exact(n).zip(scales).map(|(row, &sa)| row.iter().zip(scales).map(|(&v, &sb)| v * numerator / (sa * sb)).collect()).collect())
    }

    fn scale_k_reduced(&self, out: &CmsResult) -> Result<Vec<Vec<f64>>> {
        let scales = self.reduced_coord_scales(&out.boundary_dofs, out.fixed_interface_modes.len());
        self.scale_matrix(&out.k_reduced, &scales, self.energy, "k_reduced")
    }

    fn scale_m_reduced(&self, out: &CmsResult) -> Result<Vec<Vec<f64>>> {
        let scales = self.reduced_coord_scales(&out.boundary_dofs, out.fixed_interface_modes.len());
        self.scale_matrix(&out.m_reduced, &scales, self.mass_energy, "m_reduced")
    }

    fn scale_reduced_load(&self, out: &CmsResult) -> Result<Vec<f64>> {
        let scales = self.reduced_coord_scales(&out.boundary_dofs, out.fixed_interface_modes.len());
        if out.reduced_load.len() != scales.len() {
            return Err(EngineError::Internal {
                command: "solve.cms".into(),
                message: format!("reduced_load length {} does not match reduced DOFs {}", out.reduced_load.len(), scales.len()),
            });
        }
        Ok(out.reduced_load.iter().zip(&scales).map(|(&f, &s)| f * self.energy / s).collect())
    }

    fn scale_boundary_displacements(&self, out: &CmsResult, u_b: &[f64]) -> Result<Vec<f64>> {
        if u_b.len() != out.boundary_dofs.len() {
            return Err(EngineError::Internal {
                command: "solve.cms".into(),
                message: format!("boundary_displacements length {} does not match boundary DOFs {}", u_b.len(), out.boundary_dofs.len()),
            });
        }
        Ok(u_b.iter().zip(&out.boundary_dofs).map(|(&u, d)| u * self.dof_scale(d)).collect())
    }

    /// Scale `Φ_c` (`n_b` columns of length `n_i`) to `n_i × n_b` row-major rows in preset units.
    fn scale_phi_c(&self, out: &CmsResult) -> Result<Vec<Vec<f64>>> {
        let b_scales: Vec<f64> = out.boundary_dofs.iter().map(|d| self.dof_scale(d)).collect();
        if out.constraint_modes.len() != b_scales.len() {
            return Err(EngineError::Internal {
                command: "solve.cms".into(),
                message: format!("phi_c column count {} does not match boundary DOFs {}", out.constraint_modes.len(), b_scales.len()),
            });
        }
        out.interior_dof_info
            .iter()
            .enumerate()
            .map(|(i, idof)| {
                let si = self.dof_scale(idof);
                out.constraint_modes
                    .iter()
                    .zip(&b_scales)
                    .map(|(col, &sb)| {
                        let v = col.get(i).copied().ok_or_else(|| EngineError::Internal {
                            command: "solve.cms".into(),
                            message: format!("phi_c row {i} out of bounds (column length {})", col.len()),
                        })?;
                        Ok(v * si / sb)
                    })
                    .collect()
            })
            .collect()
    }

    /// Scale `Φ_n` (`n_m` columns of length `n_i`) to `n_i × n_m` row-major rows in preset units.
    fn scale_phi_n(&self, out: &CmsResult) -> Result<Vec<Vec<f64>>> {
        out.interior_dof_info
            .iter()
            .enumerate()
            .map(|(i, idof)| {
                let si = self.dof_scale(idof);
                out.normal_modes
                    .iter()
                    .map(|col| {
                        let v = col.get(i).copied().ok_or_else(|| EngineError::Internal {
                            command: "solve.cms".into(),
                            message: format!("phi_n row {i} out of bounds (column length {})", col.len()),
                        })?;
                        Ok(v * si / self.modal_coord)
                    })
                    .collect()
            })
            .collect()
    }

    fn mode_list_in_preset(&self, modes: &[fieldcraft_solver::CmsMode]) -> Result<Vec<Value>> {
        modes
            .iter()
            .enumerate()
            .map(|(i, m)| {
                let eig = self
                    .sys
                    .express(Quantity::Eigenvalue, m.eigenvalue)
                    .map_err(|e| EngineError::Params(format!("eigenvalue conversion failed: {e}")))?;
                let freq = self
                    .sys
                    .express(Quantity::Frequency, m.frequency)
                    .map_err(|e| EngineError::Params(format!("frequency conversion failed: {e}")))?;
                Ok(json!({ "mode": i + 1, "eigenvalue": eig, "frequency": freq }))
            })
            .collect()
    }
}

fn mode_list_si(modes: &[fieldcraft_solver::CmsMode]) -> Vec<Value> {
    modes.iter().enumerate().map(|(i, m)| json!({ "mode": i + 1, "eigenvalue": m.eigenvalue, "frequency": m.frequency })).collect()
}

fn run_cms(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    // Validate required `boundary` first so form-default checks get ProblemKind::Required at `boundary`.
    if p.get("boundary").is_none_or(Value::is_null) {
        return Err(EngineError::param("boundary", ProblemKind::Required));
    }
    let boundary: Vec<Target> = req(p, "boundary")?;
    if boundary.len() > MAX_BOUNDARY_TARGETS {
        return Err(EngineError::invalid(
            "boundary",
            format!("at most {MAX_BOUNDARY_TARGETS} boundary targets are allowed (got {})", boundary.len()),
        ));
    }
    let boundary_dofs = opt_non_null::<Dofs>(p, "boundary_dofs")?;
    let modes = opt_non_null::<usize>(p, "modes")?.unwrap_or(DEFAULT_CMS_MODES);
    if modes > MAX_CMS_MODES {
        return Err(EngineError::invalid("modes", format!("must be between 0 and {MAX_CMS_MODES}")));
    }
    let max_hz = opt_non_null::<f64>(p, "max_hz")?;
    let step = opt_non_null::<String>(p, "step")?;
    let boundary_conditions = opt_non_null::<Vec<String>>(p, "boundary_conditions")?.unwrap_or_default();
    let loads = opt_non_null::<Vec<String>>(p, "loads")?.unwrap_or_default();
    let mass = opt_non_null::<MassKind>(p, "mass")?.unwrap_or_default();
    let check_modes = opt_non_null::<usize>(p, "check_modes")?.unwrap_or(0);
    if check_modes > MAX_DENSE_EIGEN_DOFS {
        return Err(EngineError::invalid("check_modes", format!("must be between 0 and {MAX_DENSE_EIGEN_DOFS}")));
    }
    let include_matrices = opt_non_null::<bool>(p, "include_matrices")?.unwrap_or(false);
    let include_recovery = opt_non_null::<bool>(p, "include_recovery")?.unwrap_or(false);
    let export_path = match p.get("export") {
        None | Some(Value::Null) => None,
        Some(_) => Some(super::file_param(s, p, "export", Access::Write)?),
    };
    if include_recovery && export_path.is_none() {
        return Err(EngineError::Params("`include_recovery` applies only when `export` is given".into()));
    }
    let limits = super::solve::limits(s, p)?;
    let n_threads = super::solve::threads(s, p)?;

    let input = CmsInput { boundary, boundary_dofs, modes, max_hz, step, boundary_conditions, loads, mass, check_modes };
    let preset = s.units().preset();
    let scaling = PresetScaling::new(preset)?;

    let model = &s.model;
    let out = super::solve::with_threads(n_threads, || solve_cms(model, &input, &limits))?;

    if include_matrices && out.reduced_dofs > MAX_REPLY_MATRIX_DOFS {
        return Err(EngineError::invalid(
            "include_matrices",
            format!(
                "reduced system has {} DOFs, exceeding the inline reply cap of {MAX_REPLY_MATRIX_DOFS}; omit `include_matrices` and use `export` to write larger matrices to JSON",
                out.reduced_dofs
            ),
        ));
    }

    let need_scaled_matrices = include_matrices || export_path.is_some();
    let scaled_k = if need_scaled_matrices { Some(scaling.scale_k_reduced(&out)?) } else { None };
    let scaled_m = if need_scaled_matrices { Some(scaling.scale_m_reduced(&out)?) } else { None };
    let scaled_load = if need_scaled_matrices && !out.reduced_load.is_empty() { Some(scaling.scale_reduced_load(&out)?) } else { None };
    // Express every field of `static_recovery` in the bare consistent preset so `matrix_unit_system`
    // holds across the whole block even when the session overrides display length units.
    let scaled_recovery = if let Some(ref rec) = out.static_recovery {
        let max_disp =
            scaling.sys.express(Quantity::Length, rec.max_displacement).map_err(|e| EngineError::Params(format!("length conversion failed: {e}")))?;
        let max_obj = rec.max_displacement_node.map_or(Value::Null, |node| json!({ "node": node, "value": max_disp }));
        let boundary_disps = scaling.scale_boundary_displacements(&out, &rec.boundary_displacements)?;
        Some((max_obj, boundary_disps, rec.relative_residual))
    } else {
        None
    };

    if let Some(ref path) = export_path {
        let mut doc = Map::new();
        doc.insert("schema".into(), json!("fieldcraft.cms/1"));
        doc.insert("unit_system".into(), json!(scaling.preset.label()));
        doc.insert("mass".into(), json!(mass));
        doc.insert("boundary_dofs".into(), json!(out.boundary_dofs));
        doc.insert("boundary_dof_count".into(), json!(out.boundary_dofs.len()));
        doc.insert("interior_dofs".into(), json!(out.interior_dofs));
        doc.insert("fixed_interface_mode_count".into(), json!(out.fixed_interface_modes.len()));
        doc.insert("reduced_dofs".into(), json!(out.reduced_dofs));
        doc.insert("fixed_interface_modes".into(), json!(scaling.mode_list_in_preset(&out.fixed_interface_modes)?));
        if !out.reduced_modes.is_empty() {
            doc.insert("reduced_modes".into(), json!(scaling.mode_list_in_preset(&out.reduced_modes)?));
        }
        if let Some(ref k) = scaled_k {
            doc.insert("k_reduced".into(), json!(k));
        }
        if let Some(ref m) = scaled_m {
            doc.insert("m_reduced".into(), json!(m));
        }
        if let Some(ref f_r) = scaled_load {
            doc.insert("reduced_load".into(), json!(f_r));
        }
        if let Some((ref max_obj, ref boundary_disps, rel_res)) = scaled_recovery {
            doc.insert(
                "static_recovery".into(),
                json!({
                    "max_displacement": max_obj,
                    "boundary_displacements": boundary_disps,
                    "relative_residual": rel_res,
                }),
            );
        }
        if include_recovery {
            doc.insert("interior_dof_info".into(), json!(out.interior_dof_info));
            doc.insert("phi_c".into(), json!(scaling.scale_phi_c(&out)?));
            doc.insert("phi_n".into(), json!(scaling.scale_phi_n(&out)?));
        }
        doc.insert("diagnostics".into(), json!(out.diagnostics));
        doc.insert("stats".into(), json!(out.stats));
        doc.insert("warnings".into(), json!(out.warnings));

        let bytes = serde_json::to_vec_pretty(&Value::Object(doc)).map_err(|e| EngineError::Params(format!("JSON export failed: {e}")))?;
        fieldcraft_io::fs::write_output(Path::new(path), &bytes)?;
    }

    let mut reply = Map::new();
    reply.insert("boundary_dofs".into(), json!(out.boundary_dofs));
    reply.insert("boundary_dof_count".into(), json!(out.boundary_dofs.len()));
    reply.insert("interior_dofs".into(), json!(out.interior_dofs));
    reply.insert("fixed_interface_mode_count".into(), json!(out.fixed_interface_modes.len()));
    reply.insert("reduced_dofs".into(), json!(out.reduced_dofs));
    reply.insert("fixed_interface_modes".into(), json!(mode_list_si(&out.fixed_interface_modes)));
    reply.insert("reduced_modes".into(), json!(mode_list_si(&out.reduced_modes)));
    reply.insert("diagnostics".into(), json!(out.diagnostics));
    reply.insert("stats".into(), json!(out.stats));
    reply.insert("warnings".into(), json!(out.warnings));
    if let Some((max_obj, boundary_disps, rel_res)) = scaled_recovery {
        reply.insert(
            "static_recovery".into(),
            json!({
                "max_displacement": max_obj,
                "boundary_displacements": boundary_disps,
                "relative_residual": rel_res,
                "matrix_unit_system": scaling.preset.label(),
            }),
        );
    }
    if include_matrices {
        reply.insert("matrix_unit_system".into(), json!(scaling.preset.label()));
        if let Some(k) = scaled_k {
            reply.insert("k_reduced".into(), json!(k));
        }
        if let Some(m) = scaled_m {
            reply.insert("m_reduced".into(), json!(m));
        }
        if let Some(f_r) = scaled_load {
            reply.insert("reduced_load".into(), json!(f_r));
        }
    }
    if let Some(path) = export_path {
        reply.insert("export".into(), json!(path));
    }

    Ok(Value::Object(reply))
}

#[cfg(test)]
mod tests {
    use super::*;

    struct TempDir(std::path::PathBuf);

    impl TempDir {
        fn new(tag: &str) -> TempDir {
            let dir = std::env::temp_dir().join(format!("fieldcraft-cms-{tag}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            TempDir(dir)
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn cantilever_session() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let elems = 16usize;
        let length = 10.0;
        let mut nodes = Vec::new();
        for i in 0..=elems {
            let label = (i + 1) as u32;
            s.execute("mesh.node.add", &json!({"label": label, "xyz": [length * i as f64 / elems as f64, 0.0, 0.0]})).unwrap();
            nodes.push(label);
        }
        let mut elem_labels = Vec::new();
        for i in 0..elems {
            let e = (i + 1) as u32;
            s.execute("mesh.element.add", &json!({"label": e, "kind": "beam2", "nodes": [e, e + 1]})).unwrap();
            elem_labels.push(e);
        }
        s.execute("model.set.create", &json!({"name": "all_elems", "elements": elem_labels})).unwrap();
        s.execute("model.set.create", &json!({"name": "all_nodes", "nodes": nodes})).unwrap();
        s.execute("model.set.create", &json!({"name": "root", "nodes": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip", "nodes": [elems as u32 + 1]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}, "density": 7850.0}),
        )
        .unwrap();
        s.execute(
            "model.section.create",
            &json!({
                "name": "beam",
                "set": "all_elems",
                "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 0.2, "height": 0.2}, "orientation": [0.0, 0.0, 1.0]},
                "formulation": {"beam_theory": "euler_bernoulli"}
            }),
        )
        .unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "clamp", "type": "fixed", "target": {"set": "root"}})).unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "xy", "type": "displacement", "target": {"set": "all_nodes"}, "values": [0.0, null, 0.0, 0.0, 0.0, null]}),
        )
        .unwrap();
        s.execute(
            "model.load.create",
            &json!({"name": "tip_shear", "type": "force", "target": {"set": "tip"}, "vector": [0.0, 1000.0, 0.0], "distribution": "total"}),
        )
        .unwrap();
        s
    }

    #[test]
    fn solve_cms_cantilever_matches_exact_stiffness_modes_and_static_recovery() {
        let mut s = cantilever_session();
        let r = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 4,
                    "boundary_conditions": ["clamp", "xy"],
                    "loads": ["tip_shear"],
                    "check_modes": 4,
                    "include_matrices": true
                }),
            )
            .unwrap();

        assert_eq!(r["boundary_dof_count"], 2);
        assert_eq!(r["interior_dofs"], 30);
        assert_eq!(r["fixed_interface_mode_count"], 4);
        assert_eq!(r["reduced_dofs"], 6);
        assert_eq!(r["matrix_unit_system"], "m-kg-s-N-Pa");

        // Exact K_bb^s = [[336000, -1680000], [-1680000, 11200000]].
        let k00 = r["k_reduced"][0][0].as_f64().unwrap();
        let k01 = r["k_reduced"][0][1].as_f64().unwrap();
        let k11 = r["k_reduced"][1][1].as_f64().unwrap();
        assert!((k00 - 336_000.0).abs() / 336_000.0 < 1e-10, "k00={k00}");
        assert!((k01 + 1_680_000.0).abs() / 1_680_000.0 < 1e-10, "k01={k01}");
        assert!((k11 - 11_200_000.0).abs() / 11_200_000.0 < 1e-10, "k11={k11}");

        // Mode 1 frequency ~ 1.671033 Hz.
        let f1 = r["reduced_modes"][0]["frequency"].as_f64().unwrap();
        assert!((f1 - 1.671_033_188_888_161).abs() / 1.671_033_188_888_161 < 1e-4, "f1={f1}");

        // Exact tip static deflection w = 1/84 m.
        let w = r["static_recovery"]["max_displacement"]["value"].as_f64().unwrap();
        let w_exact = 1.0 / 84.0;
        assert!((w - w_exact).abs() / w_exact < 1e-10, "w={w} vs {w_exact}");
        assert!(r["static_recovery"]["relative_residual"].as_f64().unwrap() < 1e-10);
    }

    #[test]
    fn solve_cms_unit_presets_preserve_physical_scaling() {
        let mut s = cantilever_session();
        let si = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 2,
                    "boundary_conditions": ["clamp", "xy"],
                    "loads": ["tip_shear"],
                    "check_modes": 2,
                    "include_matrices": true
                }),
            )
            .unwrap();
        let k00_si = si["k_reduced"][0][0].as_f64().unwrap();
        let k01_si = si["k_reduced"][0][1].as_f64().unwrap();
        let k11_si = si["k_reduced"][1][1].as_f64().unwrap();
        let m00_si = si["m_reduced"][0][0].as_f64().unwrap();
        let f1_si = si["reduced_modes"][0]["frequency"].as_f64().unwrap();
        let w_si = si["static_recovery"]["max_displacement"]["value"].as_f64().unwrap();

        // Switch display system to mm-t-s-N-MPa: K_tt (N/mm) = 1e-3 * K_SI, K_tr (N) = 1 * K_SI,
        // K_rr (N*mm) = 1e3 * K_SI, M_tt (t) = 1e-3 * M_SI, frequency (Hz) unchanged, w (mm) = 1e3 * w_SI.
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let mm = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 2,
                    "boundary_conditions": ["clamp", "xy"],
                    "loads": ["tip_shear"],
                    "check_modes": 2,
                    "include_matrices": true
                }),
            )
            .unwrap();
        assert_eq!(mm["matrix_unit_system"], "mm-t-s-N-MPa");
        assert!((mm["k_reduced"][0][0].as_f64().unwrap() - k00_si * 1e-3).abs() / (k00_si * 1e-3) < 1e-12);
        assert!((mm["k_reduced"][0][1].as_f64().unwrap() - k01_si).abs() / k01_si.abs() < 1e-12);
        assert!((mm["k_reduced"][1][1].as_f64().unwrap() - k11_si * 1e3).abs() / (k11_si * 1e3) < 1e-12);
        assert!((mm["m_reduced"][0][0].as_f64().unwrap() - m00_si * 1e-3).abs() / (m00_si * 1e-3) < 1e-12);
        assert!((mm["reduced_modes"][0]["frequency"].as_f64().unwrap() - f1_si).abs() / f1_si < 1e-12);
        assert!((mm["static_recovery"]["max_displacement"]["value"].as_f64().unwrap() - w_si * 1e3).abs() / (w_si * 1e3) < 1e-12);

        // A display length override must not make static_recovery.max_displacement disagree with
        // boundary_displacements: both carry the bare preset named by matrix_unit_system.
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa", "overrides": {"length": "m"}})).unwrap();
        let overridden = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 2,
                    "boundary_conditions": ["clamp", "xy"],
                    "loads": ["tip_shear"],
                    "check_modes": 2
                }),
            )
            .unwrap();
        assert_eq!(overridden["static_recovery"]["matrix_unit_system"], "mm-t-s-N-MPa");
        let max_ov = overridden["static_recovery"]["max_displacement"]["value"].as_f64().unwrap();
        let tip_ov = overridden["static_recovery"]["boundary_displacements"][0].as_f64().unwrap();
        assert!((max_ov - w_si * 1e3).abs() / (w_si * 1e3) < 1e-12, "max_ov={max_ov} vs {}", w_si * 1e3);
        assert!((tip_ov - w_si * 1e3).abs() / (w_si * 1e3) < 1e-12, "tip_ov={tip_ov} vs {}", w_si * 1e3);

        // Switch to mm-kg-ms-kN-GPa: frequency is in kHz (1e-3 * Hz) and M_mm diagonal remains 1.0.
        s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa"})).unwrap();
        let ms = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 2,
                    "boundary_conditions": ["clamp", "xy"],
                    "check_modes": 2,
                    "include_matrices": true
                }),
            )
            .unwrap();
        assert_eq!(ms["matrix_unit_system"], "mm-kg-ms-kN-GPa");
        assert!((ms["reduced_modes"][0]["frequency"].as_f64().unwrap() - f1_si * 1e-3).abs() / (f1_si * 1e-3) < 1e-12);
        assert!((ms["m_reduced"][2][2].as_f64().unwrap() - 1.0).abs() < 1e-15);
    }

    #[test]
    fn solve_cms_exports_schema_and_respects_file_confinement() {
        let dir = TempDir::new("export");
        let allowed = dir.0.join("allowed");
        let outside = dir.0.join("outside");
        std::fs::create_dir_all(&allowed).unwrap();
        std::fs::create_dir_all(&outside).unwrap();

        let out_file = allowed.join("beam.cms.json");
        let mut s = cantilever_session();
        s.file_access = fieldcraft_io::roots::Roots::new(Some(&allowed), Some(&allowed)).unwrap();

        let r = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 2,
                    "boundary_conditions": ["clamp", "xy"],
                    "check_modes": 2,
                    "include_recovery": true,
                    "export": out_file.to_str().unwrap()
                }),
            )
            .unwrap();
        assert!(r.get("k_reduced").is_none(), "compact reply omits matrices unless include_matrices is true");
        assert!(out_file.exists());

        let exported: Value = serde_json::from_str(&std::fs::read_to_string(&out_file).unwrap()).unwrap();
        assert_eq!(exported["schema"], "fieldcraft.cms/1");
        assert_eq!(exported["unit_system"], "m-kg-s-N-Pa");
        assert_eq!(exported["k_reduced"].as_array().unwrap().len(), 4);
        assert_eq!(exported["phi_c"].as_array().unwrap().len(), 30);
        assert_eq!(exported["phi_c"][0].as_array().unwrap().len(), 2);
        assert_eq!(exported["phi_n"].as_array().unwrap().len(), 30);
        assert_eq!(exported["phi_n"][0].as_array().unwrap().len(), 2);

        // Export outside allowed write root must be refused.
        let blocked = outside.join("escape.cms.json");
        let err = s
            .execute(
                "solve.cms",
                &json!({
                    "boundary": [{"set": "tip"}],
                    "modes": 1,
                    "boundary_conditions": ["clamp", "xy"],
                    "export": blocked.to_str().unwrap()
                }),
            )
            .unwrap_err();
        assert!(err.to_string().contains("outside"), "{err}");
        assert!(!blocked.exists());
    }

    #[test]
    fn hostile_cms_params_never_panic() {
        let mut s = cantilever_session();
        for bad in [
            json!({}),
            json!({"boundary": []}),
            json!({"boundary": [{"set": "missing"}]}),
            json!({"boundary": [{"set": "tip"}], "boundary_dofs": []}),
            json!({"boundary": [{"set": "tip"}], "modes": -1}),
            json!({"boundary": [{"set": "tip"}], "modes": 99_999}),
            json!({"boundary": [{"set": "tip"}], "max_hz": 0.0}),
            json!({"boundary": [{"set": "tip"}], "max_hz": -10.0}),
            json!({"boundary": [{"set": "tip"}], "check_modes": 10_000}),
            json!({"boundary": [{"set": "tip"}], "mass": "bogus"}),
            json!({"boundary": [{"set": "tip"}], "step": "None", "boundary_conditions": ["clamp"]}),
            json!({"boundary": [{"set": "tip"}], "boundary_conditions": ["clamp", "xy"], "max_result_values": 2}),
            json!({"boundary": [{"set": "tip"}], "boundary_conditions": ["clamp", "xy"], "threads": 0}),
            json!({"boundary": [{"set": "tip"}], "boundary_conditions": ["clamp", "xy"], "include_recovery": true}),
            json!({"boundary": vec![json!({"set": "tip"}); MAX_BOUNDARY_TARGETS + 1]}),
        ] {
            assert!(s.execute("solve.cms", &bad).is_err(), "expected error for {bad}");
        }
    }
}
