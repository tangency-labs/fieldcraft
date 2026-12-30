use std::fmt::Write as _;

use super::*;

/// Strict HTML5 text and attribute escaping (`&`, `<`, `>`, `"`, `'`).
pub(super) fn escape_html(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            other => out.push(other),
        }
    }
    out
}

/// Strict GFM Markdown table cell escaping (newlines, pipes, backslashes, and angle brackets).
pub(super) fn escape_md_cell(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut prev_space = false;
    for ch in s.chars() {
        match ch {
            '\r' | '\n' | '\t' => {
                if !prev_space {
                    out.push(' ');
                    prev_space = true;
                }
            }
            '\\' => {
                out.push_str("\\\\");
                prev_space = false;
            }
            '|' => {
                out.push_str("\\|");
                prev_space = false;
            }
            '<' => {
                out.push_str("&lt;");
                prev_space = false;
            }
            '>' => {
                out.push_str("&gt;");
                prev_space = false;
            }
            other => {
                out.push(other);
                prev_space = false;
            }
        }
    }
    out
}

/// Safe Markdown inline text (headings, list items, image alt text).
pub(super) fn escape_md_inline(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\r' | '\n' => out.push(' '),
            '\\' => out.push_str("\\\\"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '[' => out.push_str("\\["),
            ']' => out.push_str("\\]"),
            other => out.push(other),
        }
    }
    out
}

/// Percent-encode unsafe characters in Markdown image link destinations.
pub(super) fn encode_md_url(path: &str) -> String {
    let mut out = String::with_capacity(path.len());
    for b in path.bytes() {
        let safe = b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'/' | b':' | b'~');
        if safe {
            out.push(b as char);
        } else {
            let _ = write!(out, "%{b:02X}");
        }
    }
    out
}

pub(super) fn fmt_num(v: f64) -> String {
    format_number(v)
}

pub(super) fn fmt_vec3(v: [f64; 3]) -> String {
    format!("({}, {}, {})", fmt_num(v[0]), fmt_num(v[1]), fmt_num(v[2]))
}

pub(super) fn fmt_vec2(v: [f64; 2]) -> String {
    format!("({}, {})", fmt_num(v[0]), fmt_num(v[1]))
}

pub(super) fn format_extreme_value(val: ExtremeValue, unit: Option<&str>) -> String {
    match (val, unit) {
        (ExtremeValue::Infinity, _) => "infinity".to_string(),
        (ExtremeValue::Finite(v), Some(u)) if !u.is_empty() && u != "1" => format!("{} {u}", fmt_num(v)),
        (ExtremeValue::Finite(v), _) => fmt_num(v),
    }
}

pub(super) fn format_location_tags(loc: &LocatedExtreme) -> String {
    let mut parts = Vec::new();
    if let Some(b) = &loc.body {
        if loc.bodies.len() > 1 {
            parts.push(format!("bodies: {}", loc.bodies.join(", ")));
        } else {
            parts.push(format!("body: {b}"));
        }
    }
    if !loc.faces.is_empty() {
        parts.push(format!("faces: {}", loc.faces.join(", ")));
    }
    if !loc.elements.is_empty() {
        let shown_el: Vec<String> = loc.elements.iter().take(4).map(u32::to_string).collect();
        let more = if loc.element_count > 4 { format!(" (+{})", loc.element_count - 4) } else { String::new() };
        parts.push(format!("el: {}{more}", shown_el.join(", ")));
    }
    if let Some(m) = loc.mode {
        parts.push(format!("mode {m}"));
    }
    if let Some(k) = loc.frame {
        parts.push(format!("frame {k}"));
    }
    if parts.is_empty() { "—".to_string() } else { parts.join("; ") }
}

// ---- Renderers ----

pub(super) fn render_json(data: &ReportData) -> Result<String> {
    let mut text = serde_json::to_string_pretty(data)
        .map_err(|e| EngineError::Internal { command: "results.report".into(), message: format!("failed to serialize JSON report: {e}") })?;
    text.push('\n');
    Ok(text)
}

pub(super) fn render_markdown(data: &ReportData) -> String {
    let mut out = String::with_capacity(8192);
    let _ = writeln!(out, "# {}", escape_md_inline(&data.metadata.title));
    let _ = writeln!(out);
    let _ = writeln!(out, "> {}", escape_md_inline(&data.metadata.generation_note));
    let _ = writeln!(out);

    // 1. Metadata & provenance
    let _ = writeln!(out, "## 1. Metadata & Provenance");
    let _ = writeln!(out);
    let _ = writeln!(out, "| Property | Value |");
    let _ = writeln!(out, "|---|---|");
    let _ = writeln!(out, "| FieldCraft version | `{}` |", escape_md_cell(&data.metadata.fieldcraft_version));
    let _ = writeln!(out, "| Unit system | `{}` |", escape_md_cell(&data.metadata.unit_system));
    let _ = writeln!(out, "| Model revision | {} |", data.metadata.model_revision);
    if let Some(mp) = &data.metadata.model_path {
        let _ = writeln!(out, "| Model path | `{}` |", escape_md_cell(mp));
    }
    if let Some(sample) = &data.metadata.sample {
        let _ = writeln!(out, "| Sample | `{}` |", escape_md_cell(sample));
    }
    if let Some(design) = &data.metadata.geometry.design {
        let _ = writeln!(out, "| CAD design | `{}` (SHA-256 `{}`) |", escape_md_cell(&design.path), escape_md_cell(&design.sha256));
    }
    for (i, mesh_src) in data.metadata.geometry.meshes.iter().enumerate() {
        let _ = writeln!(out, "| Imported mesh {} | `{}` (SHA-256 `{}`) |", i + 1, escape_md_cell(&mesh_src.path), escape_md_cell(&mesh_src.sha256));
    }
    let _ = writeln!(out);

    if !data.warnings.is_empty() {
        let _ = writeln!(out, "### Report Warnings");
        let _ = writeln!(out);
        for w in &data.warnings {
            let _ = writeln!(out, "- {}", escape_md_inline(w));
        }
        let _ = writeln!(out);
    }

    // 2. Model Summary
    let _ = writeln!(out, "## 2. Model Summary");
    let _ = writeln!(out);
    let _ = writeln!(out, "- **Nodes:** {}", data.model.nodes);
    let _ = writeln!(out, "- **Elements:** {}", data.model.elements);
    if let Some(bb) = &data.model.bounding_box {
        let _ = writeln!(
            out,
            "- **Bounding box [{}]:** min {}, max {}, size {}",
            escape_md_inline(&bb.unit),
            fmt_vec3(bb.min),
            fmt_vec3(bb.max),
            fmt_vec3(bb.size)
        );
    }
    let _ = writeln!(
        out,
        "- **Model check:** {} ({} errors, {} warnings)",
        if data.model.check.ready { "ready" } else { "not ready" },
        data.model.check.errors,
        data.model.check.warnings
    );
    let _ = writeln!(out);

    if !data.model.element_counts.is_empty() {
        let _ = writeln!(out, "### Element Counts");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Element Kind | Count |");
        let _ = writeln!(out, "|---|---:|");
        for ec in &data.model.element_counts {
            let _ = writeln!(out, "| `{}` | {} |", escape_md_cell(&ec.kind), ec.count);
        }
        let _ = writeln!(out);
    }

    if !data.model.check.diagnostics.is_empty() {
        let _ = writeln!(out, "### Model Check Diagnostics");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Severity | Subject | Message |");
        let _ = writeln!(out, "|---|---|---|");
        for d in &data.model.check.diagnostics {
            let _ = writeln!(out, "| {} | {} | {} |", escape_md_cell(&d.severity), escape_md_cell(&d.subject), escape_md_cell(&d.message));
        }
        let _ = writeln!(out);
    }

    if !data.model.materials.is_empty() {
        let _ = writeln!(out, "### Materials");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Name | Properties |");
        let _ = writeln!(out, "|---|---|");
        for m in &data.model.materials {
            let _ = writeln!(out, "| `{}` | {} |", escape_md_cell(&m.name), escape_md_cell(&m.summary));
        }
        let _ = writeln!(out);
    }

    if !data.model.sections.is_empty() {
        let _ = writeln!(out, "### Sections");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Name | Set | Material | Kind | Formulation | Details |");
        let _ = writeln!(out, "|---|---|---|---|---|---|");
        for sec in &data.model.sections {
            let _ = writeln!(
                out,
                "| `{}` | `{}` | `{}` | {} | {} | {} |",
                escape_md_cell(&sec.name),
                escape_md_cell(&sec.set),
                escape_md_cell(&sec.material),
                escape_md_cell(&sec.kind),
                escape_md_cell(&sec.formulation),
                escape_md_cell(&sec.details)
            );
        }
        let _ = writeln!(out);
    }

    if !data.model.boundary_conditions.is_empty() {
        let _ = writeln!(out, "### Boundary Conditions");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Name | Kind | Target | Amplitude | Details |");
        let _ = writeln!(out, "|---|---|---|---|---|");
        for bc in &data.model.boundary_conditions {
            let amp = bc.amplitude.as_deref().unwrap_or("—");
            let _ = writeln!(
                out,
                "| `{}` | {} | {} | {} | {} |",
                escape_md_cell(&bc.name),
                escape_md_cell(&bc.kind),
                escape_md_cell(&bc.target),
                escape_md_cell(amp),
                escape_md_cell(&bc.details)
            );
        }
        let _ = writeln!(out);
    }

    if !data.model.loads.is_empty() {
        let _ = writeln!(out, "### Loads");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Name | Kind | Target | Amplitude | Details |");
        let _ = writeln!(out, "|---|---|---|---|---|");
        for l in &data.model.loads {
            let amp = l.amplitude.as_deref().unwrap_or("—");
            let _ = writeln!(
                out,
                "| `{}` | {} | {} | {} | {} |",
                escape_md_cell(&l.name),
                escape_md_cell(&l.kind),
                escape_md_cell(&l.target),
                escape_md_cell(amp),
                escape_md_cell(&l.details)
            );
        }
        let _ = writeln!(out);
    }

    if !data.model.interactions.is_empty() {
        let _ = writeln!(out, "### Interactions & Discrete Elements");
        let _ = writeln!(out);
        let _ = writeln!(out, "| Category | Name | Details |");
        let _ = writeln!(out, "|---|---|---|");
        for inter in &data.model.interactions {
            let _ = writeln!(out, "| {} | `{}` | {} |", escape_md_cell(&inter.category), escape_md_cell(&inter.name), escape_md_cell(&inter.details));
        }
        let _ = writeln!(out);
    }

    // 3. Step Results
    let _ = writeln!(out, "## 3. Step Results");
    let _ = writeln!(out);
    for (idx, step) in data.steps.iter().enumerate() {
        let _ = writeln!(out, "### 3.{} Step `{}` ({})", idx + 1, escape_md_inline(&step.name), escape_md_inline(&step.procedure));
        let _ = writeln!(out);
        let _ = writeln!(out, "- **Procedure:** {}", escape_md_inline(&step.procedure_details));
        if !step.active_boundary_conditions.is_empty() {
            let _ = writeln!(out, "- **Active boundary conditions:** {}", escape_md_inline(&step.active_boundary_conditions.join(", ")));
        }
        if !step.active_loads.is_empty() {
            let _ = writeln!(out, "- **Active loads:** {}", escape_md_inline(&step.active_loads.join(", ")));
        }
        let stats_parts = format_solver_stats(&step.solver_stats);
        if !stats_parts.is_empty() {
            let _ = writeln!(out, "- **Solver statistics:** {}", escape_md_inline(&stats_parts.join(", ")));
        }
        let _ = writeln!(out);

        if !step.extremes.is_empty() {
            let _ = writeln!(out, "#### Field Extremes");
            let _ = writeln!(out);
            let _ = writeln!(out, "| Field | Scope | Maximum | Max Node & Location | Minimum | Min Node & Location | Mean |");
            let _ = writeln!(out, "|---|---|---|---|---|---|---|");
            for ext in &step.extremes {
                let scope = ext.set.as_deref().map_or_else(|| "whole model".to_string(), |s| format!("set `{s}`"));
                let unit = ext.units.value.as_deref();
                let max_val = format_extreme_value(ext.max.value, unit);
                let min_val = format_extreme_value(ext.min.value, unit);
                let mean_val = format_extreme_value(ext.mean, unit);
                let max_loc = format!("node {} @ {} [{}]; {}", ext.max.node, fmt_vec3(ext.max.xyz), ext.units.xyz, format_location_tags(&ext.max));
                let min_loc = format!("node {} @ {} [{}]; {}", ext.min.node, fmt_vec3(ext.min.xyz), ext.units.xyz, format_location_tags(&ext.min));
                let _ = writeln!(
                    out,
                    "| {} | {} | {} | {} | {} | {} | {} |",
                    escape_md_cell(&ext.field_title),
                    escape_md_cell(&scope),
                    escape_md_cell(&max_val),
                    escape_md_cell(&max_loc),
                    escape_md_cell(&min_val),
                    escape_md_cell(&min_loc),
                    escape_md_cell(&mean_val)
                );
            }
            let _ = writeln!(out);

            for ext in step.extremes.iter().filter(|e| !e.top_max.is_empty()) {
                let scope = ext.set.as_deref().map_or_else(|| "whole model".to_string(), |s| format!("set `{s}`"));
                let unit = ext.units.value.as_deref();
                let _ =
                    writeln!(out, "##### Top-{} Hotspots: {} ({})", ext.top_max.len(), escape_md_inline(&ext.field_title), escape_md_inline(&scope));
                let _ = writeln!(out);
                let _ = writeln!(out, "| Rank | Kind | Value | Node | Coordinates [{}] | Location |", escape_md_cell(&ext.units.xyz));
                let _ = writeln!(out, "|---:|---|---:|---:|---|---|");
                for (r, loc) in ext.top_max.iter().enumerate() {
                    let _ = writeln!(
                        out,
                        "| {} | max | {} | {} | {} | {} |",
                        r + 1,
                        escape_md_cell(&format_extreme_value(loc.value, unit)),
                        loc.node,
                        escape_md_cell(&fmt_vec3(loc.xyz)),
                        escape_md_cell(&format_location_tags(loc))
                    );
                }
                for (r, loc) in ext.top_min.iter().enumerate() {
                    let _ = writeln!(
                        out,
                        "| {} | min | {} | {} | {} | {} |",
                        r + 1,
                        escape_md_cell(&format_extreme_value(loc.value, unit)),
                        loc.node,
                        escape_md_cell(&fmt_vec3(loc.xyz)),
                        escape_md_cell(&format_location_tags(loc))
                    );
                }
                let _ = writeln!(out);
            }
        }

        if let Some(rx) = &step.reactions {
            let _ = writeln!(out, "#### Reactions & Equilibrium");
            let _ = writeln!(out);
            let m_head = rx.moment_unit.as_deref().map_or_else(|| "Moment".to_string(), |u| format!("Moment [{u}]"));
            let _ = writeln!(out, "| Set | Count | Force [{}] | {} |", escape_md_cell(&rx.force_unit), escape_md_cell(&m_head));
            let _ = writeln!(out, "|---|---:|---|---|");
            for row in &rx.sets {
                let count =
                    row.nodes.map(|n| format!("{n} nodes")).or_else(|| row.faces.map(|f| format!("{f} faces"))).unwrap_or_else(|| "—".to_string());
                let mom = row.moment.map(fmt_vec3).unwrap_or_else(|| "—".to_string());
                let _ = writeln!(
                    out,
                    "| `{}` | {} | {} | {} |",
                    escape_md_cell(&row.set),
                    escape_md_cell(&count),
                    escape_md_cell(&fmt_vec3(row.force)),
                    escape_md_cell(&mom)
                );
            }
            let total_count = rx
                .total
                .nodes
                .map(|n| format!("{n} nodes"))
                .or_else(|| rx.total.faces.map(|f| format!("{f} faces")))
                .unwrap_or_else(|| "—".to_string());
            let total_mom = rx.total.moment.map(fmt_vec3).unwrap_or_else(|| "—".to_string());
            let _ = writeln!(
                out,
                "| **Total (nodal/face)** | {} | {} | {} |",
                escape_md_cell(&total_count),
                escape_md_cell(&fmt_vec3(rx.total.force)),
                escape_md_cell(&total_mom)
            );
            let _ = writeln!(out, "| **Reaction total** | — | {} | — |", escape_md_cell(&fmt_vec3(rx.reaction_total)));
            let _ = writeln!(out, "| **Applied total** | — | {} | — |", escape_md_cell(&fmt_vec3(rx.applied_total)));
            if let Some(imb) = rx.imbalance {
                let _ = writeln!(out, "| **Imbalance (F_app + R)** | — | {} | — |", escape_md_cell(&fmt_vec3(imb)));
            }
            let _ = writeln!(out);
            let status = match rx.balanced {
                Some(true) => "balanced",
                Some(false) => "unbalanced",
                None => "unavailable",
            };
            if let Some(rel) = rx.relative_imbalance {
                let _ = writeln!(out, "- **Equilibrium:** {status} (relative imbalance = {})", fmt_num(rel));
            } else {
                let _ = writeln!(out, "- **Equilibrium:** {status}");
            }
            if let Some(note) = &rx.note {
                let _ = writeln!(out, "- **Note:** {}", escape_md_inline(note));
            }
            let _ = writeln!(out);
        }

        if let Some(nl) = &step.nonlinear {
            let _ = writeln!(out, "#### Nonlinear Convergence");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "- Increments: {} converged / {} total ({} cutbacks), {} Newton iterations, {} stored frames, {} critical points",
                nl.increments_converged, nl.increments_total, nl.cutbacks, nl.newton_iterations, nl.frames, nl.critical_points
            );
            if let Some(lf) = nl.final_load_factor {
                let _ = writeln!(out, "- Final load factor: {}", fmt_num(lf));
            }
            if !nl.contacts.is_empty() {
                let _ = writeln!(out);
                let _ = writeln!(out, "| Contact | Force | Normal Force | Max Penetration | Augmentations |");
                let _ = writeln!(out, "|---|---|---|---|---:|");
                for c in &nl.contacts {
                    let _ = writeln!(
                        out,
                        "| `{}` | {} {} | {} {} | {} {} | {} |",
                        escape_md_cell(&c.name),
                        escape_md_cell(&fmt_vec3(c.force)),
                        escape_md_cell(&c.force_unit),
                        fmt_num(c.normal_force),
                        escape_md_cell(&c.force_unit),
                        fmt_num(c.max_penetration),
                        escape_md_cell(&c.length_unit),
                        c.augmentations
                    );
                }
            }
            let _ = writeln!(out);
        }

        if let Some(m) = &step.modal {
            let _ = writeln!(out, "#### Natural Frequencies & Effective Modal Mass");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "- **Total mass:** {} {} (center of mass {} {})",
                fmt_num(m.total_mass),
                escape_md_inline(&m.mass_unit),
                fmt_vec3(m.center_of_mass),
                escape_md_inline(&m.length_unit)
            );
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "| Mode | Frequency [{}] | M_eff X (%) | M_eff Y (%) | M_eff Z (%) | M_eff RX (%) | M_eff RY (%) | M_eff RZ (%) |",
                escape_md_cell(&m.frequency_unit)
            );
            let _ = writeln!(out, "|---:|---:|---:|---:|---:|---:|---:|---:|");
            for mode in &m.modes {
                let e = mode.effective_mass_pct;
                let _ = writeln!(
                    out,
                    "| {} | {} | {} | {} | {} | {} | {} | {} |",
                    mode.mode,
                    fmt_num(mode.frequency),
                    fmt_num(e[0]),
                    fmt_num(e[1]),
                    fmt_num(e[2]),
                    fmt_num(e[3]),
                    fmt_num(e[4]),
                    fmt_num(e[5])
                );
            }
            let c = m.cumulative_mass_pct;
            let _ = writeln!(
                out,
                "| **Cumulative** | — | **{}** | **{}** | **{}** | **{}** | **{}** | **{}** |",
                fmt_num(c[0]),
                fmt_num(c[1]),
                fmt_num(c[2]),
                fmt_num(c[3]),
                fmt_num(c[4]),
                fmt_num(c[5])
            );
            let _ = writeln!(out);
        }

        if let Some(b) = &step.buckling {
            let _ = writeln!(out, "#### Linear Buckling Load Factors");
            let _ = writeln!(out);
            let _ = writeln!(out, "| Mode | Load Factor (lambda) |");
            let _ = writeln!(out, "|---:|---:|");
            for mode in &b.modes {
                let _ = writeln!(out, "| {} | {} |", mode.mode, fmt_num(mode.load_factor));
            }
            if !b.negative_load_factors.is_empty() {
                let negs: Vec<String> = b.negative_load_factors.iter().map(|&v| fmt_num(v)).collect();
                let _ = writeln!(out);
                let _ = writeln!(out, "- Converged negative load factors: {}", negs.join(", "));
            }
            let _ = writeln!(out);
        }

        if let Some(h) = &step.heat {
            let _ = writeln!(out, "#### Heat Balance");
            let _ = writeln!(out);
            let _ = writeln!(out, "| Source | Type | Heat Flow [{}] |", escape_md_cell(&h.power_unit));
            let _ = writeln!(out, "|---|---|---:|");
            for l in &h.loads {
                let _ = writeln!(out, "| `{}` | {} | {} |", escape_md_cell(&l.name), escape_md_cell(&l.kind), fmt_num(l.heat));
            }
            let _ = writeln!(out, "| **Applied total** | — | {} |", fmt_num(h.applied_total));
            let _ = writeln!(out, "| **Reactions (prescribed T)** | — | {} |", fmt_num(h.reaction_total));
            let _ = writeln!(out, "| **Imbalance** | — | {} |", fmt_num(h.imbalance));
            let _ = writeln!(out);
            if let Some(bal) = h.balanced {
                let _ = writeln!(
                    out,
                    "- **Steady heat balance:** {} (relative imbalance = {})",
                    if bal { "balanced" } else { "unbalanced" },
                    fmt_num(h.relative_imbalance)
                );
            } else if let Some(t) = h.end_time {
                let _ = writeln!(out, "- **Transient heat transfer:** {} frames up to {} {}", h.frames, fmt_num(t), escape_md_inline(&h.time_unit));
            }
            let _ = writeln!(out);
        }

        if let Some(d) = &step.dynamic_energy {
            let _ = writeln!(out, "#### Dynamic Energy Balance");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "- End time: {} {}, increments: {}, total mass: {} {}, completed: {}, eroded elements: {}",
                fmt_num(d.end_time),
                escape_md_inline(&d.time_unit),
                d.increments,
                fmt_num(d.total_mass),
                escape_md_inline(&d.mass_unit),
                d.completed,
                d.eroded_elements
            );
            let _ = writeln!(out);
            let _ = writeln!(out, "| Energy Term | Value [{}] |", escape_md_cell(&d.energy_unit));
            let _ = writeln!(out, "|---|---:|");
            let rows = [
                ("Initial kinetic", d.initial_kinetic),
                ("Kinetic", d.kinetic),
                ("Internal", d.internal),
                ("Hourglass", d.hourglass),
                ("Viscous / damping", d.viscous),
                ("External work", d.external),
                ("Constraint work", d.constraint),
                ("Contact", d.contact),
                ("Friction", d.friction),
                ("Plastic work", d.plastic),
                ("Eroded", d.eroded),
                ("Balance", d.balance),
            ];
            for (label, val) in rows {
                let _ = writeln!(out, "| {label} | {} |", fmt_num(val));
            }
            let _ = writeln!(out);
            let _ = writeln!(out, "- **Relative energy balance error:** {}", fmt_num(d.relative_error));
            let _ = writeln!(out);
        }

        if let Some(harm) = &step.harmonic {
            let _ = writeln!(out, "#### Harmonic Frequency Sweep");
            let _ = writeln!(out);
            let _ = writeln!(out, "- **Frequencies [{}]:** {} points", escape_md_inline(&harm.frequency_unit), harm.frames);
            if let (Some(lo), Some(hi)) = (harm.min_frequency, harm.max_frequency) {
                let _ = writeln!(out, "- **Range:** {} to {} {}", fmt_num(lo), fmt_num(hi), escape_md_inline(&harm.frequency_unit));
            }
            let _ = writeln!(out);
        }

        if let Some(cav) = &step.cavity {
            let _ = writeln!(out, "#### Cavity Modes");
            let _ = writeln!(out);
            let _ = writeln!(out, "| Mode | Frequency [{}] | Quality Factor Q |", escape_md_cell(&cav.frequency_unit));
            let _ = writeln!(out, "|---:|---:|---:|");
            for m in &cav.modes {
                let q = m.quality.map(fmt_num).unwrap_or_else(|| "—".to_string());
                let _ = writeln!(out, "| {} | {} | {} |", m.mode, fmt_num(m.frequency), escape_md_cell(&q));
            }
            let _ = writeln!(out);
        }

        if let Some(mag) = &step.magnetostatic
            && !mag.bodies.is_empty()
        {
            let _ = writeln!(out, "#### Magnetostatic Body Forces");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "| Body | Force [{}] | Torque [{}] |",
                escape_md_cell(&mag.force_per_length_unit),
                escape_md_cell(&mag.torque_per_length_unit)
            );
            let _ = writeln!(out, "|---|---|---:|");
            for b in &mag.bodies {
                let _ = writeln!(out, "| `{}` | {} | {} |", escape_md_cell(&b.name), escape_md_cell(&fmt_vec2(b.force)), fmt_num(b.torque));
            }
            let _ = writeln!(out);
        }

        if let Some(drv) = &step.driven {
            let _ = writeln!(out, "#### Driven Electromagnetic Summary");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "- Frequency points: {}, ports: {}, order: {}, far field: {}",
                drv.frequency_points,
                drv.ports.len(),
                drv.order,
                drv.has_far_field
            );
            if !drv.ports.is_empty() {
                let _ = writeln!(out);
                let _ = writeln!(
                    out,
                    "| Port | Mode | Size [{}] | Cutoff [{}] | Next Cutoff [{}] |",
                    escape_md_cell(&drv.length_unit),
                    escape_md_cell(&drv.frequency_unit),
                    escape_md_cell(&drv.frequency_unit)
                );
                let _ = writeln!(out, "|---:|---|---|---:|---:|");
                for port in &drv.ports {
                    let _ = writeln!(
                        out,
                        "| {} | {} | {} x {} | {} | {} |",
                        port.port,
                        escape_md_cell(&port.mode),
                        fmt_num(port.width),
                        fmt_num(port.height),
                        fmt_num(port.cutoff),
                        fmt_num(port.next_cutoff)
                    );
                }
            }
            let _ = writeln!(out);
        }

        if let Some(fl) = &step.fluid {
            let _ = writeln!(out, "#### Fluid Flow Summary (LBM)");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "- Cells: {} ({} fluid), steps: {}, dt: {} {}, end time: {} {}, U_ref: {} {}, Mach: {}, backend: {}",
                fl.cells,
                fl.fluid_cells,
                fl.steps,
                fmt_num(fl.time_step),
                escape_md_inline(&fl.time_unit),
                fmt_num(fl.end_time),
                escape_md_inline(&fl.time_unit),
                fmt_num(fl.velocity_scale),
                escape_md_inline(&fl.velocity_unit),
                fmt_num(fl.mach),
                escape_md_inline(&fl.backend)
            );
            if let Some(reason) = &fl.steady_reason {
                let _ = writeln!(out, "- Steady-state stop reason: `{}`", escape_md_inline(reason));
            }
            if !fl.components.is_empty() {
                let _ = writeln!(out);
                let _ = writeln!(
                    out,
                    "| Component | Peak [{}] | Limit [{}] | Margin | Status |",
                    escape_md_cell(&fl.temperature_unit),
                    escape_md_cell(&fl.temperature_unit)
                );
                let _ = writeln!(out, "|---|---:|---:|---:|---|");
                for c in &fl.components {
                    let peak = c.peak_temperature.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let lim = c.limit.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let mar = c.margin.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let status = match c.ok {
                        Some(true) => "ok",
                        Some(false) => "over limit",
                        None => "—",
                    };
                    let _ = writeln!(out, "| `{}` | {} | {} | {} | {} |", escape_md_cell(&c.body), peak, lim, mar, status);
                }
            }
            let _ = writeln!(out);
        }

        if let Some(fv) = &step.fluid_fv {
            let _ = writeln!(out, "#### Finite-Volume Fluid Summary");
            let _ = writeln!(out);
            let _ = writeln!(
                out,
                "- Cells: {}, steps: {}, dt: {} {}, Mach: {}, backend: {}, stop: {}",
                fv.cells,
                fv.steps,
                fmt_num(fv.time_step),
                escape_md_inline(&fv.time_unit),
                fmt_num(fv.mach),
                escape_md_inline(&fv.backend),
                escape_md_inline(&fv.stop_reason)
            );
            if !fv.groups.is_empty() {
                let _ = writeln!(out);
                let _ = writeln!(
                    out,
                    "| Wall Group | Final Force [{}] | Final Moment [{}] | C_d | C_l |",
                    escape_md_cell(&fv.force_unit),
                    escape_md_cell(&fv.moment_unit)
                );
                let _ = writeln!(out, "|---|---|---|---:|---:|");
                for g in &fv.groups {
                    let cd = g.c_d.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let cl = g.c_l.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let _ = writeln!(
                        out,
                        "| `{}` | {} | {} | {} | {} |",
                        escape_md_cell(&g.name),
                        escape_md_cell(&fmt_vec3(g.final_force)),
                        escape_md_cell(&fmt_vec3(g.final_moment)),
                        cd,
                        cl
                    );
                }
            }
            let _ = writeln!(out);
        }

        if !step.warnings.is_empty() {
            let _ = writeln!(out, "#### Step Warnings");
            let _ = writeln!(out);
            for w in &step.warnings {
                let _ = writeln!(out, "- {}", escape_md_inline(w));
            }
            let _ = writeln!(out);
        }
    }

    // 4. Figures
    if !data.images.is_empty() {
        let _ = writeln!(out, "## 4. Figures");
        let _ = writeln!(out);
        for img in &data.images {
            let alt = img.caption.as_deref().map_or_else(|| format!("Figure {}", img.index), |c| format!("Figure {}: {c}", img.index));
            let _ = writeln!(out, "![{}]({})", escape_md_inline(&alt), encode_md_url(&img.path));
            let _ = writeln!(out);
            if let Some(cap) = &img.caption {
                let _ = writeln!(out, "*Figure {}: {}*", img.index, escape_md_inline(cap));
            } else {
                let _ = writeln!(out, "*Figure {}*", img.index);
            }
            let _ = writeln!(out);
        }
    }

    out
}

pub(super) fn format_solver_stats(st: &SolverStats) -> Vec<String> {
    let mut parts = Vec::new();
    if let Some(v) = st.nodes {
        parts.push(format!("{v} result nodes"));
    }
    if let Some(v) = st.dofs {
        parts.push(format!("{v} DOFs"));
    }
    if let Some(v) = st.equations {
        parts.push(format!("{v} equations"));
    }
    if let Some(v) = st.factor_entries {
        parts.push(format!("{v} factor entries"));
    }
    if let Some(v) = st.lanczos_vectors
        && v > 0
    {
        parts.push(format!("{v} Lanczos vectors"));
    }
    if let Some(v) = st.increments {
        parts.push(format!("{v} increments"));
    }
    if let Some(v) = st.frames {
        parts.push(format!("{v} frames"));
    }
    if let Some(v) = st.cells {
        parts.push(format!("{v} cells"));
    }
    if let Some(v) = st.steps {
        parts.push(format!("{v} steps"));
    }
    if let Some(b) = &st.backend {
        parts.push(format!("backend: {b}"));
    }
    parts
}

pub(super) const REPORT_CSS: &str = r#"
:root { color-scheme: light; --bg: #ffffff; --fg: #1b2430; --muted: #536171; --border: #d7dee6; --tint: #f6f8fa; --accent: #3d2c7a; --ok: #1b6e3c; --warn: #9a5b00; --err: #b42318; }
* { box-sizing: border-box; }
body { margin: 0; padding: 2rem 1.5rem; font: 14px/1.55 -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; color: var(--fg); background: var(--bg); }
main { max-width: 1080px; margin: 0 auto; }
h1 { margin: 0 0 0.5rem; font-size: 1.8rem; color: var(--accent); border-bottom: 2px solid var(--accent); padding-bottom: 0.4rem; }
h2 { margin: 2rem 0 0.75rem; font-size: 1.3rem; border-bottom: 1px solid var(--border); padding-bottom: 0.25rem; }
h3 { margin: 1.4rem 0 0.5rem; font-size: 1.08rem; }
h4 { margin: 1.1rem 0 0.4rem; font-size: 0.98rem; color: var(--muted); }
p.note { margin: 0 0 1.25rem; color: var(--muted); font-size: 0.92rem; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 0.9em; background: var(--tint); padding: 0.1em 0.35em; border-radius: 3px; }
table { width: 100%; border-collapse: collapse; margin: 0.6rem 0 1.1rem; font-size: 0.92rem; }
th, td { border: 1px solid var(--border); padding: 0.4rem 0.6rem; text-align: left; vertical-align: top; }
th { background: var(--tint); font-weight: 600; }
td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; }
ul.meta-list { margin: 0.4rem 0 0.8rem; padding-left: 1.3rem; }
.badge { display: inline-block; padding: 0.1rem 0.45rem; border-radius: 3px; font-weight: 600; font-size: 0.85em; }
.badge-ok { background: #e7f6ec; color: var(--ok); }
.badge-warn { background: #fef3e0; color: var(--warn); }
.badge-err { background: #fdecec; color: var(--err); }
figure { margin: 1rem 0 1.5rem; padding: 0.75rem; border: 1px solid var(--border); border-radius: 4px; background: var(--tint); page-break-inside: avoid; }
figure img { display: block; max-width: 100%; height: auto; margin: 0 auto; background: #fff; }
figcaption { margin-top: 0.5rem; text-align: center; color: var(--muted); font-size: 0.9rem; }
section.step { border-top: 1px solid var(--border); padding-top: 0.5rem; margin-top: 1.25rem; }
@media print { body { padding: 0.5in; font-size: 10pt; } h2, h3 { page-break-after: avoid; } table, figure { page-break-inside: avoid; } }
"#;
