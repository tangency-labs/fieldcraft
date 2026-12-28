use std::fmt::Write as _;

use super::*;

pub(super) fn render_html(data: &ReportData, images: &[LoadedImage]) -> String {
    let mut out = String::with_capacity(12288);
    let _ = writeln!(out, "<!DOCTYPE html>");
    let _ = writeln!(out, "<html lang=\"en\">");
    let _ = writeln!(out, "<head>");
    let _ = writeln!(out, "<meta charset=\"utf-8\">");
    let _ = writeln!(out, "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">");
    let _ = writeln!(out, "<title>{}</title>", escape_html(&data.metadata.title));
    let _ = writeln!(out, "<style>{REPORT_CSS}</style>");
    let _ = writeln!(out, "</head>");
    let _ = writeln!(out, "<body>");
    let _ = writeln!(out, "<main>");
    let _ = writeln!(out, "<h1>{}</h1>", escape_html(&data.metadata.title));
    let _ = writeln!(out, "<p class=\"note\">{}</p>", escape_html(&data.metadata.generation_note));

    // 1. Metadata & provenance
    let _ = writeln!(out, "<section id=\"metadata\">");
    let _ = writeln!(out, "<h2>1. Metadata &amp; Provenance</h2>");
    let _ = writeln!(out, "<table><tbody>");
    let _ = writeln!(out, "<tr><th>FieldCraft version</th><td><code>{}</code></td></tr>", escape_html(&data.metadata.fieldcraft_version));
    let _ = writeln!(out, "<tr><th>Unit system</th><td><code>{}</code></td></tr>", escape_html(&data.metadata.unit_system));
    let _ = writeln!(out, "<tr><th>Model revision</th><td>{}</td></tr>", data.metadata.model_revision);
    if let Some(mp) = &data.metadata.model_path {
        let _ = writeln!(out, "<tr><th>Model path</th><td><code>{}</code></td></tr>", escape_html(mp));
    }
    if let Some(sample) = &data.metadata.sample {
        let _ = writeln!(out, "<tr><th>Sample</th><td><code>{}</code></td></tr>", escape_html(sample));
    }
    if let Some(design) = &data.metadata.geometry.design {
        let _ = writeln!(
            out,
            "<tr><th>CAD design</th><td><code>{}</code> (SHA-256 <code>{}</code>)</td></tr>",
            escape_html(&design.path),
            escape_html(&design.sha256)
        );
    }
    for (i, mesh_src) in data.metadata.geometry.meshes.iter().enumerate() {
        let _ = writeln!(
            out,
            "<tr><th>Imported mesh {}</th><td><code>{}</code> (SHA-256 <code>{}</code>)</td></tr>",
            i + 1,
            escape_html(&mesh_src.path),
            escape_html(&mesh_src.sha256)
        );
    }
    let _ = writeln!(out, "</tbody></table>");
    if !data.warnings.is_empty() {
        let _ = writeln!(out, "<h3>Report Warnings</h3><ul class=\"meta-list\">");
        for w in &data.warnings {
            let _ = writeln!(out, "<li>{}</li>", escape_html(w));
        }
        let _ = writeln!(out, "</ul>");
    }
    let _ = writeln!(out, "</section>");

    // 2. Model Summary
    let _ = writeln!(out, "<section id=\"model\">");
    let _ = writeln!(out, "<h2>2. Model Summary</h2>");
    let _ = writeln!(out, "<ul class=\"meta-list\">");
    let _ = writeln!(out, "<li><strong>Nodes:</strong> {}</li>", data.model.nodes);
    let _ = writeln!(out, "<li><strong>Elements:</strong> {}</li>", data.model.elements);
    if let Some(bb) = &data.model.bounding_box {
        let _ = writeln!(
            out,
            "<li><strong>Bounding box [{}]:</strong> min {}, max {}, size {}</li>",
            escape_html(&bb.unit),
            escape_html(&fmt_vec3(bb.min)),
            escape_html(&fmt_vec3(bb.max)),
            escape_html(&fmt_vec3(bb.size))
        );
    }
    let check_badge =
        if data.model.check.ready { "<span class=\"badge badge-ok\">ready</span>" } else { "<span class=\"badge badge-err\">not ready</span>" };
    let _ = writeln!(
        out,
        "<li><strong>Model check:</strong> {check_badge} ({} errors, {} warnings)</li>",
        data.model.check.errors, data.model.check.warnings
    );
    let _ = writeln!(out, "</ul>");

    if !data.model.element_counts.is_empty() {
        let _ = writeln!(out, "<h3>Element Counts</h3>");
        let _ = writeln!(out, "<table><thead><tr><th>Element Kind</th><th class=\"num\">Count</th></tr></thead><tbody>");
        for ec in &data.model.element_counts {
            let _ = writeln!(out, "<tr><td><code>{}</code></td><td class=\"num\">{}</td></tr>", escape_html(&ec.kind), ec.count);
        }
        let _ = writeln!(out, "</tbody></table>");
    }

    if !data.model.check.diagnostics.is_empty() {
        let _ = writeln!(out, "<h3>Model Check Diagnostics</h3>");
        let _ = writeln!(out, "<table><thead><tr><th>Severity</th><th>Subject</th><th>Message</th></tr></thead><tbody>");
        for d in &data.model.check.diagnostics {
            let cls = if d.severity == "error" { "badge-err" } else { "badge-warn" };
            let _ = writeln!(
                out,
                "<tr><td><span class=\"badge {cls}\">{}</span></td><td>{}</td><td>{}</td></tr>",
                escape_html(&d.severity),
                escape_html(&d.subject),
                escape_html(&d.message)
            );
        }
        let _ = writeln!(out, "</tbody></table>");
    }

    if !data.model.materials.is_empty() {
        let _ = writeln!(out, "<h3>Materials</h3>");
        let _ = writeln!(out, "<table><thead><tr><th>Name</th><th>Properties</th></tr></thead><tbody>");
        for m in &data.model.materials {
            let _ = writeln!(out, "<tr><td><code>{}</code></td><td>{}</td></tr>", escape_html(&m.name), escape_html(&m.summary));
        }
        let _ = writeln!(out, "</tbody></table>");
    }

    if !data.model.sections.is_empty() {
        let _ = writeln!(out, "<h3>Sections</h3>");
        let _ = writeln!(
            out,
            "<table><thead><tr><th>Name</th><th>Set</th><th>Material</th><th>Kind</th><th>Formulation</th><th>Details</th></tr></thead><tbody>"
        );
        for sec in &data.model.sections {
            let _ = writeln!(
                out,
                "<tr><td><code>{}</code></td><td><code>{}</code></td><td><code>{}</code></td><td>{}</td><td>{}</td><td>{}</td></tr>",
                escape_html(&sec.name),
                escape_html(&sec.set),
                escape_html(&sec.material),
                escape_html(&sec.kind),
                escape_html(&sec.formulation),
                escape_html(&sec.details)
            );
        }
        let _ = writeln!(out, "</tbody></table>");
    }

    if !data.model.boundary_conditions.is_empty() {
        let _ = writeln!(out, "<h3>Boundary Conditions</h3>");
        let _ = writeln!(out, "<table><thead><tr><th>Name</th><th>Kind</th><th>Target</th><th>Amplitude</th><th>Details</th></tr></thead><tbody>");
        for bc in &data.model.boundary_conditions {
            let amp = bc.amplitude.as_deref().unwrap_or("—");
            let _ = writeln!(
                out,
                "<tr><td><code>{}</code></td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                escape_html(&bc.name),
                escape_html(&bc.kind),
                escape_html(&bc.target),
                escape_html(amp),
                escape_html(&bc.details)
            );
        }
        let _ = writeln!(out, "</tbody></table>");
    }

    if !data.model.loads.is_empty() {
        let _ = writeln!(out, "<h3>Loads</h3>");
        let _ = writeln!(out, "<table><thead><tr><th>Name</th><th>Kind</th><th>Target</th><th>Amplitude</th><th>Details</th></tr></thead><tbody>");
        for l in &data.model.loads {
            let amp = l.amplitude.as_deref().unwrap_or("—");
            let _ = writeln!(
                out,
                "<tr><td><code>{}</code></td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                escape_html(&l.name),
                escape_html(&l.kind),
                escape_html(&l.target),
                escape_html(amp),
                escape_html(&l.details)
            );
        }
        let _ = writeln!(out, "</tbody></table>");
    }

    if !data.model.interactions.is_empty() {
        let _ = writeln!(out, "<h3>Interactions &amp; Discrete Elements</h3>");
        let _ = writeln!(out, "<table><thead><tr><th>Category</th><th>Name</th><th>Details</th></tr></thead><tbody>");
        for inter in &data.model.interactions {
            let _ = writeln!(
                out,
                "<tr><td>{}</td><td><code>{}</code></td><td>{}</td></tr>",
                escape_html(&inter.category),
                escape_html(&inter.name),
                escape_html(&inter.details)
            );
        }
        let _ = writeln!(out, "</tbody></table>");
    }
    let _ = writeln!(out, "</section>");

    // 3. Step Results
    let _ = writeln!(out, "<section id=\"steps\">");
    let _ = writeln!(out, "<h2>3. Step Results</h2>");
    for (idx, step) in data.steps.iter().enumerate() {
        let _ = writeln!(out, "<section class=\"step\">");
        let _ = writeln!(out, "<h3>3.{} Step <code>{}</code> ({})</h3>", idx + 1, escape_html(&step.name), escape_html(&step.procedure));
        let _ = writeln!(out, "<ul class=\"meta-list\">");
        let _ = writeln!(out, "<li><strong>Procedure:</strong> {}</li>", escape_html(&step.procedure_details));
        if !step.active_boundary_conditions.is_empty() {
            let _ =
                writeln!(out, "<li><strong>Active boundary conditions:</strong> {}</li>", escape_html(&step.active_boundary_conditions.join(", ")));
        }
        if !step.active_loads.is_empty() {
            let _ = writeln!(out, "<li><strong>Active loads:</strong> {}</li>", escape_html(&step.active_loads.join(", ")));
        }
        let stats_parts = format_solver_stats(&step.solver_stats);
        if !stats_parts.is_empty() {
            let _ = writeln!(out, "<li><strong>Solver statistics:</strong> {}</li>", escape_html(&stats_parts.join(", ")));
        }
        let _ = writeln!(out, "</ul>");

        if !step.extremes.is_empty() {
            let _ = writeln!(out, "<h4>Field Extremes</h4>");
            let _ = writeln!(
                out,
                "<table><thead><tr><th>Field</th><th>Scope</th><th class=\"num\">Maximum</th><th>Max Node &amp; Location</th><th class=\"num\">Minimum</th><th>Min Node &amp; Location</th><th class=\"num\">Mean</th></tr></thead><tbody>"
            );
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
                    "<tr><td>{}</td><td>{}</td><td class=\"num\">{}</td><td>{}</td><td class=\"num\">{}</td><td>{}</td><td class=\"num\">{}</td></tr>",
                    escape_html(&ext.field_title),
                    escape_html(&scope),
                    escape_html(&max_val),
                    escape_html(&max_loc),
                    escape_html(&min_val),
                    escape_html(&min_loc),
                    escape_html(&mean_val)
                );
            }
            let _ = writeln!(out, "</tbody></table>");

            for ext in step.extremes.iter().filter(|e| !e.top_max.is_empty()) {
                let scope = ext.set.as_deref().map_or_else(|| "whole model".to_string(), |s| format!("set `{s}`"));
                let unit = ext.units.value.as_deref();
                let _ = writeln!(out, "<h4>Top-{} Hotspots: {} ({})</h4>", ext.top_max.len(), escape_html(&ext.field_title), escape_html(&scope));
                let _ = writeln!(
                    out,
                    "<table><thead><tr><th class=\"num\">Rank</th><th>Kind</th><th class=\"num\">Value</th><th class=\"num\">Node</th><th>Coordinates [{}]</th><th>Location</th></tr></thead><tbody>",
                    escape_html(&ext.units.xyz)
                );
                for (r, loc) in ext.top_max.iter().enumerate() {
                    let _ = writeln!(
                        out,
                        "<tr><td class=\"num\">{}</td><td>max</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td>{}</td><td>{}</td></tr>",
                        r + 1,
                        escape_html(&format_extreme_value(loc.value, unit)),
                        loc.node,
                        escape_html(&fmt_vec3(loc.xyz)),
                        escape_html(&format_location_tags(loc))
                    );
                }
                for (r, loc) in ext.top_min.iter().enumerate() {
                    let _ = writeln!(
                        out,
                        "<tr><td class=\"num\">{}</td><td>min</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td>{}</td><td>{}</td></tr>",
                        r + 1,
                        escape_html(&format_extreme_value(loc.value, unit)),
                        loc.node,
                        escape_html(&fmt_vec3(loc.xyz)),
                        escape_html(&format_location_tags(loc))
                    );
                }
                let _ = writeln!(out, "</tbody></table>");
            }
        }

        if let Some(rx) = &step.reactions {
            let _ = writeln!(out, "<h4>Reactions &amp; Equilibrium</h4>");
            let m_head = rx.moment_unit.as_deref().map_or_else(|| "Moment".to_string(), |u| format!("Moment [{u}]"));
            let _ = writeln!(
                out,
                "<table><thead><tr><th>Set</th><th class=\"num\">Count</th><th>Force [{}]</th><th>{}</th></tr></thead><tbody>",
                escape_html(&rx.force_unit),
                escape_html(&m_head)
            );
            for row in &rx.sets {
                let count =
                    row.nodes.map(|n| format!("{n} nodes")).or_else(|| row.faces.map(|f| format!("{f} faces"))).unwrap_or_else(|| "—".to_string());
                let mom = row.moment.map(fmt_vec3).unwrap_or_else(|| "—".to_string());
                let _ = writeln!(
                    out,
                    "<tr><td><code>{}</code></td><td class=\"num\">{}</td><td>{}</td><td>{}</td></tr>",
                    escape_html(&row.set),
                    escape_html(&count),
                    escape_html(&fmt_vec3(row.force)),
                    escape_html(&mom)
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
                "<tr><th>Total (nodal/face)</th><td class=\"num\">{}</td><td>{}</td><td>{}</td></tr>",
                escape_html(&total_count),
                escape_html(&fmt_vec3(rx.total.force)),
                escape_html(&total_mom)
            );
            let _ = writeln!(
                out,
                "<tr><th>Reaction total</th><td class=\"num\">—</td><td>{}</td><td>—</td></tr>",
                escape_html(&fmt_vec3(rx.reaction_total))
            );
            let _ = writeln!(
                out,
                "<tr><th>Applied total</th><td class=\"num\">—</td><td>{}</td><td>—</td></tr>",
                escape_html(&fmt_vec3(rx.applied_total))
            );
            if let Some(imb) = rx.imbalance {
                let _ = writeln!(
                    out,
                    "<tr><th>Imbalance (F_app + R)</th><td class=\"num\">—</td><td>{}</td><td>—</td></tr>",
                    escape_html(&fmt_vec3(imb))
                );
            }
            let _ = writeln!(out, "</tbody></table>");
            let badge = match rx.balanced {
                Some(true) => "<span class=\"badge badge-ok\">balanced</span>",
                Some(false) => "<span class=\"badge badge-warn\">unbalanced</span>",
                None => "<span class=\"badge\">unavailable</span>",
            };
            if let Some(rel) = rx.relative_imbalance {
                let _ = writeln!(out, "<p><strong>Equilibrium:</strong> {badge} (relative imbalance = {})</p>", escape_html(&fmt_num(rel)));
            } else {
                let _ = writeln!(out, "<p><strong>Equilibrium:</strong> {badge}</p>");
            }
            if let Some(note) = &rx.note {
                let _ = writeln!(out, "<p class=\"note\">{}</p>", escape_html(note));
            }
        }

        if let Some(nl) = &step.nonlinear {
            let _ = writeln!(out, "<h4>Nonlinear Convergence</h4>");
            let _ = writeln!(
                out,
                "<p>Increments: {} converged / {} total ({} cutbacks), {} Newton iterations, {} stored frames, {} critical points{}</p>",
                nl.increments_converged,
                nl.increments_total,
                nl.cutbacks,
                nl.newton_iterations,
                nl.frames,
                nl.critical_points,
                nl.final_load_factor.map(|lf| format!(", final load factor = {}", fmt_num(lf))).unwrap_or_default()
            );
            if !nl.contacts.is_empty() {
                let _ = writeln!(
                    out,
                    "<table><thead><tr><th>Contact</th><th>Force</th><th class=\"num\">Normal Force</th><th class=\"num\">Max Penetration</th><th class=\"num\">Augmentations</th></tr></thead><tbody>"
                );
                for c in &nl.contacts {
                    let _ = writeln!(
                        out,
                        "<tr><td><code>{}</code></td><td>{} {}</td><td class=\"num\">{} {}</td><td class=\"num\">{} {}</td><td class=\"num\">{}</td></tr>",
                        escape_html(&c.name),
                        escape_html(&fmt_vec3(c.force)),
                        escape_html(&c.force_unit),
                        escape_html(&fmt_num(c.normal_force)),
                        escape_html(&c.force_unit),
                        escape_html(&fmt_num(c.max_penetration)),
                        escape_html(&c.length_unit),
                        c.augmentations
                    );
                }
                let _ = writeln!(out, "</tbody></table>");
            }
        }

        if let Some(m) = &step.modal {
            let _ = writeln!(out, "<h4>Natural Frequencies &amp; Effective Modal Mass</h4>");
            let _ = writeln!(
                out,
                "<p><strong>Total mass:</strong> {} {} (center of mass {} {})</p>",
                escape_html(&fmt_num(m.total_mass)),
                escape_html(&m.mass_unit),
                escape_html(&fmt_vec3(m.center_of_mass)),
                escape_html(&m.length_unit)
            );
            let _ = writeln!(
                out,
                "<table><thead><tr><th class=\"num\">Mode</th><th class=\"num\">Frequency [{}]</th><th class=\"num\">M_eff X (%)</th><th class=\"num\">M_eff Y (%)</th><th class=\"num\">M_eff Z (%)</th><th class=\"num\">M_eff RX (%)</th><th class=\"num\">M_eff RY (%)</th><th class=\"num\">M_eff RZ (%)</th></tr></thead><tbody>",
                escape_html(&m.frequency_unit)
            );
            for mode in &m.modes {
                let e = mode.effective_mass_pct;
                let _ = writeln!(
                    out,
                    "<tr><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td></tr>",
                    mode.mode,
                    escape_html(&fmt_num(mode.frequency)),
                    escape_html(&fmt_num(e[0])),
                    escape_html(&fmt_num(e[1])),
                    escape_html(&fmt_num(e[2])),
                    escape_html(&fmt_num(e[3])),
                    escape_html(&fmt_num(e[4])),
                    escape_html(&fmt_num(e[5]))
                );
            }
            let c = m.cumulative_mass_pct;
            let _ = writeln!(
                out,
                "<tr><th>Cumulative</th><td class=\"num\">—</td><th class=\"num\">{}</th><th class=\"num\">{}</th><th class=\"num\">{}</th><th class=\"num\">{}</th><th class=\"num\">{}</th><th class=\"num\">{}</th></tr>",
                escape_html(&fmt_num(c[0])),
                escape_html(&fmt_num(c[1])),
                escape_html(&fmt_num(c[2])),
                escape_html(&fmt_num(c[3])),
                escape_html(&fmt_num(c[4])),
                escape_html(&fmt_num(c[5]))
            );
            let _ = writeln!(out, "</tbody></table>");
        }

        if let Some(b) = &step.buckling {
            let _ = writeln!(out, "<h4>Linear Buckling Load Factors</h4>");
            let _ = writeln!(out, "<table><thead><tr><th class=\"num\">Mode</th><th class=\"num\">Load Factor (lambda)</th></tr></thead><tbody>");
            for mode in &b.modes {
                let _ =
                    writeln!(out, "<tr><td class=\"num\">{}</td><td class=\"num\">{}</td></tr>", mode.mode, escape_html(&fmt_num(mode.load_factor)));
            }
            let _ = writeln!(out, "</tbody></table>");
            if !b.negative_load_factors.is_empty() {
                let negs: Vec<String> = b.negative_load_factors.iter().map(|&v| fmt_num(v)).collect();
                let _ = writeln!(out, "<p>Converged negative load factors: {}</p>", escape_html(&negs.join(", ")));
            }
        }

        if let Some(h) = &step.heat {
            let _ = writeln!(out, "<h4>Heat Balance</h4>");
            let _ = writeln!(
                out,
                "<table><thead><tr><th>Source</th><th>Type</th><th class=\"num\">Heat Flow [{}]</th></tr></thead><tbody>",
                escape_html(&h.power_unit)
            );
            for l in &h.loads {
                let _ = writeln!(
                    out,
                    "<tr><td><code>{}</code></td><td>{}</td><td class=\"num\">{}</td></tr>",
                    escape_html(&l.name),
                    escape_html(&l.kind),
                    escape_html(&fmt_num(l.heat))
                );
            }
            let _ = writeln!(out, "<tr><th>Applied total</th><td>—</td><td class=\"num\">{}</td></tr>", escape_html(&fmt_num(h.applied_total)));
            let _ = writeln!(
                out,
                "<tr><th>Reactions (prescribed T)</th><td>—</td><td class=\"num\">{}</td></tr>",
                escape_html(&fmt_num(h.reaction_total))
            );
            let _ = writeln!(out, "<tr><th>Imbalance</th><td>—</td><td class=\"num\">{}</td></tr>", escape_html(&fmt_num(h.imbalance)));
            let _ = writeln!(out, "</tbody></table>");
            if let Some(bal) = h.balanced {
                let badge = if bal { "<span class=\"badge badge-ok\">balanced</span>" } else { "<span class=\"badge badge-warn\">unbalanced</span>" };
                let _ = writeln!(
                    out,
                    "<p><strong>Steady heat balance:</strong> {badge} (relative imbalance = {})</p>",
                    escape_html(&fmt_num(h.relative_imbalance))
                );
            } else if let Some(t) = h.end_time {
                let _ = writeln!(
                    out,
                    "<p><strong>Transient heat transfer:</strong> {} frames up to {} {}</p>",
                    h.frames,
                    escape_html(&fmt_num(t)),
                    escape_html(&h.time_unit)
                );
            }
        }

        if let Some(d) = &step.dynamic_energy {
            let _ = writeln!(out, "<h4>Dynamic Energy Balance</h4>");
            let _ = writeln!(
                out,
                "<p>End time: {} {}, increments: {}, total mass: {} {}, completed: {}, eroded elements: {}, relative balance error: {}</p>",
                escape_html(&fmt_num(d.end_time)),
                escape_html(&d.time_unit),
                d.increments,
                escape_html(&fmt_num(d.total_mass)),
                escape_html(&d.mass_unit),
                d.completed,
                d.eroded_elements,
                escape_html(&fmt_num(d.relative_error))
            );
            let _ = writeln!(
                out,
                "<table><thead><tr><th>Energy Term</th><th class=\"num\">Value [{}]</th></tr></thead><tbody>",
                escape_html(&d.energy_unit)
            );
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
                let _ = writeln!(out, "<tr><td>{label}</td><td class=\"num\">{}</td></tr>", escape_html(&fmt_num(val)));
            }
            let _ = writeln!(out, "</tbody></table>");
        }

        if let Some(harm) = &step.harmonic {
            let _ = writeln!(out, "<h4>Harmonic Frequency Sweep</h4>");
            let range_str = match (harm.min_frequency, harm.max_frequency) {
                (Some(lo), Some(hi)) => format!(" ({} to {} {})", fmt_num(lo), fmt_num(hi), harm.frequency_unit),
                _ => String::new(),
            };
            let _ = writeln!(out, "<p>{} frequencies{}</p>", harm.frames, escape_html(&range_str));
        }

        if let Some(cav) = &step.cavity {
            let _ = writeln!(out, "<h4>Cavity Modes</h4>");
            let _ = writeln!(
                out,
                "<table><thead><tr><th class=\"num\">Mode</th><th class=\"num\">Frequency [{}]</th><th class=\"num\">Quality Factor Q</th></tr></thead><tbody>",
                escape_html(&cav.frequency_unit)
            );
            for m in &cav.modes {
                let q = m.quality.map(fmt_num).unwrap_or_else(|| "—".to_string());
                let _ = writeln!(
                    out,
                    "<tr><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td></tr>",
                    m.mode,
                    escape_html(&fmt_num(m.frequency)),
                    escape_html(&q)
                );
            }
            let _ = writeln!(out, "</tbody></table>");
        }

        if let Some(mag) = &step.magnetostatic
            && !mag.bodies.is_empty()
        {
            let _ = writeln!(out, "<h4>Magnetostatic Body Forces</h4>");
            let _ = writeln!(
                out,
                "<table><thead><tr><th>Body</th><th>Force [{}]</th><th class=\"num\">Torque [{}]</th></tr></thead><tbody>",
                escape_html(&mag.force_per_length_unit),
                escape_html(&mag.torque_per_length_unit)
            );
            for b in &mag.bodies {
                let _ = writeln!(
                    out,
                    "<tr><td><code>{}</code></td><td>{}</td><td class=\"num\">{}</td></tr>",
                    escape_html(&b.name),
                    escape_html(&fmt_vec2(b.force)),
                    escape_html(&fmt_num(b.torque))
                );
            }
            let _ = writeln!(out, "</tbody></table>");
        }

        if let Some(drv) = &step.driven {
            let _ = writeln!(out, "<h4>Driven Electromagnetic Summary</h4>");
            let _ = writeln!(
                out,
                "<p>Frequency points: {}, ports: {}, order: {}, far field: {}</p>",
                drv.frequency_points,
                drv.ports.len(),
                drv.order,
                drv.has_far_field
            );
            if !drv.ports.is_empty() {
                let _ = writeln!(
                    out,
                    "<table><thead><tr><th class=\"num\">Port</th><th>Mode</th><th>Size [{}]</th><th class=\"num\">Cutoff [{}]</th><th class=\"num\">Next Cutoff [{}]</th></tr></thead><tbody>",
                    escape_html(&drv.length_unit),
                    escape_html(&drv.frequency_unit),
                    escape_html(&drv.frequency_unit)
                );
                for port in &drv.ports {
                    let _ = writeln!(
                        out,
                        "<tr><td class=\"num\">{}</td><td>{}</td><td>{} x {}</td><td class=\"num\">{}</td><td class=\"num\">{}</td></tr>",
                        port.port,
                        escape_html(&port.mode),
                        escape_html(&fmt_num(port.width)),
                        escape_html(&fmt_num(port.height)),
                        escape_html(&fmt_num(port.cutoff)),
                        escape_html(&fmt_num(port.next_cutoff))
                    );
                }
                let _ = writeln!(out, "</tbody></table>");
            }
        }

        if let Some(fl) = &step.fluid {
            let _ = writeln!(out, "<h4>Fluid Flow Summary (LBM)</h4>");
            let _ = writeln!(
                out,
                "<p>Cells: {} ({} fluid), steps: {}, dt: {} {}, end time: {} {}, U_ref: {} {}, Mach: {}, backend: {}</p>",
                fl.cells,
                fl.fluid_cells,
                fl.steps,
                escape_html(&fmt_num(fl.time_step)),
                escape_html(&fl.time_unit),
                escape_html(&fmt_num(fl.end_time)),
                escape_html(&fl.time_unit),
                escape_html(&fmt_num(fl.velocity_scale)),
                escape_html(&fl.velocity_unit),
                escape_html(&fmt_num(fl.mach)),
                escape_html(&fl.backend)
            );
            if let Some(reason) = &fl.steady_reason {
                let _ = writeln!(out, "<p><strong>Steady-state stop reason:</strong> <code>{}</code></p>", escape_html(reason));
            }
            if !fl.components.is_empty() {
                let _ = writeln!(
                    out,
                    "<table><thead><tr><th>Component</th><th class=\"num\">Peak [{}]</th><th class=\"num\">Limit [{}]</th><th class=\"num\">Margin</th><th>Status</th></tr></thead><tbody>",
                    escape_html(&fl.temperature_unit),
                    escape_html(&fl.temperature_unit)
                );
                for c in &fl.components {
                    let peak = c.peak_temperature.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let lim = c.limit.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let mar = c.margin.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let status = match c.ok {
                        Some(true) => "<span class=\"badge badge-ok\">ok</span>",
                        Some(false) => "<span class=\"badge badge-warn\">over limit</span>",
                        None => "—",
                    };
                    let _ = writeln!(
                        out,
                        "<tr><td><code>{}</code></td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td>{status}</td></tr>",
                        escape_html(&c.body),
                        escape_html(&peak),
                        escape_html(&lim),
                        escape_html(&mar)
                    );
                }
                let _ = writeln!(out, "</tbody></table>");
            }
        }

        if let Some(fv) = &step.fluid_fv {
            let _ = writeln!(out, "<h4>Finite-Volume Fluid Summary</h4>");
            let _ = writeln!(
                out,
                "<p>Cells: {}, steps: {}, dt: {} {}, Mach: {}, backend: {}, stop: {}</p>",
                fv.cells,
                fv.steps,
                escape_html(&fmt_num(fv.time_step)),
                escape_html(&fv.time_unit),
                escape_html(&fmt_num(fv.mach)),
                escape_html(&fv.backend),
                escape_html(&fv.stop_reason)
            );
            if !fv.groups.is_empty() {
                let _ = writeln!(
                    out,
                    "<table><thead><tr><th>Wall Group</th><th>Final Force [{}]</th><th>Final Moment [{}]</th><th class=\"num\">C_d</th><th class=\"num\">C_l</th></tr></thead><tbody>",
                    escape_html(&fv.force_unit),
                    escape_html(&fv.moment_unit)
                );
                for g in &fv.groups {
                    let cd = g.c_d.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let cl = g.c_l.map(fmt_num).unwrap_or_else(|| "—".to_string());
                    let _ = writeln!(
                        out,
                        "<tr><td><code>{}</code></td><td>{}</td><td>{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td></tr>",
                        escape_html(&g.name),
                        escape_html(&fmt_vec3(g.final_force)),
                        escape_html(&fmt_vec3(g.final_moment)),
                        escape_html(&cd),
                        escape_html(&cl)
                    );
                }
                let _ = writeln!(out, "</tbody></table>");
            }
        }

        if !step.warnings.is_empty() {
            let _ = writeln!(out, "<h4>Step Warnings</h4><ul class=\"meta-list\">");
            for w in &step.warnings {
                let _ = writeln!(out, "<li>{}</li>", escape_html(w));
            }
            let _ = writeln!(out, "</ul>");
        }
        let _ = writeln!(out, "</section>");
    }
    let _ = writeln!(out, "</section>");

    // 4. Embedded PNG Figures
    if !images.is_empty() {
        let _ = writeln!(out, "<section id=\"figures\">");
        let _ = writeln!(out, "<h2>4. Figures</h2>");
        for img in images {
            let alt = img.meta.caption.as_deref().map_or_else(|| format!("Figure {}", img.meta.index), |c| format!("Figure {}: {c}", img.meta.index));
            let b64 = fieldcraft_io::encode_base64(&img.bytes);
            let _ = writeln!(out, "<figure>");
            let _ = writeln!(out, "<img src=\"data:image/png;base64,{b64}\" alt=\"{}\">", escape_html(&alt));
            if let Some(cap) = &img.meta.caption {
                let _ = writeln!(out, "<figcaption>Figure {}: {}</figcaption>", img.meta.index, escape_html(cap));
            } else {
                let _ = writeln!(out, "<figcaption>Figure {}</figcaption>", img.meta.index);
            }
            let _ = writeln!(out, "</figure>");
        }
        let _ = writeln!(out, "</section>");
    }

    let _ = writeln!(out, "</main>");
    let _ = writeln!(out, "</body>");
    let _ = writeln!(out, "</html>");
    out
}
