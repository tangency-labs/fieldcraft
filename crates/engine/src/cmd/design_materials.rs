//! `model.material.from_design`: create materials, body sets and solid sections from the
//! physical materials assigned to bodies in the open design.

use std::collections::{BTreeMap, HashMap, HashSet};

use fieldcraft_geometry::DesignMaterial;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{Entity, Formulation, GeometryRef, Material, Section, SectionKind, Set};
use serde_json::{Value, json};

use super::opt;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

const MAX_LISTED_BODIES: usize = 5;
const MANAGED_PREFIX: &str = "design_";
const DENSITY_REL_TOL: f64 = 1e-6; // unit-factors: dimensionless relative tolerance comparing densities

pub const FROM_DESIGN: CommandSpec = CommandSpec {
    id: "model.material.from_design",
    label: "Materials from Design",
    params: r#"{"bodies"?: ["Body1", "Body2"] (default: every solid body of the open design; partition cells inherit their source body's material; surface bodies and bodies without a material are skipped with a warning)} — reads each solid body's physical material in the open design, converts its density once from g/cm³ to SI and copies any engineering card (`elastic`, `thermal`, `strength`) without guessing absent mechanical constants (missing elastic data or density is named in `missing_mechanical`, `missing_density` and `warnings`; `warnings` also names what the design states and a material does not keep). Creates the missing materials and leaves a material of the same name untouched (`status: "kept"`), with a warning where it differs from the design's. Bodies in a section of your own keep it (`skipped_existing_section`), one you gave another material included. The others get one `design_<Material>` body set and solid section per material; run again after the design changed, it updates them and removes those left without bodies."#,
    form: Some(super::forms::MATERIAL_FROM_DESIGN),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: from_design,
};

fn validate_params(p: &Value) -> Result<()> {
    match p {
        Value::Null => Ok(()),
        Value::Object(map) => {
            if let Some(unknown) = map.keys().find(|k| k.as_str() != "bodies") {
                return Err(EngineError::Params(format!("unknown parameter `{unknown}` for model.material.from_design; only `bodies` is accepted")));
            }
            Ok(())
        }
        _ => Err(EngineError::Params("parameters for model.material.from_design must be a JSON object".into())),
    }
}

fn sanitize_base_name(raw: &str) -> String {
    fieldcraft_model::suggest_name(raw).unwrap_or_else(|| "Material".to_string())
}

fn with_suffix(base: &str, k: usize) -> String {
    let suffix = format!("_{k}");
    let max_prefix = fieldcraft_model::MAX_NAME_LEN.saturating_sub(suffix.len());
    let prefix: String = base.chars().take(max_prefix).collect();
    format!("{prefix}{suffix}")
}

fn with_prefix(prefix: &str, base: &str) -> String {
    let mut name: String = prefix.chars().chain(base.chars()).take(fieldcraft_model::MAX_NAME_LEN).collect();
    if fieldcraft_model::check_name("section", &name).is_err() {
        name = sanitize_base_name(&name);
    }
    name
}

fn suffix_index(name: &str, base: &str) -> Option<usize> {
    if name == base {
        return Some(1);
    }
    let (_, tail) = name.rsplit_once('_')?;
    let k: usize = tail.parse().ok().filter(|&k| k >= 2)?;
    (with_suffix(base, k) == name).then_some(k)
}

/// Whether `sec` was created by `model.material.from_design` (explicitly marked in `Model`) and has
/// not been altered into a manual or mixed section/set.
fn is_managed_section(model: &fieldcraft_model::Model, sec_name: &str, sec: &Section) -> bool {
    model.is_design_section(sec_name)
        && sec.kind == SectionKind::Solid {}
        && sec.formulation == Formulation::default()
        && sec.reference_point.is_none()
        && sec.set == sec_name
        && model.set(&sec.set).is_some_and(|set| {
            set.nodes.is_empty()
                && set.elements.is_empty()
                && set.faces.is_empty()
                && set.edges.is_empty()
                && set.geometry.iter().all(|g| g.entity == Entity::Body)
        })
}

/// The model's name for each design material. Names that become the same one in the model are told
/// apart by a suffix; an equal material the model already holds keeps its resolved name across
/// reruns, even when gaps form or other collision members disappear.
fn resolve_design_material_names(design_mats: &[DesignMaterial], model: &fieldcraft_model::Model) -> Result<Vec<String>> {
    let bases: Vec<String> = design_mats.iter().map(|dm| sanitize_base_name(&dm.name)).collect();
    let mut base_counts: HashMap<&str, usize> = HashMap::with_capacity(bases.len());
    for b in &bases {
        *base_counts.entry(b.as_str()).or_insert(0) += 1;
    }
    let managed_materials: HashSet<&str> =
        model.sections().iter().filter(|(n, sec)| is_managed_section(model, n, sec)).map(|(_, sec)| sec.material.as_str()).collect();
    let candidates = |base: &str| {
        let base = base.to_string();
        std::iter::once(base.clone()).chain((2..=fieldcraft_model::MAX_DEFINITIONS).map(move |k| with_suffix(&base, k)))
    };
    let mut reserved: HashSet<String> = HashSet::with_capacity(design_mats.len());
    let mut resolved: Vec<Option<String>> = vec![None; design_mats.len()];
    for ((dm, base), name) in design_mats.iter().zip(&bases).zip(&mut resolved) {
        if let Some(target) = dm.material.as_ref() {
            // Keep a previously managed collision alias (`Alloy_1_2`) when it still matches the
            // design material; otherwise honor an existing exact-name material (`Steel`) before
            // scanning unrelated numbered aliases (`Steel_2`).
            let managed_alias = model
                .materials()
                .iter()
                .filter(|&(k, mat)| !reserved.contains(k) && managed_materials.contains(k.as_str()) && mat == target)
                .filter_map(|(k, _)| suffix_index(k, base).map(|ord| (ord, k)))
                .min_by_key(|&(ord, _)| ord)
                .map(|(_, k)| k.clone());
            *name = managed_alias
                .or_else(|| {
                    (base_counts.get(base.as_str()).copied().unwrap_or(0) == 1
                        && !reserved.contains(base.as_str())
                        && model.materials().contains_key(base.as_str()))
                    .then(|| base.clone())
                })
                .or_else(|| {
                    model
                        .materials()
                        .iter()
                        .filter(|&(k, mat)| !reserved.contains(k) && mat == target)
                        .filter_map(|(k, _)| suffix_index(k, base).map(|ord| (ord, k)))
                        .min_by_key(|&(ord, _)| ord)
                        .map(|(_, k)| k.clone())
                });
            reserved.extend(name.clone());
        }
    }
    bases
        .iter()
        .zip(resolved)
        .map(|(base, name)| {
            let name = name
                .or_else(|| candidates(base).find(|c| !reserved.contains(c)))
                .ok_or_else(|| EngineError::Params("too many colliding material names in the design".into()))?;
            reserved.insert(name.clone());
            Ok(name)
        })
        .collect()
}

/// `` `A`, `B` (+3 more) ``: the first bodies of a list, for a warning.
fn listed(bodies: &[String]) -> String {
    let shown: Vec<&str> = bodies.iter().take(MAX_LISTED_BODIES).map(String::as_str).collect();
    let extra = bodies.len().saturating_sub(MAX_LISTED_BODIES);
    let tail = if extra > 0 { format!(" (+{extra} more)") } else { String::new() };
    format!("`{}`{tail}", shown.join("`, `"))
}

/// What the design states of a material and the model's own of that name has otherwise, density
/// aside.
fn differences(kept: &Material, design: &Material) -> Vec<&'static str> {
    let mut out = Vec::new();
    if design.elastic.is_some() && kept.elastic != design.elastic {
        out.push("elastic constants");
    }
    if design.thermal.is_some() && kept.thermal != design.thermal {
        out.push("thermal properties");
    }
    if design.strength.is_some() && kept.strength != design.strength {
        out.push("strength");
    }
    out
}

fn from_design(s: &mut Session, p: &Value) -> Result<Value> {
    validate_params(p)?;
    let design = s.design.clone().ok_or_else(|| EngineError::Params("there is no open design (geometry.open)".into()))?;

    let explicit_filter: Option<Vec<String>> = match p.get("bodies") {
        None | Some(Value::Null) => None,
        Some(_) => {
            let names = opt::<Vec<String>>(p, "bodies")?.unwrap_or_default();
            if names.is_empty() || names.len() > fieldcraft_model::MAX_DEFINITIONS {
                return Err(EngineError::invalid("bodies", format!("must name 1 to {} bodies", fieldcraft_model::MAX_DEFINITIONS)));
            }
            let mut seen = HashSet::with_capacity(names.len());
            for name in &names {
                let Some(shape) = design.body(name) else {
                    if s.surfaces.iter().any(|t| t.name == *name) {
                        return Err(EngineError::invalid(
                            "bodies",
                            format!("`{}` is an imported surface mesh, not a design body", crate::results::short(name)),
                        ));
                    }
                    return Err(EngineError::invalid("bodies", format!("there is no body `{}` in the open design", crate::results::short(name))));
                };
                if !seen.insert(shape.name.clone()) {
                    return Err(EngineError::invalid("bodies", format!("names body `{}` twice", crate::results::short(name))));
                }
            }
            Some(names)
        }
    };

    // Inspect existing sections once so we never overwrite manual sections or create overlapping solid sections.
    let mut managed_sections: BTreeMap<String, String> = BTreeMap::new(); // sec_name -> material_name
    let mut managed_by_material: HashMap<String, String> = HashMap::new(); // material_name -> preferred existing sec_name
    let mut user_section_bodies: HashSet<String> = HashSet::new();

    for (sec_name, sec) in s.model.sections() {
        if is_managed_section(&s.model, sec_name, sec) {
            managed_sections.insert(sec_name.clone(), sec.material.clone());
            managed_by_material.entry(sec.material.clone()).or_insert_with(|| sec_name.clone());
        } else if let Some(set) = s.model.set(&sec.set) {
            for g in &set.geometry {
                if g.entity == Entity::Body {
                    user_section_bodies.insert(g.body.clone());
                }
            }
            // A set of mesh elements covers the bodies they mesh.
            let mesh = s.model.classification();
            user_section_bodies.extend(set.elements.iter().filter_map(|e| mesh.entity(mesh.elements().get(e)?.region?)).map(|r| r.body.clone()));
        }
    }

    let design_mats = design.materials();
    let fc_names = resolve_design_material_names(design_mats, &s.model)?;

    let mut warnings: Vec<String> = Vec::new();
    let mut surface_bodies: Vec<String> = Vec::new();
    let mut unassigned_bodies: Vec<String> = Vec::new();
    let mut skipped_existing_section: Vec<String> = Vec::new();

    // Group target solid bodies by resolved index into `design_mats`.
    let mut grouped_bodies: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    let selected_set: Option<HashSet<String>> = explicit_filter.as_ref().map(|names| names.iter().cloned().collect());

    let shapes: Vec<&fieldcraft_geometry::Shape> = match &explicit_filter {
        Some(names) => names.iter().filter_map(|n| design.body(n)).collect(),
        None => design.bodies.iter().collect(),
    };

    for shape in shapes {
        if shape.is_surface() {
            surface_bodies.push(shape.name.clone());
            continue;
        }
        let covered_by_user =
            user_section_bodies.contains(&shape.name) || design.cell_source(&shape.name).is_some_and(|src| user_section_bodies.contains(src));
        if covered_by_user {
            skipped_existing_section.push(shape.name.clone());
            continue;
        }
        // By place in the list, not by name: a file may give one name two densities.
        let stated = design.body_material(&shape.name).and_then(|dm| design_mats.iter().position(|entry| std::ptr::eq(entry, dm)));
        if let Some(i) = stated {
            grouped_bodies.entry(i).or_default().push(shape.name.clone());
        } else {
            unassigned_bodies.push(shape.name.clone());
        }
    }

    if !surface_bodies.is_empty() {
        warnings.push(format!(
            "surface body/bodies {} skipped (open sheets/midsurfaces require a shell section rather than a solid section)",
            listed(&surface_bodies)
        ));
    }
    if !unassigned_bodies.is_empty() {
        warnings
            .push(format!("body/bodies {} have no material in the design and were given no section: assign one by hand", listed(&unassigned_bodies)));
    }

    // Check existing managed sets: if `bodies` filter was supplied, preserve any non-selected valid bodies
    // still present in those managed sets that are not reassigned to another material or covered by a user section.
    let valid_design_solids: HashSet<String> = design.bodies.iter().filter(|b| !b.is_surface()).map(|b| b.name.clone()).collect();
    let mut active_managed_sections: HashSet<String> = HashSet::new();

    let mut missing_mechanical: Vec<String> = Vec::new();
    let mut missing_density: Vec<String> = Vec::new();
    let mut created_materials: usize = 0;
    let mut kept_materials: usize = 0;
    let mut sets_created: usize = 0;
    let mut sets_updated: usize = 0;
    let mut sets_removed: usize = 0;
    let mut sections_created: usize = 0;
    let mut sections_removed: usize = 0;
    let mut material_reports: Vec<Value> = Vec::with_capacity(grouped_bodies.len());

    // Precompute carried-over bodies for existing managed sections when filtering a subset of bodies.
    let mut preserved_by_managed_sec: HashMap<String, Vec<String>> = HashMap::new();
    if let Some(sel) = &selected_set {
        let fc_by_idx: HashMap<usize, &str> = fc_names.iter().enumerate().map(|(i, n)| (i, n.as_str())).collect();
        let reassigned_fc: HashMap<String, usize> = grouped_bodies.iter().flat_map(|(&idx, bs)| bs.iter().map(move |b| (b.clone(), idx))).collect();
        for (sec_name, mat_name) in &managed_sections {
            if let Some(set) = s.model.set(sec_name) {
                let mut kept = Vec::new();
                for g in &set.geometry {
                    let b = &g.body;
                    if g.entity == Entity::Body
                        && valid_design_solids.contains(b)
                        && !user_section_bodies.contains(b)
                        && (!sel.contains(b) || reassigned_fc.get(b).and_then(|i| fc_by_idx.get(i)) == Some(&mat_name.as_str()))
                    {
                        kept.push(b.clone());
                    }
                }
                preserved_by_managed_sec.insert(sec_name.clone(), kept);
            }
        }
    }

    for (idx, mut bodies) in grouped_bodies {
        let dm = &design_mats[idx];
        let fc_name = &fc_names[idx];
        bodies.sort();
        bodies.dedup();

        let (status, material) = if let Some(existing) = s.model.material(fc_name) {
            kept_materials += 1;
            let shown = |rho: f64| Quantity::Density.format(rho, s.units()).unwrap_or_else(|_| format!("{rho} kg/m^3"));
            match (existing.density, dm.density_si) {
                (None, stated) => {
                    missing_density.push(dm.name.clone());
                    let stated = stated.map(|rho| format!(" (the design specifies {})", shown(rho))).unwrap_or_default();
                    warnings.push(format!("existing material `{fc_name}` was kept untouched, but has no density{stated}"));
                }
                (Some(d), Some(rho)) if (d - rho).abs() > DENSITY_REL_TOL * rho.abs().max(d.abs()) => warnings.push(format!(
                    "existing material `{fc_name}` was kept untouched with density {} instead of the design's {}",
                    shown(d),
                    shown(rho)
                )),
                _ => {}
            }
            let differ = dm.material.as_ref().map(|design| differences(existing, design)).unwrap_or_default();
            if !differ.is_empty() {
                warnings.push(format!("existing material `{fc_name}` was kept untouched: the design states other {}", differ.join(", ")));
            }
            ("kept", existing.clone())
        } else if let Some(cad_mat) = dm.material.as_ref().filter(|_| dm.density_si.is_some()) {
            s.model.add_material(fc_name, cad_mat.clone())?;
            created_materials += 1;
            ("created", cad_mat.clone())
        } else {
            missing_density.push(dm.name.clone());
            missing_mechanical.push(dm.name.clone());
            unassigned_bodies.extend(bodies.iter().cloned());
            warnings.push(format!(
                "material `{}` has no known density in the design and was not created: body/bodies {} were given no section. Create `{fc_name}` and run this again",
                dm.name,
                listed(&bodies)
            ));
            continue;
        };
        warnings.extend(dm.notes.iter().map(|note| format!("material `{fc_name}`: {note}")));

        let has_elastic = material.elastic.is_some();
        if !has_elastic {
            missing_mechanical.push(dm.name.clone());
            let label =
                if fc_name == &dm.name { format!("material `{}`", dm.name) } else { format!("material `{fc_name}` (from design `{}`)", dm.name) };
            warnings.push(format!("{label} has no elastic constants and none were filled in; add them before running structural solves"));
        }

        // Merge with preserved bodies of the existing managed set when a partial `bodies` filter was used.
        if let Some(existing_sec) = managed_by_material.get(fc_name)
            && let Some(preserved) = preserved_by_managed_sec.get(existing_sec)
        {
            for b in preserved {
                if !bodies.contains(b) {
                    bodies.push(b.clone());
                }
            }
            bodies.sort();
        }

        let refs: Vec<GeometryRef> = bodies.iter().map(GeometryRef::body).collect::<fieldcraft_model::Result<Vec<_>>>()?;
        let desired_set = Set::of_geometry(refs).normalized()?;

        let sec_name = if let Some(existing_sec) = managed_by_material.get(fc_name) {
            let existing_sec = existing_sec.clone();
            if s.model.set(&existing_sec) != Some(&desired_set) {
                s.model.replace_set(&existing_sec, desired_set)?;
                sets_updated += 1;
            }
            existing_sec
        } else {
            let base_sec = with_prefix(MANAGED_PREFIX, fc_name);
            let fresh = if s.model.set(&base_sec).is_none() && s.model.section(&base_sec).is_none() {
                base_sec
            } else {
                (2..=fieldcraft_model::MAX_DEFINITIONS)
                    .map(|k| with_suffix(&base_sec, k))
                    .find(|cand| s.model.set(cand).is_none() && s.model.section(cand).is_none())
                    .ok_or_else(|| EngineError::Params("no free managed section name for design materials".into()))?
            };
            s.model.add_set(&fresh, desired_set)?;
            sets_created += 1;
            let section = Section {
                set: fresh.clone(),
                material: fc_name.clone(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            };
            s.model.add_design_section(&fresh, section)?;
            sections_created += 1;
            fresh
        };
        active_managed_sections.insert(sec_name.clone());

        material_reports.push(json!({
            "name": fc_name,
            "design_name": dm.name,
            "density": material.density,
            "has_elastic": has_elastic,
            "status": status,
            "set": sec_name,
            "section": sec_name,
            "bodies": bodies,
        }));
    }

    // Update or remove stale managed sections/sets when designs change on re-run.
    for (sec_name, _mat_name) in managed_sections {
        if active_managed_sections.contains(&sec_name) {
            continue;
        }
        if let Some(preserved) = preserved_by_managed_sec.get(&sec_name)
            && !preserved.is_empty()
        {
            let refs: Vec<GeometryRef> = preserved.iter().map(GeometryRef::body).collect::<fieldcraft_model::Result<Vec<_>>>()?;
            let trimmed_set = Set::of_geometry(refs).normalized()?;
            if s.model.set(&sec_name) != Some(&trimmed_set) {
                s.model.replace_set(&sec_name, trimmed_set)?;
                sets_updated += 1;
            }
            continue;
        }
        s.model.remove_section(&sec_name)?;
        sections_removed += 1;
        if s.model.set(&sec_name).is_some() && s.model.set_users(&sec_name).is_empty() {
            s.model.remove_set(&sec_name)?;
            sets_removed += 1;
        }
    }

    unassigned_bodies.sort();
    surface_bodies.sort();
    skipped_existing_section.sort();

    Ok(json!({
        "materials": material_reports,
        "missing_mechanical": missing_mechanical,
        "missing_density": missing_density,
        "unassigned_bodies": unassigned_bodies,
        "surface_bodies": surface_bodies,
        "skipped_existing_section": skipped_existing_section,
        "created_materials": created_materials,
        "kept_materials": kept_materials,
        "sets_created": sets_created,
        "sets_updated": sets_updated,
        "sets_removed": sets_removed,
        "sections_created": sections_created,
        "sections_removed": sections_removed,
        "warnings": warnings,
    }))
}

#[cfg(test)]
mod tests {
    use fieldcraft_geometry::open_design;
    use fieldcraft_model::DisplaySystem;
    use fieldcraft_model::units::Preset;
    use serde_json::{Value, json};

    use super::*;

    fn isotropic_card(designation: &str, young: f64, poisson: f64) -> Value {
        json!({
            "schema_version": 1,
            "designation": designation,
            "family": "metal",
            "sources": [{"id": "s1", "title": "Reference", "kind": "public_reference"}],
            "properties": [
                {
                    "data": {"kind": "elasticity", "model": {"symmetry": "isotropic", "young_modulus_pa": young, "poisson_ratio": poisson}},
                    "source_id": "s1",
                    "conditions": {"temperature_k": 293.15, "state": "as_received"}
                }
            ]
        })
    }

    fn box_pair_commands() -> Vec<Value> {
        vec![
            json!({"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "BoxA"}}),
            json!({"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "corner": [30, 0, 0], "operation": "new_body", "touching": "separate", "body_name": "BoxB"}}),
        ]
    }

    #[test]
    fn multimaterial_assembly_mass_and_frequency_match_solidcraft_across_presets() {
        let mut cmds = box_pair_commands();
        cmds.push(json!({"command": "material.create", "params": {"name": "Alloy A", "density_g_cm3": 7.85, "physical_card": isotropic_card("Alloy A", 2.1e11, 0.3)}}));
        cmds.push(json!({"command": "material.create", "params": {"name": "Alloy B", "density_g_cm3": 2.70, "physical_card": isotropic_card("Alloy B", 7.0e10, 0.33)}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Alloy A"}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxB"], "material": "Alloy B"}}));

        let bytes = fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        // Compute SolidCraft's own total mass: V_A * rho_A + V_B * rho_B (in SI kg).
        let d_check = open_design(&bytes).unwrap();
        let v_a = d_check.body("BoxA").unwrap().measure().unwrap().volume;
        let v_b = d_check.body("BoxB").unwrap().measure().unwrap().volume;
        let expected_mass_kg = (v_a * 7850.0 + v_b * 2700.0) * 1e-9;
        assert!((expected_mass_kg - 0.01325).abs() < 1e-12, "{expected_mass_kg}");

        for preset in [Preset::MKgS, Preset::MmTonneS] {
            let mut s = Session { default_units: DisplaySystem::new(preset), ..Default::default() };
            s.execute("geometry.open", &json!({"path": path})).unwrap();
            let rep = s.execute("model.material.from_design", &json!({})).unwrap();
            assert_eq!(rep["created_materials"], 2, "{rep}");
            assert_eq!(rep["sections_created"], 2, "{rep}");
            assert_eq!(rep["missing_mechanical"], json!([]), "{rep}");

            // Mesh both solid bodies with hex elements (exact volume for boxes) and run solve.frequency.
            s.execute("mesh.hex.generate", &json!({"body": "BoxA", "size": 5.0})).unwrap();
            s.execute("mesh.hex.generate", &json!({"body": "BoxB", "size": 5.0})).unwrap();
            let face_a = s.design.as_ref().unwrap().body("BoxA").unwrap().faces()[0].name.clone();
            let face_b = s.design.as_ref().unwrap().body("BoxB").unwrap().faces()[0].name.clone();
            s.execute("model.set.create", &json!({"name": "fix_a", "geometry": [{"body": "BoxA", "face": face_a}]})).unwrap();
            s.execute("model.set.create", &json!({"name": "fix_b", "geometry": [{"body": "BoxB", "face": face_b}]})).unwrap();
            s.execute("model.boundary_condition.create", &json!({"name": "FixedA", "type": "fixed", "target": {"set": "fix_a"}})).unwrap();
            s.execute("model.boundary_condition.create", &json!({"name": "FixedB", "type": "fixed", "target": {"set": "fix_b"}})).unwrap();
            s.execute(
                "model.step.create",
                &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 2}, "boundary_conditions": ["FixedA", "FixedB"]}),
            )
            .unwrap();

            let freq = s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
            let raw_mass = freq["total_mass"].as_f64().unwrap();
            assert_eq!(freq["units"]["mass"].as_str(), Some(s.units().symbol(Quantity::Mass)));
            let solved_mass_kg = s.units().to_si(Quantity::Mass, raw_mass).unwrap();
            assert!(
                (solved_mass_kg - expected_mass_kg).abs() < 1e-9 * expected_mass_kg,
                "{preset:?}: solved {solved_mass_kg} kg vs SolidCraft {expected_mass_kg} kg"
            );
        }
    }

    #[test]
    fn missing_mechanical_is_signaled_by_name_never_guessed_and_manual_material_is_kept() {
        let mut cmds = box_pair_commands();
        // BoxA uses built-in "Steel" (density 7.85 g/cm^3, no mechanical data); BoxB uses density-only user material (no card).
        cmds.push(json!({"command": "material.create", "params": {"name": "DensityOnly", "density_g_cm3": 3.50}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Steel"}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxB"], "material": "DensityOnly"}}));

        let bytes = fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        let missing: Vec<&str> = r["missing_mechanical"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
        assert!(missing.contains(&"Steel") && missing.contains(&"DensityOnly"), "{r}");
        let steel = s.model.material("Steel").unwrap();
        assert_eq!(steel.density, Some(7850.0));
        assert!(steel.elastic.is_none());
        let d_only = s.model.material("DensityOnly").unwrap();
        assert_eq!(d_only.density, Some(3500.0));
        assert!(d_only.elastic.is_none());

        // Criterion 3: a manually created material in s.model.materials() is NOT overwritten.
        let mut s2 = Session::default();
        s2.execute("geometry.open", &json!({"path": path})).unwrap();
        let custom_steel = Material {
            density: Some(7900.0),
            elastic: Some(fieldcraft_model::Elastic::Isotropic { young: 2.0e11, poisson: 0.28 }),
            ..Material::default()
        };
        s2.model.add_material("Steel", custom_steel.clone()).unwrap();
        let r2 = s2.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(s2.model.material("Steel").unwrap(), &custom_steel);
        assert_eq!(r2["kept_materials"], 1, "{r2}");
        assert_eq!(r2["missing_mechanical"], json!(["DensityOnly"]), "{r2}");
        assert!(r2["warnings"].as_array().unwrap().iter().any(|w| w.as_str().is_some_and(|t| t.contains("kept untouched"))));
    }

    #[test]
    fn reopening_modified_design_updates_and_cleans_without_duplicates_and_supports_undo() {
        let setup_cmds = |assign_to: &str| {
            let mut cmds = box_pair_commands();
            cmds.push(json!({"command": "material.create", "params": {"name": "Mat A", "density_g_cm3": 7.85, "physical_card": isotropic_card("Mat A", 2.1e11, 0.3)}}));
            cmds.push(json!({"command": "material.create", "params": {"name": "Mat B", "density_g_cm3": 4.43, "physical_card": isotropic_card("Mat B", 1.1e11, 0.34)}}));
            cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA", "BoxB"], "material": assign_to}}));
            fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap()
        };

        let (dir, path) = crate::tests::design_file(&setup_cmds("Mat A"));
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let first = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(first["sections_created"], 1);
        assert_eq!(s.model.sections().len(), 1);
        assert_eq!(s.model.set("design_Mat_A").unwrap().geometry, vec![GeometryRef::body("BoxA").unwrap(), GeometryRef::body("BoxB").unwrap()]);

        // Idempotency check: running a second time creates nothing new and keeps everything intact.
        let second = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(second["created_materials"], 0);
        assert_eq!(second["sets_created"], 0);
        assert_eq!(second["sets_updated"], 0);
        assert_eq!(second["sections_created"], 0);

        // Modify the design so BoxA and BoxB move to Mat B (Mat A now has zero bodies!), reopen with model: "keep".
        std::fs::write(&path, setup_cmds("Mat B")).unwrap();
        s.execute("geometry.open", &json!({"path": path, "model": "keep"})).unwrap();
        let third = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(third["sections_created"], 1, "{third}");
        assert_eq!(third["sections_removed"], 1, "{third}");
        assert_eq!(third["sets_removed"], 1, "{third}");
        assert!(s.model.section("design_Mat_A").is_none());
        assert!(s.model.set("design_Mat_A").is_none());
        assert_eq!(s.model.sections().len(), 1);
        assert_eq!(s.model.set("design_Mat_B").unwrap().geometry, vec![GeometryRef::body("BoxA").unwrap(), GeometryRef::body("BoxB").unwrap()]);

        // Undo reverts `from_design` cleanly.
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.section("design_Mat_A").is_some());
        assert!(s.model.section("design_Mat_B").is_none());
        drop(dir);
    }

    /// What the user chose since the first run stays: another material given to a section of this
    /// command, and a section of their own over a body's mesh elements.
    #[test]
    fn a_section_given_another_material_and_one_on_mesh_elements_stay_the_users() {
        let mut cmds = box_pair_commands();
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Steel"}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxB"], "material": "Brass"}}));
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("model.material.from_design", &json!({})).unwrap();
        let mine = Material { density: Some(7000.0), ..Material::default() };
        s.model.add_material("Mine", mine).unwrap();
        let changed = Section { material: "Mine".into(), ..s.model.section("design_Steel").unwrap().clone() };
        s.model.replace_section("design_Steel", changed.clone()).unwrap();
        let again = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(again["skipped_existing_section"], json!(["BoxA"]), "{again}");
        assert_eq!(s.model.section("design_Steel"), Some(&changed));
        assert_eq!(s.model.sections().len(), 2);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("mesh.hex.generate", &json!({"body": "BoxA", "size": 5.0})).unwrap();
        let elements = s.model.body_elements("BoxA");
        assert!(!elements.is_empty());
        s.execute("model.set.create", &json!({"name": "Cells", "elements": elements})).unwrap();
        s.execute("model.material.create", &json!({"name": "Mine", "density": "7000 kg/m^3"})).unwrap();
        s.execute("model.section.create", &json!({"name": "OnCells", "set": "Cells", "material": "Mine", "kind": {"type": "solid"}})).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(r["skipped_existing_section"], json!(["BoxA"]), "{r}");
        assert_eq!(r["sections_created"], 1, "{r}");

        // A user section literally named `design_Steel` on Steel/BoxA survives both creation and re-run,
        // while another Steel body (`BoxB`) gets a fresh collision-suffixed managed section `design_Steel_2`.
        let mut steel_cmds = box_pair_commands();
        steel_cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA", "BoxB"], "material": "Steel"}}));
        std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": steel_cmds}).to_string()).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "density": "7850 kg/m^3"})).unwrap();
        s.execute("model.set.create", &json!({"name": "design_Steel", "geometry": [{"body": "BoxA"}]})).unwrap();
        s.execute("model.section.create", &json!({"name": "design_Steel", "set": "design_Steel", "material": "Steel", "kind": {"type": "solid"}}))
            .unwrap();
        let user_sec = s.model.section("design_Steel").unwrap().clone();
        let user_set = s.model.set("design_Steel").unwrap().clone();
        let first = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(first["skipped_existing_section"], json!(["BoxA"]), "{first}");
        assert!(!s.model.is_design_section("design_Steel"));
        assert!(s.model.is_design_section("design_Steel_2"));
        assert_eq!(s.model.section("design_Steel"), Some(&user_sec));
        assert_eq!(s.model.set("design_Steel"), Some(&user_set));
        // Re-running with different design materials never deletes or alters the user's `design_Steel`.
        let mut alt_cmds = box_pair_commands();
        alt_cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA", "BoxB"], "material": "Brass"}}));
        std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": alt_cmds}).to_string()).unwrap()).unwrap();
        s.execute("geometry.open", &json!({"path": path, "model": "keep"})).unwrap();
        let second = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(second["skipped_existing_section"], json!(["BoxA"]), "{second}");
        assert_eq!(s.model.section("design_Steel"), Some(&user_sec));
        assert_eq!(s.model.set("design_Steel"), Some(&user_set));
        assert!(s.model.section("design_Steel_2").is_none());
    }

    /// A material the design names without a density is asked for, and used once it is made by
    /// hand; one that differs from the design's says so.
    #[test]
    fn an_unknown_material_is_used_once_created_and_differences_are_named() {
        let mut cmds = box_pair_commands();
        cmds.push(json!({"command": "material.create", "params": {"name": "Alloy A", "density_g_cm3": 7.85, "physical_card": isotropic_card("Alloy A", 2.1e11, 0.3)}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Alloy A"}}));
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let warned = |r: &Value, text: &str| r["warnings"].as_array().unwrap().iter().any(|w| w.as_str().is_some_and(|w| w.contains(text)));
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let softer = Material {
            density: Some(7850.0),
            elastic: Some(fieldcraft_model::Elastic::Isotropic { young: 1.0e11, poisson: 0.3 }),
            ..Material::default()
        };
        s.model.add_material("Alloy_A", softer.clone()).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        assert!(warned(&r, "states other elastic constants"), "{r}");
        assert_eq!(s.model.material("Alloy_A"), Some(&softer));
        // BoxB has no material of its own: SolidCraft's default one, said to be so.
        assert!(warned(&r, "SolidCraft's default one"), "{r}");

        // The same design, naming for BoxA a material neither it nor SolidCraft defines.
        let mut text = String::new();
        let mut file = zip::ZipArchive::new(std::io::Cursor::new(&bytes)).unwrap();
        std::io::Read::read_to_string(&mut file.by_name("document.json").unwrap(), &mut text).unwrap();
        let mut document: Value = serde_json::from_str(&text).unwrap();
        assert_eq!(document["materials"]["BoxA"], "Alloy A", "{}", document["materials"]);
        document["materials"]["BoxA"] = json!("Mystery");
        std::fs::write(&path, document.to_string()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!((&r["missing_density"], &r["unassigned_bodies"]), (&json!(["Mystery"]), &json!(["BoxA"])), "{r}");
        assert!(s.model.material("Mystery").is_none());
        s.model.add_material("Mystery", softer.clone()).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!((&r["missing_density"], &r["unassigned_bodies"]), (&json!([]), &json!([])), "{r}");
        assert_eq!(s.model.section("design_Mystery").unwrap().material, "Mystery");
        assert_eq!(s.model.material("Mystery"), Some(&softer));
    }

    /// Materials whose names become the same one keep the model's names on the next run, also when
    /// the design lists its bodies in another order.
    #[test]
    fn colliding_names_are_stable_from_run_to_run() {
        let design = |first: &str, second: &str| {
            let mut cmds = box_pair_commands();
            cmds.push(json!({"command": "material.create", "params": {"name": "Alloy+1", "density_g_cm3": 7.85}}));
            cmds.push(json!({"command": "material.create", "params": {"name": "Alloy*1", "density_g_cm3": 2.70}}));
            cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": first}}));
            cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxB"], "material": second}}));
            fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap()
        };
        let (_dir, path) = crate::tests::design_file(&design("Alloy+1", "Alloy*1"));
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("model.material.from_design", &json!({})).unwrap();
        let (materials, sections) = (s.model.materials().clone(), s.model.sections().clone());
        assert_eq!(materials.keys().collect::<Vec<_>>(), ["Alloy_1", "Alloy_1_2"]);
        let again = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!((&again["created_materials"], &again["sets_updated"]), (&json!(0), &json!(0)), "{again}");
        assert_eq!((s.model.materials(), s.model.sections()), (&materials, &sections));

        std::fs::write(&path, design("Alloy*1", "Alloy+1")).unwrap();
        s.execute("geometry.open", &json!({"path": path, "model": "keep"})).unwrap();
        s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!((s.model.materials(), s.model.sections()), (&materials, &sections));
        let swapped = s.model.sections().values().find(|x| x.material == "Alloy_1_2").and_then(|x| s.model.set(&x.set)).unwrap();
        assert_eq!(swapped.geometry, vec![GeometryRef::body("BoxA").unwrap()]);

        // When one colliding member disappears from the design or `Alloy_1` is deleted, the surviving one keeps `Alloy_1_2`.
        let mut solo_cmds = box_pair_commands();
        solo_cmds.push(json!({"command": "material.create", "params": {"name": "Alloy*1", "density_g_cm3": 2.70}}));
        solo_cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Alloy*1"}}));
        std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": solo_cmds}).to_string()).unwrap()).unwrap();
        s.execute("geometry.open", &json!({"path": path, "model": "keep"})).unwrap();
        s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(s.model.section("design_Alloy_1_2").map(|x| x.material.as_str()), Some("Alloy_1_2"));
    }

    #[test]
    fn existing_user_sections_surface_bodies_partitions_and_collisions_are_handled_cleanly() {
        let mut cmds = box_pair_commands();
        cmds.push(json!({"command": "material.create", "params": {"name": "Alloy+1", "density_g_cm3": 7.85, "physical_card": isotropic_card("Alloy+1", 2.1e11, 0.3)}}));
        cmds.push(json!({"command": "material.create", "params": {"name": "Alloy*1", "density_g_cm3": 2.70, "physical_card": isotropic_card("Alloy*1", 7.0e10, 0.33)}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Alloy+1"}}));
        cmds.push(json!({"command": "material.assign", "params": {"bodies": ["BoxB"], "material": "Alloy*1"}}));

        let bytes = fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        // Partition BoxB into two cells; user creates a manual section covering BoxA.
        s.execute("geometry.datum", &json!({"name": "SplitX", "by": {"type": "offset", "plane": "yz", "offset": 40}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "P", "datum": "SplitX", "bodies": ["BoxB"]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "ManualMat", "elastic": {"type": "isotropic", "young": 1e11, "poisson": 0.3}, "density": 5000.0}),
        )
        .unwrap();
        s.execute("model.set.create", &json!({"name": "UserSet", "geometry": [{"body": "BoxA"}]})).unwrap();
        s.execute("model.section.create", &json!({"name": "UserSec", "set": "UserSet", "material": "ManualMat", "kind": {"type": "solid"}})).unwrap();

        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        // BoxA is skipped because UserSec already covers it; BoxB cells inherit Alloy*1 with disambiguated name.
        assert_eq!(r["skipped_existing_section"], json!(["BoxA"]), "{r}");
        assert_eq!(r["sections_created"], 1, "{r}");
        let mats = r["materials"].as_array().unwrap();
        assert_eq!(mats.len(), 1);
        assert_eq!(mats[0]["name"], "Alloy_1_2");
        let cell_names: Vec<&str> = mats[0]["bodies"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
        assert_eq!(cell_names.len(), 2, "{mats:?}");
        assert!(cell_names.iter().all(|n| n.starts_with("BoxB/")), "{cell_names:?}");
    }

    #[test]
    fn large_assembly_creates_one_section_per_material_and_scales() {
        let mut cmds = Vec::with_capacity(210);
        for name in ["MatAlpha", "MatBeta", "MatGamma"] {
            cmds.push(json!({
                "command": "material.create",
                "params": {"name": name, "density_g_cm3": 7.85, "physical_card": isotropic_card(name, 2.0e11, 0.3)}
            }));
        }
        let mut groups: [Vec<String>; 3] = Default::default();
        for i in 0..200 {
            let x = i * 20;
            let body = format!("Part_{i}");
            cmds.push(json!({
                "command": "solid.box",
                "params": {"length": 10, "width": 10, "height": 10, "corner": [x, 0, 0], "operation": "new_body", "touching": "separate", "body_name": body}
            }));
            groups[i % 3].push(body);
        }
        for (name, bodies) in [("MatAlpha", &groups[0]), ("MatBeta", &groups[1]), ("MatGamma", &groups[2])] {
            cmds.push(json!({"command": "material.assign", "params": {"bodies": bodies, "material": name}}));
        }

        let bytes = fieldcraft_geometry::script_design(&json!({"commands": cmds}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        // Per-material sets/sections (3), NEVER per-body sections (200)!
        assert_eq!(r["created_materials"], 3, "{r}");
        assert_eq!(r["sections_created"], 3, "{r}");
        assert_eq!(s.model.sections().len(), 3);
        let total_assigned: usize = s.model.sets().values().map(|set| set.geometry.len()).sum();
        assert_eq!(total_assigned, 200);
    }

    #[test]
    fn hostile_params_fail_cleanly_on_bodies_field() {
        let (_dir, path) =
            crate::tests::design_file(&fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(s.execute("model.material.from_design", &json!({"unknown": 1})).is_err());
        assert!(s.execute("model.material.from_design", &json!({"bodies": []})).is_err());
        assert!(s.execute("model.material.from_design", &json!({"bodies": ["NoSuchBody"]})).is_err());
        let body = s.design.as_ref().unwrap().bodies[0].name.clone();
        assert!(s.execute("model.material.from_design", &json!({"bodies": [body.clone(), body]})).is_err());
        assert!(s.execute("model.material.from_design", &json!({"bodies": "x"})).is_err());
    }

    #[test]
    fn exact_name_material_beats_numbered_alias_and_material_rename_drops_managed_marker() {
        let cmds = json!({"commands": [
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "BoxA"}},
            {"command": "material.assign", "params": {"bodies": ["BoxA"], "material": "Steel"}}
        ]});
        let bytes = fieldcraft_geometry::script_design(&cmds.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        // 1. Existing user `Steel` (density 7900 + elastic) is honored over unrelated `Steel_2` (density 7850).
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "density": 7900.0, "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}}),
        )
        .unwrap();
        s.execute("model.material.create", &json!({"name": "Steel_2", "density": 7850.0})).unwrap();
        let r = s.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(r["materials"][0]["name"], "Steel", "{r}");
        assert_eq!(r["materials"][0]["status"], "kept", "{r}");
        assert_eq!(s.model.section("design_Steel").map(|sec| sec.material.as_str()), Some("Steel"));

        // 2. Renaming the material of a managed section clears its managed marker so a rerun leaves it alone.
        let mut s2 = Session::default();
        s2.execute("geometry.open", &json!({"path": path})).unwrap();
        s2.execute("model.material.from_design", &json!({})).unwrap();
        assert!(s2.model.is_design_section("design_Steel"));
        s2.execute("model.rename", &json!({"kind": "material", "from": "Steel", "to": "MySteel"})).unwrap();
        assert!(!s2.model.is_design_section("design_Steel"));
        let r2 = s2.execute("model.material.from_design", &json!({})).unwrap();
        assert_eq!(r2["skipped_existing_section"], json!(["BoxA"]), "{r2}");
        assert_eq!(s2.model.section("design_Steel").map(|sec| sec.material.as_str()), Some("MySteel"));
    }
}
