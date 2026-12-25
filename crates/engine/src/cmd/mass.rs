//! The mass of the model from its mesh, sections and densities, before any solve
//! ([`fieldcraft_solver::model_mass`]).

use std::collections::BTreeMap;

use fieldcraft_fem::frame::{norm, sub};
use fieldcraft_fem::rotation::voigt;
use fieldcraft_geometry::Design;
use fieldcraft_model::first_few;
use fieldcraft_model::units::Quantity;
use fieldcraft_solver::{ElementGroup, MassBy, MassKind, MissingMembers, ModelMass, PointMasses, RigidMass, model_mass};
use serde_json::{Map, Value, json};

use super::solve::without_round_off;
use super::{listed, opt};
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, units};

pub const MASS: CommandSpec = CommandSpec {
    id: "model.mass",
    label: "Mass Properties",
    params: r#"{"by"?: "section|body|instance", "about"?: [x, y, z], "expected"?: {"mass": 1.5, "tolerance": 0.01}, "mass"?: "consistent|lumped"} — mass, volume, centre of mass and inertia of the meshed model from its sections and densities; needs no step and no solution, changes nothing. An inertia tensor is [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] about the centre of mass (`inertia_about`: about the point `about`), its products as tensor components, Ixy = −∫ x y dm, as in model.mass.create; `principal_inertia` are its principal moments, smallest first, about the unit vectors `principal_axes`. `by` adds the same for each section, body or part instance. Elements without a density or a section are named and left out of the sums, and sets a remesh made out of date are named in `stale_sets`, and sets with members that are not on the mesh in `missing_members` (`complete` is then false). `expected`: a mass to compare with; `agrees` when the model is complete and its mass is within the fraction `tolerance` of it. `mass` is the mass matrix, as in solve.frequency, which gives the same mass and centre"#,
    form: Some(super::forms::MODEL_MASS),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable],
    run,
};

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Expected {
    mass: f64,
    tolerance: f64,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let by = opt::<MassBy>(p, "by")?;
    let about = opt::<[f64; 3]>(p, "about")?;
    let expected = opt::<Expected>(p, "expected")?;
    if let Some(e) = &expected {
        if !(e.mass > 0.0 && e.mass.is_finite()) {
            return Err(EngineError::param("expected.mass", ProblemKind::NotPositive));
        }
        if !(e.tolerance > 0.0 && e.tolerance <= 1.0) {
            return Err(EngineError::param("expected.tolerance", ProblemKind::NotInRange { min: 0.0, max: 1.0 }));
        }
    }
    let kind = opt::<MassKind>(p, "mass")?.unwrap_or_default();
    let design = s.design.as_deref();
    let groupings: Vec<MassBy> = by.into_iter().chain(design.map(|_| MassBy::BodyVolume)).collect();
    let m = model_mass(&s.model, &groupings, kind)?;

    let mut out = body(&m.total, about)?;
    out.insert("volume".into(), json!(m.volume));
    out.insert("elements".into(), json!(m.elements));
    out.insert("complete".into(), json!(m.is_complete()));
    if let Some(about) = about {
        out.insert("about".into(), json!(about));
    }
    if let Some(by) = by {
        out.insert("by".into(), json!(by));
        let group = |g: &ElementGroup| -> Result<Value> {
            let mut row = body(&g.mass, about)?;
            row.insert("name".into(), json!(g.name));
            row.insert("volume".into(), json!(g.volume));
            row.insert("elements".into(), json!(g.elements));
            row.insert("without_density".into(), json!(g.without_density));
            Ok(Value::Object(row))
        };
        out.insert("groups".into(), m.groups.get(&by).into_iter().flatten().map(group).collect::<Result<_>>()?);
    }
    let point = |p: &PointMasses| -> Result<Value> {
        let mut row = body(&p.mass, about)?;
        row.insert("name".into(), json!(p.name));
        row.insert("nodes".into(), json!(p.nodes));
        Ok(Value::Object(row))
    };
    out.insert("point_masses".into(), m.points.iter().map(point).collect::<Result<_>>()?);
    let materials: Vec<Value> = m.without_density.iter().map(|(name, labels)| json!({"material": name, "elements": listed(labels)})).collect();
    out.insert("without_density".into(), json!(materials));
    out.insert("without_section".into(), listed(&m.without_section));
    out.insert("stale_sets".into(), m.stale_sets.keys().map(|s| json!(s)).collect());
    let missing = |(set, m): (&String, &MissingMembers)| json!({"set": set, "used_by": m.used_by, "missing": m.missing});
    out.insert("missing_members".into(), m.missing_members.iter().map(missing).collect());
    if let Some(e) = expected {
        let difference = m.total.mass() - e.mass;
        let relative = difference / e.mass;
        if !relative.is_finite() {
            return Err(EngineError::invalid("expected.mass", "is too small to compare the model's mass with"));
        }
        out.insert(
            "expected".into(),
            json!({
                "mass": e.mass,
                "tolerance": e.tolerance,
                "difference": difference,
                "relative_difference": relative,
                "agrees": m.is_complete() && difference.abs() <= e.tolerance * e.mass,
            }),
        );
    }
    let mut warnings = warnings(&m);
    warnings.extend(s.mesh_outdated());
    if let (Some(design), Some(meshes)) = (design, m.groups.get(&MassBy::BodyVolume)) {
        out.insert("design".into(), beside_design(design, meshes, &mut warnings)?);
    }
    out.insert("warnings".into(), json!(warnings));
    Ok(Value::Object(out))
}

/// A body's mass, centre and inertia. Products that cancelling left are 0. A tensor that is not
/// finite is refused: its components would be `null` in the reply.
fn body(m: &RigidMass, about: Option<[f64; 3]>) -> Result<Map<String, Value>> {
    let mut out = Map::new();
    let tensor = |j: [[f64; 3]; 3]| {
        let [xx, yy, zz, products @ ..] = voigt(&j);
        let trace = xx + yy + zz;
        let [xy, xz, yz] = without_round_off(products, trace);
        let all = [xx, yy, zz, xy, xz, yz];
        // The trace too: against an infinite one every product would pass as round-off.
        (trace.is_finite() && all.iter().all(|c| c.is_finite())).then(|| json!(all))
    };
    out.insert("mass".into(), json!(m.mass()));
    out.insert("center_of_mass".into(), json!((m.mass() > 0.0).then(|| m.center())));
    let inertia = tensor(m.inertia_about(m.center())).ok_or_else(|| EngineError::Params("the inertia of the model is not a finite number".into()))?;
    out.insert("inertia".into(), inertia);
    if let Some(p) = m.principal() {
        out.insert("principal_inertia".into(), json!(p.moments));
        out.insert("principal_axes".into(), json!(p.axes.map(|axis| without_round_off(axis, 1.0))));
    }
    if let Some(about) = about {
        let far = || EngineError::invalid("about", "is too far from the model: the inertia about it is not a finite number");
        out.insert("inertia_about".into(), tensor(m.inertia_about(about)).ok_or_else(far)?);
    }
    Ok(out)
}

/// A volume of the design beside that of its mesh, and their masses where every density is known: the
/// differences are the mesh's from the design.
fn beside(volume: [f64; 2], mass: Option<[RigidMass; 2]>) -> Value {
    let [design, mesh] = volume;
    let relative = |a: f64, b: f64| (b > 0.0).then(|| a / b - 1.0);
    let [own, meshed] = mass.map_or([None; 2], |m| m.map(|m| Some(m.mass())));
    let centers = mass.filter(|m| m.iter().all(|m| m.mass() > 0.0)).map(|m| m.map(|m| m.center()));
    json!({
        "volume": design,
        "mass": own,
        "center_of_mass": centers.map(|c| c[0]),
        "mesh_volume": mesh,
        "mesh_mass": meshed,
        "mesh_center_of_mass": centers.map(|c| c[1]),
        "volume_difference": relative(mesh, design),
        "mass_difference": own.zip(meshed).and_then(|(own, meshed)| relative(meshed, own)),
        "center_distance": centers.map(|[a, b]| norm(sub(a, b))),
    })
}

/// Only solids contribute to the comparison. A failed conversion is a missing measurement.
fn solid_volume(name: &str, volume: f64, warnings: &mut Vec<String>) -> Option<f64> {
    match units::geometry().to_si(Quantity::Volume, volume) {
        Ok(v) => (v > 0.0).then_some(v),
        Err(e) => {
            warnings.push(format!("body `{name}` of the design: cannot convert its volume to SI: {e}"));
            None
        }
    }
}

/// The solid bodies of the open design beside their `meshes`, one by one and together. A body's
/// mass is its volume times the density of its elements (their mean, where they have several). Of a
/// body with elements of no section only a part is weighed: `without_section` counts them.
fn beside_design(design: &Design, meshes: &[ElementGroup], warnings: &mut Vec<String>) -> Result<Value> {
    let meshes: BTreeMap<&str, &ElementGroup> = meshes.iter().filter_map(|g| Some((g.name.as_deref()?, g))).collect();
    let (mut bodies, mut without_mesh) = (Vec::new(), Vec::new());
    let (mut volumes, mut masses) = ([0.0; 2], Some([RigidMass::default(); 2]));
    let mut without_section = 0;
    for body in &design.bodies {
        fieldcraft_model::progress::check()?;
        let measure = match body.measure() {
            Ok(m) => m,
            Err(e) => {
                warnings.push(format!("body `{}` of the design cannot be measured: {e}", body.name));
                continue;
            }
        };
        let Some(volume) = solid_volume(&body.name, measure.volume, warnings) else {
            continue;
        };
        let Some(mesh) = meshes.get(body.name.as_str()) else {
            without_mesh.push(body.name.as_str());
            continue;
        };
        let weighed = mesh.without_density == 0 && mesh.volume > 0.0;
        let density = mesh.mass.mass() / mesh.volume;
        let mass = weighed.then(|| [RigidMass::at_point(density * volume, units::geometry_point(measure.centroid)), mesh.mass]);
        let mut row = beside([volume, mesh.volume], mass);
        row["name"] = json!(body.name);
        row["without_section"] = json!(mesh.without_section);
        if mesh.without_section > 0 {
            warnings.push(format!(
                "body `{}`: {} elements of its mesh have no section, so a part of the mesh is compared with the whole body",
                body.name, mesh.without_section
            ));
        }
        without_section += mesh.without_section;
        bodies.push(row);
        volumes = [volumes[0] + volume, volumes[1] + mesh.volume];
        masses = masses.zip(mass).map(|([a, b], [c, d])| [[a, c].into_iter().sum(), [b, d].into_iter().sum()]);
    }
    let mut out = beside(volumes, masses.filter(|_| !bodies.is_empty()));
    out["bodies"] = json!(bodies);
    out["without_mesh"] = json!(without_mesh);
    out["without_section"] = json!(without_section);
    Ok(out)
}

/// Missing members of a set that a warning names.
const SHOWN: usize = 5;

/// What the sums leave out, or count in one way of several.
fn warnings(m: &ModelMass) -> Vec<String> {
    let labels = |l: &[u32]| first_few(l.iter().map(u32::to_string));
    let mut out: Vec<String> = m
        .without_density
        .iter()
        .map(|(name, l)| format!("material `{name}` has no density: the mass of its {} elements ({}) is not in the sum", l.len(), labels(l)))
        .collect();
    if !m.without_section.is_empty() {
        let l = &m.without_section;
        out.push(format!("{} elements have no section ({}): their mass is not in the sum", l.len(), labels(l)));
    }
    if !m.in_two_sections.is_empty() {
        let l = &m.in_two_sections;
        out.push(format!("{} elements are in more than one section ({}): each is counted once, in the first by name", l.len(), labels(l)));
    }
    for (set, users) in &m.stale_sets {
        out.push(format!(
            "set `{set}` of {} lists labels of a mesh that a remesh replaced: other elements are counted; define it again (by geometry, which follows a remesh)",
            users.join(", ")
        ));
    }
    for (set, m) in &m.missing_members {
        // The list is cut already, so the rest cannot be counted.
        let more = if m.missing.len() > SHOWN { ", and more" } else { "" };
        let first: Vec<&str> = m.missing.iter().take(SHOWN).map(String::as_str).collect();
        out.push(format!("set `{set}` of {}: {}{more}; what is missing is not in the sum", m.used_by.join(", "), first.join(", ")));
    }
    if m.fluid_cells > 0 {
        out.push(format!("{} cells of fluid regions are not structure and are not counted", m.fluid_cells));
    }
    out
}

#[cfg(test)]
mod tests;
