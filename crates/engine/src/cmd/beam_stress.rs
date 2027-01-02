//! `results.beam.stress`: the stress in beam sections from all six section forces
//! ([`fieldcraft_fem::profile_stress`]) along the members they make, normal and von Mises, and the factor of
//! safety of the material's yield strength against von Mises' stress.
//!
//! What no beam theory gives without a model of the joint is left out, and every reply and picture says so
//! ([`BEYOND`]); a picture of the normal stress alone says that shear is ([`LEFT_OUT`]).
//!
//! A section of any shape is solved once on a mesh of its outline ([`fieldcraft_solver::section`]) and kept for the
//! next command or picture. The zones at its sharp inner corners whose shear is not read are named with their size
//! ([`corner_notes`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, PoisonError};

use fieldcraft_fem::beam_stress::Fibre;
use fieldcraft_fem::profile_stress::ProfileStress;
use fieldcraft_fem::section_field::SectionField;
use fieldcraft_model::units::{Quantity as Q, format_number};
use fieldcraft_model::{BeamProfile, DisplaySystem, Elastic, Model, SectionKind, SectionOutline};
use fieldcraft_render::Vec3;
use fieldcraft_solver::{BeamResult, section};
use serde_json::{Value, json};

use super::beam_diagram::{Part, chosen, members, static_step};
use super::results::{Cell, Table};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// What the von Mises stress leaves out, as replies and pictures say it.
pub(crate) const BEYOND: &str = "Restrained warping and local stress at joints are not included";
/// What the normal stress alone leaves out.
pub(crate) const LEFT_OUT: &str = "Shear and torsion are not included";
/// Stations per two-node element the stress is looked at, besides the peaks between them: in the table, the solve's
/// summary and the picture alike. The peaks are a straight member's; where the cuts turn along an element the largest
/// may be between two stations, near one of them.
pub(crate) const STATIONS: usize = 17;
/// Most elements a reply covers: with its stations and peaks, about as many points as a table of forces.
const MAX_BEAMS: usize = 20_000;
/// About the most elements an outline is solved on for its stress: every station of every beam looks at all their nodes.
/// An outline kept with a finer mesh, for its properties, takes larger elements here.
const ELEMENTS: f64 = 20_000.0;
/// The most its mesher may make of it.
const MAX_ELEMENTS: usize = 400_000;
/// Solved outlines kept, or as many as the model has up to [`MOST_KEPT`], so that looking at every section solves none
/// of them again.
const KEPT: usize = 16;
/// The most kept, at some 1 MB each: a model with more outlines solves those over it each time.
const MOST_KEPT: usize = 256;
/// The share of a section's area from which the zones at its corners are said to hide stress: a choice of when it is
/// worth a line.
const HIDDEN: f64 = 0.1;

pub const STRESS: CommandSpec = CommandSpec {
    id: "results.beam.stress",
    label: "Beam Stress",
    params: r#"{"step": "Load", "elements": [1, 2, 3] | "set": "girder" (default every beam), "path": "stress.csv"} — the stress in the beams' sections from all six section forces, along the members results.beam.diagram gives (static steps): the normal stress σ = N/A + M_y z/I_y − M_z y/I_z, and von Mises' √(σ² + 3τ²) with τ the shear stress of V_y, V_z and T over the section. `von_mises` is the largest of it, `max` and `min` the most tensile and the most compressive normal stress: value, element, `s` along the member, `y` and `z` in the section's axes and the point `xyz`; on two-node elements the peaks of the normal stress between nodes are included. `safety_factor` is the least yield strength (model.material.strength) over the von Mises stress, with where; "infinity" without stress. Each member gives the same and, per point, `s`, `element`, `stress_max`, `stress_min` and `von_mises_max` (null where it is not assessed). Not included, as `left_out` repeats: the normal stress of restrained warping and what a joint, a hole or a load raises near itself. Rectangle, circle, pipe, I and box profiles have it by formulas, an `outline` profile (model.section.outline.create) from a solution on a mesh of it, whose shear is not read right at sharp inner corners: `warnings` gives how near, and counts the beams left out of the stress (a `general` profile has no outline), those without von Mises and safety factor (a pipe under pressure, whose hoop stress is not in it, and an I with a web wider than half its flanges, whose shear is not supported yet) and those without a yield strength. `path` also writes a CSV file: member,element,s,x,y,z,stress_max,stress_min,von_mises,safety_factor"#,
    form: Some(super::forms::RESULTS_BEAM_STRESS),
    kind: CommandKind::Session,
    requires: &[crate::requirement::Requirement::Result],
    run: stress,
};

/// What a beam's section and material say about its stress.
#[derive(Clone, Debug)]
pub(crate) struct Assessed {
    /// `None` without an outline (a `general` profile), and where solving one failed.
    pub(crate) fibres: Option<ProfileStress>,
    /// The section's name.
    section: String,
    /// Why an outline could not be solved.
    unsolved: Option<String>,
    material: String,
    yield_strength: Option<f64>,
}

/// An outline's stress field, or why it has none.
type Field = std::result::Result<Arc<SectionField>, String>;

/// The field of `outline`, whose area is `area`: solved the first time, then kept among the `most` last asked for. `Err` only
/// when cancelled.
fn field(outline: &SectionOutline, area: f64, most: usize) -> Result<Field> {
    /// The last asked for last. What is solved depends on the outline alone, so a model that changes needs no clearing.
    static SOLVED: Mutex<Vec<(SectionOutline, Field)>> = Mutex::new(Vec::new());
    let kept = || SOLVED.lock().unwrap_or_else(PoisonError::into_inner);
    {
        let mut kept = kept();
        if let Some(at) = kept.iter().position(|(o, _)| o == outline) {
            let own = kept.remove(at);
            let found = own.1.clone();
            kept.push(own);
            return Ok(found);
        }
    }
    // Equilateral triangles of side h cover √3 h²/4 each.
    let size = outline.size.max(libm::sqrt(4.0 * area / (3f64.sqrt() * ELEMENTS)));
    let opts = section::Options { size, max_elements: MAX_ELEMENTS, max_factor_entries: fieldcraft_solver::Limits::default().max_factor_entries };
    let found = match section::solve(&outline.loops, &opts).map_err(super::define::section_error) {
        Ok(solved) => Ok(solved.field),
        Err(e) if e.is_cancelled() => return Err(e),
        Err(e) => Err(e.to_string()),
    };
    let mut kept = kept();
    let over = (kept.len() + 1).saturating_sub(most);
    drop(kept.drain(..over));
    kept.push((outline.clone(), found.clone()));
    Ok(found)
}

/// The sections of the model's beams, by element. Refuses an element of two beam sections, whose
/// stress would depend on which is meant.
pub(crate) fn assessed(model: &Model) -> Result<BTreeMap<u32, Assessed>> {
    let mut out = BTreeMap::new();
    let outlines = model.sections().keys().filter(|name| model.section_outline(name).is_some()).count();
    for (name, section) in model.sections() {
        let SectionKind::Beam { profile, .. } = &section.kind else { continue };
        // The solver takes beams of isotropic material only.
        let poisson = match model.material(&section.material).and_then(|m| m.elastic) {
            Some(Elastic::Isotropic { poisson, .. }) => Some(poisson),
            _ => None,
        };
        let (fibres, unsolved) = match (profile, model.section_outline(name), poisson) {
            (_, _, None) => (None, None),
            (BeamProfile::Outline { area, .. }, Some(outline), Some(poisson)) => match field(outline, *area, outlines.clamp(KEPT, MOST_KEPT))? {
                Ok(field) => (Some(ProfileStress::solved(field.with_poisson(poisson))), None),
                Err(why) => (None, Some(why)),
            },
            (_, _, Some(poisson)) => (ProfileStress::formulas(profile, poisson), None),
        };
        let own = Assessed {
            fibres,
            section: name.clone(),
            unsolved,
            material: section.material.clone(),
            yield_strength: model.material(&section.material).and_then(|m| m.strength).map(|s| s.yield_strength),
        };
        for element in model.resolve_set(&section.set)?.elements {
            if out.insert(element, own.clone()).is_some() {
                return Err(EngineError::Params(format!("beam element {element} has two beam sections: its stress is not defined")));
            }
        }
    }
    Ok(out)
}

/// The stress at one point of a member.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Sample {
    pub(crate) t: f64,
    pub(crate) max: Fibre,
    pub(crate) min: Fibre,
    /// The largest and the smallest von Mises stress in the section; `None` without one ([`Assessed::equivalent`]).
    pub(crate) von_mises: Option<[Fibre; 2]>,
    /// Yield strength over the largest von Mises stress; `None` where it is not assessed.
    pub(crate) factor: Option<f64>,
}

impl Assessed {
    /// Whether `beam` has a von Mises stress: not a pipe under pressure, whose hoop and radial stresses are not in
    /// its section forces, nor an I with a web too thick for its shear stresses to be known.
    pub(crate) fn equivalent(&self, beam: &BeamResult) -> bool {
        beam.pipe.is_none() && self.fibres.as_ref().is_some_and(ProfileStress::has_shear)
    }

    /// The yield strength `beam` is held against: none without a von Mises stress.
    pub(crate) fn strength(&self, beam: &BeamResult) -> Option<f64> {
        self.yield_strength.filter(|_| self.equivalent(beam))
    }

    /// The stress along `part`, at `stations` points and the peaks between them.
    pub(crate) fn along(&self, model: &Model, part: &Part<'_>, stations: usize) -> Result<Vec<Sample>> {
        let Some(fibres) = self.fibres.as_ref().map(|f| f.read(part.reversed)) else { return Ok(Vec::new()) };
        let (cuts, strength, equivalent) = (part.cuts(model)?, self.strength(part.beam), self.equivalent(part.beam));
        let sample = |t: f64| {
            let forces = cuts.along(t);
            let [max, min] = fibres.extremes(forces);
            let von_mises = equivalent.then(|| fibres.equivalents(forces));
            Sample { t, max, min, von_mises, factor: von_mises.and_then(|[most, _]| Some(strength? / most.stress)) }
        };
        Ok(part.fractions(model, stations, |f, long| fibres.peaks(f, long))?.into_iter().map(sample).collect())
    }
}

fn count(n: usize) -> String {
    if n == 1 { "1 beam".to_string() } else { format!("{n} beams") }
}

/// The beams without a stress because their section's outline could not be solved, and why.
fn unsolved(beams: &[&BeamResult], sections: &BTreeMap<u32, Assessed>) -> Vec<String> {
    let mut out = BTreeMap::new();
    for own in beams.iter().filter_map(|b| sections.get(&b.label)) {
        if let Some(why) = &own.unsolved {
            out.entry(own.section.as_str()).or_insert((0usize, why)).0 += 1;
        }
    }
    out.into_iter().map(|(name, (n, why))| format!("{} left out: section `{name}` could not be solved: {why}", count(n))).collect()
}

/// The beams without a stress, with `equivalent` those without von Mises' and with `factor` those without a safety
/// factor, in words, and with `equivalent` where an outline's shear is not read, in `units`.
pub(crate) fn notes(beams: &[&BeamResult], sections: &BTreeMap<u32, Assessed>, equivalent: bool, factor: bool, units: &DisplaySystem) -> Vec<String> {
    let (mut shapeless, mut pressed, mut thick) = (0usize, 0usize, 0usize);
    let (mut weak, mut materials) = (0usize, BTreeSet::new());
    let mut outlines = BTreeMap::new();
    for b in beams {
        let own = sections.get(&b.label);
        if let Some(a) = own
            && let Some(solved) = a.fibres.as_ref().and_then(ProfileStress::section)
        {
            outlines.insert(a.section.as_str(), solved.field());
        }
        match own {
            None => shapeless += 1,
            // Said below, by section.
            Some(a) if a.unsolved.is_some() => {}
            Some(a) if a.fibres.is_none() => shapeless += 1,
            Some(_) if b.pipe.is_some() => pressed += 1,
            Some(a) if !a.equivalent(b) => thick += 1,
            Some(a) if a.yield_strength.is_none() => {
                weak += 1;
                materials.insert(a.material.as_str());
            }
            Some(_) => {}
        }
    }
    let mut out = Vec::new();
    if shapeless > 0 {
        out.push(format!("{} left out: a general profile has no outline to find a stress on", count(shapeless)));
    }
    out.extend(unsolved(beams, sections));
    if equivalent {
        out.extend(outlines.into_iter().flat_map(|(name, field)| corner_notes(name, field, units)));
    }
    if equivalent && pressed > 0 {
        out.push(format!("{} without a von Mises stress: a pipe under pressure also has a hoop stress", count(pressed)));
    }
    if equivalent && thick > 0 {
        out.push(format!(
            "{} without a von Mises stress: not supported yet for an I whose web is wider than half its flanges, where it would read low",
            count(thick)
        ));
    }
    if factor && weak > 0 {
        let names: Vec<&str> = materials.into_iter().collect();
        out.push(format!("{} without a safety factor: no yield strength for {}", count(weak), names.join(", ")));
    }
    out
}

/// Where the shear of section `name` is not read: at its sharp inner corners, and whether that is much of it.
fn corner_notes(name: &str, field: &SectionField, units: &DisplaySystem) -> Vec<String> {
    let zones = field.zones();
    if zones.is_empty() {
        return Vec::new();
    }
    let radius = zones.iter().map(|z| z.radius).fold(0.0, f64::max);
    let within = Q::Length.format(radius, units).unwrap_or_else(|_| format!("{} m", format_number(radius)));
    let corners = if zones.len() == 1 { "its sharp inner corner".to_string() } else { format!("its {} sharp inner corners", zones.len()) };
    let mut out = vec![format!("Section `{name}`: shear is not read within {within} of {corners}")];
    if field.left_out() > HIDDEN {
        out.push(format!("Section `{name}`: that is {:.0} % of its area; its von Mises stress may be too low", 100.0 * field.left_out()));
    }
    out
}

/// Said when the shear and torsion that are left out could change a von Mises stress by more than 5 %: from a third
/// of the largest normal stress on, √(1 + 1/9) = 1.05. A shaft that only twists has no normal stress at all.
pub(crate) fn shear_note(model: &Model, beams: &[&BeamResult], sections: &BTreeMap<u32, Assessed>) -> Result<Option<String>> {
    let (mut normal, mut shear) = (0.0f64, None::<(f64, u32)>);
    for part in members(model, beams)?.iter().flatten() {
        let Some(own) = sections.get(&part.beam.label) else { continue };
        let Some(fibres) = &own.fibres else { continue };
        normal = own.along(model, part, 2)?.iter().fold(normal, |m, q| m.max(q.max.stress.abs()).max(q.min.stress.abs()));
        // Along an element shear and torque are lines: largest at an end.
        let cuts = part.cuts(model)?;
        let fibres = fibres.read(part.reversed);
        for forces in [0.0, 1.0].map(|t| cuts.along(t)) {
            let v = fibres.shear_measure(forces);
            if shear.is_none_or(|(s, _)| v > s) {
                shear = Some((v, part.beam.label));
            }
        }
    }
    Ok(shear.filter(|(v, _)| *v > normal / 3.0).map(|(_, beam)| format!("Shear or torsion is large here, most in beam {beam}")))
}

/// The largest von Mises stress in the sections of `beams` and its element, and which beams it leaves out because their
/// section could not be solved.
pub(crate) fn largest(model: &Model, beams: &[&BeamResult]) -> Result<(Option<(f64, u32)>, Vec<String>)> {
    let sections = assessed(model)?;
    let mut out: Option<(f64, u32)> = None;
    for part in members(model, beams)?.iter().flatten() {
        let Some(own) = sections.get(&part.beam.label) else { continue };
        for [most, _] in own.along(model, part, STATIONS)?.iter().filter_map(|s| s.von_mises) {
            if out.is_none_or(|(v, _)| most.stress > v) {
                out = Some((most.stress, part.beam.label));
            }
        }
    }
    Ok((out, unsolved(beams, &sections)))
}

/// A place along a member, and the best of several by value.
#[derive(Clone, Copy)]
struct Found {
    value: f64,
    element: u32,
    s: f64,
    fibre: Fibre,
    xyz: [f64; 3],
}

impl Found {
    fn json(&self) -> Value {
        json!({"value": self.value, "element": self.element, "s": self.s, "y": self.fibre.y, "z": self.fibre.z, "xyz": self.xyz})
    }

    /// As a safety factor: infinite where nothing is stressed.
    fn factor(&self) -> Value {
        let mut out = self.json();
        if !self.value.is_finite() {
            out["value"] = json!("infinity");
        }
        out
    }
}

fn keep(best: &mut Option<Found>, found: Found, better: fn(f64, f64) -> bool) {
    if best.is_none_or(|b| better(found.value, b.value)) {
        *best = Some(found);
    }
}

/// The largest normal stress, the smallest, the largest von Mises stress and the least safety factor.
#[derive(Clone, Copy, Default)]
struct Worst {
    von_mises: Option<Found>,
    max: Option<Found>,
    min: Option<Found>,
    factor: Option<Found>,
}

impl Worst {
    fn take(&mut self, other: &Worst) {
        for (best, found, better) in [
            (&mut self.max, other.max, (|a, b| a > b) as fn(f64, f64) -> bool),
            (&mut self.min, other.min, |a, b| a < b),
            (&mut self.von_mises, other.von_mises, |a, b| a > b),
            (&mut self.factor, other.factor, |a, b| a < b),
        ] {
            if let Some(found) = found {
                keep(best, found, better);
            }
        }
    }

    fn write(&self, out: &mut Value) {
        out["max"] = json!(self.max.map(|f| f.json()));
        out["min"] = json!(self.min.map(|f| f.json()));
        out["von_mises"] = json!(self.von_mises.map(|f| f.json()));
        out["safety_factor"] = json!(self.factor.map(|f| f.factor()));
    }
}

fn stress(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r) = static_step(s, p, "results.beam.stress")?;
    let beams = chosen(s, r, &step, p)?;
    if beams.len() > MAX_BEAMS {
        return Err(EngineError::invalid("set", format!("{} beams are more than {MAX_BEAMS} at once: name a set", beams.len())));
    }
    let sections = assessed(&s.model)?;
    let warnings = notes(&beams, &sections, true, true, s.units());
    let path = p.get("path").filter(|v| !v.is_null()).map(|_| super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)).transpose()?;
    let shown = |q, v: f64| s.units().express(q, v).map(Cell::Number).map_err(|e| EngineError::Params(e.to_string()));
    let (mut overall, mut list, mut rows) = (Worst::default(), Vec::new(), Vec::new());
    for (m, member) in members(&s.model, &beams)?.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let (mut worst, mut start) = (Worst::default(), 0.0);
        let (mut at, mut element, mut max, mut min, mut equivalent) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for part in member {
            let (label, long) = (part.beam.label, part.length(&s.model)?);
            let samples = sections.get(&label).map(|a| a.along(&s.model, part, STATIONS)).transpose()?.unwrap_or_default();
            let ends = part.ends.map(|n| s.model.node(n).map(|n| Vec3::from(n.xyz)).unwrap_or(Vec3::ZERO));
            let cuts = part.cuts(&s.model)?;
            for q in samples {
                let [_, y, z] = cuts.axes(q.t).map(Vec3::from);
                let point = |p: Vec3| [p.x, p.y, p.z];
                let axis = ends[0] + (ends[1] - ends[0]) * q.t;
                let place =
                    |value: f64, f: Fibre| Found { value, element: label, s: start + q.t * long, fibre: f, xyz: point(axis + y * f.y + z * f.z) };
                let most = q.von_mises.map(|[most, _]| most);
                worst.take(&Worst {
                    max: Some(place(q.max.stress, q.max)),
                    min: Some(place(q.min.stress, q.min)),
                    von_mises: most.map(|f| place(f.stress, f)),
                    factor: q.factor.zip(most).map(|(v, f)| place(v, f)),
                });
                at.push(start + q.t * long);
                element.push(label);
                max.push(q.max.stress);
                min.push(q.min.stress);
                equivalent.push(most.map(|f| f.stress));
                if path.is_some() {
                    let mut row = vec![Cell::Number((m + 1) as f64), Cell::Number(f64::from(label)), shown(Q::Length, start + q.t * long)?];
                    for v in [axis.x, axis.y, axis.z] {
                        row.push(shown(Q::Length, v)?);
                    }
                    row.extend([shown(Q::Pressure, q.max.stress)?, shown(Q::Pressure, q.min.stress)?]);
                    row.push(most.map_or(Ok(Cell::Empty), |f| shown(Q::Pressure, f.stress))?);
                    row.push(match q.factor {
                        Some(f) if f.is_finite() => Cell::Number(f),
                        Some(_) => Cell::Text("infinity".into()),
                        None => Cell::Empty,
                    });
                    rows.push(row);
                }
            }
            start += long;
        }
        overall.take(&worst);
        let mut row = json!({
            "elements": member.iter().map(|p| p.beam.label).collect::<Vec<_>>(),
            "nodes": [member.first().map(|p| p.ends[0]), member.last().map(|p| p.ends[1])],
            "length": start, "s": at, "element": element, "stress_max": max, "stress_min": min, "von_mises_max": equivalent,
        });
        worst.write(&mut row);
        list.push(row);
    }
    let mut reply = json!({"step": step, "stress": "von Mises and normal stress from all six section forces", "left_out": BEYOND, "members": list, "warnings": warnings});
    overall.write(&mut reply);
    if let Some(path) = path {
        let header = ["member", "element", "s", "x", "y", "z", "stress_max", "stress_min", "von_mises", "safety_factor"].map(str::to_owned).to_vec();
        let table = Table { header, rows };
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), table.csv().as_bytes())?;
        reply["path"] = json!(path);
        reply["rows"] = json!(table.rows.len());
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 2000 long cantilever of `profile` along X, clamped at 0, in steel of 235 MPa, with a
    /// force at its tip, in mm, N and MPa. Its elements are numbered both ways.
    fn cantilever(profile: Value, force: [f64; 3]) -> Session {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [700, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [2000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [2, 1]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [3]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.material.strength", "params": {"name": "Steel", "yield": 235}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": profile, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "P", "type": "force", "target": {"set": "tip"}, "vector": force}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["P"]}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s
    }

    fn close(v: &Value, want: f64) {
        let got = v.as_f64().unwrap_or(f64::NAN);
        assert!((got - want).abs() <= 1e-8 * want.abs().max(1.0), "{got}, not {want}");
    }

    /// Every profile against its hand formula at the clamp, under 5 kN pull, 300 N sideways and
    /// 800 N down: M_y = 1.6e6 pulls on top, M_z = 0.6e6 on the −y side... of a force along +y.
    /// σ = N/A + M_y/W_y + M_z/W_z at the corner (0, −b/2, h/2); a round section at
    /// √(M_y² + M_z²)/W. The factor is 235 over the larger magnitude.
    #[test]
    fn every_profiles_stress_at_the_clamp_matches_the_hand_formula() {
        let pi = std::f64::consts::PI;
        let (n, my, mz) = (5000.0, 800.0 * 2000.0, 300.0 * 2000.0);
        let i_y = (100.0 * 8.0e6 - 94.0 * 5_832_000.0) / 12.0;
        let i_z = (2.0e7 + 180.0 * 216.0) / 12.0;
        let (b_y, b_z) = ((80.0 * 1_728_000.0 - 70.0 * 1_331_000.0) / 12.0, (120.0 * 512_000.0 - 110.0 * 343_000.0) / 12.0);
        // Area, W_y, W_z and the corner; round ones their radius.
        let corners = [
            (json!({"type": "rectangle", "width": 60, "height": 90}), 5400.0, 81_000.0, 54_000.0, 30.0, 45.0),
            (json!({"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}), 3080.0, i_y / 100.0, i_z / 50.0, 50.0, 100.0),
            (json!({"type": "box", "width": 80, "height": 120, "thickness": 5}), 1900.0, b_y / 60.0, b_z / 40.0, 40.0, 60.0),
        ];
        for (profile, area, wy, wz, y, z) in corners {
            let mut s = cantilever(profile, [n, 300.0, -800.0]);
            let r = s.execute("results.beam.stress", &json!({})).unwrap();
            let bending = my / wy + mz / wz;
            close(&r["max"]["value"], n / area + bending);
            close(&r["min"]["value"], n / area - bending);
            // Von Mises is at least the normal stress, and here little more: the shear is small.
            let equivalent = r["von_mises"]["value"].as_f64().unwrap();
            assert!((1.0 - 1e-9..1.02).contains(&(equivalent / (n / area + bending))), "{r}");
            close(&r["safety_factor"]["value"], 235.0 / equivalent);
            for (k, want) in [0.0, -y, z].into_iter().enumerate() {
                close(&r["max"]["xyz"][k], want);
            }
            assert_eq!(
                (&r["max"]["element"], r["left_out"].as_str(), r["warnings"].as_array().map(Vec::len)),
                (&json!(1), Some(BEYOND), Some(0)),
                "{r}"
            );
        }
        for (profile, area, w, radius) in [
            (json!({"type": "circle", "radius": 40}), 1600.0 * pi, 16_000.0 * pi, 40.0),
            (json!({"type": "pipe", "radius": 50, "thickness": 5}), 475.0 * pi, (6_250_000.0 - 4_100_625.0) * pi / 200.0, 50.0),
        ] {
            let mut s = cantilever(profile, [n, 300.0, -800.0]);
            let r = s.execute("results.beam.stress", &json!({})).unwrap();
            let m = libm::hypot(my, mz);
            close(&r["max"]["value"], n / area + m / w);
            close(&r["min"]["value"], n / area - m / w);
            close(&r["max"]["xyz"][1], -radius * mz / m);
            close(&r["max"]["xyz"][2], radius * my / m);
        }
    }

    /// The same cantilever as a solid of hex20 elements: away from its ends the solved stress at
    /// the top edge is the beam's. Two models of one part, solved apart.
    #[test]
    fn a_solid_of_the_same_bar_has_the_stress_of_the_beam() {
        let mut s = cantilever(json!({"type": "rectangle", "width": 60, "height": 90}), [5000.0, 300.0, -800.0]);
        let r = s.execute("results.beam.stress", &json!({})).unwrap();
        let mut solid = Session::default();
        solid
            .run_script(&json!([
                {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex20", "corners": [[0,-30,-45],[2000,-30,-45],[2000,30,-45],[0,30,-45],[0,-30,45],[2000,-30,45],[2000,30,45],[0,30,45]], "divisions": [20, 2, 2], "faces": {"6": "root", "4": "tip"}}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
                {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Bar", "face": "root"}]}},
                {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Bar", "face": "tip"}]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
                {"command": "model.load.create", "params": {"name": "P", "type": "force", "target": {"set": "tip"}, "vector": [5000, 300, -800]}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["P"]}}
            ]))
            .unwrap();
        solid.execute("solve.static", &json!({})).unwrap();
        let probe = solid.execute("solve.probe", &json!({"step": "Load", "at": [[1000, -30, 45], [1000, 30, -45]]})).unwrap();
        // σ falls linearly to N/A at the tip: at 1000 half the bending is left.
        let (root, axial) = (r["max"]["value"].as_f64().unwrap(), 5000.0 / 5400.0);
        for (k, sign) in [(0, 1.0), (1, -1.0)] {
            let got = probe["nodes"][k]["stress"][0].as_f64().unwrap();
            let want = axial + sign * (root - axial) / 2.0;
            assert!((got / want - 1.0).abs() < 2e-3, "{got}, beam {want}");
        }
    }

    /// A shaft that twists has no normal stress, and a stub shears more than it bends: the picture of the normal stress
    /// says that what it leaves out is large. A slender beam says nothing.
    #[test]
    fn a_shaft_that_twists_is_said() {
        let said = |s: &mut Session| {
            let picture = s.execute("results.beam.show", &json!({"quantity": "stress"})).unwrap()["beams"]["notes"].to_string();
            picture.contains("Shear or torsion is large here, most in beam ")
        };
        let round = json!({"type": "circle", "radius": 40});
        let mut s = cantilever(round.clone(), [0.0, 0.0, -800.0]);
        assert!(!said(&mut s));
        s.execute("model.load.create", &json!({"name": "T", "type": "moment", "target": {"set": "tip"}, "vector": [2.0e6, 0, 0]})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Load", "loads": ["T"]})).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        assert!(said(&mut s));
        // Its von Mises stress has the torsion: √(σ² + 3 τ²) with 32 M/(π d³) and 16 T/(π d³).
        let r = s.execute("results.beam.stress", &json!({})).unwrap();
        let w = 16_000.0 * std::f64::consts::PI;
        close(&r["von_mises"]["value"], libm::hypot(1.6e6 / w, 3f64.sqrt() * 2.0e6 / (2.0 * w)));
        // Eccentric by enough to bend it as well: 2000 long, 700 thick.
        let mut stub = cantilever(json!({"type": "rectangle", "width": 700, "height": 2500}), [0.0, 0.0, -800.0]);
        assert!(said(&mut stub));
    }

    /// The same bar given by its outline has the stress of its formulas: solved, not exact, for von Mises.
    #[test]
    fn an_outline_has_the_stress_of_the_profile_it_draws() {
        let mut s = cantilever(json!({"type": "rectangle", "width": 60, "height": 90}), [5000.0, 300.0, -800.0]);
        let by_formula = s.execute("results.beam.stress", &json!({})).unwrap();
        s.execute(
            "model.section.outline.edit",
            &json!({"name": "beam", "set": "beam", "material": "Steel", "orientation": [0, 1, 0], "outline": [[0, 0], [60, 0], [60, 90], [0, 90]]}),
        )
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let r = s.execute("results.beam.stress", &json!({})).unwrap();
        for end in ["max", "min"] {
            close(&r[end]["value"], by_formula[end]["value"].as_f64().unwrap());
            for k in 0..3 {
                close(&r[end]["xyz"][k], by_formula[end]["xyz"][k].as_f64().unwrap());
            }
        }
        let (got, want) = (r["von_mises"]["value"].as_f64().unwrap(), by_formula["von_mises"]["value"].as_f64().unwrap());
        assert!((got / want - 1.0).abs() < 2e-3, "{got}, not {want}");
        assert_eq!(r["warnings"], json!([]), "a bar has no inner corner");
    }

    /// A plate of 126 square holes has more sharp inner corners than a stress is solved for: the solve itself says which
    /// section its largest stress leaves out.
    #[test]
    fn a_solve_names_the_section_it_has_no_stress_for() {
        let hole = |i: i32, j: i32| [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[y, z]| [3 * i + 1 + y, 3 * j + 1 + z]);
        let holes: Vec<_> = (0..14).flat_map(|i| (0..9).map(move |j| hole(i, j))).collect();
        let mut s = cantilever(json!({"type": "rectangle", "width": 42, "height": 27}), [0.0, 0.0, -8.0]);
        s.execute(
            "model.section.outline.edit",
            &json!({"name": "beam", "set": "beam", "material": "Steel", "orientation": [0, 1, 0], "size": 2, "outline": [[0, 0], [42, 0], [42, 27], [0, 27]], "holes": holes}),
        )
        .unwrap();
        let solved = s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let table = s.execute("results.beam.stress", &json!({})).unwrap();
        for warnings in [&solved["warnings"], &table["warnings"]] {
            let said = warnings.as_array().unwrap().iter().filter_map(Value::as_str);
            assert_eq!(
                said.filter(|w| w.contains("2 beams left out: section `beam` could not be solved: ") && w.contains("more than 500")).count(),
                1,
                "{warnings}"
            );
        }
        assert!(solved["max_beam_von_mises"].is_null() && table["von_mises"].is_null(), "{solved}");
    }

    /// An unequal angle, which has no symmetry, in a cantilever whose clamped element is numbered towards the tip or back, where its
    /// own z is down and the same angle is drawn upside down. Both are one beam, with one stress in one place.
    #[test]
    fn an_angles_stress_does_not_depend_on_which_way_its_element_runs() {
        let angle = [[0, 0], [60, 0], [60, 8], [8, 8], [8, 100], [0, 100]];
        let solved = |back: bool| {
            let mut s = Session::default();
            let (nodes, outline) = if back { ([3, 2], angle.map(|[y, z]| [y, -z])) } else { ([2, 3], angle) };
            s.run_script(&json!([
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [700, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 3, "xyz": [2000, 0, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
                {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": nodes}},
                {"command": "model.set.create", "params": {"name": "near", "elements": [1]}},
                {"command": "model.set.create", "params": {"name": "far", "elements": [2]}},
                {"command": "model.set.create", "params": {"name": "tip", "nodes": [1]}},
                {"command": "model.set.create", "params": {"name": "root", "nodes": [3]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.outline.create", "params": {"name": "near", "set": "near", "material": "Steel", "orientation": [0, 1, 0], "outline": angle}},
                {"command": "model.section.outline.create", "params": {"name": "far", "set": "far", "material": "Steel", "orientation": [0, 1, 0], "outline": outline}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
                {"command": "model.load.create", "params": {"name": "P", "type": "force", "target": {"set": "tip"}, "vector": [900, 200, -400]}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["P"]}}
            ]))
            .unwrap();
            s.execute("solve.static", &json!({})).unwrap();
            let r = s.execute("results.beam.stress", &json!({})).unwrap();
            let shown = s.execute("results.beam.show", &json!({"quantity": "von_mises"})).unwrap();
            let cut = s.execute("results.beam.section", &json!({"element": 2})).unwrap();
            // Its picture has the whole section's stress: at its places, the largest of them the table's.
            let drawn = cut["mesh"]["von_mises"].as_array().unwrap().iter().filter_map(Value::as_f64).fold(0.0, f64::max);
            close(&cut["largest"]["von_mises"]["value"], r["von_mises"]["value"].as_f64().unwrap());
            close(&cut["largest"]["von_mises"]["value"], drawn);
            (r, shown, cut)
        };
        let ((ahead, _, cut), (back, shown, other)) = (solved(false), solved(true));
        for end in ["tension", "compression"] {
            for k in ["value", "y", "z"] {
                close(&other["largest"][end][k], cut["largest"][end][k].as_f64().unwrap());
            }
        }
        for end in ["max", "min"] {
            assert_eq!(back[end]["element"], 2);
            close(&back[end]["value"], ahead[end]["value"].as_f64().unwrap());
            for k in 0..3 {
                close(&back[end]["xyz"][k], ahead[end]["xyz"][k].as_f64().unwrap());
            }
        }
        // Each outline has a mesh of its own.
        let worst = |r: &Value| r["von_mises"]["value"].as_f64().unwrap();
        assert!((worst(&back) / worst(&ahead) - 1.0).abs() < 0.01, "{back} {ahead}");
        // 0.4 of the 8 thick walls at the angle's one inner corner, said where the stress is.
        let said = "Section `far`: shear is not read within 3.2 mm of its sharp inner corner";
        for notes in [&back["warnings"], &shown["beams"]["notes"]] {
            assert!(notes.as_array().unwrap().iter().any(|n| n == said), "{notes}");
        }
    }

    /// The largest stress of a beam under a line load lies between its nodes, where the table
    /// must look: simply supported, one element, q L²/8 over W at midspan. The factor without a
    /// yield strength, a general profile and a pipe under pressure are said to be missing.
    #[test]
    fn peaks_between_nodes_count_and_what_is_left_out_is_said() {
        let model = |profile: Value, extra: Value| {
            let mut s = Session::default();
            let mut script = json!([
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [3000, 0, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
                {"command": "model.set.create", "params": {"name": "beam", "elements": [1]}},
                {"command": "model.set.create", "params": {"name": "a", "nodes": [1]}},
                {"command": "model.set.create", "params": {"name": "b", "nodes": [2]}},
                {"command": "model.material.create", "params": {"name": "Iron", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Iron", "kind": {"type": "beam", "profile": profile, "orientation": [0, 1, 0]}}},
                {"command": "model.boundary_condition.create", "params": {"name": "pin", "type": "displacement", "target": {"set": "a"}, "values": [0, 0, 0, 0, null, 0]}},
                {"command": "model.boundary_condition.create", "params": {"name": "roll", "type": "displacement", "target": {"set": "b"}, "values": [null, 0, 0, null, null, null]}},
                {"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "beam", "vector": [0, 0, -0.001]}}
            ]);
            let mut loads = vec!["q"];
            if let Some(load) = extra.as_object() {
                script.as_array_mut().unwrap().push(json!(load));
                loads.push("p");
            }
            script.as_array_mut().unwrap().push(json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["pin", "roll"], "loads": loads}}));
            s.run_script(&script).unwrap();
            s.execute("solve.static", &json!({})).unwrap();
            s
        };
        let warning = |r: &Value| r["warnings"].as_array().unwrap().iter().map(|w| w.as_str().unwrap()).collect::<Vec<_>>().join("; ");
        let mut s = model(json!({"type": "rectangle", "width": 60, "height": 90}), Value::Null);
        let path = std::env::temp_dir().join(format!("fieldcraft-beam-stress-{}.csv", std::process::id()));
        let r = s.execute("results.beam.stress", &json!({"path": path})).unwrap();
        // q = 0.001 × 5400, below the axis.
        close(&r["max"]["value"], 5.4 * 9.0e6 / 8.0 / 81_000.0);
        close(&r["max"]["s"], 1500.0);
        close(&r["max"]["xyz"][2], -45.0);
        assert!(r["safety_factor"].is_null() && warning(&r).contains("no yield strength for Iron"), "{r}");
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(text.lines().next(), Some("member,element,s,x,y,z,stress_max,stress_min,von_mises,safety_factor"));
        assert_eq!(text.lines().count(), 1 + r["members"][0]["s"].as_array().unwrap().len());

        let general = json!({"type": "general", "area": 5400, "iy": 3645000, "iz": 1620000, "torsion": 3000000, "shear_y": 4000, "shear_z": 4000});
        let r = model(general, Value::Null).execute("results.beam.stress", &json!({})).unwrap();
        assert!(r["max"].is_null() && r["safety_factor"].is_null() && warning(&r).contains("general profile"), "{r}");

        // An I with a thick web keeps its normal stress, and has no shear to make a von Mises stress of.
        let mut s = model(json!({"type": "i", "height": 90, "width": 60, "web": 40, "flange": 10}), Value::Null);
        s.execute("model.material.strength", &json!({"name": "Iron", "yield": 235})).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        let r = s.execute("results.beam.stress", &json!({})).unwrap();
        assert!(r["max"]["value"].as_f64().unwrap() > 0.0 && r["von_mises"].is_null() && r["safety_factor"].is_null(), "{r}");
        assert!(warning(&r).contains("web is wider than half"), "{r}");

        let pressure =
            json!({"command": "model.load.create", "params": {"name": "p", "type": "pipe_pressure", "set": "beam", "internal": 10, "external": 0}});
        let mut s = model(json!({"type": "pipe", "radius": 50, "thickness": 5}), pressure);
        s.execute("model.material.strength", &json!({"name": "Iron", "yield": 235})).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        let r = s.execute("results.beam.stress", &json!({})).unwrap();
        assert!(r["max"]["value"].as_f64().unwrap() > 0.0 && r["safety_factor"].is_null() && warning(&r).contains("hoop"), "{r}");
    }
}
