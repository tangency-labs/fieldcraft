//! `results.beam.stress`: the stress in beam sections from all six section forces
//! ([`fieldcraft_fem::beam_stress`]) along the members they make, normal and von Mises, and the factor of
//! safety of the material's yield strength against von Mises' stress.
//!
//! What no beam theory gives without a model of the joint is left out, and every reply and picture says so
//! ([`BEYOND`]); a picture of the normal stress alone says that shear is ([`LEFT_OUT`]).

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::beam_stress::{Fibre, Fibres};
use fieldcraft_model::units::Quantity as Q;
use fieldcraft_model::{Elastic, Model, SectionKind};
use fieldcraft_render::Vec3;
use fieldcraft_solver::BeamResult;
use serde_json::{Value, json};

use super::beam_diagram::{Part, chosen, members, static_step};
use super::results::{Cell, Table};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// What the von Mises stress leaves out, as replies and pictures say it.
pub(crate) const BEYOND: &str = "Restrained warping and local stress at joints are not included";
/// What the normal stress alone leaves out.
pub(crate) const LEFT_OUT: &str = "Shear and torsion are not included";
/// Warping is said from this share of a beam's von Mises stress on, in beams stressed at least [`ROUND_OFF`] of the most
/// stressed one of the step: below that its torque is rounding.
const WARPS: f64 = 0.05;
const ROUND_OFF: f64 = 1e-6; // unit-factors: a share of the largest stress
/// Stations per two-node element the stress is looked at, besides the peaks between them: in the table, the solve's
/// summary and the picture alike. The peaks are a straight member's; where the cuts turn along an element the largest
/// may be between two stations, near one of them.
pub(crate) const STATIONS: usize = 17;
/// Most elements a reply covers: with its stations and peaks, about as many points as a table of forces.
const MAX_BEAMS: usize = 20_000;

pub const STRESS: CommandSpec = CommandSpec {
    id: "results.beam.stress",
    label: "Beam Stress",
    params: r#"{"step": "Load", "elements": [1, 2, 3] | "set": "girder" (default every beam), "path": "stress.csv"} — the stress in the beams' sections from all six section forces, along the members results.beam.diagram gives (static steps): the normal stress σ = N/A + M_y z/I_y − M_z y/I_z, and von Mises' √(σ² + 3τ²) with τ the shear stress of V_y, V_z and T over the section. `von_mises` is the largest of it, `max` and `min` the most tensile and the most compressive normal stress: value, element, `s` along the member, `y` and `z` in the section's axes and the point `xyz`; on two-node elements the peaks of the normal stress between nodes are included. `safety_factor` is the least yield strength (model.material.strength) over the von Mises stress, with where; "infinity" without stress. Each member gives the same and, per point, `s`, `element`, `stress_max`, `stress_min` and `von_mises_max` (null where it is not assessed). Not included, as `left_out` repeats: the normal stress of restrained warping and what a joint, a hole or a load raises near itself. Rectangle, circle, pipe, I and box profiles have it; `warnings` counts the beams left out of it (a `general` profile has no outline), those without von Mises and safety factor (a pipe under pressure, whose hoop stress is not in it, and an I with a web wider than half its flanges, whose shear is not supported yet) and those without a yield strength, and names the I beam in which warping held at an end may add most. `path` also writes a CSV file: member,element,s,x,y,z,stress_max,stress_min,von_mises,safety_factor"#,
    form: Some(super::forms::RESULTS_BEAM_STRESS),
    kind: CommandKind::Session,
    requires: &[crate::requirement::Requirement::Result],
    run: stress,
};

/// What a beam's section and material say about its stress.
#[derive(Clone, Debug)]
pub(crate) struct Assessed {
    /// `None` without an outline (a `general` profile).
    pub(crate) fibres: Option<Fibres>,
    material: String,
    yield_strength: Option<f64>,
}

/// The sections of the model's beams, by element. Refuses an element of two beam sections, whose
/// stress would depend on which is meant.
pub(crate) fn assessed(model: &Model) -> Result<BTreeMap<u32, Assessed>> {
    let mut out = BTreeMap::new();
    for section in model.sections().values() {
        let SectionKind::Beam { profile, .. } = &section.kind else { continue };
        let own = Assessed {
            // The solver takes beams of isotropic material only.
            fibres: match model.material(&section.material).and_then(|m| m.elastic) {
                Some(Elastic::Isotropic { poisson, .. }) => Fibres::new(profile, poisson),
                _ => None,
            },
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
        beam.pipe.is_none() && self.fibres.as_ref().is_some_and(Fibres::has_shear)
    }

    /// The yield strength `beam` is held against: none without a von Mises stress.
    pub(crate) fn strength(&self, beam: &BeamResult) -> Option<f64> {
        self.yield_strength.filter(|_| self.equivalent(beam))
    }

    /// The stress along `part`, at `stations` points and the peaks between them.
    pub(crate) fn along(&self, model: &Model, part: &Part<'_>, stations: usize) -> Result<Vec<Sample>> {
        let Some(fibres) = &self.fibres else { return Ok(Vec::new()) };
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

/// The twisted I beam in which warping, held at an end, may add the most normal stress, where that is a share of the
/// beam's largest von Mises stress. Both are of the forces on the cuts, as the stresses shown are: on a curve of
/// straight beams bending has a share in the torque there.
fn warped(model: &Model, step: &[BeamResult], parts: &[&Part<'_>], sections: &BTreeMap<u32, Assessed>) -> Result<Option<u32>> {
    // What warping may add and the von Mises stress, by element.
    let mut found = Vec::new();
    for part in parts {
        let Some(section) = sections.get(&part.beam.label).filter(|a| a.equivalent(part.beam)) else { continue };
        let Some(fibres) = &section.fibres else { continue };
        let (cuts, samples) = (part.cuts(model)?, section.along(model, part, STATIONS)?);
        let own = samples.iter().filter_map(|q| q.von_mises).map(|[most, _]| most.stress).fold(0.0, f64::max);
        let added = samples.iter().map(|q| fibres.warping_measure(cuts.along(q.t)[3])).fold(0.0, f64::max);
        if added > WARPS * own {
            found.push((added, own, part.beam.label));
        }
    }
    if found.is_empty() {
        return Ok(None);
    }
    // Of every beam of the step, not of `parts` alone: one that carries nothing would be held against its own rounding.
    let about = |b: &BeamResult| {
        let fibres = sections.get(&b.label)?.fibres.as_ref()?;
        let stress = |f: &[f64; 6]| fibres.extremes(*f).iter().map(|q| q.stress.abs()).fold(fibres.shear_measure(*f), f64::max);
        Some(b.forces.ends.iter().map(stress).fold(0.0, f64::max))
    };
    let largest = step.iter().filter_map(about).fold(0.0, f64::max);
    // One torque along several beams adds the same in each but for rounding: then the most stressed of them.
    let more = |a: f64, b: f64| a > b * (1.0 + ROUND_OFF);
    let mut worst: Option<(f64, f64, u32)> = None;
    for (added, own, label) in found {
        if own > ROUND_OFF * largest && worst.is_none_or(|(a, o, _)| more(added, a) || (!more(a, added) && more(own, o))) {
            worst = Some((added, own, label));
        }
    }
    Ok(worst.map(|(.., label)| label))
}

/// The beams without a stress, with `equivalent` those without von Mises' and the twisted I beam whose warping it leaves
/// out, and with `factor` those without a safety factor, in words. `parts` are of the beams of `step`.
pub(crate) fn notes(
    model: &Model,
    step: &[BeamResult],
    parts: &[&Part<'_>],
    sections: &BTreeMap<u32, Assessed>,
    equivalent: bool,
    factor: bool,
) -> Result<Vec<String>> {
    let (mut shapeless, mut pressed, mut thick) = (0usize, 0usize, 0usize);
    let (mut weak, mut materials) = (0usize, BTreeSet::new());
    for b in parts.iter().map(|p| p.beam) {
        match sections.get(&b.label) {
            None => shapeless += 1,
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
    let count = |n: usize| if n == 1 { "1 beam".to_string() } else { format!("{n} beams") };
    let mut out = Vec::new();
    if shapeless > 0 {
        out.push(format!("{} left out: a general profile has no outline to find a stress on", count(shapeless)));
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
    if equivalent && let Some(beam) = warped(model, step, parts, sections)? {
        out.push(format!("Twisted I: warping held at an end adds stress, most in beam {beam}"));
    }
    if factor && weak > 0 {
        let names: Vec<&str> = materials.into_iter().collect();
        out.push(format!("{} without a safety factor: no yield strength for {}", count(weak), names.join(", ")));
    }
    Ok(out)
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
        for forces in [0.0, 1.0].map(|t| cuts.along(t)) {
            let v = fibres.shear_measure(forces);
            if shear.is_none_or(|(s, _)| v > s) {
                shear = Some((v, part.beam.label));
            }
        }
    }
    Ok(shear.filter(|(v, _)| *v > normal / 3.0).map(|(_, beam)| format!("Shear or torsion is large here, most in beam {beam}")))
}

/// The largest von Mises stress in the sections of `beams` and its element.
pub(crate) fn largest(model: &Model, beams: &[&BeamResult]) -> Result<Option<(f64, u32)>> {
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
    Ok(out)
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
    let members = members(&s.model, &beams)?;
    let warnings = notes(&s.model, &r.beams, &members.iter().flatten().collect::<Vec<_>>(), &sections, true, true)?;
    let path = p.get("path").filter(|v| !v.is_null()).map(|_| super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)).transpose()?;
    let shown = |q, v: f64| s.units().express(q, v).map(Cell::Number).map_err(|e| EngineError::Params(e.to_string()));
    let (mut overall, mut list, mut rows) = (Worst::default(), Vec::new(), Vec::new());
    for (m, member) in members.iter().enumerate() {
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

    /// A twisted I held at its end warps, which no stress here has: the table, the picture and the cut say so. An I that
    /// only bends and a twisted box say nothing.
    #[test]
    fn a_twisted_i_beam_says_that_it_warps() {
        let i = json!({"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10});
        let tube = json!({"type": "box", "width": 80, "height": 120, "thickness": 5});
        for (profile, torque, want) in [(i.clone(), 0.0, false), (i, 5.0e5, true), (tube, 5.0e5, false)] {
            let mut s = cantilever(profile, [0.0, 0.0, -800.0]);
            if torque != 0.0 {
                s.execute("model.load.create", &json!({"name": "T", "type": "moment", "target": {"set": "tip"}, "vector": [torque, 0, 0]})).unwrap();
                s.execute("model.step.activate", &json!({"step": "Load", "loads": ["T"]})).unwrap();
                s.execute("solve.static", &json!({})).unwrap();
            }
            let table = s.execute("results.beam.stress", &json!({})).unwrap()["warnings"].to_string();
            let cut = s.execute("results.beam.section", &json!({"element": 1})).unwrap()["warnings"].to_string();
            let picture = s.execute("results.beam.show", &json!({"quantity": "von_mises"})).unwrap()["beams"]["notes"].to_string();
            for said in [&table, &cut, &picture] {
                assert_eq!(said.contains("warping held at an end"), want, "{said}");
            }
            // Both beams have the torque: the one at the clamp, which the force bends more, is named.
            assert!(!want || [table, picture].iter().all(|said| said.contains("most in beam 1")));
        }
    }

    /// The free end past a torque carries nothing but rounding, which is not warping, also where that beam is asked for
    /// alone.
    #[test]
    fn a_beam_without_load_does_not_warp() {
        let mut s = cantilever(json!({"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}), [0.0, 0.0, -800.0]);
        s.execute("model.set.create", &json!({"name": "middle", "nodes": [2]})).unwrap();
        s.execute("model.load.create", &json!({"name": "T", "type": "moment", "target": {"set": "middle"}, "vector": [5.0e5, 0, 0]})).unwrap();
        s.execute("model.step.edit", &json!({"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["T"]}))
            .unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        for (element, at, want) in [(1, 1500, true), (2, 500, false)] {
            let table = s.execute("results.beam.stress", &json!({"elements": [element]})).unwrap();
            // The member runs from the free end, as its first element does.
            let cut = s.execute("results.beam.section", &json!({"element": element, "s": at})).unwrap();
            assert_eq!(cut["element"], json!(element));
            for said in [table, cut] {
                assert_eq!(said["warnings"].to_string().contains("warping held at an end"), want, "{element}: {}", said["warnings"]);
            }
        }
    }

    /// On a curve of straight beams bending has a share in the torque on the cuts square to the curve, which the warning
    /// reads as the stress does: a moment about the global Z bends the first of two beams that turn by 10° in the XZ
    /// plane and does not twist it about its own axis, but at the turn the cut between them carries M sin 5°, whose
    /// warping is two thirds of the bending stress.
    #[test]
    fn a_curve_of_i_beams_warps_by_the_torque_on_its_cuts() {
        let turn = 10f64.to_radians();
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1000.0 + 1000.0 * turn.cos(), 0, 1000.0 * turn.sin()]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [3]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "M", "type": "moment", "target": {"set": "tip"}, "vector": [0, 0, 1.0e6]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["M"]}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let table = s.execute("results.beam.stress", &json!({"elements": [1]})).unwrap()["warnings"].to_string();
        let cut = s.execute("results.beam.section", &json!({"element": 1, "s": 500})).unwrap()["warnings"].to_string();
        for said in [table, cut] {
            assert!(said.contains("most in beam 1"), "{said}");
        }
    }

    /// The warning compares with the beam's largest stress wherever it is: q L²/8 over W, 5.4 MPa, at the middle of a
    /// simply supported I under 1 N/mm, twice that of the shear at its ends. Warping adds 0.225 MPa per N m of torque:
    /// 4 % of it for 1 N m, 8 % for 2 N m.
    #[test]
    fn warping_is_held_against_the_stress_between_the_nodes() {
        for (torque, want) in [(1000.0, false), (2000.0, true)] {
            let mut s = Session::default();
            s.run_script(&json!([
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [3000, 0, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
                {"command": "model.set.create", "params": {"name": "beam", "elements": [1]}},
                {"command": "model.set.create", "params": {"name": "a", "nodes": [1]}},
                {"command": "model.set.create", "params": {"name": "b", "nodes": [2]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}, "orientation": [0, 1, 0]}}},
                {"command": "model.boundary_condition.create", "params": {"name": "pin", "type": "displacement", "target": {"set": "a"}, "values": [0, 0, 0, 0, null, 0]}},
                {"command": "model.boundary_condition.create", "params": {"name": "roll", "type": "displacement", "target": {"set": "b"}, "values": [null, 0, 0, null, null, null]}},
                {"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "beam", "vector": [0, 0, -1.0 / 3080.0]}},
                {"command": "model.load.create", "params": {"name": "T", "type": "moment", "target": {"set": "b"}, "vector": [torque, 0, 0]}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["pin", "roll"], "loads": ["q", "T"]}}
            ]))
            .unwrap();
            s.execute("solve.static", &json!({"step": "Load"})).unwrap();
            let said = s.execute("results.beam.stress", &json!({})).unwrap()["warnings"].to_string();
            assert_eq!(said.contains("warping held at an end"), want, "{torque}: {said}");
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
