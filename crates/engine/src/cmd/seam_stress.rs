//! `results.seam_stress`: the line forces along a seam weld ([`super::seam`]) in a solved linear
//! static step, and the structural stress they make at the weld's toe on the welded edge.
//!
//! - **Line forces.** The forces and moments the weld's elements put on the edge's nodes,
//!   F = K u of the strip less the consistent forces of the loads on its own volume (gravity, body forces), are those of a line force f and a line moment m that vary linearly
//!   along each side: M f = F, with M the consistent matrix of a line, l/6 [2 1; 1 2] per side (P.
//!   Dong, *A structural stress definition and numerical implementation for fatigue analysis of
//!   welded joints*, International Journal of Fatigue 23(10):865–876, 2001). They balance the load
//!   on any mesh, which stresses extrapolated to the edge do not.
//! - **Solving.** x ← x + D⁻¹ (F − M x) with D the diagonal of M: D⁻¹ M has its eigenvalues in
//!   [1/2, 3/2] for linear line elements on any mesh (A. J. Wathen, *Realistic eigenvalue bounds
//!   for the Galerkin mass matrix*, IMA Journal of Numerical Analysis 7(4):449–457, 1987), so each
//!   sweep halves the error.
//! - **Toe stress.** In a plate of thickness t, σ_s = σ_m + σ_b = f_⊥ / t + 6 m / t² (Dong 2001), f_⊥ the
//!   force across the seam in the plate and m the moment about the seam at its mid-surface.
//! - **Throat stress.** The resultant |f| over the throat, which the simplified method of EN 1993-1-8:2005,
//!   §4.5.3.3 compares with the weld's design shear strength whatever the force's direction.

use std::collections::BTreeMap;

use fieldcraft_fem::shell::{Shell, ShellSection};
use fieldcraft_model::{ElementKind, Load, Model, SectionKind, Step};
use serde_json::{Value, json};

use super::bolt::{cross, dot, norm, sub};
use super::results::{Want, step_for};
use super::seam::strip;
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Sweeps of the line's solution: each halves the error, which 60 take below round-off.
const SWEEPS: usize = 60;

pub const SEAM_STRESS: CommandSpec = CommandSpec {
    id: "results.seam_stress",
    label: "Seam Stress",
    params: r#"{"step": "Load", "name": "S" (a seam weld made by interaction.weld.seam)} — the line forces and the structural stress along a seam weld in a solved linear static step. `sides` lists each strip element with its two `ends`, at the welded edge's nodes: the forces per length `normal` (across the seam in the welded plate, positive in tension), `shear` (along it), `transverse` (out of the plate) and their `resultant`, the `moment` per length about the seam, the `membrane` and `bending` stress they make in the plate at the weld's toe, the `structural` stress (the larger of the plate's two faces, as a size) and the `throat` stress (the resultant over the throat). `largest` gives the largest structural and throat stress with the node of each. A query: not journalled"#,
    form: Some(super::forms::RESULTS_SEAM_STRESS),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::Section],
    run,
};

/// The shell welded at a side: its section, its normal, and a point in it.
struct Plate {
    section: ShellSection,
    normal: [f64; 3],
    inside: [f64; 3],
}

fn bad(e: impl std::fmt::Display) -> EngineError {
    EngineError::Params(e.to_string())
}

/// The shell of the section `name` with these nodes.
fn shell(model: &Model, name: &str, kind: ElementKind, nodes: &[u32]) -> Result<Shell> {
    let section = model.section(name).ok_or_else(|| bad(format!("section `{name}` is missing")))?;
    let SectionKind::Shell { thickness, offset, .. } = section.kind else {
        return Err(bad(format!("section `{name}` is not a shell section")));
    };
    let elastic = model.material(&section.material).and_then(|m| m.elastic.as_ref());
    let elastic = elastic.ok_or_else(|| bad(format!("material `{}` has no elastic constants", section.material)))?;
    let section = ShellSection::new(thickness, offset, elastic).map_err(bad)?;
    let xyz = nodes.iter().map(|&n| position(model, n)).collect::<Result<Vec<_>>>()?;
    Shell::new(kind, &xyz, section).map_err(bad)
}

fn position(model: &Model, node: u32) -> Result<[f64; 3]> {
    Ok(model.node(node).ok_or_else(|| bad(format!("node {node} is not in the mesh")))?.xyz)
}

/// The plate at each side of the weld `name`: the one other shell its edge belongs to.
fn plates(model: &Model, name: &str, sides: &[(u32, [u32; 4])]) -> Result<Vec<Plate>> {
    let key = |a: u32, b: u32| (a.min(b), a.max(b));
    let mut at: BTreeMap<(u32, u32), Vec<u32>> = sides.iter().map(|&(_, [a, b, ..])| (key(a, b), Vec::new())).collect();
    for (&label, e) in model.elements().iter().filter(|(_, e)| e.kind.dimension() == 2) {
        for ends in e.kind.edges() {
            if let [i, j, ..] = ends
                && let (Some(&a), Some(&b)) = (e.nodes.get(*i), e.nodes.get(*j))
                && let Some(shells) = at.get_mut(&key(a, b))
                && !sides.iter().any(|(own, _)| *own == label)
            {
                shells.push(label);
            }
        }
    }
    let mut section_of: BTreeMap<u32, &str> = at.values().flatten().map(|&l| (l, "")).collect();
    for (section, s) in model.sections().iter().filter(|(section, _)| *section != name) {
        for label in model.resolve_set(&s.set)?.elements {
            if let Some(found) = section_of.get_mut(&label) {
                *found = section.as_str();
            }
        }
    }
    let mut out = Vec::new();
    for (own, [a, b, ..]) in sides {
        let shells = at.get(&key(*a, *b)).map(Vec::as_slice).unwrap_or_default();
        let [label] = shells else {
            return Err(bad(format!(
                "the edge of weld element {own} belongs to {} other shells: the structural stress needs the edge of one",
                shells.len()
            )));
        };
        let e = model.element(*label).ok_or_else(|| bad(format!("element {label} is not in the mesh")))?;
        let section = section_of.get(label).copied().filter(|s| !s.is_empty()).ok_or_else(|| bad(format!("element {label} has no section")))?;
        let plate = shell(model, section, e.kind, &e.nodes)?;
        let mut inside = [0.0; 3];
        for &n in &e.nodes {
            let xyz = position(model, n)?;
            inside = std::array::from_fn(|k| inside[k] + xyz[k] / e.nodes.len() as f64);
        }
        out.push(Plate { section: plate.section(), normal: plate.axes()[2], inside });
    }
    Ok(out)
}

/// The force per volume the step's loads put on each of the weld's elements, in their order. A load that acts on
/// them any other way is refused: its nodal forces are not told apart from the seam's.
fn volume_forces(model: &Model, weld: &str, step: &Step, elements: &[(u32, [u32; 4])]) -> Result<Vec<[f64; 3]>> {
    let mut out = vec![[0.0; 3]; elements.len()];
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| bad(format!("load `{name}` is missing")))?;
        // Forces at nodes and points are not on the strip's volume or faces.
        if matches!(load, Load::Force { .. } | Load::Moment { .. } | Load::RemoteLoad { .. }) {
            continue;
        }
        let set = load.set().map(|set| model.resolve_set(set)).transpose()?;
        let force = match load {
            Load::Gravity { acceleration, .. } => {
                let density = model.section(weld).and_then(|s| model.material(&s.material)).and_then(|m| m.density);
                density.map(|rho| acceleration.map(|a| rho * a))
            }
            Load::BodyForce { vector, .. } => Some(*vector),
            _ => None,
        };
        for ((label, corners), out) in elements.iter().zip(&mut out) {
            let on = match &set {
                None => true,
                Some(r) if force.is_some() => r.elements.contains(label),
                Some(r) => {
                    let mut sides = r.faces.iter().map(|f| f.element).chain(r.edges.iter().map(|e| e.element));
                    let heated = matches!(load, Load::Temperature { .. } | Load::TemperatureField { .. });
                    r.elements.contains(label) || sides.any(|e| e == *label) || (heated && corners.iter().any(|n| r.nodes.contains(n)))
                }
            };
            if !on {
                continue;
            }
            let Some(force) = force else {
                return Err(bad(format!("load `{name}` acts on the weld itself (element {label}): the seam's stresses need a step without it")));
            };
            *out = std::array::from_fn(|k| out[k] + force[k]);
        }
    }
    Ok(out)
}

fn scaled(a: [f64; 3], by: f64) -> [f64; 3] {
    a.map(|c| c * by)
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let step = step_for(s, p, Want::Mesh("results.seam_stress"))?;
    let result = super::path::current_result(s, &step)?;
    let Kind::Static(r) = result.kind() else {
        return Err(bad(format!("step `{step}` is not a linear static step, whose results a seam's stresses come from")));
    };
    if r.nonlinear.is_some() {
        return Err(bad(format!("step `{step}` is a nonlinear static step: a seam's stresses come from linear static steps")));
    }
    let model = &s.model;
    let weld = strip(model, &name).ok_or_else(|| bad(format!("`{name}` names no weld made by interaction.weld.seam")))?;
    let plates = plates(model, &name, &weld.elements)?;
    let solved = model.step(&step).ok_or_else(|| bad(format!("step `{step}` is missing")))?;
    let volume = volume_forces(model, &name, solved, &weld.elements)?;

    // Each edge node's force and moment on the weld, and the diagonal of the line's matrix there.
    let mut nodes: BTreeMap<u32, ([f64; 6], f64)> = BTreeMap::new();
    let mut sides = Vec::new();
    let mut throat = f64::NAN;
    for (&(label, corners), body) in weld.elements.iter().zip(volume) {
        let [a, b, ..] = corners;
        let element = shell(model, &name, ElementKind::Quad4, &corners)?;
        throat = element.section().thickness;
        let mut u = Vec::with_capacity(24);
        for n in corners {
            let i = r.nodes.binary_search(&n).map_err(|_| bad(format!("the result has no node {n}")))?;
            let (Some(d), Some(t)) = (r.displacement.get(i), r.rotation.get(i)) else { return Err(bad(format!("the result has no node {n}"))) };
            u.extend(d.iter().chain(t));
        }
        let mut force = element.stiffness().map_err(bad)?.mul_vec(&u);
        let own = element.body_force(body).map_err(bad)?;
        force.iter_mut().zip(own).for_each(|(f, own)| *f -= own);
        let length = norm(sub(position(model, b)?, position(model, a)?));
        for (node, f) in [a, b].into_iter().zip(force.as_chunks::<6>().0) {
            let (total, diagonal) = nodes.entry(node).or_insert(([0.0; 6], 0.0));
            total.iter_mut().zip(f).for_each(|(t, f)| *t += f);
            *diagonal += length / 3.0;
        }
        sides.push((label, [a, b], length));
    }
    let mut line: BTreeMap<u32, [f64; 6]> = nodes.keys().map(|&n| (n, [0.0; 6])).collect();
    for _ in 0..SWEEPS {
        let mut rest: BTreeMap<u32, [f64; 6]> = nodes.iter().map(|(&n, (f, _))| (n, *f)).collect();
        for &(_, [a, b], length) in &sides {
            let (Some(&fa), Some(&fb)) = (line.get(&a), line.get(&b)) else { continue };
            for (node, own, other) in [(a, fa, fb), (b, fb, fa)] {
                if let Some(rest) = rest.get_mut(&node) {
                    *rest = std::array::from_fn(|k| rest[k] - length / 6.0 * (2.0 * own[k] + other[k]));
                }
            }
        }
        for (node, f) in &mut line {
            if let (Some(rest), Some((_, diagonal))) = (rest.get(node), nodes.get(node)) {
                *f = std::array::from_fn(|k| f[k] + rest[k] / diagonal);
            }
        }
    }

    let mut largest = [(0.0f64, 0u32); 2];
    let mut out = Vec::new();
    for ((label, ends, length), plate) in sides.into_iter().zip(&plates) {
        let t = plate.section.thickness;
        let [at, to] = [position(model, ends[0])?, position(model, ends[1])?];
        let along = scaled(sub(to, at), 1.0 / length);
        // Across the seam in the plate, from the weld into it.
        let across = cross(plate.normal, along);
        let across = scaled(across, dot(across, sub(plate.inside, at)).signum() / norm(across));
        let out_of = cross(along, across);
        let mut rows = Vec::new();
        for node in ends {
            let [fx, fy, fz, mx, my, mz] = line.get(&node).copied().unwrap_or([f64::NAN; 6]);
            let f = [fx, fy, fz];
            // About the plate's mid-surface, which lies the section's eccentricity along its normal from the node.
            let m = sub([mx, my, mz], cross(scaled(plate.normal, plate.section.eccentricity), f));
            let (normal, moment, resultant) = (dot(f, across), dot(m, along), norm(f));
            let (membrane, bending) = (normal / t, 6.0 * moment.abs() / (t * t));
            let (structural, throat) = (membrane.abs() + bending, resultant / throat);
            if !(structural.is_finite() && throat.is_finite()) {
                return Err(bad(format!("the stresses at node {node} of the seam are not finite")));
            }
            for (most, value) in largest.iter_mut().zip([structural, throat]) {
                if most.1 == 0 || value > most.0 {
                    *most = (value, node);
                }
            }
            rows.push(json!({
                "node": node, "normal": normal, "shear": dot(f, along), "transverse": dot(f, out_of), "resultant": resultant,
                "moment": moment, "membrane": membrane, "bending": bending, "structural": structural, "throat": throat,
            }));
        }
        out.push(json!({"element": label, "ends": rows}));
    }
    let [structural, throat] = largest.map(|(stress, node)| json!({"stress": stress, "node": node}));
    Ok(json!({"step": step, "name": name, "sides": out, "largest": {"structural": structural, "throat": throat}}))
}

#[cfg(test)]
mod tests {
    use super::super::seam::tests::{SIZE, THROAT, WEB, joint, seam, solve};
    use super::*;

    fn close(got: &Value, want: f64) -> bool {
        (got.as_f64().unwrap() - want).abs() < 1e-5
    }

    /// The weld of a web of width w and thickness t carries a pull F as F / w, a moment M about it as
    /// M / w and a push F along it as a shear of mean F / w, for any offset of the web's section from
    /// its nodes: at the toe σ = F / (w t) and 6 M / (w t²).
    #[test]
    fn line_forces_and_toe_stresses_balance_the_load() {
        let ([w, ..], load) = (SIZE, 100.0);
        for offset in [0.0, 0.35] {
            for (kind, vector) in [("force", [0.0, 0.0, load]), ("moment", [load, 0.0, 0.0]), ("force", [load, 0.0, 0.0])] {
                let mut s = joint();
                let section =
                    json!({"name": "web", "set": "web", "material": "Steel", "kind": {"type": "shell", "thickness": WEB, "offset": offset}});
                s.execute("model.section.edit", &section).unwrap();
                let strip = s.execute("interaction.weld.seam", &seam()).unwrap()["elements"].clone();
                solve(&mut s, &strip, kind, vector);
                let journal = s.journal.len();
                let r = s.execute("results.seam_stress", &json!({"step": "Load", "name": "S"})).unwrap();
                assert_eq!(s.journal.len(), journal, "a query");
                let ends = r["sides"][0]["ends"].as_array().unwrap();
                assert_eq!((ends[0]["node"].as_u64(), ends[1]["node"].as_u64()), (Some(21), Some(22)), "{r}");
                if vector[0] == load && kind == "force" {
                    let mean = |key: &str| json!(0.5 * (ends[0][key].as_f64().unwrap() + ends[1][key].as_f64().unwrap()));
                    assert!(close(&mean("shear"), load / w) && close(&mean("normal"), 0.0), "{r}");
                    continue;
                }
                let (n, m) = if kind == "force" { (load / w, 0.0) } else { (0.0, load / w) };
                // The pull acts at the web's nodes, that part of its thickness from its mid-surface.
                let m = if kind == "force" { n * offset * WEB } else { m };
                for end in ends {
                    assert!(close(&end["normal"], n) && close(&end["shear"], 0.0) && close(&end["resultant"], n), "{end}");
                    assert!(close(&json!(end["moment"].as_f64().unwrap().abs()), m), "{end}");
                    assert!(close(&end["membrane"], n / WEB) && close(&end["bending"], 6.0 * m / (WEB * WEB)), "{end}");
                    assert!(close(&end["structural"], n / WEB + 6.0 * m / (WEB * WEB)) && close(&end["throat"], n / THROAT), "{end}");
                }
                assert!(close(&r["largest"]["structural"]["stress"], n / WEB + 6.0 * m / (WEB * WEB)), "{r}");
            }
        }
    }

    /// The weight of the weld itself is not in the seam's force, which is what the web pulls with, and a
    /// pressure on the weld is refused by name.
    #[test]
    fn loads_on_the_weld_itself_are_taken_off() {
        let (w, load) = (SIZE[0], 100.0);
        let mut s = joint();
        let strip = s.execute("interaction.weld.seam", &seam()).unwrap()["elements"].clone();
        solve(&mut s, &strip, "force", [0.0, 0.0, load]);
        let loaded = |s: &mut Session, name: &str, load: Value| {
            s.execute("model.load.create", &load).unwrap();
            s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": ["Ground"], "loads": ["Pull", name]})).unwrap();
            s.execute("solve.static", &json!({"step": "Load"})).unwrap();
            s.execute("results.seam_stress", &json!({"step": "Load", "name": "S"}))
        };
        // 30 mm³ of it at 1 N/mm³, and a sideways part.
        let r = loaded(&mut s, "Weight", json!({"name": "Weight", "type": "body_force", "set": "S", "vector": [0.5, 0.0, -1.0]})).unwrap();
        // Of the sideways part the shells' drilling moments shift some of the pull from one end to the other.
        let ends = r["sides"][0]["ends"].as_array().unwrap();
        let mean = |key: &str| json!(0.5 * (ends[0][key].as_f64().unwrap() + ends[1][key].as_f64().unwrap()));
        assert!(close(&mean("normal"), load / w) && close(&mean("shear"), 0.0) && close(&mean("moment"), 0.0), "{r}");
        s.execute("model.set.create", &json!({"name": "strip_side", "faces": [{"element": strip[0], "face": 1}]})).unwrap();
        let push = json!({"name": "Push", "type": "pressure", "set": "strip_side", "magnitude": 1});
        let e = loaded(&mut s, "Push", push).unwrap_err().to_string();
        assert!(e.contains("`Push`"), "{e}");
    }

    #[test]
    fn other_names_and_steps_are_refused() {
        let mut s = joint();
        let strip = s.execute("interaction.weld.seam", &seam()).unwrap()["elements"].clone();
        assert!(s.execute("results.seam_stress", &json!({"step": "Load", "name": "S"})).is_err(), "not solved");
        solve(&mut s, &strip, "force", [0.0, 0.0, 1.0]);
        for p in [json!({"name": "web"}), json!({"name": "nope"}), json!({}), json!({"name": 3}), json!({"name": "S", "step": "nope"})] {
            assert!(s.execute("results.seam_stress", &p).is_err(), "{p}");
        }
        s.execute("results.seam_stress", &json!({"name": "S"})).unwrap();
    }
}
