//! `results.safety_factor`: the least factor of safety against yield of a solved step, per section and
//! over the model, where it is, and whether it reaches a required one. The factor is the one the contour
//! draws ([`crate::results::Field::SafetyFactor`]), the material's yield strength over the nodal von
//! Mises stress, except on shells: the nodal stress is their top surface's only, so theirs is the largest
//! of each element's top, middle and bottom at the node.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::von_mises;
use fieldcraft_model::{Section, SectionKind};
use fieldcraft_solver::analysis::ShellResult;
use serde_json::{Value, json};

use super::opt;
use super::path::{current_result, optional_index};
use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::{Kind, Pick, element_yields, safety_stresses};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SAFETY_FACTOR: CommandSpec = CommandSpec {
    id: "results.safety_factor",
    label: "Safety Factor",
    params: r#"{"step": "Load", "set"?: "fillet" (over this set's nodes only, to leave out a support's singular stress, say), "required"?: 1.5 (the factor the design must reach), "frame"?: 0 (of an explicit or nonlinear step; the last by default)} — the factor of safety against yield of a solved step: the material's yield strength (model.material.strength) over the von Mises stress. `sections` lists each section with its material, its least `factor`, and the `node`, `von_mises` stress and `yield` strength there; `minimum` is the least of all. With `required`, `passes` says whether the least factor reaches it and `below` counts the nodes that do not. The stress is averaged at the nodes, but that of shells is the largest of each element's bottom, middle and top. An unstressed section's factor is "infinity". `warnings` names what is not assessed: beams and trusses. A yield check of ductile materials, not of buckling or fatigue. A query: not journalled"#,
    form: Some(super::forms::RESULTS_SAFETY_FACTOR),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: safety_factor,
};

/// A node's stress and yield strength.
#[derive(Clone, Copy)]
struct Worst {
    node: u32,
    von_mises: f64,
    strength: f64,
}

impl Worst {
    fn factor(&self) -> f64 {
        self.strength / self.von_mises
    }

    fn json(&self, section: &str) -> Value {
        let factor = self.factor();
        let factor = if factor == f64::INFINITY { json!("infinity") } else { json!(factor) };
        json!({"section": section, "factor": factor, "node": self.node, "von_mises": self.von_mises, "yield": self.strength})
    }
}

/// The larger of two stresses, or the one that is no number: `f64::max` would drop it.
fn worse(a: f64, b: f64) -> f64 {
    if a.is_nan() || a > b { a } else { b }
}

/// Whether `section` is of line elements, whose nodes carry no stress tensor.
fn is_line(section: &Section) -> bool {
    matches!(section.kind, SectionKind::Beam { .. } | SectionKind::Rod { .. })
}

fn safety_factor(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::Mesh("results.safety_factor"))?;
    let required = opt::<f64>(p, "required")?;
    if required.is_some_and(|r| !(r > 0.0 && r.is_finite())) {
        return Err(EngineError::invalid("required", "must be a positive factor"));
    }
    let result = current_result(s, &step)?;
    let pick = Pick { frame: optional_index(p, "frame")?, ..Pick::default() };
    if pick.frame.is_some() && matches!(result.kind(), Kind::Static(r) if r.nonlinear.is_none()) {
        return Err(EngineError::invalid("frame", format!("step `{step}` is linear static: its result has no frames")));
    }
    // The tensor a step keeps for a beam or truss has no part in its neighbours' nodal stress.
    let mut lines: BTreeSet<u32> = BTreeSet::new();
    for section in s.model.sections().values().filter(|section| is_line(section)) {
        lines.extend(s.model.resolve_set(&section.set)?.elements);
    }
    let stress = safety_stresses(&s.model, &result, pick, &lines)?;
    let nodes = result.nodes();
    let only: Option<BTreeSet<u32>> = match opt::<String>(p, "set")? {
        Some(name) => Some(s.model.resolve_set(&name)?.nodes.into_iter().collect()),
        None => None,
    };
    // Only what is assessed needs a yield strength.
    let here: Vec<u32> = nodes.iter().copied().filter(|n| only.as_ref().is_none_or(|only| only.contains(n))).collect();
    let yields = element_yields(&s.model, &here, &|section| !is_line(section))?;
    // The shells of a linear static step hold the stresses of both faces.
    let shells: BTreeMap<u32, &ShellResult> = match result.kind() {
        Kind::Static(r) if r.nonlinear.is_none() => r.shells.iter().map(|e| (e.label, e)).collect(),
        _ => BTreeMap::new(),
    };

    let (mut sections, mut warnings) = (Vec::new(), Vec::new());
    let mut below = BTreeSet::new();
    let mut least: Option<(Worst, &str)> = None;
    for (name, section) in s.model.sections() {
        fieldcraft_model::progress::check()?;
        if is_line(section) {
            warnings.push(format!("section `{name}` is a beam or truss: its nodes carry no stress tensor, and are not assessed"));
            continue;
        }
        let mut worst: Option<Worst> = None;
        let mut one_face = false;
        for label in s.model.resolve_set(&section.set)?.elements {
            let (Some(element), Some(&strength)) = (s.model.element(label), yields.get(&label)) else { continue };
            let shell = shells.get(&label).map(|e| &e.stress);
            one_face |= shell.is_none() && matches!(section.kind, SectionKind::Shell { .. } | SectionKind::AxisymmetricShell { .. });
            for (i, &node) in element.nodes.iter().enumerate() {
                if only.as_ref().is_some_and(|only| !only.contains(&node)) {
                    continue;
                }
                let von_mises = match shell {
                    Some(e) => {
                        let (Some(bottom), Some(middle), Some(top)) = (e.bottom.get(i), e.middle.get(i), e.top.get(i)) else {
                            return Err(EngineError::Params(format!(
                                "the result of step `{step}` lacks a face's stress at node {node} of shell {label}: solve it again"
                            )));
                        };
                        [bottom, middle, top].into_iter().map(von_mises).reduce(worse)
                    }
                    None => nodes.binary_search(&node).ok().and_then(|k| stress.get(k)).map(von_mises),
                };
                let Some(von_mises) = von_mises else { continue };
                if !von_mises.is_finite() {
                    return Err(EngineError::Params(format!("the stress at node {node} of step `{step}` is no finite number")));
                }
                let here = Worst { node, von_mises, strength };
                if required.is_some_and(|required| here.factor() < required) {
                    below.insert(node);
                }
                if worst.is_none_or(|w| here.factor() < w.factor()) {
                    worst = Some(here);
                }
            }
        }
        if one_face {
            warnings
                .push(format!("section `{name}` is a shell: this step keeps its top surface's nodal stress, so the other surface is not assessed"));
        }
        let Some(worst) = worst else { continue };
        if least.is_none_or(|(l, _)| worst.factor() < l.factor()) {
            least = Some((worst, name.as_str()));
        }
        let mut row = worst.json(name);
        row["material"] = json!(section.material);
        sections.push(row);
    }
    let Some((worst, name)) = least else {
        let why = format!("step `{step}` has no stress to assess: no solid, 2D or shell section has a node here");
        return Err(EngineError::Params(why));
    };
    let mut reply = json!({"step": step, "minimum": worst.json(name), "sections": sections, "warnings": warnings});
    if let Some(required) = required {
        reply["required"] = json!(required);
        reply["passes"] = json!(below.is_empty());
        reply["below"] = json!(below.len());
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// In millimetres, newtons and megapascals: two bars of one 10 × 10 × 10 hex8, `Weak` (yield 100) and
    /// `Strong` (yield 300), each held on symmetry planes and pulled by `Pull` with the traction 50 on its end,
    /// so that both carry a uniaxial stress of 50. The step `Rest` has no load.
    fn bars() -> Session {
        let mut script = vec![json!({"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}})];
        for (k, (bar, strength)) in [("Weak", 100), ("Strong", 300)].into_iter().enumerate() {
            let y = 20.0 * k as f64;
            let corners: Vec<[f64; 3]> = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
                .iter()
                .map(|c| [10.0 * f64::from(c[0]), y + 10.0 * f64::from(c[1]), 10.0 * f64::from(c[2])])
                .collect();
            script.push(json!({"command": "mesh.block", "params": {"body": bar, "kind": "hex8", "corners": corners, "divisions": [1, 1, 1], "faces": {"6": "x0", "4": "x1", "3": "y0", "1": "z0"}}}));
            script.push(json!({"command": "model.set.create", "params": {"name": bar, "geometry": [{"body": bar}]}}));
            script.push(json!({"command": "model.material.create", "params": {"name": bar, "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}}));
            script.push(json!({"command": "model.material.strength", "params": {"name": bar, "yield": strength}}));
            script.push(json!({"command": "model.section.create", "params": {"name": bar, "set": bar, "material": bar, "kind": {"type": "solid"}}}));
        }
        for face in ["x0", "x1", "y0", "z0"] {
            let both = [json!({"body": "Weak", "face": face}), json!({"body": "Strong", "face": face})];
            script.push(json!({"command": "model.set.create", "params": {"name": face, "geometry": both}}));
        }
        for (name, plane, set) in [("symx", "x", "x0"), ("symy", "y", "y0"), ("symz", "z", "z0")] {
            script.push(json!({"command": "model.boundary_condition.create", "params": {"name": name, "type": "symmetry", "target": {"set": set}, "plane": plane}}));
        }
        script.push(
            json!({"command": "model.load.create", "params": {"name": "Pull", "type": "force", "target": {"set": "x1"}, "vector": [10000, 0, 0]}}),
        );
        for (step, loads) in [("Load", json!(["Pull"])), ("Rest", json!([]))] {
            script.push(json!({"command": "model.step.create", "params": {"name": step, "procedure": {"type": "static"}, "boundary_conditions": ["symx", "symy", "symz"], "loads": loads}}));
            script.push(json!({"command": "solve.static", "params": {"step": step}}));
        }
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        s
    }

    fn close(v: &Value, want: f64) -> bool {
        (v.as_f64().unwrap() - want).abs() < 1e-6 * want
    }

    /// Uniaxial tension of 50 MPa: the factors are 100/50 and 300/50.
    #[test]
    fn each_section_has_its_least_factor() {
        let mut s = bars();
        let journal = s.journal.len();
        let r = s.execute("results.safety_factor", &json!({"step": "Load", "required": 3})).unwrap();
        assert_eq!(s.journal.len(), journal, "a query");
        for (row, (name, strength)) in r["sections"].as_array().unwrap().iter().zip([("Strong", 300.0), ("Weak", 100.0)]) {
            assert_eq!((row["section"].as_str(), row["material"].as_str()), (Some(name), Some(name)), "{r}");
            assert!(close(&row["factor"], strength / 50.0) && close(&row["von_mises"], 50.0) && close(&row["yield"], strength), "{r}");
        }
        assert!(r["minimum"]["section"] == "Weak" && close(&r["minimum"]["factor"], 2.0), "{r}");
        assert_eq!((r["passes"].as_bool(), r["below"].as_u64()), (Some(false), Some(8)), "{r}");
        let r = s.execute("results.safety_factor", &json!({"step": "Load", "set": "Strong", "required": 3})).unwrap();
        assert!(r["passes"] == true && r["sections"].as_array().unwrap().len() == 1, "{r}");
        let r = s.execute("results.safety_factor", &json!({"step": "Rest"})).unwrap();
        assert!(r["minimum"]["factor"] == "infinity" && r.get("passes").is_none(), "{r}");
        for p in [
            json!({"step": "Load", "required": 0}),
            json!({"step": "Load", "required": "x"}),
            json!({"step": "Nope"}),
            json!({"step": "Load", "frame": 0}),
            json!({"step": "Load", "set": "Nope"}),
        ] {
            assert!(s.execute("results.safety_factor", &p).is_err(), "{p}");
        }
    }

    /// A truss of a material without a yield strength, between two corners that are held, is not assessed
    /// and needs none; neither does a solid outside the set asked for.
    #[test]
    fn only_what_is_assessed_needs_a_yield_strength() {
        let mut s = bars();
        let corners: Vec<u32> = s.model.nodes().iter().filter(|(_, n)| n.xyz[0] == 0.0 && n.xyz[2] == 0.0).map(|(l, _)| *l).collect();
        let at = |s: &Session, l: &u32| s.model.node(*l).unwrap().xyz[1];
        let low = *corners.iter().min_by(|a, b| at(&s, a).total_cmp(&at(&s, b))).unwrap();
        let held = *corners.iter().find(|l| (at(&s, l) - 0.02).abs() < 1e-9).unwrap();
        s.run_script(&json!([
            {"command": "mesh.element.add", "params": {"label": 90, "kind": "rod2", "nodes": [low, held]}},
            {"command": "model.set.create", "params": {"name": "wire", "elements": [90]}},
            {"command": "model.material.create", "params": {"name": "Wire", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "wire", "set": "wire", "material": "Wire", "kind": {"type": "rod", "area": 1}}},
            {"command": "solve.static", "params": {"step": "Load"}}
        ]))
        .unwrap();
        let r = s.execute("results.safety_factor", &json!({"step": "Load"})).unwrap();
        assert!(close(&r["minimum"]["factor"], 2.0) && r["warnings"][0].as_str().unwrap().contains("wire"), "{r}");
        assert_eq!((worse(f64::NAN, 1.0).is_nan(), worse(1.0, f64::NAN).is_nan(), worse(1.0, 2.0)), (true, true, 2.0));
    }

    /// The two bars' corners on all three symmetry planes and on two: 20 apart, both held along Y and Z. The
    /// first is the set `corner`.
    fn corners(s: &mut Session) -> [u32; 2] {
        let at = |s: &Session, y: f64| {
            let close = |x: &[f64; 3]| x[0] == 0.0 && (x[1] - y).abs() < 1e-9 && x[2] == 0.0;
            s.model.nodes().iter().find(|(_, n)| close(&n.xyz)).map(|(l, _)| *l).unwrap()
        };
        let ends = [at(s, 0.0), at(s, 0.02)];
        s.execute("model.set.create", &json!({"name": "corner", "nodes": [ends[0]]})).unwrap();
        ends
    }

    /// An unloaded truss between two nodes.
    fn wire(s: &mut Session, ends: [u32; 2]) {
        s.run_script(&json!([
            {"command": "mesh.element.add", "params": {"label": 90, "kind": "rod2", "nodes": ends}},
            {"command": "model.set.create", "params": {"name": "wire", "elements": [90]}},
            {"command": "model.material.create", "params": {"name": "Wire", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "wire", "set": "wire", "material": "Wire", "kind": {"type": "rod", "area": 1}}}
        ]))
        .unwrap();
    }

    /// The least factor at the corner of `step`, solved by `solve`.
    fn corner_factor(s: &mut Session, solve: &str, step: &str) -> f64 {
        s.execute(solve, &json!({"step": step})).unwrap();
        s.execute("results.safety_factor", &json!({"step": step, "set": "corner"})).unwrap()["minimum"]["factor"].as_f64().unwrap()
    }

    /// An unloaded truss at a solid's node leaves the solid's stress there as it is.
    #[test]
    fn a_truss_does_not_dilute_a_solids_static_stress() {
        let mut s = bars();
        let ends = corners(&mut s);
        let alone = corner_factor(&mut s, "solve.static", "Load");
        wire(&mut s, ends);
        let joined = corner_factor(&mut s, "solve.static", "Load");
        assert!((joined / alone - 1.0).abs() < 1e-9, "{joined} with the truss, {alone} without");
    }

    /// Nor in an explicit step, whose nodal stresses are averaged over the elements.
    #[test]
    fn a_truss_does_not_dilute_a_solids_explicit_stress() {
        let mut s = bars();
        for bar in ["Weak", "Strong"] {
            let material = json!({"name": bar, "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9});
            s.execute("model.material.edit", &material).unwrap();
            s.execute("model.material.strength", &json!({"name": bar, "yield": 100})).unwrap();
            let formulation = json!({"integration": "reduced"});
            let section = json!({"name": bar, "set": bar, "material": bar, "kind": {"type": "solid"}, "formulation": formulation});
            s.execute("model.section.edit", &section).unwrap();
        }
        let ends = corners(&mut s);
        let step = json!({"name": "Hit", "procedure": {"type": "explicit_dynamic", "end_time": 2e-5}, "boundary_conditions": ["symx", "symy", "symz"], "loads": ["Pull"]});
        s.execute("model.step.create", &step).unwrap();
        let alone = corner_factor(&mut s, "solve.explicit", "Hit");
        wire(&mut s, ends);
        let joined = corner_factor(&mut s, "solve.explicit", "Hit");
        assert!((joined / alone - 1.0).abs() < 1e-9, "{joined} with the truss, {alone} without");
    }

    /// A shell strip in tension and bending yields first on the face where they add up, whichever
    /// way its normal points: a cantilever 10 long and wide and 1 thick (ν = 0) with the end force
    /// N = 1000 and end moment M = 100 has σ = N/(b t) ± 6 M/(b t²) = 100 ± 60 MPa.
    #[test]
    fn both_faces_of_a_shell_are_assessed() {
        for (nodes, moment) in [([1, 2, 3, 4], 100), ([1, 2, 3, 4], -100), ([1, 4, 3, 2], 100)] {
            let mut s = Session::default();
            s.run_script(&json!([
                {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [10, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 3, "xyz": [10, 10, 0]}},
                {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0, 10, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": nodes}},
                {"command": "model.set.create", "params": {"name": "strip", "elements": [1]}},
                {"command": "model.set.create", "params": {"name": "root", "nodes": [1, 4]}},
                {"command": "model.set.create", "params": {"name": "tip", "nodes": [2, 3]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0}}},
                {"command": "model.material.strength", "params": {"name": "Steel", "yield": 240}},
                {"command": "model.section.create", "params": {"name": "strip", "set": "strip", "material": "Steel", "kind": {"type": "shell", "thickness": 1}}},
                {"command": "model.boundary_condition.create", "params": {"name": "Root", "type": "fixed", "target": {"set": "root"}}},
                {"command": "model.load.create", "params": {"name": "N", "type": "force", "target": {"set": "tip"}, "vector": [1000, 0, 0]}},
                {"command": "model.load.create", "params": {"name": "M", "type": "moment", "target": {"set": "tip"}, "vector": [0, moment, 0]}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["Root"], "loads": ["N", "M"]}},
                {"command": "solve.static", "params": {"step": "Load"}},
            ]))
            .unwrap();
            let r = s.execute("results.safety_factor", &json!({"step": "Load"})).unwrap();
            assert!(close(&r["minimum"]["von_mises"], 160.0) && close(&r["minimum"]["factor"], 1.5), "{r}");
            assert_eq!(r["warnings"], json!([]), "{r}");
        }
    }
}
