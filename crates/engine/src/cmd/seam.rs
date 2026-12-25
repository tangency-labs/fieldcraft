//! `interaction.weld.seam`: a fillet or butt weld along a shell edge, onto another sheet whose mesh
//! need not match. The weld is a strip of `quad4` shells as thick as its throat, from the sides of
//! the shells along the edge to the other sheet, as the welds of a shell model are drawn in A. F.
//! Hobbacher, *Recommendations for Fatigue Design of Welded Joints and Components* (IIW), 2nd ed.,
//! Springer 2016, §2.2 (inclined shell elements of the weld's stiffness). The strip shares the
//! edge's nodes; each of its nodes on the other sheet is fastened to the element faces under the
//! weld's leg as a bolt's shank is to its bearing face ([`super::bolt`]).

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use fieldcraft_fem::shell::{Shell, ShellSection};
use fieldcraft_model::{Elastic, ElementEdge, ElementKind, Formulation, Model, Section, SectionKind, Set};
use serde_json::{Value, json};

use super::bolt::{End, dot, fasten, is_fastened, next, next_node, norm, not_in_use, short_enough, sub, unfasten};
use super::weld::{ROUND_OFF, land, sheet};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes along one seam.
pub const MAX_NODES: usize = 1000;

/// Integration points through the strip's thickness, as a shell section has by default.
const POINTS: u32 = 5;

pub const CREATE: CommandSpec = CommandSpec {
    id: "interaction.weld.seam",
    label: "Seam Weld",
    params: r#"{"name": "S", "edge": "web foot" (the welded edge of the first sheet: a set of its nodes, of geometry edges or of element edges; of nodes, the shells' free sides between them are welded), "sheet": "flange" (the other sheet: a set of shells or of element faces), "throat": 4 (the weld's throat; both throats together for a weld on both sides), "material": "Steel"} — a seam weld from a shell edge onto another sheet, whose mesh need not match: a strip of quad4 shells as thick as the throat from the edge to the closest points of the other sheet, spread there over the element faces under the weld's leg (√2 times the throat) by distributing couplings. Reports the strip's elements, the seam's length and the least and greatest gap it bridges. The strip's section forces (solve.probe with those elements) are the weld's line forces, their first axis midway between the edge and the strip's other side: along the seam where its gap is constant (results.seam_stress takes the edge's own direction). Removed by interaction.weld.delete"#,
    form: Some(super::forms::SEAM_WELD),
    kind: CommandKind::Model,
    requires: &[Requirement::Material, Requirement::Set, Requirement::Mesh],
    run: create,
};

/// The names of what one node of a seam makes: its reference point, end-node set and face set.
struct Names([String; 3]);

impl Names {
    /// Of node `i`, counted from 0 (and named from 1).
    fn of(weld: &str, i: usize) -> Names {
        Names(["", "-node", "-face"].map(|tail| format!("{weld}-{}{tail}", i + 1)))
    }

    fn end(&self) -> End<'_> {
        let [point, held, face] = &self.0;
        End { point, held, face }
    }
}

/// The sides of shells the set `set` names, each by its two nodes: the element edges it holds, or
/// the free sides (of one 2D element only) between its nodes.
fn sides(model: &Model, set: &str) -> Result<Vec<[u32; 2]>> {
    if model.set(set).is_none() {
        return Err(EngineError::invalid("edge", format!("names no set (`{set}`)")));
    }
    let resolved = model.resolve_set(set)?;
    let mut found: BTreeMap<[u32; 2], (usize, ElementEdge)> = BTreeMap::new();
    let mut take = |edge: ElementEdge| {
        if let Some([a, b, ..]) = model.edge_nodes(edge).as_deref() {
            found.entry([*a.min(b), *a.max(b)]).or_insert((0, edge)).0 += 1;
        }
    };
    let flat = |label: u32| model.element(label).is_some_and(|e| e.kind.dimension() == 2);
    let listed: Vec<ElementEdge> = resolved.edges.iter().copied().filter(|e| flat(e.element)).collect();
    let free = listed.is_empty();
    if free {
        let nodes: BTreeSet<u32> = resolved.nodes.iter().copied().collect();
        for (&element, e) in model.elements().iter().filter(|(_, e)| e.kind.dimension() == 2) {
            for (edge, ends) in (1..).zip(e.kind.edges()) {
                if ends.iter().take(2).all(|&i| e.nodes.get(i).is_some_and(|n| nodes.contains(n))) {
                    take(ElementEdge { element, edge });
                }
            }
        }
    } else {
        listed.into_iter().for_each(&mut take);
    }
    let mut sides = Vec::new();
    for (_, edge) in found.into_values().filter(|(shells, _)| !free || *shells == 1) {
        match model.edge_nodes(edge).as_deref() {
            Some([a, b]) => sides.push([*a, *b]),
            _ => {
                let why = format!("holds a side of the second-order element {}: seam welds take tri3 and quad4 shells", edge.element);
                return Err(EngineError::invalid("edge", why));
            }
        }
    }
    if sides.is_empty() {
        return Err(EngineError::invalid("edge", format!("must be a set along an edge of shells: `{set}` has no free side of one")));
    }
    Ok(sides)
}

fn create(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let edge: String = super::req(p, "edge")?;
    let onto: String = super::req(p, "sheet")?;
    let throat: f64 = super::req(p, "throat")?;
    let material: String = super::req(p, "material")?;
    let leg = throat * SQRT_2;
    // The strip's bending stiffness is of its thickness cubed.
    if !(throat > 0.0 && leg.is_finite() && (throat * throat * throat).is_finite()) {
        return Err(EngineError::invalid("throat", "must be a positive length"));
    }
    if let Some((other, _)) = s.model.sections().iter().find(|(_, s)| s.kind.is_continuum_2d()) {
        return Err(EngineError::Params(format!("a seam weld is of shells, which a model of 2D sections (`{other}`) cannot have beside them")));
    }
    let sides = sides(&s.model, &edge)?;
    let along: BTreeSet<u32> = sides.iter().flatten().copied().collect();
    if along.len() > MAX_NODES || sides.len() > MAX_NODES {
        return Err(EngineError::invalid("edge", format!("has more than {MAX_NODES} nodes or sides: weld it in parts")));
    }
    short_enough(&name, Names::of(&name, along.len().saturating_sub(1)).0.iter().map(String::len).max().unwrap_or(0))?;
    let faces = sheet(&s.model, "sheet", &onto)?;

    // Each node of the edge: its position, its image on the other sheet and the image's label.
    let mut images: BTreeMap<u32, ([f64; 3], [f64; 3], u32)> = BTreeMap::new();
    let (mut least, mut most) = (f64::INFINITY, 0.0f64);
    let mut last = s.model.nodes().keys().next_back().copied();
    for (i, &label) in along.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let missing = || EngineError::Params(format!("node {label} is not in the mesh"));
        let at = s.model.node(label).ok_or_else(missing)?.xyz;
        let broken = |why: String| EngineError::invalid("edge", format!("has a node that {why} (node {label})"));
        let (image, gap, under) = land(&faces, at, leg).map_err(|why| broken(format!("cannot be welded: its closest points {why}")))?;
        let largest = at.iter().chain(&image).fold(0.0f64, |m, c| m.max(c.abs()));
        if !(gap > ROUND_OFF * largest && gap.is_finite()) {
            return Err(broken("touches the other sheet, so the weld has no height: leave half the sheet's thickness between them".into()));
        }
        (least, most) = (least.min(gap), most.max(gap));
        let node = next_node(&s.model, last.as_ref())?;
        last = Some(node);
        s.model.set_node(node, image)?;
        let names = Names::of(&name, i);
        s.model.add_set(names.end().face, Set { faces: under, ..Set::default() })?;
        fasten(&mut s.model, &names.end(), node)?;
        images.insert(label, (at, image, node));
    }

    // The strip's shape is checked alone, whatever its material.
    let strip = ShellSection::new(throat, 0.0, &Elastic::Isotropic { young: 1.0, poisson: 0.0 })
        .map_err(|e| EngineError::invalid("throat", e.to_string()))?;
    let (mut elements, mut length) = (Vec::new(), 0.0);
    let mut element = next(s.model.elements().keys().next_back())?;
    for [a, b] in sides {
        let (Some(&(pa, qa, ia)), Some(&(pb, qb, ib))) = (images.get(&a), images.get(&b)) else { continue };
        let side = norm(sub(pb, pa));
        // Steeper than that, a side runs into the sheet rather than along it.
        if norm(sub(qb, qa)) < side * FRAC_1_SQRT_2 {
            return Err(EngineError::invalid(
                "edge",
                format!("must run along the other sheet: its side from node {a} to node {b} is at more than 45° to it"),
            ));
        }
        // Whichever way the sheet's shells face, the way from it to each end is along its normal there.
        if dot(sub(pa, qa), sub(pb, qb)) <= 0.0 {
            return Err(EngineError::invalid(
                "edge",
                format!("must run on one side of the other sheet: its side from node {a} to node {b} goes through it"),
            ));
        }
        // What the solvers refuse of a shell: a gap too small for the side's length, a strip too warped.
        Shell::new(ElementKind::Quad4, &[pa, pb, qb, qa], strip).map_err(|e| {
            EngineError::invalid("edge", format!("makes no shell with the other sheet along its side from node {a} to node {b}: {e}"))
        })?;
        s.model.set_element(element, ElementKind::Quad4, vec![a, b, ib, ia])?;
        elements.push(element);
        length += side;
        element = next(Some(&element))?;
    }
    s.model.add_set(&name, Set { elements: elements.clone(), ..Set::default() })?;
    let kind = SectionKind::Shell { thickness: throat, offset: 0.0, points: POINTS };
    s.model.add_section(&name, Section { set: name.clone(), material, kind, formulation: Formulation::default(), reference_point: None })?;
    Ok(json!({"name": name, "section": name, "elements": elements, "length": length, "gap": {"min": least, "max": most}}))
}

/// Whether `name` could be a seam weld: a shell section on a set of its own name.
pub(super) fn is_strip(model: &Model, name: &str) -> bool {
    model.section(name).is_some_and(|s| s.set == name && matches!(s.kind, SectionKind::Shell { .. }))
}

/// What a seam weld is made of.
pub(super) struct Strip {
    /// Its shells and their nodes: two on the edge, then two on the other sheet.
    pub elements: Vec<(u32, [u32; 4])>,
    /// The names of what each node on the other sheet is fastened with, and the node.
    held: Vec<(Names, u32)>,
}

/// The seam weld `name`, or `None` when that is not what `name` is.
pub(super) fn strip(model: &Model, name: &str) -> Option<Strip> {
    let elements = &model.set(name).filter(|_| is_strip(model, name))?.elements;
    // The strip's own nodes: those its couplings hold.
    let mut held: Vec<(Names, u32)> = Vec::new();
    for i in 0..MAX_NODES {
        let names = Names::of(name, i);
        let end = names.end();
        let node = model.set(end.held).and_then(|set| set.nodes.first().copied());
        let Some(node) = node.filter(|&n| is_fastened(model, &end, n) && model.set(end.face).is_some()) else { break };
        held.push((names, node));
    }
    // Each element of the weld's set ends on two of them, and each of them is on one: the set may have been edited.
    let own: BTreeSet<u32> = held.iter().map(|(_, n)| *n).collect();
    let mut used = BTreeSet::new();
    let mut found = Vec::new();
    for &label in elements {
        let e = model.element(label).filter(|e| e.kind == ElementKind::Quad4)?;
        let nodes @ [a, b, c, d]: [u32; 4] = e.nodes.as_slice().try_into().ok()?;
        if !(own.contains(&c) && own.contains(&d)) || own.contains(&a) || own.contains(&b) {
            return None;
        }
        used.extend([c, d]);
        found.push((label, nodes));
    }
    (!used.is_empty() && used == own).then_some(Strip { elements: found, held })
}

/// Remove the seam weld `name`; false when that is not what `name` is.
pub(super) fn delete(model: &mut Model, name: &str) -> Result<bool> {
    let Some(Strip { elements, held }) = strip(model, name) else { return Ok(false) };
    model.remove_section(name)?;
    model.remove_set(name)?;
    for (names, _) in &held {
        unfasten(model, &names.end())?;
        model.remove_set(names.end().face)?;
    }
    let nodes: Vec<u32> = held.iter().map(|(_, n)| *n).collect();
    for (label, _) in elements {
        fieldcraft_model::progress::check()?;
        not_in_use(model, label, &nodes)?;
        model.remove_element(label)?;
    }
    for node in nodes {
        model.remove_node(node)?;
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    const YOUNG: f64 = 210_000.0;
    const WEB: f64 = 2.0;
    const THROAT: f64 = 3.0;
    /// The web's width along the seam, its height and the gap under it.
    const SIZE: [f64; 3] = [10.0, 20.0, 1.0];

    /// In millimetres, newtons and megapascals: a flange of 3 × 3 quad4 shells at z = 0, all of it
    /// fixed in the step `Load`, and over it a web of one row of four quad4 shells in the plane
    /// y = 0, whose foot no node of the flange is under. Nothing joins them; Poisson's ratio is 0.
    fn joint() -> Session {
        let mut script = vec![json!({"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}})];
        let [width, height, gap] = SIZE;
        for i in 0..4u32 {
            for j in 0..4u32 {
                let xyz = [-6.0 + 7.0 * f64::from(i), -9.0 + 7.0 * f64::from(j), 0.0];
                script.push(json!({"command": "mesh.node.add", "params": {"label": 1 + 4 * i + j, "xyz": xyz}}));
            }
        }
        for i in 0..3u32 {
            for j in 0..3u32 {
                let n = 1 + 4 * i + j;
                script.push(
                    json!({"command": "mesh.element.add", "params": {"label": 1 + 3 * i + j, "kind": "quad4", "nodes": [n, n + 4, n + 5, n + 1]}}),
                );
            }
        }
        for k in 0..5u32 {
            let z = gap + height * f64::from(k) / 4.0;
            script.push(json!({"command": "mesh.node.add", "params": {"label": 21 + 2 * k, "xyz": [0.0, 0.0, z]}}));
            script.push(json!({"command": "mesh.node.add", "params": {"label": 22 + 2 * k, "xyz": [width, 0.0, z]}}));
        }
        for k in 0..4u32 {
            let n = 21 + 2 * k;
            script.push(json!({"command": "mesh.element.add", "params": {"label": 11 + k, "kind": "quad4", "nodes": [n, n + 1, n + 3, n + 2]}}));
        }
        script.extend([
            json!({"command": "model.set.create", "params": {"name": "flange", "elements": (1..=9).collect::<Vec<u32>>()}}),
            json!({"command": "model.set.create", "params": {"name": "web", "elements": [11, 12, 13, 14]}}),
            json!({"command": "model.set.create", "params": {"name": "ground", "nodes": (1..=16).collect::<Vec<u32>>()}}),
            json!({"command": "model.set.create", "params": {"name": "foot", "nodes": [21, 22]}}),
            json!({"command": "model.set.create", "params": {"name": "top", "nodes": [29, 30]}}),
            json!({"command": "model.set.create", "params": {"name": "side", "nodes": [21, 23]}}),
            json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": 0}}}),
            json!({"command": "model.section.create", "params": {"name": "flange", "set": "flange", "material": "Steel", "kind": {"type": "shell", "thickness": 2}}}),
            json!({"command": "model.section.create", "params": {"name": "web", "set": "web", "material": "Steel", "kind": {"type": "shell", "thickness": WEB}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "Ground", "type": "fixed", "target": {"set": "ground"}}}),
            json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}}}),
        ]);
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        s
    }

    fn seam() -> Value {
        json!({"name": "S", "edge": "foot", "sheet": "flange", "throat": THROAT, "material": "Steel"})
    }

    /// The probe of the web's top and of the strip under the load `vector` on the top.
    fn solve(s: &mut Session, strip: &Value, kind: &str, vector: [f64; 3]) -> Value {
        s.execute("model.load.create", &json!({"name": "Pull", "type": kind, "target": {"set": "top"}, "vector": vector})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": ["Ground"], "loads": ["Pull"]})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s.execute("solve.probe", &json!({"step": "Load", "nodes": [29, 30], "elements": strip})).unwrap()
    }

    /// A web on a rigid flange is a bar of two parts in series, the web and the weld: a pull F moves
    /// its top by F / (E w) (h / t + g / a), and a moment M about the seam turns it by
    /// 12 M / (E w) (h / t³ + g / a³). The weld carries F / w and M / w per length.
    #[test]
    fn a_seam_is_the_web_and_the_weld_in_series() {
        let ([w, h, g], load) = (SIZE, 100.0);
        for (kind, vector, power, factor) in [("force", [0.0, 0.0, load], 1, 1.0), ("moment", [load, 0.0, 0.0], 3, 12.0)] {
            let mut s = joint();
            let r = s.execute("interaction.weld.seam", &seam()).unwrap();
            assert_eq!(r["elements"].as_array().unwrap().len(), 1, "{r}");
            assert!((r["length"].as_f64().unwrap() - w).abs() < 1e-12 * w, "{r}");
            assert!(["min", "max"].iter().all(|k| (r["gap"][k].as_f64().unwrap() - g).abs() < 1e-12), "{r}");
            let probe = solve(&mut s, &r["elements"], kind, vector);
            let want = factor * load / (YOUNG * w) * (h / WEB.powi(power) + g / THROAT.powi(power));
            for node in probe["nodes"].as_array().unwrap() {
                let got = if power == 1 { &node["displacement"][2] } else { &node["rotation"][0] }.as_f64().unwrap();
                assert!((got / want - 1.0).abs() < 1e-6, "{kind}: {got} against {want}");
            }
            // N across the seam is the second of N, M across it the fifth of (N, M, Q).
            for forces in probe["elements"][0]["forces"].as_array().unwrap() {
                let [n, m] = [1, 4].map(|k| forces[k].as_f64().unwrap());
                let (n_want, m_want) = if power == 1 { (load / w, 0.0) } else { (0.0, load / w) };
                assert!((n - n_want).abs() < 1e-5 && (m.abs() - m_want).abs() < 1e-5, "{kind}: {forces}");
            }
        }
    }

    /// The set may hold the element's edge itself instead of its nodes.
    #[test]
    fn an_edge_set_welds_the_same_sides() {
        let (mut by_nodes, mut by_edge) = (joint(), joint());
        by_nodes.execute("interaction.weld.seam", &seam()).unwrap();
        let foot = Set { edges: vec![ElementEdge { element: 11, edge: 1 }], ..Set::default() };
        by_edge.model.replace_set("foot", foot).unwrap();
        by_edge.execute("interaction.weld.seam", &seam()).unwrap();
        assert_eq!(by_nodes.model.elements(), by_edge.model.elements());
    }

    /// Deleting a seam leaves the model as it was before it; one whose strip another set holds, or
    /// whose set was edited, stays.
    #[test]
    fn deleting_a_seam_undoes_it() {
        let mut s = joint();
        let before = s.model.clone();
        let delete = json!({"name": "S"});
        let strip = s.execute("interaction.weld.seam", &seam()).unwrap()["elements"][0].as_u64().unwrap() as u32;
        let welded = s.model.clone();
        s.model.add_set("other", Set { elements: vec![strip], ..Set::default() }).unwrap();
        let e = s.execute("interaction.weld.delete", &delete).unwrap_err().to_string();
        assert!(e.contains("`other`"), "{e}");
        s.model = welded.clone();
        s.model.replace_set("S", Set { elements: vec![11], ..Set::default() }).unwrap();
        assert!(s.execute("interaction.weld.delete", &delete).is_err());
        assert!(s.model.element(11).is_some());
        s.model = welded;
        s.execute("interaction.weld.delete", &delete).unwrap();
        assert_eq!(s.model, before);
        for name in ["S", "web", "flange"] {
            assert!(s.execute("interaction.weld.delete", &json!({"name": name})).is_err(), "{name}");
        }
        assert_eq!(s.model, before);
    }

    /// Wrong parameters are refused and change nothing.
    #[test]
    fn hostile_params_change_nothing() {
        let mut s = joint();
        let model = s.model.clone();
        for (key, value) in [
            ("edge", json!("nope")),
            // No side of a shell, one that runs into the flange, and the flange's own.
            ("edge", json!("Steel")),
            ("edge", json!("side")),
            ("edge", json!("ground")),
            ("sheet", json!("nope")),
            ("sheet", json!("foot")),
            ("throat", json!(0)),
            ("throat", json!(-3)),
            ("throat", json!(1e308)),
            ("throat", json!("thick")),
            ("material", json!("Cheese")),
            ("name", json!("web")),
            ("name", json!("S".repeat(fieldcraft_model::MAX_NAME_LEN - 6))),
        ] {
            let mut p = seam();
            p[key] = value;
            assert!(s.execute("interaction.weld.seam", &p).is_err(), "{p}");
            assert_eq!(s.model, model, "{p}");
        }
    }

    /// An edge from one side of the sheet to the other is refused: its strip would cross itself.
    #[test]
    fn an_edge_through_the_sheet_is_refused() {
        let mut s = joint();
        s.model.set_node(22, [0.01, 0.0, -0.001]).unwrap(); // unit-factors: a length in metres
        let model = s.model.clone();
        let e = s.execute("interaction.weld.seam", &seam()).unwrap_err().to_string();
        assert!(e.contains("goes through it"), "{e}");
        assert_eq!(s.model, model);
    }

    /// A gap that vanishes beside the side's length makes a strip the shell element refuses: refused here.
    #[test]
    fn a_strip_that_is_no_shell_is_refused() {
        let mut s = joint();
        for (node, x) in [(21, 0.0), (22, 0.01)] {
            s.model.set_node(node, [x, 0.0, 1e-13]).unwrap();
        }
        let e = s.execute("interaction.weld.seam", &seam()).unwrap_err().to_string();
        assert!(e.contains("makes no shell"), "{e}");
    }

    /// A shell cannot stand beside 2D sections.
    #[test]
    fn a_model_of_2d_sections_is_refused() {
        let mut s = joint();
        s.execute("model.section.edit", &json!({"name": "web", "set": "web", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1}}))
            .unwrap();
        let e = s.execute("interaction.weld.seam", &seam()).unwrap_err().to_string();
        assert!(e.contains("2D sections"), "{e}");
    }

    /// The sides of second-order shells are refused by name.
    #[test]
    fn a_second_order_edge_is_refused() {
        let mut s = joint();
        let xyz = [[0.0, 5.0, 1.0], [8.0, 5.0, 1.0], [0.0, 5.0, 9.0], [4.0, 5.0, 1.0], [4.0, 5.0, 5.0], [0.0, 5.0, 5.0]];
        for (label, xyz) in (41..).zip(xyz) {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.model.set_element(41, ElementKind::Tri6, (41..=46).collect()).unwrap();
        s.model.replace_set("foot", Set { nodes: vec![41, 42, 44], ..Set::default() }).unwrap();
        let e = s.execute("interaction.weld.seam", &seam()).unwrap_err().to_string();
        assert!(e.contains("second-order"), "{e}");
    }
}
