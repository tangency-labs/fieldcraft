//! `assembly.instance.pattern`: linear and circular copies of a part instance.
//!
//! The pattern is part of the model ([`fieldcraft_model::patterns`]) and the geometry layer makes
//! its copies ([`fieldcraft_geometry::patterns`]) whenever the design is opened or cut again. When
//! the command makes them it also copies what the source already has: its mesh, tag for tag, and
//! its sections. Later changes of the source's cells reach the copies; its mesh and sections are
//! each body's own from then on.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::Design;
use fieldcraft_geometry::patterns::{PatternCopy, PatternReport};
use fieldcraft_model::geometry::{Classification, ElementTags};
use fieldcraft_model::{
    Directional, Elastic, Element, ElementEdge, ElementFace, Extent, GeometryRef, InstancePattern, MAX_ELEMENTS, MAX_NAME_LEN, MAX_NODES, Material,
    Model, PatternLayout, Section, SectionKind, Set,
};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const PATTERN: CommandSpec = CommandSpec {
    id: "assembly.instance.pattern",
    label: "Pattern",
    params: r#"{"name": "Row", "instance": "Bolt:1", "count": 6 (2..=1000, the original included), "pattern": {"type": "linear", "direction"?: [1, 0, 0] (any length), "spacing": 20 (between neighbours; negative goes the other way)} | {"type": "circular", "point"?: [0, 0, 0], "axis"?: [0, 0, 1], "angle"?: 360 (degrees, -360 to 360, right-handed about the axis)}} — repeats a part instance (by id, hierarchical path or unique display name; a sub-assembly with everything in it). A full circle is divided by the count, so no copy lands on the original; a smaller angle is the one from the original to the last copy, divided by count - 1. The copies are instances and bodies of their own: copy k (the original is 1) of body "B" is "B (Row:k)", of its cell "B/a" "B (Row:k)/a", and of instance id "3" "3@Row:k". They are made last, after the design's partitions, midsurfaces, merges and splits, so partition the original and the copies follow. A meshed original's elements, nodes and geometry tags are copied under fresh labels, and each section on it is assigned to the copies too, as section and set "<name>_Row". Loads, boundary conditions, contact and other sets are not copied. Refused: a copy that would lie on another body, and turning a part with an orthotropic material (its axes are the global ones) or a 2D section"#,
    form: Some(super::forms::ASSEMBLY_INSTANCE_PATTERN),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: pattern,
};

/// How near ±360 an angle is the full circle.
const FULL_CIRCLE_TOLERANCE: f64 = 1e-9; // unit-factors: relative to a full turn

/// `[x, y, z]` at `key` of the `pattern` parameter, `default` when it is left out.
fn vector(v: &Value, key: &str, default: [f64; 3]) -> Result<[f64; 3]> {
    match v.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(_) => super::xyz(v, key).map_err(|_| EngineError::param(format!("pattern/{key}"), ProblemKind::NotAVector { len: 3 })),
    }
}

/// The layout the `pattern` parameter describes, for `count` instances.
fn layout(p: &Value, count: u32) -> Result<PatternLayout> {
    let v = match p.get("pattern") {
        None | Some(Value::Null) => return Err(EngineError::param("pattern", ProblemKind::Required)),
        Some(v @ Value::Object(_)) => v,
        Some(_) => return Err(EngineError::param("pattern", ProblemKind::NotAnObject)),
    };
    match v.get("type").and_then(Value::as_str) {
        Some("linear") => {
            let spacing = match v.get("spacing") {
                None | Some(Value::Null) => return Err(EngineError::param("pattern/spacing", ProblemKind::Required)),
                Some(s) => s.as_f64().ok_or_else(|| EngineError::param("pattern/spacing", ProblemKind::NotANumber))?,
            };
            if spacing == 0.0 {
                return Err(EngineError::invalid("pattern/spacing", "must not be zero: the copies would lie on the original"));
            }
            Ok(PatternLayout::Linear { direction: vector(v, "direction", [1.0, 0.0, 0.0])?, spacing })
        }
        Some("circular") => {
            let angle = match v.get("angle") {
                None | Some(Value::Null) => 360.0,
                Some(a) => a.as_f64().ok_or_else(|| EngineError::param("pattern/angle", ProblemKind::NotANumber))?,
            };
            if !(angle.abs() <= 360.0) {
                return Err(EngineError::param("pattern/angle", ProblemKind::NotInRange { min: -360.0, max: 360.0 }));
            }
            if angle == 0.0 {
                return Err(EngineError::invalid("pattern/angle", "must not be zero: the copies would lie on the original"));
            }
            // A full circle comes back to the original, so it has `count` gaps, not `count - 1`.
            let full = angle.abs() >= 360.0 * (1.0 - FULL_CIRCLE_TOLERANCE);
            let gaps = if full { count } else { count.saturating_sub(1).max(1) };
            let step = angle.to_radians() / f64::from(gaps);
            Ok(PatternLayout::Circular { point: vector(v, "point", [0.0; 3])?, axis: vector(v, "axis", [0.0, 0.0, 1.0])?, step })
        }
        other => Err(EngineError::param("pattern", ProblemKind::UnknownVariant(other.map(fieldcraft_model::short)))),
    }
}

fn pattern(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let key = match p.get("instance") {
        None | Some(Value::Null) => return Err(EngineError::param("instance", ProblemKind::Required)),
        Some(v) => v.as_str().filter(|k| !k.trim().is_empty()).ok_or_else(|| EngineError::param("instance", ProblemKind::NotAName))?,
    };
    let max = fieldcraft_model::patterns::MAX_PATTERN_COUNT;
    let count = p
        .get("count")
        .and_then(Value::as_u64)
        .and_then(|n| u32::try_from(n).ok())
        .filter(|n| (2..=max).contains(n))
        .ok_or_else(|| super::wrong(p, "count", ProblemKind::NotAWholeNumber { min: 2, max: i64::from(max) }))?;
    let layout = layout(p, count)?;
    let Some(instance) = s.model.instance(key).map(|i| i.id.clone()) else {
        return Err(EngineError::invalid("instance", format!("no part instance is `{}` (by id, path or unique name)", fieldcraft_model::short(key))));
    };

    let definition = InstancePattern { name: name.clone(), instance: instance.clone(), count, layout };
    let turns = definition.turns();
    // The command's lengths are in millimetres; the model's range is in metres.
    let mut metres = definition.clone();
    match &mut metres.layout {
        PatternLayout::Linear { spacing, .. } => *spacing = crate::units::geometry_length(*spacing),
        PatternLayout::Circular { point, .. } => *point = point.map(crate::units::geometry_length),
    }
    metres.check()?;
    let lifts = definition.motion(1)?.point([0.0; 3])[2] != 0.0;
    s.model.add_instance_pattern(definition)?;
    let mut reply = super::virtual_faces::reapply(s, &[format!("pattern {name}")], &[], json!({"name": name, "instance": instance, "count": count}))?;
    let design = s.design.clone();
    let Some((design, report)) = design.as_deref().and_then(|d| Some((d, d.patterns().iter().find(|r| r.name == name)?))) else {
        return Err(EngineError::Params("open a design first".into()));
    };
    refuse_coincident(design, report)?;

    let sections = sections_on(&s.model, report);
    if let Some((on, point)) = sections.iter().find_map(|on| Some((on, on.section.reference_point.as_ref()?))) {
        return Err(EngineError::Params(format!(
            "not supported yet: a pattern of a part with section `{}`, whose bounding planes move with reference point `{point}`: its copies would share that motion",
            on.name
        )));
    }
    if turns {
        refuse_turned(&s.model, &sections)?;
    } else if lifts && let Some(on) = sections.iter().find(|on| on.section.kind.extent().is_some()) {
        return Err(EngineError::Params(format!(
            "section `{}` of the instance is {}, which lies in the global XY plane, so its copies can only be moved in that plane: give a direction without a Z component",
            on.name,
            on.section.kind.name()
        )));
    }
    // Copies that are only moved keep to their section's orientation.
    let beams = if turns { beam_orientations(&s.model, &sections) } else { BTreeMap::new() };
    let copied = copy_mesh(&mut s.model, report, &beams)?;
    // The nodes of the revolved sections' own elements: a part may have others, and nodes no element uses.
    let inside = |on: &SourceSection| {
        let set = s.model.resolve_set_partial(&on.section.set).map(|r| r.elements).unwrap_or_default();
        copied.iter().any(|copy| {
            set.iter()
                .filter_map(|e| s.model.element(*copy.elements.get(e)?))
                .flat_map(|e| &e.nodes)
                .any(|&n| s.model.node(n).is_some_and(|n| n.xyz[0] < 0.0))
        })
    };
    if let Some(on) = sections.iter().find(|on| matches!(on.section.kind.extent(), Some(Extent::Revolved)) && inside(on)) {
        return Err(EngineError::Params(format!(
            "section `{}` of the instance is {}, whose radius is X, and the copies would reach a negative X",
            on.name,
            on.section.kind.name()
        )));
    }
    let (section_names, set_names) = copy_sections(&mut s.model, report, &sections, &copied)?;

    if let Some(o) = reply.as_object_mut() {
        o.insert("instances".into(), json!(report.copies.iter().map(|c| &c.instance).collect::<Vec<_>>()));
        o.insert("bodies".into(), json!(report.copies.iter().flat_map(|c| &c.bodies).collect::<Vec<_>>()));
        o.insert("nodes".into(), json!(copied.iter().map(|c| c.nodes.len()).sum::<usize>()));
        o.insert("elements".into(), json!(copied.iter().map(|c| c.elements.len()).sum::<usize>()));
        o.insert("sections".into(), json!(section_names));
        o.insert("sets".into(), json!(set_names));
    }
    Ok(reply)
}

/// A body's volume, area, centroid and size.
struct Place {
    volume: f64,
    area: f64,
    centroid: [f64; 3],
    size: f64,
}

/// Refuse a pattern with a copy where another body already is: the same volume, area and
/// centroid, to the accuracy the kernel measures curved bodies with. The same pattern made twice
/// is one, and turning a part about an axis through its own centroid.
fn refuse_coincident(design: &Design, report: &PatternReport) -> Result<()> {
    let near = super::mirror::SAME_PLACE;
    let mine: BTreeSet<&str> = report.copies.iter().flat_map(|c| &c.bodies).map(String::as_str).collect();
    let mut placed: BTreeMap<&str, Place> = BTreeMap::new();
    for b in design.bodies.iter().filter(|b| !mine.contains(b.name.as_str())) {
        fieldcraft_model::progress::check()?;
        let m = b.measure()?;
        placed.insert(b.name.as_str(), Place { volume: m.volume, area: m.area, centroid: m.centroid, size: b.size()? });
    }
    let alike = |a: f64, b: f64| (a - b).abs() <= near * a.abs().max(b.abs());
    for copy in &report.copies {
        for (source, body) in report.bodies.iter().zip(&copy.bodies) {
            let Some(of) = placed.get(source.as_str()) else { continue };
            // A copy measures as its source does, at the moved centroid.
            let (volume, area, size, centroid) = (of.volume, of.area, of.size, copy.motion.point(of.centroid));
            let hit = placed.iter().find(|(_, o)| {
                let d = (0..3).map(|k| (o.centroid[k] - centroid[k]).powi(2)).sum::<f64>().sqrt();
                alike(o.volume, volume) && alike(o.area, area) && d <= near * size
            });
            if let Some((other, _)) = hit {
                return Err(EngineError::Params(format!("the copy `{body}` would lie on body `{other}`: change the spacing, the axis or the angle")));
            }
            placed.insert(body.as_str(), Place { volume, area, centroid, size });
        }
    }
    Ok(())
}

/// A section on the source: the part of its set that is on the source's bodies.
struct SourceSection {
    name: String,
    section: Section,
    geometry: Vec<GeometryRef>,
    /// The labels its set lists that are of the source's elements.
    elements: Vec<u32>,
    faces: Vec<ElementFace>,
    edges: Vec<ElementEdge>,
}

/// The source's elements (those that fill one of its bodies), in label order.
fn source_elements(c: &Classification, report: &PatternReport) -> BTreeSet<u32> {
    let bodies: BTreeSet<&str> = report.bodies.iter().map(String::as_str).collect();
    let mine: Vec<bool> = c.entities().iter().map(|r| bodies.contains(r.body.as_str())).collect();
    c.elements().iter().filter(|(_, t)| t.region.is_some_and(|r| mine.get(r as usize) == Some(&true))).map(|(&e, _)| e).collect()
}

fn sections_on(model: &Model, report: &PatternReport) -> Vec<SourceSection> {
    let elements = source_elements(model.classification(), report);
    model
        .sections()
        .iter()
        .filter_map(|(name, section)| {
            let set = model.set(&section.set)?;
            let on = SourceSection {
                name: name.clone(),
                section: section.clone(),
                geometry: set.geometry.iter().filter(|r| report.bodies.contains(&r.body)).cloned().collect(),
                elements: set.elements.iter().filter(|e| elements.contains(e)).copied().collect(),
                faces: set.faces.iter().filter(|f| elements.contains(&f.element)).copied().collect(),
                edges: set.edges.iter().filter(|e| elements.contains(&e.element)).copied().collect(),
            };
            (!(on.geometry.is_empty() && on.elements.is_empty() && on.faces.is_empty() && on.edges.is_empty())).then_some(on)
        })
        .collect()
}

/// Whether a material behaves the same in every direction.
fn isotropic(m: &Material) -> bool {
    let along_axes = |d: Option<Directional>| matches!(d, Some(Directional::Orthotropic(_)));
    !matches!(m.elastic, Some(Elastic::EngineeringConstants { .. }))
        && !m.thermal.as_ref().is_some_and(|t| along_axes(t.conductivity) || along_axes(t.expansion))
}

/// Refuse to turn what is defined in the global axes: an orthotropic material and a 2D section.
fn refuse_turned(model: &Model, sections: &[SourceSection]) -> Result<()> {
    for on in sections {
        let (name, section) = (&on.name, &on.section);
        if section.kind.extent().is_some() {
            return Err(EngineError::Params(format!(
                "section `{name}` of the instance is {}, which lies in the global XY plane, so its copies cannot be turned",
                section.kind.name()
            )));
        }
        if model.material(&section.material).is_some_and(|m| !isotropic(m)) {
            return Err(EngineError::Params(format!(
                "material `{}` of section `{name}` is orthotropic along the global axes, which would not turn with the copies",
                section.material
            )));
        }
    }
    Ok(())
}

/// The orientation of each beam element of `sections` (the section's; an element's own stays on
/// the element), so a turned copy keeps it.
fn beam_orientations(model: &Model, sections: &[SourceSection]) -> BTreeMap<u32, [f64; 3]> {
    let mut out = BTreeMap::new();
    for on in sections {
        let SectionKind::Beam { orientation, .. } = on.section.kind else { continue };
        for e in model.resolve_set_partial(&on.section.set).map(|r| r.elements).unwrap_or_default() {
            out.insert(e, orientation);
        }
    }
    out
}

/// The labels of one copy's mesh, by the source's.
struct CopiedMesh {
    nodes: BTreeMap<u32, u32>,
    elements: BTreeMap<u32, u32>,
}

/// The tag in `model` of what entity `tag` of the source's classification `c` is on `copy`;
/// `None` for an entity of a body that is not copied.
fn copied_tag(
    model: &mut Model,
    c: &Classification,
    bodies: &BTreeMap<&str, usize>,
    copy: &PatternCopy,
    made: &mut BTreeMap<u32, Option<u32>>,
    tag: u32,
) -> Result<Option<u32>> {
    if let Some(&t) = made.get(&tag) {
        return Ok(t);
    }
    let on = c.entity(tag).and_then(|r| Some((copy.bodies.get(*bodies.get(r.body.as_str())?)?, &r.entity)));
    let t = match on {
        Some((body, entity)) => Some(model.geometry_tag(&GeometryRef::new(body.as_str(), entity.clone())?)?),
        None => None,
    };
    made.insert(tag, t);
    Ok(t)
}

/// Copy the source's mesh onto each copy: fresh labels in the source's order, nodes shared within
/// a copy as they are in the source, tags on the copy's bodies, and beams turned with it.
fn copy_mesh(model: &mut Model, report: &PatternReport, beams: &BTreeMap<u32, [f64; 3]>) -> Result<Vec<CopiedMesh>> {
    let c = model.classification().clone();
    let bodies: BTreeMap<&str, usize> = report.bodies.iter().enumerate().map(|(k, b)| (b.as_str(), k)).collect();
    let elements: Vec<(u32, Element, ElementTags)> = source_elements(&c, report)
        .into_iter()
        .filter_map(|e| Some((e, model.element(e)?.clone(), c.elements().get(&e).cloned().unwrap_or_default())))
        .collect();
    let mut labels: BTreeSet<u32> = elements.iter().flat_map(|(_, e, _)| e.nodes.iter().copied()).collect();
    // A node on one of the source's vertices that no element uses is copied too.
    let on_source = |t: &u32| c.entity(*t).is_some_and(|r| bodies.contains_key(r.body.as_str()));
    labels.extend(c.nodes().iter().filter(|(_, t)| on_source(t)).map(|(&n, _)| n));
    let nodes: Vec<(u32, [f64; 3])> = labels.into_iter().filter_map(|n| Some((n, model.node(n)?.xyz))).collect();

    let copies = report.copies.len();
    let (new_nodes, new_elements) = (nodes.len().saturating_mul(copies), elements.len().saturating_mul(copies));
    for (what, have, new, max) in
        [("nodes", model.nodes().len(), new_nodes, MAX_NODES), ("elements", model.elements().len(), new_elements, MAX_ELEMENTS)]
    {
        if have.saturating_add(new) > max {
            return Err(EngineError::Params(format!("the copies would add {new} {what} to the model's {have}, past the {max} a model holds")));
        }
    }
    let (mut node, mut element) = super::fresh_labels(model, new_nodes, new_elements)?;

    let mut out = Vec::with_capacity(copies);
    for copy in &report.copies {
        fieldcraft_model::progress::check()?;
        let mut tags = BTreeMap::new();
        let mut made = CopiedMesh { nodes: BTreeMap::new(), elements: BTreeMap::new() };
        for &(label, xyz) in &nodes {
            model.set_node(node, copy.motion.point(xyz))?;
            if let Some(&t) = c.nodes().get(&label)
                && let Some(t) = copied_tag(model, &c, &bodies, copy, &mut tags, t)?
            {
                model.tag_node(node, t)?;
            }
            made.nodes.insert(label, node);
            node = node.saturating_add(1);
        }
        for (label, e, on) in &elements {
            let connected = e.nodes.iter().filter_map(|n| made.nodes.get(n).copied()).collect();
            model.set_element(element, e.kind, connected)?;
            if let Some(v) = e.beam_orientation.or_else(|| beams.get(label).copied())
                && e.kind.is_beam()
            {
                model.set_beam_orientation(element, copy.motion.vector(v))?;
            }
            if let Some(r) = on.region
                && let Some(t) = copied_tag(model, &c, &bodies, copy, &mut tags, r)?
            {
                model.tag_element(element, t)?;
            }
            for (&f, &t) in &on.faces {
                if let Some(t) = copied_tag(model, &c, &bodies, copy, &mut tags, t)? {
                    model.tag_element_face(element, f, t)?;
                }
            }
            for (&k, &t) in &on.edges {
                if let Some(t) = copied_tag(model, &c, &bodies, copy, &mut tags, t)? {
                    model.tag_element_edge(element, k, t)?;
                }
            }
            made.elements.insert(*label, element);
            element = element.saturating_add(1);
        }
        out.push(made);
    }
    Ok(out)
}

/// `base_pattern`, with a number when that name is `taken`; past the name limit it is cut to fit.
fn copy_name(base: &str, pattern: &str, taken: impl Fn(&str) -> bool) -> String {
    let full = format!("{base}_{pattern}");
    if full.len() <= MAX_NAME_LEN && !taken(&full) {
        return full;
    }
    let cut = |tail: String| full.chars().take(MAX_NAME_LEN.saturating_sub(tail.len())).chain(tail.chars()).collect::<String>();
    (1..1000).map(|k| cut(format!("-{k}"))).find(|n| !taken(n)).unwrap_or_else(|| cut(String::new()))
}

/// Assign each of the source's sections to the copies: a set `<set>_<pattern>` with what the
/// section's set has of the source, on every copy, and a section `<section>_<pattern>` like it.
/// The names of the sections and of the sets made.
fn copy_sections(
    model: &mut Model,
    report: &PatternReport,
    sections: &[SourceSection],
    copied: &[CopiedMesh],
) -> Result<(Vec<String>, BTreeSet<String>)> {
    let (mut names, mut sets) = (Vec::new(), BTreeSet::new());
    // Each source set's copy: two sections of one set share it.
    let mut made: BTreeMap<&str, String> = BTreeMap::new();
    for on in sections {
        let shared = made.get(on.section.set.as_str()).cloned();
        let new = shared.is_none();
        let set_name = shared.unwrap_or_else(|| copy_name(&on.section.set, &report.name, |n| model.set(n).is_some()));
        if new {
            let mut set = Set::default();
            for (copy, mesh) in report.copies.iter().zip(copied) {
                for r in &on.geometry {
                    if let Some(body) = report.bodies.iter().position(|b| *b == r.body).and_then(|k| copy.bodies.get(k)) {
                        set.geometry.push(GeometryRef::new(body.as_str(), r.entity.clone())?);
                    }
                }
                let label = |e: &u32| mesh.elements.get(e).copied();
                set.elements.extend(on.elements.iter().filter_map(label));
                set.faces.extend(on.faces.iter().filter_map(|f| Some(ElementFace { element: label(&f.element)?, ..*f })));
                set.edges.extend(on.edges.iter().filter_map(|e| Some(ElementEdge { element: label(&e.element)?, ..*e })));
            }
            model.add_set(&set_name, set)?;
            sets.insert(set_name.clone());
            made.insert(&on.section.set, set_name.clone());
        }
        let name = copy_name(&on.name, &report.name, |n| model.section(n).is_some());
        model.add_section(&name, Section { set: set_name, ..on.section.clone() })?;
        names.push(name);
    }
    Ok((names, sets))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 10 × 4 × 2 mm block `B` (instance `Jaw:1`), and a second one 100 mm along x.
    fn jaws() -> (crate::tests::TempDir, Session) {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Jaw"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Jaw", "translate": [100, 0, 0]}}
        ]}"#;
        let (dir, path) = crate::tests::design_file(&fieldcraft_geometry::script_design(script).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    fn linear(name: &str, count: u32, spacing: f64) -> Value {
        json!({"name": name, "instance": "Jaw:1", "count": count, "pattern": {"type": "linear", "direction": [0, 2, 0], "spacing": spacing}})
    }

    fn circular(name: &str, count: u32, angle: f64) -> Value {
        json!({"name": name, "instance": "Jaw:1", "count": count, "pattern": {"type": "circular", "point": [-30, 0, 0], "axis": [0, 0, 3], "angle": angle}})
    }

    /// Each body's name, volume (mm³) and centroid (mm).
    fn bodies(s: &mut Session) -> Vec<(String, f64, [f64; 3])> {
        let list = s.execute("geometry.bodies", &json!({})).unwrap();
        let read = |b: &Value| {
            let c = [0, 1, 2].map(|k: usize| b["centroid"][k].as_f64().unwrap());
            (b["name"].as_str().unwrap().to_string(), b["volume"].as_f64().unwrap(), c)
        };
        list.as_array().unwrap().iter().map(read).collect()
    }

    fn close(a: [f64; 3], b: [f64; 3], within: f64) -> bool {
        (0..3).all(|k| (a[k] - b[k]).abs() <= within)
    }

    /// A row along y (its direction of any length): each copy at its multiple of the spacing, with
    /// the original's volume; one undo takes the pattern back.
    #[test]
    fn a_row_places_its_copies_at_multiples_of_the_spacing() {
        let (_dir, mut s) = jaws();
        let before = bodies(&mut s);
        let r = s.execute("assembly.instance.pattern", &linear("Row", 4, 7.5)).unwrap();
        assert_eq!(r["bodies"], json!(["B (Row:2)", "B (Row:3)", "B (Row:4)"]), "{r}");
        assert_eq!((&r["elements"], &r["sections"]), (&json!(0), &json!([])));
        let after = bodies(&mut s);
        assert_eq!(after[..2], before[..]);
        let (_, volume, at) = before[0].clone();
        for (k, (_, v, c)) in after[2..].iter().enumerate() {
            assert!((v - volume).abs() < 1e-9 * volume);
            assert!(close(*c, [at[0], at[1] + 7.5 * (k + 1) as f64, at[2]], 1e-8), "{c:?}");
        }
        let copy = s.model.instance_of_body("B (Row:3)").unwrap().clone();
        assert_eq!((copy.name.as_str(), copy.component.as_str()), ("Jaw:1 (Row:3)", "Jaw"));
        assert_eq!(s.execute("assembly.instance", &json!({})).unwrap()["count"], json!(5));

        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(bodies(&mut s), before);
        assert!(s.model.instance_patterns().is_empty() && s.model.instances().len() == 2);
    }

    /// A full circle has `count` gaps and its centre of mass on the axis; part of one has
    /// `count - 1`, from the original to the last copy.
    #[test]
    fn a_ring_closes_and_an_arc_ends_at_its_angle() {
        let (_dir, mut s) = jaws();
        let start = bodies(&mut s)[0].2;
        s.execute("assembly.instance.pattern", &circular("Ring", 6, 360.0)).unwrap();
        let ring: Vec<[f64; 3]> = bodies(&mut s).iter().filter(|b| b.0 != "B (Jaw:2)").map(|b| b.2).collect();
        assert_eq!(ring.len(), 6);
        let mean = [0, 1, 2].map(|k: usize| ring.iter().map(|c| c[k]).sum::<f64>() / 6.0);
        assert!(close(mean, [-30.0, 0.0, start[2]], 1e-8), "{mean:?}");
        s.execute("edit.undo", &json!({})).unwrap();

        // A quarter turn about the axis takes (x, y) from it to (-y, x).
        s.execute("assembly.instance.pattern", &circular("Arc", 4, 90.0)).unwrap();
        let last = bodies(&mut s).into_iter().find(|b| b.0 == "B (Arc:4)").unwrap().2;
        assert!(close(last, [-30.0 - start[1], start[0] + 30.0, start[2]], 1e-8), "{last:?}");
    }

    /// A meshed, sectioned part turned into a ring: every copy has its elements, valid and of the
    /// same volume, on its own bodies, with its section; the copies survive save and reopen.
    #[test]
    fn a_meshed_part_is_copied_with_its_mesh_and_sections() {
        let (dir, mut s) = jaws();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.set.create", &json!({"name": "Part", "geometry": [{"body": "B"}]})).unwrap();
        s.execute("model.section.create", &json!({"name": "Sec", "set": "Part", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        s.execute("mesh.tet.generate", &json!({"size": 4.0, "bodies": ["B"]})).unwrap();
        let (nodes, elements) = (s.model.nodes().len(), s.model.elements().len());
        let params = circular("Ring", 5, 360.0);
        let mut twin = s.clone();
        let r = s.execute("assembly.instance.pattern", &params).unwrap();
        assert_eq!((&r["nodes"], &r["elements"]), (&json!(4 * nodes), &json!(4 * elements)), "{r}");
        assert_eq!((&r["sections"], &r["sets"]), (&json!(["Sec_Ring"]), &json!(["Part_Ring"])));
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(q["valid"], json!(5 * elements), "{}", q["summary"]);
        let volume = q["volume"].as_f64().unwrap();
        assert!((volume - 5.0 * 80.0).abs() < 1e-6 * volume, "{volume}");
        assert_eq!(s.model.body_elements("B (Ring:3)").len(), elements);
        assert_eq!(s.model.resolve_set("Part_Ring").unwrap().elements.len(), 4 * elements);
        assert_eq!(s.model.section("Sec_Ring").unwrap().material, "Steel");
        // A face named on a copy is on its mesh, as far from the axis as the original's.
        let face = |b: &str| GeometryRef {
            body: b.into(),
            entity: s.model.classification().entities().iter().find(|r| r.body == "B" && r.entity.kind() == "face").unwrap().entity.clone(),
        };
        let faces = |b: &str| s.model.resolve_members(&Set::of_geometry(vec![face(b)])).faces.len();
        assert!(faces("B") > 0);
        assert_eq!(faces("B"), faces("B (Ring:4)"));

        // The same input gives the same model.
        twin.execute("assembly.instance.pattern", &params).unwrap();
        assert_eq!(twin.model, s.model);

        let path = dir.path().join("ring.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut back = Session::default();
        back.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(back.model.elements(), s.model.elements());
        assert_eq!(back.model.sets(), s.model.sets());
        assert_eq!(back.model.instance_patterns(), s.model.instance_patterns());
        let (saved, opened) = (bodies(&mut s), bodies(&mut back));
        assert_eq!(saved.len(), opened.len());
        assert!(saved.iter().zip(&opened).all(|(a, b)| a.0 == b.0 && close(a.2, b.2, 1e-8)), "{opened:?}");

        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!((s.model.nodes().len(), s.model.elements().len(), s.model.sections().len()), (nodes, elements, 1));
    }

    /// A partition of the original cuts its copies too.
    #[test]
    fn a_later_partition_reaches_the_copies() {
        let (_dir, mut s) = jaws();
        s.execute("assembly.instance.pattern", &linear("Row", 3, 20.0)).unwrap();
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 3}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "Cut", "datum": "Mid", "bodies": ["B"]})).unwrap();
        let names: Vec<String> = bodies(&mut s).into_iter().map(|b| b.0).collect();
        for cell in ["B/a", "B/b", "B (Row:2)/a", "B (Row:2)/b", "B (Row:3)/a", "B (Row:3)/b"] {
            assert!(names.iter().any(|n| n == cell), "{cell}: {names:?}");
        }
    }

    /// What cannot be a pattern is refused, and leaves the model and the design as they were.
    #[test]
    fn refusals_leave_the_session_unchanged() {
        let (_dir, mut s) = jaws();
        s.execute("assembly.instance.pattern", &linear("Row", 3, 20.0)).unwrap();
        let (model, before) = (s.model.clone(), bodies(&mut s));
        let with = |key: &str, v: Value| {
            let mut p = linear("P", 3, 9.0);
            p[key] = v;
            p
        };
        let shaped = |v: Value| with("pattern", v);
        let spin = |angle: Value| shaped(json!({"type": "circular", "point": [-30, 0, 0], "angle": angle}));
        let middle = before[0].2;
        let bad = [
            json!({}),
            with("name", json!("Row")),
            with("name", json!("a b")),
            with("instance", json!("Nope")),
            with("instance", json!(3)),
            with("count", json!(1)),
            with("count", json!(1001)),
            with("count", json!(2.5)),
            with("count", json!(-3)),
            shaped(json!("linear")),
            shaped(json!({})),
            shaped(json!({"type": "spiral"})),
            shaped(json!({"type": "linear"})),
            shaped(json!({"type": "linear", "spacing": 0})),
            shaped(json!({"type": "linear", "spacing": "x"})),
            shaped(json!({"type": "linear", "spacing": 1e300})),
            shaped(json!({"type": "linear", "spacing": 5, "direction": [0, 0, 0]})),
            shaped(json!({"type": "linear", "spacing": 5, "direction": [1, 0]})),
            shaped(json!({"type": "circular", "axis": [0, 0, 0]})),
            shaped(json!({"type": "circular", "point": [1e300, 0, 0]})),
            spin(json!(0)),
            spin(json!(361)),
            spin(json!("x")),
            // On the second jaw, on the row made before, and on the original (its own centroid).
            shaped(json!({"type": "linear", "direction": [1, 0, 0], "spacing": 100})),
            shaped(json!({"type": "linear", "direction": [0, 1, 0], "spacing": 20})),
            shaped(json!({"type": "circular", "point": middle, "axis": [0, 0, 1]})),
        ];
        for p in bad {
            assert!(s.execute("assembly.instance.pattern", &p).is_err(), "{p}");
            assert_eq!(s.model, model, "{p}");
        }
        assert_eq!(bodies(&mut s), before);
    }

    /// A 2D section stays in the XY plane: its copies are moved in it, and neither out of it nor turned.
    #[test]
    fn a_two_dimensional_part_is_copied_in_its_plane() {
        let (_dir, mut s) = jaws();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.set.create", &json!({"name": "Part", "geometry": [{"body": "B"}]})).unwrap();
        let kind = json!({"type": "plane_stress", "thickness": 1});
        s.execute("model.section.create", &json!({"name": "Sec", "set": "Part", "material": "Steel", "kind": kind})).unwrap();
        let mut up = linear("Up", 2, 20.0);
        up["pattern"]["direction"] = json!([0, 1, 1]);
        for bad in [up, circular("Ring", 4, 360.0)] {
            let e = s.execute("assembly.instance.pattern", &bad).unwrap_err().to_string();
            assert!(e.contains("Sec") && e.contains("XY plane"), "{e}");
            assert!(s.model.instance_patterns().is_empty());
        }
        s.execute("assembly.instance.pattern", &linear("Row", 2, 20.0)).unwrap();
    }

    /// Copies of a generalized plane strain part would share its bounding planes' reference point.
    #[test]
    fn a_part_on_a_reference_point_is_refused() {
        let (_dir, mut s) = jaws();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.set.create", &json!({"name": "Part", "geometry": [{"body": "B"}]})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "RP", "xyz": [0, 0, 0]})).unwrap();
        let section = json!({"name": "Sec", "set": "Part", "material": "Steel", "kind": {"type": "generalized_plane_strain", "thickness": 1}, "reference_point": "RP"});
        s.execute("model.section.create", &section).unwrap();
        let e = s.execute("assembly.instance.pattern", &linear("Row", 2, 20.0)).unwrap_err().to_string();
        assert!(e.contains("Sec") && e.contains("reference point `RP`"), "{e}");
        assert!(s.model.instance_patterns().is_empty());
    }

    /// Only the elements of a revolved section must stay at X ≥ 0: a node of the part that no element uses may not.
    #[test]
    fn a_revolved_section_s_copies_stay_off_the_negative_radius() {
        let (_dir, mut s) = jaws();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        // An element from x = 30 to 40 mm, and a node at x = 5 mm on a vertex.
        for (n, xy) in [[0.03, 0.0], [0.04, 0.0], [0.04, 0.01], [0.03, 0.01], [0.005, 0.0]].into_iter().enumerate() {
            s.model.set_node(n as u32 + 1, [xy[0], xy[1], 0.0]).unwrap();
        }
        s.model.set_element(1, fieldcraft_model::ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        let face = s.model.geometry_tag(&GeometryRef::new("B", fieldcraft_model::geometry::Entity::Face("f".into())).unwrap()).unwrap();
        s.model.tag_element(1, face).unwrap();
        let vertex = s.model.geometry_tag(&GeometryRef::new("B", fieldcraft_model::geometry::Entity::Vertex("v".into())).unwrap()).unwrap();
        s.model.tag_node(5, vertex).unwrap();
        s.execute("model.set.create", &json!({"name": "Disc", "elements": [1]})).unwrap();
        s.execute("model.section.create", &json!({"name": "Sec", "set": "Disc", "material": "Steel", "kind": {"type": "axisymmetric"}})).unwrap();
        let along = |name: &str, spacing: f64| {
            let mut p = linear(name, 2, spacing);
            p["pattern"]["direction"] = json!([-1, 0, 0]);
            p
        };
        let e = s.execute("assembly.instance.pattern", &along("Far", 35.0)).unwrap_err().to_string();
        assert!(e.contains("Sec") && e.contains("negative X"), "{e}");
        s.execute("assembly.instance.pattern", &along("Near", 20.0)).unwrap();
        assert_eq!((s.model.elements().len(), s.model.nodes().len()), (2, 10));
    }

    /// A face split of the original changes its copies' faces, a copy of a copy's included: their meshes go with
    /// its own, when it is made and when it is deleted; another body keeps its mesh.
    #[test]
    fn a_split_of_the_original_clears_its_copies_meshes() {
        let (_dir, mut s) = jaws();
        s.execute("mesh.tet.generate", &json!({"size": 4.0, "bodies": ["B"]})).unwrap();
        s.execute("assembly.instance.pattern", &linear("Row", 2, 20.0)).unwrap();
        let mut again = linear("Up", 2, 30.0);
        again["instance"] = json!(s.design.as_deref().unwrap().patterns()[0].copies[0].instance);
        again["pattern"]["direction"] = json!([0, 0, 1]);
        s.execute("assembly.instance.pattern", &again).unwrap();
        let mine = ["B", "B (Row:2)", "B (Row:2) (Up:2)"];
        let meshed = |s: &Session| mine.map(|b| !s.model.body_elements(b).is_empty());
        assert_eq!(meshed(&s), [true; 3]);
        let block = s.design.as_deref().unwrap().body("B").unwrap();
        let top = block
            .face_surfaces()
            .unwrap()
            .iter()
            .position(|f| matches!(f, Some(fieldcraft_geometry::FaceSurface::Plane { normal, .. }) if normal[2] > 0.9));
        let top = block.faces()[top.unwrap()].name.clone();
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 3}})).unwrap();
        s.execute("geometry.face.split", &json!({"name": "Half", "face": {"body": "B", "face": top}, "datum": "Mid"})).unwrap();
        assert_eq!(meshed(&s), [false; 3]);
        for b in mine {
            s.execute("mesh.tet.generate", &json!({"size": 4.0, "bodies": [b]})).unwrap();
        }
        assert_eq!(meshed(&s), [true; 3]);
        s.execute("geometry.face.split.delete", &json!({"name": "Half"})).unwrap();
        assert_eq!(meshed(&s), [false; 3]);
    }

    /// A copy's name steps aside for one there is already, and stays within the name limit.
    #[test]
    fn copy_names_avoid_those_there_are() {
        assert_eq!(copy_name("Part", "Row", |_| false), "Part_Row");
        assert_eq!(copy_name("Part", "Row", |n| ["Part_Row", "Part_Row-1"].contains(&n)), "Part_Row-2");
        let long = "x".repeat(MAX_NAME_LEN);
        assert_eq!(copy_name(&long, "Row", |_| false).len(), MAX_NAME_LEN);
    }

    /// A material along the global axes may be moved but not turned.
    #[test]
    fn an_orthotropic_part_is_moved_but_not_turned() {
        let (_dir, mut s) = jaws();
        let elastic =
            json!({"type": "engineering_constants", "young": [100000, 10000, 10000], "poisson": [0.3, 0.3, 0.3], "shear": [5000, 5000, 5000]});
        s.execute("model.material.create", &json!({"name": "Ply", "elastic": elastic})).unwrap();
        s.execute("model.set.create", &json!({"name": "Part", "geometry": [{"body": "B"}]})).unwrap();
        s.execute("model.section.create", &json!({"name": "Sec", "set": "Part", "material": "Ply", "kind": {"type": "solid"}})).unwrap();
        let e = s.execute("assembly.instance.pattern", &circular("Ring", 4, 360.0)).unwrap_err().to_string();
        assert!(e.contains("Ply") && e.contains("orthotropic"), "{e}");
        assert!(s.model.instance_patterns().is_empty());
        s.execute("assembly.instance.pattern", &linear("Row", 2, 20.0)).unwrap();
        assert_eq!(s.model.set("Part_Row").unwrap().geometry, [GeometryRef::body("B (Row:2)").unwrap()]);
    }
}
