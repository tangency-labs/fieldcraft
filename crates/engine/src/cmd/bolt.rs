//! `interaction.bolt`: a bolt between two bearing faces, as one command over the definitions that
//! already exist. The shank is one Timoshenko beam (`beam2`) of the bolt's diameter and material.
//! Each end follows a reference point through a kinematic coupling, and each reference point is
//! spread over the face its head or nut bears on by a distributing coupling, so the clamped parts
//! stay free to deform. This is the "coupled bolt" of J. Kim, J.-C. Yoon, B.-S. Kang, *Finite
//! element analysis and modeling of structure with bolted joints*, Applied Mathematical Modelling
//! 31(5):895–911, 2007, without its pretension (#882).
//!
//! The bearing faces are two sets (`head`, `nut`), or are found from the hole (`holes`): the free
//! element faces in the planes the hole ends in, within the head's and the nut's radius of its
//! axis. What acts between the clamped parts (a tie, contact) is defined by its own command.

use fieldcraft_geometry::FaceSurface;
use fieldcraft_model::units::{geometry_length, geometry_point};
use fieldcraft_model::{
    BeamProfile, Coupling, CouplingKind, Dofs, ElementFace, ElementKind, Formulation, GeometryRef, MAX_NAME_LEN, Model, ReferencePoint, Section,
    SectionKind, Set,
};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Holes are coaxial when the sine of the angle between their axes, and the distance between the
/// axes over the hole's radius, are below this.
const COAXIAL: f64 = 1e-3; // unit-factors: relative to the hole's radius
/// An element face lies in the plane a hole ends in within this fraction of the hole's length.
const IN_PLANE: f64 = 1e-6; // unit-factors: relative to the hole's length

pub const CREATE: CommandSpec = CommandSpec {
    id: "interaction.bolt",
    label: "Bolt",
    params: r#"{"name": "B1", "material": "Steel", "diameter": 10 (the shank's), "holes"?: "bore" (a geometry set of the cylindrical faces of the coaxial holes the bolt passes through; needs `head_diameter`), "head_diameter"?: 18 (the bearing diameter under the head), "nut_diameter"?: 18 (default the head's), "flip"?: false (the head is at the hole's end furthest along its axis' largest component; true puts it at the other), "head"?: "top", "nut"?: "bottom" (sets of the element faces the head and the nut bear on, instead of `holes`: for chamfered, counterbored or tapped holes, and so that the couplings follow a remesh when they are sets by geometry; the shank stays where it was made, and the model check says when the faces have moved off its ends)} — makes one beam element of the shank with the section `name`, the reference points `name`-head and `name`-nut spread over the bearing faces by distributing couplings, and the couplings of the beam's ends to them; reports their names, the beam's element label and the bearing areas. The bolt's axial and shear force and bending moment are the beam's end forces (solve.probe with that element). No pretension; the clamped faces need their own tie or contact"#,
    form: Some(super::forms::BOLT),
    kind: CommandKind::Model,
    requires: &[Requirement::Material, Requirement::Set, Requirement::Mesh],
    run: create,
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "interaction.bolt.delete",
    label: "Delete Bolt",
    params: r#"{"name": "B1"} — removes a bolt made by interaction.bolt: its beam, nodes, section, couplings, reference points and the sets it made"#,
    form: Some(super::forms::BOLT_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Section],
    run: delete,
};

pub(super) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(super) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub(super) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// `a + t b`.
pub(super) fn along(a: [f64; 3], t: f64, b: [f64; 3]) -> [f64; 3] {
    [a[0] + t * b[0], a[1] + t * b[1], a[2] + t * b[2]]
}

/// The area centroid and area vector (outward) of an element face, by the triangles of its corners.
pub(super) struct Facet {
    pub centroid: [f64; 3],
    pub vector: [f64; 3],
}

/// The corner positions of an element face.
pub(super) fn corners(model: &Model, face: ElementFace) -> Option<Vec<[f64; 3]>> {
    let nodes = model.face_nodes(face)?;
    let count = if nodes.len() == 3 || nodes.len() == 6 { 3 } else { 4 };
    nodes.iter().take(count).map(|&n| model.node(n).map(|n| n.xyz)).collect()
}

pub(super) fn facet(corners: &[[f64; 3]]) -> Option<Facet> {
    let (&o, rest) = corners.split_first()?;
    let (mut area, mut moment, mut vector) = (0.0, [0.0; 3], [0.0; 3]);
    for (&a, &b) in rest.iter().zip(rest.iter().skip(1)) {
        let (p, q) = (sub(a, o), sub(b, o));
        let half = cross(p, q).map(|c| c / 2.0);
        let da = norm(half);
        area += da;
        for k in 0..3 {
            moment[k] += da * (p[k] + q[k]) / 3.0;
            vector[k] += half[k];
        }
    }
    (area > 0.0 && area.is_finite()).then(|| Facet { centroid: along(o, 1.0 / area, moment), vector })
}

/// Where the head or the nut bears: the set, its centre and its area.
struct Bearing {
    set: String,
    centre: [f64; 3],
    area: f64,
}

/// The area and centroid of element faces, curved ones included, as a distributing coupling
/// integrates them.
fn spread(model: &Model, faces: &[ElementFace]) -> Result<(f64, [f64; 3])> {
    let weights = model.surface_weights(faces)?;
    let area: f64 = weights.values().sum();
    // From the first node, so a part far from the origin loses no digits.
    let first = weights.keys().next().and_then(|n| model.node(*n)).map_or([0.0; 3], |n| n.xyz);
    let mut moment = [0.0; 3];
    for (n, w) in &weights {
        if let Some(node) = model.node(*n) {
            moment = along(moment, *w, sub(node.xyz, first));
        }
    }
    if !(area > 0.0 && area.is_finite()) {
        return Err(EngineError::Params("the bearing faces have no area".into()));
    }
    Ok((area, along(first, 1.0 / area, moment)))
}

/// The bearing of a set the user gives: its element faces' area and centroid.
fn bearing_of_set(model: &Model, key: &str, set: String) -> Result<Bearing> {
    if model.set(&set).is_none() {
        return Err(EngineError::invalid(key, format!("names no set (`{set}`)")));
    }
    let faces = model.resolve_set(&set)?.faces;
    if faces.is_empty() {
        return Err(EngineError::invalid(key, format!("must be a set of element faces: `{set}` has none")));
    }
    let (area, centre) = spread(model, &faces)?;
    Ok(Bearing { set, centre, area })
}

/// The hole a bolt passes through, in SI: its axis (a point and a unit direction), its smallest
/// and largest radius, and where it starts and ends along the axis.
struct Hole {
    origin: [f64; 3],
    axis: [f64; 3],
    smallest: f64,
    largest: f64,
    ends: [f64; 2],
}

/// The hole made by the cylindrical faces of the geometry set `set`.
fn hole(s: &Session, set: &str) -> Result<Hole> {
    let bad = |m: String| EngineError::invalid("holes", m);
    let definition = s.model.set(set).ok_or_else(|| bad(format!("names no set (`{set}`)")))?;
    let design = s.design.as_deref().ok_or_else(|| bad("needs an open design to find the hole's axis; give `head` and `nut` instead".into()))?;
    if definition.geometry.is_empty() {
        return Err(bad(format!("must be a set of the holes' faces by geometry: `{set}` names none; give `head` and `nut` instead")));
    }
    let mut found: Option<Hole> = None;
    for body in &design.bodies {
        if !definition.geometry.iter().any(|g| g.body == body.name) {
            continue;
        }
        for (face, surface) in body.faces().iter().zip(body.face_surfaces()?) {
            let tag = GeometryRef::face(body.name.as_str(), face.name.as_str())?;
            if !definition.geometry.iter().any(|g| g.selects(&tag)) {
                continue;
            }
            let Some(FaceSurface::Cylinder { origin, axis, radius }) = surface else {
                return Err(bad(format!("holds face `{}` of `{}`, which is not cylindrical", face.name, body.name)));
            };
            let (origin, radius, length) = (geometry_point(origin), geometry_length(radius), norm(axis));
            if !(length > 0.0 && length.is_finite() && radius > 0.0 && radius.is_finite()) {
                return Err(bad(format!("holds face `{}` of `{}`, whose cylinder has no axis or radius", face.name, body.name)));
            }
            let axis = axis.map(|c| c / length);
            match &mut found {
                None => found = Some(Hole { origin, axis, smallest: radius, largest: radius, ends: [f64::INFINITY, f64::NEG_INFINITY] }),
                Some(h) => {
                    if norm(cross(h.axis, axis)) > COAXIAL || norm(cross(h.axis, sub(origin, h.origin))) > COAXIAL * h.smallest {
                        return Err(bad(format!(
                            "holds faces of holes that are not coaxial: `{}` of `{}` is off the others' axis",
                            face.name, body.name
                        )));
                    }
                    h.smallest = h.smallest.min(radius);
                    h.largest = h.largest.max(radius);
                }
            }
        }
    }
    let mut hole = found.ok_or_else(|| bad(format!("must hold the holes' cylindrical faces: `{set}` has no face of the open design")))?;
    // Along the axis' largest component, so the head's end does not depend on how the kernel
    // directed the cylinder.
    let largest = hole.axis.iter().copied().fold(0.0f64, |m, c| if c.abs() > m.abs() { c } else { m });
    if largest < 0.0 {
        hole.axis = hole.axis.map(|c| -c);
    }
    for label in s.model.resolve_set(set)?.nodes {
        if let Some(node) = s.model.node(label) {
            let t = dot(sub(node.xyz, hole.origin), hole.axis);
            hole.ends = [hole.ends[0].min(t), hole.ends[1].max(t)];
        }
    }
    if !(hole.ends[1] > hole.ends[0]) {
        return Err(bad(format!("must be meshed: `{set}` has no nodes along its axis")));
    }
    Ok(hole)
}

/// The free solid faces in the plane at `end` along the hole, facing away from it, whose centroid
/// is within `radius` of the axis.
fn annulus(model: &Model, free: &[ElementFace], hole: &Hole, end: f64, radius: f64) -> Vec<ElementFace> {
    let outward = if end > (hole.ends[0] + hole.ends[1]) / 2.0 { hole.axis } else { hole.axis.map(|c| -c) };
    let tolerance = IN_PLANE * (hole.ends[1] - hole.ends[0]);
    let mut faces = Vec::new();
    for &face in free {
        let Some(xyz) = corners(model, face) else { continue };
        if !xyz.iter().all(|&x| (dot(sub(x, hole.origin), hole.axis) - end).abs() <= tolerance) {
            continue;
        }
        let Some(f) = facet(&xyz) else { continue };
        if dot(f.vector, outward) > 0.0 && norm(cross(sub(f.centroid, hole.origin), hole.axis)) <= radius {
            faces.push(face);
        }
    }
    faces
}

/// The names of what a bolt makes, all from its own.
struct Names {
    points: [String; 2],
    faces: [String; 2],
    nodes: [String; 2],
}

impl Names {
    fn of(bolt: &str) -> Names {
        let both = |tail: &str| ["head", "nut"].map(|end| format!("{bolt}-{end}{tail}"));
        Names { points: both(""), faces: both("-face"), nodes: both("-node") }
    }
}

/// Refuse a connection's name when `longest`, the longest name made from it, is longer than names may be.
pub(super) fn short_enough(name: &str, longest: usize) -> Result<()> {
    match longest.saturating_sub(MAX_NAME_LEN) {
        0 => Ok(()),
        _ => {
            let most = (MAX_NAME_LEN + name.len()).saturating_sub(longest);
            Err(EngineError::invalid("name", format!("must be at most {most} characters: the names of its parts are made from it")))
        }
    }
}

/// The two bearings (head, nut) from the hole through set `holes`, making their sets, and the area
/// of the full rings under the head and the nut.
fn bearings_of_holes(s: &mut Session, p: &Value, holes: &str, diameter: f64, names: &Names) -> Result<([Bearing; 2], [f64; 2])> {
    let head: f64 = super::opt(p, "head_diameter")?.ok_or_else(|| EngineError::invalid("head_diameter", "is needed with `holes`"))?;
    let nut: f64 = super::opt(p, "nut_diameter")?.unwrap_or(head);
    let flip: bool = super::opt(p, "flip")?.unwrap_or(false);
    let hole = hole(s, holes)?;
    if diameter > 2.0 * hole.smallest {
        return Err(EngineError::invalid("diameter", format!("is larger than the hole of `{holes}`")));
    }
    for (key, d) in [("head_diameter", head), ("nut_diameter", nut)] {
        if d.is_nan() || d <= 2.0 * hole.largest {
            return Err(EngineError::invalid(key, format!("must be larger than the hole of `{holes}`: the bolt would pull through")));
        }
        if !(d * d).is_finite() {
            return Err(EngineError::invalid(key, "is too large"));
        }
    }
    let ends = if flip { hole.ends } else { [hole.ends[1], hole.ends[0]] };
    let free = s.model.exterior_faces();
    let mut bearing = |i: usize, end: f64, d: f64| -> Result<Bearing> {
        let faces = annulus(&s.model, &free, &hole, end, d / 2.0);
        let (set, part) = (names.faces.get(i).cloned().unwrap_or_default(), if i == 0 { "head" } else { "nut" });
        if faces.is_empty() {
            return Err(EngineError::invalid(
                "holes",
                format!(
                    "ends where no free element face of a solid lies flat under the {part} (a chamfered, counterbored or tapped hole, or a mesh coarser than the {part}): give `head` and `nut`, the sets of the faces they bear on"
                ),
            ));
        }
        let (area, _) = spread(&s.model, &faces)?;
        s.model.add_set(&set, Set { faces, ..Set::default() })?;
        Ok(Bearing { set, centre: along(hole.origin, end, hole.axis), area })
    };
    let made = [bearing(0, ends[0], head)?, bearing(1, ends[1], nut)?];
    let ring = |d: f64| std::f64::consts::PI * (d * d / 4.0 - hole.largest * hole.largest);
    Ok((made, [ring(head), ring(nut)]))
}

/// The round profile of a shank or a nugget, whose section constants (up to the fourth power of
/// its diameter) must be numbers.
pub(super) fn round(diameter: f64) -> Result<BeamProfile> {
    let fourth = diameter * diameter * diameter * diameter;
    if diameter > 0.0 && fourth > 0.0 && fourth.is_finite() {
        Ok(BeamProfile::Circle { radius: diameter / 2.0 })
    } else {
        Err(EngineError::invalid("diameter", "must be above zero, and small enough for a beam's section"))
    }
}

/// One end of a fastener's beam: the names of the reference point its node follows (and of the
/// coupling that spreads the point over a face), of the set of that node (and of the coupling that
/// holds it to the point), and of the set of the face.
pub(super) struct End<'a> {
    pub point: &'a str,
    pub held: &'a str,
    pub face: &'a str,
}

/// Fasten the beam's end node `label` to the element faces of `end.face`, about the node.
pub(super) fn fasten(model: &mut Model, end: &End, label: u32) -> Result<()> {
    let xyz = model.node(label).ok_or_else(|| EngineError::Params(format!("node {label} is not in the mesh")))?.xyz;
    model.add_reference_point(end.point, ReferencePoint { xyz, label: 0 })?;
    model.add_set(end.held, Set { nodes: vec![label], ..Set::default() })?;
    let coupling = |set: &str, kind| Coupling { reference_point: end.point.to_string(), set: set.to_string(), kind, dofs: Dofs::all() };
    model.add_coupling(end.point, coupling(end.face, CouplingKind::Distributing))?;
    model.add_coupling(end.held, coupling(end.held, CouplingKind::Kinematic))?;
    Ok(())
}

/// Whether `end`'s point, set and couplings are those [`fasten`] makes.
pub(super) fn is_fastened(model: &Model, end: &End, node: u32) -> bool {
    let on = |coupling: &str, set: &str| model.coupling(coupling).is_some_and(|c| c.reference_point == end.point && c.set == set);
    on(end.point, end.face)
        && on(end.held, end.held)
        && model.reference_point(end.point).is_some()
        && model.set(end.held).is_some_and(|h| h.nodes == [node])
}

/// Undo [`fasten`]. The face's set stays; the node can go once its element has.
pub(super) fn unfasten(model: &mut Model, end: &End) -> Result<()> {
    model.remove_coupling(end.point)?;
    model.remove_coupling(end.held)?;
    model.remove_set(end.held)?;
    model.remove_reference_point(end.point)?;
    Ok(())
}

/// A label after the highest in use.
pub(super) fn next(last: Option<&u32>) -> Result<u32> {
    last.map_or(Some(1), |l| l.checked_add(1)).ok_or_else(|| EngineError::Params("no label is left for the bolt's beam".into()))
}

/// A node label after `last` that no reference point has.
pub(super) fn next_node(model: &Model, last: Option<&u32>) -> Result<u32> {
    let taken: std::collections::BTreeSet<u32> = model.reference_points().values().map(|p| p.label).collect();
    let mut label = next(last)?;
    while taken.contains(&label) {
        label = next(Some(&label))?;
    }
    Ok(label)
}

fn create(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let material: String = super::req(p, "material")?;
    let diameter: f64 = super::req(p, "diameter")?;
    let profile = round(diameter)?;
    let names = Names::of(&name);
    short_enough(&name, names.faces.iter().chain(&names.nodes).map(String::len).max().unwrap_or(0))?;
    let sets: [Option<String>; 3] = [super::opt(p, "holes")?, super::opt(p, "head")?, super::opt(p, "nut")?];
    let (bearings, rings) = match sets {
        [Some(holes), None, None] => {
            let (b, r) = bearings_of_holes(s, p, &holes, diameter, &names)?;
            (b, Some(r))
        }
        [None, Some(head), Some(nut)] => {
            for key in ["head_diameter", "nut_diameter", "flip"] {
                // A form's checkbox ticked and cleared again leaves `false`: nothing to flip.
                if p.get(key).is_some_and(|v| *v != json!(false)) {
                    return Err(EngineError::invalid(key, "goes with `holes`: `head` and `nut` are the bearing faces themselves"));
                }
            }
            for (key, set) in [("head", &head), ("nut", &nut)] {
                if names.faces.contains(set) {
                    return Err(EngineError::invalid(
                        key,
                        format!("is named as a bearing set that bolt `{name}` would make and delete itself: rename the set or the bolt"),
                    ));
                }
            }
            ([bearing_of_set(&s.model, "head", head)?, bearing_of_set(&s.model, "nut", nut)?], None)
        }
        [Some(_), ..] => return Err(EngineError::invalid("holes", "give `holes`, or `head` and `nut`, not both")),
        [None, ..] => return Err(EngineError::invalid("holes", "is needed, or both `head` and `nut`")),
    };
    let line = sub(bearings[1].centre, bearings[0].centre);
    let grip = norm(line);
    if !(grip > 0.0 && grip.is_finite()) {
        return Err(EngineError::invalid("nut", "bears at the same point as `head`: the bolt has no length"));
    }

    // The shank: head end first, so its tension is positive and its local x runs to the nut.
    let node = next_node(&s.model, s.model.nodes().keys().next_back())?;
    let nodes = [node, next_node(&s.model, Some(&node))?];
    for (label, b) in nodes.iter().zip(&bearings) {
        s.model.set_node(*label, b.centre)?;
    }
    let element = next(s.model.elements().keys().next_back())?;
    s.model.set_element(element, ElementKind::Beam2, nodes.to_vec())?;
    s.model.add_set(&name, Set { elements: vec![element], ..Set::default() })?;
    // Any direction off the axis will do for a round section: the global axis furthest from it.
    let furthest = (0..3).fold(0, |m, k| if line[k].abs() < line[m].abs() { k } else { m });
    let mut orientation = [0.0; 3];
    orientation[furthest] = 1.0;
    let kind = SectionKind::Beam { profile, orientation };
    let section = Section { set: name.clone(), material, kind, formulation: Formulation::default(), reference_point: None };
    s.model.add_section(&name, section)?;

    let mut ends = Vec::new();
    for (i, b) in bearings.iter().enumerate() {
        let (Some(point), Some(held), Some(&label)) = (names.points.get(i), names.nodes.get(i), nodes.get(i)) else { continue };
        fasten(&mut s.model, &End { point, held, face: &b.set }, label)?;
        let mut end = json!({"reference_point": point, "set": b.set, "xyz": b.centre, "area": b.area, "node": label});
        if let Some(ring) = rings.as_ref().and_then(|r| r.get(i)) {
            end["ring_area"] = json!(ring);
        }
        ends.push(end);
    }
    let mut reply = json!({"name": name, "section": name, "element": element, "grip_length": grip});
    for (key, end) in ["head", "nut"].into_iter().zip(ends) {
        reply[key] = end;
    }
    Ok(reply)
}

/// Whether the section `name` is the round beam of the connection of that name, on its set.
pub(super) fn is_round_section_of(model: &Model, name: &str) -> bool {
    model.section(name).is_some_and(|s| s.set == name && matches!(s.kind, SectionKind::Beam { profile: BeamProfile::Circle { .. }, .. }))
}

/// Refuse to delete a beam that is in a set, or one of whose nodes is or a step watches: they would
/// keep labels that no longer exist.
pub(super) fn not_in_use(model: &Model, element: u32, nodes: &[u32]) -> Result<()> {
    let holds = |set: &Set| {
        let on =
            set.edges.iter().map(|e| e.element).chain(set.faces.iter().map(|f| f.element)).chain(set.elements.iter().copied()).any(|e| e == element);
        on || set.nodes.iter().any(|n| nodes.contains(n))
    };
    if let Some(step) = model.steps().iter().find(|s| s.procedure.limit_node().is_some_and(|n| nodes.contains(&n))) {
        let name = &step.name;
        return Err(EngineError::Params(format!(
            "a node of beam element {element} is that of step `{name}`'s displacement limit: change the step first"
        )));
    }
    match model.sets().iter().find(|(_, set)| holds(set)) {
        Some((other, _)) => {
            Err(EngineError::Params(format!("beam element {element} or a node of it is in set `{other}`: take it out of the set first")))
        }
        None => Ok(()),
    }
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let names = Names::of(&name);
    let missing = || EngineError::Params(format!("`{name}` names no bolt made by interaction.bolt"));
    let shank = s.model.set(&name).ok_or_else(missing)?.elements.clone();
    let own = is_round_section_of(&s.model, &name);
    let &[element] = shank.as_slice() else { return Err(missing()) };
    let nodes = s.model.element(element).filter(|e| e.kind == ElementKind::Beam2).map(|e| e.nodes.clone()).ok_or_else(missing)?;
    let mut faces = Vec::new();
    for point in &names.points {
        faces.push(s.model.coupling(point).ok_or_else(missing)?.set.clone());
    }
    let ends: Vec<End> = names.points.iter().zip(&names.nodes).zip(&faces).map(|((point, held), face)| End { point, held, face }).collect();
    if !own || !ends.iter().zip(&nodes).all(|(e, &n)| is_fastened(&s.model, e, n)) {
        return Err(missing());
    }
    // The bearing sets are the bolt's own when it was made from holes, which makes both.
    let made = ends.iter().zip(&names.faces).all(|(end, made)| end.face == made && s.model.set(made).is_some_and(|f| f.geometry.is_empty()));
    s.model.remove_section(&name)?;
    s.model.remove_set(&name)?;
    for end in &ends {
        unfasten(&mut s.model, end)?;
        if made {
            s.model.remove_set(end.face)?;
        }
    }
    not_in_use(&s.model, element, &nodes)?;
    s.model.remove_element(element)?;
    for n in nodes {
        s.model.remove_node(n)?;
    }
    Ok(json!({"removed": name}))
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::rename::Kind;

    use super::*;

    const YOUNG: f64 = 210_000.0;

    /// Two 1 mm steel cubes (hex8), `lower` at z = 0–1 and `upper` at z = 2–3 mm, in millimetres,
    /// newtons and megapascals: sets of the upper's top face `top`, the lower's bottom face
    /// `bottom` and its x = 0 face `wall`, fixed in the static step `Load`. Nothing joins them.
    fn blocks() -> Session {
        let mut script = vec![json!({"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}})];
        for (block, z0) in [0u32, 1].into_iter().zip([0.0, 2.0]) {
            for (i, [x, y, z]) in [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]].into_iter().enumerate() {
                let label = 1 + 8 * block + i as u32;
                script.push(json!({"command": "mesh.node.add", "params": {"label": label, "xyz": [f64::from(x), f64::from(y), z0 + f64::from(z)]}}));
            }
            let nodes: Vec<u32> = (1..=8).map(|i| i + 8 * block).collect();
            script.push(json!({"command": "mesh.element.add", "params": {"label": block + 1, "kind": "hex8", "nodes": nodes}}));
        }
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        // The faces by their nodes, whatever their numbers.
        let face_on = |s: &Session, nodes: [u32; 4]| {
            let found = s.model.exterior_faces().into_iter().find(|&f| {
                let mut n = s.model.face_nodes(f).unwrap();
                n.sort_unstable();
                n == nodes
            });
            let f = found.unwrap();
            json!([{"element": f.element, "face": f.face}])
        };
        let (top, bottom, wall) = (face_on(&s, [13, 14, 15, 16]), face_on(&s, [1, 2, 3, 4]), face_on(&s, [1, 4, 5, 8]));
        s.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "blocks", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "top", "faces": top}},
            {"command": "model.set.create", "params": {"name": "bottom", "faces": bottom}},
            {"command": "model.set.create", "params": {"name": "wall", "faces": wall}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "blocks", "set": "blocks", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Wall", "type": "fixed", "target": {"set": "wall"}}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}}},
        ]))
        .unwrap();
        s
    }

    fn bolt() -> Value {
        json!({"name": "B", "material": "Steel", "diameter": 0.5, "head": "top", "nut": "bottom"})
    }

    /// Solve with the traction `t` (MPa, over the 1 mm² top face); the beam's end forces and the
    /// displacements of the head's and the nut's points.
    fn solve(s: &mut Session, element: &Value, t: [f64; 3]) -> ([[f64; 6]; 2], [[f64; 3]; 2]) {
        s.execute("model.load.create", &json!({"name": "Pull", "type": "traction", "set": "top", "vector": t})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": ["Wall"], "loads": ["Pull"]})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let points = ["B-head", "B-nut"].map(|n| s.model.reference_point(n).unwrap().label);
        let r = s.execute("solve.probe", &json!({"step": "Load", "elements": [element], "nodes": points})).unwrap();
        let ends = serde_json::from_value(r["elements"][0]["ends"].clone()).unwrap();
        // By label: the probe need not keep the order asked.
        let u = points.map(|l| {
            let node = r["nodes"].as_array().unwrap().iter().find(|n| n["node"] == l).unwrap();
            [0, 1, 2].map(|k| node["displacement"][k].as_f64().unwrap())
        });
        (ends, u)
    }

    /// The bolt is the only thing between the blocks, so by equilibrium it carries the whole pull F
    /// as its axial force, and it lengthens by F L / (E A) between its points: F = 10 N,
    /// L = 3 mm, A = π 0.25² mm².
    #[test]
    fn a_bolt_carries_the_pull_between_two_parts() {
        let mut s = blocks();
        let r = s.execute("interaction.bolt", &bolt()).unwrap();
        assert!((r["grip_length"].as_f64().unwrap() - 3.0).abs() < 1e-12, "{r}");
        for (end, z) in [("head", 3.0), ("nut", 0.0)] {
            assert!((r[end]["area"].as_f64().unwrap() - 1.0).abs() < 1e-12, "{r}");
            let at: [f64; 3] = serde_json::from_value(r[end]["xyz"].clone()).unwrap();
            assert!(at.iter().zip([0.5, 0.5, z]).all(|(a, b)| (a - b).abs() < 1e-12), "{r}");
        }
        let (ends, u) = solve(&mut s, &r["element"], [0.0, 0.0, 10.0]);
        for end in ends {
            assert!((end[0] - 10.0).abs() < 1e-6 && end[1..].iter().all(|c| c.abs() < 1e-6), "{ends:?}");
        }
        let longer = 10.0 * 3.0 / (YOUNG * std::f64::consts::PI * 0.25 * 0.25);
        assert!((u[0][2] - u[1][2] - longer).abs() < 1e-6 * longer, "{u:?} against {longer}");
    }

    /// A shear F = 10 N along the head's face, through the head's centre: no axial force, the
    /// shear F all along the shank, and a bending moment from 0 under the head to F L = 30 N·mm
    /// at the nut.
    #[test]
    fn a_bolt_in_shear_bends_by_the_force_times_the_grip() {
        let mut s = blocks();
        let r = s.execute("interaction.bolt", &bolt()).unwrap();
        let (ends, _) = solve(&mut s, &r["element"], [10.0, 0.0, 0.0]);
        for (end, moment) in ends.iter().zip([0.0, 30.0]) {
            let shear = (end[1] * end[1] + end[2] * end[2]).sqrt();
            let bending = (end[4] * end[4] + end[5] * end[5]).sqrt();
            assert!(end[0].abs() < 1e-6 && end[3].abs() < 1e-6, "{ends:?}");
            assert!((shear - 10.0).abs() < 1e-6 && (bending - moment).abs() < 1e-5, "{ends:?}");
        }
    }

    /// Deleting a bolt leaves the model as it was before it.
    #[test]
    fn deleting_a_bolt_undoes_it() {
        let mut s = blocks();
        let before = s.model.clone();
        s.execute("interaction.bolt", &bolt()).unwrap();
        assert_ne!(s.model, before);
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        assert_eq!(s.model, before);
        for name in ["B", "blocks", "top"] {
            assert!(s.execute("interaction.bolt.delete", &json!({"name": name})).is_err(), "{name}");
            assert_eq!(s.model, before, "{name}");
        }
    }

    /// A bolt whose beam or nodes are in another set is not deleted from under it.
    #[test]
    fn a_bolt_in_use_is_not_deleted() {
        for part in ["elements", "nodes"] {
            let mut s = blocks();
            let r = s.execute("interaction.bolt", &bolt()).unwrap();
            let label = if part == "elements" { &r["element"] } else { &r["head"]["node"] };
            s.execute("model.set.create", &json!({"name": "mine", part: [label]})).unwrap();
            let before = s.model.clone();
            let err = s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap_err().to_string();
            assert!(err.contains("`mine`"), "{err}");
            assert_eq!(s.model, before);
            s.execute("model.set.delete", &json!({"name": "mine"})).unwrap();
            s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        }
    }

    /// A bolt one of whose nodes or points ends an arc-length step is not deleted from under it.
    #[test]
    fn a_bolt_a_step_watches_is_not_deleted() {
        for (end, point) in [("head", false), ("nut", false), ("head", true), ("nut", true)] {
            let mut s = blocks();
            let r = s.execute("interaction.bolt", &bolt()).unwrap();
            let node = if point { json!(s.model.reference_point(&format!("B-{end}")).unwrap().label) } else { r[end]["node"].clone() };
            let limit = json!({"node": node, "direction": 3, "displacement": 1});
            let procedure = json!({"type": "nonlinear_static", "arc_length": {"displacement_limit": limit}});
            s.execute("model.step.create", &json!({"name": "Snap", "procedure": procedure})).unwrap();
            let before = s.model.clone();
            let err = s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap_err().to_string();
            assert!(err.contains("`Snap`"), "{err}");
            assert_eq!(s.model, before);
            s.execute("model.step.delete", &json!({"name": "Snap"})).unwrap();
            s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        }
    }

    /// A set someone gives the name of a bearing set of the bolt is theirs: the bolt made neither.
    #[test]
    fn a_bearing_set_of_the_bolt_s_name_is_kept() {
        let mut s = blocks();
        s.execute("interaction.bolt", &bolt()).unwrap();
        s.model.rename(Kind::Set, "top", "B-head-face").unwrap();
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        assert!(s.model.set("B-head-face").is_some() && s.model.set("bottom").is_some());
    }

    /// A bolt whose set was edited to hold another beam is not deleted, nor that beam.
    #[test]
    fn a_bolt_that_holds_another_beam_is_not_deleted() {
        let mut s = blocks();
        s.execute("interaction.bolt", &bolt()).unwrap();
        let mut other = bolt();
        other["name"] = json!("C");
        let c = s.execute("interaction.bolt", &other).unwrap();
        s.model.replace_set("B", Set { elements: vec![c["element"].as_u64().unwrap() as u32], ..Set::default() }).unwrap();
        let before = s.model.clone();
        assert!(s.execute("interaction.bolt.delete", &json!({"name": "B"})).is_err());
        assert_eq!(s.model, before);
    }

    /// The beam's nodes take no reference point's label, nor the points a node's.
    #[test]
    fn a_bolt_takes_free_labels() {
        let mut s = blocks();
        s.model.add_reference_point("taken", ReferencePoint { xyz: [0.0; 3], label: 17 }).unwrap();
        s.model.set_node(fieldcraft_model::MAX_LABEL - 2, [9.0; 3]).unwrap();
        let r = s.execute("interaction.bolt", &bolt()).unwrap();
        let mut used: Vec<u32> = s.model.reference_points().values().map(|p| p.label).chain(s.model.nodes().keys().copied()).collect();
        let count = used.len();
        used.sort_unstable();
        used.dedup();
        assert_eq!(used.len(), count, "{r}");
        // The first node after 16 is not the reference point's.
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        s.model.remove_node(fieldcraft_model::MAX_LABEL - 2).unwrap();
        let r = s.execute("interaction.bolt", &bolt()).unwrap();
        assert_eq!((&r["head"]["node"], &r["nut"]["node"]), (&json!(18), &json!(19)), "{r}");
    }

    /// A curved second-order face bears with the area and centroid of its curve, not of its corners.
    #[test]
    fn a_curved_bearing_face_is_measured_on_its_curve() {
        let mut model = Model::default();
        // A quad8 in the plane z = 0, 2 wide and 1 high, its top side a parabola 0.5 up.
        let xyz = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0], [1.0, 0.0], [2.0, 0.5], [1.0, 1.5], [0.0, 0.5]];
        for (label, [x, y]) in (1..).zip(xyz) {
            model.set_node(label, [x, y, 0.0]).unwrap();
        }
        model.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
        let (area, centre) = spread(&model, &[ElementFace { element: 1, face: 1 }]).unwrap();
        // The rectangle and the parabola's segment ⅔ × 2 × ½.
        let segment = 2.0 / 3.0;
        assert!((area - 2.0 - segment).abs() < 1e-9, "{area}");
        assert!((centre[0] - 1.0).abs() < 1e-9 && centre[1] > 0.6, "{centre:?}");
    }

    /// A cleared `flip` checkbox (`false`) goes with bearing faces: there is nothing to flip.
    #[test]
    fn an_unticked_flip_goes_with_bearing_faces() {
        let mut s = blocks();
        let mut p = bolt();
        p["flip"] = json!(false);
        s.execute("interaction.bolt", &p).unwrap();
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        p["flip"] = json!(true);
        assert!(s.execute("interaction.bolt", &p).is_err());
    }

    /// The couplings follow the bearing faces, the shank does not: when the faces have moved off
    /// its end the model check names the bolt, and making it again clears that.
    #[test]
    fn a_shank_left_behind_by_its_bearing_faces_is_reported() {
        let mut s = blocks();
        s.execute("interaction.bolt", &bolt()).unwrap();
        let moved = |s: &Session| -> Vec<String> { s.model.check().into_iter().filter(|d| d.subject == "bolt `B`").map(|d| d.message).collect() };
        assert!(moved(&s).is_empty());
        // The upper block, now 0.1 mm thicker: its top face is at z = 3.1 mm.
        for n in 13..=16 {
            let mut xyz = s.model.node(n).unwrap().xyz;
            xyz[2] += 1e-4;
            s.model.set_node(n, xyz).unwrap();
        }
        let said = moved(&s);
        assert!(said.len() == 1 && said[0].contains("set `top`, which its head bears on"), "{said:?}");
        // Points that hold no shank are not a bolt's, whatever their names.
        let mut loose = s.model.clone();
        loose.remove_coupling("B-head-node").unwrap();
        assert!(loose.check().iter().all(|d| d.subject != "bolt `B`"));
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        s.execute("interaction.bolt", &bolt()).unwrap();
        assert!(moved(&s).is_empty());
    }

    /// Wrong parameters are refused and change nothing.
    #[test]
    fn hostile_params_change_nothing() {
        let mut s = blocks();
        s.execute("model.set.create", &json!({"name": "points", "nodes": [1, 2, 3]})).unwrap();
        let faces = s.model.set("top").unwrap().clone();
        s.model.add_set("B-head-face", faces).unwrap();
        let model = s.model.clone();
        let with = |changes: Value| {
            let mut p = bolt();
            for (k, v) in changes.as_object().unwrap() {
                if v.is_null() {
                    p.as_object_mut().unwrap().remove(k);
                } else {
                    p[k] = v.clone();
                }
            }
            p
        };
        for p in [
            with(json!({"diameter": 0})),
            with(json!({"diameter": -1})),
            with(json!({"diameter": 1e300})),
            with(json!({"material": "Cheese"})),
            with(json!({"name": "1B"})),
            with(json!({"name": "B".repeat(MAX_NAME_LEN - 9)})),
            with(json!({"name": "blocks"})),
            with(json!({"nut": null})),
            with(json!({"head": null, "nut": null})),
            with(json!({"nut": "top"})),
            with(json!({"head": "B-head-face"})),
            with(json!({"nut": "nope"})),
            with(json!({"nut": "points"})),
            with(json!({"head_diameter": 1})),
            with(json!({"holes": "top"})),
            with(json!({"holes": "top", "head": null, "nut": null})),
            with(json!({"holes": "top", "head": null, "nut": null, "head_diameter": 1})),
        ] {
            assert!(s.execute("interaction.bolt", &p).is_err(), "{p}");
            assert_eq!(s.model, model, "{p}");
        }
    }

    /// Two 20 × 20 × 5 mm plates, one on the other, with a 6 mm hole through both at (10, 10): the
    /// set `bore` holds the hole's cylindrical faces.
    fn plates() -> (crate::tests::TempDir, Session) {
        let (dir, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 5, "body_name": "Base"}},
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 5, "corner": [0, 0, 5], "operation": "new_body", "touching": "separate", "body_name": "Cover"}},
            {"command": "solid.cylinder", "params": {"diameter": 6, "height": 5, "base": [10, 10, 0], "axis": "Z", "operation": "cut", "targets": ["Base"]}},
            {"command": "solid.cylinder", "params": {"diameter": 6, "height": 5, "base": [10, 10, 5], "axis": "Z", "operation": "cut", "targets": ["Cover"]}}
        ]));
        for body in ["Base", "Cover"] {
            s.execute("mesh.tet.generate", &json!({"body": body, "size": 2})).unwrap();
        }
        let mut bore = Vec::new();
        for b in &s.design.as_deref().unwrap().bodies {
            for (f, surface) in b.faces().iter().zip(b.face_surfaces().unwrap()) {
                if matches!(surface, Some(FaceSurface::Cylinder { .. })) {
                    bore.push(json!({"body": b.name, "face": f.name}));
                }
            }
        }
        s.execute("model.set.create", &json!({"name": "bore", "geometry": bore})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": 0.3}})).unwrap();
        (dir, s)
    }

    /// A bolt in a hole keeps to the hole's axis, off the centroid of faces that lie on one side of it, whatever
    /// their set is called; faces that move along the shank are reported.
    #[test]
    fn the_faces_round_a_hole_need_not_be_centred_on_the_bolt() {
        let (_dir, mut s) = plates();
        let p = json!({"name": "B", "material": "Steel", "diameter": 5, "holes": "bore", "head_diameter": 12});
        s.execute("interaction.bolt", &p).unwrap();
        let moved = |m: &Model| m.check().iter().any(|d| d.subject == "bolt `B`");
        let mut faces = s.model.set("B-head-face").unwrap().clone();
        faces.faces.truncate(1);
        let nodes = s.model.face_nodes(faces.faces[0]).unwrap();
        s.model.replace_set("B-head-face", faces).unwrap();
        assert!(!moved(&s.model));
        s.model.rename(Kind::Set, "B-head-face", "under").unwrap();
        assert!(!moved(&s.model));
        for n in nodes {
            let mut xyz = s.model.node(n).unwrap().xyz;
            xyz[2] += 5e-4;
            s.model.set_node(n, xyz).unwrap();
        }
        assert!(moved(&s.model));
    }

    /// From a hole through two plates: the shank runs along its axis from the top face to the
    /// bottom one, and bears on the free faces around it there, not on the faces between the plates.
    #[test]
    fn a_bolt_is_placed_by_the_hole_through_two_plates() {
        let (_dir, mut s) = plates();
        let p = json!({"name": "B", "material": "Steel", "diameter": 5, "holes": "bore", "head_diameter": 12});
        let meshed = s.model.clone();
        let r = s.execute("interaction.bolt", &p).unwrap();
        assert!((r["grip_length"].as_f64().unwrap() - 10.0).abs() < 1e-6, "{r}");
        // The ring from the hole's 3 mm to the head's 6 mm radius; the mesh's faces follow its
        // outer edge only roughly.
        let ring = std::f64::consts::PI * (36.0 - 9.0);
        for (end, z) in [("head", 10.0), ("nut", 0.0)] {
            let at: [f64; 3] = serde_json::from_value(r[end]["xyz"].clone()).unwrap();
            assert!(at.iter().zip([10.0, 10.0, z]).all(|(a, b)| (a - b).abs() < 1e-6), "{r}");
            assert!((r[end]["ring_area"].as_f64().unwrap() - ring).abs() < 1e-6 * ring, "{r}");
            let area = r[end]["area"].as_f64().unwrap();
            assert!(area > 0.5 * ring && area < 1.5 * ring, "{area} against {ring}");
            for n in s.model.resolve_set(&format!("B-{end}-face")).unwrap().nodes {
                assert!((s.model.node(n).unwrap().xyz[2] - geometry_length(z)).abs() < 1e-9, "{end}: node {n}");
            }
        }
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();
        assert_eq!(s.model, meshed);

        let mut flipped = p.clone();
        flipped["flip"] = json!(true);
        let r = s.execute("interaction.bolt", &flipped).unwrap();
        assert!(r["head"]["xyz"][2].as_f64().unwrap().abs() < 1e-6, "{r}");
        s.execute("interaction.bolt.delete", &json!({"name": "B"})).unwrap();

        // A shank wider than the hole and a head that would pull through are refused.
        for (key, value) in [("diameter", 6.5), ("head_diameter", 6.0), ("head_diameter", 1e300), ("nut_diameter", 5.0)] {
            let mut bad = p.clone();
            bad[key] = json!(value);
            assert!(s.execute("interaction.bolt", &bad).is_err(), "{key}");
            assert_eq!(s.model, meshed, "{key}");
        }
    }
}
