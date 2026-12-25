//! `interaction.weld`: spot welds between two sheets, as one command over the definitions that
//! already exist. Each spot is one Timoshenko beam (`beam2`) of the nugget's diameter and the
//! weld's material across the gap between the sheets' element faces, fastened at both ends as a
//! bolt's shank is ([`super::bolt`]): a reference point spread over the faces under the nugget by
//! a distributing coupling, which the beam's end follows. The sheets need not have matching
//! meshes, nor a node at the spot. Connections of this kind, a bar with interpolated ends, are
//! reviewed by S. Palmonella, M. I. Friswell, J. E. Mottershead, A. W. Lees, *Finite element
//! models of spot welds in structural dynamics: review and updating*, Computers & Structures
//! 83(8–9):648–661, 2005.

use std::collections::BTreeSet;
use std::f64::consts::FRAC_1_SQRT_2;

use fieldcraft_mesh::hex::closest_on_triangle;
use fieldcraft_model::{CouplingKind, ElementFace, ElementKind, Formulation, Model, Section, SectionKind, Set};
use serde_json::{Value, json};

use super::bolt::{
    End, Facet, along, corners, cross, dot, facet, fasten, is_fastened, is_round_section_of, next, next_node, norm, not_in_use, round, short_enough,
    sub, unfasten,
};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most spots in one weld.
pub const MAX_SPOTS: usize = 1000;

/// How far the middle node of an element's side may lie from the middle of the side for the face to
/// count as flat between its corners.
const STRAIGHT: f64 = 1e-6; // unit-factors: relative to the face's radius

/// Most steps down to a near point of a warped face.
const MAX_STEPS: usize = 200;

/// Most patches of a warped face looked at for its closest point. Each cut quarters the bound's
/// error, so a few patches at each of some ten levels settle it.
const MAX_PATCHES: usize = 4096;

/// A gap below this fraction of the largest coordinate it is found from is round-off: a closest
/// point takes some tens of operations, each of them good to half an epsilon.
pub(super) const ROUND_OFF: f64 = 256.0 * f64::EPSILON;

/// Along the global axis that orients every spot of a weld, a beam's direction has at most this
/// component. Any axis not parallel to the beam orients a round section; this one's part across the
/// beam, √(1 − c²), is then no shorter than its part along it, c, so taking that part off loses at most one bit.
const ACROSS: f64 = FRAC_1_SQRT_2;

pub const CREATE: CommandSpec = CommandSpec {
    id: "interaction.weld",
    label: "Weld",
    params: r#"{"name": "W", "first": "lower", "second": "upper" (the two sheets: sets of shells or of element faces), "points": [[x, y, z], ...] (a point near each spot), "diameter": 5 (the nugget's), "material": "Steel"} — spot welds: each spot is a beam element of the nugget's diameter from the point of `first` closest to its position to the point of `second` closest to that, its ends spread over the element faces under the nugget by distributing couplings, so the meshes need not match; curved second-order faces are refused where a spot could meet them. Reports each spot's element label, its ends and its length. A spot's axial and shear force and its moments are its beam's end forces (solve.probe with that element)"#,
    form: Some(super::forms::SPOT_WELD),
    kind: CommandKind::Model,
    requires: &[Requirement::Material, Requirement::Set, Requirement::Mesh],
    run: create,
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "interaction.weld.delete",
    label: "Delete Weld",
    params: r#"{"name": "W"} — removes a weld made by interaction.weld or interaction.weld.seam with all it made: its beams or strip, nodes, couplings, reference points and sets, and the section"#,
    form: Some(super::forms::WELD_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Section],
    run: delete,
};

/// An element face of a sheet: its corners, area and centroid, and the radius about the centroid
/// that holds its corners.
pub(super) struct SheetFace {
    face: ElementFace,
    corners: Vec<[f64; 3]>,
    facet: Facet,
    radius: f64,
    /// The most a second-order face can lie off its corners' surface: 0 for straight sides.
    bulge: f64,
}

/// The most a face can lie off the surface through its corners. Its middle nodes add Σ Nᵢ dᵢ to it,
/// with dᵢ their distance from the middle of their side and Σ Nᵢ ≤ 2 (the quad8's centre; 4/3 on a tri6).
fn bulge(model: &Model, face: ElementFace, corners: &[[f64; 3]]) -> f64 {
    let nodes = model.face_nodes(face).unwrap_or_default();
    let next = corners.iter().cycle().skip(1);
    let off = nodes.iter().skip(corners.len()).zip(corners.iter().zip(next)).filter_map(|(&n, (a, b))| {
        let middle: [f64; 3] = std::array::from_fn(|k| 0.5 * a[k] + 0.5 * b[k]);
        Some(norm(sub(model.node(n)?.xyz, middle)))
    });
    2.0 * off.fold(0.0, f64::max)
}

/// Whether the four corners of a face are out of one plane, by more than round-off for its size.
fn warped(corners: &[[f64; 3]], radius: f64) -> bool {
    let [a, b, c, d] = corners else { return false };
    let normal = cross(sub(*c, *a), sub(*d, *b));
    dot(sub(*b, *a), normal).abs() > STRAIGHT * radius * norm(normal)
}

/// The point of a bilinear face's corners at (u, v).
fn on_bilinear([a, b, c, d]: [[f64; 3]; 4], u: f64, v: f64) -> [f64; 3] {
    let [low, high] = [along(a, u, sub(b, a)), along(d, u, sub(c, d))];
    along(low, v, sub(high, low))
}

/// A point of the bilinear surface of four corners near `p`, from the one at (u, v) by the closest
/// points of its straight lines along either direction in turn: each step is exact and none moves
/// away from `p`.
fn descend(p: [f64; 3], corners: [[f64; 3]; 4], (mut u, mut v): (f64, f64)) -> [f64; 3] {
    let [a, b, c, d] = corners;
    let on = |a: [f64; 3], b: [f64; 3]| {
        let (line, to) = (sub(b, a), sub(p, a));
        let length = dot(line, line);
        if length > 0.0 { (dot(to, line) / length).clamp(0.0, 1.0) } else { 0.5 }
    };
    for _ in 0..MAX_STEPS {
        let before = (u, v);
        u = on(along(a, v, sub(d, a)), along(b, v, sub(c, b)));
        v = on(along(a, u, sub(b, a)), along(d, u, sub(c, d)));
        if (u - before.0).abs() + (v - before.1).abs() <= f64::EPSILON {
            break;
        }
    }
    on_bilinear(corners, u, v)
}

/// The point closest to `p` on the bilinear surface of four corners, by branch and bound: no other
/// point of it is closer by more than `tolerance`. `None` when [`MAX_PATCHES`] do not settle it.
///
/// A patch a, b, c, d of the surface is x = a + u (b − a) + v (d − a) + u v t with the twist
/// t = a − b + c − d. It lies off the triangles abc and acd by v (1 − u) t and u (1 − v) t, at most
/// |t| / 4 each, so it is no closer to `p` than the triangles less that. A patch that could hold a
/// closer point is cut in four, and each quarter has a quarter of the twist.
fn closest_on_bilinear(p: [f64; 3], corners: [[f64; 3]; 4], tolerance: f64) -> Option<[f64; 3]> {
    let far = |q: [f64; 3]| norm(sub(p, q));
    let mut best = descend(p, corners, (0.5, 0.5));
    // The surface's own corners first: descent from the middle can stop at a saddle.
    for start in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
        let q = descend(p, corners, start);
        if far(q) < far(best) {
            best = q;
        }
    }
    let mut patches = vec![(0.0, 0.0, 1.0)];
    let mut looked = 0;
    while let Some((u, v, side)) = patches.pop() {
        looked += 1;
        if looked > MAX_PATCHES {
            return None;
        }
        let [a, b, c, d] = [(u, v), (u + side, v), (u + side, v + side), (u, v + side)].map(|(u, v)| on_bilinear(corners, u, v));
        let twist = norm(sub(sub(a, b), sub(d, c)));
        let least = far(closest_on_triangle(p, a, b, c)).min(far(closest_on_triangle(p, a, c, d))) - twist / 4.0;
        if least >= far(best) - tolerance {
            continue;
        }
        let half = side / 2.0;
        let q = descend(p, corners, (u + half, v + half));
        if far(q) < far(best) {
            best = q;
        }
        patches.extend([(u, v, half), (u + half, v, half), (u, v + half, half), (u + half, v + half, half)]);
    }
    Some(best)
}

/// Whether the four corners of a flat face go round a dent: its area is then not its triangles'.
fn concave(corners: &[[f64; 3]], normal: [f64; 3]) -> bool {
    let n = corners.len();
    let at = |i: usize| corners.iter().cycle().nth(i).copied().unwrap_or_default();
    n == 4
        && (0..n).any(|i| {
            let (into, out) = (sub(at(i + 1), at(i)), sub(at(i + 2), at(i + 1)));
            dot(cross(into, out), normal) < -STRAIGHT * norm(into) * norm(out) * norm(normal)
        })
}

/// The element faces of the set `set`: those it holds, and face 1 of its shells it holds no face
/// of.
pub(super) fn sheet(model: &Model, key: &str, set: &str) -> Result<Vec<SheetFace>> {
    if model.set(set).is_none() {
        return Err(EngineError::invalid(key, format!("names no set (`{set}`)")));
    }
    let resolved = model.resolve_set(set)?;
    let held: BTreeSet<u32> = resolved.faces.iter().map(|f| f.element).collect();
    // A 2D model's elements are no sheets: a beam across them would leave its plane.
    for section in model.sections().values().filter(|s| s.kind.extent().is_some()) {
        let flat: BTreeSet<u32> = model.resolve_set(&section.set)?.elements.into_iter().collect();
        if let Some(e) = resolved.elements.iter().chain(&held).find(|&e| flat.contains(e)) {
            return Err(EngineError::invalid(
                key,
                format!(
                    "must be a set of shells or of solids' faces: element {e} of `{set}` is a 2D element (plane stress, plane strain or axisymmetric)"
                ),
            ));
        }
    }
    let shells = resolved
        .elements
        .iter()
        .filter(|l| !held.contains(l) && model.element(**l).is_some_and(|e| e.kind.dimension() == 2))
        .map(|&element| ElementFace { element, face: 1 });
    let faces: Vec<SheetFace> = resolved
        .faces
        .iter()
        .copied()
        .chain(shells)
        .filter_map(|face| {
            let corners = corners(model, face)?;
            let facet = facet(&corners)?;
            let radius = corners.iter().fold(0.0f64, |r, &c| r.max(norm(sub(c, facet.centroid))));
            let bulge = Some(bulge(model, face, &corners)).filter(|b| *b > STRAIGHT * radius).unwrap_or(0.0);
            Some(SheetFace { face, corners, facet, radius, bulge })
        })
        .collect();
    if let Some(f) = faces.iter().find(|f| !warped(&f.corners, f.radius) && concave(&f.corners, f.facet.vector)) {
        return Err(EngineError::invalid(
            key,
            format!("has a concave face, of element {}: welds on concave faces are not supported", f.face.element),
        ));
    }
    if faces.is_empty() {
        return Err(EngineError::invalid(key, format!("must be a set of shells or of element faces: `{set}` has neither")));
    }
    Ok(faces)
}

/// The point of the sheet closest to `p`, its distance from `p`, and the faces a nugget of
/// `radius` there acts on: the face the point is on, and those with their centroid within the
/// radius. Refused where a curved face could be the closest: only flat ones are measured.
pub(super) fn land(sheet: &[SheetFace], p: [f64; 3], radius: f64) -> std::result::Result<([f64; 3], f64, Vec<ElementFace>), String> {
    let mut best: Option<([f64; 3], f64, ElementFace)> = None;
    // The least distance a curved face can be at, and its element.
    let mut curved: Option<(f64, u32)> = None;
    for f in sheet {
        let within = best.map_or(f64::INFINITY, |(_, d, _)| d);
        if norm(sub(p, f.facet.centroid)) - f.radius - f.bulge >= within {
            continue;
        }
        let Some((&a, rest)) = f.corners.split_first() else { continue };
        let points: Vec<[f64; 3]> = match f.corners.as_slice() {
            // Two triangles would leave a face whose corners are not in one plane.
            &[a, b, c, d] if warped(&f.corners, f.radius) => {
                let q = closest_on_bilinear(p, [a, b, c, d], STRAIGHT * f.radius);
                vec![q.ok_or_else(|| format!("meet the warped face of element {} at no one closest point", f.face.element))?]
            }
            _ => rest.iter().zip(rest.iter().skip(1)).map(|(&b, &c)| closest_on_triangle(p, a, b, c)).collect(),
        };
        for q in points {
            let d = norm(sub(p, q));
            if f.bulge > 0.0 && curved.is_none_or(|(least, _)| d - f.bulge < least) {
                curved = Some((d - f.bulge, f.face.element));
            }
            if best.is_none_or(|(_, least, _)| d < least) {
                best = Some((q, d, f.face));
            }
        }
    }
    let (at, distance, on) = best.ok_or("reach no element face")?;
    if let Some((_, element)) = curved.filter(|(least, _)| *least <= distance) {
        return Err(format!("meet the curved face of element {element}: welds on curved second-order faces are not supported yet"));
    }
    let mut faces: Vec<ElementFace> = sheet.iter().filter(|f| norm(sub(f.facet.centroid, at)) <= radius).map(|f| f.face).collect();
    faces.push(on);
    faces.sort_unstable();
    faces.dedup();
    Ok((at, distance, faces))
}

/// The names of what one spot makes: its two points, end-node sets and face sets.
struct Names {
    points: [String; 2],
    nodes: [String; 2],
    faces: [String; 2],
}

impl Names {
    /// Of spot `i`, counted from 0 (and named from 1).
    fn of(weld: &str, i: usize) -> Names {
        let both = |tail: &str| ["first", "second"].map(|end| format!("{weld}-{}-{end}{tail}", i + 1));
        Names { points: both(""), nodes: both("-node"), faces: both("-face") }
    }

    fn ends(&self) -> [End<'_>; 2] {
        let [p, q] = &self.points;
        let [m, n] = &self.nodes;
        let [f, g] = &self.faces;
        [End { point: p, held: m, face: f }, End { point: q, held: n, face: g }]
    }
}

fn create(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let sets: [String; 2] = [super::req(p, "first")?, super::req(p, "second")?];
    let points = super::points(p, "points", MAX_SPOTS)?;
    let diameter: f64 = super::req(p, "diameter")?;
    let material: String = super::req(p, "material")?;
    if points.is_empty() {
        return Err(EngineError::invalid("points", "must hold a point"));
    }
    short_enough(&name, Names::of(&name, points.len() - 1).nodes.iter().map(String::len).max().unwrap_or(0))?;
    let profile = round(diameter)?;
    let sheets = [sheet(&s.model, "first", &sets[0])?, sheet(&s.model, "second", &sets[1])?];

    let (mut elements, mut spots, mut lines) = (Vec::new(), Vec::new(), Vec::new());
    let mut last = s.model.nodes().keys().next_back().copied();
    let mut element = next(s.model.elements().keys().next_back())?;
    for (i, &at) in points.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let broken = |why: String| EngineError::invalid("points", format!("{why} (spot {})", i + 1));
        let (p, off, under) = land(&sheets[0], at, diameter / 2.0).map_err(broken)?;
        let (q, gap, over) = land(&sheets[1], p, diameter / 2.0).map_err(broken)?;
        let largest = at.iter().chain(&p).chain(&q).fold(0.0f64, |m, c| m.max(c.abs()));
        if !(gap > ROUND_OFF * largest && gap.is_finite()) {
            return Err(broken("lie where the two sheets touch, so the weld has no length: tie the faces instead (interaction.tie)".into()));
        }
        // A position between the sheets, or on either, is within the gap of the first.
        if off > gap + diameter {
            return Err(broken("lie further from the first sheet than the gap between the sheets and the nugget's diameter".into()));
        }
        let node = next_node(&s.model, last.as_ref())?;
        let ends = [node, next_node(&s.model, Some(&node))?];
        last = ends.last().copied();
        s.model.set_node(ends[0], p)?;
        s.model.set_node(ends[1], q)?;
        s.model.set_element(element, ElementKind::Beam2, ends.to_vec())?;
        lines.push(sub(q, p).map(|c| (c / gap).abs()));
        let names = Names::of(&name, i);
        for ((end, label), faces) in names.ends().iter().zip(ends).zip([under, over]) {
            s.model.add_set(end.face, Set { faces, ..Set::default() })?;
            fasten(&mut s.model, end, label)?;
        }
        elements.push(element);
        spots.push(json!({"element": element, "first": p, "second": q, "length": gap}));
        element = next(Some(&element))?;
    }
    // Any direction across its axis will do for a round section: one global axis for the whole weld,
    // the one furthest from every spot, as an Abaqus beam section takes one orientation; only a spot
    // near it has its own.
    let furthest = |of: [f64; 3]| (0..3).fold(0, |m, k| if of[k] < of[m] { k } else { m });
    let along = |axis: usize| std::array::from_fn(|k| if k == axis { 1.0 } else { 0.0 });
    let common = furthest(lines.iter().fold([0.0f64; 3], |most, line| std::array::from_fn(|k| most[k].max(line[k]))));
    for (&element, &line) in elements.iter().zip(&lines) {
        if line[common] > ACROSS {
            s.model.set_beam_orientation(element, along(furthest(line)))?;
        }
    }
    s.model.add_set(&name, Set { elements, ..Set::default() })?;
    let kind = SectionKind::Beam { profile, orientation: along(common) };
    s.model.add_section(&name, Section { set: name.clone(), material, kind, formulation: Formulation::default(), reference_point: None })?;
    Ok(json!({"name": name, "section": name, "spots": spots}))
}

/// Whether the weld made a spot after the last its set holds: a coupling still has one's names, or,
/// those renamed, the beam after the last (a weld's beams have consecutive labels) has no section
/// and its two ends follow points as a spot's do.
fn is_cut_short(model: &Model, weld: &str, elements: &[u32]) -> bool {
    let names = Names::of(weld, elements.len());
    if names
        .ends()
        .iter()
        .any(|e| model.coupling(e.point).is_some_and(|c| c.set == e.face) || model.coupling(e.held).is_some_and(|c| c.set == e.held))
    {
        return true;
    }
    let Some(beam) = elements.last().and_then(|last| last.checked_add(1)) else { return false };
    let Some(element) = model.element(beam).filter(|e| e.kind == ElementKind::Beam2) else { return false };
    let follows = |node: &u32| {
        model.couplings().values().any(|held| {
            held.kind == CouplingKind::Kinematic
                && model.set(&held.set).is_some_and(|set| set.nodes == [*node])
                && model.couplings().values().any(|c| c.kind == CouplingKind::Distributing && c.reference_point == held.reference_point)
        })
    };
    let sectioned = model.sections().values().any(|sec| model.resolve_set(&sec.set).is_ok_and(|r| r.elements.contains(&beam)));
    !sectioned && element.nodes.iter().all(follows)
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let missing = || EngineError::Params(format!("`{name}` names no weld made by interaction.weld or interaction.weld.seam"));
    if super::seam::is_strip(&s.model, &name) {
        return if super::seam::delete(&mut s.model, &name)? { Ok(json!({"removed": name})) } else { Err(missing()) };
    }
    let elements = s.model.set(&name).ok_or_else(missing)?.elements.clone();
    if !is_round_section_of(&s.model, &name) || elements.is_empty() || elements.len() > MAX_SPOTS {
        return Err(missing());
    }
    if is_cut_short(&s.model, &name, &elements) {
        return Err(EngineError::Params(format!("set `{name}` no longer holds every spot of the weld: put their beams back into it first")));
    }
    let spots: Vec<Names> = (0..elements.len()).map(|i| Names::of(&name, i)).collect();
    // Each spot's beam is the one its couplings hold: the weld's set may have been edited.
    let mut beams = Vec::new();
    for (names, element) in spots.iter().zip(elements) {
        let beam = s.model.element(element).filter(|e| e.kind == ElementKind::Beam2).map(|e| e.nodes.clone()).ok_or_else(missing)?;
        if !names.ends().iter().zip(&beam).all(|(e, &n)| is_fastened(&s.model, e, n) && s.model.set(e.face).is_some()) {
            return Err(missing());
        }
        beams.push((element, beam));
    }
    s.model.remove_section(&name)?;
    s.model.remove_set(&name)?;
    for (names, (element, nodes)) in spots.iter().zip(beams) {
        fieldcraft_model::progress::check()?;
        for end in &names.ends() {
            unfasten(&mut s.model, end)?;
            s.model.remove_set(end.face)?;
        }
        not_in_use(&s.model, element, &nodes)?;
        s.model.remove_element(element)?;
        for n in nodes {
            s.model.remove_node(n)?;
        }
    }
    Ok(json!({"removed": name}))
}

#[cfg(test)]
mod tests {
    use super::*;

    const GAP: f64 = 1.5;

    /// Two 10 × 10 mm steel sheets of 4 × 4 quad4 shells, 1 mm thick, `lower` at z = 0 and `upper`
    /// at z = 1.5 mm, in millimetres, newtons and megapascals; the lower one's x = 0 edge is fixed
    /// in the static step `Load`. Nothing joins them.
    fn sheets() -> Session {
        let mut script = vec![json!({"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}})];
        let label = |sheet: u32, i: u32, j: u32| 1 + 25 * sheet + 5 * i + j;
        for sheet in 0..2u32 {
            for i in 0..5u32 {
                for j in 0..5u32 {
                    let xyz = [2.5 * f64::from(i), 2.5 * f64::from(j), GAP * f64::from(sheet)];
                    script.push(json!({"command": "mesh.node.add", "params": {"label": label(sheet, i, j), "xyz": xyz}}));
                }
            }
            for i in 0..4u32 {
                for j in 0..4u32 {
                    let nodes = [label(sheet, i, j), label(sheet, i + 1, j), label(sheet, i + 1, j + 1), label(sheet, i, j + 1)];
                    script.push(
                        json!({"command": "mesh.element.add", "params": {"label": 1 + 16 * sheet + 4 * i + j, "kind": "quad4", "nodes": nodes}}),
                    );
                }
            }
        }
        let labels = |sheet: u32| (1 + 16 * sheet..=16 + 16 * sheet).collect::<Vec<u32>>();
        script.extend([
            json!({"command": "model.set.create", "params": {"name": "lower", "elements": labels(0)}}),
            json!({"command": "model.set.create", "params": {"name": "upper", "elements": labels(1)}}),
            json!({"command": "model.set.create", "params": {"name": "sheets", "elements": (1..=32).collect::<Vec<u32>>()}}),
            json!({"command": "model.set.create", "params": {"name": "edge", "nodes": [1, 2, 3, 4, 5]}}),
            json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}}),
            json!({"command": "model.section.create", "params": {"name": "sheets", "set": "sheets", "material": "Steel", "kind": {"type": "shell", "thickness": 1}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "Edge", "type": "fixed", "target": {"set": "edge"}}}),
            json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}}}),
        ]);
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        s
    }

    fn weld(points: Value) -> Value {
        json!({"name": "W", "first": "lower", "second": "upper", "points": points, "diameter": 5, "material": "Steel"})
    }

    /// The end forces of each spot's beam with the force `f` (N) spread evenly over the upper
    /// sheet's nodes, whose resultant acts at its centre (5, 5, 1.5) mm.
    fn solve(s: &mut Session, made: &Value, f: [f64; 3]) -> Vec<[[f64; 6]; 2]> {
        s.execute("model.load.create", &json!({"name": "Pull", "type": "force", "target": {"set": "upper"}, "vector": f})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": ["Edge"], "loads": ["Pull"]})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let labels: Vec<&Value> = made["spots"].as_array().unwrap().iter().map(|spot| &spot["element"]).collect();
        let r = s.execute("solve.probe", &json!({"step": "Load", "elements": labels})).unwrap();
        r["elements"].as_array().unwrap().iter().map(|e| serde_json::from_value(e["ends"].clone()).unwrap()).collect()
    }

    fn close(got: f64, want: f64) -> bool {
        (got - want).abs() < 1e-6
    }

    /// One spot in the middle is all that holds the upper sheet: by equilibrium it carries a pull
    /// F = 10 N as axial force alone, and a shear F as shear with the moment F × 1.5 mm at the
    /// lower sheet.
    #[test]
    fn a_spot_carries_what_the_sheet_does() {
        for (f, axial, shear, moment) in [([0.0, 0.0, 10.0], 10.0, 0.0, 0.0), ([10.0, 0.0, 0.0], 0.0, 10.0, 10.0 * GAP)] {
            let mut s = sheets();
            // The position is off both sheets: it lands on them.
            let r = s.execute("interaction.weld", &weld(json!([[5, 5, 0.7]]))).unwrap();
            assert_eq!(r["spots"].as_array().unwrap().len(), 1, "{r}");
            assert!((r["spots"][0]["length"].as_f64().unwrap() - GAP).abs() < 1e-12, "{r}");
            // The nugget's radius reaches the centroids of the four elements about the spot.
            assert_eq!(s.model.set("W-1-first-face").unwrap().faces.len(), 4);
            let ends = solve(&mut s, &r, f)[0];
            for (end, bending) in ends.iter().zip([moment, 0.0]) {
                assert!(close(end[0], axial) && close(end[1].hypot(end[2]), shear), "{f:?}: {ends:?}");
                assert!(close(end[3], 0.0) && close(end[4].hypot(end[5]), bending), "{f:?}: {ends:?}");
            }
        }
    }

    /// Two spots share a pull along y = 5 mm, the line the load's centre is on: their axial forces
    /// add up to it.
    #[test]
    fn spots_share_the_load() {
        let mut s = sheets();
        let r = s.execute("interaction.weld", &weld(json!([[2.5, 5, 0], [7.5, 5, 1.5]]))).unwrap();
        let ends = solve(&mut s, &r, [0.0, 0.0, 10.0]);
        assert!(ends.len() == 2 && close(ends[0][0][0] + ends[1][0][0], 10.0), "{ends:?}");
    }

    /// A weld with a spot in another set is not deleted from under it.
    #[test]
    fn a_weld_in_use_is_not_deleted() {
        let mut s = sheets();
        let r = s.execute("interaction.weld", &weld(json!([[2.5, 5, 0], [7.5, 5, 0]]))).unwrap();
        s.execute("model.set.create", &json!({"name": "mine", "elements": [r["spots"][1]["element"]]})).unwrap();
        let before = s.model.clone();
        let err = s.execute("interaction.weld.delete", &json!({"name": "W"})).unwrap_err().to_string();
        assert!(err.contains("`mine`"), "{err}");
        assert_eq!(s.model, before);
    }

    /// A weld whose set was edited to hold another weld's beam is not deleted, nor that beam.
    #[test]
    fn a_weld_that_holds_another_beam_is_not_deleted() {
        let mut s = sheets();
        s.execute("interaction.weld", &weld(json!([[2.5, 5, 0]]))).unwrap();
        let mut other = weld(json!([[7.5, 5, 0]]));
        other["name"] = json!("U");
        let u = s.execute("interaction.weld", &other).unwrap();
        let beam = u["spots"][0]["element"].as_u64().unwrap() as u32;
        s.model.replace_set("W", Set { elements: vec![beam], ..Set::default() }).unwrap();
        let before = s.model.clone();
        assert!(s.execute("interaction.weld.delete", &json!({"name": "W"})).is_err());
        assert_eq!(s.model, before);
    }

    /// A weld whose set lost a spot is not deleted in part.
    #[test]
    fn a_weld_with_a_spot_left_out_is_not_deleted() {
        let mut s = sheets();
        let r = s.execute("interaction.weld", &weld(json!([[2.5, 5, 0], [7.5, 5, 0]]))).unwrap();
        let first = r["spots"][0]["element"].as_u64().unwrap() as u32;
        s.model.replace_set("W", Set { elements: vec![first], ..Set::default() }).unwrap();
        let before = s.model.clone();
        let e = s.execute("interaction.weld.delete", &json!({"name": "W"})).unwrap_err().to_string();
        assert!(e.contains("every spot"), "{e}");
        assert_eq!(s.model, before);
    }

    /// A weld whose set lost its last spot is not deleted in part even when that spot's parts were
    /// renamed; a reference point that only has the name of a spot's does not stand in its way.
    #[test]
    fn a_spot_left_out_is_known_by_its_beam() {
        let mut s = sheets();
        let r = s.execute("interaction.weld", &weld(json!([[2.5, 5, 0], [7.5, 5, 0]]))).unwrap();
        for end in ["first", "second"] {
            for (kind, part) in [("reference_point", ""), ("coupling", ""), ("coupling", "-node"), ("set", "-node"), ("set", "-face")] {
                let from = format!("W-2-{end}{part}");
                s.execute("model.rename", &json!({"kind": kind, "from": from, "to": format!("Mine-{end}{part}")})).unwrap();
            }
        }
        let first = r["spots"][0]["element"].as_u64().unwrap() as u32;
        s.model.replace_set("W", Set { elements: vec![first], ..Set::default() }).unwrap();
        let before = s.model.clone();
        let e = s.execute("interaction.weld.delete", &json!({"name": "W"})).unwrap_err().to_string();
        assert!(e.contains("every spot"), "{e}");
        assert_eq!(s.model, before);

        let mut s = sheets();
        s.execute("interaction.weld", &weld(json!([[5, 5, 0]]))).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "W-2-first", "xyz": [0, 0, 0]})).unwrap();
        s.execute("interaction.weld.delete", &json!({"name": "W"})).unwrap();
        assert!(s.model.reference_point("W-2-first").is_some() && s.model.set("W").is_none());
    }

    /// The closest point of a warped quadrilateral is on its bilinear surface: its centre is the
    /// mean of its corners, a quarter of the raised one's height, and other points of it are their own.
    #[test]
    fn a_warped_face_is_met_on_its_surface() {
        let corners = [[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 1.0], [-1.0, 1.0, 0.0]];
        for [x, y] in [[0.0, 0.0], [0.5, -0.3], [1.0, 1.0], [-1.0, 0.2]] {
            let p = [x, y, 0.25 * (1.0 + x) * (1.0 + y)];
            let q = closest_on_bilinear(p, corners, 1e-9).unwrap();
            assert!(norm(sub(p, q)) < 1e-12, "{p:?}: {q:?}");
        }
        let facet = facet(&corners).unwrap();
        assert!(warped(&corners, 1.5) && !warped(&corners.map(|[x, y, _]| [x, y, 2.0]), 1.5));
        let face = SheetFace { face: ElementFace { element: 1, face: 1 }, corners: corners.to_vec(), facet, radius: 1.5, bulge: 0.0 };
        let (at, off, _) = land(&[face], [0.0, 0.0, 0.25], 0.25).unwrap();
        assert!(off < 1e-12 && (at[2] - 0.25).abs() < 1e-12, "{at:?}");
    }

    /// The closest point of the surface z = x y over |x|, |y| ≤ 1 to (0, 0, 4) is a raised corner,
    /// √(1 + 1 + 9) away, not the middle, a stationary point 4 away.
    #[test]
    fn a_warped_face_is_met_at_its_closest_point() {
        let corners = [[-1.0, -1.0, 1.0], [1.0, -1.0, -1.0], [1.0, 1.0, 1.0], [-1.0, 1.0, -1.0]];
        let far = |p: [f64; 3]| norm(sub(p, closest_on_bilinear(p, corners, 1e-9).unwrap()));
        assert!((far([0.0, 0.0, 4.0]) - 11f64.sqrt()).abs() < 1e-9);
        // No point of a fine grid on the surface is closer, from positions all about it.
        for p in [[0.3, -0.2, 0.9], [0.0, 0.0, 1.5], [2.0, -0.5, 0.0], [-0.4, 0.6, -1.7], [0.9, 0.9, -1.0]] {
            let grid = (0..=100).flat_map(|i| (0..=100).map(move |j| on_bilinear(corners, f64::from(i) / 100.0, f64::from(j) / 100.0)));
            let least = grid.map(|q| norm(sub(p, q))).fold(f64::INFINITY, f64::min);
            assert!(far(p) <= least + 1e-9, "{p:?}: {} against {least}", far(p));
        }
    }

    /// Faces the closest point is not measured on are refused by name: a concave one, and the
    /// elements of a 2D model.
    #[test]
    fn faces_that_are_no_sheet_are_refused() {
        let mut s = sheets();
        // Element 1's far corner, pulled in past its diagonal.
        s.model.set_node(7, [0.5e-3, 0.5e-3, 0.0]).unwrap();
        let e = s.execute("interaction.weld", &weld(json!([[5, 5, 0]]))).unwrap_err().to_string();
        assert!(e.contains("concave") && e.contains("element 1:"), "{e}");

        for kind in [json!({"type": "axisymmetric"}), json!({"type": "plane_strain", "thickness": 1})] {
            let mut s = sheets();
            s.execute("model.section.delete", &json!({"name": "sheets"})).unwrap();
            let section = json!({"name": "flat", "set": "lower", "material": "Steel", "kind": kind});
            s.execute("model.section.create", &section).unwrap();
            let before = s.model.clone();
            let e = s.execute("interaction.weld", &weld(json!([[5, 5, 0]]))).unwrap_err().to_string();
            assert!(e.contains("2D element"), "{e}");
            assert_eq!(s.model, before);
        }
    }

    /// Two faces in one oblique plane touch, though the point found on each differs in its last
    /// digit: no beam a round-off long is made between them.
    #[test]
    fn a_gap_of_round_off_is_no_gap() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let corners = [[0.0, 0.0, 0.0], [5.375, 3.75, -2.625], [-0.625, 10.625, -3.375]];
        for (label, xyz) in (1..).zip(corners.into_iter().chain(corners)) {
            s.model.set_node(label, xyz).unwrap();
        }
        for (name, element) in [("lower", 1), ("upper", 2)] {
            s.model.set_element(element, ElementKind::Tri3, (3 * element - 2..=3 * element).collect()).unwrap();
            s.model.add_set(name, Set { elements: vec![element], ..Set::default() }).unwrap();
        }
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210e9, "poisson": 0.3}})).unwrap();
        let mut p = weld(json!([[1.057734375, 4.17603125, -1.5905468749999998]]));
        p["diameter"] = json!(1);
        let e = s.execute("interaction.weld", &p).unwrap_err().to_string();
        assert!(e.contains("touch"), "{e}");
    }

    /// Spots along X: the section has one direction across them, and no beam one of its own.
    #[test]
    fn spots_share_an_orientation_across_them() {
        let mut s = sheets();
        for node in s.model.nodes().iter().map(|(l, n)| (*l, n.xyz)).collect::<Vec<_>>() {
            let (label, [x, y, z]) = node;
            s.model.set_node(label, [z, x, y]).unwrap();
        }
        let r = s.execute("interaction.weld", &weld(json!([[0, 2.5, 5], [0, 7.5, 5]]))).unwrap();
        let SectionKind::Beam { orientation, .. } = s.model.section("W").unwrap().kind else { panic!("{r}") };
        assert_eq!(orientation, [0.0, 1.0, 0.0]);
        assert!(s.model.set("W").unwrap().elements.iter().all(|e| s.model.beam_orientation(*e).is_none()));
    }

    /// A second-order face is welded when its sides are straight, and refused when it is curved.
    #[test]
    fn a_curved_face_is_refused() {
        for (rise, welded) in [(0.0, true), (0.5, false)] {
            let mut s = Session::default();
            s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
            let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
            let middles = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
            for (label, [x, y]) in (1..).zip(corners) {
                s.model.set_node(label, [x, y, 0.0]).unwrap();
                s.model.set_node(label + 8, [x, y, 2.0]).unwrap();
            }
            for (label, [x, y]) in (5..).zip(middles) {
                s.model.set_node(label, [x, y, rise]).unwrap();
            }
            s.model.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
            s.model.set_element(2, ElementKind::Quad4, (9..=12).collect()).unwrap();
            for (name, element) in [("lower", 1), ("upper", 2)] {
                s.model.add_set(name, Set { elements: vec![element], ..Set::default() }).unwrap();
            }
            s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210e9, "poisson": 0.3}})).unwrap();
            let mut p = weld(json!([[0, 0, 1]]));
            p["diameter"] = json!(0.5);
            match s.execute("interaction.weld", &p) {
                Ok(r) => assert!(welded && (r["spots"][0]["length"].as_f64().unwrap() - 2.0).abs() < 1e-12, "{r}"),
                Err(e) => assert!(!welded && e.to_string().contains("curved"), "{e}"),
            }
        }
    }

    /// Deleting a weld leaves the model as it was before it.
    #[test]
    fn deleting_a_weld_undoes_it() {
        let mut s = sheets();
        let before = s.model.clone();
        s.execute("interaction.weld", &weld(json!([[2.5, 5, 0], [7.5, 5, 0]]))).unwrap();
        assert_ne!(s.model, before);
        s.execute("interaction.weld.delete", &json!({"name": "W"})).unwrap();
        assert_eq!(s.model, before);
        for name in ["W", "sheets", "lower"] {
            assert!(s.execute("interaction.weld.delete", &json!({"name": name})).is_err(), "{name}");
            assert_eq!(s.model, before, "{name}");
        }
    }

    /// Wrong parameters are refused and change nothing.
    #[test]
    fn hostile_params_change_nothing() {
        let mut s = sheets();
        let model = s.model.clone();
        let mut bad = vec![
            weld(json!([])),
            weld(json!([[5, 5]])),
            weld(json!([[5, 5, 100]])),
            weld(json!([[5, 5, 0], [1e300, 5, 0]])),
            weld(json!(vec![[5, 5, 0]; MAX_SPOTS + 1])),
        ];
        for (key, value) in [
            ("diameter", json!(0)),
            ("diameter", json!(-5)),
            ("diameter", json!(1e300)),
            ("material", json!("Cheese")),
            ("name", json!("1W")),
            ("name", json!("W".repeat(fieldcraft_model::MAX_NAME_LEN - 13))),
            ("name", json!("sheets")),
            ("first", json!("nope")),
            ("first", json!("edge")),
            ("second", json!("lower")),
        ] {
            let mut p = weld(json!([[5, 5, 0]]));
            p[key] = value;
            bad.push(p);
        }
        for p in bad {
            assert!(s.execute("interaction.weld", &p).is_err(), "{p}");
            assert_eq!(s.model, model, "{p}");
        }
    }
}
