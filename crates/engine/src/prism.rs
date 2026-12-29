//! Whether a solid mesh is one straight rectangular bar between two of its faces, read from the
//! mesh itself: what the closed-form checks ([`crate::cmd::reference_bar`]) need to know before
//! they quote a formula.
//!
//! The free faces of the elements (those no second element shares) are the body's surface. The
//! body is the bar when that whole surface lies on six planes: the root, the end parallel to it,
//! and two perpendicular pairs of sides along the axis. A bounding box alone would accept a bar
//! with a hole, a notch, a taper or a crack; a free face of any of those lies off the six planes.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{ElementFace, Model, ResolvedSet};

type V = [f64; 3];

/// How far off its plane a node may lie, as a share of the bar's largest dimension: rounding in
/// coordinates that were typed, converted or placed on CAD faces.
const FLAT: f64 = 1e-6; // unit-factors: a relative tolerance, not a conversion

/// A straight bar of constant rectangular section.
#[derive(Debug, Clone)]
pub(crate) struct Prism {
    /// The unit vector from the root to the end.
    pub axis: V,
    pub length: f64,
    /// The section's two side lengths.
    pub sides: [f64; 2],
    pub area: f64,
    pub root_nodes: BTreeSet<u32>,
    pub end_nodes: BTreeSet<u32>,
    pub end_faces: BTreeSet<ElementFace>,
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: V) -> Option<V> {
    let n = dot(a, a).sqrt();
    (n > 0.0 && n.is_finite()).then(|| a.map(|c| c / n))
}

/// A free face: where its nodes are and its area vector (outward).
struct Free {
    face: ElementFace,
    nodes: Vec<u32>,
    points: Vec<V>,
    area: V,
}

/// The area vector of a flat ring of corners, by their order (a face's are outward).
fn ring_area(ring: &[V]) -> V {
    let mut area = [0.0; 3];
    if let Some(&p0) = ring.first() {
        for (a, b) in ring.iter().zip(ring.iter().skip(1)) {
            let c = cross(sub(*a, p0), sub(*b, p0));
            area = [area[0] + 0.5 * c[0], area[1] + 0.5 * c[1], area[2] + 0.5 * c[2]];
        }
    }
    area
}

/// The faces only one element has.
fn free_faces(m: &Model) -> Result<Vec<Free>, String> {
    // By the sorted nodes, midside ones too: the first element's face and how many elements have it.
    let mut seen: BTreeMap<Vec<u32>, (Free, u32)> = BTreeMap::new();
    for (&element, e) in m.elements() {
        if e.kind.dimension() != 3 {
            return Err(format!("element {element} is a {}: the bar must be solid elements only", e.kind.name()));
        }
        for face in (1u8..).take(e.kind.faces().len()) {
            let face = ElementFace { element, face };
            let nodes = m.face_nodes(face).ok_or_else(|| format!("element {element} has no face {}", face.face))?;
            let points: Vec<V> = nodes.iter().filter_map(|n| m.node(*n)).map(|n| n.xyz).collect();
            let corners = if e.kind.is_quadratic() { nodes.len() / 2 } else { nodes.len() };
            let area = ring_area(points.get(..corners).unwrap_or_default());
            let mut key = nodes.clone();
            key.sort_unstable();
            let (first, count) = seen.entry(key).or_insert_with(|| (Free { face, nodes, points, area }, 0));
            *count += 1;
            // The elements of an inner face lie on its two sides, so that it faces out of each the other way.
            if *count == 2 && dot(first.area, area) > 0.0 {
                return Err(format!(
                    "elements {} and {element} lie on the same side of the face they share: the mesh overlaps, or an element is inside out",
                    first.face.element
                ));
            }
        }
    }
    // A face shared by three or more elements is an overlap, which the boundary cannot tell apart.
    if let Some((f, _)) = seen.values().find(|(_, count)| *count > 2) {
        return Err(format!("a face of element {} is shared by more than two elements: the mesh overlaps", f.face.element));
    }
    Ok(seen.into_values().filter(|(_, count)| *count == 1).map(|(f, _)| f).collect())
}

/// The free faces of a set: those it lists, or those whose nodes it all holds.
fn faces_of<'a>(free: &'a [Free], name: &str, set: &ResolvedSet) -> Result<Vec<&'a Free>, String> {
    let listed: BTreeSet<ElementFace> = set.faces.iter().copied().collect();
    let picked: Vec<&Free> = if listed.is_empty() {
        free.iter().filter(|f| f.nodes.iter().all(|n| set.nodes.binary_search(n).is_ok())).collect()
    } else {
        free.iter().filter(|f| listed.contains(&f.face)).collect()
    };
    if picked.is_empty() {
        return Err(format!("set `{name}` holds no face on the surface of the mesh"));
    }
    if picked.len() < listed.len() {
        return Err(format!("set `{name}` has element faces inside the mesh"));
    }
    Ok(picked)
}

fn normal(faces: &[&Free]) -> Option<V> {
    unit(faces.iter().fold([0.0; 3], |s, f| [s[0] + f.area[0], s[1] + f.area[1], s[2] + f.area[2]]))
}

/// A rectangular block: the lengths of its sides and every free face of its elements.
pub(crate) struct Block {
    pub sides: [f64; 3],
    pub surface: BTreeSet<ElementFace>,
}

/// The one rectangular block the mesh is, however it is turned, or why it is not one.
pub(crate) fn block(m: &Model) -> Result<Block, String> {
    let free = free_faces(m)?;
    let axis = free.iter().find_map(|f| unit(f.area)).ok_or("there is no mesh")?;
    let heights = |f: &Free| f.points.iter().map(|p| dot(*p, axis)).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)));
    let (low, high) = free.iter().map(heights).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (a, b)| (lo.min(a), hi.max(b)));
    // The faces lying in the plane at one end of that axis.
    let side = |upper: bool| {
        let (at, tolerance) = (if upper { high } else { low }, FLAT * (high - low));
        let faces = free.iter().filter(|f| {
            let (a, b) = heights(f);
            (a - at).abs() <= tolerance && (b - at).abs() <= tolerance
        });
        ResolvedSet { faces: faces.map(|f| f.face).collect(), ..ResolvedSet::default() }
    };
    let bar = measure(m, ("one side", &side(false)), ("the opposite side", &side(true)))
        .map_err(|why| format!("the mesh is not one rectangular block: {why}"))?;
    let [a, b] = bar.sides;
    Ok(Block { sides: [bar.length, a, b], surface: free.iter().map(|f| f.face).collect() })
}

/// The bar whose root is set `root` and whose end is set `end`, or why the mesh is not one.
pub(crate) fn measure(m: &Model, (root, root_set): (&str, &ResolvedSet), (end, end_set): (&str, &ResolvedSet)) -> Result<Prism, String> {
    if m.elements().is_empty() {
        return Err("there is no mesh".into());
    }
    let free = free_faces(m)?;
    let (roots, ends) = (faces_of(&free, root, root_set)?, faces_of(&free, end, end_set)?);
    let axis = normal(&ends).ok_or_else(|| format!("set `{end}` is not one flat face"))?;
    // The span of the surface along a direction.
    let span = |d: V| -> (f64, f64) {
        free.iter().flat_map(|f| &f.points).map(|p| dot(*p, d)).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)))
    };
    let side = free
        .iter()
        .filter_map(|f| unit(f.area))
        .find(|n| dot(*n, axis).abs() < 0.5)
        .and_then(|n| {
            let along = dot(n, axis);
            unit([n[0] - along * axis[0], n[1] - along * axis[1], n[2] - along * axis[2]])
        })
        .ok_or("the mesh has no side faces along the axis")?;
    let directions = [axis, side, cross(axis, side)];
    let spans = directions.map(span);
    let [length, a, b] = spans.map(|(lo, hi)| hi - lo);
    let tolerance = FLAT * length.max(a).max(b);
    if ![length, a, b].iter().all(|v| v.is_finite() && *v > tolerance) {
        return Err("the mesh has no thickness in one direction".into());
    }
    let on = |f: &Free, d: V, at: f64| f.points.iter().all(|p| (dot(*p, d) - at).abs() <= tolerance);
    for (name, faces, at) in [(root, &roots, spans[0].0), (end, &ends, spans[0].1)] {
        if !faces.iter().all(|f| on(f, axis, at)) {
            return Err(format!("set `{name}` is not a flat end across the axis"));
        }
        let whole = free.iter().filter(|f| on(f, axis, at)).count();
        if whole != faces.len() {
            return Err(format!("set `{name}` covers {} of the {whole} element faces of its end, not all of it", faces.len()));
        }
    }
    let planes: Vec<(V, f64)> = directions.iter().zip(spans).flat_map(|(d, (lo, hi))| [(*d, lo), (*d, hi)]).collect();
    if let Some(off) = free.iter().find(|f| !planes.iter().any(|(d, at)| on(f, *d, *at))) {
        return Err(format!(
            "face {} of element {} is on the surface but not on a side of one rectangular bar (a hole, notch, taper, curved side or crack in the mesh)",
            off.face.face, off.face.element
        ));
    }
    // Bodies lying in each other, unmerged, have such a surface twice.
    let covered: f64 = ends.iter().map(|f| dot(f.area, f.area).sqrt()).sum();
    if (covered - a * b).abs() > 10.0 * FLAT * a * b {
        return Err(format!("the element faces of set `{end}` do not cover its end exactly once (bodies that overlap, or a repeated mesh)"));
    }
    let nodes = |faces: &[&Free]| faces.iter().flat_map(|f| f.nodes.iter().copied()).collect();
    Ok(Prism {
        axis,
        length,
        sides: [a, b],
        area: a * b,
        root_nodes: nodes(&roots),
        end_nodes: nodes(&ends),
        end_faces: ends.iter().map(|f| f.face).collect(),
    })
}
