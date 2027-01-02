//! Second-order elements from the first-order ones of a finished mesh: a node on the middle of
//! every edge, shared by the elements around it, so tet4 become tet10, hex8 hex20, pyramid5
//! pyramid13, tri3 tri6 and quad4 quad8. Elements keep their labels, and as both orders number
//! faces and edges alike, everything that names an element or a face of it keeps its meaning.
//!
//! [`elevate`] puts each node on its edge's chord, which leaves the shape of every element as it
//! was. [`curve`] then moves the nodes the caller gives a place on the geometry, so a curved
//! boundary is represented to second order. A curved edge can fold an element, so every element a
//! moved node touches is checked by a proof that its Jacobian is positive all over
//! ([`crate::quality::element_validity`] for solids; the Bernstein coefficients of
//! [`crate::shell`]'s second-order meshes for surface elements), and the curved edges of one that
//! fails back off towards their chords, half, a quarter, then all of the way ([`BACK_OFF`], as the
//! tetrahedral mesher's do). Each edge backs off at most that many times, so the loop ends.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{ElementKind, MAX_LABEL, Model, Set};
use fieldcraft_parallel as parallel;

use crate::quality::{Validity, element_validity};
use crate::shell::{quad8_positive, tri6_positive};
use crate::vec3::{add, dist, mid, scale, sub};
use crate::{Error, Result};

type P = [f64; 3];

/// The shares of the way from the chord to the geometry a node backs off to, one after the other.
const BACK_OFF: [f64; 3] = [0.5, 0.25, 0.0];
/// How far from the chord's middle a place on the geometry may be, in edge lengths: a half
/// circle's middle. Further off, it is another part of the geometry.
const MAX_SAGITTA: f64 = 0.5;
/// Elements per block of the parallel checks.
const GRAIN: usize = 256;

/// The second-order kind on the same corners; `None` for kinds without one here.
pub fn second_order_kind(kind: ElementKind) -> Option<ElementKind> {
    Some(match kind {
        ElementKind::Tri3 => ElementKind::Tri6,
        ElementKind::Quad4 => ElementKind::Quad8,
        ElementKind::Tet4 => ElementKind::Tet10,
        ElementKind::Pyramid5 => ElementKind::Pyramid13,
        ElementKind::Hex8 => ElementKind::Hex20,
        _ => return None,
    })
}

/// What [`elevate`] did.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Elevated {
    /// Elements made second-order.
    pub elements: BTreeSet<u32>,
    /// Each new node and the two corners it is between.
    pub nodes: BTreeMap<u32, [u32; 2]>,
    /// Nodes added to each set that lists nodes.
    pub sets: BTreeMap<String, usize>,
    /// First-order line elements along edges that got a middle node, which they do not hold.
    pub lines: usize,
}

fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// The corners of an element's edges, in the order of its middle nodes, and those nodes.
fn edges(kind: ElementKind, nodes: &[u32]) -> Vec<((u32, u32), Option<u32>)> {
    kind.edges()
        .iter()
        .filter_map(|e| {
            let at = |k: usize| e.get(k).and_then(|i| nodes.get(*i)).copied();
            Some((key(at(0)?, at(1)?), at(2)))
        })
        .collect()
}

/// Make `elements` second-order, their new nodes on the chords. Elements that already are, and
/// line elements, stay as they are. A set that lists both ends of an edge lists its middle too.
/// Refused for a wedge, which has no second-order kind, and where a first-order element outside
/// `elements` shares an edge with one inside, whose middle node it could not hold. Refused too where the
/// middle nodes an element takes from its second-order neighbours lie so far off its edges that they would fold it.
/// The model is unchanged when it is refused.
pub fn elevate(model: &mut Model, elements: &BTreeSet<u32>) -> Result<Elevated> {
    let mut out = Elevated::default();
    let mut kinds = BTreeMap::new();
    for &label in elements {
        let e = model.element(label).ok_or_else(|| Error::Invalid(format!("no element {label}")))?;
        if e.kind.dimension() < 2 || e.kind.is_quadratic() {
            continue;
        }
        let kind = second_order_kind(e.kind)
            .ok_or_else(|| Error::Unsupported(format!("second-order {} elements (element {label}): the model has no such kind", e.kind.name())))?;
        kinds.insert(label, kind);
    }
    // The middle node of every edge that has one, or gets one (0 until it is made).
    let mut middle: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for e in model.elements().values() {
        for (edge, node) in edges(e.kind, &e.nodes) {
            if let Some(n) = node {
                middle.insert(edge, n);
            }
        }
    }
    let mut next = model.last_node_label();
    let mut made: Vec<(u32, [u32; 2])> = Vec::new();
    for label in kinds.keys() {
        let Some(e) = model.element(*label) else { continue };
        for (edge, _) in edges(e.kind, &e.nodes) {
            if let std::collections::btree_map::Entry::Vacant(v) = middle.entry(edge) {
                next =
                    next.checked_add(1).filter(|n| *n <= MAX_LABEL).ok_or_else(|| Error::Limit(format!("no node labels left up to {MAX_LABEL}")))?;
                v.insert(next);
                made.push((next, [edge.0, edge.1]));
            }
        }
    }
    // Every edge of the elements being made second-order, reused middles included.
    let elevated: BTreeSet<(u32, u32)> =
        kinds.keys().filter_map(|label| model.element(*label)).flat_map(|e| edges(e.kind, &e.nodes).into_iter().map(|(edge, _)| edge)).collect();
    for (label, e) in model.elements() {
        if e.kind.is_quadratic() || kinds.contains_key(label) {
            continue;
        }
        if let Some((edge, _)) = edges(e.kind, &e.nodes).into_iter().find(|(edge, _)| elevated.contains(edge)) {
            if e.kind.dimension() < 2 {
                out.lines += 1;
                continue;
            }
            return Err(Error::Invalid(format!(
                "element {label} ({}) stays first-order but shares the edge of nodes {} and {} with one that would not: the mesh would no longer join there",
                e.kind.name(),
                edge.0,
                edge.1
            )));
        }
    }

    // An element that takes a curved neighbour's middle node bends with it, which may fold it.
    for (&label, &kind) in &kinds {
        let Some(e) = model.element(label) else { continue };
        let corners: Vec<P> = e.nodes.iter().filter_map(|n| model.node(*n)).map(|n| n.xyz).collect();
        let (mut straight, mut bent) = (corners.clone(), corners);
        for (edge, _) in edges(e.kind, &e.nodes) {
            let (Some(a), Some(b)) = (model.node(edge.0), model.node(edge.1)) else { continue };
            let chord = mid(a.xyz, b.xyz);
            straight.push(chord);
            // A node still to be made is not in the model yet, and goes on the chord.
            bent.push(middle.get(&edge).and_then(|n| model.node(*n)).map_or(chord, |n| n.xyz));
        }
        if bent != straight && !valid(kind, &bent)? && valid(kind, &straight)? {
            return Err(Error::Invalid(format!(
                "element {label} ({}) would fold: the middle nodes of the second-order elements beside it lie too far off its edges",
                e.kind.name()
            )));
        }
    }

    for (label, [a, b]) in &made {
        let at = |n: u32| model.node(n).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("no node {n}")));
        let x = mid(at(*a)?, at(*b)?);
        model.set_node(*label, x)?;
        out.nodes.insert(*label, [*a, *b]);
    }
    for (&label, &kind) in &kinds {
        let Some(e) = model.element(label) else { continue };
        let mut nodes = e.nodes.clone();
        for (edge, _) in edges(e.kind, &e.nodes) {
            nodes.push(middle.get(&edge).copied().ok_or_else(|| Error::Failed(format!("element {label}: an edge without its middle node")))?);
        }
        // The new kind numbers its faces and edges as the old one: the tags stay right.
        let tags = model.classification().elements().get(&label).cloned();
        model.set_element(label, kind, nodes)?;
        if let Some(t) = tags {
            if let Some(region) = t.region {
                model.tag_element(label, region)?;
            }
            for (face, tag) in t.faces {
                model.tag_element_face(label, face, tag)?;
            }
            for (edge, tag) in t.edges {
                model.tag_element_edge(label, edge, tag)?;
            }
        }
        out.elements.insert(label);
    }

    let grown: Vec<(String, Set, usize)> = model
        .sets()
        .iter()
        .filter(|(_, set)| set.nodes.len() > 1)
        .filter_map(|(name, set)| {
            let listed: BTreeSet<u32> = set.nodes.iter().copied().collect();
            let more: Vec<u32> = elevated
                .iter()
                .filter(|(a, b)| listed.contains(a) && listed.contains(b))
                .filter_map(|edge| middle.get(edge).copied())
                .filter(|n| !listed.contains(n))
                .collect();
            let count = more.len();
            let mut set = set.clone();
            set.nodes.extend(more);
            (count > 0).then(|| (name.clone(), set, count))
        })
        .collect();
    for (name, set, count) in grown {
        model.replace_set(&name, set)?;
        out.sets.insert(name, count);
    }
    Ok(out)
}

/// What [`curve`] did with the nodes that have a place on the geometry.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Curved {
    /// On the geometry.
    pub placed: usize,
    /// Backed off part or all of the way to the chord, to keep an element valid.
    pub backed_off: usize,
    /// Left on the chord: their place was too far from it to be this edge's.
    pub refused: usize,
}

/// A node on its way from the chord's middle to the geometry.
struct Moved {
    chord: P,
    place: P,
    /// How many times it backed off.
    backed: usize,
}

/// Whether the element is proven valid; a kind with no proof here passes.
fn valid(kind: ElementKind, x: &[P]) -> Result<bool> {
    Ok(match kind {
        ElementKind::Tri6 => <&[P; 6]>::try_from(x).is_ok_and(tri6_positive),
        ElementKind::Quad8 => <&[P; 8]>::try_from(x).is_ok_and(quad8_positive),
        k if k.dimension() == 3 => element_validity(k, x)?.validity == Validity::Valid,
        _ => true,
    })
}

/// Move the middle nodes `nodes` ([`Elevated::nodes`]) to their `places` on the geometry, as far
/// as every element around them stays valid (the module docs).
pub fn curve(model: &mut Model, nodes: &BTreeMap<u32, [u32; 2]>, places: &BTreeMap<u32, P>) -> Result<Curved> {
    let mut out = Curved::default();
    let mut moved: BTreeMap<u32, Moved> = BTreeMap::new();
    for (&node, &place) in places {
        let Some(&[a, b]) = nodes.get(&node) else { continue };
        let (Some(a), Some(b)) = (model.node(a).map(|n| n.xyz), model.node(b).map(|n| n.xyz)) else { continue };
        let chord = mid(a, b);
        let off = dist(chord, place);
        // A place that is not a number is no nearer than one too far.
        if !(off <= MAX_SAGITTA * dist(a, b)) {
            out.refused += 1;
            continue;
        }
        model.set_node(node, place)?;
        moved.insert(node, Moved { chord, place, backed: 0 });
    }
    let mut around: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (&label, e) in model.elements() {
        if e.kind.dimension() >= 2 {
            for n in e.nodes.iter().skip(e.kind.corner_count()).filter(|n| moved.contains_key(n)) {
                around.entry(*n).or_default().push(label);
            }
        }
    }
    let mut check: BTreeSet<u32> = around.values().flatten().copied().collect();
    for _ in 0..=BACK_OFF.len() * moved.len() {
        fieldcraft_model::progress::check()?;
        let list: Vec<u32> = check.iter().copied().collect();
        let shared = &*model;
        let found = parallel::map_grained(list.len(), GRAIN, |i| -> Result<bool> {
            let Some(e) = list.get(i).and_then(|l| shared.element(*l)) else { return Ok(true) };
            let x: Vec<P> = e.nodes.iter().filter_map(|n| shared.node(*n)).map(|n| n.xyz).collect();
            valid(e.kind, &x)
        });
        let mut back: BTreeSet<u32> = BTreeSet::new();
        for (label, ok) in list.iter().zip(found) {
            if !ok? && let Some(e) = model.element(*label) {
                back.extend(e.nodes.iter().skip(e.kind.corner_count()).filter(|n| moved.get(n).is_some_and(|m| m.backed < BACK_OFF.len())));
            }
        }
        if back.is_empty() {
            break;
        }
        check.clear();
        for node in back {
            let Some(m) = moved.get_mut(&node) else { continue };
            let Some(&share) = BACK_OFF.get(m.backed) else { continue };
            m.backed += 1;
            let x = if share > 0.0 { add(m.chord, scale(sub(m.place, m.chord), share)) } else { m.chord };
            model.set_node(node, x)?;
            check.extend(around.get(&node).into_iter().flatten());
        }
    }
    out.backed_off = moved.values().filter(|m| m.backed > 0).count();
    out.placed = moved.len() - out.backed_off;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quality::jacobian::{HEX_CORNERS, HEX_EDGES, TET_EDGES};
    use fieldcraft_model::{Entity, GeometryRef};

    fn model(nodes: &[P], elements: &[(ElementKind, &[u32])]) -> Model {
        let mut m = Model::default();
        for (i, x) in nodes.iter().enumerate() {
            m.set_node(i as u32 + 1, *x).unwrap();
        }
        for (i, (kind, n)) in elements.iter().enumerate() {
            m.set_element(i as u32 + 1, *kind, n.to_vec()).unwrap();
        }
        m
    }

    fn all(m: &Model) -> BTreeSet<u32> {
        m.elements().keys().copied().collect()
    }

    /// [`elevate`] every element.
    fn whole(m: &mut Model) -> Result<Elevated> {
        let elements = all(m);
        elevate(m, &elements)
    }

    fn cube() -> Vec<P> {
        HEX_CORNERS.iter().map(|c| c.map(|v| v as f64)).collect()
    }

    const TET: [P; 4] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    #[test]
    fn middle_nodes_follow_the_kinds_order() {
        for (kind, corners, pairs) in [(ElementKind::Tet4, TET.to_vec(), TET_EDGES.to_vec()), (ElementKind::Hex8, cube(), HEX_EDGES.to_vec())] {
            let labels: Vec<u32> = (1..=corners.len() as u32).collect();
            let mut m = model(&corners, &[(kind, &labels)]);
            let r = whole(&mut m).unwrap();
            assert_eq!((r.elements.len(), r.nodes.len()), (1, pairs.len()));
            let e = m.element(1).unwrap();
            assert_eq!(Some(e.kind), second_order_kind(kind));
            for (n, (a, b)) in e.nodes[corners.len()..].iter().zip(pairs) {
                assert_eq!(m.node(*n).unwrap().xyz, mid(corners[a], corners[b]));
            }
        }
    }

    /// Every kind numbers its faces and edges over the same corners in both orders.
    #[test]
    fn faces_and_edges_keep_their_numbers() {
        for kind in [ElementKind::Tri3, ElementKind::Quad4, ElementKind::Tet4, ElementKind::Pyramid5, ElementKind::Hex8] {
            let second = second_order_kind(kind).unwrap();
            assert_eq!(second.corner_count(), kind.node_count());
            assert_eq!(second.node_count(), kind.node_count() + kind.edges().len());
            for (a, b) in kind.faces().iter().zip(second.faces()) {
                assert_eq!(**a, b[..a.len()], "{kind:?}");
            }
            for (i, (a, b)) in kind.edges().iter().zip(second.edges()).enumerate() {
                assert_eq!((a[0], a[1], kind.node_count() + i), (b[0], b[1], b[2]), "{kind:?}");
            }
        }
    }

    /// Two hexahedra share the middle nodes of their common face; tags and sets follow.
    #[test]
    fn neighbours_share_and_tags_and_sets_follow() {
        let mut x = cube();
        x.extend([[2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [2.0, 0.0, 1.0], [2.0, 1.0, 1.0]]);
        let mut m = model(&x, &[(ElementKind::Hex8, &[1, 2, 3, 4, 5, 6, 7, 8]), (ElementKind::Hex8, &[2, 9, 10, 3, 6, 11, 12, 7])]);
        let body = m.geometry_tag(&GeometryRef::body("Bar").unwrap()).unwrap();
        let end = m.geometry_tag(&GeometryRef::face("Bar", "F1").unwrap()).unwrap();
        let rim = m.geometry_tag(&GeometryRef::new("Bar", Entity::Edge("E1".into())).unwrap()).unwrap();
        m.tag_element(1, body).unwrap();
        m.tag_element_face(1, 6, end).unwrap();
        m.tag_element_edge(1, 4, rim).unwrap();
        m.add_set("end", Set { nodes: vec![1, 4, 5, 8], ..Set::default() }).unwrap();
        m.add_set("corner", Set { nodes: vec![1], ..Set::default() }).unwrap();
        let r = whole(&mut m).unwrap();
        assert_eq!(r.nodes.len(), 20);
        let t = &m.classification().elements()[&1];
        assert_eq!((t.region, t.faces.get(&6), t.edges.get(&4)), (Some(body), Some(&end), Some(&rim)));
        assert_eq!(r.sets, BTreeMap::from([("end".to_string(), 4)]));
        for n in &m.set("end").unwrap().nodes {
            assert_eq!(m.node(*n).unwrap().xyz[0], 0.0);
        }
        // Once done, nothing is left to do.
        let before = m.clone();
        assert_eq!(whole(&mut m).unwrap(), Elevated::default());
        assert_eq!(m, before);
    }

    #[test]
    fn a_mesh_that_would_come_apart_is_refused() {
        let mut x = TET.to_vec();
        x.push([1.0, 1.0, 1.0]);
        let mut m = model(&x, &[(ElementKind::Tet4, &[1, 2, 3, 4]), (ElementKind::Tet4, &[2, 5, 3, 4]), (ElementKind::Beam2, &[1, 2])]);
        let before = m.clone();
        let e = elevate(&mut m, &BTreeSet::from([1])).unwrap_err().to_string();
        assert!(e.contains("element 2"), "{e}");
        assert_eq!(m, before);
        // Beside a second-order element the middle nodes are its own.
        let mut one = model(&TET, &[(ElementKind::Tet4, &[1, 2, 3, 4])]);
        whole(&mut one).unwrap();
        one.set_node(20, [1.0, 1.0, 1.0]).unwrap();
        one.set_element(2, ElementKind::Tet4, vec![2, 20, 3, 4]).unwrap();
        assert_eq!(elevate(&mut one, &BTreeSet::from([2])).unwrap().nodes.len(), 3);
        // The beam keeps its two nodes, and is counted.
        assert_eq!(whole(&mut m).unwrap().lines, 1);
        assert!(elevate(&mut m, &BTreeSet::from([99])).is_err());

        let wedge = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]];
        let mut m = model(&wedge, &[(ElementKind::Wedge6, &[1, 2, 3, 4, 5, 6])]);
        assert!(matches!(whole(&mut m), Err(Error::Unsupported(_))));
    }

    /// A tetrahedron beside a second-order one takes the middle nodes of their common face. One of them pushed into it is
    /// as [`curve`]'s: det J = 1 − 4hλ₂ of the edge, so it folds from h = ¼ on, and is refused with the model as it was.
    #[test]
    fn a_neighbour_s_curved_edge_must_not_fold_an_element() {
        for (h, folds) in [(0.2, false), (0.4, true)] {
            // The neighbour is under the face z = 0 of TET, its edge 1–2 bent towards node 3.
            let mut x = TET.to_vec();
            x.push([0.0, 0.0, -1.0]);
            let mut m = model(&x, &[(ElementKind::Tet4, &[1, 3, 2, 5])]);
            let r = whole(&mut m).unwrap();
            let node = *r.nodes.iter().find(|(_, ends)| **ends == [1, 2]).unwrap().0;
            m.set_node(node, [0.5, h, 0.0]).unwrap();
            m.set_element(2, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
            let before = m.clone();
            let done = elevate(&mut m, &BTreeSet::from([2]));
            if folds {
                let e = done.unwrap_err().to_string();
                assert!(e.contains("element 2") && e.contains("fold"), "{e}");
                assert_eq!(m, before);
            } else {
                // The face's three middle nodes are the neighbour's.
                assert_eq!(done.unwrap().nodes.len(), 3);
                assert!(m.element(2).unwrap().nodes.contains(&node));
            }
        }
    }

    /// The middle of the tetrahedron's first edge pushed `h` into it: det J = 1 − 4hλ₂, so it stays
    /// when h < ¼ and backs off by halves when not.
    #[test]
    fn a_node_goes_as_far_as_its_elements_stay_valid() {
        for (h, y, want) in [(0.2, 0.2, (1, 0, 0)), (0.4, 0.2, (0, 1, 0)), (0.7, 0.0, (0, 0, 1)), (f64::NAN, 0.0, (0, 0, 1))] {
            let mut m = model(&TET, &[(ElementKind::Tet4, &[1, 2, 3, 4])]);
            let r = whole(&mut m).unwrap();
            let node = *r.nodes.iter().find(|(_, ends)| **ends == [1, 2]).unwrap().0;
            let c = curve(&mut m, &r.nodes, &BTreeMap::from([(node, [0.5, h, 0.0])])).unwrap();
            assert_eq!((c.placed, c.backed_off, c.refused), want, "{h}");
            assert_eq!(m.node(node).unwrap().xyz, [0.5, y, 0.0], "{h}");
        }
        // A triangle in space is checked as well: the same edge, folded over its middle.
        let mut m = model(&TET, &[(ElementKind::Tri3, &[1, 2, 3])]);
        let r = whole(&mut m).unwrap();
        let node = *r.nodes.iter().find(|(_, ends)| **ends == [1, 2]).unwrap().0;
        let c = curve(&mut m, &r.nodes, &BTreeMap::from([(node, [0.5, 0.45, 0.0])])).unwrap();
        assert_eq!((c.placed, c.backed_off), (0, 1));
        let y = m.node(node).unwrap().xyz[1];
        assert!(y > 0.0 && y < 0.25, "{y}");
    }
}
