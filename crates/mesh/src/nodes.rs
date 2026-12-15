//! Node tools on a model's mesh: merging coincident nodes ([`merge_plan`]), finding what was
//! not merged or does not join ([`duplicates`]), and a node order of small bandwidth for
//! renumbering ([`reverse_cuthill_mckee`]).
//!
//! The bandwidth order is reverse Cuthill–McKee: E. Cuthill, J. McKee, *Reducing the bandwidth
//! of sparse symmetric matrices*, Proc. 24th ACM National Conference, 1969, pp. 157–172, with
//! the reversal of A. George (1971) and each component started from a pseudo-peripheral node
//! found by repeated breadth-first level structures (A. George, J. W. H. Liu, *An implementation
//! of a pseudoperipheral node finder*, ACM TOMS 5(3):284–295, 1979).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use fieldcraft_model::{ElementFace, ElementKind, Model};

use crate::Result;
use crate::join::coincident_nodes;
use crate::vec3::dist;

/// Which node of a coincident group survives a merge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Keep {
    #[default]
    Lowest,
    Highest,
}

/// A merge that was not made: it would put two nodes of `element` on one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Refused {
    pub node: u32,
    pub survivor: u32,
    pub element: u32,
}

/// The nodes to merge, each into its survivor, and the merges left out.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MergePlan {
    pub map: BTreeMap<u32, u32>,
    pub refused: Vec<Refused>,
}

/// Which nodes among `candidates` (every node when `None`) merge within `tol`, the survivor of
/// each group chosen by `keep`. A merge that would put two nodes of one element together (the
/// element would collapse) is left out and listed, so the rest still merge; the plan is then
/// safe for [`Model::merge_nodes`].
pub fn merge_plan(model: &Model, candidates: Option<&BTreeSet<u32>>, tol: f64, keep: Keep) -> Result<MergePlan> {
    let mut map = crate::join::coincident_nodes_from(model, candidates, tol, keep == Keep::Highest)?;
    let mut refused = Vec::new();
    // Drop merges that would collapse an element until none does (each pass removes at least
    // one, so this ends).
    loop {
        let mut drop: Vec<Refused> = Vec::new();
        for (&label, e) in model.elements() {
            let mut seen: BTreeMap<u32, u32> = BTreeMap::new();
            for &n in &e.nodes {
                let to = map.get(&n).copied().unwrap_or(n);
                if let Some(&first) = seen.get(&to) {
                    // `n` and `first` would both become `to`: keep whichever of them is `to`.
                    let node = if map.contains_key(&n) { n } else { first };
                    drop.push(Refused { node, survivor: to, element: label });
                } else {
                    seen.insert(to, n);
                }
            }
        }
        if drop.is_empty() {
            break;
        }
        for r in drop {
            if map.remove(&r.node).is_some() {
                refused.push(r);
            }
        }
    }
    refused.sort_by_key(|r| (r.node, r.element));
    Ok(MergePlan { map, refused })
}

/// What [`duplicates`] found.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Duplicates {
    /// Nodes within the distance of an earlier one: (node, the one it lies on, distance).
    pub coincident: Vec<(u32, u32, f64)>,
    /// Groups of elements on the same nodes.
    pub elements: Vec<Vec<u32>>,
    /// Faces of solid elements that no other element shares (the skin, cracks included).
    pub free_faces: usize,
    /// Free faces lying on another free face that faces them: cracks between parts that touch
    /// without sharing nodes, whether their nodes coincide (within the distance) or the two meshes
    /// do not match at all.
    pub cracks: Vec<ElementFace>,
    /// Edges of the skin (free faces of solids, and 2D and shell elements) on only one of its
    /// facets: the border of an open surface or a crack.
    pub free_edges: Vec<[u32; 2]>,
    /// Of [`Duplicates::free_edges`], those on 2D and shell elements: the borders of a surface
    /// mesh, its outline and any slot or hole left open inside it.
    pub shell_free_edges: usize,
    /// Free faces on a tie's main or secondary set: joined by the tie, so not cracks.
    pub tied: usize,
}

/// Coincident nodes not merged, duplicate elements, and free faces and edges.
pub fn duplicates(model: &Model, tol: f64) -> Result<Duplicates> {
    let xyz = |l: u32| model.node(l).map(|n| n.xyz);
    let coincident: Vec<(u32, u32, f64)> =
        coincident_nodes(model, None, tol)?.into_iter().map(|(a, b)| (a, b, xyz(a).zip(xyz(b)).map_or(0.0, |(p, q)| dist(p, q)))).collect();
    // Elements on the same node set.
    let mut by_nodes: BTreeMap<Vec<u32>, Vec<u32>> = BTreeMap::new();
    for (&label, e) in model.elements() {
        let mut k = e.nodes.clone();
        k.sort_unstable();
        by_nodes.entry(k).or_default().push(label);
    }
    let elements: Vec<Vec<u32>> = by_nodes.into_values().filter(|g| g.len() > 1).collect();
    // Free faces of solids, by sorted corners.
    let mut faces: BTreeMap<Vec<u32>, (usize, ElementFace)> = BTreeMap::new();
    let mut facets: Vec<Vec<u32>> = Vec::new();
    for (&label, e) in model.elements() {
        match e.kind.dimension() {
            3 => {
                for (k, local) in e.kind.faces().iter().enumerate() {
                    let corners = corner_cycle(e.kind, &e.nodes, local);
                    let mut key = corners.clone();
                    key.sort_unstable();
                    let face = ElementFace { element: label, face: u8::try_from(k + 1).unwrap_or(u8::MAX) };
                    faces.entry(key).and_modify(|x| x.0 += 1).or_insert((1, face));
                }
            }
            2 => facets.push(corner_cycle(e.kind, &e.nodes, &(0..e.kind.corner_count()).collect::<Vec<_>>())),
            _ => {}
        }
    }
    let free: Vec<(Vec<u32>, ElementFace)> = faces.into_iter().filter(|(_, (n, _))| *n == 1).map(|(k, (_, f))| (k, f)).collect();
    // Cracks: a free face whose corners lie on another free face's corners.
    let mut cracks = Vec::new();
    if !coincident.is_empty() {
        let survivor: BTreeMap<u32, u32> = coincident.iter().map(|&(a, b, _)| (a, b)).collect();
        let mut by_position: BTreeMap<Vec<u32>, Vec<ElementFace>> = BTreeMap::new();
        for (k, f) in &free {
            let mut key: Vec<u32> = k.iter().map(|n| survivor.get(n).copied().unwrap_or(*n)).collect();
            key.sort_unstable();
            by_position.entry(key).or_default().push(*f);
        }
        cracks = by_position.into_values().filter(|g| g.len() > 1).flatten().collect();
    }
    cracks.extend(facing_free_faces(model, &free));
    cracks.sort_unstable();
    cracks.dedup();
    // Faces a tie joins are declared, not cracks.
    let tied: BTreeSet<ElementFace> =
        model.ties().values().flat_map(|t| [&t.main, &t.secondary]).filter_map(|set| model.resolve_set_partial(set)).flat_map(|r| r.faces).collect();
    let on_ties = free.iter().filter(|(_, f)| tied.contains(f)).count();
    cracks.retain(|f| !tied.contains(f));
    let shell_facets = facets.len();
    for (_, f) in &free {
        if let Some(e) = model.element(f.element)
            && let Some(local) = e.kind.faces().get(usize::from(f.face) - 1)
        {
            facets.push(corner_cycle(e.kind, &e.nodes, local));
        }
    }
    // Each edge's uses, and whether one of them is a 2D or shell element's.
    let mut edge_count: BTreeMap<[u32; 2], (usize, bool)> = BTreeMap::new();
    for (k, cycle) in facets.iter().enumerate() {
        for (i, &a) in cycle.iter().enumerate() {
            let b = cycle.get((i + 1) % cycle.len()).copied().unwrap_or(a);
            let e = edge_count.entry([a.min(b), a.max(b)]).or_default();
            e.0 += 1;
            e.1 |= k < shell_facets;
        }
    }
    let shell_free_edges = edge_count.values().filter(|(n, shell)| *n == 1 && *shell).count();
    let free_edges = edge_count.into_iter().filter(|(_, (n, _))| *n == 1).map(|(e, _)| e).collect();
    Ok(Duplicates { coincident, elements, free_faces: free.len(), cracks, free_edges, shell_free_edges, tied: on_ties })
}

/// The free faces (corner keys and faces) that lie on another free face facing them and sharing
/// none of its nodes: a face whose centre is within a third of its smallest altitude of the
/// other face, their normals opposed. Faces that share a node (across an edge or a corner of the
/// skin, a sharp wedge's two sides) are never cracks; one meshed apart on the other lies on it
/// within the chordal gap of the surfaces. A wall thinner than a third of its elements' altitude
/// would read as a crack.
fn facing_free_faces(model: &Model, free: &[(Vec<u32>, ElementFace)]) -> Vec<ElementFace> {
    struct Facet<'a> {
        face: ElementFace,
        /// Its corners, sorted.
        nodes: &'a [u32],
        tris: Vec<[[f64; 3]; 3]>,
        centre: [f64; 3],
        normal: [f64; 3],
        reach: f64,
        lo: [f64; 3],
        hi: [f64; 3],
    }
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let norm = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let mut facets: Vec<Facet> = Vec::with_capacity(free.len());
    for (nodes, f) in free {
        let Some(e) = model.element(f.element) else { continue };
        let Some(local) = e.kind.faces().get(usize::from(f.face).saturating_sub(1)) else { continue };
        let pts: Vec<[f64; 3]> = corner_cycle(e.kind, &e.nodes, local).iter().filter_map(|&n| model.node(n).map(|x| x.xyz)).collect();
        let [first, rest @ ..] = pts.as_slice() else { continue };
        let tris: Vec<[[f64; 3]; 3]> = rest.windows(2).map(|w| [*first, w[0], w[1]]).collect();
        if tris.is_empty() {
            continue;
        }
        let normal = tris.iter().fold([0.0; 3], |n, &[a, b, c]| {
            let x = cross(sub(b, a), sub(c, a));
            [n[0] + x[0], n[1] + x[1], n[2] + x[2]]
        });
        let centre = pts.iter().fold([0.0; 3], |c, p| [c[0] + p[0], c[1] + p[1], c[2] + p[2]]).map(|x| x / pts.len() as f64);
        let reach = tris
            .iter()
            .flat_map(|&[a, b, c]| {
                let area2 = norm(cross(sub(b, a), sub(c, a)));
                [(a, b), (b, c), (c, a)].map(|(p, q)| area2 / norm(sub(q, p)).max(f64::MIN_POSITIVE))
            })
            .fold(f64::INFINITY, f64::min)
            / 3.0;
        let lo = pts.iter().fold([f64::INFINITY; 3], |m, p| [m[0].min(p[0]), m[1].min(p[1]), m[2].min(p[2])]);
        let hi = pts.iter().fold([f64::NEG_INFINITY; 3], |m, p| [m[0].max(p[0]), m[1].max(p[1]), m[2].max(p[2])]);
        facets.push(Facet { face: *f, nodes, tris, centre, normal, reach, lo, hi });
    }
    // A grid of cells as large as the largest face, each face entered in the cells its box widened
    // by the largest reach meets, so a centre within reach of a face finds it in its own cell.
    let cell = facets.iter().map(|f| (0..3).map(|k| f.hi[k] - f.lo[k]).fold(0.0, f64::max)).fold(0.0, f64::max);
    let widen = facets.iter().map(|f| f.reach).filter(|r| r.is_finite()).fold(0.0, f64::max);
    if !(cell > 0.0 && cell.is_finite()) {
        return Vec::new();
    }
    let key = |p: [f64; 3]| p.map(|c| (c / cell).floor() as i64);
    let mut grid: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    for (i, f) in facets.iter().enumerate() {
        let (a, b) = (key(f.lo.map(|c| c - widen)), key(f.hi.map(|c| c + widen)));
        for x in a[0]..=b[0] {
            for y in a[1]..=b[1] {
                for z in a[2]..=b[2] {
                    grid.entry([x, y, z]).or_default().push(i);
                }
            }
        }
    }
    let mut out = Vec::new();
    for f in &facets {
        let on = grid.get(&key(f.centre)).into_iter().flatten().filter_map(|&j| facets.get(j)).any(|g| {
            g.face.element != f.face.element
                && !g.nodes.iter().any(|n| f.nodes.binary_search(n).is_ok())
                && (0..3).map(|k| f.normal[k] * g.normal[k]).sum::<f64>() < 0.0
                && g.tris.iter().any(|&[a, b, c]| {
                    let q = crate::tet::geometry::closest_on_triangle(f.centre, a, b, c);
                    norm(sub(q, f.centre)) < f.reach
                })
        });
        if on {
            out.push(f.face);
        }
    }
    out
}

/// The corner nodes of a face (local node numbers `local`, corners first) in order round it.
fn corner_cycle(kind: ElementKind, nodes: &[u32], local: &[usize]) -> Vec<u32> {
    let corners = kind.corner_count();
    local.iter().filter(|&&i| i < corners).filter_map(|&i| nodes.get(i).copied()).collect()
}

/// The nodes in reverse Cuthill–McKee order: each connected part of the mesh from a
/// pseudo-peripheral node, breadth first with neighbours by increasing degree (then label), the
/// whole order reversed. Nodes no element uses come last, by label.
pub fn reverse_cuthill_mckee(model: &Model) -> Vec<u32> {
    let labels: Vec<u32> = model.nodes().keys().copied().collect();
    let index: BTreeMap<u32, usize> = labels.iter().enumerate().map(|(i, &l)| (l, i)).collect();
    let mut adj: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); labels.len()];
    for e in model.elements().values() {
        let ids: Vec<usize> = e.nodes.iter().filter_map(|n| index.get(n).copied()).collect();
        for &a in &ids {
            for &b in &ids {
                if a != b
                    && let Some(s) = adj.get_mut(a)
                {
                    s.insert(b);
                }
            }
        }
    }
    let degree = |v: usize| adj.get(v).map_or(0, BTreeSet::len);
    let mut placed = vec![false; labels.len()];
    let mut order: Vec<usize> = Vec::with_capacity(labels.len());
    for start in 0..labels.len() {
        if placed.get(start).copied().unwrap_or(true) || degree(start) == 0 {
            continue;
        }
        let root = pseudo_peripheral(&adj, start);
        let mut queue = VecDeque::from([root]);
        if let Some(p) = placed.get_mut(root) {
            *p = true;
        }
        while let Some(v) = queue.pop_front() {
            order.push(v);
            let mut next: Vec<usize> =
                adj.get(v).map(|s| s.iter().copied().filter(|&w| !placed.get(w).copied().unwrap_or(true)).collect()).unwrap_or_default();
            next.sort_by_key(|&w| (degree(w), w));
            for w in next {
                if let Some(p) = placed.get_mut(w) {
                    *p = true;
                }
                queue.push_back(w);
            }
        }
    }
    order.reverse();
    let mut out: Vec<u32> = order.into_iter().filter_map(|i| labels.get(i).copied()).collect();
    out.extend(labels.iter().enumerate().filter(|(i, _)| !placed.get(*i).copied().unwrap_or(false)).map(|(_, &l)| l));
    out
}

/// A node of `start`'s component far from the others: repeatedly the lowest-degree node of the
/// last level of a breadth-first level structure, while the structure gets deeper.
fn pseudo_peripheral(adj: &[BTreeSet<usize>], start: usize) -> usize {
    let levels = |root: usize| -> Vec<Vec<usize>> {
        let mut seen = BTreeSet::from([root]);
        let mut out = vec![vec![root]];
        while let Some(last) = out.last() {
            let mut next: Vec<usize> = Vec::new();
            for &v in last {
                for &w in adj.get(v).into_iter().flatten() {
                    if seen.insert(w) {
                        next.push(w);
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            out.push(next);
        }
        out
    };
    let degree = |v: usize| adj.get(v).map_or(0, BTreeSet::len);
    let mut root = start;
    let mut depth = levels(root).len();
    // Each round strictly deepens the structure, so at most as many rounds as nodes.
    for _ in 0..adj.len() {
        let Some(far) = levels(root).last().and_then(|l| l.iter().copied().min_by_key(|&v| (degree(v), v))) else { break };
        let d = levels(far).len();
        if d <= depth {
            break;
        }
        (root, depth) = (far, d);
    }
    root
}

/// The mesh's bandwidth with node labels `label(old)`: the largest label difference between two
/// nodes of one element.
pub fn bandwidth(model: &Model, label: &dyn Fn(u32) -> u32) -> u32 {
    model
        .elements()
        .values()
        .map(|e| {
            let ls = e.nodes.iter().map(|&n| label(n));
            let (lo, hi) = ls.fold((u32::MAX, 0), |(lo, hi), l| (lo.min(l), hi.max(l)));
            hi.saturating_sub(lo)
        })
        .max()
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Hex8 unit cubes along x, each with its own nodes (cube `k` from x = k to k + 1), so the
    /// four nodes of each joint coincide.
    fn cubes(n: u32) -> Model {
        let mut m = Model::default();
        let mut label = 0;
        for e in 0..n {
            let first = label + 1;
            for [x, y, z] in [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]] {
                label += 1;
                m.set_node(label, [f64::from(e) + x, y, z]).unwrap();
            }
            m.set_element(e + 1, ElementKind::Hex8, (first..first + 8).collect()).unwrap();
        }
        m
    }

    #[test]
    fn a_merge_keeps_the_lowest_or_highest_and_leaves_out_collapses() {
        let m = cubes(2);
        let low = merge_plan(&m, None, 1e-9, Keep::Lowest).unwrap();
        assert_eq!(low.map, [(9, 2), (12, 3), (13, 6), (16, 7)].into());
        let high = merge_plan(&m, None, 1e-9, Keep::Highest).unwrap();
        assert_eq!(high.map, [(2, 9), (3, 12), (6, 13), (7, 16)].into());
        assert!(low.refused.is_empty() && high.refused.is_empty());
        // A third element on nodes 2 and 9 together: their merge would collapse it.
        let mut odd = m.clone();
        odd.set_node(17, [5.0, 5.0, 5.0]).unwrap();
        odd.set_element(3, ElementKind::Rod2, vec![2, 9]).unwrap();
        let plan = merge_plan(&odd, None, 1e-9, Keep::Lowest).unwrap();
        assert_eq!(plan.refused, vec![Refused { node: 9, survivor: 2, element: 3 }]);
        assert_eq!(plan.map.len(), 3);
        odd.merge_nodes(&plan.map).unwrap();
    }

    #[test]
    fn duplicates_find_unmerged_nodes_repeated_elements_and_cracks() {
        let mut m = cubes(2);
        m.set_element(3, ElementKind::Hex8, (1..=8).collect()).unwrap();
        let d = duplicates(&m, 1e-9).unwrap();
        assert_eq!(d.coincident.len(), 4);
        assert_eq!(d.elements, vec![vec![1, 3]]);
        // Cubes 1 and 3 share every face; cube 2's six are free, and its face on x = 1 lies on
        // cube 1's (now shared with cube 3, so not free): no crack. Closed skin: no free edge.
        assert_eq!(d.free_faces, 6);
        assert!(d.cracks.is_empty() && d.free_edges.is_empty(), "{d:?}");
        let d = duplicates(&cubes(2), 1e-9).unwrap();
        assert_eq!(d.free_faces, 12);
        assert_eq!(d.cracks, vec![ElementFace { element: 1, face: 4 }, ElementFace { element: 2, face: 6 }]);
        // A lone quad: its four sides are free edges.
        let mut q = Model::default();
        for (l, p) in [(1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [1., 1., 0.]), (4, [0., 1., 0.])] {
            q.set_node(l, p).unwrap();
        }
        q.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        let d = duplicates(&q, 1e-9).unwrap();
        assert_eq!((d.free_edges.len(), d.shell_free_edges), (4, 4));
    }

    /// Two half-cubes beside a cube, their faces on it unmatched, are no cracks once a tie joins
    /// them: the tie's faces are counted as tied.
    #[test]
    fn faces_a_tie_joins_are_not_cracks() {
        let mut m = cubes(1);
        let mut label = 8;
        for (e, y0) in [(2u32, 0.0), (3, 0.5)] {
            let first = label + 1;
            for [x, y, z] in [[1., 0., 0.], [2., 0., 0.], [2., 0.5, 0.], [1., 0.5, 0.], [1., 0., 1.], [2., 0., 1.], [2., 0.5, 1.], [1., 0.5, 1.]] {
                label += 1;
                m.set_node(label, [x, y0 + y, z]).unwrap();
            }
            m.set_element(e, ElementKind::Hex8, (first..first + 8).collect()).unwrap();
        }
        let faces = |list: &[(u32, u8)]| fieldcraft_model::Set {
            faces: list.iter().map(|&(element, face)| ElementFace { element, face }).collect(),
            ..Default::default()
        };
        m.add_set("main", faces(&[(1, 4)])).unwrap();
        m.add_set("secondary", faces(&[(2, 6), (3, 6)])).unwrap();
        m.add_tie("t", fieldcraft_model::Tie::new("main", "secondary")).unwrap();
        let d = duplicates(&m, 1e-9).unwrap();
        for f in [ElementFace { element: 1, face: 4 }, ElementFace { element: 2, face: 6 }, ElementFace { element: 3, face: 6 }] {
            assert!(!d.cracks.contains(&f), "{f:?} in {d:?}");
        }
        assert_eq!(d.tied, 3, "{d:?}");
    }

    /// A regular tetrahedron has no cracks: its faces meet at 70.5°, each one's centre within a
    /// third of its altitude of the next, but they share their nodes.
    #[test]
    fn faces_of_one_sharp_element_are_not_cracks() {
        let mut m = Model::default();
        let s = 1.0 / 2f64.sqrt();
        for (l, p) in [(1, [1.0, 0.0, -s]), (2, [-1.0, 0.0, -s]), (3, [0.0, 1.0, s]), (4, [0.0, -1.0, s])] {
            m.set_node(l, p).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        let d = duplicates(&m, 1e-9).unwrap();
        assert_eq!((d.free_faces, d.cracks.len()), (4, 0), "{d:?}");
    }

    /// A cube beside two half-cubes whose faces do not match its own (their nodes in the middle of
    /// its face coincide with none of its own) is cracked on the three faces between them.
    #[test]
    fn faces_that_touch_without_matching_are_cracks() {
        let mut m = cubes(1);
        let mut label = 8;
        for (e, y0) in [(2u32, 0.0), (3, 0.5)] {
            let first = label + 1;
            for [x, y, z] in [[1., 0., 0.], [2., 0., 0.], [2., 0.5, 0.], [1., 0.5, 0.], [1., 0., 1.], [2., 0., 1.], [2., 0.5, 1.], [1., 0.5, 1.]] {
                label += 1;
                m.set_node(label, [x, y0 + y, z]).unwrap();
            }
            m.set_element(e, ElementKind::Hex8, (first..first + 8).collect()).unwrap();
        }
        let d = duplicates(&m, 1e-9).unwrap();
        // The cube's face on x = 1 and each half's (the halves' own faces on y = 0.5 are cracks
        // too: their nodes coincide unmerged).
        for f in [ElementFace { element: 1, face: 4 }, ElementFace { element: 2, face: 6 }, ElementFace { element: 3, face: 6 }] {
            assert!(d.cracks.contains(&f), "{f:?} in {d:?}");
        }
    }

    /// Reverse Cuthill–McKee brings the bandwidth of a strip whose labels were scattered back
    /// down to what its connectivity needs.
    #[test]
    fn reverse_cuthill_mckee_narrows_the_bandwidth() {
        let mut m = cubes(6);
        let merged = merge_plan(&m, None, 1e-9, Keep::Lowest).unwrap();
        m.merge_nodes(&merged.map).unwrap();
        // Scatter the labels: node l becomes (l · 7919) mod 1009 + 1.
        let scatter: BTreeMap<u32, u32> = m.nodes().keys().map(|&l| (l, (l * 7919) % 1009 + 1)).collect();
        m.renumber(&scatter, &BTreeMap::new()).unwrap();
        let before = bandwidth(&m, &|l| l);
        let order = reverse_cuthill_mckee(&m);
        assert_eq!(order.len(), m.nodes().len());
        let new: BTreeMap<u32, u32> = order.iter().enumerate().map(|(i, &l)| (l, i as u32 + 1)).collect();
        let after = bandwidth(&m, &|l| new.get(&l).copied().unwrap_or(l));
        // A strip of cubes: each element spans two layers of four nodes.
        assert!(after <= 7 && after < before, "{before} → {after}");
        // An unused node goes last.
        m.set_node(5000, [9.0, 9.0, 9.0]).unwrap();
        assert_eq!(reverse_cuthill_mckee(&m).last(), Some(&5000));
    }
}
