//! The topological map from the boundary's feature graph (corners, curves, patches) onto the
//! core's boundary quads, after X. Gao, H. Shen, D. Panozzo, *Feature preserving octree-based
//! hexahedral meshing*, CGF 38(5), 2019, §3.3 (paper only; the authors' code has no licence and
//! is not read). Gao et al. trace the curves first and read the patches off them; here the
//! patches come first and the curves are their borders, which keeps every region on the side of
//! the part it faces:
//!
//! 1. **Label.** Each quad takes the patch that keeps the cell outside it out of the core: its
//!    corners stepped outward a cell at a time, the first patch crossed or nearer than the core
//!    offset, the one facing the quad most squarely ([`quad_patch`]). "Nearer than the core
//!    offset" is measured as the core test measured it: at the offset of the grid cell just
//!    outside the quad, which is coarser than the quad's own where the core changes level. The rule is FieldCraft's
//!    own, derived from the core test; it restores the property of Gao et al.'s map (§3.3) that a
//!    curve's image is the edge path closest to the curve, which a ray from the quad's centre broke
//!    beside a face standing on another.
//! 2. **Clean.** A quad whose label differs from all its edge neighbours takes their majority
//!    label; then every patch keeps only its largest connected group of quads, the other
//!    groups joining the label they border most. Both repeat a bounded number of times.
//! 3. **Check.** The map must be a bijection: every patch has a region, and two regions border
//!    each other exactly where the part has a curve between their patches.
//! 4. **Features.** Region borders are the curves (each border edge takes the curve between its
//!    two patches nearest to it); a vertex where three or more regions meet is a corner and takes
//!    the nearest corner of the part around those patches. Corners that are not region junctions
//!    (where one curve turns sharply) go to the nearest vertex on their curve's border.
//!
//! Any failure names where the grid is too coarse for the features; the caller refines there and
//! tries again (§3.3, "Bijective map").

use std::collections::{BTreeMap, BTreeSet};

use super::geom::{Aabb, Geometry, closest_on_segment, closest_on_triangle, dist2};
use super::smooth::Constraint;
use super::topo::quad_edges;
use crate::vec3::{P, cross, dot, norm, sub};

/// Rounds of label cleaning.
const CLEAN_ROUNDS: usize = 16;

/// Where and why the map failed.
#[derive(Debug, Clone)]
pub(crate) struct MapFailure {
    pub at: Vec<P>,
    pub why: crate::message::Message,
}

/// The map: a constraint per quad vertex and a patch per quad.
#[derive(Debug, Clone)]
pub(crate) struct FeatureMap {
    pub role: BTreeMap<u32, Constraint>,
    pub quad_patch: Vec<u32>,
}

/// Map the feature graph onto `quads` (the core's boundary, outward) over `xyz`; `cell` holds each
/// quad's cell size, `cell_at` the size of the grid cell at a point (`None` off the grid) and
/// `offset` the core offset ([`super::OctreeOptions::core_offset`]).
pub(crate) fn map_features(
    g: &Geometry,
    quads: &[[u32; 4]],
    xyz: &dyn Fn(u32) -> P,
    cell: &[f64],
    cell_at: &dyn Fn(P) -> Option<f64>,
    offset: f64,
) -> Result<FeatureMap, MapFailure> {
    let n = quads.len();
    let centre = |q: usize| {
        let mut c = [0.0; 3];
        for &v in &quads[q] {
            let p = xyz(v);
            for k in 0..3 {
                c[k] += 0.25 * p[k];
            }
        }
        c
    };
    let edges = quad_edges(quads);
    let mut nbr: Vec<Vec<u32>> = vec![Vec::new(); n];
    for qs in edges.values() {
        if let [a, b] = qs.as_slice() {
            nbr[*a as usize].push(*b);
            nbr[*b as usize].push(*a);
        }
    }

    // 1. Label: the patch that blocks the quad's column ([`quad_patch`]); the cell just outside
    // the quad is measured at its own size in the grid (`cell_at`), as the core test took it.
    let mut label: Vec<u32> = (0..n)
        .map(|q| {
            let own = cell.get(q).copied().unwrap_or(0.0);
            quad_patch(g, quads[q].map(xyz), own, offset, &|p| cell_at(p).unwrap_or(own))
        })
        .collect();
    let blocking = label.clone();

    // A patch no quad faces (a narrow face the core's boundary passes by) takes the quad
    // nearest to it, which the cleaning keeps.
    let mut seeded: BTreeSet<usize> = BTreeSet::new();
    let have: BTreeSet<u32> = label.iter().copied().collect();
    for p in 0..g.patches.len() as u32 {
        if have.contains(&p) {
            continue;
        }
        let best = (0..n)
            .filter(|q| !seeded.contains(q))
            .filter_map(|q| g.nearest(centre(q), |t| g.tri_patch.get(t as usize) == Some(&p)).map(|x| (q, x.2)))
            .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
        if let Some((q, _)) = best {
            label[q] = p;
            seeded.insert(q);
        }
    }
    // 2. Clean.
    for _ in 0..CLEAN_ROUNDS {
        let mut changed = false;
        for q in 0..n {
            let mut count: BTreeMap<u32, usize> = BTreeMap::new();
            for &m in &nbr[q] {
                *count.entry(label[m as usize]).or_default() += 1;
            }
            let same = count.get(&label[q]).copied().unwrap_or(0);
            if same == 0
                && !nbr[q].is_empty()
                && !seeded.contains(&q)
                && let Some((&best, _)) = count.iter().filter(|(l, _)| **l != label[q]).max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
            {
                label[q] = best;
                changed = true;
            }
        }
        let mut comp = vec![usize::MAX; n];
        let mut comps: Vec<(u32, Vec<usize>)> = Vec::new();
        for s in 0..n {
            if comp[s] != usize::MAX {
                continue;
            }
            let id = comps.len();
            let mut members = vec![s];
            comp[s] = id;
            let mut i = 0;
            while i < members.len() {
                let q = members[i];
                i += 1;
                for &m in &nbr[q] {
                    let m = m as usize;
                    if comp[m] == usize::MAX && label[m] == label[s] {
                        comp[m] = id;
                        members.push(m);
                    }
                }
            }
            comps.push((label[s], members));
        }
        let mut largest: BTreeMap<u32, usize> = BTreeMap::new();
        for (i, (l, m)) in comps.iter().enumerate() {
            let e = largest.entry(*l).or_insert(i);
            if comps[*e].1.len() < m.len() {
                *e = i;
            }
        }
        for (i, (l, members)) in comps.iter().enumerate() {
            if largest.get(l) == Some(&i) {
                continue;
            }
            let mut count: BTreeMap<u32, usize> = BTreeMap::new();
            for &q in members {
                for &m in &nbr[q] {
                    if comp[m as usize] != i {
                        *count.entry(label[m as usize]).or_default() += 1;
                    }
                }
            }
            if let Some((&best, _)) = count.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
                for &q in members {
                    label[q] = best;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    // The curves between each pair of patches (low, high), and round one patch.
    let mut curves_between: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
    for (i, c) in g.curves.iter().enumerate() {
        match c.patches.as_slice() {
            [a, b] => curves_between.entry((*a, *b)).or_default().push(i as u32),
            [a] => curves_between.entry((*a, *a)).or_default().push(i as u32),
            _ => {}
        }
    }
    // A quad whose region meets a neighbour's where the part has no curve (a cell straddling a
    // step's concave foot, where its blocking face, the patch nearest it and the cleaning's vote
    // disagree) takes, of its blocking face, its nearest patch and its neighbours' labels in
    // that order, the first that meets every neighbour's region along a curve or is it; with
    // none, its nearest patch.
    let meets = |l: u32, m: u32| l == m || curves_between.contains_key(&(l.min(m), l.max(m)));
    for _ in 0..CLEAN_ROUNDS {
        let mut changed = false;
        for q in 0..n {
            if seeded.contains(&q) || nbr[q].iter().all(|&m| meets(label[q], label[m as usize])) {
                continue;
            }
            let near = g.nearest(centre(q), |_| true).and_then(|(t, _, _)| g.tri_patch.get(t as usize).copied());
            let mut candidates = blocking.get(q).copied().into_iter().chain(near).chain(nbr[q].iter().map(|&m| label[m as usize]));
            let fits = |c: &u32| nbr[q].iter().all(|&m| meets(*c, label[m as usize]));
            let pick = candidates.find(fits).or(near);
            if let Some(c) = pick
                && c != label[q]
            {
                label[q] = c;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    // 3. Check: every patch has a region; borders match curves.
    let present: BTreeSet<u32> = label.iter().copied().collect();
    for (p, patch) in g.patches.iter().enumerate() {
        if !present.contains(&(p as u32)) {
            let at: Vec<P> = patch.triangles.iter().take(64).map(|&t| g.triangle_centre(t)).collect();
            return Err(MapFailure { at, why: crate::message![format!("patch {p} (B-rep faces {:?}) has no region", patch.faces)] });
        }
    }
    let mut role: BTreeMap<u32, Constraint> = BTreeMap::new();
    let mut border_pairs: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut vertex_labels: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
    for (q, quad) in quads.iter().enumerate() {
        for &v in quad {
            vertex_labels.entry(v).or_default().insert(label[q]);
        }
    }
    for ((a, b), qs) in &edges {
        let (q0, q1) = match qs.as_slice() {
            [x, y] => (*x as usize, *y as usize),
            _ => continue,
        };
        let (la, lb) = (label[q0].min(label[q1]), label[q0].max(label[q1]));
        if la == lb {
            continue;
        }
        let Some(cs) = curves_between.get(&(la, lb)) else {
            return Err(MapFailure {
                at: vec![xyz(*a), xyz(*b)],
                why: crate::message![format!("regions of patches {la} and {lb} meet where the part has no curve")],
            });
        };
        border_pairs.insert((la, lb));
        let mid = [0, 1, 2].map(|k| 0.5 * (xyz(*a)[k] + xyz(*b)[k]));
        let c = nearest_curve(g, cs, mid);
        for v in [*a, *b] {
            role.entry(v).or_insert(Constraint::Curve(c));
        }
    }
    for (pair, cs) in &curves_between {
        if pair.0 != pair.1 && !border_pairs.contains(pair) {
            let at: Vec<P> = cs.iter().flat_map(|&c| g.curves[c as usize].vertices.iter().map(|&v| g.xyz(v)).collect::<Vec<_>>()).collect();
            return Err(MapFailure {
                at,
                why: crate::message![format!("the regions of patches {} and {} do not meet along their curve", pair.0, pair.1)],
            });
        }
    }

    // 4. Corners.
    let mut taken: BTreeSet<u32> = BTreeSet::new();
    let junctions: Vec<u32> = vertex_labels.iter().filter(|(_, l)| l.len() >= 3).map(|(v, _)| *v).collect();
    for &v in &junctions {
        let p = xyz(v);
        let labels = &vertex_labels[&v];
        let best = g
            .corners
            .iter()
            .copied()
            .filter(|c| !taken.contains(c) && corner_patches(g, *c).is_superset(labels))
            .min_by(|&a, &b| dist2(g.xyz(a), p).total_cmp(&dist2(g.xyz(b), p)).then(a.cmp(&b)));
        match best {
            Some(c) => {
                taken.insert(c);
                role.insert(v, Constraint::Corner(c));
            }
            None => return Err(MapFailure { at: vec![p], why: crate::message![format!("regions {labels:?} meet where the part has no corner")] }),
        }
    }
    for &c in &g.corners {
        if taken.contains(&c) {
            continue;
        }
        let p = g.xyz(c);
        let cp = corner_patches(g, c);
        let best = role
            .iter()
            .filter(|(_, r)| matches!(r, Constraint::Curve(_)))
            .map(|(v, _)| *v)
            .filter(|v| vertex_labels.get(v).is_some_and(|l| l.is_subset(&cp)))
            .min_by(|&a, &b| dist2(xyz(a), p).total_cmp(&dist2(xyz(b), p)).then(a.cmp(&b)));
        match best {
            Some(v) => {
                role.insert(v, Constraint::Corner(c));
            }
            None => {
                return Err(MapFailure { at: vec![p], why: crate::message!["the feature corner at ", crate::message::point(p), " has no vertex"] });
            }
        }
    }
    for (q, quad) in quads.iter().enumerate() {
        for &v in quad {
            role.entry(v).or_insert(Constraint::Patch(label[q]));
        }
    }
    Ok(FeatureMap { role, quad_patch: label })
}

/// The patch a core boundary quad `p` (outward) of cell size `cell` maps to: the one that keeps
/// the cell outside it out of the core. The quad's corners are stepped outward a cell at a time;
/// at the first step where one fails the core test (the boundary crossed on the way, or nearer
/// than `offset` cells), the patches failing it are the candidates and the one facing the quad
/// most squarely is taken. Steps are `cell` long. The first lands in the cell just outside the
/// quad, the one cell whose refusal by the core test made the quad a boundary quad: "nearer than
/// `offset` cells" there is at that cell's size (`cell_at` there, when coarser than `cell`), the
/// offset the core test refused it at, so the step finds the patch that refused it. Later steps
/// decide nothing the core test decided: they search along the normal for the patch the quad
/// faces, where that refusal came from a corner of the outside cell off the quad's corners, and
/// stay at the quad's own `cell` so the search takes the face ahead of the column and not one
/// beside it a coarser offset would reach. A quad without a
/// normal, or whose column meets nothing, takes the patch nearest its centre.
pub(crate) fn quad_patch(g: &Geometry, p: [P; 4], cell: f64, offset: f64, cell_at: &dyn Fn(P) -> f64) -> u32 {
    let centre = [0, 1, 2].map(|k| 0.25 * (p[0][k] + p[1][k] + p[2][k] + p[3][k]));
    let nearest = || g.nearest(centre, |_| true).and_then(|(t, _, _)| g.tri_patch.get(t as usize).copied()).unwrap_or(0);
    let nrm = cross(sub(p[2], p[0]), sub(p[3], p[1]));
    let l = norm(nrm);
    if !(l > 0.0 && cell.is_finite() && cell > 0.0) {
        return nearest();
    }
    let n = nrm.map(|x| x / l);
    // The cell just outside the quad, read half the quad's cell out from its centre: strictly
    // inside that cell, as the outside cell is at least the quad's size.
    let outside = cell_at([0, 1, 2].map(|k| centre[k] + 0.5 * cell * n[k])).max(cell);
    // A vertex inside the part crosses the boundary within the part's diagonal.
    let steps = (norm(sub(g.bounds.hi, g.bounds.lo)) / cell).ceil() + 1.0;
    let mut k = 1.0;
    while k <= steps {
        let reach = k * cell;
        // (product of the normals, patch) of the best candidate.
        let mut best: Option<(f64, u32)> = None;
        for v in p {
            match g.ray(v, n, reach, u32::MAX) {
                Some((t, _)) => candidate(g, n, t, &mut best),
                None => {
                    let far = [0, 1, 2].map(|i| v[i] + reach * n[i]);
                    let floor = offset * if k == 1.0 { outside } else { cell };
                    for t in g.overlapping(&Aabb { lo: far.map(|x| x - floor), hi: far.map(|x| x + floor) }) {
                        let [a, b, c] = g.triangle(t);
                        if dist2(far, closest_on_triangle(far, a, b, c)) < floor * floor {
                            candidate(g, n, t, &mut best);
                        }
                    }
                }
            }
        }
        if let Some((_, patch)) = best {
            return patch;
        }
        k += 1.0;
    }
    nearest()
}

/// Keep triangle `t`'s patch in `best` if it faces `n` more squarely (lowest patch on a tie).
fn candidate(g: &Geometry, n: P, t: u32, best: &mut Option<(f64, u32)>) {
    let (Some(&m), Some(&patch)) = (g.normals.get(t as usize), g.tri_patch.get(t as usize)) else { return };
    let facing = dot(n, m);
    if best.is_none_or(|(f, q)| facing > f || (facing == f && patch < q)) {
        *best = Some((facing, patch));
    }
}

/// The patches around a corner of the part (on either side of the curves that end there).
fn corner_patches(g: &Geometry, c: u32) -> BTreeSet<u32> {
    g.curves.iter().filter(|cv| cv.vertices.first() == Some(&c) || cv.vertices.last() == Some(&c)).flat_map(|cv| cv.patches.iter().copied()).collect()
}

/// The curve of `cs` nearest to `p`.
fn nearest_curve(g: &Geometry, cs: &[u32], p: P) -> u32 {
    cs.iter().copied().min_by(|&a, &b| curve_distance(g, a, p).total_cmp(&curve_distance(g, b, p)).then(a.cmp(&b))).unwrap_or(0)
}

fn curve_distance(g: &Geometry, c: u32, p: P) -> f64 {
    g.curves.get(c as usize).map_or(f64::INFINITY, |cv| {
        cv.vertices.windows(2).map(|w| dist2(p, closest_on_segment(p, g.xyz(w[0]), g.xyz(w[1])).0)).fold(f64::INFINITY, f64::min)
    })
}
