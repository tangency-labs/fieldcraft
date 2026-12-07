//! Planar patch boundaries. Cancel interior triangle edges, then compare the directed chains of
//! maximal straight segments. This compares outer loops and holes even if only one side's CAD
//! tessellation splits an otherwise straight rim edge. Shared straight segments are divided once.

use super::{AnalyticSurface, Edge, Points, Tri, edge, internal};
use crate::predicates::{Axis, Point3, Sign, orient2d_projected, orient3d, tet_volume_sign_finite};
use crate::quad::{QuadOptions, free_tri_mesh_with_budget};
use crate::seeds::EdgeSeed;
use crate::size::edge_divisions;
use crate::vec3::{cross, dist, norm, sub};
use crate::{Error, Result};
use fieldcraft_model::{BiasToward, SeedConstraint};
use std::collections::{BTreeMap, BTreeSet};

struct Frame {
    /// Only faceted inputs take their support from a reference triangle.
    facet: Option<[Point3; 3]>,
    origin: [f64; 3],
    axis: Axis,
    normal: [f64; 3],
    sense: Sign,
}

impl Frame {
    /// The minimum altitude is twice the area divided by the longest side.
    /// Maximize it to limit the amplification of coordinate roundoff in the
    /// inferred slopes. A narrow first facet need not define the whole patch.
    fn best_facet(points: &Points, triangles: &[Tri]) -> Result<Tri> {
        let mut best = None;
        let mut height = 0.0;
        for &[i, j, k] in triangles {
            let (a, b, c) = (points.at(i)?, points.at(j)?, points.at(k)?);
            let longest = dist(a, b).max(dist(b, c)).max(dist(c, a));
            let h = norm(cross(sub(b, a), sub(c, a))) / longest;
            if h > height {
                best = Some([i, j, k]);
                height = h;
            }
        }
        best.ok_or_else(|| Error::Invalid("the selected face has no usable plane".into()))
    }

    fn new(points: &Points, t: Tri, analytic: Option<AnalyticSurface>) -> Result<Self> {
        let [a, b, c] = [points.at(t[0])?, points.at(t[1])?, points.at(t[2])?];
        let samples = [Point3::try_from(a)?, Point3::try_from(b)?, Point3::try_from(c)?];
        let (origin, normal, facet) = match analytic {
            Some(AnalyticSurface::Plane { point, normal }) => (Point3::try_from(point)?.coords(), normal, None),
            Some(_) => return Err(Error::Invalid("a selected CAD face must be planar".into())),
            None => (a, cross(sub(b, a), sub(c, a)), Some(samples)),
        };
        let axis = Axis::ALL.into_iter().max_by(|a, b| normal[a.index()].abs().total_cmp(&normal[b.index()].abs())).ok_or_else(internal)?;
        let sense = orient2d_projected(&samples[0], &samples[1], &samples[2], axis);
        let length = norm(normal);
        if sense.is_zero() || !length.is_finite() || length == 0.0 {
            return Err(Error::Invalid("the selected face has no usable plane".into()));
        }
        Ok(Self { facet, origin, axis, normal, sense })
    }

    fn project(&self, p: [f64; 3]) -> [f64; 2] {
        let (u, v) = self.axis.projected();
        [p[u], p[v]]
    }

    fn lift(&self, uv: [f64; 2]) -> [f64; 3] {
        let (u, v) = self.axis.projected();
        let k = self.axis.index();
        let o = self.origin;
        let mut p = o;
        p[u] = uv[0];
        p[v] = uv[1];
        p[k] -= (self.normal[u] * (p[u] - o[u]) + self.normal[v] * (p[v] - o[v])) / self.normal[k];
        p
    }

    /// A fold guard, never a test for matching trim vertices. Dropping the
    /// dominant axis bounds both slopes by one. The longest rounding path
    /// through a height evaluation has four operations (Higham, ch. 3).
    /// For CAD use the supplied normal directly. In coordinates relative to
    /// the CAD origin, (n_k, 0, -n_u) and (0, n_k, -n_v) span its plane
    /// without rounding a slope or adding a direction to a large position.
    fn check_heights(&self, points: &Points, triangles: &[Tri]) -> Result<()> {
        let o = self.origin;
        let k = self.axis.index();
        let (u, v) = self.axis.projected();
        let [a, b, c] = if let Some(facet) = self.facet {
            facet.map(|p| p.coords())
        } else {
            let mut b = [0.; 3];
            let mut c = [0.; 3];
            b[u] = self.normal[k];
            b[k] = -self.normal[u];
            c[v] = self.normal[k];
            c[k] = -self.normal[v];
            [[0.; 3], b, c]
        };
        for &id in triangles.iter().flatten() {
            let p = points.at(id)?;
            let (mut q, scale) = if self.facet.is_some() {
                (p, o[k].abs() + (p[u] - o[u]).abs() + (p[v] - o[v]).abs())
            } else {
                // Bound each difference by its two operands times its absolute
                // coefficient in the height equation. A large translation along
                // a zero-slope axis must not hide a fold. Round the bound outward.
                let mut scale = 0.0;
                for i in 0..3 {
                    let slope = (self.normal[i] / self.normal[k]).abs().next_up();
                    let term = (slope * (p[i].abs() + o[i].abs()).next_up()).next_up();
                    scale = (scale + term).next_up();
                }
                (sub(p, o), scale)
            };
            let error = (gamma4() * scale).next_up();
            let h = q[k];
            q[k] = (h - error).next_down();
            let lo = tet_volume_sign_finite(a, b, c, q)?;
            q[k] = (h + error).next_up();
            if !lo.is_zero() && lo == tet_volume_sign_finite(a, b, c, q)? {
                return Err(Error::Invalid("the selected facets fold away from the planar interface beyond coordinate roundoff".into()));
            }
        }
        Ok(())
    }

    fn loops(&self, points: &Points, ts: &[Tri], sense: Sign) -> Result<(Vec<Vec<u32>>, bool)> {
        let mut boundary = BTreeSet::new();
        let mut planar = true;
        for t in ts {
            let at = |i| Point3::try_from(points.at(i)?);
            let p = [at(t[0])?, at(t[1])?, at(t[2])?];
            if let Some([a, b, c]) = &self.facet {
                planar = planar && p.iter().all(|q| orient3d(a, b, c, q).is_zero());
            }
            if orient2d_projected(&p[0], &p[1], &p[2], self.axis) != sense {
                return Err(Error::Invalid("the selected face triangles must have opposite outward normals on the two sides".into()));
            }
            for [x, y] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
                if !boundary.remove(&(y, x)) {
                    boundary.insert((x, y));
                }
            }
        }
        let mut next = BTreeMap::new();
        for (x, y) in boundary {
            if next.insert(x, y).is_some() {
                return Err(Error::Invalid("a selected face has a branching trim loop".into()));
            }
        }
        let mut loops = Vec::new();
        while let Some((&start, _)) = next.first_key_value() {
            let mut loop_ids = Vec::new();
            let mut v = start;
            loop {
                loop_ids.push(v);
                v = next.remove(&v).ok_or_else(|| Error::Invalid("a selected face has an open trim loop".into()))?;
                if v == start {
                    break;
                }
            }
            if loop_ids.len() < 3 {
                return Err(Error::Invalid("a selected face has a collapsed trim loop".into()));
            }
            loops.push(loop_ids);
        }
        if loops.is_empty() {
            return Err(Error::Invalid("a planar face needs a trim loop".into()));
        }
        Ok((loops, planar))
    }
}

/// Without analytic CAD support, rounded triangles can lie on distinct exact planes.
/// Preserve those planes and their common edges only when the two skins agree
/// facet for facet. A common vertex set alone does not certify the same surface.
enum Support {
    Plane(Frame),
    Facets(Vec<Tri>),
}

pub(super) struct Patch {
    support: Support,
    loops: Vec<Vec<Edge>>,
    size: f64,
}

#[derive(Default)]
pub(super) struct Ridges(BTreeMap<Edge, Ridge>);

struct Ridge {
    size: f64,
    /// Original point IDs with the regions that supplied each sample.
    vertices: BTreeMap<u32, BTreeSet<u32>>,
    /// Region pairs with this exact pair of trim corners.
    pairs: BTreeSet<Edge>,
    /// Original segments (from both boundary tessellations) to split on adjacent faces.
    originals: BTreeSet<Edge>,
    /// Final ordered nodes, from lower to higher endpoint ID.
    divided: Vec<u32>,
    /// Final positions of prescribed endpoints, shared by repeated subchain requests.
    seed_positions: BTreeMap<u32, usize>,
    seeds: BTreeMap<Edge, Vec<Prescription>>,
}

struct Prescription {
    label: String,
    minimum: bool,
    biased: bool,
    fractions: Vec<f64>,
    tolerance: f64,
}

struct Span<'a> {
    size: f64,
    count: usize,
    exact: Option<&'a Prescription>,
    nodes: Vec<u32>,
    preferred: Vec<f64>,
}

/// Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., ch. 3.
/// Four rounded operations: division for t, then subtraction, multiplication and addition.
const fn gamma4() -> f64 {
    let four_u = 4.0 * (f64::EPSILON / 2.0);
    four_u / (1.0 - four_u)
}

/// Sum the two error bounds for evaluating the same straight edge in either direction.
fn edge_roundoff(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|k| 2.0 * gamma4() * (a[k].abs().max(b[k].abs()) + (b[k] - a[k]).abs()))
}

fn lerp(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    std::array::from_fn(|k| a[k] + t * (b[k] - a[k]))
}

fn longest_axis(a: [f64; 3], b: [f64; 3]) -> usize {
    let d = sub(b, a).map(f64::abs);
    if d[0] >= d[1] && d[0] >= d[2] {
        0
    } else if d[1] >= d[2] {
        1
    } else {
        2
    }
}

fn charge(work: &mut usize, n: usize) -> Result<()> {
    *work = work.saturating_add(n);
    if *work > crate::surface::MAX_PAIR_TESTS as usize {
        return Err(Error::Limit("too many material interface edge comparisons".into()));
    }
    Ok(())
}

impl Ridge {
    fn ordered(&self, points: &Points, ends: Edge) -> Result<Vec<u32>> {
        let (a, b) = (points.at(ends[0])?, points.at(ends[1])?);
        let k = longest_axis(a, b);
        let mut vs = self.vertices.keys().map(|&v| Ok((v, points.at(v)?[k]))).collect::<Result<Vec<_>>>()?;
        vs.sort_by(|x, y| x.1.total_cmp(&y.1));
        if a[k] > b[k] {
            vs.reverse();
        }
        Ok(vs.into_iter().map(|(v, _)| v).collect())
    }
}

impl Prescription {
    /// Match native vertices to distinct, ordered nominal slots. The backward pass reserves
    /// a latest feasible slot for every remaining vertex; the forward pass can then choose
    /// its nearest feasible unused slot without stranding a later native vertex.
    fn fit(&self, points: &Points, vs: &[u32]) -> Result<(Vec<[f64; 3]>, Vec<usize>)> {
        let refuse = || Error::Invalid(format!("{} conflicts with existing vertices of its trim edge", self.label));
        let xyz = vs.iter().map(|&v| points.at(v)).collect::<Result<Vec<_>>>()?;
        let (a, b) = (*xyz.first().ok_or_else(internal)?, *xyz.last().ok_or_else(internal)?);
        let target = crate::seeds::place(&[a, b], &self.fractions)?;
        if xyz.len() > target.len() || xyz.len() < 2 {
            return Err(refuse());
        }
        let k = longest_axis(a, b);
        let along = |p: [f64; 3]| if b[k] > a[k] { p[k] } else { -p[k] };
        let last = target.len() - 1;
        let mut latest = vec![last; vs.len()];
        let mut cursor = last;
        for i in (1..vs.len() - 1).rev() {
            loop {
                cursor = cursor.checked_sub(1).filter(|&j| j > 0).ok_or_else(refuse)?;
                let q = target[cursor];
                if dist(q, xyz[i]) <= self.tolerance {
                    break;
                }
                if along(q) < along(xyz[i]) {
                    return Err(refuse());
                }
            }
            latest[i] = cursor;
        }
        let mut placed = target.clone();
        let mut prev = 0;
        for i in 1..vs.len() - 1 {
            let from = prev + 1;
            let ids = target.get(from..=latest[i]).ok_or_else(refuse)?;
            let pos = ids.partition_point(|&q| along(q) < along(xyz[i]));
            let j = [pos.checked_sub(1), Some(pos)]
                .into_iter()
                .flatten()
                .filter_map(|j| Some((from + j, dist(*ids.get(j)?, xyz[i]))))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .filter(|&(_, d)| d <= self.tolerance)
                .map(|(j, _)| j)
                .ok_or_else(refuse)?;
            placed[j] = xyz[i];
            prev = j;
        }
        placed.sort_by(|a, b| along(*a).total_cmp(&along(*b)));
        if placed.windows(2).any(|w| along(w[0]) >= along(w[1])) {
            return Err(refuse());
        }
        let positions: BTreeMap<[u64; 3], usize> = placed.iter().enumerate().map(|(i, v)| (v.map(f64::to_bits), i)).collect();
        let slots = xyz.iter().map(|p| positions.get(&p.map(f64::to_bits)).copied().ok_or_else(internal)).collect::<Result<_>>()?;
        Ok((placed, slots))
    }
}

type Splits = BTreeMap<Edge, Vec<u32>>;

impl Ridges {
    pub(super) fn register(&mut self, chain: &[u32], size: f64, regions: [u32; 2]) -> Result<()> {
        let key = edge(*chain.first().ok_or_else(internal)?, *chain.last().ok_or_else(internal)?);
        let ridge = self.0.entry(key).or_insert_with(|| Ridge {
            size,
            vertices: BTreeMap::new(),
            pairs: BTreeSet::new(),
            originals: BTreeSet::new(),
            divided: Vec::new(),
            seed_positions: BTreeMap::new(),
            seeds: BTreeMap::new(),
        });
        ridge.size = ridge.size.min(size);
        ridge.pairs.insert(edge(regions[0], regions[1]));
        for &v in chain {
            ridge.vertices.entry(v).or_default().insert(regions[0]);
        }
        ridge.originals.extend(chain.windows(2).map(|w| edge(w[0], w[1])));
        Ok(())
    }

    /// Two complete face pairs may share only part of their straight rims. Collect the union
    /// of native samples on that interval before dividing it. All tests are in the original
    /// coordinates: a nearby parallel edge cannot contribute points.
    fn share_overlaps(&mut self, points: &Points) -> Result<()> {
        use crate::surface::Box3;
        use crate::surface::intersect::is_degenerate;

        let mut lines = Vec::with_capacity(self.0.len());
        let mut bounds = Box3::EMPTY;
        for &ends in self.0.keys() {
            let a = points.at(ends[0])?;
            let b = points.at(ends[1])?;
            let mut bbox = Box3::EMPTY;
            bbox.add_point(a);
            bbox.add_point(b);
            bounds.add(&bbox);
            lines.push((ends, bbox, [Point3::try_from(a)?, Point3::try_from(b)?]));
        }
        let axis = longest_axis(bounds.lo, bounds.hi);
        lines.sort_by(|a, b| a.1.lo[axis].total_cmp(&b.1.lo[axis]).then(a.0.cmp(&b.0)));
        let mut work = 0usize;
        let mut additions: BTreeMap<Edge, BTreeMap<u32, BTreeSet<u32>>> = BTreeMap::new();
        let mut budget = crate::delaunay::MAX_POINTS;
        for (i, (a, ba, pa)) in lines.iter().enumerate() {
            if i % 256 == 0 {
                fieldcraft_model::progress::check()?;
            }
            let k = longest_axis(pa[0].coords(), pa[1].coords());
            for (b, bb, pb) in &lines[i + 1..] {
                if bb.lo[axis] > ba.hi[axis] {
                    break;
                }
                charge(&mut work, 1)?;
                if !ba.touches(bb) || ba.lo[k].max(bb.lo[k]) >= ba.hi[k].min(bb.hi[k]) || !pb.iter().all(|p| is_degenerate([&pa[0], &pa[1], p])) {
                    continue;
                }
                for (from, to, bounds) in [(a, b, bb), (b, a, ba)] {
                    let source = self.0.get(from).ok_or_else(internal)?;
                    let into = additions.entry(*to).or_default();
                    for (&v, owners) in &source.vertices {
                        charge(&mut work, owners.len())?;
                        if bounds.contains(points.at(v)?) {
                            let existing = into.get(&v);
                            let amount = usize::from(existing.is_none()) + owners.iter().filter(|r| existing.is_none_or(|o| !o.contains(r))).count();
                            budget =
                                budget.checked_sub(amount).ok_or_else(|| Error::Limit("overlapping rim samples exceed the storage limit".into()))?;
                            into.entry(v).or_default().extend(owners);
                        }
                    }
                }
            }
        }
        for (key, samples) in additions {
            let ridge = self.0.get_mut(&key).ok_or_else(internal)?;
            for (v, owners) in samples {
                ridge.vertices.entry(v).or_default().extend(owners);
            }
        }
        Ok(())
    }

    /// Reconcile only the two independent samplings of a proven shared straight ridge.
    /// True corners keep their position. One canonical sample ID is used on every overlapping
    /// ridge before seeds select endpoints. Distinct samples of one region stay separate.
    /// The caller applies each alias only to adjacent triangles of its originating region.
    pub(super) fn reconcile(&mut self, points: &Points, mut corners: BTreeSet<u32>) -> Result<BTreeMap<(u32, u32), u32>> {
        self.share_overlaps(points)?;
        corners.extend(self.0.keys().flatten().copied());
        let mut paired: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        let mut work = 0usize;
        let mut all_owners: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        for ridge in self.0.values() {
            for (&v, owners) in &ridge.vertices {
                all_owners.entry(v).or_default().extend(owners);
            }
        }
        for (&ends, ridge) in &self.0 {
            let a = points.at(ends[0])?;
            let b = points.at(ends[1])?;
            let delta = sub(b, a);
            let axis = (0..3).max_by(|&u, &v| delta[u].abs().total_cmp(&delta[v].abs())).ok_or_else(internal)?;
            let tolerance = edge_roundoff(a, b);
            let near = |p: &[f64; 3], q: &[f64; 3]| (0..3).all(|k| (p[k] - q[k]).abs() <= tolerance[k]);
            let mut samples = ridge.vertices.keys().map(|&v| Ok((v, points.at(v)?))).collect::<Result<Vec<_>>>()?;
            samples.sort_by(|x, y| x.1[axis].total_cmp(&y.1[axis]).then(x.0.cmp(&y.0)));
            for cluster in samples.chunk_by(|x, y| near(&x.1, &y.1)) {
                if cluster.len() < 2 {
                    continue;
                }
                let mut covered = BTreeSet::new();
                let mut one_per_region = true;
                for (id, _) in cluster {
                    let owners = all_owners.get(id).ok_or_else(internal)?;
                    charge(&mut work, owners.len())?;
                    one_per_region &= owners.iter().all(|&r| covered.insert(r));
                }
                if !one_per_region || cluster.iter().filter(|(id, _)| corners.contains(id)).take(2).count() > 1 {
                    continue;
                }
                for (i, (a, pa)) in cluster.iter().enumerate() {
                    let owners = all_owners.get(a).ok_or_else(internal)?;
                    for (b, pb) in &cluster[i + 1..] {
                        let others = all_owners.get(b).ok_or_else(internal)?;
                        charge(&mut work, owners.len().saturating_mul(others.len()))?;
                        if near(pa, pb) && owners.iter().any(|&r| others.iter().any(|&s| ridge.pairs.contains(&edge(r, s)))) {
                            paired.entry(*a).or_default().insert(*b);
                            paired.entry(*b).or_default().insert(*a);
                        }
                    }
                }
            }
        }
        let mut canonical = BTreeMap::new();
        let mut seen = BTreeSet::new();
        for &v in paired.keys() {
            if !seen.insert(v) {
                continue;
            }
            let mut group = vec![v];
            let mut i = 0;
            while let Some(&v) = group.get(i) {
                group.extend(paired.get(&v).ok_or_else(internal)?.iter().copied().filter(|&n| seen.insert(n)));
                i += 1;
            }
            // Every pair needs direct roundoff evidence and all native regions must be unique.
            // A chain of small differences alone is not proof of one geometric sample.
            let mut owners = BTreeSet::new();
            if group.iter().any(|v| paired.get(v).is_none_or(|n| n.len() + 1 != group.len()))
                || !group.iter().all(|v| all_owners.get(v).is_some_and(|o| o.iter().all(|&r| owners.insert(r))))
                || group.iter().filter(|v| corners.contains(v)).take(2).count() > 1
            {
                return Err(Error::Invalid("shared trim edges disagree on a boundary point".into()));
            }
            let keep = group.iter().copied().find(|v| corners.contains(v)).unwrap_or(v);
            for retire in group.into_iter().filter(|&n| n != keep) {
                canonical.insert(retire, keep);
            }
        }
        let mut aliases = BTreeMap::new();
        for (&retire, &keep) in &canonical {
            for &r in all_owners.get(&retire).ok_or_else(internal)? {
                aliases.insert((r, retire), keep);
            }
        }
        let remap = |v| canonical.get(&v).copied().unwrap_or(v);
        for ridge in self.0.values_mut() {
            for (v, owners) in std::mem::take(&mut ridge.vertices) {
                ridge.vertices.entry(remap(v)).or_default().extend(owners);
            }
            ridge.originals = ridge.originals.iter().map(|&[a, b]| edge(remap(a), remap(b))).collect();
        }
        Ok(aliases)
    }

    pub(super) fn chain(&self, key: Edge, [a, b]: Edge, remaining: &mut usize) -> Result<Vec<u32>> {
        let ridge = self.0.get(&key).ok_or_else(internal)?;
        let ids = &ridge.divided;
        let index = |v| ridge.seed_positions.get(&v).copied().ok_or_else(internal);
        let (start, end) = (index(a)?, index(b)?);
        *remaining =
            remaining.checked_sub(start.abs_diff(end) + 1).ok_or_else(|| Error::Limit("prescribed rim chains exceed the storage limit".into()))?;
        let mut chain = ids.get(start.min(end)..=start.max(end)).ok_or_else(internal)?.to_vec();
        if start > end {
            chain.reverse();
        }
        Ok(chain)
    }

    pub(super) fn retain_native(&self, points: &mut Points) -> Result<()> {
        for ridge in self.0.values() {
            for &v in ridge.vertices.keys() {
                points.retain(v)?;
            }
        }
        Ok(())
    }

    pub(super) fn divide(&mut self, points: &mut Points, limit: usize, field: Option<&dyn crate::size::SizeField>) -> Result<Splits> {
        let cap = limit.saturating_mul(3);
        let mut spans: BTreeMap<Edge, Span> = BTreeMap::new();
        for (&ends, ridge) in &mut self.0 {
            ridge.divided = ridge.ordered(points, ends)?;
            for w in ridge.divided.windows(2) {
                let span = spans.entry(edge(w[0], w[1])).or_insert(Span {
                    size: ridge.size,
                    count: 1,
                    exact: None,
                    nodes: Vec::new(),
                    preferred: Vec::new(),
                });
                span.size = span.size.min(ridge.size);
            }
        }
        // Every incident patch reads a single subdivision of this elementary segment.
        let mut work = 0usize;
        let mut minimum = Vec::new();
        for ridge in self.0.values() {
            let locations: BTreeMap<u32, usize> = ridge.divided.iter().copied().enumerate().map(|(i, v)| (v, i)).collect();
            for (&ends, prescriptions) in &ridge.seeds {
                let a = *locations.get(&ends[0]).ok_or_else(internal)?;
                let b = *locations.get(&ends[1]).ok_or_else(internal)?;
                let mut vs = ridge.divided.get(a.min(b)..=a.max(b)).ok_or_else(internal)?.to_vec();
                if a > b {
                    vs.reverse();
                }
                for exact in prescriptions {
                    charge(&mut work, vs.len().saturating_add(exact.fractions.len()))?;
                    if exact.minimum {
                        minimum.push((vs.clone(), exact));
                        continue;
                    }
                    let (ids, slots) = exact.fit(points, &vs)?;
                    for (i, w) in vs.windows(2).enumerate() {
                        let key = edge(w[0], w[1]);
                        let mut nodes = ids.get(slots[i]..=slots[i + 1]).ok_or_else(internal)?.to_vec();
                        if key[0] != w[0] {
                            nodes.reverse();
                        }
                        let span = spans.get_mut(&key).ok_or_else(internal)?;
                        if let Some(other) = span.exact {
                            let tol = exact.tolerance.min(other.tolerance);
                            if span.nodes.len() != nodes.len()
                                || !span.nodes.iter().zip(&nodes).all(|(&x, &y)| points.at(x).is_ok_and(|x| dist(x, y) <= tol))
                            {
                                return Err(Error::Invalid(format!("conflicting exact edge divisions: {} and {}", other.label, exact.label)));
                            }
                        } else {
                            span.count = nodes.len() - 1;
                            span.nodes = nodes.into_iter().map(|p| points.emit(p)).collect::<Result<_>>()?;
                            span.exact = Some(exact);
                        }
                    }
                }
            }
        }
        let mut total = 0usize;
        for (&ends, span) in &mut spans {
            if span.exact.is_none() {
                let line = [points.at(ends[0])?, points.at(ends[1])?];
                let h = |p| field.map_or(span.size, |f| span.size.min(f.size(p)));
                span.count = edge_divisions(&h, &line)?;
            }
            total = total.saturating_add(span.count);
            if total > cap {
                return Err(Error::Limit(format!("the shared edges require too many divisions for {limit} facets")));
            }
        }
        for (vs, seed) in minimum {
            use std::collections::BinaryHeap;
            let mut count = 0usize;
            let mut free = BinaryHeap::new();
            for w in vs.windows(2) {
                let key = edge(w[0], w[1]);
                let span = spans.get(&key).ok_or_else(internal)?;
                count = count.saturating_add(span.count);
                if span.exact.is_none() {
                    let length = dist(points.at(w[0])?, points.at(w[1])?);
                    // Positive finite lengths have the same ordering as their bit patterns.
                    free.push(((length / span.count as f64).to_bits(), key, length.to_bits()));
                }
            }
            let divisions = seed.fractions.len() - 1;
            if seed.biased {
                let xyz = vs.iter().map(|&v| points.at(v)).collect::<Result<Vec<_>>>()?;
                let [a, b] = [*xyz.first().ok_or_else(internal)?, *xyz.last().ok_or_else(internal)?];
                let axis = longest_axis(a, b);
                let along = |p: [f64; 3]| (p[axis] - a[axis]) / (b[axis] - a[axis]);
                let thresholds: Vec<_> = xyz.iter().copied().map(along).collect();
                for &f in seed.fractions.iter().skip(1).take(divisions - 1) {
                    let i = thresholds.partition_point(|&x| x < f);
                    let Some((&lo, &hi)) = i.checked_sub(1).and_then(|j| thresholds.get(j)).zip(thresholds.get(i)) else { continue };
                    // Skip roundoff-equivalent existing native vertices (Higham's gamma_4).
                    if (f - lo).min(hi - f) <= gamma4() {
                        continue;
                    }
                    let (u, v) = (vs[i - 1], vs[i]);
                    let key = edge(u, v);
                    let span = spans.get_mut(&key).ok_or_else(internal)?;
                    let t = (f - lo) / (hi - lo);
                    if span.exact.is_none() {
                        span.preferred.push(if key[0] == u { t } else { 1.0 - t });
                    }
                }
            }
            let extra = divisions.saturating_sub(count);
            total = total.saturating_add(extra);
            if total > cap {
                return Err(Error::Limit(format!("{} exceeds the material surface facet limit", seed.label)));
            }
            for _ in 0..extra {
                let Some((_, key, length)) = free.pop() else {
                    return Err(Error::Invalid(format!("{} minimum exceeds the exact edge divisions", seed.label)));
                };
                let span = spans.get_mut(&key).ok_or_else(internal)?;
                span.count += 1;
                free.push(((f64::from_bits(length) / span.count as f64).to_bits(), key, length));
            }
        }
        // Exact prescriptions have already been checked and their points retained. Release
        // their borrows so each original ridge can collect its full sequence of shared nodes.
        let mut divisions = BTreeMap::new();
        for (ends, mut span) in spans {
            if !span.preferred.is_empty() {
                let [a, b] = [points.at(ends[0])?, points.at(ends[1])?];
                span.preferred.sort_by(f64::total_cmp);
                span.preferred.dedup_by(|a, b| (*a - *b).abs() <= gamma4());
                let breaks: Vec<_> = [0.0].into_iter().chain(span.preferred).chain([1.0]).collect();
                let count = span.count.max(breaks.len() - 1);
                total = total.saturating_add(count - span.count);
                if total > cap {
                    return Err(Error::Limit(format!("the shared edges require too many divisions for {limit} facets")));
                }
                points.require(count - 1)?;
                span.nodes.push(ends[0]);
                let mut parts = vec![1; breaks.len() - 1];
                let mut free = std::collections::BinaryHeap::new();
                for (i, w) in breaks.windows(2).enumerate() {
                    let h = |p| field.map_or(span.size, |f| span.size.min(f.size(p)));
                    let segment = [lerp(a, b, w[0]), lerp(a, b, w[1])];
                    let weight = crate::size::ideal_divisions(&h, &segment)?.to_bits();
                    free.push((weight, i, weight));
                }
                for _ in parts.len()..count {
                    let (_, i, weight) = free.pop().ok_or_else(internal)?;
                    parts[i] += 1;
                    free.push(((f64::from_bits(weight) / parts[i] as f64).to_bits(), i, weight));
                }
                for (w, n) in breaks.windows(2).zip(parts) {
                    if let Some(f) = field {
                        let h = |p| span.size.min(f.size(p));
                        let segment = [lerp(a, b, w[0]), lerp(a, b, w[1])];
                        for p in crate::size::divide_polyline(&h, &segment, n)?.into_iter().skip(1).take(n - 1) {
                            span.nodes.push(points.emit(p)?);
                        }
                    } else {
                        for i in 1..n {
                            let t = w[0] + (w[1] - w[0]) * (i as f64 / n as f64);
                            span.nodes.push(points.emit(lerp(a, b, t))?);
                        }
                    }
                    span.nodes.push(if w[1] == 1.0 { ends[1] } else { points.emit(lerp(a, b, w[1]))? });
                }
            }
            divisions.insert(ends, (span.size, span.count, span.nodes));
        }
        let mut splits = Splits::new();
        let copy_cap = cap.min(crate::delaunay::MAX_POINTS);
        let mut copies = 0usize;
        let mut reserve = |n: usize| -> Result<()> {
            copies = copies.saturating_add(n);
            if copies > copy_cap {
                return Err(Error::Limit(format!("expanded material rim subdivisions exceed the {copy_cap} entry limit")));
            }
            Ok(())
        };
        for ridge in self.0.values_mut() {
            let native = std::mem::take(&mut ridge.divided);
            for w in native.windows(2) {
                let ends = edge(w[0], w[1]);
                let (size, count, ids) = divisions.get_mut(&ends).ok_or_else(internal)?;
                if ids.is_empty() {
                    points.require(*count - 1)?;
                    let (a, b) = (points.at(w[0])?, points.at(w[1])?);
                    ids.push(w[0]);
                    if let Some(f) = field {
                        let h = |p| size.min(f.size(p));
                        let xyz = crate::size::divide_polyline(&h, &[a, b], *count)?;
                        for p in xyz.into_iter().skip(1).take(*count - 1) {
                            ids.push(points.emit(p)?);
                        }
                    } else {
                        for i in 1..*count {
                            let t = i as f64 / *count as f64;
                            ids.push(points.emit(std::array::from_fn(|k| a[k] + t * (b[k] - a[k])))?);
                        }
                    }
                    ids.push(w[1]);
                    if w[0] != ends[0] {
                        ids.reverse();
                    }
                }
                reserve(ids.len().saturating_sub(2))?;
                if w[0] == ends[0] {
                    ridge.divided.extend(ids.iter().take(ids.len() - 1));
                } else {
                    ridge.divided.extend(ids.iter().rev().take(ids.len() - 1));
                }
            }
            ridge.divided.push(*native.last().ok_or_else(internal)?);
            let locations: BTreeMap<u32, usize> = ridge.divided.iter().copied().enumerate().map(|(i, v)| (v, i)).collect();
            // Reuse the split index, retaining only endpoints required after division.
            ridge.seed_positions.clear();
            for &v in ridge.seeds.keys().flatten() {
                ridge.seed_positions.insert(v, *locations.get(&v).ok_or_else(internal)?);
            }
            for &e in &ridge.originals {
                let a = *locations.get(&e[0]).ok_or_else(internal)?;
                let b = *locations.get(&e[1]).ok_or_else(internal)?;
                if a.abs_diff(b) <= 1 {
                    continue;
                }
                let ids = ridge.divided.get(a.min(b)..=a.max(b)).ok_or_else(internal)?;
                match splits.entry(e) {
                    std::collections::btree_map::Entry::Vacant(slot) => {
                        reserve(ids.len())?;
                        slot.insert(if a > b { ids.iter().rev().copied().collect() } else { ids.to_vec() });
                    }
                    std::collections::btree_map::Entry::Occupied(slot) => {
                        let matches = if a > b { slot.get().iter().eq(ids.iter().rev()) } else { slot.get() == ids };
                        if !matches {
                            return Err(Error::Invalid("coincident trim segments demand incompatible subdivisions".into()));
                        }
                    }
                }
            }
        }
        Ok(splits)
    }
}

impl Patch {
    pub(super) fn new(
        points: &Points,
        [left, right]: [&[Tri]; 2],
        analytic: [Option<AnalyticSurface>; 2],
        size: f64,
        regions: [u32; 2],
        ridges: &mut Ridges,
        feature_corners: &BTreeSet<u32>,
    ) -> Result<Self> {
        let frame = match analytic {
            [None, None] => Frame::new(points, Frame::best_facet(points, left)?, None)?,
            [Some(a), Some(b)] => {
                // Each sample must be consistent with both CAD planes. Coverage
                // then depends on the projected trims, independent of diagonals.
                let first = *left.first().ok_or_else(internal)?;
                let frame = Frame::new(points, first, Some(a))?;
                let other = Frame::new(points, first, Some(b))?;
                for side in [left, right] {
                    frame.check_heights(points, side)?;
                    other.check_heights(points, side)?;
                }
                frame
            }
            _ => return Err(Error::Invalid("both faces need a CAD plane for an analytic interface".into())),
        };
        let (left_loops, left_planar) = frame.loops(points, left, frame.sense)?;
        let (right_loops, right_planar) = frame.loops(points, right, -frame.sense)?;
        let support = if left_planar && right_planar {
            Support::Plane(frame)
        } else {
            // The projected orientation check above already guarantees opposite winding.
            // Compare exact 3D IDs including multiplicity, independent of order and rotation.
            let keys = |ts: &[Tri]| {
                let mut keys = ts.to_vec();
                for tri in &mut keys {
                    tri.sort_unstable();
                }
                keys.sort_unstable();
                keys
            };
            if left.len() != right.len() || keys(left) != keys(right) {
                return Err(Error::Invalid("the faces have a gap, overlap, or different facets off the common plane".into()));
            }
            frame.check_heights(points, left)?;
            // Divide internal diagonals just like the rim, but keep them out of CAD seed matching.
            for (ts, sides) in [(left, regions), (right, [regions[1], regions[0]])] {
                for &[a, b, c] in ts {
                    for segment in [[a, b], [b, c], [c, a]] {
                        ridges.register(&segment, size, sides)?;
                    }
                }
            }
            Support::Facets(left.to_vec())
        };
        let chains = |loops: &[Vec<u32>], opposite: &[Vec<u32>]| -> Result<Vec<Vec<Vec<u32>>>> {
            let other: BTreeSet<u32> = opposite.iter().flatten().copied().collect();
            // On a CAD plane both sides may sample the same straight trim independently.
            // Compare spans between shared 3D anchors, keeping every feature corner. Each
            // side must independently pass the ordered interpolation check below, and the
            // resulting directed edges must still match exactly in reverse.
            let own: BTreeSet<_> = loops.iter().flatten().copied().collect();
            let mut edges = BTreeSet::new();
            for ids in opposite {
                let anchors: Vec<_> =
                    ids.iter().copied().filter(|v| analytic[0].is_none() || own.contains(v) || feature_corners.contains(v)).collect();
                for (&a, &b) in anchors.iter().zip(anchors.iter().cycle().skip(1)) {
                    if a != b {
                        edges.insert(edge(a, b));
                    }
                }
            }
            loops
                .iter()
                .map(|ids| {
                    let xyz = ids.iter().map(|&v| Point3::try_from(points.at(v)?)).collect::<Result<Vec<_>>>()?;
                    let n = ids.len();
                    let anchors: Vec<_> = (0..n).filter(|&i| other.contains(&ids[i])).collect();
                    let mut equivalent = BTreeSet::new();
                    for (&a, &b) in anchors.iter().zip(anchors.iter().cycle().skip(1)) {
                        if !edges.contains(&edge(ids[a], ids[b])) {
                            continue;
                        }
                        let (p, q) = (xyz[a].coords(), xyz[b].coords());
                        let k = longest_axis(p, q);
                        let d = sub(q, p);
                        let tolerance = edge_roundoff(p, q);
                        let mut prior = 0.0;
                        let along = (1..(b + n - a) % n).map(|j| (a + j) % n);
                        if along.clone().all(|i| {
                            if feature_corners.contains(&ids[i]) {
                                return false;
                            }
                            let r = xyz[i].coords();
                            let t = (r[k] - p[k]) / d[k];
                            let expected = lerp(p, q, t);
                            let good = t > prior && t < 1.0 && (0..3).all(|k| (r[k] - expected[k]).abs() <= tolerance[k]);
                            prior = t;
                            good
                        }) {
                            equivalent.extend(along);
                        }
                    }
                    let corners: Vec<usize> = (0..n)
                        .filter(|&i| {
                            let [a, b, c] = [&xyz[(i + n - 1) % n], &xyz[i], &xyz[(i + 1) % n]];
                            let straight = if let Support::Plane(frame) = &support {
                                orient2d_projected(a, b, c, frame.axis).is_zero()
                            } else {
                                crate::surface::intersect::is_degenerate([a, b, c])
                            };
                            !equivalent.contains(&i) && !straight
                        })
                        .collect();
                    if corners.len() < 3 {
                        return Err(Error::Invalid("a trim loop encloses no area".into()));
                    }
                    Ok(corners
                        .iter()
                        .enumerate()
                        .map(|(i, &first)| {
                            let last = corners[(i + 1) % corners.len()];
                            (0..=(last + n - first) % n).map(|j| ids[(first + j) % n]).collect()
                        })
                        .collect())
                })
                .collect()
        };
        let left = chains(&left_loops, &right_loops)?;
        let right = chains(&right_loops, &left_loops)?;
        let ends = |s: &[u32]| -> Result<Edge> { Ok([*s.first().ok_or_else(internal)?, *s.last().ok_or_else(internal)?]) };
        let edges = |loops: &[Vec<Vec<u32>>]| -> Result<Vec<Vec<Edge>>> { loops.iter().map(|l| l.iter().map(|s| ends(s)).collect()).collect() };
        let loops = edges(&left)?;
        let left_edges: BTreeSet<Edge> = loops.iter().flatten().copied().collect();
        let opposite: BTreeSet<Edge> = edges(&right)?.into_iter().flatten().map(|[a, b]| [b, a]).collect();
        if left_edges != opposite {
            return Err(Error::Invalid(
                "the full trimmed domains do not coincide (including holes); a gap, partial coverage or overlap remains".into(),
            ));
        }
        for (loops, sides) in [(left, regions), (right, [regions[1], regions[0]])] {
            for chain in loops.iter().flatten() {
                ridges.register(chain, size, sides)?;
            }
        }
        Ok(Self { support, loops, size })
    }

    pub(super) fn seed(
        &self,
        points: &Points,
        ridges: &mut Ridges,
        seed: &EdgeSeed,
        label: &str,
        limit: usize,
        work: &mut usize,
    ) -> Result<(Edge, Edge)> {
        if seed.constraint == SeedConstraint::Free
            || seed.count == 0
            || seed.count > fieldcraft_model::seeds::MAX_SEED_COUNT as usize
            || !(seed.tolerance >= 0.0 && seed.tolerance.is_finite())
            || seed.points.len() < 2
            || seed.points.iter().flatten().any(|x| !x.is_finite())
            || seed.bias.is_some_and(|b| !(1.0..=fieldcraft_model::seeds::MAX_BIAS_RATIO).contains(&b.ratio))
        {
            return Err(Error::Invalid(format!("invalid prescribed CAD edge seed '{}'", seed.name)));
        }
        if seed.count > limit {
            return Err(Error::Limit(format!("seed '{}' exceeds the facet limit", seed.name)));
        }
        let first = *seed.points.first().ok_or_else(internal)?;
        let last = *seed.points.last().ok_or_else(internal)?;
        // The current patch constraints apply to a straight CAD edge. Classify that
        // geometry before the user tolerance can accidentally select a nearby chord.
        let scale = seed.points.iter().flatten().map(|x| x.abs()).fold(0.0, f64::max);
        let error = 2.0 * gamma4() * (scale + dist(first, last));
        if first == last || seed.points.iter().any(|&p| crate::seeds::distance_to(&[first, last], p) > error) {
            return Err(Error::Unsupported(format!("seed '{}' is on a curved trim edge; joint meshing supports seeded straight edges", seed.name)));
        }
        let mut matched = None;
        let mut best = f64::INFINITY;
        let mut tied = false;
        for &[a, b] in self.loops.iter().flatten() {
            let key = edge(a, b);
            let ridge = ridges.0.get(&key).ok_or_else(internal)?;
            charge(work, ridge.vertices.len().saturating_mul(2).saturating_add(seed.points.len()))?;
            // Maximal straight chains determine coverage, but a CAD edge ends at any native
            // trim vertex. Resolve both actual CAD endpoints, including collinear interior ones.
            let endpoint = |p: [f64; 3]| -> Result<Option<u32>> {
                let mut best = None;
                let mut distance = f64::INFINITY;
                for &v in ridge.vertices.keys() {
                    let d = dist(points.at(v)?, p);
                    if d > seed.tolerance {
                        continue;
                    }
                    if d < distance {
                        best = Some(v);
                        distance = d;
                    } else if d == distance {
                        best = None;
                    }
                }
                Ok(best)
            };
            let (Some(x), Some(y)) = (endpoint(first)?, endpoint(last)?) else { continue };
            if x == y {
                continue;
            }
            let sub = edge(x, y);
            let line = [points.at(sub[0])?, points.at(sub[1])?];
            if crate::seeds::matches(seed, &line, 0.0).is_some() && seed.points.iter().all(|&p| crate::seeds::distance_to(&line, p) <= seed.tolerance)
            {
                let score = dist(first, points.at(x)?) + dist(last, points.at(y)?);
                if score < best {
                    matched = Some((key, sub, x != sub[0]));
                    best = score;
                    tied = false;
                } else if score == best {
                    tied = true;
                }
            }
        }
        if tied {
            return Err(Error::Invalid(format!("edge seed '{}' matches several trim edges equally", seed.name)));
        }
        let (key, ends, reversed) =
            matched.ok_or_else(|| Error::Invalid(format!("edge seed '{}' does not match one straight trim subchain", seed.name)))?;
        // Express both prescriptions in the same orientation before evaluating the spacing.
        let bias = seed.bias.map(|mut b| {
            if reversed {
                b.toward = match b.toward {
                    BiasToward::Start => BiasToward::End,
                    BiasToward::End => BiasToward::Start,
                    BiasToward::Both => BiasToward::Both,
                };
            }
            b
        });
        let fractions = fieldcraft_model::seeds::spacing(seed.count as u32, bias);
        let ps = ridges.0.get_mut(&key).ok_or_else(internal)?.seeds.entry(ends).or_default();
        let minimum = seed.constraint == SeedConstraint::Min;
        if !minimum && let Some(other) = ps.iter_mut().find(|p| !p.minimum) {
            if other.fractions != fractions {
                return Err(Error::Invalid(format!("conflicting exact edge divisions: {} and {}", other.label, seed.describe())));
            }
            other.tolerance = other.tolerance.min(seed.tolerance);
        } else {
            ps.push(Prescription {
                label: format!("{label}, {}", seed.describe()),
                fractions,
                tolerance: seed.tolerance,
                minimum,
                biased: bias.is_some_and(|b| b.ratio > 1.0),
            });
        }
        Ok((key, if reversed { [ends[1], ends[0]] } else { ends }))
    }

    pub(super) fn triangulate(
        &self,
        points: &mut Points,
        ridges: &Ridges,
        remaining: usize,
        field: Option<&dyn crate::size::SizeField>,
    ) -> Result<Vec<Tri>> {
        match &self.support {
            Support::Plane(frame) => frame.triangulate(&self.loops, self.size, points, ridges, remaining, field),
            Support::Facets(facets) => {
                if facets.len() > remaining {
                    return Err(Error::Limit(format!("the material interface exceeds the remaining {remaining} facets")));
                }
                let mut out = Vec::new();
                for &tri @ [a, b, c] in facets {
                    fieldcraft_model::progress::check()?;
                    let frame = Frame::new(points, tri, None)?;
                    let ring = vec![[a, b], [b, c], [c, a]];
                    out.extend(frame.triangulate(&[ring], self.size, points, ridges, remaining - out.len(), field)?);
                }
                Ok(out)
            }
        }
    }
}

impl Frame {
    fn triangulate(
        &self,
        trim: &[Vec<Edge>],
        size: f64,
        points: &mut Points,
        ridges: &Ridges,
        remaining: usize,
        field: Option<&dyn crate::size::SizeField>,
    ) -> Result<Vec<Tri>> {
        let mut boundary = Vec::new();
        let mut loops = Vec::new();
        for edges in trim {
            let mut ring = Vec::new();
            for &[a, b] in edges {
                let key = edge(a, b);
                let r = ridges.0.get(&key).ok_or_else(internal)?;
                let mut ids = r.divided.clone();
                if a != key[0] {
                    ids.reverse();
                }
                ids.pop();
                for id in ids {
                    boundary.push(id);
                    ring.push(self.project(points.at(id)?));
                }
            }
            loops.push(ring);
        }
        if boundary.len().saturating_sub(2) > remaining {
            return Err(Error::Limit(format!("the material interface exceeds the remaining {remaining} facets")));
        }
        // Orthogonal coordinate projection contracts lengths by at most this factor; use its
        // smaller singular value so the lifted triangles meet the finer physical target.
        let component = self.normal[self.axis.index()].abs();
        let normal_length = norm(self.normal);
        let projected = |p: [f64; 3]| {
            let h = field.map_or(size, |f| size.min(f.size(self.lift([p[0], p[1]]))));
            h * component / normal_length
        };
        let mesh = free_tri_mesh_with_budget(&loops, &projected, &QuadOptions { max_elements: remaining, ..Default::default() }, points.remaining())?;
        let mut ids: Vec<_> = boundary.into_iter().map(Some).collect();
        ids.resize(mesh.nodes.len(), None);
        let mut lift = |v: u32| -> Result<u32> {
            let slot = ids.get_mut(v as usize).ok_or_else(internal)?;
            if let Some(id) = *slot {
                return Ok(id);
            }
            // The planar triangulation also stores enclosing vertices. Only vertices
            // referenced by the retained triangles belong to the assembled PLC.
            let p = *mesh.nodes.get(v as usize).ok_or_else(internal)?;
            let id = points.emit(self.lift(p))?;
            *slot = Some(id);
            Ok(id)
        };
        mesh.triangles
            .into_iter()
            .map(|[a, b, c]| {
                let mut t = [lift(a)?, lift(b)?, lift(c)?];
                if self.sense == Sign::Negative {
                    t.swap(1, 2);
                }
                Ok(t)
            })
            .collect()
    }
}

/// Subdivide only the edges changed by an interface. The fan over each original edge uses the
/// existing opposite vertex and keeps all previously introduced edge segments.
pub(super) fn split_triangle(tri: Tri, splits: &Splits) -> Result<Vec<Tri>> {
    let mut tris = vec![tri];
    for [a, b] in [[tri[0], tri[1]], [tri[1], tri[2]], [tri[2], tri[0]]] {
        let key = edge(a, b);
        let Some(ids) = splits.get(&key) else { continue };
        let (at, c) = tris
            .iter()
            .enumerate()
            .find_map(|(i, t)| (0..3).find(|&k| t[k] == a && t[(k + 1) % 3] == b).map(|k| (i, t[(k + 2) % 3])))
            .ok_or_else(internal)?;
        tris.swap_remove(at);
        for w in ids.windows(2) {
            tris.push(if a == key[0] { [w[0], w[1], c] } else { [w[1], w[0], c] });
        }
    }
    Ok(tris)
}

#[cfg(test)]
#[path = "patch_tests.rs"]
mod tests;
