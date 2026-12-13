//! Mapped quadrilaterals on the four-sided faces of an all-quad shell mesh.
//!
//! A face whose triangles form a disk bounded by one loop that turns at exactly four corners
//! (vertices where the boundary turns by more than [`super::ShellOptions::corner_angle`], as
//! [`Work::classify`] finds corners) has four sides. Opposite sides must have equal counts: the
//! counts start from the remeshed triangles' (about the length over twice the size) and the
//! shorter side of a pair takes the larger count, its longest edges split, the splits carried to
//! every face on those edges, until no pair differs (at most [`MAX_SUBPASSES`] rounds; a face
//! still unequal then keeps the triangles' method). Every curve along a mapped face's sides then
//! has its nodes spaced evenly by arc length (a move that would fold a triangle is not made), so
//! opposite sides of a rectangle carry the same spacing.
//!
//! The face is then the transfinite (Coons) grid of its four sides (W. J. Gordon, C. A. Hall,
//! *Construction of curvilinear co-ordinate systems and applications to mesh generation*, IJNME
//! 7(4):461–477, 1973; [`crate::quad::transfinite_grid`]) on the side nodes the split gives every
//! face (each triangle edge and its midpoint), so it conforms with its neighbours whichever
//! method they use. The interior nodes go onto the face (its exact surface when known). A grid
//! with a corner that does not turn left about the face normal is not used: the face keeps the
//! triangles' method.

use std::collections::{BTreeMap, BTreeSet};

use super::{MAX_SUBPASSES, Place, Work, edge_groups, edge_list, index};
use crate::Result;
use crate::predicates::{Sign, corner_turn_sign};
use crate::quad::transfinite_grid;
use crate::vec3::{dist, dot, norm, sub};

type P = [f64; 3];

/// A four-sided face: each side runs from one corner to the next with the face on its left
/// (the order of the face's triangles), the first side from the loop's first corner.
pub(super) struct Sided {
    pub face: u32,
    pub sides: [Vec<u32>; 4],
}

impl Sided {
    /// Whether opposite sides have the same number of edges.
    fn balanced(&self) -> bool {
        self.sides[0].len() == self.sides[2].len() && self.sides[1].len() == self.sides[3].len()
    }
}

/// A mapped grid's quadrilaterals, each with the curve of its element edges 1–4 on the face's
/// boundary (`None` inside the face or on no known curve).
pub(super) type Grid = Vec<([u32; 4], [Option<u32>; 4])>;

impl Work<'_> {
    /// The four-sided faces (of `only`, when given), by face number.
    fn four_sided(&self, cos_corner: f64, only: Option<&BTreeSet<u32>>) -> Vec<Sided> {
        let mut by_face: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (t, &f) in self.face.iter().enumerate() {
            if only.is_none_or(|o| o.contains(&f)) {
                by_face.entry(f).or_default().push(t);
            }
        }
        by_face.into_iter().filter_map(|(f, tris)| self.sided(f, &tris, cos_corner)).collect()
    }

    /// Face `f` (its triangles `tris`) as a [`Sided`], when it is a disk with four corners.
    fn sided(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Sided> {
        // Each edge of the face's triangles: its uses and its direction in the last one.
        let mut uses: BTreeMap<(u32, u32), (usize, (u32, u32))> = BTreeMap::new();
        let mut vertices: BTreeSet<u32> = BTreeSet::new();
        for &t in tris {
            let tri = self.tris.get(t)?;
            for k in 0..3 {
                let (u, v) = (tri[k], tri[(k + 1) % 3]);
                vertices.insert(u);
                let e = uses.entry((u.min(v), u.max(v))).or_insert((0, (u, v)));
                e.0 += 1;
                e.1 = (u, v);
            }
        }
        // A disk: one boundary loop and Euler characteristic 1.
        if vertices.len() + tris.len() != uses.len() + 1 || uses.values().any(|e| e.0 > 2) {
            return None;
        }
        let mut next: BTreeMap<u32, u32> = BTreeMap::new();
        for &(n, (u, v)) in uses.values() {
            if n == 1 && next.insert(u, v).is_some() {
                return None;
            }
        }
        let (&start, _) = next.iter().next()?;
        let mut cycle = vec![start];
        let mut v = start;
        for _ in 0..next.len() {
            v = *next.get(&v)?;
            if v == start {
                break;
            }
            cycle.push(v);
        }
        if v != start || cycle.len() != next.len() {
            return None;
        }
        let n = cycle.len();
        let corners: Vec<usize> = (0..n)
            .filter(|&i| {
                let (a, p, b) = (cycle[(i + n - 1) % n], cycle[i], cycle[(i + 1) % n]);
                let (d1, d2) = (sub(self.pt(p), self.pt(a)), sub(self.pt(b), self.pt(p)));
                let l = norm(d1) * norm(d2);
                self.place_of(p) == Place::Corner && !(l > 0.0 && dot(d1, d2) >= cos_corner * l)
            })
            .collect();
        let [c0, c1, c2, c3] = corners.as_slice() else { return None };
        let side = |from: usize, to: usize| -> Vec<u32> {
            let len = (to + n - from) % n;
            (0..=len).map(|k| cycle[(from + k) % n]).collect()
        };
        Some(Sided { face: f, sides: [side(*c0, *c1), side(*c1, *c2), side(*c2, *c3), side(*c3, *c0)] })
    }

    /// The four-sided faces with opposite sides made equal, their curves' nodes spaced evenly.
    pub(super) fn sided_faces(&mut self, corner_angle: f64) -> Result<Vec<Sided>> {
        let cos_corner = libm::cos(corner_angle.to_radians());
        let mut sided = self.four_sided(cos_corner, None);
        let candidates: BTreeSet<u32> = sided.iter().map(|s| s.face).collect();
        for _ in 0..MAX_SUBPASSES {
            // The shorter side of each unequal pair: its longest edges, as many as it lacks.
            let mut wanted: BTreeSet<(u32, u32)> = BTreeSet::new();
            for s in &sided {
                for k in 0..2 {
                    let (a, b) = (&s.sides[k], &s.sides[k + 2]);
                    let short = if a.len() < b.len() { a } else { b };
                    let mut edges: Vec<(f64, u32, u32)> =
                        short.windows(2).map(|w| (dist(self.pt(w[0]), self.pt(w[1])), w[0].min(w[1]), w[0].max(w[1]))).collect();
                    edges.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
                    wanted.extend(edges.into_iter().take(a.len().abs_diff(b.len())).map(|e| (e.1, e.2)));
                }
            }
            if wanted.is_empty() {
                break;
            }
            let edges = edge_list(&self.tris);
            let picked: Vec<(u32, u32, std::ops::Range<usize>)> =
                edge_groups(&edges).into_iter().filter(|(a, b, _)| wanted.contains(&(*a, *b))).collect();
            self.split_apart(&edges, picked.into_iter())?;
            sided = self.four_sided(cos_corner, Some(&candidates));
        }
        sided.retain(Sided::balanced);
        self.space_curves(&sided);
        Ok(sided)
    }

    /// Space evenly, by arc length, the nodes of every curve along the sides of `sided`.
    fn space_curves(&mut self, sided: &[Sided]) {
        let around = self.vertex_tris();
        let mut done: BTreeSet<u32> = BTreeSet::new();
        for side in sided.iter().flat_map(|s| s.sides.iter()) {
            // The runs of the side along one curve, each from corner to corner.
            let mut i = 0;
            while i + 1 < side.len() {
                let c = self.edge_curve(side[i], side[i + 1]);
                let mut j = i + 1;
                while j + 1 < side.len() && self.edge_curve(side[j], side[j + 1]) == c {
                    j += 1;
                }
                if let (Some(c), Some(run)) = (c, side.get(i..=j))
                    && done.insert(c)
                {
                    self.space_run(c, run, &around);
                }
                i = j;
            }
        }
    }

    /// Move the nodes inside `run` (the nodes of curve `c`, end to end) to even arc-length
    /// steps along the curve, each where its triangles (`around`) keep their facing and area.
    fn space_run(&mut self, c: u32, run: &[u32], around: &super::Rows) {
        let (Some(&first), Some(&last)) = (run.first(), run.last()) else { return };
        if self.place_of(first) != Place::Corner || self.place_of(last) != Place::Corner {
            return;
        }
        let Some(curve) = self.curves.get(c as usize) else { return };
        if curve.closed {
            return;
        }
        let (Some(&p0), Some(&pn)) = (curve.points.first(), curve.points.last()) else { return };
        let mut poly = curve.points.clone();
        if dist(self.pt(first), pn) < dist(self.pt(first), p0) {
            poly.reverse();
        }
        let mut along = vec![0.0];
        for w in poly.windows(2) {
            along.push(along.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
        }
        let total = along.last().copied().unwrap_or(0.0);
        let m = run.len().saturating_sub(1);
        if !(total > 0.0) || m < 2 || poly.len() < 2 {
            return;
        }
        for (i, &v) in run.iter().enumerate().take(m).skip(1) {
            if self.place_of(v) != Place::Curve(c) {
                continue;
            }
            let s = total * i as f64 / m as f64;
            let k = along.partition_point(|&x| x <= s).clamp(1, poly.len() - 1);
            let (Some(&a), Some(&b), Some(&la), Some(&lb)) = (poly.get(k - 1), poly.get(k), along.get(k - 1), along.get(k)) else { continue };
            let t = if lb > la { ((s - la) / (lb - la)).clamp(0.0, 1.0) } else { 0.0 };
            let p = [0, 1, 2].map(|x| a[x] + t * (b[x] - a[x]));
            if self.keeps_triangles(v, p, around.of(v), &[])
                && let Some(x) = self.points.get_mut(v as usize)
            {
                *x = p;
            }
        }
    }

    /// The mapped grid of `s` on its side nodes and their midpoints (made in `mids`, as the split
    /// makes them), or `None` when a corner of it would not turn left about the face normal.
    pub(super) fn mapped_grid(
        &mut self,
        s: &Sided,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = s.face;
        // Each side's nodes with the midpoints, and the curve of each half edge.
        let mut nodes: [Vec<u32>; 4] = Default::default();
        let mut halves: [Vec<Option<u32>>; 4] = Default::default();
        for k in 0..4 {
            for w in s.sides[k].windows(2) {
                let (a, b) = (w[0], w[1]);
                let m = self.midpoint(a, b, f, curve_of, mids)?;
                let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
                nodes[k].extend([a, m]);
                halves[k].extend([c, c]);
            }
            if let Some(&last) = s.sides[k].last() {
                nodes[k].push(last);
            }
        }
        let [bottom, right, mut top, mut left] = nodes;
        let [hb, hr, mut ht, mut hl] = halves;
        top.reverse();
        left.reverse();
        ht.reverse();
        hl.reverse();
        if bottom.len() != top.len() || left.len() != right.len() || bottom.len() < 2 || left.len() < 2 {
            return Ok(None);
        }
        let (nu, nv) = (bottom.len() - 1, left.len() - 1);
        let at = |ids: &[u32]| ids.iter().map(|&v| self.pt(v)).collect::<Vec<P>>();
        let grid = transfinite_grid(&at(&bottom), &at(&right), &at(&top), &at(&left))?;
        // The side nodes keep their ids; the interior ones go onto the face.
        let side_id = |i: usize, j: usize| -> Option<u32> {
            match (i, j) {
                (_, 0) => bottom.get(i).copied(),
                (_, _) if j == nv => top.get(i).copied(),
                (0, _) => left.get(j).copied(),
                (_, _) if i == nu => right.get(j).copied(),
                _ => None,
            }
        };
        let mut pos: Vec<P> = Vec::with_capacity(grid.len());
        for j in 0..=nv {
            for i in 0..=nu {
                pos.push(match side_id(i, j) {
                    Some(v) => self.pt(v),
                    None => self.on_geometry(Place::Face(f), grid.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3])),
                });
            }
        }
        let corner = |i: usize, j: usize| [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| b * (nu + 1) + a);
        for j in 0..nv {
            for i in 0..nu {
                let c = corner(i, j).map(|k| pos.get(k).copied().unwrap_or([0.0; 3]));
                for k in 0..4 {
                    let Some(n) = self.face_normal_at(f, c[k]) else { return Ok(None) };
                    if corner_turn_sign(c[(k + 3) % 4], c[k], c[(k + 1) % 4], n)? != Sign::Positive {
                        return Ok(None);
                    }
                }
            }
        }
        let mut ids: Vec<u32> = Vec::with_capacity(pos.len());
        for j in 0..=nv {
            for i in 0..=nu {
                ids.push(match side_id(i, j) {
                    Some(v) => v,
                    None => {
                        let v = index(self.points.len())?;
                        self.points.push(pos.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3]));
                        self.place.push(Place::Face(f));
                        v
                    }
                });
            }
        }
        let mut out = Grid::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let q = corner(i, j).map(|k| ids.get(k).copied().unwrap_or(0));
                let on = |h: &[Option<u32>], k: usize, edge: bool| if edge { h.get(k).copied().flatten() } else { None };
                out.push((q, [on(&hb, i, j == 0), on(&hr, j, i + 1 == nu), on(&ht, i, j + 1 == nv), on(&hl, j, i == 0)]));
            }
        }
        Ok(Some(out))
    }
}
