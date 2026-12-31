//! The aligned method's points (#1402, option C of #1353): one front over a face, whose points
//! stand a size apart along the directions of the cross field.
//!
//! **Method.** Delquad (J.-F. Remacle, F. Henrotte, T. Carrier-Baudouin, E. Béchet, E. Marchandise,
//! C. Geuzaine, T. Mouton, *A frontal Delaunay quad mesh generator using the L∞ norm*, IJNME
//! 94(5):494–512, 2013, DOI [10.1002/nme.4458](https://doi.org/10.1002/nme.4458); the paper only)
//! places points so that the triangles between them are right isosceles ones, two of which make a
//! near-square: it measures lengths in the L∞ norm of the local cross. The front here is the point
//! form of that: from every point, starting with the boundary's nodes, the four points a size
//! away along the cross are proposed in turn, and one is taken when no point taken before is
//! nearer than `size/√2` in the L∞ norm of the cross there. That bound is where one point more is
//! as far from the size as one less: an edge of length L halved is off by the ratio 2·size/L, left
//! whole by L/size, and the two are equal at L = √2·size, whose halves are size/√2. First come, first served, so rows start at
//! every curve and run parallel to it, and fronts meet in the middle of the face; the field method
//! ([`super::lattice`]) instead fits one lattice over the whole shell and lets rows break where it
//! must.
//!
//! The points then go the field method's way: triangulated exactly in the face's chart, gaps
//! filled, and the triangles paired. A step is taken in the chart, through the triangle its start
//! lies in, and its length on the face corrected once.
//!
//! The front visits points in the order they were taken and directions in a fixed one, on one
//! thread, so the points are the same on every run; it stops at a given number.

use std::collections::VecDeque;

use super::field::CrossField;
use super::lattice::{Candidate, Grid, combine};
use crate::quad::curved::Chart;
use crate::vec3::{add, cross, dist, dot, scale, sub, unit};
use crate::{Error, Result};

type P = [f64; 3];

/// How near two points may be, in sizes, in the L∞ norm of the cross.
const NEAREST: f64 = std::f64::consts::FRAC_1_SQRT_2;
/// Points between looks at a cancel.
const GRAIN: usize = 1024;

/// A face to place points on, in its own numbering.
pub(super) struct Front<'a> {
    pub(super) chart: &'a Chart<'a>,
    pub(super) points: &'a [P],
    pub(super) triangles: &'a [[u32; 3]],
    /// Each of its points' vertex in the field.
    pub(super) vertex: &'a [u32],
    pub(super) field: &'a CrossField,
    pub(super) size: f64,
}

/// A point of the front: its place on the face and in the chart, its triangle, and the cross.
#[derive(Clone, Copy)]
struct Node {
    p: P,
    uv: [f64; 2],
    triangle: usize,
    axes: [P; 2],
}

impl Front<'_> {
    /// The front's points, from the boundary's nodes `start` in order; `None` when there would be
    /// more than `most`. `crowded` says whether a point is too near the boundary.
    pub(super) fn points(&self, start: &[u32], crowded: &dyn Fn(P) -> bool, most: usize) -> Result<Option<Vec<Candidate>>> {
        let mut taken: Vec<P> = Vec::new();
        let mut near = Grid::new(self.size);
        let mut front: VecDeque<Node> = VecDeque::new();
        for &v in start {
            let (Some(&p), Some(uv)) = (self.points.get(v as usize), self.chart.vertex(v)) else {
                return Err(Error::Failed("a boundary node has no place in the chart".into()));
            };
            near.insert_box(p, p, taken.len());
            taken.push(p);
            if let Some(node) = self.node(uv)? {
                front.push_back(Node { p, ..node });
            }
        }
        let mut out: Vec<Candidate> = Vec::new();
        let mut visited = 0usize;
        while let Some(at) = front.pop_front() {
            if visited.is_multiple_of(GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            visited += 1;
            let [a, b] = at.axes;
            for d in [a, b, scale(a, -1.0), scale(b, -1.0)] {
                let Some(new) = self.step(&at, d)? else { continue };
                if crowded(new.p) {
                    continue;
                }
                // The cubes around a point hold every one within the size of it, and √2 · NEAREST = 1.
                let close = near.near(new.p).filter_map(|k| taken.get(k)).any(|&q| {
                    let e = sub(q, new.p);
                    dist(q, new.p) < self.size && new.axes.iter().all(|&x| dot(e, x).abs() < NEAREST * self.size)
                });
                if close {
                    continue;
                }
                if out.len() >= most {
                    return Ok(None);
                }
                near.insert_box(new.p, new.p, taken.len());
                taken.push(new.p);
                let from = self.triangles.get(new.triangle).copied().unwrap_or([0; 3]);
                let from = from.map(|v| self.vertex.get(v as usize).copied().unwrap_or(u32::MAX));
                out.push(Candidate { p: new.p, uv: new.uv, from });
                front.push_back(new);
            }
        }
        Ok(Some(out))
    }

    /// The corners of triangle `t` on the face and in the chart.
    fn corners(&self, t: usize) -> Option<([P; 3], [[f64; 2]; 3])> {
        let tri = *self.triangles.get(t)?;
        let [Some(&a), Some(&b), Some(&c)] = tri.map(|v| self.points.get(v as usize)) else { return None };
        let [Some(u), Some(v), Some(w)] = tri.map(|v| self.chart.vertex(v)) else { return None };
        Some(([a, b, c], [u, v, w]))
    }

    /// The point of the face at `uv` with its cross; none outside the face, or where the field
    /// has no direction.
    fn node(&self, uv: [f64; 2]) -> Result<Option<Node>> {
        if !uv.iter().all(|x| x.is_finite()) {
            return Ok(None);
        }
        let (triangle, l) = self.chart.locate(uv)?;
        if l.iter().any(|&x| x < -super::lattice::INSIDE) {
            return Ok(None);
        }
        let Some((x, _)) = self.corners(triangle) else { return Ok(None) };
        let p = add(add(scale(x[0], l[0]), scale(x[1], l[1])), scale(x[2], l[2]));
        Ok(self.cross_at(triangle, x, l).map(|axes| Node { p, uv, triangle, axes }))
    }

    /// The cross at barycentric coordinates `l` of triangle `t` with corners `x`: the mean of its
    /// corners' directions, each turned by the quarter turns that bring it nearest the heaviest
    /// corner's.
    fn cross_at(&self, t: usize, x: [P; 3], l: [f64; 3]) -> Option<[P; 2]> {
        let n = unit(cross(sub(x[1], x[0]), sub(x[2], x[0])))?;
        let tri = *self.triangles.get(t)?;
        let direction = |k: usize| -> Option<P> {
            let v = *self.vertex.get(tri[k] as usize)?;
            let o = *self.field.directions.get(v as usize)?;
            unit(sub(o, scale(n, dot(o, n))))
        };
        let heaviest = (0..3).fold(0, |m, k| if l[k] > l[m] { k } else { m });
        let first = direction(heaviest)?;
        let mut sum = [0.0; 3];
        for (k, weight) in l.into_iter().enumerate() {
            let Some(o) = direction(k) else { continue };
            let turned = cross(n, o);
            let (along, across) = (dot(o, first), dot(turned, first));
            let nearest = if along.abs() >= across.abs() { scale(o, along.signum()) } else { scale(turned, across.signum()) };
            sum = add(sum, scale(nearest, weight.max(0.0)));
        }
        let a = unit(sum)?;
        Some([a, cross(n, a)])
    }

    /// The point a size from `at` along the unit `d`, a tangent of its triangle.
    fn step(&self, at: &Node, d: P) -> Result<Option<Node>> {
        let Some((x, w)) = self.corners(at.triangle) else { return Ok(None) };
        // The chart's map is linear in a triangle: `d` as a combination of its edges, there.
        let (e, f) = (sub(x[1], x[0]), sub(x[2], x[0]));
        let (ee, ef, ff, de, df) = (dot(e, e), dot(e, f), dot(f, f), dot(d, e), dot(d, f));
        let det = ee * ff - ef * ef;
        if !(det > 0.0) {
            return Ok(None);
        }
        let (s, t) = ((de * ff - df * ef) / det, (df * ee - de * ef) / det);
        let along = combine(w, [-s - t, s, t]);
        let reach = |h: f64| [at.uv[0] + h * along[0], at.uv[1] + h * along[1]];
        let Some(first) = self.node(reach(self.size))? else { return Ok(None) };
        // The chart stretches otherwise further on: the length on the face, corrected once.
        let l = dist(first.p, at.p);
        if !(l > 0.0) {
            return Ok(None);
        }
        self.node(reach(self.size * (self.size / l)))
    }
}
