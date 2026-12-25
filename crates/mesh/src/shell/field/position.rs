//! The position field over a whole shell: at every vertex, a point of a square lattice of spacing
//! `size` whose axes are the vertex's cross ([`super::cross_field`]), placed so that neighbouring
//! lattices agree. The lattice points are where option D of #1353 puts its nodes
//! ([`crate::shell`], `"method": "field"`).
//!
//! **Method.** The extrinsic position field of W. Jakob, M. Tarini, D. Panozzo and
//! O. Sorkine-Hornung, *Instant field-aligned meshes*, ACM TOG 34(6), 2015, §3.3 (DOI
//! [10.1145/2816795.2818078](https://doi.org/10.1145/2816795.2818078)), implemented from the
//! paper only (its code belongs to a meshing application, which AGENTS.md forbids adapting).
//! A vertex `i` at `vᵢ` with normal `nᵢ` and cross direction `oᵢ` carries a point `pᵢ` of its
//! tangent plane; its lattice is `pᵢ + size·(a·oᵢ + b·(nᵢ × oᵢ))` for whole numbers `a`, `b`. Two
//! neighbours are compared at the point `q` nearest the middle of their edge on both tangent
//! planes: each lattice is moved by whole steps to the cell around `q`, and of the cell's four
//! corners of each, the two nearest each other are the pair that should coincide. A vertex's new
//! point is the weighted average of those pairs (each neighbour matched against the average so
//! far, the first against its own point), put back in its tangent plane and moved by whole steps
//! to the lattice point nearest the vertex. It runs coarse to fine on the orientation field's
//! hierarchy, with the same colour phases, sweep caps and tolerance.
//!
//! **What differs from the paper, and why.**
//! - *Curves are hard isolines.* At a vertex inside a curve the cross follows the curve's tangent
//!   exactly ([`super`]); its lattice point is put on the line through the vertex along it, so one
//!   lattice line lies on the curve. A corner holds a lattice point. The paper's constraints are
//!   soft. On a coarse level a vertex that merges a corner keeps a lattice point there, and one
//!   that merges curve vertices a line along its constraint through their mean.
//! - *The orientation on coarse levels* is the mesh's own field carried up the hierarchy: each
//!   coarse direction the members' directions averaged as crosses in its tangent plane (a
//!   curve's direction where one fixes it), so the positions on every level follow the field the
//!   mesh ends with.
//! - *Deterministic and GPU-ready* as the orientation field is: the start is each vertex's own
//!   point, each phase reads only other colours' points, and the arithmetic is `+ − × ÷`, `floor`
//!   and `round` (exact in IEEE 754), so the field is the same bit for bit on every platform and
//!   thread count. A level is flat arrays (points, normals, directions, pins and the weighted
//!   neighbour rows), and a phase is a pure function of them ([`update`]), one compute dispatch
//!   for a device (#1463).
//! - *Bounded.* At most [`FieldOptions::max_sweeps`] sweeps per level; a level has settled when
//!   its points move by less than [`FieldOptions::tolerance`] of the spacing in a sweep (root mean
//!   square, a move by whole lattice steps counting as none).

use super::{CrossField, FieldInput, FieldOptions, ISOLATED, Level, Pin, X, any_tangent, carry, compat, device, orient, prepare, tangent, turn};
use crate::vec3::{add, cross, dot, scale, sub};
use crate::{Error, Result};

type P = [f64; 3];

/// What the position field's smoothing did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PositionReport {
    /// Gauss–Seidel sweeps, over all levels.
    pub sweeps: usize,
    /// Levels whose sweeps reached [`FieldOptions::max_sweeps`] before settling.
    pub stopped: usize,
    /// The points' move in the last sweep on the mesh's own level, in lattice steps (root mean
    /// square, whole steps left out).
    pub change: f64,
    /// The levels the field device swept ([`super::FieldBackend::Device`]).
    pub device_levels: usize,
}

/// A position field: per vertex, one point of its lattice, in its tangent plane, the lattice
/// point nearest it (on the curve through it, or at it for a corner, where curves pin it).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PositionField {
    /// The lattice's spacing.
    pub size: f64,
    pub positions: Vec<P>,
    pub report: PositionReport,
}

/// The orientation field and the position field made on it.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Fields {
    pub cross: CrossField,
    pub position: PositionField,
}

/// The cross field of `input` ([`super::cross_field`], the same bit for bit) and its position
/// field for a lattice of spacing `size`.
pub fn fields(input: &FieldInput, options: &FieldOptions, size: f64) -> Result<Fields> {
    fields_on(input, options, size, || device::open(options.backend))
}

/// [`fields`] on the device `open` gives (none: the CPU), opened once the input is checked; both
/// fields sweep on it.
pub(crate) fn fields_on(
    input: &FieldInput,
    options: &FieldOptions,
    size: f64,
    open: impl FnOnce() -> Result<Option<Box<dyn device::FieldDevice>>>,
) -> Result<Fields> {
    if !(size > 0.0 && size.is_finite() && size <= fieldcraft_model::MAX_COORD) {
        return Err(Error::invalid(crate::message!["the lattice spacing must be a positive length, got ", crate::message::length(size)]));
    }
    let prepared = prepare(input, options)?;
    // A lattice with more steps across a connected piece of the mesh than elements are allowed is
    // refused: its spacing is below anything the mesh can resolve. The gap between two pieces
    // holds no lattice, so it does not count.
    if prepared.levels.first().map_or(0.0, |(fine, _)| widest_piece(fine)) / size > options.max_elements as f64 {
        return Err(Error::limit(crate::message![
            "a lattice spacing of ",
            crate::message::length(size),
            format!(" takes more steps across a piece of the mesh than the {} elements allowed", options.max_elements)
        ]));
    }
    fieldcraft_model::progress::check()?;
    let mut dev = open()?;
    let cross = orient(&prepared, options, &mut dev)?;
    fieldcraft_model::progress::stage("position field", None, "");
    let levels = &prepared.levels;

    // The directions on every level: the mesh's field carried up.
    let mut dirs: Vec<Vec<P>> = Vec::with_capacity(levels.len());
    dirs.push(cross.directions.clone());
    for k in 1..levels.len() {
        let (Some((fine, up)), Some((coarse, _)), Some(below)) = (levels.get(k - 1), levels.get(k), dirs.last()) else { break };
        let up_dirs = restrict(fine, up, coarse, below);
        dirs.push(up_dirs);
    }

    let tolerance = options.tolerance * options.tolerance;
    let mut report = PositionReport::default();
    let mut pos: Vec<P> = Vec::new();
    for (k, (level, up)) in levels.iter().enumerate().rev() {
        let o = dirs.get(k).map(Vec::as_slice).unwrap_or_default();
        // Each vertex's second axis, `n × o`, once per level.
        let o1: Vec<P> = (0..level.len()).map(|v| turn(o.get(v).copied().unwrap_or(X), level.normal(v as u32))).collect();
        let axes = Axes { o, o1: &o1 };
        // Each vertex starts from its coarse vertex's point (on the coarsest level, its own).
        pos = (0..level.len() as u32)
            .map(|v| {
                let start = match up.get(v as usize) {
                    Some(&u) if u != ISOLATED => pos.get(u as usize).copied().unwrap_or(level.point(v)),
                    _ => level.point(v),
                };
                settle(level, v, axes, size, start)
            })
            .collect();
        let phases = level.phases_of(|v| !matches!(level.pin(v as u32), Pin::Point(_)));
        let view = device::DeviceLevel::position(level, &phases, axes, size);
        let swept = device::smooth(dev.as_mut(), options.device_min_vertices, &view, &mut pos, options.max_sweeps, tolerance)?;
        report.sweeps += swept.sweeps;
        report.device_levels += usize::from(swept.on_device);
        report.stopped += usize::from(!swept.settled);
        if k == 0 {
            report.change = swept.change.sqrt();
            // A device's lattice points back on their curves and corners exactly, in double
            // precision: curves are hard isolines on every backend. (A coarser level's points are
            // pinned again where they start the next level.)
            if swept.on_device {
                for (v, p) in pos.iter_mut().enumerate() {
                    *p = pin(level, v as u32, *p);
                }
            }
        }
    }
    // A spacing far below the coordinates' rounding (a subnormal one) divides their differences
    // into infinities: refuse it rather than return them.
    if pos.iter().flatten().any(|c| !c.is_finite()) {
        return Err(Error::invalid(crate::message![
            "the lattice spacing ",
            crate::message::length(size),
            " is too small for the coordinates of the mesh"
        ]));
    }
    Ok(Fields { cross, position: PositionField { size, positions: pos, report } })
}

/// The longest side of a connected piece's bounding box, over the pieces of `level`.
fn widest_piece(level: &Level) -> f64 {
    let mut seen = vec![false; level.len()];
    let mut stack: Vec<u32> = Vec::new();
    let mut widest = 0.0f64;
    for start in 0..level.len() as u32 {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        stack.push(start);
        // Each vertex goes on the stack at most once per edge to it.
        while let Some(v) = stack.pop() {
            match seen.get_mut(v as usize) {
                Some(s) if !*s => *s = true,
                _ => continue,
            }
            let p = level.point(v);
            (lo, hi) = (std::array::from_fn(|k| lo[k].min(p[k])), std::array::from_fn(|k| hi[k].max(p[k])));
            stack.extend(level.graph.of(v).iter().map(|&(u, _)| u));
        }
        widest = (0..3).map(|k| hi[k] - lo[k]).fold(widest, f64::max);
    }
    widest
}

/// The directions of the coarser level `coarse` from those of `fine` (`up` maps one to the
/// other): each coarse vertex's members' directions carried to its tangent plane and averaged
/// as crosses in their order, or the direction a curve fixes there.
fn restrict(fine: &Level, up: &[u32], coarse: &Level, dirs: &[P]) -> Vec<P> {
    let mut sum: Vec<Option<P>> = vec![None; coarse.len()];
    for (v, &u) in up.iter().enumerate() {
        let nc = coarse.normal(u);
        let Some(slot) = sum.get_mut(u as usize) else { continue };
        let d = carry(dirs.get(v).copied().unwrap_or(X), fine.normal(v as u32), nc);
        *slot = Some(match *slot {
            None => d,
            Some(s) => {
                let (a, b) = compat(s, nc, d, nc);
                add(a, b)
            }
        });
    }
    (0..coarse.len())
        .map(|u| {
            let n = coarse.normal(u as u32);
            match coarse.fixed.get(u).copied().flatten() {
                Some(t) => t,
                None => sum.get(u).copied().flatten().and_then(|s| tangent(s, n)).unwrap_or_else(|| any_tangent(n)),
            }
        })
        .collect()
}

/// The point nearest the middle of the edge `vᵢ vⱼ` on both tangent planes (the line where they
/// meet), where two lattices are compared: `m + λ nᵢ + μ nⱼ` with `nᵢ · (q − vᵢ) = 0` and
/// `nⱼ · (q − vⱼ) = 0`. Planes too near parallel for that line to lie near the edge (it would lie
/// farther from the middle than the edge is long) give the middle itself.
fn middle(vi: P, ni: P, vj: P, nj: P) -> P {
    let m = scale(add(vi, vj), 0.5);
    let c = dot(ni, nj);
    let (di, dj) = (dot(ni, sub(vi, m)), dot(nj, sub(vj, m)));
    // 1 − (ni · nj)² taken as |ni × nj|²: the same for unit normals, and not lost to rounding
    // when the planes are nearly parallel (the device's shader takes it so too).
    let k = cross(ni, nj);
    let det = dot(k, k);
    if det > 0.0 {
        let (l, u) = ((di - c * dj) / det, (dj - c * di) / det);
        let q = add(m, add(scale(ni, l), scale(nj, u)));
        let (off, edge) = (sub(q, m), sub(vj, vi));
        if dot(off, off) <= dot(edge, edge) {
            return q;
        }
    }
    m
}

/// The lattice point of `(p, o, o1)` at the corner of the cell that holds `q` (the whole steps
/// below `q` along both axes).
fn cell(p: P, o: P, o1: P, q: P, h: f64) -> P {
    let d = sub(q, p);
    add(p, add(scale(o, h * (dot(d, o) / h).floor()), scale(o1, h * (dot(d, o1) / h).floor())))
}

/// A level's lattice axes: per vertex its direction `o` and `o1 = n × o`.
#[derive(Clone, Copy)]
pub(super) struct Axes<'a> {
    o: &'a [P],
    o1: &'a [P],
}

impl Axes<'_> {
    pub(super) fn of(&self, v: u32) -> (P, P) {
        (self.o.get(v as usize).copied().unwrap_or(X), self.o1.get(v as usize).copied().unwrap_or(X))
    }
}

/// One vertex's lattice: its point `v` and normal `n`, its axes `o` and `o1 = n × o`, and the
/// lattice point `p`.
#[derive(Clone, Copy)]
struct Frame {
    v: P,
    n: P,
    o: P,
    o1: P,
    p: P,
}

impl Frame {
    fn new(v: P, n: P, o: P, p: P) -> Frame {
        Frame { v, n, o, o1: turn(o, n), p }
    }
}

/// The points of the lattices of `i` and `j` that should coincide: of the corners of the cells
/// around the middle of their edge ([`middle`]), the two nearest each other (the first such pair,
/// in the order the corners are listed, on ties).
fn compat_position(i: &Frame, j: &Frame, h: f64) -> (P, P) {
    let q = middle(i.v, i.n, j.v, j.n);
    let (ci, cj) = (cell(i.p, i.o, i.o1, q, h), cell(j.p, j.o, j.o1, q, h));
    let corners = |c: P, o: P, o1: P| [c, add(c, scale(o, h)), add(c, scale(o1, h)), add(c, add(scale(o, h), scale(o1, h)))];
    let (a, b) = (corners(ci, i.o, i.o1), corners(cj, j.o, j.o1));
    let mut best = (f64::INFINITY, ci, cj);
    for x in a {
        for y in b {
            let d = sub(x, y);
            let d = dot(d, d);
            if d < best.0 {
                best = (d, x, y);
            }
        }
    }
    (best.1, best.2)
}

/// The lattice point of `(p, o, o1)` nearest `v`: `p` moved by whole steps.
fn nearest_to(p: P, v: P, o: P, o1: P, h: f64) -> P {
    let d = sub(v, p);
    add(p, add(scale(o, h * (dot(d, o) / h).round()), scale(o1, h * (dot(d, o1) / h).round())))
}

/// `q` (a point of `v`'s lattice, near it) made what `v` holds: in its tangent plane, the lattice
/// point nearest it, then on its pin.
fn settle(level: &Level, v: u32, axes: Axes, h: f64, q: P) -> P {
    let (pv, n) = (level.point(v), level.normal(v));
    let (o, o1) = axes.of(v);
    let q = sub(q, scale(n, dot(n, sub(q, pv))));
    pin(level, v, nearest_to(q, pv, o, o1, h))
}

/// The point `q` of vertex `v`'s lattice put on its pin: on the line along a curve, at a corner
/// (a free vertex keeps it).
pub(super) fn pin(level: &Level, v: u32, q: P) -> P {
    match level.pin(v) {
        Pin::Free => q,
        Pin::Point(c) => c,
        // The direction there is the line's, so the steps along it are already whole: only the
        // offset across it goes.
        Pin::Line(c, t) => {
            let across = turn(t, level.normal(v));
            sub(q, scale(across, dot(across, sub(q, c))))
        }
    }
}

/// Vertex `v`'s new point: its neighbours' matching lattice points averaged, each matched against
/// the average so far (the first against `v`'s own point), then [`settle`]d.
pub(super) fn update(level: &Level, v: u32, axes: Axes, pos: &[P], h: f64) -> P {
    let (pv, n) = (level.point(v), level.normal(v));
    let (o, o1) = axes.of(v);
    let (mut q, mut sum) = (pos.get(v as usize).copied().unwrap_or(pv), 0.0);
    for &(u, w) in level.graph.of(v) {
        let Some(&pu) = pos.get(u as usize) else { continue };
        let (ou, ou1) = axes.of(u);
        let mine = Frame { v: pv, n, o, o1, p: q };
        let theirs = Frame { v: level.point(u), n: level.normal(u), o: ou, o1: ou1, p: pu };
        let (a, b) = compat_position(&mine, &theirs, h);
        q = scale(add(scale(a, sum), scale(b, w)), 1.0 / (sum + w));
        sum += w;
        q = sub(q, scale(n, dot(n, sub(q, pv))));
    }
    settle(level, v, axes, h, q)
}

/// How far a point moved, in lattice steps squared, whole steps left out.
pub(super) fn moved(old: P, new: P, o: P, o1: P, h: f64) -> f64 {
    let d = sub(new, old);
    let (x, y) = (dot(d, o) / h, dot(d, o1) / h);
    let (x, y) = (x - x.round(), y - y.round());
    x * x + y * y
}

/// The lattice coordinates of `x` in the lattice of `(p, o, n)`: its offset from `p` along `o`
/// and `n × o`, in steps.
fn coordinates(x: P, p: P, o: P, n: P, h: f64) -> [f64; 2] {
    let d = sub(x, p);
    [dot(d, o) / h, dot(d, turn(o, n)) / h]
}

/// The pair of lattice points that should coincide between vertices `i` and `j` of the mesh
/// ([`compat_position`]), each given as (point, normal, direction, lattice point).
#[cfg(test)]
fn matching_points(i: (P, P, P, P), j: (P, P, P, P), h: f64) -> (P, P) {
    compat_position(&Frame::new(i.0, i.1, i.2, i.3), &Frame::new(j.0, j.1, j.2, j.3), h)
}

impl Fields {
    /// The lattice coordinates of the corners of triangle `tri` of the mesh at `points`, in steps,
    /// all in the lattice of its first corner: that corner's own, and each other corner's in its
    /// own lattice, its axes the representatives of its cross nearest the first corner's
    /// direction, moved by the whole steps that match the two lattices across their edge
    /// ([`compat_position`]). The integer points inside are the lattice points in the triangle
    /// (where the field does not turn around it; [`CrossField::quarter_turns`]). `None` for a
    /// corner the fields do not have.
    pub(crate) fn triangle_coordinates(&self, points: &[P], tri: [u32; 3]) -> Option<[[f64; 2]; 3]> {
        let h = self.position.size;
        let at = |v: u32| -> Option<Frame> {
            let v = v as usize;
            Some(Frame::new(*points.get(v)?, *self.cross.normals.get(v)?, *self.cross.directions.get(v)?, *self.position.positions.get(v)?))
        };
        let a = at(tri[0])?;
        let mut out = [coordinates(a.v, a.p, a.o, a.n, h); 3];
        for (k, slot) in out.iter_mut().enumerate().skip(1) {
            let b = at(*tri.get(k)?)?;
            let (xa, xb) = compat_position(&a, &b, h);
            let whole = coordinates(xa, a.p, a.o, a.n, h).map(f64::round);
            let local = coordinates(b.v, xb, super::nearest(a.o, b.o, b.n), b.n, h);
            *slot = [whole[0] + local[0], whole[1] + local[1]];
        }
        Some(out)
    }
}

impl Fields {
    /// Whether the position field has a singularity in triangle `tri` (Jakob et al. 2015, §3.3):
    /// the whole steps that match its corners' lattices pair by pair do not add up to none around
    /// it. Seen from each corner in turn ([`Fields::triangle_coordinates`]), its corners'
    /// coordinates are then not one triangle turned by quarter turns: an edge differs by a whole
    /// step. More than half a step, midway between agreeing and the least such jump, counts.
    pub(crate) fn position_singular(&self, points: &[P], tri: [u32; 3]) -> bool {
        // Each view's edge vectors, the edges taken in the order of `tri`.
        let view = |r: usize| -> Option<[[f64; 2]; 3]> {
            let c = self.triangle_coordinates(points, [tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]])?;
            let mut at = [[0.0; 2]; 3];
            for (k, x) in c.into_iter().enumerate() {
                if let Some(slot) = at.get_mut((r + k) % 3) {
                    *slot = x;
                }
            }
            Some(std::array::from_fn(|i| {
                let (a, b) = (at[i], at[(i + 1) % 3]);
                [b[0] - a[0], b[1] - a[1]]
            }))
        };
        let Some(first) = view(0) else { return false };
        (1..3).filter_map(view).any(|e| {
            // The quarter turn that best maps this view onto the first, and how far it is off.
            let off = (0..4)
                .map(|k| {
                    (0..3)
                        .map(|i| {
                            let mut v = e[i];
                            for _ in 0..k {
                                v = [-v[1], v[0]];
                            }
                            (v[0] - first[i][0]).abs().max((v[1] - first[i][1]).abs())
                        })
                        .fold(0.0, f64::max)
                })
                .fold(f64::INFINITY, f64::min);
            !(off <= 0.5)
        })
    }
}

#[cfg(test)]
mod tests;
