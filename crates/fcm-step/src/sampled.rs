//! The result of a grid solve as the step's result: the triangulation of the body's surface
//! that the solver read, refined until its points are as close together as the solution's
//! polynomials are read well, with the displacement and the stress at every point.
//!
//! A cell's solution is one polynomial of the solve's degree p over the cell's length h, so
//! points h / p apart resolve it along a line, as the nodes of an element of degree p do
//! ([`Solution::cell_size`]). The triangulation's sides are halved in rounds: each side that is
//! longer than that spacing at either of its ends, and the longest side of every triangle that
//! has a side halved (longest-edge refinement: M.-C. Rivara, "Algorithms for refining
//! triangular grids suitable for adaptive and multigrid techniques", *International Journal
//! for Numerical Methods in Engineering* 20, 1984, 745–756). Every triangle is divided by the
//! midpoints of the sides it has halved, all joined to the longest side's midpoint: in two by
//! the line to the opposite corner, in three with one more side and in four with both (the
//! longest-side partitions of M.-C. Rivara, G. Iribarren, "The 4-triangles longest-side
//! partition of triangles and linear refinement algorithms", *Mathematics of Computation* 65,
//! 1996, 1485–1502). Every midpoint is shared
//! by the two triangles of its side, so the triangulation stays conforming. A triangle that is
//! divided loses its longest side, and every side drawn inside it is half one of its sides or
//! the median to its longest side, at most √3/2 of the longest side. Halving only the sides that are too
//! long would not do: beside a side too short to halve, a fine corner draws new sides as long
//! as the last, round after round. The rounds and the points are capped, and
//! [`Sampled::stopped`] says when a cap stopped them.

use fieldcraft_fcm::Solution;
use fieldcraft_fem::frame;

use crate::{Error, Result};

/// Points a round of halving may bring a result's samples to, at most: what the results
/// display keeps in memory for a step, with the triangles. A choice of memory, not of
/// accuracy: where it stops the refinement the reply says so.
pub const MOST_POINTS: usize = 250_000;
/// Rounds of halving, at most: a bound on the work, as [`MOST_POINTS`] is on the memory; where
/// they run out the reply says so.
pub const MOST_ROUNDS: usize = 64;
/// Points read in one go between two looks at whether the command was cancelled, and points of
/// one task of the threads that read them.
const CHUNK: usize = 1 << 14;
const GRAIN: usize = 256;

/// The rounding units of the largest coordinate a side must pass to be halved. A side longer
/// than 8 units has ends more than 8 / √3 > 4 units apart along some axis, so its midpoint,
/// rounded by half a unit at most, lies apart from both ends: halving never adds a point on top
/// of another, however small the cells are against the body's distance from the origin.
const SIDE_ULPS: f64 = 8.0;

/// The shortest spacing of the points of a surface with these `points`, for [`read`]:
/// [`SIDE_ULPS`] times ε |x| for the largest finite coordinate x (0 for a surface at the origin).
pub(crate) fn resolution(points: &[[f64; 3]]) -> f64 {
    let largest = points.iter().flatten().map(|c| c.abs()).filter(|c| c.is_finite()).fold(0.0, f64::max);
    SIDE_ULPS * f64::EPSILON * largest
}

/// The displacement and the stress at a point, where a cell that holds material holds it.
pub type Read = Option<([f64; 3], [f64; 6])>;

/// The cap that stopped a refinement before every side was short enough.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stopped {
    /// The next round would have passed [`MOST_POINTS`].
    Points,
    /// [`MOST_ROUNDS`] rounds ran.
    Rounds,
}

/// The triangulation a result is sampled on, with what was read at each point.
pub struct Sampled<T> {
    pub points: Vec<[f64; 3]>,
    pub values: Vec<T>,
    pub triangles: Vec<[u32; 3]>,
    /// The face (its tag) of every triangle.
    pub tri_face: Vec<u32>,
    /// The cap that stopped the refinement while sides were still longer than their spacing;
    /// none when every side is short enough.
    pub stopped: Option<Stopped>,
}

impl<T> Sampled<T> {
    /// The face (its tag) of every point: that of the first triangle that has it.
    pub fn point_faces(&self) -> Vec<Option<u32>> {
        first_faces(self.points.len(), &self.triangles, &self.tri_face)
    }
}

/// The face of each of `count` points: that of the first of `triangles` that has it.
fn first_faces(count: usize, triangles: &[[u32; 3]], tri_face: &[u32]) -> Vec<Option<u32>> {
    let mut out = vec![None; count];
    for (t, face) in triangles.iter().zip(tri_face) {
        for corner in t {
            if let Some(slot @ None) = out.get_mut(*corner as usize) {
                *slot = Some(*face);
            }
        }
    }
    out
}

/// `f` of every item, in their order, by the threads in chunks with a look at whether the
/// command was cancelled before each.
pub(crate) fn each<P: Copy + Send + Sync, T: Send>(items: &[P], f: impl Fn(P) -> T + Sync + Send) -> Result<Vec<T>> {
    let mut out = Vec::with_capacity(items.len());
    for chunk in items.chunks(CHUNK) {
        fieldcraft_model::progress::check()?;
        out.extend(fieldcraft_parallel::map_grained(chunk.len(), GRAIN, |i| chunk.get(i).copied().map(&f)).into_iter().flatten());
    }
    Ok(out)
}

/// The spacing of the points at `x` for a solve of `degree` ([`spacing`]), and the values there.
/// Where no cell that holds material holds it, the spacing is unbounded, which leaves its sides
/// to the spacing at their other ends.
pub(crate) fn read(solution: &Solution, degree: usize, floor: f64, x: [f64; 3]) -> (f64, Read) {
    match solution.sample(x) {
        Some((size, u, stress)) => (spacing(size, degree, floor), Some((u, stress))),
        None => (f64::INFINITY, None),
    }
}

/// The spacing of the points in a cell of `size` for a solve of `degree`: the size over the
/// degree, but no less than `floor` ([`resolution`]); unbounded where the size is not a
/// positive number.
fn spacing(size: f64, degree: usize, floor: f64) -> f64 {
    let spacing = size / degree.max(1) as f64;
    if spacing > 0.0 && spacing.is_finite() { spacing.max(floor) } else { f64::INFINITY }
}

/// A side, by its two points, lower first.
pub fn side(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

/// The sides of a triangle: side k from corner k to corner k + 1.
pub fn sides(t: [u32; 3]) -> [(u32, u32); 3] {
    [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]
}

fn at(points: &[[f64; 3]], i: u32) -> [f64; 3] {
    points.get(i as usize).copied().unwrap_or([0.0; 3])
}

/// The triangulation `points`, `triangles`, `tri_face` refined: every side halved until it is
/// no longer than the spacing `read` gives at either of its ends (see the module),
/// with what `read` gives at every point. `read` is given the point and a face it lies on: of
/// a point of the triangulation, that of the first triangle that has it (none for a point of
/// no triangle); of a midpoint, that of the first triangle that has its side. A triangulation
/// of several bodies, none sharing a point with another, is so read on each point's own body.
pub fn refine<T: Send>(
    points: &[[f64; 3]],
    triangles: &[[u32; 3]],
    tri_face: &[u32],
    read: impl Fn([f64; 3], Option<u32>) -> (f64, T) + Sync + Send,
) -> Result<Sampled<T>> {
    let corners = triangles.iter().flatten().all(|i| (*i as usize) < points.len());
    if !corners || tri_face.len() != triangles.len() {
        return Err(Error::Params("the surface to sample is not a triangulation of its points".into()));
    }
    let mut points = points.to_vec();
    let faced: Vec<([f64; 3], Option<u32>)> = points.iter().copied().zip(first_faces(points.len(), triangles, tri_face)).collect();
    let read = |(x, face): ([f64; 3], Option<u32>)| read(x, face);
    let (mut spacings, mut values): (Vec<f64>, Vec<T>) = each(&faced, read)?.into_iter().unzip();
    let (mut triangles, mut tri_face) = (triangles.to_vec(), tri_face.to_vec());
    let mut rounds = 0;
    loop {
        let marks = mark(&points, &spacings, &triangles);
        // The sides to halve, in order: the midpoint of the k-th is the k-th point added.
        let halved: Vec<(u32, u32)> = marks.sides.iter().zip(&marks.halved).filter(|(_, h)| **h).map(|(s, _)| *s).collect();
        let stopped = if halved.is_empty() {
            None
        } else if rounds == MOST_ROUNDS {
            Some(Stopped::Rounds)
        } else if points.len().saturating_add(halved.len()) > MOST_POINTS {
            Some(Stopped::Points)
        } else {
            None
        };
        if halved.is_empty() || stopped.is_some() {
            return Ok(Sampled { points, values, triangles, tri_face, stopped });
        }
        rounds += 1;
        let first = points.len();
        u32::try_from(first + halved.len()).map_err(|_| Error::Params("the sampled surface has too many points".into()))?;
        // Every midpoint on the face of the first triangle that has its side.
        let mut faces: Vec<Option<u32>> = vec![None; halved.len()];
        for (t, face) in triangles.iter().zip(&tri_face) {
            for (a, b) in sides(*t) {
                if let Some(slot @ None) = halved.binary_search(&side(a, b)).ok().and_then(|k| faces.get_mut(k)) {
                    *slot = Some(*face);
                }
            }
        }
        let added: Vec<([f64; 3], Option<u32>)> = halved
            .iter()
            .zip(faces)
            .map(|(&(a, b), face)| {
                let (p, q) = (at(&points, a), at(&points, b));
                ([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])], face)
            })
            .collect();
        let (more_spacings, more_values): (Vec<f64>, Vec<T>) = each(&added, read)?.into_iter().unzip();
        spacings.extend(more_spacings);
        values.extend(more_values);
        points.extend(added.into_iter().map(|(x, _)| x));
        let midpoint = |(a, b): (u32, u32)| halved.binary_search(&side(a, b)).ok().and_then(|k| u32::try_from(first + k).ok());
        let mut divided = Vec::with_capacity(2 * triangles.len());
        let mut faces = Vec::with_capacity(2 * triangles.len());
        for ((t, face), long) in triangles.iter().zip(&tri_face).zip(&marks.longest) {
            let before = divided.len();
            if !divide(*t, sides(*t).map(midpoint), *long, &mut divided) {
                return Err(Error::Params("sampling the surface left a side halved in one triangle only".into()));
            }
            faces.resize(faces.len() + divided.len() - before, *face);
        }
        (triangles, tri_face) = (divided, faces);
    }
}

/// The sides of a round and which are halved, with the longest side of every triangle.
struct Marks {
    /// Every side of the triangulation once, in order.
    sides: Vec<(u32, u32)>,
    /// Whether each of [`Marks::sides`] is halved.
    halved: Vec<bool>,
    /// The longest side of every triangle (0, 1 or 2, as [`sides`] numbers them).
    longest: Vec<usize>,
}

/// The sides of `triangles` to halve: each longer than the spacing at either of its ends, and
/// then, until none is left, the longest side of every triangle that has a side halved (the
/// lowest of equally long ones; see the module).
fn mark(points: &[[f64; 3]], spacings: &[f64], triangles: &[[u32; 3]]) -> Marks {
    // Every side of every triangle (triangle t's side k is 3 t + k), sorted: one run a side.
    let mut keyed: Vec<((u32, u32), usize)> = Vec::with_capacity(3 * triangles.len());
    for (t, tri) in triangles.iter().enumerate() {
        keyed.extend(sides(*tri).into_iter().enumerate().map(|(k, (a, b))| (side(a, b), 3 * t + k)));
    }
    keyed.sort_unstable();
    let (mut unique, mut runs) = (Vec::new(), Vec::new());
    let mut of = vec![0usize; keyed.len()];
    let mut start = 0;
    for run in keyed.chunk_by(|x, y| x.0 == y.0) {
        for (_, slot) in run {
            if let Some(id) = of.get_mut(*slot) {
                *id = unique.len();
            }
        }
        unique.extend(run.first().map(|(s, _)| *s));
        runs.push(start..start + run.len());
        start += run.len();
    }
    let limit = |i: u32| spacings.get(i as usize).copied().unwrap_or(f64::INFINITY);
    let lengths: Vec<f64> = unique.iter().map(|&(a, b)| frame::norm(frame::sub(at(points, a), at(points, b)))).collect();
    let mut halved: Vec<bool> = unique.iter().zip(&lengths).map(|(&(a, b), length)| *length > limit(a).min(limit(b))).collect();
    let length = |id: usize| lengths.get(id).copied().unwrap_or(0.0);
    let longest: Vec<usize> = of
        .chunks(3)
        .map(|ids| {
            (0..ids.len())
                .max_by(|&i, &j| {
                    let (a, b) = (ids.get(i).copied().unwrap_or(0), ids.get(j).copied().unwrap_or(0));
                    length(a).total_cmp(&length(b)).then(unique.get(b).cmp(&unique.get(a)))
                })
                .unwrap_or(0)
        })
        .collect();
    // Each side is halved once at most, and then looks again at the triangles that have it:
    // the work is bounded by the sides.
    let mut queue: Vec<usize> = (0..triangles.len()).collect();
    while let Some(t) = queue.pop() {
        let ids = of.get(3 * t..3 * t + 3).unwrap_or(&[]);
        let Some(&long) = longest.get(t).and_then(|k| ids.get(*k)) else { continue };
        if ids.iter().any(|id| halved.get(*id) == Some(&true)) && halved.get(long) == Some(&false) {
            if let Some(h) = halved.get_mut(long) {
                *h = true;
            }
            let owners = runs.get(long).and_then(|r| keyed.get(r.clone())).unwrap_or(&[]);
            queue.extend(owners.iter().map(|(_, slot)| slot / 3));
        }
    }
    Marks { sides: unique, halved, longest }
}

/// Triangle `t` divided by the midpoints `middle` of its sides ([`sides`]), with its
/// orientation, into `out`; side `long` is its longest, which [`mark`] halves whenever another
/// is. False where it is not, and nothing is added.
fn divide(t: [u32; 3], middle: [Option<u32>; 3], long: usize, out: &mut Vec<[u32; 3]>) -> bool {
    // The corners turned so that the longest side is a b.
    let turn = |k: usize| (long + k) % 3;
    let (a, b, c) = (t[turn(0)], t[turn(1)], t[turn(2)]);
    let Some(m) = middle[turn(0)] else {
        let whole = middle.iter().all(Option::is_none);
        if whole {
            out.push(t);
        }
        return whole;
    };
    match (middle[turn(1)], middle[turn(2)]) {
        (None, None) => out.extend([[a, m, c], [m, b, c]]),
        (Some(n), None) => out.extend([[a, m, c], [m, b, n], [m, n, c]]),
        (None, Some(p)) => out.extend([[a, m, p], [m, c, p], [m, b, c]]),
        (Some(n), Some(p)) => out.extend([[a, m, p], [m, c, p], [m, b, n], [m, n, c]]),
    }
    true
}

#[cfg(test)]
mod tests;
