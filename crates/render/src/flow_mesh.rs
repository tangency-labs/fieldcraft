//! Streamlines through the cells of a finite-volume result, on the model's own hex8 and wedge6 mesh.
//!
//! The velocity at a node is the mean of the cell velocities around it (the engine averages); inside a cell it is
//! interpolated by the cell's shape functions at the point's local coordinates: trilinear for hex8, linear in the
//! triangle and in the thickness for wedge6 (the isoparametric map of Hughes, *The Finite Element Method*, 1987,
//! ch. 3). A point's local coordinates come from Newton's method on the cell's map, started at the reference
//! centre and capped at [`MAX_INVERSE_ITERATIONS`]; the cell holding a point is found by walking from cell to
//! neighbour across the face its local coordinates leave through (at most [`MAX_CELL_WALK`] cells), and a seed
//! is located through a bucket grid of the cells' boxes. A line is integrated by the explicit midpoint rule on the
//! unit tangent (Hairer, Nørsett & Wanner, *Solving Ordinary Differential Equations I*, 2nd ed. 1993, §II.1) with
//! a step of half the cell's size, the volume over its largest face area.
//!
//! Exit faces are decided by the local coordinates, not by an exact predicate: a cell's faces are bilinear or
//! bilinear-in-parts surfaces, and no orientation test decides a point against them. Points on a face within
//! [`EXIT_TOLERANCE`] stay in the cell that holds them.

use crate::Aabb3;
use crate::Vec3;
use crate::flow::{MAX_STREAMLINE_POINTS, MAX_STREAMLINE_STEPS, MAX_STREAMLINES, STEP, STILL, StopReason, Streamline, trace_line};

/// Newton iterations before a point counts as not located in its cell.
pub const MAX_INVERSE_ITERATIONS: usize = 32;
/// Cells a walk may cross to locate one point.
pub const MAX_CELL_WALK: usize = 64;
/// Most buckets along an axis of the seed index.
const MAX_BUCKETS_PER_AXIS: usize = 256;
/// A Newton step below this in natural coordinates (unit scale) is rounding: 16 units of f64 rounding.
const NEWTON_TOLERANCE: f64 = 16.0 * f64::EPSILON;
/// A point this far (in natural coordinates) beyond a face is outside the cell.
const EXIT_TOLERANCE: f64 = 16.0 * f64::EPSILON;
/// Sentinel for a face with no neighbour.
const NONE: u32 = u32::MAX;
/// Corners of the largest cell shape (hex8).
const MAX_CORNERS: usize = 8;
/// Faces of the largest cell shape (hex8).
const MAX_FACES: usize = 6;

/// Hex8 corners in the model's order (node 1 at (-1, -1, -1), 2 at (1, -1, -1), …, 5 at (1, -1, 1)).
const HEX_SIGNS: [[f64; 3]; 8] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];
/// Hex8 faces as corner positions, in the model's face order (`ElementKind::faces`).
const HEX_FACES: &[&[usize]] = &[&[0, 3, 2, 1], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]];
/// Wedge6 faces as corner positions, in the model's face order (`ElementKind::faces`).
const WEDGE_FACES: &[&[usize]] = &[&[0, 2, 1], &[3, 4, 5], &[0, 1, 4, 3], &[1, 2, 5, 4], &[2, 0, 3, 5]];

/// The shape of a cell: its corners are the first [`Shape::corners`] entries of [`Cell::nodes`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Hex8,
    Wedge6,
}

impl Shape {
    /// The number of corner nodes.
    pub fn corners(self) -> usize {
        match self {
            Shape::Hex8 => 8,
            Shape::Wedge6 => 6,
        }
    }

    fn faces(self) -> &'static [&'static [usize]] {
        match self {
            Shape::Hex8 => HEX_FACES,
            Shape::Wedge6 => WEDGE_FACES,
        }
    }

    /// The reference centre, where Newton starts.
    fn centre(self) -> [f64; 3] {
        match self {
            Shape::Hex8 => [0.0; 3],
            Shape::Wedge6 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        }
    }

    /// How far local coordinates `xi` lie beyond face `face` (positive outside, in natural coordinates).
    fn violation(self, face: usize, xi: [f64; 3]) -> f64 {
        let [a, b, c] = xi;
        match self {
            Shape::Hex8 => match face {
                0 => -c - 1.0,
                1 => c - 1.0,
                2 => -b - 1.0,
                3 => a - 1.0,
                4 => b - 1.0,
                _ => -a - 1.0,
            },
            // (r, s, t): the triangle's barycentric coordinates are 1 − r − s, r, s; the thickness is t in [−1, 1].
            Shape::Wedge6 => match face {
                0 => -1.0 - c,
                1 => c - 1.0,
                2 => -b,
                3 => a + b - 1.0,
                _ => -a,
            },
        }
    }

    /// The shape functions at `xi` and their derivatives with respect to `xi`; unused corners are zero.
    fn eval(self, xi: [f64; 3]) -> ([f64; MAX_CORNERS], [[f64; 3]; MAX_CORNERS]) {
        let mut n = [0.0; MAX_CORNERS];
        let mut d = [[0.0; 3]; MAX_CORNERS];
        match self {
            Shape::Hex8 => {
                for (i, s) in HEX_SIGNS.iter().enumerate() {
                    let a = [1.0 + s[0] * xi[0], 1.0 + s[1] * xi[1], 1.0 + s[2] * xi[2]];
                    n[i] = a[0] * a[1] * a[2] / 8.0;
                    for j in 0..3 {
                        d[i][j] = s[j] * a[(j + 1) % 3] * a[(j + 2) % 3] / 8.0;
                    }
                }
            }
            Shape::Wedge6 => {
                let [r, s, t] = xi;
                let lambda = [1.0 - r - s, r, s];
                let dlambda = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
                for i in 0..6 {
                    let (k, top) = (i % 3, i >= 3);
                    let (tau, dtau) = if top { ((1.0 + t) / 2.0, 0.5) } else { ((1.0 - t) / 2.0, -0.5) };
                    n[i] = lambda[k] * tau;
                    d[i] = [dlambda[k][0] * tau, dlambda[k][1] * tau, lambda[k] * dtau];
                }
            }
        }
        (n, d)
    }

    /// Gauss points and weights that integrate the cell's Jacobian determinant exactly: two-point Gauss in each
    /// direction for hex8 (the determinant is quadratic in each coordinate), a three-point triangle rule (exact
    /// to quadratics) times two-point Gauss in the thickness for wedge6.
    fn volume_rule(self) -> Vec<([f64; 3], f64)> {
        let g = (1.0f64 / 3.0).sqrt();
        match self {
            Shape::Hex8 => {
                let mut out = Vec::with_capacity(8);
                for a in [-g, g] {
                    for b in [-g, g] {
                        for c in [-g, g] {
                            out.push(([a, b, c], 1.0));
                        }
                    }
                }
                out
            }
            Shape::Wedge6 => {
                let mut out = Vec::with_capacity(6);
                for (r, s) in [(1.0 / 6.0, 1.0 / 6.0), (2.0 / 3.0, 1.0 / 6.0), (1.0 / 6.0, 2.0 / 3.0)] {
                    for t in [-g, g] {
                        out.push(([r, s, t], 1.0 / 6.0));
                    }
                }
                out
            }
        }
    }
}

/// A cell: its shape and the mesh nodes of its corners (the first [`Shape::corners`] of `nodes`, in the model's order).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cell {
    pub shape: Shape,
    pub nodes: [u32; 8],
}

/// Why a mesh or a trace is refused.
#[derive(Clone, Debug, PartialEq)]
pub enum FlowMeshError {
    /// A coordinate, a velocity or a seed is not finite (`what` names it, `index` is its position).
    NotFinite { what: &'static str, index: usize },
    /// A cell names a node that is not a point, or a cell has no volume.
    Cell { cell: usize, reason: &'static str },
    /// More cells than an index holds.
    TooManyCells,
    /// More seeds than [`MAX_STREAMLINES`].
    Seeds { count: usize },
    /// The velocities do not match the points.
    Velocities { points: usize, velocities: usize },
}

impl std::fmt::Display for FlowMeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FlowMeshError::NotFinite { what, index } => write!(f, "{what} {index} is not a finite number"),
            FlowMeshError::Cell { cell, reason } => write!(f, "cell {cell}: {reason}"),
            FlowMeshError::TooManyCells => write!(f, "the mesh has more cells than an index holds"),
            FlowMeshError::Seeds { count } => write!(f, "{count} seeds, at most {MAX_STREAMLINES} are traced"),
            FlowMeshError::Velocities { points, velocities } => write!(f, "{velocities} velocities for {points} points"),
        }
    }
}

impl std::error::Error for FlowMeshError {}

/// The cells of a mesh with their sizes, neighbours and a bucket index, built once per result.
#[derive(Debug, Clone)]
pub struct FlowMesh {
    points: Vec<[f64; 3]>,
    cells: Vec<Cell>,
    /// Per cell, per face (in its shape's face order): the cell across it, or [`NONE`].
    neighbour: Vec<[u32; MAX_FACES]>,
    /// Per cell: volume over the largest face area (m).
    size: Vec<f64>,
    index: Buckets,
}

/// Cells by the bucket of their box: `cells[i + n[0] (j + n[1] k)]` holds the cells whose box meets that bucket.
#[derive(Debug, Clone)]
struct Buckets {
    min: [f64; 3],
    width: [f64; 3],
    n: [usize; 3],
    cells: Vec<Vec<u32>>,
}

/// A velocity field on the mesh's nodes, with its flat normal (a one-cell-deep mesh keeps its lines in the plane).
struct Tracer<'a> {
    mesh: &'a FlowMesh,
    velocity: &'a [[f64; 3]],
    flat: Option<Vec3>,
    still: f64,
}

fn det3(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// The solution of `m x = b` by Cramer's rule; `None` for a singular matrix.
fn solve3(m: &[[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = det3(m);
    if !det.is_finite() || det == 0.0 {
        return None;
    }
    let mut x = [0.0; 3];
    for (k, xk) in x.iter_mut().enumerate() {
        let mut t = *m;
        for (row, bi) in t.iter_mut().zip(b) {
            row[k] = bi;
        }
        *xk = det3(&t) / det;
    }
    Some(x)
}

impl FlowMesh {
    /// The mesh of `cells` over `points`. Refused: a non-finite point, a cell naming a missing node, a cell with no
    /// volume, more cells than an index holds.
    pub fn new(points: Vec<[f64; 3]>, cells: Vec<Cell>) -> Result<FlowMesh, FlowMeshError> {
        if let Some(index) = points.iter().position(|p| !p.iter().all(|c| c.is_finite())) {
            return Err(FlowMeshError::NotFinite { what: "point", index });
        }
        if u32::try_from(cells.len()).is_err() {
            return Err(FlowMeshError::TooManyCells);
        }
        for (cell, c) in cells.iter().enumerate() {
            if c.nodes[..c.shape.corners()].iter().any(|&n| n as usize >= points.len()) {
                return Err(FlowMeshError::Cell { cell, reason: "names a node that is not a point" });
            }
        }
        let mut mesh = FlowMesh { points, cells, neighbour: Vec::new(), size: Vec::new(), index: Buckets::empty() };
        mesh.size = (0..mesh.cells.len()).map(|c| mesh.cell_size(c)).collect::<Result<Vec<f64>, FlowMeshError>>()?;
        mesh.neighbour = mesh.shared_faces();
        mesh.index = mesh.buckets();
        Ok(mesh)
    }

    /// The node points.
    pub fn points(&self) -> &[[f64; 3]] {
        &self.points
    }

    /// The box the points fill.
    pub fn bounds(&self) -> Aabb3 {
        let mut b = Aabb3::EMPTY;
        for p in &self.points {
            b.add(Vec3::from(*p));
        }
        b
    }

    fn point(&self, node: u32) -> [f64; 3] {
        self.points.get(node as usize).copied().unwrap_or([f64::NAN; 3])
    }

    fn corner_points(&self, cell: &Cell) -> [[f64; 3]; 8] {
        let mut x = [[0.0; 3]; 8];
        for (slot, &node) in x.iter_mut().zip(&cell.nodes[..cell.shape.corners()]) {
            *slot = self.point(node);
        }
        x
    }

    /// The Jacobian ∂x/∂ξ at a reference point of a cell with corners `x`.
    fn jacobian(shape: Shape, x: &[[f64; 3]; 8], xi: [f64; 3]) -> [[f64; 3]; 3] {
        let (_, d) = shape.eval(xi);
        let mut j = [[0.0; 3]; 3];
        for (xc, dc) in x.iter().zip(&d).take(shape.corners()) {
            for a in 0..3 {
                for b in 0..3 {
                    j[a][b] += xc[a] * dc[b];
                }
            }
        }
        j
    }

    /// Volume over the largest face area of a cell.
    fn cell_size(&self, cell: usize) -> Result<f64, FlowMeshError> {
        let c = self.cells.get(cell).ok_or(FlowMeshError::Cell { cell, reason: "is missing" })?;
        let x = self.corner_points(c);
        let volume: f64 = c.shape.volume_rule().iter().map(|&(xi, w)| w * det3(&Self::jacobian(c.shape, &x, xi))).sum::<f64>().abs();
        let mut largest = 0.0f64;
        for face in c.shape.faces() {
            let mut n = [0.0; 3];
            for (k, &p) in face.iter().enumerate() {
                let a = self.point(c.nodes[p]);
                let b = self.point(c.nodes[face[(k + 1) % face.len()]]);
                n = [n[0] + 0.5 * (a[1] * b[2] - a[2] * b[1]), n[1] + 0.5 * (a[2] * b[0] - a[0] * b[2]), n[2] + 0.5 * (a[0] * b[1] - a[1] * b[0])];
            }
            largest = largest.max(Vec3::from(n).len());
        }
        let size = volume / largest;
        if size.is_finite() && size > 0.0 { Ok(size) } else { Err(FlowMeshError::Cell { cell, reason: "has no volume" }) }
    }

    /// Per cell and face, the cell across it (each shared face is found once, through its sorted nodes).
    fn shared_faces(&self) -> Vec<[u32; MAX_FACES]> {
        let mut out = vec![[NONE; MAX_FACES]; self.cells.len()];
        let mut open: std::collections::BTreeMap<Vec<u32>, (usize, usize)> = std::collections::BTreeMap::new();
        for (c, cell) in self.cells.iter().enumerate() {
            for (f, face) in cell.shape.faces().iter().enumerate() {
                let mut key: Vec<u32> = face.iter().map(|&k| cell.nodes[k]).collect();
                key.sort_unstable();
                if let Some((other, of)) = open.remove(&key) {
                    if let Some(slot) = out.get_mut(c) {
                        slot[f] = other as u32;
                    }
                    if let Some(slot) = out.get_mut(other) {
                        slot[of] = c as u32;
                    }
                } else {
                    open.insert(key, (c, f));
                }
            }
        }
        out
    }

    fn buckets(&self) -> Buckets {
        let b = self.bounds();
        let min = [b.min.x, b.min.y, b.min.z];
        let span = b.max - b.min;
        let extent = [span.x, span.y, span.z];
        let per_axis = ((self.cells.len() as f64).cbrt().ceil() as usize).clamp(1, MAX_BUCKETS_PER_AXIS);
        let mut index = Buckets { min, width: extent.map(|w| w.max(f64::MIN_POSITIVE)), n: [per_axis; 3], cells: vec![Vec::new(); per_axis.pow(3)] };
        for (c, cell) in self.cells.iter().enumerate() {
            let x = self.corner_points(cell);
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for p in x.iter().take(cell.shape.corners()) {
                for a in 0..3 {
                    lo[a] = lo[a].min(p[a]);
                    hi[a] = hi[a].max(p[a]);
                }
            }
            let (rx, ry, rz) = (index.range(0, lo[0], hi[0]), index.range(1, lo[1], hi[1]), index.range(2, lo[2], hi[2]));
            for k in rz.clone() {
                for j in ry.clone() {
                    for i in rx.clone() {
                        let slot = i + per_axis * (j + per_axis * k);
                        if let Some(list) = index.cells.get_mut(slot) {
                            list.push(c as u32);
                        }
                    }
                }
            }
        }
        index
    }

    /// The local coordinates of `p` in cell `cell` by Newton's method on the cell's map; `None` when it does not converge.
    fn local(&self, cell: usize, p: [f64; 3]) -> Option<[f64; 3]> {
        let c = self.cells.get(cell)?;
        let x = self.corner_points(c);
        // Rounding in a residual scales with the coordinates it is made of, not with the unit cell.
        let scale = x.iter().take(c.shape.corners()).flatten().chain(p.iter()).fold(1.0f64, |m, v| m.max(v.abs()));
        let mut xi = c.shape.centre();
        for _ in 0..MAX_INVERSE_ITERATIONS {
            let (n, _) = c.shape.eval(xi);
            let mut q = [0.0; 3];
            for (xc, nc) in x.iter().zip(&n).take(c.shape.corners()) {
                for a in 0..3 {
                    q[a] += nc * xc[a];
                }
            }
            let residual = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
            if residual.iter().all(|r| r.abs() <= NEWTON_TOLERANCE * scale) {
                return xi.iter().all(|v| v.is_finite()).then_some(xi);
            }
            let delta = solve3(&Self::jacobian(c.shape, &x, xi), residual)?;
            for (v, dv) in xi.iter_mut().zip(delta) {
                *v -= dv;
            }
            if !xi.iter().all(|v| v.is_finite()) {
                return None;
            }
            if delta.iter().all(|d| d.abs() <= NEWTON_TOLERANCE) {
                return Some(xi);
            }
        }
        None
    }

    /// Whether `p` lies in cell `cell`.
    fn inside(&self, cell: usize, p: [f64; 3]) -> bool {
        let Some(xi) = self.local(cell, p) else { return false };
        let Some(c) = self.cells.get(cell) else { return false };
        (0..c.shape.faces().len()).all(|f| c.shape.violation(f, xi) <= EXIT_TOLERANCE)
    }

    /// The first cell (lowest index) holding `p`, found through the bucket index; `None` outside the mesh.
    pub fn locate(&self, p: [f64; 3]) -> Option<usize> {
        let index = &self.index;
        let inside = p.iter().zip(index.min.iter().zip(&index.width)).all(|(x, (lo, w))| *x >= *lo && *x <= lo + w);
        if !inside {
            return None;
        }
        let [n, _, _] = index.n;
        let (i, j, k) = (index.bucket(0, p[0]), index.bucket(1, p[1]), index.bucket(2, p[2]));
        let list = index.cells.get(i + n * (j + n * k))?;
        list.iter().map(|&c| c as usize).find(|&c| self.inside(c, p))
    }

    /// The cell holding `p`, starting the search at cell `start` and walking across faces the point leaves through.
    fn walk(&self, start: usize, p: [f64; 3]) -> Result<(usize, [f64; 3]), StopReason> {
        let mut cell = start;
        for _ in 0..MAX_CELL_WALK {
            let xi = self.local(cell, p).ok_or(StopReason::Lost)?;
            let shape = self.cells.get(cell).ok_or(StopReason::Lost)?.shape;
            let (face, beyond) = (0..shape.faces().len())
                .map(|f| (f, shape.violation(f, xi)))
                .fold((0, f64::NEG_INFINITY), |best, c| if c.1 > best.1 { c } else { best });
            if beyond <= EXIT_TOLERANCE {
                return Ok((cell, xi));
            }
            let next = self.neighbour.get(cell).and_then(|n| n.get(face)).copied().ok_or(StopReason::Lost)?;
            if next == NONE {
                return Err(StopReason::Boundary);
            }
            cell = next as usize;
        }
        Err(StopReason::Lost)
    }

    /// Streamlines from `seeds` (at most [`MAX_STREAMLINES`]) along the velocity at the nodes `velocity` (one per point),
    /// downstream, each at most `max_steps` steps (capped at [`MAX_STREAMLINE_STEPS`]), all together at most
    /// [`MAX_STREAMLINE_POINTS`] points. `flat`, a unit normal, drops the velocity's component along it. A seed outside
    /// the mesh or in still fluid gives no line. Refused: a non-finite seed, velocity or normal, more seeds than
    /// [`MAX_STREAMLINES`], velocities that do not match the points.
    pub fn streamlines(
        &self,
        velocity: &[[f64; 3]],
        seeds: &[[f64; 3]],
        flat: Option<[f64; 3]>,
        max_steps: usize,
    ) -> Result<Vec<Streamline>, FlowMeshError> {
        if velocity.len() != self.points.len() {
            return Err(FlowMeshError::Velocities { points: self.points.len(), velocities: velocity.len() });
        }
        if let Some(index) = velocity.iter().position(|v| !v.iter().all(|c| c.is_finite())) {
            return Err(FlowMeshError::NotFinite { what: "velocity", index });
        }
        if flat.is_some_and(|n| !n.iter().all(|c| c.is_finite())) {
            return Err(FlowMeshError::NotFinite { what: "flat normal", index: 0 });
        }
        if seeds.len() > MAX_STREAMLINES {
            return Err(FlowMeshError::Seeds { count: seeds.len() });
        }
        if let Some(index) = seeds.iter().position(|s| !s.iter().all(|c| c.is_finite())) {
            return Err(FlowMeshError::NotFinite { what: "seed", index });
        }
        let fastest = velocity.iter().map(|v| Vec3::from(*v).len()).fold(0.0, f64::max);
        if !(fastest > 0.0) {
            return Ok(Vec::new());
        }
        let tracer = Tracer { mesh: self, velocity, flat: flat.map(Vec3::from), still: STILL * fastest };
        let max_steps = max_steps.min(MAX_STREAMLINE_STEPS);
        let mut budget = MAX_STREAMLINE_POINTS;
        let mut out = Vec::new();
        for &seed in seeds {
            if budget == 0 {
                break;
            }
            let Some(cell) = self.locate(seed) else { continue };
            let seed = Vec3::from(seed);
            let Ok(start) = tracer.direction(cell, seed) else { continue };
            let size = |cell: usize| STEP * self.size.get(cell).copied().unwrap_or(f64::NAN);
            let line = trace_line(seed, start, max_steps, &mut budget, size, |cell, p| tracer.direction(cell, p));
            if line.points.len() >= 2 {
                out.push(line);
            }
        }
        Ok(out)
    }
}

impl Buckets {
    fn empty() -> Buckets {
        Buckets { min: [0.0; 3], width: [1.0; 3], n: [1; 3], cells: Vec::new() }
    }

    fn bucket(&self, axis: usize, x: f64) -> usize {
        let n = self.n[axis];
        let t = ((x - self.min[axis]) / self.width[axis] * n as f64).floor();
        if t.is_nan() { 0 } else { t.clamp(0.0, (n - 1) as f64) as usize }
    }

    fn range(&self, axis: usize, lo: f64, hi: f64) -> std::ops::RangeInclusive<usize> {
        self.bucket(axis, lo)..=self.bucket(axis, hi)
    }
}

impl Tracer<'_> {
    /// The cell holding `p` (walked from `start`), and its unit direction and speed there; the stop reason otherwise.
    fn direction(&self, start: usize, p: Vec3) -> Result<(usize, Vec3, f64), StopReason> {
        let (cell, xi) = self.mesh.walk(start, [p.x, p.y, p.z])?;
        let c = self.mesh.cells.get(cell).ok_or(StopReason::Lost)?;
        let mut u = Vec3::ZERO;
        let (n, _) = c.shape.eval(xi);
        for (nc, &node) in n.iter().zip(&c.nodes[..c.shape.corners()]) {
            u = u + Vec3::from(*self.velocity.get(node as usize).ok_or(StopReason::Lost)?) * *nc;
        }
        if let Some(normal) = self.flat {
            u = u - normal * u.dot(normal);
        }
        let s = u.len();
        if !(s > self.still) {
            return Err(StopReason::Stagnant);
        }
        Ok((cell, Vec3::new(u.x / s, u.y / s, u.z / s), s))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A box of `n` hex8 cells with edges `h`, its nodes in lattice order and the cells' node lists.
    fn hex_box(n: [usize; 3], h: [f64; 3], skew: f64) -> (Vec<[f64; 3]>, Vec<Cell>) {
        let id = |i: usize, j: usize, k: usize| i + (n[0] + 1) * (j + (n[1] + 1) * k);
        let mut points = vec![[0.0; 3]; (n[0] + 1) * (n[1] + 1) * (n[2] + 1)];
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    let (x, y, z) = (i as f64 * h[0], j as f64 * h[1], k as f64 * h[2]);
                    points[id(i, j, k)] = [x + skew * y, y + skew * z, z];
                }
            }
        }
        let mut cells = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let c = [
                        id(i, j, k),
                        id(i + 1, j, k),
                        id(i + 1, j + 1, k),
                        id(i, j + 1, k),
                        id(i, j, k + 1),
                        id(i + 1, j, k + 1),
                        id(i + 1, j + 1, k + 1),
                        id(i, j + 1, k + 1),
                    ];
                    cells.push(Cell { shape: Shape::Hex8, nodes: c.map(|v| v as u32) });
                }
            }
        }
        (points, cells)
    }

    /// Nodal values of a linear field, the same at every node of the mesh.
    fn at_nodes(points: &[[f64; 3]], f: impl Fn([f64; 3]) -> [f64; 3]) -> Vec<[f64; 3]> {
        points.iter().map(|p| f(*p)).collect()
    }

    /// Uniform flow through a skewed 3 × 3 × 1 hex mesh: a line from a seed is the straight line along the flow to the
    /// outlet (every point on the seed's line to 1e-9 relative), and it stops at the boundary.
    #[test]
    fn uniform_flow_on_a_skewed_mesh_is_a_straight_line() {
        let (points, cells) = hex_box([3, 3, 1], [1.0, 1.0, 1.0], 0.2);
        let mesh = FlowMesh::new(points.clone(), cells).unwrap();
        let velocity = at_nodes(&points, |_| [1.0, 0.0, 0.0]);
        let seed = [0.8, 1.6, 0.5];
        let lines = mesh.streamlines(&velocity, &[seed], None, 1000).unwrap();
        assert_eq!(lines.len(), 1);
        let l = &lines[0];
        assert_eq!(l.stop, StopReason::Boundary);
        let end = l.points.last().unwrap();
        // The line keeps the seed's y and z, the rest of the skew is in the mesh only: a uniform field is straight.
        for p in &l.points {
            assert!((p.y - seed[1]).abs() <= 1e-9 * (1.0 + seed[1]), "{p:?}");
            assert!((p.z - seed[2]).abs() <= 1e-9, "{p:?}");
        }
        assert!(end.x > 2.9 && end.x < 3.4, "{end:?}");
        assert!(l.speed.iter().all(|s| (s - 1.0).abs() <= 1e-12));
    }

    /// Rigid rotation u = ω × r about the origin on a Cartesian mesh (its trilinear map is affine, so the interpolated
    /// velocity is exact): from a point at radius r the midpoint rule turns a line by φ(r) = atan(b / (r − a)), with
    /// a = h²/(2s), b = hr/s, s = √(r² + h²/4). Expanded, φ − h/r = h³/(24 r³), so a turn carries a phase error of
    /// πh²/(12R²) against 2π: the O(h²) of the second-order rule. Each step must turn by φ(r) to 1e-9 relative.
    #[test]
    fn rigid_rotation_closes_within_the_midpoint_bound() {
        let d = 0.05;
        let (points, cells) = hex_box([40, 40, 1], [d, d, d], 0.0);
        let shift: Vec<[f64; 3]> = points.iter().map(|p| [p[0] - 1.0, p[1] - 1.0, p[2]]).collect();
        let mesh = FlowMesh::new(shift.clone(), cells).unwrap();
        let velocity = at_nodes(&shift, |p| [-p[1], p[0], 0.0]);
        let radius = 0.5;
        let seed = [radius, 0.0, 0.5 * d];
        let steps = 200;
        let lines = mesh.streamlines(&velocity, &[seed], None, steps).unwrap();
        let l = &lines[0];
        assert_eq!(l.points.len(), steps + 1, "{:?}", lines[0].stop);
        // Cell size: volume over the largest face (d³ over d²), so h = d / 2.
        let h = 0.5 * d;
        // The midpoint rule's angle of one step from a point at radius r: the chord to the midpoint's tangent point.
        let phi = |r: f64| {
            let s = (r * r + 0.25 * h * h).sqrt();
            ((h * r / s) / (r - h * h / (2.0 * s))).atan()
        };
        // Each step turns by φ at the radius it starts from, to rounding (the velocity is exact at every point).
        for k in 0..steps {
            let (a, b) = (l.points[k], l.points[k + 1]);
            let turned = (a.x * b.y - a.y * b.x).atan2(a.x * b.x + a.y * b.y);
            let r = (a.x * a.x + a.y * a.y).sqrt();
            assert!(((turned - phi(r)) / phi(r)).abs() <= 1e-9, "step {k}: {turned} {}", phi(r));
        }
        // The bias per step is h³/(24R³) to leading order (atan's cubic term included): per turn πh²/(12R²) of phase.
        let per_step = phi(radius) - h / radius;
        assert!((per_step / (h.powi(3) / (24.0 * radius.powi(3))) - 1.0).abs() < 1e-2, "{per_step}");
        let turn = std::f64::consts::TAU / (h / radius) * per_step;
        assert!((turn / (std::f64::consts::PI * h * h / (12.0 * radius * radius)) - 1.0).abs() < 1e-2, "{turn}");
        // The radius is kept to the square of the step over the radius.
        assert!(l.points.iter().all(|p| ((p.x * p.x + p.y * p.y).sqrt() - radius).abs() <= (h / radius).powi(2) * radius), "radius drifted");
    }

    /// A wedge6 mesh (a 2 × 2 square split into triangles, two layers) under uniform flow: the points are located in
    /// wedges and the line is straight, and it stops at the boundary.
    #[test]
    fn wedge_mesh_uniform_flow_is_straight() {
        let n = 3;
        let id = |i: usize, j: usize, k: usize| i + n * (j + n * k);
        let mut points = Vec::new();
        for k in 0..2 {
            for j in 0..n {
                for i in 0..n {
                    points.push([i as f64, j as f64, k as f64]);
                }
            }
        }
        let mut cells = Vec::new();
        for k in 0..1 {
            for j in 0..n - 1 {
                for i in 0..n - 1 {
                    let (a, b, c, d) = (id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k));
                    for tri in [[a, b, c], [a, c, d]] {
                        let t = tri.map(|v| v as u32);
                        let top = tri.map(|v| (v + n * n) as u32);
                        cells.push(Cell { shape: Shape::Wedge6, nodes: [t[0], t[1], t[2], top[0], top[1], top[2], 0, 0] });
                    }
                }
            }
        }
        let mesh = FlowMesh::new(points.clone(), cells).unwrap();
        let velocity = at_nodes(&points, |_| [1.0, 0.5, 0.0]);
        let seed = [0.2, 0.3, 0.5];
        let lines = mesh.streamlines(&velocity, &[seed], None, 1000).unwrap();
        let l = &lines[0];
        assert_eq!(l.stop, StopReason::Boundary);
        for p in &l.points {
            assert!((p.y - (seed[1] + 0.5 * (p.x - seed[0]))).abs() <= 1e-9, "{p:?}");
        }
        assert!(l.points.last().is_some_and(|p| p.x > 1.9));
    }

    /// Turn of the midpoint rule's step of size `h` from radius `r` (the chord to the tangent point at the midpoint).
    fn midpoint_turn(h: f64, r: f64) -> f64 {
        let s = (r * r + 0.25 * h * h).sqrt();
        ((h * r / s) / (r - h * h / (2.0 * s))).atan()
    }

    /// Rigid rotation on an annulus of straight-sided hexes: a polar grid from r = 1 to 2 with 4 radial and 32 angular
    /// cells, one deep. The velocity is linear in x and y, and an isoparametric map reproduces a linear field exactly
    /// (the shape functions sum to one and reproduce the coordinates), so the velocity is exact in every cell. A line
    /// from r = 1.5, inside the outer chords (2 cos(π/32)), turns by the midpoint rule's φ at each step's own size, and
    /// the excess over h/r closes each turn within π(h_max/r_min)²/12.
    #[test]
    fn rigid_rotation_on_an_annulus_closes_within_the_midpoint_bound() {
        let (mesh, points) = annulus();
        let velocity = at_nodes(&points, |p| [-p[1], p[0], 0.0]);
        let depth = ANNULUS_DEPTH;
        let seed = [1.5, 0.0, 0.5 * depth];
        let steps = 300;
        let lines = mesh.streamlines(&velocity, &[seed], None, steps).unwrap();
        let l = &lines[0];
        assert_eq!(l.stop, StopReason::StepCap, "the line must not stop: {:?}", l.stop);
        let p = &l.points;
        assert_eq!(p.len(), steps + 1);
        let (mut turned, mut nominal, mut h_max, mut r_min) = (0.0f64, 0.0f64, 0.0f64, f64::INFINITY);
        for k in 0..steps {
            let (a, b) = (p[k], p[k + 1]);
            let cell = mesh.locate([a.x, a.y, a.z]).expect("a point of the line is in the mesh");
            let h = 0.5 * mesh.size[cell];
            let r = (a.x * a.x + a.y * a.y).sqrt();
            let step = (a.x * b.y - a.y * b.x).atan2(a.x * b.x + a.y * b.y);
            assert!(((step - midpoint_turn(h, r)) / midpoint_turn(h, r)).abs() <= 1e-9, "step {k}: {step} {}", midpoint_turn(h, r));
            turned += step;
            nominal += h / r;
            h_max = h_max.max(h);
            r_min = r_min.min(r);
        }
        // Per turn the excess of φ over h/r is h³/(24 r³) per step, at most (h_max/r_min)² / 24 of the turn 2π.
        let turns = turned / std::f64::consts::TAU;
        let bound = turns * std::f64::consts::PI * (h_max / r_min).powi(2) / 12.0;
        assert!(turned - nominal >= 0.0 && turned - nominal <= bound, "excess {} bound {bound}", turned - nominal);
    }

    /// An orbit under a small step cap stops at its cap, not at a boundary.
    #[test]
    fn an_annulus_orbit_stops_at_a_small_step_cap() {
        let (mesh, points) = annulus();
        let velocity = at_nodes(&points, |p| [-p[1], p[0], 0.0]);
        let lines = mesh.streamlines(&velocity, &[[1.5, 0.0, 0.05]], None, 7).unwrap();
        assert_eq!((lines[0].stop, lines[0].points.len()), (StopReason::StepCap, 8));
    }

    /// Angular cells of the annulus of the orbit tests.
    const ANNULUS_ANGULAR: usize = 32;
    /// Depth of the annulus of the orbit tests.
    const ANNULUS_DEPTH: f64 = 0.1;

    /// The annulus of the orbit tests: a polar grid from r = 1 to 2, 4 radial and 32 angular cells, one deep.
    fn annulus() -> (FlowMesh, Vec<[f64; 3]>) {
        let (n_r, n_t, r_in, r_out, depth) = (4usize, ANNULUS_ANGULAR, 1.0f64, 2.0f64, ANNULUS_DEPTH);
        let id = |i: usize, j: usize, k: usize| (j % n_t) + n_t * (i + (n_r + 1) * k);
        let mut points = vec![[0.0; 3]; n_t * (n_r + 1) * 2];
        for k in 0..2 {
            for i in 0..=n_r {
                for j in 0..n_t {
                    let (r, t) = (r_in + (r_out - r_in) * i as f64 / n_r as f64, std::f64::consts::TAU * j as f64 / n_t as f64);
                    points[id(i, j, k)] = [r * t.cos(), r * t.sin(), depth * k as f64];
                }
            }
        }
        let mut cells = Vec::new();
        for i in 0..n_r {
            for j in 0..n_t {
                let c = [
                    id(i, j, 0),
                    id(i + 1, j, 0),
                    id(i + 1, j + 1, 0),
                    id(i, j + 1, 0),
                    id(i, j, 1),
                    id(i + 1, j, 1),
                    id(i + 1, j + 1, 1),
                    id(i, j + 1, 1),
                ];
                cells.push(Cell { shape: Shape::Hex8, nodes: c.map(|v| v as u32) });
            }
        }
        (FlowMesh::new(points.clone(), cells).unwrap(), points)
    }

    /// A seed is located in the cell holding it, outside the mesh it is not, and a point near a shared face is in one
    /// of the two cells.
    #[test]
    fn locate_finds_the_holding_cell() {
        let (points, cells) = hex_box([2, 2, 2], [1.0, 1.0, 1.0], 0.0);
        let mesh = FlowMesh::new(points, cells).unwrap();
        assert_eq!(mesh.locate([0.5, 0.5, 0.5]), Some(0));
        assert_eq!(mesh.locate([1.5, 0.5, 1.5]), Some(5));
        assert!(mesh.locate([2.5, 0.5, 0.5]).is_none());
        assert!(mesh.locate([-0.1, 0.5, 0.5]).is_none());
        assert!(mesh.locate([0.5, 0.5, f64::NAN]).is_none());
    }

    /// The bounds, sizes and neighbours of a box: the size is the cell edge (volume over the largest face is an edge),
    /// an interior face is shared and a boundary face has none.
    #[test]
    fn neighbours_and_sizes_of_a_box() {
        let (points, cells) = hex_box([2, 1, 1], [2.0, 1.0, 1.0], 0.0);
        let mesh = FlowMesh::new(points, cells).unwrap();
        assert_eq!(mesh.bounds().max, Vec3::new(4.0, 1.0, 1.0));
        assert!(mesh.size.iter().all(|s| (s - 1.0).abs() <= 1e-12), "{:?}", mesh.size);
        // Cell 0 across its +x face (face 3) is cell 1; its −x face (face 5) is a boundary.
        assert_eq!(mesh.neighbour[0][3], 1);
        assert_eq!(mesh.neighbour[0][5], NONE);
        assert_eq!(mesh.neighbour[1][5], 0);
    }

    /// Hostile input is refused with an error: NaN seeds, too many seeds, NaN or misshaped velocities, a cell naming a
    /// missing node, a flat cell.
    #[test]
    fn hostile_input_is_refused() {
        let (points, cells) = hex_box([2, 2, 1], [1.0, 1.0, 1.0], 0.0);
        let mesh = FlowMesh::new(points.clone(), cells.clone()).unwrap();
        let velocity = at_nodes(&points, |_| [1.0, 0.0, 0.0]);
        assert!(matches!(mesh.streamlines(&velocity, &[[f64::NAN, 0.0, 0.0]], None, 10), Err(FlowMeshError::NotFinite { what: "seed", .. })));
        let many = vec![[0.5, 0.5, 0.5]; MAX_STREAMLINES + 1];
        assert!(matches!(mesh.streamlines(&velocity, &many, None, 10), Err(FlowMeshError::Seeds { .. })));
        assert!(matches!(mesh.streamlines(&velocity[1..], &[], None, 10), Err(FlowMeshError::Velocities { .. })));
        let mut bad = velocity.clone();
        bad[2][1] = f64::INFINITY;
        assert!(matches!(mesh.streamlines(&bad, &[], None, 10), Err(FlowMeshError::NotFinite { what: "velocity", .. })));
        assert!(matches!(mesh.streamlines(&velocity, &[[0.5; 3]], Some([f64::NAN, 0.0, 0.0]), 10), Err(FlowMeshError::NotFinite { .. })));
        let mut missing = cells.clone();
        missing[0].nodes[7] = 999;
        let missing_corner = Cell { nodes: [0, 1, 4, 3, 9, 10, 13, 999], shape: Shape::Hex8 };
        missing.push(missing_corner);
        assert!(matches!(FlowMesh::new(points.clone(), missing), Err(FlowMeshError::Cell { .. })));
        let flat = vec![Cell { shape: Shape::Hex8, nodes: [0, 1, 0, 1, 0, 1, 0, 1] }];
        assert!(matches!(FlowMesh::new(points.clone(), flat), Err(FlowMeshError::Cell { reason: "has no volume", .. })));
        let mut nan_point = points.clone();
        nan_point[0][0] = f64::NAN;
        assert!(matches!(FlowMesh::new(nan_point, cells), Err(FlowMeshError::NotFinite { what: "point", index: 0 })));
    }
}
