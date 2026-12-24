//! The TEM mode of a port whose face is a ring between two conductors, such as a coaxial
//! line's, in one uniform medium (docs/rfc/0001-phase3-driven.md §3.1).
//!
//! **Mode.** A line of two separate conductors in a uniform medium carries a mode with no field
//! along the line, at every frequency: its transverse field is a static one, e = −∇φ with
//! ∇²φ = 0 on the cross-section and φ constant on each conductor, and β = k₀ √(εᵣ μᵣ), its wave
//! impedance that of the medium, η = η₀ √(μᵣ/εᵣ) (D. M. Pozar, *Microwave Engineering*, 4th ed.,
//! Wiley 2012, §3.1). So a port needs one Laplace solve, no eigenproblem. φ is 1 on the inner
//! conductor and 0 on the outer one, so e points outwards on every such port and the signs of
//! the S-matrix agree between ports.
//!
//! **Characteristic impedance.** At 1 V between the conductors the mode carries the power
//! W / (2 η), W = ∫ |∇φ|² dS, and a line of impedance Z₀ carries 1 / (2 Z₀), so Z₀ = η / W: for
//! a coaxial line of radii a < b, W = 2π / ln(b/a) and Z₀ = η ln(b/a) / 2π (Pozar §3.5). φ
//! minimises W among the potentials with its boundary values (Dirichlet's principle), so on a
//! given cross-section the discrete W is never below the exact one and Z₀ never above it.
//!
//! **Elements.** Lagrange triangles on the port's faces, of the edge elements' order: the
//! tangential traces of the edge elements of order p hold the gradients of the Lagrange
//! functions of degree p, so e lies in the space the three-dimensional field is sought in and
//! its projection on that space loses nothing.
//!
//! **The next mode.** In a uniform medium the other modes are TE and TM, and their k_c² are the
//! eigenvalues of −∇² on the cross-section: those with ∂H_z/∂n = 0 on the conductors for TE (but
//! the zero of a constant H_z), those with E_z = 0 there for TM (Pozar §3.1). The lowest non-zero
//! one of the first kind is below every one of the second (N. Filonov, *On an inequality between
//! Dirichlet and Neumann eigenvalues for the Laplace operator*, St. Petersburg Math. J.
//! 16(2):413–416, 2005), whatever the section's shape, so it is the cutoff of the next mode:
//! TE₁₁ of a coaxial line. It is found on quadratic triangles at both orders. A Rayleigh
//! quotient's minimum over a smaller space, it lies above the section's own.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::frame::{Vec3, add, cross, dot, scale, sub};
use fieldcraft_fem::quadrature::Rule;

use crate::analysis::{TOLERANCE, lanczos_basis};
use crate::cavity::{factor_error, restrict};
use crate::cholesky::{Factor, UpperColumns};
use crate::eigen::{Operator, Wanted, lanczos};
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, NodeGraph, add_dofs};
use crate::{Error, Limits, Result};

/// A triangle of a port's face: its corners' node labels and positions.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Triangle {
    pub(crate) labels: [u32; 3],
    pub(crate) corners: [Vec3; 3],
}

impl Triangle {
    /// The edges, each by its sorted labels.
    fn edges(&self) -> [[u32; 2]; 3] {
        let [a, b, c] = self.labels;
        [edge(a, b), edge(b, c), edge(a, c)]
    }

    /// The area and the gradients of the three area coordinates, in the triangle's plane.
    fn gradients(&self) -> Result<(f64, [Vec3; 3])> {
        let [a, b, c] = self.corners;
        let n = cross(sub(b, a), sub(c, a));
        // |n| without squaring its parts, which underflow on a tiny triangle.
        let twice = libm::hypot(libm::hypot(n[0], n[1]), n[2]);
        if !(twice.is_finite() && twice > 0.0) {
            return Err(Error::Invalid(format!("the port's face on nodes {:?} has no area", self.labels)));
        }
        let n = n.map(|x| x / twice);
        // ∇λ of a corner is n × (the edge facing it) / (2 A).
        let gradient = |from: Vec3, to: Vec3| cross(n, sub(to, from)).map(|x| x / twice);
        Ok((twice / 2.0, [gradient(b, c), gradient(c, a), gradient(a, b)]))
    }
}

fn edge(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

/// A place of a Lagrange function: a corner `[n, n]` or an edge's middle `[a, b]`, a < b.
type FunctionSite = [u32; 2];

/// The rims of a ring: each one's corners and edges.
#[derive(Debug)]
pub(crate) struct Ring {
    inner: BTreeSet<FunctionSite>,
    outer: BTreeSet<FunctionSite>,
}

/// The ring that `triangles` of the plane normal to `axis` tile, both its rims on conductors
/// (`on_conductor`, by an edge's sorted labels); `None` when they do not tile a ring. A ring with an
/// edge of a rim off the conductors, or an edge between the rims on one, has another mode: refused.
pub(crate) fn find_ring(name: &str, triangles: &[Triangle], axis: usize, on_conductor: impl Fn([u32; 2]) -> bool) -> Result<Option<Ring>> {
    let mut edges: BTreeMap<[u32; 2], u32> = BTreeMap::new();
    let mut positions: BTreeMap<u32, Vec3> = BTreeMap::new();
    let mut area = 0.0;
    for t in triangles {
        for e in t.edges() {
            *edges.entry(e).or_default() += 1;
        }
        positions.extend(t.labels.into_iter().zip(t.corners));
        area += t.gradients()?.0;
    }
    if edges.values().any(|n| *n > 2) {
        return Ok(None);
    }
    let rim: Vec<[u32; 2]> = edges.iter().filter(|(_, n)| **n == 1).map(|(e, _)| *e).collect();
    let Some([first, second]) = two_closed_loops(&rim) else { return Ok(None) };
    // Two closed rims bound a ring, and not two separate pieces, when the faces' area is the
    // difference of the rims' (their sum for two pieces).
    let (first_area, second_area) = (enclosed_area(&first, &positions, axis), enclosed_area(&second, &positions, axis));
    let (inner, outer, ring_area) =
        if first_area < second_area { (first, second, second_area - first_area) } else { (second, first, first_area - second_area) };
    if !((area - ring_area).abs() <= TOLERANCE * first_area.max(second_area)) {
        return Ok(None);
    }
    if !rim.iter().all(|e| on_conductor(*e)) {
        return Err(Error::NotSupported(format!(
            "port `{name}`: its faces are a ring whose rims are not both on conductors (a perfect_conductor or conductor boundary condition); its mode is not a line's TEM mode"
        )));
    }
    if edges.iter().any(|(e, n)| *n == 2 && on_conductor(*e)) {
        return Err(Error::NotSupported(format!(
            "port `{name}`: a conductor meets its faces between the two rims; a ring port is the space between two conductors, for now"
        )));
    }
    let sites = |corners: &[u32]| -> BTreeSet<FunctionSite> {
        let next = corners.iter().skip(1).chain(corners.first());
        corners.iter().map(|n| [*n, *n]).chain(corners.iter().zip(next).map(|(a, b)| edge(*a, *b))).collect()
    };
    Ok(Some(Ring { inner: sites(&inner), outer: sites(&outer) }))
}

/// The two closed loops `rim`'s edges make, each by its corners in order; `None` when they make
/// another number of loops, or meet otherwise than two at a corner.
fn two_closed_loops(rim: &[[u32; 2]]) -> Option<[Vec<u32>; 2]> {
    let mut beside: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for [a, b] in rim {
        beside.entry(*a).or_default().push(*b);
        beside.entry(*b).or_default().push(*a);
    }
    if beside.values().any(|n| n.len() != 2) {
        return None;
    }
    let mut out: Vec<Vec<u32>> = Vec::new();
    while let Some(&start) = beside.keys().next() {
        if out.len() == 2 {
            return None;
        }
        // Each corner leaves the map as it is passed, so the walk ends.
        let (mut corners, mut here) = (Vec::new(), start);
        while let Some(next) = beside.remove(&here) {
            corners.push(here);
            match next.into_iter().find(|n| beside.contains_key(n)) {
                Some(n) => here = n,
                None => break,
            }
        }
        out.push(corners);
    }
    out.try_into().ok()
}

/// The area a loop of corners encloses in the plane normal to `axis` (the shoelace formula, about
/// its first corner).
fn enclosed_area(corners: &[u32], positions: &BTreeMap<u32, Vec3>, axis: usize) -> f64 {
    let points: Vec<Vec3> = corners.iter().filter_map(|n| positions.get(n).copied()).collect();
    let Some(origin) = points.first().copied() else { return 0.0 };
    let twice: f64 = points
        .windows(2)
        .map(|w| match w {
            [p, q] => cross(sub(*p, origin), sub(*q, origin)).get(axis).copied().unwrap_or(0.0),
            _ => 0.0,
        })
        .sum();
    twice.abs() / 2.0
}

/// A ring's TEM mode.
#[derive(Debug)]
pub(crate) struct TemMode {
    /// e at each triangle's corners, linear between them, ∫ e · e dS = 1.
    pub(crate) field: Vec<[Vec3; 3]>,
    /// Z₀ / η = 1 / ∫ |∇φ|² dS.
    pub(crate) impedance_over_eta: f64,
    /// The next mode's k_c², 1/m².
    pub(crate) next_cutoff2: f64,
}

/// The TEM mode of `ring`, tiled by `triangles`, on Lagrange triangles of `degree` 1 or 2.
pub(crate) fn solve(triangles: &[Triangle], ring: &Ring, degree: u8, limits: &Limits) -> Result<TemMode> {
    let system = SectionSystem::new(triangles, degree)?;
    let phi = system.potential(ring, limits)?;
    let mut image = vec![0.0; phi.len()];
    system.stiffness.mul(&phi, &mut image);
    let energy: f64 = phi.iter().zip(&image).map(|(x, y)| x * y).sum();
    if !(energy.is_finite() && energy > 0.0) {
        return Err(Error::Internal(format!("the port's static field has the energy {energy}")));
    }
    let amplitude = -1.0 / energy.sqrt();
    let mut field = Vec::with_capacity(triangles.len());
    for (t, functions) in triangles.iter().zip(&system.triangle_functions) {
        let (_, g) = t.gradients()?;
        field.push([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|l| {
            lagrange_functions(degree, l, &g)
                .iter()
                .zip(functions)
                .fold([0.0; 3], |e, ((_, gradient), i)| add(e, scale(*gradient, amplitude * phi.get(*i).copied().unwrap_or(0.0))))
        }));
    }
    let next_cutoff2 = if degree == 2 { system.next_cutoff2(limits)? } else { SectionSystem::new(triangles, 2)?.next_cutoff2(limits)? };
    Ok(TemMode { field, impedance_over_eta: 1.0 / energy, next_cutoff2 })
}

/// The Lagrange functions of `degree` at area coordinates `l`, each with its gradient, `g` those
/// of the area coordinates: the corners', then at degree 2 those of the edges ab, bc and ac.
fn lagrange_functions(degree: u8, l: [f64; 3], g: &[Vec3; 3]) -> Vec<(f64, Vec3)> {
    let corners = l.into_iter().zip(*g);
    if degree < 2 {
        return corners.collect();
    }
    let middle = |i: usize, j: usize| (4.0 * l[i] * l[j], add(scale(g[j], 4.0 * l[i]), scale(g[i], 4.0 * l[j])));
    corners.map(|(l, g)| (l * (2.0 * l - 1.0), scale(g, 4.0 * l - 1.0))).chain([middle(0, 1), middle(1, 2), middle(0, 2)]).collect()
}

/// The stiffness ∫ ∇u · ∇v dS and mass ∫ u v dS of Lagrange triangles, without conditions.
struct SectionSystem {
    /// Each function's place, ascending, and its number.
    function_index: BTreeMap<FunctionSite, usize>,
    /// Each triangle's functions, in [`lagrange_functions`]' order.
    triangle_functions: Vec<Vec<usize>>,
    stiffness: Csr,
    mass: Csr,
    /// The functions in a fill-reducing order.
    order: Vec<usize>,
    /// The faces' extent, squared.
    diagonal_squared: f64,
}

impl SectionSystem {
    fn new(triangles: &[Triangle], degree: u8) -> Result<SectionSystem> {
        let sites_of = |t: &Triangle| -> Vec<FunctionSite> {
            let corners = t.labels.map(|n| [n, n]);
            if degree < 2 { corners.to_vec() } else { corners.into_iter().chain(t.edges()).collect() }
        };
        let mut points: BTreeMap<FunctionSite, Vec3> = BTreeMap::new();
        for t in triangles {
            let [a, b, c] = t.corners;
            let middle = |p: Vec3, q: Vec3| scale(add(p, q), 0.5);
            points.extend(sites_of(t).into_iter().zip([a, b, c, middle(a, b), middle(b, c), middle(a, c)]));
        }
        let function_index: BTreeMap<FunctionSite, usize> = points.keys().enumerate().map(|(i, p)| (*p, i)).collect();
        let triangle_functions: Vec<Vec<usize>> =
            triangles.iter().map(|t| sites_of(t).iter().filter_map(|p| function_index.get(p).copied()).collect()).collect();
        let graph = NodeGraph::new(function_index.len(), triangle_functions.iter());
        let mut stiffness = zero_matrix(&graph);
        let mut mass = stiffness.clone();
        // Exact for polynomials of degree 4, the mass's at degree 2.
        let rule = Rule::TriConical(3).points();
        for (t, dofs) in triangles.iter().zip(&triangle_functions) {
            let (area, g) = t.gradients()?;
            let width = dofs.len();
            let (mut ke, mut me) = (vec![0.0; width * width], vec![0.0; width * width]);
            for q in &rule {
                let f = lagrange_functions(degree, [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]], &g);
                // The rule's weights sum to the reference triangle's area, 1/2.
                let w = 2.0 * q.weight * area;
                let pairs = f.iter().flat_map(|a| f.iter().map(move |b| (a, b)));
                for ((ke, me), ((va, ga), (vb, gb))) in ke.iter_mut().zip(&mut me).zip(pairs) {
                    *ke += w * dot(*ga, *gb);
                    *me += w * va * vb;
                }
            }
            add_dofs(&mut stiffness, dofs, &ke)?;
            add_dofs(&mut mass, dofs, &me)?;
        }
        let xyz: Vec<Vec3> = points.into_values().collect();
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &xyz {
            lo = [0, 1, 2].map(|d| lo[d].min(p[d]));
            hi = [0, 1, 2].map(|d| hi[d].max(p[d]));
        }
        let extent = sub(hi, lo);
        let order = fill_reducing_order(&xyz, &graph.adjacency);
        Ok(SectionSystem { function_index, triangle_functions, stiffness, mass, order, diagonal_squared: dot(extent, extent) })
    }

    /// φ, harmonic between 1 on the inner rim and 0 on the outer one.
    fn potential(&self, ring: &Ring, limits: &Limits) -> Result<Vec<f64>> {
        let mut phi = vec![0.0; self.function_index.len()];
        let mut held = vec![false; self.function_index.len()];
        for (rim, value) in [(&ring.inner, 1.0), (&ring.outer, 0.0)] {
            for i in rim.iter().filter_map(|p| self.function_index.get(p)) {
                if let (Some(x), Some(h)) = (phi.get_mut(*i), held.get_mut(*i)) {
                    (*x, *h) = (value, true);
                }
            }
        }
        let free: Vec<usize> = self.order.iter().copied().filter(|i| !held.get(*i).copied().unwrap_or(true)).collect();
        // One layer of linear triangles has no function between the rims.
        if free.is_empty() {
            return Ok(phi);
        }
        let mut load = vec![0.0; phi.len()];
        self.stiffness.mul(&phi, &mut load);
        let mut x: Vec<f64> = free.iter().map(|i| -load.get(*i).copied().unwrap_or(0.0)).collect();
        factor(&restrict(&self.stiffness, &free), limits)?.solve(&mut x)?;
        for (i, v) in free.iter().zip(x) {
            if let Some(p) = phi.get_mut(*i) {
                *p = v;
            }
        }
        Ok(phi)
    }

    /// The lowest non-zero eigenvalue of K x = k_c² M x.
    fn next_cutoff2(&self, limits: &Limits) -> Result<f64> {
        // A shift below the spectrum, whose lowest value is the constant's zero, of the size of
        // the eigenvalues looked for: the lowest of a box of the faces' diagonal.
        let shift = -std::f64::consts::PI * std::f64::consts::PI / self.diagonal_squared;
        if !shift.is_finite() {
            return Err(Error::Invalid("the port's faces are too small for its cutoff frequency to be a finite number".into()));
        }
        let (stiffness, mass) = (restrict(&self.stiffness, &self.order), restrict(&self.mass, &self.order));
        let factor = factor(&stiffness.add_scaled(-shift, &mass)?, limits)?;
        let n = mass.n;
        let wanted = Wanted { count: 2, min: f64::NEG_INFINITY, max: f64::INFINITY };
        // A block of three: the constant and the pair of a section with a symmetry of rotation.
        let pairs = lanczos(&NeumannOperator { mass, factor }, shift, wanted, 3, lanczos_basis(limits, n), TOLERANCE)?;
        pairs.values.get(1).copied().ok_or_else(|| Error::NotConverged("the port's next mode was not found".into()))
    }
}

/// A zero matrix of one unknown a node on `graph`'s pattern.
fn zero_matrix(graph: &NodeGraph) -> Csr {
    let mut ptr = Vec::with_capacity(graph.adjacency.len() + 1);
    ptr.push(0);
    let mut idx = Vec::new();
    for row in &graph.adjacency {
        idx.extend_from_slice(row);
        ptr.push(idx.len());
    }
    Csr { n: graph.adjacency.len(), val: vec![0.0; idx.len()], ptr, idx }
}

fn factor(a: &Csr, limits: &Limits) -> Result<Factor> {
    Factor::new(&UpperColumns::from_symmetric(a), limits.max_factor_entries).map_err(factor_error)
}

/// (K − σM)⁻¹ M of the section, σ below its spectrum.
struct NeumannOperator {
    mass: Csr,
    factor: Factor,
}

impl Operator for NeumannOperator {
    fn n(&self) -> usize {
        self.mass.n
    }

    fn mass(&self, x: &[f64], y: &mut [f64]) {
        self.mass.mul(x, y);
    }

    fn solve(&self, x: &mut [f64]) -> Result<()> {
        self.factor.solve(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// A ring of `radial` by `around` cells between the radii `a` and `b` in the plane z = 0,
    /// each cell cut in two; radii in geometric progression.
    fn section(radial: u32, around: u32, a: f64, b: f64) -> Vec<Triangle> {
        let node = |i: u32, j: u32| {
            let j = j % around;
            let (r, angle) = (a * (b / a).powf(f64::from(i) / f64::from(radial)), 2.0 * PI * f64::from(j) / f64::from(around));
            (1 + i + (radial + 1) * j, [r * libm::cos(angle), r * libm::sin(angle), 0.0])
        };
        let mut out = Vec::new();
        for i in 0..radial {
            for j in 0..around {
                let (p, q, r, s) = (node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1));
                for t in [[p, q, r], [p, r, s]] {
                    out.push(Triangle { labels: t.map(|x| x.0), corners: t.map(|x| x.1) });
                }
            }
        }
        out
    }

    /// Edges on the two rims of [`section`].
    fn on_rims(radial: u32) -> impl Fn([u32; 2]) -> bool {
        move |e| [0, radial].iter().any(|i| e.iter().all(|n| (n - 1) % (radial + 1) == *i))
    }

    fn mode(radial: u32, around: u32, a: f64, b: f64, degree: u8) -> TemMode {
        let t = section(radial, around, a, b);
        let ring = find_ring("p", &t, 2, on_rims(radial)).unwrap().unwrap();
        solve(&t, &ring, degree, &Limits::default()).unwrap()
    }

    /// TE₁₁'s k_c of a coaxial line: the lowest root of J₁'(k a) Y₁'(k b) − J₁'(k b) Y₁'(k a)
    /// (Pozar §3.5), bisected about its estimate 2 / (a + b).
    fn te11(a: f64, b: f64) -> f64 {
        let dj = |x: f64| libm::j0(x) - libm::j1(x) / x;
        let dy = |x: f64| libm::y0(x) - libm::y1(x) / x;
        let f = |k: f64| dj(k * a) * dy(k * b) - dj(k * b) * dy(k * a);
        let (mut lo, mut hi) = (1.6 / (a + b), 2.4 / (a + b));
        assert!(f(lo) * f(hi) < 0.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if f(lo) * f(mid) <= 0.0 { hi = mid } else { lo = mid }
        }
        0.5 * (lo + hi)
    }

    /// Z₀ / η = ln(b/a) / 2π and the TE₁₁ cutoff of a coaxial line, their errors falling at least
    /// as h² (the faces' straight edges on the circles): fourfold when the cells halve, to a tenth.
    #[test]
    fn a_coaxial_line_has_its_impedance_and_next_cutoff() {
        let (a, b) = (1.0, 2.3);
        let (z, k) = (libm::log(b / a) / (2.0 * PI), te11(a, b));
        for degree in [1, 2] {
            let errors = |n: u32| {
                let m = mode(2 * n, 12 * n, a, b, degree);
                ((m.impedance_over_eta / z - 1.0).abs(), (m.next_cutoff2.sqrt() / k - 1.0).abs())
            };
            let ((z1, k1), (z2, k2), (z4, k4)) = (errors(1), errors(2), errors(4));
            assert!(z2 < z1 / 3.6 && z4 < z2 / 3.6, "Z0 {z1:e} {z2:e} {z4:e}");
            assert!(k2 < k1 / 3.6 && k4 < k2 / 3.6, "k_c {k1:e} {k2:e} {k4:e}");
        }
    }

    /// `triangles` of [`section`] with the inner circle moved by `d` along x, the outer one kept.
    fn off_centre(triangles: Vec<Triangle>, a: f64, b: f64, d: f64) -> Vec<Triangle> {
        let moved = |p: Vec3| add(p, [d * (b - libm::hypot(p[0], p[1])) / (b - a), 0.0, 0.0]);
        triangles.into_iter().map(|t| Triangle { corners: t.corners.map(moved), ..t }).collect()
    }

    /// Z₀ / η = arccosh((a² + b² − d²) / 2ab) / 2π of a line whose centres are d apart, in each
    /// coordinate plane and away from the origin, its error falling as in the test above. 1 / it is
    /// the conduction shape factor of the two cylinders, the same integral of the same potential
    /// (J. H. Lienhard V and J. H. Lienhard IV, *A Heat Transfer Textbook*, 6th ed., Phlogiston
    /// Press 2024, Table 5.4, item 11).
    #[test]
    fn an_off_centre_line_has_its_impedance_in_every_plane() {
        let (a, b, d) = (1.0, 2.3, 0.65);
        let exact = libm::acosh((a * a + b * b - d * d) / (2.0 * a * b)) / (2.0 * PI);
        for (axis, degree) in (0..3).flat_map(|axis| [(axis, 1), (axis, 2)]) {
            let error = |n: u32| {
                // z turned onto `axis`, then the section moved off the origin.
                let place = |p: Vec3| add(std::array::from_fn(|k| p[(k + 5 - axis) % 3]), [3.0, -4.0, 5.0]);
                let t: Vec<Triangle> =
                    off_centre(section(2 * n, 12 * n, a, b), a, b, d).into_iter().map(|t| Triangle { corners: t.corners.map(place), ..t }).collect();
                let ring = find_ring("p", &t, axis, on_rims(2 * n)).unwrap().unwrap();
                (solve(&t, &ring, degree, &Limits::default()).unwrap().impedance_over_eta / exact - 1.0).abs()
            };
            let (e1, e2, e4) = (error(1), error(2), error(4));
            assert!(e2 < e1 / 3.6 && e4 < e2 / 3.6, "axis {axis}, degree {degree}: {e1:e} {e2:e} {e4:e}");
        }
    }

    /// The mode's square integrates to 1, it points from the inner conductor to the outer one,
    /// and it scales with the section: Z₀ / η does not change, k_c² falls as 1 / size².
    #[test]
    fn the_mode_is_normalised_and_scales() {
        for degree in [1, 2] {
            let t = section(3, 16, 1.0, 2.0);
            let m = mode(3, 16, 1.0, 2.0, degree);
            let mut norm = 0.0;
            for (t, e) in t.iter().zip(&m.field) {
                let area = t.gradients().unwrap().0;
                for q in Rule::TriConical(3).points() {
                    let l = [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]];
                    let at = |v: &[Vec3; 3]| (0..3).fold([0.0; 3], |s, k| add(s, scale(v[k], l[k])));
                    let (v, p) = (at(e), at(&t.corners));
                    assert!(dot(v, p) > 0.0);
                    norm += 2.0 * q.weight * area * dot(v, v);
                }
            }
            assert!((norm - 1.0).abs() <= TOLERANCE, "{norm}");
            let small = mode(3, 16, 1e-3, 2e-3, degree);
            assert!((small.impedance_over_eta / m.impedance_over_eta - 1.0).abs() <= TOLERANCE);
            assert!((small.next_cutoff2 * 1e-6 / m.next_cutoff2 - 1.0).abs() <= TOLERANCE);
        }
    }

    #[test]
    fn only_a_ring_between_conductors_is_one() {
        let t = section(2, 8, 1.0, 2.0);
        // A rim off the conductors, and a conductor between the rims.
        let refused = |on: &dyn Fn([u32; 2]) -> bool| find_ring("p", &t, 2, on).unwrap_err().to_string();
        assert!(refused(&|_| false).contains("rims are not both on conductors"));
        assert!(refused(&|e| e.iter().all(|n| (n - 1) % 3 == 0)).contains("rims are not both on conductors"));
        assert!(refused(&|_| true).contains("between the two rims"));
        let none = |t: &[Triangle]| find_ring("p", t, 2, |_| true).unwrap().is_none();
        // One triangle (one rim), two apart (two rims, but two pieces), and a ring opened by a
        // missing face, whose rims meet or join.
        assert!(none(&t[..1]));
        let mut apart = t[0];
        apart.labels = [101, 102, 103];
        apart.corners = apart.corners.map(|p| add(p, [10.0, 0.0, 0.0]));
        assert!(none(&[t[0], apart]));
        assert!(none(&t[1..]));
        // A face given twice.
        let mut twice = t.clone();
        twice.extend([t[0], t[0]]);
        assert!(none(&twice));
        assert!(none(&[]));
    }

    /// The factor's cap holds for the port's own solves.
    #[test]
    fn a_section_too_large_for_the_factor_is_refused() {
        let t = section(4, 16, 1.0, 2.0);
        let ring = find_ring("p", &t, 2, on_rims(4)).unwrap().unwrap();
        let limits = Limits { max_factor_entries: 10, ..Limits::default() };
        assert!(matches!(solve(&t, &ring, 2, &limits), Err(Error::Limit(_))));
    }
}
