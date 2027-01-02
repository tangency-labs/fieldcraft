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
//!
//! **Two strips in a shield.** Three conductors in one medium carry two TEM modes, the gradients
//! of φ₁ and φ₂, each 1 on its strip and 0 on the other conductors. With W_ij = ∫ ∇φᵢ · ∇φⱼ dS, a
//! pair orthonormal in ∫ e · e dS is the strips at equal voltages, φ₁ + φ₂, and what is orthogonal
//! to it, (W₁₂ + W₂₂) φ₁ − (W₁₁ + W₁₂) φ₂. On identical strips these are the even and the odd
//! mode, and a strip's impedance to the shield is Z₀ₑ = η / (W₁₁ + W₁₂) and Z₀ₒ = η / (W₁₁ − W₁₂)
//! (S. B. Cohn, *Shielded coupled-strip transmission line*, IRE Trans. Microwave Theory Tech.
//! 3(5):29–38, 1955; Pozar §7.6). W's eigenvectors would do as well, but on weakly coupled strips
//! they are nearly degenerate and a slight asymmetry of the mesh turns them off even and odd.
//!
//! A strip may be a hole in the faces or, without thickness, a line of their edges. H_z differs
//! between the two sides of such a line, so the next mode is found on faces cut open along it.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::frame::{Vec3, add, cross, dot, scale, sub};
use fieldcraft_fem::quadrature::Rule;

use crate::analysis::{TOLERANCE, lanczos_basis};
use crate::cavity::{connected, factor_error, restrict};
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
    pub(crate) fn edges(&self) -> [[u32; 2]; 3] {
        let [a, b, c] = self.labels;
        [edge(a, b), edge(b, c), edge(a, c)]
    }

    /// The area and the gradients of the three area coordinates, in the triangle's plane.
    pub(crate) fn gradients(&self) -> Result<(f64, [Vec3; 3])> {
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

pub(crate) fn edge(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

/// The triangles on each edge, by the edge's sorted labels.
pub(crate) fn edge_triangles(triangles: &[Triangle]) -> BTreeMap<[u32; 2], Vec<usize>> {
    let mut edges: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (i, t) in triangles.iter().enumerate() {
        for e in t.edges() {
            edges.entry(e).or_default().push(i);
        }
    }
    edges
}

/// A place of a Lagrange function: a corner `[n, n]` or an edge's middle `[a, b]`, a < b.
pub(crate) type FunctionSite = [u32; 2];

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
    let edges = edge_triangles(triangles);
    let mut positions: BTreeMap<u32, Vec3> = BTreeMap::new();
    let mut area = 0.0;
    for t in triangles {
        positions.extend(t.labels.into_iter().zip(t.corners));
        area += t.gradients()?.0;
    }
    if edges.values().any(|on| on.len() > 2) {
        return Ok(None);
    }
    let rim: Vec<[u32; 2]> = edges.iter().filter(|(_, on)| on.len() == 1).map(|(e, _)| *e).collect();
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
    if edges.iter().any(|(e, on)| on.len() == 2 && on_conductor(*e)) {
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

/// Two strips inside a shield.
#[derive(Debug)]
pub(crate) struct CoupledStrips {
    /// The strips' sites. The first is the lower one along the axis their centres are further
    /// apart on, so that the odd mode has one sign on every port of a line.
    strips: [BTreeSet<FunctionSite>; 2],
    shield: BTreeSet<FunctionSite>,
    /// The faces' triangles, relabelled so that those on the two sides of a strip without
    /// thickness share no corner there.
    opened: Vec<Triangle>,
}

/// The part of the graph `links` each of its members is in, by the part's smallest member.
fn part_of<K: Copy + Ord>(links: impl IntoIterator<Item = (K, K)>) -> BTreeMap<K, K> {
    connected(links).into_iter().flat_map(|(part, members)| members.into_iter().map(move |k| (k, part))).collect()
}

/// The sites of each conductor on a port's faces: the conducting edges, joined where they meet.
pub(crate) fn conductors(edges: &BTreeMap<[u32; 2], Vec<usize>>, on_conductor: impl Fn([u32; 2]) -> bool) -> Vec<BTreeSet<FunctionSite>> {
    let conducting: Vec<[u32; 2]> = edges.keys().copied().filter(|e| on_conductor(*e)).collect();
    let part = part_of(conducting.iter().map(|[a, b]| (*a, *b)));
    let mut conductors: BTreeMap<u32, BTreeSet<FunctionSite>> = BTreeMap::new();
    for [a, b] in conducting {
        conductors.entry(part.get(&a).copied().unwrap_or(a)).or_default().extend([[a, a], [b, b], [a, b]]);
    }
    conductors.into_values().collect()
}

/// The conductor on the faces' outer rim, which holds the corner furthest out along any direction
/// (here the axis `u` of the faces' plane), and the others.
pub(crate) fn split_shield(
    name: &str,
    mut conductors: Vec<BTreeSet<FunctionSite>>,
    positions: &BTreeMap<u32, Vec3>,
    u: usize,
) -> Result<(BTreeSet<FunctionSite>, Vec<BTreeSet<FunctionSite>>)> {
    let along = |p: &Vec3| p.get(u).copied().unwrap_or(0.0);
    let outermost = positions.iter().min_by(|(_, p), (_, q)| along(p).total_cmp(&along(q))).map(|(n, _)| [*n, *n]);
    let Some(shield) = outermost.and_then(|n| conductors.iter().position(|c| c.contains(&n))) else {
        return Err(Error::Internal(format!("port `{name}`: no conductor on its outer rim")));
    };
    Ok((conductors.remove(shield), conductors))
}

/// The two strips and the shield round them on the faces `triangles` of the plane normal to
/// `axis`, from the edges on conductors (`on_conductor`, by an edge's sorted labels); `None` when
/// fewer than two conductors lie inside the outermost one. Conductors that touch are one. More
/// than two strips, a rim off the conductors and faces in separate parts are refused.
pub(crate) fn find_coupled(
    name: &str,
    triangles: &[Triangle],
    axis: usize,
    on_conductor: impl Fn([u32; 2]) -> bool,
) -> Result<Option<CoupledStrips>> {
    let edges = edge_triangles(triangles);
    let positions: BTreeMap<u32, Vec3> = triangles.iter().flat_map(|t| t.labels.into_iter().zip(t.corners)).collect();
    if edges.values().any(|on| on.len() > 2) {
        return Ok(None);
    }
    let conductors = conductors(&edges, &on_conductor);
    if conductors.len() < 3 {
        return Ok(None);
    }
    if edges.iter().any(|(e, on)| on.len() == 1 && !on_conductor(*e)) {
        return Err(Error::NotSupported(format!(
            "port `{name}`: {} conductors meet its faces, but a rim of the faces is not on a conductor (a perfect_conductor or conductor boundary condition); a port on two strips needs a closed shield round them",
            conductors.len()
        )));
    }
    let along = |p: &Vec3, d: usize| p.get(d).copied().unwrap_or(0.0);
    let [u, v] = [(axis + 1) % 3, (axis + 2) % 3];
    let (shield, strips) = split_shield(name, conductors, &positions, u)?;
    let count = strips.len();
    let Ok([first, second]) = <[BTreeSet<FunctionSite>; 2]>::try_from(strips) else {
        return Err(Error::NotSupported(format!("port `{name}`: {count} conductors inside its shield (two at most, for now)")));
    };
    let Some(opened) = open_along_conductors(triangles, &edges, on_conductor)? else {
        return Err(Error::NotSupported(format!(
            "port `{name}`: its faces are in separate parts, or conductors cut them into some; give each part a port of its own"
        )));
    };
    // Twice the offset between the centres of the strips' extents.
    let ends = |strip: &BTreeSet<FunctionSite>, d: usize| {
        let places = || strip.iter().filter(|[a, b]| a == b).filter_map(|[n, _]| positions.get(n)).map(|p| along(p, d));
        places().fold(f64::INFINITY, f64::min) + places().fold(f64::NEG_INFINITY, f64::max)
    };
    let [du, dv] = [u, v].map(|d| ends(&second, d) - ends(&first, d));
    // A tie goes to u, whatever the rounding.
    let offset = if dv.abs() > du.abs() * (1.0 + TOLERANCE) { dv } else { du };
    let strips = if offset < 0.0 { [second, first] } else { [first, second] };
    Ok(Some(CoupledStrips { strips, shield, opened }))
}

/// `triangles` relabelled so that two of them share a corner only when a walk round it from one to
/// the other crosses no conductor; `None` when they are not one part, joined edge to edge off the
/// conductors. `edges` gives the triangles on each edge. (The two sides of a strip of one edge keep
/// its middle in common, which like any coarse mesh leaves the cutoff above its own.)
pub(crate) fn open_along_conductors(
    triangles: &[Triangle],
    edges: &BTreeMap<[u32; 2], Vec<usize>>,
    on_conductor: impl Fn([u32; 2]) -> bool,
) -> Result<Option<Vec<Triangle>>> {
    let crossed: Vec<([u32; 2], usize, usize)> =
        edges.iter().filter(|(e, _)| !on_conductor(**e)).filter_map(|(e, on)| if let [i, j] = on[..] { Some((*e, i, j)) } else { None }).collect();
    // Each link to itself keeps what no edge joins.
    let parts = part_of((0..triangles.len()).map(|i| (i, i)).chain(crossed.iter().map(|(_, i, j)| (*i, *j))));
    if parts.values().any(|part| *part != 0) {
        return Ok(None);
    }
    // A triangle's corner, by the triangle and the label.
    let own = triangles.iter().enumerate().flat_map(|(i, t)| t.labels.map(|n| ((i, n), (i, n))));
    let corners = part_of(own.chain(crossed.iter().flat_map(|(e, i, j)| e.map(|n| ((*i, n), (*j, n))))));
    let mut labels: BTreeMap<(usize, u32), u32> = BTreeMap::new();
    let mut opened = Vec::with_capacity(triangles.len());
    for (i, t) in triangles.iter().enumerate() {
        let mut new = [0; 3];
        for (new, n) in new.iter_mut().zip(t.labels) {
            let next = u32::try_from(labels.len()).map_err(|_| Error::Limit("a port's faces have too many corners".into()))?;
            *new = *labels.entry(corners.get(&(i, n)).copied().unwrap_or((i, n))).or_insert(next);
        }
        opened.push(Triangle { labels: new, corners: t.corners });
    }
    Ok(Some(opened))
}

/// The TEM modes of a section of N conductors in a shield.
#[derive(Debug)]
pub(crate) struct TemModes<const N: usize> {
    /// Each mode's e at each triangle's corners, linear between them, ∫ eᵢ · eⱼ dS = δᵢⱼ.
    pub(crate) fields: [Vec<[Vec3; 3]>; N],
    /// W_ij = ∫ ∇φᵢ · ∇φⱼ dS, φᵢ being 1 on conductor i and 0 on the others: η / W is a ring's Z₀.
    #[cfg_attr(not(test), expect(dead_code, reason = "the impedances they give are in no result yet (#2353)"))]
    pub(crate) energies: [[f64; N]; N],
    /// The next mode's k_c², 1/m².
    pub(crate) next_cutoff2: f64,
}

/// The TEM mode of `ring`, tiled by `triangles`, on Lagrange triangles of `degree` 1 or 2.
pub(crate) fn solve(triangles: &[Triangle], ring: &Ring, degree: u8, limits: &Limits) -> Result<TemModes<1>> {
    let system = SectionSystem::new(triangles, degree)?;
    let phi = system.potentials([&ring.inner], &ring.outer, limits)?;
    let energies = system.energies(&phi);
    let [[energy]] = energies;
    let fields = [system.field(triangles, degree, &phi, [1.0], energy)?];
    let next_cutoff2 = if degree == 2 { system.next_cutoff2(limits)? } else { SectionSystem::new(triangles, 2)?.next_cutoff2(limits)? };
    Ok(TemModes { fields, energies, next_cutoff2 })
}

/// The two TEM modes of `coupled`, on the faces `triangles`, on Lagrange triangles of `degree` 1 or
/// 2. First the strips at equal voltages, its field pointing away from them, then the mode from the
/// first strip to the second: the even and the odd mode of identical strips.
pub(crate) fn solve_coupled(triangles: &[Triangle], coupled: &CoupledStrips, degree: u8, limits: &Limits) -> Result<TemModes<2>> {
    let system = SectionSystem::new(triangles, degree)?;
    let [first, second] = &coupled.strips;
    let phi = system.potentials([first, second], &coupled.shield, limits)?;
    let energies = system.energies(&phi);
    let [[w11, w12], [_, w22]] = energies;
    let mode = |[a, b]: [f64; 2]| system.field(triangles, degree, &phi, [a, b], a * a * w11 + 2.0 * a * b * w12 + b * b * w22);
    let fields = [mode([1.0, 1.0])?, mode([w12 + w22, -(w11 + w12)])?];
    let next_cutoff2 = SectionSystem::new(&coupled.opened, 2)?.next_cutoff2(limits)?;
    Ok(TemModes { fields, energies, next_cutoff2 })
}

/// The Lagrange functions of `degree` at area coordinates `l`, each with its gradient, `g` those
/// of the area coordinates: the corners', then at degree 2 those of the edges ab, bc and ac.
pub(crate) fn lagrange_functions(degree: u8, l: [f64; 3], g: &[Vec3; 3]) -> Vec<(f64, Vec3)> {
    let corners = l.into_iter().zip(*g);
    if degree < 2 {
        return corners.collect();
    }
    let middle = |i: usize, j: usize| (4.0 * l[i] * l[j], add(scale(g[j], 4.0 * l[i]), scale(g[i], 4.0 * l[j])));
    corners.map(|(l, g)| (l * (2.0 * l - 1.0), scale(g, 4.0 * l - 1.0))).chain([middle(0, 1), middle(1, 2), middle(0, 2)]).collect()
}

/// The stiffness ∫ s ∇u · ∇v dS and mass ∫ m u v dS of Lagrange triangles, without conditions; the
/// weights s and m, constant on a triangle, are 1 in a uniform medium.
pub(crate) struct SectionSystem {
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
        SectionSystem::weighted(triangles, &vec![[1.0; 2]; triangles.len()], degree)
    }

    /// The matrices with each triangle's weights \[s, m\].
    pub(crate) fn weighted(triangles: &[Triangle], weights: &[[f64; 2]], degree: u8) -> Result<SectionSystem> {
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
        for ((t, dofs), [s, m]) in triangles.iter().zip(&triangle_functions).zip(weights) {
            let (area, g) = t.gradients()?;
            let width = dofs.len();
            let (mut ke, mut me) = (vec![0.0; width * width], vec![0.0; width * width]);
            for q in &rule {
                let f = lagrange_functions(degree, [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]], &g);
                // The rule's weights sum to the reference triangle's area, 1/2.
                let w = 2.0 * q.weight * area;
                let pairs = f.iter().flat_map(|a| f.iter().map(move |b| (a, b)));
                for ((ke, me), ((va, ga), (vb, gb))) in ke.iter_mut().zip(&mut me).zip(pairs) {
                    *ke += w * s * dot(*ga, *gb);
                    *me += w * m * va * vb;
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

    /// For each of the conductors `live`, the φ that is 1 on it, 0 on the others and on `ground`,
    /// and harmonic between them.
    fn potentials<const N: usize>(
        &self,
        live: [&BTreeSet<FunctionSite>; N],
        ground: &BTreeSet<FunctionSite>,
        limits: &Limits,
    ) -> Result<[Vec<f64>; N]> {
        let mut held = vec![false; self.function_index.len()];
        for i in live.iter().copied().chain([ground]).flatten().filter_map(|p| self.function_index.get(p)) {
            if let Some(h) = held.get_mut(*i) {
                *h = true;
            }
        }
        let mut potentials = live.map(|conductor| {
            let mut phi = vec![0.0; held.len()];
            for i in conductor.iter().filter_map(|p| self.function_index.get(p)) {
                if let Some(x) = phi.get_mut(*i) {
                    *x = 1.0;
                }
            }
            phi
        });
        let free: Vec<usize> = self.order.iter().copied().filter(|i| !held.get(*i).copied().unwrap_or(true)).collect();
        // One layer of linear triangles has no function between the rims.
        if free.is_empty() {
            return Ok(potentials);
        }
        let factor = factor(&restrict(&self.stiffness, &free), limits)?;
        for phi in &mut potentials {
            let mut load = vec![0.0; phi.len()];
            self.stiffness.mul(phi, &mut load);
            let mut x: Vec<f64> = free.iter().map(|i| -load.get(*i).copied().unwrap_or(0.0)).collect();
            factor.solve(&mut x)?;
            for (i, v) in free.iter().zip(x) {
                if let Some(p) = phi.get_mut(*i) {
                    *p = v;
                }
            }
        }
        Ok(potentials)
    }

    /// ∫ ∇φᵢ · ∇φⱼ dS.
    fn energies<const N: usize>(&self, potentials: &[Vec<f64>; N]) -> [[f64; N]; N] {
        potentials.each_ref().map(|a| {
            let mut image = vec![0.0; a.len()];
            self.stiffness.mul(a, &mut image);
            potentials.each_ref().map(|b| b.iter().zip(&image).map(|(x, y)| x * y).sum())
        })
    }

    /// e = −∇φ / √`energy` at each triangle's corners, φ the sum of `potentials` by `parts` and
    /// `energy` its ∫ |∇φ|² dS.
    fn field<const N: usize>(
        &self,
        triangles: &[Triangle],
        degree: u8,
        potentials: &[Vec<f64>; N],
        parts: [f64; N],
        energy: f64,
    ) -> Result<Vec<[Vec3; 3]>> {
        if !(energy.is_finite() && energy > 0.0) {
            return Err(Error::Internal(format!("the port's static field has the energy {energy}")));
        }
        let amplitude = -1.0 / energy.sqrt();
        let phi = |i: usize| -> f64 { potentials.iter().zip(parts).map(|(p, part)| part * p.get(i).copied().unwrap_or(0.0)).sum() };
        let mut field = Vec::with_capacity(triangles.len());
        for (t, functions) in triangles.iter().zip(&self.triangle_functions) {
            let (_, g) = t.gradients()?;
            field.push([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|l| {
                lagrange_functions(degree, l, &g)
                    .iter()
                    .zip(functions)
                    .fold([0.0; 3], |e, ((_, gradient), i)| add(e, scale(*gradient, amplitude * phi(*i))))
            }));
        }
        Ok(field)
    }

    /// ∫ s |∇φ|² dS of the φ that is 1 on `live`, 0 on `ground` and has the least of it.
    #[cfg(test)]
    pub(crate) fn energy(&self, live: &BTreeSet<FunctionSite>, ground: &BTreeSet<FunctionSite>, limits: &Limits) -> Result<f64> {
        let [[energy]] = self.energies(&self.potentials([live], ground, limits)?);
        Ok(energy)
    }

    /// The lowest non-zero eigenvalue of K x = k_c² M x.
    fn next_cutoff2(&self, limits: &Limits) -> Result<f64> {
        let values = self.lowest(&BTreeSet::new(), 2, 1.0, limits)?;
        values.get(1).copied().ok_or_else(|| Error::NotConverged("the port's next mode was not found".into()))
    }

    /// The `count` lowest eigenvalues (fewer when there are no more) of K x = k_c² M x with x = 0 on
    /// `held`. `slowest` is the least s / m of the weights, which scales every eigenvalue from below.
    pub(crate) fn lowest(&self, held: &BTreeSet<FunctionSite>, count: usize, slowest: f64, limits: &Limits) -> Result<Vec<f64>> {
        // A shift below the spectrum, whose lowest value with nothing held is the constant's zero, of
        // the size of the eigenvalues looked for: the lowest of a box of the faces' diagonal.
        let shift = -std::f64::consts::PI * std::f64::consts::PI / self.diagonal_squared * slowest;
        if !shift.is_finite() {
            return Err(Error::Invalid("the port's faces are too small for its cutoff frequency to be a finite number".into()));
        }
        let held: BTreeSet<usize> = held.iter().filter_map(|p| self.function_index.get(p).copied()).collect();
        let free: Vec<usize> = self.order.iter().copied().filter(|i| !held.contains(i)).collect();
        if free.is_empty() {
            return Ok(Vec::new());
        }
        let (stiffness, mass) = (restrict(&self.stiffness, &free), restrict(&self.mass, &free));
        let factor = factor(&stiffness.add_scaled(-shift, &mass)?, limits)?;
        let n = mass.n;
        let wanted = Wanted { count, min: f64::NEG_INFINITY, max: f64::INFINITY };
        // A block of three: the constant and the pair of a section with a symmetry of rotation.
        let pairs = lanczos(&NeumannOperator { mass, factor }, shift, wanted, 3, lanczos_basis(limits, n), TOLERANCE)?;
        Ok(pairs.values)
    }
}

/// A zero matrix of one unknown a node on `graph`'s pattern.
pub(crate) fn zero_matrix(graph: &NodeGraph) -> Csr {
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

    fn mode(radial: u32, around: u32, a: f64, b: f64, degree: u8) -> TemModes<1> {
        let t = section(radial, around, a, b);
        let ring = find_ring("p", &t, 2, on_rims(radial)).unwrap().unwrap();
        solve(&t, &ring, degree, &Limits::default()).unwrap()
    }

    /// Z₀ / η.
    fn impedance(m: &TemModes<1>) -> f64 {
        1.0 / m.energies[0][0]
    }

    /// The root of `f` between `lo` and `hi`, where its signs differ.
    fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
        assert!(f(lo) * f(hi) < 0.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if f(lo) * f(mid) <= 0.0 { hi = mid } else { lo = mid }
        }
        0.5 * (lo + hi)
    }

    /// TE₁₁'s k_c of a coaxial line: the lowest root of J₁'(k a) Y₁'(k b) − J₁'(k b) Y₁'(k a)
    /// (Pozar §3.5), bisected about its estimate 2 / (a + b).
    fn te11(a: f64, b: f64) -> f64 {
        let dj = |x: f64| libm::j0(x) - libm::j1(x) / x;
        let dy = |x: f64| libm::y0(x) - libm::y1(x) / x;
        let f = |k: f64| dj(k * a) * dy(k * b) - dj(k * b) * dy(k * a);
        bisect(f, 1.6 / (a + b), 2.4 / (a + b))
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
                ((impedance(&m) / z - 1.0).abs(), (m.next_cutoff2.sqrt() / k - 1.0).abs())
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
                (impedance(&solve(&t, &ring, degree, &Limits::default()).unwrap()) / exact - 1.0).abs()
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
            for (t, e) in t.iter().zip(&m.fields[0]) {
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
            assert!((impedance(&small) / impedance(&m) - 1.0).abs() <= TOLERANCE);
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

    /// Two strips of `widths` in a shield of height 1, `gap` apart and `side` from its side walls,
    /// midway up, `thickness` high (0 for none), in the plane z = 0: 2 `n` cells to each interval
    /// between their edges, graded towards those edges as the cube of the distance.
    struct Strips {
        widths: [f64; 2],
        gap: f64,
        side: f64,
        thickness: f64,
    }

    impl Strips {
        /// Cohn's strips of issue #2353: w/b = 0.5, s/b = 0.2.
        const COHN: Strips = Strips { widths: [0.5, 0.5], gap: 0.2, side: 2.0, thickness: 0.0 };

        fn section(&self, n: u32) -> (Vec<Triangle>, BTreeSet<[u32; 2]>) {
            let [w1, w2] = self.widths;
            let mut xs = vec![0.0];
            for step in [self.side, w1, self.gap, w2, self.side] {
                xs.push(xs.last().unwrap() + step);
            }
            let (low, high) = (0.5 - self.thickness / 2.0, 0.5 + self.thickness / 2.0);
            let ys = if self.thickness > 0.0 { vec![0.0, low, high, 1.0] } else { vec![0.0, 0.5, 1.0] };
            let graded = |ends: &[f64]| -> Vec<f64> {
                let mut out = vec![ends[0]];
                for p in ends.windows(2) {
                    out.extend((1..=2 * n).map(|i| {
                        let t = f64::from(i) / f64::from(n) - 1.0;
                        0.5 * (p[0] + p[1]) + 0.5 * (p[1] - p[0]) * t.signum() * (1.0 - (1.0 - t.abs()).powi(3))
                    }));
                }
                out
            };
            let (x, y) = (graded(&xs), graded(&ys));
            let c = 2 * n as usize;
            let (nx, ny) = (x.len() - 1, y.len() - 1);
            let label = |i: usize, j: usize| u32::try_from(1 + i + (nx + 1) * j).unwrap();
            let in_strip = |i: usize| (c..2 * c).contains(&i) || (3 * c..4 * c).contains(&i);
            let hole = |i: usize, j: usize| self.thickness > 0.0 && in_strip(i) && (c..2 * c).contains(&j);
            let (mut triangles, mut counts) = (Vec::new(), BTreeMap::<[u32; 2], u32>::new());
            for (i, j) in (0..nx).flat_map(|i| (0..ny).map(move |j| (i, j))).filter(|(i, j)| !hole(*i, *j)) {
                let at = |i: usize, j: usize| (label(i, j), [x[i], y[j], 0.0]);
                let (p, q, r, s) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
                for t in [[p, q, r], [p, r, s]] {
                    let t = Triangle { labels: t.map(|x| x.0), corners: t.map(|x| x.1) };
                    t.edges().into_iter().for_each(|e| *counts.entry(e).or_default() += 1);
                    triangles.push(t);
                }
            }
            let mut conductors: BTreeSet<[u32; 2]> = counts.into_iter().filter(|(_, n)| *n == 1).map(|(e, _)| e).collect();
            if self.thickness == 0.0 {
                conductors.extend((0..nx).filter(|i| in_strip(*i)).map(|i| [label(i, c), label(i + 1, c)]));
            }
            (triangles, conductors)
        }

        fn modes(&self, n: u32, degree: u8) -> (Vec<Triangle>, TemModes<2>) {
            let (t, on) = self.section(n);
            let strips = find_coupled("p", &t, 2, |e| on.contains(&e)).unwrap().unwrap();
            let modes = solve_coupled(&t, &strips, degree, &Limits::default()).unwrap();
            (t, modes)
        }

        /// The modes' energies alone, without the next mode's cutoff.
        fn energies(&self, n: u32, degree: u8) -> [[f64; 2]; 2] {
            let (t, on) = self.section(n);
            let CoupledStrips { strips: [first, second], shield, .. } = find_coupled("p", &t, 2, |e| on.contains(&e)).unwrap().unwrap();
            let system = SectionSystem::new(&t, degree).unwrap();
            system.energies(&system.potentials([&first, &second], &shield, &Limits::default()).unwrap())
        }
    }

    /// Z₀ₑ / η and Z₀ₒ / η of identical strips.
    fn even_odd([[w11, w12], [_, w22]]: [[f64; 2]; 2]) -> [f64; 2] {
        assert!((w11 / w22 - 1.0).abs() < 1e-2, "{w11} {w22}");
        let own = 0.5 * (w11 + w22);
        [1.0 / (own + w12), 1.0 / (own - w12)]
    }

    /// Z₀ₑ / η and Z₀ₒ / η of thin strips of width `w`, `s` apart, midway between planes 1 apart:
    /// K(k') / 4 K(k), k = tanh(πw/2) tanh(π(w+s)/2) for the even mode and tanh(πw/2) coth(π(w+s)/2)
    /// for the odd one (Cohn 1955), with K(k) = π / 2 agm(1, k').
    fn cohn(w: f64, s: f64) -> [f64; 2] {
        let agm = |mut b: f64| {
            let mut a = 1.0;
            for _ in 0..40 {
                (a, b) = (0.5 * (a + b), (a * b).sqrt());
            }
            a
        };
        let (t, far) = (libm::tanh(PI * w / 2.0), libm::tanh(PI * (w + s) / 2.0));
        [t * far, t / far].map(|k| agm((1.0 - k * k).sqrt()) / agm(k) / 4.0)
    }

    /// Cohn's impedances, from below: on a given section the discrete energies are above the exact
    /// ones, and so are those of a shield with side walls.
    #[test]
    fn coupled_strips_have_cohns_impedances() {
        let exact = cohn(0.5, 0.2);
        // The values of issue #2353, Ω.
        assert!((exact[0] * 376.73 - 117.09).abs() < 0.01 && (exact[1] * 376.73 - 80.10).abs() < 0.01, "{exact:?}");
        for (degree, finest) in [(1, 2e-2), (2, 1e-3)] {
            let errors = |n: u32| {
                let z = even_odd(Strips::COHN.energies(n, degree));
                [0, 1].map(|i| 1.0 - z[i] / exact[i])
            };
            let (e2, e4, e8) = (errors(2), errors(4), errors(8));
            for i in [0, 1] {
                assert!(e8[i] > 0.0 && e8[i] < finest, "degree {degree}, mode {i}: {e8:?}");
                assert!(e4[i] < e2[i] / 3.0 && e8[i] < e4[i] / 3.0, "degree {degree}, mode {i}: {e2:?} {e4:?} {e8:?}");
            }
        }
    }

    /// Strips far apart are single lines: both impedances are the lone strip's.
    #[test]
    fn strips_far_apart_do_not_couple() {
        let [even, odd] = even_odd(Strips { gap: 4.0, ..Strips::COHN }.energies(3, 2));
        assert!((even / odd - 1.0).abs() < 1e-4, "{even} {odd}");
    }

    /// The modes are orthonormal, on unequal strips too, and the odd one points from the strip
    /// that is lower along x to the other.
    #[test]
    fn the_coupled_modes_are_orthonormal() {
        for (strips, degree) in [(Strips::COHN, 1), (Strips { widths: [0.3, 0.8], ..Strips::COHN }, 2)] {
            let (t, m) = strips.modes(2, degree);
            let mut gram = [[0.0; 2]; 2];
            let mut across = 0.0;
            for (k, t) in t.iter().enumerate() {
                let area = t.gradients().unwrap().0;
                let x = t.corners.iter().map(|p| p[0]).sum::<f64>() / 3.0;
                let in_gap = x > strips.side + strips.widths[0] && x < strips.side + strips.widths[0] + strips.gap;
                for q in Rule::TriConical(3).points() {
                    let l = [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]];
                    let e = [0, 1].map(|i| (0..3).fold([0.0; 3], |s, c| add(s, scale(m.fields[i][k][c], l[c]))));
                    let w = 2.0 * q.weight * area;
                    for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                        gram[i][j] += w * dot(e[i], e[j]);
                    }
                    across += if in_gap { w * e[1][0] } else { 0.0 };
                }
            }
            for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                assert!((gram[i][j] - if i == j { 1.0 } else { 0.0 }).abs() <= TOLERANCE, "{gram:?}");
            }
            assert!(across > 0.0);
        }
    }

    /// The next mode of strips without thickness is the limit of thin ones', whose faces have
    /// holes and need no cutting open.
    #[test]
    fn thin_strips_have_the_next_cutoff_of_holes() {
        // Gaps so narrow that the lowest mode is odd about the strips, each half of the shield at
        // its own H_z, below the shield's own even one, π over its width.
        let strips = |thickness: f64| Strips { gap: 0.02, side: 0.02, thickness, ..Strips::COHN };
        let cutoff = |thickness: f64| strips(thickness).modes(4, 2).1.next_cutoff2.sqrt();
        let (thin, t1, t2) = (cutoff(0.0), cutoff(2e-3), cutoff(1e-3));
        assert!((t2 / thin - 1.0).abs() < 2e-2 && (t2 - thin).abs() < 0.7 * (t1 - thin).abs(), "{thin} {t1} {t2}");
        // Faces not cut open miss that mode.
        let uncut = SectionSystem::new(&strips(0.0).section(4).0, 2).unwrap().next_cutoff2(&Limits::default()).unwrap().sqrt();
        assert!(thin < 0.9 * uncut, "{thin} {uncut}");
    }

    /// A ring cut open along a radius: H_z goes as cos(θ/2) J½ and Y½ of k r, elementary functions,
    /// and the lowest k makes the radial slope 0 on both rims.
    #[test]
    fn faces_cut_open_have_the_modes_of_a_slit() {
        let (a, b) = (1.0, 2.0);
        // (x^-1/2 sin x)' and (x^-1/2 cos x)', times x^3/2.
        let (ds, dc) = (|x: f64| x * libm::cos(x) - libm::sin(x) / 2.0, |x: f64| -x * libm::sin(x) - libm::cos(x) / 2.0);
        let f = |k: f64| ds(k * a) * dc(k * b) - ds(k * b) * dc(k * a);
        let exact = bisect(f, 0.7 / (a + b), 1.3 / (a + b));
        let error = |n: u32| {
            let t = section(2 * n, 12 * n, a, b);
            // The nodes of j = 0, one radius.
            let slit = |e: [u32; 2]| e.iter().all(|i| *i <= 2 * n + 1);
            let opened = open_along_conductors(&t, &edge_triangles(&t), slit).unwrap().unwrap();
            SectionSystem::new(&opened, 2).unwrap().next_cutoff2(&Limits::default()).unwrap().sqrt() / exact - 1.0
        };
        // The straight edges on the circles again: fourfold when the cells halve, to a tenth.
        let (e1, e2, e4) = (error(1).abs(), error(2).abs(), error(4).abs());
        assert!(e2 < e1 / 3.6 && e4 < e2 / 3.6 && e4 < 2e-3, "{e1:e} {e2:e} {e4:e}");
    }

    #[test]
    fn only_two_strips_in_a_closed_shield_are_coupled() {
        let (t, on) = Strips::COHN.section(1);
        let find = |on: &BTreeSet<[u32; 2]>| find_coupled("p", &t, 2, |e| on.contains(&e));
        let refused = |on: &BTreeSet<[u32; 2]>| find(on).unwrap_err().to_string();
        // 11 nodes a row; the strips are on the row of j = 2, from i = 2 to 4 and from 6 to 8.
        let edge = |i: u32| [1 + i + 22, 2 + i + 22];
        assert!(on.contains(&edge(2)) && on.contains(&edge(7)) && !on.contains(&edge(5)));
        // One strip, two joined into one, and none.
        let one: BTreeSet<_> = on.iter().copied().filter(|e| *e != edge(6) && *e != edge(7)).collect();
        assert!(find(&one).unwrap().is_none());
        let joined: BTreeSet<_> = on.iter().copied().chain([edge(4), edge(5)]).collect();
        assert!(find(&joined).unwrap().is_none());
        assert!(find(&BTreeSet::new()).unwrap().is_none());
        // A third one, on the line from the row j = 1's node 5.
        let third: BTreeSet<_> = on.iter().copied().chain([[1 + 5 + 11, 2 + 5 + 11]]).collect();
        assert!(refused(&third).contains("3 conductors inside its shield"));
        // An edge of the shield off the conductors.
        let open: BTreeSet<_> = on.iter().copied().filter(|e| *e != [1, 2]).collect();
        assert!(refused(&open).contains("not on a conductor"));
        // A wall between the strips.
        let wall: BTreeSet<_> = on.iter().copied().chain((0..4).map(|j| [1 + 5 + 11 * j, 1 + 5 + 11 * (j + 1)])).collect();
        assert!(refused(&wall).contains("separate parts"));
        // The factor's cap holds here too.
        let strips = find(&on).unwrap().unwrap();
        let limits = Limits { max_factor_entries: 10, ..Limits::default() };
        assert!(matches!(solve_coupled(&t, &strips, 2, &limits), Err(Error::Limit(_))));
    }
}
