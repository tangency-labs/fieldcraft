//! Cross-section properties of a beam profile given by its outline: an outer loop and holes,
//! polygons in the section's plane, in the section's local axes y (the profile's width, local 1)
//! and z (its height, local 2).
//!
//! **Geometric properties** (area, centroid, second moments and the product of inertia, the
//! principal axes) are exact: Green's theorem turns each integral over the region into a sum over
//! the polygon's edges. With c = y_i z_{i+1} − y_{i+1} z_i for the edge from point i to point
//! i + 1, A = ½ Σ c, ∫ y dA = ⅙ Σ (y_i + y_{i+1}) c, ∫ y² dA = 1/12 Σ (y_i² + y_i y_{i+1} +
//! y_{i+1}²) c and ∫ y z dA = 1/24 Σ (y_i z_{i+1} + 2 y_i z_i + 2 y_{i+1} z_{i+1} + y_{i+1} z_i) c,
//! the outer loop counterclockwise and the holes clockwise (C. Steger, *On the calculation of
//! arbitrary moments of polygons*, Technical Report FGBV-96-05, Technische Universität München,
//! 1996; W. D. Pilkey, *Analysis and Design of Elastic Beams: Computational Methods*, Wiley 2002,
//! ch. 2). The second moments are taken about the centroid, with the coordinates shifted to it
//! first, so a section far from the origin keeps its digits. The principal angle θ turns local 1
//! onto principal axis 1, the major axis: tan 2θ = −2 I_yz / (I_y − I_z), with I_y = ∫ z² dA,
//! I_z = ∫ y² dA and I_yz = ∫ y z dA.
//!
//! **Torsion and warping** come from Saint-Venant's warping function ω(y, z), with the axial
//! displacement θ′ ω of a bar twisted at the rate θ′: ∇²ω = 0 in the section and
//! ∂ω/∂n = z n_y − y n_z on its boundary, holes included (L. R. Herrmann, *Elastic torsional
//! analysis of irregular shapes*, J. Eng. Mech. Div. ASCE 91(EM6):11–19, 1965; Pilkey 2002,
//! ch. 6). Its weak form, ∫ ∇v · ∇ω dA = ∫ v (z n_y − y n_z) ds = ∫ (z ∂v/∂y − y ∂v/∂z) dA by
//! the divergence theorem, is solved with six-node triangles on the planar mesher's triangulation
//! of the outline (`fieldcraft_mesh::planar`), each made quadratic with straight sides. The
//! problem has Neumann conditions only, so ω is fixed up to a constant and the stiffness is
//! singular: one node is held at ω = 0, the rest are solved by sparse Cholesky ([`crate::cholesky`]),
//! and ω is then shifted to ∫ ω dA = 0. A region the mesher accepts is connected (holes lie inside
//! the outer loop and do not touch), so the constant is the only freedom.
//!
//! - The torsion constant J = I_p − ∫ (z ∂ω/∂y − y ∂ω/∂z) dA (Pilkey 2002, ch. 6), evaluated as
//!   J = ∫ ((∂ω/∂y − z)² + (∂ω/∂z + y)²) dA, which is the same number at the discrete solution
//!   (expand the squares and use the weak form with v = ω) but a sum of squares: a thin open
//!   section's J, thousands of times below I_p, is not the difference of two nearly equal
//!   numbers. The discrete ω maximises ∫ (2 z ∂ω/∂y − 2 y ∂ω/∂z − |∇ω|²) dA over a smaller space
//!   than the exact one, so the computed J is never below the exact one and falls as the mesh
//!   is refined.
//! - The shear centre (y_s, z_s) by Trefftz's definition: the pole about which the warping
//!   function ω_s = ω − z_s y + y_s z is orthogonal to y and z, ∫ ω_s y dA = ∫ ω_s z dA = 0,
//!   with y and z from the centroid (E. Trefftz, *Über den Schubmittelpunkt in einem durch eine
//!   Einzellast gebogenen Balken*, ZAMM 15:220–225, 1935; Pilkey 2002, ch. 6). With I_ωy = ∫ y ω dA
//!   and I_ωz = ∫ z ω dA, y_s = (I_yz I_ωy − I_z I_ωz) / D and z_s = (I_y I_ωy − I_yz I_ωz) / D,
//!   D = I_y I_z − I_yz².
//! - The warping constant I_w = ∫ ω_s² dA, with ω_s referred to the shear centre and
//!   ∫ ω_s dA = 0 (Pilkey 2002, ch. 6).
//!
//! **Shear.** The stresses of a shear force come from Saint-Venant's flexure problem on the same
//! mesh and the same matrix (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed.,
//! McGraw-Hill 1970, ch. 12; Pilkey 2002, ch. 6). Bending under a unit shear force changes the
//! normal stress along the beam by p y + q z, with (p, q) = (I_y, −I_yz)/D for a force along y
//! and (−I_yz, I_z)/D along z, so ∇·τ = −(p y + q z) with no traction on the boundary, and the
//! cross-section's anticlastic strain makes the curl of τ, whose mean is zero (the force twists
//! nothing on average), depend on Poisson's ratio. Both hold for
//!
//! τ = ∇φ₀ + n (∇φ₁ − h), n = ν / (2 (1 + ν)),
//! h = (p (y² − z²)/2 + q y z, p y z + q (z² − y²)/2),
//! ∫ ∇v · ∇φ₀ dA = ∫ v (p y + q z) dA and ∫ ∇v · ∇φ₁ dA = ∫ ∇v · h dA,
//!
//! where neither φ₀ nor φ₁ depends on the material: n is all that does. The shear areas are those
//! of equal strain energy, A_s,ij⁻¹ = ∫ τ_i · τ_j dA for unit forces along i and j (F. Gruttmann,
//! W. Wagner, *Shear correction factors in Timoshenko's beam theory for arbitrary shaped
//! cross-sections*, Comput. Mech. 27:199–207, 2001), so A / A_s is a quadratic in n, and its three
//! coefficients ([`Shear`]) serve every material.
//!
//! Every element is affine (its mid-side nodes at the middle of its straight sides), so
//! the stiffness, the load and these integrals, polynomials of degree at most 4 on each element,
//! are exact with the collapsed product rule of three points per direction
//! ([`fieldcraft_fem::quadrature::Rule::TriConical`]).
//!
//! **Convergence.** The section is solved on the mesh of about twice the asked element size and
//! again on that mesh refined once uniformly (every triangle split into four through its edge
//! midpoints); the finer solution is reported, with the change from the coarser one as an
//! estimate of what refinement still moves.
//!
//! Every sum runs in a fixed order (elements in mesh order, the factorization deterministic on
//! any number of threads), so the same outline gives the same numbers bit for bit.

use std::collections::BTreeMap;

use fieldcraft_fem::quadrature::Rule;
use fieldcraft_mesh::planar::{Curve, mesh_region};
use fieldcraft_mesh::quad::{QuadOptions, oriented_loops};
use fieldcraft_mesh::size::{UniformSize, edge_divisions};
use fieldcraft_model::ElementKind;

use crate::cholesky::{Factor, FactorError, UpperColumns};
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, NodeGraph, add_entry};

/// The most points an outline (all its loops together) may have.
pub const MAX_POINTS: usize = 100_000;
/// The most holes an outline may have: the planar mesher's loops, less the outer one.
pub const MAX_HOLES: usize = fieldcraft_mesh::quad::MAX_LOOPS - 1;

/// Why a section's properties could not be computed.
#[derive(Debug, Clone, thiserror::Error)]
pub enum Error {
    /// The outline was refused, or could not be meshed: its lengths are in the outline's units.
    #[error(transparent)]
    Mesh(#[from] fieldcraft_mesh::Error),
    #[error(transparent)]
    Solve(#[from] crate::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

/// How to solve a section.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// The element size of the reported (finer) mesh; the coarser one has twice the size.
    pub size: f64,
    /// The most elements of the finer mesh (the coarser one has a quarter of them).
    pub max_elements: usize,
    /// The most entries of one Cholesky factor.
    pub max_factor_entries: usize,
}

/// The exact geometric properties of a polygonal region.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geometric {
    pub area: f64,
    /// (y, z) of the centroid.
    pub centroid: [f64; 2],
    /// ∫ z² dA about the centroid.
    pub iy: f64,
    /// ∫ y² dA about the centroid.
    pub iz: f64,
    /// ∫ y z dA about the centroid.
    pub iyz: f64,
}

impl Geometric {
    /// The angle θ (radians, in (−π/2, π/2]) from local 1 to principal axis 1, and the principal
    /// second moments I_11 ≥ I_22: I_11 = ∫ z′² dA about axis 1, the major axis.
    pub fn principal(&self) -> (f64, f64, f64) {
        let radius = 0.5 * libm::hypot(self.iy - self.iz, 2.0 * self.iyz);
        let i11 = 0.5 * (self.iy + self.iz) + radius;
        // I_22 = det / I_11, not mean − radius: the difference loses I_22 to rounding once it is
        // below I_11 times machine epsilon (a thin strip), the product rule keeps it. The moments
        // are scaled by the largest first, so the products neither underflow nor overflow.
        let scale = self.iy.abs().max(self.iz.abs()).max(self.iyz.abs());
        let i22 = if i11 > 0.0 && scale > 0.0 && scale.is_finite() {
            let (y, z, yz) = (self.iy / scale, self.iz / scale, self.iyz / scale);
            (y * z - yz * yz).max(0.0) / (i11 / scale) * scale
        } else {
            0.0
        };
        (0.5 * libm::atan2(-2.0 * self.iyz, self.iy - self.iz), i11, i22)
    }
}

/// The shear flexibility of a section for any Poisson's ratio ν: A / A_s = c₀ + c₁ n + c₂ n² with
/// n = ν / (2 (1 + ν)), A the area and A_s the shear area of equal strain energy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shear {
    /// For a shear force along y.
    pub y: [f64; 3],
    /// For a shear force along z.
    pub z: [f64; 3],
    /// The coupling of the two, zero when y and z are axes of symmetry.
    pub yz: [f64; 3],
}

impl Shear {
    /// A / A_s for shear along y and along z, and their coupling.
    pub fn ratios(&self, poisson: f64) -> [f64; 3] {
        let n = 0.5 * poisson / (1.0 + poisson);
        [self.y, self.z, self.yz].map(|c| c[0] + n * (c[1] + n * c[2]))
    }

    /// The shear areas along y and along z of a section of this `area`.
    pub fn areas(&self, area: f64, poisson: f64) -> [f64; 2] {
        let [y, z, _] = self.ratios(poisson);
        [area / y, area / z]
    }
}

/// What the warping function and the two flexure problems give, on one mesh.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Warping {
    /// Saint-Venant torsion constant J.
    pub torsion: f64,
    /// (y, z) of the shear centre.
    pub shear_centre: [f64; 2],
    /// Warping constant I_w about the shear centre.
    pub warping: f64,
    pub shear: Shear,
    pub elements: usize,
    pub nodes: usize,
}

/// A section's properties: exact geometric ones and the warping function's on the finer mesh.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionProperties {
    pub geometric: Geometric,
    pub fine: Warping,
    /// The same on the mesh of twice the size, which the finer one refines.
    pub coarse: Warping,
}

impl SectionProperties {
    /// How much J moved from the coarser mesh to the finer one, relative to the finer J.
    pub fn torsion_change(&self) -> f64 {
        (self.coarse.torsion - self.fine.torsion).abs() / self.fine.torsion
    }

    /// How much I_w moved from the coarser mesh to the finer one (absolute: an angle's or a
    /// tee's I_w is all but zero).
    pub fn warping_change(&self) -> f64 {
        (self.coarse.warping - self.fine.warping).abs()
    }

    /// The largest relative move of a shear area from the coarser mesh to the finer one, at this
    /// Poisson's ratio.
    pub fn shear_change(&self, poisson: f64) -> f64 {
        let (fine, coarse) = (self.fine.shear.ratios(poisson), self.coarse.shear.ratios(poisson));
        let change = |k: usize| (coarse[k] - fine[k]).abs() / coarse[k];
        change(0).max(change(1))
    }

    /// How far the shear centre moved from the coarser mesh to the finer one.
    pub fn shear_centre_change(&self) -> f64 {
        libm::hypot(self.coarse.shear_centre[0] - self.fine.shear_centre[0], self.coarse.shear_centre[1] - self.fine.shear_centre[1])
    }
}

/// The exact area, centroid and second moments of polygon loops: the outer loop first and
/// counterclockwise, the holes clockwise (as [`oriented_loops`] gives them).
pub fn polygon_properties(loops: &[Vec<[f64; 2]>]) -> Result<Geometric> {
    // A reference point inside the outline's bounding box, so the first moments keep their digits.
    let (lo, hi) = loops
        .iter()
        .flatten()
        .fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |(lo, hi), p| ([lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])]));
    let reference = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let (mut area, mut qy, mut qz) = (0.0, 0.0, 0.0);
    for_each_edge(loops, reference, [0.0; 2], |a, b, c| {
        area += c;
        qy += (a[0] + b[0]) * c;
        qz += (a[1] + b[1]) * c;
    });
    let area = area / 2.0;
    if !(area > 0.0 && area.is_finite()) {
        return Err(crate::Error::Invalid("the outline encloses no area".into()).into());
    }
    // The centroid relative to the reference: the second moments are taken about it before the
    // reference is added back, which would round it away from a far-off section.
    let shift = [qy / (6.0 * area), qz / (6.0 * area)];
    let (mut iyy, mut izz, mut iyz) = (0.0, 0.0, 0.0);
    for_each_edge(loops, reference, shift, |a, b, c| {
        izz += (a[0] * a[0] + a[0] * b[0] + b[0] * b[0]) * c;
        iyy += (a[1] * a[1] + a[1] * b[1] + b[1] * b[1]) * c;
        iyz += (a[0] * b[1] + 2.0 * a[0] * a[1] + 2.0 * b[0] * b[1] + b[0] * a[1]) * c;
    });
    let centroid = [reference[0] + shift[0], reference[1] + shift[1]];
    Ok(Geometric { area, centroid, iy: iyy / 12.0, iz: izz / 12.0, iyz: iyz / 24.0 })
}

/// `f(a, b, c)` for every edge a → b of the loops, the points relative to `origin + shift`
/// (subtracted in that order, so a small `shift` keeps its digits), with c = a_y b_z − b_y a_z.
fn for_each_edge(loops: &[Vec<[f64; 2]>], origin: [f64; 2], shift: [f64; 2], mut f: impl FnMut([f64; 2], [f64; 2], f64)) {
    let at = |p: &[f64; 2]| [(p[0] - origin[0]) - shift[0], (p[1] - origin[1]) - shift[1]];
    for l in loops {
        for (i, p) in l.iter().enumerate() {
            let q = l.get((i + 1) % l.len()).unwrap_or(p);
            let (a, b) = (at(p), at(q));
            f(a, b, a[0] * b[1] - b[0] * a[1]);
        }
    }
}

/// The properties of the section bounded by `loops` (the outer loop first, then the holes, each
/// listing its points once in either orientation).
pub fn compute(loops: &[Vec<[f64; 2]>], opts: &Options) -> Result<SectionProperties> {
    let points: usize = loops.iter().map(Vec::len).sum();
    if points > MAX_POINTS {
        return Err(crate::Error::Limit(format!("the outline has {points} points; the limit is {MAX_POINTS}")).into());
    }
    if !(opts.size > 0.0 && opts.size.is_finite()) {
        return Err(crate::Error::Invalid(format!("the element size must be a positive number, got {}", opts.size)).into());
    }
    let loops = oriented_loops(loops)?;
    let geometric = polygon_properties(&loops)?;
    // The coarser mesh, at twice the size, in centroidal coordinates.
    let coarse_cap = opts.max_elements / 4;
    if coarse_cap == 0 {
        return Err(
            crate::Error::Limit(format!("a cap of {} elements leaves none for the coarser mesh (a quarter of them)", opts.max_elements)).into()
        );
    }
    let c = geometric.centroid;
    let shifted: Vec<Vec<Curve>> =
        loops.iter().map(|l| l.iter().map(|p| Curve { id: None, points: vec![[p[0] - c[0], p[1] - c[1]]] }).collect()).collect();
    // Every boundary segment is an edge of one triangle, so a coarser mesh within its cap has at
    // most 3 × the cap of them: refused here, before the mesher builds the boundary points.
    let field = UniformSize(2.0 * opts.size);
    let mut segments = 0usize;
    for l in &shifted {
        for (i, a) in l.iter().enumerate() {
            let b = l.get((i + 1) % l.len()).unwrap_or(a);
            let edge: Vec<[f64; 3]> = a.points.iter().chain(&b.points).map(|p| [p[0], p[1], 0.0]).collect();
            segments = segments.saturating_add(edge_divisions(&field, &edge)?);
            if segments > coarse_cap.saturating_mul(3) {
                return Err(crate::Error::Limit(format!(
                    "the section's boundary needs at least {segments} segments at twice the element size, more than the coarser mesh's {coarse_cap} elements (a quarter of {}) can have; give a larger size or a larger cap",
                    opts.max_elements
                ))
                .into());
            }
        }
    }
    let mesh = mesh_region(&shifted, ElementKind::Tri3, 2.0 * opts.size, &QuadOptions { max_elements: coarse_cap, ..QuadOptions::default() })
        .map_err(|e| match e {
            fieldcraft_mesh::Error::Limit(m) => {
                Error::Solve(crate::Error::Limit(format!("the coarser mesh (twice the size, a quarter of the {} elements): {m}", opts.max_elements)))
            }
            e => Error::Mesh(e),
        })?;
    let triangles: Vec<[u32; 3]> = mesh
        .elements
        .iter()
        .map(|e| match e.as_slice() {
            [a, b, c] => Ok([*a, *b, *c]),
            _ => Err(crate::Error::Internal("the planar mesher gave a triangle without three corners".into())),
        })
        .collect::<std::result::Result<_, _>>()?;
    let (fine_nodes, fine_triangles) = refine(&mesh.nodes, &triangles)?;
    let coarse = warping(&geometric, mesh.nodes, &triangles, opts.max_factor_entries)?;
    let fine = warping(&geometric, fine_nodes, &fine_triangles, opts.max_factor_entries)?;
    Ok(SectionProperties { geometric, fine, coarse })
}

/// Each triangle split into four through its edge midpoints, the corners counterclockwise.
fn refine(nodes: &[[f64; 2]], triangles: &[[u32; 3]]) -> Result<(Vec<[f64; 2]>, Vec<[u32; 3]>)> {
    let mut nodes = nodes.to_vec();
    let six = quadratic(&mut nodes, triangles)?;
    let fine = six.iter().flat_map(|&[a, b, c, ab, bc, ca]| [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]).collect();
    Ok((nodes, fine))
}

/// Six-node triangles on `triangles`: the corners, then the midpoints of sides 1–2, 2–3 and 3–1,
/// one node per side shared by its two triangles, appended to `nodes`.
fn quadratic(nodes: &mut Vec<[f64; 2]>, triangles: &[[u32; 3]]) -> Result<Vec<[u32; 6]>> {
    let mut mid: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    let mut out = Vec::with_capacity(triangles.len());
    for t in triangles {
        let mut m = [0u32; 3];
        for (k, slot) in m.iter_mut().enumerate() {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let key = (a.min(b), a.max(b));
            *slot = match mid.get(&key) {
                Some(id) => *id,
                None => {
                    let (pa, pb) = (point(nodes, a)?, point(nodes, b)?);
                    let id = u32::try_from(nodes.len()).map_err(|_| crate::Error::Limit("too many nodes".into()))?;
                    nodes.push([0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])]);
                    mid.insert(key, id);
                    id
                }
            };
        }
        out.push([t[0], t[1], t[2], m[0], m[1], m[2]]);
    }
    Ok(out)
}

fn point(nodes: &[[f64; 2]], v: u32) -> Result<[f64; 2]> {
    nodes.get(v as usize).copied().ok_or_else(|| crate::Error::Internal(format!("node {v} out of range")).into())
}

/// One quadrature point of an affine six-node triangle: its weight times the area Jacobian, its
/// position, and the shape functions and their gradients there.
struct At {
    weight: f64,
    yz: [f64; 2],
    n: [f64; 6],
    grad: [[f64; 2]; 6],
}

/// The quadrature points of the six-node triangle on corners `p` (counterclockwise).
fn points_of(p: [[f64; 2]; 3], rule: &[fieldcraft_fem::quadrature::Point]) -> Result<Vec<At>> {
    let det = (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]);
    if !(det > 0.0 && det.is_finite()) {
        return Err(crate::Error::Internal(format!("a section triangle is inverted or degenerate (2A = {det})")).into());
    }
    // ∇L₁, ∇L₂, ∇L₃ of the area coordinates.
    let g = [
        [(p[1][1] - p[2][1]) / det, (p[2][0] - p[1][0]) / det],
        [(p[2][1] - p[0][1]) / det, (p[0][0] - p[2][0]) / det],
        [(p[0][1] - p[1][1]) / det, (p[1][0] - p[0][0]) / det],
    ];
    let add = |a: [f64; 2], s: f64, b: [f64; 2], t: f64| [s * a[0] + t * b[0], s * a[1] + t * b[1]];
    Ok(rule
        .iter()
        .map(|q| {
            let l = [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]];
            let yz = [0, 1].map(|d| l[0] * p[0][d] + l[1] * p[1][d] + l[2] * p[2][d]);
            let n = [
                l[0] * (2.0 * l[0] - 1.0),
                l[1] * (2.0 * l[1] - 1.0),
                l[2] * (2.0 * l[2] - 1.0),
                4.0 * l[0] * l[1],
                4.0 * l[1] * l[2],
                4.0 * l[2] * l[0],
            ];
            let grad = [
                add(g[0], 4.0 * l[0] - 1.0, g[0], 0.0),
                add(g[1], 4.0 * l[1] - 1.0, g[1], 0.0),
                add(g[2], 4.0 * l[2] - 1.0, g[2], 0.0),
                add(g[1], 4.0 * l[0], g[0], 4.0 * l[1]),
                add(g[2], 4.0 * l[1], g[1], 4.0 * l[2]),
                add(g[0], 4.0 * l[2], g[2], 4.0 * l[0]),
            ];
            At { weight: q.weight * det, yz, n, grad }
        })
        .collect())
}

/// The right-hand sides of one section: the warping function ω, then φ₀ and φ₁ of the flexure
/// by a force along y, and the same along z.
const FIELDS: usize = 5;

/// (p, q) of a unit shear force along y and along z: the normal stress changes by p y + q z
/// per unit length of beam.
fn bending_gradients(geometric: &Geometric) -> Result<[[f64; 2]; 2]> {
    let Geometric { iy, iz, iyz, .. } = *geometric;
    let d = iy * iz - iyz * iyz;
    if !(d > 0.0) {
        return Err(crate::Error::Internal(format!("the section's second moments are singular (I_y I_z − I_yz² = {d})")).into());
    }
    Ok([[iy / d, -iyz / d], [-iyz / d, iz / d]])
}

/// The field h of the flexure by a force with the bending gradient `g`, at (y, z).
fn anticlastic(g: [f64; 2], [y, z]: [f64; 2]) -> [f64; 2] {
    let (half, yz) = (0.5 * (y * y - z * z), y * z);
    [g[0] * half + g[1] * yz, g[0] * yz - g[1] * half]
}

/// The warping function and the flexure functions on the six-node mesh of `triangles` (nodes in
/// centroidal coordinates), and what they give: J, the shear centre (moved back to the outline's
/// coordinates), I_w and the shear flexibility.
fn warping(geometric: &Geometric, mut nodes: Vec<[f64; 2]>, triangles: &[[u32; 3]], max_factor_entries: usize) -> Result<Warping> {
    let six = quadratic(&mut nodes, triangles)?;
    let n = nodes.len();
    let rule = Rule::TriConical(3).points();
    let gradients = bending_gradients(geometric)?;
    let corners = |t: &[u32; 6]| -> Result<[[f64; 2]; 3]> { Ok([point(&nodes, t[0])?, point(&nodes, t[1])?, point(&nodes, t[2])?]) };

    // Node 0 is held at ω = 0; the rest are numbered in a fill-reducing order.
    let graph = NodeGraph::new(n, six.iter().map(|t| t.map(|v| v as usize)));
    let xyz: Vec<[f64; 3]> = nodes.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let order = fill_reducing_order(&xyz, &graph.adjacency);
    const HELD: usize = 0;
    let mut eq: Vec<Option<usize>> = vec![None; n];
    for (k, &v) in order.iter().filter(|&&v| v != HELD).enumerate() {
        if let Some(e) = eq.get_mut(v) {
            *e = Some(k);
        }
    }
    let neq = n.saturating_sub(1);
    let element_eqs: Vec<Vec<usize>> = six.iter().map(|t| t.iter().filter_map(|v| eq.get(*v as usize).copied().flatten()).collect()).collect();
    let free = NodeGraph::new(neq, element_eqs.iter());
    let mut ptr = Vec::with_capacity(neq + 1);
    ptr.push(0usize);
    for row in &free.adjacency {
        ptr.push(ptr.last().copied().unwrap_or(0) + row.len());
    }
    let idx: Vec<usize> = free.adjacency.concat();
    let mut k = Csr { n: neq, val: vec![0.0; idx.len()], ptr, idx };
    let mut loads = vec![vec![0.0; neq]; FIELDS];
    for t in &six {
        let at = points_of(corners(t)?, &rule)?;
        for q in &at {
            let bending = gradients.map(|g| g[0] * q.yz[0] + g[1] * q.yz[1]);
            let h = gradients.map(|g| anticlastic(g, q.yz));
            for (i, vi) in t.iter().enumerate() {
                let Some(ei) = eq.get(*vi as usize).copied().flatten() else { continue };
                let gi = q.grad[i];
                let along = |h: [f64; 2]| gi[0] * h[0] + gi[1] * h[1];
                let terms = [q.yz[1] * gi[0] - q.yz[0] * gi[1], q.n[i] * bending[0], along(h[0]), q.n[i] * bending[1], along(h[1])];
                for (load, term) in loads.iter_mut().zip(terms) {
                    if let Some(fi) = load.get_mut(ei) {
                        *fi += q.weight * term;
                    }
                }
                for (j, vj) in t.iter().enumerate() {
                    let Some(ej) = eq.get(*vj as usize).copied().flatten() else { continue };
                    let gj = q.grad[j];
                    add_entry(&mut k, ei, ej, q.weight * (gi[0] * gj[0] + gi[1] * gj[1]))?;
                }
            }
        }
    }
    let factor = Factor::new(&UpperColumns::from_symmetric(&k), max_factor_entries).map_err(|e| match e {
        FactorError::TooLarge { entries, limit } => crate::Error::factor_limit(entries, limit),
        FactorError::OutOfMemory { entries } => crate::Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
        FactorError::Cancelled => crate::Error::Model(fieldcraft_model::Error::Cancelled),
        FactorError::Internal(what) => crate::Error::Internal(what),
        FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => {
            crate::Error::Internal(format!("the warping stiffness is singular at equation {column} with one node held"))
        }
    })?;
    factor.solve_many(&mut loads.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>())?;
    // Each field at every node, zero at the held one.
    let mut fields = loads.iter().map(|f| eq.iter().map(|e| e.and_then(|e| f.get(e).copied()).unwrap_or(0.0)).collect::<Vec<f64>>());
    let mut field = || fields.next().ok_or_else(|| crate::Error::Internal("a section field is missing".into()));
    let omega = field()?;
    let flexure = [[field()?, field()?], [field()?, field()?]];

    // ∫ ω dA, J, ∫ y ω dA and ∫ z ω dA.
    let value = |t: &[u32; 6], q: &At, w: &[f64]| -> f64 { t.iter().zip(&q.n).map(|(v, ni)| ni * w.get(*v as usize).copied().unwrap_or(0.0)).sum() };
    let gradient = |t: &[u32; 6], q: &At, w: &[f64]| -> [f64; 2] {
        t.iter().zip(&q.grad).fold([0.0; 2], |g, (v, gi)| {
            let wv = w.get(*v as usize).copied().unwrap_or(0.0);
            [g[0] + gi[0] * wv, g[1] + gi[1] * wv]
        })
    };
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    let (mut mean, mut torsion, mut iwy, mut iwz) = (0.0, 0.0, 0.0, 0.0);
    // ∫ τ_i · τ_j dA as coefficients of 1, n and n², for the forces (y, y), (z, z) and (y, z).
    let mut energy = [[0.0; 3]; 3];
    for t in &six {
        for q in &points_of(corners(t)?, &rule)? {
            let w = value(t, q, &omega);
            let grad = gradient(t, q, &omega);
            let (dy, dz) = (grad[0] - q.yz[1], grad[1] + q.yz[0]);
            mean += q.weight * w;
            torsion += q.weight * (dy * dy + dz * dz);
            iwy += q.weight * q.yz[0] * w;
            iwz += q.weight * q.yz[1] * w;
            // τ = a + n b of each unit force.
            let [y, z] = [0, 1].map(|k| {
                let (h, b) = (anticlastic(gradients[k], q.yz), gradient(t, q, &flexure[k][1]));
                (gradient(t, q, &flexure[k][0]), [b[0] - h[0], b[1] - h[1]])
            });
            for (sum, (i, j)) in energy.iter_mut().zip([(y, y), (z, z), (y, z)]) {
                sum[0] += q.weight * dot(i.0, j.0);
                sum[1] += q.weight * (dot(i.0, j.1) + dot(i.1, j.0));
                sum[2] += q.weight * dot(i.1, j.1);
            }
        }
    }
    let [y, z, yz] = energy.map(|c| c.map(|v| v * geometric.area));
    let shear = Shear { y, z, yz };
    let mean = mean / geometric.area;
    let Geometric { iy, iz, iyz, .. } = *geometric;
    let d = iy * iz - iyz * iyz;
    let (ys, zs) = ((iyz * iwy - iz * iwz) / d, (iy * iwy - iyz * iwz) / d);
    // ω_s = ω − z_s y + y_s z, with ∫ ω_s dA = 0 (the linear part has no mean about the centroid).
    let omega_s: Vec<f64> = omega.iter().zip(&nodes).map(|(w, p)| w - mean - zs * p[0] + ys * p[1]).collect();
    let mut warping = 0.0;
    for t in &six {
        for q in &points_of(corners(t)?, &rule)? {
            let w = value(t, q, &omega_s);
            warping += q.weight * w * w;
        }
    }
    let c = geometric.centroid;
    let result = Warping { torsion, shear_centre: [c[0] + ys, c[1] + zs], warping, shear, elements: six.len(), nodes: n };
    let finite = [torsion, warping, result.shear_centre[0], result.shear_centre[1]].iter().chain(energy.iter().flatten()).all(|v| v.is_finite());
    if !finite || !(torsion > 0.0 && shear.y[0] > 0.0 && shear.z[0] > 0.0) {
        return Err(crate::Error::Internal(format!("the warping solution is not usable: {result:?}")).into());
    }
    Ok(result)
}

#[cfg(test)]
mod tests;
