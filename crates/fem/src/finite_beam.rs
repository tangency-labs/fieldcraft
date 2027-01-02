//! Geometrically exact beams: the two-node and three-node elements at finite rotations, the
//! nonlinear counterparts of [`crate::beam`] and [`crate::beam3`].
//!
//! - **Kinematics and strains.** The Simo–Reissner beam (E. Reissner, *On finite deformations of
//!   space-curved beams*, ZAMP 32:734–744, 1981; J. C. Simo, *A finite strain beam formulation: the
//!   three-dimensional dynamic problem, part I*, CMAME 49:55–70, 1985): the axis x(s) and the
//!   section's axes Λ(s) = Q(s) Λ₀(s), Q ∈ SO(3) the rotation from the reference. The strains are
//!   Γ = Λᵀ x′ − (1, 0, 0) (axial strain, two shears) and the curvatures K = Λᵀ (Λ′) − Λ₀ᵀ (Λ₀′) as
//!   axial vectors, which is Λ₀ᵀ axial(Qᵀ Q′): twist and two bendings, without the initial
//!   curvature. Their stiffnesses are those of the linear elements (E A, G A_sy, G A_sz, G J, E I_y,
//!   E I_z): a linear elastic section at large rotations and small strains.
//! - **Interpolation of rotations.** M. A. Crisfield, G. Jelenić, *Objectivity of strain measures in
//!   the geometrically exact three-dimensional beam theory and its finite-element implementation*,
//!   Proc. R. Soc. Lond. A 455:1125–1147, 1999: with a reference rotation Q_r that turns with the
//!   element, Q(ξ) = Q_r exp([ψ(ξ)]×), ψ(ξ) = Σ Nᵢ(ξ) ψᵢ, ψᵢ = log(Q_rᵀ Qᵢ). A rigid rotation
//!   changes Q_r alone, so it strains nothing, and the state depends on the nodes' positions and
//!   rotations only, not on the path to them. Q_r is the middle node's rotation in the three-node
//!   element and the first node's in the two-node one, where any choice on the way between the
//!   nodes gives the same field (the rotation about one fixed axis). Then axial(Qᵀ Q′) =
//!   ψ′ − (1 − cos φ)/φ² ψ × ψ′ + (φ − sin φ)/φ³ ψ × (ψ × ψ′), φ = ‖ψ‖.
//! - **Two nodes.** Γ and K at the middle, one integration point: K is constant along the element
//!   and nothing locks. The bending inside the element that one point leaves out returns through
//!   the shear flexibilities, 1/(G A_s) + L²/(12 E I), the residual bending flexibility (R. H.
//!   MacNeal, *A simple quadrilateral shell element*, Computers & Structures 8(2):175–183, 1978).
//!   At rest this is the stiffness of the interdependent linear element, 12 E I/(L³ (1 + Φ))
//!   with Φ = 12 E I/(G A_s L²), and with 1/(G A_s) = 0 that of the Euler–Bernoulli one.
//! - **Three nodes.** Γ sampled at the linear element's two tying points and interpolated between
//!   them, K at its three Gauss points ([`crate::beam3`]): no shear or membrane locking.
//! - **Derivatives.** The strains are written once over the scalars of [`crate::dual`], which
//!   carry their exact first and second derivatives along the nodes' displacements and spins,
//!   Q ← exp([δθ]×) Q (J. C. Simo, L. Vu-Quoc, CMAME 58(1):79–116, 1986). Forces, moments and the
//!   symmetric tangent have the meaning they have in [`crate::finite_shell`], the −½ [m]× of a node
//!   under an external moment included. The tangent at a stressed state is material plus initial-stress
//!   stiffness: the second derivatives times the section forces.
//! - **Released ends** ([`FiniteBeam::with_releases`], two nodes). The element's own end is a section beside the node's:
//!   its rotation is Q exp([w]×) and it stands at the node moved by Q exp([w]×) b, where w and b have a component along
//!   each of the section's axes whose moment or force is released, and none along the others. One released moment is a
//!   hinge about that axis; both bendings are a joint that turns any way and passes the torque on, its axis halfway
//!   between the two sides. These own motions are unknowns of the element alone, found from Π being stationary in them
//!   (so the forces conjugate to them are zero at any rotation) by Newton's method, and condensed out of the tangent,
//!   K − K_np K_pp⁻¹ K_pn: the nonlinear form of what [`crate::beam`] does at rest (W. McGuire, R. H. Gallagher, R. D.
//!   Ziemian, *Matrix Structural Analysis*, 2nd ed., Wiley 2000, ch. 13).
//! - **Loads between released ends.** A load along the element bends it between its nodes, and with an end released that
//!   turns the end. So the potential Π = strain energy − W has the load's work on the own ends: for a force q per length,
//!   on the axis of the cubic (Hermite) interpolation, W = q·(L/2 (x₁ + x₂) + L²/12 (t₁ − t₂)), t the ends' unit
//!   tangents, whose derivatives at rest are the linear element's consistent loads qL/2 and ± qL²/12 (J. S. Przemieniecki,
//!   *Theory of Matrix Structural Analysis*, McGraw-Hill 1968, ch. 5). The halves qL/2 at the nodes are theirs, as any
//!   dead load ([`FiniteBeam::half_load`]); the rest is in the element's forces.
//! - **Bending between released ends.** An element with a released end is often a whole member, so the slope of its axis
//!   between its nodes counts in its length: to the axial strain comes the mean of ½ v′² − ½ γ² over the interdependent
//!   (cubic) interpolation, v′ the slope from the chord and γ the shear angle, less what Γ has of it at the middle (M. A.
//!   Crisfield, *Non-linear Finite Element Analysis of Solids and Structures*, vol. 1, Wiley 1991, ch. 7: the averaged
//!   membrane strain of a shallow beam). With a the sections' mean turn from the chord, which is −Γ_y or −Γ_z to first
//!   order, and Φ = 12 E I/(G A_s L²), that is ½ (6/5 + 2Φ)/(1 + Φ)² a² and L²/24 K² in each plane. The axial force N then
//!   stiffens and softens the ends' turning as the beam's geometric stiffness does (Przemieniecki, ch. 15): a tie is
//!   stable at any tension, where Γ at the middle alone would have both its ends turn aside above 12 E I/L², and a strut
//!   pinned at both ends buckles at 12 E I/L², 22 % above Euler's π² E I/L²; two elements come within 1 %.
//! - **Limit.** The logarithm is singular at half a turn between a node and Q_r. An element whose
//!   nodes have turned a third of a turn against each other is refused ([`Error::Degenerate`],
//!   which cuts the increment back): it stands for far more than its interpolation can. So is a released end that has
//!   swung that far from its node.

use fieldcraft_model::{BeamReleases, ElementKind};

use crate::beam::{Beam, BeamForces, BeamSection, section_stiffness};
use crate::beam3::{Beam3, Station};
use crate::dense::{Cholesky, Matrix};
use crate::dual::{Dual, Hyper, Real};
use crate::finite_shell::FiniteResponse;
use crate::frame::{Axes, Vec3, to_local};
use crate::rotation::{Mat3, mul, transpose};
use crate::{Error, Result};

/// Degrees of freedom per node.
const PER_NODE: usize = 6;
/// The most nodes.
const NODES: usize = 3;
/// Newton's iterations for the released motions: from a guess along the chord a few are enough.
const SETTLING: usize = 30;
/// The longest step of those (radians, or shares of the length).
const STRIDE: f64 = 0.5;
/// A step this short was the last one: the error after it is of its square's order, round-off.
const SETTLED: f64 = 1e-9; // unit-factors: a tolerance in radians, or a share of the length
/// The square of the most a released end swings from its node: a third of a turn, as far as [`trigonometric`] sums.
const SWING: f64 = 4.0 * std::f64::consts::PI * std::f64::consts::PI / 9.0;

type Vector<T> = [T; 3];
type Tensor<T> = [[T; 3]; 3];

/// A point where the curvatures are taken and the strains interpolated: its weight times arc
/// length, and the weights of the tying points' strains.
#[derive(Debug, Clone, Copy)]
struct Point {
    station: Station,
    length: f64,
    tied: [f64; 2],
}

/// A geometrically exact beam element.
#[derive(Debug, Clone)]
pub struct FiniteBeam {
    nodes: usize,
    /// From the first node.
    xyz: [Vec3; NODES],
    points: Vec<Point>,
    /// Where the strains Γ are sampled (the same point twice in the two-node element).
    tying: [Station; 2],
    /// Stiffnesses against Γ, then against K.
    stiffness: [f64; 6],
    /// The section's reference axes at the two ends.
    ends: [Axes; 2],
    /// The released section forces, each by its end and its place in N, V_y, V_z, T, M_y, M_z.
    released: Vec<(usize, usize)>,
    /// What the bending between the nodes of an element with a released end adds to its axial strain, per Γ_y², Γ_z², K_y²
    /// and K_z².
    bowing: Option<[f64; 4]>,
    /// The section's area and the element's length.
    area: f64,
    length: f64,
}

/// Where the element's own sections at its nodes are.
struct Motion<T> {
    /// From the first node.
    x: Vec<Vector<T>>,
    turned: Vec<Tensor<T>>,
    /// How far each end has moved from its node in its released directions.
    slid: [Vector<T>; 2],
}

fn dot<T: Real>(a: &Vector<T>, b: &Vector<T>) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross<T: Real>(a: &Vector<T>, b: &Vector<T>) -> Vector<T> {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// aᵀ b.
fn transposed_product<T: Real>(a: &Tensor<T>, b: &Tensor<T>) -> Tensor<T> {
    std::array::from_fn(|i| std::array::from_fn(|j| a[0][i] * b[0][j] + a[1][i] * b[1][j] + a[2][i] * b[2][j]))
}

/// a b.
fn product<T: Real>(a: &Tensor<T>, b: &Tensor<T>) -> Tensor<T> {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j]))
}

/// a v.
fn applied<T: Real>(a: &Tensor<T>, v: &Vector<T>) -> Vector<T> {
    std::array::from_fn(|i| a[i][0] * v[0] + a[i][1] * v[1] + a[i][2] * v[2])
}

/// aᵀ v.
fn transposed_apply<T: Real>(a: &Tensor<T>, v: &Vector<T>) -> Vector<T> {
    std::array::from_fn(|i| a[0][i] * v[0] + a[1][i] * v[1] + a[2][i] * v[2])
}

/// The components of `v` along a section's reference axes.
fn along<T: Real>(axes: &Axes, v: &Vector<T>) -> Vector<T> {
    std::array::from_fn(|a| v[0] * axes[a][0] + v[1] * axes[a][1] + v[2] * axes[a][2])
}

/// Σ cₙ xⁿ with its first two derivatives.
fn polynomial(c: &[f64], x: f64) -> [f64; 3] {
    c.iter().rev().fold([0.0; 3], |[v, d, dd], c| [v * x + c, d * x + v, dd * x + 2.0 * d])
}

/// Terms of the power series below. The angles stay below a third of a turn, φ² < 4.4, where the
/// first term left out of either exponential series is below 4.4¹²/25! < 10⁻¹⁷.
const TERMS: usize = 12;

/// Σ (−φ²)ⁿ/(2n + k)! at p = φ²: sin φ/φ (k = 1), (1 − cos φ)/φ² (k = 2) and (φ − sin φ)/φ³
/// (k = 3), smooth through φ = 0.
fn trigonometric<T: Real>(p: T, k: u32) -> T {
    let mut c = [0.0; TERMS];
    let mut term = 1.0 / f64::from((1..=k).product::<u32>());
    let mut m = f64::from(k);
    for c in &mut c {
        *c = term;
        term /= -(m + 1.0) * (m + 2.0);
        m += 2.0;
    }
    let [v, d, dd] = polynomial(&c, p.val());
    p.function(v, d, dd)
}

/// Below this 1 − cos φ the logarithm's factor is summed as a series: its terms fall by a factor
/// of twenty each, so [`TERMS`] + 2 of them leave less than 10⁻¹⁷.
const SERIES: f64 = 0.1;

/// The rotation vector of `r`, smooth through zero: ψ = axial(R) f(c), c = cos φ = (tr R − 1)/2 and
/// f = φ/sin φ, which satisfies (1 − c²) f′ = c f − 1. In u = 1 − c that gives the series
/// f = Σ aₙ uⁿ, a₀ = 1, aₙ = aₙ₋₁ n/(2n + 1).
fn rotation_vector<T: Real>(r: &Tensor<T>) -> Result<Vector<T>> {
    let c = (r[0][0] + r[1][1] + r[2][2] - 1.0) * 0.5;
    let x = c.val();
    if x.is_nan() || x <= -0.5 {
        return Err(Error::Degenerate("the beam's nodes have turned against each other by a third of a turn or more; use shorter elements".into()));
    }
    let u = 1.0 - x;
    let [f0, f1, f2] = if u < SERIES {
        let mut a = [1.0; TERMS + 2];
        for n in 1..a.len() {
            let m = n as f64;
            a[n] = a[n - 1] * m / (2.0 * m + 1.0);
        }
        let [v, d, dd] = polynomial(&a, u);
        [v, -d, dd]
    } else {
        let s2 = 1.0 - x * x;
        let f = libm::acos(x) / s2.sqrt();
        let d = (x * f - 1.0) / s2;
        [f, d, (f + 3.0 * x * d) / s2]
    };
    let f = c.function(f0, f1, f2) * 0.5;
    Ok([(r[2][1] - r[1][2]) * f, (r[0][2] - r[2][0]) * f, (r[1][0] - r[0][1]) * f])
}

/// exp([w]×) = cos φ I + sin φ/φ [w]× + (1 − cos φ)/φ² w wᵀ, φ = ‖w‖.
fn exponential<T: Real>(w: &Vector<T>) -> Tensor<T> {
    let p = dot(w, w);
    let (s, a) = (trigonometric(p, 1), trigonometric(p, 2));
    let turn = [w[0] * s, w[1] * s, w[2] * s];
    let diagonal = T::cst(1.0) - a * p;
    let skew = [[None, Some((2, -1.0)), Some((1, 1.0))], [Some((2, 1.0)), None, Some((0, -1.0))], [Some((1, -1.0)), Some((0, 1.0)), None]];
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let outer = a * w[i] * w[j];
            match skew[i][j] {
                Some((k, sign)) => outer + turn[k] * sign,
                None => outer + diagonal,
            }
        })
    })
}

/// exp([θ]×) Q to second order in the spin θ, whose value is zero: exact first and second
/// derivatives there.
fn spun<T: Real>(q: &Mat3, spin: &Vector<T>) -> Tensor<T> {
    let columns: [Vector<T>; 3] = std::array::from_fn(|c| {
        let column: Vector<T> = std::array::from_fn(|r| T::cst(q[r][c]));
        let first = cross(spin, &column);
        let second = cross(spin, &first);
        std::array::from_fn(|r| column[r] + first[r] + second[r] * 0.5)
    });
    std::array::from_fn(|r| std::array::from_fn(|c| columns[c][r]))
}

impl FiniteBeam {
    /// The element on its node coordinates (ends, then middle), the section's orientation vector
    /// and the section; the linear elements' checks apply.
    pub fn new(kind: ElementKind, xyz: &[[f64; 3]], orientation: Vec3, section: BeamSection) -> Result<FiniteBeam> {
        let (mut strain, curvature) = section_stiffness(&section);
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        // From the middle of the nodes' bounds, so that the axis at the stations and the strains lose
        // the same digits (none) of a beam far from the origin, and every node stays within the
        // coordinate limit.
        let origin: Vec3 = std::array::from_fn(|k| {
            let (low, high) = xyz.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| (low.min(x[k]), high.max(x[k])));
            if low <= high { 0.5 * low + 0.5 * high } else { 0.0 }
        });
        let xyz: Vec<Vec3> = xyz.iter().map(|x| std::array::from_fn(|k| x[k] - origin[k])).collect();
        let mut at = [[0.0; 3]; NODES];
        for (a, x) in at.iter_mut().zip(&xyz) {
            *a = *x;
        }
        let (nodes, points, tying, ends) = match kind {
            ElementKind::Beam2 => {
                let beam = Beam::new(&xyz, orientation, section)?;
                let l = beam.length();
                // Residual bending flexibility: shear along y bends about z, and along z about y.
                for (shear, bending) in [(1, 2), (2, 1)] {
                    let own = if section.theory == fieldcraft_model::BeamTheory::Timoshenko { 1.0 / strain[shear] } else { 0.0 };
                    strain[shear] = 1.0 / (own + l * l / (12.0 * curvature[bending]));
                }
                let station = Station { n: [0.5, 0.5, 0.0], ds: [-1.0 / l, 1.0 / l, 0.0], axes: beam.axes(), jacobian: 0.5 * l };
                (2, vec![Point { station, length: l, tied: [0.5, 0.5] }], [station; 2], [beam.axes(); 2])
            }
            ElementKind::Beam3 => {
                let beam = Beam3::new(&xyz, orientation, section)?;
                let points = beam
                    .gauss
                    .iter()
                    .map(|(station, xi, w)| Point { station: *station, length: w * station.jacobian, tied: Beam3::tying_weights(*xi) })
                    .collect();
                (3, points, beam.tying, beam.ends)
            }
            other => return Err(Error::NotSupported(format!("{other:?} elements as geometrically exact beams"))),
        };
        let stiffness = [strain[0], strain[1], strain[2], curvature[0], curvature[1], curvature[2]];
        if stiffness.iter().any(|v| !v.is_finite() || *v <= 0.0) {
            return Err(Error::Invalid("a geometrically exact beam needs positive section stiffnesses".into()));
        }
        let length = points.iter().map(|p| p.length).sum();
        Ok(FiniteBeam { nodes, xyz: at, points, tying, stiffness, ends, released: Vec::new(), bowing: None, area: section.properties.area, length })
    }

    /// The same element with released ends; refused for three nodes, and when it could then move without straining.
    pub fn with_releases(self, releases: BeamReleases) -> Result<FiniteBeam> {
        if releases.is_none() {
            return Ok(self);
        }
        if self.nodes != 2 {
            return Err(Error::NotSupported("released ends of three-node beams".into()));
        }
        releases.check().map_err(|e| Error::Invalid(e.to_string()))?;
        let mut released = Vec::new();
        for (end, forces) in releases.0.iter().enumerate() {
            released.extend(forces.iter().enumerate().filter(|(_, r)| **r).map(|(which, _)| (end, which)));
        }
        // ½ (6/5 + 2Φ)/(1 + Φ)² in s = 1/(1 + Φ), the share of the turn from the chord that is bending.
        let l2 = self.length * self.length;
        let [_, shear_y, shear_z, _, bending_y, bending_z] = self.stiffness;
        let turned = |shear: f64, bending: f64| {
            let s = shear * l2 / (12.0 * bending);
            s - 0.4 * s * s
        };
        let bowing = [turned(shear_y, bending_z), turned(shear_z, bending_y), l2 / 24.0, l2 / 24.0];
        Ok(FiniteBeam { released, bowing: Some(bowing), ..self })
    }

    /// Whether an end is released. Its loads between the nodes then go to [`FiniteBeam::response_under`].
    pub fn is_released(&self) -> bool {
        !self.released.is_empty()
    }

    /// The dead load at each node under the force per volume `body`.
    pub fn half_load(&self, body: Vec3) -> Vec3 {
        body.map(|b| 0.5 * b * self.area * self.length)
    }

    fn check(&self, u: &[Vec3], q: &[Mat3]) -> Result<()> {
        if u.len() != self.nodes || q.len() != self.nodes {
            return Err(Error::Invalid(format!("{} displacements and {} rotations for a beam with {} nodes", u.len(), q.len(), self.nodes)));
        }
        if u.iter().flatten().chain(q.iter().flatten().flatten()).any(|v| !v.is_finite()) {
            return Err(Error::Invalid("a beam's displacements and rotations must be finite".into()));
        }
        Ok(())
    }

    /// Where the element's sections are, for its nodes' motion and that of its released ends `own`. `var(v, k)` is
    /// degree of freedom `k` of the element at value `v`, the released ones after the nodes'.
    fn motion<T: Real>(&self, u: &[Vec3], q: &[Mat3], own: &[f64], var: impl Fn(f64, usize) -> T) -> Result<Motion<T>> {
        // From the first node, as the coordinates are, so an element moved far loses no digits: the slopes of the
        // interpolation functions sum to zero.
        let u0 = u.first().copied().unwrap_or_default();
        let mut x: Vec<Vector<T>> =
            u.iter().zip(&self.xyz).enumerate().map(|(i, (u, x))| std::array::from_fn(|c| var(x[c] + (u[c] - u0[c]), PER_NODE * i + c))).collect();
        let mut turned: Vec<Tensor<T>> =
            q.iter().enumerate().map(|(i, q)| spun(q, &std::array::from_fn(|c| var(0.0, PER_NODE * i + 3 + c)))).collect();
        let mut slid = [[T::cst(0.0); 3]; 2];
        for (end, (((x, turned), slid), axes)) in x.iter_mut().zip(&mut turned).zip(&mut slid).zip(&self.ends).enumerate() {
            if !self.released.iter().any(|(e, _)| *e == end) {
                continue;
            }
            // Its slide and its swing, along the section's reference axes.
            let mut own_motion = [[T::cst(0.0); 3]; 2];
            for (j, ((_, which), v)) in self.released.iter().zip(own).enumerate().filter(|(_, ((e, _), _))| *e == end) {
                let v = var(*v, PER_NODE * self.nodes + j);
                if let (Some(motion), Some(axis)) = (own_motion.get_mut(which / 3), axes.get(which % 3)) {
                    *motion = std::array::from_fn(|c| motion[c] + v * axis[c]);
                }
            }
            let [slide, swing] = own_motion;
            let angle2 = dot(&swing, &swing).val();
            if angle2.is_nan() || angle2 >= SWING {
                return Err(Error::Degenerate("a released beam end has swung from its node by a third of a turn or more".into()));
            }
            *turned = product(turned, &exponential(&swing));
            *slid = applied(turned, &slide);
            *x = std::array::from_fn(|c| x[c] + slid[c]);
        }
        Ok(Motion { x, turned, slid })
    }

    /// The strains Γ₁–Γ₃ and curvatures K₁–K₃ at every point.
    fn strains<T: Real>(&self, motion: &Motion<T>) -> Result<Vec<[T; 6]>> {
        let Motion { x, turned, .. } = motion;
        // The reference rotation, and the rotation vector of every other node from it.
        let reference = if self.nodes == NODES { 2 } else { 0 };
        let Some(base) = turned.get(reference) else { return Err(Error::Invalid("a beam without its reference node".into())) };
        let mut relative = Vec::with_capacity(NODES);
        for (i, r) in turned.iter().enumerate().filter(|(i, _)| *i != reference) {
            relative.push((i, rotation_vector(&transposed_product(base, r))?));
        }
        let blend = |c: &[f64; NODES]| -> Vector<T> {
            relative.iter().fold([T::cst(0.0); 3], |sum, (i, psi)| std::array::from_fn(|k| sum[k] + psi[k] * c[*i]))
        };
        let strain = |p: &Station| -> Vector<T> {
            let slope: Vector<T> = x.iter().zip(p.ds).fold([T::cst(0.0); 3], |sum, (x, d)| std::array::from_fn(|k| sum[k] + x[k] * d));
            // Qᵀ x′ = exp([ψ]×)ᵀ Q_rᵀ x′.
            let turned = transposed_apply(&exponential(&blend(&p.n)), &transposed_apply(base, &slope));
            let [axial, y, z] = along(&p.axes, &turned);
            [axial - 1.0, y, z]
        };
        let curvature = |p: &Station| -> Vector<T> {
            let (w, dw) = (blend(&p.n), blend(&p.ds));
            let angle2 = dot(&w, &w);
            let (a, b) = (trigonometric(angle2, 2), trigonometric(angle2, 3));
            let once = cross(&w, &dw);
            let twice = cross(&w, &once);
            along(&p.axes, &std::array::from_fn(|k| dw[k] - a * once[k] + b * twice[k]))
        };
        let tied = self.tying.each_ref().map(strain);
        Ok(self
            .points
            .iter()
            .map(|p| {
                let g: Vector<T> = std::array::from_fn(|k| tied[0][k] * p.tied[0] + tied[1][k] * p.tied[1]);
                let k = curvature(&p.station);
                let axial = self.bowing.map_or(g[0], |c| [g[1], g[2], k[1], k[2]].into_iter().zip(c).fold(g[0], |sum, (v, c)| sum + v * v * c));
                [axial, g[1], g[2], k[0], k[1], k[2]]
            })
            .collect())
    }

    /// The work, but for the nodes' own halves ([`FiniteBeam::half_load`]), of the force per length `load` along an element
    /// with released ends.
    fn work<T: Real>(&self, motion: &Motion<T>, load: &Vec3) -> T {
        let mut sum = T::cst(0.0);
        for (((slid, turned), axes), sign) in motion.slid.iter().zip(&motion.turned).zip(&self.ends).zip([1.0, -1.0]) {
            let tangent = applied(turned, &axes[0].map(T::cst));
            let (half, end) = (0.5 * self.length, sign * self.length * self.length / 12.0);
            for ((slid, tangent), q) in slid.iter().zip(tangent).zip(load) {
                sum = sum + *slid * (half * q) + tangent * (end * q);
            }
        }
        sum
    }

    /// The derivatives of the strain energy less that work along the nodes' degrees of freedom, then the released ends';
    /// the second ones when `tangent`.
    fn potential(&self, u: &[Vec3], q: &[Mat3], own: &[f64], load: &Vec3, tangent: bool) -> Result<(Vec<f64>, Option<Matrix>)> {
        let size = PER_NODE * self.nodes + self.released.len();
        let loaded = !self.released.is_empty() && load.iter().any(|v| *v != 0.0);
        let mut force = vec![0.0; size];
        let mut k = tangent.then(|| Matrix::zeros(size));
        if let Some(k) = &mut k {
            let motion = self.motion(u, q, own, Hyper::var)?;
            for (p, strains) in self.points.iter().zip(self.strains(&motion)?) {
                for (e, c) in strains.iter().zip(self.stiffness) {
                    let (w, stress) = (p.length * c, p.length * c * e.v);
                    for i in 0..size {
                        if let Some(f) = force.get_mut(i) {
                            *f += stress * e.g[i];
                        }
                        for j in i..size {
                            let v = w * e.g[i] * e.g[j] + stress * e.hessian(i, j);
                            k.add(i, j, v);
                            if i != j {
                                k.add(j, i, v);
                            }
                        }
                    }
                }
            }
            if loaded {
                let w = self.work(&motion, load);
                for i in 0..size {
                    if let Some(f) = force.get_mut(i) {
                        *f -= w.g[i];
                    }
                    for j in i..size {
                        let v = -w.hessian(i, j);
                        k.add(i, j, v);
                        if i != j {
                            k.add(j, i, v);
                        }
                    }
                }
            }
        } else {
            let motion = self.motion(u, q, own, Dual::var)?;
            for (p, strains) in self.points.iter().zip(self.strains(&motion)?) {
                for (e, c) in strains.iter().zip(self.stiffness) {
                    let stress = p.length * c * e.v;
                    for (f, g) in force.iter_mut().zip(e.g) {
                        *f += stress * g;
                    }
                }
            }
            if loaded {
                for (f, g) in force.iter_mut().zip(self.work(&motion, load).g) {
                    *f -= g;
                }
            }
        }
        if force.iter().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("a beam element's internal forces are not finite".into()));
        }
        if k.iter().flat_map(|k| &k.data).any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("a beam element's stiffness is not finite".into()));
        }
        Ok((force, k))
    }

    /// The force per length of the force per volume `body`.
    fn per_length(&self, body: Vec3) -> Vec3 {
        body.map(|b| b * self.area)
    }

    /// Where Newton's method starts for the released motions: each released end swung onto the chord, as far as its free
    /// axes let it. Nothing of it stays in the result but which of several equilibria it is, the one nearest straight.
    fn guess(&self, u: &[Vec3], q: &[Mat3]) -> Vec<f64> {
        let at = |i: usize, c: usize| {
            let of = |v: &[Vec3]| v.get(i).map_or(0.0, |v| v[c]);
            of(u) + of(&self.xyz)
        };
        let chord: Vec3 = std::array::from_fn(|c| at(1, c) - at(0, c));
        let swings = [0, 1].map(|end| {
            let free = |which: usize| self.released.contains(&(end, which));
            let (Some(q), Some(axes)) = (q.get(end), self.ends.get(end)) else { return [0.0; 2] };
            let [x, y, z] = along(axes, &transposed_apply(q, &chord));
            match (free(4), free(5)) {
                (true, true) => {
                    let across = libm::hypot(y, z);
                    if across > 0.0 {
                        let angle = libm::atan2(across, x);
                        [-z / across * angle, y / across * angle]
                    } else {
                        [0.0; 2]
                    }
                }
                (true, false) => [libm::atan2(-z, x), 0.0],
                (false, true) => [0.0, libm::atan2(y, x)],
                (false, false) => [0.0; 2],
            }
        });
        self.released.iter().map(|&(end, which)| which.checked_sub(4).and_then(|k| swings.get(end)?.get(k).copied()).unwrap_or(0.0)).collect()
    }

    /// K_pp of the released motions, its unknowns scaled to a unit diagonal: translations and rotations differ in units.
    fn own_stiffness(&self, k: &Matrix) -> Result<(Cholesky, Vec<f64>)> {
        let first = PER_NODE * self.nodes;
        let n = self.released.len();
        let scale: Vec<f64> = (0..n).map(|i| 1.0 / k.get(first + i, first + i).sqrt()).collect();
        let unstable = || Error::Degenerate("a beam with a released end buckles between its two nodes; use shorter elements".into());
        if scale.iter().any(|s| !s.is_finite()) {
            return Err(unstable());
        }
        let mut own = Matrix::zeros(n);
        for (i, a) in scale.iter().enumerate() {
            for (j, b) in scale.iter().enumerate() {
                own.add(i, j, a * b * k.get(first + i, first + j));
            }
        }
        Ok((Cholesky::new(&own).map_err(|_| unstable())?, scale))
    }

    /// The released motions in equilibrium with the nodes at `u` and `q` under `load` per length.
    fn settle(&self, u: &[Vec3], q: &[Mat3], load: &Vec3) -> Result<Vec<f64>> {
        if self.released.is_empty() {
            return Ok(Vec::new());
        }
        let first = PER_NODE * self.nodes;
        let mut own = self.guess(u, q);
        for _ in 0..SETTLING {
            let (force, k) = self.potential(u, q, &own, load, true)?;
            let Some(k) = k else { break };
            let (factor, scale) = self.own_stiffness(&k)?;
            let mut step: Vec<f64> = force.iter().skip(first).zip(&scale).map(|(f, s)| -f * s).collect();
            factor.solve(&mut step);
            step.iter_mut().zip(&scale).for_each(|(v, s)| *v *= s);
            let measure = |(v, (_, which)): (&f64, &(usize, usize))| if *which < 3 { (v / self.length).abs() } else { v.abs() };
            let size = step.iter().zip(&self.released).map(measure).fold(0.0, f64::max);
            let share = if size > STRIDE { STRIDE / size } else { 1.0 };
            own.iter_mut().zip(&step).for_each(|(v, s)| *v += share * s);
            if size <= SETTLED {
                return Ok(own);
            }
        }
        Err(Error::Degenerate("a beam's released ends did not come to equilibrium with its nodes; use shorter elements".into()))
    }

    /// The nodes' part of `force`, less what its part at the released ends passes on through them.
    fn condensed(&self, force: &[f64], k: &Matrix) -> Result<Vec<f64>> {
        let first = PER_NODE * self.nodes;
        let (factor, scale) = self.own_stiffness(k)?;
        let mut own: Vec<f64> = force.iter().skip(first).zip(&scale).map(|(f, s)| f * s).collect();
        factor.solve(&mut own);
        let through = |i: usize| -> f64 { own.iter().zip(&scale).enumerate().map(|(j, (v, s))| k.get(i, first + j) * v * s).sum() };
        Ok(force.iter().take(first).enumerate().map(|(i, f)| f - through(i)).collect())
    }

    /// The internal forces and spatial moments at nodal displacements `u` and rotations `q`, and
    /// the symmetric tangent (6 per node, node by node, in global axes) when `tangent`.
    pub fn response(&self, u: &[Vec3], q: &[Mat3], tangent: bool) -> Result<FiniteResponse> {
        self.response_under(u, q, [0.0; 3], tangent)
    }

    /// [`FiniteBeam::response`] of an element with released ends under the force per volume `body`, less the part of that
    /// load the nodes do not take as dead halves. Without released ends the load is the nodes' alone, and not looked at.
    pub fn response_under(&self, u: &[Vec3], q: &[Mat3], body: Vec3, tangent: bool) -> Result<FiniteResponse> {
        self.check(u, q)?;
        let load = self.per_length(body);
        let own = self.settle(u, q, &load)?;
        let (mut force, k) = self.potential(u, q, &own, &load, tangent)?;
        let size = PER_NODE * self.nodes;
        force.truncate(size);
        let tangent = match k {
            Some(k) if !own.is_empty() => {
                let mut out = Matrix::zeros(size);
                for j in 0..size {
                    let column: Vec<f64> = (0..k.n).map(|i| k.get(i, j)).collect();
                    for (i, v) in self.condensed(&column, &k)?.into_iter().enumerate().take(j + 1) {
                        out.add(i, j, v);
                        if i != j {
                            out.add(j, i, v);
                        }
                    }
                }
                Some(out)
            }
            k => k,
        };
        Ok(FiniteResponse { force, tangent })
    }

    /// How the nodal loads beside the dead halves grow with the share of the force per volume `body`, at `u` and `q` under
    /// the share `factor` of it: what an arc length needs of an element with released ends.
    pub fn load_rate(&self, u: &[Vec3], q: &[Mat3], body: Vec3, factor: f64) -> Result<Vec<f64>> {
        self.check(u, q)?;
        let load = self.per_length(body);
        if self.released.is_empty() {
            return Ok(vec![0.0; PER_NODE * self.nodes]);
        }
        let now = load.map(|v| factor * v);
        let own = self.settle(u, q, &now)?;
        let (_, k) = self.potential(u, q, &own, &now, true)?;
        let k = k.ok_or_else(|| Error::Invalid("a beam without its stiffness".into()))?;
        let work = self.work(&self.motion(u, q, &own, Dual::var)?, &load);
        self.condensed(work.g.get(..k.n).unwrap_or_default(), &k)
    }

    /// The section forces at the two ends, along the section's axes there as they have turned.
    /// `loads` are the consistent nodal forces of what is distributed along the element (six per
    /// node, as the linear element gives them); they are not section forces.
    pub fn forces(&self, u: &[Vec3], q: &[Mat3], loads: &[f64]) -> Result<BeamForces> {
        let internal = self.response(u, q, false)?.force;
        let at = |i: usize| internal.get(i).copied().unwrap_or(0.0) - loads.get(i).copied().unwrap_or(0.0);
        let mut out = BeamForces { axes: self.ends, ends: [[0.0; 6]; 2] };
        for (i, (q, sign)) in q.iter().zip([-1.0, 1.0]).enumerate() {
            // The axes are rows: each turned by Q.
            let axes = mul(&self.ends[i], &transpose(q));
            let own = |first: usize| to_local(&axes, [0, 1, 2].map(|c| sign * at(PER_NODE * i + first + c)));
            let (n, m) = (own(0), own(3));
            out.axes[i] = axes;
            out.ends[i] = [n[0], n[1], n[2], m[0], m[1], m[2]];
        }
        Ok(out)
    }

    /// [`FiniteBeam::forces`] of an element with released ends under the force per volume `body`: those of its own ends.
    pub fn released_forces(&self, u: &[Vec3], q: &[Mat3], body: Vec3) -> Result<BeamForces> {
        self.check(u, q)?;
        let load = self.per_length(body);
        let own = self.settle(u, q, &load)?;
        let motion = self.motion(u, q, &own, |v, _| v)?;
        let moved: Vec<Vec3> = u.iter().zip(&motion.slid).map(|(u, s)| std::array::from_fn(|c| u[c] + s[c])).collect();
        let mut loads = Vec::with_capacity(2 * PER_NODE);
        for ((turned, axes), sign) in motion.turned.iter().zip(&self.ends).zip([1.0, -1.0]) {
            let moment = cross(&applied(turned, &axes[0]), &load);
            loads.extend(load.map(|v| 0.5 * self.length * v));
            loads.extend(moment.map(|v| sign * self.length * self.length / 12.0 * v));
        }
        FiniteBeam { released: Vec::new(), ..self.clone() }.forces(&moved, &motion.turned, &loads)
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::{BeamProfile, BeamTheory, Elastic};

    use super::*;
    use crate::beam::Beam;
    use crate::rotation::{IDENTITY, apply, exp_so3, skew};

    const ORIENTATION: Vec3 = [0.0, 0.3, 1.0];

    fn section(theory: BeamTheory) -> BeamSection {
        let steel = Elastic::Isotropic { young: 210e3, poisson: 0.3 };
        BeamSection::new(&BeamProfile::Rectangle { width: 3.0, height: 5.0 }, &steel, theory).unwrap()
    }

    fn cases() -> [(ElementKind, Vec<Vec3>); 2] {
        [(ElementKind::Beam2, vec![[0.0; 3], [4.0, 1.0, 2.0]]), (ElementKind::Beam3, vec![[0.0; 3], [8.0, 1.0, 2.0], [4.2, 1.5, 0.5]])]
    }

    fn element(kind: ElementKind, xyz: &[Vec3]) -> FiniteBeam {
        FiniteBeam::new(kind, xyz, ORIENTATION, section(BeamTheory::Timoshenko)).unwrap()
    }

    fn largest(k: &Matrix) -> f64 {
        k.data.iter().fold(0.0, |m, v| m.max(v.abs()))
    }

    /// At rest the tangent is the linear element's stiffness, for both bending theories, and
    /// small motions give its section forces.
    #[test]
    fn small_displacements_give_the_linear_elements() {
        for (kind, xyz) in cases() {
            for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
                if kind == ElementKind::Beam3 && theory == BeamTheory::EulerBernoulli {
                    continue;
                }
                let n = xyz.len();
                let e = FiniteBeam::new(kind, &xyz, ORIENTATION, section(theory)).unwrap();
                let motion: Vec<f64> = (0..6 * n).map(|i| 1e-7 * ((7 * i + 3) % 11) as f64).collect();
                let (k0, linear) = if kind == ElementKind::Beam2 {
                    let b = Beam::new(&xyz, ORIENTATION, section(theory)).unwrap();
                    (b.stiffness(), b.forces(&motion, [0.0; 3], None).unwrap())
                } else {
                    let b = Beam3::new(&xyz, ORIENTATION, section(theory)).unwrap();
                    (b.stiffness(), b.forces(&motion, [0.0; 3]).unwrap())
                };
                let k = e.response(&vec![[0.0; 3]; n], &vec![IDENTITY; n], true).unwrap().tangent.unwrap();
                let scale = largest(&k0);
                assert!(k.data.iter().zip(&k0.data).all(|(a, b)| (a - b).abs() < 1e-12 * scale), "{kind:?} {theory:?}");
                let u: Vec<Vec3> = (0..n).map(|i| [0, 1, 2].map(|c| motion[6 * i + c])).collect();
                let q: Vec<Mat3> = (0..n).map(|i| exp_so3([3, 4, 5].map(|c| motion[6 * i + c]))).collect();
                let own = e.forces(&u, &q, &[]).unwrap();
                let size = linear.ends.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
                assert!(
                    own.ends.iter().flatten().zip(linear.ends.iter().flatten()).all(|(a, b)| (a - b).abs() < 1e-4 * size),
                    "{kind:?}: {own:?} {linear:?}"
                );
            }
        }
    }

    /// Several full turns about a skew axis: no force, and a bent element's forces turn with it.
    #[test]
    fn strains_are_objective() {
        for (kind, xyz) in cases() {
            let e = element(kind, &xyz);
            let n = xyz.len();
            let scale = largest(&e.response(&vec![[0.0; 3]; n], &vec![IDENTITY; n], true).unwrap().tangent.unwrap());
            let bent: Vec<Mat3> = (0..n).map(|i| exp_so3([0.3 - 0.2 * i as f64, 0.25 * i as f64, -0.1])).collect();
            let shift: Vec<Vec3> = (0..n).map(|i| [0.02 * i as f64, -0.05, 0.04 * i as f64]).collect();
            let own = e.response(&shift, &bent, false).unwrap().force;
            let step = exp_so3([0.9, -0.5, 0.7]);
            let mut r = IDENTITY;
            for _ in 0..20 {
                r = mul(&step, &r);
                let moved = |shift: &[Vec3]| -> Vec<Vec3> {
                    xyz.iter()
                        .zip(shift)
                        .map(|(x, s)| {
                            let to = apply(&r, &[x[0] + s[0], x[1] + s[1], x[2] + s[2]]);
                            [0, 1, 2].map(|c| to[c] - x[c] + 3.0)
                        })
                        .collect()
                };
                let rigid = e.response(&moved(&vec![[0.0; 3]; n]), &vec![r; n], false).unwrap().force;
                assert!(rigid.iter().all(|f| f.abs() < 1e-12 * scale), "{kind:?}: {rigid:?}");
                let turned: Vec<Mat3> = bent.iter().map(|q| mul(&r, q)).collect();
                let force = e.response(&moved(&shift), &turned, false).unwrap().force;
                for (a, b) in force.as_chunks::<3>().0.iter().zip(own.as_chunks::<3>().0) {
                    let want = apply(&r, b);
                    assert!((0..3).all(|c| (a[c] - want[c]).abs() < 1e-11 * scale), "{kind:?}: {a:?} {want:?}");
                }
            }
        }
    }

    /// The matrix is the derivative of the forces along exp([δθ]×) Q but for the −½ [m]× of each
    /// node's own rotations, both where the logarithm is summed as a series and where not.
    #[test]
    fn the_tangent_matches_central_differences() {
        let shift = [[0.05, -0.03, 0.08], [0.02, 0.07, -0.04], [-0.06, 0.01, 0.09]];
        for turn in [[[0.3, -0.2, 0.1], [0.25, -0.1, 0.35], [0.1, 0.2, 0.15]], [[0.8, -0.6, 0.1], [-0.3, 0.5, 0.6], [0.1, 0.2, 0.15]]] {
            for (kind, xyz) in cases() {
                let e = element(kind, &xyz);
                let n = xyz.len();
                let (u, q): (Vec<Vec3>, Vec<Mat3>) = (shift[..n].to_vec(), turn[..n].iter().map(|t| exp_so3(*t)).collect());
                let r = e.response(&u, &q, true).unwrap();
                assert_eq!(r.force, e.response(&u, &q, false).unwrap().force);
                let k = r.tangent.unwrap();
                let scale = largest(&k);
                let h = 1e-5;
                for dof in 0..6 * n {
                    let moved = |sign: f64| {
                        let (mut u, mut q) = (u.clone(), q.clone());
                        let (node, c) = (dof / 6, dof % 6);
                        if c < 3 {
                            u[node][c] += sign * h;
                        } else {
                            let mut t = [0.0; 3];
                            t[c - 3] = sign * h;
                            q[node] = mul(&exp_so3(t), &q[node]);
                        }
                        e.response(&u, &q, false).unwrap().force
                    };
                    let (plus, minus) = (moved(1.0), moved(-1.0));
                    for row in 0..6 * n {
                        let mut want = (plus[row] - minus[row]) / (2.0 * h);
                        if row / 6 == dof / 6 && row % 6 >= 3 && dof % 6 >= 3 {
                            let i = 6 * (row / 6) + 3;
                            want += 0.5 * skew(&[r.force[i], r.force[i + 1], r.force[i + 2]])[row % 6 - 3][dof % 6 - 3];
                        }
                        assert!((k.get(row, dof) - want).abs() < 1e-7 * scale, "{kind:?} ({row}, {dof}): {} vs {want}", k.get(row, dof));
                    }
                }
            }
        }
    }

    /// One element bent into an arc by its nodes: a constant curvature φ/L and no shear, exactly.
    #[test]
    fn an_arc_is_pure_bending() {
        let l = 10.0;
        let e = FiniteBeam::new(ElementKind::Beam2, &[[0.0; 3], [l, 0.0, 0.0]], [0.0, 0.0, 1.0], section(BeamTheory::Timoshenko)).unwrap();
        let phi = 1.2f64;
        let end = [l * libm::cos(0.5 * phi), l * libm::sin(0.5 * phi), 0.0];
        let f = e.forces(&[[0.0; 3], [end[0] - l, end[1], 0.0]], &[IDENTITY, exp_so3([0.0, 0.0, phi])], &[]).unwrap();
        // The section's y is the global Z, the axis of the bending.
        let s = section(BeamTheory::Timoshenko);
        let moment = s.young * s.properties.iy * phi / l;
        for end in f.ends {
            assert!((end[4] - moment).abs() < 1e-9 * moment, "{end:?} {moment}");
            assert!([0, 1, 2, 3, 5].iter().all(|i| end[*i].abs() < 1e-9 * moment), "{end:?}");
        }
    }

    fn released(at: [[usize; 6]; 2]) -> BeamReleases {
        BeamReleases(at.map(|end| end.map(|v| v == 1)))
    }

    /// A hinge about either axis, both, torsion too, and an end that slides.
    fn releases() -> [BeamReleases; 5] {
        [
            BeamReleases([BeamReleases::PINNED; 2]),
            released([[0; 6], [0, 0, 0, 0, 0, 1]]),
            released([[0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 1, 1]]),
            released([[0, 0, 0, 1, 1, 1], [0; 6]]),
            released([[0; 6], [1, 0, 1, 0, 0, 0]]),
        ]
    }

    /// At rest the released ends condense to the linear element's, and its loads with them.
    #[test]
    fn released_ends_at_rest_are_the_linear_elements() {
        let (kind, xyz) = (ElementKind::Beam2, [[0.0; 3], [4.0, 1.0, 2.0]]);
        let (rest, body) = (([[0.0; 3]; 2], [IDENTITY; 2]), [2e-4, -5e-4, 3e-4]);
        for r in releases() {
            let e = element(kind, &xyz).with_releases(r).unwrap();
            let linear = Beam::new(&xyz, ORIENTATION, section(BeamTheory::Timoshenko)).unwrap().with_releases(r).unwrap();
            let (k, k0) = (e.response(&rest.0, &rest.1, true).unwrap().tangent.unwrap(), linear.stiffness());
            let scale = largest(&k0);
            assert!(k.data.iter().zip(&k0.data).all(|(a, b)| (a - b).abs() < 1e-10 * scale), "{r:?}");
            // The dead halves and what the element adds are the condensed consistent loads, to the first order in them.
            let own = e.response_under(&rest.0, &rest.1, body, false).unwrap().force;
            let rate = e.load_rate(&rest.0, &rest.1, body, 0.0).unwrap();
            let want = linear.body_force(body);
            let size = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for (i, w) in want.iter().enumerate() {
                let half = if i % 6 < 3 { e.half_load(body)[i % 6] } else { 0.0 };
                assert!((half - own[i] - w).abs() < 1e-5 * size, "{r:?} {i}: {} {w}", half - own[i]);
                assert!((half + rate[i] - w).abs() < 1e-9 * size, "{r:?} {i}: {} {w}", half + rate[i]);
            }
        }
    }

    /// Loaded along it between a pin and a ball joint, which takes no torque either, one element carries no end moment and
    /// half the load at each end.
    #[test]
    fn a_pinned_element_hangs_between_its_nodes() {
        let (kind, l) = (ElementKind::Beam2, 10.0);
        let joints = BeamReleases([BeamReleases::PINNED, [false, false, false, true, true, true]]);
        let e = element(kind, &[[0.0; 3], [l, 0.0, 0.0]]).with_releases(joints).unwrap();
        // The nodes have turned, each its own way; that is nothing to a pinned end.
        let q = [exp_so3([0.0, 0.4, -0.7]), exp_so3([0.0, -0.9, 0.2])];
        let body = [0.0, 0.0, -1e-3];
        let f = e.released_forces(&[[0.0; 3]; 2], &q, body).unwrap();
        let half = 0.5 * 1e-3 * 15.0 * l;
        for end in f.ends {
            let shear = libm::hypot(end[1], end[2]);
            assert!((shear - half).abs() < 1e-3 * half, "{end:?} {half}");
            assert!(end[3..].iter().all(|m| m.abs() < 1e-3 * half * l), "{end:?}");
        }
    }

    /// A bar 1 m long and 10 mm square between two pins, drawn or pressed to N = `share` · 12 E I/L²: its response, N and
    /// E I/L.
    fn tie(joints: BeamReleases, share: f64, load: f64) -> (Result<FiniteResponse>, Result<BeamForces>, f64, f64) {
        let (l, a) = (1.0, 0.01);
        let steel = Elastic::Isotropic { young: 210e9, poisson: 0.3 };
        let bar = BeamSection::new(&BeamProfile::Rectangle { width: a, height: a }, &steel, BeamTheory::EulerBernoulli).unwrap();
        let bending = bar.young * bar.properties.iy / l;
        let n = share * 12.0 * bending / l;
        let u = [[0.0; 3], [n * l / (bar.young * bar.properties.area), 0.0, 0.0]];
        let e = FiniteBeam::new(ElementKind::Beam2, &[[0.0; 3], [l, 0.0, 0.0]], [0.0, 0.0, 1.0], bar).unwrap().with_releases(joints).unwrap();
        let body = [0.0, 0.0, load * n.abs() / (bar.properties.area * l)];
        (e.response_under(&u, &[IDENTITY; 2], body, true), e.released_forces(&u, &[IDENTITY; 2], body), n, bending)
    }

    /// Tension keeps a pinned tie straight however slender it is, and no more than its own force acts on its nodes; a strut
    /// buckles between its pins at 12 E I/L².
    #[test]
    fn a_pinned_tie_is_stable_and_a_strut_buckles() {
        let pins = BeamReleases([BeamReleases::PINNED; 2]);
        for share in [-0.95, 0.1, 0.95, 1.05, 20.0, 50.0] {
            let (response, forces, n, _) = tie(pins, share, 0.0);
            let (k, f) = (response.unwrap().tangent.unwrap(), forces.unwrap());
            assert!((f.ends[1][0] - n).abs() < 1e-9 * n.abs(), "{share}: {f:?} {n}");
            // Across it, only N/L of a string.
            for dof in [1, 2] {
                assert!((k.get(dof, dof) - n).abs() < 1e-2 * n.abs(), "{share}: {} {n}", k.get(dof, dof));
            }
        }
        for share in [-1.05, -3.0] {
            assert!(matches!(tie(pins, share, 0.0).0, Err(Error::Degenerate(_))), "{share}");
        }
    }

    /// Drawn to N, the end that is not released turns as stiffly as the beam-column does, E I/L μ² tanh μ/(μ − tanh μ) with
    /// μ² = N L²/(E I) (S. P. Timoshenko, J. M. Gere, *Theory of Elastic Stability*, 2nd ed., McGraw-Hill 1961, ch. 1).
    #[test]
    fn tension_stiffens_a_propped_end() {
        let prop = BeamReleases([[false; 6], BeamReleases::PINNED]);
        for (share, off) in [(0.01, 1e-3), (0.5, 0.03), (1.0, 0.07)] {
            let (response, _, n, bending) = tie(prop, share, 0.0);
            let k = response.unwrap().tangent.unwrap();
            let mu = (n / bending).sqrt();
            let want = bending * mu * mu * libm::tanh(mu) / (mu - libm::tanh(mu));
            for dof in [4, 5] {
                assert!((k.get(dof, dof) / want - 1.0).abs() < off, "{share}: {} {want}", k.get(dof, dof));
            }
        }
    }

    /// A bent joint passes a torque T on about the axis halfway between its sides, so each side also bends by T tan(θ/2),
    /// θ the angle between them.
    #[test]
    fn a_bent_joint_passes_its_torque_on_halfway() {
        let l = 10.0;
        let e = element(ElementKind::Beam2, &[[0.0; 3], [l, 0.0, 0.0]]).with_releases(BeamReleases([BeamReleases::PINNED; 2])).unwrap();
        // The first node has turned across the element, the second about it.
        let (angle, twist) = (0.8, 1e-4);
        let f = e.released_forces(&[[0.0; 3]; 2], &[exp_so3([0.0, angle, 0.0]), exp_so3([twist, 0.0, 0.0])], [0.0; 3]).unwrap();
        let torque = f.ends[0][3].abs();
        let want = torque * libm::tan(0.5 * angle);
        let bent = libm::hypot(f.ends[0][4], f.ends[0][5]);
        assert!(torque > 0.0 && (bent - want).abs() < 1e-3 * want, "{:?} {want}", f.ends);
    }

    /// A bar on a hinge swings by a radian without a force; about the axis that is not released it bends.
    #[test]
    fn a_hinge_turns_freely() {
        let l = 10.0;
        let hinge = released([[0, 0, 0, 0, 0, 1], [0; 6]]);
        let e = FiniteBeam::new(ElementKind::Beam2, &[[0.0; 3], [l, 0.0, 0.0]], [0.0, 1.0, 0.0], section(BeamTheory::Timoshenko))
            .unwrap()
            .with_releases(hinge)
            .unwrap();
        let scale = largest(&e.response(&[[0.0; 3]; 2], &[IDENTITY; 2], true).unwrap().tangent.unwrap());
        // The section's z is the global Z.
        let swing = |axis: Vec3| {
            let r = exp_so3(axis);
            let to = apply(&r, &[l, 0.0, 0.0]);
            e.response(&[[0.0; 3], [to[0] - l, to[1], to[2]]], &[IDENTITY, r], false).unwrap().force
        };
        assert!(swing([0.0, 0.0, 1.0]).iter().all(|f| f.abs() < 1e-11 * scale));
        assert!(swing([0.0, 0.1, 0.0]).iter().any(|f| f.abs() > 1e-4 * scale));
        // Past a third of a turn the increment is cut back.
        assert!(matches!(e.response(&[[0.0; 3], [-1.9 * l, 0.1, 0.0]], &[IDENTITY, exp_so3([0.0, 0.0, 3.0])], false), Err(Error::Degenerate(_))));
    }

    /// As [`the_tangent_matches_central_differences`], past the released ends and under a load.
    #[test]
    fn the_released_tangent_matches_central_differences() {
        let (kind, xyz) = (ElementKind::Beam2, [[0.0; 3], [4.0, 1.0, 2.0]]);
        let body = [2.0, -5.0, 3.0];
        let (u, q) = ([[0.05, -0.03, 0.08], [0.02, 0.07, -0.04]], [exp_so3([0.3, -0.2, 0.1]), exp_so3([0.25, -0.1, 0.35])]);
        for release in releases() {
            let e = element(kind, &xyz).with_releases(release).unwrap();
            let r = e.response_under(&u, &q, body, true).unwrap();
            let k = r.tangent.unwrap();
            let (scale, h) = (largest(&k), 1e-5);
            for dof in 0..12 {
                let moved = |sign: f64| {
                    let (mut u, mut q) = (u, q);
                    let (node, c) = (dof / 6, dof % 6);
                    if c < 3 {
                        u[node][c] += sign * h;
                    } else {
                        let mut t = [0.0; 3];
                        t[c - 3] = sign * h;
                        q[node] = mul(&exp_so3(t), &q[node]);
                    }
                    e.response_under(&u, &q, body, false).unwrap().force
                };
                let (plus, minus) = (moved(1.0), moved(-1.0));
                for row in 0..12 {
                    let mut want = (plus[row] - minus[row]) / (2.0 * h);
                    if row / 6 == dof / 6 && row % 6 >= 3 && dof % 6 >= 3 {
                        let i = 6 * (row / 6) + 3;
                        want += 0.5 * skew(&[r.force[i], r.force[i + 1], r.force[i + 2]])[row % 6 - 3][dof % 6 - 3];
                    }
                    assert!((k.get(row, dof) - want).abs() < 1e-6 * scale, "{release:?} ({row}, {dof}): {} vs {want}", k.get(row, dof));
                }
            }
        }
    }

    /// Small elements a million lengths from the origin, moved without turning: round-off only.
    #[test]
    fn a_distant_origin_strains_nothing() {
        for (kind, xyz) in cases() {
            let n = xyz.len();
            let far: Vec<Vec3> = xyz.iter().map(|x| x.map(|c| 1e6 + 1e-3 * c)).collect();
            let e = element(kind, &far);
            let r = e.response(&vec![[3.1, -2.7, 0.3]; n], &vec![IDENTITY; n], true).unwrap();
            let scale = largest(&r.tangent.unwrap()) * 1e-3;
            assert!(r.force.iter().all(|f| f.abs() < 1e-13 * scale), "{kind:?}: {:?} of {scale}", r.force);
        }
    }

    #[test]
    fn bad_input_is_an_error() {
        let (kind, xyz) = (ElementKind::Beam2, [[0.0; 3], [4.0, 1.0, 2.0]]);
        let e = element(kind, &xyz);
        assert!(e.response(&[[0.0; 3]; 3], &[IDENTITY; 2], true).is_err());
        assert!(e.response(&[[f64::NAN; 3]; 2], &[IDENTITY; 2], true).is_err());
        // The coordinate limit is on the nodes' own places, not on their distance.
        let reach = fieldcraft_model::MAX_COORD;
        let across = |x: f64| FiniteBeam::new(kind, &[[-x, 0.0, 0.0], [x, 0.0, 0.0]], ORIENTATION, section(BeamTheory::Timoshenko));
        assert!(across(reach).is_ok() && across(1.5 * reach).is_err());
        // The middle node stays within the limit too, wherever the ends are.
        let bowed = [[-reach, -reach, 0.0], [-reach, reach, 0.0], [reach, 0.0, 0.0]];
        FiniteBeam::new(ElementKind::Beam3, &bowed, [0.0, 0.0, 1.0], section(BeamTheory::Timoshenko)).unwrap();
        let apart = [IDENTITY, exp_so3([2.2, 0.0, 0.0])];
        assert!(matches!(e.response(&[[0.0; 3]; 2], &apart, false), Err(Error::Degenerate(_))));
        // E A is finite, E A / L is not; the forces at rest are.
        let stiff = Elastic::Isotropic { young: 1e308, poisson: 0.3 };
        let wide = BeamSection::new(&BeamProfile::Rectangle { width: 0.3, height: 0.3 }, &stiff, BeamTheory::Timoshenko).unwrap();
        let short = FiniteBeam::new(kind, &[[0.0; 3], [1e-3, 0.0, 0.0]], ORIENTATION, wide);
        assert!(short.and_then(|e| e.response(&[[0.0; 3]; 2], &[IDENTITY; 2], true)).is_err());
        let loose = released([[1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0]]);
        assert!(element(kind, &xyz).with_releases(loose).is_err(), "it slides along itself");
        let (three, bowed) = (ElementKind::Beam3, [[0.0; 3], [8.0, 1.0, 2.0], [4.2, 1.5, 0.5]]);
        assert!(element(three, &bowed).with_releases(BeamReleases([BeamReleases::PINNED; 2])).is_err());
        assert!(FiniteBeam::new(ElementKind::Rod2, &xyz, ORIENTATION, section(BeamTheory::Timoshenko)).is_err());
        assert!(FiniteBeam::new(ElementKind::Beam3, &xyz, ORIENTATION, section(BeamTheory::Timoshenko)).is_err());
    }
}
