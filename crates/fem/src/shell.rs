//! Flat shell elements: the four-node MITC4 quadrilateral and the three-node MITC3 triangle,
//! with six degrees of freedom per node (three translations, three rotations).
//!
//! Each element is built on its mean plane, where the membrane, the Reissner–Mindlin plate and a
//! drilling stiffness are superposed in local axes and the result rotated to the global ones (the
//! facet approach; Zienkiewicz, Taylor & Fox 2014,
//! *The Finite Element Method for Solid and Structural Mechanics*, 7th ed., ch. 9–10). Curved
//! shells are approximated by facets; quadrilaterals on a cylinder whose edges follow the
//! generators and the circumference are exactly flat.
//!
//! - **Kinematics.** With the reference surface at the nodes and z along the element normal,
//!   u = u₀ + z θ_y, v = v₀ − z θ_x, w = w₀: membrane strains ε = (u₀,x, v₀,y, u₀,y + v₀,x),
//!   curvatures κ = (θ_y,x, −θ_x,y, θ_y,y − θ_x,x) and transverse shear strains
//!   γ = (w,x + θ_y, w,y − θ_x).
//! - **Warped quadrilaterals.** The four nodes lie h, −h, h, −h off the mean plane. Each corner of
//!   the flat element is rigidly attached to its node, u_p = u − h θ_y, v_p = v + h θ_x, so the
//!   strain operator is B W and rigid motions of the nodes strain nothing (R. H. MacNeal, *A simple
//!   quadrilateral shell element*, Computers & Structures 8:175–183, 1978; R. L. Taylor, *Finite
//!   element analysis of linear shell problems*, in The Mathematics of Finite Elements and
//!   Applications VI, Academic Press, 1988; the same coupling of the membrane to the rotations
//!   through the warp offset as T. Belytschko, B. L. Wong, H.-Y. Chiang, *Advances in one-point
//!   quadrature shell elements*, CMAME 96(1):93–107, 1992).
//!   Elements warped by more than a tenth of their size are refused. Mass and body force
//!   are built from the nodal translations and are not linked (the link changes the stiffness
//!   and stresses only).
//! - **Section.** Linear elastic and homogeneous through the thickness, so the integration
//!   through the thickness is done exactly in closed form (any number of section points gives the
//!   same stiffness): with the mid-surface at z = e from the reference surface (e = −offset · t),
//!   N = A ε + B κ, M = B ε + D κ with A = Q t, B = Q t e, D = Q (t³/12 + t e²) for the plane
//!   stress matrix Q, and Q_s = k G t γ with the shear correction k = 5/6.
//! - **Transverse shear, quadrilateral (MITC4).** The covariant transverse shear strains are
//!   sampled at the mid-sides and interpolated linearly across the element: ẽ_rt from the points
//!   (0, ±1), ẽ_st from (±1, 0), then turned into Cartesian strains with the Jacobian
//!   (E. N. Dvorkin, K.-J. Bathe, *A continuum mechanics based four-node shell element for
//!   general nonlinear analysis*, Engineering Computations 1(1):77–88, 1984; in the flat-plate
//!   form of K.-J. Bathe, E. N. Dvorkin, *A four-node plate bending element based on
//!   Mindlin/Reissner plate theory and a mixed interpolation*, IJNME 21(2):367–383, 1985). This
//!   removes shear locking while passing the patch tests; membrane and bending use the bilinear
//!   fields, all integrated with 2 × 2 Gauss points.
//! - **Transverse shear, triangle (MITC3).** The covariant shear strains are tied at the three
//!   mid-sides: ẽ_rt = e_rt⁽¹⁾ + c s, ẽ_st = e_st⁽²⁾ − c r with c = e_rt⁽³⁾ − e_rt⁽¹⁾ − e_st⁽³⁾ +
//!   e_st⁽²⁾, tying points (½, 0), (0, ½) and (½, ½), which keeps the tangential shear strain of
//!   each edge constant along it (P.-S. Lee, K.-J. Bathe, *Development of MITC isotropic
//!   triangular shell finite elements*, Computers & Structures 82(11–13):945–962, 2004). The
//!   membrane is the constant-strain triangle.
//! - **Drilling rotation.** The rotation about the normal has no stiffness in shell theory; it
//!   is tied to the membrane's in-plane rotation ω = ½ (v,x − u,y) by the penalty
//!   ∫ γ t (θ_z − ω)² dA of the variational formulation of T. J. R. Hughes, F. Brezzi, *On drilling
//!   degrees of freedom*, CMAME 72(1):105–121, 1989, with γ = G/100. Hughes and Brezzi take
//!   γ = G with a drilling-enhanced (Allman-type) membrane; on the plain bilinear membrane the
//!   in-plane rotation of a parallelogram is linear, which θ_z interpolates exactly, so the penalty
//!   does not lock, and the smaller γ keeps distorted elements free of it too. Being a function of
//!   θ_z − ω it leaves rigid motions free. Scaled with G t like the membrane (not with the bending
//!   rigidity), it ties each node's rotation about the surface normal to the membrane as the mesh
//!   is refined, so curved shells modelled with facets converge steadily: the Scordelis–Lo and
//!   pinched-cylinder benchmarks change by less than 0.5 % for γ from G/1000 to G, whereas a
//!   penalty that is a fixed fraction of the bending stiffness lets that rotation go soft on fine
//!   meshes. The penalty has a limit on twisted surfaces: with twist rate τ it adds (t τ)² /
//!   (6 (1 − ν) γ/G) to the plate-bending compliance at any mesh (3.75 % on the MacNeal–Harder
//!   twisted beam, t τ = 0.042), and a larger γ locks coarse doubly curved meshes (issue #1077).
//! - **Mass.** Consistent: ρ t on the translations, ρ (t³/12 + t e²) on the rotations and
//!   ρ t e coupling translations and bending rotations when the reference surface is offset. The
//!   drilling rotation gets the same rotary inertia as the bending ones (shell theory gives it
//!   none; it is tiny next to the in-plane inertia of the translations and keeps the mass matrix
//!   positive definite, as the frequency solver's Lanczos iteration needs). Lumped: the diagonal
//!   scaled to the element's mass (Hinton, Rock & Zienkiewicz 1976), the rotary inertia
//!   isotropic about the node so the lumped matrix stays diagonal in global axes.
//! - **Stresses.** Section forces and the stresses at the bottom, middle and top of the section
//!   at the integration points, extrapolated bilinearly to the nodes (quadrilateral) or taken at
//!   the nodes (triangle, constant membrane and bending fields). Transverse shear stresses are
//!   reported at the mid-surface as the peak of the parabolic distribution, 3/2 Q/t.
//! - **Explicit shells ([`ExplicitShell`]).** For explicit central-difference dynamics, `Quad4`
//!   uses the one-point Belytschko–Lin–Tsay formulation (T. Belytschko, J. I. Lin, C.-S. Tsay,
//!   *Explicit algorithms for the nonlinear dynamics of shells*, CMAME 42(2):225–251, 1984) with
//!   warped-quadrilateral rigid links (T. Belytschko, B. L. Wong, H.-Y. Chiang, *Advances in
//!   one-point quadrature shell elements*, CMAME 96(1):93–107, 1992), orthogonal hourglass control
//!   (D. P. Flanagan, T. Belytschko, *A uniform strain hexahedron and quadrilateral with
//!   orthogonal hourglass control*, IJNME 17(5):679–706, 1981; T. Belytschko, C.-S. Tsay, *A
//!   stabilization procedure for the quadrilateral plate element with one-point quadrature*,
//!   IJNME 19(3):405–419, 1983, §3; Belytschko, Lin & Tsay 1984, §4) on the membrane, warping `w`,
//!   and bending modes, and Hughes–Brezzi (1989) drilling stabilization; `Tri3` uses the full
//!   MITC3 assumed transverse shear (Lee & Bathe 2004) with Hughes–Brezzi drilling. Through-thickness
//!   integration uses 1–15 Gauss–Legendre stations. Nodal rotary inertia is scaled with
//!   `max(t²/12 + e², A/12)` so thin shells remain governed by the in-plane element length rather
//!   than thickness (Belytschko, Lin & Tsay 1984, §3, pp. 233–235; T. J. R. Hughes, M. Cohen,
//!   M. Haroun, *Reduced and selective integration techniques in the finite element analysis of
//!   plates*, Nuclear Engineering and Design 46(1):203–222, 1978; T. Belytschko, W. K. Liu,
//!   B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd ed.,
//!   Wiley, 2014, §8.5, pp. 488–503). The stable time increment bound accounts for membrane,
//!   bending, transverse shear, drilling, and both stiffness and viscous hourglass stabilization
//!   via the lagged-damping central-difference criterion `Δt ≤ (2/ω)(√(1 + ξ²) − ξ)`
//!   (Belytschko, Liu, Moran & Elkhodary 2014, §6.3, pp. 333–344).
//! - **Explicit shells with a rate-form material** (plasticity). Each station through the
//!   thickness takes its own strain increment Δε + z Δκ in the element's frame and returns its
//!   plane stress ([`StationLaw`]); N = Σ w σ and M = Σ w z σ (Belytschko, Lin & Tsay 1984). The
//!   increments are the change of the nodal coordinates and rotations in the element's frame on
//!   the geometry halfway through the increment, so a rigid motion strains nothing and a stretch
//!   accumulates to its logarithm. The thickness follows the mean strain through it (T. J. R.
//!   Hughes, E. Carnoy, *Nonlinear finite element shell formulation accounting for large membrane
//!   strains*, CMAME 39(1):69–82, 1983). Transverse shear, drilling and hourglass control keep
//!   their elastic form on the undeformed thickness.

use fieldcraft_model::{Elastic, ElementKind, Hourglass, HourglassKind};

use crate::dense::Matrix;
use crate::dof::{DofSet, ElementDofs};
use crate::frame::{
    Axes, cross, dot, norm, rotate_matrix, rotate_to_global, rotate_to_local, sub, tensor_to_global, to_global, to_local, translation, unit,
};
use crate::quadrature::{Rule, legendre};
use crate::rotation::{self, Mat3};
use crate::{Error, Result};

/// Transverse shear correction factor of a homogeneous section.
pub const SHEAR_CORRECTION: f64 = 5.0 / 6.0;

/// The drilling penalty γ as a fraction of the shear modulus.
pub const DRILLING: f64 = 1e-2;

/// Degrees of freedom per shell node: translations along local (or global) x, y, z, then
/// rotations about them.
pub const NODE_DOFS: usize = 6;

/// A shell section with an isotropic material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShellSection {
    pub thickness: f64,
    /// The mid-surface's position along the element normal from the nodes (the reference
    /// surface): −offset · thickness.
    pub eccentricity: f64,
    pub young: f64,
    pub poisson: f64,
}

impl ShellSection {
    /// A section of the model's thickness and offset (a fraction of the thickness, 0.5 puts the
    /// nodes on the side the normal points to).
    pub fn new(thickness: f64, offset: f64, elastic: &Elastic) -> Result<ShellSection> {
        let (young, poisson) = crate::material::isotropic_constants(elastic, "shell")?;
        if !(thickness > 0.0 && thickness.is_finite() && offset.abs() <= 0.5) {
            return Err(Error::Invalid(format!(
                "a shell section needs a positive thickness and an offset in −0.5..=0.5, got {thickness} and {offset}"
            )));
        }
        Ok(ShellSection { thickness, eccentricity: -offset * thickness, young, poisson })
    }

    /// The plane stress matrix Q.
    pub(crate) fn plane_stress(&self) -> [[f64; 3]; 3] {
        let (e, nu) = (self.young, self.poisson);
        let c = e / (1.0 - nu * nu);
        [[c, c * nu, 0.0], [c * nu, c, 0.0], [0.0, 0.0, c * (1.0 - nu) / 2.0]]
    }

    /// The membrane–bending stiffness [[A, B], [B, D]], 6 × 6.
    fn abd(&self) -> [[f64; 6]; 6] {
        let q = self.plane_stress();
        let (t, e) = (self.thickness, self.eccentricity);
        let (a, b, d) = (t, t * e, t * t * t / 12.0 + t * e * e);
        let mut out = [[0.0; 6]; 6];
        for i in 0..3 {
            for j in 0..3 {
                out[i][j] = a * q[i][j];
                out[i][j + 3] = b * q[i][j];
                out[i + 3][j] = b * q[i][j];
                out[i + 3][j + 3] = d * q[i][j];
            }
        }
        out
    }

    pub fn shear_modulus(&self) -> f64 {
        self.young / (2.0 * (1.0 + self.poisson))
    }

    /// The transverse shear stiffness k G t.
    pub(crate) fn shear(&self) -> f64 {
        SHEAR_CORRECTION * self.shear_modulus() * self.thickness
    }
}

/// Section forces and stresses of a shell element, per node in the element's node order.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ShellStress {
    /// The element's local axes: e₁, e₂ in its plane, e₃ its normal (the right-hand normal of
    /// the node order).
    pub axes: Axes,
    /// N_x, N_y, N_xy, M_x, M_y, M_xy, Q_x, Q_y in the local axes, per unit length, about the
    /// reference surface.
    pub forces: Vec<[f64; 8]>,
    /// Stress (global xx, yy, zz, xy, xz, yz) at the bottom (−e₃ side), the middle and the top
    /// (+e₃ side) of the section.
    pub bottom: Vec<[f64; 6]>,
    pub middle: Vec<[f64; 6]>,
    pub top: Vec<[f64; 6]>,
}

/// The shape functions of the element's corners at (r, s) and their derivatives along r and s.
fn shape(kind: ElementKind, r: f64, s: f64) -> ([f64; 4], [[f64; 2]; 4]) {
    if kind == ElementKind::Tri3 {
        ([1.0 - r - s, r, s, 0.0], [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])
    } else {
        let c = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let mut n = [0.0; 4];
        let mut d = [[0.0; 2]; 4];
        for (i, ci) in c.iter().enumerate() {
            n[i] = 0.25 * (1.0 + ci[0] * r) * (1.0 + ci[1] * s);
            d[i] = [0.25 * ci[0] * (1.0 + ci[1] * s), 0.25 * ci[1] * (1.0 + ci[0] * r)];
        }
        (n, d)
    }
}

/// The map's Jacobian at a point: J = [[x,r, y,r], [x,s, y,s]], its inverse and determinant.
struct Map {
    n: [f64; 4],
    /// ∂Nᵢ/∂r, ∂Nᵢ/∂s.
    dn: [[f64; 2]; 4],
    /// ∂Nᵢ/∂x, ∂Nᵢ/∂y.
    dx: [[f64; 2]; 4],
    j: [[f64; 2]; 2],
    inv: [[f64; 2]; 2],
    det: f64,
}

/// Most degrees of freedom of a shell element (quad4).
const MAX_DOFS: usize = 4 * NODE_DOFS;

/// A row of a strain operator over the element's local degrees of freedom (zero past them).
type Row = [f64; MAX_DOFS];

/// The covariant shear rows at the element's tying points, which depend on its geometry only:
/// quad4 e_rt at (0, 1), (0, −1) and e_st at (1, 0), (−1, 0); tri3 e_rt⁽¹⁾, e_st⁽²⁾ and the
/// combination c.
struct Tying([Row; 4]);

/// A flat shell element.
#[derive(Debug, Clone)]
pub struct Shell {
    kind: ElementKind,
    nodes: usize,
    axes: Axes,
    /// The nodes in the element plane (local x, y).
    local: [[f64; 2]; 4],
    section: ShellSection,
    area: f64,
    /// The nodes' offsets from the mean plane along e₃ (a quadrilateral's are h, −h, h, −h; a triangle's are zero).
    offsets: [f64; 4],
}

/// Compute the local corotational frame `(axes, local_xy, offsets, max_radius)` for a
/// 3-node triangle or 4-node quadrilateral shell, checking convexity and non-degeneracy.
fn frame_geometry(kind: ElementKind, nodes: usize, xyz: &[[f64; 3]]) -> Result<(Axes, [[f64; 2]; 4], [f64; 4], f64)> {
    let degenerate = || Error::Degenerate(format!("a {} shell element is degenerate (zero area, inverted or not convex)", kind.name()));
    let p = |i: usize| xyz.get(i).copied().unwrap_or_default();
    let (normal, along) = if nodes == 3 {
        (cross(sub(p(1), p(0)), sub(p(2), p(0))), sub(p(1), p(0)))
    } else {
        let along = sub([0, 1, 2].map(|k| p(1)[k] + p(2)[k]), [0, 1, 2].map(|k| p(0)[k] + p(3)[k]));
        (cross(sub(p(2), p(0)), sub(p(3), p(1))), along)
    };
    let e3 = unit(normal).ok_or_else(degenerate)?;
    let e1 = unit(sub(along, e3.map(|c| c * dot(along, e3)))).ok_or_else(degenerate)?;
    let e2 = cross(e3, e1);
    let axes = [e1, e2, e3];
    let mut centre = [0.0; 3];
    for x in xyz {
        for k in 0..3 {
            centre[k] += x[k] / nodes as f64;
        }
    }
    let mut local = [[0.0; 2]; 4];
    let mut size = 0.0f64;
    for (l, x) in local.iter_mut().zip(xyz) {
        let d = sub(*x, centre);
        *l = [dot(d, e1), dot(d, e2)];
        size = size.max(norm(d));
    }
    // Corners turn left (counter-clockwise about e₃) by a margin: positive area, convex.
    for i in 0..nodes {
        let (a, b, c) = (local[(i + nodes - 1) % nodes], local[i], local[(i + 1) % nodes]);
        let turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
        if !(turn > 1e-10 * size * size) {
            return Err(degenerate());
        }
    }
    // A quadrilateral's nodes lie h, −h, h, −h off its mean plane (e₃ is normal to both diagonals); a triangle is flat.
    let h = if nodes == 4 { 0.25 * dot(sub([0, 1, 2].map(|k| p(0)[k] + p(2)[k]), [0, 1, 2].map(|k| p(1)[k] + p(3)[k])), e3) } else { 0.0 };
    Ok((axes, local, [h, -h, h, -h], size))
}

impl Shell {
    pub fn new(kind: ElementKind, xyz: &[[f64; 3]], section: ShellSection) -> Result<Shell> {
        let nodes = match kind {
            ElementKind::Tri3 => 3,
            ElementKind::Quad4 => 4,
            ElementKind::Tri6 | ElementKind::Quad8 => {
                return Err(Error::NotSupported(format!(
                    "{} shells (the solver has quad4 and tri3 shells so far; curved quadratic shells are #888)",
                    kind.name()
                )));
            }
            _ => return Err(Error::Invalid(format!("{} is not a shell element", kind.name()))),
        };
        if xyz.len() != nodes {
            return Err(Error::Invalid(format!("a {} element has {nodes} nodes, got {}", kind.name(), xyz.len())));
        }
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        let (axes, local, offsets, size) = frame_geometry(kind, nodes, xyz)?;
        let warp = offsets[0].abs();
        // A strongly warped quadrilateral is not a facet.
        if warp > 0.1 * size {
            return Err(Error::Degenerate(format!(
                "a quad4 shell element is warped by {warp:.3e} out of its plane (more than a tenth of its size); split it into triangles"
            )));
        }
        let mut shell = Shell { kind, nodes, axes, local, section, area: 0.0, offsets };
        shell.area = shell.rule().points().iter().map(|q| shell.map(q.xi[0], q.xi[1]).map_or(0.0, |m| m.det * q.weight)).sum();
        if !(shell.area > 0.0) {
            return Err(Error::Degenerate(format!("a {} shell element is degenerate (zero area, inverted or not convex)", kind.name())));
        }
        Ok(shell)
    }

    pub fn kind(&self) -> ElementKind {
        self.kind
    }

    pub fn nodes_count(&self) -> usize {
        self.nodes
    }

    pub fn section(&self) -> ShellSection {
        self.section
    }

    pub fn axes(&self) -> Axes {
        self.axes
    }

    pub fn area(&self) -> f64 {
        self.area
    }

    /// HRZ-scaled nodal area weights summing to `self.area`.
    pub fn nodal_areas(&self) -> Result<Vec<f64>> {
        let mut diag = vec![0.0; self.nodes];
        let mut sum = 0.0;
        for p in self.rule().points() {
            let m = self.map(p.xi[0], p.xi[1])?;
            for i in 0..self.nodes {
                let v = m.det * p.weight * m.n[i] * m.n[i];
                diag[i] += v;
                sum += v;
            }
        }
        if !(sum > 0.0) {
            return Err(Error::Degenerate("a shell element has no area".into()));
        }
        let scale = self.area / sum;
        Ok(diag.into_iter().map(|d| d * scale).collect())
    }

    /// Lumped translational mass and isotropic rotary inertia per node `(m_t, m_r)` for explicit
    /// time integration: `m_t = ρ t a_i`, and `m_r = ρ t max(t²/12 + e², A/12) a_i`.
    ///
    /// Scaling the squared radius of gyration by `A/12` prevents thin-shell rotational and
    /// transverse-shear frequencies from shrinking the explicit CFL increment below the in-plane
    /// membrane bound (T. Belytschko, J. I. Lin, C.-S. Tsay, *Explicit algorithms for the
    /// nonlinear dynamics of shells*, CMAME 42(2):225–251, 1984, §3; T. J. R. Hughes, M. Cohen,
    /// M. Haroun, *Reduced and selective integration techniques in the finite element analysis of
    /// plates*, Nuclear Engineering and Design 46(1):203–222, 1978; T. Belytschko, W. K. Liu,
    /// B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd ed.,
    /// Wiley, 2014, §8.5).
    pub fn lumped_mass_components(&self, density: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        let (t, e) = (self.section.thickness, self.section.eccentricity);
        let areas = self.nodal_areas()?;
        let r2 = (t * t / 12.0 + e * e).max(self.area / 12.0);
        let trans = areas.iter().map(|&a| density * t * a).collect();
        let rot = areas.iter().map(|&a| density * t * r2 * a).collect();
        Ok((trans, rot))
    }

    /// The element's unknowns: three translations and three rotations per node.
    pub fn dofs(&self) -> ElementDofs {
        ElementDofs::new(DofSet::STRUCTURAL)
    }

    /// The size of the element's matrices.
    fn size(&self) -> usize {
        NODE_DOFS * self.nodes
    }

    fn rule(&self) -> Rule {
        if self.kind == ElementKind::Tri3 { Rule::TriConical(2) } else { Rule::Quad(2) }
    }

    fn map(&self, r: f64, s: f64) -> Result<Map> {
        let (n, d) = shape(self.kind, r, s);
        let mut j = [[0.0; 2]; 2];
        for (di, x) in d.iter().zip(&self.local).take(self.nodes) {
            for a in 0..2 {
                for b in 0..2 {
                    j[a][b] += di[a] * x[b];
                }
            }
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !(det > 0.0 && det.is_finite()) {
            return Err(Error::Degenerate(format!("a {} shell element is inverted or degenerate", self.kind.name())));
        }
        let inv = [[j[1][1] / det, -j[0][1] / det], [-j[1][0] / det, j[0][0] / det]];
        let mut dx = [[0.0; 2]; 4];
        for (g, di) in dx.iter_mut().zip(&d) {
            g[0] = inv[0][0] * di[0] + inv[0][1] * di[1];
            g[1] = inv[1][0] * di[0] + inv[1][1] * di[1];
        }
        Ok(Map { n, dn: d, dx, j, inv, det })
    }

    /// The covariant transverse shear strain e_rt (`along` 0) or e_st (`along` 1) of the
    /// displacement interpolation at (r, s): w,r + θ_y x,r − θ_x y,r (and with s).
    fn covariant(&self, r: f64, s: f64, along: usize) -> Result<Row> {
        let m = self.map(r, s)?;
        let (xr, yr) = (m.j[along][0], m.j[along][1]);
        let mut row = [0.0; MAX_DOFS];
        for i in 0..self.nodes {
            row[6 * i + 2] = m.dn[i][along];
            row[6 * i + 4] = m.n[i] * xr;
            row[6 * i + 3] = -m.n[i] * yr;
        }
        Ok(row)
    }

    fn tying(&self) -> Result<Tying> {
        if self.kind == ElementKind::Tri3 {
            let e1 = self.covariant(0.5, 0.0, 0)?;
            let e2 = self.covariant(0.0, 0.5, 1)?;
            let e3r = self.covariant(0.5, 0.5, 0)?;
            let e3s = self.covariant(0.5, 0.5, 1)?;
            let c: Row = std::array::from_fn(|k| e3r[k] - e1[k] - e3s[k] + e2[k]);
            Ok(Tying([e1, e2, c, [0.0; MAX_DOFS]]))
        } else {
            Ok(Tying([self.covariant(0.0, 1.0, 0)?, self.covariant(0.0, -1.0, 0)?, self.covariant(1.0, 0.0, 1)?, self.covariant(-1.0, 0.0, 1)?]))
        }
    }

    /// The assumed covariant shear strains (ẽ_rt, ẽ_st) at (r, s).
    fn assumed_shear(&self, tying: &Tying, r: f64, s: f64) -> [Row; 2] {
        let lerp = |a: &Row, wa: f64, b: &Row, wb: f64| -> Row { std::array::from_fn(|k| wa * a[k] + wb * b[k]) };
        let [t0, t1, t2, t3] = &tying.0;
        if self.kind == ElementKind::Tri3 {
            [lerp(t0, 1.0, t2, s), lerp(t1, 1.0, t2, -r)]
        } else {
            [lerp(t0, 0.5 * (1.0 + s), t1, 0.5 * (1.0 - s)), lerp(t2, 0.5 * (1.0 + r), t3, 0.5 * (1.0 - r))]
        }
    }

    /// The generalized strain operator at (r, s): membrane strains, curvatures, transverse shear
    /// strains (8 rows) and the drilling row θ_z − ω, with the map. The rows act on the nodes' degrees of freedom
    /// through the rigid links from the nodes to the mean plane.
    fn operator(&self, tying: &Tying, r: f64, s: f64) -> Result<([Row; 9], Map)> {
        let m = self.map(r, s)?;
        let mut b = [[0.0; MAX_DOFS]; 9];
        for i in 0..self.nodes {
            let [gx, gy] = m.dx[i];
            let (u, v, tx, ty, tz) = (6 * i, 6 * i + 1, 6 * i + 3, 6 * i + 4, 6 * i + 5);
            b[0][u] = gx;
            b[1][v] = gy;
            b[2][u] = gy;
            b[2][v] = gx;
            b[3][ty] = gx;
            b[4][tx] = -gy;
            b[5][ty] = gy;
            b[5][tx] = -gx;
            b[8][tz] = m.n[i];
            b[8][u] = 0.5 * gy;
            b[8][v] = -0.5 * gx;
        }
        let [ert, est] = self.assumed_shear(tying, r, s);
        for k in 0..MAX_DOFS {
            b[6][k] = m.inv[0][0] * ert[k] + m.inv[0][1] * est[k];
            b[7][k] = m.inv[1][0] * ert[k] + m.inv[1][1] * est[k];
        }
        // Rigid links from the nodes to the mean plane: the corner under node i moves by u − hᵢ θ_y, v + hᵢ θ_x.
        for row in &mut b {
            for (i, h) in self.offsets.iter().enumerate().take(self.nodes) {
                row[6 * i + 4] -= h * row[6 * i];
                row[6 * i + 3] += h * row[6 * i + 1];
            }
        }
        Ok((b, m))
    }

    /// The stiffness matrix in global axes, 6n × 6n, degrees of freedom node by node.
    pub fn stiffness(&self) -> Result<Matrix> {
        let n = self.size();
        let abd = self.section.abd();
        let ks = self.section.shear();
        let drill = DRILLING * self.section.shear_modulus() * self.section.thickness;
        let tying = self.tying()?;
        let mut k = Matrix::zeros(n);
        for p in self.rule().points() {
            let (b, m) = self.operator(&tying, p.xi[0], p.xi[1])?;
            let w = m.det * p.weight;
            // C B for the membrane–bending rows.
            let cb: [Row; 6] = std::array::from_fn(|a| std::array::from_fn(|c| (0..6).map(|d| abd[a][d] * b[d][c]).sum()));
            for i in 0..n {
                for j in i..n {
                    let mut v: f64 = (0..6).map(|a| b[a][i] * cb[a][j]).sum();
                    v += ks * (b[6][i] * b[6][j] + b[7][i] * b[7][j]);
                    v += drill * b[8][i] * b[8][j];
                    if v != 0.0 {
                        k.add(i, j, w * v);
                        if i != j {
                            k.add(j, i, w * v);
                        }
                    }
                }
            }
        }
        Ok(rotate_matrix(&k, &self.axes))
    }

    /// The initial-stress (geometric) stiffness in global axes, 6n × 6n, for the membrane
    /// forces of a preload given per node as [`ShellStress::forces`] reports them (N_x, N_y,
    /// N_xy first, in the element's axes):
    /// K_σ = ∫ Σ_c (∇u_c)ᵀ [[N_x, N_xy], [N_xy, N_y]] ∇u_c dA over the translations c = u, v, w
    /// of the reference surface, interpolated by the corner functions as the element's own
    /// displacements are (R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and
    /// Applications of Finite Element Analysis*, 4th ed., Wiley 2002, ch. 18, stress stiffness
    /// of plates and shells; K.-J. Bathe, *Finite Element Procedures*, 2nd ed., 2014, §6.8.2
    /// for its use in linear buckling). It is the solids' ∫ (∇Nₐ · σ ∇N_b) I dV
    /// integrated through a thin section under a plane membrane stress; the bending moments'
    /// share, of order t² against the membrane's, and the drilling rotation have none. The
    /// forces are interpolated to the integration points by the corner functions, which gives
    /// back the integration-point values a quadrilateral's bilinear extrapolation started from.
    pub fn geometric_stiffness(&self, forces: &[[f64; 8]]) -> Result<Matrix> {
        if forces.len() != self.nodes {
            return Err(Error::Invalid(format!("{} section forces for a shell element with {} nodes", forces.len(), self.nodes)));
        }
        if forces.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Invalid("section forces must be finite".into()));
        }
        let n = self.size();
        let mut k = Matrix::zeros(n);
        for p in self.rule().points() {
            let m = self.map(p.xi[0], p.xi[1])?;
            let w = m.det * p.weight;
            let at = |c: usize| -> f64 { m.n.iter().zip(forces).map(|(ni, f)| ni * f[c]).sum() };
            let membrane = [[at(0), at(2)], [at(2), at(1)]];
            for c in 0..3 {
                // ∂u_c/∂x and ∂u_c/∂y, through the rigid links from the nodes to the mean plane.
                let mut g = [[0.0; MAX_DOFS]; 2];
                for (a, row) in g.iter_mut().enumerate() {
                    for i in 0..self.nodes {
                        row[6 * i + c] = m.dx[i][a];
                    }
                    for (i, h) in self.offsets.iter().enumerate().take(self.nodes) {
                        row[6 * i + 4] -= h * row[6 * i];
                        row[6 * i + 3] += h * row[6 * i + 1];
                    }
                }
                for i in 0..n {
                    for j in 0..n {
                        let v: f64 = (0..2).flat_map(|a| (0..2).map(move |b| (a, b))).map(|(a, b)| g[a][i] * membrane[a][b] * g[b][j]).sum();
                        if v != 0.0 {
                            k.add(i, j, w * v);
                        }
                    }
                }
            }
        }
        Ok(rotate_matrix(&k, &self.axes))
    }

    /// The consistent mass matrix in global axes, 6n × 6n.
    pub fn mass(&self, density: f64) -> Result<Matrix> {
        Ok(rotate_matrix(&self.local_mass(density)?, &self.axes))
    }

    /// The consistent mass matrix in the element's axes.
    fn local_mass(&self, density: f64) -> Result<Matrix> {
        let (t, e) = (self.section.thickness, self.section.eccentricity);
        let (m0, m1, m2) = (density * t, density * t * e, density * (t * t * t / 12.0 + t * e * e));
        let mut mm = Matrix::zeros(self.size());
        for p in self.rule().points() {
            let m = self.map(p.xi[0], p.xi[1])?;
            let w = m.det * p.weight;
            for i in 0..self.nodes {
                for j in 0..self.nodes {
                    let nn = w * m.n[i] * m.n[j];
                    for c in 0..3 {
                        mm.add(6 * i + c, 6 * j + c, m0 * nn);
                    }
                    for c in 3..6 {
                        mm.add(6 * i + c, 6 * j + c, m2 * nn);
                    }
                    if m1 != 0.0 {
                        // u θ_y and −v θ_x, both ways.
                        mm.add(6 * i, 6 * j + 4, m1 * nn);
                        mm.add(6 * i + 4, 6 * j, m1 * nn);
                        mm.add(6 * i + 1, 6 * j + 3, -m1 * nn);
                        mm.add(6 * i + 3, 6 * j + 1, -m1 * nn);
                    }
                }
            }
        }
        Ok(mm)
    }

    /// The lumped mass per degree of freedom (the same in local and global axes).
    pub fn lumped_mass(&self, density: f64) -> Result<Vec<f64>> {
        let (t, e) = (self.section.thickness, self.section.eccentricity);
        let mut diag = vec![0.0; self.size()];
        let mut sum = 0.0;
        for p in self.rule().points() {
            let m = self.map(p.xi[0], p.xi[1])?;
            for i in 0..self.nodes {
                let v = m.det * p.weight * m.n[i] * m.n[i];
                diag[6 * i] += v;
                sum += v;
            }
        }
        if !(sum > 0.0) {
            return Err(Error::Degenerate("a shell element has no area".into()));
        }
        let scale = self.area / sum;
        let (m0, m2) = (density * t, density * (t * t * t / 12.0 + t * e * e));
        for i in 0..self.nodes {
            let a = diag[6 * i] * scale;
            for c in 0..3 {
                diag[6 * i + c] = m0 * a;
                diag[6 * i + 3 + c] = m2 * a;
            }
        }
        Ok(diag)
    }

    /// Consistent nodal forces and moments (global) of a uniform force per volume b: the
    /// consistent mass of unit density times the uniform nodal translation b.
    pub fn body_force(&self, b: [f64; 3]) -> Result<Vec<f64>> {
        let r = translation(to_local(&self.axes, b), self.nodes);
        Ok(rotate_to_global(&self.local_mass(1.0)?.mul_vec(&r), &self.axes))
    }

    /// Section forces and surface stresses for the element's nodal displacements and rotations
    /// (global, 6 per node).
    pub fn stresses(&self, u: &[f64]) -> Result<ShellStress> {
        if u.len() != self.size() {
            return Err(Error::Invalid(format!("{} values for a shell element with {} degrees of freedom", u.len(), self.size())));
        }
        let ul = rotate_to_local(u, &self.axes);
        let tying = self.tying()?;
        let strains = |r: f64, s: f64| -> Result<[f64; 8]> {
            let (b, _) = self.operator(&tying, r, s)?;
            Ok(std::array::from_fn(|a| b[a].iter().zip(&ul).map(|(x, y)| x * y).sum()))
        };
        let nodal: Vec<[f64; 8]> = if self.kind == ElementKind::Tri3 {
            [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]].iter().map(|c| strains(c[0], c[1])).collect::<Result<_>>()?
        } else {
            // 2 × 2 Gauss values, extrapolated with the bilinear functions of the points.
            let g = 1.0 / 3f64.sqrt();
            let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
            let at: Vec<[f64; 8]> = corners.iter().map(|c| strains(c[0] * g, c[1] * g)).collect::<Result<_>>()?;
            corners
                .iter()
                .map(|c| {
                    let (n, _) = shape(ElementKind::Quad4, c[0] / g, c[1] / g);
                    std::array::from_fn(|k| n.iter().zip(&at).map(|(w, v)| w * v[k]).sum())
                })
                .collect()
        };
        let abd = self.section.abd();
        let q = self.section.plane_stress();
        let ks = self.section.shear();
        let (t, e) = (self.section.thickness, self.section.eccentricity);
        let mut out = ShellStress { axes: self.axes, forces: Vec::new(), bottom: Vec::new(), middle: Vec::new(), top: Vec::new() };
        for g in &nodal {
            let mut f = [0.0; 8];
            for a in 0..6 {
                f[a] = (0..6).map(|b| abd[a][b] * g[b]).sum();
            }
            f[6] = ks * g[6];
            f[7] = ks * g[7];
            out.forces.push(f);
            let at = |z: f64, shear: f64| {
                let strain = [g[0] + z * g[3], g[1] + z * g[4], g[2] + z * g[5]];
                let s: [f64; 3] = std::array::from_fn(|a| (0..3).map(|b| q[a][b] * strain[b]).sum());
                let (txz, tyz) = (shear * f[6] / t, shear * f[7] / t);
                tensor_to_global(&self.axes, [[s[0], s[2], txz], [s[2], s[1], tyz], [txz, tyz, 0.0]])
            };
            out.bottom.push(at(e - t / 2.0, 0.0));
            out.middle.push(at(e, 1.5));
            out.top.push(at(e + t / 2.0, 0.0));
        }
        Ok(out)
    }
}

/// Output of one explicit shell evaluation (internal nodal forces/moments, hourglass stabilization,
/// section resultants and surface stresses, and stable critical time increment).
#[derive(Debug, Clone)]
pub struct ExplicitShellResponse {
    pub global_forces: [f64; MAX_DOFS],
    pub hourglass_forces: [f64; MAX_DOFS],
    pub shell_stress: ShellStress,
    pub top_stress: [f64; 6],
    pub top_strain: [f64; 6],
    pub thickness_stresses: [[f64; 3]; fieldcraft_model::sections::MAX_SHELL_POINTS as usize],
    pub critical_increment: f64,
    /// With a rate-form material, the work of the transverse shear forces and the drilling moments since the last evaluation.
    pub elastic_work: f64,
}

/// Geometry data on one element configuration (reference or deformed) for explicit shell forces.
#[derive(Debug, Clone)]
struct ExplicitFrame {
    kind: ElementKind,
    nodes: usize,
    axes: Axes,
    offsets: [f64; 4],
    area: f64,
    bx: [f64; 4],
    by: [f64; 4],
    gamma: [f64; 4],
    /// `(weight, row)` at quadrature points for drilling `θ_z − ω` in mean-plane local DOFs.
    drill: Vec<(f64, Row)>,
    /// For `Tri3`: `(weight, row_xz, row_yz)` at the 3 symmetric Gauss points for MITC3 shear.
    tri_shear: Vec<(f64, Row, Row)>,
}

/// The stress a station through the thickness of an [`ExplicitShell`] takes over an increment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// σ_x, σ_y, σ_xy in the element's frame.
    pub stress: [f64; 3],
    /// The increment of the strain through the thickness that keeps σ_z = 0.
    pub normal_strain: f64,
    /// Whether the station still carries stress.
    pub intact: bool,
}

/// The material of a shell's stations: given the station (counted from the −e₃ side), the
/// volume it stands for, its strain increment (ε_x, ε_y, γ_xy in the element's frame) and the
/// in-plane spin increment of the element's frame (the skew part W of the displacement gradient,
/// zero unless `finite`: the stored stress turns with it, as a solid's does), its [`Station`].
/// Called once per station and evaluation, in order.
pub type StationLaw<'a> = dyn FnMut(usize, f64, [f64; 3], [[f64; 3]; 3]) -> Result<Station> + 'a;

/// What an [`ExplicitShell`] with a rate-form material carries from one evaluation to the next.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionHistory {
    /// Nodal displacements and rotations in the element's frame at the last evaluation.
    moved: [[f64; 3]; 4],
    turned: [[f64; 3]; 4],
    /// The thickness over the undeformed one (1 in small displacement).
    pub stretch: f64,
    /// The accumulated mechanical strain ε_x, ε_y, γ_xy, ε_z of the last station (+e₃ side).
    strain: [f64; 4],
    /// The force and the strain of each part with a stiffness of its own: transverse shear, then drilling.
    elastic: [[f64; 2]; ELASTIC_PARTS],
    /// The thermal strain at the last evaluation.
    thermal: f64,
}

impl SectionHistory {
    /// The thermal strain at the last evaluation.
    pub fn thermal(&self) -> f64 {
        self.thermal
    }
}

impl Default for SectionHistory {
    fn default() -> SectionHistory {
        SectionHistory {
            moved: [[0.0; 3]; 4],
            turned: [[0.0; 3]; 4],
            stretch: 1.0,
            strain: [0.0; 4],
            thermal: 0.0,
            elastic: [[0.0; 2]; ELASTIC_PARTS],
        }
    }
}

/// Most parts of a shell with a stiffness of their own: two shear strains at three points and the drilling at four (`Tri3`).
const ELASTIC_PARTS: usize = 10;

/// The rate-form section of one evaluation: its history and material, and whether the geometry
/// follows the deformation.
struct RateSection<'a, 'b> {
    history: &'a mut SectionHistory,
    law: &'a mut StationLaw<'b>,
    finite: bool,
}

/// Gauss–Legendre thickness integration points `(z_k, w_k)` across `[e − t/2, e + t/2]`.
///
/// Requires at least 2 points so Gauss–Legendre quadrature integrates `z²` (bending stiffness
/// `I_t = t(t²/12 + e²)`) exactly; a single point drops the `t³/12` bending term.
pub fn thickness_points(section: ShellSection, points: u32) -> Result<Vec<(f64, f64)>> {
    if points < 2 {
        return Err(Error::Invalid(format!(
            "explicit shell thickness integration requires at least 2 Gauss points to integrate bending stiffness (got {points})"
        )));
    }
    // The kernel keeps its station stresses in an array of the model's cap: more would be dropped from the resultants.
    if points > fieldcraft_model::sections::MAX_SHELL_POINTS {
        return Err(Error::Invalid(format!(
            "a shell has at most {} integration points through its thickness, got {points}",
            fieldcraft_model::sections::MAX_SHELL_POINTS
        )));
    }
    let gl = legendre(usize::try_from(points).unwrap_or(0))?;
    let (t, e) = (section.thickness, section.eccentricity);
    Ok(gl.iter().map(|&(zeta, w)| (e + 0.5 * t * zeta, 0.5 * t * w)).collect())
}

/// Largest eigenvalue of a 2 × 2 symmetric matrix `[[a, b], [b, c]]`.
fn max_eig2(a: f64, b: f64, c: f64) -> f64 {
    0.5 * (a + c) + (0.25 * (a - c) * (a - c) + b * b).sqrt()
}

/// Effective squared circular frequency `ω_eff²` for central differences with undamped squared
/// frequency `omega2` and mass-weighted damping spectral bound `damp = λ_max(M⁻¹/² C M⁻¹/²)` so
/// `2 / ω_eff = (2 / ω)(√(1 + ξ²) − ξ)` with `ξ = damp / (2 ω)` (Belytschko, Liu, Moran &
/// Elkhodary 2014, §6.3, eq. 6.3.13; reduces to `2 / damp` when `omega2 == 0`).
fn damped_omega2(omega2: f64, damp: f64) -> f64 {
    if damp <= 0.0 {
        return omega2;
    }
    let half_d = 0.5 * damp;
    let w_eff = (omega2 + half_d * half_d).sqrt() + half_d;
    w_eff * w_eff
}

/// 1-point center shape function derivatives `(bx, by)` and area from local plane coordinates.
fn center_derivatives(kind: ElementKind, local: &[[f64; 2]; 4]) -> Result<([f64; 4], [f64; 4], f64)> {
    let err = || Error::Degenerate(format!("a {} shell element is degenerate", kind.name()));
    if kind == ElementKind::Tri3 {
        let area2 = (local[1][0] - local[0][0]) * (local[2][1] - local[0][1]) - (local[2][0] - local[0][0]) * (local[1][1] - local[0][1]);
        if !(area2 > 0.0 && area2.is_finite()) {
            return Err(err());
        }
        let bx = [(local[1][1] - local[2][1]) / area2, (local[2][1] - local[0][1]) / area2, (local[0][1] - local[1][1]) / area2, 0.0];
        let by = [(local[2][0] - local[1][0]) / area2, (local[0][0] - local[2][0]) / area2, (local[1][0] - local[0][0]) / area2, 0.0];
        Ok((bx, by, 0.5 * area2))
    } else {
        let area2 = (local[2][0] - local[0][0]) * (local[3][1] - local[1][1]) - (local[3][0] - local[1][0]) * (local[2][1] - local[0][1]);
        if !(area2 > 0.0 && area2.is_finite()) {
            return Err(err());
        }
        let bx = [
            (local[1][1] - local[3][1]) / area2,
            (local[2][1] - local[0][1]) / area2,
            (local[3][1] - local[1][1]) / area2,
            (local[0][1] - local[2][1]) / area2,
        ];
        let by = [
            (local[3][0] - local[1][0]) / area2,
            (local[0][0] - local[2][0]) / area2,
            (local[1][0] - local[3][0]) / area2,
            (local[2][0] - local[0][0]) / area2,
        ];
        Ok((bx, by, 0.5 * area2))
    }
}

fn build_explicit_frame(
    kind: ElementKind,
    nodes: usize,
    axes: Axes,
    local: [[f64; 2]; 4],
    offsets: [f64; 4],
    section: ShellSection,
) -> Result<ExplicitFrame> {
    let (bx, by, area) = center_derivatives(kind, &local)?;
    let gamma = if kind == ElementKind::Quad4 {
        const H: [f64; 4] = [1.0, -1.0, 1.0, -1.0];
        let mut hx = [0.0; 2];
        for (hj, x) in H.iter().zip(&local) {
            hx[0] += hj * x[0];
            hx[1] += hj * x[1];
        }
        std::array::from_fn(|k| H[k] - (hx[0] * bx[k] + hx[1] * by[k]))
    } else {
        [0.0; 4]
    };
    let helper = Shell { kind, nodes, axes, local, section, area, offsets };
    let rule = if kind == ElementKind::Tri3 { Rule::Tri3 } else { Rule::Quad(2) };
    let tying = if kind == ElementKind::Tri3 { Some(helper.tying()?) } else { None };
    let mut drill = Vec::new();
    let mut tri_shear = Vec::new();
    for q in rule.points() {
        let m = helper.map(q.xi[0], q.xi[1])?;
        let w = m.det * q.weight;
        let mut drow = [0.0; MAX_DOFS];
        for i in 0..nodes {
            drow[6 * i + 5] = m.n[i];
            drow[6 * i] = 0.5 * m.dx[i][1];
            drow[6 * i + 1] = -0.5 * m.dx[i][0];
        }
        drill.push((w, drow));
        if let Some(t) = &tying {
            let [ert, est] = helper.assumed_shear(t, q.xi[0], q.xi[1]);
            let mut s0 = [0.0; MAX_DOFS];
            let mut s1 = [0.0; MAX_DOFS];
            for k in 0..MAX_DOFS {
                s0[k] = m.inv[0][0] * ert[k] + m.inv[0][1] * est[k];
                s1[k] = m.inv[1][0] * ert[k] + m.inv[1][1] * est[k];
            }
            tri_shear.push((w, s0, s1));
        }
    }
    Ok(ExplicitFrame { kind, nodes, axes, offsets, area, bx, by, gamma, drill, tri_shear })
}

impl ExplicitFrame {
    fn gradient_norm(&self) -> f64 {
        let (mut m00, mut m01, mut m11) = (0.0, 0.0, 0.0);
        for i in 0..self.nodes {
            m00 += self.bx[i] * self.bx[i];
            m01 += self.bx[i] * self.by[i];
            m11 += self.by[i] * self.by[i];
        }
        max_eig2(m00, m01, m11)
    }
}

/// Explicit 3D structural shell element (`Tri3` with MITC3 assumed transverse shear + drilling,
/// `Quad4` Belytschko–Lin–Tsay 1-point element with Flanagan–Belytschko hourglass control,
/// Belytschko–Wong–Chiang warp rigid links, and Hughes–Brezzi drilling stabilization), with
/// Gauss–Legendre thickness integration across `points`.
#[derive(Debug, Clone)]
pub struct ExplicitShell {
    shell: Shell,
    rest: ExplicitFrame,
    thickness_pts: Vec<(f64, f64)>,
    effective_t: f64,
    effective_te: f64,
    effective_it: f64,
}

impl ExplicitShell {
    pub fn new(kind: ElementKind, xyz: &[[f64; 3]], section: ShellSection, points: u32) -> Result<ExplicitShell> {
        let shell = Shell::new(kind, xyz, section)?;
        let rest = build_explicit_frame(shell.kind, shell.nodes, shell.axes, shell.local, shell.offsets, section)?;
        let thickness_pts = thickness_points(section, points)?;
        let effective_t: f64 = thickness_pts.iter().map(|(_, w)| w).sum();
        let effective_te: f64 = thickness_pts.iter().map(|(z, w)| w * z).sum();
        let effective_it: f64 = thickness_pts.iter().map(|(z, w)| w * z * z).sum();
        Ok(ExplicitShell { shell, rest, thickness_pts, effective_t, effective_te, effective_it })
    }

    pub fn shell(&self) -> &Shell {
        &self.shell
    }

    pub fn points_count(&self) -> usize {
        self.thickness_pts.len()
    }

    /// Reference out-of-plane warping (`w`) hourglass stiffness for a `Quad4` shell of area `area`:
    /// the transverse-shear-weighted bending rigidity `κ_s G I_t / A` (for zero offset,
    /// `κ_s G t³ / (12 A)`), following the perturbation warping scaling of T. Belytschko & C.-S.
    /// Tsay (IJNME 19(3):405–419, 1983, §3) and T. Belytschko, J. I. Lin & C.-S. Tsay (CMAME
    /// 42(2):225–251, 1984, §4).
    fn warping_hourglass_ref(&self, area: f64) -> f64 {
        let sec = self.shell.section;
        SHEAR_CORRECTION * sec.shear_modulus() * self.effective_it / area
    }

    /// Hourglass coefficients `(c_m, c_w, c_b)` for a `Quad4` shell on `frame`: viscous damping
    /// coefficients (`HourglassKind::Viscous`) or elastic stiffnesses (`HourglassKind::Stiffness`).
    fn hourglass_coefficients(&self, frame: &ExplicitFrame, rotary: &[f64], density: f64, hourglass: Hourglass) -> (f64, f64, f64) {
        if frame.kind != ElementKind::Quad4 || !(hourglass.coefficient > 0.0) {
            return (0.0, 0.0, 0.0);
        }
        let sec = self.shell.section;
        let (e, nu) = (sec.young, sec.poisson);
        let c_ps2 = e / (density * (1.0 - nu * nu));
        let kappa_hg = hourglass.coefficient;
        let kw_ref = self.warping_hourglass_ref(frame.area);
        match hourglass.kind {
            HourglassKind::Viscous => {
                let c_ps = c_ps2.sqrt();
                let g_norm = frame.gradient_norm();
                let h_size = if g_norm > 0.0 { frame.area / g_norm.sqrt() } else { 0.0 };
                let mr_mean = 0.25 * rotary.iter().take(4).sum::<f64>();
                let cm = 0.25 * kappa_hg * density * c_ps * sec.thickness * h_size;
                let cw = 0.25 * kappa_hg * (kw_ref * sec.thickness * density).sqrt() * h_size;
                let cb = 0.25 * kappa_hg * c_ps * (density * self.effective_it * mr_mean).sqrt();
                (cm, cw, cb)
            }
            HourglassKind::Stiffness => {
                let km = 0.25 * kappa_hg * density * c_ps2 * sec.thickness;
                let kw = 0.25 * kappa_hg * kw_ref;
                let kb = 0.25 * kappa_hg * density * c_ps2 * self.effective_it;
                (km, kw, kb)
            }
        }
    }

    /// Validate and unpack nodal lumped translational masses and isotropic rotary inertias into
    /// fixed 4-node arrays (entries `>= self.shell.nodes` are unused).
    fn check_lumped(&self, mass: &[f64], rotary: &[f64]) -> Result<([f64; 4], [f64; 4])> {
        let nodes = self.shell.nodes;
        if mass.len() < nodes || rotary.len() < nodes {
            return Err(Error::Invalid(format!(
                "shell expects at least {nodes} nodal mass and rotary inertia entries (got {} and {})",
                mass.len(),
                rotary.len()
            )));
        }
        let mut mt = [1.0; 4];
        let mut mr = [1.0; 4];
        let entries = mass.iter().zip(rotary).take(nodes);
        for ((m, r), (mt_i, mr_i)) in entries.zip(mt.iter_mut().zip(mr.iter_mut())) {
            if !(*m > 0.0 && m.is_finite() && *r > 0.0 && r.is_finite()) {
                return Err(Error::Invalid("shell nodal mass and rotary inertia must be finite and positive".into()));
            }
            *mt_i = *m;
            *mr_i = *r;
        }
        Ok((mt, mr))
    }

    /// Upper bound `ω²_eff` on the element's effective squared circular frequency for lumped
    /// translational masses `mass` and isotropic rotary inertias `rotary`, including both stiffness
    /// and viscous hourglass stabilization so `2 / √ω²_eff` is the stable central-difference
    /// increment.
    pub fn critical_frequency_bound(&self, mass: &[f64], rotary: &[f64], density: f64, hourglass: Hourglass) -> Result<f64> {
        let (mt, mr) = self.check_lumped(mass, rotary)?;
        Ok(self.frame_frequency_bound(&self.rest, &mt, &mr, density, hourglass))
    }

    fn frame_frequency_bound(&self, frame: &ExplicitFrame, mass: &[f64; 4], rotary: &[f64; 4], density: f64, hourglass: Hourglass) -> f64 {
        let m_t_min = mass.iter().take(frame.nodes).copied().fold(f64::INFINITY, f64::min);
        let m_r_min = rotary.iter().take(frame.nodes).copied().fold(f64::INFINITY, f64::min);
        let sec = self.shell.section;
        let (e, nu) = (sec.young, sec.poisson);
        let q_max = (e / (1.0 - nu)).max(e / (1.0 + nu));
        let ks = sec.shear();
        let drill_k = DRILLING * sec.shear_modulus() * sec.thickness;
        let g_norm = frame.gradient_norm();
        let a = frame.area;
        let h_max = frame.offsets.iter().take(frame.nodes).fold(0.0f64, |m, h| m.max(h.abs()));

        let inv_m = |dof_idx: usize| -> f64 {
            let node = dof_idx / NODE_DOFS;
            let lumped = if dof_idx % NODE_DOFS < 3 { mass.get(node) } else { rotary.get(node) };
            lumped.map_or(0.0, |m| 1.0 / m)
        };
        let n_dofs = NODE_DOFS * frame.nodes;
        let row_norm = |row: &Row| -> f64 { row.iter().take(n_dofs).enumerate().map(|(k, x)| x * x * inv_m(k)).sum() };

        // Drilling bound (including warp rigid links for Quad4).
        let mut omega_drill2 = 0.0;
        for (w, drow) in &frame.drill {
            let mut r = *drow;
            if h_max > 0.0 {
                for (i, h) in frame.offsets.iter().copied().take(frame.nodes).enumerate() {
                    let (rx, ry) = (r.get(6 * i).copied().unwrap_or(0.0), r.get(6 * i + 1).copied().unwrap_or(0.0));
                    if let Some(slot) = r.get_mut(6 * i + 4) {
                        *slot -= h * rx;
                    }
                    if let Some(slot) = r.get_mut(6 * i + 3) {
                        *slot += h * ry;
                    }
                }
            }
            omega_drill2 += w * drill_k * row_norm(&r);
        }

        // Transverse shear bound.
        let omega_shear2 = if frame.kind == ElementKind::Tri3 {
            let mut s = 0.0;
            for (w, s0, s1) in &frame.tri_shear {
                let g00 = row_norm(s0);
                let g11 = row_norm(s1);
                let g01: f64 = s0.iter().zip(s1.iter()).take(n_dofs).enumerate().map(|(k, (a, b))| a * b * inv_m(k)).sum();
                s += w * ks * max_eig2(g00, g01, g11);
            }
            s
        } else {
            ks * a * (g_norm / m_t_min + 0.25 / m_r_min)
        };

        // Hourglass stiffness or viscous damping bounds for Quad4.
        let (cm, cw, cb) = self.hourglass_coefficients(frame, rotary, density, hourglass);
        let (gram_t, gram_r) = if frame.kind == ElementKind::Quad4 && hourglass.coefficient > 0.0 {
            let gram = |lumped: &[f64; 4]| -> f64 { frame.gamma.iter().zip(lumped).map(|(g, m)| g * g / m).sum() };
            (gram(mass), gram(rotary))
        } else {
            (0.0, 0.0)
        };
        let (omega_hg_mem2, omega_hg_w2, omega_hg_b2, damp_hg_mem, damp_hg_w, damp_hg_b) = match hourglass.kind {
            HourglassKind::Stiffness => (cm * (gram_t + h_max * h_max * gram_r), cw * gram_t, cb * gram_r, 0.0, 0.0, 0.0),
            HourglassKind::Viscous => (0.0, 0.0, 0.0, cm * (gram_t + h_max * h_max * gram_r), cw * gram_t, cb * gram_r),
        };

        if h_max == 0.0 && self.effective_te == 0.0 {
            // Flat, zero-offset shell: in-plane (u, v, θ_z) and out-of-plane (w, θ_x, θ_y) are
            // strictly orthogonal subspaces.
            let omega_mem2 = q_max * self.effective_t * a * g_norm / m_t_min;
            let omega_bend2 = q_max * self.effective_it * a * g_norm / m_r_min;
            let inplane = damped_omega2(omega_mem2 + omega_drill2 + omega_hg_mem2, damp_hg_mem);
            let plate = damped_omega2(omega_bend2 + omega_shear2 + omega_hg_w2.max(omega_hg_b2), damp_hg_w.max(damp_hg_b));
            inplane.max(plate)
        } else {
            let te_abs = self.effective_te.abs();
            let s00 = self.effective_t / m_t_min;
            let s01 = (self.effective_t * h_max + te_abs) / (m_t_min * m_r_min).sqrt();
            let s11 = (self.effective_t * h_max * h_max + 2.0 * te_abs * h_max + self.effective_it) / m_r_min;
            let omega_mb2 = q_max * a * g_norm * max_eig2(s00, s01, s11);
            let undamped = omega_mb2 + omega_shear2 + omega_drill2 + omega_hg_mem2 + omega_hg_w2.max(omega_hg_b2);
            let damp = damp_hg_mem + damp_hg_w.max(damp_hg_b);
            damped_omega2(undamped, damp)
        }
    }

    /// Small-displacement internal forces, hourglass forces, stresses, and critical increment from
    /// global nodal displacements `u` and velocities `v` (6 DOFs per node).
    ///
    /// `thermal` is the thermal strain α ΔT, uniform over the element and through its thickness:
    /// it is taken off the direct strains, and the strain returned is the mechanical one.
    #[allow(clippy::too_many_arguments)]
    pub fn small_forces(
        &self,
        u: &[f64],
        v: &[f64],
        mass: &[f64],
        rotary: &[f64],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
    ) -> Result<ExplicitShellResponse> {
        self.small(u, v, mass, rotary, density, hourglass, thermal, None)
    }

    /// [`ExplicitShell::small_forces`] with the stresses of the rate-form material `law`.
    #[allow(clippy::too_many_arguments)]
    pub fn small_rate_forces(
        &self,
        u: &[f64],
        v: &[f64],
        mass: &[f64],
        rotary: &[f64],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
        history: &mut SectionHistory,
        law: &mut StationLaw<'_>,
    ) -> Result<ExplicitShellResponse> {
        self.small(u, v, mass, rotary, density, hourglass, thermal, Some(RateSection { history, law, finite: false }))
    }

    #[allow(clippy::too_many_arguments)]
    fn small(
        &self,
        u: &[f64],
        v: &[f64],
        mass: &[f64],
        rotary: &[f64],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
        section: Option<RateSection<'_, '_>>,
    ) -> Result<ExplicitShellResponse> {
        let nodes = self.shell.nodes;
        let expected_dofs = NODE_DOFS * nodes;
        if u.len() < expected_dofs || v.len() < expected_dofs {
            return Err(Error::Invalid(format!(
                "shell expects at least {expected_dofs} displacement and velocity entries (got {} and {})",
                u.len(),
                v.len()
            )));
        }
        let (mt, mr) = self.check_lumped(mass, rotary)?;
        let mut u_loc = [[0.0; 3]; 4];
        let mut t_loc = [[0.0; 3]; 4];
        let mut vt_loc = [[0.0; 3]; 4];
        let mut vr_loc = [[0.0; 3]; 4];
        for i in 0..nodes {
            let b = 6 * i;
            let u_at = |k: usize| u.get(b + k).copied().unwrap_or(0.0);
            let v_at = |k: usize| v.get(b + k).copied().unwrap_or(0.0);
            u_loc[i] = to_local(&self.shell.axes, [u_at(0), u_at(1), u_at(2)]);
            t_loc[i] = to_local(&self.shell.axes, [u_at(3), u_at(4), u_at(5)]);
            vt_loc[i] = to_local(&self.shell.axes, [v_at(0), v_at(1), v_at(2)]);
            vr_loc[i] = to_local(&self.shell.axes, [v_at(3), v_at(4), v_at(5)]);
        }
        self.eval_local(&self.rest, &u_loc, &t_loc, &vt_loc, &vr_loc, &mt, &mr, density, hourglass, thermal, section)
    }

    /// Corotational finite-rotation internal forces, hourglass forces, stresses, and critical
    /// increment at deformed nodal positions `x`, nodal orientation triads `triads` in SO(3), and
    /// global velocities `(v_trans, v_rot)`.
    #[allow(clippy::too_many_arguments)]
    pub fn corotational_forces(
        &self,
        x: &[[f64; 3]],
        triads: &[Mat3],
        v_trans: &[[f64; 3]],
        v_rot: &[[f64; 3]],
        mass: &[f64],
        rotary: &[f64],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
    ) -> Result<ExplicitShellResponse> {
        self.corotational(x, triads, v_trans, v_rot, mass, rotary, density, hourglass, thermal, None)
    }

    /// [`ExplicitShell::corotational_forces`] with the stresses of the rate-form material `law`,
    /// for large membrane strains: strain increments on the mid-increment geometry and a
    /// thickness that follows the strain through it (module notes).
    #[allow(clippy::too_many_arguments)]
    pub fn corotational_rate_forces(
        &self,
        x: &[[f64; 3]],
        triads: &[Mat3],
        v_trans: &[[f64; 3]],
        v_rot: &[[f64; 3]],
        mass: &[f64],
        rotary: &[f64],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
        history: &mut SectionHistory,
        law: &mut StationLaw<'_>,
    ) -> Result<ExplicitShellResponse> {
        self.corotational(x, triads, v_trans, v_rot, mass, rotary, density, hourglass, thermal, Some(RateSection { history, law, finite: true }))
    }

    #[allow(clippy::too_many_arguments)]
    fn corotational(
        &self,
        x: &[[f64; 3]],
        triads: &[Mat3],
        v_trans: &[[f64; 3]],
        v_rot: &[[f64; 3]],
        mass: &[f64],
        rotary: &[f64],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
        section: Option<RateSection<'_, '_>>,
    ) -> Result<ExplicitShellResponse> {
        let nodes = self.shell.nodes;
        if triads.len() < nodes || v_trans.len() < nodes || v_rot.len() < nodes {
            return Err(Error::Invalid(format!(
                "shell expects at least {nodes} triads and nodal velocity entries (got {}, {}, {})",
                triads.len(),
                v_trans.len(),
                v_rot.len()
            )));
        }
        let (mt, mr) = self.check_lumped(mass, rotary)?;
        let (axes, local, offsets, _) = frame_geometry(self.shell.kind, nodes, x)?;
        let now = build_explicit_frame(self.shell.kind, nodes, axes, local, offsets, self.shell.section)?;
        let q0 = rotation::transpose(&self.shell.axes);
        let mut u_loc = [[0.0; 3]; 4];
        let mut t_loc = [[0.0; 3]; 4];
        let mut vt_loc = [[0.0; 3]; 4];
        let mut vr_loc = [[0.0; 3]; 4];
        for i in 0..nodes {
            let triad = triads.get(i).copied().unwrap_or(rotation::IDENTITY);
            let vt = v_trans.get(i).copied().unwrap_or([0.0; 3]);
            let vr = v_rot.get(i).copied().unwrap_or([0.0; 3]);
            u_loc[i] = [local[i][0] - self.shell.local[i][0], local[i][1] - self.shell.local[i][1], offsets[i] - self.shell.offsets[i]];
            t_loc[i] = rotation::log_so3(&rotation::mul(&axes, &rotation::mul(&triad, &q0)));
            vt_loc[i] = to_local(&axes, vt);
            vr_loc[i] = to_local(&axes, vr);
        }
        self.eval_local(&now, &u_loc, &t_loc, &vt_loc, &vr_loc, &mt, &mr, density, hourglass, thermal, section)
    }

    /// The membrane strain and curvature increments (ε_x, ε_y, γ_xy; κ_x, κ_y, κ_xy) since the
    /// last evaluation, on the geometry halfway between the two when `finite` and on the
    /// undeformed one otherwise. Both displacements and rotations are in the element's frame, so
    /// a rigid motion strains nothing.
    fn strain_increment(
        &self,
        history: &mut SectionHistory,
        u_loc: &[[f64; 3]; 4],
        t_loc: &[[f64; 3]; 4],
        finite: bool,
    ) -> Result<([f64; 3], [f64; 3], [[f64; 3]; 3])> {
        let nodes = self.shell.nodes;
        let (mut bx, mut by) = (self.rest.bx, self.rest.by);
        let mut warp = self.rest.offsets;
        if finite {
            let mut local = self.shell.local;
            for i in 0..nodes {
                let half: [f64; 3] = std::array::from_fn(|k| 0.5 * (history.moved[i][k] + u_loc[i][k]));
                local[i][0] += half[0];
                local[i][1] += half[1];
                warp[i] += half[2];
            }
            (bx, by, _) = center_derivatives(self.shell.kind, &local)?;
        }
        let (mut eps, mut kappa) = ([0.0; 3], [0.0; 3]);
        // The in-plane spin ½(∂u/∂y − ∂v/∂x), the skew part of the gradient (rotation::split's W, W₀₁ = ½(g₀₁ − g₁₀)).
        let mut spin = 0.0;
        for i in 0..nodes {
            let du: [f64; 3] = std::array::from_fn(|k| u_loc[i][k] - history.moved[i][k]);
            let dt: [f64; 3] = std::array::from_fn(|k| t_loc[i][k] - history.turned[i][k]);
            let (u, v) = (du[0] - warp[i] * dt[1], du[1] + warp[i] * dt[0]);
            eps[0] += bx[i] * u;
            eps[1] += by[i] * v;
            eps[2] += by[i] * u + bx[i] * v;
            spin += 0.5 * (by[i] * u - bx[i] * v);
            kappa[0] += bx[i] * dt[1];
            kappa[1] -= by[i] * dt[0];
            kappa[2] += by[i] * dt[1] - bx[i] * dt[0];
        }
        history.moved = *u_loc;
        history.turned = *t_loc;
        Ok((eps, kappa, [[0.0, spin, 0.0], [-spin, 0.0, 0.0], [0.0; 3]]))
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_local(
        &self,
        now: &ExplicitFrame,
        u_loc: &[[f64; 3]; 4],
        t_loc: &[[f64; 3]; 4],
        vt_loc: &[[f64; 3]; 4],
        vr_loc: &[[f64; 3]; 4],
        mass: &[f64; 4],
        rotary: &[f64; 4],
        density: f64,
        hourglass: Hourglass,
        thermal: f64,
        section: Option<RateSection<'_, '_>>,
    ) -> Result<ExplicitShellResponse> {
        let nodes = self.shell.nodes;
        let sec = self.shell.section;
        let q_mat = sec.plane_stress();
        let mut ks = sec.shear();
        let mut drill_k = DRILLING * sec.shear_modulus() * sec.thickness;

        // Rigid-link reduction from nodes to the mean plane (offsets0 for strain, now.offsets for force equilibrium).
        let mut d0 = [0.0; MAX_DOFS];
        let mut v_mean = [[0.0; 3]; 4];
        for i in 0..nodes {
            let h0 = self.rest.offsets[i];
            let h = now.offsets[i];
            d0[6 * i] = u_loc[i][0] - h0 * t_loc[i][1];
            d0[6 * i + 1] = u_loc[i][1] + h0 * t_loc[i][0];
            d0[6 * i + 2] = u_loc[i][2];
            d0[6 * i + 3] = t_loc[i][0];
            d0[6 * i + 4] = t_loc[i][1];
            d0[6 * i + 5] = t_loc[i][2];
            v_mean[i][0] = vt_loc[i][0] - h * vr_loc[i][1];
            v_mean[i][1] = vt_loc[i][1] + h * vr_loc[i][0];
            v_mean[i][2] = vt_loc[i][2];
        }

        // Center membrane strains & curvatures in reference geometry.
        let (mut eps_m, mut kappa) = ([0.0; 3], [0.0; 3]);
        for i in 0..nodes {
            let (bx, by) = (self.rest.bx[i], self.rest.by[i]);
            let (u, v, tx, ty) = (d0[6 * i], d0[6 * i + 1], d0[6 * i + 3], d0[6 * i + 4]);
            eps_m[0] += bx * u;
            eps_m[1] += by * v;
            eps_m[2] += by * u + bx * v;
            kappa[0] += bx * ty;
            kappa[1] -= by * tx;
            kappa[2] += by * ty - bx * tx;
        }
        eps_m[0] -= thermal;
        eps_m[1] -= thermal;

        // Integrate through thickness Gauss–Legendre stations.
        let mut thickness_stresses = [[0.0; 3]; fieldcraft_model::sections::MAX_SHELL_POINTS as usize];
        let (mut n_res, mut m_res) = ([0.0; 3], [0.0; 3]);
        // With a rate-form material: its stretch, and the bottom, middle and top stresses and the
        // strain of the last station.
        let mut rate: Option<(f64, [[f64; 3]; 3], [f64; 4])> = None;
        let mut kept: Option<&mut SectionHistory> = None;
        if let Some(RateSection { history, law, finite }) = section {
            let (mut d_eps, d_kappa, spin) = self.strain_increment(history, u_loc, t_loc, finite)?;
            // The stored stress turns with the element's spin only under finite strain, as a solid's does.
            let spin = if finite { spin } else { [[0.0; 3]; 3] };
            let heating = thermal - history.thermal;
            history.thermal = thermal;
            d_eps[0] -= heating;
            d_eps[1] -= heating;
            let before = history.stretch;
            let (mut thinning, mut carrying) = (0.0, 0.0);
            let mut last = [0.0; 4];
            for (k, &(z, w)) in self.thickness_pts.iter().enumerate() {
                let e_k: [f64; 3] = std::array::from_fn(|a| d_eps[a] + before * z * d_kappa[a]);
                let s = law(k, before * w * now.area, e_k, spin)?;
                if let Some(slot) = thickness_stresses.get_mut(k) {
                    *slot = s.stress;
                }
                thinning += w * s.normal_strain;
                carrying += if s.intact { w } else { 0.0 };
                last = [e_k[0], e_k[1], e_k[2], s.normal_strain];
            }
            // The accumulated strain turns with the material too: the element's axes follow its first edge.
            if spin != [[0.0; 3]; 3] {
                let q = rotation::cayley(&spin).ok_or_else(|| Error::Degenerate("the spin of a shell element is not finite".into()))?;
                let [x, y, xy, z] = history.strain;
                let turned = rotation::rotate_strain(&q, &[x, y, z, xy, 0.0, 0.0]);
                history.strain = [turned[0], turned[1], turned[3], turned[2]];
            }
            for (total, d) in history.strain.iter_mut().zip(last) {
                *total += d;
            }
            if finite {
                history.stretch *= libm::exp(thinning / self.effective_t + heating);
            }
            let stretch = history.stretch;
            if !(stretch > 0.0 && stretch.is_finite()) {
                return Err(Error::Degenerate("the thickness of a shell element is no longer positive".into()));
            }
            for (&(z, w), s_k) in self.thickness_pts.iter().zip(&thickness_stresses) {
                for a in 0..3 {
                    n_res[a] += stretch * w * s_k[a];
                    m_res[a] += stretch * stretch * w * z * s_k[a];
                }
            }
            // Failed stations take their share of the shear and drilling stiffness with them.
            let share = carrying / self.effective_t;
            ks *= share;
            drill_k *= share;
            let count = self.thickness_pts.len();
            let at = |k: usize| thickness_stresses.get(k).copied().unwrap_or([0.0; 3]);
            let (below, above) = (at(count.saturating_sub(1) / 2), at(count / 2));
            let middle: [f64; 3] = std::array::from_fn(|a| 0.5 * (below[a] + above[a]));
            rate = Some((stretch, [at(0), middle, at(count.saturating_sub(1))], history.strain));
            kept = Some(history);
        }
        let elastic_points: &[(f64, f64)] = if rate.is_some() { &[] } else { &self.thickness_pts };
        for (k, &(z, w)) in elastic_points.iter().enumerate() {
            let e_k = [eps_m[0] + z * kappa[0], eps_m[1] + z * kappa[1], eps_m[2] + z * kappa[2]];
            let s_k: [f64; 3] = std::array::from_fn(|a| q_mat[a][0] * e_k[0] + q_mat[a][1] * e_k[1] + q_mat[a][2] * e_k[2]);
            if let Some(slot) = thickness_stresses.get_mut(k) {
                *slot = s_k;
            }
            for a in 0..3 {
                n_res[a] += w * s_k[a];
                m_res[a] += w * z * s_k[a];
            }
        }

        // Assemble mean-plane internal forces on the current configuration `now` (deformed self-equilibrium).
        let mut f_mean = [0.0; MAX_DOFS];
        let a_now = now.area;
        for i in 0..nodes {
            let (bx, by) = (now.bx[i], now.by[i]);
            f_mean[6 * i] += a_now * (bx * n_res[0] + by * n_res[2]);
            f_mean[6 * i + 1] += a_now * (by * n_res[1] + bx * n_res[2]);
            f_mean[6 * i + 3] += a_now * (-by * m_res[1] - bx * m_res[2]);
            f_mean[6 * i + 4] += a_now * (bx * m_res[0] + by * m_res[2]);
        }

        // The force and the strain of each part with a stiffness of its own, in an order that stays.
        let mut elastic = [[0.0; 2]; ELASTIC_PARTS];
        let mut parts = elastic.iter_mut();
        let mut part = |force: f64, strain: f64| {
            if let Some(slot) = parts.next() {
                *slot = [force, strain];
            }
        };

        // Transverse shear forces.
        let (qx, qy) = if self.shell.kind == ElementKind::Tri3 {
            let mut q_avg = [0.0; 2];
            let mut total_w = 0.0;
            for ((_, s0_r, s1_r), (w_now, s0_n, s1_n)) in self.rest.tri_shear.iter().zip(&now.tri_shear) {
                let g_xz: f64 = (0..18).map(|k| s0_r[k] * d0[k]).sum();
                let g_yz: f64 = (0..18).map(|k| s1_r[k] * d0[k]).sum();
                let (qx_p, qy_p) = (ks * g_xz, ks * g_yz);
                part(w_now * qx_p, g_xz);
                part(w_now * qy_p, g_yz);
                for k in 0..18 {
                    f_mean[k] += w_now * (qx_p * s0_n[k] + qy_p * s1_n[k]);
                }
                q_avg[0] += w_now * qx_p;
                q_avg[1] += w_now * qy_p;
                total_w += w_now;
            }
            if total_w > 0.0 { (q_avg[0] / total_w, q_avg[1] / total_w) } else { (0.0, 0.0) }
        } else {
            let mut g_xz = 0.0;
            let mut g_yz = 0.0;
            for i in 0..4 {
                g_xz += self.rest.bx[i] * d0[6 * i + 2] + 0.25 * d0[6 * i + 4];
                g_yz += self.rest.by[i] * d0[6 * i + 2] - 0.25 * d0[6 * i + 3];
            }
            let (qx_c, qy_c) = (ks * g_xz, ks * g_yz);
            part(a_now * qx_c, g_xz);
            part(a_now * qy_c, g_yz);
            for i in 0..4 {
                f_mean[6 * i + 2] += a_now * (now.bx[i] * qx_c + now.by[i] * qy_c);
                f_mean[6 * i + 3] += -0.25 * a_now * qy_c;
                f_mean[6 * i + 4] += 0.25 * a_now * qx_c;
            }
            (qx_c, qy_c)
        };

        // Drilling penalty (integrated over the element rule).
        let n_dofs = NODE_DOFS * nodes;
        for ((_, r0), (w_now, r_now)) in self.rest.drill.iter().zip(&now.drill) {
            let diff: f64 = (0..n_dofs).map(|k| r0[k] * d0[k]).sum();
            let c = w_now * drill_k * diff;
            part(c, diff);
            for k in 0..n_dofs {
                f_mean[k] += c * r_now[k];
            }
        }
        let elastic_work = kept.map_or(0.0, |history| {
            let before = std::mem::replace(&mut history.elastic, elastic);
            before.iter().zip(&elastic).map(|(a, b)| 0.5 * (a[0] + b[0]) * (b[1] - a[1])).sum()
        });

        // Hourglass stabilization for Quad4.
        let mut hg_mean = [0.0; MAX_DOFS];
        if self.shell.kind == ElementKind::Quad4 && hourglass.coefficient > 0.0 {
            let (cm, cw, cb) = self.hourglass_coefficients(now, rotary, density, hourglass);
            let (mut qx_m, mut qy_m, mut qw, mut qbx, mut qby) = (0.0, 0.0, 0.0, 0.0, 0.0);
            if hourglass.kind == HourglassKind::Viscous {
                for i in 0..4 {
                    let g = now.gamma[i];
                    qx_m += g * v_mean[i][0];
                    qy_m += g * v_mean[i][1];
                    qw += g * v_mean[i][2];
                    qbx += g * vr_loc[i][0];
                    qby += g * vr_loc[i][1];
                }
            } else {
                for i in 0..4 {
                    let g = self.rest.gamma[i];
                    qx_m += g * d0[6 * i];
                    qy_m += g * d0[6 * i + 1];
                    qw += g * d0[6 * i + 2];
                    qbx += g * d0[6 * i + 3];
                    qby += g * d0[6 * i + 4];
                }
            }
            for i in 0..4 {
                let g = now.gamma[i];
                hg_mean[6 * i] = cm * qx_m * g;
                hg_mean[6 * i + 1] = cm * qy_m * g;
                hg_mean[6 * i + 2] = cw * qw * g;
                hg_mean[6 * i + 3] = cb * qbx * g;
                hg_mean[6 * i + 4] = cb * qby * g;
            }
        }

        // Transform mean-plane forces back to node locations and rotate to global axes.
        let mut global_forces = [0.0; MAX_DOFS];
        let mut hourglass_forces = [0.0; MAX_DOFS];
        let finish = |mean: &mut [f64; MAX_DOFS], out: &mut [f64; MAX_DOFS]| {
            for i in 0..nodes {
                let h = now.offsets[i];
                let (fx, fy) = (mean[6 * i], mean[6 * i + 1]);
                mean[6 * i + 3] += h * fy;
                mean[6 * i + 4] -= h * fx;
                let gf = to_global(&now.axes, [mean[6 * i], mean[6 * i + 1], mean[6 * i + 2]]);
                let gm = to_global(&now.axes, [mean[6 * i + 3], mean[6 * i + 4], mean[6 * i + 5]]);
                out[6 * i] = gf[0];
                out[6 * i + 1] = gf[1];
                out[6 * i + 2] = gf[2];
                out[6 * i + 3] = gm[0];
                out[6 * i + 4] = gm[1];
                out[6 * i + 5] = gm[2];
            }
        };
        finish(&mut f_mean, &mut global_forces);
        finish(&mut hg_mean, &mut hourglass_forces);

        // Surface stresses and section forces in the current element frame.
        let (t, e) = (sec.thickness, sec.eccentricity);
        let t = rate.map_or(t, |(stretch, _, _)| stretch * t);
        let at_z = |z: f64, surface: usize, shear_factor: f64| {
            let eps = [eps_m[0] + z * kappa[0], eps_m[1] + z * kappa[1], eps_m[2] + z * kappa[2]];
            let s: [f64; 3] = match &rate {
                Some((_, stresses, _)) => stresses.get(surface).copied().unwrap_or([0.0; 3]),
                None => std::array::from_fn(|a| q_mat[a][0] * eps[0] + q_mat[a][1] * eps[1] + q_mat[a][2] * eps[2]),
            };
            let (txz, tyz) = (shear_factor * qx / t, shear_factor * qy / t);
            tensor_to_global(&now.axes, [[s[0], s[2], txz], [s[2], s[1], tyz], [txz, tyz, 0.0]])
        };
        let bot = at_z(e - 0.5 * t, 0, 0.0);
        let mid = at_z(e, 1, 1.5);
        let top = at_z(e + 0.5 * t, 2, 0.0);
        let top_eps = [eps_m[0] + (e + 0.5 * t) * kappa[0], eps_m[1] + (e + 0.5 * t) * kappa[1], eps_m[2] + (e + 0.5 * t) * kappa[2]];
        let top_ezz = -sec.poisson / (1.0 - sec.poisson) * (top_eps[0] + top_eps[1]);
        let [exx, eyy, gxy, ezz] = rate.map_or([top_eps[0], top_eps[1], top_eps[2], top_ezz], |(_, _, strain)| strain);
        let r_t = rotation::transpose(&now.axes);
        let top_strain = rotation::rotate_strain(&r_t, &[exx, eyy, ezz, gxy, 0.0, 0.0]);
        let f_vec = [n_res[0], n_res[1], n_res[2], m_res[0], m_res[1], m_res[2], qx, qy];
        let shell_stress =
            ShellStress { axes: now.axes, forces: vec![f_vec; nodes], bottom: vec![bot; nodes], middle: vec![mid; nodes], top: vec![top; nodes] };

        // A thicker section is stiffer on the same mass: the membrane by the stretch, the bending
        // by its cube.
        let thicker = rate.map_or(1.0, |(stretch, _, _)| stretch.max(1.0).powi(3));
        let omega2 = thicker * self.frame_frequency_bound(now, mass, rotary, density, hourglass);
        let critical_increment = if omega2 > 0.0 && omega2.is_finite() { 2.0 / omega2.sqrt() } else { f64::INFINITY };

        Ok(ExplicitShellResponse {
            global_forces,
            hourglass_forces,
            shell_stress,
            top_stress: top,
            top_strain,
            thickness_stresses,
            critical_increment,
            elastic_work,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const STEEL: Elastic = Elastic::Isotropic { young: 210e3, poisson: 0.3 };

    fn rigid(xyz: &[[f64; 3]], m: usize) -> Vec<f64> {
        xyz.iter()
            .flat_map(|x| {
                let mut d = [0.0; 6];
                if m < 3 {
                    d[m] = 1.0;
                } else {
                    let mut w = [0.0; 3];
                    w[m - 3] = 1.0;
                    d[..3].copy_from_slice(&cross(w, *x));
                    d[3..].copy_from_slice(&w);
                }
                d
            })
            .collect()
    }

    #[test]
    fn shells_are_free_of_rigid_motion_and_symmetric() {
        let section = ShellSection::new(0.5, 0.25, &STEEL).unwrap();
        // A skew quadrilateral and a triangle in a tilted plane.
        let tilt = |x: f64, y: f64| [x, 0.6 * y, 0.8 * y + 1.0];
        let quad = [tilt(0.0, 0.0), tilt(2.0, 0.2), tilt(2.3, 1.7), tilt(-0.2, 1.4)];
        let tri = [tilt(0.0, 0.0), tilt(2.0, 0.2), tilt(0.4, 1.5)];
        for (kind, xyz) in [(ElementKind::Quad4, &quad[..]), (ElementKind::Tri3, &tri[..])] {
            let shell = Shell::new(kind, xyz, section).unwrap();
            let k = shell.stiffness().unwrap();
            let scale = (0..k.n).map(|i| k.get(i, i)).fold(0.0, f64::max);
            for i in 0..k.n {
                for j in 0..k.n {
                    assert_eq!(k.get(i, j), k.get(j, i));
                }
            }
            for m in 0..6 {
                let f = k.mul_vec(&rigid(xyz, m));
                assert!(f.iter().all(|v| v.abs() < 1e-10 * scale), "{kind:?} rigid {m}: {f:?}");
            }
            // Mass: translations sum to ρ t A per direction (the offset couples rotations only).
            let m = shell.mass(2.0).unwrap();
            let total = 2.0 * 0.5 * shell.area();
            let s: f64 =
                (0..k.n).filter(|i| i % 6 == 0).flat_map(|i| (0..k.n).filter(|j| j % 6 == 0).map(move |j| (i, j))).map(|(i, j)| m.get(i, j)).sum();
            assert!((s - total).abs() < 1e-12 * total, "{s} {total}");
            let lumped = shell.lumped_mass(2.0).unwrap();
            let s: f64 = lumped.iter().step_by(6).sum();
            assert!((s - total).abs() < 1e-12 * total);
            let body = shell.body_force([0.0, 0.0, -1.0]).unwrap();
            let fz: f64 = body.iter().skip(2).step_by(6).sum();
            assert!((fz + 0.5 * shell.area()).abs() < 1e-12, "{fz}");
        }
        let flat = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.5, 0.2, 0.0]];
        assert!(Shell::new(ElementKind::Quad4, &flat, section).is_err(), "not convex");
        let line = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        assert!(Shell::new(ElementKind::Tri3, &line, section).is_err());
        // Second-order shells, which mesh.shell makes (#1354), are refused as not supported yet,
        // naming the issue that adds them.
        for kind in [ElementKind::Tri6, ElementKind::Quad8] {
            let e = Shell::new(kind, &flat, section).unwrap_err();
            assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("#888"), "{e}");
        }
        assert!(ShellSection::new(1.0, 0.0, &Elastic::EngineeringConstants { young: [1.0; 3], poisson: [0.0; 3], shear: [1.0; 3] }).is_err());
    }

    #[test]
    fn geometric_stiffness_is_the_membrane_force_on_the_slopes() {
        // A skew quadrilateral and a triangle in a tilted plane under uniform membrane forces:
        // a deflection w = a x + b y (x, y in the element's axes) does work
        // A (N_x a² + 2 N_xy a b + N_y b²), and a rigid translation does none.
        let section = ShellSection::new(0.5, 0.25, &STEEL).unwrap();
        let tilt = |x: f64, y: f64| [x, 0.6 * y, 0.8 * y + 1.0];
        let quad = [tilt(0.0, 0.0), tilt(2.0, 0.2), tilt(2.3, 1.7), tilt(-0.2, 1.4)];
        let tri = [tilt(0.0, 0.0), tilt(2.0, 0.2), tilt(0.4, 1.5)];
        let (nx, ny, nxy) = (-3.0, 1.5, 0.7);
        for (kind, xyz) in [(ElementKind::Quad4, &quad[..]), (ElementKind::Tri3, &tri[..])] {
            let shell = Shell::new(kind, xyz, section).unwrap();
            let forces = vec![[nx, ny, nxy, 0.4, -0.2, 0.1, 0.3, 0.3]; xyz.len()];
            let k = shell.geometric_stiffness(&forces).unwrap();
            for i in 0..k.n {
                for j in 0..k.n {
                    assert!((k.get(i, j) - k.get(j, i)).abs() < 1e-12);
                }
            }
            let [e1, e2, e3] = shell.axes();
            let (a, b) = (0.3, -0.8);
            let u: Vec<f64> = xyz
                .iter()
                .flat_map(|x| {
                    let w = a * dot(*x, e1) + b * dot(*x, e2);
                    [e3[0] * w, e3[1] * w, e3[2] * w, 0.0, 0.0, 0.0]
                })
                .collect();
            let work: f64 = u.iter().zip(k.mul_vec(&u)).map(|(x, y)| x * y).sum();
            let expected = shell.area() * (nx * a * a + 2.0 * nxy * a * b + ny * b * b);
            assert!((work - expected).abs() < 1e-12 * expected.abs(), "{kind:?} {work} {expected}");
            for m in 0..3 {
                assert!(k.mul_vec(&rigid(xyz, m)).iter().all(|v| v.abs() < 1e-12), "{kind:?} translation {m}");
            }
            assert!(shell.geometric_stiffness(&forces[1..]).is_err());
            assert!(shell.geometric_stiffness(&vec![[f64::NAN; 8]; xyz.len()]).is_err());
        }
    }

    /// One element of the MacNeal–Harder twisted beam at 12 × 2: its nodes are 3.1 % of its size off the mean plane.
    #[test]
    fn warped_quadrilaterals_are_free_of_rigid_motion() {
        let (young, thickness) = (29.0e6, 0.32);
        let elastic = Elastic::Isotropic { young, poisson: 0.22 };
        let node = |x: f64, s: f64| {
            let twist = std::f64::consts::FRAC_PI_2 * x / 12.0;
            [x, s * twist.cos(), s * twist.sin()]
        };
        let xyz = [node(0.0, -0.55), node(1.0, -0.55), node(1.0, 0.0), node(0.0, 0.0)];
        for offset in [0.0, 0.25] {
            let shell = Shell::new(ElementKind::Quad4, &xyz, ShellSection::new(thickness, offset, &elastic).unwrap()).unwrap();
            let k = shell.stiffness().unwrap();
            let scale = (0..k.n).map(|i| k.get(i, i)).fold(0.0, f64::max);
            for i in 0..k.n {
                for j in 0..k.n {
                    assert_eq!(k.get(i, j), k.get(j, i));
                }
            }
            for m in 0..6 {
                let motion = rigid(&xyz, m);
                let f = k.mul_vec(&motion);
                assert!(f.iter().all(|v| v.abs() < 1e-10 * scale), "rigid {m}: {f:?}");
                let stress = shell.stresses(&motion).unwrap();
                assert!(stress.forces.iter().flatten().all(|v| v.abs() < 1e-9 * young * thickness), "rigid {m}: {:?}", stress.forces);
            }
        }
    }

    #[test]
    fn explicit_shell_matches_implicit_on_tri3_and_is_objective_under_3d_rotation() {
        let section = ShellSection::new(0.4, 0.15, &STEEL).unwrap();
        let rho = 7.8e-9;
        let tilt = |x: f64, y: f64| [x, 0.6 * y, 0.8 * y + 1.0];
        let tri = [tilt(0.0, 0.0), tilt(2.0, 0.2), tilt(0.4, 1.5)];
        let imp = Shell::new(ElementKind::Tri3, &tri, section).unwrap();
        let exp = ExplicitShell::new(ElementKind::Tri3, &tri, section, 5).unwrap();
        let (mass, rotary) = imp.lumped_mass_components(rho).unwrap();
        let hg = Hourglass::default();

        // Small-displacement forces on Tri3 match MITC3 stiffness exactly.
        let k = imp.stiffness().unwrap();
        let u: Vec<f64> = (0..18).map(|i| 1e-4 * ((i as f64 * 1.3).sin())).collect();
        let v = vec![0.0; 18];
        let f_imp = k.mul_vec(&u);
        let resp = exp.small_forces(&u, &v, &mass, &rotary, rho, hg, 0.0).unwrap();
        let scale = f_imp.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        for (a, b) in f_imp.iter().zip(&resp.global_forces[..18]) {
            assert!((a - b).abs() < 1e-9 * scale, "{a} vs {b}");
        }

        // Finite 3D rotation (>125°) on both tilted Tri3 and warped Quad4 gives zero strain/forces.
        let node = |x: f64, s: f64| {
            let twist = std::f64::consts::FRAC_PI_2 * x / 12.0;
            [x, s * twist.cos(), s * twist.sin()]
        };
        let quad = [node(0.0, -0.55), node(1.0, -0.55), node(1.0, 0.0), node(0.0, 0.0)];
        let axis = [1.0 / 3.0f64.sqrt(); 3];
        let rot = rotation::exp_so3(axis.map(|c| c * 2.2));
        let shift = [5.0, -3.0, 2.0];
        for (kind, xyz) in [(ElementKind::Tri3, &tri[..]), (ElementKind::Quad4, &quad[..])] {
            let sh = ExplicitShell::new(kind, xyz, section, 5).unwrap();
            let (mt, mr) = sh.shell().lumped_mass_components(rho).unwrap();
            let x_rot: Vec<[f64; 3]> = xyz
                .iter()
                .map(|p| {
                    let r = rotation::apply(&rot, p);
                    [r[0] + shift[0], r[1] + shift[1], r[2] + shift[2]]
                })
                .collect();
            let triads = vec![rot; xyz.len()];
            let omega = [0.7, -1.2, 0.4];
            let xc: [f64; 3] = [0, 1, 2].map(|c| x_rot.iter().map(|p| p[c]).sum::<f64>() / xyz.len() as f64);
            let vt: Vec<[f64; 3]> = x_rot.iter().map(|p| cross(omega, sub(*p, xc))).collect();
            let vr = vec![omega; xyz.len()];
            let r = sh.corotational_forces(&x_rot, &triads, &vt, &vr, &mt, &mr, rho, hg, 0.0).unwrap();
            assert!(r.global_forces[..6 * xyz.len()].iter().all(|f| f.abs() < 1e-7), "{kind:?}: {:?}", &r.global_forces[..6 * xyz.len()]);
            assert!(r.hourglass_forces[..6 * xyz.len()].iter().all(|f| f.abs() < 1e-7));
            assert!(r.top_stress.iter().all(|s| s.abs() < 1e-8));
        }

        // Deformed self-equilibrium: Σ f_I = 0 and Σ (x_I × f_I + m_I) = 0.
        let sh_q = ExplicitShell::new(ElementKind::Quad4, &quad, section, 5).unwrap();
        let (mt_q, mr_q) = sh_q.shell().lumped_mass_components(rho).unwrap();
        let mut x_def = quad.to_vec();
        x_def[2][2] += 0.03;
        x_def[1][0] += 0.02;
        let triads_def = [
            rotation::exp_so3([0.05, -0.02, 0.01]),
            rotation::exp_so3([-0.03, 0.04, 0.02]),
            rotation::exp_so3([0.02, 0.03, -0.04]),
            rotation::exp_so3([-0.01, -0.02, 0.03]),
        ];
        let resp_def = sh_q.corotational_forces(&x_def, &triads_def, &[[0.0; 3]; 4], &[[0.0; 3]; 4], &mt_q, &mr_q, rho, hg, 0.0).unwrap();
        let mut sum_f = [0.0; 3];
        let mut sum_m = [0.0; 3];
        for i in 0..4 {
            let fi = [resp_def.global_forces[6 * i], resp_def.global_forces[6 * i + 1], resp_def.global_forces[6 * i + 2]];
            let mi = [resp_def.global_forces[6 * i + 3], resp_def.global_forces[6 * i + 4], resp_def.global_forces[6 * i + 5]];
            let rx_f = cross(x_def[i], fi);
            for c in 0..3 {
                sum_f[c] += fi[c];
                sum_m[c] += rx_f[c] + mi[c];
            }
        }
        let f_scale = resp_def.global_forces.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(sum_f.iter().all(|v| v.abs() < 1e-11 * f_scale), "force balance: {sum_f:?}");
        assert!(sum_m.iter().all(|v| v.abs() < 1e-11 * f_scale), "moment balance: {sum_m:?}");
    }

    /// A triangle's axes follow its first edge, which turns in the material as it stretches: the
    /// accumulated strain is that of the stretch, ln 1.25 along x, whichever node comes first.
    #[test]
    fn a_stretched_triangles_strain_does_not_depend_on_its_first_node() {
        let section = ShellSection::new(0.1, 0.0, &STEEL).unwrap();
        let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.3, 0.8, 0.0]];
        for order in [[0, 1, 2], [1, 2, 0], [2, 0, 1]] {
            let xyz = order.map(|i: usize| corners[i]);
            let shell = ExplicitShell::new(ElementKind::Tri3, &xyz, section, 2).unwrap();
            let (mass, rotary) = shell.shell().lumped_mass_components(7.8e-9).unwrap();
            let mut history = SectionHistory::default();
            let mut law = |_: usize, _: f64, _: [f64; 3], _: [[f64; 3]; 3]| Ok(Station { stress: [0.0; 3], normal_strain: 0.0, intact: true });
            let mut strain = [0.0; 6];
            let steps = 400;
            for k in 1..=steps {
                let stretch = 1.0 + 0.25 * f64::from(k) / f64::from(steps);
                let x = xyz.map(|p| [stretch * p[0], p[1], p[2]]);
                let (still, triads) = ([[0.0; 3]; 3], [rotation::IDENTITY; 3]);
                strain = shell
                    .corotational_rate_forces(&x, &triads, &still, &still, &mass, &rotary, 7.8e-9, Hourglass::default(), 0.0, &mut history, &mut law)
                    .unwrap()
                    .top_strain;
            }
            let exact = [1.25f64.ln(), 0.0, 0.0, 0.0, 0.0, 0.0];
            // The turn is taken in the axes of the step's start, half a step old: an error of the first order
            // in the step, 6e-5 here (without the turn it is 2.5e-2, whatever the step).
            assert!(strain.iter().zip(exact).all(|(e, x)| (e - x).abs() < 1e-4), "{order:?}: {strain:?}");
        }
    }

    #[test]
    fn viscous_hourglass_reduces_stable_increment_and_scales_with_mass_factor() {
        let quad = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let thin = ShellSection::new(0.05, 0.0, &STEEL).unwrap();
        let thick = ShellSection::new(4.0, 0.0, &STEEL).unwrap();
        let rho = 7.85e-9;

        // Warping reference stiffness uses κ_s G I_t / A directly (Belytschko–Lin–Tsay 1984, §4).
        let sh_thin = ExplicitShell::new(ElementKind::Quad4, &quad, thin, 5).unwrap();
        let expected_thin = SHEAR_CORRECTION * thin.shear_modulus() * sh_thin.effective_it / sh_thin.shell().area();
        assert!((sh_thin.warping_hourglass_ref(sh_thin.shell().area()) - expected_thin).abs() < 1e-12 * expected_thin);
        let sh_thick = ExplicitShell::new(ElementKind::Quad4, &quad, thick, 5).unwrap();
        let expected_thick = SHEAR_CORRECTION * thick.shear_modulus() * sh_thick.effective_it / sh_thick.shell().area();
        assert!((sh_thick.warping_hourglass_ref(sh_thick.shell().area()) - expected_thick).abs() < 1e-12 * expected_thick);

        // Single thickness point is refused because 1-point Gauss quadrature drops t³/12 bending stiffness.
        assert!(ExplicitShell::new(ElementKind::Quad4, &quad, thin, 1).is_err());

        // Short caller slices return Err(Invalid) instead of panicking.
        let (mt, mr) = sh_thin.shell().lumped_mass_components(rho).unwrap();
        let hg_zero = Hourglass { kind: HourglassKind::Viscous, coefficient: 0.0 };
        let hg_visc = Hourglass { kind: HourglassKind::Viscous, coefficient: 0.2 };
        let hg_stiff = Hourglass { kind: HourglassKind::Stiffness, coefficient: 0.2 };
        assert!(sh_thin.critical_frequency_bound(&mt[..2], &mr, rho, hg_visc).is_err());
        assert!(sh_thin.small_forces(&[0.0; 12], &[0.0; 24], &mt, &mr, rho, hg_visc, 0.0).is_err());
        assert!(sh_thin.corotational_forces(&quad, &[rotation::IDENTITY; 2], &[[0.0; 3]; 4], &[[0.0; 3]; 4], &mt, &mr, rho, hg_visc, 0.0).is_err());

        // Viscous hourglass lowers the critical increment via (2/ω)(√(1 + ξ²) − ξ), strictly below undamped.
        let w2_zero = sh_thin.critical_frequency_bound(&mt, &mr, rho, hg_zero).unwrap();
        let w2_visc = sh_thin.critical_frequency_bound(&mt, &mr, rho, hg_visc).unwrap();
        let w2_stiff = sh_thin.critical_frequency_bound(&mt, &mr, rho, hg_stiff).unwrap();
        assert!(w2_visc > w2_zero, "viscous hourglass must tighten stable increment: {w2_visc} vs {w2_zero}");
        assert!(w2_stiff > w2_zero, "stiffness hourglass must tighten stable increment: {w2_stiff} vs {w2_zero}");

        // Exact damped-bound check on unit square (membrane-controlled): dt_visc < dt_zero and matches eval_local.
        let resp_zero = sh_thin.small_forces(&[0.0; 24], &[0.0; 24], &mt, &mr, rho, hg_zero, 0.0).unwrap();
        let resp_visc = sh_thin.small_forces(&[0.0; 24], &[0.0; 24], &mt, &mr, rho, hg_visc, 0.0).unwrap();
        assert!((resp_visc.critical_increment - 2.0 / w2_visc.sqrt()).abs() < 1e-14 * resp_visc.critical_increment);
        assert!(resp_visc.critical_increment < resp_zero.critical_increment);

        // Mass scaling by factor f scales effective ω² by 1/f for both viscous and stiffness hourglass.
        let f = 9.0;
        let mt_s: Vec<f64> = mt.iter().map(|m| m * f).collect();
        let mr_s: Vec<f64> = mr.iter().map(|m| m * f).collect();
        for hg in [hg_visc, hg_stiff] {
            let w2_base = sh_thin.critical_frequency_bound(&mt, &mr, rho, hg).unwrap();
            let w2_scaled = sh_thin.critical_frequency_bound(&mt_s, &mr_s, rho * f, hg).unwrap();
            assert!((w2_scaled * f - w2_base).abs() < 1e-12 * w2_base, "{hg:?}: {w2_scaled} * {f} vs {w2_base}");
        }
    }
}
