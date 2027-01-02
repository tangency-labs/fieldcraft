//! The three-node (quadratic) Timoshenko beam, straight or curved, six degrees of freedom per
//! node, with the section properties of the model's beam profiles ([`crate::beam::BeamSection`]).
//!
//! **Geometry.** Nodes: the two ends, then the middle one, which may lie off the chord. On
//! ξ ∈ [−1, 1], N = (ξ(ξ − 1)/2, ξ(ξ + 1)/2, 1 − ξ²); the axis is x(ξ) = Σ Nᵢ xᵢ, ds = J dξ with
//! J = |x′(ξ)|, and the unit tangent t = x′/J. The section's axes at each point are those of the
//! two-node beam taken along the tangent: e₁ = t, e₂ the orientation vector made normal to t (the
//! profile's `width` direction), e₃ = e₁ × e₂.
//!
//! **Kinematics.** The linearised Reissner beam (E. Reissner, *On one-dimensional large-
//! displacement finite-strain beam theory*, Stud. Appl. Math. 52(2):87–95, 1973; linearised as in
//! J. C. Simo, L. Vu-Quoc, *A three-dimensional finite-strain rod model. Part II*, CMAME
//! 58(1):79–116, 1986, and written for isoparametric curved elements by A. Ibrahimbegović, *On
//! finite element implementation of geometrically nonlinear Reissner's beam theory:
//! three-dimensional curved beam elements*, CMAME 122(1–2):11–26, 1995). Displacements u and
//! rotations θ (global vectors) are interpolated with the same Nᵢ; the strains are
//! Γ = ∂u/∂s + t × θ (axial strain Γ₁, shear strains Γ₂, Γ₃) and the curvatures κ = ∂θ/∂s (twist
//! κ₁, bending κ₂, κ₃), in components along e₁, e₂, e₃. A rigid motion u = a + ω × x, θ = ω gives
//! Γ = κ = 0 exactly. Resultants: N = E A Γ₁, V_y = G A_sy Γ₂, V_z = G A_sz Γ₃, T = G J κ₁,
//! M_y = E I_y κ₂, M_z = E I_z κ₃, the conventions of the two-node beam ([`crate::beam`]).
//!
//! **Locking.** With full integration the quadratic element locks in shear as it gets slender
//! and, when curved, in membrane (inextensional bending forces a spurious axial strain). The
//! strains Γ are replaced by assumed fields, linear in ξ and tied to the strains computed at the
//! two points ξₖ = ∓1/√3 (the two-point Gauss abscissae): Γ̃(ξ) = Σₖ hₖ(ξ) Γ(ξₖ) with hₖ the
//! linear Lagrange functions on those points. This is the mixed interpolation of the three-node
//! beam (K.-J. Bathe, *Finite Element Procedures*, 2nd ed., 2014, §5.4.1; the assumed shear strain
//! of R. H. MacNeal, *A simple quadrilateral shell element*, Computers & Structures 8(2):175–183,
//! 1978), applied to the axial strain as well, which removes membrane locking of the curved
//! element (H. Stolarski, T. Belytschko, *Membrane locking and reduced integration for curved
//! elements*, J. Appl. Mech. 49(1):172–176, 1982; G. Prathap, G. R. Bhashyam, *Reduced
//! integration and the shear-flexible beam element*, IJNME 18(2):195–210, 1982). On a straight
//! element with its middle node midway the tied fields are those of two-point integration of the
//! Γ terms: the element is then exact at its end nodes for end loads (θ quadratic, Γ constant,
//! and ∫ u′ ds integrated exactly by the two tying points), so its stiffness condensed to the end
//! nodes is the two-node interdependent element's.
//!
//! **Matrices.** K = ∫ (Γ̃ᵀ C_Γ Γ̃ + κᵀ C_κ κ) ds with C_Γ = diag(E A, G A_sy, G A_sz) and
//! C_κ = diag(G J, E I_y, E I_z); consistent mass M = ∫ ρ (A Nᵢ Nⱼ I + Nᵢ Nⱼ R) ds, where
//! R = (I_y + I_z) e₁e₁ᵀ + I_y e₂e₂ᵀ + I_z e₃e₃ᵀ is the rotary inertia; the body force A ∫ Nᵢ b ds.
//! Integrals take three Gauss points, the full rule of the quadratic element. Lumped mass: HRZ
//! (E. Hinton, T. Rock, O. C. Zienkiewicz, Earthq. Eng. Struct. Dyn. 4(3):245–249, 1976): each
//! node takes the fraction ∫ Nᵢ² ds / Σⱼ ∫ Nⱼ² ds of the element's mass on its translations and
//! of its rotary inertia tensor ∫ ρ R ds on its rotations ((1/6, 1/6, 2/3) on a straight element
//! with its middle node midway).
//!
//! **Section forces** at the two ends, as for the two-node beam: K u minus the consistent loads
//! of the body force and any thermal strain, at node 1 (negated) and node 2, in the section's
//! axes at that end.
//!
//! **Thermal loads.** Consistent nodal forces of an axial thermal strain ε_th = α_x ΔT are
//! integrated against the assumed axial strain row, f_th = ∫ Γ̃₁ᵀ E A ε_th ds, keeping thermal
//! expansion variationally consistent with the assumed-strain stiffness so curved three-node
//! beams expand freely without membrane locking; end-force recovery subtracts `f_th`
//! (J. S. Przemieniecki, *Theory of Matrix Structural Analysis*, McGraw-Hill 1968, §5.6;
//! R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite
//! Element Analysis*, 4th ed., Wiley 2002; assumed axial strain as in Stolarski &
//! Belytschko 1982 and Bathe 2014, §5.4.1).

use fieldcraft_model::{AxisProblem, BeamTheory};

use crate::basis::Basis;
use crate::beam::{BeamForces, BeamSection, section_axes, section_stiffness};
use crate::dense::Matrix;
use crate::dof::{DofSet, ElementDofs};
use crate::element::ThermalStrain;
use crate::frame::{Axes, Vec3, norm, to_local, unit};
use crate::quadrature::{GAUSS2, gauss_legendre};
use crate::{Error, Result};

/// Nodes of the element; unknowns per node.
const NODES: usize = 3;
const PER_NODE: usize = 6;
const DOFS: usize = NODES * PER_NODE;

/// The tying points of the assumed strains and their weights: the two-point Gauss rule.
const TYING: [(f64, f64); 2] = GAUSS2;

/// The geometry at one point of the axis.
#[derive(Debug, Clone, Copy)]
struct Station {
    n: [f64; NODES],
    /// ∂Nᵢ/∂s.
    ds: [f64; NODES],
    axes: Axes,
    jacobian: f64,
}

fn station(xyz: &[[f64; 3]; NODES], orientation: Vec3, xi: f64) -> Result<Station> {
    let s = Basis::Line3.eval([xi, 0.0, 0.0]);
    let n: [f64; NODES] = std::array::from_fn(|i| s.n.get(i).copied().unwrap_or(0.0));
    let dn: [f64; NODES] = std::array::from_fn(|i| s.dn.get(i).map_or(0.0, |d| d[0]));
    let d: Vec3 = std::array::from_fn(|c| (0..NODES).map(|i| dn[i] * xyz[i][c]).sum());
    let jacobian = norm(d);
    let t = unit(d).ok_or_else(|| Error::Degenerate("the beam's axis has no tangent".into()))?;
    Ok(Station { n, ds: dn.map(|v| v / jacobian), axes: section_axes(t, orientation)?, jacobian })
}

/// Rows of the strains Γ₁, Γ₂, Γ₃ (along e₁, e₂, e₃) over the element's unknowns:
/// Γ = Σᵢ (∂Nᵢ/∂s uᵢ + Nᵢ t × θᵢ), with eₐ · (t × θ) = θ · (eₐ × t): 0, −e₃ · θ, e₂ · θ.
fn strain_rows(p: &Station) -> [[f64; DOFS]; 3] {
    let [e1, e2, e3] = p.axes;
    let mut rows = [[0.0; DOFS]; 3];
    for i in 0..NODES {
        for c in 0..3 {
            for (a, axis) in [e1, e2, e3].iter().enumerate() {
                rows[a][PER_NODE * i + c] = p.ds[i] * axis[c];
            }
            rows[1][PER_NODE * i + 3 + c] = -p.n[i] * e3[c];
            rows[2][PER_NODE * i + 3 + c] = p.n[i] * e2[c];
        }
    }
    rows
}

/// Rows of the curvatures κ₁, κ₂, κ₃: κ = Σᵢ ∂Nᵢ/∂s θᵢ along e₁, e₂, e₃.
fn curvature_rows(p: &Station) -> [[f64; DOFS]; 3] {
    let mut rows = [[0.0; DOFS]; 3];
    for (a, axis) in p.axes.iter().enumerate() {
        for i in 0..NODES {
            for c in 0..3 {
                rows[a][PER_NODE * i + 3 + c] = p.ds[i] * axis[c];
            }
        }
    }
    rows
}

/// k += w Σₐ cₐ rowₐᵀ rowₐ.
fn add_products(k: &mut Matrix, rows: &[[f64; DOFS]; 3], c: [f64; 3], w: f64) {
    for (row, ca) in rows.iter().zip(c) {
        for (i, ri) in row.iter().enumerate().filter(|(_, r)| **r != 0.0) {
            for (j, rj) in row.iter().enumerate() {
                k.add(i, j, w * ca * ri * rj);
            }
        }
    }
}

/// A three-node beam element, its geometry worked out once.
#[derive(Debug, Clone)]
pub struct Beam3 {
    section: BeamSection,
    /// The geometry at the three Gauss points, with ξ and the weight.
    gauss: Vec<(Station, f64, f64)>,
    /// The geometry at the tying points of the assumed strains ([`TYING`]).
    tying: [Station; 2],
    /// The section's axes at the two ends.
    ends: [Axes; 2],
}

impl Beam3 {
    /// The element on its node coordinates (ends, then middle) and the section's orientation
    /// vector. Refuses an Euler–Bernoulli section, an axis that folds back, and an orientation
    /// vector along the tangent anywhere ([`fieldcraft_model::check_line_axis`], the model
    /// check's test).
    pub fn new(xyz: &[[f64; 3]], orientation: Vec3, section: BeamSection) -> Result<Beam3> {
        if section.theory != BeamTheory::Timoshenko {
            return Err(Error::NotSupported("the Euler–Bernoulli theory on three-node beams (beam3 is a Timoshenko beam)".into()));
        }
        let xyz: &[[f64; 3]; NODES] =
            xyz.try_into().map_err(|_| Error::Invalid(format!("a three-node beam has {NODES} nodes, got {}", xyz.len())))?;
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        fieldcraft_model::check_line_axis(xyz, orientation).map_err(|p| match p {
            AxisProblem::Folded => Error::Degenerate(p.to_string()),
            _ => Error::Invalid(p.to_string()),
        })?;
        let at = |xi: f64| station(xyz, orientation, xi);
        let ends = [at(-1.0)?, at(1.0)?];
        let gauss = gauss_legendre(3).iter().map(|&(xi, w)| Ok((at(xi)?, xi, w))).collect::<Result<Vec<_>>>()?;
        let [(a, _), (b, _)] = TYING;
        Ok(Beam3 { section, gauss, tying: [at(a)?, at(b)?], ends: ends.map(|s| s.axes) })
    }

    /// The element's unknowns: three translations and three rotations per node.
    pub fn dofs(&self) -> ElementDofs {
        ElementDofs::new(DofSet::STRUCTURAL)
    }

    /// The arc length of the axis.
    pub fn length(&self) -> f64 {
        self.gauss.iter().map(|(p, _, w)| w * p.jacobian).sum()
    }

    /// The assumed strain rows at ξ: the tying points' rows interpolated linearly.
    fn assumed_strain_rows(&self, xi: f64) -> [[f64; DOFS]; 3] {
        let mut rows = [[0.0; DOFS]; 3];
        let [(a, _), (b, _)] = TYING;
        let weights = [(b - xi) / (b - a), (xi - a) / (b - a)];
        for (p, h) in self.tying.iter().zip(weights) {
            for (row, tied) in rows.iter_mut().zip(strain_rows(p)) {
                for (r, t) in row.iter_mut().zip(tied) {
                    *r += h * t;
                }
            }
        }
        rows
    }

    /// The stiffness, 18 × 18 in global axes (node by node: translations, then rotations).
    pub fn stiffness(&self) -> Matrix {
        let (strain, curvature) = section_stiffness(&self.section);
        let mut k = Matrix::zeros(DOFS);
        for (p, xi, w) in &self.gauss {
            let ds = w * p.jacobian;
            add_products(&mut k, &self.assumed_strain_rows(*xi), strain, ds);
            add_products(&mut k, &curvature_rows(p), curvature, ds);
        }
        crate::element::symmetrize(&mut k);
        k
    }

    /// The rotary inertia per length at a point, ρ R, in global components.
    fn rotary(&self, p: &Station, density: f64) -> [[f64; 3]; 3] {
        let prop = self.section.properties;
        let inertia = [prop.iy + prop.iz, prop.iy, prop.iz];
        std::array::from_fn(|r| std::array::from_fn(|c| density * (0..3).map(|a| inertia[a] * p.axes[a][r] * p.axes[a][c]).sum::<f64>()))
    }

    /// The consistent mass, 18 × 18 in global axes.
    pub fn mass(&self, density: f64) -> Matrix {
        let area = self.section.properties.area;
        let mut m = Matrix::zeros(DOFS);
        for (p, _, w) in &self.gauss {
            let ds = w * p.jacobian;
            let rotary = self.rotary(p, density);
            for i in 0..NODES {
                for j in 0..NODES {
                    let nn = ds * p.n[i] * p.n[j];
                    for r in 0..3 {
                        m.add(PER_NODE * i + r, PER_NODE * j + r, nn * density * area);
                        for c in 0..3 {
                            m.add(PER_NODE * i + 3 + r, PER_NODE * j + 3 + c, nn * rotary[r][c]);
                        }
                    }
                }
            }
        }
        crate::element::symmetrize(&mut m);
        m
    }

    /// The HRZ lumped mass: block diagonal, each node's share of the mass on its translations and
    /// of the rotary inertia tensor on its rotations.
    pub fn lumped_mass(&self, density: f64) -> Result<Matrix> {
        let area = self.section.properties.area;
        let mut diagonal = [0.0; NODES];
        let mut rotary = [[0.0; 3]; 3];
        for (p, _, w) in &self.gauss {
            let ds = w * p.jacobian;
            for (d, n) in diagonal.iter_mut().zip(p.n) {
                *d += ds * n * n;
            }
            let r = self.rotary(p, density);
            for (row, add) in rotary.iter_mut().zip(r) {
                for (v, a) in row.iter_mut().zip(add) {
                    *v += ds * a;
                }
            }
        }
        let sum: f64 = diagonal.iter().sum();
        if !(sum > 0.0) {
            return Err(Error::Degenerate("the beam has no mass to lump".into()));
        }
        let mass = density * area * self.length();
        let mut m = Matrix::zeros(DOFS);
        for (i, d) in diagonal.iter().enumerate() {
            let share = d / sum;
            for r in 0..3 {
                m.add(PER_NODE * i + r, PER_NODE * i + r, share * mass);
                for c in 0..3 {
                    m.add(PER_NODE * i + 3 + r, PER_NODE * i + 3 + c, share * rotary[r][c]);
                }
            }
        }
        Ok(m)
    }

    /// Consistent nodal forces (global, 18; no moments) of a uniform force per volume b.
    pub fn body_force(&self, b: [f64; 3]) -> Vec<f64> {
        let area = self.section.properties.area;
        let mut f = vec![0.0; DOFS];
        for (p, _, w) in &self.gauss {
            for i in 0..NODES {
                for (c, bc) in b.iter().enumerate() {
                    if let Some(v) = f.get_mut(PER_NODE * i + c) {
                        *v += w * p.jacobian * area * p.n[i] * bc;
                    }
                }
            }
        }
        f
    }

    /// Consistent nodal forces (global, 18) of an axial thermal strain:
    /// `∫ Γ̃₁ᵀ E A ε_th ds`, using the assumed axial strain so curved beams do not lock
    /// (Przemieniecki 1968, §5.6; Cook, Malkus, Plesha & Witt 2002; Stolarski &
    /// Belytschko 1982; Bathe 2014, §5.4.1).
    pub fn thermal_load(&self, thermal: &ThermalStrain) -> Result<Vec<f64>> {
        thermal.check(NODES)?;
        let ea = self.section.young * self.section.properties.area;
        let mut f = vec![0.0; DOFS];
        for (p, xi, w) in &self.gauss {
            let dt: f64 = p.n.iter().zip(&thermal.delta).map(|(a, b)| a * b).sum();
            let alpha_x: f64 = (0..3).map(|k| thermal.alpha[k] * p.axes[0][k] * p.axes[0][k]).sum();
            let force = ea * alpha_x * dt * w * p.jacobian;
            let axial_row = self.assumed_strain_rows(*xi)[0];
            for (fi, r) in f.iter_mut().zip(axial_row) {
                *fi += force * r;
            }
        }
        if f.iter().all(|v| v.is_finite()) { Ok(f) } else { Err(Error::Invalid("the loads of a thermal strain are not finite".into())) }
    }

    /// Section forces at the two ends for the nodal displacements and rotations `u` (global,
    /// 18) under a uniform force per volume `body`.
    pub fn forces(&self, u: &[f64], body: [f64; 3]) -> Result<BeamForces> {
        self.forces_with(u, body, None)
    }

    /// Section forces as [`Self::forces`], subtracting an optional thermal initial strain
    /// (Przemieniecki 1968, §5.6; Cook, Malkus, Plesha & Witt 2002).
    pub fn forces_with(&self, u: &[f64], body: [f64; 3], thermal: Option<&ThermalStrain>) -> Result<BeamForces> {
        if u.len() != DOFS {
            return Err(Error::Invalid(format!("{} values for a three-node beam with {DOFS} degrees of freedom", u.len())));
        }
        let ku = self.stiffness().mul_vec(u);
        let th = match thermal {
            Some(t) => self.thermal_load(t)?,
            None => vec![0.0; DOFS],
        };
        let r: Vec<f64> = ku.iter().zip(self.body_force(body)).zip(th).map(|((a, b), c)| a - b - c).collect();
        let at = |i: usize| r.get(i).copied().unwrap_or(0.0);
        let end = |node: usize, sign: f64| -> [f64; 6] {
            let axes = self.ends[node];
            let force = to_local(&axes, [at(PER_NODE * node), at(PER_NODE * node + 1), at(PER_NODE * node + 2)]);
            let moment = to_local(&axes, [at(PER_NODE * node + 3), at(PER_NODE * node + 4), at(PER_NODE * node + 5)]);
            [force[0], force[1], force[2], moment[0], moment[1], moment[2]].map(|v| sign * v)
        };
        Ok(BeamForces { axes: self.ends, ends: [end(0, -1.0), end(1, 1.0)] })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::beam::Beam;
    use crate::dense::Cholesky;
    use crate::frame::cross;
    use fieldcraft_model::{BeamProfile, Elastic};

    const STEEL: Elastic = Elastic::Isotropic { young: 210e3, poisson: 0.3 };

    fn section() -> BeamSection {
        BeamSection::new(&BeamProfile::Rectangle { width: 3.0, height: 5.0 }, &STEEL, BeamTheory::Timoshenko).unwrap()
    }

    /// The rows and columns `keep` of a matrix.
    fn block(k: &Matrix, keep: &[usize]) -> Matrix {
        let mut out = Matrix::zeros(keep.len());
        for (a, &i) in keep.iter().enumerate() {
            for (b, &j) in keep.iter().enumerate() {
                out.add(a, b, k.get(i, j));
            }
        }
        out
    }

    /// A quarter of a circle of radius 40 in a skew plane, as a parabola through its ends and middle.
    fn arc() -> [[f64; 3]; 3] {
        let (r, c, s) = (40.0, std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2);
        let plane = |x: f64, y: f64| [1.0 + 0.6 * x - 0.48 * y, 2.0 + 0.8 * x + 0.36 * y, 3.0 + 0.8 * y];
        [plane(r, 0.0), plane(0.0, r), plane(r * c, r * s)]
    }

    /// Condensed to its end nodes, a straight element with its middle node midway is the two-node
    /// interdependent element: both are exact at the ends for end loads.
    #[test]
    fn a_straight_element_condensed_to_its_ends_is_the_two_node_element() {
        let xyz = [[1.0, 2.0, 3.0], [41.0, 32.0, 3.0], [21.0, 17.0, 3.0]];
        let k = Beam3::new(&xyz, [0.0, 0.0, 1.0], section()).unwrap().stiffness();
        let ends: Vec<usize> = (0..12).collect();
        let middle: Vec<usize> = (12..18).collect();
        let kmm = Cholesky::new(&block(&k, &middle)).unwrap();
        let two = Beam::new(&xyz[..2], [0.0, 0.0, 1.0], section()).unwrap().stiffness();
        let scale = (0..12).map(|i| two.get(i, i).abs()).fold(0.0, f64::max);
        for (a, &j) in ends.iter().enumerate() {
            let mut col: Vec<f64> = middle.iter().map(|&m| k.get(m, j)).collect();
            kmm.solve(&mut col);
            for (b, &i) in ends.iter().enumerate() {
                let condensed = k.get(i, j) - middle.iter().zip(&col).map(|(&m, x)| k.get(i, m) * x).sum::<f64>();
                assert!((condensed - two.get(b, a)).abs() < 1e-9 * scale, "({b}, {a}): {condensed} vs {}", two.get(b, a));
            }
        }
    }

    /// A curved element in a skew plane: rigid motions are free of strain, and with one end held
    /// the stiffness is positive definite (no spurious zero-energy mode).
    #[test]
    fn a_curved_element_has_exactly_the_six_rigid_motions() {
        let xyz = arc();
        let k = Beam3::new(&xyz, [0.3, -0.2, 1.0], section()).unwrap().stiffness();
        let scale = (0..18).map(|i| k.get(i, i)).fold(0.0, f64::max);
        for m in 0..6 {
            let u: Vec<f64> = xyz
                .iter()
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
                .collect();
            let f = k.mul_vec(&u);
            assert!(f.iter().all(|v| v.abs() < 1e-9 * scale), "{m}: {f:?}");
        }
        assert!(Cholesky::new(&block(&k, &(6..18).collect::<Vec<_>>())).is_ok());
    }

    /// One straight cantilever element under a tip force: δ = PL³/3EI + PL/(G A_s) at the tip, and
    /// the section forces V_z = 1, M_y = −L at the clamp and M_y = 0 at the tip.
    #[test]
    fn one_element_cantilever_is_exact_at_the_tip() {
        let xyz = [[0.0; 3], [50.0, 0.0, 0.0], [25.0, 0.0, 0.0]];
        let s = section();
        let beam = Beam3::new(&xyz, [0.0, 1.0, 0.0], s).unwrap();
        let free: Vec<usize> = (6..18).collect();
        let mut u = vec![0.0; 12];
        u[2] = 1.0;
        Cholesky::new(&block(&beam.stiffness(), &free)).unwrap().solve(&mut u);
        let (l, p): (f64, _) = (50.0, s.properties);
        let want = l.powi(3) / (3.0 * s.young * p.iy) + l / (s.shear_modulus * p.shear_z);
        assert!((u[2] - want).abs() < 1e-11 * want, "{} vs {want}", u[2]);
        let mut all = vec![0.0; 18];
        all[6..].copy_from_slice(&u);
        let forces = beam.forces(&all, [0.0; 3]).unwrap();
        assert!((forces.ends[0][2] - 1.0).abs() < 1e-9 && (forces.ends[0][4] + l).abs() < 1e-8, "{forces:?}");
        assert!((forces.ends[1][2] - 1.0).abs() < 1e-9 && forces.ends[1][4].abs() < 1e-8, "{forces:?}");
        assert_eq!(forces.axes, [[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]; 2]);
    }

    /// Mass: the translations of a curved element carry ρ A times its arc length in each
    /// direction; a straight element lumps (1/6, 1/6, 2/3) of it and of its twist inertia.
    #[test]
    fn mass_and_lumped_mass() {
        let rho = 7.8e-9;
        let s = section();
        let beam = Beam3::new(&arc(), [0.3, -0.2, 1.0], s).unwrap();
        let arc_length = 40.0 * std::f64::consts::FRAC_PI_2;
        assert!((beam.length() - arc_length).abs() < 1e-2 * arc_length, "{}", beam.length());
        let m = beam.mass(rho);
        let total = rho * s.properties.area * beam.length();
        for d in 0..3 {
            let sum: f64 = (0..3).flat_map(|i| (0..3).map(move |j| (i, j))).map(|(i, j)| m.get(6 * i + d, 6 * j + d)).sum();
            assert!((sum - total).abs() < 1e-12 * total, "{sum} {total}");
        }
        let straight = Beam3::new(&[[0.0; 3], [60.0, 0.0, 0.0], [30.0, 0.0, 0.0]], [0.0, 1.0, 0.0], s).unwrap();
        let lumped = straight.lumped_mass(rho).unwrap();
        let (mass, twist) = (rho * s.properties.area * 60.0, rho * (s.properties.iy + s.properties.iz) * 60.0);
        for (node, share) in [(0, 1.0 / 6.0), (1, 1.0 / 6.0), (2, 2.0 / 3.0)] {
            assert!((lumped.get(6 * node, 6 * node) - share * mass).abs() < 1e-12 * mass);
            assert!((lumped.get(6 * node + 3, 6 * node + 3) - share * twist).abs() < 1e-12 * twist);
        }
    }

    #[test]
    fn refusals() {
        let s = section();
        let euler = BeamSection { theory: BeamTheory::EulerBernoulli, ..s };
        let straight = [[0.0; 3], [10.0, 0.0, 0.0], [5.0, 0.0, 0.0]];
        assert!(matches!(Beam3::new(&straight, [0.0, 1.0, 0.0], euler), Err(Error::NotSupported(_))));
        assert!(Beam3::new(&straight[..2], [0.0, 1.0, 0.0], s).is_err());
        // A middle node at 0.9 of the span: x′ vanishes at ξ = 5/8 and the axis folds back.
        assert!(matches!(Beam3::new(&[[0.0; 3], [10.0, 0.0, 0.0], [9.0, 0.0, 0.0]], [0.0, 1.0, 0.0], s), Err(Error::Degenerate(_))));
        assert!(matches!(Beam3::new(&[[0.0; 3], [0.0; 3], [0.0; 3]], [0.0, 1.0, 0.0], s), Err(Error::Degenerate(_))));
        // A curve x(ξ) = (5ξ, 2(1 − ξ²), 0) whose tangent (5, −4ξ) is along (5, −1.6) at ξ = 0.4,
        // between the sample points: refused for that orientation, accepted out of the plane.
        let curved = [[-5.0, 0.0, 0.0], [5.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        assert!(Beam3::new(&curved, [5.0, -1.6, 0.0], s).is_err());
        assert!(Beam3::new(&curved, [0.0, 0.0, 1.0], s).is_ok());
        assert!(Beam3::new(&[[0.0; 3], [10.0, 0.0, f64::NAN], [5.0, 0.0, 0.0]], [0.0, 1.0, 0.0], s).is_err());
    }

    #[test]
    fn thermal_strain_expands_curved_beams_without_locking_and_loads_clamped_ends() {
        let s = section();
        let (alpha, dt) = (1.2e-5, 60.0);
        let th = ThermalStrain { alpha: [alpha; 3], delta: vec![dt; 3] };
        // Straight with an off-centre middle node, held at both ends: N = -E A α ΔT, zero middle force.
        let straight = [[0.0, 0.0, 0.0], [30.0, 0.0, 0.0], [11.0, 0.0, 0.0]];
        let beam = Beam3::new(&straight, [0.0, 1.0, 0.0], s).unwrap();
        let f = beam.thermal_load(&th).unwrap();
        let want = s.young * s.properties.area * alpha * dt;
        assert!((f[0] + want).abs() < 1e-9 * want && (f[6] - want).abs() < 1e-9 * want);
        assert!(f[12..15].iter().all(|v| v.abs() < 1e-9 * want));
        let held = beam.forces_with(&[0.0; 18], [0.0; 3], Some(&th)).unwrap();
        for end in held.ends {
            assert!((end[0] + want).abs() < 1e-9 * want && end[1..].iter().all(|v| v.abs() < 1e-9 * want), "{held:?}");
        }
        // Curved arc: free thermal expansion u = α ΔT x satisfies K u = f_th without membrane locking.
        let pts = arc();
        let curved = Beam3::new(&pts, [0.3, -0.2, 1.0], s).unwrap();
        let fc = curved.thermal_load(&th).unwrap();
        let mut u_free = Vec::with_capacity(18);
        for p in pts {
            u_free.extend([alpha * dt * p[0], alpha * dt * p[1], alpha * dt * p[2], 0.0, 0.0, 0.0]);
        }
        let ku = curved.stiffness().mul_vec(&u_free);
        for (a, b) in ku.iter().zip(&fc) {
            assert!((a - b).abs() < 1e-9 * want, "{a} vs {b}");
        }
        let free_forces = curved.forces_with(&u_free, [0.0; 3], Some(&th)).unwrap();
        assert!(free_forces.ends.iter().flatten().all(|v| v.abs() < 1e-8 * want), "{free_forces:?}");
        assert!(curved.thermal_load(&ThermalStrain { alpha: [alpha; 3], delta: vec![dt; 2] }).is_err());
    }
}
