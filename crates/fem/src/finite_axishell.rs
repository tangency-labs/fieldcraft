//! The two-node axisymmetric shell at finite rotations, the nonlinear counterpart of
//! [`crate::axishell`].
//!
//! - **Strains.** The shell of revolution whose normals stay straight and turn by the angle θ about Z,
//!   which is not small (E. Reissner, *On axisymmetrical deformations of thin shells of revolution*,
//!   Proc. Symp. Appl. Math. 3:27–52, 1950; *On finite symmetrical deflections of thin shells of
//!   revolution*, J. Appl. Mech. 36:267–270, 1969). With the reference meridian's tangent t₀ and
//!   normal n₀, both turned by θ to t and n, and the derivative x′ = t₀ + u′ of the position along the
//!   reference meridian: ε_s = t·x′ − 1 and γ = n·x′ along it and across it, ε_θ = u_r/r₀ round the
//!   hoop, and the curvatures κ_s = θ′ and κ_θ = (n_r − n₀_r)/r₀. A fibre at ζ strains ε + ζ κ. For small
//!   motions they are the linear element's strains.
//! - **Material.** The linear element's section, on the reference surface and with a constant thickness:
//!   a linear elastic shell at large rotations and small strains. N, M and Q are per unit length of the
//!   reference surface.
//! - **Interpolation.** u_r, u_z and θ linearly between the nodes: angles about one fixed axis add, so
//!   nothing is lost to the size of a rotation. ε_s and γ are taken at the middle of the element, the
//!   point where the tangent t is parallel to the chord of a meridian bent to a circle. At any other
//!   point pure bending would strain the meridian by about κ² L²/24 and lock the thin element. Hoop
//!   strain and curvatures keep the linear element's two Gauss points, so at rest the tangent is its
//!   stiffness.
//! - **Derivatives.** Along θ, t turns into −n and n into t: ∂ε_s/∂θ = −γ and ∂γ/∂θ = 1 + ε_s. The
//!   tangent is exact and symmetric.
//! - **Limits.** Refused with [`Error::Degenerate`], which cuts the increment back: a meridian that has
//!   folded over (t·x′ ≤ 0), one that has reached the axis at an integration point, and nodes a third of
//!   a turn apart, which stand for far more than one straight element can.

use std::f64::consts::PI;

use crate::axishell::{AxiShell, GAUSS, law, recover, spread, symmetric};
use crate::dense::Matrix;
use crate::finite_shell::FiniteResponse;
use crate::frame::Axes;
use crate::shell::{ShellSection, ShellStress};
use crate::{Error, Result};

/// Unknowns of the element: u_r, u_z and θ of each node.
const DOFS: usize = 6;

type Row = [f64; DOFS];
type Square = [Row; DOFS];

/// A two-node axisymmetric shell at finite rotations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FiniteAxiShell {
    reference: AxiShell,
}

/// The middle of the element: its axes, ε_s and γ, and their first and second derivatives.
struct Middle {
    tangent: [f64; 2],
    normal: [f64; 2],
    /// ε_s and γ.
    strain: [f64; 2],
    rows: [Row; 2],
    second: [Square; 2],
}

/// A Gauss point: ε_θ, κ_s, κ_θ, their derivatives, and the one entry of κ_θ's second derivative per
/// Nᵢ Nⱼ.
struct Point {
    n: [f64; 2],
    /// 2π r₀ ds/dξ.
    da: f64,
    hoop: f64,
    bending: [f64; 2],
    hoop_row: Row,
    bending_rows: [Row; 2],
    bend_second: f64,
}

impl FiniteAxiShell {
    /// An element as [`AxiShell::new`] takes it.
    pub fn new(xyz: &[[f64; 3]], section: ShellSection) -> Result<FiniteAxiShell> {
        AxiShell::new(xyz, section).map(|reference| FiniteAxiShell { reference })
    }

    /// The meridian's tangent and normal turned by `theta`.
    fn axes(&self, theta: f64) -> ([f64; 2], [f64; 2]) {
        let (sin, cos) = (libm::sin(theta), libm::cos(theta));
        let (c, s) = (self.reference.c, self.reference.s);
        let t = [c * cos - s * sin, s * cos + c * sin];
        (t, [t[1], -t[0]])
    }

    /// The motion (u_r, u_z, θ per node) of an element that has neither turned over nor crossed the axis.
    fn motion(&self, u: &[[f64; 3]]) -> Result<[[f64; 3]; 2]> {
        let [a, b] = u else { return Err(Error::Invalid(format!("{} nodes' motion for an axisymmetric shell element's 2", u.len()))) };
        if a.iter().chain(b).any(|v| !v.is_finite()) {
            return Err(Error::Invalid("an axisymmetric shell element's motion is not finite".into()));
        }
        if (b[2] - a[2]).abs() >= 2.0 * PI / 3.0 {
            return Err(Error::Degenerate(
                "the axisymmetric shell's nodes have turned against each other by a third of a turn or more; use shorter elements".into(),
            ));
        }
        // A node on the axis stays there, to round-off.
        let slack = f64::EPSILON * self.reference.length;
        if self.reference.r.iter().zip([a, b]).any(|(r, u)| r + u[0] < -slack) {
            return Err(Error::Degenerate("an axisymmetric shell element has crossed the axis".into()));
        }
        Ok([*a, *b])
    }

    fn middle(&self, u: &[[f64; 3]; 2]) -> Result<Middle> {
        let e = &self.reference;
        let d = [-1.0 / e.length, 1.0 / e.length];
        let (t, n) = self.axes(0.5 * (u[0][2] + u[1][2]));
        let x = [e.c + (u[1][0] - u[0][0]) / e.length, e.s + (u[1][1] - u[0][1]) / e.length];
        let (stretch, shear) = (t[0] * x[0] + t[1] * x[1], n[0] * x[0] + n[1] * x[1]);
        if !(stretch > 0.0) {
            return Err(Error::Degenerate("an axisymmetric shell element has folded over".into()));
        }
        let (mut rows, mut second) = ([[0.0; DOFS]; 2], [[[0.0; DOFS]; DOFS]; 2]);
        for i in 0..2 {
            for k in 0..2 {
                rows[0][3 * i + k] = d[i] * t[k];
                rows[1][3 * i + k] = d[i] * n[k];
            }
            rows[0][3 * i + 2] = -0.5 * shear;
            rows[1][3 * i + 2] = 0.5 * stretch;
            for j in 0..2 {
                for k in 0..2 {
                    let (a, b) = (3 * i + k, 3 * j + 2);
                    second[0][a][b] = -0.5 * d[i] * n[k];
                    second[0][b][a] = -0.5 * d[i] * n[k];
                    second[1][a][b] = 0.5 * d[i] * t[k];
                    second[1][b][a] = 0.5 * d[i] * t[k];
                }
                second[0][3 * i + 2][3 * j + 2] = -0.25 * stretch;
                second[1][3 * i + 2][3 * j + 2] = -0.25 * shear;
            }
        }
        Ok(Middle { tangent: t, normal: n, strain: [stretch - 1.0, shear], rows, second })
    }

    fn point(&self, u: &[[f64; 3]; 2], xi: f64) -> Result<Point> {
        let e = &self.reference;
        let n = [(1.0 - xi) / 2.0, (1.0 + xi) / 2.0];
        let r = n[0] * e.r[0] + n[1] * e.r[1];
        let hoop = (n[0] * u[0][0] + n[1] * u[1][0]) / r;
        if !(r > 0.0 && 1.0 + hoop > 0.0) {
            return Err(Error::Degenerate("an axisymmetric shell element has reached the axis".into()));
        }
        let (t, normal) = self.axes(n[0] * u[0][2] + n[1] * u[1][2]);
        let (mut hoop_row, mut bending_rows) = ([0.0; DOFS], [[0.0; DOFS]; 2]);
        for i in 0..2 {
            hoop_row[3 * i] = n[i] / r;
            bending_rows[0][3 * i + 2] = [-1.0, 1.0][i] / e.length;
            bending_rows[1][3 * i + 2] = n[i] * t[0] / r;
        }
        Ok(Point {
            n,
            da: PI * r * e.length,
            hoop,
            bending: [(u[1][2] - u[0][2]) / e.length, (normal[0] - e.s) / r],
            hoop_row,
            bending_rows,
            bend_second: -normal[0] / r,
        })
    }

    /// The internal forces (radial and axial, totals over the circumference) and moments at the nodes'
    /// motion `u` (u_r, u_z and θ per node, node by node), and the 6 × 6 tangent when `tangent`.
    pub fn response(&self, u: &[[f64; 3]], tangent: bool) -> Result<FiniteResponse> {
        let u = self.motion(u)?;
        let (modulus, nu, shear) = self.reference.rigidities();
        let t = self.reference.section.thickness;
        let (stretching, bending) = (modulus * t, modulus * t * t * t / 12.0);
        let m = self.middle(&u)?;
        let mut force = [0.0; DOFS];
        let mut k = [[0.0; DOFS]; DOFS];
        // The meridian's force over the element, and the shear force at one point.
        let mut along = 0.0;
        let points = [self.point(&u, -GAUSS)?, self.point(&u, GAUSS)?];
        let across = shear * m.strain[1] * points.iter().map(|p| p.da).sum::<f64>();
        for p in &points {
            let n = law(m.strain[0], p.hoop, nu).map(|v| stretching * v * p.da);
            let b = law(p.bending[0], p.bending[1], nu).map(|v| bending * v * p.da);
            along += n[0];
            for (i, f) in force.iter_mut().enumerate() {
                *f += n[1] * p.hoop_row[i] + b[0] * p.bending_rows[0][i] + b[1] * p.bending_rows[1][i];
            }
            if !tangent {
                continue;
            }
            for (rows, rigidity) in [([&m.rows[0], &p.hoop_row], stretching), ([&p.bending_rows[0], &p.bending_rows[1]], bending)] {
                for j in 0..DOFS {
                    let stress = law(rows[0][j], rows[1][j], nu);
                    for (i, row) in k.iter_mut().enumerate() {
                        row[j] += rigidity * p.da * (rows[0][i] * stress[0] + rows[1][i] * stress[1]);
                    }
                }
            }
            for i in 0..2 {
                for j in 0..2 {
                    k[3 * i + 2][3 * j + 2] += b[1] * p.bend_second * p.n[i] * p.n[j];
                }
            }
        }
        for (i, f) in force.iter_mut().enumerate() {
            *f += along * m.rows[0][i] + across * m.rows[1][i];
        }
        if force.iter().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("an axisymmetric shell element's forces are not finite".into()));
        }
        if !tangent {
            return Ok(FiniteResponse { force: force.to_vec(), tangent: None });
        }
        let area: f64 = points.iter().map(|p| p.da).sum();
        for (i, row) in k.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v += shear * area * m.rows[1][i] * m.rows[1][j] + along * m.second[0][i][j] + across * m.second[1][i][j];
            }
        }
        symmetric(&mut k);
        if k.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("an axisymmetric shell element's stiffness is not finite".into()));
        }
        let mut out = Matrix::zeros(DOFS);
        for (i, row) in k.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                out.add(i, j, *v);
            }
        }
        Ok(FiniteResponse { force: force.to_vec(), tangent: Some(out) })
    }

    /// The initial-stress stiffness at rest, 12 × 12 as [`AxiShell::stiffness`], under a preload's section forces per
    /// node as [`ShellStress::forces`] reports them: the second derivatives of ε_s, γ and κ_θ along the nodes' motion,
    /// times N_s, Q and M_θ. The other strains are linear in it.
    pub(crate) fn initial_stress(reference: AxiShell, forces: &[[f64; 8]]) -> Result<Matrix> {
        let [a, b] = forces else {
            return Err(Error::Invalid(format!("{} section forces for an axisymmetric shell element's 2 nodes", forces.len())));
        };
        if a.iter().chain(b).any(|v| !v.is_finite()) {
            return Err(Error::Invalid("section forces must be finite".into()));
        }
        let e = FiniteAxiShell { reference };
        let rest = [[0.0; 3]; 2];
        let m = e.middle(&rest)?;
        let mut k = [[0.0; DOFS]; DOFS];
        for xi in [-GAUSS, GAUSS] {
            let p = e.point(&rest, xi)?;
            // The nodal values lie on the line through the Gauss points' own.
            let at = |c: usize| p.da * (p.n[0] * a[c] + p.n[1] * b[c]);
            let (along, across, hoop) = (at(0), at(6), at(4));
            for (i, row) in k.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v += along * m.second[0][i][j] + across * m.second[1][i][j];
                }
            }
            for i in 0..2 {
                for j in 0..2 {
                    k[3 * i + 2][3 * j + 2] += hoop * p.bend_second * p.n[i] * p.n[j];
                }
            }
        }
        symmetric(&mut k);
        if k.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("an axisymmetric shell element's initial-stress stiffness is not finite".into()));
        }
        Ok(spread(&k))
    }

    /// Section forces and stresses at the nodes, as [`AxiShell::stresses`] gives them, along the axes
    /// the middle of the element has turned to.
    pub fn stresses(&self, u: &[[f64; 3]]) -> Result<ShellStress> {
        let u = self.motion(u)?;
        let (modulus, nu, shear) = self.reference.rigidities();
        let t = self.reference.section.thickness;
        let m = self.middle(&u)?;
        let (mut n, mut b) = ([[0.0; 2]; 2], [[0.0; 2]; 2]);
        for (g, xi) in [-GAUSS, GAUSS].into_iter().enumerate() {
            let p = self.point(&u, xi)?;
            n[g] = law(m.strain[0], p.hoop, nu).map(|v| modulus * t * v);
            b[g] = law(p.bending[0], p.bending[1], nu).map(|v| modulus * t * t * t / 12.0 * v);
        }
        let axes: Axes = [[m.tangent[0], m.tangent[1], 0.0], [0.0, 0.0, 1.0], [m.normal[0], m.normal[1], 0.0]];
        let out = recover(t, axes, shear * m.strain[1], n, b);
        if out.top.iter().chain(&out.middle).chain(&out.bottom).flatten().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("an axisymmetric shell element's stresses are not finite".into()));
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::Elastic;

    const STEEL: Elastic = Elastic::Isotropic { young: 2.0e11, poisson: 0.3 };
    /// Where the element's unknowns sit among the linear element's twelve.
    const LINEAR: [usize; 6] = [0, 1, 5, 6, 7, 11];

    fn section(t: f64) -> ShellSection {
        ShellSection::new(t, 0.0, &STEEL).unwrap()
    }

    fn cases() -> [[[f64; 3]; 2]; 4] {
        [
            [[1.0, 0.0, 0.0], [1.0, 0.3, 0.0]],
            [[0.5, 0.2, 0.0], [1.3, 0.9, 0.0]],
            [[0.0, 1.0, 0.0], [0.4, 0.95, 0.0]],
            [[2.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        ]
    }

    fn largest(k: &Matrix) -> f64 {
        k.data.iter().fold(0.0, |m, v| m.max(v.abs()))
    }

    /// At rest: no force, and the linear element's stiffness; small motions give its section forces.
    #[test]
    fn small_displacements_give_the_linear_element() {
        for xyz in cases() {
            let linear = AxiShell::new(&xyz, section(0.05)).unwrap();
            let e = FiniteAxiShell::new(&xyz, section(0.05)).unwrap();
            let rest = e.response(&[[0.0; 3]; 2], true).unwrap();
            let (k, k0) = (rest.tangent.unwrap(), linear.stiffness().unwrap());
            let scale = largest(&k0);
            // The strains at rest are round-off.
            assert!(rest.force.iter().all(|f| f.abs() < 1e-13 * scale), "{:?} of {scale}", rest.force);
            for (i, gi) in LINEAR.into_iter().enumerate() {
                for (j, gj) in LINEAR.into_iter().enumerate() {
                    assert!((k.get(i, j) - k0.get(gi, gj)).abs() < 1e-12 * scale, "{xyz:?} ({i}, {j})");
                }
            }
            let u = [[1e-7, -3e-7, 2e-7], [4e-7, 2e-7, -5e-7]];
            let mut twelve = vec![0.0; 12];
            for (g, v) in LINEAR.into_iter().zip(u.iter().flatten()) {
                twelve[g] = *v;
            }
            let (a, b) = (e.stresses(&u).unwrap(), linear.stresses(&twelve).unwrap());
            for (x, y) in [(&a.top, &b.top), (&a.middle, &b.middle), (&a.bottom, &b.bottom)] {
                let size = y.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
                assert!(x.iter().flatten().zip(y.iter().flatten()).all(|(p, q)| (p - q).abs() < 1e-4 * size), "{xyz:?}: {x:?} vs {y:?}");
            }
        }
    }

    #[test]
    fn the_tangent_matches_central_differences() {
        let u = [[0.05, -0.03, 0.7], [0.12, 0.07, 1.1]];
        for xyz in cases() {
            let e = FiniteAxiShell::new(&xyz, section(0.05)).unwrap();
            let k = e.response(&u, true).unwrap().tangent.unwrap();
            let scale = largest(&k);
            let h = 1e-6;
            for dof in 0..6 {
                let moved = |sign: f64| {
                    let mut u = u;
                    u[dof / 3][dof % 3] += sign * h;
                    e.response(&u, false).unwrap().force
                };
                let (plus, minus) = (moved(1.0), moved(-1.0));
                for row in 0..6 {
                    let want = (plus[row] - minus[row]) / (2.0 * h);
                    assert!((k.get(row, dof) - want).abs() < 1e-7 * scale, "{xyz:?} ({row}, {dof}): {} vs {want}", k.get(row, dof));
                    assert_eq!(k.get(row, dof), k.get(dof, row));
                }
            }
        }
    }

    /// The initial-stress stiffness works on a motion as the preload does on what the strains are of second order in it.
    #[test]
    fn the_initial_stress_stiffness_is_the_preload_on_the_second_order_strains() {
        let forces = [[3.0, 5.0, 0.0, 0.2, -0.7, 0.0, 1.5, 0.0], [-1.0, 2.0, 0.0, 0.4, 0.9, 0.0, 1.5, 0.0]];
        let motion = [[0.3, -0.2, 0.5], [-0.1, 0.4, -0.3]];
        let h = 1e-3;
        for xyz in cases() {
            let e = FiniteAxiShell::new(&xyz, section(0.05)).unwrap();
            let k = e.reference.geometric_stiffness(&forces).unwrap();
            let v: Vec<f64> = motion.iter().flatten().copied().collect();
            let mut own = 0.0;
            for (i, gi) in LINEAR.into_iter().enumerate() {
                for (j, gj) in LINEAR.into_iter().enumerate() {
                    own += v[i] * k.get(gi, gj) * v[j];
                    assert_eq!(k.get(gi, gj), k.get(gj, gi));
                }
            }
            let moved = |s: f64| motion.map(|n| n.map(|v| s * v));
            let mut want = 0.0;
            for xi in [-GAUSS, GAUSS] {
                let p = e.point(&moved(0.0), xi).unwrap();
                let at = |c: usize| p.da * (p.n[0] * forces[0][c] + p.n[1] * forces[1][c]);
                let second = |f: &dyn Fn(f64) -> f64| (f(h) + f(-h) - 2.0 * f(0.0)) / (h * h);
                want += at(0) * second(&|s| e.middle(&moved(s)).unwrap().strain[0])
                    + at(6) * second(&|s| e.middle(&moved(s)).unwrap().strain[1])
                    + at(4) * second(&|s| e.point(&moved(s), xi).unwrap().bending[1]);
            }
            assert!((own - want).abs() < 1e-5 * want.abs().max(1.0), "{xyz:?}: {own} vs {want}");
            assert!(e.reference.geometric_stiffness(&forces[1..]).is_err());
            assert!(e.reference.geometric_stiffness(&[[f64::NAN; 8]; 2]).is_err());
        }
        // Finite forces over a wide element's circumference overflow.
        let wide = AxiShell::new(&[[1e3, 0.0, 0.0], [1e3, 0.3, 0.0]], section(0.05)).unwrap();
        assert!(wide.geometric_stiffness(&[[f64::MAX; 8]; 2]).is_err());
    }

    /// An element that keeps its length, its nodes turned equally from it to either side: the meridian is bent and not
    /// strained, at any turn.
    #[test]
    fn pure_bending_does_not_strain_the_meridian() {
        // Far from the axis the hoop takes no part.
        let (r, length) = (1e6, 2.0);
        let e = FiniteAxiShell::new(&[[r, 0.0, 0.0], [r + length, 0.0, 0.0]], section(0.05)).unwrap();
        for turn in [0.1, 0.8, 1.9] {
            // The element at its length, inclined by half the turn.
            let half = 0.5 * turn;
            let u = [[0.0; 3], [length * (libm::cos(half) - 1.0), length * libm::sin(half), turn]];
            let forces = e.stresses(&u).unwrap().forces;
            let moment = 2.0e11 / (1.0 - 0.09) * 0.05f64.powi(3) / 12.0 * turn / length;
            for f in forces {
                assert!((f[3] - moment).abs() < 1e-5 * moment, "{turn}: {f:?} vs {moment}");
                assert!((f[0].abs() + f[6].abs()) * 0.05 < 1e-2 * moment, "{turn}: {f:?}");
            }
        }
    }

    #[test]
    fn bad_input_is_an_error() {
        let e = FiniteAxiShell::new(&cases()[1], section(0.05)).unwrap();
        assert!(e.response(&[[0.0; 3]; 3], true).is_err());
        assert!(e.response(&[[f64::NAN; 3], [0.0; 3]], true).is_err());
        let degenerate = |u: [[f64; 3]; 2]| {
            assert!(matches!(e.response(&u, true), Err(Error::Degenerate(_))), "{u:?}");
            assert!(e.stresses(&u).is_err(), "{u:?}");
        };
        // Turned over against its chord, past the axis whole or with one node only, and twisted by over a third of a turn.
        degenerate([[0.0, 0.0, PI], [0.0, 0.0, PI]]);
        degenerate([[-2.0, 0.0, 0.0], [-2.0, 0.0, 0.0]]);
        degenerate([[-0.6, 0.0, 0.0], [0.0; 3]]);
        degenerate([[0.0; 3], [0.0, 0.0, 2.2]]);
        assert!(FiniteAxiShell::new(&[[0.0; 3], [0.0, 1.0, 0.0]], section(0.05)).is_err());
    }
}
