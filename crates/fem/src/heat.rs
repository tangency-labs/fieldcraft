//! Heat conduction kernels: conductivity, heat capacity, internal heat sources, surface fluxes and
//! convection, and the heat flux at the integration points.
//!
//! The Galerkin form of transient conduction ρc Ṫ = ∇·(k∇T) + Q with flux and convection on the
//! boundary (Zienkiewicz, Taylor & Zhu 2013, §3.2 and ch. 7 of vol. 1; Hughes 2000, ch. 1, §8.1)
//! gives, element by element, with one temperature per node ([`ElementDofs`] `TEMPERATURE`):
//! - conductivity K = ∫ ∇Nᵀ k ∇N dV, k the diagonal conductivity in the global axes (the
//!   material axes until orientations land), integrated with the element's full rule;
//! - capacity C = ∫ ρc N Nᵀ dV with the mass rule (consistent);
//! - source f = ∫ N Q dV;
//! - on faces: a flux q into the body gives f = ∫ N q dA; convection with film coefficient h to a
//!   sink at T∞ adds h ∫ N Nᵀ dA to K and h T∞ ∫ N dA to f.
//!
//! A thermoelectric conductor of Seebeck coefficient S carrying the current density J has the heat
//! flux q = S T J − k∇T and the source J·E = J²/σ + S J·∇T (L. D. Landau, E. M. Lifshitz, *Electrodynamics
//! of Continuous Media*, 2nd ed., Pergamon 1984, §26). Weighted by N, S T J and S J·∇T together give
//! −P T with P = ∫ S J·∇(Nᵢ Nⱼ) dV, symmetric for any J ([`Conduction::carried`]), and J²/σ the source
//! ([`Conduction::source_at`]).
//!
//! Faces are integrated on their own (possibly curved) geometry with the model's face rule
//! (the one pressures use), exact for N Nᵀ on flat faces.

use fieldcraft_model::ElementKind;

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::dof::{DofSet, ElementDofs};
use crate::element::{ElementType, element_type};
use crate::quadrature::Rule;
use crate::{Error, Result};

/// What a heat conduction element carries: one temperature per node.
pub const HEAT_DOFS: ElementDofs = ElementDofs::new(DofSet::TEMPERATURE);

/// The heat flux −k∇T at one integration point.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PointFlux {
    pub xyz: [f64; 3],
    pub flux: [f64; 3],
}

/// A solid element conducting heat.
#[derive(Debug, Clone, Copy)]
pub struct Conduction<'a> {
    pub ty: &'static ElementType,
    basis: Basis,
    xyz: &'a [[f64; 3]],
}

impl<'a> Conduction<'a> {
    pub fn new(kind: ElementKind, xyz: &'a [[f64; 3]]) -> Result<Conduction<'a>> {
        let ty = element_type(kind)?;
        if xyz.len() != ty.nodes {
            return Err(Error::Invalid(format!("a {} element has {} nodes, got {}", kind.name(), ty.nodes, xyz.len())));
        }
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        Ok(Conduction { ty, basis: Basis::of(kind), xyz })
    }

    /// Visit the points of `rule`: shape values, physical gradients and the weight w det J.
    fn each(&self, rule: Rule, mut visit: impl FnMut(&[f64], &[[f64; 3]], f64)) -> Result<()> {
        for p in rule.points() {
            let s = self.basis.eval(p.xi);
            let g = self.basis.gradients(&s, self.xyz)?;
            visit(s.values(), g.gradients(), g.det * p.weight);
        }
        Ok(())
    }

    /// K = ∫ ∇Nᵀ k ∇N dV, n × n.
    pub fn conductivity(&self, k: [f64; 3]) -> Result<Matrix> {
        let mut m = Matrix::zeros(self.ty.nodes);
        self.each(self.ty.full, |_, g, w| {
            for (i, gi) in g.iter().enumerate() {
                for (j, gj) in g.iter().enumerate() {
                    m.add(i, j, w * (k[0] * gi[0] * gj[0] + k[1] * gi[1] * gj[1] + k[2] * gi[2] * gj[2]));
                }
            }
        })?;
        Ok(m)
    }

    /// C = ∫ ρc N Nᵀ dV, n × n; `capacity` is ρc (energy per volume per temperature).
    pub fn capacity(&self, capacity: f64) -> Result<Matrix> {
        let mut m = Matrix::zeros(self.ty.nodes);
        self.each(self.ty.mass, |n, _, w| {
            for (i, a) in n.iter().enumerate() {
                for (j, b) in n.iter().enumerate() {
                    m.add(i, j, w * capacity * a * b);
                }
            }
        })?;
        Ok(m)
    }

    /// f = ∫ N Q dV for a uniform heat source Q per volume.
    pub fn source(&self, q: f64) -> Result<Vec<f64>> {
        let mut f = vec![0.0; self.ty.nodes];
        self.each(self.ty.mass, |n, _, w| {
            for (fi, ni) in f.iter_mut().zip(n) {
                *fi += w * q * ni;
            }
        })?;
        Ok(f)
    }

    /// f = ∫ N ∇φ·k ∇φ dV for nodal potentials `t`: the heat a current driven by them dissipates, k
    /// the electrical conductivity. At the points of [`Conduction::conductivity`], so that the
    /// entries sum to tᵀ K t.
    pub fn dissipation(&self, k: [f64; 3], t: &[f64]) -> Result<Vec<f64>> {
        if t.len() != self.ty.nodes {
            return Err(Error::Invalid(format!("{} potentials for a {}-node element", t.len(), self.ty.nodes)));
        }
        let mut f = vec![0.0; self.ty.nodes];
        self.each(self.ty.full, |n, g, w| {
            let mut grad = [0.0; 3];
            for (gi, ti) in g.iter().zip(t) {
                for c in 0..3 {
                    grad[c] += gi[c] * ti;
                }
            }
            let density = k[0] * grad[0] * grad[0] + k[1] * grad[1] * grad[1] + k[2] * grad[2] * grad[2];
            for (fi, ni) in f.iter_mut().zip(n) {
                *fi += w * density * ni;
            }
        })?;
        Ok(f)
    }

    /// The temperatures `t` at the full rule's points.
    pub fn values(&self, t: &[f64]) -> Result<Vec<f64>> {
        if t.len() != self.ty.nodes {
            return Err(Error::Invalid(format!("{} temperatures for a {}-node element", t.len(), self.ty.nodes)));
        }
        let mut out = Vec::new();
        self.each(self.ty.full, |n, _, _| out.push(n.iter().zip(t).map(|(n, t)| n * t).sum::<f64>()))?;
        Ok(out)
    }

    /// f = ∫ N Q dV for a heat source given at the full rule's points.
    pub fn source_at(&self, q: &[f64]) -> Result<Vec<f64>> {
        let mut f = vec![0.0; self.ty.nodes];
        let mut q = q.iter();
        let mut missing = false;
        self.each(self.ty.full, |n, _, w| match q.next() {
            Some(q) => f.iter_mut().zip(n).for_each(|(f, n)| *f += w * q * n),
            None => missing = true,
        })?;
        if missing || q.next().is_some() {
            return Err(Error::Invalid("a heat source needs one value per integration point".into()));
        }
        Ok(f)
    }

    /// P = ∫ v·∇(Nᵢ Nⱼ) dV, n × n and symmetric, for v given at the full rule's points: with v the
    /// Peltier flux per kelvin S J, P T is the heat ∫ ∇N·(S J T) + N S J·∇T dV that a current
    /// carries and converts ([`crate::heat`]).
    pub fn carried(&self, v: &[[f64; 3]]) -> Result<Matrix> {
        let mut m = Matrix::zeros(self.ty.nodes);
        let mut v = v.iter();
        let mut missing = false;
        self.each(self.ty.full, |n, g, w| {
            let Some(v) = v.next() else {
                missing = true;
                return;
            };
            let along: Vec<f64> = g.iter().map(|g| v[0] * g[0] + v[1] * g[1] + v[2] * g[2]).collect();
            for (i, (ni, ai)) in n.iter().zip(&along).enumerate() {
                for (j, (nj, aj)) in n.iter().zip(&along).enumerate() {
                    m.add(i, j, w * (ni * aj + nj * ai));
                }
            }
        })?;
        if missing || v.next().is_some() {
            return Err(Error::Invalid("a carried heat needs one flux per integration point".into()));
        }
        Ok(m)
    }

    /// The heat flux −k∇T at the full rule's points for nodal temperatures `t`.
    pub fn flux(&self, k: [f64; 3], t: &[f64]) -> Result<Vec<PointFlux>> {
        if t.len() != self.ty.nodes {
            return Err(Error::Invalid(format!("{} temperatures for a {}-node element", t.len(), self.ty.nodes)));
        }
        let mut out = Vec::new();
        self.each(self.ty.full, |n, g, _| {
            let (mut grad, mut xyz) = ([0.0; 3], [0.0; 3]);
            for ((gi, ti), (ni, xi)) in g.iter().zip(t).zip(n.iter().zip(self.xyz)) {
                for c in 0..3 {
                    grad[c] += gi[c] * ti;
                    xyz[c] += ni * xi[c];
                }
            }
            out.push(PointFlux { xyz, flux: [0, 1, 2].map(|c| -k[c] * grad[c]) });
        })?;
        Ok(out)
    }
}

/// Visit the points of a face (node coordinates in the face's node order): shape values and
/// the area weight, with the model's face rule ([`fieldcraft_model::nodal::integrate_face`], the
/// one pressures and tractions use).
fn each_face_point(xyz: &[[f64; 3]], mut visit: impl FnMut(&[f64], f64)) -> Result<()> {
    let mut collapsed = false;
    fieldcraft_model::nodal::integrate_face(xyz, |n, nda| {
        let area = (nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]).sqrt();
        collapsed |= !(area > 0.0 && area.is_finite());
        visit(n, area);
    })
    .map_err(|e| Error::Invalid(e.to_string()))?;
    if collapsed {
        return Err(Error::Degenerate("a face is collapsed (zero area)".into()));
    }
    Ok(())
}

/// ∫ N dA for every node of a face: the nodal shares of a uniform flux.
pub fn face_weights(xyz: &[[f64; 3]]) -> Result<Vec<f64>> {
    let mut f = vec![0.0; xyz.len()];
    each_face_point(xyz, |n, w| {
        for (fi, ni) in f.iter_mut().zip(n) {
            *fi += w * ni;
        }
    })?;
    Ok(f)
}

/// h ∫ N Nᵀ dA for a face: the conductivity convection adds.
pub fn face_film(xyz: &[[f64; 3]], film: f64) -> Result<Matrix> {
    let mut m = Matrix::zeros(xyz.len());
    each_face_point(xyz, |n, w| {
        for (i, a) in n.iter().enumerate() {
            for (j, b) in n.iter().enumerate() {
                m.add(i, j, w * film * a * b);
            }
        }
    })?;
    Ok(m)
}

/// Radiation from a face at nodal temperatures `t` (absolute, the face's node order) to an
/// ambient at `ambient`, with `es` = ε σ: the heat each node loses, ∫ N ε σ (T⁴ − T_amb⁴) dA, and
/// its tangent ∫ N Nᵀ 4 ε σ T³ dA, with T = Σ N T_j at the face's points (consistent, as the
/// film's ∫ N Nᵀ). A point temperature below zero is taken as zero, so the tangent stays
/// positive semi-definite while a Newton iterate passes through it.
pub fn face_radiation(xyz: &[[f64; 3]], t: &[f64], es: f64, ambient: f64) -> Result<(Vec<f64>, Matrix)> {
    if t.len() != xyz.len() {
        return Err(Error::Invalid(format!("a face of {} nodes has {} temperatures", xyz.len(), t.len())));
    }
    let mut loss = vec![0.0; xyz.len()];
    let mut m = Matrix::zeros(xyz.len());
    let a4 = ambient.powi(4);
    each_face_point(xyz, |n, w| {
        let tp = n.iter().zip(t).map(|(n, t)| n * t).sum::<f64>().max(0.0);
        let q = es * (tp.powi(4) - a4);
        let h = 4.0 * es * tp.powi(3);
        for (i, a) in n.iter().enumerate() {
            if let Some(l) = loss.get_mut(i) {
                *l += w * a * q;
            }
            for (j, b) in n.iter().enumerate() {
                m.add(i, j, w * h * a * b);
            }
        }
    })?;
    Ok((loss, m))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shape::{HEX_CORNERS, TET_CORNERS};

    fn box_hex(a: [f64; 3]) -> Vec<[f64; 3]> {
        HEX_CORNERS.iter().map(|c| [0, 1, 2].map(|k| (c[k] + 1.0) / 2.0 * a[k])).collect()
    }

    #[test]
    fn conductivity_rows_sum_to_zero_and_reproduce_a_linear_field() {
        // A uniform gradient G in a 2 × 1 × 3 box: K T = boundary flux, zero at interior
        // balance; here check K·1 = 0 and Tᵀ K T = k |G|² V.
        let xyz = box_hex([2.0, 1.0, 3.0]);
        for kind in [ElementKind::Hex8] {
            let e = Conduction::new(kind, &xyz).unwrap();
            let k = [2.0, 3.0, 5.0];
            let m = e.conductivity(k).unwrap();
            let ones = vec![1.0; 8];
            assert!(m.mul_vec(&ones).iter().all(|v| v.abs() < 1e-12));
            let g = [0.3, -0.7, 0.2];
            let t: Vec<f64> = xyz.iter().map(|x| g[0] * x[0] + g[1] * x[1] + g[2] * x[2]).collect();
            let kt = m.mul_vec(&t);
            let energy: f64 = kt.iter().zip(&t).map(|(a, b)| a * b).sum();
            let exact = (k[0] * g[0] * g[0] + k[1] * g[1] * g[1] + k[2] * g[2] * g[2]) * 6.0;
            assert!((energy - exact).abs() < 1e-12 * exact, "{energy} vs {exact}");
            let fl = e.flux(k, &t).unwrap();
            for p in fl {
                for c in 0..3 {
                    assert!((p.flux[c] + k[c] * g[c]).abs() < 1e-13);
                }
            }
        }
    }

    /// The rows of P sum to ∫ S J·∇Nⱼ dV, so that Σ P T is the heat ∫ S J·∇T dV converted; P is
    /// symmetric, and Tᵀ P T = ∫ v·∇(T²) dV: 2 v ΔT T̄ A for a T linear along v on a box.
    #[test]
    fn the_carried_heat_is_symmetric_and_sums_to_what_is_converted() {
        for (corner, exact) in [([2.0, 1.0, 3.0], true), ([2.4, 1.3, 3.2], false)] {
            let mut xyz = box_hex([2.0, 1.0, 3.0]);
            xyz[6] = corner;
            let e = Conduction::new(ElementKind::Hex8, &xyz).unwrap();
            let points = e.flux([1.0; 3], &[0.0; 8]).unwrap();
            let v: Vec<[f64; 3]> = points.iter().map(|_| [5.0, 0.0, 0.0]).collect();
            let p = e.carried(&v).unwrap();
            let t: Vec<f64> = xyz.iter().map(|x| 300.0 + 10.0 * x[0]).collect();
            for i in 0..8 {
                for j in 0..8 {
                    assert!((p.data[8 * i + j] - p.data[8 * j + i]).abs() < 1e-12);
                }
            }
            // ∫ v·∇T dV = 5 · 10 · V, with V the element's own volume.
            let volume: f64 = e.source_at(&vec![1.0; points.len()]).unwrap().iter().sum();
            let heat: f64 = p.mul_vec(&t).iter().sum();
            assert!((heat - 50.0 * volume).abs() < 1e-9 * heat, "{heat} {volume}");
            if exact {
                let energy: f64 = p.mul_vec(&t).iter().zip(&t).map(|(a, b)| a * b).sum();
                assert!((volume - 6.0).abs() < 1e-12 && (energy - 5.0 * 3.0 * (320.0 * 320.0 - 300.0 * 300.0)).abs() < 1e-9 * energy, "{energy}");
            }
            for (x, t) in points.iter().zip(e.values(&t).unwrap()) {
                assert!((t - 300.0 - 10.0 * x.xyz[0]).abs() < 1e-10);
            }
            assert!(e.carried(&v[1..]).is_err() && e.source_at(&vec![1.0; points.len() + 1]).is_err() && e.values(&t[1..]).is_err());
        }
    }

    /// The heat of a current sums to φᵀ K φ even on a distorted element, and is σ |∇φ|² V for a
    /// uniform gradient.
    #[test]
    fn dissipation_sums_to_the_energy_of_the_conductance() {
        let mut xyz = box_hex([2.0, 1.0, 3.0]);
        let linear: Vec<f64> = xyz.iter().map(|x| 0.5 * x[0] - x[2]).collect();
        let q = Conduction::new(ElementKind::Hex8, &xyz).unwrap().dissipation([4.0; 3], &linear).unwrap();
        assert!((q.iter().sum::<f64>() - 4.0 * 1.25 * 6.0).abs() < 1e-12 && q.iter().all(|v| (v - 3.75).abs() < 1e-12), "{q:?}");
        xyz[6] = [2.4, 1.3, 3.2];
        let e = Conduction::new(ElementKind::Hex8, &xyz).unwrap();
        let phi = [0.0, 1.0, -2.0, 0.5, 3.0, 0.1, 0.7, -1.0];
        let energy: f64 = e.conductivity([4.0; 3]).unwrap().mul_vec(&phi).iter().zip(&phi).map(|(a, b)| a * b).sum();
        let heat: f64 = e.dissipation([4.0; 3], &phi).unwrap().iter().sum();
        assert!((heat - energy).abs() < 1e-12 * energy, "{heat} vs {energy}");
        assert!(e.dissipation([4.0; 3], &phi[..3]).is_err());
    }

    #[test]
    fn capacity_and_source_integrate_the_volume() {
        let tet: Vec<[f64; 3]> = TET_CORNERS.iter().map(|c| [2.0 * c[0], 3.0 * c[1], c[2]]).collect();
        let e = Conduction::new(ElementKind::Tet4, &tet).unwrap();
        let v = 1.0;
        let c = e.capacity(4.0).unwrap();
        assert!((c.data.iter().sum::<f64>() - 4.0 * v).abs() < 1e-13);
        assert!((c.get(0, 0) - 4.0 * v / 10.0).abs() < 1e-13 && (c.get(0, 1) - 4.0 * v / 20.0).abs() < 1e-13);
        let f = e.source(3.0).unwrap();
        assert!(f.iter().all(|x| (x - 0.75).abs() < 1e-13), "{f:?}");
        assert!(Conduction::new(ElementKind::Tet4, &tet[..3]).is_err());
        assert!(e.flux([1.0; 3], &[0.0; 3]).is_err());
    }

    #[test]
    fn face_weights_and_film() {
        let quad = [[0., 0., 0.], [2., 0., 0.], [2., 3., 0.], [0., 3., 0.]];
        let w = face_weights(&quad).unwrap();
        assert!(w.iter().all(|x| (x - 1.5).abs() < 1e-14));
        let m = face_film(&quad, 2.0).unwrap();
        // h A / 9 on the diagonal of a bilinear rectangle, sum h A.
        assert!((m.data.iter().sum::<f64>() - 12.0).abs() < 1e-12);
        assert!((m.get(0, 0) - 2.0 * 6.0 / 9.0).abs() < 1e-13);
        let mut t6 = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            t6.push([0, 1, 2].map(|k| (t6[a][k] + t6[b][k]) / 2.0));
        }
        let w = face_weights(&t6).unwrap();
        for (i, x) in w.iter().enumerate() {
            let want = if i < 3 { 0.0 } else { 0.5 / 3.0 };
            assert!((x - want).abs() < 1e-14, "{i}: {x}");
        }
        assert!(face_weights(&quad[..2]).is_err());
        assert!(face_weights(&[[0.0; 3]; 4]).is_err());
        assert!(face_film(&[[f64::NAN, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], 1.0).is_err());
    }

    #[test]
    fn face_radiation_integrates_the_quartic_and_its_tangent() {
        // A uniform 400 on a 2 × 3 rectangle radiating to 300: loss ε σ (400⁴ − 300⁴) A, shared
        // as the flux weights; the tangent is the film at h = 4 ε σ 400³.
        let quad = [[0., 0., 0.], [2., 0., 0.], [2., 3., 0.], [0., 3., 0.]];
        let es = 0.5;
        let (loss, tangent) = face_radiation(&quad, &[400.0; 4], es, 300.0).unwrap();
        let total = es * (400f64.powi(4) - 300f64.powi(4)) * 6.0;
        assert!((loss.iter().sum::<f64>() - total).abs() < 1e-12 * total);
        assert!(loss.iter().all(|l| (l - total / 4.0).abs() < 1e-12 * total));
        let film = face_film(&quad, 4.0 * es * 400f64.powi(3)).unwrap();
        for (a, b) in tangent.data.iter().zip(&film.data) {
            assert!((a - b).abs() < 1e-12 * b.abs().max(1.0));
        }
        // The tangent is the derivative of the loss: a central difference on one node.
        let t = [380.0, 410.0, 395.0, 420.0];
        let (_, j) = face_radiation(&quad, &t, es, 300.0).unwrap();
        let d = 1e-3;
        let mut up = t;
        up[2] += d;
        let mut down = t;
        down[2] -= d;
        let (lu, _) = face_radiation(&quad, &up, es, 300.0).unwrap();
        let (ld, _) = face_radiation(&quad, &down, es, 300.0).unwrap();
        for i in 0..4 {
            let fd = (lu[i] - ld[i]) / (2.0 * d);
            assert!((fd - j.get(i, 2)).abs() < 1e-6 * j.get(i, 2).abs(), "{i}: {fd} vs {}", j.get(i, 2));
        }
        // Below zero the face neither radiates as T⁴ nor stiffens.
        let (cold, j) = face_radiation(&quad, &[-50.0; 4], es, 0.0).unwrap();
        assert!(cold.iter().all(|l| *l == 0.0) && j.data.iter().all(|v| *v == 0.0));
        assert!(face_radiation(&quad, &[1.0; 3], es, 0.0).is_err());
    }
}
