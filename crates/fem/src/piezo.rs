//! Linear piezoelectricity of poled ceramics: a solid that strains in an electric field and
//! charges under stress.
//!
//! The constitutive law is that of ANSI/IEEE Std 176-1987, *IEEE Standard on Piezoelectricity*
//! (§2.4), with the electric field E = −∇φ:
//!
//! ```text
//! σ = D ε − eᵀ E,    𝔻 = e ε + εˢ E,    e = d D,    εˢ = εᵀ − d D dᵀ
//! ```
//!
//! D is the stiffness at constant field, d the strain per field, εᵀ the permittivity at constant
//! stress, which data sheets give, and εˢ the one at constant strain. A poled ceramic is the same
//! in every direction across its poling axis n (class 6mm), so for any E
//!
//! ```text
//! d·E = (n·E) [d₃₃ n nᵀ + d₃₁ (I − n nᵀ)] + ½ d₁₅ (n E⊥ᵀ + E⊥ nᵀ),    E⊥ = E − (n·E) n
//! ```
//!
//! With the potential on the element's own shape functions N (H. Allik, T. J. R. Hughes, "Finite
//! element method for piezoelectric vibration", *Int. J. Numer. Meth. Engng* 2:151–157, 1970), the
//! element adds C = ∫ Bᵀ eᵀ ∇N dV and P = ∫ ∇Nᵀ εˢ ∇N dV to its stiffness:
//!
//! ```text
//! K u + C φ = f,    Cᵀ u − P φ = −q
//! ```
//!
//! where q is the free charge on the electrodes.

use crate::dense::Matrix;
use crate::element::{Formulation, Solid, b_block};
use crate::material::Elasticity;
use crate::plane::{Plane, Theory};
use crate::quadrature::Rule;
use crate::{Error, Result};

/// The constants of a poled ceramic (SI).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Constants {
    /// Strain across the poling axis per field along it, m/V.
    pub d31: f64,
    /// Strain along the poling axis per field along it, m/V.
    pub d33: f64,
    /// Shear strain per field across the poling axis, m/V.
    pub d15: f64,
    /// Permittivities at constant stress across and along the poling axis, F/m.
    pub permittivity: [f64; 2],
    /// The poling axis, of any length.
    pub poling: [f64; 3],
}

/// A ceramic's law in global axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ceramic {
    /// e: stress (xx, yy, zz, xy, xz, yz) per field along X, Y and Z, C/m².
    pub stress: [[f64; 6]; 3],
    /// εˢ, the permittivity at constant strain, F/m.
    pub permittivity: [[f64; 3]; 3],
}

impl Ceramic {
    /// The law of a ceramic of stiffness `d` at constant field.
    pub fn new(d: &Elasticity, c: &Constants) -> Result<Ceramic> {
        let numbers = [c.d31, c.d33, c.d15, c.permittivity[0], c.permittivity[1]];
        if numbers.iter().chain(&c.poling).any(|v| !v.is_finite()) {
            return Err(Error::Invalid("the piezoelectric constants must be finite numbers".into()));
        }
        if !c.permittivity.iter().all(|v| *v > 0.0) {
            return Err(Error::Invalid(format!("the permittivities must be positive, got {:?} F/m", c.permittivity)));
        }
        let largest = c.poling.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        if !(largest > 0.0) {
            return Err(Error::Invalid("the poling axis has no length".into()));
        }
        let n = c.poling.map(|v| v / largest);
        let length = n.iter().map(|v| v * v).sum::<f64>().sqrt();
        let n = n.map(|v| v / length);

        let mut strain = [[0.0; 6]; 3];
        for (k, row) in strain.iter_mut().enumerate() {
            let along = n[k];
            let across = [0, 1, 2].map(|i| f64::from(u8::from(i == k)) - along * n[i]);
            let s = |i: usize, j: usize| {
                let same = f64::from(u8::from(i == j));
                along * (c.d33 * n[i] * n[j] + c.d31 * (same - n[i] * n[j])) + 0.5 * c.d15 * (n[i] * across[j] + n[j] * across[i])
            };
            *row = [s(0, 0), s(1, 1), s(2, 2), 2.0 * s(0, 1), 2.0 * s(0, 2), 2.0 * s(1, 2)];
        }
        let stress = strain.map(|row| crate::material::stress(d, &row));
        let mut permittivity = [[0.0; 3]; 3];
        for (i, row) in permittivity.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                let same = f64::from(u8::from(i == j));
                let free = c.permittivity[0] * (same - n[i] * n[j]) + c.permittivity[1] * n[i] * n[j];
                // Both halves of d D dᵀ, so the matrix is exactly symmetric.
                let work = |a: usize, b: usize| strain[a].iter().zip(&stress[b]).map(|(x, y)| x * y).sum::<f64>();
                *v = free - 0.5 * (work(i, j) + work(j, i));
            }
        }
        // Sylvester's criterion.
        let p = &permittivity;
        let two = p[0][0] * p[1][1] - p[0][1] * p[1][0];
        let three = p[0][0] * (p[1][1] * p[2][2] - p[1][2] * p[2][1]) - p[0][1] * (p[1][0] * p[2][2] - p[1][2] * p[2][0])
            + p[0][2] * (p[1][0] * p[2][1] - p[1][1] * p[2][0]);
        if !(p[0][0] > 0.0 && two > 0.0 && three > 0.0) {
            return Err(Error::Invalid(
                "the piezoelectric constants would convert more energy than is put in: the d constants are too large for the stiffness and the permittivity"
                    .into(),
            ));
        }
        Ok(Ceramic { stress, permittivity })
    }
}

/// The electric matrices of one element.
#[derive(Debug, Clone, PartialEq)]
pub struct Electric {
    /// Displacement components per node: 3, or 2 for a 2D element.
    pub components: usize,
    /// C, a row per displacement (node by node) and a column per node's potential.
    pub coupling: Vec<f64>,
    /// P.
    pub capacity: Matrix,
}

/// What an element's integrals need at a point: the volume, the gradients of the shape functions,
/// and the strains (xx, yy, zz, xy, xz, yz) of each node's displacement components.
struct At {
    dv: f64,
    gradients: Vec<[f64; 3]>,
    strains: Vec<[[f64; 3]; 6]>,
}

/// The coupling is integrated over the displacement shape functions only: the incompatible modes
/// and the hybrid pressure space are not condensed into it yet, so those formulations are refused. So is a stiffness that
/// takes other points, `rule`, than the `full` rule of the coupling: its stress would not balance the electric one.
fn check_formulation(formulation: Formulation, rule: Rule, full: Rule) -> Result<()> {
    match formulation {
        Formulation::Full => Ok(()),
        Formulation::Reduced if rule == full => Ok(()),
        other => Err(Error::NotSupported(format!("piezoelectricity in the {other:?} formulation"))),
    }
}

fn solid_points(e: &Solid) -> Result<Vec<At>> {
    check_formulation(e.formulation, e.rule(), e.ty.full)?;
    e.ty.full
        .points()
        .into_iter()
        .map(|p| {
            let g = e.gradients(p.xi)?;
            let gradients = g.dx.get(..e.ty.nodes).unwrap_or_default().to_vec();
            let strains = gradients.iter().map(b_block).collect();
            Ok(At { dv: g.det * p.weight, gradients, strains })
        })
        .collect()
}

fn plane_points(e: &Plane) -> Result<Vec<At>> {
    if !matches!(e.theory, Theory::PlaneStrain { .. } | Theory::Axisymmetric) {
        return Err(Error::NotSupported("piezoelectricity in plane stress and generalized plane strain elements".into()));
    }
    check_formulation(e.formulation, e.rule(), e.ty.full)?;
    e.ty.full
        .points()
        .into_iter()
        .map(|p| {
            let a = e.at(&p)?;
            let columns = a.g.get(..e.ty.nodes).unwrap_or_default();
            // The third entry of a column is the hoop strain N/r of a radial displacement, no gradient.
            let gradients = columns.iter().map(|g| [g[0], g[1], 0.0]).collect();
            let strains =
                columns.iter().map(|g| [[g[0], 0.0, 0.0], [0.0, g[1], 0.0], [g[2], 0.0, 0.0], [g[1], g[0], 0.0], [0.0; 3], [0.0; 3]]).collect();
            Ok(At { dv: a.dv, gradients, strains })
        })
        .collect()
}

fn integrate(points: &[At], nodes: usize, components: usize, c: &Ceramic) -> Electric {
    let mut out = Electric { components, coupling: vec![0.0; nodes * components * nodes], capacity: Matrix::zeros(nodes) };
    for p in points {
        // Per potential: the stress of its gradient, eᵀ ∇N, and εˢ ∇N.
        let stress: Vec<[f64; 6]> =
            p.gradients.iter().map(|g| [0, 1, 2, 3, 4, 5].map(|s| p.dv * (0..3).map(|k| c.stress[k][s] * g[k]).sum::<f64>())).collect();
        let flux: Vec<[f64; 3]> =
            p.gradients.iter().map(|g| [0, 1, 2].map(|i| p.dv * (0..3).map(|k| c.permittivity[i][k] * g[k]).sum::<f64>())).collect();
        for (rows, b) in out.coupling.chunks_exact_mut(components * nodes).zip(&p.strains) {
            for (component, row) in rows.chunks_exact_mut(nodes).enumerate() {
                for (x, s) in row.iter_mut().zip(&stress) {
                    *x += b.iter().zip(s).map(|(strain, s)| strain[component] * s).sum::<f64>();
                }
            }
        }
        for (i, g) in p.gradients.iter().enumerate() {
            for (j, f) in flux.iter().enumerate().skip(i) {
                let v: f64 = g.iter().zip(f).map(|(a, b)| a * b).sum();
                out.capacity.add(i, j, v);
                if i != j {
                    out.capacity.add(j, i, v);
                }
            }
        }
    }
    out
}

/// The electric field −∇φ at each point for the nodes' potentials.
fn fields(points: &[At], potential: &[f64]) -> Vec<[f64; 3]> {
    points.iter().map(|p| [0, 1, 2].map(|k| -p.gradients.iter().zip(potential).map(|(g, v)| g[k] * v).sum::<f64>())).collect()
}

/// The electric matrices of a solid element.
pub fn solid(e: &Solid, c: &Ceramic) -> Result<Electric> {
    Ok(integrate(&solid_points(e)?, e.ty.nodes, 3, c))
}

/// The electric matrices of a plane strain or axisymmetric element, whose potential does not
/// change out of its plane.
pub fn plane(e: &Plane, c: &Ceramic) -> Result<Electric> {
    Ok(integrate(&plane_points(e)?, e.ty.nodes, 2, c))
}

/// The electric field at a solid element's integration points.
pub fn solid_field(e: &Solid, potential: &[f64]) -> Result<Vec<[f64; 3]>> {
    Ok(fields(&solid_points(e)?, potential))
}

/// The electric field at a plane strain or axisymmetric element's integration points.
pub fn plane_field(e: &Plane, potential: &[f64]) -> Result<Vec<[f64; 3]>> {
    Ok(fields(&plane_points(e)?, potential))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::isotropic;
    use fieldcraft_model::ElementKind;

    const VACUUM: f64 = 8.854e-12;

    fn constants(poling: [f64; 3]) -> Constants {
        Constants { d31: -170e-12, d33: 370e-12, d15: 580e-12, permittivity: [1700.0 * VACUUM, 1800.0 * VACUUM], poling }
    }

    /// Along Z the law is the standard's table; the field's strain gives its stress when held.
    #[test]
    fn a_ceramic_poled_along_z_has_the_tables_constants() {
        let (e, nu) = (60e9, 0.3);
        let d = isotropic(e, nu).unwrap();
        let c = Ceramic::new(&d, &constants([0.0, 0.0, 2.0])).unwrap();
        let (lambda, g) = (e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), e / (2.0 * (1.0 + nu)));
        let trace = 370e-12 - 2.0 * 170e-12;
        let e31 = lambda * trace - 2.0 * g * 170e-12;
        let e33 = lambda * trace + 2.0 * g * 370e-12;
        let e15 = g * 580e-12;
        let want = [[0.0, 0.0, 0.0, 0.0, e15, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0, e15], [e31, e31, e33, 0.0, 0.0, 0.0]];
        for (got, want) in c.stress.iter().flatten().zip(want.iter().flatten()) {
            assert!((got - want).abs() < 1e-9 * e33, "{got} against {want}");
        }
        let across = 1700.0 * VACUUM - g * 580e-12 * 580e-12;
        let along = 1800.0 * VACUUM - 2.0 * e31 * -170e-12 - e33 * 370e-12;
        let want = [[across, 0.0, 0.0], [0.0, across, 0.0], [0.0, 0.0, along]];
        for (got, want) in c.permittivity.iter().flatten().zip(want.iter().flatten()) {
            assert!((got - want).abs() < 1e-9 * across, "{got} against {want}");
        }
    }

    /// The energies do not depend on where the poling axis points.
    #[test]
    fn the_law_turns_with_the_poling_axis() {
        let d = isotropic(60e9, 0.3).unwrap();
        let straight = Ceramic::new(&d, &constants([0.0, 0.0, 1.0])).unwrap();
        let turned = Ceramic::new(&d, &constants([1.0, -2.0, 0.5])).unwrap();
        let trace = |c: &Ceramic| (0..3).map(|i| c.permittivity[i][i]).sum::<f64>();
        assert!((trace(&straight) / trace(&turned) - 1.0).abs() < 1e-12);
        let size =
            |c: &Ceramic| c.stress.iter().flat_map(|r| r.iter().enumerate()).map(|(i, v)| if i < 3 { v * v } else { 2.0 * v * v }).sum::<f64>();
        assert!((size(&straight) / size(&turned) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn impossible_constants_are_refused() {
        let d = isotropic(60e9, 0.3).unwrap();
        let good = constants([0.0, 0.0, 1.0]);
        for bad in [
            Constants { d33: f64::NAN, ..good },
            Constants { permittivity: [0.0, 1e-8], ..good },
            Constants { poling: [0.0; 3], ..good },
            Constants { d33: 5e-9, ..good },
        ] {
            assert!(matches!(Ceramic::new(&d, &bad), Err(Error::Invalid(_))), "{bad:?}");
        }
    }

    /// A linear displacement against a linear potential is e's constant times the volume, a linear
    /// potential's energy εˢ's, and an even potential gives nothing.
    #[test]
    fn linear_fields_are_integrated_exactly() {
        let hex =
            [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.2, 1.0, 0.0], [0.0, 1.0, 0.1], [0.0, 0.0, 1.5], [2.0, 0.1, 1.5], [2.0, 1.0, 1.4], [0.1, 1.0, 1.5]];
        let quad = [[1.0, 0.0, 0.0], [3.0, 0.1, 0.0], [3.2, 1.5, 0.0], [1.1, 1.0, 0.0]];
        let c = Ceramic::new(&isotropic(60e9, 0.3).unwrap(), &constants([0.3, 1.0, 0.0])).unwrap();
        // u = (x + 2y, 3y), φ = x − 2y.
        let strain = [1.0, 3.0, 0.0, 2.0, 0.0, 0.0];
        let slope = [1.0, -2.0, 0.0];
        let check = |m: &Electric, xyz: &[[f64; 3]], volume: f64| {
            let u: Vec<f64> = xyz.iter().flat_map(|x| [x[0] + 2.0 * x[1], 3.0 * x[1], 0.0].into_iter().take(m.components)).collect();
            let phi: Vec<f64> = xyz.iter().map(|x| x[0] - 2.0 * x[1]).collect();
            let got: f64 =
                u.iter().zip(m.coupling.chunks_exact(xyz.len())).map(|(u, row)| u * row.iter().zip(&phi).map(|(a, b)| a * b).sum::<f64>()).sum();
            let want: f64 = (0..3).map(|k| slope[k] * c.stress[k].iter().zip(&strain).map(|(a, b)| a * b).sum::<f64>()).sum::<f64>() * volume;
            assert!((got / want - 1.0).abs() < 1e-10, "{got} against {want}");
            let got: f64 = m.capacity.mul_vec(&phi).iter().zip(&phi).map(|(a, b)| a * b).sum();
            let want: f64 =
                (0..3).flat_map(|i| (0..3).map(move |j| (i, j))).map(|(i, j)| slope[i] * c.permittivity[i][j] * slope[j]).sum::<f64>() * volume;
            assert!((got / want - 1.0).abs() < 1e-10, "{got} against {want}");
            let even = m.capacity.mul_vec(&vec![1.0; xyz.len()]);
            assert!(even.iter().all(|v| v.abs() < 1e-10 * want.abs()), "{even:?}");
        };
        let e = Solid::new(ElementKind::Hex8, &hex, Formulation::Full).unwrap();
        check(&solid(&e, &c).unwrap(), &hex, e.volume().unwrap());
        for f in solid_field(&e, &hex.map(|x| x[0] - 2.0 * x[1])).unwrap() {
            assert!((f[0] + 1.0).abs() < 1e-12 && (f[1] - 2.0).abs() < 1e-12 && f[2].abs() < 1e-12, "{f:?}");
        }
        let e = Plane::new(ElementKind::Quad4, &quad, Formulation::Full, Theory::PlaneStrain { thickness: 0.5 }).unwrap();
        check(&plane(&e, &c).unwrap(), &quad, e.volume().unwrap());
        let e = Plane::new(ElementKind::Quad4, &quad, Formulation::Full, Theory::PlaneStress { thickness: 0.5 }).unwrap();
        assert!(matches!(plane(&e, &c), Err(Error::NotSupported(_))));
    }
}
