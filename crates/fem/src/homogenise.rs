//! Effective properties of a composite from those of its matrix and its inclusions: aligned
//! fibres, short fibres, particles or platelets, all equal spheroids, by the mean-field method of
//! Mori and Tanaka.
//!
//! In an isotropic matrix of stiffness C_m, a dilute spheroid of stiffness C_f takes the strain
//! T ε with T = [I + S C_m⁻¹ (C_f − C_m)]⁻¹, S being Eshelby's tensor of its shape. At a volume
//! fraction f each inclusion sees the matrix's mean strain, so the mean strains of the phases are
//! A_m ε = [(1 − f) I + f T]⁻¹ ε and A_f = T A_m, and
//!
//! ```text
//! C = C_m + f (C_f − C_m) A_f
//! C α = (1 − f) A_mᵀ C_m α_m + f A_fᵀ C_f α_f            (Levin's theorem)
//! k_i = k_m + f (k_f − k_m) a_i / (1 − f + f a_i),   a_i = 1 / (1 + N_i (k_f − k_m)/k_m)
//! ```
//!
//! with N_i the spheroid's depolarisation factors. For long fibres of circular section this is
//! Hashin and Rosen's composite cylinder assemblage in E₁, ν₁₂, G₁₂ and the plane strain bulk
//! modulus; for spheres stiffer than the matrix it is Hashin and Shtrikman's lower bound.
//! Inclusions in random directions take the mean of the aligned stiffness over all directions
//! (Advani and Tucker).
//!
//! - T. Mori, K. Tanaka, *Average stress in matrix and average elastic energy of materials with
//!   misfitting inclusions*, Acta Metall. 21(5):571–574, 1973; in the form of Y. Benveniste, *A new
//!   approach to the application of Mori–Tanaka's theory in composite materials*, Mech. Mater.
//!   6(2):147–157, 1987.
//! - J. D. Eshelby, *The determination of the elastic field of an ellipsoidal inclusion, and
//!   related problems*, Proc. R. Soc. A 241:376–396, 1957; the spheroid's components as in
//!   G. P. Tandon, G. J. Weng, *The effect of aspect ratio of inclusions on the elastic properties
//!   of unidirectionally aligned composites*, Polym. Compos. 5(4):327–333, 1984.
//! - V. M. Levin, *On the coefficients of thermal expansion of heterogeneous materials*, Mech.
//!   Solids 2:58–61, 1967.
//! - H. Hatta, M. Taya, *Effective thermal conductivity of a misoriented short fiber composite*,
//!   J. Appl. Phys. 58:2478–2486, 1985.
//! - Z. Hashin, B. W. Rosen, *The elastic moduli of fiber-reinforced materials*, J. Appl. Mech.
//!   31(2):223–232, 1964; Z. Hashin, S. Shtrikman, J. Mech. Phys. Solids 11(2):127–140, 1963.
//! - S. G. Advani, C. L. Tucker, *The use of tensors to describe and predict fiber orientation in
//!   short fiber composites*, J. Rheol. 31(8):751–784, 1987.
//!
//! The method assumes perfect bonding and a matrix phase that surrounds every inclusion; it is at
//! its best up to moderate volume fractions.

use fieldcraft_model::Elastic;

use crate::dense::inverse3;
use crate::material::{elasticity, isotropic_constants};
use crate::{Error, Result};

type M3 = [[f64; 3]; 3];

const IDENTITY: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Aspect ratios this close to 1 are a sphere: nearer to it the spheroid's formulas lose their
/// digits to cancellation (with x = a² − 1, differences of order 1/x² of terms of order 1), while
/// its properties differ from the sphere's by no more than about the same fraction.
const SPHERE: f64 = 1e-4;

/// Smallest and largest aspect ratio taken.
pub const MIN_ASPECT: f64 = 1e-4;
pub const MAX_ASPECT: f64 = 1e4;

/// What the average reads of a phase. The inclusions' axis 1 is their axis of revolution.
#[derive(Debug, Clone, Copy)]
pub struct Phase<'a> {
    pub elastic: &'a Elastic,
    pub expansion: Option<[f64; 3]>,
    pub conductivity: Option<[f64; 3]>,
}

/// Where the inclusions' axes of revolution point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Orientation {
    /// All along the material axis 1, 2 or 3 (0, 1, 2 here).
    Aligned(usize),
    /// Evenly in every direction.
    Random,
}

/// A composite's effective properties along its material axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Composite {
    pub elastic: Elastic,
    /// When both phases have one.
    pub expansion: Option<[f64; 3]>,
    /// When both phases have one.
    pub conductivity: Option<[f64; 3]>,
}

/// A fourth-order tensor with the symmetries of the axes: its block between normal components
/// and its three shear terms (on engineering shears, order 12, 13, 23).
#[derive(Debug, Clone, Copy)]
struct Tensor {
    normal: M3,
    shear: [f64; 3],
}

impl Tensor {
    const ONE: Tensor = Tensor { normal: IDENTITY, shear: [1.0; 3] };

    fn of(elastic: &Elastic) -> Result<Tensor> {
        let d = elasticity(elastic)?;
        Ok(Tensor { normal: std::array::from_fn(|i| std::array::from_fn(|j| d[i][j])), shear: [d[3][3], d[4][4], d[5][5]] })
    }

    fn times(&self, o: &Tensor) -> Tensor {
        Tensor {
            normal: std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| self.normal[i][k] * o.normal[k][j]).sum())),
            shear: std::array::from_fn(|k| self.shear[k] * o.shear[k]),
        }
    }

    /// a·self + b·o.
    fn mix(&self, a: f64, o: &Tensor, b: f64) -> Tensor {
        Tensor {
            normal: std::array::from_fn(|i| std::array::from_fn(|j| a * self.normal[i][j] + b * o.normal[i][j])),
            shear: std::array::from_fn(|k| a * self.shear[k] + b * o.shear[k]),
        }
    }

    fn inverse(&self) -> Result<Tensor> {
        let singular = || Error::Singular("the phases' stiffnesses give no effective stiffness".into());
        let (normal, _) = inverse3(&self.normal).ok_or_else(singular)?;
        let shear = self.shear.map(|s| 1.0 / s);
        if shear.iter().all(|s| s.is_finite()) { Ok(Tensor { normal, shear }) } else { Err(singular()) }
    }
}

/// M v and Mᵀ v.
fn apply(m: &M3, v: &[f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|k| m[i][k] * v[k]).sum())
}

fn apply_transposed(m: &M3, v: &[f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|k| m[k][i] * v[k]).sum())
}

/// The shape of a spheroid: 1/(a² − 1) and Tandon and Weng's g, with a its length along the axis
/// of revolution over its diameter (`None` a long fibre, a → ∞).
#[derive(Debug, Clone, Copy)]
enum Spheroid {
    Sphere,
    Elongated { r: f64, g: f64 },
}

impl Spheroid {
    fn new(aspect: Option<f64>) -> Result<Spheroid> {
        let Some(a) = aspect else { return Ok(Spheroid::Elongated { r: 0.0, g: 1.0 }) };
        if !(MIN_ASPECT..=MAX_ASPECT).contains(&a) {
            return Err(Error::Invalid(format!("an aspect ratio is {MIN_ASPECT} to {MAX_ASPECT}, got {a}; leave it out for continuous fibres")));
        }
        if (a - 1.0).abs() < SPHERE {
            return Ok(Spheroid::Sphere);
        }
        let x = a * a - 1.0;
        let root = x.abs().sqrt();
        let arc = if x > 0.0 { a * root - libm::acosh(a) } else { libm::acos(a) - a * root };
        Ok(Spheroid::Elongated { r: 1.0 / x, g: a * arc / (root * root * root) })
    }

    /// Eshelby's tensor in a matrix of Poisson's ratio `nu`.
    fn eshelby(self, nu: f64) -> Tensor {
        let h = 1.0 / (1.0 - nu);
        match self {
            Spheroid::Sphere => {
                let d = h / 15.0;
                let (own, other) = ((7.0 - 5.0 * nu) * d, (5.0 * nu - 1.0) * d);
                Tensor {
                    normal: std::array::from_fn(|i| std::array::from_fn(|j| if i == j { own } else { other })),
                    shear: [2.0 * (4.0 - 5.0 * nu) * d; 3],
                }
            }
            Spheroid::Elongated { r, g } => {
                let (k, q) = (1.0 - 2.0 * nu, 1.0 + r);
                let s11 = 0.5 * h * (k + 3.0 + 2.0 * r - (k + 3.0 * q) * g);
                let s12 = 0.5 * h * ((k + 1.5 * r) * g - (k + r));
                let s21 = 0.25 * h * ((3.0 * q - k) * g - 2.0 * q);
                let s22 = 0.25 * h * (1.5 * q + (k - 2.25 * r) * g);
                let s23 = 0.25 * h * (0.5 * q - (k + 0.75 * r) * g);
                let along = 0.25 * h * (k - (1.0 + 2.0 * r) - 0.5 * (k - 3.0 * (1.0 + 2.0 * r)) * g);
                let across = 0.25 * h * (0.5 * q + (k - 0.75 * r) * g);
                Tensor { normal: [[s11, s12, s12], [s21, s22, s23], [s21, s23, s22]], shear: [2.0 * along, 2.0 * along, 2.0 * across] }
            }
        }
    }

    /// The depolarisation factors along its axes (their sum is 1).
    fn depolarisation(self) -> [f64; 3] {
        match self {
            Spheroid::Sphere => [1.0 / 3.0; 3],
            Spheroid::Elongated { g, .. } => [1.0 - g, 0.5 * g, 0.5 * g],
        }
    }
}

/// The effective properties of a volume `fraction` of equal spheroids of `inclusion` in `matrix`,
/// `aspect` their length along the axis of revolution over their diameter (`None`: continuous
/// fibres; 1: spheres; below 1: platelets).
pub fn homogenise(matrix: &Phase, inclusion: &Phase, fraction: f64, aspect: Option<f64>, orientation: Orientation) -> Result<Composite> {
    if !(fraction > 0.0 && fraction < 1.0) {
        return Err(Error::Invalid(format!("the volume fraction is between 0 and 1, got {fraction}")));
    }
    let Elastic::Isotropic { .. } = matrix.elastic else {
        return Err(Error::NotSupported("a matrix with orthotropic elastic constants (Eshelby's tensor is the isotropic one)".into()));
    };
    let (_, nu) = isotropic_constants(matrix.elastic, "matrix")?;
    let shape = Spheroid::new(aspect)?;
    // The thermal and conductivity inputs are checked here, as direct callers skip the model's checks.
    for phase in [matrix, inclusion] {
        if phase.conductivity.is_some_and(|k| !k.iter().all(|x| *x > 0.0 && x.is_finite())) {
            return Err(Error::Invalid("a phase's conductivity is positive and finite in every direction".into()));
        }
        if phase.expansion.is_some_and(|a| !a.iter().all(|x| x.is_finite())) {
            return Err(Error::Invalid("a phase's expansion is finite in every direction".into()));
        }
    }
    let (cm, cf) = (Tensor::of(matrix.elastic)?, Tensor::of(inclusion.elastic)?);
    let contrast = cf.mix(1.0, &cm, -1.0);
    let dilute = Tensor::ONE.mix(1.0, &shape.eshelby(nu).times(&cm.inverse()?).times(&contrast), 1.0).inverse()?;
    let in_matrix = Tensor::ONE.mix(1.0 - fraction, &dilute, fraction).inverse()?;
    let in_inclusion = dilute.times(&in_matrix);
    let stiffness = cm.mix(1.0, &contrast.times(&in_inclusion), fraction);

    // The thermal stress per degree C α, by Levin's theorem.
    let thermal = matrix.expansion.zip(inclusion.expansion).map(|(am, af)| {
        let m = apply_transposed(&in_matrix.normal, &apply(&cm.normal, &am));
        let f = apply_transposed(&in_inclusion.normal, &apply(&cf.normal, &af));
        [0, 1, 2].map(|i: usize| (1.0 - fraction) * m[i] + fraction * f[i])
    });
    let conductivity = match matrix.conductivity.zip(inclusion.conductivity) {
        None => None,
        Some(([a, b, c], _)) if a != b || b != c => {
            return Err(Error::NotSupported("a matrix with orthotropic conductivity".into()));
        }
        Some(([km, ..], kf)) => {
            let n = shape.depolarisation();
            Some([0, 1, 2].map(|i: usize| {
                let dilute = 1.0 / (1.0 + n[i] * (kf[i] - km) / km);
                km + fraction * (kf[i] - km) * dilute / (1.0 - fraction + fraction * dilute)
            }))
        }
    };

    let same_everywhere = matches!((shape, inclusion.elastic), (Spheroid::Sphere, Elastic::Isotropic { .. }));
    let axis = match orientation {
        Orientation::Aligned(axis) if axis > 2 => {
            return Err(Error::Invalid(format!("a material axis is 1, 2 or 3, got {}", axis.saturating_add(1))));
        }
        Orientation::Aligned(axis) if !same_everywhere => axis,
        _ => {
            let normal: f64 = stiffness.normal.iter().flatten().sum();
            let trace = (0..3).map(|i| stiffness.normal[i][i]).sum::<f64>() + 2.0 * stiffness.shear.iter().sum::<f64>();
            let (bulk, shear) = (normal / 9.0, (3.0 * trace - normal) / 30.0);
            // Each third before the sum: equal components near the largest number stay finite.
            let mean = |v: [f64; 3]| [v[0] / 3.0 + v[1] / 3.0 + v[2] / 3.0; 3];
            // Aligned spheres that expand or conduct unevenly keep their directions, though their stiffness has none.
            let uneven = |v: Option<[f64; 3]>| v.is_some_and(|[a, b, c]| a != b || b != c);
            let over = |kept: bool, v: [f64; 3]| match orientation {
                Orientation::Aligned(axis) if kept => [0, 1, 2].map(|i: usize| v[(i + 3 - axis) % 3]),
                _ => mean(v),
            };
            let expansion = match thermal {
                None => None,
                Some(t) if uneven(matrix.expansion) || uneven(inclusion.expansion) => Some(over(true, apply(&stiffness.inverse()?.normal, &t))),
                Some(t) => Some(mean(t).map(|x| x / (3.0 * bulk))),
            };
            return Ok(Composite {
                elastic: Elastic::Isotropic {
                    young: 9.0 * bulk * shear / (3.0 * bulk + shear),
                    poisson: (3.0 * bulk - 2.0 * shear) / (2.0 * (3.0 * bulk + shear)),
                },
                expansion,
                conductivity: conductivity.map(|k| over(uneven(inclusion.conductivity), k)),
            });
        }
    };

    let s = stiffness.inverse()?;
    let expansion = thermal.map(|t| apply(&s.normal, &t));
    // The local axis along each material axis: 1 along `axis`, 2 and 3 following in order.
    let local = |i: usize| (i + 3 - axis) % 3;
    let along = |v: [f64; 3]| [v[local(0)], v[local(1)], v[local(2)]];
    let c = |i: usize, j: usize| 0.5 * (s.normal[local(i)][local(j)] + s.normal[local(j)][local(i)]);
    // Shear terms are in the order 12, 13, 23, so axes i and j share the one at i + j − 1.
    let shear = |i: usize, j: usize| stiffness.shear[local(i) + local(j) - 1];
    Ok(Composite {
        elastic: Elastic::EngineeringConstants {
            young: [1.0 / c(0, 0), 1.0 / c(1, 1), 1.0 / c(2, 2)],
            poisson: [-c(0, 1) / c(0, 0), -c(0, 2) / c(0, 0), -c(1, 2) / c(1, 1)],
            shear: [shear(0, 1), shear(0, 2), shear(1, 2)],
        },
        expansion: expansion.map(along),
        conductivity: conductivity.map(along),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPOXY: Elastic = Elastic::Isotropic { young: 3.5e9, poisson: 0.35 };
    const GLASS: Elastic = Elastic::Isotropic { young: 74e9, poisson: 0.2 };

    fn phase(elastic: &Elastic) -> Phase<'_> {
        Phase { elastic, expansion: None, conductivity: None }
    }

    fn constants(e: Elastic) -> ([f64; 3], [f64; 3], [f64; 3]) {
        match e {
            Elastic::EngineeringConstants { young, poisson, shear } => (young, poisson, shear),
            Elastic::Isotropic { young, poisson } => ([young; 3], [poisson; 3], [young / (2.0 * (1.0 + poisson)); 3]),
        }
    }

    /// Bulk and shear moduli.
    fn moduli(e: Elastic) -> (f64, f64) {
        let (young, poisson, shear) = constants(e);
        (young[0] / (3.0 * (1.0 - 2.0 * poisson[0])), shear[0])
    }

    fn near(got: f64, want: f64, what: &str) {
        assert!((got / want - 1.0).abs() < 1e-10, "{what}: {got} vs {want}");
    }

    /// Hashin & Rosen's composite cylinders (their closed forms as in R. M. Christensen,
    /// *Mechanics of Composite Materials*, 1979, ch. 4), along each of the material axes.
    #[test]
    fn long_fibres_are_the_composite_cylinder_assemblage() {
        let f = 0.6;
        let ((km, gm), (kf, gf)) = (moduli(EPOXY), moduli(GLASS));
        let (pm, pf) = (km + gm / 3.0, kf + gf / 3.0);
        let shared = (1.0 - f) / pf + f / pm + 1.0 / gm;
        let e1 = 74e9 * f + 3.5e9 * (1.0 - f) + 4.0 * f * (1.0 - f) * (0.2_f64 - 0.35).powi(2) / shared;
        let nu12 = 0.2 * f + 0.35 * (1.0 - f) + f * (1.0 - f) * (0.2 - 0.35) * (1.0 / pm - 1.0 / pf) / shared;
        let g12 = gm * (gf * (1.0 + f) + gm * (1.0 - f)) / (gf * (1.0 - f) + gm * (1.0 + f));
        let k23 = pm + f / (1.0 / (pf - pm) + (1.0 - f) / (pm + gm));
        for axis in 0..3 {
            let c = homogenise(&phase(&EPOXY), &phase(&GLASS), f, None, Orientation::Aligned(axis)).unwrap();
            let d = elasticity(&c.elastic).unwrap();
            let (young, poisson, shear) = constants(c.elastic);
            let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
            near(young[axis], e1, "E along the fibres");
            // Shears in the order 12, 13, 23: the one of two axes is at the sum of their places less one.
            near(shear[axis + a - 1], g12, "G along the fibres");
            near(shear[axis + b - 1], g12, "G along the fibres");
            near(0.5 * (d[a][a] + d[a][b]), k23, "plane strain bulk modulus");
            // Isotropic across the fibres.
            near(shear[a + b - 1], 0.5 * (d[a][a] - d[a][b]), "G across the fibres");
            if axis == 0 {
                near(poisson[0], nu12, "ν₁₂");
                near(poisson[1], nu12, "ν₁₃");
            }
        }
    }

    /// Hashin & Shtrikman's lower bounds, whatever direction is asked for.
    #[test]
    fn spheres_are_the_hashin_shtrikman_bound() {
        let f = 0.3;
        let ((km, gm), (kf, gf)) = (moduli(EPOXY), moduli(GLASS));
        let bulk = km + f / (1.0 / (kf - km) + 3.0 * (1.0 - f) / (3.0 * km + 4.0 * gm));
        let shear = gm + f / (1.0 / (gf - gm) + 6.0 * (1.0 - f) * (km + 2.0 * gm) / (5.0 * gm * (3.0 * km + 4.0 * gm)));
        for orientation in [Orientation::Aligned(1), Orientation::Random] {
            let c = homogenise(&phase(&EPOXY), &phase(&GLASS), f, Some(1.0), orientation).unwrap();
            assert!(matches!(c.elastic, Elastic::Isotropic { .. }));
            let (k, g) = moduli(c.elastic);
            near(k, bulk, "K");
            near(g, shear, "G");
        }
    }

    /// The shapes in between join their limits: a nearly round spheroid the sphere, a long one the
    /// fibre, a flat one the laminate's rule of mixtures in the planes and its series law across.
    #[test]
    fn aspect_ratios_join_their_limits() {
        let f = 0.3;
        let at = |aspect| constants(homogenise(&phase(&EPOXY), &phase(&GLASS), f, aspect, Orientation::Aligned(0)).unwrap().elastic);
        let close = |a: ([f64; 3], [f64; 3], [f64; 3]), b: ([f64; 3], [f64; 3], [f64; 3]), tolerance: f64| {
            for (x, y) in a.0.iter().chain(&a.1).chain(&a.2).zip(b.0.iter().chain(&b.1).chain(&b.2)) {
                assert!((x / y - 1.0).abs() < tolerance, "{a:?} vs {b:?}");
            }
        };
        close(at(Some(1.0 + 2e-4)), at(Some(1.0)), 1e-3);
        close(at(Some(1.0 - 2e-4)), at(Some(1.0)), 1e-3);
        close(at(Some(1e4)), at(None), 1e-3);
        let ((_, gm), (_, gf)) = (moduli(EPOXY), moduli(GLASS));
        let (_, _, shear) = at(Some(1e-4));
        assert!((shear[2] / (f * gf + (1.0 - f) * gm) - 1.0).abs() < 0.01, "in the planes: {}", shear[2]);
        assert!((shear[0] * (f / gf + (1.0 - f) / gm) - 1.0).abs() < 0.01, "across them: {}", shear[0]);
        // Longer is stiffer along the axis.
        let e1 = [Some(1.0), Some(5.0), Some(20.0), Some(100.0), None].map(|a| at(a).0[0]);
        assert!(e1.windows(2).all(|w| w[0] < w[1]), "{e1:?}");
    }

    /// Two phases of one material are that material; expansion and conductivity with it.
    #[test]
    fn equal_phases_change_nothing() {
        let p = Phase { elastic: &EPOXY, expansion: Some([6e-5; 3]), conductivity: Some([0.2; 3]) };
        for aspect in [None, Some(0.1), Some(1.0), Some(10.0)] {
            for orientation in [Orientation::Aligned(2), Orientation::Random] {
                let c = homogenise(&p, &p, 0.4, aspect, orientation).unwrap();
                let (young, poisson, _) = constants(c.elastic);
                for k in 0..3 {
                    near(young[k], 3.5e9, "E");
                    near(poisson[k], 0.35, "ν");
                    near(c.expansion.unwrap()[k], 6e-5, "α");
                    near(c.conductivity.unwrap()[k], 0.2, "k");
                }
            }
        }
    }

    /// Of two isotropic phases the bulk modulus fixes the expansion (Levin 1967):
    /// α = α_m + (α_f − α_m)(1/K − 1/K_m)/(1/K_f − 1/K_m) for an isotropic composite. Along long
    /// fibres and across them the conductivity is the rule of mixtures and Maxwell's law for
    /// cylinders; for spheres it is Maxwell's.
    #[test]
    fn expansion_and_conductivity_have_their_closed_forms() {
        let m = Phase { elastic: &EPOXY, expansion: Some([6e-5; 3]), conductivity: Some([0.2; 3]) };
        let g = Phase { elastic: &GLASS, expansion: Some([5e-6; 3]), conductivity: Some([1.0; 3]) };
        let f = 0.3;
        let ball = homogenise(&m, &g, f, Some(1.0), Orientation::Random).unwrap();
        let (k, km, kf) = (moduli(ball.elastic).0, moduli(EPOXY).0, moduli(GLASS).0);
        near(ball.expansion.unwrap()[0], 6e-5 + (5e-6 - 6e-5) * (1.0 / k - 1.0 / km) / (1.0 / kf - 1.0 / km), "α of spheres");
        near(ball.conductivity.unwrap()[0], 0.2 * (1.0 + 2.0 * 0.2 + 2.0 * f * 0.8) / (1.0 + 2.0 * 0.2 - f * 0.8), "k of spheres");
        let fibre = homogenise(&m, &g, f, None, Orientation::Aligned(2)).unwrap();
        let k = fibre.conductivity.unwrap();
        near(k[2], f + 0.2 * (1.0 - f), "k along the fibres");
        near(k[0], 0.2 * (1.2 + f * 0.8) / (1.2 - f * 0.8), "k across the fibres");
        let a = fibre.expansion.unwrap();
        assert!((a[0] / a[1] - 1.0).abs() < 1e-10 && a[2] < a[0], "stiff fibres hold the matrix along them: {a:?}");
    }

    /// Aligned spheres of an even stiffness keep the directions they expand and conduct in, turned with their axis; in
    /// random directions they have none. With one stiffness throughout, the expansion is the rule of mixtures.
    #[test]
    fn aligned_spheres_keep_their_uneven_expansion_and_conductivity() {
        let m = Phase { elastic: &EPOXY, expansion: Some([1e-5; 3]), conductivity: Some([0.2; 3]) };
        let g = Phase { elastic: &EPOXY, expansion: Some([1e-5, 2e-5, 3e-5]), conductivity: Some([0.2, 1.0, 2.0]) };
        let maxwell = |k: f64| 0.2 * (k + 0.4 + 0.6 * (k - 0.2)) / (k + 0.4 - 0.3 * (k - 0.2));
        let (expands, conducts) = ([1e-5, 1.3e-5, 1.6e-5], [0.2, 1.0, 2.0].map(maxwell));
        for axis in 0..3 {
            let c = homogenise(&m, &g, 0.3, Some(1.0), Orientation::Aligned(axis)).unwrap();
            assert!(matches!(c.elastic, Elastic::Isotropic { .. }));
            let (a, k) = (c.expansion.unwrap(), c.conductivity.unwrap());
            for i in 0..3 {
                near(a[(axis + i) % 3], expands[i], "α");
                near(k[(axis + i) % 3], conducts[i], "k");
            }
        }
        let c = homogenise(&m, &g, 0.3, Some(1.0), Orientation::Random).unwrap();
        let (a, k) = (c.expansion.unwrap(), c.conductivity.unwrap());
        for i in 0..3 {
            near(a[i], 1.3e-5, "α in random directions");
            near(k[i], conducts.iter().sum::<f64>() / 3.0, "k in random directions");
        }
    }

    #[test]
    fn hostile_input_is_refused() {
        let (m, g) = (phase(&EPOXY), phase(&GLASS));
        for f in [0.0, 1.0, -0.1, f64::NAN] {
            assert!(homogenise(&m, &g, f, None, Orientation::Random).is_err(), "{f}");
        }
        for a in [0.0, -1.0, 1e9, f64::NAN, f64::INFINITY] {
            assert!(homogenise(&m, &g, 0.3, Some(a), Orientation::Random).is_err(), "{a}");
        }
        assert!(homogenise(&m, &g, 0.3, None, Orientation::Aligned(3)).is_err());
        let wood = Elastic::EngineeringConstants { young: [1e10, 1e9, 1e9], poisson: [0.3; 3], shear: [1e9; 3] };
        assert!(homogenise(&phase(&wood), &g, 0.3, None, Orientation::Random).is_err());
        // An orthotropic fibre in an isotropic matrix is fine.
        homogenise(&m, &phase(&wood), 0.3, None, Orientation::Aligned(0)).unwrap();
    }
}
