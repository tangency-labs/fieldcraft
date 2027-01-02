//! Concrete that cracks and crushes: the plastic-damage model of J. Lubliner, J. Oliver, S. Oller, E. Oñate (*A
//! plastic-damage model for concrete*, Int. J. Solids Struct. 25(3):299–326, 1989) in the form of J. Lee, G. L. Fenves
//! (*Plastic-damage model for cyclic loading of concrete structures*, J. Eng. Mech. 124(8):892–900, 1998), for explicit
//! dynamics.
//!
//! The concrete between the cracks bears the effective stress σ̄, and the point σ = (1 − D) σ̄.
//!
//! **Yield**, tension positive, with σ̂ the principal effective stresses, I₁ their sum and q̄ the von Mises stress:
//!
//! F = [α I₁ + q̄ + β ⟨σ̂_max⟩]/(1 − α) − c̄_c = 0, α = (r_b − 1)/(2 r_b − 1), β = (c̄_c/c̄_t)(1 − α) − (1 + α),
//!
//! which yields at c̄_t in tension, c̄_c in compression and r_b c̄_c under two equal compressions. Once crushing has brought c̄_c
//! near c̄_t, 3α + β < 0 and F bounds no tension from all sides, so Rankine's criterion stands beside it, as in the composite model
//! of P. H. Feenstra, R. de Borst (*A composite plasticity model for concrete*, Int. J. Solids Struct. 33(5):707–730, 1996):
//!
//! σ̂_max − c̄_t ≤ 0.
//!
//! In uniaxial tension the two are the same. Under three equal tensions this one governs, from the start. Both are brought back
//! along the one flow below.
//!
//! **Flow** after Drucker and Prager: Δε_p = λ (s̄/‖s̄‖ + α_p 1). The normal of s̄ does not turn, so the end of an increment lies on a
//! line: ‖s̄‖ falls by 2Gλ (down to 0, the apex) and the mean stress by 3K α_p λ. Everything below follows from λ, which one
//! bracketed root of the larger of the two gives: no iteration over the hardening is nested in it.
//!
//! **Hardening.** With r(σ̂) = Σ⟨σ̂⟩/Σ|σ̂|, 1 in tension and 0 in compression, the plastic strains in tension and in compression
//! grow by r max(Δε̂_p) and −(1 − r) min(Δε̂_p). In uniaxial loading the stress follows them as
//!
//! - f_t x, x = e^{−b_t ε_t}, b_t = L f_t/G_t;
//! - f_c0 [(1 + a) x − a x²], x = e^{−b_c ε_c}, b_c = L f_c0 (1 + a/2)/G_c, whose peak (1 + a)² f_c0/4a is f_c.
//!
//! L is the size of the element, so a crack takes G_t per area, and a crushed band G_c, at every size (the crack band of Z. P.
//! Bažant, B. H. Oh, Mater. Struct. 16:155–177, 1983).
//!
//! **Damage** 1 − D_t = x^{ρ_t} and 1 − D_c = x^{ρ_c}, the powers given by the damage at half the tensile strength and at the
//! compressive peak. c̄_t and c̄_c are the curves over them. Together 1 − D = (1 − D_c)(1 − s D_t), s = s₀ + (1 − s₀) r: cracks
//! that close in compression carry again.

use fieldcraft_model as model;

use crate::material::principal;
use crate::plasticity::{Increment, PointState};
use crate::{Error, Result};

/// The least x, e⁻¹²: the strength that is left keeps the yield surface open.
const LEAST: f64 = 6.144e-6;
/// Doublings and halvings of the bracket of λ.
const WIDENINGS: usize = 200;
const ITERATIONS: usize = 80;
/// The tolerance of the yield functions against the compressive yield stress, and of λ against itself.
const TOLERANCE: f64 = 1e-11;

/// The constants of a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Concrete {
    /// f_t and G_t.
    tension: f64,
    cracking: f64,
    /// f_c0, a and G_c.
    crushing_start: f64,
    a: f64,
    crushing: f64,
    /// α and α_p.
    alpha: f64,
    dilatancy: f64,
    /// ρ_t and ρ_c.
    powers: [f64; 2],
    /// s₀.
    kept: f64,
}

/// The end of an increment that flows by λ.
#[derive(Debug, Clone, Copy)]
struct Trial {
    /// The larger of F and σ̂_max − c̄_t.
    over: f64,
    /// λ of the deviator, the share of the deviator that is left, and the mean stress.
    turned: f64,
    share: f64,
    mean: f64,
    principal: [f64; 3],
    /// The plastic strains in tension and in compression.
    strains: [f64; 2],
}

/// Σ⟨σ̂⟩/Σ|σ̂|, 0 without stress.
fn tensile_share(s: &[f64; 3]) -> f64 {
    let all: f64 = s.iter().map(|x| x.abs()).sum();
    if all > 0.0 { s.iter().map(|x| x.max(0.0)).sum::<f64>() / all } else { 0.0 }
}

impl Concrete {
    pub fn from_model(c: &model::Concrete) -> Result<Concrete> {
        let ratio = c.compressive_strength / c.compressive_yield;
        let a = 2.0 * ratio - 1.0 + 2.0 * (ratio * (ratio - 1.0)).max(0.0).sqrt();
        let peak = (1.0 + a) / (2.0 * a);
        let powers = [-libm::log2(1.0 - c.tensile_damage), if peak < 1.0 { libm::log(1.0 - c.compressive_damage) / libm::log(peak) } else { 0.0 }];
        let out = Concrete {
            tension: c.tensile_strength,
            cracking: c.fracture_energy,
            crushing_start: c.compressive_yield,
            a,
            crushing: c.crushing_energy,
            alpha: (c.biaxial_ratio - 1.0) / (2.0 * c.biaxial_ratio - 1.0),
            dilatancy: c.dilatancy,
            powers,
            kept: c.tensile_damage_kept,
        };
        let positive = [out.tension, out.cracking, out.crushing_start, out.crushing, out.dilatancy, 1.0 - out.alpha];
        if !(positive.iter().all(|x| *x > 0.0 && x.is_finite()) && a.is_finite() && powers.iter().all(|p| (0.0..=1.0).contains(p))) {
            return Err(Error::Invalid("the constants of the concrete are out of range".into()));
        }
        Ok(out)
    }

    /// x in tension and in compression after the plastic strains `strains` in an element of size `size`.
    fn left(&self, strains: [f64; 2], size: f64) -> [f64; 2] {
        let rates = [self.tension / self.cracking, self.crushing_start * (1.0 + 0.5 * self.a) / self.crushing];
        std::array::from_fn(|i| libm::exp(-size * rates[i] * strains[i]).max(LEAST))
    }

    /// The effective strengths c̄_t and c̄_c.
    fn strengths(&self, [t, c]: [f64; 2]) -> [f64; 2] {
        let [pt, pc] = self.powers;
        [self.tension * libm::pow(t, 1.0 - pt), self.crushing_start * libm::pow(c, 1.0 - pc) * (1.0 + self.a - self.a * c)]
    }

    /// The damage at x with the principal stresses' tensile share `r`.
    fn damage(&self, [t, c]: [f64; 2], r: f64) -> f64 {
        let [pt, pc] = self.powers;
        let closed = self.kept + (1.0 - self.kept) * r;
        1.0 - libm::pow(c, pc) * (1.0 - closed * (1.0 - libm::pow(t, pt)))
    }

    /// Update `state` over the strain increment of deviator `dev` (engineering shears; its trace is ignored) and volume
    /// `vol`. The state's `sums` are the plastic strains in tension and in compression.
    pub fn update(&self, shear: f64, bulk: f64, state: &mut PointState, dev: &[f64; 6], vol: f64) -> Increment {
        let whole = 1.0 - state.damage;
        let s = state.stress.map(|x| if whole > 0.0 { x / whole } else { 0.0 });
        let mean = (s[0] + s[1] + s[2]) / 3.0;
        let tr = (dev[0] + dev[1] + dev[2]) / 3.0;
        // The trial's deviator and mean stress.
        let d: [f64; 6] = std::array::from_fn(|k| if k < 3 { s[k] - mean + 2.0 * shear * (dev[k] - tr) } else { s[k] + shear * dev[k] });
        let mean = mean + bulk * vol;
        let size = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2] + 2.0 * (d[3] * d[3] + d[4] * d[4] + d[5] * d[5])).sqrt();
        let axes = principal(&d);
        let flow = |along: f64| {
            let turned = if 2.0 * shear * along < size { along } else { size / (2.0 * shear) };
            let share = if size > 0.0 { 1.0 - 2.0 * shear * turned / size } else { 0.0 };
            let mean = mean - 3.0 * bulk * self.dilatancy * along;
            let principal = axes.map(|x| mean + share * x);
            let r = tensile_share(&principal);
            let normal = |x: f64| if size > 0.0 { turned * x / size } else { 0.0 };
            let [most, _, least] = axes.map(|x| normal(x) + self.dilatancy * along);
            let strains = [state.sums[0] + r * most.max(0.0), state.sums[1] + (1.0 - r) * (-least).max(0.0)];
            let [ct, cc] = self.strengths(self.left(strains, state.size));
            let beta = cc / ct * (1.0 - self.alpha) - (1.0 + self.alpha);
            let mises = (1.5f64).sqrt() * size * share;
            let surface = (3.0 * self.alpha * mean + mises + beta * principal[0].max(0.0)) / (1.0 - self.alpha) - cc;
            let over = surface.max(principal[0] - ct);
            Trial { over, turned, share, mean, principal, strains }
        };
        let near = TOLERANCE * self.crushing_start;
        let mut end = flow(0.0);
        let mut along = 0.0;
        if end.over > near {
            // Both fall below 0 at last: the mean stress falls without end and the deviator to 0.
            let (mut low, mut over) = (0.0, end.over);
            let mut high = end.over / (3.0 * shear + 9.0 * bulk * self.dilatancy);
            let mut beyond = flow(high);
            for _ in 0..WIDENINGS {
                if !(beyond.over > 0.0) {
                    break;
                }
                (low, over) = (high, beyond.over);
                high *= 2.0;
                beyond = flow(high);
            }
            (end, along) = (beyond, high);
            let mut under = beyond.over;
            for i in 0..ITERATIONS {
                if end.over.abs() <= near || !(high - low > TOLERANCE * high) {
                    break;
                }
                // The secant, and every third time the middle, so the bracket always shrinks.
                along = if i % 3 == 2 { 0.5 * (low + high) } else { low + (high - low) * over / (over - under) };
                end = flow(along);
                if end.over > 0.0 { (low, over) = (along, end.over) } else { (high, under) = (along, end.over) }
            }
        }
        state.sums = end.strains;
        state.damage = self.damage(self.left(end.strains, state.size), tensile_share(&end.principal));
        let whole = 1.0 - state.damage;
        state.stress = std::array::from_fn(|k| whole * (end.share * d[k] + if k < 3 { end.mean } else { 0.0 }));
        let spread = self.dilatancy * along;
        let plastic_strain = (2.0 / 3.0 * (end.turned * end.turned + 3.0 * spread * spread)).sqrt();
        state.plastic_strain += plastic_strain;
        Increment { plastic_strain, plastic_work: whole * (end.share * size * end.turned + 3.0 * end.mean * spread) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const YOUNG: f64 = 3.0e10;
    const POISSON: f64 = 0.2;

    fn constants() -> model::Concrete {
        model::Concrete {
            tensile_strength: 3.0e6,
            compressive_strength: 3.0e7,
            compressive_yield: 1.5e7,
            fracture_energy: 100.0,
            crushing_energy: 1.5e4,
            biaxial_ratio: 1.16,
            dilatancy: 0.2,
            tensile_damage: 0.4,
            compressive_damage: 0.3,
            tensile_damage_kept: 0.0,
        }
    }

    fn step(c: &Concrete, s: &mut PointState, strain: [f64; 3]) -> Increment {
        let [x, y, z] = strain;
        c.update(YOUNG / (2.0 * (1.0 + POISSON)), YOUNG / (3.0 * (1.0 - 2.0 * POISSON)), s, &[x, y, z, 0.0, 0.0, 0.0], x + y + z)
    }

    /// A strain increment along x with no stress across.
    fn pull(c: &Concrete, s: &mut PointState, by: f64) {
        let (mut low, mut high) = (-3.0 * by.abs(), 3.0 * by.abs());
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            let mut t = *s;
            step(c, &mut t, [by, middle, middle]);
            if t.stress[1] > 0.0 { high = middle } else { low = middle }
        }
        let across = 0.5 * (low + high);
        step(c, s, [by, across, across]);
    }

    fn sized(size: f64) -> PointState {
        PointState { size, ..PointState::new(0.0) }
    }

    /// Pulled, the stress follows f_t e^{−b ε_t} and the element takes the crack's energy at each size, with the elastic energy
    /// f_t²/2E × ρ/(2 − ρ) that the damage dissipates besides, 1 − D_t = x^ρ.
    #[test]
    fn a_crack_follows_its_curve_and_takes_its_energy() {
        let c = Concrete::from_model(&constants()).unwrap();
        for size in [0.02, 0.05] {
            let rate = size * 3.0e6 / 100.0;
            let by = 0.01 / rate;
            let mut s = sized(size);
            let (mut work, mut most) = (0.0, 0.0f64);
            while s.sums[0] * rate < 9.0 {
                let before = s.stress[0];
                pull(&c, &mut s, by);
                work += 0.5 * (before + s.stress[0]) * by;
                most = most.max(s.stress[0]);
                if s.sums[0] > 0.0 {
                    let want = 3.0e6 * (-rate * s.sums[0]).exp();
                    assert!((s.stress[0] - want).abs() < 1e-6 * 3.0e6, "{} against {want}", s.stress[0]);
                }
                assert!(s.plastic_strain < 1.0);
            }
            let rho = -(0.6f64).log2();
            let want = 100.0 / size + 0.5 * 9.0e12 / YOUNG * rho / (2.0 - rho);
            assert!((work / want - 1.0).abs() < 0.01, "{size}: {work} against {want}");
            assert!(most > 0.98 * 3.0e6 && s.damage > 0.99 && s.sums[1] < 1e-9, "{most} {s:?}");
        }
    }

    /// Crushed, it follows f_c0 [(1 + a) x − a x²] over the peak f_c, where the damage is the one given.
    #[test]
    fn crushing_follows_its_curve() {
        let c = Concrete::from_model(&constants()).unwrap();
        let (size, a) = (0.05, 3.0 + 8f64.sqrt());
        let rate = 1.5e7 * (1.0 + 0.5 * a) * size / 1.5e4;
        let mut s = sized(size);
        let (mut most, mut at_peak) = (0.0f64, 0.0);
        while s.sums[1] * rate < 4.0 {
            pull(&c, &mut s, -2e-5);
            let stress = -s.stress[0];
            if stress > most {
                (most, at_peak) = (stress, s.damage);
            }
            if s.sums[1] > 0.0 {
                let x = (-rate * s.sums[1]).exp();
                let want = 1.5e7 * ((1.0 + a) * x - a * x * x);
                assert!((stress - want).abs() < 1e-6 * 3.0e7, "{stress} against {want}");
            }
            assert!(s.plastic_strain < 1.0);
        }
        assert!((most / 3.0e7 - 1.0).abs() < 1e-3 && (at_peak - 0.3).abs() < 0.02, "{most} {at_peak}");
        assert!(s.sums[0] < 1e-9);
    }

    /// Two equal compressions start to crush at 1.16 times one, and an equal pull from all sides cracks the concrete to nothing.
    #[test]
    fn stresses_from_several_sides() {
        let c = Concrete::from_model(&constants()).unwrap();
        let mut s = sized(0.05);
        while s.sums == [0.0; 2] {
            // No stress across while it is elastic.
            step(&c, &mut s, [-2e-6, -2e-6, 2.0 * 2e-6 * POISSON / (1.0 - POISSON)]);
        }
        assert!((-s.stress[0] / (1.16 * 1.5e7) - 1.0).abs() < 0.01, "{:?}", s.stress);
        let mut s = sized(0.05);
        let mut most = 0.0f64;
        for _ in 0..4000 {
            step(&c, &mut s, [1e-6; 3]);
            most = most.max(s.stress[0]);
        }
        assert!((most / 3.0e6 - 1.0).abs() < 0.03, "{most}");
        assert!(s.stress[0] < 0.01 * most && s.damage > 0.9, "{s:?}");
    }

    /// Concrete crushed until it bears less than its tensile strength still cracks at that strength when it is pulled from all
    /// sides, where the surface F alone would bear any tension.
    #[test]
    fn crushed_concrete_has_its_tensile_strength_from_all_sides() {
        let c = Concrete::from_model(&model::Concrete { compressive_damage: 0.0, ..constants() }).unwrap();
        let mut s = sized(0.05);
        for _ in 0..1600 {
            pull(&c, &mut s, -2e-5);
        }
        let [ct, cc] = c.strengths(c.left(s.sums, s.size));
        let beta = cc / ct * (1.0 - c.alpha) - (1.0 + c.alpha);
        assert!(3.0 * c.alpha + beta < 0.0 && s.sums[0] < 1e-9, "{ct} {cc}");
        while s.stress[0] < 0.0 {
            pull(&c, &mut s, 1e-7);
        }
        let mut most = 0.0f64;
        for _ in 0..4000 {
            step(&c, &mut s, [1e-6; 3]);
            most = most.max(s.stress[0]);
        }
        assert!((most / 3.0e6 - 1.0).abs() < 0.03, "{most}");
        assert!(s.stress[0] < 0.01 * most, "{s:?}");
    }

    /// Cracks that close carry compression again, but for the damage that is kept.
    #[test]
    fn cracks_close() {
        for kept in [0.0, 0.5] {
            let c = Concrete::from_model(&model::Concrete {
                tensile_damage_kept: kept,
                compressive_yield: 3.0e7,
                compressive_damage: 0.0,
                ..constants()
            })
            .unwrap();
            let mut s = sized(0.05);
            for _ in 0..300 {
                pull(&c, &mut s, 2e-6);
            }
            let cracked = s.damage;
            assert!(cracked > 0.3 && cracked < 0.6, "{cracked}");
            // Unload, close and press.
            for _ in 0..350 {
                pull(&c, &mut s, -2e-6);
            }
            assert!(s.stress[0] < -1.0e6 && s.sums[1] < 1e-9, "{s:?}");
            assert!((s.damage - kept * cracked).abs() < 1e-9, "{} of {cracked}", s.damage);
            let before = s.stress[0];
            pull(&c, &mut s, -2e-6);
            assert!(((s.stress[0] - before) / (-2e-6 * YOUNG * (1.0 - kept * cracked)) - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn any_increment_ends_finite() {
        let c = Concrete::from_model(&constants()).unwrap();
        for size in [0.0, 1e-6, 0.05, 1e3] {
            let mut s = sized(size);
            for (k, by) in [1e-3, -1e-2, 1.0, -1.0, 1e-9, 0.1].into_iter().enumerate() {
                let turned = [0, 1, 2].map(|i| if (i + k) % 3 == 0 { by } else { -0.3 * by });
                let inc = step(&c, &mut s, turned);
                assert!(s.stress.iter().all(|x| x.is_finite()) && s.damage < 1.0 && s.damage >= 0.0, "{size} {by}: {s:?}");
                assert!(inc.plastic_strain >= 0.0 && inc.plastic_strain.is_finite());
            }
        }
    }
}
