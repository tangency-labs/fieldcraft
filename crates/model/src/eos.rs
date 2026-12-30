//! Equations of state: a material's pressure from its volume and its internal energy, for the
//! strong compression of explicit dynamics (shocks, gases, detonation products).
//!
//! Every form here is linear in the energy, p = f(V) + g(V) E, with V the volume over the
//! reference volume (ρ₀/ρ) and E the internal energy per reference volume (a pressure):
//!
//! - **Mie–Grüneisen** on a linear shock velocity–particle velocity fit U_s = c₀ + s u_p. The
//!   Rankine–Hugoniot conditions give, with η = 1 − V, the Hugoniot p_H = ρ₀ c₀² η / (1 − s η)²
//!   and E_H = p_H η / 2, and off it p = p_H + Γ₀ (E − E_H) with Γρ = Γ₀ρ₀. In tension
//!   (η < 0) p = ρ₀ c₀² η + Γ₀ E. R. G. McQueen, S. P. Marsh, J. W. Taylor, J. N. Fritz,
//!   W. J. Carter, *The equation of state of solids from shock wave studies*, in High-Velocity
//!   Impact Phenomena, Academic Press 1970, 293–417, doi:10.1016/B978-0-12-408950-1.50012-4;
//!   M. A. Meyers, *Dynamic Behavior of Materials*, Wiley 1994, doi:10.1002/9780470172278.
//! - **Polynomial** in the compression μ = 1/V − 1:
//!   p = C₀ + C₁μ + C₂μ² + C₃μ³ + (C₄ + C₅μ + C₆μ²) E.
//! - **Ideal gas** p = (γ − 1) E / V, started at a given pressure.
//! - **JWL** for detonation products:
//!   p = A (1 − ω/(R₁V)) e^(−R₁V) + B (1 − ω/(R₂V)) e^(−R₂V) + ωE/V. E. L. Lee, H. C. Hornig, J. W. Kury, *Adiabatic Expansion of High Explosive
//!   Detonation Products*, UCRL-50422, 1968, doi:10.2172/4783904.
//! - **Table**: f and g at given volume ratios, linear in V between them. At a point the side of
//!   the smaller volume gives the slopes (the stiffer one of a material that stiffens under
//!   pressure). The table has no pressure outside its volumes.
//!
//! The isentropic bulk modulus ρc² = V (p g − f′ − g′E) follows from dE = −p dV.

use serde::{Deserialize, Serialize};

use crate::materials::MAX_TABLE_POINTS;
use crate::{Error, Result, finite, nonnegative, positive};

/// One point of a tabulated equation of state.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EosPoint {
    /// The volume ratio V = ρ₀/ρ.
    pub volume: f64,
    /// f, the pressure without energy (Pa).
    pub pressure: f64,
    /// g, the pressure per energy per reference volume: the Grüneisen coefficient times ρ/ρ₀.
    #[serde(default)]
    pub energy_factor: f64,
}

/// A material's equation of state. It gives the pressure in explicit dynamics; the shear
/// response stays the elastic constants' (and plasticity's), or none without them (a fluid).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Eos {
    /// Mie–Grüneisen on the Hugoniot U_s = c₀ + s u_p.
    MieGruneisen {
        /// c₀, the bulk sound speed at rest (m/s).
        sound_speed: f64,
        /// s, the slope of shock velocity against particle velocity.
        slope: f64,
        /// Γ₀, the Grüneisen coefficient at the reference density.
        gruneisen: f64,
        /// The largest tensile pressure the material carries (Pa; none: no limit).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tension_limit: Option<f64>,
    },
    /// A cubic in the compression μ = ρ/ρ₀ − 1, with energy terms.
    Polynomial {
        #[serde(default)]
        c0: f64,
        c1: f64,
        #[serde(default)]
        c2: f64,
        #[serde(default)]
        c3: f64,
        #[serde(default)]
        c4: f64,
        #[serde(default)]
        c5: f64,
        #[serde(default)]
        c6: f64,
        /// Internal energy per reference volume at the start (Pa).
        #[serde(default)]
        initial_energy: f64,
        /// The largest tensile pressure the material carries (Pa; none: no limit).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tension_limit: Option<f64>,
    },
    /// p = (γ − 1) ρ e.
    IdealGas {
        /// γ, the ratio of specific heats (above 1).
        gamma: f64,
        /// The pressure at the reference density, where the step starts (Pa).
        initial_pressure: f64,
    },
    /// Jones–Wilkins–Lee: detonation products, fully burnt from the start unless the step lights the
    /// explosive ([`crate::Detonation`]).
    Jwl {
        a: f64,
        b: f64,
        r1: f64,
        r2: f64,
        omega: f64,
        /// Energy per reference volume released (Pa).
        initial_energy: f64,
    },
    /// p = f(V) + g(V) E by points, linear between them.
    Table {
        /// The volume ratios rise, from below 1 to above it.
        points: Vec<EosPoint>,
        /// Internal energy per reference volume at the start (Pa).
        #[serde(default)]
        initial_energy: f64,
        /// The largest tensile pressure the material carries (Pa; none: no limit).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tension_limit: Option<f64>,
    },
}

/// p = `cold` + `thermal` E at one volume, with the derivatives to V/V₀.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EosTerms {
    /// The volume ratio V they hold at.
    pub volume: f64,
    pub cold: f64,
    pub thermal: f64,
    pub cold_slope: f64,
    pub thermal_slope: f64,
}

impl EosTerms {
    pub fn pressure(&self, energy: f64) -> f64 {
        self.cold + self.thermal * energy
    }

    /// The terms of a material of which only the share `share` pushes.
    pub fn scaled(&self, share: f64) -> EosTerms {
        EosTerms {
            volume: self.volume,
            cold: share * self.cold,
            thermal: share * self.thermal,
            cold_slope: share * self.cold_slope,
            thermal_slope: share * self.thermal_slope,
        }
    }

    /// The isentropic bulk modulus ρc² at `energy` and the pressure `pressure`.
    pub fn bulk_modulus(&self, energy: f64, pressure: f64) -> f64 {
        self.volume * (pressure * self.thermal - self.cold_slope - self.thermal_slope * energy)
    }
}

/// The Chapman–Jouguet state of an explosive: the slowest steady detonation, in which the products
/// leave the front at their own sound speed (W. Fickett, W. C. Davis, *Detonation*, University of
/// California Press 1979, ch. 2).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChapmanJouguet {
    /// The detonation speed D.
    pub speed: f64,
    /// The volume ratio behind the front.
    pub volume: f64,
    /// The pressure behind the front, ρ₀D²(1 − V).
    pub pressure: f64,
}

/// Volume ratios the Chapman–Jouguet state is looked for at, from the products' limit of
/// compression to 1.
const CJ_SAMPLES: u32 = 2048;

impl Eos {
    pub fn name(&self) -> &'static str {
        match self {
            Eos::MieGruneisen { .. } => "Mie–Grüneisen",
            Eos::Polynomial { .. } => "polynomial",
            Eos::IdealGas { .. } => "ideal gas",
            Eos::Jwl { .. } => "JWL",
            Eos::Table { .. } => "tabulated",
        }
    }

    /// The internal energy per reference volume a step starts with.
    pub fn initial_energy(&self) -> f64 {
        match *self {
            Eos::MieGruneisen { .. } => 0.0,
            Eos::Polynomial { initial_energy, .. } | Eos::Jwl { initial_energy, .. } | Eos::Table { initial_energy, .. } => initial_energy,
            Eos::IdealGas { gamma, initial_pressure } => initial_pressure / (gamma - 1.0),
        }
    }

    /// The largest tensile pressure carried, when there is a limit.
    pub fn tension_limit(&self) -> Option<f64> {
        match *self {
            Eos::MieGruneisen { tension_limit, .. } | Eos::Polynomial { tension_limit, .. } | Eos::Table { tension_limit, .. } => tension_limit,
            Eos::IdealGas { .. } | Eos::Jwl { .. } => None,
        }
    }

    /// The pressure's terms at volume ratio `v` = V/V₀ of a material of reference density
    /// `density`; `None` where the equation has none (no volume left, a Mie–Grüneisen material
    /// compressed to the limit η = 1/s of its Hugoniot, or a volume outside a table).
    pub fn terms(&self, density: f64, v: f64) -> Option<EosTerms> {
        if !(v > 0.0 && v.is_finite()) {
            return None;
        }
        let (cold, thermal, cold_slope, thermal_slope) = match *self {
            Eos::MieGruneisen { sound_speed, slope, gruneisen, .. } => {
                let modulus = density * sound_speed * sound_speed;
                let eta = 1.0 - v;
                if eta > 0.0 {
                    let d = 1.0 - slope * eta;
                    if d <= 0.0 {
                        return None;
                    }
                    let hugoniot = modulus * eta / (d * d);
                    let rise = modulus * (1.0 + slope * eta) / (d * d * d);
                    let share = 1.0 - 0.5 * gruneisen * eta;
                    (hugoniot * share, gruneisen, 0.5 * gruneisen * hugoniot - rise * share, 0.0)
                } else {
                    (modulus * eta, gruneisen, -modulus, 0.0)
                }
            }
            Eos::Polynomial { c0, c1, c2, c3, c4, c5, c6, .. } => {
                let mu = 1.0 / v - 1.0;
                let dmu = -1.0 / (v * v);
                (
                    c0 + mu * (c1 + mu * (c2 + mu * c3)),
                    c4 + mu * (c5 + mu * c6),
                    dmu * (c1 + mu * (2.0 * c2 + 3.0 * mu * c3)),
                    dmu * (c5 + 2.0 * mu * c6),
                )
            }
            Eos::IdealGas { gamma, .. } => (0.0, (gamma - 1.0) / v, 0.0, -(gamma - 1.0) / (v * v)),
            Eos::Jwl { a, b, r1, r2, omega, .. } => {
                let part = |c: f64, r: f64| {
                    let e = c * libm::exp(-r * v);
                    let bracket = 1.0 - omega / (r * v);
                    (e * bracket, e * (omega / (r * v * v) - r * bracket))
                };
                let ((pa, da), (pb, db)) = (part(a, r1), part(b, r2));
                (pa + pb, omega / v, da + db, -omega / (v * v))
            }
            Eos::Table { ref points, .. } => {
                let i = points.partition_point(|p| p.volume < v).max(1);
                let (a, b) = (points.get(i - 1)?, points.get(i)?);
                if v < a.volume {
                    return None;
                }
                let (width, along) = (b.volume - a.volume, v - a.volume);
                let slope = (b.pressure - a.pressure) / width;
                let thermal_slope = (b.energy_factor - a.energy_factor) / width;
                (a.pressure + slope * along, a.energy_factor + thermal_slope * along, slope, thermal_slope)
            }
        };
        let all = [cold, thermal, cold_slope, thermal_slope];
        all.iter().all(|x| x.is_finite()).then_some(EosTerms { volume: v, cold, thermal, cold_slope, thermal_slope })
    }

    /// The detonation of a JWL explosive of reference density `density` at rest without pressure.
    /// The jump conditions give the products' Hugoniot, p = f + g (E₀ + ½ p (1 − V)), and the front
    /// speed D² = p/(ρ₀(1 − V)) of each of its states; the detonation is the slowest, the first one
    /// met from V = 1 down, where the line from the unburnt state touches the Hugoniot. That curve ends
    /// at 1 = ½ g (1 − V), g = ω/V: V = ω/(2 + ω). `None` for the other equations, and when none is slowest.
    pub fn chapman_jouguet(&self, density: f64) -> Option<ChapmanJouguet> {
        let Eos::Jwl { initial_energy, omega, .. } = *self else { return None };
        let square = |v: f64| -> f64 {
            let Some(t) = self.terms(density, v) else { return f64::INFINITY };
            let share = 1.0 - 0.5 * t.thermal * (1.0 - v);
            let p = t.pressure(initial_energy) / share;
            if share > 0.0 && p > 0.0 { p / (density * (1.0 - v)) } else { f64::INFINITY }
        };
        let least = omega / (2.0 + omega);
        let at = |i: u32| least + (1.0 - least) * f64::from(i) / f64::from(CJ_SAMPLES);
        let slowest = (2..CJ_SAMPLES - 1).rev().find(|&i| {
            let here = square(at(i));
            here < square(at(i + 1)) && here <= square(at(i - 1))
        })?;
        // Thirds of the interval around it; the speed is flat there, so its error is second order.
        let (mut low, mut high) = (at(slowest - 1), at(slowest + 1));
        for _ in 0..80 {
            let third = (high - low) / 3.0;
            if square(low + third) < square(high - third) {
                high -= third;
            } else {
                low += third;
            }
        }
        let volume = 0.5 * (low + high);
        let speed = square(volume).sqrt();
        (speed > 0.0 && speed.is_finite()).then_some(ChapmanJouguet { speed, volume, pressure: density * speed * speed * (1.0 - volume) })
    }

    /// The pressure and the bulk modulus a step starts with.
    pub fn initial_state(&self, density: f64) -> Option<(f64, f64)> {
        let t = self.terms(density, 1.0)?;
        let e = self.initial_energy();
        // The tension limit applies here too, so the modulus is the one the element update starts from.
        let p = match self.tension_limit() {
            Some(limit) => t.pressure(e).max(-limit),
            None => t.pressure(e),
        };
        Some((p, t.bulk_modulus(e, p)))
    }

    pub fn validate(&self, density: f64) -> Result<()> {
        match *self {
            Eos::MieGruneisen { sound_speed, slope, gruneisen, .. } => {
                positive("sound speed", sound_speed)?;
                nonnegative("Hugoniot slope", slope)?;
                nonnegative("Grüneisen coefficient", gruneisen)?;
            }
            Eos::Polynomial { c0, c1, c2, c3, c4, c5, c6, initial_energy, .. } => {
                for (what, v) in [("C0", c0), ("C1", c1), ("C2", c2), ("C3", c3), ("C4", c4), ("C5", c5), ("C6", c6)] {
                    finite(what, v)?;
                }
                nonnegative("initial energy", initial_energy)?;
            }
            Eos::IdealGas { gamma, initial_pressure } => {
                finite("ratio of specific heats", gamma)?;
                if gamma <= 1.0 {
                    return Err(Error::Invalid(format!("the ratio of specific heats is above 1, got {gamma}")));
                }
                positive("initial pressure", initial_pressure)?;
            }
            Eos::Jwl { a, b, r1, r2, omega, initial_energy } => {
                finite("A", a)?;
                finite("B", b)?;
                positive("R1", r1)?;
                positive("R2", r2)?;
                positive("ω", omega)?;
                positive("initial energy", initial_energy)?;
            }
            Eos::Table { ref points, initial_energy, .. } => {
                if points.len() < 2 || points.len() > MAX_TABLE_POINTS {
                    return Err(Error::Invalid(format!("a tabulated equation of state has 2 to {MAX_TABLE_POINTS} points, got {}", points.len())));
                }
                for p in points {
                    positive("volume ratio", p.volume)?;
                    finite("pressure", p.pressure)?;
                    nonnegative("energy factor", p.energy_factor)?;
                }
                for w in points.windows(2) {
                    let [a, b] = w else { continue };
                    if b.volume <= a.volume {
                        return Err(Error::Invalid(format!(
                            "the volume ratios of a tabulated equation of state must rise, got {} after {}",
                            b.volume, a.volume
                        )));
                    }
                    if b.pressure > a.pressure {
                        return Err(Error::Invalid(format!(
                            "the pressure of a tabulated equation of state must not rise with the volume, but it does from the volume ratio {} to {}",
                            a.volume, b.volume
                        )));
                    }
                }
                if points.first().is_none_or(|p| p.volume >= 1.0) || points.last().is_none_or(|p| p.volume <= 1.0) {
                    return Err(Error::Invalid(
                        "a tabulated equation of state needs points below and above the volume ratio 1, where the material starts".into(),
                    ));
                }
                nonnegative("initial energy", initial_energy)?;
            }
        }
        if let Some(limit) = self.tension_limit() {
            nonnegative("tension limit", limit)?;
        }
        match self.initial_state(density) {
            Some((_, modulus)) if modulus > 0.0 && modulus.is_finite() => Ok(()),
            _ => Err(Error::Invalid(format!(
                "the {} equation of state has no positive bulk modulus at the reference density, so the material is unstable from the start",
                self.name()
            ))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const COPPER: Eos = Eos::MieGruneisen { sound_speed: 3940.0, slope: 1.489, gruneisen: 2.0, tension_limit: None };
    const RHO: f64 = 8930.0;

    fn table(points: &[(f64, f64, f64)]) -> Eos {
        let points = points.iter().map(|&(volume, pressure, energy_factor)| EosPoint { volume, pressure, energy_factor }).collect();
        Eos::Table { points, initial_energy: 0.0, tension_limit: None }
    }

    fn all() -> [(Eos, f64); 5] {
        [
            (COPPER, RHO),
            (
                Eos::Polynomial { c0: 0.0, c1: 2.2e9, c2: 9.5e9, c3: 1.4e10, c4: 0.28, c5: 0.28, c6: 0.1, initial_energy: 2e5, tension_limit: None },
                1000.0,
            ),
            (Eos::IdealGas { gamma: 1.4, initial_pressure: 1e5 }, 1.2),
            (Eos::Jwl { a: 4e11, b: 4e9, r1: 4.5, r2: 1.1, omega: 0.3, initial_energy: 7e9 }, 1600.0),
            (table(&[(0.5, 9e9, 0.9), (0.8, 2e9, 0.6), (1.0, 0.0, 0.5), (1.2, -1e9, 0.4), (2.0, -1.2e9, 0.1)]), 1000.0),
        ]
    }

    /// On its Hugoniot the pressure and the energy are those of the jump conditions at every
    /// particle velocity: p = ρ₀ U_s u_p, η = u_p/U_s, E = p η/2.
    #[test]
    fn mie_gruneisen_reproduces_its_hugoniot() {
        for up in [1.0, 200.0, 1000.0, 3000.0] {
            let us = 3940.0 + 1.489 * up;
            let (p, eta) = (RHO * us * up, up / us);
            let got = COPPER.terms(RHO, 1.0 - eta).unwrap().pressure(0.5 * p * eta);
            assert!((got / p - 1.0).abs() < 1e-10, "{up}: {got} vs {p}");
        }
        // ρ₀c₀² at rest, the same from either side.
        for v in [1.0 - 1e-9, 1.0 + 1e-9] {
            let t = COPPER.terms(RHO, v).unwrap();
            assert!((t.bulk_modulus(0.0, 0.0) / (RHO * 3940.0 * 3940.0) - 1.0).abs() < 1e-6);
        }
        assert!(COPPER.terms(RHO, 1.0 - 1.0 / 1.489).is_none(), "compressed to its Hugoniot's limit");
    }

    /// The slopes against central differences.
    #[test]
    fn slopes_are_the_derivatives() {
        for (eos, rho) in all() {
            for v in [0.75, 0.95, 1.05, 1.5] {
                let h = 1e-6_f64;
                let (t, up, down) = (eos.terms(rho, v).unwrap(), eos.terms(rho, v + h).unwrap(), eos.terms(rho, v - h).unwrap());
                let (cold, thermal) = ((up.cold - down.cold) / (2.0 * h), (up.thermal - down.thermal) / (2.0 * h));
                let scale = t.cold_slope.abs().max(t.cold.abs());
                assert!((cold - t.cold_slope).abs() <= 1e-6 * scale, "{} at {v}: {cold} vs {}", eos.name(), t.cold_slope);
                assert!((thermal - t.thermal_slope).abs() < 1e-6, "{} at {v}", eos.name());
            }
        }
    }

    /// The ideal gas starts at its pressure with ρc² = γp, and is the polynomial of C₄ = C₅ = γ − 1.
    #[test]
    fn the_ideal_gas_is_a_polynomial() {
        let gas = Eos::IdealGas { gamma: 1.4, initial_pressure: 1e5 };
        let (p, k) = gas.initial_state(1.2).unwrap();
        assert!((p / 1e5 - 1.0).abs() < 1e-12 && (k / 1.4e5 - 1.0).abs() < 1e-12);
        let e = gas.initial_energy();
        let poly = Eos::Polynomial { c0: 0.0, c1: 0.0, c2: 0.0, c3: 0.0, c4: 0.4, c5: 0.4, c6: 0.0, initial_energy: e, tension_limit: None };
        for v in [0.3, 1.0, 4.0] {
            let (a, b) = (gas.terms(1.2, v).unwrap().pressure(e), poly.terms(1.2, v).unwrap().pressure(e));
            assert!((a / b - 1.0).abs() < 1e-12, "{v}");
        }
    }

    /// A table takes its points' values, the line between them, and nothing outside them.
    #[test]
    fn a_table_is_linear_between_its_points() {
        let eos = table(&[(0.8, 2e9, 0.6), (1.0, 0.0, 0.5), (1.25, -5e8, 0.5)]);
        let at = |v: f64| eos.terms(1000.0, v).unwrap();
        for (v, cold, thermal) in [(0.8, 2e9, 0.6), (0.9, 1e9, 0.55), (1.0, 0.0, 0.5), (1.125, -2.5e8, 0.5), (1.25, -5e8, 0.5)] {
            let t = at(v);
            assert!((t.cold - cold).abs() < 1.0 && (t.thermal - thermal).abs() < 1e-12, "{v}: {t:?}");
        }
        // The start is at a point: the compressed side gives the bulk modulus, 2 GPa over 0.2.
        let (p, k) = eos.initial_state(1000.0).unwrap();
        assert!(p.abs() < 1.0 && (k / 1e10 - 1.0).abs() < 1e-9, "{p} {k}");
        assert!(eos.terms(1000.0, 0.79).is_none() && eos.terms(1000.0, 1.26).is_none());
    }

    /// TNT with the published constants detonates as published (B. M. Dobratz, UCRL-52997, 1981:
    /// D = 6930 m/s, p = 21 GPa), and a gas of constant γ at V = γ/(γ + 1), D² = 2(γ² − 1)E₀/ρ₀.
    #[test]
    fn an_explosive_has_its_chapman_jouguet_state() {
        let tnt = Eos::Jwl { a: 371.2e9, b: 3.231e9, r1: 4.15, r2: 0.95, omega: 0.3, initial_energy: 7.0e9 };
        let cj = tnt.chapman_jouguet(1630.0).unwrap();
        assert!((cj.speed / 6930.0 - 1.0).abs() < 2e-3 && (cj.pressure / 21.0e9 - 1.0).abs() < 5e-3, "{cj:?}");
        for gamma in [1.4_f64, 2.0, 3.0] {
            let gas = Eos::Jwl { a: 0.0, b: 0.0, r1: 1.0, r2: 1.0, omega: gamma - 1.0, initial_energy: 2.0e6 };
            let cj = gas.chapman_jouguet(500.0).unwrap();
            let speed = (2.0 * (gamma * gamma - 1.0) * 2.0e6 / 500.0).sqrt();
            assert!((cj.speed / speed - 1.0).abs() < 1e-9 && (cj.volume - gamma / (gamma + 1.0)).abs() < 1e-6, "{gamma}: {cj:?}");
            assert!((cj.pressure / (500.0 * speed * speed / (gamma + 1.0)) - 1.0).abs() < 1e-5, "{gamma}: {cj:?}");
        }
        // A small ω lets the products be compressed far: the state lies at V = 0.2372, D = 1011.58 m/s (the least of
        // p/(ρ₀(1 − V)) along the Hugoniot).
        let soft = Eos::Jwl { a: 1.0e9, b: 0.0, r1: 1.2, r2: 1.0, omega: 0.01, initial_energy: 1.0e9 };
        let cj = soft.chapman_jouguet(1000.0).unwrap();
        assert!((cj.speed / 1011.58 - 1.0).abs() < 1e-5 && (cj.volume - 0.2372).abs() < 1e-3, "{cj:?}");
        assert!(COPPER.chapman_jouguet(RHO).is_none());
    }

    #[test]
    fn bad_constants_are_refused() {
        for (eos, rho) in all() {
            eos.validate(rho).unwrap();
            assert!(eos.terms(rho, 0.0).is_none() && eos.terms(rho, f64::NAN).is_none());
        }
        let refused = |eos: Eos, what: &str| {
            let e = eos.validate(1000.0).unwrap_err().to_string();
            assert!(e.contains(what), "{e}");
        };
        refused(Eos::MieGruneisen { sound_speed: 0.0, slope: 1.5, gruneisen: 2.0, tension_limit: None }, "sound speed");
        refused(Eos::MieGruneisen { sound_speed: 1500.0, slope: 1.5, gruneisen: 2.0, tension_limit: Some(-1.0) }, "tension limit");
        refused(Eos::IdealGas { gamma: 1.0, initial_pressure: 1e5 }, "specific heats");
        refused(Eos::Jwl { a: 1e11, b: 1e9, r1: 0.0, r2: 1.0, omega: 0.3, initial_energy: 1e9 }, "R1");
        let soft = Eos::Polynomial { c0: 0.0, c1: -1e9, c2: 0.0, c3: 0.0, c4: 0.0, c5: 0.0, c6: 0.0, initial_energy: 0.0, tension_limit: None };
        refused(soft, "bulk modulus");
        refused(table(&[(1.0, 0.0, 0.0)]), "2 to 1000 points");
        refused(table(&[(0.8, 1e9, 0.0), (0.8, 0.0, 0.0), (1.2, -1e9, 0.0)]), "must rise");
        refused(table(&[(0.8, 1e9, 0.0), (1.0, 2e9, 0.0), (1.2, -1e9, 0.0)]), "must not rise with the volume");
        refused(table(&[(0.5, 1e9, 0.0), (0.9, 0.0, 0.0)]), "below and above");
        refused(table(&[(0.8, f64::NAN, 0.0), (1.2, 0.0, 0.0)]), "pressure");
        refused(table(&[(0.8, 1e9, -1.0), (1.2, 0.0, 0.0)]), "energy factor");
        refused(table(&[(0.8, 1e9, 0.0), (1.2, 1e9, 0.0)]), "bulk modulus");
    }
}
