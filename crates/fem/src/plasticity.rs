//! Hypoelastic–plastic stress update of an isotropic material: von Mises (J2) plasticity with
//! isotropic, linear kinematic or Johnson–Cook hardening, integrated by radial return, and
//! Johnson–Cook damage.
//!
//! **Radial return** (J. C. Simo, T. J. R. Hughes, *Computational Inelasticity*, Springer 1998,
//! §3.3, Box 3.1 and 3.2; R. D. Krieg, D. B. Krieg, J. Press. Vessel Technol. 99(4):510–515,
//! 1977, for its accuracy): with shear modulus G and bulk modulus K, the pressure takes the
//! volumetric increment elastically, p ← p + K Δθ, and the deviator the elastic trial
//! s* = s + 2G Δe. With the back stress α (kinematic hardening), ξ* = s* − α and the trial
//! von Mises stress q* = √(3/2)‖ξ*‖. If q* exceeds the current yield stress, the equivalent
//! plastic strain increment Δε_p solves the consistency condition
//! q* − 3G Δε_p − H_k Δε_p = σ_y(ε_p + Δε_p, Δε_p / Δt, T), and with the flow direction
//! n = ξ*/‖ξ*‖: s = s* − 2G √(3/2) Δε_p n, α ← α + √(2/3) H_k Δε_p n (Prager's linear kinematic
//! rule; H_k the kinematic modulus, so the uniaxial stress rises by H_k Δε_p either way).
//! - linear hardening: Δε_p = (q* − σ_y)/(3G + H) in closed form;
//! - a hardening table: piecewise linear, solved exactly segment by segment;
//! - Johnson–Cook (rate and temperature dependent): a bracketed scalar Newton iteration with
//!   bisection safeguard on [0, (q* − σ_y)/(3G)] (the root is in it because σ_y only grows with
//!   Δε_p), capped at [`MAX_ITERATIONS`].
//!
//! **Johnson–Cook** flow stress σ_y = (A + B ε_pⁿ)(1 + C ln ε̇*)(1 − T*ᵐ) (G. R. Johnson,
//! W. H. Cook, Proc. 7th Int. Symp. Ballistics, 1983) with ε̇* = ε̇_p / ε̇₀ taken as at least 1
//! (the logarithm stays ≥ 0, which also removes its singularity at rest) and
//! T* = (T − T_room)/(T_melt − T_room) clamped to [0, 1]. The temperature is that at the start
//! of the increment; plastic work heats the material adiabatically, ΔT = χ q Δε_p / (ρ c_p).
//!
//! **Rate dependence** ([`Overstress`]) of a bilinear or tabulated flow stress Y: σ_y = Y(ε_p)(1 + (ε̇_p/D)^(1/n)), Perzyna's
//! viscoplastic flow in Cowper and Symonds's form, for explicit dynamics; the implicit points have no time and leave it out.
//!
//! **Johnson–Cook damage** (G. R. Johnson, W. H. Cook, Eng. Fract. Mech. 21(1):31–48, 1985):
//! D ← D + Δε_p / ε_f with ε_f = (D1 + D2 e^{D3 σ*})(1 + D4 ln ε̇*)(1 + D5 T*), σ* the mean
//! stress over the von Mises stress after the increment. A fracture strain below
//! [`MIN_FRACTURE_STRAIN`] counts as that (some published sets give negative values at high
//! triaxiality, where the point fails at once). The point has failed at D ≥ 1.
//!
//! **A fracture strain table** (Y. Bao, T. Wierzbicki, Int. J. Mech. Sci. 46(1):81–98, 2004) accumulates in the same way,
//! D ← D + Δε_p / ε_f(σ*), with ε_f interpolated between points of the triaxiality σ* and held beyond the ends; at or below a
//! cut-off triaxiality nothing is added (Bao & Wierzbicki, Eng. Fract. Mech. 72(7):1049–1069, 2005).
//!
//! **Shear fracture** (H. Hooputra, H. Gese, H. Dell, H. Werner, Int. J. Crashworthiness 9(5):449–464, 2004) goes beside such a
//! table with a sum of its own, D_s ← D_s + Δε_p / ε_s(θ), θ = (q − k σ_m)/τ_max with σ_m the mean stress and τ_max half the
//! difference of the largest and the smallest principal stress. The point's damage is the larger of the two sums.
//!
//! **Fracture energy** (A. Hillerborg, M. Modéer, P.-E. Petersson, Cem. Concr. Res. 6(6):773–781, 1976; the crack band of
//! Z. P. Bažant, B. H. Oh, Mater. Struct. 16:155–177, 1983). With G_f per area, a point whose damage (either of the two above)
//! reaches 1 does not fail but softens: it bears (1 − d) of the stress the return map gives, and d grows by
//! Δd = σ_y L Δε_p/(2 G_f), with σ_y the flow stress and L the size of the element, across which the crack runs. The energy
//! per area from there to d = 1 is ∫ (1 − d) σ_y L dε_p = 2 G_f ∫₀¹ (1 − d) dd = G_f, whatever the size and the hardening.
//! σ_y Δε_p is the plastic work where the flow is along the stress, which it always is with isotropic hardening. With kinematic
//! hardening it is along the stress less the back stress: once the direction of the load turns, the work is less than
//! σ_y Δε_p and the crack takes less than G_f. The state holds D = 1 + d, so the point has failed at D = 2.
//!
//! **Lemaitre's ductile damage** (J. Lemaitre, *A continuous damage mechanics model for ductile fracture*, J. Eng. Mater.
//! Technol. 107(1):83–89, 1985; J. Lemaitre, R. Desmorat, *Engineering Damage Mechanics*, Springer 2005): the metal between the
//! voids bears σ̃ = σ/(1 − D) and follows the law above (strain equivalence), so stress and stiffness fall with 1 − D. Past a
//! plastic strain p_D, D grows by (Y/S)^s Δε_p with the energy release rate Y = q̃²/6G + p̃²/2K, which is
//! q̃² R_ν/2E with R_ν = ⅔(1 + ν) + 3(1 − 2ν)(p̃/q̃)², and the point fails at D_c. The return is taken first and Y at its end,
//! from which D follows without iteration. The hardening curve is against ε_p itself.
//!
//! **One return map for both solvers.** [`J2::radial_return`] is the return above; explicit
//! dynamics calls it through [`J2::update`] on its hypoelastic stress, the implicit material
//! point ([`crate::elastoplastic`]) on its trial elastic strain, small or logarithmic, and adds
//! the consistent tangent [`J2::tangent`].
//!
//! The strain increment the update takes is the **mechanical** one: a caller with initial or
//! thermal strains subtracts their increment first.
//!
//! Stress 6-vectors hold tensor components (xx, yy, zz, xy, xz, yz), strain increments
//! engineering shears.

use fieldcraft_model::{Damage, Elastic, Hardening, Plastic};

use crate::concrete::Concrete;
use crate::material::{principal, von_mises};
use crate::{Error, Result};

/// Most iterations of the rate-dependent return mapping.
pub const MAX_ITERATIONS: u32 = 100;

/// The smallest Johnson–Cook fracture strain.
pub const MIN_FRACTURE_STRAIN: f64 = 1e-6; // unit-factors: a strain

/// The flow stress of a plastic material.
#[derive(Debug, Clone, PartialEq)]
pub enum Flow {
    /// σ_y = y0 + h ε_p (isotropic) or a surface of radius y0 moving with modulus h (kinematic).
    Linear {
        y0: f64,
        h: f64,
        kinematic: bool,
    },
    /// Isotropic hardening by (plastic strain, yield stress) points, constant after the last.
    Table(Vec<(f64, f64)>),
    JohnsonCook {
        a: f64,
        b: f64,
        n: f64,
        c: f64,
        m: f64,
        rate0: f64,
        room: f64,
        melt: f64,
    },
}

/// The rise of the flow stress with the plastic strain rate: Y (1 + (ε̇/D)^(1/n)), which is Perzyna's viscoplastic flow
/// ε̇ = D (q/Y − 1)ⁿ (P. Perzyna, *Fundamental problems in viscoplasticity*, Adv. Appl. Mech. 9:243–377, 1966) and the
/// law of G. R. Cowper, P. S. Symonds (*Strain-hardening and strain-rate effects in the impact loading of cantilever beams*,
/// Brown University, Div. Appl. Math. Report 28, 1957).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Overstress {
    /// D: the rate that doubles the flow stress.
    pub reference: f64,
    /// n ≥ 1.
    pub exponent: f64,
}

/// How a point's damage D grows with its plastic strain.
#[derive(Debug, Clone, PartialEq)]
pub enum PointDamage {
    /// Johnson and Cook's fracture strain, by its constants D1–D5. The stress does not know the damage.
    JohnsonCook([f64; 5]),
    /// Lemaitre's ductile damage, which takes its share of the stress (the module docs).
    Lemaitre {
        /// S.
        strength: f64,
        /// s.
        exponent: f64,
        /// p_D.
        threshold: f64,
        /// D_c, below 1.
        critical: f64,
    },
    /// (triaxiality, fracture strain) points, and the triaxiality up to which there is no damage. The stress does not know the
    /// damage.
    FractureTable(Vec<(f64, f64)>, Option<f64>, Option<PointShear>),
}

/// Fracture by shear: (θ, fracture strain) points, and the factor k of the mean stress in θ.
#[derive(Debug, Clone, PartialEq)]
pub struct PointShear {
    points: Vec<(f64, f64)>,
    pressure_factor: f64,
}

/// A hypoelastic, possibly plastic, isotropic material.
#[derive(Debug, Clone, PartialEq)]
pub struct J2 {
    pub shear: f64,
    pub bulk: f64,
    pub flow: Option<Flow>,
    /// The rate dependence of a flow stress that has none of its own ([`J2::with_overstress`]).
    pub overstress: Option<Overstress>,
    pub damage: Option<PointDamage>,
    /// Concrete that cracks and crushes, in place of a flow stress and a damage ([`J2::with_concrete`]).
    pub concrete: Option<Concrete>,
    /// G_f: a point softens after its damage has reached 1 ([`J2::with_fracture_energy`]).
    pub fracture_energy: Option<f64>,
    /// Whether the damage of an increment waits in [`PointState::pending`] for its surroundings' ([`J2::with_nonlocal_damage`]).
    pub nonlocal: bool,
    /// χ / c_p: the temperature rise per plastic work per mass (0 without heating).
    pub heating: f64,
}

/// The state of a material point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointState {
    pub stress: [f64; 6],
    pub back: [f64; 6],
    pub plastic_strain: f64,
    pub temperature: f64,
    pub damage: f64,
    /// The sums of a fracture strain table and of shear fracture beside it, whose larger one is the damage;
    /// or concrete's plastic strains in tension and in compression.
    pub sums: [f64; 2],
    /// The damage the last increment adds, by the two sums, before it is averaged ([`J2::take_damage`]).
    pub pending: [f64; 2],
    /// The size of the element the point stands for, which a crack's opening is spread over ([`J2::fracture_energy`]).
    pub size: f64,
}

impl PointState {
    pub fn new(temperature: f64) -> PointState {
        PointState { stress: [0.0; 6], back: [0.0; 6], plastic_strain: 0.0, temperature, damage: 0.0, sums: [0.0; 2], pending: [0.0; 2], size: 0.0 }
    }
}

/// What a radial return did: what the consistent tangent needs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Return {
    /// The equivalent plastic strain increment Δε_p.
    pub plastic_strain: f64,
    /// The trial von Mises stress of ξ* = s* − α, q* = √(3/2)‖ξ*‖.
    pub trial: f64,
    /// The flow direction ξ*/‖ξ*‖ (tensor components).
    pub normal: [f64; 6],
    /// The kinematic hardening modulus H_k.
    pub kinematic: f64,
    /// The slope of the flow stress against the plastic strain at the end of the increment.
    pub slope: f64,
    /// Whether the return went past a stretch of the flow stress that falls faster than the point unloads.
    pub fell: bool,
}

/// What one update did.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Increment {
    /// The equivalent plastic strain increment.
    pub plastic_strain: f64,
    /// Plastic work per volume, σ : Δε_p (q Δε_p for a metal). Signed: below 0 where a material widens against pressure.
    pub plastic_work: f64,
}

/// ‖s‖² of a symmetric tensor's 6-vector (tensor components).
fn norm2(s: &[f64; 6]) -> f64 {
    s[0] * s[0] + s[1] * s[1] + s[2] * s[2] + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5])
}

impl Flow {
    /// The flow stress at plastic strain `e`, plastic strain rate `rate` and temperature `t`, and
    /// its derivative with respect to the plastic strain increment over an increment `dt` (for
    /// the Newton iteration).
    fn stress(&self, e: f64, rate: f64, t: f64, dt: f64) -> (f64, f64) {
        match *self {
            Flow::Linear { y0, h, kinematic } => {
                if kinematic {
                    (y0, 0.0)
                } else {
                    (y0 + h * e, h)
                }
            }
            Flow::Table(ref points) => table(points, e),
            Flow::JohnsonCook { a, b, n, c, m, rate0, room, melt } => {
                let hardening = a + b * libm::pow(e.max(0.0), n);
                let d_hardening = if e > 0.0 {
                    b * n * libm::pow(e, n - 1.0)
                } else if n < 1.0 && b > 0.0 {
                    f64::INFINITY
                } else {
                    b * n
                };
                let ratio = rate / rate0;
                let (rate_term, d_rate) = if ratio > 1.0 && dt > 0.0 { (1.0 + c * libm::log(ratio), c / (rate * dt)) } else { (1.0, 0.0) };
                let homologous = ((t - room) / (melt - room)).clamp(0.0, 1.0);
                let thermal = if homologous > 0.0 { 1.0 - libm::pow(homologous, m) } else { 1.0 };
                (hardening * rate_term * thermal, (d_hardening * rate_term + hardening * d_rate) * thermal)
            }
        }
    }

    /// The least flow stress at any plastic strain, of a law without a rate or temperature term.
    fn least(&self) -> f64 {
        match self {
            Flow::Linear { y0, .. } => *y0,
            Flow::Table(points) => points.iter().fold(f64::INFINITY, |m, p| m.min(p.1)),
            Flow::JohnsonCook { a, .. } => *a,
        }
    }

    /// Whether a stretch of a table between the plastic strains `from` and `to` falls by `stiff` or faster.
    fn falls(&self, from: f64, to: f64, stiff: f64) -> bool {
        match self {
            Flow::Table(points) => {
                points.windows(2).any(|w| matches!(*w, [(ea, sa), (eb, sb)] if eb > from && ea < to && (sb - sa) / (eb - ea) <= -stiff))
            }
            _ => false,
        }
    }

    /// The kinematic hardening modulus.
    fn kinematic(&self) -> f64 {
        match *self {
            Flow::Linear { h, kinematic: true, .. } => h,
            _ => 0.0,
        }
    }

    /// The rate sensitivity's reference rate and the homologous temperature (for damage).
    fn rate_and_temperature(&self, t: f64) -> (f64, f64) {
        match *self {
            Flow::JohnsonCook { rate0, room, melt, .. } => (rate0, ((t - room) / (melt - room)).clamp(0.0, 1.0)),
            _ => (1.0, 0.0),
        }
    }
}

/// The strain of a fracture strain table at a triaxiality: straight between the points, constant beyond the ends.
fn fracture_strain(points: &[(f64, f64)], triaxiality: f64) -> f64 {
    let Some(&(first, strain)) = points.first() else { return MIN_FRACTURE_STRAIN };
    if triaxiality <= first {
        return strain;
    }
    for w in points.windows(2) {
        if let [(t0, s0), (t1, s1)] = *w
            && triaxiality < t1
        {
            // By its share of the way: between two very close points the slope itself can overflow.
            // The width of two distant ones can too: only then of halves, which the smallest numbers lose.
            let width = t1 - t0;
            let share = if width.is_finite() { (triaxiality - t0) / width } else { (triaxiality / 2.0 - t0 / 2.0) / (t1 / 2.0 - t0 / 2.0) };
            return s0 + share.clamp(0.0, 1.0) * (s1 - s0);
        }
    }
    points.last().map_or(strain, |p| p.1)
}

/// The yield stress of a hardening table at plastic strain `e`, and its slope.
fn table(points: &[(f64, f64)], e: f64) -> (f64, f64) {
    for w in points.windows(2) {
        if let [(e0, s0), (e1, s1)] = *w
            && e < e1
        {
            let slope = (s1 - s0) / (e1 - e0);
            return (s0 + slope * (e - e0).max(0.0), slope);
        }
    }
    (points.last().map_or(0.0, |p| p.1), 0.0)
}

impl J2 {
    /// The material of a model's isotropic elastic constants with its plasticity and damage.
    pub fn from_model(elastic: &Elastic, plastic: Option<&Plastic>, damage: Option<&Damage>) -> Result<J2> {
        let Elastic::Isotropic { young, poisson } = *elastic else {
            return Err(Error::NotSupported("plasticity of an orthotropic material".into()));
        };
        if let Some(Plastic::Concrete(_)) = plastic {
            return Err(Error::NotSupported("concrete outside explicit dynamics".into()));
        }
        let shear = young / (2.0 * (1.0 + poisson));
        let bulk = young / (3.0 * (1.0 - 2.0 * poisson));
        let mut heating = 0.0;
        let flow = plastic.and_then(|p| {
            Some(match p {
                Plastic::Concrete(_) => return None,
                Plastic::Bilinear { yield_stress, hardening_modulus, hardening } => {
                    Flow::Linear { y0: *yield_stress, h: *hardening_modulus, kinematic: *hardening == Hardening::Kinematic }
                }
                Plastic::Table { points } => Flow::Table(points.iter().map(|p| (p.strain, p.stress)).collect()),
                Plastic::JohnsonCook { a, b, n, c, m, reference_strain_rate, room_temperature, melt_temperature, specific_heat, taylor_quinney } => {
                    heating = specific_heat.map_or(0.0, |cp| taylor_quinney / cp);
                    Flow::JohnsonCook {
                        a: *a,
                        b: *b,
                        n: *n,
                        c: *c,
                        m: *m,
                        rate0: *reference_strain_rate,
                        room: *room_temperature,
                        melt: *melt_temperature,
                    }
                }
            })
        });
        let damage = damage.map(|d| match d {
            Damage::JohnsonCook { d1, d2, d3, d4, d5 } => PointDamage::JohnsonCook([*d1, *d2, *d3, *d4, *d5]),
            Damage::Lemaitre { strength, exponent, threshold, critical } => {
                PointDamage::Lemaitre { strength: *strength, exponent: *exponent, threshold: *threshold, critical: *critical }
            }
            Damage::FractureTable { points, cutoff, shear } => PointDamage::FractureTable(
                points.iter().map(|p| (p.triaxiality, p.strain)).collect(),
                *cutoff,
                shear
                    .as_ref()
                    .map(|s| PointShear { points: s.points.iter().map(|p| (p.ratio, p.strain)).collect(), pressure_factor: s.pressure_factor }),
            ),
        });
        if !(shear > 0.0 && bulk > 0.0 && shear.is_finite() && bulk.is_finite()) {
            return Err(Error::Invalid(format!("E = {young}, ν = {poisson} are not a stable material")));
        }
        Ok(J2 { shear, bulk, flow, overstress: None, damage, concrete: None, fracture_energy: None, nonlocal: false, heating })
    }

    /// The same material with a flow stress that rises with the plastic strain rate.
    pub fn with_overstress(self, overstress: Option<Overstress>) -> J2 {
        J2 { overstress, ..self }
    }

    /// The same material whose cracks take the energy `energy` per area.
    pub fn with_fracture_energy(self, energy: Option<f64>) -> J2 {
        J2 { fracture_energy: energy, ..self }
    }

    /// The same material whose damage grows by the average of its surroundings: [`J2::update`] leaves the damage as it was and
    /// what the increment adds in [`PointState::pending`]; the caller gives the average to [`J2::take_damage`].
    pub fn with_nonlocal_damage(self, nonlocal: bool) -> J2 {
        J2 { nonlocal, ..self }
    }

    /// Add the averaged damage `added` of an increment, and take the stress from the share the point bore to the one it bears
    /// now, so the next increment finds the undamaged metal's stress in it.
    pub fn take_damage(&self, state: &mut PointState, added: [f64; 2]) {
        let bore = self.intact(state.damage);
        match &self.damage {
            Some(PointDamage::FractureTable(..)) => {
                state.sums = std::array::from_fn(|k| state.sums[k] + added[k]);
                state.damage = state.sums[0].max(state.sums[1]);
            }
            Some(PointDamage::Lemaitre { critical, .. }) => state.damage = (state.damage + added[0]).min(*critical),
            _ => state.damage += added[0],
        }
        let bears = self.intact(state.damage);
        if bears < bore {
            state.stress = state.stress.map(|s| s * (bears / bore));
        }
    }

    /// The same elastic constants of a concrete.
    pub fn with_concrete(self, concrete: Concrete) -> J2 {
        J2 { concrete: Some(concrete), ..self }
    }

    /// The damage at which a point fails.
    pub fn critical_damage(&self) -> f64 {
        if self.concrete.is_some() {
            // Cracked concrete still bears compression.
            return f64::INFINITY;
        }
        match (&self.damage, self.fracture_energy) {
            (Some(PointDamage::Lemaitre { critical, .. }), _) => *critical,
            (Some(_), Some(_)) => 2.0,
            _ => 1.0,
        }
    }

    /// The share of the return map's stress that a point of damage `damage` bears.
    fn intact(&self, damage: f64) -> f64 {
        match (&self.damage, self.fracture_energy) {
            (Some(PointDamage::Lemaitre { .. }), _) => 1.0 - damage,
            (Some(_), Some(_)) => (2.0 - damage).clamp(0.0, 1.0),
            _ => 1.0,
        }
    }

    /// The damage of a point after the plastic strain `strain` at the flow stress `stress`, which adds the share
    /// `strain`/`fracture` up to 1 and opens a crack across an element of size `size` past it.
    fn cracked(&self, damage: f64, strain: f64, fracture: f64, stress: f64, size: f64) -> f64 {
        let reached = damage + strain / fracture;
        let Some(energy) = self.fracture_energy.filter(|_| reached > 1.0) else { return reached };
        // The strain left once the damage is 1.
        let opening = strain.min((reached - 1.0) * fracture);
        let grown = damage.max(1.0) + stress * size * opening / (2.0 * energy);
        // A point of no size, or an energy too small for the arithmetic, breaks at once.
        if size > 0.0 && grown <= 2.0 { grown } else { 2.0 }
    }

    /// Whether the flow stress depends on the temperature (Johnson–Cook softening).
    pub fn is_temperature_dependent(&self) -> bool {
        matches!(self.flow, Some(Flow::JohnsonCook { .. }))
    }

    /// The temperature a point starts at: Johnson–Cook's room temperature; 0 for a law that
    /// does not read it (a placeholder, never reported: see `is_temperature_dependent`).
    pub fn initial_temperature(&self) -> f64 {
        match self.flow {
            Some(Flow::JohnsonCook { room, .. }) => room,
            _ => 0.0,
        }
    }

    /// Update `state` over an increment of length `dt` with the deviatoric strain increment
    /// `dev` (engineering shears; its trace is ignored) and the volumetric strain increment
    /// `vol`, at the current density `density` (for heating).
    pub fn update(&self, state: &mut PointState, dev: &[f64; 6], vol: f64, dt: f64, density: f64) -> Result<Increment> {
        if let Some(c) = &self.concrete {
            return Ok(c.update(self.shear, self.bulk, state, dev, vol));
        }
        let (damage, sums) = (state.damage, state.sums);
        state.pending = [0.0; 2];
        // The undamaged metal's stress, which the return works on.
        let whole = self.intact(state.damage);
        if !(whole > 0.0) {
            state.stress = [0.0; 6];
            return Ok(Increment::default());
        }
        if whole < 1.0 {
            state.stress = state.stress.map(|s| s / whole);
        }
        let s = &mut state.stress;
        let mean = (s[0] + s[1] + s[2]) / 3.0;
        let tr = (dev[0] + dev[1] + dev[2]) / 3.0;
        let g2 = 2.0 * self.shear;
        // Trial deviator.
        let mut trial = [s[0] - mean + g2 * (dev[0] - tr), s[1] - mean + g2 * (dev[1] - tr), s[2] - mean + g2 * (dev[2] - tr), 0.0, 0.0, 0.0];
        for k in 3..6 {
            trial[k] = s[k] + self.shear * dev[k];
        }
        let pressure = mean + self.bulk * vol;
        let mut out = Increment::default();
        if let Some(r) = self.radial_return(state, &mut trial, dt)? {
            let q_new = r.trial - (3.0 * self.shear + r.kinematic) * r.plastic_strain;
            out = Increment { plastic_strain: r.plastic_strain, plastic_work: whole * q_new * r.plastic_strain };
            if self.heating > 0.0 && density > 0.0 {
                state.temperature += self.heating * out.plastic_work / density;
            }
        }
        // Without the mean stress, beside which a far smaller deviator would be lost to rounding.
        let deviator = trial;
        for k in 0..3 {
            trial[k] += pressure;
        }
        state.stress = trial;
        if let (Some(d), Some(flow)) = (&self.damage, &self.flow)
            && out.plastic_strain > 0.0
        {
            let q = von_mises(&deviator);
            let triaxiality = if q > 0.0 { pressure / q } else { 0.0 };
            let (rate0, homologous) = flow.rate_and_temperature(state.temperature);
            match d {
                PointDamage::JohnsonCook(d) => {
                    let rate = if dt > 0.0 { out.plastic_strain / dt / rate0 } else { 0.0 };
                    let log_rate = if rate > 1.0 { libm::log(rate) } else { 0.0 };
                    // The floor is for the Johnson–Cook fit only; a fracture table's strain is used as validated.
                    let fracture = ((d[0] + d[1] * libm::exp(d[2] * triaxiality)) * (1.0 + d[3] * log_rate) * (1.0 + d[4] * homologous))
                        .max(MIN_FRACTURE_STRAIN);
                    state.damage = self.cracked(state.damage, out.plastic_strain, fracture, q, state.size);
                }
                PointDamage::FractureTable(points, cutoff, shear) => {
                    let voids = cutoff.is_none_or(|c| triaxiality > c).then(|| fracture_strain(points, triaxiality));
                    let bands = shear.as_ref().map(|s| {
                        let [most, _, least] = principal(&deviator);
                        let shear = 0.5 * (most - least);
                        fracture_strain(&s.points, if shear > 0.0 { (q - s.pressure_factor * pressure) / shear } else { 0.0 })
                    });
                    // An open crack goes on opening by whichever of the two still acts.
                    let open = state.damage;
                    for (sum, fracture) in state.sums.iter_mut().zip([voids, bands]) {
                        if let Some(fracture) = fracture {
                            let fracture = fracture.max(f64::MIN_POSITIVE);
                            *sum = self.cracked(if open >= 1.0 { open } else { *sum }, out.plastic_strain, fracture, q, state.size);
                            state.damage = state.damage.max(*sum);
                        }
                    }
                }
                &PointDamage::Lemaitre { strength, exponent, threshold, critical } => {
                    // The part of the increment past the threshold.
                    let flowed = out.plastic_strain.min(state.plastic_strain - threshold);
                    if flowed > 0.0 {
                        let release = q * q / (6.0 * self.shear) + pressure * pressure / (2.0 * self.bulk);
                        let grown = state.damage + libm::pow(release / strength, exponent) * flowed;
                        // The average decides when a metal with neighbours breaks.
                        state.damage = if self.nonlocal { grown } else { grown.min(critical) };
                    }
                }
            }
        }
        if self.nonlocal {
            state.pending = if let Some(PointDamage::FractureTable(..)) = &self.damage {
                [state.sums[0] - sums[0], state.sums[1] - sums[1]]
            } else {
                [state.damage - damage, 0.0]
            };
            (state.damage, state.sums) = (damage, sums);
        }
        let whole = self.intact(state.damage);
        if whole < 1.0 {
            state.stress = state.stress.map(|s| s * whole);
        }
        Ok(out)
    }

    /// The radial return of a trial deviator `trial` (tensor components) from `state`: when the
    /// trial von Mises stress exceeds the yield stress, `trial` is moved back to the yield
    /// surface, the back stress and the equivalent plastic strain of `state` are advanced, and
    /// what the consistent tangent needs is returned; `None` when the point stays elastic. An overstress whose
    /// rate times the time step underflows is an error.
    pub fn radial_return(&self, state: &mut PointState, trial: &mut [f64; 6], dt: f64) -> Result<Option<Return>> {
        let Some(flow) = self.flow.as_ref() else { return Ok(None) };
        let xi: [f64; 6] = std::array::from_fn(|k| trial[k] - state.back[k]);
        let norm = norm2(&xi).sqrt();
        let q = (1.5f64).sqrt() * norm;
        let (yield_now, _) = flow.stress(state.plastic_strain, 0.0, state.temperature, dt);
        if !(q > yield_now && norm > 0.0) {
            return Ok(None);
        }
        let hk = flow.kinematic();
        let overstress = self.overstress.filter(|_| dt > 0.0);
        // A product that underflows to zero would make the rate-dependent root meaningless: refused, not solved as rate-independent.
        if let Some(o) = &overstress
            && !(o.reference * dt > 0.0)
        {
            return Err(Error::Invalid(format!(
                "the reference strain rate {} times the time step {dt} underflows to zero: take a longer time step or a larger reference strain rate",
                o.reference
            )));
        }
        let de = match &overstress {
            Some(o) => self.viscoplastic_increment(flow, o, state, q, hk, dt),
            None => self.plastic_increment(flow, state, q, yield_now, hk, dt),
        };
        let n: [f64; 6] = xi.map(|x| x / norm);
        let radial = 2.0 * self.shear * (1.5f64).sqrt() * de;
        let shift = (2.0f64 / 3.0).sqrt() * hk * de;
        for k in 0..6 {
            trial[k] -= radial * n[k];
            state.back[k] += shift * n[k];
        }
        let rate = if dt > 0.0 { de / dt } else { 0.0 };
        let (y, mut slope) = flow.stress(state.plastic_strain + de, rate, state.temperature, dt);
        if let Some(o) = overstress {
            let ratio = rate / o.reference;
            // A rate or a ratio outside the normal numbers is taken in logarithms, as in the solve.
            let over = if rate.is_normal() && ratio.is_normal() {
                libm::pow(ratio, 1.0 / o.exponent)
            } else {
                libm::exp((libm::log(de) - libm::log(dt) - libm::log(o.reference)) / o.exponent)
            };
            slope = slope * (1.0 + over) + if de > 0.0 { y * over / (o.exponent * de) } else { 0.0 };
        }
        let fell = flow.falls(state.plastic_strain, state.plastic_strain + de, 3.0 * self.shear + hk);
        state.plastic_strain += de;
        Ok(Some(Return { plastic_strain: de, trial: q, normal: n, kinematic: hk, slope, fell }))
    }

    /// The consistent (algorithmic) tangent of the return map, dσ/dε of the stress after the
    /// update against the total strain of the increment (engineering-shear columns): the
    /// elasticity K I ⊗ I + 2G ℙ while elastic, and after a return
    /// K I ⊗ I + 2G θ ℙ − 2G θ̄ n ⊗ n with θ = 1 − 3G Δε_p / q*, θ̄ = 1/(1 + H/3G) − (1 − θ) and
    /// H the slope of the flow stress plus the kinematic modulus at the end of the increment
    /// (Simo & Hughes 1998, Box 3.2, eq. 3.3.10, in the equivalent plastic strain). `bulk`
    /// leaves out the volumetric part K I ⊗ I when false (the isochoric part a mixed element
    /// takes). `None` when 3G + H is not positive, at the end or on the way there: the point softens
    /// faster than it unloads elastically and has no tangent.
    pub fn tangent(&self, r: Option<&Return>, bulk: bool) -> Option<[[f64; 6]; 6]> {
        let g = self.shear;
        let (theta, theta_bar, n) = match r {
            None => (1.0, 0.0, [0.0; 6]),
            Some(r) => {
                let stiff = 3.0 * g + r.slope + r.kinematic;
                if r.fell || !(stiff > 0.0 && stiff.is_finite() && r.trial > 0.0) {
                    return None;
                }
                let theta = 1.0 - 3.0 * g * r.plastic_strain / r.trial;
                (theta, 3.0 * g / stiff - (1.0 - theta), r.normal)
            }
        };
        let k = if bulk { self.bulk } else { 0.0 };
        let identity = crate::constitutive::identity4();
        let mut d = [[0.0; 6]; 6];
        for a in 0..6 {
            for b in 0..6 {
                let (ia, ib) = (if a < 3 { 1.0 } else { 0.0 }, if b < 3 { 1.0 } else { 0.0 });
                d[a][b] = k * ia * ib + 2.0 * g * theta * (identity[a][b] - ia * ib / 3.0) - 2.0 * g * theta_bar * n[a] * n[b];
            }
        }
        Some(d)
    }

    /// The plastic strain increment of a trial state that yields, of a rate-dependent flow stress (backward Euler):
    /// q* − (3G + H_k) Δ = Y(ε + Δ)(1 + x) with Δ = D Δt xⁿ. In x the equation has no infinite slope at rest, and its root
    /// is below the x at which the least flow stress alone, or no stress at all, is left: Newton between the two.
    fn viscoplastic_increment(&self, flow: &Flow, o: &Overstress, state: &PointState, q: f64, hk: f64, dt: f64) -> f64 {
        let (e0, t) = (state.plastic_strain, state.temperature);
        let stiff = 3.0 * self.shear + hk;
        let (scale, most) = (o.reference * dt, q / stiff);
        let log_scale = libm::log(o.reference) + libm::log(dt);
        // The uncapped strain: a scale, a power or a product outside the normal numbers is taken in logarithms (an
        // infinite value stays infinite, and the cap then takes `most`).
        let raw = |x: f64| {
            let power = libm::pow(x, o.exponent);
            let direct = scale * power;
            if scale.is_normal() && power.is_normal() && direct.is_normal() { direct } else { libm::exp(log_scale + o.exponent * libm::log(x)) }
        };
        let strain = |x: f64| raw(x).min(most);
        let residual = |x: f64| {
            let de = strain(x);
            let (y, dy) = flow.stress(e0 + de, 0.0, t, dt);
            // d(raw)/dx = n raw / x: the slope stays finite where the power alone would overflow.
            let per = if x > 0.0 { o.exponent * raw(x) / x } else { 0.0 };
            (q - stiff * de - y * (1.0 + x), -(stiff + dy * (1.0 + x)) * per - y)
        };
        // Likewise the x at which the strain is `most`: past it the capped strain gives Newton no slope to go by.
        let ratio = most / scale;
        let full = if scale.is_normal() && ratio.is_normal() {
            libm::pow(ratio, 1.0 / o.exponent)
        } else {
            libm::exp((libm::log(most) - log_scale) / o.exponent)
        };
        if full < 0.5 * f64::EPSILON {
            // 1 + x is 1 up to the largest strain there is: the flow is that of the slow curve, and x itself may be too
            // small for a number.
            return self.plastic_increment(flow, state, q, flow.stress(e0, 0.0, t, 0.0).0, hk, 0.0);
        }
        let (mut lo, mut hi) = (0.0, full.min(q / flow.least()));
        let mut x = 0.5 * hi;
        for iteration in 0..MAX_ITERATIONS {
            let (r, dr) = residual(x);
            if r > 0.0 {
                lo = x;
            } else {
                hi = x;
            }
            if r.abs() <= 1e-13 * q || hi - lo <= 1e-15 * hi {
                break;
            }
            // A slope that is not finite gives no Newton step: bisect, so the bracket always shrinks. So does the second
            // half of the iterations, enough to close any bracket that Newton's small steps left open.
            let newton = x - r / dr;
            let steps = iteration < MAX_ITERATIONS / 2 && dr.is_finite() && newton.is_finite() && newton > lo && newton < hi;
            x = if steps { newton } else { 0.5 * (lo + hi) };
        }
        strain(x)
    }

    /// The plastic strain increment of a trial state that yields.
    fn plastic_increment(&self, flow: &Flow, state: &PointState, q: f64, yield_now: f64, hk: f64, dt: f64) -> f64 {
        let g3 = 3.0 * self.shear;
        let (e0, t) = (state.plastic_strain, state.temperature);
        match flow {
            Flow::Linear { h, kinematic, .. } => (q - yield_now) / (g3 + if *kinematic { hk } else { *h }),
            Flow::Table(points) => {
                // Walk the segments from the current one: on a segment of slope h starting at
                // (e_a, s_a), q − 3G Δ = s_a + h (e0 + Δ − e_a).
                for w in points.windows(2) {
                    let [(ea, sa), (eb, sb)] = *w else { continue };
                    if eb <= e0 {
                        continue;
                    }
                    let h = (sb - sa) / (eb - ea);
                    let at = sa + h * (e0 - ea);
                    let de = (q - at) / (g3 + h);
                    // A root before the segment's start belongs to an earlier segment, a root behind the current
                    // strain or past the segment's end is not on this one at all: none of them may be accepted
                    // (clamping a negative one to zero would take a state that has not yielded to this stress).
                    let end = e0 + de;
                    // Round-off at the segment's start, relative to its end.
                    let slack = 1e-12 * eb; // unit-factors: relative round-off
                    if de >= 0.0 && end >= ea - slack && end <= eb {
                        return de;
                    }
                }
                // Beyond the table: perfectly plastic at the last stress.
                let last = points.last().map_or(yield_now, |p| p.1);
                ((q - last) / g3).max(0.0)
            }
            Flow::JohnsonCook { .. } => {
                let residual = |de: f64| {
                    let rate = if dt > 0.0 { de / dt } else { 0.0 };
                    let (y, dy) = flow.stress(e0 + de, rate, t, dt);
                    (q - g3 * de - y, -g3 - dy)
                };
                let (mut lo, mut hi) = (0.0, ((q - yield_now) / g3).max(0.0));
                let mut de = 0.5 * hi;
                for _ in 0..MAX_ITERATIONS {
                    let (r, dr) = residual(de);
                    if r > 0.0 {
                        lo = de;
                    } else {
                        hi = de;
                    }
                    if r.abs() <= 1e-13 * q || hi - lo <= 1e-15 * hi {
                        break;
                    }
                    let newton = de - r / dr;
                    de = if newton.is_finite() && newton > lo && newton < hi { newton } else { 0.5 * (lo + hi) };
                }
                de
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::HardeningPoint;

    const E: f64 = 200_000.0;
    const NU: f64 = 0.3;

    fn material(plastic: Plastic) -> J2 {
        J2::from_model(&Elastic::Isotropic { young: E, poisson: NU }, Some(&plastic), None).unwrap()
    }

    /// Uniaxial stress at a constant strain rate: the axial strain increments by `de` while the
    /// lateral strain increment is found by a secant iteration on the point update itself so
    /// the lateral stresses vanish. Returns (axial strain, axial stress, plastic strain) per step.
    fn uniaxial(m: &J2, steps: &[f64], dt: f64) -> Vec<(f64, f64, f64)> {
        let mut s = PointState::new(m.initial_temperature());
        let mut out = Vec::new();
        let mut strain = 0.0;
        for de in steps {
            let run = |lateral: f64| {
                let mut t = s;
                let d = [*de, lateral * de, lateral * de, 0.0, 0.0, 0.0];
                m.update(&mut t, &d, d[0] + d[1] + d[2], dt, 7.8e-9).unwrap();
                t
            };
            let (mut a, mut b) = (-NU, -0.5);
            let (mut fa, mut fb) = (run(a).stress[1], run(b).stress[1]);
            for _ in 0..100 {
                if fb == fa || fb.abs() < 1e-12 {
                    break;
                }
                let c = b - fb * (b - a) / (fb - fa);
                (a, fa) = (b, fb);
                b = c;
                fb = run(b).stress[1];
            }
            s = run(b);
            strain += de;
            out.push((strain, s.stress[0], s.plastic_strain));
        }
        out
    }

    #[test]
    fn bilinear_uniaxial_curve_and_unloading() {
        let (y0, h) = (250.0, 2000.0);
        for kinematic in [false, true] {
            let hardening = if kinematic { Hardening::Kinematic } else { Hardening::Isotropic };
            let m = material(Plastic::Bilinear { yield_stress: y0, hardening_modulus: h, hardening });
            // Load to 1% strain, unload to −1%.
            let mut steps = vec![1e-4; 100];
            steps.extend(vec![-1e-4; 200]);
            let curve = uniaxial(&m, &steps, 1e-3);
            // Loading: σ = E ε below yield, then σ = y0 + H ε_p with ε = σ/E + ε_p, that is
            // σ = y0 + E_t (ε − y0/E), E_t = E H/(E + H).
            let et = E * h / (E + h);
            let (e1, s1, p1) = curve[99];
            let exact = y0 + et * (e1 - y0 / E);
            assert!((s1 - exact).abs() < 1e-9 * exact, "{kinematic}: {s1} vs {exact}");
            assert!((p1 - (s1 - y0) / h).abs() < 1e-12, "{p1}");
            // Unloading is elastic until the reversed yield: isotropic at −σ1, kinematic at
            // σ1 − 2 y0 (the surface keeps its size and moves).
            let reverse = if kinematic { s1 - 2.0 * y0 } else { -s1 };
            for (e, s, _) in &curve[100..] {
                let elastic = s1 - E * (e1 - e);
                if elastic > reverse + 1.0 {
                    assert!((s - elastic).abs() < 1e-8 * s1, "{kinematic}: {s} vs elastic {elastic}");
                }
            }
            let (_, s_end, _) = curve[299];
            assert!(s_end < reverse, "{kinematic}: {s_end} vs {reverse}");
            eprintln!("bilinear kinematic = {kinematic}: σ(1%) = {s1:.6} (exact {exact:.6}); reversed yield at {reverse:.3}; σ(−1%) = {s_end:.4}");
        }
    }

    #[test]
    fn table_and_johnson_cook_follow_their_flow_curves() {
        let points = vec![
            HardeningPoint { strain: 0.0, stress: 200.0 },
            HardeningPoint { strain: 0.01, stress: 300.0 },
            HardeningPoint { strain: 0.05, stress: 340.0 },
        ];
        let m = material(Plastic::Table { points });
        let curve = uniaxial(&m, &vec![2e-4; 400], 1e-3);
        for (_, s, p) in &curve {
            if *p > 0.0 {
                let want = table(&[(0.0, 200.0), (0.01, 300.0), (0.05, 340.0)], *p).0;
                assert!((s - want).abs() < 1e-8 * want, "{s} vs {want} at {p}");
            }
        }
        assert!(curve.last().unwrap().2 > 0.05, "past the table's end");
        // Johnson–Cook at a constant plastic rate: the stress is the flow stress at that rate.
        let (a, b, n, c) = (350.0, 275.0, 0.36, 0.022);
        let jc = Plastic::JohnsonCook {
            a,
            b,
            n,
            c,
            m: 1.0,
            reference_strain_rate: 1.0,
            room_temperature: 293.0,
            melt_temperature: 1356.0,
            specific_heat: None,
            taylor_quinney: 0.9,
        };
        let m = material(jc);
        let dt = 1e-6;
        let curve = uniaxial(&m, &vec![1e-3; 200], dt);
        let mut worst: f64 = 0.0;
        for w in curve.windows(2).skip(20) {
            let (_, s, p) = w[1];
            let rate = (p - w[0].2) / dt;
            let want = (a + b * libm::pow(p, n)) * (1.0 + c * libm::log(rate));
            worst = worst.max((s - want).abs() / want);
        }
        eprintln!("Johnson–Cook uniaxial: largest relative error of the flow stress {worst:.2e}");
        assert!(worst < 1e-9, "{worst}");
    }

    /// With a rate dependence the stress of every increment is the static flow stress times 1 + (ε̇/D)^(1/n), of the
    /// increment's own plastic strain rate, less the back stress; without time, or at a huge D, it is the static one.
    #[test]
    fn overstress_follows_the_plastic_strain_rate() {
        let table = vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.02, stress: 330.0 }];
        let softening = vec![HardeningPoint { strain: 0.0, stress: 300.0 }, HardeningPoint { strain: 0.05, stress: 200.0 }];
        for (plastic, moves) in [
            (Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 2000.0, hardening: Hardening::Isotropic }, 0.0),
            (Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 2000.0, hardening: Hardening::Kinematic }, 2000.0),
            (Plastic::Table { points: table }, 0.0),
            (Plastic::Table { points: softening }, 0.0),
        ] {
            for (reference, exponent) in [(40.4, 5.0), (6500.0, 4.0), (1.0, 1.0)] {
                let still = material(plastic.clone());
                let m = still.clone().with_overstress(Some(Overstress { reference, exponent }));
                let dt = 1e-6;
                let mut last = 0.0;
                for (_, s, p) in uniaxial(&m, &vec![2e-4; 200], dt) {
                    if p > last {
                        let (y, _) = m.flow.as_ref().unwrap().stress(p, 0.0, 0.0, dt);
                        let want = y * (1.0 + libm::pow((p - last) / dt / reference, 1.0 / exponent)) + moves * p;
                        assert!((s - want).abs() < 1e-9 * want, "{plastic:?}, D = {reference}, n = {exponent}: {s} vs {want} at {p}");
                    }
                    last = p;
                }
                assert!(last > 0.0 || exponent == 1.0, "{plastic:?}");
                assert_eq!(uniaxial(&m, &[1e-3; 20], 0.0), uniaxial(&still, &[1e-3; 20], 0.0), "no time, no rate");
            }
            let quick = material(plastic.clone()).with_overstress(Some(Overstress { reference: 1e30, exponent: 1.0 }));
            for (a, b) in uniaxial(&quick, &[1e-3; 20], 1e-6).iter().zip(uniaxial(&material(plastic), &[1e-3; 20], 1e-6)) {
                assert!((a.1 - b.1).abs() < 1e-9 * E, "{a:?} vs {b:?}");
            }
        }
    }

    /// The smallest reference rates, whose product with the increment is no normal number, are solved as well as any: the
    /// stress left is the static one times 1 + (Δε_p/(D Δt))^(1/n).
    #[test]
    fn overstress_holds_at_the_smallest_rates() {
        let (trial, n, dt) = (1e6, 100.0, 1e-9);
        for reference in [1e-280, 1e-290, 1e-300, 1e-305] {
            let m = material(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic })
                .with_overstress(Some(Overstress { reference, exponent: n }));
            let mut stress = [0.0, 0.0, 0.0, trial / 3.0_f64.sqrt(), 0.0, 0.0];
            let r = m.radial_return(&mut PointState::new(0.0), &mut stress, dt).unwrap().unwrap();
            let left = r.trial - 3.0 * m.shear * r.plastic_strain;
            let want = 250.0 * (1.0 + libm::exp((libm::log(r.plastic_strain) - libm::log(reference) - libm::log(dt)) / n));
            assert!(left > 1e5 && (left / want - 1.0).abs() < 1e-9 && r.slope.is_finite(), "D = {reference:e}: {left} vs {want}, {r:?}");
        }
    }

    /// Two points of a fracture strain table so close that the slope between them overflows are still read straight between.
    #[test]
    fn a_fracture_strain_between_close_points_is_finite() {
        let points = [(0.0, 0.25), (1e-310, 0.5), (1.0, 0.1)];
        assert!((fracture_strain(&points, 5e-311) - 0.375).abs() < 1e-9);
        for (t, want) in [(-1.0, 0.25), (0.5, 0.3), (1.0, 0.1), (2.0, 0.1)] {
            assert!((fracture_strain(&points, t) - want).abs() < 1e-12, "{t}");
        }
        // And between points whose distance is past the largest number.
        assert!((fracture_strain(&[(-1e308, 0.2), (1e308, 0.6)], 0.0) - 0.4).abs() < 1e-12);
    }

    /// So are a product D Δt past the largest number, a rate Δε_p/Δt or a share Δε_p/(D Δt) below the smallest, and a metal so
    /// stiff that its strain over D Δt is no number: the law still holds, slope and all.
    #[test]
    fn overstress_holds_where_its_parts_leave_the_numbers() {
        let n = 100.0;
        let metal = material(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic });
        let rigid = J2 { shear: 1e32 / 3.0, ..metal.clone() };
        for (m, trial, reference, dt) in
            [(&metal, 500.0, 1e308, 10.0), (&metal, 252.5, 1e-100, 1e100), (&metal, 252.5, 1e-150, 1e150), (&rigid, 500.0, 1e300, 1.0)]
        {
            let m = m.clone().with_overstress(Some(Overstress { reference, exponent: n }));
            let mut stress = [0.0, 0.0, 0.0, trial / 3.0_f64.sqrt(), 0.0, 0.0];
            let r = m.radial_return(&mut PointState::new(0.0), &mut stress, dt).unwrap().unwrap();
            let left = r.trial - 3.0 * m.shear * r.plastic_strain;
            let over = libm::exp((libm::log(r.plastic_strain) - libm::log(reference) - libm::log(dt)) / n);
            assert!((left / (250.0 * (1.0 + over)) - 1.0).abs() < 1e-9, "D = {reference:e}: {left}, {r:?}");
            let slope = 250.0 * over / (n * r.plastic_strain);
            assert!((r.slope / slope - 1.0).abs() < 1e-9, "D = {reference:e}: {} vs {slope}", r.slope);
        }
    }

    /// A reference rate whose product with the time step underflows to zero is refused, not solved as rate-independent.
    #[test]
    fn an_overstress_whose_product_underflows_is_refused() {
        let plastic = Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let m = material(plastic).with_overstress(Some(Overstress { reference: 1e-320, exponent: 1.0 }));
        let mut s = PointState::new(0.0);
        // Past the yield stress: below it there is no rate to take.
        assert!(m.update(&mut s, &[1e-2, 0.0, 0.0, 0.0, 0.0, 0.0], 0.0, 1e-6, 1.0).is_err());
    }

    /// So fast a reference rate that the overstress itself is below the numbers leaves the slow curve's stress.
    #[test]
    fn overstress_below_the_numbers_is_none() {
        let m = material(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic });
        for (dt, strain) in [(10.0, 2e-3), (1e20, 2e-3), (1e308, 2e-3), (1e308, 1e-3)] {
            let m = m.clone().with_overstress(Some(Overstress { reference: 1e308, exponent: 1.0 }));
            let mut s = PointState::new(0.0);
            m.update(&mut s, &[2.0 * strain, -strain, -strain, 0.0, 0.0, 0.0], 0.0, dt, 0.0).unwrap();
            assert!((von_mises(&s.stress) / 250.0 - 1.0).abs() < 1e-9 && s.plastic_strain > 0.0, "{dt} {strain}: {s:?}");
        }
    }

    /// A table that falls faster than 3G holds no stress on its way down: the return goes on to the stretch behind it, from a
    /// trial stress of 500 to 200 over 300/3G, with the slow curve alone and with an overstress too small to count.
    #[test]
    fn a_fall_steeper_than_the_unloading_is_jumped_over() {
        let points = [(0.0, 300.0), (1e-4, 200.0)].map(|(strain, stress)| HardeningPoint { strain, stress }).to_vec();
        let slow = material(Plastic::Table { points });
        let fast = slow.clone().with_overstress(Some(Overstress { reference: 1e30, exponent: 1.0 }));
        for m in [slow, fast] {
            let mut s = PointState::new(0.0);
            let mut trial = [0.0, 0.0, 0.0, 500.0 / 3f64.sqrt(), 0.0, 0.0];
            let r = m.radial_return(&mut s, &mut trial, 1e-6).unwrap().unwrap();
            assert!((s.plastic_strain / (300.0 / (3.0 * m.shear)) - 1.0).abs() < 1e-9, "{s:?}");
            assert!((von_mises(&trial) / 200.0 - 1.0).abs() < 1e-9, "{trial:?}");
            assert!(r.fell && m.tangent(Some(&r), true).is_none(), "no tangent joins the two stretches");
        }
    }

    /// The slope a return reports is that of its flow stress: the plastic strain grows with the trial stress by 1/(3G + H).
    #[test]
    fn overstress_reports_its_slope() {
        let m = material(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 2000.0, hardening: Hardening::Isotropic })
            .with_overstress(Some(Overstress { reference: 40.4, exponent: 5.0 }));
        let back = |shear: f64| m.radial_return(&mut PointState::new(0.0), &mut [0.0, 0.0, 0.0, shear, 0.0, 0.0], 1e-6).unwrap().unwrap();
        let (up, at, down) = (back(500.01), back(500.0), back(499.99));
        let by_trial = (up.plastic_strain - down.plastic_strain) / (up.trial - down.trial);
        assert!((by_trial * (3.0 * m.shear + at.slope) - 1.0).abs() < 1e-5, "{at:?}: {by_trial}");
    }

    #[test]
    fn heating_softens_and_damage_accumulates() {
        let jc = |cp: Option<f64>| Plastic::JohnsonCook {
            a: 350.0,
            b: 275.0,
            n: 0.36,
            c: 0.0,
            m: 1.0,
            reference_strain_rate: 1.0,
            room_temperature: 293.0,
            melt_temperature: 1356.0,
            specific_heat: cp,
            taylor_quinney: 0.9,
        };
        let el = Elastic::Isotropic { young: E, poisson: NU };
        let damage = Damage::JohnsonCook { d1: 0.5, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 };
        let cold = J2::from_model(&el, Some(&jc(None)), Some(&damage)).unwrap();
        let hot = J2::from_model(&el, Some(&jc(Some(3.83e8))), Some(&damage)).unwrap();
        let a = uniaxial(&cold, &vec![1e-3; 300], 1e-3);
        let b = uniaxial(&hot, &vec![1e-3; 300], 1e-3);
        assert!(b.last().unwrap().1 < a.last().unwrap().1);
        // Constant fracture strain 0.5: D = ε_p / 0.5.
        let mut s = PointState::new(293.0);
        for _ in 0..300 {
            cold.update(&mut s, &[1e-3, -5e-4, -5e-4, 0.0, 0.0, 0.0], 0.0, 1e-3, 7.8e-9).unwrap();
        }
        assert!((s.damage - s.plastic_strain / 0.5).abs() < 1e-12, "{} vs {}", s.damage, s.plastic_strain);
    }

    /// Under a held pressure a perfectly plastic metal sheared at one volume flows at one triaxiality p/σ_y, so its damage is
    /// ε_p/ε_f(p/σ_y): at the points of the table, between them, beyond its ends, and none up to the cut-off. The shares of
    /// stretches at different triaxialities add up.
    #[test]
    fn a_fracture_table_damages_by_the_triaxiality() {
        let elastic = Elastic::Isotropic { young: 2.0e11, poisson: 0.3 };
        let yield_stress = 4.0e8;
        let plastic = Plastic::Bilinear { yield_stress, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let points = [(-0.25, 1.5), (0.0, 0.5), (0.5, 0.25)].map(|(triaxiality, strain)| fieldcraft_model::FracturePoint { triaxiality, strain });
        let with =
            |cutoff| J2::from_model(&elastic, Some(&plastic), Some(&Damage::FractureTable { points: points.to_vec(), cutoff, shear: None })).unwrap();
        let m = with(None);
        // Bring the point to the pressure of a triaxiality, then shear it until its plastic strain has grown by `by`.
        let stretch = |m: &J2, s: &mut PointState, triaxiality: f64, by: f64| {
            let mean = (s.stress[0] + s.stress[1] + s.stress[2]) / 3.0;
            m.update(s, &[0.0; 6], (triaxiality * yield_stress - mean) / m.bulk, 1.0, 1.0).unwrap();
            let from = s.plastic_strain;
            while s.plastic_strain - from < by {
                m.update(s, &[0.0, 0.0, 0.0, 0.002, 0.0, 0.0], 0.0, 1.0, 1.0).unwrap();
            }
            s.plastic_strain - from
        };
        for (triaxiality, fracture) in [(-1.0, 1.5), (-0.25, 1.5), (-0.125, 1.0), (0.0, 0.5), (0.25, 0.375), (0.5, 0.25), (2.0, 0.25)] {
            let mut s = PointState::new(0.0);
            let flowed = stretch(&m, &mut s, triaxiality, 0.1);
            assert!((s.damage - flowed / fracture).abs() < 1e-9, "{triaxiality}: {} vs {}", s.damage, flowed / fracture);
            assert!((von_mises(&s.stress) / yield_stress - 1.0).abs() < 1e-9 && m.critical_damage() == 1.0);
        }
        let mut s = PointState::new(0.0);
        let shares = stretch(&m, &mut s, 0.5, 0.05) / 0.25 + stretch(&m, &mut s, -0.125, 0.1);
        assert!((s.damage - shares).abs() < 1e-9, "{} vs {shares}", s.damage);
        let cut = with(Some(-0.2));
        for (triaxiality, fracture) in [(-0.25, f64::INFINITY), (-0.125, 1.0)] {
            let mut s = PointState::new(0.0);
            let flowed = stretch(&cut, &mut s, triaxiality, 0.1);
            assert!((s.damage - flowed / fracture).abs() < 1e-9, "{triaxiality}: {}", s.damage);
        }
    }

    /// Shear has θ = √3 (1 − k σ*) and a bar 2 (1 − k σ*). Shear fracture sums up apart from the table beside it, the damage is the
    /// larger of the two, and a crack that it starts takes the fracture energy.
    #[test]
    fn shear_fracture_sums_up_apart() {
        let elastic = Elastic::Isotropic { young: 2.0e11, poisson: 0.3 };
        let yield_stress = 4.0e8;
        let plastic = Plastic::Bilinear { yield_stress, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let damage = Damage::FractureTable {
            points: [(0.0, 1.0), (0.5, 0.1)].map(|(triaxiality, strain)| fieldcraft_model::FracturePoint { triaxiality, strain }).to_vec(),
            cutoff: None,
            shear: Some(fieldcraft_model::ShearFracture {
                points: [(1.5, 0.4), (2.0, 0.2)].map(|(ratio, strain)| fieldcraft_model::ShearFracturePoint { ratio, strain }).to_vec(),
                pressure_factor: 0.3,
            }),
        };
        let m = J2::from_model(&elastic, Some(&plastic), Some(&damage)).unwrap();
        let (shear, bar) = ([0.0, 0.0, 0.0, 0.002, 0.0, 0.0], [0.002, -0.001, -0.001, 0.0, 0.0, 0.0]);
        let stretch = |s: &mut PointState, dev: &[f64; 6], triaxiality: f64, by: f64| {
            let mean = (s.stress[0] + s.stress[1] + s.stress[2]) / 3.0;
            m.update(s, &[0.0; 6], (triaxiality * yield_stress - mean) / m.bulk, 1.0, 1.0).unwrap();
            let from = s.plastic_strain;
            while s.plastic_strain - from < by {
                m.update(s, dev, 0.0, 1.0, 1.0).unwrap();
            }
            s.plastic_strain - from
        };
        let close = |got: f64, want: f64| assert!((got - want).abs() < 1e-9, "{got} vs {want}");
        // Between the points: 0.4 − 0.4 (θ − 1.5).
        let at = |theta: f64| 0.4 - 0.4 * (theta - 1.5);
        let mut s = PointState::new(0.0);
        let first = stretch(&mut s, &shear, 0.0, 0.1);
        close(s.damage, first / at(3f64.sqrt()));
        // θ = 1.47, before the first point, and the voids' strain is a tenth of the one before: they overtake.
        let second = stretch(&mut s, &shear, 0.5, 0.05);
        close(s.sums[1], first / at(3f64.sqrt()) + second / 0.4);
        close(s.damage, first + second / 0.1);
        for (triaxiality, strain) in [(0.2, at(1.88)), (-0.1, 0.2)] {
            let mut s = PointState::new(0.0);
            let flowed = stretch(&mut s, &bar, triaxiality, 0.02);
            close(s.sums[1], flowed / strain);
        }
        // Without the factor k the mean stress changes nothing, however large it is.
        let mut free = damage.clone();
        if let Damage::FractureTable { shear: Some(s), .. } = &mut free {
            s.pressure_factor = 0.0;
        }
        let free = J2::from_model(&elastic, Some(&plastic), Some(&free)).unwrap();
        for vol in [0.0, -1e15] {
            let mut s = PointState::new(0.0);
            free.update(&mut s, &[0.0, 0.0, 0.0, 0.01, 0.0, 0.0], vol, 1.0, 1.0).unwrap();
            assert!(s.plastic_strain > 0.0);
            close(s.sums[1], s.plastic_strain / at(3f64.sqrt()));
        }
        let (size, energy) = (2e-3, 4.0e4);
        let m = m.clone().with_fracture_energy(Some(energy));
        let mut s = PointState { size, ..PointState::new(0.0) };
        while s.damage < m.critical_damage() {
            m.update(&mut s, &shear, 0.0, 1.0, 1.0).unwrap();
            assert!(s.plastic_strain < 1.0, "{s:?}");
        }
        let breaks = at(3f64.sqrt()) + 2.0 * energy / (yield_stress * size);
        assert!((s.plastic_strain - breaks).abs() < 0.0015, "{} vs {breaks}", s.plastic_strain);
        // Voids bring the damage to exactly 1 and then stop, at their cutoff: the shear opens the crack from there.
        let mut cut = damage.clone();
        if let Damage::FractureTable { cutoff, .. } = &mut cut {
            *cutoff = Some(0.1);
        }
        let cut = J2::from_model(&elastic, Some(&plastic), Some(&cut)).unwrap().with_fracture_energy(Some(energy));
        let mut s = PointState { size, damage: 1.0, sums: [1.0, 0.2], ..PointState::new(0.0) };
        cut.update(&mut s, &[0.0, 0.0, 0.0, 0.01, 0.0, 0.0], 0.0, 1.0, 1.0).unwrap();
        let opened = yield_stress * size * s.plastic_strain / (2.0 * energy);
        assert!(s.plastic_strain > 0.0 && (s.damage - 1.0 - opened).abs() < 1e-9, "{s:?}");
    }

    /// From the damage 1 to the break a sheared point takes the fracture energy per area, G_f = L ∫ σ_y dε_p of what it bears,
    /// whatever its size and hardening; a perfectly plastic one over the plastic strain 2 G_f/(σ_y L), its stress falling
    /// straight. Without a size it breaks at once.
    /// A point that waits for its surroundings' damage and is given its own back follows the one that does not wait, stress and
    /// all.
    #[test]
    fn damage_that_waits_is_the_same_when_it_is_its_own() {
        let elastic = Elastic::Isotropic { young: E, poisson: NU };
        let plastic = Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let table = Damage::FractureTable {
            points: vec![fieldcraft_model::FracturePoint { triaxiality: 0.0, strain: 0.5 }],
            cutoff: None,
            shear: Some(fieldcraft_model::ShearFracture {
                points: vec![fieldcraft_model::ShearFracturePoint { ratio: 1.7, strain: 0.4 }],
                pressure_factor: 0.0,
            }),
        };
        let lemaitre = Damage::Lemaitre { strength: 0.05, exponent: 1.0, threshold: 0.01, critical: 0.5 };
        for damage in [Damage::JohnsonCook { d1: 0.3, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 }, table, lemaitre] {
            let m = J2::from_model(&elastic, Some(&plastic), Some(&damage)).unwrap();
            let waiting = m.clone().with_nonlocal_damage(true);
            let (mut a, mut b) = (PointState::new(0.0), PointState::new(0.0));
            for _ in 0..100 {
                let shear = [0.0, 0.0, 0.0, 0.005, 0.0, 0.0];
                let before = b.damage;
                m.update(&mut a, &shear, 0.0, 1.0, 1.0).unwrap();
                waiting.update(&mut b, &shear, 0.0, 1.0, 1.0).unwrap();
                assert_eq!(b.damage, before, "the damage waits");
                if matches!(damage, Damage::Lemaitre { .. }) {
                    assert!((von_mises(&b.stress) / (1.0 - before) - von_mises(&a.stress) / (1.0 - a.damage)).abs() < 1e-9 * 250.0);
                }
                let own = b.pending;
                waiting.take_damage(&mut b, own);
                assert!((a.damage - b.damage).abs() < 1e-12 && (a.sums[1] - b.sums[1]).abs() < 1e-12, "{damage:?}: {a:?} {b:?}");
                assert!((von_mises(&a.stress) - von_mises(&b.stress)).abs() < 1e-9 * 250.0, "{damage:?}: {a:?} {b:?}");
            }
            assert!(b.damage > 0.4, "{damage:?}: {b:?}");
        }
    }

    #[test]
    fn a_crack_takes_the_fracture_energy_at_every_size() {
        let elastic = Elastic::Isotropic { young: 2.0e11, poisson: 0.3 };
        let (yield_stress, starts, energy) = (4.0e8, 0.05, 4.0e4);
        let damage = Damage::JohnsonCook { d1: starts, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 };
        for (size, hardening_modulus) in [(5e-4, 0.0), (2e-3, 0.0), (4e-3, 0.0), (2e-3, 2.0e9)] {
            let plastic = Plastic::Bilinear { yield_stress, hardening_modulus, hardening: Hardening::Isotropic };
            let m = J2::from_model(&elastic, Some(&plastic), Some(&damage)).unwrap().with_fracture_energy(Some(energy));
            let mut s = PointState { size, ..PointState::new(0.0) };
            let (mut work, mut before, mut steps) = (0.0, 0.0, 0);
            while s.damage < m.critical_damage() {
                let bears = von_mises(&s.stress);
                before = s.plastic_strain;
                let was = s.damage;
                let inc = m.update(&mut s, &[0.0, 0.0, 0.0, 5e-5, 0.0, 0.0], 0.0, 1.0, 1.0).unwrap();
                if was >= 1.0 {
                    work += 0.5 * (bears + von_mises(&s.stress)) * inc.plastic_strain;
                    if hardening_modulus == 0.0 && s.damage < 2.0 {
                        let d = yield_stress * size * (s.plastic_strain - starts) / (2.0 * energy);
                        assert!((von_mises(&s.stress) / yield_stress - (1.0 - d)).abs() < 1e-6, "{size}: {} at {d}", von_mises(&s.stress));
                    }
                }
                steps += 1;
                assert!(steps < 100_000);
            }
            assert!((work * size / energy - 1.0).abs() < 0.01, "{size}: {}", work * size);
            if hardening_modulus == 0.0 {
                let breaks = starts + 2.0 * energy / (yield_stress * size);
                assert!(before < breaks && s.plastic_strain > breaks * (1.0 - 1e-6), "{size}: {before} {} vs {breaks}", s.plastic_strain);
            }
            m.update(&mut s, &[0.0, 0.0, 0.0, 1e-3, 0.0, 0.0], 1e-3, 1.0, 1.0).unwrap();
            assert!(s.stress == [0.0; 6] && s.damage == 2.0, "{s:?}");
        }
        let plastic = Plastic::Bilinear { yield_stress, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let m = J2::from_model(&elastic, Some(&plastic), Some(&damage)).unwrap().with_fracture_energy(Some(energy));
        let mut s = PointState::new(0.0);
        while s.plastic_strain < starts {
            assert!(s.damage < 1.0);
            m.update(&mut s, &[0.0, 0.0, 0.0, 1e-3, 0.0, 0.0], 0.0, 1.0, 1.0).unwrap();
        }
        assert!(s.damage == 2.0, "{s:?}");
    }

    /// A perfectly plastic bar has R_ν = 1, so its damage grows evenly past the threshold, by (σ_y²/2ES)^s per plastic strain, its
    /// stress is (1 − D) σ_y and it unloads by E (1 − D); in shear R_ν = ⅔(1 + ν). At D_c the damage stays.
    #[test]
    fn lemaitres_damage_follows_its_closed_form() {
        let (yield_stress, strength, exponent, threshold, critical) = (400.0, 0.1, 1.5, 0.02, 0.6);
        let elastic = Elastic::Isotropic { young: E, poisson: NU };
        let plastic = Plastic::Bilinear { yield_stress, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let m = J2::from_model(&elastic, Some(&plastic), Some(&Damage::Lemaitre { strength, exponent, threshold, critical })).unwrap();
        let rate = |triaxial: f64| (yield_stress * yield_stress * triaxial / (2.0 * E * strength)).powf(exponent);
        let mut steps = vec![3e-4; 200];
        steps.push(-1e-4);
        let curve = uniaxial(&m, &steps, 1e-3);
        for (_, s, p) in &curve[10..200] {
            let d = rate(1.0) * (p - threshold).max(0.0);
            assert!(d < critical && (s - (1.0 - d) * yield_stress).abs() < 1e-8 * yield_stress, "{s} at {p}: damage {d}");
        }
        let d = rate(1.0) * (curve[200].2 - threshold);
        assert!(d > 0.2, "{d}");
        assert!((curve[199].1 - curve[200].1 - E * (1.0 - d) * 1e-4).abs() < 1e-6, "{:?} {:?}", curve[199], curve[200]);
        let mut s = PointState::new(0.0);
        for _ in 0..100 {
            m.update(&mut s, &[0.0, 0.0, 0.0, 1e-3, 0.0, 0.0], 0.0, 1e-3, 0.0).unwrap();
        }
        let d = rate(2.0 / 3.0 * (1.0 + NU)) * (s.plastic_strain - threshold);
        assert!((s.damage - d).abs() < 1e-10 && (von_mises(&s.stress) - (1.0 - d) * yield_stress).abs() < 1e-8 * yield_stress, "{s:?} vs {d}");
        for _ in 0..300 {
            m.update(&mut s, &[0.0, 0.0, 0.0, 1e-3, 0.0, 0.0], 0.0, 1e-3, 0.0).unwrap();
        }
        assert!(
            s.damage == critical && m.critical_damage() == critical && (von_mises(&s.stress) - 0.4 * yield_stress).abs() < 1e-8 * yield_stress,
            "{s:?}"
        );
        // Nothing hostile gets past D_c.
        m.update(&mut s, &[1e100, -1e100, 0.0, 0.0, 0.0, 0.0], 0.0, 1e-3, 0.0).unwrap();
        assert!(s.damage == critical, "{s:?}");
    }

    #[test]
    fn hostile_increments_stay_finite() {
        let m = material(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic });
        let mut s = PointState::new(0.0);
        m.update(&mut s, &[1e3, -1e3, 0.0, 5e2, 0.0, 0.0], 0.0, 0.0, 0.0).unwrap();
        assert!(s.stress.iter().all(|x| x.is_finite()) && (von_mises(&s.stress) - 250.0).abs() < 1e-9 * 250.0);
        for (reference, exponent, dt) in [(1e-150, 1.0, 1e-150), (1e300, 100.0, 1e300), (40.0, 5.0, 1e-300), (1e-9, 100.0, 1e-9)] {
            let m = m.clone().with_overstress(Some(Overstress { reference, exponent }));
            let mut s = PointState::new(0.0);
            m.update(&mut s, &[1e3, -1e3, 0.0, 5e2, 0.0, 0.0], 0.0, dt, 0.0).unwrap();
            assert!(
                s.stress.iter().all(|x| x.is_finite()) && s.plastic_strain.is_finite() && s.plastic_strain >= 0.0,
                "{reference} {exponent} {dt}: {s:?}"
            );
        }
    }
}
