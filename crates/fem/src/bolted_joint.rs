//! Strength, separation and slip of a preloaded bolt under a tensile and a shear load: margins of
//! safety by hand formulas.
//!
//! Source, with its equation numbers: NASA-STD-5020B, *Requirements for Threaded Fastening
//! Systems in Spaceflight Hardware*, NASA, 2021 (public release, distribution unlimited).
//!
//! - **Preload** (§4.3.1). The largest initial preload is c_max (1 + Γ) P_nom (Eq. 3) and the
//!   smallest c_min (1 − Γ) P_nom (Eq. 4), Γ the scatter of the tightening method and c the
//!   tolerance of its controlled parameter. In service the largest gains what temperature adds
//!   (Eq. 1); the smallest loses the settling of the surfaces, creep and what temperature takes
//!   (Eq. 2, table 1). Eq. 5, which averages the scatter over the bolts of a joint, is not used:
//!   the smallest preload is that of one bolt, the lower of the two.
//! - **Bolt force** (§4.4.1). While the parts touch, the bolt carries P_p + n φ P_t (Eq. 8), with n
//!   the load introduction factor and φ = k_b / (k_b + k_c) (Eq. 9); once they have parted, P_t.
//! - **Tension** (§4.4.1). At the largest preload the parts would open at P′_sep = P_p,max / (1 − n φ)
//!   (Eq. 11) and the bolt break at P′_tu = (P_tu − P_p,max) / (n φ) (Eq. 10). Opening first, the
//!   bolt ends up with the applied load alone: MS = P_tu / (FF FS_u P_tL) − 1 (Eq. 6). Breaking
//!   first, the preload counts: MS = P′_tu / (FF FS_u P_tL) − 1 (Eq. 7; TFSR 12). No factor is put
//!   on the preload.
//! - **Shear** (§4.4.1). MS = P_su / (FF FS_u P_sL) − 1 (Eq. 14).
//! - **Tension with shear** (§4.4.4), without bolt bending, on the ultimate design loads:
//!   (P_su/P_su,allow)^1.2 + (P_tu/P_tu,allow)² ≤ 1 with the threads in the shear plane (Eq. 22),
//!   (P_su/P_su,allow)^2.5 + (P_tu/P_tu,allow)^1.5 ≤ 1 with the full shank in it (Eq. 20). The
//!   standard lets the preload be left out here. The sum is no margin; the margin given with it is
//!   a − 1, a the factor both loads can grow by together until the sum is 1 (the proportional
//!   increase that appendix A.10 defines the slip margin by).
//! - **Separation** (§4.4.3, A.11). MS = P_p,min / (FF FS_sep P_tL) − 1 (Eq. 19).
//! - **Slip** (A.10), bolt by bolt, the clamp force reduced by the whole tensile load:
//!   MS = μ P_p,min / (FF FS_slip (P_sL + μ P_tL)) − 1 (Eq. 86).
//!
//! A compressive load neither pulls the bolt nor opens the joint: it is read as no tension, and
//! its extra clamping is not counted for slip.

use crate::{Error, Result};

/// Settling of the surfaces when all clamped parts are metal, as a fraction of the smallest
/// initial preload (table 1).
pub const METAL_SETTLING: f64 = 0.05;

/// The largest friction coefficient without a test: clean, bare, dry metal (TFSR 14).
pub const FRICTION_BARE_METAL: f64 = 0.20;

/// The largest friction coefficient without a test for every other surface (TFSR 14).
pub const FRICTION_OTHER: f64 = 0.10;

/// Halvings of the search for the proportional load factor: below round-off of its bracket.
const HALVINGS: usize = 80;

/// How a bolt is tightened, and what its preload does afterwards.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tightening {
    /// P_nom, the nominal initial preload.
    pub nominal: f64,
    /// Γ, the preload's scatter (0.25: ±25 %).
    pub scatter: f64,
    /// c_min and c_max, the controlled parameter's tolerance (a torque of 40 ± 2: 0.95 and 1.05).
    pub tool: [f64; 2],
    /// The share of the smallest initial preload lost as the surfaces settle.
    pub settling: f64,
    /// The force the smallest preload loses in service, to creep and to temperature.
    pub loss: f64,
    /// The force the largest preload gains in service, to temperature.
    pub gain: f64,
}

/// The preloads that result.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Preload {
    pub initial_max: f64,
    pub initial_min: f64,
    pub max: f64,
    pub min: f64,
}

/// The joint, its bolts' allowable loads and the factors of safety.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// n, the load introduction factor, 0 to 1.
    pub load_introduction: f64,
    /// φ = k_b / (k_b + k_c), 0 up to but not 1.
    pub stiffness_ratio: f64,
    /// μ between the clamped parts; `None`: slip is not checked.
    pub friction: Option<f64>,
    /// P_tu, the bolt's allowable ultimate tensile load.
    pub tension: f64,
    /// P_su, its allowable ultimate shear load; needed when a bolt carries shear.
    pub shear: Option<f64>,
    /// Whether the threads lie in the shear plane.
    pub threads_in_shear: bool,
    /// FF, FS_u, FS_sep, and FS_slip (`None`: slip is not checked).
    pub fitting: f64,
    pub ultimate: f64,
    pub separation: f64,
    pub slip: Option<f64>,
}

/// What a bolt can fail by.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Check {
    Tension,
    Shear,
    Combined,
    Separation,
    Slip,
}

impl Check {
    pub fn name(self) -> &'static str {
        match self {
            Check::Tension => "tension",
            Check::Shear => "shear",
            Check::Combined => "combined",
            Check::Separation => "separation",
            Check::Slip => "slip",
        }
    }
}

/// One margin of safety, by equation `equation` of NASA-STD-5020B; negative: it does not hold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Margin {
    pub check: Check,
    pub value: f64,
    pub equation: &'static str,
}

/// A bolt under its limit loads.
#[derive(Debug, Clone, PartialEq)]
pub struct Assessment {
    /// The bolt's force at the largest preload under the limit load (Eq. 8, or the load alone
    /// once the parts have parted).
    pub bolt_force: f64,
    /// P′_sep, the tensile load that opens the joint at the largest preload (Eq. 11).
    pub opening_load: f64,
    /// P′_tu, the tensile load that breaks the bolt while the joint is closed (Eq. 10), not below
    /// zero; `None` when the bolt takes none of the load (n φ = 0).
    pub breaking_load: Option<f64>,
    /// The left side of Eq. 20 or 22; `None` unless the bolt carries tension and shear.
    pub interaction: Option<f64>,
    /// The margins of the checks that its loads call for.
    pub margins: Vec<Margin>,
    /// The largest preload alone reaches the allowable tensile load.
    pub overtightened: bool,
}

impl Assessment {
    /// The smallest margin; `None` when no load calls for a check.
    pub fn governing(&self) -> Option<&Margin> {
        self.margins.iter().min_by(|a, b| a.value.total_cmp(&b.value))
    }

    /// Whether every margin is zero or more and the preload alone does not break the bolt.
    pub fn holds(&self) -> bool {
        !self.overtightened && self.margins.iter().all(|m| m.value >= 0.0)
    }
}

fn within(what: &str, v: f64, low: f64, high: f64) -> Result<()> {
    if v.is_finite() && v >= low && v <= high { Ok(()) } else { Err(Error::Invalid(format!("{what} lies between {low} and {high}, got {v}"))) }
}

fn above_zero(what: &str, v: f64) -> Result<()> {
    if v.is_finite() && v > 0.0 { Ok(()) } else { Err(Error::Invalid(format!("{what} is a finite number above zero, got {v}"))) }
}

fn not_negative(what: &str, v: f64) -> Result<()> {
    if v.is_finite() && v >= 0.0 { Ok(()) } else { Err(Error::Invalid(format!("{what} is zero or a finite positive number, got {v}"))) }
}

impl Tightening {
    pub fn preload(&self) -> Result<Preload> {
        above_zero("the nominal preload", self.nominal)?;
        if !(self.scatter >= 0.0 && self.scatter < 1.0) {
            return Err(Error::Invalid(format!("the preload scatter is zero or more and below 1, got {}", self.scatter)));
        }
        let [low, high] = self.tool;
        within("the lower tool factor", low, 0.0, 1.0)?;
        above_zero("the lower tool factor", low)?;
        within("the upper tool factor", high, 1.0, 2.0)?;
        if !(self.settling >= 0.0 && self.settling < 1.0) {
            return Err(Error::Invalid(format!("the settling is zero or more and below 1, got {}", self.settling)));
        }
        not_negative("the preload lost in service", self.loss)?;
        not_negative("the preload gained in service", self.gain)?;
        let initial_max = high * (1.0 + self.scatter) * self.nominal;
        let initial_min = low * (1.0 - self.scatter) * self.nominal;
        let (max, min) = (initial_max + self.gain, initial_min * (1.0 - self.settling) - self.loss);
        if !(min > 0.0 && max.is_finite()) {
            return Err(Error::Invalid(format!("the smallest preload in service is {min}: nothing is left to clamp the joint")));
        }
        Ok(Preload { initial_max, initial_min, max, min })
    }
}

impl Joint {
    fn validate(&self) -> Result<()> {
        within("the load introduction factor", self.load_introduction, 0.0, 1.0)?;
        if !(self.stiffness_ratio >= 0.0 && self.stiffness_ratio < 1.0) {
            return Err(Error::Invalid(format!("the stiffness ratio kb / (kb + kc) is zero or more and below 1, got {}", self.stiffness_ratio)));
        }
        above_zero("the allowable tensile load", self.tension)?;
        if let Some(s) = self.shear {
            above_zero("the allowable shear load", s)?;
        }
        if let Some(mu) = self.friction {
            above_zero("the friction coefficient", mu)?;
        }
        for (what, v) in
            [("fitting", Some(self.fitting)), ("ultimate", Some(self.ultimate)), ("separation", Some(self.separation)), ("slip", self.slip)]
        {
            if let Some(v) = v
                && !(v >= 1.0 && v.is_finite())
            {
                return Err(Error::Invalid(format!("the {what} factor is 1 or more, got {v}")));
            }
        }
        Ok(())
    }

    /// The bolt under the limit loads `tension` (negative: compression) and `shear` (its size).
    pub fn assess(&self, preload: &Preload, tension: f64, shear: f64) -> Result<Assessment> {
        self.validate()?;
        if !tension.is_finite() {
            return Err(Error::Invalid(format!("the tensile load is a finite number, got {tension}")));
        }
        not_negative("the shear load", shear)?;
        let pull = tension.max(0.0);
        let share = self.load_introduction * self.stiffness_ratio;
        let overtightened = preload.max >= self.tension;
        let opening_load = preload.max / (1.0 - share);
        let breaking_load = (share > 0.0).then(|| ((self.tension - preload.max) / share).max(0.0));
        let bolt_force = if pull < opening_load { preload.max + share * pull } else { pull };
        let mut margins = Vec::new();
        let mut add = |check, value, equation| margins.push(Margin { check, value, equation });
        let design = self.fitting * self.ultimate;
        if pull > 0.0 {
            // Opening first (Eq. 6) unless the bolt breaks first (Eq. 7). A bolt that its preload
            // alone breaks can take no load, whatever its share of one.
            let breaks = if overtightened { Some(0.0) } else { breaking_load.filter(|b| *b < opening_load) };
            match breaks {
                Some(b) => add(Check::Tension, b / (design * pull) - 1.0, "Eq. 7"),
                None => add(Check::Tension, self.tension / (design * pull) - 1.0, "Eq. 6"),
            }
        }
        let mut interaction = None;
        if shear > 0.0 {
            let Some(allowable) = self.shear else {
                return Err(Error::Invalid("a bolt that carries shear needs an allowable shear load".into()));
            };
            add(Check::Shear, allowable / (design * shear) - 1.0, "Eq. 14");
            if pull > 0.0 {
                let (s, t) = (design * shear / allowable, design * pull / self.tension);
                let (a, b, equation) = if self.threads_in_shear { (1.2, 2.0, "Eq. 22") } else { (2.5, 1.5, "Eq. 20") };
                let sum = |k: f64| libm::pow(k * s, a) + libm::pow(k * t, b);
                interaction = Some(sum(1.0));
                add(Check::Combined, proportional(sum, (1.0 / s).min(1.0 / t)) - 1.0, equation);
            }
        }
        if pull > 0.0 {
            add(Check::Separation, preload.min / (self.fitting * self.separation * pull) - 1.0, "Eq. 19");
        }
        if let (Some(mu), Some(factor)) = (self.friction, self.slip)
            && shear > 0.0
        {
            add(Check::Slip, mu * preload.min / (self.fitting * factor * (shear + mu * pull)) - 1.0, "Eq. 86");
        }
        if let Some(m) = margins.iter().find(|m| !m.value.is_finite()) {
            return Err(Error::Invalid(format!("the {} margin is not finite: check the size of the loads", m.check.name())));
        }
        Ok(Assessment { bolt_force, opening_load, breaking_load, interaction, margins, overtightened })
    }
}

/// The factor k at which the rising `sum` is 1, between 0 and `high`, where one of its two terms
/// alone is 1. Rounded down, so the margin is never above the true one.
fn proportional(sum: impl Fn(f64) -> f64, high: f64) -> f64 {
    let (mut low, mut high) = (0.0, high);
    for _ in 0..HALVINGS {
        let middle = 0.5 * (low + high);
        if sum(middle) <= 1.0 { low = middle } else { high = middle }
    }
    low
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(got: f64, want: f64) -> bool {
        (got - want).abs() < 1e-9 * want.abs().max(1.0)
    }

    /// The example of #1784, in kN: 20 nominal, ±25 %, tool ±5 %, 5 % settling.
    const TIGHTENING: Tightening = Tightening { nominal: 20.0, scatter: 0.25, tool: [0.95, 1.05], settling: 0.05, loss: 0.0, gain: 0.0 };
    const JOINT: Joint = Joint {
        load_introduction: 0.5,
        stiffness_ratio: 0.2,
        friction: Some(0.1),
        tension: 40.0,
        shear: Some(24.0),
        threads_in_shear: true,
        fitting: 1.15,
        ultimate: 1.4,
        separation: 1.2,
        slip: Some(1.0),
    };

    fn margin(a: &Assessment, check: Check) -> Margin {
        *a.margins.iter().find(|m| m.check == check).unwrap()
    }

    /// By hand from the equations: preloads 1.05 · 1.25 · 20 = 26.25 and 0.95 · 0.75 · 20 = 14.25,
    /// 13.5375 after settling; bolt force 26.25 + 0.1 · 8 = 27.05; opening at 26.25 / 0.9; breaking
    /// at 13.75 / 0.1 = 137.5, so it opens first: tension 40 / 12.88 − 1. Shear 24 / 9.66 − 1;
    /// interaction 0.4025^1.2 + 0.322²; separation 13.5375 / 11.04 − 1; slip
    /// 1.35375 / (1.15 · 6.8) − 1.
    #[test]
    fn the_example_by_hand() {
        let p = TIGHTENING.preload().unwrap();
        assert!(near(p.initial_max, 26.25) && near(p.initial_min, 14.25) && near(p.max, 26.25) && near(p.min, 13.5375), "{p:?}");
        let a = JOINT.assess(&p, 8.0, 6.0).unwrap();
        assert!(near(a.bolt_force, 27.05) && near(a.opening_load, 26.25 / 0.9) && near(a.breaking_load.unwrap(), 137.5), "{a:?}");
        let t = margin(&a, Check::Tension);
        assert!(near(t.value, 40.0 / 12.88 - 1.0) && t.equation == "Eq. 6", "{t:?}");
        assert!(near(margin(&a, Check::Shear).value, 24.0 / 9.66 - 1.0));
        let sum = 0.4025f64.powf(1.2) + 0.322 * 0.322;
        assert!(near(a.interaction.unwrap(), sum) && (sum - 0.439).abs() < 5e-4, "{a:?}");
        // The combined margin puts the sum on 1.
        let c = margin(&a, Check::Combined);
        let k = 1.0 + c.value;
        assert!(near((0.4025 * k).powf(1.2) + (0.322 * k).powi(2), 1.0) && c.equation == "Eq. 22", "{c:?}");
        assert!(near(margin(&a, Check::Separation).value, 13.5375 / 11.04 - 1.0));
        let s = margin(&a, Check::Slip);
        assert!(near(s.value, 1.35375 / (1.15 * 6.8) - 1.0) && s.value < 0.0);
        assert!(a.governing().unwrap().check == Check::Slip && !a.holds());
    }

    /// A stiff bolt that takes most of the load, tightened to near its strength, breaks before the
    /// joint opens: n φ = 0.8, P_tu = 30: breaking at 3.75 / 0.8 = 4.6875, opening at 131.25. Its
    /// margin counts the preload (Eq. 7), far below what Eq. 6 would give.
    #[test]
    fn a_bolt_that_breaks_before_the_joint_opens_counts_its_preload() {
        let p = TIGHTENING.preload().unwrap();
        let j = Joint { load_introduction: 1.0, stiffness_ratio: 0.8, tension: 30.0, ..JOINT };
        let a = j.assess(&p, 2.0, 0.0).unwrap();
        let t = margin(&a, Check::Tension);
        assert!(near(a.breaking_load.unwrap(), 4.6875) && near(a.opening_load, 131.25));
        assert!(near(t.value, 4.6875 / 3.22 - 1.0) && t.equation == "Eq. 7", "{t:?}");
        // On the border the two equations agree: at the opening load the bolt force is that load.
        let border = Joint { tension: a.opening_load, ..j }.assess(&p, 2.0, 0.0).unwrap();
        let below = Joint { tension: a.opening_load * (1.0 - 1e-12), ..j }.assess(&p, 2.0, 0.0).unwrap();
        assert!((margin(&border, Check::Tension).value - margin(&below, Check::Tension).value).abs() < 1e-9);
    }

    /// The shank in the shear plane takes Eq. 20's exponents; each load alone gives the plain
    /// margin's limit on the interaction.
    #[test]
    fn the_shear_plane_picks_the_exponents() {
        let p = TIGHTENING.preload().unwrap();
        let a = Joint { threads_in_shear: false, ..JOINT }.assess(&p, 8.0, 6.0).unwrap();
        assert!(near(a.interaction.unwrap(), 0.4025f64.powf(2.5) + 0.322f64.powf(1.5)) && margin(&a, Check::Combined).equation == "Eq. 20");
        for (t, s, check) in [(1e-9, 6.0, Check::Shear), (8.0, 1e-9, Check::Tension)] {
            let a = JOINT.assess(&p, t, s).unwrap();
            assert!((margin(&a, Check::Combined).value - margin(&a, check).value).abs() < 1e-6, "{a:?}");
        }
    }

    /// No load, compression, an open joint and a bolt broken by its preload each give a defined
    /// answer, never a positive margin by accident.
    #[test]
    fn the_edges_are_defined() {
        let p = TIGHTENING.preload().unwrap();
        let idle = JOINT.assess(&p, 0.0, 0.0).unwrap();
        assert!(idle.margins.is_empty() && idle.governing().is_none() && idle.holds() && near(idle.bolt_force, 26.25));
        let pressed = JOINT.assess(&p, -50.0, 0.0).unwrap();
        assert!(pressed.margins.is_empty() && near(pressed.bolt_force, 26.25));
        // Compression gives slip no credit.
        assert_eq!(JOINT.assess(&p, -50.0, 6.0).unwrap().margins, JOINT.assess(&p, 0.0, 6.0).unwrap().margins);
        let open = JOINT.assess(&p, 35.0, 0.0).unwrap();
        assert!(near(open.bolt_force, 35.0) && margin(&open, Check::Separation).value < 0.0);
        // The bolt force is continuous where the joint opens.
        let at = JOINT.assess(&p, open.opening_load * (1.0 - 1e-12), 0.0).unwrap();
        assert!((at.bolt_force - open.opening_load).abs() < 1e-9);
        for share in [0.0, 0.2] {
            let weak = Joint { tension: 26.0, stiffness_ratio: share, ..JOINT };
            let a = weak.assess(&p, 1.0, 0.0).unwrap();
            assert!(a.overtightened && !a.holds() && margin(&a, Check::Tension).value == -1.0, "{a:?}");
            assert!(!weak.assess(&p, 0.0, 0.0).unwrap().holds());
        }
    }

    #[test]
    fn hostile_numbers_are_refused() {
        let p = TIGHTENING.preload().unwrap();
        for bad in [f64::NAN, f64::INFINITY, -1.0] {
            assert!(Tightening { nominal: bad, ..TIGHTENING }.preload().is_err());
            assert!(Tightening { scatter: bad, ..TIGHTENING }.preload().is_err());
            assert!(Tightening { settling: bad, ..TIGHTENING }.preload().is_err());
            assert!(Tightening { loss: bad, ..TIGHTENING }.preload().is_err());
            assert!(Tightening { gain: bad, ..TIGHTENING }.preload().is_err());
            assert!(Tightening { tool: [bad, 1.0], ..TIGHTENING }.preload().is_err());
            assert!(Tightening { tool: [1.0, bad], ..TIGHTENING }.preload().is_err());
            assert!(Joint { load_introduction: bad, ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(Joint { stiffness_ratio: bad, ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(Joint { friction: Some(bad), ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(Joint { tension: bad, ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(Joint { shear: Some(bad), ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(Joint { fitting: bad, ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(Joint { slip: Some(bad), ..JOINT }.assess(&p, 1.0, 1.0).is_err());
            assert!(JOINT.assess(&p, 1.0, bad).is_err());
        }
        assert!(JOINT.assess(&p, f64::NAN, 0.0).is_err());
        assert!(JOINT.assess(&p, 1e-320, 0.0).is_err(), "a margin that overflows");
        assert!(Tightening { loss: 13.6, ..TIGHTENING }.preload().is_err(), "no preload left");
        assert!(Joint { stiffness_ratio: 1.0, ..JOINT }.assess(&p, 1.0, 0.0).is_err());
        let none = Joint { shear: None, ..JOINT };
        assert!(none.assess(&p, 1.0, 1.0).unwrap_err().to_string().contains("allowable shear") && none.assess(&p, 1.0, 0.0).is_ok());
    }
}
