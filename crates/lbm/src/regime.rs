//! Pre-run flow regime summary and stability/wall-resolution notices derived from [`Setup`].
//!
//! [`Regime::of`] inherits [`Setup::warnings`] directly without re-deriving or rewording setup
//! rules (Mach, collision stream/inlet/outlet limits, and thermal `τ_T > THERMAL_TAU_WARNING`).
//! Every additional threshold in this module comes either directly from [`crate::setup`] or
//! [`crate::wall`] (no duplicated limits) or from a published source / open repository issue cited
//! beside it:
//! - **Lattice Mach number** (`MACH_WARNING_THRESHOLD = 0.1` vs `MAX_MACH = 0.3`): T. Krüger,
//!   H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva, E. M. Viggen, *The Lattice Boltzmann Method:
//!   Principles and Practice*, Springer 2017, ch. 7 (weakly compressible error `O(Ma²) ≈ 1 %` at
//!   Ma 0.1).
//! - **Near-limit `τ⁺` margin** (`TAU_MARGIN_FACTOR = 2.0` above `active_min_tau − ½`):
//!   `docs/manual/fluid/collision.md` (gives `τ⁺ < 0.510` for laminar `MIN_TAU = 0.505`).
//! - **Expected first-cell `y⁺`** (only when at least one box face is a no-slip wall; obstacle-only
//!   and baffle-only walls report `estimate: "none"` because duct correlations do not apply to the
//!   outer box extent):
//!   - Skin friction in internal turbulent flow: R. B. Dean, *Reynolds number dependence of skin
//!     friction and other bulk flow variables in two-dimensional rectangular duct flow*, J. Fluids
//!     Eng. 100(2):215–223, 1978 (`C_f = 0.073 Re_m^{-1/4}`, `Re_m = U H / ν`, `u_τ = U √(C_f / 2)`).
//!   - Laminar plane-Poiseuille crossover (`Re_m` below `(12 / 0.073)^{4/3} ≈ 904`): exact
//!     `C_f = 12 / Re_m` (S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000).
//!   - Wall-distance convention: `y₁ = ½ Δx` for halfway bounce-back walls and `y₁ = Δx` for
//!     Han, Ooka & Kikumoto's on-node walls (*Fluid Dyn. Res.* 53:045506, 2021; `docs/manual/fluid/les.md`).
//!   - Wall-treatment `y⁺` bounds: `y⁺ ≤ 5` (`RESOLVED_WALL_Y_PLUS`) for Van Driest damping in the
//!     viscous sublayer (E. R. Van Driest, *J. Aeronaut. Sci.* 23(11):1007–1011, 1956; Pope 2000,
//!     ch. 7); `y⁺ ≥ 30` for wall models in the log layer, avoiding the buffer layer `5–30`
//!     (Pope 2000, §7.1.4; U. Piomelli, E. Balaras, *Annu. Rev. Fluid Mech.* 34:349–374, 2002;
//!     `docs/manual/fluid/les.md`).
//! - **Fragile combinations** ([`FRAGILE_COMBINATIONS`]): each entry cites its open issue and is
//!   kept in one table so resolving an issue removes its entry.

use fieldcraft_model::{BoxFace, Collision, FaceCondition, Profile, WallModel};

use crate::setup::{DEFAULT_MAGIC, MACH_WARNING, MACH_WARNING_THRESHOLD, MAX_MACH, Setup, ZoneKind};
use crate::wall::RESOLVED_WALL_Y_PLUS;

/// Minimum `y⁺` where the log-law layer begins for Musker's wall model (Pope 2000, §7.1.4;
/// Piomelli & Balaras 2002; `docs/manual/fluid/les.md`).
pub const WALL_MODEL_MIN_Y_PLUS: f64 = 30.0;

/// Near-limit viscosity factor above `active_min_tau − ½`: any run whose lattice viscosity
/// `ν_lat = c_s² (τ⁺ − ½)` lies below `TAU_MARGIN_FACTOR × (active_min_tau − ½)` (giving
/// `τ⁺ < 0.510` for laminar `MIN_TAU = 0.505`, matching `docs/manual/fluid/collision.md`) gets a
/// near-limit `τ⁺` notice unless a collision-specific limit already warns.
pub const TAU_MARGIN_FACTOR: f64 = 2.0;

/// Linear stream-stability τ⁺ floor across all accepted Mach numbers (`≤ MAX_MACH`) for
/// regularised/hybrid collisions (#1154).
const REGULARIZED_ALL_MACH_TAU: f64 = 0.52;
/// Linear stream-stability τ⁺ floor at default lattice speed `0.05` for regularised (`σ = 1`) (#1154).
const REGULARIZED_SPEED_0_05_TAU: f64 = 0.502;
/// Linear stream-stability τ⁺ floor at default lattice speed `0.05` for hybrid (`σ < 1`) (#1154).
const HRR_SPEED_0_05_TAU: f64 = 0.5005;

/// Bulk stability threshold for `TRT` (`Λ = 3/16`) above lattice speed `0.01` (#958).
const TRT_BULK_TAU: f64 = 0.5025;
const TRT_BULK_SPEED: f64 = 0.01;

/// Relaxation-time status against `½` and the active [`Setup::active_min_tau`] bound.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct TauRegime {
    pub value: f64,
    pub above_half: f64,
    pub min: f64,
    pub above_min: f64,
}

/// Lattice Mach number status against `MAX_MACH` and `MACH_WARNING_THRESHOLD`.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct MachRegime {
    pub value: f64,
    pub limit: f64,
    pub warning: f64,
    pub below_limit: f64,
}

/// Pre-run first-cell `y⁺` estimate from skin friction.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct WallRegime {
    pub model: &'static str,
    pub first_cell_spacings: f64,
    pub skin_friction: f64,
    pub y_plus: f64,
    pub estimate: &'static str,
}

/// Pre-run flow regime summary and stability/fragility notices.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct Regime {
    pub tau: TauRegime,
    pub mach: MachRegime,
    pub grid_reynolds: f64,
    pub wall: Option<WallRegime>,
    pub notices: Vec<String>,
    /// Notices not already pushed into [`Setup::warnings`] during [`Setup::new`], so the
    /// `solve.fluid` reply can merge them into `warnings` without duplicating setup warnings or
    /// altering stored [`crate::FluidResult`] bytes.
    #[serde(skip)]
    extra: Vec<String>,
}

/// A fragile setting combination recorded by an open issue.
#[derive(Debug, Clone, Copy)]
pub struct FragileCombination {
    pub issue: u32,
    pub summary: &'static str,
    pub check: fn(&Setup) -> Option<String>,
}

/// All known fragile setting combinations recorded by open issues, kept in one place.
pub const FRAGILE_COMBINATIONS: &[FragileCombination] = &[
    FragileCombination { issue: 1154, summary: "regularised/hybrid collision inside linear stream-instability region", check: check_issue_1154 },
    FragileCombination { issue: 1153, summary: "hybrid collision with fixed sigma, inlet_ramp and turbulence", check: check_issue_1153 },
    FragileCombination { issue: 1290, summary: "musker wall model carried skin-friction mismatch", check: check_issue_1290 },
    FragileCombination { issue: 1057, summary: "spalding_bounce wall model carried skin-friction mismatch", check: check_issue_1057 },
    FragileCombination { issue: 937, summary: "trt collision with musker wall model and porous zone", check: check_issue_937 },
    FragileCombination { issue: 958, summary: "trt bulk collision growth below tau 0.5025 at moderate Mach", check: check_issue_958 },
];

fn check_issue_1154(setup: &Setup) -> Option<String> {
    if !setup.collision.is_regularized() || !(setup.lattice_velocity > 0.0) {
        return None;
    }
    let tau = setup.smallest_tau();
    let speed_floor = if setup.collision == Collision::Hrr && setup.sigma < 1.0 { HRR_SPEED_0_05_TAU } else { REGULARIZED_SPEED_0_05_TAU };
    let unstable = tau < speed_floor || (setup.mach > MACH_WARNING && tau < REGULARIZED_ALL_MACH_TAU);
    unstable.then(|| {
        format!(
            "issue #1154: `{}` collision at τ = {tau:.5} and lattice speed {:.4} (Mach {:.3}) lies inside its linear stream-instability region (stable across Mach ≤ {MAX_MACH} from τ ≥ {REGULARIZED_ALL_MACH_TAU}, or at lattice speed 0.05 from {speed_floor}); refine the spacing, raise `time_step`, or lower `time_step` to reduce Mach",
            setup.collision.name(),
            setup.lattice_velocity,
            setup.mach
        )
    })
}

fn check_issue_1153(setup: &Setup) -> Option<String> {
    (setup.collision == Collision::Hrr && !setup.dynamic_sigma && setup.inlet_ramp_steps > 0 && setup.turbulent()).then(|| {
        format!(
            "issue #1153: hybrid collision with fixed σ = {} and `inlet_ramp` ({} steps) with turbulence has destabilised bluff-body runs; use `sigma: \"dynamic\"`, `collision: \"regularized\"`, or omit `inlet_ramp`",
            setup.sigma, setup.inlet_ramp_steps
        )
    })
}

fn check_issue_1290(setup: &Setup) -> Option<String> {
    (setup.wall_model == Some(WallModel::Musker)).then(|| {
        "issue #1290: wall model `musker` carries 10–74% less skin friction than its own law in channel tests; do not rely on carried drag without validation, or refine the grid for resolved no-slip walls without `wall_model`".into()
    })
}

fn check_issue_1057(setup: &Setup) -> Option<String> {
    (setup.wall_model == Some(WallModel::SpaldingBounce)).then(|| {
        "issue #1057: wall model `spalding_bounce` carries ~52–55% less skin friction than Dean's correlation in channel tests on regularised/hybrid collisions; do not rely on carried drag without validation, or use `spalart_allmaras` with `spalart_allmaras_bounce` or a wall-resolved grid".into()
    })
}

fn check_issue_937(setup: &Setup) -> Option<String> {
    (setup.collision == Collision::Trt
        && setup.wall_model == Some(WallModel::Musker)
        && setup.zones.iter().any(|z| matches!(z.kind, ZoneKind::Porous { .. })))
    .then(|| {
        "issue #937: `collision: \"trt\"` with `wall_model: \"musker\"` and a porous zone can blow up at low τ; switch to `collision: \"regularized\"` or `\"hrr\"`, or refine the spacing".into()
    })
}

fn check_issue_958(setup: &Setup) -> Option<String> {
    let tau = setup.smallest_tau();
    (setup.collision == Collision::Trt && setup.magic == DEFAULT_MAGIC && tau < TRT_BULK_TAU && setup.lattice_velocity > TRT_BULK_SPEED).then(|| {
        format!(
            "issue #958: `collision: \"trt\"` (Λ = 3/16) at τ = {tau:.5} (below {TRT_BULK_TAU}) and lattice speed {:.4} (above {TRT_BULK_SPEED}) has positive bulk growth; use `collision: \"regularized\"` or `\"hrr\"`, refine the spacing, or lower lattice speed",
            setup.lattice_velocity
        )
    })
}

fn wall_model_name(model: WallModel) -> &'static str {
    match model {
        WallModel::Musker => "musker",
        WallModel::SpaldingBounce => "spalding_bounce",
        WallModel::SpalartAllmarasBounce => "spalart_allmaras_bounce",
        WallModel::SpaldingBounceMatched => "spalding_bounce_matched",
        WallModel::SpaldingBounceHalfway => "spalding_bounce_halfway",
    }
}

fn has_no_slip_wall(setup: &Setup) -> bool {
    let box_wall = BoxFace::ALL.iter().any(|f| matches!(setup.domain.faces.get(*f), FaceCondition::Wall {} | FaceCondition::MovingWall { .. }));
    let obstacle_wall = !setup.wall_model.is_some_and(WallModel::is_on_node) && !setup.obstacles.is_empty();
    box_wall || obstacle_wall || setup.domain.has_baffles()
}

/// Minimum gap across pairs of box faces where at least one face is a no-slip wall (doubled
/// when the opposite face is a symmetry plane). Returns `None` when no box face is a wall (e.g.
/// obstacle-only or baffle-only walls), so Dean's duct correlation is not applied to the outer
/// box extent.
fn box_wall_gap(setup: &Setup) -> Option<f64> {
    let h = setup.grid.spacing;
    let on_node = setup.wall_model.is_some_and(WallModel::is_on_node);
    let extents: [f64; 3] = std::array::from_fn(|a| setup.domain.max[a] - setup.domain.min[a]);
    let mut wall_gap = f64::INFINITY;
    for a in 0..3 {
        let lo = setup.domain.faces.get(BoxFace::of(a, false));
        let hi = setup.domain.faces.get(BoxFace::of(a, true));
        let is_wall = |f: &FaceCondition| matches!(f, FaceCondition::Wall {} | FaceCondition::MovingWall { .. });
        let (w_lo, w_hi) = (is_wall(lo), is_wall(hi));
        if !w_lo && !w_hi {
            continue;
        }
        let trim = if on_node { (if w_lo { 0.5 * h } else { 0.0 }) + (if w_hi { 0.5 * h } else { 0.0 }) } else { 0.0 };
        let span = (extents[a] - trim).max(h);
        let full = if (!w_lo && lo.is_symmetry()) || (!w_hi && hi.is_symmetry()) { 2.0 * span } else { span };
        wall_gap = wall_gap.min(full);
    }
    wall_gap.is_finite().then_some(wall_gap)
}

/// Bulk velocity suitable for Dean's / Poiseuille's duct correlation. Converts parabolic inlet
/// peak speeds to cross-section averages (2/3 across each walled transverse axis), accepts
/// uniform inlets or body-force/initial-velocity duct flows, and returns `None` for
/// moving-wall-only (Couette) boxes where duct correlations do not apply.
fn duct_bulk_velocity(setup: &Setup) -> Option<f64> {
    let speed = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let mut inlet_bulk = 0.0f64;
    let mut has_inlet = false;
    let mut has_moving_wall = false;
    for face in BoxFace::ALL {
        match setup.domain.faces.get(face) {
            FaceCondition::Velocity { velocity, profile } => {
                has_inlet = true;
                let mut u = speed(*velocity);
                if matches!(profile, Profile::Parabolic) {
                    let axis = face.axis();
                    for other in 0..3 {
                        if other == axis {
                            continue;
                        }
                        let lo = setup.domain.faces.get(BoxFace::of(other, false));
                        let hi = setup.domain.faces.get(BoxFace::of(other, true));
                        let is_wall = |f: &FaceCondition| matches!(f, FaceCondition::Wall {} | FaceCondition::MovingWall { .. });
                        if is_wall(lo) || is_wall(hi) {
                            u *= 2.0 / 3.0;
                        }
                    }
                }
                inlet_bulk = inlet_bulk.max(u);
            }
            FaceCondition::MovingWall { .. } => has_moving_wall = true,
            _ => {}
        }
    }
    if has_inlet {
        return (inlet_bulk > 0.0 && inlet_bulk.is_finite()).then_some(inlet_bulk);
    }
    if has_moving_wall {
        return None;
    }
    let init = speed(setup.domain.initial_velocity);
    if init > 0.0 && init.is_finite() { Some(init) } else { (setup.velocity > 0.0 && setup.velocity.is_finite()).then_some(setup.velocity) }
}

fn estimate_wall(setup: &Setup) -> Option<WallRegime> {
    if setup.wall_model.is_none() && setup.van_driest.is_none() {
        return None;
    }
    if !has_no_slip_wall(setup) {
        return None;
    }
    let model = setup.wall_model.map_or("van_driest", wall_model_name);
    let first_cell_spacings = if setup.wall_model.is_some_and(WallModel::is_on_node) { 1.0 } else { 0.5 };
    let nu = setup.thinnest_viscosity();
    let Some(gap) = box_wall_gap(setup) else {
        return Some(WallRegime { model, first_cell_spacings, skin_friction: 0.0, y_plus: 0.0, estimate: "none" });
    };
    let Some(u_bulk) = duct_bulk_velocity(setup) else {
        return Some(WallRegime { model, first_cell_spacings, skin_friction: 0.0, y_plus: 0.0, estimate: "none" });
    };
    let re_m = if nu > 0.0 { u_bulk * gap / nu } else { 0.0 };
    if !(re_m > 0.0 && re_m.is_finite()) {
        return Some(WallRegime { model, first_cell_spacings, skin_friction: 0.0, y_plus: 0.0, estimate: "none" });
    }
    let cf_laminar = 12.0 / re_m;
    let cf_dean = 0.073 / re_m.sqrt().sqrt();
    let (skin_friction, estimate) = if cf_laminar >= cf_dean { (cf_laminar, "poiseuille") } else { (cf_dean, "dean_1978") };
    let u_tau = u_bulk * (0.5 * skin_friction).sqrt();
    let y1 = first_cell_spacings * setup.grid.spacing;
    let y_plus = y1 * u_tau / nu;
    Some(WallRegime { model, first_cell_spacings, skin_friction, y_plus, estimate })
}

impl Regime {
    /// Compute the flow regime summary and all pre-run notices from a validated [`Setup`].
    pub fn of(setup: &Setup) -> Regime {
        let tau_val = setup.smallest_tau();
        let min_tau = setup.active_min_tau();
        let tau = TauRegime { value: tau_val, above_half: tau_val - 0.5, min: min_tau, above_min: tau_val - min_tau };
        let mach = MachRegime { value: setup.mach, limit: MAX_MACH, warning: MACH_WARNING_THRESHOLD, below_limit: MAX_MACH - setup.mach };
        let nu = setup.thinnest_viscosity();
        let grid_reynolds = if nu > 0.0 { setup.velocity * setup.grid.spacing / nu } else { f64::INFINITY };
        let wall = estimate_wall(setup);

        // Inherit `Setup::warnings` verbatim as the single source of truth, then append only new
        // regime notices (τ margin, expected wall y⁺, and fragile combinations).
        let mut notices = setup.warnings.clone();
        let mut extra = Vec::new();

        let tau_margin_ceiling = min_tau + (TAU_MARGIN_FACTOR - 1.0) * (min_tau - 0.5);
        if !setup.has_tau_limit_warning() && tau_val < tau_margin_ceiling {
            extra.push(format!(
                "τ = {tau_val:.5} is within {TAU_MARGIN_FACTOR}× the active lattice-viscosity floor (min {min_tau:.5}, notice below {tau_margin_ceiling:.5}): `{}` is close to its viscous limit; refine the spacing or raise `time_step`",
                setup.collision.name()
            ));
        }

        // Wall-resolution notices from skin-friction y⁺ estimate (not in `Setup::warnings`).
        if let Some(w) = &wall
            && w.y_plus > 0.0
        {
            if setup.wall_model.is_none() && setup.van_driest.is_some() && w.y_plus > RESOLVED_WALL_Y_PLUS {
                extra.push(format!(
                    "expected first-cell y⁺ ≈ {:.1} exceeds {RESOLVED_WALL_Y_PLUS} (viscous sublayer for `van_driest`): refine the spacing near walls, use a wall model, or omit `van_driest`",
                    w.y_plus
                ));
            } else if setup.wall_model == Some(WallModel::Musker) && w.y_plus < WALL_MODEL_MIN_Y_PLUS {
                // Musker (`docs/manual/fluid/les.md`) is out of range below y⁺ = 30; Spalding's law
                // and Spalart–Allmaras's law span the sublayer, buffer layer, and log law down to y = 0.
                extra.push(format!(
                    "expected first-cell y⁺ ≈ {:.1} is below {WALL_MODEL_MIN_Y_PLUS} (log-layer minimum for `{}`): coarsen the spacing near walls or remove `wall_model` for a wall-resolved run",
                    w.y_plus, w.model
                ));
            }
        }

        // Fragile combinations recorded by open issues.
        for entry in FRAGILE_COMBINATIONS {
            if let Some(msg) = (entry.check)(setup) {
                extra.push(msg);
            }
        }

        notices.extend(extra.iter().cloned());
        Regime { tau, mach, grid_reynolds, wall, notices, extra }
    }

    /// Notices not already included in [`Setup::warnings`], for appending to `solve.fluid`'s
    /// reply `warnings` without duplicating setup warnings or altering stored results.
    pub fn extra_notices(&self) -> &[String] {
        &self.extra
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Limits;
    use crate::setup::{MIN_TAU, THERMAL_TAU_WARNING};
    use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
    use fieldcraft_model::{
        BoxFaces, Collision, FaceCondition, Fluid, FluidDomain, FluidThermal, HrrSigma, Material, Model, Outflow, PorousZone, Procedure, Profile,
        Resistance, Step, Turbulence, WallModel,
    };

    fn channel_domain(height: f64, spacing: f64) -> FluidDomain {
        FluidDomain {
            material: "Fluid".into(),
            min: [0.0; 3],
            max: [4.0 * spacing, height, 4.0 * spacing],
            spacing,
            faces: BoxFaces {
                x_min: FaceCondition::Periodic {},
                x_max: FaceCondition::Periodic {},
                z_min: FaceCondition::Periodic {},
                z_max: FaceCondition::Periodic {},
                ..BoxFaces::default()
            },
            obstacles: vec![],
            surfaces: vec![],
            initial_velocity: [0.0; 3],
            acceleration: [0.0; 3],
            tolerance: None,
            thermal: None,
            porous: vec![],
            fans: vec![],
            actuator_disks: vec![],
            baffles: vec![],
            free_surface: None,
            layers: vec![],
            refinement: vec![],
        }
    }

    fn fluid_model(nu: f64, domain: FluidDomain, procedure: Procedure) -> Model {
        let mut m = Model::default();
        m.add_material("Fluid", Material { density: Some(1.0), fluid: Some(Fluid::Newtonian { viscosity: nu }), ..Material::default() }).unwrap();
        m.add_fluid_domain("Flow", domain).unwrap();
        m.add_step(Step::new("Run", procedure), None).unwrap();
        m
    }

    fn proc(time_step: Option<f64>, steps: u64, collision: Collision, turbulence: Option<Turbulence>) -> Procedure {
        Procedure::Fluid {
            domain: "Flow".into(),
            end_time: None,
            steps: Some(steps),
            time_step,
            frames: 2,
            magic: None,
            sigma: None,
            collision: Some(collision),
            turbulence,
            steady: None,
            walls: Default::default(),
            inlet_ramp: None,
            trace_bulk_one: false,
        }
    }

    #[test]
    fn clean_setup_reports_exact_regime_numbers_with_no_notices() {
        let mut d = channel_domain(1.0, 0.25);
        d.faces.x_min = FaceCondition::Velocity { velocity: [0.01, 0.0, 0.0], profile: Profile::Uniform };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
        let m = fluid_model(0.1, d, proc(Some(0.01), 10, Collision::Regularized, None));
        let setup = Setup::new(&m, None, &[], &Limits::default()).unwrap();
        let r = setup.regime();
        assert!((r.tau.value - 0.548).abs() < 1e-12);
        assert!((r.tau.above_half - 0.048).abs() < 1e-12);
        assert_eq!(r.tau.min, MIN_TAU);
        assert!((r.tau.above_min - (0.548 - MIN_TAU)).abs() < 1e-12);
        assert_eq!(r.mach.limit, MAX_MACH);
        assert!((r.grid_reynolds - 0.01 * 0.25 / 0.1).abs() < 1e-12);
        assert!(r.wall.is_none());
        assert!(r.notices.is_empty(), "{:?}", r.notices);
        assert!(r.extra_notices().is_empty());
    }

    #[test]
    fn every_fragile_combination_has_a_triggering_setup() {
        // 1. Issue #1154: regularised collision inside stream-instability band (Mach > 0.1, tau < 0.52).
        let mut d1154 = channel_domain(1.0, 0.1);
        d1154.initial_velocity = [1.0, 0.0, 0.0]; // dt = 0.01 -> u_lat = 0.1, Ma = 0.173 > 0.1; nu = 5e-3 -> tau = 0.515 < 0.52.
        let s1154 = Setup::new(&fluid_model(5e-3, d1154, proc(Some(0.01), 10, Collision::Regularized, None)), None, &[], &Limits::default()).unwrap();
        let n1154 = s1154.regime().notices;
        assert!(n1154.iter().any(|n| n.contains("#1154")), "{n1154:?}");

        // 2. Issue #1153: HRR fixed sigma + inlet_ramp + turbulence.
        let mut d1153 = channel_domain(1.0, 0.1);
        d1153.faces.x_min = FaceCondition::Velocity { velocity: [0.1, 0.0, 0.0], profile: Profile::Uniform };
        d1153.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
        let mut p1153 = proc(Some(0.05), 20, Collision::Hrr, Some(Turbulence::Vreman { constant: 0.18, prandtl: 0.9, wall_model: None }));
        if let Procedure::Fluid { sigma, inlet_ramp, .. } = &mut p1153 {
            *sigma = Some(HrrSigma::Value(0.99));
            *inlet_ramp = Some(0.5);
        }
        let s1153 = Setup::new(&fluid_model(0.01, d1153, p1153), None, &[], &Limits::default()).unwrap();
        assert!(s1153.regime().notices.iter().any(|n| n.contains("#1153")));

        // 3. Issue #1290: Musker wall model.
        let mut d1290 = channel_domain(2.0, 1.0 / 6.0);
        d1290.initial_velocity = [15.7, 0.0, 0.0];
        let p1290 = proc(
            Some(0.1 / (6.0 * 15.7)),
            10,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) }),
        );
        let s1290 = Setup::new(&fluid_model(1.0 / 180.0, d1290, p1290), None, &[], &Limits::default()).unwrap();
        assert!(s1290.regime().notices.iter().any(|n| n.contains("#1290")));

        // 4. Issue #1057: SpaldingBounce wall model.
        let dx = 1.0 / 6.0;
        let mut d1057 = channel_domain(2.0 + dx, dx);
        d1057.initial_velocity = [15.7, 0.0, 0.0];
        let p1057 = proc(
            Some(0.1 * dx / 15.7),
            10,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: Some(26.0), wall_model: Some(WallModel::SpaldingBounce) }),
        );
        let s1057 = Setup::new(&fluid_model(1.0 / 180.0, d1057, p1057), None, &[], &Limits::default()).unwrap();
        assert!(s1057.regime().notices.iter().any(|n| n.contains("#1057")));

        // 5. Issue #937: TRT + Musker + porous zone.
        let mut d937 = channel_domain(2.0, 0.1);
        d937.initial_velocity = [1.0, 0.0, 0.0];
        d937.porous.push(PorousZone {
            name: "Trip".into(),
            min: [0.0, 0.3, 0.0],
            max: [0.3, 1.1, 0.3],
            axis: fieldcraft_model::Axis::X,
            resistance: Resistance::LossCoefficient { coefficient: 0.2 },
        });
        let p937 = proc(
            Some(0.005),
            10,
            Collision::Trt,
            Some(Turbulence::Smagorinsky { constant: 0.08, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) }),
        );
        let s937 = Setup::new(&fluid_model(0.01, d937, p937), None, &[], &Limits::default()).unwrap();
        assert!(s937.regime().notices.iter().any(|n| n.contains("#937")));

        // 6. Issue #958: TRT with Λ = 3/16 below tau 0.5025 at lattice speed > 0.01.
        let mut d958 = channel_domain(1.0, 0.1);
        d958.initial_velocity = [5.0, 0.0, 0.0]; // dt = 0.001 -> u_lat = 0.05 > 0.01; nu = 0.005 -> tau = 0.5015 < 0.5025.
        let p958 =
            proc(Some(0.001), 10, Collision::Trt, Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: None }));
        let s958 = Setup::new(&fluid_model(0.005, d958, p958), None, &[], &Limits::default()).unwrap();
        assert!(s958.regime().notices.iter().any(|n| n.contains("#958")));

        // Verify every single entry in FRAGILE_COMBINATIONS was covered.
        let covered: Vec<u32> = [&s1154, &s1153, &s1290, &s1057, &s937, &s958]
            .into_iter()
            .flat_map(|s| FRAGILE_COMBINATIONS.iter().filter(|e| (e.check)(s).is_some()).map(|e| e.issue))
            .collect();
        for entry in FRAGILE_COMBINATIONS {
            assert!(covered.contains(&entry.issue), "uncovered fragile combination #{}", entry.issue);
        }
    }

    #[test]
    fn wall_y_plus_estimate_follows_dean_and_poiseuille_on_box_walls() {
        // Turbulent Dean (1978) correlation on an on-node wall (first cell at 1.0 Δx, gap trimmed by Δx).
        let dx = 1.0 / 6.0;
        let mut d = channel_domain(2.0 + dx, dx);
        d.initial_velocity = [15.7, 0.0, 0.0];
        let dt = 0.1 * dx / 15.7;
        let p = proc(
            Some(dt),
            4,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: Some(26.0), wall_model: Some(WallModel::SpaldingBounce) }),
        );
        let setup = Setup::new(&fluid_model(1.0 / 180.0, d, p), None, &[], &Limits::default()).unwrap();
        let wall = setup.regime().wall.unwrap();
        assert_eq!(wall.estimate, "dean_1978");
        assert_eq!(wall.first_cell_spacings, 1.0);
        let re_dean: f64 = 15.7 * 2.0 * 180.0;
        let cf_dean: f64 = 0.073 * re_dean.powf(-0.25);
        let expected_y_plus = dx * (15.7 * (0.5 * cf_dean).sqrt()) * 180.0;
        assert!((wall.skin_friction - cf_dean).abs() < 1e-12);
        assert!((wall.y_plus - expected_y_plus).abs() < 1e-12);

        // Symmetry opposite a halfway wall doubles the effective gap; laminar Poiseuille (Re_m < 904).
        let mut d_lam = channel_domain(0.5, 0.05);
        d_lam.faces.y_max = FaceCondition::Symmetry {};
        d_lam.initial_velocity = [1.0, 0.0, 0.0];
        let p_lam = proc(
            Some(0.002),
            4,
            Collision::Regularized,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: Some(26.0), wall_model: None }),
        );
        let s_lam = Setup::new(&fluid_model(0.01, d_lam, p_lam), None, &[], &Limits::default()).unwrap();
        let w_lam = s_lam.regime().wall.unwrap();
        assert_eq!(w_lam.estimate, "poiseuille");
        assert_eq!(w_lam.first_cell_spacings, 0.5);
        let re_lam: f64 = 1.0 * 1.0 / 0.01;
        let cf_lam: f64 = 12.0 / re_lam;
        let expected_lam_y_plus = (0.5 * 0.05) * (1.0 * (0.5 * cf_lam).sqrt()) / 0.01;
        assert!((w_lam.skin_friction - cf_lam).abs() < 1e-12);
        assert!((w_lam.y_plus - expected_lam_y_plus).abs() < 1e-12);

        // No box-face walls and no obstacles/baffles: no wall regime at all.
        let mut d_open = channel_domain(1.0, 0.1);
        d_open.faces.y_min = FaceCondition::Symmetry {};
        d_open.faces.y_max = FaceCondition::Symmetry {};
        d_open.initial_velocity = [1.0, 0.0, 0.0];
        let p_open = proc(
            Some(0.005),
            4,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) }),
        );
        let s_open = Setup::new(&fluid_model(0.01, d_open, p_open), None, &[], &Limits::default()).unwrap();
        assert!(s_open.regime().wall.is_none());
    }

    #[test]
    fn obstacle_only_walls_report_none_wall_estimate_without_musker_notice() {
        // 0.02 m cylinder with `wall_model: "musker"` in a 1 x 0.5 m box (velocity inlet,
        // pressure outlet, symmetry sides): no box face is a wall, so Dean's duct correlation
        // must not run on the 0.5 m box extent or trigger a Musker coarsen/refine notice.
        let r = 0.01;
        let (cx, cy) = (0.25, 0.25);
        let (z0, z1) = (0.0, 0.04);
        let n_sides = 12usize;
        let mut positions = Vec::with_capacity(2 * n_sides + 2);
        for &z in &[z0, z1] {
            for i in 0..n_sides {
                let theta = 2.0 * std::f64::consts::PI * (i as f64) / (n_sides as f64);
                positions.push([cx + r * theta.cos(), cy + r * theta.sin(), z]);
            }
        }
        let bottom_center = positions.len() as u32;
        positions.push([cx, cy, z0]);
        let top_center = positions.len() as u32;
        positions.push([cx, cy, z1]);
        let mut triangles = Vec::new();
        let mut tags = Vec::new();
        for i in 0..n_sides {
            let next = (i + 1) % n_sides;
            let (b0, b1, t0, t1) = (i as u32, next as u32, (n_sides + i) as u32, (n_sides + next) as u32);
            triangles.push([b0, b1, t1]);
            triangles.push([b0, t1, t0]);
            triangles.push([bottom_center, b1, b0]);
            triangles.push([top_center, t0, t1]);
            tags.extend([0, 0, 0, 0]);
        }
        let cylinder = crate::Obstacle {
            body: "Cylinder".into(),
            surface: BoundarySurface::new(&positions, &triangles, &tags, &SurfaceOptions::default()).unwrap(),
            faces: vec!["shell".into()],
            exact: Vec::new(),
        };
        let mut d = channel_domain(0.5, 0.005);
        d.max = [1.0, 0.5, 0.04];
        d.faces = BoxFaces {
            x_min: FaceCondition::Velocity { velocity: [1.0, 0.0, 0.0], profile: Profile::Uniform },
            x_max: FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None },
            y_min: FaceCondition::Symmetry {},
            y_max: FaceCondition::Symmetry {},
            z_min: FaceCondition::Symmetry {},
            z_max: FaceCondition::Symmetry {},
        };
        d.obstacles = vec!["Cylinder".into()];
        let p = proc(
            Some(2e-4),
            4,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) }),
        );
        let setup = Setup::new(&fluid_model(1.5e-5, d, p), None, &[cylinder], &Limits::default()).unwrap();
        let regime = setup.regime();
        let wall = regime.wall.as_ref().expect("obstacle still counts as having a no-slip wall");
        assert_eq!(wall.model, "musker");
        assert_eq!(wall.first_cell_spacings, 0.5);
        assert_eq!(wall.estimate, "none");
        assert_eq!(wall.skin_friction, 0.0);
        assert_eq!(wall.y_plus, 0.0);
        assert!(regime.notices.iter().all(|n| !n.contains("log-layer minimum") && !n.contains("coarsen")), "{:?}", regime.notices);
    }

    #[test]
    fn notices_inherit_setup_warnings_without_duplicating() {
        // Thermal τ_T > THERMAL_TAU_WARNING + Mach > 0.1 + TRT stream limit: `regime.notices`
        // contains `setup.warnings` verbatim and `extra_notices()` omits them.
        let mut d = channel_domain(1.0, 0.1);
        d.material = "ThermalFluid".into();
        d.faces.x_min = FaceCondition::Velocity { velocity: [1.0, 0.0, 0.0], profile: Profile::Uniform };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
        d.thermal = Some(FluidThermal::default());
        let mut m = Model::default();
        m.add_material(
            "ThermalFluid",
            Material {
                density: Some(1.0),
                fluid: Some(Fluid::Newtonian { viscosity: 0.005 }),
                thermal: Some(fieldcraft_model::Thermal {
                    conductivity: Some(fieldcraft_model::Directional::Isotropic(0.5)),
                    specific_heat: Some(1.0),
                    ..Default::default()
                }),
                ..Material::default()
            },
        )
        .unwrap();
        m.add_fluid_domain("Flow", d).unwrap();
        m.add_step(Step::new("Run", proc(Some(0.01), 4, Collision::Trt, None)), None).unwrap();

        let setup = Setup::new(&m, None, &[], &Limits::default()).unwrap();
        assert!(setup.thermal.as_ref().unwrap().tau > THERMAL_TAU_WARNING);
        assert!(setup.warnings.iter().any(|w| w.contains("τ_T =")));
        assert!(setup.warnings.iter().any(|w| w.contains("lattice Mach number")));
        assert!(setup.warnings.iter().any(|w| w.contains("two-relaxation-time collision is linearly unstable")));

        let regime = setup.regime();
        for w in &setup.warnings {
            assert_eq!(regime.notices.iter().filter(|n| *n == w).count(), 1, "missing or duplicated setup warning: {w}");
            assert!(!regime.extra_notices().contains(w), "setup warning leaked into extra_notices: {w}");
        }
        assert!(regime.notices.iter().all(|n| !n.contains("above 2.0")), "no second thermal copy: {:?}", regime.notices);
    }

    #[test]
    fn tau_margin_warns_all_collisions_inside_margin_without_duplicating() {
        // Closed box with τ inside [active_min_tau, 0.510) vs τ = 0.520:
        // TRT (no velocity inlet, 0.5051) and Regularized / HRR above 0.508 (0.509) emit the margin notice once.
        for (collision, near_tau) in [(Collision::Trt, 0.5051), (Collision::Regularized, 0.509), (Collision::Hrr, 0.509)] {
            let near_nu = (near_tau - 0.5) / 3.0;
            let mut d_box = channel_domain(1.0, 0.1);
            d_box.initial_velocity = [0.01, 0.0, 0.0];
            // dx=0.1, dt=0.01 -> dt/dx^2 = 1.0 -> tau = 0.5 + 3 * near_nu; u_lat = 0.001.
            let s_near =
                Setup::new(&fluid_model(near_nu, d_box.clone(), proc(Some(0.01), 4, collision, None)), None, &[], &Limits::default()).unwrap();
            assert!((s_near.smallest_tau() - near_tau).abs() < 1e-12);
            let n_near = s_near.regime().notices;
            let margin_hits = n_near.iter().filter(|n| n.contains("lattice-viscosity floor")).count();
            assert_eq!(margin_hits, 1, "{collision:?} near: {n_near:?}");
            assert!(s_near.warnings.iter().all(|w| !w.contains("lattice-viscosity floor")), "Setup::warnings untouched");

            let far_tau = 0.52;
            let far_nu = (far_tau - 0.5) / 3.0;
            let s_far = Setup::new(&fluid_model(far_nu, d_box, proc(Some(0.01), 4, collision, None)), None, &[], &Limits::default()).unwrap();
            let n_far = s_far.regime().notices;
            assert!(n_far.iter().all(|n| !n.contains("lattice-viscosity floor")), "{collision:?} far: {n_far:?}");
        }

        // Regularized below REGULARIZED_TAU_LIMIT gets only its specific notice, not a second τ margin notice.
        let mut d_reg = channel_domain(1.0, 0.1);
        d_reg.initial_velocity = [0.01, 0.0, 0.0];
        let nu_reg = (0.507 - 0.5) / 3.0;
        let s_reg =
            Setup::new(&fluid_model(nu_reg, d_reg, proc(Some(0.01), 4, Collision::Regularized, None)), None, &[], &Limits::default()).unwrap();
        let n_reg = s_reg.regime().notices;
        assert_eq!(n_reg.iter().filter(|n| n.contains("0.508")).count(), 1, "{n_reg:?}");
        assert!(n_reg.iter().all(|n| !n.contains("lattice-viscosity floor")), "no duplicate τ notice: {n_reg:?}");
    }

    #[test]
    fn wall_model_low_y_plus_notice_applies_only_to_musker() {
        let mut d = channel_domain(1.0, 0.05);
        d.initial_velocity = [0.5, 0.0, 0.0]; // low y+ (~2-5), well below 30.
        let musker = proc(
            Some(0.005),
            4,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) }),
        );
        let s_musker = Setup::new(&fluid_model(0.01, d.clone(), musker), None, &[], &Limits::default()).unwrap();
        let r_musker = s_musker.regime();
        assert!(r_musker.wall.as_ref().unwrap().y_plus < WALL_MODEL_MIN_Y_PLUS);
        assert!(r_musker.notices.iter().any(|n| n.contains("log-layer minimum")), "{:?}", r_musker.notices);

        let spalding = proc(
            Some(0.005),
            4,
            Collision::Hrr,
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::SpaldingBounce) }),
        );
        let s_spalding = Setup::new(&fluid_model(0.01, d, spalding), None, &[], &Limits::default()).unwrap();
        let r_spalding = s_spalding.regime();
        assert!(r_spalding.wall.as_ref().unwrap().y_plus < WALL_MODEL_MIN_Y_PLUS);
        assert!(r_spalding.notices.iter().all(|n| !n.contains("coarsen")), "{:?}", r_spalding.notices);
    }

    #[test]
    fn non_finite_tau_overflowing_baffle_power_law_and_parabolic_or_couette_bulk_velocity() {
        // 1. Overflowing relaxation time (viscosity = 1e308) is refused by Setup::new.
        let mut d_inf = channel_domain(4.0, 1.0);
        d_inf.initial_velocity = [0.0, 0.0, 0.0];
        let err_inf = Setup::new(&fluid_model(1.0e308, d_inf, proc(Some(1.0), 4, Collision::Trt, None)), None, &[], &Limits::default()).unwrap_err();
        assert!(err_inf.to_string().contains("not finite"), "{err_inf}");

        // 2. Overflowing scaled thermal baffle conductance is refused by Setup::new.
        let mut d_baf = channel_domain(4.0, 1.0);
        d_baf.faces.x_min = FaceCondition::Wall {};
        d_baf.faces.x_max = FaceCondition::Wall {};
        d_baf.thermal = Some(fieldcraft_model::FluidThermal {
            initial_temperature: 20.0,
            gravity: [0.0; 3],
            expansion: None,
            faces: Default::default(),
            surfaces: Vec::new(),
            solids: Vec::new(),
            contacts: Vec::new(),
            temperature_zero: 273.15,
        });
        d_baf.baffles.push(fieldcraft_model::ThinWall { name: "Sheet".into(), axis: fieldcraft_model::Axis::X, position: 2.0, conductance: 1.0e308 });
        let mut m_baf = Model::default();
        m_baf
            .add_material(
                "Fluid",
                Material {
                    density: Some(1.0),
                    fluid: Some(Fluid::Newtonian { viscosity: 0.05 }),
                    thermal: Some(fieldcraft_model::Thermal {
                        conductivity: Some(fieldcraft_model::Directional::Isotropic(0.05)),
                        specific_heat: Some(1.0),
                        expansion: None,
                        reference_temperature: 20.0,
                    }),
                    ..Material::default()
                },
            )
            .unwrap();
        m_baf.add_fluid_domain("Flow", d_baf).unwrap();
        m_baf.add_step(Step::new("Run", proc(Some(2.0), 4, Collision::Trt, None)), None).unwrap();
        let err_baf = Setup::new(&m_baf, None, &[], &Limits::default()).unwrap_err();
        assert!(err_baf.to_string().contains("conductance does not fit this lattice"), "{err_baf}");

        // 3. Shear-thickening power-law fluid (n = 1.5) reports the clamped tau floor 0.505.
        let mut d_pl = channel_domain(1.0, 0.25);
        d_pl.faces.x_min = FaceCondition::Velocity { velocity: [0.01, 0.0, 0.0], profile: Profile::Uniform };
        d_pl.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: fieldcraft_model::Outflow::Uniform, sigma: None };
        let mut m_pl = fluid_model(0.1, d_pl, proc(Some(0.01), 4, Collision::Trt, None));
        let mut mat_pl = m_pl.material("Fluid").unwrap().clone();
        mat_pl.fluid = Some(fieldcraft_model::Fluid::PowerLaw { consistency: 0.5, index: 1.5, reference_shear_rate: Some(1.0) });
        m_pl.replace_material("Fluid", mat_pl).unwrap();
        let s_pl = Setup::new(&m_pl, None, &[], &Limits::default()).unwrap();
        assert!((s_pl.smallest_tau() - 0.505).abs() < 1e-12, "smallest_tau = {}", s_pl.smallest_tau());

        // 4. Moving-wall-only (Couette) box reports estimate "none"; parabolic inlet scales peak by 2/3.
        let mut d_couette = channel_domain(1.0, 0.1);
        d_couette.faces.y_max = FaceCondition::MovingWall { velocity: [0.5, 0.0, 0.0] };
        let turb = Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::SpaldingBounce) });
        let s_c = Setup::new(&fluid_model(0.001, d_couette, proc(Some(0.005), 4, Collision::Hrr, turb)), None, &[], &Limits::default()).unwrap();
        assert_eq!(s_c.regime().wall.unwrap().estimate, "none");

        let mut d_para = channel_domain(1.0, 0.1);
        d_para.faces.x_min = FaceCondition::Velocity { velocity: [1.5, 0.0, 0.0], profile: Profile::Parabolic };
        d_para.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: fieldcraft_model::Outflow::Uniform, sigma: None };
        let mut d_unif = d_para.clone();
        d_unif.faces.x_min = FaceCondition::Velocity { velocity: [1.0, 0.0, 0.0], profile: Profile::Uniform };
        let s_p = Setup::new(&fluid_model(0.001, d_para, proc(Some(0.002), 4, Collision::Hrr, turb)), None, &[], &Limits::default()).unwrap();
        let s_u = Setup::new(&fluid_model(0.001, d_unif, proc(Some(0.002), 4, Collision::Hrr, turb)), None, &[], &Limits::default()).unwrap();
        assert!((s_p.regime().wall.unwrap().y_plus - s_u.regime().wall.unwrap().y_plus).abs() < 1e-12);
    }
}
