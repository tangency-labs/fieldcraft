//! Verification tests for linear staggered quasi-static transient coupled thermo-mechanical
//! analysis (`Procedure::CoupledTemperatureDisplacement` with `transient`).
//!
//! Covers:
//! - Adiabatic uniformly heated bar (free and axially clamped): exact `T(t)`, `u(t)`, `σ_xx(t)`
//!   and axial reaction `R_x(t)` at every frame to `< 1e-11`.
//! - Symmetric 1D convective thermal-shock quenching of a free slab (Carslaw & Jaeger, *Conduction
//!   of Heat in Solids*, 1959; Boley & Weiner, *Theory of Thermal Stresses*, 1960): exact Fourier
//!   series temperature and lateral thermal-shock stress, `σ = 0` at `t = 0`, sharp intermediate
//!   skin tensile and midplane compressive peaks, decay toward `0` at steady state, and `O(Δt)`
//!   (backward Euler) / `O(Δt²)` (Crank–Nicolson) temporal convergence.
//! - Simultaneous thermal + amplitude-scaled mechanical force and prescribed displacement: exact
//!   linear superposition.
//! - `output_interval` frame sampling matching the full-cadence run bit-for-bit at shared times.
//! - Thread-count invariance (1 vs 4 threads bit-for-bit identical).
//! - Upfront `limits.max_result_values` refusal with lowered limits (zero hardcoded floor).
//! - Explicit refusals by name for contact, cyclic symmetry, missing density / specific heat,
//!   inelastic / hyperelastic materials, and non-solid sections.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Error, Limits, solve_static};

const YOUNG: f64 = 200e9;
const POISSON: f64 = 0.3;
const ALPHA: f64 = 1.2e-5;
const RHO: f64 = 8000.0;
const CP: f64 = 500.0;
const COND: f64 = 40.0;
const T_REF: f64 = 300.0;

fn steel_thermal() -> Thermal {
    Thermal {
        conductivity: Some(Directional::Isotropic(COND)),
        specific_heat: Some(CP),
        expansion: Some(Directional::Isotropic(ALPHA)),
        reference_temperature: T_REF,
    }
}

fn set_steel(g: &mut Grid, t_ref: f64) {
    let mut th = steel_thermal();
    th.reference_temperature = t_ref;
    g.model
        .replace_material("Mat", Material { elastic: Some(iso(YOUNG, POISSON)), density: Some(RHO), thermal: Some(th), ..Material::default() })
        .unwrap();
}

/// First `n` positive roots of `λ tan(λ) = Bi`, each in `(k π, (k + 1/2) π)`.
fn biot_roots(bi: f64, n: usize) -> Vec<f64> {
    let mut roots = Vec::with_capacity(n);
    for k in 0..n {
        let mut lo = k as f64 * std::f64::consts::PI + 1e-13;
        let mut hi = (k as f64 + 0.5) * std::f64::consts::PI - 1e-13;
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if mid * libm::tan(mid) < bi {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        roots.push(0.5 * (lo + hi));
    }
    roots
}

/// Exact dimensionless temperature `θ(ξ, Fo)` for symmetric convective quenching of a slab
/// `|x| <= h`, `ξ = x / h ∈ [0, 1]` (Carslaw & Jaeger, *Conduction of Heat in Solids*, 1959).
fn slab_theta(xi: f64, fo: f64, roots: &[f64]) -> f64 {
    let mut sum = 0.0;
    for &lam in roots {
        let (sl, cl) = (libm::sin(lam), libm::cos(lam));
        let coeff = 2.0 * sl / (lam + sl * cl);
        let decay = libm::exp(-lam * lam * fo);
        if decay == 0.0 {
            break;
        }
        sum += coeff * libm::cos(lam * xi) * decay;
    }
    sum
}

/// Exact thickness-averaged dimensionless temperature `θ_mean(Fo)`.
fn slab_theta_mean(fo: f64, roots: &[f64]) -> f64 {
    let mut sum = 0.0;
    for &lam in roots {
        let (sl, cl) = (libm::sin(lam), libm::cos(lam));
        let coeff = 2.0 * sl / (lam + sl * cl);
        let decay = libm::exp(-lam * lam * fo);
        if decay == 0.0 {
            break;
        }
        sum += coeff * (sl / lam) * decay;
    }
    sum
}

/// Build the symmetric half-slab `x ∈ [0, h], y ∈ [0, w], z ∈ [0, w]` with symmetry planes at
/// `x = 0`, `y = 0`, `z = 0`, uniform lateral expansion enforced via kinematic couplings on
/// `y = w` (`Uy`) and `z = w` (`Uz`) tied to free reference points (zero net lateral force, zero
/// bending curvature), and convective quenching on `x = h`.
fn quenching_slab(nx: usize, tr: Transient, output_interval: Option<f64>, bi: f64, t0: f64, t_inf: f64) -> Grid {
    let h = 0.01;
    let w = 0.002;
    let mut g = grid([nx, 1, 1], ElementKind::Hex20, |p| [h * p[0], w * p[1], w * p[2]]);
    g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval });
    set_steel(&mut g, t0);
    g.symmetry("sym_x", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("sym_y", Symmetry::Y, |p| near(p[1], 0.0));
    g.symmetry("sym_z", Symmetry::Z, |p| near(p[2], 0.0));
    g.couple("rp_y", [0.0, w, 0.0], CouplingKind::Kinematic, &[2], |p| near(p[1], 1.0));
    g.bc(
        "hold_rp_y",
        BoundaryCondition::Displacement {
            target: Target::ReferencePoint("rp_y".into()),
            values: [Some(0.0), None, Some(0.0), Some(0.0), Some(0.0), Some(0.0)],
        },
    );
    g.couple("rp_z", [0.0, 0.0, w], CouplingKind::Kinematic, &[3], |p| near(p[2], 1.0));
    g.bc(
        "hold_rp_z",
        BoundaryCondition::Displacement {
            target: Target::ReferencePoint("rp_z".into()),
            values: [Some(0.0), Some(0.0), None, Some(0.0), Some(0.0), Some(0.0)],
        },
    );
    g.face_set("skin", |p| near(p[0], 1.0));
    let film = bi * COND / h;
    g.load("quench", Load::Convection { set: "skin".into(), film, sink: t_inf });
    g
}

#[test]
fn uniformly_heated_free_and_clamped_bar_matches_closed_form() {
    let length = 1.0;
    let width = 0.1;
    let area = width * width;
    // Constant volumetric heat source Q = ρ c * rate gives exact linear ramp T(t) = T_ref + rate * t.
    let rate = 5.0; // K/s
    let power = RHO * CP * rate;
    let tr = Transient { end_time: 10.0, increment: 1.0, theta: 1.0, initial_temperature: T_REF };

    let build = |clamped: bool| {
        let mut g = grid([4, 1, 1], ElementKind::Hex8, |p| [length * p[0], width * p[1], width * p[2]]);
        g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
        set_steel(&mut g, T_REF);
        g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
        if clamped {
            g.symmetry("x1", Symmetry::X, |p| near(p[0], 1.0));
        }
        g.load("heat", Load::HeatSource { set: "all".into(), power });
        g
    };

    // 1. Free bar: u_x(L, t) = α (T(t) - T_ref) L, σ(t) = 0 at every frame.
    let free = build(false);
    let r_free = solve_static(&free.model, None, &Limits::default()).unwrap();
    let hist = r_free.transient_coupled.as_ref().expect("transient coupled history");
    assert_eq!(hist.frames.len(), 11);
    let end_nodes = free.nodes_where(|p| near(p[0], 1.0));
    let stress_scale = YOUNG * ALPHA * rate * tr.end_time;
    for (k, frame) in hist.frames.iter().enumerate() {
        let expected_t = k as f64;
        assert!((frame.time - expected_t).abs() < 1e-12);
        let dt = rate * expected_t;
        let expected_temp = T_REF + dt;
        for &tv in &frame.temperature {
            assert!((tv - expected_temp).abs() < 1e-11 * expected_temp, "frame {k}: {tv} vs {expected_temp}");
        }
        let expected_ux = ALPHA * dt * length;
        for &label in &end_nodes {
            let idx = r_free.nodes.binary_search(&label).unwrap();
            let ux = frame.displacement[idx][0];
            assert!((ux - expected_ux).abs() < 1e-11 * (ALPHA * rate * tr.end_time * length), "frame {k}: {ux} vs {expected_ux}");
        }
        assert!(frame.has_stress());
        for s in &frame.stress {
            for &c in s {
                assert!(c.abs() < 1e-11 * stress_scale, "frame {k} free stress {c}");
            }
        }
    }

    // 2. Axially clamped bar: σ_xx(t) = -E α ΔT(t), R_x(t) = ± E A α ΔT(t) at every frame.
    let clamped = build(true);
    let r_clamped = solve_static(&clamped.model, None, &Limits::default()).unwrap();
    let hist_c = r_clamped.transient_coupled.as_ref().expect("transient coupled history");
    assert_eq!(hist_c.frames.len(), 11);
    let x0_nodes = clamped.nodes_where(|p| near(p[0], 0.0));
    let x1_nodes = clamped.nodes_where(|p| near(p[0], 1.0));
    for (k, frame) in hist_c.frames.iter().enumerate() {
        let dt = rate * frame.time;
        let expected_sxx = -YOUNG * ALPHA * dt;
        let expected_rx = YOUNG * area * ALPHA * dt;
        for s in &frame.stress {
            assert!((s[0] - expected_sxx).abs() < 1e-11 * stress_scale, "frame {k}: {} vs {expected_sxx}", s[0]);
            for &c in &s[1..] {
                assert!(c.abs() < 1e-11 * stress_scale, "frame {k} transverse stress {c}");
            }
        }
        let rx0: f64 = x0_nodes.iter().map(|l| frame.reaction_at(r_clamped.nodes.binary_search(l).unwrap())[0]).sum();
        let rx1: f64 = x1_nodes.iter().map(|l| frame.reaction_at(r_clamped.nodes.binary_search(l).unwrap())[0]).sum();
        assert!((rx0 - expected_rx).abs() < 1e-11 * (YOUNG * area * ALPHA * rate * tr.end_time), "frame {k}: {rx0} vs {expected_rx}");
        assert!((rx1 + expected_rx).abs() < 1e-11 * (YOUNG * area * ALPHA * rate * tr.end_time), "frame {k}: {rx1} vs {}", -expected_rx);
    }
    // Top-level fields equal final frame.
    let last = hist_c.frames.last().unwrap();
    assert_eq!(r_clamped.displacement, last.displacement);
    assert_eq!(r_clamped.stress, last.stress);
    assert_eq!(r_clamped.temperature.as_ref().unwrap(), &last.temperature);
}

#[test]
fn thermal_shock_quenching_slab_matches_boley_weiner_and_converges() {
    // Symmetric convective quenching of a free slab (Bi = 2.0, τ = h² / κ = 10 s).
    // Carslaw & Jaeger (1959) and Boley & Weiner (1960):
    // σ_yy(x, t) = σ_zz(x, t) = [E α / (1 - ν)] (T_mean(t) - T(x, t)).
    let bi = 2.0;
    let t0 = 373.15;
    let t_inf = 273.15;
    let dt_total = t0 - t_inf;
    let scale = YOUNG * ALPHA * dt_total / (1.0 - POISSON);
    let roots = biot_roots(bi, 200);

    // 1. Temporal convergence at Fo = 0.2 (t = 2.0 s) for θ = 1 (O(Δt)) and θ = 0.5 (O(Δt²)).
    // Measure convergence at the Gauss points (no Hinton-Campbell linear corner extrapolation bias)
    // and at nodal temperatures, where spatial error on 8 Hex20 elements is < 1e-5.
    let fo_check = 0.2;
    let t_check = 2.0;
    let h = 0.01;
    let exact_t_skin = t_inf + dt_total * slab_theta(1.0, fo_check, &roots);
    let exact_t_core = t_inf + dt_total * slab_theta(0.0, fo_check, &roots);

    let run_end_errors = |nx: usize, theta: f64, steps: usize| -> (f64, f64, f64, f64) {
        let tr = Transient { end_time: t_check, increment: t_check / steps as f64, theta, initial_temperature: t0 };
        let g = quenching_slab(nx, tr, Some(t_check), bi, t0, t_inf);
        let r = solve_static(&g.model, None, &Limits::default()).unwrap();
        let skin_node = g.nodes_where(|p| near(p[0], 1.0) && near(p[1], 0.0) && near(p[2], 0.0))[0];
        let core_node = g.nodes_where(|p| near(p[0], 0.0) && near(p[1], 0.0) && near(p[2], 0.0))[0];
        let si = r.nodes.binary_search(&skin_node).unwrap();
        let ci = r.nodes.binary_search(&core_node).unwrap();
        let temps = r.temperature.as_ref().unwrap();
        let err_t_skin = (temps[si] - exact_t_skin).abs() / dt_total;
        let err_t_core = (temps[ci] - exact_t_core).abs() / dt_total;

        let all_pts = r.elements.iter().flat_map(|e| e.points.iter());
        let gp_skin = all_pts.clone().max_by(|a, b| a.xyz[0].total_cmp(&b.xyz[0])).unwrap();
        let gp_core = all_pts.min_by(|a, b| a.xyz[0].total_cmp(&b.xyz[0])).unwrap();
        let ex_gp_skin = scale * (slab_theta_mean(fo_check, &roots) - slab_theta(gp_skin.xyz[0] / h, fo_check, &roots));
        let ex_gp_core = scale * (slab_theta_mean(fo_check, &roots) - slab_theta(gp_core.xyz[0] / h, fo_check, &roots));
        let err_s_skin = (gp_skin.stress[1] - ex_gp_skin).abs() / ex_gp_skin.abs();
        let err_s_core = (gp_core.stress[1] - ex_gp_core).abs() / ex_gp_core.abs();
        // In a 1D strip of Hex20 elements under uniform lateral strain ε_yy = ε_zz = ε_0,
        // displacement u_x(ξ) is quadratic (linear strain ε_xx(ξ)) while temperature T(ξ) is
        // quadratic: T(ξ) = a + b ξ + c ξ², c = (T_left - 2 T_mid + T_right) / 2.
        // Equilibrium zeroes the constant and linear moments of σ_xx on every element, leaving
        // the exact Legendre-P₂ residual σ_xx,res(ξ) = -[E α / (1 - 2ν)] c (ξ² - 1/3) = O(Δx²)
        // at the outer 3×3×3 Gauss point ξ = √(3/5) (ξ² - 1/3 = 4/15).
        // Asserted unconditionally on every run (θ = 0.5 and θ = 1.0, every mesh and time step).
        const HEX20_GP_XI_SQ: f64 = 3.0 / 5.0;
        const P2_OUTER_GP: f64 = HEX20_GP_XI_SQ - 1.0 / 3.0;
        let dx_norm = 1.0 / nx as f64;
        let left_node = g.nodes_where(|p| near(p[0], 1.0 - dx_norm) && near(p[1], 0.0) && near(p[2], 0.0))[0];
        let mid_node = g.nodes_where(|p| near(p[0], 1.0 - 0.5 * dx_norm) && near(p[1], 0.0) && near(p[2], 0.0))[0];
        let li = r.nodes.binary_search(&left_node).unwrap();
        let mi = r.nodes.binary_search(&mid_node).unwrap();
        let c_quad = 0.5 * (temps[li] - 2.0 * temps[mi] + temps[si]);
        let sxx_p2_residual = -(YOUNG * ALPHA / (1.0 - 2.0 * POISSON)) * c_quad * P2_OUTER_GP;
        assert!((gp_skin.stress[1] - gp_skin.stress[2]).abs() < 1e-9 * scale);
        assert!(
            (gp_skin.stress[0] - sxx_p2_residual).abs() < 1e-9 * scale,
            "nx={nx} theta={theta} steps={steps}: σ_xx={} vs P2 residual={sxx_p2_residual} (diff ratio {:.3e})",
            gp_skin.stress[0],
            (gp_skin.stress[0] - sxx_p2_residual).abs() / scale
        );
        (err_t_skin, err_t_core, err_s_skin, err_s_core)
    };

    // Backward Euler θ = 1 on nx = 32: first-order O(Δt) convergence (halving Δt halves error).
    let (be_ts20, be_tc20, be_s20, be_c20) = run_end_errors(32, 1.0, 20);
    let (be_ts40, be_tc40, be_s40, be_c40) = run_end_errors(32, 1.0, 40);
    let (be_ts80, be_tc80, be_s80, be_c80) = run_end_errors(32, 1.0, 80);
    assert!(be_ts20 / be_ts40 > 1.85 && be_ts40 / be_ts80 > 1.85, "BE T_skin ratios: {} {}", be_ts20 / be_ts40, be_ts40 / be_ts80);
    assert!(be_tc20 / be_tc40 > 1.85 && be_tc40 / be_tc80 > 1.85, "BE T_core ratios: {} {}", be_tc20 / be_tc40, be_tc40 / be_tc80);
    assert!(be_s20 / be_s40 > 1.85 && be_s40 / be_s80 > 1.85, "BE skin GP ratios: {} {}", be_s20 / be_s40, be_s40 / be_s80);
    assert!(be_c20 / be_c40 > 1.85 && be_c40 / be_c80 > 1.85, "BE core GP ratios: {} {}", be_c20 / be_c40, be_c40 / be_c80);

    // Crank–Nicolson θ = 0.5: second-order O(Δt²) convergence on smooth core, < 1.5e-4 at 160 steps on nx = 32.
    let (_, cn_tc10, _, cn_c10) = run_end_errors(32, 0.5, 10);
    let (_, cn_tc20, _, cn_c20) = run_end_errors(32, 0.5, 20);
    let (cn_ts160, cn_tc160, cn_s160, cn_c160) = run_end_errors(32, 0.5, 160);
    assert!(cn_tc10 / cn_tc20 > 3.5, "CN T_core ratio: {}", cn_tc10 / cn_tc20);
    assert!(cn_c10 / cn_c20 > 3.5, "CN core GP ratio: {}", cn_c10 / cn_c20);
    assert!(cn_ts160 < 2e-5 && cn_tc160 < 2e-5, "CN T errors at 160 steps: skin={cn_ts160:.3e}, core={cn_tc160:.3e}");
    assert!(cn_s160 < 1.5e-4 && cn_c160 < 1.5e-4, "CN GP stress errors at 160 steps: skin={cn_s160:.3e}, core={cn_c160:.3e}");

    // 2. Full quenching transient t ∈ [0, 20 s] (Fo ∈ [0, 2]): σ = 0 at t = 0, sharp intermediate
    // tensile skin peak & compressive core peak, decaying toward 0 at steady state.
    let tr = Transient { end_time: 20.0, increment: 0.05, theta: 0.5, initial_temperature: t0 };
    let g = quenching_slab(8, tr, Some(0.5), bi, t0, t_inf);
    let r = solve_static(&g.model, None, &Limits::default()).unwrap();
    let hist = r.transient_coupled.as_ref().unwrap();
    assert_eq!(hist.frames.len(), 41);
    let skin_idx = r.nodes.binary_search(&g.nodes_where(|p| near(p[0], 1.0) && near(p[1], 0.0) && near(p[2], 0.0))[0]).unwrap();
    let core_idx = r.nodes.binary_search(&g.nodes_where(|p| near(p[0], 0.0) && near(p[1], 0.0) && near(p[2], 0.0))[0]).unwrap();

    // Frame 0 (t = 0): zero stress everywhere.
    assert!(hist.frames[0].stress[skin_idx][1].abs() < 1e-9 * scale);
    assert!(hist.frames[0].stress[core_idx][1].abs() < 1e-9 * scale);

    // Intermediate peak strictly exceeds both t = 0 and final t = 20 s (~7.9x final at Fo = 2).
    let (peak_frame, peak_skin) = hist.frames.iter().enumerate().map(|(k, f)| (k, f.stress[skin_idx][1])).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    assert_eq!(peak_frame, 3, "governing tensile skin peak at Fo = 0.15 (frame 3)");
    let final_skin = hist.frames.last().unwrap().stress[skin_idx][1];
    assert!(peak_skin > 7.0 * final_skin && final_skin > 0.0, "peak={peak_skin}, final={final_skin}");

    // Exact series check at Fo = 0.15 (t = 1.5 s, frame 3), Fo = 0.20 (frame 4), and Fo = 2.0 (frame 40).
    // Nodal temperatures match to < 5e-5; nodal stresses include Hinton-Campbell linear corner
    // extrapolation of the quadratic thermal profile (< 1% on 8 Hex20 elements).
    for (k, fo) in [(3usize, 0.15), (4usize, 0.20), (40usize, 2.0)] {
        let f = &hist.frames[k];
        assert!((f.time - fo * 10.0).abs() < 1e-12);
        let ex_t_skin = t_inf + dt_total * slab_theta(1.0, fo, &roots);
        let ex_t_core = t_inf + dt_total * slab_theta(0.0, fo, &roots);
        assert!((f.temperature[skin_idx] - ex_t_skin).abs() / ex_t_skin < 5e-5, "frame {k} T_skin");
        assert!((f.temperature[core_idx] - ex_t_core).abs() / ex_t_core < 5e-5, "frame {k} T_core");
        let ex_skin = scale * (slab_theta_mean(fo, &roots) - slab_theta(1.0, fo, &roots));
        let ex_core = scale * (slab_theta_mean(fo, &roots) - slab_theta(0.0, fo, &roots));
        assert!((f.stress[skin_idx][1] - ex_skin).abs() / ex_skin.abs() < 1e-2, "frame {k}: {} vs {ex_skin}", f.stress[skin_idx][1]);
        assert!((f.stress[core_idx][1] - ex_core).abs() / ex_core.abs() < 1e-2, "frame {k}: {} vs {ex_core}", f.stress[core_idx][1]);
    }
}

#[test]
fn mechanical_and_thermal_time_amplitudes_superpose_exactly() {
    // Bar of length L = 1, cross-section A = 0.01:
    // Case A: transient volumetric heat source following ramp amplitude a_th(t) = t / 2.
    // Case B: mechanical end tension F following ramp amplitude a_f(t) = 1 - t / 4.
    // Case C: both together + prescribed displacement on another test -> exact linear superposition.
    let length = 1.0;
    let width = 0.1;
    let tr = Transient { end_time: 2.0, increment: 0.25, theta: 0.5, initial_temperature: T_REF };
    let build = |with_heat: bool, with_force: bool| {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [length * p[0], width * p[1], width * p[2]]);
        g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
        set_steel(&mut g, T_REF);
        g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
        g.node_set("x1", |p| near(p[0], 1.0));
        g.model
            .add_amplitude(
                "ramp_up",
                Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 2.0, value: 1.0 }].into() },
            )
            .unwrap();
        g.model
            .add_amplitude(
                "ramp_down",
                Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 1.0 }, AmplitudePoint { time: 2.0, value: 0.5 }].into() },
            )
            .unwrap();
        if with_heat {
            g.load("src", Load::HeatSource { set: "all".into(), power: RHO * CP * 10.0 });
            g.model.set_load_amplitude("src", Some("ramp_up")).unwrap();
        }
        if with_force {
            g.load("pull", Load::Force { target: Target::Set("x1".into()), vector: [1.0e6, 0.0, 0.0], distribution: Distribution::Total });
            g.model.set_load_amplitude("pull", Some("ramp_down")).unwrap();
        }
        g
    };

    let ra = solve_static(&build(true, false).model, None, &Limits::default()).unwrap();
    let rb = solve_static(&build(false, true).model, None, &Limits::default()).unwrap();
    let rab = solve_static(&build(true, true).model, None, &Limits::default()).unwrap();

    let ha = ra.transient_coupled.as_ref().unwrap();
    let hb = rb.transient_coupled.as_ref().unwrap();
    let hab = rab.transient_coupled.as_ref().unwrap();
    assert_eq!(ha.frames.len(), hab.frames.len());
    assert_eq!(hb.frames.len(), hab.frames.len());

    let u_scale = hab.frames.last().unwrap().displacement.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let s_scale = hab.frames.last().unwrap().stress.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(u_scale > 0.0 && s_scale > 0.0);

    for k in 0..hab.frames.len() {
        for i in 0..rab.nodes.len() {
            for c in 0..3 {
                let sum = ha.frames[k].displacement[i][c] + hb.frames[k].displacement[i][c];
                assert!((hab.frames[k].displacement[i][c] - sum).abs() < 1e-12 * u_scale, "frame {k} node {i} comp {c}");
            }
            for c in 0..6 {
                let sum = ha.frames[k].stress[i][c] + hb.frames[k].stress[i][c];
                assert!((hab.frames[k].stress[i][c] - sum).abs() < 1e-11 * s_scale, "frame {k} node {i} stress {c}");
            }
        }
    }

    // Prescribed displacement with amplitude: u_x(L, t) = u_bar * a(t), matching exact axial stress.
    let mut gp = grid([2, 1, 1], ElementKind::Hex8, |p| [length * p[0], width * p[1], width * p[2]]);
    gp.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
    set_steel(&mut gp, T_REF);
    gp.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
    gp.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    gp.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
    gp.node_set("x1", |p| near(p[0], 1.0));
    gp.model
        .add_amplitude(
            "ramp",
            Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 2.0, value: 1.0 }].into() },
        )
        .unwrap();
    let u_bar = 1e-3;
    gp.bc("stretch", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(u_bar), None, None, None, None, None] });
    gp.model.set_boundary_condition_amplitude("stretch", Some("ramp")).unwrap();
    gp.load("src", Load::HeatSource { set: "all".into(), power: RHO * CP * 5.0 });
    let rp = solve_static(&gp.model, None, &Limits::default()).unwrap();
    let hp = rp.transient_coupled.as_ref().unwrap();
    for frame in &hp.frames {
        let eps_mech = (u_bar * (frame.time / 2.0)) / length;
        let eps_th = ALPHA * (frame.temperature[0] - T_REF);
        let expected_sxx = YOUNG * (eps_mech - eps_th);
        for s in &frame.stress {
            assert!((s[0] - expected_sxx).abs() < 1e-10 * (YOUNG * u_bar), "t={}: {} vs {expected_sxx}", frame.time, s[0]);
        }
    }
}

#[test]
fn output_interval_and_thread_count_invariance() {
    let tr = Transient { end_time: 2.0, increment: 0.1, theta: 0.5, initial_temperature: 373.15 };
    let full_g = quenching_slab(4, tr, None, 2.0, 373.15, 273.15);
    let sub_g = quenching_slab(4, tr, Some(0.5), 2.0, 373.15, 273.15);

    let r_full = fieldcraft_parallel::with_threads(1, || solve_static(&full_g.model, None, &Limits::default())).unwrap();
    let r_sub_1 = fieldcraft_parallel::with_threads(1, || solve_static(&sub_g.model, None, &Limits::default())).unwrap();
    let r_sub_4 = fieldcraft_parallel::with_threads(4, || solve_static(&sub_g.model, None, &Limits::default())).unwrap();

    // Thread-count invariance: bit-for-bit identical between 1 and 4 threads.
    assert_eq!(r_sub_1, r_sub_4);
    assert_eq!(format!("{r_sub_1:?}"), format!("{r_sub_4:?}"));

    let hf = r_full.transient_coupled.as_ref().unwrap();
    let hs = r_sub_1.transient_coupled.as_ref().unwrap();
    assert_eq!(hf.frames.len(), 21);
    assert_eq!(hs.frames.len(), 5);
    for (k, fs) in hs.frames.iter().enumerate() {
        assert_eq!(*fs, hf.frames[k * 5], "subsampled frame {k} must match full run bit-for-bit");
    }
}

#[test]
fn lowered_max_result_values_is_refused_before_solving() {
    let tr = Transient { end_time: 2.0, increment: 0.2, theta: 1.0, initial_temperature: T_REF };
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
    set_steel(&mut g, T_REF);
    g.fixed("x0", |p| near(p[0], 0.0));
    g.load("src", Load::HeatSource { set: "all".into(), power: RHO * CP });

    // 12 nodes, 11 frames, stress requested -> 11 * 12 * (3 u + 1 T + 3 R + 6 σ) = 1716 values.
    let exact = 11 * 12 * 13;
    let ok = solve_static(&g.model, None, &Limits { max_result_values: exact, ..Limits::default() });
    assert!(ok.is_ok(), "exact budget must succeed: {:?}", ok.err());

    // Lowered by 1 -> refused cleanly with Error::Limit (zero hardcoded floor).
    let err = solve_static(&g.model, None, &Limits { max_result_values: exact - 1, ..Limits::default() }).unwrap_err();
    assert!(matches!(err, Error::Limit(_)), "expected Limit, got {err:?}");
    assert!(err.to_string().contains("max_result_values"), "{err}");

    // Lowered to a tiny value (10) -> still refused with zero floor.
    let tiny = solve_static(&g.model, None, &Limits { max_result_values: 10, ..Limits::default() }).unwrap_err();
    assert!(matches!(tiny, Error::Limit(_)), "expected Limit, got {tiny:?}");

    // Dropping Stress output lowers per-frame budget to 11 * 12 * (3 u + 1 T + 3 R) = 924 values.
    let mut step = g.model.step("Step").unwrap().clone();
    step.output.remove(&OutputVariable::Stress);
    g.model.replace_step(step).unwrap();
    let r_no_stress = solve_static(&g.model, None, &Limits { max_result_values: 11 * 12 * 7, ..Limits::default() }).unwrap();
    let hist = r_no_stress.transient_coupled.as_ref().unwrap();
    assert!(hist.frames.iter().all(|f| !f.has_stress()));
    assert!(!r_no_stress.stress.is_empty(), "final state still retains top-level stresses");
}

#[test]
fn transient_coupled_refuses_unsupported_features_by_name() {
    let tr = Transient { end_time: 1.0, increment: 0.5, theta: 1.0, initial_temperature: T_REF };
    let base = || {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
        g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
        set_steel(&mut g, T_REF);
        g.fixed("x0", |p| near(p[0], 0.0));
        g.load("src", Load::HeatSource { set: "all".into(), power: RHO * CP });
        g
    };

    // 1. Contact refused by name.
    let mut g = base();
    g.face_set("f0", |p| near(p[0], 0.0));
    g.face_set("f1", |p| near(p[0], 1.0));
    g.model
        .add_contact(
            "touch",
            Contact {
                surfaces: ContactSurfaces::Pair { main: "f0".into(), secondary: "f1".into() },
                friction: Friction::default(),
                penalty_scale: 1.0,
                initial_penetration: InitialPenetration::default(),
            },
        )
        .unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("contact (`touch`)"), "{e}");

    // 2. Cyclic symmetry refused by name.
    let mut g = base();
    g.node_set("low", |p| near(p[1], 0.0));
    g.node_set("high", |p| near(p[1], 1.0));
    g.model
        .add_cyclic_symmetry(
            "sector_cyc",
            CyclicSymmetry {
                axis_origin: [0.0, 0.0, 0.0],
                axis_direction: [0.0, 0.0, 1.0],
                sectors: 4,
                low: "low".into(),
                high: "high".into(),
                tolerance: None,
            },
        )
        .unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("cyclic symmetry `sector_cyc`"), "{e}");

    // 3. Missing density refused by material name.
    let mut g = base();
    let mut mat = g.model.material("Mat").unwrap().clone();
    mat.density = None;
    g.model.replace_material("Mat", mat).unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("material `Mat`") && e.contains("density"), "{e}");

    // 4. Missing specific_heat refused by material name.
    let mut g = base();
    let mut mat = g.model.material("Mat").unwrap().clone();
    mat.thermal.as_mut().unwrap().specific_heat = None;
    g.model.replace_material("Mat", mat).unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("material `Mat`") && e.contains("specific heat"), "{e}");

    // 5. Plastic material refused by material name.
    let mut g = base();
    let mut mat = g.model.material("Mat").unwrap().clone();
    mat.plastic = Some(Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 0.0, hardening: Hardening::Isotropic });
    g.model.replace_material("Mat", mat).unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("material `Mat`") && e.contains("plastic"), "{e}");

    // 6. Hyperelastic material refused by material name.
    let mut g = base();
    let mut mat = g.model.material("Mat").unwrap().clone();
    mat.hyperelastic = Some(Hyperelastic::NeoHookean {});
    g.model.replace_material("Mat", mat).unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("material `Mat`") && e.contains("hyperelastic"), "{e}");
}

#[test]
fn amplitude_scaled_prescribed_displacement_matches_coupled_reference_point() {
    let tr = Transient { end_time: 1.0, increment: 0.5, theta: 1.0, initial_temperature: T_REF };
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
    set_steel(&mut g, T_REF);
    g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
    g.couple("rp_x1", [1.0, 0.5, 0.5], CouplingKind::Kinematic, &[1], |p| near(p[0], 1.0));
    g.node_set("x1", |p| near(p[0], 1.0));
    g.model
        .add_amplitude(
            "half",
            Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.5 }, AmplitudePoint { time: 1.0, value: 0.5 }].into() },
        )
        .unwrap();
    // Raw values differ (0.002 vs 0.001), but amplitude-scaled face Ux = 0.002 * 0.5 == 0.001 matches the RP.
    g.bc("face_ux", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(0.002), None, None, None, None, None] });
    g.model.set_boundary_condition_amplitude("face_ux", Some("half")).unwrap();
    g.bc(
        "rp_ux",
        BoundaryCondition::Displacement {
            target: Target::ReferencePoint("rp_x1".into()),
            values: [Some(0.001), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)],
        },
    );
    let x1_nodes = g.nodes_where(|p| near(p[0], 1.0));
    let r = solve_static(&g.model, None, &Limits::default()).unwrap();
    let hist = r.transient_coupled.as_ref().unwrap();
    assert_eq!(hist.frames.len(), 3);
    for frame in &hist.frames {
        assert!((frame.reference_points[0].displacement[0] - 0.001).abs() < 1e-12);
        for (&label, u) in r.nodes.iter().zip(&frame.displacement) {
            if x1_nodes.contains(&label) {
                assert!((u[0] - 0.001).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn radiation_at_uniform_ambient_start_still_enforces_prescribed_temperature() {
    // Constant properties, no heat source, initial temperature equal to ambient (300 K),
    // and a prescribed temperature at x = 0 (400 K): the first Newton check must not return
    // early on the free-equation residual before solving and enforcing the prescribed temperature.
    let t_amb = 300.0;
    let t_hot = 400.0;
    let tr = Transient { end_time: 10.0, increment: 5.0, theta: 1.0, initial_temperature: t_amb };
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(YOUNG, POISSON), Some(RHO), full(), Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: None });
    set_steel(&mut g, t_amb);
    g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
    g.node_set("hot", |p| near(p[0], 0.0));
    g.bc("hold_hot", BoundaryCondition::Temperature { target: Target::Set("hot".into()), value: t_hot });
    g.face_set("rad_face", |c| near(c[0], 1.0));
    g.load("glow", Load::Radiation { set: "rad_face".into(), emissivity: 0.8, ambient: t_amb });

    let hot_nodes = g.nodes_where(|p| near(p[0], 0.0));
    let r = solve_static(&g.model, None, &Limits::default()).unwrap();
    let hist = r.transient_coupled.as_ref().unwrap();
    assert_eq!(hist.frames.len(), 3);
    for (fi, frame) in hist.frames.iter().enumerate().skip(1) {
        for (&label, &temp) in r.nodes.iter().zip(&frame.temperature) {
            if hot_nodes.contains(&label) {
                assert!((temp - t_hot).abs() < 1e-12, "frame {fi}: hot node {label} stayed at {temp} instead of {t_hot}");
            }
        }
    }
    assert!(hist.frames[2].temperature.iter().any(|&temp| temp > t_amb + 1.0), "heat must diffuse from hot boundary");
}
