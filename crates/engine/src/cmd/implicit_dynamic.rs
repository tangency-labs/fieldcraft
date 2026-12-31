//! `solve.implicit_dynamic`: linear transient dynamics of an implicit dynamic step by the HHT-α
//! method, Newmark's average acceleration at α = 0, or the generalised-α method
//! ([`fieldcraft_solver::implicit_dynamic`]).
//!
//! The result is kept as an explicit dynamic step's ([`ExplicitResult`]): field frames of the
//! nodes' displacement and velocity and, as the step's output asks, the elements' mean stress and
//! strain; histories of the energies, the momentum, the constraint force and the history nodes'
//! displacement and velocity. Whatever reads explicit results reads it, unchanged: `solve.history`,
//! `solve.probe`, `results.frame` and `results.animate`, `results.xy` against time, the contour
//! fields, and the results part of a saved file (kind 3: the results encoding does not change).
//! The damping's dissipation (Rayleigh and dashpots) is kept as the account's viscous energy;
//! the time increment is the step's constant one, and no element controls it.

use fieldcraft_explicit::{Energies, ExplicitResult, Frame, History};
use fieldcraft_solver::implicit_dynamic::MAX_OUTPUT_VALUES;
use fieldcraft_solver::{DynamicEnergy, DynamicResult, ImplicitDynamicOptions, MassKind, solve_implicit_dynamic};
use serde_json::{Value, json};

use super::opt;
use super::solve::{cap, limits, threads, with_threads};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, Result, Session, StepResult};

pub const IMPLICIT_DYNAMIC: CommandSpec = CommandSpec {
    id: "solve.implicit_dynamic",
    label: "Solve Implicit Dynamic Step",
    params: r#"{"step": "Shake", "mass": "consistent|lumped", "max_dofs": 6000000, "max_factor_entries": 400000000, "max_output_values": 50000000, "threads": 8} — the linear transient response of an implicit dynamic step (the only one when `step` is left out) by the HHT-α method of its `hht_alpha` (Newmark's average acceleration at 0, which keeps the energy of an undamped model), or by the generalised-α method of its `rho_infinity` (Chung & Hulbert 1993), in its constant increments, on one Cholesky factorization of (1 − α_m) M + (1 − α_f)(γh C + βh² K) (HHT-α: α_m = 0, α_f = −α, β = (1 − α)²/4, γ = ½ − α; generalised-α: α_m = (2ρ∞ − 1)/(ρ∞ + 1), α_f = ρ∞/(ρ∞ + 1), γ = ½ − α_m + α_f, β = (1 − α_m + α_f)²/4): the step's loads act in full from t = 0⁺, or times the factor of the amplitude they follow at the time the method balances them (tₙ₊₁ − α_f h), its Rayleigh damping and the model's dashpots damp it, its boundary conditions hold at zero or, with a displacement that follows an amplitude, move their nodes by it times the factor (base excitation; one that follows none, contact, temperature loads and plastic, damaged or hyperelastic materials are refused), and it starts from its initial displacements and velocities (undeformed and at rest by default), or, with `continues_from`, from the final displacements and velocities of that step (solved first, again), its acceleration from M a₀ = F(0) − C v₀ − K u₀. Keeps its field frames (displacement, velocity, and the elements' mean stress and strain as the step's output asks) and histories (energies, momentum, constraint force, history nodes) in the session as an explicit step's are: solve.history, solve.probe, results.frame and results.xy against time read them. Replies with the increments, `hht_alpha` and `rho_infinity` (null under HHT-α), the energy account (`viscous` is the damping's dissipation) and its balance relative to the largest energy (without prescribed motions, round-off at α = 0, and at ρ∞ = 1 while every amplitude is linear over each increment; otherwise the discrete account's error, with no guaranteed sign: it takes in the method's own dissipation and, for a load following an amplitude, the difference between the load the equation takes at tₙ₊₁ − α_f h and the trapezoidal work at the increment's ends), and the largest displacement over the frames. `mass` is the mass matrix (consistent by default); `max_dofs` and `max_output_values` (the values its frames and histories keep) may only be lowered; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_IMPLICIT_DYNAMIC),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run,
};

/// Solve the step and keep its result.
pub(super) fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let mass = opt::<MassKind>(p, "mass")?.unwrap_or_default();
    let options = ImplicitDynamicOptions { mass, max_output_values: cap(p, "max_output_values", MAX_OUTPUT_VALUES)? };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_implicit_dynamic(model, step.as_deref(), &options, &limits))?;
    let summary = summary(&r);
    s.store_result(StepResult::Explicit(as_explicit(r)));
    Ok(summary)
}

/// What `solve.implicit_dynamic` replies.
fn summary(r: &DynamicResult) -> Value {
    let e = r.energy;
    let scale = [r.initial_kinetic + r.initial_internal, e.kinetic, e.internal, e.damping, e.external.abs()].into_iter().fold(0.0, f64::max);
    let mut largest: Option<(u32, f64)> = None;
    for f in &r.frames {
        for (label, u) in r.nodes.iter().zip(&f.displacement) {
            let d = crate::results::magnitude(*u);
            if d.is_finite() && largest.is_none_or(|(_, m)| d > m) {
                largest = Some((*label, d));
            }
        }
    }
    json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "factor_entries": r.stats.factor_entries,
        "increments": r.increments,
        "increment": r.increment,
        "time": r.time,
        "hht_alpha": r.hht_alpha,
        "rho_infinity": r.rho_infinity,
        "total_mass": r.total_mass,
        "energy": {"kinetic": e.kinetic, "internal": e.internal, "viscous": e.damping, "external": e.external, "balance": e.balance},
        "energy_balance": if scale > 0.0 { e.balance.abs() / scale } else { 0.0 },
        "frames": r.frames.len(),
        "history_samples": r.history.time.len(),
        "max_displacement": largest.map_or(Value::Null, |(node, value)| json!({"node": node, "value": value})),
        "warnings": r.warnings,
    })
}

/// The energy account in an explicit result's terms: the damping's dissipation is its viscous
/// energy; nothing else of the explicit account (hourglass, contact, constraint work, plastic
/// work, erosion) arises in a linear implicit step.
fn energies(e: DynamicEnergy) -> Energies {
    Energies { kinetic: e.kinetic, internal: e.internal, viscous: e.damping, external: e.external, balance: e.balance, ..Energies::default() }
}

/// The result kept as an explicit dynamic step's.
fn as_explicit(r: DynamicResult) -> ExplicitResult {
    let samples = r.history.time.len();
    let frames = r
        .frames
        .into_iter()
        .map(|f| Frame {
            time: f.time,
            displacement: f.displacement,
            velocity: f.velocity,
            stress: f.stress,
            strain: f.strain,
            plastic_strain: Vec::new(),
            damage: Vec::new(),
            temperature: Vec::new(),
            failed: Vec::new(),
            ..Frame::default()
        })
        .collect();
    let h = r.history;
    ExplicitResult {
        step: r.step,
        nodes: r.nodes,
        elements: r.elements,
        frames,
        history: History {
            time: h.time,
            increment: vec![r.increment; samples],
            energies: h.energies.into_iter().map(energies).collect(),
            momentum: h.momentum,
            constraint_force: h.constraint_force,
            contact_force: vec![Vec::new(); samples],
            nodes: h.nodes,
            displacement: h.displacement,
            velocity: h.velocity,
            ..History::default()
        },
        controlling: Vec::new(),
        initial_increment: r.increment,
        increments: r.increments,
        time: r.time,
        completed: true,
        total_mass: r.total_mass,
        energy: energies(r.energy),
        initial_kinetic: r.initial_kinetic,
        eroded: Vec::new(),
        contacts: Vec::new(),
        mass_scaling: None,
        warnings: r.warnings,
    }
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    /// The tip node of `solve::tests::cantilever`.
    const TIP: u32 = 11;

    /// The cantilever of `solve::tests::cantilever` (ten hex8 with incompatible modes, E = 1000,
    /// ρ = 1, a unit tip force down) with step `Shake`: the tip force from t = 0⁺, undamped, four
    /// periods of the first mode in 160 increments, a frame every quarter period and the tip's
    /// history at every increment. Returns the period of `solve.frequency`.
    fn shaken(s: &mut Session) -> f64 {
        crate::cmd::solve::tests::cantilever(s);
        let modes = s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let period = 1.0 / modes["modes"][0]["frequency"].as_f64().unwrap();
        let procedure = json!({
            "type": "implicit_dynamic", "end_time": 4.0 * period, "increment": period / 40.0, "history_interval": period / 40.0,
            "output_interval": period / 4.0, "history_nodes": "tip"
        });
        s.execute("model.step.create", &json!({"name": "Shake", "procedure": procedure, "boundary_conditions": ["clamp"], "loads": ["push"]}))
            .unwrap();
        period
    }

    fn numbers(v: &Value) -> Vec<f64> {
        v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
    }

    /// The tip's time-mean deflection over a step's history (the trapezoidal rule) against its
    /// static deflection in step `Bend`, solved here when it is not yet.
    fn mean_over_static(s: &mut Session, step: &str) -> f64 {
        let h = s.execute("solve.history", &json!({"step": step})).unwrap();
        let time = numbers(&h["time"]);
        let z: Vec<f64> = h["nodes"][0]["displacement"].as_array().unwrap().iter().map(|d| d[2].as_f64().unwrap()).collect();
        let end = time[time.len() - 1];
        let mean = (1..z.len()).map(|i| 0.5 * (z[i] + z[i - 1]) * (time[i] - time[i - 1])).sum::<f64>() / end;
        if s.latest_result("Bend").is_none() {
            s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        }
        let bend = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [TIP]})).unwrap();
        mean / bend["nodes"][0]["displacement"][2].as_f64().unwrap()
    }

    /// Equal but for the last bits a unit conversion may leave.
    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * a.abs().max(b.abs())
    }

    /// `solve.run` solves the step with the others; its frames and histories read as an explicit
    /// step's do (`solve.history`, `solve.probe`, `results.xy` against time); the tip swings about
    /// its static deflection (the mean over four periods within 2 %); undamped at α = 0 its energy
    /// balance is round-off; and the result reopens from a saved file bit for bit.
    #[test]
    fn solve_run_keeps_frames_and_histories_that_reopen() {
        let mut s = Session::default();
        let period = shaken(&mut s);
        let r = s.execute("solve.run", &json!({})).unwrap();
        let steps: Vec<&str> = r["steps"].as_array().unwrap().iter().map(|x| x["step"].as_str().unwrap()).collect();
        assert_eq!(steps, ["Bend", "Modes", "Shake"]);
        let shake = &r["steps"][2];
        assert_eq!(shake["procedure"], "implicit_dynamic");
        let summary = &shake["summary"];
        assert_eq!(
            (summary["increments"].as_u64(), summary["frames"].as_u64(), summary["history_samples"].as_u64()),
            (Some(160), Some(17), Some(161)),
            "{summary}"
        );
        assert!(summary["energy_balance"].as_f64().unwrap() < 1e-10, "{summary}");
        assert!(summary["max_displacement"]["value"].as_f64().unwrap() > 0.0, "{summary}");

        // The histories against time, the tip's mean against the static deflection.
        let h = s.execute("solve.history", &json!({"step": "Shake"})).unwrap();
        let time = numbers(&h["time"]);
        assert_eq!(time.len(), 161);
        let z: Vec<f64> = h["nodes"][0]["displacement"].as_array().unwrap().iter().map(|d| d[2].as_f64().unwrap()).collect();
        let ratio = mean_over_static(&mut s, "Shake");
        assert!((ratio - 1.0).abs() < 0.02, "mean over static {ratio}");
        assert!((time[160] - 4.0 * period).abs() < 1e-9 * period);

        // results.xy: a frame field and a history node against time.
        let field = s.execute("results.xy", &json!({"step": "Shake", "y": {"field": "displacement_z", "node": TIP}})).unwrap();
        assert_eq!((field["points"].as_u64(), field["x"]["axis"].as_str()), (Some(17), Some("time")), "{field}");
        let node = s.execute("results.xy", &json!({"step": "Shake", "y": {"history_node": TIP, "quantity": "displacement_z"}})).unwrap();
        let series = numbers(&node["y"]["values"]);
        assert!(series.len() == z.len() && series.iter().zip(&z).all(|(a, b)| close(*a, *b)), "{series:?} vs {z:?}");
        let kinetic = s.execute("results.xy", &json!({"step": "Shake", "y": {"energy": "kinetic"}})).unwrap();
        assert_eq!(kinetic["points"].as_u64(), Some(161));
        // At rest at the start; the frames in step with the history.
        let first = s.execute("solve.probe", &json!({"step": "Shake", "nodes": [TIP], "frame": 0})).unwrap();
        assert_eq!(first["nodes"][0]["velocity"], json!([0.0, 0.0, 0.0]), "{first}");
        let frames = numbers(&field["y"]["values"]);
        for (k, f) in frames.iter().enumerate() {
            assert!(close(*f, z[10 * k]), "frame {k}: {f} vs {}", z[10 * k]);
        }

        // Saved and opened again: the same bits, current, without solving.
        let d = std::env::temp_dir().join(format!("fieldcraft-implicit-dynamic-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let path = d.join("shake.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session { default_units: s.default_units.clone(), ..Session::default() };
        let opened = t.execute("file.open", &json!({"path": path})).unwrap();
        assert!(opened["results"].as_array().unwrap().contains(&json!({"step": "Shake", "stale": false})), "{opened}");
        let bits = |s: &Session| format!("{:?}", s.latest_result("Shake").map(|(r, current)| (r.clone(), current)));
        assert_eq!(bits(&t), bits(&s));
        let frame = json!({"step": "Shake", "frame": 2});
        assert_eq!(t.execute("results.frame", &frame).unwrap(), s.execute("results.frame", &frame).unwrap());
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The step's settings are refused when they are defined, and the solve's parameters and
    /// caps when it runs; a refused solve keeps nothing.
    #[test]
    fn hostile_steps_and_parameters_are_refused() {
        let mut s = Session::default();
        shaken(&mut s);
        for bad in [
            json!({"type": "implicit_dynamic", "end_time": 1}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0}),
            json!({"type": "implicit_dynamic", "end_time": -1, "increment": 0.1}),
            json!({"type": "implicit_dynamic", "end_time": 1e300, "increment": 1e-300}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "hht_alpha": 0.2}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "hht_alpha": -0.5}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "rho_infinity": 1.5}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "rho_infinity": -0.1}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "rho_infinity": "high"}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "rho_infinity": 0.8, "hht_alpha": -0.1}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "damping": {"alpha": -1}}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "damping": {"structural": 0.02}}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "damping": {"zeta": 0.1}}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "output_interval": 1e-300}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "history_nodes": "nope"}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "initial_velocities": [{"set": "nope", "velocity": [1, 0, 0]}]}),
            json!({"type": "implicit_dynamic", "end_time": 1, "increment": 0.1, "dt_scale": 0.9}),
        ] {
            assert!(s.execute("model.step.create", &json!({"name": "Bad", "procedure": bad})).is_err(), "{bad}");
        }
        for p in [
            json!({"step": "Bend"}),
            json!({"step": "Nope"}),
            json!({"step": "Shake", "mass": "diagonal"}),
            json!({"step": "Shake", "max_output_values": 10}),
            json!({"step": "Shake", "max_output_values": 0}),
            json!({"step": "Shake", "max_output_values": 1e300}),
            json!({"step": "Shake", "max_dofs": 5}),
            json!({"step": "Shake", "max_iterations": 5}),
            json!({"step": "Shake", "threads": 0}),
        ] {
            let mut t = s.clone();
            assert!(t.execute("solve.implicit_dynamic", &p).is_err(), "{p}");
            assert_eq!(t.solved_steps().count(), s.solved_steps().count(), "{p}");
        }
        // A lumped mass solves too.
        let r = s.execute("solve.implicit_dynamic", &json!({"step": "Shake", "mass": "lumped", "threads": 2})).unwrap();
        assert_eq!(r["increments"], 160);
        assert_eq!((r["hht_alpha"].as_f64(), &r["rho_infinity"]), (Some(0.0), &Value::Null), "{r}");
    }

    /// A step with `rho_infinity` is solved by generalised-α, which the reply names; with ρ∞ < 1
    /// the method dissipates (the balance is no longer round-off) and the motion is the same
    /// swing about the static deflection: the mean over four periods within 2 % of it, as
    /// undamped. At 40 increments a period (ωh = π/20) generalised-α with ρ∞ = 0.5 hardly damps
    /// the first mode (Chung & Hulbert 1993: its damping ratio is third order in ωh); a single
    /// mode's step response by its recurrence has a four-period mean 0.3 % above the static
    /// deflection (0.2 % at ρ∞ = 1), and the damped higher modes only bring it closer.
    #[test]
    fn generalised_alpha_solves_and_says_so() {
        let mut s = Session::default();
        let period = shaken(&mut s);
        let procedure = json!({
            "type": "implicit_dynamic", "end_time": 4.0 * period, "increment": period / 40.0, "history_interval": period / 40.0,
            "output_interval": period / 4.0, "history_nodes": "tip", "rho_infinity": 0.5
        });
        s.execute("model.step.create", &json!({"name": "Ring", "procedure": procedure, "boundary_conditions": ["clamp"], "loads": ["push"]}))
            .unwrap();
        let r = s.execute("solve.implicit_dynamic", &json!({"step": "Ring"})).unwrap();
        assert_eq!((r["rho_infinity"].as_f64(), r["increments"].as_u64()), (Some(0.5), Some(160)), "{r}");
        assert!(r["energy"]["balance"].as_f64().unwrap() < 0.0, "{r}");
        let h = s.execute("solve.history", &json!({"step": "Ring"})).unwrap();
        let time = numbers(&h["time"]);
        assert!((time[160] - 4.0 * period).abs() < 1e-9 * period);
        let z: Vec<f64> = h["nodes"][0]["displacement"].as_array().unwrap().iter().map(|d| d[2].as_f64().unwrap()).collect();
        assert!(z.iter().all(|x| x.is_finite()) && z.iter().any(|x| *x != 0.0), "{z:?}");
        let ratio = mean_over_static(&mut s, "Ring");
        assert!((ratio - 1.0).abs() < 0.02, "mean over static {ratio}");
    }

    /// A step that continues from another carries on its motion: the cantilever shaken for two
    /// periods in `First` and two more in `Then`, which continues from it, is the second half of the
    /// four-period step `Shake` (Newmark's method, whose increment balances M a + C v + K u = F at
    /// tₙ₊₁, so the restart's acceleration is the one carried: to round-off). Solving `First` on
    /// its own afterwards leaves `Then` current, and `First` cannot be deleted while `Then`
    /// continues from it.
    #[test]
    fn a_continued_step_carries_on_the_motion() {
        let mut s = Session::default();
        let period = shaken(&mut s);
        let half = json!({
            "type": "implicit_dynamic", "end_time": 2.0 * period, "increment": period / 40.0, "history_interval": period / 40.0,
            "history_nodes": "tip"
        });
        s.execute("model.step.create", &json!({"name": "First", "procedure": half, "boundary_conditions": ["clamp"], "loads": ["push"]})).unwrap();
        let mut then = half.clone();
        then["continues_from"] = json!("First");
        s.execute("model.step.create", &json!({"name": "Then", "procedure": then, "boundary_conditions": ["clamp"], "loads": ["push"]})).unwrap();
        s.execute("solve.implicit_dynamic", &json!({"step": "Shake"})).unwrap();
        let r = s.execute("solve.implicit_dynamic", &json!({"step": "Then"})).unwrap();
        assert_eq!(r["increments"], 80, "{r}");
        let z = |s: &mut Session, step: &str| -> Vec<f64> {
            let h = s.execute("solve.history", &json!({"step": step})).unwrap();
            h["nodes"][0]["displacement"].as_array().unwrap().iter().map(|d| d[2].as_f64().unwrap()).collect()
        };
        let (whole, rest) = (z(&mut s, "Shake"), z(&mut s, "Then"));
        assert_eq!((whole.len(), rest.len()), (161, 81));
        let scale = whole.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(scale > 0.0);
        for (j, x) in rest.iter().enumerate() {
            assert!((x - whole[80 + j]).abs() < 1e-9 * scale, "sample {j}: {x} vs {}", whole[80 + j]);
        }
        // `Then` integrated `First` again itself; storing `First`'s own result leaves it current.
        s.execute("solve.implicit_dynamic", &json!({"step": "First"})).unwrap();
        assert_eq!(s.latest_result("Then").map(|(_, current)| current), Some(true));
        assert!(s.execute("model.step.delete", &json!({"name": "First"})).is_err());
    }

    /// The catalogue's step entry opens the step form at an implicit dynamic step, which runs with
    /// its end time and increment typed; its solve has an entry of its own.
    #[test]
    fn the_catalogue_opens_the_step_and_its_solve() {
        let c = crate::catalogue::find("model.step.implicit_dynamic").unwrap();
        assert_eq!((c.command(), c.milestone()), (Some("model.step.create"), None));
        let preset = c.preset();
        assert_eq!(preset["procedure"]["type"], "implicit_dynamic");
        let spec = crate::find_command("model.step.create").unwrap();
        let mut params = crate::schema::prefill(spec.form.unwrap_or_default(), &preset);
        params["name"] = json!("It");
        params["procedure"]["end_time"] = json!(1.0);
        params["procedure"]["increment"] = json!(0.01);
        let mut s = Session::default();
        s.execute("model.step.create", &params).unwrap_or_else(|e| panic!("{params} runs: {e}"));
        assert_eq!(s.model.step("It").map(|st| st.procedure.name()), Some("implicit_dynamic"));
        let solve = crate::catalogue::entry_of("solve.implicit_dynamic").unwrap();
        assert_eq!((solve.id, solve.milestone()), ("solve.run", None));
    }
}
