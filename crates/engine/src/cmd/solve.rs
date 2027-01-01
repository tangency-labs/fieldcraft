//! `solve.*`: run the model's steps with the implicit, the explicit or the lattice Boltzmann
//! solver, keep the results in the session, and read them back.

use crate::schema::ProblemKind;
use fieldcraft_explicit::{ExplicitResult, solve_explicit};
use fieldcraft_lbm::{FluidResult, Obstacle};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_model::FluidDomain;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{BoxFace, DisplaySystem, Model, Procedure, SectionKind};
use fieldcraft_parallel as parallel;
use fieldcraft_solver::output::{PublishedResult, State};
use fieldcraft_solver::{
    FrequencyOptions, HarmonicOptions, Limits, Location, MassKind, StaticResult, StepResult as ImplicitResult, solve_buckle, solve_cavity,
    solve_frequency, solve_harmonic, solve_heat, solve_magnetostatic, solve_nonlinear_chain, solve_static,
};
use serde_json::{Value, json};

use super::{labels, opt, points, req};
use crate::provenance::Device;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const RUN: CommandSpec = CommandSpec {
    id: "solve.run",
    label: "Solve All Steps",
    params: r#"{} — solves every step in order with its procedure's solver (solve.static, solve.frequency, solve.harmonic, solve.explicit, solve.fluid with their default caps) and keeps the results; stops at the first step that fails, naming it"#,
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step, Requirement::ActiveStep],
    run: run_all,
};

pub const STATIC: CommandSpec = CommandSpec {
    id: "solve.static",
    label: "Solve Static Step",
    params: r#"{"step": "Load", "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — solves a linear static or coupled temperature–displacement step (the only one when `step` is left out) and keeps the result in the session; `max_dofs` may only be lowered; `max_factor_entries` defaults to 400000000 and may be deliberately raised up to 2000000000, or up to one entry per 16 bytes of the machine's physical memory where that is more (8 bytes per factor value, so the values take at most half the memory; indices and workspace are additional); `threads` (1 to 256, by default the session's: `FIELDCRAFT_THREADS` or the cores) changes only the time, never the result"#,
    form: Some(super::forms::SOLVE_STATIC),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_static,
};

pub const NONLINEAR: CommandSpec = CommandSpec {
    id: "solve.nonlinear",
    label: "Solve Nonlinear Static Step",
    params: r#"{"step": "Inflate", "max_dofs": 6000000, "max_factor_entries": 400000000, "max_newton_iterations": 100000, "threads": 8} — solves a nonlinear static step (the only one when `step` is left out) in load increments with Newton–Raphson iterations and keeps the result in the session: the final displacements, reactions, Cauchy stresses and logarithmic strains (small strains without nonlinear geometry), the equivalent plastic strain of plastic materials (the largest in the summary), every increment's load factor, iterations and residuals (force, displacement and energy, relative to their tolerances' scales), and a frame per converged increment (its displacements, reactions and contact states, its nodal stresses when the step's `output` requests stress, and with a plastic material its equivalent plastic strain at the nodes and the integration points when the output requests plastic_strain, for results.frame and solve.probe), and with contact pairs (interaction.contact.pair: mortar contact by augmented Lagrangian, Coulomb friction by a return map) each contact's force, normal force, largest pressure, closed and slipping nodes, deepest penetration and augmentations (solve.probe gives each secondary node's pressure, gap and status, and with friction its shear traction and slip); `max_dofs` and `max_newton_iterations` may only be lowered (the latter over the whole step); `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_NONLINEAR),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_nonlinear,
};

pub const HEAT: CommandSpec = CommandSpec {
    id: "solve.heat",
    label: "Solve Heat Transfer Step",
    params: r#"{"step": "Heat", "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — steady or transient heat conduction of a heat transfer step (the only one when `step` is left out): the requested temperatures and heat flux, with heat flows and reactions always kept; a transient step with temperature output also replies the `lowest_temperature` and `highest_temperature` over every increment ({node, value, time, increment, frame}; `frame` is null when that increment was not saved) and the `temperature_bounds` its initial, prescribed, sink and ambient temperatures set (`lower` null when a source or flux takes heat out, `upper` null when one puts heat in), with a warning when the temperatures passed them; `max_dofs` may only be lowered; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_STATIC),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_heat,
};

pub const FREQUENCY: CommandSpec = CommandSpec {
    id: "solve.frequency",
    label: "Solve Frequency Step",
    params: r#"{"step": "Modes", "mass": "consistent|lumped", "shift": 0.0, "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "threads": 8} — natural frequencies, mode shapes, 6-DOF participation factors (X..RZ; √mass for the translations, √mass·length for the rotations), translational and rotational effective modal masses, centre of mass, total inertia, and cumulative mass fractions (%) of a frequency step (its modes and range); `max_iterations` caps the Lanczos vectors; the result stays in the session; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_FREQUENCY),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_frequency,
};

pub const HARMONIC: CommandSpec = CommandSpec {
    id: "solve.harmonic",
    label: "Solve Harmonic Step",
    params: r#"{"step": "Shake", "mass": "consistent|lumped", "max_dofs": 6000000, "max_factor_entries": 400000000, "max_result_values": 50000000, "threads": 8} — the steady-state response of a harmonic step (the only one when `step` is left out) at every frequency of its sweep: each load of the step acts as F cos(ωt + φ) (φ its phase in the step's `phases`, else 0), and (K(1 + iη) + iω(αM + βK + C) − ω²M) U = Σ F e^{iφ} is solved directly at each frequency with the step's Rayleigh (α, β) and structural (η) damping and the model's dashpots (C), on one symbolic factorization of the complex-symmetric LDLᵀ; the boundary conditions hold at zero (a prescribed motion is refused: base excitation is not supported yet). Keeps a frame per frequency in the session (the real part X of U, the response at phase 0, as the displacements; the imaginary part, amplitude and phase as the harmonic contour fields; results.frame picks the frequency, results.xy plots a node's response against frequency) and replies with the frequencies and the largest displacement amplitude (`peak`: its node, frequency and amplitude). An undamped model (no α, β or η in the step and no dashpots) warns that its response near a natural frequency is unbounded; a frequency within round-off of one is refused, naming it. `max_result_values` may only be lowered (the real and imaginary parts at every node and frequency); `max_factor_entries` counts each complex factor entry twice (16 bytes); `max_dofs` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_HARMONIC),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_harmonic,
};

pub const MAGNETOSTATIC: CommandSpec = CommandSpec {
    id: "solve.magnetostatic",
    label: "Solve Magnetostatic Step",
    params: r#"{"step": "Motor", "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — linear 2D magnetostatics of a magnetostatic step (the only one when `step` is left out): requested nodal A_z and B, with Maxwell-stress force and torque per unit depth on named element sets always kept; `max_dofs` may only be lowered; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_STATIC),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_magnetostatic,
};

pub const CAVITY: CommandSpec = CommandSpec {
    id: "solve.cavity",
    label: "Solve Cavity Step",
    params: r#"{"step": "Modes", "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "threads": 8} — the resonant modes of an electromagnetic cavity step (its modes, range and element order) on Nédélec edge elements of its tetrahedra, with perfect conductors on the faces of its active perfect_conductor and conductor boundary conditions: each mode's frequency and electric field (normalised to a largest |E| of 1), and with conductors its `quality` factor from their surface resistance (kept in the session, not saved with the results yet); `max_iterations` caps the Lanczos vectors; the result stays in the session; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_CAVITY),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_cavity,
};

pub const DRIVEN: CommandSpec = CommandSpec {
    id: "solve.driven",
    label: "Solve Driven Step",
    params: r#"{"step": "Sweep", "far_field": {"min": [x, y, z], "max": [x, y, z], "panels": [4, 4, 4], "points": 4, "angles": [[theta, phi], …] (degrees)}, "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — a driven electromagnetic step driven by its sources (dipole and plane_wave loads) radiates through its absorbing boundaries and matched layer: with `far_field`, the reply gives per frequency `far_field` with the `power` out through the Huygens box (min to max, round the sources and scatterers and clear of the layer) and per direction `e_theta`, `e_phi` (r e^{jkr} E, [re, im], V), `directivity` and, for one plane wave, the bistatic `cross_section`; otherwise the S-matrix of a driven electromagnetic step's waveguide and lumped ports over its frequency sweep, on Nédélec edge elements of its tetrahedra: each port driven in turn in its mode (TE₁₀ of a rectangle, TEM of a ring between two conductors), or a lumped port through its resistance, with the others matched, perfect_conductor faces held and conductor faces by their surface impedance; the reply gives each port's mode (`width`, `height`, `cutoff`, `next_cutoff`; a lumped port's is `lumped`, with its `resistance`, its width across the gap, the gap as its height and no cutoffs or β: null) and per frequency `s` (S[q][p] as [re, im], the wave leaving port q when port p is driven, normalised to unit power, reference planes at the ports), each port's propagation constant `beta` ([re, im], 1/m) and `absorbed` (the share of each driven port's power the model absorbs, over the propagating ports; null when the driven port's mode is below cutoff); waveguide ports are rectangles, or rings between two conductors, in a coordinate plane with one medium behind them, for now, a square port and a frequency at a cutoff are refused, and the reply warns when a lumped port is not small against the wavelength, below cutoff and above the next mode's (for a ring an estimate from above, so no warning just under it does not prove one mode); the result stays in the session and is saved with the results, read by results.sparameters, results.port_modes and results.far_field; `max_factor_entries` defaults to 400000000 and may be deliberately raised up to 2000000000 (not further with memory: its port matrices and right-hand sides share the cap); `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_DRIVEN),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_driven,
};

pub const BUCKLE: CommandSpec = CommandSpec {
    id: "solve.buckle",
    label: "Solve Buckling Step",
    params: r#"{"step": "Buckle", "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "threads": 8} — linear buckling of a buckling step (the only one when `step` is left out): the step's loads as a linear preload, then the lowest load factors λ with (K + λ K_σ) φ = 0 and their mode shapes (largest translation 1), or those above the step's shift (whose LDLᵀ factor counts the load factors below it); negative load factors found are reported; the result stays in the session and its modes display like frequency modes; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_BUCKLE),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_buckle,
};

pub const EXPLICIT: CommandSpec = CommandSpec {
    id: "solve.explicit",
    label: "Solve Explicit Dynamic Step",
    params: r#"{"step": "Impact", "max_dofs": 6000000, "max_increments": 1000000000, "max_output_values": 50000000, "max_contact_faces": 10000000, "threads": 8} — transient response of an explicit dynamic step (the only one when `step` is left out) by central differences, with the model's contacts (interaction.contact.*) and the step's rigid walls; keeps its histories and field frames in the session and reports each contact's peak force, first and last contact, deepest penetration, friction dissipated and the nodes adjusted at the start; the caps may only be lowered (the step's own increment cap applies too); `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_EXPLICIT),
    kind: CommandKind::Model,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_explicit,
};

pub const SETTINGS: CommandSpec = CommandSpec {
    id: "solve.settings",
    label: "Run Settings",
    params: r#"{"step": "Flow", "backend": "gpu" | "cpu" | "none", "fallback"?: "cpu" | "none"} — the backend a fluid step prefers to be solved on, saved with the model (outside the definition: the step and its results are unchanged), and the one it falls back on where this machine has none (`cpu` by default for a GPU preference; `none` refuses instead); `backend: "none"` forgets the preference. solve.fluid (and solve.run) without a `backend` of its own then uses it: on a machine with no suitable GPU it falls back with a `notice`. A machine overrides every preference with FIELDCRAFT_SOLVE_BACKEND=cpu|gpu. With no step, lists every step's settings"#,
    form: Some(super::forms::SOLVE_SETTINGS),
    kind: CommandKind::Session,
    requires: &[],
    run: settings,
};

pub const HISTORY: CommandSpec = CommandSpec {
    id: "solve.history",
    label: "Result Histories",
    params: r#"{"step": "Impact", "every": 1, "sets": ["top"], "node": 21} — the time histories of a solved explicit step: time, increment, energies, momentum, constraint force, the normal force across each contact (in `contacts` order) and the history nodes' displacement and velocity; or the frame histories of a nonlinear static step (one frame per converged increment, from load factor 0): `frames` (indices for results.frame), `load_factor` and, per set of `sets` (default the sets of the step's boundary conditions), the mean displacement of its nodes and the sum of their reactions per frame (a force–travel curve), `reference_points` (each point's displacement and reaction per frame), with `node` that node's displacement too; `every` keeps one sample in so many (by default enough to return at most 10000)"#,
    form: Some(super::forms::SOLVE_HISTORY),
    kind: CommandKind::Model,
    requires: &[Requirement::Result],
    run: history,
};

pub const OUTLET_REFLECTION: CommandSpec = CommandSpec {
    id: "solve.outlet_reflection",
    label: "Outlet Reflection Check",
    params: r#"{"sigma": 0.25 (required), "omegas"?: [0.01, 0.02, 0.04]} — the plane-pulse check of the characteristic pressure outlet (`outflow: "characteristic"`) with relaxation σ, in lattice units, on its own duct (the model is not used): a 2048-cell duct with a velocity inlet at rest and a pressure outlet, TRT τ 0.51, a right-going Gaussian pulse (width 40 cells, amplitude 1e-4) started at cell 1000 and a probe at cell 1300, run 7400 steps with the uniform outlet and with the characteristic one (about 5 s). Returns `rate` (K = σ c_s / L per step), the uniform outlet's `uniform_peak_ratio` (reflected over incident peak: the control, a fully reflecting end), and for the characteristic outlet: `largest_departure` (the largest difference between its reflection and the one-pole response of rate K/2 to the uniform outlet's, Selle, Nicoud & Poinsot 2004, over the incident peak, up to `record_steps`), `tail_level` and `fitted_rate` (the decay rate of its reflection's tail over K/2); per `omegas` (radians per step, at most 16) the `windowed` spectral ratio of reflected to incident pulse over ±5w/c_s steps for the characteristic outlet, the one-pole prediction and the uniform outlet. The windowed ratio includes the truncated relaxation tail: it is not the outlet's |R| at that frequency"#,
    form: Some(super::forms::OUTLET_REFLECTION),
    kind: CommandKind::Session,
    requires: &[],
    run: outlet_reflection,
};

/// `solve.outlet_reflection`: the plane-pulse check of the characteristic outlet.
fn outlet_reflection(_: &mut Session, p: &Value) -> Result<Value> {
    // Required, without a default: a run takes seconds, so only an explicit call starts one.
    let sigma: f64 = req(p, "sigma")?;
    let omegas = match p.get("omegas") {
        None => vec![0.01, 0.02, 0.04],
        Some(v) => {
            let list = v.as_array().filter(|a| a.len() <= fieldcraft_lbm::reflection::MAX_FREQUENCIES).ok_or_else(|| {
                EngineError::invalid("omegas", format!("must be a list of at most {} frequencies", fieldcraft_lbm::reflection::MAX_FREQUENCIES))
            })?;
            list.iter()
                .map(|w| w.as_f64().ok_or_else(|| EngineError::invalid("omegas", "must be numbers (radians per step)")))
                .collect::<Result<Vec<f64>>>()?
        }
    };
    let r = fieldcraft_lbm::reflection::outlet_reflection(sigma, &omegas)?;
    let rows = |w: &[fieldcraft_lbm::reflection::Windowed]| w.iter().map(|w| json!({"omega": w.omega, "ratio": w.ratio})).collect::<Vec<_>>();
    Ok(json!({
        "sigma": r.sigma,
        "rate": r.rate,
        "record_steps": r.record_steps,
        "uniform_peak_ratio": r.uniform_peak_ratio,
        "incident_peak": r.incident_peak,
        "largest_departure": r.largest_departure,
        "tail_level": r.tail_level,
        "fitted_rate": r.fitted_rate,
        "windowed": rows(&r.windowed),
        "predicted_windowed": rows(&r.predicted_windowed),
        "uniform_windowed": rows(&r.uniform_windowed),
    }))
}

pub const FLUID: CommandSpec = CommandSpec {
    id: "solve.fluid",
    label: "Solve Fluid Step",
    params: r#"{"step": "Flow", "backend": "cpu", "max_cells": 16000000, "max_steps": 10000000, "max_cell_updates": 1e12, "max_frame_bytes": 2e9, "threads": 8, "estimate": false, "health": {"every": 500, "mach": {"warn": 0.15, "stop": 0.3}, "density": {"warn": 0.02, "stop": 0.1}, "mass": {"warn": 1e-6}, "growth": {"window": 8, "horizon": 4000}}} — runs a fluid step with the lattice Boltzmann solver (the only fluid step when `step` is left out): obstacles are triangulated from the open design or taken from imported surfaces; returns `execution` (`completed`, `diverged` or `stopped`), the time step, relaxation time, Mach number (`mach`: an estimate from the characteristic velocity), `max_mach` and `max_lattice_speed` (the true largest local Mach number and lattice speed over every fluid cell at the sampled steps, open layers included; a run above Mach 0.1 warns; `mach_basis` is `lattice` for these), mass, `validity` (density ratios and local Mach extrema including open layers, measured on the field reads the run makes anyway (frames, steady-monitor samples, the final field), at most one per `field_every_steps`, with the caps; force peak/jump ratios; the proposed 0.02 density-departure and 0.2 Mach envelope is a study diagnostic, never validation; excursions between samples are unknown), the largest speed of all frames (`max_speed`, at `max_speed_time`) and of the last frame (`final_max_speed`), over interior fluid cells (the open-boundary layers are excluded, convective outlets too, because a wake reaching a uniform pressure outlet distorts the last layer), the final force on every wall and, with heat, the thermal relaxation time, the fluid's temperature range and the heat into every wall, and per conducting solid (`solids`) its temperature range and mean, its power, the heat its faces give the fluid, its `peak` temperature (at `peak_time`: the steady value when the run reached steady state, else the highest over the frames), its `limit`, the `margin` (limit less peak; negative over it) and `ok`, and over them `components_ok` (null when no solid has a limit); `ports` reports each open box face's separate inflow and outflow: volume flow, reference-density mass flow, flow-weighted temperature and static gauge pressure, and advective sensible heat relative to its stated temperature reference (not a complete energy balance); the same ports follow the displayed frame in results.* replies and Results > Inlets and outlets; with fans, porous zones and actuator disks, each one's volume flow and its pressure rise (a fan's operating point: `pressure_rise` from its curve, and `measured_pressure_rise`; an actuator disk's `pressure_rise` is its imposed thrust over its effective area) or `pressure_drop`; the measured values are the static-pressure difference between the fluid cell layers just outside the zone, so they include the wall friction over its thickness plus one cell (final and mean over the last quarter of the run); an actuator disk with no fluid cell on one side to read (an obstacle or the box's end) has a null `measured_pressure_rise`: not measured; with a free surface, `free_surface`: the liquid's `initial_mass`, its `mass` at the end, what the inlets `injected` and the `mass_error` of that balance (round-off when all is well), the `fill` share of the fluid cells that is liquid and the counts of liquid, interface and gas cells; with a steady rule, `stop`: why and when the run stopped, its monitors' history (in the display units, `units`) and, with averaging, `averages`: per quantity its mean, its root mean square about the mean (`rms`, a difference: a temperature's in `rms_unit`, without the scale's offset) and its extremes over the samples averaged from `from` on; `backend` is `cpu` (the default: double precision, the same result on every machine) or `gpu` (the step on the GPU `FIELDCRAFT_GPU` picks, single precision, within the backend's stated tolerance of the CPU; an error when the build has none); left out, it is FIELDCRAFT_SOLVE_BACKEND's when that is set, else the step's saved preference (solve.settings), which on a machine with no suitable GPU falls back as it says, with a `notice` (the reply's `backend_choice` says what chose it), else the CPU; `max_steps` may only be lowered; `max_cells` (16000000 by default), `max_cell_updates` (1e12) and `max_frame_bytes` (2e9) may be raised up to what the machine's memory bound holds (half its physical memory), and a run with a raised `max_cells` or `max_frame_bytes` must fit in that bound; the reply's `memory` gives the run's estimate (`flow_bytes`, `frame_bytes` at about 16 bytes per cell per frame, 20 with heat, `total_bytes`) against `bound_bytes`, the `frames_that_fit` and each cap's `ceilings`, and on the GPU the population buffer against the device's limit per buffer; `"estimate": true` returns only that, without solving; a run over a cap is refused before it starts, saying what to change; `checkpoint` is an explicit native CPU restart path; `checkpoint_every` is required with a checkpoint path (including on resume) and saves every N steps and at a sound final stop; choose its interval for the run size and storage cost; `resume: true` restores it with matching model, triangulated geometry and solver settings; thread count and checkpoint cadence may change; checkpoints are kept after success/cancellation, use atomic replacement and report last_checkpoint/resumed_from; GPU/browser/other solvers and automatic discovery are not supported yet; a resumed run's `already_complete` says that the checkpoint was of a finished run; `max_seconds` (wall-clock seconds from the start of this call), `stop_at` (an RFC 3339 time with its zone, such as 2027-01-31T18:30:00Z) and `stop_file` (a path: the run stops when a file is there, looked for once a second) end a run early between chunks of steps, after at least one: the state is saved at that step when there is a `checkpoint`, and the reply is a normal one of the partial result with `execution` `stopped` and `stop` giving `reason` `budget`, which of the three it was (`by`), `steps`, `planned_steps` and `resumable` (a checkpoint holds it); `threads` as for solve.static; `health` samples the run every `every` steps (a hundredth of the run by default; at most 10000 samples) without changing its result, on the CPU: the largest local `mach` number and `density` departure |ρ/ρ₀ − 1| over the fluid cells and, in a box without inlets, outlets or a free surface, the relative drift of the total `mass`; each may have a `warn` limit (one warning, with how many samples were past it) and a `stop` limit; `growth` (`{}` for its defaults) stops the run when the largest Mach number has grown exponentially over the last `window` samples (4 to 1000, 8 by default) and would reach its stop limit, or the 0.866 the solver itself stops at, within `horizon` steps (the span of those samples by default; a longer one stops sooner but may take a physical instability setting in for a numerical one); a run stopped by health keeps its frames and adds one, replies `execution: "diverged"`, and saves no checkpoint of that state; the reply's `health` gives per quantity its `largest` value with its cell, `position` and step, and `stop` when it stopped the run; a run resumed from a checkpoint needs the same `health`; the reply's `provenance` says what made the result: `version`, `commit` (null when the build recorded none), `modified` (whether the sources had changes since it), `target`, `profile` and `rustc` of the build (as app.version), `backend` (`cpu` or `gpu`), `gpu` (null on the CPU; its `adapter`, and its `api`, `driver` and `driver_info`, null where the backend did not report them), `threads` (null on the GPU) and `checkpoint_identity` (with a checkpoint: the hex hash of the step's inputs, geometry and settings, the same for every run that may resume it)"#,
    form: Some(super::forms::SOLVE_FLUID),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidAnalysis, Requirement::Step],
    run: run_fluid,
};

pub const PROBE: CommandSpec = CommandSpec {
    id: "solve.probe",
    label: "Probe Results",
    params: r#"{"step": "Load", "nodes": [1, 2] (or "set": "fillet", a set's nodes), "mode": 1, "frame": 0} — the stored result at nodes (with `max_von_mises`, the largest among them, for static steps): displacement, rotation, reaction, reaction moment, stress, principal stresses (the values, largest first, without their directions) and von Mises (static, with `fatigue` per node when the step has a fatigue assessment (model.fatigue.set): life, log10_life, damage, safety_factor, material, stress_amplitude, mean_stress, equivalent_amplitude, static_failure, above_yield, extrapolated; with `elements` each element's results: solid, 2D and truss nodal stresses (and, in a nonlinear step, the equivalent plastic strain at the integration points of a plastic element), shell section forces (N, M, Q per length in the element's axes) and bottom, middle and top stresses, beam end forces (`ends`: N, V_y, V_z, T, M_y, M_z at each end in that end's `axes`, which differ along a curved beam3; a pipe under a pipe pressure also gives `pipe`: the wall's `radial` and `hoop` stresses at the bore and at the outside, and its `axial` stress N/A at the two ends)), with a plastic material each node's equivalent plastic strain (`plastic_strain`, averaged over the plastic elements at the node), a nonlinear static step's frame `frame` (one per converged increment, from 0; the last, the final state, by default; the reply's `frame` and `load_factor`): its displacements, reactions and contact states, and its nodal stress and plastic strain when the step's `output` requests them (null otherwise), with `elements` each element's equivalent plastic strain at its integration points in that frame (element stresses are kept for the final state only, so a frame before it refuses `elements` without plastic strain), the shape of mode `mode` with its rotations (frequency, from 1), a harmonic step's response at frame `frame` (one per frequency of its sweep, from 0, the last by default; the reply's `frequency`): the real (`displacement`) and imaginary (`displacement_imag`) parts and each component's `amplitude` and `phase` (radians; u = amplitude cos(ωt + phase)), or displacement and velocity in field frame `frame` (explicit, from 0; the last by default) at `nodes` (or at the nodes nearest to points: "at": [[x, y, z], ...], lowest label on a tie, each entry then giving its `xyz` and `distance`) and, with `elements` (explicit), each element's stress, von Mises stress, strain, equivalent plastic strain, damage, temperature and whether it has eroded; a coupled reference point's label gives its six displacements (translations, rotations) and reactions (forces, moments). Heat transfer steps: `frame` selects the published state (from 0, the last by default). The probe includes only the requested temperature and heat_flux fields. The end state always gives reaction. With `elements`, the end state gives `flux` at the integration points when heat_flux was requested. Magnetostatic steps give the requested potential and magnetic_field, with body forces and torques in every case. With `elements`, a magnetic_field request gives `b` at the integration points. Fluid steps: {"step": "Flow", "points": [[x, y, z]], "frame": 10 (default the last)} gives velocity, pressure and (with heat) temperature in the cells at the points; {"step": "Flow", "forces": ["x_min", "F2:top", "Body1/F2:top"]} gives those walls' force histories and {"step": "Flow", "heat": ["y_min"]} the heat into them over time (power, positive into the wall); {"step": "Flow", "line": {"from": [x, y, z], "to": [x, y, z], "count": 65 (default one point per cell spacing), "field": "velocity_x|velocity_y|velocity_z|speed|pressure|temperature|fill|wall_heat_flux", "face": "x_min" (wall_heat_flux: the box wall the line lies on)}, "frame": 10} gives the field at `count` points evenly along the line (`xyz`; trilinear between the cell centres, null outside the fluid; within half a cell of a box face the nearest cell centre's value, so a temperature line run onto a held wall reads the first cell, not the wall) and its `max` and `min` with their `xyz`, located between the samples by the parabola through the extreme sample and its neighbours; `wall_heat_flux` is the heat per area into a box wall (positive into the wall): at a held temperature from the second-order one-sided difference through the wall and the two cell layers beside it, at a flux face its flux, at an adiabatic face zero; `fill` is a free surface's fill level, 1 liquid to 0 gas; {"step": "Flow", "front": {"axis": "x", "end": "max", "at": [[x, y, z], …]}} gives a free surface's liquid front: the liquid's extent along the axis at every history time (the `max` (default) or `min` face of the cells at least half full) and its `volume`, and per point in `at` the time the extent first reached the point's coordinate along the axis, coming or going (`arrivals`; between two samples by linear interpolation; null when it never did); {"step": "Flow", "depth": {"axis": "z", "at": [[x, y, z], …]}, "frame": 10} gives, per point, the liquid in the column of cells through it along the axis in that frame (the fill levels summed times the spacing: a wave gauge's depth, a collapsing column's height at its wall). Grid steps (solve.static.grid): the result at the points it is sampled at on the body's surface, those nearest the points of `at` or those of `nodes` (labels its replies give), each with its `face`; `set` and `elements` are refused. Finite-volume steps: {"step": "Flow", "points": [[x, y, z]], "frame": 10 (default the last)} gives per point the cell with the nearest centre (the mean of its nodes) with its label, `xyz` and `distance`, and its velocity, speed, pressure and vorticity"#,
    form: Some(super::forms::SOLVE_PROBE),
    kind: CommandKind::Model,
    requires: &[Requirement::Result],
    run: probe,
};

/// Largest explicit factor cap accepted by solve commands on any machine, and more where the
/// session's memory bound holds it ([`factor_ceiling`]); the default remains 400M entries.
pub(super) const FACTOR_ENTRY_CEILING: usize = 2_000_000_000;

/// Most nodes one probe lists.
const MAX_PROBE: usize = 10_000;

/// Most force histories one fluid probe lists.
const MAX_PROBE_FORCES: usize = 100;

/// Most history samples one `solve.history` returns.
const MAX_HISTORY_SAMPLES: usize = 10_000;

/// A whole number given as an integer or as a number with no fraction (8e9); floats only up to
/// 2⁵³, beyond which they are not exact.
fn whole(v: &Value) -> Option<u64> {
    v.as_u64().or_else(|| v.as_f64().filter(|x| x.fract() == 0.0 && (0.0..=9.007_199_254_740_992e15).contains(x)).map(|x| x as u64))
}

/// An optional cap that may only lower the default.
pub(super) fn cap<T: Copy + TryInto<u64> + TryFrom<u64> + std::fmt::Display>(p: &Value, key: &str, default: T) -> Result<T> {
    let most: u64 = default.try_into().unwrap_or(u64::MAX);
    match p.get(key) {
        None => Ok(default),
        Some(v) => whole(v)
            .filter(|n| (1..=most).contains(n))
            .and_then(|n| T::try_from(n).ok())
            .ok_or_else(|| EngineError::param(key, ProblemKind::NotAWholeNumber { min: 1, max: i64::try_from(most).unwrap_or(i64::MAX) })),
    }
}

/// The `threads` parameter: 1 to [`parallel::MAX_THREADS`], by default the session's.
pub(super) fn threads(s: &Session, p: &Value) -> Result<usize> {
    match p.get("threads") {
        None => Ok(s.limits.threads.clamp(1, parallel::MAX_THREADS)),
        Some(v) => v
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .filter(|n| (1..=parallel::MAX_THREADS).contains(n))
            .ok_or_else(|| EngineError::Params(format!("`threads` must be a whole number from 1 to {}", parallel::MAX_THREADS))),
    }
}

pub(super) fn limits(s: &Session, p: &Value) -> Result<Limits> {
    limits_with(p, factor_entries(p, factor_ceiling(s.limits.memory))?)
}

/// The caps with the factor's already read.
fn limits_with(p: &Value, max_factor_entries: usize) -> Result<Limits> {
    Ok(Limits {
        max_dofs: cap(p, "max_dofs", Limits::MAX_DOFS)?,
        max_factor_entries,
        max_lanczos_vectors: cap(p, "max_iterations", Limits::MAX_LANCZOS_VECTORS)?,
        max_newton_iterations: cap(p, "max_newton_iterations", Limits::MAX_NEWTON_ITERATIONS)?,
        max_result_values: cap(p, "max_result_values", Limits::MAX_RESULT_VALUES)?,
    })
}

/// The largest `max_factor_entries` a session with the memory bound `memory`
/// ([`crate::Limits::memory`], in bytes) accepts: the 8-byte values it holds, and at least
/// [`FACTOR_ENTRY_CEILING`]. What other programs hold is not counted: an allocation that fails
/// is the solver's error.
fn factor_ceiling(memory: u64) -> usize {
    usize::try_from(memory / std::mem::size_of::<f64>() as u64).unwrap_or(usize::MAX).max(FACTOR_ENTRY_CEILING)
}

/// The `max_factor_entries` parameter: 1 to `ceiling`, by default [`Limits::MAX_FACTOR_ENTRIES`].
fn factor_entries(p: &Value, ceiling: usize) -> Result<usize> {
    match p.get("max_factor_entries") {
        None => Ok(Limits::MAX_FACTOR_ENTRIES),
        Some(v) if whole(v).is_some_and(|n| n > ceiling as u64) => Err(EngineError::invalid(
            "max_factor_entries",
            format!(
                "must be at most {ceiling} here: {FACTOR_ENTRY_CEILING}, or more for a step whose factor values (8 bytes each) then take at most half the machine's memory"
            ),
        )),
        Some(_) => cap(p, "max_factor_entries", ceiling),
    }
}

/// The node with the value that `better` prefers, as `{"node", "value"}`.
fn extreme(values: impl Iterator<Item = (u32, f64)>, better: fn(f64, f64) -> bool) -> Value {
    match values.fold(None, |best: Option<(u32, f64)>, (l, v)| if best.is_none_or(|(_, b)| better(v, b)) { Some((l, v)) } else { best }) {
        Some((node, value)) => json!({"node": node, "value": value}),
        None => Value::Null,
    }
}

/// [`parallel::with_threads`], the caller's progress reporter carried onto the pool's thread.
pub(super) fn with_threads<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> R {
    let progress = fieldcraft_model::progress::current();
    parallel::with_threads(threads, move || fieldcraft_model::progress::scoped(progress, f))
}

/// A solver's `warnings` and, after them, the temperature tables it read beyond their ranges
/// (`ranges`, in kelvin) worded in the display system; `context` leads each of those.
fn warnings_with(warnings: &[String], ranges: &[fieldcraft_model::TableRange], display: &DisplaySystem, context: &str) -> Vec<String> {
    use fieldcraft_model::units::{Quantity, format_number};
    let show = |kelvin: f64| Quantity::Temperature.format(kelvin, display).unwrap_or_else(|_| format!("{} K", format_number(kelvin)));
    warnings.iter().cloned().chain(ranges.iter().map(|r| format!("{context}{}", r.message(show)))).collect()
}

fn run_all(s: &mut Session, _: &Value) -> Result<Value> {
    use fieldcraft_model::Procedure;
    type Solve = fn(&mut Session, &Value) -> Result<Value>;
    // Reject an invalid request before replacing any earlier step's result.
    for step in s.model.steps() {
        step.validate_output().map_err(|e| EngineError::Params(format!("step `{}`: {e}", step.name)))?;
    }
    // Each solve with the command whose summary it gives (its units).
    let steps: Vec<(String, &'static str, Solve, &'static str)> = s
        .model
        .steps()
        .iter()
        .map(|st| {
            let (solve, id): (Solve, &str) = match st.procedure {
                Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {} => (run_static, "solve.static"),
                Procedure::HeatTransfer { .. } => (run_heat, "solve.heat"),
                Procedure::Frequency { .. } => (run_frequency, "solve.frequency"),
                Procedure::Harmonic(_) => (run_harmonic, "solve.harmonic"),
                Procedure::Buckle { .. } => (run_buckle, "solve.buckle"),
                Procedure::ExplicitDynamic(_) => (run_explicit, "solve.explicit"),
                Procedure::ImplicitDynamic(_) => (super::implicit_dynamic::run, "solve.implicit_dynamic"),
                Procedure::Fluid { .. } | Procedure::FluidFv(_) => (run_fluid, "solve.fluid"),
                Procedure::NonlinearStatic(_) => (run_nonlinear, "solve.nonlinear"),
                Procedure::Cavity { .. } => (run_cavity, "solve.cavity"),
                Procedure::Magnetostatic {} => (run_magnetostatic, "solve.magnetostatic"),
                Procedure::Driven { .. } => (run_driven, "solve.driven"),
            };
            (st.name.clone(), st.procedure.name(), solve, id)
        })
        .collect();
    if steps.is_empty() {
        return Err(EngineError::Params("the model has no steps to solve: add one (model.step.create)".into()));
    }
    let mut done = Vec::new();
    let count = steps.len();
    for (index, (name, procedure, solve, id)) in steps.into_iter().enumerate() {
        fieldcraft_model::progress::step(&name, index + 1, count);
        fieldcraft_model::progress::check()?;
        let params = json!({"step": name});
        let progress = fieldcraft_model::progress::current();
        let before = progress.as_ref().map_or(0, |p| p.observations());
        let outcome = solve(s, &params);
        let display = s.units().clone();
        let outcome = outcome.and_then(|mut summary| {
            crate::units::convert_reply(id, &mut summary, crate::units::si(), &display)?;
            Ok(summary)
        });
        let outcome = match progress {
            Some(p) => crate::solver_diagnostic::finish(s, id, &params, &p, before, Some("solve.run"), outcome),
            None => outcome,
        };
        let summary = outcome.map_err(|e| if e.is_cancelled() { e } else { EngineError::Params(format!("step `{name}`: {e}")) })?;
        done.push(json!({"step": name, "procedure": procedure, "summary": summary}));
    }
    Ok(json!({"steps": done}))
}

/// A sum's component below this fraction of its terms' magnitudes is round-off.
const CANCELLED: f64 = 1e-9; // unit-factors: relative to the terms' magnitudes

/// `sum` with its round-off set to 0: a component below [`CANCELLED`] of `all`, the magnitude of
/// everything that went into it.
pub(super) fn without_round_off(sum: [f64; 3], all: f64) -> [f64; 3] {
    sum.map(|c| if c.abs() <= CANCELLED * all { 0.0 } else { c })
}

/// A sum of nodal values with its round-off set to 0: a component below a billionth of the sum
/// of the terms' magnitudes is what cancelling left (a balanced load sums to ~1e-11, not 0).
fn settled(total: [f64; 3], terms: &[[f64; 3]]) -> [f64; 3] {
    let mut out = total;
    for (k, c) in out.iter_mut().enumerate() {
        let scale: f64 = terms.iter().filter_map(|t| t.get(k)).map(|x| x.abs()).filter(|x| x.is_finite()).sum();
        if c.abs() <= CANCELLED * scale {
            *c = 0.0;
        }
    }
    out
}

fn largest(values: impl Iterator<Item = (u32, f64)>) -> Value {
    extreme(values, |v, b| v > b)
}

fn smallest(values: impl Iterator<Item = (u32, f64)>) -> Value {
    extreme(values, |v, b| v < b)
}

fn run_static(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_static(model, step.as_deref(), &limits))?;

    let summary = json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "factor_entries": r.stats.factor_entries,
        "max_displacement": largest(r.nodes.iter().zip(&r.displacement).map(|(l, u)| (*l, crate::results::magnitude(*u)))),
        "max_von_mises": largest(r.nodes.iter().zip(&r.von_mises).map(|(l, v)| (*l, *v))),
        "applied_total": settled(r.applied_total, &r.reaction),
        "reaction_total": settled(r.reaction_total, &r.reaction),
        "reference_points": r.reference_points.iter().map(|p| json!({
            "name": p.name,
            "label": p.label,
            "displacement": p.displacement,
            "reaction": p.reaction,
        })).collect::<Vec<_>>(),
        "max_temperature": r.temperature.as_ref().map(|t| largest(r.nodes.iter().copied().zip(t.iter().copied()))),
        "warnings": warnings_with(&r.warnings, &r.table_ranges, s.units(), "the step's heat conduction: "),
    });
    s.store_result(StepResult::Implicit(ImplicitResult::Static(r)));
    Ok(summary)
}

fn run_nonlinear(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let chosen = s.model.select_step(step.as_deref(), |p| matches!(p, Procedure::NonlinearStatic(_)), "nonlinear static")?.name.clone();
    // The nearest ancestor with a current result starts the chain; the result is shared, not copied.
    let mut visited = 0usize;
    let mut cursor = Some(chosen.as_str());
    let mut predecessor: Option<std::sync::Arc<StepResult>> = None;
    while let Some(name) = cursor {
        let Some(st) = s.model.step(name) else { break };
        let Procedure::NonlinearStatic(ns) = &st.procedure else { break };
        if visited > 0
            && let Some(cached) = s.result(name)
            && matches!(cached.as_ref(), StepResult::Implicit(ImplicitResult::Static(_)))
        {
            predecessor = Some(cached.clone());
            break;
        }
        visited += 1;
        if visited > s.model.steps().len() {
            break;
        }
        cursor = ns.continues_from.as_deref();
    }
    let first_pred = match predecessor.as_deref() {
        Some(StepResult::Implicit(ImplicitResult::Static(r))) => Some(r),
        _ => None,
    };
    let model = &s.model;
    let solved = with_threads(threads(s, p)?, || solve_nonlinear_chain(model, Some(chosen.as_str()), &limits, first_pred))?;
    drop(predecessor);
    // The results view, when none is shown yet, follows the step asked for, not the first
    // ancestor stored.
    let view_was_empty = s.results_view.is_none();
    let total = solved.len();
    let mut summary = Value::Null;
    for (idx, r) in solved.into_iter().enumerate() {
        if idx + 1 == total {
            let history = r.nonlinear.as_ref();
            summary = json!({
                "step": r.step,
                "dofs": r.stats.dofs,
                "equations": r.stats.equations,
                "factor_entries": r.stats.factor_entries,
                "increments": history.map(|h| &h.increments),
                "iterations": history.map(|h| h.iterations),
                "frames": history.map(|h| h.load_factors()),
                "load_factor": history.and_then(|h| h.frames.last()).map(|f| f.load_factor),
                "critical_points": history.map(|h| &h.critical_points),
                "contacts": r.contacts.iter().map(|c| json!({
                    "name": c.name,
                    "normal_force": c.normal_force,
                    "force": c.force,
                    "max_pressure": largest(c.nodes.iter().copied().zip(c.pressure.iter().copied())),
                    "closed_nodes": c.closed(),
                    "slipping_nodes": c.status.iter().filter(|s| **s == fieldcraft_solver::contact::Status::Slip).count(),
                    "penetration": c.penetration,
                    "augmentations": c.augmentations,
                })).collect::<Vec<_>>(),
                "max_displacement": largest(r.nodes.iter().zip(&r.displacement).map(|(l, u)| (*l, crate::results::magnitude(*u)))),
                "max_von_mises": largest(r.nodes.iter().zip(&r.von_mises).map(|(l, v)| (*l, *v))),
                "max_plastic_strain": largest(r.elements.iter().flat_map(|e| e.plastic_strain.iter().map(|v| (e.label, *v)))),
                "applied_total": settled(r.applied_total, &r.reaction),
                "reaction_total": settled(r.reaction_total, &r.reaction),
                "reference_points": r.reference_points.iter().map(|p| json!({
                    "name": p.name,
                    "label": p.label,
                    "displacement": p.displacement,
                    "reaction": p.reaction,
                })).collect::<Vec<_>>(),
                "warnings": warnings_with(&r.warnings, &r.table_ranges, s.units(), "the step's heat conduction: "),
            });
        }
        s.store_result(StepResult::Implicit(ImplicitResult::Static(r)));
    }
    if view_was_empty && let Some(asked) = s.result(&chosen) {
        let view = crate::results::ResultsView::for_result(asked, &s.model);
        s.results_view = Some(view);
    }
    Ok(summary)
}

fn run_heat(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_heat(model, step.as_deref(), &limits))?;
    let t = r.temperature();
    let mut warnings = warnings_with(&r.warnings, &r.table_ranges, s.units(), "");
    warnings.extend(r.history.as_ref().and_then(|h| {
        use fieldcraft_model::units::{Quantity, format_number};
        let show = |q: Quantity, v: f64, si: &str| q.format(v, s.units()).unwrap_or_else(|_| format!("{} {si}", format_number(v)));
        h.message(|v| show(Quantity::Temperature, v, "K"), |v| show(Quantity::Time, v, "s"))
    }));
    let reached = |e: &fieldcraft_solver::heat::HeatExtreme| json!({"node": e.node, "value": e.value, "time": e.time, "increment": e.increment, "frame": e.frame});
    let mut summary = json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "factor_entries": r.stats.factor_entries,
        "frames": r.times.len(),
        "end_time": r.end_time,
        "temperature_bounds": r.history.as_ref().map(|h| json!({"lower": h.lower, "upper": h.upper})),
        "heat_supplied": r.applied_total,
        "heat_removed": r.reaction_total,
        "heat_flows": crate::results::heat_flows_at(&r, crate::units::si(), State::Final)?,
        "warnings": warnings,
    });
    if !t.is_empty() {
        summary["min_temperature"] = smallest(r.nodes.iter().copied().zip(t.iter().copied()));
        summary["max_temperature"] = largest(r.nodes.iter().copied().zip(t.iter().copied()));
        summary["lowest_temperature"] = json!(r.history.as_ref().map(|h| reached(&h.min)));
        summary["highest_temperature"] = json!(r.history.as_ref().map(|h| reached(&h.max)));
    }
    s.store_result(StepResult::Implicit(ImplicitResult::Heat(r)));
    Ok(summary)
}

fn run_frequency(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let mass = opt::<MassKind>(p, "mass")?.unwrap_or_default();
    let shift = opt::<f64>(p, "shift")?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_frequency(model, step.as_deref(), &FrequencyOptions { mass, shift }, &limits))?;
    let cumulative = r.cumulative_mass_fraction();
    let total_cumulative = r.total_cumulative_mass_fraction();
    let summary = json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "lanczos_vectors": r.stats.lanczos_vectors,
        "total_mass": r.total_mass,
        "total_mass_axis": r.total_mass_axis,
        "center_of_mass": r.center_of_mass,
        "total_inertia": r.total_inertia,
        "cumulative_mass_fraction": total_cumulative,
        "modes": r.modes.iter().enumerate().map(|(i, m)| json!({
            "mode": i + 1,
            "frequency": m.frequency,
            "eigenvalue": m.eigenvalue,
            "participation": m.participation_6dof(),
            "effective_mass": m.effective_mass,
            "rotation_effective_mass": m.rotation_effective_mass,
            "effective_mass_fraction": r.mode_mass_fraction(m),
            "cumulative_mass_fraction": cumulative.get(i).copied().unwrap_or([0.0; 6]),
        })).collect::<Vec<_>>(),
        "warnings": r.warnings,
    });
    s.store_result(StepResult::Implicit(ImplicitResult::Frequency(r)));
    Ok(summary)
}

fn run_harmonic(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let mass = opt::<MassKind>(p, "mass")?.unwrap_or_default();
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_harmonic(model, step.as_deref(), &HarmonicOptions { mass }, &limits))?;
    // The largest displacement amplitude over the sweep, √(Σ |U_j|²), with its node and frequency.
    let mut peak: Option<(u32, f64, f64)> = None;
    for f in &r.frames {
        for ((label, re), im) in r.nodes.iter().zip(&f.displacement).zip(&f.displacement_imag) {
            let amplitude = (0..3).map(|c| re[c] * re[c] + im[c] * im[c]).sum::<f64>().sqrt();
            if amplitude.is_finite() && peak.is_none_or(|(_, _, a)| amplitude > a) {
                peak = Some((*label, f.frequency, amplitude));
            }
        }
    }
    let summary = json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "factor_entries": r.stats.factor_entries,
        "frequencies": r.frequencies(),
        "peak": peak.map(|(node, frequency, amplitude)| json!({"node": node, "frequency": frequency, "amplitude": amplitude})),
        "warnings": r.warnings,
    });
    s.store_result(StepResult::Implicit(ImplicitResult::Harmonic(r)));
    Ok(summary)
}

fn run_cavity(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_cavity(model, step.as_deref(), &limits))?;
    let summary = json!({
        "step": r.step,
        "order": r.order,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "null_space": r.null_space,
        "lanczos_vectors": r.stats.lanczos_vectors,
        "modes": r
            .modes
            .iter()
            .enumerate()
            .map(|(i, m)| {
                let mut mode = json!({"mode": i + 1, "frequency": m.frequency});
                if let Some(q) = m.quality {
                    mode["quality"] = json!(q);
                }
                mode
            })
            .collect::<Vec<_>>(),
        "warnings": r.warnings,
    });
    s.store_result(StepResult::Implicit(ImplicitResult::Cavity(r)));
    Ok(summary)
}

fn run_magnetostatic(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_magnetostatic(model, step.as_deref(), &limits))?;
    let mut summary = json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "factor_entries": r.stats.factor_entries,
        "bodies": crate::results::magnetic_bodies(&r, crate::units::si())?,
        "warnings": r.warnings,
    });
    if !r.b.is_empty() {
        let b_mag = r.b.iter().map(|b| crate::results::magnitude(*b));
        summary["max_b"] = largest(r.nodes.iter().copied().zip(b_mag));
    }
    s.store_result(StepResult::Implicit(ImplicitResult::Magnetostatic(r)));
    Ok(summary)
}

fn run_driven(s: &mut Session, p: &Value) -> Result<Value> {
    // Its port matrices and right-hand sides are each held to the factor's cap as well, so the
    // machine's memory does not raise it.
    let limits = limits_with(p, factor_entries(p, FACTOR_ENTRY_CEILING)?)?;
    let step = opt::<String>(p, "step")?;
    // The directions come in degrees (their field's fixed unit) and go back as they came.
    let mut far = opt::<fieldcraft_solver::FarFieldRequest>(p, "far_field")?;
    let degrees = far.as_ref().map(|f| f.angles.clone()).unwrap_or_default();
    if let Some(f) = &mut far {
        for a in &mut f.angles {
            *a = a.map(f64::to_radians);
        }
    }
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || fieldcraft_solver::solve_driven_with(model, step.as_deref(), &limits, far.as_ref()))?;
    // The stored result keeps its directions in radians (SI); the reply gives them as they came.
    let points = if degrees.is_empty() {
        json!(r.points)
    } else {
        let mut points = r.points.clone();
        for pattern in points.iter_mut().filter_map(|p| p.far_field.as_mut()) {
            for (point, [theta, phi]) in pattern.pattern.iter_mut().zip(&degrees) {
                (point.theta, point.phi) = (*theta, *phi);
            }
        }
        json!(points)
    };
    let summary = json!({
        "step": r.step,
        "order": r.order,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "factor_entries": r.stats.factor_entries,
        "ports": r.ports,
        "points": points,
        "warnings": r.warnings,
    });
    // The reply goes to the session's units after this returns. One they cannot hold (a far-field
    // power too large for mW) is refused here, before the result replaces the stored one.
    crate::units::convert_reply("solve.driven", &mut summary.clone(), crate::units::si(), s.units())?;
    s.store_result(StepResult::Implicit(ImplicitResult::Driven(r)));
    Ok(summary)
}

fn run_buckle(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_buckle(model, step.as_deref(), &limits))?;
    let summary = json!({
        "step": r.step,
        "dofs": r.stats.dofs,
        "equations": r.stats.equations,
        "lanczos_vectors": r.stats.lanczos_vectors,
        "modes": r.modes.iter().enumerate().map(|(i, m)| json!({"mode": i + 1, "load_factor": m.eigenvalue})).collect::<Vec<_>>(),
        "buckling": r.found,
        "warnings": r.warnings,
    });
    s.store_result(StepResult::Implicit(ImplicitResult::Buckling(r)));
    Ok(summary)
}

fn run_explicit(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_explicit::Limits as ExplicitLimits;
    let limits = ExplicitLimits {
        max_dofs: cap(p, "max_dofs", ExplicitLimits::MAX_DOFS)?,
        max_increments: cap(p, "max_increments", ExplicitLimits::MAX_INCREMENTS)?,
        max_output_values: cap(p, "max_output_values", ExplicitLimits::MAX_OUTPUT_VALUES)?,
        max_contact_faces: cap(p, "max_contact_faces", ExplicitLimits::MAX_CONTACT_FACES)?,
    };
    let step = opt::<String>(p, "step")?;
    let model = &s.model;
    let planar = model.sections().values().any(|sec| sec.kind.is_continuum_2d());
    let r = with_threads(threads(s, p)?, || solve_explicit(model, step.as_deref(), &limits))?;
    let summary = explicit_summary(&r, model, planar);
    s.store_result(StepResult::Explicit(r));
    Ok(summary)
}

fn explicit_dofs(r: &ExplicitResult, model: &Model, planar: bool) -> usize {
    let mut rotational = std::collections::BTreeSet::new();
    if let Some(frame) = r.frames.first() {
        for b in &frame.beams {
            if let Some(el) = model.element(b.label) {
                rotational.extend(el.nodes.iter().copied());
            }
        }
        for s in &frame.shells {
            if let Some(el) = model.element(s.label) {
                rotational.extend(el.nodes.iter().copied());
            }
        }
    }
    for sec in model.sections().values() {
        if matches!(sec.kind, SectionKind::Beam { .. } | SectionKind::Shell { .. })
            && let Ok(resolved) = model.resolve_set(&sec.set)
        {
            for &el in &resolved.elements {
                if let Some(elem) = model.element(el) {
                    rotational.extend(elem.nodes.iter().copied());
                }
            }
        }
    }
    r.nodes
        .iter()
        .map(|l| match (planar, rotational.contains(l)) {
            (true, true) => 3,
            (true, false) => 2,
            (false, true) => 6,
            (false, false) => 3,
        })
        .sum()
}

fn explicit_summary(r: &ExplicitResult, model: &Model, planar: bool) -> Value {
    json!({
        "step": r.step,
        "dofs": explicit_dofs(r, model, planar),
        "elements": r.elements.len(),
        "increments": r.increments,
        "time": r.time,
        "completed": r.completed,
        "initial_increment": r.initial_increment,
        "controlling_elements": r.controlling,
        "total_mass": r.total_mass,
        "energy": r.energy,
        "energy_balance": r.energy.relative_error(r.initial_kinetic),
        "frames": r.frames.len(),
        "history_samples": r.history.time.len(),
        "eroded": r.eroded,
        "contacts": r.contacts,
        "mass_scaling": r.mass_scaling,
        "warnings": r.warnings,
    })
}

fn history(s: &mut Session, p: &Value) -> Result<Value> {
    let step: String = req(p, "step")?;
    let result = s.result(&step).ok_or_else(|| EngineError::Params(format!("step `{step}` has no result; solve it first")))?;
    if let crate::results::Kind::Static(r) = result.kind()
        && r.nonlinear.is_some()
    {
        return nonlinear_history(s, &step, r, p);
    }
    let StepResult::Explicit(r) = result.as_ref() else {
        return Err(EngineError::Params(format!("step `{step}` is neither an explicit dynamic nor a nonlinear static step; it has no histories")));
    };
    let h = &r.history;
    let samples = h.time.len();
    let every = match opt::<u64>(p, "every")? {
        Some(0) => return Err(EngineError::param("every", ProblemKind::Below(1.0))),
        Some(k) => usize::try_from(k).unwrap_or(usize::MAX),
        None => samples.div_ceil(MAX_HISTORY_SAMPLES).max(1),
    };
    if samples.div_ceil(every) > MAX_HISTORY_SAMPLES {
        return Err(EngineError::Params(format!("{samples} samples in steps of {every} are more than {MAX_HISTORY_SAMPLES}; raise `every`")));
    }
    let pick = |v: &dyn Fn(usize) -> Value| -> Vec<Value> { (0..samples).step_by(every).map(v).collect() };
    let has_rotations = !h.rotation.is_empty();
    let nodes: Vec<Value> = h
        .nodes
        .iter()
        .enumerate()
        .map(|(k, label)| {
            let mut obj = json!({
                "node": label,
                "displacement": pick(&|i| json!(h.displacement.get(i).and_then(|d| d.get(k)))),
                "velocity": pick(&|i| json!(h.velocity.get(i).and_then(|d| d.get(k)))),
            });
            if has_rotations && let Some(map) = obj.as_object_mut() {
                map.insert("rotation".into(), json!(pick(&|i| json!(h.rotation.get(i).and_then(|d| d.get(k))))));
                map.insert("angular_velocity".into(), json!(pick(&|i| json!(h.angular_velocity.get(i).and_then(|d| d.get(k))))));
            }
            obj
        })
        .collect();
    let mut out = json!({
        "step": step,
        "every": every,
        "time": pick(&|i| json!(h.time.get(i))),
        "increment": pick(&|i| json!(h.increment.get(i))),
        "energies": pick(&|i| json!(h.energies.get(i))),
        "momentum": pick(&|i| json!(h.momentum.get(i))),
        "constraint_force": pick(&|i| json!(h.constraint_force.get(i))),
        "contact_force": pick(&|i| json!(h.contact_force.get(i))),
        "contacts": r.contacts.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(),
        "nodes": nodes,
    });
    if !h.constraint_moment.is_empty()
        && let Some(map) = out.as_object_mut()
    {
        map.insert("constraint_moment".into(), json!(pick(&|i| json!(h.constraint_moment.get(i)))));
    }
    Ok(out)
}

/// solve.history of a nonlinear static step: per frame the load factor, per set the mean
/// displacement of its nodes and their reaction sum, and per reference point its displacement and reaction.
fn nonlinear_history(s: &Session, step: &str, r: &fieldcraft_solver::StaticResult, p: &Value) -> Result<Value> {
    let frames = r.nonlinear.as_ref().map(|h| h.frames.as_slice()).unwrap_or_default();
    let every = match opt::<u64>(p, "every")? {
        Some(0) => return Err(EngineError::param("every", ProblemKind::Below(1.0))),
        Some(k) => usize::try_from(k).unwrap_or(usize::MAX),
        None => frames.len().div_ceil(MAX_HISTORY_SAMPLES).max(1),
    };
    let node = match p.get("node") {
        None | Some(Value::Null) => None,
        Some(v) => {
            let label = v.as_u64().and_then(|n| u32::try_from(n).ok()).ok_or_else(|| EngineError::invalid("node", "must be a node label"))?;
            let i =
                r.nodes.binary_search(&label).map_err(|_| EngineError::invalid("node", format!("node {label} has no result in step `{step}`")))?;
            Some((label, i))
        }
    };
    let picked: Vec<usize> = (0..frames.len()).step_by(every).collect();
    let mut sets = Vec::new();
    for name in super::results::reaction_sets(s, step, p)? {
        let resolved = s.model.resolve_set(&name)?;
        let at: Vec<usize> = resolved.nodes.iter().filter_map(|l| r.nodes.binary_search(l).ok()).collect();
        if at.is_empty() {
            return Err(EngineError::Params(format!("set `{name}` has no nodes with results in step `{step}`")));
        }
        let (mut displacement, mut reaction) = (Vec::with_capacity(picked.len()), Vec::with_capacity(picked.len()));
        for f in picked.iter().filter_map(|k| frames.get(*k)) {
            let (mut u, mut force) = ([0.0; 3], [0.0; 3]);
            for &i in &at {
                let (d, q) = (f.displacement.get(i).copied().unwrap_or_default(), f.reaction_at(i));
                for k in 0..3 {
                    u[k] += d[k];
                    force[k] += q[k];
                }
            }
            let n = at.len().max(1) as f64;
            displacement.push(u.map(|c| c / n));
            reaction.push(force);
        }
        sets.push(json!({"set": name, "nodes": at.len(), "displacement": displacement, "reaction": reaction}));
    }
    let points: Vec<Value> = r
        .reference_points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let at = |k: usize| frames.get(k).and_then(|f| f.reference_points.get(i));
            json!({
                "name": p.name,
                "label": p.label,
                "displacement": picked.iter().map(|k| at(*k).map(|q| q.displacement)).collect::<Vec<_>>(),
                "reaction": picked.iter().map(|k| at(*k).map(|q| q.reaction)).collect::<Vec<_>>(),
            })
        })
        .collect();
    let mut out = json!({
        "step": step,
        "every": every,
        "frames": picked,
        "load_factor": picked.iter().map(|k| frames.get(*k).map(|f| f.load_factor)).collect::<Vec<_>>(),
        "sets": sets,
        "reference_points": points,
    });
    if let Some((label, i)) = node {
        out["node"] =
            json!({"node": label, "displacement": picked.iter().map(|k| frames.get(*k).and_then(|f| f.displacement.get(i))).collect::<Vec<_>>()});
    }
    Ok(out)
}

/// The surfaces of a fluid domain's obstacles: bodies of the open design (triangulated at the
/// domain's tolerance) or imported surfaces, by name. The geometry is in millimetres; the
/// surfaces come out in metres, as the domain is.
pub(super) fn obstacles(s: &Session, domain: &FluidDomain) -> Result<Vec<Obstacle>> {
    let tolerance = obstacle_tolerance(domain);
    let mut out = Vec::with_capacity(domain.obstacles.len());
    for body in &domain.obstacles {
        let (mesh, faces) = obstacle_mesh(s, body, tolerance)?;
        let exact = match s.design.as_deref().and_then(|d| d.body(body)) {
            Some(shape) => super::mesh::analytic_surfaces(shape).into_iter().map(|a| a.map(analytic_in_model)).collect(),
            None => Vec::new(),
        };
        let positions: Vec<[f64; 3]> = mesh.positions.iter().map(|p| crate::units::geometry_point(*p)).collect();
        let options = SurfaceOptions { weld_distance: crate::units::geometry_length(mesh.weld_distance), ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&positions, &mesh.triangles, &mesh.tri_face, &options)
            .map_err(|e| EngineError::context(format!("obstacle `{body}`: its surface cannot bound a solid"), e))?;
        out.push(Obstacle { body: body.clone(), surface, faces, exact });
    }
    Ok(out)
}

/// An obstacle's triangles (geometry units) and its face names: a body of the open design
/// tessellated at `tolerance` (geometry units), or an imported surface (its faces have no names:
/// the solver calls them face0, face1, …).
pub(super) fn obstacle_mesh<'s>(
    s: &'s Session,
    body: &str,
    tolerance: f64,
) -> Result<(std::borrow::Cow<'s, fieldcraft_geometry::SurfaceMesh>, Vec<String>)> {
    if let Some(shape) = s.design.as_deref().and_then(|d| d.body(body)) {
        Ok((std::borrow::Cow::Owned(shape.tessellate(tolerance)?), shape.faces().iter().map(|f| f.name.clone()).collect()))
    } else if let Some(t) = s.surfaces.iter().find(|t| t.name == body) {
        Ok((std::borrow::Cow::Borrowed(&t.mesh), Vec::new()))
    } else {
        Err(EngineError::Params(format!("obstacle `{body}` is neither a body of the open design nor an imported surface")))
    }
}

/// The obstacle tolerance of `domain` (geometry units): its own, else a tenth of its spacing.
pub(super) fn obstacle_tolerance(domain: &FluidDomain) -> f64 {
    crate::units::to_geometry_length(domain.tolerance.unwrap_or(domain.spacing / 10.0))
}

/// An exact surface of the geometry (millimetres) in the model's units, as the obstacles'
/// surfaces are.
fn analytic_in_model(a: AnalyticSurface) -> AnalyticSurface {
    use crate::units::{geometry_length as length, geometry_point as point};
    match a {
        AnalyticSurface::Plane { normal, point: p } => AnalyticSurface::Plane { normal, point: point(p) },
        AnalyticSurface::Cylinder { origin, axis, radius } => AnalyticSurface::Cylinder { origin: point(origin), axis, radius: length(radius) },
        AnalyticSurface::Cone { apex, axis, half_angle } => AnalyticSurface::Cone { apex: point(apex), axis, half_angle },
        AnalyticSurface::Sphere { center, radius } => AnalyticSurface::Sphere { center: point(center), radius: length(radius) },
        AnalyticSurface::Torus { center, axis, major, minor } => {
            AnalyticSurface::Torus { center: point(center), axis, major: length(major), minor: length(minor) }
        }
    }
}

/// A cap of a fluid solve that may be raised: its default when left out; when given, a whole
/// number from 1 up to `ceiling`, what the session's memory bound (`bound`) holds.
pub(super) fn raisable(p: &Value, key: &str, default: u64, ceiling: u64, bound: u64) -> Result<u64> {
    let Some(v) = p.get(key) else { return Ok(default) };
    match whole(v) {
        Some(n) if (1..=ceiling).contains(&n) => Ok(n),
        Some(n) if n > ceiling => Err(EngineError::invalid(
            key,
            if bound == 0 {
                format!("{n} is above the default {default}, and this machine's memory is unknown, so the cap cannot be raised")
            } else {
                format!(
                    "{n} is above the {ceiling} this machine allows (its bound for a run is {}, half its memory): coarsen the spacing or write fewer frames",
                    fieldcraft_lbm::memory::megabytes(bound)
                )
            },
        )),
        _ => Err(EngineError::param(key, ProblemKind::NotAWholeNumber { min: 1, max: i64::try_from(ceiling).unwrap_or(i64::MAX) })),
    }
}

/// The caps and backend of a `solve.fluid` call: `max_steps` may only be lowered;
/// `max_cells`, `max_cell_updates` and `max_frame_bytes` may be raised up to what the session's
/// memory bound holds.
fn fluid_limits(s: &Session, p: &Value) -> Result<(fieldcraft_lbm::Limits, BackendChoice)> {
    use fieldcraft_lbm::Limits as L;
    let bound = s.limits.memory;
    let ceilings = L { max_memory: bound, ..L::default() };
    let limits = L {
        max_cells: raisable(p, "max_cells", L::MAX_CELLS, ceilings.max_cells_ceiling(), bound)?,
        max_steps: cap(p, "max_steps", L::MAX_STEPS)?,
        max_cell_updates: raisable(p, "max_cell_updates", L::MAX_CELL_UPDATES, ceilings.max_cell_updates_ceiling(), bound)?,
        max_frame_bytes: raisable(p, "max_frame_bytes", L::MAX_FRAME_BYTES, ceilings.max_frame_ceiling(), bound)?,
        max_memory: bound,
    };
    Ok((limits, backend_choice(s, p, machine_backend().as_deref(), fieldcraft_lbm::device_available())?))
}

/// The machine's override of every step's preferred backend (`FIELDCRAFT_SOLVE_BACKEND`).
fn machine_backend() -> Option<String> {
    std::env::var("FIELDCRAFT_SOLVE_BACKEND").ok().filter(|v| !v.trim().is_empty())
}

/// The backend a fluid solve runs on, and why.
#[derive(Debug, Clone, PartialEq)]
pub struct BackendChoice {
    pub choice: fieldcraft_lbm::Choice,
    pub by: ChosenBy,
    /// Said when the step's preference could not be followed here.
    pub notice: Option<String>,
}

/// What chose a fluid solve's backend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChosenBy {
    /// The call's own `backend`.
    Parameter,
    /// The machine's override, FIELDCRAFT_SOLVE_BACKEND.
    Machine,
    /// The step's saved preference (solve.settings).
    Step,
    Default,
}

impl ChosenBy {
    pub fn id(self) -> &'static str {
        match self {
            ChosenBy::Parameter => "parameter",
            ChosenBy::Machine => "machine",
            ChosenBy::Step => "step",
            ChosenBy::Default => "default",
        }
    }
}

impl BackendChoice {
    pub fn to_json(&self) -> Value {
        json!({"backend": choice_id(self.choice), "by": self.by.id(), "notice": self.notice})
    }
}

fn choice_id(c: fieldcraft_lbm::Choice) -> &'static str {
    match c {
        fieldcraft_lbm::Choice::Cpu => "cpu",
        fieldcraft_lbm::Choice::Device => "gpu",
    }
}

/// The backend of a `solve.fluid` call `p`: its own `backend`, else the machine's override
/// (`machine`), else the step's saved preference, falling back as it says when `device` says this
/// machine has no GPU to solve on, else the CPU.
pub fn backend_choice(s: &Session, p: &Value, machine: Option<&str>, device: std::result::Result<(), String>) -> Result<BackendChoice> {
    use fieldcraft_lbm::Choice;
    let parse = |b: &str, what: &str| {
        Choice::parse(b.trim())
            .ok_or_else(|| EngineError::Params(format!("{what} must be `cpu` or `gpu`, not `{}`", b.chars().take(40).collect::<String>())))
    };
    if let Some(b) = opt::<String>(p, "backend")? {
        return Ok(BackendChoice { choice: parse(&b, "`backend`")?, by: ChosenBy::Parameter, notice: None });
    }
    if let Some(m) = machine {
        return Ok(BackendChoice { choice: parse(m, "FIELDCRAFT_SOLVE_BACKEND")?, by: ChosenBy::Machine, notice: None });
    }
    let step = opt::<String>(p, "step")?;
    let name = fieldcraft_lbm::fluid_step(&s.model, step.as_deref()).ok().map(|(st, _)| st.name.clone());
    let Some((name, pref)) = name.and_then(|n| s.run.get(&n).copied().map(|r| (n, r))) else {
        return Ok(BackendChoice { choice: Choice::Cpu, by: ChosenBy::Default, notice: None });
    };
    match (pref.backend, device) {
        (fieldcraft_io::Backend::Cpu, _) => Ok(BackendChoice { choice: Choice::Cpu, by: ChosenBy::Step, notice: None }),
        (fieldcraft_io::Backend::Gpu, Ok(())) => Ok(BackendChoice { choice: Choice::Device, by: ChosenBy::Step, notice: None }),
        (fieldcraft_io::Backend::Gpu, Err(why)) => match pref.fallback {
            Some(fieldcraft_io::Backend::Cpu) => Ok(BackendChoice {
                choice: Choice::Cpu,
                by: ChosenBy::Step,
                notice: Some(format!(
                    "step `{name}` prefers the GPU, but {why}: it is solved on the CPU instead (slower; the same result as any CPU)"
                )),
            }),
            _ => Err(EngineError::Params(format!(
                "step `{name}` is to be solved on the GPU with no fallback, but {why} (solve.settings, or `backend: \"cpu\"`)"
            ))),
        },
    }
}

/// `solve.settings`: set or forget a fluid step's preferred backend, or list them all.
fn settings(s: &mut Session, p: &Value) -> Result<Value> {
    let listed = |s: &Session| json!({"run": s.run});
    let Some(step) = opt::<String>(p, "step")? else { return Ok(listed(s)) };
    let st =
        s.model.step(&step).ok_or_else(|| EngineError::Params(format!("step `{}` does not exist", step.chars().take(80).collect::<String>())))?;
    if !matches!(st.procedure, fieldcraft_model::Procedure::Fluid { .. }) {
        return Err(EngineError::invalid("step", format!("step `{step}` is a {} step: only fluid steps choose a backend", st.procedure.name())));
    }
    let backend: String = req(p, "backend")?;
    if backend == "none" {
        s.run.remove(&step);
        return Ok(listed(s));
    }
    let backend = fieldcraft_io::Backend::parse(&backend).ok_or_else(|| EngineError::invalid("backend", "must be gpu, cpu or none"))?;
    let fallback = match opt::<String>(p, "fallback")?.as_deref() {
        None if backend == fieldcraft_io::Backend::Gpu => Some(fieldcraft_io::Backend::Cpu),
        None | Some("none") => None,
        Some("cpu") if backend == fieldcraft_io::Backend::Gpu => Some(fieldcraft_io::Backend::Cpu),
        Some(_) => return Err(EngineError::invalid("fallback", "must be cpu (for a GPU preference) or none")),
    };
    s.run.insert(step, fieldcraft_io::RunSettings { backend, fallback });
    Ok(listed(s))
}

/// What a fluid solve would need in memory, from the model alone (no obstacle is
/// triangulated), against its caps and the machine's bound: what `solve.fluid` reports and the
/// Solve dialog shows before the run.
#[derive(Debug, Clone, PartialEq)]
pub struct FluidEstimate {
    pub memory: fieldcraft_lbm::Memory,
    pub limits: fieldcraft_lbm::Limits,
    /// The machine's physical memory, when known.
    pub physical: Option<u64>,
    /// Why the run would be refused before it starts (the cell, frame or memory caps), if it
    /// would.
    pub problem: Option<String>,
    /// The backend it would run on, and why (a step's preference, a fallback).
    pub backend: BackendChoice,
}

impl FluidEstimate {
    pub fn to_json(&self) -> Value {
        let m = &self.memory;
        let l = &self.limits;
        json!({
            "backend": match m.backend { fieldcraft_lbm::Choice::Cpu => "cpu", fieldcraft_lbm::Choice::Device => "gpu" },
            "cells": m.cells,
            "frames": m.frames,
            "flow_bytes": m.flow_bytes(),
            "frame_bytes": m.frame_bytes,
            "total_bytes": m.total(),
            "bound_bytes": l.max_memory,
            "physical_bytes": self.physical,
            "raised": l.raised(),
            "frames_that_fit": m.frames_that_fit(l),
            "ceilings": {"max_cells": l.max_cells_ceiling(), "max_cell_updates": l.max_cell_updates_ceiling(), "max_frame_bytes": l.max_frame_ceiling()},
            "gpu_buffer": m.device.map(|d| json!({"populations_bytes": d.populations, "limit_bytes": d.limit})),
            "problem": self.problem,
        })
    }

    /// The estimate in a line, for a form: what the run needs against what this machine allows.
    pub fn summary(&self) -> String {
        use fieldcraft_lbm::memory::megabytes;
        let m = &self.memory;
        let mut line = match (&self.backend.notice, self.backend.by) {
            (Some(n), _) => format!("{n}. "),
            (None, ChosenBy::Step) => format!("Backend: {}, the step's preference (solve.settings). ", choice_id(self.backend.choice).to_uppercase()),
            (None, ChosenBy::Machine) => {
                format!("Backend: {}, this machine's (FIELDCRAFT_SOLVE_BACKEND). ", choice_id(self.backend.choice).to_uppercase())
            }
            _ => String::new(),
        };
        line += &format!(
            "Memory: {} frames × {} cells: {} of frames + {} of flow ≈ {}",
            m.frames,
            crate::thousands(usize::try_from(m.cells).unwrap_or(usize::MAX)),
            megabytes(m.frame_bytes),
            megabytes(m.flow_bytes()),
            megabytes(m.total())
        );
        if let Some(d) = m.device {
            line += &format!("; GPU buffer {}", megabytes(d.populations));
            if let Some(limit) = d.limit {
                line += &format!(" of {} allowed", megabytes(limit));
            }
        }
        let bound = self.limits.max_memory;
        if bound == 0 {
            line += ". This machine's memory is unknown: the caps keep their defaults.";
        } else {
            line += &format!(". Runs with raised caps may take up to {} on this machine", megabytes(bound));
            if let Some(physical) = self.physical {
                line += &format!(" (it has {})", megabytes(physical));
            }
            line += ".";
        }
        line
    }
}

/// The memory estimate of `solve.fluid` with parameters `p`, or why there is none (no fluid
/// step, parameters out of range).
pub fn fluid_estimate(s: &Session, p: &Value) -> Result<FluidEstimate> {
    let (limits, chosen) = fluid_limits(s, p)?;
    let backend = chosen.choice;
    let step = opt::<String>(p, "step")?;
    let (_, domain) = fieldcraft_lbm::fluid_step(&s.model, step.as_deref())?;
    let memory = fieldcraft_lbm::Memory::estimate(&s.model, step.as_deref(), backend)?;
    let problem = limits.check_cells(domain.cells()?).and_then(|()| memory.check(&limits)).err().map(|e| e.to_string());
    Ok(FluidEstimate { memory, limits, physical: crate::machine::physical_memory(), problem, backend: chosen })
}

/// What the GPU backend of the running command observed while it opened its device.
fn observed_backend() -> Option<fieldcraft_model::progress::BackendDiagnostic> {
    fieldcraft_model::progress::current().and_then(|p| p.backend_diagnostic())
}

/// The `health` parameter of `solve.fluid`.
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct HealthParams {
    every: Option<u64>,
    #[serde(default)]
    mach: HealthLimit,
    #[serde(default)]
    density: HealthLimit,
    #[serde(default)]
    mass: HealthLimit,
    growth: Option<HealthGrowth>,
}

#[derive(serde::Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct HealthLimit {
    warn: Option<f64>,
    stop: Option<f64>,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct HealthGrowth {
    window: Option<usize>,
    horizon: Option<u64>,
}

fn health_of(p: &Value) -> Result<Option<fieldcraft_lbm::health::Health>> {
    use fieldcraft_lbm::health::{DEFAULT_WINDOW, Growth, Health, Limit};
    let limit = |l: HealthLimit| Limit { warn: l.warn, stop: l.stop };
    Ok(opt::<HealthParams>(p, "health")?.map(|h| Health {
        every: h.every,
        mach: limit(h.mach),
        density: limit(h.density),
        mass: limit(h.mass),
        growth: h.growth.map(|g| Growth { window: g.window.unwrap_or(DEFAULT_WINDOW), horizon: g.horizon }),
    }))
}

/// The reply's `health`, positions in SI.
fn health_json(h: &fieldcraft_lbm::health::Report, grid: &fieldcraft_lbm::voxel::Grid) -> Value {
    use fieldcraft_lbm::health::{Extreme, Quantity};
    let at =
        |e: &Extreme| json!({"value": e.value, "step": e.step, "cell": e.cell.map(|c| grid.coords(c)), "position": e.cell.map(|c| grid.centre(c))});
    let mut out = json!({"every": h.every, "samples": h.samples, "stop": null});
    for (q, t) in Quantity::ALL.iter().zip(&h.tracks) {
        out[q.id()] = json!({
            "largest": t.largest.as_ref().map(at),
            "warn": t.limit.warn,
            "stop": t.limit.stop,
            "first_warned": t.first_warned,
            "warned": t.warned,
        });
    }
    if let Some(stop) = &h.stop {
        let mut v = at(&stop.at);
        v["rule"] = json!(if stop.growth.is_some() { "growth" } else { "limit" });
        v["quantity"] = json!(stop.quantity.id());
        v["limit"] = json!(stop.limit);
        v["rate_per_step"] = json!(stop.growth.map(|g| g.0));
        v["would_reach_limit_at"] = json!(stop.growth.map(|g| g.1));
        v["message"] = json!(stop.message());
        out["stop"] = v;
    }
    out
}

fn run_fluid(s: &mut Session, p: &Value) -> Result<Value> {
    // A finite-volume step (one named, or the only fluid step) goes to its own solver.
    let named = opt::<String>(p, "step")?;
    let fv = s
        .model
        .select_step(named.as_deref(), |pr| pr.is_fluid(), "fluid")
        .ok()
        .filter(|st| st.procedure.fluid_region().is_some())
        .map(|st| st.name.clone());
    let health = health_of(p)?;
    if let Some(step) = fv {
        if let Some(key) = super::solve_stop::KEYS.into_iter().find(|k| p.get(k).is_some()) {
            return Err(EngineError::Params(format!("not supported yet: `{key}` with a finite-volume step (`{step}`)")));
        }
        if health.is_some() {
            return Err(EngineError::invalid("health", "not supported yet: a finite-volume step"));
        }
        return run_fluid_fv(s, p, &step);
    }
    let mut rule = super::solve_stop::StopRule::read(s, p)?;
    let checkpoint_path = opt::<String>(p, "checkpoint")?;
    if checkpoint_path.as_ref().is_some_and(|p| p.trim().is_empty()) {
        return Err(EngineError::Params("checkpoint must name a nonempty native restart file".into()));
    }
    let resume = opt::<bool>(p, "resume")?.unwrap_or(false);
    let checkpoint_every = match p.get("checkpoint_every") {
        Some(v) => whole(v)
            .filter(|n| *n > 0 && *n <= fieldcraft_lbm::Limits::MAX_STEPS)
            .ok_or_else(|| EngineError::Params("checkpoint_every must be a whole step count from 1 to 10000000".into()))?,
        None => 0,
    };
    if checkpoint_path.is_none() && (resume || p.get("checkpoint_every").is_some()) {
        return Err(EngineError::Params("resume and checkpoint_every require an explicit checkpoint path".into()));
    }
    if checkpoint_path.is_some() && checkpoint_every == 0 {
        return Err(EngineError::Params("checkpoint requires an explicit checkpoint_every step interval, including on resume".into()));
    }
    let estimate = fluid_estimate(s, p)?;
    if checkpoint_path.is_some() && estimate.memory.backend != fieldcraft_lbm::Choice::Cpu {
        return Err(EngineError::Params("checkpoint/resume currently supports CPU fluid solves only; choose backend: cpu explicitly".into()));
    }
    if health.is_some() && estimate.memory.backend != fieldcraft_lbm::Choice::Cpu {
        return Err(EngineError::invalid("health", "not supported yet on the GPU: solve on the CPU (`backend: \"cpu\"`)"));
    }
    let step = opt::<String>(p, "step")?;
    let (selected_step, domain) = fieldcraft_lbm::fluid_step(&s.model, step.as_deref())?;
    // The characteristic outflow steps on the CPU without checkpoints: refused here, before
    // anything runs, rather than by the solver once it has started.
    if let Some((face, _)) = domain.characteristic_outlet() {
        if checkpoint_path.is_some() {
            return Err(EngineError::Params(format!(
                "not supported yet: a checkpoint of a characteristic outflow (box face {}); solve without `checkpoint`",
                face.name()
            )));
        }
        if estimate.memory.backend != fieldcraft_lbm::Choice::Cpu {
            return Err(EngineError::Params(format!(
                "the characteristic outflow (box face {}) is not supported on the GPU yet: solve on the CPU (`backend: \"cpu\"`)",
                face.name()
            )));
        }
    }
    if opt::<bool>(p, "estimate")? == Some(true) {
        let mut reply = json!({"memory": estimate.to_json()});
        if checkpoint_path.is_some() {
            reply["checkpoint_estimate"] = json!(
                "The final checkpoint run also checks restored flow, retained histories, monitor windows and a 64 KiB streaming buffer against the memory bound after preparing topology; this frame estimate excludes those extra histories/windows."
            );
        }
        return Ok(reply);
    }
    let limits = estimate.limits;
    let backend = estimate.memory.backend;
    let chosen = estimate.backend.clone();
    let planes: Vec<BoxFace> = domain.symmetry_planes().collect();
    let selected_step = selected_step.name.clone();
    let obstacles = obstacles(s, domain)?;
    let thread_count = threads(s, p)?;
    let mut identity = None;
    let mut checkpoint = if let Some(path) = checkpoint_path {
        use fieldcraft_io::roots::Access;
        let path = s.checked_path(&path, Access::Write)?;
        if resume || fieldcraft_io::fs::is_file(std::path::Path::new(&path)) {
            s.checked_path(&path, Access::Read)?;
        }
        let definition = fieldcraft_io::results::definition_hash(&s.model, &selected_step, &s.sources)
            .ok_or_else(|| EngineError::Params("checkpoint step inputs are unavailable".into()))?;
        let mut settings = json!({"backend":"cpu","max_cells":limits.max_cells,
            "max_steps":limits.max_steps,"max_cell_updates":limits.max_cell_updates,"max_frame_bytes":limits.max_frame_bytes});
        // The samples so far are in the checkpoint, so a restart takes them on the same terms, however they were written.
        if let Some(h) = &health {
            settings["health"] = json!(h);
        }
        let settings = serde_json::to_vec(&settings).map_err(|e| EngineError::Params(e.to_string()))?;
        let id = *identity.insert(fieldcraft_io::checkpoint::identity(definition, &settings, &obstacles));
        Some(fieldcraft_io::checkpoint::CpuCheckpoint::new(path.into(), id, checkpoint_every, resume, limits.max_memory)?)
    } else {
        None
    };
    let model = &s.model;
    let asked = rule.is_some();
    let mut ask = || rule.as_mut().and_then(super::solve_stop::StopRule::ask);
    let mut halt = fieldcraft_lbm::solve::Halt::new(&mut ask);
    let (ran_on, solved) = with_threads(thread_count, || {
        use fieldcraft_lbm::solve::{solve_fluid_checkpointed_until, solve_fluid_until, solve_fluid_watched_until};
        let halt = asked.then_some(&mut halt);
        let solved = match (&health, checkpoint.as_mut()) {
            (Some(h), store) => {
                let store = store.map(|c| c as &mut dyn fieldcraft_lbm::checkpoint::Store);
                solve_fluid_watched_until(model, step.as_deref(), &obstacles, &limits, store, halt, h).map(|(r, report)| (r, Some(report)))
            }
            (None, Some(store)) => solve_fluid_checkpointed_until(model, step.as_deref(), &obstacles, &limits, store, halt).map(|r| (r, None)),
            (None, None) => solve_fluid_until(model, step.as_deref(), &obstacles, &limits, backend, halt).map(|r| (r, None)),
        };
        (parallel::current_threads(), solved)
    });
    let (mut r, health) = solved.map_err(|e| match checkpoint.as_ref().filter(|c| c.last_step.is_some()) {
        Some(c) => EngineError::context(format!("last atomic CPU checkpoint: {} at step {}", c.path().display(), c.last_step.unwrap_or(0)), e),
        None => EngineError::from(e),
    })?;
    let mut summary = fluid_summary(&r, s.units());
    if let Some(whole) = whole_model(&summary, &planes) {
        summary["whole_model"] = whole;
    }
    let peak = r.stats.validity.as_ref().and_then(|v| v.peak_mach()).map(|p| p.mach_max);
    summary["max_mach"] = json!(peak);
    summary["mach_basis"] = json!("lattice");
    summary["max_lattice_speed"] = json!(peak.map(|m| m * fieldcraft_lbm::lattice::CS2.sqrt()));
    summary["memory"] = estimate.to_json();
    summary["backend_choice"] = chosen.to_json();
    let observed = observed_backend();
    summary["provenance"] = crate::provenance::solve(
        match backend {
            fieldcraft_lbm::Choice::Cpu => Device::Cpu(ran_on),
            fieldcraft_lbm::Choice::Device => Device::Gpu(observed.as_ref(), &r.stats.backend),
        },
        identity,
    );
    if let Some(h) = halt.halted {
        summary["execution"] = json!("stopped");
        // A steady rule's own report is kept beside it.
        if summary["stop"].is_null() {
            summary["stop"] = json!({});
        }
        summary["stop"]["reason"] = json!("budget");
        summary["stop"]["by"] = json!(h.by);
        summary["stop"]["steps"] = json!(h.step);
        summary["stop"]["planned_steps"] = json!(h.planned);
        summary["stop"]["resumable"] = json!(checkpoint.is_some());
    }
    if let Some(h) = &health {
        summary["health"] = health_json(h, &r.grid);
        if h.stop.is_some() {
            summary["execution"] = json!("diverged");
        }
    }
    if let Some(c) = checkpoint {
        if resume {
            summary["already_complete"] = json!(c.resumed_from == Some(r.stats.steps) && summary["execution"] == "completed");
        }
        summary["checkpoint_every"] = json!(checkpoint_every);
        summary["last_checkpoint"] = json!({"path":c.path(),"step":c.last_step,"kept":true});
        summary["resumed_from"] = json!(c.resumed_from);
        summary["checkpoint_solver_bytes"] = json!(c.checked_solver_bytes);
    }
    if let Some(n) = &chosen.notice {
        summary["notice"] = json!(n);
    }
    // The bounded diagnostics belong to this command reply; the legacy results format
    // does not encode them. Keep stored results identical before and after save/open.
    r.stats.validity = None;
    s.store_result(StepResult::Fluid(Box::new(r)));
    Ok(summary)
}

/// The totals of the whole symmetric model a half (or quarter, or eighth) model with symmetry
/// `planes` stands for, from its reply `summary`: every wall with its mirror images, so each
/// force's component normal to a plane cancels and the others double per plane, as do the
/// heats, the solids' powers and heats and the zones' flows. The planes' own faces are inside the
/// whole model and are left out. `None` without a plane, or when both faces of an axis are
/// planes (the model is then unbounded along it, and has no whole).
fn whole_model(summary: &Value, planes: &[BoxFace]) -> Option<Value> {
    if planes.is_empty() {
        return None;
    }
    let mut axes = [false; 3];
    for p in planes {
        let slot = axes.get_mut(p.axis())?;
        if *slot {
            return None;
        }
        *slot = true;
    }
    let factor = f64::from(1u32 << planes.len());
    let scale = |v: &Value| v.as_f64().map_or(Value::Null, |x| json!(x * factor));
    // A force's components: the normal one cancels against each mirror image; the others add up
    // over all of them (`factor` images in all).
    let mirror = |v: &Value| match v.as_array() {
        Some(c) => Value::Array(c.iter().zip(axes).map(|(x, normal)| if normal { json!(0.0) } else { scale(x) }).collect()),
        None => Value::Null,
    };
    let history = |v: &Value, total: &dyn Fn(&Value) -> Value| json!({"final": total(&v["final"]), "mean": total(&v["mean"])});
    let on_plane = |f: &Value| f["body"].is_null() && planes.iter().any(|p| f["name"] == p.name());
    let list = |key: &str| summary[key].as_array().into_iter().flatten().filter(|f| !on_plane(f));
    let wall = |f: &Value, total: &dyn Fn(&Value) -> Value| {
        let mut w = history(f, total);
        w["name"] = f["name"].clone();
        w["body"] = f["body"].clone();
        w
    };
    let forces: Vec<Value> = list("forces").map(|f| wall(f, &mirror)).collect();
    let heat: Vec<Value> = list("heat").map(|h| wall(h, &scale)).collect();
    let solids: Vec<Value> = list("solids")
        .map(|c| json!({"body": c["body"], "power": scale(&c["power"]), "heat_to_fluid": history(&c["heat_to_fluid"], &scale)}))
        .collect();
    let zones: Vec<Value> = list("zones").map(|z| json!({"name": z["name"], "flow": history(&z["flow"], &scale)})).collect();
    Some(json!({
        "planes": planes.iter().map(|p| p.name()).collect::<Vec<_>>(),
        "factor": factor,
        "note": format!("totals of the whole symmetric model, {factor} times this one about its symmetry planes: forces, heat, solids' power and heat, zones' flow; each entry is the named wall, solid or zone together with its mirror images (a wall opposite a plane and its image are two walls of the whole model), and a force's component normal to a plane cancels between them; a solid or zone that reaches a plane is part of one body or zone continued across it, so its power or curve was entered for that whole body or zone and this model holds its `power_share` or `share`"),
        "forces": forces,
        "heat": heat,
        "solids": solids,
        "zones": zones,
    }))
}

/// The reply of a fluid solve, in SI but for the steady monitors' history, which is in `display`
/// (its quantities follow the monitors, so the reply table cannot name them).
fn fluid_summary(r: &FluidResult, display: &DisplaySystem) -> Value {
    let speed = |v: &[f32; 3]| (f64::from(v[0]).powi(2) + f64::from(v[1]).powi(2) + f64::from(v[2]).powi(2)).sqrt();
    let last = r.frames.last();
    // The largest speed of every frame: `max_speed` is the largest of all (the start-up often
    // passes the final state), `final_max_speed` the last frame's.
    // Over interior fluid cells: the open-boundary layers are excluded because a wake reaching a
    // uniform pressure outlet distorts the last layer (#590).
    let frame_max: Vec<f64> = r
        .frames
        .iter()
        .map(|f| f.velocity.iter().enumerate().filter(|(k, _)| !r.in_open_layer(*k)).map(|(_, v)| speed(v)).fold(0.0, f64::max))
        .collect();
    let (peak_frame, max_speed) = frame_max.iter().copied().enumerate().fold((0, 0.0), |best, (k, v)| if v > best.1 { (k, v) } else { best });
    // The mean over the last quarter of the history smooths the acoustic noise of the
    // weakly compressible scheme. Its samples weigh the same, so they are the evenly spaced ones.
    let even = r.even_samples();
    let tail = even.saturating_sub(even.div_ceil(4).max(1))..even;
    let forces: Vec<Value> = r
        .forces
        .iter()
        .filter(|f| f.force.iter().any(|v| *v != [0.0; 3]))
        .map(|f| {
            let recent = f.force.get(tail.clone()).unwrap_or_default();
            let n = recent.len().max(1) as f64;
            let mean = [0, 1, 2].map(|a| recent.iter().map(|v| v[a]).sum::<f64>() / n);
            json!({"name": f.name, "body": f.body, "final": f.force.last(), "mean": mean})
        })
        .collect();
    let tail_mean = |v: &[f64]| {
        let recent = v.get(tail.clone()).unwrap_or_default();
        recent.iter().sum::<f64>() / recent.len().max(1) as f64
    };
    let (m0, m1) = (r.frames.first().map_or(0.0, |f| f.mass), last.map_or(0.0, |f| f.mass));
    let heat: Vec<Value> = r
        .heat
        .iter()
        .filter(|h| h.power.iter().any(|v| *v != 0.0))
        .map(|h| json!({"name": h.name, "body": h.body, "final": h.power.last(), "mean": tail_mean(&h.power)}))
        .collect();
    let zones: Vec<Value> = r
        .zones
        .iter()
        .map(|z| {
            let mut v = json!({
                "name": z.name,
                "kind": if z.actuator_disk { "actuator_disk" } else if z.fan { "fan" } else { "porous" },
                "flow": {"final": z.flow.last(), "mean": tail_mean(&z.flow)},
            });
            // A zone that reaches a symmetry plane is part of one zone of the whole model.
            if z.share < 1.0 {
                v["share"] = json!(z.share);
            }
            if z.fan || z.actuator_disk {
                v["pressure_rise"] = json!({"final": z.fan_rise.last(), "mean": tail_mean(&z.fan_rise)});
                v["measured_pressure_rise"] = json!({"final": z.pressure.last(), "mean": tail_mean(&z.pressure)});
            } else {
                v["pressure_drop"] = json!({"final": z.pressure.last(), "mean": tail_mean(&z.pressure)});
            }
            v
        })
        .collect();
    // Each conducting solid: its temperatures at the end, its power, the heat its faces give
    // the fluid (the sum over them of minus the heat into the wall), and its peak against its
    // limit.
    let checks = r.components();
    let solids: Vec<Value> = r
        .solids
        .iter()
        .zip(&checks)
        .map(|(sr, check)| {
            let field = last.map(|f| r.temperatures(f)).unwrap_or_default();
            let temps: Vec<f64> =
                if field.is_empty() { Vec::new() } else { sr.cells.iter().map(|c| field.get(*c as usize).copied().unwrap_or(f64::NAN)).collect() };
            let mut given = vec![0.0; r.history_times.len()];
            for h in r.heat.iter().filter(|h| h.body.as_deref() == Some(sr.body.as_str())) {
                for (g, p) in given.iter_mut().zip(&h.power) {
                    *g -= p;
                }
            }
            let mut v = json!({
                "body": sr.body,
                "cells": sr.cells.len(),
                "power": sr.power,
                "heat_to_fluid": {"final": given.last(), "mean": tail_mean(&given)},
            });
            if let Some(((_, lo), (_, hi))) = crate::results::range(&sr.cells, &temps) {
                v["temperature"] = json!({"min": lo, "max": hi, "mean": temps.iter().sum::<f64>() / temps.len() as f64});
            }
            // A solid that reaches a symmetry plane is part of one body, whose power was entered.
            if sr.power_share < 1.0 {
                v["power_share"] = json!(sr.power_share);
            }
            if sr.capacity_scale != 1.0 {
                v["capacity_scale"] = json!(sr.capacity_scale);
            }
            if !sr.radiated.is_empty() {
                v["radiated"] = json!({"final": sr.radiated.last(), "mean": tail_mean(&sr.radiated)});
            }
            if let Some(p) = check.peak {
                v["peak"] = json!(p.temperature);
                v["peak_time"] = json!(p.time);
            }
            v["limit"] = json!(check.limit);
            v["margin"] = json!(check.margin);
            v["ok"] = json!(check.ok);
            v
        })
        .collect();
    let temperature = last.filter(|f| !f.temperature.is_empty()).map(|f| {
        let fluid = r.temperatures(f).into_iter().zip(&r.solid).filter(|(_, solid)| !**solid).map(|(t, _)| t);
        let (lo, hi) = fluid.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| (lo.min(t), hi.max(t)));
        json!({"min": lo, "max": hi})
    });
    let mut v = json!({
        "step": r.step,
        "backend": r.stats.backend,
        "execution": if r.steady.as_ref().is_some_and(|s| s.reason == fieldcraft_lbm::StopReason::Diverged) { "diverged" } else { "completed" },
        "cells": r.stats.cells,
        "fluid_cells": r.stats.fluid_cells,
        "steps": r.stats.steps,
        "time_step": r.stats.time_step,
        "end_time": r.stats.end_time,
        "tau": r.stats.tau_plus,
        "tau_minus": r.stats.tau_minus,
        "magic": r.stats.magic,
        "collision": r.stats.collision.name(),
        "wall_links": r.stats.wall_links.map(|w| json!({
            "interpolated": w.interpolated,
            "halfway_no_second_node": w.no_second_node,
            "halfway_no_crossing": w.no_crossing,
            "quadratic": w.quadratic,
            "linear_moving_wall": w.linear_moving_wall,
            "linear_too_few_nodes": w.linear_too_few_nodes,
        })),
        "eddy_viscosity_ratio": r.stats.eddy_viscosity_ratio,
        "velocity_scale": r.stats.velocity,
        "lattice_velocity": r.stats.lattice_velocity,
        "mach": r.stats.mach,
        "validity": r.stats.validity,
        "frames": r.frames.iter().map(|f| f.time).collect::<Vec<_>>(),
        "max_speed": max_speed,
        "max_speed_time": r.frames.get(peak_frame).map_or(0.0, |f| f.time),
        "final_max_speed": frame_max.last().copied().unwrap_or(0.0),
        "mass": {"first": m0, "last": m1, "relative_change": if m0 != 0.0 { (m1 - m0) / m0 } else { 0.0 }},
        "forces": forces,
        "tau_thermal": r.stats.tau_thermal,
        "temperature": temperature,
        "frozen": r.stats.frozen,
        "free_surface": r.stats.free_surface.map(|fs| json!({
            "initial_mass": fs.initial_mass,
            "mass": fs.mass,
            "injected": fs.injected,
            "mass_error": fs.mass_error,
            "fill": fs.fill,
            "liquid_cells": fs.liquid_cells,
            "interface_cells": fs.interface_cells,
            "gas_cells": fs.gas_cells,
            "filled": fs.filled,
            "emptied": fs.emptied,
        })),
        "heat": heat,
        "baffles": r.baffles,
        "solids": solids,
        "components_ok": r.components_ok(),
        "stop": r.steady.as_ref().map(|s| steady_summary(s, &r.stats, display)),
        "zones": zones,
        "ports": r.frames.len().checked_sub(1).map(|frame| crate::results::fluid_ports(r, frame, display)),
        "warnings": r.warnings,
    });
    // A shear-dependent fluid: `tau` is the reference τ⁺ (the characteristic one held within
    // the range), each cell relaxing with its own.
    if let Some(t) = r.stats.shear_dependent_tau {
        v["tau_characteristic"] = json!(t.characteristic);
        v["tau_range"] = json!(t.range);
    }
    v
}

/// The quantity of a steady-state monitor's values, by its name in the report (`velocity`,
/// `temperature`, `mass_flow x_max`, `force …`, `heat …`, `mean_temperature`): residuals are the
/// root mean square of the field (a temperature's of its change, so a difference).
fn monitor_quantity(name: &str) -> Option<Quantity> {
    let kind = name.split_whitespace().next().unwrap_or_default();
    Some(match kind {
        "velocity" => Quantity::Velocity,
        "temperature" => Quantity::TemperatureDifference,
        "mass_flow" => Quantity::MassFlow,
        "force" => Quantity::Force,
        "heat" => Quantity::Power,
        "mean_temperature" => Quantity::Temperature,
        _ => return None,
    })
}

/// The quantity of a spread of `q`'s values (a root mean square about their mean): a difference,
/// which for a temperature takes no offset of its scale.
fn spread_quantity(q: Quantity) -> Quantity {
    match q {
        Quantity::Temperature => Quantity::TemperatureDifference,
        q => q,
    }
}

/// Why a run to steady state stopped, when, its monitor history and, with averaging, each
/// quantity's statistics, in `display`.
fn steady_summary(s: &fieldcraft_lbm::SteadyReport, stats: &fieldcraft_lbm::FluidStats, display: &DisplaySystem) -> Value {
    let quantities: Vec<Option<Quantity>> = s.quantities.iter().map(|q| monitor_quantity(q)).collect();
    let in_display = |q: Option<Quantity>, v: &[f64]| {
        let shown: Vec<f64> = match q {
            Some(q) => v.iter().map(|x| crate::results::shown(q, *x, display)).collect(),
            None => v.to_vec(),
        };
        if let [x] = shown.as_slice() { json!(x) } else { json!(shown) }
    };
    let value = |k: usize, v: &Vec<f64>| in_display(quantities.get(k).copied().flatten(), v);
    let history: Vec<Value> = s
        .samples
        .iter()
        .map(|m| {
            // (The time converts with the reply, `units::REPLIES`.)
            json!({"step": m.step, "time": m.time,
                "values": m.values.iter().enumerate().map(|(k, v)| value(k, v)).collect::<Vec<_>>(), "changes": m.changes})
        })
        .collect();
    let units: serde_json::Map<String, Value> =
        s.quantities.iter().zip(&quantities).filter_map(|(n, q)| Some((n.clone(), json!(crate::results::unit_of((*q)?, display)?)))).collect();
    // In the order of `quantities`; the mean and extremes in the quantity's unit, the root mean
    // square in its difference's (`rms_unit`: a mean temperature's in K or °F, never shifted).
    let averages: Vec<Value> = s
        .averages
        .iter()
        .zip(s.quantities.iter().zip(&quantities))
        .map(|(a, (name, q))| {
            let spread = q.map(spread_quantity);
            // (The start converts with the reply, `units::REPLIES`.)
            let mut v = json!({"quantity": name, "from": a.from, "samples": a.samples,
                "mean": in_display(*q, &a.mean), "rms": in_display(spread, &a.rms), "min": in_display(*q, &a.min), "max": in_display(*q, &a.max)});
            if let Some(unit) = q.and_then(|q| crate::results::unit_of(q, display)) {
                v["unit"] = json!(unit);
            }
            if let Some(unit) = spread.and_then(|q| crate::results::unit_of(q, display)) {
                v["rms_unit"] = json!(unit);
            }
            v
        })
        .collect();
    json!({
        "reason": s.reason.name(),
        "steps": stats.steps,
        "time": stats.end_time,
        "tolerance": s.tolerance,
        "window": s.window,
        "quantities": s.quantities,
        "message": s.message,
        "history": history,
        "units": units,
        "averages": averages,
    })
}

fn probe_fluid(model: &fieldcraft_model::Model, r: &FluidResult, p: &Value) -> Result<Value> {
    if let Some(names) = opt::<Vec<String>>(p, "forces")? {
        if names.len() > MAX_PROBE_FORCES {
            return Err(EngineError::Params(format!("`forces` lists at most {MAX_PROBE_FORCES} walls")));
        }
        let out: Vec<Value> = names
            .iter()
            .map(|n| {
                let f =
                    r.forces.iter().find(|f| &f.name == n || f.body.as_ref().is_some_and(|b| format!("{b}/{}", f.name) == *n)).ok_or_else(|| {
                        EngineError::Params(format!("no wall `{n}` (box faces x_min … z_max, or obstacle faces by name or body/name)"))
                    })?;
                Ok(json!({"name": f.name, "body": f.body, "force": f.force}))
            })
            .collect::<Result<_>>()?;
        return Ok(json!({"step": r.step, "times": r.history_times, "forces": out}));
    }
    if let Some(names) = opt::<Vec<String>>(p, "heat")? {
        if names.len() > MAX_PROBE_FORCES {
            return Err(EngineError::Params(format!("`heat` lists at most {MAX_PROBE_FORCES} walls")));
        }
        if r.heat.is_empty() {
            return Err(EngineError::Params(format!("step `{}` carries no heat: give its domain `thermal` settings", r.step)));
        }
        let out: Vec<Value> = names
            .iter()
            .map(|n| {
                let h =
                    r.heat.iter().find(|h| &h.name == n || h.body.as_ref().is_some_and(|b| format!("{b}/{}", h.name) == *n)).ok_or_else(|| {
                        EngineError::Params(format!("no wall `{n}` (box faces x_min … z_max, or obstacle faces by name or body/name)"))
                    })?;
                Ok(json!({"name": h.name, "body": h.body, "power": h.power}))
            })
            .collect::<Result<_>>()?;
        return Ok(json!({"step": r.step, "times": r.history_times, "heat": out}));
    }
    if let Some(front) = p.get("front") {
        return probe_front(r, front);
    }
    let frame = match opt::<usize>(p, "frame")? {
        Some(k) if k < r.frames.len() => k,
        Some(_) => return Err(EngineError::Params(format!("`frame` must be from 0 to {}", r.frames.len().saturating_sub(1)))),
        None => r.frames.len().saturating_sub(1),
    };
    let time = r.frames.get(frame).map(|f| f.time);
    if let Some(depth) = p.get("depth") {
        return probe_depth(r, frame, time, depth);
    }
    if let Some(line) = p.get("line") {
        return probe_line(model, r, frame, time, line);
    }
    let pts = points(p, "points", MAX_PROBE)?;
    let out: Vec<Value> = pts
        .iter()
        .map(|&pt| match r.probe(frame, pt) {
            Some((cell, velocity, pressure, temperature)) => {
                let mut v = json!({"point": pt, "cell": cell, "solid": r.solid.get(cell), "velocity": velocity, "pressure": pressure});
                if let (Some(t), Some(obj)) = (temperature, v.as_object_mut()) {
                    obj.insert("temperature".into(), json!(t));
                }
                let density = r.frames.get(frame).and_then(|f| f.density.get(cell));
                if let (Some(rho), Some(obj)) = (density, v.as_object_mut()) {
                    obj.insert("density".into(), json!(rho));
                }
                v
            }
            None => json!({"point": pt, "cell": null}),
        })
        .collect();
    Ok(json!({"step": r.step, "frame": frame, "time": time, "points": out}))
}

/// A free surface's liquid depth in a frame: `{"depth": {"axis": "z", "at": [[x, y, z], …]}}`
/// gives, per point, the liquid in the column of cells through it along the axis, the fill levels
/// summed times the spacing (a wave gauge, the height of a collapsing column at its wall).
fn probe_depth(r: &FluidResult, frame: usize, time: Option<f64>, depth: &Value) -> Result<Value> {
    let f = r
        .frames
        .get(frame)
        .filter(|f| !f.fill.is_empty())
        .ok_or_else(|| EngineError::Params(format!("step `{}` has no free surface: give its domain `free_surface` settings", r.step)))?;
    let axis = match opt::<String>(depth, "axis")?.as_deref() {
        None | Some("z") => 2,
        Some("x") => 0,
        Some("y") => 1,
        Some(other) => return Err(EngineError::invalid("axis", format!("`{other}` is not x, y or z"))),
    };
    let at = points(depth, "at", MAX_PROBE)?;
    let h = r.grid.spacing;
    let depths: Vec<Value> = at
        .iter()
        .map(|p| {
            // the column through the point: its cell along the other two axes, every cell along this one
            let Some(cell) = r.grid.cell_at(*p) else { return json!({"at": p, "depth": null}) };
            let mut ijk = r.grid.coords(cell);
            let sum: f64 = (0..r.grid.cells[axis])
                .map(|k| {
                    ijk[axis] = k;
                    f.fill.get(r.grid.index(ijk)).map_or(0.0, |e| f64::from(*e))
                })
                .sum();
            json!({"at": p, "depth": sum * h})
        })
        .collect();
    let axis_name = ["x", "y", "z"].get(axis).copied().unwrap_or("z");
    Ok(json!({"step": r.step, "frame": frame, "time": time, "axis": axis_name, "depths": depths}))
}

/// A free surface's liquid front over time: `{"front": {"axis": "x", "end": "max", "at": [[x, y,
/// z], …]}}` gives the liquid's extent along the axis at every history time (the `max` or `min`
/// face of the cells at least half full) and, per point, when the extent first reached the point's
/// coordinate along the axis (between two samples by linear interpolation; null when it never did).
fn probe_front(r: &FluidResult, front: &Value) -> Result<Value> {
    let Some(history) = &r.surface else {
        return Err(EngineError::Params(format!("step `{}` has no free surface: give its domain `free_surface` settings", r.step)));
    };
    let axis = match opt::<String>(front, "axis")?.as_deref() {
        None | Some("x") => 0,
        Some("y") => 1,
        Some("z") => 2,
        Some(other) => return Err(EngineError::invalid("axis", format!("`{other}` is not x, y or z"))),
    };
    let upper = match opt::<String>(front, "end")?.as_deref() {
        None | Some("max") => true,
        Some("min") => false,
        Some(other) => return Err(EngineError::invalid("end", format!("`{other}` is not max or min"))),
    };
    let extent: Vec<f64> = (if upper { &history.max } else { &history.min }).iter().map(|e| e[axis]).collect();
    let at = if front.get("at").is_some() { points(front, "at", MAX_PROBE)? } else { Vec::new() };
    let arrivals: Vec<Value> = at
        .iter()
        .map(|p| {
            let target = p[axis];
            // The first sample at the coordinate, or the first pair of samples it lies between (a
            // front coming or a top going).
            let time = extent.iter().zip(&r.history_times).enumerate().find_map(|(i, (e, t))| {
                if *e == target {
                    return Some(*t);
                }
                let (e0, t0) = (extent.get(i.checked_sub(1)?).copied()?, r.history_times.get(i - 1).copied()?);
                ((e0 - target) * (e - target) < 0.0).then(|| t0 + (t - t0) * (target - e0) / (e - e0))
            });
            json!({"at": p, "time": time})
        })
        .collect();
    let axis_name = ["x", "y", "z"].get(axis).copied().unwrap_or("x");
    let end = if upper { "max" } else { "min" };
    Ok(
        json!({"step": r.step, "axis": axis_name, "end": end, "times": r.history_times, "extent": extent, "volume": history.volume, "arrivals": arrivals}),
    )
}

/// A fluid step's field along a line (`flow::line`): `{"line": {"from", "to", "count", "field",
/// "face"}}`.
fn probe_line(model: &fieldcraft_model::Model, r: &FluidResult, frame: usize, time: Option<f64>, line: &Value) -> Result<Value> {
    use crate::flow::line::{self, LineField};
    let ends = |key: &str| -> Result<[f64; 3]> {
        line.get(key).and_then(super::xyz_value).ok_or_else(|| EngineError::invalid("line", format!("needs `{key}`: [x, y, z]")))
    };
    let (from, to) = (ends("from")?, ends("to")?);
    let count = match opt::<u64>(line, "count")? {
        // One point per cell spacing along the line, both ends included; a line too long for
        // that (or not a finite length) gets a count `line::points` refuses.
        None => {
            let n = (fieldcraft_render::Vec3::from(from).dist(fieldcraft_render::Vec3::from(to)) / r.grid.spacing).round() + 1.0;
            if n.is_finite() && n <= line::MAX_POINTS as f64 { n as usize } else { usize::MAX }
        }
        Some(n) => usize::try_from(n).unwrap_or(usize::MAX),
    };
    let points = line::points(from, to, count)?;
    let field: LineField = opt(line, "field")?.ok_or_else(|| EngineError::param("field", ProblemKind::Required))?;
    let profile = match field {
        LineField::WallHeatFlux => {
            let face = opt(line, "face")?.ok_or_else(|| EngineError::param("face", ProblemKind::Required))?;
            line::wall_heat_flux(r, frame, &line::Wall::of(model, r, face)?, points)?
        }
        _ => line::profile(r, frame, field, points)?,
    };
    let key = field.key();
    let extreme = |e: Option<line::Extreme>| e.map_or(Value::Null, |e| json!({key: e.value, "xyz": e.point}));
    Ok(json!({"step": r.step, "frame": frame, "time": time, "line": {
        "field": line.get("field"), "xyz": profile.points, key: profile.values, "max": extreme(profile.max), "min": extreme(profile.min),
    }}))
}

/// The nodes a structural probe reads: `nodes`, a node `set`, or the nodes nearest the points `at` (with where each was found).
/// An explicit step may name none (only `elements`).
#[allow(clippy::type_complexity)]
fn probe_targets(model: &fieldcraft_model::Model, result: &StepResult, p: &Value) -> Result<(Vec<u32>, Option<Vec<(u32, [f64; 3], f64)>>)> {
    match (p.get("nodes"), p.get("at")) {
        (Some(_), None) => Ok((labels(p, "nodes", MAX_PROBE)?, None)),
        (None, None) if p.get("set").is_some() => {
            let name = opt::<String>(p, "set")?.unwrap_or_default();
            let set = model.resolve_set(&name)?;
            if set.nodes.len() > MAX_PROBE {
                return Err(EngineError::Params(format!("set `{name}` has {} nodes; a probe takes at most {MAX_PROBE}", set.nodes.len())));
            }
            Ok((set.nodes, None))
        }
        (None, Some(_)) => {
            let at = points(p, "at", MAX_PROBE)?;
            let found = nearest_nodes(model, result.nodes(), &at)?;
            Ok((found.iter().map(|(l, _, _)| *l).collect(), Some(found)))
        }
        (None, None) if matches!(result, StepResult::Explicit(_)) || p.get("elements").is_some() => Ok((Vec::new(), None)),
        _ => Err(EngineError::Params("give one of `nodes`, `at` or `set`".into())),
    }
}

pub(crate) fn probe(s: &mut Session, p: &Value) -> Result<Value> {
    let step = opt::<String>(p, "step")?.ok_or_else(|| EngineError::param("step", ProblemKind::Required))?;
    let result = s.result(&step).ok_or_else(|| {
        EngineError::Params(if s.latest_result(&step).is_some() {
            format!("the result of step `{step}` is stale (the model changed since it was solved); solve it again")
        } else {
            format!("step `{step}` has no result; solve it first")
        })
    })?;
    if let crate::results::Kind::Driven(_) = result.kind() {
        return Err(crate::results::no_nodal_field(&step));
    }
    let mut located = None;
    let mut out = match result.as_ref() {
        StepResult::Fluid(r) => probe_fluid(&s.model, r, p)?,
        StepResult::Grid(grid) => probe_grid(grid, &step, p)?,
        StepResult::FluidFv(r) => {
            // `points`, or the mesh nodes a click picks (`nodes`): the cell nearest each.
            let at = match (p.get("points"), p.get("nodes")) {
                (Some(_), Some(_)) => return Err(EngineError::Params("give `points` or `nodes`, not both".into())),
                (None, Some(_)) => labels(p, "nodes", MAX_PROBE)?
                    .into_iter()
                    .map(|l| s.model.node(l).map(|n| n.xyz).ok_or_else(|| EngineError::Params(format!("node {l} does not exist"))))
                    .collect::<Result<Vec<_>>>()?,
                _ => points(p, "points", MAX_PROBE)?,
            };
            let frame = opt::<usize>(p, "frame")?;
            crate::fv::fields::probe(&s.model, r, &at, crate::results::Pick { mode: 1, frame })?
        }
        StepResult::Explicit(r) => {
            let nodes;
            (nodes, located) = probe_targets(&s.model, result, p)?;
            let elements = if p.get("elements").is_some() { labels(p, "elements", MAX_PROBE)? } else { Vec::new() };
            probe_frame(r, &step, &nodes, &elements, p)?
        }
        StepResult::Implicit(r) => {
            let nodes;
            (nodes, located) = probe_targets(&s.model, result, p)?;
            probe_implicit(&s.model, r, &step, &nodes, p)?
        }
    };
    // The largest von Mises stress among the probed nodes (static results).
    let peak = out.get("nodes").and_then(Value::as_array).and_then(|entries| {
        entries
            .iter()
            .filter_map(|e| Some((e.get("node")?.as_u64()?, e.get("von_mises")?.as_f64()?)))
            .fold(None, |best: Option<(u64, f64)>, (n, v)| if best.is_none_or(|b| v > b.1) { Some((n, v)) } else { best })
    });
    if let (Some((node, value)), Some(obj)) = (peak, out.as_object_mut()) {
        obj.insert("max_von_mises".into(), json!({"node": node, "value": value}));
    }
    // A linear static step with a fatigue assessment: each node's fatigue too.
    if let StepResult::Implicit(ImplicitResult::Static(_)) = result.as_ref()
        && s.model.fatigue(&step).is_some()
    {
        super::fatigue::add_to_probe(&s.model, result, &mut out);
    }
    if let (Some(found), Some(entries)) = (located, out.get_mut("nodes").and_then(Value::as_array_mut)) {
        for (entry, (_, xyz, distance)) in entries.iter_mut().zip(found) {
            if let Some(obj) = entry.as_object_mut() {
                obj.insert("xyz".into(), json!(xyz));
                obj.insert("distance".into(), json!(distance));
            }
        }
    }
    let display = s.units().clone();
    show_probe(&mut out, result, &display);
    Ok(out)
}

/// What a value of a probe reply is, by its key: a quantity per entry of a vector (its index,
/// of `len`), or a scale (a mode shape's), or nothing (a label, a code, a strain).
fn probe_quantity(r: &StepResult, display: &fieldcraft_model::DisplaySystem, key: &str, len: usize, index: usize) -> Option<crate::units::Show> {
    use crate::units::Show;
    use fieldcraft_model::units::Quantity as Q;
    if let Some(source) = r.published()
        && let Some(field) = source.fields().iter().find(|f| f.probe_key == key)
    {
        return Some(Show::Quantity(field.unit));
    }
    let heat = matches!(r.kind(), crate::results::Kind::Heat(_));
    let (translation, rotation) = crate::results::mode_scale(r, display);
    let q = match key {
        // A natural mode, mass-normalised: translations (and a reference point's rotations).
        "shape" => return Some(Show::Factor(if index < 3 { translation } else { rotation })),
        // A harmonic step's frequency, and its response's phases (radians).
        "frequency" => Q::Frequency,
        "phase" | "rotation_imag" => Q::Angle,
        "displacement_imag" | "amplitude" if len == 6 && index >= 3 => Q::Angle,
        "displacement_imag" | "amplitude" => Q::Length,
        "rotation" if r.kind().modal().is_some() => return Some(Show::Factor(rotation)),
        "displacement" if len == 6 && index >= 3 => Q::Angle,
        "displacement" | "xyz" | "distance" | "gap" | "slip" | "point" | "at" | "max_penetration" => Q::Length,
        "rotation" => Q::Angle,
        "reaction" if len == 6 && index >= 3 => Q::Moment,
        "reaction" | "force" | "final" | "mean" if !heat => Q::Force,
        "reaction_moment" => Q::Moment,
        "stress"
        | "principal"
        | "von_mises"
        | "pressure"
        | "shear"
        | "nodal"
        | "bottom"
        | "middle"
        | "top"
        | "value"
        | "stress_amplitude"
        | "mean_stress"
        | "equivalent_amplitude" => Q::Pressure,
        // A pipe's wall stresses.
        "radial" | "hoop" | "axial" => Q::Pressure,
        // Shell section forces N_x, N_y, N_xy, M_x, M_y, M_xy, Q_x, Q_y, per unit length.
        "forces" if len == 8 => {
            if (3..6).contains(&index) {
                Q::Force
            } else {
                Q::ForcePerLength
            }
        }
        // Beam end forces: N, V2, V3, T, M2, M3.
        "ends" => {
            if index < 3 {
                Q::Force
            } else {
                Q::Moment
            }
        }
        "temperature" => Q::Temperature,
        "density" => Q::Density,
        "heat_flux" => Q::HeatFlux,
        "velocity" | "speed" => Q::Velocity,
        "angular_velocity" => Q::AngularVelocity,
        "vorticity" => Q::StrainRate,
        "extent" | "depth" => Q::Length,
        "volume" => Q::Volume,
        "time" | "times" => Q::Time,
        "power" => Q::Power,
        _ => return None,
    };
    Some(Show::Quantity(q))
}

/// A probe reply (SI) as `display` shows it, with `units`: the unit of each key that has one.
fn show_probe(out: &mut Value, r: &StepResult, display: &fieldcraft_model::DisplaySystem) {
    let mut units = serde_json::Map::new();
    crate::units::show_by_key(out, display, &|key, len, index| probe_quantity(r, display, key, len, index), &mut units);
    // A beam end holds forces then moments: both units, not the first's.
    if let Some(unit) = units.get_mut("ends") {
        use fieldcraft_model::units::Quantity as Q;
        *unit = json!(format!("{} (N, V_y, V_z), {} (T, M_y, M_z)", display.symbol(Q::Force), display.symbol(Q::Moment)));
    }
    // A shell's section forces hold forces per length then moments per length (force units).
    if let Some(unit) = units.get_mut("forces") {
        use fieldcraft_model::units::Quantity as Q;
        if *unit == json!(display.symbol(Q::ForcePerLength)) {
            *unit = json!(format!("{} (N_x, N_y, N_xy, Q_x, Q_y), {} (M_x, M_y, M_xy)", display.symbol(Q::ForcePerLength), display.symbol(Q::Force)));
        }
    }
    if let Some(o) = out.as_object_mut() {
        o.insert("units".into(), Value::Object(units));
    }
}

/// [`probe`] of a grid solve's result, at the sampled points: those nearest the points of `at`
/// (each with where it is, how far and on which face), or those of `nodes` (labels the result
/// gave, such as a contour's extremes). A point in no cell that holds material has no values.
fn probe_grid(grid: &crate::results::GridResult, step: &str, p: &Value) -> Result<Value> {
    let r = &grid.result;
    if p.get("set").is_some() || p.get("elements").is_some() {
        return Err(EngineError::Params(format!(
            "step `{step}` was solved on a grid, with no mesh: probe its result `at` points, or at the `nodes` its replies name"
        )));
    }
    let point = |i: usize| grid.display.nodes.get(i).map_or((0, [f64::NAN; 3]), |n| (n.label, [n.p.x, n.p.y, n.p.z]));
    let found: Vec<(u32, [f64; 3], Option<f64>)> = match (p.get("nodes"), p.get("at")) {
        (Some(_), None) => super::labels_to(p, "nodes", MAX_PROBE, u32::MAX)?
            .into_iter()
            .map(|label| {
                let i = grid.index(label).ok_or_else(|| {
                    EngineError::Params(format!("step `{step}` was solved on a grid: {label} is no point its result is sampled at"))
                })?;
                Ok((label, point(i).1, None))
            })
            .collect::<Result<_>>()?,
        (None, Some(_)) => {
            let at = points(p, "at", MAX_PROBE)?;
            nearest(grid.display.nodes.len(), point, &at)?.into_iter().map(|(label, xyz, distance)| (label, xyz, Some(distance))).collect()
        }
        _ => return Err(EngineError::Params("give one of `nodes` or `at`".into())),
    };
    let entries: Vec<Value> = found
        .iter()
        .map(|(label, xyz, distance)| {
            let i = grid.index(*label);
            let stress = i.and_then(|i| r.stress.get(i)).filter(|t| t.iter().all(|v| v.is_finite()));
            let mut entry = json!({
                "node": label,
                "body": grid.body_of(*label),
                "face": grid.face_of(*label).map(|f| f.name.as_str()),
                "xyz": xyz,
                "displacement": i.and_then(|i| r.displacement.get(i)).filter(|u| u.iter().all(|v| v.is_finite())),
                "stress": stress,
                "principal": stress.map(fieldcraft_fem::principal),
                "von_mises": i.and_then(|i| r.von_mises.get(i)).filter(|v| v.is_finite()),
            });
            if let Some(distance) = distance {
                entry["distance"] = json!(distance);
            }
            entry
        })
        .collect();
    let mut out = json!({"step": step, "nodes": entries});
    add_peak(&mut out);
    Ok(out)
}

/// The largest von Mises stress among a probe's entries, as its `max_von_mises`.
fn add_peak(out: &mut Value) {
    let peak = out.get("nodes").and_then(Value::as_array).and_then(|entries| {
        entries
            .iter()
            .filter_map(|e| Some((e.get("node")?.as_u64()?, e.get("von_mises")?.as_f64()?)))
            .fold(None, |best: Option<(u64, f64)>, (n, v)| if best.is_none_or(|b| v > b.1) { Some((n, v)) } else { best })
    });
    if let (Some((node, value)), Some(obj)) = (peak, out.as_object_mut()) {
        obj.insert("max_von_mises".into(), json!({"node": node, "value": value}));
    }
}

/// Of the `count` candidates (`candidate(i)`: its label and where it is), the one nearest each
/// point of `at` (the first of those equally near), where it is and how far. The points are
/// searched by the threads, each on its own.
fn nearest(count: usize, candidate: impl Fn(usize) -> (u32, [f64; 3]) + Sync + Send, at: &[[f64; 3]]) -> Result<Vec<(u32, [f64; 3], f64)>> {
    let found = fieldcraft_parallel::map(at.len(), |k| {
        let p = at.get(k)?;
        let squared = |x: [f64; 3]| (x[0] - p[0]).powi(2) + (x[1] - p[1]).powi(2) + (x[2] - p[2]).powi(2);
        let (label, x, d) = (0..count).map(&candidate).map(|(l, x)| (l, x, squared(x))).min_by(|a, b| a.2.total_cmp(&b.2))?;
        Some((label, x, d.sqrt()))
    });
    found.into_iter().map(|f| f.ok_or_else(|| EngineError::Params("the result has no nodes to probe".into()))).collect()
}

/// The node with a result nearest to each point (lowest label on a tie), where it is and how far.
fn nearest_nodes(model: &fieldcraft_model::Model, with_result: &[u32], at: &[[f64; 3]]) -> Result<Vec<(u32, [f64; 3], f64)>> {
    let candidates: Vec<(u32, [f64; 3])> = with_result.iter().filter_map(|&l| Some((l, model.node(l)?.xyz))).collect();
    nearest(candidates.len(), |i| candidates.get(i).copied().unwrap_or((0, [f64::NAN; 3])), at)
}

/// The modes and coupled reference points of a frequency or buckling result (none for another).
fn modal_parts(r: &ImplicitResult) -> (&[fieldcraft_solver::Mode], &[(String, u32)]) {
    match r {
        ImplicitResult::Frequency(f) => (&f.modes, &f.reference_points),
        ImplicitResult::Buckling(b) => (&b.modes, &b.reference_points),
        ImplicitResult::Static(_)
        | ImplicitResult::Heat(_)
        | ImplicitResult::Cavity(_)
        | ImplicitResult::Harmonic(_)
        | ImplicitResult::Magnetostatic(_)
        | ImplicitResult::Driven(_) => (&[], &[]),
    }
}

/// Read each published quantity once per probe. The same reader supplies
/// scalar contours, raw vectors and recovered data at the selected state.
fn published_nodes(model: &Model, result: &ImplicitResult, nodes: &[u32], frame: Option<usize>) -> Result<Vec<Value>> {
    use fieldcraft_solver::output::{Location, State, Values};
    let source = result.published().ok_or_else(|| EngineError::Params("step has no published nodal results".into()))?;
    let state = State::from(frame);
    let fields = source
        .fields()
        .iter()
        .filter(|f| f.nodal && source.availability_at(f.id, state) != fieldcraft_solver::Availability::Unavailable)
        .map(|f| Ok((f.probe_key, source.read_at(f.id, state, Some(model))?)))
        .collect::<Result<Vec<_>>>()?;
    nodes
        .iter()
        .map(|&label| {
            if result.nodes().binary_search(&label).is_err() {
                return Err(EngineError::Params(format!("node {label} is outside the domain of step `{}`", result.step())));
            }
            let mut row = json!({"node":label});
            for (key, samples) in &fields {
                let i = samples.index(Location::Node(label))?;
                let value = match &samples.values {
                    Values::Scalar(data) => data.get(i).map(|x| json!(x)),
                    Values::Vector(data) => data.get(i).map(|x| json!(x)),
                    Values::Tensor(data) => data.get(i).map(|x| json!(x)),
                    Values::Complex(data) => data.get(i).map(|x| json!(x)),
                    Values::ComplexVector { real, imaginary } => {
                        real.get(i).zip(imaginary.get(i)).map(|(re, im)| json!({"real": re, "imaginary": im}))
                    }
                };
                row[*key] = value.ok_or_else(|| EngineError::Params(format!("incomplete {key} output for node {label}")))?;
            }
            Ok(row)
        })
        .collect()
}

/// Gather just the requested elements in the caller's order.
fn integration_probe(source: &dyn PublishedResult, id: &str, state: State, labels: &[u32]) -> Result<Value> {
    use fieldcraft_solver::output::Access;
    let key = source.fields().iter().find(|f| f.id == id).ok_or_else(|| EngineError::Params(format!("unknown field {id}")))?.probe_key;
    let points = match source.access(id, state) {
        Access::StoredPoints(points) => points,
        Access::Unavailable(reason) => return Err(EngineError::Params(format!("{id} is unavailable at {state:?}: {reason}"))),
        _ => return Err(EngineError::Params(format!("{id} is not an integration-point field"))),
    };
    let mut selected: std::collections::BTreeMap<_, _> = labels.iter().map(|&label| (label, None)).collect();
    for (element, kind, _, value) in points {
        if let Some(row) = selected.get_mut(&element) {
            row.get_or_insert_with(|| (kind, Vec::new())).1.push(value);
        }
    }
    let mut rows = Vec::with_capacity(labels.len());
    for label in labels {
        let (kind, vectors) =
            selected.get(label).and_then(Option::as_ref).ok_or_else(|| EngineError::Params(format!("element {label} has no result")))?;
        let mut row = json!({"element": label, "kind": kind.name()});
        row[key] = json!(vectors);
        rows.push(row);
    }
    Ok(Value::Array(rows))
}

/// The result of an implicit step at nodes.
fn probe_implicit(model: &fieldcraft_model::Model, result: &ImplicitResult, step: &str, nodes: &[u32], p: &Value) -> Result<Value> {
    let elements = if p.get("elements").is_some() { labels(p, "elements", MAX_PROBE)? } else { Vec::new() };
    let locate = |label: u32| {
        result
            .locate(label)
            .ok_or_else(|| EngineError::Params(format!("node {label} has no result (it belongs to no solved element or coupled reference point)")))
    };
    if result.published().is_some() && opt::<usize>(p, "mode")?.is_some() {
        return Err(EngineError::invalid("mode", "this step has no modes"));
    }
    // A frame of a nonlinear static step (from 0, the last by default) before its final state.
    if let ImplicitResult::Static(r) = result
        && let Some((k, f)) = nonlinear_frame(r, step, opt::<usize>(p, "frame")?)?
    {
        return probe_nonlinear_frame(r, step, k, f, nodes, &elements, locate);
    }
    let out: Vec<Value> = match result {
        ImplicitResult::Static(r) => nodes
            .iter()
            .map(|&l| {
                Ok(match locate(l)? {
                    Location::Point(k) => {
                        let p = r.reference_points.get(k);
                        json!({"node": l, "reference_point": p.map(|p| &p.name), "displacement": p.map(|p| p.displacement), "reaction": p.map(|p| p.reaction)})
                    }
                    Location::Node(i) => {
                        let mut v = json!({
                            "node": l,
                            "displacement": r.displacement.get(i),
                            "rotation": r.rotation.get(i),
                            "reaction": r.reaction.get(i),
                            "reaction_moment": r.reaction_moment.get(i),
                            "stress": r.stress.get(i),
                            "principal": r.stress.get(i).map(fieldcraft_fem::principal),
                            "von_mises": r.von_mises.get(i),
                            "temperature": r.temperature.as_ref().and_then(|t| t.get(i)),
                        });
                        if let Some(ep) = r.plastic_strain.get(i) {
                            v["plastic_strain"] = json!(ep);
                        }
                        let contact = contact_entries(&r.contacts, l);
                        if !contact.is_empty() {
                            v["contact"] = Value::Array(contact);
                        }
                        v
                    }
                })
            })
            .collect::<Result<_>>()?,
        ImplicitResult::Frequency(_) | ImplicitResult::Buckling(_) => {
            if !elements.is_empty() {
                return Err(EngineError::Params("element results are kept for static and explicit steps".into()));
            }
            let (modes, points) = modal_parts(result);
            let mode = opt::<usize>(p, "mode")?.unwrap_or(1);
            let m = mode
                .checked_sub(1)
                .and_then(|k| modes.get(k))
                .ok_or_else(|| EngineError::Params(format!("`mode` must be from 1 to {}", modes.len())))?;
            nodes
                .iter()
                .map(|&l| {
                    Ok(match locate(l)? {
                        Location::Point(k) => json!({"node": l, "reference_point": points.get(k).map(|p| &p.0), "shape": m.point_shape.get(k)}),
                        Location::Node(i) => json!({"node": l, "shape": m.shape.get(i), "rotation": m.rotation.get(i)}),
                    })
                })
                .collect::<Result<_>>()?
        }
        ImplicitResult::Cavity(r) => {
            if !elements.is_empty() {
                return Err(EngineError::Params("element results are kept for static and explicit steps".into()));
            }
            let mode = opt::<usize>(p, "mode")?.unwrap_or(1);
            let m = mode
                .checked_sub(1)
                .and_then(|k| r.modes.get(k))
                .ok_or_else(|| EngineError::Params(format!("`mode` must be from 1 to {}", r.modes.len())))?;
            nodes
                .iter()
                .map(|&l| {
                    let i = r.nodes.binary_search(&l).map_err(|_| EngineError::Params(format!("node {l} has no field (it belongs to no tetrahedron)")))?;
                    Ok(json!({"node": l, "electric_field": m.field.get(i)}))
                })
                .collect::<Result<_>>()?
        }
        ImplicitResult::Harmonic(r) => {
            if !elements.is_empty() {
                return Err(EngineError::Params("element results are kept for static and explicit steps".into()));
            }
            let pick = crate::results::Pick { mode: 1, frame: opt::<usize>(p, "frame")? };
            let f = crate::results::harmonic::frame(r, pick)?;
            let phases = |re: &[f64], im: &[f64]| -> (Vec<f64>, Vec<f64>) {
                re.iter().zip(im).map(|(a, b)| fieldcraft_solver::harmonic::amplitude_and_phase(*a, *b)).unzip()
            };
            let out = nodes
                .iter()
                .map(|&l| {
                    Ok(match locate(l)? {
                        Location::Point(k) => {
                            let (re, im) = (f.point_motion.get(k), f.point_motion_imag.get(k));
                            let (amplitude, phase) = phases(re.map_or(&[][..], |v| &v[..]), im.map_or(&[][..], |v| &v[..]));
                            json!({"node": l, "reference_point": r.reference_points.get(k).map(|p| &p.0), "displacement": re, "displacement_imag": im, "amplitude": amplitude, "phase": phase})
                        }
                        Location::Node(i) => {
                            let (re, im) = (f.displacement.get(i), f.displacement_imag.get(i));
                            let (amplitude, phase) = phases(re.map_or(&[][..], |v| &v[..]), im.map_or(&[][..], |v| &v[..]));
                            let mut v = json!({"node": l, "displacement": re, "displacement_imag": im, "amplitude": amplitude, "phase": phase});
                            if let (Some(rot), Some(rot_im)) = (f.rotation.get(i), f.rotation_imag.get(i)) {
                                v["rotation"] = json!(rot);
                                v["rotation_imag"] = json!(rot_im);
                            }
                            v
                        }
                    })
                })
                .collect::<Result<Vec<Value>>>()?;
            return Ok(json!({"step": step, "frequency": f.frequency, "nodes": out}));
        }
        ImplicitResult::Heat(r) => {
            let pick = crate::results::Pick { mode: 1, frame: opt(p, "frame")? };
            let time = pick.frame.map_or(Ok(r.end_time), |_| crate::results::heat_state(r, pick).map(|(_, time)| time))?;
            let out = published_nodes(model, result, nodes, pick.frame)?;
            let mut response = json!({"step": step, "time": time, "nodes": out});
            if !elements.is_empty() {
                response["elements"] = integration_probe(r, fieldcraft_model::output::heat::ELEMENT_FLUX, pick.frame.into(), &elements)?;
            }
            return Ok(response);
        }
        ImplicitResult::Driven(_) => return Err(crate::results::no_nodal_field(step)),
        ImplicitResult::Magnetostatic(r) => {
            if opt::<usize>(p, "frame")?.is_some() {
                return Err(EngineError::invalid("frame", "magnetostatics has a single solution"));
            }
            let out = published_nodes(model, result, nodes, None)?;
            let mut response = json!({"step": step, "nodes": out, "bodies": crate::results::magnetic_bodies(r, crate::units::si())?});
            if !elements.is_empty() {
                response["elements"] = integration_probe(r, fieldcraft_model::output::magnetostatic::ELEMENT_FIELD, State::Final, &elements)?;
            }
            return Ok(response);
        }
    };
    let mut response = json!({"step": step, "nodes": out});
    // The final state of a nonlinear step: its last frame, which `frame` may name.
    // The final state: its load factor, and the frame that holds it unless a frame cap stopped
    // the frames before it.
    if let ImplicitResult::Static(r @ StaticResult { nonlinear: Some(h), .. }) = result {
        let last = h.frames.len().saturating_sub(1);
        if h.is_final_frame(last, &r.displacement) {
            response["frame"] = json!(last);
        }
        response["load_factor"] = json!(h.increments.iter().rev().find(|i| i.converged).map_or(0.0, |i| i.load_factor));
    }
    if let ImplicitResult::Static(r) = result
        && !elements.is_empty()
    {
        let found: Vec<Value> = elements
            .iter()
            .map(|&l| element_result(r, l).ok_or_else(|| EngineError::Params(format!("element {l} has no result in step `{step}`"))))
            .collect::<Result<_>>()?;
        response["elements"] = Value::Array(found);
    }
    Ok(response)
}

/// The contacts node `label` is a secondary node of: its pressure, gap and status, and with
/// friction its shear traction and slip.
fn contact_entries(contacts: &[fieldcraft_solver::contact::ContactResult], label: u32) -> Vec<Value> {
    contacts
        .iter()
        .filter_map(|c| {
            let k = c.nodes.binary_search(&label).ok()?;
            let mut entry = json!({"contact": c.name, "pressure": c.pressure.get(k), "gap": c.gap.get(k), "status": c.status.get(k)});
            if let (Some(shear), Some(slip)) = (c.shear.get(k), c.slip.get(k)) {
                entry["shear"] = json!(shear);
                entry["slip"] = json!(slip);
            }
            Some(entry)
        })
        .collect()
}

/// The frame `frame` of nonlinear static result `r` when it is not its final state; `None`
/// without `frame`, for a linear step (it has one state), and for the final frame (the result's
/// own fields hold it). A frame past the last is refused.
fn nonlinear_frame<'r>(r: &'r StaticResult, step: &str, frame: Option<usize>) -> Result<Option<(usize, &'r fieldcraft_solver::nonlinear::Frame)>> {
    let (Some(k), Some(h)) = (frame, &r.nonlinear) else { return Ok(None) };
    let f = h
        .frames
        .get(k)
        .ok_or_else(|| EngineError::Params(format!("`frame` must be from 0 to {} for step `{step}`", h.frames.len().saturating_sub(1))))?;
    Ok(if h.is_final_frame(k, &r.displacement) { None } else { Some((k, f)) })
}

/// [`probe`] of frame `k` of a nonlinear static step before its final state: what the frame kept.
/// Displacements and reactions always; the nodal stress and the equivalent plastic strain when
/// the step's output requested them (otherwise null); contact states. Element results at a frame
/// are the equivalent plastic strains at the integration points, kept with the plastic strain:
/// the element stresses are kept for the final state only, so they are not given (the frame's
/// nodal stresses are).
fn probe_nonlinear_frame(
    r: &StaticResult,
    step: &str,
    k: usize,
    f: &fieldcraft_solver::nonlinear::Frame,
    nodes: &[u32],
    elements: &[u32],
    locate: impl Fn(u32) -> Result<Location>,
) -> Result<Value> {
    let out: Vec<Value> = nodes
        .iter()
        .map(|&l| {
            Ok(match locate(l)? {
                Location::Point(p) => {
                    let at = f.reference_points.get(p);
                    json!({"node": l, "reference_point": r.reference_points.get(p).map(|p| &p.name), "displacement": at.map(|p| p.displacement), "reaction": at.map(|p| p.reaction)})
                }
                Location::Node(i) => {
                    let stress = f.stress.get(i);
                    let mut v = json!({
                        "node": l,
                        "displacement": f.displacement.get(i),
                        "reaction": f.reaction_at(i),
                        "stress": stress,
                        "principal": stress.map(fieldcraft_fem::principal),
                        "von_mises": stress.map(fieldcraft_fem::von_mises),
                        "plastic_strain": f.plastic_strain.get(i),
                    });
                    let contact = contact_entries(&f.contacts, l);
                    if !contact.is_empty() {
                        v["contact"] = Value::Array(contact);
                    }
                    v
                }
            })
        })
        .collect::<Result<_>>()?;
    let mut response = json!({"step": step, "frame": k, "load_factor": f.load_factor, "nodes": out});
    if !elements.is_empty() {
        if !f.has_plastic_strain() {
            return Err(EngineError::Params(format!(
                "step `{step}` kept no element results at frame {k}: a frame keeps the equivalent plastic strain at the integration points when the step's output requests plastic_strain and an element is plastic, and the element stresses are kept for the final state only (leave out `frame`, or probe `nodes` for the frame's nodal stress)"
            )));
        }
        let found: Vec<Value> = elements
            .iter()
            .map(|&l| {
                let missing = || EngineError::Params(format!("element {l} has no result in step `{step}`"));
                let i = r.elements.binary_search_by_key(&l, |e| e.label).map_err(|_| missing())?;
                let e = r.elements.get(i).ok_or_else(missing)?;
                Ok(json!({"element": l, "kind": e.kind.name(), "plastic_strain": f.element_plastic_strain.get(i)}))
            })
            .collect::<Result<_>>()?;
        response["elements"] = Value::Array(found);
    }
    Ok(response)
}

/// The entry of a label-sorted result list.
fn by_label<T>(list: &[T], label: u32, key: impl Fn(&T) -> u32) -> Option<&T> {
    list.binary_search_by_key(&label, key).ok().and_then(|i| list.get(i))
}

/// The stored results of one element of a static step.
fn element_result(r: &StaticResult, label: u32) -> Option<Value> {
    if let Some(e) = by_label(&r.elements, label, |e| e.label) {
        let mut v = json!({"element": label, "kind": e.kind.name(), "stress": e.nodal});
        if !e.plastic_strain.is_empty() {
            v["plastic_strain"] = json!(e.plastic_strain);
        }
        return Some(v);
    }
    if let Some(e) = by_label(&r.shells, label, |e| e.label) {
        let s = &e.stress;
        return Some(
            json!({"element": label, "kind": e.kind.name(), "axes": s.axes, "forces": s.forces, "bottom": s.bottom, "middle": s.middle, "top": s.top}),
        );
    }
    let e = by_label(&r.beams, label, |e| e.label)?;
    let mut v = json!({"element": label, "kind": e.kind.name(), "axes": e.forces.axes, "ends": e.forces.ends});
    if let Some(pipe) = &e.pipe {
        v["pipe"] = json!(pipe);
    }
    Some(v)
}

/// Displacement and velocity at nodes, and element results, in one field frame of an explicit
/// result.
fn probe_frame(r: &ExplicitResult, step: &str, nodes: &[u32], elements: &[u32], p: &Value) -> Result<Value> {
    let last = r.frames.len().saturating_sub(1);
    let k = opt::<usize>(p, "frame")?.unwrap_or(last);
    let f = r.frames.get(k).ok_or_else(|| EngineError::Params(format!("`frame` must be from 0 to {last}")))?;
    if nodes.is_empty() && elements.is_empty() {
        return Err(EngineError::Params("give `nodes`, `elements` or both".into()));
    }
    // Element results: the stress (with its strain, damage and temperature) or the plastic strain
    // alone, when the step's output requests plastic_strain without stress. A beam's end forces are
    // in the frame without stress output.
    if f.stress.is_empty() && f.plastic_strain.is_empty() && !elements.iter().all(|l| f.beams.iter().any(|b| b.label == *l)) {
        return Err(EngineError::Params(format!("step `{step}` does not output stresses or plastic strains")));
    }
    let element_values: Vec<Value> = elements
        .iter()
        .map(|&l| {
            let i =
                r.elements.binary_search(&l).map_err(|_| EngineError::Params(format!("element {l} has no result (it is not a solved element)")))?;
            let mut obj = json!({
                "element": l,
                "stress": f.stress.get(i),
                "von_mises": f.stress.get(i).map(fieldcraft_fem::von_mises),
                "strain": f.strain.get(i),
                "plastic_strain": f.plastic_strain.get(i),
                "damage": f.damage.get(i),
                "temperature": f.temperature.get(i),
                "eroded": f.failed.get(i),
            });
            if let Some(beam) = by_label(&f.beams, l, |b| b.label)
                && let Some(map) = obj.as_object_mut()
            {
                map.insert("beam".into(), json!(beam.forces));
            }
            if let Some(shell) = by_label(&f.shells, l, |s| s.label)
                && let Some(map) = obj.as_object_mut()
            {
                map.insert("shell".into(), json!(shell.stress));
            }
            Ok(obj)
        })
        .collect::<Result<_>>()?;
    if nodes.is_empty() {
        return Ok(json!({"step": step, "frame": k, "time": f.time, "elements": element_values}));
    }
    if f.displacement.is_empty() {
        return Err(EngineError::Params(format!("step `{step}` does not output displacements")));
    }
    let has_rotations = !f.rotation.is_empty();
    let out: Vec<Value> = nodes
        .iter()
        .map(|&l| {
            let i =
                r.nodes.binary_search(&l).map_err(|_| EngineError::Params(format!("node {l} has no result (it belongs to no solved element)")))?;
            let mut obj = json!({"node": l, "displacement": f.displacement.get(i), "velocity": f.velocity.get(i)});
            if has_rotations && let Some(map) = obj.as_object_mut() {
                map.insert("rotation".into(), json!(f.rotation.get(i)));
                map.insert("angular_velocity".into(), json!(f.angular_velocity.get(i)));
            }
            Ok(obj)
        })
        .collect::<Result<_>>()?;
    Ok(json!({"step": step, "frame": k, "time": f.time, "nodes": out, "elements": element_values}))
}

/// `solve.fluid` of a finite-volume step: its case solved on the GPU when one takes it, else the CPU
/// ([`crate::fv::run`]); the reply summarises the run.
fn run_fluid_fv(s: &mut Session, p: &Value, step: &str) -> Result<Value> {
    use fieldcraft_fv::backend::Choice;
    let backend = match opt::<String>(p, "backend")? {
        None => None,
        Some(b) => Some(
            Choice::parse(b.trim())
                .ok_or_else(|| EngineError::Params(format!("`backend` must be `cpu` or `gpu`, not `{}`", b.chars().take(40).collect::<String>())))?,
        ),
    };
    let max_steps = match p.get("max_steps") {
        None => None,
        Some(v) => Some(whole(v).filter(|n| *n >= 1).ok_or_else(|| EngineError::Params("`max_steps` must be a whole number of at least 1".into()))?),
    };
    let options = crate::fv::run::Options { backend, max_steps };
    let thread_count = threads(s, p)?;
    let model = &s.model;
    let (ran_on, run) = with_threads(thread_count, || (parallel::current_threads(), crate::fv::run::solve(model, step, &options)));
    let run = run?;
    let r = &run.result;
    let mut summary = json!({
        "step": step,
        "solver": "finite_volume",
        "backend": r.stats.backend,
        "cells": r.stats.cells,
        "steps": r.stats.steps,
        "time_step": r.stats.dt,
        "sound_speed": r.stats.sound_speed,
        "mach": r.stats.mach,
        "frames": r.frames.len(),
        // As the lattice step's `stop`: why the run ended, and what the solver said when it was not completed.
        "stop": {
            "reason": r.stop.name(),
            "detail": match &r.stop {
                fieldcraft_fv::result::StopReason::Unstable { detail, .. } | fieldcraft_fv::result::StopReason::Limit { detail } => Some(detail.as_str()),
                _ => None,
            },
        },
    });
    let forces: Vec<Value> = r
        .history
        .groups
        .iter()
        .map(|g| {
            let last = g.forces.last().copied();
            let c = last.and_then(|f| r.coefficients(f));
            json!({"wall": g.name, "force": last, "c_d": c.map(|c| c.0), "c_l": c.map(|c| c.1)})
        })
        .collect();
    summary["forces"] = json!(forces);
    summary["seconds"] = json!(run.seconds);
    summary["ns_per_cell_step"] = json!(run.ns_per_cell_step);
    summary["warnings"] = json!(r.warnings);
    summary["strouhal"] = json!(r.monitors.iter().find(|m| m.id == "strouhal").and_then(|m| m.values.last()));
    summary["monitors"] = json!(r.monitors.iter().map(|m| m.id.as_str()).collect::<Vec<_>>());
    if let Some(n) = &run.notice {
        summary["notice"] = json!(n);
    }
    let observed = observed_backend();
    let device = if r.stats.backend.starts_with("gpu: ") { Device::Gpu(observed.as_ref(), &r.stats.backend) } else { Device::Cpu(ran_on) };
    summary["provenance"] = crate::provenance::solve(device, None);
    s.store_result(StepResult::FluidFv(Box::new(run.result)));
    Ok(summary)
}

#[cfg(test)]
pub(crate) mod tests {
    /// A finite-volume probe given both `points` and `nodes` is refused.
    #[test]
    fn a_finite_volume_probe_takes_points_or_nodes_not_both() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let e = s.execute("solve.probe", &json!({"step": "Flow", "points": [[0.5, 0.5, 0.05]], "nodes": [1]})).unwrap_err();
        assert!(e.to_string().contains("not both"), "{e}");
    }

    /// A finite-volume step probed at `nodes` (what a viewport click sends) gives the velocity, pressure and vorticity there;
    /// a node not in the result is refused.
    #[test]
    fn a_finite_volume_step_is_probed_at_nodes() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let node = *s.model.nodes().keys().next().unwrap();
        let r = s.execute("solve.probe", &json!({"step": "Flow", "nodes": [node]})).unwrap();
        let p = &r["points"][0];
        assert!(p["velocity"].is_array() && p["pressure"].is_number() && p["vorticity"].is_number(), "{r}");
        assert!(s.execute("solve.probe", &json!({"step": "Flow", "nodes": [999_999_999]})).is_err());
    }

    /// `file.sample` opens the cantilever with nothing to save; `solve.run` solves both its steps
    /// in order and the results view comes up on the first.
    #[test]
    fn samples_open_and_solve_run_solves_every_step() {
        use serde_json::json;
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        let r = s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        assert_eq!(r["sample"], "cantilever");
        assert!(!s.is_dirty() && s.path.is_none());
        assert!(s.model.node(1).is_some_and(|n| n.xyz != [0.0, 0.0, 0.0]) || s.model.nodes().len() > 1);
        assert!(s.execute("file.sample", &json!({"name": "nope"})).unwrap_err().to_string().contains("cantilever"));
        let r = s.execute("solve.run", &json!({})).unwrap();
        let steps: Vec<&str> = r["steps"].as_array().unwrap().iter().map(|x| x["step"].as_str().unwrap()).collect();
        assert_eq!(steps, ["Load", "Modes"]);
        assert!(s.result("Load").is_some() && s.result("Modes").is_some());
        assert_eq!(s.results_view.as_ref().map(|v| v.step.as_str()), Some("Load"));
        s.execute("file.sample", &json!({"name": "impact"})).unwrap();
        assert!(s.results_view.is_none(), "a new model shows no old results");
        s.execute("solve.run", &json!({})).unwrap();
        assert!(s.result("Impact").is_some());
        let mut empty = Session::default();
        assert!(empty.execute("solve.run", &json!({})).unwrap_err().to_string().contains("Needs a mesh"));
    }

    use super::*;
    use fieldcraft_model::{BoxFace, FluidBoundary, ThermalCondition};

    /// A cantilever 10 × 1 × 1 of ten hex8 elements with incompatible modes, clamped at x = 0,
    /// a total force of 1 down on the free end; a static and a frequency step.
    pub(crate) fn cantilever(s: &mut Session) {
        let mut script = Vec::new();
        let label = |i: usize, j: usize, k: usize| 1 + i + 11 * (j + 2 * k);
        for k in 0..2 {
            for j in 0..2 {
                for i in 0..11 {
                    script.push(json!({"command": "mesh.node.add", "params": {"label": label(i, j, k), "xyz": [i, j, k]}}));
                }
            }
        }
        for i in 0..10 {
            let nodes = [
                label(i, 0, 0),
                label(i + 1, 0, 0),
                label(i + 1, 1, 0),
                label(i, 1, 0),
                label(i, 0, 1),
                label(i + 1, 0, 1),
                label(i + 1, 1, 1),
                label(i, 1, 1),
            ];
            script.push(json!({"command": "mesh.element.add", "params": {"label": i + 1, "kind": "hex8", "nodes": nodes}}));
        }
        let root: Vec<usize> = (0..4).map(|n| label(0, n % 2, n / 2)).collect();
        let tip: Vec<usize> = (0..4).map(|n| label(10, n % 2, n / 2)).collect();
        script.extend([
            json!({"command": "model.set.create", "params": {"name": "all", "elements": (1..=10).collect::<Vec<_>>()}}),
            json!({"command": "model.set.create", "params": {"name": "root", "nodes": root}}),
            json!({"command": "model.set.create", "params": {"name": "tip", "nodes": tip}}),
            json!({"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1}}),
            json!({"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {"incompatible_modes": true}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}}),
            json!({"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -1]}}),
            json!({"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}}),
            json!({"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 4}, "boundary_conditions": ["clamp"]}}),
        ]);
        s.run_script(&Value::Array(script)).unwrap();
    }

    #[test]
    fn solve_keep_and_probe_results() {
        let mut s = Session::default();
        cantilever(&mut s);
        let journal = s.journal.len();
        let r = s.execute("solve.static", &json!({})).unwrap();
        assert_eq!(r["step"], "Bend");
        // Euler–Bernoulli P L³ / (3 E I) = 4, plus shear; the clamp and one element through the
        // depth keep it within a few percent.
        let d = r["max_displacement"]["value"].as_f64().unwrap();
        assert!((d - 4.024).abs() / 4.024 < 0.03, "{r}");
        assert!((r["reaction_total"][2].as_f64().unwrap() - 1.0).abs() < 1e-9, "{r}");
        assert_eq!(s.journal.len(), journal, "solving does not change the model");
        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [11, 1]})).unwrap();
        assert!(probe["nodes"][0]["displacement"][2].as_f64().unwrap() < -3.8, "{probe}");
        assert!(probe["nodes"][1]["reaction"][2].as_f64().unwrap() != 0.0, "{probe}");
        // The principal stresses of the nodal stress, largest first.
        let root = &probe["nodes"][1];
        // (Computed in SI and shown in MPa, as the stress: equal to round-off.)
        let stress: [f64; 6] = serde_json::from_value(root["stress"].clone()).unwrap();
        let principal: [f64; 3] = serde_json::from_value(root["principal"].clone()).unwrap();
        let scale = stress.iter().fold(0.0f64, |m, s| m.max(s.abs()));
        assert!(principal.iter().zip(fieldcraft_fem::principal(&stress)).all(|(a, b)| (a - b).abs() <= 1e-12 * scale), "{root}");
        // By location: the nearest node, with where it is.
        let at = s.execute("solve.probe", &json!({"step": "Bend", "at": [[10.1, -0.2, 0.1], [0, 0, 0]]})).unwrap();
        assert_eq!((at["nodes"][0]["node"].clone(), at["nodes"][1]["node"].clone()), (json!(11), json!(1)), "{at}");
        assert_eq!(at["nodes"][0]["displacement"], probe["nodes"][0]["displacement"]);
        assert_eq!(at["nodes"][0]["xyz"], json!([10.0, 0.0, 0.0]));
        assert!((at["nodes"][0]["distance"].as_f64().unwrap() - 0.06f64.sqrt()).abs() < 1e-12);
        for bad in [json!({"step": "Bend"}), json!({"step": "Bend", "nodes": [1], "at": [[0, 0, 0]]}), json!({"step": "Bend", "at": [[0, 0]]})] {
            assert!(s.execute("solve.probe", &bad).is_err(), "{bad}");
        }

        let f = s.execute("solve.frequency", &json!({"mass": "lumped"})).unwrap();
        assert_eq!(f["modes"].as_array().unwrap().len(), 4, "{f}");
        let shape = s.execute("solve.probe", &json!({"step": "Modes", "nodes": [44], "mode": 2})).unwrap();
        assert!(shape["nodes"][0]["shape"].is_array(), "{shape}");
        assert_eq!(s.solved_steps().count(), 2);

        // Results describe the model they were solved for: an edit clears them, a failed command
        // keeps them.
        assert!(s.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": -1}})).is_err());
        assert_eq!(s.solved_steps().count(), 2);
        s.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 2000, "poisson": 0}, "density": 1}))
            .unwrap();
        assert_eq!(s.solved_steps().count(), 0);
        // Undo returns to the solved state, and its results are current again.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.solved_steps().count(), 2);
        s.execute("edit.redo", &json!({})).unwrap();
        let e = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [1]})).unwrap_err().to_string();
        assert!(e.contains("stale"), "{e}");
    }

    #[test]
    fn factor_cap_can_be_raised_deliberately_to_a_finite_ceiling() {
        // A 16 GB machine: its bound holds 1e9 entries, under the ceiling every machine has.
        let mut s = Session::default();
        s.limits.memory = 8_000_000_000;
        assert_eq!(limits(&s, &json!({})).unwrap(), Limits::default());
        for entries in [1, 400_000_000, 400_000_001, 467_000_000, 2_000_000_000] {
            assert_eq!(limits(&s, &json!({"max_factor_entries": entries})).unwrap().max_factor_entries, entries);
        }
        for entries in
            [json!(null), json!(true), json!("467000000"), json!(-1), json!(0), json!(2.5), json!(2_000_000_001u64), json!(u64::MAX), json!(1e300)]
        {
            assert!(limits(&s, &json!({"max_factor_entries": entries})).is_err(), "{entries}");
        }
        for params in [
            json!({"max_dofs": Limits::MAX_DOFS + 1}),
            json!({"max_iterations": Limits::MAX_LANCZOS_VECTORS + 1}),
            json!({"max_newton_iterations": Limits::MAX_NEWTON_ITERATIONS + 1}),
        ] {
            assert!(limits(&s, &params).is_err(), "{params}");
        }
        for id in [
            "solve.static",
            "solve.nonlinear",
            "solve.heat",
            "solve.magnetostatic",
            "solve.frequency",
            "solve.harmonic",
            "solve.cavity",
            "solve.buckle",
            "solve.implicit_dynamic",
            "solve.static.grid",
        ] {
            let schema = crate::schema::json_schema(crate::find_command(id).unwrap().form.unwrap());
            let factor = &schema["properties"]["max_factor_entries"];
            assert_eq!(factor["minimum"], 1, "{id}: {factor}");
            // The schema is the same on every machine: the ceiling is checked by the command.
            assert_eq!(factor["maximum"], i64::MAX, "{id}: {factor}");
        }
    }

    /// A 128 GB machine's bound (half) holds 8e9 factor values; without a bound, or with a small
    /// one, the ceiling stays 2e9.
    #[test]
    fn factor_ceiling_follows_the_memory_bound() {
        let mut s = Session::default();
        for (memory, ceiling) in [
            (0, 2_000_000_000u64),
            (8_000_000_000, 2_000_000_000),
            (16_000_000_000, 2_000_000_000),
            (16_000_000_008, 2_000_000_001),
            (64_000_000_000, 8_000_000_000),
        ] {
            if usize::try_from(ceiling).is_err() {
                continue;
            }
            s.limits.memory = memory;
            let most = limits(&s, &json!({"max_factor_entries": ceiling})).unwrap().max_factor_entries;
            assert_eq!(most as u64, ceiling, "{memory}");
            let e = limits(&s, &json!({"max_factor_entries": ceiling + 1})).unwrap_err().to_string();
            assert!(e.contains(&format!("at most {ceiling} here")), "{memory}: {e}");
        }
        // Whole numbers written as floats follow the same ceiling.
        if usize::try_from(8_000_000_000u64).is_ok() {
            s.limits.memory = 64_000_000_000;
            assert_eq!(limits(&s, &json!({"max_factor_entries": 8e9})).unwrap().max_factor_entries as u64, 8_000_000_000);
        }
        s.limits.memory = 8_000_000_000;
        assert!(limits(&s, &json!({"max_factor_entries": 8e9})).is_err());
        // Huge memory bounds saturate cleanly without overflowing.
        assert_eq!(factor_ceiling(u64::MAX), usize::try_from(u64::MAX / std::mem::size_of::<f64>() as u64).unwrap_or(usize::MAX));
    }

    /// A driven step holds several stores to the factor's cap: memory does not raise it.
    #[test]
    fn a_driven_step_keeps_the_fixed_factor_ceiling() {
        let mut s = Session::default();
        s.limits.memory = 64_000_000_000;
        let accepted = run_driven(&mut s, &json!({"max_factor_entries": 2_000_000_000u64})).unwrap_err().to_string();
        assert!(!accepted.contains("max_factor_entries"), "2B must pass the factor cap check: {accepted}");
        let e = run_driven(&mut s, &json!({"max_factor_entries": 2_000_000_001u64})).unwrap_err().to_string();
        assert!(e.contains("at most 2000000000 here"), "{e}");
        let schema = crate::schema::json_schema(crate::find_command("solve.driven").unwrap().form.unwrap());
        let factor = &schema["properties"]["max_factor_entries"];
        assert_eq!(factor["minimum"], 1, "{factor}");
        assert_eq!(factor["maximum"], 2_000_000_000u64, "{factor}");
    }

    #[test]
    fn raised_factor_caps_solve_small_models_and_failures_keep_results() {
        let mut s = Session::default();
        s.limits.memory = 0;
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.step.create", "params": {"name": "Nonlinear", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "model.load.create", "params": {"name": "compress", "type": "force", "target": {"set": "tip"}, "vector": [-1, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": {"type": "buckle", "modes": 1}, "boundary_conditions": ["clamp"], "loads": ["compress"]}},
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2}}},
            {"command": "model.boundary_condition.create", "params": {"name": "cold", "type": "temperature", "target": {"set": "root"}, "value": 0}},
            {"command": "model.boundary_condition.create", "params": {"name": "hot", "type": "temperature", "target": {"set": "tip"}, "value": 100}},
            {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["cold", "hot"]}},
        ])).unwrap();
        for (command, step) in [
            ("solve.static", "Bend"),
            ("solve.nonlinear", "Nonlinear"),
            ("solve.heat", "Heat"),
            ("solve.frequency", "Modes"),
            ("solve.buckle", "Buckle"),
        ] {
            let expected = s.execute(command, &json!({"step": step})).unwrap();
            let probe_params = json!({"step": step, "nodes": [6]});
            let probe = s.execute("solve.probe", &probe_params).unwrap();
            for entries in [400_000_001, 467_000_000, 2_000_000_000] {
                assert_eq!(s.execute(command, &json!({"step": step, "max_factor_entries": entries})).unwrap(), expected);
                assert_eq!(s.execute("solve.probe", &probe_params).unwrap(), probe);
            }
            let before = s.model.clone();
            let results = s.solved_steps().count();
            let journal = s.journal.len();
            for entries in [json!(1), json!(0), json!(-1), json!(2.5), json!(null), json!(2_000_000_001u64), json!(u64::MAX)] {
                let e = s.execute(command, &json!({"step": step, "max_factor_entries": entries})).unwrap_err().to_string();
                if entries == 1 {
                    assert!(e.contains("bytes of factor values alone") && e.contains("limit is 1 entries"), "{command}: {e}");
                }
                assert_eq!(s.model, before, "{command}: {entries}");
                assert_eq!(s.solved_steps().count(), results);
                assert_eq!(s.journal.len(), journal);
                assert_eq!(s.execute("solve.probe", &probe_params).unwrap(), probe);
            }
        }
    }

    #[test]
    fn solve_hostile_params_never_panic() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        let hostile = [
            json!(null),
            json!({"step": 7}),
            json!({"step": "Nope"}),
            json!({"step": "Modes"}),
            json!({"step": "Bend", "max_dofs": 0}),
            json!({"step": "Bend", "max_dofs": 1e300}),
            json!({"step": "Bend", "max_dofs": 3}),
            json!({"step": "Bend", "max_factor_entries": -1}),
            json!({"step": "Bend", "max_factor_entries": 10}),
            json!({"step": "Modes", "max_iterations": 1}),
            json!({"step": "Modes", "max_iterations": 7}),
            json!({"step": "Modes", "mass": "heavy"}),
            json!({"step": "Modes", "shift": 1e308}),
            json!({"step": "Modes", "shift": -1e308}),
            json!({"step": "Modes", "shift": 5000.0}),
            json!({"step": "Modes", "shift": "x"}),
            json!({"step": "Modes", "nodes": [1], "mode": 0}),
            json!({"step": "Modes", "nodes": [1], "mode": 1e300}),
            json!({"step": "Bend", "nodes": [0, 99999999, 4294967296u64]}),
            json!({"step": "Bend", "nodes": vec![1; 20_000]}),
            json!({"step": "Bend", "threads": 0}),
            json!({"step": "Bend", "threads": -3}),
            json!({"step": "Bend", "threads": 257}),
            json!({"step": "Bend", "threads": 1e300}),
            json!({"step": "Bend", "threads": "all"}),
            json!({"step": "Modes", "threads": 18446744073709551615u64}),
            json!({"step": "Modes", "threads": 2.5}),
        ];
        for id in ["solve.static", "solve.frequency", "solve.probe"] {
            for p in &hostile {
                let mut t = s.clone();
                let before = t.model.clone();
                let results = t.solved_steps().count();
                if t.execute(id, p).is_err() {
                    assert_eq!(t.model, before);
                    assert_eq!(t.solved_steps().count(), results, "{id} {p}");
                }
            }
        }
    }

    /// #648: a fluid step's preferred backend is saved with the model, outside its definition;
    /// solving without a backend of its own follows it, falls back with a notice on a machine with
    /// no suitable GPU (this test binary registers none), and the machine overrides it.
    #[test]
    fn a_step_prefers_a_backend_and_falls_back_with_a_notice() {
        let mut s = Session::default();
        couette(&mut s);
        let (journal, revision) = (s.journal.len(), s.revision());
        let r = s.execute("solve.settings", &json!({"step": "Shear", "backend": "gpu"})).unwrap();
        assert_eq!(r["run"], json!({"Shear": {"backend": "gpu", "fallback": "cpu"}}));
        assert_eq!((s.journal.len(), s.revision()), (journal, revision), "not an edit");
        assert!(s.is_dirty(), "saved with the model");
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        assert_eq!(r["backend_choice"]["backend"], "cpu", "{}", r["backend_choice"]);
        assert_eq!(r["backend_choice"]["by"], "step");
        assert!(
            r["notice"].as_str().unwrap().contains("step `Shear` prefers the GPU, but this build has no GPU backend: it is solved on the CPU"),
            "{r}"
        );
        let fell_back = format!("{:?}", s.result("Shear"));
        s.execute("solve.fluid", &json!({"backend": "cpu"})).unwrap();
        assert_eq!(format!("{:?}", s.result("Shear")), fell_back, "the CPU's result");
        // The Solve dialog says so before the run.
        let note = fluid_estimate(&s, &json!({})).unwrap().summary();
        assert!(note.starts_with("step `Shear` prefers the GPU"), "{note}");
        // With a GPU here, or by the machine's word, or the call's own.
        let pick = |s: &Session, p: Value, machine: Option<&str>, gpu: bool| {
            backend_choice(s, &p, machine, if gpu { Ok(()) } else { Err("no GPU".into()) })
                .map(|c| (choice_id(c.choice), c.by.id(), c.notice.is_some()))
        };
        assert_eq!(pick(&s, json!({}), None, true).unwrap(), ("gpu", "step", false));
        assert_eq!(pick(&s, json!({}), Some("cpu"), true).unwrap(), ("cpu", "machine", false));
        assert_eq!(pick(&s, json!({"backend": "gpu"}), Some("cpu"), false).unwrap(), ("gpu", "parameter", false));
        assert!(pick(&s, json!({}), Some("tpu"), true).is_err());
        // No fallback: refused where there is no GPU.
        s.execute("solve.settings", &json!({"step": "Shear", "backend": "gpu", "fallback": "none"})).unwrap();
        assert!(pick(&s, json!({}), None, false).unwrap_err().to_string().contains("with no fallback"));
        assert!(s.execute("solve.fluid", &json!({})).unwrap_err().to_string().contains("with no fallback"));
        // Saved and opened again; the definition and its results' hash are unchanged.
        let d = std::env::temp_dir().join(format!("fieldcraft-run-settings-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let path = d.join("gap.fieldcraft");
        s.execute("solve.settings", &json!({"step": "Shear", "backend": "gpu"})).unwrap();
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(r["results"], json!([{"step": "Shear", "stale": false}]), "outside the definition: {r}");
        assert_eq!(t.run, s.run);
        assert_eq!(t.execute("solve.settings", &json!({})).unwrap()["run"]["Shear"]["backend"], "gpu");
        t.execute("solve.settings", &json!({"step": "Shear", "backend": "none"})).unwrap();
        assert!(t.run.is_empty() && t.is_dirty());
        let _ = std::fs::remove_dir_all(&d);
        // Only fluid steps choose a backend; hostile parameters change nothing.
        let mut c = Session::default();
        cantilever(&mut c);
        for p in [
            json!({"step": "Bend", "backend": "gpu"}),
            json!({"step": "Nope", "backend": "gpu"}),
            json!({"step": "Shear"}),
            json!({"step": 7, "backend": "gpu"}),
        ] {
            assert!(c.execute("solve.settings", &p).is_err(), "{p}");
        }
        for p in [
            json!({"step": "Shear", "backend": "tpu"}),
            json!({"step": "Shear", "backend": "cpu", "fallback": "cpu"}),
            json!({"step": "Shear", "backend": "gpu", "fallback": "gpu"}),
        ] {
            assert!(t.execute("solve.settings", &p).is_err(), "{p}");
        }
        assert!(t.run.is_empty());
    }

    /// Couette flow between y = 0 and y = 1 (eight cells), the top wall sliding at 0.1 along x,
    /// periodic in x and z: material, domain and fluid step through commands.
    pub(crate) fn couette(s: &mut Session) {
        let periodic = json!({"type": "periodic"});
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [0.125, 1, 0.125], "spacing": 0.125,
                "faces": {"x_min": periodic, "x_max": periodic, "z_min": periodic, "z_max": periodic}}},
            {"command": "model.fluid_domain.boundary", "params": {"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.1, 0, 0]}}},
            {"command": "model.step.create", "params": {"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4}}},
        ]);
        s.run_script(&script).unwrap();
    }

    #[test]
    fn fluid_commands_refuse_the_disabled_halfway_wall_without_changing_the_model() {
        use fieldcraft_model::{Procedure, Turbulence, WallModel};
        let mut s = Session::default();
        couette(&mut s);
        let mut step = s.model.step("Shear").unwrap().clone();
        if let Procedure::Fluid { turbulence, .. } = &mut step.procedure {
            *turbulence =
                Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::SpaldingBounceHalfway) });
        }
        s.model.replace_step(step).unwrap();
        let before = s.model.clone();
        for backend in ["cpu", "gpu"] {
            let error = s.execute("solve.fluid", &json!({"backend": backend})).unwrap_err().to_string();
            assert!(error.contains("spalding_bounce_halfway") && error.contains("disabled"), "{error}");
            assert_eq!(s.model, before);
            assert_eq!(s.solved_steps().count(), 0);
        }
        let path = std::env::temp_dir().join(format!("fieldcraft-refused-halfway-{}.restart", std::process::id()));
        assert!(!path.exists());
        let error = s.execute("solve.fluid", &json!({"backend": "cpu", "checkpoint": path, "checkpoint_every": 1})).unwrap_err().to_string();
        assert!(error.contains("spalding_bounce_halfway") && error.contains("disabled"), "{error}");
        assert!(!path.exists(), "refused solve must not create a checkpoint");
        assert_eq!(s.model, before);
    }

    /// The Spalart–Allmaras model: hostile parameters refused with a message naming them on either
    /// backend; never a panic, the model unchanged, nothing solved (what the GPU does not run yet
    /// is lbm-gpu's tests). An unknown field is refused by the command. A valid model solves on the CPU,
    /// reporting its largest ν_t/ν.
    #[test]
    fn spalart_allmaras_solves_on_the_cpu_and_hostile_parameters_are_named() {
        use fieldcraft_model::{Procedure, Turbulence};
        let mut s = Session::default();
        couette(&mut s);
        let sa = |prandtl: f64, inflow_ratio: f64| Turbulence::SpalartAllmaras { prandtl, wall_model: None, inflow_ratio };
        let mut cases = Vec::new();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0, 0.0, 1e300] {
            cases.push((sa(bad, 3.0), "turbulent Prandtl number"));
            if bad != 0.0 {
                cases.push((sa(0.9, bad), "inflow ratio"));
            }
        }
        for (turbulence, want) in cases {
            let mut step = s.model.step("Shear").unwrap().clone();
            if let Procedure::Fluid { turbulence: t, .. } = &mut step.procedure {
                *t = Some(turbulence);
            }
            s.model.replace_step(step).unwrap();
            // Compared as text: a NaN parameter is never equal to itself.
            let before = format!("{:?}", s.model);
            for backend in ["cpu", "gpu"] {
                let error = s.execute("solve.fluid", &json!({"backend": backend})).unwrap_err().to_string();
                assert!(error.contains(want), "{turbulence:?} on {backend}: {error}");
                assert_eq!(format!("{:?}", s.model), before);
                assert_eq!(s.solved_steps().count(), 0);
            }
        }
        let error = s
            .execute(
                "model.step.create",
                &json!({"name": "Bad", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 1, "turbulence": {"type": "spalart_allmaras", "constant": 0.1}}}),
            )
            .unwrap_err()
            .to_string();
        assert!(error.contains("constant"), "{error}");
        let mut step = s.model.step("Shear").unwrap().clone();
        if let Procedure::Fluid { turbulence: t, .. } = &mut step.procedure {
            *t = Some(sa(0.9, 3.0));
        }
        s.model.replace_step(step).unwrap();
        let reply = s.execute("solve.fluid", &json!({"backend": "cpu"})).unwrap();
        // The gap runs at Re 1, where destruction takes ν̃ to 0: the ratio is reported, finite
        // and not negative (the lbm tests' forced channel shows a positive one).
        let ratio = reply.get("eddy_viscosity_ratio").and_then(serde_json::Value::as_f64);
        assert!(ratio.is_some_and(|r| r.is_finite() && r >= 0.0), "{reply}");
        assert_eq!(s.solved_steps().count(), 1);
    }

    /// A channel filled by a velocity inlet behind a free surface: the solve reports the mass
    /// balance, a line reads the fill level, and `front` gives the liquid's extent and when it
    /// reached a point; hostile parameters are refused.
    #[test]
    fn a_free_surface_reports_its_fill_front_and_mass_balance() {
        let periodic = json!({"type": "periodic"});
        let dx = 1.0 / 16.0;
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.01}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Channel", "material": "Oil", "min": [0, 0, 0], "max": [1, dx, dx], "spacing": dx,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.05, 0, 0]}, "y_min": periodic, "y_max": periodic, "z_min": periodic, "z_max": periodic},
                "free_surface": {"liquid": []}}},
            {"command": "model.step.create", "params": {"name": "Fill", "procedure": {"type": "fluid", "domain": "Channel", "end_time": 8, "time_step": dx, "frames": 2}}},
        ]);
        let mut s = Session::default();
        s.run_script(&script).unwrap();
        let r = s.execute("solve.fluid", &json!({"step": "Fill"})).unwrap();
        let fs = &r["free_surface"];
        assert!(fs["mass_error"].as_f64().unwrap().abs() < 1e-10, "{fs}");
        assert!(fs["injected"].as_f64().unwrap() > 0.0 && fs["liquid_cells"].as_u64().unwrap() > 1, "{fs}");
        // The plug is at x = U t + Δx = 0.4625: full behind it, empty ahead.
        let line = s
            .execute("solve.probe", &json!({"step": "Fill", "line": {"from": [dx / 2.0, dx / 2.0, dx / 2.0], "to": [1.0 - dx / 2.0, dx / 2.0, dx / 2.0], "count": 16, "field": "fill"}}))
            .unwrap();
        let fill: Vec<f64> = line["line"]["fill"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert_eq!(fill.len(), 16);
        assert!(fill[1] > 0.99 && fill[14] < 0.01, "{fill:?}");
        assert!((line["line"]["max"]["fill"].as_f64().unwrap() - 1.0).abs() < 1e-6, "{line}");
        let front = s.execute("solve.probe", &json!({"step": "Fill", "front": {"axis": "x", "at": [[0.25, 0, 0], [0.9, 0, 0]]}})).unwrap();
        assert_eq!(front["axis"], "x");
        assert_eq!(front["times"].as_array().unwrap().len(), front["extent"].as_array().unwrap().len());
        let t = front["arrivals"][0]["time"].as_f64().unwrap();
        // the extent reaches 0.25 when the front is half a cell before it: (0.25 − 1.5 Δx) / U
        assert!((t - (0.25 - 1.5 * dx) / 0.05).abs() < 2.0 * dx, "{front}");
        assert!(front["arrivals"][1]["time"].is_null(), "never reached: {front}");
        assert!(front["volume"].as_array().unwrap().last().unwrap().as_f64().unwrap() > 0.0);
        // The depth along the channel's axis through a point: the plug's length, U t + Δx.
        let depth =
            s.execute("solve.probe", &json!({"step": "Fill", "depth": {"axis": "x", "at": [[0.5, dx / 2.0, dx / 2.0], [5.0, 0.0, 0.0]]}})).unwrap();
        assert!((depth["depths"][0]["depth"].as_f64().unwrap() - (0.05 * 8.0 + dx)).abs() < 0.3 * dx, "{depth}");
        assert!(depth["depths"][1]["depth"].is_null(), "outside the grid: {depth}");
        assert!(s.execute("solve.probe", &json!({"step": "Fill", "depth": {"axis": "q", "at": [[0.5, 0.0, 0.0]]}})).is_err());
        assert!(s.execute("solve.probe", &json!({"step": "Fill", "front": {"axis": "w"}})).is_err());
        assert!(s.execute("solve.probe", &json!({"step": "Fill", "front": {"end": "middle"}})).is_err());
        // Without a free surface neither the fill line nor the front exists.
        let mut plain = Session::default();
        couette(&mut plain);
        plain.execute("solve.fluid", &json!({})).unwrap();
        assert!(plain.execute("solve.probe", &json!({"step": "Shear", "front": {}})).is_err());
        assert!(plain.execute("solve.probe", &json!({"step": "Shear", "depth": {"at": [[0.06, 0.5, 0.06]]}})).is_err());
        assert!(
            plain
                .execute("solve.probe", &json!({"step": "Shear", "line": {"from": [0.06, 0.06, 0.06], "to": [0.06, 0.9, 0.06], "field": "fill"}}))
                .is_err()
        );
        // A pressure face with a free surface is refused by name.
        s.execute("model.fluid_domain.boundary", &json!({"domain": "Channel", "at": "x_max", "condition": {"type": "pressure", "pressure": 0}}))
            .unwrap();
        let e = s.execute("solve.fluid", &json!({"step": "Fill"})).unwrap_err().to_string();
        assert!(e.contains("not supported yet") && e.contains("free surface"), "{e}");
    }

    /// Each way to stop a run early ends it after its first chunk, between two saves, with a
    /// normal reply; resumed, it gives the uninterrupted run's reply (#909).
    #[test]
    fn a_stopped_fluid_run_resumes_to_the_uninterrupted_one() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-fluid-stop-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (path, file) = (dir.join("couette.restart"), dir.join("stop"));
        std::fs::write(&file, "").unwrap();
        let mut base = Session::default();
        couette(&mut base);
        let normal = base.clone().execute("solve.fluid", &json!({"backend": "cpu"})).unwrap();
        for (key, value) in [("max_seconds", json!(1e-9)), ("stop_file", json!(file))] {
            let _ = std::fs::remove_file(&path);
            let mut s = base.clone();
            let mut request = json!({"backend": "cpu", "checkpoint": path, "checkpoint_every": 1_000_000});
            request[key] = value.clone();
            let r = s.execute("solve.fluid", &request).unwrap();
            let steps = r["steps"].as_u64().unwrap();
            assert_eq!((&r["execution"], &r["stop"]["reason"], &r["stop"]["by"]), (&json!("stopped"), &json!("budget"), &json!(key)), "{r}");
            assert!(steps > 0 && r["stop"]["planned_steps"] == normal["steps"] && json!(steps) != normal["steps"], "{r}");
            assert_eq!((&r["stop"]["steps"], &r["last_checkpoint"]["step"], &r["stop"]["resumable"]), (&json!(steps), &json!(steps), &json!(true)));
            assert!(r["warnings"].to_string().contains("stopped early"), "{r}");
            assert!(s.model == base.model, "a stop changes no definition");
            let resume = json!({"backend": "cpu", "checkpoint": path, "checkpoint_every": 1_000_000, "resume": true});
            let mut resumed = base.clone().execute("solve.fluid", &resume).unwrap();
            assert_eq!((&resumed["resumed_from"], &resumed["already_complete"]), (&json!(steps), &json!(false)));
            for key in ["checkpoint_every", "last_checkpoint", "resumed_from", "checkpoint_solver_bytes", "already_complete"] {
                resumed.as_object_mut().unwrap().remove(key);
            }
            resumed["provenance"]["checkpoint_identity"] = Value::Null;
            assert_eq!(resumed, normal, "{key}");
            // Without a checkpoint the partial result is the same, and nothing holds it. The live
            // counts end at the step the run stopped at.
            let progress = fieldcraft_model::progress::Progress::new();
            let r = fieldcraft_model::progress::scoped(Some(progress.clone()), || {
                base.clone().execute("solve.fluid", &json!({"backend": "cpu", key: value})).unwrap()
            });
            assert_eq!(json!(progress.live().steps), json!(steps));
            assert_eq!((&r["steps"], &r["stop"]["resumable"]), (&json!(steps), &json!(false)), "{r}");
        }
        // Rules that are not met change nothing.
        let later = json!({"backend": "cpu", "max_seconds": 1e9, "stop_at": "9999-12-31T23:59:59Z", "stop_file": dir.join("none")});
        assert_eq!(base.clone().execute("solve.fluid", &later).unwrap(), normal);
        let mut confined = base;
        confined.file_access = fieldcraft_io::roots::Roots::new(Some(&dir), Some(&dir)).unwrap();
        let outside = dir.parent().unwrap().join("stop");
        assert!(confined.execute("solve.fluid", &json!({"stop_file": outside})).unwrap_err().to_string().contains("outside"));
        for f in [&path, &file] {
            let _ = std::fs::remove_file(f);
        }
        let _ = std::fs::remove_dir(&dir);
    }

    /// #908: health samples are in the reply, a stop limit ends the run, and what is not supported is refused.
    #[test]
    fn a_fluid_solve_samples_its_health_and_stops_at_a_limit() {
        let mut s = Session::default();
        couette(&mut s);
        let plain = s.execute("solve.fluid", &json!({"backend": "cpu"})).unwrap();
        assert!(plain.get("health").is_none());
        let mut r = s.execute("solve.fluid", &json!({"backend": "cpu", "health": {"growth": {}}})).unwrap();
        let health = r.as_object_mut().unwrap().remove("health").unwrap();
        // The positions add the length unit to the units the reply names.
        let mut bare = plain.clone();
        for reply in [&mut r, &mut bare] {
            reply.as_object_mut().unwrap().remove("units");
        }
        assert_eq!(r, bare, "sampling changes nothing else");
        assert!(health["stop"].is_null() && health["samples"].as_u64().is_some_and(|n| n >= 8), "{health}");
        let largest = &health["mach"]["largest"];
        let mach = largest["value"].as_f64().unwrap();
        assert!(mach > 0.0 && largest["position"].as_array().is_some_and(|p| p.len() == 3) && largest["cell"][0].is_u64(), "{health}");

        let progress = std::sync::Arc::new(fieldcraft_model::progress::Progress::default());
        let params = json!({"backend": "cpu", "health": {"every": 1, "mach": {"stop": 0.5 * mach}}});
        let r = fieldcraft_model::progress::scoped(Some(progress.clone()), || s.execute("solve.fluid", &params)).unwrap();
        assert_eq!(json!(progress.live().steps), r["steps"], "the monitor ends at the step it stopped at");
        assert_eq!((&r["execution"], &r["health"]["stop"]["rule"]), (&json!("diverged"), &json!("limit")), "{r}");
        assert_eq!(r["health"]["stop"]["step"], r["steps"]);
        // A time budget ends a healthy run as it ends any other, with the samples so far.
        let r = s.execute("solve.fluid", &json!({"backend": "cpu", "max_seconds": 1e-9, "health": {"every": 1}})).unwrap();
        assert_eq!((&r["execution"], &r["stop"]["by"]), (&json!("stopped"), &json!("max_seconds")), "{r}");
        assert!(r["health"]["stop"].is_null() && r["health"]["samples"].as_u64().is_some_and(|n| n > 0), "{r}");
        assert!(r["steps"].as_u64() < plain["steps"].as_u64());
        for bad in [
            json!({"every": 0}),
            json!({"every": -5}),
            json!({"mach": {"stop": -1}}),
            json!({"mach": {"warn": 0.3, "stop": 0.2}}),
            json!({"growth": {"window": 2}}),
            json!({"growth": {"window": 1_000_000_000_u64}}),
            json!({"viscosity": {}}),
            json!(true),
        ] {
            assert!(s.execute("solve.fluid", &json!({"backend": "cpu", "health": bad})).is_err(), "{bad}");
        }
        assert!(s.execute("solve.fluid", &json!({"backend": "gpu", "health": {}})).is_err());
    }

    /// A checkpoint's identity holds the health settings read, so the same ones written another way resume it.
    #[test]
    fn health_settings_written_two_ways_are_one_set_of_settings() {
        let read = |h: Value| json!(health_of(&json!({"health": h})).unwrap());
        assert_eq!(read(json!({"growth": {}})), read(json!({"mach": {}, "growth": {"window": 8, "horizon": null}})));
        assert_ne!(read(json!({"growth": {}})), read(json!({"growth": {"window": 10}})));
        assert_ne!(read(json!({})), read(json!({"mach": {"stop": 0.3}})));
    }

    #[test]
    fn cpu_checkpoints_report_the_actual_path_and_refuse_changed_inputs_and_roots() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-cpu-checkpoint-command-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("couette.restart");
        // Clear only this test's exact previous output, if an earlier test process stopped.
        let _ = std::fs::remove_file(&path);
        let mut s = Session::default();
        couette(&mut s);
        let normal = s.execute("solve.fluid", &json!({"backend":"cpu","threads":3})).unwrap();
        assert_eq!(normal["execution"], "completed");
        assert!(normal.get("validation").is_none());
        assert!(normal["validity"]["samples"].as_array().is_some_and(|s| !s.is_empty()));
        assert_eq!(normal["validity"]["max_field_samples"], 258);
        let peak = normal["validity"]["extrema"]["mach_max"].as_f64();
        assert!(peak.is_some_and(|m| m > 0.0), "{normal}");
        assert_eq!(normal["max_mach"].as_f64(), peak, "{normal}");
        assert_eq!(normal["mach_basis"], "lattice", "an LBM run's Mach numbers are lattice Mach numbers: {normal}");
        assert!(normal["max_lattice_speed"].as_f64().zip(peak).is_some_and(|(u, m)| (u * 3f64.sqrt() - m).abs() < 1e-12), "{normal}");
        assert!(normal["validity"]["field_every_steps"].as_u64().is_some_and(|n| n > 0));
        let base = s.clone();
        let request = json!({"backend":"cpu","threads":3,"checkpoint":path,"checkpoint_every":113});
        for resume in [false, true] {
            let missing_cadence = json!({"backend":"cpu","checkpoint":path,"resume":resume});
            assert!(s.clone().execute("solve.fluid", &missing_cadence).unwrap_err().to_string().contains("explicit checkpoint_every"));
            assert!(!path.exists(), "missing storage policy is refused before any checkpoint is written");
        }
        let unsupported = json!({"backend":"gpu","checkpoint":path,"checkpoint_every":113});
        assert!(s.clone().execute("solve.fluid", &unsupported).unwrap_err().to_string().contains("CPU fluid solves only"));
        assert!(!path.exists(), "GPU restart is refused before touching the destination");
        let saved = s.execute("solve.fluid", &request).unwrap();
        assert_eq!(saved["checkpoint_every"], 113);
        assert!(saved["last_checkpoint"]["path"].as_str().unwrap().ends_with("couette.restart"));
        assert!(path.is_file());
        assert!(saved["checkpoint_solver_bytes"].as_u64() > saved["memory"]["total_bytes"].as_u64());
        let mut resume = request.clone();
        resume["resume"] = json!(true);
        resume["checkpoint_every"] = json!(127);
        let mut fresh = base.clone();
        let resumed = fresh.execute("solve.fluid", &resume).unwrap();
        assert_eq!(resumed["resumed_from"], saved["last_checkpoint"]["step"]);
        let mut comparable = resumed.clone();
        // Runs that may resume one another name the same checkpoint identity.
        let identity = saved["provenance"]["checkpoint_identity"].as_str().unwrap();
        assert!(identity.len() == 64 && identity.bytes().all(|b| b.is_ascii_hexdigit()), "{identity}");
        assert_eq!(resumed["provenance"], saved["provenance"]);
        assert_eq!(comparable["provenance"]["checkpoint_identity"].take(), identity);
        assert_eq!((&normal["provenance"]["backend"], &normal["provenance"]["threads"]), (&json!("cpu"), &json!(3)));
        assert_eq!(resumed["already_complete"], true);
        for key in ["checkpoint_every", "last_checkpoint", "resumed_from", "checkpoint_solver_bytes", "already_complete"] {
            comparable.as_object_mut().unwrap().remove(key);
        }
        assert_eq!(comparable, normal, "all ordinary result quantities preserved");
        resume["threads"] = json!(2);
        let other_threads = base.clone().execute("solve.fluid", &resume).unwrap();
        assert_eq!(other_threads["resumed_from"], saved["last_checkpoint"]["step"]);
        for key in ["max_speed", "final_max_speed", "mass", "forces", "stop"] {
            assert_eq!(other_threads[key], normal[key], "thread count does not change {key}");
        }
        resume["threads"] = json!(3);
        let mut changed = base.clone();
        changed
            .execute("model.fluid_domain.boundary", &json!({"domain":"Gap","at":"y_max","condition":{"type":"moving_wall","velocity":[0.11,0,0]}}))
            .unwrap();
        assert!(changed.execute("solve.fluid", &resume).unwrap_err().to_string().contains("differ"));
        let mut confined = base;
        confined.file_access = fieldcraft_io::roots::Roots::new(Some(&dir), Some(&dir)).unwrap();
        resume["checkpoint"] = json!(dir.parent().unwrap().join("outside-checkpoint-root.restart"));
        assert!(confined.execute("solve.fluid", &resume).unwrap_err().to_string().contains("outside"));
        assert!(!dir.parent().unwrap().join("outside-checkpoint-root.restart").exists());
        std::fs::remove_file(path).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    /// #590: `max_speed` is the largest speed of all frames (the start-up may pass the final
    /// state), with its time; `final_max_speed` the last frame's.
    #[test]
    fn the_fluid_summary_reports_the_largest_speed_of_all_frames() {
        let mut r = crate::flow::tests::channel();
        let mut surge = r.frames[1].clone();
        surge.time = 0.5;
        surge.velocity[0] = [30.0, 40.0, 0.0];
        r.frames.insert(1, surge);
        let summary = fluid_summary(&r, &fieldcraft_model::DisplaySystem::default());
        assert_eq!((summary["max_speed"].as_f64(), summary["max_speed_time"].as_f64()), (Some(50.0), Some(0.5)), "{summary}");
        // The last frame's fastest cell: x = 9 of ten cells, speed 10.
        assert_eq!(summary["final_max_speed"].as_f64(), Some(10.0), "{summary}");
        // With an inlet and an outlet on the x faces, their layers (x = 0 and 9) are left out.
        r.open_faces[0] = true;
        r.open_faces[1] = true;
        assert_eq!(fluid_summary(&r, &fieldcraft_model::DisplaySystem::default())["final_max_speed"].as_f64(), Some(9.0));
        let values = crate::flow::cell_values(&r, crate::results::Field::Velocity, r.frames.last().unwrap()).unwrap();
        assert_eq!(crate::flow::interior_range(&r, &values).map(|(lo, hi)| (lo.1, hi.1)), Some((2.0, 9.0)));
    }

    #[test]
    fn solve_a_fluid_step_and_probe_its_fields_and_wall_forces() {
        let mut s = Session::default();
        couette(&mut s);
        let journal = s.journal.len();
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        assert_eq!(r["step"], "Shear");
        assert_eq!(r["frames"].as_array().unwrap().len(), 5, "{r}");
        s.execute("results.frame", &json!({"step": "Shear", "frame": 4})).unwrap();
        let contour = s.execute("results.contour", &json!({"step": "Shear", "field": "velocity", "range": "auto"})).unwrap();
        assert_eq!(r["final_max_speed"], contour["contour"]["range"]["max"]["value"], "{r}: {contour}");
        assert_eq!(r["units"]["velocity"], "mm/s");
        assert!((r["tau"].as_f64().unwrap() - 1.0).abs() < 1e-3, "the automatic time step keeps τ ≤ 1: {r}");
        assert!(r["mass"]["relative_change"].as_f64().unwrap().abs() < 1e-12, "{r}");
        assert_eq!(s.journal.len(), journal, "solving does not change the model");
        // The wall shear μ U / H over the wall's area 0.125².
        let bottom = r["forces"].as_array().unwrap().iter().find(|f| f["name"] == "y_min").unwrap();
        let expected = 0.1 * 0.1 / 1.0 * 0.125 * 0.125;
        assert!((bottom["mean"][0].as_f64().unwrap() / expected - 1.0).abs() < 1e-3, "{bottom}");
        assert_eq!(r["collision"], "trt", "{r}");
        assert!(r["wall_links"].is_null(), "halfway walls have no interpolated links: {r}");
        // Interpolated walls reach the solver: the box's faces stay halfway (the same shear,
        // bit for bit), and the reply counts the obstacles' links (none here).
        s.execute(
            "model.step.edit",
            &json!({"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4, "walls": "interpolated"}}),
        )
        .unwrap();
        let ri = s.execute("solve.fluid", &json!({})).unwrap();
        assert_eq!(
            ri["wall_links"],
            json!({"interpolated": 0, "halfway_no_second_node": 0, "halfway_no_crossing": 0, "quadratic": 0, "linear_moving_wall": 0, "linear_too_few_nodes": 0}),
            "{ri}"
        );
        assert_eq!(ri["forces"], r["forces"], "{ri}");
        assert!(
            s.execute(
                "model.step.edit",
                &json!({"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "walls": "curved"}})
            )
            .is_err()
        );
        // The regularised collision gives the same linear flow and wall shear, and says so.
        s.execute(
            "model.step.edit",
            &json!({"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4, "collision": "regularized"}}),
        )
        .unwrap();
        let rr = s.execute("solve.fluid", &json!({})).unwrap();
        assert_eq!(rr["collision"], "regularized", "{rr}");
        let bottom = rr["forces"].as_array().unwrap().iter().find(|f| f["name"] == "y_min").unwrap();
        assert!((bottom["mean"][0].as_f64().unwrap() / expected - 1.0).abs() < 1e-3, "{bottom}");
        assert!(
            s.execute(
                "model.step.edit",
                &json!({"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "collision": "bgk"}})
            )
            .is_err()
        );
        // So does the hybrid collision; σ out of (0, 1] is refused, "dynamic" needs a subgrid
        // model, and with Vreman's (zero in this laminar shear: σ = 1) gives the same shear.
        let edit = |s: &mut Session, sigma: Value| {
            s.execute(
                "model.step.edit",
                &json!({"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4, "collision": "hrr", "sigma": sigma}}),
            )
        };
        edit(&mut s, json!(0.9)).unwrap();
        let hrr = s.execute("solve.fluid", &json!({})).unwrap();
        assert_eq!(hrr["collision"], "hrr", "{hrr}");
        let bottom = hrr["forces"].as_array().unwrap().iter().find(|f| f["name"] == "y_min").unwrap();
        assert!((bottom["mean"][0].as_f64().unwrap() / expected - 1.0).abs() < 1e-3, "{bottom}");
        for bad in [json!(0), json!(1.5), json!(-1), json!("static"), json!([1])] {
            let e = edit(&mut s, bad.clone()).unwrap_err().to_string();
            assert!(e.contains("sigma") || e.contains("σ"), "{bad}: {e}");
        }
        edit(&mut s, json!("dynamic")).unwrap();
        let e = s.execute("solve.fluid", &json!({})).unwrap_err().to_string();
        assert!(e.contains("dynamic σ") && e.contains("`turbulence`"), "{e}");
        s.execute(
            "model.step.edit",
            &json!({"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4, "collision": "hrr", "sigma": "dynamic",
                "turbulence": {"type": "vreman", "constant": 0.18}}}),
        )
        .unwrap();
        let dynamic = s.execute("solve.fluid", &json!({})).unwrap();
        let bottom = dynamic["forces"].as_array().unwrap().iter().find(|f| f["name"] == "y_min").unwrap();
        assert!((bottom["mean"][0].as_f64().unwrap() / expected - 1.0).abs() < 1e-3, "{bottom}");
        assert_eq!(dynamic["eddy_viscosity_ratio"], 0.0, "{dynamic}");
        edit(&mut s, json!(0.9)).unwrap();
        s.execute("solve.fluid", &json!({})).unwrap();

        let probe = s.execute("solve.probe", &json!({"step": "Shear", "points": [[0.06, 0.5625, 0.06], [5, 5, 5]]})).unwrap();
        let u = probe["points"][0]["velocity"][0].as_f64().unwrap();
        assert!((u - 0.05625).abs() < 1e-5, "{probe}");
        assert!(probe["points"][1]["cell"].is_null());
        let first = s.execute("solve.probe", &json!({"step": "Shear", "points": [[0.06, 0.5625, 0.06]], "frame": 0})).unwrap();
        assert_eq!(first["points"][0]["velocity"][0], 0.0, "the initial frame is at rest");
        let h = s.execute("solve.probe", &json!({"step": "Shear", "forces": ["y_min", "y_max"]})).unwrap();
        assert_eq!(h["forces"].as_array().unwrap().len(), 2);
        assert_eq!(h["times"].as_array().unwrap().len(), h["forces"][0]["force"].as_array().unwrap().len());

        // An edit makes the result stale; the step solves again.
        s.execute(
            "model.fluid_domain.boundary",
            &json!({"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.2, 0, 0]}}),
        )
        .unwrap();
        assert!(s.execute("solve.probe", &json!({"step": "Shear", "points": [[0, 0, 0]]})).is_err());
        // The domain cannot go while a step uses it; the material cannot lose its fluid behaviour.
        assert!(s.execute("model.fluid_domain.delete", &json!({"name": "Gap"})).is_err());
        assert!(s.execute("model.material.edit", &json!({"name": "Oil", "density": 1.0})).is_err());
        // A structural step is not a fluid one, and a fluid step is not written to decks.
        assert!(s.execute("solve.static", &json!({"step": "Shear"})).is_err());
        for format in ["abaqus", "nastran", "lsdyna"] {
            let e = s.execute("deck.write", &json!({"format": format, "path": "/no/such/dir/x.deck"})).unwrap_err().to_string();
            assert!(e.contains("fluid step"), "{format}: {e}");
        }
    }

    /// A pressure outlet made convective through the boundary command solves, and the model keeps
    /// the choice; a uniform outlet does not write it.
    #[test]
    fn a_convective_outlet_is_set_by_command_and_solves() {
        let mut s = Session::default();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [2, 1, 0.125], "spacing": 0.125,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.1, 0, 0], "profile": "parabolic"}, "x_max": {"type": "pressure", "pressure": 0},
                    "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Duct", "steps": 200, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        let faces = |s: &Session| serde_json::to_value(s.model.fluid_domain("Duct").unwrap().faces).unwrap();
        assert_eq!(faces(&s)["x_max"], json!({"type": "pressure", "pressure": 0.0}));
        s.execute(
            "model.fluid_domain.boundary",
            &json!({"domain": "Duct", "at": "x_max", "condition": {"type": "pressure", "pressure": 0, "outflow": "convective"}}),
        )
        .unwrap();
        assert_eq!(faces(&s)["x_max"], json!({"type": "pressure", "pressure": 0.0, "outflow": "convective"}));
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        assert!(r["max_speed"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{r}");
        let e = s.execute(
            "model.fluid_domain.boundary",
            &json!({"domain": "Duct", "at": "x_max", "condition": {"type": "pressure", "pressure": 0, "outflow": "sponge"}}),
        );
        assert!(e.is_err());
    }

    /// The box of `fieldcraft-lbm`'s characteristic outlet test (64 × 4 × 4 cells of 1 m, a
    /// uniform inlet at 0.05 m/s, periodic sides, TRT τ 0.55 at a time step of 1 s, 2000 steps,
    /// a frame every 100),
    /// started impulsively from rest, so the inlet sends a pressure wave down the box. In SI.
    fn acoustic_box(s: &mut Session) {
        let periodic = json!({"type": "periodic"});
        let script = json!([
            {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
            {"command": "model.material.create", "params": {"name": "Air", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.05 / 3.0}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Box", "material": "Air", "min": [0, 0, 0], "max": [64, 4, 4], "spacing": 1,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.05, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0},
                    "y_min": periodic, "y_max": periodic, "z_min": periodic, "z_max": periodic}}},
            {"command": "model.step.create", "params": {"name": "Ring", "procedure": {"type": "fluid", "domain": "Box", "end_time": 2000, "time_step": 1,
                "frames": 20, "collision": "trt"}}},
        ]);
        s.run_script(&script).unwrap();
    }

    /// The gauge pressure's RMS over the box in each frame of the last fluid solve, in Pa.
    fn pressure_rms(s: &Session) -> Vec<f64> {
        let StepResult::Fluid(r) = s.result("Ring").unwrap().as_ref() else { panic!("not a fluid result") };
        r.frames.iter().map(|f| (f.pressure.iter().map(|p| f64::from(*p).powi(2)).sum::<f64>() / f.pressure.len() as f64).sqrt()).collect()
    }

    /// `outflow: characteristic` set through the boundary command lets the start-up pressure wave
    /// out of the box, where the uniform outlet reflects it back and forth; the model keeps σ
    /// only when it is given, and refuses it out of range or with another outflow.
    #[test]
    fn a_characteristic_outlet_is_set_by_command_and_lets_the_start_up_wave_out() {
        let mut s = Session::default();
        acoustic_box(&mut s);
        let faces = |s: &Session| serde_json::to_value(s.model.fluid_domain("Box").unwrap().faces).unwrap();
        let set = |s: &mut Session, condition: Value| {
            s.execute("model.fluid_domain.boundary", &json!({"domain": "Box", "at": "x_max", "condition": condition}))
        };

        s.execute("solve.fluid", &json!({"backend": "cpu"})).unwrap();
        let uniform = pressure_rms(&s);

        let before = s.model.clone();
        for (condition, why) in [
            (json!({"type": "pressure", "pressure": 0, "outflow": "characteristic", "sigma": 0}), "above 0 and at most 1"),
            (json!({"type": "pressure", "pressure": 0, "outflow": "characteristic", "sigma": 1.5}), "above 0 and at most 1"),
            (json!({"type": "pressure", "pressure": 0, "outflow": "uniform", "sigma": 0.25}), "characteristic outflow only"),
            (json!({"type": "pressure", "pressure": 0, "sigma": 0.25}), "characteristic outflow only"),
            (json!({"type": "pressure", "pressure": 0, "outflow": "characteristic", "sigma": "a lot"}), ""),
        ] {
            let e = set(&mut s, condition.clone()).unwrap_err().to_string();
            assert!(e.contains(why), "{condition}: {e}");
            assert_eq!(s.model, before);
        }
        set(&mut s, json!({"type": "pressure", "pressure": 0, "outflow": "characteristic", "sigma": 0.5})).unwrap();
        assert_eq!(faces(&s)["x_max"], json!({"type": "pressure", "pressure": 0.0, "outflow": "characteristic", "sigma": 0.5}));
        set(&mut s, json!({"type": "pressure", "pressure": 0, "outflow": "characteristic"})).unwrap();
        assert_eq!(faces(&s)["x_max"], json!({"type": "pressure", "pressure": 0.0, "outflow": "characteristic"}));

        let r = s.execute("solve.fluid", &json!({"backend": "cpu"})).unwrap();
        assert_eq!(r["execution"], "completed", "{r}");
        let characteristic = pressure_rms(&s);
        for (k, (a, b)) in uniform.iter().zip(&characteristic).enumerate() {
            println!("frame {k}: pressure RMS {a:.3e} Pa uniform outlet, {b:.3e} Pa characteristic");
        }
        // The wave has left: over the last quarter of the run (frames every 100 steps, against the
        // mode's period of about 440, as the uniform outlet trades pressure for velocity), the
        // largest RMS left is below a twentieth of the uniform outlet's.
        let last = |v: &[f64]| v.iter().skip(15).fold(0.0_f64, |m, x| m.max(*x));
        let (a, b) = (last(&uniform), last(&characteristic));
        println!("last quarter: largest pressure RMS {a:.3e} Pa uniform outlet, {b:.3e} Pa characteristic");
        assert!(b < 0.05 * a, "{b} vs {a}");
    }

    /// A characteristic outflow steps on the CPU without checkpoints: `backend: gpu` and a
    /// checkpoint path are refused before anything runs or is written.
    #[test]
    fn a_characteristic_outlet_refuses_the_gpu_and_checkpoints_before_solving() {
        let mut s = Session::default();
        acoustic_box(&mut s);
        s.execute(
            "model.fluid_domain.boundary",
            &json!({"domain": "Box", "at": "x_max", "condition": {"type": "pressure", "pressure": 0, "outflow": "characteristic"}}),
        )
        .unwrap();
        let before = s.model.clone();
        for p in [json!({"backend": "gpu"}), json!({"backend": "gpu", "estimate": true})] {
            let e = s.execute("solve.fluid", &p).unwrap_err().to_string();
            assert!(e.contains("characteristic outflow (box face x_max) is not supported on the GPU"), "{p}: {e}");
        }
        let path = std::env::temp_dir().join(format!("fieldcraft-characteristic-{}.restart", std::process::id()));
        assert!(!path.exists());
        let e = s.execute("solve.fluid", &json!({"backend": "cpu", "checkpoint": path, "checkpoint_every": 10})).unwrap_err().to_string();
        assert!(e.contains("checkpoint of a characteristic outflow"), "{e}");
        assert!(!path.exists(), "a refused solve writes no checkpoint");
        assert_eq!(s.model, before);
        assert_eq!(s.solved_steps().count(), 0);
    }

    /// The outlet reflection check refuses a missing or out-of-range σ and bad frequencies at
    /// once, before any run (the run itself is the oracle case `characteristic-outlet-reflection`).
    #[test]
    fn the_outlet_reflection_check_refuses_bad_parameters_before_running() {
        let mut s = Session::default();
        let before = s.model.clone();
        for p in [
            json!({}),
            crate::schema::prefill(super::super::forms::OUTLET_REFLECTION, &json!({})),
            json!({"sigma": 0}),
            json!({"sigma": 1.5}),
            json!({"sigma": -0.25}),
            json!({"sigma": "0.25"}),
            json!({"sigma": 0.25, "omegas": [0.01, -1]}),
            json!({"sigma": 0.25, "omegas": [0.01, 4.0]}),
            json!({"sigma": 0.25, "omegas": ["fast"]}),
            json!({"sigma": 0.25, "omegas": 0.01}),
            json!({"sigma": 0.25, "omegas": vec![0.01; 17]}),
        ] {
            let started = std::time::Instant::now();
            assert!(s.execute("solve.outlet_reflection", &p).is_err(), "{p}");
            assert!(started.elapsed().as_secs_f64() < 0.5, "{p} ran");
        }
        assert_eq!(s.model, before);
    }

    /// The Couette gap with heat: the sliding top wall held at 1, the bottom at 0, the fluid's
    /// diffusivity k / (ρ c) = 0.1.
    pub(crate) fn heated_couette(s: &mut Session) {
        couette(s);
        heat_the_couette(s);
    }

    fn heat_the_couette(s: &mut Session) {
        s.execute(
            "model.material.edit",
            &json!({"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1},
            "thermal": {"conductivity": 0.1, "specific_heat": 1.0}}),
        )
        .unwrap();
        s.execute(
            "model.fluid_domain.edit",
            &json!({"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [0.125, 1, 0.125], "spacing": 0.125,
            "faces": {"x_min": {"type": "periodic"}, "x_max": {"type": "periodic"}, "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"},
                "y_max": {"type": "moving_wall", "velocity": [0.1, 0, 0]}},
            "thermal": {"initial_temperature": 0.5, "faces": {"y_min": {"type": "temperature", "value": 0}}}}),
        )
        .unwrap();
        s.execute("model.fluid_domain.thermal_boundary", &json!({"domain": "Gap", "at": "y_max", "condition": {"type": "temperature", "value": 1}}))
            .unwrap();
    }

    /// The heated Couette gap as a half model about its z_min face, a symmetry plane: the reply
    /// adds the whole model's totals, labelled, each wall's force doubled along the plane and
    /// cancelled across it, its heat doubled, the plane's own face left out. A wall velocity
    /// across the plane is warned about when it is set.
    #[test]
    fn a_half_model_reports_the_whole_models_totals() {
        let mut s = Session::default();
        heated_couette(&mut s);
        s.execute(
            "model.fluid_domain.edit",
            &json!({"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [0.125, 1, 0.125], "spacing": 0.125,
            "faces": {"x_min": {"type": "periodic"}, "x_max": {"type": "periodic"}, "z_min": {"type": "symmetry"}, "z_max": {"type": "slip"},
                "y_max": {"type": "moving_wall", "velocity": [0.1, 0, 0]}},
            "thermal": {"initial_temperature": 0.5, "faces": {"y_min": {"type": "temperature", "value": 0}, "y_max": {"type": "temperature", "value": 1}}}}),
        )
        .unwrap();
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        let whole = &r["whole_model"];
        assert_eq!((&whole["planes"], &whole["factor"]), (&json!(["z_min"]), &json!(2.0)), "{r}");
        assert!(whole["note"].as_str().unwrap().contains("whole symmetric model"), "{whole}");
        let named = |list: &Value, name: &str| list.as_array().unwrap().iter().find(|f| f["name"] == name).cloned();
        for wall in ["y_min", "y_max"] {
            let (half, all) = (named(&r["forces"], wall).unwrap(), named(&whole["forces"], wall).unwrap());
            for key in ["final", "mean"] {
                let (h, w) = (&half[key], &all[key]);
                assert_eq!((w[0].as_f64().unwrap(), w[1].as_f64().unwrap()), (2.0 * h[0].as_f64().unwrap(), 2.0 * h[1].as_f64().unwrap()), "{wall}");
                assert_eq!(w[2], 0.0, "{wall}: across the plane the mirror images cancel");
            }
            let (half, all) = (named(&r["heat"], wall).unwrap(), named(&whole["heat"], wall).unwrap());
            assert_eq!(all["mean"].as_f64().unwrap(), 2.0 * half["mean"].as_f64().unwrap(), "{wall}");
        }
        assert!(named(&whole["forces"], "z_min").is_none(), "the plane is inside the whole model");

        let reply = s
            .execute(
                "model.fluid_domain.boundary",
                &json!({"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.1, 0, 0.01]}}),
            )
            .unwrap();
        let warnings = reply["warnings"].as_array().unwrap();
        assert!(warnings.len() == 1 && warnings[0].as_str().unwrap().contains("symmetry plane z_min: the wall velocity on y_max"), "{reply}");
        let reply = s
            .execute(
                "model.fluid_domain.boundary",
                &json!({"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.1, 0, 0]}}),
            )
            .unwrap();
        assert!(reply.get("warnings").is_none(), "{reply}");
    }

    /// No whole model without a plane, nor when both faces of an axis are planes (a strip with
    /// no whole); a quarter model's factor is 4, and only the force along both planes is kept.
    #[test]
    fn the_whole_model_needs_planes_that_bound_it() {
        let summary = json!({"forces": [{"name": "F1", "body": "Pin", "final": [1.0, 2.0, 3.0], "mean": [1.0, 2.0, 3.0]}], "heat": [], "solids": [], "zones": []});
        assert!(whole_model(&summary, &[]).is_none());
        assert!(whole_model(&summary, &[BoxFace::YMin, BoxFace::YMax]).is_none());
        let quarter = whole_model(&summary, &[BoxFace::XMin, BoxFace::YMax]).unwrap();
        assert_eq!(quarter["factor"], 4.0);
        assert_eq!(quarter["forces"][0]["final"], json!([0.0, 0.0, 12.0]));
    }

    #[test]
    fn a_fluid_step_carries_heat_between_its_walls() {
        let mut s = Session::default();
        heated_couette(&mut s);
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        assert!(r["tau_thermal"].as_f64().unwrap() > 0.5, "{r}");
        assert!((r["temperature"]["min"].as_f64().unwrap() - 0.0625).abs() < 1e-6, "{r}");
        assert!((r["temperature"]["max"].as_f64().unwrap() - 0.9375).abs() < 1e-6, "{r}");
        // Conduction across the gap: k ΔT / H over the wall's area, out of the hot wall and
        // into the cold one.
        let expected = 0.1 * 1.0 / 1.0 * 0.125 * 0.125;
        let heat = r["heat"].as_array().unwrap();
        let cold = heat.iter().find(|h| h["name"] == "y_min").unwrap();
        let hot = heat.iter().find(|h| h["name"] == "y_max").unwrap();
        assert!((cold["mean"].as_f64().unwrap() / expected - 1.0).abs() < 1e-6, "{cold}");
        assert!((hot["mean"].as_f64().unwrap() / expected + 1.0).abs() < 1e-6, "{hot}");

        let probe = s.execute("solve.probe", &json!({"step": "Shear", "points": [[0.06, 0.5625, 0.06]]})).unwrap();
        assert!((probe["points"][0]["temperature"].as_f64().unwrap() - 0.5625).abs() < 1e-6, "{probe}");
        let h = s.execute("solve.probe", &json!({"step": "Shear", "heat": ["y_min", "y_max"]})).unwrap();
        assert_eq!(h["heat"].as_array().unwrap().len(), 2);
        assert_eq!(h["times"].as_array().unwrap().len(), h["heat"][0]["power"].as_array().unwrap().len());
        assert!(s.execute("solve.probe", &json!({"step": "Shear", "heat": ["nope"]})).is_err());
        // Along a line: the linear temperature and shear profiles, and the heat into each wall
        // from the temperature beside it, which for a linear profile is the wall's heat per area.
        let line = |field: &str, face: Option<&str>, from: [f64; 3], to: [f64; 3], count: u32| {
            let mut p = json!({"step": "Shear", "line": {"from": from, "to": to, "count": count, "field": field}});
            if let Some(f) = face {
                p["line"]["face"] = json!(f);
            }
            s.clone().execute("solve.probe", &p)
        };
        let t = line("temperature", None, [0.0625, 0.0625, 0.0625], [0.0625, 0.9375, 0.0625], 8).unwrap();
        assert!((t["line"]["max"]["temperature"].as_f64().unwrap() - 0.9375).abs() < 1e-6, "{t}");
        assert_eq!(t["line"]["max"]["xyz"], json!([0.0625, 0.9375, 0.0625]), "{t}");
        assert_eq!(t["line"]["temperature"].as_array().unwrap().len(), 8);
        let u = line("velocity_x", None, [0.0625, 0.0625, 0.0625], [0.0625, 0.9375, 0.0625], 8).unwrap();
        assert!((u["line"]["min"]["velocity"].as_f64().unwrap() - 0.1 * 0.0625).abs() < 1e-4, "{u}");
        let area = 0.125 * 0.125;
        for (face, y) in [("y_min", 0.0), ("y_max", 1.0)] {
            let q = line("wall_heat_flux", Some(face), [0.0625, y, 0.0625], [0.0625, y, 0.0625], 1).unwrap();
            let wall = heat.iter().find(|h| h["name"] == face).unwrap();
            let expected = wall["mean"].as_f64().unwrap() / area;
            let got = q["line"]["heat_flux"][0].as_f64().unwrap();
            assert!((got / expected - 1.0).abs() < 1e-5, "{face}: {got} vs {expected}");
        }
        assert!(line("wall_heat_flux", Some("x_min"), [0.0, 0.5, 0.0625], [0.0, 0.5, 0.0625], 1).is_err(), "a periodic face is no wall");
        assert!(line("wall_heat_flux", Some("y_min"), [0.0625, 0.1, 0.0625], [0.0625, 0.1, 0.0625], 1).is_err(), "off the wall");
        assert!(line("wall_heat_flux", None, [0.0625, 0.0, 0.0625], [0.0625, 0.0, 0.0625], 1).is_err(), "no face");
        assert!(line("vorticity", None, [0.0625, 0.0, 0.0625], [0.0625, 1.0, 0.0625], 2).is_err());
        assert!(line("speed", None, [0.0625, 0.0, 0.0625], [0.0625, 1.0, 0.0625], 0).is_err());
        // Hostile ends without a count: refused with the points' range, never an overflow.
        for to in [[1e300, 1e300, 1e300], [f64::MAX, 0.0, 0.0]] {
            let e = s.clone().execute("solve.probe", &json!({"step": "Shear", "line": {"from": [0, 0, 0], "to": to, "field": "speed"}}));
            assert!(e.as_ref().is_err_and(|e| e.to_string().contains("1 to 10000 points")), "{e:?}");
        }
        // A steady monitor's history is in the display units: the mean of the linear profile
        // from 0 to 1 °C is ½ °C (not 273.65 K), its heat in mW.
        let steady = json!({"tolerance": 1e-3, "monitors": [{"type": "mean_temperature"}, {"type": "heat", "faces": ["y_min"]}]});
        let mut t = s.clone();
        t.execute("model.step.create", &json!({"name": "Settle", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "steady": steady}}))
            .unwrap();
        let stop = t.execute("solve.fluid", &json!({"step": "Settle"})).unwrap()["stop"].clone();
        let last = stop["history"].as_array().unwrap().last().unwrap().clone();
        let mean = last["values"][2].as_f64().unwrap();
        assert!((mean - 0.5).abs() < 1e-3, "{stop}");
        assert!((last["values"][3].as_f64().unwrap() / expected - 1.0).abs() < 1e-2, "{stop}");
        assert_eq!((stop["units"]["mean_temperature"].as_str(), stop["units"]["heat y_min"].as_str()), (Some("°C"), Some("mW")), "{stop}");
        // With averaging (#664) the reply gives each quantity's statistics over the samples
        // averaged, in the display units: the mean temperature's mean in °C, its fluctuation (a
        // difference) in K, and nothing of the start-up.
        let averaged = json!({"tolerance": 1e-3, "monitors": [{"type": "mean_temperature"}], "averaging": {"start": 25}});
        t.execute("model.step.create", &json!({"name": "Mean", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "steady": averaged}}))
            .unwrap();
        let stop = t.execute("solve.fluid", &json!({"step": "Mean"})).unwrap()["stop"].clone();
        let averages = stop["averages"].as_array().unwrap();
        assert_eq!(averages.len(), stop["quantities"].as_array().unwrap().len(), "{stop}");
        let mean_t = averages.iter().find(|a| a["quantity"] == "mean_temperature").unwrap();
        assert_eq!((mean_t["unit"].as_str(), mean_t["rms_unit"].as_str()), (Some("°C"), Some("K")), "{mean_t}");
        assert_eq!(mean_t["from"], json!(25.0), "{mean_t}");
        assert!(mean_t["samples"].as_u64().unwrap() > 1, "{mean_t}");
        let [mean, rms, lo, hi] = ["mean", "rms", "min", "max"].map(|k| mean_t[k].as_f64().unwrap());
        // (A settled flow: the extremes are the mean to rounding.)
        assert!((mean - 0.5).abs() < 1e-3 && rms < 1e-3 && lo <= mean + 1e-9 && mean <= hi + 1e-9, "{mean_t}");

        // The thermal boundary needs the domain's heat settings; the material must keep its
        // heat properties while a domain carries heat.
        let isothermal = json!({"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [0.125, 1, 0.125], "spacing": 0.125});
        s.execute("model.fluid_domain.edit", &isothermal).unwrap();
        assert!(
            s.execute("model.fluid_domain.thermal_boundary", &json!({"domain": "Gap", "at": "y_max", "condition": {"type": "adiabatic"}})).is_err()
        );
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        assert!(r["temperature"].is_null() && r["heat"].as_array().unwrap().is_empty(), "{r}");
        assert!(s.execute("solve.probe", &json!({"step": "Shear", "heat": ["y_min"]})).is_err());
        heat_the_couette(&mut s);
        assert!(s.execute("model.material.edit", &json!({"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}})).is_err());
        // JSON has no NaN (`json!(f64::NAN)` is `null`): the model refuses one directly.
        let nan = ThermalCondition::Temperature { value: f64::NAN };
        assert!(s.model.set_fluid_thermal_boundary("Gap", FluidBoundary::Box(BoxFace::YMax), nan).is_err());
        let hostile = [
            json!({"domain": "Gap", "at": "y_max", "condition": {"type": "temperature", "value": "nan"}}),
            json!({"domain": "Gap", "at": "top", "condition": {"type": "temperature", "value": 1}}),
            json!({"domain": "Gap", "at": {"body": "Nope", "face": "F1"}, "condition": {"type": "temperature", "value": 1}}),
            json!({"domain": "Nope", "at": "y_max", "condition": {"type": "temperature", "value": 1}}),
            json!({"domain": "Gap", "at": "y_max", "condition": {"type": "oven"}}),
            json!({"domain": "Gap", "at": "y_max"}),
            json!(null),
        ];
        for p in &hostile {
            let before = s.model.clone();
            assert!(s.execute("model.fluid_domain.thermal_boundary", p).is_err(), "{p}");
            assert_eq!(s.model, before, "{p}");
        }
        // A finite flux the lattice cannot hold, or one on a periodic face, is refused by the
        // solve, not by the model.
        // (1e300 mW/mm² is 1e303 W/m²: finite in SI.)
        for (at, value) in [("y_max", 1e300), ("x_min", 1.0)] {
            let mut t = s.clone();
            t.execute("model.fluid_domain.thermal_boundary", &json!({"domain": "Gap", "at": at, "condition": {"type": "flux", "value": value}}))
                .unwrap();
            let r = t.execute("solve.fluid", &json!({}));
            assert!(r.is_err(), "{at}: {r:?}");
        }
    }

    /// #664: the averaged statistics of a steady report convert with their quantity: a mean
    /// temperature's mean and extremes are absolute temperatures (with the scale's offset), its
    /// root mean square a difference (without), the temperature residual a difference throughout,
    /// and each one comes back to SI exactly through the unit the reply names.
    #[test]
    fn averaged_monitor_statistics_convert_as_their_quantities() {
        use fieldcraft_lbm::{Average, SteadyReport, StopReason};
        use fieldcraft_model::units::{Preset, Quantity as Q};
        let average =
            |mean: f64, rms: f64| Average { from: 2.0, samples: 40, mean: vec![mean], rms: vec![rms], min: vec![mean - rms], max: vec![mean + rms] };
        let report = SteadyReport {
            reason: StopReason::Steady,
            tolerance: 1e-3,
            window: 1.0,
            quantities: vec!["velocity".into(), "temperature".into(), "mean_temperature".into(), "heat y_min".into()],
            samples: vec![],
            message: None,
            // SI: 0.25 m/s ± 0.01, a residual of 5 K ± 0.5, 300 K ± 2 and 1.5 W ± 0.1.
            averages: vec![average(0.25, 0.01), average(5.0, 0.5), average(300.0, 2.0), average(1.5, 0.1)],
        };
        let stats = fieldcraft_lbm::FluidStats {
            validity: None,
            cells: 1,
            fluid_cells: 1,
            steps: 1,
            time_step: 1.0,
            end_time: 1.0,
            tau_plus: 0.6,
            tau_minus: 0.6,
            magic: 0.25,
            collision: fieldcraft_model::Collision::Trt,
            shear_dependent_tau: None,
            velocity: 1.0,
            lattice_velocity: 0.1,
            mach: 0.17,
            cell_updates: 1,
            backend: "cpu".into(),
            tau_thermal: None,
            eddy_viscosity_ratio: None,
            frozen: None,
            free_surface: None,
            wall_links: None,
        };
        // Per preset: the mean temperature's mean and rms, and the residual's mean, as shown.
        for (preset, mean_t, rms_t, residual, units) in [
            (Preset::MKgS, 300.0, 2.0, 5.0, ("K", "K")),
            (Preset::MmTonneS, 26.85, 2.0, 5.0, ("°C", "K")),
            (Preset::InLbfS, 80.33, 3.6, 9.0, ("°F", "°F")),
        ] {
            let display = DisplaySystem::new(preset);
            let stop = steady_summary(&report, &stats, &display);
            let a = |k: usize| stop["averages"][k].clone();
            let close = |v: &Value, x: f64| (v.as_f64().unwrap() - x).abs() < 1e-9 * x.abs().max(1.0);
            assert!(close(&a(2)["mean"], mean_t) && close(&a(2)["rms"], rms_t), "{preset:?}: {}", a(2));
            assert_eq!((a(2)["unit"].as_str(), a(2)["rms_unit"].as_str()), (Some(units.0), Some(units.1)), "{preset:?}");
            assert!(close(&a(1)["mean"], residual) && a(1)["unit"] == a(1)["rms_unit"], "{preset:?}: {}", a(1));
            // Back to SI through the named units: absolute for the mean and extremes, a
            // difference for the root mean square.
            let back = |v: &Value, q: Q| display.to_si(q, v.as_f64().unwrap()).unwrap();
            for (k, q, si) in [(0, Q::Velocity, 0.25), (1, Q::TemperatureDifference, 5.0), (2, Q::Temperature, 300.0), (3, Q::Power, 1.5)] {
                let rms = report.averages[k].rms[0];
                let spread = if q == Q::Temperature { Q::TemperatureDifference } else { q };
                assert!((back(&a(k)["mean"], q) - si).abs() < 1e-9 * si, "{preset:?} {k}: {}", a(k));
                assert!((back(&a(k)["min"], q) - (si - rms)).abs() < 1e-9 * si, "{preset:?} {k}: {}", a(k));
                assert!((back(&a(k)["max"], q) - (si + rms)).abs() < 1e-9 * si, "{preset:?} {k}: {}", a(k));
                assert!((back(&a(k)["rms"], spread) - rms).abs() < 1e-9 * rms, "{preset:?} {k}: {}", a(k));
                assert_eq!(a(k)["quantity"], json!(report.quantities[k]));
                assert_eq!((a(k)["from"].as_f64(), a(k)["samples"].as_u64()), (Some(2.0), Some(40)));
            }
        }
        // Without averaging there is nothing to report.
        let plain = SteadyReport { averages: vec![], ..report };
        assert_eq!(steady_summary(&plain, &stats, &DisplaySystem::default())["averages"], json!([]));
    }

    #[test]
    fn a_fluid_domain_takes_its_obstacles_from_the_open_design() {
        use fieldcraft_geometry::sample::{Plate, plate_design};
        let dir = std::env::temp_dir().join(format!("fieldcraft-fluid-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("plate.solidcraft");
        std::fs::write(&path, plate_design(&Plate::default()).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let [lo, hi] = [0, 1].map(|k| bodies[0]["bbox"][k].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect::<Vec<_>>());
        // A box 20 mm larger than the plate on every side, 5 mm cells: a viscous liquid (ν = 100 mm²/s) flowing along x.
        let min: Vec<f64> = lo.iter().map(|v| (v / 5.0).floor() * 5.0 - 20.0).collect();
        let max: Vec<f64> = hi.iter().map(|v| (v / 5.0).ceil() * 5.0 + 20.0).collect();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Tank", "material": "Water", "min": min, "max": max, "spacing": 5, "obstacles": ["Body1"],
                "faces": {"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Tank", "steps": 60, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.fluid", &json!({"step": "Flow"})).unwrap();
        assert!(r["fluid_cells"].as_u64().unwrap() < r["cells"].as_u64().unwrap(), "{r}");
        let on_plate: Vec<&Value> = r["forces"].as_array().unwrap().iter().filter(|f| f["body"] == "Body1").collect();
        assert!(!on_plate.is_empty(), "{r}");
        let faces = bodies[0]["faces"].as_array().unwrap();
        for f in &on_plate {
            assert!(faces.iter().any(|g| g["name"] == f["name"]), "forces are reported per named face: {f}");
        }
        let drag: f64 = on_plate.iter().map(|f| f["final"][0].as_f64().unwrap()).sum();
        assert!(drag > 0.0, "the flow pushes the plate downstream: {r}");
        // An obstacle that is not in the design.
        s.execute(
            "model.fluid_domain.edit",
            &json!({"name": "Tank", "material": "Water", "min": min, "max": max, "spacing": 5, "obstacles": ["Nope"]}),
        )
        .unwrap();
        assert!(s.execute("solve.fluid", &json!({})).is_err());
    }

    /// A duct 60 × 4 × 4 with walls around, periodic along x (a closed loop): a fan at x 2..4
    /// blowing +x and a filter at x 10..12 (Darcy, permeability 0.05), through commands.
    fn fan_duct(s: &mut Session) {
        let periodic = json!({"type": "periodic"});
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Air", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Duct", "material": "Air", "min": [0, 0, 0], "max": [60, 4, 4], "spacing": 1,
                "faces": {"x_min": periodic, "x_max": periodic},
                "porous": [{"name": "Grille", "min": [10, 0, 0], "max": [12, 4, 4], "axis": "x", "resistance": {"type": "darcy_forchheimer", "permeability": 0.05}}],
                "fans": [{"name": "Fan", "min": [2, 0, 0], "max": [4, 4, 4], "direction": "+x", "curve": [[0, 0.002], [1.0, 0]], "relaxation": 0.05}]}},
            {"command": "model.step.create", "params": {"name": "Blow", "procedure": {"type": "fluid", "domain": "Duct", "steps": 3000, "time_step": 1, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
    }

    /// A fan and grille ending at a symmetry plane report their shares of the whole zones.
    #[test]
    fn symmetry_zone_shares_reach_the_solve_reply() {
        let mut s = Session::default();
        fan_duct(&mut s);
        s.execute("model.fluid_domain.boundary", &json!({"domain": "Duct", "at": "z_min", "condition": {"type": "symmetry"}})).unwrap();
        s.execute(
            "model.step.edit",
            &json!({"name": "Blow", "procedure": {"type": "fluid", "domain": "Duct", "steps": 2, "time_step": 1, "frames": 2}}),
        )
        .unwrap();
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        for (zone, whole) in r["zones"].as_array().unwrap().iter().zip(r["whole_model"]["zones"].as_array().unwrap()) {
            assert_eq!(zone["share"], 0.5, "{zone}");
            assert_eq!(whole["name"], zone["name"]);
            assert_eq!(whole["flow"]["final"].as_f64().unwrap(), 2.0 * zone["flow"]["final"].as_f64().unwrap());
        }
        assert_eq!(r["zones"].as_array().unwrap().len(), 2);
        assert_eq!(r["whole_model"]["zones"].as_array().unwrap().len(), 2);
    }

    #[test]
    fn a_fan_drives_a_duct_through_a_grille_and_the_reply_reports_the_operating_point() {
        let mut s = Session::default();
        fan_duct(&mut s);
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        let zone = |name: &str| r["zones"].as_array().unwrap().iter().find(|z| z["name"] == name).cloned().unwrap();
        let (fan, grille) = (zone("Fan"), zone("Grille"));
        assert_eq!(fan["kind"], "fan");
        assert_eq!(grille["kind"], "porous");
        let q = fan["flow"]["final"].as_f64().unwrap();
        let rise = fan["pressure_rise"]["final"].as_f64().unwrap();
        assert!(q > 0.0 && rise > 0.0 && rise < 0.002, "{fan}");
        // On its curve: Δp = 0.002 (1 − Q).
        assert!((rise - 0.002 * (1.0 - q)).abs() < 0.01 * rise, "{fan}");
        // What goes through the fan goes through the filter.
        assert!((grille["flow"]["final"].as_f64().unwrap() / q - 1.0).abs() < 0.01, "{grille}");
        // The measured differences are between the fluid layers next to each zone, so they
        // include the duct's wall shear over t + Δx = 3 (G per length). Around the loop:
        // the fan loses G·3 between its push and what is measured, the filter adds G·3 to its
        // own loss, and the duct between them (60 − 2·3 = 54) loses the rest.
        let drop = grille["pressure_drop"]["final"].as_f64().unwrap();
        let measured = fan["measured_pressure_rise"]["final"].as_f64().unwrap();
        let g = (rise - measured) / 3.0;
        assert!(g > 0.0, "{fan}");
        assert!(((measured - drop) / 54.0 / g - 1.0).abs() < 0.01, "loop momentum balance: {fan} {grille}");
        // The filter's own loss is Darcy's (μ/K) u t at the mean velocity Q / 16 (linear, so
        // the duct's profile does not matter), t = 2, and dominates the filter's drop. What
        // remains above it (about 6%) is wall shear the duct's G does not cover: the filter
        // flattens the profile, which shears the walls harder inside it, and the flow redevelops
        // just after it. This is an integration bound; the precise check of the resistance law
        // is wall-free: `a_porous_plate_drops_the_pressure_by_the_darcy_forchheimer_law` in
        // crates/lbm/tests/zones.rs (within 0.5%).
        let darcy = 0.1 / 0.05 * (q / 16.0) * 2.0;
        assert!(((drop - 3.0 * g) / darcy - 1.0).abs() < 0.1, "filter loss {} vs Darcy {darcy}", drop - 3.0 * g);
        assert!(darcy > 0.5 * drop, "the filter, not the walls, dominates its drop: {darcy} of {drop}");
        assert!(r["mass"]["relative_change"].as_f64().unwrap().abs() < 1e-10, "{r}");

        // Hostile zones are refused and leave the model as it was.
        let before = s.model.clone();
        let fan_with = |patch: Value| {
            let mut f = json!({"name": "Fan", "min": [2, 0, 0], "max": [4, 4, 4], "direction": "+x", "curve": [[0, 0.002], [1.0, 0]]});
            if let (Some(f), Some(p)) = (f.as_object_mut(), patch.as_object()) {
                f.extend(p.clone());
            }
            json!({"name": "Duct", "material": "Air", "min": [0, 0, 0], "max": [20, 4, 4], "spacing": 1, "fans": [f]})
        };
        for patch in [
            json!({"curve": [[0, 1]]}),
            json!({"curve": [[0, 1], [0, 0]]}),
            json!({"curve": [[0, 1], [1, 2]]}),
            json!({"curve": [[-1, 1], [1, 0]]}),
            json!({"curve": [[0, -1], [1, -2]]}),
            json!({"curve": vec![[0.0, 1.0]; 2000]}),
            json!({"curve": "fast"}),
            json!({"direction": "up"}),
            json!({"relaxation": 0}),
            json!({"relaxation": 5}),
            json!({"min": [5, 0, 0], "max": [4, 4, 4]}),
            json!({"name": ""}),
        ] {
            assert!(s.execute("model.fluid_domain.edit", &fan_with(patch.clone())).is_err(), "{patch}");
            assert_eq!(s.model, before);
        }
        for porous in [
            json!({"name": "G", "min": [10, 0, 0], "max": [12, 4, 4], "axis": "x", "resistance": {"type": "loss_coefficient", "coefficient": -1}}),
            json!({"name": "G", "min": [10, 0, 0], "max": [12, 4, 4], "axis": "w", "resistance": {"type": "loss_coefficient", "coefficient": 1}}),
            json!({"name": "G", "min": [10, 0, 0], "max": [12, 4, 4], "axis": "x", "resistance": {"type": "darcy_forchheimer", "permeability": 0}}),
            json!({"name": "G", "min": [10, 0, 0], "max": [12, 4, 4], "axis": "x", "resistance": {"type": "darcy_forchheimer", "permeability": 1, "inertial": -3}}),
        ] {
            let p = json!({"name": "Duct", "material": "Air", "min": [0, 0, 0], "max": [20, 4, 4], "spacing": 1, "porous": [porous]});
            assert!(s.execute("model.fluid_domain.edit", &p).is_err(), "{p}");
            assert_eq!(s.model, before);
        }
        // A fan outside the box, or one too strong for any time step, is refused when the
        // step solves.
        let outside = fan_with(json!({"min": [30, 0, 0], "max": [31, 4, 4]}));
        s.execute("model.fluid_domain.edit", &outside).unwrap();
        let e = s.execute("solve.fluid", &json!({})).unwrap_err().to_string();
        assert!(e.contains("Fan"), "{e}");
        // A rise past what SI holds (f64::MAX MPa) is refused as it is given; a huge one that
        // holds, when the step solves.
        assert!(s.execute("model.fluid_domain.edit", &fan_with(json!({"curve": [[0, f64::MAX], [1, f64::MIN]]}))).is_err());
        s.execute("model.fluid_domain.edit", &fan_with(json!({"curve": [[0, 1e290], [1, -1e290]]}))).unwrap();
        assert!(s.execute("solve.fluid", &json!({})).is_err());
    }

    #[test]
    fn a_fluid_step_stops_at_steady_state_and_says_why() {
        let mut s = Session::default();
        couette(&mut s);
        let full = s.execute("solve.fluid", &json!({"step": "Shear"})).unwrap();
        assert!(full["stop"].is_null(), "{full}");
        let steady =
            json!({"tolerance": 1e-5, "window": 1, "monitors": [{"type": "force", "faces": ["y_min"]}, {"type": "mass_flow", "face": "x_max"}]});
        s.execute(
            "model.step.create",
            &json!({"name": "Settle", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4, "steady": steady}}),
        )
        .unwrap();
        let r = s.execute("solve.fluid", &json!({"step": "Settle"})).unwrap();
        let stop = &r["stop"];
        assert_eq!(stop["reason"], "steady", "{stop}");
        assert_eq!(stop["quantities"], json!(["velocity", "force y_min", "mass_flow x_max"]));
        assert_eq!(stop["steps"], r["steps"]);
        assert!(r["steps"].as_u64().unwrap() < full["steps"].as_u64().unwrap() / 2, "{r}");
        assert_eq!(r["frames"].as_array().unwrap().last(), Some(&r["end_time"]), "a frame at the stop: {r}");
        let history = stop["history"].as_array().unwrap();
        assert!(history[0]["changes"][0].is_null() && history.last().unwrap()["changes"][0].as_f64().unwrap() < 1e-5, "{stop}");
        // The wall shear μ U / H over the wall's area, as the full run gives it.
        let shear = history.last().unwrap()["values"][1][0].as_f64().unwrap();
        assert!((shear / (0.1 * 0.1 * 0.125 * 0.125) - 1.0).abs() < 1e-3, "{shear}");
        // The history is in the display units, which it names.
        assert_eq!(stop["units"], json!({"velocity": "mm/s", "force y_min": "N", "mass_flow x_max": "t/s"}), "{stop}");

        // Hostile rules are refused and leave the model as it was.
        let hostile = [
            json!({"tolerance": -1}),
            json!({"tolerance": 2}),
            json!({"tolerance": "tight"}),
            json!({"window": 0}),
            json!({"window": -1e308}),
            json!({"min_time": -1}),
            json!({"divergence": 0}),
            json!({"monitors": [{"type": "vorticity"}]}),
            json!({"monitors": [{"type": "force", "faces": []}]}),
            json!({"monitors": [{"type": "force", "faces": vec!["x_min"; 5000]}]}),
            json!({"monitors": [{"type": "mass_flow", "face": "top"}]}),
            json!({"monitors": vec![json!({"type": "mean_temperature"}); 500]}),
            json!({"monitors": 3}),
            json!({"oops": 1}),
            json!(7),
        ];
        for steady in &hostile {
            let before = s.model.clone();
            let p = json!({"name": "Bad", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "steady": steady}});
            assert!(s.execute("model.step.create", &p).is_err(), "{steady}");
            assert_eq!(s.model, before, "{steady}");
        }
        // Rules the model accepts but the flow cannot measure fail the solve, not the session.
        for (name, monitors) in [
            ("Ghost", json!([{"type": "force", "faces": [{"body": "Ghost", "face": "F1"}]}])),
            ("Cold", json!([{"type": "mean_temperature"}])),
            ("Huge", json!([{"type": "heat", "faces": ["y_min"]}])),
        ] {
            let steady = json!({"window": 1e300, "min_time": 1e300, "monitors": monitors});
            s.execute("model.step.create", &json!({"name": name, "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "steady": steady}}))
                .unwrap();
            assert!(s.execute("solve.fluid", &json!({"step": name})).is_err(), "{name}");
        }
        // A huge window and minimum time just run the full length.
        s.execute(
            "model.step.create",
            &json!({"name": "Long", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "steady": {"window": 1e300, "min_time": 1e300}}}),
        )
        .unwrap();
        let r = s.execute("solve.fluid", &json!({"step": "Long"})).unwrap();
        assert_eq!(r["stop"]["reason"], "max_time", "{r}");
        assert_eq!(r["steps"], full["steps"]);
    }

    /// #650: `max_cells`, `max_cell_updates` and `max_frame_bytes` may be raised above their
    /// defaults up to what the session's memory bound holds; above it, or with no bound, they are
    /// refused with what to change; the reply (and `estimate`) gives the run's memory.
    #[test]
    fn fluid_caps_raise_up_to_the_machine_bound_and_refusals_say_what_to_change() {
        let mut s = Session::default();
        s.limits.memory = 32_000_000_000;
        couette(&mut s);
        // Raised above the defaults, within the bound: the run solves and reports its memory.
        let r = s.execute("solve.fluid", &json!({"max_frame_bytes": 8e9, "max_cells": 20_000_000, "max_cell_updates": 2e12})).unwrap();
        let m = &r["memory"];
        assert_eq!((m["cells"].as_u64(), m["frames"].as_u64(), m["raised"].as_bool()), (Some(8), Some(5), Some(true)), "{m}");
        assert_eq!(m["frame_bytes"].as_u64(), Some(5 * 8 * 16), "{m}");
        assert_eq!(m["bound_bytes"].as_u64(), Some(32_000_000_000), "{m}");
        assert_eq!(m["ceilings"]["max_frame_bytes"].as_u64(), Some(32_000_000_000), "{m}");
        // Up to the ceilings exactly.
        let ceilings = m["ceilings"].clone();
        for key in ["max_cells", "max_cell_updates", "max_frame_bytes"] {
            let most = ceilings[key].as_u64().unwrap();
            let r = s.execute("solve.fluid", &json!({key: most, "estimate": true}));
            assert!(r.is_ok(), "{key} {most}: {r:?}");
            let e = s.execute("solve.fluid", &json!({key: most + 1, "estimate": true})).unwrap_err().to_string();
            assert!(e.contains("this machine allows") && e.contains("coarsen the spacing or write fewer frames"), "{key}: {e}");
        }
        // `estimate` alone solves nothing.
        let solved = s.solved_steps().count();
        let only = s.execute("solve.fluid", &json!({"estimate": true})).unwrap();
        assert!(only.get("frames").is_none() && only["memory"]["total_bytes"].as_u64() > Some(0), "{only}");
        assert_eq!(s.solved_steps().count(), solved);
        // Over the default cap: the error says how many frames fit and what to raise it to.
        let e = s.execute("solve.fluid", &json!({"max_frame_bytes": 300})).unwrap_err().to_string();
        assert!(e.contains("2 frames fit: set the step's `frames` to at most 1"), "{e}");
        assert!(e.contains("raise `max_frame_bytes` to 640 (this machine allows up to"), "{e}");
        let e = s.execute("solve.fluid", &json!({"max_cells": 5})).unwrap_err().to_string();
        assert!(e.contains("coarsen the spacing, or raise `max_cells` to 8"), "{e}");
        // Where the machine's memory is unknown, the caps keep their defaults.
        s.limits.memory = 0;
        let e = s.execute("solve.fluid", &json!({"max_frame_bytes": 2_000_000_001u64})).unwrap_err().to_string();
        assert!(e.contains("cannot be raised"), "{e}");
        assert!(s.execute("solve.fluid", &json!({"max_frame_bytes": 2e9, "estimate": true})).is_ok());
        // The estimate as the Solve dialog shows it.
        s.limits.memory = 32_000_000_000;
        let e = fluid_estimate(&s, &json!({"max_frame_bytes": 300})).unwrap();
        assert!(e.summary().starts_with("Memory: 5 frames × 8 cells: 0 MB of frames"), "{}", e.summary());
        assert!(e.summary().contains("Runs with raised caps may take up to 32.0 GB on this machine"), "{}", e.summary());
        assert!(e.problem.as_deref().is_some_and(|p| p.contains("frames fit")), "{e:?}");
    }

    #[test]
    fn solve_fluid_hostile_params_never_panic() {
        let mut s = Session::default();
        couette(&mut s);
        s.execute("solve.fluid", &json!({"step": "Shear"})).unwrap();
        let hostile = [
            json!({"max_seconds":0}),
            json!({"max_seconds":-1}),
            json!({"max_seconds":"long"}),
            json!({"stop_at":"soon"}),
            json!({"stop_at":"2001-01-01T00:00:00Z"}),
            json!({"stop_at":7}),
            json!({"stop_file":" "}),
            json!({"stop_file":3}),
            json!({"checkpoint_every":0}),
            json!({"checkpoint_every":1e300}),
            json!({"resume":true}),
            json!({"checkpoint":""}),
            json!({"checkpoint":3}),
            json!({"checkpoint":"flow.restart","resume":"yes"}),
            json!({"checkpoint":"flow.restart","checkpoint_every":64,"backend":"gpu"}),
            json!(null),
            json!({"step": 7}),
            json!({"step": "Nope"}),
            json!({"step": "Shear", "max_cells": 0}),
            json!({"step": "Shear", "max_cells": 1e300}),
            json!({"step": "Shear", "max_cells": 3}),
            json!({"step": "Shear", "max_steps": 3}),
            json!({"step": "Shear", "max_steps": -1}),
            json!({"step": "Shear", "max_cell_updates": 10}),
            json!({"step": "Shear", "max_cell_updates": 0.5}),
            json!({"step": "Shear", "max_frame_bytes": 16}),
            json!({"step": "Shear", "max_frame_bytes": "lots"}),
            json!({"step": "Shear", "max_frame_bytes": 1e300}),
            json!({"step": "Shear", "max_frame_bytes": -2e9}),
            json!({"step": "Shear", "max_frame_bytes": 2.5e9 + 0.5}),
            json!({"step": "Shear", "max_frame_bytes": u64::MAX}),
            json!({"step": "Shear", "max_cells": f64::MAX}),
            json!({"step": "Shear", "max_cell_updates": u64::MAX}),
            json!({"step": "Shear", "estimate": "yes"}),
            json!({"step": "Shear", "points": [[1e308, -1e308, 0]]}),
            json!({"step": "Shear", "points": [[f64::MAX, 0, 0]], "frame": 1e300}),
            json!({"step": "Shear", "points": [[0, 0, 0]], "frame": 99}),
            json!({"step": "Shear", "points": null}),
            json!({"step": "Shear", "points": vec![[0, 0, 0]; 20_000]}),
            json!({"step": "Shear", "forces": ["nope"]}),
            json!({"step": "Shear", "forces": vec!["y_min"; 1000]}),
            json!({"step": "Shear", "forces": "y_min"}),
            json!({"step": "Shear", "heat": ["y_min"]}),
            json!({"step": "Shear", "heat": vec!["y_min"; 1000]}),
            json!({"step": "Shear", "heat": 3}),
            json!({"step": "Shear", "nodes": [1]}),
            json!({"step": "Shear", "threads": 0}),
            json!({"step": "Shear", "threads": 100000}),
            json!({"step": "Shear", "threads": null}),
            json!({"step": "Shear", "backend": "tpu"}),
            json!({"step": "Shear", "backend": 7}),
            // no device backend is registered in this test binary: an error, not a panic
            json!({"step": "Shear", "backend": "gpu"}),
        ];
        for id in ["solve.fluid", "solve.probe", "solve.static", "solve.frequency"] {
            for p in &hostile {
                let mut t = s.clone();
                let before = t.model.clone();
                let results = t.solved_steps().count();
                if t.execute(id, p).is_err() {
                    assert_eq!(t.model, before);
                    assert_eq!(t.solved_steps().count(), results, "{id} {p}");
                }
            }
        }
    }

    /// A cantilever twisted and bent through a coupled reference point in a nonlinear step,
    /// typed in mm-t-s-N-MPa and in m-kg-s-N-Pa: the same model (stored in SI), so the same
    /// increments, iterations and convergence measures.
    #[test]
    fn a_coupled_nonlinear_step_converges_the_same_in_either_display_system() {
        let script = |system: &str, mm: f64, mpa: f64| {
            let (l, w) = (0.2 * mm, 0.02 * mm);
            let corners = json!([[0, 0, 0], [l, 0, 0], [l, w, 0], [0, w, 0], [0, 0, w], [l, 0, w], [l, w, w], [0, w, w]]);
            json!([
                {"command": "model.units", "params": {"system": system}},
                {"command": "mesh.block", "params": {"body": "Beam", "kind": "hex20", "corners": corners, "divisions": [4, 1, 1], "faces": {"6": "root", "4": "tip"}}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Beam"}]}},
                {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Beam", "face": "root"}]}},
                {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Beam", "face": "tip"}]}},
                {"command": "model.material.create", "params": {"name": "Rubber", "elastic": {"type": "isotropic", "young": 1e7 / mpa, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "beam", "set": "all", "material": "Rubber", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
                {"command": "model.reference_point.create", "params": {"name": "Tip", "xyz": [l, 0.5 * w, 0.5 * w]}},
                {"command": "model.coupling.create", "params": {"name": "end", "reference_point": "Tip", "set": "tip", "kind": "kinematic"}},
                {"command": "model.load.create", "params": {"name": "shear", "type": "force", "target": {"reference_point": "Tip"}, "vector": [0, 0, -1]}},
                {"command": "model.load.create", "params": {"name": "twist", "type": "moment", "target": {"reference_point": "Tip"}, "vector": [0.05 * mm, 0, 0]}},
                {"command": "model.step.create", "params": {"name": "Twist", "procedure": {"type": "nonlinear_static", "initial_increment": 0.5}, "boundary_conditions": ["clamp"], "loads": ["shear", "twist"]}},
                {"command": "solve.nonlinear", "params": {"step": "Twist"}}
            ])
        };
        let solve = |system: &str, mm: f64, mpa: f64| {
            let mut s = Session::default();
            let out = s.run_script(&script(system, mm, mpa)).unwrap();
            (out.last().cloned().unwrap(), s.model)
        };
        let (millimetres, a) = solve("mm-t-s-N-MPa", 1000.0, 1e6);
        let (metres, b) = solve("m-kg-s-N-Pa", 1.0, 1.0);
        assert_eq!(b.display_units().map(|u| u.preset()), Some(fieldcraft_model::units::Preset::MKgS));
        assert_eq!(a.display_units().map(|u| u.preset()), Some(fieldcraft_model::units::Preset::MmTonneS), "the model keeps its display system");
        let iterations =
            |r: &Value| r["increments"].as_array().unwrap().iter().map(|i| i["iterations"].as_array().unwrap().len()).collect::<Vec<_>>();
        assert!(iterations(&millimetres).iter().all(|n| *n > 2), "{millimetres}");
        assert_eq!(iterations(&millimetres), iterations(&metres));
        // The same convergence measures, but for round-off: the block is meshed in the geometry's
        // millimetres from corners typed in either system.
        let measures = |r: &Value| -> Vec<f64> {
            let increments = r["increments"].as_array().unwrap();
            increments
                .iter()
                .flat_map(|i| i["iterations"].as_array().unwrap().iter())
                .flat_map(|it| [&it["force"], &it["displacement"]])
                .map(|v| v.as_f64().unwrap())
                .collect()
        };
        for (x, y) in measures(&millimetres).iter().zip(measures(&metres)) {
            assert!((x - y).abs() <= 1e-6 * x.abs().max(y.abs()) + 1e-12, "{x} vs {y}");
        }
    }

    #[test]
    fn solve_and_probe_a_coupled_reference_point() {
        // The defined bar: a force on a reference point kinematically coupled to the free end.
        let mut s = Session::default();
        crate::cmd::define::tests::defined_bar(&mut s);
        let r = s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let rp = &r["reference_points"][0];
        assert_eq!(rp["name"], "RP", "{r}");
        assert!(rp["displacement"][2].as_f64().unwrap() < 0.0, "{r}");
        assert!((r["reaction_total"][2].as_f64().unwrap() - 100.0).abs() < 1e-6, "{r}");
        let label = rp["label"].as_u64().unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [label, 1]})).unwrap();
        assert_eq!(probe["nodes"][0]["reference_point"], "RP", "{probe}");
        assert_eq!(probe["nodes"][0]["displacement"].as_array().unwrap().len(), 6, "{probe}");
        assert!(probe["nodes"][1]["reaction"].is_array(), "{probe}");
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let shape = s.execute("solve.probe", &json!({"step": "Modes", "nodes": [label], "mode": 1})).unwrap();
        assert_eq!(shape["nodes"][0]["shape"].as_array().unwrap().len(), 6, "{shape}");
        for p in [json!({"step": "Bend", "nodes": [label, label, 0]}), json!({"step": "Modes", "nodes": [label], "mode": 99})] {
            assert!(s.execute("solve.probe", &p).is_err(), "{p}");
        }
    }

    /// A cantilever L × 1 × 1 along x of `n[0]` × `n[1]` × `n[1]` hex8 elements, E = 1000, ν = 0,
    /// ρ = 1, clamped at x = 0; one node set per cross-section (`x0`, `x1`, …) and the tip's
    /// corner node `tip`; a frequency step `Modes` and the section `beam`.
    fn explicit_cantilever(s: &mut Session, length: f64, n: [usize; 2]) {
        use fieldcraft_model::{ElementKind, Set};
        // The mesh is built in the model as stored (SI); the commands' numbers are SI too.
        s.default_units = crate::units::si().clone();
        let [nx, ny] = n;
        let label = |i: usize, j: usize, k: usize| (1 + i + (nx + 1) * (j + (ny + 1) * k)) as u32;
        for k in 0..=ny {
            for j in 0..=ny {
                for i in 0..=nx {
                    s.model.set_node(label(i, j, k), [length * i as f64 / nx as f64, j as f64 / ny as f64, k as f64 / ny as f64]).unwrap();
                }
            }
        }
        let corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        let mut e = 1;
        for k in 0..ny {
            for j in 0..ny {
                for i in 0..nx {
                    s.model.set_element(e, ElementKind::Hex8, corners.iter().map(|c| label(i + c[0], j + c[1], k + c[2])).collect()).unwrap();
                    e += 1;
                }
            }
        }
        for i in 0..=nx {
            let nodes = (0..=ny).flat_map(|k| (0..=ny).map(move |j| label(i, j, k))).collect();
            s.model.add_set(&format!("x{i}"), Set { nodes, ..Set::default() }).unwrap();
        }
        s.model.add_set("tip", Set { nodes: vec![label(nx, 0, 0)], ..Set::default() }).unwrap();
        s.model.add_set("all", Set { elements: (1..e).collect(), ..Set::default() }).unwrap();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {"incompatible_modes": true}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "x0"}}},
            {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["clamp"]}},
        ]);
        s.run_script(&script).unwrap();
    }

    /// The stored result of a step, hashed bit for bit (Debug prints every float exactly).
    fn result_hash(s: &Session, step: &str) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::hash::DefaultHasher::new();
        format!("{:?}", s.result(step).unwrap()).hash(&mut h);
        h.finish()
    }

    /// Implicit (static, frequency), explicit and lattice Boltzmann solves large enough for every
    /// parallel path (factorization tasks and tiles, element rounds, cell blocks) give the same
    /// bits on 1, 2 and 7 threads.
    #[test]
    fn results_do_not_depend_on_the_thread_count() {
        let solve_all = |threads: usize| -> Vec<u64> {
            let mut s = Session::default();
            explicit_cantilever(&mut s, 10.0, [30, 6]);
            let script = json!([
                {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "x30"}, "vector": [0, 0.3, -1]}},
                {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            ]);
            s.run_script(&script).unwrap();
            s.execute("solve.static", &json!({"step": "Bend", "threads": threads})).unwrap();
            s.execute("solve.frequency", &json!({"step": "Modes", "threads": threads})).unwrap();
            let mut hashes = vec![result_hash(&s, "Bend"), result_hash(&s, "Modes")];
            let step = json!({
                "type": "explicit_dynamic", "end_time": 0.15, "output_interval": 0.05,
                "initial_velocities": [{"set": "x30", "velocity": [0, 0, -2]}], "hourglass": {"type": "stiffness"}
            });
            let script = json!([
                {"command": "model.section.edit", "params": {"name": "beam", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {"integration": "reduced"}}},
                {"command": "model.step.create", "params": {"name": "Hit", "procedure": step, "boundary_conditions": ["clamp"]}},
            ]);
            s.run_script(&script).unwrap();
            s.execute("solve.explicit", &json!({"step": "Hit", "threads": threads})).unwrap();
            hashes.push(result_hash(&s, "Hit"));
            let mut f = Session::default();
            let periodic = json!({"type": "periodic"});
            let script = json!([
                {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
                {"command": "model.fluid_domain.create", "params": {"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [5, 1, 2], "spacing": 0.125,
                    "faces": {"z_min": periodic, "z_max": periodic}}},
                {"command": "model.fluid_domain.boundary", "params": {"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.1, 0, 0.02]}}},
                {"command": "model.step.create", "params": {"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 2, "frames": 2}}},
            ]);
            f.run_script(&script).unwrap();
            f.execute("solve.fluid", &json!({"step": "Shear", "threads": threads})).unwrap();
            hashes.push(result_hash(&f, "Shear"));
            hashes
        };
        let one = solve_all(1);
        for threads in [2, 7] {
            assert_eq!(solve_all(threads), one, "{threads} threads");
        }
        let mut s = Session::default();
        cantilever(&mut s);
        for bad in [json!(0), json!(257), json!(-1), json!(1.5), json!("8")] {
            let e = s.execute("solve.static", &json!({"threads": bad})).unwrap_err().to_string();
            assert!(e.contains("`threads` must be a whole number from 1 to 256"), "{e}");
        }
        s.limits.threads = 3;
        s.execute("solve.static", &json!({})).unwrap();
    }

    /// Upward zero crossings of a sampled signal, linearly interpolated.
    fn crossings(time: &[f64], x: &[f64]) -> Vec<f64> {
        let mut out = Vec::new();
        for k in 1..x.len() {
            let (a, b) = (x[k - 1], x[k]);
            if a < 0.0 && b >= 0.0 {
                out.push(time[k - 1] + (time[k] - time[k - 1]) * (-a) / (b - a));
            }
        }
        out
    }

    /// Free vibration of a cantilever after an initial velocity in the shape of its static
    /// deflection: the period of the explicit run (one-point hex8) against the first natural
    /// frequency of the implicit modal solver (incompatible-mode hex8, lumped mass) on the same
    /// mesh. The one-point element's mean strain misses the linear variation of the bending
    /// strain through each element: with n elements through the depth it keeps 1 − 1/n² of the
    /// bending energy, so without hourglass stiffness (viscous control) the period is longer by
    /// (1 − 1/n²)^{−½} (3.3% for n = 4); the stiffness form restores part of it.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
    fn explicit_cantilever_period_matches_the_modal_frequency() {
        let (length, n) = (10.0, [40usize, 4usize]);
        let mut s = Session::default();
        explicit_cantilever(&mut s, length, n);
        let modes = s.execute("solve.frequency", &json!({"mass": "lumped"})).unwrap();
        let period = 1.0 / modes["modes"][0]["frequency"].as_f64().unwrap();
        // Euler–Bernoulli: f₁ = 1.875² / (2π L²) √(E I / (ρ A)), I/A = 1/12.
        let euler = 2.0 * std::f64::consts::PI * length * length / 1.875104f64.powi(2) / (1000.0f64 / 12.0).sqrt();
        assert!((period / euler - 1.0).abs() < 0.01, "{period} vs {euler}");
        let section = json!({"name": "beam", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {"integration": "reduced"}});
        s.execute("model.section.edit", &section).unwrap();
        // v(x) ∝ x²(3L − x): the static deflection of a tip load, close to the first mode.
        let velocities: Vec<Value> = (0..=n[0])
            .map(|i| {
                let x = length * i as f64 / n[0] as f64;
                json!({"set": format!("x{i}"), "velocity": [0, 0, 0.01 * x * x * (3.0 * length - x) / (2.0 * length.powi(3))]})
            })
            .collect();
        let one_point = period / (1.0 - 1.0 / (n[1] * n[1]) as f64).sqrt();
        let mut measured = Vec::new();
        for hourglass in ["viscous", "stiffness"] {
            let step = json!({
                "type": "explicit_dynamic", "end_time": 4.2 * period, "history_interval": period / 400.0, "output_interval": period,
                "history_nodes": "tip", "initial_velocities": velocities, "hourglass": {"type": hourglass}
            });
            let name = format!("Swing-{hourglass}");
            s.execute("model.step.create", &json!({"name": name, "procedure": step, "boundary_conditions": ["clamp"]})).unwrap();
            let r = s.execute("solve.explicit", &json!({"step": name})).unwrap();
            let h = s.execute("solve.history", &json!({"step": name})).unwrap();
            let time: Vec<f64> = h["time"].as_array().unwrap().iter().map(|t| t.as_f64().unwrap()).collect();
            let uz: Vec<f64> = h["nodes"][0]["displacement"].as_array().unwrap().iter().map(|d| d[2].as_f64().unwrap()).collect();
            // The tip starts at zero moving up: it crosses zero upwards once per period after that.
            let ups = crossings(&time, &uz);
            let t = (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64;
            eprintln!(
                "cantilever {n:?}, {hourglass} hourglass: explicit period {t:.5} vs modal {period:.5} ({:+.3}%), one-point estimate {one_point:.5} ({:+.3}%), Euler–Bernoulli {euler:.5}; energy balance {:.1e}, {} increments",
                100.0 * (t / period - 1.0),
                100.0 * (t / one_point - 1.0),
                r["energy_balance"].as_f64().unwrap(),
                r["increments"]
            );
            assert!(ups.len() >= 4, "{ups:?}");
            assert!(r["energy_balance"].as_f64().unwrap() < 0.01, "{r}");
            // The beam's material is deliberately unit-free (E = 1), so the only warnings are about
            // its units: none from the solve itself.
            let about_units = |w: &str| w.contains("unit system") || w.contains("check the unit it was given in");
            assert!(r["warnings"].as_array().unwrap().iter().all(|w| about_units(w.as_str().unwrap())), "{r}");
            measured.push(t);
        }
        // Viscous control adds no stiffness: the one-point estimate holds closely.
        assert!((measured[0] / one_point - 1.0).abs() < 0.005, "{measured:?} vs {one_point}");
        // The stiffness form lies between it and the modal period, and within 3% of the latter.
        assert!(measured[1] > period && measured[1] < measured[0], "{measured:?}");
        assert!((measured[1] / period - 1.0).abs() < 0.03, "{measured:?} vs {period}");
    }

    /// A small impact model through commands: a hex8 bar moving onto a rigid wall.
    pub(crate) fn explicit_impact(s: &mut Session) {
        explicit_cantilever(s, 4.0, [8, 1]);
        let step = json!({
            "type": "explicit_dynamic", "end_time": 0.2, "history_interval": 0.002, "output_interval": 0.05, "history_nodes": "tip",
            "initial_velocities": [{"set": "all_nodes", "velocity": [-0.1, 0, 0]}],
            "rigid_walls": [{"set": "x0", "point": [0, 0, 0], "normal": [1, 0, 0]}]
        });
        let nodes: Vec<u32> = s.model.nodes().keys().copied().collect();
        let script = json!([
            {"command": "model.set.create", "params": {"name": "all_nodes", "nodes": nodes}},
            {"command": "model.section.edit", "params": {"name": "beam", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {"integration": "reduced"}}},
            {"command": "model.step.create", "params": {"name": "Impact", "procedure": step}},
        ]);
        s.run_script(&script).unwrap();
    }

    #[test]
    fn explicit_results_are_kept_probed_and_guarded() {
        let mut s = Session::default();
        explicit_impact(&mut s);
        let journal = s.journal.len();
        let r = s.execute("solve.explicit", &json!({"step": "Impact"})).unwrap();
        assert_eq!((r["completed"].as_bool(), r["frames"].as_u64()), (Some(true), Some(5)), "{r}");
        // Eight elements, so eight controlling ones; on this coarse mesh the impact excites modes
        // near the stability limit, whose energy the integer-step account measures only roughly.
        assert_eq!(r["controlling_elements"].as_array().unwrap().len(), 8, "{r}");
        assert!(r["energy_balance"].as_f64().unwrap() < 0.1, "{r}");
        assert_eq!(s.journal.len(), journal, "solving does not change the model");
        let probe = s.execute("solve.probe", &json!({"step": "Impact", "nodes": [1, 9], "frame": 0})).unwrap();
        assert_eq!(probe["nodes"][1]["velocity"][0].as_f64(), Some(-0.1), "{probe}");
        let last = s.execute("solve.probe", &json!({"step": "Impact", "nodes": [9]})).unwrap();
        assert_eq!(last["frame"], 4, "{last}");
        let el = s.execute("solve.probe", &json!({"step": "Impact", "elements": [1, 8]})).unwrap();
        let e = &el["elements"][0];
        assert!(e["stress"].as_array().unwrap().len() == 6 && e["von_mises"].as_f64().unwrap() >= 0.0 && e["eroded"] == false, "{el}");
        assert!(e["plastic_strain"].is_null(), "an elastic model has no plastic strain: {el}");
        assert_eq!(r["eroded"].as_array().map(Vec::len), Some(0), "{r}");
        let h = s.execute("solve.history", &json!({"step": "Impact", "every": 2})).unwrap();
        assert_eq!(h["time"].as_array().unwrap().len(), h["energies"].as_array().unwrap().len());
        assert!(h["nodes"][0]["velocity"].as_array().unwrap().len() > 5, "{h}");
        assert_eq!(s.solved_steps().collect::<Vec<_>>(), ["Impact"]);
        assert!(s.execute("solve.history", &json!({"step": "Modes"})).is_err(), "not solved");

        let hostile = [
            json!(null),
            json!({"step": 7}),
            json!({"step": "Nope"}),
            json!({"step": "Modes"}),
            json!({"step": "Impact", "max_dofs": 0}),
            json!({"step": "Impact", "max_dofs": 5}),
            json!({"step": "Impact", "max_increments": 0}),
            json!({"step": "Impact", "max_increments": 3}),
            json!({"step": "Impact", "max_increments": -1}),
            json!({"step": "Impact", "max_increments": 1e300}),
            json!({"step": "Impact", "max_output_values": 1}),
            json!({"step": "Impact", "every": 0}),
            json!({"step": "Impact", "every": -3}),
            json!({"step": "Impact", "every": 1e300}),
            json!({"step": "Impact", "every": u64::MAX}),
            json!({"step": "Impact", "nodes": [1], "frame": 99}),
            json!({"step": "Impact", "nodes": [1], "frame": -1}),
            json!({"step": "Impact", "nodes": [0, 4294967296u64]}),
            json!({"step": "Impact"}),
            json!({"step": "Impact", "elements": [999]}),
            json!({"step": "Impact", "elements": [0, -1, 1.5]}),
            json!({"step": "Impact", "elements": vec![1; 20_000]}),
            json!({"step": "Impact", "elements": "all", "nodes": [1]}),
        ];
        for id in ["solve.explicit", "solve.history", "solve.probe"] {
            for p in &hostile {
                let mut t = s.clone();
                let before = t.model.clone();
                let results = t.solved_steps().count();
                if t.execute(id, p).is_err() {
                    assert_eq!(t.model, before);
                    assert_eq!(t.solved_steps().count(), results, "{id} {p}");
                }
            }
        }
        // Hostile steps are refused when they are defined; solving one that a later edit makes
        // impossible (a node behind its wall) is an error, not a panic.
        for bad in [
            json!({"type": "explicit_dynamic", "end_time": -1}),
            json!({"type": "explicit_dynamic", "end_time": 1, "dt_scale": 2}),
            json!({"type": "explicit_dynamic", "end_time": 1, "max_increments": 0}),
            json!({"type": "explicit_dynamic", "end_time": 1, "output_interval": 1e-300}),
            json!({"type": "explicit_dynamic", "end_time": 1e308, "history_interval": 1e-308}),
            json!({"type": "explicit_dynamic", "end_time": 1, "rigid_walls": [{"set": "x0", "point": [0, 0, 0], "normal": [0, 0, 0]}]}),
            json!({"type": "explicit_dynamic", "end_time": 1, "initial_velocities": [{"set": "nope", "velocity": [1, 0, 0]}]}),
            json!({"type": "explicit_dynamic", "end_time": 1, "hourglass": {"type": "magic"}}),
        ] {
            assert!(s.execute("model.step.create", &json!({"name": "Bad", "procedure": bad})).is_err(), "{bad}");
        }
        let behind = json!({"type": "explicit_dynamic", "end_time": 0.1, "rigid_walls": [{"set": "x0", "point": [1, 0, 0], "normal": [1, 0, 0]}]});
        s.execute("model.step.create", &json!({"name": "Behind", "procedure": behind})).unwrap();
        assert!(s.execute("solve.explicit", &json!({"step": "Behind"})).unwrap_err().to_string().contains("behind"));
        let long = json!({"type": "explicit_dynamic", "end_time": 1e6});
        s.execute("model.step.create", &json!({"name": "Long", "procedure": long})).unwrap();
        assert!(s.execute("solve.explicit", &json!({"step": "Long"})).unwrap_err().to_string().contains("increments"));
        assert!(s.execute("model.set.delete", &json!({"name": "all_nodes"})).unwrap_err().to_string().contains("step `Impact`"));
        // Defining other steps left what the impact step reads alone: its result is current.
        assert_eq!(s.solved_steps().collect::<Vec<_>>(), ["Impact"]);
    }

    /// 2D plane continuum explicit dynamics (`PlaneStress` Quad4) through commands: active DOF count,
    /// `solve.probe`, `solve.history`, and `results.contour` work end-to-end.
    #[test]
    fn explicit_plane_continuum_through_commands() {
        let mut s = Session::default();
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0.0, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [10.0, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [10.0, 10.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0.0, 10.0, 0.0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]}},
            {"command": "model.material.create", "params": {
                "name": "Steel", "elastic": {"type": "isotropic", "young": 210_000.0, "poisson": 0.3}, "density": 7.85e-9
            }},
            {"command": "model.set.create", "params": {"name": "all", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "left", "nodes": [1, 4]}},
            {"command": "model.set.create", "params": {"name": "bottom", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "right", "nodes": [2, 3]}},
            {"command": "model.section.create", "params": {
                "name": "Plate", "set": "all", "material": "Steel",
                "kind": {"type": "plane_stress", "thickness": 2.0},
                "formulation": {"integration": "reduced"}
            }},
            {"command": "model.boundary_condition.create", "params": {
                "name": "fix_x", "type": "displacement", "target": {"set": "left"}, "values": [0, null, null, null, null, null]
            }},
            {"command": "model.boundary_condition.create", "params": {
                "name": "fix_y", "type": "displacement", "target": {"set": "bottom"}, "values": [null, 0, null, null, null, null]
            }},
            {"command": "model.amplitude.create", "params": {
                "name": "ramp", "type": "smooth_step", "start_time": 0.0, "start_value": 0.0, "end_time": 1.0e-5, "end_value": 1.0
            }},
            {"command": "model.load.create", "params": {
                "name": "pull", "type": "force", "target": {"set": "right"}, "vector": [100.0, 0.0, 0.0], "amplitude": "ramp"
            }},
            {"command": "model.step.create", "params": {
                "name": "Wave",
                "procedure": {"type": "explicit_dynamic", "end_time": 2.0e-5, "dt_scale": 0.5, "output_interval": 5.0e-6, "history_interval": 1.0e-6, "history_nodes": "right"},
                "boundary_conditions": ["fix_x", "fix_y"],
                "loads": ["pull"]
            }}
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.explicit", &json!({"step": "Wave"})).unwrap();
        assert_eq!(r["completed"].as_bool(), Some(true), "{r}");
        assert_eq!(r["dofs"].as_u64(), Some(8), "4 nodes * 2 active DOFs: {r}");
        assert!(r["energy_balance"].as_f64().unwrap() < 0.05, "{r}");
        let probe = s.execute("solve.probe", &json!({"step": "Wave", "nodes": [2], "elements": [1]})).unwrap();
        assert!(probe["nodes"][0]["displacement"][0].as_f64().unwrap() > 0.0, "{probe}");
        assert_eq!(probe["nodes"][0]["displacement"][2].as_f64(), Some(0.0), "{probe}");
        assert_eq!(probe["elements"][0]["stress"][2].as_f64(), Some(0.0), "plane stress sigma_zz = 0: {probe}");
        let hist = s.execute("solve.history", &json!({"step": "Wave", "every": 1})).unwrap();
        assert!(!hist["time"].as_array().unwrap().is_empty(), "{hist}");
        let contour = s.execute("results.contour", &json!({"step": "Wave", "field": "von_mises"})).unwrap();
        assert_eq!(contour["contour"]["field"], "von_mises", "{contour}");
        assert!(contour["contour"]["range"]["max"]["value"].as_f64().unwrap() > 0.0, "{contour}");

        // Hostile parameter: max_dofs below the 8 active DOFs (4 nodes * 2) is refused and preserves the stored result.
        let err = s.execute("solve.explicit", &json!({"step": "Wave", "max_dofs": 7})).unwrap_err().to_string();
        assert!(err.contains("8 degrees of freedom") && err.contains("7"), "expected planar DOF-limit error, got: {err}");
        let probe_after = s.execute("solve.probe", &json!({"step": "Wave", "nodes": [2], "elements": [1]})).unwrap();
        assert_eq!(probe_after, probe);
    }

    /// 2D axisymmetric continuum explicit dynamics (`Axisymmetric` Quad4 touching `r = 0`) through
    /// commands: active DOF count, automatic `u_r = 0` on `r = 0`, hoop stress, `solve.probe`,
    /// `solve.history`, and `results.contour` work end-to-end.
    #[test]
    fn explicit_axisymmetric_continuum_through_commands() {
        let mut s = Session::default();
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0.0, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [10.0, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [10.0, 10.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0.0, 10.0, 0.0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]}},
            {"command": "model.material.create", "params": {
                "name": "Steel", "elastic": {"type": "isotropic", "young": 210_000.0, "poisson": 0.3}, "density": 7.85e-9
            }},
            {"command": "model.set.create", "params": {"name": "all", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "bottom", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "outer", "nodes": [2, 3]}},
            {"command": "model.section.create", "params": {
                "name": "Cylinder", "set": "all", "material": "Steel",
                "kind": {"type": "axisymmetric", "twist": false},
                "formulation": {"integration": "reduced"}
            }},
            {"command": "model.boundary_condition.create", "params": {
                "name": "fix_y", "type": "displacement", "target": {"set": "bottom"}, "values": [null, 0, null, null, null, null]
            }},
            {"command": "model.amplitude.create", "params": {
                "name": "ramp", "type": "smooth_step", "start_time": 0.0, "start_value": 0.0, "end_time": 1.0e-5, "end_value": 1.0
            }},
            {"command": "model.load.create", "params": {
                "name": "pull_r", "type": "force", "target": {"set": "outer"}, "vector": [500.0, 0.0, 0.0], "amplitude": "ramp"
            }},
            {"command": "model.step.create", "params": {
                "name": "Wave",
                "procedure": {"type": "explicit_dynamic", "end_time": 2.0e-5, "dt_scale": 0.5, "output_interval": 5.0e-6, "history_interval": 1.0e-6, "history_nodes": "outer"},
                "boundary_conditions": ["fix_y"],
                "loads": ["pull_r"]
            }}
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.explicit", &json!({"step": "Wave"})).unwrap();
        assert_eq!(r["completed"].as_bool(), Some(true), "{r}");
        assert_eq!(r["dofs"].as_u64(), Some(8), "4 nodes * 2 active DOFs: {r}");
        assert!(r["energy_balance"].as_f64().unwrap() < 0.05, "{r}");
        let probe = s.execute("solve.probe", &json!({"step": "Wave", "nodes": [1, 2], "elements": [1]})).unwrap();
        assert_eq!(probe["nodes"][0]["displacement"][0].as_f64(), Some(0.0), "axis node r=0 stays at u_r=0: {probe}");
        assert!(probe["nodes"][1]["displacement"][0].as_f64().unwrap() > 0.0, "{probe}");
        assert_eq!(probe["nodes"][1]["displacement"][2].as_f64(), Some(0.0), "{probe}");
        assert!(probe["elements"][0]["stress"][2].as_f64().unwrap() > 0.0, "axisymmetric hoop stress > 0: {probe}");
        let hist = s.execute("solve.history", &json!({"step": "Wave", "every": 1})).unwrap();
        assert!(!hist["time"].as_array().unwrap().is_empty(), "{hist}");
        let contour = s.execute("results.contour", &json!({"step": "Wave", "field": "von_mises"})).unwrap();
        assert_eq!(contour["contour"]["field"], "von_mises", "{contour}");
        assert!(contour["contour"]["range"]["max"]["value"].as_f64().unwrap() > 0.0, "{contour}");
    }

    /// An explicit beam cantilever driven by a smooth tip load and moment through commands: checks
    /// rotations, beam end forces, constraint moments, histories, contours, and the 6-DOF gate.
    #[test]
    fn explicit_beam_through_commands() {
        let mut s = Session::default();
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0.0, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [0.25, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [0.5, 0.0, 0.0]}},
            {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0.75, 0.0, 0.0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "mesh.element.add", "params": {"label": 3, "kind": "beam2", "nodes": [3, 4]}},
            {"command": "model.material.create", "params": {
                "name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}, "density": 7850.0
            }},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2, 3]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [4]}},
            {"command": "model.section.create", "params": {
                "name": "Bar", "set": "beam", "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 0.02, "height": 0.04}, "orientation": [0, 1, 0]}
            }},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.amplitude.create", "params": {
                "name": "ramp", "type": "smooth_step", "start_time": 0.0, "start_value": 0.0, "end_time": 1.0e-3, "end_value": 1.0
            }},
            {"command": "model.load.create", "params": {
                "name": "tip_force", "type": "force", "target": {"set": "tip"}, "vector": [0.0, 200.0, 0.0], "amplitude": "ramp"
            }},
            {"command": "model.load.create", "params": {
                "name": "tip_moment", "type": "moment", "target": {"set": "tip"}, "vector": [0.0, 0.0, 10.0], "amplitude": "ramp"
            }},
            {"command": "model.step.create", "params": {
                "name": "Flex",
                "procedure": {
                    "type": "explicit_dynamic",
                    "end_time": 2.0e-3,
                    "dt_scale": 0.8,
                    "nonlinear_geometry": true,
                    "output_interval": 5.0e-4,
                    "history_interval": 2.0e-4,
                    "history_nodes": "tip"
                },
                "boundary_conditions": ["clamp"],
                "loads": ["tip_force", "tip_moment"]
            }}
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.explicit", &json!({"step": "Flex"})).unwrap();
        assert_eq!(r["completed"].as_bool(), Some(true), "{r}");
        assert_eq!(r["dofs"].as_u64(), Some(24), "4 beam nodes * 6 DOFs: {r}");
        assert!(r["energy_balance"].as_f64().unwrap() < 0.02, "{r}");

        let probe = s.execute("solve.probe", &json!({"step": "Flex", "nodes": [4], "elements": [1]})).unwrap();
        assert!(probe["nodes"][0]["displacement"][1].as_f64().unwrap() > 0.0, "{probe}");
        assert!(probe["nodes"][0]["rotation"][2].as_f64().unwrap() > 0.0, "{probe}");
        assert!(probe["nodes"][0]["angular_velocity"][2].as_f64().unwrap().abs() > 0.0, "{probe}");
        assert_eq!(probe["units"]["rotation"], "rad", "{probe}");
        assert_eq!(probe["units"]["angular_velocity"], "rad/s", "{probe}");
        assert!(probe["elements"][0]["beam"]["ends"].as_array().is_some(), "{probe}");
        assert!(probe["elements"][0]["von_mises"].as_f64().unwrap() > 0.0, "{probe}");

        // Default Session display system is mm-t-s-N-MPa (moment = N·mm, angle = rad, angular_velocity = rad/s).
        let hist = s.execute("solve.history", &json!({"step": "Flex", "every": 1})).unwrap();
        assert!(!hist["constraint_moment"].as_array().unwrap().is_empty(), "{hist}");
        assert!(!hist["nodes"][0]["rotation"].as_array().unwrap().is_empty(), "{hist}");
        assert!(!hist["nodes"][0]["angular_velocity"].as_array().unwrap().is_empty(), "{hist}");
        assert_eq!(hist["units"]["moment"], "N·mm", "{hist}");
        assert_eq!(hist["units"]["angle"], "rad", "{hist}");
        assert_eq!(hist["units"]["angular_velocity"], "rad/s", "{hist}");

        // Switching display units converts and labels constraint_moment, rotation, and
        // angular_velocity in both solve.history and solve.probe.
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let probe_si = s.execute("solve.probe", &json!({"step": "Flex", "nodes": [4], "elements": [1]})).unwrap();
        let hist_si = s.execute("solve.history", &json!({"step": "Flex", "every": 1})).unwrap();
        assert_eq!(hist_si["units"]["moment"], "N·m", "{hist_si}");
        let last_i = hist["constraint_moment"].as_array().unwrap().len() - 1;
        let cm_si = hist_si["constraint_moment"][last_i][2].as_f64().unwrap();
        let cm_nmm = hist["constraint_moment"][last_i][2].as_f64().unwrap();
        assert!((cm_nmm - cm_si * 1e3).abs() < 1e-9 * cm_nmm.abs().max(1.0), "{cm_nmm} vs {}", cm_si * 1e3);

        s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa", "overrides": {"angle": "deg"}})).unwrap();
        let probe_mm = s.execute("solve.probe", &json!({"step": "Flex", "nodes": [4], "elements": [1]})).unwrap();
        assert_eq!(probe_mm["units"]["rotation"], "deg", "{probe_mm}");
        assert_eq!(probe_mm["units"]["angular_velocity"], "rad/ms", "{probe_mm}");
        let rot_si = probe_si["nodes"][0]["rotation"][2].as_f64().unwrap();
        let rot_deg = probe_mm["nodes"][0]["rotation"][2].as_f64().unwrap();
        assert!((rot_deg - rot_si.to_degrees()).abs() < 1e-9 * rot_deg.abs().max(1.0), "{rot_deg} vs {}", rot_si.to_degrees());
        let w_si = probe_si["nodes"][0]["angular_velocity"][2].as_f64().unwrap();
        let w_ms = probe_mm["nodes"][0]["angular_velocity"][2].as_f64().unwrap();
        assert!((w_ms - w_si * 1e-3).abs() < 1e-9 * w_ms.abs().max(1.0), "{w_ms} vs {}", w_si * 1e-3);

        let hist_mm = s.execute("solve.history", &json!({"step": "Flex", "every": 1})).unwrap();
        assert_eq!(hist_mm["units"]["moment"], "kN·mm", "{hist_mm}");
        assert_eq!(hist_mm["units"]["angle"], "deg", "{hist_mm}");
        assert_eq!(hist_mm["units"]["angular_velocity"], "rad/ms", "{hist_mm}");
        let cm_knmm = hist_mm["constraint_moment"][last_i][2].as_f64().unwrap();
        assert!((cm_knmm - cm_si).abs() < 1e-9 * cm_knmm.abs().max(1.0), "{cm_knmm} vs {cm_si}");
        let hr_si = hist_si["nodes"][0]["rotation"][last_i][2].as_f64().unwrap();
        let hr_deg = hist_mm["nodes"][0]["rotation"][last_i][2].as_f64().unwrap();
        assert!((hr_deg - hr_si.to_degrees()).abs() < 1e-9 * hr_deg.abs().max(1.0), "{hr_deg} vs {}", hr_si.to_degrees());
        let hw_si = hist_si["nodes"][0]["angular_velocity"][last_i][2].as_f64().unwrap();
        let hw_ms = hist_mm["nodes"][0]["angular_velocity"][last_i][2].as_f64().unwrap();
        assert!((hw_ms - hw_si * 1e-3).abs() < 1e-9 * hw_ms.abs().max(1.0), "{hw_ms} vs {}", hw_si * 1e-3);

        s.execute("model.units", &json!({"system": "default"})).unwrap();

        let contour = s.execute("results.contour", &json!({"step": "Flex", "field": "von_mises"})).unwrap();
        assert_eq!(contour["contour"]["field"], "von_mises", "{contour}");

        let err = s.execute("solve.explicit", &json!({"step": "Flex", "max_dofs": 23})).unwrap_err().to_string();
        assert!(err.contains("24 degrees of freedom") && err.contains("23"), "expected 24-DOF limit error, got: {err}");
    }

    #[test]
    fn explicit_shell_through_commands() {
        let mut s = Session::default();
        let mut script = Vec::new();
        for (label, xyz) in [(1, [0, 0, 0]), (2, [10, 0, 0]), (3, [20, 0, 0]), (4, [0, 5, 0]), (5, [10, 5, 0]), (6, [20, 5, 0])] {
            script.push(json!({"command": "mesh.node.add", "params": {"label": label, "xyz": xyz}}));
        }
        script.extend([
            json!({"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 5, 4]}}),
            json!({"command": "mesh.element.add", "params": {"label": 2, "kind": "quad4", "nodes": [2, 3, 6, 5]}}),
            json!({"command": "model.material.create", "params": {
                "name": "Steel", "elastic": {"type": "isotropic", "young": 210_000.0, "poisson": 0.3}, "density": 7.85e-9
            }}),
            json!({"command": "model.set.create", "params": {"name": "plate", "elements": [1, 2]}}),
            json!({"command": "model.set.create", "params": {"name": "root", "nodes": [1, 4]}}),
            json!({"command": "model.set.create", "params": {"name": "tip", "nodes": [3, 6]}}),
            json!({"command": "model.section.create", "params": {
                "name": "skin", "set": "plate", "material": "Steel",
                "kind": {"type": "shell", "thickness": 1.0, "points": 3},
                "formulation": {"integration": "reduced"}
            }}),
            json!({"command": "model.boundary_condition.create", "params": {
                "name": "clamp", "type": "fixed", "target": {"set": "root"}
            }}),
            json!({"command": "model.amplitude.create", "params": {
                "name": "ramp", "type": "smooth_step", "start_time": 0.0, "start_value": 0.0, "end_time": 5.0e-5, "end_value": 1.0
            }}),
            json!({"command": "model.load.create", "params": {
                "name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0.0, 0.0, -5.0], "amplitude": "ramp"
            }}),
            json!({"command": "model.load.create", "params": {
                "name": "twist", "type": "moment", "target": {"set": "tip"}, "vector": [0.0, 10.0, 0.0], "amplitude": "ramp"
            }}),
            json!({"command": "model.step.create", "params": {
                "name": "Bend",
                "procedure": {"type": "explicit_dynamic", "end_time": 1.5e-4, "dt_scale": 0.5, "output_interval": 5.0e-5, "history_interval": 1.0e-5, "history_nodes": "tip"},
                "boundary_conditions": ["clamp"],
                "loads": ["push", "twist"]
            }}),
        ]);
        s.run_script(&Value::Array(script)).unwrap();
        let r = s.execute("solve.explicit", &json!({"step": "Bend"})).unwrap();
        assert_eq!(r["completed"].as_bool(), Some(true), "{r}");
        assert_eq!(r["dofs"].as_u64(), Some(36), "6 nodes * 6 active DOFs: {r}");
        assert!(r["energy_balance"].as_f64().unwrap() < 0.05, "{r}");

        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [3], "elements": [1]})).unwrap();
        assert!(probe["nodes"][0]["displacement"][2].as_f64().unwrap() < 0.0, "{probe}");
        assert!(probe["nodes"][0]["rotation"][1].as_f64().unwrap() > 0.0, "{probe}");
        assert_eq!(probe["nodes"][0]["angular_velocity"].as_array().unwrap().len(), 3, "{probe}");
        assert_eq!(probe["units"]["rotation"], "rad", "{probe}");
        assert_eq!(probe["units"]["angular_velocity"], "rad/s", "{probe}");
        assert_eq!(probe["elements"][0]["shell"]["forces"].as_array().unwrap().len(), 4, "{probe}");
        let force_units = probe["units"]["forces"].as_str().unwrap();
        assert!(force_units.contains("(N_x, N_y, N_xy, Q_x, Q_y)") && force_units.contains("(M_x, M_y, M_xy)"), "{probe}");
        assert!(probe["elements"][0]["shell"]["forces"][0][3].as_f64().unwrap().abs() > 0.0, "{probe}");

        let hist = s.execute("solve.history", &json!({"step": "Bend", "every": 1})).unwrap();
        assert!(!hist["time"].as_array().unwrap().is_empty(), "{hist}");
        assert!(!hist["nodes"][0]["rotation"].as_array().unwrap().is_empty(), "{hist}");
        assert!(!hist["nodes"][0]["angular_velocity"].as_array().unwrap().is_empty(), "{hist}");
        assert!(!hist["constraint_moment"].as_array().unwrap().is_empty(), "{hist}");
        // Session::default() displays in mm-t-s-N-MPa, so SI N·m moments convert ×1000 to N·mm.
        assert_eq!(hist["units"]["moment"], "N·mm", "{hist}");
        assert_eq!(hist["units"]["angle"], "rad", "{hist}");
        assert_eq!(hist["units"]["angular_velocity"], "rad/s", "{hist}");
        let raw_last_moment = match s.result("Bend").unwrap().as_ref() {
            StepResult::Explicit(er) => *er.history.constraint_moment.last().unwrap(),
            other => panic!("expected explicit result, got {other:?}"),
        };
        let shown_last_moment = hist["constraint_moment"].as_array().unwrap().last().unwrap();
        for k in 0..3 {
            let got = shown_last_moment[k].as_f64().unwrap();
            let want = raw_last_moment[k] * 1000.0;
            assert!((got - want).abs() <= 1e-9 * (1.0 + want.abs()), "moment[{k}]: {got} vs {want}");
        }

        // A saved .fieldcraft keeps the rotational and shell fields (optional arrays of the `explicit` kind).
        let dir = std::env::temp_dir().join(format!("fieldcraft-explicit-shell-io-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("shell.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut reopened = Session::default();
        let opened = reopened.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(opened["warnings"], json!([]), "{opened}");
        assert_eq!(reopened.execute("solve.probe", &json!({"step": "Bend", "nodes": [3], "elements": [1]})).unwrap(), probe);
        assert_eq!(reopened.execute("solve.history", &json!({"step": "Bend", "every": 1})).unwrap(), hist);
        let _ = std::fs::remove_dir_all(&dir);

        let contour = s.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap();
        assert_eq!(contour["contour"]["field"], "von_mises", "{contour}");
        assert!(contour["contour"]["range"]["max"]["value"].as_f64().unwrap() > 0.0, "{contour}");

        // Hostile parameter: max_dofs below 36 (6 nodes * 6) is refused and preserves the stored result.
        let err = s.execute("solve.explicit", &json!({"step": "Bend", "max_dofs": 35})).unwrap_err().to_string();
        assert!(err.contains("36 degrees of freedom") && err.contains("35"), "expected shell DOF-limit error, got: {err}");
        let probe_after = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [3], "elements": [1]})).unwrap();
        assert_eq!(probe_after, probe);
    }

    /// A mass on a spring and a dashpot, defined, solved and written through commands; editing
    /// and deleting them goes through the same checks as every definition.
    #[test]
    fn spring_mass_through_commands() {
        let mut s = Session::default();
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "model.set.create", "params": {"name": "n", "nodes": [1]}},
            {"command": "model.mass.create", "params": {"name": "m", "target": {"set": "n"}, "mass": 4}},
            {"command": "model.spring.create", "params": {"name": "k", "type": "spring", "first": {"set": "n"}, "direction": {"dof": 1}, "stiffness": 400}},
            {"command": "model.spring.create", "params": {"name": "c", "type": "dashpot", "first": {"set": "n"}, "direction": {"vector": [1, 0, 0]}, "coefficient": 1}},
            {"command": "model.boundary_condition.create", "params": {"name": "yz", "type": "displacement", "target": {"set": "n"}, "values": [null, 0, 0, null, null, null]}},
            {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["yz"]}},
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.frequency", &json!({})).unwrap();
        let f = r["modes"][0]["frequency"].as_f64().unwrap();
        assert!((f - 10.0 / (2.0 * std::f64::consts::PI)).abs() < 1e-12, "{r}");
        assert!(r["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("dashpots `c`")), "{r}");
        assert!(s.execute("model.mass.edit", &json!({"name": "m", "target": {"set": "n"}, "mass": -1})).is_err());
        assert!(s.execute("model.set.delete", &json!({"name": "n"})).is_err(), "the set is in use");
        s.execute("model.mass.edit", &json!({"name": "m", "target": {"set": "n"}, "mass": 1})).unwrap();
        let r = s.execute("solve.frequency", &json!({})).unwrap();
        assert!((r["modes"][0]["frequency"].as_f64().unwrap() - 20.0 / (2.0 * std::f64::consts::PI)).abs() < 1e-12);
        s.execute("model.spring.delete", &json!({"name": "c"})).unwrap();
        assert!(s.model.springs().len() == 1 && s.model.mass("m").is_some());
    }
    #[test]
    fn solve_and_probe_shells_and_beams() {
        // A cantilever strip of two quad4 shells clamped at x = 0, stiffened along its tip edge
        // by a beam; a downward force at a tip corner.
        let mut s = Session::default();
        let mut script = Vec::new();
        for (label, xyz) in [(1, [0, 0, 0]), (2, [10, 0, 0]), (3, [20, 0, 0]), (4, [0, 5, 0]), (5, [10, 5, 0]), (6, [20, 5, 0])] {
            script.push(json!({"command": "mesh.node.add", "params": {"label": label, "xyz": xyz}}));
        }
        script.extend([
            json!({"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 5, 4]}}),
            json!({"command": "mesh.element.add", "params": {"label": 2, "kind": "quad4", "nodes": [2, 3, 6, 5]}}),
            json!({"command": "mesh.element.add", "params": {"label": 3, "kind": "beam2", "nodes": [3, 6]}}),
            json!({"command": "model.set.create", "params": {"name": "plate", "elements": [1, 2]}}),
            json!({"command": "model.set.create", "params": {"name": "stiffener", "elements": [3]}}),
            json!({"command": "model.set.create", "params": {"name": "root", "nodes": [1, 4]}}),
            json!({"command": "model.set.create", "params": {"name": "corner", "nodes": [3]}}),
            json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}}),
            json!({"command": "model.section.create", "params": {"name": "skin", "set": "plate", "material": "Steel", "kind": {"type": "shell", "thickness": 1}}}),
            json!({"command": "model.section.create", "params": {"name": "rib", "set": "stiffener", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 1, "height": 2}, "orientation": [1, 0, 0]}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}}),
            json!({"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "corner"}, "vector": [0, 0, -1]}}),
            json!({"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}}),
            json!({"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 3}, "boundary_conditions": ["clamp"]}}),
        ]);
        s.run_script(&Value::Array(script)).unwrap();
        let r = s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        assert!((r["reaction_total"][2].as_f64().unwrap() - 1.0).abs() < 1e-9, "{r}");
        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [3, 1], "elements": [1, 3]})).unwrap();
        assert!(probe["nodes"][0]["displacement"][2].as_f64().unwrap() < 0.0, "{probe}");
        assert!(probe["nodes"][0]["rotation"][0].as_f64().unwrap() != 0.0, "{probe}");
        assert!(probe["nodes"][1]["reaction_moment"].is_array(), "{probe}");
        assert_eq!(probe["elements"][0]["forces"].as_array().unwrap().len(), 4, "{probe}");
        assert_eq!(probe["elements"][1]["ends"].as_array().unwrap().len(), 2, "{probe}");
        let only = s.execute("solve.probe", &json!({"step": "Bend", "elements": [2]})).unwrap();
        assert_eq!(only["nodes"].as_array().unwrap().len(), 0, "{only}");
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let shape = s.execute("solve.probe", &json!({"step": "Modes", "nodes": [3], "mode": 1})).unwrap();
        assert!(shape["nodes"][0]["rotation"].is_array(), "{shape}");
        for p in [
            json!({"step": "Bend", "elements": [99]}),
            json!({"step": "Bend", "elements": [0]}),
            json!({"step": "Bend", "elements": "1"}),
            json!({"step": "Bend", "elements": vec![1; 20_000]}),
            json!({"step": "Modes", "nodes": [3], "elements": [1]}),
        ] {
            assert!(s.execute("solve.probe", &p).is_err(), "{p}");
        }
    }

    /// A closed pipe under a pipe pressure through the commands: the pressure converts from the
    /// display's MPa, and the probe gives Lamé's wall stresses (a = 10, b = 20, p = 100:
    /// σ_θ = 500/3 and 200/3, σ_r = −100 and 0, σ_x = 100/3) and the stretch (1 − 2ν) σ_x L/E.
    #[test]
    fn pipe_pressure_stresses_the_wall() {
        let mut s = Session::default();
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "run", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "anchor", "nodes": [1]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "pipe", "set": "run", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "pipe", "radius": 20, "thickness": 10}, "orientation": [0, 0, 1]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "anchor"}}},
            {"command": "model.load.create", "params": {"name": "steam", "type": "pipe_pressure", "set": "run", "internal": 100}},
            {"command": "model.step.create", "params": {"name": "Press", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["steam"]}},
        ]);
        s.run_script(&script).unwrap();
        let Some(fieldcraft_model::Load::PipePressure { internal, external, .. }) = s.model.load("steam") else { panic!("no pipe pressure") };
        assert!((internal - 100e6).abs() < 1e-3 && *external == 0.0, "stored in pascals: {internal}");
        s.execute("solve.static", &json!({"step": "Press"})).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "Press", "nodes": [2], "elements": [1]})).unwrap();
        let pipe = &probe["elements"][0]["pipe"];
        let near = |v: &Value, want: f64| (v.as_f64().unwrap() - want).abs() < 1e-9 * 100.0;
        assert!(near(&pipe["hoop"][0], 500.0 / 3.0) && near(&pipe["hoop"][1], 200.0 / 3.0), "{probe}");
        assert!(near(&pipe["radial"][0], -100.0) && near(&pipe["radial"][1], 0.0), "{probe}");
        assert!(near(&pipe["axial"][0], 100.0 / 3.0) && near(&pipe["axial"][1], 100.0 / 3.0), "{probe}");
        let stretch = probe["nodes"][0]["displacement"][0].as_f64().unwrap();
        assert!((stretch - 0.4 * (100.0 / 3.0) * 1000.0 / 210000.0).abs() < 1e-9 * 0.07, "{probe}");
        assert_eq!(probe["units"]["hoop"], "MPa", "{probe}");
        // On a beam that is no pipe the pressure is refused when the model is checked.
        let circle = json!({"type": "beam", "profile": {"type": "circle", "radius": 20}, "orientation": [0, 0, 1]});
        s.execute("model.section.edit", &json!({"name": "pipe", "set": "run", "material": "Steel", "kind": circle})).unwrap();
        let err = s.execute("solve.static", &json!({"step": "Press"})).unwrap_err();
        assert!(err.to_string().contains("pipe profile that has a bore"), "{err}");
    }

    /// A beam section given as a general profile with a rectangle's section properties, typed in
    /// the display units (mm), is stored in SI and solves like the rectangle.
    #[test]
    fn a_general_beam_profile_from_commands_solves_like_its_shape() {
        let p = fieldcraft_model::BeamProfile::Rectangle { width: 1.0, height: 2.0 }.properties(0.3);
        let general =
            json!({"type": "general", "area": p.area, "iy": p.iy, "iz": p.iz, "torsion": p.torsion, "shear_y": p.shear_y, "shear_z": p.shear_z});
        let tip = |profile: Value| {
            let mut s = Session::default();
            s.run_script(&json!([
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [0, 0, 100]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
                {"command": "model.set.create", "params": {"name": "post", "elements": [1]}},
                {"command": "model.set.create", "params": {"name": "foot", "nodes": [1]}},
                {"command": "model.set.create", "params": {"name": "top", "nodes": [2]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "post", "set": "post", "material": "Steel", "kind": {"type": "beam", "profile": profile, "orientation": [1, 0, 0]}}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "foot"}}},
                {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "top"}, "vector": [1, 2, -3]}},
                {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            ]))
            .unwrap();
            s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
            let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [2]})).unwrap();
            let u: Vec<f64> = probe["nodes"][0]["displacement"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
            (s, u)
        };
        let (s, got) = tip(general);
        let (_, want) = tip(json!({"type": "rectangle", "width": 1, "height": 2}));
        assert!(got.iter().zip(&want).all(|(g, w)| (g - w).abs() <= 1e-12 * w.abs()), "{got:?} {want:?}");
        let Some(fieldcraft_model::SectionKind::Beam { profile: fieldcraft_model::BeamProfile::General { area, iy, .. }, .. }) =
            s.model.section("post").map(|x| x.kind)
        else {
            panic!("a general profile")
        };
        assert!((area / 2e-6 - 1.0).abs() < 1e-12 && (iy / (p.iy * 1e-12) - 1.0).abs() < 1e-12, "stored in SI: {area} {iy}");
    }

    /// A heat balance per load: the convection `Air` carries away what the heater's prescribed
    /// temperature supplies (#362).
    #[test]
    fn heat_flows_balance_per_load() {
        let mut s = Session::default();
        cantilever(&mut s);
        let script = json!([
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Heater", "type": "temperature", "target": {"set": "root"}, "value": 100}},
            {"command": "model.set.create", "params": {"name": "skin", "faces": (1..=6).map(|f| json!({"element": 10, "face": f})).collect::<Vec<_>>()}},
            {"command": "model.load.create", "params": {"name": "Air", "type": "convection", "set": "skin", "film": 0.5, "sink": 20}},
            {"command": "model.step.create", "params": {"name": "Therm", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["Heater"], "loads": ["Air"]}},
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.heat", &json!({"step": "Therm"})).unwrap();
        let flows = &r["heat_flows"];
        let air = flows["loads"].as_array().unwrap().iter().find(|l| l["name"] == "Air").unwrap();
        assert_eq!(air["type"], "convection");
        let (out, supplied) = (air["heat"].as_f64().unwrap(), flows["reactions"].as_f64().unwrap());
        assert!(out < 0.0 && supplied > 0.0, "{flows}");
        assert!(flows["imbalance"].as_f64().unwrap().abs() < 1e-6 * supplied, "{flows}");
        assert_eq!(s.results_report()["heat_flows"], *flows);
    }

    /// Radiation to the room through the command: its heat is reported per load, the balance
    /// closes, the ambient converts from the display's °C, and bad inputs are refused (#839).
    #[test]
    fn radiation_reports_its_heat_and_closes_the_balance() {
        let mut s = Session::default();
        cantilever(&mut s);
        let script = json!([
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Heater", "type": "temperature", "target": {"set": "root"}, "value": 400}},
            {"command": "model.set.create", "params": {"name": "skin", "faces": (1..=6).map(|f| json!({"element": 10, "face": f})).collect::<Vec<_>>()}},
            {"command": "model.load.create", "params": {"name": "Air", "type": "convection", "set": "skin", "film": 0.5, "sink": 20}},
            {"command": "model.load.create", "params": {"name": "Glow", "type": "radiation", "set": "skin", "emissivity": 0.9, "ambient": 20}},
            {"command": "model.step.create", "params": {"name": "Therm", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["Heater"], "loads": ["Air", "Glow"]}},
        ]);
        s.run_script(&script).unwrap();
        let Some(fieldcraft_model::Load::Radiation { ambient, .. }) = s.model.load("Glow") else { panic!("no radiation load") };
        assert!((ambient - 293.15).abs() < 1e-9, "stored in kelvin: {ambient}");
        let r = s.execute("solve.heat", &json!({"step": "Therm"})).unwrap();
        let flows = &r["heat_flows"];
        let load = |n: &str| flows["loads"].as_array().unwrap().iter().find(|l| l["name"] == n).unwrap().clone();
        assert_eq!(load("Glow")["type"], "radiation");
        let (glow, air, supplied) =
            (load("Glow")["heat"].as_f64().unwrap(), load("Air")["heat"].as_f64().unwrap(), flows["reactions"].as_f64().unwrap());
        assert!(glow < 0.0 && air < 0.0 && supplied > 0.0, "{flows}");
        assert!((supplied + glow + air).abs() < 1e-6 * supplied, "{flows}");
        assert!(flows["imbalance"].as_f64().unwrap().abs() < 1e-6 * supplied, "{flows}");
        for bad in
            [json!({"emissivity": 0}), json!({"emissivity": 1.5}), json!({"emissivity": "x"}), json!({"ambient": -300}), json!({"ambient": "-1 K"})]
        {
            let mut p = json!({"name": "Bad", "type": "radiation", "set": "skin", "emissivity": 0.5, "ambient": 20});
            for (k, v) in bad.as_object().unwrap() {
                p[k] = v.clone();
            }
            assert!(s.execute("model.load.create", &p).is_err(), "{p}");
        }
        // The form refuses an emissivity of 0 as the model does.
        let e =
            s.execute("model.load.create", &json!({"name": "Bad", "type": "radiation", "set": "skin", "emissivity": 0, "ambient": 20})).unwrap_err();
        assert!(e.to_string().contains("above 0"), "{e}");
    }

    #[test]
    fn transient_heat_probe_flux_follows_the_requested_frame() {
        // #822: the test beam's node 160 heats gradually; each frame must agree with a
        // separate solve ending at that time, not reuse the ten-second flux.
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        s.run_script(&json!([
            {"command": "model.material.edit", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9, "thermal": {"conductivity": 50, "specific_heat": 5e8, "expansion": 1e-5}}},
            {"command": "model.boundary_condition.create", "params": {"name": "cold", "type": "temperature", "target": {"set": "root"}, "value": 0}},
            {"command": "model.boundary_condition.create", "params": {"name": "hot", "type": "temperature", "target": {"set": "tip"}, "value": 100}},
            {"command": "model.step.create", "params": {"name": "Warm", "procedure": {"type": "heat_transfer", "transient": {"end_time": 10, "increment": 1, "initial_temperature": 0}}, "boundary_conditions": ["cold", "hot"]}}
        ])).unwrap();
        // Create the reference steps before solving so every result stays current.
        for end in [1, 5] {
            s.execute("model.step.create", &json!({"name": format!("Until{end}"), "procedure": {"type": "heat_transfer", "transient": {"end_time": end, "increment": 1, "initial_temperature": 0}}, "boundary_conditions": ["cold", "hot"]})).unwrap();
        }
        s.execute("solve.heat", &json!({"step": "Warm"})).unwrap();
        let last = s.execute("solve.probe", &json!({"step": "Warm", "nodes": [160], "frame": 10})).unwrap();
        let result = s.result("Warm").unwrap().clone();
        let mut changed = s.model.clone();
        let mut steel = changed.material("Steel").unwrap().clone();
        steel.thermal.as_mut().unwrap().conductivity = Some(fieldcraft_model::Directional::Isotropic(100.0));
        changed.replace_material("Steel", steel).unwrap();
        let error = result.published().unwrap().read_at("heat_flux", fieldcraft_solver::output::State::Frame(0), Some(&changed)).unwrap_err();
        assert!(error.to_string().contains("original model"));
        let default = s.execute("solve.probe", &json!({"step": "Warm", "nodes": [160]})).unwrap();
        assert_eq!(last, default);
        assert!(last["nodes"][0]["reaction"].is_number());
        for end in [1, 5] {
            let step = format!("Until{end}");
            s.execute("solve.heat", &json!({"step": step})).unwrap();
            let expected = s.execute("solve.probe", &json!({"step": step, "nodes": [160]})).unwrap();
            let actual = s.execute("solve.probe", &json!({"step": "Warm", "nodes": [160], "frame": end})).unwrap();
            assert_eq!(actual["time"], expected["time"]);
            assert_eq!(actual["nodes"][0]["temperature"], expected["nodes"][0]["temperature"]);
            assert_eq!(actual["nodes"][0]["heat_flux"], expected["nodes"][0]["heat_flux"]);
            assert_ne!(actual["nodes"][0]["heat_flux"], last["nodes"][0]["heat_flux"]);
            let result = s.result("Warm").unwrap();
            let at = result.nodes().binary_search(&160).unwrap();
            let values = s.field_values(result, crate::results::Field::HeatFlux, crate::results::Pick { mode: 1, frame: Some(end) }).unwrap();
            let vector = actual["nodes"][0]["heat_flux"].as_array().unwrap();
            let magnitude = vector.iter().map(|v| v.as_f64().unwrap().powi(2)).sum::<f64>().sqrt();
            let shown = crate::results::Field::HeatFlux.shown(result, values[at], s.units());
            assert!((shown - magnitude).abs() <= 1e-12 * magnitude);
            assert!(actual["nodes"][0].get("reaction").is_none());
        }
        let initial = s.execute("solve.probe", &json!({"step": "Warm", "nodes": [160], "frame": 0})).unwrap();
        assert_eq!(initial["time"], 0.0);
        assert_eq!(initial["nodes"][0]["temperature"], 0.0);
        for q in initial["nodes"][0]["heat_flux"].as_array().unwrap() {
            assert!(q.as_f64().unwrap().abs() < 1e-9, "{initial}");
        }
        assert!(initial["nodes"][0].get("reaction").is_none());
        s.execute("results.contour", &json!({"step":"Warm","field":"heat_flux"})).unwrap();
        let early = s.execute("results.frame", &json!({"step":"Warm","frame":0})).unwrap();
        assert!(early["contour"]["range"]["max"]["value"].as_f64().unwrap().abs() < 1e-9);
        assert!(early.get("heat_flows").is_none());
        assert!(s.execute("solve.probe", &json!({"step":"Warm","frame":0,"elements":[1]})).is_err());
        s.execute("results.frame", &json!({"step":"Warm","frame":10})).unwrap();
        s.execute("model.step.edit", &json!({"name":"Warm","output":["temperature"]})).unwrap();
        let stale = s.results_report();
        assert_eq!(stale["contour"]["field"], "heat_flux");
        let (result, current) = s.latest_result("Warm").unwrap();
        assert!(!current);
        let source = result.published().unwrap();
        use fieldcraft_solver::output::State;
        assert!(source.read_at("heat_flux", State::Frame(0), None).is_err());
        let error = source.read_at("heat_flux", State::Frame(0), Some(&s.model)).unwrap_err();
        assert!(error.to_string().contains("original model"));
        assert!(source.read_at("heat_flux", State::Final, None).is_ok());
        assert!(source.read_at("heat_flux", State::Mode(1), None).is_err());
        assert_eq!(result.kind().coordinate(State::Frame(1)), Some(1.0));
        assert_eq!(result.kind().coordinate(State::Frame(11)), None);
        let early = s.execute("results.frame", &json!({"step":"Warm","frame":0})).unwrap();
        assert!(early["contour_unavailable"].is_string());
        assert!(s.results_view.as_ref().unwrap().contour.is_none());
    }

    #[test]
    fn solve_heat_and_probe_temperatures() {
        // The cantilever bar as a conductor: 0 at the root, 100 at the tip, linear between.
        let mut s = Session::default();
        cantilever(&mut s);
        let script = json!([
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2, "specific_heat": 3, "expansion": 1e-5}}},
            {"command": "model.boundary_condition.create", "params": {"name": "cold", "type": "temperature", "target": {"set": "root"}, "value": 0}},
            {"command": "model.boundary_condition.create", "params": {"name": "hot", "type": "temperature", "target": {"set": "tip"}, "value": 100}},
            {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["cold", "hot"]}},
            {"command": "model.step.create", "params": {"name": "Warm", "procedure": {"type": "heat_transfer", "transient": {"end_time": 10, "increment": 1}}, "boundary_conditions": ["cold", "hot"]}},
        ]);
        s.run_script(&script).unwrap();
        let r = s.execute("solve.heat", &json!({"step": "Heat"})).unwrap();
        assert!((r["max_temperature"]["value"].as_f64().unwrap() - 100.0).abs() < 1e-9, "{r}");
        assert!(r["min_temperature"]["value"].as_f64().unwrap().abs() < 1e-9, "{r}");
        let probe = s.execute("solve.probe", &json!({"step": "Heat", "nodes": [6]})).unwrap();
        assert!((probe["nodes"][0]["temperature"].as_f64().unwrap() - 50.0).abs() < 1e-9, "{probe}");
        assert!((probe["nodes"][0]["heat_flux"][0].as_f64().unwrap() + 20.0).abs() < 1e-9, "{probe}");
        let w = s.execute("solve.heat", &json!({"step": "Warm"})).unwrap();
        assert_eq!(w["frames"], 11, "{w}");
        let bounds = ["lower", "upper"].map(|k| w["temperature_bounds"][k].as_f64().unwrap());
        assert!(bounds[0].abs() < 1e-9 && (bounds[1] - 100.0).abs() < 1e-9, "{w}");
        assert!(r["lowest_temperature"].is_null() && r["temperature_bounds"].is_null(), "a steady step has no history: {r}");
        let early = s.execute("solve.probe", &json!({"step": "Warm", "nodes": [6], "frame": 1})).unwrap();
        assert_eq!(early["time"], 1.0);
        assert!(s.execute("solve.probe", &json!({"step": "Warm", "nodes": [6], "frame": 99})).is_err());
        assert!(s.execute("solve.probe", &json!({"step": "Warm", "nodes": [999]})).is_err());
        assert!(s.execute("solve.heat", &json!({"step": "Bend"})).is_err(), "not a heat step");
        assert!(s.execute("solve.heat", &json!({"step": "Heat", "max_dofs": 0})).is_err());
        // The results display shows temperatures, undeformed.
        let view = crate::results::ResultsView::for_result(&s.latest_result("Heat").unwrap().0.clone(), &s.model);
        assert_eq!((view.contour, view.deformed), (Some(crate::results::Field::Temperature), false));
        let (heat, _) = s.latest_result("Heat").unwrap();
        let fields: Vec<_> = crate::results::Field::available(heat).collect();
        assert_eq!(fields, vec![crate::results::Field::Temperature, crate::results::Field::HeatFlux]);
        assert!(crate::results::displacements(heat, crate::results::Pick::default()).is_err());
    }

    /// `solve.nonlinear`: a cantilever bent far by a dead tip load, with its increment history,
    /// a frame per converged increment shown by `results.frame`, `solve.run` dispatching to it,
    /// and the same bits on 1, 2 and 7 threads.
    #[test]
    fn nonlinear_steps_solve_with_their_history_and_frames() {
        let solve = |threads: usize| -> (Value, u64, Session) {
            let mut s = Session::default();
            cantilever(&mut s);
            let script = json!([
                {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
                {"command": "model.step.create", "params": {"name": "Large", "procedure": {"type": "nonlinear_static", "initial_increment": 0.25},
                    "boundary_conditions": ["clamp"], "loads": ["push"]}},
                {"command": "model.load.edit", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -15]}},
            ]);
            s.run_script(&script).unwrap();
            let r = s.execute("solve.nonlinear", &json!({"step": "Large", "threads": threads})).unwrap();
            let hash = result_hash(&s, "Large");
            (r, hash, s)
        };
        let (r, one, mut s) = solve(1);
        for threads in [2, 7] {
            assert_eq!(solve(threads).1, one, "{threads} threads");
        }
        let increments = r["increments"].as_array().unwrap();
        assert!(increments.iter().any(|i| i["converged"] == true) && increments.last().unwrap()["load_factor"] == 1.0, "{r}");
        assert!(increments[0]["iterations"].as_array().is_some_and(|it| !it.is_empty() && it[0]["force"].is_number()), "{r}");
        let frames = r["frames"].as_array().unwrap().len();
        assert_eq!(frames, 1 + increments.iter().filter(|i| i["converged"] == true).count());
        // Far from linear: P L² / (E I) = 15·100/(1000/12) = 18, the tip swings well down and in.
        let tip = r["max_displacement"]["value"].as_f64().unwrap();
        assert!(tip > 8.0 && tip < 12.0, "{r}");
        let view = s.execute("results.frame", &json!({"step": "Large", "frame": 1})).unwrap();
        assert_eq!(view["view"]["frame"], 1, "{view}");
        assert!(view["load_factor"].as_f64().is_some_and(|f| f > 0.0 && f < 1.0), "{view}");
        assert!(s.execute("results.frame", &json!({"step": "Large", "frame": frames})).is_err());
        let probe = s.execute("solve.probe", &json!({"step": "Large", "nodes": [11]})).unwrap();
        assert!(probe["nodes"][0]["displacement"][2].as_f64().is_some_and(|w| w < -5.0), "{probe}");
        // solve.run solves every step with its own solver; the hostile caps are refused.
        assert!(s.execute("solve.nonlinear", &json!({"step": "Large", "max_newton_iterations": 0})).is_err());
        assert!(s.execute("solve.nonlinear", &json!({"step": "Large", "max_newton_iterations": 1e300})).is_err());
        let e = s.execute("solve.nonlinear", &json!({"step": "Large", "max_newton_iterations": 2})).unwrap_err().to_string();
        assert!(e.contains("Newton iterations"), "{e}");
        assert!(s.execute("solve.nonlinear", &json!({"step": "Bend"})).is_err(), "a linear step");
        let all = s.execute("solve.run", &json!({})).unwrap();
        assert_eq!(all["steps"].as_array().map(Vec::len), Some(3), "{all}");
    }

    /// A plastic 10×1×1 bar: step `Preload` pulls 0.05 at one end, step `Service` continues from it with a
    /// pull of 0.02.
    pub(crate) fn chained_bar(s: &mut Session) {
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8", "corners": [[0, 0, 0], [10, 0, 0], [10, 1, 0], [0, 1, 0], [0, 0, 1], [10, 0, 1], [10, 1, 1], [0, 1, 1]], "divisions": [2, 1, 1], "faces": {"6": "x0", "3": "y0", "1": "z0", "4": "x10"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Bar", "face": "x0"}]}},
            {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Bar", "face": "y0"}]}},
            {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Bar", "face": "z0"}]}},
            {"command": "model.set.create", "params": {"name": "x10", "geometry": [{"body": "Bar", "face": "x10"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0.3}, "plastic": {"type": "bilinear", "yield_stress": 200, "hardening_modulus": 2000, "hardening": "isotropic"}}},
            {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "sx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
            {"command": "model.boundary_condition.create", "params": {"name": "sy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
            {"command": "model.boundary_condition.create", "params": {"name": "sz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
            {"command": "model.boundary_condition.create", "params": {"name": "pull1", "type": "displacement", "target": {"set": "x10"}, "values": [0.05, null, null, null, null, null]}},
            {"command": "model.boundary_condition.create", "params": {"name": "pull2", "type": "displacement", "target": {"set": "x10"}, "values": [0.02, null, null, null, null, null]}},
            {"command": "model.step.create", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "initial_increment": 0.1, "max_increment": 0.1}, "boundary_conditions": ["sx", "sy", "sz", "pull1"], "loads": []}},
            {"command": "model.step.create", "params": {"name": "Service", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "continues_from": "Preload", "initial_increment": 0.1, "max_increment": 0.1}, "boundary_conditions": ["sx", "sy", "sz", "pull2"], "loads": []}},
        ])).unwrap();
    }

    /// Solving a continued nonlinear static step through `solve.nonlinear` (with or without the
    /// predecessor solved first) reproduces the `#1304` 10×1×1 bar benchmark.
    #[test]
    fn chained_nonlinear_steps_run_and_match_load_path() {
        let mut s = Session::default();
        chained_bar(&mut s);
        // Solving Service directly solves Preload too and stores both current.
        let r2 = s.execute("solve.nonlinear", &json!({"step": "Service"})).unwrap();
        assert!(s.result("Preload").is_some() && s.result("Service").is_some());
        let ep1 =
            s.execute("solve.probe", &json!({"step": "Preload", "elements": [1]})).unwrap()["elements"][0]["plastic_strain"][0].as_f64().unwrap();
        let ep2 = r2["max_plastic_strain"]["value"].as_f64().unwrap();
        assert!((ep1 - 0.0039604).abs() < 1e-6, "{ep1}");
        assert!((ep2 - 0.0048721).abs() < 1e-6, "{ep2}");
        let hist = s.execute("solve.history", &json!({"step": "Service", "sets": ["x10"]})).unwrap();
        let rx_sum = hist["sets"][0]["reaction"].as_array().unwrap().last().unwrap()[0].as_f64().unwrap();
        assert!((rx_sum + 209.744).abs() < 1e-2, "{rx_sum}");
    }

    /// #1305: a plastic bar pulled out and pushed back in one step (the `#1304` bar on a load path)
    /// keeps the equivalent plastic strain of every frame. Uniaxial stress, E = 200 000,
    /// σ_y = 200, isotropic hardening H = 2000, the end pulled to a strain of 0.005 at fraction 0.5,
    /// then back to 0.0035 and 0.002: in closed form ε_p = (ε − 0.001) E / (E + H) while loading,
    /// constant while unloading elastically, and reverse yielding at −(200 + H ε_p) = −207.92.
    #[test]
    fn plastic_strain_follows_each_frame_of_a_load_path() {
        // (fraction, ε_p): 0.0015 E/(E+H), 0.004 E/(E+H), unchanged, then the reverse yield's Δε_p = 184.16/202 000.
        let share: f64 = 200_000.0 / 202_000.0;
        let peak = 0.004 * share;
        let delta = (200_000.0 * (peak - 0.002) - (200.0 + 2000.0 * peak)) / 202_000.0;
        let expected = [0.0, 0.0015 * share, peak, peak, peak + delta];
        assert!((expected[4] - 0.0048721).abs() < 1e-7, "the issue's closed form: {expected:?}");
        let mut s = Session::default();
        chained_bar(&mut s);
        s.run_script(&json!([
            {"command": "model.step.delete", "params": {"name": "Service"}},
            {"command": "model.step.edit", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "initial_increment": 0.25, "max_increment": 0.25, "load_path": [[0, 0], [0.5, 1], [1, 0.4]]}, "output": ["displacement", "reaction_force", "stress", "plastic_strain"]}},
        ]))
        .unwrap();
        let solved = s.execute("solve.nonlinear", &json!({"step": "Preload"})).unwrap();
        assert!((solved["max_plastic_strain"]["value"].as_f64().unwrap() - expected[4]).abs() < 1e-9, "{solved}");
        for (k, want) in expected.iter().enumerate() {
            let probe = s.execute("solve.probe", &json!({"step": "Preload", "nodes": [1], "elements": [1, 2], "frame": k})).unwrap();
            assert_eq!(probe["frame"], k, "{probe}");
            for e in probe["elements"].as_array().unwrap() {
                for v in e["plastic_strain"].as_array().unwrap() {
                    assert!((v.as_f64().unwrap() - want).abs() < 1e-9, "frame {k}: {probe}");
                }
            }
            let at_node = probe["nodes"][0]["plastic_strain"].as_f64().unwrap();
            assert!((at_node - want).abs() < 1e-9, "frame {k}: {probe}");
            // The frame's contour, and the same through results.frame.
            s.execute("results.frame", &json!({"step": "Preload", "frame": k})).unwrap();
            let contour = s.execute("results.contour", &json!({"step": "Preload", "field": "equivalent_plastic_strain"})).unwrap();
            let max = contour["contour"]["range"]["max"]["value"].as_f64().unwrap();
            assert!((max - want).abs() < 1e-9, "frame {k}: {contour}");
        }
        // The same per frame as an XY plot against the load factor.
        let xy = s.execute("results.xy", &json!({"step": "Preload", "y": {"field": "equivalent_plastic_strain", "node": 1}})).unwrap();
        let plotted: Vec<f64> = xy["y"]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert_eq!(plotted.len(), expected.len(), "{xy}");
        assert!(plotted.iter().zip(&expected).all(|(a, b)| (a - b).abs() < 1e-9), "{plotted:?} against {expected:?}");
        // Frames out of range are refused by name.
        let err = s.execute("solve.probe", &json!({"step": "Preload", "nodes": [1], "frame": 5})).unwrap_err().to_string();
        assert!(err.contains("`frame` must be from 0 to 4"), "{err}");

        // Without plastic_strain in the output the frames keep none: the final state still has it,
        // an earlier frame's nodal value is null and its element results are refused by name.
        s.execute("model.step.edit", &json!({"name": "Preload", "output": ["displacement", "reaction_force", "stress"]})).unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Preload"})).unwrap();
        let last = s.execute("solve.probe", &json!({"step": "Preload", "nodes": [1], "elements": [1]})).unwrap();
        assert!((last["elements"][0]["plastic_strain"][0].as_f64().unwrap() - expected[4]).abs() < 1e-9, "{last}");
        assert_eq!(last["frame"], 4, "{last}");
        let early = s.execute("solve.probe", &json!({"step": "Preload", "nodes": [1], "frame": 2})).unwrap();
        assert!(early["nodes"][0]["plastic_strain"].is_null(), "{early}");
        assert!(early["nodes"][0]["stress"].is_array(), "the frame's own stress: {early}");
        let err = s.execute("solve.probe", &json!({"step": "Preload", "elements": [1], "frame": 2})).unwrap_err().to_string();
        assert!(err.contains("plastic_strain"), "{err}");
        s.execute("results.frame", &json!({"step": "Preload", "frame": 2})).unwrap();
        let contour = s.execute("results.contour", &json!({"step": "Preload", "field": "equivalent_plastic_strain"})).unwrap();
        assert!(contour["contour_unavailable"].as_str().is_some_and(|e| e.contains("was not saved at nonlinear increment 2")), "{contour}");
    }

    /// Solving a continued step first, with no results shown, shows that step, not the ancestor
    /// solved on the way; a view already shown stays.
    #[test]
    fn solving_a_continued_step_shows_the_step_asked_for() {
        let mut s = Session::default();
        chained_bar(&mut s);
        s.execute("solve.nonlinear", &json!({"step": "Service"})).unwrap();
        assert!(s.result("Preload").is_some());
        assert_eq!(s.results_view.as_ref().map(|v| v.step.as_str()), Some("Service"));
        let mut kept = Session::default();
        chained_bar(&mut kept);
        kept.execute("solve.nonlinear", &json!({"step": "Preload"})).unwrap();
        kept.execute("solve.nonlinear", &json!({"step": "Service"})).unwrap();
        assert_eq!(kept.results_view.as_ref().map(|v| v.step.as_str()), Some("Preload"));
    }

    /// solve.history of a nonlinear step lists each reference point's motion and reaction per frame.
    #[test]
    fn nonlinear_history_follows_the_reference_points() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "Strip", "kind": "quad8", "corners": [[0, 0, 0], [10.0, 0, 0], [10.0, 5.0, 0], [0, 5.0, 0]], "divisions": [2, 1], "edges": [{"corners": [1, 2], "name": "y0"}, {"corners": [4, 1], "name": "x0"}]}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Strip", "face": "area"}]}},
            {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Strip", "edge": "x0"}]}},
            {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Strip", "edge": "y0"}]}},
            {"command": "model.material.create", "params": {"name": "Rubber", "elastic": {"type": "isotropic", "young": 10.0, "poisson": 0.3}, "hyperelastic": {"type": "neo_hookean"}}},
            {"command": "model.reference_point.create", "params": {"name": "RP", "xyz": [0, 0, 0]}},
            {"command": "model.section.create", "params": {"name": "strip", "set": "all", "material": "Rubber", "kind": {"type": "generalized_plane_strain", "thickness": 2.0}, "reference_point": "RP"}},
            {"command": "model.boundary_condition.create", "params": {"name": "sx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
            {"command": "model.boundary_condition.create", "params": {"name": "sy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
            {"command": "model.boundary_condition.create", "params": {"name": "pull", "type": "displacement", "target": {"reference_point": "RP"}, "values": [null, null, 2.0, 0.0, 0.0, null]}},
            {"command": "model.step.create", "params": {"name": "Stretch", "procedure": {"type": "nonlinear_static"}, "boundary_conditions": ["sx", "sy", "pull"], "loads": []}},
        ])).unwrap();
        let r = s.execute("solve.nonlinear", &json!({"step": "Stretch"})).unwrap();
        let h = s.execute("solve.history", &json!({"step": "Stretch"})).unwrap();
        let points = h["reference_points"].as_array().unwrap();
        assert_eq!(points.len(), 1, "{h}");
        assert_eq!(points[0]["name"], "RP", "{h}");
        let frames = h["frames"].as_array().unwrap().len();
        for key in ["displacement", "reaction"] {
            let series = points[0][key].as_array().unwrap();
            assert_eq!(series.len(), frames, "{key}");
            assert!(series.iter().all(|v| v.as_array().is_some_and(|c| c.len() == 6)), "{key}");
        }
        assert!(points[0]["displacement"][0].as_array().unwrap().iter().all(|v| v.as_f64() == Some(0.0)), "{h}");
        assert!(points[0]["reaction"][0].as_array().unwrap().iter().all(|v| v.as_f64() == Some(0.0)), "{h}");
        let last = frames - 1;
        let end = &r["reference_points"][0];
        assert_eq!(points[0]["displacement"][last][2], end["displacement"][2], "{h}");
        assert_eq!(points[0]["reaction"][last][2], end["reaction"][2], "{h}");
        let axial: Vec<f64> = points[0]["reaction"].as_array().unwrap().iter().map(|q| q[2].as_f64().unwrap()).collect();
        assert!(axial.windows(2).all(|w| w[1] > w[0]), "{axial:?}");

        let mut plain = Session::default();
        cantilever(&mut plain);
        plain
            .run_script(&json!([
                {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
                {"command": "model.step.create", "params": {"name": "Large", "procedure": {"type": "nonlinear_static", "initial_increment": 0.25},
                    "boundary_conditions": ["clamp"], "loads": ["push"]}},
                {"command": "model.load.edit", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -15]}},
            ]))
            .unwrap();
        plain.execute("solve.nonlinear", &json!({"step": "Large"})).unwrap();
        let none = plain.execute("solve.history", &json!({"step": "Large"})).unwrap();
        assert_eq!(none["reference_points"], json!([]), "{none}");
    }

    /// Two blocks pressed together across a contact pair, as commands.
    pub(crate) fn pressed_blocks(s: &mut Session) {
        let script = json!([
            {"command": "mesh.block", "params": {"body": "Lower", "kind": "hex8", "corners": [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], "divisions": [2, 2, 1], "faces": {"1": "bottom", "2": "top"}}},
            {"command": "mesh.block", "params": {"body": "Upper", "kind": "hex8", "corners": [[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1], [0, 0, 2], [1, 0, 2], [1, 1, 2], [0, 1, 2]], "divisions": [3, 3, 1], "faces": {"1": "bottom", "2": "top"}, "merge": 0}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Lower"}, {"body": "Upper"}]}},
            {"command": "model.set.create", "params": {"name": "lower_top", "geometry": [{"body": "Lower", "face": "top"}]}},
            {"command": "model.set.create", "params": {"name": "upper_bottom", "geometry": [{"body": "Upper", "face": "bottom"}]}},
            {"command": "model.set.create", "params": {"name": "base", "geometry": [{"body": "Lower", "face": "bottom"}]}},
            {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Upper", "face": "top"}]}},
            {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000.0, "poisson": 0.0}}},
            {"command": "model.section.create", "params": {"name": "all", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
            {"command": "interaction.contact.pair", "params": {"name": "interface", "main": "lower_top", "secondary": "upper_bottom"}},
            {"command": "model.boundary_condition.create", "params": {"name": "base", "type": "fixed", "target": {"set": "base"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "push", "type": "displacement", "target": {"set": "top"}, "values": [0, 0, -0.02, null, null, null]}},
            {"command": "model.step.create", "params": {"name": "Squeeze", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false}, "boundary_conditions": ["base", "push"], "loads": []}}
        ]);
        s.run_script(&script).unwrap();
    }

    #[test]
    fn solve_and_probe_a_contact() {
        let mut s = Session::default();
        pressed_blocks(&mut s);
        let r = s.execute("solve.nonlinear", &json!({"step": "Squeeze"})).unwrap();
        let c = &r["contacts"][0];
        assert_eq!(c["name"], "interface");
        // ν = 0 and held ends: uniaxial strain 1% of E = 1000, over the unit area.
        let force = c["normal_force"].as_f64().unwrap();
        assert!((force - 10.0).abs() < 2e-3, "{r}");
        assert_eq!(c["closed_nodes"], 16, "{r}");
        // A secondary node gives its contact pressure, gap and status; a main one gives none.
        let third = 1.0 / 3.0;
        let probe = s.execute("solve.probe", &json!({"step": "Squeeze", "at": [[third, third, 1.0], [0.5, 0.5, 1.0]]})).unwrap();
        let contact = &probe["nodes"][0]["contact"][0];
        assert_eq!(contact["status"], "closed", "{probe}");
        assert!((contact["pressure"].as_f64().unwrap() - 10.0).abs() < 2e-3, "{probe}");
        assert!(contact["gap"].as_f64().unwrap() < 0.0, "{probe}");
        assert!(probe["nodes"][1].get("contact").is_none(), "{probe}");
        // The contact fields on the results display.
        let v = s.execute("results.contour", &json!({"step": "Squeeze", "field": "contact_pressure"})).unwrap();
        let range = &v["contour"]["range"];
        assert!((range["max"]["value"].as_f64().unwrap() - 10.0).abs() < 2e-3 && range["min"]["value"] == 0.0, "{v}");
        let status = s.execute("results.contour", &json!({"step": "Squeeze", "field": "contact_status"})).unwrap();
        assert_eq!(status["contour"]["range"]["max"]["value"], 1.0, "{status}");
        // The linear analyses refuse the contact by name.
        s.execute(
            "model.step.create",
            &json!({"name": "Linear", "procedure": {"type": "static"}, "boundary_conditions": ["base", "push"], "loads": []}),
        )
        .unwrap();
        let check = s.execute("model.check", &json!({})).unwrap();
        let diags = check["diagnostics"].as_array().unwrap();
        assert!(
            diags.iter().any(|d| d["severity"] == "warning"
                && d["subject"] == "step `Linear`"
                && d["message"]
                    == "contact needs a nonlinear static step: change step `Linear`'s procedure (one increment is enough for small sliding)"),
            "{check}"
        );
        let e = s.execute("solve.static", &json!({"step": "Linear"})).unwrap_err().to_string();
        assert!(
            e.contains("interface")
                && e.contains("contact needs a nonlinear static step: change step `Linear`'s procedure (one increment is enough for small sliding)"),
            "{e}"
        );
        // Switching the linear static step to small-sliding, one-increment nonlinear static clears
        // the warning and lets it solve in one increment.
        s.execute(
            "model.step.edit",
            &json!({"name": "Linear", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "initial_increment": 1.0}}),
        )
        .unwrap();
        let check_after = s.execute("model.check", &json!({})).unwrap();
        assert!(!check_after["diagnostics"].as_array().unwrap().iter().any(|d| d["subject"] == "step `Linear`"), "{check_after}");
        let solved_linear = s.execute("solve.nonlinear", &json!({"step": "Linear"})).unwrap();
        assert_eq!(solved_linear["increments"].as_array().unwrap().len(), 1, "{solved_linear}");
    }

    #[test]
    fn solve_and_probe_a_frictional_contact() {
        let mut s = Session::default();
        pressed_blocks(&mut s);
        s.execute("interaction.contact.edit", &json!({"name": "interface", "surfaces": {"type": "pair", "main": "lower_top", "secondary": "upper_bottom"}, "friction": {"static": 0.2}})).unwrap();
        s.execute(
            "model.boundary_condition.edit",
            &json!({"name": "push", "type": "displacement", "target": {"set": "top"}, "values": [0.05, 0, -0.02, null, null, null]}),
        )
        .unwrap();
        let r = s.execute("solve.nonlinear", &json!({"step": "Squeeze"})).unwrap();
        let c = &r["contacts"][0];
        assert_eq!(c["slipping_nodes"], 16, "{r}");
        // Slipping, the interface carries μ N sideways.
        let (n, t) = (c["force"][2].as_f64().unwrap(), c["force"][0].as_f64().unwrap());
        assert!((t + 0.2 * n).abs() < 1e-3 * n, "{r}");
        let third = 1.0 / 3.0;
        let probe = s.execute("solve.probe", &json!({"step": "Squeeze", "at": [[third, third, 1.0]]})).unwrap();
        let contact = &probe["nodes"][0]["contact"][0];
        assert_eq!(contact["status"], "slip", "{probe}");
        assert!(contact["shear"][0].as_f64().unwrap() < 0.0 && contact["slip"][0].as_f64().unwrap() > 0.0, "{probe}");
        let v = s.execute("results.contour", &json!({"step": "Squeeze", "field": "contact_status"})).unwrap();
        assert_eq!(v["contour"]["range"]["max"]["value"], 2.0, "{v}");
        let v = s.execute("results.contour", &json!({"step": "Squeeze", "field": "contact_shear"})).unwrap();
        assert!(v["contour"]["range"]["max"]["value"].as_f64().unwrap() > 1.0, "{v}");
    }

    /// A chip with a pad on it, both in a pocket of air (tet4), the chip and pad hex8 at other
    /// sizes: tie `air` holds the chip's and the pad's sides on the air, tie `chip` the pad's
    /// underside on the chip. The pad's bottom edge is on both ties' secondary surfaces, and the
    /// chip's top edge, the main nodes there, follows the air: two constraints per edge node that
    /// nearly repeat each other.
    fn chip_pad_air(s: &mut Session) {
        let (_dir, opened) = super::super::datum::tests::scripted(json!([
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 6, "corner": [0, 0, 0], "body_name": "Air"}},
            {"command": "solid.box", "params": {"length": 8, "width": 8, "height": 3, "corner": [6, 6, 0], "operation": "cut"}},
            {"command": "solid.box", "params": {"length": 8, "width": 8, "height": 2, "corner": [6, 6, 0], "operation": "new_body", "body_name": "Chip"}},
            {"command": "solid.box", "params": {"length": 8, "width": 8, "height": 1, "corner": [6, 6, 2], "operation": "new_body", "body_name": "Pad"}},
        ]));
        *s = opened;
        std::mem::forget(_dir);
        s.execute("mesh.tet.generate", &json!({"body": "Air", "size": 2.0})).unwrap();
        s.execute("mesh.hex.generate", &json!({"body": "Chip", "size": 0.8})).unwrap();
        s.execute("mesh.hex.generate", &json!({"body": "Pad", "size": 0.45})).unwrap();
        let m = &s.model;
        // Element faces of a body all of whose nodes satisfy `on`.
        let faces = |body: &str, on: &dyn Fn([f64; 3]) -> bool| -> Vec<Value> {
            m.body_elements(body)
                .into_iter()
                .flat_map(|e| (1..=m.element(e).unwrap().kind.faces().len() as u8).map(move |f| (e, f)))
                .filter(|&(e, f)| {
                    let ns = m.face_nodes(fieldcraft_model::ElementFace { element: e, face: f }).unwrap();
                    // In millimetres, as the design is.
                    ns.iter().all(|n| on(crate::units::to_geometry_point(m.node(*n).unwrap().xyz)))
                })
                .map(|(e, f)| json!({"element": e, "face": f}))
                .collect()
        };
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
        let side = |p: [f64; 3]| near(p[0], 6.0) || near(p[0], 14.0) || near(p[1], 6.0) || near(p[1], 14.0);
        let pocket = |p: [f64; 3]| {
            (side(p) && p[2] < 3.0 + 1e-6 && (6.0 - 1e-6..=14.0 + 1e-6).contains(&p[0]) && (6.0 - 1e-6..=14.0 + 1e-6).contains(&p[1]))
                || (near(p[2], 3.0) && (6.0 - 1e-6..=14.0 + 1e-6).contains(&p[0]) && (6.0 - 1e-6..=14.0 + 1e-6).contains(&p[1]))
        };
        let outer = |p: [f64; 3]| near(p[0], 0.0) || near(p[0], 20.0) || near(p[1], 0.0) || near(p[1], 20.0) || near(p[2], 6.0);
        let mut sides = faces("Chip", &|p| side(p));
        sides.extend(faces("Pad", &|p| side(p)));
        let script = json!([
            {"command": "model.set.create", "params": {"name": "all", "elements": m.elements().keys().collect::<Vec<_>>()}},
            {"command": "model.set.create", "params": {"name": "chip", "elements": m.body_elements("Chip")}},
            {"command": "model.set.create", "params": {"name": "pocket", "faces": faces("Air", &pocket)}},
            {"command": "model.set.create", "params": {"name": "sides", "faces": sides}},
            {"command": "model.set.create", "params": {"name": "chip_top", "faces": faces("Chip", &|p| near(p[2], 2.0))}},
            {"command": "model.set.create", "params": {"name": "pad_bottom", "faces": faces("Pad", &|p| near(p[2], 2.0))}},
            {"command": "model.set.create", "params": {"name": "outside", "faces": faces("Air", &outer)}},
            {"command": "model.material.create", "params": {"name": "M", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0.3}, "thermal": {"conductivity": 0.5}}},
            {"command": "model.section.create", "params": {"name": "S", "set": "all", "material": "M", "kind": {"type": "solid"}}},
            {"command": "interaction.tie", "params": {"name": "air", "main": "pocket", "secondary": "sides", "position_tolerance": 0.1}},
            {"command": "interaction.tie", "params": {"name": "chip", "main": "chip_top", "secondary": "pad_bottom", "position_tolerance": 0.1}},
            {"command": "model.load.create", "params": {"name": "Q", "type": "heat_source", "set": "chip", "power": 1}},
            {"command": "model.load.create", "params": {"name": "Room", "type": "convection", "set": "outside", "film": 0.01, "sink": 25}},
            {"command": "model.step.create", "params": {"name": "Steady", "procedure": {"type": "heat_transfer"}, "loads": ["Q", "Room"]}},
        ]);
        s.run_script(&script).unwrap();
    }

    /// #389: a node on the secondary surfaces of two ties follows their main surfaces together,
    /// so the heat balances to round-off and no temperature drops below the surroundings'. (With
    /// a constraint per tie, this model put 335 W more in than the 128 W supplied, and some
    /// temperatures below 0.)
    #[test]
    fn nodes_in_two_ties_keep_the_heat_balance() {
        let mut s = Session::default();
        chip_pad_air(&mut s);
        let r = s.execute("solve.heat", &json!({"step": "Steady"})).unwrap();
        let flows = &r["heat_flows"];
        let supplied = flows["loads"].as_array().unwrap().iter().find(|l| l["name"] == "Q").unwrap()["heat"].as_f64().unwrap();
        assert!((supplied - 128.0).abs() < 1e-9, "{flows}");
        assert!(flows["imbalance"].as_f64().unwrap().abs() < 1e-9 * supplied, "{flows}");
        assert!(r["min_temperature"]["value"].as_f64().unwrap() > 25.0, "{r}");
        let warnings = r["warnings"].to_string();
        assert!(warnings.contains("ties `air`, `chip`"), "{warnings}");
    }

    /// Two ties on one interface in opposite directions hold every node there twice: an error
    /// naming both, not a field.
    #[test]
    fn ties_both_ways_on_one_interface_are_an_error_naming_them() {
        let mut s = Session::default();
        chip_pad_air(&mut s);
        s.execute("interaction.tie", &json!({"name": "back", "main": "pad_bottom", "secondary": "chip_top", "position_tolerance": 0.1})).unwrap();
        let e = s.execute("solve.heat", &json!({"step": "Steady"})).unwrap_err().to_string();
        assert!(e.contains("tie `back`") && e.contains("tie `chip`"), "{e}");
    }

    /// The solver's frozen cavity (its sides and its k² on `[4, 2, 3]` cells), so that the bound
    /// below follows a refreeze.
    mod frozen_cavity {
        include!("../../../solver/tests/frozen/cavity.rs");
    }

    /// A 1 × 0.5 × 0.75 box of tetrahedra in air, its walls perfect conductors, and a cavity
    /// step `Modes` of 3 modes at order 2 (`divisions` cells per axis, elements of `kind`).
    fn cavity_box(s: &mut Session, kind: &str, divisions: [u32; 3]) {
        let corners = json!([[0, 0, 0], [1, 0, 0], [1, 0.5, 0], [0, 0.5, 0], [0, 0, 0.75], [1, 0, 0.75], [1, 0.5, 0.75], [0, 0.5, 0.75]]);
        let faces = json!({"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"});
        let walls: Vec<Value> = ["x0", "x1", "y0", "y1", "z0", "z1"].iter().map(|f| json!({"body": "Box", "face": f})).collect();
        for (cmd, params) in [
            ("mesh.block", json!({"body": "Box", "kind": kind, "corners": corners, "divisions": divisions, "faces": faces})),
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Box"}]})),
            ("model.set.create", json!({"name": "walls", "geometry": walls})),
            ("model.material.create", json!({"name": "Air", "electromagnetic": {}})),
            ("model.section.create", json!({"name": "air", "set": "all", "material": "Air", "kind": {"type": "solid"}})),
            ("model.boundary_condition.create", json!({"name": "pec", "type": "perfect_conductor", "target": {"set": "walls"}})),
            ("model.step.create", json!({"name": "Modes", "procedure": {"type": "cavity", "modes": 3, "order": 2}, "boundary_conditions": ["pec"]})),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
    }

    /// A cavity through the commands, as an agent builds one: a block of tetrahedra with its six
    /// faces named, a material with electromagnetic properties, a perfect conductor on the faces,
    /// a cavity step, solve.cavity (and solve.run), the field's contours and a probe.
    #[test]
    fn a_cavity_is_built_and_solved_through_the_commands() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [4, 2, 3]);
        let reply = s.execute("solve.cavity", &json!({})).unwrap();
        assert_eq!(reply["modes"].as_array().map(Vec::len), Some(3), "{reply}");
        assert_eq!(reply["warnings"], json!([]), "{reply}");
        // TE101 of the box as the model holds it (SI): k² = (π/a)² + (π/d)².
        let extent = |axis: usize| s.model.nodes().values().map(|n| n.xyz[axis]).fold(0.0, f64::max);
        let k = (std::f64::consts::PI / extent(0)).hypot(std::f64::consts::PI / extent(2));
        let exact = k * fieldcraft_solver::cavity::SPEED_OF_LIGHT / (2.0 * std::f64::consts::PI);
        let first = match s.latest_result("Modes").map(|(r, _)| r.kind()) {
            Some(crate::results::Kind::Cavity(c)) => c.modes[0].frequency,
            _ => panic!("a cavity result"),
        };
        // The same box, cells and order as the solver's frozen cavity, whose six lowest k² are
        // within its mesh error of the closed form: TE101's frequency within half of it.
        let bound = frozen_cavity::mesh_error(2) / 2.0;
        assert!((first / exact - 1.0).abs() < bound, "{first} against {exact}, bound {bound}");
        // And it is the solver's result for the model the session holds.
        let direct = fieldcraft_solver::solve_cavity(&s.model, Some("Modes"), &fieldcraft_solver::Limits::default()).unwrap();
        assert_eq!(direct.modes.first().map(|m| m.frequency), Some(first));
        // The field is what the results show, by mode, and what a probe reads.
        let contour = s.execute("results.contour", &json!({"field": "electric_field_y"})).unwrap();
        assert!(contour.to_string().contains("electric_field_y"), "{contour}");
        let probe = s.execute("solve.probe", &json!({"step": "Modes", "mode": 1, "nodes": [1]})).unwrap();
        assert!(probe.to_string().contains("electric_field"), "{probe}");
        assert!(s.execute("results.contour", &json!({"field": "von_mises"})).is_err());
        // Each mode is shown by results.modes, as a field (not a deformation).
        let second = s.execute("results.modes", &json!({"mode": 2})).unwrap();
        assert_eq!((second["view"]["mode"].as_u64(), second["view"]["deformed"].as_bool()), (Some(2), Some(false)), "{second}");
        // A path plot and a saved view keep the mode they show.
        let path = s
            .execute("results.path", &json!({"step": "Modes", "field": "electric_field", "points": [[0.1, 0.25, 0.3], [0.9, 0.25, 0.3]], "mode": 2}))
            .unwrap();
        assert_eq!(path["mode"], 2, "{path}");
        s.execute("view.save", &json!({"name": "second"})).unwrap();
        let views = s.execute("view.list", &json!({})).unwrap();
        assert!(views.to_string().contains(r#""mode":2"#), "{views}");
        // solve.run solves it as well.
        let all = s.execute("solve.run", &json!({})).unwrap();
        assert_eq!(all["steps"][0]["procedure"], "cavity", "{all}");
    }

    /// Copper walls through the commands: the reply and the results list each mode's quality
    /// factor, which grows as √σ (crates/solver/tests/cavity.rs checks it against Pozar's);
    /// hostile conductors are refused.
    #[test]
    fn a_conductor_gives_the_modes_their_quality_factor() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [2, 1, 2]);
        let copper = json!({"name": "pec", "type": "conductor", "target": {"set": "walls"}, "conductivity": 5.8e7});
        s.execute("model.boundary_condition.edit", &copper).unwrap();
        let reply = s.execute("solve.cavity", &json!({})).unwrap();
        let q = reply["modes"][0]["quality"].as_f64().unwrap_or_else(|| panic!("{reply}"));
        let listed = s.execute("results.modes", &json!({"mode": 1})).unwrap();
        assert_eq!(listed["modes"][0]["quality"].as_f64(), Some(q), "{listed}");
        let mut silver = copper.clone();
        silver["conductivity"] = json!(4.0 * 5.8e7);
        s.execute("model.boundary_condition.edit", &silver).unwrap();
        let reply = s.execute("solve.cavity", &json!({})).unwrap();
        let ratio = reply["modes"][0]["quality"].as_f64().unwrap() / q;
        assert!((ratio - 2.0).abs() < 1e-9, "{ratio}");
        for bad in [
            json!({"name": "c", "type": "conductor", "target": {"set": "walls"}, "conductivity": 0}),
            json!({"name": "c", "type": "conductor", "target": {"set": "walls"}, "conductivity": -1}),
            json!({"name": "c", "type": "conductor", "target": {"set": "walls"}, "conductivity": "copper"}),
            json!({"name": "c", "type": "conductor", "target": {"set": "walls"}, "conductivity": 5.8e7, "permeability": 0}),
            json!({"name": "c", "type": "conductor", "target": {"set": "walls"}}),
            json!({"name": "c", "type": "conductor", "target": {"reference_point": "RP"}, "conductivity": 5.8e7}),
        ] {
            assert!(s.execute("model.boundary_condition.create", &bad).is_err(), "{bad}");
        }
    }

    /// A conductor's conductivity goes through the units: a bare number is S/m in every
    /// preset, as it was before the quantity existed; a value with its unit converts; an override
    /// of the display unit applies to bare numbers and to what a form shows; the model keeps S/m.
    #[test]
    fn a_conductivity_is_typed_in_its_unit_and_stored_in_siemens_per_metre() {
        use fieldcraft_model::BoundaryCondition;
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [2, 1, 2]);
        let edit = |s: &mut Session, conductivity: Value| {
            s.execute(
                "model.boundary_condition.edit",
                &json!({"name": "pec", "type": "conductor", "target": {"set": "walls"}, "conductivity": conductivity}),
            )
        };
        let stored = |s: &Session| match s.model.boundary_condition("pec") {
            Some(BoundaryCondition::Conductor { conductivity, .. }) => Some(*conductivity),
            _ => None,
        };
        for system in ["mm-t-s-N-MPa", "m-kg-s-N-Pa", "mm-kg-ms-kN-GPa", "mm-g-ms-N-MPa", "in-lbf-s-psi"] {
            s.execute("model.units", &json!({"system": system})).unwrap();
            for typed in [json!(5.8e7), json!("58 MS/m"), json!("5.8e4 S/mm"), json!({"value": 58, "unit": "MS/m"})] {
                edit(&mut s, typed.clone()).unwrap_or_else(|e| panic!("{system} {typed}: {e}"));
                assert_eq!(stored(&s), Some(5.8e7), "{system} {typed}");
            }
        }
        // A conductivity of another dimension, or a conductance, is refused and changes nothing.
        for bad in [json!("15 W/(m*K)"), json!("5.8e7 S"), json!("copper")] {
            assert!(edit(&mut s, bad.clone()).is_err(), "{bad}");
            assert_eq!(stored(&s), Some(5.8e7), "{bad}");
        }
        // Shown in MS/m: a bare 38 is aluminium's 3.8e7 S/m, and a form is filled with 38.
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa", "overrides": {"electrical_conductivity": "MS/m"}})).unwrap();
        edit(&mut s, json!(38)).unwrap();
        assert_eq!(stored(&s), Some(3.8e7));
        let definition = json!({"name": "pec", "type": "conductor", "target": {"set": "walls"}, "conductivity": 3.8e7});
        let shown = crate::units::shown_params("model.boundary_condition.create", &definition, s.units()).unwrap();
        assert_eq!(shown["conductivity"], json!(38.0), "{shown}");
    }

    /// A driven step and its waveguide ports through the commands: defined, checked, refused when
    /// they are wrong, and not solved yet.
    #[test]
    fn a_driven_step_is_defined_through_the_commands() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [2, 1, 2]);
        for (cmd, params) in [
            ("model.set.create", json!({"name": "in", "geometry": [{"body": "Box", "face": "z0"}]})),
            ("model.boundary_condition.create", json!({"name": "p1", "type": "waveguide_port", "target": {"set": "in"}, "port": 1})),
            (
                "model.step.create",
                json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": 2e11, "stop_hz": 3e11, "points": 3}, "boundary_conditions": ["p1"]}),
            ),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
        let step = s.model.steps().iter().find(|st| st.name == "Sweep").map(|st| st.procedure.clone());
        assert_eq!(step, Some(fieldcraft_model::Procedure::Driven { start_hz: 2e11, stop_hz: 3e11, points: 3, order: 2 }));
        // A port on a set without faces is named as a port, not as a conductor.
        let first = s.model.elements().keys().next().copied().unwrap();
        s.execute("model.set.create", &json!({"name": "cell", "elements": [first]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "loose", "type": "waveguide_port", "target": {"set": "cell"}, "port": 2}))
            .unwrap();
        s.execute("model.step.activate", &json!({"step": "Sweep", "boundary_conditions": ["loose"]})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("no element faces for the waveguide port"), "{check}");
        s.execute("model.step.activate", &json!({"step": "Sweep", "boundary_conditions": ["loose"], "active": false})).unwrap();
        s.execute("model.boundary_condition.delete", &json!({"name": "loose"})).unwrap();
        // Without a port the check says what is missing.
        s.execute("model.step.create", &json!({"name": "Bare", "procedure": {"type": "driven", "start_hz": 2e11, "stop_hz": 3e11}})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("needs a waveguide port"), "{check}");
        let refused = s.execute("solve.run", &json!({})).unwrap_err().to_string();
        assert!(refused.contains("waveguide port"), "{refused}");
        for bad in [
            json!({"name": "q", "type": "waveguide_port", "target": {"set": "in"}, "port": 0}),
            json!({"name": "q", "type": "waveguide_port", "target": {"set": "in"}, "port": 65}),
            json!({"name": "q", "type": "waveguide_port", "target": {"set": "in"}}),
            json!({"name": "q", "type": "waveguide_port", "target": {"reference_point": "RP"}, "port": 1}),
        ] {
            assert!(s.execute("model.boundary_condition.create", &bad).is_err(), "{bad}");
        }
        for bad in [
            json!({"type": "driven", "start_hz": 0, "stop_hz": 1e9}),
            json!({"type": "driven", "start_hz": 2e9, "stop_hz": 1e9, "points": 3}),
            json!({"type": "driven", "start_hz": 1e9, "stop_hz": 2e9, "points": 0}),
            json!({"type": "driven", "start_hz": 1e9, "stop_hz": 2e9, "points": 3, "order": 3}),
        ] {
            assert!(s.execute("model.step.create", &json!({"name": "Bad", "procedure": bad})).is_err(), "{bad}");
        }
    }

    /// A lumped port through the commands: its resistance in ohms or with its unit, stored in SI;
    /// it drives a step with no waveguide port; wrong and hostile values are refused.
    #[test]
    fn a_lumped_port_is_defined_through_the_commands() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [2, 1, 2]);
        let port = |resistance: Value, direction: Value| json!({"name": "feed", "type": "lumped_port", "target": {"set": "in"}, "port": 1, "resistance": resistance, "direction": direction});
        s.execute("model.set.create", &json!({"name": "in", "geometry": [{"body": "Box", "face": "z0"}]})).unwrap();
        s.execute("model.boundary_condition.create", &port(json!("0.05 kΩ"), json!([0, 2, 0]))).unwrap();
        let stored = |s: &Session| match s.model.boundary_condition("feed") {
            Some(fieldcraft_model::BoundaryCondition::LumpedPort { resistance, direction, .. }) => (*resistance, *direction),
            other => panic!("{other:?}"),
        };
        assert_eq!(stored(&s), (50.0, [0.0, 2.0, 0.0]));
        s.execute("model.boundary_condition.edit", &port(json!(75), json!([0, 1, 0]))).unwrap();
        assert_eq!(stored(&s), (75.0, [0.0, 1.0, 0.0]));
        let step = json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": 2e8, "stop_hz": 2e8}, "boundary_conditions": ["feed"]});
        s.execute("model.step.create", &step).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(!check.contains("needs a waveguide port"), "{check}");
        assert!(!check.contains("a cavity step ignores it"), "{check}");
        // A cavity step says that the port's resistance does not load its modes.
        s.execute("model.step.activate", &json!({"step": "Modes", "boundary_conditions": ["feed"]})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("a cavity step ignores it and its resistance"), "{check}");
        let up = json!([0, 1, 0]);
        for bad in [
            port(json!(0), up.clone()),
            port(json!(-50), up.clone()),
            port(json!("1e999 Ω"), up.clone()),
            port(json!("50 V"), up.clone()),
            port(json!(null), up.clone()),
            port(json!(50), json!([0, 0, 0])),
            port(json!(50), json!([0, 1])),
            port(json!(50), json!(null)),
            json!({"name": "feed", "type": "lumped_port", "target": {"set": "in"}, "port": 65, "resistance": 50, "direction": up}),
        ] {
            assert!(s.execute("model.boundary_condition.edit", &bad).is_err(), "{bad}");
        }
        assert_eq!(stored(&s), (75.0, [0.0, 1.0, 0.0]));
    }

    /// Two lumped ports, 50 Ω and 100 Ω, across the ends of a parallel-plate line through
    /// solve.driven: the reply gives their resistances and no β, and the stored result reads back.
    #[test]
    fn lumped_ports_give_a_lines_s_matrix() {
        let mut s = Session::default();
        // In the session's millimetres: plates 3 mm wide, 0.5 mm apart, 10 mm long.
        let corners = json!([[0, 0, 0], [3, 0, 0], [3, 0.5, 0], [0, 0.5, 0], [0, 0, 10], [3, 0, 10], [3, 0.5, 10], [0, 0.5, 10]]);
        let faces = json!({"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"});
        let port = |name: &str, number: u32, ohms: f64| json!({"name": name, "type": "lumped_port", "target": {"set": name}, "port": number, "resistance": ohms, "direction": [0, 1, 0]});
        for (cmd, params) in [
            ("mesh.block", json!({"body": "Box", "kind": "tet4", "corners": corners, "divisions": [2, 1, 6], "faces": faces})),
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Box"}]})),
            ("model.set.create", json!({"name": "plates", "geometry": [{"body": "Box", "face": "y0"}, {"body": "Box", "face": "y1"}]})),
            ("model.set.create", json!({"name": "in", "geometry": [{"body": "Box", "face": "z0"}]})),
            ("model.set.create", json!({"name": "out", "geometry": [{"body": "Box", "face": "z1"}]})),
            ("model.material.create", json!({"name": "Air", "electromagnetic": {}})),
            ("model.section.create", json!({"name": "air", "set": "all", "material": "Air", "kind": {"type": "solid"}})),
            ("model.boundary_condition.create", json!({"name": "plates", "type": "perfect_conductor", "target": {"set": "plates"}})),
            ("model.boundary_condition.create", port("in", 1, 50.0)),
            ("model.boundary_condition.create", port("out", 2, 100.0)),
            (
                "model.step.create",
                json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": 5e9, "stop_hz": 5e9}, "boundary_conditions": ["plates", "in", "out"]}),
            ),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
        let reply = s.execute("solve.driven", &json!({})).unwrap();
        for (k, ohms) in [(0, 50.0), (1, 100.0)] {
            let p = &reply["ports"][k];
            assert_eq!((&p["mode"], &p["resistance"], &p["cutoff"]), (&json!("lumped"), &json!(ohms), &json!(null)), "{reply}");
            assert!((p["width"].as_f64().unwrap() - 3.0).abs() < 1e-9 && (p["height"].as_f64().unwrap() - 0.5).abs() < 1e-9, "{reply}");
        }
        // The network's |S21|² = 4 R₁ R₂ / |(R₁ + R₂) cos βL + j (Z₀ + R₁ R₂ / Z₀) sin βL|², Z₀ = η d / w
        // (Pozar table 4.1 and §4.4).
        let c0 = fieldcraft_solver::cavity::SPEED_OF_LIGHT;
        let z0 = fieldcraft_solver::cavity::VACUUM_PERMEABILITY * c0 / 6.0;
        let (sin, cos) = (std::f64::consts::TAU * 5e9 / c0 * 0.01).sin_cos();
        let expected = 2.0 * 5000f64.sqrt() / (150.0 * cos).hypot((z0 + 5000.0 / z0) * sin);
        let s21 = &reply["points"][0]["s"][1][0];
        let magnitude = s21[0].as_f64().unwrap().hypot(s21[1].as_f64().unwrap());
        assert!((magnitude - expected).abs() < 1e-3, "|S21| {magnitude}, {expected}");
        let modes = s.execute("results.port_modes", &json!({"step": "Sweep"})).unwrap();
        assert_eq!(modes["ports"], reply["ports"]);
        assert_eq!((&modes["points"][0]["beta"], &modes["points"][0]["guide_wavelength"]), (&json!([null, null]), &json!([null, null])));
        assert_eq!(s.execute("results.sparameters", &json!({"step": "Sweep"})).unwrap()["modes"], json!(["lumped", "lumped"]));
    }

    /// Open boundaries and sources through the commands: an absorbing boundary, a matched layer,
    /// a dipole (its point in the session's millimetres, stored in metres) and a plane wave drive
    /// a driven step; ports and sources together, a source in a cavity step and hostile values
    /// are refused.
    #[test]
    fn open_boundaries_and_sources_are_defined_through_the_commands() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [2, 1, 2]);
        for (cmd, params) in [
            ("model.boundary_condition.create", json!({"name": "open", "type": "absorbing", "target": {"set": "walls"}})),
            ("model.boundary_condition.create", json!({"name": "layer", "type": "matched_layer", "target": {"set": "all"}, "reflection": 1e-6})),
            ("model.load.create", json!({"name": "feed", "type": "dipole", "point": [500, 250, 375], "moment": [0, 0, 1e-3]})),
            ("model.load.create", json!({"name": "wave", "type": "plane_wave", "direction": [1, 0, 0], "field": [0, 0, 1]})),
            (
                "model.step.create",
                json!({"name": "Radiate", "procedure": {"type": "driven", "start_hz": 2e8, "stop_hz": 2e8}, "boundary_conditions": ["open"], "loads": ["feed"]}),
            ),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
        assert_eq!(s.model.load("feed"), Some(&fieldcraft_model::Load::Dipole { point: [0.5, 0.25, 0.375], moment: [0.0, 0.0, 1e-3] }));
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(!check.contains("needs a waveguide port"), "{check}");
        // A port beside the sources is refused by the check.
        s.execute("model.set.create", &json!({"name": "in", "geometry": [{"body": "Box", "face": "z0"}]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "p1", "type": "waveguide_port", "target": {"set": "in"}, "port": 1})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Radiate", "boundary_conditions": ["p1"]})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("not both"), "{check}");
        s.execute("model.step.activate", &json!({"step": "Radiate", "boundary_conditions": ["p1"], "active": false})).unwrap();
        // A cavity step ignores sources and open boundaries, and says so; a static step cannot
        // take a source.
        s.execute("model.step.activate", &json!({"step": "Modes", "loads": ["wave"], "boundary_conditions": ["layer"]})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("loads have no effect on resonant modes") && check.contains("a cavity step ignores it"), "{check}");
        s.execute("model.step.create", &json!({"name": "Load", "procedure": {"type": "static"}, "loads": ["feed"]})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("an electromagnetic source, which drives driven steps only"), "{check}");
        for bad in [
            json!({"name": "q", "type": "absorbing", "target": {"reference_point": "RP"}}),
            json!({"name": "q", "type": "matched_layer", "target": {"set": "all"}, "reflection": 0}),
            json!({"name": "q", "type": "matched_layer", "target": {"set": "all"}, "reflection": 1}),
            json!({"name": "q", "type": "matched_layer", "target": {"set": "all"}, "reflection": "small"}),
        ] {
            assert!(s.execute("model.boundary_condition.create", &bad).is_err(), "{bad}");
        }
        for bad in [
            json!({"name": "q", "type": "dipole", "point": [0, 0, 0], "moment": [0, 0, 0]}),
            json!({"name": "q", "type": "dipole", "point": [0, 0, "far"], "moment": [0, 0, 1]}),
            json!({"name": "q", "type": "plane_wave", "direction": [0, 0, 0], "field": [1, 0, 0]}),
            json!({"name": "q", "type": "plane_wave", "direction": [1, 0, 0], "field": [1, 0, 0]}),
            json!({"name": "q", "type": "plane_wave", "direction": [1, 0, 0]}),
        ] {
            assert!(s.execute("model.load.create", &bad).is_err(), "{bad}");
        }
    }

    /// A dipole radiating through the commands: a block of tetrahedra in the session's
    /// millimetres, an absorbing boundary on its faces, a dipole load, solve.driven with a far
    /// field: the power and broadside directivity of Balanis §4.2 within the coarse mesh's error
    /// (λ/5.3, order 2, an absorbing boundary 0.75 λ out: 9 % and 6 % high, bounded at 15 % and
    /// 10 %; the solver's tests hold finer meshes to theory), the directions echoed in degrees;
    /// hostile far fields are refused.
    #[test]
    fn a_dipole_radiates_through_the_commands() {
        let mut s = Session::default();
        let h = 750;
        let corners = json!([[-h, -h, -h], [h, -h, -h], [h, h, -h], [-h, h, -h], [-h, -h, h], [h, -h, h], [h, h, h], [-h, h, h]]);
        let faces = json!({"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"});
        let outside: Vec<Value> = ["x0", "x1", "y0", "y1", "z0", "z1"].iter().map(|f| json!({"body": "Box", "face": f})).collect();
        let f = fieldcraft_solver::cavity::SPEED_OF_LIGHT;
        for (cmd, params) in [
            ("mesh.block", json!({"body": "Box", "kind": "tet4", "corners": corners, "divisions": [8, 8, 8], "faces": faces})),
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Box"}]})),
            ("model.set.create", json!({"name": "outside", "geometry": outside})),
            ("model.material.create", json!({"name": "Air", "electromagnetic": {}})),
            ("model.section.create", json!({"name": "air", "set": "all", "material": "Air", "kind": {"type": "solid"}})),
            ("model.boundary_condition.create", json!({"name": "open", "type": "absorbing", "target": {"set": "outside"}})),
            ("model.load.create", json!({"name": "feed", "type": "dipole", "point": [11, 7, 13], "moment": [0, 0, 1e-3]})),
            (
                "model.step.create",
                json!({"name": "Radiate", "procedure": {"type": "driven", "start_hz": f, "stop_hz": f}, "boundary_conditions": ["open"], "loads": ["feed"]}),
            ),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
        let far = json!({"min": [-560, -560, -560], "max": [560, 560, 560], "angles": [[90, 0], [90, 90]]});
        let reply = s.execute("solve.driven", &json!({"far_field": far})).unwrap();
        let ff = &reply["points"][0]["far_field"];
        let k = 2.0 * std::f64::consts::PI;
        let balanis = fieldcraft_solver::radiation::FREE_SPACE_IMPEDANCE * (k * 1e-3f64).powi(2) / (12.0 * std::f64::consts::PI);
        // The reply's power is in the session's unit (mW in N·mm/s).
        let balanis = s.units().express(fieldcraft_model::units::Quantity::Power, balanis).unwrap();
        let power = ff["power"].as_f64().unwrap_or_else(|| panic!("{reply}"));
        assert!((power / balanis - 1.0).abs() < 0.15, "{power} {balanis}");
        assert_eq!(ff["pattern"].as_array().map(Vec::len), Some(2), "both directions asked for: {ff}");
        for (p, phi) in ff["pattern"].as_array().unwrap().iter().zip([0.0, 90.0]) {
            assert_eq!((p["theta"].as_f64(), p["phi"].as_f64()), (Some(90.0), Some(phi)), "{p}");
            let d = p["directivity"].as_f64().unwrap();
            assert!((d / 1.5 - 1.0).abs() < 0.1, "{d}");
            assert!(p["cross_section"].is_null(), "{p}");
        }
        for bad in [
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "angles": [[90, "east"]]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "points": 0, "angles": [[90, 0]]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "panels": [0, 4, 4], "angles": [[90, 0]]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "panels": [-1, 4, 4], "angles": [[90, 0]]}),
            json!({"min": [560, -560, -560], "max": [-560, 560, 560], "angles": [[90, 0]]}),
            json!({"min": [-5600, -560, -560], "max": [560, 560, 560], "angles": [[90, 0]]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "angles": [[90, 0]], "colour": "red"}),
            // Sizes beyond any machine's: refused, never multiplied out.
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "points": u64::MAX, "angles": [[90, 0]]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "panels": [u64::MAX, u64::MAX, u64::MAX], "angles": [[90, 0]]}),
            json!({"min": [-560, -560, -560], "max": [560, 560, 560], "angles": vec![[90, 0]; 1_000_000]}),
            // A box beside the dipole.
            json!({"min": [100, 100, 100], "max": [200, 200, 200], "angles": [[90, 0]]}),
        ] {
            assert!(s.execute("solve.driven", &json!({"far_field": bad})).is_err(), "{bad}");
        }
        // A dipole so strong that the power overflows: refused, the stored result kept, and the
        // model still saves (the results file holds finite far fields only).
        let stored = s.latest_result("Radiate").map(|(r, _)| std::sync::Arc::clone(r)).unwrap();
        s.execute("model.load.edit", &json!({"name": "feed", "type": "dipole", "point": [11, 7, 13], "moment": [0, 0, 1e160]})).unwrap();
        let e = s.execute("solve.driven", &json!({"far_field": far})).unwrap_err().to_string();
        assert!(e.contains("not a finite number: the sources are too strong"), "{e}");
        assert!(s.latest_result("Radiate").is_some_and(|(r, _)| std::sync::Arc::ptr_eq(r, &stored)), "the earlier result stays");
        // One whose power is finite but too large for the reply's mW: refused the same way.
        s.execute("model.load.edit", &json!({"name": "feed", "type": "dipole", "point": [11, 7, 13], "moment": [0, 0, 5e151]})).unwrap();
        let e = s.execute("solve.driven", &json!({"far_field": far})).unwrap_err().to_string();
        assert!(!e.contains("not a finite number: the sources are too strong"), "the solver passes it, the reply refuses it: {e}");
        assert!(s.latest_result("Radiate").is_some_and(|(r, _)| std::sync::Arc::ptr_eq(r, &stored)), "the earlier result stays: {e}");
        let path = std::env::temp_dir().join(format!("fieldcraft-strong-dipole-{}.fieldcraft", std::process::id()));
        s.execute("file.save_as", &json!({"path": path.to_string_lossy()})).unwrap();
        let _ = std::fs::remove_file(&path);
    }

    /// A straight guide through the commands: a block of tetrahedra, copper on its sides, a
    /// waveguide port on each end and a driven step `Sweep` at 1.5 times the cutoff.
    pub(crate) fn copper_guide(s: &mut Session) {
        // In the session's millimetres: a 1 m × 0.5 m guide, 2 m long.
        let corners = json!([[0, 0, 0], [1000, 0, 0], [1000, 500, 0], [0, 500, 0], [0, 0, 2000], [1000, 0, 2000], [1000, 500, 2000], [0, 500, 2000]]);
        let faces = json!({"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"});
        let sides: Vec<Value> = ["x0", "x1", "y0", "y1"].iter().map(|f| json!({"body": "Box", "face": f})).collect();
        let f = 1.5 * fieldcraft_solver::cavity::SPEED_OF_LIGHT / 2.0;
        for (cmd, params) in [
            ("mesh.block", json!({"body": "Box", "kind": "tet4", "corners": corners, "divisions": [3, 1, 6], "faces": faces})),
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Box"}]})),
            ("model.set.create", json!({"name": "sides", "geometry": sides})),
            ("model.set.create", json!({"name": "in", "geometry": [{"body": "Box", "face": "z0"}]})),
            ("model.set.create", json!({"name": "out", "geometry": [{"body": "Box", "face": "z1"}]})),
            ("model.material.create", json!({"name": "Air", "electromagnetic": {}})),
            ("model.section.create", json!({"name": "air", "set": "all", "material": "Air", "kind": {"type": "solid"}})),
            ("model.boundary_condition.create", json!({"name": "copper", "type": "conductor", "target": {"set": "sides"}, "conductivity": 5.8e7})),
            ("model.boundary_condition.create", json!({"name": "p1", "type": "waveguide_port", "target": {"set": "in"}, "port": 1})),
            ("model.boundary_condition.create", json!({"name": "p2", "type": "waveguide_port", "target": {"set": "out"}, "port": 2})),
            (
                "model.step.create",
                json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": f, "stop_hz": f, "order": 2}, "boundary_conditions": ["copper", "p1", "p2"]}),
            ),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
    }

    /// The guide through solve.driven: nearly all of the mode passes.
    #[test]
    fn a_driven_step_gives_the_ports_s_matrix() {
        let mut s = Session::default();
        copper_guide(&mut s);
        let reply = s.execute("solve.driven", &json!({})).unwrap();
        assert_eq!(reply["ports"].as_array().map(Vec::len), Some(2), "{reply}");
        let s21 = &reply["points"][0]["s"][1][0];
        let magnitude = s21[0].as_f64().unwrap().hypot(s21[1].as_f64().unwrap());
        // Copper over 2 m of a 1 m guide loses a few parts in 10⁵; the mesh reflects less than 10⁻³.
        assert!(magnitude < 1.0 && magnitude > 0.999, "|S21| {magnitude}: {reply}");
        // solve.run solves it too.
        let all = s.execute("solve.run", &json!({})).unwrap();
        assert_eq!(all["steps"][0]["procedure"], "driven", "{all}");
        let absorbed = reply["points"][0]["absorbed"][0].as_f64().unwrap();
        assert!(absorbed > 0.0 && absorbed < 1e-3, "{absorbed}");
        // In the session's millimetres every length is in mm, β in 1/mm: TE₁₀'s β = k₀√(1 − (f_c/f)²)
        // with f = 1.5 f_c, where k₀ = 2πf/c in 1/m.
        assert_eq!((reply["units"]["length"].as_str(), reply["units"]["inverse_length"].as_str()), (Some("mm"), Some("1/mm")), "{reply}");
        assert_eq!(reply["ports"][0]["width"].as_f64(), Some(1000.0), "{reply}");
        let f = 1.5 * fieldcraft_solver::cavity::SPEED_OF_LIGHT / 2.0;
        let exact = 2.0 * std::f64::consts::PI * f / fieldcraft_solver::cavity::SPEED_OF_LIGHT * (1.0 - 1.0 / 2.25_f64).sqrt() / 1000.0;
        let beta = reply["points"][0]["beta"][0][0].as_f64().unwrap();
        assert!((beta / exact - 1.0).abs() < 1e-2, "β {beta} 1/mm against {exact}");
    }

    #[test]
    fn driven_hostile_params_never_panic() {
        let mut s = Session::default();
        copper_guide(&mut s);
        // The stored results each refusal must leave as they are: the cavity's and the sweep's own.
        s.execute("model.step.create", &json!({"name": "Modes", "procedure": {"type": "cavity", "modes": 1}, "boundary_conditions": ["copper"]}))
            .unwrap();
        s.execute("solve.cavity", &json!({"step": "Modes"})).unwrap();
        s.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        let refused = [
            json!({"step": "Nope"}),
            json!({"step": 7}),
            json!({"max_dofs": 0}),
            json!({"max_dofs": 3}),
            json!({"max_dofs": 1e300}),
            json!({"max_factor_entries": -1}),
            json!({"max_factor_entries": 10}),
            json!({"threads": -3}),
            json!({"threads": 0}),
            json!({"threads": 257}),
            json!({"threads": 1e300}),
            json!({"threads": "all"}),
            json!({"threads": 2.5}),
        ];
        for p in &refused {
            let mut t = s.clone();
            let before = t.model.clone();
            let results = t.results.clone();
            assert_eq!(t.solved_steps().collect::<Vec<_>>(), ["Modes", "Sweep"]);
            match t.execute("solve.driven", p) {
                Err(_) => {
                    assert_eq!(t.model, before, "{p}");
                    assert_eq!(t.results, results, "{p}");
                    assert_eq!(t.solved_steps().collect::<Vec<_>>(), ["Modes", "Sweep"], "{p}");
                }
                Ok(reply) => panic!("solve.driven {p} was accepted: {reply}"),
            }
        }
        // No parameters at all, `null` or `{}`, are the defaults, as for the other solves.
        for p in [json!(null), json!({})] {
            let mut t = s.clone();
            if let Err(e) = t.execute("solve.driven", &p) {
                panic!("solve.driven {p} with the defaults: {e}");
            }
        }
    }

    #[test]
    fn cavity_hostile_params_never_panic() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet4", [2, 1, 2]);
        // A node no tetrahedron uses.
        s.execute("mesh.node.add", &json!({"label": 9999, "xyz": [5, 5, 5]})).unwrap();
        s.execute("solve.cavity", &json!({})).unwrap();
        let refused = [
            ("solve.cavity", json!({"max_dofs": 0})),
            ("solve.cavity", json!({"max_dofs": 3})),
            ("solve.cavity", json!({"max_factor_entries": 10})),
            ("solve.cavity", json!({"step": "Nope"})),
            ("solve.cavity", json!({"step": 7})),
            ("solve.cavity", json!({"threads": -3})),
            ("solve.cavity", json!({"threads": 0})),
            ("solve.cavity", json!({"threads": 1e300})),
            ("solve.probe", json!({"step": "Modes", "nodes": [9999]})),
            ("solve.cavity", json!({"threads": "all"})),
            ("solve.probe", json!({"step": "Modes", "nodes": [1], "mode": 0})),
            ("solve.probe", json!({"step": "Modes", "nodes": [1], "mode": 99})),
            ("solve.probe", json!({"step": "Modes", "nodes": [1], "mode": 1e300})),
            ("solve.probe", json!({"step": "Modes", "elements": [1]})),
            ("solve.probe", json!({"step": "Modes", "nodes": [0, 99999999, 4294967296u64]})),
        ];
        let tolerated = [
            ("solve.cavity", json!({"max_iterations": 1})),
            // A frame is ignored, as for a frequency step's modes.
            ("solve.probe", json!({"step": "Modes", "nodes": [1], "frame": 0})),
        ];
        for ((id, p), must) in refused.iter().map(|c| (c, true)).chain(tolerated.iter().map(|c| (c, false))) {
            let mut t = s.clone();
            let before = t.model.clone();
            let results = t.solved_steps().count();
            match t.execute(id, p) {
                Err(_) => {
                    assert_eq!(t.model, before, "{id} {p}");
                    assert_eq!(t.solved_steps().count(), results, "{id} {p}");
                }
                Ok(reply) => assert!(!must, "{id} {p} was accepted: {reply}"),
            }
        }
    }

    /// Tet10 elements are taken with straight edges; their mid-side nodes carry the field too
    /// (the element's field halfway along the edge), so the result has a value at every node.
    #[test]
    fn a_cavity_of_tet10_elements_has_its_field_at_every_node() {
        let mut s = Session::default();
        cavity_box(&mut s, "tet10", [2, 1, 2]);
        s.execute("solve.cavity", &json!({})).unwrap();
        let Some(crate::results::Kind::Cavity(c)) = s.latest_result("Modes").map(|(r, _)| r.kind()) else { panic!("a cavity result") };
        let labels: Vec<u32> = s.model.nodes().keys().copied().collect();
        assert_eq!(c.nodes, labels);
        let field = &c.modes[0].field;
        assert_eq!(field.len(), labels.len());
        assert!(field.iter().flatten().all(|v| v.is_finite()));
        // The mid-side nodes inside the box have a field: more than the corners alone carry.
        let nonzero = field.iter().filter(|f| f.iter().any(|v| *v != 0.0)).count();
        assert!(nonzero > labels.len() / 2, "{nonzero} of {}", labels.len());
    }

    /// Finite-rotation kinematic couplings work end-to-end through commands (`model.coupling.create`,
    /// `solve.nonlinear`, `solve.history`, `solve.probe`), persist through model serialization, and
    /// refuse distributing couplings under `nonlinear_geometry: true`.
    #[test]
    fn a_finite_rotation_kinematic_coupling_step_runs_cleanly_through_commands() {
        let mut s = Session::default();
        explicit_cantilever(&mut s, 10.0, [10, 1]);
        // E = 1000, nu = 0, b = h = 1 -> I = 1/12, L = 10 -> 90 deg tip moment M_y = E I (pi/2) / L.
        let moment = 1000.0 * (1.0 / 12.0) * std::f64::consts::FRAC_PI_2 / 10.0;
        let setup = json!([
            {"command": "model.reference_point.create", "params": {"name": "Tip", "xyz": [10.0, 0.5, 0.5]}},
            {"command": "model.coupling.create", "params": {"name": "end", "reference_point": "Tip", "set": "x10", "kind": "kinematic"}},
            {"command": "model.load.create", "params": {"name": "bend", "type": "moment", "target": {"reference_point": "Tip"}, "vector": [0.0, moment, 0.0]}},
            {"command": "model.step.create", "params": {
                "name": "Roll",
                "procedure": {"type": "nonlinear_static", "nonlinear_geometry": true, "initial_increment": 0.25},
                "boundary_conditions": ["clamp"],
                "loads": ["bend"]
            }},
        ]);
        s.run_script(&setup).unwrap();
        let reply = s.execute("solve.nonlinear", &json!({"step": "Roll"})).unwrap();
        let warnings = reply["warnings"].as_array().unwrap();
        assert!(
            !warnings.iter().any(|w| w.as_str().is_some_and(|t| t.contains("small-rotation") || t.contains("small rotation"))),
            "unexpected small-rotation warning: {warnings:?}"
        );
        let rp = &reply["reference_points"][0];
        let ry = rp["displacement"][4].as_f64().unwrap();
        assert!((ry - std::f64::consts::FRAC_PI_2).abs() < 0.02, "expected ~pi/2 rotation, got {ry}");

        let hist = s.execute("solve.history", &json!({"step": "Roll"})).unwrap();
        let rp_series = hist["reference_points"][0]["displacement"].as_array().unwrap();
        assert!(rp_series.len() >= 4, "{hist}");

        let probe = s.execute("solve.probe", &json!({"step": "Roll", "set": "x10"})).unwrap();
        assert!(!probe["nodes"].as_array().unwrap().is_empty(), "{probe}");

        // Saved / reloaded model reproduces the exact same finite-rotation result.
        let saved = serde_json::to_string(&s.model).unwrap();
        let mut reloaded = Session { default_units: s.default_units.clone(), model: serde_json::from_str(&saved).unwrap(), ..Session::default() };
        let reply2 = reloaded.execute("solve.nonlinear", &json!({"step": "Roll"})).unwrap();
        assert_eq!(reply["reference_points"], reply2["reference_points"]);

        // Switching to a distributing coupling under nonlinear_geometry is refused explicitly.
        s.execute("model.coupling.edit", &json!({"name": "end", "reference_point": "Tip", "set": "x10", "kind": "distributing"})).unwrap();
        let err = s.execute("solve.nonlinear", &json!({"step": "Roll"})).unwrap_err().to_string();
        assert!(err.contains("distributing"), "expected distributing refusal, got: {err}");
    }

    /// A 2D plate of quad4, air, uniform \(J_z\), \(A_z=0\) on the outer edges, a magnetostatic
    /// step, solve.magnetostatic (and solve.run), the field's contours and a probe.
    pub(crate) fn magnetostatic_plate(s: &mut Session) {
        let corners = json!([[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]]);
        let edges = json!([
            {"corners": [1, 2], "name": "south"},
            {"corners": [2, 3], "name": "east"},
            {"corners": [3, 4], "name": "north"},
            {"corners": [4, 1], "name": "west"},
        ]);
        let outer: Vec<Value> = ["south", "east", "north", "west"].iter().map(|e| json!({"body": "Plate", "edge": e})).collect();
        for (cmd, params) in [
            ("mesh.block", json!({"body": "Plate", "kind": "quad4", "corners": corners, "divisions": [8, 8], "edges": edges})),
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Plate", "face": "area"}]})),
            ("model.set.create", json!({"name": "outer", "geometry": outer})),
            ("model.material.create", json!({"name": "Air", "electromagnetic": {}})),
            ("model.section.create", json!({"name": "air", "set": "all", "material": "Air", "kind": {"type": "plane_strain"}})),
            ("model.boundary_condition.create", json!({"name": "far", "type": "magnetic_potential", "target": {"set": "outer"}, "value": 0.0})),
            ("model.load.create", json!({"name": "coil", "type": "current_density", "set": "all", "density": 1.0})),
            (
                "model.step.create",
                json!({"name": "Motor", "procedure": {"type": "magnetostatic"}, "boundary_conditions": ["far"], "loads": ["coil"]}),
            ),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
    }

    #[test]
    fn a_magnetostatic_plate_is_built_and_solved_through_the_commands() {
        let mut s = Session::default();
        magnetostatic_plate(&mut s);
        let reply = s.execute("solve.magnetostatic", &json!({})).unwrap();
        assert_eq!(reply["step"], "Motor", "{reply}");
        assert!(reply["max_b"]["value"].as_f64().is_some_and(|b| b > 0.0 && b.is_finite()), "{reply}");
        assert_eq!(reply["warnings"], json!([]), "{reply}");
        let Some(crate::results::Kind::Magnetostatic(m)) = s.latest_result("Motor").map(|(r, _)| r.kind()) else { panic!("a magnetostatic result") };
        let direct = fieldcraft_solver::solve_magnetostatic(&s.model, Some("Motor"), &fieldcraft_solver::Limits::default()).unwrap();
        assert_eq!(direct.potential, m.potential);
        let contour = s.execute("results.contour", &json!({"field": "magnetic_field"})).unwrap();
        assert!(contour.to_string().contains("magnetic_field"), "{contour}");
        let probe = s.execute("solve.probe", &json!({"step": "Motor", "nodes": [1]})).unwrap();
        assert!(probe.to_string().contains("potential") && probe.to_string().contains("magnetic_field"), "{probe}");
        assert!(s.execute("results.contour", &json!({"field": "von_mises"})).is_err());
        let all = s.execute("solve.run", &json!({})).unwrap();
        assert_eq!(all["steps"][0]["procedure"], "magnetostatic", "{all}");
    }

    #[test]
    fn invalid_saved_output_is_rejected_by_direct_and_command_solves() {
        let mut s = Session::default();
        magnetostatic_plate(&mut s);
        let mut step = s.model.step("Motor").unwrap().clone();
        step.output.insert(fieldcraft_model::OutputVariable::ElectricField);
        s.model.replace_step(step).unwrap();
        let error = fieldcraft_solver::solve_magnetostatic(&s.model, Some("Motor"), &Default::default()).unwrap_err();
        assert!(error.to_string().contains("magnetostatic does not support output `electric_field`"));
        for command in ["solve.magnetostatic", "solve.run"] {
            let error = s.execute(command, &json!({})).unwrap_err().to_string();
            assert!(error.contains("electric_field") && error.contains("magnetic_potential"), "{command} {error}");
        }
    }

    #[test]
    fn pilot_outputs_survive_reopening() {
        use crate::results::{Field, Kind};
        let mut magnetic = Session::default();
        magnetostatic_plate(&mut magnetic);
        magnetic.execute("model.set.create", &json!({"name":"wire","elements":[20]})).unwrap();
        magnetic.execute("model.load.edit", &json!({"name":"coil","type":"current_density","set":"wire","density":1})).unwrap();
        let mut thermal = Session::default();
        cantilever(&mut thermal);
        thermal.run_script(&json!([
            {"command":"model.material.edit","params":{"name":"Mat","elastic":{"type":"isotropic","young":1000,"poisson":0},"density":1,"thermal":{"conductivity":2,"specific_heat":3}}},
            {"command":"model.boundary_condition.create","params":{"name":"cold","type":"temperature","target":{"set":"root"},"value":0}},
            {"command":"model.boundary_condition.create","params":{"name":"hot","type":"temperature","target":{"set":"tip"},"value":100}},
            {"command":"model.load.create","params":{"name":"source","type":"heat_source","set":"all","power":2}},
            {"command":"model.step.create","params":{"name":"Heat","procedure":{"type":"heat_transfer"},"boundary_conditions":["cold","hot"],"loads":["source"]}},
            {"command":"model.step.create","params":{"name":"Warm","procedure":{"type":"heat_transfer","transient":{"end_time":10,"increment":1}},"boundary_conditions":["cold","hot"],"loads":["source"]}}
        ])).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-step-output-{}.fieldcraft", std::process::id()));
        for (model, command, step, first, second, node) in [
            (&magnetic, "solve.magnetostatic", "Motor", "magnetic_potential", "magnetic_field", 1),
            (&thermal, "solve.heat", "Heat", "temperature", "heat_flux", 6),
            (&thermal, "solve.heat", "Warm", "temperature", "heat_flux", 6),
        ] {
            let mut reference = model.clone();
            let full = reference.execute(command, &json!({"step":step})).unwrap();
            let params = json!({"step":step,"nodes":[node]});
            let original = reference.execute("solve.probe", &params).unwrap();
            let point_params = json!({"step":step,"elements":[2,1]});
            let original_points = reference.execute("solve.probe", &point_params).unwrap();
            let full_result = reference.result(step).unwrap();
            let full_source = full_result.published().unwrap();
            for (a, b) in [(true, true), (true, false), (false, true), (false, false)] {
                let mut s = model.clone();
                let output: Vec<_> = [(a, first), (b, second)].into_iter().filter_map(|(on, id)| on.then_some(id)).collect();
                s.execute("model.step.edit", &json!({"name":step,"output":output})).unwrap();
                let summary = s.execute(command, &json!({"step":step})).unwrap();
                let expected = if step == "Motor" {
                    assert_eq!(summary["bodies"], full["bodies"]);
                    assert_eq!(summary.get("max_b").is_some(), b);
                    if b {
                        Some(Field::Published(fieldcraft_solver::magnetostatic::MAGNITUDE))
                    } else {
                        a.then_some(Field::Published(fieldcraft_solver::magnetostatic::POTENTIAL))
                    }
                } else {
                    assert_eq!(summary["heat_flows"], full["heat_flows"]);
                    assert_eq!(summary.get("max_temperature").is_some(), a);
                    assert_eq!(summary["frames"], if a { full["frames"].clone() } else { json!(usize::from(b)) });
                    assert_eq!(summary["end_time"], full["end_time"]);
                    if a { Some(Field::Temperature) } else { b.then_some(Field::HeatFlux) }
                };
                assert_eq!(s.results_view.as_ref().unwrap().contour, expected);
                let mut all = s.clone();
                let batch = all.execute("solve.run", &json!({})).unwrap();
                let solved = batch["steps"].as_array().unwrap().iter().find(|x| x["step"] == step).unwrap();
                assert_eq!(solved["summary"], summary);
                assert_eq!(all.execute("solve.probe", &params).unwrap(), s.execute("solve.probe", &params).unwrap());
                s.execute("file.save_as", &json!({"path":path,"results":true})).unwrap();
                let mut reopened = Session::default();
                reopened.execute("file.open", &json!({"path":path})).unwrap();
                for session in [&mut s, &mut reopened] {
                    let result = session.result(step).unwrap();
                    let fields: Vec<_> = Field::available(result).collect();
                    let source = result.published().unwrap();
                    let declaration = session.model.step(step).unwrap().procedure.output_spec();
                    use fieldcraft_solver::output::{Location, Projection};
                    let selected = session.model.step(step).unwrap().output.iter().map(|id| id.name()).collect::<Vec<_>>();
                    assert_eq!(selected.len(), output.len());
                    assert!(output.iter().all(|id| selected.contains(id)));
                    for field in source.fields() {
                        let requested = declaration.option(field.id).is_none_or(|option| output.contains(&option.id));
                        let read = source.read_at(field.id, State::Final, None);
                        assert_eq!(read.is_ok(), requested, "{} {}", step, field.id);
                        assert_eq!(source.availability_at(field.id, State::Final) == fieldcraft_solver::Availability::Stored, requested);
                        if let Ok(samples) = read {
                            let baseline = full_source.read_at(field.id, State::Final, None).unwrap();
                            let projection = if matches!(samples.values, fieldcraft_solver::output::Values::Vector(_)) {
                                Projection::Magnitude
                            } else {
                                Projection::Scalar
                            };
                            assert_eq!(samples.project(projection).unwrap(), baseline.project(projection).unwrap());
                        }
                    }
                    for option in declaration.options {
                        let field = source.fields().iter().find(|f| f.id == option.id).unwrap();
                        let requested = output.contains(&option.id);
                        assert_eq!(source.read(field.id, None, None).is_ok(), requested);
                        for view in field.views {
                            assert_eq!(fields.contains(&Field::Published(*view)), requested);
                            assert_eq!(Field::parse(view.id), Some(Field::Published(*view)));
                        }
                    }
                    assert_eq!(fields.len(), usize::from(a) + usize::from(b) * if step == "Motor" { 4 } else { 1 });
                    match result.kind() {
                        Kind::Heat(h) => {
                            assert_eq!(!h.frames.is_empty(), a);
                            assert_eq!(!h.elements.is_empty(), b);
                            assert_eq!(!h.flux.is_empty(), b);
                            assert_eq!(h.end_time, full["end_time"].as_f64().unwrap());
                            assert_eq!(result.kind().coordinate(State::Final), Some(h.end_time));
                            let loads = source.read_at("heat_flows", State::Final, None).unwrap();
                            assert_eq!(loads.index(Location::Load("source")).unwrap(), 0);
                            assert!(loads.index(Location::Body("source")).is_err());
                            for key in ["heat_supplied", "heat_removed"] {
                                assert_eq!(source.read_at(key, State::Final, None).unwrap().index(Location::Global).unwrap(), 0);
                            }
                            let last = h.times.len().checked_sub(1);
                            assert!(source.read_at("reaction", State::Frame(h.times.len()), None).is_err());
                            if let Some(k) = last {
                                assert!(source.read_at("reaction", State::Frame(k), None).is_ok());
                                assert_eq!(source.read_at("element_heat_flux", State::Frame(k), None).is_ok(), b);
                            }
                            if step == "Warm" && a {
                                for id in ["reaction", "heat_flows", "heat_supplied", "heat_removed", "element_heat_flux"] {
                                    assert!(source.read_at(id, State::Frame(0), None).is_err());
                                }
                                assert_eq!(source.read_at("heat_flux", State::Frame(0), Some(&session.model)).is_ok(), b);
                            }
                        }
                        Kind::Magnetostatic(m) => {
                            assert_eq!(!m.potential.is_empty(), a);
                            assert_eq!(!m.b.is_empty(), b);
                            assert_eq!(!m.elements.is_empty(), b);
                            for id in ["body_force", "body_torque"] {
                                let samples = source.read_at(id, State::Final, None).unwrap();
                                assert_eq!(samples.index(Location::Body("wire")).unwrap(), 0);
                                assert!(samples.index(Location::Body("all")).is_err());
                                assert!(source.read_at(id, State::Frame(0), None).is_err());
                            }
                        }
                        _ => panic!("wrong result"),
                    }
                    if b {
                        let id = if step == "Motor" { "element_magnetic_field" } else { "element_heat_flux" };
                        let points = source.read_at(id, State::Final, None).unwrap();
                        assert_eq!(points.index(Location::IntegrationPoint { element: 1, point: 0 }).unwrap(), 0);
                        assert!(points.index(Location::IntegrationPoint { element: 1, point: usize::MAX }).is_err());
                        assert!(points.index(Location::Node(1)).is_err());
                    }
                    let probe = session.execute("solve.probe", &params).unwrap();
                    let row = &probe["nodes"][0];
                    for (present, key) in [(a, if step == "Motor" { "potential" } else { first }), (b, second)] {
                        assert_eq!(row.get(key).is_some(), present);
                        if present {
                            assert_eq!(row[key], original["nodes"][0][key]);
                        }
                    }
                    let points = session.execute("solve.probe", &point_params);
                    if b {
                        assert_eq!(points.unwrap(), original_points);
                        assert!(session.execute("solve.probe", &json!({"step":step,"elements":[9999]})).is_err());
                    } else {
                        assert!(points.is_err());
                    }
                    if step == "Motor" {
                        assert_eq!(probe["bodies"], original["bodies"]);
                    } else {
                        assert_eq!(probe["time"], full["end_time"]);
                        assert_eq!(row["reaction"], original["nodes"][0]["reaction"]);
                        let imported = session.execute("model.initial_field.map", &json!({"step":step,"quantity":"temperature","name":"Start"}));
                        if a {
                            assert_eq!(imported.unwrap()["unmapped"], 0);
                        } else {
                            assert!(imported.unwrap_err().to_string().contains("temperature"));
                        }
                    }
                }
            }
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn magnetostatic_hostile_params_never_panic() {
        let mut s = Session::default();
        magnetostatic_plate(&mut s);
        s.execute("mesh.node.add", &json!({"label": 9999, "xyz": [5, 5, 5]})).unwrap();
        s.execute("solve.magnetostatic", &json!({})).unwrap();
        let refused = [
            ("solve.magnetostatic", json!({"max_dofs": 0})),
            ("solve.magnetostatic", json!({"max_dofs": 3})),
            ("solve.magnetostatic", json!({"max_factor_entries": 10})),
            ("solve.magnetostatic", json!({"step": "Nope"})),
            ("solve.magnetostatic", json!({"step": 7})),
            ("solve.magnetostatic", json!({"threads": -3})),
            ("solve.magnetostatic", json!({"threads": 0})),
            ("solve.probe", json!({"step": "Motor", "nodes": [9999]})),
        ];
        for (id, p) in refused {
            let mut t = s.clone();
            let before = t.model.clone();
            let results = t.solved_steps().count();
            match t.execute(id, &p) {
                Err(_) => {
                    assert_eq!(t.model, before, "{id} {p}");
                    assert_eq!(t.solved_steps().count(), results, "{id} {p}");
                }
                Ok(reply) => panic!("{id} {p} was accepted: {reply}"),
            }
        }
    }
}
