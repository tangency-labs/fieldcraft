# Harmonic response

`solve.harmonic` computes the steady-state response of a structure to loads that vary as
cos(ωt + φ) and/or uniform rigid-base harmonic excitation, at every frequency of a sweep. It
supports two methods: **direct** frequency response (factoring each frequency's complex-symmetric
matrix by sparse LDLᵀ on one symbolic factorization, with Rayleigh α/β, structural η, and
dashpots) and **modal superposition** (extracting the lowest mass-normalized modes once and
superposing them with Rayleigh, structural, uniform or per-mode critical damping ζ_r, and
optional uniform rigid-base excitation).

| | |
|---|---|
| **Commands** | `solve.harmonic` (and `solve.run`); `results.xy` (x `frequency`), `results.frame`, `results.contour`, `solve.probe` (`frame`) |
| **Step procedure** | `{"type": "harmonic", "start_hz", "stop_hz", "points", "spacing", "damping", "phases", "method"?, "base_excitation"?}` |
| **Solver** | `crates/solver` (CPU, complex f64) |
| **Method** | direct frequency response (Bathe 2014, §9.3.3), complex-symmetric LDLᵀ; or modal superposition with Rayleigh, structural, and per-mode damping and uniform base excitation (Craig & Kurdila 2006, §3.4, §11.2; Chopra 2017) |
| **Verified by** | `crates/solver/tests/harmonic.rs`, `harmonic_results_plot_against_frequency_and_reopen`, `modal_harmonic_base_excitation_solves_through_commands_and_units`, `cargo xtask oracle --case harmonic-damped-oscillator`, `cargo xtask oracle --case harmonic-base-excitation-cantilever` |

## Synopsis

```json
[
  {"command": "model.step.create", "params": {"name": "Shake",
    "procedure": {"type": "harmonic", "start_hz": 10, "stop_hz": 1000, "points": 100, "spacing": "log",
      "damping": {"structural": 0.02}, "phases": [{"load": "side", "phase": 1.5708}]},
    "boundary_conditions": ["clamp"], "loads": ["push", "side"]}},
  {"command": "solve.harmonic", "params": {"step": "Shake"}},
  {"command": "results.xy", "params": {"step": "Shake", "y": {"field": "amplitude", "node": 11}}},
  {"command": "solve.probe", "params": {"step": "Shake", "frame": 40, "nodes": [11]}}
]
```

## Parameters

### The step

| Field | Value | Default | Meaning |
|---|---|---|---|
| `start_hz`, `stop_hz` | above 0, finite, `start_hz` ≤ `stop_hz` | — | the sweep's first and last frequencies, cycles per time unit |
| `points` | 1 to 10 000 | 1 | the number of frequencies, both ends included; with 1, `start_hz` = `stop_hz` |
| `spacing` | `linear`, `log` | `linear` | even steps in frequency, or in its logarithm |
| `damping.alpha` | ≥ 0 | 0 | mass-proportional Rayleigh damping α (per time unit) |
| `damping.beta` | ≥ 0 | 0 | stiffness-proportional Rayleigh damping β (time units) |
| `damping.structural` | ≥ 0 | 0 | structural (hysteretic) loss factor η |
| `phases` | `[{"load", "phase"}]` | none | a load's phase φ in radians; each listed load must be one of the step's, listed once; the others have phase 0 |
| `method` | `{"type": "direct"}` or `{"type": "modal", "modes", "min_hz"?, "max_hz"?, "damping_ratio"?, "modal_damping"?}` | `direct` | direct complex LDLᵀ at each frequency, or modal superposition over extracted mass-normalized modes with uniform `damping_ratio` or per-mode critical damping `modal_damping` |
| `base_excitation` | `{"kind"?: "acceleration\|velocity\|displacement", "vector": [x, y, z], "phase"?, "output"?: "relative\|total"}` | none | uniform rigid-base harmonic shaking acting through modal participation factors `Γ_r = φ_rᵀ M r` (modal method only) |
| `boundary_conditions` | names | none | held at zero; a nonzero prescribed displacement BC is refused |
| `loads` | names | none | external excitation, each as F cos(ωt + φ) |

A load's phase is renamed with the load and dropped when the load leaves the step. Temperature
loads are refused by the solve, and so is contact.

### `solve.harmonic`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the only harmonic step | |
| `mass` | `consistent`, `lumped` | `consistent` | the mass matrix |
| `max_dofs` | 1 to 6 000 000 | 6 000 000 | may only be lowered |
| `max_factor_entries` | 1 to 2 000 000 000, or more with memory | 400 000 000 | factor entries; a complex entry counts twice ([Linear solvers](linear-solvers.md#memory-limits)) |
| `max_result_values` | 1 to 50 000 000 | 50 000 000 | the real and imaginary parts kept at every node and frequency; may only be lowered |
| `threads` | 1 to 256 | the session's | changes the time, never the result |

Every element with mass needs a density in its material.

## Theory

Under loads F_k cos(ωt + φ_k) the damped structure M ü + C u̇ + K u = Re(F e^{iωt}) settles into
u(t) = Re(U e^{iωt}), the complex amplitude U the solution of

```text
(K (1 + iη) + iω (αM + βK + C) − ω² M) U = Σ_k F_k e^{iφ_k}
```

K is the stiffness of the [element library](elements.md), M its mass (consistent or lumped, as in
[natural frequencies](frequency.md#theory)), C the dashpots' damping, αM + βK Rayleigh damping
and η the structural loss factor, a damping force in step with the velocity and proportional to
the elastic force (Craig & Kurdila 2006, §3.4). For mode r, Rayleigh damping gives the damping ratio
ζ_r = α/(2ω_r) + βω_r/2 (§11.2), and structural damping ζ_r = η/2 at resonance; at its undamped
natural frequency an isolated mode's response is Q = 1/(2ζ_r) times its static response (a close
approximation to the true peak for light damping, e.g. within 1% for ζ_r ≤ 0.14; at larger damping
like ζ_r = 0.5 the exact SDOF peak is 1/(2ζ_r√(1 − ζ_r²)) ≈ 1.155 versus 1/(2ζ_r) = 1).

U = X + iY. X is the response in step with cos ωt (the response at phase 0), Y the one in step
with −sin ωt. Component j moves as |U_j| cos(ωt + θ_j), with amplitude |U_j| = √(X_j² + Y_j²)
and phase θ_j = atan2(Y_j, X_j); the displacement's amplitude is √(Σ_j |U_j|²).

The matrix is complex symmetric (equal to its transpose, not Hermitian) and indefinite above the
first natural frequency. In direct mode it is factored by the supernodal LDLᵀ in complex
arithmetic, with the same bounded Bunch–Kaufman pivoting as the real factor; the symbolic
analysis (ordering, supernodes) is done once, as every frequency's matrix has the same pattern.

In **modal superposition** (`method: {"type": "modal", ...}`), the lowest mass-normalized modes
`φ_r` (`φ_rᵀ M φ_r = 1`, natural circular frequencies `ω_r = 2π f_r`) decouple the proportionally
damped system into independent scalar complex equations (Craig & Kurdila 2006; Chopra
2017):

```text
q_r(ω) = (φ_rᵀ F + p_{base,r}(ω)) / (ω_r² − ω² + i (η ω_r² + ω (2 ζ_{m,r} ω_r + α + β ω_r²)))
U_rel(ω) = Σ_r q_r(ω) φ_r
```
where `ζ_{m,r}` is the uniform `damping_ratio` or per-mode `modal_damping[r]` critical damping ratio added on top of Rayleigh `α, β` and structural `η`.

With uniform rigid-base excitation `v e^{iφ}` acting through the modal participation factors
`Γ_r = φ_rᵀ M r` (where `r` is the rigid-body translation vector per active axis), the modal base
load is `p_{base,r} = −Γ_r · a_b` for base acceleration `a_b`, `Γ_r · u_b ω²` for base
displacement `u_b`, or `−iω Γ_r · v_b` for base velocity `v_b`. With `output: "relative"` the
clamped base stays at zero; with `output: "total"` the rigid base displacement `u_b` (`u_b`,
`v_b / (iω)`, or `−a_b / ω²`) is added on every active translational degree of freedom.

## Algorithm

1. **Select and check.** The step named, or the only harmonic step; contact, temperature loads,
   `base_excitation` with `method: {"type": "direct"}`, and nonzero prescribed displacement boundary
   conditions are refused (for uniform base shaking, use `base_excitation` with
   `method: {"type": "modal", "modes": 8}`).
2. **Mesh and reduction.** As for [linear static](linear-static.md#algorithm), every boundary
   condition held at zero. Every unknown held: "every degree of freedom is held; nothing
   responds".
3. **Loads.** Each load of the step is assembled alone and multiplied by e^{iφ} (its phase, 0
   when not listed); their sum is the right-hand side.
4. **Direct path (`method: {"type": "direct"}`, or omit `method`).** Reduce K, M and C on one pattern, run one symbolic
   factorization within half of `max_factor_entries` (complex entries are 16 bytes), and at each
   frequency form `(K − ω²M) + i(ηK + ω(αM + βK + C))`, factor by complex-symmetric LDLᵀ, solve,
   and run up to three steps of iterative refinement against the assembled matrix. A singular
   matrix stops the solve ("the harmonic response is unbounded at f Hz"). The normwise relative
   backward error `‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞)` must be at most 10⁻⁸ (warns above 10⁻¹²).
5. **Modal path (`method: {"type": "modal", "modes": ...}`).** Extract the requested natural modes once via shift-invert
   block Lanczos (`extract_modal_basis`), refusing dashpots and connector damping. Rigid-body
   modes from a shifted (`σ < 0`) solve are separated using the derived Lanczos residual and
   Cholesky rounding floor (`rigid_eigenvalue_floor`, vanishing identically when `σ = 0`). When
   `base_excitation` is active on a truncated or frequency-windowed basis, any excited direction
   capturing less than 90 % of the total translational mass emits a warning reporting the
   captured share per excited direction (Chopra 2017; ASCE 7; EN 1998-1
  ). At each frequency, modes are superposed in parallel; an undamped denominator
   within `MODAL_RESONANCE_TOLERANCE = 32 · f64::EPSILON` times `max(ω_r², ω²)` (plus shift-back
   rounding `f64::EPSILON · |σ|` for shifted solves) is refused as singular.
6. **Frames.** One per frequency: X and Y per node (translations; rotations at shell, beam and
   reference point nodes) and per reference point.

## Output

| Key | Meaning |
|---|---|
| `step`, `dofs`, `equations` | the step, its unknowns, the free ones |
| `factor_entries` | the complex LDLᵀ (direct) or real Cholesky (modal) factor's entries |
| `frequencies` | the sweep, in display frequency units |
| `peak` | the largest displacement amplitude: `node`, `frequency`, `amplitude` |
| `warnings` | mesh, material and initial-condition warnings, "undamped: …" when no damping is active, worst direct backward error above 10⁻¹², skipped rigid-body modes, and truncated modal base-excitation effective mass capture below 90 % |

The stored result keeps a frame per frequency. Its displacement fields show the real part X (the
deformed shape at phase 0); the contour fields `amplitude`, `amplitude_x`/`y`/`z`, `phase_x`/`y`/`z`
(radians) and `displacement_imag_x`/`y`/`z` show the rest. `results.frame` picks a frequency by
`frame` (from 0); `results.xy` plots a node's field against frequency, a frequency response;
`solve.probe` with `frame` gives X, Y, the amplitudes and phases at nodes and reference points.
The result is saved with the model (results encoding MCRSLT10 and later). `results.export.vtu` refuses
harmonic results for now.

## Verification

| Case | Reference | Error | Tolerance | Test |
|---|---|---|---|---|
| Spring–mass–dashpot on the ground, log sweep 0.5 to 8 Hz | theory (Craig & Kurdila §3.4): amplitude F/√((k − mω²)² + (cω)²), phase −atan2(cω, k − mω²) | round-off | 10⁻¹⁰ | `grounded_oscillator_amplitude_and_phase` |
| Oracle case `harmonic-damped-oscillator`: m = 1, k = 100, c = 2, F₀ = 1 at ω = 5, 10, 15 rad/s | theory (Craig & Kurdila §3.4): \|X\| = 0.0132164, 0.05, 0.00777910; lag 0.132552, π/2, 2.906048 rad | round-off | 10⁻⁹ | `cargo xtask oracle --case harmonic-damped-oscillator` |
| Spring–mass with η = 0.05 at its natural frequency | theory: F/(ηk), phase −π/2 | round-off | 10⁻¹² | `structural_damping_bounds_the_resonance` |
| Two forces 8 N and 6 N, a quarter cycle apart | theory: (8 + 6i)/(k − mω² + icω) | round-off | 10⁻¹² | `phases_add_the_loads_as_complex_numbers` |
| Clamped bar (40 rod2) at κL = 1 | theory: u(L) = F tan(κL)/(EAκ) | about 3·10⁻⁵ (the mesh's dispersion) | 10⁻³ | `clamped_bar_follows_the_closed_form` |
| The same bar at 1 mHz | the static solve and FL/EA | round-off | 10⁻⁹ | `a_slow_harmonic_load_is_static` |
| The bar's resonance, η = 0.02, 21 frequencies over f₁ ± 10 % | the frequency step's f₁ and c/(4L) | the peak at f₁; f₁ within 10⁻³ of c/(4L) | as stated | `the_bar_resonates_at_its_first_natural_frequency` |
| The bar with Rayleigh damping ζ₁ = 0.02 | theory: Q = 1/(2ζ₁) = 25 | about 2·10⁻⁴ | 10⁻³ | `rayleigh_damping_gives_the_first_modes_quality_factor` |
| Hex8 cantilever with every damping, a phased load and a dashpot | determinism | identical on 1 and 4 threads | exact | `threads_change_nothing` |
| Resonance of an undamped model, limits, refusals, cancellation | — | the error names the problem | — | `errors_name_the_problem` |
| Hex8 cantilever, η = 0.02, sweep over f₁ ± 20 % | the frequency step's f₁ | the peak at f₁, phase π/2 within 0.05 rad; saved and reopened bit for bit | as stated | `harmonic_results_plot_against_frequency_and_reopen` |
| SDOF oscillator under harmonic base acceleration, velocity, and displacement (relative & total) | theory (Chopra; Craig & Kurdila §3.4): exact complex amplitude and transmissibility | round-off | 10⁻¹² | `sdof_base_excitation_amplitude_and_phase_exact` |
| Oracle case `harmonic-base-excitation-cantilever`: 32 Euler–Bernoulli `beam2` cantilever, 12 modes (96.6 % Z mass), base displacement total transmissibility (η = 0.04) and per-mode damped base acceleration (ζ₁ = 0.02, ζ₂ = 0.05) | theory (Snowdon 1968; Craig & Kurdila; Chopra): `T(ω) = (cos kL + cosh kL)/(1 + cos kL cosh kL)` and continuum modal series | ≤ 1.7·10⁻⁶ amplitude, ≤ 7.6·10⁻⁶ rad phase | 10⁻⁵–5·10⁻⁵ (amplitude), 10⁻⁴–5·10⁻⁴ rad (phase) | `cargo xtask oracle --case harmonic-base-excitation-cantilever` |
| Cantilever beam (20 `beam2`) base excitation with distinct per-mode ζ_r | modal superposition sum and 4× resonant peak scaling | round-off (10⁻¹⁰) | as stated | `cantilever_base_excitation_with_per_mode_damping` |
| Modal harmonic with external loads vs direct harmonic, determinism, and refusals | direct harmonic solve and 1 vs 4 threads | ≤ 10⁻⁴ (40-mode bar); exact across threads | as stated | `modal_harmonic_matches_direct_is_deterministic_and_refuses_bad_inputs` |
| Truncated / `min_hz`-windowed modal base excitation warnings, wide-spectrum supported modes, and free-body rigid modes | effective mass capture (< 90 % vs ≥ 90 %) and derived `rigid_eigenvalue_floor` | exact classification | as stated | `truncated_modal_base_excitation_warns_of_effective_mass_and_classifies_rigid_modes` |
| End-to-end command & unit conversion (`mm-t-s-N-MPa`, `1 G` base acceleration) | theory: `g / (2 ζ ωₙ²)` | round-off | 10⁻¹⁰ | `modal_harmonic_base_excitation_solves_through_commands_and_units` |

## Limitations

- An undamped model's response is unbounded near each natural frequency, but only a frequency
  within round-off of one is refused: a sweep point close to one gives a very large, finite
  response, with the "undamped" warning. Add damping for a finite peak.

- Nonzero prescribed displacement boundary conditions (non-uniform / multi-support excitation) are
  not supported yet; use `base_excitation` with `method: {"type": "modal", "modes": 8}` for uniform rigid-base shaking.
- Modal superposition assumes proportional/modal damping (`damping_ratio`, `modal_damping`,
  Rayleigh `alpha`/`beta`, `structural`) and refuses physical dashpots and connector damping
  by name; direct harmonic steps include dashpots.
- No contact, no temperature loads, no preload (stress stiffening); materials are linear elastic.
- No frequency-dependent material damping; η applies to the whole stiffness.
- Static frames and snapshots show the real part X (at phase 0); live animation sweeps the full
  harmonic cycle `X cos ωt − Y sin ωt` (incorporating phase), whereas `results.frame` captures phase 0.
- Results are not written to VTU files yet; the Abaqus, LS-DYNA and Nastran writers refuse
  harmonic steps.

## Implementation

| File | Contents |
|---|---|
| `crates/model/src/steps.rs` | `Harmonic`, `HarmonicMethod`, `ModalHarmonic`, `BaseExcitation`, `BaseExcitationKind`, `BaseOutput`, `Damping`, `Spacing`, `LoadPhase`, `MAX_HARMONIC_POINTS`, the sweep's frequencies |
| `crates/solver/src/analysis.rs` | `extract_modal_basis`, `ModalBasis`, 6-DOF participation factors |
| `crates/solver/src/harmonic.rs` | `solve_harmonic`, `HarmonicOptions`, `HarmonicResult`, `HarmonicFrame`, `amplitude_and_phase`, `MODAL_RESONANCE_TOLERANCE`, `RIGID_MODE_ROUNDING_FACTOR`, `EFFECTIVE_MASS_WARNING_THRESHOLD` |
| `crates/solver/src/ldlt.rs` | the complex-symmetric LDLᵀ |
| `crates/solver/src/discrete.rs` | `add_damping` (dashpots) |
| `crates/engine/src/cmd/solve.rs` | `HARMONIC` spec, `run_harmonic` |
| `crates/engine/src/results/harmonic.rs` | `HarmonicField`, the contour fields |
| `crates/io/src/results.rs` | the harmonic result in MCRSLT10 |

## References

- R. R. Craig, A. J. Kurdila. *Fundamentals of Structural Dynamics*, 2nd ed. Wiley, 2006.
- A. K. Chopra. *Dynamics of Structures*, 5th ed. Pearson, 2017.
- J. C. Snowdon. *Vibration and Shock in Damped Mechanical Systems*. Wiley, 1968.
- K.-J. Bathe. *Finite Element Procedures*, 2nd ed. K.-J. Bathe, Watertown MA, 2014.
- B. N. Parlett. *The Symmetric Eigenvalue Problem*. SIAM, 1998.
- N. J. Higham. *Accuracy and Stability of Numerical Algorithms*, 2nd ed. SIAM, 2002.
- J. R. Bunch, L. Kaufman. *Some stable methods for calculating inertia and solving symmetric linear systems.* Math. Comp. 31(137):163–179, 1977.
