# Harmonic response

`solve.harmonic` computes the steady-state response of a structure to loads that vary as
cos(ωt + φ), at every frequency of a sweep, by solving the damped equations of motion directly at
each frequency. Each frequency's complex-symmetric matrix is factored by the sparse LDLᵀ on one
symbolic factorization for the whole sweep. The damping comes from the step (Rayleigh's α and β,
and structural damping η) and from the model's dashpots.

| | |
|---|---|
| **Commands** | `solve.harmonic` (and `solve.run`); `results.frequency_response`, `results.xy` (x `frequency`), `results.frame`, `results.contour`, `solve.probe` (`frame`) |
| **Step procedure** | `{"type": "harmonic", "start_hz", "stop_hz", "points", "spacing", "damping", "phases"}` |
| **Solver** | `crates/solver` (CPU, complex f64) |
| **Method** | direct frequency response (Bathe 2014, §9.3.3), Rayleigh and structural damping (Craig & Kurdila 2006, §3.4 and §11.2), complex-symmetric LDLᵀ |
| **Verified by** | `crates/solver/tests/harmonic.rs`, `harmonic_results_plot_against_frequency_and_reopen` |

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
| `boundary_conditions` | names | none | held at zero; a nonzero prescribed motion is refused |
| `loads` | names | none | the excitation, each as F cos(ωt + φ) |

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
first natural frequency. It is factored by the supernodal LDLᵀ in complex arithmetic, with the
same bounded Bunch–Kaufman pivoting as the real factor; the symbolic analysis (ordering,
supernodes) is done once, as every frequency's matrix has the same pattern.

## Algorithm

1. **Select and check.** The step named, or the only harmonic step; contact, temperature loads
   and nonzero prescribed motions are refused (base excitation is not supported yet).
2. **Mesh and reduction.** As for [linear static](linear-static.md#algorithm), every boundary
   condition held at zero. K, M and C are reduced on one pattern, which keeps its structural
   zeros. Every unknown held: "every degree of freedom is held; nothing responds".
3. **Loads.** Each load of the step is assembled alone and multiplied by e^{iφ} (its phase, 0
   when not listed); their sum is the right-hand side.
4. **Symbolic factorization**, once, within half of `max_factor_entries` (complex entries are
   16 bytes).
5. **Each frequency**, in sweep order: ω = 2πf; the real part K − ω²M and the imaginary part
   ηK + ω(αM + βK + C) on the reduced pattern; numeric LDLᵀ; solve, then up to three steps of
   iterative refinement against the assembled matrix; expand to every node.
   A singular matrix (an undamped model within round-off of a natural frequency) stops the
   solve: "the harmonic response is unbounded at f Hz" with the advice to add damping or move the
   sweep. The refined solution's normwise relative backward error
   ‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞) (round-off, about 10⁻¹⁶, for a sound solve) must be at most
   10⁻⁸, else the solve stops with "did not converge: the harmonic response at f Hz does not
   solve the system …"; above 10⁻¹² (accepted) the result warns of the sweep's worst one.
6. **Frames.** One per frequency: X and Y per node (translations; rotations at shell, beam and
   reference point nodes) and per reference point.

## Output

| Key | Meaning |
|---|---|
| `step`, `dofs`, `equations` | the step, its unknowns, the free ones |
| `factor_entries` | the complex factor's entries |
| `frequencies` | the sweep, in display frequency units |
| `peak` | the largest displacement amplitude: `node`, `frequency`, `amplitude` |
| `warnings` | mesh, material and initial-condition warnings, "undamped: …" when the step has no α, β or η and the model no dashpots, and the worst relative backward error of the solves when it is above 10⁻¹² |

The stored result keeps a frame per frequency. Its displacement fields show the real part X (the
deformed shape at phase 0); the contour fields `amplitude`, `amplitude_x`/`y`/`z`, `phase_x`/`y`/`z`
(radians) and `displacement_imag_x`/`y`/`z` show the rest. `results.frame` picks a frequency by
`frame` (from 0); `results.xy` plots a node's field against frequency, a frequency response;
`solve.probe` with `frame` gives X, Y, the amplitudes and phases at nodes and reference points.
The result is saved with the model (results encoding MCRSLT10 and later). `results.export.vtu` refuses
harmonic results for now.

### Frequency response

`results.frequency_response` gives a node's amplitude and phase over the sweep, as displacement, velocity
or acceleration, and what each peak says of its mode:

```json
{"command": "results.frequency_response", "params": {"step": "Shake", "node": 11, "component": "z"}}
```

Near a resonance the displacement of a viscously damped mode is C/(fₙ² − f² + 2iζfₙf), so with λ = f²

```text
1/|U|² = (λ² − 2λfₙ²(1 − 2ζ²) + fₙ⁴)/C²
```

is a parabola in λ. The one through a peak's three samples gives, from its vertex λₚ, its value there d and
its leading coefficient a: tan 2θ = √(d/a)/λₚ, ζ = sin θ and fₙ² = λₚ/cos 2θ. For a single mode that is exact
at any spacing. Other modes add to it: a finer sweep lessens the part of distant ones, but a close mode biases
both numbers however fine the sweep. A warning names a peak whose neighbouring samples lie outside its
half-power band; no warning does not mean that the peak is one mode's alone, so compare the frequencies of a
frequency step where modes may be close. Structural damping η shows as ζ = η/2, to first order.
`natural_frequency` and `damping_ratio` are null where the three samples fit no such parabola, as at an
undamped peak.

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
| Spring–mass with ζ = 0.03: the response, and fₙ, ζ and the height from its peak | theory (Craig & Kurdila §3.4) | round-off | 10⁻⁹, 10⁻⁶ | `an_oscillator_gives_back_its_frequency_and_damping` |
| Spring–mass with η = 0.06: ζ from its peak | theory: η/2 to first order | about 10⁻³ | 2·10⁻³ | `structural_damping_is_twice_the_ratio` |
| Hex8 cantilever, η = 0.02, sweep over f₁ ± 20 % | the frequency step's f₁ | the peak at f₁, phase π/2 within 0.05 rad; saved and reopened bit for bit | as stated | `harmonic_results_plot_against_frequency_and_reopen` |

## Limitations

- An undamped model's response is unbounded near each natural frequency, but only a frequency
  within round-off of one is refused: a sweep point close to one gives a very large, finite
  response, with the "undamped" warning. Add damping for a finite peak.

- Direct solution only: every frequency is a factorization; modal superposition is not available
  yet.
- Boundary conditions hold at zero: base excitation (a prescribed motion) is not supported yet.
- No contact, no temperature loads, no preload (stress stiffening); materials are linear elastic.
- No frequency-dependent material damping or modal damping; η applies to the whole stiffness.
- Static frames and snapshots show the real part X (at phase 0); live animation sweeps the full
  harmonic cycle `X cos ωt − Y sin ωt` (incorporating phase), whereas `results.frame` captures phase 0.
- Results are not written to VTU files yet; the Abaqus, LS-DYNA and Nastran writers refuse
  harmonic steps.

## Implementation

| File | Contents |
|---|---|
| `crates/model/src/steps.rs` | `Harmonic`, `Damping`, `Spacing`, `LoadPhase`, `MAX_HARMONIC_POINTS`, the sweep's frequencies |
| `crates/solver/src/harmonic.rs` | `solve_harmonic`, `HarmonicOptions`, `HarmonicResult`, `HarmonicFrame`, `amplitude_and_phase` |
| `crates/solver/src/ldlt.rs` | the complex-symmetric LDLᵀ |
| `crates/solver/src/discrete.rs` | `add_damping` (dashpots) |
| `crates/engine/src/cmd/solve.rs` | `HARMONIC` spec, `run_harmonic` |
| `crates/engine/src/cmd/frequency_response.rs` | a node's response and its peaks |
| `crates/engine/src/results/harmonic.rs` | `HarmonicField`, the contour fields |
| `crates/io/src/results.rs` | the harmonic result in MCRSLT10 |

## References

- R. R. Craig, A. J. Kurdila. *Fundamentals of Structural Dynamics*, 2nd ed. Wiley, 2006.
- K.-J. Bathe. *Finite Element Procedures*, 2nd ed. K.-J. Bathe, Watertown MA, 2014.
- J. R. Bunch, L. Kaufman. *Some stable methods for calculating inertia and solving symmetric linear systems.* Math. Comp. 31(137):163–179, 1977.
