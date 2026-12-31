# Implicit dynamics

An implicit dynamic step computes the linear transient response of a structure to loads that
act over many periods of its lower modes: a load suddenly applied, a structure released with a
velocity, the ring-down of a damped structure. It integrates the equations of motion
M ü + C u̇ + K u = F by Newmark's average acceleration method, the HHT-α method or the
generalised-α method in constant increments, on one factorization, so the increment follows the response wanted rather than the
mesh's highest frequency, as it must in an [explicit dynamic step](explicit-dynamics.md).

| | |
|---|---|
| **Commands** | `solve.implicit_dynamic` (and `solve.run`), `model.step.create` / `model.step.edit` (define), `solve.history` (histories), `solve.probe` (frames), `results.frame`, `results.xy` |
| **Step procedure** | `{"type": "implicit_dynamic", "end_time", "increment", "hht_alpha" \| "rho_infinity", "damping", …}` |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | HHT-α (Hilber, Hughes & Taylor 1977), Newmark's average acceleration at α = 0 (Newmark 1959), in the acceleration form of Hughes 2000, §9.3; or generalised-α (Chung & Hulbert 1993); sparse Cholesky factor of (1 − α_m) M + (1 − α_f)(γh C + βh² K) |
| **Verified by** | Oracle `tests/oracle/implicit-damped-oscillator`; `crates/solver/tests/implicit_dynamic.rs`; `solve_run_keeps_frames_and_histories_that_reopen`, `hostile_steps_and_parameters_are_refused` (`crates/engine/src/cmd/implicit_dynamic.rs`); `damping_serves_the_harmonic_and_the_time_domain`, `implicit_dynamic_procedures` (`crates/model/src/steps.rs`) |

## Synopsis

```json
[
  {"command": "model.step.create", "params": {"name": "Shake",
    "procedure": {"type": "implicit_dynamic", "end_time": 0.05, "increment": 1e-4,
                  "hht_alpha": -0.05, "damping": {"alpha": 2.0, "beta": 1e-5},
                  "history_nodes": "tip"},
    "output": ["displacement", "stress", "strain"],
    "boundary_conditions": ["clamp"], "loads": ["push"]}},
  {"command": "solve.implicit_dynamic", "params": {"step": "Shake"}},
  {"command": "results.xy", "params": {"step": "Shake", "y": {"history_node": 12, "quantity": "displacement_z"}}}
]
```

## Parameters

### `model.step.create` / `model.step.edit`

Procedure fields go inside `"procedure": {"type": "implicit_dynamic", ...}`:

| Procedure field | Value | Default | Meaning |
|---|---|---|---|
| `end_time` | > 0 | required | duration of the step |
| `increment` | > 0, at most 10⁶ increments over the step | required | the time increment asked for; the increment taken is `end_time` / ⌈`end_time` / `increment`⌉, so the step ends exactly at `end_time` |
| `hht_alpha` | −1/3 to 0 | 0 | the HHT-α parameter: 0 is Newmark's average acceleration (no numerical damping); below 0 the modes the increment does not resolve are damped |
| `rho_infinity` | 0 to 1; not with a nonzero `hht_alpha` | none (HHT-α) | the generalised-α method with this spectral radius at ωh → ∞: 1 damps no mode, 0 damps the unresolved modes the most (their spectral radius tends to 0, an asymptotic limit: it does not stop them in one increment); for the same ρ∞ above ½ it damps the resolved modes less than HHT-α; at ½ it is HHT-α with `hht_alpha` −1/3; below ½ no `hht_alpha` allowed here damps the unresolved modes as much |
| `damping` | `{"alpha", "beta"}`, each 0 to 10³⁰ (`MAX_DAMPING`) | 0, 0 | Rayleigh damping C = α M + β K, α per time unit, β a time (`structural` loss factor is refused in the time domain) |
| `output_interval` | > 0, at most 10 000 frames | `end_time` / 20; with `output_times`, none | time between field frames, rounded to whole increments |
| `output_times` | times from 0 to `end_time`, at most 10 000 | none | times that also get a frame and a history sample, each at the end of the nearest increment, so at most half an increment away; the frame gives its own time |
| `history_interval` | > 0, at most 10⁶ samples | `end_time` / 1000 | time between history samples, rounded to whole increments |
| `history_nodes` | set | none | nodes whose displacement and velocity are recorded as histories |
| `initial_velocities` | `[{"set", "velocity": [vx, vy, vz]}]`, at most 10 000 | none | velocities at the start; a node in several sets takes the last one listed |
| `initial_displacements` | `[{"set", "displacement": [ux, uy, uz]}]`, at most 10 000 | none | displacements at the start, which the model is released from; a node in several sets takes the last one listed |
| `continues_from` | an earlier implicit dynamic step; not with initial velocities or displacements | none | start from that step's final displacements and velocities (see [Continuing a step](#continuing-a-step)) |

Step-level fields belong beside `procedure` (not inside it):

| Step field | Value | Default | Meaning |
|---|---|---|---|
| `output` | subset of `["displacement", "stress", "strain"]` | `["displacement", "stress"]` | frame fields saved; every frame keeps nodal displacements and velocities; `"strain"` adds element strains; shells and beams keep neither stress nor strain (warned) |
| `boundary_conditions` | names | none | held at zero, or moved by a displacement that follows an amplitude |
| `loads` | names | none | applied in full from t = 0⁺ and held (a step load), or, for a load that follows an [amplitude](#loads-that-follow-an-amplitude), times its factor a(t); temperature loads are refused |

### `solve.implicit_dynamic`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the only implicit dynamic step | |
| `mass` | `consistent`, `lumped` | `consistent` | the mass matrix |
| `max_dofs` | 1 to 6 000 000 | 6 000 000 | may only be lowered |
| `max_factor_entries` | 1 to 2 000 000 000, or more with memory | 400 000 000 | factor entries ([Linear solvers](linear-solvers.md#memory-limits)) |
| `max_output_values` | 1 to 50 000 000 | 50 000 000 | numbers kept in frames and histories together (8 bytes each); may only be lowered |
| `threads` | 1 to 256 | the session's | changes the time, never the result |

Every element with mass needs a density in its material ("material `X`: has no density, and step
`Y` is implicit dynamic" from the model check).

## Theory

### The HHT-α method

The discretised equations of motion M ü + C u̇ + K u = F, with K the stiffness of the
[element library](elements.md), M the consistent or lumped mass (as in
[natural frequencies](frequency.md#theory)) and C the step's Rayleigh damping plus the model's
dashpots, are integrated by the HHT-α method (Hilber, Hughes & Taylor 1977):

```text
M aₙ₊₁ + (1 + α)(C vₙ₊₁ + K uₙ₊₁) − α (C vₙ + K uₙ) = F
uₙ₊₁ = uₙ + h vₙ + h² ((½ − β) aₙ + β aₙ₊₁)
vₙ₊₁ = vₙ + h ((1 − γ) aₙ + γ aₙ₊₁)
β = (1 − α)² / 4,   γ = ½ − α,   α ∈ [−1/3, 0]
```

For every α in that range the method is unconditionally stable and second-order accurate. A mode
the increment resolves (ωh ≪ 1) is barely damped; one it does not (ωh ≫ 1) is damped towards the
spectral radius (1 + α)/(1 − α) at ωh → ∞ (0.5 at α = −1/3). At α = 0 it is Newmark's average
acceleration method (β = ¼, γ = ½): no numerical damping, the energy of an undamped system kept
exactly, and each mode's period lengthened by

```text
T̄ / T = (ωh/2) / atan(ωh/2) ≈ 1 + (ωh)²/12
```

(Hughes 2000, §9.3.2): 0.8 % at 20 increments per period, 0.2 % at 40.

### The generalised-α method

With `rho_infinity` ρ∞ the step is integrated by the generalised-α method (Chung & Hulbert
1993), which weights the inertia as well as the elastic and damping forces. In their notation,
of which HHT-α is α_m = 0, α_f = −α:

```text
M aₙ₊₁₋α_m + C vₙ₊₁₋α_f + K uₙ₊₁₋α_f = F,   xₙ₊₁₋α = (1 − α) xₙ₊₁ + α xₙ
α_m = (2ρ∞ − 1)/(ρ∞ + 1),   α_f = ρ∞/(ρ∞ + 1)
γ = ½ − α_m + α_f,   β = ¼ (1 − α_m + α_f)²
```

with the same Newmark updates of u and v. For every ρ∞ in [0, 1] the method is unconditionally
stable and second-order accurate, and its spectral radius at ωh → ∞ is ρ∞. For ½ < ρ∞ < 1 it
damps the modes the increment resolves less than HHT-α does for the same ρ∞ (at ρ∞ = ½ and 1 the
two are one method, and HHT-α reaches no ρ∞ below ½): at ωh = 0.3 the algorithmic damping
ratio ξ̄ = −ln|λ|/arg λ of the principal roots λ is 1.8 × 10⁻⁵ at ρ∞ = 0.8 against HHT-α's
2.8 × 10⁻⁴ at α = −1/9 (also ρ∞ = 0.8). ρ∞ = 1 (α_m = α_f = ½, β = ¼, γ = ½) gives the average
acceleration method's response under step loads, and under loads that follow an amplitude while
each amplitude is linear over every increment ([below](#loads-that-follow-an-amplitude)); ρ∞ = ½
(α_m = 0, α_f = ⅓) is HHT-α at α = −⅓.

### Loads that follow an amplitude

A load that follows an amplitude (`model.load.create` with `"amplitude"`; tabular, smooth step
or periodic, `crates/model/src/amplitudes.rs`) acts as a(t) times its value; the others are
step loads, F(t) = F_c + Σₖ aₖ(t) Fₖ. Each increment takes the load at the time the method
balances the elastic and damping forces, F(tₙ₊₁ − α_f h): F(tₙ₊₁) under Newmark's method,
F(tₙ₊₁ + α h) under HHT-α (Hilber, Hughes & Taylor 1977) and F(tₙ₊₁₋α_f) under generalised-α
(Chung & Hulbert 1993). Taken at tₙ₊₁ instead, generalised-α's error under a ramp fell only as
h; at tₙ₊₁₋α_f it keeps its second order. a₀ starts from F(0).

The work of the loads that follow an amplitude is summed over the increments by the trapezoidal
rule, Σ ½(aₖ(tₙ) + aₖ(tₙ₊₁)) Fₖᵀ(uₙ₊₁ − uₙ), the work the average acceleration method balances,
so at α = 0, without prescribed motions, the [energy account](#the-energy-account) still closes to
round-off; the step loads' work stays F_cᵀ(u − u₀).

With α_f ≠ 0 the equation takes the load at tₙ₊₁ − α_f h while the work is the trapezoid at the
increment's ends. They agree where each amplitude is linear over the increment and α_f = ½ (the
midpoint of a line is the mean of its ends), so generalised-α at ρ∞ = 1 then gives the average
acceleration method's response. Where an amplitude bends inside an increment they do not: for m = k = h = 1
from rest and a unit force following (0, 0), (0.5, 1), (1, 1), ρ∞ = 1 gives u₁ = 0.4 against
Newmark's 0.2, and its balance is 0.2 of an energy of 0.4. Nor does the balance keep a sign under
a linear amplitude: under the straight ramp (0, 0), (1, 1), ρ∞ = 0 (α_f = 0, α_m = −1) gives an energy
of 13/72 for a work of 1/6, a positive balance of 1/72. The balance of such a step is a
discretisation error of the response and of the work's quadrature as well as the method's
dissipation; it falls as the increment resolves the amplitudes, and its sign tells nothing.

### Prescribed motions (base excitation)

A boundary condition with a nonzero displacement P that follows an amplitude g moves its degrees of
freedom by g(t) P. The free equations take −(g̈ M P + ġ C P + g K P) as a load (Chopra 2017, §9.7),
weighted over the increment as the integrator weights the free terms. The velocity and acceleration
are the central differences ġₙ = (gₙ₊₁ − gₙ₋₁)/2h and g̈ₙ = (gₙ₊₁ − 2gₙ + gₙ₋₁)/h², second-order
accurate, so a corner of a tabular amplitude is an impulse of the right size spread over the
increments beside it. The step starts at t = 0⁺ with the motion under way: a motion that has a
velocity at once gives the free part none, unless `initial_velocities` do.

The displacements, velocities and energies are absolute, not relative to the base. `external` takes
in the work of the forces that move the supports, and the balance of such a step is a second-order
error, not round-off, while the motion is smooth. At a corner of a tabular motion the support's velocity
jumps, and the central difference there is the mean of the two sides: the kinetic energy and the balance
of that one sample are off by an amount that a smaller increment does not reduce, and the balance
recovers past the corner. A nonzero displacement that follows no amplitude, and a periodic amplitude
that jumps after t = 0, are refused: either is an infinite velocity. To apply a measured
velocity or acceleration, prescribe a displacement of 1 (one display length unit) that follows a
`velocity` or `acceleration` amplitude: its points are the rate, linear between them and zero
outside, and the motion is their exact integral from rest at 0. The factors multiply that displacement, so a rate
goes in display length units per time: 9.81 m/s² with millimetres shown and a displacement of 1 mm is 9810. An acceleration record that does
not end at zero velocity goes on drifting after its last point.

### Rayleigh damping

A material may carry its own coefficients, `"damping": {"alpha", "beta"}` on `model.material.create`:
its elements add αₑ Mₑ + βₑ Kₑ to C, on top of the step's α_R M + β_R K. Springs, connectors and point
masses take the step's only.

C = α_R M + β_R K damps a mode of angular frequency ω_r by the fraction of critical damping

```text
ζ_r = α_R / (2 ω_r) + β_R ω_r / 2
```

so two frequencies and their damping ratios give α_R and β_R (Craig & Kurdila 2006, §11.2). The
model's dashpots add their own c dᵀd terms. `MAX_DAMPING = 1e30` bounds `alpha` and `beta` far
beyond any physical damping while keeping `C` products, unit-system rescalings, and Cholesky/LDLᵀ
factors finite in IEEE 754 `f64`. A `structural` loss factor is refused in the time domain
(`Damping::validate_viscous`).

### Continuing a step

A step with `continues_from` starts from the final displacements and velocities of the step it
names, over its own free equations: what its boundary conditions, couplings and ties hold starts
as held, and a warning counts what that changed. Its acceleration comes from the same equilibrium
as any start, M a₀ = F(0) − C v₀ − K u₀, with its own loads and damping (the start of the method
from initial conditions: Hughes 2000, §9.3; Chung & Hulbert 1993). A load that starts or stops
between the steps therefore changes the acceleration at once, as the equation of motion says.
Under Newmark's method (α = 0, no ρ∞) each increment's equation is that equilibrium at tₙ₊₁, so
when nothing changes the acceleration is the one the previous step ended with, to round-off, and
two steps give the response of one long step. HHT-α and generalised-α balance a weighted mean over
the increment, so their restart differs from carrying on by the scheme's own truncation error.
The step's time, its frames and history samples, and its amplitudes start again at 0. Solving a
continued step solves the steps it continues from first (their results are not kept by that
solve). `initial_displacements` starts a step from a displaced shape the same way.

### The energy account

Each history sample carries the kinetic energy ½ vᵀMv, the internal energy ½ uᵀKu, the work of
the loads since the step's start (Fᵀ(u − u₀) for step loads, the trapezoidal sum above for those
that follow an amplitude), the energy the damping has dissipated Σ h v̄ᵀC v̄ (v̄ the mean velocity
of each increment; `viscous` in the reply and in the histories) and the balance
kinetic + internal + dissipated − work − initial kinetic − initial internal (½ u₀ᵀKu₀). At α = 0
and without [prescribed motions](#prescribed-motions-base-excitation) the scheme satisfies this account exactly
(the energy identity of the trapezoidal rule), so the balance is round-off; below 0, and under generalised-α with ρ∞ < 1, the balance is the error of this discrete physical-energy
account. It takes in the energy the method itself removes, but it is not that energy and its sign
is not guaranteed: an oscillator with m = k = c = F = 1 starting at rest gains about 9 × 10⁻⁶ in
its first increment of h = 0.1 at ρ∞ = 0. With loads that follow an amplitude it also takes in
the difference between the load the equation takes and the trapezoidal work
([above](#loads-that-follow-an-amplitude)), at ρ∞ = 1 too where an amplitude is not linear over
an increment.

### The constraint force

Each history sample's constraint force is the sum of the reactions, the out-of-balance forces of
the method's own equilibrium carried to the held degrees of freedom, over every degree of freedom
(mesh nodes and reference points alike, so a load on a held reference point is in it):

```text
g = M aₙ₊₁ + (1 + α)(C vₙ₊₁ + K uₙ₊₁) − α (C vₙ + K uₙ) − F
```

g vanishes on the free equations, so a frictionless inclined symmetry plane takes a force along
its normal only: its row's multiplier, seen through the couplings and ties, so the force a
coupling carries past the plane to a reference point that nothing holds is not counted as the
plane's (as in a static step). The sample is reported at its time tₙ₊₁: the inertia is that of
tₙ₊₁, the load that of tₙ₊₁ − α_f h (the same for a step load), and the elastic and damping forces are the α-weighted mean over the increment, i.e. at
tₙ₊₁ + α h, where HHT-α balances them. Under generalised-α g = M aₙ₊₁₋α_m + C vₙ₊₁₋α_f +
K uₙ₊₁₋α_f − F, the inertia weighted too. At α = 0 every term is at tₙ₊₁ (M a + C v + K u − F); the
first sample is the starting equilibrium M a₀ + C v₀ + K u₀ = F.

## Algorithm

1. **Select and check.** The step named, or the only implicit dynamic step; contact, temperature
   loads, and plastic, damaged or hyperelastic materials are refused; the result's size (frames
   and samples × values) is checked against `max_output_values` before anything is solved.
2. **Mesh and reduction.** As for [linear static](linear-static.md#algorithm), budgeted for three
   matrices; each amplitude's prescribed motion is kept apart, and
   the reduction holds at zero. Every
   unknown held: "every degree of freedom is held; nothing moves".
3. **Assemble** K, M and C_d (the dashpots and the materials' own damping) on one pattern, reduce them, and form
   C = C_d + α_R M + β_R K on the free equations.
4. **Start.** u₀ and v₀ from `initial_displacements` and `initial_velocities` (zero by default;
   those on held or constrained unknowns are left out, with a warning), or, with `continues_from`,
   the end of that step (solved first, the chain from its first step); a₀ from
   M a₀ = F(0) − C v₀ − K u₀. M is factored even when the right-hand side is
   zero (only the substitution is skipped, a₀ = 0), so a massless free unknown stops the solve
   whether or not anything loads it: "the mass is singular at …", naming it.
5. **Factor** A = (1 − α_m) M + (1 − α_f)γh C + (1 − α_f)βh² K once by sparse Cholesky
   (HHT-α: α_m = 0, α_f = −α).
6. **March.** Each increment: the predictors ũ = uₙ + h vₙ + (½ − β)h² aₙ and
   ṽ = vₙ + (1 − γ)h aₙ; the solve
   A aₙ₊₁ = F(tₙ₊₁ − α_f h) − α_m M aₙ − K((1 − α_f)ũ + α_f uₙ) − C((1 − α_f)ṽ + α_f vₙ); the correctors uₙ₊₁ = ũ + βh² aₙ₊₁ and vₙ₊₁ = ṽ + γh aₙ₊₁. A response that is not finite stops the
   solve, naming the time.
7. **Output.** At every `output_interval` and `output_times` (and at the end) a frame: the displacement and velocity
   at every node and the elements' mean stress and strain as `output` asks. At every
   `history_interval` and `output_times` (and at the end) a sample: the energies, the momentum (M v summed per
   direction), the constraint force (the reactions' sum from the scheme's weighted equilibrium, see
   [The constraint force](#the-constraint-force)) and the history nodes' displacement and velocity.

## Output

| Key | Meaning |
|---|---|
| `step`, `dofs`, `equations`, `factor_entries` | the step, its unknowns, the free ones, the factor's size |
| `increments`, `increment`, `time`, `hht_alpha` | the increments taken, their size, the end time, the α used |
| `total_mass` | the model's mass, as [`model.mass`](mass.md) gives it |
| `energy` | at the end: `kinetic`, `internal`, `viscous` (dissipated by the damping), `external`, `balance` |
| `energy_balance` | \|balance\| relative to the largest energy |
| `frames`, `history_samples` | the counts stored |
| `max_displacement` | `{node, value}`: the largest displacement over the frames |
| `warnings` | left-out initial velocities or displacements, what a continued step holds that moved at the end of the step before, shell and beam stresses not kept, and the model's warnings |

The result is stored as an explicit step's is (field frames and histories), so `solve.history`,
`solve.probe` (`frame`), `results.frame`, `results.xy` against time and the saved file read it
the same way. The acceleration is not stored.

## Verification

| Case | Reference | Error | Tolerance | Test |
|---|---|---|---|---|
| Damped oscillator, k = 100, m = 1, c = 2, F₀ = 1, h = 10⁻⁴ (oracle) | theory: closed-form step response u(t), v(t) at t = 0.25, 0.50 s (Chopra §4.3); trapezoidal energy identity | < 3.3 × 10⁻⁷ rel. (u, v); energy balance round-off | 10⁻⁶ rel., 10⁻¹⁰ abs. | `tests/oracle/implicit-damped-oscillator` |
| Deep simply supported square beam, L = 10 m, 2 × 2 m, q = −1 MN/m, ζ = 2% Rayleigh, h = 10⁻⁴ (NAFEMS R0016 Test 5T) | benchmark: NAFEMS R0016 Test 5T (f₁ = 42.65 Hz, δ_peak = −1.043 mm at t = 0.0117 s) | < 0.2 % on f₁, < 1.5 % on δ_peak; energy balance round-off | 0.5 % rel., 1.5 % rel., 10⁻¹⁰ abs. | `tests/oracle/nafems-test-5t` (`nafems_test_5t_simply_supported_deep_beam_step_response`) |
| Undamped spring–mass, k = 400, m = 4, v₀ = 1.5, 20 and 40 increments per period over 50 periods | theory: energy kept; phase per increment 2 atan(ωh/2); T̄/T = 1.0081712 at 20 per period | energy < 10⁻¹²; phase < 10⁻⁹; error ratio 3.9 for h → h/2 | 10⁻¹², 10⁻⁹, 3.8 to 4.2 | `the_undamped_oscillator_keeps_its_energy_and_lengthens_its_period_by_h_squared` |
| Damped spring–mass (ζ = 0.05 by a dashpot and Rayleigh α), step force | theory: the closed-form step response of a damped oscillator | 2.4 × 10⁻⁶ F/k at h = 2 × 10⁻⁴; ratio 4.0 for h → h/2; energy balance < 10⁻⁹ of the work | 10⁻⁴ F/k, 3.9 to 4.1, 10⁻⁹ | `the_damped_oscillator_follows_its_step_response` |
| Two-mass chain, ω = 0.707 and 1414, h = 0.05 | theory: spectral radius of HHT-α and generalised-α | α = 0: both modal energies kept to 10⁻⁸; α = −0.1 and ρ∞ = 0.818: high mode < 10⁻¹², low mode kept to 10⁻³ | as stated | `hht_damps_the_mode_the_increment_does_not_resolve` |
| Generalised-α on the spring–mass (k = 400, m = 4, v₀ = 1.5), ρ∞ = 0, ½, 0.8, 1 at ωh = 0.3 and 100 | theory: Chung & Hulbert's scalar recurrence; spectral radius ρ∞ at ωh = 10⁹ (HHT-α's 0.8 at α = −1/9); decay and phase per increment = the principal roots of the amplification matrix (ξ̄, T̄/T of Hughes 2000, §9.3.2) | 10⁻¹⁰ of the response; 10⁻⁴; 10⁻⁹; ξ̄ 1.8 × 10⁻⁵ against HHT-α's 2.8 × 10⁻⁴ at ρ∞ = 0.8 | as stated; ξ̄ under a fifth of HHT-α's | `generalised_alpha_follows_chung_and_hulbert_s_recurrence_and_spectrum` |
| Generalised-α ρ∞ = 1 and ½ on the free spring–mass, 20 increments per period over 50 periods | theory: ρ∞ = 1 is the average acceleration method, ρ∞ = ½ is HHT-α at α = −⅓ | Newmark's response to round-off, energy kept; HHT-α's bits | 10⁻¹⁰; exact | `generalised_alpha_at_one_is_average_acceleration_and_at_one_half_is_hht` |
| Generalised-α ρ∞ = 0.8 on the damped spring–mass, step force | theory: the closed-form step response | 2.6 × 10⁻⁶ F/k at h = 2 × 10⁻⁴; ratio 4.0 for h → h/2 | 10⁻⁴ F/k, 3.8 to 4.2 | `generalised_alpha_follows_the_step_response_to_second_order` |
| Undamped spring–mass (k = 400, m = 4) under a force ramped to F₀ = 8 over 0.3 s and held (tabular amplitude), Newmark and generalised-α ρ∞ = 0.8 | theory: the closed-form ramp response (Chopra §4.5) | 1.5 × 10⁻⁵ and 1.6 × 10⁻⁵ F₀/k at h = 5 × 10⁻⁴; ratio 4.0 for h → h/2 (at tₙ₊₁ instead of tₙ₊₁₋α_f, generalised-α's ratio was 2.0); Newmark's energy balance round-off | 10⁻⁴ F₀/k, 3.8 to 4.2, 10⁻⁹ of the work | `a_ramped_force_follows_the_closed_form_to_second_order` |
| Damped spring–mass (ζ = 0.05, Rayleigh α) under F₀ sin Ωt, r = Ω/ω = 0.6 (periodic amplitude), from rest over 40 s | theory: the complete solution and the steady amplitude (F₀/k)/√((1 − r²)² + (2ζr)²) (Chopra §3.2) | 1.5 × 10⁻⁴ u₀ (Newmark) and 1.8 × 10⁻⁴ u₀ (ρ∞ = 0.8) at h = 2 × 10⁻³, ratio 4.0 for h → h/2; steady peak within 3.2 × 10⁻⁵ of u₀; Newmark's energy balance round-off | 5 × 10⁻⁴ u₀, 3.8 to 4.2, 10⁻⁴, 10⁻⁸ of the dissipation | `a_harmonic_force_reaches_the_closed_form_steady_amplitude` |
| Hex8 (incompatible) cantilever, 4 × 1 × 1, 20 increments (smoke) | theory: Craig & Kurdila §12.4 (T₁ ≈ 19.57 s); Chopra §9.1–§9.3 (swing towards 2 δ_st ≈ 8.05); impulse–momentum equilibrium | energy balance round-off, support = 1 + p/T | 10⁻¹⁰, 10⁻⁸ | `a_cantilever_smoke_test_checks_swing_and_support_equilibrium` |
| Hex20 cantilever under a sudden tip load, 10 × 1 × 1, 40 increments per first period over 4 periods (heavy) | theory: Craig & Kurdila §12.4 (f₁_EB = 0.05109 Hz, T₁_EB = 19.57 s); Chopra §9.1–§9.3 (mean δ_st = 4.024, peak 2 δ_st) | mean, period < 1 %; peak < 5 %; support force = load + inertia to 10⁻⁸ | 1 %, 5 %, 10⁻⁸ | `a_cantilever_swings_about_its_static_deflection_at_its_first_frequency` |
| Hex8 block whose coupled end is held by a reference point carrying F = (3, −2, 5); then the same following a ramp, α = −0.1 | theory: nothing moves, the point's condition carries the load | constraint force −F; −a(tₙ₊₁ − α_f h) F | 10⁻¹² | `a_load_on_a_held_reference_point_is_in_the_constraint_force` |
| Point mass on springs k_x = 300, k_y = 100, sliding on the plane normal to (1, 1, 0), α = −0.1, F = (6, 0, 0) | theory: the HHT-α equilibrium; tangential reaction 0, normal (1 + α) 100 sₙ₊₁ − α 100 sₙ − 6/√2 | round-off | 10⁻¹⁰ F | `hht_reactions_leave_no_tangential_force_on_a_frictionless_inclined_plane` |
| The same under generalised-α, ρ∞ = 0.8 | theory: the generalised-α equilibrium (inertia weighted); tangential reaction 0, normal 100((1 − α_f) sₙ₊₁ + α_f sₙ) − 6/√2 | round-off | 10⁻¹⁰ F | `generalised_alpha_reactions_leave_no_tangential_force_on_a_frictionless_inclined_plane` |
| Point mass m = 2 on the plane normal to (1, 1, 0), X coupled to a free reference point at the same place, +1 on the node and −1 on the point; and without the coupling | theory: nothing moves, the plane's multiplier is 0; without the coupling a = (¼, −¼, 0) and the reaction M a − F = (−½, −½, 0) | constraint force (0, 0, 0) exactly; (−½, −½, 0) to round-off | exact, 10⁻¹² | `a_coupling_s_force_is_not_an_inclined_plane_s_reaction` |
| Beam2 cantilever with stress and strain asked for | shells and beams keep no stresses | frames without stresses, a warning | exact | `shells_and_beams_keep_no_stress_and_say_so` |
| Hex8 block, HHT-α and Rayleigh damping, 1 and 4 threads | determinism | identical | exact | `the_result_does_not_depend_on_the_thread_count` |
| Prescribed motion (one following an amplitude too), temperature load, massless unknown, plastic material, output and size caps, wrong step | refusals | — | — | `refusals_and_limits` |
| The spring–mass without its mass, unloaded, from v₀ = 1.5 or at rest; with its mass, at rest | refusal with the loaded case's message; at rest nothing moves | message identical; u = v = 0 | exact | `a_massless_free_unknown_is_refused_without_a_load` |
| Damped spring–mass (k = 400, m = 4, ζ = 0.05 by Rayleigh α and as much by a dashpot) under F = 8 from v₀ = 1.5: 2 s in one step against two steps of 1 s, the second continuing the first, h = 10⁻³ | theory: Newmark's increment balances M a + C v + K u = F at tₙ₊₁, so the restart's acceleration is the one carried | Newmark: the second step is the long step's second half to round-off, its start the first's end bit for bit, its energy balance round-off; generalised-α ρ∞ = 0.8: within its truncation error | 10⁻¹⁰ and 10⁻⁵ of the response, 10⁻⁹ | `a_continued_step_is_the_rest_of_one_long_step` |
| Undamped spring–mass under F = 8 for 1 s, then free in a step that continues without the force, h = 2 × 10⁻⁴ | theory: the free vibration after a rectangular pulse, (F/k)(cos ω(t − t₁) − cos ωt) (Chopra §4.7) | within Newmark's period error (about 1.3 × 10⁻⁵ F/k); energy kept to round-off | 10⁻⁴ F/k, 10⁻¹¹ | `a_force_removed_by_the_next_step_leaves_the_free_vibration_of_a_pulse` |
| Spring–mass released from u₀ = 0.02: undamped, 20 increments per period over 5 periods; damped (ζ = 0.05) at h = 10⁻⁴ over 1 s | theory: uₙ = u₀ cos(nθ), θ = 2 atan(ωh/2) (Hughes 2000, §9.3.2); u₀ e^{−ζωt}(cos ω_d t + ζ/√(1 − ζ²) sin ω_d t) (Chopra §2.2) | discrete cosine to round-off, energy ½ k u₀² kept; closed form within the period error, Newmark and ρ∞ = 0.8 | 10⁻⁹ u₀, 10⁻¹²; 10⁻⁵ and 10⁻⁴ u₀ | `an_oscillator_released_from_an_initial_displacement_follows_the_closed_form` |
| Continued and released steps defined: order, kind, refusals with initial conditions, rename, removal, inputs | definitions | refused or followed | exact | `continued_implicit_dynamic_steps_validate_order_kind_rename_and_inputs` |
| Solve, histories, `results.xy`, save and reopen | round trip | bit for bit | exact | `solve_run_keeps_frames_and_histories_that_reopen` |

## Limitations

- Linear: small displacements and elastic materials; no contact, no temperature loads.
- The frames keep no stress or strain for shells and beams (a warning says so); a static step
  reports the shells' stresses and the beams' section forces.
- A frictionless or cylindrical support at a nonzero value is not taken as a prescribed motion.
- Constant increments.
- Modal superposition is not implemented.
- A step continues only from another implicit dynamic step (not from a static, nonlinear or
  explicit step), and the steps it continues from are solved again with it: solving every step of a
  chain of N steps takes N(N + 1)/2 step solves. Solving only the last one takes N.
- Not written to Abaqus, Nastran or LS-DYNA decks: every writer refuses the step by name.

## Implementation

| File | Contents |
|---|---|
| `crates/model/src/steps.rs` | `ImplicitDynamic` (`integrator`), `Integrator`, `Damping`, `MAX_DAMPING`, `MAX_IMPLICIT_INCREMENTS`, `MIN_HHT_ALPHA` |
| `crates/solver/src/implicit_dynamic.rs` | `solve_implicit_dynamic`, `ImplicitDynamicOptions`, `DynamicResult` |
| `crates/solver/src/discrete.rs` | `Discrete::add_damping` (the dashpots' damping matrix) |
| `crates/engine/src/cmd/implicit_dynamic.rs` | `IMPLICIT_DYNAMIC` spec, the reply, the stored result |

## References

- H. M. Hilber, T. J. R. Hughes, R. L. Taylor. *Improved numerical dissipation for time integration algorithms in structural dynamics.* Earthquake Eng. Struct. Dyn. 5(3):283–292, 1977.
- N. M. Newmark. *A method of computation for structural dynamics.* J. Eng. Mech. Div. ASCE 85(EM3):67–94, 1959.
- T. J. R. Hughes. *The Finite Element Method: Linear Static and Dynamic Finite Element Analysis.* Dover, 2000.
- R. R. Craig, A. J. Kurdila. *Fundamentals of Structural Dynamics*, 2nd ed. Wiley, 2006.
- A. K. Chopra. *Dynamics of Structures: Theory and Applications to Earthquake Engineering*, 5th ed. Pearson, 2017.
- J. Chung, G. M. Hulbert. *A time integration algorithm for structural dynamics with improved numerical dissipation: the generalized-α method.* J. Appl. Mech. 60(2):371–375, 1993.
