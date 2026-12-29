# Modal transient response

`solve.modal_transient` computes the time history of a linear structure, from rest, under loads that
vary in time, an acceleration of its supports, or both, by superposing the modes of a solved
frequency step. Each mode is an oscillator of its own, so a long history costs little once the
modes are known.

| | |
|---|---|
| **Command** | `solve.modal_transient` (a query on a solved `frequency` step) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | modal superposition (Chopra 2017); each modal coordinate's exact step under an excitation linear over the increment (Nigam & Jennings 1969) |
| **Verified by** | `modal_transient::tests` in `crates/solver` and `crates/engine` |

## Synopsis

```json
[
  {"command": "model.amplitude.create", "params": {"name": "pulse", "type": "tabular",
    "points": [{"time": 0, "value": 0}, {"time": 0.005, "value": 1}, {"time": 0.01, "value": 0}]}},
  {"command": "solve.frequency", "params": {"step": "Modes"}},
  {"command": "solve.modal_transient", "params": {"step": "Modes", "base_acceleration": [0, 0, 98.1],
    "base_amplitude": "pulse", "duration": 0.2, "increment": 0.0002, "damping": 0.02, "nodes": [11]}}
]
```

Define the loads and amplitudes before solving the frequency step: an edit of the model makes its
result out of date, and the command then asks to solve it again. The loads need not be active in
the frequency step.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a solved frequency step | the step shown when it is a frequency step, else the first solved one | whose modes to superpose; name it when several are solved |
| `loads` | load names | none | each follows its own amplitude, or is constant from t = 0 |
| `base_acceleration` | [x, y, z] | none | the acceleration of the supports |
| `base_amplitude` | an amplitude | none | scales `base_acceleration` over time; constant from t = 0 without one |
| `duration` | above 0 | — | the time covered |
| `increment` | above 0 | — | shortened so that whole increments fill the duration; at most 100 000 of them |
| `damping` | 0 to below 1 | 0 | the critical damping ratio ζ of every mode |
| `modal_damping` | a list | none | one ratio per mode instead |
| `max_modes` | at least 1 | all | superpose the first modes only |
| `nodes` | up to 100 labels | none | the nodes whose histories to reply; with the times, nodes × times × 10 is at most 2 000 000 (ask for fewer nodes or a longer increment) |
| `max_result_values` | 1 to 50 000 000 | 50 000 000 | the modal values held (modes × times × 3) |

Give `loads`, `base_acceleration` or both.

## Theory

With mass-normalized modes φᵢ of angular frequency ωᵢ, the displacement relative to the base is
u(t) = Σ φᵢ qᵢ(t), where

```text
q̈ᵢ + 2 ζᵢ ωᵢ q̇ᵢ + ωᵢ² qᵢ = Σ_l (φᵢᵀ F_l) a_l(t) − (Γᵢ · ā) g(t)
```

F_l are the loads as a static step distributes them and a_l their amplitudes; ā g(t) is the base's
acceleration and Γᵢ the mode's participation factors ([natural frequencies](frequency.md#theory)).
The absolute acceleration of a node is Σ φᵢ q̈ᵢ + ā g.

The right side is sampled at the increments and taken as linear between them. The oscillator's
step is then exact, whatever the increment, the frequency and the damping: there is no stability
limit, no period error and no numerical damping. It is computed as the exponential of the 4 × 4
matrix of (q, q̇, p, Δp) by scaling and squaring, which keeps its digits for a slow or rigid-body
mode, where the closed-form coefficients cancel.

What the increment limits is the sampling: corners of an amplitude between two times are cut, and
peaks between them are missed. A warning says when the increment is longer than a tenth of the
shortest period used.

## Output

| Key | Meaning |
|---|---|
| `modes_used`, `increment`, `increments` | the modes superposed and the increments taken |
| `max_displacement` | the largest displacement over all nodes and times, relative to the base: `node`, `value`, `time` |
| `effective_mass_fraction` | with a base acceleration, the part of the structure's mass that the modes used carry along it; near 1 when they are enough |
| `times` | the times of the histories, from 0 (null without `nodes`) |
| `nodes` | per node asked for: `peak`, and `displacement` and `velocity` relative to the base and absolute `acceleration`, one [x, y, z] per time |
| `warnings` | an increment too long for the modes used, an excitation that moves none of them |

## Verification

| Case | Reference | Tolerance | Test |
|---|---|---|---|
| Oscillator under a ramp, ζ = 0, 0.05 and 0.9, increments from 10⁻⁴ to 2.8 periods | theory: the closed form | 10⁻¹¹ | `a_ramp_is_exact_at_any_increment` |
| Rigid-body and nearly rigid mode under a constant force | theory: p t²/2 | 10⁻⁶ | `rigid_and_nearly_rigid_modes_accelerate_uniformly` |
| Spring–mass under a sudden force and a sudden base acceleration | theory: (F/k)(1 − cos ωt), −(ma/k)(1 − cos ωt) | 10⁻⁸ | `sudden_load_and_base_acceleration_follow_their_closed_forms` |
| The same under a rise over one whole period | theory: at rest at the static displacement afterwards | 10⁻⁸ | `a_load_follows_its_amplitude` |
| Fixed–free bar (40 rod2) under a sudden tip force, five modes | theory: Σ 8/(π²k²)(1 − cos(kπct/2L)), k odd | 1 % of FL/AE | `a_bar_struck_at_its_tip_rings_as_its_modes_say` |

## Limitations

- Displacements, velocities and accelerations only: no stresses, and the result is a reply, not
  stored in the model or drawn.
- The response starts at rest, and the supports move together, in translation.
- Linear: no contact, plasticity or large rotation. Temperature loads are refused. Dashpots are
  not in the modes; give their damping as `damping`.
- Modes left out are not compensated: a load that acts on a small spot needs more modes near it
  than the structure's overall motion does.

## Implementation

| File | Contents |
|---|---|
| `crates/solver/src/modal_transient.rs` | `solve_modal_transient`, the exact step |
| `crates/engine/src/cmd/modal_transient.rs` | the command |

## References

- A. K. Chopra. *Dynamics of Structures*, 5th ed. Pearson, 2017.
- N. C. Nigam, P. C. Jennings. *Calculation of response spectra from strong-motion earthquake records.* Bull. Seismol. Soc. Am. 59(2):909–922, 1969.
- C. Moler, C. Van Loan. *Nineteen dubious ways to compute the exponential of a matrix, twenty-five years later.* SIAM Rev. 45(1):3–49, 2003.
