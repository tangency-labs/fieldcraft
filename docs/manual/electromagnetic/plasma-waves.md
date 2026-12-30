# Plasma waves

`solve.vlasov` follows a wave in a plasma whose particles do not collide, in one dimension: how fast it is
damped, or how fast a beam makes it grow and where that stops.

| | |
|---|---|
| **Command** | `solve.vlasov` |
| **Step procedure** | none: it needs no mesh and no model, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | the Vlasov–Poisson equations on a grid of position and velocity; semi-Lagrangian time splitting with cubic splines |
| **Verified by** | `crates/solver/tests/vlasov.rs`: Landau damping at kλ_D = 0.3, 0.4 and 0.5, and the growth of the two-stream instability, against the roots of the linear dispersion relation |

## Synopsis

A wave in a plasma of 10¹⁶ electrons per cubic metre at 2 eV, two Debye lengths to a radian:

```json
[
  {"command": "solve.vlasov", "params": {"beams": [{"density": "1e16 1/m³", "thermal_voltage": "2 V"}],
    "wavelength": "1.3212 mm", "amplitude": 0.001, "duration": "4.4 ns", "fit": ["0.5 ns", "4.4 ns"]}}
]
```

The wave loses its amplitude at 0.153 of the plasma's angular frequency, though nothing in the plasma
rubs: electrons that move with the wave take its energy (Landau 1946).

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `beams` | rows of `density`, `thermal_voltage` and `velocity` | — | the electrons at the start, 1 to 20 beams |
| `wavelength` | positive | — | of the disturbance, and the length of the periodic plasma |
| `amplitude` | above 0, below 1 | 0.01 | the disturbance's share of the density |
| `duration` | positive | — | the time to follow |
| `fit` | [from, to] | the whole run | the times that the growth and the frequency are measured between |
| `velocities` | [least, largest] | past the beams | the velocities of the grid |
| `space_cells`, `velocity_cells` | 32 to 4096 | 32, 128 | the grid |
| `steps_per_period` | 10 to 10000 | 64 | time steps in one period of the plasma's oscillation |
| `history_points` | 2 to 10000 | 100 | the most times in the reply's `history` |
| `phase_space` | 0, or 2 to 256 | 0 | the most points each way of the final density in the reply |
| `threads` | | | as for `solve.static` |

A beam's `thermal_voltage` is kT/e: 2 V is 2 eV, or 23 200 K. Its `velocity` is its drift.

The ions stand still, with the electrons' charge and current in balance, so the field has no mean part.

`growth_rate` is the slope of the logarithm of the wave's amplitude: through the peaks where the wave
swings (three or more of them), through every step where it does not. An instability starts as several waves of
which one outgrows the rest, and ends when the wave traps the beams. Set `fit` to the straight part of
`history` between the two.

`frequency` is that of the wave's phase where it travels, turning one way by a whole period or more. A standing wave's is
counted from those peaks, two to a period, as its amplitude falls and rises again. It is left blank (`null`) for a wave
that only grows or fades.

## Is the grid fine enough?

- **`recurrence_time`**: on a grid of velocities, a wave that was damped comes back at this time, λ/Δv. What
  a small wave does near it or later is the grid's work. More `velocity_cells` put it off.
- **`edge`**: the density at the ends of the velocities, as a share of the largest. Above 10⁻³ the run is
  refused: give wider `velocities`.
- **`energy_error`**: the change of the total energy. It falls by four when `steps_per_period` is
  doubled, until the grid's own error is left. `number_error` is rounding.

A cell may be no larger than the coldest beam's thermal speed.

## Theory

The electrons are a density f(x, v, t) with

∂f/∂t + v ∂f/∂x − (e/m) E ∂f/∂v = 0, ε₀ ∂E/∂x = e (n₀ − ∫ f dv).

A step moves f by v Δt/2 along x, finds the field, moves f by −(e/m) E Δt along v, and by v Δt/2 along x again
(Cheng and Knorr 1976). Each move shifts a row of the grid by one distance, read from the cubic spline
through it (Sonnendrücker et al. 1999). It is of second order in time, and stable for any step.

Small waves e^{i(kx − ωt)} follow 1 + Σ (ω_s²/k²s²)[1 + ζZ(ζ)] = 0 over the beams, with ω_s² = n e²/(ε₀m), s the
thermal speed, ζ = (ω/k − u)/(√2 s) for the drift u and Z the plasma dispersion function (Fried and Conte 1961).

## Limitations

- One dimension, periodic, with electrostatic fields only: no walls, no magnetic field.
- The ions do not move, so there are no ion waves.
- No collisions, and no relativity: a drift and thermal speed above a tenth of the speed of light together are refused.
- Splines smooth f where it winds up finer than a cell, and may take it slightly below 0 there.
- The reply has the numbers; nothing is drawn.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/vlasov.rs` | `VLASOV` spec, `run` |
| `crates/solver/src/vlasov.rs` | `solve_vlasov`, `VlasovInput`, `VlasovResult` |

## References

- L. Landau. *On the vibrations of the electronic plasma.* J. Phys. USSR 10:25–34, 1946.
- C. Z. Cheng, G. Knorr. *The integration of the Vlasov equation in configuration space.* J. Comput. Phys. 22:330–351, 1976.
- E. Sonnendrücker, J. Roche, P. Bertrand, A. Ghizzo. *The semi-Lagrangian method for the numerical resolution of the Vlasov equation.* J. Comput. Phys. 149:201–220, 1999.
- M. Unser, A. Aldroubi, M. Eden. *B-spline signal processing: Part II — efficient design and applications.* IEEE Trans. Signal Process. 41:834–848, 1993.
- B. D. Fried, S. D. Conte. *The Plasma Dispersion Function.* Academic Press, 1961.
