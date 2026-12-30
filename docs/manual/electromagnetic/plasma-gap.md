# Plasma between plates

`solve.plasma_gap` follows electrons and ions between two plates as they move in the field of the plates and
of their own charge: how much current a diode carries, what ions change in it, and what potential a wall
takes that a plasma touches.

| | |
|---|---|
| **Command** | `solve.plasma_gap` |
| **Step procedure** | none: it needs no mesh and no model, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | electrostatic particle-in-cell in one dimension: leapfrog, linear weighting, the field from Gauss's law |
| **Verified by** | `crates/solver/tests/plasma_gap.rs`: Child–Langmuir's current and potential, Langmuir's bipolar flow and his potential minimum before a hot cathode, the potential of a floating wall and of the plasma before it, and electrons at relativistic speed |

## Synopsis

The most current that electrons carry over 10 mm at 1 kV:

```json
[
  {"command": "solve.plasma_gap", "params": {"gap": "10 mm", "voltage": "1 kV",
    "emitters": [{"thermal_voltage": "0.05 V"}], "duration": "9.6 ns", "steps": 3000}}
]
```

`current` comes out within about 1 % of Child's law, 738 A/m², and is negative: electrons land on the right plate.

A plasma before an insulated wall: leave `voltage` out, and send out electrons and ions.

```json
[
  {"command": "solve.plasma_gap", "params": {"gap": "3 mm", "emitters": [
    {"thermal_voltage": "2 V", "current_density": "40 A/m²"},
    {"particle": "ion", "atomic_mass": 0.02, "thermal_voltage": "2 V", "current_density": "5 A/m²", "per_step": 4}],
    "duration": "240 ns", "steps": 8000, "cells": 100}}
]
```

The wall charges up to T ln(5/40) = −4.2 V, where it takes as many electrons as ions. The ions here are light
ones that arrive soon; real ones need a longer `duration`, by the root of their mass.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `gap` | positive | — | the distance between the plates |
| `voltage` | any | floating | the right plate's potential; the left one is at 0 |
| `emitters` | 1 to 8 rows | — | what the plates send out |
| `duration` | positive | — | the time to follow, from an empty gap |
| `steps` | 10 to 1 000 000 | 4000 | time steps in the run |
| `cells` | 10 to 10 000 | 200 | cells between the plates |
| `average` | above 0, to 1 | 0.5 | the last share of the run that the means are taken over |
| `history_points` | 2 to 10 000 | 100 | the most times in the reply's `history` |

An emitter:

| Field | Value | Default | Meaning |
|---|---|---|---|
| `plate` | `left` or `right` | `left` | where the particles leave |
| `particle` | `electron`, `proton` or `ion` | `electron` | an `ion` has an `atomic_mass` and a `charge_number` (1) |
| `current_density` | positive | space-charge-limited | the size of the current that leaves the plate |
| `thermal_voltage` | positive | — | the temperature as kT/e: 0.1 V is 1160 K |
| `per_step` | 1 to 1000 | 10 | macro-particles in a step |

Without a `current_density` a plate has more to give than the gap can carry, and emits what brings the field
at its surface to 0. One emitter on each plate may be so.

## Results

Means over the last `average` share of the run. Current densities have the sign of the charge that moves.

| Field | Meaning |
|---|---|
| `current` | what the right plate takes in, less what it sends out |
| `right_voltage` | the right plate's potential |
| `position`, `potential` | the potential at each grid point; `lowest` and `highest` are its ends |
| `emitters` | by emitter: `emitted`, `landed` on the `left` and `right` plate, `impact_voltage` (the mean kinetic energy that a particle lands with, over e), `density` at each grid point, and the `macro_particles` left at the end |
| `history` | `time`, `right_voltage`, `lowest`, `highest` and the mean `current` since the time before |

## Is the run fine enough?

- **`history`** has to be steady over the averaged share. The slowest particle has to cross several times.
- **`plasma_step`**: the time step in 1/ω_p. Keep it below 0.2. Above 2 the motion is unstable, and the run is refused.
- **`debye_cell`**: a cell in Debye lengths. Keep it below 1 where a plasma fills the gap: a coarser grid heats
  the plasma. It says little in a diode, whose electrons all fly one way.
- **`cells_crossed`**: the most cells a particle crossed in a step. A run in which a particle would cross more
  than a tenth of the gap in a step is refused.
- Space-charge-limited emission starts in a thin layer at the plate, so halve the cells and compare: with ions
  from the anode, 200 cells are 2.5 % low and 300 cells 0.5 %.

There are no random numbers: the same input gives the same result.

## Theory

Particles follow d(γv)/dt = qE/m, and the field ε₀ dE/dx = ρ. Each macro-particle is a sheet of charge that is
shared between the two grid points beside it and feels the field by the same shares (Birdsall and Langdon
1985). Summing the charge from the left plate gives the field but for one number, that plate's own charge; the voltage
gives it, or the charge that has landed on the floating plate (Verboncoeur et al. 1993).

Emitted particles have the speeds of a Maxwellian's flux, v = √(−2 ln u) √(kT/m), and leave evenly over the
step, both by Halton's sequences.

- **Child–Langmuir**: J = (4ε₀/9) √(2e/m) V^{3/2}/d², with φ = V (x/d)^{4/3}, for particles that start at rest.
- **Bipolar flow** (Langmuir 1929): ions from the anode raise the electrons' current to 1.865 times that.
- **A hot cathode** (Langmuir 1923) that emits more than passes has a minimum of the potential before it, at
  −T ln(J_emitted/J).
- **A floating wall** takes the potential at which the electrons that pass it balance the ions. Before it, the
  plasma's potential is where the two densities are equal (Schwager and Birdsall 1990).

## Limitations

- One dimension: no edges of the plates, and no spreading of the beam.
- No collisions, no gas to ionise, and no particles knocked out of a plate by those that land.
- Electrostatic: the beam's own magnetic field is left out, which matters at relativistic currents.
- The voltage is constant, with no circuit but an open one.
- The reply has the numbers; nothing is drawn.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/plasma_gap.rs` | `PLASMA_GAP` spec, `run` |
| `crates/solver/src/plasma_gap.rs` | `solve_plasma_gap`, `GapInput`, `GapResult` |

## References

- C. D. Child. *Discharge from hot CaO.* Phys. Rev. 32:492–511, 1911.
- I. Langmuir. *The effect of space charge and initial velocities on the potential distribution and thermionic current between parallel plane electrodes.* Phys. Rev. 21:419–435, 1923.
- I. Langmuir. *The interaction of electron and positive ion space charges in cathode sheaths.* Phys. Rev. 33:954–989, 1929.
- C. K. Birdsall, A. B. Langdon. *Plasma Physics via Computer Simulation.* McGraw-Hill, 1985.
- J. P. Verboncoeur, M. V. Alves, V. Vahedi, C. K. Birdsall. *Simultaneous potential and circuit solution for 1D bounded plasma particle simulation codes.* J. Comput. Phys. 104:321–328, 1993.
- J. W. Watrous, J. W. Luginsland, G. E. Sasser. *An improved space-charge-limited emission algorithm for use in particle-in-cell codes.* Phys. Plasmas 8:289–296, 2001.
- L. A. Schwager, C. K. Birdsall. *Collector and source sheaths of a finite ion temperature plasma.* Phys. Fluids B 2:1057–1068, 1990.
- J. H. Halton. *On the efficiency of certain quasi-random sequences of points in evaluating multi-dimensional integrals.* Numer. Math. 2:84–90, 1960.
