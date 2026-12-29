# Piezoelectric response

`solve.piezoelectric_response` finds how a structure with poled ceramic vibrates at each frequency of
a harmonic step, and what its electrodes show: the **impedance** and resonances of a transducer, its
stroke at speed, or the voltage of a shaken sensor. [Piezoelectric statics](piezoelectric.md)
describes the ceramic, its constants and its electrodes, and is the limit of slow vibration.

| | |
|---|---|
| **Command** | `solve.piezoelectric_response` (takes a `harmonic` step's sweep, loads, boundary conditions and damping; stores nothing) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Linear piezoelectricity (IEEE Std 176-1987) with inertia and losses; one complex symmetric LDLᵀ factorization per frequency |
| **Verified by** | `crates/solver/tests/piezo_response.rs`: the impedance of bars with the field across and along them, through resonance, with structural and dielectric losses; a clamped bar as a lossy capacitor; slow vibration against statics |

## Synopsis

The impedance of a plate from 10 kHz to 2 MHz, 1 V across its thickness:

```json
[
  {"command": "model.step.create", "params": {"name": "Sweep",
    "procedure": {"type": "harmonic", "start_hz": "10 kHz", "stop_hz": "2 MHz", "points": 200,
      "damping": {"structural": 0.01}},
    "boundary_conditions": ["base"]}},
  {"command": "solve.piezoelectric_response", "params": {"step": "Sweep",
    "regions": [{"set": "Plate", "poling": [0, 0, 1], "d31": -170e-12, "d33": 370e-12, "d15": 580e-12,
      "permittivity_across": 1700, "permittivity_along": 1800}],
    "electrodes": [{"set": "Bottom", "voltage": 0}, {"set": "Top", "voltage": 1}],
    "dielectric_loss": 0.02}}
]
```

The ceramic's material needs a density.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a harmonic step | the only one | the sweep, supports, loads with their phases, and damping ([Harmonic response](harmonic.md#the-step)) |
| `regions` | up to 200 rows | — | the parts of poled ceramic, as for [`solve.piezoelectric`](piezoelectric.md#parameters) |
| `electrodes` | up to 200 rows | — | the conductors, as for `solve.piezoelectric`: `voltage` or `charge` is an amplitude, at phase 0 |
| `dielectric_loss` | at least 0 | 0 | the ceramic's tan δ |
| `nodes` | up to 1000 labels | none | nodes whose displacement and potential to reply |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.harmonic` |

An electrode with nothing connected has the charge 0. A step without loads is driven by its electrodes
alone.

## Theory

Every quantity is the real part of its complex amplitude times e^{iωt}. The static equations gain the
structure's inertia and damping, and the permittivity a loss:

```text
(K(1 + iη) + iω(αM + βK + C_d) − ω²M) u + C φ = F
Cᵀ u − P(1 − i tan δ) φ = −q
```

An electrode draws the current I = iωq from its source, and its impedance is Z = V/I. In a device of
two electrodes, |Z| is smallest near a **resonance** and largest near the **antiresonance** above it. The
further apart the two are, the stronger the coupling: k² = 1 − (f_r/f_a)² is the effective coupling
factor of that mode. This reads the device's own resonances only when nothing else drives it: a
mechanical load, or a voltage or charge on a third electrode, adds its own current to I, and |Z| then
changes with that load.

The step's structural loss η acts on the stiffness at constant field and tan δ on the permittivity at
constant strain. A data sheet's mechanical quality factor Q gives η = 1/Q. A third loss, of the
piezoelectric constants themselves, is left out.

## Output

| Key | Meaning |
|---|---|
| `response[].frequency` | in the display unit for frequency (the reply's `units`) |
| `response[].electrodes` | per electrode, the `amplitude` and `phase` of its `voltage` (V), `charge` (C), `current` (A) and `impedance` (Ω; null unless its voltage is given and not 0) |
| `response[].power` | the mean power the electrodes and the loads put in, which the losses take |
| `response[].displacement` | the `node` of the largest displacement amplitude, and the amplitude |
| `response[].nodes` | per asked node, the `amplitude` and `phase` of its `displacement` along X, Y and Z and of its `potential` (V; null outside the ceramic) |
| `extremes` | per electrode with an impedance, the sweep's frequencies of the smallest (`resonance`) and largest (`antiresonance`) one, and its size. They are the extremes of the sweep's points, not detected modes: a sweep without a resonance has them too, so check that \|Z\| turns there before taking a coupling from them |

Phases are in degrees from the time reference, where an electrode's voltage amplitude is at 0 degrees
(a negative voltage shows at 180 degrees), not relative to each electrode's own voltage. As in statics, charges, currents and
impedances are those of the whole circle in an axisymmetric model, and of the section's thickness in
plane strain. A model cut by symmetry planes has the current of its part.

`extremes` are frequencies of the sweep, no finer than its steps, and over a sweep of several
resonances they are the most marked ones: sweep again round the one of interest.

## Limits

- Those of [piezoelectric statics](piezoelectric.md#limits), but for the last.
- Sweeps only: the resonances are read from the impedance, not found as modes.
- No fluid around the device. A transducer in water is loaded by it.
- Boundary conditions hold at zero: a sensor is shaken by loads, not by its base.
- The mesh must follow the shortest wave in the device. Use quadratic elements, and refine until the
  impedance settles: a sharp resonance shows an error of the mesh most.

## References

- ANSI/IEEE Std 176-1987, *IEEE Standard on Piezoelectricity*.
- H. Allik, T. J. R. Hughes, "Finite element method for piezoelectric vibration", *Int. J. Numer.
  Meth. Engng* 2:151–157, 1970.
