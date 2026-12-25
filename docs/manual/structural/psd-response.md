# PSD response

`results.psd_response` gives the spectrum of a node's acceleration over frequency when the supports of
a structure shake at random, as on a shaker table or in a launch. It shows which modes carry the
response, and is the input spectrum for equipment mounted at that node.

| | |
|---|---|
| **Command** | `results.psd_response`, after `solve.frequency` |
| **Step procedure** | `"frequency"` |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Modal superposition of the transfer functions (Crandall & Mark 1963; Clough & Penzien 1993) |
| **Verified by** | `crates/engine/src/cmd/psd_response.rs`, oracle `sdof-psd-response` |

## Synopsis

```json
{"command": "results.psd_response", "params": {"step": "Modes", "node": 120, "direction": [0, 0, 1],
  "damping": 0.02, "psd": [[20, "0.01 G²/Hz"], [80, "0.04 G²/Hz"], [350, "0.04 G²/Hz"], [2000, "0.007 G²/Hz"]]}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the frequency step shown, else the first solved one, current results first | the solved frequency step |
| `node` | node label | required | the node |
| `direction` | [x, y, z] | required | the direction of the base motion; only its direction counts |
| `psd` | `[frequency, spectral density]` pairs | required | the base's one-sided acceleration PSD, ascending in frequency |
| `damping` | between 0 and 1 | required, or `modal_damping` | the modes' critical damping ratio ζ |
| `modal_damping` | list | – | a ratio for each mode |
| `interpolation` | `log_log`, `linear` | `log_log` | between the PSD's points |
| `max_modes` | 1 to 10 000 | all | the most modes to superpose, from the first |

## Output

| Reply | Meaning |
|---|---|
| `frequencies` | the PSD's points and more, closer together about each mode; at most 2000, the modes' own and the peak's among them |
| `base`, `x`, `y`, `z` | the PSDs of the base and of the node along each axis at those frequencies |
| `rms`, `base_rms` | their root mean squares over the PSD's frequencies |
| `peak` | the largest value of the node's three spectra, its axis and its frequency |

The acceleration is absolute: the base's and the structure's relative to it. A held node has the
base's spectrum. `solve.psd` gives the root mean square displacements and stresses of the same motion.

## Theory

With e the direction of the motion, φ the mode shapes and Γ the participation factors along e, the
transfer function from the base's acceleration to the node's along axis d is

```text
H_d(f) = e_d + ω² Σᵢ φᵢd Γᵢ / (ωᵢ² − ω² + 2 i ζᵢ ωᵢ ω),   ω = 2πf
S_d(f) = |H_d(f)|² S_base(f)
```

The root mean square is the square root of the integral of S_d, by 8-point Gauss–Legendre on intervals
refined about each mode. More modes than 16 384 intervals hold are refused: lower `max_modes`.

## Verification

| Case | Reference | Accepted | Test |
|---|---|---|---|
| One oscillator, flat PSD: the spectrum at every frequency | its transmissibility squared, (1 + 4ζ²r²)/((1 − r²)² + 4ζ²r²) | 10⁻⁶ | `an_oscillator_transmits_its_base_motion` |
| The same: the mean square acceleration | π f S₀ (1 + 4ζ²)/(4ζ) | 10⁻⁴ | `an_oscillator_transmits_its_base_motion` |
| The same through the commands: root mean square and the spectrum at the resonance | the same closed forms | 10⁻³ | oracle `sdof-psd-response` |
| An oblique motion: the free and the held axis | half of the PSD along each | 10⁻⁹ | `an_oblique_motion_splits_between_the_axes` |

## Limitations

- One direction a call. The PSDs of independent motions along several directions add.
- The modes left out are taken to move with the base: solve for modes well above the PSD's frequencies.
- One node a call, and accelerations only.

## References

- R. W. Clough, J. Penzien. *Dynamics of Structures*, 2nd ed. McGraw-Hill, 1993.
- S. H. Crandall, W. D. Mark. *Random Vibration in Mechanical Systems.* Academic Press, 1963.
