# Response spectrum

`solve.spectrum` gives the peak response of a structure to an earthquake or a shock at its supports,
described by the response spectrum of the motion. It combines the modes of a solved frequency step,
so it needs no time history and no second solve.

| | |
|---|---|
| **Command** | `solve.spectrum`, after `solve.frequency` |
| **Step procedure** | `"frequency"` |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Modal combination by CQC (Wilson, Der Kiureghian & Bayo 1981) or SRSS |
| **Verified by** | `crates/solver/tests/modal_participation.rs`, `crates/solver/src/spectrum.rs`, `crates/engine/src/cmd/spectrum.rs`, oracle `shear-building-spectrum` |

## Synopsis

```json
[
  {"command": "model.step.create", "params": {"name": "Modes",
    "procedure": {"type": "frequency", "modes": 20}, "boundary_conditions": ["base"]}},
  {"command": "solve.frequency", "params": {"step": "Modes"}},
  {"command": "solve.spectrum", "params": {"step": "Modes", "direction": [1, 0, 0], "damping": 0.05,
    "spectrum": [[1, "0.4 G"], [2.5, "1 G"], [10, "1 G"], [33, "0.4 G"]], "nodes": [120]}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the frequency step shown, else the first solved one, current results first | the solved frequency step |
| `direction` | [x, y, z] | required | the direction of the base motion; only its direction counts |
| `spectrum` | `[frequency, acceleration]` pairs | required | 2 to 10 000 points, ascending in frequency |
| `damping` | between 0 and 1 | required, or `modal_damping` | the modes' critical damping ratio ζ |
| `modal_damping` | list | – | a ratio for each mode |
| `combination` | `cqc`, `srss` | `cqc` | how the modes' peaks combine |
| `interpolation` | `log_log`, `linear` | `log_log` | between the spectrum's points |
| `max_modes` | 1 to 10 000 | all | the most modes to combine, from the first |
| `nodes` | node labels | none | nodes to report |
| `max_result_values` | 1 to 50 000 000 | 50 000 000 | cap on the modal stresses held: modes × surfaces × nodes × 6 |

The spectrum is the one for the structure's damping: `damping` does not scale it, it only sets the
correlation of the modes in CQC. A mode outside the spectrum's frequencies takes its first or last
value, with a warning. Accelerations without a unit are in the model's display units, mm/s² in the
default system, where 0.4 is far less than 0.4 G: the reply asks about a spectrum whose largest value
is below 0.015 m/s², the weakest vibration half of all people can feel (ISO 2631-1:1997, Annex C.3).

## Output

| Reply | Meaning |
|---|---|
| `max_displacement`, `max_von_mises` | the largest values and their nodes |
| `base_force` | the force between the structure and its base along the direction |
| `mass_fraction` | the part of the model's mass along the direction that the modes move |
| `modes` | per mode its frequency, spectral acceleration, effective mass and base force |
| `nodes` | per node its displacement components and their resultant, its stress components and its von Mises stress |

Displacements are relative to the base. All combined values are peaks without a sign, and the
components of one node do not peak together: do not compute a principal stress from them.

With less than 90 % of the mass (the fraction EN 1998-1:2004, §4.3.3.3.1, asks for) the reply warns:
solve the frequency step for more modes.

## Theory

A mode with circular frequency ω, mass-normalized shape φ and participation factor Γ along the
direction is an oscillator on the moving base. Its peak displacement is φ Γ S_a/ω², with S_a the
spectrum at its frequency; its stresses are those of that displacement, and its base force is Γ² S_a
(Chopra 2017, §13.7–13.8). The modes' peaks r_i, with their signs, combine as

```text
r = √( Σᵢ Σⱼ ρᵢⱼ rᵢ rⱼ )
```

**CQC** takes for ρ_ij the correlation of the two modes under white noise. With q = ω_j/ω_i,

```text
ρᵢⱼ = 8 √(ζᵢ ζⱼ) (ζᵢ + q ζⱼ) q^(3/2) / ( (1 − q²)² + 4 ζᵢ ζⱼ q (1 + q²) + 4 (ζᵢ² + ζⱼ²) q² )
```

**SRSS** takes ρ_ij = 0 for two different modes. It is right when the frequencies are well apart. Close
modes, as of a building with torsion or a symmetric part, need CQC.

The von Mises stress combines in the same way: its square is a quadratic form of the modal stresses
(Segalman et al. 2000), so one mode alone gives that mode's von Mises stress. This extends CQC's
assumption, that every response peaks at the same multiple of its root mean square, to the von Mises
stress.

## Verification

| Case | Reference | Accepted | Test |
|---|---|---|---|
| Two-storey shear building, flat spectrum: floor displacements and base shear by SRSS and CQC | closed form of its two modes | 10⁻⁸ | `a_shear_building_answers_a_flat_spectrum_as_its_closed_form` |
| Bar with a tip mass, spectrum on a log–log line: axial and von Mises stress | E S_a/(ω² L) | 10⁻³ | `a_tip_mass_bar_takes_the_spectrum_as_a_static_strain` |
| CQC's correlation | the closed-form covariance of two modes under white noise (Crandall & Mark 1963) | 10⁻¹³ | `the_correlation_is_that_of_white_noise` |
| The same building through the commands | the same closed form | 10⁻⁶ | oracle `shear-building-spectrum` |
| A spectrum typed without its unit in a millimetre model | a warning below 0.015 m/s² | – | `a_spectrum_without_its_unit_is_questioned` |
| One oscillator, spectrum in m/s² and in G | S_a m/k and m S_a | 10⁻⁹ | `an_oscillator_peaks_at_its_spectral_displacement` |

## Limitations

- One direction a call. Peaks of several directions, taken as independent, combine by the square root
  of the sum of the squares of their results.
- The modes left out add nothing: there is no correction for the missing mass.
- A model with beam elements gives displacements and the base force, without stresses.
- The peaks are replied, not stored: they have no contours.

## References

- A. Der Kiureghian. *A response spectrum method for random vibration analysis of MDF systems.*
  Earthquake Engineering & Structural Dynamics 9(5):419–435, 1981.
- A. K. Chopra. *Dynamics of Structures*, 5th ed. Pearson, 2017.
- D. J. Segalman, C. W. Fulcher, G. M. Reese, R. V. Field. *An efficient method for calculating RMS
  von Mises stress in a random vibration environment.* Journal of Sound and Vibration 230(2):393–410, 2000.
- E. L. Wilson, A. Der Kiureghian, E. P. Bayo. *A replacement for the SRSS method in seismic analysis.*
  Earthquake Engineering & Structural Dynamics 9(2):187–192, 1981.
- ISO 2631-1:1997. *Mechanical vibration and shock. Evaluation of human exposure to whole-body
  vibration. Part 1: General requirements.* Annex C.3.
- S. H. Crandall, W. D. Mark. *Random Vibration in Mechanical Systems.* Academic Press, 1963.
