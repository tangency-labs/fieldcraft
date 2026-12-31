# NAFEMS R0016 Test 5H: deep beam under a harmonic load

The beam of `nafems-test-5t` (10 m long, 2 m × 2 m, simply supported, E = 200 GPa, ν = 0.3,
ρ = 8000 kg/m³) in ten `beam3` Timoshenko elements, under a uniform load of 1 MN/m that varies as
sin ωt. A direct sweep from 40 to 45 Hz in steps of 0.05 Hz with the published Rayleigh damping
(α = 5.36 s⁻¹, β = 7.46 × 10⁻⁵ s: 2 % at the first frequency) gives the peak response at mid-span.

At resonance the amplitude is set by the damping alone, so the case tests the mass- and
stiffness-proportional terms of `solve.harmonic`.

| | Amplitude (mm) | at (Hz) |
|---|---:|---:|
| FieldCraft, sweep | 13.488 | 42.65 |
| Exact damped Timoshenko beam (Navier series), at the same frequency | 13.487 | 42.65 |
| the same, at its own peak | 13.492 | 42.628 |
| NAFEMS | 13.45 | 42.65 |

The published peak bending stress (241.9 MPa) is not checked: a harmonic step gives no stresses.

```sh
cargo xtask oracle --case nafems-test-5h
```
