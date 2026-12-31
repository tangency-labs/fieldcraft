# NAFEMS R0016 Test 13H: thin plate under a harmonic pressure

Our model of the published problem: a square plate, 10 m × 10 m × 0.05 m, simply supported on all
edges, E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³, under a uniform pressure of 100 N/m² that varies as
sin ωt. A quarter is meshed with 8 × 8 `quad4` shells and two symmetry planes. The published Rayleigh
damping (α = 0.299 s⁻¹, β = 1.339 × 10⁻³ s) is 2 % at the first frequency. A direct sweep from 2.327 to
2.427 Hz in steps of 0.001 Hz gives the peak at the centre.

| | Amplitude (mm) | at (Hz) |
|---|---:|---:|
| 4 × 4 | 45.012 | 2.417 |
| 8 × 8 (this case) | 45.328 | 2.386 |
| 16 × 16 | 45.403 | 2.378 |
| Exact thin plate (Navier's series) | 45.421 | 2.376 |
| NAFEMS | 45.42 | 2.377 |

The published peak bending stress is not checked: a harmonic step gives no stresses.

```sh
cargo xtask oracle --case nafems-test-13h
```
