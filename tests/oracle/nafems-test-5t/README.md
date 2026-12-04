# NAFEMS R0016 Test 5T: deep beam under a step load

A simply supported deep beam (`L = 10 m`, `2 m × 2 m` square cross-section, `L/h = 5`, `E = 200 GPa`, `ν = 0.3`, `ρ = 8000 kg/m³`) is modelled with ten quadratic `beam3` Timoshenko elements under a suddenly applied uniform load of `1 MN/m` (`body_force = -250 kN/m³` over `A = 4 m²`).

Rayleigh damping targets `ζ = 0.02` at the fundamental frequency `f₁ = 42.65 Hz` (`α = 5.36 s⁻¹`, `β = 7.46 × 10⁻⁵ s`). Newmark's average acceleration (`α = 0`, `h = 10⁻⁴ s`) marches to `t = 0.0117 s` (the first half-period peak) and checks the fundamental frequency, the published NAFEMS R0016 Test 5T peak deflection (`−1.043 mm`), and the trapezoidal energy balance.

```sh
cargo xtask oracle --case nafems-test-5t
```
