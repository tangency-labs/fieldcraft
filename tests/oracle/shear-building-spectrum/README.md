# Two-storey shear building under a flat response spectrum (solve.spectrum)

Two floors of mass m = 4 kg on storeys of stiffness k = 90 kN/m, damped at ζ = 5 %, on a base that shakes sideways with
the flat spectrum S_a = 3 m/s². The modes have ω² = (3 ∓ √5)/2 · k/m and floors that move in the ratios 1 : φ and
1 : −1/φ, φ = (1 + √5)/2. With g that ratio, a mode's peaks are Γ φ S_a/ω² = (1 + g)/(1 + g²) · S_a/ω² at the first floor,
g times it at the second, and the base shear m (1 + g)²/(1 + g²) S_a. SRSS takes the root of the sum of their squares;
CQC adds 2 ρ r₁ r₂ with ρ = 8 ζ² (1 + q) q^(3/2)/((1 − q²)² + 4 ζ² q (1 + q)²), q = ω₂/ω₁.

## Running it

```sh
cargo xtask oracle --case shear-building-spectrum
cargo xtask oracle --bless shear-building-spectrum   # only after the case passes
```
