# Cantilever base-excited harmonic transmissibility and per-mode damping

Uniform Euler–Bernoulli steel cantilever beam (`L = 1.0 m`, rectangular section `b = 0.04 m`,
`h = 0.02 m`, `E = 200 GPa`, `ν = 0.3`, `ρ = 7850 kg/m³`, total mass `M = 6.28 kg`) clamped at
`x = 0`, constrained to planar `x–z` bending (`Uz`, `Ry` free), and meshed with 32 `beam2`
elements using `"beam_theory": "euler_bernoulli"` (64 free DOFs).

The first two continuum Euler–Bernoulli natural frequencies are
`f₁ = (β₁ L)² √(EI / (ρAL⁴)) / (2π) = 16.3076141094 Hz` (`β₁ L = 1.8751040687`) and
`f₂ = (β₂ L)² √(EI / (ρAL⁴)) / (2π) = 102.1980731289 Hz` (`β₂ L = 4.6940911330`).

Two modal harmonic base-excitation steps run on the same mesh with 12 extracted modes (capturing
`96.624 %` of the total Z translational mass, above the 90 % truncation warning threshold):

1. **`Transmissibility` (base displacement, `output: "total"`, structural damping `η = 0.04`).**
   Prescribes unit uniform base displacement `u_b = 1 m` along Z at `0.5 f₁`, `f₁`, and `1.5 f₁`.
   In closed form, the damped Euler–Bernoulli PDE `E(1 + iη) I w'''' − ρ A ω² w = 0` with
   `w(0) = u_b`, `w'(0) = 0`, `w''(L) = w'''(L) = 0` has the exact tip transmissibility
   (Snowdon, *Vibration and Shock in Damped Mechanical Systems*, Wiley 1968):

   ```text
   T(ω) = U_total(L) / u_b = (cos(kL) + cosh(kL)) / (1 + cos(kL) cosh(kL)),
   k⁴ = ρ A ω² / (E(1 + iη) I).
   ```

   Also checks that the clamped base node (`node 1`) reports `|U_total(0)| = 1.0` in
   `output: "total"`.

2. **`PerModeDamping` (base acceleration, `output: "relative"`, `modal_damping: [0.02, 0.05, ...]`).**
   Prescribes unit uniform base acceleration `a_b = 1 m/s²` along Z at `f₁` (`ζ₁ = 0.02`) and
   `f₂` (`ζ₂ = 0.05`). The exact continuum modal superposition response at the tip is
   (Chopra, *Dynamics of Structures*, 5th ed., Pearson 2017; Craig & Kurdila,
   *Fundamentals of Structural Dynamics*, 2nd ed., Wiley 2006):

   ```text
   U_rel(L, ω) = Σ_{r=1}^∞ (−a_b c_r) / (ω_r² − ω² + 2 i ζ_r ω_r ω),
   c_r = Γ_r φ_r(L) = 4 (−1)^{r+1} σ_r / (β_r L),
   σ_r = (sinh(β_r L) − sin(β_r L)) / (cosh(β_r L) + cos(β_r L)).
   ```

## Mesh and modal refinement

| `beam2` elements | Modes | Captured Z mass | `|T(0.5 f₁)|` err | `|T(f₁)|` err | `arg T(f₁)` err (rad) | `|T(1.5 f₁)|` err | `|U_rel(f₁)|` err | `|U_rel(f₂)|` err | `arg U_rel(f₂)` err (rad) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 8 | 94.94 % | 4.13e-7 | 1.59e-7 | 6.47e-6 | 3.49e-6 | 1.27e-7 | 2.45e-5 | 1.09e-4 |
| 16 | 12 | 96.62 % | 8.10e-8 | 1.63e-7 | 6.52e-6 | 1.07e-6 | 1.27e-7 | 2.28e-5 | 9.98e-5 |
| 32 | 8 | 94.94 % | 3.86e-7 | 6.84e-9 | 3.16e-7 | 2.84e-6 | 8.63e-9 | 3.28e-6 | 1.64e-5 |
| **32** | **12** | **96.62 %** | **5.34e-8** | **1.02e-8** | **3.68e-7** | **4.21e-7** | **8.63e-9** | **1.67e-6** | **7.57e-6** |
| 64 | 12 | 96.63 % | 4.92e-8 | 2.62e-9 | 1.50e-7 | 3.74e-7 | 3.93e-9 | 3.36e-7 | 1.76e-6 |
| 64 | 16 | 97.47 % | 9.57e-9 | 3.02e-9 | 1.44e-7 | 8.57e-8 | 3.93e-9 | 1.46e-7 | 7.01e-7 |
