# Transient thermal shock of a free slab quenched symmetrically by convection

An infinite free elastic slab of thickness 2h (half-thickness h = 0.01 m, E = 200 GPa, ν = 0.3,
α = 1.2 × 10⁻⁵ K⁻¹, ρ = 8000 kg/m³, c_p = 500 J/(kg·K), k = 40 W/(m·K), thermal diffusivity
κ = k/(ρ c_p) = 10⁻⁵ m²/s, time constant τ = h²/κ = 10 s) starts at uniform temperature
T₀ = T_ref = 373.15 K (100 °C) and is quenched symmetrically on both faces x = ±h by convection
with film coefficient h_c = 8000 W/(m²·K) (Biot number Bi = h_c h / k = 2.0) into a fluid at
T∞ = 273.15 K (0 °C).

Because the slab is free to expand or contract uniformly in-plane without bending (zero net
lateral force and zero through-thickness stress σ_xx = 0), thermal stresses are zero at t = 0 and
vanish again as t → ∞ when the slab cools uniformly to T∞. A steady-state coupled analysis sees
zero stress, whereas the transient quench produces a sharp tensile thermal-shock peak on the
cooled skin and a balancing compressive peak at the midplane at intermediate Fourier number
Fo = κ t / h².

## Closed-form solution

With positive eigenvalues λ_n solving λ_n tan λ_n = Bi and Fourier coefficients
C_n = 2 sin λ_n / (λ_n + sin λ_n cos λ_n) (Carslaw & Jaeger, *Conduction of Heat in Solids*,
1959), the exact temperature and through-thickness mean temperature are

```text
T(x, t)    = T∞ + (T₀ − T∞) Σ C_n exp(−λ_n² Fo) cos(λ_n x / h)
T_mean(t)  = T∞ + (T₀ − T∞) Σ C_n exp(−λ_n² Fo) (sin λ_n / λ_n)
```

For a free plate with uniform lateral strain ε_yy = ε_zz = α (T_mean − T_ref) and σ_xx = 0
(Boley & Weiner, *Theory of Thermal Stresses*, 1960):

```text
σ_yy(x, t) = σ_zz(x, t) = [E α / (1 − ν)] (T_mean(t) − T(x, t)),   σ_vM = |σ_yy|
u_x(h, t)  = α h (T_mean(t) − T_ref)
```

At Bi = 2.0, the continuous tensile skin peak is +108.547 MPa at Fo = 0.1346 (t = 1.346 s) and
the compressive midplane peak is −52.144 MPa at Fo = 0.219 (t = 2.19 s).

## Finite-element model

The symmetric half-slab strip x ∈ [0, 0.01 m], y ∈ [0, 0.002 m], z ∈ [0, 0.002 m] is meshed with
16 × 1 × 1 `Hex20` elements (200 nodes). Symmetry planes hold u_x = 0 on x = 0, u_y = 0 on
y = 0, and u_z = 0 on z = 0; kinematic couplings on y = 0.002 m (DOF 2) and z = 0.002 m (DOF 3)
to free-translating reference points enforce uniform lateral strain with zero net lateral force,
reproducing the exact 1D free-slab kinematics with zero edge effects.

A single `coupled_temperature_displacement` step with `transient` (`end_time = 20 s`,
`increment = 0.025 s`, Crank–Nicolson `theta = 0.5`, `initial_temperature = 373.15 K`,
`output_interval = 0.5 s`, 41 frames `0..40`) is solved by `solve.static`.

## Analytical checkpoints

| Frame | Time (s) | Fo | T_skin (K) | T_core (K) | σ_yy skin (MPa) | σ_yy core (MPa) | u_x(h) (μm) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | 0.00 | 373.1500 | 373.1500 | 0.0000 | 0.0000 | 0.0000 |
| 3 | 1.5 | 0.15 | 322.9437 | 368.9618 | +108.3547 | −49.4218 | −2.2323 |
| 4 | 2.0 | 0.20 | 318.9138 | 364.9392 | +105.8210 | −51.9805 | −2.8046 |
| 40 | 20.0 | 2.00 | 278.6442 | 284.7390 | +13.6503 | −7.2464 | −10.8629 |

Nodal temperatures and the skin contraction match the series to ~10⁻⁶ relative. Nodal stresses
extrapolated from 3 × 3 × 3 Gauss points via linear corner least squares carry an O(Δx²) spatial
extrapolation error of ~9 × 10⁻⁴ (skin) and ~1.7 × 10⁻³ (midplane) on 16 `Hex20` elements, well
within the 2 × 10⁻³ and 3 × 10⁻³ tolerances.

## References

- H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 1959.
- B. A. Boley and J. H. Weiner, *Theory of Thermal Stresses*, 1960.
