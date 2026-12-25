# Natural frequencies of an axially preloaded simply supported beam

A simply supported square slender beam, full span L = 100, cross-section 1 × 1 (L/h = 100),
E = 1000, ν = 0, ρ = 1, modelled as its half [0, 50] × [0, 1] × [0, 1] with a symmetry plane at
midspan x = 50 (20 × 1 × 1 hex20 elements, consistent mass). The pinned end x = 0 holds u_y =
u_z = 0 and leaves u_x free, so the end face rotates without moment restraint and pulls uniformly
under an axial end traction without Poisson stress (ν = 0).

For a uniform simply supported Euler–Bernoulli beam under a constant conservative axial force T
(positive in tension, negative in compression), the natural frequencies are
(Timoshenko, Young & Weaver 1974; Blevins 1979):

```text
f_n = (1 / 2π) √( (E I / ρ A) (n π / L)⁴ + (T / ρ A) (n π / L)² )
```

The symmetry plane at midspan selects the odd bending modes (n = 1, 3, …), each occurring as a
degenerate y/z pair on the square section (modes 1–2 for n = 1, modes 3–4 for n = 3).

- **Tension (T = 0.8 ≈ 9.73 P_e, where P_e = π² E I / L² ≈ 0.082247):** strongly
  stress-stiffened (f_1 rises by 3.28× over the unloaded beam's 0.0014339 Hz) while axial strain
  stays small (ε = T / E A = 8 × 10⁻⁴), so both the linear preload (`static`, K + K_σ) and the
  total Lagrangian nonlinear preload (`nonlinear_static` with `nonlinear_geometry: true`, K_T)
  agree with closed-form theory on n = 1 and n = 3.
- **Compression (T = −0.04 ≈ −0.486 P_e):** stress-softened (f_1 drops to 0.717× of the unloaded
  frequency) under a linear static preload.
