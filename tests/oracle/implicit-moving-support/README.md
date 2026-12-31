# Damped oscillator on a support that moves harmonically (implicit dynamics)

A point mass m = 4 on a spring k = 400 and a dashpot c = 8, both to a second node, the support, which a boundary
condition moves by u_g = G sin Ωt, G = 0.02 and Ω = 6 rad/s, from t = 0 (the displacement 0.02 with a periodic
amplitude). The mass starts from rest. ω₀ = √(k/m) = 10 rad/s, ζ = c/(2√(km)) = 0.1 and ω_d = ω₀ √(1 − ζ²). In
absolute displacements

    m ü + c (u̇ − u̇_g) + k (u − u_g) = 0,

whose steady state is Im(U e^(iΩt)), U = G (k + icΩ)/(k − mΩ² + icΩ) (Chopra, *Dynamics of Structures*, §3.6). The free
vibration that starts it from rest is e^(−ζω₀t) (A cos ω_d t + B sin ω_d t) with A = −Im U and
B = (ζω₀ A − Ω Re U)/ω_d, so

| t (s) | u(t) closed form | v(t) closed form |
|---|---|---|
| 0.2 | 0.0135853573928 | 0.1388284823217 |
| 0.6 | −0.0076549929687 | −0.2678787168945 |

The support's velocity reaches the mass through the dashpot at once, so the case checks the start (the motion is under
way at t = 0⁺), the motion's displacement and its velocity in the equations of the free degree of freedom, and both
integrators' weights on them.

The tolerance of 10⁻⁶ follows from the second-order error of the methods and of the central differences that give the
motion's velocity. The recurrence for this one oscillator, worked out apart from the solver, differs from the closed
form at h = 0.0001 s by

| method | quantity | relative difference |
|---|---|---|
| Newmark's average acceleration | u(0.2) | 1.3 × 10⁻⁷ |
| Newmark's average acceleration | v(0.2) | 8.3 × 10⁻⁸ |
| Newmark's average acceleration | u(0.6) | 7.5 × 10⁻⁷ |
| Newmark's average acceleration | v(0.6) | 5.8 × 10⁻⁸ |
| generalised-α, ρ∞ = 0.8 | u(0.2) | 1.4 × 10⁻⁷ |
| generalised-α, ρ∞ = 0.8 | v(0.2) | 9.0 × 10⁻⁸ |
| generalised-α, ρ∞ = 0.8 | u(0.6) | 7.9 × 10⁻⁷ |
| generalised-α, ρ∞ = 0.8 | v(0.6) | 5.9 × 10⁻⁸ |
