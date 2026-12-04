# Damped oscillator under a step force (implicit dynamics)

One node on a spring k = 100, a dashpot c = 2 and a point mass m = 1, free along X (the other two
directions held), under a step force F₀ = 1 applied from t = 0⁺. The natural frequency is
ω₀ = √(k/m) = 10 rad/s and the damping ratio is ζ = c/(2√(km)) = 0.1, so the damped angular
frequency is ω_d = ω₀ √(1 − ζ²) = √99 rad/s.

From rest (u₀ = 0, v₀ = 0), the closed-form step response (Chopra, *Dynamics of Structures*, §4.3)
is

    u(t) = (F₀/k) [1 − e^{−ζω₀t} (cos ω_d t + ζ/√(1 − ζ²) sin ω_d t)]
    v(t) = (F₀/(m ω_d)) e^{−ζω₀t} sin ω_d t

| t (s) | u(t) closed form | v(t) closed form |
|---|---|---|
| 0.25 | 0.0157041568868090 | 0.0476259792838652 |
| 0.50 | 0.0090144933238141 | −0.0588696793501105 |

The implicit dynamic step integrates 0 ≤ t ≤ 0.5 s in 5000 constant increments of h = 0.0001 s by
Newmark's average acceleration method (α = 0, β = ¼, γ = ½), writing frames at t = 0, 0.25 and
0.50 s. At t = 0.25 s and t = 0.50 s the second-order integration matches the closed form within
3.3 × 10⁻⁷ relative, and the trapezoidal energy identity
(kinetic + internal + dissipated − external = 0) holds to round-off.
