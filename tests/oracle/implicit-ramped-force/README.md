# Oscillator under a force ramped up and held (implicit dynamics)

One node with a point mass m = 4 on a spring k = 400, free along X, so ω₀ = √(k/m) = 10 rad/s. A
force F₀ = 1 follows a tabular amplitude: it rises linearly from 0 over t_r = 0.4 s and then stays.
From rest, the closed-form response after the ramp (Chopra, *Dynamics of Structures*, §4.5) is

    u(t) = (F₀/k) [1 − (sin ω₀t − sin ω₀(t − t_r)) / (ω₀ t_r)]
    v(t) = −(F₀/(k t_r)) (cos ω₀t − cos ω₀(t − t_r))

so at t = 0.6 s u = 0.0032429455781 and v = -0.0086019820200.

Two steps integrate 0 ≤ t ≤ 0.6 s in increments of h = 0.0001 s, one by Newmark's average
acceleration and one by the generalised-α method with ρ∞ = 0.8, which takes the load at
tₙ₊₁ − α_f h (Chung & Hulbert 1993): a load taken at the wrong time would be a first-order error.
The tolerance of 10⁻⁶ follows from the methods' second-order error. Their recurrences for this
one oscillator, worked out apart from the solver, differ from the closed form by

| Method | Quantity | h = 0.001 s | h = 0.0001 s |
|---|---|---|---|
| Newmark's average acceleration | u(0.6) | 1.1 × 10⁻⁵ | 1.1 × 10⁻⁷ |
| Newmark's average acceleration | v(0.6) | 2.1 × 10⁻⁵ | 2.1 × 10⁻⁷ |
| generalised-α with ρ∞ = 0.8 | u(0.6) | 1.1 × 10⁻⁵ | 1.1 × 10⁻⁷ |
| generalised-α with ρ∞ = 0.8 | v(0.6) | 2.3 × 10⁻⁵ | 2.3 × 10⁻⁷ |

relative: a tenth of the increment gives a hundredth of the error.
