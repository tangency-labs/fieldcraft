# Damped oscillator under a step force by the generalised-α method (implicit dynamics)

The model of `implicit-damped-oscillator`: one node on a spring k = 100, a dashpot c = 2 and a point
mass m = 1, free along X, under a step force F₀ = 1 from rest. ω₀ = √(k/m) = 10 rad/s,
ζ = c/(2√(km)) = 0.1 and ω_d = ω₀ √(1 − ζ²) = √99 rad/s. The closed-form step response (Chopra,
*Dynamics of Structures*, §4.3) is

    u(t) = (F₀/k) [1 − e^{−ζω₀t} (cos ω_d t + ζ/√(1 − ζ²) sin ω_d t)]
    v(t) = (F₀/(m ω_d)) e^{−ζω₀t} sin ω_d t

| t (s) | u(t) closed form | v(t) closed form |
|---|---|---|
| 0.25 | 0.0157041568868090 | 0.0476259792838652 |
| 0.50 | 0.0090144933238141 | −0.0588696793501105 |

The step takes the generalised-α method (Chung & Hulbert 1993) with spectral radius ρ∞ = 0.8 at
ωh → ∞, so α_m = 1/3 and α_f = 4/9, in 5000 increments of h = 0.0001 s. The tolerance of 10⁻⁶
follows from the method's second-order error. The paper's recurrence for this one oscillator,
worked out apart from the solver, differs from the closed form by

| h (s) | u(0.25) | v(0.25) | u(0.50) | v(0.50) |
|---|---|---|---|---|
| 0.001 | 4.8 × 10⁻⁶ | 3.4 × 10⁻⁵ | 2.7 × 10⁻⁵ | 2.4 × 10⁻⁵ |
| 0.0001 | 4.8 × 10⁻⁸ | 3.4 × 10⁻⁷ | 2.7 × 10⁻⁷ | 2.4 × 10⁻⁷ |

relative: a tenth of the increment gives a hundredth of the error. The energy balance is not a
quantity here: for ρ∞ < 1 the method dissipates energy.
