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

relative: a tenth of the increment gives a hundredth of the error. These quantities check the second order alone: at
so small an increment every second-order method, Newmark's included, meets the closed form as well.

A second step, `Coarse`, takes the same half second in five increments of h = 0.1 s, so that ω₀h = 1 and the answer is
the method's own and depends on ρ∞. Its reference is the paper's recurrence for the oscillator, from
a₀ = F₀/m and

    m [(1 − α_m) aₙ₊₁ + α_m aₙ] + c [(1 − α_f) vₙ₊₁ + α_f vₙ] + k [(1 − α_f) uₙ₊₁ + α_f uₙ] = F₀

with Newmark's uₙ₊₁ and vₙ₊₁ for γ = ½ − α_m + α_f and β = (1 − α_m + α_f)²/4, evaluated in exact fractions:

| ρ∞ | u(0.50) | v(0.50) |
|---|---|---|
| 0.8 (this case) | 0.0113843408310243 | −0.0670051355306941 |
| 0.79 | 0.0113982181978346 | −0.0669876107630103 |
| 1 (average acceleration, Newmark) | 0.0112590108779714 | −0.0670516576628450 |

The tolerance of 10⁻¹⁰ is for the rounding of the five increments, and is far below what a change of ρ∞ by 0.01
makes (10⁻³ in u). The energy balance is not a
quantity here: for ρ∞ < 1 the method dissipates energy.
