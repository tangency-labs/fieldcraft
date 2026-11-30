# Damped oscillator under a harmonic force (steady state)

One node on a spring k = 100, a dashpot c = 2 and a point mass m = 1, free along X (the other two
directions held), under a force F₀ = 1 cos ωt. The harmonic step sweeps three frequencies,
ω = 5, 10 and 15 rad/s (f = ω/2π, three evenly spaced points from 5/2π to 15/2π Hz), below, at and
above the natural frequency ω₀ = √(k/m) = 10 rad/s (ζ = c/(2√(km)) = 0.1).

The closed form is X = F₀/(k − mω² + icω): the amplitude |X| = F₀/√((k − mω²)² + (cω)²), and the
response lags the force by φ = atan2(cω, k − mω²).

| ω | k − mω² | cω | \|X\| | φ (rad) |
|---|---|---|---|---|
| 5 | 75 | 10 | 1/√5725 = 0.0132164 | atan2(10, 75) = 0.132552 |
| 10 | 0 | 20 | 1/20 = 0.05 | π/2 = 1.570796 |
| 15 | −125 | 30 | 1/√16525 = 0.00777910 | π − atan(30/125) = 2.906048 |

The probe reports the amplitude and the phase of U = X + iY, which lags the force, so the case
reads the phase with its sign changed.
