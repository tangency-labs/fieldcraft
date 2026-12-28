# Load combinations of a cantilever: axial force, bending about both axes and a distributed load (hex20)

A 20 × 1 × 2 bar (x, y, z) of 20 × 2 × 2 hex20 elements, clamped at x = 0, E = 10000, ν = 0, in two
linear static steps: `End` has the total force (N, F_y, F_z) = (60, 0.5, −2) on the free end,
`Spread` a pressure of 0.1 on the top face, w = 0.1 per length in −z. Two load combinations add them
with factors of both signs, `Sum` = 1.5 `End` − 0.8 `Spread` and `Turned` = −0.5 `End` + 2 `Spread`,
and `solve.probe` and `results.reactions` read them by their names.

## Reference

A = 2, I_y = 1 · 2³/12 = 2/3, I_z = 2 · 1³/12 = 1/6, G = 5000, κ = 5/6; y and z below are measured from
the centroid (0.5, 1). At mid-span the end force has the arm a = 10:

- `End`: M_y = −a F_z = 20, M_z = a F_y = 5, so σ_xx = N/A + M_y z/I_y − M_z y/I_z = 30 + 30 z − 30 y;
- `Spread`: M_y = w a²/2 = 5, so σ_xx = 7.5 z.

Both corners of the section lie off both neutral axes:

| σ_xx at mid-span | y | z | `End` | `Spread` | `Sum` | `Turned` |
|---|---|---|---|---|---|---|
| (10, 1, 2) | 0.5 | 1 | 30 + 30 − 15 = 45 | 7.5 | 67.5 − 6 = 61.5 | −22.5 + 15 = −7.5 |
| (10, 0, 0) | −0.5 | −1 | 30 − 30 + 15 = 15 | −7.5 | 22.5 + 6 = 28.5 | −7.5 − 15 = −22.5 |

At the lower corner the von Mises stress of `Sum` is 28.5. The steps have 15 and 7.5 there; added
with their factors they would give 16.5.

Tip displacements with shear deformation:

| | `End` | `Spread` | `Sum` | `Turned` |
|---|---|---|---|---|
| u_x | NL/(EA) = 0.06 | 0 | 0.09 | |
| u_y | F_y L³/(3EI_z) + F_y L/(κGA) = 0.8 + 0.0012 | 0 | 1.2018 | |
| u_z | F_z L³/(3EI_y) + F_z L/(κGA) = −0.8 − 0.0048 | −wL⁴/(8EI_y) − wL²/(2κGA) = −0.3 − 0.0024 | −1.2072 + 0.24192 = −0.96528 | 0.4024 − 0.6048 = −0.2024 |

Equilibrium of `Sum`: the reaction in z is 1.5 · 2 − 0.8 · 2 = 1.4. The applied loads have the moments
(−1.5, 100, −20) and (−1, 20, 0) about the origin, so the reactions have −(150 − 16) = −134 about y
and 30 about z.

## Mesh

| Divisions | σ_xx `Sum` (10, 1, 2) | σ_xx `Turned` (10, 1, 2) | u_z `Sum` |
|---|---|---|---|
| 10 × 1 × 1 | 61.529 | −7.573 | −0.96420 |
| 20 × 2 × 2 | 61.515 | −7.538 | −0.96516 |
| 40 × 4 × 4 | 61.515 | −7.537 | −0.96523 |
| beam theory | 61.5 | −7.5 | −0.96528 |

What is left in the stress is not the mesh: under a pressure p on its top face the elastic beam has
p/5 less σ_xx at the top than beam theory gives and p/5 more at the bottom (Timoshenko and Goodier,
*Theory of Elasticity*, bending of a beam by uniform load), 0.02 per unit factor of `Spread`.
