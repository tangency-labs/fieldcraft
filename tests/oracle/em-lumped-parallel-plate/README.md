# Mismatched parallel-plate line between two lumped ports

Two perfectly conducting plates w = 3 mm wide, d = 0.5 mm apart and L = 10 mm long, in air, with a
`lumped_port` over each end of the gap: 50 Ω and 100 Ω, both counted from the lower plate to the
upper one. The open sides are left free, magnetic walls, so the field is uniform across the plates
as the closed form takes it. `mesh.block` of 2 × 1 × 8 blocks of tetrahedra (width × gap × length),
driven at 5 GHz with second-order Nédélec edge elements (`solve.driven`).

The line's impedance is Z₀ = η d / w = 62.788 Ω (Pozar §3.2) and it is βL = 60.042° long. Its ABCD
matrix is A = D = cos βL, B = j Z₀ sin βL, C = j sin βL / Z₀ (Pozar table 4.1), and between the
reference resistances R₁ and R₂, with Δ = A R₂ + B + C R₁R₂ + D R₁ (§4.4 for equal references, power
waves for unequal ones),

- S₁₁ = (A R₂ + B − C R₁R₂ − D R₁) / Δ: −13.9641 dB;
- S₂₁ = 2 √(R₁R₂) / Δ: −0.177928 dB, −58.7399°.

The ports' sides are at most k w = 0.31 rad, under the λ/13 at which the step warns.

Refinement, the error against the closed form (every direction halved, except that the first step
keeps one block across the gap, over which the field is uniform):

| blocks | S₁₁ (dB) | S₂₁ (dB) | phase of S₂₁ (°) |
|---|---|---|---|
| 1 × 1 × 4 | 4.7e-5 | 2.0e-6 | 5.5e-5 |
| 2 × 1 × 8 (this case) | 3.3e-6 | 1.4e-7 | 3.4e-6 |
| 4 × 2 × 16 | 2.2e-7 | 9.1e-9 | 2.3e-7 |

The error falls about fifteen times per halving, near the h⁴ of second-order elements. The
tolerances are about ten times the coarsest mesh's error.
