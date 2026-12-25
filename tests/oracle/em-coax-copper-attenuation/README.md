# Loss, phase and next cutoff of a copper coaxial line

A 7 mm air line, its conductors' radii a = 1.52 mm and b = 3.5 mm (Z₀ = 50.0 Ω), 10 mm long, both
conductors copper (σ = 5.813e7 S/m, Pozar appendix F) as a `conductor` boundary condition, with a
`waveguide_port` on each end: a ring between two conductors, so its mode is TEM. Four quarters of
`mesh.block` with arcs, each 4 × 6 × 8 blocks of tetrahedra (radius × angle × length, the radii in
geometric progression), joined into the ring; driven at 10 GHz with second-order Nédélec edge
elements (`solve.driven`).

- **Loss.** The line's resistance per metre is R = Rₛ (1/a + 1/b) / 2π, Rₛ = √(ω μ₀ / (2σ)) (eq.
  1.131), and its attenuation α = R / (2 Z₀), Z₀ = η ln(b/a) / 2π (Pozar ch. 2), so
  α = Rₛ (1/a + 1/b) / (2 η ln(b/a)) = 0.039131 Np/m. A matched line absorbs 1 − e^{−2αL} =
  7.8231e-4 of the incident power. It holds the port's Z₀ through ln(b/a).
- **Phase.** ∠S₂₁ = −βL, β = k₀ + α: a good conductor's surface impedance has a reactance equal to
  Rₛ (Pozar §1.7), so it adds to β what it adds to the attenuation. −120.1055°.
- **Next cutoff.** TE₁₁, k_c the lowest root of J₁'(k a) Y₁'(k b) = J₁'(k b) Y₁'(k a) (Pozar §3.5):
  19.404 GHz.

Refinement, at order 2 (cells per quarter):

| Cells | Loss | Phase | Next cutoff |
|---|---|---|---|
| 2 × 3 × 4 | 5.4 % | 0.054° | 2.45 % |
| 4 × 6 × 8 | 1.17 % | 0.0070° | 0.58 % |
| 6 × 9 × 12 | 0.49 % | 0.0021° | 0.26 % |

The errors fall as h² or faster, h² being that of the tetrahedra's straight edges on the circles.
