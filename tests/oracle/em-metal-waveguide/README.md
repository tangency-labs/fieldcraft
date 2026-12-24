# S-parameters and copper loss of a flanged WR-90 waveguide given as a metal part

The metal part itself, not its air: a WR-90 tube (a = 22.86 mm, b = 10.16 mm, Pozar appendix I;
walls 1.27 mm), 30 mm long, with a 42 × 42 × 5 mm flange and four Ø4.3 mm bolt holes at each end,
built with SolidCraft from `design.json`. `geometry.em_region.create` finds the vacuum in it from
the two flange faces and a point at the bore (a flange face has five openings), and makes the
ports, the walls and the vacuum's material; `mesh.tet.generate` meshes the vacuum alone at 3 mm and
`solve.driven` solves it with second-order Nédélec edge elements at 10 GHz.

- **Perfect walls.** A matched line of length L: S₁₁ = 0 and S₂₁ = e^{−jβL} (time factor e^{jωt}),
  β = √(k² − (π/a)²) = 158.238 rad/m (Pozar §3.3).
- **Copper walls** (σ = 5.813e7 S/m, Pozar appendix F; the region edited in place): the walls absorb
  1 − e^{−2 α_c L} of TE₁₀'s power, with α_c of Pozar eq. 3.96, as in `em-guide-copper-attenuation`.

Refinement, on the same part exported to STEP and opened again:

| size (mm) | elements | \|S₂₁ − e^{−jβL}\| | \|S₁₁\| | absorbed, error |
|---|---|---|---|---|
| 10 | 155 | 4.4e-3 | 4.6e-3 | 0.53 % |
| 6 | 208 | 3.2e-3 | 1.3e-3 | 0.19 % |
| 4 | 679 | 5.7e-4 | 2.6e-4 | 0.069 % |
| 3 | 1499 | 1.8e-4 | 5.3e-5 | 0.009 % |

The same guide as a hand-built box of air (`mesh.block`) has |S₂₁ − e^{−jβL}| = 9.3e-4 on 6 × 3 × 8
cells and 5.9e-5 on 12 × 6 × 16.
