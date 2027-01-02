# Lumped port on a sheet inside a parallel-plate line

Two perfectly conducting plates w = 3 mm wide, d = 0.5 mm apart and L = 10 mm long, in air, with
three `lumped_port`s across the gap, all counted from the lower plate to the upper one: 50 Ω over
the end z = 0 (port 1), 100 Ω over the end z = L (port 2) and 75 Ω on the cross-section
z = 2.5 mm (port 3), a sheet of no thickness with the line on both its sides. The open sides are
left free, magnetic walls, so the field is uniform across the plates as the closed form takes it.
Two `mesh.block`s of tetrahedra meet at the sheet and share its nodes: 2 × 1 × 2 blocks before it
and 2 × 1 × 6 after it (width × gap × length), driven at 5 GHz with second-order Nédélec edge
elements (`solve.driven`).

The tangential electric field is continuous through the sheet and the magnetic field jumps by the
current in it (Pozar §1.3), so port 3 is its resistance in shunt with the line. With
Z₀ = η d / w = 62.788 Ω (Pozar §3.2), β = ω/c and the sections l₁ = 2.5 mm and l₂ = 7.5 mm
(βL = 60.042° together), a section of length l has the admittances −j cot(βl) / Z₀ at each of its
ends and j / (Z₀ sin βl) between them (tables 4.1 and 4.2). The nodal admittance matrix Y of the
three ports is the sum of both sections and of 1/R at each port, and from the definition of the
S-parameters against the references R₁, R₂ and R₃ (§4.3),

S_qp = 2 (Y⁻¹)_qp / √(R_q R_p) − δ_qp:

- S₁₁ −13.7779 dB, S₂₁ −3.03933 dB at −56.4917°, S₃₁ −3.35893 dB at −24.3396°;
- S₃₃ −7.10764 dB, the sheet driven, which sends power both ways.

The ports' sides are at most k w = 0.31 rad, under the λ/13 at which the step warns.

Refinement, the error against the closed form (every direction halved, except that the first step
keeps one block across the gap, over which the field is uniform):

| blocks | S₁₁ (dB) | S₂₁ (dB) | S₃₁ (dB) | S₃₃ (dB) | phase of S₂₁ (°) | phase of S₃₁ (°) |
|---|---|---|---|---|---|---|
| 1 × 1 × (1 + 3) | 1.9e-5 | 1.4e-7 | 1.9e-6 | 8.0e-6 | 8.0e-5 | 1.4e-5 |
| 2 × 1 × (2 + 6) (this case) | 1.5e-6 | 2.3e-8 | 1.6e-7 | 6.1e-7 | 5.2e-6 | 1.2e-6 |
| 4 × 2 × (4 + 12) | 8.7e-8 | 1.1e-9 | 9.1e-9 | 3.6e-8 | 3.4e-7 | 6.7e-8 |

The error falls eleven to eighteen times per halving, near the h⁴ of second-order elements, but
for S₂₁ in dB, which is already within 1.4e-7 on the coarsest mesh. The tolerances are about ten
times the coarsest mesh's error.
