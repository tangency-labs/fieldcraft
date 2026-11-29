# Attenuation of a copper WR-90 waveguide

A straight WR-90 guide (a = 22.86 mm, b = 10.16 mm, Pozar appendix I), 100 mm long, filled with
air, its four side walls copper (σ = 5.813e7 S/m, Pozar appendix F) as a `conductor` boundary
condition and a `waveguide_port` on each end, meshed with 6 × 3 × 20 blocks of tetrahedra and
driven at 10 GHz with second-order Nédélec edge elements (`solve.driven`). The quantity is the
share of the incident TE₁₀ power the walls absorb, `absorbed` = 1 − |S₁₁|² − |S₂₁|²; with the
attenuation of TE₁₀ by conducting walls (Pozar §3.3, eq. 3.96)

α_c = Rₛ / (a³ b β k η) · (2bπ² + a³k²), Rₛ = √(ω μ₀ / (2σ)) (eq. 1.131),

a matched line of length L absorbs 1 − e^{−2 α_c L}: 2.4898e-3 here (α_c = 0.012464 Np/m).

Refinement, at order 2: 0.74 % on 3 × 2 × 10 cells, 0.096 % on 6 × 3 × 20. The walls' losses
take the tangential magnetic field on them, whose error falls at least as h²
(`crates/solver/tests/driven.rs`, the heavy test), so the 0.5 % tolerance holds on this mesh.
