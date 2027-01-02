# Coupled strips from air into a dielectric

Two strips without thickness, 1 mm wide and 0.4 mm apart, midway up a shield 4.4 mm wide and 2 mm
high, all perfectly conducting. The line is air for 5 mm and fills with εᵣ = 4 for the 3 mm after
it. A `waveguide_port` closes each end, port 1 in the air and port 2 in the dielectric. Each port
carries the line's two TEM modes, the strips at equal voltages (even, `mode_number` 1) and at
opposite ones (odd, 2), so S has four rows and columns. The model is sixteen columns of
`mesh.block`s of tetrahedra, driven at 10 GHz with second-order Nédélec edge elements
(`solve.driven`), below the next mode's cutoff in both media.

Each mode has an impedance of its own, but both fall by √εᵣ where the dielectric begins, and both
have the medium's wavenumber (Pozar §3.1). So both see the step of a plain TEM line, each
S-parameter in unit power of its port's own mode (§2.3 and §4.3):

- Γ = (1 − √εᵣ) / (1 + √εᵣ) = −1/3, and the transmitted amplitude √(1 − Γ²) = √8 / 3;
- |S₁₁| = −9.54243 dB and |S₂₁| = −0.511525 dB, for both modes;
- the phase of S₂₁ is −k₀ (5 mm + √εᵣ · 3 mm) = −132.0914°;
- nothing passes from one mode to the other.

The impedances themselves are checked against Cohn's (1955) in `crates/solver/src/tem.rs`.

Refinement, the error against the closed form (cells across each half of a strip or gap × up each
half of the shield × to a millimetre along the line, shrinking four times towards the strips'
edges):

| cells | S₁₁ even, odd (dB) | S₂₁ even, odd (dB) | phase of S₂₁ even, odd (°) | largest conversion |
|---|---|---|---|---|
| 1 × 1 × 1 | −4.2e-2, −1.0e-1 | 5.2e-3, 1.3e-2 | −0.73, −1.95 | −61 dB |
| 2 × 2 × 2 (this case) | −8.2e-3, −1.6e-2 | 1.0e-3, 2.0e-3 | −0.17, −0.35 | −78 dB |
| 3 × 3 × 3 | −3.8e-3, −6.6e-3 | 4.8e-4, 8.3e-4 | −0.09, −0.16 | −86 dB |

The field is singular at a strip's edges, which holds the convergence below the h⁴ of second-order
elements; the odd mode, whose field crowds into the gap, is the worse of the two. The tolerances are
twice this mesh's error, rounded up.
