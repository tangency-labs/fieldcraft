# Partly filled guide

A rectangular guide 20 mm wide, 10 mm high and 20 mm long, perfectly conducting, with a slab of
εᵣ = 4, 4 mm thick, on its broad wall and air above it. A `waveguide_port` closes each end, over
both media. No plane TE, TM or TEM wave fits such a section: its modes are hybrid, with E and H both
along the guide, and their β is not one medium's. Each port finds its mode from a 2D eigenproblem
on its own triangles at the driven frequency (docs/rfc/0001-phase3-driven.md). The model is two
`mesh.block`s of tetrahedra, driven at 10 GHz with second-order Nédélec edge elements
(`solve.driven`), above the lowest mode's cutoff (5.98 GHz) and below the next one's (10.23 GHz).

The modes of this guide are known exactly (Harrington 1961, §4-6). They are TM or TE to the normal
of the interface, and the lowest one is TM, with one half wave across the width a. With d the
slab's thickness, b the height, and the wavenumbers kᵢ along the height

- kᵢ² = εᵢ k₀² − (π/a)² − β², i = 1 in the slab and 2 in the air,
- (k₁/ε₁) tan(k₁ d) = −(k₂/ε₂) tan(k₂ (b − d)).

The root at 10 GHz is β = 252.566470 1/m, so

- the effective permittivity (β/k₀)² = 1.452222;
- the guide is uniform and both ports are matched: S₁₁ = 0 and |S₂₁| = 0 dB;
- the phase of S₂₁ is −β · 20 mm = −289.4199°, that is 70.5801°.

An integration of the field's equation across the height (Runge–Kutta, 4th order) gives the same β
to all the digits printed.

Refinement, the error against the exact values (cells across the width × up the slab + up the air ×
along the guide):

| cells | (β/k₀)² | \|S₁₁\| | S₂₁ (dB) | phase of S₂₁ (°) |
|---|---|---|---|---|
| 3 × (1 + 2) × 4 | −6.9e-3 | 2.8e-3 | −3.4e-5 | 1.06 |
| 6 × (2 + 3) × 8 (this case) | −4.8e-4 | 1.9e-4 | −1.6e-7 | 0.065 |
| 12 × (4 + 6) × 16 | −3.1e-5 | 1.2e-5 | −6.7e-10 | 0.0041 |

β and the phase converge as h⁴, the rate of second-order elements for an eigenvalue. The tolerances
are twice this mesh's error, rounded up.
