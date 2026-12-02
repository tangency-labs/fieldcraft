# Uniaxial stretch of a Mooney–Rivlin generalized plane strain section

The section and mesh of `nl-generalized-plane-strain-uniaxial` with the Mooney–Rivlin law
c₀₁ = 0.5 MPa (c₁₀ = μ/2 − c₀₁ fixes the same small-strain shear) and λz = 1.5 (w = 1 mm).

The lateral stretch solves σ_xx = 0 on the closed form, with b̄ = J^(−2/3)(l², l², λ²) and
σ = (2/J) dev[(c₁₀ + c₀₁ Ī₁) b̄ − c₀₁ b̄²] + κ(J − 1), and the axial stress is σ_zz from the same expression.
The deformation is homogeneous, so every element reproduces it exactly.
