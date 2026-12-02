# Uniaxial stretch of a neo-Hookean generalized plane strain section

A quarter of a 10 × 5 mm section (quad8, 2 × 1 elements) with the planes of a generalized plane strain
section, thickness 2 mm, stretched in the thickness direction to λz = 2 (the reference point's w = 2 mm)
in a nonlinear static step. Symmetry planes x = 0 and y = 0. E = 10 MPa, ν = 0.3, neo-Hookean.

The lateral stretch l solves σ_xx = 0 on the closed form (bisection), and σ_zz = μ J^(−5/3)(λ² − l²)
with J = λ l². The deformation is homogeneous, so every element reproduces it exactly. The force
N = σ_zz l² A₀ and the moment N · 2.5 l are about the reference point at the current centroid.
