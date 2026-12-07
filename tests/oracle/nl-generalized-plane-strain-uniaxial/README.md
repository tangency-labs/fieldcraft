# Uniaxial stretch of a neo-Hookean generalized plane strain section

A quarter (10 × 5 mm, quad8, 2 × 1 elements) of a 20 × 10 mm section with the planes of a
generalized plane strain section, thickness 2 mm, stretched in the thickness direction to λz = 2
(the reference point's w = 2 mm) in a nonlinear static step. Symmetry planes x = 0 and y = 0.
E = 10 MPa, ν = 0.3, neo-Hookean.

The lateral stretch l solves σ_xx = 0 on the closed form (bisection), and σ_zz = μ J^(−5/3)(λ² − l²)
with J = λ l². The deformation is homogeneous, so every element reproduces it exactly. With
reference area A₀ = 50 mm² and current area l² A₀, the axial force is N = σ_zz l² A₀, and the
moment M_x = N · 2.5 l is about the reference point at the origin (0, 0) since the force acts at
the quarter's current centroid (5 l, 2.5 l).
