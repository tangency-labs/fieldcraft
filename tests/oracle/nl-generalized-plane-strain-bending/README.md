# Finite bending of a strip into a ring sector, generalized plane strain

A 2.5 × 10 mm strip (quad8, 1 × 16 elements) across which the planes of a generalized plane strain
section (thickness 5 mm) rotate by θx = 0.5 rad. Plane strain across the width (every node held in
x), the edge y = 0 held in y, neo-Hookean with E = 10 MPa, ν = 0.3, a nonlinear static step.

Reduction: the strip bends into a sector, r(Y) with stretches r′, kr and 1, k = θx/t. Equilibrium gives
dP₁/dY = k P₂ with P₁ = 0 on both faces, M = ∫ P₂ r dY per unit width and ∫ P₂ dY = 0 (the axial force).
The reference numbers are this two-point problem integrated by RK4 (4000 steps; 2000 and 8000 steps
agree to 14 digits) in the solver test `a_strip_in_generalized_plane_strain_bends_as_a_ring_sector`
(`crates/solver/tests/plane.rs`), which also checks it against Rivlin's closed form at K/μ = 10⁴.
Taking the fibre stretch at the reference position instead of the current one misses this moment by 25 %.
The integration is not committed as a script (the repository is Rust only).
