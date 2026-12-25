# Annulus twisted in its plane, one sector of twelve

An annulus, inner radius 20 held, outer radius 100 turned by δ = 0.01 along its circumference
(E = 210000, ν = 0.3, plane stress), as one sector of 30° of 32 × 6 quad8 elements tied by
`model.cyclic_symmetry.create`. The motion is purely tangential and crosses the cuts, so no pair of
symmetry planes gives it. From the plane equations in polar coordinates,
u_θ = c (r − a²/r) with c = δ / (b − a²/b), and τ_rθ = 2 G c a²/r².
