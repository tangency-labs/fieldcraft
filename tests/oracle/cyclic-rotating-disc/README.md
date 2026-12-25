# Rotating disc, one sector of twelve

The disc of `rotating-disc-plane-stress` (inner radius 20, outer 100, E = 210000, ν = 0.3,
ρ = 7.85e-9: mm, t, s, MPa, 1000 rad/s about z) as one sector of 30°: 16 × 6 quad8 elements,
the cut edges tied by `model.cyclic_symmetry.create` instead of symmetry planes, the bore held
against turning. Timoshenko and Goodier:
σ_θ = (3 + ν)/8 ρω² (b² + a² + a²b²/r² − (1 + 3ν)/(3 + ν) r²), and at the free rim u_r = b σ_θ / E.
