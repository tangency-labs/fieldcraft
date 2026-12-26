# Hollow disc under uniform angular acceleration, one sector of twelve

An annulus of inner radius a = 20 fixed and outer radius b = 100 free, thickness 5, steel
(E = 210000, ν = 0.3, ρ = 7.85e-9, plane stress), under pure angular acceleration α = 1000 rad/s²
about Z (`angular_velocity = 0`), modelled as one 30° sector of 32 × 6 quad8 elements tied by `model.cyclic_symmetry.create`. Polar tangential equilibrium gives
τ_rθ(r) = −ρ α (b⁴ − r⁴) / (4 r²) and u_θ(r) = −(ρ α r / (8 G)) (b⁴ (1/a² − 1/r²) + a² − r²).
