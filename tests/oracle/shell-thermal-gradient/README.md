# Square plate under a through-thickness temperature difference

A 100 × 100 × 2 mm square steel plate meshed with 4 × 4 `quad4` (MITC4) shell elements
(E = 210 000 MPa, ν = 0.3, α = 1.2 · 10⁻⁵ K⁻¹, T_ref = 20 °C) under a `temperature` load with
mid-surface temperature T = 20 °C (ΔT_mid = 0) and top-minus-bottom difference ΔT = 40 K.

From Timoshenko & Woinowsky-Krieger (*Theory of Plates and Shells*, 2nd ed., McGraw-Hill 1959),
a uniform linear temperature gradient across the thickness induces the free thermal
curvature κ = α ΔT / t = 2.4 · 10⁻⁴ mm⁻¹:

1. **Clamped edges (`Clamped`).** All four edges are fixed while the nine interior nodes are free.
   The assembled thermal nodal loads cancel identically at every interior node, leaving the plate
   flat (w = 0) with uniform bending moments M_x = M_y = −E t² α ΔT / (12 (1 − ν)) = −48 N
   (N·mm/mm) and top/bottom surface stresses σ_xx = σ_yy = ∓E α ΔT / (2 (1 − ν)) = ∓72 MPa,
   probed on interior element 6.
2. **Free curling (`Free`).** Only the origin corner (0, 0, 0) is fixed (removing the six
   rigid-body motions). Because MITC4 ties transverse shear at edge midpoints where the chord
   slope of a quadratic field equals its exact derivative, the plate curls stress-free into the
   exact spherical surface w(x, y) = −κ (x² + y²)/2, θ_x = −κ y, θ_y = κ x: w(100, 0) = −1.2 mm,
   w(100, 100) = −2.4 mm, θ_y(100, 0) = 0.024 rad, with zero stress everywhere on the coarse
   4 × 4 mesh (no mesh refinement needed; discretisation error is zero).
