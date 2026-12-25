# Coupled 6×6 bushing bearing in a rotated local frame

Issue #1645. Two coincident reference points (`Base`, fixed; `Journal`, free) at the origin are
joined by a `bushing` connector in a local frame rotated by `arctan(3/4) ≈ 36.87°` in the XY
plane (`axis = [4, 3, 0]`, `axis2 = [0, 0, 1]`), giving the exact orthonormal triad
`e₁ = [0.8, 0.6, 0]`, `e₂ = [0, 0, 1]`, `e₃ = [0.6, -0.8, 0]`.

The symmetric positive-definite 6 × 6 local stiffness matrix couples radial translation and
tilting rotation (`k_ax = 1000` N/mm, `k_rr = 2000` N/mm, `k_tor = 500000` N·mm/rad,
`k_tt = 800000` N·mm/rad, `k_26 = k_62 = +20000` N/rad, `k_35 = k_53 = -20000` N/rad;
`det = k_rr k_tt - k_rt² = 1.2 × 10⁹ > 0`). A pure radial force of 1200 N in the bearing plane
(`F_local = [0, 960, 720]` N, `F_world = [432, -576, 960]` N, `F · e₁ = 0`, zero applied moment)
acts on `Journal`.

Closed form (`u_local = K_local⁻¹ F_local`, `u_world = R u_local`, `R_ground = -F_world`):
- `u_local = [0, 0.64, 0.48]` mm and `θ_local = [0, 0.012, -0.016]` rad;
- `u_world = [0.288, -0.384, 0.64]` mm and `θ_world = [-0.0096, 0.0128, 0.012]` rad;
- `R_ground = [-432, 576, -960]` N at `Base`.
