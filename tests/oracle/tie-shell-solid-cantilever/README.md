# Half-solid `hex20` to half-shell `quad4` tied cantilever

A prismatic cantilever of total length `L = 10`, width `b = 2`, thickness `t = 1`, `E = 100 000`, `ν = 0` (`A = 2`, `I = 1/6`, `E I = 100 000 / 6`, `G = 50 000`, `κ G A = 250 000 / 3` with Timoshenko shear factor `κ = 5/6`) built in two non-matching halves tied at mid-span `x = 5`:

- **Solid half** (`x ∈ [0, 5]`, `y ∈ [0, 2]`, `z ∈ [-0.5, 0.5]`): `5 × 2 × 2` `hex20` elements, clamped at `x = 0`, main tie surface `solid_mid` (`2 × 2` `quad8` faces on `x = 5`).
- **Shell half** (`x ∈ [5, 10]`, `y ∈ [0, 2]`, `z = 0`): `10 × 3` `quad4` MITC4 shell elements (`thickness = 1.0`, `offset = 0.0`, `merge = 0`), secondary tie edge `shell_mid` (`3` linear shell edges on `x = 5`), kinematically coupled at `x = 10` to reference point `TipRP` at `(10, 1, 0)`.

## Reference closed forms

With `ν = 0`, anticlastic curvature vanishes and pure bending matches Euler–Bernoulli theory; the Timoshenko shear formula is a beam-theory approximation to the clamped 3D elasticity solution:

1. **Pure bending (`Bend`, `M_y = 100` on `TipRP`):**
   - `w(L) = -M L² / (2 E I) = -0.3`
   - `θ_y(L) = M L / (E I) = 0.06`
   - `σ_xx(z = +0.5) = M (t/2) / I = 300` (solid top fibre on `x = 5` and shell top surface)
2. **Transverse tip shear (`Shear`, `F_z = -100` on `TipRP`):**
   - `w(L) = F_z L³ / (3 E I) + F_z L / (κ G A) = -2.0 - 0.012 = -2.012`
   - `θ_y(L) = -F_z L² / (2 E I) = 0.3`
3. **Uniaxial tension (`Tension`, `F_x = 200` on `TipRP`):**
   - `u_x(L) = F_x L / (E A) = 0.01`
   - `σ_xx = F_x / A = 100`

## Mesh refinement and tolerances

Pure bending and uniaxial tension are exact in both `hex20` solids and `MITC4` shells (`ν = 0`) and agree with the closed forms to `< 10⁻⁹` across all three meshes. Under transverse tip shear, the discrete `shear_tip_uz` converges at roughly second order (`Δ` shrinks `5.2×` from `2h → h` to `h → h/2`) toward a converged 3D/shell limit slightly stiffer than the Timoshenko beam-theory formula (`-2.012`) because of the clamped root and localized solid-to-shell shear-warping transition at `x = 5`:

| Mesh (`Solid` / `Shell`) | `bend_tip_uz` | `bend_tip_ry` | `shear_tip_uz` (change / vs `-2.012`) | `shear_tip_ry` | `tension_tip_ux` |
|---|---|---|---|---|---|
| `3 × 1 × 1` / `5 × 2` (`2h`) | `-0.300000000` | `0.060000000` | `-2.006990` (— / `-0.249%`) | `0.300000000` | `0.010000000` |
| `5 × 2 × 2` / `10 × 3` (oracle `h`) | `-0.300000000` | `0.060000000` | `-2.011043` (`-0.004053` / `-0.0476%`) | `0.300000000` | `0.010000000` |
| `10 × 4 × 4` / `20 × 6` (`h/2`) | `-0.300000000` | `0.060000000` | `-2.011825` (`-0.000782` / `-0.0087%`) | `0.300000000` | `0.010000000` |

- **Tension (`1e-8` displacement, `1e-6` stress):** constant uniaxial strain is reproduced to round-off across the linear-mortar shell-edge tie (patch test).
- **Pure bending (`0.1%` tip deflection/rotation, `0.5%` stress):** both `hex20` and `MITC4` represent constant curvature accurately (`< 1e-4%` error on all meshes); the `0.5%` stress tolerance matches `tie-cantilever-tet10` for localized mortar interface stress on a non-matching `2:3` mesh.
- **Tip shear (`0.5%` deflection/rotation):** well above both the `h → h/2` mesh-discretization change (`0.039%`) and the `0.0476%` offset from the Timoshenko beam-theory approximation (`κ = 5/6`) caused by the clamped 3D root and localized shear-warping transition at `x = 5`.
