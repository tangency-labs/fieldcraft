# Two-block `tet10` tied cantilever in pure bending

Two non-matching `tet10` blocks (`Left`: `4 × 2 × 2`, `x ∈ [0, 5]`; `Right`: `3 × 3 × 3`, `x ∈ [5, 10]`) of width `1`, height `1`, `E = 100 000`, `ν = 0`, tied at mid-span `x = 5` and loaded by a pure bending moment `M_y = 100` at the tip via a distributing coupling.

Verifies tip deflection `w(L) = -M L² / (2 E I) = -0.6` (within `0.01%`) and continuous bending stress `σ_xx = ±M (h/2) / I = ±600` at the top and bottom fibres on the tied interface (within `0.5%`) against exact Euler–Bernoulli / 3D elasticity pure bending theory.

## Mesh refinement and tolerances

Because the dual quadratic mortar multipliers are discontinuous across face edges (Wohlmuth 2000; Popp et al. 2012, §2.2), constant tractions are reproduced globally to round-off (the patch test) whereas a linear bending traction `σ_xx(z) = M (z − h/2) / I` across a non-matching interface incurs a localized interface discretization error that converges under mesh refinement (a conforming tie reproduces the quadratic pure-bending field to round-off):

| Mesh (`Left` / `Right`) | Interface ratio | Tip \|Δu_z\| / \|u_z\| | Max top-fibre interface \|Δσ_xx\| / 600 | Probed `(5, 0.5, 1)` \|Δσ_xx\| / 600 |
|---|---|---|---|---|
| `4 × 2 × 2` / `3 × 2 × 2` (conforming) | `2×2 : 2×2` | `< 10⁻¹⁰` | `< 10⁻⁹` | `< 10⁻⁹` |
| `4 × 2 × 2` / `3 × 3 × 3` (oracle `h`) | `2×2 : 3×3` | `0.00089%` | `0.280%` | `0.054%` |
| `8 × 4 × 4` / `6 × 6 × 6` (refined `h/2`) | `4×4 : 6×6` | `0.000044%` | `0.137%` | `0.076%` |

The tolerances (`0.01%` on `tip_uz`, `0.5%` on `interface_sxx_top` and `interface_sxx_bottom`, matching `crates/solver/tests/quadratic_ties.rs`) bound the oracle mesh cleanly above its measured worst-node error (`0.00089%` deflection, `0.28%` stress).
