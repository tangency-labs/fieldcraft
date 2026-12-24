# Plate with a circular hole in tension, submodel around the hole (Kirsch)

A submodel verification case on the quarter-plate geometry of `kirsch-plate`: a square plate of
half-width 30 with a circular hole of radius `a = 1` (`W = 60a`) and thickness `0.1` (symmetry on
`x = 0`, `y = 0` and the mid-plane `z = 0`, free top face `z = 0.1`), pulled by a unit remote
traction `S = 1` on `x = 30` (`E = 1000`, `ν = 0.3`).

- **Global mesh (`Global`)**: two coarse `hex20` blocks (`10 × 4 × 1` each, graded `15 : 1` towards
  the hole, 80 elements in all — 16× fewer than `kirsch-plate`). Alone, this coarse mesh
  under-predicts the hole stresses (`σ_xx(0, 1) ≈ 2.81`, `σ_yy(1, 0) ≈ −0.85`), while its
  displacement field at `r = 5a` (where `(a/r)² = 4%`) is already accurate.
- **Local submodel (`Local`)**: a separate, non-matching annular `hex20` block covering
  `r ∈ [1, 5]`, `θ ∈ [0, π/2]`, `z ∈ [0, 0.1]` (`16 × 24 × 1`, graded `8 : 1` towards the hole,
  384 elements, `"merge": 0`). Its curved outer cut boundary `r = 5` is driven solely by
  `model.boundary_condition.submodel` interpolating `GlobalTension`'s displacements, with symmetry
  planes on `x = 0`, `y = 0`, and `z = 0` (also exercising overlap agreement between `Submodel` and
  `Symmetry` along the cut's ends).

Kirsch (1898) / Timoshenko & Goodier (1970, §35) give `σ_xx(0, 1) = 3S` (`K_t = 3`) and
`σ_yy(1, 0) = −S` (`−1`). Refining the local submodel (`8 × 12`, `12 × 16`, `16 × 24` with bias
`4`, `6`, `8`) converges monotonically from `(2.95, −0.96)` through `(2.99, −0.99)` to within 1%
of the infinite-plate values.
