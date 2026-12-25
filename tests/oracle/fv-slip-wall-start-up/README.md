# Flow set moving by a wall below a slip wall

A layer of liquid h = 1 m deep at rest (ρ = 1 kg/m³, ν = 0.01 m²/s), periodic along the flow, between a wall below that starts to move at U = 1 m/s and a slip wall above. No shear acts on the slip wall, so the
layer is half of one between two walls moving together. Finite volumes, 4 × 32 × 1 hexahedra, steps of 0.005 s to
νt/h² = 0.2. The cells on the slip wall then move at 23 % of U; a wall that did not slip would hold them near rest.

## Running it

```sh
cargo xtask oracle --case fv-slip-wall-start-up
cargo xtask oracle --bless fv-slip-wall-start-up   # only after the case passes
```
