# Tension across the layers of a printed bar

A bar 100 × 10 × 10 mm under a uniform pull σ = 10 MPa along X, held only by symmetry planes, so the stress is
uniaxial and uniform. A part printed with its build direction n at θ to the pull carries σ cos²θ across its layers:
all of it printed on its end, a quarter at 60°, none lying down. Hex8 elements, 2 × 1 × 1.

## Running it

```sh
cargo xtask oracle --case printed-bar-tension-across-layers
cargo xtask oracle --bless printed-bar-tension-across-layers   # only after the case passes
```
