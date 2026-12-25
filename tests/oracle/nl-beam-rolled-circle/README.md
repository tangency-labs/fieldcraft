# Clamped bar rolled into a circle (geometrically exact beams)

Two bars L = 12, 1 wide and 0.1 thick, E = 1.2·10⁶, ν = 0 (any consistent units), one of six beam2 and one of six
beam3 elements, each clamped at x = 0 under the end moment 2πEI/L about −y. The curvature is constant and the tips come
back to the roots. Automatic increments.

## Running it

```sh
cargo xtask oracle --case nl-beam-rolled-circle
cargo xtask oracle --bless nl-beam-rolled-circle   # only after the case passes
```
