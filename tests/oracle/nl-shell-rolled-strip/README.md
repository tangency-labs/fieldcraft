# Clamped strip rolled into a circle (finite-rotation shells)

The published problem with our own mesh: a strip L = 12, b = 1, h = 0.1, E = 1.2·10⁶, ν = 0 (any consistent units),
clamped at x = 0, under the end moment M = 2πEI/L about −y, shared by the tip's two nodes. Bending is pure, so the strip
takes the constant curvature M/(EI) and closes into a circle: the tip comes back to the root, u = −L and w = 0. Quad4
elements, 64 × 1, with 20 increments of 0.05 of the moment.

## Running it

```sh
cargo xtask oracle --case nl-shell-rolled-strip
cargo xtask oracle --bless nl-shell-rolled-strip   # only after the case passes
```
