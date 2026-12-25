# Large-deflection cantilever of shells (elastica)

A strip L = 10, b = 1, h = 0.1, E = 1.2·10⁶, ν = 0 (any consistent units), clamped at x = 0, under a dead transverse
end force P = 4 shared by the tip's two nodes: P L²/(E I) = 4, a tip deflection of two thirds of the length. Quad4
elements, 64 × 1, automatic increments. The tip is compared with the elastica, integrated by shooting.
`nl-elastica-cantilever` solves the same problem at other loads with solids.

## Running it

```sh
cargo xtask oracle --case nl-shell-elastica
cargo xtask oracle --bless nl-shell-elastica   # only after the case passes
```
