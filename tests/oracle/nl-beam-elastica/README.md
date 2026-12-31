# Large-deflection cantilever under a dead tip load against the elastica (geometrically exact beams)

Two cantilevers L = 10, 1 wide and 0.1 thick, E = 1.2·10⁶, ν = 0 (any consistent units), one of 32 beam2 and one of
8 beam3 elements, each clamped at x = 0 under a dead transverse end force P = 4: P L²/(E I) = 4, a tip deflection of
two thirds of the length. Automatic increments. `nl-elastica-cantilever` solves it at other loads with solids.

## Running it

```sh
cargo xtask oracle --case nl-beam-elastica
cargo xtask oracle --bless nl-beam-elastica   # only after the case passes
```
