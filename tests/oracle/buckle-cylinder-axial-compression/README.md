# Axisymmetric buckling of a cylinder in axial compression

A cylinder R = 1 m, t = 2 mm (E = 200 GPa, ν = 0.3), three half-waves of its mode long, between two planes of
symmetry (no turning, free to widen), under 1 N/m of axial compression. 96 two-node axisymmetric shell elements. The
mesh convergence and the mode's shape are held by `an_axially_compressed_cylinder_buckles_at_the_classical_load` in
`crates/solver/tests/axishell.rs`. The axisymmetric mode is one of many at nearly the same load; real cylinders buckle
well below it, from their imperfections, which is no part of this case.

## Running it

```sh
cargo xtask oracle --case buckle-cylinder-axial-compression
cargo xtask oracle --bless buckle-cylinder-axial-compression   # only after the case passes
```
