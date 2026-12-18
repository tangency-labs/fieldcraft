# Buckling of a simply supported square plate in uniaxial compression, with shells

`buckle-plate-square` with flat quad4 (MITC4) shells in place of the hex20 solid, so Bryan's
plate checks the shells' initial-stress stiffness against the same reference: a 50 × 50 plate,
t = 0.5 (b/t = 100), E = 1000, ν = 0.3, k = 4, σ_cr = 0.361524.

The quarter model, 16 × 16 cells: the edges x = 0 and y = 0 are simply supported (w = 0 and the
twist along the edge held: θx on x = 0, θy on y = 0; the rotation about the edge stays free),
x = 25 and y = 25 are symmetry planes. The edge x = 0 is pushed
in by 0.025, a strain of 1/E over the half span, so the preload is a uniform membrane stress
σ_x = −1 and the load factor is the buckling stress itself; the edge y = 0 is free in plane, so
the plate's Poisson expansion leaves no stress across it. The buckling step holds the pushed
edge at zero, as it does every boundary condition.

Choices: the thin-plate reference is the one the shell's Kirchhoff limit converges to; at
b/t = 100 the transverse shear adds less than 0.1 %. The twist along the supported edges is held
(a hard simple support), the rotation about them free; the first mode is one half-wave each way,
symmetric on both planes.

## Refinement

The solver test `a_shell_plate_buckles_at_bryans_load` (`crates/solver/tests/structural.rs`)
runs the same plate under a consistent edge force at 4, 8 and 16 cells per quarter:

| Cells | quad4 | tri3 |
|---|---|---|
| 4 × 4 | +2.13 % | +42.6 % |
| 8 × 8 | +0.48 % | +3.71 % |
| 16 × 16 | +0.078 % | +0.39 % |

The quad4 error falls by about four for each halving of the cell size (second order), so the
16 × 16 mesh of this case sits at +0.078 %, well inside its 1 % tolerance.
