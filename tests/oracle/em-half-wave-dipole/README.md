# Half-wave dipole fed by a lumped port

A dipole λ/2 long from tip to tip (λ = 1 m at f = c₀), a square rod 0.02 λ across with a gap of
0.02 λ at its centre, in a cube of air 1.5 λ across whose faces are an `absorbing` boundary. The
arms are left out of the mesh, their faces perfect conductors. The gap is air like the rest, and the
feed is a 73 Ω `lumped_port` along z on a sheet midway through it, in the plane x = 0, so the two
sides of the antenna are alike. Twenty-four `mesh.block` blocks of tetrahedra, graded toward the
rod, joined by `mesh.node.merge` and solved at order 2 (`solve.driven`). The far field comes from a
Huygens box 0.75 λ across, 8 panels of 4 × 4 Gauss points on each side of each face, and is read by
`results.far_field` with `port` 1.

## Reference

An infinitely thin half-wave dipole's current is sinusoidal, and its directivity is
D = 4 cos²((π/2) cos θ) / (Cin(2π) sin²θ): 1.6409 at θ = 90° and 0.6470 at 45° (Balanis §4.6). This
rod is not that thin. Its current follows from Hallén's integral equation (Balanis §8.3.2) for a
tube of the same equivalent radius, 0.59 of a square's side (Balanis table 9.3), 0.0118 λ:

| radius | D at 90° | D at 45° |
|---|---|---|
| 0 (closed form) | 1.6409 | 0.6470 |
| 0.0059 λ | 1.6636 (+1.4 %) | 0.6309 (−2.5 %) |
| 0.0118 λ (this rod) | 1.6705 (+1.8 %) | 0.6260 (−3.2 %) |
| 0.0236 λ | 1.6793 (+2.3 %) | 0.6198 (−4.2 %) |

The equation is solved by point matching with the tube's exact kernel, which has nothing in common
with the finite elements: `tube_dipole_directivity` in `crates/solver/tests/theory/open.rs`, whose
test in `open_theory.rs` holds the two values used here. Between 160 and 320 pieces they move by
about 0.02 %.

The conductors and the air lose nothing, so the radiated power is the accepted power, 1 − |S₁₁|² of
the 1 W incident, and the gain 4πU / P_acc equals D. The directivity does not depend on the field's
scale; the gain does, so it checks the normalisation to 1 W.

## Refinement

The error against this rod's reference in eight directions φ, 45° apart: the mean, and the one
largest in size. `r` is the cells from the rod to the boundary, `t` those along a side of it.

| cube | t × r | D at 90°, mean | largest | D at 45°, mean | largest | gain at 90°, largest | P_rad / P_acc |
|---|---|---|---|---|---|---|---|
| 1 λ | 6 × 6 | +2.6 % | +3.8 % | +4.3 % | +4.7 % | +1.9 % | 0.982 |
| 1.5 λ | 6 × 7 (this case) | +0.8 % | +1.2 % | −2.1 % | −2.4 % | +1.1 % | 0.999 |
| 1.5 λ | 6 × 8 | +0.9 % | +1.6 % | −2.1 % | −2.8 % | +2.6 % | 1.009 |
| 1.5 λ | 8 × 10 | +0.5 % | +0.9 % | −0.1 % | −0.6 % | −1.0 % | 0.992 |
| 1.5 λ | 10 × 12 | +0.1 % | +0.2 % | +0.0 % | −0.4 % | +0.3 % | 1.001 |
| 2 λ | 8 × 12 | +0.7 % | +1.0 % | −0.9 % | −1.1 % | −0.7 % | 0.992 |

With the absorbing boundary λ/2 from the wire's axis D is too high in both directions; 0.75 λ from
it, the finest mesh is within 0.4 % in every direction. On the 1.5 λ cube with 8 × 10 cells, rods
half and twice as thick are within 1.5 % and 2.7 % of their own rows of the first table. The case
takes the cheapest of the 1.5 λ meshes. Its tolerances, 2 % at 90°, 3 % at 45° and 3 % for the gain,
are the largest error of the 1.5 λ meshes, rounded up. It reads three of the directions, unlike each
other on the mesh: φ = 0°, 135° and 270°.

The input impedance is not compared: it depends on how the gap is fed, and no reference for this rod
and gap has been derived.
