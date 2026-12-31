# Axial force on a uniformly magnetized cylinder in a linear gradient

The cylinder has radius $R=1$ m, length $2R$ and uniform axial magnetization $M=1024$ A/m.
Both the magnet and the surrounding air have relative permeability one. The outer boundary
prescribes $A_\phi=Grz/2$ with $G=1/1024$ T/m, giving the applied field
$B_r=-Gr/2$, $B_z=Gz$. Reflection about $z=0$ cancels the magnet's net self-force.
Integrating $dF_z=MG\,dV$ over the cylinder gives $F_z=2\pi R^3 MG=2\pi$ N
(Griffiths, *Introduction to Electrodynamics*, 4th ed., §6.1.2).

## The mesh

In [recipe.json](recipe.json), `mesh.block` takes the first two coordinates as $r$ and $z$.
It divides $0\le r\le 3R$, $-3R\le z\le 3R$ into 24 radial by 48 axial quad4 elements.
The cylinder occupies the first eight radial columns and the middle 16 axial rows.
Its side and both ends lie on element edges. The `Magnet` set contains 128 elements
and `Air` contains the remaining 1,024.

For $n$ cells per radius, the cell width is $h=R/n$. With zero-based indices $i,j$,
node $1+i+(3n+1)j$ lies at $(ih,-3R+jh)$. Element $1+i+3nj$ belongs to
`Magnet` when $0\le i<n$ and $2n\le j<4n$. The solver holds $A_\phi=0$ on the axis.
The recipe sets $A_\phi=Grz/2$ at the nodes on the other three sides, grouping nodes
with equal prescribed values.

`solve.magnetostatic` integrates the vacuum Maxwell stress over the first layer of air
elements around the magnet. The oracle reads the total axial force on `Magnet` from
`/bodies/0/axial_force` in the reply.

## Mesh refinement

The three runs use the same geometry, material properties and boundary trace. Each
refinement doubles the divisions in both directions and rebuilds the element and
boundary sets using the numbering above. The table gives the forces from the command
recipes. The [solver test](../../../crates/solver/tests/magnetostatic.rs#L500) checks
the same refinement with $M=1$ A/m and $G=\mu_0$ in SI, comparing $F_z/(MVG)$ with one.

| Cells per radius $n$ | Radial × axial cells | Axial force (N) | Signed relative error $e_n=F_n/F-1$ |
|---:|---:|---:|---:|
| 2 | 6 × 12 | 6.494740467731067 | +3.367005% |
| 4 | 12 × 24 | 6.349717010558593 | +1.058885% |
| 8 | 24 × 48 | 6.302754410676457 | +0.311452% |

At eight cells per radius, extending the box to $0\le r\le 5R$, $|z|\le 5R$ gives 6.302775743808097 N. The change is 0.000340% of the reference force.

## Tolerance

Following the [actuator disk case](../lbm-actuator-disk/README.md), fit $e_n=e_\infty+Cn^{-p}$ on the three grids. Each refinement halves the cell width, so

$$
p=\log_2\frac{e_2-e_4}{e_4-e_8}=1.626702,\qquad
e_\infty=e_8+\frac{e_8-e_4}{2^p-1}=-0.046503\%.
$$

The extrapolated error estimates the residual of this fit. The analytic reference remains $2\pi$ N. With Roache's three-grid safety factor (J. Fluids Eng. 116, 405–413, 1994), the fine-grid allowance is

$$
|e_\infty|+1.25|e_8-e_\infty|=0.493947\%.
$$

Rounding up to 0.50% leaves the measured error at 62.3% of the tolerance.
