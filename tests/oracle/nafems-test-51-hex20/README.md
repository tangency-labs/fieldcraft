# NAFEMS Test 51: deep simply supported solid beam, free vibration

Our model of the published problem: a solid beam 10 m long with a 2 m × 2 m section,
E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³, in 5 × 1 × 1 `hex20` with full integration and consistent
mass. One lower end edge is held along the beam and vertically, the other vertically, and one side
face across the beam, so the modes stay in the vertical plane.

NAFEMS gives two sets of numbers: a reference solution f_r, and a target for each mesh. **This case
compares with the target of its own mesh.**

| Mode | FieldCraft | NAFEMS target, this mesh | Difference | NAFEMS f_r |
|---|---:|---:|---:|---:|
| 1 | 38.268 | 38.821 | −1.4 % | 38.200 |
| 2 | 87.659 | 88.451 | −0.9 % | 85.210 |
| 3 | 157.492 | 159.34 | −1.2 % | 152.23 |
| 4 | 259.003 | 259.20 | −0.1 % | 245.53 |
| 5 | 306.010 | 307.92 | −0.6 % | 297.05 |

## Refining the mesh goes below f_r, and never stops

| Mesh, hex20 | f₁ | f₂ | f₃ | f₄ | f₅ | 1/f₁² |
|---|---:|---:|---:|---:|---:|---:|
| 5 × 1 × 1 | 38.268 | 87.659 | 157.492 | 259.003 | 306.010 | |
| 10 × 2 × 2 | 37.125 | 80.238 | 147.092 | 235.053 | 289.432 | 7.256 × 10⁻⁴ |
| 20 × 2 × 4 | 36.267 | 74.929 | 139.837 | 218.532 | 280.254 | 7.603 × 10⁻⁴ |
| 40 × 2 × 8 | 35.464 | 70.663 | 133.511 | 205.075 | 274.318 | 7.951 × 10⁻⁴ |

The supports are lines, without area. A force spread along a line on an elastic solid presses it in
by an amount that grows with the logarithm of the distance (Flamant's solution; S. P. Timoshenko,
J. N. Goodier, *Theory of Elasticity*, 3rd ed., 1970, §36), without limit at the line itself. A mesh
resolves that down to its element size, so every halving adds the same flexibility: 1/f₁² grows by
3.47 × 10⁻⁵ and then by 3.48 × 10⁻⁵ s². The frequencies fall towards zero, very slowly, and the
continuum problem has no solution to converge to. That is why this case is tied to one mesh, and it
is not a defect of the elements.

The linear bricks of the same test are left out. With 10 × 1 × 3 `hex8` FieldCraft gives 40.721,
88.664, 164.333, 275.220 and 306.630 Hz against targets of 42.881, 93.817, 170.67, 286.12 and
318.86 Hz, 4 to 6 % apart, and we have no reason to offer for a tolerance that wide.

Proposed and first run by @flexcut (#707).

```sh
cargo xtask oracle --case nafems-test-51-hex20
```
