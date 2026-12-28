# NAFEMS FV4: cantilever with off-centre point masses, free vibration

Our model of the published problem: a cantilever 10 m long with a solid round section 0.5 m in
diameter, E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³. Masses of 10 000 kg and 1000 kg sit 2 m to either
side of its tip on rigid arms, which are rigid connectors to two reference points here.

The unequal masses move the centre of mass off the axis, so bending and torsion couple, and the
first two frequencies nearly coincide. The case tests rigid connectors with offsets, point masses
away from the structure and close eigenvalues.

The beams are Euler–Bernoulli (`beam2`): the published values follow that theory.

| Mesh | f₁ | f₂ | f₃ | f₄ | f₅ | f₆ |
|---|---:|---:|---:|---:|---:|---:|
| 5 beam2 | 1.7233 | 1.7268 | 7.4135 | 9.9751 | 18.1867 | 27.0008 |
| 10 beam2 (this case) | 1.7233 | 1.7268 | 7.4134 | 9.9748 | 18.1819 | 26.9864 |
| 40 beam2 | 1.7233 | 1.7268 | 7.4134 | 9.9748 | 18.1816 | 26.9855 |
| 10 beam3, Timoshenko | 1.722 | 1.725 | 7.410 | 9.947 | 18.044 | 26.690 |
| NAFEMS | 1.723 | 1.727 | 7.413 | 9.972 | 18.155 | 26.957 |

With shear deformation the higher modes drop by up to 1 %: a difference of theory, not of mesh.

The arms' length and the section are in figures only in the source we could read. We took 2 m and
0.5 m, and the six frequencies confirm them.

```sh
cargo xtask oracle --case nafems-fv4
```
