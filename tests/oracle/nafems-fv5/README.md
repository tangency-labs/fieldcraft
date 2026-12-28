# NAFEMS FV5: deep simply supported beam, free vibration

Our model of the published problem: a beam 10 m long with a 2 m × 2 m section (L/h = 5),
E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³, in ten `beam3` Timoshenko elements with consistent mass.
End A holds the three translations and the twist, end B the two transverse translations.

The nine modes are bending in pairs (1–2, 5–6, 8–9), torsion (3, 7) and stretching (4). The
torsional modes test the section's torsion constant (0.1406 b⁴ for a square), and the bending ones
shear deformation and rotary inertia.

| Mesh | f₁, f₂ | f₃ | f₄ | f₅, f₆ | f₇ | f₈, f₉ |
|---|---:|---:|---:|---:|---:|---:|
| 5 beam3 | 42.657 | 71.197 | 125.001 | 148.714 | 213.700 | 287.814 |
| 10 beam3 (this case) | 42.646 | 71.196 | 125.000 | 148.187 | 213.595 | 283.770 |
| 20 beam3 | 42.645 | 71.196 | 125.000 | 148.152 | 213.589 | 283.488 |
| NAFEMS | 42.650 | 71.200 | 125.00 | 148.15 | 213.61 | 283.47 |

Proposed and first run by @flexcut (#707).

```sh
cargo xtask oracle --case nafems-fv5
```
