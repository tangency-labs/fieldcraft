# Ultrasound

`solve.ultrasound` sends a tone burst into a cross-section and follows the waves: the echo of a hole or a far face,
waves along a surface or a plate, a probe in a water bath over a part. The section may hold solids, liquids and holes.

| | |
|---|---|
| **Command** | `solve.ultrasound` |
| **Step procedure** | none: it takes no mesh, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64, threaded) |
| **Method** | Elastodynamic finite integration on a staggered grid, of second order in space and time, with convolutional perfectly matched layers at open sides |
| **Verified by** | `crates/solver/tests/ultrasound.rs`: a line force in an endless solid against its closed form, a plane wave reflected and transmitted at a liquid's bed, the speed of Rayleigh's wave, the balance of the energy in a section with a liquid and a hole; `a_plate_returns_an_echo` |

## Synopsis

A 5 MHz probe 6 mm wide on a steel block 20 mm deep with a drilled hole, listening at the middle of the probe:

```json
[
  {"command": "model.material.create", "params": {"name": "Steel", "density": "7850 kg/m³",
    "elastic": {"type": "isotropic", "young": "210 GPa", "poisson": 0.3}}},
  {"command": "solve.ultrasound", "params": {
    "size": ["40 mm", "20 mm"], "medium": {"type": "material", "material": "Steel"},
    "regions": [{"shape": {"type": "ellipse", "center": ["20 mm", "8 mm"], "radii": ["1 mm", "1 mm"]},
                 "medium": {"type": "hole"}}],
    "source": {"type": "pressure", "side": "top", "from": "17 mm", "to": "23 mm", "pressure": "1 kPa"},
    "frequency": "5 MHz", "duration": "8 us", "sensors": [["20 mm", "20 mm"]]}}
]
```

The hole's echo comes back after 3.7 µs and the far face's after 6.7 µs, at the longitudinal speed of 6.00 km/s.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `size` | [width, height] | — | the section, with its lower left corner at 0 |
| `medium` | `{"type": "material", "material"}` or `{"type": "speeds", "density", "longitudinal", "shear"}` | — | what it is made of: a material's isotropic elasticity and density, or wave speeds; a liquid has no `shear` |
| `regions` | rows of `shape` and `medium` | none | other media, and holes (`{"type": "hole"}`); later rows cover earlier ones |
| `shape` | `{"type": "rectangle", "corner", "size"}` or `{"type": "ellipse", "center", "radii", "angle"}` | — | a region's outline; `angle` in degrees |
| `sides` | `left`, `right`, `bottom`, `top`: `free`, `absorbing` or `symmetry` | left and right absorb, the others are free | what is at the section's sides |
| `source` | `{"type": "pressure", "side", "from", "to", "pressure"}` or `{"type": "force", "at", "force"}` | — | the burst: on part of a free side, or per length at a point |
| `frequency`, `cycles` | positive; 1 to 1000 | —; 3 | the tone burst, in a Hann window |
| `duration` | positive | — | the time to follow the waves for |
| `sensors` | up to 100 points | none | where the waves are read |
| `history_points` | 2 to 20 000 | 1000 | most readings of each sensor |
| `field` | 0, or 2 to 500 | 0 | most points each way of the final speeds |
| `cells_per_wavelength` | 5 to 200 | 20 | least cells in the shortest wavelength |
| `threads` | | | as for `solve.static`; the result is the same for any number |

The reply gives the readings' `time`; for each of the `sensors` its `velocity` [x, y], its `pressure` in a liquid, and
the `peak` speed of all steps with its time; `energy_left`, the share of the source's work still in the section and its absorbing layers; the
`field` if asked for; and the grid: the shortest `wavelength`, the `cells`, a `cell`'s size, the `steps` and `slowing`.

**Choosing the grid.** `slowing` is the share by which the grid slows the shortest wave, about 0.4 % at 20 cells
in a wavelength. Over a path of N wavelengths that wave comes N · `slowing` cycles late. It falls with the square of the
cells. The work grows with their cube.

## Theory

The section is that of a long body (plane strain):

```text
ρ ∂v/∂t = ∇·σ + f,   ∂σ/∂t = λ (∇·v) I + μ (∇v + ∇vᵀ)
```

with λ + 2μ = ρc_L² and μ = ρc_T². The velocities are on the sides of the cells, the normal stresses in their middles and
the shear stress at their corners (Virieux 1986). Integrating over the volume about each gives the material there
(Fellinger et al. 1995): the mean density of two cells, and the harmonic mean of μ over four (Moczo et al. 2002), 0
beside a liquid or a hole. Faces between media, free faces and holes follow from that without conditions of their own.

The time step is 0.9 of the longest stable one, 1/(c√(1/hₓ² + 1/h_y²)) for the fastest wave, which holds for any
arrangement of the media. The grid neither makes nor loses energy.

At an absorbing side 20 more cells take the waves in (Roden and Gedney 2000; Komatitsch and Martin 2007).

## Limitations

- Two dimensions: a probe is a strip and a round hole a long bore, so beams spread and echoes fade less than in space.
- Isotropic media without damping or grain scatter.
- Curved outlines and slanted faces are stairs of cells, which scatter a little; take more cells in a wavelength.
- A surface wave is slowed more than `slowing` says: in aluminium at 1 MHz by 0.9 % at 20 cells in a wavelength and 0.2 % at 40.
- A region thinner than a cell may be missed.
- The probe is a pressure that acts evenly, without its own mass, delay or angle.
- The section is drawn from rectangles and ellipses, not yet taken from the design's geometry.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/ultrasound.rs` | `ULTRASOUND` spec, `run` |
| `crates/solver/src/ultrasound.rs` | `solve_ultrasound`, `WaveInput`, `Region`, `Source`, `WaveResult` |

## References

- J. Virieux. *P-SV wave propagation in heterogeneous media: velocity-stress finite-difference method.* Geophysics 51:889–901, 1986.
- P. Fellinger, R. Marklein, K. J. Langenberg, S. Klaholz. *Numerical modeling of elastic wave propagation and scattering with EFIT.* Wave Motion 21:47–66, 1995.
- P. Moczo, J. Kristek, V. Vavryčuk, R. J. Archuleta, L. Halada. *3D heterogeneous staggered-grid finite-difference modeling of seismic motion with volume harmonic and arithmetic averaging of elastic moduli and densities.* Bull. Seismol. Soc. Am. 92:3042–3066, 2002.
- J. A. Roden, S. D. Gedney. *Convolution PML (CPML).* Microw. Opt. Technol. Lett. 27:334–339, 2000.
- D. Komatitsch, R. Martin. *An unsplit convolutional perfectly matched layer improved at grazing incidence for the seismic wave equation.* Geophysics 72:SM155–SM167, 2007.
- F. Collino, C. Tsogka. *Application of the perfectly matched absorbing layer model to the linear elastodynamic problem in anisotropic heterogeneous media.* Geophysics 66:294–307, 2001.
- G. Eason, J. Fulton, I. N. Sneddon. *The generation of waves in an infinite elastic solid by variable body forces.* Phil. Trans. R. Soc. A 248:575–607, 1956.
