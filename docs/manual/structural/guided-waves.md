# Guided waves

`solve.guided_waves` gives the dispersion curves of the waves a flat plate guides along itself: at
each frequency which Lamb and shear-horizontal waves exist, their wavelengths, and how fast their
phase and their energy travel. The plate is a layup of bonded elastic layers, isotropic or
orthotropic, each turned about the normal. It takes a layup and materials: no mesh and no step.

Use it to choose the frequency and the mode of an ultrasonic inspection, to know how fine a
transient mesh has to be (elements per wavelength of the slowest wave), or to read arrival times.

## Synopsis

```json
{"command": "solve.guided_waves", "params": {
  "layers": [
    {"material": "CFRP", "thickness": "0.125 mm", "angle": 0},
    {"material": "CFRP", "thickness": "0.125 mm", "angle": 90},
    {"material": "CFRP", "thickness": "0.125 mm", "angle": 0}
  ],
  "max_frequency": "2 MHz", "frequency": "300 kHz"
}}
```

## Parameters

| Parameter | Meaning |
|---|---|
| `layers` | From the bottom face to the top one, 1 to 64: `material` (an elasticity and a density), `thickness`, `angle` (degrees from the plate's x axis to the material's axis 1, about the normal; default 0) |
| `max_frequency` | The curves run up to it |
| `direction` | The direction the wave travels in, degrees from the plate's x axis; default 0 |
| `frequency` | Also list the waves at this frequency, each found where a curve passes it from one wavenumber step to the next (see [Limitations](#limitations)) |
| `points` | Even wavenumber steps along the curves, 2 to 400; default 50 |
| `branches` | The most branches listed, those of the lowest cut-off frequencies; default 20, at most 200 |
| `threads` | As for the other solvers |

## Theory

A wave u = U(z) e^{i(kx − ωt)} along x is exact in the plane; only the thickness is discretised
(semi-analytical finite elements, Hayashi, Song & Rose 2003; Bartoli et al. 2006). With u_z = i w,
the strains are ε_xx = k u_x, ε_zz = w′, γ_xy = k u_y, each times i, and γ_xz = u_x′ − k w,
γ_yz = u_y′. Material axis 3 being the normal, the two sets do not couple, and the virtual work gives
the real symmetric eigenproblem

K(k) U = ω² M U

at each wavenumber k = 2π/λ. The faces are free of traction and the layers are perfectly bonded: both
follow from the virtual work, with nothing to impose.

**Elements.** Fourth-degree elements on the Gauss–Lobatto–Legendre points with quadrature at the same
points (Patera 1984; for plates, Gravenkamp, Song & Prager 2012), so M is diagonal.

**Group velocity.** c_g = dω/dk = Uᵀ (dK/dk) U / (2ω Uᵀ M U), from the mode itself, not from
differences along the curve. It is the component of the energy velocity along the wave's direction;
in an anisotropic plate the energy may also drift sideways, which is not reported.

**Names.** When in-plane shear is coupled with nothing else, the shear-horizontal waves (`SH`) are
apart from the Lamb waves. A layup that mirrors about its midplane is solved on its upper half, for the
symmetric waves (`S`, w = 0 at the midplane) and for the antisymmetric ones (`A`, u_x = u_y = 0).

| Layup | Uncoupled | Coupled (plies off the wave's axes) |
|---|---|---|
| Mirrors about its midplane | `S0…`, `A0…`, `SH0…` | `S0…`, `A0…` |
| Does not | `L0…`, `SH0…` | `M0…` |

The number is the order by frequency within the family at each wavenumber (`SH` counts both
symmetries). In a coupled layup a shear-horizontal wave is numbered with the others: the slow in-plane wave is
then `S0` and the fast one `S1`.

## Algorithm

1. Neighbouring layers of one material and angle are merged; the layup is checked for a midplane.
2. Each layer starts with one element per wavelength of its slowest shear wave at the highest
   frequency.
3. The end of the sweep is the wavenumber at which the slowest branch reaches the highest frequency,
   by doubling and bisection.
4. The elements are halved until halving them again moves no frequency by more than 1e-6 of the
   highest (`mesh_change`). This is looked at for the branches up to the highest frequency at the start
   and the middle of the sweep, and where the slowest branch of each family leaves it: it is a check at
   those wavenumbers, not a bound on every point.
5. A dense symmetric eigenproblem per wavenumber and family, on the threads.
6. Where a branch crosses the highest frequency, or the one listed, its wavenumber is found by
   Newton's method on the group velocity, kept inside the step by bisection.

## Output

`thickness`, `symmetric`, `coupled`, `max_wavenumber`, `elements` (over the half thickness when
`symmetric`), `mesh_change`, `branches_found`, `branches` (`name`, `cutoff`, `points` with
`wavenumber`, `frequency`, `phase_velocity`, `group_velocity`) and, with `frequency`, `at_frequency`:
the waves found there with their `wavelength`, the shortest first (two crossings within one wavenumber step are missed). A negative group velocity is a backward
wave: its energy travels against its phase. At zero wavenumber, where a branch starts, `phase_velocity` and
`wavelength` are null: the motion is the same all along.

## Worked example

A 1 mm aluminium plate (E = 70 GPa, ν = 0.33, ρ = 2700 kg/m³) at 1 MHz carries three waves:

| Wave | Wavelength (mm) | Phase velocity (m/s) | Group velocity (m/s) |
|---|---|---|---|
| `A0` | 2.327 | 2327 | 3137 |
| `SH0` | 3.122 | 3122 | 3122 |
| `S0` | 5.309 | 5309 | 5119 |

The next one, `A1`, starts at c_T/2h = 1.56 MHz, so an inspection below that frequency has only these
three to tell apart.

## Verification

`crates/solver/tests/guided.rs`:

- every Lamb wave of an aluminium plate up to 8 MHz·mm is a root of the Rayleigh–Lamb equation to
  1e-5 of its frequency, and every shear-horizontal one is ω² = c_T² (k² + (nπ/h)²);
- the cut-offs are the thickness resonances n c_T/2h and n c_L/2h;
- the shear-horizontal waves of a steel layer on an aluminium one satisfy the two-layer equation;
- long waves are those of plate and lamination theory: bending with D₁₁ (and D₁₁ − B₁₁²/A₁₁ for a
  layup that does not mirror), and the in-plane waves with A₁₁, A₁₆, A₆₆;
- the group velocity is the slope of the curve; cutting a plate into layers of its own material,
  turning an isotropic one, or solving a symmetric layup whole changes nothing.

## Limitations

- Flat plates: no pipes, rods, rails or curved plates.
- No damping and no fluid on the faces, so no attenuation and no leaky waves.
- Every layer's material axis 3 is the plate's normal.
- A layer thinner than 1e-4 of the plate, or a plate that needs more than 1600 unknowns over its
  thickness, is refused.
- Two crossings of the listed frequency within one wavenumber step are missed: near the lowest
  frequency of a branch that first falls (such as `S1` in many metals), raise `points`.
- A material's constant elasticity and density are used, not its temperature tables or plasticity.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/guided.rs` | the command |
| `crates/solver/src/guided.rs` | `solve_guided_waves`, `rotated` |
| `crates/solver/src/eigen.rs` | `symmetric_eigen` |

## References

- T. Hayashi, W.-J. Song, J. L. Rose. *Guided wave dispersion curves for a bar with an arbitrary cross-section, a rod and rail example.* Ultrasonics 41(3):175–183, 2003.
- I. Bartoli, A. Marzani, F. Lanza di Scalea, E. Viola. *Modeling wave propagation in damped waveguides of arbitrary cross-section.* Journal of Sound and Vibration 295(3–5):685–707, 2006.
- H. Gravenkamp, C. Song, J. Prager. *A numerical approach for the computation of dispersion relations for plate structures using the Scaled Boundary Finite Element Method.* Journal of Sound and Vibration 331(11):2543–2557, 2012.
- A. T. Patera. *A spectral element method for fluid dynamics: laminar flow in a channel expansion.* Journal of Computational Physics 54(3):468–488, 1984.
- K. F. Graff. *Wave Motion in Elastic Solids.* Dover, 1991.
- J. D. Achenbach. *Wave Propagation in Elastic Solids.* North-Holland, 1973.
- R. M. Jones. *Mechanics of Composite Materials*, 2nd ed. Taylor & Francis, 1999.
