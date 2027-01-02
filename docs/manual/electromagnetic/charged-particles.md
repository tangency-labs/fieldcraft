# Charged particles

`solve.charged_particles` flies electrons, protons or ions through the electric field between conductors and
the magnetic field of coils: an electron gun, a cathode-ray tube, the column of an electron microscope, an
ion source.

| | |
|---|---|
| **Command** | `solve.charged_particles` |
| **Step procedure** | none: it takes the mesh of the space between the conductors, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | the field of [`solve.electrostatic`](electrostatics.md); Boris's leapfrog, relativistic; closed-form fields of thin coils; space charge by flying the beam and solving the field in turn |
| **Verified by** | `crates/solver/tests/beam.rs`: the fall between plates at 1 kV and 500 kV, the circle in a magnetic field, the cylindrical deflector, the focal length and turn of a thin magnetic lens, the potential of a beam between plates, Child's law between plates and Langmuir and Blodgett's between cylinders; `crates/solver/src/coils.rs`: a coil's field against the Biot–Savart sum |

## Synopsis

Electrons from rest at one plate to another 10 mm away at 2 kV:

```json
[
  {"command": "mesh.block", "params": {"body": "Gap", "kind": "quad4", "divisions": [4, 2],
    "corners": [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]],
    "edges": [{"corners": [1, 4], "name": "left"}, {"corners": [2, 3], "name": "right"}]}},
  {"command": "model.set.create", "params": {"name": "Cathode", "geometry": [{"body": "Gap", "edge": "left"}]}},
  {"command": "model.set.create", "params": {"name": "Anode", "geometry": [{"body": "Gap", "edge": "right"}]}},
  {"command": "solve.charged_particles", "params": {"section": "plane",
    "conductors": [{"set": "Cathode", "potential": 0}, {"set": "Anode", "potential": "2 kV"}],
    "sources": [{"set": "Cathode"}], "path_points": 20}}
]
```

Both land on the anode with 2000 V. A `magnetic_field` of `[0, 0, "50 mT"]` keeps them from it. With
`"sources": [{"set": "Cathode", "space_charge_limited": true}]` the reply's `source_currents` has the most
current that the cathode can give.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `conductors`, `dielectrics`, `section`, `thickness`, `set` | | | the field, as for [`solve.electrostatic`](electrostatics.md) |
| `particle` | `electron`, `proton` or `ion` | `electron` | what flies |
| `atomic_mass` | positive | — | an ion's mass in atomic mass units |
| `charge_number` | a whole number, not 0 | 1 | an ion's charge in elementary charges |
| `sources` | rows, below | — | where the particles start |
| `magnetic_field` | [Bx, By, Bz] | none | a uniform magnetic field |
| `coils` | rows of `center`, `axis`, `radius` and `current` | none | thin circular coils; `axis` is Y when left out, `current` the ampere-turns |
| `steps_per_element` | 1 to 1000 | 20 | the least steps to cross an element |
| `max_steps` | up to 1000000 | 100000 | the most steps of a flight |
| `path_points` | 0, or 2 to 1000 | 0 | the most points of each path in the reply |
| `max_passes` | 1 to 1000 | 50 | the most turns of solving the field and flying a beam with a current |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

A source has a `position`, for one particle, or a `set`, for one from the middle of each of its faces (edges
of a section). `direction` is where it starts to, straight off the surface when left out, and `voltage` the
fall that would give it its speed, 0 when left out. `rays` (1 to 4) sends that many a direction from each
face or edge. At most 10000 particles fly.

A source with a `current` is a steady beam: its particles are rays that share the current by the area each
stands for, and their charge acts on the field. With `space_charge_limited` in its place, a surface sends,
at rest, as much as its own space charge lets it, as a hot cathode does. In a plane section the current is
that of the `thickness`, and of 1 m when that is left out; in an axisymmetric one that of the whole turn.

In a section the particles still move in space. Through an axisymmetric one, Y is the axis: a position off
the XY plane, a skew direction and a coil that is not on the axis are all right. Through a plane one the
field is the same along Z.

A flight ends (`on`) on a `conductor`, a `dielectric` or the mesh's `boundary`. A thin electrode inside the
mesh stops particles too: its faces are a conductor's set. `still` is a particle at rest where nothing
pushes it, `flying` one that used all its steps, and `lost` one whose next element was not found, on a
distorted mesh.

The reply gives for each particle its `start`, `end`, `time`, `velocity`, kinetic energy as a `voltage`, and
`path`; for each set that particles `landed` on, their count, `current` and mean voltage; the `source_currents`, in
the order of `sources`; the `passes`; and `energy_error`.

**Read `energy_error`.** What a particle gains is its charge times the potential it falls through, whatever
its path. The number is the largest difference over all flights, as a share of the energy. When it is
large, refine the mesh where the field changes fast or raise `steps_per_element`.

## Theory

The motion is d(γv)/dt = (q/m)(E + v × B). Each step moves half its time along the velocity, takes the
fields there, gives half the electric push, the magnetic turn and the other half of the push, and moves on
for the other half (Boris 1970; Birdsall and Langdon 1991). It is of second order, and the magnetic turn
changes no particle's energy. A step's speed limit and its acceleration limit are each set to 1/`steps_per_element` of the element's
shortest edge, and the step moves with both the starting and the updated velocity, so its distance is an
estimate of that share, not a strict bound. The turn per step is limited to about that share of a radian.

A step's start and end are checked, not the path between them. In a revolved model a straight drift can pass
inside an inner conductor (a thin wire on the axis, or a small inner radius) and still end in an element
outside it. The step is then accepted with no hit. Keep the step short against the conductor: its radius must
be many times the element's shortest edge over `steps_per_element`, or refine the mesh so that the element
at the conductor is no larger than that.

The electric field is −∇φ inside each element, which jumps from one to the next by the field's own error:
quadratic elements (`quad8`, `tet10`, `hex20`) are far better here than linear ones.

**Space charge.** A ray of current I leaves the charge I Δt at the middle of each step, shared among the
element's nodes by their shape functions. The rays are flown and the field solved with their charge in turn
(Herrmannsfeldt 1988), until no potential changes by more than 10⁻⁴ of the larger of the conductors' potential span and
the largest voltage of a source that carries current (a tracer's voltage does not count). A beam that the field
cannot carry never settles, and is refused; so is one whose charge has no free potential to move (a mesh of plates alone).

A space-charge-limited surface follows Child's law in the element next to it (Child 1911; Langmuir 1913):
J = (4ε₀/9) √(2|q|/m) U^{3/2}/δ², with U the potential across the element, less its beam's share, and δ the
element's depth. The potential near the surface goes as the 4/3 power of the distance, which quadratic
elements follow much better: on 4 elements between plates they give the current to about 0.5 %, linear ones
to 3 %.

A coil is a thin loop, whose field in vacuum is known in closed form (Jackson 1999, §5.5; Simpson et al.
2001). A thick winding is several loops.

## Limitations

- The magnetic field of the beam itself is left out. It pulls a beam together by v²/c² of what the space
  charge pushes it apart: 4 % for electrons at 10 kV, 30 % at 100 kV.
- A space-charge-limited surface sends its particles at rest, by the law for a flat cathode and slow
  particles in the element next to it: keep that element small beside the cathode's radius. The heat of the
  cathode (its spread of speeds, and the current it can give at most) is not in it.
- A ray with a current must land: one that is held in the field for ever is refused.
- The magnetic field is that of coils in vacuum: no iron, no pole pieces, and no field from
  `solve.magnetostatic`.
- The fields are steady.
- Particles that land are gone: no secondary electrons, no scattering. They do not pass through grids.
- A symmetry plane of the mesh ends a flight, as any boundary; only the axis of a section does not.
- Nothing is drawn: the reply has the paths.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/beam.rs` | `CHARGED_PARTICLES` spec, `run` |
| `crates/solver/src/beam.rs` | `solve_beam`, `BeamInput`, `Source`, `Emission`, `Track`, `Fate` |
| `crates/solver/src/coils.rs` | `Coil`, its field |
| `crates/fem/src/electrostatic.rs` | `Electrostatic::locate`, `at`, `shares`, `side_points` |

## References

- J. P. Boris. *Relativistic plasma simulation: optimization of a hybrid code.* Proc. 4th Conf. Numerical Simulation of Plasmas, 3–67, 1970.
- C. K. Birdsall, A. B. Langdon. *Plasma Physics via Computer Simulation.* Adam Hilger, 1991.
- J. D. Jackson. *Classical Electrodynamics.* 3rd ed., Wiley, 1999.
- W. B. Herrmannsfeldt. *EGUN: An Electron Optics and Gun Design Program.* SLAC-331, 1988.
- C. D. Child. *Discharge from hot CaO.* Phys. Rev. (Series I) 32:492–511, 1911.
- I. Langmuir. *The effect of space charge and residual gases on thermionic currents in high vacuum.* Phys. Rev. 2:450–486, 1913.
- I. Langmuir, K. B. Blodgett. *Currents limited by space charge between coaxial cylinders.* Phys. Rev. 22:347–356, 1923.
- H. Busch. *Berechnung der Bahn von Kathodenstrahlen im axialsymmetrischen elektromagnetischen Felde.* Ann. Phys. 386:974–993, 1926.
- J. Simpson, J. Lane, C. Immer, R. Youngquist. *Simple Analytic Expressions for the Magnetic Field of a Circular Current Loop.* NASA/TM-2013-217919, 2001.
