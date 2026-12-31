# Finite-volume fluid analysis

A fluid region is fluid filling the cells of the model's own hexahedral and wedge mesh, solved by the
[finite-volume flow solver](finite-volume.md): a body-fitted mesh resolves the wall layers that the
[lattice](lattice-boltzmann.md)'s cubic cells cannot reach affordably. You mesh the flow region, name
its boundaries by picking faces, check the case, solve it on the GPU (the CPU is the reference), and
look at its fields, wall forces, Strouhal number, probes and animation, like any solved step.

| | |
|---|---|
| **Commands** | `model.fluid_region.create`, `.edit`, `.delete`, `.boundary`, `.check`; the step procedure `fluid_fv`; `solve.fluid`; `results.fluid.forces`; `results.contour`, `results.frame`, `results.animate`, `results.xy`, `results.export.vtu`, `results.export.csv`, `solve.probe` |
| **Model** | `crates/model/src/fluid_regions.rs` (`FluidRegion`), `crates/model/src/steps.rs` (`FluidFv`) |
| **Solver** | `crates/engine/src/fv/` (the case and the run), `crates/fv` (CPU, f64), `crates/fv-gpu` (GPU, f32) |
| **Sample** | `cylinder-wake`: air past a 10 mm cylinder at Re 100 |
| **Verified by** | `crates/engine/src/fv/*.rs` and `crates/engine/src/cmd/fluid_region.rs`, `fluid_forces.rs` tests; the sample's nightly Strouhal test |

## Synopsis

```json
[
  {"command": "model.material.library.add", "params": {"entry": "air"}},
  {"command": "model.fluid_region.create", "params": {"name": "Wake", "material": "air",
    "boundaries": [
      {"faces": [{"body": "Air", "face": "F1:-x"}], "condition": {"type": "inflow", "velocity": [0.15, 0, 0], "gust": 0.05}},
      {"faces": [{"body": "Air", "face": "F1:+x"}], "condition": {"type": "outflow", "pressure": 0}}]}},
  {"command": "model.step.create", "params": {"name": "Flow",
    "procedure": {"type": "fluid_fv", "domain": "Wake", "end_time": 10, "frames": 50}}},
  {"command": "model.fluid_region.check", "params": {"step": "Flow"}},
  {"command": "solve.fluid", "params": {"step": "Flow"}},
  {"command": "results.fluid.forces", "params": {"step": "Flow"}}
]
```

Numbers are in the display units (`model.units`); the model stores SI.

## The workflow

1. **Mesh the flow region** with hexahedra (or wedges): the body that is the fluid, partitioned into
   blocks round each obstacle (an O-grid round a cylinder) and meshed with `mesh.hex.blocks`, edge seeds
   setting the wall spacing (`mesh.seed.edge` with a bias toward the wall). A mesh one cell deep between
   two parallel planes is a two-dimensional case.
2. **Fluid region** (Loads & BCs › Flow): the fluid material (a density and a Newtonian viscosity) and the
   boundary rows, each a list of faces picked in the view and a condition. Faces no row names are walls at
   rest. Two-dimensional cases pair their front and back faces automatically (depth `auto`).
3. **Check** (`model.fluid_region.check`): what the solver will meet, row by row with ok, warn or error.
4. **Step**: Steps › New › Fluid (finite volume): the region and the end time are all it needs.
5. **Solve**: the run shows what the solver is doing while it runs (below) and ends with the results.
6. **Results**: vorticity on the mesh at the last frame first; the frames, the forces card with drag, lift
   and the Strouhal number, the histories, probes and exports.

## Parameters

### Fluid region

| Field | Value | Default | Meaning |
|---|---|---|---|
| `material` | material name | required | A density and a Newtonian viscosity (`fluid: {"type": "newtonian"}`); other fluid laws are refused |
| `bodies` | body names | every hex8 and wedge6 element | The cells; a body names its partition cells too |
| `boundaries` | rows `{faces, condition}` | none: every boundary face a wall | Conditions below; a face named in two rows is refused |
| `periodic` | `[{a: faces, b: faces}]` | none | Explicit periodic pairs (at most three); `b` is `a` moved by the translation between their centres |
| `layers` | rows `{face, width, reflection, reference_velocity}` | none | Absorbing layers next to flat inflow and outflow faces, one per face (below) |
| `depth` | `auto` or `three_dimensional` | `auto` | `auto`: a mesh one cell deep is 2D, its two plane faces paired periodic |
| `initial_velocity` | velocity | at rest | The field at t = 0 |
| `acceleration` | acceleration | none | A body force per mass (gravity, a pressure gradient) |
| `mach` | 0 < Ma ≤ 0.3 | 0.01 | The artificial sound speed's Mach number, c_s = U/Ma: the compressibility error is O(Ma²) |

| Condition | Fields | Meaning |
|---|---|---|
| `wall` | | No slip at rest |
| `moving_wall` | `velocity` | No slip, sliding |
| `rotating_wall` | `spin` (rad/s along the axis), `about` (a point) | No slip, turning |
| `inflow` | `velocity`, `gust` (0 < g ≤ 0.5, optional) | A uniform velocity, raised over the start-up ramp; `gust` adds a sideways half sine of that fraction of the speed over the ramp, so a symmetric flow starts shedding |
| `outflow` | `pressure` | The gauge pressure; the flow leaves with no normal velocity gradient |

An **absorbing layer** (`model.fluid_region.absorbing_layer`) lets the start-up's sound leave instead of ringing between
the open boundaries. Within `width` of the face the flow is pulled toward the far field: at an inflow, the inflow's own
velocity and the outflow's pressure (outflows at different pressures are refused there); at an outflow, `reference_velocity` and the outflow's pressure. `reflection` is the
fraction of a sound wave's amplitude, square to the face, that comes back. For sound at an angle make the layer about
two wavelengths wide. The cells inside it are not physical flow, so keep walls, probes and the wake you measure out of
it. The CPU solves a region with layers; the GPU backend does not take them yet
([method](finite-volume.md#absorbing-layers)).

### Finite-volume step (`fluid_fv`)

| Field | Value | Default | Meaning |
|---|---|---|---|
| `domain` | region name | required | The region it solves |
| `end_time` | time | required | Simulated time |
| `time_step` | time | the largest stable | Left out: the smaller of the viscous limit (`Solver::viscous_time_step`) and a convective number of ½ at twice the reference speed |
| `frames` | 1–1000 | 10 | Fields kept, evenly from `frames_from` to the end, the initial field included when it is 0 |
| `frames_from` | time | 0 | Where the kept frames start |
| `ramp` | time | nine acoustic periods | The inflows rise as ½(1 − cos πt/T); nine quarter-wave periods 4L/c_s of the region leave that mode 0.3 % of U |
| `reference` | `{speed, length, depth}` | 2D: the inflow speed, the walls' extent across the flow, the depth | Force coefficients C = F / (½ρU²LD); 3D without it: forces only |
| `probes` | points | none | The fields at the cell nearest each point, at every history sample |
| `vorticity_range` | multiple of U/D | none | The vorticity contour's saved range, ±this × U/D; a display setting that leaves the result current |

Frames are what replay shows and what the file stores: each holds the velocity, pressure and vorticity of every cell
(about 20 bytes a cell). To follow a vortex across a shedding period, keep 8 or more frames per period (the period is
D/(St·U)); to save space, keep fewer, or set `frames_from` to start them where the flow has developed.

`solve.fluid {"step", "backend": "gpu" | "cpu", "max_steps", "threads"}`: without `backend` the GPU
takes the step when one is found and it supports the case, else the CPU, with a `notice` saying why.
The reply gives the backend, cells, steps, time step, sound speed, Mach number, the stop reason, each
wall's last force with C_d and C_l, the Strouhal number, the warnings, the wall time and the
nanoseconds per cell-step.

## While it runs

The solve reports into its job's live record (`job.status` → `live`, the same in the app and headless):
simulated time against the end, steps, cells, the device; the pressure solve's line bound and sweeps
per solve, the viscous and Mach numbers; at every history sample the drag and lift coefficients, the
kinetic energy, the mass drift and the largest convective number, and the Strouhal number once the lift
has shed three whole periods; the vorticity at every kept frame (`job.preview`); warnings as they happen
(the convective number past ½, a mass drift larger than Ma², speeds past twice the reference) and the
stop reason. The record has a format version (`Live::from_wire`), so a host can show another host's.

## Results

| What | Command | Meaning |
|---|---|---|
| Fields | `results.contour {"field": "vorticity" \| "velocity" \| "velocity_x" … \| "pressure"}` | Cell values averaged at the nodes of the mesh; vorticity is the component along the depth in 2D, the magnitude in 3D |
| Frames | `results.frame`, `results.animate` | The kept frames by index or time, played in order |
| Forces | `results.fluid.forces {"step", "walls", "from"}` | Per wall group: the last force, C_d and C_l statistics from the end of the ramp, and the Strouhal number fD/U from the lift's strongest line |
| Histories | `results.xy {"y": {"history": "c_d" \| "c_l" \| "force_x" …, "wall": …}}`, `{"y": {"probe": k, "field": …}}` | Against time |
| Probe | `solve.probe {"step", "points" \| "nodes", "frame"}` | The cell nearest each point or node (a click probes the node) |
| Streamlines | `results.streamlines {"seeds"?, "count"?}` | Traced through the cells of the frame shown, from the inflow by default; each line says why it stopped. A view setting: not saved in the file, drawn again from the result |
| Slice | `results.slice {"axis", "position"}` or `{"normal", "origin"?}` | The cells cut on a plane, coloured by the contour's field averaged at the nodes; the faces of the cells are not drawn while it shows. First normal to the horizontal axis across the flow, through the middle. `results.export.vtu {"slice": true}` writes it as triangles with the fields as point data |
| Export | `results.export.vtu`, `results.export.csv {"what": "forces" \| "probe"}` | Cells with velocity, pressure and vorticity per frame (ParaView); the histories as CSV |

The Strouhal number is the frequency of the lift's strongest line, the sinusoid that fits the most of its
variance (the least-squares periodogram: Lomb 1976, Scargle 1982), searched below the history's Nyquist
frequency (Shannon 1949) and below the domain's acoustic limit c/(4d), d the diagonal of the mesh's box: a
faster oscillation cannot be told from the weakly compressible model's own acoustic modes. It is reported
only when the line spans at least three whole periods, is not at the edge of the band searched, stands out
of white noise at five standard deviations (Fisher's test, 1929) and has an amplitude above single
precision's resolution of the force, since a smaller one cannot be represented by the f32 GPU backend.
`power` is the share of the lift's variance in the line; `why` says which of these refused a lift. A
shedding faster than the acoustic limit needs a lower Mach number.

## The cylinder-wake sample

`file.sample {"name": "cylinder-wake"}` (the start page's card) opens air at 20 °C past a 10 mm cylinder
at Re = UD/ν = 100: a 600 × 400 × 1 mm plate (x/D −20 to 40, y/D ±20) cut into 23 blocks, an O-grid of
32 cells per quarter circle with its first cell 0.0195 D off the wall, 25,556 hexahedra one cell deep;
uniform inflow on the upstream and lateral sides with a 5 % start-up gust, a pressure outflow, and 150
D/U of flow keeping 8 frames per shedding period from the start (about 200 frames), so replay shows the start-up, the
street forming and the settled street; the vorticity contour opens at its saved range, ±3 U/D. Its nightly test checks the Strouhal number against
Williamson's fit (J. Fluid Mech. 206, 1989, eq. 6: 0.1644 at Re 100) within 2.3 %, the spread between
two converged discretisations of this flow (Behr, Hastreiter, Mittal & Tezduyar 1995, Table 4); the
sample's lateral boundaries are 20 D away, past the 8 D beyond which they move St by less than 1 %
(same paper, p. 313).

## Limitations

- Isothermal Newtonian fluid, laminar and wall-resolved: no heat, no turbulence model.
- No slip (symmetry) wall yet (#1378); a far field is an inflow.
- Meshing a 2D case needs the block partition and seeds; a one-command 2D flow mesh is #1377.
- Receiver ports (the coupling with the lattice) are not on the GPU and not in the app.
- The GPU backend is single precision; the CPU is the f64 reference, deterministic bit for bit.

## Implementation

- `crates/engine/src/fv/case.rs`: the case from the model (cells, patches, 2D pairing, derived settings).
- `crates/engine/src/fv/run.rs`: the run (backend choice, schedule, histories, frames, the live record).
- `crates/engine/src/fv/fields.rs`: cell values at the nodes, the nearest-cell probe.
- `crates/engine/src/cmd/fluid_region.rs`, `fluid_forces.rs`: the commands.
- `crates/engine/src/sample/cylinder_wake.rs`: the sample.
- `crates/fv/src/result.rs`, `shedding.rs`, `backend.rs`: the result, the Strouhal estimate, the stepper.

## References

- C. H. K. Williamson, *Oblique and parallel modes of vortex shedding in the wake of a circular cylinder
  at low Reynolds numbers*, J. Fluid Mech. 206:579–627, 1989.
- M. Behr, D. Hastreiter, S. Mittal, T. E. Tezduyar, *Incompressible flow past a circular cylinder:
  dependence of the computed flow field on the location of the lateral boundaries*, Comput. Methods
  Appl. Mech. Engrg. 123:309–316, 1995.
- C. E. Shannon, *Communication in the presence of noise*, Proc. IRE 37:10–21, 1949.
- N. R. Lomb, *Least-squares frequency analysis of unequally spaced data*, Astrophys. Space Sci. 39:447, 1976.
- J. D. Scargle, *Studies in astronomical time series analysis. II. Statistical aspects of spectral analysis of
  unevenly spaced data*, Astrophys. J. 263:835, 1982.
- M. Zechmeister, M. Kürster, *The generalised Lomb-Scargle periodogram*, Astron. Astrophys. 496:577, 2009.
- R. A. Fisher, *Tests of significance in harmonic analysis*, Proc. R. Soc. A 125:54–59, 1929.
