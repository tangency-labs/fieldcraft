# Finite-volume flow

The finite-volume zone solves the lattice's own equations, isothermal and weakly compressible with
p = c_s²ρ, on a body-fitted mesh of hexahedra and wedges. It is the wall zone of the zonal hybrid
with the [lattice Boltzmann solver](lattice-boltzmann.md): the lattice carries the bulk and the wake,
the zone carries the wall layers. The exchange with the lattice is not built yet. This page
describes the zone alone, on the CPU in double precision and on a GPU in single precision.

| | |
|---|---|
| **Commands** | The [finite-volume fluid analysis](finite-volume-analysis.md): `model.fluid_region.*`, the `fluid_fv` step, `solve.fluid` |
| **Solver** | `crates/fv` (f64, CPU); `crates/fv-gpu` (wgpu, WGSL, f32) |
| **Method** | Collocated cell-centred finite volumes; least-squares gradients; a fractional step with Adams–Bashforth 2, a trapezoidal convective corrector and Crank–Nicolson pressure–density coupling; the pressure Helmholtz equation by line-preconditioned Chebyshev iteration |
| **Verified by** | `crates/fv/tests/*.rs` (theory and benchmarks), `crates/fv-gpu/tests/*.rs` (the device against the CPU); the cases are in [Verification](../../verification.md#finite-volume-flow) |

## Synopsis

The zone is a library, reached from Rust. A mesh comes from block meshes (`Mesh::from_blocks`) with
its patch conditions in `Boundaries`. `fieldcraft_fv::step::Solver` steps it on the CPU.
`fieldcraft_fv_gpu::GpuZone::new` takes the same mesh, boundaries, fluid, time step and initial state, plus
the device policy (`FIELDCRAFT_GPU`) and its options, and steps the same scheme on that device. In the app a fluid region and
its finite-volume step reach both ([Finite-volume fluid analysis](finite-volume-analysis.md)): the apps register the GPU zone
as the stepper `solve.fluid` prefers, and the CPU `Solver` is the reference.

## Parameters

| Parameter | Type | Meaning |
|---|---|---|
| `density` | kg/m³ | Reference density ρ_ref |
| `sound_speed` | m/s | Speed of sound c_s, with p = c_s²(ρ − ρ_ref) |
| `viscosity` | m²/s | Kinematic shear viscosity ν; the dynamic viscosity is μ = ρ_ref ν |
| `bulk_viscosity` | m²/s | Kinematic bulk viscosity ν_b; μ_b = ρ_ref ν_b |
| `body_force` | m/s² | Body force per unit mass |
| `dt` | s | Fixed time step. Refused above `Solver::viscous_time_step` |
| `Limits::max_cells` | cells | Default 6 000 000 |
| `Limits::max_steps` | steps | Default 10 000 000 |
| `Limits::max_line_cells` | cells | Longest line of cells, default 1024; a longer walk is split |
| `Limits::max_solve_iterations` | iterations | Chebyshev iterations of one pressure solve, default 10 000 |

Patch conditions (`boundary::Condition`):

| Condition | Imposes |
|---|---|
| `Wall { velocity, spin, about }` | No slip on a wall in rigid motion: velocity + spin × (x − about). `Condition::wall` and `rotating_wall` build the two cases |
| `Inflow { velocity, start }` | The velocity profile at a face centre, a function of x, through its start-up when given (`Start { ramp, gust }`: the profile times ½(1 − cos πt/ramp) plus gust·sin(πt/ramp) until `ramp`); the density is extrapolated from the cell |
| `Outflow { pressure }` | The pressure; the velocity has no normal gradient and the face carries no viscous traction |
| `Port` | The outer faces of a receiver port. Its two cell layers are imposed from outside each step |

Periodic pairs (`mesh::Periodic`) merge matching faces into single faces. Receiver ports are CPU-only:
the GPU zone refuses them as not supported yet. Inflows run on the GPU; the started inflows of one zone
share one ramp time there.

## Theory

The equations are the isothermal Navier–Stokes equations with the lattice's equation of state:

- ∂ρ/∂t + ∇·(ρu) = 0
- ∂(ρu)/∂t + ∇·(ρu⊗u) = −∇p + ∇·τ + ρf, with p = c_s²(ρ − ρ_ref)
- τ = μ(∇u + ∇uᵀ) + (μ_b − 2μ/3)(∇·u)I, the stress with Stokes' hypothesis (`flux.rs`)

The mesh is cell-centred and collocated: ρ and ρu sit at the cell centroids. Each face has an area
vector, the sum of its triangles' vector areas about the vertex mean, and each cell's volume comes
from its tetrahedra about the vertex mean (Ferziger, Perić & Street 2020, §9.6–9.7). Cell areas close
exactly, so a uniform stream is preserved on any hex or wedge mesh (`tests/flows.rs`).

### Gradients

Cell gradients are weighted least squares over the face neighbours, with weights 1/|d|² (Mavriplis
2003). The fit is exact for linear fields wherever the stencil spans three directions. A cell whose
face stencil does not span three directions, a wedge corner at two walls, also takes the cells
that share a node with it (the vertex stencil, Mavriplis 2003, in `LeastSquares`). The difference fit
`DifferenceFit`, which builds the per-cell fit of face differences for the positive face filter, instead
gives a cell short of three directions a zero normal difference on each of its wall faces
(`gradient.rs`). Its walled corner cells recover a pressure gradient exactly where the normal
derivative vanishes on both walls (`tests/walled_wedge.rs`). Viscous face gradients take the interpolated cell gradients with their
component along the line of centres replaced by the two-point difference (Ferziger, Perić & Street
2020, §9.8).

### Convection

The momentum flux through a face is the face mass flux times the arithmetic mean of the two cells'
velocities. This is the kinetic-energy-conserving central form of Morinishi et al. 1998 and Mahesh,
Constantinescu & Moin 2004, which conserves kinetic energy when the mass balance holds. On a
collocated mesh a residual energy error remains from the pressure term (Felten & Lund 2006); the
inviscid Taylor–Green test measures it.

### Time stepping and the pressure

The step is a fractional step (Kim & Moin 1985; van Kan 1986) written for p = c_s²(ρ − ρ_ref):

1. The predictor is Adams–Bashforth 2, Euler on the first step. The pressure gradient is the
   Green–Gauss gradient of the face pressures.
2. The step is repeated with the convective term ½(Cⁿ + C*), where C* is the convection of the
   predicted state. This trapezoidal corrector keeps the acoustic modes from growing: AB2 convection
   amplifies a sound mode by 1 + 4M sin⁴(φ/2) per step at any Δt. The viscous and body forces stay
   AB2.
3. Face mass fluxes are rebuilt every step, F* = interp(m̂)·S − Δt D(p̂)_f. D = a(I − P)² is the
   positive face filter: it acts on the face pressure differences, with P the per-cell fit of those
   differences weighted by the two-point coefficients a. The matrix a(I − P) is symmetric positive
   semi-definite on any mesh, so the filter is a density diffusion. Rhie & Chow 1983's difference of
   the two-point and the interpolated gradients anti-diffuses on skewed cells, so it is not used.
   Choi 1999 carries the flux from step to step; here it is rebuilt each step, since a carried flux's
   gap grows with time.
4. The pressure increment e solves the Crank–Nicolson mass balance, a symmetric positive definite
   system with the same matrix on a fixed mesh at a fixed step:
   (4V/(c_s²Δt²)) e_P + Σ a_f (e_P − e_N) = −(2/Δt) Σ (F* + Fⁿ) − 4V δp̃_P/(c_s²Δt²).
5. The two passes repeat the projection, the second from tⁿ with the first pass's δp. The correction
   is ρⁿ⁺¹ = ρⁿ + δp/c_s² and (ρu)ⁿ⁺¹ = (ρu)ahead − Δt∇(pⁿ + ½δp), so the pressure acts at the
   midpoint.

The viscous term is explicit. Δt is refused above `Solver::viscous_time_step`, the largest viscous
number Δt·max_c λ_c the step accepts: 3/4 of the Adams–Bashforth 2 limit (`VISCOUS_NUMBER_LIMIT`).
The two-pass scheme keeps every root inside the unit circle for that number at convective numbers up
to ½ (`tests/stability.rs`).

### The pressure solve

The Helmholtz equation is solved by Chebyshev iteration (Saad 2003, §12.3, Algorithm 12.1) with the
line preconditioner: block Jacobi over lines of cells walked from each wall face through the
stretched layers (Mavriplis 1998). With A = T + N and every coupling a_f > 0, the spectrum of T⁻¹A
lies in [1 − ρ, 1 + ρ], where ρ = max_c n_c/(M_c + n_c). n_c is the coupling of cell c to other lines
and M_c its mass term. The bound is local, so it does not depend on the mesh size or the wall-normal
aspect ratio. The GPU backend trims each walk to the links the bound needs, which keeps ρ and the
count; the CPU reference keeps the walks. The iteration count is fixed at set-up:

- k = ⌈ln(2/τ)/ln(1/q)⌉, with q = (√κ − 1)/(√κ + 1) and κ = (1 + ρ)/(1 − ρ).
- On the CPU τ = 2⁻⁵³. On the GPU τ is the f32 unit round-off.
- At full f64 precision k ≈ 18.7√κ, so the cap of 10 000 admits κ up to about 2.9·10⁵.

Each solve runs exactly k sweeps, with no inner products, so the solve is the same on every thread
count.

### Receiver ports

A receiver port imposes its two cell layers from outside each step, so the first computed cell's
gradient stencil reads only imposed values (Suss, Mary, Le Garrec & Marié 2023, §III.A and §IV.A).
The imposed velocity and density come from the caller; the increment solved for is zero there.

### Absorbing layers

An absorbing layer (`absorb.rs`) lets sound leave through an inflow or an outflow, which otherwise reflect it. Within
its width W of the face's plane the density and the momentum relax to the far field at one rate σ(d), d the distance
from the plane (damping and cooling at equal rates: Israeli & Orszag 1981):

∂ρ/∂t + ∇·(ρu) = −σ(ρ − ρ_far), ∂(ρu)/∂t + … = −σ(ρu − (ρu)_far).

- **Sound square to the face.** The combinations c_s ρ' ± (ρu)' then each decay on their own, so the layer itself
  reflects nothing, whatever its profile. Sound that crosses it, reflects fully and crosses it again keeps
  R = exp(−2∫σ dd/c_s). For a given R, σ = 3 c_s ln(1/R)/(2W) · (1 − d/W)², averaged over each cell exactly, so the
  layer holds its ∫σ on any mesh.
- **Sound at an angle.** The two directions couple where σ varies, so the layer reflects a little itself (Mani 2012).
  A layer two wavelengths wide returns less than R at 30° for R = 0.1 and 0.01 (`tests/absorbing.rs`). A thinner layer
  or a steeper angle can return more than a small R.
- **In the step.** The relaxation is implicit and inside the projection: with s = σΔt and g = 1/(1 + s), the predicted
  momentum is (ρu)ⁿ + g(Δt R/V − s((ρu)ⁿ − (ρu)_far)), a_f and the pressure force take the factor g, and the mass term
  4V/(c_s²Δt²) the factor 1 + s. A wave e^(iωt) meets σ(1 + i tan(ωΔt/2)) in both equations, so R holds at any Δt,
  also when sound crosses the whole layer in a step.

The far field's velocity rises with the inflow's start-up. The cells in a layer do not hold physical flow.

### Wall force

The force on a wall patch is the sum over its faces of the traction −p n + τ n, with pressure and
friction kept apart (Ferziger, Perić & Street 2020, §9.6). `WallForce` reports the total force and
the moment about a point.

## Algorithm

One call of `Solver::step` (CPU) or one step of `GpuZone` follows the steps above: predictor, face
fluxes, pressure solve, correction, and then the second pass. Every array of a step lives in a work
buffer sized once at set-up, so a step allocates nothing. Threads run on fixed blocks through
`fieldcraft-parallel`, so the result is the same bits on any thread count.

## Output

- `State`: density, momentum per cell and the face mass flux.
- `Solver::mass`, `kinetic_energy`, `face_pressures`, `pressure_solve()` (the line bound ρ and the
  iteration count k) and `wall_force(patches, about)`.
- `GpuZone::advance(steps)` runs steps in submissions of up to 64 steps. `state()` reads the state
  back, `steps_done()` counts the steps, and `dispatches_per_step()` gives the dispatch count.

## GPU step

The device step is the same scheme in single precision (`crates/fv-gpu`).

- **Storage.** Each cell stores four f32 values: its momentum and its density deviation ρ − ρ_ref.
  Face fluxes are f32. Host tables are f64 and are rounded to f32 on upload. The pressure residual is
  written in difference form, so neighbour differences are exact.
- **Layout.** Cells are stored by lines. A chunk of 64 lines is one workgroup's lanes, stored as
  interleaved rows (SELL-C-σ with σ = C, Kreutzer et al. 2014). Lines and the single cells outside
  any line are ordered along a 3-D Hilbert curve, using Skilling's transform (Skilling 2004), 21 bits
  per axis.
- **Dispatches.** One step is nine stencil dispatches (gradients, forces, flux_rhs, pass_gradients,
  pass_predict, pass_convect, flux_rhs, final_flux, final_state) and 2k sweeps of the pressure solve,
  so 9 + 2k dispatches. `flux_rhs` runs twice. A submission carries up to 64 steps; the stability check
  and a cancel take effect between submissions.
- **Determinism.** The same device gives the same bits on every run. Other devices may differ in the
  last bits.
- **Precision check.** Each kernel is compared with a Rust twin that tracks the rounding error of every
  value, and must agree within u·e per entry. The pressure solve is checked against the CPU line
  solve within its stated residual bound. A whole step is checked against the CPU f64
  step.

### Measured cost

| Where | Case | Cost per cell-step | Measured at |
|---|---|---|---|
| CPU, one thread | 32³ periodic box, Taylor–Green | 1.08 µs·core | `measured_cost` at 047aa8bd |
| CPU, 14 threads | 32³ / 48³ periodic box | 1.02 / 0.91 µs | the same run; no speed-up from threads yet |
| NVIDIA GB10, Vulkan | wall shell, 1 048 576 cells, k = 9, Hilbert order | 37.2 ns | at 82526bd8 |
| NVIDIA GB10 | 104³ periodic box, 1 124 864 cells | 38.3 ns | the same |
| NVIDIA GB10 | 48³ periodic box, 110 592 cells | 29.1 ns | the same |

The GPU target is 40 ns per cell-step on the GB10, and the test bar is 1 µs
(`throughput.rs`, `the_step_costs_under_a_microsecond_per_cell`). The measurement tests are on
develop in commit 1cf5b7f2. Per kernel on the GB10, `flux_rhs` and `forces` are the slowest per byte,
at 88–100 GB/s against 234 GB/s for a copy. Hilbert order is faster than a shuffled order for every kernel of the step, by 1.07× (the sweep, 1M box)
to 3.69× (`flux_rhs`, 104³ box), in a profiled GB10 run. Byte reductions in those two kernels are an open follow-up.

## Verification

The cases are listed with their bars in [Verification: finite-volume flow](../../verification.md#finite-volume-flow).
In short:

- **Theory.** A uniform stream on distorted cells; plane Couette and Poiseuille flow; the Taylor–Green
  vortex at second order, and its inviscid energy drift; a plane sound wave's speed, loss and viscous
  decay; Suss et al.'s Gaussian pulse; an absorbing layer's reflection; the stability of skewed cells at several acoustic CFL numbers.
- **Benchmarks.** The lid-driven cavity at Re 100 against Ghia, Ghia & Shin (1982); the Schäfer–Turek
  2D-1 and 2D-2 cylinder in a channel (1996).
- **Known misses,** recorded in the tests and kept as floors or ceilings, so a regression fails:
  - Acoustic loss at 10 points per wavelength: 0.94 % against the 0.1 % bar (the symbol's own value).
  - 2D-1 at n_c = 32: c_L and Δp below their bands (recorded floors 0.0101 and 0.1165).
  - 2D-2 at n_c = 32: c_D,max above its band (recorded ceiling 3.2461).
- **Not asserted.** The five-flow-through vortex test asserts second order only from 100 to 200 cells per
  length. The orders from 25 to 50 (0.73) and from 50 to 100 (1.67) are below it and are not checked.
- **GPU.** Each kernel against its twin; the pressure solve against the CPU line solve; the step
  against the CPU; bit-identity across runs; refusals of inflow and ports; non-finite and cancelled
  runs stop between submissions.

## Limitations

- The coupling with the lattice (receiver ports) is not reached from a command yet.
- No turbulence model, no subgrid model and no wall function. The crate is laminar and wall-resolved.
- The viscous term is explicit: Δt is bounded by the viscous number limit above.
- The GPU zone takes periodic pairs, walls, inflows and pressure outflows. A receiver port or an absorbing layer is
  refused with "not supported yet", and so are started inflows of different start-up times (one ramp per zone).
- The GPU step is single precision and deterministic per device, not across devices.
- The CPU step does not speed up with threads yet (see the measured cost above).
- A grid-scale pressure noise in the lift of the 2D cylinder grows in an open domain over long runs.
  It is not diagnosed (#1344, open), and no test covers it.
- Work and size caps refuse a mesh or a run past them (`Limits`); a pressure solve whose count would
  exceed its cap is refused at set-up.

## Implementation

`crates/fv` (`fieldcraft-fv`, L2):

- `mesh.rs`: face list, areas, volumes, periodic pairs, block meshes.
- `geometry.rs`: face geometry as flat arrays, computed once.
- `gradient.rs`: least-squares gradients and the vertex stencil.
- `lines.rs`: lines of cells, the bound ρ and the Chebyshev count.
- `pressure.rs`: the line solve, Chebyshev iteration, parallel over fixed blocks.
- `flux.rs`: convection, viscous stress, face pressures, the positive face filter.
- `boundary.rs`: conditions, receiver ports and their layers.
- `absorb.rs`: absorbing layers next to open boundaries.
- `step.rs`: the fractional step, `Fluid`, `State`, `Solver`.
- `force.rs`: wall forces and moments.

`crates/fv-gpu` (`fieldcraft-fv-gpu`, L7):

- `layout.rs`: the device order of cells and lines (lanes, interleaved rows, Hilbert order).
- `tables.rs`: host tables in f64 and their packing; the Rust twin of the device step.
- `native.rs`: the device through `fieldcraft-gpu`'s compute registry, buffers and dispatches.
- `zone.rs`: `GpuZone`, the stepping zone.
- `common.wgsl`, `sweep.wgsl`, `check.wgsl`, `project.wgsl`, `explicit.wgsl`: the shader.

## References

- J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed.,
  Springer 2020, doi 10.1007/978-3-319-99693-6.
- J. Kim, P. Moin, J. Comput. Phys. 59:308–323, 1985; J. van Kan, SIAM J. Sci. Stat. Comput. 7:870–891, 1986.
- Y. Morinishi, T. S. Lund, O. V. Vasilyev, P. Moin, J. Comput. Phys. 143:90–124, 1998,
  doi 10.1006/jcph.1998.5962.
- K. Mahesh, G. Constantinescu, P. Moin, J. Comput. Phys. 197:215–240, 2004, doi 10.1016/j.jcp.2003.11.031.
- F. N. Felten, T. S. Lund, J. Comput. Phys. 215:465–484, 2006, doi 10.1016/j.jcp.2005.11.009.
- C. M. Rhie, W. L. Chow, AIAA J. 21:1525–1532, 1983, doi 10.2514/3.8284.
- S. K. Choi, Numer. Heat Transf. A 36:545–550, 1999, doi 10.1080/104077899274679.
- D. J. Mavriplis, AIAA 2003-3986, doi 10.2514/6.2003-3986 (least-squares gradients).
- D. J. Mavriplis, J. Comput. Phys. 145:141–165, 1998, doi 10.1006/jcph.1998.6036 (line preconditioner).
- Y. Saad, *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM 2003, §12.3.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002.
- M. Kreutzer, G. Hager, G. Wellein, H. Fehske, A. R. Bishop, SIAM J. Sci. Comput. 36:C401–C423, 2014.
- J. Skilling, AIP Conf. Proc. 707:381–387, 2004.
- G. Suss, M. Mary, T. Le Garrec, S. Marié, AIAA 2023-3433 (receiver ports; Gaussian pulse; convected vortex).
- M. Israeli, S. A. Orszag, J. Comput. Phys. 41:115–135, 1981 (radiation boundary conditions by damping layers).
- A. Mani, J. Comput. Phys. 231:704–716, 2012 (sponge layers and oblique incidence).
- U. Ghia, K. N. Ghia, C. T. Shin, J. Comput. Phys. 48:387–411, 1982, doi 10.1016/0021-9991(82)90058-4.
- M. Schäfer, S. Turek et al., *Benchmark computations of laminar flow around a cylinder*, 1996,
  doi 10.1007/978-3-322-89849-4_39.

The full entries for the zone's sources are in [Part U of the solver literature](../../solvers/literature.md).
