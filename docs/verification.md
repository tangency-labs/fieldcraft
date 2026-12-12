# Verification and validation

Every solver capability is checked against three kinds of reference, and every accepted result is
frozen so it cannot drift.

| Kind | What it checks | Sources |
|---|---|---|
| Theory | The code solves the equations right | Closed-form solutions (beams, plates, Lamé, Kirsch, waves, shocks, Poiseuille…), patch tests, convergence rates, mesh invariants |
| Experiment | The model predicts reality | Measurements published in papers and reports (Taylor bar, cavity and cylinder flows, FSI experiments…) |
| Standard benchmarks | The code agrees with the published targets of standard problems | NAFEMS benchmarks, MacNeal–Harder and other published standard problems and reference solutions. Values openly published in benchmark reports and guides (ESRD, vendors' benchmark guides) may be cited; we never run the product that made them |

Rules:
- Each case is **our own model** of the problem, built from the published description (geometry,
  material, loads, boundary conditions). We never run a commercial product and never copy its
  input files, manual text or figures; only the published numbers are used, with a citation.
- Closed-source or non-permissively licensed software is never used to verify a result,
  brute-force a value or decide behaviour. Results a contributor shares from their own
  commercial licence are a cross-check in the discussion, never a reference value (AGENTS.md).
- Each case lives in `tests/oracle/<case>/`:
  - `recipe.json` — the model as FieldCraft commands (or a SolidCraft recipe for geometry);
  - `expected.json` — the reference values with `kind` (theory | experiment | benchmark),
    `source` (citation: document, table or figure, page), `quantity`, `value`, `tolerance` and
    the reason for that tolerance (mesh, measurement scatter, model differences);
  - `fixture.json` — FieldCraft's accepted result, written by `cargo xtask oracle --bless <case>`
    only after the case passes against `expected.json`.
- `cargo xtask oracle` runs every case, compares with `expected.json` (pass/fail with error) and
  with `fixture.json` (any change beyond the fixture tolerance fails CI, even if the reference
  still passes), and writes `docs/oracle.md` with the table of cases, sources, errors and status.
- A fixture is updated only deliberately (`--bless`), in a PR that says why the result moved
  (a better element, a finer default mesh), never to hide a regression.
- The theory suite is the gate for every merge; experiment and benchmark cases run in CI too, with
  their cited tolerances.

## The case format

`cargo xtask oracle` builds `fieldcraft-testkit`'s `oracle` binary (release) once and runs every
case through the command engine; the results are in [oracle.md](oracle.md).

```
cargo xtask oracle                      # every case; writes docs/oracle.md
cargo xtask oracle --case nafems-le1    # one case (repeatable); docs untouched
cargo xtask oracle --bless nafems-le1   # freeze a passing case's results (or --bless all)
cargo xtask oracle --quick              # skip cases marked "slow" (and "nightly")
cargo xtask oracle --nightly            # also run the cases marked "nightly"
```

- `recipe.json` is a script `fieldcraft-cli run` also accepts: a JSON array of
  `{"command", "params"}`; a step may carry an `"id"` so a quantity can read its output. Meshes
  come from `mesh.block` (mapped hex, tet or wedge blocks with arcs and elliptical edges, named
  faces, edges and vertices that sets select), `mesh.tet.generate`, or nodes and elements written
  one by one; once structured and automatic meshers land, cases may use them.
- `design.json` (optional) is a SolidCraft script that builds the geometry, opened before the
  recipe (the test corpus's recipe form).
- `expected.json`:
  ```json
  {"title": "…", "kind": "theory|benchmark|experiment",
   "source": "document, section/table/figure, page",
   "status": "active|pending", "requires": "the capability a pending case waits for",
   "slow": false, "nightly": false,
   "quantities": [{"id": "syy_D", "quantity": "σ_yy at D (2, 0)",
     "measure": {"command": "solve.probe", "params": {"step": "Load", "at": [[2, 0, 0]]}, "pointer": "/nodes/0/stress/1"},
     "value": 92.7, "tolerance": {"relative": 0.01}, "reason": "why this tolerance",
     "known_failure": "optional: why FieldCraft misses the reference today"}]}
  ```
  A measure reads a JSON pointer either from a recipe step's output (`"from": "<id>"`) or from a
  command run after the recipe (`"command"`, `"params"`); an optional `"scale"` multiplies it, an
  optional `"plus"` (a measure of its own) adds another number of the same run (the mean of two
  nodes, each scaled by ½), and an optional `"over"` (a measure of its own) divides the result by
  another number of the same run, for ratios such as the stress in one element over the stress
  in another.
  A case too long for every change (minutes) is marked `"nightly": true`: it runs in the nightly,
  manual and release runs (`--nightly`), or when named with `--case` or `--bless`; any other run
  checks it by its fixture (a fixture that misses an edited reference fails), and docs/oracle.md
  always shows its fixture, so the page is the same either way. `"slow"` cases run on every
  change and only `--quick` skips them.
  A tolerance is `relative` (of the reference), `absolute`, both, or `"exact": true`. A pending
  case cites its reference values (or `null` until transcribed) and has no recipe yet.
- `fixture.json` holds each passing quantity's accepted `value` and its `band`
  (10⁻⁹ of the larger of value and reference, plus 10⁻³ of an absolute tolerance; a quantity whose
  reference is zero, which is rounding noise, keeps its absolute tolerance as its band; an
  ill-conditioned quantity may set a wider `fixture_relative` with a `fixture_reason`; a quantity
  that depends on a mesh generated from geometry, which is not bit-identical across platforms, sets
  `"fixture": false` with a `fixture_reason` and is gated by its reference tolerance alone): the result is
  deterministic, the band only absorbs last-digit differences of the system maths library.

The run fails when a quantity misses its reference (unless it is a `known_failure`, which is
listed in oracle.md with its reason), when a known failure starts passing (remove the mark),
when a result leaves its fixture band, when a passing quantity has no fixture, or when a case
cannot run.

## Adding cases for a new capability

Every capability that lands brings its oracle cases in the same pull request:

1. Turn the pending cases that waited for it into active ones (write `recipe.json`, drop
   `status`/`requires`, add `measure` and `tolerance` with its reason to each quantity), and add
   theory cases for its closed-form solutions (patch test and convergence for an element; the
   analytic problem for a load, constraint or procedure).
2. Choose meshes that are converged well inside the tolerance (show the refinement in the case's
   README), or the mesh a benchmark prescribes.
3. Run `cargo xtask oracle --case <name>`; when it passes, `--bless <name>`; commit the case, its
   fixture and the regenerated docs/oracle.md.
4. A case that misses its reference stays honest: keep the tolerance its reason supports and add
   `known_failure` with what is missing. Never widen a tolerance to make a case pass.

## The meshing corpus

The meshers have a regression gate of the same kind: every part of the meshing test corpus
(`tests/corpus`, docs/meshing/corpus.md) has a `fixture.json` with each stage's outcome and its
deterministic measures, in the oracle's format, and every tet mesh the corpus makes is checked
against validity invariants that do not depend on the mesher's own gate. `cargo xtask corpus` and
the heavy test `corpus_matches_its_fixtures` (the monthly heavy run) fail when a part moves from its
fixture or a mesh breaks an invariant; `cargo xtask corpus --bless <part>` rewrites a fixture.
docs/meshing/corpus.md gives the bands and the rules for blessing.

## TRT velocity inlet against published closures (#820)

FieldCraft's TRT velocity inlet (`crates/lbm/src/inlet.rs`; literature C3.3e) against the
published closures, each implemented from its paper behind the same inlet path, on the same three
cases; all TRT with Λ = 3/16, no turbulence model, measured on CPU (2026-11-13). The comparison
harness swapped the closure in place and is not committed; the committed tests cover the adopted
inlet.

- **Slip box**: the #820 16³ box, slip sides, uniform inlet 0.05 (Mach 0.087), convective pressure
  outlet, a 1e-6 checkerboard or broadband seed; steps survived of 30 000 (the run stops or the
  density departs by more than 0.1). Survival is checked in 50-step chunks; a solver error reports
  the last fully completed chunk.
- **Duct**: walled 48 × 16 × 16, uniform inlet 0.05, convective outlet, τ⁺ = 0.52, 60 000 steps
  in 1000-step chunks (a solver error reports the last fully completed chunk);
  over the last 10 000 the total-mass drift per step, the inlet's mass flux against `ρ_b U A`
  (the prescribed velocity), and inlet against outlet plane.
- **Poiseuille**: the parabolic-inlet channel of `regularized.rs`, τ⁺ = 0.6, H = 8, 16, 32 cells;
  the largest profile error over `u_max` at mid-length (order from 16 to 32) and in the first
  cell inside the inlet, at H = 32.

| Closure | Slip box, checkerboard, τ⁺ 0.505 / 0.507 / 0.51 / 0.52 | Slip box, broadband | Duct: steps; mass drift/step; flux vs `ρ_b U A`; in vs out | Poiseuille: mid error, order; next to inlet |
|---|---|---|---|---|
| FieldCraft (Zou–He + trace extrapolation + Shapiro high-pass) | all 30 000 (final ρ′ ≤ 8e-9) | all 30 000 (final ρ′ ≤ 3e-8) | 60 000; 1e-20; 8e-16; 7.9e-5 | 7.7e-5, 1.99; 5.6e-6 |
| Zou & He 1997 / Hecht & Harting 2010 (`develop`) | 2 800 / 12 200 / 30 000 / 30 000 | 400 / 450 / 600 / 5 700 | fails at 11 000 | 7.7e-5, 2.00; 6.8e-6 |
| Guo, Zheng & Shi 2002 extrapolation | 300 / 350 / 500 / 23 950 | 300 / 350 / 500 / 27 050 | fails before 1 000 | 3.1e-4, 1.98; 2.7e-4 |
| Latt et al. 2008 regularised | 400 / 550 / 950 / 30 000 | 450 / 550 / 1 000 / 30 000 | 60 000; 4e-20; 4e-16; 8.0e-5 | 7.7e-5, 2.00; 5.1e-5 |
| LODI (Izquierdo & Fueyo 2008; Heubes et al. 2014), bounce-back | 1 200 / 1 750 / 6 650 / 20 400 | 1 150 / 1 700 / 6 850 / 22 000 | 60 000; 0; −3.7e-4; 7.7e-5 | 7.6e-5, 1.97; 9.2e-5 |
| LODI, regularised populations | 300 / 400 / 550 / 11 250 | 300 / 350 / 500 / 11 500 | fails before 1 000 | 9.3e-5, 2.08; 1.5e-4 |

The in-versus-out mismatch of about 8e-5 is the same for every closure that survives: it is the
outlet plane's, not the inlet's (the inlet plane and the first interior plane agree to 1e-15). The
LODI inlets use the outgoing amplitude from one-sided interior differences with no pressure
relaxation; with bounce-back the boundary density is not the cell's, and the inlet's mass flux
falls 3.7e-4 short of `ρ_b U A`. A sponge or PML layer (Xu & Sagaut 2013; Najafi-Yazdi & Mongeau 2012)
was not built. Below τ⁺ = 0.505, reachable only with a turbulence model, none of these holds at
this Mach number (literature C3.3c, C1.5).

## Fluid capabilities at a glance

The fluid capabilities verified against theory, benchmarks or experiment, with their numbers and proposed
showcase examples, are listed in [What works](manual/fluid/what-works.md). Large-eddy simulation is not among
them: its measured errors, what blocks published accuracy and the options are in
[RFC 0003](rfc/0003-lbm-les-roadmap.md) (the LBM-LES work is parked as of 2026-11-26).

## Finite-volume flow

The cases of `crates/fv/tests` (the CPU solver) and `crates/fv-gpu/tests` (the device against the CPU).
A test marked heavy or nightly is `#[ignore]`d; its gate representative runs in the trunk gate. The
method and the GPU step are on the [finite-volume page](manual/fluid/finite-volume.md).

| Case | Reference | Check | Test |
|---|---|---|---|
| Uniform stream on distorted hex and wedge cells | Free stream | Preserved to rounding | `flows::uniform_stream_is_preserved_on_distorted_cells` |
| Plane Couette flow | Closed form | Linear profile exact | `flows::couette_profile_is_exact` |
| Plane Poiseuille flow | Closed form | Second order in the spacing | `flows::poiseuille_profile_is_second_order` |
| Taylor–Green vortex, viscous decay | Closed form, e^(−2νt) | Second order, 16 to 32 cells (heavy: to 64) | `flows::taylor_green_decays_at_second_order_coarse` |
| Taylor–Green vortex, inviscid | Energy drift | Order above 0.9 in Δt and above 3.6 in h | `flows::inviscid_taylor_green_energy_drift_and_its_order` |
| Plane sound wave, speed | Scheme's own symbol | Within 0.2 % at 25, 50, 100 points per wavelength; order at least 1.8 | `acoustics::plane_wave_speed_matches_the_symbol` |
| Plane sound wave, inviscid loss | Scheme's own symbol | Within 1 % at 10 and 20 points per wavelength | `acoustics::plane_wave_loss_matches_the_symbol` |
| Plane sound wave, viscous decay | ν k² | Within 2 % at 20 and 40 points per wavelength | `acoustics::plane_wave_decays_at_nu_k_squared` |
| Gaussian pulse (Suss et al. 2023) | Hankel transform, closed form | L² error second order (heavy: 50 and 100 cells per L) | `acoustics::gaussian_pulse_is_second_order` |
| Viscous limit | Scheme's bound | A step past 3/4 of the AB2 limit is refused; one at it runs stable for 200 steps | `stability::time_step_past_the_viscous_limit_is_refused`, `stability::time_step_at_the_viscous_limit_is_stable` |
| Density ripple on a stream | No growth | Sound speeds 5, 20, 80 | `stability::ripple_on_a_stream_does_not_grow` |
| Skewed cells at rest | No growth | Acoustic CFL 2.5 (heavy: 0.25, 2.5, 25; 13° and 42°) | `stability::skewed_cells_at_rest_are_stable` |
| Two-pass stability region | Scalar model | 3/4 inside the region at convective number ½; 0.9 outside | `stability::the_viscous_number_limit_is_inside_the_pair_region` |
| Checkerboard pressure | Filter | Passes the filtered flux on a periodic box | `stability::checkerboard_pressure_passes_the_filter` |
| Walled wedge corners | Closed form, linear pressure | Corner gradients recovered; only wall faces extend a corner | `walled_wedge::corner_cells_recover_a_linear_pressure_gradient`, `walled_wedge::only_wall_faces_extend_a_corner` |
| Annular Couette | Closed form, Couette torque | No pressure moment at 4 radial cells; torque and profile orders on 4, 8, 16 (heavy) | `annulus::annular_couette_pressure_has_no_moment`, `annulus::annular_couette_torque_and_profile_three_grids` |
| Convected vortex, periodic | Exact translation | Second order over one flow-through: heavy, 25 and 50 cells per L, and heavy, 50 and 100; nightly, five flow-throughs with order at least 1.8 from 100 to 200 cells per L | `vortex::convected_vortex_periodic_is_second_order`, `vortex::convected_vortex_one_flow_through_finer`, `vortex::nightly_convected_vortex_five_flow_throughs` |
| Convected vortex through a receiver port | Exact translation | No further from the exact solution than on the periodic box at 25 cells per L; heavy: second order | `vortex::vortex_through_a_receiver_port_reflects_nothing`, `vortex::vortex_through_a_receiver_port_is_second_order` |
| Lid-driven cavity, Re 100 | Ghia, Ghia & Shin 1982, Table I | Coarse run to t = 30 with mass conserved; heavy: 32 nearer Ghia than 16; nightly: 64 within 2 % of u_min and 0.02 of its height | `cavity::cavity_re100_coarse_runs`, `cavity::cavity_re100_approaches_ghia`, `cavity::nightly_cavity_re100_centreline_minimum` |
| Schäfer–Turek 2D-1 (steady, Re 20) | Schäfer & Turek 1996 | Nightly, 32 cells: c_D 5.57–5.59 holds; c_L and Δp miss their bands (floors below) | `cylinder::nightly_schaefer_turek_2d1` |
| Schäfer–Turek 2D-2 (periodic, Re 100) | Schäfer & Turek 1996 | Nightly, 32 cells: c_L,max 0.99–1.01 and St 0.295–0.305 hold; c_D,max misses (ceiling below) | `cylinder::nightly_schaefer_turek_2d2` |
| Cylinder channel mesh | Watertight and tagged | Gate; coarse run stable (heavy) | `cylinder::cylinder_mesh_is_watertight_and_tagged`, `cylinder::cylinder_channel_coarse_run_is_stable` |
| Cost per cell-step | Report | Prints µs per cell-step on 32³ and 48³ boxes and a shell (no assertion) | `cost::measured_cost` (heavy) |

Known misses, recorded in the tests so a regression fails:

- Plane sound wave loss at 10 points per wavelength: 0.94 % of the symbol's value, against the 0.1 % bar.
  The test keeps the loss within 1 % of the symbol's value there, so a larger loss fails.
- 2D-1 at 32 cells: c_L and Δp below their bands. The floors are c_L 0.0101 and Δp 0.1165.
- 2D-2 at 32 cells: c_D,max above its band. The ceiling is 3.2461.

The GPU crate's tests (`crates/fv-gpu/tests`) run on the device the adapter policy picks:

| Test file | Check |
|---|---|
| `device.rs` | Fields read back the bits written; `check_state` flags NaN, infinities and non-positive densities; the calibration copy; no device is its own error |
| `kernels.rs` | Each dispatch within u·e of its Rust twin on both parities and both Adams–Bashforth weights; sweeps 0, 1 and the last; each kernel twice bit-identical |
| `solve.rs` | The device's pressure solve within its residual bound; the solution within the CPU reference's bound; more sweeps change it within the bound; two solves bit-identical |
| `step.rs` | The step follows the CPU step on every case; chunking does not change the bits; two runs bit-identical; inflow and receiver ports refused "not supported yet"; a non-finite value, the step limit and a cancel stop the run; values past single precision refused at upload |
| `twin.rs` | The twin is the CPU step; its sweeps are the CPU line solve; the tracked f64 values carry a finite error bound |
| `throughput.rs` | Heavy: the full step on a million-cell wall shell under 1 µs per cell-step on a hardware adapter; cells per second; where the time goes. Gate: a small zone's cost report |

## Long studies

Some studies take hours and run in no CI job; the monthly heavy run (`cargo xtask test --heavy`, 60
minutes) runs a bounded regression of each instead, and each study is run by hand when the
physics under it changes. The study's test stays `#[ignore]`d and returns at once unless its
environment variable is set, so `--heavy` passes over it.

### Re_τ 180 channel against Moser, Kim & Mansour (#663, #664)

Smagorinsky's model (C = 0.1, regularised collision), the channel 2πδ × 2δ × πδ driven by
u_τ²/δ, 10 δ/u_τ of start-up discarded and 15 averaged. Reference: R. D. Moser, J. Kim,
N. N. Mansour, *Direct numerical simulation of turbulent channel flow up to Re_τ = 590*, Phys.
Fluids 11:943–945, 1999 (Re_τ = 178): U_b/u_τ ≈ 15.7, U_c/u_τ ≈ 18.3, C_f ≈ 8.18 × 10⁻³.

```
FIELDCRAFT_CHANNEL_STUDY=1 cargo test --release -p fieldcraft-lbm --test turbulence -- --ignored --nocapture study
```

About 1.8 h on 32 threads. Recorded on Windows x86_64 (PR #668):

| cells per δ | y⁺ per cell | U_b/u_τ | U_c/u_τ | C_f |
|---|---|---|---|---|
| 12 | 15.0 | 9.95 (−36.6 %) | 13.07 (−28.6 %) | 2.02e-2 |
| 18 | 10.0 | 11.55 (−26.4 %) | 14.42 (−21.2 %) | 1.50e-2 |
| 24 | 7.5 | 12.81 (−18.4 %) | 15.60 (−14.8 %) | 1.22e-2 |
| 32 | 5.6 | 14.17 (−9.8 %) | 17.00 (−7.1 %) | 9.96e-3 |

The heavy job runs the 12-cell grid alone with the same protocol
(`a_coarse_channel_at_re_tau_180_stays_turbulent_with_the_study_s_means`, about a minute and a
half on 14 cores): turbulent, and within 3 % of the 12-cell means above. The flow is chaotic, so
its means move with the platform (9.90 and 12.95 on macOS aarch64); the band is three times that
scatter.

**With Van Driest damping** (`van_driest`: 26, literature C5.3; probes, not validation). At
Re_τ 180 a grid of N cells per δ has Δy⁺ = 180 / N, so none of these grids resolves the wall:
damping is meant for a wall resolved down to y⁺ ≈ 1–2 at the first cell (about 90 cells per δ).
The probes are short (5 δ/u_τ of start-up discarded, 1 averaged) and the bulk speed was still
falling at their end. Recorded on Linux aarch64 (NVIDIA GB10, 20 cores, shared):

| cells per δ | Δy⁺ | damped, short run: U_b/u_τ | U_c/u_τ | undamped, full protocol: U_b/u_τ |
|---|---|---|---|---|
| 12 | 15.0 | unstable at 2.2 δ/u_τ | — | 9.95 |
| 18 | 10.0 | 12.42 (−20.9 %) | 15.63 (−14.6 %) | 11.55 |
| 24 | 7.5 | 14.00 (−10.8 %) | 17.26 (−5.7 %) | 12.81 |

All three are **not wall-resolving**. On the 12-cell grid the damping takes away the eddy
viscosity that held τ₀ = 0.5013 stable at a wall the grid cannot resolve; the run now says so
(the first cells' y⁺ in the instability's message, and a warning past y⁺ 5 when a run ends).
A wall-resolving study in a minimal flow unit (πδ × 2δ × 0.3πδ at 90 cells per δ, 4.3 M cells,
about 6 × 10¹⁰ cell updates per δ/u_τ) would take a day or more on the CPU and is not run.

What it does not establish yet:
- **No converged reference.** The bulk speed approaches MKM's monotonically as the first cell
  moves into the viscous sublayer, but no grid is within its tolerance of it: without wall
  damping the eddy viscosity is too large in the first cells off the wall, so the friction is too
  high, and the grids above are too coarse for damping to model the wall. A wall model
  (literature C5.2) or a wall-resolving grid is the next step.
- **The finest grid had not settled.** At 32 cells per δ the bulk speed was still falling slowly
  at the end of the averaging, so its mean is an upper bound of that run's, and the observed
  trend is not a convergence order.
- **One realisation per grid.** The means carry the sampling scatter of a single 15 δ/u_τ
  average (about 1 % at 12 cells per δ, from the two platforms above); no confidence interval is
  stated.

### Spalart–Allmaras: wall-resolved channel against its 1-D solution and Moser, Kim & Mansour

The Spalart–Allmaras model (no wall law) in a channel at Re_τ 178.12, one cell along x and z (the
flow is fully developed), halfway walls, the body force u_τ²/δ, the lattice viscosity fixed at
0.002 (τ⁺ 0.506) so that Δt ∝ Δx² (`crates/lbm/tests/sa_channel.rs`).

- **Theory (asserted).** The steady 1-D SA solution with the same constants, solved in the test by
  second-order finite volumes and pseudo-transient Newton, Richardson-extrapolated from 1728 and
  3456 cells (U_b⁺ 15.850273, U_c⁺ 18.447753, largest correction 7.9e-6 u_τ). The lattice u⁺
  profile must converge to it at second order: the observed order on the finest pair in [1.8, 2.2],
  `sa_mms.rs`'s band (heavy test). The trunk test checks the reference's own order and that the
  coarsest lattice run settles on the turbulent branch.
- **Benchmark (reported, not asserted).** R. D. Moser, J. Kim, N. N. Mansour, Phys. Fluids
  11:943–945, 1999, `chan180.means`: U_b⁺ 15.68, U_c⁺ 18.301, C_f 8.135 × 10⁻³. No published
  SA-against-DNS comparison at this Re_τ gives a tolerance, so the gap is reported as the model's
  error: the converged 1-D SA solution is +1.09 % in U_b, +0.80 % in U_c and −2.1 % in C_f.

| cells across 2δ | first cell y⁺ | L2 / L∞ of u⁺ against 1-D | U_b⁺ | U_c⁺ | C_f | U_b, U_c, C_f against MKM |
|---|---|---|---|---|---|---|
| 96 | 1.86 | 0.130 / 0.138 | 15.726 | 18.310 | 8.087e-3 | +0.30 %, +0.05 %, −0.59 % |
| 144 | 1.24 | 0.0592 / 0.0628 | 15.794 | 18.385 | 8.018e-3 | +0.73 %, +0.46 %, −1.43 % |
| 216 | 0.82 | 0.0265 / 0.0280 | 15.825 | 18.420 | 7.986e-3 | +0.92 %, +0.65 %, −1.82 % |
| 1-D (converged) | — | — | 15.850 | 18.448 | 7.961e-3 | +1.09 %, +0.80 %, −2.1 % |

Observed orders (L2, L∞): 1.937, 1.941 (96→144) and 1.982, 1.996 (144→216). The coarse grids sit
closer to MKM only because their discretisation error has the opposite sign to the model's.
The heavy study took 245 s.

### Spalart–Allmaras: its wall law in the channel against the wall-resolved 1-D solution and Lee & Moser

The Spalart–Allmaras model with its own wall law (`wall_model: "spalart_allmaras_bounce"`) in a column
1 × (2N + 1) × 1, δ = N cells, periodic in x and z, on-node walls, the body force u_τ²/δ, the regularized
collision (TRT keeps the 0.505 floor with this law and cannot run these grids, #1063), lattice bulk speed 0.1
(`crates/lbm/tests/sa_wall_channel.rs`). Re_τ 182.088 at N 3 and N 6, and Re_τ 1000.512 at N 10, 16 and 32, each
run to 1e-6 u_τ. The 1-D solutions are Richardson-extrapolated from the reference grid (1728 or 3200 cells) and
its double (the Re_τ 1000.512 solve starts from the Re_τ 182.088 solution scaled in wall units near the wall and
in outer units above, χ = min(κ y⁺, χ₁₈₂ Re_τ/182.088)), and the wall-modelled 1-D solution starts at y₁ = Re_τ / N with the law's stress share.

- **Theory (asserted).** (1) The 1-D solutions are turbulent and converge at second order at shared faces, wall-resolved
  and wall-modelled (trunk test, and heavy test for Re_τ 1000.512). (2) The momentum balance: the walls' force equals
  a × the fluid mass, within the run's last change Δ, since per δ/u_τ the momentum moves at most M Δ u_τ. (3) The
  walls' friction velocity is √(a (N − ½)), within Δ: the boundary nodes take no force, so each wall carries the
  share 1 − 1/(2N) (#1101). (4) The first node: U₁ = u_τ u⁺(u_τ y₁ / ν) and ν̃₁ = κ u_τ · 1 cell, exactly. (5) The
  trapezoid identity u_{j+1} − u_j = ½ (g_j + g_{j+1}), g_j = a (N − j) / (ν + ν_t,j), on every link, within Δ u_τ²/(ν + ν_t,1)
  (derived in the test's module docs). Each bar uses the run's own Δ.
- **Benchmark (reported, not asserted).** Lee & Moser, J. Fluid Mech. 774:395–415, 2015: U_b⁺ 1/0.0637309 = 15.69 (Re_τ 182.088),
  U_b⁺ 1/0.0500256 = 19.99 and U_c⁺ 22.593 (Re_τ 1000.512).

| Re_τ | N per δ | y₁⁺ | U_b⁺ | U_c⁺ | C_f | against wall-resolved 1-D: U_b, U_c, C_f | of which the law alone: U_b, C_f | lattice − law (as run), L∞ (u_τ) | against Lee & Moser: U_b, U_c, C_f |
|---|---|---|---|---|---|---|---|---|---|
| 182.088 | 3 | 60.7 | 13.390 | 15.458 | 1.1155e-2 | −15.79 %, −16.38 %, +41.0 % | −6.49 %, +14.4 % | 6.5e-2 | −14.66 %, —, +37.3 % |
| 182.088 | 6 | 30.3 | 14.567 | 17.006 | 9.4253e-3 | −8.38 %, −8.01 %, +19.1 % | −4.13 %, +8.8 % | 4.2e-2 | −7.16 %, —, +16.0 % |
| 1000.512 | 10 | 100.1 | 19.163 | 21.410 | 5.4463e-3 | −3.45 %, −3.21 %, +7.3 % | −1.06 %, +2.2 % | 2.2e-2 | −4.14 %, −5.24 %, +8.8 % |
| 1000.512 | 16 | 62.5 | 19.478 | 21.741 | 5.2718e-3 | −1.87 %, −1.71 %, +3.9 % | −0.61 %, +1.2 % | 5.7e-2 | −2.56 %, −3.77 %, +5.3 % |
| 1000.512 | 32 | 31.3 | 19.773 | 22.050 | 5.1155e-3 | −0.38 %, −0.32 %, +0.8 % | −0.28 %, +0.6 % | 1.3e-1 | −1.09 %, −2.41 %, +2.2 % |

The 1-D wall-resolved solutions: Re_τ 182.088 U_b⁺ 15.899968, U_c⁺ 18.485491 (correction 8.3e-6); Re_τ 1000.512
U_b⁺ 19.848774, U_c⁺ 22.119259 (correction 8.6e-5). Each lattice run settled after 108 to 147 δ/u_τ with
Δ ≈ 1e-7 u_τ and 1e-6 u_τ left.

The column "lattice − law (as run)" compares the run with the continuum wall-modelled solution at the same
stress. It is reported, not asserted, and it grows with N: in lattice units the log profile is ln(y/Δx) whatever N,
and the trapezoid sum of 1/(κ j) over the rows exceeds ln j/κ by (γ − ½)/κ = 0.19 u_τ as j grows (γ is Euler's
constant), so the more rows lie in the log layer, the closer the offset comes to that value (2.2e-2, 5.7e-2 and
1.3e-1 u_τ at N 10, 16 and 32). SA's own discrete ν̃ in the first rows moves it by a few hundredths.

- The walls carry a(δ − Δx/2) (#1101), not aδ: the law gets 1 − 1/(2N) of the stress. That half cell is most of
  the gap between the law alone and the run (at Re_τ 1000.512, C_f +1.2 % and +2.2 % for the law alone against
  +3.9 % and +7.3 % as run, first node at y⁺ 62 and 100).
- The law's own error is negative and large in these cases: in the wall-resolved solution ν̃ falls below κ u_τ y
  faster than the stress, so the law under-predicts U_b (−1.06 % at Re_τ 1000.512, N 10, the first node at y⁺ 100).
- **Limitation: the law assumes a log layer of constant stress.** At Re_τ 182.088 the first node at y⁺ 30 or 61 is at
  y/δ 1/6 or 1/3, where the stress has fallen by that share and there is no constant-stress layer: C_f is +19 % and
  +41 % against the wall-resolved model (the law alone +8.8 % and +14.4 %). The law is for first nodes well inside a
  log layer, y₁/δ small; at Re_τ 1000.512 with y₁/δ 1/32 to 1/10 the error is +0.8 % to +7.3 %.
- y⁺ 100 at Re_τ 182.088 is not run: it needs fewer than 2 cells per δ. Re_τ 2000 is not run in this study: its
  1-D reference was not solved (from the plain start the Newton iteration does not converge within its cap; the
  start scaled from the Re_τ 182.088 solution, which the Re_τ 1000.512 reference uses, was not tried there).
- **The first rows carry the stress.** Wall-modelled LES loses the stress of the first rows (the resolved part is
  missing there, so the law must be read three or more cells up; Kawai & Larsson 2012). In RANS the model's own
  ν_t carries it: the modelled share (1 − ω_j/2)(−Π_xy)/(ρ a (N − j)) of rows 1 to 3, ω_j with the cell's eddy
  viscosity, is 1.000000 in every case, as the link identity makes it. Reading the law higher would add error here,
  since the law's own error grows with y₁/δ. (The finite-difference readings (ν + ν_t) dU/dy of 0.73 to 1.22 are the
  difference quotient's error at one to three cells, not the stress.)
- Setup warns that τ⁺ 0.5001 to 0.5006 is below 0.508 (the regularized collision's stability note); the bars hold.

**ν̃ held at the wall-resolved solution** (`the_wall_law_column_with_nu_tilde_held_at_the_wall_resolved_solution`,
heavy; 350 s). The same column at Re_τ 1000.512 with ν̃ held after every step at the wall-resolved 1-D solution's
(`Flow::hold_sa_nu_tilde`, a test mode), so the momentum equations see the model's own eddy viscosity and the error
left is the wall layer's: the law at the first node and the link identity on every link. Asserted: the identities
above, and every node on the profile the identities give without a flow solve, within the run's bars (Δ ≈ 6e-8 u_τ).
The trunk test holds ν̃ at Prandtl's mixing length κ u_τ y, a field the model did not make, at Re_τ 182.088, N 4.

| N per δ | y₁⁺ | C_f against wall-resolved (predicted) | link 1 → 2 | link 2 → 3 | link 3 → 4 |
|---|---|---|---|---|---|
| 16 | 62.5 | −0.760 % (−0.760 %) | +7.96 % | +2.41 % | +1.15 % |
| 32 | 31.3 | −1.976 % (−1.976 %) | +11.67 % | +2.78 % | +1.28 % |
| 64 | 15.6 | −5.707 % (−5.707 %) | +23.57 % | +4.39 % | +1.63 % |

The link columns are each link's step against the solution's own over the same rows. The excess falls with the row
index, not with Δx (8.2, 2.8, 1.4 % for 1/y on links 1, 2, 3), so refining makes it worse while the first node lies
outside the viscous sublayer: the error of the trapezoid rule on a log profile, most of it on the first link.

**The first link** (`Flow::set_sa_first_link`, `crates/lbm/src/sa_layer.rs`: the first node relaxes with the viscosity
that makes the link identity step by the law's own layer). Asserted, with ν̃ held as above
(`the_first_link_with_nu_tilde_held_at_the_wall_resolved_solution`, heavy, 319 s): the identities with that viscosity
at the first nodes, and every node on the predicted profile within the run's bars. With the model's own ν̃
(`the_wall_law_channel_with_the_first_link`, heavy, 78 s): the identities; the rest reported. Trunk: refused with the
hybrid collision and in a checkpoint, off bit for bit the flow without it, and the mixing-length column.

| Re_τ | N per δ | C_f against wall-resolved, ν̃ held: off → on | the model's ν̃: off → on | lattice − law (as run), L∞ (u_τ): off → on |
|---|---|---|---|---|
| 182.088 | 6 | — | +9.85 % → +10.13 % | 6.7e-2 → 9.1e-2 |
| 1000.512 | 10 | — | +2.50 % → +3.18 % | 3.2e-2 → 1.06e-1 |
| 1000.512 | 16 | −0.760 % → +1.410 % | +1.15 % → +1.98 % | 4.7e-2 → 8.0e-2 |
| 1000.512 | 32 | −1.976 % → +0.351 % | −0.38 % → +0.91 % | 1.26e-1 → 3.2e-2 |
| 1000.512 | 64 | −5.707 % → −0.541 % | not run | — |

(The "off" column of the model's own ν̃ is develop's run of the tests above, 2026-12-01.) With ν̃ held, the first link's
step is the layer's to the quadrature's round-off. What is left against the wall-resolved solution is then the law's
own error: its first-link step is 5.6, 2.4 and 0.7 % below the solution's at N 16, 32 and 64 (ν̃ in the resolved
solution falls below κ u_τ y faster than the stress). On the coarser grids the trapezoid error had cancelled part of
that, so C_f moves away from the wall-resolved value there. With the model's own ν̃, C_f moves up by 0.3 to 1.3
points at every grid run. The first link removes a lattice error and leaves the law's own; it does not bring these
grids closer to the wall-resolved model.

### Wall-modelled LES: Malaspinas & Sagaut at Re_τ 950 (void)

**Void (#1057).** The MRT collision is linearly unstable at rest below a lattice viscosity of 1.1801 × 10⁻³
(τ⁺ 0.50354; [Collision operators](manual/fluid/collision.md#the-stability-bound),
`crates/lbm/tests/mrt_stability.rs`). These runs were at 5.4 × 10⁻⁵, 1.08 × 10⁻⁴ and 1.62 × 10⁻⁴ (N 10, 20, 30):
22, 11 and 7 times below it. `solve.fluid` now refuses them. The table is kept as the record of what was run.

Malaspinas & Sagaut's channel run exactly as their paper sets it up (Re_τ 950, Re_m 37 042, N 10,
20 and 30, Smagorinsky C 0.08, MRT, their forcing), against the paper's own measures and Hoyas &
Jiménez's DNS. Set-up, the readings where the paper is silent, and figures:
[Large-eddy simulation](manual/fluid/les.md). Recorded on Linux aarch64 (NVIDIA GB10), GPU, f32.
Pass criteria fixed before the runs: E within 15 % of the paper's Table 1 and C_f by the model's
u_τ within its 4.22 % of Dean.

| N | E (paper) | C_f by the model's u_τ vs Dean | C_f by the carried drag vs Dean |
|---|---|---|---|
| 10 | 2.08 (2.11) | +1.8 % | −16.8 % |
| 20 | 0.99 (1.07) | +0.8 % | −13.7 % |
| 30 | 0.87 (0.83) | +3.5 % | −14.1 % |

Recorded as passing on the paper's measures at the time; void, as above. The 14–17 % low carried drag is not established as a property of the method.

### Requested, applied and carried wall stress

The shared test support in `crates/lbm/tests/support/wall_balance.rs` separates
requested Musker shear, applied momentum-exchange traction (including reconstruction
impulse exactly once), and carried traction inferred from body impulse minus the
change in **stored population momentum**, divided by the same wall area. Displayed
wall-target velocities cannot replace stored momentum in this budget.

For a closed, unheated box with uniform acceleration and no zones or on-node
boundary nodes, the per-step identity is
`P_after - P_before = body_impulse - wall_impulse`. The residual limit is
`relative_tolerance * scale + 64 * f64::EPSILON * max(lattice_mass, 1)`, where
`scale` is the maximum component magnitude of the two stored momenta and the
body/wall impulses. Relative tolerances are `1e-12` on CPU and `1e-5` on GPU;
the absolute floor covers the host sums on both backends, including rest.
Tests cover both streaming layouts and odd/even GPU steps. Open boundaries need
momentum fluxes and are outside this diagnostic's scope.

Carried drag is compared independently with DNS at 5%; requested/carried stress
has a proposed 1% agreement gate. The original Re_τ 950 N10 audit fails both:
requested/carried ≈1.245, carried C_f 0.0043803 versus DNS 0.00509 (−16.75% versus
Dean, reported separately). That audit's run used MRT below its stability bound (above), so the two numbers are frozen data of that run, not a measurement of the wall model; the test checks the classification of frozen data only. The fast frozen-data regression
`measured_n10_discrepancy_remains_a_failed_validation` asserts both failures and
fails if either starts passing; a changed validator must not silently accept
this known discrepancy.

Until the #785 wall repair, the long M&S study **reports** the additional
carried-drag/stress-agreement result without adding it to its failure list, as
requested in the #829 review. Its existing paper-reproduction and in-range DNS
acceptance checks remain active. This keeps those regression checks usable without
calling the known stress defect a validation pass. The frozen-data test checks
classification, not a fresh flow result; after the repair, rerun the study and
review its diagnostic gates before claiming physical validation.

### Statistical acceptance of study windows

The M&S and Han studies stop on `fieldcraft_lbm::statistics::Blocks` (#796). A burn-in in samples
precedes equally spaced samples; partial blocks never count. Acceptance is assessed on the largest
even prefix of complete blocks, so both block lengths cover the same window, and needs:

- at least 40 base blocks (`MIN_BLOCKS`), so the doubled-length series has 20 values;
- a Student-t 95 % mean half-width below 1 % of the absolute mean at both block lengths, and a
  change of less than 20 % in that half-width when the block length doubles;
- a half-window drift below 1 %;
- absolute block correlations below 0.5 at lags 1 to 5 on both block lengths.

The block minimum follows from the lags tested: a lag-k autocorrelation from N independent values
has a standard error near 1/√N (NIST/SEMATECH §1.3.5.12, after Bartlett 1946), and Box & Jenkins
(1976, §2.1.6) estimate lags only up to about N/4, so lag 5 on the doubled series needs 20 doubled
blocks. At the earlier minimum of 20 base blocks (10 doubled values, standard error about 0.3) a
simulation of 20 000 independent Gaussian windows rejected 47 %: 18 % on the doubled-series
correlations and 34 % on the half-width change. At 40 blocks 14 % are rejected and at 80 blocks
1.5 %; a rejected window only means the study keeps averaging. The unit test
`independent_windows_at_the_minimum_usually_pass` checks the same on 400 synthetic windows.

The interval uses the [NIST/SEMATECH Student-t definition](https://www.itl.nist.gov/div898/handbook/eda/section3/eda352.htm)
with its [0.975 critical values](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3672.htm),
rounded upward; above 30 degrees of freedom the value for 30 is used (conservative). A zero mean
cannot pass a relative interval. The store is capped at 65 536 block means (512 KiB); a sample
beyond the cap is an error and leaves acceptance false.

Rejection controls: three FieldCraft cylinder drag histories from #796 (Re 3900, N12, HRR, GB10;
100–200 and 400–600 D/U, and 400–600 D/U from a potential-flow start) are replayed at blocks of
1.2 and 2.5 D/U (at least 40 blocks each) and must keep failing on the evidence: their relative
half-widths are 2.7–9.2 % and their drifts 1.8–8.8 %. They are failure controls, not validation
fixtures. The synthetic unit tests reject alternating, lag-2, drifting and pair-dependent signals.

### Wall-modelled LES: Han, Ooka & Kikumoto not reproduced at A20

Han, Ooka & Kikumoto's channel (Fluid Dyn. Res. 53:045506, 2021) at A20 (Re_τ 640), with their
wall-function bounce (eq. 14, on-node) and with plain bounce-back, on the paper's MRT collision
at C_s 0.1 (void: below the collision's stability bound) and on the hybrid recursive regularised collision. Gate fixed before the runs: ε_u⁺
over the whole channel and the log-law intercept b within 15 % of their Tables 2 and 3. Recorded
on Linux aarch64 (NVIDIA GB10), GPU, f32. Set-up, the flow's diagnosis (the MRT collision's instability at this viscosity),
the odd–even mode of the wall rows, figures and
how to rerun: [Large-eddy simulation](manual/fluid/les.md).

| A20, wall-function bounce | U_b⁺ | C_f vs Dean | ε whole (paper) | b (paper) |
|---|---|---|---|---|
| MRT, Smagorinsky C_s 0.1, Van Driest (the paper's): **void**, lattice viscosity 5.0 × 10⁻⁵, 24 times below the bound | 14.44 | +53 % | 0.248 (0.057) | 1.92 (6.4) |
| hybrid σ 0.99, Vreman C_s 0.18 | 28.77 | −54 % | 0.535 (0.057) | 15.23 (6.4) |
| hybrid σ 0.99, Smagorinsky C_s 0.1, Van Driest | 27.94 | −52 % | 0.491 (0.057) | 14.30 (6.4) |
| hybrid, dynamic σ, Vreman C_s 0.18 | 28.94 | −55 % | 0.607 (0.057) | 9.04 (6.4) |

**Not reproduced** on the hybrid collision, which carries about half the right drag: the first rows above the
wall cannot carry the stress (the log-layer mismatch). **The MRT row is void**: at A20's lattice viscosity the
MRT collision is linearly unstable at rest, without walls (growth 7.9 × 10⁻³ per step), and the channel's
u′ ≈ v′ ≈ w′ ≈ 5 u_τ is that instability's saturated state, which a periodic box at rest reaches too
(4.4–4.8 u_τ). The earlier reading, "driven at the walls" and "the documented failure in under-resolved
channels", is withdrawn. The paper states neither its MRT rates nor its damping constant, so its result is not
reproducible from what is published. A40 was not run.

### Bluff-body LES (#785)

> Probe runs of 2026-11-23/24 on develop 655d92fe (NVIDIA GB10, f32; hybrid collision σ 0.99, Smagorinsky C 0.1, no
> wall model; box 24 D long, body 6 D from a uniform inlet, convective outlet, slip sides, periodic span; averaged
> over 100–240 D/U in 8 blocks, except the 1.113 row, which averages 100–200 D/U as the 1.437 run below does). They are not acceptance runs: no grid is converged and the intervals are block
> intervals of one realisation. References: circular cylinder at Re 3900, C_d 0.99 ± 0.05 (experiment) and 1.04
> (LES), A. G. Kravchenko, P. Moin, Phys. Fluids 12:403–417, 2000, doi:10.1063/1.870318; square cylinder, C_d 2.1 at
> Re 21 400, D. A. Lyn, S. Einav, W. Rodi, J.-H. Park, J. Fluid Mech. 304:285–319, 1995,
> doi:10.1017/S0022112095004435, and 2.18 (DNS at Re 22 000), F. X. Trias, A. Gorobets, A. Oliva, Comput. Fluids
> 123:87–98, 2015, doi:10.1016/j.compfluid.2015.09.013.

| case | start | obstacle walls | C_d | against the reference |
|---|---|---|---|---|
| cylinder Re 3900, 16 cells per D, blockage 8.3 % | free stream everywhere | halfway | 1.310 ± 0.043 | +32 % |
| same | at rest on the body | halfway | 1.260 ± 0.012 | +27 % |
| same | at rest on the body, 1 % cross-flow seed (exp(−r²/4) envelope), no ramp | interpolated | 1.113 ± 0.012 | +12 % |
| same, blockage 4.2 % | at rest on the body | interpolated | 1.098 ± 0.018 | +11 % |
| same, 24 cells per D, blockage 8.3 % | at rest on the body | interpolated | 1.067 ± 0.019 | +8 % |
| square Re 22 000, 16 cells per D, blockage 7.1 % | at rest on the body | halfway (faces on cell faces) | 1.81 ± 0.07 | −14 % (Lyn), −17 % (Trias) |
| same, blockage 3.6 % | at rest on the body | halfway | 1.73 ± 0.03 | −18 %, −21 % |

> What the earlier records of these cases (#787: 1.32–1.35; #789: 4.11) contained besides resolution:
> - **A single-step force.** Near τ⁺ = ½ a halfway wall's force alternates step by step. On the square cylinder the
>   odd steps alone read 4.09 and the even steps alone −0.48; their mean, 1.81, is the pressure integrated over the
>   body's faces (1.79). #789's 4.11 was one of the two.
> - **The start.** With the free stream filling the box, body included, the body appears impulsively and the
>   pressure wave it sends stays between the reflecting inlet and outlet: on the cylinder the force's rms is 3.7
>   against 0.41 with a start at rest on the body, and the mean is 4 % higher; the square case went unstable at
>   161 D/U.
> - **The staircase**, 13 % on the cylinder (rows 2 and 3).
>
> The remaining error is resolution, qualified by the start: 16–24 cells per diameter leave the separating shear layers on one or two cells, and the drag is start-sensitive (#1153).
> Density stays within 0.84–1.18 (square) and 0.93–1.08 (cylinder) of the reference, local Mach numbers up to 0.28.

### Re 3900 cylinder rows rerun after the two-step force (#788, #1109)

> Probe runs of 2026-11-25 on develop d2b829be (NVIDIA GB10, f32, `solve.fluid` `backend: gpu`, in-place streaming).
> One setup for the three rows, so they compare with each other: D = U = ρ = 1 m, ν = 1/3900, the box 24 D × 12 D
> × 3.1667 D at Δx = D/12, convective outlet, slip sides, periodic span, free stream everywhere (no wake perturbation), HRR
> σ 0.99 (dynamic for its row), Smagorinsky C 0.1, lattice speed 0.05, 200 D/U, the 3D cylinder imported as a
> 1024-segment prism (`geometry.import.mesh`). C_d = 2F_x/(ρU²DS), averaged over 100–200 D/U in 8 blocks, Student-t
> 95 % half-width from the block means (df 7). The last column is #788's old statistic on its own setup; the two differ in setup (below).
>
> Start: free stream everywhere, no cross-flow seed, no inlet ramp. The Re 3900 cylinder's C_d is start-sensitive (#1153): on 16 cells per D the probe's 1 % cross-flow wave gives 1.113 ± 0.012, and the same setup without it 1.437 ± 0.009. These rows are unseeded and on 12 cells per D. Their absolute values are not comparable with the seeded 1.113 or with #788's perturbed-start rows; they compare only with each other.
>
> Reproduce: one `fieldcraft-cli run` of a JSON command script per row, all with the same model: `model.units` (m-kg-s-N-Pa); `model.material.create` (Fluid, density 1, newtonian viscosity 2.5641025641e-4); `geometry.import.mesh` (the cylinder: an analytic binary STL, radius 0.5 m about (6, 6) m, 1024 segments, z from −0.5 to 3.6667 m); `model.fluid_domain.create` (Flow, min [0, 0, 0], max [24, 12, 3.1666666666666665], spacing 0.08333333333333333, x_min velocity [1, 0, 0], x_max convective pressure 0, y slip, z periodic, obstacle `cylinder`, initial_velocity [1, 0, 0]); `model.step.create` (Run: fluid, end_time 200, time_step 0.0041666667, frames 1, collision hrr, turbulence smagorinsky constant 0.1 prandtl 0.9, sigma 0.99); `solve.fluid` (backend gpu); `solve.probe` (step Run, forces `cylinder/face0`). The Musker row adds `"wall_model": "musker"` to the turbulence; the dynamic row sets sigma to `dynamic`.

| row | C_d ± 95 % (this setup, 2026-11-25) | block lag-1 | half-window drift | #788 old (develop cb976117, perturbed start) |
|---|---|---|---|---|
| baseline (HRR σ 0.99) | 1.799 ± 0.018 | −0.115 | +0.016 | 1.354 ± 0.040 |
| Musker wall model | −0.026 ± 0.064 | 0.565 | +0.114 | 2.441 ± 0.171 |
| dynamic σ | 1.620 ± 0.043 | −0.127 | +0.045 | 1.649 ± 0.022 |

Musker's row is not converged: its block means drift (+0.11 between the window's halves) and correlate (lag-1
0.57), so its interval is not a block interval of a stationary mean. The manual (`les.md`) records the Musker wall
model as failing on the regularised and hybrid collisions at Re_τ 1000; this row is a second instance, not a fix.

Why the absolute values move: the setups differ. The old driver seeded a wake perturbation (v and w with ζ = 2πz/S),
which excites the spanwise mode; this run starts from free stream everywhere, with no seed. The two-step force also changed every recorded force
near τ⁺ = ½ (here τ⁺ = 0.50046), so the old numbers are not a valid baseline for the new force either. Neither
effect was separated: a run of the old setup on the new force would be needed.

### Bluff-body LES reruns with HRR + Vreman on the GB10 (#1106, #785 step 7)

> Measurement only, 2026-11-25, on develop d2b829be, NVIDIA GB10 (f32) through `crates/lbm-gpu/tests/bluff_body_les.rs`
> (`FIELDCRAFT_BLUFF_CASE`, `#[ignore]`d: heavy). Hybrid recursive regularised collision, Vreman C_s 0.18 (Jacob,
> Malaspinas & Sagaut 2018), interpolated walls, box 24 D long, body 6 D from the inlet, convective outlet, slip sides,
> periodic span 3.125 D, 16 cells per D, averaging window 100–240 D/U in 8 blocks for the ramped rows (not results); the 1.113 and 1.437 pair averages 100–200 D/U. Not converged, one realisation.
>
> The ramped runs of this section (the two unstable rows and the two dynamic-σ rows) used an inconsistent start (box at U,
> inlet ramp from 0): they are not results and are tracked in #1153.
>
> **The start sets the cylinder's drag (#1106 follow-up, GB10, 2026-11-26).** The earlier 1.113 was run with the probe's
> start, which adds a 1 % cross-flow wave under a Gaussian envelope exp(−r²/4), with r the distance in D from the point
> 1 D behind the body centre (v and w, varying across the span as 1 + cos ζ and sin ζ). Without it, the same configuration
> (Smagorinsky C 0.1, σ 0.99, interpolated, no ramp, averaging window 100–200 D/U) gives C_d 1.437 ± 0.009, St 0.250,
> L_r/D 0.60; with the seed, C_d 1.113 ± 0.012 (recorded 1.113 ± 0.012), St 0.220, L_r/D 2.1
> (recorded bubble 2.0–2.2 D). The Vreman, no-ramp run without the perturbation gives 1.422. No develop commit moved the
> number: the difference is the start, and the 1.113 record stands as a start-sensitive result.

### Bluff-body LES noise, 2 × 2 (#1110): all four runs diverge

> Runs of 2026-11-25 on the NVIDIA GB10 (aarch64, GPU, f32), `crates/lbm-gpu/tests/bluff_noise.rs`
> (`cargo test --release -p fieldcraft-lbm-gpu --test bluff_noise -- --ignored --nocapture`). Cylinder at Re 3900,
> Hrr collision with Smagorinsky C 0.1, halfway walls, box 24 D × 12 D, one cell of span, convective outlet. **Start:**
> at rest on the body (the divergence-free stream function of #1106), with the inlet raised from rest over 2.5 T₀
> (T₀ = 4 L / c_s, the manual's `inlet_ramp`; 20.8 D/U at lattice speed 0.05, 41.6 D/U at 0.10). The ramp is outside
> the statistics. τ⁺ = ½ + 3 U_lat · cells per D / Re.

| cells per D | U_lat (Mach) | τ⁺ | outcome | divergence (step; D/U) | lattice speed at divergence | |ρ − 1| before it (peak; wake rms) |
|---|---|---|---|---|---|---|
| 16 | 0.05 (0.087) | 0.50062 | unstable | 23 232; 72.6 | 0.54 | 5 to 23 %; 0.7 to 10 % (72 D/U) |
| 16 | 0.10 (0.173) | 0.50123 | unstable | 10 624; 66.4 | 0.54 | 10 to 100 %; 0.07 to 21 % (66 D/U) |
| 32 | 0.05 (0.087) | 0.50123 | unstable | 25 728; 40.2 | 15 503 | 6 to 16 %; 0.6 to 10 % (40 D/U) |
| 32 | 0.10 (0.173) | 0.50246 | unstable | 3 841; 12.0 | 0.504 (during the ramp) | 16 to 78 %; 0.07 to 28 % (12 D/U) |

No design point gives a noise statistic: the window from 60 D/U was reached only at 16 cells per D and 0.05, and it
closed at 72 D/U. The
impulsive start of the earlier attempt diverged the same way (not kept as a row: the start is the one the product does
not use for bluff bodies).

Against the expert's linear rates (`lbm-dd/notes/expert-regularized-bound.md`, section 2, Hrr, the largest over the 14
directions): at 16 cells per D and 0.05 the map has no growing wave at τ⁺ 0.5005 and 0.501; at 0.10 the rate is about
4 × 10⁻⁵ per step; at 32 cells per D and 0.05 it is below 6 × 10⁻⁷; at 32 and 0.10 about 3 × 10⁻⁵ or less. Taking
ln(100) e-folds from a 10⁻² departure gives about 1.5 × 10⁵ steps at 3 × 10⁻⁵ per step. The runs diverged in 3 800 to
25 700 steps. **Inferred, not tested:** the blow-ups are nonlinear and start-up driven (the stream-function start has
lattice speeds above the inlet's near the body; the 32-cell, 0.10 run failed during its ramp), not the linear
regularised or hybrid mode. So the expert's rates cannot account for these divergences, and these runs do not measure
the noise the issue asks about.

What this leaves for #785 step 6 (warn or refuse): the evidence is that the present Hrr/Smagorinsky set-up does not run
the bluff-body LES cases at these τ⁺ and lattice speeds with this start; it neither confirms nor refutes the noise
being the linear mode's. A run that separates the two needs the start or the outlet changed first, which is the
owner's call.

### Wall-modelled channel at Re_τ 1000 on the regularised collision (#785)

> Probe runs of 2026-11-23/24 on develop 655d92fe: 2πδ × 2δ × πδ, constant force u_τ²/δ, Smagorinsky C 0.1, the
> regularised collision unless stated; 15–20 δ/u_τ discarded and 15–20 averaged, shorter than the studies'
> protocol, so every row is inconclusive by the statistical acceptance. Reference: M. Lee, R. D. Moser, J. Fluid
> Mech. 774:395–415, 2015 (U_b⁺ 19.99 at Re_τ 1000.5).

| wall treatment | cells per δ | U_b⁺ | C_f against Lee & Moser |
|---|---|---|---|
| none (halfway bounce-back) | 16 | 10.5–12.1 | +173 to +261 % |
| Malaspinas & Sagaut (`musker`) | 16 | 28.6–33.1, still rising | −51 to −63 % |
| same | 32 | 35.5, still rising | −68 % |
| same, hybrid collision σ 0.99 | 32 | 38.9, still rising | −74 % |
| Han, Ooka & Kikumoto (`spalding_bounce`), Van Driest 26 | 16 / 32 | 27.3 / 28.1 | −46 / −49 % |
| Han's wall, the law sampled at the 2nd row (probe) | 16 | 21.5 | −13.9 % |
| sampled at the 3rd row, h/δ 0.19 (probe) | 16 | 19.4 | +5.8 % |
| sampled at the 4th row, h/δ 0.17 (probe) | 24 | 19.5 | +5.4 % |
| sampled at the 6th row, h/δ 0.19 (probe) | 32 | 19.5 | +5.1 % |

> Both published forms read the law of the wall in the first cells, where the grid resolves none of the stress
> (resolved stress 0 to 0.5 of the total in rows 1–2), so the wall takes too little and the flow speeds up. Reading
> it three or more cells up (S. Kawai, J. Larsson, Phys. Fluids 24:015105, 2012) brings the carried friction to
> about +5 %; the probe changed only where the law is sampled.

### Matched on-node wall at Re_τ 1000 against Lee & Moser (#1105, #785)

`wall_model: "spalding_bounce_matched"`: Han, Ooka & Kikumoto's on-node wall with Spalding's law read four cells from
the wall and Malaspinas & Sagaut's eq. 57 mixing-length eddy viscosity on the rows below. The channel is 2πδ × (2δ + Δx) ×
πδ, driven by u_τ²/δ (u_τ = δ = 1), regularised collision, Smagorinsky C 0.1, lattice bulk speed 0.1, started from a perturbed
blunt profile; 20 δ/u_τ of start-up discarded and at least 50 averaged, stopped when
[`statistics::Blocks`](#statistical-acceptance-of-study-windows) accepts the bulk speed (one block per δ/u_τ), a cap of 400 δ/u_τ
being inconclusive. Reference: M. Lee, R. D. Moser, J. Fluid Mech. 774:395–415, 2015 (Re_τ 1000.5, U_b⁺ 19.99; the profile at
16 points). Bar, fixed before the runs: C_f, (U_b⁺_LM / U_b⁺)² − 1, within 5 %, and U⁺ within 5 % on every row from the sample
row (the rows at least 4 cells from the nearer wall) to the centreline. U_b⁺ is the trapezoid rule over the full 2δ, the walls'
zero at y = 0 and 2δ included, as Lee & Moser's U_b covers 2δ.

The sample height is a fixed 4 cells, our choice, not the paper's number for this method. Kawai & Larsson (Phys. Fluids
24:015105, 2012) state two conditions: sample away from the cells next to the wall, which the LES resolves poorly (§III), and
h_wm fixed in outer units, about 0.1δ, inside the inner layer (§III.B); their h_wm ≈ 4Δy_w is for their sixth-order compact
scheme (Δy_w = 0.011δ). Four cells address the first. The second holds only when 4Δx ≤ 0.1δ, about 40 cells per δ or more;
four cells are 0.25δ, 0.167δ and 0.125δ at 16, 24 and 32 cells per δ, and coarser grids carry the error this study measures.
The study prints h_wm/δ for its grid and marks it above 0.1. The model carries no channel half-height, so setup does not warn. In the laminar limit the
law read at 4Δx gives a slip of a(4Δx)²/(2ν) and a bulk high by 96/(M(M+1)) with M = 2N wall-to-wall cells: 35 %, 9.1 % and
2.3 % at 8, 16 and 32 cells per δ (`the_matched_wall_slips_by_the_law_at_four_cells_in_a_laminar_channel`, 35.3 % measured at 8).

```
FIELDCRAFT_MATCHED_CHANNEL=16 cargo test --release -p fieldcraft-lbm --test turbulence -- --ignored --nocapture matched_wall_channel
```

The heavy job runs a bounded regression of it (`a_coarse_matched_wall_channel_at_re_tau_1000_stays_stable_over_a_short_run`,
about four minutes on the build server): 8 cells per δ, 2 δ/u_τ discarded and 2 averaged, the study's code. It asserts a
stable run (largest local Mach below 0.3), finite positive row means and U_b⁺ within 30 % of Lee & Moser's; it is not the
accuracy bar. The study's table (grids 16, 24, 32) is not recorded yet: the runs take hours.


### Matched on-node wall on the GPU against Lee & Moser at Re_τ 1000, 2000 and 5200 (#1108)

The CPU study above, run on the device (`crates/lbm-gpu/tests/matched_channel.rs`). The grid and Re_τ come from the environment, and
the study is ignored unless the grid is set:

```
FIELDCRAFT_MATCHED_CHANNEL_GPU=16 FIELDCRAFT_MATCHED_RE_TAU=1000 cargo test --release -p fieldcraft-lbm-gpu --test matched_channel -- --ignored --nocapture matched_wall_channel_on_the_gpu
```

`FIELDCRAFT_MATCHED_RE_TAU` must be 1000, 2000 or 5200 (1000 when unset); any other value is refused.

- **Device and precision.** NVIDIA GB10 (a borrowed box, reached through `gpurun`), single-precision populations (`Streaming::InPlace`).
  The GPU backend's stated tolerances (`crates/lbm-gpu/tests/verification.rs`) apply: the fields are f32, so a row's U⁺ carries
  f32 round-off on top of the discretisation error. The study is not checked against the CPU at these grids, except for the bounded
  regression below.
- **Protocol.** The CPU study's: the same box, walls, driving, regularised collision, Smagorinsky C 0.1 with `spalding_bounce_matched`,
  the start-up field with `libm` sin, cos and pow as the CPU uses, 20 δ/u_τ discarded, at least 50 averaged, a cap of 400 δ/u_τ
  (inconclusive, never a pass), and the `Blocks` stop on the bulk speed. The pass bars are the CPU study's, unchanged: C_f and
  (U_b⁺_LM / U_b⁺)² − 1 within 5 %, and U⁺ within 5 % on every row at least 4 cells from a wall.
- **Read-back and the block.** The flow is read back every `block / 32` steps, so a block has 32 samples; the block statistic is the
  mean of its samples and the stop is checked at each block's end. At 16 cells per δ and Re_τ 1000 the block is 32 read-backs of 99
  steps, 3168 of the 3198 steps, so a block spans 0.99 δ/u_τ (the span is printed with each run). Sub-sampling a correlated series
  inside a block leaves the block mean an unbiased estimate of the same quantity, so the stop keeps its meaning. The CPU study samples
  every step. The largest local Mach number is taken over the read-backs, not over every step.
- **Reference.** M. Lee and R. D. Moser, *Direct numerical simulation of turbulent channel flow up to Re_τ = 5200*, J. Fluid Mech.
  774:395–415, 2015, doi:10.1017/jfm.2015.268. Mean profiles `LM_Channel_{1000,2000,5200}_mean_prof.dat` from the public data at
  turbulence.oden.utexas.edu (channel2015/data). The 16 points are linearly interpolated in y between the file's rows, and clamped to
  the last row (the files end at y/δ 0.997 to 0.999, and the centreline takes that row). The 1000 table is the CPU study's, shared in
  `crates/lbm/tests/common/lee_moser.rs`. The bulk is U_b⁺ = 1/u_τ = 19.990, 21.796 and 24.102 for u_τ 0.0500256, 0.0458794 and
  0.0414872. The data files are not committed.
- **Bounded regression.** `a_coarse_matched_wall_channel_on_the_gpu_stays_stable_over_a_short_run` (heavy job): 8 cells per δ at Re_τ
  1000 with the CPU bounded regression's protocol, on the GB10. U_b⁺ 19.792 against the CPU's 19.792 (`a_coarse_matched_wall_channel_at_re_tau_1000_stays_stable_over_a_short_run`,
  same printed value), largest Mach 0.245 on both. The GPU stops at 6370 steps, the CPU at 6397: the GPU's cap is a whole number of
  read-backs. The test asserts stability, finite rows and U_b⁺ within 30 % of Lee & Moser; it is not the accuracy bar.
- **Set-up refusal.** `the_setup_refuses_re_tau_5200_at_16_cells_per_delta_and_accepts_re_tau_1000` (fast, in the trunk gate) checks
  the refusal at 16 cells per δ and that Re_τ 1000 at the same grid is accepted.

Wall time is the test's own clock on the GB10 (one job per grid, one at a time on the box). Verdicts: every run that set up hit the
400 δ/u_τ cap without an accepted block mean, so each is **inconclusive (time cap): not passed**.

| Re_τ | cells per δ | U_b⁺ (LM) | C_f error | worst row error (≥ 4 cells from a wall) | h_wm/δ | stop | steps | wall | verdict |
|---|---|---|---|---|---|---|---|---|---|
| 1000 | 16 | 20.281 (19.990) | −2.85 % | 6.04 % | 0.250 (above 0.1) | time cap | 1 279 278 | 287 s | inconclusive (time cap): not passed |
| 1000 | 24 | 20.698 (19.990) | −6.73 % | 6.87 % | 0.167 (above 0.1) | time cap | 1 918 971 | 1 153 s | inconclusive (time cap): not passed |
| 1000 | 32 | 20.922 (19.990) | −8.71 % | 7.11 % | 0.125 (above 0.1) | time cap | 2 558 543 | 3 464 s | inconclusive (time cap): not passed |
| 2000 | 16 | 21.999 (21.796) | −1.83 % | 5.58 % | 0.250 (above 0.1) | time cap | 1 394 928 | 338 s | inconclusive (time cap): not passed |
| 2000 | 24 | 22.467 (21.796) | −5.88 % | 6.41 % | 0.167 (above 0.1) | time cap | 2 092 431 | 1 291 s | inconclusive (time cap): not passed |
| 2000 | 32 | 22.783 (21.796) | −8.47 % | 6.93 % | 0.125 (above 0.1) | time cap | 2 789 752 | 3 732 s | inconclusive (time cap): not passed |
| 5200 | 16, 24, 32 | not run | | | | | | | not run: set-up refused (τ below the stability bound) |

Every grid's h_wm/δ is above 0.1, so every grid lies outside Kawai & Larsson's second condition (4Δx ≤ 0.1δ, about 40 cells per δ).
The row errors are the time-averaged profile at the cap, reported as they are. Nothing was tuned: the wall-model constants and the
bars are the CPU study's. The per-row tables below recompute each printed reference from the table above (the printed references
of the first runs came from an earlier sampler and differ by at most 0.001 U⁺, which moves no verdict).

**Re_τ 5200 is not runnable on these grids.** The set-up refuses the lattice viscosity at 16, 24 and 32 cells per δ: the relaxation time
is τ = 0.50004, 0.50006 and 0.50008, below the solver's stability bound 0.5001. From the lattice viscosity ν_lat = (1/Re_τ)·0.1/(U_b⁺Δx),
τ − 1/2 = 3 ν_lat = 0.3 n / (Re_τ U_b⁺), so the bound τ ≥ 0.5001 needs n ≥ 0.0001 · Re_τ · U_b⁺ / 0.3 = 41.8, that is **n ≥ 42**
cells per δ at Re_τ 5200. No grid at 42 or finer was run.

**Re_τ 1000 series.** C_f error grows with resolution (−2.85 %, −6.73 %, −8.71 % at 16, 24, 32 cells per δ) instead of falling, and the
row errors stay near 6 % to 7 % from the sample row to the centreline. Re_τ 2000 shows the same trend.

Per-row results, wall to centreline (the mirror half agrees within 0.2 %):

Re_τ 1000, 16 cells per δ (wall to centreline; the mirror half agrees within 0.2 %; worst row error at ≥ 4 cells from a wall: 6.04 %):

| y/δ | U⁺ (GPU) | Lee & Moser | error | within 5 %? |
|---|---|---|---|---|
| 0.0625 | 14.518 | 15.360 | -5.48 % | not in the bar (wall rows) |
| 0.1250 | 16.284 | 17.003 | -4.23 % | not in the bar (wall rows) |
| 0.1875 | 17.013 | 18.032 | -5.65 % | not in the bar (wall rows) |
| 0.2500 | 18.826 | 18.816 | +0.05 % | yes |
| 0.3125 | 20.521 | 19.440 | +5.56 % | no |
| 0.3750 | 21.115 | 19.978 | +5.69 % | no |
| 0.4375 | 21.673 | 20.445 | +6.01 % | no |
| 0.5000 | 22.020 | 20.858 | +5.57 % | no |
| 0.5625 | 22.371 | 21.230 | +5.37 % | no |
| 0.6250 | 22.630 | 21.560 | +4.96 % | yes |
| 0.6875 | 22.874 | 21.853 | +4.67 % | yes |
| 0.7500 | 23.052 | 22.097 | +4.32 % | yes |
| 0.8125 | 23.204 | 22.303 | +4.04 % | yes |
| 0.8750 | 23.305 | 22.452 | +3.80 % | yes |
| 0.9375 | 23.373 | 22.542 | +3.69 % | yes |
| 1.0000 | 23.392 | 22.593 | +3.54 % | yes |

Re_τ 1000, 24 cells per δ (wall to centreline; the mirror half agrees within 0.2 %; worst row error at ≥ 4 cells from a wall: 6.87 %):

| y/δ | U⁺ (GPU) | Lee & Moser | error | within 5 %? |
|---|---|---|---|---|
| 0.0417 | 13.252 | 14.347 | -7.63 % | not in the bar (wall rows) |
| 0.0833 | 15.272 | 16.030 | -4.73 % | not in the bar (wall rows) |
| 0.1250 | 16.030 | 17.003 | -5.72 % | not in the bar (wall rows) |
| 0.1667 | 17.777 | 17.725 | +0.29 % | yes |
| 0.2083 | 19.397 | 18.312 | +5.92 % | no |
| 0.2500 | 19.981 | 18.816 | +6.19 % | no |
| 0.2917 | 20.556 | 19.243 | +6.83 % | no |
| 0.3333 | 20.942 | 19.630 | +6.68 % | no |
| 0.3750 | 21.333 | 19.978 | +6.78 % | no |
| 0.4167 | 21.637 | 20.294 | +6.62 % | no |
| 0.4583 | 21.930 | 20.589 | +6.51 % | no |
| 0.5000 | 22.173 | 20.858 | +6.30 % | no |
| 0.5417 | 22.403 | 21.111 | +6.12 % | no |
| 0.5833 | 22.604 | 21.345 | +5.90 % | no |
| 0.6250 | 22.790 | 21.560 | +5.71 % | no |
| 0.6667 | 22.954 | 21.759 | +5.49 % | no |
| 0.7083 | 23.103 | 21.941 | +5.30 % | no |
| 0.7500 | 23.233 | 22.097 | +5.14 % | no |
| 0.7917 | 23.348 | 22.244 | +4.96 % | yes |
| 0.8333 | 23.444 | 22.354 | +4.88 % | yes |
| 0.8750 | 23.521 | 22.452 | +4.76 % | yes |
| 0.9167 | 23.577 | 22.524 | +4.68 % | yes |
| 0.9583 | 23.611 | 22.559 | +4.66 % | yes |
| 1.0000 | 23.623 | 22.593 | +4.56 % | yes |

Re_τ 1000, 32 cells per δ (wall to centreline; the mirror half agrees within 0.2 %; worst row error at ≥ 4 cells from a wall: 7.11 %):

| y/δ | U⁺ (GPU) | Lee & Moser | error | within 5 %? |
|---|---|---|---|---|
| 0.0312 | 12.254 | 13.561 | -9.64 % | not in the bar (wall rows) |
| 0.0625 | 14.553 | 15.360 | -5.25 % | not in the bar (wall rows) |
| 0.0938 | 15.349 | 16.307 | -5.87 % | not in the bar (wall rows) |
| 0.1250 | 17.031 | 17.003 | +0.16 % | yes |
| 0.1562 | 18.601 | 17.556 | +5.95 % | no |
| 0.1875 | 19.179 | 18.032 | +6.36 % | no |
| 0.2188 | 19.739 | 18.448 | +7.00 % | no |
| 0.2500 | 20.121 | 18.816 | +6.93 % | no |
| 0.2812 | 20.503 | 19.141 | +7.11 % | no |
| 0.3125 | 20.805 | 19.440 | +7.02 % | no |
| 0.3438 | 21.099 | 19.722 | +6.98 % | no |
| 0.3750 | 21.349 | 19.978 | +6.86 % | no |
| 0.4062 | 21.588 | 20.216 | +6.79 % | no |
| 0.4375 | 21.804 | 20.445 | +6.65 % | no |
| 0.4688 | 22.010 | 20.659 | +6.54 % | no |
| 0.5000 | 22.201 | 20.858 | +6.44 % | no |
| 0.5312 | 22.383 | 21.049 | +6.34 % | no |
| 0.5625 | 22.555 | 21.230 | +6.24 % | no |
| 0.5938 | 22.718 | 21.401 | +6.15 % | no |
| 0.6250 | 22.872 | 21.560 | +6.09 % | no |
| 0.6562 | 23.017 | 21.710 | +6.02 % | no |
| 0.6875 | 23.153 | 21.853 | +5.95 % | no |
| 0.7188 | 23.280 | 21.981 | +5.91 % | no |
| 0.7500 | 23.396 | 22.097 | +5.88 % | no |
| 0.7812 | 23.503 | 22.207 | +5.83 % | no |
| 0.8125 | 23.597 | 22.303 | +5.80 % | no |
| 0.8438 | 23.679 | 22.379 | +5.81 % | no |
| 0.8750 | 23.747 | 22.452 | +5.77 % | no |
| 0.9062 | 23.801 | 22.514 | +5.71 % | no |
| 0.9375 | 23.840 | 22.542 | +5.76 % | no |
| 0.9688 | 23.864 | 22.568 | +5.74 % | no |
| 1.0000 | 23.872 | 22.593 | +5.66 % | no |

Re_τ 2000, 16 cells per δ (wall to centreline; the mirror half agrees within 0.2 %; worst row error at ≥ 4 cells from a wall: 5.58 %):

| y/δ | U⁺ (GPU) | Lee & Moser | error | within 5 %? |
|---|---|---|---|---|
| 0.0625 | 16.263 | 16.955 | -4.08 % | not in the bar (wall rows) |
| 0.1250 | 17.956 | 18.716 | -4.06 % | not in the bar (wall rows) |
| 0.1875 | 18.698 | 19.801 | -5.57 % | not in the bar (wall rows) |
| 0.2500 | 20.571 | 20.606 | -0.17 % | yes |
| 0.3125 | 22.298 | 21.242 | +4.97 % | yes |
| 0.3750 | 22.910 | 21.780 | +5.19 % | no |
| 0.4375 | 23.488 | 22.247 | +5.58 % | no |
| 0.5000 | 23.834 | 22.659 | +5.19 % | no |
| 0.5625 | 24.188 | 23.032 | +5.02 % | no |
| 0.6250 | 24.434 | 23.364 | +4.58 % | yes |
| 0.6875 | 24.674 | 23.660 | +4.29 % | yes |
| 0.7500 | 24.847 | 23.905 | +3.94 % | yes |
| 0.8125 | 24.998 | 24.112 | +3.68 % | yes |
| 0.8750 | 25.095 | 24.259 | +3.45 % | yes |
| 0.9375 | 25.163 | 24.346 | +3.35 % | yes |
| 1.0000 | 25.181 | 24.396 | +3.22 % | yes |

Re_τ 2000, 24 cells per δ (wall to centreline; the mirror half agrees within 0.2 %; worst row error at ≥ 4 cells from a wall: 6.41 %):

| y/δ | U⁺ (GPU) | Lee & Moser | error | within 5 %? |
|---|---|---|---|---|
| 0.0417 | 15.219 | 15.996 | -4.86 % | not in the bar (wall rows) |
| 0.0833 | 16.962 | 17.667 | -3.99 % | not in the bar (wall rows) |
| 0.1250 | 17.718 | 18.716 | -5.33 % | not in the bar (wall rows) |
| 0.1667 | 19.549 | 19.482 | +0.35 % | yes |
| 0.2083 | 21.199 | 20.091 | +5.52 % | no |
| 0.2500 | 21.791 | 20.606 | +5.75 % | no |
| 0.2917 | 22.390 | 21.042 | +6.41 % | no |
| 0.3333 | 22.773 | 21.432 | +6.26 % | no |
| 0.3750 | 23.170 | 21.780 | +6.38 % | no |
| 0.4167 | 23.465 | 22.097 | +6.19 % | no |
| 0.4583 | 23.759 | 22.391 | +6.11 % | no |
| 0.5000 | 23.996 | 22.659 | +5.90 % | no |
| 0.5417 | 24.226 | 22.913 | +5.73 % | no |
| 0.5833 | 24.421 | 23.148 | +5.50 % | no |
| 0.6250 | 24.607 | 23.364 | +5.32 % | no |
| 0.6667 | 24.769 | 23.565 | +5.11 % | no |
| 0.7083 | 24.920 | 23.748 | +4.93 % | yes |
| 0.7500 | 25.051 | 23.905 | +4.80 % | yes |
| 0.7917 | 25.167 | 24.052 | +4.63 % | yes |
| 0.8333 | 25.261 | 24.162 | +4.55 % | yes |
| 0.8750 | 25.336 | 24.259 | +4.44 % | yes |
| 0.9167 | 25.391 | 24.329 | +4.36 % | yes |
| 0.9583 | 25.426 | 24.363 | +4.36 % | yes |
| 1.0000 | 25.437 | 24.396 | +4.27 % | yes |

Re_τ 2000, 32 cells per δ (wall to centreline; the mirror half agrees within 0.2 %; worst row error at ≥ 4 cells from a wall: 6.93 %):

| y/δ | U⁺ (GPU) | Lee & Moser | error | within 5 %? |
|---|---|---|---|---|
| 0.0312 | 14.447 | 15.324 | -5.72 % | not in the bar (wall rows) |
| 0.0625 | 16.270 | 16.955 | -4.04 % | not in the bar (wall rows) |
| 0.0938 | 17.030 | 17.967 | -5.22 % | not in the bar (wall rows) |
| 0.1250 | 18.817 | 18.716 | +0.54 % | yes |
| 0.1562 | 20.427 | 19.305 | +5.81 % | no |
| 0.1875 | 21.011 | 19.801 | +6.11 % | no |
| 0.2188 | 21.605 | 20.230 | +6.80 % | no |
| 0.2500 | 21.991 | 20.606 | +6.72 % | no |
| 0.2812 | 22.389 | 20.938 | +6.93 % | no |
| 0.3125 | 22.691 | 21.242 | +6.82 % | no |
| 0.3438 | 22.992 | 21.524 | +6.82 % | no |
| 0.3750 | 23.242 | 21.780 | +6.71 % | no |
| 0.4062 | 23.487 | 22.018 | +6.67 % | no |
| 0.4375 | 23.701 | 22.247 | +6.53 % | no |
| 0.4688 | 23.910 | 22.460 | +6.45 % | no |
| 0.5000 | 24.102 | 22.659 | +6.37 % | no |
| 0.5312 | 24.288 | 22.851 | +6.29 % | no |
| 0.5625 | 24.462 | 23.032 | +6.21 % | no |
| 0.5938 | 24.628 | 23.204 | +6.14 % | no |
| 0.6250 | 24.784 | 23.364 | +6.08 % | no |
| 0.6562 | 24.932 | 23.515 | +6.02 % | no |
| 0.6875 | 25.070 | 23.660 | +5.96 % | no |
| 0.7188 | 25.197 | 23.788 | +5.92 % | no |
| 0.7500 | 25.315 | 23.905 | +5.90 % | no |
| 0.7812 | 25.421 | 24.016 | +5.85 % | no |
| 0.8125 | 25.515 | 24.112 | +5.82 % | no |
| 0.8438 | 25.597 | 24.187 | +5.83 % | no |
| 0.8750 | 25.665 | 24.259 | +5.80 % | no |
| 0.9062 | 25.719 | 24.320 | +5.75 % | no |
| 0.9375 | 25.759 | 24.346 | +5.80 % | no |
| 0.9688 | 25.782 | 24.372 | +5.79 % | no |
| 1.0000 | 25.790 | 24.396 | +5.71 % | no |

### Wall-modelled LES: Malaspinas & Sagaut against Lee & Moser and Dean (#664, #749)

**Void (#1057).** Every run of this section used the MRT collision below its stability bound (lattice viscosity
1.1801 × 10⁻³): Re_τ 1000 at 5.1 × 10⁻⁵, 1.02 × 10⁻⁴ and 1.53 × 10⁻⁴ (10, 20, 30 cells per δ); Re_τ 2000 at
4.6 × 10⁻⁵ and 6.9 × 10⁻⁵ (20, 30); Re_τ 550 at 1.0 × 10⁻⁴ to 1.8 × 10⁻⁴. They are 7 to 26 times below it. The
tables are kept as the record of what was run; none of the numbers, the Re_τ 2000, 30-cell agreement included,
is a result, and the Kawai & Larsson reading of the 9–15 % is not established.

Malaspinas & Sagaut's wall model with Musker's profile and the multiple-relaxation-time collision
([Large-eddy simulation](manual/fluid/les.md)), on the GPU in f32. Periodic channel, half-height δ, with the flow rate
held at the bulk velocity of Dean's correlation by a body force updated every step; 20 δ/u_τ of
start-up discarded and at least 50 averaged; Smagorinsky's C 0.08 at Re_τ 1000 and 0.1 at
Re_τ 2000. References: M. Lee, R. D. Moser, *Direct numerical simulation of turbulent channel flow
up to Re_τ ≈ 5200*, J. Fluid Mech. 774:395–415, 2015 (doi:10.1017/jfm.2015.268), and R. B. Dean's
correlation (J. Fluids Eng. 100(2):215–223, 1978, doi:10.1115/1.3448633). Acceptance, fixed before
the runs: C_f and the log layer's mean velocity within 5 % of Lee & Moser.

```
FIELDCRAFT_PAPER_CHANNEL=1 cargo test --release -p fieldcraft-lbm-gpu --test verification \
  -- --ignored study_malaspinas_and_sagaut_s_channel_against_lee_and_moser --nocapture
```

This study uses the MRT collision at the paper's relaxation times, which `solve.fluid` now refuses (below its
[stability bound](manual/fluid/collision.md#the-stability-bound)); the command records how the void runs were made.

Two minutes to an hour per grid. Recorded on Linux aarch64 (NVIDIA GB10), PR #749. C_f by the
force balance is the drag the flow carries, which equals the body force at steady state and is
what `solve.fluid` reports as the wall force; C_f by the wall model's u_τ is the one the model
infers at the second cell, Malaspinas & Sagaut's measure. E is their profile error measure (their
values with Musker's profile in brackets: Re_τ 950 and 2000).

| Re_τ | cells per δ | first cell y⁺ | C_f, force balance: vs Lee & Moser / vs Dean | C_f, wall-model u_τ: vs Dean | E (paper) | log layer vs Lee & Moser |
|---|---|---|---|---|---|---|
| 1000 | 10 | 46 | −11.4 % / −14.5 % | +1.3 % | 2.65 (2.11) | 7.6 % |
| 1000 | 20 | 23 | −8.9 % / −12.1 % | −0.9 % | 1.21 (1.07) | 6.7 % |
| 1000 | 30 | 16 | −8.7 % / −11.9 % | +1.4 % | 0.99 (0.83) | 8.3 % |
| 2000 | 10 | 100 | refused: τ 0.50007 is below the 0.5001 floor | — | — | — |
| 2000 | 20 | 52 | +10.2 % / +8.9 % | −3.1 % | 1.01 (1.15) | 9.0 % |
| 2000 | 30 | 33 | **−0.7 % / −1.8 %** | −1.8 % | 0.29 (0.88) | **3.3 %** |

- **C_f by the wall model's u_τ** is within the paper's 0.3–4.2 % of Dean on every grid. The E
  values here took x₁'s velocity before its rebuild and are superseded by the Re_τ 950
  reproduction above. A CPU run in f64 of Re_τ 1000 at
  10 cells per δ gives −14.8 % against Dean, against the GPU's −14.5 %.
- **The drag the flow carries meets the acceptance only at Re_τ 2000 with 30 cells per δ.** On
  the other grids it is 9–15 % off, the log-layer mismatch of S. Kawai, J. Larsson, *Wall-modeling
  in large eddy simulation: length scales, grid resolution, and accuracy*, Phys. Fluids 24:015105,
  2012 (doi:10.1063/1.3678331). Recorded as it is, not counted as a pass (owner decision
  2026-10-26); the next step is sampling the wall model's input several cells off the wall, as
  Kawai & Larsson do, on the same grids.
- At Re_τ 1000 the 20- and 30-cell grids put the first cell below y⁺ 30, outside the range the
  method is meant for; they are listed for completeness.

**Re_τ 550: out of range.** Re_τ 550 was in the original protocol, but its grids put the first cell
centre at y⁺ 13–24, below the method's range. This was found after the runs, so it is recorded here
as out of range, with its results, rather than counted. The protocol chose those grids by cell size
(Δy⁺ 54, 39 and 30) where the method's range is for the first cell's centre, half a cell off the
wall, at y⁺ 30 or more: that was our protocol's error, recognised on 2026-10-25 after the results
below. Malaspinas & Sagaut validate only at Re_τ 950 and above, so 550 is outside the paper's
tested range too; the y⁺ placement decides it. Owner decision 2026-10-26: keep its numbers, not in
the acceptance.

These runs used the study as it stood on 2026-10-25, before it followed the paper exactly:
2πδ × 2δ × 2πδ, MRT, C 0.08, the wall model with **Spalding's** profile (not Musker's), the flow
rate held at **Lee & Moser's** bulk velocity and updated every 0.05 δ/U_m (not every step), and the
running-mean stop rule on the force. Recorded on Linux aarch64 (NVIDIA GB10), GPU, f32. The current
study lists Re_τ 550 at 10, 14 and 18 cells per δ outside the acceptance (`FIELDCRAFT_PAPER_CHANNEL=550`);
that version has not been run at 550. The C_f by the wall model's u_τ, E and C_f against Dean were
not measured for these runs.

| cells per δ | measured Re_τ | first cell y⁺ | U_b⁺ (Lee & Moser 18.40) | C_f, force balance vs Lee & Moser | log layer vs Lee & Moser | cells | GPU time |
|---|---|---|---|---|---|---|---|
| 10 | 470 | ≈ 23 | 21.30 | −25.3 % | 17.9 % | 79 k | 10 s |
| 14 | 461 | ≈ 16 | 21.72 | −28.3 % | 23.2 % | 217 k | 37 s |
| 18 | 475 | ≈ 13 | 21.08 | −23.8 % | 19.0 % | 460 k | 121 s |

The first cell's y⁺ is the measured Re_τ × 0.5 / N.

### What #664's acceptance still lacks

- **Developing pipe flow against Shah & London (1978)**: not built.
- **The graphics-card cooling case (#642) to statistically steady state**: not run.
- **The stop rule on a turbulent flow.** It is shown on a physically fluctuating laminar one:
  vortex shedding behind the Schäfer–Turek cylinder at Re 100
  (`vortex_shedding_stops_on_its_running_mean_with_the_long_run_s_mean_drag` in
  `crates/lbm/tests/steady.rs`, heavy job). The rule on the instantaneous force runs all 16 s;
  on the running mean from 4 s it stops at 9 s with the mean drag 0.24 % from the long run's
  (tolerance 1 %) and the lift's RMS 0.8 % from it. A turbulent case (the channel, or #642's
  card) stopping on its running mean is not run.

Done for #664: the averaged statistics in the solve reply (`stop.averages`), the stop rule above,
model-off results unchanged, and Poiseuille and Taylor–Green converging like Δ² with the model on
(`crates/lbm/tests/turbulence.rs`).


## Fracture mechanics (planned — RFC 0002, #1039)

Planned oracle cases for [RFC 0002](rfc/0002-warp3d-fracture.md) (`model.crack.create`, focused crack-tube geometry, native domain-integral J, and subsequent stages). Per RFC 0002 §6.3, every pass/fail target is anchored to published papers, handbooks, or closed-form solutions only; `tests/oracle/` fixtures will be added once each capability lands. See [crack-tube meshing](meshing/crack-tube.md) for the `r_box < a²/c` curvature bound and free-surface boundary layer notes.

### Stage 1: Linear-elastic domain-integral J and K_I (#1039)

- **Method references:** C. F. Shih, B. Moran, T. Nakamura, *Energy release rate along a three-dimensional crack front in a thermally stressed body*, Int. J. Fracture 30:79–102, 1986; B. Moran, C. F. Shih, *A general treatment of crack tip contour integrals*, Int. J. Fracture 35:295–310, 1987.
- **Semi-elliptical surface crack in a finite plate (tension and bending):** Quarter-symmetric Hex20 plate (`W/c ≥ 8`, `H/c ≥ 8`, `E = 207 GPa`, `ν = 0.3`), evaluated over `5° ≤ φ ≤ 90°` (excluding the Benthem 1977 free-surface vertex layer `φ < 5°`).
  - Primary FEA reference: I. S. Raju, J. C. Newman, *Stress-intensity factors for a wide range of semi-elliptical surface cracks in finite-thickness plates*, Eng. Fract. Mech. 11(4):817–829, 1979, Table 1 (`< 1.5%`).
  - Empirical tension and bending equations (`c/W = 0` limit): J. C. Newman, I. S. Raju, *An empirical stress-intensity factor equation for the surface crack*, Eng. Fract. Mech. 15(1–2):185–192, 1981 (`< 3.0%`).

  | Aspect a/c | Depth a/t | Shape factor Q | Tension F_t(90°) (1981 eq.) | Tension F_t(0°) (1981 eq.) | Bending F_b(90°) (1981 eq.) | Bending F_b(0°) (1981 eq.) | Raju–Newman (1979) FEA F_t(90°) |
  |---|---|---|---|---|---|---|---|
  | `0.2` | `0.2` | `1.1029` | `1.1784` | `0.5871` | `0.8983` | `0.5446` | `1.173` |
  | `0.2` | `0.5` | `1.1029` | `1.4951` | `0.7940` | `0.6691` | `0.6503` | — |
  | `0.2` | `0.8` | `1.1029` | `1.9404` | `1.1489` | `0.3546` | `0.8162` | `1.851` |
  | `0.4` | `0.2` | `1.3228` | `1.1310` | `0.7969` | `0.8506` | `0.7357` | — |
  | `0.5` | `0.5` | `1.4665` | `1.2448` | `1.0452` | `0.4767` | `0.8388` | — |
  | `1.0` | `0.2` | `2.4640` | `1.0479` | `1.1674` | `0.7658` | `1.0623` | `1.049` |
  | `1.0` | `0.5` | `2.4640` | `1.0838` | `1.2870` | `0.3495` | `0.9974` | — |
  | `1.0` | `0.8` | `2.4640` | `1.1256` | `1.4903` | `−0.1027` | `0.9538` | `1.112` |

  - *Notes:* At `a/c = 0.2, a/t = 0.8`, the 1981 empirical equation (`1.9404`) overshoots the 1979 FEA value (`1.851`) by `+4.83%`, so that geometry is gated against the 1979 FEA table (`< 1.5%`). At `a/c = 1.0, a/t = 0.8` under pure bending, `F_b(90°) = −0.1027` indicates crack-face closure without contact; pure-bending checks use `a/t ∈ {0.2, 0.5}` or superimposed tension `S_t ≥ S_b`.
- **CT and SENB specimens:** ASTM E1820 / Tada–Paris–Irwin polynomial `f(a/W)` handbook `K_I` solutions — 1T C(T) (`W = 50 mm, B = 25 mm`, `f(0.50) = 9.6591`, `f(0.625) = 15.1132`) and 1T SE(B) (`W = 50 mm, B = 25 mm, S = 4 W`, `f(0.10) = 0.8470`, `f(0.125) = 0.9351`, `f(0.50) = 2.6625`).
- **Embedded closed-loop cracks (penny and elliptical):** Sneddon (1946) penny crack (`K_I/(σ √(π a)) = 2/π = 0.63662`) and Irwin (1962) exact elliptical Mode I (`a/c = 0.50`: `0.82573` at `90°`, `0.58388` at `0°`; `a/c = 0.20`: `0.95193` at `90°`, `0.42571` at `0°`).
- **Code-verification and mesh invariants:**
  - Outer-ring path independence: Rings 2–5 spread `< 1.0%` over `5° ≤ φ ≤ 90°` (Ring 1 excluded).
  - Symmetry parity (full vs half vs quarter `< 1e-10`) and `front_average` vs `A_q`-weighted `pointwise` station conservation (`< 0.2%`; Li, Shih & Needleman 1985; Dodds & Vargas 1988).
  - Free-surface vertex check: `ν = 0` gives flat `J(z)` (`< 0.2%`); `ν = 0.3` reproduces the Nakamura & Parks (1988) free-surface drop.
  - Analytical Williams snapshot injection (straight and curved fronts, 3D Euler rotation): `< 0.05%` across Rings 2–5, `< 0.01%` rotation sensitivity, `< 1e-11` polynomial gradient extrapolation, 0-ULP determinism.
  - Spatial mesh convergence: 3-grid Roache GCI (`GCI_fine ≤ 0.3%`, `F_s = 1.25`).

### Later RFC 0002 stages (deferred beyond #1039)

- **Interaction integral (`K_I, K_II, K_III, T_11, T_33`) and crack-face pressure:**
  - Nakamura & Parks (*IJSS* 29(13):1597–1611, 1992); Gosz, Dolbow & Moran (*IJSS* 35(15):1763–1783, 1998); Gosz & Moran (*EFM* 69(3):299–319, 2002); Walters, Paulino & Dodds (*EFM* 72(11):1635–1663, 2005 — homogeneous curved cracks, distinct from their 2006 FGM paper which omits curvature terms).
  - Tilted embedded penny crack (Kassir & Sih) normalized peaks `[K_I, K_II,max, K_III,max]/(σ √(π a))`: `[0.31831, 0.36378, 0.27284]` (`β = 45°, ν = 0.25`), `[0.31831, 0.37448, 0.26214]` (`β = 45°, ν = 0.30`), `[0.15915, 0.32431, 0.22702]` (`β = 30°, ν = 0.30`); elliptical shear (He & Hutchinson); exact penny `T_11/σ = −(1 + 2 ν)/2` (Wang 2004: `−0.8000` at `ν = 0.30`, `−0.7500` at `ν = 0.25`).
  - 3D solid surface-crack T-stress and crack-face pressure: Wang (*EFM* 70(6):731–756, 2003) and Wang & Bell (*EFM* 71(9):1477–1496, 2004, Table 1 `V_i = T/σ_0` for uniform `i = 0`, linear `i = 1`, parabolic `i = 2`, cubic `i = 3` crack-face pressures at `a/c = 0.2`, `w/c = 16`, `h/w = 1`, `ν = 0.3`):

  | a/t | φ | V_0 | V_1 | V_2 | V_3 |
  |---|---|---|---|---|---|
  | `0.2` | `90°` | `0.4781` | `0.3261` | `0.2508` | `0.2045` |
  | `0.2` | `45°` | `0.5030` | `0.3836` | `0.3087` | `0.2582` |
  | `0.2` | `5°` | `0.7830` | `0.6879` | `0.6241` | `0.5737` |
  | `0.4` | `90°` | `0.4511` | `0.3118` | `0.2413` | `0.1974` |

  - Superposition check: uniform crack-face pressure `p = σ_0` matches remote tension in `K_I(φ)` within `< 0.5%`, while normalized T-stress shifts by unity (`V_tension = V_face − 1`). Lewis & Wang (2008) used thin shells and applies only as a thin-wall `R/t = 10, 20` mid-thickness `T_11` cross-check, not for 3D solid `T_33`.
- **Thermal and residual stress (`J_therm, J_init`):**
  - Shih, Moran & Nakamura (1986); Wu & Carlsson (1991, Table 7.1 SECP weight-function targets for `a/W ∈ {0.1, 0.2, 0.3}`: `Y_th = +0.1326, +0.0950, +0.0665`; `Y_P2 = 0.7955, 0.5700, 0.3992`; `Y_cos = 1.0856, 0.9517, 0.7300`); Lei, O'Dowd & Webster (2000); Lei (2005) non-proportional loading; Gadallah, Osawa & Tanaka (2017). Note that BS 7910 Annex Q / API 579 Annex 9D girth-weld polynomials carry net membrane (`+0.7660 σ_ys`) and bending (`−0.3160 σ_ys`) components and must be stripped to their pure self-equilibrating part before unconstrained Step-0 import.
- **Elastic–plastic J and FFS Level 2/3:**
  - Small-strain C(T)/SE(B): Kumar, German & Shih (1981, EPRI NP-1931) plane-strain 1T C(T) `h_1` targets (`a/W = 0.50`: `0.919` for `n = 5`, `0.461` for `n = 10`; `a/W = 0.625`: `0.974`, `0.602`); NUREG/CR-6317 3D SGC (`η_pl ≈ 2.0`, shallow square SE(B) `a/W = 0.1, W/B = 1` anticlastic peak at `x_3/(B/2) = 0.53`).
  - Finite-strain crack-tip blunting SSY: Dodds & Healy (1991, UIUC SRS-558), far-field (`r > 5 δ_t`) spread `< 1.0%`.
  - Pressurized cylinder and FFS Level 2/3: API 579-1 (2021) Table 9B.12 (elastic `K_I`), Quest Integrity (2023), and API TR 579-A (May 2025) Level 2/3 `(H, β, F_m)` as a later elastic–plastic target (noting TR 579-A's tables are FEA-derived rather than primary analytical solutions).

### Pre-integration prototype baseline (non-normative)

Measured in the standalone Rust prototype (`ExMonsterJoker/Fracture-Mechanics-in-Rust`) built on FieldCraft's `crates/fem` and `crates/solver`. Only the strictly published-reference, analytical, and mesh-convergence checks are listed below; additional cross-checks in that repository also compared against an external solver and are omitted here per RFC 0002 §6.3. Not an upstream CI gate until PRs 2–4 land.

| Prototype check | Published reference | Re-verified result |
|---|---|---|
| Analytical Williams and 3D rotation injection (16 tests) | Closed-form Williams + point-force fields | PASS: `< 0.05%` Rings 2–5, `< 0.01%` rotation sensitivity, `< 1e-11` extrapolation, 0-ULP bit-identical |
| Embedded penny and elliptical cracks (5 tests + 3-mesh `p_obs`) | Sneddon (1946), Irwin (1962), Kassir–Sih, He & Hutchinson, Wang (2004) | PASS: `< 0.5%` `K_I` and `T_11`, `< 1.0%` mixed-mode; 3-mesh penny `p_obs = 4.325` (`k1 → k2`), `2.674` (`k2 → k3`) |
| `q`-function, symmetry, and Benthem vertex layer (2 tests) | Li et al. (1985), Dodds & Vargas (1988), Benthem (1977) | PASS: symmetry `< 1e-10`, `front_average` vs `pointwise` `< 0.2%`, `ν = 0` spread `< 0.2%` |
| Semi-elliptical surface crack (tension, bending, and 3-grid GCI) | Raju & Newman (1979) Table 1, Newman & Raju (1981) | PASS: `< 1.5%` vs 1979 FEA, `< 3.0%` vs 1981 eq., Rings 2–5 `< 1.0%`; 3-grid `a/t = 0.5, a/c = 0.5`: `GCI_fine = 0.0377%` (`p = 1.938`) at `φ = 15°`, `0.0470%` (`p = 3.155`) at `φ = 90°` |
| Mixed-mode, 3D T-stress, and crack-face pressure (6 tests) | Walters et al. (2005), Gosz & Moran (2002), Wang (2003), Wang & Bell (2004) | PASS: energy consistency and pressure–tension superposition `< 0.5%`, `< 1.0–1.5%` vs published tables, Rings 2–6 `< 1.0%` |
| Thermal and residual stress (`J_therm`, `J_init`, 4 tests) | Wu & Carlsson (1991) Table 7.1, Lei et al. (2000), Gadallah (2017) | PASS: Step-0 residual `< 1e-8`, `< 1.5%` vs weight functions and superposition, Rings `< 1.0–1.5%` |
| 1T C(T) EPFM 3-grid convergence (`a/W = 0.50, n = 10, L_r = 1.0`) | Roache 3-grid GCI (`F_s = 1.25`) | PASS: `J = [64.8684, 64.9045, 64.9151]`, `p = 2.480`, `GCI_fine = 0.0196%` |
