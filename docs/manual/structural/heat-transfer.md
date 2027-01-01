# Heat transfer and thermal stress

`solve.heat` computes steady or transient heat conduction in solid elements: temperatures, heat
flux and the heat flow at prescribed temperatures, under surface fluxes, convection, radiation to
the surroundings, internal heat sources and the heat of a steady electric current. A coupled temperature–displacement step solves the steady conduction and then the
static equilibrium of the thermal strains it causes; a static step can also take temperatures
directly as loads. Conduction uses the Galerkin form with the solid elements' shape functions and
the generalized trapezoidal method in time; thermal strain enters every solid, 2D and truss
element as an equivalent load.

| | |
|---|---|
| **Commands** | `solve.heat` (heat transfer steps), `solve.static` (coupled steps and temperature loads), `solve.run`; `solve.probe`, `results.contour` (`temperature`), `results.frame`, `results.export.vtu`; `results.joule_heating` (currents and losses) |
| **Step procedure** | `{"type": "heat_transfer", "transient"}`; `{"type": "coupled_temperature_displacement"}`; temperature loads in `static`, `buckle`, `nonlinear_static` and `explicit_dynamic` steps |
| **Solver** | `crates/solver` (CPU, f64), sparse Cholesky |
| **Method** | Galerkin conduction (Zienkiewicz, Taylor & Zhu 2013, §3.2 and ch. 7; Hughes 2000, ch. 1, §8.1); generalized trapezoidal integration (Hughes 2000, §8.2); radiation by Newton's method (Incropera et al. 2011, §1.2.3 and §12.6 for the gray surface to large surroundings); Joule heating (Jackson 1999, §5.1 and §5.7); thermoelectric conductors (Landau & Lifshitz 1984, §26; Goldsmid 2016, ch. 1 and 2), settled by Anderson's mixing (Walker & Ni 2011) |
| **Verified by** | `tie-heat-series`, `tie-heat-series-quadratic`, `radiation-plate`, `radiation-lumped-cube`, `j2-heated-bar`, `nl-thermal-expansion`; `crates/solver/tests/thermal.rs`, `quadratic_ties.rs`, `radiation.rs`, `joule.rs`, `plane.rs` (thermal), `hybrid.rs` (thermal); `nafems-le11` pending |

## Synopsis

```json
[
  {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3},
    "density": 7.85e-9, "thermal": {"conductivity": 45, "specific_heat": 4.6e8, "expansion": 1.2e-5, "reference_temperature": 20}}},
  {"command": "model.boundary_condition.create", "params": {"name": "hot", "type": "temperature", "target": {"set": "base"}, "value": 90}},
  {"command": "model.load.create", "params": {"name": "air", "type": "convection", "set": "fins", "film": 0.01, "sink": 20}},
  {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer",
    "transient": {"end_time": 600, "increment": 5, "theta": 1, "initial_temperature": 20}},
    "boundary_conditions": ["hot"], "loads": ["air"]}},
  {"command": "solve.heat", "params": {"step": "Heat"}}
]
```

Without `transient` the step is steady. For thermal stress, a `coupled_temperature_displacement`
step lists the thermal and the mechanical conditions together and is solved by `solve.static`.

## Parameters

### `solve.heat`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the only heat transfer step | |
| `max_dofs` | 1 to 6 000 000 | 6 000 000 | cap on the temperatures; may only be lowered |
| `max_factor_entries` | 1 to 2 000 000 000, or more with memory | 400 000 000 | as for `solve.static` ([Linear solvers](linear-solvers.md#memory-limits)) |
| `threads` | 1 to 256 | the session's | changes the time, never the result |

### Transient integration (`procedure.transient`)

| Field | Value | Default | Meaning |
|---|---|---|---|
| `end_time` | > 0 | — | the step's duration |
| `increment` | > 0, at most 100 000 increments over the step | — | Δt; the step takes n = ⌈end_time / increment⌉ equal increments of end_time / n |
| `theta` | 0.5 to 1 | 1 | θ: 1 backward Euler, ½ Crank–Nicolson; unconditionally stable over the range |
| `initial_temperature` | finite | 0 °C | the uniform temperature at the start |

### Thermal conditions

| Definition | Form | Acts in |
|---|---|---|
| boundary condition `temperature` | `target` (`{"set"}`), `value` | heat transfer and coupled steps: a prescribed temperature |
| load `surface_flux` | `set` (faces), `flux` | heat per area into the faces (positive heats the body) |
| load `convection` | `set` (faces), `film` h, `sink` T∞ | heat flux h (T∞ − T) into the faces |
| load `radiation` | `set` (faces), `emissivity` ε (above 0, at most 1), `ambient` T_amb (absolute, ≥ 0 K) | heat flux ε σ (T⁴ − T_amb⁴) out of the faces, to the surroundings only |
| load `heat_source` | `set` (elements), `power` | heat per volume |
| load `joule_heating` | `set` (the conductor's solid elements), `terminals`: 2 to 64 of `{"set"` (its element faces)`, "potential"` V`}` | the heat of the steady current between the terminals ([Joule heating](#joule-heating)); every other surface is insulated |
| load `temperature` | `target`, `value` | stress steps: a temperature field that strains the material |

Material properties: `thermal.conductivity` (k, or [kx, ky, kz] along the global axes),
`thermal.specific_heat` with `density` (transient steps), `thermal.expansion` and
`thermal.reference_temperature` (thermal strain) ([Materials](materials.md#thermal-properties-thermal)),
and `electrical_conductivity` σ of a conductor's materials, with its `seebeck_coefficient` S.
`temperature_dependent` tables of the conductivity (isotropic), specific heat and density,
`[[kelvin, value], …]` in SI, replace those constants (each table needs its constant beside it);
the [material library](material-library.md) adds cited ones. Mechanical boundary conditions and
loads are ignored by heat transfer steps.

## Theory

### Conduction

Transient conduction ρc Ṫ = ∇·(k∇T) + Q with flux and convection on the boundary gives, element
by element with one temperature per node (`heat::HEAT_DOFS`, kind `T`):

```text
K = ∫ ∇Nᵀ k ∇N dV  (+ h ∫ N Nᵀ dA on convection faces)
C = ∫ ρc N Nᵀ dV
f = ∫ N Q dV + ∫ N q dA + h T∞ ∫ N dA
C Ṫ + K T = f
```

k is the diagonal conductivity in the global axes. K uses the element's full rule, C its mass rule
(consistent). Faces (tri3, tri6, quad4, quad8) are integrated on their own geometry with the
model's face rule, the one pressures use, exact for N Nᵀ on flat faces (`heat::face_weights`,
`face_film`). The heat flux −k∇T is computed at the integration points, extrapolated and averaged
at the nodes like stresses.

**Steady**: K T = f. **Transient**, the generalized trapezoidal (θ) method with n equal
increments from a uniform initial temperature, prescribed temperatures held from the first
increment on:

```text
(C + θΔt K) Tₙ₊₁ = (C − (1 − θ)Δt K) Tₙ + Δt f
```

The left-hand matrix is factored once for the step, or again after each reassembly when
temperature tables make the properties follow the temperature.

**Radiation to the surroundings.** A radiation load makes a face lose, per node,

```text
r(T) = ∫ N ε σ (T⁴ − T_amb⁴) dA,   J(T) = ∂r/∂T = ∫ N Nᵀ 4 ε σ T³ dA
```

with T = Σ N T_j at the face's points (the consistent form of the film; a point below 0 K is
taken as 0 K) and σ = 5.670374419 × 10⁻⁸ W/(m²·K⁴) (the model is SI, so it applies as it is). The
temperatures are absolute: the model stores kelvin whatever the display shows. The surface is
gray and sees only the surroundings, a large enclosure at T_amb: radiation between the model's
own surfaces (view factors) is not modelled. The term is nonlinear, so each solve is Newton's
method, K T + r(T) = f linearised about the last iterate Tᵏ:

```text
(K + J(Tᵏ)) Tᵏ⁺¹ = f − r(Tᵏ) + J(Tᵏ) Tᵏ
```

refactored each iteration until the heat out of balance, f − K T − r(T) in every free equation,
is at most 10⁻¹⁰ of the largest net heat flow at a node (|f| + |K T| + |r|) plus that
equation's round-off, 16 ε (|f| + |K| |T| + |r|) with ε the machine epsilon. The residual, unlike
the change between two iterates, stays at round-off however badly the mesh conditions K, so a
converged solution is never reported as not converging; the round-off allowance is per equation,
so it is large only where large conductances meet, and the rest of the model is held to 10⁻¹⁰.
Each solve
takes at most 50 iterations (more is "did not converge", naming the increment), and at most
`Limits::max_newton_iterations`: every increment has its own count, so a transient's work is
bounded by its increments and a long one runs to its end. A steady solve starts from the lumped
balance, the uniform T at which the radiating faces shed the heat supplied,
(Σf / Σ εσA + mean T_amb⁴)^¼, or the highest prescribed temperature when that is higher: Newton
then converges in a handful of iterations (q(T) is convex, so the iterates approach from above).
When that start is 0 K (surroundings at 0 K, no heat supplied, no temperature held) every
temperature would be 0 K, where radiation has no tangent: the solve is refused with that reason
("add heat, hold a temperature or raise the ambient"). A transient increment weights
the radiation by θ as it does K, (C + θΔt K) Tₙ₊₁ + θΔt r(Tₙ₊₁) = (C − (1 − θ)Δt K) Tₙ − (1 − θ)Δt
r(Tₙ) + Δt f, from Tₙ, so with constant properties Crank–Nicolson stays second order. (With
temperature tables C and K are taken at the end of the increment, fully implicit in the
properties, and θ = ½ is first order in them.) Without a radiation load or temperature tables
the solve is the linear one above, unchanged.

**Constraints and reactions.** Prescribed temperatures and ties are eliminated by the
transformation of the structural solver (`constraints::Reduction`), T = T_f q + T_p T̄. A tie makes
each secondary node's temperature the mortar-weighted average of the main nodes under it,
T_A = Σ_J w_AJ T_J, with the displacement tie's weights: the interface has no resistance and the
heat leaving one side enters the other. The heat each prescribed node supplies is the reaction
T_pᵀ (K T + C Ṫ − f), Ṫ over the last increment in a transient step.

**Temperature-dependent properties.** With property tables K = K(T) and C = C(T): the problem
is nonlinear and solved by Picard iteration. Each element takes its conductivity and ρc at the
mean of its nodal temperatures (linear between table points, the end value outside a table);
the system is assembled, factored and solved again until no temperature moves by more than
10⁻¹⁰ of the largest, at most 100 solves for a steady step or for each increment (fully
implicit: the properties at the end of the increment). The steady step starts from the
constants, each increment from the previous one's temperatures; a run that stops at the cap,
or whose temperatures leave a table the step reads (a steady step reads the conductivity
alone), says so in its warnings. With radiation as well, both nonlinearities share one loop:
each Newton iteration first takes the properties at the last temperatures (reassembling K and C),
then linearises the radiation there, and the solve ends when the heat balances (the radiation's
criterion above) and the properties have settled (the 10⁻¹⁰ above), within the radiation's 50
iterations; radiation still out of balance then is "did not converge", properties still moving a
warning. With k linear in T across a slab held at T₀ and T₁, the
Kirchhoff transform θ = ∫k dT is linear in x (Carslaw and Jaeger 1959, §1.7) and linear elements
reproduce it exactly at the nodes: `crates/solver/tests/temperature_dependent.rs` checks this with
the library's EN 1993-1-2 steel curve (20 to 700 C, the profile sagging 45 K below the straight
line of a constant conductivity).

![Thermal conditions on a conducting solid](../../media/manual/structural-heat-transfer-1.svg)

### Joule heating

A `joule_heating` load solves the steady current in its conductor before the heat (Jackson 1999,
§5.1 and §5.7). The potential φ is held at each terminal's value on its faces, and no current
passes any other surface:

```text
∇·(σ ∇φ) = 0,   E = −∇φ,   J = σ E,   Q = J·E = σ |∇φ|²
```

It is the equation of steady conduction with σ for k, so it uses the same elements, on the heat
step's own mesh: K_e = ∫ ∇Nᵀ σ ∇N dV, K_e φ = 0 at the free nodes. The current into the conductor at
a terminal is I = Σ (K_e φ) over its nodes.

**Conservation.** The heat reaches the nodes as f = ∫ N σ |∇φ|² dV, at the points K_e is integrated
at. The shape functions sum to one, so Σ f = φᵀ K_e φ = Σ V I: the heat step receives the power the
terminals supply, on any mesh, to round-off. `solve.heat` warns when the two differ by more than
10⁻⁶, and never rescales the heat to close the gap.

On a coarse mesh the resistance is still approximate. The computed φ minimises the dissipation among
the potentials the mesh can represent, so between two potentials the conductance, and with it the
current and the loss, comes from above as the mesh is refined (on a geometry the mesh follows
exactly).

σ is constant and isotropic. The potentials are steady: a transient heat step takes the same heat
from its first instant, and an amplitude is refused.

### Thermoelectric conductors

A material with a `seebeck_coefficient` S beside its electrical conductivity couples the current and
the heat both ways (Landau & Lifshitz, *Electrodynamics of Continuous Media*, 2nd ed., 1984, §26):

```text
J = −σ (∇φ + S ∇T)        q = S T J − k ∇T
∇·J = 0                   ∇·q = −J·∇φ = J²/σ + S J·∇T
```

A temperature difference drives a current (the Seebeck effect, a thermogenerator), and a current
carries heat, taken up where S rises along it and released where S falls (the Peltier effect, a
thermoelectric cooler). S is absolute and of either sign. The leads at the terminals are taken to have
S = 0, so S T J is released where a current leaves through a terminal; a couple of a +S and a −S leg
is one conductor of two materials that share nodes, or joined by a third for the strap.

Tested with N_i, the carried heat and the converted power together are −∫ S J·∇(N_i N_j) dV T_j, a
symmetric matrix for a given J, so the heat step stays a symmetric solve. The current and the
temperature are found in turn: the unknown is J, started at zero, the heat solved with it gives T, and
T the current it drives. Anderson's mixing over the last five changes finds the J that comes back
within 10⁻⁸, in about ten passes for a cooler and at most 100. The measure is the root of the sum of
J²/σ over the integration points, without their weights (it is not the integrated Joule heat), and the
change is held against the larger of the current's own and that of the field alone, σ|∇φ|², load by
load, so a strong current does not hide an unsettled weak one. A pass at which the current pumps more heat into a part than
the part can conduct away has no steady temperature, and is cut back; a step that never settles is an
error. Radiation and temperature-dependent conductivity are solved inside each pass.

The heat the step receives is still the terminals' power, Σ V I = ∫ J²/σ dV + ∫ S J·∇T dV, on any mesh.
The heat flux reported is q, the carried heat included. With constant properties ψ = φ + S T is
harmonic, so between two terminals at T_a and T_b any shape whose other surfaces are thermally
insulated (no convection, radiation or flux there) keeps the bar's laws, with R its resistance and K its
thermal conductance:

```text
I = (V_a − V_b + S (T_a − T_b)) / R
heat supplied at a = S T_a I − I² R / 2 + K (T_a − T_b)
```

With the other end free, a leg held at T_h cools to T_c = (√(1 + 2 Z T_h) − 1)/Z, Z = S² σ/k, at the
voltage S T_h. `crates/solver/tests/joule.rs` checks these on a bar of every solid element, a
quarter cylinder and a couple, and the generator's open-circuit voltage S ΔT and matched power
(S ΔT)²/(4R).

Thermoelectric conductors need a steady step (heat transfer or coupled); a transient one is refused.

### Thermal strain and stress

ε_th = α (T − T_ref) along the material axes. A solid takes the load ∫ Bᵀ D ε_th dV and its
stress is D (ε − ε_th); 2D elements take the same pair, plane stress leaving εzz free (σzz = 0),
plane strain holding it (σzz = −D₃·ε_th), axisymmetric elements straining the hoop direction too;
trusses take the axial part Σ αₖ tₖ² ΔT along their tangent. Hybrid elements split it: ∫ Bᵀ D_dev
ε_th on the nodes and, through the pressure, K G M⁻¹ ∫ N_p tr ε_th, so a confined heated nearly
incompressible solid carries its bulk stress −3KαΔT. A node that no temperature reaches stays at
its material's reference temperature.

**Coupled temperature–displacement.** The steady temperatures of the step's thermal conditions
are solved first, then the equilibrium with their thermal strains. The coupling is one way
(temperature strains the solid; deformation does not heat it), which is the whole of linear
quasi-static thermoelasticity without thermoelastic dissipation, so solving the two in turn is the
monolithic solution.

**Nonlinear static steps** take temperature loads, or the steady conduction of their thermal
conditions solved first, ramped with the load factor from each material's reference temperature;
with nonlinear geometry the deformation gradient splits as F = F_m F_θ, F_θ = diag(1 + αᵢ ΔT)
(Lubarda 2004) ([Nonlinear static](nonlinear-static.md)).

**Explicit dynamics** takes a step's temperature loads as a thermal strain rate per element,
α ΔT / end time (the change reached linearly over the step), subtracted from each increment's
strain increment before the constitutive update, so it feeds J2 and Johnson–Cook plasticity
alike; isotropic expansion only ([Explicit dynamics](explicit-dynamics.md)).

![Coupled temperature–displacement step](../../media/manual/structural-heat-transfer-2.svg)

## Algorithm

`solve.heat`:

1. **Select.** The step named, or the only heat transfer step.
2. **Mesh** (`HeatMesh::new`): every section must be a solid section ("heat transfer in kind
   sections (section `name`); it has solid elements so far"); each material needs a conductivity
   ("material `name` has no conductivity"); the temperatures are numbered by node label; more than
   `max_dofs`: "the model has N temperatures; the limit is M".
3. **Constraints.** Tie rows (linear and quadratic faces of tet4, tet10, wedge6, hex8 and hex20,
   including mixed pairs), prescribed
   temperatures (a node held at two values is refused, naming both), the nested dissection order,
   the reduction checked against the factor budget. Every temperature prescribed: "every
   temperature is prescribed; there is nothing to solve".
4. **Assemble** K (with films), C for a transient step (an element without density and specific
   heat is refused, naming it), f; in element label order.
5. **Factor** the reduced K (steady) or C + θΔt K (transient) by Cholesky. A singular one is
   reported as "the temperature is undetermined at node N: no temperature boundary condition,
   convection or radiation reaches its part of the model". With radiation, each Newton iteration
   factors K + J (steady) or C + θΔt (K + J) (transient) afresh.
6. **Solve.** Steady: once (with temperature tables, until the Picard iteration settles; with
   radiation, until Newton's does). Transient: n increments, each a right-hand side and a back
   substitution (with temperature tables, a new assembly and factorization per Picard solve);
   the progress counts increments and the run checks for cancellation between them.
   Frames: the initial one and, to keep at most 50 000 000 temperature values (frames × nodes),
   every k-th increment, the last always kept. A non-finite temperature is refused as
   ill-conditioned.
7. **Recover.** Heat flux at the integration points and averaged at the nodes, at the end of the
   step; reactions; the heat each load carries in; for a steady step, a warning when the heat
   supplied and removed differ by more than 10⁻⁶ of the gross heat flows.

A coupled step runs steps 2–6 (steady) inside `solve.static` and then the
[linear static](linear-static.md#algorithm) solve with the thermal loads.

## Output

`solve.heat` reply (display units):

| Key | Meaning |
|---|---|
| `step`, `dofs`, `equations`, `factor_entries` | |
| `frames`, `end_time` | the stored frames and the last time (0 for a steady step) |
| `min_temperature`, `max_temperature` | `{node, value}` at the end of the step |
| `lowest_temperature`, `highest_temperature` | transient steps: `{node, value, time, increment, frame}` over every increment, saved or not (`frame` null when it was not saved; increment 0 is the initial temperature) |
| `temperature_bounds` | transient steps: `{lower, upper}`, the range the step's conditions allow (see below); null on a side a source or flux can pass |
| `heat_supplied` | fluxes, sources, convection and radiation at the end temperatures (Σ f − K T − r) |
| `heat_removed` | the total reaction heat flow; in a steady state it cancels `heat_supplied` |
| `heat_flows` | `loads` (per heat load: `name`, `type`, `heat` into the body, negative out), `reactions`, `imbalance` |
| `warnings` | |

**Temperatures outside their bounds.** Without a heat source or flux, a body's temperature stays
between the smallest and the largest of its initial, prescribed, sink and ambient temperatures (the
maximum principle of the heat equation; Protter & Weinberger 1967). Heat that only enters leaves
the lower bound standing, heat that only leaves the upper one. The finite element solution can
pass them: after a sudden change of a held temperature on a coarse mesh, the nodes behind the first
ones undershoot, often in the first increments only, so that the end of the step looks right (Rank,
Katz & Werner 1983). `solve.heat` then warns with the node, time and frame. The temperatures are not
clipped. Refine the mesh near the change and choose the increment with it: a smaller increment on
the same mesh can make the undershoot larger, and with `theta` below 1 a large one oscillates. The extremes and the warning belong to the solve's reply
and are not saved with the results.

The stored result has per frame the nodal temperatures and times, and at the end the nodal and
integration-point heat flux and the nodal reactions. `solve.probe` gives `temperature`,
`heat_flux` and `reaction` (heat per time) at nodes, at the end or at `frame`, with the frame's
`time`; `results.contour` draws `temperature`; `results.export.vtu` writes the temperature per
frame and the heat flux on the last. A coupled step's static result adds the nodal temperatures
(`max_temperature` in the reply, `temperature` in probes).

**The current.** `results.joule_heating` solves the current of a heat transfer or coupled step's
`joule_heating` loads from the model as it is now, so its answer never outlives a changed terminal,
conductivity or mesh; the heat step need not be solved. Per load it replies

| Key | Meaning |
|---|---|
| `set`, `nodes`, `elements`, `materials` | the conductor, its mesh counts, and its materials with their conductivities and Seebeck coefficients |
| `terminals` | per terminal `set`, `faces`, `potential`, `current` (A, positive into the conductor) and `power` |
| `resistance` | ΔV² / P, Ω, when the terminals are at exactly two potentials; null otherwise, and for a thermoelectric conductor |
| `loss`, `converted_power` | ∫ J²/σ dV, and ∫ S J·∇T dV: the power spent moving heat from cold to hot, negative where flowing heat generates it (0 without a Seebeck coefficient) |
| `terminal_power`, `relative_difference` | Σ V I (negative: the conductor feeds the circuit), and how far it is from the two above |
| `min_temperature`, `max_temperature` | of a thermoelectric conductor, whose heat is solved with the current; null otherwise |
| `current_imbalance` | the terminals' currents summed, A |
| `max_heat_density`, `max_current_density` | `{value, element, xyz}` over the integration points |
| `node_values`, `element_values` | for the `nodes` and `elements` asked for: φ; and E, J and the heat density J²/σ at the integration points (the Joule heat only: with a Seebeck current the converted power S J·∇T is left out) |

`current`, `resistance` and `electric_field` are in A, Ω and V/m in every unit system; the rest is in
display units.

## Worked example

The `heated-bracket` sample: the filleted steel L-bracket with both hole bores clamped, the end of
its upright held at 120 °C and the rest of its outside cooled by still air. One coupled
temperature–displacement step solves the steady conduction and then the thermal stress of the
growth the clamps hold back.

| | |
|---|---|
| **Geometry** | `tests/corpus/filleted-bracket`: 8 mm thick L-bracket, foot 60 mm along x, upright 50 mm along y, 40 mm along z, R6 fillet, an 8 mm hole through each leg |
| **Mesh** | `mesh.tet.generate`, tet10 of 4 mm: 20 899 elements, 35 468 nodes in this run (the count differs a little between platforms) |
| **Material** | steel: E = 210 GPa, ν = 0.3, ρ = 7 850 kg/m³, k = 50 W/(m K), c = 460 J/(kg K), α = 12 × 10⁻⁶/K, T_ref = 20 °C |
| **Boundary conditions** | `Clamp`: set `holes` (both bores) fixed; `Heater`: set `hot` (the upright's end face) at 120 °C |
| **Load** | `Air`: convection on set `skin` (every other outside face), h = 10 W/(m² K), T∞ = 20 °C |
| **Step** | `Heat`, coupled temperature–displacement (steady) |
| **Units** | mm, t, s, N, MPa; °C |

```json
[
  {"command": "file.sample", "params": {"name": "heated-bracket"}},
  {"command": "solve.static", "params": {"step": "Heat"}},
  {"command": "results.contour", "params": {"step": "Heat", "field": "temperature"}},
  {"command": "results.reactions", "params": {"step": "Heat", "sets": ["holes"]}},
  {"command": "solve.probe", "params": {"step": "Heat", "at": [[60, 4, 20], [4, 50, 20], [30, 4, 20]]}},
  {"command": "results.deformed", "params": {"step": "Heat", "show": true, "scale": "auto"}},
  {"command": "results.contour", "params": {"step": "Heat", "field": "von_mises", "range": {"max": 100}}}
]
```

Results from the `solve.static` reply, `results.contour`, `results.reactions` and `solve.probe`.
Opening the sample (meshing) took 8.7 to 14.0 s and the solve 7.8 to 14.1 s wall time in three
runs (Apple M4 Max, CPU, 14 threads, with other jobs running on the machine). The step has no
mechanical load, so the clamps' reactions must sum to zero, and a steady temperature without
heat sources lies between the air's and the heater's.

| Quantity | FieldCraft | Reference | Difference |
|---|---|---|---|
| `dofs`, `equations` | 106 404, 99 537 | | |
| `factor_entries` | 95 386 629 | | |
| Temperature range (`results.contour`) | 94.76 °C (node 35) to 120.0 °C (node 29) | within [20, 120] °C | — |
| Foot's end, node 339 at (60, 2.8, 19.5) | 94.90 °C; u = (0.0180, 0.0041, −0.0004) mm | | |
| Upright's end, node 10517 at (2.8, 50, 19.4) | 120.0 °C; u = (0.0039, 0.0203, −0.0006) mm | 120 °C (held) | 0 |
| Foot between the fillet and its hole, node 8211 at (29.5, 4.2, 19.6) | 97.78 °C; von Mises 69.5 MPa | | |
| `max_displacement` | 0.0506 mm, node 27 | | |
| `max_von_mises` | 1 105 MPa, node 35419 (edge of a clamped bore) | | |
| Reaction force on `holes` | (−6.4, −6.0, 7.7) × 10⁻¹⁰ N | 0 | |

![Steady temperature on the clamped steel bracket, 120 °C at the heated end of the upright falling to 95 °C at the end of the foot](../../media/manual/examples/structural-heat-transfer.svg)

![Von Mises stress of the restrained thermal growth on the deformed bracket, legend clamped at 100 MPa, the over colour round both clamped bores](../../media/manual/examples/structural-heat-transfer-2.svg)

**What to look at.** The temperature falls from the heater along the upright,
round the fillet and along the foot: conduction through the 8 mm section against convection from
its faces, a 25 K drop over the part. The bracket grows by α (T − T_ref), 0.9 to 1.2 × 10⁻³
strain, and the two clamped bores hold it back: the clamps' reactions balance each other to
10⁻⁹ N, as a self-equilibrated thermal load requires. Away from the bores the stress is tens of
MPa (69.5 MPa between the fillet and the foot's hole); at the bores a fully fixed face is a
stress singularity and its 1 105 MPa peak grows with mesh refinement, so the second picture
clamps the legend at 100 MPa (deformation scale 173).

## Verification

| Case | Reference | Error | Tolerance | Test |
|---|---|---|---|---|
| Steady conduction through a slab, every solid and formulation | theory: linear T, q = −k ΔT / L | T < 10⁻⁹, flux < 10⁻⁸, heat balance < 10⁻⁸ | exact | `slab_steady_conduction_is_linear_with_the_fourier_flux` |
| Slab with a uniform source and a convecting end (and with a surface flux), hex20 and tet10 | theory: quadratic T, exact at the nodes | 10⁻⁹ relative; heat balance 10⁻⁹ | exact | `slab_with_a_heat_source_and_convection` |
| Hollow cylinder, radial conduction | theory: T = T₁(1 − ln r / ln 2) and the heat flow | hex20 6 × 6: < 2·10⁻⁴ of ΔT; hex8 16 × 16: < 2·10⁻³; heat flow within 10 times that | as stated | `thick_cylinder_radial_conduction` |
| Semi-infinite solid with a step temperature, 100 hex8 | theory: erfc(x / 2√(κt)) (Carslaw & Jaeger 1959, §2.4) | < 5·10⁻³ for θ = ½ (200 increments) and θ = 1 (800) | as stated | `transient_conduction_into_a_semi_infinite_solid` |
| Two blocks of k = 10 and 40, non-matching meshes tied, ends at 20 and 100 | theory: series resistances (Incropera & DeWitt, §3.1) | interface 84, T and flux −640 to < 10⁻⁴ % | 10⁻⁹ rel. | `tie-heat-series` |
| Steel slab, conductivity falling with T (EN 1993-1-2 curve), ends at 20 and 700 °C, 8 hex8 | theory: Kirchhoff transform θ = ∫k dT linear in z (Carslaw & Jaeger 1959, §1.7) | T at z = 50, 100, 150 and the flux exact; hex20 within 1.7·10⁻³ of T (kelvin) at its midside nodes; the profile sags 45 K below a constant conductivity's | 10⁻⁹ rel. (hex8) | `kirchhoff-slab-steel`, `a_conductivity_falling_with_the_temperature_bows_the_slab_profile_as_kirchhoff_says` |
| Free thermal expansion, orthotropic α, every solid | theory: ΔL = α L ΔT, no stress | 10⁻¹²; stress < 10⁻⁶ | exact | `free_thermal_expansion_is_stress_free` |
| Bar held at both ends | theory: σ = −E α ΔT for any ν | 10⁻⁸ relative | exact | `constrained_bar_carries_minus_e_alpha_dt` |
| Bimetal strip, hex20 | theory: κ = 3 Δα ΔT / (2h) (Timoshenko 1925) | tip within 2 % | 2 % | `bimetal_strip_bends_as_timoshenko_says` |
| Coupled step against a heat step then a static step | consistency | temperatures identical; displacements to 10⁻¹² | exact | `coupled_step_matches_heat_then_static` |
| Thermal expansion in plane stress, plane strain, axisymmetric; plate held on every edge | theory: σzz = −EαΔT in plane strain; σ = −EαΔT/(1 − ν) biaxial | 10⁻⁹ displacement; 10⁻⁸ stress | exact | `thermal_expansion_in_every_theory`, `a_plate_held_on_every_edge_carries_the_biaxial_thermal_stress` |
| Trusses heated along their axis (rod2, rod3) | theory | 10⁻⁹ | exact | `trusses_take_thermal_strain_along_their_axis` |
| Confined heated hybrid block | theory: σ = −3KαΔT | 10⁻⁶ | exact | `heated_confined_block_carries_the_bulk_thermal_stress` |
| Bar held at its ends heated past yield (nonlinear) | theory | < 10⁻⁴ % | 10⁻⁸ rel. | `j2-heated-bar` |
| Free expansion and held block at a thermal stretch of 1.2 (nonlinear) | theory | < 10⁻⁴ % | 10⁻⁸ rel. | `nl-thermal-expansion` |
| Plate heated on one face, radiating from the other to 293.15 K and to 0 K, every solid and formulation | theory: q = ε σ (T_L⁴ − T_amb⁴), T linear across | T < 10⁻⁹ relative; radiated heat and balance < 10⁻⁹ | exact | `plate_cooled_by_radiation_alone_balances_its_heat` |
| The same plate cooled by convection (h 10, T∞ 295 K) and radiation (ε 0.9, 300 K) together | hand calculation: h (T_L − T∞) + ε σ (T_L⁴ − T_amb⁴) = q, radiation ~45 % of q | T < 10⁻⁹ relative; each load's heat < 10⁻⁸ | exact | `plate_with_convection_and_radiation_matches_the_hand_calculation` |
| Lumped cube (one hex8) cooling by radiation alone from 1000 K to 300 K surroundings, 600 s | theory: t = (F(T₀) − F(T)) / b with F the integral of 1/(T⁴ − T_amb⁴); to 0 K, T₀ (1 + 3bT₀³t)^(−⅓) | T(600 s) = 440.53 K; θ = ½ with 80, 160, 320 increments: 0.053, 0.013, 0.0033 K (order 2.0); θ = 1 with 160, 320: 1.28, 0.64 K (order 1.0); to 0 K: 425.8595 against 425.8632 K (9·10⁻⁶) | 10⁻⁴ of T₀; order 1.8–2.2 (θ = ½), 0.8–1.2 (θ = 1) | `lumped_body_cools_by_radiation_as_the_closed_form` |
| The plate's three cases in the oracle: to 293.15 K, to 0 K, with convection | theory: as above (Incropera & DeWitt, §1.3.1) | face temperatures and each load's heat < 10⁻⁴ % | 10⁻⁹ rel. (10⁻⁸ for the radiation–convection split) | `radiation-plate` |
| The lumped cube in the oracle, θ = ½ with 320 increments, to 300 K and to 0 K | theory: the lumped closed forms (Incropera & DeWitt, §5.3) | 7.5·10⁻⁶ and 8.6·10⁻⁶ of T | 2·10⁻⁵ rel. | `radiation-lumped-cube` |
| Radiation's Newton iterations | a cap per solve | `max_newton_iterations` 1 stops with "did not converge"; an increment of 10⁸ s from 1 K under 10⁴ K surroundings stops after 50 iterations, naming increment 1 | — | `radiation_newton_iterations_are_bounded`, `a_radiation_solve_stops_after_its_most_newton_iterations` |
| A cap of 5 iterations with 200 increments; an hour at Δt 0.05 s (72 000 increments, heavy) | per-increment count; the lumped closed form | 200 increments finish within 10⁻⁴ of T₀; the hour finishes on the closed form | 10⁻⁶ of T₀ | `every_increment_has_its_own_newton_iterations`, `a_long_radiating_transient_finishes` |
| Steady, surroundings at 0 K, no heat and no held temperature | refusal | "… raise the ambient", not a singular matrix | — | `a_steady_solve_with_nothing_above_0_k_is_refused` |
| Slab stepped at one end, hex8, θ = 1, two cells and eight | hand calculation of the first increment; the maximum principle | middle node 3.0357 °C after 10 s, below the 20 °C bound; −0.7547 °C with half the increment; no excursion with eight cells and 100 s | 10⁻⁹ rel. | `a_coarse_transient_reports_the_temperatures_outside_its_bounds` |
| Uniform bar 0.1 m × 10⁻⁴ m², σ = 10⁵ S/m, 0.1 V, every solid and formulation, either way round | theory: R = L/(σA) = 0.01 Ω, 10 A, 1 W, 10⁵ W/m³ everywhere | to round-off | 10⁻⁹ rel. (10⁻⁸ at the points) | `a_uniform_bar_has_its_resistance_and_uniform_heat` |
| The same bar with both ends at 300 K, k = 50, hex20 and tet10 | theory: T = 300 + Q x (L − x)/(2k), 302.5 K in the middle; 0.5 W out of each end | to round-off | 10⁻⁷ K, 10⁻⁷ W | `the_heated_bar_is_parabolic_and_loses_half_at_each_end` |
| The heated bar's elongation, and its reaction held at both ends (coupled step) | theory: α L ⅔ (2.5 K) = 2 µm; E A α (5/3 K) = 400 N | as stated | 10⁻⁶ rel. | `the_heated_bar_expands_by_its_mean_temperature` |
| Two conductivities in series | theory: the resistances add | to round-off | 10⁻⁹ rel. | `two_materials_in_series_add_their_resistances` |
| Radial current in a quarter hollow cylinder, r = 1 to 2, hex20 | theory: conductance (π/2) σ h / ln 2 | converges | 1 % on 2 × 2 elements, 0.1 % on 4 × 4 | `a_hollow_cylinder_converges_to_its_resistance_from_below` |
| Conductors that cannot be solved | a floating part, a missing conductivity, two terminals meeting at different potentials, a terminal without faces | located errors | — | `conductors_that_cannot_be_solved_are_refused_by_name` |
| Refusals and caps | undetermined temperature, missing conductivity, missing specific heat, caps with the byte estimate | located errors | — | `heat_steps_refuse_what_they_cannot_solve`, `heat_factor_cap_reports_value_bytes_before_allocation` |
| NAFEMS LE11, cylinder/taper/sphere under a temperature field | benchmark (target σ_zz = −105 MPa at A) | pending: no recipe yet | — | `nafems-le11` |

## Limitations

- Conduction in solid elements only: 2D, shell, beam and truss sections are refused in heat
  transfer and coupled steps.
- Shells and beams take no thermal strain (a warning says so in static steps).
- Coupled steps are steady and one way; transient coupled analysis is not implemented.
- Radiation goes to the surroundings only: faces do not exchange radiation with each other (no
  view factors, no enclosures), surfaces are gray and the emissivity is constant.
- Properties are constant in temperature unless the material has `temperature_dependent` tables
  (conductivity tables are isotropic); no contact conductance (ties are
  perfect conductors); conductivity along the global axes only.
- Joule heating is one way: σ does not follow the temperature, the potentials are steady, and there
  is no contact resistance and no AC skin effect. A tie between two parts of a conductor is refused:
  mesh them with shared nodes. The conductor is solid elements.
- Thermoelectric conductors: steady steps only, S and σ constant and isotropic (so no Thomson heat),
  terminals at given potentials (not a given current or load resistance; two ends at the same
  potential, a short circuit, take a very small difference), leads of S = 0.
- Transient steps use fixed, equal increments (at most 100 000).
- Ties in heat transfer take linear and quadratic solid faces (tet4, tet10, wedge6, hex8, hex20,
  including mixed pairs).
- Explicit dynamics takes isotropic expansion only and no heat conduction; explicit trusses take
  no thermal strain (a warning says so).
- The deck writers refuse heat transfer and coupled temperature–displacement steps by name.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/solve.rs` | `HEAT` spec, `run_heat`; `run_static` for coupled steps |
| `crates/solver/src/heat.rs` | `HeatMesh`, `solve_heat`, `run` (steady and θ-method), `temperatures_at`, `fluxes`, `load_flows`, `MAX_TEMPERATURE_VALUES` |
| `crates/solver/src/joule.rs` | `joule_heating`, the heat it passes to the heat step, and thermoelectric currents (`Settling`) |
| `crates/solver/src/mixing.rs` | Anderson's mixing for fixed points |
| `crates/engine/src/cmd/joule.rs` | `results.joule_heating` |
| `crates/fem/src/heat.rs` | `Conduction` (conductivity, capacity, source, dissipation, carried heat, flux), `face_weights`, `face_film`, `HEAT_DOFS` |
| `crates/solver/src/analysis.rs` | `static_on`: the coupled step's temperatures and thermal loads |
| `crates/solver/src/system.rs` | `temperature_loads`, `add_thermal_loads` |
| `crates/fem/src/element.rs`, `plane.rs`, `truss.rs`, `hybrid.rs` | `thermal_load`, `stresses_with` |
| `crates/model/src/steps.rs` | `Transient` and its validation, `MAX_HEAT_INCREMENTS` |
| `crates/engine/src/results.rs` | `heat_flows` |

## References

- O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu. *The Finite Element Method: Its Basis and Fundamentals*, 7th ed. Butterworth-Heinemann, 2013.
- T. J. R. Hughes. *The Finite Element Method.* Dover, 2000.
- M. H. Protter, H. F. Weinberger. *Maximum Principles in Differential Equations.* Prentice-Hall, 1967.
- E. Rank, C. Katz, H. Werner. *On the importance of the discrete maximum principle in transient analysis using finite element methods.* IJNME 19(12):1771–1782, 1983.
- V. A. Lubarda. *Constitutive theories based on the multiplicative decomposition of deformation gradient: thermoelasticity, elastoplasticity, and biomechanics.* Appl. Mech. Rev. 57(2):95–108, 2004.
- S. Timoshenko. *Analysis of bi-metal thermostats.* J. Opt. Soc. Am. 11(3):233–255, 1925.
- F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine. *Fundamentals of Heat and Mass Transfer*, 7th ed. Wiley, 2011.
- H. S. Carslaw, J. C. Jaeger. *Conduction of Heat in Solids*, 2nd ed. Oxford, 1959.
- NAFEMS. *The Standard NAFEMS Benchmarks*, TNSB Rev. 3, October 1990.
- J. D. Jackson. *Classical Electrodynamics*, 3rd ed. Wiley, 1999.
