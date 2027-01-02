# Consolidation

`solve.consolidation` computes how a porous elastic solid full of fluid settles over time: a clay
layer under a new building, a dam's core, a rock, a cartilage. At first the fluid carries most of the
load, because it cannot get out; as it drains, the load passes to the solid and the surface sinks.

| | |
|---|---|
| **Command** | `solve.consolidation` (takes a `static` step's loads and boundary conditions; stores nothing) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Biot's linear theory; Taylor–Hood elements (quadratic displacements, linear pore pressure); Alexander's two-stage L-stable method of order 2; sparse LDLᵀ |
| **Verified by** | `crates/solver/tests/consolidation.rs`: Terzaghi's column, de Leeuw's cylinder |

## Synopsis

```json
[
  {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"},
    "boundary_conditions": ["sides", "base"], "loads": ["fill"]}},
  {"command": "solve.consolidation", "params": {"step": "Load", "conductivity": "1e-8 m/s",
    "fluid_weight": "9800 N/m³", "drained": ["Top"], "duration": "3e7 s", "nodes": [11]}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a static step | the only one | its loads, in full and constant from t = 0, and its boundary conditions |
| `conductivity` | above 0 | — | the hydraulic conductivity k, a speed |
| `fluid_weight` | above 0 | — | the fluid's unit weight γ, a force per volume |
| `drained` | sets of faces, edges or nodes | — | where the fluid leaves freely, p = 0; every other surface is sealed |
| `duration` | above 0 | — | the time covered |
| `biot` | above 0, to 1 | 1 | Biot's coefficient α; 1 when the grains do not compress |
| `porosity` | between 0 and 1 | none | the pores' share of the volume n, at most α; required when `fluid_bulk_modulus` is supplied or `biot` is below 1 |
| `fluid_bulk_modulus` | above 0 | does not compress | the fluid's bulk modulus K_f |
| `stages` | 1 to 40 | 8 | stages of the history, the increment of each twice that of the one before |
| `increments` | 1 to 1000 | 10 | increments per stage |
| `nodes` | up to 100 labels | none | nodes whose histories to reply |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

The materials' elastic constants are those of the **drained** skeleton. The elements must be tet10 or
hex20, or tri6 or quad8 in plane strain or axisymmetric models.

## Theory

The total stress is the skeleton's own (the effective stress) less the share α of the pore pressure p:
σ = D ε − α p I. The fluid seeps by Darcy's law, and what leaves a volume is what its pores lose:

```text
∇·σ + b = 0,    ∂ζ/∂t = ∇·(κ ∇p),    ζ = α ∇·u + p/M,    κ = k/γ
1/M = n/K_f + (α − n)(1 − α)/K
```

K is the skeleton's drained bulk modulus and (1 − α) = K/K_s defines the grains' K_s (Coussy 2004).
The loads act on a body whose fluid has not moved, ζ = 0. p is the pressure **above** its value at
rest: the weight of the fluid itself does not enter.

An initial stress field of the model acts as in `solve.static`: it is the skeleton's own (effective) stress
σ₀ before the loads, so σ = σ₀ + D ε − α p I. One that balances the loads leaves the body at rest; the part
of the loads it does not balance goes to the fluid first and then consolidates.

With displacements on the element's quadratic functions and the pressure linear between its corners,

```text
K u − Q p = f,    ζ̇ = −H p,    ζ = Qᵀ u + S p
```

The pair stays free of pressure oscillations when the fluid has had no time to move. Alexander's method
damps what it cannot resolve, however long the increment, so the increments may double again and again.
Every solve has one symmetric quasi-definite matrix per stage, which has an LDLᵀ factor in any order of
its unknowns (Vanderbei 1995).

For a layer of thickness L drained on one side, the time to settle follows the time factor
T = c t/L², c = κ (λ + 2G) for α = 1 and an incompressible fluid: half the settlement is done at
T = 0.197, and nine tenths at T = 0.848.

## Output

| Key | Meaning |
|---|---|
| `times` | the end of each increment |
| `mean_pore_pressure` | the pore pressure averaged over the volume, at each time |
| `peak_pore_pressure` | per time, the `node` of the largest pore pressure in magnitude and its `value` |
| `max_displacement` | the largest displacement at the end: `node`, `value` |
| `nodes` | per node asked for, its `displacement` ([x, y, z]) and `pore_pressure` at each time |
| `warnings` | what the analysis leaves out |

## Verification

| Case | Reference | Tolerance | Test |
|---|---|---|---|
| Column drained at its top, hex20 and tet10, 10 cells: pressure at the base, average pressure, settlement | theory (Terzaghi 1943) | 0.4 % of the first pressure | `a_column_consolidates_as_terzaghi_says` |
| The same with a fluid and grains that compress | theory: p₀ = P α/(α² + M_c/M), c = κ M_c/(α² + M_c/M) with M_c = λ + 2G | 0.4 % | the same |
| Cylinder squeezed and drained at its surface, 16 quad8: the pressure at its middle, which first rises 16 % above the load (Mandel–Cryer effect), and its drained radius | theory (de Leeuw 1965) | 0.6 % of the load; 0.1 % | `a_squeezed_cylinder_shows_the_mandel_cryer_effect` |
| The column with an initial stress that carries half the load | theory: the response to the other half; `solve.static` at the end | 10⁻⁶ of the load and of the final settlement | `an_initial_stress_carries_its_share_of_the_load` |
| Linear pressures against linear displacements on distorted elements | exact integrals | 10⁻¹⁰ | `poro::tests` |

## Limitations

- One conductivity, porosity and fluid for the whole model, the same in every direction; the elastic
  constants may differ from material to material.
- Loads are constant: a load that follows an amplitude is refused, and so are temperature loads and
  contact. A prescribed displacement acts in full from t = 0 too.
- Small strains and elastic skeletons; plasticity is left out with a warning.
- Fully saturated. No flow or pressure can be prescribed but p = 0.
- No fluid passes through ties, which join displacements only (a warning says so).
- Right after loading, the pressure falls from its full value to zero within a layer about √(c t) deep
  at a drained surface. Until that is as deep as an element, the pressures next to the surface are not
  accurate; refine there to see early times.
- The history is a reply: it is not stored in the model or drawn.

## Implementation

| File | Contents |
|---|---|
| `crates/fem/src/poro.rs` | the element integrals |
| `crates/solver/src/consolidation.rs` | `solve_consolidation` |
| `crates/engine/src/cmd/consolidation.rs` | the command |

## References

- M. A. Biot. *General theory of three-dimensional consolidation.* J. Appl. Phys. 12:155–164, 1941.
- K. Terzaghi. *Theoretical Soil Mechanics.* Wiley, 1943.
- E. de Leeuw. *The theory of three-dimensional consolidation applied to cylindrical bodies.* Proc. 6th Int. Conf. Soil Mech. Found. Eng., 1965.
- O. Coussy. *Poromechanics.* Wiley, 2004.
- C. Taylor, P. Hood. *A numerical solution of the Navier–Stokes equations using the finite element technique.* Comput. Fluids 1:73–100, 1973.
- R. Alexander. *Diagonally implicit Runge–Kutta methods for stiff O.D.E.'s.* SIAM J. Numer. Anal. 14(6):1006–1021, 1977.
- R. J. Vanderbei. *Symmetric quasidefinite matrices.* SIAM J. Optim. 5(1):100–113, 1995.
