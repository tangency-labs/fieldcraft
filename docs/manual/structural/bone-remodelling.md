# Bone remodelling

`solve.bone_remodelling` computes how bone adapts to its loads: it grows denser where it is strained
more than it is used to and withers where it is strained less, as beside a stiff implant that carries
the load in its place (stress shielding).

| | |
|---|---|
| **Command** | `solve.bone_remodelling` (takes the loads and boundary conditions of `static` steps; stores nothing) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Strain-adaptive remodelling (Huiskes et al. 1987; Weinans et al. 1992) with the density on the nodes (Jacobs et al. 1995); backward Euler in time; sparse Cholesky |
| **Verified by** | `crates/solver/tests/remodelling.rs`: the density over time and in balance under an even stress, weighted load cases, a bar pulled evenly along its length, the lazy zone, the instability at a held strain |

## Synopsis

A femur with two load cases, standing three times as often as climbing:

```json
{"command": "solve.bone_remodelling", "params": {"set": "Femur",
  "cases": [{"step": "Stand", "weight": 3}, {"step": "Climb", "weight": 1}],
  "reference_density": "1200 kg/m^3", "stimulus": 4, "rate": 1, "days": 730}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `set` | a set of elements | — | the bone: solids, or plane stress, plane strain or axisymmetric elements, of one isotropic material |
| `cases` | up to 50 rows | — | the loads the bone answers to |
| `cases[].step` | a static step | — | its loads and boundary conditions |
| `cases[].weight` | above 0 | 1 | how often they come, against the other cases |
| `reference_density` | above 0 | — | ρ₀, the apparent density at which the bone has its material's Young's modulus |
| `exponent` | above 0 | 3 | γ, the power of the density the stiffness follows |
| `start_density` | above 0 | `reference_density` | the density everywhere at the start |
| `least_density`, `most_density` | above 0 | 10 and 1740 kg/m³ | the bounds of the density |
| `stimulus` | above 0 | — | k, the strain energy per mass in balance, J/kg |
| `lazy_zone` | 0 up to 1 | 0 | s, the share of k on either side in which nothing happens |
| `rate` | above 0 | — | B, the change of density in kg/m³ per day and per J/kg off balance |
| `days` | above 0 | — | how long |
| `increments` | 1 to 1000 | 100 | equal time increments |
| `nodes` | up to 1000 labels | none | nodes whose density and stimulus to reply |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

Everything outside the `set`, an implant for example, keeps its stiffness.

`stimulus` and `rate` belong to the bone and to how the loads are idealised: take them from the study
the loads come from. The rate and the time matter only as their product, and the bone in balance does
not depend on them. A common way to set k for an implant study is to compute the healthy bone's own
strain energy per mass under the same load cases.

## Theory

Bone cells sense the strain energy per mass, averaged over the load cases,

```text
S = Σ wᵢ Uᵢ / (ρ Σ wᵢ)
```

and the density follows it:

```text
dρ/dt = B (S − (1 + s) k)    where S > (1 + s) k
        B (S − (1 − s) k)    where S < (1 − s) k
        0                    in between
```

within its bounds. The stiffness follows the density, E = E₀ (ρ/ρ₀)^γ with γ near 3 for compact and
trabecular bone alike (Carter and Hayes 1977), and Poisson's ratio stays.

The density lives on the nodes and varies inside the elements. U at a node is the energy of the mean
stress around it in bone of the node's own density. Each time increment is a backward Euler step at
every node with the stress held, so a large increment comes near the balance and never overshoots it.

For γ > 1 a denser strut takes load off its neighbours, which then wither: an even block under an
uneven load turns into separate struts, much as trabecular bone does. This is a property of the
theory (Weinans et al. 1992), not of the solver. How fine the struts are depends on the mesh; the mass
and the overall stiffness depend on it far less.

## Output

| Key | Meaning |
|---|---|
| `start_mass` | the bone's mass at the start |
| `increments` | per increment the `day`, the `mass`, the `largest_change` of a node's density, and the `active_nodes`: those neither in balance nor at a bound |
| `settled` | whether every node came within 1 % of k of its balance, or to a bound; the increments stop there |
| `lowest`, `highest` | the node with the least and the most `density` at the end |
| `nodes` | per asked node its `density`, and its `stimulus` S in J/kg at the last solve |
| `warnings` | what the analysis left out |

## Limits

- Isotropic bone: the density changes, no fibre or trabecular direction.
- One start density for the whole bone; densities from CT data are not read yet.
- Linear elastic with small strains; no contact, temperature loads or initial stress. A bonded
  implant is modelled by shared nodes or a tie.
- No gravity and no centrifugal loads, which would have to follow the density: they are refused.
- No damage: the theory has no limit above which overloaded bone is resorbed.
- Elements of the bone are fully integrated displacement elements, whatever their section's
  formulation.

## References

- R. Huiskes, H. Weinans, H. J. Grootenboer, M. Dalstra, B. Fudala, T. J. Slooff, "Adaptive
  bone-remodeling theory applied to prosthetic-design analysis", *J. Biomech.* 20:1135–1150, 1987.
- H. Weinans, R. Huiskes, H. J. Grootenboer, "The behavior of adaptive bone-remodeling simulation
  models", *J. Biomech.* 25:1425–1441, 1992.
- C. R. Jacobs, M. E. Levenston, G. S. Beaupré, J. C. Simo, D. R. Carter, "Numerical instabilities in
  bone remodeling simulations: the advantages of a node-based finite element approach", *J. Biomech.*
  28:449–459, 1995.
- D. R. Carter, W. C. Hayes, "The compressive behavior of bone as a two-phase porous structure",
  *J. Bone Joint Surg. Am.* 59:954–962, 1977.
