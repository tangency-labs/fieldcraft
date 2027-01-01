# Brittle fracture

`solve.fracture` finds where a brittle part cracks, the path the cracks take and the load the part
still carries. The crack is a **damage field**, 0 in whole material and 1 in the crack, so nothing has
to be known about its path and no special mesh follows its front: cracks start, turn, branch and join
by themselves.

| | |
|---|---|
| **Command** | `solve.fracture` (takes a `static` step's loads and boundary conditions; stores nothing) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Phase-field fracture (Bourdin, Francfort and Marigo 2000) with the tension split of Miehe et al. (2010) in the hybrid form of Ambati et al. (2015); alternate minimisation; sparse Cholesky |
| **Verified by** | `crates/solver/tests/phase_field.rs`: the closed-form softening of an even bar and sheet, its strength, a given crack's profile and energy, a crack pressed shut, Griffith's load of a long strip (its test is ignored by the normal gate: heavy run only) |

## Synopsis

A plate with a slit, pulled at its top edge:

```json
[
  {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"},
    "boundary_conditions": ["base", "pull"]}},
  {"command": "solve.fracture", "params": {"step": "Pull", "length": "0.2 mm", "watch": "Top",
    "regions": [{"set": "Plate", "toughness": "2700 N/m"}]}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a static step | the only one | its loads and boundary conditions, which all grow together from zero |
| `regions` | up to 200 rows | — | the parts that can crack; everything else stays whole |
| `regions[].set` | a set of elements | — | solids, or plane stress, plane strain or axisymmetric elements, of an isotropic material |
| `regions[].toughness` | above 0 | — | Gc, the energy a crack takes per area; 1 N/m = 1 J/m² |
| `length` | above 0 | — | l, the length a crack is spread over |
| `crack` | faces, edges or nodes | none | what is cracked from the start |
| `watch` | a set of faces, edges or nodes (not elements) | none | whose reaction and mean displacement to reply at every increment |
| `increments` | 1 to 1000 | 50 | equal load increments |
| `max_passes` | 1 to 100000 | 2000 | most turns between displacements and damage in one increment |
| `nodes` | up to 1000 labels | none | nodes whose displacement and damage to reply |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

Data sheets often give the fracture toughness K_Ic instead: Gc = K_Ic² (1 − ν²)/E.

### Choosing the length

The length does two things:

- **It sets the mesh.** Elements where the crack may run are at most l/2 long. Coarser ones give the
  crack more energy than its toughness, by about the share s/(2l) for elements of size s; the reply
  warns when that happens where the damage is 0.95 or more at the final increment.
- **It sets the strength** of material with no crack in it. In uniaxial tension with ν = 0 it is

  ```text
  σ = (9/16) √(E Gc/(3 l)),    so    l = 27 E Gc/(256 σ²)
  ```

Take l from the measured strength where cracks start in smooth material. From a sharp crack or slit
the load hardly depends on l, as long as l is far smaller than the crack and the part around it.

A real slit is best a gap in the mesh. `crack` serves for one that the mesh does not have: the row
of elements beside it softens with it.

### Following the load down

Pull the part by a prescribed displacement and watch the reaction: it rises, peaks and falls as the
crack grows. Under a given force there is no equilibrium past the peak, and the part comes apart
within one increment. A crack that runs at one load takes about one turn per element it crosses, so
the increments around the peak take most of the time.

## Theory

The displacements u and the damage d minimise

```text
∫ [(1 − d)² + κ] ψ(ε) dV + ∫ Gc/(2l) (d² + l² |∇d|²) dV
```

The second integral tends to Gc times the crack's area as l goes to zero, which is Griffith's energy.
κ = 10⁻⁷ is a remaining stiffness that keeps a severed piece from floating.

Only tension cracks. The energy is split by the signs of the principal strains εᵢ and of their sum,

```text
ψ± = ½ λ ⟨tr ε⟩±² + μ Σ ⟨εᵢ⟩±²
```

and the damage is driven by H, the largest ψ⁺ the point has seen, so a crack does not heal when it is unloaded:

```text
(Gc/l + 2H) d − Gc l ∇²d = 2H
```

H never falls, but d is solved anew for each increment: where the damage gathers in one place, a node beside it can lose a
little of its own.

Where ψ⁺ < ψ⁻ the crack is closed and carries the whole stress. That is decided from the increment
before.

With one field held the equation of the other is linear, so each increment solves them in turn until
no node's damage changes by more than 0.001. The elements are fully integrated displacement elements,
whatever the section's formulation.

## Output

| Key | Meaning |
|---|---|
| `increments` | per increment its load `factor`, `stored_energy`, `crack_energy`, `max_damage`, the `passes` it took, whether the damage `settled`, and with `watch` the set's `reaction` and mean `displacement` |
| `peak` | with `watch`: the load `factor` of the largest `reaction`, and its size |
| `apart` | whether the part came apart: the energy it stores at a given load changed a hundredfold. The increments stop there |
| `cracked` | the `count` and the first 1000 labels of the `nodes` with a damage of 0.95 or more, at the last increment |
| `nodes` | per asked node its `displacement` and `damage` at the last increment (the damage is null outside the regions) |
| `warnings` | what the analysis left out, elements too long for the crack, increments that had not settled |

With one toughness for every region, `crack_energy` divided by it is the cracks' area, a little too large on coarse elements,
plus the damage spread through highly strained material. Divide both in one unit system: joules by a toughness in N/m gives
m², and millijoules by one in N/mm gives mm² (2700 N/m is 2.7 N/mm). The reply's `units` name the unit of `crack_energy`: mJ
in the default display units, J in SI ones.

## Limits

- Quasi-static: a crack that runs is a sequence of equilibria, without inertia, so its speed and the
  branching of fast cracks are not modelled.
- The loads grow in proportion, once; no load histories or fatigue.
- Isotropic linear elastic material and small strains; no plasticity, contact, temperature loads or
  initial stress. A closed crack does not slide: it carries shear too.
- No shells, trusses or beams crack, nor generalised plane strain elements; they may be elsewhere in
  the structure. Axisymmetric elements with twist are refused anywhere in the model.
- Even before the peak a little damage spreads through strained material, so the response bends
  before it breaks.
- On a perfectly symmetric mesh, which of two equal paths the crack takes is decided by round-off.

## References

- B. Bourdin, G. A. Francfort, J.-J. Marigo, "Numerical experiments in revisited brittle fracture",
  *J. Mech. Phys. Solids* 48:797–826, 2000.
- B. Bourdin, G. A. Francfort, J.-J. Marigo, "The variational approach to fracture", *J. Elasticity*
  91:5–148, 2008.
- C. Miehe, M. Hofacker, F. Welschinger, "A phase field model for rate-independent crack
  propagation", *Comput. Methods Appl. Mech. Engrg* 199:2765–2778, 2010.
- M. J. Borden, C. V. Verhoosel, M. A. Scott, T. J. R. Hughes, C. M. Landis, "A phase-field
  description of dynamic brittle fracture", *Comput. Methods Appl. Mech. Engrg* 217–220:77–95, 2012.
- M. Ambati, T. Gerasimov, L. De Lorenzis, "A review on phase-field models of brittle fracture and a
  new fast hybrid formulation", *Comput. Mech.* 55:383–405, 2015.
