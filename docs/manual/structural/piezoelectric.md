# Piezoelectric statics

`solve.piezoelectric` computes a structure with parts of poled ceramic between electrodes: an
**actuator**, which moves when a voltage is put on it, or a **sensor**, which gives a charge or a
voltage when it is loaded. Displacements and electric potential are solved together.

| | |
|---|---|
| **Command** | `solve.piezoelectric` (takes a `static` step's loads and boundary conditions; stores nothing) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Linear piezoelectricity (IEEE Std 176-1987); the potential on the element's own shape functions; sparse LDLᵀ of both unknowns |
| **Verified by** | `crates/solver/tests/piezo.rs`: free, sheared and clamped blocks, a squeezed sensor, a stack, a disc, a series bimorph |

## Synopsis

A plate with 200 V across its thickness:

```json
[
  {"command": "model.step.create", "params": {"name": "Hold", "procedure": {"type": "static"},
    "boundary_conditions": ["base"]}},
  {"command": "solve.piezoelectric", "params": {"step": "Hold",
    "regions": [{"set": "Plate", "poling": [0, 0, 1], "d31": -170e-12, "d33": 370e-12, "d15": 580e-12,
      "permittivity_across": 1700, "permittivity_along": 1800}],
    "electrodes": [{"set": "Bottom", "voltage": 0}, {"set": "Top", "voltage": 200}]}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a static step | the only one | its loads and boundary conditions |
| `regions` | up to 200 rows | — | the parts of poled ceramic; everything else is not electric |
| `regions[].set` | a set of elements | — | solids, or 2D elements of a plane strain or axisymmetric section |
| `regions[].poling` | a direction | — | the axis the ceramic was poled along; in the plane of a 2D model |
| `regions[].d31`, `d33`, `d15` | m/V | — | strain per electric field: across and along the poling axis for a field along it, and in shear for a field across it |
| `regions[].permittivity_across`, `permittivity_along` | above 0 | — | relative permittivities at constant stress, ε₁₁ᵀ/ε₀ and ε₃₃ᵀ/ε₀ |
| `electrodes` | up to 200 rows | — | the conductors on the ceramic |
| `electrodes[].set` | faces, edges or nodes | — | what the conductor covers |
| `electrodes[].voltage` | V | | its potential |
| `electrodes[].charge` | C | | or the charge put on it: 0 when nothing is connected |
| `nodes` | up to 1000 labels | none | nodes whose displacement and potential to reply |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

The electric quantities are in SI units whatever the display's. Data sheets give d in pC/N, which is
the same as pm/V: 370 pC/N is `370e-12`. The elastic constants are those of the section's material and
must be the ones at constant field (short circuit), sᴱ in data sheets.

Each ceramic part, or each group of parts joined by an electrode, needs one electrode with a voltage.
Two electrodes may not share a node.

## Theory

With the field E = −∇φ, the stress and the electric displacement are

```text
σ = D ε − eᵀ E,    𝔻 = e ε + εˢ E,    e = d D,    εˢ = εᵀ − d D dᵀ
```

A poled ceramic behaves the same in every direction across its poling axis, so three strain
coefficients and two permittivities are enough. With the potential interpolated like the
displacements (Allik and Hughes 1970),

```text
K u + C φ = f,    Cᵀ u − P φ = −q
```

The nodes of an electrode share one potential. The matrix is symmetric quasi-definite, which has an
LDLᵀ factor in any order of its unknowns (Vanderbei 1995).

Constants that would turn out more energy than is put in, εˢ not positive, are refused.

## Output

| Key | Meaning |
|---|---|
| `electrodes` | per electrode its `set`, `voltage` (V) and `charge` (C); over the section's thickness in plane strain, the full circle in an axisymmetric model |
| `max_displacement` | the `node` that moves most and how far |
| `max_field` | the `element` with the largest electric field at an integration point, V/m: compare it with the ceramic's depoling field |
| `nodes` | per asked node its `displacement` and `potential` (V; null outside the ceramic) |
| `warnings` | what the analysis left out |

The capacitance of a two-electrode device is the charge at 1 V, with no load.

## Limits

- Linear: no hysteresis, depoling or creep of the ceramic. The strain follows the field either way.
- The field in the air around the ceramic is left out; its permittivity is a thousandth of a ceramic's.
- No temperature loads (a ceramic is pyroelectric too), contact, plane stress, generalised plane strain
  or shells of ceramic. A thin patch needs solid elements; a shell elsewhere in the structure is fine.
- Full integration only: ceramic elements with reduced integration, incompatible modes or a hybrid pressure are
  refused, as the electric coupling is not integrated or condensed with them yet.
- In bending, use quadratic elements: the potential is quadratic through a layer that bends.
- Statics: [piezoelectric response](piezoelectric-response.md) has the impedance and the vibration.

## References

- ANSI/IEEE Std 176-1987, *IEEE Standard on Piezoelectricity*.
- H. Allik, T. J. R. Hughes, "Finite element method for piezoelectric vibration", *Int. J. Numer.
  Meth. Engng* 2:151–157, 1970.
- R. J. Vanderbei, "Symmetric quasidefinite matrices", *SIAM J. Optim.* 5(1):100–113, 1995.
