# Electrostatics

`solve.electrostatic` finds the electric field between conductors, through vacuum and dielectrics, with the
conductors' charges and their capacitances: a capacitor, a cable, an insulator, the electrodes of an
electron gun.

| | |
|---|---|
| **Command** | `solve.electrostatic` |
| **Step procedure** | none: it takes the mesh of the space between the conductors, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Galerkin finite elements for the potential; one sparse Cholesky factor, one solve for each conductor |
| **Verified by** | `crates/solver/tests/electrostatic.rs`: parallel plates with two dielectrics; concentric cylinders as a plane section, an axisymmetric one and a solid; concentric spheres, and a floating shell between them |

## Synopsis

Mesh the **space between the conductors**, not the conductors. Two plates 2 mm apart, 10 mm high and 30 mm
deep:

```json
[
  {"command": "mesh.block", "params": {"body": "Gap", "kind": "quad4", "divisions": [2, 1],
    "corners": [[0, 0, 0], [2, 0, 0], [2, 10, 0], [0, 10, 0]],
    "edges": [{"corners": [1, 4], "name": "left"}, {"corners": [2, 3], "name": "right"}]}},
  {"command": "model.set.create", "params": {"name": "Anode", "geometry": [{"body": "Gap", "edge": "left"}]}},
  {"command": "model.set.create", "params": {"name": "Cathode", "geometry": [{"body": "Gap", "edge": "right"}]}},
  {"command": "solve.electrostatic", "params": {"section": "plane", "thickness": 30,
    "conductors": [{"set": "Anode", "potential": "2 kV"}, {"set": "Cathode", "potential": 0}]}}
]
```

The capacitance is ε₀A/d = 1.328 pF and the field 1 MV/m.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `conductors` | rows of `set` with `potential` or `charge`, up to 100 | — | each set is at one potential |
| `dielectrics` | rows of `set` and `material` | none | elements with the relative permittivity of a material's `electromagnetic` |
| `section` | `solid`, `plane` or `axisymmetric` | `solid` | the solid elements, or the 2D ones as a section |
| `thickness` | positive | 1 m | the depth of a plane section |
| `set` | a set of elements | every one | the elements that are solved |
| `nodes` | up to 1000 labels | none | nodes whose potential and field the reply gives |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

A conductor is a set of faces, edges, nodes or elements. One given by its `charge` floats: 0 for a shield
that is only insulated. At least one has a potential, which the others are measured against. Elements in no
row of `dielectrics` are vacuum. An axisymmetric section revolves about the Y axis, with X the radius.

**Where no conductor is, no field line crosses the mesh's boundary.** That is right at a symmetry plane,
and near enough at a boundary far from the conductors.

The reply gives each conductor's `potential` and `charge`; the `capacitance` matrix, whose row i and column
j is the charge on conductor i for 1 V on conductor j and 0 on the others; the `energy`; the largest field
`max_field` at an integration point, and that of each dielectric, to hold against its breakdown strength.
Charges, capacitances and energy are of the part that is meshed: half of a body cut by a symmetry plane has
half of them.

The capacitance between two conductors alone is the first entry of the matrix, or minus the second. Among
several, minus the entry at i and j is the capacitor between them in an equivalent circuit, and the sum of
row i the one from conductor i to a ground at infinity or around them, 0 where no line leaves the mesh.

## Theory

Without free charge in the medium the potential satisfies ∇·(ε∇φ) = 0, and E = −∇φ. With φᵢ the potential
when conductor i is at 1 V and the others at 0, the charges are Qᵢ = Σ Cᵢⱼ Vⱼ with

```text
Cᵢⱼ = ∫ ε ∇φᵢ·∇φⱼ dV
```

(Jackson 1999, §1.11), and the energy ½ Σ Qᵢ Vᵢ. A floating conductor's potential follows from its charge
and these capacitances. The error of a capacitance is the square of the field's, so it is good on a mesh on
which the field itself is still rough.

A conductor's sharp edge has an infinite field: `max_field` there grows without end as the mesh is refined.
Round the edge as the part has it. At a node the field is the mean of the elements around it, so across a
dielectric's surface, where it jumps, neither side's.

ε₀ = 1/(μ₀c²) with the conventional μ₀ = 4π × 10⁻⁷ N/A², 8.8541878 × 10⁻¹² F/m.

## Limitations

- No open boundary: mesh far enough out, or close the space with a grounded conductor.
- No charge in the space or on a dielectric's surface. A beam's is in
  [`solve.charged_particles`](charged-particles.md).
- Dielectrics are linear, isotropic and without loss; no current leaks through them.
- The force on a conductor is not given.
- Nothing is drawn: the reply has the field at the nodes asked for. Particles fly through it with
  [`solve.charged_particles`](charged-particles.md).

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/electrostatic.rs` | `ELECTROSTATIC` spec, `run` |
| `crates/solver/src/electrostatic.rs` | `solve_electrostatic`, `ElectrostaticInput`, `ElectrostaticResult` |
| `crates/fem/src/electrostatic.rs` | `Electrostatic`, the element's matrix and field |

## References

- J. D. Jackson. *Classical Electrodynamics.* 3rd ed., Wiley, 1999.
- D. J. Griffiths. *Introduction to Electrodynamics.* 4th ed., Pearson, 2013.
- J.-M. Jin. *The Finite Element Method in Electromagnetics.* 3rd ed., Wiley, 2014.
