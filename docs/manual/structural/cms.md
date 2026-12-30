# Craig–Bampton component mode synthesis (CMS)

`solve.cms` reduces a linear structural finite-element model into a compact Craig–Bampton
superelement (Craig & Bampton 1968), retaining physical **boundary (interface)** degrees of
freedom `b` together with a chosen number of **fixed-interface normal modes** `q_m`. Setting
`modes: 0` yields pure Guyan static condensation (Guyan 1965). The reduced symmetric stiffness
`K_r` and mass `M_r` can be checked directly via an optional reduced eigenproblem solve, used for
static condensation and full-space displacement recovery, embedded in the reply for small systems,
or exported to a self-describing JSON file (`fieldcraft.cms/1`) in the session's consistent unit
preset.

| | |
|---|---|
| **Command** | `solve.cms` (session query, not journalled) |
| **Solver** | `crates/solver/src/cms.rs` (CPU, f64) |
| **Method** | Craig–Bampton fixed-interface CMS (Craig & Bampton 1968; Craig & Kurdila 2006), Guyan static condensation (`modes: 0`, Guyan 1965), single sparse Cholesky factor of `K_ii`, shift-invert block Lanczos for fixed-interface modes (`crates/solver/src/eigen.rs`), diagonally scaled dense Cholesky + Householder/QR for optional reduced eigensolve (Golub & Van Loan 2013) |
| **Verified by** | `tests/oracle/cms-cantilever-beam`; `crates/solver/tests/cms.rs` (exact cantilever condensation, Rayleigh–Ritz convergence, two-substructure assembly, free–free 3D solid with coupled reference-point interface, 2 µm vs 20 m scale invariance, thread determinism, hostile inputs); `crates/engine/src/cmd/cms.rs` unit tests |

## Synopsis

```json
[
  {"command": "solve.cms", "params": {
    "boundary": [{"set": "tip"}],
    "modes": 4,
    "boundary_conditions": ["clamp", "xy_bending"],
    "loads": ["tip_shear"],
    "mass": "consistent",
    "check_modes": 4,
    "include_matrices": true,
    "export": "beam.cms.json"
  }}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `boundary` | list of `{"set": ...}` or `{"reference_point": ...}` (max 256) | **required** | named sets and/or coupled reference points defining the retained interface DOFs `b` |
| `boundary_dofs` | list of `1..=6` | all active DOFs | optional filter retaining only the listed structural DOFs (1–3 translations, 4–6 rotations) on every boundary target |
| `modes` | integer `0..=10000` | `10` | number of lowest fixed-interface normal modes `n_m` to retain (`0` = Guyan reduction) |
| `max_hz` | positive frequency | none | optional upper frequency cutoff for fixed-interface normal modes (display units or explicit unit string) |
| `step` | step name | none | optional linear structural step supplying active zero-held BCs (and static loads if static); mutually exclusive with `boundary_conditions`/`loads` |
| `boundary_conditions` | list of BC names | none | explicit zero-held internal boundary conditions when `step` is omitted |
| `loads` | list of load names | none | explicit mechanical loads when `step` is omitted (computes `f_r` and full-space static recovery) |
| `mass` | `consistent`, `lumped` | `consistent` | mass matrix formulation |
| `check_modes` | integer `0..=2048` | `0` | number of lowest eigenmodes to compute from `(K_r, M_r)` as a verification check (`0` skips) |
| `include_matrices` | boolean | `false` | embed `k_reduced` and `m_reduced` directly in the reply (capped at `128` reduced DOFs; use `export` for larger systems) |
| `include_recovery` | boolean | `false` | include `interior_dof_info`, `phi_c` (`n_i × n_b`) and `phi_n` (`n_i × n_m`) in the exported JSON file (requires `export`) |
| `export` | file path | none | write the complete `fieldcraft.cms/1` JSON superelement atomically (respects session write roots and protected `.fc` overwrite checks) |
| `max_dofs`, `max_factor_entries`, `max_iterations`, `max_result_values`, `threads` | solver caps | defaults | same resource caps and deterministic thread count as `solve.frequency` / `solve.harmonic` |

## Theory

After exact elimination of zero-held internal boundary conditions and linear constraints
(couplings, ties, supports, symmetries and connectors) via `Reduction`, the free structural
equations are partitioned into retained boundary (interface) unknowns `u_b` (`n_b`) and condensed
interior unknowns `u_i` (`n_i`):

```text
[ K_bb  K_bi ] [ u_b ]     [ M_bb  M_bi ] [ ü_b ]   [ f_b ]
[ K_ib  K_ii ] [ u_i ]  +  [ M_ib  M_ii ] [ ü_i ] = [ f_i ]
```

The Craig–Bampton coordinate transformation approximates `u_i` as the superposition of static
constraint modes `Φ_c` and `n_m` mass-orthonormal fixed-interface normal modes `Φ_n`
(Craig & Bampton 1968; Craig & Kurdila 2006):

```text
[ u_b ]   [ I     0   ] [ u_b ]
[ u_i ] = [ Φ_c  Φ_n  ] [ q_m ] = Ψ q_r,   n_r = n_b + n_m
```

- **Static constraint modes** (`n_i × n_b`): `K_ii Φ_c = −K_ib`, giving the static interior
  deformation for a unit displacement of each interface DOF with all other interface DOFs fixed.
- **Fixed-interface normal modes** (`n_i × n_m`): `(K_ii − ω_k² M_ii) φ_k = 0` with
  `φ_jᵀ M_ii φ_k = δ_jk`, computed with all interface DOFs held at zero (`u_b = 0`).

Projecting `K` and `M` onto `Ψ` yields the reduced symmetric `n_r × n_r` superelement matrices:

```text
K_r = Ψᵀ K Ψ = [ K_bb^s    0       ],   K_bb^s = K_bb + K_ibᵀ Φ_c
               [ 0         diag(ω²) ]

M_r = Ψᵀ M Ψ = [ M_bb^s    M_bm ],      M_bb^s = M_bb + M_ibᵀ Φ_c + Φ_cᵀ M_ib + Φ_cᵀ M_ii Φ_c
               [ M_bmᵀ     I    ]       M_bm   = (M_ib + M_ii Φ_c)ᵀ Φ_n
```

Because `K_bm = (K_ib + K_ii Φ_c)ᵀ Φ_n = 0` identically, the reduced stiffness matrix is
block-diagonal: the interface block is the exact Guyan statically condensed stiffness `K_bb^s`,
and the modal block is diagonal `diag(ω_k²)`. By the Rayleigh–Ritz property, reduced
eigenfrequencies converge monotonically from above to the full finite-element frequencies as
`n_m` increases, reaching exact agreement when `n_m = n_i`.

When mechanical loads `f` are active, projecting `f_r = Ψᵀ f` decouples static equilibrium
`K_r q_r = f_r` into `K_bb^s u_b = f_b + Φ_cᵀ f_i` and `q_{m,k} = (φ_kᵀ f_i) / ω_k²`. For loads
acting exclusively on the interface (`f_i = 0`), static condensation is exact even at `n_m = 0`.

## Algorithm

1. **Validate and resolve.** Check `boundary`, `boundary_dofs`, `max_hz`, `step` vs explicit
   `boundary_conditions`/`loads`, refuse contact and cyclic symmetry, and enforce zero prescribed
   internal motion.
2. **Eliminate constraints and partition.** Build `Reduction`, collect free interface equations `b`
   in deterministic canonical order (mesh nodes by ascending label then axis `ux..rz`, followed by
   coupled reference points by ascending name then axis), skip already-held BCs with a warning, and
   refuse dependent (slave) constraint DOFs by name. Interior equations `i` preserve the
   fill-reducing nested-dissection order of `Reduction`.
3. **Budget check.** Reject dense storage exceeding `max_result_values` and dense eigensolves or
   dense `K_bb^s` solves exceeding `MAX_DENSE_EIGEN_DOFS` (`2048`) before allocation.
4. **Assemble and extract blocks.** Assemble `(K, M)` on the node graph, reduce via `Reduction`,
   and extract sparse `K_ii`, `M_ii` (CSR), column-sparse `K_ib`, `M_ib`, and dense `K_bb`, `M_bb`.
5. **Single Cholesky factor of `K_ii`.** Factor `K_ii` once with supernodal sparse Cholesky. If
   `K_ii` is not positive definite, report the exact interior node and axis that remains
   unrestrained when `u_b = 0`.
6. **Constraint and normal modes.** Solve `K_ii Φ_c = −K_ib` in fixed batches (`16`) with
   `Factor::solve_many`, then reuse the same factor at shift `σ = 0` in shift-invert block Lanczos
   to extract up to `modes` fixed-interface normal modes below `max_hz`.
7. **Reduced matrices and dimensionless diagnostics.** Form `K_bb^s`, `M_bb^s` and `M_bm` in fixed
   column blocks (streaming `W_c = M_ii Φ_c` per column), measure `stiffness_coupling_error`,
   `mass_orthogonality_error` and `symmetry_error`, and enforce exact symmetry.
8. **Optional checks and export.** If `check_modes > 0`, solve `K_r z = ω² M_r z` via diagonally
   pre-scaled dense Cholesky of `M_r` (`PIVOT_TOLERANCE`) and Householder/QR diagonalization of
   `C = L⁻¹ D K_r D L⁻ᵀ` (handling free–free rigid-body modes cleanly). If mechanical loads are
   active, solve `K_bb^s u_b = f_r[0..n_b]` and `q_{m,k} = f_r[n_b + k] / ω_k²`, expand to full
   mesh displacements, and report `‖K_ff u_f − f_f‖₂ / ‖f_f‖₂`. Scale exported/embedded matrices in
   the session's consistent unit preset via `DisplaySystem::express`.

## Output

| Key | Meaning |
|---|---|
| `boundary_dofs`, `boundary_dof_count` | canonical list and count `n_b` of retained interface DOFs (`kind`, `label`, optional `name`, `axis`, `number`) |
| `interior_dofs`, `fixed_interface_mode_count`, `reduced_dofs` | condensed interior DOFs `n_i`, retained fixed-interface modes `n_m`, and total reduced DOFs `n_r = n_b + n_m` |
| `fixed_interface_modes` | `[{"mode", "eigenvalue", "frequency"}, ...]` (converted to display units in the reply, or consistent preset in `export`) |
| `reduced_modes` | lowest `check_modes` eigenmodes of `(K_r, M_r)` (empty when `check_modes: 0`) |
| `diagnostics` | dimensionless `stiffness_coupling_error`, `mass_orthogonality_error`, `symmetry_error` |
| `static_recovery` | when mechanical loads are active: `max_displacement` (`node`, `value`), `boundary_displacements`, `relative_residual`, `matrix_unit_system` |
| `matrix_unit_system` (`unit_system` in `export`), `k_reduced`, `m_reduced`, `reduced_load` | present in reply when `include_matrices: true` (`n_r ≤ 128`) and written to `export`; `reduced_load` is omitted when no loads are active |
| `export` | resolved path of the written `fieldcraft.cms/1` JSON file (with `interior_dof_info`, `phi_c`, `phi_n` when `include_recovery: true`) |
| `stats`, `warnings` | `dofs`, `equations`, `factor_entries`, `lanczos_vectors` and solver warnings |

## Verification

- **Oracle (`tests/oracle/cms-cantilever-beam`)**: 16-element Euler–Bernoulli cantilever beam with
  tip interface (`n_b = 2`, `n_m = 4`, `n_r = 6`) verified against closed-form `K_bb^s`, Guyan
  consistent mass `M_bb^s[0,0]`, clamped–clamped fixed-interface frequencies, clamped–free reduced
  frequencies, and exact tip static deflection under 1000 N shear.
- **Solver integration suite (`crates/solver/tests/cms.rs`)**: monotonic Rayleigh–Ritz convergence
  (`n_m = 0, 1, 2, 4, 8, 30`), true two-substructure Craig–Bampton assembly matching the monolithic
  cantilever, free–free 3D solid with coupled reference-point interface (6 rigid-body modes +
  elastic modes), 2 µm vs 20 m scale invariance, 1/2/4-thread bit-for-bit determinism, and full
  refusal coverage.
- **Engine tests (`crates/engine/src/cmd/cms.rs`)**: unit preset scaling across `m-kg-s-N-Pa`,
  `mm-t-s-N-MPa` and `mm-kg-ms-kN-GPa`, `fieldcraft.cms/1` JSON export with recovery matrices,
  file-root confinement, and hostile parameters.

## Limitations

- Linear elastic, undamped substructures only: contact, cyclic symmetry, nonzero prescribed
  internal motion, non-structural boundary conditions and non-mechanical (thermal/heat/EM) loads
  are refused by name. Dashpots and inelastic material laws are ignored with warnings.
- Slave (dependent) degrees of freedom of couplings, ties, skew supports or connectors cannot be
  selected directly as interface DOFs; select the independent reference point or uncoupled nodes.
- `K_ii` must be strictly positive definite when `u_b = 0`: free–free substructures are supported
  whenever clamping the interface `b` restrains all interior rigid-body motions.
- Free-interface (MacNeal/Rubin) CMS, damped/gyroscopic reduction, binary `.op4`/`.mtx` matrix
  formats, and multi-substructure assembly orchestration are deferred to follow-up work.
- Recovered displacements from static recovery are returned in the command reply only, not in the
  results panel.

## Implementation

- Core solver: `crates/solver/src/cms.rs` (`solve_cms`, `CmsInput`, `CmsResult`)
- Constraint role helpers: `crates/solver/src/constraints.rs` (`Reduction::equation_of`, `Reduction::is_dependent`)
- Engine command, preset scaling and JSON export: `crates/engine/src/cmd/cms.rs`, `crates/engine/src/cmd/forms.rs` (`SOLVE_CMS`), `crates/engine/src/units.rs`

## References

- R. R. Craig & M. C. C. Bampton, *Coupling of Substructures for Dynamic Analyses*, 1968.
- R. J. Guyan, *Reduction of stiffness and mass matrices*, AIAA J. 3(2):380, 1965, DOI
  [10.2514/3.2874](https://doi.org/10.2514/3.2874).
- R. R. Craig & A. J. Kurdila, *Fundamentals of Structural Dynamics*, 2006.
- G. H. Golub & C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press,
  2013.
- S. Timoshenko, D. H. Young & W. Weaver, *Vibration Problems in Engineering*, 1974.
- R. D. Blevins, *Formulas for Natural Frequency and Mode Shape*, 1979.
