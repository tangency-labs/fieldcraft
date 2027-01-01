# Step output changeover

Use the [step output architecture](step-output.md) for the contract and the [two pilots](step-output.md#magnetostatics) for examples. Check off a procedure when its solver, result readers and storage pass the acceptance checks below. The [solve dispatcher](../../crates/engine/src/cmd/solve.rs) covers 14 procedure tags. Include the separate grid solve and both [engine](../../crates/engine/src/lib.rs) and [solver](../../crates/solver/src/analysis.rs) result enums.

**Done when** every solved step exposes the common interface, every advertised selection has a defined effect, and consumers can discover and read the actual outputs without a fallback for individual solvers.

## Working baseline

- [x] Define open IDs, per-procedure options, defaults and fixed-output text in [model output](../../crates/model/src/output.rs).
- [x] Share the declaration between the [form](../../crates/ui-egui/src/form.rs), [command schema](../../crates/engine/src/schema.rs) and [step commands](../../crates/engine/src/cmd/define.rs). Cover omitted, explicit, empty, reset and procedure-change requests.
- [x] Implement [nodal access](../../crates/solver/src/output.rs) with stored, recoverable and unavailable states, vector projections and a test for a new quantity.
- [x] Apply selection to [magnetostatics](../../crates/solver/src/magnetostatic.rs) and [heat transfer](../../crates/solver/src/heat.rs). Use their descriptors for nodal probes, contour choices and stored heat fields in VTU.
- [x] Exercise all four selections for Motor, steady Heat and transient Warm before and after reopening in `pilot_outputs_survive_reopening`. Check frame-specific flux in `transient_heat_probe_flux_follows_the_requested_frame`. [Engine tests](../../crates/engine/src/cmd/solve.rs)
- [x] Version the partial heat and magnetic payloads and check their declarations against the arrays. [Format](../formats/results.md) · [Storage tests](../../crates/io/tests/rstore_harmonic_heat.rs)

The baseline covers the pilot nodal fields. Their fixed outputs and integration points still need common access.

## Shared protocol

Start with the data needed by the next procedure. Keep the existing nodal reader usable while extending the contract.

- [ ] Audit each [procedure declaration](../../crates/model/src/output.rs) against the solver, command reply and saved payload. Record the selectable families, fixed outputs, internal prerequisites, defaults and restrictions. Resolve every advertised quantity that the solver cannot supply.
- [ ] Make validation consistent for direct solves, individual commands and `solve.run`. Define how a supported quantity restricted by element family, material or settings reports its absence.
- [ ] Describe fixed outputs and bundles in a form consumers can query. Keep labels, units, probe keys, view IDs and preference order with the provider. Define which summaries depend on each field.
- [ ] Extend state selection beyond `Option<usize>`. Map [`Pick`](../../crates/engine/src/results.rs) and command arguments to single solutions, saved times, increments, modes and frequencies. Preserve physical coordinates, indexing conventions and independent history sampling.
- [ ] Describe domains and ordering for nodes, reference points, elements, integration points, sections, cells, surfaces, bodies and ports. Include missing samples and per-location restrictions.
- [ ] Support the value shapes the readers need, including tensors, complex pairs, histories and integrals. Keep physical quantities distinct from derived views such as von Mises stress and phase.
- [ ] Make availability and reading use the same state, domain and recovery rules. Carry a reason for a failed explicit read. Check model compatibility before recovery and keep listing free of field computation.
- [ ] Register each provider's descriptors for pre-solve discovery and saved views. Check ID collisions and preserve existing command keys. Keep dependencies within the [crate layers](../architecture.md).

## Procedure migrations

Finish the pilot readers first, then migrate the shared structural results, modes and flow domains. Each item includes the [acceptance checks](#acceptance-checks-for-each-procedure).

### Finish the pilots

- [ ] **Magnetostatics** (`magnetostatic`). Expose integration-point $\mathbf B$ and fixed body force and torque through the common interface. Check the field-only case and potential-only case against the same working solution.
- [ ] **Heat transfer** (`heat_transfer`). Expose final integration-point flux, reaction, load flows and balance. Check frame-specific access, empty selection, temperature import and the stored-only VTU policy. Keep the end time independent of the number of published frames.

### Structural results

- [ ] **Linear static** (`static`). In [`StaticResult`](../../crates/solver/src/analysis.rs), map motion and rotation, reactions and moments, stress, strain, derived measures, reference points, shells and beams. Verify independent stress and strain requests. Preserve the working solution used by prestress and buckling.
- [ ] **Coupled temperature–displacement** (`coupled_temperature_displacement`). Reuse the static contract. Audit temperature and heat flux against the actual coupled calculation. Keep the temperature driving thermal strain available internally with either thermal output omitted.
- [ ] **Nonlinear static** (`nonlinear_static`). In [nonlinear analysis](../../crates/solver/src/nonlinear.rs), align final and increment fields, plastic strain and contact results. Distinguish omitted data from frames skipped under the storage budget. Test continuation with minimal public output.
- [ ] **Explicit dynamics** (`explicit_dynamic`). In [integration](../../crates/explicit/src/integrate.rs), specify the motion bundle, stress, strain, plasticity, damage, section results and reactions. Resolve the current stress-or-plastic retention rule. Verify separate field and history intervals, energy accounting and output limits.
- [ ] **Implicit dynamics** (`implicit_dynamic`). Cover [dynamic results](../../crates/solver/src/implicit_dynamic.rs) and the [conversion to explicit results](../../crates/engine/src/cmd/implicit_dynamic.rs). Check motion, reactions and stress or strain restrictions by element type. Preserve the original procedure's availability through conversion and reopening.
- [ ] **Grid static** (`solve.static.grid`). Adapt [surface samples](../../crates/engine/src/cmd/static_grid.rs) and face reactions to the static declaration. Verify missing samples, design freshness and mesh-only command errors. Exercise this in-session result separately from file-backed static results.

### Modes and frequency response

- [ ] **Frequency** (`frequency`). Separate eigenvalues, participation and effective mass from the normalized shapes in [modal analysis](../../crates/solver/src/analysis.rs). Audit the optional reaction, stress and strain choices against the available modal quantities. Check mode selection and normalization.
- [ ] **Buckling** (`buckle`). Publish load factors and shapes from [buckling](../../crates/solver/src/buckle.rs). Verify the shared modal declaration for this procedure. Identify the shape required for an imperfection and report its absence explicitly.
- [ ] **Harmonic** (`harmonic`). In [harmonic response](../../crates/solver/src/harmonic.rs), bind real and imaginary motion, rotations and reference points to the same frequency. Derive amplitude and phase from the complex pair. Verify each representation against a known response.
- [ ] **Cavity** (`cavity`). In [cavity modes](../../crates/solver/src/cavity.rs), distinguish eigenfrequency and quality from the normalized electric field. Check mode-specific probes and contours with and without field output.
- [ ] **Driven electromagnetics** (`driven`). Split the shared electric declaration. [Driven results](../../crates/solver/src/driven.rs) have port matrices, port modes and optional far-field data by frequency. Define their selection and fixed data, expose an empty nodal list and verify the [port and far-field commands](../../crates/engine/src/cmd/em_results.rs).

### Flow

- [ ] **Lattice Boltzmann** (`fluid`). Describe the fixed [lattice fields](../../crates/engine/src/flow.rs), optional thermal and free-surface data, wall quantities, forces, monitors and histories. Check per-frame presence and solid masks on supported backends.
- [ ] **Finite volume** (`fluid_fv`). Describe [cell velocity, pressure and vorticity](../../crates/fv/src/result.rs), wall data, force groups and probe histories. Route [cell-to-node averaging](../../crates/engine/src/fv/fields.rs) through the matching-model rule. Check empty selectable lists for both flow procedures.

## Readers and storage

- [ ] Route [result choices and field values](../../crates/engine/src/results.rs) through the provider at the selected state. Preserve explicit contour off, choose the first available initial view and clear unavailable views on state changes.
- [ ] Align [solve summaries and probes](../../crates/engine/src/cmd/solve.rs), [result commands](../../crates/engine/src/cmd/results.rs) and [saved views](../../crates/engine/src/cmd/views.rs). Check omitted keys, explicit missing-field errors, domain errors and display units.
- [ ] Use the same access rules for [paths](../../crates/engine/src/cmd/path.rs), [XY plots](../../crates/engine/src/cmd/xy.rs), [differences](../../crates/engine/src/cmd/difference.rs), [fatigue](../../crates/engine/src/fatigue.rs) and [initial field mapping](../../crates/engine/src/cmd/initial.rs). Check all source states and prerequisites before calculation.
- [ ] Update the [UI](../../crates/ui-egui/src) field selectors, legends, deformation, plots, tables and rendering to consume the same choices and values as commands. Test changes of step, state, model and display units.
- [ ] Define the supported domain, representation and recovery policy for each export. Check CSV and VTK arrays, state coordinates and units. Map the resolved requests to each [deck format](../../crates/decks/src) and report unsupported requests.
- [ ] Update each affected [typed codec](../../crates/io/src/rstore/kinds) and the [format reference](../formats/results.md). Version changes where necessary. Validate field presence, bundle completeness, labels, dimensions and state counts before exposing a result.
- [ ] Keep [legacy readers](../../crates/io/src/results/legacy.rs) and [definition hashes](../../crates/io/src/results.rs) compatible. Test a full historical payload with a narrower saved request. Reopen partial payloads and compare availability with the original run.

## Acceptance checks for each procedure

Use the [pilot reopening test](../../crates/engine/src/cmd/solve.rs) as a template. For fixed-only procedures, exercise the available configurations and an explicit empty selection.

- [ ] Compare the form, command schema and step defaults. Round-trip explicit subsets and `[]` through create, edit and model reload. Test reset, procedure changes, invalid IDs and direct solver calls.
- [ ] Solve the same case with defaults, all fields, each supported family alone and none. Exercise dependencies and restricted configurations. Compare shared values, fixed outputs, balance and convergence across selections.
- [ ] Check actual allocation, history counts, payloads and summary keys. Test zero-valued fields, absent data, invalid locations and out-of-range states.
- [ ] Compare availability, reads, probes, initial contour, plots and supported exports at each relevant state. Verify that listing never runs recovery. Exercise stale results and missing prerequisites.
- [ ] Repeat access checks after save and reopen for each persistent kind. Reject malformed arrays and inconsistent presence flags. Verify the same selections through individual solves and `solve.run`.
- [ ] Run the affected crate tests and applicable heavy cases. Preserve [numerical verification](../verification.md) and refresh generated command or oracle documentation when affected.

## Remove the transition paths

- [ ] Check that every result variant implements the required interface, including results with no nodal data. Make both `StepResult::published()` dispatches exhaustive and nonoptional.
- [ ] Remove the migrated `Field::LEGACY` entries, optional dispatch fallbacks and duplicate per-solver choice, unit and availability tables. Keep typed storage and solver-specific numerical kernels.
- [ ] Verify that adding a quantity to an existing provider requires only its declaration, implementation, storage and tests. Verify that adding a new result variant without a provider fails to compile.
- [ ] Run the per-procedure checks across all entry points. Update the [architecture reference](step-output.md) to describe the completed interface and remove the transition notes.
