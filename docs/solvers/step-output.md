# Step output and result availability

A procedure declares the physical quantities it can deliver. A step records the user's selection. A solved result answers what a reader can access at a particular state and location. The UI and commands share these boundaries with the solver.

This reference covers the working magnetostatic and heat transfer implementations. The [changeover checklist](step-output-migration.md) tracks the remaining procedures and extensions to the protocol.

## Ownership

| Question | Authority | Consumers |
| --- | --- | --- |
| What can I request? | The procedure's [`OutputSpec`](../../crates/model/src/output.rs) | Step forms, command schemas, model checks and deck writers |
| What should this solve publish? | The resolved [`Step.output`](../../crates/model/src/steps.rs) | Solver, field recovery and history collection |
| What can I read here? | The typed result's [`PublishedResult`](../../crates/solver/src/output.rs) | Probes, contours, plots, exports and downstream analyses |

The analysis owns its declaration in the model crate. This lets the form describe a step before its parameters are complete and lets deck writers resolve requests without a solver dependency. The solver owns the calculation, retention and access rules. The engine connects these types to commands, and the UI uses the same commands as scripts and the CLI. See [crate layering](../architecture.md).

## Declaring a procedure

Define one `OutputOption` per selectable quantity. Give it a stable wire ID, a label and a default flag. Reuse the option in the solver and field descriptors. Describe always-retained outputs in `OutputSpec.fixed`. A procedure with only fixed outputs can declare an empty option list.

The heat declaration in [`model::output`](../../crates/model/src/output.rs) illustrates the pattern.

```rust
pub const TEMPERATURE: OutputOption = OutputOption::new("temperature", "Temperature", true);
pub const FLUX: OutputOption = OutputOption::new("heat_flux", "Heat flux", true);
pub const OUTPUT: OutputSpec = OutputSpec::new(&[TEMPERATURE, FLUX], Some("Final heat reactions and load flows are always kept."));
```

Register a new built-in procedure by tag in `OutputSpec::for_tag`. Adding a quantity to an existing procedure takes a local declaration. `OutputVariable` serializes as a string and the procedure validates membership. Keep existing IDs and their serialized order stable because the step inputs enter the [result definition hash](../../crates/io/src/results.rs). New IDs sort lexically after the historical group.

The [step form](../../crates/ui-egui/src/form.rs) reads the declaration by tag. The [command schema](../../crates/engine/src/schema.rs) exposes the same options, defaults and fixed text under `properties.output["x-procedure-outputs"]`. Each deck writer maps the request to the capabilities of its format.

## Resolving the request

The [step commands](../../crates/engine/src/cmd/define.rs) resolve the request to a set of IDs. After resolution, a default selection and an identical explicit list have the same meaning.

| Action | Resolved `Step.output` |
| --- | --- |
| Create with `output` omitted | Procedure defaults |
| Edit the same procedure with `output` omitted | Existing selection, including an empty set |
| Change procedure kind with `output` omitted | New procedure's defaults |
| Supply a list on create or edit | Exactly the supported IDs supplied |
| Supply `[]` | No selectable quantities |
| Reset to defaults in the form | Explicit list of the current defaults |

Reject unsupported IDs in new requests with the procedure and valid choices. Preserve old model selections on load and report incompatibilities through [model check](../../crates/model/src/check.rs). Direct callers constructing a step can use `Step::validate_output()` before solving.

Use `Step::requests(option)` where the solver allocates history, recovers a field or constructs the result. Keep working variables needed for the equations, convergence, diagnostics and fixed outputs. Gate field-specific summaries with the field. For continuation or coupled physics, identify the internal state that the next solve needs. A user explicitly importing a previous field needs a published value at the requested state.

## Publishing a typed result

Implement `PublishedResult` on the result type. The current interface handles nodal scalars and three-component vectors in SI, ordered by the result's node labels. Keep the domain even when the selection is empty.

- `fields()` returns the static descriptors. Each `NodalField` has a physical ID, a probe key, a `Quantity` and an ordered list of scalar views. A probe can read a field with no contour views.
- `View` names a representation of a source field. `Values::project` implements scalar, magnitude and component projections. A vector probe reads the physical vector once. One selection controls all its representations.
- `access(id, frame)` decides availability from the result. `None` selects the latest state. Heat accepts saved frame indices. Magnetostatics has a single unindexed state.
- `availability` and `read` use the same access decision. `available_views` lists choices without computing values. `read` invokes deferred recovery only when the caller supplies the original model.

| Access | Meaning |
| --- | --- |
| `Stored` | The payload contains the values at this state. A physically zero field is present. |
| `Recoverable` | The result permits recovery and holds the prerequisites. The reader needs a matching model. |
| `Unavailable` | The field or state is absent. An explicit read returns an error. |

Derive availability from the saved payload and recovery policy. Editing the step can make an old result stale. Its stored fields remain readable in the viewer. The [session reader](../../crates/engine/src/fatigue.rs) requires a current result for model-dependent recovery. Never substitute a different state for the one requested.

### Example of a new scalar

The [energy test](../../crates/solver/src/output.rs) demonstrates an ID unknown to the shared code. For a single-state solver, the result can use an optional array to distinguish omission from a field of zeros. Here is the test pattern with a variable-length nodal array.

```rust
// Model declaration
const ENERGY: OutputOption = OutputOption::new("test.energy", "Energy", true);

// Solver descriptor and result
const VIEW: View = View::new(ENERGY, Quantity::Energy, ENERGY.id, ENERGY.label, Projection::Scalar);
const FIELDS: &[NodalField] = &[NodalField {
    id: ENERGY.id, probe_key: ENERGY.id, unit: VIEW.unit, views: &[VIEW],
}];

struct Example(Option<Vec<f64>>);

impl PublishedResult for Example {
    fn fields(&self) -> &'static [NodalField] {
        FIELDS
    }

    fn access(&self, id: &str, frame: Option<usize>) -> Access<'_> {
        match &self.0 {
            Some(values) if id == ENERGY.id && frame.is_none() => Access::Stored(Values::Scalar(values)),
            _ => Access::Unavailable,
        }
    }
}
```

Declare `ENERGY` in the procedure's model module and include it in its `OutputSpec`. In the solver, use `step.requests(ENERGY)` to decide whether to retain the array. The reader checks the retained values. The descriptor supplies both the probe key and the scalar view.

### Registration and consumers

Register the provider's descriptor slice once in [`output::views()`](../../crates/solver/src/output.rs) for pre-solve schemas and saved view IDs. The [engine field registry](../../crates/engine/src/results.rs) uses the result's available views for live choices. The first available view sets the initial contour. The [node probe](../../crates/engine/src/cmd/solve.rs) uses the physical fields and omits unavailable keys. Convert SI values at the display or command boundary using [units](../units.md).

For a new solver, register its result at the appropriate dispatch boundary and connect its [solve command](../../crates/engine/src/cmd/solve.rs) and typed storage. For a new quantity on a registered provider, extend its existing descriptor slice and reader. The form, command schema, contour and node probe derive their choices from the declarations.

The [solver](../../crates/solver/src/analysis.rs) and [engine](../../crates/engine/src/lib.rs) each dispatch `StepResult::published()` to the typed implementation. **The optional return is temporary.** Both pilots return `Some` even for an empty selection and for older files. `None` selects the existing reader for an unmigrated result type. The target is exhaustive dispatch returning a required interface. A result with no nodal data can return an empty field list.

The current trait covers the nodal portion. Element points, body integrals, histories, cells, modes, frequencies and ports still have dedicated paths. Extend the common contract for their actual domains and states before migrating those paths.

## Storage and reopening

Use the [typed result readers and writers](../../crates/io/src/rstore/kinds.rs). Persist the domain, state coordinates, fixed data and the actual field payloads. Record presence explicitly when omission could look like corruption. Validate shapes and linked arrays on read. Reopening must reproduce the original access decisions without consulting the current selection.

The [result format](../formats/results.md) documents both pilots. Schema 1 contains full fields. Schema 2 declares which families are present and, for heat, the end time. Read a legacy full result with both fields even if the saved step requested only one.

## Magnetostatics

[Solver](../../crates/solver/src/magnetostatic.rs) · [Storage](../../crates/io/src/rstore/kinds/magnetostatic.rs)

The solver computes $A_z$ and uses the working solution for body forces and torques. Selecting `magnetic_field` publishes $\mathbf B=(\partial_y A_z,-\partial_x A_z,0)$ at nodes and integration points together. It also enables the maximum field in the solve summary.

| Selection | Node probe keys | Initial contour |
| --- | --- | --- |
| Default or both | `potential`, `magnetic_field` | $\lvert\mathbf B\rvert$ |
| `magnetic_potential` | `potential` | $A_z$ |
| `magnetic_field` | `magnetic_field` | $\lvert\mathbf B\rvert$ |
| `[]` | None | Off |

For example, `model.step.edit` with `{"name":"Motor","output":["magnetic_potential"]}` leaves only the potential contour after solving. The stored potential alone gives no permission to recover $\mathbf B$. Body forces, torques and solver statistics remain available in all four cases.

## Heat transfer

[Solver and recovery](../../crates/solver/src/heat.rs) · [Storage](../../crates/io/src/rstore/kinds/heat.rs) · [Initial field import](../../crates/engine/src/cmd/initial.rs)

The solver needs temperature for thermal balance, material checks and transient integration. Final nodal reactions and load flows are fixed outputs. Temperature extrema in the summary require temperature output.

| Selection | Saved selectable fields | Initial contour |
| --- | --- | --- |
| Default or both | Temperature at saved times, nodal and integration-point flux at the end | Temperature |
| `temperature` | Temperature at saved times | Temperature |
| `heat_flux` | Nodal and integration-point flux at the end | Flux magnitude |
| `[]` | None | Off |

A steady solve has only the end state. For transient heat with both fields selected, earlier nodal flux is recoverable from the selected temperature frame and matching model using $\mathbf q=-k(T)\nabla T$. The retained final flux establishes that flux was published. In a temperature-only run the same temperature data confer no flux access.

For a transient Warm step, `{"name":"Warm","output":["heat_flux"]}` publishes frame 0 at the actual end time. There is no temperature history to import. With both fields selected, frame 0 instead selects the first saved temperature and its recovered flux. An empty selection retains the end time in metadata and publishes no field frames.

The [VTU series](../../crates/engine/src/cmd/results.rs) writes stored heat fields with views, so flux appears only at the end. Interactive probes and contours can also use deferred recovery. The fixed reaction has a probe key and no contour view.
