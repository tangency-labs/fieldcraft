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

Define one `OutputOption` per selectable quantity. Give it a stable wire ID, a label and a default flag. Reuse the option in the solver and field descriptors. List fixed outputs by ID and label in `OutputSpec.fixed`. A procedure with only fixed outputs can declare an empty option list. A fixed output can depend on the model or solver settings.

The [heat declaration](../../crates/model/src/output.rs) groups the nodal and integration-point flux under one choice. The temperature option lists the summary keys that require temperature output.

```rust
pub const FLUX: OutputOption =
    OutputOption::new("heat_flux", "Heat flux", true).with_members(&["element_heat_flux"]);
pub const REACTION: FixedOutput = FixedOutput::new("reaction", "Final heat reactions");
```

`OutputSpec::option(id)` finds the controlling option for a quantity or a bundle member. Only the option ID is a valid request. A restriction describes when the solver can supply the quantity. The result reports actual availability for this model and state.

Register a new built-in procedure by tag in `OutputSpec::for_tag`. Adding a quantity to an existing procedure takes a local declaration. `OutputVariable` serializes as a string and the procedure validates membership. Keep existing IDs and their serialized order stable because the step inputs enter the [result definition hash](../../crates/io/src/results.rs). New IDs sort lexically after the historical group.

The [step form](../../crates/ui-egui/src/form.rs) reads the declaration by tag. The [command schema](../../crates/engine/src/schema.rs) exposes the same options, defaults, restrictions, bundles, summary keys and fixed outputs under `properties.output["x-procedure-outputs"]`. Each deck writer maps the request to the capabilities of its format.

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

Reject unsupported IDs in new requests with the procedure and valid choices. Preserve old model selections on load and report incompatibilities through [model check](../../crates/model/src/check.rs). `Model::select_step` checks `Step::validate_output()` for direct and individual solves. `solve.run` checks all requests before replacing any results. A pre-format-3 journal that omitted coupled output replays its historical default, including heat flux. Edit the request to remove unsupported IDs before solving.

Use `Step::requests(option)` where the solver allocates history, recovers a field or constructs the result. Keep working variables needed for the equations, convergence, diagnostics and fixed outputs. Gate field-specific summaries with the field. For continuation or coupled physics, identify the internal state that the next solve needs. A user explicitly importing a previous field needs a published value at the requested state.

## Publishing a typed result

Implement `PublishedResult` on the typed result. Return its `Provider` with the procedure spec and ordered field descriptors. Each `Field` names a physical quantity, its probe key, SI quantity and ordered scalar views. Set `nodal` for fields that belong in node probes. A probe can read a field with no contour views.

### State and sample order

The [engine](../../crates/engine/src/results.rs) maps `Pick` through `Kind::state`. Use `Kind::coordinate` to obtain a physical coordinate from the result. Indexing and physical coordinates are independent. In particular, load factors can repeat.

| State | Interpretation |
| --- | --- |
| `Final` | Single solution or the default end state |
| `Frame(k)` | Saved time frame from zero |
| `Increment(k)` | Saved nonlinear frame from zero, with its load factor |
| `Mode(m)` | One-based mode, with its frequency or buckling load factor |
| `Frequency(k)` | Zero-based sweep sample, with its frequency in Hz |
| `History(k)` | Independent history sample from zero, with its own time |

`Samples` pairs ordered values with their domain. `Domain::Nodes` borrows sorted node labels. `Domain::Indexed` keys samples by reference point, element, integration point, section, cell, surface, body, load or port. Integration points use zero-based indices in each element’s quadrature order. Use `Domain::Global` for a whole-result integral and `Domain::History` for a series on its own time axis. Keep the domain when the selection is empty.

`Samples::index` checks the location and any validity mask. Missing samples preserve their positions as NaN in a scalar projection. A physical zero is valid. `Values` supports scalars, vectors, symmetric tensors and complex pairs. `Projection` defines views such as magnitude, component, von Mises stress and phase. A probe reads the physical quantity once.

### Access and recovery

Implement `access(id, state)` once. `availability_at` and `read_at` use that decision. The frame-based `availability` and `read` remain available to existing nodal readers. Listing views never executes recovery.

| Access | Meaning |
| --- | --- |
| `Stored` | The result contains the samples at this state. |
| `Recoverable` | The result permits deferred computation from saved prerequisites and the original model. |
| `Unavailable(reason)` | A field, state or prerequisite is absent. An explicit read reports the reason. |

Derive availability from the result and its recovery policy. Editing a step can make an old result stale. Its stored fields remain readable in the viewer. The [session reader](../../crates/engine/src/fatigue.rs) checks result identity before model-dependent recovery. Live transient heat solves also check the [step inputs](../../crates/model/src/steps.rs) before recovery, including changes to conductivity on an identical mesh. Reopened results use the file definition hash checked by the session.

### Example of a new scalar

The [energy test](../../crates/solver/src/output.rs) demonstrates an ID unknown to the shared code. For a single-state solver, the result can use an optional array to distinguish omission from a field of zeros. Here is the test pattern with a variable-length nodal array.

```rust
// Model declaration
const ENERGY: OutputOption = OutputOption::new("test.energy", "Energy", true);
const OUTPUT: OutputSpec = OutputSpec::new(&[ENERGY], &[]);

// Solver descriptor and result
const VIEW: View = View::new(ENERGY, Quantity::Energy, ENERGY.id, ENERGY.label, Projection::Scalar);
const FIELDS: &[Field] = &[Field {
    id: ENERGY.id, label: ENERGY.label, probe_key: ENERGY.id, nodal: true, unit: VIEW.unit, views: &[VIEW],
}];

struct Example {
    nodes: Vec<u32>,
    energy: Option<Vec<f64>>,
}

impl PublishedResult for Example {
    fn provider(&self) -> Provider {
        Provider { spec: OUTPUT, fields: FIELDS }
    }

    fn access(&self, id: &str, state: State) -> Access<'_> {
        match &self.energy {
            Some(values) if id == ENERGY.id && state == State::Final => {
                Access::Stored(Samples::new(Domain::Nodes(&self.nodes), Values::Scalar(values.as_slice().into())))
            }
            _ => Access::Unavailable("no energy at this state"),
        }
    }
}
```

Declare `ENERGY` in the procedure's model module and include it in its `OutputSpec`. In the solver, use `step.requests(ENERGY)` to decide whether to retain the array. The reader checks the retained values. The descriptor supplies both the probe key and the scalar view.

### Registration and consumers

Register the provider once in [`output::PROVIDERS`](../../crates/solver/src/output.rs) for pre-solve schemas and saved view IDs. The [engine field registry](../../crates/engine/src/results.rs) uses the result's available views for live choices. The first available view sets the initial contour. The [node probe](../../crates/engine/src/cmd/solve.rs) uses the physical fields and omits unavailable keys. Convert SI values at the display or command boundary using [units](../units.md).

For a new solver, register its result at the appropriate dispatch boundary and connect its [solve command](../../crates/engine/src/cmd/solve.rs) and typed storage. For a new quantity on a registered provider, extend its existing descriptor slice and reader. The form, command schema, contour and node probe derive their choices from the declarations.

The [solver](../../crates/solver/src/analysis.rs) and [engine](../../crates/engine/src/lib.rs) each dispatch `StepResult::published()` to the typed implementation. **The optional return is temporary.** Both pilots return `Some` even for an empty selection and for older files. `None` selects the existing reader for an unmigrated result type. The target is exhaustive dispatch returning a required interface. A result with no nodal data can return an empty field list.

Both pilots publish nodal, integration-point and fixed quantities. The harmonic viewer already uses the common complex projections.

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

At `State::Final`, `element_magnetic_field` supplies the vectors for an element probe’s `b` array. `body_force` and `body_torque` use `Location::Body` with the set name. Force is $[F_x,F_y,0]$ in N/m and torque is the signed moment about the origin in N, both per unit depth. A missing body has no sample.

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

At `State::Final` or the last published frame, `element_heat_flux` supplies the vectors for an element probe’s `flux` array. The fixed `reaction` is nodal, `heat_flows` uses `Location::Load` with the load name, and `heat_supplied` and `heat_removed` are signed global powers. The reaction total follows the same sign convention as the nodal reactions. These fixed quantities remain readable at `State::Final` with zero published frames.

The [VTU series](../../crates/engine/src/cmd/results.rs) writes stored heat fields with views, so flux appears only at the end. Interactive probes and contours can also use deferred recovery. The fixed reaction has a probe key and no contour view.
