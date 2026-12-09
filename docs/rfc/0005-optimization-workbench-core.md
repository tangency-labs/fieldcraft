# RFC 0005: The optimization workbench core (design parameters, studies, responses)

- **Status:** proposed, open for comment
- **Discussion:** to be opened (an issue titled "RFC 0005: optimization workbench core")
- **Roadmap:** M28 "Parametric core", with the contracts M29–M35 build on
  ([ROADMAP.md](../../ROADMAP.md), "Optimization workbench")
- **Scope:** how a model is re-evaluated for a new set of design parameters; the **study document**
  and its place in the `.fieldcraft` file; the **response** interface; `opt.evaluate` and its
  cache; failure handling; the commands and their layering; verification
- **Out of scope here:** the optimisers themselves (M31–M33), sensitivities (M32), field transfer
  between scenarios (`fieldcraft-link`, M34), the Optimize workspace's screens (M30), and
  topology optimisation's density fields (M33). Each gets its own RFC; this one fixes only what
  they all depend on

The roadmap states the goal: an engineer defines variables, physics scenarios, goals and
constraints visually, and FieldCraft optimises the system. This RFC is the foundation under that:
the smallest set of types and commands such that one design can be evaluated, recorded and
reproduced. Everything else is a loop over `opt.evaluate`.

## 1. What exists today

Read from the repository (2026-12-09), not assumed:

| Piece | State |
|---|---|
| SolidCraft's parameters | **Available.** `solidcraft_doc::Document` has `param_rows()` (name, expression, unit, value in mm or degrees, source `user`, `sketch`, `driven` or `feature`, dependency lists), `change_param`, the atomic `change_params_atomic` (never creates a parameter, independent of order) and `set_parameters_within_limits`, which also applies a design's configuration rules and refuses a value outside a declared range or list, naming the rule. No change in SolidCraft is needed for M28. |
| `fieldcraft-geometry` | `open_design(bytes)` reads a design and `rebuild(&Document)` builds a `Design` (bodies, feature errors, instances, persistent face names). The `Document` is **dropped** after the rebuild; a `Design` keeps only the timeline's history. There is no way to change a parameter. |
| A model's relation to geometry | Sets, loads and supports are bound to SolidCraft's persistent face, edge and body names and resolved after meshing, so they survive a rebuild (tested: `face_names_survive_a_parameter_change`). |
| The session | `Session` holds the `Model`, the `Arc<Design>` (cheap to share), the surfaces, the **journal** (the commands that built the model, replayable), history and the file path. A script of commands rebuilds a model from the design. |
| Commands | `CommandSpec { id, label, params, form, kind, requires, run }`; `Session::execute` snapshots, runs under `catch_unwind` and rolls back on error. |
| Solves | `solve.static`, `solve.frequency`, heat, `solve.explicit`, the flow solvers, `solve.static.grid`; results are stored per step with the hash of the definition they were solved from. |
| The file | A ZIP package (`fieldcraft.json`, `model.json`, `mesh.bin`, `journal.json`, optional `geometry/*`, `results.bin`, `external.bin`), format `fieldcraft/6`, byte-identical across platforms, with migration. |

The gap is therefore smaller than the roadmap feared on the CAD side, and larger on ours: there is
no way to hold, change and re-run a design, no named responses, and nowhere to store a study.

## 2. The idea in one paragraph

A design is an assignment of values to **variables**. To **evaluate** it, take a copy of the
session, set the variables on the design's `Document`, rebuild, **replay the journal** (which
re-meshes and re-binds sets, loads and supports by their geometry names), run the scenarios'
solves, and read the **responses**. The result is a record: the inputs, a hash of everything that
determined it, the response values with units, the wall time and, on failure, the reason. Studies
(sweeps, optimisers) are loops that call this and store the records.

## 3. Design parameters (`fieldcraft-geometry`)

### 3.1 Keep the document

`Design` keeps an `Arc<solidcraft_doc::Document>` beside its bodies (the document is cloned on
write, so a snapshot stays cheap; the repository's rule on `Arc`-shared geometry applies). New API
(all through `solidcraft_kernel::guard`, like every kernel call):

```rust
pub struct Parameter {
    pub name: String,
    pub expression: String,          // as SolidCraft shows it ("t", "2*r + 1 mm")
    pub unit: ParamUnit,             // length, angle, count, ratio, text
    pub value_si: Option<f64>,       // metres or radians; the only place a conversion happens
    pub source: ParamSource,         // user, sketch, feature, driven
    pub feature: Option<String>,
    pub uses: Vec<String>,
    pub used_by: Vec<String>,
    pub limits: Option<Limits>,      // from the design's configuration rules, when it has any
}

impl Design {
    pub fn parameters(&self) -> Vec<Parameter>;
    /// A new design with these values set (atomic: all or an error naming the parameter).
    pub fn with_parameters(&self, values: &[(String, f64)]) -> Result<Design>;
}
```

- **Units.** SolidCraft reports lengths in millimetres and angles in degrees; the model is SI.
  The conversion is made once, in `fieldcraft-geometry`, where geometry already becomes metres,
  through `crates/model/src/units` (the repository rule: no other conversion factor anywhere).
  A variable is given and shown in the display system; `Parameter.value_si` is SI.
- **Which parameters can be variables.** `user` parameters, `sketch` dimensions and `feature`
  inputs that are numeric and not *driven* (read-only). A driven dimension is a response, not a
  variable. Text parameters are not variables.
- **Setting.** `with_parameters` writes each value as a literal expression with its unit
  (`"3.25 mm"`), through `set_parameters_within_limits`, so the design's own rules (declared
  ranges, allowed lists) apply and are named when they refuse. The variable's bounds in a study
  are checked against the design's limits at definition time, not first at run time.
- **Validity.** `rebuild` already returns a design with `errors` for features that failed. For a
  study that is a **failed design**, not a design with warnings: `with_parameters` returns
  `Error::DesignInvalid { parameters, features }` when a feature fails that did not fail at the
  baseline, naming the feature and the parameters it uses. A design that fails at its baseline is
  refused when the study is defined.
- **Bodies and names.** The set of persistent face names of a rebuilt design is compared with the
  baseline's. A name that disappears and is referenced by the model (a set, a load, a support) is
  reported as `Error::NameLost { name }`, not silently dropped: a study never solves a model that
  lost its load.

### 3.2 What the roadmap's open question 1 becomes

It is answered: SolidCraft exposes what is needed. Remaining dependencies on SolidCraft are
quality, not API: a parameter's declared range (via configuration rules, which only some designs
have) is the only machine-readable bound, so the study stores its own bounds and treats the
design's as an additional check.

## 4. The study document (`fieldcraft-model`)

A study is part of the model, so it is saved, diffed, undone and replayed with it. It lives in a
new top-level `study` map of `model.json` (`BTreeMap<String, Study>`, sorted, so the file is
deterministic). A model may hold several studies (a sweep, then an optimisation); at most one is
**active**. Sketch of the schema (final field names are decided in review):

```jsonc
"studies": {
  "lighten-housing": {
    "variables": {
      "wall":   { "parameter": "wall_t",  "lower": 2.0,  "upper": 6.0,  "baseline": 4.0, "unit": "mm", "step": 0.25 },
      "fillet": { "parameter": "r_fil",   "lower": 1.0,  "upper": 8.0,  "baseline": 3.0, "unit": "mm" }
    },
    "scenarios": {
      "pressure": { "kind": "static",    "steps": ["pressure"] },
      "modes":    { "kind": "frequency", "steps": ["modes"] }
    },
    "links": [],                          // M34; always empty in M28
    "responses": {
      "mass":     { "quantity": "mass", "of": "Housing" },
      "peak_vm":  { "quantity": "max",  "field": "von_mises", "scenario": "pressure", "set": "Housing", "location": "element_centroid" },
      "f1":       { "quantity": "frequency", "scenario": "modes", "mode": 1 }
    },
    "goals": {
      "objective":   [ { "response": "mass", "sense": "minimize" } ],
      "constraints": [
        { "response": "peak_vm", "relation": "<=", "value": 250.0, "unit": "MPa" },
        { "response": "f1",      "relation": ">=", "value": 400.0, "unit": "Hz" }
      ]
    },
    "settings": { "mesh": "baseline", "tolerance_policy": "fixed" }
  }
}
```

Rules:

1. **A variable names a design parameter** (M28); in M33 a variable may instead name a density
   field over a design space. The `kind` field is there from the start so the file format does not
   change then.
2. **A scenario is a list of the model's own steps.** It does not copy loads, supports or mesh:
   those are the model's. A study never has a second definition of the physics. (A scenario that
   needs different loads or meshes in M34 is expressed as another step, which the model already
   supports.)
3. **A response names a quantity, its target and its unit** (section 5). The study stores no
   values; values belong to run records.
4. **Goals** reference responses by name and carry their unit (a limit is stored in SI and
   shown in the display system, the repository's units rule). A goal with several objectives is a
   multi-objective problem (M31).
5. **The run log is not in `model.json`.** Records can be large and change with every run; they
   are stored in a new optional package part `studies.bin` (section 7) beside `results.bin`, with
   the same rule: a save may leave them out (`results: false`), and a file without them opens with
   an empty history.
6. **Commands** change the study (`study.define`, `study.variable.add` and so on); every one is
   journalled, undoable and replayable like any model command. The Optimize workspace is made of
   these commands and nothing else.

### 4.1 File format

`fieldcraft/7` (docs/formats/fieldcraft.md): adds the optional `studies` map of `model.json` and
the optional `studies.bin`. A format 6 file opens with no studies. The format text, the migration
table and an oracle case for the round trip land with the change.

## 5. Responses (`fieldcraft-model` types, `fieldcraft-engine` extraction)

A response is a scalar with a unit that can be read from the results of one scenario (or from the
model alone). The interface is a closed enum in `fieldcraft-model`, so a study file is
checkable without running anything and an unknown quantity is refused at load:

| Quantity | Reads | Unit |
|---|---|---|
| `mass`, `volume`, `centre_of_mass` | the model, for a set or all | kg, m³, m |
| `max`, `min`, `mean`, `integral` | a result field over a set, at the node, element-centroid or integration-point location | the field's |
| `p_norm` | the p-norm of a field over a set (a smooth stand-in for `max`; the M32 sensitivities are taken of this) | the field's |
| `reaction` | the reaction sum on a set, in a direction | N, N·m |
| `displacement` | a node, a set's max or the value at a probe | m |
| `frequency`, `modal_mass` | a mode of a frequency step; the effective modal mass in a direction | Hz, kg |
| `buckling_factor` | a mode of a buckling step | 1 |
| `temperature`, `heat_flow` | a thermal field over a set; the flux through a set | K, W |
| `flow_monitor` | an existing `FlowMonitor` (mass flow, force on a set, mean temperature, …) | its own |
| `pressure_drop` | total pressure difference between two sets of a flow scenario | Pa |
| `geometry` | a measure of the design: a driven dimension, a face area, a distance | m, m² |
| `custom` | not in M28. A response expression over others (`mass / stiffness`) is **M29**'s, by the same expression grammar the model already uses for amplitudes, if it has one; otherwise a later RFC | |

Extraction reuses what `results.*`, probes, reaction sums and the flow monitors already compute;
it adds no new numerics. Each response states **how it was taken** in its record (the location
used, the mesh it was taken on), because a maximum of a stress depends on the mesh and the user
must be able to see that. Values are stored in SI; the display system converts at the boundary.

A response that cannot be read (the scenario did not converge, the set is empty after a
re-mesh) is a failure of the **evaluation** (section 6), never a `NaN` in a table.

## 6. `opt.evaluate` and the failure model

```
opt.evaluate { "study": "lighten-housing", "values": { "wall": 3.5, "fillet": 4.0 }, "scenarios": ["pressure","modes"] }
  → { "design_hash": "…", "status": "ok", "responses": { "mass": {"value": 1.82, "unit": "kg"}, … },
      "feasible": true, "timing": {…}, "mesh": {…}, "notes": […] }
```

Steps, in order, each bounded by the session's work limits (`Session::limits`) and the
cancellation flag the long solves already honour:

1. **Validate** the values (finite, inside the variable's bounds, on its step when one is set).
2. **Fork the session.** A fork shares the `Arc`ed design and surfaces; the model is cloned;
   nothing of the user's session changes. (An evaluation never edits the user's model. "Apply
   this design" is a separate command that sets the parameters on the session's design, then
   replays, with undo.)
3. **Set parameters** (`Design::with_parameters`); on `DesignInvalid` or `NameLost` stop with
   status `invalid_design`.
4. **Replay** the journal on the new design: sets, seeds, materials, loads and supports re-bind
   by name, then mesh. A meshing failure is status `mesh_failed` with the mesher's message
   and the quality gate's, never a partly meshed model solved.
5. **Solve** each requested scenario's steps; a divergence or a refused step is status
   `solve_failed` with the solver's diagnostic.
6. **Read the responses**; a missing one is `response_unavailable`.
7. **Record** the result (section 7).

**Failure is data.** A failed design has a record with its status and message. A study counts
failures, shows them, and a method treats them as infeasible (M31 specifies how). No failure
panics, restores the user's session, or ends a study, except the study's own caps (evaluation
budget, wall-time budget, cancel).

**Determinism.** An evaluation is a pure function of (the design file's hash, the parameter
values as exact bit patterns, the model's definition hash, the scenarios' settings, the solver
settings and a **numerics epoch**, a number this RFC proposes the engine keeps and bumps
whenever a change to meshing or solving moves results). The repository's rule that results do not
depend on the thread count is what makes this true; the design hash is a SHA-256 over those
inputs in a fixed order (the same `sha2` the file's content hashes use). The epoch is new: today a changed result is caught only by the
oracle fixtures, so a cache must not outlive the change that moved it. A log record from another
epoch is kept but never served from the cache.

**Cache.** Records are keyed by that hash. A repeated design (an optimiser revisiting a point, a
resumed study) is read from the log, not re-solved, and says `cached`. The cache is the run log;
there is no second store.

**Parallelism.** A study may evaluate several designs at once on forks of the session. Each uses
its own thread budget through `fieldcraft-parallel`; because results never depend on the thread
count, the table is the same at any concurrency. The scheduler caps total memory by the machine's
memory (`sysinfo`, already a dependency) and refuses to start more evaluations than fit.

**Mesh noise.** When the mesher is the free tet mesher, a response varies with a dimension by an
amount that is not the design's. `opt.noise` evaluates the baseline at a small fan of parameter
steps and reports each response's scatter about a straight-line fit; M31 uses the number to
choose between finite differences and a noise-robust method, and the Method tab shows it. This
is measured, never assumed.

## 7. The run log (`studies.bin`)

One record per evaluation, appended in the order they were *requested* (not the order they
finished), so a log is identical at any concurrency:

```
record = { id, design_hash, variables: {name → f64}, status, message?, responses: {name → f64},
           feasibility: {constraint → margin}, objective: [f64],
           timing: {rebuild_s, mesh_s, solve_s:{scenario→s}}, mesh: {elements, min_quality}, epoch }
```

Binary, versioned by its own magic like `mesh.bin` (`MCSTUDY01`), written in sorted order, read
with the same safety rules as the other parts (docs/formats/fieldcraft.md, "Reading a file
safely": every count is bounded before allocation, a truncated part is an error naming the part).
Wall times are recorded for the user and **excluded from the hash** and from byte-identity checks
(a separate block, so two logs of the same study differ only there).

## 8. Commands (`fieldcraft-engine`, namespace `study.*` and `opt.*`)

| Command | Does | Kind |
|---|---|---|
| `design.parameters` | lists the design's parameters (read-only; used by the picker) | read |
| `study.define` / `study.delete` / `study.activate` | create, remove, select a study | edit |
| `study.variable.add` / `.set` / `.remove` | a design parameter as a variable with bounds, step, baseline | edit |
| `study.scenario.add` / `.remove` | name steps of the model as a scenario | edit |
| `study.response.add` / `.remove` | define a response (section 5) | edit |
| `study.goal.set` | the objective(s) and the constraints | edit |
| `study.check` | the preflight: every variable maps to a parameter, bounds inside the design's limits, baseline rebuilds, the two extremes of every variable rebuild and mesh, every response resolves, cost estimate | read |
| `opt.evaluate` | one design (section 6) | read (it forks) |
| `opt.noise` | the mesh-noise report | read |
| `opt.apply` | set a record's variable values on the session's design and replay, as one undoable edit | edit |
| `study.log` | read, filter and export (CSV, JSON) a study's records | read |
| `study.clear_log` | drop records | edit |

Rules the repository already imposes and this keeps: ids are our own, dotted and lower-case;
programmatic calls never open dialogs; every command has parameters documented for
`fieldcraft-cli commands`, a form for the UI, a `requires` list so the UI greys it with the
missing piece named, hostile-parameter tests, and an entry in `docs/features.md`. `study.run` and
the sweeps are M29's; M28 stops at one evaluation and the log, so the foundation is reviewed small.

## 9. Layering

```
L0  fieldcraft-model      Study, Variable, Scenario, Response, Goal (types, validation, serde) — no solver, no geometry
L1  fieldcraft-geometry   Parameter, Design::parameters, Design::with_parameters; keeps the Document
L5  fieldcraft-io         `studies.bin`; format fieldcraft/7; migration; safe reading
L6  fieldcraft-engine     study.* and opt.* commands; fork-and-evaluate; response extraction
```

No new crate in M28 (the pure `fieldcraft-opt` of the roadmap arrives with M31, when there is an
algorithm to put in it). `xtask layers` needs no change. The study types in L0 use nothing outside
`fieldcraft-model`; response *extraction* is in the engine because it reads results.

## 10. Alternatives considered

- **A study as a script outside the model.** Simple, but it cannot be undone, diffed with the
  model or shown by the UI, and two copies of the physics drift. Rejected: a study references the
  model's steps.
- **Copying the model per scenario.** Gives each scenario independent physics but duplicates
  loads and supports and breaks the "one source" rule. Rejected for M28; the model's own steps
  already hold several load cases.
- **Storing records in `model.json`.** Large, noisy diffs on every run. Rejected for a
  binary part, written only on request.
- **Optimiser inside the engine.** Mixes an algorithm that must be wasm-clean, bounded and
  testable on closures with session plumbing. Deferred to the pure crate (M31).
- **A Python or external driver (the usual route).** The product goal is an intuitive
  in-window workflow, and the repository is Rust only except two bots. Agents already reach the
  same commands over MCP, which covers scripting without a second language.
- **Changing the design in place.** An evaluation that edited the user's session would leave a
  half-optimised model after a crash or a cancel. A fork cannot.

## 11. Verification

Every case is our own model with a cited reference and a frozen fixture (docs/verification.md).

| Case | Reference | Checks |
|---|---|---|
| `study-cantilever-length` | Euler–Bernoulli tip deflection and first frequency, closed forms | a beam's length and thickness as variables: each response matches theory within the case's tolerance across five designs; the response is a smooth function of the variable on a swept hex mesh (the noise report's scatter below a stated bound) |
| `study-plate-hole` | stress concentration of a plate with a hole, Peterson's chart values (published) | the hole's radius ratio as a variable; peak stress follows the chart within the mesh's tolerance |
| `study-lost-name` | a design whose parameter removes the face a load is bound to | `NameLost`, no solve, a record with status `invalid_design` |
| `study-invalid-corner` | a parameter range whose extreme makes a feature fail | `study.check` names the corner, the parameter and the feature before any run |
| `study-cache-determinism` | none (an invariant) | the same design evaluated at 1, 2 and 7 threads and from a cached record gives identical response bits and an identical `design_hash`; a log written at concurrency 1 and 4 is byte-identical outside its timing block |
| `study-file-roundtrip` | none | save and open keeps the study and its log; a format 6 file opens with none; a truncated or oversized `studies.bin` is refused naming the part |

Hostile-input tests, as the repository requires: non-finite and out-of-range values, a variable
naming a missing, driven or text parameter, an enormous number of variables or records, and a
study that references a deleted step: each an error, never a panic (`hostile_params_never_panic`
style), on sessions with small work caps.

## 12. Plan and landing order

Each step is a commit that builds and passes its tests (the repository's rule), and the whole is
reviewed against this RFC.

1. `fieldcraft-geometry`: `Design` keeps the `Document`; `parameters()` and `with_parameters()`;
   `DesignInvalid` and `NameLost`; tests on the existing corpus designs.
2. `fieldcraft-model`: the study types and validation; serde; hostile-input tests.
3. `fieldcraft-io`: `fieldcraft/7`, `studies.bin`, migration, round-trip and safe-reading tests;
   docs/formats/fieldcraft.md.
4. `fieldcraft-engine`: the definition commands; `design.parameters`.
5. `fieldcraft-engine`: response extraction for static, frequency and thermal scenarios;
   `opt.evaluate` with the cache and the failure statuses.
6. `study.check`, `opt.noise`, `opt.apply`, `study.log`.
7. Oracle cases, `docs/features.md`, ROADMAP update (M28 progress).

Flow responses (the monitors) arrive with step 5 where the flow results already expose them, and
otherwise with M31, which is the first milestone that needs them in a loop.

## 13. Open questions

1. **Bounds.** Is the design's own range (when its configuration rules declare one) a default for
   the variable's bounds, or only an additional check? Proposed: a default the user can narrow
   but not widen.
2. **Re-meshing policy.** An evaluation replays the journal, so the mesh is regenerated by the
   same commands. Where a swept or mapped hex mesh keeps its topology, should the study say so
   and warn when it does not (tets, an octree)? Proposed: yes, in `study.check`, using the
   noise report.
3. **Expressions in responses.** Does the model have a safe expression grammar to reuse for
   `custom` responses, or is a small typed one needed? To be checked in review of the model crate.
4. **Several designs in one file.** A SolidCraft file may hold several configurations; whether a
   study may name one is open and does not affect M28.
5. **Limits of a log.** A cap on records per study and on the file part, with the oldest dropped
   or the run refused. Proposed: refuse at the cap and say so, never drop data silently.
6. **Naming.** `study.*` for the document and `opt.*` for evaluation and optimisation, or one
   namespace. Proposed as above; the commands list is grouped by area in the UI.
