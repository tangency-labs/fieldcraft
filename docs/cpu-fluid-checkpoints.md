# CPU fluid checkpoints

`solve.fluid` can periodically save complete CPU restart state to an explicit native file.
This protects a long run against a stopped process; it does not change the fluid scheme.
A project's saved display results are different: they hold output frames, without the
populations and internal histories needed to continue a solve.

Save the original model before starting, then choose the CPU, a thread count and a
restart path. The Solve Fluid form exposes the same options as the command:

```json
{"command":"solve.fluid","params":{"backend":"cpu","threads":3,"checkpoint":"cooling.restart","checkpoint_every":1000}}
```

This writes every 1000 lattice steps and at a sound final stop. With a checkpoint path,
`checkpoint_every` is required, including on resume: every save rewrites the retained state,
so choose the interval for the grid size, storage cost and acceptable lost work.
The reply reports `checkpoint_every`, the actual `last_checkpoint.path` and `.step`, and
`resumed_from` (null for a fresh run). A returned failure after a successful save names that
last checkpoint while preserving the original error. Cancellation retains the latest
completed periodic save; it does not try to save a partially advanced or unstable step.
`checkpoint_solver_bytes` gives the conservative solver-state bound checked for this run,
including restart/history/monitor workspace beyond the ordinary frame estimate.

## Stopping at a time limit

A batch job or a shared machine gives a run a time limit. Three parameters stop it before that:

- `max_seconds`: wall-clock seconds from the start of this call;
- `stop_at`: a time with its zone, such as `2027-01-31T18:30:00Z`;
- `stop_file`: a path. The run stops when a file is there; it is looked for once a second.

The run stops between two chunks of at most 64 steps, after at least one. With a checkpoint path
it saves at that step, whatever `checkpoint_every` is, so nothing is lost and a resumed run ends
with the uninterrupted run's bits. Leave time for the save and for the chunk under way. The reply is
a normal one with the result so far: `execution` is `stopped`, and `stop` gives `reason`
(`budget`), `by` (the parameter), `steps`, `planned_steps` and `resumable`. Without a checkpoint
path (the GPU has none yet) the result is the same and `resumable` is false.

Resuming a run that had finished steps no further, and the reply's `already_complete` is true.

On Linux and macOS, SIGTERM and Ctrl-C (SIGINT) to `fieldcraft-cli run` do the same: the fluid run saves and
ends as above, with `stop` giving `reason` `cancelled` and `by` `interrupt`, and the script goes no
further. The result is in the reply (`--results`) and the restart file. Any other command is
cancelled. A second signal ends the process at once. Cancelling a job in the app still keeps only
the last periodic save.

## Resuming

After restarting the app or CLI, reopen the original model and resume explicitly:

```json
{"command":"solve.fluid","params":{"backend":"cpu","threads":2,"checkpoint":"cooling.restart","checkpoint_every":2000,"resume":true}}
```

The model's relevant definitions, step settings, geometry content, actual triangulated
obstacles and CPU caps must match. A changed identity is refused before loading
the state; choose a new path for a changed model. Storage cadence may change on resume because
it is not a physical setting. The CPU thread count may also change: it does not affect the
deterministic result. Relative paths follow the normal command working directory;
automation write roots apply, and resuming or inspecting an existing destination also needs
read authority. No file is discovered automatically. An unrelated output, model or CAD file
is not replaced. Checkpoints are kept after completion; remove them deliberately when no
longer needed. A completed checkpoint returns its saved result without advancing again.
Use a separate checkpoint path for each simultaneous job; cross-process writer locking is
outside this first slice.

The state retains both momentum and thermal population buffers, cell forces and velocities,
convective-outlet history, relaxed fan state, conducting-solid temperatures and interface
working state, the absolute step and output cursors, all retained frames/force/heat/zone
histories, the last ordinary reporting event, the eddy-viscosity state (Smagorinsky or Vreman),
the wall cells' friction velocities, the hybrid collision's dynamic σ statistics, the
shear-dependent viscosity's clamp counts over the run, the liquid fractions of a melting or
freezing fluid, and the steady monitor's partial windows, previous samples and complete
running statistics, and the health samples so far when the run takes them (it then resumes only with
the same `health`). Wall-model, wall-function and finite-difference samples are rebuilt from
the populations at the start of every step, so they are not stored. Static
topology is rebuilt and checked. A resumed steady calculation keeps its original stopping rule and any
configured thermal-capacity scaling; its iterations are not relabelled as a physical
transient.

A domain with a characteristic outflow (`outflow: "characteristic"`) has no restart layout yet: a
checkpoint path with one is refused before the solve starts.

Numbers are stored as little-endian IEEE bits. The versioned `FCLBM001` container includes the
input/settings identity and a SHA-256 of the streamed state; lengths, finite values and
expected shapes are validated, and truncation, a bad checksum or trailing bytes are refused.
Its solver-state version is `FCRST8` (since a steady rule's stop adds its own history sample); older
solver-state layouts are refused, so a checkpoint written before it (`FCRST7` and earlier, among them
FieldCraft 0.8.1's `FCRST5`) cannot be resumed: start the run again. The solver's
checkpoint code names every field of the flow, its temperature lattice, its wall cells and the
monitor's quantities, so a new field does not compile until it is saved or said not to be
state, and a change to what is saved changes the version. This is not a cross-version migration format.

Native IO uses one 64 KiB buffer and atomically replaces the destination after a successful
flush. Restore fills a single rebuilt flow rather than allocating a second population
snapshot or loading a whole restart into memory. The final checkpoint run checks the rebuilt
flow, saved frames, retained histories, monitor windows and IO buffer against the machine's
memory bound; the preliminary frame estimate explains that it excludes the extra history and
monitor accounting. Individual state arrays are checked against the rebuilt model before
allocation. A failed replacement leaves the prior checkpoint intact.

This is bounded solver-state accounting, not an exact whole-process peak: application,
geometry preparation and allocator/OS overhead remain separate. Each checkpoint rewrites the
complete retained state and can be large; choose its cadence for the available storage and
acceptable lost work. No throughput improvement is claimed.

This first slice supports CPU fluid only. GPU restart, the explicit/nonlinear/transient-heat
solvers, browser persistence, wall-clock scheduling and automatic resume offers remain open
under #653. The existing fluid and conjugate-heat approximations are unchanged.
