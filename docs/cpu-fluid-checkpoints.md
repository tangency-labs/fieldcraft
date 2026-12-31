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
Cancelling a run still keeps only the last periodic save.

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

A new run given the path of an existing checkpoint of the same run is refused: resume it, or pass
`"overwrite": true` to start over from step 0 and replace it at the first save.

## A longer run

`"extend": true` with `resume` continues a checkpoint to a longer `end_time` or `steps` than it was
planned for, and accepts a raised `max_steps`:

```json
{"command":"solve.fluid","params":{"backend":"cpu","checkpoint":"cooling.restart","checkpoint_every":2000,"resume":true,"extend":true}}
```

Change the step's length in the model first. Everything else must still match: a shorter length, a
lower `max_steps`, or another model, geometry or setting (`frames`, the other caps and the steady rule
included) is refused. The time step must be the same to the last bit. A step without a `time_step`
divides its `end_time` into whole steps, so a longer one may take another: the refusal gives the
checkpoint's time step, to set as the step's `time_step`.

The flow at every step is the uninterrupted run's, bit for bit. What is recorded follows two
schedules:

- The frames, force, heat and zone histories saved so far stay as they are. After the resumed step
  they follow the schedule of the new length, so an extended run usually keeps more frames than a run
  of that length, and its histories may change interval. They all count against `max_frame_bytes` and
  the memory bound.
- The steady windows keep the length of the first run, also when the rule leaves it to a twentieth of
  the step, and the running averages go on. A minimum time or an averaging start beyond the
  earlier end applies where the rule puts it. A run that had stopped as steady stays stopped.
- The `validity` samples merge to the new interval, keeping the extremes of those they replace.

The reply's `extended` gives the original and new lengths, the resumed step, the history intervals and
the frames kept and added. Once the extended run has saved, it resumes at its new length without
`extend`. Checkpoints in the `FCLBM001` container resume as before but cannot be extended.

## Two generations

`"checkpoint_keep": 2` keeps the checkpoint before the newest as `<checkpoint>.prev`, for a newest one
that is damaged, or was saved while the run was already going wrong. Each save is written and synced
beside the pair, the current file is copied over `.prev` by an atomic replacement, and then the new one
replaces the current file. A save that fails while it is written leaves both as they were; one that
stops between the two replacements leaves two copies of the same complete checkpoint.

`"resume": true` always takes the newest and reports its damage; it never falls back by itself.
`"resume": "previous"` (a command parameter: the form resumes the newest) takes `.prev`, and the next
save replaces the newest file without moving it to `.prev`. After an extension, `.prev` may still have
the shorter length and then needs `extend` too. `last_checkpoint` gives both generations with their
steps; the newest one's is null when the previous one was resumed and nothing was saved since. The
memory bound also caps the size of the two files together. A `.prev` that is a directory, or not a
checkpoint of the same run, is refused.

## What is saved

The state retains both momentum and thermal population buffers, cell forces and velocities,
convective-outlet history, relaxed fan state, conducting-solid temperatures and interface
working state, the absolute step and output cursors, all retained frames/force/heat/zone
histories, the last ordinary reporting event, the eddy-viscosity state (Smagorinsky or Vreman),
the wall cells' friction velocities, the hybrid collision's dynamic σ statistics, the
shear-dependent viscosity's clamp counts over the run, the liquid fractions of a melting or
freezing fluid, and the steady monitor's partial windows, previous samples and complete
running statistics. Wall-model, wall-function and finite-difference samples are rebuilt from
the populations at the start of every step, so they are not stored. Static
topology is rebuilt and checked. A resumed steady calculation keeps its original stopping rule and any
configured thermal-capacity scaling; its iterations are not relabelled as a physical
transient.

A domain with a characteristic outflow (`outflow: "characteristic"`) has no restart layout yet: a
checkpoint path with one is refused before the solve starts.

Numbers are stored as little-endian IEEE bits. The versioned `FCLBM002` container includes the
input/settings identity, the same without the step's length and `max_steps`, those two, the step
saved, the materials, fluid domains, step and caps as JSON (up to 256 KiB, to name what changed when a
resume is refused), and a SHA-256 of all this and the streamed state; lengths, finite values and
expected shapes are validated, and truncation, a bad checksum or trailing bytes are refused.
Its solver-state version is `FCRST8`, which adds the time step and the lengths the run has had. The
`FCLBM001` container and its `FCRST7` state (since the matched wall, whose boundary nodes archive
their sample cell), without them, are still read; older
solver-state layouts are refused, so a checkpoint written before it (`FCRST6` and earlier, among them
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
