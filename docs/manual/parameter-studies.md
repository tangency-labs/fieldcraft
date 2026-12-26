# Parameter studies

`study.run` solves the model once for each value of an input and tabulates chosen results against it.

## Synopsis

A cantilever's deflection against its tip force:

```json
{"command": "study.run", "params": {
  "parameter": "Tip force",
  "values": [-1, -2, "-0.5 kN"],
  "edits": [{"command": "model.load.edit",
             "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, "$value"]}}],
  "solve": {"command": "solve.static"},
  "outputs": [{"name": "deflection", "value": "/max_displacement/value"}],
  "path": "tip-force.csv"}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `parameter` | text | `"value"` | The first column's name. |
| `values` | 1 to 200 numbers or texts | this or `range` | A bare number is in the display units of the place it goes to; a text carries its unit (`"2 m/s"`), or is a name (a material, an amplitude). |
| `range` | `{"from", "to", "count"}` | | `count` (2 to 200) evenly spaced numbers, both ends included. |
| `edits` | 1 to 50 commands | required | What each point changes: commands on the model, its geometry or its mesh, with `"$value"` as the whole of a value wherever the study's value goes. An `….edit` command replaces the definition, so give it all of its parameters. |
| `solve` | a `solve.*` solver | `solve.run` | How each point is solved. |
| `outputs` | 1 to 50 | required | `name`, the column; `value`, a JSON pointer to the number in the reply of `command` with `params` (a `results.*` command, `solve.probe`, `solve.history`, `model.info` or `mesh.quality`), or in the solve's own reply when there is no `command`; `unit`, a pointer to the text of its unit. |
| `path` | a file | none | Also write the table as CSV. |

`solve.run`'s reply holds each step's under `/steps/0/summary`, `/steps/1/summary` and so on.

## What it does

1. The call is checked: unknown commands and parameters, a solver that would only estimate, an edit list that never uses `"$value"`, a command that names a file of its own
   and repeated column names are refused before anything is solved.
2. Each value gets its own copy of the model as it is now, without its results. The edits run in order, then the solver, then
   the outputs. Points run one after another and do not see each other.
3. The model, its results, the journal and the undo history stay as they were.

In the window the study runs in the background and its table opens in the panel. Its form takes a command's parameters as
the JSON of the synopsis.

To change the mesh with the parameter, include the mesher's command in `edits` after the change.

## Output

`points` has an entry per value:

- `status`: `"completed"`, `"diverged"` (a fluid run that blew up), `"incomplete"` (a solve that
  stopped before its end, at a limit on its increments or its work) or `"failed"`.
- `failed_at` and `error`: the command that failed and why. The study goes on with the next value.
- `outputs`: the numbers by name. One that is not in the reply is `null`, with the reason under `missing`.
- `within_study_envelope`: for a fluid solve that reports it, its [sampled runtime
  validity](fluid/lattice-boltzmann.md#sampled-runtime-validity). The numbers of a point outside it are kept: whether to
  compare them is your decision.
- `warnings`: the solve's, at most 20.

`completed` and `failed` count the points, and `csv` is the table: the parameter, the outputs, the status and a note.

## Limitations

- One parameter per study. Two that change together can only do so by being the same value.
- `"$value"` stands for a whole value; there are no expressions of it.
- Points run in turn, not in parallel, and a cancelled study returns no table.
- The points' results are not kept: only the numbers asked for are.
- Dimensions of the SolidCraft design are not parameters here.

## Implementation

`crates/engine/src/cmd/study.rs`.
