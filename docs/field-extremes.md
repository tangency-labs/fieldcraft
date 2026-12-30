# Field extremes (`results.extremes`)

`results.extremes` locates the maximum, minimum, and optional top-N spatially separated hotspots
of any nodal field on a solved mesh step (Evaluate › Values › **Max / Min**). It is a read-only
session query: it does not edit the model, does not write to the journal, and refuses stale
results so every reported coordinate and geometry tag matches the current mesh.

## Parameters

```json
{
  "step": "Load",
  "field": "stress_xx",
  "set": "top",
  "body": null,
  "frame": "all",
  "mode": null,
  "top": 5,
  "min_distance": "3 mm"
}
```

- `step` *(optional)* — solved mesh step name. Defaults to the step shown if supported, else the
  first current solved mesh step. Stale results and non-mesh results (`solve.static.grid`, fluid,
  and driven electromagnetic steps) are refused by name.
- `field` *(optional)* — any nodal contour field available for the step (for example `von_mises`,
  `stress_xx`, `max_principal`, `displacement`, `temperature`, `safety_factor`, `amplitude`,
  `magnetic_field`, `electric_field`). Defaults per result kind (`von_mises` for static,
  `temperature` for heat transfer, `displacement` for modal and dynamic steps, `amplitude` for
  harmonic steps, `magnetic_field` for magnetostatics, `electric_field` for cavity steps).
- `set` or `body` *(optional, mutually exclusive)* — restricts the search to the nodes of a named
  set or a geometry-tagged body.
- `frame` *(optional)* — 0-based stored frame index, or `"all"` to scan every stored frame of a
  nonlinear static, explicit/implicit dynamic, transient heat, or harmonic step (capped at 10 000
  frames). Frames that did not store the requested field (for example nonlinear increments past
  the field cap) are skipped with a warning. Omitted or `null` evaluates the final state.
- `mode` *(optional)* — 1-based mode index for frequency, buckling, or cavity steps (default `1`).
- `top` *(optional)* — `1` to `100` (default `1`). Values above `1` include `top_max` and
  `top_min` lists of distinct nodal locations.
- `min_distance` *(optional)* — non-negative length in display units (or with an explicit unit
  string). Greedily suppresses candidate nodes whose undeformed reference coordinates lie closer
  than `min_distance` to an already-selected hotspot, isolating distinct physical peaks.

## Output and units

`min_distance` is read in the session's display length units. Reply values, coordinates, times,
and frequencies are converted once into the session's display units and labelled in `units`:

- `max`, `min`, and (when `top > 1`) `top_max` / `top_min` entries each report `value`, `node`,
  `xyz`, `deformed_xyz` (when the result stores physical displacements for that pick — including
  coupled temperature-displacement static results; omitted for normalised mode shapes and result
  kinds without displacements such as pure heat, cavity, and magnetostatic steps), geometry `body` (plus `bodies` when shared at an
  interface) and `faces` when tagged, adjacent `elements` (capped at 32) and `element_count`,
  and governing `frame`/`time`/`load_factor`/`frequency`/`mode` when applicable.
- Region summary: `count`, `evaluated`, `mean`, `units`, and `warnings`.
- Ties break deterministically by earliest frame first and lowest node label second. `NaN`
  entries are skipped, and infinite safety factors or fatigue lives are formatted as `"infinity"`.
- Multi-frame `"all"` scans stream one frame at a time with cancellation checks (`progress`),
  avoiding holding all frames in memory at once.
- The same localized extremes calculation is reused by `results.report` ([Engineering reports](report.md)).
