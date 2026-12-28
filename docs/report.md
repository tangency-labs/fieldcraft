# Engineering reports (`results.report`)

`results.report` exports a deterministic, traceable engineering report of the model and its
current solved steps in Markdown (`.md`), self-contained HTML5 (`.html` / `.htm`), or JSON
(`.json`) (Export › Report › **Report**). It is a read-only session command: it does not edit the
model, does not write to the journal, and converts all reported numbers into the session's active
display unit system ([Units](units.md)) with explicit unit labels.

## Parameters

```json
{
  "path": "cantilever-report.html",
  "format": "html",
  "steps": ["Bend", "Modes", "SteadyHeat"],
  "title": "Cantilever Verification Report",
  "fields": ["von_mises", "displacement", "temperature"],
  "sets": ["root", "tip"],
  "top": 3,
  "images": [
    "view-deformed.png",
    {"path": "view-stress.png", "caption": "Von Mises stress distribution"}
  ]
}
```

- `path` *(required)* — output path. Validated against the session's write root and written
  atomically. Model and CAD files (`.fc`, `.fieldcraft`, `.sc`, `.solidcraft`, STEP, IGES, or
  files containing a protected header) are never overwritten.
- `format` *(optional)* — `"markdown"`, `"html"`, or `"json"`. Inferred from `.md`, `.html`,
  `.htm`, or `.json` when omitted, and refused if unknown or mismatched with the file extension.
- `steps` *(optional)* — ordered list of up to 100 solved step names. When omitted or empty,
  every current solved step is included in model order and stale steps are omitted with a
  warning. Explicitly naming an unsolved or stale step is refused.
- `title` *(optional)* — custom report title (up to 256 bytes, no control characters). Defaults
  deterministically from the open sample, model path, or CAD design name.
- `fields` *(optional)* — up to 16 nodal contour field IDs to evaluate across steps (for example
  `von_mises`, `displacement`, `safety_factor`, `temperature`). Refused if a requested field is
  unavailable in every selected step; skipped with a per-step note on steps that lack it. When
  omitted, each step's primary fields are chosen automatically.
- `sets` *(optional)* — up to 100 named sets. Adds per-set reaction sums (defaulting to each
  static step's active boundary-condition sets when omitted) and per-set localized field extremes
  alongside whole-model extremes.
- `top` *(optional)* — `1` to `20` (default `1`). Controls how many distinct maximum and minimum
  nodal locations are reported per field.
- `images` *(optional)* — up to 16 PNG images, each given as a file path string or
  `{"path": "...", "caption"?: "..."}` (caption up to 256 bytes, no control characters). Each
  file is validated against the session's read root, checked for valid PNG framing (`IHDR`,
  `IDAT`, `IEND`), refused if the output path collides with an attached image, and capped at
  16 MiB.

## Report contents

JSON, GitHub Flavored Markdown, and self-contained HTML5 render the same structured engineering
content:

1. **Metadata and provenance** — title, FieldCraft version, active display unit system and unit
   table, model revision, model/sample name, and open CAD design / imported mesh paths with
   SHA-256 checksums.
2. **Model summary** — node and element counts by element kind, mesh bounding box, `model.check`
   diagnostics, and tables of materials, sections, boundary conditions, loads, and interactions
   (contacts, ties, bonds, couplings, springs/dashpots, connectors, point masses, and cyclic
   symmetries).
3. **Per-step results** — procedure settings, active boundary conditions and loads, solver
   statistics, localized field extremes (reusing `results.extremes`, see
   [Field extremes](field-extremes.md)), reaction sums and force equilibrium balance for static
   and nonlinear static steps (omitted as unavailable when cyclic symmetry, axisymmetric twist, or
   grounded springs make a global 3-component Cartesian sum inapplicable), nonlinear convergence and
   contact summaries, modal natural
   frequencies and 6-DOF effective/cumulative modal mass fractions, linear buckling load factors,
   heat balances, explicit and implicit dynamic energy accounts, harmonic/cavity/magnetostatic/
   driven electromagnetic summaries, lattice-Boltzmann and finite-volume fluid summaries, and
   solver warnings.
4. **Figures** — in HTML5, validated PNGs are embedded inline as `data:image/png;base64,...` with
   embedded print-friendly CSS so the `.html` file has zero external dependencies; in Markdown,
   figures are linked with clean relative paths; in JSON, figure metadata (dimensions, byte size,
   SHA-256, relative path, and caption) is recorded.

## Determinism and safety

- **Byte-for-byte deterministic** — reports contain no wall-clock timestamps and use sorted maps
  and fixed iteration orders so repeated calls on the same solved session produce identical bytes.
- **Escaping** — every user- and model-controlled string (titles, captions, step/set/material/
  section names, diagnostics, and warnings) is strictly escaped for HTML5 (`&`, `<`, `>`, `"`,
  `'`) and for Markdown table cells and headings.
- **Size caps** — each PNG image is capped at 16 MiB and the total rendered report is capped at
  64 MiB before writing.
