# Read an Abaqus input deck

`deck.read` imports flat model data and the linear analysis history emitted by the writer:

```json
{"command":"deck.read","params":{"format":"abaqus","path":"part.inp","units":"mm-t-s-N-MPa"}}
```

The `path` may be pasted as copied (quotes, `~`, a `file://` link); see [File paths](file-paths.md).
A relative path is read from the application's current folder, so give the full path.

Choose the input's consistent unit system. A deck has no intrinsic units; FieldCraft does not
infer them from its numbers, title or comments. Without `units`, the command uses the current
display **preset**, ignoring individual display overrides. The reply states that preset.
Coordinates, elastic moduli, yield stresses, density and section dimensions are converted
through the central quantity table and stored in SI. The pure library `abaqus::read` defaults
explicitly to SI;
`abaqus::read_in` takes a chosen preset, and `abaqus::read_limited` also takes the caller's
node, element and set-member caps. `abaqus::read_analysis_limited` additionally imports the
writer's static, frequency and buckling steps with boundary conditions and concentrated loads;
other history keywords stay in the unread report.

The file is read and its new model constructed before the current session changes. A read,
syntax or validation error keeps the existing model, results, path, undo and unsaved work.
History mapping problems are handled consistently: an unsupported or malformed history block
stays unread with a line-numbered warning, and that step and later steps are not imported. The
flat model data still succeeds unchanged when the base reader can read it; only lexical errors
that the base reader rejects fail the whole read.
An empty, heading-only or unknown-only file cannot replace the current project. Success
replaces its mesh/definitions, clears old geometry/results/history/path, and leaves an unsaved
model. Save it as a new `.fc` project. The command reply reports the counts of nodes,
elements by kind, sets, materials, sections, steps, boundary conditions and loads alongside the
unit preset, unread keywords and warnings.

In the desktop app, open **Read Solver Deck** from the command search or File commands,
choose the path and consistent units, then confirm. The reader runs as a cancellable background
job. Replacing unsaved work asks Save / Don't Save / Cancel; an untouched imported model also
needs saving even though its old command history has been cleared. The reply panel lists the
unread keywords and their lines. A programmatic command never opens a dialog.

## Check a deck before reading it

`deck.check` shows what a deck becomes. It changes nothing in the session and writes no file:

```json
{"command":"deck.check","params":{"format":"abaqus","path":"part.inp","units":"mm-t-s-N-MPa",
                                  "to":"nastran","to_units":"m-kg-s-N-Pa","steps":["Bend"]}}
```

It uses the reader of `deck.read` and the model check. With `to` it also runs the checks and the
writer of `deck.write`, in memory. `to_units` defaults to the input's units, and `steps` names
steps of the deck. The reply gives:

- `source`: the units and who chose them (`units_from`: the `units` parameter, the display system,
  or the deck itself when an LS-DYNA deck has `*CONTROL_UNITS`).
- `data`: each kind of data with its count and a status. `retained` is as in the deck, `converted`
  has new numbers in other units, `derived` has names the reader made, `unsupported` was not read or
  is not written, and `unverified` cannot be confirmed from the deck, such as units it does not state.
  With `to`, `sets left out` counts the sets that the converted deck does not name: a Nastran deck
  names none, and an LS-DYNA deck only those that its supports, loads, couplings and contacts use.
- `names`: the names the reader made, and where each comes from.
- `steps` and `unread`: each step and unread keyword with its line. Every unread keyword has a
  `kind`, so a lost `output_request` is told from a lost `support`, `constraint` or `load`.
  `only_output_lost` is true when nothing else was left out. An LS-DYNA deck is one step, at the line
  of its title (without one, of its end time), and its `*DATABASE_` cards are output requests.
- `quantities`: the mesh's extents, moduli, densities and forces in both unit systems, with their
  units. This is where a factor of 1000 shows.
- `findings`: the model check's errors and warnings, such as a step without supports or a modulus
  that is implausible in the chosen units.
- `conversion`: whether the writer takes the model, and if not, why.

A report holds for one deck, choice of units, target and steps: `fingerprint` changes with any of
them. Give its `source.fingerprint` to `deck.read` as `checked`, and the read is refused if the
file or the units are no longer the ones checked.

The report is about FieldCraft's reader and writer. No other solver reads either deck.

## Reproduce an original import and solve

The reusable [beam recipe](../tools/abaqus-import/beam.json) starts a new document, constructs
an original 80 x 10 x 10 mm steel beam (81 nodes, 32 hex8 elements with incompatible modes),
clamps its root and applies a total 100 N downward tip force. It solves that source model,
writes its own Abaqus deck, imports the model and its static history with explicit
mm-t-s-N-MPa units, then solves the imported step. Its final project includes the newly solved
results.

Run the built CLI from an empty work directory of your choice, using the recipe's absolute path:

```text
fieldcraft-cli run /absolute/path/to/Fieldcraft/tools/abaqus-import/beam.json
```

Outputs `abaqus-beam.inp` and `abaqus-imported.fc` are relative to that work directory;
change their `path` fields to choose other locations. Neither generated output is source data.
The same command list can be replayed through the app's normal command interface. For an
interactive demonstration, pause before `deck.read`, submit its path/units in Read Solver Deck,
review the unread-history report, then continue the remaining commands. The recipe replaces
the current document; save existing work before running it in a session you are using.

## What is imported

- `NODE`, with optional node set; labels and coordinates.
- `ELEMENT`, with type, connectivity and optional element set. Long connectivity may continue.
- `NSET` and `ELSET`: label lists, other set names and bounded `GENERATE` ranges. A node set may
  also name an element set. References resolve without changing their labels.
- `SURFACE, TYPE=ELEMENT`: solid faces, shell sides and planar element edges, using an element
  label or element set.
- `MATERIAL`, constant `ELASTIC` (isotropic or engineering constants) and constant `DENSITY`.
- `PLASTIC` with isotropic hardening (a table of yield stress against plastic strain, or one line
  for perfect plasticity) or `HARDENING=KINEMATIC` (one or two lines, linear kinematic
  hardening), with isotropic `ELASTIC` in the same material. A bilinear law FieldCraft wrote
  comes back as the two-point table the deck holds, the same law up to the writer's reach.
  Other hardening rules and parameters, temperature columns, more than two kinematic lines,
  `PLASTIC` accompanied by `RATE DEPENDENT` or `POTENTIAL` in the same material, and
  data the model refuses (a first point off plastic strain 0, strains that do not increase)
  leave that `PLASTIC` unread with a line-numbered warning; the rest of the deck still reads.
- `SOLID SECTION`, `SHELL SECTION` and the writer's `BEAM SECTION` profiles: rectangle, circle,
  pipe, centred symmetric I, and equal-thickness box. Thickness, rod area, shell offset/points
  and beam orientation are retained where representable.
- Generalized plane strain: `CPEG3`, `CPEG4`, `CPEG4I`, `CPEG4R`, `CPEG6`, `CPEG8` and `CPEG8R`
  with `*SOLID SECTION, REF NODE=`. The reference node is a label or a node set holding exactly
  that node; it leaves the mesh and becomes the reference point `RP<label>` at its coordinates.
  Wider node sets (such as the set of every node) may hold it: the set keeps its mesh nodes, and a
  `*BOUNDARY` or `*CLOAD` row on it splits by direction, FieldCraft's own choice:
  directions 1-2 apply to the mesh nodes and 3-5 (out-of-plane translation, rotations about X and Y)
  to the reference point. A row on the node's label or a one-node set applies every direction to
  the point.
  The data line gives the length between the bounding planes (default one unit) with zero initial
  angles.
- Axisymmetric shells: `SAX1` with `*SHELL SECTION`, thickness and optional point count. The point
  count must be odd and at least three (Simpson's rule) and then has no effect: the model
  integrates a homogeneous section in closed form, which such a rule gives exactly. A smaller or
  even count is refused.
- The writer's linear history: `STEP` with `STATIC`, `FREQUENCY` or `BUCKLE`, plus `BOUNDARY`
  and `CLOAD`. Boundary targets may be node labels or node sets; supported fixed, symmetry,
  displacement and concentrated force/moment forms are converted to the corresponding model
  objects.
- Element pressures, `DLOAD` on an element label or element set: `P` on an axisymmetric shell
  (SAX) is a pressure on its meridian, positive along Abaqus's positive normal (node 1 → node 2
  turned 90° counter-clockwise; Analysis User's Guide 2016, §29.6.9), the side the model's edge
  pressure pushes toward, so the sign carries over; `Pn` on a 2D continuum element is a pressure
  on its edge n, positive against that facet's outward normal (§34.4.3), as the model's. Each
  target and edge becomes one edge set, shared by the steps that load it; a zero pressure is no
  load. Other pressure types, `P` on other elements, `Pn` on an edge an element lacks and pressures
  in a frequency step leave the step unread with a warning.
- Distributed load history: `DSLOAD` with load type `P` on an element surface becomes a pressure
  load on that surface's set; `DLOAD` on an element set becomes gravity (`GRAV`, magnitude and a
  unit direction), a body force (`BX`, `BY`, `BZ`; the components given for one set in one step
  form one vector) or a centrifugal load (`CENTRIF`, the squared angular velocity, a point on the
  axis and the axis direction). `OP=NEW` and `OP=MOD` follow the same rules as `CLOAD`; a zero pressure, gravity magnitude or squared angular velocity removes
  the load. A zero body-force component clears only that component: the body force stays while any other component is
  non-zero, and is removed once all three are zero.

The reader inverts the writer's supported solid, shell, planar, beam and truss element types:
tet4/tet10/wedge6/pyramid5/hex8/hex20; tri3/quad4/quad8 shells; plane stress, plane strain,
generalized plane strain and axisymmetric triangles/quadrilaterals; SAX1 axisymmetric shells; B31 and B33 beams, the planar B21 (Timoshenko) and two-/three-node trusses. Encoded reduced,
incompatible-mode and hybrid formulations are assigned to sections. A section mixing full and
reduced hex elements is refused by name instead of being guessed or split.

Names are matched case-insensitively and retain their original spelling. Definitions differing
only in case are refused. An `NSET`, `ELSET` and element `SURFACE` with the same exact
name combine into one FieldCraft set holding nodes, elements and faces, as in the writer. Quoted identifiers must still fit FieldCraft's name rule:
a letter followed by letters, digits, `_` or `-`, up to 64 ASCII characters. Unsupported quoted
spaces/characters and longer names are refused rather than silently renamed. Mesh labels must
fit `1..=99_999_999`.

Comments and headings are ignored. Abaqus sections do not carry a semantic section name;
the importer generates `Section1`, `Section2`, and so on. It does not recover names from comments.
Canonical roundtrip tests compare the supported keyword/data definitions, mesh, physical section
data, and supported linear history, not comment text or unsupported history. Some writer encodings cannot
recover extra metadata: a reduced tet4, for example, is written as C3D4 without a separate
integration marker.

Automatically generated sets, boundary conditions and loads are named `InpAnalysisN`. Input step
names remain the step names, so `*STEP, NAME=Bend` creates a step named `Bend`; step names are
case-insensitive and a name differing only by case from an earlier imported step leaves that step
and all following history unread. Unnamed steps receive `ImportedStepN`, with the number chosen to
avoid every explicit step name in the input (including names in later steps). The generated object
names do not replace the step name. A named node-set target remains its own boundary condition or
load object: rows for that target merge by type and component, while different targets remain
separate and their common-node loads add in the model. Rows addressed by node labels still group
nodes with equal written values or force/moment vectors. A node-label group reuses an input-named
node set when its resolved membership exactly matches, otherwise it reuses another matching set or
creates one; the canonical target spelling is retained in the load identity, so a node-label load
and a set-targeted load remain separate even when they use the same set and vector. The same
node-label definition is reused across later steps. A history row naming a set uses the node
members listed by that set, even when an element set with the same name contributes extra resolved
nodes; a name with only element members is not a node target.

For history state, `OP=NEW` clears a family once and all blocks in that family must use the same
mode; multiple `OP=NEW` blocks therefore accumulate. Concentrated-load `OP=MOD` replaces only
the same target spelling and DOF, while different target spellings add. A node and DOF may be
held through several targets when every prescribed value is zero; introducing a non-zero value
through a second target is unread. Reusing one target modifies it. A type-format boundary
(`ENCASTRE`, `PINNED` or a symmetry label) and a direct-format boundary on the same target and
degree of freedom are different definitions and require `OP=NEW` to change between them; a
type-format change to another type also requires `OP=NEW`. A direct row on a different target is
still governed only by node-overlap and value rules, because that constraint is the same and is
also emitted by the writer. Static state carries forward, frequency and buckling perturbations do not. Frequency
boundary magnitudes remain on the imported frequency step, but are treated as zero only while
checking target overlap; the preceding and following static state keeps its original values. A
buckling step after any general step remains unread, even when that step carried no load. A
`BUCKLE` block without `EIGENSOLVER` is read when its data line holds only the number of modes: the format's default solver for
buckling is not Lanczos, but with that single field the request is the same. An explicitly named
solver other than Lanczos stays unread.

Refused, with their line: a generalized plane strain section without `REF NODE=`, a reference
node that is missing or used by an element, a `REF NODE=` node set of more than one node, a node set
holding a reference node that also names an element set or a surface, and a nonzero initial
angle (the model starts the bounding planes parallel). `OFFSET` on `SAX1` is refused: the shell's nodes are its mid-surface. `SAX2` is refused
until the writer writes it. `REF NODE` on a plane strain element is ignored, as the format states.

## Unread data and refusals

The reply lists unread keywords with their original one-based physical lines. `unknown` holds
the first 100 records; `unknown_count` counts all of them. Read the warnings and this list before
creating an analysis. No unknown text is stored in the model or re-emitted on export.

Unsupported history, contact, coupling and other model extensions are not imported. Every
unsupported keyword inside a step stays reported, even if that keyword is supported at model
level. A semantic history problem (unsupported mapping, missing target, duplicate/conflicting
entry, or non-finite value) leaves that step and later steps unread with a line-numbered warning.
An unsupported model-level boundary leaves all history unread. Nested, unmatched or truncated
step scopes remain lexical errors. Node-based surfaces are reported as unread; they are not
converted into element surfaces.

`INCLUDE`, parts, assemblies and instances are refused. Global `SYSTEM` records are refused
because later Cartesian nodes could otherwise be misread in local coordinates. `NODE, SYSTEM=R`
is accepted; cylindrical/spherical node coordinates are refused. Alternate input files,
coordinate-system transforms, unsupported physical parameters and temperature-/field-dependent
property tables are not silently interpreted as their default variants. A bare valued parameter
such as `TYPE` is an error; `GENERATE` is a flag and must not have a value.

A model-level `*TRANSFORM` stays in the unread report. Concentrated loads and boundary conditions
at its nodes are given in the nodes' local system, which the reader does not convert. A step with
a `*BOUNDARY` or `*CLOAD` row on one of those nodes is therefore left unread, with the steps after
it; a model-level `*BOUNDARY` on one of them leaves all history unread, and so does a `*TRANSFORM`
whose `NSET` is missing or cannot be resolved. Each case gives a line-numbered warning.

A model-level `*BOUNDARY` is accepted only before the first `*STEP`. If it appears after a
successful step, that block and all following steps remain unread and no boundary is added to the
model.

Distributed loads the model cannot represent leave their step and the later steps unread, with a
line-numbered warning: `DSLOAD` types other than `P` (such as `PI`, `PE` or a traction), `DLOAD`
types other than those above (such as `BR`, or a face load `P2` on a solid element), rows on element
labels instead of sets (element pressures take either), an
`AMPLITUDE` or other parameter, `GRAV` with a direction that is not a unit vector, `CENTRIF`
with a negative squared angular velocity or a zero axis, global `BX`/`BY`/`BZ` in an
axisymmetric model, a target set without faces or elements, and a repeated row for the same
target and load type in one step. A distributed load in a frequency step is refused like
`CLOAD`.

Recognized material behaviors keep the current `MATERIAL` context even when they are unread.
This includes `HYPERELASTIC`, `PLASTIC` (in a form it does not read), `POTENTIAL`,
`RATE DEPENDENT`, `SPECIFIC HEAT`, `INELASTIC HEAT FRACTION`, `CONDUCTIVITY`, `EXPANSION`,
`CREEP`, `VISCOELASTIC`, `DAMPING`, `DAMAGE INITIATION`, `DAMAGE EVOLUTION`, `DEPVAR` and
`USER MATERIAL`. Constant elasticity and density before or after them are imported into that
material, and rate-independent `PLASTIC` is imported except when accompanied by `RATE DEPENDENT`
or `POTENTIAL` (which modify the plastic law and leave `PLASTIC` unread too); every unread option
is still reported with its line number. For example, a writer-generated hyperelastic material
retains its density, but
its hyperelastic law is unread and its stiffness is absent. Review and supply the intended
material behavior before solving. No hyperelastic or thermal law is inferred, and no plastic law
beyond the `PLASTIC` forms above.

Another model option or an unrecognized keyword ends material context. A later `ELASTIC` or
`DENSITY` then needs a new `MATERIAL` definition, preventing association across unknown scopes.
The rule follows the "Material data definition" chapter of the public *Abaqus 2025 Materials
Guide*.

Element family/formulation is stored on sections, not on mesh elements. Sectionless elements
therefore produce an explicit warning: the mesh can be inspected, but those physical semantics
are not retained until compatible sections are assigned. T2D-only trusses without a planar
continuum cannot retain the model's required planar context and are refused. Mixing T3D trusses
with a planar continuum is refused rather than silently imposing different constraints. The same
holds for beams: B21 without a planar continuum and B31 with one are refused.

Supported records must remain finite and consistent: missing referenced labels/sets/materials,
overlapping section assignments, invalid connectivity/faces and unrepresentable section shapes
are refused with line numbers. This reader does not promise that an arbitrary imported mesh is
ready to solve. Add the history that was left unread through normal commands, then run Check
Model.

### Information not recoverable from the deck

The writer expands a model `Total` force into a value at each node when it writes the deck. The
reader therefore groups nodes by their written per-node values and does not infer that they came
from one total load. Small floating-point spelling differences can create separate objects: the
beam example's one written load can read back as six loads because values such as
`-6.249999999999999` and `-6.249999999999998` are distinct. They produce the same solve, but the
reader preserves the values instead of guessing a total-load intent.

## Bounds and automation

Files are checked against the session's read roots and capped at 512 MiB (`MAX_INPUT_BYTES`;
the text is read once and the parser borrows its lines, so a deck at the cap needs roughly two to
three times that in memory before the model is built) and at 16 million keyword and data
records. Nodes, elements and
set and surface memberships are capped by the session's import limits, the same ones the
orphan-mesh import uses, so a host or test with a smaller budget is refused at once. Physical
lines are capped at 256 bytes; logical keyword continuation, total record count, property-value collection,
set expansion/work and nesting are bounded separately. A short malicious range cannot allocate
an enormous set. History entries use the same global set-member and expansion-work cap; if one
step would exceed the model's definition limit, that step and later steps remain unread. Input must
be UTF-8 with ASCII keyword/data records. The parser has no filesystem access and builds for wasm;
browser files still pass through the existing host file store.

The format implementation is independently written from Dassault's public keyword documentation
and FieldCraft's original writer/model mappings. Tests use original handwritten decks and
FieldCraft-generated decks, never a commercial CAE program's output or a vendor example model.

## Format references

The syntax and supported options follow Dassault Systemes' public documentation, cited by title
and version: the "Input syntax rules" chapter of the *Abaqus 2017 Analysis User's Guide*, and
the `*NODE`, `*ELEMENT`, `*NSET`, `*SURFACE`, `*ELASTIC` and `*SOLID SECTION` entries of the
*Abaqus 2017 Keywords Reference Guide* and its `*BEAM SECTION` entry in the 2025 edition.
Generalized plane strain and axisymmetric shells follow the `*SOLID SECTION` and `*SHELL SECTION`
entries (`REF NODE`, the data lines) of the *Abaqus 2016 Keywords Reference Guide* and §28.1.3
"Two-dimensional solid element library" and §29.6.9 "Axisymmetric shell element library" of the
*Abaqus 2016 Analysis User's Guide*.

The analysis history follows the `*STEP`, `*STATIC`, `*FREQUENCY`, `*BUCKLE`, `*BOUNDARY`,
`*CLOAD`, `*DLOAD`, `*DSLOAD` and `*TRANSFORM` entries of the *Abaqus 6.11 Keywords Reference Manual* and these
sections of the *Abaqus 6.11 Analysis User's Manual*:

| Rule | Source |
| --- | --- |
| Model data ends at the first `*STEP`; a model-level `*BOUNDARY` after it is not model data | 1.3.1 "Defining a model in Abaqus" |
| Step names and other labels are case-insensitive | 1.2.1 "Input syntax rules" |
| `OP=MOD` (default) modifies or adds; `OP=NEW` releases every definition of its kind; one step uses one `OP` per kind | `*BOUNDARY`, `*CLOAD`, `*DLOAD` and `*DSLOAD` entries (the last two as the own choice below); 32.3.1, "Removing boundary conditions"; 32.4.1, "Modifying loads" |
| A general step starts from the last general step; a perturbation step's conditions and loads do not affect later steps | 6.1.2 "General and linear perturbation procedures"; 32.3.1, "Boundary condition propagation"; 32.4.1 |
| Loads on one target in one step add; a later step redefines a load only through the same target spelling; a node loaded through a set and by its label receives the sum | 32.4.1, "Modifying loads" |
| A boundary condition is modified only through the target it was given on | 32.3.1, "Modifying boundary conditions" |
| A type-format and a direct-format condition on one degree of freedom conflict in model data | 32.3.1, "Using the type format" |
| Loads and boundary conditions at a transformed node are in its local system | 2.1.5 "Transformed coordinate systems" |
| `GRAV` gives a magnitude and a direction; `CENTRIF` gives the square of the angular velocity, a point on the axis and the axis direction; `BX`, `BY` and `BZ` are body forces per unit volume in the global directions | `*DLOAD` entry; 32.4.3 "Distributed loads" |
| `P` on an element-based surface is a pressure on its faces | `*DSLOAD` entry; 32.4.3 |
| `*BUCKLE` defaults to `EIGENSOLVER=SUBSPACE`; its data line starts with the number of eigenvalues; its base state is the end of the last general step | `*BUCKLE` entry; 6.1.2 |

These rules are FieldCraft's own conservative choices, not statements of the documentation:

- A degree of freedom held at zero through several targets is read, because the writer emits it
  for a clamp and a symmetry plane that share nodes; a non-zero value through a second target
  stays unread.
- The type-format and direct-format conflict, and a change from one boundary type to another,
  apply to history data too: changing between them needs `OP=NEW`.
- A frequency step's boundary magnitudes count as zero when checking target overlap.
- A buckling step after any general step stays unread, with or without loads, because a
  FieldCraft buckling step has no preloaded base state.
- A `*BUCKLE` without `EIGENSOLVER` is read only when its data line holds just the number of
  modes, where the subspace and Lanczos requests coincide.
- An unnamed step is named `ImportedStepN`, avoiding every step name in the input.
- A `GRAV` direction must be a unit vector within 8ε (the writer's normalisation errs by about 3.5u and the reader's norm by about 2.5u, with u = ε/2: about 3ε in all); any other
  direction is left unread rather than normalised.
- A body force on one set in one step is one load: `BX`, `BY` and `BZ` rows for the same set
  combine into one vector, a component given in an earlier step keeps its value under `OP=MOD`,
  and a component never given is zero.
- `OP=NEW` on `*DLOAD` releases the element pressures and the body loads; on `*DSLOAD` it releases the
  surface pressures. One does not release the other's loads (the documentation does not state the
  interaction).
- A repeated `DSLOAD` or `DLOAD` row for the same target and load type in one step is left
  unread instead of summed or overwritten.
- Gravity and centrifugal loads are read on the named set, also when the writer expanded a
  whole-model load into one row per section set.
