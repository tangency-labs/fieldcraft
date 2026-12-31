# Read an LS-DYNA keyword deck

`deck.read` reads one implicit linear static case of a solid model:

```json
{"command":"deck.read","params":{"format":"lsdyna","path":"part.k","units":"mm-t-s-N-MPa"}}
```

It reads the part of the format that `deck.write` produces for such a model, with the records in
any order. The meaning of each keyword is from the public LS-DYNA Keyword User's Manual (R14).

A keyword deck states what is solved, so the reader leaves nothing out. A keyword it does not
know, a value in a field it does not use, or a reference to something the deck does not define is
an error that gives the line. The new model is complete before it replaces the current one: after
an error the model, results, undo history and unsaved work are as they were.

## What is read

| Keyword | Becomes |
|---|---|
| `*KEYWORD long=y` | Required: fields are 20 columns wide |
| `*CONTROL_UNITS` | Checked against `units` |
| `*TITLE` | The step's name |
| `*NODE` | Nodes, with their numbers |
| `*ELEMENT_SOLID`, `*ELEMENT_SOLID_H20` | tet4, tet10, pyramid5, wedge6, hex8 and hex20 elements, with their numbers |
| `*PART`, `*SECTION_SOLID`, `*HOURGLASS` | An element set and a section per part |
| `*MAT_ELASTIC` (`*MAT_001`) | An isotropic elastic material with its density |
| `*SET_NODE_LIST` | Node sets |
| `*BOUNDARY_SPC_SET`, `*BOUNDARY_SPC_NODE` | Boundary conditions that hold directions at zero |
| `*LOAD_NODE_SET`, `*LOAD_NODE_POINT`, `*DEFINE_CURVE` | A force on each node |
| `*CONTROL_IMPLICIT_GENERAL`, `*CONTROL_IMPLICIT_SOLUTION`, `*CONTROL_TERMINATION` | A static step: `IMFLAG` and `NSOLVR` must be 1 |
| `*DATABASE_BINARY_D3PLOT`, `*DATABASE_SPCFORC`, `*DATABASE_EXTENT_BINARY` | Checked, not kept: they choose output only |
| `*END` | Required, so that a deck cut short is noticed |

The `_TITLE` and `_ID` forms are read where the manual has them. A section's `ELFORM` and
hourglass control become the formulation that FieldCraft writes with those values. Other values
are refused, because they are another element.

Included files, parameters, several cases (`*CASE`), other materials, contact, segment sets,
pressure, gravity, moments, prescribed motion, couplings, shells and beams are not read.

To see what a deck becomes without replacing the model, use `deck.check`
([guide](abaqus-import.md#check-a-deck-before-reading-it)).

## Loads

The case is linear, so the result at the end time follows from the loads at that time. Each force
is its scale factor times its curve at `ENDTIM`, after the curve's own scales and offsets. A curve
that does not reach the end time is refused: it is not extrapolated. If the deck takes several
increments, a warning says that only the end is kept.

Rows on one node set under one keyword are one force. Rows on single nodes add up at each node, and
the nodes with the same total become one force on a new set.

## Units

A deck's numbers have no units of their own. Choose the consistent system in `units`; without it
the display system's preset is used. If the deck has `*CONTROL_UNITS` and it differs, the read is
refused and the error names the matching preset. If it has none, a warning says which system was
used.

## Numbers and names

Node and element numbers are kept. Parts, materials and node sets are named by their titles, since
the model has names where the deck has numbers. A title that cannot be a name is changed to the
nearest that can, and equal titles get a number. `names` in the reply lists the first 100 as
`{kind, id, name}`, and `names_count` says how many there are.
