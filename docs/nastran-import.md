# Read a Nastran bulk data deck

`deck.read` with `"format": "nastran"` turns a bulk data deck for linear statics (`SOL 101`) or
normal modes (`SOL 103`) into a new model:

```json
{"command":"deck.read","params":{"format":"nastran","path":"part.bdf","units":"mm-t-s-N-MPa"}}
```

A deck has no units of its own: `units` states the consistent system its numbers are in (default:
the display preset), and they are stored in SI. When a `$ units:` comment of our writer says another
system, the reply warns. A file without `BEGIN BULK` is read as bulk data alone, without steps.

## What is read

| Entries | Become |
|---|---|
| `GRID`, `CORD2R`, `CORD2C`, `CORD2S` | nodes at their global positions; permanent constraints become a boundary condition in every step |
| `CTETRA` (4, 10), `CPENTA` (6), `CPYRAM` (5, 13), `CHEXA` (8, 20), `CTRIA3`, `CQUAD4`, `CTRIA6`, `CQUAD8`, `CBAR`, `CBEAM`, `CROD` | elements |
| `PSOLID`, `PSHELL`, `PBAR`, `PBARL`, `PBEAM`, `PBEAML`, `PROD` | one section per property, and per shell offset where its elements differ |
| `MAT1` | isotropic materials with their density |
| `SPC`, `SPC1`, `SPCADD` | boundary conditions, one per pattern of held or prescribed values |
| `FORCE`, `MOMENT`, `PLOAD4`, `GRAV`, `RFORCE`, `LOAD` | loads, scaled as the combination says; `PLOAD4` names a pyramid's triangle by the two ends of its edge on the base (G1, G3), and its base by G1 alone |
| `RBE2`, `RBE3` (one weight, components 123) | couplings with a reference point, when no element holds that grid |
| `CONM1`, `CONM2`, `CELAS2`, `CDAMP2` | point masses, springs and dashpots |
| `EIGRL` and the case control `SPC`, `LOAD`, `METHOD`, `SUBTITLE` | a static or frequency step per `SUBCASE` |

Small, large and free fields may be mixed. Names come back from the comments our writer puts before
materials, sections, couplings, reference points and loads; other decks get names from the entry and
its number, such as `MAT1-3`.

The property, not the element, says whether a beam has shear flexibility: with a `PBAR` without
shear factors (blank or zero) or a `PBEAM` with both zero, a `CBAR` or `CBEAM` is an Euler–Bernoulli
beam; with any other it is a Timoshenko beam (a blank `PBEAM` factor is 1). `PBAR` and `PBEAM` give
a general profile. An `SPCADD` is used in place of an `SPC` or `SPC1` set of the same number.

## What is not read

Nothing is left out silently. Every entry or case control command that is not read is in the reply's
`unknown`, with its line (the first 100, those that affect first; `unknown_count` counts them all);
`affects` is true when it changes the stiffness, mass, supports or loads
(`MPC`, `CBUSH`, `PCOMP`, `MAT8`, `INCLUDE`, beam pin flags and offsets, displacement systems on
`GRID`, and any `PARAM` not known to leave the results alone, such as `INREL`, …). A deck with such an entry is refused and the current model stays as it is, because its
results would not be the deck's. To take the mesh and the rest anyway, set `"incomplete": true` and
add what is missing by hand.

Two things are outside that list. Case control commands that only ask for output or give text
(`DISPLACEMENT`, `STRESS`, `TITLE`, …) are ignored. A `SOL 103` deck without `PARAM,COUPMASS` of 0 or
more asks for lumped mass: it is read with a warning, and a frequency solve uses consistent mass
unless given `"mass": "lumped"`.

A repeated number, a missing grid, property or material and a field that is no number are errors with
the line they are on.
