# A sheet held by one spot weld

Two 10 × 10 sheets of 4 × 4 quad4 shells, 1 thick and 1.5 apart (E = 210 000, ν = 0.3, any consistent units), joined at
their middle by one spot of diameter 5 that `interaction.weld` makes from a position between them. The lower sheet is
held; a force (10, 0, 10) is spread evenly over the upper one's nodes, so its resultant acts at the nugget's upper end.
By equilibrium the nugget carries F = 10 along it and F = 10 across it there, with no moment, so the point at that end
moves as the end of a Timoshenko cantilever of length 1.5 does, however the sheet bends.

## Running it

```sh
cargo xtask oracle --case spot-welded-sheets
cargo xtask oracle --bless spot-welded-sheets   # only after the case passes
```
