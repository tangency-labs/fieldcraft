# Web on a rigid flange by a seam weld (interaction.weld.seam)

A web w = 10 wide, h = 20 high and t = 2 thick (four quad4 shells) stands g = 1 over a flange of 3 × 3 quad4 shells,
all of whose nodes are held; E = 210 000, ν = 0, any consistent units. Nothing joins the two but the seam weld of throat
a = 3 that `interaction.weld.seam` runs along the web's foot, under which no node of the flange lies. A force F = 100
pulls the web's top up and a moment M = 100 turns it about the seam. The web and the weld are two plates in series.

## Running it

```sh
cargo xtask oracle --case seam-welded-web
cargo xtask oracle --bless seam-welded-web   # only after the case passes
```
