# Two blocks held together by a bolt

Two unit cubes (one hex8 each, E = 210 000, ν = 0.3, any consistent units), one unit apart along z, joined by nothing
but a bolt of diameter 0.5 that `interaction.bolt` runs from the upper one's top face to the lower one's bottom face,
L = 3. The lower cube is held; a uniform traction (10, 0, 10) pulls and shears the upper one's top face, right where the
head bears. By equilibrium the shank carries F = 10 along it and F = 10 across it at the head, with no moment there, so
the head's point moves as the end of a Timoshenko cantilever does.

## Running it

```sh
cargo xtask oracle --case bolted-blocks
cargo xtask oracle --bless bolted-blocks   # only after the case passes
```
