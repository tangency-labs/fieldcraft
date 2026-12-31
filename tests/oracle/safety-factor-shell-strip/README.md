# Factor of safety of a shell strip in tension and bending (results.safety_factor)

A strip b = 10 mm wide, 10 mm long and t = 1 mm thick of one quad4 shell, clamped at one end, E = 210 GPa, ν = 0 and
a yield strength of 240 MPa. A force N = 1000 N and a moment M = 100 N·mm on the other end add up to 160 MPa on the
bottom face, where the top one, which the contour draws, has 40 MPa.

## Running it

```sh
cargo xtask oracle --case safety-factor-shell-strip
cargo xtask oracle --bless safety-factor-shell-strip   # only after the case passes
```
