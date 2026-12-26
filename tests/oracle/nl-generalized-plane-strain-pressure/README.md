# Follower pressure round a neo-Hookean generalized plane strain section

A prism 10 × 5 mm in section and 2 mm between its bounding planes (E = 10 MPa, ν = 0.3 for the shear and bulk
moduli), under a pressure p = 1 MPa on its sides, its bounding planes parallel and free to move apart. It thins by
6.4 % and lengthens by 5.0 %, and the pressure acts on the sides' current area: their width and
the current length t λz between the planes. A pressure kept on the length t would leave p/λz. Quad8 elements, 2 × 1.

## Running it

```sh
cargo xtask oracle --case nl-generalized-plane-strain-pressure
cargo xtask oracle --bless nl-generalized-plane-strain-pressure   # only after the case passes
```
