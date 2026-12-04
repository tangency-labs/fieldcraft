# Thick-walled cylinder under internal pressure on a grid (Lamé)

The cylinder of `lame-cylinder` with no mesh: a quarter of a tube a = 10, b = 20, 5 long, built
with SolidCraft from `design.json`, with symmetry on its two cuts and on both ends (plane
strain) and the internal pressure p = 100 on the bore (E = 210000, ν = 0.3). Lamé:
u_r = (1 + ν)a²p/(E(b² − a²)) ((1 − 2ν)r + b²/r), σ_θ(a) = p(b² + a²)/(b² − a²).

`solve.static.grid` solves it with nothing given but the points to read at: cells of a
twentieth of the body's diagonal (1.44, seven across the wall) of degree 3, the surface as
triangles within 0.0009 of the faces. The quarter is pushed by p a L = 5000 along x and along y
whatever the facets of the bore are, since they project onto the cuts exactly; the two cuts
carry it.
