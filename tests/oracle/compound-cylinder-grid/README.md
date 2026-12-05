# Compound cylinder of two materials under internal pressure on a grid (Lamé)

Two tubes, one in the other, solved as two bodies with no mesh: a quarter of a steel tube
a = 10 to c = 15 (E = 210000, ν = 0.3) in a quarter of an aluminium tube c = 15 to b = 20
(E = 70000, ν = 0.33), 5 long, built with SolidCraft from `design.json` as two separate bodies.
Both have symmetry on their two cuts and on both ends (plane strain); the internal pressure
p = 100 acts on the bore, and the steel tube's outside slides on the aluminium tube's inside
(bond `fit`, `"grip": "sliding"`), held across the cylinder they share.

Each tube is Lamé's, u_r = A r + B / r, with constants of its own; the four follow from
σ_r(a) = −p, σ_r(b) = 0, and the radial displacement and the radial stress being the same in
both at c (Timoshenko and Goodier, the thick-walled cylinder and the built-up cylinder). The
pressure is axisymmetric, so the cylinder carries no shear: sliding and bonded tubes have the
same solution. Here the tubes press on each other with q = 11.339, and the steel tube carries
the hoop stress σ_θ(a) = 219.18 where a single steel tube from a to b would carry 166.67.

`solve.static.grid` solves it with nothing given but the points to read at: each tube on a grid
of its own, cells of a twentieth of its diagonal, of degree 3, its surface as triangles within
the default tolerance; the bond's tolerance is twice the larger of the two. The quarter is
pushed by p a L = 5000 along x and along y whatever the facets of the bore are, since they
project onto the cuts exactly; the cuts of the two tubes carry it.

## Refinement

The case with `cell_size` given for both tubes, degree 3, each quantity's error against Lamé's:

| cells | u_r(a) | u_r(c) | u_r(b) | σ_θ(a) | σ_θ(b) |
|---|---|---|---|---|---|
| default (1.09 and 1.44) | −0.0050 % | −0.0045 % | −0.0044 % | −0.38 % | −0.022 % |
| 1.0 | −0.0045 % | −0.0046 % | −0.0044 % | −0.32 % | +0.016 % |
| 0.85 | −0.0038 % | −0.0022 % | −0.0018 % | −0.75 % | +0.20 % |
| 0.75 | −0.0014 % | −0.0006 % | −0.0005 % | −0.53 % | +0.17 % |

The displacements converge, each well inside its 0.1 %. The stresses are the derivative of
the polynomial of the cell the point is read in, on the surface, where the surface cuts the
cell: how much of that cell is material changes with the cell size, and the stress with it. So
they move by a few tenths of a percent from one size to the next rather than converge; each
stays inside its 1 %, σ_θ(a) by the least at 0.85. At 0.75 the factor of the two tubes does not
fit and the system is iterated on (42 iterations), so the reaction balances the pressure to the
iteration's tolerance (2e-6) rather than to rounding; below 0.75 the stiffness passes the
solver's cap on its entries.
