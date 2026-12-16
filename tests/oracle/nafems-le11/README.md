# NAFEMS LE11 solid cylinder/taper/sphere under a temperature field

Our model of the published problem, as an axisymmetric section (X radial, Y axial; millimetres in
the recipe): a hollow body of revolution whose inner surface is a sphere of radius 1 m from A
(r = 1, z = 0) to 45°, then a cylinder of radius 0.7071 m up to z = 1.79 m; whose outer surface is
a sphere of radius 1.4 m from B (r = 1.4, z = 0) to z = 0.7 m, then a cone to r = 1 m at
z = 1.39 m, then a cylinder of radius 1 m up to z = 1.79 m. E = 210 GPa, ν = 0.3,
α = 2.3·10⁻⁴ /°C from 0 °C; u_z = 0 on z = 0 and on the top face. The temperature
T = (x² + y²)^½ + z (°C, metres) is r + z in the section, given as a `temperature_field` load
(`x + y`, written in metres and °C).

Four quad8 blocks (the spherical zone, the zone up to the inner sphere's end, the cone and the
cylinder), 64 divisions through the wall. σ_zz at A on refinement:

| divisions through the wall | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|---|---|---|
| σ_zz at A (MPa) | −95.29 | −100.57 | −102.93 | −104.35 | −105.04 | −105.36 | −105.52 | −105.59 |

The change halves with each doubling (first order: A is where the inner sphere meets the held
plane, and the stress there is a nodal average at a corner), so the converged value is
**−105.67 MPa, 0.64 % from the published −105**, which is given to three figures. The 64
divisions used leave about 0.15 MPa (0.15 %) of mesh error, well inside the 1 % tolerance.
