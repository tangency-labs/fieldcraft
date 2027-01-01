# Portal frame with fixed bases, sketch meshed by `mesh.line.generate`

Three straight lines of a SolidCraft sketch (`design.json`, in millimetres): a column from (0, 0) to
(0, 2000), a beam from there to (2000, 2000), and a column down to (2000, 0). `mesh.line.generate`
meshes them as `beam3` elements, four per curve (`recipe.json`). The bases are fixed, and a horizontal
force H = 10 N acts at the top-left joint, in the plane of the frame.

Square 20 mm section (I = 20⁴/12 mm⁴), E = 200000 MPa, ν = 0.3, in mm, N and MPa. The columns and the beam have the same
EI and the lengths h = L = 2000 mm.

## Closed form

Let K = 2EI/h and β = 2EI/L. Slope-deflection, with θ the joint rotation and ψ = Δ/h the chord
rotation of each column:

- column moments: M_BA = K(2θ_B − 3ψ), M_AB = K(θ_B − 3ψ); the right column likewise;
- beam moments: M_BC = β(2θ_B + θ_C), M_CB = β(θ_B + 2θ_C).

Joint equilibrium (no applied joint moments) gives θ_B = θ_C = θ, with θ(2K + 3β) = 3Kψ.
Horizontal equilibrium of the beam level, two column shears: H = 2K(6ψ − 3θ)/h. Eliminating θ:

  Δ = H h² (2K + 3β) / (6K (K + 6β)).

For h = L, K = β = 2EI/h, so Δ = 5 H h³ / (84 EI). With EI = 200000 · 13333 = 2.6667·10⁹ N·mm²
h = 2000 mm and H = 10 N, Δ = 1.78571 mm (`expected.json`, 1 % band).

Checks: a rigid beam (β → ∞) gives H h³/(24 EI) = 1.25 mm, so this case does check the beam's
flexibility. Axial strain from the overturning couple (H h / L = 10 N in the columns) moves the joint
by about 0.01 %, and shear by about 0.03 %, both below the band.

## Source

Slope-deflection method for sway of frames with fixed bases: A. Kassimali, *Structural Analysis*, 5th ed.,
Cengage 2015, §15.5 (Analysis of Frames with Sidesway), p. 625. The closed form above is derived here
from that method.
The mesh is our own sketch; no reference values come from another product.
