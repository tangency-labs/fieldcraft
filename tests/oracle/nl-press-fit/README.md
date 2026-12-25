# A shaft pressed into a hub: interference fit, axisymmetric (implicit mortar contact)

A hollow steel shaft (E = 210 000 MPa, ν = 0.3, radii a = 10 and b = 30 mm) in a hub (b to
c = 60 mm), 10 mm long, with an interference of δ = 0.03 mm on the radius. Every node keeps its
place along the axis, so that the parts are in plane strain and Lamé's solution for the built-up
cylinder holds:

    p = E/(1 − ν²) · δ (b² − a²)(c² − b²) / (2 b³ (c² − a²)) = 79.121 MPa

Two fits are solved at once, one above the other: `length` is drawn with the parts touching and
given δ as a length, with friction μ = 0.15; `mesh` is drawn δ/2 beyond the joint on both sides and
takes the overlap. The shaft has 120 × 4 quad4, the hub 180 × 6, so the nodes along the joint do not
match. The step `Press` presses them in; `Pull` continues from it, holds the fits and moves the
shaft of `length` along the axis as a whole by 0.002 mm, until all of the joint slides and carries
2 π b L μ p.

The stresses at the joint are read at the node of the part itself (a node of each lies at the same
place).

Refinement (radial elements of shaft and hub; error against the reference):

| | 30, 45 | 60, 90 | 120, 180 (the case) |
|---|---|---|---|
| pressure, `length` | +0.0103 % | +0.0026 % | +0.0006 % |
| pressure, `mesh` | +0.1005 % | +0.0927 % | +0.0908 % |
| hoop stress, hub at the joint, `length` | +1.29 % | +0.65 % | +0.33 % |
| hoop stress, shaft at its bore, `length` | +2.21 % | +1.18 % | +0.61 % |
| hoop stress, shaft at the joint, `length` | −0.17 % | −0.08 % | −0.04 % |
| displacement of the hub's outside, `length` | +0.0038 % | +0.0010 % | +0.0002 % |
| force the shaft slides at | +0.0103 % | +0.0026 % | +0.0006 % |

The pressure of `length` converges with the square of the element size, the stresses at the
surfaces with its first power. `mesh` settles 0.09 % above the reference: its parts are drawn
beyond the joint, which Lamé's solution has at one radius.
