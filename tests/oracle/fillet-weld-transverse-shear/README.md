# Fillet weld throat under transverse pull

This constant-stress patch isolates the traction integration from local stresses at a weld toe.
The equal legs have size z = 10 mm and the root runs 20 mm along +X. The throat runs from
the root to the middle of the weld face at (0, 5, 5) mm. Its thickness is a = z/√2 and
its area is 100√2 mm². The local directions are n = (0, 1, −1)/√2, t = (0, 1, 1)/√2
and l = (1, 0, 0).

Four 5 mm Hex20 cubes span the root. Symmetry on the three coordinate planes permits
Poisson contraction. A total F = 12000 N on the high Y face, distributed with the
face shape functions, gives uniform σyy = 120 MPa. Thus σ n = (0, 120/√2, 0) MPa.
Its projections on n and t are both F/(zL) = 60 MPa and its projection on l vanishes.
The magnitude is √2 F/(zL), the directional equivalent is 2 F/(zL) and the integral
of the traction has magnitude F.

Hex20 represents the affine displacement exactly. Both Simpson integrations are exact for
a constant, so refinement leaves the reference unchanged. The relative tolerance is the
patch-test round-off allowance of 1e-9, scaled by F/(zL) for a vanishing component.

The nominal throat follows R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical
Engineering Design*, 11th ed., McGraw-Hill Education, 2020, Ch. 9, Sec. 9-2, Eq. (9-3).
The directional combination follows EN 1993-1-8:2005 §4.5.3.2.
