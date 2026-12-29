# Fillet weld throat under longitudinal shear

A 20 × 5 × 5 mm patch of four Hex20 cubes carries a uniform shear field. The 20 mm
root follows +X. From the origin the throat ends at (0, 5, 5) mm, the midpoint of the
face of an equal-leg fillet with leg z = 10 mm. Its area is zL/√2 = 100√2 mm² and
the oriented normal is n = (0, 1, −1)/√2.

Set q = 60 MPa. Apply +q along X on the high Y and low Z faces and −q on the other
two side faces. The end at x = 20 mm carries the complementary traction (0, q, −q).
The fixed end at x = 0 admits the exact displacement (0, qx/G, −qx/G), where G is
the shear modulus. Thus σxy = q, σxz = −q and every other component vanishes.

The throat traction σ n = (√2 q, 0, 0) acts entirely along the root. The nominal shear
and τ∥ are both √2 q and the directional equivalent is √6 q. Cutting the block at the
throat leaves two side faces carrying q each on area 100 mm² on one side of the cut.
Their total F = 12000 N balances the integrated force.

The field is affine in displacement and constant in stress. Hex20 interpolation and
Simpson integration are exact at this resolution and on refinement. The patch-test
tolerance allows 1e-9 relative round-off, scaled by q for each zero component.

The nominal shear uses the exact throat altitude in the formula from R. G. Budynas
and A. M. Sadegh, *Roark's Formulas for Stress and Strain*, 9th ed., McGraw-Hill
Education, 2020, Sec. 19.2, pp. 725–726, Eq. (19.2-2). The directional combination
follows EN 1993-1-8:2005 §4.5.3.2.
