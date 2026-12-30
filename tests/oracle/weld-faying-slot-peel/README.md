# Stadium slot weld in tension and bending

Clamp the base of a 20 × 10 × 20 mm brick at z = −10 mm. Apply a linear
normal traction σ_zz = 18 + 1.5x MPa (x in mm) to the top at z = 10 mm.
Integrating this traction against a bilinear face shape function gives the
consistent load at each corner, (200/4)(18 ± 1.5 × 10/3) N. The two nodes at
x = −10 mm each receive 650 N and those at x = 10 mm each receive 1150 N.

For ν = 0, put h = z + 10 mm. The displacement field
u_z = (18 + 1.5x)h/E, u_x = −1.5h²/(2E), u_y = 0 produces that same axial
stress throughout the brick with no shear. A single hex8 with incompatible
modes represents the bilinear axial displacement and the quadratic transverse
term exactly. The latter combines a linear interpolant with the internal
1 − ζ² mode. This makes the recovered stress linear in x at the midsection.

At z = 0, take u along X and v along Y. The slot has radius R = 3 mm and
straight length c = 10 mm. Integrating over the rectangle and the two end
halves, with the half disks shifted by ±c/2, gives

- A = 2cR + πR² = 60 + 9π mm².
- I_vv = ∫ x² dA = Rc³/6 + πc²R²/4 + 4cR³/3 + πR⁴/4 = 860 + 981π/4 mm⁴.
- N = 18A and M_v = −1.5 I_vv. The reported bending magnitude is 1.5 I_vv.
- The elastic tensile peak is N/A + |M_v| × 8/I_vv = 30 MPa. The independent
  FE peak must also reach 30 MPa at x = 8 mm. The tip has zero integration
  weight and lies between the angular Gauss stations.

See Althouse et al., *Modern Welding*, 12th ed. (2020), Ch. 3, pp. 49, 58–59
for slot geometry, Budynas and Sadegh, *Roark’s Formulas for Stress and
Strain*, 9th ed. (2020), §19.2, pp. 725–727 for superposition, and Wilson
et al., *Incompatible displacement models* (1973), pp. 43–57 for the brick.
