# Complete penetration butt weld in tension and bending

The joint at x = 24 mm spans the full 12 mm thickness of a 48 × 12 × 12 mm
prism. The plates and weld have the same elastic properties, so one conforming
hex20 block represents the continuous joint. The root runs along −Y and the
depth along +Z, giving a +X section normal.

The left end is fixed. On the right, a uniform 16 MPa pull and a linearly
increasing counterpressure give σxx = 16 − z MPa with z in mm. The hydrostatic
load supplies the exact gradient of 1 MPa/mm. Its density and acceleration
are each set to one in the model units. With Poisson's ratio zero and
Young's modulus Y in MPa, the displacements in mm are

- $u_x = x(16 - z)/Y$
- $u_y = 0$
- $u_z = x^2/(2Y)$

This field satisfies the clamp and has zero shear. A rectangular hex20
represents it exactly. The fused depth E and length L are both 12 mm.
The applied traction has mean 10 MPa and root bending component 6 MPa.
Integration gives N = 1,440 N and M = σb E²L/6 = 1,728 N·mm. The linearised
root and face stresses are 16 and 4 MPa. The structural magnification is
16/10 = 1.6 and the effective transverse factor is 1.6/1.30.

The engine tests exercise four and eight axial divisions. The stress is
linear through the depth and constant along the root, so both Simpson
integrals are exact through the first moment. The relative tolerance of
1e-8 allows for round-off in solving and recovering stresses.

## References

- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*,
  11th ed., McGraw-Hill Education, 2020, §9-2, Eq. (9-1).
- R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*,
  9th ed., McGraw-Hill Education, 2020, §19.2, p. 726, Eq. (19.2-1).
- ASME Boiler and Pressure Vessel Code, Section VIII, Division 2, Part 5,
  Annex 5-A, ¶5-A.4, stress integration.
- A. Hobbacher, *Fatigue Design of Welded Joints and Components: Recommendations
  of IIW Joint Working Group XIII-XV*, Abington Publishing, 1996, §3.8.2
  and Table {3.8}-2.
