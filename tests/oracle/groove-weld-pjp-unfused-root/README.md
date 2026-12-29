# Single-sided partial penetration butt weld with an open root slit

Two 12 mm thick plates of width L = 12 mm end at x = 21 and 27 mm.
The weld bridges the gap only for 6 ≤ z ≤ 12 mm. It shares nodes with both
plates over this upper half. Below z = 6 mm the two free surfaces are 6 mm
apart, with no elements or ties between them. The engine test checks that
sampling across the full thickness encounters this void. The assessment
runs along −Y at x = 24 mm. Depth runs from the fused root at z = 6 mm to
z = 12 mm, giving a +X section normal.

A uniform 10 MPa end traction pulls the right plate along +X. The left end
is fixed. Cutting the right plate free gives the following section resultants.

- N = 10 × 12 × 12 = 1,440 N. The fused depth E = 6 mm gives N/(EL) =
  20 MPa, twice the gross-section stress.
- The load line at z = 6 mm lies e = 3 mm below the ligament centroid.
  M = Ne = 4,320 N·mm adds tension at the root. The linearised bending
  stress is 6M/(E²L) = 60 MPa, so km = 1 + 6e/E = 4.

## What the mesh verifies

Poisson's ratio is zero so the solution is uniform along the width. The
two plates use fully integrated hex20 elements. The rectangular ligament
uses reduced hex20 elements. The eight Gauss stresses in each element
determine its trilinear extrapolation exactly. At the element midplane,
this field equals its axial average. Simpson integration there preserves
both the mean and the first moment from the Gauss rule.
Agreement to roundoff relies on ν = 0 eliminating Poisson-induced anticlastic
bending, whereas at ν = 0.3 with full ligament integration the same coarse
mesh gives 1,453.5 N, a discretisation error of about 1% in axial force.

For axial equilibrium, take a virtual translation of the right plate
that ramps linearly from zero to one across the central column of weld elements.
For moment equilibrium, measure ξ from the left edge of that column and use
(ξ(9 − z), 0, ξ²/2). The only strain is εxx = 9 − z. The displacement
vanishes at the left edge and continues as a rigid rotation plus
translation to the right. Both test fields are representable by hex20, so discrete
virtual work fixes the force and first moment even near the open slit.

The engine tests double the axial divisions in each plate from four to
eight, the width divisions from one to two, and refine the weld from one to
three axial divisions. Both meshes check force, membrane stress, moment,
root bending and magnification to 1e-8 relative. The fixture freezes
the recovered 3D values. These checks concern the linearised section
stresses. Local notch stresses at the two slit corners are outside the
scope of this case.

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
