# Partial penetration with an open root and an opposite fillet

The topology follows Althouse et al., Fig. 3-31C/D. A single-sided partial
joint penetration (PJP) groove and an opposite ¼ inch (6.35 mm)
equal-leg fillet carry one tensile load. The model represents the
effective load paths with two solid Hex20 strips between rigid end
plates. The plates are idealised by the fixed end at x = 0 and a
kinematic coupling at x = 12.7 mm. Only the right reference point is
loaded. Its rotations are free, so the solve determines the force split.

Let h = 3.175 mm and L = 12 mm. The groove occupies h ≤ z ≤ 2h and
the reinforcement −h ≤ z ≤ 0. The slit 0 < z < h is open along the
entire span. There are no elements, ties or shared nodes across it.
The groove cut at x = 6.35 mm runs from z = h to 2h along a −Y root.
On the other side of the slit a +Y root at z = 0 starts a 45° throat
with (Δx, Δz) = (h, −h). Its thickness is √2 h. Both normals point
towards the loaded end.

## Independent section solution

The projected strips have equal areas hL. Their combined centroid is
z₀ = h/2. By the parallel-axis theorem, A = 2hL and
I = 2L(h³/12 + h³) = 13Ah²/12 about the centroidal Y axis.
A force F = 762 N along +X at z = 0 has eccentricity e = −h/2.
The stress satisfying axial and moment equilibrium is

    σxx(z) = F/A + Fe(z − z₀)/I = 10 − (60/13)(z − z₀)/h MPa.

- At the groove centroid z₀ + h the mean is 70/13 MPa. Bending adds
  30/13 MPa at the root, giving 100/13 MPa there, km = 10/7 and
  km,eff = (10/7)/1.30 = 100/91. The same force through only this
  ligament would require 20 MPa membrane stress.
- The other centroid is z₀ − h. Mean axial stress is 190/13 MPa.
  Resolving traction on the inclined plane gives equal normal and
  transverse components of 95/13 MPa, zero longitudinal shear and a
  directional equivalent of 190/13 MPa.
- Multiply each axial mean by hL. The global contributions are
  (7/26)F and (19/26)F along +X. Their sum recovers F.

For ν = 0 and Young's modulus E, write σxx = c + bz. The displacement
field ((c + bz)x/E, 0, −bx²/(2E)) satisfies the fixed end, the rigid
end motion and the traction-free surfaces of both strips. Hex20 represents
this quadratic field exactly. Simpson integration preserves its linear
stress and first moment. The 10⁻⁹ relative allowance covers solve and
recovery roundoff, and 10⁻¹² covers summing the shares. Nonzero Poisson
coupling introduces lateral strains constrained by the rigid ends.
Then discretisation and end effects need separate convergence checks.
This case checks load sharing and linearised section demand, excluding
slit-tip and weld-toe stress concentrations.

## References

- A. D. Althouse, C. H. Turnquist, W. A. Bowditch, K. E. Bowditch, and
  M. A. Bowditch, *Modern Welding*, 12th ed., Goodheart-Willcox, 2020,
  Fig. 3-31C/D, p. 55, for joint topology only. All dimensions, the rigid
  end idealisation and the loading are specific to this test.
- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*,
  11th ed., McGraw-Hill Education, 2020, Sec. 9-2, Eqs. (9-1)–(9-3) give
  the butt and fillet weld stress equations. Table 9-6(a) illustrates
  the groove geometry of a thick-plate T-joint.
- R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*,
  9th ed., McGraw-Hill Education, 2020, Sec. 19.2, pp. 725–726,
  Eqs. (19.2-1) and (19.2-2).
- ASME BPVC Section VIII, Division 2, Part 5, Annex 5-A, ¶5-A.4.
- A. Hobbacher, *Fatigue Design of Welded Joints and Components:
  Recommendations of IIW Joint Working Group XIII-XV*, Abington
  Publishing, 1996, Sec. 3.8.2 and Table {3.8}-2.
- EN 1993-1-8:2005, *Eurocode 3: Design of steel structures — Part 1-8:
  Design of joints*, §§4.5.3.2–4.5.3.3.
