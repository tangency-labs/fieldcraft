# Complete penetration with a reinforcing fillet

This Hex20 patch checks a 6.35 mm deep complete joint penetration (CJP)
groove and a ¼ inch (6.35 mm) equal-leg fillet under one axial pull.
Take h = 3.175 mm, half the fillet leg, and L = 12 mm along the weld.
The joint runs from x = 0 to 12.7 mm. Two conforming solid blocks model
the effective load paths. The groove occupies 0 ≤ z ≤ 2h. The reinforcing
strip occupies −h ≤ z ≤ 0. Its 45° cut runs from (6.35, 0) to (9.525, −h)
in the x-z plane, so its throat is a = √2 h. This idealisation isolates
the section resultants from local bead and toe geometry.

The left end is fixed. A rigid coupling distributes F = 1,143 N along
+X at the right end, through the gross centroid z = h/2. With ν = 0,
uniform axial extension satisfies both end conditions. The projected
section is 3hL = 114.3 mm², giving σxx = 10 MPa.

- The groove root runs along −Y and the depth along +Z. Its normal is
  +X. The membrane stress is 10 MPa and the force is 2hL σxx = 762 N.
- The fillet root runs along +Y. Its transverse axis is (1, 0, −1)/√2
  and its normal is (1, 0, 1)/√2. The traction (σxx/√2, 0, 0) has local
  components (5, 5, 0) MPa. Its magnitude is 5√2 MPa, also 381 N divided
  by aL. The directional equivalent is √(5² + 3 × 5²) = 10 MPa.
- The global forces add to (1,143, 0, 0) N. The shares are 2/3 and 1/3.
  The angled throat has a larger area than its projection, so an area
  split would give the wrong answer.

Hex20 represents the affine displacement exactly. Both Simpson passes
integrate constant traction exactly. The relative allowances cover
floating-point error in the solve and stress recovery (10⁻⁹) and in
the sum of the projections (10⁻¹²).

## References

- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*,
  11th ed., McGraw-Hill Education, 2020, Sec. 9-2, Eqs. (9-1)–(9-3) give
  the butt and fillet weld stress equations. Table 9-6(a) illustrates
  the groove geometry of a thick-plate T-joint.
- R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*,
  9th ed., McGraw-Hill Education, 2020, Sec. 19.2, pp. 725–726,
  Eqs. (19.2-1) and (19.2-2).
- EN 1993-1-8:2005, *Eurocode 3: Design of steel structures — Part 1-8:
  Design of joints*, §§4.5.3.2–4.5.3.3.
