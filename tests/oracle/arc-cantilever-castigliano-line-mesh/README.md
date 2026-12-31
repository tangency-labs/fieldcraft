# Quarter-circle cantilever under an out-of-plane tip load, sketch arc meshed by `mesh.line.generate`

A quarter circle of radius R = 500 mm in the XY plane, from (500, 0) to (0, 500), drawn as one arc
of a SolidCraft sketch (`design.json`). `mesh.line.generate` meshes it as eight `beam3` elements
(`recipe.json`). It is clamped at (500, 0) and loaded at (0, 500) by P = 100 N along +Z, out of its
plane.

Square 20 mm section, E = 200 GPa (200000 MPa), ν = 0.3, so G = E/(2(1 + ν)) = 76.9 GPa. The case is in
mm, N and MPa, the units `mesh.line.generate` and the sections of this corpus are written in; the
result is in mm.

## Closed form

Let the arc be parametrised by φ from 0 at the clamp to π/2 at the tip, with bending moment about the
in-plane radial axis M_n = PR cos φ and torsion about the tangent M_t = PR(1 − sin φ). The moment at
the clamp, √2 PR, is the lever arm from the load to the root, as it should be.

Castigliano, with ∂U/∂P = ∫ [M_n ∂M_n/∂P / EI + M_t ∂M_t/∂P / GJ] R dφ, over the quarter circle:

- bending: ∫₀^{π/2} cos²φ dφ = π/4;
- torsion: ∫₀^{π/2} (1 − sin φ)² dφ = 3π/4 − 2;

so δ_bend+tors = P R³ [π/(4EI) + (3π/4 − 2)/GJ]. Shear, with the force P along the arc length πR/2 and
κ = 5/6 for a rectangle (Cowper's value at ν = 0; his 0.85 at ν = 0.3 changes the total by 0.001 %), adds P(πR/2)/(κGA).

Numbers: I = 0.02⁴/12 = 1.3333·10⁻⁸ m⁴, EI = 2666.7 N·m²; J = 0.140577 a⁴ = 2.2492·10⁻⁸ m⁴ (Saint-Venant,
square), GJ = 1730.2 N·m²; A = 4·10⁻⁴ m², κGA = 2.5641·10⁷ N.

- bending and torsion: 0.125 · (2.94524·10⁻⁴ + 2.05884·10⁻⁴) · 100 = 6.2549 mm;
- shear: 100 · 0.785398 / 2.5641·10⁷ = 0.00306 mm;
- total δ_z = 6.2580 mm (`expected.json`, 1 % band).

The band covers the curvature coupling of order (depth/R)² = 0.16 %, which the thin-curved-beam form
neglects. Torsion is about 41 % of the tip deflection, so the Saint-Venant constant is what this case
mainly checks.

## Source

- The problem: W. C. Young, R. G. Budynas, *Roark's Formulas for Stress and Strain*, 7th ed.,
  McGraw-Hill 2002, Table 9.4, p. 350 (curved beams of compact cross-section loaded normal to the
  plane of curvature). The closed form above is derived here, not read from the table.
- The torsion constant of a square, 0.1406 a⁴: S. Timoshenko, J. N. Goodier, *Theory of Elasticity*,
  2nd ed., McGraw-Hill 1951, Torsion of Rectangular Bars, p. 275.
- The shear coefficient: G. R. Cowper, *J. Appl. Mech.* 33 (1966) 335–340.

Our own sketch and mesh; no reference values come from another product.
