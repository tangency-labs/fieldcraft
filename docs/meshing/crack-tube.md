# Focused Hex20 crack-tube meshing

Notes on building graded 3D Hex20 crack-tube meshes for semi-elliptical surface cracks and through-wall cracks, supporting [RFC 0002](../rfc/0002-warp3d-fracture.md) (`#1039`).

## 1. Curvature-safe tube radius bound (`r_box < a²/c`)

### Observed failure

- **Geometry:** Quarter-symmetric flat plate with a semi-elliptical surface crack: thickness t = 25.4 mm (1.0 in), half-width W = 16 t = 406.4 mm, half-length L = 16 t = 406.4 mm, crack depth a = 0.4 t = 10.16 mm, half-length c = 4 a = 40.64 mm (a/t = 0.4, a/c = 0.25), isotropic steel (E = 206.84 GPa, ν = 0.3) under uniform remote membrane tension. Symmetry conditions: u_x = 0 on x = 0, u_y = 0 on the uncracked ligament (y = 0), and a single-node constraint u_z = 0 at (0, 0, t).
- **Mesh:** 3,048 quadratic 20-node hexahedra (14,347 nodes), arranged as an 8-sector × 7-ring polar spider-web tube swept along the elliptical front.
- **Symptom:** With the orthogonal crack-tube box half-width set to r_box = 0.55 a (5.59 mm), outer-ring J values (Rings 3–6) at the free surface (φ = 0°) showed an **11.18% ring-to-ring spread** in the elastic first step (0.025 σ_YS, σ_YS = 413.69 MPa) and **22.5%** in the fully plastic regime (1.1375 σ_YS).

### Cause

For an elliptical crack front `(c cos φ, a sin φ)`, the minimum in-plane radius of curvature occurs at the free surface `φ = 0°` (for `a < c`):

    ρ_min = min(a²/c, c²/a) = 0.25 a = 2.54 mm

Sweeping an orthogonal tube box of half-width `r_box` along the outward unit normal folds or severely distorts elements on the concave side near `φ = 0°` whenever `r_box` approaches or exceeds `ρ_min`.

### Fix and measured effect

1. **Shrink `r_box` below `ρ_min`:** Reducing `r_box` from `0.55 a` (5.59 mm) to `0.16 a` (1.626 mm < `ρ_min` = 2.54 mm) and placing mid-side nodes at exact parametric angle midpoints along graded front knots `φ(u) = (π/2)(0.55 u + 0.45 u^1.5)` eliminated the free-surface element distortion.
2. **General curved-front cap and blend:** For general semi-elliptical and pipe surface cracks, bound the tube half-width by

       r_box ≤ min(r_ratio · a, 0.768 ρ_min, 0.45 (t − a))

   (with `(W − a)` replacing `(t − a)` for through-wall cracks). Inside `[−r_box, +r_box]`, offset points along the outward unit normal to the front; across `[r_box, ξ_out]`, transition smoothly to radial offset with the C¹ cubic Hermite blend `s(u) = 3 u² − 2 u³` (`u ∈ [0, 1]`), followed by monotonic geometric grading to the outer domain.
3. **Measured effect:** On the `a/t = 0.4, a/c = 0.25` plate above, shrinking `r_box` from `0.55 a` to `0.16 a` reduced the `φ = 0°` Rings 3–6 spread from **11.18% to 0.23%** in the elastic step (`φ = 90°` spread `0.26%`), and from **22.5% to 0.41%** in the fully plastic step.

*Note on provenance:* The `11.18% → 0.23%` and `22.5% → 0.41%` spread measurements above were recorded during earlier prototype meshing work using an external fracture solver; they are kept here as a meshing design note and will be re-verified with FieldCraft's native domain-integral J once Step 3 of `#1039` lands.

## 2. Collapsed Hex20 crack-tip wedges

Ring 1 around the crack front uses 20-node hexahedra (`Hex20`) with one face (`ξ = −1`) collapsed onto the crack line (`r = 0`):

- **Linear-elastic `1/√r` singularity:** Radial mid-side nodes are shifted to the quarter-point (`r = L/4`; Henshell & Shaw 1975; Barsoum 1976).
- **Elastic–plastic blunting:** Untied midpoint (`r = L/2`) collapsed wedges with 20 distinct node IDs per element allow crack-tip blunting without premature element inversion.
- **Jacobian certification and quadrature:** Regular `Hex20` elements are certified by the full-element Bernstein Jacobian check (Johnen et al. 2013). Collapsed Ring-1 wedges have `det J = 0` along the collapsed `r = 0` edge and are checked at all interior Gauss points instead, using `3×3×3` (27-point) quadrature on Ring 1 to sample closer to the tip and avoid rank deficiency in collapsed serendipity wedges.

## 3. Free-surface corner-vertex boundary layer (`φ < 5°`)

At a free surface (`φ = 0°`) with `ν = 0.3`, Benthem's (1977) corner-point singularity shifts the stress order from `r^(−0.5)` to `r^(−0.452)` (Pook 1994; Nakamura & Parks 1988). As a result, `J(s)` drops sharply inside the free-surface boundary layer, and standard `K_I` and `T`-stress comparisons against 2D/3D handbook solutions are evaluated over `5° ≤ φ ≤ 90°`.
