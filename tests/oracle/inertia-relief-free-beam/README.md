# Free–free Euler–Bernoulli beam under a transverse end force (inertia relief)

An unrestrained uniform Euler–Bernoulli beam of length L = 3000 mm along X, rectangular cross-section
50 mm × 100 mm (area A = 5000 mm², I_y = 50 × 100³ / 12 mm⁴), orientation [0, 1, 0], steel
(E = 210 000 MPa, ν = 0.3, ρ = 7.85 × 10⁻⁹ t/mm³, total mass m = ρ A L = 0.11775 t), loaded at
x = 0 by a transverse force P = 1200 N along +Z with no boundary conditions (`inertia_relief: true`).

## Closed-form solution

D'Alembert rigid-body equilibrium about the centre of mass x = L/2 gives:

- linear acceleration a_z = P / (ρ A L) = 10 191.082802547771 mm/s²,
- angular acceleration α_y = (P L / 2) / (m L² / 12) = 6 P / (ρ A L²) = 20.38216560509554 rad/s²,
- inertial load density q_in(x) = ρ A [a_z − α_y (x − L/2)] = (P / L)(4 − 6 x / L).

Integrating the transverse equilibrium with free ends at x = 0 and x = L yields the exact shear
force and bending moment (in FieldCraft's local beam-end sign convention, where a positive +Z load
at x = 0 gives V_z(0) = −P and sagging M_y < 0):

- V_z(x) = −P (1 − x / L)(1 − 3 x / L), vanishing at x = L/3 and x = L, with V_z(L/2) = +P / 4 = 300 N;
- M_y(x) = −P x (1 − x / L)², peaking at x = L/3 with M_y(L/3) = −4 P L / 27 = −533 333.333… N·mm,
  with M_y(L/2) = −P L / 8 = −450 000 N·mm and M_y(0) = M_y(L) = 0.

Integrating E I_y w″(x) = P x (1 − x / L)² twice and enforcing mass orthogonality
∫₀ᴸ w(x) dx = 0 and ∫₀ᴸ (x − L/2) w(x) dx = 0 gives the unique elastic deflection

w(x) = (P L³ / (E I_y)) [ξ³/6 − ξ⁴/6 + ξ⁵/20 − (11/210) ξ + 1/105],  ξ = x / L,

so w(0) = (1/105) P L³ / (E I_y) = 0.3526530612244898 mm.

## Mesh refinement

With consistent inertial forces `+M_e a_e` included in beam end-force recovery, the rigid-body
accelerations and nodal section forces (V_z, M_y) are exact to round-off on every mesh that places a
node at x = L/3. The quintic elastic deflection converges at fourth order O(h⁴) on cubic Hermite
`beam2` elements:

| Elements | w(0) error | w(L) error | M_y(L/3) |
|---|---|---|---|
| 3 | 6.65 × 10⁻³ | 4.07 × 10⁻³ | exact (round-off) |
| 6 | 4.42 × 10⁻⁴ | 2.89 × 10⁻⁴ | exact (round-off) |
| 12 | 2.80 × 10⁻⁵ | 1.86 × 10⁻⁵ | exact (round-off) |
| 24 | 1.76 × 10⁻⁶ | 1.17 × 10⁻⁶ | exact (round-off) |

The recipe uses 12 elements, placing nodes directly at x = L/3 (node 5, end 1 of element 4),
x = L/2 (node 7, end 1 of element 6) and x = L (node 13, end 1 of element 12), well inside the
10⁻⁴ relative tolerance on `tip_deflection`.
