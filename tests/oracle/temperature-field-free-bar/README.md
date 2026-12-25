# Free bar under a linear temperature field

A 200 × 20 × 20 bar of hex20 (10 × 2 × 2), E = 210 GPa, ν = 0.3, α = 1.2·10⁻⁵ /°C from 20 °C, under
the `temperature_field` load T = 20 + 0.5 x (°C, x in mm). The supports hold only the rigid-body
motions: symmetry planes y = 0 and z = 0, and u_x = 0 at the origin.

A temperature linear in the coordinates gives a compatible thermal strain ε = α b x I (b = 0.5 K/mm),
so the bar is stress-free and its displacement is u = α b (x²/2 − (y² + z²)/2, x y, x z): the
cross-sections curve. The field is quadratic, which hex20 represents exactly, so one mesh shows it:
the stresses are rounding and the displacements match to the last digits.
