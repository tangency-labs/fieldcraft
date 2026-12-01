# Closed thick-walled cylinder under internal pressure, generalized plane strain (Lamé)

The cylinder of `lame-cylinder-plane-strain` (a = 10, b = 20 mm, p = 100 MPa, E = 210000 MPa,
ν = 0.3; quad8 8 × 16 quarter with symmetry on x = 0 and y = 0), now in generalized plane strain:
its bounding planes 1 mm apart may move apart, and its reference point on the axis takes the end
caps' force on the quarter, p π a²/4 = 7854 N. The planes' rotations are held, as the symmetry of
the whole cylinder requires.

Closed form (A = p a²/(b² − a²) = 33.33 MPa, B = A b²): σz = A = 33.33 MPa (plane strain would give
2νA = 20 MPa), εz = (1 − 2ν) A/E = 6.349·10⁻⁵, so w = 6.349·10⁻⁵ mm, and
u_r(a) = ((1 − 2ν) A a + (1 + ν) B/a)/E = 8.889·10⁻³ mm (plane strain: 9.079·10⁻³ mm).
