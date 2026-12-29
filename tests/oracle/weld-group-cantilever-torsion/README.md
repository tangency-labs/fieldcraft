# Eccentric shear on two vertical welds

Two guided solid cantilevers carry prescribed end tractions. Each is one full-integration
hex8, clamped at z = −10 mm with axial displacement fixed at z = 10 mm. At zero Poisson
ratio this admits uniform simple shear without axial stress. The two rectangular throats
are the complete midsections at z = 0. Their roots run along +Y at x = ±5 mm and the
2 mm throats point towards −X, so the positive traction normal is +Z. The joint frame
has u along +Y and v along −X.

The 12 mm runs give A = 48 mm² and a root-line centroid at the origin. End tractions
of −0.5 and 2.5 MPa along Y give −12 and 60 N at x = −6 and 4 mm. The resultant is
V = 48 N at eccentricity e = 6.5 mm. Integrating over the actual throat widths must
therefore give T = 312 N·mm. Lumping these forces on the roots would give 360 N·mm.

For two lines separated by b = 10 mm with length d = 12 mm and throat a = 2 mm,
J = a d (3b² + d²)/6 = 1776 mm⁴. At the right corners the direct and torsional
components along u reinforce. The elastic peak is
√[(V/A + Tb/(2J))² + (Td/(2J))²] = 2.1539116234 MPa.
The peak FE traction is 2.5 MPa. Both checks are exact up to floating-point rounding.

References are Budynas and Nisbett, *Shigley’s Mechanical Engineering Design*, 11th ed.
(2020), §9-4, Eqs. (9-4)–(9-6), Table 9-1, weld 2 (p. 494), and Budynas and Sadegh,
*Roark’s Formulas for Stress and Strain*, 9th ed. (2020), §19.2, Eqs. (19.2-3)–(19.2-5)
(pp. 726–727).
