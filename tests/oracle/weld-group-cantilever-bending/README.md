# Two horizontal welds under cantilever bending

Two solid bars run from clamps at z = −15 mm to loaded faces at z = 15 mm. A downward
traction of 1 MPa acts along −Y on both tips. Sample the full midsections at z = 0
through 2 mm throats pointing along +Y. The roots run along +X at y = ±5 mm, each
16 mm long. The group frame coincides with the global frame.

The two 32 mm² faces carry P = 64 N in total. With the tips 15 mm above the cut,
V_v = −64 N and M_u = 960 N·mm. The parallel-axis theorem gives
I_uu = a b d²/2 = 1600 mm⁴ for throat a = 2 mm, length b = 16 mm and spacing d = 10 mm.
Thus the direct shear has magnitude 1 MPa and the bending stress at the roots is ±3 MPa.
Their vector sum has magnitude √10 MPa.

Each independent bar uses one full-integration hex8 with zero Poisson ratio and
incompatible modes (Wilson et al., *Incompatible displacement models*, 1973, pp. 43–57).
Stationarity in the internal transverse displacement proportional to 1 − ζ² makes the
first moment of transverse shear along z vanish, removing shear locking. The axial
stress is independent of z and linear across the thickness. Virtual
work for transverse translation and rotation of the free face therefore gives the
midsection force and moment exactly. Each bar carries 480 N·mm about its own centre
with zero axial force. Its edge stress is 480 × 1 / (16 × 2³/12) = 45 MPa. This tests
the FE peak separately from the elastic redistribution over the two root lines.

References are Budynas and Nisbett, *Shigley’s Mechanical Engineering Design*, 11th ed.
(2020), §9-5, Table 9-2, weld 3 (pp. 498–499), and Budynas and Sadegh, *Roark’s
Formulas for Stress and Strain*, 9th ed. (2020), §19.2, Eqs. (19.2-6)–(19.2-8)
(pp. 726–727).
