# Circular plug weld in guided shear

A 10 × 10 × 20 mm brick is clamped at z = −10 mm. The top face at z = 10 mm
can slide in its plane but cannot move in z. Apply a uniform traction of
10 MPa along +X to that face. At z = 0, sample a circular plug of diameter
8 mm centred at the origin, with normal +Z. The same disk represents a
resistance spot weld with an 8 mm fused nugget.

Use one ordinary full-integration hex8 with ν = 0. The guided nodal field
u_x = 10(z + 10)/G, u_y = u_z = 0 is linear. It gives constant τ_xz = 10 MPa
and balances the applied nodal forces. The guide supplies the z reactions.
The sampled disk carries only the part of that load inside radius R = 4 mm.

- A = πR² = 16π mm² and J = ∫ r² dA = πR⁴/2 = 128π mm⁴.
- V = τ_xz A = 160π N. The mean and peak shear are both 10 MPa.
- With zero normal traction, the peak directional equivalent is 10√3 MPa.

Althouse et al., *Modern Welding*, 12th ed. (2020), Ch. 3, pp. 49, 58–59 and
Ch. 19, p. 519 describe the plug and fused nugget. For shear loading see
Budynas and Nisbett, *Shigley’s Mechanical Engineering Design*, 11th ed.
(2020), §9-8, p. 508. The equivalent uses the stress combination in
EN 1993-1-8:2005, §§4.5.3.2–4.5.3.3.
