# Craig–Bampton CMS reduction of a cantilever beam (#1725)

A uniform steel Euler–Bernoulli cantilever beam of length L = 10 m and square cross-section
0.2 × 0.2 m (A = 0.04 m², I = 1.333333… × 10⁻⁴ m⁴, E = 2.1 × 10¹¹ Pa, ν = 0.3, ρ = 7850 kg/m³),
discretized into 16 two-node cubic Hermite `beam2` elements (`beam_theory: "euler_bernoulli"`),
constrained to planar XY bending (`Uy`, `Rz` free) and clamped at x = 0 (node 1).

`solve.cms` retains the tip node (node 17: `Uy`, `Rz`, n_b = 2) as the CMS interface, condenses the
30 interior DOFs using 2 static constraint modes and 4 fixed-interface normal modes (n_r = 6),
checks the first 4 reduced eigenmodes, and computes static condensation and recovery under a 1000 N
tip shear load.

Because the static constraint modes of an Euler–Bernoulli cantilever with a tip interface coincide
exactly with the single-span cubic Hermite shape functions, the statically condensed tip stiffness
K_bb^s = [12 EI/L³, −6 EI/L²; −6 EI/L², 4 EI/L], the Guyan consistent tip mass
M_bb^s[0, 0] = 156 ρ A L / 420, and the static tip deflection F L³ / (3 EI) are exact up to
floating-point round-off (10⁻⁹ relative tolerance). The fixed-interface frequencies match the
analytical clamped–clamped Euler–Bernoulli roots (cos(βL) cosh(βL) = 1) and the Craig–Bampton
reduced frequencies match the analytical clamped–free roots (cos(βL) cosh(βL) = −1) within the
16-element cubic Hermite discretization and 4-mode Rayleigh–Ritz truncation bounds.
