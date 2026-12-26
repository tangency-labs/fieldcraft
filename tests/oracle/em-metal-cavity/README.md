# Resonances of the cavity inside a closed metal block

A 24 × 14 × 19 mm block of metal around a closed 20 × 10 × 15 mm void, built with SolidCraft from
`design.json`. `geometry.em_region.create` without ports makes the void a body, its walls perfect
conductors; `mesh.tet.generate` meshes it at 3 mm and `solve.cavity` finds its six lowest modes with
second-order Nédélec edge elements. The closed form (Pozar §6.3) is
f_mnp = c/2 · √((m/a)² + (n/b)² + (p/d)²), one mode for each (m, n, p) with one index zero and two (a
TE and a TM mode) with none. `em-cavity-rectangular` is the same cavity as a hand-built box of air.

Refinement, on the same part exported to STEP and opened again: the largest error of the six modes
is 0.38 % at 6 mm, 0.15 % at 4 mm, 0.046 % at 3 mm and 0.010 % at 2 mm, so the 0.2 % tolerance holds
on this mesh.
