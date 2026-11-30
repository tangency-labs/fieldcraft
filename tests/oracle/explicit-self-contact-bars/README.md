# Two identical elastic bars colliding under one single-surface contact (explicit self contact)

The bars of [explicit-bars-collision](../explicit-bars-collision/) (10 × 0.1 × 0.1 each, 200 one-point
hex8 elements, E = 10⁴, ρ = 1, ν = 0, c = 100), end to end and touching at x = 10, with no contact
pair: one general contact named `self` covers every exterior face of the model, and the search
finds the end faces by itself (single-surface contact: Benson and Hallquist 1990). The first bar
moves at v₀ = 0.1 into the second, at rest. One-dimensional theory: the bars stay in contact for
2L/c = 0.2 with a force ρcAv₀/2 across the interface, the striker stops and the struck bar leaves
at v₀ with all the kinetic energy. Linear bulk viscosity is off. Solved to t = 0.3. The reference
values are those of the pair case, so the two contact forms agree with the same theory.
