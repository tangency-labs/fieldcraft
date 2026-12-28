# Cantilever under a tip load, Timoshenko deflection (hex20, iterative PCG)

The same 10 × 1 × 1 bar of hex20 elements (20 × 2 × 2, 1 800 free equations) as
`cantilever-hex20`, clamped at x = 0 with a total force of 1 in −z spread over the free end
(E = 1000, ν = 0), solved with `solve.static` using `"solver": "iterative"` (nodal
`block_jacobi` preconditioned conjugate gradient, default true relative residual tolerance
`1e-10`). Timoshenko beam theory gives δ = PL³/(3EI) + PL/(κGA) = 4 + 0.024 = 4.024.
