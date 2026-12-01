# Cantilever effective modal mass and 6-DOF participation

Uniform rectangular-section cantilever beam (`L = 20`, `b = 1.0`, `h = 0.5`, `E = 1000`, `ν = 0`, `ρ = 1`, `M = 10.0`) meshed with `20 × 2 × 2` `hex20` elements and clamped at `x = 0`.

Verifies the first Z-bending and Y-bending effective modal mass fractions against exact Euler–Bernoulli beam theory (`0.61310153 M`, i.e., `61.310%`; Chopra §13.2, Blevins), total mass, and cumulative mass fraction capture.
