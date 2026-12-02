# Stress–life (S–N) fatigue of a uniaxial bar (`R = -1, 0, 0.5` and rainflow Miner damage)

Uniform uniaxial `hex8` bar (`E = 200 000`, `ν = 0.3`, `ε_xx = 0.001`, giving uniform `σ_xx = 200`) with Basquin S–N curve (`σ_f' = 1000`, `b = -0.1`, `S_e = 150`, `S_u = 800`, `S_y = 600`). Because the uniform stress field is exact on a single `hex8` element, no mesh refinement is needed.

Verifies closed-form Basquin life, Modified Goodman (`R = 0`), Gerber (`R = 0`), Soderberg (`R = 0.5`), Smith–Watson–Topper (`R = 0`), proportional safety factors (Shigley Ch. 6; Dowling Ch. 9), and repeated-block ASTM E1049 / Downing–Socie rainflow counting with Palmgren–Miner linear cumulative damage (`[1.5, -1.5, 1.0, -1.0]`, giving one cycle each at `σ_a = 200` and `σ_a = 300` and `D = 2(0.2^10 + 0.3^10)`).
