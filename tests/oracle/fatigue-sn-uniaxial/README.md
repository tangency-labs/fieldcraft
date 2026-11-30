# Stress–life (S–N) fatigue of a uniaxial bar (`R = -1, 0, 0.5` and two-block Miner damage)

Uniform uniaxial `hex8` bar (`σ_xx = 200 MPa`) with Basquin S–N curve (`σ_f' = 1000 MPa`, `b = -0.1`, `σ_e = 150 MPa`, `S_ut = 800 MPa`, `S_y = 600 MPa`).

Verifies closed-form Basquin life, Modified Goodman (`R = 0`), Gerber (`R = 0`), Soderberg (`R = 0.5`), proportional safety factors (Shigley Ch. 6; Dowling Ch. 9), and two-block Palmgren–Miner linear cumulative damage `D = Σ n_i / N_i = 1.0`.
