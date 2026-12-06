# Lift histories of the cylinder wake at Re 100

One lift coefficient per line, on the 25,556-cell mesh of the cylinder-wake sample (150 D/U, Mach 0.01).

- `cylinder-wake-gpu.csv`: the sample solved on the GPU (f32, Apple M4 Max), 8230 samples from t = 0 every
  0.018227161784275872 D/U. The start-up ramp ends at 21.6 D/U; the shedding outgrows the lift's acoustic ripple
  (f = 1.32 U/D, amplitude 0.014) near 45 D/U.
- `cylinder-wake-cpu-dec3.csv`: the sample solved on the CPU (f64), 7577 samples from t = 0.019796069831105413 D/U at
  that interval. It also carries a line at f = 13.28 U/D that grows to 0.055.

Both defeat a count of the lift's zero crossings (St 0.468 and 0.864); they are the estimator's regression cases.
