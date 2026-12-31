# Hyperelastic constants from test data

`model.material.calibrate` fits constants to rows of stretch λ and nominal stress P by linear least squares. For an
incompressible material P = 2 f (W₁ + k W₂), with

| Test | f | k | I₁ − 3 |
|---|---|---|---|
| uniaxial | λ − λ⁻² | λ⁻¹ | λ² + 2 λ⁻¹ − 3 |
| equibiaxial | λ − λ⁻⁵ | λ² | 2 λ² + λ⁻⁴ − 3 |
| planar | λ − λ⁻³ | 1 | λ² + λ⁻² − 2 |

- **Neo-Hookean, two uniaxial rows it cannot both meet.** 2f = 3.5 at λ = 2 and −7 at λ = 0.5, with P = 4 and −6:
  C₁₀ = (3.5 · 4 + 7 · 6)/(3.5² + 7²) = 56/61.25 = 32/35. The residuals are 4 − 3.2 = 0.8 and −6 + 6.4 = 0.4, so the
  largest is 0.8 and the root mean square √((0.64 + 0.16)/2) = √0.4.
- **Mooney–Rivlin, one row of each test at λ = 2**, on the curves of C₁₀ = 0.5 and C₀₁ = 0.1:
  P = 3.5 (0.5 + 0.05) = 1.925 uniaxial, 3.9375 (0.5 + 0.4) = 3.54375 equibiaxial and 3.75 · 0.6 = 2.25 planar.
- **Yeoh, three uniaxial rows** on the curve of C₁₀ = 0.5, C₂₀ = −0.01 and C₃₀ = 0.002, W₁ = C₁₀ + 2 C₂₀ (I₁ − 3) +
  3 C₃₀ (I₁ − 3)²: I₁ − 3 = 1.25, 2 and 20/3 at λ = 0.5, 2 and 3, W₁ = 0.484375, 0.484 and 19/30, and
  P = −3.390625, 1.694 and 494/135.

No solver runs: the case checks the fit itself.
