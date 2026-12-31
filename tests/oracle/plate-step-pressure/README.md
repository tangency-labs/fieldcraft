# Simply supported thin plate under a sudden pressure

The plate of `nafems-test-13h` (10 m × 10 m × 0.05 m, simply supported, a quarter in 8 × 8 `quad4`
shells) with the pressure of 100 N/m² applied at once and held. Newmark's average acceleration with
1 ms increments and the same Rayleigh damping march to 0.21 s, the first peak.

This is the problem of NAFEMS R0016 Test 13T. The case compares with the exact thin-plate solution,
because the published target lies above it:

| Deflection at the centre (mm) | First peak | Static |
|---|---:|---:|
| FieldCraft, 8 × 8 (this case) | 3.459 | 1.772 |
| FieldCraft, 16 × 16 | 3.459 | 1.774 |
| Exact thin plate (Navier's series) | 3.460 | 1.774 |
| NAFEMS target | 3.523 | 1.817 |

The static value is 0.00406 q a⁴/D, a textbook number, and NAFEMS's is 2.4 % larger. Its peak is larger
by 1.8 %.

```sh
cargo xtask oracle --case plate-step-pressure
```
