# Cook's membrane at finite strain, nearly incompressible (3D)

The tapered panel of Cook (1974), (0, 0), (48, 44), (48, 60), (0, 44) mm, 1 mm thick, clamped on
x = 0 and loaded by a uniform vertical shear traction on x = 48, as defined by Schröder et al.
(2021), §2 (open access, CC BY 4.0). The case checks FieldCraft's hybrid (u–p) hex20 at finite
strain near incompressibility, where displacement elements lock.

## The benchmark, as transcribed

| | Value | Where |
|---|---|---|
| Geometry, point A (48, 60) | Fig. 1 | p. 715 |
| μ | 185.185 MPa | Table 1, p. 715 |
| Load p₀ | 20 MPa, a vertical shear traction on the right edge, constant (dead) | Table 1 and §2.1, p. 715 |
| λ (most incompressible level) | 926 000 MPa (ν = 0.4999) | Table 7, p. 719 |
| 3D case | stress-free front and back faces, thickness 1 mm, half modelled by one layer 0.5 mm thick with symmetry in z | §2.3.3, p. 719 |
| Reference u_y at A | **10.74061099 mm** | Table 9, p. 720 (p-FEM, 13 hexahedra, converged in p) |

The paper's strain energy ψ₁ (eq. 2.1, p. 715) is a compressible neo-Hookean in the Lamé
parameters λ, μ, written in J and the first invariant I_C = tr C of the right Cauchy–Green
tensor itself. FieldCraft's neo-Hookean is the decoupled W = μ/2 (Ī₁ − 3) + κ/2 (J − 1)², with the
isochoric invariant Ī₁ = J^(−2/3) I_C. The two laws therefore differ in both their isochoric and
their volumetric parts. Their energies coincide only on J = 1, where both equal μ/2 (I_C − 3),
but their stresses differ even there, because the derivatives in J (the pressures) differ. They
describe the same material only in the limit λ → ∞, the incompressible neo-Hookean solid
μ/2 (I_C − 3) under the constraint J = 1. E and ν are taken from λ and μ,
E = μ (3λ + 2μ)/(λ + μ) = 555.517973 MPa and ν = λ/(2(λ + μ)) = 0.49990003, so the small-strain
moduli agree as well.

At λ/μ = 5000 the volume barely changes, so each solution lies close to the incompressible
solution of its own discretisation, and the two laws share that incompressible problem. The
comparison's error budget therefore has two separate parts. One is the discretisation error of
our mesh: 0.20 % on the 24 × 24 mesh, measured against FieldCraft's own Richardson-extrapolated
value 10.740299 mm (mesh study below), not against the paper's reference. The other is how far
each result still is from incompressibility:

- **FieldCraft, measured on the case's mesh.** On the 24 × 24 mesh, u_y at A is 10.723433 mm at
  λ = 92 600, 10.718961 at 926 000, 10.718506 at 9 260 000 and 10.718460 at 92 600 000 MPa. Each
  tenfold step in λ shrinks the change tenfold, so at λ = 926 000 the result lies 0.0005 mm
  (0.005 %) from the incompressible solution of the same mesh.
- **The paper, estimated.** Its reference moves by 0.34 % from λ = 9 260 to 92 600 and by 0.054 %
  from 92 600 to 926 000 (Table 9), a ratio of 6.25 per tenfold step rather than 10. The paper
  gives no value beyond 926 000; continuing with that ratio puts the reference about 0.010 % from
  its incompressible value (0.006 % with a ratio of 10). This is an extrapolation, not a bound.

Both results fall as λ grows, so they approach their incompressible values from the same side
and the two effects partly cancel in the comparison (their signed difference is about 0.005 %).
The sum, 0.015 % (0.005 % measured, about 0.010 % extrapolated), is therefore an allowance that
covers both effects, not an estimate of the difference between the material laws. The two
distances are also measured on different discretisations (our 24 × 24 hex20 mesh, the paper's
p-FEM). Either way the allowance is small against the 0.20 % mesh error and the 0.5 %
tolerance.

The compressible levels of Tables 3 to 9 (ν = 0.35 to 0.499) are not used: there the two laws
give different answers, and comparing them would test the material law, not the element.

The traction is applied as `"type": "traction"`, force per area on the reference face, a dead
load as in the paper. Point A is probed on the symmetry plane z = 0 (the mid-plane of the 1 mm
plate); the free face z = 0.5 differs by less than 0.01 % on the fine meshes.

## Mesh study

Hybrid hex20, N × N × 1 uniform divisions, neo-Hookean as above, the default nonlinear step
(automatic increments).

| N | DOFs | u_y at A (mm) | Error |
|---|---|---|---|
| 4 | 465 | 10.461555 | −2.60 % |
| 8 | 1 593 | 10.640487 | −0.93 % |
| 16 | 5 865 | 10.702928 | −0.35 % |
| 24 | 12 825 | 10.718961 | −0.20 % |
| 32 | 22 473 | 10.725749 | −0.14 % |
| 64 | 87 945 | 10.734634 | −0.056 % |

The error falls monotonically, with an observed order of 1.36 from N = 16, 32, 64 (the clamped
re-entrant corner (0, 44) is singular, so the uniform mesh converges below the element's
smooth-solution order). Richardson extrapolation of those three meshes gives 10.740299 mm,
0.003 % from the reference.

The case runs N = 24: 0.20 % from the reference, inside the 0.5 % tolerance with a factor 2.5,
in about 30 s (release build), so it is marked `slow`.
