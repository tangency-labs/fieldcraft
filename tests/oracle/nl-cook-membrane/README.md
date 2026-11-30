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

The paper's strain energy ψ₁ (its eq. 2.1) is a compressible neo-Hookean in the Lamé parameters
λ, μ. FieldCraft's neo-Hookean is the decoupled W = μ/2 (Ī₁ − 3) + κ/2 (J − 1)². The two share μ
and the small-strain moduli when E and ν are taken from λ and μ,
E = μ (3λ + 2μ)/(λ + μ) = 555.517973 MPa and ν = λ/(2(λ + μ)) = 0.49990003, and differ only in the
volumetric part. At λ/μ = 5000 the volume barely changes, so both reduce to the incompressible
neo-Hookean solid. Their difference is bounded by the paper's own incompressibility study:
from λ = 92 600 to 926 000 its reference moves by 0.054 % (Table 9), and FieldCraft's 16 × 16
result moves by 0.044 % (10.707619 → 10.702928), so what is left of compressibility at
λ = 926 000, and with it the difference between the two volumetric laws, is below 0.01 %. The
compressible levels of Tables 3 to 9 (ν = 0.35 to 0.499) are not used: there the two laws give
different answers, and comparing them would test the material law, not the element.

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
