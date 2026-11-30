# Radiation of a Hertzian dipole

A Hertzian dipole of moment I·l = 1 mA·m along z (a `dipole` load) at the centre of a cube of
air 1.5 λ across (λ = 1 m at f = c₀), its faces an `absorbing` boundary, meshed with 12 × 12 × 12
blocks of tetrahedra (λ/8) and solved at order 2 (`solve.driven`). The far field comes from a
Huygens box 1.375 λ across, half an element inside the boundary, with 11 panels of 4 × 4 Gauss
points on each side of each face. The quantity is the directivity, 4πU/P, at θ = 90° and 45°
against D = 1.5 sin²θ (Balanis §4.2).

The dipole is a point source, so near it the mesh's field is far from the dipole's; the Huygens
box takes the field where the mesh resolves it. The first-order absorbing boundary reflects a
little of the field that meets it obliquely. On this mesh the directivity is 0.3 % low at 90°
and 0.7 % low at 45°. With other boxes and boundaries (`crates/solver/tests/open_driven.rs`)
the error at 90° is 1 % at λ/5.3 and 1.5 % at λ/8 with a matched layer, and the power the dipole
radiates comes within 2.6 % and 0.9 % of η₀(kIl)²/(12π), so the tolerance is 2 %.
