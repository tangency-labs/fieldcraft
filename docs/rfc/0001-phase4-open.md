# RFC 0001, phase 4: open boundaries, sources and the far field

- **Status:** phase 4 of RFC 0001 (#971), owned by jijinbei
- **Builds on:** phase 3, the driven step and its ports (docs/rfc/0001-phase3-driven.md, #1193–#1195)
- **Lands in three pull requests:** (1) the absorbing boundary, the matched layer and the two
  sources in the model, with this note; (2) the driven step solving them, and the far field of
  its solution; (3) the far field in `solve.driven`'s reply, with the radiating and scattering
  oracle cases

The pieces that do not need the driven step are already on their own branches: the layer's
stretch and tensors (`fem::pml`), the far-field transform of a Huygens surface
(`solver::radiation`), the sources' element loads (`solver::excitation`) and the closed forms
the tests compare against (`tests/theory/open.rs`: the dipoles and the Mie series).

## 1. What the driven step solves with sources

At each frequency f of the sweep, k₀ = 2π f / c₀, the field E with

  curl (1/μᵣ) curl E − k₀² εᵣ E = −j ω μ₀ J

inside the model, with the weak form of phase 3 and two more terms on the left and a load on
the right:

  A(k₀) = K − k₀² M + j k₀ η₀ Σ_c B_c / Z_c + j k₀ Σ_a √(εᵣ/μᵣ)_a B_a + (the layer in K and M),

B_a = ∮ W_t,i · W_t,j dS over the absorbing faces of one medium (the matrix the conductors
already assemble). A is complex symmetric as before; one factor per frequency.

### 1.1 The absorbing boundary

The first-order condition n × curl E + j k n × (n × E) = 0 of an outgoing wave (A. F. Peterson,
Microwave Opt. Technol. Lett. 1(2):62–64, 1988; J.-M. Jin, *The Finite Element Method in
Electromagnetics*, 3rd ed., Wiley 2014, ch. 9) turns the weak form's boundary term
∮ ν (n × curl E) · W dS into j k ν ∮ E_t · W_t dS, k = k₀ √(εᵣ μᵣ): the conductor's term with
Z_s replaced by the medium's wave impedance η₀ √(μᵣ/εᵣ). It is exact for a plane wave meeting
it head-on and reflects the rest in part, so it is a cheap outer boundary, or the back of a
matched layer.

### 1.2 The matched layer

A shell of elements round the model's box, in which ν and ε become ν Λ⁻¹ and ε Λ with the
diagonal Λ = diag(s_y s_z / s_x, s_z s_x / s_y, s_x s_y / s_z) of Sacks, Kingsland, Lee and Lee
(IEEE Trans. Antennas Propag. 43(12):1460–1463, 1995), s = 1 − j (σ₀/k₀) ξ², ξ the depth into
the layer along that axis over the layer's thickness there, σ₀ = 3 ln(1/R) / (2d) for the
reflection R the boundary condition names (Jin 2014 §9.6). The model's box is the bounding box
of all the step's tetrahedra, the interior the bounding box of those not in the layer; each
side's thickness is the gap between the two. The tensor varies over an element, so its
matrices use the conical rule of `EdgeTet::weighted`. The layer's back is a perfect conductor
or an absorbing boundary.

Model: a boundary condition `matched_layer { target, reflection }` on a set of elements. A
boundary condition because the step lists its boundary conditions already and the layer, like
the absorbing boundary, is how the model ends; a section property would tie it to a material
and to every step.

### 1.3 Sources

- **Dipole** `{point, moment}`: a Hertzian dipole of current moment I·l (A·m), the load
  −j ω μ₀ N(r₀) · I l of the element holding r₀.
- **Plane wave** `{direction, field}`: E_inc = E₀ e^{−j k₀ k̂ · r}. The step solves for the
  scattered field E_s = E − E_inc, whose load is k₀² ∫ N · (ε − 1) E_inc − ∫ curl N · (ν − 1)
  curl E_inc over the elements whose material is not vacuum (zero in vacuum), so the incident
  wave never meets the layer or the absorbing boundary. A perfect conductor in the scattered
  field holds E_s × n = −E_inc × n, a prescribed value, not zero; that lifting comes with the
  PEC sphere case, after this phase's first cases.

Both are loads (`model.load.create`), listed by the step like any other. A step is driven by
its ports or by its sources, not both, for now: S-parameters with a source inside need the
port's incident wave split from the source's.

## 2. The far field

`solve.driven` takes `far_field: {min, max, panels, points, angles}`: a box in the vacuum
between the sources or scatterers and the layer, sampled by `box_surface`, the fields from
`sample_fields`, the transform `Huygens::far_field` at each `[θ, φ]` of `angles`. For a
source-driven step, the reply gives, per frequency, the radiated power, and per angle
r e^{jkr} E_θ, E_φ, the directivity and, for a plane wave, the bistatic radar cross-section
4π r² |E_s|² / |E₀|².

For a port-driven step, the solver repeats the transform for each port drive, with every other
port matched. A propagating port's field is scaled to 1 W incident power; a below-cutoff port has
no incident power and its field is null. Directivity uses the Huygens-box radiated power. Gain
uses accepted power, 1 − |S_pp|² (on a port of several modes less what returns in the others too), and realized gain uses 1 W incident power; the accepted power is
exact for the discrete problem, and one within its rounding of none gives no gain (the proof is in
`driven.rs`, "Far field"). The Huygens box must strictly enclose every port face, as well as the radiating/scattering region, and remain inside
the vacuum outside the matched layer. Pattern and transformation work limits count each
frequency and port drive. `results.far_field` selects the port, and the mode of a port of several, whose stored pattern it returns.
Port-driven fields and gains are stored in result schema 3, and with a port of several modes in schema 4; earlier source-driven and lumped-port
schemas remain readable.

## 3. Verification

| Case | Reference | Check | Gate |
|---|---|---|---|
| Hertzian dipole in a box with a layer | Balanis, *Antenna Theory* §4.2 | radiated power, D = 1.5 sin²θ | trunk |
| Dielectric sphere, plane wave | Mie series (Bohren and Huffman §4.4) | bistatic RCS in the E- and H-planes | heavy |
| PEC sphere, plane wave | Mie series (Stratton §9.25) | bistatic RCS; the layer's reflection | heavy, after the lifting |
| Half-wave dipole with a lumped port on one side of its gap | Balanis §4.6 (a thin wire) | pattern, D = 4/Cin(2π) = 1.641, gain = D | solver test in the trunk, refinement heavy |
| Half-wave dipole with a lumped port on a sheet midway through its gap | Hallén's equation for the rod's radius (Balanis §8.3.2) | pattern in three planes, D = 1.6705 at 90°, gain = D | oracle `em-half-wave-dipole` |
| Short dipole with a lumped gap port | Balanis §4.3 | D = 1.5 sin²θ | trunk |

The half-wave dipole's tolerances come from a study of the mesh, the box and the distance of the
absorbing boundary (the case's README). The rod is thick
enough to matter: the thin wire's closed form is 1.8 % below its directivity at 90° and 3.4 % above
it at 45°. Its input impedance is not compared: it depends on how the gap is fed, and no reference
for this rod and gap has been derived. The other cases'
tolerances come from their mesh convergence studies, and their fixtures freeze the finest mesh the gate can afford.

## 4. Open points

1. The PEC scatterer in the scattered field (§1.3): edge values from E_inc, and for second order
   the face moments of `EdgeTet`'s dual basis.
2. A spherical layer (`fem::pml::Shell`) for round models, when a case needs it.
3. Circular polarisation of the plane wave: a complex `field`.
