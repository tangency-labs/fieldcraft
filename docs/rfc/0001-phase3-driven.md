# RFC 0001, phase 3: the driven step, ports and S-parameters (draft)

- **Status:** agreed in outline with the phase 3 owner on #971; the open points are in §5
- **Builds on:** phase 2 (the cavity step, #1079–#1081) and the `conductor` boundary condition
  (#1183)
- **Lands in three pull requests:** (1) the driven step and its ports in the model, with this
  note; (2) `solve_driven` with its tests against Pozar; (3) the `solve.driven` command with an
  oracle case. The phase 3 owner builds the 2D port eigensolver (RFC §3.4); whether the
  closed-form port of §3 stays beside it is §5's question 3

## 1. What the driven step solves

At each frequency f of the sweep, k₀ = 2π f / c₀, the field E with

  curl (1/μᵣ) curl E − k₀² εᵣ E = 0

inside the model, E × n = 0 on the perfect conductors, a surface impedance on the good
conductors and a modal condition on each port. With Nédélec unknowns x the weak form is

  A(k₀) x = b,   A = K − k₀² M + j k₀ η₀ Σ_c B_c / Z_c + Σ_p j β_p ν_p c_p c_pᵀ,

K and M the cavity step's curl–curl and mass matrices, B_c = ∮ W_i · W_j dS over the faces of
conductor c (tangential part), c_p,i = ∫ e_p · W_i dS the port mode's projection on the
unknowns, ν_p = 1/μᵣ of the medium behind the port. A is complex **symmetric**, the case the
LDLᵀ factor of phase 1 was made generic for. The factor is computed once per frequency and
solves every port's excitation together.

### 1.1 The port condition

On a port face with outward normal n and inward coordinate ζ, a single mode e (transverse,
∫ e · e dS = 1) carries an incident wave a e e^{−jβζ} and a reflected one b e e^{+jβζ}. For a
TE mode n × curl E = ∂E_t/∂ζ, so at ζ = 0

  n × curl E = −jβ (a − b) e,   b = ∫ E · e dS − a.

The boundary term ∮ ν (n × curl E) · W dS of the weak form then gives the matrix term
jβν c cᵀ and the source 2 jβν a c. β is the mode's propagation constant (Pozar §3.3, eq. 3.84
for TE₁₀ of a rectangular guide); below cutoff it is −jα, and the term absorbs the decaying
field instead.

### 1.2 Surface impedance

A good conductor holds E_t = Z_s (H × n), n into the metal, Z_s = (1 + j) R_s with
R_s = √(ω μ₀ μ_c / (2σ)) (Pozar eq. 1.131). With H = j curl E / (ω μ₀ μᵣ) the boundary term
becomes j k₀ η₀ / Z_s ∮ E_t · W dS, so the walls are a matrix term, not a held set of edges.
Its limit σ → ∞ is the perfect conductor. Unlike the cavity step's perturbation, this keeps
the reactance X_s = R_s and is exact to first order in R_s / η₀ at every frequency.

### 1.3 S-parameters

With port p driven by a_p = 1 and the others matched, b_q = c_qᵀ x − δ_qp. The power a mode
carries is |a|² / (2 Z_TE), Z_TE = ω μ₀ μᵣ / β (Pozar eq. 3.86), so

  S_qp = (b_q / √Z_q) / (a_p / √Z_p),

the waves normalised to unit power. Below cutoff Z_TE is imaginary and S has no meaning as a
power ratio; the step warns for every frequency where a port mode is evanescent.

## 2. Model and commands

| Piece | Proposal | In this slice |
|---|---|---|
| Port | `model.port.create` (waveguide or lumped, RFC §3.6), its own entity in the browser | a boundary condition `waveguide_port { target, port }`, so it reuses the sets, the checks, the renames and the forms. Moving it to its own entity later is a rename in the model |
| Lumped port | with the above, RFC §3.6 | a boundary condition `lumped_port { target, port, resistance, direction }` (§3.2), beside `waveguide_port` and numbered with it |
| Port modes | `results.port_modes`: cutoff, β, Z per mode | TE₁₀ of a rectangle (§3) or TEM of a ring between two conductors (§3.1), taken from the face |
| Step | `model.step.create` with `{"type": "driven", "start_hz", "stop_hz", "points", "order"}` | as proposed |
| Solve | `solve.driven` | as proposed; the S-matrix in the reply |
| Results | `results.sparameters`, Touchstone export, a stored result | not in this slice: a stored result changes the results encoding (`MCRSLT06`), the owner's decision |
| UI | S-parameter chart, Smith chart (phase 5) | none |

## 3. Port modes

The RFC proposes the 2D eigenproblem on the port face (edge elements on triangles). This
slice takes the closed form instead, so the driven step can be verified before the 2D solver
exists:

- the port's faces lie in one plane normal to a coordinate axis, and their bounding rectangle
  has their area (a rectangle, not an L or a circle);
- no conductor meets the faces inside that rectangle: a thin strip or a septum leaves their area
  whole but gives them another mode, and is refused;
- the medium behind every port face is the same (εᵣ, μᵣ); with more than one, §3.3 holds;
- the mode is TE₁₀: E along the short side, e = √(2/(ab)) sin(π u / a), u across the broad
  side a from its edge (Pozar eq. 3.79 with eq. 3.84);
- the condition holds that one mode: above the next mode's cutoff (TE₂₀ at twice TE₁₀'s
  cutoff frequency, or TE₀₁ when b > a/2) the step warns, and a square port, where TE₁₀ and
  TE₀₁ coincide, is refused; a frequency at the cutoff itself (β = 0, Z_TE infinite) is
  refused.

Each port adds a dense block c cᵀ over its unknowns to the matrix; its entries count against
the factor's cap, so a large port face is refused with the other limits rather than growing the
factor without bound. A low-rank update (solving with the sparse part and correcting for the
ports) is the way past that cap if ports grow large.

Ports of more than one medium take the 2D solver (§3.3). The general cross-section in one medium
and higher and degenerate modes are still to come.

### 3.1 TEM ports

A port whose faces are a ring with both rims on conductors, such as a coaxial line's, in one
medium carries the line's TEM mode (Pozar §3.1). It needs no edge-element eigenproblem:

- **Mode:** e = −∇φ, ∇²φ = 0 on the ring, φ = 1 on the inner conductor and 0 on the outer one,
  normalised to ∫ e · e dS = 1; β = k₀ √(εᵣ μᵣ). φ is found on Lagrange triangles of the edge
  elements' order, whose gradients the edge elements hold. E has no part along the line, so the
  condition of §1.1 and the normalisation of §1.3 hold as they stand, Z being η₀ √(μᵣ/εᵣ).
- **Characteristic impedance:** Z₀ = η / ∫ |∇φ|² dS. It is found and tested, not yet in a result:
  a stored one changes the results encoding (§5.2).
- **Next cutoff:** the lowest non-zero eigenvalue of −∇² on the ring with ∂/∂n = 0 on its rims,
  which lies below every TM cutoff whatever the section's shape (N. Filonov, St. Petersburg
  Math. J. 16(2):413–416, 2005). The step warns above it. It is found on the port's mesh, from
  above, so a frequency a little below it with no warning is not shown to be in the one-mode range;
  a finer mesh on the port brings it down to the section's own.
- **Which mode:** taken from the faces, with no new parameter: a ring between conductors is TEM,
  a rectangle TE₁₀, two strips in a shield the two modes below, anything else is refused, as are a
  ring with a rim off the conductors and more than two conductors inside a shield.
- **Two strips in a shield:** three conductors carry two TEM modes (#2353). φ₁ and φ₂ are each 1
  on one strip and 0 on the other conductors, W_ij = ∫ ∇φᵢ · ∇φⱼ dS, and the modes are the strips
  at equal voltages and what is orthogonal to that: even and odd for identical strips, with
  Z₀ₑ = η / (W₁₁ + W₁₂) and Z₀ₒ = η / (W₁₁ − W₁₂) (S. B. Cohn, IRE Trans. Microwave Theory Tech.
  3(5):29–38, 1955). H_z jumps across a strip without thickness, so the next cutoff is found on
  faces cut open along it. The port adds the term of §1.1 once a mode, and S has a row and a column
  for each, the even mode's first.
- **Naming a mode:** its port's number and a `mode_number`, its place among the port's modes from 1
  (1 even, 2 odd), for names run out with more strips or degenerate modes. Replies add `mode_numbers`
  when a port has several modes, and `results.far_field` then asks for `mode_number` rather than take
  the first: one mode is not the port's answer.

### 3.2 Lumped ports

Where a model is fed across a gap, such as a microstrip's end or an antenna's terminals, there is
no guide or line whose mode could enter. A lumped port is a source of reference resistance R
across a flat rectangle, l long along the gap from one conductor to the other and w wide across
it, on the model's boundary or inside the model:

- **Condition:** the rectangle is a uniform resistive sheet of Z_s = R w / l, which between its
  ends is the resistor R, with an incident wave impressed on it. With the uniform field
  e = l̂ / √(w l), ∫ e · e dS = 1, in the mode's place and Z_s in its wave impedance's, §1.1 holds:
  the matrix term is that of §1.2, j k₀ η₀ / Z_s ∮ E_t · W_t dS, the source
  2 j k₀ η₀ / Z_s ∫ e · W dS, and b_q = c_qᵀ x − δ_qp. The matrix term is local to the port's faces, so
  the port adds no dense block to the factor.
- **Inside the model:** with the field on both its sides, the sheet gives the same term and the same
  source, over its faces once (derived in the module docs of `crates/solver/src/driven.rs`). A set
  may name its faces from either side or both.
- **Voltage and S:** V = (1/w) ∫ E · l̂ dS, the mean over the width of ∫ E · dl along the gap, is
  √(l/w) (a + b), and the power |a|² / (2 Z_s) is |V_inc|² / (2R). S is then the S-matrix of a network
  whose port has the reference R (Pozar §4.3), and with waveguide ports in the same step every
  wave is in unit power (§1.3). `direction` is the way V counts: turned round, the port's row and
  column change sign.
- **What V does not count:** the sheet absorbs the whole tangential field, S takes its uniform
  part. In a lossless model Σ_q |S_qp|² = 1 only when the field on the ports is uniform; the rest
  is in `absorbed`.
- **Size:** the mean of a wave over a side d, its phase k d along it, is
  sin(k d / 2) / (k d / 2) ≈ 1 − (k d)² / 24 of the wave. The step warns where that loses more than
  1 %, at d ≈ λ / 13, with the slowest medium's λ on the port's faces, on both sides of a
  sheet inside the model.
- **Refused:** faces that are not a flat rectangle in a coordinate plane; a
  direction that is not along one of its sides; an end of the gap off the conductors; a conductor
  along a side of the gap or across it, which shorts the port; a face on the matched layer; R not finite and positive. Both ends on
  one connected conductor are accepted: a loop fed across a gap is that.
- **Not here:** a reactance beside R, and faces on a curve or off the coordinate planes.

### 3.3 Ports of more than one medium

Where the media differ across the port, as on a shielded microstrip line, the mode has a field along
the line and β is not proportional to f (#2454). The port's faces lie in a closed shield on conductors,
with one conductor inside it or none.

- **Eigenproblem:** e_t on the edge elements' traces and e_z = j w on nodal elements of their order
  (J.-F. Lee, D.-K. Sun, Z. J. Cendes, IEEE Trans. Microwave Theory Tech. 39(8):1262–1271, 1991):

      ∫ ν (∇ₜ × e_t) · (∇ₜ × W) + ν (β e_t + ∇w) · (β W + ∇v) dS = k₀² ∫ ε (e_t · W + w v) dS.

  For a given β its matrices are symmetric, one semidefinite and one definite, and the lowest
  eigenvalue but zero is the k₀² of the line's first mode. Newton's method finds the β at which that
  is the frequency's. A frequency so low that rounding hides k₀² beside 1/h² is refused.
- **Port condition:** the vector of §1.1 changes, not only e and β. Faraday's law gives
  h_t × ẑ = β g / (ω μ₀) with g = ν (e_t + ∇w/β), so ν n × curl E = −jβ (a − b) g, and modes are orthogonal in
  ∫ e_t × h_t · ẑ dS. Scaled to ∫ e_t · g dS = 1, c_i = ∫ g · W_i dS, the matrix term is jβ c cᵀ, the source
  2 jβ a c, b = cᵀ x − a and the power |a|² β / (2 ω μ₀). In one medium g = ν e_t, which is §1.1.
- **One mode:** that of the largest β. With a conductor inside the shield it has no cutoff; the next
  cutoff, and without that conductor the mode's own, are the eigenvalues at β = 0, where the problem
  parts into H_z and E_z. The step warns above the next one and refuses a frequency below the mode's.
- **Not here:** two strips or more, lossy media, conductor loss in the port's mode, an open rim, and a
  characteristic impedance, which depends on its definition when the mode is not TEM.

## 4. Verification

| Case | Reference | Check |
|---|---|---|
| Straight rectangular guide, PEC | Pozar §3.3 | \|S₂₁\| = 1, S₁₁ ≈ 0, ∠S₂₁ = −βL |
| Straight guide, copper walls | Pozar eq. 3.96 (α_c of TE₁₀) | \|S₂₁\| = e^{−α_c L} |
| Dielectric slab across the guide | Pozar ch. 2–3: the slab as a line section of Z_TE in the slab | S₁₁, S₂₁ in closed form |
| Below cutoff | Pozar eq. 3.84 | the evanescent warning |
| Coaxial line, PEC | Pozar §3.5 | Z₀ and TE₁₁'s cutoff; \|S₂₁\| = 1, S₁₁ ≈ 0, ∠S₂₁ = −k₀L |
| Off-centre coaxial line, PEC | Lienhard & Lienhard, *A Heat Transfer Textbook*, 6th ed. 2024, Table 5.4 item 11 (its shape factor is η / Z₀) | Z₀ in each coordinate plane; S₁₁ ≈ 0, ∠S₂₁ = −k₀L |
| Coaxial line, lossy conductors | Pozar §2.2 | 1 − e^{−2αL} absorbed |
| Dielectric bead in a coaxial line | Pozar ch. 2: the bead as a line section | S₁₁, S₂₁ in closed form |
| Parallel-plate line between two lumped ports, PEC plates, open sides | Pozar §3.2 (Z₀ = η d / w), table 4.1 and §4.4 (the line's ABCD matrix and its S) | S matched and mismatched, equal and unequal R, in vacuum and a dielectric; the error's order in h |
| Lumped port on a sheet across the middle of that line, between two media | Pozar §4.3 (a shunt junction of three ports) | the 3 × 3 S, whichever side names the sheet; the error's order in h |
| Guide partly filled with a dielectric | R. F. Harrington, *Time-Harmonic Electromagnetic Fields*, McGraw-Hill 1961, §4-6 | β and ∠S₂₁ = −βL, S₁₁ ≈ 0; the errors' order in h |
| Shielded microstrip, PEC | Pozar §3.8 at low frequency: (β/k₀)² = C/C₀ on the same section | β; S₁₁ ≈ 0, ∠S₂₁ = −βL of the port's own β |
| Reciprocity, passivity | — | S = Sᵀ, Σ_q \|S_qp\|² ≤ 1 |

## 5. What this leaves to the owner

1. Port as its own entity (`model.port.create`), as the phase 3 owner proposes: a reference
   impedance, a mode number, a reference-plane shift and lumped ports belong to it. This note's
   first pull request still carries the port as a boundary condition until that is agreed, and
   the lumped port (§3.2) follows it: moving both is one change.
2. The stored result and `results.sparameters`: one results encoding bump for the cavity and
   the driven step together (each mode's or solution's edge and face coefficients).
3. Whether the closed-form rectangular port stays beside the 2D solver (as a cross-check and
   for speed), or goes when the 2D solver lands.
4. A sweep by factorization at every point (this slice) or a reduced-order model later.
