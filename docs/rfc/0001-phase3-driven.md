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
| Port modes | `results.port_modes`: cutoff, β, Z per mode | TE₁₀ only, from the face's rectangle (§3) |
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
- the medium behind every port face is the same (εᵣ, μᵣ);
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

The general cross-section, higher and degenerate modes and inhomogeneous ports come with the
2D solver: the matrix terms of §1 do not change, only how e and β are found.

## 4. Verification

| Case | Reference | Check |
|---|---|---|
| Straight rectangular guide, PEC | Pozar §3.3 | \|S₂₁\| = 1, S₁₁ ≈ 0, ∠S₂₁ = −βL |
| Straight guide, copper walls | Pozar eq. 3.96 (α_c of TE₁₀) | \|S₂₁\| = e^{−α_c L} |
| Dielectric slab across the guide | Pozar ch. 2–3: the slab as a line section of Z_TE in the slab | S₁₁, S₂₁ in closed form |
| Below cutoff | Pozar eq. 3.84 | the evanescent warning |
| Reciprocity, passivity | — | S = Sᵀ, Σ_q \|S_qp\|² ≤ 1 |

## 5. What this leaves to the owner

1. Port as its own entity (`model.port.create`), as the phase 3 owner proposes: a reference
   impedance, a mode number, a reference-plane shift and lumped ports belong to it. This note's
   first pull request still carries the port as a boundary condition until that is agreed.
2. The stored result and `results.sparameters`: one results encoding bump for the cavity and
   the driven step together (each mode's or solution's edge and face coefficients).
3. Whether the closed-form rectangular port stays beside the 2D solver (as a cross-check and
   for speed), or goes when the 2D solver lands.
4. A sweep by factorization at every point (this slice) or a reduced-order model later.
