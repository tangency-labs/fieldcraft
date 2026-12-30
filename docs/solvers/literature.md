# Solver literature survey for FieldCraft: explicit dynamics, equations of state, lattice Boltzmann, FSI

Compiled 2026-10-13. Scope: three new solver families on top of the planned implicit linear solver (M6):
(A) an explicit Lagrangian finite element solver of the LS-DYNA / Abaqus-Explicit class, (B) equations of state for
that solver's shock and detonation work, (C) a lattice Boltzmann CFD solver of the Palabos class, (D) fluid–structure
interaction coupling them, and (E) the alternatives (finite volume, SPH) and GPU compute in pure Rust. The plan is at
the end (Part F).

## How this was verified

- **DOIs.** Every DOI below resolved through the DOI handle API (`doi.org/api/handles/<doi>` → responseCode 1),
  and its first author, year, title and venue were checked against Crossref metadata. Volume and page numbers are
  from memory and were not each checked; title, first author, year and venue were. Four DOIs I had from memory were
  wrong and were corrected from Crossref search before inclusion:
  - Flanagan–Belytschko 1984 eigenvalue paper is `10.1115/1.3167594` (`…598` is an unrelated crack paper).
  - Johnson–Stryk 1987 eroding interface is `10.1016/0734-743X(87)90057-1`.
  - He–Luo 1997 incompressible LBM is `10.1023/B:JOSS.0000015179.12689.e4` (`10.1007/BF02732106` is a plant-biology paper).
  - Belytschko–Lin 1987 erosion is `10.1016/0734-743X(87)90033-9`.
- **Other URLs** returned HTTP 200 on 2026-10-13 unless marked. Items without a DOI or working URL are marked
  **(unverified)**.
- **Licences** come from GitHub/GitLab licence metadata (`api.github.com/repos/<r>`, GitLab `?license=true`), the
  repository's LICENSE/COPYING file header, or a README licence sentence when the API reported nothing. **No source
  code was opened.** Where the API said `NOASSERTION`, the first lines of the licence file decided it.
- No section numbers are given: I did not read the PDFs for this survey, so I give none rather than guess.

### Licence legend for associated code

| Status | Meaning |
|---|---|
| **READ OK** | MIT, BSD, Apache-2.0, ISC, MPL-2.0, public domain. May be read for reference; still re-implement from the paper and record anything adapted in ATTRIBUTION.md. |
| **FORBIDDEN** | GPL, LGPL or AGPL, or a non-commercial / research-only licence. Do not open. |
| **NO LICENCE** | No licence found in metadata: all rights reserved. Do not open. |

### Associated code bases (licence from metadata only)

| Code | What it is | Licence (source) | Status |
|---|---|---|---|
| Palabos `gitlab.com/unigespc/palabos` | LBM framework | AGPL-3.0 (GitLab API) | FORBIDDEN |
| OpenLB `gitlab.com/openlb/release` | LBM framework | GPL-2.0+ (GitLab API) | FORBIDDEN |
| waLBerla `i10git.cs.fau.de/walberla/walberla` | LBM framework | GPL-3.0 (GitLab API) | FORBIDDEN |
| lbmpy `i10git.cs.fau.de/pycodegen/lbmpy` | LBM code generator (cumulant, MRT) | GPL-3.0+ (GitLab API) | FORBIDDEN |
| VirtualFluids `git.rz.tu-bs.de/irmb/VirtualFluids` | cumulant LBM (Geier/Krafczyk group) | GPL-3.0 (GitLab API) | FORBIDDEN |
| TCLB `CFD-GO/TCLB` | GPU LBM | GPL-3.0 | FORBIDDEN |
| HemeLB `hemelb-codes/hemelb` | sparse-geometry LBM | LGPL-3.0 | FORBIDDEN |
| Sailfish `sailfish-team/sailfish` | GPU LBM | LGPL-3 (README; API: none) | FORBIDDEN |
| FluidX3D `ProjectPhysX/FluidX3D` | GPU LBM, esoteric pull | custom: "public research, education or personal use" (LICENSE.md) | FORBIDDEN (non-commercial) |
| ESPResSo `espressomd/espresso` | MD + LBM | GPL-3.0 | FORBIDDEN |
| OpenFOAM `OpenFOAM/OpenFOAM-dev` | FV CFD | GPL (COPYING) | FORBIDDEN |
| SU2 `su2code/SU2` | FV CFD | LGPL-2.1 (LICENSE.md) | FORBIDDEN |
| Fluidity | FE/FV CFD | LGPL-2.1 | FORBIDDEN |
| OpenRadioss | explicit FE | AGPL-3.0 (ADR 0001; GitHub mirrors report AGPL-3.0; the `OpenRadioss/OpenRadioss` repo URL returned 404 today) | FORBIDDEN |
| preCICE `precice/precice` | partitioned coupling, IQN, RBF mapping | LGPL-3.0 | FORBIDDEN |
| 4C (ex-BACI) `4C-multiphysics/4C` | FSI, Aitken (Küttler–Wall group) | LGPL-3.0 | FORBIDDEN |
| MOOSE `idaholab/moose` | multiphysics FE | LGPL-2.1 | FORBIDDEN |
| FEniCS `FEniCS/dolfinx` | FE library | LGPL-3.0 | FORBIDDEN |
| deal.II `dealii/dealii` | FE library | now Apache-2.0 WITH LLVM-exception **and** LGPL-2.1 (LICENSE.md) | FORBIDDEN by ADR 0001 (it lists deal.II as LGPL). The relicensing is an owner decision; until the ADR changes, don't open. |
| DualSPHysics `DualSPHysics/DualSPHysics` | GPU SPH | LGPL-2.1 | FORBIDDEN |
| IB2d `nickabattista/IB2d` | 2D immersed boundary | GPL-3.0 | FORBIDDEN |
| CalculiX, Code_Aster, Elmer | implicit FE | GPL family (ADR 0001) | FORBIDDEN |
| STLBM `gitlab.com/unigehpfs/stlbm` | Latt et al. 2021 portable C++ LBM (AA-pattern, BGK/TRT/regularized) | MIT (GitLab API) | **READ OK** — the one readable code by Palabos's authors |
| XLB `Autodesk/XLB` | differentiable LBM (JAX/Warp) | Apache-2.0 (LICENSE) | READ OK |
| lettuce `lettucecfd/lettuce` | PyTorch LBM | MIT | READ OK |
| pylbm `pylbm/pylbm` | LBM schemes generator | BSD-3 ("New BSD", LICENSE) | READ OK |
| Ludwig `ludwig-cf/ludwig` | LBM complex fluids | BSD-3-style (LICENSE: redistribution conditions) | READ OK |
| Laghos `CEED/Laghos` | high-order Lagrangian hydro, artificial viscosity | BSD-2-Clause | READ OK |
| MFEM `mfem/mfem` | FE library | BSD-3-Clause | READ OK |
| LULESH `LLNL/LULESH` | Lagrangian hydro proxy app (one-point hex + hourglass) | none in metadata, no licence file, README has no licence sentence | NO LICENCE (until a licence file is confirmed; do not open) |
| Kratos `KratosMultiphysics/Kratos` | multiphysics incl. FSI, IQN, mapping | BSD-style (kratos/license.txt: "Redistribution … permitted"; per-application licences may differ) | READ OK for the core; check each application folder's own licence file first |
| IBAMR `IBAMR/IBAMR` | immersed boundary (Peskin family) | BSD-3-style (COPYRIGHT file) | READ OK |
| MUI `MxUI/MUI` | multiscale coupling interface, RBF | Apache-2.0 (GitHub API; README says dual GPL/Apache, take Apache) | READ OK |
| FEBio `febiosoftware/FEBio` | nonlinear implicit FE, FSI | MIT | READ OK |
| WARP3D `rhdodds/warp3d` | nonlinear implicit FE | NCSA/MIT-style (LICENSE) | READ OK |
| SPlisHSPlasH `InteractiveComputerGraphics/SPlisHSPlasH` | SPH fluids | MIT | READ OK |
| SPHinXsys `Xiangyu-Hu/SPHinXsys` | SPH multiphysics incl. FSI | Apache-2.0 | READ OK |
| PySPH `pypr/pysph` | SPH | BSD-3-style (LICENSE.txt) | READ OK |
| Cabana `ECP-copa/Cabana` | particle toolkit | BSD-3-Clause | READ OK |
| Nek5000 | spectral-element CFD | BSD-3-style (LICENSE) | READ OK |
| fenris `InteractiveComputerGraphics/fenris` | Rust FE library | Apache-2.0 | READ OK |
| wgpu `gfx-rs/wgpu` | Rust WebGPU | MIT OR Apache-2.0 | READ OK, dependency candidate |
| rust-gpu `Rust-GPU/rust-gpu` | Rust → SPIR-V | MIT OR Apache-2.0 (API: Apache-2.0) | READ OK |
| faer `sarah-quinones/faer-rs` | Rust dense/sparse LA | MIT | READ OK |

---

## Part A: Explicit finite element dynamics

### A1. Time integration and stability

**A1.1 Belytschko, Liu, Moran, Elkhodary. *Nonlinear Finite Elements for Continua and Structures*, 2nd ed., Wiley 2014.** **Verdict: build on (the spine of the explicit solver).**
- **Links.** ISBN 978-1-118-63270-3; publisher page https://www.wiley.com/en-us/Nonlinear+Finite+Elements+for+Continua+and+Structures%2C+2nd+Edition-p-9781118632703 (200). No DOI checked.
- **Relevant chapters** (by topic; chapter numbers from memory of the 2nd edition, check before citing in module docs):
  updated Lagrangian formulation and the internal-force loop; explicit central difference with the
  "flowchart" for one step, energy balance check, critical time step and element eigenvalue bounds; constitutive
  models (hypoelastic–plastic, objective rates: Jaumann, Truesdell, Green–Naghdi); element technology (one-point
  quadrature, hourglass control, B-bar, assumed strain, shells including Belytschko–Lin–Tsay); contact-impact
  (penalty, Lagrange multipliers, explicit contact algorithms); stability (linearised stability, energy method).
- **Method.** Central difference in the half-step form: `v^{n+1/2} = v^{n-1/2} + Δt^n M⁻¹(f_ext − f_int)^n`,
  `x^{n+1} = x^n + Δt^{n+1/2} v^{n+1/2}`, with a diagonal (lumped) mass so each step is a gather of element
  internal forces and a nodal division. Stable for `Δt ≤ 2/ω_max` (with damping ratio ξ:
  `Δt ≤ (2/ω_max)(√(1+ξ²) − ξ)`). ω_max is bounded by the largest element eigenvalue (element eigenvalue inequality),
  giving `Δt = α · min_e L_e / c_e` with a safety factor α ≈ 0.9 and `c = √((λ+2μ)/ρ)` for solids.
- **Solves.** Everything in Part A; the book is the integration framework all the papers below plug into.
- **Limits.** Conditionally stable; cost ∝ (number of elements) × (end time / Δt), and Δt is set by the smallest
  or stiffest element anywhere in the model. One distorted sliver element sets the step for the whole model.
- **Complexity.** The core loop is small (≈1–2k lines); everything hard is in elements, materials and contact.
- **Code.** None.

**A1.2 Courant, Friedrichs, Lewy 1928.** **Verdict: reference (the CFL condition).**
- **Citation.** R. Courant, K. Friedrichs, H. Lewy. *Über die partiellen Differenzengleichungen der mathematischen Physik.* Math. Ann. 100:32–74, 1928. DOI [10.1007/BF01448839](https://doi.org/10.1007/BF01448839).
- **Use.** The origin of `Δt ≤ L/c`; cite for the explicit FE and LBM time-step rules.

**A1.3 Flanagan & Belytschko 1984, eigenvalues and stable time steps.** **Verdict: build on.**
- **Citation.** D. P. Flanagan, T. Belytschko. *Eigenvalues and Stable Time Steps for the Uniform Strain Hexahedron and Quadrilateral.* J. Appl. Mech. 51(1):35–40, 1984. DOI [10.1115/1.3167594](https://doi.org/10.1115/1.3167594).
- **Method.** Closed-form upper bound on the maximum eigenvalue of the one-point hexahedron/quadrilateral in terms of
  its gradient vectors `b_iI` and volume; it yields a characteristic length that is tighter and cheaper than
  "shortest edge" and is exact for a cube.
- **Solves.** The per-element critical time step for the element in A2.1. Tets and shells use their own lengths
  (tet: volume / largest face area times a factor; shell: area / longest diagonal or side).
- **Limits.** A bound per element, so it is conservative; nodal estimates (below) can be larger.
- **Complexity.** Low.
- **Note on nodal estimates.** Nodal time-step estimates (from nodal mass and an assembled nodal stiffness bound) give
  larger stable steps on graded meshes. I found no single verified primary paper to cite for them; treat as
  "reference later" and keep the element estimate as the guaranteed-stable default. **(unverified)**

**A1.4 Lumped mass.** **Verdict: build on.** Row-sum lumping for linear elements (hex8, tet4, quad4, tri3), which is
positive; for quadratic elements row-sum gives zero or negative corner masses, so use HRZ (diagonal scaling)
lumping or avoid quadratic elements in explicit (the usual choice). Source: A1.1 book; Hughes, *The Finite Element
Method* (Dover 2000, no DOI) for HRZ. **(book, unverified page)**

**A1.5 Olovsson, Simonsson, Unosson 2005, selective mass scaling.** **Verdict: build on (after plain mass scaling).**
- **Citation.** L. Olovsson, K. Simonsson, M. Unosson. *Selective mass scaling for explicit finite element analyses.* IJNME 63(10):1436–1445, 2005. DOI [10.1002/nme.1293](https://doi.org/10.1002/nme.1293).
- **Method.** Conventional mass scaling adds nodal mass to small elements until each reaches a target Δt (adds
  inertia to rigid-body modes too, so it changes the dynamics). Selective mass scaling adds a non-diagonal mass term
  that leaves translational (rigid-body) inertia unchanged and lowers only the high frequencies, at the cost of a cheap
  iterative solve per step.
- **Solves.** Quasi-static and thin-structure explicit runs whose step is limited by a few small elements.
- **Limits.** Conventional scaling must report the added mass (% of total) — silent mass scaling is a classic source
  of wrong answers. Selective scaling needs a solve each step (CG on a well-conditioned system).
- **Complexity.** Conventional: trivial. Selective: moderate.
- **Code.** None.

### A2. Solid element technology

**A2.1 Flanagan & Belytschko 1981, uniform strain hexahedron with orthogonal hourglass control.** **Verdict: build on (the default solid element).**
- **Citation.** D. P. Flanagan, T. Belytschko. *A uniform strain hexahedron and quadrilateral with orthogonal hourglass control.* IJNME 17(5):679–706, 1981. DOI [10.1002/nme.1620170504](https://doi.org/10.1002/nme.1620170504).
- **Method.** One-point integration with the mean (volume-averaged) gradient operator, so the element passes the patch
  test and costs one stress update per step. The four hourglass modes per direction are made orthogonal to the
  linear velocity field (the γ vectors), and a viscous or stiffness-type hourglass resisting force with a
  user coefficient (≈0.05–0.15) suppresses them without touching constant-strain modes.
- **Solves.** Fast, lock-free (under one-point integration) hex8 for impact and crash.
- **Limits.** Hourglass coefficient is a tuning knob; stiffness hourglass is too stiff in bending on coarse meshes,
  viscous hourglass lets hourglass energy grow in long runs. Monitor hourglass energy against internal energy (rule of
  thumb < 10%) and report it.
- **Complexity.** Moderate (≈500 lines for the element with both hourglass types).
- **Code.** LULESH implements this element but has NO LICENCE in its metadata: don't open. Laghos (BSD-2) is a
  high-order hydro and does not use this element.

**A2.2 Belytschko, Ong, Liu, Kennedy 1984, hourglass control in linear and nonlinear problems.** **Verdict: reference.**
- **Citation.** CMAME 43(3):251–276, 1984. DOI [10.1016/0045-7825(84)90067-7](https://doi.org/10.1016/0045-7825(84)90067-7).
- **Method.** Unifies hourglass control as stabilisation of the one-point element, gives the stabilisation
  parameters and their consistency for nonlinear problems.
- **Use.** Background for choosing coefficients; read with A2.1.

**A2.3 Belytschko & Bindeman 1993, assumed strain stabilisation of the hex8.** **Verdict: build on (second solid formulation).**
- **Citation.** T. Belytschko, L. P. Bindeman. *Assumed strain stabilization of the eight node hexahedral element.* CMAME 105(2):225–260, 1993. DOI [10.1016/0045-7825(93)90124-G](https://doi.org/10.1016/0045-7825(93)90124-G).
- **Method.** Derive the hourglass (stabilisation) forces from an assumed-strain field instead of an arbitrary
  coefficient, so the stabilisation stiffness is physical: correct bending with one element through the thickness,
  no shear locking, and an incompressible variant that avoids volumetric locking. Co-rotational frame.
- **Solves.** Coarse-mesh bending accuracy that A2.1 lacks, without a tuning coefficient.
- **Limits.** Physical stabilisation is elastic: it uses the elastic moduli (or a tangent estimate) in plasticity,
  so it is approximate in large plastic flow.
- **Complexity.** Moderate–high.

**A2.4 Puso 2000, enhanced assumed strain physically stabilised hexahedron.** **Verdict: reference (later upgrade over A2.3).**
- **Citation.** M. A. Puso. *A highly efficient enhanced assumed strain physically stabilized hexahedral element.* IJNME 49(8):1029–1064, 2000. DOI [10.1002/1097-0207(20001120)49:8<1029::AID-NME990>3.0.CO;2-3](https://doi.org/10.1002/1097-0207(20001120)49:8%3C1029::AID-NME990%3E3.0.CO;2-3).
- **Method.** Takes Taylor-expanded EAS (Simo–Rifai) stabilisation to one-point integration; better on distorted
  (trapezoidal) meshes than Belytschko–Bindeman, still ≈ one-point cost.
- **Limits.** More algebra; same elastic-stabilisation caveat.
- **Complexity.** High.

**A2.5 Simo & Rifai 1990, enhanced assumed strain.** **Verdict: reference (implicit solver first).**
- **Citation.** IJNME 29(8):1595–1638, 1990. DOI [10.1002/nme.1620290802](https://doi.org/10.1002/nme.1620290802).
- **Use.** EAS hex8 for the implicit solver (M6); background for A2.4. Static condensation per element is awkward in
  explicit.

**A2.6 Selective / reduced integration and B-bar.** **Verdict: build on (fully integrated hex8 option).**
- **Citations.**
  - D. S. Malkus, T. J. R. Hughes. *Mixed finite element methods — reduced and selective integration techniques: a unification of concepts.* CMAME 15(1):63–81, 1978. DOI [10.1016/0045-7825(78)90005-1](https://doi.org/10.1016/0045-7825(78)90005-1).
  - T. J. R. Hughes. *Generalization of selective integration procedures to anisotropic and nonlinear media.* IJNME 15(9):1413–1418, 1980. DOI [10.1002/nme.1620150914](https://doi.org/10.1002/nme.1620150914).
- **Method.** Integrate the deviatoric part at 2×2×2 points and the volumetric part at one point (B-bar: replace the
  dilatational part of B with its element mean). No hourglass modes, no volumetric locking.
- **Limits.** Eight stress updates per element (≈4–8× the cost of A2.1) and shear locking in bending.
- **Complexity.** Low given the implicit solver's hex8.
- **Shared with M6.** The implicit solver needs exactly this element; write it once in a shared crate (Part F).

**A2.7 Bonet & Burton 1998, average nodal pressure tetrahedron.** **Verdict: build on (explicit on tets before hexes exist).**
- **Citations.**
  - J. Bonet, A. J. Burton. *A simple average nodal pressure tetrahedral element for incompressible and nearly incompressible dynamic explicit applications.* Commun. Numer. Methods Eng. 14(5):437–449, 1998. DOI [10.1002/(SICI)1099-0887(199805)14:5<437::AID-CNM162>3.0.CO;2-W](https://doi.org/10.1002/(SICI)1099-0887(199805)14:5%3C437::AID-CNM162%3E3.0.CO;2-W).
  - J. Bonet, H. Marriott, O. Hassan. *An averaged nodal deformation gradient linear tetrahedral element for large strain explicit dynamic applications.* CNME 17:551–561, 2001. DOI [10.1002/cnm.429](https://doi.org/10.1002/cnm.429).
- **Method.** Linear tet with the volumetric strain (pressure) averaged over the elements sharing a node, which
  removes the volumetric locking of tet4 in nearly incompressible (plastic, rubber) flow. The 2001 paper averages the
  whole deformation gradient.
- **Solves.** Explicit on the tet meshes M2 delivers before the hex mesher (M3) exists.
- **Limits.** Known pressure-checkerboard/spurious low-energy modes in some settings (nodal-integration family);
  needs a small stabilisation. Plain tet4 must be offered only with a warning for plasticity.
- **Complexity.** Low–moderate (a nodal gather pass per step).

### A3. Shell elements

**A3.1 Belytschko, Lin, Tsay 1984, explicit shells (BLT).** **Verdict: build on (default shell).**
- **Citation.** T. Belytschko, J. I. Lin, C.-S. Tsay. *Explicit algorithms for the nonlinear dynamics of shells.* CMAME 42(2):225–251, 1984. DOI [10.1016/0045-7825(84)90026-4](https://doi.org/10.1016/0045-7825(84)90026-4).
- **Method.** Four-node quadrilateral with one in-plane integration point, Mindlin plate kinematics in a co-rotational
  local frame, several through-thickness points for plasticity, and hourglass control. Cost is a small multiple of a
  solid element's per thickness point. The workhorse of crash simulation.
- **Limits.** Fails the patch test for warped elements (the co-rotational flat-element assumption); hourglass control
  again; poor for strongly warped geometry.
- **Complexity.** Moderate.

**A3.2 Belytschko, Wong, Chiang 1992, advances in one-point quadrature shells.** **Verdict: build on (warping fix for BLT).**
- **Citation.** CMAME 96(1):93–107, 1992. DOI [10.1016/0045-7825(92)90100-X](https://doi.org/10.1016/0045-7825(92)90100-X).
- **Method.** Corrections to BLT for warped geometry (and physical hourglass stabilisation), at little extra cost.

**A3.3 Hughes & Liu 1981, degenerated continuum shells.** **Verdict: reference (second shell, later).**
- **Citation.** T. J. R. Hughes, W. K. Liu. *Nonlinear finite element analysis of shells: Part I. Three-dimensional shells.* CMAME 26(3):331–362, 1981. DOI [10.1016/0045-7825(81)90121-3](https://doi.org/10.1016/0045-7825(81)90121-3).
- **Method.** Shell derived from a 3D solid by constraining fibres (degenerated continuum); handles warping
  naturally and thickness change, about 2–4× the cost of BLT with one in-plane point.
- **Use.** Accuracy option once BLT is verified.

### A4. Large deformation constitutive integration

**A4.1 Simo & Hughes, *Computational Inelasticity*, Springer 1998.** **Verdict: build on.**
- **Links.** DOI [10.1007/b98904](https://doi.org/10.1007/b98904).
- **Method.** Return mapping (closest point projection) for J2 plasticity; radial return for von Mises with
  isotropic/kinematic hardening is closed form for linear hardening and a scalar Newton iteration for nonlinear
  hardening; incrementally objective integration of hypoelastic–plastic models (rotate stress to the configuration at
  the midstep, update, rotate back); consistent tangents (needed by implicit only).
- **Solves.** The stress update at every integration point.
- **Limits.** Radial return in explicit is unconditionally stable but first-order accurate in the strain increment;
  fine since explicit steps are tiny.
- **Complexity.** Low for J2 radial return; moderate for the objective integration.

**A4.2 Krieg & Krieg 1977, accuracy of radial return.** **Verdict: reference.** J. Press. Vessel Technol. 99(4):510–515, 1977. DOI [10.1115/1.3454568](https://doi.org/10.1115/1.3454568). Shows radial return is accurate for the elastic–perfectly plastic model; the standard justification.

**A4.3 Hughes & Winget 1980, incrementally objective integration.** **Verdict: build on.**
- **Citation.** IJNME 15(12):1862–1867, 1980. DOI [10.1002/nme.1620151210](https://doi.org/10.1002/nme.1620151210).
- **Method.** Rotate the stress with the incremental rotation from the midpoint velocity gradient (a Cayley transform
  of the spin increment), so a rigid rotation leaves the stress exact. This is the Jaumann-rate update most explicit
  codes use.
- **Complexity.** Low.

**A4.4 Dienes 1979, rotation and stress rate.** **Verdict: build on (as a verification case).**
- **Citation.** J. K. Dienes. *On the analysis of rotation and stress rate in deforming bodies.* Acta Mech. 32:217–232, 1979. DOI [10.1007/BF01379008](https://doi.org/10.1007/BF01379008).
- **Method.** Simple shear of a hypoelastic material: the Jaumann rate gives an oscillating shear stress (unphysical),
  the Green–Naghdi rate a monotonic one. Both have closed-form solutions.
- **Use.** Analytic verification of the stress-rate implementation (exactly the kind of test the project wants).

**A4.5 Flanagan & Taylor 1987, Green–Naghdi stress integration.** **Verdict: build on (second rate).**
- **Citation.** D. P. Flanagan, L. M. Taylor. *An accurate numerical algorithm for stress integration with finite rotations.* CMAME 62(3):305–320, 1987. DOI [10.1016/0045-7825(87)90065-X](https://doi.org/10.1016/0045-7825(87)90065-X).
- **Method.** Integrates the rotation of the polar decomposition incrementally (no full polar decomposition each step)
  and updates stress in the unrotated frame: Green–Naghdi rate at low cost. Used by the PRONTO family.
- **Limits.** Drift in the rotation over very long runs (re-orthonormalise).

### A5. Contact

**A5.1 Hallquist, Goudreau, Benson 1985, sliding interfaces with contact-impact.** **Verdict: build on.**
- **Citation.** CMAME 51(1–3):107–137, 1985. DOI [10.1016/0045-7825(85)90030-1](https://doi.org/10.1016/0045-7825(85)90030-1).
- **Method.** Node-to-segment penalty contact for explicit: each slave node finds its nearest master segment, a
  penetration produces a penalty force with stiffness scaled from the segment's bulk modulus, area and volume (so it
  does not reduce the stable step), symmetric (two-pass) treatment, Coulomb friction with a trial-force return,
  incremental search tracking the previous master segment. This is the original DYNA3D contact.
- **Solves.** General impact between deformable bodies.
- **Limits.** Penalty contact allows small penetration and can be noisy; node-to-segment fails at segment edges and
  corners (snagging, nodes slipping through when the search loses track); initial penetrations must be removed or
  reported; very soft-against-stiff pairs need soft-constraint penalty (scale on nodal mass/Δt²).
- **Complexity.** Moderate for the force; high for robust search.

**A5.2 Benson & Hallquist 1990, single-surface contact.** **Verdict: build on (self-contact for buckling).**
- **Citation.** CMAME 78(2):141–163, 1990. DOI [10.1016/0045-7825(90)90098-7](https://doi.org/10.1016/0045-7825(90)90098-7).
- **Method.** Self-contact of one surface (folding shells) with bucket-sort global search; no master/slave pairs needed.
- **Solves.** Crush and post-buckling.

**A5.3 Belytschko & Neal 1991, pinball contact.** **Verdict: build on (simplest robust option first).**
- **Citation.** T. Belytschko, M. O. Neal. *Contact-impact by the pinball algorithm with penalty and Lagrangian methods.* IJNME 31(3):547–572, 1991. DOI [10.1002/nme.1620310309](https://doi.org/10.1002/nme.1620310309).
- **Method.** Embed spheres ("pinballs") in surface elements; contact is sphere–sphere overlap, which is trivial and
  vectorises; penalty or Lagrange multiplier enforcement; hierarchical pinballs refine near contact.
- **Solves.** Robust contact detection without the edge/corner cases of node-to-segment; ideal for erosion
  (A7) where the surface keeps changing.
- **Limits.** Contact surface is lumpy; accuracy of the contact pressure is low.
- **Complexity.** Low.

**A5.4 Contact search: Oldenburg & Nilsson 1994 position code; Yang & Laursen 2006 BVH.** **Verdict: build on (BVH).**
- **Citations.**
  - M. Oldenburg, L. Nilsson. *The position code algorithm for contact searching.* IJNME 37(3):359–386, 1994. DOI [10.1002/nme.1620370302](https://doi.org/10.1002/nme.1620370302).
  - B. Yang, T. A. Laursen. *A contact searching algorithm including bounding volume trees applied to finite sliding mortar formulations.* Comput. Mech. 41:189–205, 2008 (online 2006). DOI [10.1007/s00466-006-0116-z](https://doi.org/10.1007/s00466-006-0116-z).
- **Method.** Global search finds candidate pairs: bucket/position-code sorting into a spatial grid (O(n log n), good for
  uniform meshes), or a bounding-volume hierarchy refitted each step and rebuilt occasionally (robust to non-uniform
  meshes and large motion). Local search then computes the closest point on the candidate segment.
- **Choice.** A BVH with AABBs inflated by `v·Δt·k` and refitting, deterministic in build order. The mesher already
  needs spatial indexing; share it if its API fits.
- **Complexity.** Moderate.

**A5.5 Books: Wriggers; Laursen; Hughes et al. 1976.** **Verdict: reference.**
- P. Wriggers. *Computational Contact Mechanics*, 2nd ed., Springer 2006. DOI [10.1007/978-3-540-32609-0](https://doi.org/10.1007/978-3-540-32609-0).
- T. A. Laursen. *Computational Contact and Impact Mechanics*, Springer 2003. DOI [10.1007/978-3-662-04864-1](https://doi.org/10.1007/978-3-662-04864-1).
- T. J. R. Hughes et al. *A finite element method for a class of contact-impact problems.* CMAME 8(3):249–276, 1976. DOI [10.1016/0045-7825(76)90018-9](https://doi.org/10.1016/0045-7825(76)90018-9). (The impact–release conditions; analytic bar-impact test.)
- Use: mortar/segment-to-segment contact for the implicit solver later; theory of penalty regularisation.

### A6. Johnson–Cook plasticity and damage

**A6.1 Johnson & Cook 1983 (strength) and 1985 (fracture).** **Verdict: build on.**
- **Citations.**
  - G. R. Johnson, W. H. Cook. *A constitutive model and data for metals subjected to large strains, high strain rates and high temperatures.* Proc. 7th Int. Symp. on Ballistics, The Hague, 541–547, 1983. **No DOI; (unverified)** — conference proceedings, not online through Crossref.
  - G. R. Johnson, W. H. Cook. *Fracture characteristics of three metals subjected to various strains, strain rates, temperatures and pressures.* Eng. Fract. Mech. 21(1):31–48, 1985. DOI [10.1016/0013-7944(85)90052-9](https://doi.org/10.1016/0013-7944(85)90052-9).
- **Method.** Flow stress `σ_y = (A + B ε_p^n)(1 + C ln ε̇*)(1 − T*^m)`, a multiplicative split of hardening, rate and
  thermal softening (homologous temperature T*; adiabatic heating from plastic work with a Taylor–Quinney factor).
  Fracture strain `ε_f = (D1 + D2 e^{D3 σ*})(1 + D4 ln ε̇*)(1 + D5 T*)` with stress triaxiality σ*; damage
  `D = Σ Δε_p / ε_f` accumulates and the point fails at D = 1.
- **Solves.** Metals under impact, machining, ballistics.
- **Limits.** Rate term `ln ε̇*` is singular at ε̇* → 0 (clamp at 1); T* outside [0, 1] must be clamped; radial return
  with rate dependence needs a scalar Newton iteration (bounded). Fracture is mesh-dependent without regularisation.
  Parameter sets are taken from published papers (the 1983/1985 tables), never from a commercial material library.
- **Complexity.** Low on top of A4.1.

### A7. Element erosion

**A7.1 Johnson & Stryk 1987; Belytschko & Lin 1987.** **Verdict: build on (simple erosion), reference (eroding contact).**
- **Citations.**
  - G. R. Johnson, R. A. Stryk. *Eroding interface and improved tetrahedral element algorithms for high-velocity impact computations in three dimensions.* Int. J. Impact Eng. 5:411–421, 1987. DOI [10.1016/0734-743X(87)90057-1](https://doi.org/10.1016/0734-743X(87)90057-1).
  - T. Belytschko, J. I. Lin. *A three-dimensional impact-penetration algorithm with erosion.* Int. J. Impact Eng. 5:111–127, 1987. DOI [10.1016/0734-743X(87)90033-9](https://doi.org/10.1016/0734-743X(87)90033-9).
- **Method.** Delete an element when a criterion is met (damage D = 1, effective plastic strain, minimum Δt); keep its
  nodal mass and momentum (optionally as free particles); rebuild the exposed contact surface so the projectile keeps
  contacting interior faces.
- **Limits.** Not mass/energy conservative unless the eroded energy is accounted for (report it); results depend on
  the erosion threshold. Contact surface update is the hard part.
- **Complexity.** Low for deletion, moderate for the surface update.

### A8. Artificial bulk viscosity and shock capturing

**A8.1 von Neumann & Richtmyer 1950.** **Verdict: build on.**
- **Citation.** J. von Neumann, R. D. Richtmyer. *A Method for the Numerical Calculation of Hydrodynamic Shocks.* J. Appl. Phys. 21(3):232–237, 1950. DOI [10.1063/1.1699639](https://doi.org/10.1063/1.1699639).
- **Method.** Add a pressure `q` (only in compression) quadratic in the velocity jump across the element, spreading
  shocks over a few elements so the Rankine–Hugoniot jump is reached without oscillation.

**A8.2 Wilkins 1980, artificial viscosity in multidimensions.** **Verdict: build on.**
- **Citation.** M. L. Wilkins. *Use of artificial viscosity in multidimensional fluid dynamic calculations.* J. Comput. Phys. 36(3):281–303, 1980. DOI [10.1016/0021-9991(80)90161-8](https://doi.org/10.1016/0021-9991(80)90161-8).
- **Method.** The combined form used by explicit FE codes: `q = ρ L (C_q L (ε̇_kk)² − C_l c ε̇_kk)` for `ε̇_kk < 0`,
  with a quadratic (C_q ≈ 1.5) and a linear (C_l ≈ 0.06) term; the stable step becomes
  `Δt = L / (Q + √(Q² + c²))`, `Q = C_l c + C_q L |ε̇_kk|`. Default on in every explicit solid element: without it,
  impact runs ring.
- **Limits.** Smears shocks over 3–4 elements; spurious heating in shockless compression (wall heating, see Noh).

**A8.3 Caramana, Shashkov, Whalen 1998.** **Verdict: reference (later, for hydro).**
- **Citation.** JCP 144(1):70–97, 1998. DOI [10.1006/jcph.1998.5989](https://doi.org/10.1006/jcph.1998.5989).
- **Method.** Edge-based tensor viscosity with limiters for multidimensional Lagrangian hydro; avoids spurious
  viscosity in uniform compression and preserves symmetry.
- **Code.** Laghos (BSD-2) has related high-order viscosities: READ OK.

### A9. Hydrocode references

**A9.1 Wilkins, *Computer Simulation of Dynamic Phenomena*, Springer 1999.** **Verdict: build on (hydro side of the explicit solver).**
- **Links.** DOI [10.1007/978-3-662-03885-7](https://doi.org/10.1007/978-3-662-03885-7).
- **Method.** The HEMP lineage: staggered Lagrangian grid, the stress/energy update order, artificial viscosity,
  elastic–plastic flow with a pressure from an EOS and a deviator from a hypoelastic law with radial return, energy
  equation coupling, programmed-burn detonation, sliding interfaces; with many worked impact problems.
- **Complexity.** Moderate, and the order of operations is exactly what the explicit step needs.

**A9.2 Benson 1992, Lagrangian and Eulerian hydrocodes.** **Verdict: build on (survey and design reference).**
- **Citation.** D. J. Benson. *Computational methods in Lagrangian and Eulerian hydrocodes.* CMAME 99(2–3):235–394, 1992. DOI [10.1016/0045-7825(92)90042-I](https://doi.org/10.1016/0045-7825(92)90042-I).
- **Method.** 160-page survey: Lagrangian step, artificial viscosity, EOS coupling and the energy update, Eulerian and
  ALE advection (operator split: Lagrangian step then remap), mixed-material cells, interface reconstruction.
- **Use.** The map for whether and how to add ALE/Eulerian multi-material (blast, fluids with EOS). Read before
  designing anything Eulerian.

**A9.3 Benson 1989, simple ALE.** **Verdict: reference (later).** CMAME 72(3):305–350, 1989. DOI [10.1016/0045-7825(89)90003-0](https://doi.org/10.1016/0045-7825(89)90003-0). An operator-split ALE added to a Lagrangian FE code with a donor-cell/van Leer advection pass.

### A10. Verification problems (analytic or published experimental, no commercial results)

| Case | Reference | Expected value |
|---|---|---|
| Elastic wave in a bar (step load on a free or fixed end) | d'Alembert; A1.1 book | Wave front at `x = c t`, `c = √(E/ρ)` (rod) or `√((λ+2μ)/ρ)` (constrained); stress `σ = ρ c v`; reflection doubling at a fixed end. Measures dispersion/overshoot of the element and q. |
| Elastic bar impact on a rigid wall | Hughes et al. 1976 | Contact duration `2L/c`, release velocity equal and opposite (energy conserved). |
| Patch test, rigid rotation | A2.1, A4.3 | Constant strain reproduced; zero stress after a 90° rigid rotation. |
| Simple shear, hypoelastic | Dienes 1979 | Closed-form shear stress for Jaumann (oscillating) and Green–Naghdi rates. |
| Uniaxial J2 / Johnson–Cook at constant rate | A4.1, A6.1 | Closed-form flow curve from the model's own equations. |
| Cantilever free vibration | Euler–Bernoulli / M6 modal solver | Period from the analytic first frequency; cross-check with the implicit modal solver. |
| Energy balance | A1.1 | `KE + IE + hourglass + contact + eroded − W_ext` constant within 1%. |
| Taylor bar impact | G. I. Taylor 1948, Proc. R. Soc. A 194:289–299, DOI [10.1098/rspa.1948.0081](https://doi.org/10.1098/rspa.1948.0081); M. L. Wilkins, M. W. Guinan 1973, J. Appl. Phys. 44(3):1200–1206, DOI [10.1063/1.1662328](https://doi.org/10.1063/1.1662328) | Taylor's 1D estimate is analytic (final length ratio vs ρv²/σ_y). Wilkins–Guinan experimental final lengths are published experiments: allowed by the "no commercial data" rule, but **owner decision** whether experiment-derived expected values may enter the reference suite. |
| Sod, Noh, Sedov (hydro) | Sod 1978 JCP 27(1):1–31, DOI [10.1016/0021-9991(78)90023-2](https://doi.org/10.1016/0021-9991(78)90023-2); Noh 1987 JCP 72(1):78–120, DOI [10.1016/0021-9991(87)90074-X](https://doi.org/10.1016/0021-9991(87)90074-X) | Exact Riemann solution; Noh's exact post-shock density 64 (spherical, γ=5/3); Sedov self-similar solution. Tests q and EOS coupling. |

---

## Part B: Equations of state

All EOS models below give pressure `p(ρ, e)` (e: specific internal energy, or energy per reference volume E);
the deviatoric stress comes from the strength model (A4/A6). Every EOS in the solver needs: finite-input checks,
the sound speed `c² = (∂p/∂ρ)_s = (∂p/∂ρ)_e + (p/ρ²)(∂p/∂e)_ρ` (for Δt and q), a tension cut-off, and a guard on
compression singularities.

**B1. Mie–Grüneisen with a linear Us–up Hugoniot.** **Verdict: build on.**
- **Citations.**
  - R. G. McQueen, S. P. Marsh, J. W. Taylor, J. N. Fritz, W. J. Carter. *The equation of state of solids from shock wave studies.* In *High-Velocity Impact Phenomena* (R. Kinslow, ed.), Academic Press 1970, 293–417. DOI [10.1016/B978-0-12-408950-1.50012-4](https://doi.org/10.1016/B978-0-12-408950-1.50012-4).
  - M. A. Meyers. *Dynamic Behavior of Materials.* Wiley 1994. DOI [10.1002/9780470172278](https://doi.org/10.1002/9780470172278). (Textbook derivation of Rankine–Hugoniot and Mie–Grüneisen.)
- **Method.** The Hugoniot `U_s = c_0 + s u_p` and Rankine–Hugoniot give, with `η = 1 − ρ_0/ρ`,
  `p_H = ρ_0 c_0² η / (1 − s η)²` and `e_H = p_H η / (2ρ_0)`; off the Hugoniot,
  `p = p_H + Γ ρ (e − e_H)` with `Γ ρ = Γ_0 ρ_0` (or `Γ = Γ_0 + a η`). Quadratic/cubic Hugoniot fits extend it.
- **Solves.** Metals and water/polymers under shock (impact, penetration, underwater explosion water).
- **Limits.** Singular at `η = 1/s` (guard: error or cap, never NaN); tension branch needs a separate form (linear
  `p = ρ_0 c_0² η`) and a spall cut-off; invalid near phase transitions and in expansion to vapour.
- **Complexity.** Low.

**B2. JWL for detonation products.** **Verdict: build on.**
- **Citations.**
  - E. L. Lee, H. C. Hornig, J. W. Kury. *Adiabatic Expansion of High Explosive Detonation Products.* LLNL report UCRL-50422, 1968. DOI [10.2172/4783904](https://doi.org/10.2172/4783904) (OSTI).
  - B. M. Dobratz. *LLNL explosives handbook: properties of chemical explosives and explosive simulants.* UCRL-52997, 1981. DOI [10.2172/6530310](https://doi.org/10.2172/6530310) (published JWL parameter sets).
- **Method.** `p = A(1 − ω/(R_1 V)) e^{−R_1 V} + B(1 − ω/(R_2 V)) e^{−R_2 V} + ω E / V`, V = relative volume, E =
  energy per initial volume; fitted to cylinder-test expansion. Used with programmed burn: each element's lighting
  time = distance from the detonation point / detonation speed D, a burn fraction ramps the pressure in
  (Wilkins A9.1 describes this).
- **Solves.** High-explosive products; with B1 water, underwater explosion; with an Eulerian/ALE or SPH carrier, blast.
- **Limits.** Programmed burn ignores shock initiation and shadowing (needs a ray/eikonal lighting time around
  obstacles); in a Lagrangian mesh the products' expansion tangles the mesh quickly, so practical blast needs
  ALE/Eulerian (A9.2/A9.3) or SPH (E2).
- **Complexity.** Low for the EOS; programmed burn moderate.

**B3. Ideal gas / gamma law, polynomial, stiffened gas.** **Verdict: build on.**
- Ideal gas `p = (γ − 1) ρ e`. Linear polynomial `p = C_0 + C_1 μ + C_2 μ² + C_3 μ³ + (C_4 + C_5 μ + C_6 μ²) E`,
  `μ = ρ/ρ_0 − 1` (a general form that contains ideal gas and linear elastic as special cases; a hydrocode
  convention, described in A9.2 — write our own description). Stiffened gas `p = (γ − 1) ρ e − γ p_∞`:
  O. Le Métayer, J. Massoni, R. Saurel, Int. J. Therm. Sci. 43(3):265–276, 2004, DOI [10.1016/j.ijthermalsci.2003.09.002](https://doi.org/10.1016/j.ijthermalsci.2003.09.002) (French title in Crossref).
- **Limits.** Polynomial may give negative sound speed in tension for arbitrary coefficients: validate c² > 0 over the
  admissible range at model check time.
- **Complexity.** Trivial.

**B4. Tabulated EOS.** **Verdict: build on (simple bilinear table), reference (SESAME-class).**
- **Method.** `p(ρ, e)` (or `p(ρ, T)`, `e(ρ, T)`) on a rectilinear grid with bilinear or monotone bicubic
  interpolation; for a 1D compaction table `p(ε_v)` with unloading slopes (porous materials, soils).
- **Limits.** Thermodynamic consistency (positive c², convexity) is not guaranteed by the user's table: check at
  model-check time and report the bad cells. The LANL SESAME tables carry their own distribution terms: do not
  bundle any.
- **Reference.** R. Menikoff, B. J. Plohr. *The Riemann problem for fluid flow of real materials.* Rev. Mod. Phys. 61(1):75–130, 1989. DOI [10.1103/RevModPhys.61.75](https://doi.org/10.1103/RevModPhys.61.75) — convexity (fundamental derivative) conditions an EOS must meet for well-posed shocks.

**B5. Tillotson.** **Verdict: reference (later; for hypervelocity impact).**
- **Citations.**
  - J. H. Tillotson. *Metallic equations of state for hypervelocity impact.* General Atomic report GA-3216, 1962. **(unverified: no DOI or OSTI record found by API search)**.
  - A. L. Brundage. *Implementation of Tillotson Equation of State for Hypervelocity Impact of Metals, Geologic Materials, and Liquids.* Procedia Eng. 58:461–470, 2013. DOI [10.1016/j.proeng.2013.05.053](https://doi.org/10.1016/j.proeng.2013.05.053).
- **Method.** Separate forms for compressed, cold-expanded and hot-expanded (vapour) states with an interpolation
  region between incipient and complete vaporisation energies.
- **Limits.** The region switch is discontinuous in published forms; Brundage documents the fix. Needed only for
  hypervelocity (> ~5 km/s) work.
- **Complexity.** Low–moderate.

**B6. Energy equation coupling and pressure–energy iteration.** **Verdict: build on (A9.1, A9.2).**
- **Method.** Per element, per step: `e^{n+1} = e^n − ((p^{n+1} + p^n)/2 + q) ΔV/m + (deviatoric work)/m`. Since
  `p^{n+1}` depends on `e^{n+1}`, the update is implicit. For EOS linear in energy (`p = f(ρ) + g(ρ) e`: ideal gas,
  polynomial, Mie–Grüneisen, JWL) it is solved in closed form; for tabulated or Tillotson, a bounded scalar
  fixed-point or Newton iteration (≤ 10 iterations, report non-convergence).
- **Limits.** Energy conservation of the whole scheme depends on using the same ΔV for work and volume change, and on
  adding q-work to e (shock heating).

**B7. Shock capturing.** Lagrangian explicit captures shocks with artificial viscosity (A8). Godunov/Riemann-solver
shock capturing belongs to Eulerian finite volume (E1); not needed for the Lagrangian solver.

**B8. Polymer PVT: the modified two-domain Tait equation.** **Verdict: build on (implemented, #159:
`crates/model/src/pvt.rs`, stored and evaluated, not yet used by a solver).** Added 2026-10-28; the DOIs below were
checked against the DOI handle API and Crossref, as above.
- **Citations.**
  - R. Y. Chang, C. H. Chen, K. S. Su. *Modifying the Tait equation with cooling-rate effects to predict the
    pressure–volume–temperature behaviors of amorphous polymers: modeling and experiments.* Polym. Eng. Sci.
    36(13):1789–1795, 1996. DOI [10.1002/pen.10574](https://doi.org/10.1002/pen.10574).
  - T. Willerer, T. Brinkmann, K. Drechsler. *Development and Application of a Cooling Rate Dependent PVT Model for
    Injection Molding Simulation of Semi Crystalline Thermoplastics.* Polymers 16(22):3194, 2024. DOI
    [10.3390/polym16223194](https://doi.org/10.3390/polym16223194) (open access; eqs. 1–9 write the form out with the
    role of each coefficient; its Table 1 is a fitted set, its measurements are shown only as figures).
  - E. J. Padilha Júnior, R. de P. Soares, N. S. M. Cardozo. *Analysis of equations of state for polymers.*
    Polímeros 25(3):277–288, 2015. DOI [10.1590/0104-1428.1621](https://doi.org/10.1590/0104-1428.1621) (open access;
    Tables 2 and 3 give two-domain Tait coefficients with standard errors for twelve polymers, among them PS and iPP,
    fitted to the measurements of the two papers below; Table 4 the mean relative deviation of the fit). Neither
    open-access source states a measured (T, p, v) point as a number: Padilha Júnior et al. list only the data
    sources, ranges and point counts (Table 1), and Willerer et al. show their measurements as figures and give no fit
    deviation. A coefficient-only case would check the equation against itself, so the validation case waits for
    the measured tables below (checked 2026-10-29).
- **Measured data (sources for a validation case; not open access).**
  - P. Zoller, D. J. Walsh. *Standard Pressure–Volume–Temperature Data for Polymers.* Technomic, 1995; later CRC Press (tables of
    measured specific volume for many polymers). **No DOI; (unverified)**.
  - Y. Sato, Y. Yamasaki, S. Takishima, H. Masuoka. *Precise measurement of the PVT of polypropylene and polycarbonate
    up to 330 °C and 200 MPa.* J. Appl. Polym. Sci. 66(1):141–150, 1997. DOI
    [10.1002/(SICI)1097-4628(19971003)66:1<141::AID-APP17>3.0.CO;2-4](https://doi.org/10.1002/(SICI)1097-4628(19971003)66:1%3C141::AID-APP17%3E3.0.CO;2-4).
  - L. A. Utracki. *Pressure–volume–temperature of molten and glassy polymers.* J. Polym. Sci. B Polym. Phys.
    45(3):270–285, 2007. DOI [10.1002/polb.21031](https://doi.org/10.1002/polb.21031).
- **Method.** `v(T, p) = v0(T) [1 − C ln(1 + p/B(T))] + vt(T, p)`, C = 0.0894; `v0 = b1 + b2 (T − b5)`,
  `B = b3 exp(−b4 (T − b5))` with separate melt and solid coefficients split at `T_t(p) = b5 + b6 p`;
  `vt = b7 exp(b8 (T − b5) − b9 p)` in the solid of a semi-crystalline polymer, 0 otherwise.
- **Solves.** The density of a polymer at the temperature and pressure of a state: packing and shrinkage in moulding,
  thermal and pressure-dependent density in later coupled work.
- **Limits.** One cooling rate per coefficient set (Willerer et al. and Chang et al. add the rate); the bracket turns
  negative far beyond the fitted pressure range (refused, never NaN); the step at T_t is a fit, not a model of
  crystallisation kinetics.
- **Complexity.** Trivial.

---

## Part C: Lattice Boltzmann method

### C1. Foundations

**C1.1 Chen & Doolen 1998.** **Verdict: reference (orientation).**
- **Citation.** S. Chen, G. D. Doolen. *Lattice Boltzmann method for fluid flows.* Annu. Rev. Fluid Mech. 30:329–364, 1998. DOI [10.1146/annurev.fluid.30.1.329](https://doi.org/10.1146/annurev.fluid.30.1.329).
- **Method.** Review: from lattice-gas automata to BGK LBM, Chapman–Enskog recovery of Navier–Stokes, boundary
  conditions, multiphase and thermal extensions.

**C1.2 Krüger, Kusumaatmaja, Kuzmin, Shardt, Silva, Viggen. *The Lattice Boltzmann Method: Principles and Practice*, Springer 2017.** **Verdict: build on (the spine of the LBM solver).**
- **Links.** DOI [10.1007/978-3-319-44649-3](https://doi.org/10.1007/978-3-319-44649-3).
- **Content used.** Velocity sets (D2Q9, D3Q15/19/27) and equilibria; Chapman–Enskog; unit conversion and the choice
  of lattice parameters; stream-collide algorithm; BGK, TRT and MRT; bounce-back, interpolated bounce-back, Zou–He
  and other boundary conditions; forces (Guo); stability and accuracy analysis; sound waves. The book has
  companion example code on its site: **licence not checked — do not open until checked**.
- **Method in one line.** `f_i(x + c_i Δt, t + Δt) = f_i(x, t) + Ω_i(f)`; density and momentum are moments of f;
  viscosity `ν = c_s² (τ − ½) Δt` with `c_s² = 1/3` in lattice units.
- **Limits** (general, LBM): weakly compressible — the error is O(Ma²), so lattice velocity `u_lat ≲ 0.1`
  (Ma ≲ 0.17); `τ → ½` (high Re on a coarse grid) destabilises BGK; uniform Cartesian grid, so curved walls are
  staircased unless interpolated BCs are used; acoustic time step `Δt ∝ Δx` (acoustic scaling) or `∝ Δx²`
  (diffusive scaling) makes incompressible low-speed flows costly.
- **Complexity.** BGK D3Q19 with bounce-back on a uniform grid: ≈1k lines. Everything production-grade (refinement,
  turbulence, BCs, GPU) is the real work.

**C1.3 Bhatnagar, Gross, Krook 1954; Qian, d'Humières, Lallemand 1992.** **Verdict: build on (BGK as the first collision).**
- P. L. Bhatnagar, E. P. Gross, M. Krook. Phys. Rev. 94(3):511–525, 1954. DOI [10.1103/PhysRev.94.511](https://doi.org/10.1103/PhysRev.94.511).
- Y. H. Qian, D. d'Humières, P. Lallemand. *Lattice BGK Models for Navier-Stokes Equation.* EPL 17(6):479, 1992. DOI [10.1209/0295-5075/17/6/001](https://doi.org/10.1209/0295-5075/17/6/001).
- **Method.** Single relaxation toward a second-order Hermite equilibrium; the DnQm lattices.
- **Limits.** Viscosity-dependent wall location with bounce-back; unstable at low viscosity.

**C1.4 He & Luo 1997, incompressible LBM.** **Verdict: reference.** J. Stat. Phys. 88:927–944, 1997. DOI [10.1023/B:JOSS.0000015179.12689.e4](https://doi.org/10.1023/B:JOSS.0000015179.12689.e4). An equilibrium that removes O(Ma²) compressibility error in steady flows; useful for steady validation.

**C1.5 Sterling & Chen 1996; Lallemand & Luo 2000 — stability.** **Verdict: reference.**
- J. D. Sterling, S. Chen. *Stability Analysis of Lattice Boltzmann Methods.* JCP 123(1):196–206, 1996. DOI [10.1006/jcph.1996.0016](https://doi.org/10.1006/jcph.1996.0016).
- P. Lallemand, L.-S. Luo. *Theory of the lattice Boltzmann method: Dispersion, dissipation, isotropy, Galilean invariance, and stability.* PRE 61:6546–6562, 2000. DOI [10.1103/PhysRevE.61.6546](https://doi.org/10.1103/PhysRevE.61.6546).
- **Use.** Linear stability (von Neumann) analysis of BGK/MRT; the source for the stable (u, τ) region and the case for MRT.
  Lallemand & Luo (Sec. 6, Fig. 2) find BGK unstable above V ≈ 0.07 at 1/τ = 1.99 (τ ≈ 0.5025), worst for sound along
  the flow; their stable MRT relaxes the odd moments fast (1.92).
- **Also.** F. Wissocq, P. Sagaut, J.-F. Boussuge, *An extended spectral analysis of the lattice Boltzmann method:
  modal interactions and stability issues*, J. Comput. Phys. 380:311–333, 2019. DOI
  [10.1016/j.jcp.2018.12.015](https://doi.org/10.1016/j.jcp.2018.12.015). The same linearisation about a uniform mean
  flow (App. B.2), all wavevector directions; BGK's instability arises from collisions of non-hydrodynamic with
  acoustic/shear modes as the Mach number rises (Sec. 5), on oblique waves rather than along the flow. No TRT.
- **Used as.** `crates/lbm/tests/trt_stability.rs` applies this analysis to D3Q19 TRT about #820's uniform stream
  (U = 0.05 along x, 16³ modes): with Λ = 3/16 growing modes for τ⁺ ≤ 0.502, none from 0.5025; at τ⁺ = 0.5005 stable only to
  U = 0.01, or with Λ ≤ 1e-5. About an oblique stream (#1063) it is stable up to a lattice speed of 5.6 (τ⁺ − ½) at the smallest oblique onset
  found, a cell Reynolds number of 16.8 (`setup::TRT_STREAM_LIMIT`; 6.18 along (1, 1, 0)). Wissocq & Sagaut (J. Comput. Phys., 2022, article 110858, Sec. 7.8)
  analyse TRT along x only. No published TRT boundary covers these cases; the analysis and its numbers are ours.
  `crates/lbm/tests/mrt_stability.rs` applies it to the MRT collision (C2.1) at rest and about streams at lattice Mach 0.1 and 0.2: the source of `mrt::MIN_VISCOSITY`.

**C1.6 Guo, Zheng, Shi 2002, forcing.** **Verdict: build on.** PRE 65:046308, 2002. DOI [10.1103/PhysRevE.65.046308](https://doi.org/10.1103/PhysRevE.65.046308). The second-order body-force scheme every IB-LBM coupling (D2) needs.

### C2. Collision operators

**C2.1 d'Humières et al. 2002, MRT in 3D.** **Verdict: build on (second collision).**
- **Citation.** D. d'Humières, I. Ginzburg, M. Krafczyk, P. Lallemand, L.-S. Luo. *Multiple-relaxation-time lattice Boltzmann models in three dimensions.* Phil. Trans. R. Soc. A 360(1792):437–451, 2002. DOI [10.1098/rsta.2001.0955](https://doi.org/10.1098/rsta.2001.0955).
- **Method.** Collide in moment space with a separate relaxation rate per moment group (D3Q15/D3Q19 matrices given);
  free rates damp non-hydrodynamic modes, raising stability and fixing the wall location.
- **Limits.** Still loses stability at very high Re; parameters need care. The paper's own linear analysis bounds the viscosity from below: "ν > 2.54 × 10⁻³" at speeds up to 0.19 with its optimised equilibria (appendix A). With the single-relaxation-time-equivalent equilibria FieldCraft uses, our analysis (`crates/lbm/tests/mrt_stability.rs`) finds the state of rest unstable below a lattice viscosity of 1.1801 × 10⁻³ (τ 0.50354), 1.2295 × 10⁻³ at lattice Mach 0.1; a step below it is refused. P. Nathen, D. Gaudlitz, M. J. Krause, N. A. Adams, *On the stability and accuracy of the BGK, MRT and RLB Boltzmann schemes for the simulation of turbulent flows*, Commun. Comput. Phys. 23:846–876, 2018, DOI [10.4208/cicp.OA-2016-0229](https://doi.org/10.4208/cicp.OA-2016-0229), report an unphysical state of this MRT in channels at Re_τ 395 and 590; our Han et al. channel showed grid-scale noise for the reason above (docs/manual/fluid/les.md), which we had first put down to under-resolution.
- **Complexity.** Low–moderate (a constant 19×19 transform).
- **As implemented** (`crates/lbm/src/mrt.rs`, `collision: "mrt"`, #664): D3Q19, the 19 orthogonal moments built
  from their integer polynomials in c (so independent of the direction order), the inverse as the transpose over the
  squared norms; the single-relaxation-time-equivalent equilibria with j·j/ρ, and the rates Malaspinas & Sagaut
  (C5.4) use: 1.19, 1.4 (energy square and quartic modes), 1.2 (energy flux), 1.98 (cubic modes), the viscous rate on
  the five stresses, set per cell by Smagorinsky's model or the wall model; Guo's force as (I − S/2) of its moments.
  Verified by Poiseuille and Taylor–Green (second order), Couette, and Smagorinsky Couette's closed form.

**C2.2 Ginzburg, Verhaeghe, d'Humières 2008, TRT.** **Verdict: build on (default over BGK).**
- **Citation.** Commun. Comput. Phys. 3(2):427–478, 2008. DOI [10.4208/cicp.2008.v3.p427](https://doi.org/10.4208/cicp.2008.v3.p427).
- **Method.** Two relaxation rates (symmetric/antisymmetric parts); the "magic parameter" Λ = 3/16 puts the
  bounce-back wall exactly halfway and makes the solution viscosity-independent in steady flow. BGK cost, much of
  MRT's benefit.
- **GPU arithmetic.** The shifted populations' rest direction closes the sum of the rounded post-collision
  opposite pairs to the incoming density deviation. This enforces TRT's conserved zeroth moment to f32 summation
  accuracy after relaxation (Guo's force has zero mass moment); closing only the equilibria still allowed an f32
  mass drift on NVIDIA (#906).
- **Also.** I. Ginzburg, F. Verhaeghe, D. d'Humières, *Study of simple hydrodynamic solutions with the
  two-relaxation-times lattice Boltzmann scheme*, Commun. Comput. Phys. 3(3):519–581, 2008. DOI
  [10.4208/cicp.2008.v3.p519](https://doi.org/10.4208/cicp.2008.v3.p519). Eq. 2.29 gives the effective Poiseuille
  width of halfway bounce-back, `H_eff² = H² + (16Λ − 3)/3`: the cost of any Λ ≠ 3/16, e.g. of a near-BGK Λ chosen
  for bulk stability close to τ⁺ = ½ (#820).
- **Complexity.** Low.

**C2.3 Geier et al. 2015, cumulant LBM.** **Verdict: build on (high-Re collision, D3Q27).**
- **Citations.**
  - M. Geier, M. Schönherr, A. Pasquali, M. Krafczyk. *The cumulant lattice Boltzmann equation in three dimensions: Theory and validation.* Comput. Math. Appl. 70(4):507–547, 2015. DOI [10.1016/j.camwa.2015.05.001](https://doi.org/10.1016/j.camwa.2015.05.001).
  - M. Geier, A. Pasquali, M. Schönherr. *Parametrization of the cumulant lattice Boltzmann method for fourth order accurate diffusion part I.* JCP 348:862–888, 2017. DOI [10.1016/j.jcp.2017.05.040](https://doi.org/10.1016/j.jcp.2017.05.040).
- **Method.** Relax statistically independent cumulants (computed via a central-moment chain transform on D3Q27);
  Galilean invariant and very stable; the 2017 parametrisation chooses the free rates so the scheme is fourth-order
  accurate in diffusion, and acts as an implicit LES at high Re without an explicit sub-grid model.
- **Limits.** D3Q27 (27 populations: ≈40% more memory and bandwidth than D3Q19); the transform is long (hundreds of
  flops) but bandwidth, not flops, limits LBM; a limiter is needed for under-resolved flows.
- **Complexity.** Moderate–high (careful transcription of the transforms; test each against the moment definitions).
- **Code.** VirtualFluids and lbmpy implement it: both GPL-3.0, FORBIDDEN. Implement from the paper.

**C2.4 Regularised and recursive-regularised collision.** **Verdict: built (recursive regularised on D3Q19, `collision: "regularized"`, #557; `docs/manual/fluid/collision.md`).**
- **Citations.**
  - J. Latt, B. Chopard. *Lattice Boltzmann method with regularized pre-collision distribution functions.* Math. Comput. Simul. 72(2–6):165–168, 2006. DOI [10.1016/j.matcom.2006.05.017](https://doi.org/10.1016/j.matcom.2006.05.017).
  - O. Malaspinas. *Increasing stability and accuracy of the lattice Boltzmann scheme: recursivity and regularization.* arXiv:1505.06900, 2015. https://arxiv.org/abs/1505.06900 (200).
    (A preprint, not on Crossref: the implementation cites Coreixas et al. 2017 for the recursive form.)
  - C. Coreixas, G. Wissocq, G. Puigt, J.-F. Boussuge, P. Sagaut. *Recursive regularization step for high-order lattice Boltzmann methods.* PRE 96:033306, 2017. DOI [10.1103/PhysRevE.96.033306](https://doi.org/10.1103/PhysRevE.96.033306).
  - C. Coreixas, B. Chopard, J. Latt. *Comprehensive comparison of collision models in the lattice Boltzmann framework: Theory and investigations.* PRE 100:033305, 2019. DOI [10.1103/PhysRevE.100.033305](https://doi.org/10.1103/PhysRevE.100.033305).
- **Method.** Before collision, project the non-equilibrium part onto its second-order Hermite component (regularised),
  or reconstruct higher-order Hermite coefficients recursively from it (recursive regularised): filters the ghost modes
  that destabilise BGK. Coreixas 2019 compares BGK, MRT (raw/central/Hermite moments), cumulant, regularised and
  recursive-regularised on the same linear stability and benchmark cases — **the paper to pick the operator with**.
- **Limits.** Regularised adds numerical dissipation; RR is near-cumulant in stability on D3Q19/27.
- **Code.** STLBM (MIT) has BGK/TRT/regularised kernels: READ OK.

**C2.4a Hybrid recursive regularised collision (HRR).** **Verdict: built on the CPU (`collision: "hrr"`, `sigma`; `crates/lbm/src/hrr.rs`, `docs/manual/fluid/collision.md`); the GPU refuses it for now.**
- **Citations.**
  - J. Jacob, O. Malaspinas, P. Sagaut. *A new hybrid recursive regularised Bhatnagar–Gross–Krook collision model for Lattice Boltzmann method-based large eddy simulation.* J. Turbul. 19:1051–1076, 2018. DOI [10.1080/14685248.2018.1540879](https://doi.org/10.1080/14685248.2018.1540879).
  - Y. Feng, P. Boivin, J. Jacob, P. Sagaut. *Hybrid recursive regularized thermal lattice Boltzmann model for high subsonic compressible flows.* J. Comput. Phys. 394:82–99, 2019. DOI [10.1016/j.jcp.2019.05.031](https://doi.org/10.1016/j.jcp.2019.05.031) (the stencil variant).
- **Method.** The recursive regularised collision (C2.4, their RR-BGK) with the second-order non-equilibrium flux
  replaced by `P̃ = σ P + (1 − σ)(−2 ρ c_s² τ S^FD)` (their eq. 31), `S^FD` from second-order centred finite
  differences of the velocity; the third-order part rebuilt recursively from `P̃`. The finite differences' error is a
  bi-Laplacian hyperviscosity, to leading order `ν_σ = (1 − σ)/(6σ) Δx² c_s² τ` (eq. 47), which stabilises
  under-resolved large-eddy simulation; σ may be set per cell from a subgrid model's dissipation (their eqs. 48–51,
  "dynamic"). Feng et al. 2019 compute the gradients with an isotropic stencil weighted by the lattice weights.
- **Limits.** Eq. 47 is the continuous model's: the exact linear analysis of the discrete scheme (ours, `tests/hrr.rs`)
  gives a k⁴ damping that depends on τ̄ (larger than eq. 47's near τ̄ = ½, none at τ̄ = 1, negative above). The paper
  states no wall treatment of `S^FD`; it uses one-sided first-order differences at grid-refinement interfaces.
- **As implemented.** D3Q19 on the CPU, from the paper alone (no code read). τ is read as the cell's discrete τ̄ = 1/ω
  (with Smagorinsky's eddy viscosity or the wall model's rate when they act), which keeps ν exactly as k → 0; the
  centred stencil of the paper (Feng et al.'s isotropic one not implemented); one-sided first-order differences next
  to any non-fluid neighbour or non-periodic face, 0 with neither neighbour; σ = 0.99 by default, σ = 1 is
  `regularized` bit for bit. Dynamic σ (eqs. 48–50) with Vreman's (C5.1a) or Smagorinsky's ν_t (Hou's, from the implicit
  rate): `σ = 1/(1 + 6 L_VK² ν_t/ν)`, the continuous `c_s² τ` of eq. 47 read as ν, `|∇²u|` from the 7-point Laplacian
  (an axis with a missing neighbour contributes nothing), ν_t then not in τ (their case 4), σ = 1 at wall-model cells;
  refused without a turbulence model. Verified against the exact decay of a
  shear wave (within 1 %, measured within 1e-6) and eq. 47 at k Δx = 2π/64.

**C2.5 Velocity sets.** D3Q19 for laminar and moderate Re (cheapest isotropic-enough set); D3Q27 for cumulant and
wall-bounded turbulence. Kang & Hassan 2013 show D3Q19 artefacts in wall-bounded turbulence: S. K. Kang, Y. A. Hassan,
JCP 232(1):100–117, 2013, DOI [10.1016/j.jcp.2012.07.023](https://doi.org/10.1016/j.jcp.2012.07.023). **Verdict: reference.**

### C3. Boundary conditions

**C3.1 Bounce-back; Ladd 1994 moving walls.** **Verdict: build on.**
- A. J. C. Ladd. *Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1.* JFM 271:285–309, 1994. DOI [10.1017/S0022112094001771](https://doi.org/10.1017/S0022112094001771).
- **Method.** Halfway bounce-back reflects populations crossing a wall link: second-order for a wall halfway between
  nodes, staircase otherwise. Ladd adds the moving-wall momentum term (`−2 w_i ρ c_i·u_w / c_s²`) and the
  momentum-exchange force on the body, which is how LBM computes drag/lift and FSI loads with bounce-back.
- **Complexity.** Low.

**C3.2 Bouzidi, Firdaouss, Lallemand 2001, interpolated bounce-back.** **Verdict: build on.**
- **Citation.** Phys. Fluids 13(11):3452–3459, 2001. DOI [10.1063/1.1399290](https://doi.org/10.1063/1.1399290).
- **Method.** For each wall link, the fraction q ∈ [0, 1] of the link inside the fluid; linear or quadratic
  interpolation of the reflected population, second-order for curved walls.
- **Needs from meshing.** q comes from ray–triangle intersection of the lattice link with the face-tagged boundary
  surface — robust predicates (fieldcraft-mesh) give the inside/outside decision; q itself is a constructed value.
- **Limits.** Not mass conservative. Both interpolations are bounded on the whole of [0, 1] (at q = 0 they return
  the next node's population), so q takes no floor (#1059); the small-fraction trouble Mei, Luo & Shyy report belongs
  to the Filippova–Hänel weighting.
- **Also.** R. Mei, L.-S. Luo, W. Shyy, JCP 155(2):307–330, 1999, DOI [10.1006/jcph.1999.6334](https://doi.org/10.1006/jcph.1999.6334) — the alternative curved-boundary scheme. **Reference.**
- **Built (#732).** `walls: "interpolated"` on the fluid step (default `"halfway"`), CPU and GPU: the linear
  interpolation at every link into an obstacle (`crates/lbm/src/flow.rs`, `bouzidi`), with Ladd's
  moving-wall term added as P. Lallemand, L.-S. Luo, JCP 184(2):406–421, 2003, DOI
  [10.1016/S0021-9991(02)00022-0](https://doi.org/10.1016/S0021-9991(02)00022-0), write it, and the
  momentum exchange in the wall's frame (Y. Wen, Z. Zhou, C. Shu, H. Ho, J. Fan, JCP 266:161–170,
  2014, DOI [10.1016/j.jcp.2014.02.018](https://doi.org/10.1016/j.jcp.2014.02.018)). q is the
  nearest crossing of the link with the obstacle's triangles by exact `orient3d` tests, or with the
  face's exact curved surface where it has one (`crates/lbm/src/voxel.rs`, `link_fraction`), taken in
  [0, 1] (no floor since #1059). A link with q < ½ and no second fluid cell behind it, or with no crossing, keeps
  halfway bounce-back and is counted in a warning. Box faces, the temperature lattice and
  conducting interfaces stay halfway (#631). Refused with a wall model and a free surface. The
  quadratic variant is not built.
- **Measured** (`crates/lbm/tests/interpolated.rs`, `interpolated_couette.rs`; TRT, Λ = 3/16, τ = 1):
  round pipe 4–16 cells per radius, L2 fitted order halfway 1.01, interpolated 1.65 (4.9e-3 against
  2.0e-4 at 32 cells); plane channel with its walls 0–0.8 of a cell off the cell faces, worst error
  order 0.95 against 1.99; annular Couette with a sliding rod, 6–48 cells per radius, order 1.16
  against 1.92 and the rod's drag within 0.11 %; #798's periodic sphere array at R = 3 cells,
  Hasimoto's K +11.66 % halfway against −1.64 % interpolated. The linear scheme's wall moves with τ
  (I. Ginzburg, D. d'Humières, Phys. Rev. E 68:066614, 2003, DOI
  [10.1103/PhysRevE.68.066614](https://doi.org/10.1103/PhysRevE.68.066614)): the same sphere reads
  +0.72 % at τ = 0.6 and −9.65 % at τ = 3, while halfway TRT walls do not move with τ.

**C3.3 Zou & He 1997, pressure and velocity BCs.** **Verdict: build on (inlet/outlet).**
- **Citation.** Phys. Fluids 9(6):1591–1598, 1997. DOI [10.1063/1.869307](https://doi.org/10.1063/1.869307).
- **Method.** Unknown incoming populations from the prescribed velocity (or density) plus bounce-back of the
  non-equilibrium part normal to the boundary.
- **Limits.** Defined for flat, axis-aligned boundaries; corners need special treatment; unstable at high Re outlets —
  use regularised or convective/sponge outlets there.
- **D3Q19.** M. Hecht, J. Harting, *Implementation of on-site velocity boundary conditions for D3Q19 lattice
  Boltzmann simulations*, J. Stat. Mech. 2010, P01018. DOI
  [10.1088/1742-5468/2010/01/P01018](https://doi.org/10.1088/1742-5468/2010/01/P01018) (erratum J. Stat. Mech.
  2013, E02001, DOI [10.1088/1742-5468/2013/02/E02001](https://doi.org/10.1088/1742-5468/2013/02/E02001)). The
  transverse-momentum correction that carries Zou–He's bounce-back to D3Q19; with it, the base closure of every
  FieldCraft velocity inlet.

**C3.3a Guo, Zheng & Shi 2002, non-equilibrium extrapolation.** **Verdict: build on (uniform-pressure outlets).**
- **Citation.** Z. Guo, C. Zheng, B. Shi, *Non-equilibrium extrapolation method for velocity and pressure
  boundary conditions in the lattice Boltzmann method*, Chinese Physics 11:366–374 (2002).
  DOI [10.1088/1009-1963/11/4/310](https://doi.org/10.1088/1009-1963/11/4/310).
- **Used as.** `crates/lbm/src/outlet.rs` and the GPU pressure-preparation pass extrapolate the inner
  non-equilibrium populations and normal velocity while prescribing boundary density and zero
  tangential velocity. Implementation is independent, from the published method; no solver code
  was used. Constant-flow sweeps and the pressure-channel controls test the closure.
- **Also used as.** The TRT velocity-inlet correction (`crates/lbm/src/inlet.rs`, #820) takes the
  equilibrium/non-equilibrium split from it, but extrapolates only the non-equilibrium stress trace
  (`2 trace(inner1) − trace(inner2)`) and, through C3.3b, the high-frequency part of the density
  residual; the five deviatoric stress components and the prescribed velocity stay Zou–He's. This
  selective combination is our own, not the paper's closure.

**C3.3b Shapiro 1970, selective smoothing filters.** **Verdict: build on (TRT inlet density residual, #820).**
- **Citation.** R. Shapiro, *Smoothing, filtering, and boundary effects*, Reviews of Geophysics
  8(2):359–387 (1970). DOI [10.1029/RG008i002p00359](https://doi.org/10.1029/RG008i002p00359).
- **Also.** R. Shapiro, *Linear filtering*, Math. Comp. 29(132):1094–1097 (1975). DOI
  [10.1090/S0025-5718-1975-0389356-X](https://doi.org/10.1090/S0025-5718-1975-0389356-X): the order-2n operator in
  general, which removes the two-cell wave and, among such operators, damps every other wave least without a phase
  shift.
- **Method.** Repeated three-point smoothing combined into high-order filters whose response is one at
  zero wavenumber and zero at the two-cell wave; the n = 2 (fourth-order) one is `[−1, 4, 10, 4, −1]/16`, with
  response `1 − sin⁴(k/2)`.
- **Used as.** `crates/lbm/src/inlet.rs` and the GPU `inlet_apply` (on residuals staged by `inlet_prepare`) apply `I − S₁S₂` (S along
  each tangential axis, periodic sides wrapped, wall sides reflected) to the inlet's density
  extrapolation residual only, so the alternating boundary mode is removed while the slowly varying
  density, where extrapolating outright made long acoustic waves unstable, keeps Zou–He's value.
  Never applied to the bulk flow or the imposed velocity.

**C3.3c Velocity inlets tried for #820 and not adopted.** **Verdict: reference.**
- J. Latt, B. Chopard, O. Malaspinas, M. Deville, A. Michler, *Straight velocity boundaries in the lattice Boltzmann
  method*, Phys. Rev. E 77:056703, 2008. DOI [10.1103/PhysRevE.77.056703](https://doi.org/10.1103/PhysRevE.77.056703).
  The regularised reconstruction from the prescribed velocity and the non-equilibrium stress.
- Characteristic inlets: J. Izquierdo, N. Fueyo, *Characteristic nonreflecting boundary conditions for
  open boundaries in lattice Boltzmann methods*, Phys. Rev. E 78:046707, 2008. DOI
  [10.1103/PhysRevE.78.046707](https://doi.org/10.1103/PhysRevE.78.046707) (D2Q9 MRT; LODI amplitudes with a pressure
  relaxation, velocity bounce-back); S. Heubes, A. Bartel, M. Ehrhardt, *Characteristic boundary conditions in the
  lattice Boltzmann method for fluid and gas dynamics*, J. Comput. Appl. Math. 262:51–61, 2014. DOI
  [10.1016/j.cam.2013.09.019](https://doi.org/10.1016/j.cam.2013.09.019) (D2Q9 BGK; LODI density and velocity, then
  equilibrium or extrapolated non-equilibrium populations).
- **Tried as.** On the #820 box at τ⁺ = 0.5005, U = 0.05, Smagorinsky 0.1: a LODI boundary density (outgoing
  amplitude from one-sided interior differences, the velocity held, a pressure relaxation of 0–0.5 per step) with
  velocity bounce-back, equilibrium, extrapolated or regularised populations; also the Latt et al. inlet, plain
  equilibrium and full non-equilibrium extrapolation. With Λ = 3/16 every one went unstable; with a near-BGK Λ (bulk
  stable) they failed or kept departures of 1e-3–1e-2 against a 1e-6 seed. None was shown near τ = ½ in its paper.
  From τ⁺ = 0.505 to 0.52 (no turbulence model, Λ = 3/16) the LODI inlet fails at every τ⁺, with bounce-back
  (steps 1 150–22 000) or regularised populations (300–11 500), and Latt et al.'s below 0.52 (400–1 000); the
  comparison table is in `docs/verification.md`. The adopted inlet (C3.3e) is FieldCraft's own and completed
  30 000 steps at each tested τ⁺ (0.505, 0.507, 0.51 and 0.52).

**C3.3d Selective filters and absorbing layers in LBM, considered for #820.** **Verdict: reference.**
- D. Ricot, S. Marié, P. Sagaut, C. Bailly, *Lattice Boltzmann method with selective viscosity filter*, J. Comput.
  Phys. 228(12):4478–4490, 2009. DOI [10.1016/j.jcp.2009.03.030](https://doi.org/10.1016/j.jcp.2009.03.030). The LBM
  precedent for a selective spatial filter (3- to 9-point stencils) that removes the high-wavenumber modes von
  Neumann analysis finds unstable while leaving large scales alone; it filters the flow itself (the populations,
  the macroscopic fields or the collision), which changes the effective viscosity at high wavenumbers everywhere.
- H. Xu, P. Sagaut, *Analysis of the absorbing layers for the weakly-compressible lattice Boltzmann methods*,
  J. Comput. Phys. 245:14–42, 2013. DOI [10.1016/j.jcp.2013.02.051](https://doi.org/10.1016/j.jcp.2013.02.051);
  A. Najafi-Yazdi, L. Mongeau, *An absorbing boundary condition for the lattice Boltzmann method based on the
  perfectly matched layer*, Comput. Fluids 68:203–218, 2012. DOI
  [10.1016/j.compfluid.2012.07.017](https://doi.org/10.1016/j.compfluid.2012.07.017). Sponge and PML layers that
  absorb outgoing acoustic waves over a band of cells next to the boundary.
- **Why not used for #820.** The #820 mode is born in the inlet's own closure (its density/kinetic coupling, see
  C3.3e), with the two-cell wavelength along the inlet plane; it is not an outgoing wave that reflects. A sponge or
  PML damps waves crossing a layer of cells but leaves the closure that feeds the mode as it is, and it changes the
  flow (and the domain) in that layer; Ricot et al.'s filter would act on the bulk, which #820 rules out (collision
  and viscosity stay as set). FieldCraft takes Ricot et al.'s idea, a selective filter that removes only the
  unstable high-wavenumber part, and applies it to the inlet's density residual alone. Neither absorbing layer was
  implemented and measured.

**C3.3e The TRT velocity inlet (#820): FieldCraft's own combination.** **Verdict: build on (own method).**
- **Parts.** Base closure: Zou & He 1997 with Hecht & Harting 2010 (C3.3). Extrapolation: Guo, Zheng & Shi 2002's
  equilibrium/non-equilibrium split and two-point extrapolation (C3.3a), of the non-equilibrium stress trace and
  the density only. Filter: Shapiro's n = 2 operator (C3.3b) as `I − S₁S₂` on the density residual
  `2ρ₁ − ρ₂ − ρ_ZH`, after Ricot et al. 2009's idea of filtering only the unstable high wavenumbers (C3.3d).
- **What is new.** The cited inflow conditions do not filter the density of the inlet reconstruction this way; the combination,
  and restricting it to the trace and the density residual, is ours. Each part alone, and full extrapolation, failed
  while it was built (module docs of `crates/lbm/src/inlet.rs`).
- **Consistency.** Each tangential filter pass is symmetric with unit row sums, so the density correction sums to
  zero over the face. This preserves Zou–He's net mass flux when the prescribed normal velocity is uniform; for a varying profile the
  flux correction is `Σ δρᵢ u_n,ᵢ`, which need not vanish. The equilibrium correction carries momentum `δρ u`, while
  the trace term carries no mass or momentum, so the prescribed velocity is exact; the five deviatoric stresses
  are untouched. Tested: `the_density_correction_adds_no_mass_over_a_face`,
  `correction_preserves_velocity_and_deviatoric_stress` (`inlet.rs`) and
  `a_duct_with_the_corrected_inlet_balances_its_mass_at_steady_state` (`tests/inlet_slip.rs`). Poiseuille converges
  at second order, as with Zou–He (`docs/verification.md`).
- **Tested range.** On the 16³ slip box at Mach 0.087, Λ = 3/16, without a turbulence model, checkerboard and
  broadband seeds stay bounded for 30 000 steps at τ⁺ = 0.505, 0.507, 0.51 and 0.52 (`docs/verification.md`).
  These finite-grid checks are not a general stability proof. The setup warns below 0.505 (C1.5).

**C3.4 Orlanski 1976, convective outflow condition.** **Verdict: build on (convective outlets, #599).**
- **Citation.** I. Orlanski, *A simple boundary condition for unbounded hyperbolic flows*, J. Comput. Phys.
  21(3):251–269, 1976 (DOI not checked).
- **Method.** At an open boundary every quantity obeys `∂φ/∂t + U ∂φ/∂n = 0`, discretised upwind and implicitly
  in time, `φ_N^{t+1} = (φ_N^t + λ φ_{N−1}^{t+1}) / (1 + λ)`, `λ = U Δt/Δx`; Orlanski estimates `U` from the
  interior, others prescribe it. For lattice Boltzmann it is applied to the unknown populations: Q. Lou, Z. Guo,
  B. Shi, PRE 87:063301, 2013; Z. Yang, Comput. Math. Appl. 65(2):160–171, 2013 (DOIs not checked).
- **Used as.** `Outflow::Convective` on a pressure face: the unknown populations convected with the cell's own
  outward speed, the cell then held at the face's density (`w_q δρ` on every population, the momentum unchanged),
  Zou–He where the flow comes back in (`fieldcraft_lbm::outlet`).
- **Limits.** Holding each cell at the face's pressure still reflects part of a strong vortex's pressure field;
  a characteristic (non-reflecting) outlet would pass it.

**C3.5 Poinsot & Lele 1992, characteristic (LODI) boundary conditions.** **Verdict: build on (characteristic
outlets, #904).**
- **Citation.** T. J. Poinsot, S. K. Lele, *Boundary conditions for direct simulations of compressible viscous
  flows*, J. Comput. Phys. 101:104–129, 1992. DOI [10.1016/0021-9991(92)90046-2](https://doi.org/10.1016/0021-9991(92)90046-2).
- **Method.** At a subsonic outlet the wave leaving the domain is computed from the interior, and the wave entering
  it is prescribed; a partially non-reflecting outlet sets the incoming wave to a relaxation of the pressure towards
  its target, `L₁ = K (p − p∞)`, `K = σ (1 − M²) c / L`.
- **Used as.** `Outflow::Characteristic` on a pressure face (`Flow::characteristic_outlet`): the linearised balance in
  density units advances each outlet cell's density and normal velocity, without the 1 − M² factor, and the cell
  takes the Guo, Zheng & Shi closure (C3.3a) at that state. Implementation is independent, from the paper.
- **Reflection.** L. Selle, F. Nicoud, T. Poinsot, *Actual impedance of nonreflecting boundary conditions: implications
  for computation of resonators*, AIAA J. 42(5):958–964, 2004, derive the relaxed outlet's `R(ω) = −1/(1 − 2iω/K)`, so
  `|R| = K/√(K² + 4ω²)`: a one-pole low-pass of rate K/2 on a fully reflected wave. The oracle case
  [`characteristic-outlet-reflection`](../../tests/oracle/characteristic-outlet-reflection/) checks that response in time. **σ.** D. H. Rudy, J. C. Strikwerda, *A
  nonreflecting outflow boundary condition for subsonic Navier–Stokes calculations*, J. Comput. Phys. 36:55–70, 1980
  (σ ≈ 0.25, the default).
- **Limits.** One-dimensional along the face's normal (no transverse terms); through the relaxation, waves slower than
  about K / 2 come back (|R| → 1 as ω → 0); besides it, the closure reflects directly 0.23 % of an incident pulse's
  peak at σ 0.25, 0.5 and 1.0. Where the flow comes back in, the outflow treatment is kept (a subsonic inflow needs more
  prescribed waves).

### C4. Grid refinement

**C4.1 Filippova & Hänel 1998; Dupuis & Chopard 2003.** **Verdict: build on (Dupuis–Chopard cell-vertex refinement).**
- O. Filippova, D. Hänel. *Grid Refinement for Lattice-BGK Models.* JCP 147(1):219–228, 1998. DOI [10.1006/jcph.1998.6089](https://doi.org/10.1006/jcph.1998.6089).
- A. Dupuis, B. Chopard. *Theory and applications of an alternative lattice Boltzmann grid refinement algorithm.* PRE 67:066707, 2003. DOI [10.1103/PhysRevE.67.066707](https://doi.org/10.1103/PhysRevE.67.066707).
- **Method.** Nested grids at ratio 2 with time-step ratio 2 (acoustic scaling); τ rescaled per level to keep ν;
  populations at the interface are rescaled non-equilibrium parts with spatial and temporal interpolation from the
  coarse level.
- **Limits.** Interface artefacts (spurious acoustic reflections); mass conservation not exact in the vertex scheme.

**C4.2 Rohde et al. 2006, mass-conservative cell-centred refinement.** **Verdict: build on (with the octree).**
- **Citation.** M. Rohde, D. Kandhai, J. J. Derksen, H. E. A. van den Akker. *A generic, mass conservative local grid refinement technique for lattice-Boltzmann schemes.* IJNMF 51(4):439–468, 2006. DOI [10.1002/fld.1140](https://doi.org/10.1002/fld.1140).
- **Method.** Volumetric (cell-centred) formulation: a coarse cell is split into 8 fine cells, populations are
  distributed homogeneously (explode) and gathered (coalesce) across levels; exactly mass conservative and naturally
  fits an octree with 2:1 balance.
- **Fit.** The M3 octree (2:1-balanced, adapted to the surface) is the same data structure. Reuse it.

**C4.3 Lagrava et al. 2012.** **Verdict: reference.** JCP 231(14):4808–4822, 2012. DOI [10.1016/j.jcp.2012.03.015](https://doi.org/10.1016/j.jcp.2012.03.015). Multi-domain refinement with filtering of the coarse-to-fine transfer (the Palabos approach; the paper is fine to read, the code is AGPL).

### C5. Turbulence

**C5.1 Smagorinsky LES in LBM: Smagorinsky 1963; Hou et al. 1995; Krafczyk, Tölke, Luo 2003.** **Verdict: build on.**
- J. Smagorinsky. Mon. Weather Rev. 91(3):99–164, 1963. DOI [10.1175/1520-0493(1963)091<0099:GCEWTP>2.3.CO;2](https://doi.org/10.1175/1520-0493(1963)091%3C0099:GCEWTP%3E2.3.CO;2).
- S. Hou, J. Sterling, S. Chen, G. D. Doolen. *A lattice Boltzmann subgrid model for high Reynolds number flows.* Fields Inst. Commun. 6:151–166, 1996 (Crossref year 1995). DOI [10.1090/fic/006/12](https://doi.org/10.1090/fic/006/12).
- M. Krafczyk, J. Tölke, L.-S. Luo. *Large-eddy simulations with a multiple-relaxation-time LBE model.* Int. J. Mod. Phys. B 17:33–39, 2003. DOI [10.1142/S0217979203017059](https://doi.org/10.1142/S0217979203017059).
- **Method.** The strain rate is local in LBM (from the non-equilibrium second moment), so `ν_t = (C_s Δ)² |S|` is
  computed without finite differences and enters as a local τ. Cheap and local.
- **Limits.** Smagorinsky is over-dissipative near walls (needs damping or a wall model) and in transition.
- **As implemented** (`crates/lbm/src/turbulence.rs`, #663/#664): Hou et al.'s closed-form local τ from the
  non-equilibrium flux `P = Π^neq + ½(uF + Fu)` of Guo's forcing, in both the regularised and the two-relaxation-time
  collision (τ⁻ follows τ⁺, keeping Λ); with heat, the turbulent diffusivity `α_t = ν_t / Pr_t` adds to each cell's
  τ_T. Opt-in Van Driest damping of the length scale near no-slip walls (C5.3; on the GPU too: Spalding's u_τ per wall cell and the damped constant per cell in f32). The GPU backend (`crates/lbm-gpu/src/lbm.wgsl`, #665) runs the same closed form in f32
  behind an override constant, so with the model off its kernels and results are bit-for-bit the earlier ones; the
  cell's ν_t reaches the scalar lattice through the moments buffer's spare component (no new buffer). Measured on an
  RTX 4070 Laptop GPU, 128³: within ±2.3 % of the model-off throughput with or without heat (the step is
  memory-bound).

**C5.1a Vreman 2004's eddy viscosity.** **Verdict: built on the CPU (`turbulence: {"type": "vreman"}`; `crates/lbm/src/vreman.rs`, `docs/manual/fluid/turbulence.md`); the GPU refuses it for now.**
- A. W. Vreman. *An eddy-viscosity subgrid-scale model for turbulent shear flow: Algebraic theory and applications.* Phys. Fluids 16(10):3670–3681, 2004. DOI [10.1063/1.1785131](https://doi.org/10.1063/1.1785131) (read from the author's copy, vremanresearch.nl).
- J. Jacob, O. Malaspinas, P. Sagaut, J. Turbul. 19:1051–1076, 2018 (C2.4a), §5: the model in a lattice Boltzmann
  large-eddy simulation, Δ = Δx on cubic cells, c = 2.5 C_s² with C_s = 0.18, ν_t added to τ (their eq. 60).
- **Method.** `ν_t = c √(B_β / α:α)` (eqs. 5–8), `α_ij = ∂_i u_j`, `β = Σ_m Δ_m² α_mi α_mj`, `B_β` the second invariant
  of β, `c ≈ 2.5 C_s²` (C_s = 0.17 gives c = 0.07, §II). B_β vanishes for exactly the thirteen locally laminar flow
  types (and their rotations of axes) whose theoretical subgrid dissipation is zero (§II, Appendix), so ν_t is zero
  in laminar shear and at a no-slip wall without damping, and positive without clipping.
- **As implemented.** From the paper alone (no code read). With Δ_m = Δx, B_β is computed as the sum of the squared
  2 × 2 minors of α (Cauchy–Binet; the same as eq. 8, never negative, and exactly 0 for a gradient with one nonzero
  row or column). α from the hybrid collision's finite differences (centred, one-sided next to a non-fluid cell or
  a non-periodic face, 0 with neither neighbour), of velocities from a pass before the collision: explicit, unlike
  Hou's implicit Smagorinsky. τ̄ = 3 (ν + ν_t) + ½ for every collision (TRT: τ⁻ follows keeping Λ; MRT: the five
  stresses); wall-model cells keep the wall rate; α_t = ν_t / Pr_t with heat. The step gives C_s (`constant`).
- **Note.** A rigid rotation has a rank-two gradient and gets ν_t = c Δx² |Ω| / √2: the paper's "rotations" are
  rotations of the coordinate axes, under which the zero set is invariant, not rotational flows.

**C5.3 Van Driest 1956 wall damping, with Spalding's law of the wall for u_τ.** **Verdict: build on.**
- E. R. Van Driest. *On turbulent flow near a wall.* J. Aeronaut. Sci. 23(11):1007–1011, 1956. DOI [10.2514/8.3713](https://doi.org/10.2514/8.3713).
- D. B. Spalding. *A single formula for the "law of the wall".* J. Appl. Mech. 28(3):455–458, 1961. DOI [10.1115/1.3641728](https://doi.org/10.1115/1.3641728).
- P. Moin, J. Kim. *Numerical investigation of turbulent channel flow.* JFM 118:341–377, 1982. DOI [10.1017/S0022112082001116](https://doi.org/10.1017/S0022112082001116) (Smagorinsky with Van Driest damping in a channel LES).
- P.-E. Danielsson. *Euclidean distance mapping.* Comput. Graph. Image Process. 14(3):227–248, 1980. DOI [10.1016/0146-664X(80)90054-4](https://doi.org/10.1016/0146-664X(80)90054-4) (vector propagation of the nearest wall point).
- **Method.** The mixing length `l = C Δ (1 − exp(−y⁺/A⁺))`, A⁺ = 26, so the eddy viscosity vanishes like y⁺² at the
  wall instead of peaking there.
- **As implemented** (`crates/lbm/src/wall.rs`, #664): opt-in (`van_driest`: A⁺). Each fluid cell with a no-slip
  bounce-back link takes the wall point halfway along it; the other cells take the nearest wall point by vector
  propagation over 26 neighbours (exact for plane walls). Before each collision each wall cell's u_τ is solved from
  Spalding's law (κ = 0.4, B = 5.5) with its speed parallel to the wall, relative to the wall, and its distance; every
  cell is damped with its wall point's u_τ.
- **Limits.** One wall point per cell (the nearest), the spreading does not cross periodic faces, and on coarse grids
  the first cell's u_τ is only as good as Spalding's law at its y⁺.

**C5.4 Wall model: Malaspinas & Sagaut 2014's first-node reconstruction, with Musker's profile.** **Verdict: build on.**
- O. Malaspinas, P. Sagaut. *Wall model for large-eddy simulation based on the lattice Boltzmann method.* J. Comput. Phys. 275:25–40, 2014. DOI [10.1016/j.jcp.2014.06.020](https://doi.org/10.1016/j.jcp.2014.06.020) (C5.2).
- U. Piomelli, E. Balaras. *Wall-layer models for large-eddy simulations.* Annu. Rev. Fluid Mech. 34:349–374, 2002. DOI [10.1146/annurev.fluid.34.082901.144919](https://doi.org/10.1146/annurev.fluid.34.082901.144919).
- S. Kawai, J. Larsson. *Wall-modeling in large eddy simulation: length scales, grid resolution, and accuracy.* Phys. Fluids 24:015105, 2012. DOI [10.1063/1.3678331](https://doi.org/10.1063/1.3678331) (where to sample the wall model's velocity).
- A. J. Musker. *Explicit expression for the smooth wall velocity distribution in a turbulent boundary layer.* AIAA J. 17(6):655–657, 1979. DOI [10.2514/3.61193](https://doi.org/10.2514/3.61193) (the profile, with the constants Malaspinas & Sagaut print).
- **As implemented** (`crates/lbm/src/wall.rs`, `wall_model: "musker"`, #664): before each collision the second
  cell's velocity gives u_τ through the wall law; the first cell's velocity is set from the law, its density and
  regularised non-equilibrium stress come from its known populations (the unknown ones mirrored), all its populations
  are rebuilt, and it relaxes with ν plus a Van Driest mixing-length eddy viscosity (κ 0.384, A⁺ 26).
- **Deviations from the paper.** The regularised or TRT collision where MRT (C2.1) is not chosen; moving walls taken relative to their velocity; the reported wall force is the bounce-back's momentum
  exchange, not the modelled stress.
- **Reproduced (2026-10-27).** The paper's Re_τ 950 channel reproduces its Table 1 E within 8 % and
  its C_f by the model's u_τ within 4.22 % of Dean, but the drag the flow carries is 14–17 % below Dean
  (docs/manual/fluid/les.md). The paper reports C_f from the model's u_τ, which does not show this.
- **Earlier attempt, withdrawn.** Imposing τ_w through the first cell's own viscosity (ν_w = u_τ² y / U) went
  unstable on every channel grid at Re_τ 550 and 1000: it replaced the eddy viscosity that held those cells stable.

**C5.5 Wall-modelled LES since 2012: imposing the stress, and the eddy viscosity below the matching height (survey 2026-10-27).** **Verdict: reference.**
- **Why.** Malaspinas & Sagaut (C5.4) impose a velocity on the first cell and carries 14–17 % too little drag. Imposing the
  stress closes that gap by construction, but in our runs the first two or three cells then come out slow and the
  skin friction moves with the matching height. The papers below are what the field does about each part.
- **Stress imposition in LBM.**
  - H. Asmuth, C. F. Janßen, H. Olivares-Espinosa, S. Ivanell. *Wall-modeled lattice Boltzmann large-eddy simulation of neutral atmospheric boundary layers.* Phys. Fluids 33:105111, 2021. DOI [10.1063/5.0065701](https://doi.org/10.1063/5.0065701). A slip bounce-back that carries the modelled stress; the first node's velocity is under-predicted at every resolution, and an SGS model whose ν_t vanishes at the wall gives large near-wall gradients, possibly reversed wall velocities.
  - Y. Kuwata, K. Suga. *Wall-modeled large eddy simulation of turbulent heat transfer by the lattice Boltzmann method.* J. Comput. Phys. 433:110186, 2021. DOI [10.1016/j.jcp.2021.110186](https://doi.org/10.1016/j.jcp.2021.110186). Specular reflection with a body force carrying the wall stress.
  - M. Han, R. Ooka, H. Kikumoto. *A wall function approach in lattice Boltzmann method: algorithm and validation using turbulent channel flow.* Fluid Dyn. Res. 53:045506, 2021. DOI [10.1088/1873-7005/ac1782](https://doi.org/10.1088/1873-7005/ac1782). An on-node bounce-back whose diagonals into the fluid are the specular images of the incoming ones plus Spalding's stress at the node one cell above (their eq. 14). The half cell's body force (½ ρ a) goes to the wall: the term their momentum equation leaves unstated; the balance is S. B. Pope, *Turbulent Flows*, Cambridge University Press 2000, doi [10.1017/CBO9780511840531](https://doi.org/10.1017/CBO9780511840531), the balance of mean forces. `spalding_bounce` implements eq. 14 as stated (CPU; `crates/lbm/src/bounce.rs`, the paper's Table A-1 numbering mapped to ours by velocity vector). `spalding_bounce_halfway` (method two as run so far) is our halfway variant, not their scheme: the wall half a cell outside the outermost cells, specular reflection there, each wall cell's own stress at half a cell taken off its inward diagonals after streaming; with the halfway variant their channel is not reproduced with their MRT at C_s 0.1 (docs/verification.md).
  - None of these reports the carried skin friction within 5 % on 20–30 cells per δ.
- **Wall law of the one-equation model.**
  - P. R. Spalart, S. R. Allmaras. *A one-equation turbulence model for aerodynamic flows.* AIAA Paper 92-0439, 1992, DOI [10.2514/6.1992-439](https://doi.org/10.2514/6.1992-439); La Recherche Aérospatiale 1:5–21, 1994. Its sections "Near-wall region, high Reynolds number" (c_w1 = c_b1/κ² + (1 + c_b2)/σ balances the log layer) and "Near-wall region, finite Reynolds number" (eqs. 7–9: χ = κ y⁺ and S̃ = u_τ/(κy) all the way to the wall, eq. 9 in equilibrium down to d = 0) make χ = κ y⁺ an exact solution of the steady equation in a constant-stress layer; `spalart_allmaras_bounce` (`crates/lbm/src/sa_law.rs`) takes that layer's velocity profile, integrated in closed form, as the on-node wall's law, and sets ν̃ = κ u_τ y at the first interior node.
- **Velocity imposition in LBM.** A. Pasquali, M. Geier, M. Krafczyk, *Near-wall treatment for the simulation of turbulent flow by the cumulant lattice Boltzmann method*, Comput. Math. Appl. 79:195–212, 2020, DOI [10.1016/j.camwa.2017.11.022](https://doi.org/10.1016/j.camwa.2017.11.022), and M. Haussmann et al., Comput. Math. Appl. 78:3285–3302, 2019, DOI [10.1016/j.camwa.2019.04.033](https://doi.org/10.1016/j.camwa.2019.04.033), drive the channel with the model's u_τ and normalise by it. Neither reports the carried drag beside it.
- **Removing the log-layer mismatch (finite volume).**
  - Kawai & Larsson 2012 (C5.4): sample the wall model at the third cell or above, and converge by refining at fixed h/δ.
  - X. I. A. Yang, G. I. Park, P. Moin. *Log-layer mismatch and modeling of the fluctuating wall stress in wall-modeled large-eddy simulations.* Phys. Rev. Fluids 2:104601, 2017. DOI [10.1103/PhysRevFluids.2.104601](https://doi.org/10.1103/PhysRevFluids.2.104601). A time filter on the wall model's input.
  - H. J. Bae, A. Lozano-Durán, S. T. Bose, P. Moin. *Dynamic slip wall model for large-eddy simulation.* J. Fluid Mech. 859:400–432, 2019. DOI [10.1017/jfm.2018.838](https://doi.org/10.1017/jfm.2018.838). The SGS eddy viscosity kept non-zero at the wall.
  - R. DeLeon, I. Senocak. *The role of bulk eddy-viscosity variation on the log-layer mismatch observed in wall-modeled large-eddy simulations.* arXiv:[1712.08035](https://arxiv.org/abs/1712.08035), 2017. A near-wall mixing length with the bulk held: C_f error from 14.1 % to 2.5 % at Re_τ 2000.
  - H.-C. Liu, C.-X. Xu, W.-X. Huang. *A total-shear-stress-conserved wall model for large-eddy simulation of high-Reynolds number wall turbulence.* arXiv:[2411.12402](https://arxiv.org/abs/2411.12402), 2024 (preprint). The eddy viscosity in the first cells set from the total-stress balance; wall stress within 4 % of DNS for Re_τ 550–4200.
  - S. T. Bose, G. I. Park. *Wall-modeled large-eddy simulation for complex turbulent flows.* Annu. Rev. Fluid Mech. 50:535–561, 2018. DOI [10.1146/annurev-fluid-122316-045241](https://doi.org/10.1146/annurev-fluid-122316-045241). Review.
- **Common thread.** Every approach that reaches the 5 % class gives the cells between the wall and the matching
  height a modelled stress that carries what the resolved field cannot.

**C5.2 Malaspinas & Sagaut 2012, 2014 — consistent SGS and wall models.** **Verdict: reference (wall model later).**
- *Consistent subgrid scale modelling for lattice Boltzmann methods.* JFM 700:514–542, 2012. DOI [10.1017/jfm.2012.155](https://doi.org/10.1017/jfm.2012.155).
- *Wall model for large-eddy simulation based on the lattice Boltzmann method.* JCP 275:25–40, 2014. DOI [10.1016/j.jcp.2014.06.020](https://doi.org/10.1016/j.jcp.2014.06.020).
- **Method.** Derives the SGS closure consistently from the filtered LB equation; the wall model imposes a log-law
  (Musker profile) wall shear stress through a regularised BC at the first off-wall node.
- **Use.** Wall-modelled LES is what makes industrial-Re external flow tractable; it comes after laminar validation.

### C6. Memory layouts and GPU

**C6.1 Bailey et al. 2009, AA pattern.** **Verdict: build on.**
- **Citation.** P. Bailey, J. Myre, S. D. C. Walsh, D. J. Lilja, M. O. Saar. *Accelerating Lattice Boltzmann Fluid Flow Simulations Using Graphics Processors.* ICPP 2009, 550–557. DOI [10.1109/ICPP.2009.38](https://doi.org/10.1109/ICPP.2009.38).
- **Method.** One population array updated in place by alternating two kernels (even step: read/write own cell
  reversed; odd step: read/write neighbours), halving memory against the two-array (A–B) scheme with no extra traffic.
- **Limits.** Even/odd steps have different index maps; boundaries must be written for both.

**C6.2 Geier & Schönherr 2017, esoteric twist.** **Verdict: reference (alternative to AA).**
- **Citation.** *Esoteric Twist: An Efficient in-Place Streaming Algorithmus for the Lattice Boltzmann Method on Massively Parallel Hardware.* Computation 5(2):19, 2017. DOI [10.3390/computation5020019](https://doi.org/10.3390/computation5020019).
- **Method.** In-place streaming with a single kernel by storing populations at "twisted" locations (each cell owns
  the populations pointing in negative directions of itself and its neighbours), with pointer swaps instead of
  alternating kernels; works on sparse/block grids.
- **Also.** Lehmann 2022, *Esoteric Pull and Esoteric Push*, Computation 10(6):92, DOI [10.3390/computation10060092](https://doi.org/10.3390/computation10060092): simpler variants. The paper is open access and readable; its author's code (FluidX3D) is non-commercial: FORBIDDEN.
- Wittmann et al. 2013, *Comparison of different propagation steps for lattice Boltzmann methods*, Comput. Math. Appl. 65(6):924–935, DOI [10.1016/j.camwa.2012.05.002](https://doi.org/10.1016/j.camwa.2012.05.002): measured comparison of A–B, AA, esoteric twist and others on CPUs. **Reference.**

**C6.3 Tölke & Krafczyk 2008; Latt et al. 2021.** **Verdict: reference.**
- J. Tölke, M. Krafczyk. *TeraFLOP computing on a desktop PC with GPUs for 3D CFD.* Int. J. Comput. Fluid Dyn. 22(7):443–456, 2008. DOI [10.1080/10618560802238275](https://doi.org/10.1080/10618560802238275). (DOI resolves; publisher page 403 to a script.)
- J. Latt, C. Coreixas, J. Beny. *Cross-platform programming model for many-core lattice Boltzmann simulations.* PLoS ONE 16(4):e0250306, 2021. DOI [10.1371/journal.pone.0250306](https://doi.org/10.1371/journal.pone.0250306). Code STLBM: MIT, READ OK — the best readable reference for data layouts (AoS vs SoA, AA) with measured performance.
- J. Latt et al. *Palabos: Parallel Lattice Boltzmann Solver.* Comput. Math. Appl. 81:334–350, 2021. DOI [10.1016/j.camwa.2020.03.022](https://doi.org/10.1016/j.camwa.2020.03.022). Paper: read for architecture (block-structured multi-block, data processors). Code: AGPL, FORBIDDEN.

**Cost model.** LBM is memory-bound: a D3Q19 update moves 2 × 19 populations. In f32 that is 152 B/cell/step,
so a 500 GB/s GPU tops out near 3 G cell-updates/s and a 50 GB/s CPU near 0.3 G (half in f64). Memory: AA-pattern
D3Q19 f32 ≈ 80 B/cell (with flags): 10⁸ cells ≈ 8 GB. These numbers decide the GPU question (E3).

### C7. Free-surface LBM

**C7.1 Körner et al. 2005; Thürey 2007; Thürey & Rüde 2009.** **Verdict: reference (a later milestone).**
- C. Körner, M. Thies, T. Hofmann, N. Thürey, U. Rüde. *Lattice Boltzmann Model for Free Surface Flow for Modeling Foaming.* J. Stat. Phys. 121:179–196, 2005. DOI [10.1007/s10955-005-8879-8](https://doi.org/10.1007/s10955-005-8879-8).
- N. Thürey. *Physically based animation of free surface flows with the lattice Boltzmann method.* PhD thesis, FAU Erlangen-Nürnberg, 2007. PDF https://www10.cs.fau.de/publications/dissertations/Diss_2007-Thuerey.pdf (200, application/pdf; title page not machine-checked).
- N. Thürey, U. Rüde. *Stable free surface flows with the lattice Boltzmann method on adaptively coarsened grids.* Comput. Vis. Sci. (Crossref issue year 2008; volume/pages not checked). DOI [10.1007/s00791-008-0090-4](https://doi.org/10.1007/s00791-008-0090-4).
- **Method.** Volume-of-fluid-like cell types (fluid, interface, gas) with a fill level; missing populations at the
  interface reconstructed from the gas pressure; mass exchange through links; cell conversion with flag
  propagation.
- **Solves.** Sloshing, slamming, filling — the FSI cases engineers ask for with water.
- **Limits.** Single-phase (gas pressure only); mass loss without care; many special cases in cell conversion.
- **Complexity.** High.

### C8. Validation cases

| Case | Reference | Expected |
|---|---|---|
| Poiseuille channel/pipe | analytic | parabolic profile; second-order convergence with halfway BB (TRT magic Λ gives exact steady result) |
| Couette, Womersley | analytic | linear profile; Womersley oscillatory solution |
| Taylor–Green vortex (decay) | analytic | `exp(−2νk²t)` decay; measures viscosity and order |
| Lid-driven cavity Re 100–1000 | U. Ghia, K. N. Ghia, C. T. Shin, JCP 48(3):387–411, 1982, DOI [10.1016/0021-9991(82)90058-4](https://doi.org/10.1016/0021-9991(82)90058-4) | published numerical reference values (not analytic: owner decision, same as Taylor bar) |
| Flow past a cylinder 2D-1/2D-2/3D | M. Schäfer, S. Turek, *Benchmark computations of laminar flow around a cylinder*, NNFM 52:547–566, 1996, DOI [10.1007/978-3-322-89849-4_39](https://doi.org/10.1007/978-3-322-89849-4_39); LBM results: J. Geller et al., Comput. Fluids 35:888–897, 2006, DOI [10.1016/j.compfluid.2005.08.009](https://doi.org/10.1016/j.compfluid.2005.08.009) | drag/lift coefficient intervals and Strouhal number given by the benchmark (published numerical reference) |
| Sphere Stokes drag | analytic | `F = 6πμRU` (with confinement correction) |
| Differentially heated cavity Ra 10³–10⁶ | G. de Vahl Davis, *Natural convection of air in a square cavity: a bench mark numerical solution*, Int. J. Numer. Meth. Fluids 3:249–264, 1983 | hot-wall Nusselt numbers (published numerical reference) |
| Cavity with a centred conducting body (conjugate) | J. M. House, C. Beckermann, T. F. Smith, *Effect of a centered conducting body on natural convection heat transfer in an enclosure*, Numer. Heat Transfer A 18(2):213–225, 1990, DOI [10.1080/10407789008944791](https://doi.org/10.1080/10407789008944791) | hot-wall Nusselt numbers at Ra 10⁵ for conductivity ratios 0.2, 1, 5, and the conduction limit (Table 3; published numerical reference) |
| Vented cavity with a passive conducting cylinder (conjugate, curved interface) | M. M. Rahman, M. A. Alim, S. Saha, M. K. Chowdhury, *Mixed Convection in a Vented Square Cavity with a Heat Conducting Horizontal Solid Circular Cylinder*, J. Naval Architecture and Marine Engineering 5(2):37–46, 2008, DOI [10.3329/jname.v5i2.2504](https://doi.org/10.3329/jname.v5i2.2504) | heated right-wall mean Nu at Re = 100, Pr = 0.71, Ri = 1, D/L = 0.2 and ks/kf = 5 (Table 1; published numerical reference); short slot passages are an explicit model difference, and the mean-temperature integration domain is ambiguous |
| Square array of cylinders, conduction (conjugate, curved interfaces) | W. T. Perrins, D. R. McKenzie, R. C. McPhedran, *Transport properties of regular arrays of cylinders*, Proc. R. Soc. Lond. A 369:207–225, 1979; the coefficients from the lattice sums of Y. A. Godin, J. Math. Phys. 53:063703, 2012 | effective conductivity series at a given area fraction (analytic, truncated series); Keller's reciprocity k(κ) k(1/κ) = 1 |

### C9. Heat: the scalar lattice and conjugate heat transfer, as implemented

- **Temperature lattice.** D3Q7 passive scalar on the flow's links, equilibrium linear in u
  (T. Krüger et al., *The Lattice Boltzmann Method: Principles and Practice*, Springer 2017,
  ch. 8), two relaxation times with Λ_T fixed (I. Ginzburg, Adv. Water Resour. 28:1171, 2005:
  the antisymmetric rate sets the diffusivity, and with Λ_T fixed the steady solution and its
  anti-bounce-back walls do not depend on it; #629); its velocity-dependent numerical diffusion −(τ_T − ½) u² (B. Chopard, J.-L. Falcone,
  J. Latt, Eur. Phys. J. Special Topics 171:245–249, 2009) bounds the lattice speed of a heat
  problem. Held temperatures by anti-bounce-back, fluxes added to the bounced population.
- **Conduction in solids.** Cell-centred finite volumes on the lattice's cells with the
  harmonic mean of the two cells' conductivities on each face (S. V. Patankar, *Numerical Heat
  Transfer and Fluid Flow*, Hemisphere 1980, ch. 4), explicit and sub-cycled under its stability
  limit (`fieldcraft_lbm::conduction`).
- **Fluid–solid interface.** Each scalar link into a conducting cell is an anti-bounce-back at
  the temperature that equalises the conductive fluxes of the two half cells, and the heat it
  takes is given to the solid cell: continuity of temperature and flux with heat conserved to
  round-off. The link's heat is affine in the solid's temperature, so the solid takes it
  point-implicitly (an explicit link needs `Σ 2 w_q k_s / (k_s + k_f) < ρ c / (ρ c)_f`, which a
  corner cell of aluminium in water breaks). Interface conditions for the thermal lattice equation, conjugate ones among them:
  L. Li, R. Mei, J. F. Klausner, *Boundary conditions for thermal lattice Boltzmann equation
  method*, J. Comput. Phys. 237:366–395, 2013.
- **Thermal contacts.** A paste, pad or gap filler between two conducting solids is not
  resolved: its resistance per area adds in series with the two half cells on every face
  between the bodies' cells, `g = 1 / (1/(2 k_a) + 1/(2 k_b) + R (ρ c)_f Δx / Δt)` in lattice
  units (the contact resistance of a composite wall's series circuit: F. P. Incropera,
  D. P. DeWitt, T. L. Bergman, A. S. Lavine, *Fundamentals of Heat and Mass Transfer*, 7th ed.,
  Wiley 2011, §3.1.4). Both cells see the same conductance, so heat is conserved, and a
  resistance only lowers it, so the sub-cycling limit holds. Between a solid and the fluid
  there is none yet.
- **Thin walls.** A zero-thickness sheet on a lattice face: halfway bounce-back on each side for
  the flow (C3.1), and on the scalar lattice an anti-bounce-back on each side whose two surface
  temperatures obey Fourier's law through the sheet's conductance G (the same series circuit,
  Incropera et al. §3.1): the two crossing populations exchange `H = (a − b) G / (G + 1/8)`,
  conserved face by face and unconditionally stable (`fieldcraft_lbm::baffle`; #836).
- **Limits.** Staircase interfaces (cell faces, not the true surface): curved interfaces lose
  accuracy, which cut cells with the flux on the true surface recover; a steady run scales the
  solids' heat capacity, so its transient is not physical.
- **Melting and freezing.** The total-enthalpy lattice of R. Huang, H. Wu, P. Cheng, *A new
  lattice Boltzmann model for solid–liquid phase change*, Int. J. Heat Mass Transfer 59:295–301,
  2013: the scalar lattice carries E = T + (L/c) f_l, its rest equilibrium shifted by E − T, so the
  latent heat needs no source term and no iteration (the enthalpy method, V. R. Voller, Numer.
  Heat Transfer B 17:155, 1990). The flow stops in frozen cells by the enthalpy–porosity
  Carman–Kozeny resistance of V. R. Voller, C. Prakash, Int. J. Heat Mass Transfer 30:1709, 1987,
  taken implicitly as Guo and Zhao's porous force. Verified against Neumann's two-phase Stefan
  solution (H. S. Carslaw, J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed., 1959, §11.2).
  The front is diffuse over a cell, so the flow along it converges at first order; an immersed
  or partial bounce-back front (Huang & Wu, J. Comput. Phys. 294:346, 2015) would sharpen it.

### C10. Shear-dependent (generalised Newtonian) viscosity, as implemented

**Verdict: built on the CPU (`crates/lbm/src/rheology.rs`, the models in `fieldcraft_model::Fluid`, #156); the GPU, turbulence models and porous zones refuse it for now.**
- **Local shear rate.** The non-equilibrium momentum flux carries the strain rate, `P ≈ −2 ρ c_s² τ S` (Krüger et
  al. 2017, C1.2, §4.1 and §6.3), so `γ̇ = |P| / (√2 ρ c_s² τ)` with no finite differences. J. Boyd, J. Buick,
  S. Green. *A second-order accurate lattice Boltzmann non-Newtonian flow model.* J. Phys. A: Math. Gen.
  39(46):14241–14247, 2006. DOI [10.1088/0305-4470/39/46/001](https://doi.org/10.1088/0305-4470/39/46/001): the
  shear rate from the same moments, second order in power-law channel flow.
- **Bounded relaxation time.** S. Gabbanelli, G. Drazer, J. Koplik. *Lattice Boltzmann method for non-Newtonian
  (power-law) fluids.* PRE 72:046312, 2005. DOI [10.1103/PhysRevE.72.046312](https://doi.org/10.1103/PhysRevE.72.046312):
  τ held within a stable range (a shear-thinning fluid at rest otherwise reaches an unbounded viscosity). We hold
  each cell's τ⁺ in `[0.505, 5]`, count the clamped cells and report them; a fluid floored at every shear rate is
  refused.
- **The cell's τ.** τ and γ̇ depend on each other, but `σ = τ γ̇ = 3 |P| / (√2 ρ)` is known, so each cell solves
  `τ − ½ − 3 ν(σ/τ) = 0`, which has one root because the shear stress `η(γ̇) γ̇` grows with γ̇ for every model here.
  Regula falsi with the Illinois modification, bracketed by the τ range and capped at 64 iterations:
  M. Dowell, P. Jarratt. *A modified regula falsi method for computing the root of an equation.* BIT 11(2):168–174,
  1971. DOI [10.1007/BF01934364](https://doi.org/10.1007/BF01934364). With a constant viscosity the first step lands
  on the Newtonian τ, so the Newtonian limits match the Newtonian solver bit for bit.
- **Models.** Power law; Carreau–Yasuda (P. J. Carreau, Trans. Soc. Rheol. 16(1):99–127, 1972,
  DOI [10.1122/1.549276](https://doi.org/10.1122/1.549276); K. Yasuda, R. C. Armstrong, R. E. Cohen, Rheol. Acta
  20:163–178, 1981, DOI [10.1007/BF01513059](https://doi.org/10.1007/BF01513059)); Cross (M. M. Cross, J. Colloid
  Sci. 20(5):417–437, 1965, DOI [10.1016/0095-8522(65)90022-X](https://doi.org/10.1016/0095-8522(65)90022-X));
  Cross-WLF for polymer melts, which reads each cell's temperature from the scalar lattice: C. A. Hieber, S. F. Shen.
  *A finite-element/finite-difference simulation of the injection-molding filling process.* J. Non-Newtonian Fluid
  Mech. 7(1):1–32, 1980. DOI [10.1016/0377-0257(80)85012-9](https://doi.org/10.1016/0377-0257(80)85012-9), with the
  shift of M. L. Williams, R. F. Landel, J. D. Ferry, J. Am. Chem. Soc. 77(14):3701–3707, 1955.
  DOI [10.1021/ja01619a008](https://doi.org/10.1021/ja01619a008). The closed form of power-law Poiseuille flow:
  R. B. Bird, R. C. Armstrong, O. Hassager, *Dynamics of Polymeric Liquids* vol. 1, 2nd ed., Wiley 1987, ch. 4.
- **Verification.** Theory only so far: power-law Poiseuille flow against its closed form (n = 0.5 and 1.5,
  `tests/oracle/power-law-poiseuille-*`), the Newtonian limits and Carreau–Yasuda's plateaus. A published benchmark
  or experiment with tabulated channel or pipe data is still open.

---

## Part D: Fluid–structure interaction

### D1. Immersed boundary

**D1.1 Peskin 2002.** **Verdict: build on.**
- **Citation.** C. S. Peskin. *The immersed boundary method.* Acta Numerica 11:479–517, 2002. DOI [10.1017/S0962492902000077](https://doi.org/10.1017/S0962492902000077).
- **Method.** The structure is a Lagrangian set of points on a fixed Eulerian fluid grid; regularised delta functions
  (2-, 3-, 4-point kernels with stated moment conditions) spread structure forces to the grid and interpolate fluid
  velocity back. No body-fitted fluid mesh, so arbitrarily large motion is free.
- **Limits.** The interface is smeared over ~2 cells (first-order near the wall); force is computed from the
  structure's constitutive law (classic) which brings a stiff time-step restriction for stiff structures.
- **Code.** IBAMR (BSD-3-style): READ OK. IB2d (GPL-3.0): FORBIDDEN.

**D1.2 Mittal & Iaccarino 2005; Uhlmann 2005.** **Verdict: reference / build on.**
- R. Mittal, G. Iaccarino. *Immersed boundary methods.* Annu. Rev. Fluid Mech. 37:239–261, 2005. DOI [10.1146/annurev.fluid.37.061903.175743](https://doi.org/10.1146/annurev.fluid.37.061903.175743). (Review: continuous vs discrete forcing, sharp-interface methods.)
- M. Uhlmann. *An immersed boundary method with direct forcing for the simulation of particulate flows.* JCP 209(2):448–476, 2005. DOI [10.1016/j.jcp.2005.03.017](https://doi.org/10.1016/j.jcp.2005.03.017). Direct forcing: the force is whatever makes the interpolated fluid velocity equal the structure velocity, so no stiff spring. **Build on.**

**D1.3 Feng & Michaelides 2004; Wu & Shu 2009 — IB-LBM.** **Verdict: build on (Wu–Shu).**
- Z.-G. Feng, E. E. Michaelides. *The immersed boundary-lattice Boltzmann method for solving fluid–particles interaction problems.* JCP 195(2):602–628, 2004. DOI [10.1016/j.jcp.2003.10.013](https://doi.org/10.1016/j.jcp.2003.10.013).
- J. Wu, C. Shu. *Implicit velocity correction-based immersed boundary-lattice Boltzmann method and its applications.* JCP 228(6):1963–1979, 2009. DOI [10.1016/j.jcp.2008.11.019](https://doi.org/10.1016/j.jcp.2008.11.019).
- **Method.** Feng–Michaelides: penalty (feedback) forcing in LBM via a body-force term. Wu–Shu: treat the velocity
  correction at all Lagrangian points implicitly — one small linear system per step (matrix of delta-kernel
  overlaps) — so the no-slip condition is satisfied exactly at the markers with no penetration.
- **Limits.** Wu–Shu solves a dense-ish system in the number of markers each step (factor once for rigid bodies,
  re-solve for deforming ones; use CG). Smeared interface, so wall shear is first-order.

**D1.4 Momentum-exchange bounce-back for moving bodies (Ladd C3.1, Bouzidi C3.2)** is the sharp-interface
alternative to IB in LBM: cells are uncovered/covered as the body moves (refill rule needed). **Verdict: reference** —
IB is simpler with a deforming FE surface; bounce-back is better for rigid or slowly deforming walls.

### D2. LBM coupled to finite elements

**D2.1 Kollmannsberger et al. 2009.** **Verdict: reference.** S. Kollmannsberger, S. Geller, A. Düster, J. Tölke, C. Sorger, M. Krafczyk, E. Rank. *Fixed-grid fluid–structure interaction in two dimensions based on a partitioned Lattice Boltzmann and p-FEM approach.* IJNME 79(7):817–845, 2009. DOI [10.1002/nme.2581](https://doi.org/10.1002/nme.2581). Partitioned implicit coupling (structure solved implicitly with high-order p-FEM) with interpolated bounce-back on a fixed LBM grid; includes Turek–Hron-type validation.

**D2.2 De Rosis et al. 2013/2014.** **Verdict: reference.** A. De Rosis, G. Falcucci, S. Ubertini, F. Ubertini. *A coupled lattice Boltzmann-finite element approach for two-dimensional fluid–structure interaction.* Comput. Fluids 86:558–568, 2013. DOI [10.1016/j.compfluid.2013.08.004](https://doi.org/10.1016/j.compfluid.2013.08.004). Explicit-in-time staggered LBM–FE coupling for flexible plates.

**D2.3 Li & Favier 2017.** **Verdict: build on (closest to our design).** Z. Li, J. Favier. *A non-staggered coupling of finite element and lattice Boltzmann methods via an immersed boundary scheme for fluid-structure interaction.* Comput. Fluids 143:90–102, 2017. DOI [10.1016/j.compfluid.2016.11.008](https://doi.org/10.1016/j.compfluid.2016.11.008). IB-LBM fluid coupled to a nonlinear FE structure with synchronous time stepping; validated on flexible-flag benchmarks.

**D2.4 Owen, Leonardi, Feng 2011.** **Verdict: reference.** IJNME 87(1–5):66–95, 2011 (online 2010). DOI [10.1002/nme.2985](https://doi.org/10.1002/nme.2985). LBM with immersed moving boundaries (partial-volume bounce-back) coupled to explicit discrete/finite elements — evidence that explicit structure + LBM with subcycling works.

### D3. Partitioned coupling and stability

**D3.1 Causin, Gerbeau, Nobile 2005, added mass.** **Verdict: build on (as the design constraint).**
- **Citation.** P. Causin, J.-F. Gerbeau, F. Nobile. *Added-mass effect in the design of partitioned algorithms for fluid–structure problems.* CMAME 194(42–44):4506–4527, 2005. DOI [10.1016/j.cma.2004.12.005](https://doi.org/10.1016/j.cma.2004.12.005).
- **Result.** For incompressible flow, explicit (loosely coupled) partitioned schemes are unconditionally unstable when
  the structure-to-fluid mass ratio falls below a geometry-dependent threshold — and refining Δt makes it *worse*.
  Strongly coupled (iterated) schemes converge only with relaxation whose required strength grows as the mass ratio
  drops.
- **Consequence.** Light structures in water (membranes, valves, Turek–Hron FSI3 with ρ_s/ρ_f = 1) need strong
  coupling with IQN (D3.3). Heavy structures (steel plates in water, anything in air) work loosely coupled.
- Also: C. Förster, W. A. Wall, E. Ramm, CMAME 196(7):1278–1293, 2007, DOI [10.1016/j.cma.2006.09.002](https://doi.org/10.1016/j.cma.2006.09.002) — the same instability for sequential staggered coupling, and why predictors don't cure it. **Reference.**
- Serino, Banks, Henshaw, Schwendeman 2019, *A stable added-mass partitioned (AMP) algorithm for elastic solids and incompressible flow*, JCP 399:108923, DOI [10.1016/j.jcp.2019.108923](https://doi.org/10.1016/j.jcp.2019.108923): Robin-type interface conditions derived from the solid's characteristics give a stable loosely coupled scheme even for light solids. **Reference (research; promising for explicit solids, whose characteristic impedance is cheap).**

**D3.2 Küttler & Wall 2008, Aitken relaxation.** **Verdict: build on (first strong coupling).**
- **Citation.** U. Küttler, W. A. Wall. *Fixed-point fluid–structure interaction solvers with dynamic relaxation.* Comput. Mech. 43:61–72, 2008. DOI [10.1007/s00466-008-0255-5](https://doi.org/10.1007/s00466-008-0255-5).
- **Method.** Fixed-point (Dirichlet–Neumann) iteration on the interface displacement with Aitken's Δ² dynamic
  relaxation factor computed from the last two residuals; also steepest-descent variants.
- **Limits.** Convergence degrades with strong added mass; still the cheapest robust starting point.
- **Complexity.** Low (≈100 lines).
- **Code.** 4C (LGPL-3.0): FORBIDDEN.

**D3.3 Degroote, Bathe, Vierendeels 2009, IQN-ILS.** **Verdict: build on (production strong coupling).**
- **Citation.** J. Degroote, K.-J. Bathe, J. Vierendeels. *Performance of a new partitioned procedure versus a monolithic procedure in fluid–structure interaction.* Comput. Struct. 87(11–12):793–801, 2009. DOI [10.1016/j.compstruc.2008.11.013](https://doi.org/10.1016/j.compstruc.2008.11.013).
- **Method.** Interface quasi-Newton with an approximate inverse Jacobian from least squares on the differences of
  previous residuals and outputs (black-box: needs only the two solvers' input/output); within ~5–10 iterations even
  for strong added mass; competitive with monolithic.
- **Limits.** The least-squares system becomes ill-conditioned as columns accumulate: filter (Haelterman et al. 2016,
  Comput. Struct. 171:9–17, DOI [10.1016/j.compstruc.2016.04.001](https://doi.org/10.1016/j.compstruc.2016.04.001), **build on**) and reuse columns from earlier steps with care.
- **Complexity.** Low–moderate (QR updates on a tall skinny matrix).
- **Code.** preCICE (LGPL-3.0) FORBIDDEN; Kratos core (BSD-style) READ OK — check the CoSimulation application's own licence file first.

**D3.4 Farhat et al. 2010, explicit–explicit staggered for compressible FSI.** **Verdict: reference (the explicit–explicit path).**
- **Citation.** C. Farhat, A. Rallu, K. Wang, T. Belytschko. *Robust and provably second-order explicit–explicit and implicit–explicit staggered time-integrators for highly non-linear compressible fluid–structure interaction problems.* IJNME 84(1):73–107, 2010. DOI [10.1002/nme.2883](https://doi.org/10.1002/nme.2883).
- **Method.** Staggered schemes with a carefully placed fluid/structure time offset that are second-order and
  stable for compressible flow + explicit structure (the added-mass problem is far milder for compressible fluids).
- **Use.** LBM is a weakly compressible explicit scheme; this is the closest analysis for explicit LBM + explicit FE.

### D4. ALE

**D4.1 Donea et al. 2004; Hughes, Liu, Zimmermann 1981.** **Verdict: reference (not first).**
- J. Donea, A. Huerta, J.-Ph. Ponthot, A. Rodríguez-Ferran. *Arbitrary Lagrangian–Eulerian methods.* Encyclopedia of Computational Mechanics, Wiley 2004. DOI [10.1002/0470091355.ecm009](https://doi.org/10.1002/0470091355.ecm009).
- T. J. R. Hughes, W. K. Liu, T. K. Zimmermann. *Lagrangian-Eulerian finite element formulation for incompressible viscous flows.* CMAME 29(3):329–349, 1981. DOI [10.1016/0045-7825(81)90049-9](https://doi.org/10.1016/0045-7825(81)90049-9).
- **Method.** The mesh moves with an arbitrary velocity: Lagrangian at the FSI interface, Eulerian far away, with mesh
  smoothing and the convective term relative to mesh motion; geometric conservation law.
- **Why not first.** LBM is fixed-grid; ALE needs a body-fitted, moving fluid mesh and a FV/FE fluid solver. ALE in the
  *explicit solver* (A9.3) is a different use (multi-material hydro) and comes after Lagrangian.

### D5. Interface data transfer

**D5.1 de Boer, van Zuijlen, Bijl 2007; Farhat, Lesoinne, Le Tallec 1998.** **Verdict: build on.**
- A. de Boer, A. H. van Zuijlen, H. Bijl. *Review of coupling methods for non-matching meshes.* CMAME 196(8):1515–1525, 2007. DOI [10.1016/j.cma.2006.03.017](https://doi.org/10.1016/j.cma.2006.03.017).
- C. Farhat, M. Lesoinne, P. Le Tallec. *Load and motion transfer algorithms for fluid/structure interaction problems with non-matching discrete interfaces.* CMAME 157(1–2):95–114, 1998. DOI [10.1016/S0045-7825(97)00216-8](https://doi.org/10.1016/S0045-7825(97)00216-8).
- **Method.** Nearest neighbour, nearest projection (project each fluid point onto the structural surface and use the
  element's shape functions), and RBF; conservative transfer: if displacements map with H (`u_f = H u_s`) then forces
  map with Hᵀ (`f_s = Hᵀ f_f`), which conserves energy over the interface.
- **Use.** With IB-LBM the Lagrangian markers *are* the structural surface nodes (or quadrature points of its faces),
  so mapping reduces to the IB kernel plus Hᵀ. Projection mapping is needed only for body-fitted coupling.

**D5.2 Beckert & Wendland 2001, RBF.** **Verdict: reference (needed only for non-IB couplings).** Aerosp. Sci. Technol. 5(2):125–134, 2001. DOI [10.1016/S1270-9638(00)01087-7](https://doi.org/10.1016/S1270-9638(00)01087-7). Compactly supported Wendland RBF interpolation for mesh-free interface mapping.

### D6. Verification

| Case | Reference | Expected |
|---|---|---|
| Turek–Hron FSI1/FSI2/FSI3 | S. Turek, J. Hron, *Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow*, in *Fluid-Structure Interaction*, LNCSE 53:371–385, Springer 2006, DOI [10.1007/3-540-34596-5_15](https://doi.org/10.1007/3-540-34596-5_15) | Tip displacement amplitude/frequency, drag/lift (published numerical reference values). FSI1 steady; FSI2 large periodic motion (ρ_s/ρ_f = 10); FSI3 strong added mass (ρ_s/ρ_f = 1) — the IQN test. |
| Rigid cylinder in a fluid, added-mass coefficient | potential flow (analytic) | C_a = 1 for a circular cylinder; tests the coupling's inertia, not just loads |
| 1D piston / elastic slab on a fluid column | analytic | linear acoustic–structure solution; checks energy conservation of the transfer |
| Sphere settling (terminal velocity, Stokes regime) | analytic | `U = 2(ρ_s − ρ_f) g R² / (9μ)` with wall correction |

---

## Part E: Alternatives and GPU compute

**E1. Finite-volume CFD (SIMPLE/PISO).** **Verdict: reference (not first).**
- S. V. Patankar, D. B. Spalding. *A calculation procedure for heat, mass and momentum transfer in three-dimensional parabolic flows.* Int. J. Heat Mass Transf. 15(10):1787–1806, 1972. DOI [10.1016/0017-9310(72)90054-3](https://doi.org/10.1016/0017-9310(72)90054-3).
- R. I. Issa. *Solution of the implicitly discretised fluid flow equations by operator-splitting.* JCP 62(1):40–65, 1986. DOI [10.1016/0021-9991(86)90099-9](https://doi.org/10.1016/0021-9991(86)90099-9).
- C. M. Rhie, W. L. Chow. AIAA J. 21(11):1525–1532, 1983. DOI [10.2514/3.8284](https://doi.org/10.2514/3.8284). (Collocated-grid pressure–velocity coupling.)
- J. H. Ferziger, M. Perić, R. L. Street. *Computational Methods for Fluid Dynamics*, 4th ed., Springer 2020. DOI [10.1007/978-3-319-99693-6](https://doi.org/10.1007/978-3-319-99693-6).
- **Why LBM first anyway.** FV needs a body-fitted (polyhedral or hex-dominant) fluid mesh, a pressure Poisson solve
  (algebraic multigrid in pure Rust: real work) and turbulence-model wall functions tuned to y+; its robustness lives
  in the mesh quality, which is exactly what our meshers will be judged on. LBM needs only a voxel/octree grid from the
  surface (no fluid volume mesh to fail), is explicit and local (trivially parallel, GPU-friendly, wasm-friendly), and
  its FSI with IB needs no mesh motion. LBM is the right first fluid solver for incompressible, low-Mach, transient flow
  around complex geometry. FV is the right choice for steady RANS at high Re, compressible high-Mach flow and heat
  transfer with conjugate solids, none of which LBM does well. **If wrong:** if owners mostly want steady internal
  flows with pressure drop at high Re (pipes, manifolds), LBM spends hours of transient time-stepping to reach a steady
  state that a SIMPLE solver reaches in minutes; that is the trigger to add FV.

**E2. SPH for fluids and impact.** **Verdict: reference (a later, separate path for fragmentation and blast).**
- J. J. Monaghan. *Smoothed particle hydrodynamics.* Rep. Prog. Phys. 68(8):1703–1759, 2005. DOI [10.1088/0034-4885/68/8/R01](https://doi.org/10.1088/0034-4885/68/8/R01).
- L. D. Libersky, A. G. Petschek, T. C. Carney, J. R. Hipp, F. A. Allahdadi. *High Strain Lagrangian Hydrodynamics.* JCP 109(1):67–75, 1993. DOI [10.1006/jcph.1993.1199](https://doi.org/10.1006/jcph.1993.1199). (SPH with material strength.)
- J. W. Swegle, D. L. Hicks, S. W. Attaway. *Smoothed Particle Hydrodynamics Stability Analysis.* JCP 116(1):123–134, 1995. DOI [10.1006/jcph.1995.1010](https://doi.org/10.1006/jcph.1995.1010). (The tensile instability.)
- G. R. Johnson, R. A. Stryk, S. R. Beissel. *SPH for high velocity impact computations.* CMAME 139:347–373, 1996. DOI [10.1016/S0045-7825(96)01089-4](https://doi.org/10.1016/S0045-7825(96)01089-4).
- S. W. Attaway, M. W. Heinstein, J. W. Swegle. *Coupling of smooth particle hydrodynamics with the finite element method.* Nucl. Eng. Des. 150:199–205, 1994. DOI [10.1016/0029-5493(94)90136-8](https://doi.org/10.1016/0029-5493(94)90136-8).
- C. Antoci, M. Gallati, S. Sibilla. *Numerical simulation of fluid–structure interaction by SPH.* Comput. Struct. 85(11–14):879–890, 2007. DOI [10.1016/j.compstruc.2007.01.002](https://doi.org/10.1016/j.compstruc.2007.01.002).
- **Assessment.** SPH shares the explicit solver's whole stack (time step, EOS, Johnson–Cook, artificial viscosity,
  contact via the same penalty), so it slots *into* `fieldcraft-explicit` as another discretisation — the natural
  home for hypervelocity impact, fragmentation and blast with JWL, which LBM cannot do. As a general fluid solver it is
  noisy (pressure), needs many particles for accuracy and has the tensile instability; LBM beats it for viscous
  low-Mach flow. Code: SPHinXsys (Apache-2.0), SPlisHSPlasH (MIT), PySPH (BSD-3-style), Cabana (BSD-3): READ OK;
  DualSPHysics (LGPL-2.1): FORBIDDEN.

**E3. GPU compute in pure Rust.** **Verdict: CPU first for both solvers; wgpu compute for LBM second; explicit FE on GPU only on evidence.**
- **Stack.** `wgpu` (MIT OR Apache-2.0) compute pipelines with WGSL shaders. The API we call is safe Rust, so
  `unsafe_code = "forbid"` in our crates holds (wgpu's own internals use unsafe, as every dependency on the OS does).
  `rust-gpu` (Rust → SPIR-V) would let kernels be written in Rust, but it needs a pinned nightly toolchain to build
  shaders: reject for now, revisit when it builds on stable.
- **Precision.** WGSL (https://www.w3.org/TR/WGSL/, 200) has no `f64` type; wgpu exposes `Features::SHADER_F64`
  (https://docs.rs/wgpu/latest/wgpu/struct.Features.html, 200) only on native backends that support it, and not on
  Metal or the browser. **So GPU kernels are f32.** For LBM that is standard (store `f_i − w_i` to recover
  precision). For explicit FE, f32 is workable for stresses and velocities (single precision is common in explicit
  codes) but coordinates/displacements over long runs need f64 accumulation; that rules out a naive GPU port.
- **Layering.** `xtask/src/layers.rs` lists `wgpu` in `UI_CRATES`: nothing below L5 may depend on it. A GPU backend
  therefore needs either an owner decision to allow `wgpu` in a dedicated compute crate below L5 (headless compute is
  not UI), or a `fieldcraft-gpu` crate at L5 that implements a backend trait the L1 solver crates define. I recommend
  the second (no rule change): the solver crate defines a `LatticeBackend` trait and a CPU implementation; the GPU
  implementation lives at L5. **Owner decision either way.**
- **Determinism.** The project requires bit-identical output on every platform. GPU f32 results differ from CPU and
  between vendors (FMA contraction, transcendental precision). LBM kernels are per-cell with no reductions, so a GPU
  run is deterministic on one device, but not equal to the CPU. Explicit FE assembly on GPU needs scatter-add with
  float atomics, which is order-dependent (non-deterministic even on one device) unless assembly is a gather over a
  node-to-element list. **The rule needs an explicit exception: CPU path is the bit-identical reference; GPU results
  are deterministic per device and verified against CPU to a tolerance.** Owner decision.
- **CPU parallelism.** `rayon` (MIT OR Apache-2.0) over cell blocks (LBM) and element blocks with a deterministic
  gather assembly (explicit FE) is deterministic by construction. On `wasm32-unknown-unknown` there are no threads by
  default: rayon must be behind a feature, with a serial fallback (same results).
- **Browser.** WebGPU's default limits (128 MiB per storage binding, 256 MiB per buffer, unless the adapter grants
  more) cap a browser LBM domain at roughly 1.5 M D3Q19 cells per buffer unless populations are split across buffers.
  Fine for demos, not for production. **(limits from memory of the WebGPU spec; check the adapter's reported limits at
  run time, never assume)**
- **Feasibility verdict.** LBM on wgpu: high feasibility, 10–30× over a multi-core CPU on a discrete GPU since it is
  bandwidth-bound and kernels are simple. Explicit FE on wgpu: feasible for hex8 one-point + J2 (a single kernel) but
  contact search, erosion and shells make it a large porting effort; LS-DYNA-class codes remain CPU/MPI-first for good
  reasons. Do it last, and only if profiling shows the element loop dominates.

---

## Part F: Plan (opinionated)

### F1. Strategic call

Build **explicit FE first, LBM second, FSI third.** Explicit FE reuses the M6 element and material work, runs on the
tet meshes M2 produces (Bonet–Burton) before hexes exist, writes the same LS-DYNA keyword concepts M5 targets, and
its verification is analytic. LBM is independent of everything except the octree (M3) and is the best place to spend
GPU effort. FSI needs both to be verified first; a coupling bug on top of an unverified solver is undiagnosable.

One correction to the brief: **LBM + EOS is not a pairing.** LBM is a weakly compressible, low-Mach method; EOS
matters for shocks, detonations and blast, which LBM cannot represent. EOS-driven fluids (water under underwater
explosion, detonation products, air blast) belong to the explicit solver (Lagrangian first, then ALE/Eulerian per
Benson 1992 or SPH). The LBM–explicit FSI covers low-Mach problems: flexible structures in flow, valves, sloshing,
slamming with free-surface LBM. If the owner's motivating use cases are blast/impact on structures, the order changes:
explicit FE → EOS → SPH or ALE multi-material, and LBM drops a step.

### F2. Crate layout

Current layers: L0 `model` → L1 `geometry`, `mesh`, `solver`, `decks`, `render` → L2 `doc` → L3 `io` → L4 `engine` → L5.
Implicit and explicit share element kinematics (shape functions, quadrature, B-matrices, hex8/tet4/quad4), materials
(elastic, J2, Johnson–Cook) and EOS. Two L1 crates cannot depend on each other, and FSI depends on both solvers. So:

| Layer | Crate | Contents |
|---|---|---|
| L0 | `fieldcraft-model` | + materials, EOS, sections/formulations, explicit and fluid steps, contact, fluid domains, coupling interfaces (F3) |
| L1 | `fieldcraft-fem` (new) | element kernels (shape functions, quadrature, B/B-bar, one-point hex with FB hourglass and Belytschko–Bindeman stabilisation, Bonet–Burton tet, BLT shell), constitutive updates (hypoelastic, objective rates, J2 radial return, Johnson–Cook, damage), EOS evaluation. Pure functions over `model` types; no solver loop. |
| L2 | `fieldcraft-lbm` (new) | lattices, collision operators, BCs, voxelisation from the face-tagged surface and the octree from `mesh`\*, stepping on CPU, momentum-exchange forces, IB kernels; a backend trait for GPU |
| L2 | `fieldcraft-solver` (moved up from L1) | implicit linear static/modal (M6), later nonlinear implicit; uses `fem` |
| L2 | `fieldcraft-explicit` (new) | central-difference driver, time step, mass scaling, q, contact (search + penalty), erosion, energy accounting, output; uses `fem` (and later SPH) |
| L3 | `fieldcraft-fsi` (new) | IB coupling, interface mapping, Aitken/IQN-ILS, subcycling, coupled step driver; uses `explicit`, `solver`, `lbm` |
| L4… | `doc`, `io`, `engine`, then L5+ shifts up by two | results (time histories, field frames) in `doc`/`io` |
| L5+ | `fieldcraft-gpu` (new, with the UI layer or an owner-approved compute layer) | wgpu implementations of the solver backend traits |

\* `fieldcraft-lbm` needs the octree and predicates from `fieldcraft-mesh` (L1), so it sits at L2. **`lbm` at L2** next to `solver` and `explicit` (it may then use `mesh`'s octree and
predicates), and `fem` at L1. That is one coherent rule: L1 = geometry and math kernels, L2 = solvers, L3 = coupling.

Cost of this being wrong: renumbering the layer table is a mechanical edit to `xtask/src/layers.rs` and
`docs/architecture.md`; the risk is churn, not breakage. The alternative (one `fieldcraft-solver` crate with
`implicit`/`explicit`/`lbm`/`fsi` modules) needs no layer change, but a 50k-line crate compiles slowly and lets the
LBM depend on FE internals by accident. If the owner prefers no renumbering, take the single-crate option and enforce
module boundaries with `pub(crate)` discipline. This layout change is an owner decision.

### F3. Solver-neutral model extensions in `fieldcraft-model`

- **Materials** (named, unit-consistent, no product numbering): density; isotropic elastic; J2 plasticity with
  isotropic/kinematic hardening (bilinear, power law, table); Johnson–Cook strength (A, B, n, C, m, ε̇₀, T_room,
  T_melt, specific heat, Taylor–Quinney); damage (JC D1–D5); failure/erosion criteria; Newtonian fluid (ρ, μ).
- **EOS** as a separate attachable record: `ideal_gas{γ}`, `polynomial{c0..c6}`, `mie_gruneisen{c0, s1[,s2,s3], γ0, a}`,
  `jwl{A, B, R1, R2, ω, e0, D, p_cj}`, `tillotson{…}`, `tabulated{…}`; a material with an EOS takes its pressure from
  it and only the deviatoric part from the strength model.
- **Sections / formulations:** solid formulation enum (`one_point_hourglass{kind, coeff}`, `assumed_strain`,
  `selective_reduced`, `full`, `nodal_pressure_tet`), shell sections (thickness, integration points, BLT/Hughes–Liu).
- **Steps:** `explicit_dynamic{end_time, dt_scale (default 0.9), mass_scaling: none | target_dt, output_interval}`,
  `fluid{end_time or steps, lattice, collision, les}`, `coupled{explicit/implicit structure, fluid, scheme: loose |
  aitken | iqn_ils, tolerances, max_iters}`. Every iterative or time-marching step carries caps (max steps, max
  iterations, max cells) per the never-crash rules.
- **Loads/conditions:** initial velocity, prescribed motion, rigid walls, gravity, detonation points with lighting
  times.
- **Contact:** surface pairs and self-contact on face sets, penalty scale, friction, search interval.
- **Fluid domain:** bounding box, base spacing, refinement regions (by distance to named faces), boundary conditions on
  box faces (velocity inlet, pressure outlet, slip/no-slip) and on named geometry faces (wall, moving wall); fluid
  material.
- **Coupling interface:** named structural face set ↔ fluid domain.
- **Output requests:** history (energies, reaction forces, contact forces, probe points) and field frames.

All of these must map to the LS-DYNA keyword and Abaqus input concepts M5 writes, described in our own words.

### F4. Milestones

| # | Milestone | Needs from meshing | Verification (analytic first) |
|---|---|---|---|
| X0 | `fieldcraft-fem` extraction with M6: hex8/tet4 kinematics, elastic and J2 updates, shared with the implicit solver | M2 tets, generated boxes | patch tests, J2 uniaxial curve, rigid rotation |
| X1 | Explicit core: central difference, lumped mass, element Δt (FB 1984), one-point hex8 + FB hourglass, Bonet–Burton tet4, artificial viscosity, energy accounting, prescribed BCs, initial velocity, history output | structured hex8 boxes generated in code (no M3 needed), M2 tets | bar wave (front position and amplitude), bar–rigid wall contact time 2L/c, energy balance, cantilever period vs M6 modal |
| X2 | Large deformation materials: Hughes–Winget Jaumann, Flanagan–Taylor Green–Naghdi, J2 radial return, Johnson–Cook strength + damage, erosion | same | Dienes simple shear (both rates, closed form), Taylor bar (Taylor 1948 analytic estimate; experimental comparison only if the owner allows) |
| X3 | Contact: BVH global search, node-to-segment penalty two-pass + friction, pinball for eroding surfaces, rigid walls | surface extraction of volume meshes (have it) | two bars colliding (momentum exchange, analytic), block sliding with friction on a slope (analytic), Hertz sphere-on-plane at low speed (analytic contact time and force) |
| X4 | EOS: polynomial, ideal gas, Mie–Grüneisen, JWL + programmed burn, energy coupling | hex8 strongly preferred (tets smear shocks) — M3 octree hex | 1D shock in Mie–Grüneisen material vs Rankine–Hugoniot with `U_s = c0 + s u_p`, Sod, Noh, Sedov (Lagrangian 1D/axisymmetric) |
| X5 | Shells: BLT + Belytschko–Wong–Chiang warping, self-contact (Benson–Hallquist) | quad4 surface meshes (a quad-dominant surface mesher is not yet on the roadmap — gap) | plate free vibration (analytic), cylinder crush (energy only) |
| L1 | LBM core on CPU: D3Q19, TRT, halfway bounce-back, Zou–He, uniform grid from voxelising the face-tagged surface with exact predicates, momentum-exchange forces | voxelisation (inside/outside with `mesh` predicates); no volume mesh | Poiseuille (2nd order), Couette, Taylor–Green decay, sphere Stokes drag |
| L2 | Accuracy and range: Bouzidi interpolated walls (link fractions from ray–triangle tests), regularised/RR and cumulant D3Q27, Smagorinsky LES, Schäfer–Turek, cavity | link-surface intersections | Schäfer–Turek 2D-1/2D-2/3D (published numerical bounds, owner sign-off), Womersley |
| L3 | Octree refinement: Rohde cell-centred on the M3 2:1 octree; then wgpu backend at L5 (AA pattern) | M3 octree (shared data structure) | refinement across a channel (Poiseuille exact across levels, mass conservation to round-off), GPU-vs-CPU tolerance check |
| F1 | FSI loose: IB-LBM (Wu–Shu) with markers on the structure's surface nodes, explicit FE structure with subcycling, conservative Hᵀ force transfer | structural surface of a hex/tet mesh | rigid cylinder added-mass C_a = 1, settling sphere, Turek–Hron FSI1 |
| F2 | FSI strong: Aitken, then IQN-ILS with filtering; implicit (M6 linear dynamic) structure as well as explicit | same | Turek–Hron FSI2 and FSI3 |
| F3 | Free-surface LBM (Körner/Thürey) with FSI | same | dam break front position (published experiment — owner sign-off), hydrostatic column (analytic) |

**Time-step mismatch, concretely.** Steel structure (c ≈ 5,900 m/s) with 1 mm elements: Δt_s ≈ 1.7×10⁻⁷ s. Water LBM
at 1 mm spacing with lattice velocity 0.1 for a 1 m/s flow: Δt_f = 0.1·Δx/u = 10⁻⁴ s. The structure needs ~600
substeps per fluid step: subcycle the structure (cheap, it is a thin interface region) or apply mass scaling with
reported added mass. For soft structures (Turek–Hron), the implicit structure solver with one step per fluid step is
the better pairing — this is why FSI should support both structure solvers.

### F5. Biggest risks, and what happens if wrong

1. **Hourglass and contact robustness, not the time integrator, decide whether people trust the explicit solver.**
   If hourglass control is weak, coarse-mesh results look plausible and are wrong; if contact misses penetrations,
   runs explode at hour 3. Mitigation: hourglass and contact energies reported every run with thresholds that warn;
   contact verification cases from day one; a crash-report replay path for solver blow-ups.
2. **Silent mass scaling and time step collapse.** One bad element sets Δt for the whole model. Mitigation: report the
   ten controlling elements and the added mass; mesh-quality gate before a run. If wrong, users see runs that never
   finish rather than wrong answers — annoying, not dangerous.
3. **Determinism vs GPU vs parallelism.** The determinism rule and GPU f32 are in direct conflict (E3). If no
   exception is agreed, the GPU work cannot ship; if the exception is too loose, regression tests flake. Decide before
   L3.
4. **Added-mass instability in FSI.** Loose coupling will diverge for light structures in water no matter how small
   the step (Causin 2005). If F1 ships only loose coupling, the first realistic marine/biomedical case fails; F2 (IQN)
   must follow immediately, and the loose scheme must detect divergence (interface energy growth) and stop with an
   error.
5. **LBM at industrial Reynolds numbers.** Laminar validation is easy; turbulent external flow needs D3Q27 cumulant
   or RR, LES, wall models and refinement before results are useful. If underestimated, the LBM looks like a toy for a
   year. Budget L2–L3 as the main LBM work, not L1.
6. **Scope creep toward LS-DYNA's material library.** LS-DYNA has hundreds of materials; each is a paper. Ship
   elastic, J2, Johnson–Cook, a hyperelastic rubber, a crushable foam, and EOS; add on demand. Never mirror any
   product's material numbering in the model — only in the deck writer's mapping.
7. **Expected-value policy.** Taylor bar, cavity, Schäfer–Turek, Turek–Hron, dam break all compare with published
   experiments or published numerical references, not closed forms. The project rule says expected values are
   analytic. **Owner decision:** allow published, non-commercial reference values for benchmarks (I recommend yes,
   tagged as "benchmark", kept separate from the analytic suite).
8. **Quad shell meshing is missing from the roadmap.** X5 needs quad-dominant surface meshes; without them shells
   run on tri3 (BLT has a triangular variant, less accurate). Flag for the roadmap.

## Part G: Implicit solver (M4), as implemented

The papers and books `fieldcraft-fem` and `fieldcraft-solver` are written from (cited again in
the module docs):

- Elements: O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu, *The Finite Element Method: Its Basis
  and Fundamentals*, 7th ed., 2013; T. J. R. Hughes, *The Finite Element Method*, Dover 2000.
- Incompatible modes: Wilson, Taylor, Doherty, Ghaboussi 1973; R. L. Taylor, P. J. Beresford,
  E. L. Wilson, IJNME 10(6):1211–1219, 1976 (the det J₀/det J correction that passes the patch
  test).
- Tetrahedron quadrature: A. H. Stroud, *Approximate Calculation of Multiple Integrals*, 1971
  (conical product rules).
- Mass lumping: E. Hinton, T. Rock, O. C. Zienkiewicz, Earthquake Eng. Struct. Dyn.
  4(3):245–249, 1976.
- Stress extrapolation: E. Hinton, J. S. Campbell, IJNME 8(3):461–480, 1974.
- Principal stresses (results display): O. K. Smith, *Eigenvalues of a symmetric 3 × 3 matrix*,
  Commun. ACM 4(4):168, 1961 (closed form).
- Ordering: A. George, SIAM J. Numer. Anal. 10(2):345–363, 1973; H. D. Simon, Computing Systems
  in Engineering 2:135–148, 1991.
- Sparse Cholesky: T. A. Davis, *Direct Methods for Sparse Linear Systems*, SIAM 2006; J. W. H.
  Liu, SIAM J. Matrix Anal. Appl. 11(1):134–172, 1990; supernodes: J. W. H. Liu, E. G. Ng, B. W.
  Peyton, SIAM J. Matrix Anal. Appl. 14(1):242–252, 1993; the compressed graph of indistinguishable
  unknowns (the symbolic analysis by blocks of three): C. Ashcraft, SIAM J. Sci. Comput.
  16(6):1404–1411, 1995; left-looking supernodal factorization:
  E. Ng, B. W. Peyton, SIAM J. Sci. Comput. 14(5):1034–1056, 1993; parallel block factorization:
  E. Rothberg, A. Gupta, SIAM J. Sci. Comput. 15(6):1413–1439, 1994.
- Eigenvalues: T. Ericsson, A. Ruhe, Math. Comp. 35(152):1251–1268, 1980; R. G. Grimes, J. G.
  Lewis, H. D. Simon, SIAM J. Matrix Anal. Appl. 15(1):228–272, 1994; B. N. Parlett, *The
  Symmetric Eigenvalue Problem*, SIAM 1998; G. H. Golub, C. F. Van Loan, *Matrix Computations*,
  4th ed., 2013.
- 2D elements (plane stress, plane strain, axisymmetric): Zienkiewicz, Taylor & Zhu 2013, ch. 6
  and §6.6; Hughes 2000, §2.7 and §3.5. Quad4 incompatible modes (QM6): Wilson et al. 1973 and
  Taylor, Beresford & Wilson 1976 as for hex8; in axisymmetric elements the modes' strain
  operator is shifted by its volume mean, the patch-test correction of E. L. Wilson and A.
  Ibrahimbegovic, *Use of incompatible displacement modes for the calculation of element
  stiffnesses or stresses*, Finite Elements in Analysis and Design 7(3):229–241, 1990. Rotating
  discs and cylinders for verification: S. Timoshenko, J. N. Goodier, *Theory of Elasticity*,
  3rd ed., McGraw-Hill 1970, §32.
- Wedge6: the linear triangle times the linear interval; the symmetric three-point triangle rule
  (Zienkiewicz, Taylor & Zhu 2013, table 6.3) times two-point Gauss–Legendre.
- Couplings and constraint elimination: rigid links and master–slave elimination by
  transformation, R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications
  of Finite Element Analysis*, 4th ed., Wiley 2002, §9.2, and C. A. Felippa, *Introduction to
  Finite Element Methods*, ch. 8 (University of Colorado lecture notes); automatic choice of the
  dependent degree of freedom, J. F. Abel, M. S. Shephard, IJNME 14(3):464–467, 1979; the
  distributing (interpolation) constraint as a least-squares rigid fit with loads spread by
  virtual work, G. H. K. Heirman, W. Desmet, Multibody Syst. Dyn. 24(2):219–234, 2010, with the
  consistent (L2) weights over the set's faces from O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu, *The Finite
  Element Method*, 7th ed., 2013, §6.6; the reduced matrix product T_fᵀ K T_f row by row, F. G. Gustavson, ACM TOMS 4(3):250–269, 1978.
- Trusses and discrete elements: the isoparametric bar along its arc, R. D. Cook, D. S. Malkus,
  M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element Analysis*, 4th ed.,
  Wiley 2002, §3.6 and §6.2, and Hughes 2000, §1.10; springs k [n nᵀ, −n nᵀ; −n nᵀ, n nᵀ],
  Cook et al. 2002, §2.2 and §2.10; HRZ lumping as above. Verified against the method of joints
  (statically determinate trusses), the three-bar truss, the hanging bar, √(k/m), the two-mass
  chain and the torsional pendulum √(k_t/J).
- Shells: E. N. Dvorkin, K.-J. Bathe, *A continuum mechanics based four-node shell element for
  general nonlinear analysis*, Engineering Computations 1(1):77–88, 1984 (MITC4 shear tying);
  K.-J. Bathe, E. N. Dvorkin, IJNME 21(2):367–383, 1985 (the flat-plate form); P.-S. Lee,
  K.-J. Bathe, *Development of MITC isotropic triangular shell finite elements*, Computers &
  Structures 82(11–13):945–962, 2004 (MITC3); T. J. R. Hughes, F. Brezzi, *On drilling degrees of
  freedom*, CMAME 72(1):105–121, 1989 (drilling penalty); facet shells, O. C. Zienkiewicz,
  R. L. Taylor, D. D. Fox, *The Finite Element Method for Solid and Structural Mechanics*, 7th
  ed., 2014, ch. 9–10.
- Beams: J. S. Przemieniecki, *Theory of Matrix Structural Analysis*, McGraw-Hill 1968, §5.6;
  Z. Friedman, J. B. Kosmatka, Computers & Structures 47(3):473–481, 1993 (interdependent
  Timoshenko interpolation); G. R. Cowper, J. Appl. Mech. 33(2):335–340, 1966 (shear
  coefficients); S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., 1970, §109
  (torsion of a rectangle); W. D. Pilkey, *Analysis and Design of Elastic Beams*, Wiley 2002
  (thin-walled shear areas and torsion).
- Shell benchmarks (published values, tagged, not the analytic gate): Scordelis–Lo roof 0.3024
  (MacNeal & Harder 1985); pinched cylinder 1.8248 · 10⁻⁵ (T. Belytschko, H. Stolarski, W. K.
  Liu, N. Carpenter, J. S.-J. Ong, CMAME 51(1–3):221–258, 1985). Plate: S. Timoshenko,
  S. Woinowsky-Krieger, *Theory of Plates and Shells*, 2nd ed., 1959, §30 (Navier).
- Verification: R. H. MacNeal, R. L. Harder, *A proposed standard set of problems to test finite
  element accuracy*, Finite Elem. Anal. Des. 1(1):3–20, 1985 (patch tests); Lamé, Kirsch,
  Timoshenko and Euler–Bernoulli closed forms; Saint-Venant's principle (tension through a
  coupling), pure bending σ = M z / I, torsion of a circular tube φ = T L / (G J), τ = T r / J.

## Part H: Explicit solver core (X1), as implemented

The papers and books `fieldcraft-explicit` and `fieldcraft_fem::uniform` are written from (cited
again in the module docs):

- Time integration, energy balance, element eigenvalue inequality: T. Belytschko, W. K. Liu,
  B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd ed., Wiley
  2014 (ch. 6: central differences in the half-step form with variable increments, the energy
  balance check, the critical time step).
- One-point hexahedron and hourglass control: D. P. Flanagan, T. Belytschko, IJNME
  17(5):679–706, 1981 (integrated gradients b, mean strain, the γ hourglass shape vectors
  orthogonal to linear fields, viscous and stiffness resisting forces). Our scaling of the
  coefficient with ρ, c and the element size is our own: κ is the fraction of critical damping
  (viscous) or the squared frequency ratio (stiffness) of a cube's hourglass modes at 2c/h.
- Element frequency bound: in the spirit of D. P. Flanagan, T. Belytschko, J. Appl. Mech.
  51(1):35–40, 1984; we bound uᵀKu ≤ (k/V) λ_max(Σ b bᵀ) ‖u‖² with k = max(3λ + 2μ, 2μ)
  (isotropic) or 2 λ_max(D), which is exact for a cube; the 3 × 3 eigenvalue in closed form after
  O. K. Smith, Commun. ACM 4(4):168, 1961.
- Average nodal pressure tetrahedron: J. Bonet, A. J. Burton, Commun. Numer. Methods Eng.
  14(5):437–449, 1998.
- Bulk viscosity and its time-step correction: J. von Neumann, R. D. Richtmyer, J. Appl. Phys.
  21(3):232–237, 1950; M. L. Wilkins, J. Comput. Phys. 36(3):281–303, 1980.
- Springs and dashpots: lagged-velocity damping and the damped stable increment
  Δt ≤ (2/ω)(√(1 + ξ²) − ξ), Belytschko et al. 2014, §6.2–6.3; Gershgorin's bound on
  M^{-1/2} K M^{-1/2} per degree of freedom. Verified against the damped oscillator's decay e^{−ξωt}
  and period 2π/ω_d.
- Rigid walls as kinematic velocity constraints: T. J. R. Hughes, R. L. Taylor, J. L. Sackman,
  A. Curnier, W. Kanoknukulchai, CMAME 8(3):249–276, 1976.
- Verification: d'Alembert's solution of the 1D wave equation (front at c t, σ = ρ c v), the
  elastic bar impact on a rigid wall (contact 2L/c, rebound at the impact speed; Hughes et al.
  1976), Euler–Bernoulli and the implicit modal solver for the cantilever period. The one-point
  element keeps 1 − 1/n² of the bending energy with n elements through the depth, which predicts
  its period with viscous hourglass control to 0.03%.

## Part I: Lattice Boltzmann core (M12, plan L1), as implemented

`fieldcraft-lbm` is written from these papers and the book (cited again in its module docs). No
lattice Boltzmann package's code was opened.

- Lattice, equilibrium, units, stream–collide, bounce-back, forcing and boundary conditions:
  Krüger et al. 2017 (C1.2); D3Q19 from Qian, d'Humières & Lallemand 1992 (C1.3).
- Collision: two relaxation times, Ginzburg, Verhaeghe & d'Humières 2008 (C2.2). The parameter
  Λ = (τ⁺ − ½)(τ⁻ − ½) is the step's `magic` (default 3/16: walls exactly halfway).
- Body force: Guo, Zheng & Shi 2002 (C1.6), split into the symmetric and antisymmetric parts
  relaxed with τ⁺ and τ⁻.
- Walls: halfway bounce-back, Ladd's moving-wall term and momentum exchange (Ladd 1994, C3.1);
  momentum exchange also after R. Mei, D. Yu, W. Shyy, L.-S. Luo, *Force evaluation in the
  lattice Boltzmann method involving curved geometry*, PRE 65:041203, 2002 (DOI not checked).
- Inlets and outlets: Zou & He 1997 (C3.3), with the D3Q19 transverse-momentum correction of
  Hecht & Harting 2010 (C3.3); the TRT
  velocity-inlet correction, FieldCraft's own after Guo, Zheng & Shi 2002 and Shapiro 1970 (C3.3e);
  convective outlets after Orlanski 1976 (C3.4).
- Stability limits (Mach ≤ 0.3, τ⁺ ≥ 0.505, runtime speed ≤ 0.5): Sterling & Chen 1996 and
  Lallemand & Luo 2000 (C1.5) for the shrinking stable region as τ → ½.
- Voxelisation: Shewchuk's exact `orient2d`/`orient3d` (`fieldcraft_mesh::predicates`) with a
  symbolic perturbation after H. Edelsbrunner, E. P. Mücke, *Simulation of Simplicity*, ACM TOG
  9(1):66–104, 1990; link faces by nearest triangle, C. Ericson, *Real-Time Collision Detection*,
  Morgan Kaufmann 2005, §5.1.5.
- Verification: analytic Poiseuille, Couette and Taylor–Green solutions (C8); the Stokes drag of
  a simple cubic array of spheres, H. Hasimoto, *On the periodic fundamental solutions of the
  Stokes equations and their application to viscous flow past a cubic array of spheres*, JFM
  5(2):317–328, 1959, with the higher terms of A. S. Sangani, A. Acrivos, Int. J. Multiphase Flow
  8(4):343–360, 1982 (DOIs not checked). Benchmark (published numerical reference values, tagged,
  not part of the analytic gate): Schäfer & Turek 1996, 2D-1 (C8).

## Part J: Large deformation and inelastic materials (X2), as implemented

The papers and books `fieldcraft_fem::{rotation, plasticity}` and `fieldcraft-explicit`'s X2
update are written from (cited again in the module docs):

- Updated Lagrangian one-point elements, strain increments on the midpoint configuration:
  T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and
  Structures*, 2nd ed., Wiley 2014 (ch. 4–6); the closed-form integrated gradients b = ∂V/∂x of
  the hexahedron, D. P. Flanagan, T. Belytschko, IJNME 17(5):679–706, 1981 (we tabulate the 24
  coefficients of the volume form and check them against their exact integration).
- Jaumann rate, incrementally objective: T. J. R. Hughes, J. Winget, IJNME 15(12):1862–1867,
  1980 (Cayley rotation of the midpoint spin increment; a rigid rotation of any size is exact).
- Green–Naghdi rate: D. P. Flanagan, L. M. Taylor, CMAME 62(3):305–320, 1987 (incremental polar
  rotation from V̇ = L V − V Ω; we solve [(tr V) I − V] x = axial(D V − V D) and integrate V with
  the midpoint rule).
- Radial return for J2 with isotropic and linear kinematic (Prager) hardening: J. C. Simo, T. J.
  R. Hughes, *Computational Inelasticity*, Springer 1998, §3.3; R. D. Krieg, D. B. Krieg, J.
  Press. Vessel Technol. 99(4):510–515, 1977.
- Johnson–Cook flow stress (rate clamped at ε̇* ≥ 1, T* in [0, 1], adiabatic heating with a
  Taylor–Quinney fraction) and fracture strain D1–D5 with D = Σ Δε_p/ε_f: G. R. Johnson, W. H.
  Cook 1983 (7th Int. Symp. Ballistics) and Eng. Fract. Mech. 21(1):31–48, 1985. The fracture
  strain is floored at 10⁻⁶ (our choice).
- Erosion: G. R. Johnson, R. A. Stryk, Int. J. Impact Eng. 5:411–421, 1987; T. Belytschko, J. I.
  Lin, ibid. 5:111–127, 1987 (delete, keep nodal mass and momentum, report the energy).
- Verification: J. K. Dienes, Acta Mech. 32:217–232, 1979 (simple shear, closed forms for both
  rates); G. I. Taylor, Proc. R. Soc. A 194:289–299, 1948 (the yield stress from the final length
  and undeformed length of a flat-ended projectile). Published experimental Taylor-bar lengths
  (Wilkins & Guinan 1973) are not used: that needs the owner's sign-off for a tagged benchmark
  suite.

## Part K: Heat transfer and thermal stress, as implemented

- **Conduction.** Galerkin form of ρc Ṫ = ∇·(k∇T) + Q with surface flux and convection:
  O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu, *The Finite Element Method: Its Basis and
  Fundamentals*, 7th ed., Butterworth-Heinemann 2013, §3.2; T. J. R. Hughes, *The Finite Element
  Method*, Dover 2000, ch. 1. Kernels in `fieldcraft_fem::heat`, solver in `fieldcraft_solver::heat`.
- **Time integration.** The generalized trapezoidal (θ) family, unconditionally stable for
  θ ≥ ½ (Hughes 2000, §8.2): backward Euler (θ = 1, the default) and Crank–Nicolson (θ = ½).
- **Thermal strain.** Initial-strain load ∫ Bᵀ D ε_th dV and stress D(ε − ε_th)
  (Zienkiewicz, Taylor & Zhu 2013, §6.2.3); incompatible modes condensed with the same load.
- **Coupled temperature–displacement.** One-way coupling (temperature strains the solid) solved
  in turn, which is the exact monolithic solution of linear quasi-static thermoelasticity
  without thermoelastic dissipation (B. A. Boley, J. H. Weiner, *Theory of Thermal Stresses*,
  Wiley 1960, ch. 1).
- **Verification** (`crates/solver/tests/thermal.rs`, analytic): steady slab conduction, a slab
  with a heat source and convection or flux (quadratic profile), radial conduction through a
  thick cylinder (T ∝ ln r), the semi-infinite solid T = erfc(x / 2√(κt)) (H. S. Carslaw,
  J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford 1959, §2.4), free and
  constrained thermal expansion (σ = −EαΔT), the bimetal strip (S. Timoshenko, *Analysis of
  bi-metal thermostats*, J. Opt. Soc. Am. 11(3):233–255, 1925), and the coupled step against
  the heat step followed by the static step.

## Part L: Hybrid (mixed u–p) solids, as implemented

- Perturbed-Lagrangian u–p formulation with element-wise condensed discontinuous pressure:
  T. J. R. Hughes, *The Finite Element Method*, Dover 2000, §4.3–4.5 (B-bar and mean
  dilatation as the constant-pressure case); J. C. Nagtegaal, D. M. Parks, J. R. Rice, CMAME
  4(2):153–177, 1974 (locking of displacement elements near incompressibility).
- Pressure spaces and the inf-sup condition: F. Brezzi, M. Fortin, *Mixed and Hybrid Finite
  Element Methods*, Springer 1991, ch. VI; K.-J. Bathe, *Finite Element Procedures*, 2nd ed.,
  2014, §4.5 (Q2–P1disc and P2–P0 stable, Q1–P0 checkerboard-prone, P1–P0 locks).
- Verification (`crates/solver/tests/hybrid.rs`, analytic): a block in uniaxial strain at
  ν = 0.4999 (exact), Lamé's thick cylinder in plane strain at ν = 0.4999 (hex20 1e-5,
  tet10 1e-3, hex8 3e-3 relative error in the bore displacement, where the displacement hex8
  is 80 % too stiff). Cook's membrane at finite strain, ν = 0.4999 (the benchmark case
  `nl-cook-membrane`, J. Schröder et al., Arch. Comput. Methods Eng. 28:713–751, 2021, Table 9),
  hybrid hex20 0.20 % from the reference on a 24 × 24 mesh.

## Part M: Nonlinear static analysis (finite strain), as implemented

- Total Lagrangian formulation written with spatial quantities (Kirchhoff stress, spatial
  tangent, current gradients): J. Bonet, R. D. Wood, *Nonlinear Continuum Mechanics for Finite
  Element Analysis*, 2nd ed., Cambridge 2008, ch. 5–9; G. A. Holzapfel, *Nonlinear Solid
  Mechanics*, Wiley 2000, §6.6 (the isochoric–volumetric split and its tangents); K.-J. Bathe,
  *Finite Element Procedures*, 2nd ed., 2014, §6.3; T. Belytschko, W. K. Liu, B. Moran,
  K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd ed., Wiley 2014,
  ch. 4–6.
- Decoupled neo-Hookean energy: P. J. Flory, Trans. Faraday Soc. 57:829–838, 1961.
- Mixed u–p at finite strain: J. C. Simo, R. L. Taylor, K. S. Pister, CMAME 51:177–208, 1985;
  mean dilatation: J. C. Nagtegaal, D. M. Parks, J. R. Rice, CMAME 4:153–177, 1974.
- Incompatible modes at finite strain as enhanced assumed strain (the enhanced deformation
  gradient, the modes condensed per element, the consistent tangent): J. C. Simo, F. Armero,
  IJNME 33:1413–1449, 1992, with the det J₀/det J mapping of R. L. Taylor, P. J. Beresford,
  E. L. Wilson, IJNME 10(6):1211–1219, 1976. Their hourglassing in compression: P. Wriggers,
  S. Reese, CMAME 135:201–209, 1996; the published stabilisations, not implemented (an hourglass
  check on the element's hourglass modes, the parent patterns less their linear part by
  Flanagan & Belytschko's integrated gradients, stops the step instead): S. Glaser, F. Armero, Eng. Comput. 14(7):759–791, 1997; S. Reese,
  P. Wriggers, B. D. Reddy, Comput. Struct. 75(3):291–304, 2000.
- Follower pressure and its load stiffness: K. Schweizerhof, E. Ramm, Comput. Struct.
  18(6):1099–1114, 1984.
- Newton–Raphson, line search and convergence criteria: M. A. Crisfield, *Non-linear Finite
  Element Analysis of Solids and Structures*, vol. 1, Wiley 1991, ch. 9; K.-J. Bathe,
  A. P. Cimento, CMAME 22:59–85, 1980.
- Symmetric eigen-decomposition for the logarithmic strain: G. H. Golub, C. F. Van Loan,
  *Matrix Computations*, 4th ed., Johns Hopkins 2013, §8.5 (cyclic Jacobi).
- Verification references: the elastica, K. E. Bisshopp, D. C. Drucker, Q. Appl. Math.
  3(3):272–275, 1945, with K. Mattiasson, IJNME 17(1):145–153, 1981; Cook's membrane, R. D. Cook,
  J. Struct. Div. ASCE 100(ST9):1851–1863, 1974, at finite strain after J. Schröder et al.,
  Arch. Comput. Methods Eng. 28:713–751, 2021, §2.3 (reference values in Table 9), DOI
  [10.1007/s11831-020-09477-3](https://doi.org/10.1007/s11831-020-09477-3); tube inflation, R. S. Rivlin, Phil. Trans. R. Soc. A
  242:173–195, 1949, and R. W. Ogden, *Non-Linear Elastic Deformations*, Dover 1997.

## Part N: Implicit plasticity (finite and small strain), as implemented

- Multiplicative J2 plasticity with a Hencky elastic energy and the exponential return map in
  the principal logarithmic strains, which keeps the classical radial return of the
  infinitesimal theory: J. C. Simo, *Algorithms for static and dynamic multiplicative plasticity
  that preserve the classical return mapping schemes of the infinitesimal theory*, CMAME
  99(1):61–112, 1992, DOI [10.1016/0045-7825(92)90123-2](https://doi.org/10.1016/0045-7825(92)90123-2);
  J. C. Simo, T. J. R. Hughes, *Computational Inelasticity*, Springer 1998, ch. 9.
- The radial return (shared with explicit dynamics) and its consistent tangent
  K I⊗I + 2Gθ ℙ − 2Gθ̄ n⊗n: Simo & Hughes 1998, §3.3, Box 3.2 (A4.1); J. C. Simo, R. L. Taylor,
  *Consistent tangent operators for rate-independent elastoplasticity*, CMAME 48(1):101–118,
  1985, DOI [10.1016/0045-7825(85)90070-2](https://doi.org/10.1016/0045-7825(85)90070-2).
- The derivative of the matrix logarithm by divided differences (Daleckii–Krein), smooth through
  equal stretches: R. Bhatia, *Matrix Analysis*, Springer 1997, §V.3.
- Kinematic hardening at finite strain: additive
  plasticity in the Lagrangian logarithmic strain space, C. Miehe, N. Apel, M. Lambrecht,
  *Anisotropic additive plasticity in the logarithmic strain space: modular kinematic formulation
  and implementation based on incremental minimization principles for standard materials*, CMAME
  191(47–48):5383–5425, 2002, DOI [10.1016/S0045-7825(02)00438-3](https://doi.org/10.1016/S0045-7825(02)00438-3).
  E = ½ log(FᵀF), with its conjugate stress and consistent tangent mapped by the first
  and second Fréchet derivatives of log; symmetric spectral divided differences retain
  their repeated-root limits. The isotropic multiplicative path remains separate.
- Prager's linear kinematic hardening: W. Prager, *The theory of plasticity: a survey of recent
  achievements*, Proc. Inst. Mech. Eng. 169:41–57, 1955.
- Non-coaxial verification: M. Itskov, *On the applicability of generalized strain measures in
  large strain plasticity*, in *Trends and Applications of Mathematics to Mechanics*, pp. 101–113,
  2005, DOI [10.1007/88-470-0354-7_10](https://doi.org/10.1007/88-470-0354-7_10),
  equation (60), Figure 1 (r = 0): the independent rigid-perfect-plastic simple-shear curve,
  checked by `nl-j2-simple-shear`. This logarithmic response decreases at large shear; it is
  not the constant shear response of multiplicative perfect plasticity.
- Verification references: the thick cylinder's plastic zone and collapse pressure, R. Hill,
  *The Mathematical Theory of Plasticity*, Oxford 1950, ch. V; the cantilever's plastic hinge,
  B. G. Neal, *The Plastic Methods of Structural Analysis*, 3rd ed., Chapman & Hall 1977, and the
  continuum's velocity fields, W. Prager, P. G. Hodge, *Theory of Perfectly Plastic Solids*,
  Wiley 1951.

## Part O: Polynomial hyperelasticity and thermal strain in nonlinear steps, as implemented

- Decoupled invariant-based hyperelasticity, the fictitious stress and elasticity and their
  projection: G. A. Holzapfel, *Nonlinear Solid Mechanics*, Wiley 2000, §6.4–6.6 (eqs. 6.168,
  6.193).
- Mooney–Rivlin: M. Mooney, *A theory of large elastic deformation*, J. Appl. Phys.
  11(9):582–592, 1940; R. S. Rivlin, *Large elastic deformations of isotropic materials IV*,
  Phil. Trans. R. Soc. A 241:379–397, 1948. Yeoh: O. H. Yeoh, *Some forms of the strain energy
  function for rubber*, Rubber Chem. Technol. 66(5):754–771, 1993.
- The homogeneous modes of rubber testing: L. R. G. Treloar, *The Physics of Rubber
  Elasticity*, 3rd ed., Oxford 1975, ch. 10; the inflation and extension of a tube: R. S. Rivlin,
  Phil. Trans. R. Soc. A 242:173–195, 1949, and R. W. Ogden, *Non-Linear Elastic Deformations*,
  Dover 1997, §5.3.
- Thermal strain by the multiplicative split F = F_m F_θ: V. A. Lubarda, *Constitutive
  theories based on the multiplicative decomposition of deformation gradient: thermoelasticity,
  elastoplasticity, and biomechanics*, Appl. Mech. Rev. 57(2):95–108, 2004.

## Part P: Symmetric indefinite factorization, linear buckling and arc-length, as implemented

- Symmetric indefinite pivoting: J. R. Bunch, L. Kaufman, *Some stable methods for calculating
  inertia and solving symmetric linear systems*, Math. Comp. 31(137):163–179, 1977; the bounded
  (rook) search, C. Ashcraft, R. G. Grimes, J. G. Lewis, *Accurate symmetric indefinite linear
  equation solvers*, SIAM J. Matrix Anal. Appl. 20(2):513–561, 1998; the panel's partial
  factorization of LAPACK's `dsytrf`, E. Anderson et al., *LAPACK Users' Guide*, 3rd ed., SIAM
  1999.
- Pivoting within supernodes on a static structure: O. Schenk, K. Gärtner, *On fast
  factorization pivoting methods for sparse symmetric indefinite systems*, Electron. Trans.
  Numer. Anal. 23:158–179, 2006. Delayed pivots (the multifrontal alternative, not used: it
  changes the structure as it goes): I. S. Duff, J. K. Reid, *The multifrontal solution of
  indefinite sparse symmetric linear equations*, ACM TOMS 9(3):302–325, 1983; J. W. H. Liu, *The
  multifrontal method for sparse matrix solution: theory and practice*, SIAM Review
  34(1):82–109, 1992.
- Arc-length: E. Riks, *An incremental approach to the solution of snapping and buckling
  problems*, Int. J. Solids Struct. 15(7):529–551, 1979; M. A. Crisfield, *A fast
  incremental/iterative solution procedure that handles "snap-through"*, Computers & Structures
  13:55–62, 1981; E. Ramm, *Strategies for tracing the nonlinear response near limit points*, in
  *Nonlinear Finite Element Analysis in Structural Mechanics*, Springer 1981, 63–89; the
  predictor's sign, M. Feng, D. Perić, D. R. J. Owen, Computers & Structures 58(3):479–485, 1996.
  Snap-through of a shallow sinusoidal arch: Y. C. Fung, A. Kaplan, NACA TN 2840, 1952;
  Timoshenko & Gere 1961, §7.6.
- Iterative refinement: N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
  SIAM 2002, §12.2.
- Linear buckling and the initial-stress stiffness: K.-J. Bathe, *Finite Element Procedures*,
  2nd ed., 2014, §6.8.2; the buckling spectral transformations in the K inner product: R. G.
  Grimes, J. G. Lewis, H. D. Simon, SIAM J. Matrix Anal. Appl. 15(1):228–272, 1994, §3; Euler's
  columns with Engesser's shear correction: S. P. Timoshenko, J. M. Gere, *Theory of Elastic
  Stability*, 2nd ed., McGraw-Hill 1961, §2.1, §2.17.

## Part Q: Contact and friction (explicit), as implemented

The papers and books `fieldcraft_fem::contact` and `fieldcraft_explicit::contact` are written
from (cited again in the module docs); docs/manual/structural/contact.md describes the formulation.

- Closest point on a triangle by its Voronoi regions: C. Ericson, *Real-Time Collision
  Detection*, Morgan Kaufmann 2005, §5.1.5; on a bilinear quadrilateral by Newton's method on the
  stationarity conditions, projected on the parameter square: the local search of node-to-segment
  contact, J. O. Hallquist, G. L. Goudreau, D. J. Benson, CMAME 51:107–137, 1985 (A5.1), and P.
  Wriggers, *Computational Contact Mechanics*, 2nd ed., Springer 2006, §4.1.
- Global search by bucket sorting into a uniform grid: D. J. Benson, J. O. Hallquist, CMAME
  78:141–163, 1990 (A5.2). We chose a grid over the BVH of A5.4: one pass per increment, memory
  bounded by caps whatever the mesh, candidates in face order (determinism); the cell grows when a
  few huge faces would blow the entry cap.
- Segment-to-segment integration (projection on the secondary face's plane, clipping,
  sub-triangle quadrature): M. A. Puso, T. A. Laursen, *A mortar segment-to-segment contact
  method for large deformation solid mechanics*, CMAME 193:601–629, 2004; with the penalty applied
  at the integration points, K. A. Fischer, P. Wriggers, Comput. Mech. 36:226–244, 2005; polygon
  clipping, I. E. Sutherland, G. W. Hodgman, Commun. ACM 17(1):32–42, 1974. Chosen over
  node-to-segment because the latter fails the contact patch test on non-matching meshes (R. L.
  Taylor, P. Papadopoulos, in *Nonlinear Computational Mechanics*, Springer 1991, 690–702; M. A.
  Crisfield, IJNME 48:435–449, 2000), which our first node-to-segment version showed too (12%
  spread of σ_zz in the patch test, 0.1% now).
- Penalty from the masses and the stable increment (the "soft constraint" idea: J. O. Hallquist,
  *LS-DYNA Theory Manual*, LSTC 2006, the contact chapter's soft-constraint option; the bound is ours: Gershgorin's row sums of the
  integrated contact stiffness with the node's directional area, added to the element
  frequencies by Weyl's inequality).
- Friction by a regularised (penalty) return map: P. Wriggers, *Computational Contact
  Mechanics*, §5.2 and §10.3; J. C. Simo, T. A. Laursen, Comput. Struct. 42(1):97–116, 1992;
  rate-dependent coefficients reviewed by J. T. Oden, J. A. C. Martins, CMAME 52:527–634, 1985.
  The exponential decay μ = μ_k + (μ_s − μ_k) e^{−d γ̇} is the form the LS-DYNA and Abaqus
  manuals document, so the decks carry it unchanged.
- Kinematic rigid walls with Coulomb impulses: T. J. R. Hughes et al., CMAME 8(3):249–276, 1976
  (A5.5), the tangential impulse capped at μ times the normal one.
- Verification: the impact of equal bars, K. F. Graff, *Wave Motion in Elastic Solids*, Dover
  1991, §2.1–2.3, and W. Johnson, *Impact Strength of Materials*, Arnold 1972, §1.6; Hertz's
  impact of spheres, H. Hertz, J. reine angew. Math. 92:156–171, 1882, and K. L. Johnson,
  *Contact Mechanics*, Cambridge 1985, §11.4; the sliding block, any dynamics text (J. L. Meriam,
  L. G. Kraige, *Engineering Mechanics: Dynamics*, §3/5).

## Part R: Contact in nonlinear static steps (M7), as implemented

The papers `fieldcraft_fem::mortar`, `fieldcraft_fem::dual` and `fieldcraft_solver::contact` are
written from (cited again in the module docs); docs/manual/structural/contact.md describes the formulation.

- Mortar contact, segment to segment, with nodal weighted gaps and the pressure interpolated by
  the non-mortar side's shape functions: M. A. Puso, T. A. Laursen, *A mortar segment-to-segment
  contact method for large deformation solid mechanics*, CMAME 193:601–629, 2004; T. W. McDevitt,
  T. A. Laursen, *A mortar-finite element formulation for frictional contact problems*, IJNME
  48:1525–1547, 2000; the segmentation (projection on the non-mortar plane, clipping, integration
  cells) and the linearisation it needs, A. Popp, M. W. Gee, W. A. Wall, *A finite deformation
  mortar contact formulation using a primal–dual active set strategy*, IJNME 79:1354–1391, 2009.
  Chosen over two-pass node-to-surface because mortar passes the contact patch test on
  non-matching meshes (R. L. Taylor, P. Papadopoulos 1991; M. A. Crisfield 2000, as in Part Q).
- The consistent tangent by automatic differentiation of the mortar integrals rather than by
  hand: J. Lengiewicz, J. Korelc, S. Stupkiewicz, *Automation of finite element formulations for
  large deformation contact problems*, IJNME 85:1252–1279, 2011; forward-mode (truncated Taylor)
  arithmetic, A. Griewank, A. Walther, *Evaluating Derivatives*, 2nd ed., SIAM 2008.
- Augmented Lagrangian with Uzawa updates after each converged increment: J. C. Simo, T. A.
  Laursen, *An augmented Lagrangian treatment of contact problems involving friction*, Comput.
  Struct. 42(1):97–116, 1992; P. Wriggers, *Computational Contact Mechanics*, 2nd ed., Springer
  2006, ch. 6 and 10; T. A. Laursen, *Computational Contact and Impact Mechanics*, Springer 2003.
- Friction: the regularised Coulomb return map at the nodes, J. C. Simo, T. A. Laursen 1992 and
  P. Wriggers 2006, §5.2 (as in Part Q), on the mortar slip in its rate form (the weighted
  relative motion projected on the tangent plane), T. W. McDevitt, T. A. Laursen 2000 and M. A.
  Puso, T. A. Laursen, *A mortar segment-to-segment frictional contact method for large
  deformations*, CMAME 193:4891–4913, 2004; C. A. Coulomb's law, *Théorie des machines simples*,
  1785. The tangent is symmetrised like the follower pressure's (the non-symmetric coupling to
  the pressure is left out; the residual is exact).
- Ties by dual mortar constraints: B. I. Wohlmuth, *A mortar finite element method using dual
  spaces for the Lagrange multiplier*, SIAM J. Numer. Anal. 38(3):989–1012, 2000; A. Popp, B. I.
  Wohlmuth, M. W. Gee, W. A. Wall, *Dual quadratic mortar finite element methods for 3D finite
  deformation contact*, SIAM J. Sci. Comput. 34(4):B421–B446, 2012; mesh tying in solid
  mechanics, M. A. Puso, *A 3D mortar method for solid mechanics*, IJNME 59:315–336, 2004.
- The active set inside Newton (the max() of the regularised pressure, a semismooth Newton
  method): P. Alart, A. Curnier, *A mixed formulation for frictional contact problems prone to
  Newton like solution methods*, CMAME 92:353–375, 1991; Popp et al. 2009.
- Integration of the overlap cells: J. Radon's seven-point degree-5 rule on triangles (A. H.
  Stroud, *Approximate Calculation of Multiple Integrals*, Prentice-Hall 1971, T2:5-1).
- Verification: Hertz's contact of cylinders and spheres, H. Hertz, J. reine angew. Math.
  92:156–171, 1882; K. L. Johnson, *Contact Mechanics*, Cambridge 1985, §4.2–4.3 (eqs. 4.45–4.49
  for the line contact's pressure and subsurface stresses).

## Part S: Initial fields mapped from another analysis (#160), as implemented

The sources `fieldcraft_fem::transfer`, `Solid::initial_stress_load` and `fieldcraft_model::initial`
are written from (cited again in the module docs); docs/manual/structural/linear-static.md
("Initial fields") describes the formulation. DOI and ISBNs checked on 2026-10-29 (doi.org handle
API, Crossref, Open Library).

- **Field transfer.** Consistent (pointwise) interpolation: each target node takes the source
  element's shape-function interpolation at the point it lies at, which reproduces every field
  the source's shape functions reproduce. A. de Boer, A. H. van Zuijlen, H. Bijl, *Review of
  coupling methods for non-matching meshes*, Comput. Methods Appl. Mech. Engrg.
  196(8):1515–1525, 2007, §2.1, DOI [10.1016/j.cma.2006.03.017](https://doi.org/10.1016/j.cma.2006.03.017).
  The point is located by Newton's method on the isoparametric map x(ξ) (O. C. Zienkiewicz,
  R. L. Taylor, J. Z. Zhu, *The Finite Element Method: Its Basis and Fundamentals*, 7th ed.,
  Butterworth-Heinemann 2013, ISBN 978-1-85617-633-0, §6.5).
- **Initial stress and initial temperature.** The initial-stress load −∫ Bᵀ σ₀ dV with
  σ = D (ε − ε_th) + σ₀, and the thermal strain α (T − T₀) measured from the initial temperature,
  as initial-strain and initial-stress terms of the displacement formulation: Zienkiewicz, Taylor
  & Zhu 2013, §6.2.3 (as for the thermal strain of Part K).
- **Verification** (`crates/solver/tests/initial.rs`, oracle cases `initial-temperature-beam` and
  `initial-stress-beam`, analytic): a strain linear in the coordinates is compatible, so a free
  body releases it without stress (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*,
  3rd ed., McGraw-Hill 1970, ISBN 0-07-064720-8, §150): a beam ejected with a temperature linear
  through its depth bends stress-free to the curvature α dT₀/dz, a linear residual stress
  s (2z/H − 1) is released into the curvature 2 s/(E H), and a self-equilibrated residual stress
  held by the supports moves nothing.

## Part T: Finite cell method on a background grid, as implemented

The sources `fieldcraft-fcm` and `fieldcraft_solver::ordering::element_dissection` are written
from (cited again in the module docs); docs/architecture.md ("Finite cell solver") describes the
pipeline. Every DOI below resolved at Crossref on 2026-11-27 (the eleven named at the end of
the list on 2026-11-28) and its first author, year, title
and venue were checked against the metadata there; the books have no DOI and are cited by title,
edition and publisher.

- **The method.** Embed the part in a Cartesian grid of cells, put higher-order shape functions
  on the cells that hold material and integrate the weak form over the part only, with a small
  stiffness in the rest of a cut cell: J. Parvizian, A. Düster, E. Rank, *Finite cell method: h-
  and p-extension for embedded domain problems in solid mechanics*, Comput. Mech.
  41(1):121–133, 2007, DOI [10.1007/s00466-007-0173-y](https://doi.org/10.1007/s00466-007-0173-y);
  in three dimensions, with the octree of a cut cell, A. Düster, J. Parvizian, Z. Yang, E. Rank,
  *The finite cell method for three-dimensional problems of solid mechanics*, Comput. Methods
  Appl. Mech. Engrg. 197(45–48):3768–3782, 2008,
  DOI [10.1016/j.cma.2008.02.036](https://doi.org/10.1016/j.cma.2008.02.036).
- **Shape functions.** Integrated Legendre polynomials, the tensor product and the trunk space
  of the hexahedron: B. Szabó, I. Babuška, *Finite Element Analysis*, Wiley 1991. Cell matrices
  from the Legendre moments of the material by sum factorisation: S. A. Orszag, *Spectral
  methods for problems in complex geometries*, J. Comput. Phys. 37(1):70–92, 1980,
  DOI [10.1016/0021-9991(80)90005-4](https://doi.org/10.1016/0021-9991(80)90005-4);
  J. M. Melenk, K. Gerdes, C. Schwab, *Fully discrete hp-finite elements: fast quadrature*,
  Comput. Methods Appl. Mech. Engrg. 190(32–33):4339–4364, 2001,
  DOI [10.1016/S0045-7825(00)00322-4](https://doi.org/10.1016/S0045-7825(00)00322-4).
- **Cut cells integrated from their triangles.** The moments of a polyhedron reduced to its
  faces and their edges by the divergence theorem: B. Mirtich, *Fast and accurate computation
  of polyhedral mass properties*, J. Graphics Tools 1(2):31–50, 1996,
  DOI [10.1080/10867651.1996.10487458](https://doi.org/10.1080/10867651.1996.10487458); for
  cells cut by an interface, Y. Sudhakar, J. P. Moitinho de Almeida, W. A. Wall, *An accurate,
  robust, and easy-to-implement method for integration over arbitrary polyhedra: application to
  embedded interface methods*, J. Comput. Phys. 273:393–415, 2014,
  DOI [10.1016/j.jcp.2014.05.019](https://doi.org/10.1016/j.jcp.2014.05.019). Coincidences
  (a face of the part in a grid plane, a corner on a plane) by symbolic perturbation:
  H. Edelsbrunner, E. P. Mücke, *Simulation of simplicity: a technique to cope with degenerate
  cases in geometric algorithms*, ACM Trans. Graph. 9(1):66–104, 1990,
  DOI [10.1145/77635.77639](https://doi.org/10.1145/77635.77639).
- **Which cells are cut.** A triangle and the inside of a box by the separating axis theorem
  (S. Gottschalk, M. C. Lin, D. Manocha, *OBBTree: a hierarchical structure for rapid
  interference detection*, SIGGRAPH 1996, pp. 171–180,
  DOI [10.1145/237170.237244](https://doi.org/10.1145/237170.237244); T. Akenine-Möller, *Fast 3D
  triangle-box overlap testing*, J. Graphics Tools 6(1):29–33, 2001,
  DOI [10.1080/10867651.2001.10487535](https://doi.org/10.1080/10867651.2001.10487535)), each of
  its thirteen directions decided by a comparison of coordinates or the sign of an adaptive
  precision predicate (J. R. Shewchuk, *Adaptive precision floating-point arithmetic and fast
  robust geometric predicates*, Discrete Comput. Geom. 18(3):305–363, 1997,
  DOI [10.1007/PL00009321](https://doi.org/10.1007/PL00009321)). The pieces of a triangle in the
  cells by I. E. Sutherland, G. W. Hodgman, *Reentrant polygon clipping*, Commun. ACM
  17(1):32–42, 1974, DOI [10.1145/360767.360802](https://doi.org/10.1145/360767.360802).
- **Supports.** Imposed weakly: J. Nitsche, *Über ein Variationsprinzip zur Lösung von
  Dirichlet-Problemen bei Verwendung von Teilräumen, die keinen Randbedingungen unterworfen
  sind*, Abh. Math. Sem. Univ. Hamburg 36(1):9–15, 1971,
  DOI [10.1007/BF02995904](https://doi.org/10.1007/BF02995904); for finite cells, M. Ruess,
  D. Schillinger, Y. Bazilevs, V. Varduhn, E. Rank, *Weakly enforced essential boundary
  conditions for NURBS-embedded and trimmed NURBS geometries on the basis of the finite cell
  method*, Int. J. Numer. Meth. Engng 95(10):811–846, 2013,
  DOI [10.1002/nme.4522](https://doi.org/10.1002/nme.4522). The parameter of a cell is twice the
  largest eigenvalue of the cell's traction matrix against its stiffness, computed and not
  chosen: A. Embar, J. Dolbow, I. Harari, *Imposing Dirichlet boundary conditions with Nitsche's
  method and spline-based finite elements*, Int. J. Numer. Meth. Engng 83(7):877–898, 2010,
  DOI [10.1002/nme.2863](https://doi.org/10.1002/nme.2863). The eigenvalue is found by power
  iteration from a fixed start (its error from a random start: J. Kuczyński, H. Woźniakowski,
  *Estimating the largest eigenvalue by the power and Lanczos algorithms with a random start*,
  SIAM J. Matrix Anal. Appl. 13(4):1094–1122, 1992,
  DOI [10.1137/0613066](https://doi.org/10.1137/0613066)), and that the parameter exceeds it is
  checked for every cell by a Cholesky factorization (N. J. Higham, *Accuracy and Stability of
  Numerical Algorithms*, 2nd ed., SIAM 2002, §10.1). That the parameter grows without bound in a
  cell that holds a sliver of the face, F. de Prenter, C. Lehrenfeld, A. Massing, *A note on the
  stability parameter in Nitsche's method for unfitted boundary value problems*, Comput. Math.
  Appl. 75(12):4322–4336, 2018,
  DOI [10.1016/j.camwa.2018.03.032](https://doi.org/10.1016/j.camwa.2018.03.032). The surface
  quadrature of a triangle: M. G. Duffy, *Quadrature over a pyramid or cube of integrands with a
  singularity at a vertex*, SIAM J. Numer. Anal. 19(6):1260–1262, 1982,
  DOI [10.1137/0719090](https://doi.org/10.1137/0719090).
- **Cells of several levels.** The multi-level hp method: a divided cell stays, its children
  are laid over it, and there are no hanging nodes to constrain. Here the cells are divided and
  the degree is the same on every level. N. Zander, T. Bog,
  S. Kollmannsberger, D. Schillinger, E. Rank, *Multi-level hp-adaptivity: high-order mesh
  adaptivity without the difficulties of constraining hanging nodes*, Comput. Mech.
  55(3):499–517, 2015, DOI [10.1007/s00466-014-1118-x](https://doi.org/10.1007/s00466-014-1118-x);
  in three dimensions, N. Zander, T. Bog, M. Elhaddad, F. Frischmann, S. Kollmannsberger,
  E. Rank, *The multi-level hp-method for three-dimensional problems: dynamically changing
  high-order mesh refinement with arbitrary hanging nodes*, Comput. Methods Appl. Mech. Engrg.
  310:252–277, 2016, DOI [10.1016/j.cma.2016.07.007](https://doi.org/10.1016/j.cma.2016.07.007);
  the rules of which functions are unknowns, P. Kopp, E. Rank, V. M. Calo, S. Kollmannsberger,
  *Efficient multi-level hp-finite elements in arbitrary dimensions*, Comput. Methods Appl.
  Mech. Engrg. 401:115575, 2022,
  DOI [10.1016/j.cma.2022.115575](https://doi.org/10.1016/j.cma.2022.115575); an earlier
  unfitted hp-adaptive method, on hierarchical B-splines, D. Schillinger, E. Rank, *An unfitted
  hp-adaptive finite element
  method based on hierarchical B-splines for interface problems of complex geometry*, Comput.
  Methods Appl. Mech. Engrg. 200(47–48):3358–3380, 2011,
  DOI [10.1016/j.cma.2011.08.002](https://doi.org/10.1016/j.cma.2011.08.002).
- **Rounds that follow the solution.** The indicator is the strain energy of what the functions
  of the highest degree alone carry in a cell, the hierarchic indicator of the p-version (Szabó
  & Babuška 1991). Here it is capped by the cell's whole strain energy, which bounds the same
  thing (what is left of the solution in the cell when all its functions are dropped, not the
  highest alone) and is the indicator at degree 1, where no degree lies below the highest; the
  cap is this solver's own. The indicator chooses cells to divide, at one degree throughout.
  The cells that carry a share of its sum are divided: W. Dörfler, *A
  convergent adaptive algorithm for Poisson's equation*, SIAM J. Numer. Anal.
  33(3):1106–1124, 1996, DOI [10.1137/0733054](https://doi.org/10.1137/0733054). The share is
  one half, the largest for which optimal rates are reported as observed: C. Carstensen,
  M. Feischl, M. Page, D. Praetorius, *Axioms of adaptivity*, Comput. Math. Appl.
  67(6):1195–1253, 2014,
  DOI [10.1016/j.camwa.2013.12.003](https://doi.org/10.1016/j.camwa.2013.12.003), as quoted by
  L. Diening, C. Kreuzer, *On the threshold condition for Dörfler marking*,
  [arXiv:2003.10940](https://arxiv.org/abs/2003.10940), 2020 (a preprint with no journal
  reference on its arXiv page). What the rounds are held against (`tests/lame.rs`) is the rate
  such a method is proved to reach, the best a mesh of as many cells has, N^(−p/d) in the
  energy norm for a smooth solution in d dimensions: J. M. Cascón, C. Kreuzer, R. H. Nochetto,
  K. G. Siebert, *Quasi-optimal convergence rate for an adaptive finite element method*, SIAM
  J. Numer. Anal. 46(5):2524–2550, 2008,
  DOI [10.1137/07069047X](https://doi.org/10.1137/07069047X) (proved for conforming meshes of
  simplices and a residual estimator).
- **Separate pieces of material in one cell.** The cell is laid over itself once per piece, each
  copy integrated over its piece alone: A. Hansbo, P. Hansbo, *A finite element method for the
  simulation of strong and weak discontinuities in solid mechanics*, Comput. Methods Appl. Mech.
  Engrg. 193(33–35):3523–3540, 2004,
  DOI [10.1016/j.cma.2003.12.041](https://doi.org/10.1016/j.cma.2003.12.041); the same space
  as the phantom nodes of J.-H. Song, P. M. A. Areias, T. Belytschko, *A method for dynamic
  crack and shear band propagation with phantom nodes*, Int. J. Numer. Meth. Engng
  67(6):868–893, 2006, DOI [10.1002/nme.1652](https://doi.org/10.1002/nme.1652). The geometry
  it needs: a segment against a triangle by T. Möller, B. Trumbore, *Fast, minimum storage
  ray-triangle intersection*, J. Graphics Tools 2(1):21–28, 1997,
  DOI [10.1080/10867651.1997.10487468](https://doi.org/10.1080/10867651.1997.10487468); the point
  of a triangle closest to a point by C. Ericson, *Real-Time Collision Detection*, Morgan
  Kaufmann 2005, section 5.1.5; a segment clipped to a rectangle by Y.-D. Liang, B. A. Barsky,
  *A new concept and method for line clipping*, ACM Trans. Graph. 3(1):1–22, 1984,
  DOI [10.1145/357332.357333](https://doi.org/10.1145/357332.357333).
- **Ordering.** Nested dissection of the cells, the separator the unknowns two halves share:
  A. George, *Nested dissection of a regular finite element mesh*, SIAM J. Numer. Anal.
  10(2):345–363, 1973, DOI [10.1137/0710032](https://doi.org/10.1137/0710032); from the elements
  upward, as the direct solvers of hp finite elements order, M. Paszyński, D. Pardo,
  C. Torres-Verdín, L. Demkowicz, V. Calo, *A parallel direct solver for the self-adaptive hp
  Finite Element Method*, J. Parallel Distrib. Comput. 70(3):270–281, 2010,
  DOI [10.1016/j.jpdc.2009.09.007](https://doi.org/10.1016/j.jpdc.2009.09.007); the balance of
  a cut, R. J. Lipton, R. E. Tarjan, *A separator theorem for planar graphs*, SIAM J. Appl.
  Math. 36(2):177–189, 1979, DOI [10.1137/0136016](https://doi.org/10.1137/0136016), and
  R. J. Lipton, D. J. Rose, R. E. Tarjan, *Generalized nested dissection*, SIAM J. Numer. Anal.
  16(2):346–358, 1979, DOI [10.1137/0716027](https://doi.org/10.1137/0716027).
- **A system too large to factor** (`condense.rs`, `schwarz.rs`, `iterative.rs`). The unknowns
  an element has to itself are eliminated first, exactly: R. J. Guyan, *Reduction of stiffness
  and mass matrices*, AIAA J. 3(2):380, 1965,
  DOI [10.2514/3.2874](https://doi.org/10.2514/3.2874); E. L. Wilson, *The static condensation
  algorithm*, Int. J. Numer. Meth. Engng 8(1):198–203, 1974,
  DOI [10.1002/nme.1620080115](https://doi.org/10.1002/nme.1620080115). The others are found
  by conjugate gradients with an additive Schwarz preconditioner of two levels, the sum of
  exact inverses on overlapping parts of the unknowns (A. Toselli, O. Widlund, *Domain
  Decomposition Methods: Algorithms and Theory*, Springer 2005,
  DOI [10.1007/b137868](https://doi.org/10.1007/b137868), chapters 2 and 3). The parts are those
  of L. F. Pavarino, *Additive Schwarz methods for the p-version finite element method*,
  Numer. Math. 66(1):493–515, 1993,
  DOI [10.1007/BF01385709](https://doi.org/10.1007/BF01385709): the trilinear functions of the
  grid as the coarse level and, for every vertex, the functions of the elements around it.
  Its Theorem 1 bounds the condition number independently of the degree, of the number of
  elements and of their size, for a scalar problem on a fitted mesh of squares, with the
  extension to bricks in its section 4; for simplices, J. Schöberl, J. M. Melenk, C. Pechstein,
  S. Zaglmayr, *Additive Schwarz preconditioning for p-version triangular and tetrahedral
  finite elements*, IMA J. Numer. Anal. 28(1):1–24, 2008,
  DOI [10.1093/imanum/drl046](https://doi.org/10.1093/imanum/drl046). No such bound is proved
  for cut cells, for elasticity on them or for cells of several levels: there the choice of
  the parts is carried over, and what holds is measured (`tests/iteration.rs`). For finite
  cells the published preconditioners are supported by numerical experiment as well: blocks
  by element without a coarse level, J. N. Jomo, F. de Prenter, M. Elhaddad, D. D'Angella,
  C. V. Verhoosel, S. Kollmannsberger, J. S. Kirschke, V. Nübel, E. H. van Brummelen, E. Rank,
  *Robust and parallel scalable iterative solutions for large-scale finite cell analyses*,
  Finite Elem. Anal. Des. 163:14–30, 2019,
  DOI [10.1016/j.finel.2019.01.009](https://doi.org/10.1016/j.finel.2019.01.009); a block for
  every cut element, F. de Prenter, C. V. Verhoosel, E. H. van Brummelen, *Preconditioning
  immersed isogeometric finite element methods with application to flow problems*, Comput.
  Methods Appl. Mech. Engrg. 348:604–631, 2019,
  DOI [10.1016/j.cma.2019.01.030](https://doi.org/10.1016/j.cma.2019.01.030); blocks around the
  vertices as the smoother of a multigrid method, F. de Prenter, C. V. Verhoosel,
  E. H. van Brummelen, J. A. Evans, C. Messe, J. Benzaken, K. Maute, *Multigrid solvers for
  immersed finite element methods and immersed isogeometric analysis*, Comput. Mech.
  65(3):807–838, 2020,
  DOI [10.1007/s00466-019-01796-y](https://doi.org/10.1007/s00466-019-01796-y); and why a cut
  cell that holds little material conditions the system badly, F. de Prenter, C. V. Verhoosel,
  G. J. van Zwieten, E. H. van Brummelen, *Condition number analysis and preconditioning of
  the finite cell method*, Comput. Methods Appl. Mech. Engrg. 316:297–327, 2017,
  DOI [10.1016/j.cma.2016.07.006](https://doi.org/10.1016/j.cma.2016.07.006).
  **The stop** is the criterion of M. Arioli, *A stopping criterion for the conjugate gradient
  algorithm in a finite element method framework*, Numer. Math. 97(1):1–24, 2004,
  DOI [10.1007/s00211-003-0500-y](https://doi.org/10.1007/s00211-003-0500-y) (read as the
  report RAL-TR-2002-034): stop when the estimated energy norm of the error is no more than η
  times that of the solution, η taken from the error of the discretisation. The estimate is
  the sum ν of the last d terms γ (r, z) of the iteration, which is the squared energy norm of
  the error d steps back less that of the last iterate: equation (4.4) of Z. Strakoš,
  P. Tichý, *On error estimation in the conjugate gradient method and why it works in finite
  precision computations*, Electron. Trans. Numer. Anal. 13:56–80, 2002 (no DOI; the journal
  is open access), and with a preconditioner Z. Strakoš, P. Tichý, *Error estimation in
  preconditioned conjugate gradients*, BIT Numer. Math. 45(4):789–817, 2005,
  DOI [10.1007/s10543-005-0032-1](https://doi.org/10.1007/s10543-005-0032-1) (read as the
  authors' preprint of 15 September 2004). In floating point the identity has, to the first
  order in ε, two more terms, ‖x − x_j‖² − ‖x − x_{j+d}‖² = ν + ν E₁ + ‖x − x_j‖ E₂ in the
  energy norm (Theorem 4.4 of that preprint; without a preconditioner, Theorem 10.1 of the
  paper of 2002). The theorem assumes ε (n + c) κ(K) ≪ 1 and, for the preconditioner M,
  ε n² κ(M) ≪ 1 (ε the rounding unit, n the unknowns, c = h √n for at most h entries in a
  row of the matrix K, κ the condition number), and bounds |E₁| by
  ε max(κ(K), κ(M) √κ(K)) and |E₂| by ε √κ(K) |K|^½ (|x| + max |x_i|), each times a
  polynomial of small degree in n and d (|x| and |x_i| the Euclidean norms of the solution
  and of the iterates, the largest of them taken, |K| the largest eigenvalue of K). The
  signs of the two terms are not known, so in floating point ν is an estimate of the squared
  error d steps back and not a bound of it, a good one where the d steps took most of that
  error away and while its energy norm is much larger than |E₂|. The solver does not check
  the two conditions, and the theorem is for a preconditioner applied through its
  triangular factors, which the sum of solves used here is not. Arioli compares with the
  energy of the solution as xᵀb; the paper of 2005 shows that form to be unreliable once
  rounding has destroyed the orthogonality it rests on and gives the one used here, the sum
  of all the terms. d = 10 is the value Arioli takes from
  Golub and Meurant 1997 (section 3 of the report, which adds that a very ill conditioned
  matrix with a solution that is only continuous needs a larger d). In exact arithmetic the
  estimate is a lower bound of the squared error d steps back, and no bound of the error
  that is left: the paper of 2005 (section 5.1) shows it poor where the iteration hardly
  moves over d steps. η² is the fictitious stiffness α (of several bodies the smallest, and
  the default one where that is larger): on a grid that does not match the boundary the
  error that α adds in the energy norm is bounded by a constant
  times √α (Dauge, Düster & Rank 2015, cited below under Verification: Theorem 4.1 of the
  preprint hal-00850602, for the p-version on a fixed grid with exact integration and
  displacements prescribed on the outer boundary); the constant is not known, so this sets
  the scale of the tolerance and not a balance of two errors. The steps allowed are those
  that cost the multiplications of factoring the same system, Σ c (c − 1) / 2 over the
  columns of the factor with c entries each (a column takes that many to update the columns
  after it), counted without factoring. The DOIs of this entry resolved at
  Crossref on 2026-12-03, with their first author, year, title and venue checked against the
  metadata there.
- **Verification** (`crates/fcm/tests`). The orders of convergence the tests measure on Lamé's
  cylinder, h^(p+1) in the displacement and h^p in the stress, are those of halving the cells
  at a fixed degree p on a smooth solution (Szabó & Babuška 1991) and hold on cut cells: M. Dauge, A. Düster, E. Rank,
  *Theoretical and numerical investigation of the finite cell method*, J. Sci. Comput.
  65(3):1039–1064, 2015, DOI [10.1007/s10915-015-9997-3](https://doi.org/10.1007/s10915-015-9997-3);
  with supports by Nitsche's method, E. Burman, P. Hansbo, *Fictitious domain finite element
  methods using cut elements: II. A stabilized Nitsche method*, Appl. Numer. Math.
  62(4):328–341, 2012, DOI [10.1016/j.apnum.2011.01.008](https://doi.org/10.1016/j.apnum.2011.01.008).
  The targets of the standard problems are those of the oracle's cases (docs/verification.md):
  Lamé's and Kirsch's closed forms, NAFEMS LE1, MacNeal–Harder. The cells a radius of curvature
  needs are, by degree and basis, the coarsest at which the stress on the equator of a
  spherical cavity in a body in tension is within 2 % of its closed form,
  (27 − 15ν) / (2 (7 − 5ν)) times the pull (asserted for the tensor product at degrees 1 to 5
  and for the trunk space at degrees 2 to 6; higher degrees take the limit of the highest of
  those): J. N. Goodier, *Concentration of stress around spherical
  and cylindrical inclusions and flaws*, J. Appl. Mech. 1(2):39–44, 1933,
  DOI [10.1115/1.4012173](https://doi.org/10.1115/1.4012173), and checked at degrees 3 and 4 on
  Lamé's tube and
  hollow sphere under pressure (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd
  ed., McGraw-Hill 1970). The eleven DOIs of the cells of several levels, the rounds, the
  separate pieces and the cavity resolved at Crossref on 2026-11-28, and that of Cascón and
  others on 2026-12-01, with their first author, year, title and venue checked against the
  metadata there.
- **Bodies bonded where they touch** (`bonds.rs`). Two bodies on grids of their own are joined
  by Nitsche's method for an interface: A. Hansbo, P. Hansbo, *An unfitted finite element
  method, based on Nitsche's method, for elliptic interface problems*, Comput. Methods Appl.
  Mech. Engrg. 191(47–48):5537–5552, 2002,
  DOI [10.1016/S0045-7825(02)00524-8](https://doi.org/10.1016/S0045-7825(02)00524-8). The
  method takes the traction on the interface as a weighted average of the two sides', and the
  choice of the weights is the subject of C. Annavarapu, M. Hautefeuille, J. E. Dolbow, *A
  robust Nitsche's formulation for interface problems*, Comput. Methods Appl. Mech. Engrg.
  225–228:44–54, 2012, DOI [10.1016/j.cma.2012.03.008](https://doi.org/10.1016/j.cma.2012.03.008).
  Here all the weight is on one body, the one-sided form of P. Hansbo, *Nitsche's method for
  interface problems in computational mechanics*, GAMM-Mitteilungen 28(2):183–206, 2005,
  DOI [10.1002/gamm.201490018](https://doi.org/10.1002/gamm.201490018) (section 3, remark
  3.1), and that body is the less rigid one, by its shear modulus: the rule of the master and
  slave formulation of T. Gustafsson, R. Stenberg, J. Videman, *On Nitsche's method for elastic
  contact problems*, SIAM J. Sci. Comput. 42(2):B425–B446, 2020,
  DOI [10.1137/19M1246869](https://doi.org/10.1137/19M1246869) (section 3, equation 3.27), and
  of method II of their *Error analysis of Nitsche's mortar method*, Numer. Math.
  142(4):973–994, 2019,
  DOI [10.1007/s00211-019-01039-5](https://doi.org/10.1007/s00211-019-01039-5). Weights that
  follow the coefficients end there as the contrast grows: E. Burman, P. Zunino, *A domain
  decomposition method based on weighted interior penalties for advection-diffusion-reaction
  problems*, SIAM J. Numer. Anal. 44(4):1612–1638, 2006,
  DOI [10.1137/050634736](https://doi.org/10.1137/050634736) (equation 2.22). The parameter
  is twice the value taken for the largest eigenvalue of each cell's own problem, computed as
  for a support. The
  interface is cut into the polygons in which a piece of the one face meets a piece of the
  other, as the segments of a mortar method are: M. A. Puso, T. A. Laursen, *A mortar
  segment-to-segment contact method for large deformation solid mechanics*, Comput. Methods
  Appl. Mech. Engrg. 193(6–8):601–629, 2004,
  DOI [10.1016/j.cma.2003.10.010](https://doi.org/10.1016/j.cma.2003.10.010). The compound
  cylinder the bond is checked on is in S. P. Timoshenko, J. N. Goodier, *Theory of
  Elasticity*, 3rd ed., McGraw-Hill 1970. The first three DOIs resolved at Crossref on
  2026-12-01 and the four on which body gives the traction on 2026-12-02, with their authors,
  year, title and venue checked against the metadata there.
- **Bodies that slide on each other** (`bonds.rs`, `Grip::Sliding`). The terms of the bond
  with the traction and the jump of the displacement replaced by their parts along the
  normal: the frictionless case, for bodies that do not part, of C. Annavarapu,
  M. Hautefeuille, J. E. Dolbow, *A Nitsche stabilized finite element method for frictional
  sliding on embedded interfaces. Part I: Single interface*, Comput. Methods Appl. Mech.
  Engrg. 268:417–436, 2014,
  DOI [10.1016/j.cma.2013.09.002](https://doi.org/10.1016/j.cma.2013.09.002) (resolved at
  Crossref on 2026-12-01, with its authors, year, title and venue checked there). No
  friction and no parting are in it: the solve stays linear. Where either of the two faces is
  named with the cylinder, sphere, cone or torus it lies on, they are held across that
  surface's normal, which is elementary geometry and has no source.
- **Bodies left free to move** (`bonds/free.rs`, `free_motions`; `dense.rs`, `null_space`). The
  rigid motions that no support and no joint resists are the null space of a positive
  semi-definite matrix, found by the Cholesky decomposition with complete pivoting, which
  N. J. Higham analyses in *Analysis of the Cholesky decomposition of a semi-definite matrix*,
  in Reliable Numerical Computation, Oxford University Press 1990, pp. 161–186,
  DOI [10.1093/oso/9780198535645.003.0010](https://doi.org/10.1093/oso/9780198535645.003.0010).
  It stops at n ε times the largest diagonal entry, the cutoff `low_rank_factor` has on the same
  factorization and twice what LAPACK's `DPSTRF` documents as its default (n times the rounding
  unit, which is half of ε), widened by what the entries may be off by.
  They are compensated sums (W. Kahan's), whose error does not grow with the number of terms:
  D. Goldberg, *What every computer scientist should know about floating-point arithmetic*,
  ACM Computing Surveys 23(1):5–48, 1991, theorem 8,
  DOI [10.1145/103162.103163](https://doi.org/10.1145/103162.103163). The two DOIs resolved at
  Crossref on 2026-12-02, with their authors, year, title and venue checked there.

## Part U: Finite-volume flow and the zonal hybrid with the lattice (M26, #1325)

The finite-volume solver `fieldcraft-fv` is the body-fitted wall zone of a zonal hybrid: a thin
mesh of hexahedra and wedges on the body, coupled by overlap to the lattice Boltzmann solver in
the bulk and the wake, and the core M26 builds on. This Part surveys what it is written from and
what was weighed against it. Stage S1 is the solver alone; the coupling is S2 onwards. The DOIs
were resolved at Crossref on 2026-12-02, their authors, year, title and venue checked there. The
books have no DOI and are cited by title, edition and publisher. No CFD package's code was
opened; OpenFOAM's (GPL) never is.

**U1. Why a zone, and what it solves.**
- The lattice resolves a wall layer only with cubic cells everywhere, so the cell count of a
  resolved layer grows as the cube of the wall-normal resolution; a body-fitted zone stretches
  its cells along the wall instead. An overlapping (overset) coupling of a finite-volume
  Navier–Stokes solver to a lattice, unsteady and validated on aeroacoustic cases:
  G. Suss, M. Mary, T. Le Garrec, S. Marié, *A hybrid lattice Boltzmann – Navier–Stokes method for
  unsteady aerodynamic and aeroacoustic computations*, J. Comput. Phys. 485:112098, 2023,
  DOI [10.1016/j.jcp.2023.112098](https://doi.org/10.1016/j.jcp.2023.112098); on curvilinear
  overset grids, the same authors, AIAA paper 2023-3433,
  DOI [10.2514/6.2023-3433](https://doi.org/10.2514/6.2023-3433). Their solver carries an energy
  equation the athermal lattice lacks; the closure that mismatch needs leaves an interface
  noise they name, and keeps their wake inside the finite-volume grid. FieldCraft's zone solves
  the lattice's own equations instead: the isothermal, weakly compressible Navier–Stokes
  equations with p = c_s²ρ, which the lattice recovers at second order (T. Krüger et al., *The
  Lattice Boltzmann Method*, Springer 2017, §4.1,
  DOI [10.1007/978-3-319-44649-3](https://doi.org/10.1007/978-3-319-44649-3); J. Latt, B. Chopard,
  P. Albuquerque, *Spatial coupling of a lattice Boltzmann fluid model with a finite difference
  Navier–Stokes solver*, arXiv physics/0511243, 2005, §2.3). The bulk viscosity is an input
  set to the lattice collision's value, which depends on the collision (P. J. Dellar, *Bulk and
  shear viscosities in lattice Boltzmann equations*, Phys. Rev. E 64:031203, 2001,
  DOI [10.1103/physreve.64.031203](https://doi.org/10.1103/physreve.64.031203)), so sound is
  damped alike on both sides.
- Pressure-based rather than density-based: the pressure equation carries sound implicitly, so a
  wall cell much thinner than a lattice cell runs at the lattice's time step; pressure as the
  main variable stays valid down to the incompressible limit (R. I. Issa, *Solution of the
  implicitly discretised fluid flow equations by operator-splitting*, J. Comput. Phys.
  62(1):40–65, 1986, DOI [10.1016/0021-9991(86)90099-9](https://doi.org/10.1016/0021-9991(86)90099-9)),
  which M26's incompressible solver is (c_s → ∞).
- Weighed and refused: a finite-volume discretisation of the lattice Boltzmann equation itself
  (X. Peng, H. Xi, C. Duncan, S.-H. Chou, Phys. Rev. E 59:4675–4682, 1999,
  DOI [10.1103/physreve.59.4675](https://doi.org/10.1103/physreve.59.4675); G. Di Ilio et al.,
  Phys. Rev. E 95:013309, 2017, DOI [10.1103/PhysRevE.95.013309](https://doi.org/10.1103/PhysRevE.95.013309)):
  19 unknowns per cell and a time step tied to the smallest cell through the particle speed or
  the relaxation time, tens to hundreds of sub-steps per lattice step in a wall cell.

**U2. Arrangement and geometry.** Cell-centred, collocated (ρ and ρu at the cell centroids) on
any linear solid cell through a face list (owner, neighbour or boundary patch, area vector,
centroid), faces and cells split into triangles and tetrahedra about their vertex means for the
area vectors, centroids and volumes; the face's area vector is computed once, so every cell's
area vectors close exactly and a uniform stream is preserved on any mesh: J. H. Ferziger,
M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer 2020,
ch. 9, DOI [10.1007/978-3-319-99693-6](https://doi.org/10.1007/978-3-319-99693-6).

**U3. Gradients.** Weighted least squares over the face neighbours, exact for linear fields on
any cell shape, with inverse-square-distance weights, which keep the gradient accurate on the
stretched cells of a wall layer: D. J. Mavriplis, *Revisiting the least-squares procedure for
gradient reconstruction on unstructured meshes*, 16th AIAA CFD Conference, AIAA 2003-3986,
DOI [10.2514/6.2003-3986](https://doi.org/10.2514/6.2003-3986). Face gradients for the viscous
stress: the interpolated cell gradients with their component along the line of centres replaced
by the two-point difference (Ferziger, Perić & Street 2020, §9.8).

**U4. Convection.** Second-order central, no upwinding (an LES carries no numerical dissipation
it can avoid): the momentum flux through a face is the face mass flux times the arithmetic mean
of the two cells' velocities, the discrete form that conserves kinetic energy when the mass
balance holds: Y. Morinishi, T. S. Lund, O. V. Vasilyev, P. Moin, *Fully conservative higher
order finite difference schemes for incompressible flow*, J. Comput. Phys. 143(1):90–124, 1998,
DOI [10.1006/jcph.1998.5962](https://doi.org/10.1006/jcph.1998.5962); on unstructured
collocated meshes, K. Mahesh, G. Constantinescu, P. Moin, *A numerical method for large-eddy
simulation in complex geometries*, J. Comput. Phys. 197(1):215–240, 2004,
DOI [10.1016/j.jcp.2003.11.031](https://doi.org/10.1016/j.jcp.2003.11.031). The collocated
arrangement leaves a residual kinetic-energy error from the pressure term: F. N. Felten,
T. S. Lund, J. Comput. Phys. 215(2):465–484, 2006,
DOI [10.1016/j.jcp.2005.11.009](https://doi.org/10.1016/j.jcp.2005.11.009); the inviscid
Taylor–Green check measures it.

**U5. Pressure–velocity coupling and time.** A fractional step: a momentum predictor with the
old pressure gradient, then a pressure-increment equation, then the correction of cell momenta
and face mass fluxes (J. Kim, P. Moin, *Application of a fractional-step method to
incompressible Navier–Stokes equations*, J. Comput. Phys. 59(2):308–323, 1985,
DOI [10.1016/0021-9991(85)90148-2](https://doi.org/10.1016/0021-9991(85)90148-2); the
incremental form, J. van Kan, *A second-order accurate pressure-correction scheme for viscous
incompressible flow*, SIAM J. Sci. Stat. Comput. 7(3):870–891, 1986,
DOI [10.1137/0907059](https://doi.org/10.1137/0907059)). With p = c_s²ρ the mass balance turns
the Poisson equation into a Helmholtz one, V δp/(c_s²Δt²) − ∇·∇δp = …, symmetric positive
definite and constant on a fixed mesh at a fixed step, so it is solved by Chebyshev iteration
with the line preconditioner of U5a, a count fixed at set-up; the sparse Cholesky of Part G is
only the test oracle for it. Face mass fluxes are rebuilt each
step from the interpolated predicted momentum with its pressure gradient replaced by the compact
two-point difference, which removes the collocated checkerboard (C. M. Rhie, W. L. Chow, AIAA J.
21(11):1525–1532, 1983, DOI [10.2514/3.8284](https://doi.org/10.2514/3.8284); Y. Zang,
R. L. Street, J. R. Koseff, *A non-staggered grid, fractional step method for time-dependent
incompressible Navier–Stokes equations in curvilinear coordinates*, J. Comput. Phys.
114(1):18–33, 1994, DOI [10.1006/jcph.1994.1146](https://doi.org/10.1006/jcph.1994.1146); Mahesh
et al. 2004). Rebuilt each step, they stay within Δt·O(h²) of the cell momentum (Δt·O(h⁴) on
uniform grids), so the kinetic-energy error is first order in Δt, as for any time-step-dependent
momentum interpolation (F. N. Felten, T. S. Lund 2006, above); carried from step to step, as the
time-step-consistent form does (S. K. Choi, *Note on the use of momentum interpolation method for
unsteady flows*, Numer. Heat Transf. A 36(5):545–550, 1999,
DOI [10.1080/104077899274679](https://doi.org/10.1080/104077899274679)), the gap would grow with
time. On skewed cells the difference of the two-point and the interpolated cell pressure gradients
is not a diffusion of the density (it anti-diffuses some directions), so the face term is
a(I − P)² of the face pressure differences, P the per-cell least-squares fit of those differences
weighted by the two-point coefficients a: positive semi-definite on any mesh, and the Rhie–Chow
term's symbol on a uniform grid. The explicit pressure is centred at pⁿ + ½δp of the first pass.
This is the solver's own construction, from a von Neumann and matrix analysis of the scheme. The
time scheme is second order and reads no data between steps: a Runge–Kutta scheme's stage data
would have to be interpolated in time at the coupling interface, and Suss et al. 2023 show that
interpolating in space and in time together makes spurious waves. The pressure–density coupling
must itself be second order in time: a first-order (backward Euler) Helmholtz equation damps a
ten-point sound wave by 6 % per step at the lattice's step. Crank–Nicolson couples pressure and
density (Kim & Moin 1985); a predictor with Adams–Bashforth 2 for every explicit term is followed
by a second pass from tⁿ whose convective term is the trapezoidal mean of the convection at tⁿ and
of the predicted state, the same factor serving both passes. Adams–Bashforth 2 convection alone
grows a sound wave carried by the flow by 4M sin⁴(φ/2) per step (φ the Crank–Nicolson phase per
step, M the Mach number along the wave) at any Δt, which a wall cell at the lattice's step (an
acoustic Courant number of 14–25) cannot afford; the trapezoidal weight removes that growth. The
viscous term stays explicit in S1, its step refused above three quarters of the bound from the
operator's largest eigenvalue (νΔt/h² < 1/12 on squares, 1/16 on cubes, with ν_b = 2ν/3): on the
scalar model of the two passes every root stays in the unit circle up to three quarters at
convective numbers up to ½, and leaves it at 0.9. It becomes implicit across the wall layer before
S3. The dynamic viscosity is ρ_ref ν, constant, as an isothermal gas's is. The rebuilt face fluxes
carry a sixth-difference density diffusion that loses 0.94 % of a sound wave per wavelength at 10
points per wavelength at acoustic Courant number 1/√3 (0.10 % at 16); faces-primary schemes, whose cell velocities are
reconstructed from carried face fluxes (B. Perot, *Conservation properties of unstructured
staggered mesh schemes*, J. Comput. Phys. 159(1):58–89, 2000,
DOI [10.1006/jcph.2000.6424](https://doi.org/10.1006/jcph.2000.6424)), are lossless and free of
the drift, and are studied before the coupling.

**U5a. Lines and the iteration count of the pressure equation** (`fieldcraft_fv::lines`, #1341). The
pressure equation's preconditioner is block Jacobi over lines of cells walked from each wall face
through the opposite face of each hexahedron or wedge, through the stretched layers where the
equation is stiff: line-implicit relaxation on stretched unstructured meshes, D. J. Mavriplis,
*Multigrid strategies for viscous flow solvers on anisotropic unstructured meshes*, J. Comput.
Phys. 145(1):141–165, 1998, DOI [10.1006/jcph.1998.6036](https://doi.org/10.1006/jcph.1998.6036).
With A = T + N (T the tridiagonal part inside lines with A's full diagonal, N the couplings between
lines) and every coupling a_f > 0, the spectrum of T⁻¹A lies in [1 − ρ, 1 + ρ] with ρ = max_c
n_c/(M_c + n_c), n_c the coupling of cell c to other lines and M_c its mass term: the mass term
makes the bound local, independent of the mesh size and of the wall-normal aspect ratio. This bound
is the solver's own (proof in `Lines::bound`). The GPU backend's lines are the walks trimmed to
the links the bound needs: a link is cut when both its cells keep n_c/(M_c + n_c) ≤ ρ with its
coupling counted, tried from each line's far end (`Lines::trimmed`). ρ and the count are
unchanged; the CPU reference keeps the walks. Chebyshev iteration on that interval needs no inner
product, so its count is fixed before the run: k = ⌈ln(2/τ)/ln(1/q)⌉, q = (√κ − 1)/(√κ + 1),
κ = (1 + ρ)/(1 − ρ) (Y. Saad, *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM 2003,
§12.3, Algorithm 12.1).

**U6. Boundaries and the receiver port.** No-slip walls (moving walls give Couette flow and the
driven lid), periodic face pairs, velocity inflow and pressure outflow (the Schäfer–Turek
channel). The zone's outer boundary is a receiver port: its two outermost cell layers are not
computed but imposed each step, so the first computed cell's gradient stencil reads imposed
values only; two layers on each side is Suss et al.'s overset arrangement (AIAA 2023-3433), and
explicit interpolation with a donor never itself a receiver is G. Chesshire, W. D. Henshaw,
*Composite overlapping meshes for the solution of partial differential equations*, J. Comput.
Phys. 90(1):1–64, 1990, DOI [10.1016/0021-9991(90)90196-8](https://doi.org/10.1016/0021-9991(90)90196-8).
In S1 the port is fed closed-form fields.

**U7. Wall force.** The force on the body is the sum over its wall faces of the traction
−p n + τ n, each face's pressure and viscous stress from the same face formulas the momentum
equation uses (Ferziger, Perić & Street 2020, §9.6), split into pressure and friction; the annular
Couette torque checks it.

**U8. Verification** (closed forms and published benchmarks, docs/verification.md). A uniform
stream on distorted hexahedra and wedges; Couette and Poiseuille flow; the Taylor–Green vortex,
its viscous decay and, inviscid, its kinetic-energy drift with its order in Δt; a plane sound
wave and Suss et al.'s Gaussian pulse at c_s with the viscous decay e^(−νk²t) that the lattice's
bulk viscosity gives (ν_b = 2ν/3); their convected vortex, set up consistently for a weakly
compressible flow after F. Wissocq, J.-F. Boussuge, P. Sagaut, Phys. Rev. E 101:043306, 2020,
DOI [10.1103/PhysRevE.101.043306](https://doi.org/10.1103/PhysRevE.101.043306), and the same
vortex through the receiver port; annular Couette torque; the lid-driven cavity against
U. Ghia, K. N. Ghia, C. T. Shin, *High-Re solutions for incompressible flow using the
Navier–Stokes equations and a multigrid method*, J. Comput. Phys. 48(3):387–411, 1982,
DOI [10.1016/0021-9991(82)90058-4](https://doi.org/10.1016/0021-9991(82)90058-4); and the
cylinder in a channel, 2D-1 and 2D-2, within the bands of M. Schäfer, S. Turek et al.,
*Benchmark computations of laminar flow around a cylinder*, 1996,
DOI [10.1007/978-3-322-89849-4_39](https://doi.org/10.1007/978-3-322-89849-4_39).

**U9. The coupling (S2 onwards, not yet implemented).** Both ways by interpolation exact for
quadratics, of ρ, u and the zone's velocity gradient, at the same time step and with no
interpolation in time (Suss et al. 2023). Lattice populations at the fringe are rebuilt from
(ρ, u, ∇u) through the regularised collision's own reconstruction (J. Latt, B. Chopard,
*Lattice Boltzmann method with regularized pre-collision distribution functions*, Math.
Comput. Simul. 72:165–168, 2006, DOI [10.1016/j.matcom.2006.05.017](https://doi.org/10.1016/j.matcom.2006.05.017);
J. Jacob, O. Malaspinas, P. Sagaut, J. Turbul. 19:1051–1076, 2018,
DOI [10.1080/14685248.2018.1540879](https://doi.org/10.1080/14685248.2018.1540879)). Linear
interpolation is refused: in a lattice it adds a viscosity proportional to the spacing (X. He,
*Error analysis for the interpolation-supplemented lattice-Boltzmann equation scheme*, Int. J. Mod. Phys. C
8(4):737–745, 1997, DOI [10.1142/s012918319700062x](https://doi.org/10.1142/s012918319700062x)).

---

## Part V: Craig–Bampton component mode synthesis (M16, #1725), as implemented

**V1. Fixed-interface component mode synthesis (`fieldcraft_solver::cms`, `solve.cms`).**
- **Citations.**
  - R. R. Craig & M. C. C. Bampton, *Coupling of Substructures for Dynamic Analyses*, 1968.
  - R. J. Guyan, *Reduction of stiffness and mass matrices*, AIAA J. 3(2):380, 1965, DOI [10.2514/3.2874](https://doi.org/10.2514/3.2874).
  - R. R. Craig & A. J. Kurdila, *Fundamentals of Structural Dynamics*, 2006.
  - G. H. Golub & C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 (Householder tridiagonalization and implicit symmetric QR with Wilkinson shifts, paired with diagonally pre-scaled dense Cholesky for `K_r z = λ M_r z`).
- **Method.** Partition free structural DOFs into boundary (interface) DOFs `b` and interior DOFs `i` after exact constraint elimination (`Reduction`); factor `K_ii` once with supernodal sparse Cholesky; compute static constraint modes `Φ_c = −K_ii⁻¹ K_ib` in fixed batches and reuse the same factor at shift `σ = 0` in shift-invert block Lanczos for the lowest fixed-interface normal modes `(K_ii − ω² M_ii) φ = 0`; project onto the Craig–Bampton basis `Ψ = [I, 0; Φ_c, Φ_n]` to obtain symmetric reduced matrices `K_r` (with exact zero `K_bm`) and `M_r`, plus dimensionless coupling/orthogonality/symmetry diagnostics, optional reduced eigensolve, and optional static condensation recovery (`f_r = Ψᵀ f`). Setting `modes = 0` recovers exact Guyan static reduction.
- **Verification.** `tests/oracle/cms-cantilever-beam` (exact `K_bb^s`, Guyan consistent `M_bb^s[0,0]`, clamped–clamped fixed-interface modes, clamped–free reduced modes, and static tip deflection against Euler–Bernoulli theory: Timoshenko, Young & Weaver 1974; Blevins 1979) and `crates/solver/tests/cms.rs` (two-substructure Craig–Bampton assembly, monotonic Rayleigh–Ritz convergence, free–free 3D solid with coupled reference-point interface, 2 µm vs 20 m scale invariance, and multi-thread bit-for-bit determinism).
