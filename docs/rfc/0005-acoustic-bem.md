# RFC 0005: Acoustic boundary elements (Helmholtz BEM)

- **Status:** proposed, open for comment. No code lands until §2 is agreed.
- **Discussion:** the pull request that adds this RFC
- **Scope:** steady-state linear acoustics in a homogeneous fluid by the boundary element method:
  radiation and scattering outside a body, the sound field inside a cavity, on triangle surface
  meshes, at the frequencies of a sweep
- **Out of scope:** everything specific to loudspeakers (drivers, lumped acoustic networks,
  enclosure, horn and vent generators, port design, driver catalogues), time-domain acoustics
  (M23), Helmholtz finite elements and structure–acoustic coupling (M19; §7 says how they meet
  this later), flow noise

## 1. Summary

FieldCraft has no acoustic radiation solver. The roadmap's acoustics entry (M19) is Helmholtz
finite elements with absorbing boundaries, which suits cavities and needs a truncated mesh of
the air for anything that radiates. Boundary elements need only the surface, satisfy the
radiation condition exactly, and are the usual method for radiation and scattering in an
unbounded fluid (S. Marburg and B. Nolte, eds., *Computational Acoustics of Noise Propagation in
Fluids*, Springer 2008, ch. 0 and 11; T. W. Wu, ed., *Boundary Element Acoustics*, WIT Press
2000).

`fieldcraft-bem` is written from the published methods (§4), in FieldCraft's own structure, to
FieldCraft's rules. It is not a port.

One implementation is read for reference while it is written: `bem-core`, the solver crate of
speaker-bem, a private loudspeaker simulation project by James Carruthers (22,000 lines of Rust,
7,100 of tests). It solves the same problems and its documents record what went wrong on the way,
which is what a second implementation most needs. §2 says exactly what "read for reference"
allows and asks the maintainer to agree to it. Nothing of speaker-bem's loudspeaker model, mesh
generators, browser application or comparison harness is used at all (§3).

## 2. Before any code lands

### 2.1 Written from the papers; speaker-bem read for reference

AGENTS.md forbids copying, adapting or porting code from another CAE or simulation app or solver,
and allows permissively licensed code to be read for reference. speaker-bem is a simulation app, so this RFC proposes the second and not the
first, and states the line between them:

- Each module is written from its cited source (§4.1), with FieldCraft's types, error handling,
  threading and naming. The source is read first; the module's documentation cites it.
- speaker-bem is read for what it learned: which formulations and quadratures failed and why,
  where accuracy was lost, which test cases caught which faults, how costs scale. Its design
  notes and validation record are the main reading.
- No file or function of speaker-bem is transcribed, translated or adapted, with or without
  attribution. Where a piece cannot be written without doing that, it is written from a public
  source or left out.
- A method that cannot be written from a public source is left out until one is found, whether
  or not speaker-bem implements it.
- No constant is taken from speaker-bem. Each comes from a cited source or a derivation (§4.2).

**Asked:** that the maintainer agrees this is "read for reference" and not a port. If it is
judged a port, the exception RFC 0002 asks for WARP3D would be needed here too, and this RFC
does not ask for it.

### 2.2 Licence and authorship

Reading for reference is allowed for permissively licensed code, and speaker-bem has no licence
file: one crate (`bem-network`, not used) declares MIT; `bem-core` declares nothing. Its history
has two authors: James Carruthers, and Claude (Anthropic's coding agent) working at his
direction. **Asked:** that the work waits until James Carruthers licenses `bem-core` as
MIT OR Apache-2.0 in writing (a licence commit in speaker-bem and a statement on this RFC's
discussion). No new entry in `deny.toml` is needed.

### 2.3 Comparisons with proprietary software

speaker-bem's application crate was compared with a closed-source acoustic simulation program in
September 2026: a harness, seven comparison cases with that program's results as fixtures, a test
and a page of results. The solver crate, `bem-core`, does not mention that program in its sources
or tests, and its own tests compare with closed-form solutions.

The maintainer's answer (December 2026): comparisons with proprietary software are removed, and
results are compared with published work. So:

1. None of the comparison material is copied, read or used as a reference. No number from
   another program enters FieldCraft in any form. The comparisons are also removed from
   speaker-bem before it is read for this work.
2. Every reference value is a closed form, a value printed in a paper, book or standard, or a
   published measurement. They are collected, with their sources, in
   [Acoustics: published results and references](../verification/acoustics-references.md),
   which lands with this RFC and grows as cases are added.
3. Each module lands only with its row of the provenance table (§4) filled in: the public paper
   or textbook the method comes from, cited in the module's documentation and in
   `docs/solvers/literature.md`. Sources may be cited from memory when the row is written; a
   value or formula is checked against the publication before an oracle case depends on it.
4. Every constant is traced the same way (§4.2). A constant with no source and no derivation is
   refused, as AGENTS.md requires.

## 3. What is written, and what speaker-bem is read for

Line counts are speaker-bem's sources at commit `4a5ee2a`; they show the size of each part, not
what is taken.

| Part | In speaker-bem | In FieldCraft |
|---|---|---|
| Collocation on flat triangles with one pressure each; exterior and interior equations; field pressure and velocity | `lib.rs`, `quadrature.rs`, `geometry.rs`, 3,800 lines | written (phase 1) |
| Dense LU and QR | `linalg.rs`, through `faer` | written: our own dense complex LU with partial pivoting and Householder QR (Golub and Van Loan), since ADR 0001 rejects `faer` |
| CHIEF points, Burton–Miller equation | in the above and `hmatrix.rs` | written (phase 1) |
| Far-field pattern | `far_pattern.rs`, 230 | written (phase 2) |
| Rigid reflecting planes by images | `mirror.rs`, 530 | written (phase 3) |
| Locally reacting surfaces, porous-material model | `surface.rs`, 420 | written (phase 3), after §4.2 |
| Fluid domains joined on a shared surface | `interface.rs`, 1,230 | written (phase 3) |
| Hierarchical matrices, adaptive cross approximation, GMRES with deflation, hierarchical LU preconditioner, tabulated far quadrature | `hmatrix.rs`, `hmatrix/hlu.rs`, `farfield.rs`, 9,500 | written (phase 4), scalar kernels only; this is where speaker-bem's record of failures (split blocks, stagnating restarts) saves the most |
| Linear and quadratic discontinuous pressure, six-node curved triangles | `dofs.rs`, `shape_quadrature.rs`, `curved.rs`, 2,400 | written (phase 5) |
| Continuous linear Galerkin | `galerkin.rs`, `galerkin_quadrature.rs`, 2,300 | written (phase 5) |
| Bodies of revolution | `axisym.rs`, 1,270 | written (phase 5) |
| Study timers, GPU experiments | `profile.rs`, `gpu_*.wgsl` | not used; a GPU backend, if wanted, is a later L7 crate with its own RFC |
| Lumped networks, drivers, filters | `bem-network`, 2,500 | not used (loudspeaker) |
| Generators, remesher, driver library, analysis, mesh readers | `bem-app`, 18,200 | not used (loudspeaker; geometry and meshes come from FieldCraft) |
| Browser application, scripts, comparisons with other programs, driver catalogue | `web/`, `scripts/` | not used, not read |

What FieldCraft's rules ask of the crate, and where that differs from the reference:

- **Never crash.** Every failure is a `Result` through the crate's error type; input-derived
  numbers are indexed with `get()`; the crate root carries the deny list. (speaker-bem panics on
  internal errors and aborts in release builds.)
- **Bounds.** Caps on triangles, unknowns, dense-matrix memory, frequencies in a sweep, block
  ranks, GMRES products and restarts, quadrature subdivision depth; each reports when it stops
  early. Checked against `Session::limits` in hostile-input tests.
- **Determinism.** Sine, cosine and the exponential come from the `libm` crate, as elsewhere in
  FieldCraft. Threads go through `fieldcraft-parallel` (fixed blocks, sums in a fixed order); no
  kernel is chosen by CPU feature at run time; no hash order reaches a result. The cross
  approximation's sample points come from a seeded generator of our own with a fixed stream per
  block. (speaker-bem's results differ between C libraries and it uses AVX kernels in `unsafe`
  code; neither comes here.)
- **Units.** SI inside; parameters and results convert through `crates/model/src/units`.
- **wasm.** The crate builds for `wasm32-unknown-unknown`, sequential there.
- **Dependencies.** `num-complex` and `libm` only (both already in the workspace).

## 4. Provenance

### 4.1 Methods

The source each method is written from. Each is read, and its row confirmed or corrected, in the
pull request that adds the module.

| Method | Source |
|---|---|
| Helmholtz integral equation, collocation, free term, sign conventions for \(e^{+i\omega t}\) | A. D. Pierce, *Acoustics*, ASA 1989, §4.6; Wu 2000, ch. 2; Marburg and Nolte 2008, ch. 11 |
| Static single layer over a flat triangle in closed form | D. R. Wilton et al., IEEE Trans. Antennas Propag. 32(3), 1984, 276–281 |
| Static double layer as a solid angle | A. van Oosterom and J. Strackee, IEEE Trans. Biomed. Eng. 30(2), 1983, 125–126 |
| Singular self integrals in polar coordinates | M. G. Duffy, SIAM J. Numer. Anal. 19(6), 1982, 1260–1262 |
| Triangle quadrature rules | D. A. Dunavant, Int. J. Numer. Methods Eng. 21, 1985, 1129–1148 |
| Irregular frequencies: interior points (CHIEF) | H. A. Schenck, J. Acoust. Soc. Am. 44(1), 1968, 41–58 |
| Irregular frequencies: combined equation | A. J. Burton and G. F. Miller, Proc. R. Soc. Lond. A 323, 1971, 201–210 |
| Hypersingular operator in weak form | A. W. Maue, Z. Phys. 126, 1949, 601–618 |
| Hypersingular finite part on curved elements | M. Guiggiani, G. Krishnasamy, T. J. Rudolphi and F. J. Rizzo, J. Appl. Mech. 59, 1992, 604–614 |
| Galerkin integrals on touching triangle pairs | S. A. Sauter and C. Schwab, *Boundary Element Methods*, Springer 2011, §5.2 |
| Hierarchical matrices, admissibility, cluster trees | W. Hackbusch, Computing 62, 1999, 89–108; M. Bebendorf, *Hierarchical Matrices*, Springer 2008 |
| Adaptive cross approximation | M. Bebendorf, Numer. Math. 86, 2000, 565–589; M. Bebendorf and S. Rjasanow, Computing 70, 2003, 1–24 |
| Hierarchical LU | Bebendorf 2008, ch. 2 |
| GMRES | Y. Saad and M. H. Schultz, SIAM J. Sci. Stat. Comput. 7(3), 1986, 856–869 |
| Deflated restarts | R. B. Morgan, SIAM J. Sci. Comput. 24(1), 2002, 20–37 |
| Recycling between frequencies | M. L. Parks, E. de Sturler, G. Mackey, D. D. Johnson and S. Maiti, SIAM J. Sci. Comput. 28(5), 2006, 1651–1674 |
| Rigid planes by image sources | Pierce 1989, §5.1 |
| Point source over a locally reacting plane | C. F. Chien and W. W. Soroka, J. Sound Vib. 43(1), 1975, 9–20; K. Attenborough, S. I. Hayek and J. M. Lawther, J. Acoust. Soc. Am. 68(5), 1980, 1493–1501 |
| Porous-material impedance and wavenumber | Y. Miki, J. Acoust. Soc. Jpn. (E) 11(1), 1990, 19–24 |
| Bodies of revolution | Wu 2000, ch. 3 (to confirm against the module: it integrates the ring kernels numerically, without elliptic integrals) |
| Elements per wavelength | S. Marburg, J. Comput. Acoust. 10(1), 2002, 25–51 |

A row whose source cannot be found or does not give the method as coded is a reason to stop and
find a source that does, or leave the module out.

### 4.2 Constants

The reference chose almost all of its numerical parameters by measuring its own solver on its
own models (time and memory against the change in the result). AGENTS.md asks that a parameter
come from theory or a cited source, so none is taken across. The table lists the ones that
matter and where FieldCraft's value comes from; each is settled in the pull request that adds
its module:

| Parameter, and its value in the reference | Origin there | FieldCraft's |
|---|---|---|
| Burton–Miller coupling \(\alpha = 0.3\,i/k\) | measured for accuracy on flat panels and GMRES speed | a published factor: \(1/k\) in magnitude at high frequency and constant at low (S. Amini, Applicable Analysis 35, 1990, 75–92), or another of those compared by W. Kreuzer, Eng. Anal. Bound. Elem. 167, 2024, 105883 (arXiv:2405.10722); the sign derived for our conventions |
| Plain equation below \(k = 0.8\pi/r\) of the equal-volume sphere | a bound below the first irregular frequency | derive: the first Dirichlet eigenvalue of the sphere is \(k r = \pi\), and the sphere has the lowest of all shapes of its volume (Faber–Krahn), so any \(k r < \pi\) is safe; state the margin as a margin |
| Admissibility \(\eta = 4\), block tolerance \(10^{-3}\), GMRES residual \(10^{-4}\), restart and deflation sizes, hierarchical-LU tolerance 0.1 from 15,000 unknowns | measured cost against accuracy | accuracy parameters become step options with a stated effect on the result; each default comes from theory or a cited source (an error bound that ties the block tolerance and the residual to the quadrature accuracy; the admissibility parameter and restart length from the hierarchical-matrix and GMRES literature of §4.1), and the oracle cases validate the defaults, they do not set them |
| Far-field rule at three diameters; subdivision by \(k \cdot\) diameter | measured against refined quadrature | replaced by an error estimate with a stated bound, which speaker-bem's "rules by need" already is |
| DP1 nodes at \(\beta = 1/6\); DP2 nodes shrunk by 0.6 | Gauss points; a choice | the zeros of the Legendre polynomials, which S. Marburg and S. Schneider, J. Comput. Acoust. 11(3), 2003, 363–386, find best for discontinuous elements; speaker-bem's own positions are not kept unless that paper gives them |
| Eight elements per wavelength | convention | Marburg 2002, with the error it implies reported by a mesh check |
| Miki bulk modulus made lossless below \(f/\sigma \approx 8 \times 10^{-4}\) | keeps the model passive | restrict the model to the range Miki states and refuse outside it, unless a published correction is found and read (speaker-bem names D. Dragna and P. Blanc-Benon, Acta Acust. united Ac. 100, 2014; not yet confirmed) |
| Air: \(\rho\), \(c\), \(\mu\), \(\gamma\), Pr | literals | from the model's fluid material, never literals |

## 5. Verification (theory, experiment, benchmarks; never another solver)

Each case is our own model built from the published description, in `tests/oracle/`, frozen as a
fixture once within tolerance (docs/verification.md). Geometry is analytic or a committed
SolidCraft recipe.

| Case | Reference | Checks |
|---|---|---|
| Pulsating sphere, exterior | \(p(r) = \rho c v \, \frac{ika}{1+ika} \, \frac{a}{r} e^{-ik(r-a)}\) (Pierce 1989, §4.1) | surface and field pressure, magnitude and phase; convergence order with mesh size |
| Oscillating sphere | dipole solution (Pierce 1989, §4.2) | the same; far-field pattern \(\cos\theta\) |
| Pulsating sphere at and near \(ka = \pi, 2\pi\) | the same closed form | the plain equation fails, CHIEF and Burton–Miller do not |
| Interior sphere | \(p(r) = i\rho c\, v\, j_0(kr)/j_0'(ka)\); compliance limit \(C = V/\rho c^2\) | pressure below and between resonances |
| Rigid sphere in a plane wave | series solution (P. M. Morse and K. U. Ingard, *Theoretical Acoustics*, McGraw-Hill 1968, §8.2) | scattered surface pressure for \(ka\) = 1, 3, 6 |
| Rigid sphere in a plane wave, measured | F. M. Wiener, J. Acoust. Soc. Am. 19(3), 1947, 444–451 | surface pressure against angle (experiment) |
| Circular piston in a rigid plane | radiation impedance \(1 - J_1(2ka)/ka + i H_1(2ka)/ka\) and the on-axis pressure (Pierce 1989, §5.4, §5.7) | reflecting plane; impedance and directivity |
| Rigid duct with flows at both ends | \(Z = -i(\rho c/A)\begin{bmatrix}\cot kL & \csc kL\\ \csc kL & \cot kL\end{bmatrix}\) | interior equation, below the duct's first cross mode and away from the poles of \(\cot kL\) |
| Rectangular cavity | modal series (Morse and Ingard 1968, §9.4) | interior pressure near modes |
| Tube closed by a locally reacting end | plane-wave reflection coefficient | impedance boundary |
| Box above a rigid plane against the doubled box | the image identity | reflecting plane |
| Two domains joined on a matching and on a non-matching surface | the single-domain solution | interface continuity, power balance |
| Benchmark duct, 3.4 m, absorbing end | European Acoustics Association benchmark platform (M. Hornikx, M. Kaltenbacher and S. Marburg, Acta Acust. united Ac. 101(4), 2015, 811–820): \(\lvert p\rvert = \rho c \lvert v\rvert\) at every frequency | impedance boundary; behaviour at the cross modes |
| Benchmark cat's eye and radiatterer | the same platform; published reference solutions | irregular frequencies on a body that is not a sphere; cavities and edges |

Invariants checked on every case: reciprocity of the transfer between two surface patches,
passivity (no negative resistance) and linear scaling. On exterior cases, the power leaving the
surface equals the power through a far sphere. On interior cases of one isolated domain in a
lossless fluid, the power entering at the moving surfaces equals the power absorbed at the
impedance surfaces, which is zero for rigid walls; a lossy fluid or an interface to another
domain adds its own term to the balance, and the check then includes it or is not applied. From phase 4, when the compressed solver exists, every case is also
solved by it and agrees with the dense solver within the block tolerance.

Cheap cases run in the trunk gate; convergence studies and sweeps are `heavy`. Each module's
unit tests use the same closed forms, taken from the cited text; no expected value comes from
speaker-bem.

## 6. Proposal

### 6.1 Crate and layers

`fieldcraft-bem`, L2, beside `solver`, `fcm`, `fv`, `explicit` and `lbm`. It depends on
`fieldcraft-model` (the resolved view), `fieldcraft-parallel` and `num-complex`. Dense complex LU
and Householder QR live in it unless `fieldcraft-solver` wants them, in which case they move to
where both can reach them. `xtask/src/layers.rs` and the wasm crate list gain the crate.

Input: triangles with their geometry-face tags, the fluid, per-face boundary data, a list of
frequencies. Output per frequency: complex pressure per unknown, the solver's report (unknowns,
compression, products, residual, whether a cap stopped it), and evaluators for field points and
the far-field pattern.

### 6.2 Model (L0)

- **Fluid.** A material's density, which the model has, and its speed of sound, which is new;
  an optional loss as a complex speed of sound.
- **Acoustic domain.** A name, exterior or interior, the fluid, and the surface that bounds it: a
  set of triangle faces (3-node, and 6-node from phase 5), which may be the free faces of a solid
  mesh or a shell mesh. The check refuses an open or inconsistently oriented surface and reports
  elements per wavelength at the step's highest frequency.
- **Boundary conditions on face sets.** Rigid (the default); normal velocity (complex amplitude,
  uniform or along a direction, for a rigid body's motion); surface impedance or admittance
  (phase 3); an incident plane wave or point source for scattering.
- **Reflecting planes** of a domain (phase 3): up to three, mutually perpendicular.
- **Interfaces** between two domains on a shared surface (phase 3).
- **Procedure** `acoustic_bem`: the frequency sweep (reusing the harmonic step's spacing and
  caps), the equation for exterior domains (plain, CHIEF, Burton–Miller; default Burton–Miller),
  dense or compressed (default by size), accuracy options.
- **Output requests.** Field points, lines and planes; far-field directions.

### 6.3 Commands

Our own dotted ids; each with its parameter documentation, a JSON `run` and tests.

| Command | Does |
|---|---|
| `model.acoustic_domain.add`, `.edit`, `.remove`, `.check` | define and check a domain |
| `bc.acoustic.velocity`, `bc.acoustic.impedance`, `bc.acoustic.plane` | boundary data on face sets; a reflecting plane |
| `load.acoustic.plane_wave`, `load.acoustic.point_source` | incident fields |
| `step.acoustic.add` | the `acoustic_bem` step |
| `solve.acoustic` | solve the step, with progress and stop |
| `results.acoustic.field` | pressure, level and particle velocity at points, on a line or a plane |
| `results.acoustic.far_field` | pattern over directions; directivity index |
| `results.acoustic.power`, `results.acoustic.impedance` | radiated power; radiation impedance of a face set |

Surface pressure is a nodal or face result like any other and is drawn by the existing contour
display (magnitude, level in dB, phase, the real part animated over a period).

### 6.4 File format, UI, documentation

The `.fc` format gains the domain, the boundary conditions and the step (docs/formats). The
ribbon gains an Acoustics group from the catalogue; panels follow the commands. A manual page
(`docs/manual/acoustics/boundary-elements.md`) states the method, its limits (thin bodies and
open shells are refused in this RFC; interior resonances are physical and unbounded without
loss; flat triangles approximate curved surfaces to first order), and the verification.
`docs/solvers/literature.md` gains a part for boundary elements with the sources of §4.

## 7. Plan

Each phase is one or more pull requests; every commit builds and passes its tests.

0. **This RFC and §2.** The maintainer's agreement to §2.1; the licence commit in speaker-bem;
   the comparisons removed there; a ROADMAP row (a new milestone, or under M19's acoustics).
1. **Dense solver.** Dense complex LU and QR; flat triangles with one pressure each; exterior and
   interior; CHIEF and Burton–Miller; field evaluation. Crate, layers, wasm; the spheres as the
   crate's own tests against the closed forms (an oracle case needs the commands of phase 2).
2. **Model, step, commands, format, results.** `docs/features.md` regenerated; far-field
   pattern, power and impedance; hostile-input tests; the spheres, the duct, the cavity and the
   scattering cases in the oracle.
3. **Boundaries.** Impedance surfaces, reflecting planes, interfaces between domains; the
   piston in a rigid plane, the lined tube, the box above a plane and the benchmark duct in the
   oracle.
4. **Compressed solver.** Hierarchical matrices, cross approximation, GMRES with deflation and
   recycling, hierarchical-LU preconditioning; scalar kernels in a fixed order; heavy tests of
   size and time.
5. **Higher order.** Discontinuous linear and quadratic pressure, curved triangles, continuous
   Galerkin, bodies of revolution.
6. **UI, sample, manual.** A radiating-body sample (`--sample`), the ribbon group and panels.
7. **Later, each with its own proposal.** Radiation from a vibrating structure (surface velocity
   from a harmonic step of M16 as the boundary condition, then full coupling with M19's
   structure–acoustic work); thin bodies and open shells; a GPU backend.

## 8. Rules that apply (from AGENTS.md)

- No panics, `Result` everywhere, caps on every iteration and size, a regression test with every
  crash fix.
- No code copied, adapted or ported from another app; permissively licensed code read for
  reference only.
- Theory from public papers and textbooks, cited in the module and in the literature page; no
  constant without an origin.
- Verified against theory, experiment and published benchmarks; no other solver is run to
  produce a reference, speaker-bem included. Values openly published in a benchmark report or
  paper may be cited, as docs/verification.md allows, without running the program that made
  them; no closed-source product is run, read or cited as a reference.
- Everything is a command; programmatic calls open no dialogs.
- Bit-for-bit determinism on every platform and thread count.
- SI inside; conversions only through the units module.
- Rust only; builds for wasm; permissive dependencies only.
- Test geometry is our own.

## 9. Open questions

1. §2.1: is writing from the papers with speaker-bem read for reference, on the terms stated,
   acceptable?
2. Milestone: a new one (acoustic radiation and scattering), or part of M19?
3. Does the bounding surface of a domain come from shell elements of the model, from the free
   faces of a solid mesh, or from either? The proposal is either.
4. Should accuracy defaults (block tolerance, GMRES residual) be fixed for the whole project or
   scale with a single "accuracy" option of the step?
5. Determinism of the compressed solver across thread counts needs block-ordered assembly and a
   fixed sample stream; if it costs more than a few per cent, is a stated tolerance acceptable
   there, as for the GPU backends? The proposal is bit identity, with no exception.
