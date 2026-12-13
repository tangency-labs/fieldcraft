# ADR 0001: Libraries and licences

Status: accepted (2026-10-13)

## Context

FieldCraft is MIT OR Apache-2.0. Everything it links must allow that, and the meshing and solver
algorithms, where the obvious open-source implementations are GPL-family, must come from papers.

## Decision

**Geometry: SolidCraft**, as git dependencies pinned by commit (`solidcraft-kernel`,
`solidcraft-geom`, `solidcraft-doc`, `solidcraft-io`; MIT OR Apache-2.0, built on the Apache-2.0
truck crates until v0.30 and on solidcore, an Apache-2.0 Rust port of NVIDIA's SMLib, from
v0.40, with its `solidcore-record` geometry records from the copy SolidCraft vendors). SolidCraft
is the primary geometry source: FieldCraft opens SolidCraft designs and
meshes from SolidCraft's tessellation, and reads face-tagged meshes SolidCraft exports. Other CAD
exchange files (STEP, which SolidCraft's kernel already reads) can be added as secondary inputs
through the same crate. Only `fieldcraft-geometry` may depend on SolidCraft (exceptions: the UI
kit below, and the 3D mouse input exception further down, accepted on #1143).

**Desktop UI: SolidCraft's UI kit** (`solidcraft-ui-kit` and the `solidcraft-theme` token contract
it draws from; same pinned commit, MIT OR Apache-2.0 from 615a4adc1f on, see below).
*Decided 2026-11-10 (owner):* the desktop UI
draws its windows, confirmations, menus, form rows, fields and buttons with the kit instead of
FieldCraft's adapted copies of SolidCraft's widgets, so the two apps share one implementation and
FieldCraft follows SolidCraft's egui line. FieldCraft installs its own tokens (its teal accent on
SolidCraft's chrome) and keeps what is its own: the viewport, mesh, element, results and setup
colours. `fieldcraft-ui-egui` is the only crate that may use them (`cargo xtask layers`); it uses
nothing else of SolidCraft's. The kit builds for `wasm32-unknown-unknown`, so the browser app keeps
the same UI. craft-ui (storytold/craft-libs), used before for tabs, icon buttons and widget states,
is no longer a dependency. *Updated 2026-11-29 (owner approval, #1164):* `fieldcraft-ui-egui` may
also use `solidcraft-panel-layout` (MIT OR Apache-2.0, same pinned commit) for workspace panel
layout and persistence alongside `solidcraft-ui-kit::panel_runtime`. *Updated 2026-12-13 (owner
approval, #1476):* `fieldcraft-ui-egui` may also use `solidcraft-viewport` (MIT OR Apache-2.0, same
pinned commit) for the workspace grid's rules (`solidcraft_viewport::grid`): inside SolidCraft,
FieldCraft's viewport draws SolidCraft's grid at the view the two apps share, and one set of rules
keeps the two grids the same grid. FieldCraft draws it with its own renderer.

**SolidCraft's UI code is MIT OR Apache-2.0; its brand artwork is used by written permission.**
From SolidCraft 615a4adc1f (2026-11-26) on, `solidcraft-ui-kit`, `solidcraft-theme` and
`solidcraft-icon-svg` are dual-licensed MIT OR Apache-2.0 like the rest of the workspace, so they
need no permission and no `deny.toml` exception. The SolidCraft Brand and Interface Licence now
covers only the SolidCraft name, logo, app icon, brand kit and the icon artwork (the SVG masters)
shipped in `solidcraft-look`; `solidcraft-look`'s code is MIT OR Apache-2.0, and its licence
expression names the brand and font parts (`(MIT OR Apache-2.0) AND LicenseRef-SolidCraft-Brand AND
OFL-1.1`). The permission for that artwork: *requested 2026-11-10* by FieldCraft's owner (GitHub
`jyviko`) for FieldCraft to link and distribute `solidcraft-look`, and *approved* by SolidCraft's
maintainer bherbruck in https://github.com/tangency-labs/fieldcraft/pull/872. FieldCraft does not
ship the brand artwork, name or logo without it. `deny.toml` accepts the brand licence for
`solidcraft-look` only (a `LicenseRef-SolidCraft-Brand` clarification and exception), never in its
global allow list; any other crate under that licence needs its own recorded permission before
FieldCraft depends on it. FieldCraft does not use `solidcraft-look` yet: whether it draws
SolidCraft's icons and themes or its own is still the owner's decision.

*Three icon masters derived from SolidCraft's brand artwork (2026-12-09).* FieldCraft's
`assets/icons/mesh.hex.sweep.svg`, `mesh.hex.revolve.svg` and `mesh.hex.loft.svg` are SolidCraft's
`sweep`, `revolve` and `loft` masters (`solidcraft-look`, SolidCraft Brand and Interface Licence) with a
hex mesh drawn over their faces, made for FieldCraft's icon library at the owner's direction. The #872
permission covers SolidCraft's masters as they are shipped in `solidcraft-look`; it does not name
modified copies. FieldCraft's owner decided on 2026-12-09 to ship these three under the #872
permission; their ATTRIBUTION rows name the SolidCraft masters they come from and that licence.

**Embedding: SolidCraft's `craft-embed` crate — accepted.** *Decided 2026-12-11 by the FieldCraft
maintainer (jyviko) on https://github.com/tangency-labs/fieldcraft/issues/1476 (RFC 0005):* one
Craft app runs live inside another's window as its own process, the guest drawing into GPU
textures both processes open (docs/embedding-protocol.md in SolidCraft). `craft-embed` is MIT OR
Apache-2.0 like the rest of the SolidCraft workspace, so it needs no `deny.toml` exception. The
desktop app (`apps/fieldcraft`) runs FieldCraft as a guest with it, and `fieldcraft-ui-egui` shows
SolidCraft in a panel with it; no other crate may use it (`cargo xtask layers`). While the protocol
is being built it is pinned to one commit of SolidCraft's `embed` branch, so both apps speak the
same protocol version, and it moves to a release tag once that branch has merged.

**3D mouse input: SolidCraft's shared 3D mouse crate, through the UI kit — accepted.** *Status:
proposed 2026-11-26; decided by the FieldCraft maintainer (jyviko) on
https://github.com/tangency-labs/fieldcraft/issues/1143: FieldCraft takes SolidCraft's device code
for the device side and keeps its own motion and camera code, and rather than depending on
`solidcraft-space-mouse` directly, both apps use it from a shared spot. SolidCraft shares it from
v0.51.2 on (tangency-labs/solidcraft#23231): the crate is re-exported by the UI kit as
`solidcraft_ui_kit::space_mouse`.* The SpaceMouse device layer (`crates/spacemouse-hid`) reads HID
report descriptors, decodes input reports, names the measured devices' buttons and applies a
per-device axis calibration with it. The crate is MIT OR Apache-2.0 (the SolidCraft workspace
licence), has no dependencies of its own, no I/O, no `unsafe`, and builds for wasm32. Written by
SolidCraft from the USB HID 1.11 specification and the HID Usage Tables. Why a dependency rather
than our own parser: it is the same, already-measured reading of 3Dconnexion's and homemade
devices that SolidCraft ships, and FieldCraft would otherwise grow a second, divergent HID
descriptor parser and calibration. Depending on a crate is not porting code: nothing is copied.
The exception is narrow:
- Only `fieldcraft-spacemouse-hid` may depend on `solidcraft-ui-kit` besides the UI crate, and
  only for `space_mouse`; it may not depend on `solidcraft-space-mouse` directly, nor on any other
  SolidCraft crate (`cargo xtask layers`, `SOLIDCRAFT_SPACE_MOUSE`). The crates above reach its
  calibration and button types through `fieldcraft-spacemouse-hid`'s re-exports.
- It comes at the same tag as every other SolidCraft crate (the "SolidCraft pin",
  docs/architecture.md), so there is one copy of it, the one SolidCraft draws with.
- `deny.toml` needs no change: the git source is already allowed and the kit's licence is
  permissive.
- FieldCraft's own reader thread, hot-plug, read-only open, fixed-format fallback (Windows and
  macOS give the reader no descriptor), motion filter and camera stay its own (ADR 0002).

**Meshing: our own**, implemented from published papers (`docs/meshing/literature.md`).
Robust predicates follow Shewchuk's adaptive-precision arithmetic (the paper; his reference
`predicates.c` is public domain). A permissive crate may be adopted instead after review; record
it here. *Decided 2026-10-13:* our own implementation, `fieldcraft_mesh::predicates`, written from
Shewchuk 1997, Devillers–Teillaud 2011 and Attene 2020 (no `unsafe`, deterministic, wasm-safe, a
validated coordinate domain instead of Shewchuk's overflow/underflow caveat, and indirect
predicates that `robust` lacks). `robust` (georust, MIT OR Apache-2.0) and `num-bigint` /
`num-rational` / `num-traits` (MIT OR Apache-2.0) are dev-dependencies only: differential test
oracles, never linked into FieldCraft.

**Linear algebra: our own.** *Decided 2026-10-13 (implicit solver task):* `fieldcraft-solver`
has its own sparse symmetric storage, nested-dissection ordering (George 1973, by coordinate
bisection), up-looking sparse Cholesky (Davis 2006, elimination trees per Liu 1990) and
shift-invert block Lanczos with full reorthogonalization (Ericsson–Ruhe 1980, Grimes–Lewis–Simon
1994) on a Householder + implicit-QR dense eigensolver (Golub–Van Loan). `faer` (MIT) was the
alternative and is faster on large problems, but it selects SIMD kernels by CPU feature at run
time (AVX2, AVX-512, NEON), which changes floating-point reduction order between machines and
breaks the bit-for-bit determinism rule; it is also a large dependency tree for the browser
build. Our code is sequential with a fixed operation order, `unsafe`-free and wasm-safe, and its
factor size is known (and capped) before any value is computed. Cost if this is wrong: large
models (beyond a few hundred thousand equations) factor slower than they could; the remedy is a
supernodal factorization of our own, or `faer` behind the same `Factor` interface with a stated
tolerance instead of bit-identity, as the GPU exception already does. *Updated 2026-10-13 (CPU
parallelism task):* the factorization is now our own supernodal left-looking Cholesky (Liu–Ng–Peyton
1993 fundamental supernodes on a postordered elimination tree, Ng–Peyton 1993, Rothberg–Gupta
1994), multithreaded with a fixed operation order (below). Its rounding differs from the old
up-looking factor in the last digits; every oracle fixture stays within its band.

**Complex scalars: `num-complex`** (MIT OR Apache-2.0). *Decided 2026-11-22 (RFC 0001 phase 1, #881):*
the sparse matrix and the LDLᵀ factor are generic over a scalar trait, implemented for `f64` and
`num_complex::Complex64`, for the complex-symmetric systems of a harmonic response (K − ω²M + iωC):
every step transposes and never conjugates. `num-complex` is pure Rust with no `unsafe`, builds for
wasm, and adds no reduction order of its own (sums stay in the fixed order of the f64 kernels).
Rejected: a hand-written complex type (a second arithmetic to verify for no gain) and `faer` (see
above).

**Threads: rayon** (MIT OR Apache-2.0), in `fieldcraft-parallel` only (an L0 crate with no
workspace dependencies; *decided 2026-10-13*). The solvers keep the bit-for-bit rule on any
number of threads by construction: work is cut into blocks whose sizes are constants of the
algorithm, never derived from the thread count; each floating-point value is computed by one task
in an order fixed by the input; results come back in block order and every sum over blocks or
elements (nodal forces, assembly, wall forces, energies) runs on one thread in the order the
sequential algorithm used. No float atomics, no `reduce` whose tree depends on work stealing:
rayon decides only when a block runs. `std::thread::scope` was the alternative and needs no
dependency, but it spawns threads per parallel region; the explicit solver enters several regions
per time increment (10⁵–10⁷ increments), so a persistent pool is needed, and writing our own would
re-implement rayon's. rayon was already in the shipped dependency tree (THIRD-PARTY-LICENSES.txt
unchanged). In the browser build (`wasm32`) the crate does not depend on rayon and runs the same
blocks one after another, with the same results. The thread count is a session and `solve.*`
parameter (`threads`, 1–256) whose default is `FIELDCRAFT_THREADS` or the available cores. Cost if
this is wrong: rayon's pool is a process-wide resource and nested pools add latency; replacing it
touches only `fieldcraft-parallel`.

**Machine memory: sysinfo** (MIT), in `fieldcraft-engine` only, desktop and CLI builds (not the
browser), with only its `system` feature, for the physical memory (*decided 2026-10-21, #650*). It
bounds how far a fluid solve's memory caps may be raised: half the physical memory, or on Linux
half the root cgroup's limit when that is lower (a container's). std has no such query; the
alternatives were our own per-platform code (`/proc/meminfo` on Linux is plain Rust, but macOS and
Windows need `sysctl` and `GlobalMemoryStatusEx` through FFI, which `unsafe_code = "forbid"`
rules out) or a crate built on C code. Cost if this is wrong: the bound is a little off on some
platform, and the remedy stays inside `fieldcraft_engine::machine`.

**Installed fonts: fontdb** (MIT), in `fieldcraft-ui-egui` only, desktop builds (not the
browser), without its `fontconfig` and `memmap` features (*decided 2026-11-25, #991*). A character none of the
interface's faces has (a file, folder or body named in Japanese, Korean or Chinese) is drawn with
an installed font that has it: the fonts are listed once on a thread, and an egui font provider
answers each missing character (`crates/ui-egui/src/fonts.rs`, adapted from SolidCraft's). Shipping
a CJK face costs several megabytes per script; eframe's `system_fonts` feature
(`egui_system_font_provider`) does the same through the systems' own fallback but adds seven
crates, and fontdb adds two (`fontdb`, `tinyvec`; ttf-parser and slotmap were already in the
tree). Without fontconfig it reads the font folders, not fontconfig's settings. The characters a
face has are read with skrifa, egui's own font reader (already in the tree), so a face is offered
only for what egui will find in it. Cost if this
is wrong: such text depends on the machine's fonts, and the remedy stays inside `fonts.rs`.

**Compression: ruzstd** (MIT), in `fieldcraft-io` only: the zstd codec of the results store (`crates/io/src/zarr/codec.rs`).
Pure Rust, builds for the browser, already in the tree through solidcraft-io. Its encoder implements one level
(Fastest, about zstd level 1); the decoder reads every level. Its `hash` feature (twox-hash, MIT) is always on,
so every frame carries its content checksum whatever else the build enables.

**Allowed:** MIT, BSD-2/3, Apache-2.0, ISC, Zlib, Unicode, MPL-2.0 (as an unmodified dependency),
CC0 and public domain.

**Rejected — never read, copy or link:**

| Project | Licence | Would have offered |
|---|---|---|
| TetGen | AGPL-3.0 | constrained Delaunay tetrahedralization |
| CGAL | GPL-3.0 / LGPL-3.0 | Delaunay, mesh generation |
| Gmsh | GPL-2.0+ | tet and hex meshing |
| Netgen | LGPL-2.1 | tet meshing |
| CalculiX | GPL-2.0 | implicit solver, Abaqus-like input |
| Code_Aster | GPL-3.0 | implicit solver |
| OpenRadioss | AGPL-3.0 | explicit solver |
| Elmer | GPL-2.0 / LGPL-2.1 | multiphysics solver |
| FreeFEM, Salome | LGPL | FE libraries, pre-processing |
| Palabos, OpenLB, waLBerla, lbmpy, VirtualFluids, TCLB | AGPL / GPL | lattice Boltzmann (implement from the papers) |
| OpenFOAM, SU2, 4C, DualSPHysics, preCICE | GPL / LGPL | CFD, FSI coupling, SPH |
| FluidX3D | non-commercial only | GPU lattice Boltzmann |
| LULESH | no licence | explicit hydrodynamics proxy |
| OpenCASCADE | LGPL-2.1 | B-rep kernel |
| Attene's CDT, Indirect_Predicates, VolumeMesher | GPL / LGPL | robust CDT, indirect predicates (implement from the papers) |
| TetWild (original), Evocube, robustPolycube, ultimaille, invertible-maps | GPL-3.0 / AGPL-3.0 | tet meshing, polycube, injective maps |
| libHexEx, libHexHex, QGP3D, MC3D, CoMISo, Graphite | GPL | integer-grid-map hex extraction, quantization |
| Shewchuk's Triangle | non-commercial only | 2D meshing |
| geogram `third_party/tetgen`, `third_party/triangle` and their wrappers | AGPL / non-commercial | (the rest of geogram is BSD-3 and readable) |
| libigl `copyleft/` modules | GPL | (libigl core is MPL-2.0 and readable) |
| OpenVolumeMesh, CGoGN | believed LGPL, unverified | treat as forbidden until checked |

deal.II is now dual-licensed Apache-2.0 (with LLVM exception) or LGPL, so it is readable under its Apache-2.0 option. Readable solver references (re-implement from the papers): STLBM (MIT), XLB, lettuce, pylbm, Laghos, MFEM, IBAMR, the Kratos core, MUI, FEBio, SPHinXsys, SPlisHSPlasH, fenris; full table in `docs/solvers/literature.md`.

**Repositories without a licence are all rights reserved: never read them** (for example Gao
2019's octree hex code, LoopyCuts). Readable references for the meshing work (re-implement from
the paper, note anything adapted in ATTRIBUTION.md): Shewchuk's `predicates.c` (public domain),
`georust/robust` (Apache-2.0), geogram (BSD-3, exclusions above), fTetWild (MPL-2.0), CinoLib,
Gen-Adapt-Ref, HexaLab, robust_hex_dominant_meshing (MIT), quartet (ISC). The full table with
sources is in `docs/meshing/literature.md`.

**Test geometry** follows the same rule as test data: nothing produced with a commercial CAD or
CAE product. That excludes ABC (Onshape), MAMBO (files from commercial translators) and the HexMe
models that come from ABC, GrabCAD or Siemens NX; HexMe's Gmsh-made models are allowed (CC-BY-4.0).
Thingi10K is not used either (owner decision 2026-10-13: authoring tools unrecorded). **The test
corpus is our own:** parts built with SolidCraft (scripts or designs authored in SolidCraft,
committed as their recipes so the geometry is regenerated, not stored) and analytic shapes.
Recipes are SolidCraft command scripts run through `solidcraft-engine` and `solidcraft-engine-app` (same pinned commit), a
dependency of `fieldcraft-geometry` only behind its non-default `scripts` feature, which the test
tooling (`fieldcraft-testkit`) enables; the shipped library opens designs without it.

**Commercial products** (Abaqus, Nastran, LS-DYNA, LS-PrePost, HyperMesh, ANSA, Femap, Patran,
ANSYS) are never run or scripted, and their input files, text and figures are never copied. Deck
formats come from the vendors' public reference manuals, described in our own words with our own
examples. Published numerical results (benchmark and verification manuals) may serve as cited
reference values for our own models of the same problems (owner decision 2026-10-13;
docs/verification.md).

## Consequences

- The tet and hex meshers are significant original work; the literature survey decides the
  order and the methods.
- SolidCraft and FieldCraft move together: bumping the pinned commit bumps `solidcore-record` (from
  SolidCraft's repository) and the repeated `[patch.crates-io]` entries in the same commit. The
  pin is a SolidCraft release tag's commit or, when FieldCraft needs a change not yet released, a
  commit on SolidCraft's main branch (owner exception 2026-11-27, bare commit until the next tag),
  and a scheduled check opens designs saved by SolidCraft's latest release, so a release that
  saves a design format the pin can't read is caught before users meet it
  (docs/architecture.md, "SolidCraft pin").
