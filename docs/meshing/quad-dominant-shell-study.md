# Quad-dominant shell meshing: which published method, and how FieldCraft gets there

Study, 2026-12-05. It answers the maintainer's question on quad shell meshing:

> Meshing with quad elements is preferred over plain triangles. There are lots of algorithms out
> there demonstrating amazing meshes with almost perfect jacobians. I'd like to find the best
> algorithm published and try to implement it.

The brief adds that a few triangles may fill awkward gaps, as some algorithms do, but quads come
first wherever they can.

> **Follow-up 2026-12-06 (§10):** user-selectable options, Instant Field-Aligned Meshes and
> QuadriFlow read in full, which methods run on a GPU, every all-quad and quad-dominant method
> reviewed, and a revised PR plan.

This study builds on the shell survey [shell-quad-literature.md](shell-quad-literature.md)
(2026-10-13; entries `S…` and plan `P…` below refer to it) and on `literature.md` §B7. It doesn't
repeat them. It adds what they lacked: full readings of Blossom-Quad, Delquad's results and the
square-cell packing papers; the 2025–2026 papers; matching theory and licences; and a check of the
survey's plan against the code as it now stands (`mesh.shell` from #1326/#1351, `quad::curved`
from #1350, the all-quad `mesh.shell` of open PR #1382).

## The answer in short

No single published algorithm is "the best" for FieldCraft's job. The graphics methods that show
near-perfect quads (QuadWild, integer-grid maps, the 2026 odeco-field meshers) remesh a closed
triangle mesh. They don't keep prescribed boundary nodes shared with neighbouring faces and bodies.
They depend on mixed-integer or quantization solvers that are mostly GPL, and their own papers
report failures on CAD models (§3). The best published evidence for **CAD B-rep faces with
conforming edges** comes from one line of work in four papers by the same group (UCLouvain/Liège).
FieldCraft can build each piece from the papers alone:

1. **Points placed for right triangles, aligned with a cross field.** Frontal-Delaunay insertion
   measured in the L∞ norm of the local cross (Remacle et al. 2013, "Delquad"). Pairs of these
   triangles are near-squares.
2. **Optimal recombination.** A minimum-cost matching of the triangle graph (Remacle et al. 2012,
   "Blossom-Quad"), set up here as *maximum-cardinality, minimum-cost* (§5.2). That is exactly
   "quads wherever possible, a triangle only where none can be formed". A greedy matching can't
   promise this.
3. **Topological cleanup that never lowers quality** (Reberol, Georgiadis, Remacle 2021, §6), then
   smoothing that maximises the worst corner Jacobian.
4. **Mapped meshes on the faces that admit them** (TFI already exists).

The published numbers (§4): with the same Blossom recombination, Delquad points give mean quad
quality 0.90 against 0.77 for ordinary frontal points, with 81% against 71% of interior vertices
regular, and 100% quads. On a 114-face mechanical part they give mean 0.95 with 91% regular
vertices. A greedy pairing of equilateral triangles leaves 22% of the elements as triangles. The
all-quad version of the pipeline (with a split and cleanup) is the most robust result published on
CAD models: every one of 114 MAMBO models valid, mean SICN 0.98.

This **agrees with the survey's plan P** and changes it in four places:

- **Optimal matching moves from "optional upgrade" to required** for quad-dominant output. The
  survey kept greedy matching because Reberol 2021 uses greedy matching plus a split. That
  argument holds only when every element is split afterwards. Quad-dominant output has no split,
  and the matching alone decides how many triangles are left.
- **Parity becomes a local rule.** Every curve gets an even number of segments (Blossom-Quad §4.2,
  extended here to curves between corners). This replaces the survey's global T-join (P2 step 2).
- **It fits the code as built.** `mesh.shell` makes equilateral triangles by isotropic remeshing,
  which are the worst input for recombination. The right-triangle mesher belongs in the face's
  conformal flattening that `quad::curved` (#1350) already computes. The LSCM chart is close to
  the conformal parametrization that Delquad's §2 assumes.
- **Quad-dominant comes first, all-quad second.** All-quad output becomes quad-dominant plus a
  repair, with today's split method (#1382) as the guaranteed fallback.

The implementation steps are in §6, and the questions for the maintainer in §9.

---

## 1. What "almost perfect Jacobians" means for a shell quad

For a bilinear quad the Jacobian determinant at a corner is |a × b|, where a and b are the two
edges leaving that corner. Two standard measures follow from it. The **scaled Jacobian** of a
corner is |a × b| / (|a||b|) = sin(corner angle) (Knupp 2001, S10.1). The **Jacobian ratio** is the
smallest corner determinant over the largest, and it measures taper. A "perfect Jacobian" quad
therefore has four right angles and parallel opposite sides, a rectangle. For a shell quad on a
curved surface there is a third property: the four nodes are not coplanar, which is **warp**
(Robinson 1987, S10.2). MITC4 shells tolerate moderate warp. #1086 ties a warped quad4 to its
mean plane.

The papers measure quality in several ways. The comparisons below use them as follows:

| Measure | Definition | Perfect | Used by |
|---|---|---|---|
| η | max(1 − (2/π)·max_k \|π/2 − α_k\|, 0) | 1 | Blossom-Quad, Delquad |
| SICN | signed inverse condition number of the corner Jacobians | 1 | Reberol 2021 |
| Min scaled Jacobian | min_k sin α_k with orientation sign | 1 | FieldCraft `quality`, #1382 |
| d4 | % of interior vertices with exactly 4 quads | 100% | Blossom-Quad, Delquad |
| τ (efficiency) | exp of mean size misfit of edges against h | 100% | Blossom-Quad, Delquad |
| Skew | mean deviation from 90° | 0° | the 2026 odeco paper |

η = 0.90 means the worst corner of the element is 9° from a right angle. Mean η and mean SICN
reward many good elements. A finite element analysis is limited by its **worst** element, so
§7 sets gates on the worst values as well as targets on the means.

**Gap found in the code:** `fieldcraft_mesh::quality` has no warp measure for quad shells. `Metric` lists scaled Jacobian, Jacobian ratio, shape, angles, skew and aspect ratio; the
Jacobian ratio covers taper only indirectly. Step 0 of §6 adds warp.

## 2. Where FieldCraft stands (2026-12-05)

- **`mesh.shell` (tri3).** Incremental isotropic remeshing of the welded, face-tagged tessellation
  (Botsch–Kobbelt 2004, `crates/mesh/src/shell/mod.rs`). It conforms across faces, bodies,
  T-junctions and imprinted edges by construction. Its triangles are near-equilateral, with
  valence pushed toward 6.
- **`quad::curved` (#1350, merged).** All-quad meshes of one curved face on prescribed boundary
  nodes. The face is flattened by an LSCM map (an exact check refuses folded maps), meshed in the
  plane by TFI or by the free mesher, lifted onto the exact surface, and every corner is checked
  exactly against the surface normal.
- **`quad::free` (planar).** A CDT at half the boundary resolution, then greedy Lee–Lo
  recombination, then a Catmull–Clark split of every element. It is all-quad by construction. Its
  own docs anticipate swapping in Blossom-Quad's matching.
- **#1382 (open): `mesh.shell "kind": "quad4"`.** The tri3 remesher runs at 2h, greedy
  recombination pairs triangles within each face, every element is split, and the result is
  smoothed. On Scordelis–Lo it already beats tri3 at equal size (−0.8% against −5.4% at size 2).
  Its stated limits: the worst corner on the cup junction is 169°, and the smallest Scordelis–Lo
  corners are 40–53°.

Three causes of those imperfect quads are measured in the literature:

1. **Equilateral input.** Two equilateral triangles make a 60°/120° rhombus. The "right" pairing
   of an equilateral mesh doesn't exist, so the quads have corners near 120° whatever the matching
   does. Remacle 2013 §7 measured this: the same recombination gives mean η 0.77 on frontal
   (equilateral) points and 0.90 on Delquad (right-triangle) points.
2. **Greedy matching.** Best-first pairing leaves isolated triangles. On an equilateral mesh it
   left 240 triangles beside 836 quads, 22% of the elements (Blossom-Quad §3, Fig. 1). Shimada's
   square-packed points still left 11–17% triangles under greedy pairing (§4.2). An optimal
   matching leaves none when a perfect matching exists.
3. **The split.** Every triangle becomes three quads around a valence-3 centre, and some coarse
   vertices end up at valence 6. The split also halves the size, which lowers τ: 85.5% → 79.1% in
   Blossom-Quad Fig. 2. Reberol 2021 needs a whole cleanup stage (§6 of that paper) to remove what
   the split introduces.

Quad-dominant output removes cause 3 by construction. Causes 1 and 2 are what the recommended
method fixes.

## 3. The families, judged against FieldCraft's constraints

These constraints aren't negotiable (AGENTS.md):

- **(a) Prescribed boundary nodes.** Faces, bodies, T-junctions and imprints must share nodes.
- **(b) Deterministic** on every platform.
- **(c) Bounded.** Errors, never panics.
- **(d) Exact validity decisions.**
- **(e) Built from papers.** No GPL code is read, and no commercial tool is run.
- **(f) Works on SolidCraft B-rep faces** (and tagged tessellations).

| Family | Best published quality | (a) shared nodes | Robustness evidence on CAD | Licence of known code | Fit |
|---|---|---|---|---|---|
| Direct paving (S1) | Best boundary rows | yes | front collisions are the known failure; no recent robustness data | CUBIT, closed | **no**: the failure mode is structural |
| Q-Morph / QMCF (S2.1, S2.6) | paving-like rows | yes | many special cases; QMCF from abstracts only | none public | later, as an alternative point placement only |
| Square-cell packing (Shimada 1998, Viswanath 2000; §4.2) | well-shaped, directional; 11–17% triangles with greedy pairing | yes (vertices, then edges, then faces) | 2D examples only; dynamic simulation of 50–100 iterations | none public | **reference**: same idea as Delquad, slower, with no bound on the relaxation |
| **Delquad + Blossom (S5.1, §4.1)** | mean η 0.85–0.95, d4 81–91%, 100% quads | yes: the boundary is fixed and the Delaunay kernel is constrained | 114-face part, car hood, aircraft | Gmsh GPL, **paper only** | **build**: point placement and matching |
| **Reberol 2021 pipeline (S5.4)** | min SICN 0.44–0.53, mean 0.96–0.98, irregular 0.27–0.74% | yes | 114/114 MAMBO valid, 988/1000 ABC | Gmsh GPL, **paper only** | **build**: cleanup; its all-quad split is our fallback |
| Global parametrization / IGM (S7.3–S7.7, QuadWild S7.10) | near-structured, very few singularities | no: remeshes whole triangle meshes; per-face prescribed nodes not supported | QuadWild < 0.5% failures on Thingi10K | QuadWild, libQEx, CoMISo GPL | **no**: wrong input contract and licences |
| Odeco-field quad meshing, 2026 (§4.6) | mean skew 3.05° against 5.07° for IPV | no: triangle-mesh input, multi-patch conformity not discussed | 1 failure in 9 MAMBO models; "not fully robust" (authors) | code promised, licence unknown | **watch** |
| Rectangular surface parametrization, 2025 (§4.6) | integrable rectangular fields, low distortion | no (same contract as IGM) | not established for CAD | not found | **watch** |
| Instant Meshes, QuadriFlow (S7.8, S7.9) | fast field-aligned quad-dominant meshes | no | graphics models | BSD (readable) | reference for field smoothing only |
| Guaranteed-angle theory (Bishop 2010, Q-TRAN 2010; §4.5) | every new angle in [60°, 120°] (Bishop) | polygons only | theory | none | **reference**: a bound to quote, not a mesher |
| Learned cross fields (S4.5, CrossGen 2025) | aligned fields on point clouds | n/a | n/a | n/a | **ignore**: not explainable and not deterministic across platforms |

Why the graphics results can't simply be taken over. Their quality comes from **global integer
layouts**: every edge count in the mesh is solved together, which a mesh with prescribed nodes on
shared CAD edges forbids. Each face must close on the node counts its neighbours gave it. Reberol
§8 names this limit: irregular vertices fixed by the curve counts can't be removed within one
face. Within that limit, the Delquad–Blossom–cleanup line gets closest to the graphics quality: 91%
regular interior vertices on the mechanical part, and 0.27–0.74% irregular vertices after
Reberol's cleanup. That is what "almost perfect Jacobians" looks like on real CAD.

## 4. Papers read for this study (survey format)

Read depth as in the survey: *full* means the text was read here (text extracted from the
authors' preprint PDF). DOIs were checked against Crossref on 2026-12-05.

### 4.1 Remacle, Lambrechts, Seny, Marchandise, Johnen, Geuzaine 2012, Blossom-Quad. **Verdict: BUILD ON (upgraded from "reference").**
- **Citation.** *Blossom-Quad: a non-uniform quadrilateral mesh generator using a minimum-cost
  perfect-matching algorithm.* IJNME 89(9):1102–1119, 2012. DOI
  [10.1002/nme.3279](https://doi.org/10.1002/nme.3279). *Read:* full (preprint,
  gmsh.info/doc/preprints/gmsh_quad_preprint.pdf; numbers are the preprint's).
- **Method.**
  - The graph's vertices are the triangles and its edges the interior mesh edges. Each edge costs
    c = 1 − η of the quad the merge would make (eq. 4). An alternative cost (eq. 7) rewards edges
    lying along the bisector of a cross field: such an edge is a diagonal of an aligned quad.
  - Minimum-cost perfect matching by Edmonds' blossom algorithm (Cook–Rohe's Blossom IV code).
  - Parity (§4.2): a planar triangulation has n_t = 2(n_v − 1) − n_bv triangles, so n_t is even
    exactly when the boundary node count is even. A sufficient local condition is that every
    model edge has an odd number of interior nodes.
  - Existence (§5): Tutte's theorem gives triangulations with no perfect matching (Fig. 6). The
    paper says every cubic graph has one; Petersen's theorem guarantees it for bridgeless
    cubic graphs. Finite element triangulations are nearly cubic. "Extra edges"
    with cost 1000 join triangles at consecutive boundary edges. Matched extra edges are repaired
    by an edge swap or by duplicating a boundary vertex (§5.3).
  - Cleanup (§6): smoothing, quad-vertex merge, doublet collapse.
- **Results (Table I, planar, medial-axis size field).** The greedy method of Borouchaki and Frey
  with a split gives ηw 0.30, η̄ 0.73, d4 91%. Blossom at h: 0.32 / 0.77 / 72%, τ 85.6%. Blossom at
  2h plus split: 0.39 / 0.85 / 94%, τ 82.3%. Blossom at 4h plus two splits: 0.31 / 0.87 / 98%,
  τ 75.4%. A bone model of 11 NURBS faces: 10,134 quads in 26 s, all 11 matchings plus
  optimization under 10 s, η̄ 0.733, one element at η 0.01.
- **What it shows for us.** (1) Matching optimality alone lifts worst and mean quality over greedy
  pairing. (2) With **equilateral** input, Blossom at h gives poor topology (d4 72%); the authors
  themselves point to aligned point placement as the fix (§9, Fig. 19). That is Delquad. (3) The
  parity rule is local and needs no global optimization.
- **Not to copy.** Vertex duplication (§5.3.2) adds a boundary vertex, which would break
  conformity with the neighbouring face. FieldCraft must not use it (§5.3).
- **Code.** Gmsh (GPL): forbidden. Blossom IV and Blossom V are research and non-commercial
  licences (Blossom V's README forbids redistribution): never read or linked. See §5.4.

### 4.2 Shimada, Liao, Itoh 1998; Viswanath, Shimada, Itoh 2000: packing of square and rectangular cells. **Verdict: reference.**
- **Citations.** K. Shimada, J.-H. Liao, T. Itoh, *Quadrilateral meshing with directionality
  control through the packing of square cells*, Proc. 7th International Meshing Roundtable, 1998
  (no DOI; author copy at people.eecs.berkeley.edu/~jrs/meshpapers/ShimadaLiaoItoh.pdf).
  N. Viswanath, K. Shimada, T. Itoh, *Quadrilateral meshing with anisotropy and directionality
  control via close packing of rectangular cells*, Proc. 9th IMR, 2000 (no DOI; author copy at
  andrew.cmu.edu/user/shimada/papers/00-imr-viswanath.pdf). *Read:* full (1998); method and
  figures (2000).
- **Method.** Given a node spacing field and a direction field, square cells are packed by a
  physically based simulation: proximity forces, a point mass, viscous damping, and cells added
  or removed by local population density. Vertices are packed first, then edges, then faces, so
  boundary cells are fixed before interior cells move. Cell centres are Delaunay-triangulated
  (anisotropic Delaunay in 2000). Triangle pairs are merged greedily by an alignment score (mean
  of |u·v| over the four sides, eq. 5–6), and the result is split with 4-quad and 3-quad
  templates for all-quad output.
- **Results (Table 1, 1998).** Quad-dominant meshes: 167 quads with 25 triangles, 401/48, 134/27
  and 180/28, so 11–17% triangles. A further 100 iterations took 2.5–11.6 s on a 180 MHz
  workstation, and "approximately 50 to 100 iterations are sufficient". The authors' stated
  limitation is computational cost.
- **Use.** The same insight as Delquad: place points as the Voronoi cells of the *quad* mesh, not
  of a triangle mesh. Delquad does it in one frontal pass with a Delaunay kernel and no
  relaxation loop, which is cheaper and easier to bound. The leftover-triangle counts are direct
  evidence that greedy pairing caps quad-dominance even on ideal points.

### 4.3 Remacle et al. 2013, Delquad: results read in full. Survey entry S5.1 stands; numbers added.
- The car hood (Fig. 17): frontal points + Blossom (FB): N = 1726, η̄ 0.77, ηw 0.37, τ 86%, d4
  71%. Delquad + Blossom (DB): N = 1527, η̄ 0.90, ηw 0.37, τ 93%, d4 81%. Adding Lp-CVT smoothing
  (DLB): 0.91 / 0.43 / 94% / 83%. The authors note DB is "already a very good mesh" without the
  costly CVT.
- The Lewis test case (Table I): Delquad + Blossom ηw 0.25, η̄ 0.85, d4 87%, τ 88%, **100% quads**.
  Borouchaki–Frey: 0.23 / 0.63 / 91%, 97% quads. Tchon–Camarero: 0.53 / 0.89, 84% quads.
- The mechanical part, 114 faces: 66,998 quads in 40 s including the cross fields and conformal
  reparametrization. τ 97%, d4 91%, η̄ 0.95, ηw 0.1. Planar and cylindrical faces came out
  structured without any special handling.
- The worst element (ηw 0.1–0.37) stays low in every Delquad result, and it sits where fronts
  meet. This is why the cleanup and the worst-element smoothing of §6 steps 5–6 are part of the
  method, not extras.

### 4.4 Optimal matching: theory and implementation sources. **Verdict: BUILD ON (implement from the papers).**
- J. Edmonds, *Paths, trees, and flowers*, Canad. J. Math. 17:449–467, 1965, DOI
  [10.4153/CJM-1965-045-4](https://doi.org/10.4153/CJM-1965-045-4), the blossom algorithm.
  J. Edmonds, *Maximum matching and a polyhedron with 0,1-vertices*, J. Res. NBS 69B:125–130,
  1965, DOI [10.6028/jres.069B.013](https://doi.org/10.6028/jres.069B.013), the weighted version
  and its linear-programming duality.
- Z. Galil, *Efficient algorithms for finding maximum matching in graphs*, ACM Comput. Surv.
  18(1):23–38, 1986, DOI [10.1145/6462.6502](https://doi.org/10.1145/6462.6502), the survey to
  implement from (it describes the primal–dual weighted algorithm and its O(n³)
  implementations). H. N. Gabow, *An efficient
  implementation of Edmonds' algorithm for maximum matching on graphs*, JACM 23(2):221–234, 1976,
  DOI [10.1145/321941.321942](https://doi.org/10.1145/321941.321942).
- V. Kolmogorov, *Blossom V: a new implementation of a minimum cost perfect matching algorithm*,
  Math. Prog. Comp. 1(1):43–67, 2009, DOI
  [10.1007/s12532-009-0002-8](https://doi.org/10.1007/s12532-009-0002-8). *Paper only*, for its
  speed-ups (greedy initialization, multiple trees, priority queues). The code is non-commercial:
  never read.
- Readable code (licences from crates.io metadata, 2026-12-05): `rustworkx-core` 0.18.1,
  Apache-2.0, has `max_weight_matching`. `mwmatching` 0.1.1 and `blossom` 0.4.0 are MIT but
  unmaintained (2018, 2020). These are general graph libraries, not CAE or meshing code, so
  reading them is allowed. §5.4 explains why FieldCraft should still write its own.

### 4.5 Bishop 2010; Ebeida et al. 2010 (Q-TRAN): angle guarantees. **Verdict: reference.**
- C. J. Bishop, *Optimal angle bounds for quadrilateral meshes*, DCG 44(2):308–329, 2010, DOI
  [10.1007/s00454-010-9268-x](https://doi.org/10.1007/s00454-010-9268-x). Any simple n-gon has a
  mesh of O(n) quads with every new angle in [60°, 120°], built in linear time (abstract read).
  This is the theoretical floor for an all-quad mesh of a polygon. A production mesher aims much
  closer to 90°, but the bound explains why a polygon's own sharp corners can't always be fixed.
- M. S. Ebeida, K. Karamete, E. Mestreau, S. Dey, *Q-TRAN: a new approach to transform
  triangular meshes into quadrilateral meshes locally*, Proc. 19th IMR, pp. 23–34, 2010, DOI
  [10.1007/978-3-642-15414-0_2](https://doi.org/10.1007/978-3-642-15414-0_2). A local all-quad
  conversion that keeps the input vertices, with provable angle bounds (metadata and secondary
  sources only; bounds not verified).

### 4.6 The 2025–2026 papers. **Verdict: watch.**
- M. Couplet, A. Chemin, D. Bommes, E. Chien, *Surface quadrilateral meshing from integrable odeco
  fields*, CGF (SGP 2026), DOI [10.1111/cgf.70492](https://doi.org/10.1111/cgf.70492); arXiv
  2604.03889. *Read:* abstract and part of the text.
  - Method: integrable orthogonal frame fields as odeco tensors, optimized by L-BFGS, then an
    integer-grid map, a motorcycle complex and quantization (Heistermann et al. 2023), and QEx
    extraction. The input is a triangle mesh with feature curves.
  - Results: mean skew 3.05° against 5.07° for Integrable PolyVector fields on 9 MAMBO models,
    with 1 failure against 4, at about 2.2 times IPV's run time.
  - Limits: "not fully robust"; CAD corners can give configurations that can't be meshed.
  - Code: promised; licence unknown.
- M. Couplet, A. Chemin, J.-F. Remacle, *Size-controlled quadrilateral meshing using integrable
  odeco fields*, CAD 190:103974, 2026, DOI
  [10.1016/j.cad.2025.103974](https://doi.org/10.1016/j.cad.2025.103974). The planar version,
  with greedy quantization (abstract only).
- E. Corman, K. Crane, *Rectangular surface parameterization*, ACM TOG 44(4), 2025, DOI
  [10.1145/3731176](https://doi.org/10.1145/3731176). Integrable rectangular fields with low
  distortion (abstract only).
- M. Couplet, M. Reberol, J.-F. Remacle, *Generation of high-order coarse quad meshes on CAD
  models via integer linear programming*, AIAA AVIATION 2021, DOI
  [10.2514/6.2021-2991](https://doi.org/10.2514/6.2021-2991). Simplifies a fine CAD quad mesh into
  a coarse layout by an ILP (abstract only).
- **Why watch, not build.** These are the "near-perfect" meshes that prompted the question.
  Their skew is excellent, but their input contract (a closed triangle mesh, global
  quantization) conflicts with prescribed shared nodes. Their robustness on CAD is still below
  the Reberol pipeline's 100% on MAMBO, and their code is unreleased or GPL-adjacent. Re-check
  them when code and CAD-scale robustness numbers are published. If they mature, the place to use
  them would be per-face **point placement** inside the pipeline of §5. The matching, parity,
  cleanup and validity layers would stay.

### 4.7 Correction for `literature.md` and the survey
H. Borouchaki, P. J. Frey, *Adaptive triangular–quadrilateral mesh generation*, IJNME
**41(5)**:915–934, 1998, DOI
[10.1002/(SICI)1097-0207(19980315)41:5<915::AID-NME318>3.0.CO;2-Y](https://doi.org/10.1002/(SICI)1097-0207(19980315)41:5%3C915::AID-NME318%3E3.0.CO;2-Y)
(Crossref). The Blossom-Quad preprint's reference list gives 45(5). Cite 41(5).

## 5. The recommendation, specified

### 5.1 Pipeline (per shell model)

1. **Curves.** `mesh.shell`'s remesher divides the curves (the chains of B-rep edges between
   corners, shared by every face, body and junction on them) as today. Then a **parity pass**
   (§5.3) makes each curve's segment count even.
2. **Per face**, on those prescribed boundary nodes:
   - **Mapped** where the face has four corners and opposite curves have equal counts: TFI in
     the flattening (exists in `quad::curved`).
   - **Free** otherwise:
     1. **Chart.** The LSCM flattening that `quad::curved` already computes and checks exactly.
        **When the chart refuses the face** (it wraps around, such as a whole tube between two
        closed rims, or its flattening fails the exact check):
        - First the face is cut along a **seam**: the shortest chain of its mesh edges between two
          of its loops (for a tube, from rim to rim). The seam becomes a curve inside the face,
          with an even segment count (§5.3). Its nodes are new and belong to this face alone, so
          no neighbour changes. Each piece is then charted and meshed as below.
        - If no seam is found, or a piece is refused too, the face is paired on the remesher's own
          triangles (as §6 step 2 does). That is the matching of §5.2 with convexity and quality
          judged about the surface normal, as #1382 already does, so it needs no chart.
        - The reply lists every face that needed a seam or option B, and why.
     2. **Cross field.** Boundary-aligned, two Laplace solves for (cos 4θ, sin 4θ) in the chart
        (Delquad §3). Because the chart is nearly conformal, a cross in the chart maps to a cross
        on the surface: a conformal map's Jacobian is a scaled rotation. On developable faces
        (planes, cylinders, cones) this is exact. On doubly curved faces the chart's Laplacian
        ignores the surface connection, so the field stays smooth but is not parallel on the
        surface. Upgrade to Knöppel's connection Laplacian on the face triangulation (S4.1) if
        alignment measurably suffers there.
     3. **Point placement.** Frontal-Delaunay in the chart, with the size scaled by the chart's
        local factor (exists: `quad::curved` scales the size field). Front lengths and the ideal
        new point are measured in the **L∞ norm of the local cross** (Delquad §4–5), and the
        target spacing is h, not 2h. The Delaunay kernel stays the exact Euclidean in-circle
        (`quad::cdt`); only the placement uses floating point.
     4. **Recombination.** Maximum-cardinality, minimum-cost matching (§5.2).
     5. **Lift** (exists), then **cleanup** and **smoothing** (§6 steps 5–6), then the **exact
        corner check** against the surface normal (exists).
3. **All-quad mode.** The same pipeline. If any face is left with a triangle, local repair is
   tried (§5.3). If that fails, the model falls back to today's split method (#1382), which is
   guaranteed, and the reply says which faces needed it.

### 5.2 The matching, precisely

For each face, let G be the graph whose vertices are the face's triangles. An edge e joins two
triangles sharing an interior mesh edge when their union is a quad q_e that passes two tests:

- **Strictly convex in the chart**, decided by exact `orient2d`, as `quad::free` does now.
- **Above a quality floor**: min corner scaled Jacobian about the surface normal ≥ s_min.

Curve edges never join two triangles, so quads never straddle a B-rep edge (as in #1382).

Each candidate e gets an integer badness c_e = round(C·(1 − η(q_e))) ∈ [0, C], with C = 1000. η
is measured on the lifted 3D corners. Once a cross field exists, an alignment term (Blossom-Quad
eq. 7) breaks ties.

The goal is lexicographic: **(1) as many quads as possible, then (2) the least total badness, then
(3) any forced triangles where they do least harm.** A maximum-weight matching delivers this with

  w_e = K − D·c_e + b_i + b_j, with D = B·n_t + 1 and K = D·C·⌊n_t/2⌋ + B·n_t + 1,

where b_i ∈ [0, B] is a small integer bonus for matching triangle i. A triangle touching a curve gets a
larger bonus, so forced triangles end up inside the face, away from the edges that carry loads,
supports and set boundaries.

Why the order is strict. A matching of m edges weighs m·K − D·Σc + Σb, with 0 ≤ Σc ≤ C·m,
m ≤ ⌊n_t/2⌋ and 0 ≤ Σb ≤ B·n_t.
- **Cardinality first.** One more quad adds K, more than the badness and bonus terms can take
  away (D·C·⌊n_t/2⌋ + B·n_t).
- **Badness second.** With as many quads, one unit less badness adds D, more than any change of
  bonus (B·n_t).
- **Why the badness is scaled.** Without the factor D, a bonus could outweigh a badness
  difference. Take two candidate edges of badness 101 and 100, and a bonus of 2 on a triangle of
  the first. Both give one quad, and the worse one would win.

With B = 1 the weights stay below 2⁵⁵ for n_t up to about 8·10⁶ triangles per face. That fits
i64 with room for the doubled dual variables of the primal–dual algorithm.

**Consequences:**

- When the floor-passing pairs admit a perfect matching, the result is **all-quad with no split**.
- Otherwise the number of triangles left is the minimum possible for this triangulation and this
  floor (Tutte–Berge). The brief's rule, "a triangle only if necessary", becomes a property of
  the result, not a heuristic.
- s_min trades triangles against bad quads: a triangle is left wherever the only possible quad
  would be worse than the floor.

### 5.3 Parity, and what to do with a triangle that is left

- **Parity rule.** A face's triangle count has the parity of its boundary node count (Euler: for a
  face with h holes, n_t = 2n_v − n_b − 2 + 2h). If every curve has an even number of segments,
  every face loop (a sum of curves) is even, and so is every face's triangle count. This holds
  for free edges, T-junctions (each face sums its own curves) and imprinted curves.
  - The pass after remeshing splits the longest segment of each odd curve (or collapses its
    shortest, whichever keeps sizes closer to h), then repairs the triangles around it locally
    with the remesher's existing checked operations.
  - Cost: at most one segment of size change per curve. This replaces the global minimum T-join
    of survey P2 step 2. Keep the T-join in reserve for very short curves, where one segment
    matters.
  - `size::loop_divisions` stays the single-loop rule for the planar meshers.
- **Repair of a forced triangle in all-quad mode.** Flip interior edges around the triangle and
  re-match that patch, in a bounded number of tries (Blossom-Quad §5.3.1's edge swap). Never
  duplicate a boundary vertex (§4.1).
- **Fallback.** The guaranteed split method, for the whole model, reported in the reply. A
  per-face split would need the neighbouring faces' boundary midpoints, so the fallback works on
  the whole model.

### 5.4 Writing the matching ourselves versus taking a crate

**Recommendation: write it**, as `fieldcraft-mesh::matching`, about 600 lines, from Galil 1986
with Kolmogorov's greedy initialization. The reasons:

- **Determinism.** Integer weights, vertices and edges processed in index order, no hash maps.
- **AGENTS.md's panic and limit rules.** Explicit work caps and `Result` errors.
- **wasm.** Pure Rust with no dependencies.

`rustworkx-core` (Apache-2.0) may be read as a reference and used as a cross-check in tests if the
maintainer prefers. Using it as a dependency needs an ADR row and an audit of its determinism and
panics.

The tests prove optimality against brute-force enumeration on every graph of up to about 12
vertices from a seeded generator, and on Blossom-Quad's Tutte example (Fig. 6). The weighted
algorithm is O(n³) in the worst case. Planar, nearly cubic graphs with a greedy warm start behave
far better, but **this must be measured** (§9). A face above the triangle cap is matched greedily,
and the reply says so. Greedy pairing is maximal, not maximum: it can leave triangles that a
perfect matching would pair (taking the middle pair of a path of four triangles blocks the two
outer ones). So the guarantees of §5.2 (the fewest triangles, a perfect matching found when one
exists) and the zero-triangle targets of §7 hold only for faces matched optimally. Capped faces
are reported and left out of those targets.

## 6. Implementation in FieldCraft: steps, each one PR-sized and measured

Every step lands with its tests and moves a number in the §7 table. Layering: all of it is L1
`mesh`, with the command in L6 `engine`.

0. **Measure first.**
   - Add warp (Robinson 1987) and taper to `quality` for quad shells.
   - The `mesh.shell` reply reports quads and triangles, min, mean and percentile corner angles,
     scaled Jacobian, warp, d4 and τ, as #1353 asks.
   - Record the baseline of #1382's split method on the shell corpus. The corpus needs surface
     bodies of our own: the cup, the Scordelis–Lo roof, a pressure-vessel midsurface,
     `perforated-plate` and `thin-wall-enclosure` as midsurfaces, all SolidCraft recipes.
1. **`matching` module** (§5.2, §5.4). Use it in `quad::free` (planar) and in #1382's
   recombination; the split stays. Expected effect (Blossom-Quad Table I): fewer leftover
   triangles before the split, so fewer valence-3 centres and a better worst quad.
2. **Parity pass and `quad_dominant`.** The parity pass in the shell remesher (§5.3) and the
   `mesh.shell` quad-dominant mode (#1353): the tri3 mesh at h, then matching with no split.
   This is the first quad-dominant output. With equilateral input the quality is that of
   Blossom at h: η̄ about 0.77, d4 about 72%.
3. **Per-face right-triangle meshes.** Run `quad::curved` per face on the curve nodes and
   replace its free path with the cross field (§5.1 step 2.2), L∞ frontal placement at h, and
   matching. This is the quality step: published η̄ 0.85–0.95 and d4 81–91%. Mapped faces keep
   TFI.
4. **All-quad by matching.** Local repair, with the split fallback for the whole model (§5.3).
   `"quad4"` then means quad-dominant plus repair, and the split is used only when needed.
5. **Cleanup.** Doublet collapse and quad-vertex merge (Blossom-Quad §6, after Daniels, Silva,
   Cohen 2009, DOI [10.1111/j.1467-8659.2009.01520.x](https://doi.org/10.1111/j.1467-8659.2009.01520.x)),
   Canann 1998 (S9.2), and Reberol's disk quadrangulations (S9.3). Each operation is kept only if
   the worst quality around it doesn't drop, and the passes are bounded.
6. **Worst-element smoothing.** Nodes move in the chart and the objective is evaluated on the
   surface: maximise the minimum corner scaled Jacobian, with untangling (S9.6; `literature.md`
   B7.4). This targets ηw, which stays at 0.1–0.37 in every Delquad result.
7. **Later.**
   - Submapping of near-four-sided faces (S8.2).
   - Optional "washer" rows around holes (one boundary-aligned layer first), a common analyst
     request, which the boundary-aligned cross field partly gives already.
   - The 2026 field methods as an alternative placement, if §4.6's conditions are met.

Steps 0–2 need no new geometry. Step 3 reuses #1350's chart, lift and exact check unchanged. Each
step's cost is bounded, and each can be judged on its own numbers.

## 7. Verification (docs/verification.md: theory, standards, fixtures)

- **Theory.**
  - Matching optimality against brute force; Tutte barriers; lexicographic weights (one more quad
    always wins).
  - The parity identity n_t ≡ n_b (mod 2) on random faces with holes.
  - Conformity: every curve's nodes are identical in all its faces, and every interior mesh edge
    is shared by exactly two elements.
  - Euler characteristic per face; every node on its surface to the chordal tolerance;
    determinism (two runs bit-identical; Linux and Windows on CI).
  - Hostile parameters never panic (`Session::limits` with small caps).
- **Mesh quality on our own corpus.** The table from survey P4, plus these rows for quad-dominant
  output (proposed; to be fixed after the step-0 baseline):

| Measure | Gate | Target |
|---|---|---|
| Triangle share (quad-dominant) | — | ≤ 1% of elements; 0 on faces where a perfect matching exists |
| Triangles touching a curve | — | 0 where an interior placement exists (bonus b) |
| Worst corner | 20°–160° except at CAD corners sharper than 20° | 45°–135° on ≥ 99% of quads |
| Mean η | — | ≥ 0.90 (Delquad car hood 0.90; mechanical part 0.95) |
| d4 (interior vertices) | — | ≥ 85% before cleanup, ≥ 95% after |
| Warp | ≤ 30° | ≤ 10° |

- **Shell benchmarks, free meshes, against published references (S12).** Scordelis–Lo roof,
  pinched cylinder and pinched hemisphere (MacNeal and Harder 1985; Belytschko et al. 1985), each
  built in SolidCraft from the published description and meshed by `mesh.shell` quad-dominant at
  4–5 sizes. Accept when the result converges to the reference within the stated tolerance, and
  the quad-dominant error is no worse than #1382's all-quad error at equal node count. Freeze the
  values as fixtures. Mixed meshes also need a patch test with a MITC4/MITC3 mixture, because the
  few triangles sit beside quads.
- **Never** compared to another mesher's output, and no commercial tool is run (AGENTS.md).

## 8. Compliance record for this study

- **Read:**
  - Papers and author preprints: Blossom-Quad, Delquad, Shimada 1998, Viswanath 2000 (full or
    method); the odeco papers, Bishop, Q-TRAN and Corman–Crane (abstracts).
  - Crossref and doi.org metadata, and crates.io licence metadata.
  - FieldCraft's own code and PRs.
- **Not read:** any source code. In particular not Gmsh (GPL), Blossom IV/V (non-commercial
  licences), QuadWild, libQEx, CoMISo (GPL), or any commercial product.
- **Datasets.** The MAMBO and ABC numbers are cited as published evidence only. Our tests use
  SolidCraft recipes and analytic shapes.
- **Commercial products.** Shimada and Itoh's paper and some patents found in the search mention
  industrial shell meshing. Nothing from any product was used, and no patent text informs the
  method. The method above comes from the cited papers. Before implementing, check for patents
  on the specific combination (matching with a triangle penalty), as for any method.

## 9. Open questions for the maintainer

1. **Command shape.** #1353 proposes `"shape": "tri" | "quad_dominant" | "quad"`. #1382
   implements `"kind": "tri3" | "quad4"`. Suggestion: keep #1382's `kind` and add
   `"kind": "quad4_dominant"`, or a boolean `"allow_triangles"` beside `"quad4"`. One spelling,
   settled before step 2.
2. **The quality floor s_min.** A floor of 0.5 (corners between 30° and 150°) is a proposal. The
   step-0 baseline should set it: a higher floor gives better quads and more triangles.
3. **Matching: our own or `rustworkx-core`.** §5.4 recommends our own.
4. **Parity changes counts.** Curve counts may differ by one segment from today's tri3 mesh at the
   same size. Should tri3 apply the parity pass too, so that tri3 and quad meshes of one model
   share their curve nodes?
5. **Coordination with #1382.** Recommend landing #1382 as it is (the guaranteed all-quad path
   and the fallback of §5.3), then steps 0–1 as follow-ups by its author or by whoever claims
   #1353.

## 10. Follow-up (2026-12-06): options, Instant Meshes, GPU, and the other all-quad and quad-dominant methods

The maintainer replied to §9 on #1353 with three points:
- Offer **a few methods** and let the user choose by how much work they will do on the mesh afterwards.
- Find out **which methods run on a GPU**.
- He likes **Instant Field-Aligned Meshes**.

This section answers all three. It adds two full readings (Instant Meshes and QuadriFlow) and reviews every all-quad and quad-dominant method against FieldCraft's constraints (§3). The result is a menu of options built on one shared core.

### 10.1 Jakob, Tarini, Panozzo, Sorkine-Hornung 2015, Instant field-aligned meshes. **Verdict: BUILD ON (its two field steps, from the paper), as a user option.**
- **Citation.** ACM TOG 34(6), 2015. DOI [10.1145/2816795.2818078](https://doi.org/10.1145/2816795.2818078).
  *Read:* full (the authors' PDF, igl.ethz.ch/projects/instant-meshes/).
- **Method.** The input is a graph: a triangle mesh, a point cloud or a range scan. Two fields are smoothed by local operations only.
  1. **Orientation field.** A 4-RoSy cross per vertex. The smoothness energy can be intrinsic or **extrinsic**. The extrinsic version compares crosses in 3D without parallel transport, and it "naturally snaps" edges to sharp features and aligns them with shape features "important especially for mechanical models".
  2. **Position field.** A local lattice offset per vertex, smoothed up to integer translations. The integer lattice points become the output vertices.
  3. **Solver.** Nonlinear Gauss–Seidel on a multiresolution hierarchy: about log₂|V| levels, built by greedily collapsing neighbouring vertices, with six iterations per level from coarse to fine. Initialization is random.
  4. **Extraction.** Clusters of input vertices are collapsed into output vertices by a greedy graph walk.
- **Output.** A quad-dominant mesh. Each *position singularity* gives a triangle, a pentagon or a T-junction. One Catmull–Clark step makes it pure quad, and each such singularity becomes a valence-3/valence-5 pair. In the paper's own figure 1, the quad result is optimized at quarter resolution and then subdivided.
- **Performance.** Less than a second for hundreds of thousands of faces. A 13-million-vertex scan took 67.2 s for the quad mesh on a 12-core 2.7 GHz Xeon. Time grows linearly with size; the parallel version is sub-linear.
- **Parallelism and GPU.** The authors' implementation is **CPU**: C++ with Intel TBB. A greedy graph colouring (5–8 colours) lets each colour's vertices be updated in parallel. It "works well in single precision". **The paper reports no GPU implementation.** The QuadriFlow authors report implementing Instant Meshes' field steps in CUDA (§10.2).
- **Limits (from the paper).**
  - "One major limitation": more singularities than global parametrization methods.
  - Extraction "can sometimes produce non-manifold output in tricky situations". If manifold output is required, offending edges are dropped, "producing similar artifacts" (holes).
  - Boundaries are **soft**: the implementation adds edge-brush constraints so that boundary edges "follow the input", with an interpolation weight. It does not keep prescribed nodes.
  - Results are not deterministic: random initialization, and a lock-free concurrent union-find in the extraction.
- **Code.** `wjakob/instant-meshes`, BSD-3 with an enhancements clause. It is a meshing application, so under AGENTS.md ("no code from another CAE, meshing or simulation app is copied, adapted or ported, whatever its licence") FieldCraft implements **from the paper only**. The 100-line Python script in the supplement is code too, and is not used.
- **How FieldCraft would use it (§10.5, option D).** Use the two field steps; don't use its extraction.
  - **Fields.** Smooth both fields over the welded `mesh.shell` triangle mesh of the whole shell, across faces and bodies. Curves are **hard** constraints *inside* a curve: the cross aligns with the curve tangent, and one lattice axis lies on the curve.
  - **Corners are free.** Where two curves meet at an angle that isn't a multiple of 90° (say 60°), one cross can't follow both tangents. So a corner vertex (where curves meet or end) has no constraint, and its cross is whatever smoothing gives. A corner like that becomes a singularity of the field next to it. The curves' nodes don't move, because the constraints only steer the field.
  - **Points, one set per face.** The lattice points are taken triangle by triangle on the welded mesh:
    - Each triangle gives the integer points of its own lattice that lie inside it. Its three vertices' lattices are first brought into one frame by the orientation field's matching rotation and integer translation.
    - A triangle whose three lattices don't agree up to that rotation and translation contains a position singularity (Instant Meshes' triangle, pentagon or T-junction). It gives no points.
    - Points of one face are merged when they are closer than h/4, to the one from the lower-numbered triangle.
    - Points closer than h/2 to the face's boundary are dropped, because the boundary nodes are prescribed.

    So every face has one defined point set, and a singularity leaves a gap that the CDT fills with larger triangles.
  - **Our own connectivity.** Connectivity comes from our exact CDT in the face chart plus the matching (§5.2) on the shared curve nodes. That keeps every guarantee of §5: conformity, exact validity, the parity rule and the fallback. Those guarantees depend only on the CDT of a point set with the prescribed boundary nodes, not on where the points came from, so they hold in faces with singularities too. What a singularity costs is quality near it.
  - **What it adds over Delquad.** The flow continues across tangent face boundaries such as fillets and blends, because the field is computed over the whole shell, not face by face.
  - **Determinism.**
    - A deterministic start (the curve-aligned field from the coarsest level) replaces the random initialization.
    - A fixed vertex order and a fixed colouring are used, and each colour phase runs through `fieldcraft-parallel`. Within a phase no two updated vertices are neighbours, so the result doesn't depend on thread count.
    - The operations are rotations by multiples of 90°, dot products and square roots. Those are exact IEEE operations with no libm transcendental functions, so the result is bit-identical across platforms.
    - The hierarchy collapse is done in a sorted, index-tie-broken order.

### 10.2 Huang, Zhou, Nießner, Shewchuk, Guibas 2018, QuadriFlow. **Verdict: reference (later upgrade for option D).**
- **Citation.** CGF 37(5):147–160, 2018. DOI [10.1111/cgf.13498](https://doi.org/10.1111/cgf.13498). *Read:* full
  (stanford.edu/~jingweih/papers/quadriflow/).
- **Method.** Instant Meshes' orientation and position fields, plus a **global** step that removes every position singularity: an integer program approximated as a minimum-cost network flow (§3.3). Greedy edge contractions and a local SAT solver then remove inverted triangles.
- **Results.**
  - It always produces a manifold quad mesh, with about four times fewer singularities than Instant Meshes.
  - 0.86 M faces in 5 s and 2.43 M faces in 20 s.
  - It lost watertightness on **about 20%** of 17,791 ShapeNet models ("the SAT algorithm cannot eliminate every inverted triangle"). It succeeded on all 110 ShapeNet cars, where Instant Meshes left large holes in 52.
- **GPU.** "We implemented Instant Meshes using CUDA with a GTX 1070 GPU". The flow and SAT steps ran on one CPU thread. This is **the only GPU quad-meshing implementation found in the literature checked**, and it covers only the field step.
- **Use.** The flow formulation is the published way to reduce option D's singularities, the limitation Instant Meshes names. It would come after option D works. It isn't needed for the first version, because the matching and cleanup handle what the fields leave. The random BFS start must be made deterministic. Code: BSD-3 (survey S7.9), but it's a meshing application, so paper only.

### 10.3 Which methods use a GPU

| Method | Hardware in the paper | Notes |
|---|---|---|
| Instant Meshes (10.1) | CPU, multithreaded (TBB, graph colouring) | local operations; GPU-friendly in principle |
| QuadriFlow (10.2) | Instant Meshes fields on **GPU (CUDA)**; flow + SAT on one CPU thread | the only GPU use found |
| Georgiadis et al. 2017 (S5.2) | CPU, OpenMP: 1 M points in ~10 s on 1 thread, ~3.4 s on 4 | accepted points go through a critical region, so the result depends on thread timing |
| Delquad, Blossom-Quad, Reberol 2021 | CPU, serial (Reberol: median 18 s per CAD model) | — |
| Square-cell packing (4.2) | CPU | particle simulation, GPU-friendly in principle; none published |
| IGM, QuadWild, odeco 2026 (4.6) | CPU (odeco: 12 OpenMP threads) | mixed-integer or quantization solves |
| Learned cross fields (NeurCross, CrossGen) | GPU required | excluded (S4.5) |

**What this means for FieldCraft.**
- **The rule.** AGENTS.md requires the same mesh, bit for bit, on every platform. Its one GPU exception is for **solver** backends. A GPU-computed field changes with the device, so the mesh topology would too, and a model would mesh differently on another computer. A GPU mesh path therefore needs the maintainer to widen the exception, in an ADR.
- **The need.** It isn't needed for shells: the CPU numbers above (Instant Meshes under a second for hundreds of thousands of faces) are well within shell-model sizes, and `fieldcraft-parallel` gives deterministic multicore speed.
- **Where a GPU could fit.**
  - An interactive **preview** of the fields in the app (the paper's tool shows exactly that), while the committed mesh is computed on the CPU.
  - Later, a deterministic GPU version: fixed-point arithmetic and Jacobi-style updates (which the paper also tried) give the same result on every device. That is a research item, not a plan.

### 10.4 All-quad methods

| Method | How it gets all-quad | Quality / robustness evidence | Fit for FieldCraft |
|---|---|---|---|
| Recombination + Catmull–Clark split (Lee–Lo 1994; Borouchaki–Frey 1998) | every element split once | always all-quad; ηw 0.30, η̄ 0.73, d4 91% (Blossom-Quad Table I, greedy) | **exists** (`quad::free`, #1382): the guaranteed fallback |
| Optimal matching + split (Blossom-Quad at 2h) | perfect matching, then split | ηw 0.39, η̄ 0.85, d4 94% | **build** (step 1): the same split with better quads |
| Perfect matching at h (Blossom-Quad) | perfect matching, no split | 0 triangles when a perfect matching exists; repair otherwise | **build** (step 6) |
| Delquad + Blossom (+ cleanup, Reberol 2021) | perfect matching on right triangles; Reberol adds a split and cleanup | Reberol: 114/114 MAMBO valid, mean SICN 0.98 | **build** (option C) |
| Instant Meshes + Catmull–Clark | quad-dominant mesh at 2h, subdivided | position singularities → 3/5 pairs; non-manifold risk in its extraction | **build** the field steps (option D); all-quad through our matching and repair, not its extraction |
| QuadriFlow | flow removes position singularities | manifold quad mesh; ~20% of ShapeNet lost watertightness | reference (option D upgrade) |
| Q-Morph (S2.1) | advancing front over triangles | paving-quality rows; many special cases | reference (boundary rows later, P7) |
| Paving (S1.1) | direct advancing front | best rows; front collisions | **no** |
| IGM / QEx / QuadWild (S7) | global integer parametrization | near-structured; GPL code; per-face prescribed nodes not supported | **no** |
| Q-TRAN (4.5) | local conversion, keeps the input vertices | provable angle bounds (not verified) | reference |
| Bishop 2010 (4.5) | constructive proof | every new angle in [60°, 120°] for polygons | reference (theory) |

### 10.5 Quad-dominant alternatives

| Method | Point placement | Recombination | Published triangle share and quality | Fit |
|---|---|---|---|---|
| Matching on today's triangles | isotropic remeshing (exists) | optimal matching | 0 triangles when a perfect matching exists; η̄ ≈ 0.77, d4 ≈ 72% on equilateral input (Blossom-Quad) | **build** (option B, step 2) |
| **Delquad + Blossom** (4.1, 4.3) | frontal-Delaunay, L∞ in a cross field, per face | optimal matching | 100% quads, η̄ 0.85–0.95, d4 81–91% | **build** (option C) |
| **Instant Meshes fields + our matching** (10.1) | position-field lattice points over the whole shell | optimal matching (ours) | Instant Meshes alone: triangles or pentagons at position singularities, more singularities than global methods | **build** (option D) |
| Square-cell packing (4.2) | particle simulation of squares | greedy (paper) | 11–17% triangles with greedy pairing; 50–100 iterations | reference (option D does the same job faster) |
| Lp-CVT (Lévy–Liu 2010, S5.5) | global L^p centroidal Voronoi energy | Blossom (Blossom-Quad Fig. 19) | ~1000 elements in 322 s (Delquad preprint §1) | reference (too slow) |
| Tchon–Camarero 2006 (S5.5) | specialized simplicial optimization | merge | 84% quads, η̄ 0.89 | reference |
| Tenkes, Loseille, Alauzet 2022, *Quasi-structured anisotropic quad-dominant mesh adaptation using metric-orthogonal approach*, AIAA SciTech, DOI [10.2514/6.2022-1246](https://doi.org/10.2514/6.2022-1246) | metric-orthogonal point insertion | — | metadata only (new in this follow-up) | **watch** (anisotropic shells later) |
| Georgiadis et al. 2017 (S5.2) | frontal along cross and asterisk fields, multithreaded | Blossom | isotropy 0.944 (coastal, 2.27 M points) | reference (a parallel Delquad; its acceptance order needs fixing for determinism) |
| Marinov–Kobbelt 2006, DOI [10.1111/j.1467-8659.2006.00973.x](https://doi.org/10.1111/j.1467-8659.2006.00973.x); Alliez et al. 2003, DOI [10.1145/882262.882296](https://doi.org/10.1145/882262.882296) | curvature lines | polygon extraction | graphics remeshers; quad-dominant with polygons | reference (S7.11) |
| QMCF (S2.6) | Q-Morph front steered by a cross field | front transformations | abstracts only | reference |

### 10.6 The options to offer

The options differ only in how points are placed and whether everything is split. They share the curves, the parity rule, the charts, the **matching**, the repair and fallback, the cleanup, the smoothing and the exact validity gate. So each extra option costs one point-placement module, not a whole mesher. The user picks by how much work they expect on the mesh afterwards:

| Option (name in the form) | Method | What the user gets | Typical use |
|---|---|---|---|
| A. Triangles | isotropic remeshing (exists) | tri3, the most robust | quick checks, very complex geometry |
| B. Quad, fast | today's triangles → optimal matching; split for all-quad (#1382) | quads quickly; irregular nodes near curves; most cleanup work afterwards | first look, coarse models |
| C. Quad, aligned (Delquad) | per-face cross field → L∞ frontal points → matching → cleanup | rows parallel to edges and around holes; best worst element per face | parts where the mesh around holes and edges matters (brackets, plates with holes) |
| D. Quad, field-aligned (Instant Meshes) | whole-shell orientation and position fields → lattice points → matching → cleanup | flow continuous across fillets and blends, aligned with curvature and features; fewest decisions per face | smooth, blended or large panel-like shells (tanks, ducts, formed sheet) |
| Mapped (automatic in B–D) | TFI where a face has four sides with matching counts | structured faces | cylinders, extrusion sides, fillets |

Each quad option has a **quad-dominant / all-quad** switch: all-quad is the matching plus repair, with the split fallback (§5.3).

Suggested command shape (still to be agreed, §9 Q1):
- `"kind": "tri3" | "quad4"`
- `"method": "fast" | "aligned" | "field"`
- `"allow_triangles": true | false`

The defaults stay `tri3` (§9 Q4) and `"fast"` until C and D pass the §7 benchmarks.

### 10.7 Revised PR plan

Steps 0–2 are §6's steps 0–2. §6's step 3 (per-face Delquad placement) becomes steps 3–5: the shared orientation field first, then option D and option C. §6's steps 4–7 (all-quad repair, cleanup, worst-element smoothing, later) become steps 6–9. Step numbers elsewhere in §10 are these.

0. **Measure.** Quality measures, the reply, the corpus and the baseline.
1. **`matching`.** Edmonds' weighted matching, used in `quad::free` and #1382.
2. **Parity pass and option B quad-dominant.**
3. **Orientation field over the shell (shared).** Extrinsic 4-RoSy smoothing (Instant Meshes §3.2) on the welded shell mesh: hierarchy, colour-phase Gauss–Seidel through `fieldcraft-parallel`, curves as hard constraints inside curves and free corners (§10.1), a deterministic start. It serves as option D's orientation field and as option C's cross field, replacing the per-face Laplace solve of §5.1 where faces are tangent to their neighbours.
4. **Option D: position field and lattice points** (Instant Meshes §3.3), then per-face CDT in the chart and the matching.
5. **Option C: Delquad L∞ frontal placement** in the per-face chart, using step 3's field.
6. **All-quad by matching and repair**, with the split fallback.
7. **Cleanup.**
8. **Worst-element smoothing.**
9. **Later.**
   - QuadriFlow's flow step for option D.
   - A GPU field preview in the app, if the maintainer wants it.
   - Submapping and washer rows.

Steps 4 and 5 are independent once step 3 lands, so they can be built in parallel by two contributors. Given the maintainer's preference, step 4 (Instant Meshes) can go first. Every option is verified by §7, on the same corpus, with the same table, so the options can be compared on our own numbers.

### 10.8 New questions for the maintainer

1. **GPU.** Keep meshing on the CPU (deterministic, and fast enough by the published numbers), with a GPU preview of the fields at most? Or widen AGENTS.md's GPU exception to mesh generation, accepting meshes that differ by device?
2. **The options.** Are A–D (plus automatic mapped faces) the menu you want? Are the names right?
3. **Order.** Instant Meshes (option D) before Delquad (option C)?

## Sources checked on 2026-12-05

- Preprints read in full: gmsh.info/doc/preprints/gmsh_quad_preprint.pdf (Blossom-Quad),
  gmsh.info/doc/preprints/gmsh_quad2_preprint.pdf (Delquad),
  people.eecs.berkeley.edu/~jrs/meshpapers/ShimadaLiaoItoh.pdf, and
  andrew.cmu.edu/user/shimada/papers/00-imr-viswanath.pdf.
- Abstracts: arxiv.org/abs/2604.03889, arxiv.org/abs/2007.07983, arxiv.org/abs/2108.02635, and
  members.loria.fr/ECorman/Papers/RectangularSurfaceParameterization.pdf (title page).
- Metadata: api.crossref.org for every DOI above; crates.io for the matching crates' licences.
- Read in full on 2026-12-06: igl.ethz.ch/projects/instant-meshes/instant-meshes-SA-2015-jakob-et-al.pdf
  (Instant Meshes) and stanford.edu/~jingweih/papers/quadriflow/quadriflow.pdf (QuadriFlow); arXiv
  1706.02236 (Georgiadis et al. 2017, HTML).
- **Unverified.** Q-TRAN's angle bounds (secondary sources only). Viswanath 2000's numbers (not
  extracted). Whether the odeco code will be released, and under which licence. The CAD-journal
  odeco paper beyond its abstract.
