# Fatigue (stress-life)

Stress-life (S-N) fatigue is post-processing of a solved linear static step. The step's stress
field is the response to one reference load; a fatigue assessment says how that load repeats (a
constant amplitude cycle, a stress ratio, or a history of load factors counted by rainflow), and
each material's S-N data says how many cycles it survives. At every node FieldCraft reads a
signed scalar stress, corrects each cycle for its mean stress, reads the life off the S-N curve,
and sums the damage with the Palmgren–Miner rule: the result is the life (cycles, or blocks of a
history), the damage per cycle or block, and the safety factor against the endurance limit, as
fields for contours, probes and path plots, and a summary of where the life is least.

| | |
|---|---|
| **Commands** | `model.material.fatigue` (S-N data), `model.material.strength` (the strengths it reads), `model.fatigue.set` and `model.fatigue.delete` (single-step proportional loading), `results.fatigue` (single-step summary), `results.fatigue.multiaxial` (multi-channel critical-plane Findley summary); fields `fatigue_log_life`, `fatigue_damage`, `fatigue_safety_factor` in `results.contour`, `solve.probe` and `results.path` |
| **Step procedure** | `static` (linear) |
| **Solver** | post-processing in `crates/fem/src/fatigue.rs` and `crates/fem/src/fatigue/multiaxial.rs` (the methods) and `crates/engine/src/fatigue.rs` (the fields and multi-channel evaluator), from the steps' stored nodal stresses |
| **Method** | Basquin's S-N relation (Basquin 1910; Dowling 2013, ch. 9); Goodman (1899), Gerber (1874), Soderberg (1930) and Smith–Watson–Topper (1970) mean stress corrections (Dowling 2013, ch. 9; Shigley); rainflow counting (Matsuishi & Endo 1968; ASTM E1049-85; Downing & Socie 1982); Palmgren–Miner damage (Miner 1945); Findley critical-plane multiaxial criterion (Findley 1959; Socie & Marquis 2000) |
| **Verified by** | `crates/fem/src/fatigue.rs` and `crates/fem/src/fatigue/multiaxial.rs` tests; `crates/engine/src/cmd/fatigue/tests.rs` and `crates/engine/src/cmd/fatigue/multiaxial_tests.rs`; oracle cases `fatigue-sn-uniaxial` and `fatigue-multiaxial-out-of-phase` |

## Synopsis

```json
[
  {"command": "model.material.strength", "params": {"name": "Steel", "yield": 600, "ultimate": 800}},
  {"command": "model.material.fatigue", "params": {"name": "Steel", "fatigue": {
    "curve": {"type": "basquin", "coefficient": 1000, "exponent": -0.1},
    "endurance_limit": 150}}},
  {"command": "solve.static", "params": {"step": "Load"}},
  {"command": "model.fatigue.set", "params": {"step": "Load",
    "loading": {"type": "stress_ratio", "ratio": -1},
    "measure": "signed_von_mises", "mean_stress": "goodman"}},
  {"command": "results.fatigue", "params": {"step": "Load"}},
  {"command": "results.contour", "params": {"step": "Load", "field": "fatigue_log_life"}}
]
```

The numbers above are an illustration in MPa, not a real material's data. **The S-N data is
yours**: FieldCraft ships no fatigue constants. Neither the data nor the assessment is read by a
solver, so setting or changing them keeps the step's result current: no solve is needed. The
strengths are the material's own `strength` ([Materials](materials.md#strength-for-post-processing-strength)),
shared with the static factor of safety, so a material has one yield strength; as a material
property they are a step input, and changing them makes the result stale (solve again).

## Parameters

### Fatigue data (`model.material.fatigue`, or `fatigue` in `model.material.create`; `null` removes it)

The curve is the stress amplitude of fully reversed cycles (stress ratio R = −1) that smooth
specimens of the material survive for N cycles.

| Field | Value | Default | Meaning |
|---|---|---|---|
| `curve` | `{"type": "basquin", "coefficient": σf′, "exponent": b}` | — | σa = σf′ (2N)^b, N in cycles (2N reversals); σf′ above 0, −1 < b < 0 |
| | `{"type": "table", "points": [{"cycles", "amplitude"}, …]}` | — | 2 to 64 points, cycles rising from 0.5 and amplitudes falling, joined by straight lines on log-log axes |
| `endurance_limit` | stress above 0, below the curve's amplitude at its short-life end (Basquin: σf′, at one reversal; table: the first point) and, for a table, not above its last point (that would cut off part of the curve: refused) | none | the fully reversed amplitude at and below which the life is infinite; the safety factor is against it |

The strengths are not fatigue data (`ultimate_strength` or `yield_strength` in it is refused):
they are the material's `strength`, `model.material.strength {"name", "yield", "ultimate"?}`.
The assessment reads the ultimate strength S_u for the Goodman and Gerber corrections and the
static check of the peak stress, and the yield strength S_y for the Soderberg correction and the
`above_yield` check; a correction whose strength the material does not state is refused, naming
the material (SWT and `none` need none). The yield strength is required in a `strength`, so a
material assessed with Goodman states its yield strength as well.

Basquin's relation is stored in reversals, as the strain-life literature writes it (Dowling
2013, ch. 9). The same curve in cycles is S = A N^b with **A = σf′ 2^b**: a curve given as
S = A N^b converts by σf′ = A / 2^b, with the same b.

### The loading (`model.fatigue.set`; one per step, replaced by the next)

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a linear static step | — | its stress field is the response to the reference load |
| `loading` | `{"type": "constant_amplitude", "max", "min"}` | — | one cycle repeated, from `min` to `max` times the step's load (`max` ≥ `min`) |
| | `{"type": "stress_ratio", "ratio": R, "scale"?: 1}` | — | one cycle from `scale` to R · `scale` times the step's load, −1 ≤ R ≤ 1 |
| | `{"type": "history", "factors": […], "counting"?: "repeated"}` | — | one block of 2 to 100 000 load factors, rainflow counted: `repeated` (the block repeats; every cycle closes) or `once` (the history happens once; ranges left at the end count as half cycles) |
| `measure` | `signed_von_mises`, `max_abs_principal` | — | the scalar stress read at each node ([Stress measures](#stress-measures)) |
| `mean_stress` | `none`, `goodman`, `gerber`, `soderberg`, `swt` | — | the mean stress correction ([Mean stress](#mean-stress)) |
| `stress_factor` | above 0, at most 100 | 1 | multiplies the whole stress history, amplitude and mean, before the curve and the strengths (the ultimate-strength check and the `above_yield` flag) are read |

Load factors are at most 10⁹ in magnitude. The method and the correction have no default: they
are the engineer's choice.

**The stress factor** is one multiplier of the whole stress history, amplitude and mean alike
(the step is linear, so a factor on the load is a factor on every stress and on the strength
checks): a stress concentration the mesh does not resolve, or 1/k for a surface finish or size
factor k of the part against the specimens of the curve (Shigley, on the fatigue stress
concentration, surface and size factors). It is one number for both uses, so choose it for the
one you mean: a fatigue notch factor is usually applied to the amplitude and, for a notch that
does not yield, to the mean too, and a surface factor is applied to the strength. A notch the mesh
resolves already has its stress concentration in the solved stress: do not count it twice.

### `results.fatigue`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a solved step with an assessment | the step shown | |
| `set` | set name | every node | summarise over the set's nodes only, for example to leave out the singular stress at a point support |

## Theory

### Proportional loading

The step is linear, so its stress is proportional to its load. The assessment scales the whole
field by load factors λ(t): every stress component at a node follows the same history, σ(t) =
λ(t) σ_ref, and the principal directions stay fixed. This is **proportional loading**, the case
for which a scalar equivalent stress and uniaxial S-N data apply (Bannantine, Comer & Handrock
1990, ch. 5). Loads that vary out of phase with each other (several load cases with their own
histories) are non-proportional: their principal directions rotate through the cycle and they are
assessed across solved linear static steps with `results.fatigue.multiaxial` (below).

### Multiaxial and out-of-phase loading (`results.fatigue.multiaxial`)

`results.fatigue.multiaxial` combines 1 to 64 solved, current linear static steps (sharing the
same mesh node set, unique step names) sample by sample:

```text
σ(m) = Σ c_k[m] σ_k        (m = 0, …, M − 1)
```

where each channel `{"step", "factors"}` scales one linear static step's nodal stress tensor
$\boldsymbol{\sigma}_k$ by its time-ordered load-factor sequence $c_k[m]$ (2 to 100 000 samples,
identical length across channels). No assessment is stored on the model and no solve is rerun; the
query reads the materials' existing S-N data (`model.material.fatigue`) and strengths
(`model.material.strength`).

```json
{"command": "results.fatigue.multiaxial", "params": {
  "loading": {"type": "history", "counting": "repeated", "channels": [
    {"step": "Axial", "factors": [1, 0.9239, 0.7071, 0.3827, 0, -0.3827, -0.7071, -0.9239, -1, -0.9239, -0.7071, -0.3827, 0, 0.3827, 0.7071, 0.9239]},
    {"step": "Shear", "factors": [0, 0.3827, 0.7071, 0.9239, 1, 0.9239, 0.7071, 0.3827, 0, -0.3827, -0.7071, -0.9239, -1, -0.9239, -0.7071, -0.3827]}
  ]},
  "criterion": {"type": "findley", "k": 0.3},
  "stress_factor": 1.0
}}
```

**Sampling fineness for rotating loads.** Because the stress path moves in a straight line between
consecutive samples, a circular (out-of-phase) loading traced with $n$ equally spaced samples per
turn is inscribed as an $n$-gon. Halfway between two samples, the chord falls short of the circle
by up to $1 - \cos(\pi/n)$: $29.3\%$ for $4$ samples ($\cos 45^\circ = 0.707$, which on a feature
at $45^\circ$ such as a keyway or hole with $b = -0.1$ overpredicts life by $2^5 = 32\times$),
$7.6\%$ for $8$, $1.9\%$ for $16$, and $0.5\%$ for $32$. Use $16$ or more samples per turn when
representing rotating or harmonic loads as discrete channels.

**Findley critical-plane criterion** (Findley 1959; Socie & Marquis 2000). On a candidate plane
with unit normal $\mathbf{n} \in S^2/\{\pm 1\}$ and in-plane unit shear direction
$\mathbf{s} \perp \mathbf{n}$, the resolved normal and shear stress histories are
$\sigma_n(m) = \mathbf{n}^T \boldsymbol{\sigma}(m)\,\mathbf{n}$ and
$\tau_{ns}(m) = \mathbf{s}^T \boldsymbol{\sigma}(m)\,\mathbf{n}$. Cycles of $\tau_{ns}$ are
counted by ASTM E1049-85 (`counting: "once"`) or Downing–Socie 1982 (`counting: "repeated"`)
rainflow while tracking the concurrent peak normal stress $\sigma_{n,\max}$ across every sample
in each cycle interval (including instants that are not shear turning points, and splitting return
branches at loop closure so outer-cycle peaks do not contaminate inner cycles). Each counted cycle
of shear amplitude $\tau_a = \frac{1}{2}\Delta\tau$ (scaled by `stress_factor`) gives the
Findley damage parameter

```text
FP = τ_a + k · σ_{n,max}        (0 ≤ k ≤ 10)
```

Under fully reversed uniaxial loading ($R = -1$) of amplitude $\sigma_a$,
$\max_{\mathbf{n}} FP = C_F(k)\,\sigma_a$ where $C_F(k) = \frac{1}{2}(k + \sqrt{1 + k^2})$.
Dividing $FP$ by $C_F(k)$ (clamped at 0 when $FP \le 0$) maps each cycle to its equivalent fully
reversed uniaxial stress amplitude $\sigma_{ar}$ on the material's S-N curve, so pure uniaxial
$R = -1$ loading reproduces single-step `results.fatigue` identically for every $k \ge 0$. Under
pure reversed torsion, $FP_{\max} = \sqrt{1 + k^2}\,\tau_a$, corresponding to the implied ratio
$f_{-1}/t_{-1} = 2\sqrt{1+k^2}/(k + \sqrt{1+k^2})$ reported in the reply.

Palmgren–Miner damage $D(\mathbf{n}, \mathbf{s}) = \sum n_i / N_i$ is summed per candidate plane
and maximized over the unit hemisphere via a deterministic two-stage search: regular octahedron
geodesic subdivision at level 3 (129 unique hemisphere normals, including all coordinate axes and
$45^\circ$ shear planes, across 18 in-plane shear directions when shear is two-dimensional)
followed by bounded compass refinement on the tangent plane and shear angle around the top
well-separated local maxima (22 halvings from $\pi/16$ to $\approx 4.7 \cdot 10^{-8}\text{ rad}$).
Below the endurance limit where $D = 0$ on every plane, planes are ranked by governing
$\sigma_{ar}$ using the same two-stage search (best plane of the level-3 129-normal octahedron
grid, refined locally around the top 3 well-separated seeds); the search returns a local optimum,
not a proven global maximum. The reported `safety_factor` belongs to the damage-governing critical
plane (other candidate planes may have a smaller factor and are not reported).
A steady (constant) superposed history produces zero fatigue damage while still checking peak
von Mises stress against $S_y$ (`above_yield`) and peak tensile principal stress against $S_u$
(`static_failure`, `strength_factor`); when static failure occurs, reported `damage` is overridden
to at least 2 and `life` is 0.

| Parameter (`results.fatigue.multiaxial`) | Value | Default | Meaning |
|---|---|---|---|
| `loading` | `{"type": "history", "channels": [{"step", "factors"}], "counting"?: "repeated" \| "once"}` | — | 1 to 64 solved linear static steps with matching node sets and equal-length factor histories (2 to 100 000 samples) |
| `criterion` | `{"type": "findley", "k": 0..10}` | — | Findley critical-plane criterion; `k` is required (no hidden default) |
| `stress_factor` | above 0, at most 100 | 1 | multiplies all stresses linearly before the criterion and strength checks |
| `set` | set name | every node | assess only this set's nodes (mutually exclusive with `nodes`) |
| `nodes` | list of node labels | — | assess only these nodes and include per-node `selected_nodes` entries (mutually exclusive with `set`) |

### Stress measures

From the reference stress σ_ref at a node:

- `signed_von_mises`: the von Mises stress σ_vm, with the sign of the principal stress of largest
  magnitude (for ductile metals, whose yield and fatigue follow the distortion energy);
- `max_abs_principal`: the principal stress of largest magnitude, with its sign (for brittle
  materials, and cracks that grow normal to the largest principal stress).

**The sign rule.** The sign of a signed measure is that of the principal stress of largest
magnitude. Where the largest tensile and the largest compressive principal stress cannot be told
apart in magnitude, to within 16 rounding errors (`SIGN_TIE_ULPS` × the double precision epsilon,
about 3.6·10⁻¹⁵ of the larger; `crates/fem/src/fatigue.rs`), the state counts as tensile. That
is exact pure shear, whose principal stresses the arithmetic returns equal and opposite only to
rounding. The band is a bound on the rounding of the principal stress calculation (a trace, a
determinant and an arccosine, a few rounding errors each), not a physical tolerance. Without it
rounding noise sets the sign: a Goodman life moved by a factor of 11.5, and under SWT a node read
as compressive from zero load has σ_max = 0 and no damage. Tension is the conservative side for
every correction here. A state with no tensile principal stress is compressive however close its
two largest are. The rule does not remove the discontinuity: a node even slightly past the band
(1 µMPa of compression on a shear of 200 MPa) reads the opposite sign, so a contour near a tie
can show a step, and a
shear-dominated region is read with that sign convention in mind. The sign is a
convention that carries tension and compression into the mean stress: under proportional loading
the measure of λ σ_ref is λ times the measure of σ_ref, so the node's stress history is m λ(t)
with m the measure of σ_ref. The von Mises stress itself is never negative; the sign decides only
whether a mean is tensile or compressive.

At the tie itself that identity does not hold: pure shear reversed is pure shear, and both read
tensile, because the two planes of largest principal stress change places. So at a node in pure
shear every cycle is taken on the plane where its mean is tensile, σm = K · |m λ̄|, and the peak is
the largest K · |m λ|: a load factor of −1 does the same damage as +1.

### Cycles

A constant amplitude cycle between factors λ_max and λ_min has the range Δλ = λ_max − λ_min and
the mean λ̄ = (λ_max + λ_min)/2. A history is counted by **rainflow** (Matsuishi & Endo 1968) on
its peaks and valleys:

- `once`: the three-point procedure of ASTM E1049-85. With X the most recent range and Y the
  one before it, Y is counted when X ≥ Y: as one cycle, or as half a cycle when Y holds the
  history's first point (which then moves on). The ranges left at the end are half cycles.
- `repeated`: Downing and Socie's method (1982) for a history that repeats: the block is
  rotated to start at its value of largest magnitude and closed back to it, so the same three-point
  rule closes every cycle, the one across the join of two blocks included.

Counting looks only at ranges, so the cycles of m λ(t) are those of λ(t) with ranges times |m|
and means times m: the history is counted once, and each node reads its own m. At a node the
cycle's stress amplitude and mean are

```text
σa = K · |m| Δλ / 2,   σm = K · m λ̄        (K the stress factor)
```

### Mean stress

A tensile mean shortens the life. The curve is read at the equivalent fully reversed amplitude
σ_ar (Dowling 2013, ch. 9; Bannantine et al. 1990, ch. 2):

| `mean_stress` | σ_ar for σm > 0 | Safety factor n against S_e (Shigley) |
|---|---|---|
| `none` | σa | S_e / σa |
| `goodman` | σa / (1 − σm/S_u) | 1/n = σa/S_e + σm/S_u |
| `gerber` | σa / (1 − (σm/S_u)²) | n = ½ (S_u/σm)² (σa/S_e) [−1 + √(1 + (2 σm S_e/(S_u σa))²)] |
| `soderberg` | σa / (1 − σm/S_y) | 1/n = σa/S_e + σm/S_y |
| `swt` | √(σ_max σa), σ_max = σa + σm | n = S_e / √(σ_max σa) |

For Goodman, Gerber and Soderberg, a compressive mean (σm ≤ 0) is given no correction (σ_ar = σa,
n = S_e/σa): the lines are drawn through tensile means, and a benefit from compression is not
taken (Shigley). **SWT** (Smith, Watson and Topper 1970, in the stress-life form of Dowling
2013, ch. 9) is a different kind of rule: the damage parameter is the product of the cycle's
largest stress σ_max = σa + σm and its amplitude, so the curve is read at the fully reversed
amplitude with the same product, √(σ_max σa). It needs no strength, it is also read at a
compressive mean (a mean below zero lowers σ_max and so the parameter), a fully reversed cycle is
read at its own amplitude, and a cycle whose σ_max is not tensile (σm ≤ −σa) does no damage
(σ_ar = 0). For the other three, a mean at or
past the strength of its line is a static failure. The safety factor scales the cycle's amplitude
and mean together onto the line; a history's is that of its worst cycle. Gerber's parabola lies
outside Goodman's line, and Goodman's outside Soderberg's: for the same cycle n_Gerber > n_Goodman >
n_Soderberg.

A **steady load** (R = 1, max = min, or a history of one repeated factor) has no cycle to count.
Its stress is read as a cycle of no amplitude at its mean: it does no damage, but the mean is
checked against the strength of the correction (Soderberg's mean past S_y is a static failure)
and gives the safety factor, the limit of a cycle at that mean whose amplitude vanishes: S_u/σm
for Goodman and Gerber, S_y/σm for Soderberg, infinite with no correction, with SWT or for a
compressive mean.

### Life and damage

Basquin's relation gives the cycles to failure at σ_ar:

```text
N = ½ (σ_ar / σf′)^(1/b)
```

A tabulated curve is the same relation piece by piece: between two points the life follows the
straight line through them on log-log axes, and beyond the end points the end segments are
extended (the summary counts the nodes read there). At and below the endurance limit the life is
infinite. The life never falls below half a cycle, one reversal: an equivalent amplitude at or
above the curve's value there (σf′ for Basquin), or a mean past the strength, is a **static
failure**, and so is a **peak stress at or above the ultimate strength**: the largest tensile
stress of the history, stress factor · m · λ_max (or λ_min for a negative m), is checked against
S_u wherever the material has one, whatever the correction and even for a load with no cycle at
all (a constant load, max = min). A static failure has life 0 (the field draws it at half a cycle,
log₁₀ 0.5; any other life is drawn as it is, one below half a block of a history included) and damage at least 2, also when it happens in a half cycle of a history counted `once`.
Its safety factor is at most 1 when the material has an endurance limit, and there is none without
one. Where the peak reaches S_u, the node's entry also gives `strength_factor`, S_u divided by the
peak, with or without an endurance limit. A static failure is counted in `results.fatigue` (`static_failures`) with a warning. A material without an ultimate
strength gets no static check: the reply says `static_check: false` and a warning names it (SWT
with no strengths, for example, has none). Compressive peaks are not checked.

The damage of one block is the Palmgren–Miner sum over its cycles (Miner 1945),

```text
D = Σ nᵢ / Nᵢ,
```

and failure is predicted at D = 1. What the life means depends on the loading:

- a constant amplitude loading: the block is one cycle, D = 1/N, and the life is N cycles;
- a history counted `repeated`: the block repeats with every cycle closed, and the life is 1/D
  blocks (how many times the history can be applied);
- a history counted `once`: the ranges left at the end are half cycles, so D is the damage of one
  pass, but 1/D is not a number of repeats (a block applied again would close those half cycles
  into full ones; for [0, 1, −1, 0] the once damage is about half the repeated damage). The
  reply gives the damage and no life (`life_unit` is `none`, the node entries have a null
  `life`), and `fatigue_log_life` is refused; use `fatigue_damage`, or `repeated` for a life.

A node on the boundary of two materials with fatigue data takes the
worse of them: a static failure before any fatigue life, then the larger damage. Its safety factor
is the smaller of theirs and, where either fails statically, at most its strength factor. It is
above the yield strength if it is above either material's.

## Output

| Field | Meaning | Where it has no value |
|---|---|---|
| `fatigue_log_life` | log₁₀ of the life: cycles for a constant amplitude loading, blocks for a history counted `repeated` (not available for `once`); infinite below the endurance limit (in `results.contour` drawn in the top band and left out of the legend's range, also when every node's life is infinite; in `results.path` the interpolated value is null and the reply's `infinite_life` is true there, with a matching CSV column, null in both outside the part; a point between a node of finite and one of infinite life has no life either, and `infinite_life` is true there only when the nodes of infinite life have at least half of the weight, so a null life with `infinite_life` false inside the part is such a boundary, or a node without fatigue data) | nodes of no element whose material has fatigue data |
| `fatigue_damage` | the Miner damage of one cycle or block (0 below the endurance limit) | as above |
| `fatigue_safety_factor` | the safety factor against the endurance limit (an infinite one is drawn as an infinite life is) | as above, and nodes of materials without an endurance limit (with none in use the field is refused) |

A fatigue contour combines the stored stresses with the model's sections, materials and
assessment, so, like the safety factor, it is not drawn while the solve is stale (a section given
another material, a changed modulus): the view and `results.contour` say to solve again. An edit of
the assessment or of the fatigue data keeps the result current and redraws. Nodes of infinite life
are drawn at the top of the colour scale, so a face between a finite and an infinite node
shades up into the top band, and the legend's range is the finite one. The contour form lists the
fatigue fields of an assessed step.

The life is shown on a log scale because it spans orders of magnitude: a linear legend would put
every node but the hot spot in one band. The numbers are pure (no unit). `solve.probe` adds a
`fatigue` entry to each node of the step: `life`, `log10_life`, `damage`, `safety_factor`, `strength_factor`,
`material`, the governing cycle's `stress_amplitude`, `mean_stress` and `equivalent_amplitude`
(stresses in the display units), and the flags `static_failure`, `above_yield` and
`extrapolated` (an infinite life reads `"infinite"`). `results.fatigue` gives the counted
`cycles` (range, mean and count in load factors, at most 200 listed, `distinct_cycles` and
`cycles_per_block`), the `life_unit`, the node of least life with its coordinates and the same
entry, the node of least safety factor, counts of the nodes assessed, of infinite life, of static
failures, of those above the yield strength and of those read beyond a table, and `warnings`.

Nothing is stored with the result: the fields are computed from the step's saved result and the
saved assessment and data whenever they are shown, so they survive saving and opening a file
without any change to its results part, and follow an edit of the loading or the data at once.
A path plot of a fatigue field is marked stale when the assessment or the data it was sampled
with changes (the result itself stays current). In the desktop app the contour menu and the path
editor list the fatigue fields of an assessed step, and an animation of the step does not scale
them: they assess the load as the assessment gives it, not the illustrative deformation swing.

## Verification

| Case | Reference | Result | Tolerance | Test |
|---|---|---|---|---|
| Basquin's curve read both ways, σa = σf′ (2N)^b at N = 1 to 10⁹; the cycle form S = A N^b, A = σf′ 2^b | theory (Basquin 1910) | exact to 10⁻¹² | 10⁻¹² | `the_basquin_curve_is_reproduced_exactly` |
| Tabulated curve: exact at the points; at the geometric mean of two amplitudes the geometric mean of their lives; extended end segments | log-log interpolation | exact to 10⁻¹² | 10⁻¹² | `a_table_interpolates_on_log_log_axes` |
| Mean stress corrections, σa = 150, σm = 200, S_u = 800, S_y = 600, S_e = 300: σ_ar Goodman 200, Gerber 160, Soderberg 225; n Goodman 4/3, Soderberg 1.2, Gerber's (n σa, n σm) on its parabola | the formulas (Dowling ch. 9; Shigley), by hand | exact to 10⁻¹³ | 10⁻¹³ | `mean_stress_corrections_follow_their_formulas` |
| SWT, σa = σm = 100 (σ_max = 200): σ_ar = √(200 · 100); σa = 150, σm = 200: √52 500 and n = S_e/√52 500; σ_max ≤ 0: no damage, n infinite; no strength needed; the same bar in Pa and GPa | the formula (Smith, Watson, Topper 1970), by hand | exact to 10⁻¹⁵ (σ_ar, n); 10⁻⁹ in log₁₀ N on the bar | 10⁻⁹ | `mean_stress_corrections_follow_their_formulas`, `a_uniform_bar_reproduces_the_basquin_curve_and_the_mean_stress_corrections`, `fatigue_data_and_replies_follow_the_display_units` |
| The sign of a signed measure at pure shear: shear 200 with σ_xx = 0, ±10⁻¹³, ±5·10⁻¹⁴ reads tensile with the same damage (Goodman, SWT; both measures); σ_xx = −10⁻⁶ and −2 read compressive | the sign rule | damage within 10⁻⁹ | 10⁻⁹ | `the_sign_of_a_signed_measure_is_stable_at_pure_shear` |
| Steady load (R = 1) at a mean of 400 (S_u = 800, S_y = 600): n Goodman and Gerber 2, Soderberg 1.5, none and SWT infinite, no damage, each the limit of a vanishing amplitude at the same mean; at 700 Soderberg is a static failure with or without the vanishing cycle; on the bar at R = 1, n = S_u/σm = 4 (Soderberg S_y/σm = 3) | the formulas at σa → 0, by hand | exact to 10⁻¹⁵; the limits within 10 σa/σm | 10⁻¹⁵ | `a_steady_load_is_read_as_a_cycle_of_no_amplitude`, `a_steady_load_is_assessed_at_its_mean` |
| A block of three cycles of life 0.605 each (σ_f′ = 110, b = −0.5, σa = 100) lives 0.2017 blocks and is drawn at log₁₀ 0.2017, not at the half-cycle floor of a static failure | by hand | exact to 10⁻¹⁴ | 10⁻¹⁴ | `a_life_below_half_a_block_is_shown_as_it_is` |
| A node shared by a material that fails statically (strength factor 0.9) and one with n = 2: n at most 0.9, in either order | the bound of a static failure | exact to 10⁻⁹ | 10⁻⁹ | `a_shared_node_keeps_the_static_bound_on_its_safety_factor` |
| Display: a fatigue path plot goes stale with its assessment or data; an all-infinite or mixed field is drawn in the top band with finite geometry; a stale solve withholds the contour; the animation does not scale the fields; the desktop lists offer them | — | — | — | `a_fatigue_path_plot_goes_stale_when_its_assessment_or_data_change`, `an_infinite_fatigue_field_is_drawn_in_the_top_band`, `a_mixed_finite_and_infinite_fatigue_field_is_drawn_with_finite_geometry`, `a_fatigue_contour_is_withheld_while_the_solve_is_stale`, `the_contour_form_offers_the_fatigue_fields`, `the_overlay_stations_do_not_serialise_the_fatigue_inputs`, `fatigue_fields_do_not_change_with_deformation_animation`, `the_field_list_offers_the_fatigue_fields_of_an_assessed_step` |
| Static overload: a mean of 1000 against S_u = 800 with no cycle gives life 0 and n = 0.8; a peak of 1000 past S_u is a failure under every correction; just under S_u is not; the stress factor scales the mean (σ_ar = 200/0.75) | by hand | exact | 10⁻¹⁵ | `a_static_overload_and_a_peak_at_the_strength_are_failures`, `a_static_overload_is_reported_not_called_safe`, `the_stress_factor_scales_the_mean_too` |
| A history counted once and repeated: [0, 1, −1, 0] gives N(200) blocks repeated; once gives damage ½/N(200) + 1/N(100) and no life | by hand | exact | 10⁻⁹ | `a_history_counted_once_has_damage_and_no_life` |
| Editing an assessed step to a procedure that is not linear static is refused; every accepted command leaves a file that opens | — | refusal; round trip | — | `an_assessed_step_cannot_become_a_step_fatigue_cannot_read`, `an_assessment_round_trips_and_belongs_to_a_static_step` |
| A path through nodes of infinite life marks them | — | `infinite_life` true | — | `a_path_marks_where_the_life_is_infinite` |
| Rainflow of ASTM E1049-85's example history −2, 1, −3, 5, −1, 3, −4, 4, −2: ½ cycle of range 3, 1½ of 4, ½ of 6, 1 of 8, ½ of 9, each mean by hand | the example history as widely reproduced from ASTM E1049-85 (the standard itself was not read; the count redone by hand with the three-point procedure) | exact | exact | `rainflow_counts_the_astm_e1049_example` |
| The same history repeated (Downing and Socie's method, counted by hand from 5): full cycles of 3, 4, 7 and 9 | Downing & Socie 1982 | exact | exact | `rainflow_counts_the_astm_e1049_example` |
| Rainflow invariants: sign and scale of the history, plateaus and non-reversals, rotation of a repeated block, half a cycle per range | theory | exact | exact | `rainflow_is_invariant_and_counts_every_reversal` |
| Miner's sum of a two-block history, 3 cycles at ±1 and 5 at ±0.5 of 400 MPa | hand calculation (Miner 1945) | exact to 10⁻¹² | 10⁻¹² | `miner_sums_a_two_block_history` |
| Uniform bar, 10 hex8, σ = 200 MPa, at R = −1 and R = 0 (none, Goodman, Gerber, Soderberg) and a cycle from −0.5 to 1.5: every node's life Basquin's at the formula's σ_ar | theory | equal to 10⁻⁹ in log₁₀ N at all 44 nodes | log₁₀ N to 10⁻⁹ | `a_uniform_bar_reproduces_the_basquin_curve_and_the_mean_stress_corrections` |
| Uniform bar, S_e = 150 MPa: n = 0.75 at σa = 200; at σa = 100 n = 1.5, infinite life, no damage | theory | exact to 10⁻⁹ | 10⁻⁹ | `the_endurance_limit_gives_infinite_life_and_the_safety_factor` |
| Uniform bar, the two-block history as load factors: damage 3/N(200) + 5/N(100) per block | hand calculation | exact to 10⁻⁹ | 10⁻⁹ | `a_two_block_history_gives_miners_sum` |
| Plate with a hole in tension, plane stress quad8 (the mesh of `kirsch-plate-plane-stress`), S = 100 MPa fully reversed: least life at the top of the hole, at Kt S | Kirsch (1898): Kt = 3, N = ½ (300/1000)^(−10) = 84 675 | Kt 3.0029 (+0.10 %); N 83 867 (−0.95 %), log₁₀ N off by 0.0042 | Kt within 2 % (the oracle case's), so log₁₀ N within 10 log₁₀ 1.02 = 0.086 | `the_life_at_a_hole_follows_its_stress_concentration` |
| Saved and opened: the same fields, the result current; undo of an assessment | — | bit for bit | exact | `fatigue_fields_survive_save_and_open` |
| Hostile input: bad curves, ratios, factors, histories, names and choices; strengths in the fatigue data refused, pointing to `model.material.strength`; missing strengths named; refusals change nothing | — | located errors | — | `hostile_assessments_are_refused`, `hostile_fatigue_data_is_refused`, `hostile_fatigue_input_is_refused` |
| Multiaxial Findley ($k = 0.3$): unit `hex8` cube under exact axial ($\sigma_{xx} = 200$) and pure shear ($\sigma_{xy} = 100$) steps; uniaxial $R = -1$ parity, pure torsion, in-phase, $90^\circ$ out-of-phase ($\mathbf{n}^* = (1,0,0)$, $FP = 160$), $90^\circ$ out-of-phase with static mean ($FP = 190$), two-block Miner sum, and 3D rotation invariance | Findley (1959); Socie & Marquis (2000); Miner (1945) | exact to $10^{-11}$ (fem) / $10^{-9}$ (engine & oracle) | $10^{-9}$ | `findley_uniaxial_and_torsion_match_closed_form`, `findley_in_phase_and_out_of_phase_match_closed_form`, `findley_is_invariant_under_3d_rotations`, `rainflow_with_normal_captures_out_of_phase_peaks_without_leaking_outer_peaks`, `multiaxial_cube_reproduces_findley_closed_forms_and_uniaxial_parity`, oracle `fatigue-multiaxial-out-of-phase` |

## Limitations

- **No damage below the endurance limit.** With an endurance limit, a cycle whose equivalent
  amplitude is at or below it does no damage, in a counted history as well as at constant
  amplitude (Miner's original rule). For a spectrum with many small cycles near the limit that is
  unconservative: design practice often continues the curve below the knee (Haibach's modified
  Miner rule). Leave the endurance limit out to keep the curve falling at every life.
- **Stress-life only.** No strain-life (ε-N, Coffin–Manson, Morrow, and the strain form of
  Smith–Watson–Topper; the `swt` correction here is its stress-life form) and no
  Neuber or Glinka notch plasticity: where the peak stress yields, the elastic stress the method
  reads is wrong. The summary counts the nodes whose von Mises stress at the largest load factor
  exceeds the yield strength and warns that stress-life does not apply there.
- **Multiaxial scope.** `results.fatigue.multiaxial` currently implements the Findley
  critical-plane stress-life criterion on discrete multi-channel `history` loadings as a query
  (no persisted multi-step assessments or multiaxial contour fields yet). Synchronous `harmonic`
  phase-angle loading and the `crossland` stress-invariant criterion are deferred to a follow-up
  and refused by name; strain-life criteria (Fatemi–Socie, strain-based Smith–Watson–Topper,
  Wang–Brown) and Dang Van microscopic shakedown are likewise refused by name.
- **Linear damage.** Palmgren–Miner sums damage without regard to the order of the cycles; real
  sequences (high then low, low then high) can fail at sums well away from 1.
- **No welds**, no welded-joint detail categories or hot-spot stresses, no crack growth (Paris),
  no fracture mechanics.
- **Cost and cancelling.** The fatigue fields are computed from the result over all nodes and
  distinct cycles, all three at once, and kept until the model changes: contours and path plots
  reuse them, probes and `results.fatigue` compute their own. The work is capped at 5·10⁸
  node-cycle evaluations, and a cancel is honoured every 2048 of them. In the desktop app a long
  one runs in the background: a cancelled contour leaves the last one, or none when an edit of the
  assessment had started it. The desktop path editor's field list checks which
  fatigue fields the step has (a pass over the sections' elements, no stresses) each time it is
  drawn.
- **Signed measures near pure shear.** Where shear dominates, the sign of a signed measure is
  decided by the sign rule above, not by the physics: see [Stress measures](#stress-measures).
- **Nodal stresses.** The stress at a node is the average over the elements around it, as the
  step stores it; a coarse mesh at a notch under-reads the peak, and so over-reads the life
  (by |1/b| times the stress error on log₁₀ N: ten times for b = −0.1). Refine there. Shells are
  read at their top surface (the other surface is not assessed, with a warning); beams and
  trusses are not assessed.
- **One curve per material**, at one temperature, environment and surface; no statistical
  scatter or survival probability: the curve's own basis (median, design curve) carries over.
- **The data is the user's.** FieldCraft ships no fatigue constants; the results are as good as
  the curve, its endurance limit and the stress factor entered.

## Implementation

| File | Contents |
|---|---|
| `crates/model/src/materials.rs` | `Fatigue`, `SnCurve`, `SnPoint`, their validation; the strengths are `Strength` |
| `crates/model/src/fatigue.rs` | `FatigueAssessment`, `Loading`, `Counting`, `StressMeasure`, `MeanStress`; `Model::set_fatigue` |
| `crates/model/src/steps.rs` | `StepInputs`: materials without their fatigue data, so results stay current |
| `crates/fem/src/fatigue.rs` | `Properties` (a material's S-N data and its `strength`), `measure`, `reversals`, `rainflow`, `rainflow_repeated`, `life`, `equivalent_amplitude`, `safety_factor`, `assess` |
| `crates/fem/src/fatigue/multiaxial.rs` | Findley critical-plane multiaxial kernel: octahedron hemisphere search and bounded tangent-plane refinement, `rainflow_with_normal`, `assess_findley_history` |
| `crates/engine/src/fatigue.rs` | `evaluate` and `evaluate_multiaxial` over results, the nodes' materials, the fields |
| `crates/engine/src/cmd/fatigue.rs` | `model.fatigue.set`, `model.fatigue.delete`, `results.fatigue`, `results.fatigue.multiaxial`; the probe entries |
| `crates/engine/src/cmd/define.rs` | `model.material.fatigue` |

## References

- O. H. Basquin. *The exponential law of endurance tests.* Proc. ASTM 10:625–630, 1910.
- W. N. Findley. *A Theory for the Effect of Mean Stress on Fatigue of Metals Under Combined Torsion and Axial Load or Bending.* Trans. ASME, J. Eng. Ind., 1959.
- D. F. Socie, G. B. Marquis. *Multiaxial Fatigue.* SAE International, 2000.
- M. A. Miner. *Cumulative damage in fatigue.* J. Appl. Mech. 12:A159–A164, 1945.
- W. Gerber. *Bestimmung der zulässigen Spannungen in Eisenconstructionen.* Z. Bayer. Architekten- u. Ingenieur-Vereins 6:101–110, 1874.
- J. Goodman. *Mechanics Applied to Engineering.* Longmans, Green, London, 1899.
- C. R. Soderberg. *Factor of safety and working stress.* Trans. ASME 52 (APM-52-2):13–28, 1930.
- K. N. Smith, P. Watson, T. H. Topper. *A stress-strain function for the fatigue of metals.* J. Materials 5(4):767–778, 1970.
- T. Matsuishi, T. Endo. *Fatigue of metals subjected to varying stress.* Japan Society of Mechanical Engineers, Fukuoka, 1968.
- S. D. Downing, D. F. Socie. *Simple rainflow counting algorithms.* Int. J. Fatigue 4(1):31–40, 1982.
- ASTM E1049-85 (reapproved 2017). *Standard Practices for Cycle Counting in Fatigue Analysis.* ASTM International.
- N. E. Dowling. *Mechanical Behavior of Materials*, 4th ed. Pearson, 2013 (chapter 9).
- R. I. Stephens, A. Fatemi, R. R. Stephens, H. O. Fuchs. *Metal Fatigue in Engineering*, 2nd ed. Wiley, 2001.
- J. A. Bannantine, J. J. Comer, J. L. Handrock. *Fundamentals of Metal Fatigue Analysis.* Prentice Hall, 1990 (chapters 2 and 5).
- R. G. Budynas, J. K. Nisbett. *Shigley's Mechanical Engineering Design*, 10th ed. McGraw-Hill, 2015 (the chapter on fatigue failure resulting from variable loading; section numbers not checked).
- G. Kirsch. *Die Theorie der Elastizität und die Bedürfnisse der Festigkeitslehre.* Z. VDI 42:797–807, 1898.
