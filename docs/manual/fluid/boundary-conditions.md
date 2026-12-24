# Fluid boundary conditions

Each of the six faces of a fluid domain's box carries a condition: a no-slip wall, a moving or slip
wall, a velocity inlet, a pressure outlet, or one of a periodic pair. Obstacle faces are no-slip
walls, at rest or moving tangentially. Walls are halfway bounce-back, or, on obstacles and when the
step asks for it, interpolated bounce-back where the surface crosses each link; velocity inlets use Zou–He
(corrected under TRT), with a convective outflow for outlets that a wake reaches and a characteristic,
partially non-reflecting outflow for outlets that pressure waves reach, and the force the fluid exerts on every
wall is measured by momentum exchange.

| | |
|---|---|
| **Commands** | `model.fluid_domain.create` (`faces`, `surfaces`), `model.fluid_domain.edit`, `model.fluid_domain.boundary` |
| **Step procedure** | `"fluid"` |
| **Solver** | `crates/lbm` (CPU, f64); `crates/lbm-gpu` (f32), every condition, interpolated walls included, except the characteristic outflow (CPU only) |
| **Method** | Halfway bounce-back with Ladd's moving-wall term (Ladd 1994); interpolated bounce-back at obstacles (Bouzidi, Firdaouss & Lallemand 2001); Zou & He (1997) with Hecht & Harting's D3Q19 transverse correction; convective outflow (Orlanski 1976); characteristic outflow (Poinsot & Lele 1992; Rudy & Strikwerda 1980 for σ; Selle, Nicoud & Poinsot 2004 for its reflection; Guo, Zheng & Shi 2002); momentum exchange (Ladd 1994; Mei et al. 2002) |
| **Verified by** | `crates/lbm/tests/verification.rs`, `outlets.rs`, `characteristic.rs`, `interpolated.rs`, `interpolated_couette.rs`; `crates/lbm-gpu/tests/verification.rs`; oracle case [`characteristic-outlet-reflection`](../../../tests/oracle/characteristic-outlet-reflection/) |

## Synopsis

```json
{"command": "model.fluid_domain.boundary", "params": {"domain": "Flow", "at": "x_min",
  "condition": {"type": "velocity", "velocity": [0.3, 0, 0], "profile": "parabolic"}}}
```

```json
{"command": "model.fluid_domain.boundary", "params": {"domain": "Flow", "at": "x_max",
  "condition": {"type": "pressure", "pressure": 0, "outflow": "convective"}}}
```

```json
{"command": "model.fluid_domain.boundary", "params": {"domain": "Flow", "at": "x_max",
  "condition": {"type": "pressure", "pressure": 0, "outflow": "characteristic", "sigma": 0.25}}}
```

```json
{"command": "model.fluid_domain.boundary", "params": {"domain": "Flow",
  "at": {"body": "Drum", "face": "F2:side"},
  "condition": {"type": "moving_wall", "velocity": [0, 0.1, 0]}}}
```

## Parameters

`model.fluid_domain.boundary` sets one boundary's condition: `domain`, `at` (a box face `x_min`,
`x_max`, `y_min`, `y_max`, `z_min`, `z_max`, or an obstacle face `{"body", "face"}`) and
`condition`. The same conditions go in `faces` (box) and `surfaces` (obstacles) of
`model.fluid_domain.create` and `.edit`.

| `condition.type` | Fields | Where | Meaning |
|---|---|---|---|
| `wall` | — | box, obstacle | No-slip wall at rest. Every box face and every obstacle face is one unless given. |
| `moving_wall` | `velocity: [u, v, w]` | box, obstacle | No-slip wall sliding with this velocity. On a box face the normal component must be 0. On an obstacle face it is the tangential motion of a rotating or sliding surface; the body does not move. |
| `slip` | — | box | Frictionless wall: no flow through it, no shear. |
| `symmetry` | — | box | Symmetry plane of a half model: the flow of a slip face, and no heat through it, in the fluid and in every conducting solid it cuts. Setting it makes the face's thermal condition adiabatic; a held temperature or flux on it is refused. |
| `velocity` | `velocity: [u, v, w]`, `profile: "uniform" \| "parabolic"` (default uniform) | box | Velocity inlet, or outlet if the velocity points out of the box. `parabolic` multiplies the velocity by 4 s (1 − s) across each direction of the face that ends at walls (not periodic), s from 0 to 1 across the box: fully developed flow between plates (one such direction), or in a rectangular duct approximated by the product (two). The given velocity is the peak. A direction that ends at a symmetry plane is the half of the whole model's: the profile peaks at the plane. |
| `pressure` | `pressure: p` (gauge), `outflow: "uniform" \| "convective" \| "characteristic"` (default uniform), `sigma` (characteristic only, above 0 and at most 1, default 0.25) | box | Pressure outlet (or inlet). `uniform`: the face at the pressure, the flow crossing it normally. `convective`: each cell at the pressure, the flow leaving as it arrives; for outlets a wake or vortices reach. `characteristic`: as uniform, but partially non-reflecting: an outgoing pressure wave leaves instead of coming back, while the face's pressure relaxes towards `p` at a rate set by `sigma` ([Characteristic outlets](#characteristic-outlets)). One face at most, CPU only, no checkpoints; `sigma` with another outflow is refused. |
| `periodic` | — | box | What leaves through this face enters through the opposite one, which must be periodic too. |

Obstacle faces take only `wall` and `moving_wall`; setting `wall` removes the face's entry, walls
being the default. A face is named as in sets: `F2:top` also selects its split pieces `F2:top#0`, …;
each obstacle face has at most one condition. A box face that is an inlet or outlet needs at least
2 cells across it.

Where the obstacle walls lie is set on the fluid step, beside the collision: `walls` in the
`"fluid"` procedure of `model.step.create` is `"halfway"` (the default), `"interpolated"` or `"interpolated_quadratic"`.

```json
{"command": "model.step.create", "params": {"name": "Run", "procedure": {"type": "fluid",
  "domain": "Flow", "end_time": 2, "walls": "interpolated"}}}
```

| `walls` | Obstacle walls | Use it for |
|---|---|---|
| `"halfway"` | Halfway between the fluid cell and the solid one: a staircase of cell faces. Mass conservative. | Bodies whose faces lie on cell faces (boxes aligned with the grid), and flows where a fraction of a cell in wall position does not matter. |
| `"interpolated"` | Where the obstacle's surface crosses each link (below). Not mass conservative. | Curved bodies (cylinders, spheres, pipes, fins) and bodies that do not sit on the grid, when drag, pressure drop or the velocity near the wall matter on a grid you can afford. Keep τ⁺ at 1 or below (the automatic time step does). |
| `"interpolated_quadratic"` | The same crossings, with the quadratic form below where the flow has three nodes in line. Not mass conservative. On the CPU and the GPU. | The same bodies when the wall is turned against the grid and the flow rate or wall shear matters: on a Poiseuille channel at 26.57° or 45° to the grid, 8 cells across, the velocity's L2 error is 1.1e-3 to 7.0e-3 against the linear form's 6.5e-3 to 1.6e-2, and the flow rate is within 0.76 % against 1.36 %. |

The box's own faces are halfway with either setting: they lie halfway along their links already.
Interpolated walls are refused with a wall model (`turbulence.wall_model`) and with a free surface,
which rebuild or reflect the wall populations their own way.

## Theory

### Walls: halfway bounce-back

At every link from a fluid cell x to a solid cell, or across a wall face of the box, the population
leaving x towards the wall returns into x in the opposite direction one step later:

```text
f_q(x, t + Δt) = f*_q̄(x, t) + 6 w_q ρ₀ c_q·u_w
```

with q̄ the opposite of q and u_w the wall velocity (Ladd's moving-wall term; zero for a wall at
rest). The wall lies halfway between the fluid cell and the solid one. With the two-relaxation-time
collision and Λ = 3/16 that position is exact for the Poiseuille parabola; with the other
collisions it is second-order accurate ([Collision operators](collision.md)). With halfway walls
obstacle walls are staircase: they follow the cell faces, and curved walls are first order in
position. Interpolated walls (below) put them where the surface is.

A link into a fluid cell from an obstacle cell belongs to the obstacle face of the triangle nearest
the link's midpoint, and takes that face's wall velocity.

![Halfway bounce-back and momentum exchange at a wall link](../../media/manual/boundary-conditions-1.svg)

### Obstacle walls: interpolated bounce-back

With `walls: "interpolated"`, each link from a fluid cell x_f to an obstacle cell bounces back
where the obstacle's surface crosses it, at the fraction q ∈ (0, 1] of the link from x_f
(Bouzidi, Firdaouss & Lallemand 2001, linear interpolation). With x_ff = x_f + c_q the next cell
away from the wall and f* the post-collision populations:

```text
q < ½:  f_q(x_f, t + Δt) = 2q f*_q̄(x_f) + (1 − 2q) f*_q̄(x_ff) + δ
q ≥ ½:  f_q(x_f, t + Δt) = [f*_q̄(x_f) + (2q − 1) f*_q(x_f) + δ] / (2q)
```

δ = 6 w_q ρ₀ c_q·u_w is Ladd's moving-wall term, as for halfway walls (Lallemand & Luo 2003 write
the moving wall into Bouzidi et al.'s scheme this way). At q = ½ both lines are halfway
bounce-back.

**Where the surface crosses.** q comes from the obstacle's triangles: the nearest crossing of the
segment from the fluid cell's centre to the solid cell's, decided with exact `orient3d` tests
(an edge or a vertex hit counts) and constructed from the plane distances. Where the face has an
exact curved surface (a cylinder, sphere, cone or torus of the design), the crossing is taken on
that surface instead of on its triangles' chords, as the voxeliser decides the cells near it. q is
taken as it is, from 0 (the surface through the fluid cell's centre) to 1. At q = 0 both
interpolations return the population that left x_ff toward the wall, unchanged, with one exception:
the linear rule's moving-wall term δ does not vanish at q = 0 on a moving wall. q divides only on
the q ≥ ½ line. A floor on q would move the wall by a fixed fraction of a link, a first-order error.

**Links that keep halfway bounce-back.** A link with q < ½ needs the second fluid cell x_ff
(across a periodic face if the link leaves the box there). Where x_ff is solid (a gap a cell or
two wide) or outside a box face that is not periodic, the link has nothing to interpolate from and
keeps halfway bounce-back; so does a link on which no crossing is found. The solve counts both and
warns: "interpolated walls: N of M wall links kept halfway bounce-back (…)". Refine the spacing
where obstacles nearly touch.

**Quadratic form.** With `"interpolated_quadratic"` the same characteristic is read from three nodes
in line (Lagrange interpolation; the coefficients sum to one and both lines are halfway bounce-back
at q = ½). With x_ff = x_f + c_q and x_fff = x_f + 2c_q:

```text
q < ½:  f_q(x_f) = q(1 + 2q) f*_q̄(x_f) + (1 − 4q²) f*_q̄(x_ff) − q(1 − 2q) f*_q̄(x_fff)
q ≥ ½:  f_q(x_f) = f*_q̄(x_f) / (q(2q + 1)) + (2q − 1)/q · f*_q(x_f) − (2q − 1)/(2q + 1) · f*_q(x_ff)
```

A link on a moving wall (the quadratic form has no moving-wall term), or whose nodes in line are
not all fluid, keeps the linear form. The reply's `wall_links` counts the links that took the
quadratic form (`quadratic`) and those that kept the linear one (`linear_moving_wall`,
`linear_too_few_nodes`), and the solve warns: "quadratic interpolated walls: N of M interpolated
wall links kept the linear form (…)". (The quadratic interpolation of Bouzidi et al. 2001, checked here against the continuity at q = ½ and a parabola.)

**Mass.** The populations an interpolated wall sends back no longer sum to those it received, so
the fluid's mass drifts. The drift depends on where the wall cuts the grid: it reaches 2 × 10⁻⁶
of the mass on the coarsest sphere array below. Check `mass.relative_change` in the reply for
your run.

**The wall depends on τ.** The linear interpolation's effective wall position carries an error
that depends on the relaxation rates (Ginzburg & d'Humières 2003), so its drag moves with τ. On
the 3-cell sphere array below the drag error is +0.72 % at τ⁺ = 0.6, −1.6 % at 1, −6.2 % at 2
and −9.7 % at 3, while halfway walls (Λ = 3/16) read +11.7 % at every τ. Interpolated walls are
accurate for τ⁺ ≤ 1: keep the relaxation time near or below 1 (the automatic time step does; a
`time_step` you give raises τ⁺ as it grows), or refine the grid.

**Heat.** The temperature lattice keeps its walls halfway on every link (anti-bounce-back for a
held temperature, bounce-back for an adiabatic wall), and conducting solids keep their staircase
interface ([Heat transfer](heat-transfer.md)).

#### Sphere drag and grid position

Moving the sphere within a cell changes the drag even though the periodic array is the same.
These runs use linear interpolation with link distances to the exact sphere surface. They put
the sphere's centre on a cell corner, on a cell centre and at six fixed pseudo-random offsets.
They use τ⁺ = 3 for comparison with the halfway study below, **not** as a recommendation.

The box side is 16R/3, so the solid fraction is 9π/1024 and the reference drag coefficient
K is 2.021456 (Hasimoto with the Sangani & Acrivos terms). Each run measures the force by
momentum exchange and uses the mean fluid density at the end of the run for the dynamic
viscosity. The range is the largest minus the smallest error over the eight positions; the order
uses the absolute value of the mean error on successive grids.

| R (cells) | Mean K | Corner error (%) | Centre error (%) | Mean error (%) | Range (points) | Order |
|---|---|---|---|---|---|---|
| 3 | 1.7895 | −9.65 | −19.99 | −11.47 | 11.18 | — |
| 6 | 1.9526 | −3.09 | −4.19 | −3.41 | 1.15 | 1.75 |
| 9 | 1.9880 | −1.50 | −1.86 | −1.66 | 0.36 | 1.78 |
| 12 | 2.0014 | −0.96 | −1.14 | −0.99 | 0.21 | 1.79 |

The fitted order is 1.77 over these four grids. This does not establish the asymptotic order.
At R = 12 the spread is much smaller than with halfway walls (1.4 points), but the mean error
is about as large and of the opposite sign (+0.91 % for halfway walls).

### Slip walls

A slip face reflects populations specularly: the population entering x across the face in direction
q comes from the cell in the same layer, shifted tangentially, in the mirrored direction (the normal
component of c_q reversed). Where a link crosses more than one face (an edge or a corner), or the
mirror source is not a fluid cell, the slip face bounces back instead. A slip face takes normal
momentum only.

### Symmetry planes

A symmetry plane solves half of a model that is symmetric about a box face. To the flow it is a slip
face, with one difference: where the mirror source of a reflected population is an obstacle cell (a
body the plane cuts), the population bounces back off the obstacle's mirror image and its momentum
is the obstacle's, as in the whole model. No heat crosses it: the fluid's populations bounce back
(adiabatic), and a conducting solid's cell on the plane faces its own mirror image, at its own
temperature. That face still counts in the solid's explicit stability limit, so the half sub-steps
as the whole does and the transient matches too. A parabolic inlet treats the plane as the middle of
its profile.

Enter the whole model's inputs. A conducting solid, fan or porous zone that reaches the plane is
half of one body or zone of the whole model, continued across the plane as its mirror image. That
holds whether its geometry ends at the plane (the usual half model, with the body cut there) or
reaches past it. Whether a part reaches the plane is decided from its geometry against the plane's
coordinate, never from the cells it falls in: a fan or solid that stops a fraction of a cell short
of the plane is clear of it, even when its last cell layer is on the plane. Its power or curve is
that whole body's or fan's:

- **A powered solid** spreads its power over its cells and their mirror images, so the half generates
  half of it (a quarter in the corner of a quarter model).
- **A fan** reads its curve at the whole fan's flow, twice its flow in the box.
- **A solid, fan or zone clear of every plane** keeps all of its power or curve, because its mirror
  image is a second one.

The whole-model cell count follows from the box (the cells in it over the share), so no extra
grid is built. The reply states the share: `solids[].power` is the power generated in the box,
with `power_share` (½ per plane reached) beside it, and a fan or zone carries `share`.

Every input that crosses the plane breaks the symmetry, and the model check, the boundary command's
reply and the solve's `warnings` name each one: a body acceleration, buoyancy gravity or initial
velocity with a component normal to the plane; a velocity inlet or moving wall on another face whose
velocity crosses it; a fan the plane cuts that blows through it or is cut off its middle. A fan
that blows toward the plane without reaching it is fine: its mirror image is a second fan blowing the
other way. The solve's setup also warns about an obstacle the plane cuts off its middle, whose
extent across the plane is not symmetric about it. The half model solves the obstacle's part in the
box and that part's mirror image, so the result is not the obstacle's. Only the obstacle's
bounding box is checked, so an asymmetric shape with a symmetric extent passes. An obstacle that
ends at the plane is the half the model is meant to solve and gets no warning.

`solve.fluid` adds `whole_model` to its reply: the totals of the whole symmetric model, `factor`
(2 per plane) times this one, clearly labelled. These are every wall's force (its components
along the planes times the factor, its component normal to a plane zero, because the mirror images
cancel), every wall's heat, each conducting solid's power and heat to the fluid, and each fan's or
porous zone's flow. Each entry keeps its name in this model but stands for it and its mirror
images together: the box face opposite a plane, for instance, is that wall and its image across the
plane, two walls of the whole model, its heat summed over both and its normal force zero because the
two cancel. The planes' own faces are inside the whole model and are left out. There is no
whole model when both faces of an axis are planes (an unbounded strip).

### Periodic faces

A link that leaves through a periodic face pulls from the periodic image on the opposite face.
Periodic faces come in opposite pairs; a domain whose face is periodic and whose opposite face is
not is refused.

### Velocity inlets and pressure faces

On the first layer of a velocity inlet, the five unknown populations (those
entering from outside: one along the normal, four diagonals) are set after streaming (Zou & He
1997):

1. The tangential sum T (populations with c_n = 0) and the outgoing sum O (c_n pointing out) of the
   known populations.
2. A velocity inlet with normal velocity u_n gives the density ρ = (T + 2 O)/(1 − u_n); a pressure
   face with density ρ gives the normal velocity u_n = 1 − (T + 2 O)/ρ, the tangential velocity 0.
   The prescribed velocity is the one with Guo's half force, so the bare velocity the populations
   carry is the target less F/(2ρ).
3. Each unknown is its opposite plus the equilibrium difference (bounce-back of the
   non-equilibrium part): f_q = f_q̄ + 6 w_q ρ c_q·u.
4. The transverse momentum is corrected on the two diagonal unknowns of each tangential axis, as
   Hecht & Harting (2010) do for D3Q19.

For a TRT velocity inlet without a free surface and with two inner fluid cells, a correction removes the
alternating inlet mode seen near τ = 1/2 (#820). The non-equilibrium stress trace is
extrapolated as `2 trace(inner1) − trace(inner2)`. The five deviatoric stress components
and the prescribed velocity are preserved. Density receives only the high-frequency part
of the extrapolation residual:

```text
δρ = (I − S₁ S₂) [2ρ(inner1) − ρ(inner2) − ρ(Zou–He)]
S = [−1, 4, 10, 4, −1] / 16 along each tangential axis
δf_q = f_eq(q, δρ, u_bare) + (3/2) w_q (|c_q|² − 1) δtrace
```

The filter wraps periodic sides and reflects at wall sides; missing or differently owned
open-face neighbours use the centre. Without two inner fluid cells, or at a velocity face
pointing outward, the original reconstruction is retained. Free-surface flows also retain their original closure:
a moving liquid/gas interface does not provide two fixed inner fluid samples. The correction reads a snapshot
of streamed populations before any open face is changed. It changes neither the bulk TRT
collision nor SGS viscosity, and the other collision operators retain their inlet closure.
This correction is FieldCraft's own: it is not a published inflow condition. It takes the
equilibrium/non-equilibrium split of non-equilibrium extrapolation (Guo, Zheng & Shi 2002,
[doi:10.1088/1009-1963/11/4/310](https://doi.org/10.1088/1009-1963/11/4/310)) and
Shapiro's selective filter (1970,
[doi:10.1029/RG008i002p00359](https://doi.org/10.1029/RG008i002p00359)), and combines them
in a way neither paper describes. Published closures were tried on the same box first:
full non-equilibrium extrapolation, the regularised inlet of Latt et al. (2008,
[doi:10.1103/PhysRevE.77.056703](https://doi.org/10.1103/PhysRevE.77.056703)), an
equilibrium inlet, and a characteristic (LODI) inlet density after Izquierdo & Fueyo (2008,
[doi:10.1103/PhysRevE.78.046707](https://doi.org/10.1103/PhysRevE.78.046707)) and Heubes,
Bartel & Ehrhardt (2014, [doi:10.1016/j.cam.2013.09.019](https://doi.org/10.1016/j.cam.2013.09.019)).
At τ = 0.5005 each either went unstable or left disturbances far above the 1e-6 seed (below).

The 16³, U=0.05, τ=0.505 checkerboard reproduction that failed at step 2838 completes
30,000 steps with density departure about 8e-9. Broadband disturbances and τ=0.507 and
0.518 are also checked. **No stable inlet result was obtained in the tested cases below
τ = 0.505 at this Mach number**, and the
setup warns about it (only a turbulence model allows τ below 0.505):

- The bulk is itself the first limit. Linearised about the uniform stream at U = 0.05
  (Mach 0.087) along x, with the default Λ = 3/16 the TRT collision has growing modes on the 16³ box
  for τ ≤ 0.502 (1.96e-3 per step at τ = 0.5005) and none from 0.5025; at τ = 0.5005 it is
  stable only up to U = 0.01. The analysis is the von Neumann one of Sterling & Chen (1996)
  and Wissocq, Sagaut & Boussuge (2019,
  [doi:10.1016/j.jcp.2018.12.015](https://doi.org/10.1016/j.jcp.2018.12.015)), who trace
  BGK's instability to collisions of non-hydrodynamic with physical modes, worst for oblique
  waves; Lallemand & Luo (2000) find BGK unstable above V ≈ 0.07 already at τ ≈ 0.5025.
  Λ = 3/16 at τ = 0.5005 makes τ⁻ ≈ 375, odd moments that hardly relax; the stable MRT of
  Lallemand & Luo relaxes them fast. The test `tests/trt_stability.rs` keeps these numbers. A stream oblique to the grid is stable only up to 5.6 (τ − ½) at every τ in the smallest oblique onset found ([Collision operators](collision.md#stability)).
- A near-BGK Λ (≤ 3e-5, τ⁻ ≤ 0.56) makes the bulk stable at τ = 0.5005, but moves the
  bounce-back wall: the effective channel width is √(H² + (16Λ − 3)/3) (Ginzburg,
  Verhaeghe & d'Humières 2008,
  [doi:10.4208/cicp.2008.v3.p519](https://doi.org/10.4208/cicp.2008.v3.p519), from Eq. 2.29),
  for a channel of H cells, exact only at Λ = 3/16. With it no inlet closure above held either: Zou–He and this
  correction fail within 150 steps, the others fail or keep departures of 1e-3 to 1e-2.
- Where the bulk is stable but τ < 0.505 (τ = 0.5005 at U = 0.01; τ = 0.5025–0.503 at
  U = 0.05) this inlet still fails or keeps departures of 5e-3 and more: its own floor is
  between 0.503 and 0.505 at Mach 0.087.

This inlet repair is not a validation of high-Reynolds-number LES or drag.

A uniform pressure face uses non-equilibrium extrapolation (Guo, Zheng & Shi 2002):
its density is prescribed, physical tangential velocity is zero, and normal velocity is taken
from the fluid cell one layer inside. All populations are rebuilt as the boundary equilibrium
plus that inner cell's non-equilibrium populations. This retains viscous stress and avoids
feeding the local normal-stress mode back into the outlet velocity (#819). The inner cell is
read after streaming, before any boundary writes, including at intersections of open faces.
This closure is the same for TRT, MRT, RR and HRR.

If the inner cell is solid, the local Zou–He pressure balance above remains the fallback;
RR/HRR then hold its equilibrium. Convective backflow also retains that local fallback.

A gauge pressure p becomes the lattice density 1 + p/(c_s² ρ₀ Δx²/Δt²).

A cell on the edge of two open faces, or the corner of three, belongs to one of them only: a
velocity face before a pressure face, otherwise the first in the order `x_min`, `x_max`, `y_min`,
`y_max`, `z_min`, `z_max`. Its populations from outside the other faces keep the placeholder, the
bounce-back of its own. Where a link crosses a wall face and an open face at once, the wall face's
bounce-back applies.

![The unknown populations of an inlet cell](../../media/manual/boundary-conditions-2.svg)

### Raising the inlet (`inlet_ramp`)

A velocity face that is at its full value from the first step sends a pressure wave through the box. A velocity
step U at a velocity face sends a density pulse of U / c_s = Ma, with Ma = √3 U the lattice Mach number, since a
travelling wave has p′ = ρ c v′ (Joukowsky's relation: N. Joukowsky, Mém. Acad. Imp. Sci. St-Pétersbourg, sér. 8,
9(5), 1900). At the default lattice speed 0.05 that is a pressure coefficient of 2 / Ma = 23 dynamic pressures.
`inlet_ramp` (the time T of a fluid step) raises every velocity face from the initial field as

    u(t) = u0 + r(t) (u − u0),    r(t) = ½ (1 − cos(π t / T)) for t < T, and 1 from T on,

with u0 the domain's initial velocity (rest unless given) and u the face's velocity. The raised cosine is the
lowest-order trigonometric rise with r(0) = 0, r(T) = 1 and r′ = 0 at both ends, so the inlet's acceleration is
continuous at the start and at the end. Without `inlet_ramp` nothing changes.

**What is left after it.** A velocity step U at a velocity face sends a density pulse U / c_s = Ma (Ma = √3 U, the
lattice Mach number). Its pressure coefficient, against ½ρU², is 2 / Ma. In a box of length L between the velocity
face and a pressure face, the fundamental period is T₀ = 4 L / c_s (c_s = 1/√3 cells per step, a closed–open tube).
The step's fundamental standing wave has (4/π) of the step's amplitude (the odd harmonics of a square wave,
4 / (π (2n + 1))). A ramp of T = m T₀ multiplies it by |cos(π m)| / |4 m² − 1|, the Fourier transform of the rise's
slope at the fundamental. So the residual pressure coefficient of the fundamental is

    C_p,res ≈ (4/π) · (2/Ma) · |cos(π m)| / |4 m² − 1|

The cosine is at most 1, which gives the envelope

    C_p,res ≤ (8 / (π Ma)) / (4 m² − 1)

For a tolerance ε on the residual, the envelope is below ε when 4 m² − 1 ≥ 8 / (π ε Ma), that is

    m ≥ ½ √(1 + 8 / (π ε Ma))

**What the formula leaves out.** It is linear acoustics, the limit Ma → 0. A wave travels at c_s ± u (the Riemann
invariants u ± c_s ln ρ of a fluid with p = c_s² ρ; Whitham, *Linear and Nonlinear Waves*, 1974, §6.8). While the inlet
rises, a wave's trip back sees a faster flow than its trip down, so the round trip is longer than 2 L / c_s by a time
proportional to U. This leaves a residual in the pressure coefficient (0.43 at one period: the ideal tube sits 0.43 above the
formula, 7.207 against 6.775), which the formula's 1/Ma does not carry, so its share of the formula's value grows with Ma. Once the inlet is at U, the period is T₀ / (1 − Ma²) (down at c_s + U, back
at c_s − U), so a ramp of m T₀ no longer sits on the zero at m = 2.5. The "ideal tube" column below has both effects: it
is the one-dimensional solution by characteristics (`crates/lbm/tests/common/ramp_tube.rs`). In an empty tube of 192
cells the solver is within 0.13 % of it at m = 1 and 0.08 % at m = 2 (`crates/lbm/tests/inlet_ramp_tube.rs`), and the
period it shows is that of a tube 191.3 cells long: the faces act between their cells' centres (191 apart) and the
box's faces (192 apart), so L is the box's length less about half a cell.

A body in the box then damps the mode. In the cylinder case the fundamental decays by 1.08 × 10⁻⁶ per step, which is
2.8 % by the middle of the rms window. *Inferred, not derived:* the rate is what the cylinder's drag, linearised about
the mean flow, would take from the mode, C_d U D sin²(k x_c) / (L H) per unit time (x_c the body's distance from the
inlet, H the box's height), with C_d near 0.7.

The time T is yours to choose: the code recommends none. The measured rows below are the evidence.

**Measured against the references.** The heavy test `crates/lbm/tests/inlet_ramp_cylinder.rs` prints these rows: a 2-D
cylinder in a 24 D × 12 D box, 16 cells per D, Hrr with Smagorinsky C = 0.1 at Re 3900, halfway walls, CPU, f64,
started at rest, run to 120 D/U. The far-field C_p rms is at the probe 3 D upstream of the centre and 3 D above it,
over the second half of the run. The printed values are frozen, since the run is deterministic. The formula column is
`linear_rms` in `crates/lbm/tests/common/ramp_tube.rs`: the envelope's fundamental at that probe, its residual amplitude
(4/π)(2/Ma)|cos πm|/|4m² − 1| taken as an rms (÷ √2), times cos(k x_probe) with k = π/(2L).

The residual C_p,res and the tolerance ε in the formulas above are amplitudes at the velocity face: the peak of the
standing wave's pressure coefficient. They are not rms values; the rms of a sinusoid of amplitude A is A / √2.

The formula and ideal tube columns are for a tube of 383.5 cells with the probe 48.25 cells from the inlet, as an rms
sampled as the probe is. The ideal tube is the one-dimensional solution by characteristics on 384 cells; its error at
this grid, from a Richardson estimate on 384, 768 and 1536 cells, is about 10⁻⁶ relative. The last column multiplies the
ideal tube by the run's own measured decay of the fundamental to the middle of the window (printed by the test, not
asserted).

| ramp T | m | far-field C_p rms (measured) | formula (Ma → 0), fundamental | ideal tube | ideal tube × measured decay |
|---|---|---|---|---|---|
| none | 0 | 20.190 | (the step's wave steepens into shocks) | | |
| 2660 steps (T₀) | 1 | 7.020 | 6.775 | 7.207 | 7.008 |
| 5320 steps (2 T₀) | 2 | 1.350 | 1.356 | 1.377 | 1.357 |
| 6650 steps (2.5 T₀) | 2.5 | 0.049 | 0.008 | 0.058 | 0.058 |

The one-period row is 3.6 % above the formula (7.020 against 6.775) and 2.6 % below the ideal tube (7.207). The ideal
tube times the run's own decay gives 7.008, within 0.2 % of the measurement, so the excess over the formula is the
Mach-number effects the formula leaves out together with the body's damping of the mode. The two-period row is 0.4 %
below the formula and 0.5 % below the ideal tube times its decay. The one- and two-period rows give rms(T₀)/rms(2T₀) =
5.198; the formula gives 4.997 and the ideal tube 5.235 (printed), so the ideal tube accounts for the ratio, and the
measured ratio is 0.7 % below it. At 2.5 T₀ the ideal tube moves by 35 % between the two bounds of the acoustic length
(0.050 to 0.067, printed), so its 0.058 against the measured 0.049 is within that spread. Of the measured ramps, 2.5 T₀
removes most of the start's pulse for this case: 0.049 against 20.190 with no ramp.

The refusals: `inlet_ramp` needs a velocity face; a free surface is not supported yet; a ramp longer than the run
is refused, since the faces would never reach their velocities; and the time must be positive and finite. Moving
walls are not ramped, and the temperature of a velocity inlet is not ramped.

### Convective outlets

A uniform pressure outlet holds its cell at the face's density with no tangential velocity. Where an
unrecovered wake reaches it, that balance puts a step into the velocity of the last layer. A
convective outlet updates the five unknown populations of each outlet cell N by the convective
outflow equation ∂f/∂t + U ∂f/∂n = 0, upwind and implicit in time (Orlanski 1976, with the local
flow speed as the phase speed):

```text
f_q(N, t+1) = (f_q(N, t) + λ f_q(N−1, t+1)) / (1 + λ),   λ = U Δt/Δx
```

with f_q(N−1, t+1) the population of the cell one layer in after streaming and f_q(N, t) the outlet
cell's own after the last step. U is the cell's own outward velocity after the last step, clamped to
[0, 0.5]. The update is a convex blend, stable for every λ ≥ 0. The known populations stream as
everywhere else. Every population then gains w_q (ρ_out − ρ), which sets the cell's density to the
face's without changing its momentum: the face holds its pressure cell by cell while the velocity,
normal and tangential, comes from the flow.

**Backflow guard.** A cell whose convected flow points into the box takes the legacy local
fallback: Zou–He at the face's density, no tangential velocity, which stays stable with reversed
outlet cells. The rule changes only the outlet cells' streamed populations, so it does not depend
on the collision operator.

### Characteristic outlets

A uniform pressure outlet holds the face's density, so an outgoing pressure wave is reflected almost
whole: after an impulsive start the box's acoustic mode rings between inlet and outlet until
viscosity removes it. A characteristic outlet lets each outlet cell carry its own density ρ_b and
outward normal velocity u_b, advanced every step after streaming by the linearised one-dimensional
characteristic (LODI) balance of Poinsot & Lele (1992) in density units (p = c_s² ρ), with ρ₁, u₁
the inner cell's state and ρ₀ the face's density:

```text
L₅ = (u_b + c_s) [(ρ_b − ρ₁) + (ρ₀ / c_s)(u_b − u₁)]    the outgoing wave, one-sided from the inner cell
L₁ = K (ρ_b − ρ₀),   K = σ c_s / L                      the incoming wave: only the pressure's relaxation
ρ_b ← ρ_b − ½ (L₅ + L₁),   u_b ← u_b − (c_s / 2ρ₀)(L₅ − L₁)
```

with u_b + c_s limited to [0, 1] cells per step, L the box's extent along the face's normal, in
cells, and σ = 0.25 by default (after Rudy & Strikwerda 1980). ρ₁ and u₁ are read
as the closure reads them: u₁ is the inner cell's physical velocity, with a fan's, a porous zone's
or a mushy cell's action included. The cell then takes the equilibrium at (ρ_b, u_b), with no
tangential velocity, plus the inner cell's non-equilibrium part (Guo, Zheng & Shi 2002): the
uniform outlet's own closure, at a density and velocity that move.

The relaxation reflects R(ω) = −1 / (1 − 2iω/K) of a normal wave of angular frequency ω (radians
per step), so |R| = K / √(K² + 4ω²) (Selle, Nicoud & Poinsot 2004): in time, a one-pole low-pass of
rate K/2 applied to the wave a fully reflecting end returns. Slow waves come back, fast ones leave;
σ trades how much of the slow waves come back against how far the mean pressure drifts from `p`
and how fast it returns. Besides the relaxation, the closure itself reflects a little: 0.23 % of an
incident pulse's peak at σ 0.25, 0.5 and 1.0 (oracle case [`characteristic-outlet-reflection`](../../../tests/oracle/characteristic-outlet-reflection/)). A cell
counts the steps its balance went non-finite or non-positive and kept its last state, and the
steps it had no fluid cell inside it (an obstacle in the outlet's inner layer), when it takes the
local closure at `p` and reflects; the solve warns when any did.

### Absorbing layers

An absorbing layer (`model.fluid_domain.absorbing_layer`, `absorb.rs`) lets sound leave through an inlet or an outlet. In
the cells within its width of the face, the collision also moves the populations toward the far field's equilibrium
(Xu & Sagaut 2013):

f_q ← f_q − β [f_q^eq(ρ, u) − f_q^eq(ρ_far, u_far)], β = 1 − e^(−σ).

- **Far field.** At a velocity face: the velocity its open cell holds and the outflow's pressure. At a pressure face: its
  pressure and the layer's `reference_velocity`. Under `inlet_ramp` the velocities rise
  from the initial one; the pressure is held from the start.
- **Rate.** The density and the momentum relax at one rate, so sound square to the face decays without being reflected
  by the layer. σ ∝ (1 − d/W)², averaged over each cell exactly. Its size is the one at which the layer and its face
  together send back the target reflection R, solved from the lattice's steady equations along the normal: the cells'
  finite rates, the relaxation time and what the face holds (a velocity, or a pressure by the uniform or the convective
  outflow) all count. For a wide layer it tends to the continuum's, σ_k = w_k c_s ln(1/R) / (2 Σw − w_0) with w_k the
  cells' weights from the face inwards. Nothing is fitted.
- **What comes back.** R of a long wave square to the face: the tests hold it within 0.1 % of R (0.1 and 0.01) at 20 and
  40 cells, on a uniform pressure outlet and on a velocity face. The design leaves out the MRT collision's separate bulk
  viscosity and an eddy viscosity. A velocity face behind few cells at a large relaxation time may have no
  rate that reaches a small R: the layer then takes the one that sends back least, and a warning says how much that is.
- **Oblique sound** crosses the layer on a slanted path, about R^(1/cos θ): at 30°, a layer two wavelengths wide returns 0.071 for R = 0.1 and
  0.0054 for R = 0.01 in linear theory, held within 10 % at 24 cells per wavelength. A thinner layer, a steeper angle
  (Mani 2012) or a coarser wave can return more than a small R: at 12 cells per wavelength about 0.014 for R = 0.01.
- **Not physical flow.** The cells of a layer do not solve the flow: keep obstacles, probes and the wake you measure out
  of them. A temperature is carried through a layer but not relaxed.

A layer steps on the CPU only. It does not go with a free surface, a refined domain or a characteristic outflow on the
same face. Each is refused by name.

### Wall forces: momentum exchange

Each wall link transfers momentum to the wall: the population f* leaving the fluid cell towards
the wall and the one f′ coming back give c_out f* − c_in f′ (Ladd 1994; Mei et al. 2002). For a
bounce-back link of direction q (into the fluid), c_out = −c_q, so the wall receives
−c_q (f*_q̄ + f′_q). On an interpolated link the exchange is taken in the wall's frame,
(c_out − u_w) f* − (c_in − u_w) f′ with f′ the interpolated population (Wen et al. 2014), which
keeps the force Galilean invariant when the populations sent back no longer balance those
received; at rest it is the same sum. A slip link gives c_q′ f* − c_q f*, its normal momentum. The forces are summed
per force group (each box face, then each obstacle face) in link order, every time step, in lattice
units and scaled by ρ₀ Δx⁴/Δt². They are the force of the fluid on the wall, including pressure and
shear. The pressure in them is absolute: each face's force carries the lattice's rest pressure
c_s² ρ₀ (Δx/Δt)² over its area, which depends on Δt and cancels only in the sum over a body closed
in that direction, while probes and slices report the gauge pressure. Under the wall model a wall also takes the momentum each reconstruction of its wall cells
removes, so its force is the drag the flow carries ([Large-eddy simulation](les.md)).

### Heat at the boundaries

With thermal settings, the temperature lattice follows the same links: a wall held at a temperature
is anti-bounce-back (g_q = −g*_q̄ + 2 w_q T_w, the temperature halfway between the cells), an
adiabatic wall bounces back, a heat flux through a wall face adds the flux to the
bounced population, an inlet holds its temperature (the equilibrium at the cell's velocity; the
initial temperature unless the face holds one), and an outlet takes its neighbour's. A heat flux
goes on a wall only, never on an inlet, outlet or periodic face. Thermal conditions are set with
`model.fluid_domain.thermal_boundary` ([Heat transfer](heat-transfer.md)).

## Algorithm

1. **Links** (`Flow::new`): for every fluid cell and direction q, the source cell x − c_q. A source
   inside the box and fluid streams normally (no link). A source across a periodic face becomes a
   `Pull` from its image; a solid source a `Bounce` of the obstacle face nearest the link's midpoint,
   or with interpolated walls an `Interpolated` link carrying q, x_ff and the moving-wall term
   (a `Bounce` where it has no x_ff or no crossing);
   a source across a box face a `Bounce` (a wall or moving wall among the crossed faces), a
   `Reflect` (a slip face) or an `Open` placeholder (inlet or outlet).
2. **Open cells**: the fluid cells of each open face's layer with their target (a velocity, with the
   parabolic profile applied; a density; a convective density), each cell to one face.
3. **Each step**, after the collision: stream (one shifted copy per direction, then the links'
   rules: `Bounce` takes f*_q̄ of the cell plus the moving-wall term, `Interpolated` Bouzidi et
   al.'s value from the post-collision populations, `Reflect` the mirrored
   population, `Open` a placeholder); sum the momentum exchange of every `Bounce`, `Interpolated`
   and `Reflect` link; then the open boundaries: the convective cells' actions from the streamed populations
   (read before any open cell changes), then every open cell's velocity, extrapolated-pressure or convective update, in
   parallel, stored in cell order.

## Output

`solve.fluid` reports, per wall with a non-zero force, its `name` (`x_min` … for box faces, the
face's persistent name for obstacle faces), `body`, `final` force and `mean` over the last quarter
of the history. `solve.probe` with `{"forces": ["x_min", "F2:top", "Body1/F2:top"]}` returns those
walls' complete histories ([Fluid results](fluid-results.md)). Forces are in the display units; the
sign is the force of the fluid on the wall.

With interpolated walls the reply's `wall_links` counts the obstacle links: `interpolated`,
`halfway_no_second_node` (q < ½ with no fluid cell behind) and `halfway_no_crossing`, and with
quadratic walls `quadratic`, `linear_moving_wall` and `linear_too_few_nodes`; it is `null` with
halfway walls.

## Worked example

Plane Poiseuille flow between two no-slip walls: a parabolic velocity inlet, a pressure outlet and
a periodic pair across the span, a model of our own built from commands. The centreline velocity,
the pressure gradient and the wall shear are compared with the closed form, at the automatic time
step and at a quarter of it.

| | |
|---|---|
| **Domain** | box (0, 0, 0) to (0.1, 0.002, 0.01) m: length L = 100 mm along x, gap H = 10 mm along z, 2 mm span along y; Δx = 0.5 mm, 200 × 4 × 20 = 16 000 cells |
| **Fluid** | air, ρ₀ = 1.2 kg/m³, μ = 1.8 × 10⁻⁵ Pa s; initial velocity 0.02 m/s |
| **Boundaries** | `x_min` velocity 0.03 m/s, `profile: "parabolic"` (peak U = 0.03 m/s, Re = U H/ν = 20); `x_max` pressure 0; `y_min`, `y_max` periodic; `z_min`, `z_max` walls |
| **Steps** | `Flow`: 6 s, automatic Δt; `Fine`: 6 s, `time_step` 2.0833 × 10⁻⁴ s (a quarter) |
| **Units** | m, kg, s, N, Pa |

```json
[
  {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
  {"command": "model.material.create", "params": {"name": "Air", "density": 1.2,
    "fluid": {"type": "newtonian", "viscosity": 1.8e-5}}},
  {"command": "model.fluid_domain.create", "params": {"name": "Channel", "material": "Air",
    "min": [0, 0, 0], "max": [0.1, 0.002, 0.01], "spacing": 0.0005,
    "faces": {"x_min": {"type": "velocity", "velocity": [0.03, 0, 0], "profile": "parabolic"},
              "x_max": {"type": "pressure", "pressure": 0},
              "y_min": {"type": "periodic"}, "y_max": {"type": "periodic"},
              "z_min": {"type": "wall"}, "z_max": {"type": "wall"}},
    "initial_velocity": [0.02, 0, 0]}},
  {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid",
    "domain": "Channel", "end_time": 6, "frames": 6}}},
  {"command": "model.step.create", "params": {"name": "Fine", "procedure": {"type": "fluid",
    "domain": "Channel", "end_time": 6, "frames": 6, "time_step": 0.000208333333333}}},
  {"command": "solve.fluid", "params": {"step": "Flow", "backend": "cpu"}},
  {"command": "solve.probe", "params": {"step": "Flow", "line": {"from": [0.07, 0.001, 0], "to": [0.07, 0.001, 0.01], "field": "velocity_x"}}},
  {"command": "solve.probe", "params": {"step": "Flow", "line": {"from": [0.02, 0.001, 0.005], "to": [0.08, 0.001, 0.005], "count": 7, "field": "pressure"}}},
  {"command": "solve.fluid", "params": {"step": "Fine", "backend": "cpu"}},
  {"command": "solve.probe", "params": {"step": "Fine", "line": {"from": [0.07, 0.001, 0], "to": [0.07, 0.001, 0.01], "field": "velocity_x"}}},
  {"command": "solve.probe", "params": {"step": "Fine", "line": {"from": [0.02, 0.001, 0.005], "to": [0.08, 0.001, 0.005], "count": 7, "field": "pressure"}}},
  {"command": "results.streamlines", "params": {"step": "Fine", "show": false}},
  {"command": "results.slice", "params": {"step": "Fine", "field": "velocity", "axis": "y", "position": "auto"}}
]
```

Closed form for the fully developed flow with peak U: u(z) = 4 U s (1 − s), s = z/H, so the
centreline speed is U, −dp/dx = 8 μ U/H² = 0.0432 Pa/m and each wall takes the shear force
μ (4 U/H) L W = 4.32 × 10⁻⁸ N along x (W = 2 mm the span). The centreline speed is the `max` of the
`velocity_x` line across the gap at x = 70 mm (the vertex of the parabola through the samples);
the gradient is the pressure difference between x = 20 and 80 mm on the centreline over 60 mm;
the wall force is the x component of `forces` `z_min` in the `solve.fluid` reply. Apple M4 Max,
CPU.

| Quantity | `Flow` (automatic Δt) | `Fine` (Δt/4) | Closed form | Difference (`Flow`, `Fine`) |
|---|---|---|---|---|
| `time_step`, `steps` | 8.333 × 10⁻⁴ s, 7200 | 2.083 × 10⁻⁴ s, 28 800 | | |
| `tau`, `mach` | 0.65, 0.0866 | 0.5375, 0.0217 | | |
| Centreline velocity at x = 70 mm | 0.030607 m/s | 0.029964 m/s | 0.03 m/s | +2.02 %, −0.12 % |
| −dp/dx, x = 20 → 80 mm | 0.044876 Pa/m | 0.043292 Pa/m | 0.0432 Pa/m | +3.88 %, +0.21 % |
| Wall force on `z_min`, x | 4.393 × 10⁻⁸ N | 4.270 × 10⁻⁸ N | 4.32 × 10⁻⁸ N | +1.69 %, −1.15 % |
| `mass.relative_change` | +1.55 × 10⁻² | +9.35 × 10⁻⁴ | 0 | |
| `warnings` | "the density varies by 3.1% at the end: …" | none | | |
| Wall-clock time | 2.5 s | 14.7 s | | |

![The channel's velocity magnitude on the mid-span slice (Fine step): the parabolic profile carried unchanged from the inlet on the left to the outlet on the right](../../media/manual/examples/fluid-boundary-conditions.svg)

**What to look at.** The parabolic inlet enters the flow already developed, so the slice's bands
run parallel from inlet to outlet and the profile across the gap is the parabola within 0.12 % at
the fine time step. The halfway bounce-back walls sit on the box faces: the profile's zero lies
at z = 0 and z = H, half a cell outside the first cell centres, whose speed (0.00293 m/s) is the
parabola's at s = 0.025. At the automatic time step the pressure drop along the channel
(4.46 × 10⁻³ Pa in the first cell, 0 at the outlet) is 3.1 % of the lattice's c_s² ρ₀ (Δx/Δt)² =
0.144 Pa: the density falls by that much towards the outlet, the velocity rises to keep the mass flow (0.0299
m/s at the inlet to 0.0310 m/s at the outlet on the centreline), and the gradient and the
centreline speed read 2–4 % high. A quarter of the time step raises that pressure scale 16 times (the
density warning, given above 1 %, no longer appears) and brings every quantity within 1.2 % of
the closed form.

## Verification

| Case | Reference | Measured | Tolerance | Test |
|---|---|---|---|---|
| Couette, moving wall, 16 cells | Linear profile; wall shear ±μU/H on both walls (theory) | Profile 1e-10; shear to 1e-6 | 10⁻⁶ relative | `couette_flow_is_linear_and_the_wall_shear_is_mu_u_over_h` |
| Pipe, staircase wall | Wall force = driving force (momentum balance) | | 10⁻⁶ relative | `pipe_poiseuille_on_a_staircase_wall_converges` (heavy) |
| Sphere array, periodic | Wall force = driving force at steady state | | 10⁻³ | `stokes_drag_of_a_sphere_array_matches_hasimoto` (heavy) |
| Pipe, 4/6/8/12/16 cells per radius, halfway and interpolated walls, τ = 1 | Hagen–Poiseuille (theory) | L2 halfway 4.5e-2 … 9.5e-3 (fitted order 1.01), interpolated 6.6e-3 … 6.9e-4 (order 1.65); wall force = driving force | interpolated order > 1.5, halfway < 1.3; interpolated below 0.3 × halfway on every grid | `a_coarse_pipe_is_closer_with_interpolated_walls` (8 cells); the order studies `pipe_poiseuille_converges_at_second_order_with_interpolated_walls` and, up to 32 cells, `pipe_poiseuille_orders_on_eight_grids` (both heavy) |
| Plane channel, walls 0, 0.2, 0.4, 0.6, 0.8 of a cell off the cell faces, 8/16/32 cells | The parabola (theory; Bouzidi et al.'s test) | Worst over the shifts: halfway 0.185, 0.096, 0.049 of the peak (order 0.95); interpolated 0.039, 0.0099, 0.0025 (order 1.99); both exact at shift 0 | interpolated orders > 1.8, halfway < 1.2 | `a_channel_with_walls_anywhere_in_a_cell_keeps_its_parabola` |
| Plane channel turned 26.57° (2:1) and 45° (1:1) against the grid, three wall offsets each, 8/12/16/24 cells across, the same physical offset on each grid, quadratic walls | The parabola (theory); both of Bouzidi et al.'s interpolations second order | Velocity L2 error, fitted order: 26.57° 1.98, 2.76, 2.24; 45° 2.03 at offset 0.5; 45° at offsets 0 and 0.25 0.30 and 0.57 (the linear form 0.75 and 1.80), recorded as known misses: at offset 0 a wall through cell centres leaves 168 and 172 links without a crossing on 12 and 24 cells; at offset 0.25 the 24-cell error rises, cause not found yet | order > 1.5 | `the_quadratic_rule_on_a_turned_channel_converges_at_second_order` (heavy) |
| Annular Couette: rod of radius ½ sliding along the axis of a pipe of radius 1, 6/8/12/16 cells per radius, τ = 1 | u = U ln(r/R₂)/ln(R₁/R₂); rod drag 2πμUL/ln(R₂/R₁) (theory) | L2 halfway 8.4e-2 … 3.4e-2 (order 1.02), interpolated 7.3e-3 … 1.1e-3 (order 1.98); rod drag halfway +1.5 … +14 %, interpolated within 0.11 %; the two walls' forces balance to 2e-7 | interpolated order > 1.6, halfway < 1.3; drag within 0.5 % | `a_sliding_rod_on_eight_cells_per_radius_is_closer_with_interpolated_walls`; the order studies `annular_couette_with_a_sliding_rod_converges_at_second_order_with_interpolated_walls` and, to 48 cells, `annular_couette_orders_on_seven_grids` (both heavy; 6–48 cells: orders 1.16 and 1.92) |
| Sphere array, R = 3 cells in 16³ (#798), τ = 1 | Hasimoto (1959) with Sangani & Acrivos (1982) (theory) | K halfway +11.66 %, interpolated −1.64 % | halfway > 11 %, interpolated within 2 % | `stokes_drag_of_a_coarse_sphere_array_with_interpolated_walls` (heavy) |
| Sphere array, R = 3, 6, 9 cells (16³, 32³, 48³), τ = 1 | The same | K halfway +11.7 %, +1.7 %, +2.3 % (not monotone); interpolated −1.64 %, −0.85 %, −0.32 % | interpolated within 2 % and closer at every refinement | `stokes_drag_of_a_sphere_array_with_interpolated_walls_over_radii_and_tau` (heavy, with the τ sweep above) |
| Sphere array, R = 3, 6, 9, 12 cells, linear interpolated walls, τ = 3, Λ = 3/16 (#940) | The same; reflection across the flow leaves the drag unchanged | [Drag and grid position](#sphere-drag-and-grid-position); Re ≤ 3.87e-4, Ma ≤ 1.27e-4, relative force imbalance ≤ 8.14e-5 | No halfway links; reflected drag within 1e-9 relative; Re, Ma and relative force imbalance below 1e-3 | `reflecting_a_shifted_sphere_preserves_the_interpolated_drag`, `stokes_drag_of_a_sphere_array_over_grid_phase_with_interpolated_walls` (heavy) |
| Sphere array, R = 3, 6, 9, 12, 15 cells (box side 16R/3, c = 0.0276), halfway walls, τ = 3, Re ≤ 3.5e-4, the sphere at eight places on the grid: a cell corner, a cell centre and six pseudo-random (#940) | The same | K error, corner / centre / mean of 8 (standard error) / range, in %: R = 3: +11.66 / −12.06 / +0.19 (2.35) / 23.7; R = 6: +1.66 / +0.43 / +1.35 (0.27) / 1.8; R = 9: +2.33 / −0.76 / +1.13 (0.31) / 3.1; R = 12: +0.80 / −0.17 / +0.91 (0.17) / 1.4; R = 15: +1.80 / +0.25 / +0.92 (0.15) / 1.6. Observed order of the mean error from R = 6 to 15: 0.43, 0.75, −0.04 (eight places do not settle the last). At R = 9: τ = 1 and 2 move K by at most 3.2e-7, a 27 times higher Re by 1.4e-7, 6 surface subdivisions instead of 5 by 0, Λ = 1/4 by −0.45 % and Λ = 1/12 by +1.03 % | The range over the eight places falls at least as 1/R from R = 3; at a fixed Λ, τ leaves K unchanged to the runs' transient 2e⁻¹² (Ginzburg & d'Humières 2003); Re and Ma below 1e-3; mass drift below 1e-9 | `stokes_drag_of_a_sphere_array_over_radii_and_grid_phase`, `stokes_drag_of_a_sphere_array_one_factor_at_a_time` (both heavy) |
| Round pipe from a SolidCraft design, interpolated walls, 8 and 16 cells per radius (oracle `pipe-poiseuille-interpolated-walls`) | u_max = a R²/(4ν) (theory) | −0.15 %, −0.04 % (halfway: −5.5 %, −2.1 %) | 0.5 %, 0.15 % | [Oracle results](../../oracle.md) |
| A one-cell gap, interpolated walls | The links with no second fluid cell keep halfway bounce-back and are reported | 10 of 10 | exact | `links_without_a_second_fluid_cell_keep_halfway_and_are_reported` |
| Interpolated walls with a wall model or a free surface | Refused | | | `interpolated_walls_refuse_wall_models_and_free_surfaces` |
| Parabolic inlet, uniform pressure outlet | Poiseuille profile and gradient | Profile 3.0e-4, gradient +0.07 % | 5 × 10⁻³, 1 % | `channel_with_a_parabolic_inlet_and_a_pressure_outlet_develops_poiseuille_flow` (heavy) |
| Pressure-driven channel, two uniform pressure faces | Parabola; each end at its pressure | | 3 % | `pressure_driven_poiseuille_holds_its_end_pressures` |
| The same, two convective faces | Parabola; ends at their pressures | | 3 %; ends to 10⁻³ | `pressure_driven_poiseuille_holds_its_end_pressures_with_convective_faces` |
| Edge of two pressure faces, every outflow combination | Edge cell at the outlet density; inlet corner at the inlet velocity | | 10⁻¹² | `an_edge_of_two_pressure_faces_holds_the_outlet_density` |
| Schäfer–Turek 2D-1 cut 1.5 D behind the cylinder, uniform outlet | The interior stays smooth | Outlet layer 9.2e-3 departure, interior 5.3e-3 | interior < 0.03 U (9 × 10⁻³) | `a_wake_at_a_pressure_outlet_distorts_only_the_last_layer` |
| The same, convective outlet | No step at the outlet | | inside and outlet layer < 2 × 10⁻³ | `a_wake_leaves_a_convective_outlet_without_a_step` |
| The same against a channel 1.6 long (outlet 13 D behind) | The long channel's velocity at the short one's outlet | | convective < 1 %, below half the uniform outlet's | `a_wake_at_a_convective_outlet_matches_a_long_channel` (heavy) |
| A vortex leaving through the outlet | A box 3 long the vortex never leaves | Convective reflects less | below 0.8 × the uniform outlet's | `a_vortex_leaves_a_convective_outlet_with_less_reflection` |
| A strong vortex (swirl 1.8 U) reversing the outlet flow | Stable run | Uniform outlet diverges, convective stable | | `a_strong_vortex_with_backflow_leaves_a_convective_outlet_stably` (heavy) |
| Re 100, outlet 1 D behind the cylinder, reversed outlet cells | Stable, mass conserved | | mass 1 % | `a_convective_outlet_survives_backflow_at_re_100` (and `…_with_the_regularized_collision`) |
| The same run 20 s (60 000 steps) | Stable, mass bounded | | | `a_convective_outlet_stays_stable_with_backflow_for_long` (heavy) |
| Schäfer–Turek 2D-2 (Re 100), convective outlet at 7.5 D and 21 D, D/Δx 20 | c_D,max 3.22–3.24, c_L,max 0.99–1.01, St 0.295–0.305 (benchmark) | 7.5 D: 3.356, 1.072, 0.2989; 21 D: 3.446, 1.102, 0.2984 | the two within 4 %; c_D 8 %, c_L 12 %, St 2 % of the benchmark | `schafer_turek_2d2_does_not_depend_on_the_outlet_distance` (heavy) |
| Coarse 2D-2, D/Δx 10, τ = 0.51 | Uniform outlet diverges (step 6699), convective runs 24 000 steps | St within 2 % of 0.30 | 2 % | `a_coarse_cylinder_at_re_100_runs_with_a_convective_outlet_where_the_uniform_one_diverges` (heavy) |
| A uniform stream through a characteristic outlet | The uniform outlet's run | | density and velocity 10⁻¹³ | `the_characteristic_outlet_keeps_a_uniform_stream` |
| A box's acoustic mode, 64 × 4 × 4 cells, characteristic outlet (σ 0.25) | The uniform outlet reflects it | Density RMS after 2000 steps 2.17e-8 against 4.20e-4 | below a hundredth | `the_characteristic_outlet_lets_the_box_s_acoustic_mode_out` |
| A plane pulse in a 2048-cell duct (σ 1.0 and 0.25), the reflection in time | The one-pole response of rate K/2 to the uniform outlet's reflection (Selle, Nicoud & Poinsot 2004) | Largest departure 2.28e-3 of the incident peak at both; tail rate over K/2 1.0005 (σ 1.0), 1.0054 (σ 0.25); uniform outlet 0.9928 | departure 4e-3; rate 0.5 % (σ 1.0), 2 % (σ 0.25); control 1 % | oracle case [`characteristic-outlet-reflection`](../../../tests/oracle/characteristic-outlet-reflection/) |
| A packet of sound square to a face with an absorbing layer, R 0.1 and 0.01 | The design reflection R | | the packet's area (its sum of ρ − 1) within 0.1 % of R, at a pressure and a velocity face, 20 and 40 cells | `a_layer_sends_back_its_reflection` |
| The same at 30°, layer two wavelengths wide, 24 cells per wavelength | The linear wave equations with the layer's rate: 0.0714 and 0.00545 | | 10 % | `an_oblique_wave_comes_back_as_linear_theory_has_it` |
| A uniform stream through two absorbing layers, and one started from rest under the ramp | The far field | | 10⁻¹² and 1 % | `a_stream_at_the_far_field_stays_uniform` |
| A stream through a porous zone ending at the characteristic outlet's inner cell | The steady balance u_b = u₁ + c_s (ρ₁ − ρ₀) / ρ₀ with u₁ the closure's inner velocity | 6e-16 | 10⁻⁹ | `the_characteristic_outlet_reads_the_inner_velocity_of_a_porous_zone` |
| The same box started from rest through `solve.fluid`, `outflow: "characteristic"` | The uniform outlet reflects the start-up wave | Largest pressure RMS over the last quarter (steps 1500–2000) 4.11e-4 Pa against 2.50e-2 Pa | below a twentieth | `a_characteristic_outlet_is_set_by_command_and_lets_the_start_up_wave_out` (`crates/engine`) |
| Heated channel, a powered conducting block across the middle: the lower half with a symmetry plane through the block, given the block's whole power, against the whole | The whole channel | velocity 3.6e-15 of the peak, temperature 1.0e-15 of the rise, 2 × half drag and the floor heat equal to 7 digits | 1e-12 | `a_half_channel_with_a_symmetry_plane_is_half_the_whole` |
| The same half with a slip roof, its parabola ending at the roof | The whole channel | velocity 35 % off | must miss | (same test) |
| A fan loop driven by a fan across the channel: the lower half with a symmetry plane through the fan, given the whole fan's curve, against the whole | The whole loop | 2 × half flow and the pressure rise equal to 7 digits, velocity 3e-16 | 1e-12 | `a_fan_cut_by_a_symmetry_plane_runs_on_the_whole_fans_curve` |
| The heated channel's half with the block a quarter cell short of the plane (its last cell layer on the plane), given its power | The whole channel with the block and its mirror image, each given that power | velocity 1.7e-16, temperature 6.5e-16 of the rise; `power_share` 1 | 1e-12 | `a_powered_solid_short_of_a_symmetry_plane_keeps_its_power` |
| The fan loop's half with the fan a quarter cell short of the plane | The whole loop with the fan and its mirror image as two fans | flow and pressure rise each fan's to 7 digits, velocity 3e-16; `share` 1 | 1e-12 | `a_fan_short_of_a_symmetry_plane_mirrors_into_a_second_fan` |
| Every condition on the GPU | The CPU | | [GPU backend](gpu.md) | `zou_he_channel_matches_the_cpu`, `convective_outlet_matches_the_cpu_with_a_vortex_and_backflow`, `edges_of_two_pressure_faces_match_the_cpu`, `couette_wall_forces_match_the_cpu`, `a_half_channel_on_a_symmetry_plane_matches_the_cpu` |
| Interpolated walls on the GPU: a radius-6 sphere in a periodic 24³ box, 300 steps, every collision, at rest and moving | The CPU | velocity ≤ 6.5e-6 of the peak, density ≤ 1.1e-7, skin force ≤ 4.7e-6 at rest and ≤ 1.3e-5 moving (Apple M4 Max) | 2e-5, 1e-6, 5e-5 | `interpolated_walls_match_the_cpu_fields_and_forces`, `halfway_walls_stay_halfway_on_the_gpu` |

The 20-cell staircase cylinder puts c_D,max 4–7 % and c_L,max 7–10 % above the 2D-2 benchmark (2D-1 at
this resolution: c_D 3.4 % above).

## Limitations

- Halfway walls (the default) are staircase. Interpolated walls are linear interpolation only
  (no quadratic variant), not mass conservative, their position moves with τ (keep τ⁺ ≤ 1),
  links with q < ½ and no second fluid cell keep halfway bounce-back, and they are refused with a
  wall model or a free surface. They apply to any collision, on the CPU and the GPU; the
  verification cases run the two-relaxation-time one.
- The temperature lattice and conducting solids keep halfway walls with either setting.
- Obstacles do not move: a moving wall is tangential motion of a fixed surface.
- Slip faces and symmetry planes are box faces only; obstacle faces take walls and moving walls.
- A symmetry plane's results are those of the half: they are not mirrored for display yet, and only
  the reply's `whole_model` totals stand for the whole model.
- A uniform pressure outlet distorts the last cell layer where an unrecovered wake reaches it. The
  reported speed extremes (`max_speed`, slice ranges) leave every inlet and outlet layer out for
  this reason, convective outlets included.
- Inlets and outlets reflect pressure waves unless an absorbing layer is next to them. A start from rest should raise its inlets (`inlet_ramp`). The characteristic
  outlet is partially non-reflecting, not non-reflecting: its balance is one-dimensional along the
  face's normal (oblique waves and vortices crossing it were not measured); through its pressure
  relaxation it reflects waves slower than about K / 2, |R| = K / √(K² + 4ω²); and its closure
  reflects directly about 0.23 % of an incident pulse's peak at the three measured σ values. Its |R| inside the relaxation
  band (ω ≈ K/4 to 4K) was not measured: this pulse experiment cannot resolve it before the inlet reflection returns,
  so the oracle case checks the same one-pole response in time instead. It goes on one face at
  most and steps on the CPU only, without checkpoints (refused before the solve starts).
- Where the flow comes back in through a characteristic outlet (u_b < 0), the cell keeps the
  outflow treatment: a subsonic inflow needs more prescribed waves (Poinsot & Lele 1992), which it
  does not have. A convective outlet holds reversed cells instead.
- Fans and porous zones must stay at least one cell inside the inlet and outlet layers.

## Implementation

| File | Contents |
|---|---|
| `crates/model/src/fluids.rs` | `FaceCondition`, `Profile`, `Outflow`, `SurfaceCondition`, `FluidDomain::set_boundary`, validation. |
| `crates/lbm/src/lattice.rs` | `moving_wall`: Ladd's term. |
| `crates/lbm/src/flow.rs` | `Rule`, `Link`, `Interpolation`, `bouzidi`, `WallLinks`, `OpenCell`, `Target`; `Flow::new` (links and open cells), `stream` (rules, momentum exchange), `open_boundaries`, `zou_he`, `hold_equilibrium`, `thermal_rule`. |
| `crates/lbm/src/outlet.rs` | `Outlets::convect`, `record`, `unknowns`, `backflow`; `pressure_closure` (both pressure closures); `Characteristic::advance` (the LODI balance per outlet cell). |
| `crates/lbm/src/flow.rs` (characteristic) | `Flow::characteristic_outlet`, `advance_characteristic`, `inner_cell` (the inner cell's state both closures read). |
| `crates/lbm/src/absorb.rs` | The absorbing layers: `shares` (the rates), `Absorber::far` (the far field), `LayerCell::absorb`. |
| `crates/lbm/src/reflection.rs` | `outlet_reflection`: the plane-pulse duct (`solve.outlet_reflection`). |
| `crates/model/src/steps.rs` | `WallTreatment` (`walls` on the fluid step). |
| `crates/lbm/src/voxel.rs` | `TriangleTree::nearest`: the face of each wall link; `link_fraction`, `TriangleTree::crossing`: where the surface crosses a link. |
| `crates/engine/src/cmd/define.rs` | `model.fluid_domain.boundary`. |

## References

- A. J. C. Ladd. *Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1.* J. Fluid Mech. 271:285–309, 1994. doi:[10.1017/S0022112094001771](https://doi.org/10.1017/S0022112094001771)
- M. Bouzidi, M. Firdaouss, P. Lallemand. *Momentum transfer of a Boltzmann-lattice fluid with boundaries.* Phys. Fluids 13(11):3452–3459, 2001. doi:[10.1063/1.1399290](https://doi.org/10.1063/1.1399290)
- R. Mei, L.-S. Luo, W. Shyy. *An accurate curved boundary treatment in the lattice Boltzmann method.* J. Comput. Phys. 155(2):307–330, 1999. doi:[10.1006/jcph.1999.6334](https://doi.org/10.1006/jcph.1999.6334)
- P. Lallemand, L.-S. Luo. *Lattice Boltzmann method for moving boundaries.* J. Comput. Phys. 184(2):406–421, 2003. doi:[10.1016/S0021-9991(02)00022-0](https://doi.org/10.1016/S0021-9991(02)00022-0)
- I. Ginzburg, D. d'Humières. *Multireflection boundary conditions for lattice Boltzmann models.* Phys. Rev. E 68:066614, 2003. doi:[10.1103/PhysRevE.68.066614](https://doi.org/10.1103/PhysRevE.68.066614)
- Y. Wen, Z. Zhou, C. Shu, H. Ho, J. Fan. *Galilean invariant fluid–solid interfacial dynamics in lattice Boltzmann simulations.* J. Comput. Phys. 266:161–170, 2014. doi:[10.1016/j.jcp.2014.02.018](https://doi.org/10.1016/j.jcp.2014.02.018)
- R. Mei, D. Yu, W. Shyy, L.-S. Luo. *Force evaluation in the lattice Boltzmann method involving curved geometry.* Phys. Rev. E 65:041203, 2002.
- Q. Zou, X. He. *On pressure and velocity boundary conditions for the lattice Boltzmann BGK model.* Phys. Fluids 9(6):1591–1598, 1997. doi:[10.1063/1.869307](https://doi.org/10.1063/1.869307)
- M. Hecht, J. Harting. *Implementation of on-site velocity boundary conditions for D3Q19 lattice Boltzmann simulations.* J. Stat. Mech. 2010, P01018.
- I. Orlanski. *A simple boundary condition for unbounded hyperbolic flows.* J. Comput. Phys. 21(3):251–269, 1976.
- Q. Lou, Z. Guo, B. Shi. *Evaluation of outflow boundary conditions for two-phase lattice Boltzmann equation.* Phys. Rev. E 87:063301, 2013.
- Z. Yang. *Lattice Boltzmann outflow treatments: convective conditions and others.* Comput. Math. Appl. 65(2):160–171, 2013.
- H. Xu, P. Sagaut. *Analysis of the absorbing layers for the weakly-compressible lattice Boltzmann methods.* J. Comput. Phys. 245:14–42, 2013. doi:[10.1016/j.jcp.2013.02.051](https://doi.org/10.1016/j.jcp.2013.02.051)
- M. Israeli, S. A. Orszag. *Approximation of radiation boundary conditions.* J. Comput. Phys. 41:115–135, 1981.
- A. Mani. *Analysis and optimization of numerical sponge layers as a nonreflective boundary treatment.* J. Comput. Phys. 231:704–716, 2012.
- T. J. Poinsot, S. K. Lele. *Boundary conditions for direct simulations of compressible viscous flows.* J. Comput. Phys. 101:104–129, 1992. doi:[10.1016/0021-9991(92)90046-2](https://doi.org/10.1016/0021-9991(92)90046-2)
- L. Selle, F. Nicoud, T. Poinsot. *Actual impedance of nonreflecting boundary conditions: implications for computation of resonators.* AIAA J. 42(5):958–964, 2004.
- D. H. Rudy, J. C. Strikwerda. *A nonreflecting outflow boundary condition for subsonic Navier–Stokes calculations.* J. Comput. Phys. 36:55–70, 1980.
- T. Krüger et al. *The Lattice Boltzmann Method: Principles and Practice.* Springer, 2017. doi:[10.1007/978-3-319-44649-3](https://doi.org/10.1007/978-3-319-44649-3)
- M. Schäfer, S. Turek. *Benchmark computations of laminar flow around a cylinder.* NNFM 52:547–566, 1996. doi:[10.1007/978-3-322-89849-4_39](https://doi.org/10.1007/978-3-322-89849-4_39)

- Z. Guo, C. Zheng, B. Shi. *Non-equilibrium extrapolation method for velocity and pressure boundary conditions in the lattice Boltzmann method.* Chinese Physics 11:366–374, 2002. doi:[10.1088/1009-1963/11/4/310](https://doi.org/10.1088/1009-1963/11/4/310)
