# Shock tubes

`solve.shock_tube` follows a gas in a tube after the diaphragm between two uniform states bursts: the shock that
runs into the low pressure, the contact between the two gases behind it and the rarefaction that runs back.
With a magnetic field the gas is a plasma that conducts perfectly, and the slow, fast and rotational waves of
ideal magnetohydrodynamics join them. The gas can also spread from an axis or a centre: a vessel that bursts, a blast
in the open.

| | |
|---|---|
| **Command** | `solve.shock_tube` |
| **Step procedure** | none: it takes no model and no mesh, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Finite volumes of second order in one dimension with the HLLD flux (HLLC without a field), van Leer's limited slopes and Heun's steps |
| **Verified by** | `crates/solver/tests/shock_tube.rs`: Sod's tube and a plasma across its field against the exact solution, the pressure of a shock reflected by a wall, an oblique magnetised shock, a rotational discontinuity, Brio and Wu's tube against a finer grid, the balance of mass and energy; Noh's implosion and Sedov's explosion |

## Synopsis

Air at 10 bar and 1 bar in a closed tube 2 m long, with a gauge at the right end:

```json
[
  {"command": "solve.shock_tube", "params": {
    "left": {"density": "11.6 kg/m³", "pressure": "10 bar"},
    "right": {"density": "1.16 kg/m³", "pressure": "1 bar"},
    "length": "2 m", "duration": "3 ms", "ends": "closed", "gauges": ["2 m"]}}
]
```

The shock runs at 558 m/s with 2.85 bar behind it, reaches the end after 1.8 ms and leaves 7.01 bar there as it
goes back.

A sphere of 0.1 m radius with air at 100 bar that bursts in the open, felt 1 m from its centre:

```json
[
  {"command": "solve.shock_tube", "params": {
    "symmetry": "sphere",
    "left": {"density": "116 kg/m³", "pressure": "100 bar"},
    "right": {"density": "1.16 kg/m³", "pressure": "1 bar"},
    "length": "1.5 m", "diaphragm": "100 mm", "duration": "3 ms", "gauges": ["1 m"]}}
]
```

The shock has 2.7 bar behind it at 0.35 m and 1.5 bar at 1 m, which it reaches after 1.8 ms: it weakens as it spreads, where a
tube's keeps its strength.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `left`, `right` | `density`, `pressure`, `velocity`, `magnetic_field` | — | the gas on each side at the start; at rest and without a field when the last two are left out |
| `heat_ratio` | above 1, at most 10 | 1.4 | the ratio of the specific heats, γ |
| `length` | positive | — | the tube's length |
| `diaphragm` | inside the tube | the middle | where the two states meet, from the left end |
| `duration` | positive | — | the time to follow the gas for |
| `ends` | `open`, `closed` | `open` | whether the gas flows on through the ends or meets walls |
| `symmetry` | `plane`, `cylinder`, `sphere` | `plane` | whether the gas moves along a tube, or away from an axis or a centre |
| `gauges` | up to 20 positions | none | places whose state is given over time |
| `history_points` | 2 to 10 000 | 100 | about how many readings each gauge gives |
| `cells` | 10 to 100 000 | 1000 | cells along the tube |
| `points` | 2 to 10 000 | 200 | most places at which the final state is given |

X is along the tube. The magnetic field along it must be the same on both sides, because field lines do not end.

With the symmetry of a cylinder or a sphere, `left` is inside and `right` outside, and `diaphragm`, `length` and all
positions are radii. Nothing crosses the axis or the centre, so `ends` is about the outer end only. There is no magnetic
field and no velocity but along the radius.

The reply gives the final `position`, `density`, `pressure`, `velocity` and, for a plasma, `magnetic_field`; the
`gauges` with their `time`, `pressure`, `density` and `velocity`; the `speeds` of `sound`, of `alfven` and `fast`
waves in the two states at the start; `waves_at_ends`, whether a wave has got to the left and the right end (a change of the end's state by a small share
of its size: a wave too weak to make that change is not seen, so `false` is not proof that none came); and the
number of `steps`. Where an open end has been reached, the tube beyond it is taken to go on with the end's
own state.

## Theory

The gas is ideal, without viscosity or heat conduction, and follows (Goedbloed and Poedts 2004)

```text
∂ρ/∂t + ∂(ρu)/∂x = 0
∂(ρv)/∂t + ∂(ρu v + (p + B²/2μ₀) eₓ − Bₓ B/μ₀)/∂x = 0
∂E/∂t + ∂((E + p + B²/2μ₀) u − Bₓ v·B/μ₀)/∂x = 0
∂B/∂t + ∂(u B − Bₓ v)/∂x = 0
```

with E = p/(γ − 1) + ρv²/2 + B²/2μ₀. Without a field these are Euler's equations. Bₓ never changes.

Away from an axis (d = 2) or a centre (d = 3) the divergences are ∂(x^(d−1)F)/x^(d−1)∂x, but for the pressure's part of
the momentum, which stays ∂p/∂x (Toro 2009, §1.6.3). The cells are then shells of their true volume, so mass and energy
are kept there too, and a gas at rest stays at rest.

The flux between two cells is that of the HLLD solver (Miyoshi and Kusano 2005), which keeps contacts, tangential
and rotational discontinuities sharp. The states at the cells' sides come from van Leer's limited slopes of ρ,
v, p and B, and the time steps are Heun's, of 0.4 of a cell for the fastest wave. The mass, the momentum and the energy
are kept to round-off along a tube, up to the fluxes through open ends: mass, momentum and energy can leave the modelled
domain there. Away from an axis or a centre the mass and the energy are still kept to round-off, up to the boundary fluxes, but the
momentum gains the pressure source above, so its total changes by that source as well as by the boundary fluxes. A shock is two or three cells wide, and contacts widen slowly.

Refining the cells lowers the mean error of a solution with jumps in it, but the rate depends on the case and is not
guaranteed to halve with each doubling. Sod's tube on 400 cells is within 0.0016 of the exact density on average, the
density at the start being 1 on the left.

Noh's implosion, a cold gas falling on an axis or a centre, has on 400 cells the density behind its shock within 0.7 %
and 1.9 % of 16 and 64 times that at the start. Sedov's point explosion has its shock within a cell of its exact radius on 200.

## Limitations

- One dimension: no boundary layers on the tube's wall, no burst of the diaphragm that takes time.
- One gas with one ratio of specific heats on both sides, and no reactions.
- The plasma has no resistance, and the ions and the electrons share one temperature.
- In a cylinder or a sphere the few cells round the centre can have a wrong density where a shock starts or turns there (up to
  2.5 times the exact one in Noh's implosion on 200 cells); their pressure stays within a few percent.
- A blast in the open meets no ground and no wall: a surface that faces it feels the reflected pressure, which is higher.
- No closed ends with a field along the tube.
- Waves slower than a tenth of the speed of light: the equations are not relativistic.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/shock_tube.rs` | `SHOCK_TUBE` spec, `run` |
| `crates/solver/src/shock_tube.rs` | `solve_shock_tube`, `TubeInput`, `Symmetry`, `GasState`, `TubeResult` |

## References

- T. Miyoshi, K. Kusano. *A multi-state HLL approximate Riemann solver for ideal magnetohydrodynamics.* J. Comput. Phys. 208:315–344, 2005.
- B. van Leer. *Towards the ultimate conservative difference scheme II.* J. Comput. Phys. 14:361–370, 1974.
- C.-W. Shu, S. Osher. *Efficient implementation of essentially non-oscillatory shock-capturing schemes.* J. Comput. Phys. 77:439–471, 1988.
- J. P. Goedbloed, S. Poedts. *Principles of Magnetohydrodynamics.* Cambridge University Press, 2004.
- M. Brio, C. C. Wu. *An upwind differencing scheme for the equations of ideal magnetohydrodynamics.* J. Comput. Phys. 75:400–422, 1988.
- G. A. Sod. *A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws.* J. Comput. Phys. 27:1–31, 1978.
- E. F. Toro. *Riemann Solvers and Numerical Methods for Fluid Dynamics.* 3rd ed., Springer, 2009.
- W. F. Noh. *Errors for calculations of strong shocks using an artificial viscosity and an artificial heat flux.* J. Comput. Phys. 72:78–120, 1987.
- L. I. Sedov. *Similarity and Dimensional Methods in Mechanics.* Academic Press, 1959.
- J. R. Kamm, F. X. Timmes. *On efficient generation of numerically robust Sedov solutions.* Los Alamos National Laboratory, LA-UR-07-2849, 2007.
- H. W. Liepmann, A. Roshko. *Elements of Gasdynamics.* Wiley, 1957.
