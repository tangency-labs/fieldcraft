# Splashes and impacts of liquid

`solve.splash` follows a liquid whose surface breaks: a dam that gives way, a tank that sloshes on a truck
or in an earthquake, a column or a drop that falls, a surge that strikes a pillar. The liquid is a set of
particles in a vertical plane, so its surface may fold, part and join, and everything is per unit of depth.

| | |
|---|---|
| **Commands** | `solve.splash` |
| **Step procedure** | none: it takes no mesh, no material and no step, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Weakly compressible smoothed particle hydrodynamics with smoothed density (δ-SPH), walls of fixed particles, kick–drift–kick in time |
| **Verified by** | `crates/solver/tests/splash.rs`: a still tank, a stretching drop, linear sloshing, the water hammer, the start of Poiseuille flow, Martin and Moyce's dam break |

A flow that stays in one piece, in three dimensions or past the design's geometry is for the lattice
Boltzmann solver's [free surface](free-surface.md).

## Synopsis

Water 1 m deep behind a dam at 0.5 m, a step in its way, and a gauge on the far wall:

```json
{"command": "solve.splash", "params": {
  "tank": ["2 m", "1.5 m"],
  "liquid": [{"low": [0, 0], "high": ["0.5 m", "1 m"]}],
  "boxes": [{"low": ["1.4 m", 0], "high": ["1.6 m", "0.2 m"]}],
  "gauges": [{"at": ["2 m", "0.1 m"]}],
  "spacing": "20 mm", "time": "1.5 s"
}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `tank` | [width, height] | — | the inside of the tank; its lower left corner is the origin |
| `lid` | true or false | false | close it above |
| `liquid` | 1 to 20 rows | — | bodies of liquid: their `low` left and `high` right corners, the `shape` (`rectangle`, or the `ellipse` in it) and their `velocity` |
| `boxes` | up to 20 rows | none | solid boxes by their `low` and `high` corners, at least 4 spacings thick |
| `density`, `viscosity` | ρ₀ > 0, μ ≥ 0 | 1000 kg/m³, 0 | the liquid's |
| `no_slip` | true or false | false | walls that hold the liquid that touches them |
| `gravity` | 0 and above | 9.81 m/s² | downwards |
| `shake` | `amplitude` A, `frequency` f | none | the tank moves along x by A (1 − cos 2πft), from rest |
| `sound_speed` | above 0 | ten times the highest speed expected | c, of the calculation (below) |
| `spacing` | above 0 | — | of the particles, at least 4 across every body; half of it takes about 8 times as long |
| `time` | above 0 | — | how long to follow the liquid |
| `gauges` | up to 50 rows | none | places (`at`) whose pressure to read |
| `rows` | 1 to 5000 | 100 | even times that the reply lists, after the start |
| `pictures` | 0 to 50 | 0 | even times at which it lists every particle, 200 000 together at most |
| `threads` | | | as for the other solvers |

A body of liquid that stands still on the floor starts with the pressure of its depth. Any other one starts
with none, as it has in free fall.

## Results

| Field | Meaning |
|---|---|
| `history` | per time: the `front` (how far right the liquid is), its `top`, its `centre` of mass, its root-mean-square `speed`, the `forces` per depth on `left`, `right`, `floor`, `lid` and `boxes`, and the `pressures` at the gauges |
| `peaks` | the greatest force on each surface, pressure at each gauge and speed, over every step and not only the times listed, each with its `time` |
| `pictures` | `time`, and the `positions`, `velocities` and `pressures` of the particles |
| `area`, `spilled` | the liquid at the start, and the share of it that went over the walls of an open tank |
| `sound_speed`, `compression` | c, and the greatest change of the density as a share of it |
| `added_viscosity` | the viscosity that the method's damping amounts to |

Places are in the tank, which may itself be shaken. The peak of an impact lasts for a few steps and depends
on the spacing and on the sound speed: compare two spacings before relying on it, and use the force over time
where the structure is slower than the blow.

## Theory

Each particle carries a mass m, and sums over its neighbours with a smooth kernel W of radius 2h, h two
spacings, stand for the integrals (Monaghan 2005; W is Wendland's C² function):

```text
dρᵢ/dt   = ρᵢ Σ (uᵢ − uⱼ)·∇W Vⱼ + δhc Σ 2 (ρᵢ − ρⱼ − ρ₀ g·rᵢⱼ/c²) (W′/r) Vⱼ
mᵢ duᵢ/dt = −Σ (pᵢ + pⱼ) ∇W VᵢVⱼ + αhcρ₀ Σ (uᵢⱼ·rᵢⱼ/r²) ∇W VᵢVⱼ + 2μ Σ (W′/r) uᵢⱼ VᵢVⱼ + mᵢ g
p        = (ρ₀c²/7) ((ρ/ρ₀)⁷ − 1)
```

**The sound speed.** With c ten times the highest speed the density changes by about 1 %, and the liquid
moves as one that does not compress (Monaghan 1994). The first instant of a flat impact is different: its
pressure is ρcu, the water hammer's, and follows the c that is given.

**Smoothing.** The δ term (Molteni and Colagrossi 2009; Fourtakas and others 2019) evens out the density,
and the α term damps sound. δ = 0.1 and α = 0.02 (Marrone and others 2011). The second acts as a kinematic
viscosity αhc/8, which falls with the spacing; the reply states it and warns when it is above the liquid's own.

**Walls** are four layers of fixed particles that take the pressure of the liquid before them, carried on by
gravity, and with `no_slip` the opposite of its velocity (Adami, Hu and Adams 2012). A wall pushes and never
pulls.

**Time.** Kick, drift, kick with steps of at most h/(4(c + u)), √(h/a)/4 and h²/(8ν) (Morris and others 1997).

## Verification

| Case | Reference | Agreement asked for |
|---|---|---|
| Water at rest | ρgH²/2 on the walls, its weight on the floor | 4 %, 3 % |
| A round drop that stretches | the ellipse's differential equation (Monaghan 1994) | 1.2 % of the long axis at 20 particles to a radius |
| A tank shaken at 0.6 of its first frequency | linear sloshing (Faltinsen 1978) | 10 % of the greatest shift of the centre of mass |
| A column that strikes the floor | ρcu for 2H/c, impulse 2mu | 7 %, 8 % |
| A viscous column between two walls | the start of plane Poiseuille flow | 4 % |
| A breaking dam, 12 particles across | Martin and Moyce (1952) | 6 % of the front's times, 0.04 of the height |

## Limitations

- A vertical plane: no flow along the depth, and none of the three-dimensional break-up of a real splash.
- No air: a pocket trapped under a wave or a plate closes without the cushion that air gives it.
- No surface tension, so a drop of a few millimetres does not hold together as it would.
- No turbulence model, and no cavitation. Where the liquid is pulled apart its particles may clump.
- The tank and the boxes are rigid, and only the whole tank moves.
- At most 400 000 particles.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/splash.rs` | `SPLASH` spec, `run` |
| `crates/solver/src/splash.rs` | `solve_splash`, `SplashInput`, `SplashResult` |

## References

- J. J. Monaghan. *Smoothed particle hydrodynamics.* Rep. Prog. Phys. 68:1703–1759, 2005.
- J. J. Monaghan. *Simulating free surface flows with SPH.* J. Comput. Phys. 110:399–406, 1994.
- H. Wendland. *Piecewise polynomial, positive definite and compactly supported radial functions of minimal degree.* Adv. Comput. Math. 4:389–396, 1995.
- W. Dehnen, H. Aly. *Improving convergence in smoothed particle hydrodynamics simulations without pairing instability.* MNRAS 425:1068–1082, 2012.
- D. Molteni, A. Colagrossi. *A simple procedure to improve the pressure evaluation in hydrodynamic context using the SPH.* Comput. Phys. Commun. 180:861–872, 2009.
- S. Marrone and others. *δ-SPH model for simulating violent impact flows.* Comput. Methods Appl. Mech. Engrg. 200:1526–1542, 2011.
- G. Fourtakas and others. *Local uniform stencil (LUST) boundary condition for arbitrary 3-D boundaries in parallel smoothed particle hydrodynamics (SPH) models.* Comput. Fluids 190:346–361, 2019.
- S. Adami, X. Y. Hu, N. A. Adams. *A generalized wall boundary condition for smoothed particle hydrodynamics.* J. Comput. Phys. 231:7057–7075, 2012.
- J. P. Morris, P. J. Fox, Y. Zhu. *Modeling low Reynolds number incompressible flows using SPH.* J. Comput. Phys. 136:214–226, 1997.
- R. H. Cole. *Underwater Explosions.* Princeton University Press, 1948.
- O. M. Faltinsen. *A numerical nonlinear method of sloshing in tanks with two-dimensional flow.* J. Ship Res. 22:193–202, 1978.
- J. C. Martin, W. J. Moyce. *An experimental study of the collapse of liquid columns on a rigid horizontal plane.* Phil. Trans. R. Soc. A 244:312–324, 1952.
