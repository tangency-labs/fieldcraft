# Rotor dynamics

`solve.rotor` computes the natural frequencies of a shaft while it turns. The gyroscopic moments of
the shaft and its disks split each bending mode into a forward whirl, which rises with the speed, and
a backward one, which falls. Over a range of speeds that is the data of a Campbell diagram; where a
frequency meets the speed, or a multiple of it, is a critical speed.

| | |
|---|---|
| **Command** | `solve.rotor`, on a `frequency` step; the result comes in the reply and is not stored |
| **Rotating** | round Timoshenko beams and point masses with inertia, on one axis |
| **Standing still** | everything else: springs, dashpots, and housings of any element |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | gyroscopic matrix in the resting frame (Nelson & McVaugh 1976), reduced to the modes at rest, dense eigenproblem per speed (Golub & Van Loan 2013, ch. 7) |
| **Verified by** | `crates/solver/tests/rotor.rs` |

## Synopsis

```json
[
  {"command": "model.mass.create", "params": {"name": "disk", "target": {"set": "hub"},
    "mass": "10 kg", "inertia": ["0.1125 kg·m²", "0.0565 kg·m²", "0.0565 kg·m²", 0, 0, 0]}},
  {"command": "model.step.create", "params": {"name": "Modes",
    "procedure": {"type": "frequency", "modes": 6}, "boundary_conditions": ["bearings"], "loads": []}},
  {"command": "solve.rotor", "params": {"step": "Modes", "rotating": "shaft",
    "axis": {"point": [0, 0, 0], "direction": [1, 0, 0]},
    "speeds": {"from": 0, "to": "12000 rpm", "count": 41}, "orders": [1, 2],
    "operating": {"from": "4000 rpm", "to": "6000 rpm"}}}
]
```

Put the hub's node in the `shaft` set too: a mass that is not in the rotating set does not spin, and
the reply warns when one has inertia.

## Equations

In the resting frame, small motions about a steady speed Ω obey

M ü + (C + Ω G) u̇ + K u = 0.

A disk of polar moment I_p about the axis **a** that tilts at the rate **θ̇** needs the moment
I_p Ω **θ̇** × **a**. G collects these. It is skew-symmetric, so it changes the frequencies and
neither adds nor removes energy. C holds the dashpots.

The problem is reduced to the lowest modes at rest (`basis`, by default three per mode asked for and
at least 24). This is an approximation. `basis_change` in the reply is the largest relative change of
a frequency between two thirds of those modes and all of them; raise `basis` when it is too large.

## Reply

- `speeds`, and `modes`: each mode followed over the speeds by its shape, with one entry per speed.
  - `frequency` is the damped natural frequency.
  - `damping` is the damping ratio; it is negative when the mode grows.
  - `whirl` is `forward`, `backward` or `none` (a motion in a plane, along the axis or about it);
    null at rest.
  - `orbits`, for the nodes asked for, are half the length and width of each node's ellipse,
    relative to the largest of the rotor. The width is negative against the spin.
- `critical_speeds`: where a frequency meets an order of the speed, found by solving again at
  intermediate speeds, so they do not depend on `count` as long as each crossing lies between two
  speeds. `margin` is the distance from the operating range relative to its nearer end, 0 inside it.
- `unstable`: the first of the speeds at which each growing mode does; `diverges_at`: the first at
  which a motion grows without oscillating.

An undamped backward whirl of a rotor on equally stiff bearings is not excited by unbalance; its
crossings are listed all the same, with their direction.

## Limits

- The rotor must look the same at every angle: round sections, disks with equal moments across the
  axis. Other shapes make the equations periodic in time and are refused.
- Solids, shells and Euler–Bernoulli beams do not spin yet.
- Damping inside the rotor, which turns with it, is refused. Bearings whose stiffness
  depends on the speed or couples two directions are not available.
- The spin's own stiffening (centrifugal tension) is left out.

## References

- H. D. Nelson, J. M. McVaugh, The Dynamics of Rotor-Bearing Systems Using Finite Elements,
  *J. Eng. Ind.* 98(2):593–600, 1976.
- G. Genta, *Dynamics of Rotating Systems*, Springer, 2005.
- F. Tisseur, K. Meerbergen, The Quadratic Eigenvalue Problem, *SIAM Review* 43(2):235–286, 2001.
- G. H. Golub, C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins, 2013.
