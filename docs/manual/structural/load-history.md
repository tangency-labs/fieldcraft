# Load history check

A contact force from a mechanism, a drop test or another solver arrives as numbers against time,
and the numbers can mean three things: the impulse each interval delivers, the mean force over the
interval, or the force at an instant. Averaging it on a coarser output grid can hide a short load
or move it across an interval's boundary. `model.load_history.check` reads such a history for one
contact at one fixed point and replies the linear and the angular impulse it carries, what it does
not cover, and what is left of it on another time grid. It changes nothing: no load, no amplitude
and no step is made.

| | |
|---|---|
| **Command** | `model.load_history.check` (a query: not journalled) |
| **Method** | J = ∫ F dt; H = (p − o) × J + ∫ M dt about a fixed origin o, exact on straight segments (Peraire & Widnall, MIT 16.07 *Dynamics*, impulse and angular impulse) |
| **Verified by** | `crates/engine/src/impulse.rs` and `crates/engine/src/cmd/impulse.rs` (unit tests against hand calculations) |

## Synopsis

```json
{"command": "model.load_history.check", "params": {
  "source": "stop.csv, run 3", "forces_on": "Bracket", "reaction_on": "Stop",
  "point": ["0.2 m", 0, 0], "origin": [0, 0, 0],
  "history": {"type": "impulse", "assume_uniform": true, "intervals": [
    {"start": 0, "end": "1 ms", "impulse": [0, "2 N*s", 0]},
    {"start": "1 ms", "end": "4 ms", "impulse": [0, "3 N*s", 0]}]},
  "grid": [0, "2 ms", "4 ms"]}}
```

The totals are +5 N·s along Y and +1 N·m·s about Z. On the 2 ms grid the mean forces are 1500 N and
1000 N; the totals stay, and the force's centroid moves from 1.7 ms to 1.8 ms.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `source` | text | required | Where the history comes from, repeated in the reply. |
| `forces_on` | text | required | The body the numbers act on. |
| `reaction_on` | text | required | The other body of the contact. |
| `report_on` | one of the two | `forces_on` | The body the reply is about; the other one reverses every sign. |
| `point` | [x, y, z] | required | The fixed point the force acts at. |
| `origin` | [x, y, z] | [0, 0, 0] | The fixed point the angular impulse is about. |
| `history.type` | `impulse` \| `mean_force` \| `samples` | required | What the numbers are. |
| `history.intervals` | `{start, end, impulse, angular_impulse?}` or `{start, end, force, moment?}` | required for `impulse` and `mean_force` | Intervals in time order, without overlaps, at most 10 000. `angular_impulse` and `moment` are a free couple at the point. |
| `history.assume_uniform` | true \| false | false | `impulse` and `mean_force` only: the force is uniform in each interval. A grid boundary inside an interval needs it. |
| `history.points` | `{time, force, moment?}` | required for `samples` | The force at rising instants, two or more. |
| `history.interpolation` | `linear` \| `hold` | required for `samples` | Straight lines between samples, or each held to the next (the last one ends the history). |
| `grid` | rising times | none | The boundaries of the intervals to average on, at most 10 001. |

Forces and points are in the model's fixed axes. Numbers are in the display units, or carry their
own; the reply names its units.

## Reply

- `total` over `range` (the grid's, else the history's): `linear_impulse` and `angular_impulse`.
- `coverage`: `complete`, the time `covered` and the `gaps`. A gap is unknown, not zero force.
- `centroid`: ∫ t F dt / ∫ F dt, for a force that keeps one direction over a range the history
  covers, when the force inside its intervals is known; else null.
- `averaged`, with a grid: the `cells`, each with its impulse and, when the history covers all of
  it, its `mean_force` and `mean_moment` about the origin; their `total`, its `difference` from the
  history's, their `centroid`; and `outside`, the impulse beyond the grid. The `total` and the `difference` leave out a partially covered
  cell: its known impulse is reported in the cell, not in the total.

## Limits

- One contact at one fixed point: a sliding contact, or a body that turns, needs its histories
  given at a fixed point and in fixed axes first.
- Equal impulses do not mean an equal response: a mean force has no peak, and a structure answers
  to the pulse's shape when its periods are near the pulse's length.
- An impulse without a duration is no interval, so it gives no force.
