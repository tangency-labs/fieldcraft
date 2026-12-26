# Bolted joints: strength, separation and slip

`results.bolt_check` answers what a stress plot around a bolt hole does not: does the bolt break,
does the joint open, does it slip, and is the smallest preload still enough after scatter and
settling. It applies the formulas of NASA-STD-5020B to loads you give per bolt. It reads no result
and changes nothing.

| | |
|---|---|
| **Command** | `results.bolt_check` |
| **Step procedure** | none: the loads are given |
| **Solver** | hand formulas in `crates/fem/src/bolted_joint.rs` |
| **Method** | NASA-STD-5020B, *Requirements for Threaded Fastening Systems in Spaceflight Hardware* (2021) |
| **Verified by** | `crates/fem/src/bolted_joint.rs` tests; `crates/engine/src/cmd/bolt_check.rs` tests |

## Synopsis

```json
{"command": "results.bolt_check", "params": {
  "loads": [{"name": "B1", "tension": "8 kN", "shear": "6 kN"}],
  "preload": {"nominal": "20 kN", "scatter": 0.25, "tool": [0.95, 1.05], "settling": 0.05},
  "joint": {"load_introduction": 0.5, "stiffness_ratio": 0.2, "threads_in_shear": true},
  "allowable": {"tension": "40 kN", "shear": "24 kN", "source": "bolt data sheet"},
  "factors": {"fitting": 1.15, "ultimate": 1.4, "separation": 1.2}}}
```

The numbers are an illustration, not a real bolt. **Allowable loads and factors are yours**:
FieldCraft ships none.

**The load must be the right one.** `tension` is the load that pulls the joint apart at the bolt,
not the force in a bolt that already shares it with the clamped faces: the formulas work out that
sharing themselves.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `loads` | `[{"name", "tension", "shear"}, …]` | required | Each bolt's limit loads (forces). A negative tension is compression and counts as none. `shear` is the size of the shear force. |
| `preload.nominal` | force above 0 | required | P_nom, what the bolts are tightened to. |
| `preload.scatter` | 0 up to 1 | required | Γ, the preload's scatter: 0.25 is ±25 %. |
| `preload.tool` | [lowest, highest] | [1, 1] | c_min and c_max, the tolerance of the tightening parameter: a torque of 40 ± 2 is [0.95, 1.05]. |
| `preload.settling` | 0 up to 1 | 0.05 | The fraction the smallest preload loses as the surfaces settle. 0.05 is the standard's value for all-metal parts. |
| `preload.loss`, `preload.gain` | force | 0 | What the smallest preload loses, and the largest gains, in service (creep, temperature). |
| `joint.load_introduction` | 0 to 1 | required | n, where the load enters the clamped parts. |
| `joint.stiffness_ratio` | 0 up to 1 | required | φ = k_b / (k_b + k_c). |
| `joint.threads_in_shear` | true \| false | required | Whether the threads, not the full shank, lie in the shear plane. |
| `joint.friction` | above 0 | none | μ between the clamped parts. Given together with `factors.slip`; without them slip is not checked. |
| `allowable.tension`, `allowable.shear` | force | tension required | The bolt's allowable ultimate loads. Shear is required when a bolt carries shear. |
| `allowable.source` | text | none | Where they come from, repeated in the reply. |
| `factors` | 1 or more | `slip` optional | `fitting` on every load, `ultimate` for strength, `separation`, `slip`. |

## Theory

| Quantity | Formula | Equation |
|---|---|---|
| Largest and smallest initial preload | c_max (1 + Γ) P_nom, c_min (1 − Γ) P_nom | 3, 4 |
| Largest and smallest preload in service | plus the gain; less settling and loss | 1, 2 |
| Bolt force while the joint is closed | P_p + n φ P_t | 8, 9 |
| Load that opens the joint, P′_sep | P_p,max / (1 − n φ) | 11 |
| Load that breaks the bolt in a closed joint, P′_tu | (P_tu − P_p,max) / (n φ) | 10 |
| Tension margin, joint opens first | P_tu / (FF FS_u P_tL) − 1 | 6 |
| Tension margin, bolt breaks first | P′_tu / (FF FS_u P_tL) − 1 | 7 |
| Shear margin | P_su / (FF FS_u P_sL) − 1 | 14 |
| Tension with shear, threads in the shear plane | s^1.2 + t² ≤ 1 | 22 |
| Tension with shear, shank in the shear plane | s^2.5 + t^1.5 ≤ 1 | 20 |
| Separation margin | P_p,min / (FF FS_sep P_tL) − 1 | 19 |
| Slip margin, bolt by bolt | μ P_p,min / (FF FS_slip (P_sL + μ P_tL)) − 1 | 86 |

Here s and t are the shear and tensile loads times FF FS_u over their allowable loads. The largest
preload decides strength, the smallest separation and slip.

The sum for tension with shear is no margin of safety. The reply gives it as `interaction`, and as
`combined` the margin a − 1, with a the factor both loads can grow by together until the sum is 1.

A margin of zero or more holds. A check that a bolt's loads do not call for is left out of its
`margins`: no tension, no separation margin. If the largest preload alone reaches the allowable
tensile load, the bolt does not hold at any load, and a warning says so.

The reply warns about a friction coefficient above 0.10 (allowed without a test only for clean, bare
metal, up to 0.20: TFSR 14) and about settling below 5 %.

## Verification

- A worked example (issue #1784), every number by hand from the equations.
- A bolt that breaks before its joint opens: Eq. 7 instead of Eq. 6, and both equal on the border.
- Both sets of exponents, and the combined margin going over into the plain ones as one load vanishes.
- No load, compression, an open joint, an overtightened bolt, and numbers that make no sense.

## Limitations

- The loads are typed in. Reading them from solved bolts is a later step.
- Metal bolts under static load, without bolt bending. Yield, thread stripping, bearing and tear-out
  of the plates, gaskets and fatigue are not checked; the reply lists them in `not_checked`.
- The smallest preload is one bolt's (Eq. 4). The standard lets slip and uncritical separation average
  the scatter over the joint's bolts (Eq. 5), which is less strict.
- Slip is checked bolt by bolt, not for the joint as a whole (Eq. 84).

## References

- NASA-STD-5020B, *Requirements for Threaded Fastening Systems in Spaceflight Hardware*, NASA, 2021:
  <https://standards.nasa.gov/sites/default/files/standards/NASA/B/0/2021-08-06-nasa-std-5020b_final.pdf>
