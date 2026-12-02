# SpaceMouse reference traces

Raw recordings from a real 3Dconnexion device, made with
`cargo run -p fieldcraft-spacemouse-hid --example record`. They are fixtures for the replay
tests: nothing here is processed, scaled or filtered.

One file per take (`rest`, `tx-slow`, `tx-fast`, ... `orbit`, `buttons`); `record --list` shows
the full list and what each take asks for. Re-record one take with `record --take NAME`.

## Schema

```json
{
  "format_version": 1,
  "take": "tx-slow",
  "device": {"name": "Universal Receiver", "vid": 9583, "pid": 50770},
  "full_scale_hint": 350,
  "samples": [
    {"t_ms": 12.345, "axes": [0, 0, 0, 0, 0, 0], "buttons": 0, "seq": 1}
  ]
}
```

- `device`: product name from the id table, USB vendor id and product id (decimal).
- `full_scale_hint`: raw counts a firm push peaks around on this device (350 on the SpaceMouse Wireless the reference traces were recorded on). It is
  a hint for normalising, not a hard limit; peaks can exceed it.
  The 17 takes in this folder were recorded when the recorder still wrote 250, an under-read from an
  early calibration that never pushed the cap to its stop: the measured full scale is 350 (every
  axis reaches it), the value the device layer and the motion processor use. Replays ignore this
  field.
- `samples`: every report the recorder saw, in time order.
  - `t_ms`: milliseconds since the take started (the countdown is not recorded), 3 decimals.
  - `axes`: raw signed counts `[tx, ty, tz, rx, ry, rz]` in the device frame (translation
    x, y, z then rotation x, y, z), exactly as the device layer reports them.
  - `buttons`: bit mask of pressed buttons, bit n = button n.
  - `seq`: the device layer's report counter (counts from 1 since the device connected). A gap
    between two neighbours means the recorder missed reports in between. Absent on samples that
    were added for a button press or release (see below).
- A button press or release is stored as its own sample at the time of the edge, carrying the
  newest axes if they are fresh (under 120 ms old) and zeros otherwise, with the new `buttons`
  state and no `seq`.
- The device sends nothing while the cap rests: a gap with no samples means rest. A replay
  should treat a value older than 120 ms as zero, as the live code does.
