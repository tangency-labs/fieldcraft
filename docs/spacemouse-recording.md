# Recording the SpaceMouse reference set

About 5 to 8 minutes. You move the SpaceMouse; the tool writes down exactly what it sends. These
recordings become the test fixtures for FieldCraft's SpaceMouse navigation (smoothness, drift and
rest behaviour are tested against your real hand, not made-up numbers).

## Before you start

- Keep 3DxWare running. The recorder only reads; it does not disturb the driver.
- Use the same device you normally work with (the Universal Receiver and cap).
- Sit as you normally do, hand resting on the cap.
- Make sure nothing else is going on at the desk for the first take (see "rest" below).

## Run it

In a terminal at the root of your FieldCraft checkout, run:

```
cargo run -p fieldcraft-spacemouse-hid --example record
```

(To see the list of takes without a device, add `-- --list` at the end.)

The traces are written to `tests\fixtures\spacemouse-traces\` in that checkout, one `.json` file per
take, plus a `README.md` explaining the format.

## How a take works

For each take the tool shows what to do, then:

1. Press **Enter** when ready (`s` + Enter skips the take, `q` + Enter stops; takes already saved
   are kept).
2. A 3-2-1 countdown, then **GO!** and a seconds-left counter. Do the movement.
3. It prints what it saw (number of samples, the strongest push per axis). If something looks off
   it says so.
4. **Enter** keeps the take, `r` + Enter records it again. If you fumble, just redo.

To record a single take again later: `... --example record -- --take tx-slow`.

## The takes, and how to hold the device

Rest your hand lightly on the cap unless told otherwise. "Firm" means a decisive push or tilt like
you would use to fly across a model, not a gentle nudge. "Slow" is about 2 seconds per push, "fast"
is about half a second. Each movement is: push out, let it spring back to centre, push the other
way, back to centre. Do that sequence 2 times.

| Take | Seconds | What to do |
|---|---|---|
| `rest` | 5 | Hand OFF the cap. Do not touch the desk. Nothing should be recorded. |
| `tx-slow`, `tx-fast` | 12 / 8 | Push the cap sideways, right then left. |
| `ty-slow`, `ty-fast` | 12 / 8 | Push the cap forward, then pull it back toward you. |
| `tz-slow`, `tz-fast` | 12 / 8 | Press the cap down, then lift it up. |
| `rx-slow`, `rx-fast` | 12 / 8 | Tilt forward, then tilt back. |
| `ry-slow`, `ry-fast` | 12 / 8 | Tilt right, then tilt left. |
| `rz-slow`, `rz-fast` | 12 / 8 | Twist clockwise, then counter-clockwise, flat like a knob. |
| `tilt-pan` | 12 | A natural "look around": tilt and push sideways at the same time, ease off, the other way. 3 or 4 times. |
| `twitchy` | 10 | Let your hand tremble on the cap, small nervous nudges, a few accidental bumps. Be noisy on purpose. |
| `orbit` | 20 | One long, smooth, continuous circle (tilt and twist) the whole time, like orbiting a model. |
| `buttons` | 10 | Tap each button once quickly with the other hand, then hold one for about a second. No buttons on your device: just wait. |

For the single-axis takes, try to keep the other axes still. It will never be perfect and that is
fine; the leak between axes is part of what the tests need. If the tool says a different axis
dominated than expected, it is only a note: carry on, and mention it when you hand the traces over.

## When you are done

Tell the developer (or the board) that the recording is finished. Nothing is sent anywhere: the
files are only in the `tests\fixtures\spacemouse-traces\` folder of your checkout. Do not commit or
edit them by hand.

## What is in a trace

The motion samples the recorder saw, each with its time in milliseconds since the take started,
the six raw axis values and the button state, plus a row for each button press or release. The
recorder polls the device layer about every half millisecond and keeps the newest sample at each
poll, so a report that a newer one replaced between two polls is not in the trace (the `seq`
numbers show such gaps). Nothing else is recorded: no screen content, no keystrokes, no mouse
movement. The exact format is in the `README.md` next to the traces.

Using a 3D mouse in FieldCraft, its settings and the 3Dconnexion driver's buttons are covered in
the manual: [3D mouse](manual/3d-mouse.md).
