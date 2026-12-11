# RFC 0005: SolidCraft and FieldCraft inside each other

- **Status:** proposed, open for comment
- **Discussion:** [#1476](https://github.com/tangency-labs/fieldcraft/issues/1476)
- **Protocol:** [SolidCraft `docs/embedding-protocol.md`](https://github.com/tangency-labs/solidcraft/pull/30800),
  discussed on [solidcraft#30799](https://github.com/tangency-labs/solidcraft/issues/30799)
- **Scope:** FieldCraft running as a guest inside SolidCraft, FieldCraft showing SolidCraft in a
  panel, and the dependency that makes both possible
- **Out of scope here:** the protocol itself (one copy, in SolidCraft), and the copy through the CPU
  for machines where the two apps cannot share a GPU, which is ruled out

This RFC proposes how FieldCraft takes part in embedding. One app (the **guest**) runs as its own
process and draws its whole interface into GPU textures that the other app (the **host**) shows in
a panel. The shared crate, `craft-embed`, and its protocol live in SolidCraft. This RFC covers only
what FieldCraft adds.

## 1. The dependency

FieldCraft takes `craft-embed` from SolidCraft by git tag, beside the crates it already takes from
there (`Cargo.toml`: the egui crates, winit, `solidcraft-ui-kit`, `solidcraft-theme`,
`solidcraft-look`, at `v0.57.0` today). All of them move to a new tag together. The two apps then
draw with the same egui and wgpu, although the protocol does not need it: its input uses W3C key
names, not egui types.

`craft-embed` is a dependency of `apps/fieldcraft` and `crates/ui-egui` only. It builds for the
native targets; on `wasm32-unknown-unknown` the embedding code is left out (`cfg`), so the browser
build is unchanged. It brings `ash` (Linux), `windows` (Windows) and `objc2-metal` (macOS), which
are already in the tree through wgpu-hal, and one new crate, `postcard` (MIT OR Apache-2.0), for the
messages. `cargo deny` and docs/adr/0001-libraries.md are checked for it.

## 2. FieldCraft as a guest

`apps/fieldcraft/src/main.rs` builds the app in `creator(cc)` and runs it with
`eframe::run_native` at `MSAA` 4 and `DEPTH_BITS` 24. When the environment has
`CRAFT_EMBED_CHANNEL`, `main` runs the same `creator` on `craft-embed`'s guest runner instead:

- The runner opens the GPU the host names, builds an `egui_wgpu::RenderState` on it with the shared
  texture format, and gives it to `creator` in an `eframe::CreationContext`. `ModelApp::set_wgpu`
  builds the viewport's pipelines from it as it does today.
- Each frame runs `App::logic` and `App::ui` and draws egui's pass at 4x MSAA with a 24-bit depth
  buffer, resolved into the shared texture. The viewport's paint callbacks
  (`crates/ui-egui/src/gpu.rs`, `ViewportCallback`) need no change.
- `frame.winit_window()` is `None`, so the monitor refresh is skipped as it is today without a
  window; `fit_first_window` is not called.

What a guest keeps and what it leaves to the host:

| | Guest | Why |
|---|---|---|
| Autosave | kept, in the same folder, marked as a guest's | a killed guest is still recoverable |
| Crash reports | kept | a crash inside the host's panel is still FieldCraft's crash |
| Usage events | off | the host app reports its own session |
| Update checks | off | the standalone app updates; a guest never offers an install |
| 3D mouse | off | the host owns the device |
| Control server (`--control`) | kept when passed | agents drive a guest as they drive the window |
| Termination signals | kept | `kill` still closes it cleanly |
| Window title bar, monitors | none | the host owns the window |

Tool sets (protocol feature `tool_sets`) are FieldCraft's own groups. The first set is `mesh`,
`setup` (materials, loads, boundary conditions, steps), `solve` and `results`. A host that names
none gets all four. Which panels and tools each set shows is read from what
`crates/ui-egui` already has before the guest is built; no new mode is added.

## 3. FieldCraft as a host

A command, `app.embed.open { app: "solidcraft", tool_sets?: [...] }`, and `app.embed.close`, so the
menu and the agent share one path. The menu item is Geometry › Edit in SolidCraft.

- The panel is one of `crates/ui-egui`'s panels, so it docks, floats and moves to another monitor as
  the others do. A panel on another monitor sends that monitor's scale (`DisplayChanged`).
- `craft-embed`'s panel widget shows the latest frame, forwards the pointer and keyboard, and asks
  for frames only while the panel is visible.
- The command finds SolidCraft (`craft-embed`'s lookup: an environment variable, then the folder of
  FieldCraft's own executable, then the platform's installed location). When SolidCraft is missing,
  the command is refused with that reason.
- When the guest stops, the panel says why and offers to start it again.
- When FieldCraft draws at 1x on a fallback adapter, or on a backend other than the platform's
  (Metal, Vulkan, Direct3D 12), the command is refused: the two apps must share a GPU and a
  graphics API.

## 4. The same design in both apps

Later, after both directions work. FieldCraft starts SolidCraft with the model's design file. When
the user changes the geometry in the panel, SolidCraft's control channel reports `design.changed`,
and FieldCraft runs `geometry.open` with `model: "keep"`. Sets, loads and boundary conditions
follow the persistent face names, and what no longer resolves is listed as `stale`, as for any
reopened design. The host's File › Save saves both: FieldCraft its model, and the guest its design.
How the guest's control address reaches the host (in the guest's `Hello`, or as a feature of the
protocol) is decided on solidcraft#30799.

## 5. Verification

- `craft-embed`'s two-process test runs on the CI's Linux runner (lavapipe). A FieldCraft test
  starts the FieldCraft binary as a guest, asks for one frame, and checks that it arrives at the
  panel's size and is not blank.
- A change to `crates/gpu` or `crates/ui-egui`'s drawing says in its PR which real GPU it ran on,
  as for any GPU change.
- By hand, on macOS, Linux and Windows: SolidCraft in a FieldCraft panel and FieldCraft in a
  SolidCraft tab. The 3D view draws at 4x, picking a face works, typing a value works, and closing
  the host closes the guest.

## 6. Order

1. SolidCraft: protocol review, then `craft-embed` version 2 (solidcraft#30800).
2. FieldCraft: the dependency (§1), then the guest (§2). The guest can be tested from
   `craft-embed`'s stand-in host before SolidCraft hosts anything.
3. FieldCraft: the host (§3), once SolidCraft can run as a guest.
4. Both: the same design (§4).
