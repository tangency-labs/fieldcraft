# FieldCraft in the browser

`apps/fieldcraft-web` runs the desktop app's interface (`fieldcraft_ui_egui::ModelApp`) in a web
page through eframe's web runner, drawing with WebGPU where the browser has it and WebGL2
otherwise. The engine, the meshers and the solvers are the same code, compiled to
`wasm32-unknown-unknown`.

Live: <https://tangency-labs.github.io/fieldcraft/app/>, deployed with the documentation site from each release (a push to `main`,
`.github/workflows/pages.yml`).

## Run it locally

```sh
rustup target add wasm32-unknown-unknown
cargo install --locked trunk          # or a release binary from github.com/trunk-rs/trunk
cd apps/fieldcraft-web
trunk serve                           # http://127.0.0.1:8790, rebuilt on every change
trunk serve --release                 # as deployed (optimised, wasm-opt)
trunk build --release                 # the site in dist/web, as Pages gets it
```

Trunk fetches the matching `wasm-bindgen` and `wasm-opt` itself.

Address flags: `?sample` (or `?sample=cantilever`, `?sample=impact`) opens a sample; `?webgl`
draws with WebGL2 even where WebGPU is available.

CI keeps the crate compiling for the browser: `cargo xtask wasm` (part of `cargo xtask ci`)
checks `fieldcraft-web` with the library crates, and `pages.yml` builds the whole site with
Trunk on every merge to `develop` that touches code, without deploying it.

## What works

Everything that runs on a model: opening samples, opening SolidCraft designs and CAD files and importing triangle
meshes, every mesher, materials, sections, steps, loads and boundary conditions, the implicit,
explicit and lattice Boltzmann solvers, the results display (contours, deformed shape, probe,
reaction sums), undo and redo, the command search, and writing Abaqus, Nastran
and LS-DYNA decks. The solvers run on one thread in the browser; `fieldcraft-parallel` gives the
same numbers for any thread count (docs/adr/0001), so results are the desktop's.

The browser has no file system the app can reach, so files live in the page
(`fieldcraft_io::fs` keeps them in memory) and the host services move them in and out:

| Desktop | Browser |
|---|---|
| File › Open, a native picker | The browser's file picker; pick a model together with the design and meshes it refers to |
| Drag and drop | Drop files on the page; drop a model together with its geometry files |
| Save, Save As | The `.fc` file is downloaded (each save downloads it again) |
| Write Deck | The deck is downloaded |
| Autosave to the recovery folder, File › Recover… | Autosaves are kept in the browser's local storage; a page closed or crashed with unsaved changes offers them at the next visit (File › Recover…) |
| Leaving with unsaved changes asks first | The browser's "leave site?" prompt |
| Recent files | This visit's files only |
| Help › Check for Updates installs a new release (docs/updates.md) | A new deployment shows **Reload to update** in the status bar |

A `.fc` model refers to its design and meshes by path. Paths in the model's own folder
are stored relative to it, so picking or dropping the model with those files opens them again; a
model whose geometry is elsewhere opens without it and says so in a message in the view.

## What doesn't

- **Solves and opens block the page while they run.** The meshers run in a Web Worker (below);
  a solve, opening a model, sample or design, and the imports still show their progress first,
  then run on the page's thread, and the page stops responding until they finish. Cancel does
  nothing once they run.
- **No control channel or MCP bridge**: a page cannot listen on a socket. Agents use the desktop
  app or `fieldcraft-cli mcp`.
- **Autosave space is small**: local storage holds a few megabytes per site, so the autosave of a
  large mesh may not fit; a message in the view then says so, and saving (a download) keeps the work.
- **Two tabs share one store**: a tab offers the autosave of another FieldCraft tab that is still
  open as recoverable (recovering it opens a copy).
- **A lost GPU is not recovered**: if the browser takes the graphics device away, reload the page
  (unsaved work is in the autosave).
- **Download size**: about 26 MB of WebAssembly (10 MB compressed), loaded once per release.

## Jobs in a Web Worker

The desktop runs every long command as a job on a thread of its own, on a copy of the session it
then takes back. The browser gives the page one thread and, without cross-origin isolation (which
GitHub Pages cannot set up), no `SharedArrayBuffer`, so threads cannot share the session. The
meshers (`mesh.tet.generate`, `mesh.hex.*`, `mesh.node.relax`) run instead in a dedicated Web
Worker (`apps/fieldcraft-web/src/jobs.rs`, `job_worker.rs`, `job-worker.js`): the page sends it
its own wasm-bindgen script and compiled `WebAssembly.Module`, so nothing is downloaded or
compiled twice, and the app's `main` sees it runs in a worker and runs the job. The page keeps
drawing, with the progress toast and its Cancel, and so does a host page that docks FieldCraft.

Only bytes cross (`fieldcraft_engine::job`). In: the session's `.fieldcraft` package, with every
geometry file it is built on embedded except the designs a docking host gave, which go by their
bytes and open with the same trust; the display units and work caps; the command and its
parameters. The worker opens it through the loader `file.open` uses (which restores the design
from its source and re-applies the model's partitions) and runs the command as the desktop does.
Out: the command's reply and the model it left, as a file stores it (the definition as JSON, the
mesh binary). The window commits that through the same bookkeeping as any command
(`Session::execute_done`: undo step, journal, revision, results, crash journal), keeping its own
design, so undo works as on the desktop. A whole session cannot cross: a design has no byte form
but its source and the model, revisions are numbered per process, and the undo history holds whole
models. So the worker refuses a command that changes the design, surfaces or sources.

The worker sends the job's progress at most once a frame and the window shows it in the job's own
`Progress`. Cancel terminates the worker: the window's session was never touched, so the model is
as it was. Each job starts a worker of its own.

## Docked in SolidCraft's page

In an `iframe` of an accepted host page (SolidCraft's web app, `https://app.solidcraft.io`), the
page asks its parent for the docking's port and token and speaks the docking protocol over it
(SolidCraft's `docs/docking-protocol.md`, "Transport › Web"); a message from any other window or
origin is ignored. A build for a local pair of servers accepts other hosts with
`FIELDCRAFT_DOCK_HOSTS` (space-separated origins, set when building); the page's own address never
adds one. The protocol asks that the page be served with `Content-Security-Policy:
frame-ancestors <host origins>`, which GitHub Pages cannot send: until FieldCraft is served from
a host that sets headers, any site can frame the page, though only an accepted host gets the
port.

The host can move FieldCraft into a browser window of its own and back ("Session › Undocking"):
the new page, opened by the host, asks its opener instead of its parent, and the page it leaves
sends it the model (with its results) and the page's files over a channel the host brokers. The
undo history does not move: it starts fresh in the new window, and the status line says so. A
job running (a solve, a mesh) keeps FieldCraft where it is until it ends. Closing
FieldCraft's own window ends its docking; the work stays in that window's autosave.

## Requirements

A current Chrome, Edge, Firefox or Safari with WebGPU or WebGL2 and graphics acceleration turned
on. Without either the page says so instead of starting.
