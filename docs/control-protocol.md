# Control protocol

`fieldcraft --control PORT` (or `FIELDCRAFT_CONTROL_PORT=PORT`) listens on `127.0.0.1:PORT` for
JSON lines. Each request is one line `{"id": …, "method": "…", "params": {…}}`; each reply is one
line `{"id": …, "ok": true, "result": …}` or `{"id": …, "ok": false, "error": "…"}`. Requests are
handled on the UI thread between frames; pointer and keyboard input is injected as real egui
events, one pointer event per frame. The protocol has the same shape as SolidCraft's.

```text
fieldcraft --sample --control 7070          # or --sample cantilever | impact
{"id":1,"method":"engine.execute","params":{"command":"model.info","params":{}}}
→ {"id":1,"ok":true,"result":{"elements":{"hex8":64,"tet4":162},"nodes":199}}
{"id":2,"method":"ui.render","params":{"path":"/tmp/model.png","width":900,"height":600}}
```

The channel is untrusted input. A request line may be at most 16 MiB; a longer one is answered
with `{"ok": false, "error": "request too large"}` and the connection is closed, as are
connections that send eight lines that are not JSON. At most 16 connections are served at once,
at most 64 queued requests run per frame so a flood cannot starve drawing, and a request the UI
thread has not answered within 60 seconds gets `{"ok": false, "error": "timeout"}` (a solve, a
mesher or an open is a job, answered when it ends however long it runs: see [Jobs](#jobs)). Numbers are
checked and clamped (drag steps, wheel lines, window size); `ui.render` refuses an image size out of range.

## Engine

| Method | Params | Result |
|---|---|---|
| `engine.execute` | `command`: command id, `params`: JSON object, `wait?` (default true) | the command's result; a solve, a mesher, an open or `results.path` sampling/export runs as a [job](#jobs) |
| `job.status` | — | `job`: the running job (`title`, `command`, `elapsed` seconds, `progress` `{step: {name, index, count}, stage, done, total}`, `fraction` 0–1 when bounded, `line` as the window shows it, `live`, `cell_steps_per_second`, `ns_per_cell_step` and `eta` once the run reports steps), or null. `live` is what a fluid solve shows while it runs, in SI (each series and fact names its `quantity`): `time`, `end_time`, `steps`, `total_steps`, `cells`, `device`, `series` (`{id, label, quantity, stride, points: [[t, v]]}`, at most 2048 points each, thinned deterministically by doubling the stride), `facts` (`{id, label, value, quantity}`), `warnings` (`{time, text}`), `stop` (`{reason, time, detail}`) and `preview` (`{field, time, revision}`) |
| `job.preview` | `revision` (optional) | the running job's field preview `{field, time, revision, labels, values}` (one value per model element `labels`), or `{revision, same: true}` when `revision` is the current one, or `{preview: null}` when the run shows none |
| `job.wait` | — | the running job's result when it ends (null `job` when none runs) |
| `job.cancel` | — | cancels the job (`cancelled`: what it was): its solver or mesher stops at its next increment, time step, supernode or refinement pass and what it made is dropped; the model stays as it was and every request waiting for it gets `{"ok": false, "cancelled": true}` |
| `engine.script` | `commands`: `[{command, params}, …]` | stops at the first error; `journal`: commands that changed the model so far |
| `engine.commands` | — | every command: `id`, `label`, `params` (the parameter documentation), `schema` (its parameters as JSON Schema) and `requires` (what the session must hold before it runs: `design`, `geometry`, `nodes`, `mesh`, `analysable`, `material`, `step`, `result`, …; `engine.execute` of a command missing one fails without doing anything, naming each missing piece and its toolbar entry) |

Commands never open forms or file pickers when run this way. `fieldcraft-cli commands` prints the
same registry. `file.sample {name}` opens a sample (`parts`, `cantilever`, `impact`) and
`solve.run {}` solves every step; the Results workspace comes up when a result appears (a static step with its contours on the undeformed shape: `results.deformed {}` shows the deformed shape). The
ribbon follows the commands run here, as it does for scripts, MCP, the command search and the
browser: a command that changes the model or the results display brings the tab where its
toolbar entry lives (Mesh for `mesh.*`; Materials, Loads, Interactions, Steps… for `model.*`; Steps
for `solve.static`; View for `results.contour`), as a click there would. Queries (`model.check`, `mesh.quality`…) and the Tools tab's
commands (files, undo, `model.info`) leave the ribbon where it is.

## UI

| Method | Params | Notes |
|---|---|---|
| `ui.inspect` | — | view settings (`ui`), hosted workspace panels (`panels`: sorted array of `{id, visible, has_content, host, zone, rect, active_title, native_supported}`), camera, viewport rect (points), renderer (`gpu`/`cpu`) and adapter, `graphics_lost` (why the window draws no more, else null: docs/crash-reports.md), open command form, `file_picker` (whether a native chooser is pending), the status message, node and element counts, `symbols_sampled` (the definitions whose setup symbols are drawn at a sample of their nodes or faces: `"Clamp: 2000 of 250000 nodes"`), the results display (`results`: what the `results.*` commands reply: view, `stale`, contour range, modes), the probed node (`probe`), `solve` (the title bar's Solve: `enabled`, and `unavailable` as `ui.toolbar`'s entries give it, listing everything `solve.run` misses), `busy` (the background job: a file or sample opening, a solve, a mesher run from its form by a click on OK), `job` (that job as `job.status` gives it), `tabs` (as `ui.tab` replies), `prompt` (`{"unsaved": path}`, `{"design": path}` (a design of another part opened over a meshed or defined model), `"recover"`, `"samples"`), `recent` (recent files), `updates` (docs/updates.md: `automatic`, `checked_at`, `skip`, `available` (a newer version the status bar offers), `busy`, `staged`, `unsupported`; null when the run does not check), `selected` (the browser's selected definition `{kind, name}`, or seed `{kind: "seed", edge}` or `{kind: "seed", face}`), `browser` (each top-level browser node as the tree draws it: `[{node, shown}]`. `shown` says whether the tree draws the node: once it holds an item. A hidden node's commands stay on the ribbon and in the command search. The rows carry no setup status: the setup checklist is `model.check`'s `progress`, shown by the Stages dock), `nav` (the left-drag mode: `select`, `orbit`, `pan` or `zoom`), `layout` (each region of the window drawn last frame as `[x, y, w, h]` in points: `app_bar`, `ribbon` (the band the ribbon's cards take under the app bar), `ribbon:card`, `ribbon:search` (the closed command search at the end of the ribbon's tab row), `workspace_switcher`, `document_tab`, `app_bar:<action>`, `app_bar:donate` and `app_bar:discord` (the community pills before Report a bug, while Preferences show them; a click opens the page in the browser only when it comes from the window, never from `ui.click`, which leaves the link in the status), `app_bar:donate:hide` and `app_bar:discord:hide` (each pill's ×, which hides it and is remembered), `browser`, `viewport`, `nav_bar`, `nav_bar:<slot>` (`select`, `orbit`, `pan`, `zoom`, `fit`, `home`, `visual_style`, `display`), `axis_view`, `selection_bar`, `legend` (while results are shown), `context` (the right cards together), `context:form`, `context:properties`, `context:seed`, `context:mesh`, `context:results`, `context:reply` (each card while shown; up to three at once: the command form, the active Inspector card (reply, selection's properties, seed, or mesh), and Results), `timeline` (the History card), `toast` (the status message, or a command that cannot run yet with a button for each missing piece, while shown), `start_page` (the start page, while it is up in the workspace's place: at launch with nothing to open and from the application bar's Home), `start:<entry>` (its rail and tiles: `back`, `start`, `new`, `open`, `recover`, `settings`, `crash_reports`, `report_bug`, `tile:new`, `tile:open`, `tile:design`, `tile:mesh`, `tile:deck`; samples open with `file.sample`), `status_bar` (while Settings shows it), `toolbar_dropdown`, `palette`), version |
| `ui.set` | any view setting: `style` (`shaded_edges`, `shaded`, `wireframe`), `show_nodes`, `show_geometry`, `show_mesh`, `show_loads` (boundary condition and load symbols), `show_interactions` (reference points, couplings, contact and tie surfaces, rigid walls), `symbol_size` (the setup symbols' size on screen in points, 6–48, at any zoom), `result_symbols` (the shown step's setup symbols over a results plot; off by default), `result_extremes` (markers at a contour's largest and smallest value), `perspective`, `dark` (chooses the Light (`false`) or Dark (`true`) Appearance theme, remembered per user; it replaces a theme following the system or a theme file even when that shows the same tone already), `show_tree` (the browser), `browser_width` (the browser card's width in points, finite within 170–620; values outside range are an error), `browser_collapsed` (folded to its header), `browser_float` (translucent over the view), `browser_eye_left` (each row's eye beside its fold arrow instead of at its end; the four remembered per user), `legend_anchor` (where the results legend sits: a corner `top_left`, `top_right`, `bottom_left`, `bottom_right`, or an object such as `{"corner":"top_right","offset":[40,80]}` with the offset `[dx,dy]` in points from that corner, each 0–16384; a drag of the legend sets it, `ui.reset_layout` clears it; `ui.inspect`'s `ui` reports it as `{corner, offset}`; remembered per user), `show_timeline`, `nav_preset` (the mouse navigation: `fieldcraft`, `fusion`, `right-drag-orbit`, `solidworks`, `creo`, `catia`, `nx`, `inventor`, `alias`, `maya`, `blender`, `tinkercad`, `openscad`, `hfss`, `touchpad`; an unknown id acts as `fieldcraft`; `ui.settings` picks one as Settings › Navigation does) and `reverse_zoom`, and the rest of the Navigation settings under SolidCraft's names (all remembered per user): `right_drag_orbits`, `nav_button_map` (`{"middle": "shift+orbit", "extra1": "pan"}`: a button, `left`, `middle`, `right`, `extra1`, `extra2`, and a drag, `orbit`, `pan`, `zoom` or `none`, after `shift+`, `ctrl+`, `alt+`), `middle_double_click` (`home`, `fit`, `off`), `orbit_around` (`origin`, `view_centre`, `cursor`), `mark_orbit_point`, `free_orbit`, `free_orbit_upright`, `upright_orbit_unrolls`, `free_orbit_key` and `roll_key` (`none`, `alt`, `ctrl`), `nav_drag_keeps_mode`, `wheel_zoom_speed` (0.25–4), `zoom_to_cursor`, `trackpad_pan`, `trackpad_zoom_modifier` (`cmd`, `alt`, `ctrl`, `off`), `pan_reverse_x`, `pan_reverse_y`, `orbit_reverse`, `maya_horizontal_zoom`, `workspace` (`mesh`, `model`, `results`), `tab` (the toolbar tab: `geometry`, `mesh`, `materials`, `interactions`, `loads`, `steps`, `view`, `graphs`, `evaluate`, `export`, `tools`; a tab of another workspace brings that workspace), `palette` (the command search open), `menu` (the open menu: `file`, `help`, `workspace`, `view`, `more`, or a panel's drop-down as `<tab>/<panel>` such as `mesh/Mesh`; `null` closes it) | an unknown setting or value is an error; returns the settings |
| `ui.reset_layout` | — | resets workspace panels to their default zones, sizes and visibility (Browser open on the left, History open at the bottom, opaque browser), as View › Reset Layout and Preferences › General › Reset Layout do, and saves preferences; returns `{ui, panels}` |
| `ui.view` | `view`: `front`, `back`, `left`, `right`, `top`, `bottom`, `iso`, `home` (iso and fit), `fit` | every view frames the model as drawn (the deformed shape included; the setup's symbols keep their size on screen and are not framed) in the part of the viewport the overlays (`layout`'s `legend`, `selection_bar`, `axis_view`, `nav_bar`) leave free; `fit` keeps the direction of view. Opening another model, sample or design frames it in the home view (the same design opened again after an edit keeps the camera), and results that come up with part of the model out of sight are framed. Returns the camera |
| `ui.camera` | `yaw`, `pitch` (degrees), `distance?` (in the display units' length, like `target`'s point), `target?`, `fit?`, `box?` (`{min, max}` in the display units' length: the view fitted to that box, centred on it, in place of `target` and `distance`), `fov?` (degrees), `roll?` (degrees) | turns the camera to any orientation about its target (with `target`, `[x, y, z]` or `{"center_of": "mass" \| "bbox", "bodies"?}` as MCP `screenshot`'s camera (docs/mcp.md), it moves to look at that target from `distance`, from the distance that fits the targeted bodies with `fit`, or from the one that keeps the whole model in view from every side; `fov` sets the perspective, 0 orthographic; `roll` turns the picture about the line of sight, 0 upright, the default): `yaw` about Z (0 looks along +Y, the front view; −45 is the iso view's, −90 the right view's), `pitch` the elevation above the XY plane; `distance` moves the eye (the zoom of an orthographic view). Angles must be finite and the distance above 0: the yaw and the roll are wrapped, the pitch clamped to ±90 and the distance to 1 µm–10⁹ m; anything else is an error. A sequence of calls orbits smoothly. Returns the camera (`ui.inspect`'s: angles in radians, `distance` and `target` in the display units) |
| `ui.path` | `picking?` bool, `clear?` bool, `at?` [x,y] in window points | The Path Plot editor's genuine viewport surface-pick action; changes the local draft only. `picking: true` enables clicks, `clear` empties draft vertices, and `at` reaches the same ray/triangle-to-reference-FE mapping as a pointer click (also on deformed/curved faces). Replies with typed `params`, point count, `picking` and `added`; a miss has `added: false`. Sampling/export uses the ordinary `results.path` engine command. No native file picker is opened. `ui.inspect.path_plot` reports this draft. |
| `ui.toolbar` | — | the ribbon: `workspace`, `workspaces`, `tab`, `tabs` (the workspace's), `menu` (the open menu), `panels` (each panel label's `menu` key and `rect`), and every catalogue entry (docs/features.md) with `id`, `label`, `tab`, `panel`, `command` (null while coming soon), `more` (its related commands), `coming_soon` (the milestone, or null), `enabled` (false while coming soon or while its command misses what it needs), `unavailable` (null, or what its command misses: `reason`, the tooltip's lines such as "Needs a material — Properties › Material", and `missing`, each with `requirement`, `what`, `provider` (the command that provides it) and `place` (its toolbar entry)), `fit` — `full` (a button), `collapsed` (its panel is one button), `more` (its panel is in the » menu) or `menu` (in its panel's drop-down) — and `rect` (screen points, last frame, on the shown tab; for `menu` entries the row while the drop-down is open) |
| `ui.tab` | one of `new` (`true`: an empty model in a tab of its own, after the others), `show` (a tab's place, from 0) and `close` (a place; `discard?` `true` when it has unsaved changes), or nothing | the open models' tabs: replies `{tabs: [{name, path, unsaved}], shown}` in the title bar's order. The model shown is the one every other method and command works on; each tab keeps its own model, results, undo history, camera and open form. In the window, Ctrl+Tab shows the next tab and Ctrl+Shift+Tab the previous one (Control on a Mac too), and Ctrl/Cmd+W closes the one shown, asking about unsaved changes. Refused while a background job runs or a native file chooser is open, past 32 tabs, and for unsaved changes without `discard` (never a question) |
| `ui.start` | `command`: a command or toolbar entry id | like a click on the toolbar, a drop-down row or a search result: a command without parameters runs, one with parameters opens its form in the context panel; an entry that is coming soon is an error naming its milestone. Never opens a native file picker: file entries (open, save as, write deck) open their command's form |
| `ui.select` | `kind` (`set`, `material`, `section`, `step`, `boundary_condition`, `load`, `reference_point`, `coupling`, `contact`, `tie`, `fluid_domain`), `name`; nothing to deselect | selects a definition as a browser click does; its properties (with Edit and Delete) show in the context panel |
| `ui.select` (viewport) | any of `filter`, `box_mode`, `on_geometry`, `mode`, `clear`, `at`, `box`, `geometry`, `nodes`, `elements`, `faces` (and no `kind`) | changes the viewport's selection (see [Selection](#selection)); returns `ui.selection`'s reply |
| `ui.selection` | — | the viewport's selection: `filter`, `box_mode` (box selection on), `on_geometry` (Select on geometry's kind, or null), `count`, `capped`, `summary`, `items`, `params` (the selection as a set's members), `hover` (what a click would pick under the pointer) |
| `ui.prompt` | `answer`: for `unsaved` `save`, `discard` or `cancel`; for `design` `new` (a new model with the design), `keep` (the design over the current model) or `cancel`; for `replace_mesh` `replace` (runs the form, replacing the mesh) or `cancel` (the form stays open); for `delete` (the item menu's Delete… or the Delete key: `{delete: question, kind, name, users, allowed, deactivate}`) `delete` (with a datum's partitions when it has any; answered `not allowed: …` when `allowed` is false, the prompt staying up), `deactivate` (when `deactivate` names it: a boundary condition or load in use is switched off in its steps and the prompt asks again, now to delete) or `cancel`/`close`; for `recover` `recover` (with `id` from `file.recovery.list`) or `close`; for `samples` `open` (with `name`) or `close`; for `crashed` (the start after a crash: `{crashed: [reports]}`) `report` (opens Report a Bug for the newest) or `close`; for `crash_reports` (Help › Crash Reports…, or `ui.start diagnostics.crash_reports`: `{crash_reports: [reports]}`) `report` (with `id`: opens Report a Bug for it), `delete` (with `id`), `delete_all` or `close`; for `report_bug` (`{report_bug: draft}`) `set` (any of `title`, `observed`, `share_session`, `include_model`; replies with the draft) or `close` — the browser opens only from a click (docs/crash-reports.md); for `consent` (the first run's question about anonymous usage) `share` or `decline`; for `update` (a downloaded and verified update: `{update: state}`) `restart` (saves or asks about unsaved changes first, then closes the window to install) or `later` (installs when the app quits) | answers the window's question (`ui.inspect`'s `prompt`) |
| `ui.settings` | `page?` (`general`, `appearance`, `navigation`, `mouse3d`, `privacy`, `updates`), `set?` (any of the Appearance page's `theme` (`dark`, `light`, `system` or a built-in theme's id), `theme_day` and `theme_night` (`dark`, `light` or a built-in theme's id), `color_vision` (`off`, `protan`, `deutan`, `tritan`) and `ui_scale` (0.5 to 2.5), and `nav_preset` (picks the preset as the page does: its wheel direction, and the middle double-click and right-drag orbit it names), `reverse_zoom`, `navigation` (an object of the Navigation settings listed under `ui.set`, by name; checked before anything changes), `units` (a preset such as `"m-kg-s-N-Pa"` or `{"preset", "overrides"}`, docs/units.md), `language` (`system`, `en`, `fr`, `he`, `ko` (desktop only); `iw` is read as `he`), `history_dock` (`top`, `bottom`), `usage_sharing`, `usage_automation`, `update_check`, `update_skip` (a version, `""` for none), `browser_float`, `browser_eye_left`, `status_bar`), `press?` (`ok`, `cancel` (puts back what the window changed as it found it; a change made outside it meanwhile, such as the app bar's theme or a zoom key, stays), `apply`, `defaults` (the page shown)) | opens Settings (the kit's Preferences window) or acts on it as its pages and footer do; replies `{open, page, apply_pending, usage_available, updates_available, values}` (also `ui.inspect`'s `settings`; `values` holds the settings, the Appearance page's at the top level under the kit's keys, as `set` takes them). The 3D mouse page's settings are changed with the engine commands `view.spacemouse.settings` and `view.spacemouse.set` (`engine.execute`); `ui.inspect`'s `spacemouse` reports `{status (unavailable, off, searching, failed (the reader did not start), connected), device, axes (the six device axes now, 1 = a firm push), settings}` |
| `ui.item` | `kind` (`mesh`, `body`, `surface`, or a definition kind as `ui.select` takes it, `datum`, `partition`), `name`, `action`: `edit`, `rename`, `suppress`/`unsuppress` (a datum or partition; one that would drop the mesh of the cells it merges back or cuts again asks first, `prompt` `replace_mesh`), `hide`, `show`, `isolate`, `show_all`, `delete`, `select_mesh` (on a `body` or `mesh`: Select Mesh on This), or `activate`/`deactivate` with `step` | an item menu's entry, as a right click on the item and a click on the entry: runs the same command (`rename` opens the `model.rename` form filled in; `delete` on a `mesh` row runs `mesh.clear` for its body `name` and shows its report. Deleting a definition opens the delete prompt, answered with `ui.prompt`) |
| `ui.dialog` | `params?` (JSON object, fills the form), `use_selection?`, `run?`, `submit?`, `cancel?` | drives the open command form, in that order; `use_selection` is the form's Target row (see [Selection](#selection)); `run` returns the command's result and closes the form on success; `submit` is the form's OK button: while Run is greyed it is refused with the line the form waits with (`Run is greyed: …`), and the form shows it; a mesher, or Partition and suppressing a partition or its datum, that would replace a body's mesh first asks (`prompt` `replace_mesh`, with the question and what else goes: sets listing the old labels, solved results), and meshers run in the background (`busy`); a form opened by another form's **Create …** button (a reference field with nothing to pick) goes back to that form on `run` (with the new item picked) or `cancel` |
| `ui.click` | `x`, `y` (screen points), `button?`: `left`/`right`/`middle`, `shift?`, `ctrl?`, `alt?`, `double?` | real pointer input; in the viewport a click selects what is under it (Shift adds, Ctrl/Cmd adds or removes, a click on nothing clears the selection; a plain click also deselects what is selected in the browser, unless a form is open), and on a results plot a plain click probes the nearest node of the face under it instead (`solve.probe`; `ui.inspect` shows the values; a plain click on empty space, `ui.key` `esc` or the probe card's close button closes it; Shift or Ctrl/Cmd still selects, drawn as an outline over the contours); with the Relax Nodes form open (`mesh.node.relax`) a click on the mesh places its sphere of influence instead (Alt + wheel sizes it). While the window draws no frames (minimised, hidden or covered) `ui.click`, `ui.move`, `ui.drag` and `ui.scroll` are refused with an error, not queued to land later |
| `ui.move` | `x`, `y` | |
| `ui.drag` | `x0`, `y0`, `x1`, `y1`, `button?` (`left`, `middle`, `right`, `extra1`, `extra2`), `shift?`, `ctrl?`, `alt?`, `steps?` (1–200) | press, move, release: in the viewport the drag does what the Navigation settings say (the preset, `ui.set {nav_preset}`, or the button's own drag, `nav_button_map`; an orbit turns about what `orbit_around` says, in the orbit style `free_orbit` and the free-orbit and roll keys choose); by default (the navigation bar's Select, or box selection on) a left drag selects the visible nodes, element faces or elements in its box, and in the bar's Orbit, Pan or Zoom it moves the camera so; a middle drag orbits about the model point under the press, or the centre of what is drawn from empty space; Ctrl + left from empty space orbits; a right or Shift + middle drag pans |
| `ui.scroll` | `x`, `y`, `delta?` (wheel lines, −100–100; positive zooms in) | zooms toward the model point under `x`, `y` (the point at the target's depth over empty space; the view's centre with `zoom_to_cursor` off), by the same factor per line in orthographic and perspective views, times `wheel_zoom_speed`; `ui.set {reverse_zoom}` turns it the other way |
| `ui.key` | `key` (egui key name, `Enter`, `Escape`…), `cmd?`, `shift?` | `F` over the viewport frames the model; `Escape` clears the selection (and then cancels an open form) |
| `ui.text` | `text` | typed text (into the focused field) |
| `ui.drop` | `paths`: 1–16 file paths | drops the files on the window: the next frame opens them as a drop from the file manager does, and as a file picked in the Open dialog does (a `.fc` or `.fieldcraft` model, a SolidCraft design, a CAD file (STEP, IGES; FreeCAD and Rhino in native builds), a triangle mesh (3MF, STL, OBJ, PLY, glTF), or a `.msh` orphan mesh, the list following SolidCraft's format table (`fieldcraft_geometry::formats`); `ui.inspect`'s `busy` while they open). The native picker cannot be driven over the channel; this is the same route |
| `ui.worldToScreen` | `points`: `[[x, y, z]…]` (at most 1000, in the display units) | screen points in the viewport drawn last frame (null when not on screen) |
| `ui.resize` | `width`, `height` | window inner size in points (a maximized window is restored first) |
| `ui.fullscreen` | `on?` (default true) | into or out of full screen; on macOS the title bar's left group moves into the traffic lights' room while there are none |
| `ui.screenshot` | `path?` | PNG of the window, taken a few frames later; waits for a presented frame; when none comes within 8 seconds (a hidden window, a locked screen) it answers with `ui.capture`'s offscreen picture (`"offscreen": true`). Without `path`: `fieldcraft-shot.png` in the temporary folder |
| `ui.capture` | `path?`, `width?`, `height?` (points; default the window's), `scale?` (pixels per point, 0.5–4; default the window's) | PNG of the whole window (title bar, ribbon, open menus and search, in-window panels, forms and the viewport) drawn offscreen in the window's Appearance (theme, colour vision; at the capture's own scale, not the interface scale), without fade-in animations: the UI pass runs in a separate egui context and is rasterised on the CPU, so it works with the window hidden, minimised or the screen locked. Panels popped out to secondary native OS windows are omitted from the single-window capture while `ui.inspect.panels` continues to report them and saved panel preferences are left untouched. At most 8192 pixels a side and 16 megapixels. Without `path`: `fieldcraft-shot.png` in the temporary folder |
| `ui.render` | `path`, `width?` (default 1280), `height?` (default 800): whole pixels, each 1–8192 and at most 16 megapixels in all; `scale?` (pixels per point, 0.5–4, default the window's) | CPU render of the model with the current camera, view settings and selection highlight (no window or GPU needed). Symbols, lines and nodes are sized in points, so a render at the window's device resolution matches the window. A size out of range, or a scene over 20 million primitives, is an error |
| `app.quit` | — | closes the window |

## Selection

The viewport's selection belongs to the window, not the model: there is no engine command for
it, and nothing about it is saved or journalled. What is selected is kept in the model's
persistent terms, so it reads as a set definition: geometry by name (`{"body", "face"}`, or
`edge`, `vertex`, or the body alone; a face picked on the mesh is named through the mesh's
geometry tags, so it stays selected through a remesh) and the mesh by label (`nodes`,
`elements`, element `faces` as `{"element", "face"}`). Labels the model no longer has drop out
after an edit.

`ui.select` on the viewport takes, in this order:

- `filter`: what a pick selects: `faces`, `edges`, `vertices`, `bodies` (geometry), `nodes`,
  `element_faces`, `elements` (the mesh). The selection bar at the top of the viewport shows it.
- `box_mode`: `true` or `false` turns box selection on or off (a left drag draws the box).
- `on_geometry`: Select on geometry: `bodies`, `faces`, `edges` or `vertices` makes a click or
  a box with a mesh `filter` pick that geometry and select the mesh on it of the filter's kind
  (the element faces of a face, the elements of a body…, through `mesh.on_geometry`); `null`
  turns it off.
- `mode`: how the items change the selection: `replace` (default), `add`, `remove`, `toggle`.
- `clear: true`: empty the selection first.
- `geometry`, `nodes`, `elements`, `faces`: items by name and label, as `model.set.create`
  takes them (at most 100 000 in each list; labels from 1).
- `at`: `[x, y]` in window points: pick there as a click does, with the filter (nothing under
  the point selects nothing; with `replace` it clears the selection).
- `box`: `[x0, y0, x1, y1]` in window points: the visible nodes, element faces or elements
  inside the box (other filters refuse a box). Faces in front hide what is behind them.

A selection holds at most 100 000 items; past that it is cut and `capped` is true. Picking
runs on the CPU against the triangles the viewport draws (on the GPU too), with a watertight
ray–triangle test: the nearest face wins, nodes, vertices and edges are the nearest on screen
within a few pixels that are not hidden, and ties go to the lower index, so the same pick
gives the same answer every time.

Command forms that apply to part of the model take the selection as it is made, with no
button: `model.set.create` and `model.set.edit` as members; edge and face seeds, local sizes,
cells, Relax Nodes and Extrude Hex as their edges, faces or bodies (clearing the picks takes them
out); `model.boundary_condition.*`, `model.load.*`, `model.section.*`, `model.coupling.*` and
`interaction.rigid_wall` get a set made from it on OK (`model.set.create`, named after the
definition: `Clamp-set`, then `Clamp-set-2`…) in `target: {"set"}` or `set`. Reference and datum
points are placed at the selection by their Target row's Use selection. `ui.dialog
{"use_selection": true}` puts the selection in at once. A right click in the viewport
offers Create set from selection, which opens `model.set.create`'s form filled in.

```text
{"id":1,"method":"ui.view","params":{"view":"right"}}
{"id":2,"method":"ui.select","params":{"filter":"element_faces","box":[300,120,1100,700]}}
→ {"id":2,"ok":true,"result":{"count":8,"params":{"faces":[{"element":20,"face":4},…]},…}}
{"id":3,"method":"ui.start","params":{"command":"model.set.create"}}
{"id":4,"method":"ui.dialog","params":{"params":{"name":"end"},"use_selection":true,"run":true}}
```

## Files

User clicks (title bar File menu, toolbar entries, Cmd/Ctrl+O, S, Shift+S), drops on the window and
files named on the command line go through native file pickers and open in the background
(`ui.inspect`'s `busy`); commands sent here take their paths as parameters and run at once
(`file.open`, `file.save_as`, `geometry.open`, `geometry.import.mesh`, `deck.write`).

## Jobs

`engine.execute` of a solve (`solve.run`, `solve.static`, `solve.nonlinear`, `solve.heat`,
`solve.frequency`, `solve.buckle`, `solve.explicit`, `solve.implicit_dynamic`, `solve.fluid`) or a mesher (`mesh.tet.generate`,
`mesh.hex.*`, `mesh.node.relax`, `mesh.plan.apply`, `mesh.cells`, `mesh.shell`) or a partition (`geometry.partition`)
or a contour of a fatigue field that takes long (`results.contour`)
or an open (`file.open`, `file.recover`, `file.sample`, `geometry.open`, `geometry.import.mesh`)
runs it off the window thread, as the Solve button, a mesher form's OK and the Samples window do: the
window keeps drawing its progress (step, stage and count, elapsed time) with Cancel. The reply is
the command's result when it ends, however long that takes; with `"wait": false` it is
`{"job": n}` at once, and `job.status`, `job.wait` and `job.cancel` follow it. Cancel (the button
or `job.cancel`) interrupts the running command: every solver and mesher checks for it at its
natural points (increments and Newton iterations, time steps, fluid steps, Lanczos blocks, the
factorization's supernodes, the tet mesher's refinement and improvement passes, the hex meshers'
attempts) and stops with `cancelled`, leaving the model unchanged. One job runs at a
time; another long command meanwhile is refused, naming the job. The MCP server's `solve` and
`mesh` tools wait for the reply.

## Heated flow results

A solved fluid step with temperature in every saved frame offers `temperature` in the
Results field list and through `results.contour`, `results.slice`, `results.surface` and
`results.streamlines` (`{"field":"temperature"}`). Slices and obstacle surfaces sample
fluid-cell temperature; streamline colours sample temperature along the velocity traces.
The legend and existing `solve.probe` use the model's temperature scale, without conversion.
An isothermal step hides the field and rejects an explicit request with an explanation.
The frame slider and `results.frame` select the field's time, including the initial frame.

`results.surface {"field":"wall_heat_flux","frame":10}` shows the signed heat received
by each obstacle face divided by that face's complete tessellated geometric area. Positive
values heat the wall; a hot wall heating the fluid is negative. This is a face average,
not a resolved local distribution. The legend uses the model's consistent power/area unit:
for mm–tonne–second it is mW/mm² (not W/mm²); other systems follow their own units.

Wall heat uses the recorded face-group histories, linearly interpolated at the shown frame
only between recorded times. The initial frame precedes the history and remains uncoloured;
no heat is invented or extrapolated. Recorded adiabatic faces are zero. Unrecorded/imported
faces remain in their own colour. The command reply includes `wall_heat.faces` with body,
face, area, power and flux (null when unavailable), plus the sign and sampling convention.
This surface-only field suppresses the slice and leaves streamlines plain; selecting a cell
field restores the saved slice settings. `results.contour` also selects the wall field and
controls its bands/range. The desktop and headless picture use the same mapping and palette.
