//! What a command did, as one plain sentence that leads with its result ("320 hex8 elements,
//! min scaled Jacobian 1.00", "Closed: 0 open edges", "Wrote 1 body to part.step (9 KB)"), drawn from the
//! well-known keys of its reply: elements and their kind and quality, a check's verdict, files
//! written, datums and cells made, faces absorbed or merged, edges stitched and seeded. A few
//! commands whose reply the general keys cannot say have a sentence of their own ([`own`]);
//! [`crate::reply::known`] puts them in order. Numbers are the reply's, in the units it names.

use serde_json::Value;

use crate::components::Tone;
use crate::describe::quantity;
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::Quantity;

/// Bytes in a kilobyte as file browsers count file sizes.
const KILOBYTE: u64 = 1024;
/// Nesting searched for a pass that stopped at its cap.
const MAX_DEPTH: usize = 6;

/// The commands whose reply the general keys cannot say.
pub(crate) fn own(command: &str, v: &Value) -> Option<String> {
    let n = |key: &str| v.get(key).and_then(Value::as_u64);
    match command {
        "mesh.mirror" => {
            let merged = n("on_plane")?;
            Some(format!("Mirrored: {}, {} merged on the plane", count(n("elements")?, "element"), count(merged, "node")))
        }
        "mesh.clear" => Some(format!("Cleared {} and {}", count(n("elements")?, "element"), count(n("nodes")?, "node"))),
        "mesh.check.duplicates" => {
            let counts = v.get("counts")?;
            let found: Vec<String> = [
                ("coincident", "coincident node"),
                ("duplicate_elements", "duplicate element group"),
                ("cracks", "crack face"),
                ("free_edges", "free edge"),
            ]
            .into_iter()
            .filter_map(|(key, word)| counts.get(key).and_then(Value::as_u64).filter(|c| *c > 0).map(|c| count(c, word)))
            .collect();
            Some(if found.is_empty() { "No coincident nodes, duplicate elements, crack faces or free edges".to_string() } else { found.join(", ") })
        }
        "mesh.cells" => cells(v),
        "mesh.line.generate" => line_mesh(v),
        "model.beam.rotate" | "model.beam.orient" => {
            let done = if command == "model.beam.rotate" { "turned" } else { "oriented" };
            let mut out = format!("{} {done}", count(n("changed")?, "beam"));
            if let Some(skipped) = v["skipped"]["count"].as_u64().filter(|k| *k > 0) {
                out.push_str(&format!("; {} skipped", count(skipped, "beam")));
                if let Some(why) = v["skipped"]["listed"][0]["why"].as_str() {
                    out.push_str(&format!(" ({why})"));
                }
            }
            Some(out)
        }
        "mesh.size.global" => Some(format!("Global size {}", length(v, v.get("size")?.as_f64()?))),
        "mesh.size.set" => {
            let on: Vec<&str> = v["on"].as_array().into_iter().flatten().filter_map(|o| o["target"].as_str()).collect();
            let size = length(v, v.get("size")?.as_f64()?);
            Some(format!("Local size {} {size} on {}", v.get("name")?.as_str()?, list(&on)))
        }
        "mesh.size.growth" => Some(format!("Size growth {}", quantity(v.get("growth")?.as_f64()?))),
        "geometry.open" => {
            let as_new = if v["model"] == "new" { " as a new model" } else { "" };
            Some(format!("Opened {}{as_new}: {}", v.get("name")?.as_str()?, opened(v)?))
        }
        "geometry.midsurface" => {
            let thicknesses: Vec<f64> = v["thicknesses"].as_array()?.iter().filter_map(|t| t["thickness"].as_f64()).collect();
            let (lo, hi) = (thicknesses.iter().copied().reduce(f64::min)?, thicknesses.iter().copied().reduce(f64::max)?);
            let (lo, hi) = (quantity(crate::describe::sig3(lo)), quantity(crate::describe::sig3(hi)));
            let range = if lo == hi { lo } else { format!("{lo}–{hi}") };
            let thickness = match v.pointer("/units/length").and_then(Value::as_str) {
                Some(u) => format!("{range} {u}"),
                None => range,
            };
            let area = match v.pointer("/units/area").and_then(Value::as_str) {
                Some(u) => format!("{} {u}", quantity(crate::describe::sig3(v.get("area")?.as_f64()?))),
                None => quantity(crate::describe::sig3(v.get("area")?.as_f64()?)),
            };
            let surfaces = count(v["sheets"].as_array()?.len() as u64, "surface");
            Some(format!("{} › {}: {surfaces}, {area}, {thickness}", v.get("solid")?.as_str()?, v.get("name")?.as_str()?))
        }
        "assembly.instance" => Some(match n("count")? {
            0 => "No assembly instances in the design".to_string(),
            c => format!("{}, {} active", count(c, "instance"), n("active").unwrap_or(0)),
        }),
        _ => None,
    }
}

/// A partitioned mesh: its cells by family and its interfaces by how they joined ("3 cells: 2
/// hex, 1 tet; 2 interfaces merged, 1 tied").
fn cells(v: &Value) -> Option<String> {
    let cells = v.get("cells")?.as_array()?;
    let tet = cells.iter().filter(|c| c["kind"].as_str().is_some_and(|k| k.starts_with("tet"))).count() as u64;
    let hex = cells.iter().filter(|c| c["kind"].as_str().is_some_and(|k| k.starts_with("hex"))).count() as u64;
    let made: Vec<String> = [(hex, "hex"), (tet, "tet")].into_iter().filter(|(n, _)| *n > 0).map(|(n, k)| format!("{n} {k}")).collect();
    let mut line = format!("{}: {}", count(cells.len() as u64, "cell"), made.join(", "));
    let interfaces = v.get("interfaces").and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
    let joined = |how: &str| interfaces.iter().filter(|i| i["joined"].as_str() == Some(how)).count() as u64;
    let joins: Vec<(u64, &str)> = [(joined("merged"), "merged"), (joined("pyramids"), "joined through pyramids"), (joined("tied"), "tied")]
        .into_iter()
        .filter(|(n, _)| *n > 0)
        .collect();
    for (i, (n, how)) in joins.iter().enumerate() {
        line.push_str(if i == 0 { "; " } else { ", " });
        line.push_str(&if i == 0 { format!("{} {how}", count(*n, "interface")) } else { format!("{n} {how}") });
    }
    Some(line)
}

/// What an opened design (`geometry.open`'s reply) holds: "1 body", "2 bodies, 1 feature failed
/// to rebuild".
pub(crate) fn opened(v: &Value) -> Option<String> {
    let failed = v["errors"].as_array().map_or(0, Vec::len) as u64;
    let failed = if failed > 0 { format!(", {} failed to rebuild", count(failed, "feature")) } else { String::new() };
    Some(format!("{}{failed}", bodies(v.get("bodies")?.as_array()?.len() as u64)))
}

/// The sentence the reply's well-known keys make.
pub(crate) fn general(v: &Value, units: &DisplaySystem) -> Option<String> {
    let o = v.as_object()?;
    if let Some(line) = elements(v, units) {
        return Some(line);
    }
    if let Some(valid) = o.get("valid").and_then(Value::as_bool) {
        return Some(verdict(v, valid));
    }
    if let (Some(before), Some(after)) = (o.get("open_before").and_then(Value::as_u64), o.get("open_after").and_then(Value::as_u64)) {
        let stitched = count(before.saturating_sub(after), "open edge");
        return Some(if after == 0 {
            format!("{stitched} stitched; the surface is closed")
        } else {
            format!("{stitched} of {before} stitched; {after} still open")
        });
    }
    if let Some(absorbed) = o.get("absorbed").and_then(Value::as_array) {
        let mut into: Vec<&str> = absorbed.iter().filter_map(|a| a["into"].as_str()).collect();
        into.sort_unstable();
        into.dedup();
        let target = if into.len() == 1 { into.join("") } else { "their neighbours".to_string() };
        let skipped = o.get("skipped").and_then(Value::as_array).map_or(0, Vec::len);
        let tail = if skipped > 0 { format!("; {skipped} skipped") } else { String::new() };
        return Some(format!("{} absorbed into {target}{tail}", count(absorbed.len() as u64, "face")));
    }
    if let (Some(path), Some(bytes)) = (o.get("path").and_then(Value::as_str), o.get("bytes").and_then(Value::as_u64)) {
        let what = o.get("bodies").and_then(Value::as_u64).map(|b| format!("{} to ", bodies(b))).unwrap_or_default();
        return Some(format!("Wrote {what}{} ({})", crate::files::file_name(path), size(bytes)));
    }
    if let (Some(kind), Some(name)) = (o.get("type").and_then(Value::as_str), o.get("name").and_then(Value::as_str)) {
        let at = |key: &str| o.get(key).and_then(Value::as_array).map(|p| point(v, p));
        let toward = |key: &str| o.get(key).and_then(Value::as_array).map(|d| direction(d));
        match kind {
            "axis" => return Some(format!("Datum axis {name} along {}", toward("direction")?)),
            "plane" => return Some(format!("Datum plane {name} normal to {} through {}", toward("normal")?, at("point")?)),
            "point" => return Some(format!("Datum point {name} at {}", at("point")?)),
            _ => {}
        }
    }
    if let (Some(split), Some(cells)) = (o.get("split").and_then(Value::as_array), o.get("cells").and_then(Value::as_array)) {
        let split: Vec<&str> = split.iter().filter_map(Value::as_str).collect();
        return Some(format!("Cut {} into {}", list(&split), count(cells.len() as u64, "cell")));
    }
    if let (Some(face), Some(faces)) = (o.get("face").and_then(Value::as_str), o.get("brep_faces").and_then(Value::as_u64)) {
        return Some(format!("{} merged into {face}", count(faces, "face")));
    }
    if let Some(seeded) = o.get("seeded").and_then(Value::as_u64) {
        let seeds = o.get("seeds").and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
        let on = if seeds.iter().any(|s| s.get("face").is_some()) { "face" } else { "edge" };
        let mut counts: Vec<u64> = seeds.iter().filter_map(|s| s["count"].as_u64()).collect();
        counts.dedup();
        let each = match counts.as_slice() {
            [c] if seeded == 1 && on == "edge" => format!(": {}", count(*c, "element")),
            [c] => format!(": {} per edge", count(*c, "element")),
            _ => String::new(),
        };
        return Some(format!("Seeded {}{each}", count(seeded, on)));
    }
    if let Some(suppressed) = o.get("suppressed").and_then(Value::as_array) {
        let merged = o.get("virtual").and_then(Value::as_array).map_or(0, Vec::len);
        let tail = if merged > 0 { format!(", {merged} merged into their neighbours") } else { String::new() };
        return Some(format!("{} suppressed{tail}", count(suppressed.len() as u64, "feature")));
    }
    None
}

/// A mesher's reply: "320 hex8 elements, min scaled Jacobian 1.00", with the worst element's measure, named, and,
/// for the octree mesher, how deep it refined. `None` without an element count and one kind.
fn elements(v: &Value, units: &DisplaySystem) -> Option<String> {
    let n = v.get("elements")?.as_u64()?;
    let bodies: Vec<&Value> = v.get("bodies").and_then(Value::as_array).map(|b| b.iter().collect()).unwrap_or_default();
    // The reply's kind, else the one its bodies share.
    let kind = v.get("kind").and_then(Value::as_str).or_else(|| {
        let mut kinds = bodies.iter().filter_map(|b| b["kind"].as_str());
        let first = kinds.next()?;
        kinds.all(|k| k == first).then_some(first)
    })?;
    let least = |path: &str| bodies.iter().chain(std::iter::once(&v)).filter_map(|b| b.pointer(path).and_then(Value::as_f64)).reduce(f64::min);
    let quality = if let Some(d) = least("/quality/mesh/min_dihedral") {
        format!(", smallest dihedral angle {d:.1}°")
    } else if let Some(j) = least("/quality/min_scaled_jacobian").or_else(|| least("/quality/scaled_jacobian/min")) {
        format!(", min scaled Jacobian {j:.2}")
    } else if let Some(a) = least("/min_angle") {
        format!(", smallest angle {a:.1}°")
    } else {
        String::new()
    };
    let octree = bodies.iter().filter_map(|b| b["grid"]["levels"].as_u64()).max().map(|levels| {
        let wall = bodies.iter().filter_map(|b| b["grid"]["thinnest_wall"].as_f64()).reduce(f64::min);
        let wall =
            wall.map(|w| format!(" (thinnest wall {} {})", quantity(crate::describe::sig3(w)), units.symbol(Quantity::Length))).unwrap_or_default();
        format!(", {levels} octree levels{wall}")
    });
    let n = fieldcraft_engine::thousands(usize::try_from(n).unwrap_or(usize::MAX));
    let stopped = if stopped(v, 0) { "; a pass stopped at its cap (mesh again with more passes)" } else { "" };
    let stopped = if stopped.is_empty() && field_stopped(v) { "; a pass of the field method stopped at its cap" } else { stopped };
    Some(format!("{n} {kind} elements{quality}{}{stopped}", octree.unwrap_or_default()))
}

/// Line Mesh's reply: the elements, then what was not joined, so a crossing or an end between a
/// kept member's nodes is seen and not only in the reply ("15 beam2 elements on 4 curves; 1
/// crossing not joined: l1 × l3 at (500, 500, 0) mm").
fn line_mesh(v: &Value) -> Option<String> {
    let n = fieldcraft_engine::thousands(usize::try_from(v.get("elements")?.as_u64()?).unwrap_or(usize::MAX));
    let mut out = format!("{n} {} elements on {}", v.get("kind")?.as_str()?, count(v.get("curves")?.as_u64()?, "curve"));
    let crossings = v.pointer("/crossings/count").and_then(Value::as_u64).unwrap_or(0);
    if crossings > 0 {
        out.push_str(&format!("; {} not joined", count(crossings, "crossing")));
        if let Some(first) = v.pointer("/crossings/listed/0") {
            let ids: Vec<&str> = first["curves"].as_array().into_iter().flatten().filter_map(Value::as_str).collect();
            out.push_str(&format!(": {} at {}", ids.join(" × "), point(v, first["at"].as_array()?)));
            if crossings > 1 {
                // The reply lists at most 100 of them.
                let listed = v.pointer("/crossings/listed").and_then(Value::as_array).map_or(0, Vec::len) as u64;
                if listed >= crossings {
                    out.push_str(&format!(" and {} more (listed in the reply)", crossings - 1));
                } else {
                    out.push_str(&format!(" and {} more (the reply lists {listed})", crossings - 1));
                }
            }
        }
    }
    // A beam frame's members: the sections made, and how many members have none. Rods take none.
    let beams = v.get("kind").and_then(Value::as_str).is_some_and(|k| k.starts_with("beam"));
    if beams && v.get("frame").is_some_and(Value::is_string) {
        out.push_str(&format!("; {}", count(v.get("sections").and_then(Value::as_u64).unwrap_or(0), "beam section")));
        // The reply's count, as `members` lists at most 100 of them.
        let bare = v.get("unsectioned").and_then(Value::as_u64).unwrap_or_else(|| {
            v.get("members").and_then(Value::as_array).map_or(0, |m| m.iter().filter(|m| m["unsectioned"].is_string()).count() as u64)
        });
        if bare > 0 {
            out.push_str(&format!(" ({} without one)", count(bare, "member")));
        }
    }
    let unjoined = v.pointer("/unjoined/count").and_then(Value::as_u64).unwrap_or(0);
    if unjoined > 0 {
        let listed = v.pointer("/unjoined/listed").and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
        let mut on: Vec<&str> = listed.iter().filter_map(|u| u["curve"].as_str()).collect();
        on.sort_unstable();
        on.dedup();
        match on.as_slice() {
            [one] if listed.len() as u64 == unjoined => {
                out.push_str(&format!("; {} between the nodes of {one} (mesh it again to join)", count(unjoined, "end")))
            }
            _ => out.push_str(&format!(
                "; {} between the nodes of kept curves{} (mesh them again to join)",
                count(unjoined, "end"),
                if on.is_empty() { String::new() } else { format!(" such as {}", on.iter().take(5).copied().collect::<Vec<_>>().join(", ")) }
            )),
        }
    }
    let skipped = v.get("skipped").and_then(Value::as_array).map_or(0, Vec::len) as u64;
    if skipped > 0 {
        let what = if v.get("frame").is_some_and(Value::is_string) { "member" } else { "curve" };
        out.push_str(&format!("; {} skipped", count(skipped, what)));
    }
    if v.get("checked") == Some(&Value::Bool(false)) {
        out.push_str("; the joint or crossing search stopped at its cap");
    }
    Some(out)
}

/// A model change whose reply needs the user's attention, so the desktop shows it whole: Line
/// Mesh's crossings, unjoined ends, skipped curves and searches cut short, with every listed place
/// and reason, and a beam frame's members left without a section, each with why (a rod frame's
/// members take none by design); and the beams a rotation or an orientation rule left as they were.
pub(crate) fn keeps_report(command: &str, v: &Value) -> bool {
    let some = |x: &Value| x.as_u64().is_some_and(|n| n > 0);
    let beams = v["kind"].as_str().is_some_and(|k| k.starts_with("beam"));
    if matches!(command, "model.beam.rotate" | "model.beam.orient") {
        return some(&v["skipped"]["count"]);
    }
    command == "mesh.line.generate"
        && (some(&v["crossings"]["count"])
            || some(&v["unjoined"]["count"])
            || v["checked"] == Value::Bool(false)
            || v["skipped"].as_array().is_some_and(|a| !a.is_empty())
            || (beams && v["frame"].is_string() && some(&v["unsectioned"])))
}

/// Engine text as a sentence for a person: each name in backticks in the words `word` gives it
/// ("Face 3 · bottom"), else the name itself.
pub(crate) fn plain(text: &str, word: &dyn Fn(&str) -> Option<String>) -> String {
    text.split('`').enumerate().map(|(i, part)| if i % 2 == 1 { word(part).unwrap_or_else(|| part.to_string()) } else { part.to_string() }).collect()
}

/// A reply's warnings but for a CAD file's import notes; `solve.run`'s are its steps', each with the step's name.
pub(crate) fn warning_list(v: &Value) -> Vec<String> {
    let texts = |v: &Value| -> Vec<String> { other_warnings(v).into_iter().map(String::from).collect() };
    let mut out = texts(v);
    for step in v.get("steps").and_then(Value::as_array).into_iter().flatten() {
        let name = step.get("step").and_then(Value::as_str).unwrap_or_default();
        out.extend(step.get("summary").map(texts).unwrap_or_default().into_iter().map(|w| format!("{name}: {w}")));
    }
    out
}

/// A reply's tone: a warning when it says its result is invalid, not closed, stopped early,
/// refused or skipped part of it, carries warnings or an import note to check, or is a check
/// that found something.
pub(crate) fn tone(command: &str, v: &Value) -> Tone {
    let Some(o) = v.as_object() else { return Tone::Ok };
    let positive = |x: &Value| x.as_u64().is_some_and(|n| n > 0);
    let listed = |key: &str| o.get(key).and_then(Value::as_array).is_some_and(|a| !a.is_empty());
    let warns = o.get("valid") == Some(&Value::Bool(false))
        || o.get("open_after").is_some_and(positive)
        || o.get("invalid").is_some_and(|x| positive(x) || x.get("count").is_some_and(positive))
        || ["refused", "skipped", "findings"].into_iter().any(listed)
        || warnings(v).is_some()
        || crate::reply::import_notes(v).iter().any(|n| n.check)
        || stopped(v, 0)
        || field_stopped(v)
        || (command == "model.check" && (positive(&v["errors"]) || positive(&v["warnings"])))
        || (command == "mesh.check.duplicates" && v["counts"].as_object().is_some_and(|c| c.values().any(positive)))
        || keeps_report(command, v);
    if warns { Tone::Warning } else { Tone::Ok }
}

/// Whether a `stopped` key anywhere in `v` says a pass stopped at its cap: `true`, a reason, or
/// a pass named or flagged (counts of why traced lines ended are not).
fn stopped(v: &Value, depth: usize) -> bool {
    if depth > MAX_DEPTH {
        return false;
    }
    let early = |x: &Value| match x {
        Value::Bool(b) => *b,
        Value::String(s) => !s.is_empty(),
        Value::Array(a) => a.iter().any(|y| y.as_str().is_some_and(|s| !s.is_empty())),
        Value::Object(o) => o.values().any(|y| *y == Value::Bool(true)),
        _ => false,
    };
    match v {
        Value::Object(o) => o.iter().any(|(k, x)| if k == "stopped" { early(x) } else { stopped(x, depth + 1) }),
        Value::Array(a) => a.iter().any(|x| stopped(x, depth + 1)),
        _ => false,
    }
}

/// Whether the field shell mesher's `field` says one of its passes stopped at its cap: the
/// fields' `stopped` levels, `repair_stopped` or `move_stopped`.
fn field_stopped(v: &Value) -> bool {
    let early = |x: &Value| *x == Value::Bool(true) || x.as_u64().is_some_and(|n| n > 0);
    v.get("field").and_then(Value::as_object).is_some_and(|o| o.iter().any(|(k, x)| k.ends_with("stopped") && early(x)))
}

/// The reply's warnings, joined: "cell `B/a` has a boundary no mesher takes (…); …". A CAD
/// file's import notes are left out: the panel tells them, the line only counts them (#1480).
pub(crate) fn warnings(v: &Value) -> Option<String> {
    let w = warning_list(v);
    (!w.is_empty()).then(|| w.join("; "))
}

/// The reply's warnings that are not a CAD file's import notes, one by one.
pub(crate) fn other_warnings(v: &Value) -> Vec<&str> {
    let notes = crate::reply::import_notes(v);
    v.get("warnings")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(Value::as_str)
        .filter(|w| !notes.iter().any(|n| n.text == *w))
        .collect()
}

/// A surface check's verdict: closed, or what keeps it from being closed.
fn verdict(v: &Value, valid: bool) -> String {
    if valid {
        let shells = v.get("shells").and_then(Value::as_array).map_or(0, Vec::len) as u64;
        return format!("Closed: 0 open edges, {}", count(shells, "shell"));
    }
    let defects = &v["defects"];
    let total = defects["count"].as_u64().unwrap_or(0);
    let listed: Vec<&str> = defects["listed"].as_array().into_iter().flatten().filter_map(|d| d["kind"].as_str()).collect();
    let open = listed.iter().all(|k| *k == "open_edge");
    match (open && listed.len() as u64 == total, total) {
        (true, t) => format!("Not closed: {}", count(t, "open edge")),
        (false, 0) => "Not valid".to_string(),
        (false, t) => format!("Not valid: {}", count(t, "defect")),
    }
}

/// `n` and `word`, plural when `n` is not one: "1 face", "8 open edges".
pub(crate) fn count(n: u64, word: &str) -> String {
    let n_text = fieldcraft_engine::thousands(usize::try_from(n).unwrap_or(usize::MAX));
    if n == 1 { format!("1 {word}") } else { format!("{n_text} {word}s") }
}

fn bodies(n: u64) -> String {
    if n == 1 { "1 body".to_string() } else { format!("{} bodies", fieldcraft_engine::thousands(usize::try_from(n).unwrap_or(usize::MAX))) }
}

/// Names joined: "A", "A and B", "A, B and C".
fn list(names: &[&str]) -> String {
    match names {
        [] => String::new(),
        [one] => (*one).to_string(),
        [first @ .., last] => format!("{} and {last}", first.join(", ")),
    }
}

/// A length of the reply, with the length unit it names.
fn length(v: &Value, x: f64) -> String {
    match v.pointer("/units/length").and_then(Value::as_str) {
        Some(u) => format!("{} {u}", quantity(x)),
        None => quantity(x),
    }
}

/// A point of the reply: "(50, 0, 0) mm".
fn point(v: &Value, p: &[Value]) -> String {
    let xyz: Vec<String> = p.iter().map(|x| x.as_f64().map_or_else(|| "—".to_string(), |x| quantity(crate::describe::sig3(x)))).collect();
    let text = format!("({})", xyz.join(", "));
    match v.pointer("/units/length").and_then(Value::as_str) {
        Some(u) => format!("{text} {u}"),
        None => text,
    }
}

/// A unit direction: "Z" or "−X" along a principal axis, else its components.
fn direction(d: &[Value]) -> String {
    let c: Vec<f64> = d.iter().filter_map(Value::as_f64).collect();
    let along: Vec<(&str, f64)> = ["X", "Y", "Z"].into_iter().zip(c.iter().copied()).filter(|(_, x)| *x != 0.0).collect();
    match (c.len(), along.as_slice()) {
        (3, [(axis, x)]) => format!("{}{axis}", if *x < 0.0 { "−" } else { "" }),
        _ => format!("({})", c.iter().map(|x| quantity(crate::describe::sig3(*x))).collect::<Vec<_>>().join(", ")),
    }
}

/// A file size: "9 KB", "318 KB", "2.4 MB".
fn size(bytes: u64) -> String {
    let kb = bytes as f64 / KILOBYTE as f64;
    if bytes < KILOBYTE {
        count(bytes, "byte")
    } else if kb < KILOBYTE as f64 {
        format!("{} KB", kb.round())
    } else {
        format!("{} MB", quantity(crate::describe::sig3(kb / KILOBYTE as f64)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn headline(command: &str, v: &Value, units: &DisplaySystem) -> Option<String> {
        own(command, v).or_else(|| general(v, units))
    }

    fn line(command: &str, v: Value) -> String {
        headline(command, &v, &DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS)).unwrap_or_else(|| panic!("no headline for {command}"))
    }

    /// Each well-known reply reads as one sentence that leads with its result.
    #[test]
    fn replies_lead_with_their_result() {
        let hex = json!({"bodies": [{"body": "Beam", "elements": 240, "kind": "hex8", "quality": {"min_scaled_jacobian": 1.0, "mean_scaled_jacobian": 1.0}}], "elements": 240, "nodes": 525});
        assert_eq!(line("mesh.hex.generate", hex), "240 hex8 elements, min scaled Jacobian 1.00");
        let tet = json!({"kind": "tet4", "elements": 3125, "bodies": [{"quality": {"mesh": {"min_dihedral": 36.54, "min_scaled_jacobian": 0.38}}}]});
        assert_eq!(line("mesh.tet.generate", tet), "3,125 tet4 elements, smallest dihedral angle 36.5°");
        let shell = json!({"kind": "tri3", "elements": 994, "min_angle": 31.67, "quality": {"scaled_jacobian": null}});
        assert_eq!(line("mesh.shell", shell), "994 tri3 elements, smallest angle 31.7°");
        let octree = json!({"elements": 154710, "bodies": [{"kind": "hex8", "quality": {"min_scaled_jacobian": 0.3812}, "grid": {"levels": 4, "thinnest_wall": 2.0}}]});
        assert_eq!(line("mesh.hex.octree", octree), "154,710 hex8 elements, min scaled Jacobian 0.38, 4 octree levels (thinnest wall 2 mm)");

        let closed = json!({"valid": true, "shells": [{"genus": 0}], "faces": 6, "feature_corners": 8});
        assert_eq!(line("mesh.surface.check", closed), "Closed: 0 open edges, 1 shell");
        let open = json!({"valid": false, "defects": {"count": 8, "listed": vec![json!({"kind": "open_edge"}); 8]}});
        assert_eq!(line("mesh.surface.check", open), "Not closed: 8 open edges");
        assert_eq!(line("geometry.stitch", json!({"open_before": 8, "open_after": 0, "merged": 4})), "8 open edges stitched; the surface is closed");
        assert_eq!(line("geometry.stitch", json!({"open_before": 8, "open_after": 2})), "6 open edges of 8 stitched; 2 still open");

        let absorbed = json!({"absorbed": [{"face": "F4", "into": "F3:bore"}, {"face": "F5", "into": "F3:bore"}], "skipped": []});
        assert_eq!(line("geometry.face.absorb", absorbed), "2 faces absorbed into F3:bore");
        let step = json!({"bodies": 30, "bytes": 326200, "path": "/tmp/x/part.step"});
        assert_eq!(line("geometry.export.step", step), "Wrote 30 bodies to part.step (319 KB)");

        let axis = json!({"type": "axis", "name": "Axis-1", "direction": [0.0, 0.0, 1.0], "point": [0.0, 0.0, 0.0], "units": {"length": "mm"}});
        assert_eq!(line("geometry.datum.axis", axis), "Datum axis Axis-1 along Z");
        let plane = json!({"type": "plane", "name": "Mid", "normal": [1.0, 0.0, 0.0], "point": [50.0, 0.0, 0.0], "units": {"length": "mm"}});
        assert_eq!(line("geometry.datum", plane), "Datum plane Mid normal to X through (50, 0, 0) mm");
        let partition = json!({"bodies": ["Beam/a", "Beam/b"], "cells": ["Beam/a", "Beam/b"], "split": ["Beam"], "cut_faces": 2, "name": "Half"});
        assert_eq!(line("geometry.partition", partition), "Cut Beam into 2 cells");
        assert_eq!(
            line("geometry.faces.merge", json!({"body": "Beam", "brep_faces": 2, "face": "merge:M", "name": "M"})),
            "2 faces merged into merge:M"
        );
        let seeded = json!({"seeded": 1, "seeds": [{"count": 4, "edge": {"body": "Beam", "edge": "E1"}}], "units": {"length": "mm"}});
        assert_eq!(line("mesh.seed.edge", seeded), "Seeded 1 edge: 4 elements");

        let mirror = json!({"elements": 320, "nodes": 500, "on_plane": 94, "images": [], "replaced": []});
        assert_eq!(line("mesh.mirror", mirror), "Mirrored: 320 elements, 94 nodes merged on the plane");
        let clean = json!({"counts": {"coincident": 0, "cracks": 0, "duplicate_elements": 0, "free_edges": 0}, "summary": "0 coincident nodes, …"});
        assert_eq!(line("mesh.check.duplicates", clean), "No coincident nodes, duplicate elements, crack faces or free edges");
        let cracked = json!({"counts": {"coincident": 2348, "cracks": 3612, "duplicate_elements": 0, "free_edges": 0}});
        assert_eq!(line("mesh.check.duplicates", cracked), "2,348 coincident nodes, 3,612 crack faces");
        assert_eq!(line("mesh.size.global", json!({"size": 5.0, "units": {"length": "mm"}})), "Global size 5 mm");
        let cells = json!({"cells": [{"kind": "hex8", "method": "extrude"}, {"kind": "hex8", "method": "mapped"}, {"kind": "tet4", "method": "tet"}],
            "interfaces": [{"joined": "merged"}, {"joined": "merged"}, {"joined": "tied"}], "elements": 900});
        assert_eq!(line("mesh.cells", cells), "3 cells: 2 hex, 1 tet; 2 interfaces merged, 1 tied");
        let frame = json!({"elements": 15, "kind": "beam2", "curves": 4, "crossings": {"count": 0, "listed": []}, "unjoined": {"count": 0, "listed": []}, "checked": true});
        assert_eq!(line("mesh.line.generate", frame.clone()), "15 beam2 elements on 4 curves");
        assert_eq!(tone("mesh.line.generate", &frame), Tone::Ok);
        let crossed = json!({"elements": 6, "kind": "rod2", "curves": 2, "units": {"length": "mm"},
            "crossings": {"count": 1, "listed": [{"curves": ["l1", "l2"], "at": [500.0, 500.0, 0.0]}]}, "unjoined": {"count": 0, "listed": []}, "checked": true});
        assert_eq!(line("mesh.line.generate", crossed.clone()), "6 rod2 elements on 2 curves; 1 crossing not joined: l1 × l2 at (500, 500, 0) mm");
        assert_eq!(tone("mesh.line.generate", &crossed), Tone::Warning);
        let portal = json!({"elements": 11, "kind": "beam2", "curves": 3, "frame": "Frame Member 1", "sections": 2,
            "members": [{"unsectioned": null}, {"unsectioned": null}, {"unsectioned": "its rounded corners …"}],
            "crossings": {"count": 0, "listed": []}, "unjoined": {"count": 0, "listed": []}, "checked": true});
        assert_eq!(line("mesh.line.generate", portal.clone()), "11 beam2 elements on 3 curves; 2 beam sections (1 member without one)");
        // The member without a section keeps the report, with its reason; a rod frame's do not.
        let mut portal = portal;
        portal["unsectioned"] = json!(1);
        assert!(keeps_report("mesh.line.generate", &portal));
        let mut rods = portal.clone();
        rods["kind"] = json!("rod2");
        rods["unsectioned"] = json!(3);
        assert!(!keeps_report("mesh.line.generate", &rods));
        assert_eq!(line("mesh.line.generate", rods), "11 rod2 elements on 3 curves");
        // A skipped curve is said, and keeps the report with its reason.
        let skipped = json!({"elements": 4, "kind": "beam2", "curves": 1, "skipped": [{"curve": "s1", "why": "it has no length"}],
            "crossings": {"count": 0, "listed": []}, "unjoined": {"count": 0, "listed": []}, "checked": true});
        assert_eq!(line("mesh.line.generate", skipped.clone()), "4 beam2 elements on 1 curve; 1 curve skipped");
        assert!(keeps_report("mesh.line.generate", &skipped));
        // Beams a rotation left as they were are said, and keep the report with each reason.
        let turned = |skipped: serde_json::Value| json!({"changed": 2, "not_beams": 0, "skipped": skipped, "orientations": []});
        let all = turned(json!({"count": 0, "listed": []}));
        assert_eq!(line("model.beam.rotate", all.clone()), "2 beams turned");
        assert_eq!((tone("model.beam.rotate", &all), keeps_report("model.beam.rotate", &all)), (Tone::Ok, false));
        let some = turned(json!({"count": 1, "listed": [{"element": 7, "why": "it runs along both"}]}));
        assert_eq!(line("model.beam.orient", some.clone()), "2 beams oriented; 1 beam skipped (it runs along both)");
        assert_eq!((tone("model.beam.orient", &some), keeps_report("model.beam.orient", &some)), (Tone::Warning, true));
        // More crossings than the reply lists.
        let listed: Vec<serde_json::Value> = (0..100).map(|_| json!({"curves": ["l1", "l2"], "at": [0.0, 0.0, 0.0]})).collect();
        let many = json!({"elements": 6, "kind": "beam2", "curves": 2, "units": {"length": "mm"},
            "crossings": {"count": 225, "listed": listed}, "unjoined": {"count": 0, "listed": []}, "checked": true});
        assert!(line("mesh.line.generate", many).ends_with("and 224 more (the reply lists 100)"));
        let open = json!({"name": "hollow-box", "bodies": ["Case"], "errors": [], "model": "kept"});
        assert_eq!(line("geometry.open", open), "Opened hollow-box: 1 body");
        let failed = json!({"name": "bracket", "bodies": ["A", "B"], "errors": [{"feature": "Fillet1"}], "model": "new"});
        assert_eq!(line("geometry.open", failed), "Opened bracket as a new model: 2 bodies, 1 feature failed to rebuild");
        let mid = json!({"name": "Mid", "solid": "Case", "body": "Case/Mid", "area": 4768.0, "sheets": vec![json!({}); 6],
            "thicknesses": [{"thickness": 2.0, "geometry": []}], "units": {"length": "mm", "area": "mm²"}});
        assert_eq!(line("geometry.midsurface", mid), "Case › Mid: 6 surfaces, 4,770 mm², 2 mm");
        let beam = json!({"name": "Mid", "solid": "Beam", "area": 13600.0, "sheets": vec![json!({}); 3],
            "thicknesses": [{"thickness": 3.0}, {"thickness": 4.0}], "units": {"length": "mm", "area": "mm²"}});
        assert_eq!(line("geometry.midsurface", beam), "Beam › Mid: 3 surfaces, 13,600 mm², 3–4 mm");
        assert_eq!(
            line("assembly.instance", json!({"count": 0, "active": 0, "suppressed": 0, "instances": []})),
            "No assembly instances in the design"
        );
    }

    /// An invalid, open, stopped or troubled result is a warning; a clean one is not.
    #[test]
    fn troubled_results_are_warnings() {
        assert_eq!(tone("mesh.surface.check", &json!({"valid": false, "defects": {"count": 8}})), Tone::Warning);
        assert_eq!(tone("mesh.surface.check", &json!({"valid": true, "shells": []})), Tone::Ok);
        assert_eq!(tone("geometry.stitch", &json!({"open_before": 8, "open_after": 2})), Tone::Warning);
        assert_eq!(tone("geometry.stitch", &json!({"open_before": 8, "open_after": 0})), Tone::Ok);
        let shell = json!({"kind": "tri3", "elements": 994, "stopped": {"split": false, "collapse": false, "flip": true, "delaunay": false}});
        assert_eq!(tone("mesh.shell", &shell), Tone::Warning);
        let mesh_units = DisplaySystem::default();
        assert!(general(&shell, &mesh_units).is_some_and(|l| l.ends_with("a pass stopped at its cap (mesh again with more passes)")));
        // The field method's own caps, each in its key; none reached is clean.
        for (key, at, clean) in
            [("stopped", json!(2), json!(0)), ("repair_stopped", json!(true), json!(false)), ("move_stopped", json!(true), json!(false))]
        {
            let field = |value: Value| json!({"kind": "quad4", "elements": 994, "field": {key: value}});
            assert_eq!(tone("mesh.shell", &field(at.clone())), Tone::Warning, "{key}");
            assert!(general(&field(at), &mesh_units).is_some_and(|l| l.ends_with("a pass of the field method stopped at its cap")), "{key}");
            assert_eq!(tone("mesh.shell", &field(clean)), Tone::Ok, "{key}");
        }
        let tet = json!({"kind": "tet4", "elements": 9, "bodies": [{"quality": {"mesh": {"min_dihedral": 30.0}, "stopped": ["improve: pass cap"]}}]});
        assert_eq!(tone("mesh.tet.generate", &tet), Tone::Warning);
        let clean_tet = json!({"kind": "tet4", "elements": 9, "bodies": [{"quality": {"stopped": []}}]});
        assert_eq!(tone("mesh.tet.generate", &clean_tet), Tone::Ok);
        assert_eq!(tone("results.streamlines", &json!({"traced": {"stopped": {"boundary": 4, "solid": 1}}})), Tone::Ok);
        assert_eq!(tone("mesh.quality", &json!({"invalid": {"count": 3, "labels": [1, 2, 3]}, "skipped": {}})), Tone::Warning);
        assert_eq!(tone("mesh.quality", &json!({"invalid": {"count": 0, "labels": []}, "skipped": {}})), Tone::Ok);
        assert_eq!(tone("mesh.check.duplicates", &json!({"counts": {"coincident": 7, "cracks": 0}})), Tone::Warning);
        assert_eq!(tone("mesh.check.duplicates", &json!({"counts": {"coincident": 0, "cracks": 0}})), Tone::Ok);
        assert_eq!(tone("model.check", &json!({"errors": 2, "warnings": 0})), Tone::Warning);
        // Solve runs every step: a step's warnings are its reply's.
        let solved = json!({"steps": [{"step": "Heat", "summary": {"warnings": ["too cold"]}}, {"step": "Load", "summary": {}}]});
        assert_eq!((tone("solve.run", &solved), warning_list(&solved)), (Tone::Warning, vec!["Heat: too cold".to_string()]));
        assert_eq!(warnings(&solved).as_deref(), Some("Heat: too cold"));
        assert_eq!(tone("solve.run", &json!({"steps": [{"step": "Load", "summary": {"warnings": []}}]})), Tone::Ok);
        assert_eq!(tone("geometry.partition", &json!({"cells": [], "warnings": ["cell `B/a` has a boundary no mesher takes"]})), Tone::Warning);
    }

    /// Names in backticks read as their words, or as themselves without the backticks.
    #[test]
    fn engine_text_reads_plainly() {
        let word = |n: &str| (n == "F1:+z").then(|| "Face 1 · top".to_string());
        assert_eq!(plain("the wall between `F1:+z` and `F2:-z` is chunky", &word), "the wall between Face 1 · top and F2:-z is chunky");
        assert_eq!(plain("no names here", &word), "no names here");
    }

    /// A reply with no well-known key has no headline: the caller says it another way.
    #[test]
    fn unknown_replies_have_no_headline() {
        let units = DisplaySystem::default();
        assert_eq!(headline("model.set.create", &json!({"name": "all"}), &units), None);
        assert_eq!(headline("any", &json!({"faces": 7, "active": 0}), &units), None);
    }
}
