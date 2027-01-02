//! `deck.check`: what a solver deck becomes, before anything is replaced or written. The deck
//! goes through the reader, the model check and (with `to`) the writer that `deck.read` and
//! `deck.write` use, in a session of its own: the open model, its results, path and undo history
//! are only read for their defaults, and no file is written.
//!
//! It reports what FieldCraft does with the deck. Neither the deck nor the converted one is run
//! by another solver here, and the units of a deck that states none are the caller's word.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_decks::abaqus::read::{Unknown, UnreadKind};
use fieldcraft_model::units::{DisplaySystem, Preset, Quantity};
use fieldcraft_model::{Elastic, Load, Model, Severity};
use serde_json::{Value, json};

use super::{Parsed, Source, WRITE, opt, parse, units_param, writer};
use crate::cmd::LISTED;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CHECK: CommandSpec = CommandSpec {
    id: "deck.check",
    label: "Check Deck Conversion",
    params: r#"{"format":"abaqus|lsdyna","path":"part.inp","units"?:"mm-t-s-N-MPa|m-kg-s-N-Pa|mm-kg-ms-kN-GPa|mm-g-ms-N-MPa|in-lbf-s-psi","to"?:"abaqus|nastran|lsdyna","to_units"?:"m-kg-s-N-Pa","steps"?:["Bend"]} — what a deck would become, changing and writing nothing: reads it as deck.read does and, with `to`, writes the result in memory as deck.write does, in `to_units` (default: the source's) and with only `steps` of the deck when given. Replies {source: {format, path, units, units_from: parameter|deck|display, fingerprint}, counts, data: [{item, count, status: retained|converted|derived|unsupported|unverified, note}], names: [{kind, name, from}] (names the reader made or paired with ids) and names_count, steps: [{name, line, boundary_conditions, loads, unread: {kind: count}}], unread: [{keyword, kind: output_request|support|constraint|load|step|material|contact|other, line, step}] with unread_count and unread_by_kind, only_output_lost, quantities: [{item, source: {value, unit}, converted: {value, unit}}], findings (the model check's) and findings_count, model_ready (no finding is an error), warnings, conversion (with `to`): {format, units, ready, refused, warnings, bytes}, fingerprint}. `source.fingerprint` changes with the deck and its units, and deck.read takes it as `checked`; `fingerprint` also with `to`, `to_units` and `steps`: a report holds only while they are the same. Neither deck is run by another solver"#,
    form: Some(crate::cmd::forms::DECK_CHECK),
    kind: CommandKind::Session,
    requires: &[],
    run: check,
};

fn check(s: &mut Session, p: &Value) -> Result<Value> {
    let to = opt::<&str>(p, "to")?.map(writer).transpose()?;
    let to_units = units_param(p, "to_units")?;
    let steps: Option<Vec<String>> = opt(p, "steps")?;
    if to.is_none() && (to_units.is_some() || steps.is_some()) {
        return Err(EngineError::invalid("to", "choose the format to convert to, which `to_units` and `steps` are for"));
    }
    let mut parsed = parse(s, p)?;
    let target = to_units.unwrap_or(parsed.units);
    let fingerprint = fieldcraft_io::sha256_hex(
        json!([env!("CARGO_PKG_VERSION"), parsed.fingerprint, to.map(|f| f.name), to.map(|_| target.label()), steps]).to_string().as_bytes(),
    );
    if let Some(name) = steps.iter().flatten().find(|name| parsed.model.step(name).is_none()) {
        let known: Vec<&str> = parsed.model.steps().iter().map(|s| s.name.as_str()).take(LISTED).collect();
        return Err(EngineError::invalid(
            "steps",
            format!(
                "the deck gives no step `{}` (it gives {})",
                name.chars().take(80).collect::<String>(),
                if known.is_empty() { "none".into() } else { known.join(", ") }
            ),
        ));
    }

    // The checks deck.write makes of the open session, made of the deck's model, and its writer.
    let mut written = None;
    if let Some(format) = to {
        let mut probe = Session { model: std::mem::take(&mut parsed.model), limits: s.limits, ..Session::default() };
        written = Some(match probe.availability(&WRITE) {
            Err(missing) => Err(missing.to_string()),
            Ok(()) => match format.write_steps(&probe.model, steps.as_deref(), target).map_err(EngineError::from) {
                Err(e) if e.is_cancelled() => return Err(e),
                Err(e) => Err(e.to_string()),
                Ok(deck) => Ok(deck),
            },
        });
        parsed.model = std::mem::take(&mut probe.model);
    }
    let sets = written.as_ref().and_then(|w| w.as_ref().ok()).map(|deck| &deck.sets);

    let findings = parsed.model.check();
    let (names, names_count) = names(&parsed);
    let mut out = json!({
        "source": {
            "format": parsed.format(), "path": parsed.path, "units": parsed.units.label(), "units_from": parsed.units_from,
            "fingerprint": parsed.fingerprint,
        },
        "counts": parsed.counts(),
        "data": data(&parsed, if to.is_some() { target } else { Preset::MKgS }, sets),
        "names": names, "names_count": names_count,
        "steps": steps_read(&parsed),
        "quantities": quantities(&parsed.model, parsed.units, if to.is_some() { target } else { Preset::MKgS }),
        "findings": findings.iter().take(LISTED).collect::<Vec<_>>(), "findings_count": findings.len(),
        "model_ready": !findings.iter().any(|d| d.severity == Severity::Error),
        "warnings": parsed.warnings,
        "fingerprint": fingerprint,
    });
    let unread = parsed.source.unread();
    let by_kind = count_kinds(unread);
    out["only_output_lost"] = json!(by_kind.keys().all(|k| *k == UnreadKind::Output));
    out["unread_by_kind"] = kinds_json(&by_kind);
    out["unread_count"] = json!(unread.len());
    out["unread"] = unread
        .iter()
        .take(LISTED)
        .map(|u| json!({"keyword": u.keyword, "kind": u.kind().name(), "line": u.line, "step": parsed.source.step_at(u.line).map(|s| &s.name)}))
        .collect();
    if let Some((format, written)) = to.zip(written.as_ref()) {
        let (ready, refused, warnings, bytes) = match written {
            Ok(deck) => (true, None, json!(deck.warnings.iter().take(LISTED).collect::<Vec<_>>()), Some(deck.text.len())),
            Err(why) => (false, Some(why), json!([]), None),
        };
        out["conversion"] =
            json!({"format": format.name, "units": target.label(), "ready": ready, "refused": refused, "warnings": warnings, "bytes": bytes});
    }
    Ok(out)
}

fn count_kinds<'a>(unread: impl IntoIterator<Item = &'a Unknown>) -> BTreeMap<UnreadKind, usize> {
    let mut out = BTreeMap::new();
    for u in unread {
        *out.entry(u.kind()).or_default() += 1;
    }
    out
}

fn kinds_json(kinds: &BTreeMap<UnreadKind, usize>) -> Value {
    Value::Object(kinds.iter().map(|(k, n)| (k.name().to_string(), json!(n))).collect())
}

/// The steps the reader gives, with what of each stays unread.
fn steps_read(parsed: &Parsed) -> Vec<Value> {
    let mut lost: BTreeMap<&str, BTreeMap<UnreadKind, usize>> = BTreeMap::new();
    for u in parsed.source.unread() {
        if let Some(step) = parsed.source.step_at(u.line).filter(|s| s.read) {
            *lost.entry(&step.name).or_default().entry(u.kind()).or_default() += 1;
        }
    }
    let line = |name: &str| parsed.source.steps().iter().find(|s| s.read && s.name == name).map(|s| s.line);
    let steps = parsed.model.steps().iter().take(LISTED);
    steps
        .map(|s| {
            json!({
                "name": s.name, "line": line(&s.name), "procedure": s.procedure.name(),
                "boundary_conditions": s.boundary_conditions.len(), "loads": s.loads.len(),
                "unread": kinds_json(lost.get(s.name.as_str()).unwrap_or(&BTreeMap::new())),
            })
        })
        .collect()
}

/// The names the reader made, or paired with the deck's numbers, with where each comes from: the
/// first [`LISTED`], and how many there are.
fn names(parsed: &Parsed) -> (Vec<Value>, usize) {
    let m = &parsed.model;
    let mut out: Vec<(&str, &str, String)> = Vec::new();
    match &parsed.source {
        Source::Lsdyna { names, generated, .. } => {
            out.extend(names.iter().map(|n| (n.kind, n.name.as_str(), format!("id {}", n.id))));
            out.extend(generated.iter().map(|g| (g.kind, g.name.as_str(), format!("line {}", g.line))));
        }
        Source::Abaqus { steps, generated_sets, .. } => {
            // The format names neither sections nor the rows of a step (`*SOLID SECTION`, `*CLOAD`).
            out.extend(m.sections().iter().map(|(n, s)| ("section", n.as_str(), format!("the section of set {}", s.set))));
            out.extend(m.reference_points().iter().map(|(n, r)| ("reference_point", n.as_str(), format!("node {}", r.label))));
            out.extend(generated_sets.iter().map(|n| ("set", n.as_str(), "node labels in a step".to_string())));
            let used = |loads: bool, name: &str| {
                let step = m.steps().iter().find(|s| if loads { s.loads.contains(name) } else { s.boundary_conditions.contains(name) });
                step.map_or_else(|| "a step".to_string(), |s| format!("step {}", s.name))
            };
            // Only the rows shown need their step found.
            let room = |out: &Vec<(&str, &str, String)>| LISTED.saturating_sub(out.len());
            let n = room(&out);
            out.extend(m.boundary_conditions().keys().take(n).map(|n| ("boundary_condition", n.as_str(), used(false, n))));
            let n = room(&out);
            out.extend(m.loads().keys().take(n).map(|n| ("load", n.as_str(), used(true, n))));
            out.extend(steps.iter().filter(|s| s.generated).map(|s| ("step", s.name.as_str(), format!("the unnamed step at line {}", s.line))));
            let count = m.sections().len()
                + m.reference_points().len()
                + generated_sets.len()
                + m.boundary_conditions().len()
                + m.loads().len()
                + steps.iter().filter(|s| s.generated).count();
            return (rows(&out), count);
        }
    }
    (rows(&out), out.len())
}

fn rows(names: &[(&str, &str, String)]) -> Vec<Value> {
    names.iter().take(LISTED).map(|(kind, name, from)| json!({"kind": kind, "name": name, "from": from})).collect()
}

/// What becomes of each kind of data between the deck and `target`. `written` are the sets the converted deck names, when
/// there is one.
fn data(parsed: &Parsed, target: Preset, written: Option<&BTreeSet<String>>) -> Vec<Value> {
    let m = &parsed.model;
    let mut out = Vec::new();
    let mut row = |item: &str, count: usize, status: &str, note: &str| {
        if count > 0 {
            out.push(json!({"item": item, "count": count, "status": status, "note": note}));
        }
    };
    let same = parsed.units == target;
    let number = if same { "retained" } else { "converted" };
    let from_to = format!("from {} to {}", parsed.units.label(), target.label());
    let note = if same { "the same units" } else { from_to.as_str() };
    row("node labels", m.nodes().len(), "retained", "as in the deck");
    row("element labels", m.elements().len(), "retained", "as in the deck");
    row("node coordinates", m.nodes().len(), number, note);
    row("material constants", m.materials().len(), number, note);
    row("section dimensions", m.sections().len(), number, note);
    row("load values", m.loads().len(), number, note);
    let made = |name: &String| match &parsed.source {
        Source::Abaqus { generated_sets, .. } => generated_sets.contains(name),
        // Sets, sections and materials are numbers in the format: `names` pairs them.
        Source::Lsdyna { .. } => true,
    };
    let (kept, dropped): (Vec<&String>, Vec<&String>) = m.sets().keys().partition(|name| written.is_none_or(|w| w.contains(*name)));
    let derived = kept.iter().filter(|name| made(name)).count();
    row("sets named in the deck", kept.len().saturating_sub(derived), "retained", "");
    row("sets", derived, "derived", "named by the reader");
    row("sets left out", dropped.len(), "unsupported", "the converted deck does not name them; supports and loads on them keep their nodes");
    row("sections", m.sections().len(), "derived", "named by the reader");
    row("reference points", m.reference_points().len(), "derived", "named by the reader from their node");
    row("boundary conditions", m.boundary_conditions().len(), "derived", "grouped by target and named by the reader");
    row("loads", m.loads().len(), "derived", "grouped by target and named by the reader");
    for (kind, count) in count_kinds(parsed.source.unread()) {
        let note = if kind == UnreadKind::Output {
            "not read; the solution does not depend on it"
        } else {
            "not read; the analysis is not the deck's without it"
        };
        row(kind.name(), count, "unsupported", note);
    }
    let note = match parsed.units_from {
        "deck" => return out,
        "parameter" => "the deck states no units: these are the ones asked for",
        _ => "the deck states no units: these are the display system's",
    };
    row("units", 1, "unverified", note);
    out
}

/// A few magnitudes in both unit systems, each with its unit: numbers that look alike with
/// different units are a wrong conversion.
fn quantities(m: &Model, source: Preset, target: Preset) -> Vec<Value> {
    let (from, to) = (DisplaySystem::new(source), DisplaySystem::new(target));
    let mut out = Vec::new();
    let mut row = |item: String, q: Quantity, si: f64| {
        let shown = |system: &DisplaySystem| json!({"value": system.express(q, si).ok(), "unit": system.symbol(q)});
        if out.len() < LISTED {
            out.push(json!({"item": item, "source": shown(&from), "converted": shown(&to)}));
        }
    };
    for (axis, name) in ["x", "y", "z"].into_iter().enumerate() {
        let at = || m.nodes().values().filter_map(|n| n.xyz.get(axis).copied());
        let (low, high) = at().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
        if high >= low {
            row(format!("mesh extent in {name}"), Quantity::Length, high - low);
        }
    }
    for (name, material) in m.materials() {
        match material.elastic {
            Some(Elastic::Isotropic { young, .. }) => row(format!("material `{name}`: Young's modulus"), Quantity::Pressure, young),
            Some(Elastic::EngineeringConstants { young, .. }) => {
                for (k, e) in young.into_iter().enumerate() {
                    row(format!("material `{name}`: E{}", k + 1), Quantity::Pressure, e);
                }
            }
            None => {}
        }
        if let Some(density) = material.density {
            row(format!("material `{name}`: density"), Quantity::Density, density);
        }
    }
    for (name, load) in m.loads() {
        if let Load::Force { vector: [x, y, z], distribution, .. } = load {
            let each = if *distribution == fieldcraft_model::Distribution::PerNode { " at each node" } else { "" };
            row(format!("load `{name}`: force{each}"), Quantity::Force, libm::hypot(libm::hypot(*x, *y), *z));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    use super::*;

    /// A tetrahedron held at its base and pulled at its apex: base corners (0,0,0), (10,0,0) and
    /// (0,10,0) mm, apex (0,0,10) mm, E = 2000 MPa, ν = 0, 10 N along Z. Its axial stiffness is
    /// E V / h² with V = 1000/6 mm³ and h = 10 mm, so the apex moves 0.003 mm.
    const TET: &str = "*NODE\n1,0,0,0\n2,10,0,0\n3,0,10,0\n4,0,0,10\n*ELEMENT,TYPE=C3D4,ELSET=Solid\n1,1,2,3,4\n*NSET,NSET=Base\n1,2,3\n*NSET,NSET=Apex\n4\n*MATERIAL,NAME=Soft\n*ELASTIC\n2000,0\n*SOLID SECTION,ELSET=Solid,MATERIAL=Soft\n,\n*STEP,NAME=Pull\n*STATIC\n*BOUNDARY\nBase,1,3\n*CLOAD\nApex,3,10\n*OUTPUT,FIELD\n*END STEP\n";
    const MM: &str = "mm-t-s-N-MPa";
    const SI: &str = "m-kg-s-N-Pa";

    fn folder(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("fieldcraft-deck-check-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn write(dir: &Path, name: &str, text: &str) -> String {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path.to_string_lossy().into_owned()
    }

    fn row<'a>(r: &'a Value, item: &str) -> &'a Value {
        r["data"].as_array().unwrap().iter().find(|d| d["item"] == item).unwrap_or(&Value::Null)
    }

    fn finding(r: &Value, text: &str) -> bool {
        r["findings"].as_array().unwrap().iter().any(|f| f["message"].as_str().is_some_and(|m| m.contains(text)))
    }

    /// #1972: the check reports the conversion and touches nothing; the same steps done for real
    /// give 0.003 mm and −10 N in the target reader.
    #[test]
    fn a_check_changes_nothing_and_the_conversion_it_describes_solves_the_same() {
        let dir = folder("tet");
        let path = write(&dir, "tet.inp", TET);
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("file.save_as", &json!({"path": dir.join("open.fieldcraft")})).unwrap();
        s.execute("model.set.create", &json!({"name": "later", "nodes": [1]})).unwrap();
        let files = std::fs::read_dir(&dir).unwrap().count();
        let before = s.clone();
        let params = json!({"format": "abaqus", "path": path, "units": MM, "to": "abaqus", "to_units": SI, "steps": ["Pull"]});
        let r = s.execute("deck.check", &params).unwrap();
        assert_eq!(s.model, before.model);
        assert_eq!(s.journal, before.journal);
        assert_eq!((s.revision(), s.is_dirty(), s.undo_depth()), (before.revision(), before.is_dirty(), before.undo_depth()));
        assert_eq!((&s.path, s.results.len(), &s.results_view), (&before.path, before.results.len(), &before.results_view));
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), files, "no file is written");

        assert_eq!((&r["source"]["units"], &r["source"]["units_from"]), (&json!(MM), &json!("parameter")));
        assert_eq!((&r["counts"]["nodes"], &r["counts"]["elements"]["tet4"]), (&json!(4), &json!(1)));
        assert_eq!(row(&r, "node labels")["status"], "retained");
        assert_eq!(row(&r, "node coordinates")["status"], "converted");
        assert_eq!(row(&r, "sections")["status"], "derived");
        assert_eq!(row(&r, "output_request")["status"], "unsupported");
        assert_eq!(row(&r, "units")["status"], "unverified");
        assert_eq!(r["unread"], json!([{"keyword": "OUTPUT", "kind": "output_request", "line": 23, "step": "Pull"}]));
        assert_eq!((&r["only_output_lost"], &r["model_ready"]), (&json!(true), &json!(true)));
        assert_eq!(r["steps"][0]["line"], 17);
        assert!(r["names"].as_array().unwrap().iter().any(|n| n["kind"] == "section" && n["name"] == "Section1"), "{r}");
        let quantity = |item: &str| r["quantities"].as_array().unwrap().iter().find(|q| q["item"] == item).unwrap().clone();
        let near = |v: &Value, x: f64| (v.as_f64().unwrap() - x).abs() <= 1e-9 * x;
        let z = quantity("mesh extent in z");
        assert!(near(&z["source"]["value"], 10.0) && near(&z["converted"]["value"], 0.01), "{z}");
        assert_eq!((&z["source"]["unit"], &z["converted"]["unit"]), (&json!("mm"), &json!("m")));
        let e = quantity("material `Soft`: Young's modulus");
        assert!(near(&e["source"]["value"], 2000.0) && near(&e["converted"]["value"], 2e9), "{e}");
        assert_eq!((&r["conversion"]["ready"], &r["conversion"]["refused"]), (&json!(true), &Value::Null), "{r}");

        // The steps the check described, done.
        let converted = dir.join("tet-si.inp");
        s.execute("deck.read", &json!({"format": "abaqus", "path": path, "units": MM, "checked": r["source"]["fingerprint"]})).unwrap();
        let w = s.execute("deck.write", &json!({"format": "abaqus", "path": converted, "units": SI, "steps": ["Pull"]})).unwrap();
        assert_eq!(w["bytes"], r["conversion"]["bytes"]);
        s.execute("deck.read", &json!({"format": "abaqus", "path": converted, "units": SI})).unwrap();
        s.execute("model.units", &json!({"system": MM})).unwrap();
        s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "Pull", "nodes": [1, 2, 3, 4]})).unwrap();
        let nodes = probe["nodes"].as_array().unwrap();
        assert!(near(&nodes[3]["displacement"][2], 0.003), "{probe}");
        let reaction: f64 = nodes.iter().filter_map(|n| n["reaction"][2].as_f64()).sum();
        assert!((reaction + 10.0).abs() < 1e-9, "{probe}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Wrong units, a missing support and lost data each say so in a way of their own.
    #[test]
    fn each_problem_has_its_own_diagnostic() {
        let dir = folder("problems");
        let mut s = Session::default();
        let mut check = |text: &str, units: &str, to: Option<&str>| {
            let path = write(&dir, "deck.inp", text);
            let mut p = json!({"format": "abaqus", "path": path, "units": units});
            if let Some(to) = to {
                p["to"] = json!(to);
            }
            s.execute("deck.check", &p).unwrap()
        };
        const FREE: &str = "no boundary condition is active";
        const MODULUS: &str = "Young's modulus";
        let good = check(TET, MM, Some("abaqus"));
        assert!(!finding(&good, FREE) && !finding(&good, MODULUS), "{good}");
        assert_eq!(good["conversion"]["units"], MM, "the source's units by default");
        // Millimetre numbers read as metres.
        let metres = check(TET, SI, None);
        assert!(finding(&metres, MODULUS) && !finding(&metres, FREE), "{metres}");
        assert!(metres.get("conversion").is_none());
        assert_ne!(metres["source"]["fingerprint"], good["source"]["fingerprint"]);
        // No support: the step comes over, and the check says it is free.
        let free = check(&TET.replace("*BOUNDARY\nBase,1,3\n", ""), MM, None);
        assert!(finding(&free, FREE) && !finding(&free, MODULUS), "{free}");
        assert_eq!((&free["steps"][0]["boundary_conditions"], &free["only_output_lost"]), (&json!(0), &json!(true)));
        // A support the reader cannot map leaves the step out: more than output is lost.
        let lost = check(&TET.replace("Base,1,3", "Base,11,11"), MM, Some("abaqus"));
        assert_eq!((&lost["counts"]["steps"], &lost["only_output_lost"]), (&json!(0), &json!(false)), "{lost}");
        for kind in ["output_request", "support", "load", "step"] {
            assert!(lost["unread_by_kind"][kind].as_u64().is_some_and(|n| n > 0), "{kind}: {lost}");
        }
        // What is lost says which step it was in, though the step was not read.
        let unread = lost["unread"].as_array().unwrap();
        assert!(unread.iter().any(|u| u["kind"] == "support" && u["step"] == "Pull"), "{lost}");
        // Without its section the model is not one deck.write takes.
        let bare = check(&TET.replace("*SOLID SECTION,ELSET=Solid,MATERIAL=Soft\n,\n", ""), MM, Some("nastran"));
        assert_eq!((&bare["conversion"]["ready"], &bare["conversion"]["bytes"]), (&json!(false), &Value::Null));
        assert!(bare["conversion"]["refused"].as_str().is_some_and(|m| !m.is_empty()), "{bare}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The sets are those the chosen format's writer names, not all that were read.
    #[test]
    fn sets_that_the_converted_deck_leaves_out_are_not_retained() {
        let dir = folder("sets");
        let path =
            write(&dir, "deck.inp", &TET.replace("*MATERIAL,", "*NSET,NSET=Probe\n1,4\n*MATERIAL,").replace("*ELASTIC", "*DENSITY\n1e-9\n*ELASTIC"));
        let mut s = Session::default();
        let mut sets = |to: Option<&str>| {
            let mut p = json!({"format": "abaqus", "path": path, "units": MM});
            if let Some(to) = to {
                p["to"] = json!(to);
            }
            let r = s.execute("deck.check", &p).unwrap();
            assert!(to.is_none() || r["conversion"]["ready"] == true, "{r}");
            let count = |item: &str| row(&r, item)["count"].as_u64().unwrap_or(0);
            assert_eq!(count("sets named in the deck") + count("sets left out"), 4, "{r}");
            count("sets named in the deck")
        };
        // Solid, Base, Apex and Probe.
        assert_eq!((sets(None), sets(Some("abaqus")), sets(Some("nastran"))), (4, 4, 0));
        // Nothing acts on Probe, and the section's elements are a part.
        let named = sets(Some("lsdyna"));
        let to = dir.join("deck.k").to_string_lossy().into_owned();
        s.execute("deck.read", &json!({"format": "abaqus", "path": path, "units": MM})).unwrap();
        s.execute("deck.write", &json!({"format": "lsdyna", "path": to})).unwrap();
        let text = std::fs::read_to_string(&to).unwrap();
        let titled = text.lines().zip(text.lines().skip(1)).filter(|(k, _)| k.starts_with("*SET_")).map(|(_, name)| name);
        let titled: Vec<&str> = titled.filter(|name| ["Solid", "Base", "Apex", "Probe"].contains(name)).collect();
        assert!(named == titled.len() as u64 && named < 4 && !titled.contains(&"Probe"), "{named}: {titled:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A report belongs to its deck, units, target and steps.
    #[test]
    fn a_changed_deck_or_choice_invalidates_the_report() {
        let dir = folder("stale");
        let path = write(&dir, "deck.inp", TET);
        let mut s = Session::default();
        let base = json!({"format": "abaqus", "path": path, "units": MM, "to": "abaqus"});
        let r = s.execute("deck.check", &base).unwrap();
        assert_eq!(s.execute("deck.check", &base).unwrap(), r, "the same inputs give the same report");
        for (key, value) in [("to", json!("lsdyna")), ("to_units", json!(SI)), ("steps", json!(["Pull"])), ("units", json!("mm-g-ms-N-MPa"))] {
            let mut p = base.clone();
            p[key] = value;
            assert_ne!(s.execute("deck.check", &p).unwrap()["fingerprint"], r["fingerprint"], "{key}");
        }
        write(&dir, "deck.inp", &TET.replace("Apex,3,10", "Apex,3,11"));
        let read = json!({"format": "abaqus", "path": path, "units": MM, "checked": r["source"]["fingerprint"]});
        let e = s.execute("deck.read", &read).unwrap_err().to_string();
        assert!(e.contains("deck.check again"), "{e}");
        assert!(s.model.nodes().is_empty(), "the refused read changes nothing");
        for p in [
            json!({"format": "abaqus", "path": path, "to": "nope"}),
            json!({"format": "abaqus", "path": path, "to_units": SI}),
            json!({"format": "abaqus", "path": path, "to": "abaqus", "to_units": "guess"}),
            json!({"format": "abaqus", "path": path, "to": "abaqus", "steps": ["Nope"]}),
            json!({"format": "nastran", "path": path}),
            json!({"format": "abaqus", "path": dir.join("missing.inp")}),
            json!({"format": "abaqus"}),
        ] {
            assert!(s.execute("deck.check", &p).is_err(), "{p}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// An LS-DYNA deck states its units and numbers its parts and sets.
    #[test]
    fn an_lsdyna_deck_states_its_units() {
        let dir = folder("lsdyna");
        // The writer asks for a density.
        let path = write(&dir, "tet.inp", &TET.replace("2000,0\n", "2000,0\n*DENSITY\n1e-9\n"));
        let mut s = Session::default();
        s.execute("deck.read", &json!({"format": "abaqus", "path": path, "units": MM})).unwrap();
        let deck = dir.join("tet.k");
        s.execute("deck.write", &json!({"format": "lsdyna", "path": deck, "units": MM})).unwrap();
        let check = json!({"format": "lsdyna", "path": deck, "units": MM, "to": "abaqus"});
        let r = s.execute("deck.check", &check).unwrap();
        assert_eq!(r["source"]["units_from"], "deck");
        assert!(row(&r, "units").is_null(), "the units are the deck's own");
        assert_eq!((&r["only_output_lost"], &r["conversion"]["ready"]), (&json!(true), &json!(true)), "{r}");
        // Its output requests are left out, and its step is at its title.
        let text = std::fs::read_to_string(&deck).unwrap();
        let requests: Vec<Value> = (1usize..)
            .zip(text.lines())
            .filter(|(_, l)| l.starts_with("*DATABASE_"))
            .map(|(line, l)| json!({"keyword": l.trim_start_matches('*'), "kind": "output_request", "line": line, "step": r["steps"][0]["name"]}))
            .collect();
        assert!(!requests.is_empty());
        assert_eq!((&r["unread"], &r["unread_count"]), (&json!(requests), &json!(requests.len())));
        assert_eq!(row(&r, "output_request")["count"], requests.len(), "{r}");
        assert_eq!(r["steps"][0]["line"], text.lines().position(|l| l == "*TITLE").unwrap() + 1);
        assert!(r["names"].as_array().unwrap().iter().any(|n| n["kind"] == "node_set" && n["from"].as_str().unwrap().starts_with("id ")), "{r}");
        // A step named by the reader says where from: a title that is no name as it stands, or none at all.
        let step = |s: &mut Session| {
            let r = s.execute("deck.check", &check).unwrap();
            let step = r["names"].as_array().unwrap().iter().find(|n| n["kind"] == "step").cloned();
            step.map(|n| (n["name"].as_str().unwrap().to_string(), n["from"].as_str().unwrap().to_string()))
        };
        let text = std::fs::read_to_string(&deck).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        let title = lines.iter().position(|l| *l == "*TITLE").unwrap();
        let with = |title_cards: &[&str]| [&lines[..title], title_cards, &lines[title + 2..]].concat().join("\n") + "\n";
        std::fs::write(&deck, with(&["*TITLE", "Pull"])).unwrap();
        assert_eq!(step(&mut s), None);
        std::fs::write(&deck, with(&["*TITLE", "Pull & hold"])).unwrap();
        let (name, from) = step(&mut s).unwrap();
        assert!(name != "Pull & hold" && from == format!("line {}", title + 1), "{name}, {from}");
        std::fs::write(&deck, with(&[])).unwrap();
        let (name, from) = step(&mut s).unwrap();
        assert_eq!(name, "Static-1");
        // The card after the keyword, or after the comment between them.
        let untitled = std::fs::read_to_string(&deck).unwrap();
        let end = untitled.lines().skip_while(|l| *l != "*CONTROL_TERMINATION").skip(1).find(|l| !l.starts_with('$')).unwrap();
        let line: usize = from.strip_prefix("line ").unwrap().parse().unwrap();
        assert_eq!(untitled.lines().nth(line - 1), Some(end), "{from}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
