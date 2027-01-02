//! Solver decks: write model data, or read an Abaqus or LS-DYNA deck into a new session.

use std::path::Path;

use fieldcraft_decks::abaqus::read::{SourceStep, Unknown};
use fieldcraft_decks::lsdyna::read::Named;
use fieldcraft_io::roots::Access;
use fieldcraft_model::units::Preset;
use serde_json::{Value, json};

use super::{opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

mod check;
pub use check::CHECK;

pub const WRITE: CommandSpec = CommandSpec {
    id: "deck.write",
    label: "Write Solver Deck",
    params: r#"{"format": "abaqus|nastran|lsdyna", "path": "part.inp", "steps": ["Load"], "units": "mm-t-s-N-MPa|m-kg-s-N-Pa|mm-kg-ms-kN-GPa|mm-g-ms-N-MPa|in-lbf-s-psi"} — writes the model as a solver deck in one consistent unit system, stated in its header (default: the display system's, ignoring its overrides) (formats: fieldcraft_decks::FORMATS); `steps` (optional) writes only those steps, as a Nastran run needs (static or frequency steps, not both); LS-DYNA writes several steps as *CASE analyses (run it with CASE); fails naming every error of the model check and everything the format cannot express"#,
    form: Some(super::forms::DECK),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection],
    run: write,
};

pub const READ: CommandSpec = CommandSpec {
    id: "deck.read",
    label: "Read Solver Deck",
    params: r#"{"format":"abaqus|lsdyna","path":"part.inp","units"?:"mm-t-s-N-MPa|m-kg-s-N-Pa|mm-kg-ms-kN-GPa|mm-g-ms-N-MPa|in-lbf-s-psi","checked"?:"a deck.check reply's source.fingerprint"} — replaces the model with a deck's (deck.check shows first what survives; with `checked` a deck or units other than the ones checked is refused). LS-DYNA: one implicit linear static case in long format (*KEYWORD long=y), as this app writes it for a solid model with nodal forces: nodes, solid elements, parts, *MAT_ELASTIC, node sets, *BOUNDARY_SPC and *LOAD_NODE rows times their curve at the end time; node and element ids are kept and `names` pairs part, material and node set ids with their names; any other keyword or field value, a missing reference, a missing *END and a *CONTROL_UNITS that differs from `units` is refused with its line. Abaqus: a flat deck's mesh, sets, element surfaces, materials (elastic, density and rate-independent plasticity), sections and the linear history written by the current writer (static, frequency and buckling steps, boundary conditions and concentrated loads); input numbers use this consistent preset (default: the current display preset, ignoring overrides), then store SI; the reply states counts for nodes, elements by kind, sets, materials, sections, steps, boundary conditions and loads, plus units, unread keywords with original lines (first 100 and total count), and warnings. Unsupported history remains reported and is not stored; INCLUDE/parts/assemblies and unsupported physical variants are refused. Empty supported data is refused. Success clears old results/design/path/undo and is unsaved; errors leave the whole session intact."#,
    form: Some(super::forms::DECK_READ),
    kind: CommandKind::Session,
    requires: &[],
    run: read,
};

/// A deck read into a model of its own, before any session holds it.
struct Parsed {
    model: fieldcraft_model::Model,
    source: Source,
    units: Preset,
    /// Who chose `units`: `parameter`, `deck` (it states them) or `display`.
    units_from: &'static str,
    path: String,
    /// SHA-256 of the deck's bytes with its format and units: what the model came from.
    fingerprint: String,
    warnings: Vec<String>,
}

/// What each format's reader says about the deck.
enum Source {
    Abaqus { unread: Vec<Unknown>, steps: Vec<SourceStep>, generated_sets: Vec<String> },
    Lsdyna { names: Vec<Named>, generated: Vec<fieldcraft_decks::lsdyna::read::Generated>, unread: Vec<Unknown>, step: SourceStep },
}

impl Source {
    /// The keywords the reader left out.
    fn unread(&self) -> &[Unknown] {
        match self {
            Source::Abaqus { unread, .. } | Source::Lsdyna { unread, .. } => unread,
        }
    }

    /// The steps of the deck, read or not, in its order.
    fn steps(&self) -> &[SourceStep] {
        match self {
            Source::Abaqus { steps, .. } => steps,
            Source::Lsdyna { step, .. } => std::slice::from_ref(step),
        }
    }

    /// The step of the deck, read or not, that a line of it is in. An LS-DYNA deck is one step, whichever way round its
    /// keywords go.
    fn step_at(&self, line: usize) -> Option<&SourceStep> {
        match self {
            Source::Abaqus { steps, .. } => {
                let after = steps.partition_point(|s| s.line <= line);
                steps.get(after.checked_sub(1)?).filter(|s| line <= s.end)
            }
            Source::Lsdyna { step, .. } => Some(step),
        }
    }
}

fn units_param(p: &Value, key: &str) -> Result<Option<Preset>> {
    let Some(label) = opt::<String>(p, key)? else { return Ok(None) };
    let known = || Preset::ALL.iter().map(|u| u.label()).collect::<Vec<_>>().join(", ");
    Preset::from_label(&label).map(Some).ok_or_else(|| EngineError::invalid(key, format!("must be one of {}", known())))
}

/// Read the deck `p` names; the session gives the units, the caps and the folders it may read.
fn parse(s: &Session, p: &Value) -> Result<Parsed> {
    let format: &str = req(p, "format")?;
    if !matches!(format, "abaqus" | "lsdyna") {
        return Err(EngineError::invalid("format", "the deck readers read abaqus and lsdyna"));
    }
    let given = units_param(p, "units")?;
    let units = given.unwrap_or_else(|| s.units().preset());
    let path = super::file_param(s, p, "path", Access::Read)?;
    let bytes = super::file::read_file(&path, fieldcraft_decks::abaqus::read::MAX_INPUT_BYTES as u64)?;
    let text = std::str::from_utf8(&bytes).map_err(|_| EngineError::invalid("path", "the input deck is not UTF-8 text"))?;
    let limits = fieldcraft_decks::abaqus::Limits {
        nodes: s.limits.max_import_nodes,
        elements: s.limits.max_import_elements,
        members: s.limits.max_import_members,
    };
    let fingerprint = fieldcraft_io::sha256_hex(format!("{format} {} {}", units.label(), fieldcraft_io::sha256_hex(&bytes)).as_bytes());
    let units_from = if given.is_some() { "parameter" } else { "display" };
    if format == "lsdyna" {
        let r = fieldcraft_decks::lsdyna::read::read_limited(text, units, limits)?;
        let units_from = if r.units_declared { "deck" } else { units_from };
        return Ok(Parsed {
            model: r.model,
            source: Source::Lsdyna { names: r.names, generated: r.generated, unread: r.unread, step: r.step },
            units,
            units_from,
            path,
            fingerprint,
            warnings: r.warnings,
        });
    }
    let r = fieldcraft_decks::abaqus::read_analysis_limited(text, units, limits)?;
    let model = &r.model;
    if model.nodes().is_empty()
        && model.elements().is_empty()
        && model.sets().values().all(fieldcraft_model::Set::is_empty)
        && model.materials().is_empty()
        && model.sections().is_empty()
    {
        return Err(EngineError::invalid(
            "path",
            format!("the deck contains no supported model data ({} unread keywords); the current model is unchanged", r.unknown_count),
        ));
    }
    let source = Source::Abaqus { unread: r.unread().to_vec(), steps: r.steps, generated_sets: r.generated_sets };
    Ok(Parsed { model: r.model, source, units, units_from, path, fingerprint, warnings: r.warnings })
}

impl Parsed {
    fn format(&self) -> &'static str {
        match self.source {
            Source::Abaqus { .. } => "abaqus",
            Source::Lsdyna { .. } => "lsdyna",
        }
    }

    /// How many of each thing the deck gave the model.
    fn counts(&self) -> Value {
        let m = &self.model;
        let mut kinds = std::collections::BTreeMap::<&str, usize>::new();
        for element in m.elements().values() {
            *kinds.entry(element.kind.name()).or_default() += 1;
        }
        json!({
            "nodes": m.nodes().len(), "elements": kinds, "sets": m.sets().len(), "materials": m.materials().len(),
            "sections": m.sections().len(), "steps": m.steps().len(), "boundary_conditions": m.boundary_conditions().len(),
            "loads": m.loads().len(),
        })
    }
}

fn read(s: &mut Session, p: &Value) -> Result<Value> {
    let parsed = parse(s, p)?;
    if let Some(checked) = opt::<String>(p, "checked")?
        && checked != parsed.fingerprint
    {
        return Err(EngineError::invalid("checked", "the deck, its format or its units are not the ones checked; run deck.check again"));
    }
    let mut reply = parsed.counts();
    reply["format"] = json!(parsed.format());
    reply["path"] = json!(parsed.path);
    reply["units"] = json!(parsed.units.label());
    reply["warnings"] = json!(parsed.warnings);
    reply["history_imported"] = json!(!parsed.model.steps().is_empty());
    let unread = match &parsed.source {
        Source::Abaqus { unread, .. } => unread.as_slice(),
        // Nothing but output requests is left unread, which deck.check lists: what the reader does not know is refused.
        Source::Lsdyna { names, generated, .. } => {
            let listed = names.iter().map(|n| json!({"kind": n.kind, "id": n.id, "name": n.name}));
            let made = generated.iter().map(|g| json!({"kind": g.kind, "line": g.line, "name": g.name}));
            reply["names"] = listed.chain(made).take(super::LISTED).collect();
            reply["names_count"] = json!(names.len() + generated.len());
            &[]
        }
    };
    reply["unknown"] =
        unread.iter().take(fieldcraft_decks::abaqus::read::MAX_UNKNOWN_SHOWN).map(|u| json!({"keyword": u.keyword, "line": u.line})).collect();
    reply["unknown_count"] = json!(unread.len());
    replace_model(s, parsed.model);
    Ok(reply)
}

/// The new, unsaved document has no journal, but still needs its own dirty revision.
fn replace_model(s: &mut Session, model: fieldcraft_model::Model) {
    let opened = Session { model, revision: crate::next_revision(), non_journalled_base: true, ..Session::default() };
    s.replace_with(opened);
}

/// The writer called `name`.
fn writer(name: &str) -> Result<&'static fieldcraft_decks::Format> {
    fieldcraft_decks::format(name).ok_or_else(|| {
        let shown: String = name.chars().take(32).collect();
        let known: Vec<&str> = fieldcraft_decks::FORMATS.iter().map(|f| f.name).collect();
        EngineError::Params(format!("unknown deck format `{shown}`; known: {}", known.join(", ")))
    })
}

fn write(s: &mut Session, p: &Value) -> Result<Value> {
    let name: &str = req(p, "format")?;
    let format = writer(name)?;
    let path = super::file_param(s, p, "path", Access::Write)?;
    let steps: Option<Vec<String>> = super::opt(p, "steps")?;
    let units = match p.get("units").filter(|v| !v.is_null()) {
        None => s.units().preset(),
        Some(_) => units_param(p, "units")?.unwrap_or_else(|| s.units().preset()),
    };
    let deck = format.write_steps(&s.model, steps.as_deref(), units)?;
    fieldcraft_io::fs::write_output(Path::new(&path), deck.text.as_bytes())?;
    Ok(json!({"format": format.name, "path": path, "bytes": deck.text.len(), "units": units.label(), "warnings": deck.warnings}))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn writes_the_defined_model_and_refuses_what_it_cannot() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-deck-write-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("bar.inp");
        let path_str = path.to_string_lossy().into_owned();

        let mut s = Session::default();
        crate::cmd::define::tests::defined_bar(&mut s);
        let journal = s.journal.len();
        let out = s.execute("deck.write", &json!({"format": "abaqus", "path": path_str})).unwrap();
        let written = std::fs::read_to_string(&path).unwrap();
        assert_eq!(written, fieldcraft_decks::abaqus::write(&s.model, fieldcraft_model::units::Preset::MmTonneS).unwrap());
        assert_eq!(out["bytes"], written.len());
        assert_eq!(out["warnings"].as_array().map(Vec::len), Some(1), "`press` is in no step: {out}");
        assert!(written.contains("*ELEMENT, TYPE=C3D8I"), "{written}");
        assert_eq!(s.journal.len(), journal, "writing a deck does not change the model");
        assert!(std::fs::read_dir(&dir).unwrap().count() == 1, "no partial file is left behind");

        // Unknown formats, missing parameters and models that are not ready fail without writing.
        let other = dir.join("other.inp").to_string_lossy().into_owned();
        assert!(s.execute("deck.write", &json!({"format": "nope", "path": other})).unwrap_err().to_string().contains("known: abaqus"));
        assert!(s.execute("deck.write", &json!({"path": other})).is_err());
        assert!(s.execute("deck.write", &json!({"format": "abaqus"})).is_err());
        let mut empty = Session::default();
        assert!(matches!(empty.execute("deck.write", &json!({"format": "abaqus", "path": other})), Err(EngineError::Unavailable(_))));
        assert!(!dir.join("other.inp").exists());
        assert!(matches!(s.execute("deck.write", &json!({"format": "abaqus", "path": dir.to_string_lossy()})), Err(EngineError::File(_))));

        // Nastran: one run is static or frequency steps, so the bar's two steps need two decks.
        let bdf = dir.join("bar.bdf").to_string_lossy().into_owned();
        let e = s.execute("deck.write", &json!({"format": "nastran", "path": bdf})).unwrap_err().to_string();
        assert!(e.contains("not supported by Nastran") && e.contains("separate decks"), "{e}");
        for (step, sol) in [("Bend", "SOL 101"), ("Modes", "SOL 103")] {
            s.execute("deck.write", &json!({"format": "nastran", "path": bdf, "steps": [step]})).unwrap();
            let deck = std::fs::read_to_string(&bdf).unwrap();
            assert!(deck.contains(sol) && deck.contains("RBE2") && deck.ends_with("ENDDATA\n"), "{deck}");
        }
        assert_eq!(s.journal.len(), journal);
        for steps in [json!([]), json!(["Nope"]), json!("Bend"), json!([1, 2]), json!([["Bend"]])] {
            assert!(s.execute("deck.write", &json!({"format": "nastran", "path": bdf, "steps": steps})).is_err(), "{steps}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn writes_lsdyna_keyword_decks() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-deck-lsdyna-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("bar.k");
        let mut s = Session::default();
        crate::cmd::define::tests::defined_bar(&mut s);
        let out = s.execute("deck.write", &json!({"format": "lsdyna", "path": path.to_string_lossy()})).unwrap();
        let written = std::fs::read_to_string(&path).unwrap();
        assert_eq!(written, fieldcraft_decks::lsdyna::write(&s.model, fieldcraft_model::units::Preset::MmTonneS).unwrap().text);
        assert_eq!(out["format"], "lsdyna");
        assert!(written.starts_with("*KEYWORD long=y\n") && written.contains("*CASE_BEGIN_2"), "two steps, two cases");
        // One chosen step: a single analysis, no cases.
        s.execute("deck.write", &json!({"format": "lsdyna", "path": path.to_string_lossy(), "steps": ["Modes"]})).unwrap();
        let one = std::fs::read_to_string(&path).unwrap();
        assert!(one.contains("*CONTROL_IMPLICIT_EIGENVALUE") && !one.contains("*CASE_BEGIN") && !one.contains("*CONTROL_IMPLICIT_SOLUTION"), "{one}");
        // What LS-DYNA cannot take is named and nothing is written.
        s.execute("model.load.create", &json!({"name": "heat", "type": "body_force", "set": "all", "vector": [0, 0, 1]})).unwrap();
        s.execute("model.step.activate", &json!({"step": "Bend", "loads": ["heat"]})).unwrap();
        let other = dir.join("heat.k");
        let e = s.execute("deck.write", &json!({"format": "lsdyna", "path": other.to_string_lossy()})).unwrap_err().to_string();
        assert!(e.contains("not supported by LS-DYNA") && e.contains("load `heat`"), "{e}");
        assert!(!other.exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn offset_slider_follows_the_rigid_arm_in_the_solve_and_is_written_as_a_translator_connector() {
        use fieldcraft_model::{BoundaryCondition, Connector, ConnectorKind, Model, Procedure, ReferencePoint, Step, Target};
        let mut m = Model::default();
        let l = 1.5;
        let theta = 0.05;
        m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("B", ReferencePoint { xyz: [0.0, l, 0.0], label: 2 }).unwrap();
        m.add_connector(
            "slide",
            Connector {
                kind: ConnectorKind::Slider,
                first: Target::ReferencePoint("A".into()),
                second: Some(Target::ReferencePoint("B".into())),
                axis: Some([1.0, 0.0, 0.0]),
                axis2: None,
                stiffness: Some([2500.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                damping: None,
            },
        )
        .unwrap();
        m.add_boundary_condition(
            "spin",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("A".into()),
                values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(theta)],
            },
        )
        .unwrap();
        let mut step = Step::new("Rotate", Procedure::Static {});
        step.boundary_conditions.insert("spin".into());
        m.add_step(step, None).unwrap();

        let res = fieldcraft_solver::solve_static(&m, Some("Rotate"), &fieldcraft_solver::Limits::default()).unwrap();
        let ub = res.reference_points[1].displacement;
        assert!((ub[0] - (-l * theta)).abs() < 1e-12 && ub[1].abs() < 1e-12 && (ub[5] - theta).abs() < 1e-12, "{ub:?}");
        assert!(res.reference_points[0].reaction.iter().all(|v| v.abs() < 1e-10), "{:?}", res.reference_points[0].reaction);

        let deck = fieldcraft_decks::abaqus::write(&m, fieldcraft_model::units::Preset::MKgS).unwrap();
        for expected in [
            "*ELEMENT, TYPE=CONN3D2, ELSET=slide-conn\n1, 1, 2",
            "*ORIENTATION, NAME=slide-ori, SYSTEM=RECTANGULAR",
            "*CONNECTOR SECTION, ELSET=slide-conn, BEHAVIOR=slide-beh\nTRANSLATOR\nslide-ori,",
            "*CONNECTOR BEHAVIOR, NAME=slide-beh\n*CONNECTOR ELASTICITY, COMPONENT=1\n2500.0",
        ] {
            assert!(deck.contains(expected), "{expected}\n{deck}");
        }
    }
}

#[cfg(test)]
#[path = "deck/read_tests.rs"]
mod read_tests;
