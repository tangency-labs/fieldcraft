use super::*;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT: AtomicU64 = AtomicU64::new(0);
fn folder() -> PathBuf {
    let path = std::env::temp_dir().join(format!("fieldcraft-deck-read-{}-{}", std::process::id(), NEXT.fetch_add(1, Ordering::Relaxed)));
    std::fs::create_dir_all(&path).unwrap();
    path
}

fn bar() -> Session {
    let mut s = Session::default();
    super::super::define::tests::tagged_bar(&mut s);
    s.run_script(&json!([
        {"command":"model.units","params":{"system":"mm-t-s-N-MPa"}},
        {"command":"model.set.create","params":{"name":"all","geometry":[{"body":"Bar"}]}},
        {"command":"model.set.create","params":{"name":"root","geometry":[{"body":"Bar","face":"left"}]}},
        {"command":"model.set.create","params":{"name":"end","geometry":[{"body":"Bar","face":"right"}]}},
        {"command":"model.material.create","params":{"name":"Steel","elastic":{"type":"isotropic","young":"210 GPa","poisson":0.3},"density":"7850 kg/m^3"}},
        {"command":"model.section.create","params":{"name":"BarSection","set":"all","material":"Steel","kind":{"type":"solid"},"formulation":{"incompatible_modes":true}}}
    ])).unwrap();
    constrain(&mut s);
    s
}

fn constrain(s: &mut Session) {
    s.run_script(&json!([
        {"command":"model.boundary_condition.create","params":{"name":"clamp","type":"fixed","target":{"set":"root"}}},
        {"command":"model.load.create","params":{"name":"push","type":"force","target":{"set":"end"},"vector":["0 N","0 N","-100 N"]}},
        {"command":"model.step.create","params":{"name":"Bend","procedure":{"type":"static"},"boundary_conditions":["clamp"],"loads":["push"]}}
    ]))
    .unwrap();
}

fn assert_unchanged(s: &Session, before: &Session) {
    assert_eq!(s.model, before.model);
    assert_eq!(s.document(), before.document());
    assert_eq!(s.journal, before.journal);
    assert_eq!(s.results_report(), before.results_report());
    assert_eq!(s.results.len(), before.results.len());
    for (name, (revision, result)) in &before.results {
        let (kept_revision, kept) = s.results.get(name).unwrap();
        assert_eq!(revision, kept_revision);
        assert!(std::sync::Arc::ptr_eq(result, kept));
    }
    assert_eq!(s.undo_depth(), before.undo_depth());
    assert_eq!(s.revision(), before.revision());
    assert_eq!(s.opened(), before.opened());
    assert_eq!(s.is_dirty(), before.is_dirty());
    assert_eq!(s.file_access, before.file_access);
    assert_eq!(s.view, before.view);
    assert_eq!(s.design.is_some(), before.design.is_some());
    if let (Some(kept), Some(original)) = (&s.design, &before.design) {
        assert!(std::sync::Arc::ptr_eq(kept, original));
    }
}

#[test]
fn read_replaces_only_after_success_and_writer_history_solves_the_same() {
    let dir = folder();
    let path = dir.join("original.inp");
    let mut s = bar();
    let original = s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
    s.execute("deck.write", &json!({"format":"abaqus","path":path})).unwrap();
    s.path = Some(dir.join("previous.fieldcraft").to_string_lossy().into_owned());
    let result = s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    assert_eq!(result["nodes"], 12);
    assert_eq!(result["elements"]["hex8"], 2);
    assert_eq!(result["steps"], 1);
    assert_eq!(result["boundary_conditions"], 1);
    assert_eq!(result["loads"], 1);
    assert_eq!(result["units"], "mm-t-s-N-MPa");
    assert_eq!(result["history_imported"], true);
    assert!(!s.model.steps().is_empty() && !s.model.loads().is_empty() && !s.model.boundary_conditions().is_empty());
    assert_eq!(s.undo_depth(), (0, 0));
    assert!(s.journal.is_empty() && s.path.is_none() && s.result("Bend").is_none() && s.is_dirty());
    assert!(s.design.is_none() && s.surfaces.is_empty());
    let resumed = s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
    let before = original["max_displacement"]["value"].as_f64().unwrap();
    let after = resumed["max_displacement"]["value"].as_f64().unwrap();
    assert!((before - after).abs() <= before.abs() * 1e-12, "{before} vs {after}");
    assert_eq!(original["max_displacement"]["node"], resumed["max_displacement"]["node"]);
}

#[test]
fn writer_roundtrips_fixed_and_symmetry_conditions_with_shared_nodes() {
    let dir = folder();
    let path = dir.join("shared-boundary.inp");
    let mut s = bar();
    s.execute("model.boundary_condition.create", &json!({"name":"sym","type":"symmetry","target":{"set":"all"},"plane":"x"})).unwrap();
    s.execute("model.step.activate", &json!({"step":"Bend","boundary_conditions":["sym"]})).unwrap();
    let original = s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
    s.execute("deck.write", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    assert_eq!(s.model.steps().len(), 1);
    assert_eq!(s.model.steps()[0].boundary_conditions.len(), 2);
    assert!(
        s.model
            .boundary_conditions()
            .values()
            .any(|bc| matches!(bc, fieldcraft_model::BoundaryCondition::Fixed { target: fieldcraft_model::Target::Set(set) } if set == "root"))
    );
    assert!(s.model.boundary_conditions().values().any(|bc| matches!(bc, fieldcraft_model::BoundaryCondition::Symmetry { target: fieldcraft_model::Target::Set(set), plane: fieldcraft_model::Symmetry::X } if set == "all")));
    let resumed = s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
    let before = original["max_displacement"]["value"].as_f64().unwrap();
    let after = resumed["max_displacement"]["value"].as_f64().unwrap();
    assert!((before - after).abs() <= before.abs() * 1e-12, "{before} vs {after}");
    assert_eq!(original["max_displacement"]["node"], resumed["max_displacement"]["node"]);
}

#[test]
fn command_built_four_node_total_force_roundtrips_through_multiple_steps() {
    let dir = folder();
    let path = dir.join("multi-step.inp");
    let mut s = bar();
    s.execute("model.step.create", &json!({"name":"Hold","procedure":{"type":"static"},"boundary_conditions":["clamp"],"loads":["push"]})).unwrap();
    s.execute("model.step.create", &json!({"name":"Modes","procedure":{"type":"frequency","modes":2},"boundary_conditions":["clamp"]})).unwrap();
    s.execute("deck.write", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    assert_eq!(s.model.steps().iter().map(|step| step.name.as_str()).collect::<Vec<_>>(), ["Bend", "Hold", "Modes"]);
    assert_eq!(s.model.boundary_conditions().len(), 1);
    assert_eq!(s.model.loads().len(), 1);
    let Some(fieldcraft_model::Load::Force {
        target: fieldcraft_model::Target::Set(set),
        vector,
        distribution: fieldcraft_model::Distribution::PerNode,
    }) = s.model.loads().values().next()
    else {
        panic!("{:?}", s.model.loads());
    };
    assert_eq!(set, "end");
    assert_eq!(*vector, [0.0, 0.0, -25.0]);
    assert_eq!(s.model.set(set).map(|set| set.nodes.len()), Some(4));
    assert_eq!(s.model.steps()[0].loads, s.model.steps()[1].loads);
    assert!(s.execute("solve.static", &json!({"step":"Hold"})).is_ok());
}

#[test]
fn every_read_error_keeps_model_results_path_undo_and_unsaved_work() {
    let dir = folder();
    let path = dir.join("bad.inp");
    let mut s = bar();
    s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
    s.execute("file.save_as", &json!({"path":dir.join("saved.fieldcraft"),"results":true})).unwrap();
    s.execute("mesh.node.add", &json!({"label":99,"xyz":["5 mm","0 mm","0 mm"]})).unwrap();
    assert!(s.is_dirty());
    let before = s.clone();
    for text in [
        "",
        "*HEADING\nTitle\n",
        "*UNKNOWN\ndata\n",
        "*NSET,NSET=Empty\n",
        "*NODE\n0,0,0,0",
        "*NODE\n1,0,0,0\n*ELEMENT,TYPE=C3D4\n1,1,2,3,4",
        "*INCLUDE,INPUT=secret.inp",
        "*STEP\n*NODE\n9,1,2,3",
    ] {
        std::fs::write(&path, text).unwrap();
        assert!(s.execute("deck.read", &json!({"format":"abaqus","path":path})).is_err(), "{text}");
        assert_unchanged(&s, &before);
    }
    std::fs::write(&path, [0xff, 0xfe]).unwrap();
    for params in [
        json!({"format":"abaqus","path":path}),
        json!({"format":"nastran","path":path}),
        json!({"format":"abaqus"}),
        json!({"format":"abaqus","path":dir}),
        json!({"format":"abaqus","path":"/dev/zero"}),
        json!({"format":"abaqus","path":"x".repeat(100_000)}),
        json!({"format":"abaqus","path":path,"units":"guess"}),
    ] {
        assert!(s.execute("deck.read", &params).is_err());
        assert_unchanged(&s, &before);
    }
    // The existing undo stack is still usable, not merely the same depth.
    s.execute("edit.undo", &json!({})).unwrap();
    assert!(s.model.node(99).is_none());
}

#[test]
fn cooperative_read_cancellation_preserves_the_whole_previous_session() {
    let dir = folder();
    let path = dir.join("original.inp");
    let mut s = bar();
    s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
    s.execute("deck.write", &json!({"format":"abaqus","path":path})).unwrap();
    s.path = Some(dir.join("prior.fieldcraft").to_string_lossy().into_owned());
    let before = s.clone();
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    let error =
        fieldcraft_model::progress::scoped(Some(progress), || s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})))
            .unwrap_err();
    assert!(error.is_cancelled(), "{error}");
    assert_unchanged(&s, &before);
    // Neither cancellation nor its reporter poisons the next ordinary import.
    assert!(s.execute("deck.read", &json!({"format":"abaqus","path":path})).is_ok());
}

#[test]
fn read_roots_default_units_and_unknown_output_are_explicit() {
    let dir = folder();
    let allowed = dir.join("allowed");
    std::fs::create_dir(&allowed).unwrap();
    let path = allowed.join("mesh.inp");
    let outside = dir.join("outside.inp");
    let text = format!("*NODE\n1,1,0,0\n{}", "*IGNORED\n".repeat(120));
    std::fs::write(&path, &text).unwrap();
    std::fs::write(&outside, &text).unwrap();
    let mut s = bar();
    s.execute("model.units", &json!({"system":"in-lbf-s-psi","overrides":{"length":"mm"}})).unwrap();
    s.file_access = fieldcraft_io::roots::Roots::new(Some(&allowed), None).unwrap();
    let before = s.clone();
    assert!(s.execute("deck.read", &json!({"format":"abaqus","path":outside})).is_err());
    assert_unchanged(&s, &before);
    let reply = s.execute("deck.read", &json!({"format":"abaqus","path":path})).unwrap();
    assert_eq!(reply["units"], "in-lbf-s-psi");
    assert_eq!(reply["unknown_count"], 120);
    assert_eq!(reply["unknown"].as_array().unwrap().len(), 100);
    let inch = fieldcraft_model::units::Quantity::Length.parse("1 in", crate::units::si()).unwrap();
    assert_eq!(s.model.node(1).unwrap().xyz, [inch, 0., 0.]);
    assert_eq!(s.file_access, before.file_access);
}

#[test]
fn the_session_import_caps_bound_the_read() {
    let dir = folder();
    let path = dir.join("original.inp");
    let mut s = bar();
    s.execute("deck.write", &json!({"format":"abaqus","path":path})).unwrap();
    for limits in [
        crate::Limits { max_import_nodes: 11, ..crate::Limits::default() },
        crate::Limits { max_import_elements: 1, ..crate::Limits::default() },
        crate::Limits { max_import_members: 4, ..crate::Limits::default() },
    ] {
        s.limits = limits;
        let before = s.clone();
        let error = s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap_err().to_string();
        assert!(error.contains("limit"), "{error}");
        assert_unchanged(&s, &before);
    }
    s.limits = crate::Limits { max_import_nodes: 12, max_import_elements: 2, ..crate::Limits::default() };
    assert!(s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).is_ok());
    assert_eq!(s.limits.max_import_nodes, 12, "the new document keeps the session's caps");
}

/// Relative agreement of a solve before and after a write → read round trip: the deck carries
/// every number exactly (`numbers_read_back_exactly` in the decks tests), so the two solves differ
/// only by round-off; the bar the other round-trip tests here use.
const ROUND_TRIP: f64 = 1e-12;

/// Equal within [`ROUND_TRIP`] relative to `scale`, the magnitude the values are measured against.
fn close(a: f64, b: f64, scale: f64) -> bool {
    (a - b).abs() <= scale * ROUND_TRIP
}

/// The oracle's recipe with `solve.static` and (optionally) the commands it names dropped, plus `model.units`
/// first so its millimetre and MPa numbers mean what they say.
fn recipe_commands(recipe: &str, dropped: impl Fn(&Value) -> bool) -> Value {
    let commands: Vec<Value> = serde_json::from_str::<Vec<Value>>(recipe).unwrap().into_iter().filter(|command| !dropped(command)).collect();
    let mut script = vec![json!({"command":"model.units","params":{"system":"mm-t-s-N-MPa"}})];
    script.extend(commands);
    Value::Array(script)
}

fn is_command(command: &Value, id: &str) -> bool {
    command["command"].as_str() == Some(id)
}

/// Two oracle recipes in generalized plane strain: the model's section, reference point and reference-point
/// loads survive deck.write and deck.read, and the static solve gives the same displacements.
#[test]
fn generalized_plane_strain_oracle_models_read_back_and_solve_the_same() {
    let cases = [
        ("tension", include_str!("../../../../../tests/oracle/generalized-plane-strain-tension/recipe.json")),
        ("bending", include_str!("../../../../../tests/oracle/generalized-plane-strain-bending/recipe.json")),
    ];
    for (case, recipe) in cases {
        let dir = folder();
        let path = dir.join(format!("{case}.inp"));
        let mut s = Session::default();
        s.run_script(&recipe_commands(recipe, |command| is_command(command, "solve.static"))).unwrap();
        let before_point = s.model.reference_points().values().next().cloned().unwrap();
        let original = s.execute("solve.static", &json!({})).unwrap();
        s.execute("deck.write", &json!({"format":"abaqus","path":path})).unwrap();
        s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();

        let points: Vec<_> = s.model.reference_points().values().collect();
        assert_eq!(points.len(), 1, "{case}: one reference point");
        assert_eq!(points[0].label, before_point.label, "{case}: label");
        assert!(points[0].xyz.iter().zip(before_point.xyz).all(|(a, b)| close(*a, b, 1.0)), "{case}: xyz {:?}", points[0].xyz);
        let sections: Vec<_> = s.model.sections().values().collect();
        assert_eq!(sections.len(), 1, "{case}: one section");
        assert!(matches!(sections[0].kind, fieldcraft_model::SectionKind::GeneralizedPlaneStrain { .. }), "{case}");
        assert!(sections[0].reference_point.is_some(), "{case}: the section names its reference point");
        let loads_on_point = s.model.steps()[0]
            .loads
            .iter()
            .filter(|name| {
                use fieldcraft_model::{Load, Target};
                matches!(
                    s.model.load(name),
                    Some(Load::Force { target: Target::ReferencePoint(_), .. } | Load::Moment { target: Target::ReferencePoint(_), .. })
                )
            })
            .count();
        assert!(loads_on_point >= 1, "{case}: a load on the reference point");

        let resumed = s.execute("solve.static", &json!({})).unwrap();
        let scale = original["max_displacement"]["value"].as_f64().unwrap();
        assert_eq!(original["max_displacement"]["node"], resumed["max_displacement"]["node"], "{case}");
        assert!(close(scale, resumed["max_displacement"]["value"].as_f64().unwrap(), scale), "{case}: max displacement");
        let (before, after) = (&original["reference_points"][0]["displacement"], &resumed["reference_points"][0]["displacement"]);
        for (a, b) in before.as_array().unwrap().iter().zip(after.as_array().unwrap()) {
            assert!(close(a.as_f64().unwrap(), b.as_f64().unwrap(), scale), "{case}: reference point {before} vs {after}");
        }
    }
}

/// The NAFEMS LE7 axisymmetric shell (its pressure swapped for a ring force) keeps its shell section and its
/// beam2 meridian through deck.write and deck.read, and solves the same.
#[test]
fn axisymmetric_shell_model_reads_back_and_solves_the_same() {
    let dir = folder();
    let path = dir.join("shell.inp");
    let recipe = include_str!("../../../../../tests/oracle/nafems-le7-axisymmetric-shell/recipe.json");
    let dropped = |command: &Value| {
        is_command(command, "solve.static") || is_command(command, "model.step.create") || command["params"]["name"].as_str() == Some("pressure")
    };
    let mut script = recipe_commands(recipe, dropped);
    let ring = json!([
        {"command":"model.load.create","params":{"name":"ring","type":"force","target":{"set":"F"},"vector":[1.0,0,0]}},
        {"command":"model.step.create","params":{"name":"Ring","procedure":{"type":"static"},"boundary_conditions":["F","A"],"loads":["ring"]}}
    ]);
    script.as_array_mut().unwrap().extend(ring.as_array().unwrap().iter().cloned());
    let mut s = Session::default();
    s.run_script(&script).unwrap();
    let section = s.model.sections().values().next().unwrap().clone();
    let original = s.execute("solve.static", &json!({"step":"Ring"})).unwrap();
    s.execute("deck.write", &json!({"format":"abaqus","path":path})).unwrap();
    s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();

    let read = s.model.sections().values().next().unwrap();
    match (&read.kind, &section.kind) {
        (
            fieldcraft_model::SectionKind::AxisymmetricShell { thickness: got },
            fieldcraft_model::SectionKind::AxisymmetricShell { thickness: want },
        ) => {
            assert!(close(*got, *want, *want), "thickness {got} vs {want}");
        }
        other => panic!("section kind: {other:?}"),
    }
    assert!(s.model.elements().values().all(|element| element.kind == fieldcraft_model::ElementKind::Beam2), "every element is beam2");
    let resumed = s.execute("solve.static", &json!({"step":"Ring"})).unwrap();
    let scale = original["max_displacement"]["value"].as_f64().unwrap();
    assert_eq!(original["max_displacement"]["node"], resumed["max_displacement"]["node"]);
    assert!(close(scale, resumed["max_displacement"]["value"].as_f64().unwrap(), scale), "max displacement");
}

/// The solved displacement of every node of `step`, in node order.
fn displacement_field(s: &Session, step: &str) -> Vec<(u32, [f64; 3])> {
    match s.result(step).map(|r| r.as_ref()) {
        Some(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Static(r))) => {
            r.nodes.iter().copied().zip(r.displacement.iter().copied()).collect()
        }
        other => panic!("no static result for {step}: {}", other.is_some()),
    }
}

/// Solves the first step of an oracle recipe, writes the model, reads it back and solves it again: every node's
/// displacement must agree component by component, sign included. Returns the two solves' replies and the largest
/// displacement component.
fn assert_same_field_after_round_trip(case: &str, recipe: &str) -> (Value, Value, f64) {
    let path = folder().join(format!("{case}.inp"));
    let mut s = Session::default();
    s.run_script(&recipe_commands(recipe, |command| is_command(command, "solve.static"))).unwrap();
    let step = s.model.steps()[0].name.clone();
    let original = s.execute("solve.static", &json!({ "step": step })).unwrap();
    let before = displacement_field(&s, &step);
    s.execute("deck.write", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    let read = s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    assert_eq!(read["history_imported"], true, "{case}: {read}");
    let resumed = s.execute("solve.static", &json!({ "step": step })).unwrap();
    let after = displacement_field(&s, &step);
    let scale = before.iter().flat_map(|(_, u)| u.iter().map(|v| v.abs())).fold(0.0, f64::max);
    assert!(scale > 0.0, "{case}");
    assert_eq!(before.len(), after.len(), "{case}");
    for ((n, u), (m, v)) in before.iter().zip(&after) {
        assert_eq!(n, m, "{case}");
        for k in 0..3 {
            assert!(close(u[k], v[k], scale), "{case}: node {n} component {k}: {} vs {}", u[k], v[k]);
        }
    }
    (original, resumed, scale)
}

/// NAFEMS LE7 with axisymmetric shells under its internal pressure (element `*DLOAD` P) solves to the same displacement field, node by node and sign by sign, after a round trip: a pressure read with the wrong sign or on the wrong edges would move it.
#[test]
fn pressurised_axisymmetric_shell_model_solves_the_same_field() {
    let recipe = include_str!("../../../../../tests/oracle/nafems-le7-axisymmetric-shell/recipe.json");
    assert_same_field_after_round_trip("le7-shell", recipe);
}

/// Lamé's closed-ended cylinder in generalized plane strain, its bore pressure a `*DSLOAD` P on element edges and its cap force on the reference point, solves to the same field and the same reference-point motion after a round trip.
#[test]
fn pressurised_generalized_plane_strain_model_solves_the_same_field() {
    let recipe = include_str!("../../../../../tests/oracle/lame-cylinder-generalized-plane-strain/recipe.json");
    let (before, after, scale) = assert_same_field_after_round_trip("lame-cpeg", recipe);
    let motion = |reply: &Value| reply["reference_points"][0]["displacement"].as_array().unwrap().clone();
    let (before, after) = (motion(&before), motion(&after));
    assert_eq!(before.len(), after.len());
    for (a, b) in before.iter().zip(&after) {
        assert!(close(a.as_f64().unwrap(), b.as_f64().unwrap(), scale), "reference point {before:?} vs {after:?}");
    }
}

/// A row on the set of every node, reference node included, splits by direction: 1-2 reach the mesh and 3-5 the reference point. With the plate held in plane, the thickness force stretches it by F·L/(D·A), D the constrained modulus.
#[test]
fn generalized_plane_strain_rows_on_a_set_with_the_reference_node_solve_to_theory() {
    let deck = "*NODE\n1,0.,0.,0.\n2,2.,0.,0.\n3,2.,1.,0.\n4,0.,1.,0.\n900,1.,0.5,0.\n*NSET,NSET=NALL\n1,2,3,4,900\n*ELEMENT,TYPE=CPEG4,ELSET=all\n1,1,2,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000.,0.3\n*DENSITY\n7.85e-9\n*SOLID SECTION,ELSET=all,MATERIAL=Steel,REF NODE=900\n2.\n*STEP,NAME=Load\n*STATIC\n*BOUNDARY\nNALL,1,2,0.\n*CLOAD\nNALL,3,5.\n*END STEP\n";
    let path = folder().join("wider-set.inp");
    std::fs::write(&path, deck).unwrap();
    let mut s = Session::default();
    s.execute("deck.read", &json!({"format":"abaqus","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    let reply = s.execute("solve.static", &json!({"step":"Load"})).unwrap();
    let (young, nu, thickness, area, force) = (210_000.0_f64, 0.3_f64, 2.0, 2.0, 5.0);
    let constrained = young * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let expected = force * thickness / (constrained * area);
    let uz = reply["reference_points"][0]["displacement"][2].as_f64().unwrap();
    assert!(close(uz, expected, expected), "Uz {uz} vs {expected}");
}

/// The total reaction and the displacement of node 904, both along z.
fn pulled_pair(s: &Session) -> (f64, f64) {
    let step = s.model.steps()[0].name.clone();
    let solved = fieldcraft_solver::solve_static(&s.model, Some(&step), &fieldcraft_solver::Limits::default()).unwrap();
    let at = solved.nodes.iter().position(|n| *n == 904).unwrap();
    (solved.reaction_total[2], solved.displacement[at][2])
}

#[test]
fn an_ls_dyna_case_returns_with_its_ids_and_solves_to_the_theory() {
    let dir = folder();
    let path = dir.join("pair.k");
    let mut s = Session::default();
    // Two tets on the two sides of a fixed right triangle of 50 mm², each 10 mm high.
    for (label, xyz) in [(71, [0, 0, 0]), (97, [10, 0, 0]), (503, [0, 10, 0]), (904, [0, 0, 10]), (11, [0, 0, -10])] {
        s.execute("mesh.node.add", &json!({"label":label,"xyz":xyz})).unwrap();
    }
    s.run_script(&json!([
        {"command":"mesh.element.add","params":{"label":310,"kind":"tet4","nodes":[71,97,503,904]}},
        {"command":"mesh.element.add","params":{"label":620,"kind":"tet4","nodes":[71,503,97,11]}},
        {"command":"model.set.create","params":{"name":"both","elements":[310,620]}},
        {"command":"model.set.create","params":{"name":"base","nodes":[71,97,503]}},
        {"command":"model.set.create","params":{"name":"apex","nodes":[904]}},
        {"command":"model.material.create","params":{"name":"Soft","elastic":{"type":"isotropic","young":"2000 MPa","poisson":0},"density":"7800 kg/m^3"}},
        {"command":"model.section.create","params":{"name":"Pair","set":"both","material":"Soft","kind":{"type":"solid"}}},
        {"command":"model.boundary_condition.create","params":{"name":"clamp","type":"fixed","target":{"set":"base"}}},
        {"command":"model.load.create","params":{"name":"pull","type":"force","target":{"set":"apex"},"vector":["0 N","0 N","10 N"]}},
        {"command":"model.step.create","params":{"name":"Pull","procedure":{"type":"static"},"boundary_conditions":["clamp"],"loads":["pull"]}}
    ]))
    .unwrap();
    s.execute("deck.write", &json!({"format":"lsdyna","path":path,"units":"mm-t-s-N-MPa"})).unwrap();

    let mut back = Session::default();
    let reply = back.execute("deck.read", &json!({"format":"lsdyna","path":path,"units":"mm-t-s-N-MPa"})).unwrap();
    assert_eq!((&reply["nodes"], &reply["elements"], &reply["unknown_count"]), (&json!(5), &json!({"tet4":2}), &json!(0)));
    let names = reply["names"].as_array().unwrap();
    for (kind, name) in [("material", "Soft"), ("part", "Pair"), ("node_set", "base"), ("node_set", "apex")] {
        assert!(names.iter().any(|n| n["kind"] == kind && n["name"] == name && n["id"].is_u64()), "{kind} {name}: {names:?}");
    }
    assert_eq!(back.model.elements(), s.model.elements());
    assert_eq!(back.model.resolve_set("apex").unwrap().nodes, [904]);
    // 1000/6 mm³ on each side of the base, both with positive orientation.
    for label in [310, 620] {
        let p: Vec<_> = back.model.element(label).unwrap().nodes.iter().map(|n| back.model.node(*n).unwrap().xyz).collect();
        let [a, b, c] = [1, 2, 3].map(|i| [0, 1, 2].map(|k| p[i][k] - p[0][k]));
        let six = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
        assert!((six * 1e9 - 1000.0).abs() < 1e-9, "element {label}: {six}");
    }
    // Constant strain u/h in the upper tet: F = E (u/h) V/h, so u = F h² / (E V) = 0.003 mm.
    let (reaction, displacement) = pulled_pair(&back);
    assert!((displacement * 1e3 - 0.003).abs() < 1e-12, "{displacement}");
    assert!((reaction + 10.0).abs() < 1e-9, "{reaction}");

    // A failed read leaves the model, its result and its history alone.
    back.execute("solve.static", &json!({"step":"Pull"})).unwrap();
    let good = std::fs::read_to_string(&path).unwrap();
    let element = |part: u32| format!("{:>20}{part:>20}\n", 310);
    assert!(good.contains(&element(1)));
    let dangling = good.replacen(&element(1), &element(901), 1);
    let cut = &good[..good.find("*DATABASE").unwrap()];
    let before = back.clone();
    let bad = dir.join("bad.k");
    for (text, reason) in [(dangling.as_str(), "part 901"), (cut, "*END"), (&good.replacen("*NODE\n", "*INCLUDE\nmesh.k\n*NODE\n", 1), "*INCLUDE")] {
        std::fs::write(&bad, text).unwrap();
        let e = back.execute("deck.read", &json!({"format":"lsdyna","path":bad,"units":"mm-t-s-N-MPa"})).unwrap_err().to_string();
        assert!(e.contains(reason) && e.contains("line"), "{e}");
        assert_unchanged(&back, &before);
    }
    let e = back.execute("deck.read", &json!({"format":"lsdyna","path":path,"units":"m-kg-s-N-Pa"})).unwrap_err().to_string();
    assert!(e.contains("mm-t-s-N-MPa"), "{e}");
    assert_unchanged(&back, &before);
    let _ = std::fs::remove_dir_all(dir);
}
