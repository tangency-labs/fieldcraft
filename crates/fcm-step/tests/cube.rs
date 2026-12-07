//! The grid step of a clamped cube under pressure, from a model and a tagged surface alone: the
//! closed-form solution, the same bits on any thread count, and what it refuses.

use fieldcraft_fcm::{Material, Options};
use fieldcraft_fcm_step::{Error, Face, MAX_AT, Part, Problem, Solved, fallbacks, material, solve, step, surface, tolerance};
use fieldcraft_model::units::{geometry_length, geometry_point};
use fieldcraft_model::{
    BoundaryCondition, Elastic, GeometryRef, Load, Material as ModelMaterial, Model, Procedure, Section, SectionKind, Set, Step, Target,
};

/// How close the grid's stress is to a stress its cells hold exactly: what is left is the
/// stiffness of the empty part of the cut cells, and the solver's own check of this case
/// (`crates/fcm/tests/patch.rs`, faces anywhere in their cells) holds it to this. The same bounds
/// as `solve.static.grid`'s tests (`crates/engine/src/cmd/static_grid/tests.rs`).
const STRESS: f64 = 5e-3;
/// The displacement is an order closer.
const TRAVEL: f64 = 1e-3;
/// Pressure on the top face (Pa), the cube's edge (mm), steel's modulus (Pa).
const PRESSURE: f64 = 1e6;
const EDGE_MM: f64 = 10.0;
const YOUNG: f64 = 2.1e11;
/// The weld distance of the cube's corners (mm): any length below its edge.
const WELD_MM: f64 = 1e-6;

/// A cube of [`EDGE_MM`] from the origin, in SI, its six faces tagged 0..5 (0 is z = 0, 1 the top).
fn cube() -> (Vec<[f64; 3]>, Vec<[u32; 3]>, Vec<u32>) {
    let points: Vec<[f64; 3]> =
        (0..8).map(|i| geometry_point([(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64].map(|c| c * EDGE_MM))).collect();
    let triangles =
        vec![[0, 2, 3], [0, 3, 1], [4, 5, 7], [4, 7, 6], [0, 1, 5], [0, 5, 4], [2, 6, 7], [2, 7, 3], [0, 4, 6], [0, 6, 2], [1, 3, 7], [1, 7, 5]];
    let tags = vec![0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5];
    (points, triangles, tags)
}

/// The model: steel in the cube, clamped on the bottom face, pressed on the top one.
fn model() -> Model {
    let mut model = Model::default();
    model.add_set("all", Set::of_geometry(vec![GeometryRef::body("Cube").unwrap()])).unwrap();
    model.add_set("bottom", Set::of_geometry(vec![GeometryRef::face("Cube", "f0").unwrap()])).unwrap();
    model.add_set("top", Set::of_geometry(vec![GeometryRef::face("Cube", "f1").unwrap()])).unwrap();
    model.add_material("Steel", ModelMaterial { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.0 }), ..Default::default() }).unwrap();
    model
        .add_section(
            "Solid",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Solid {},
                formulation: Default::default(),
                reference_point: None,
            },
        )
        .unwrap();
    model.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("bottom".into()) }).unwrap();
    model.add_load("Press", Load::Pressure { set: "top".into(), magnitude: PRESSURE }).unwrap();
    let mut st = Step::new("Press", Procedure::Static {});
    st.boundary_conditions.insert("Clamp".into());
    st.loads.insert("Press".into());
    model.add_step(st, None).unwrap();
    model
}

/// The cube's part.
fn part() -> Part {
    let (points, triangles, tags) = cube();
    let surface = surface("Cube", &points, &triangles, &tags, geometry_length(WELD_MM)).unwrap();
    let faces = (0..6).map(|k| Face { name: format!("f{k}"), plane_normal: None }).collect();
    Part::new("Cube", surface, faces)
}

/// The cube's problem with cells of half its edge and degree 2, read at the points `at`.
fn solve_at(model: &Model, at: &[[f64; 3]]) -> Result<Solved, Error> {
    let part = part();
    let step = step(model, None)?;
    let mut warnings = Vec::new();
    let (material, material_name) = material(model, "Cube", &mut warnings)?;
    let options = Options { degree: 2, ..Options::new(geometry_length(EDGE_MM / 2.0)) };
    let limits = fieldcraft_solver::Limits::default();
    let problem = Problem { model, step, part: &part, material: &material as &Material, material_name, options: &options, limits: &limits, at };
    solve(&problem, warnings)
}

/// The cube's problem, read at its centre.
fn solved(model: &Model) -> Solved {
    solve_at(model, &[geometry_point([EDGE_MM / 2.0; 3])]).unwrap()
}

/// A clamped cube under uniform pressure is in uniaxial compression: sigma_zz = -p, the rest is 0,
/// and u_z = -p z / E (nu = 0), so the stress, the travel and the reactions have exact values.
#[test]
fn a_clamped_cube_under_pressure_has_the_uniform_stress() {
    let model = model();
    let s = solved(&model);
    let von_mises = s.max_von_mises.expect("a peak").value;
    assert!((von_mises - PRESSURE).abs() <= STRESS * PRESSURE, "{von_mises}");
    let travel = s.max_displacement.expect("a peak").value;
    let exact = PRESSURE * geometry_length(EDGE_MM) / YOUNG;
    assert!((travel - exact).abs() <= TRAVEL * exact, "{travel} {exact}");
    let (read, _) = s.points[0];
    let (_, stress) = read.expect("the centre is in material");
    assert!((stress[2] + PRESSURE).abs() <= STRESS * PRESSURE, "{stress:?}");
    let area = geometry_length(EDGE_MM) * geometry_length(EDGE_MM);
    let applied = s.applied_total;
    assert!(applied[0] == 0.0 && applied[1] == 0.0 && (applied[2] + PRESSURE * area).abs() <= 1e-9 * PRESSURE * area, "{applied:?}");
    let reaction = s.reaction_total;
    assert!((reaction[2] - PRESSURE * area).abs() <= 1e-6 * PRESSURE * area, "{reaction:?}");
    assert!(s.warnings.is_empty(), "{:?}", s.warnings);
}

/// The result is the same bits at any thread count.
#[test]
fn the_threads_do_not_change_the_bits() {
    let model = model();
    let bits = |s: &Solved| -> Vec<u64> {
        let mut out = vec![s.solution.strain_energy.to_bits()];
        for read in &s.sampled.values {
            match read {
                Some((u, stress)) => out.extend(u.iter().chain(stress).map(|c| c.to_bits())),
                None => out.push(u64::MAX),
            }
        }
        for peak in [s.max_von_mises, s.max_displacement].into_iter().flatten() {
            out.push(peak.value.to_bits());
        }
        out
    };
    let one = bits(&fieldcraft_parallel::with_threads(1, || solved(&model)));
    for threads in [2, 7] {
        assert_eq!(bits(&fieldcraft_parallel::with_threads(threads, || solved(&model))), one, "{threads} threads");
    }
}

/// What the step cannot solve is refused with an error, never solved past: a support on another
/// body, a step that holds the body nowhere, a body with no size, too many points to read.
#[test]
fn what_the_grid_cannot_solve_is_refused() {
    let mut elsewhere = model();
    elsewhere.add_set("other", Set::of_geometry(vec![GeometryRef::face("Other", "f0").unwrap()])).unwrap();
    elsewhere.add_boundary_condition("Away", BoundaryCondition::Fixed { target: Target::Set("other".into()) }).unwrap();
    let mut step = elsewhere.steps().first().unwrap().clone();
    step.boundary_conditions.insert("Away".into());
    elsewhere.replace_step(step).unwrap();
    assert!(matches!(solve_at(&elsewhere, &[]), Err(Error::Refused(m)) if m.contains("names body `Other`")));

    let mut unheld = model();
    let mut step = unheld.steps().first().unwrap().clone();
    step.boundary_conditions.clear();
    unheld.replace_step(step).unwrap();
    assert!(matches!(solve_at(&unheld, &[]), Err(Error::Params(m)) if m.contains("holds body `Cube` nowhere")));

    let options = Options::new(1.0);
    for diagonal in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(tolerance(&options, diagonal), Err(Error::Params(_))), "{diagonal}");
    }
    let many = vec![[0.0; 3]; MAX_AT + 1];
    assert!(matches!(solve_at(&model(), &many), Err(Error::Params(m)) if m.contains("at most")));
}

/// A fallback of the solver is said in words; a solve that fell back on nothing says nothing.
#[test]
fn a_fallback_has_its_sentence() {
    let s = solved(&model());
    let asked = Options { degree: 2, ..Options::new(geometry_length(EDGE_MM / 2.0)) };
    let mut said = Vec::new();
    fallbacks(&s.solution.stats, &asked, &mut said);
    assert!(said.is_empty(), "{said:?}");
    let mut stats = s.solution.stats;
    stats.turning_cells = 7;
    fallbacks(&stats, &asked, &mut said);
    assert!(said.len() == 1 && said[0].contains("7 cells hold surface that is curved more tightly"), "{said:?}");
}
