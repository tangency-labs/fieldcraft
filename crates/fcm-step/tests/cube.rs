//! The grid step of a clamped cube under pressure, from a model and a tagged surface alone: the
//! closed-form solution, the same bits on any thread count, and what it refuses. And of cubes
//! stacked with no bond between them: bonded where their faces are found to touch.

use fieldcraft_fcm::{Material, Options};
use fieldcraft_fcm_step::{Body, Error, Face, MAX_AT, Part, Problem, Solved, bond_tolerance, fallbacks, material, solve, step, surface, tolerance};
use fieldcraft_model::units::{geometry_length, geometry_point};
use fieldcraft_model::{
    Bond, BoundaryCondition, Elastic, GeometryRef, Grip, Load, Material as ModelMaterial, Model, Procedure, Section, SectionKind, Set, Step, Target,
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
    model_of(&["Cube"])
}

/// A model of the cubes `bodies`, all in steel: the first clamped on its bottom face, the last
/// pressed on its top one, and no bond between them.
fn model_of(bodies: &[&str]) -> Model {
    let (lowest, highest) = (bodies[0], bodies[bodies.len() - 1]);
    let mut model = Model::default();
    model.add_set("all", Set::of_geometry(bodies.iter().map(|body| GeometryRef::body(*body).unwrap()).collect())).unwrap();
    model.add_set("bottom", Set::of_geometry(vec![GeometryRef::face(lowest, "f0").unwrap()])).unwrap();
    model.add_set("top", Set::of_geometry(vec![GeometryRef::face(highest, "f1").unwrap()])).unwrap();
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
    part_of("Cube", 0.0)
}

/// The cube as body `name`, raised along z by `lift_mm`.
fn part_of(name: &str, lift_mm: f64) -> Part {
    let (mut points, triangles, tags) = cube();
    for point in &mut points {
        point[2] += geometry_length(lift_mm);
    }
    let surface = surface(name, &points, &triangles, &tags, geometry_length(WELD_MM)).unwrap();
    let faces = (0..6).map(|k| Face { name: format!("f{k}"), plane_normal: None, curved: None }).collect();
    Part::new(name, surface, faces)
}

/// The cube's problem with cells of half its edge and degree 2, read at the points `at`.
fn solve_at(model: &Model, at: &[[f64; 3]]) -> Result<Solved, Error> {
    let part = part();
    let step = step(model, None)?;
    let mut warnings = Vec::new();
    let (material, material_name) = material(model, "Cube", &mut warnings)?;
    let options = Options { degree: 2, ..Options::new(geometry_length(EDGE_MM / 2.0)) };
    let limits = fieldcraft_solver::Limits::default();
    let bodies = [Body { part: &part, material: &material as &Material, material_name, options: &options, tolerance: 0.0 }];
    let problem = Problem { model, step, bodies: &bodies, find_bonds: true, limits: &limits, at };
    solve(&problem, warnings)
}

/// A face whose tag is far past the others is one face, and no faces between are made.
#[test]
fn a_face_tag_far_past_the_others_makes_one_face() {
    let model = model();
    let (points, triangles, mut tags) = cube();
    // The last face (x = edge) carries a tag far past the six named.
    let far = 1_000_000_000;
    for tag in tags.iter_mut().skip(10) {
        *tag = far;
    }
    let surface = surface("Cube", &points, &triangles, &tags, geometry_length(WELD_MM)).unwrap();
    let faces = (0..6).map(|k| Face { name: format!("f{k}"), plane_normal: None, curved: None }).collect();
    let part = Part::new("Cube", surface, faces);
    let step = step(&model, None).unwrap();
    let mut warnings = Vec::new();
    let (material, material_name) = material(&model, "Cube", &mut warnings).unwrap();
    let options = Options { degree: 2, ..Options::new(geometry_length(EDGE_MM / 2.0)) };
    let limits = fieldcraft_solver::Limits::default();
    let bodies = [Body { part: &part, material: &material as &Material, material_name, options: &options, tolerance: 0.0 }];
    let s =
        fieldcraft_fcm_step::solve(&Problem { model: &model, step, bodies: &bodies, find_bonds: true, limits: &limits, at: &[] }, warnings).unwrap();
    // The six named faces and the far one, each sampled point on one of them.
    assert_eq!(s.faces, [(0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (0, far)]);
    assert!(s.point_faces.iter().all(|face| face.is_some_and(|f| f < 7)));
}

/// The cube's problem, read at its centre.
fn solved(model: &Model) -> Solved {
    solve_at(model, &[geometry_point([EDGE_MM / 2.0; 3])]).unwrap()
}

/// A clamped cube under uniform pressure has the exact uniaxial stress, travel and reactions.
#[test]
fn a_clamped_cube_under_pressure_has_the_uniform_stress() {
    // sigma_zz = -p, the rest is 0, and u_z = -p z / E (nu = 0).
    let model = model();
    let s = solved(&model);
    let von_mises = s.max_von_mises.expect("a peak").value;
    assert!((von_mises - PRESSURE).abs() <= STRESS * PRESSURE, "{von_mises}");
    let travel = s.max_displacement.expect("a peak").value;
    let exact = PRESSURE * geometry_length(EDGE_MM) / YOUNG;
    assert!((travel - exact).abs() <= TRAVEL * exact, "{travel} {exact}");
    let (_, stress) = s.points[0].expect("the centre is in material").read;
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
        let mut out = vec![s.solutions[0].strain_energy.to_bits()];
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
/// body, displacements by mesh node, a step that holds the body nowhere, a body with no size, too many
/// points to read.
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

    // Displacements given at a mesh's nodes: the grid has none.
    let mut mapped = model();
    let cut = BoundaryCondition::Submodel {
        target: Target::Set("bottom".into()),
        values: [(1, [0.0; 3])].into(),
        dofs: fieldcraft_model::Dofs::try_from(vec![1, 2, 3]).unwrap(),
        source: String::new(),
    };
    mapped.add_boundary_condition("Cut", cut).unwrap();
    let mut step = mapped.steps().first().unwrap().clone();
    step.boundary_conditions.insert("Cut".into());
    mapped.replace_step(step).unwrap();
    assert!(matches!(solve_at(&mapped, &[]), Err(Error::Refused(m)) if m.contains("`Cut` is not one the grid takes")));

    let options = Options::new(1.0);
    for diagonal in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(tolerance(&options, diagonal), Err(Error::Params(_))), "{diagonal}");
    }
    let many = vec![[0.0; 3]; MAX_AT + 1];
    assert!(matches!(solve_at(&model(), &many), Err(Error::Params(m)) if m.contains("at most")));

    // The same body twice: the second would be given none of its supports and loads.
    let (model, part) = (model(), part());
    let step = fieldcraft_fcm_step::step(&model, None).unwrap();
    let (material, material_name) = material(&model, "Cube", &mut Vec::new()).unwrap();
    let options = Options::new(geometry_length(EDGE_MM / 2.0));
    let body = || Body { part: &part, material: &material as &Material, material_name, options: &options, tolerance: 0.0 };
    let limits = fieldcraft_solver::Limits::default();
    let twice = Problem { model: &model, step, bodies: &[body(), body()], find_bonds: true, limits: &limits, at: &[] };
    assert!(matches!(solve(&twice, Vec::new()), Err(Error::Params(m)) if m.contains("given twice")));
}

/// A fallback of the solver is said in words; a solve that fell back on nothing says nothing.
#[test]
fn a_fallback_has_its_sentence() {
    let s = solved(&model());
    let asked = Options { degree: 2, ..Options::new(geometry_length(EDGE_MM / 2.0)) };
    let mut said = Vec::new();
    fallbacks(&s.solutions[0].stats, &asked, &mut said);
    assert!(said.is_empty(), "{said:?}");
    let mut stats = s.solutions[0].stats;
    stats.turning_cells = 7;
    fallbacks(&stats, &asked, &mut said);
    assert!(said.len() == 1 && said[0].contains("7 cells hold surface that is curved more tightly"), "{said:?}");
}

/// How far the triangles of a cube lie from its faces, as its body gives it: they lie on them,
/// so any length is a bound, and this one is above the rounding of faces that lie on each other.
fn within() -> f64 {
    geometry_length(EDGE_MM / 1024.0)
}

/// Cubes `bodies` of `model`, each raised to its height (mm), solved with cells of half an edge
/// and degree 2, and read at the centre of each.
fn solve_stack(model: &Model, bodies: &[(&str, f64)], find_bonds: bool, within: f64) -> Result<Solved, Error> {
    let parts: Vec<Part> = bodies.iter().map(|(name, lift)| part_of(name, *lift)).collect();
    let at: Vec<[f64; 3]> = bodies.iter().map(|(_, lift)| geometry_point([EDGE_MM / 2.0, EDGE_MM / 2.0, lift + EDGE_MM / 2.0])).collect();
    let step = step(model, None)?;
    let mut warnings = Vec::new();
    let (material, material_name) = material(model, bodies[0].0, &mut warnings)?;
    let options = Options { degree: 2, ..Options::new(geometry_length(EDGE_MM / 2.0)) };
    let limits = fieldcraft_solver::Limits::default();
    let bodies: Vec<Body> =
        parts.iter().map(|part| Body { part, material: &material, material_name, options: &options, tolerance: within }).collect();
    solve(&Problem { model, step, bodies: &bodies, find_bonds, limits: &limits, at: &at }, warnings)
}

/// `model` with the bond `Glue` of the top of cube `lower` and the bottom of cube `upper`.
fn glued(model: &Model, lower: &str, upper: &str) -> Model {
    let mut model = model.clone();
    model.add_set("glue_first", Set::of_geometry(vec![GeometryRef::face(lower, "f1").unwrap()])).unwrap();
    model.add_set("glue_second", Set::of_geometry(vec![GeometryRef::face(upper, "f0").unwrap()])).unwrap();
    model.add_bond("Glue", Bond::new("glue_first", "glue_second", Grip::Bonded)).unwrap();
    model
}

/// The solver's refusal of a solve, as it reads.
fn refusal(solved: Result<Solved, Error>) -> String {
    match solved {
        Err(Error::Grid(e)) => e.to_string(),
        Err(other) => panic!("{other}"),
        Ok(s) => panic!("solved, with {:?}", s.joints),
    }
}

/// Two cubes with no bond between them are bonded where they touch, and carry the exact uniform stress.
#[test]
fn stacked_cubes_with_no_bond_are_bonded_where_they_touch() {
    let stack = [("Low", 0.0), ("High", EDGE_MM)];
    let model = model_of(&["Low", "High"]);
    let s = solve_stack(&model, &stack, true, within()).unwrap();
    // One bond, of the top of `Low` (f1) and the bottom of `High` (f0), over the face they share.
    let edge = geometry_length(EDGE_MM);
    assert_eq!(s.joints.len(), 1, "{:?}", s.joints);
    let joint = &s.joints[0];
    assert!(joint.found && joint.grip == Grip::Bonded && joint.name == "Low to High", "{joint:?}");
    assert_eq!((&joint.first, &joint.second), (&(0, vec![1]), &(1, vec![0])));
    assert_eq!(joint.tolerance, bond_tolerance(within(), within()));
    assert!((joint.area - edge * edge).abs() <= 1e-9 * edge * edge, "{joint:?}");
    // sigma_zz = -p through both, and u_z = -p z / E (nu = 0): the top travels by two edges' worth.
    let von_mises = s.max_von_mises.expect("a peak").value;
    assert!((von_mises - PRESSURE).abs() <= STRESS * PRESSURE, "{von_mises}");
    let (travel, exact) = (s.max_displacement.expect("a peak").value, PRESSURE * 2.0 * edge / YOUNG);
    assert!((travel - exact).abs() <= TRAVEL * exact, "{travel} {exact}");
    for (body, point) in s.points.iter().enumerate() {
        let point = point.expect("the centre is in material");
        assert!(point.body == body && (point.read.1[2] + PRESSURE).abs() <= STRESS * PRESSURE, "{point:?}");
    }
    assert!((s.reaction_total[2] - PRESSURE * edge * edge).abs() <= 1e-6 * PRESSURE * edge * edge, "{:?}", s.reaction_total);
    // What was not asked for is said, once.
    assert_eq!(s.warnings.len(), 1, "{:?}", s.warnings);
    assert!(s.warnings[0].contains("solved bonded where their faces were found to touch (`Low to High`)"), "{:?}", s.warnings);

    // The same bond given by the model is solved to the same bits, and is not said to be found.
    let given = solve_stack(&glued(&model, "Low", "High"), &stack, true, within()).unwrap();
    assert!(!given.joints[0].found && given.joints[0].name == "Glue" && given.warnings.is_empty(), "{:?} {:?}", given.joints, given.warnings);
    let bits = |s: &Solved| -> Vec<u64> {
        let energies = s.solutions.iter().map(|solution| solution.strain_energy);
        energies
            .chain(s.joints.iter().map(|joint| joint.area))
            .chain([s.max_von_mises.unwrap().value, s.max_displacement.unwrap().value])
            .map(f64::to_bits)
            .collect()
    };
    assert_eq!(bits(&s), bits(&given));
}

/// Without the search, or where nothing touches, a cube that nothing holds is refused, and why.
#[test]
fn a_cube_no_bond_is_found_for_is_refused() {
    let model = model_of(&["Low", "High"]);
    // Not searched: the solver's refusal as it is.
    let e = refusal(solve_stack(&model, &[("Low", 0.0), ("High", EDGE_MM)], false, within()));
    assert!(e.contains("nothing holds body 1") && e.ends_with("(body 1 is `High`)"), "{e}");
    // Searched, and an edge apart: the refusal says that nothing was found.
    let e = refusal(solve_stack(&model, &[("Low", 0.0), ("High", 2.0 * EDGE_MM)], true, within()));
    assert!(e.contains("nothing holds body 1") && e.ends_with("no faces of theirs were found to touch"), "{e}");
    // Bodies given no chordal tolerance have no tolerance to touch within: refused, and why it was searched.
    let e = refusal(solve_stack(&model, &[("Low", 0.0), ("High", EDGE_MM)], true, 0.0));
    assert!(e.contains("is not a positive length") && e.contains("the model has no bond between the bodies solved"), "{e}");
}

/// The bonds found are in the order of their names, whatever the order of the bodies.
#[test]
fn found_bonds_are_in_the_order_of_their_names() {
    let stack = [("Middle", EDGE_MM), ("Low", 0.0), ("High", 2.0 * EDGE_MM)];
    let s = solve_stack(&model_of(&["Low", "Middle", "High"]), &stack, true, within()).unwrap();
    let joints: Vec<_> = s.joints.iter().map(|joint| (joint.name.as_str(), joint.first.0, joint.second.0)).collect();
    assert_eq!(joints, [("Middle to High", 0, 2), ("Middle to Low", 0, 1)]);
}

/// A body that touches none of the others is named, where bonds were found between those.
#[test]
fn a_body_apart_from_bonded_ones_is_named() {
    let mut model = model_of(&["Low", "High"]);
    // Clamped on its own bottom, so that nothing else tells that it has no bond.
    model.add_set("away", Set::of_geometry(vec![GeometryRef::face("Away", "f0").unwrap()])).unwrap();
    model.add_boundary_condition("ClampAway", BoundaryCondition::Fixed { target: Target::Set("away".into()) }).unwrap();
    let mut step = model.steps().first().unwrap().clone();
    step.boundary_conditions.insert("ClampAway".into());
    model.replace_step(step).unwrap();
    let s = solve_stack(&model, &[("Low", 0.0), ("High", EDGE_MM), ("Away", 3.0 * EDGE_MM)], true, within()).unwrap();
    assert_eq!(s.joints.len(), 1, "{:?}", s.joints);
    assert!(s.warnings.len() == 2 && s.warnings[1].contains("no bond was found for body `Away`"), "{:?}", s.warnings);
}

/// With one bond of the model between two of the bodies, no other is searched for.
#[test]
fn a_bond_of_the_model_ends_the_search() {
    let stack = [("Low", 0.0), ("Middle", EDGE_MM), ("High", 2.0 * EDGE_MM)];
    let model = model_of(&["Low", "Middle", "High"]);
    // All three with none: two bonds are found, and the three carry the uniform stress.
    let s = solve_stack(&model, &stack, true, within()).unwrap();
    let names: Vec<&str> = s.joints.iter().map(|joint| joint.name.as_str()).collect();
    assert_eq!(names, ["Low to Middle", "Middle to High"]);
    let von_mises = s.max_von_mises.expect("a peak").value;
    assert!((von_mises - PRESSURE).abs() <= STRESS * PRESSURE, "{von_mises}");
    // The lower two bonded by the model: `High` is held by nothing, though it touches `Middle`.
    let e = refusal(solve_stack(&glued(&model, "Low", "Middle"), &stack, true, within()));
    assert!(e.contains("nothing holds body 2") && e.ends_with("(body 2 is `High`)"), "{e}");
}
