//! Load combinations: linear static results added with factors against the direct solution of
//! the combined load, beam theory (S. P. Timoshenko and J. N. Goodier, *Theory of Elasticity*,
//! 3rd ed., McGraw-Hill, 1970; the Timoshenko beam's shear deflection as in `beam3.rs`) and
//! equilibrium. Run with `--nocapture` to see the errors.

mod common;

use common::*;
use fieldcraft_model::{
    BeamProfile, BoundaryCondition, Combination, CouplingKind, Distribution, Elastic, ElementEdge, ElementKind, Load, Material, Model, Procedure,
    ReferencePoint, Section, SectionKind, Set, Step, Target, Term,
};
use fieldcraft_solver::{Limits, StaticResult, combine, solve_static};

fn solve(m: &Model, step: &str) -> StaticResult {
    solve_static(m, Some(step), &Limits::default()).unwrap()
}

/// A static step `step` with the boundary conditions of `Step` and the loads `loads`.
fn step(m: &mut Model, step: &str, loads: &[(&str, Load)]) {
    let mut s = Step::new(step, Procedure::Static {});
    s.boundary_conditions = m.step("Step").unwrap().boundary_conditions.clone();
    for (name, load) in loads {
        m.add_load(name, load.clone()).unwrap();
        s.loads.insert((*name).into());
    }
    m.add_step(s, None).unwrap();
}

fn force(set: &str, vector: [f64; 3]) -> Load {
    Load::Force { target: Target::Set(set.into()), vector, distribution: Distribution::Total }
}

fn moment(set: &str, vector: [f64; 3]) -> Load {
    Load::Moment { target: Target::Set(set.into()), vector, distribution: Distribution::Total }
}

/// Every number of a result, field by field.
fn fields(r: &StaticResult) -> Vec<(&'static str, Vec<f64>)> {
    let flat = |v: &[[f64; 3]]| v.iter().flatten().copied().collect::<Vec<f64>>();
    let points = || r.elements.iter().flat_map(|e| &e.points);
    vec![
        ("displacement", flat(&r.displacement)),
        ("rotation", flat(&r.rotation)),
        // The totals beside their terms: those of a balanced load are round-off.
        ("reaction", r.reaction.iter().chain([&r.applied_total, &r.reaction_total]).flatten().copied().collect()),
        ("reaction moment", flat(&r.reaction_moment)),
        ("nodal stress", r.stress.iter().flatten().copied().collect()),
        ("von Mises", r.von_mises.clone()),
        ("element nodal stress", r.elements.iter().flat_map(|e| &e.nodal).flatten().copied().collect()),
        ("point strain", points().flat_map(|p| p.strain).collect()),
        ("point stress", points().flat_map(|p| p.stress).collect()),
        ("shell forces", r.shells.iter().flat_map(|s| &s.stress.forces).flatten().copied().collect()),
        (
            "shell stress",
            r.shells.iter().flat_map(|s| s.stress.bottom.iter().chain(&s.stress.middle).chain(&s.stress.top)).flatten().copied().collect(),
        ),
        ("beam forces", r.beams.iter().flat_map(|b| b.forces.ends).flatten().collect()),
        ("pipe walls", r.beams.iter().filter_map(|b| b.pipe).flat_map(|w| [w.radial, w.hoop, w.axial]).flatten().collect()),
        ("points", r.reference_points.iter().flat_map(|p| p.displacement.into_iter().chain(p.reaction)).collect()),
    ]
}

/// The largest difference of each field, over the field's largest value.
fn compare(what: &str, got: &StaticResult, want: &StaticResult, tolerance: f64) {
    for ((field, a), (_, b)) in fields(got).into_iter().zip(fields(want)) {
        assert_eq!(a.len(), b.len(), "{what}: {field}");
        let size = b.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let off = a.iter().zip(&b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        if size > 0.0 {
            eprintln!("{what}: {field} differs by {:.1e} of {size:.3e}", off / size);
        }
        assert!(off <= tolerance * size, "{what}: {field} differs by {off:e} of {size:e}");
    }
}

/// A clamped bar of solids with its far end coupled to a reference point, under three loads.
fn block() -> Grid {
    let mut g = grid([6, 2, 2], ElementKind::Hex20, |q| [6.0 * q[0], q[1], 1.5 * q[2]]);
    g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::Static {});
    g.fixed("base", |q| near(q[0], 0.0));
    g.couple("RP", [6.5, 0.5, 0.75], CouplingKind::Distributing, &[1, 2, 3, 4, 5, 6], |q| near(q[0], 1.0));
    g.face_set("top", |q| near(q[2], 1.0));
    let rp = || Target::ReferencePoint("RP".into());
    step(&mut g.model, "Pull", &[("pull", Load::Force { target: rp(), vector: [3.0, 0.0, 0.0], distribution: Distribution::Total })]);
    step(&mut g.model, "Twist", &[("twist", Load::Moment { target: rp(), vector: [0.7, 0.2, 0.0], distribution: Distribution::Total })]);
    step(&mut g.model, "Press", &[("press", Load::Pressure { set: "top".into(), magnitude: 0.4 })]);
    let all = |f: [f64; 3]| {
        [
            ("pull-all", Load::Force { target: rp(), vector: [3.0 * f[0], 0.0, 0.0], distribution: Distribution::Total }),
            ("twist-all", Load::Moment { target: rp(), vector: [0.7 * f[1], 0.2 * f[1], 0.0], distribution: Distribution::Total }),
            ("press-all", Load::Pressure { set: "top".into(), magnitude: 0.4 * f[2] }),
        ]
    };
    step(&mut g.model, "Direct", &all(FACTORS));
    g
}

const FACTORS: [f64; 3] = [1.35, -1.5, 0.75];

/// The combination is the direct solution under the combined load, to round-off, in every field.
/// The von Mises stress is the one of the summed tensor.
#[test]
fn a_combination_is_the_direct_solution_of_solids_and_a_coupled_point() {
    let g = block();
    let parts = ["Pull", "Twist", "Press"].map(|s| solve(&g.model, s));
    let terms: Vec<(&StaticResult, f64)> = parts.iter().zip(FACTORS).collect();
    let sum = combine("Sum", &terms).unwrap();
    assert_eq!(sum.step, "Sum");
    compare("solids", &sum, &solve(&g.model, "Direct"), 1e-10);
    for (s, v) in sum.stress.iter().zip(&sum.von_mises) {
        assert_eq!(*v, fieldcraft_fem::von_mises(s));
    }
}

/// A clamped strip of shells and a clamped pipe of beams, under loads in and across them: the
/// section forces, the surface stresses, the rotations and the pipe's wall stresses add too.
#[test]
fn a_combination_is_the_direct_solution_of_shells_and_beams() {
    let mut m = Model::default();
    let elastic = Elastic::Isotropic { young: 1000.0, poisson: 0.3 };
    m.add_material("Mat", Material { elastic: Some(elastic), ..Material::default() }).unwrap();
    m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    for i in 0..=4u32 {
        for j in 0..=1u32 {
            m.set_node(10 * j + i + 1, [f64::from(i), f64::from(j), 0.0]).unwrap();
        }
        m.set_node(100 + i, [f64::from(i), 3.0, 0.0]).unwrap();
    }
    for i in 0..4u32 {
        m.set_element(i + 1, ElementKind::Quad4, vec![i + 1, i + 2, i + 12, i + 11]).unwrap();
        m.set_element(i + 11, ElementKind::Beam2, vec![100 + i, 101 + i]).unwrap();
    }
    let shell = SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 5 };
    let pipe = SectionKind::Beam { profile: BeamProfile::Pipe { radius: 0.2, thickness: 0.05 }, orientation: [0.0, 0.0, 1.0] };
    for (name, elements, kind) in [("plate", vec![1, 2, 3, 4], shell), ("pipe", vec![11, 12, 13, 14], pipe)] {
        m.add_set(name, Set { elements, ..Set::default() }).unwrap();
        let section = Section { set: name.into(), material: "Mat".into(), kind, formulation: full(), reference_point: None };
        m.add_section(name, section).unwrap();
    }
    for (name, nodes) in [("base", vec![1, 11, 100]), ("corner", vec![5]), ("tip", vec![104])] {
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    m.add_boundary_condition("base", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.set_boundary_condition_active("Step", "base", true).unwrap();
    let pressure = |p: f64| Load::PipePressure { set: "pipe".into(), internal: p, external: 0.0 };
    step(&mut m, "Lift", &[("lift", force("corner", [0.2, 0.1, 1e-3])), ("bend", force("tip", [0.0, 2e-3, 1e-3])), ("inside", pressure(2.0))]);
    step(&mut m, "Turn", &[("turn", moment("tip", [1e-3, 0.0, 2e-3])), ("push", force("corner", [-0.1, 0.0, 0.0])), ("inside2", pressure(1.0))]);
    let (a, b) = (1.35, -1.5);
    let both = [
        ("lift3", force("corner", [0.2 * a - 0.1 * b, 0.1 * a, 1e-3 * a])),
        ("bend3", force("tip", [0.0, 2e-3 * a, 1e-3 * a])),
        ("turn3", moment("tip", [1e-3 * b, 0.0, 2e-3 * b])),
        ("inside3", pressure(2.0 * a + 1.0 * b)),
    ];
    step(&mut m, "Direct", &both);
    step(&mut m, "Dry", &[("dry", force("tip", [0.0, 0.0, 1e-3]))]);
    let (lift, turn, dry) = (solve(&m, "Lift"), solve(&m, "Turn"), solve(&m, "Dry"));
    let sum = combine("Sum", &[(&lift, a), (&turn, b)]).unwrap();
    let walls = |r: &StaticResult| r.warnings.iter().any(|w| w.contains("wall stresses of pipes"));
    assert!(sum.beams.iter().all(|b| b.pipe.is_some()) && !walls(&sum), "{:?}", sum.warnings);
    compare("shells and beams", &sum, &solve(&m, "Direct"), 1e-10);
    // A step without a pipe pressure does not say what it adds to the wall's axial stress.
    let sum = combine("Sum", &[(&lift, 1.0), (&dry, 1.0)]).unwrap();
    assert!(sum.beams.iter().all(|b| b.pipe.is_none()) && walls(&sum), "{:?}", sum.warnings);
    assert_eq!(combine("Sum", &[(&lift, 1.0), (&dry, 0.0)]).unwrap().beams, lift.beams);
}

/// A cantilever of solids with an axial and two transverse end loads, factors of both signs:
/// σ_x = N/A + M_y z/I_y − M_z y/I_z at mid-span, whatever the signs, and the von Mises stress
/// on an edge, where no shear acts, is |σ_x|. ν = 0 leaves the clamp without a disturbance.
#[test]
fn a_cantilever_under_three_combined_loads_follows_beam_theory() {
    let (length, b, h) = (10.0, 1.0, 2.0);
    let (n, vy, vz) = (4.0, 0.3, 0.5);
    let mut g = grid([10, 2, 2], ElementKind::Hex20, |q| [length * q[0], b * (q[1] - 0.5), h * (q[2] - 0.5)]);
    g.define(iso(1000.0, 0.0), None, full(), Procedure::Static {});
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("end", |q| near(q[0], 1.0));
    let traction = |v: [f64; 3]| Load::Force { target: Target::Set("end".into()), vector: v, distribution: Distribution::Total };
    step(&mut g.model, "Axial", &[("axial", traction([n, 0.0, 0.0]))]);
    step(&mut g.model, "SideY", &[("y", traction([0.0, vy, 0.0]))]);
    step(&mut g.model, "SideZ", &[("z", traction([0.0, 0.0, vz]))]);
    let parts = ["Axial", "SideY", "SideZ"].map(|s| solve(&g.model, s));
    let (area, iy, iz) = (b * h, b * h.powi(3) / 12.0, h * b.powi(3) / 12.0);
    let x = length / 2.0;
    for f in [[1.0, 1.0, 1.0], [1.35, -1.5, 0.75], [-1.0, 1.5, -2.0], [0.0, -1.0, 1.0]] {
        let terms: Vec<(&StaticResult, f64)> = parts.iter().zip(f).collect();
        let sum = combine("Sum", &terms).unwrap();
        for (sy, sz) in [(-1.0, -1.0), (-1.0, 1.0), (1.0, -1.0), (1.0, 1.0)] {
            let at = [x, sy * b / 2.0, sz * h / 2.0];
            let label = g.nodes_where(|q| near(q[0], 0.5) && near(q[1], (sy + 1.0) / 2.0) && near(q[2], (sz + 1.0) / 2.0))[0];
            let i = sum.nodes.binary_search(&label).unwrap();
            // A force along +y at the free end pulls the −y side.
            let arm = length - x;
            let want = f[0] * n / area - f[1] * vy * arm * at[1] / iz - f[2] * vz * arm * at[2] / iy;
            let (got, mises) = (sum.stress[i][0], sum.von_mises[i]);
            let scale = n / area + vy * arm * b / 2.0 / iz + vz * arm * h / 2.0 / iy;
            eprintln!("factors {f:?} at {at:?}: {got:.6} vs {want:.6}, von Mises {mises:.6}");
            assert!((got - want).abs() < 1e-4 * scale && (mises - want.abs()).abs() < 5e-3 * scale, "{f:?} at {at:?}: {got}, {mises} vs {want}");
        }
        // The supports carry the factored loads.
        for (r, l) in sum.reaction_total.iter().zip([f[0] * n, f[1] * vy, f[2] * vz]) {
            assert!((r + l).abs() < 1e-10 * n, "{:?}", sum.reaction_total);
        }
    }
}

/// The three-node beam is exact at its end nodes, so the combined tip deflections and the root's
/// section forces are those of a Timoshenko cantilever to round-off.
#[test]
fn a_beam_cantilever_under_three_combined_loads_is_exact() {
    let (e, nu, length) = (210e3, 0.3, 400.0);
    let load = [1000.0, 300.0, 500.0];
    let profile = BeamProfile::Rectangle { width: 100.0, height: 200.0 };
    let (p, g) = (profile.properties(nu), e / (2.0 * (1.0 + nu)));
    let mut m = Model::default();
    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: e, poisson: nu }), ..Material::default() }).unwrap();
    m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    for i in 0..3u32 {
        m.set_node(i + 1, [length * f64::from(i) / 2.0, 0.0, 0.0]).unwrap();
    }
    m.set_element(1, ElementKind::Beam3, vec![1, 3, 2]).unwrap();
    m.add_set("beam", Set { elements: vec![1], ..Set::default() }).unwrap();
    // The section's y axis along the global Y, so its z axis is the global Z.
    let kind = SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] };
    m.add_section("beam", Section { set: "beam".into(), material: "Mat".into(), kind, formulation: full(), reference_point: None }).unwrap();
    for (name, node) in [("root", 1), ("tip", 3)] {
        m.add_set(name, Set { nodes: vec![node], ..Set::default() }).unwrap();
    }
    m.add_boundary_condition("root", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Step", "root", true).unwrap();
    for (k, name) in ["X", "Y", "Z"].into_iter().enumerate() {
        let mut v = [0.0; 3];
        v[k] = load[k];
        step(&mut m, name, &[(["fx", "fy", "fz"][k], force("tip", v))]);
    }
    let parts = ["X", "Y", "Z"].map(|s| solve(&m, s));
    let bend = |i: f64| length.powi(3) / (3.0 * e * i);
    let unit = [length / (e * p.area), bend(p.iz) + length / (g * p.shear_y), bend(p.iy) + length / (g * p.shear_z)];
    for f in [[1.0, 1.0, 1.0], [1.35, -1.5, 0.75], [-1.0, 1.5, -2.0]] {
        let terms: Vec<(&StaticResult, f64)> = parts.iter().zip(f).collect();
        let sum = combine("Sum", &terms).unwrap();
        for k in 0..3 {
            let want = f[k] * load[k] * unit[k];
            assert!((sum.displacement[2][k] - want).abs() < 1e-9 * want.abs(), "{:?} along {k} vs {want}", sum.displacement[2]);
            assert!((sum.reaction_total[k] + f[k] * load[k]).abs() < 1e-9 * load[k], "{:?}", sum.reaction_total);
        }
        // N, V_y, V_z, T, M_y, M_z at the clamp.
        let want = [f[0] * load[0], f[1] * load[1], f[2] * load[2], 0.0, -f[2] * load[2] * length, f[1] * load[1] * length];
        for (got, want) in sum.beams[0].forces.ends[0].iter().zip(want) {
            assert!((got - want).abs() < 1e-9 * load[0] * length, "{:?} vs {want:?}", sum.beams[0].forces.ends[0]);
        }
    }
}

/// A factor of 1 on one step is that step bit for bit, also beside terms of factor 0, and only
/// zeros give zero.
#[test]
fn factors_of_one_and_zero_are_exact() {
    let g = block();
    let (pull, twist) = (solve(&g.model, "Pull"), solve(&g.model, "Twist"));
    for terms in [vec![(&pull, 1.0)], vec![(&twist, 0.0), (&pull, 1.0)], vec![(&pull, 1.0), (&twist, 0.0)]] {
        assert_eq!(StaticResult { step: "Pull".into(), ..combine("Sum", &terms).unwrap() }, pull);
    }
    let none = combine("Sum", &[(&pull, 0.0), (&twist, -0.0)]).unwrap();
    for (field, values) in fields(&none) {
        assert!(values.iter().all(|v| v.to_bits() == 0), "{field}");
    }
    assert_eq!(none.nodes, pull.nodes);
}

/// Prescribed displacements are loads like the others: they add with their step's factor.
#[test]
fn prescribed_displacements_add_with_their_factor() {
    let build = |u: [f64; 2]| {
        let mut g = grid([4, 1, 1], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
        g.define(iso(1000.0, 0.3), None, incompatible(), Procedure::Static {});
        g.fixed("base", |q| near(q[0], 0.0));
        g.node_set("end", |q| near(q[0], 1.0));
        let values = [Some(u[0]), None, Some(u[1]), None, None, None];
        g.bc("move", BoundaryCondition::Displacement { target: Target::Set("end".into()), values });
        solve(&g.model, "Step")
    };
    let (a, b) = (build([1e-3, 0.0]), build([2e-4, -3e-3]));
    compare("prescribed", &combine("Sum", &[(&a, 2.0), (&b, -0.5)]).unwrap(), &build([2e-3 - 1e-4, 1.5e-3]), 1e-10);
}

/// Generalized plane strain: the bounding planes of a 2D slab are held at its reference point in
/// both steps, moved apart and turned in one and still in the other under a pressure. The sum is
/// the direct solution, the forces on the planes included, and the model accepts the steps.
#[test]
fn a_combination_is_the_direct_solution_in_generalized_plane_strain() {
    let mut m = Model::default();
    m.add_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), ..Material::default() }).unwrap();
    for (label, x, y) in [(1, 0.0, 0.0), (2, 1.0, 0.0), (3, 2.0, 0.0), (4, 0.0, 1.0), (5, 1.0, 1.0), (6, 2.0, 1.0)] {
        m.set_node(label, [x, y, 0.0]).unwrap();
    }
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 5, 4]).unwrap();
    m.set_element(2, ElementKind::Quad4, vec![2, 3, 6, 5]).unwrap();
    m.add_reference_point("RP", ReferencePoint { xyz: [0.7, 0.4, 0.0], label: 0 }).unwrap();
    m.add_set("all", Set { elements: vec![1, 2], edges: vec![ElementEdge { element: 1, edge: 3 }], ..Set::default() }).unwrap();
    m.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    let section = Section {
        set: "all".into(),
        material: "Mat".into(),
        kind: SectionKind::GeneralizedPlaneStrain { thickness: 0.5 },
        formulation: full(),
        reference_point: Some("RP".into()),
    };
    m.add_section("slab", section).unwrap();
    m.add_boundary_condition("left", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
    let (planes, pressure) = ([1e-3, 2e-4, -5e-4], 3.0);
    let [f, g] = [1.4, -0.6];
    for (step, planes, pressure) in [("Planes", planes, 0.0), ("Press", [0.0; 3], pressure), ("Direct", planes.map(|v| f * v), g * pressure)] {
        let (held, load) = (format!("held{step}"), format!("load{step}"));
        let values = [None, None, Some(planes[0]), Some(planes[1]), Some(planes[2]), None];
        m.add_boundary_condition(&held, BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values }).unwrap();
        m.add_load(&load, Load::Pressure { set: "all".into(), magnitude: pressure }).unwrap();
        let mut s = Step::new(step, Procedure::Static {});
        s.boundary_conditions = [held, "left".into()].into();
        s.loads = [load].into();
        m.add_step(s, None).unwrap();
    }
    let terms = [("Planes", f), ("Press", g)].map(|(step, factor)| Term { step: step.into(), factor });
    m.superposable(&Combination { terms: terms.to_vec(), note: String::new() }).unwrap();
    let parts = ["Planes", "Press"].map(|s| solve(&m, s));
    let direct = solve(&m, "Direct");
    let held = direct.reference_points[0].reaction;
    assert!(held[2..5].iter().all(|v| v.abs() > 0.0), "{held:?}");
    compare("generalized plane strain", &combine("Sum", &[(&parts[0], f), (&parts[1], g)]).unwrap(), &direct, 1e-10);
}

#[test]
fn results_that_do_not_add_are_refused() {
    let g = block();
    let (pull, twist) = (solve(&g.model, "Pull"), solve(&g.model, "Twist"));
    let refused = |terms: &[(&StaticResult, f64)], why: &str| {
        let e = combine("Sum", terms).unwrap_err().to_string();
        assert!(e.contains(why), "{e}");
    };
    refused(&[], "at least one step");
    refused(&[(&pull, f64::NAN)], "factor of step `Pull` is not finite");
    refused(&[(&pull, f64::MAX), (&twist, 1.0)], "beyond the range");
    let change = |f: &dyn Fn(&mut StaticResult)| {
        let mut r = twist.clone();
        f(&mut r);
        r
    };
    refused(&[(&pull, 1.0), (&change(&|r| r.nodes[0] = 0), 1.0)], "step `Twist` was solved on other nodes than step `Pull`");
    refused(&[(&pull, 1.0), (&change(&|r| r.elements[0].points[0].xyz[0] += 1e-9), 1.0)], "other elements");
    refused(&[(&pull, 1.0), (&change(&|r| drop(r.elements.pop())), 0.0)], "other elements");
    refused(&[(&pull, 1.0), (&change(&|r| r.reference_points[0].name = "Other".into()), 1.0)], "other reference points");
    refused(
        &[(&pull, 1.0), (&change(&|r| r.temperature = Some(vec![300.0])), 1.0)],
        "step `Twist` is not proportional to its loads (it has a thermal strain)",
    );
    refused(&[(&change(&|r| r.plastic_strain = vec![0.0]), 1.0)], "nonlinear");
}
