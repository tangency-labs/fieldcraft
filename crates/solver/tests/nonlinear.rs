//! Nonlinear static analysis against closed forms: uniaxial stretch of neo-Hookean and
//! St Venant–Kirchhoff blocks (3D, plane strain, axisymmetric), the nonlinear patch test, a
//! large rigid rotation, Newton's quadratic convergence, the linear limit, and what nonlinear
//! steps refuse or stop at. Run with `--nocapture` to see the residuals.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear, solve_nonlinear_chain, solve_nonlinear_from, solve_static};

fn nonlinear() -> Procedure {
    Procedure::NonlinearStatic(NonlinearStatic::default())
}

fn neo_hookean(g: &mut Grid, e: f64, nu: f64) {
    let m = Material { elastic: Some(iso(e, nu)), hyperelastic: Some(Hyperelastic::NeoHookean {}), ..Material::default() };
    g.model.replace_material("Mat", m).unwrap();
}

/// Prescribe every displacement component of each node where `f` holds from its position:
/// one set and one boundary condition per node.
fn prescribe(g: &mut Grid, f: impl Fn([f64; 3]) -> bool, u: impl Fn([f64; 3]) -> [f64; 3]) {
    for l in g.nodes_where(f) {
        let x = g.model.node(l).unwrap().xyz;
        let v = u(x);
        let name = format!("n{l}");
        g.model.add_set(&name, Set { nodes: vec![l], ..Set::default() }).unwrap();
        let values = [Some(v[0]), Some(v[1]), Some(v[2]), None, None, None];
        g.bc(&name, BoundaryCondition::Displacement { target: Target::Set(name.clone()), values });
    }
}

fn at(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

fn solve(g: &Grid) -> StaticResult {
    solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap()
}

/// The lateral stretch of a neo-Hookean bar stretched by λ in uniaxial stress (σ_yy = σ_zz = 0)
/// and its axial Cauchy stress, by bisection on σ_yy(l) = μ J^(−5/3) (l² − I₁/3) + κ (J − 1).
fn neo_hookean_uniaxial(mu: f64, kappa: f64, lam: f64) -> (f64, f64) {
    let stress = |l: f64| {
        let (j, i1) = (lam * l * l, lam * lam + 2.0 * l * l);
        let c = mu * j.powf(-5.0 / 3.0);
        (c * (lam * lam - i1 / 3.0) + kappa * (j - 1.0), c * (l * l - i1 / 3.0) + kappa * (j - 1.0))
    };
    let (mut lo, mut hi) = (0.1, 1.5);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if stress(mid).1 > 0.0 { hi = mid } else { lo = mid }
    }
    let l = 0.5 * (lo + hi);
    (l, stress(l).0)
}

/// A unit block stretched to twice its length (x), free laterally (symmetry planes), in each
/// element kind: the homogeneous closed form at every node, and the logarithmic strain ln 2.
#[test]
fn neo_hookean_block_in_uniaxial_stretch() {
    let (e, nu, lam) = (10.0, 0.3, 2.0);
    let (mu, kappa) = (e / (2.0 * (1.0 + nu)), e / (3.0 * (1.0 - 2.0 * nu)));
    let (l, sigma) = neo_hookean_uniaxial(mu, kappa, lam);
    for (kind, formulation, name) in variants() {
        let mut g = grid([2, 2, 2], kind, |x| x);
        g.define(iso(e, nu), None, formulation, nonlinear());
        neo_hookean(&mut g, e, nu);
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x1", |x| near(x[0], 1.0));
        g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] });
        let r = solve(&g);
        for (i, label) in r.nodes.iter().enumerate() {
            let x = g.model.node(*label).unwrap().xyz;
            let want = [(lam - 1.0) * x[0], (l - 1.0) * x[1], (l - 1.0) * x[2]];
            for k in 0..3 {
                assert!((r.displacement[i][k] - want[k]).abs() < 1e-8, "{name} node {label}: {:?} vs {want:?}", r.displacement[i]);
            }
        }
        for s in &r.stress {
            assert!((s[0] - sigma).abs() < 1e-8 * sigma && s[1].abs() < 1e-8 * sigma && s[3].abs() < 1e-8 * sigma, "{name}: {s:?} vs {sigma}");
        }
        let strain = r.elements[0].points[0].strain;
        assert!((strain[0] - lam.ln()).abs() < 1e-9 && (strain[1] - l.ln()).abs() < 1e-9, "{name}: {strain:?}");
        // The reactions on the pulled face balance the axial force σ times the deformed area l².
        let pulled: f64 = g.nodes_where(|x| near(x[0], 1.0)).iter().map(|n| r.reaction[at(&r, *n)][0]).sum();
        assert!((pulled - sigma * l * l).abs() < 1e-8 * sigma, "{name}: {pulled} vs {}", sigma * l * l);
        let h = r.nonlinear.as_ref().unwrap();
        assert!(h.increments.last().is_some_and(|i| i.converged && i.load_factor == 1.0), "{name}: {:?}", h.increments);
        assert_eq!(h.frames.first().map(|f| f.load_factor), Some(0.0));
        assert_eq!(h.frames.last().map(|f| f.load_factor), Some(1.0));
        eprintln!("{name}: {} increments, {} iterations", h.increments.len(), h.iterations);
    }
}

/// Incompatible-mode hex8 in large compression of a nearly incompressible neo-Hookean block,
/// free laterally (where enhanced strain elements develop spurious hourglass modes, Wriggers &
/// Reese 1996): at a stretch of 0.7 the homogeneous closed form at every node; at 0.5 the step
/// stops with an error naming an element that lost its hourglass stiffness, never a converged
/// state.
#[test]
fn incompatible_modes_in_large_compression_are_homogeneous_or_stop() {
    let (e, nu) = (10.0, 0.4995);
    let (mu, kappa) = (e / (2.0 * (1.0 + nu)), e / (3.0 * (1.0 - 2.0 * nu)));
    for lam in [0.7, 0.5] {
        let mut g = grid([2, 2, 2], ElementKind::Hex8, |x| x);
        g.define(iso(e, nu), None, incompatible(), nonlinear());
        neo_hookean(&mut g, e, nu);
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x1", |x| near(x[0], 1.0));
        g.bc("push", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] });
        let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default());
        if lam < 0.6 {
            let err = r.unwrap_err().to_string();
            assert!(err.contains("element") && err.contains("hourglass"), "{err}");
            continue;
        }
        let r = r.unwrap();
        let (l, _) = neo_hookean_uniaxial(mu, kappa, lam);
        for (i, label) in r.nodes.iter().enumerate() {
            let x = g.model.node(*label).unwrap().xyz;
            let want = [(lam - 1.0) * x[0], (l - 1.0) * x[1], (l - 1.0) * x[2]];
            for k in 0..3 {
                assert!((r.displacement[i][k] - want[k]).abs() < 1e-8, "node {label}: {:?} vs {want:?}", r.displacement[i]);
            }
        }
    }
}

/// St Venant–Kirchhoff in uniaxial stress: S₁₁ = E E₁₁ with E₁₁ = (λ² − 1)/2, lateral
/// E₂₂ = −ν E₁₁; the Cauchy stress σ = λ² S₁₁ / J.
#[test]
fn st_venant_kirchhoff_uniaxial_stretch() {
    let (e, nu, lam): (f64, f64, f64) = (1000.0, 0.25, 1.3);
    let e11 = 0.5 * (lam * lam - 1.0);
    let l = (1.0 - 2.0 * nu * e11).sqrt();
    let sigma = lam * lam * e * e11 / (lam * l * l);
    let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
    g.define(iso(e, nu), None, full(), nonlinear());
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] });
    let r = solve(&g);
    let corner = g.nodes_where(|x| near(x[0], 1.0) && near(x[1], 1.0) && near(x[2], 1.0))[0];
    assert!((r.displacement[at(&r, corner)][1] - (l - 1.0)).abs() < 1e-9, "{:?}", r.displacement[at(&r, corner)]);
    assert!(r.stress.iter().all(|s| (s[0] - sigma).abs() < 1e-8 * sigma), "{:?} vs {sigma}", r.stress[0]);
}

/// The nonlinear patch test: a distorted mesh whose boundary nodes follow a homogeneous finite
/// deformation x = F X (stretch, shear and rotation) reproduces it at the inner nodes and gives
/// the uniform stress of F, for every element kind.
#[test]
fn nonlinear_patch_test() {
    let f = [[1.3, 0.2, -0.1], [-0.15, 0.9, 0.25], [0.05, -0.2, 1.1]];
    let affine = |x: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| (0..3).map(|j| f[i][j] * x[j]).sum::<f64>() - x[i]) };
    let distort = |q: [f64; 3]| {
        let bump = (std::f64::consts::PI * q[0]).sin() * (std::f64::consts::PI * q[1]).sin() * (std::f64::consts::PI * q[2]).sin();
        [q[0] + 0.12 * bump, q[1] - 0.08 * bump, q[2] + 0.1 * bump]
    };
    let (e, nu) = (100.0, 0.3);
    let neo = fieldcraft_fem::constitutive::MaterialModel::from_model(&iso(e, nu), Some(&Hyperelastic::NeoHookean {})).unwrap();
    let tau = neo.response(&f, None, &[], &mut []).unwrap().stress;
    let j = fieldcraft_fem::dense::det3(&f);
    let hybrid = Formulation { hybrid: true, ..Formulation::default() };
    let mut cases: Vec<(ElementKind, Formulation, &str)> = variants();
    cases.extend([
        (ElementKind::Hex8, hybrid, "hex8 hybrid"),
        (ElementKind::Hex20, hybrid, "hex20 hybrid"),
        (ElementKind::Tet10, hybrid, "tet10 hybrid"),
    ]);
    for (kind, formulation, name) in cases {
        let mut g = grid([2, 2, 2], kind, distort);
        g.define(iso(e, nu), None, formulation, nonlinear());
        neo_hookean(&mut g, e, nu);
        let boundary = |q: [f64; 3]| q.iter().any(|c| near(*c, 0.0) || near(*c, 1.0));
        prescribe(&mut g, boundary, affine);
        let r = solve(&g);
        for (i, label) in r.nodes.iter().enumerate() {
            let want = affine(g.model.node(*label).unwrap().xyz);
            assert!((0..3).all(|k| (r.displacement[i][k] - want[k]).abs() < 1e-9), "{name} node {label}: {:?} vs {want:?}", r.displacement[i]);
        }
        for el in &r.elements {
            for p in &el.points {
                assert!((0..6).all(|k| (p.stress[k] - tau[k] / j).abs() < 1e-8 * e), "{name}: {:?} vs {:?}", p.stress, tau.map(|t| t / j));
            }
        }
    }
}

/// A block turned rigidly by 90° about an inclined axis, its boundary prescribed: no strain, no
/// stress, no reaction, whatever the path (objectivity of the formulation).
#[test]
fn rigid_rotation_strains_and_stresses_nothing() {
    let axis = [1.0 / 3f64.sqrt(); 3];
    let k = fieldcraft_fem::rotation::skew(&axis);
    let k2 = fieldcraft_fem::rotation::mul(&k, &k);
    let rot: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 } + k[i][j] + k2[i][j]));
    for (kind, formulation, name) in
        [(ElementKind::Hex20, full(), "hex20"), (ElementKind::Tet10, full(), "tet10"), (ElementKind::Hex8, full(), "hex8")]
    {
        let mut g = grid([2, 2, 2], kind, |x| x);
        g.define(iso(1000.0, 0.3), None, formulation, nonlinear());
        neo_hookean(&mut g, 1000.0, 0.3);
        let boundary = |q: [f64; 3]| q.iter().any(|c| near(*c, 0.0) || near(*c, 1.0));
        prescribe(&mut g, boundary, |x| std::array::from_fn(|i| (0..3).map(|j| rot[i][j] * x[j]).sum::<f64>() - x[i]));
        let r = solve(&g);
        let worst = r.elements.iter().flat_map(|e| &e.points).flat_map(|p| p.stress.iter().chain(&p.strain)).fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(worst < 1e-10 * 1000.0, "{name}: largest stress or strain {worst:e}");
        assert!(r.reaction.iter().flatten().all(|v| v.abs() < 1e-9), "{name}");
    }
}

/// Plane strain and axisymmetric 2D elements reproduce the closed forms: a plane strain block
/// stretched in x (σ_yy = 0, λ_z = 1) and a solid cylinder stretched along its axis (the 3D
/// uniaxial case).
#[test]
fn plane_strain_and_axisymmetric_stretch() {
    let (e, nu, lam) = (10.0, 0.3, 1.6);
    let (mu, kappa) = (e / (2.0 * (1.0 + nu)), e / (3.0 * (1.0 - 2.0 * nu)));
    // Plane strain: σ_yy(l) = μ J^(−5/3) (l² − I₁/3) + κ (J − 1) = 0 with J = λ l, I₁ = λ² + l² + 1.
    let syy = |l: f64| {
        let (j, i1) = (lam * l, lam * lam + l * l + 1.0);
        mu * j.powf(-5.0 / 3.0) * (l * l - i1 / 3.0) + kappa * (j - 1.0)
    };
    let (mut lo, mut hi) = (0.1, 1.5);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if syy(mid) > 0.0 { hi = mid } else { lo = mid }
    }
    let l_plane = 0.5 * (lo + hi);
    let (l_axi, sigma_axi) = neo_hookean_uniaxial(mu, kappa, lam);
    for (section, kind) in [
        (SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Quad8),
        (SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Tri3),
        (SectionKind::Axisymmetric { twist: false }, ElementKind::Quad8),
        (SectionKind::Axisymmetric { twist: false }, ElementKind::Quad4),
    ] {
        let mut m = Model::default();
        let n = 3usize;
        let label = |i: usize, j: usize| (1 + i + (2 * n + 1) * j) as u32;
        for j in 0..=2 * n {
            for i in 0..=2 * n {
                m.set_node(label(i, j), [i as f64 / (2 * n) as f64, j as f64 / (2 * n) as f64, 0.0]).unwrap();
            }
        }
        let mut next = 1;
        for cj in 0..n {
            for ci in 0..n {
                let (i, j) = (2 * ci, 2 * cj);
                let c = [label(i, j), label(i + 2, j), label(i + 2, j + 2), label(i, j + 2)];
                match kind {
                    ElementKind::Quad8 => {
                        let mid = [label(i + 1, j), label(i + 2, j + 1), label(i + 1, j + 2), label(i, j + 1)];
                        m.set_element(next, kind, c.into_iter().chain(mid).collect()).unwrap();
                        next += 1;
                    }
                    ElementKind::Quad4 => {
                        m.set_element(next, kind, c.to_vec()).unwrap();
                        next += 1;
                    }
                    _ => {
                        m.set_element(next, kind, vec![c[0], c[1], c[2]]).unwrap();
                        m.set_element(next + 1, kind, vec![c[0], c[2], c[3]]).unwrap();
                        next += 2;
                    }
                }
            }
        }
        let all: Vec<u32> = m.elements().keys().copied().collect();
        m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
        let mat = Material { elastic: Some(iso(e, nu)), hyperelastic: Some(Hyperelastic::NeoHookean {}), ..Material::default() };
        m.add_material("Mat", mat).unwrap();
        m.add_section(
            "s",
            Section { set: "all".into(), material: "Mat".into(), kind: section, formulation: Formulation::default(), reference_point: None },
        )
        .unwrap();
        let axisymmetric = matches!(section, SectionKind::Axisymmetric { .. });
        // Stretch along x (plane strain) or along the axis y (axisymmetric).
        let (pulled, axis) = if axisymmetric { (1, 1) } else { (0, 0) };
        let on = |k: usize, v: f64| -> Vec<u32> { m.nodes().iter().filter(|(_, n)| near(n.xyz[k], v)).map(|(l, _)| *l).collect() };
        let (low, high, side) = (on(pulled, 0.0), on(pulled, 1.0), on(1 - pulled, 0.0));
        m.add_set("low", Set { nodes: low, ..Set::default() }).unwrap();
        m.add_set("high", Set { nodes: high, ..Set::default() }).unwrap();
        m.add_set("side", Set { nodes: side, ..Set::default() }).unwrap();
        let hold = |k: usize, v: Option<f64>| {
            let mut values = [None; 6];
            values[k] = v;
            values
        };
        m.add_boundary_condition("low", BoundaryCondition::Displacement { target: Target::Set("low".into()), values: hold(axis, Some(0.0)) })
            .unwrap();
        m.add_boundary_condition("high", BoundaryCondition::Displacement { target: Target::Set("high".into()), values: hold(axis, Some(lam - 1.0)) })
            .unwrap();
        m.add_boundary_condition("side", BoundaryCondition::Displacement { target: Target::Set("side".into()), values: hold(1 - axis, Some(0.0)) })
            .unwrap();
        let mut step = Step::new("Step", nonlinear());
        step.boundary_conditions = ["low", "high", "side"].iter().map(|s| s.to_string()).collect();
        m.add_step(step, None).unwrap();
        let r = solve_nonlinear(&m, None, &Limits::default()).unwrap();
        let lateral = if axisymmetric { l_axi } else { l_plane };
        for (i, label) in r.nodes.iter().enumerate() {
            let x = m.node(*label).unwrap().xyz;
            let want = [(lateral - 1.0) * x[1 - pulled], (lam - 1.0) * x[pulled]];
            let (got_axial, got_lateral) = (r.displacement[i][pulled], r.displacement[i][1 - pulled]);
            assert!(
                (got_axial - want[1]).abs() < 1e-8 && (got_lateral - want[0]).abs() < 1e-8,
                "{section:?} {kind:?} node {label}: {:?}",
                r.displacement[i]
            );
        }
        if axisymmetric {
            assert!(r.stress.iter().all(|s| (s[1] - sigma_axi).abs() < 1e-7 * sigma_axi && s[0].abs() < 1e-7 * sigma_axi), "{:?}", r.stress[0]);
        }
    }
}

/// Newton converges quadratically near the solution: in the last iterations of each increment
/// the residual falls at least like the square of the previous one.
#[test]
fn newton_converges_quadratically() {
    let mut g = grid([8, 1, 2], ElementKind::Hex20, |q| [10.0 * q[0], q[1], q[2]]);
    let mut step = NonlinearStatic { initial_increment: 0.5, line_search: false, ..NonlinearStatic::default() };
    step.tolerances.force = 1e-12;
    step.tolerances.displacement = 1e-12;
    step.tolerances.energy = 1e-20;
    g.define(iso(1000.0, 0.0), None, full(), Procedure::NonlinearStatic(step));
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("tip", |q| near(q[0], 1.0));
    // P L² / (E I) = 1: a tip rotation of about 0.46 rad.
    let p = 1000.0 * (2.0f64.powi(3) / 12.0) / 100.0;
    g.load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -p], distribution: Distribution::Total });
    let r = solve(&g);
    let h = r.nonlinear.unwrap();
    // The order of convergence ln(r₂/r₁) / ln(r₁/r₀) over successive residuals in the
    // asymptotic range (below 10⁻³, above round-off): 2 for Newton with the consistent tangent.
    let mut best = 0.0f64;
    for inc in h.increments.iter().filter(|i| i.converged) {
        let res: Vec<f64> = inc.iterations.iter().map(|i| i.force).collect();
        let orders: Vec<f64> = res.windows(3).filter(|w| w[0] < 1e-3 && w[2] > 1e-15).map(|w| (w[2] / w[1]).ln() / (w[1] / w[0]).ln()).collect();
        eprintln!("increment {} (λ = {}): residuals {res:?}, orders {orders:?}", inc.number, inc.load_factor);
        best = orders.iter().fold(best, |m, o| m.max(*o));
    }
    assert!(best > 1.8, "no quadratic convergence (best order {best})");
}

/// Without nonlinear geometry, and with a small load with it, the step is the linear solution:
/// a hex20 cantilever, and the incompatible-mode hex8 cantilever of the oracle case
/// cantilever-hex8-incompatible (whose enhanced modes must reduce to the linear element's).
#[test]
fn small_loads_and_small_kinematics_give_the_linear_solution() {
    let cases =
        [(ElementKind::Hex20, full(), [6, 1, 2], 6.0, 0.3, "hex20"), (ElementKind::Hex8, incompatible(), [20, 2, 2], 10.0, 0.0, "hex8 incompatible")];
    for (kind, formulation, n, length, nu, name) in cases {
        let build = |procedure: Procedure, scale: f64| {
            let mut g = grid(n, kind, |q| [length * q[0], q[1], q[2]]);
            g.define(iso(1000.0, nu), None, formulation, procedure);
            g.fixed("root", |q| near(q[0], 0.0));
            g.face_set("tip", |q| near(q[0], 1.0));
            g.load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -scale], distribution: Distribution::Total });
            g.face_set("top", |q| near(q[2], 1.0));
            g.load("press", Load::Pressure { set: "top".into(), magnitude: 0.1 * scale });
            g
        };
        let linear = solve_static(&build(Procedure::Static {}, 1e-3).model, None, &Limits::default()).unwrap();
        let small = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
        let r = solve(&build(Procedure::NonlinearStatic(small), 1e-3));
        let tip = linear.displacement.iter().fold(0.0f64, |m, u| m.max(u[2].abs()));
        for (a, b) in r.displacement.iter().zip(&linear.displacement) {
            assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-9 * tip), "{name}: {a:?} vs {b:?}");
        }
        let r = solve(&build(nonlinear(), 1e-3));
        for (a, b) in r.displacement.iter().zip(&linear.displacement) {
            assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-3 * tip), "{name}: geometric effects of order u/L: {a:?} vs {b:?}");
        }
    }
}

/// Loads with their own load paths: a force held after the first half of the step while a
/// pressure waits for it and then grows. Small kinematics and a linear material, so every frame
/// is the linear solution of that frame's loads; the paths' points end increments. Load paths
/// of follower pressures are refused by name.
#[test]
fn loads_follow_their_own_load_paths() {
    let build = |push: f64, press: f64, paths: bool| {
        let mut g = grid([6, 1, 2], ElementKind::Hex20, |q| [6.0 * q[0], q[1], q[2]]);
        let step = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.2, max_increment: 0.2, ..NonlinearStatic::default() };
        g.define(iso(1000.0, 0.3), None, full(), if paths { Procedure::NonlinearStatic(step.clone()) } else { Procedure::Static {} });
        g.fixed("root", |q| near(q[0], 0.0));
        g.face_set("tip", |q| near(q[0], 1.0));
        g.load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -push], distribution: Distribution::Total });
        g.face_set("top", |q| near(q[2], 1.0));
        g.load("press", Load::Pressure { set: "top".into(), magnitude: press });
        if paths {
            let mut s = g.model.step("Step").unwrap().clone();
            let load_paths = [("push", vec![[0.0, 0.0], [0.5, 1.0], [1.0, 1.0]]), ("press", vec![[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]])];
            s.procedure =
                Procedure::NonlinearStatic(NonlinearStatic { load_paths: load_paths.into_iter().map(|(n, p)| (n.to_string(), p)).collect(), ..step });
            g.model.replace_step(s).unwrap();
        }
        g
    };
    // The linear solutions of each load alone (a tiny other one), superposed per frame.
    let linear = |push: f64, press: f64| solve_static(&build(push, press, false).model, None, &Limits::default()).unwrap().displacement;
    let (push, press) = (linear(1e-3, 1e-12), linear(1e-12, 1e-4));
    let r = solve(&build(1e-3, 1e-4, true));
    let h = r.nonlinear.as_ref().unwrap();
    let factors: Vec<f64> = h.frames.iter().map(|f| f.load_factor).collect();
    assert!(factors.iter().any(|f| (f - 0.5).abs() < 1e-12), "an increment ends at the paths' turn: {factors:?}");
    let scale = push.iter().chain(&press).fold(0.0f64, |m, u| m.max(u[2].abs()));
    for frame in &h.frames {
        let t = frame.load_factor;
        let (a, b) = ((2.0 * t).min(1.0), (2.0 * t - 1.0).max(0.0));
        for ((u, p), q) in frame.displacement.iter().zip(&push).zip(&press) {
            assert!((0..3).all(|k| (u[k] - a * p[k] - b * q[k]).abs() < 1e-6 * scale), "at {t}: {u:?} vs {a} {p:?} + {b} {q:?}");
        }
    }
    // A follower pressure (nonlinear geometry) takes no path of its own.
    let mut g = build(1e-3, 1e-4, true);
    let mut s = g.model.step("Step").unwrap().clone();
    if let Procedure::NonlinearStatic(n) = &mut s.procedure {
        n.nonlinear_geometry = true;
    }
    g.model.replace_step(s).unwrap();
    let err = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("follower pressure") && err.contains("`press`"), "{err}");
}

/// Hostile and impossible input: the step's controls are refused when defined; an element
/// that inverts makes the step cut back and stop at the minimum increment with the element
/// named; the caps stop a step; unsupported elements and loads are refused by name.
#[test]
fn nonlinear_steps_fail_cleanly() {
    let base = || {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |q| q);
        let step = NonlinearStatic { min_increment: 1e-3, ..NonlinearStatic::default() };
        g.define(iso(100.0, 0.3), None, full(), Procedure::NonlinearStatic(step));
        neo_hookean(&mut g, 100.0, 0.3);
        g.fixed("root", |q| near(q[0], 0.0));
        g
    };
    // Squash the bar through itself: past −100 % every element inverts.
    let mut g = base();
    g.node_set("x1", |q| near(q[0], 1.0));
    g.bc("crush", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(-1.5), Some(0.0), Some(0.0), None, None, None] });
    let err = solve_nonlinear(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("stopped at load factor") && err.contains("element"), "{err}");
    // A tight cap on the Newton iterations.
    let err = solve_nonlinear(&g.model, None, &Limits { max_newton_iterations: 3, ..Limits::default() }).unwrap_err().to_string();
    assert!(err.contains("Newton iterations"), "{err}");
    // The increment cap.
    let mut capped = base();
    capped.node_set("x1", |q| near(q[0], 1.0));
    capped.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(0.5), None, None, None, None, None] });
    let mut step = capped.model.step("Step").unwrap().clone();
    step.set_procedure(Procedure::NonlinearStatic(NonlinearStatic {
        initial_increment: 0.01,
        max_increment: 0.01,
        min_increment: 0.01,
        max_increments: 3,
        ..NonlinearStatic::default()
    }));
    capped.model.replace_step(step).unwrap();
    let err = solve_nonlinear(&capped.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("increments reached the step's cap"), "{err}");
    // Hostile controls never reach the solver.
    let d = NonlinearStatic::default();
    for bad in [
        NonlinearStatic { initial_increment: f64::NAN, ..d.clone() },
        NonlinearStatic { initial_increment: 0.0, ..d.clone() },
        NonlinearStatic { max_iterations: u32::MAX, ..d.clone() },
        NonlinearStatic { max_increments: 0, ..d.clone() },
        NonlinearStatic { tolerances: Tolerances { force: -1.0, ..Tolerances::default() }, ..d.clone() },
    ] {
        let mut step = capped.model.step("Step").unwrap().clone();
        step.set_procedure(Procedure::NonlinearStatic(bad.clone()));
        assert!(capped.model.replace_step(step).is_err(), "{bad:?}");
    }
    // Refused by name: a hybrid St Venant–Kirchhoff element, centrifugal loads.
    let mut hy = grid([2, 1, 1], ElementKind::Hex8, |q| q);
    hy.define(iso(100.0, 0.3), None, Formulation { hybrid: true, ..Formulation::default() }, nonlinear());
    hy.fixed("root", |q| near(q[0], 0.0));
    hy.face_set("end", |q| near(q[0], 1.0));
    hy.load("p", Load::Pressure { set: "end".into(), magnitude: 1.0 });
    let err = solve_nonlinear(&hy.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("hybrid elements of a St Venant–Kirchhoff material"), "{err}");
    hy.load("spin", Load::Centrifugal { angular_velocity: 10.0, point: [0.0; 3], axis: [0.0, 0.0, 1.0], set: None });
    neo_hookean(&mut hy, 100.0, 0.3);
    let mut m = hy.model.material("Mat").unwrap().clone();
    m.density = Some(1.0);
    hy.model.replace_material("Mat", m).unwrap();
    let err = solve_nonlinear(&hy.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("centrifugal loads"), "{err}");
    // A model that can move freely: the first tangent is singular, named like the linear solver.
    let mut free = grid([2, 1, 1], ElementKind::Hex8, |q| q);
    free.define(iso(100.0, 0.3), None, full(), nonlinear());
    free.face_set("end", |q| near(q[0], 1.0));
    free.load("p", Load::Pressure { set: "end".into(), magnitude: 1.0 });
    let err = solve_nonlinear(&free.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("singular at node"), "{err}");
    // A linear static step is not a nonlinear one.
    let mut lin = grid([1, 1, 1], ElementKind::Hex8, |q| q);
    lin.define(iso(100.0, 0.3), None, full(), Procedure::Static {});
    assert!(solve_nonlinear(&lin.model, None, &Limits::default()).is_err());
}

/// The same model gives the same numbers bit for bit, whatever the thread count.
#[test]
fn nonlinear_results_are_deterministic() {
    let mut g = grid([3, 1, 1], ElementKind::Tet10, |q| [4.0 * q[0], q[1], q[2]]);
    g.define(iso(100.0, 0.3), None, full(), nonlinear());
    neo_hookean(&mut g, 100.0, 0.3);
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("top", |q| near(q[2], 1.0));
    g.load("press", Load::Pressure { set: "top".into(), magnitude: 0.2 });
    let a = fieldcraft_parallel::with_threads(1, || solve(&g));
    for threads in [2, 7] {
        assert_eq!(fieldcraft_parallel::with_threads(threads, || solve(&g)), a, "{threads} threads");
    }
}

/// The principal Cauchy stresses of a decoupled energy at principal stretches `l`:
/// σᵢ = (λᵢ/J) ∂W/∂λᵢ by central differences of W = W̄(Ī₁, Ī₂) + κ/2 (J − 1)² itself (independent of
/// the solver's stress and tangent).
fn principal_stress(energy: &dyn Fn(f64, f64) -> f64, kappa: f64, l: [f64; 3]) -> [f64; 3] {
    let w = |l: [f64; 3]| {
        let j = l[0] * l[1] * l[2];
        let b: Vec<f64> = l.iter().map(|x| x * x * j.powf(-2.0 / 3.0)).collect();
        let i1 = b[0] + b[1] + b[2];
        let i2 = b[0] * b[1] + b[1] * b[2] + b[2] * b[0];
        energy(i1, i2) + 0.5 * kappa * (j - 1.0) * (j - 1.0)
    };
    let j = l[0] * l[1] * l[2];
    std::array::from_fn(|i| {
        let h = 1e-6 * l[i];
        let (mut p, mut m) = (l, l);
        p[i] += h;
        m[i] -= h;
        l[i] / j * (w(p) - w(m)) / (2.0 * h)
    })
}

/// The isochoric energies as their authors write them: C₁₀ (Ī₁ − 3) + C₀₁ (Ī₂ − 3) + C₂₀ (Ī₁ − 3)² +
/// C₃₀ (Ī₁ − 3)³ (Mooney–Rivlin, Yeoh), −(μ J_m/2) ln(1 − (Ī₁ − 3)/J_m) (Gent 1996), and
/// μ₀ (½ (Ī₁ − 3) + (Ī₁² − 9)/(20λ_m²) + 11 (Ī₁³ − 27)/(1050λ_m⁴) + 19 (Ī₁⁴ − 81)/(7000λ_m⁶) +
/// 519 (Ī₁⁵ − 243)/(673750λ_m⁸)) (Arruda & Boyce 1993), μ₀ from the elastic μ.
fn isochoric_energy(option: Hyperelastic, mu: f64) -> Box<dyn Fn(f64, f64) -> f64> {
    match option {
        Hyperelastic::Gent { limit } => Box::new(move |i1, _| -0.5 * mu * limit * (1.0 - (i1 - 3.0) / limit).ln()),
        Hyperelastic::ArrudaBoyce { locking_stretch } => {
            let s = locking_stretch.powi(-2);
            let mu0 = mu / (1.0 + 3.0 / 5.0 * s + 99.0 / 175.0 * s * s + 513.0 / 875.0 * s.powi(3) + 42039.0 / 67375.0 * s.powi(4));
            Box::new(move |i1, _| {
                mu0 * (0.5 * (i1 - 3.0)
                    + s / 20.0 * (i1.powi(2) - 9.0)
                    + 11.0 * s.powi(2) / 1050.0 * (i1.powi(3) - 27.0)
                    + 19.0 * s.powi(3) / 7000.0 * (i1.powi(4) - 81.0)
                    + 519.0 * s.powi(4) / 673_750.0 * (i1.powi(5) - 243.0))
            })
        }
        _ => {
            let c = option.constants(mu);
            Box::new(move |i1, i2| {
                let x = i1 - 3.0;
                c[0] * x + c[1] * (i2 - 3.0) + c[2] * x * x + c[3] * x * x * x
            })
        }
    }
}

/// Mooney–Rivlin, Yeoh, Gent and Arruda–Boyce blocks in the homogeneous modes of rubber testing (L. R. G. Treloar,
/// *The Physics of Rubber Elasticity*, 3rd ed., Oxford 1975, ch. 10): uniaxial and equibiaxial
/// tension and pure shear, against the closed form of the compressible decoupled energy (the
/// free stretches found by bisection so the free faces carry no stress).
#[test]
fn hyperelastic_models_in_the_homogeneous_modes() {
    let (e, nu) = (3.0, 0.49);
    let (mu, kappa) = (e / (2.0 * (1.0 + nu)), e / (3.0 * (1.0 - 2.0 * nu)));
    let hybrid = Formulation { hybrid: true, ..Formulation::default() };
    let (c01, c20, c30) = (0.2, -0.02, 0.004);
    let (gent, eight_chain) = (Hyperelastic::Gent { limit: 4.0 }, Hyperelastic::ArrudaBoyce { locking_stretch: 1.8 });
    for option in [Hyperelastic::MooneyRivlin { c01 }, Hyperelastic::Yeoh { c20, c30 }, gent, eight_chain] {
        let energy = isochoric_energy(option, mu);
        for (mode, lam) in [("uniaxial", 2.0), ("equibiaxial", 1.5), ("pure shear", 2.0)] {
            // The stretches with the free one(s) l from σ_free(l) = 0.
            let stretches = |l: f64| match mode {
                "uniaxial" => [lam, l, l],
                "equibiaxial" => [lam, lam, l],
                _ => [lam, 1.0, l],
            };
            let (mut lo, mut hi) = (0.05, 1.5);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if principal_stress(&energy, kappa, stretches(mid))[2] > 0.0 { hi = mid } else { lo = mid }
            }
            let want = principal_stress(&energy, kappa, stretches(0.5 * (lo + hi)));
            let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
            g.define(iso(e, nu), None, hybrid, nonlinear());
            g.model.replace_material("Mat", Material { elastic: Some(iso(e, nu)), hyperelastic: Some(option), ..Material::default() }).unwrap();
            g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
            g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
            g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
            g.node_set("x1", |x| near(x[0], 1.0));
            g.bc(
                "pull",
                BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] },
            );
            g.node_set("y1", |x| near(x[1], 1.0));
            let y = match mode {
                "equibiaxial" => Some(lam - 1.0),
                "pure shear" => Some(0.0),
                _ => None,
            };
            if let Some(v) = y {
                g.bc("y1", BoundaryCondition::Displacement { target: Target::Set("y1".into()), values: [None, Some(v), None, None, None, None] });
            }
            let r = solve(&g);
            for s in &r.stress {
                for k in 0..3 {
                    assert!((s[k] - want[k]).abs() < 1e-7 * want[0], "{} {mode}: {s:?} vs {want:?}", option.name());
                }
            }
            eprintln!("{} {mode} λ = {lam}: σ = {:.6?} (closed form {want:.6?})", option.name(), &r.stress[0][..3]);
        }
    }
}

/// The Mullins effect (Ogden & Roxburgh 1999) in uniaxial tension: a block stretched and let back carries
/// η = 1 − erf((W_m − W̄)/m)/r of its isochoric stress beside the pressure that keeps its sides free, one stretched
/// past where it has been the stress of a first loading.
#[test]
fn stretched_rubber_is_softer_until_it_is_stretched_further() {
    let (e, nu) = (3.0, 0.49);
    let (mu, kappa) = (e / (2.0 * (1.0 + nu)), e / (3.0 * (1.0 - 2.0 * nu)));
    let (ratio, m) = (1.5, 0.4);
    let hybrid = Formulation { hybrid: true, ..Formulation::default() };
    for option in [Hyperelastic::NeoHookean {}, Hyperelastic::Yeoh { c20: -0.02, c30: 0.004 }] {
        let energy = isochoric_energy(option, mu);
        let stored = |[a, _, l]: [f64; 3]| {
            let (j, c) = (a * l * l, [a * a, l * l, l * l]);
            let (i1, i2) = (c[0] + 2.0 * c[1], 2.0 * c[0] * c[1] + c[1] * c[1]);
            energy(i1 * j.powf(-2.0 / 3.0), i2 * j.powf(-4.0 / 3.0))
        };
        // The state at a stretch, from the largest energy before.
        let state = |lam: f64, most: f64| {
            let stress = |l: f64| {
                let s = [lam, l, l];
                let below = most - stored(s);
                let eta = if below > 0.0 { 1.0 - libm::erf(below / m) / ratio } else { 1.0 };
                principal_stress(&energy, 0.0, s).map(|t| eta * t + kappa * (lam * l * l - 1.0))
            };
            let (mut lo, mut hi) = (0.05, 1.5);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if stress(mid)[2] > 0.0 { hi = mid } else { lo = mid }
            }
            let l = 0.5 * (lo + hi);
            (stress(l)[0], stored([lam, l, l]))
        };
        let (first, most) = state(2.0, 0.0);
        let (back, _) = state(1.5, most);
        assert!(back < 0.8 * state(1.5, 0.0).0, "it is softer");
        for (path, want) in [(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.5]], back), (vec![[0.0, 0.0], [0.3, 0.8], [0.6, 0.3], [1.0, 1.0]], first)] {
            let settings = NonlinearStatic { initial_increment: 0.05, max_increment: 0.1, load_path: Some(path), ..NonlinearStatic::default() };
            let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
            g.define(iso(e, nu), None, hybrid, Procedure::NonlinearStatic(settings));
            let softening = Some(StressSoftening { ratio, energy: m });
            let rubber = Material { elastic: Some(iso(e, nu)), hyperelastic: Some(option), stress_softening: softening, ..Material::default() };
            g.model.replace_material("Mat", rubber).unwrap();
            g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
            g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
            g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
            g.node_set("x1", |x| near(x[0], 1.0));
            g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(1.0), None, None, None, None, None] });
            let r = solve(&g);
            for s in &r.stress {
                assert!((s[0] - want).abs() < 1e-7 * first && s[1].abs() < 1e-7 * first, "{}: {s:?} vs {want}", option.name());
            }
        }
    }
}

/// Nearly incompressible hybrid blocks (ν = 0.4999) stretched to λ = 2 by a prescribed
/// displacement: the first states of an increment strain the boundary elements alone, so their
/// mixed tangents are indefinite; Newton goes on with the LDLᵀ factor and converges to the
/// compressible neo-Hookean closed form.
#[test]
fn nearly_incompressible_hybrids_under_prescribed_displacement() {
    let (e, nu, lam) = (3.0, 0.4999, 2.0);
    let (mu, kappa) = (e / (2.0 * (1.0 + nu)), e / (3.0 * (1.0 - 2.0 * nu)));
    let (l, sigma) = neo_hookean_uniaxial(mu, kappa, lam);
    let mut indefinite = 0;
    for (kind, n) in [(ElementKind::Hex8, 3), (ElementKind::Hex20, 2), (ElementKind::Tet10, 2)] {
        let mut g = grid([n, n, n], kind, |x| x);
        g.define(iso(e, nu), None, Formulation { hybrid: true, ..Formulation::default() }, nonlinear());
        neo_hookean(&mut g, e, nu);
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x1", |x| near(x[0], 1.0));
        g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] });
        let r = solve(&g);
        let corner = g.nodes_where(|x| near(x[0], 1.0) && near(x[1], 1.0) && near(x[2], 1.0))[0];
        assert!((r.displacement[at(&r, corner)][1] - (l - 1.0)).abs() < 1e-7, "{kind:?}: {:?}", r.displacement[at(&r, corner)]);
        for s in &r.stress {
            assert!((s[0] - sigma).abs() < 1e-5 * sigma, "{kind:?}: {s:?} vs {sigma}");
        }
        let h = r.nonlinear.as_ref().unwrap();
        indefinite += h.increments.iter().flat_map(|i| &i.iterations).filter(|i| i.negative_pivots > 0).count();
    }
    assert!(indefinite > 0, "the LDLᵀ path was exercised");
}

/// Every frame keeps its reactions: a linear elastic unit block (small displacements) in a
/// nonlinear step, pulled along x by a prescribed travel δ, carries F = E λ δ on the pulled face
/// at each load factor λ (force ∝ travel), and under a force P on that face the fixed face reacts
/// with −λ P at every frame.
#[test]
fn frames_keep_their_reactions() {
    let (e, nu, delta, force) = (1000.0, 0.3, 0.01, 5.0);
    let procedure = || {
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: 0.2,
            max_increment: 0.2,
            ..NonlinearStatic::default()
        })
    };
    let block = |g: &mut Grid| {
        g.define(iso(e, nu), None, full(), procedure());
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x1", |x| near(x[0], 1.0));
    };
    let sum = |r: &StaticResult, f: &fieldcraft_solver::nonlinear::Frame, nodes: &[u32]| -> [f64; 3] {
        nodes.iter().map(|n| f.reaction_at(at(r, *n))).fold([0.0; 3], |a, v| std::array::from_fn(|k| a[k] + v[k]))
    };
    // Displacement control.
    let mut g = grid([2, 2, 2], ElementKind::Hex8, |x| x);
    block(&mut g);
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(delta), None, None, None, None, None] });
    let r = solve(&g);
    let (pulled, fixed) = (g.nodes_where(|x| near(x[0], 1.0)), g.nodes_where(|x| near(x[0], 0.0)));
    let frames = &r.nonlinear.as_ref().unwrap().frames;
    assert!(frames.len() >= 6, "{} frames", frames.len());
    for f in frames {
        let (p, q) = (sum(&r, f, &pulled), sum(&r, f, &fixed));
        let want = e * f.load_factor * delta;
        assert!((p[0] - want).abs() < 1e-8 * e * delta && (p[0] + q[0]).abs() < 1e-8 * e * delta, "λ {}: {p:?} {q:?} vs {want}", f.load_factor);
        // The travel of the pulled face follows the load factor.
        assert!(pulled.iter().all(|n| (f.displacement[at(&r, *n)][0] - f.load_factor * delta).abs() < 1e-12));
    }
    let last = frames.last().unwrap();
    assert!((sum(&r, last, &pulled)[0] - pulled.iter().map(|n| r.reaction[at(&r, *n)][0]).sum::<f64>()).abs() < 1e-9);
    // Load control.
    let mut g = grid([2, 2, 2], ElementKind::Hex8, |x| x);
    block(&mut g);
    g.load("push", Load::Force { target: Target::Set("x1".into()), vector: [force, 0.0, 0.0], distribution: Distribution::Total });
    let r = solve(&g);
    let fixed = g.nodes_where(|x| near(x[0], 0.0));
    for f in &r.nonlinear.as_ref().unwrap().frames {
        let q = sum(&r, f, &fixed);
        assert!((q[0] + f.load_factor * force).abs() < 1e-8 * force, "λ {}: {q:?}", f.load_factor);
    }
}

/// A neo-Hookean cantilever 0.2 × 0.02 × 0.02 (SI) clamped at its root and loaded through a
/// reference point kinematically coupled to its tip face: a transverse force and a torque on the
/// point. Its numbers are those of the same part with lengths times `a` and stresses times `b`
/// (forces times b a², moments times b a³): a = 1000, b = 10⁻⁶ is the part in mm-t-s-N-MPa, a =
/// 1000, b = 1 the part a thousand times larger in SI.
fn coupled_cantilever(a: f64, b: f64, tolerances: Tolerances) -> Grid {
    coupled_cantilever_in(a, b, NonlinearStatic { initial_increment: 0.5, tolerances, ..NonlinearStatic::default() })
}

/// [`coupled_cantilever`] in the nonlinear static step `step`.
fn coupled_cantilever_in(a: f64, b: f64, step: NonlinearStatic) -> Grid {
    let (length, side) = (0.2 * a, 0.02 * a);
    let mut g = grid([4, 1, 1], ElementKind::Hex20, |q| [length * q[0], side * q[1], side * q[2]]);
    g.define(iso(1e7 * b, 0.3), None, full(), Procedure::NonlinearStatic(step));
    neo_hookean(&mut g, 1e7 * b, 0.3);
    g.fixed("root", |q| near(q[0], 0.0));
    g.couple("Tip", [length, 0.5 * side, 0.5 * side], CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |q| near(q[0], 1.0));
    let tip = || Target::ReferencePoint("Tip".into());
    g.load("shear", Load::Force { target: tip(), vector: [0.0, 0.0, -b * a * a], distribution: Distribution::default() });
    g.load("twist", Load::Moment { target: tip(), vector: [0.05 * b * a * a * a, 0.0, 0.0], distribution: Distribution::default() });
    g
}

/// The convergence tests measure forces against a force scale and moments against a moment
/// scale (the force scale times the model's size, or the largest moment), translations and
/// rotations each against their own reference: a model with a coupled reference point takes the
/// same increments and iterations, with the same convergence measures, whether its numbers are in
/// SI, in mm-t-s-N-MPa, or those of the part a thousand times larger. The point's rotations are
/// the same and its translations scale with the part.
#[test]
fn coupled_reference_point_converges_the_same_in_any_units_and_at_any_size() {
    let solve_at = |a: f64, b: f64| {
        let r = solve(&coupled_cantilever(a, b, Tolerances::default()));
        let point = r.reference_points[0].displacement;
        (r.nonlinear.unwrap(), point)
    };
    let (si, si_point) = solve_at(1.0, 1.0);
    assert!(si_point[3] > 0.05 && si_point[2] < -0.005, "a twist and a deflection large enough to iterate: {si_point:?}");
    for (a, b, name) in
        [(1e3, 1e-6, "mm-t-s-N-MPa"), (1e3, 1.0, "the part a thousand times larger"), (1e-3, 1e3, "the part a thousand times smaller")]
    {
        let (h, point) = solve_at(a, b);
        let counts = |h: &fieldcraft_solver::nonlinear::History| h.increments.iter().map(|i| i.iterations.len()).collect::<Vec<_>>();
        eprintln!("{name}: iterations per increment {:?} (SI {:?})", counts(&h), counts(&si));
        assert_eq!(counts(&h), counts(&si), "{name}");
        for (x, y) in h.increments.iter().zip(&si.increments) {
            assert_eq!(x.load_factor, y.load_factor, "{name}");
            for (p, q) in x.iterations.iter().zip(&y.iterations) {
                // Equal but for round-off (the scaled numbers are not exact in binary): the
                // measures fall to round-off in the last iteration, so compare above it.
                for (u, v) in [(p.force, q.force), (p.displacement, q.displacement)] {
                    assert!((u - v).abs() <= 1e-6 * u.abs().max(v.abs()) + 1e-12, "{name}: {p:?} vs {q:?}");
                }
            }
        }
        // Translations scale with the part, rotations do not.
        let size = si_point.iter().take(3).fold(0.0f64, |m, v| m.max(v.abs()));
        for k in 0..6 {
            let (value, reference) = if k < 3 { (point[k] / a, size) } else { (point[k], si_point[3].abs()) };
            assert!((value - si_point[k]).abs() <= 1e-9 * reference, "{name}: {point:?} vs {si_point:?}");
        }
    }
}

/// Tight tolerances, where the last iterations reach round-off: the cantilever's moment residual
/// (round-off of order ε times its forces times its size) is measured against the moment scale.
/// Measured against the force scale, as when every degree of freedom shared one norm, it grew
/// with the part's size in model units: the part in SI a thousand times larger, or ten times
/// larger in mm-t-s-N-MPa (2 m, 2000 in its numbers), missed the round-off rule and took one more
/// Newton iteration than the part in SI.
#[test]
fn tight_tolerances_take_the_same_iterations_at_any_size() {
    let tight = Tolerances { force: 1e-8, displacement: 1e-8, energy: 1e-16 };
    let counts = |a: f64, b: f64| {
        let r = solve(&coupled_cantilever(a, b, tight));
        r.nonlinear.unwrap().increments.iter().map(|i| i.iterations.len()).collect::<Vec<_>>()
    };
    let si = counts(1.0, 1.0);
    for (a, b, name) in [(1e3, 1.0, "SI, a thousand times larger"), (1e3, 1e-6, "mm-t-s-N-MPa"), (1e4, 1e-6, "mm-t-s-N-MPa, ten times larger")] {
        let these = counts(a, b);
        eprintln!("{name}: iterations per increment {these:?} (SI {si:?})");
        assert_eq!(these, si, "{name}");
    }
}

/// The arc length weighs the reference point's rotations by the model's size squared, so an
/// arc-length step on the coupled cantilever (cylindrical and spherical arcs) takes the same
/// increments along the same load-factor path whether its numbers are in SI, in mm-t-s-N-MPa, or
/// those of the part a thousand times larger or smaller.
#[test]
fn arc_length_on_a_coupled_reference_point_follows_the_same_path_in_any_units_and_at_any_size() {
    for constraint in [ArcConstraint::Cylindrical, ArcConstraint::Spherical] {
        let path = |a: f64, b: f64| {
            let arc = ArcLength { constraint, max_load_factor: 1.0, displacement_limit: None };
            let step = NonlinearStatic { arc_length: Some(arc), initial_increment: 0.2, ..NonlinearStatic::default() };
            let h = solve(&coupled_cantilever_in(a, b, step)).nonlinear.unwrap();
            h.increments.iter().map(|i| (i.converged, i.iterations.len(), i.load_factor)).collect::<Vec<_>>()
        };
        let si = path(1.0, 1.0);
        assert!(si.len() > 3 && si.last().is_some_and(|i| i.2 >= 1.0), "{constraint:?}: {si:?}");
        eprintln!("{constraint:?} SI: {si:?}");
        let scaled: Vec<_> =
            [(1e3, 1e-6, "mm-t-s-N-MPa"), (1e3, 1.0, "the part a thousand times larger"), (1e-3, 1e3, "the part a thousand times smaller")]
                .into_iter()
                .map(|(a, b, name)| {
                    let these = path(a, b);
                    eprintln!("{constraint:?} {name}: {these:?}");
                    (name, these)
                })
                .collect();
        for (name, these) in scaled {
            assert_eq!(these.len(), si.len(), "{constraint:?} {name}: {these:?} vs {si:?}");
            for (x, y) in these.iter().zip(&si) {
                assert_eq!((x.0, x.1), (y.0, y.1), "{constraint:?} {name}: {these:?} vs {si:?}");
                assert!((x.2 - y.2).abs() <= 1e-6 * y.2.abs(), "{constraint:?} {name}: {these:?} vs {si:?}");
            }
        }
    }
}

/// A lightly loaded elastic plane-strain strip (strain about 1e-7) converges in every increment of a nonlinear step and gives the linear answer: its second increment starts from an extrapolation that already solved it, which once left the energy criterion only round-off to measure.
#[test]
fn a_nearly_linear_elastic_step_converges_past_its_first_increment() {
    // quad8, 2 × 2 over [0, 2] × [0, 1], plane strain 2 thick, x = 0 held, a total force 0.04 along X on x = 2.
    let mut m = Model::default();
    let (nx, ny) = (2usize, 2usize);
    let label = |i: usize, j: usize| (1 + i + (2 * nx + 1) * j) as u32;
    for j in 0..=2 * ny {
        for i in 0..=2 * nx {
            m.set_node(label(i, j), [2.0 * i as f64 / (2 * nx) as f64, j as f64 / (2 * ny) as f64, 0.0]).unwrap();
        }
    }
    let mut next = 1;
    for cj in 0..ny {
        for ci in 0..nx {
            let (i, j) = (2 * ci, 2 * cj);
            let corners = [label(i, j), label(i + 2, j), label(i + 2, j + 2), label(i, j + 2)];
            let mids = [label(i + 1, j), label(i + 2, j + 1), label(i + 1, j + 2), label(i, j + 1)];
            m.set_element(next, ElementKind::Quad8, corners.into_iter().chain(mids).collect()).unwrap();
            next += 1;
        }
    }
    let all: Vec<u32> = m.elements().keys().copied().collect();
    m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(iso(2e5, 0.3)), ..Material::default() }).unwrap();
    let section = Section {
        set: "all".into(),
        material: "Mat".into(),
        kind: SectionKind::PlaneStrain { thickness: 2.0 },
        formulation: Formulation::default(),
        reference_point: None,
    };
    m.add_section("s", section).unwrap();
    let on = |x: f64| -> Vec<u32> { m.nodes().iter().filter(|(_, n)| near(n.xyz[0], x)).map(|(l, _)| *l).collect() };
    let (root, tip) = (on(0.0), on(2.0));
    m.add_set("root", Set { nodes: root, ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: tip.clone(), ..Set::default() }).unwrap();
    m.add_boundary_condition("root", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("pull", Load::Force { target: Target::Set("tip".into()), vector: [0.04, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let step = |name: &str, procedure: Procedure| {
        let mut s = Step::new(name, procedure);
        s.boundary_conditions.insert("root".into());
        s.loads.insert("pull".into());
        s
    };
    m.add_step(step("Linear", Procedure::Static {}), None).unwrap();
    m.add_step(step("Step", nonlinear()), None).unwrap();

    let linear = solve_static(&m, Some("Linear"), &Limits::default()).unwrap();
    let r = solve_nonlinear(&m, Some("Step"), &Limits::default()).unwrap();
    let history = r.nonlinear.as_ref().unwrap();
    assert!(history.increments.iter().all(|i| i.converged), "{:?}", history.increments.iter().map(|i| &i.cutback).collect::<Vec<_>>());
    let largest = linear.displacement.iter().map(|u| u[0].abs()).fold(0.0, f64::max);
    for l in tip {
        let (a, b) = (r.displacement[at(&r, l)][0], linear.displacement[at(&linear, l)][0]);
        assert!((a - b).abs() <= 1e-5 * largest, "node {l}: {a} vs {b}");
    }
}

/// Continued nonlinear static steps carry active dead loads, follower pressures, and temperatures
/// from the end of the predecessor step, add new loads ramped from zero, and remove inactive ones.
#[test]
fn continued_nonlinear_steps_hold_add_and_remove_loads_and_followers() {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [2.0 * p[0], p[1], p[2]]);
    let settings = NonlinearStatic { initial_increment: 0.25, max_increment: 0.25, ..NonlinearStatic::default() };
    g.define(iso(1000.0, 0.3), None, full(), Procedure::NonlinearStatic(settings.clone()));
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("tip", |p| near(p[0], 1.0));
    g.face_set("top", |x| near(x[2], 1.0));
    g.model
        .add_load("preload", Load::Force { target: Target::Set("tip".into()), vector: [50.0, 0.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    g.model.add_load("press", Load::Pressure { set: "top".into(), magnitude: 20.0 }).unwrap();
    g.model
        .add_load("service", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 30.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    g.model.set_load_active("Step", "preload", true).unwrap();
    g.model.set_load_active("Step", "press", true).unwrap();

    // Step 2 continues from Step: keeps `preload` (50 N), drops `press`, adds `service` (30 N).
    let mut s2 = Step::new("Service", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Step".into()), ..settings }));
    for bc in ["x0", "y0", "z0"] {
        s2.boundary_conditions.insert(bc.into());
    }
    s2.loads.insert("preload".into());
    s2.loads.insert("service".into());
    g.model.add_step(s2, None).unwrap();

    // Compare against a single hyperelastic neo-Hookean step with the exact same final loads
    // (elastic path-independent equilibrium at final load state must match).
    let neo = Material { elastic: Some(iso(1000.0, 0.3)), hyperelastic: Some(Hyperelastic::NeoHookean {}), ..Material::default() };
    g.model.replace_material("Mat", neo).unwrap();
    let r2 = solve_nonlinear(&g.model, Some("Service"), &Limits::default()).unwrap();

    let mut direct = g.model.clone();
    direct.remove_step("Service").unwrap();
    direct.set_load_active("Step", "press", false).unwrap();
    direct.set_load_active("Step", "service", true).unwrap();
    let r_direct = solve_nonlinear(&direct, Some("Step"), &Limits::default()).unwrap();

    for l in r2.nodes.iter() {
        let i = at(&r2, *l);
        let j = at(&r_direct, *l);
        for k in 0..3 {
            assert!((r2.displacement[i][k] - r_direct.displacement[j][k]).abs() < 1e-9, "node {l}: {:?}", r2.displacement[i]);
        }
    }
    assert!((r2.applied_total[0] - 50.0).abs() < 1e-8 && (r2.applied_total[1] - 30.0).abs() < 1e-8, "{:?}", r2.applied_total);
    // Start frame of Service begins at Step's end displacement (non-zero, with press active).
    let h2 = r2.nonlinear.as_ref().unwrap();
    let u0_mag: f64 = h2.frames[0].displacement.iter().flat_map(|d| d.iter()).map(|v| v.abs()).sum();
    assert!(u0_mag > 0.01, "Service must start deformed from Step");
}

/// Continued nonlinear static steps carry active temperatures from a heated predecessor, ramp
/// to a new temperature load, or ramp back down to the reference temperature when dropped.
#[test]
fn continued_nonlinear_steps_carry_and_ramp_temperatures() {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [2.0 * p[0], p[1], p[2]]);
    let settings = NonlinearStatic { initial_increment: 0.25, max_increment: 0.25, ..NonlinearStatic::default() };
    g.define(iso(1000.0, 0.3), None, full(), Procedure::NonlinearStatic(settings.clone()));
    let thermal = Thermal { expansion: Some(Directional::Isotropic(1e-3)), reference_temperature: 20.0, ..Thermal::default() };
    let neo =
        Material { elastic: Some(iso(1000.0, 0.3)), hyperelastic: Some(Hyperelastic::NeoHookean {}), thermal: Some(thermal), ..Material::default() };
    g.model.replace_material("Mat", neo).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("everything", |_| true);
    g.node_set("tip", |p| near(p[0], 1.0));
    g.model.add_load("heat1", Load::Temperature { target: Target::Set("everything".into()), value: 120.0 }).unwrap();
    g.model.add_load("heat2", Load::Temperature { target: Target::Set("everything".into()), value: 70.0 }).unwrap();
    g.model
        .add_load("preload", Load::Force { target: Target::Set("tip".into()), vector: [25.0, 0.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    g.model.set_load_active("Step", "heat1", true).unwrap();
    g.model.set_load_active("Step", "preload", true).unwrap();

    // Case A: Step 2 continues with `heat2` (70 °C) and keeps `preload`.
    let mut s2 = Step::new("Warm", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Step".into()), ..settings.clone() }));
    for bc in ["x0", "y0", "z0"] {
        s2.boundary_conditions.insert(bc.into());
    }
    s2.loads.insert("heat2".into());
    s2.loads.insert("preload".into());
    g.model.add_step(s2, None).unwrap();

    // Case B: Step 3 continues from Step without any temperature load -> ramps back to T_ref = 20 °C.
    let mut s3 = Step::new("Cool", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Step".into()), ..settings }));
    for bc in ["x0", "y0", "z0"] {
        s3.boundary_conditions.insert(bc.into());
    }
    s3.loads.insert("preload".into());
    g.model.add_step(s3, None).unwrap();

    let r1 = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let r_warm = solve_nonlinear(&g.model, Some("Warm"), &Limits::default()).unwrap();
    let r_cool = solve_nonlinear(&g.model, Some("Cool"), &Limits::default()).unwrap();

    assert_eq!(r_warm.nonlinear.as_ref().unwrap().frames[0].displacement, r1.displacement);
    assert_eq!(r_cool.nonlinear.as_ref().unwrap().frames[0].displacement, r1.displacement);

    let mut direct_warm = g.model.clone();
    direct_warm.remove_step("Warm").unwrap();
    direct_warm.remove_step("Cool").unwrap();
    direct_warm.set_load_active("Step", "heat1", false).unwrap();
    direct_warm.set_load_active("Step", "heat2", true).unwrap();
    let r_direct_warm = solve_nonlinear(&direct_warm, Some("Step"), &Limits::default()).unwrap();

    let mut direct_cool = g.model.clone();
    direct_cool.remove_step("Warm").unwrap();
    direct_cool.remove_step("Cool").unwrap();
    direct_cool.set_load_active("Step", "heat1", false).unwrap();
    let r_direct_cool = solve_nonlinear(&direct_cool, Some("Step"), &Limits::default()).unwrap();

    for l in r_warm.nodes.iter() {
        let i = at(&r_warm, *l);
        let j = at(&r_direct_warm, *l);
        let ic = at(&r_cool, *l);
        let jc = at(&r_direct_cool, *l);
        for k in 0..3 {
            assert!((r_warm.displacement[i][k] - r_direct_warm.displacement[j][k]).abs() < 1e-8, "warm node {l}: {:?}", r_warm.displacement[i]);
            assert!((r_cool.displacement[ic][k] - r_direct_cool.displacement[jc][k]).abs() < 1e-8, "cool node {l}: {:?}", r_cool.displacement[ic]);
        }
    }
}

/// Short or malformed vectors in `History.end_state` are refused cleanly in `solve_nonlinear_from`
/// rather than silently truncated in `evaluate_dead`.
#[test]
fn solve_nonlinear_from_rejects_short_end_state_vectors() {
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
    let settings = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.5, max_increment: 0.5, ..NonlinearStatic::default() };
    g.define(iso(1000.0, 0.3), None, full(), Procedure::NonlinearStatic(settings.clone()));
    let thermal = Thermal { expansion: Some(Directional::Isotropic(1e-3)), reference_temperature: 20.0, ..Thermal::default() };
    g.model.replace_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), thermal: Some(thermal), ..Material::default() }).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("tip", |p| near(p[0], 1.0));
    g.model.add_load("heat", Load::Temperature { target: Target::Set("tip".into()), value: 50.0 }).unwrap();
    g.model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    g.model.set_load_active("Step", "heat", true).unwrap();
    g.model.set_load_active("Step", "push", true).unwrap();

    let mut s2 = Step::new("Next", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Step".into()), ..settings }));
    for bc in ["x0", "y0", "z0"] {
        s2.boundary_conditions.insert(bc.into());
    }
    g.model.add_step(s2, None).unwrap();

    let r1 = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    for mutate in [
        (|es: &mut fieldcraft_solver::nonlinear::EndState| {
            es.u.pop().unwrap();
        }) as fn(&mut fieldcraft_solver::nonlinear::EndState),
        |es| {
            es.external.pop().unwrap();
        },
        |es| {
            es.dead_external.pop().unwrap();
        },
        |es| {
            es.internal.pop().unwrap();
        },
        |es| {
            es.committed.pop().unwrap();
        },
        |es| {
            if let Some((w, _)) = &mut es.temperatures {
                w.pop().unwrap();
            }
        },
        |es| {
            if let Some((_, o)) = &mut es.temperatures {
                o.pop().unwrap();
            }
        },
    ] {
        let mut bad = r1.clone();
        mutate(&mut bad.nonlinear.as_mut().unwrap().end_state);
        let err = solve_nonlinear_from(&g.model, Some("Next"), &Limits::default(), Some(&bad)).unwrap_err();
        assert!(matches!(err, Error::Invalid(_)), "expected Invalid, got {err:?}");
    }
}

/// Arc-length steps cannot continue from a predecessor step with active temperatures.
#[test]
fn arc_length_refuses_heated_predecessor() {
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
    let settings = NonlinearStatic { initial_increment: 0.5, max_increment: 0.5, ..NonlinearStatic::default() };
    g.define(iso(1000.0, 0.3), None, full(), Procedure::NonlinearStatic(settings.clone()));
    let thermal = Thermal { expansion: Some(Directional::Isotropic(1e-3)), reference_temperature: 20.0, ..Thermal::default() };
    g.model.replace_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), thermal: Some(thermal), ..Material::default() }).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("everything", |_| true);
    g.node_set("tip", |p| near(p[0], 1.0));
    g.model.add_load("heat", Load::Temperature { target: Target::Set("everything".into()), value: 80.0 }).unwrap();
    g.model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    g.model.set_load_active("Step", "heat", true).unwrap();

    let mut s2 = Step::new(
        "Arc",
        Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Step".into()), arc_length: Some(ArcLength::default()), ..settings }),
    );
    for bc in ["x0", "y0", "z0"] {
        s2.boundary_conditions.insert(bc.into());
    }
    s2.loads.insert("push".into());
    g.model.add_step(s2, None).unwrap();

    let err = solve_nonlinear(&g.model, Some("Arc"), &Limits::default()).unwrap_err();
    assert!(matches!(err, Error::NotSupported(ref m) if m.contains("temperatures") && m.contains("arc-length")), "{err:?}");
}

/// Solving a continued chain whose root step carries a buckling imperfection computes the
/// perturbed geometry once and solves every link on it.
#[test]
fn imperfect_chain_computes_buckling_once_and_continues() {
    let mut g = grid([4, 1, 1], ElementKind::Hex8, |p| [4.0 * p[0], p[1], p[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Buckle { modes: 1, shift: None });
    g.fixed("x0", |p| near(p[0], 0.0));
    g.node_set("tip", |p| near(p[0], 1.0));
    g.load("compress", Load::Force { target: Target::Set("tip".into()), vector: [-1.0, 0.0, 0.0], distribution: Distribution::Total });

    let mut s1 = Step::new(
        "Preload",
        Procedure::NonlinearStatic(NonlinearStatic {
            imperfection: Some(Imperfection { step: "Step".into(), mode: 1, scale: 1e-3 }),
            initial_increment: 0.5,
            max_increment: 0.5,
            ..NonlinearStatic::default()
        }),
    );
    s1.boundary_conditions.insert("x0".into());
    s1.loads.insert("compress".into());
    g.model.add_step(s1, None).unwrap();

    let mut s2 = Step::new(
        "Service",
        Procedure::NonlinearStatic(NonlinearStatic {
            continues_from: Some("Preload".into()),
            initial_increment: 0.5,
            max_increment: 0.5,
            ..NonlinearStatic::default()
        }),
    );
    s2.boundary_conditions.insert("x0".into());
    s2.loads.insert("compress".into());
    g.model.add_step(s2, None).unwrap();

    let results = solve_nonlinear_chain(&g.model, Some("Service"), &Limits::default(), None).unwrap();
    assert_eq!(results.len(), 2);
    assert!(results[0].warnings.iter().any(|w| w.contains("imperfect geometry")));
    assert_eq!(results[1].step, "Service");
    let direct = solve_nonlinear(&g.model, Some("Service"), &Limits::default()).unwrap();
    assert_eq!(results[1].displacement, direct.displacement);
}

/// Two hex8 elements along x, small strains, symmetric planes at x = 0, y = 0, z = 0 and a `tip`
/// face at x = 1 (2 long), the first step "Step" with the given load path.
fn small_bar(load_path: Option<Vec<[f64; 2]>>) -> Grid {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [2.0 * p[0], p[1], p[2]]);
    let settings = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.5, max_increment: 0.5, load_path, ..NonlinearStatic::default() };
    g.define(iso(1000.0, 0.3), None, full(), Procedure::NonlinearStatic(settings));
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("tip", |p| near(p[0], 1.0));
    g
}

/// Adds the step `name`, continuing from `from`, with the symmetry planes and the given loads and
/// boundary conditions.
fn continue_step(g: &mut Grid, name: &str, from: &str, settings: NonlinearStatic, loads: &[&str], bcs: &[&str]) {
    let mut s = Step::new(name, Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some(from.into()), ..settings }));
    for bc in ["x0", "y0", "z0"].into_iter().chain(bcs.iter().copied()) {
        s.boundary_conditions.insert(bc.into());
    }
    s.loads.extend(loads.iter().map(|l| l.to_string()));
    g.model.add_step(s, None).unwrap();
}

fn tip_x(g: &Grid, r: &StaticResult) -> f64 {
    r.displacement[at(r, g.nodes_where(|p| near(p[0], 1.0))[0])][0]
}

/// A load or prescribed displacement a continued step keeps goes on from the value the predecessor
/// reached to its own value (a predecessor that stopped at half does not hold the step at half),
/// as the manual says.
#[test]
fn a_kept_load_and_displacement_continue_from_the_achieved_value_to_their_own() {
    let half = || Some(vec![[0.0, 0.0], [1.0, 0.5]]);
    let settings = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.5, max_increment: 0.5, ..NonlinearStatic::default() };
    // A prescribed displacement of 0.02 reached to 0.01, kept by the next step.
    let mut g = small_bar(half());
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(0.02), None, None, None, None, None] });
    continue_step(&mut g, "Rest", "Step", settings.clone(), &[], &["pull"]);
    let r1 = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let r2 = solve_nonlinear_from(&g.model, Some("Rest"), &Limits::default(), Some(&r1)).unwrap();
    assert!((tip_x(&g, &r1) - 0.01).abs() < 1e-12, "{}", tip_x(&g, &r1));
    assert!((tip_x(&g, &r2) - 0.02).abs() < 1e-12, "{}", tip_x(&g, &r2));
    let first = &r2.nonlinear.as_ref().unwrap().frames[0];
    assert_eq!(first.displacement, r1.displacement, "the step starts where the predecessor ended");
    // The same for a force: the continued step ends at the single step's full load.
    let push = Load::Force { target: Target::Set("tip".into()), vector: [30.0, 0.0, 0.0], distribution: Distribution::Total };
    let mut g = small_bar(half());
    g.load("push", push.clone());
    continue_step(&mut g, "Rest", "Step", settings, &["push"], &[]);
    let r1 = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let r2 = solve_nonlinear_from(&g.model, Some("Rest"), &Limits::default(), Some(&r1)).unwrap();
    let mut whole = small_bar(None);
    whole.load("push", push);
    let direct = solve(&whole);
    assert!((tip_x(&g, &r2) - tip_x(&whole, &direct)).abs() <= 1e-9 * tip_x(&whole, &direct).abs(), "{} {}", tip_x(&g, &r2), tip_x(&whole, &direct));
    assert!((tip_x(&g, &r1) - 0.5 * tip_x(&whole, &direct)).abs() <= 1e-9 * tip_x(&whole, &direct).abs());
}

/// What a continued step removes fades with its load factor, so its load path cannot fall or
/// stop short (it would bring the removed preload back); a load that cycles takes its own path.
#[test]
fn a_continued_step_refuses_a_load_path_that_returns_what_it_removed() {
    let mut g = small_bar(None);
    g.load("preload", Load::Force { target: Target::Set("tip".into()), vector: [30.0, 0.0, 0.0], distribution: Distribution::Total });
    g.model
        .add_load("service", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 5.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let base = NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: 0.25,
        max_increment: 0.25,
        continues_from: Some("Step".into()),
        ..NonlinearStatic::default()
    };
    let mut service = Step::new(
        "Service",
        Procedure::NonlinearStatic(NonlinearStatic { load_path: Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]), ..base.clone() }),
    );
    service.loads.insert("service".into());
    let e = g.model.add_step(service, None).unwrap_err().to_string();
    assert!(e.contains("rises from 0 to 1"), "{e}");
    // The service load cycles on its own path while the preload is removed over the step.
    let mut own = Step::new(
        "Service",
        Procedure::NonlinearStatic(NonlinearStatic {
            load_paths: [("service".to_string(), vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]])].into(),
            ..base
        }),
    );
    own.loads.insert("service".into());
    for bc in ["x0", "y0", "z0"] {
        own.boundary_conditions.insert(bc.into());
    }
    g.model.add_step(own, None).unwrap();
    let r = solve_nonlinear(&g.model, Some("Service"), &Limits::default()).unwrap();
    assert!(r.applied_total[0].abs() < 1e-9, "the removed preload stays removed at the end: {:?}", r.applied_total);
}

/// A continued step ends on the ties and couplings of the model it solves, whatever the displacements
/// it starts from (a predecessor solved before a coupling changed does not leave its violation).
#[test]
fn a_continued_step_ends_on_the_couplings_of_its_own_model() {
    let mut g = small_bar(None);
    g.couple_faces("RP", [2.0, 0.5, 0.5], CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |x| near(x[0], 1.0));
    g.load("push", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [5.0, 0.0, 0.0], distribution: Distribution::Total });
    let settings = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.5, max_increment: 0.5, ..NonlinearStatic::default() };
    continue_step(&mut g, "Again", "Step", settings, &["push"], &[]);
    let mut r1 = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    // Break the rigid face of the predecessor's end state at one node (y of the first tip node).
    let node = at(&r1, g.nodes_where(|p| near(p[0], 1.0))[0]);
    let end = &mut r1.nonlinear.as_mut().unwrap().end_state;
    assert_eq!(end.u[3 * node..3 * node + 3], r1.displacement[node], "three degrees of freedom per node, in label order");
    end.u[3 * node + 1] += 1e-3;
    let r2 = solve_nonlinear_from(&g.model, Some("Again"), &Limits::default(), Some(&r1)).unwrap();
    let p = &r2.reference_points[0].displacement;
    let xr = [2.0, 0.5, 0.5];
    let mut worst = 0.0f64;
    for l in g.nodes_where(|x| near(x[0], 1.0)) {
        let x = g.model.node(l).unwrap().xyz;
        let rot = [
            p[4] * (x[2] - xr[2]) - p[5] * (x[1] - xr[1]),
            p[5] * (x[0] - xr[0]) - p[3] * (x[2] - xr[2]),
            p[3] * (x[1] - xr[1]) - p[4] * (x[0] - xr[0]),
        ];
        let u = r2.displacement[at(&r2, l)];
        worst = worst.max((0..3).map(|k| (u[k] - p[k] - rot[k]).abs()).fold(0.0, f64::max));
    }
    assert!(worst < 1e-9, "the face stays rigid: {worst}");
}

/// Frame zero of a continued step reports the predecessor's reactions, including those of a
/// support the step releases.
#[test]
fn frame_zero_keeps_the_reactions_of_a_support_the_step_releases() {
    let mut g = small_bar(None);
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(0.02), None, None, None, None, None] });
    g.model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [5.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let settings = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.5, max_increment: 0.5, ..NonlinearStatic::default() };
    continue_step(&mut g, "Free", "Step", settings, &["push"], &[]);
    let r1 = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let r2 = solve_nonlinear_from(&g.model, Some("Free"), &Limits::default(), Some(&r1)).unwrap();
    let want: Vec<(usize, [f64; 3])> = r1.reaction.iter().copied().enumerate().filter(|(_, f)| f.iter().any(|v| *v != 0.0)).collect();
    let tip = at(&r1, g.nodes_where(|p| near(p[0], 1.0))[0]);
    assert!(want.iter().any(|(i, f)| *i == tip && f[0] != 0.0), "the released support carried a reaction");
    assert_eq!(r2.nonlinear.as_ref().unwrap().frames[0].reaction, want);
}

/// A step that brings every node back to its reference temperature leaves no temperatures to
/// inherit, so an arc-length step may follow it.
#[test]
fn an_arc_length_step_follows_a_step_back_at_the_reference_temperature() {
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
    let settings = NonlinearStatic { initial_increment: 0.5, max_increment: 0.5, ..NonlinearStatic::default() };
    g.define(iso(1000.0, 0.3), None, full(), Procedure::NonlinearStatic(settings.clone()));
    let thermal = Thermal { expansion: Some(Directional::Isotropic(1e-3)), reference_temperature: 20.0, ..Thermal::default() };
    g.model.replace_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), thermal: Some(thermal), ..Material::default() }).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("everything", |_| true);
    g.node_set("tip", |p| near(p[0], 1.0));
    g.model.add_load("heat", Load::Temperature { target: Target::Set("everything".into()), value: 80.0 }).unwrap();
    g.model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    g.model.set_load_active("Step", "heat", true).unwrap();
    continue_step(&mut g, "Cool", "Step", settings.clone(), &[], &[]);
    let arc = NonlinearStatic { arc_length: Some(ArcLength::default()), ..settings };
    continue_step(&mut g, "Arc", "Cool", arc, &["push"], &[]);
    let chain = solve_nonlinear_chain(&g.model, Some("Arc"), &Limits::default(), None).unwrap();
    assert_eq!(chain.iter().map(|r| r.step.as_str()).collect::<Vec<_>>(), ["Step", "Cool", "Arc"]);
    let ends: Vec<bool> = chain.iter().map(|r| r.nonlinear.as_ref().unwrap().end_state.temperatures.is_some()).collect();
    assert_eq!(ends, [true, false, false], "heated, back at the reference, none to carry");
}

/// What is left of a released support's reaction when an arc-length step stops short is part of the
/// balance the result reports.
#[test]
fn a_stopped_step_balances_the_reaction_it_has_not_yet_released() {
    let mut g = small_bar(None);
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(0.02), None, None, None, None, None] });
    g.model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [5.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let arc = NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: 0.25,
        max_increment: 0.25,
        arc_length: Some(ArcLength { max_load_factor: 0.5, ..ArcLength::default() }),
        ..NonlinearStatic::default()
    };
    continue_step(&mut g, "Stop", "Step", arc, &["push"], &[]);
    let r = solve_nonlinear_chain(&g.model, Some("Stop"), &Limits::default(), None).unwrap().pop().unwrap();
    let h = r.nonlinear.as_ref().unwrap();
    assert!(h.frames.last().is_some_and(|f| (f.load_factor - 0.5).abs() < 1e-9), "the step stopped at half its load");
    assert!(!r.warnings.iter().any(|w| w.contains("differ")), "{:?}", r.warnings);
    // The released reaction was never part of the next step's loads.
    assert_eq!(h.end_state.dead_external.len(), h.end_state.u.len());
}
