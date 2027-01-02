//! Verification tests for 2D plane continuum elements (`Quad4` and `Tri3`, `PlaneStress` and
//! `PlaneStrain`) in explicit dynamics:
//! - rigid translation/rotation, zero-hourglass invariance, small-strain patch tests;
//! - finite-rotation 90° stress objectivity, Dienes simple shear (Jaumann and Green–Naghdi),
//!   J2 uniaxial plasticity with unloading, and Neo-Hookean hyperelasticity (with out-of-plane
//!   thickness stretch in plane stress);
//! - analytical 1D elastic plane-wave propagation (plane strain `c = sqrt((lambda + 2 mu) / rho)`
//!   and plane stress `c = sqrt(E / (rho (1 - nu^2)))` & rod speed at `nu = 0`), rigid-wall impact
//!   rebound at `2L/c`, and spatial + time-step convergence;
//! - unloaded & loaded energy and momentum balance checks;
//! - thickness scaling, planar edge pressure, gravity, body force, centrifugal, thermal,
//!   symmetry/frictionless BCs, mass scaling, mixed PlaneStress + PlaneStrain + Rod2, bit-identical
//!   determinism across thread counts, and explicit refusals for unsupported 2D features.

use fieldcraft_explicit::elements::{Motion, State, Workspace, internal_forces};
use fieldcraft_explicit::system::System;
use fieldcraft_explicit::{Error, ExplicitResult, Limits, solve_explicit};
use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_model::*;

const YOUNG: f64 = 1.0e4;
const POISSON: f64 = 0.25;
const DENSITY: f64 = 1.0;

fn plane_strain_wave_speed(young: f64, nu: f64, rho: f64) -> f64 {
    let lambda = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = young / (2.0 * (1.0 + nu));
    ((lambda + 2.0 * mu) / rho).sqrt()
}

fn plane_stress_constrained_wave_speed(young: f64, nu: f64, rho: f64) -> f64 {
    (young / (rho * (1.0 - nu * nu))).sqrt()
}

/// Build an `nx × ny` structured rectangular mesh over `[0, lx] × [0, ly]` of `Quad4` (1 per
/// cell) or `Tri3` (2 triangles per cell, alternating diagonals).
fn build_rect(nx: usize, ny: usize, lx: f64, ly: f64, kind: ElementKind) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize| (1 + i + (nx + 1) * j) as u32;
    for j in 0..=ny {
        for i in 0..=nx {
            m.set_node(label(i, j), [i as f64 * lx / nx as f64, j as f64 * ly / ny as f64, 0.0]).unwrap();
        }
    }
    let mut next = 1u32;
    for j in 0..ny {
        for i in 0..nx {
            let n00 = label(i, j);
            let n10 = label(i + 1, j);
            let n11 = label(i + 1, j + 1);
            let n01 = label(i, j + 1);
            match kind {
                ElementKind::Quad4 => {
                    m.set_element(next, ElementKind::Quad4, vec![n00, n10, n11, n01]).unwrap();
                    next += 1;
                }
                ElementKind::Tri3 => {
                    if (i + j) % 2 == 0 {
                        m.set_element(next, ElementKind::Tri3, vec![n00, n10, n11]).unwrap();
                        m.set_element(next + 1, ElementKind::Tri3, vec![n00, n11, n01]).unwrap();
                    } else {
                        m.set_element(next, ElementKind::Tri3, vec![n00, n10, n01]).unwrap();
                        m.set_element(next + 1, ElementKind::Tri3, vec![n10, n11, n01]).unwrap();
                    }
                    next += 2;
                }
                other => panic!("unexpected element kind: {other:?}"),
            }
        }
    }
    let all: Vec<u32> = m.elements().keys().copied().collect();
    m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    let all_nodes: Vec<u32> = m.nodes().keys().copied().collect();
    m.add_set("all_nodes", Set { nodes: all_nodes, ..Set::default() }).unwrap();
    let add_nodes = |m: &mut Model, name: &str, pred: &dyn Fn([f64; 3]) -> bool| {
        let nodes: Vec<u32> = m.nodes().iter().filter(|(_, n)| pred(n.xyz)).map(|(l, _)| *l).collect();
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    };
    let eps = 1.0e-11; // unit-factors: geometric node selection tolerance
    add_nodes(&mut m, "x0", &|x| x[0].abs() < eps);
    add_nodes(&mut m, "x1", &|x| (x[0] - lx).abs() < eps);
    add_nodes(&mut m, "y0", &|x| x[1].abs() < eps);
    add_nodes(&mut m, "y1", &|x| (x[1] - ly).abs() < eps);

    let mut x0_edges = Vec::new();
    let mut x1_edges = Vec::new();
    let mut y0_edges = Vec::new();
    let mut y1_edges = Vec::new();
    for (el, e) in m.elements() {
        for (edge_idx, local) in e.kind.edges().iter().enumerate() {
            let edge_id = edge_idx as u8 + 1;
            let on = |pred: &dyn Fn([f64; 3]) -> bool| local.iter().all(|k| pred(m.node(e.nodes[*k]).unwrap().xyz));
            if on(&|x| x[0].abs() < eps) {
                x0_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
            if on(&|x| (x[0] - lx).abs() < eps) {
                x1_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
            if on(&|x| x[1].abs() < eps) {
                y0_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
            if on(&|x| (x[1] - ly).abs() < eps) {
                y1_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
        }
    }
    m.add_set("x0_edges", Set { edges: x0_edges, ..Set::default() }).unwrap();
    m.add_set("x1_edges", Set { edges: x1_edges, ..Set::default() }).unwrap();
    m.add_set("y0_edges", Set { edges: y0_edges, ..Set::default() }).unwrap();
    m.add_set("y1_edges", Set { edges: y1_edges, ..Set::default() }).unwrap();
    m
}

fn plane_formulation(kind: ElementKind) -> Formulation {
    let integration = match kind {
        ElementKind::Quad4 => Integration::Reduced,
        ElementKind::Tri3 => Integration::Full,
        _ => Integration::default(),
    };
    Formulation { integration, ..Formulation::default() }
}

fn make_section(plane_stress: bool, thickness: f64, kind: ElementKind, set: &str, mat: &str) -> Section {
    let sec_kind = if plane_stress { SectionKind::PlaneStress { thickness } } else { SectionKind::PlaneStrain { thickness } };
    Section { set: set.into(), material: mat.into(), kind: sec_kind, formulation: plane_formulation(kind), reference_point: None }
}

fn add_active_disp_bc(m: &mut Model, step: &str, name: &str, set: &str, dof: usize, val: f64) {
    let mut values = [None; 6];
    values[dof] = Some(val);
    m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
    m.set_boundary_condition_active(step, name, true).unwrap();
}

fn solve_step(m: &Model) -> ExplicitResult {
    solve_explicit(m, Some("Dynamic"), &Limits::default()).unwrap()
}

fn dienes_analytical(rate: StressRate, gamma: f64) -> (f64, f64) {
    match rate {
        StressRate::Jaumann => (1.0 - libm::cos(gamma), libm::sin(gamma)),
        StressRate::GreenNaghdi => {
            let beta = libm::atan(0.5 * gamma);
            let lc = libm::log(libm::cos(beta));
            let s11 = 4.0 * (libm::cos(2.0 * beta) * lc + beta * libm::sin(2.0 * beta) - libm::sin(beta) * libm::sin(beta));
            let s12 = 2.0 * libm::cos(2.0 * beta) * (2.0 * beta - 2.0 * libm::tan(2.0 * beta) * lc - libm::tan(beta));
            (s11, s12)
        }
    }
}

struct Driver {
    sys: System,
    state: State,
    ws: Workspace,
    u: Vec<f64>,
    time: f64,
}

impl Driver {
    fn new(model: &Model) -> Driver {
        let resolved = model.resolve().unwrap();
        let step = model.step("Dynamic").unwrap();
        let Procedure::ExplicitDynamic(settings) = &step.procedure else { panic!() };
        let sys = System::new(model, &resolved, step, settings, &Limits::default()).unwrap();
        let (state, ws) = (State::new(&sys), Workspace::new(&sys));
        let u = vec![0.0; sys.dofs()];
        Driver { sys, state, ws, u, time: 0.0 }
    }

    fn go(&mut self, to: impl Fn([f64; 3]) -> [f64; 3], dt: f64) -> [f64; 6] {
        let mut du = vec![0.0; self.u.len()];
        for (i, x0) in self.sys.xyz.iter().enumerate() {
            let x = to(*x0);
            for k in 0..3 {
                du[3 * i + k] = x[k] - x0[k] - self.u[3 * i + k];
                self.u[3 * i + k] = x[k] - x0[k];
            }
        }
        self.time += dt;
        let v: Vec<f64> = du.iter().map(|d| d / dt).collect();
        let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        let m = Motion { u: &self.u, du: &du, v: &v, dt, time: self.time, bulk: &bulk };
        internal_forces(&self.sys, &m, &mut self.state, &mut self.ws).unwrap();
        self.state.elements[0].point.stress
    }
}

#[test]
fn rigid_motion_and_patch_test() {
    // 1a. Rigid body translation on unloaded Quad4 and Tri3 (PlaneStress & PlaneStrain):
    //     zero stress, zero hourglass energy, zero z-displacement, exact momentum & energy.
    for (kind, plane_stress, hg_kind) in [
        (ElementKind::Quad4, true, HourglassKind::Viscous),
        (ElementKind::Quad4, false, HourglassKind::Stiffness),
        (ElementKind::Tri3, true, HourglassKind::Viscous),
        (ElementKind::Tri3, false, HourglassKind::Viscous),
    ] {
        let mut m = build_rect(2, 2, 2.0, 2.0, kind);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_section("sec", make_section(plane_stress, 0.25, kind, "all", "Mat")).unwrap();

        let end = 0.02;
        let mut step = ExplicitDynamic::new(end);
        step.output_interval = Some(end / 4.0);
        step.history_interval = Some(end / 4.0);
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.hourglass = Hourglass { kind: hg_kind, coefficient: 0.1 };
        step.initial_velocities = vec![InitialVelocity { set: "all_nodes".into(), velocity: [2.0, -1.0, 0.0] }];
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let r = solve_step(&m);
        assert!(r.completed);
        let last = r.frames.last().unwrap();
        for s in &last.stress {
            for c in s {
                assert!(c.abs() < 1.0e-10, "rigid translation stress {c} for {kind:?} ps={plane_stress}");
            }
        }
        for u in &last.displacement {
            assert_eq!(u[2], 0.0);
        }
        assert!(r.energy.hourglass.abs() < 1.0e-14, "hourglass energy {}", r.energy.hourglass);
        assert!(r.energy.relative_error(r.initial_kinetic) < 1.0e-12); // unit-factors: relative tolerance

        let p0 = r.history.momentum[0];
        let p_end = *r.history.momentum.last().unwrap();
        for k in 0..3 {
            assert!((p_end[k] - p0[k]).abs() < 1.0e-10, "momentum drift k={k}: {p0:?} vs {p_end:?}");
        }
    }

    // 1b. Kinematic rigid rotation of an unstressed element through 90 deg keeps zero stress
    //     and zero hourglass force (both viscous and stiffness hourglass, checked every increment).
    for (kind, plane_stress, hg_kind) in [
        (ElementKind::Quad4, true, HourglassKind::Viscous),
        (ElementKind::Quad4, true, HourglassKind::Stiffness),
        (ElementKind::Tri3, false, HourglassKind::Viscous),
    ] {
        let mut m = build_rect(1, 1, 1.0, 1.0, kind);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_section("sec", make_section(plane_stress, 0.25, kind, "all", "Mat")).unwrap();
        let mut step = ExplicitDynamic::new(1.0);
        step.hourglass = Hourglass { kind: hg_kind, coefficient: 0.1 };
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        let mut drv = Driver::new(&m);
        let steps = 90usize;
        for k in 1..=steps {
            let th = std::f64::consts::FRAC_PI_2 * k as f64 / steps as f64;
            let (c, s) = (libm::cos(th), libm::sin(th));
            let stress = drv.go(|x| [c * x[0] - s * x[1], s * x[0] + c * x[1], 0.0], 1.0 / steps as f64);
            for sig in stress {
                assert!(sig.abs() < 1.0e-10, "spurious rigid-rotation stress {sig}");
            }
            for f in &drv.ws.hourglass_force {
                assert!(f.abs() < 1.0e-12, "spurious hourglass force {f} at step {k}"); // unit-factors: numerical zero
            }
        }
        for h in drv.state.elements[0].hourglass.iter().flatten() {
            assert!(h.abs() < 1.0e-12); // unit-factors: numerical zero
        }
    }

    // 1c. Hyperelastic Quad4 with stiffness hourglass rotates stored hourglass vectors cleanly on rigid rotation.
    {
        let mut m = build_rect(1, 1, 1.0, 1.0, ElementKind::Quad4);
        m.add_material(
            "Rubber",
            Material {
                elastic: Some(Elastic::Isotropic { young: 100.0, poisson: 0.4 }),
                density: Some(1.0),
                hyperelastic: Some(Hyperelastic::NeoHookean {}),
                ..Material::default()
            },
        )
        .unwrap();
        m.add_section("sec", make_section(true, 0.25, ElementKind::Quad4, "all", "Rubber")).unwrap();
        let mut step = ExplicitDynamic::new(1.0);
        step.hourglass = Hourglass { kind: HourglassKind::Stiffness, coefficient: 0.1 };
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        let mut drv = Driver::new(&m);
        // Apply pure X hourglass mode (+dx at nodes 0,2 and -dx at nodes 1,3), leaving mean strain 0.
        let hg = |x: [f64; 3]| -> [f64; 3] {
            let sgn = if (x[0] - 0.5) * (x[1] - 0.5) > 0.0 { 1.0 } else { -1.0 };
            [x[0] + 1.0e-3 * sgn, x[1], 0.0]
        };
        drv.go(hg, 0.01);
        let hx0 = drv.state.elements[0].hourglass[0][0];
        let hy0 = drv.state.elements[0].hourglass[0][1];
        assert!(hx0.abs() > 1.0e-3 && hy0.abs() < 1.0e-12, "expected X hourglass force, got ({hx0}, {hy0})");
        let steps = 90usize;
        for k in 1..=steps {
            let th = std::f64::consts::FRAC_PI_2 * k as f64 / steps as f64;
            let (c, s) = (libm::cos(th), libm::sin(th));
            drv.go(
                |x| {
                    let p = hg(x);
                    [c * p[0] - s * p[1], s * p[0] + c * p[1], 0.0]
                },
                0.01,
            );
        }
        let hx1 = drv.state.elements[0].hourglass[0][0];
        let hy1 = drv.state.elements[0].hourglass[0][1];
        assert!(hx1.abs() < 1.0e-2 * hx0.abs(), "X hourglass force should rotate away, got {hx1} vs {hx0}");
        assert!((hy1 - hx0).abs() < 1.0e-2 * hx0.abs(), "rotated Y hourglass force {hy1} vs {hx0}");
    }

    // 2. Exact one-step patch test with distorted interior node under affine displacements
    //    (linear `nonlinear_geometry: false` and updated Lagrangian `nonlinear_geometry: true`).
    for (kind, plane_stress, nonlinear) in
        [(ElementKind::Quad4, true, false), (ElementKind::Quad4, false, true), (ElementKind::Tri3, true, true), (ElementKind::Tri3, false, false)]
    {
        let mut m = Model::default();
        let coords = [
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [2.0, 0.0, 0.0]),
            (4, [0.0, 1.0, 0.0]),
            (5, [1.18, 0.87, 0.0]),
            (6, [2.0, 1.0, 0.0]),
            (7, [0.0, 2.0, 0.0]),
            (8, [1.0, 2.0, 0.0]),
            (9, [2.0, 2.0, 0.0]),
        ];
        for (l, xyz) in coords {
            m.set_node(l, xyz).unwrap();
        }
        let quads = [[1, 2, 5, 4], [2, 3, 6, 5], [4, 5, 8, 7], [5, 6, 9, 8]];
        let mut next = 1u32;
        for q in quads {
            if kind == ElementKind::Quad4 {
                m.set_element(next, ElementKind::Quad4, q.to_vec()).unwrap();
                next += 1;
            } else {
                m.set_element(next, ElementKind::Tri3, vec![q[0], q[1], q[2]]).unwrap();
                m.set_element(next + 1, ElementKind::Tri3, vec![q[0], q[2], q[3]]).unwrap();
                next += 2;
            }
        }
        let all: Vec<u32> = m.elements().keys().copied().collect();
        m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();

        let mat = Material { elastic: Some(Elastic::Isotropic { young: 1.0e5, poisson: 0.3 }), density: Some(1.0), ..Material::default() };
        m.add_material("Mat", mat).unwrap();
        m.add_section("sec", make_section(plane_stress, 0.5, kind, "all", "Mat")).unwrap();

        let eps_x = 1.0e-5;
        let eps_y = -0.3 * eps_x;
        let mut step = ExplicitDynamic::new(0.10);
        step.nonlinear_geometry = nonlinear;
        step.hourglass = Hourglass { kind: HourglassKind::Stiffness, coefficient: 0.05 };
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let mut drv = Driver::new(&m);
        drv.go(|x| [(1.0 + eps_x) * x[0], (1.0 + eps_y) * x[1], 0.0], 0.01);
        for f in &drv.ws.hourglass_force {
            assert!(f.abs() < 1.0e-12, "patch test spurious hourglass force {f}"); // unit-factors: numerical zero
        }
        let (exp_xx, exp_yy, exp_zz) = if plane_stress {
            (1.0e5 * eps_x, 0.0, 0.0)
        } else {
            let nu = 0.3;
            let lam = 1.0e5 * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
            let mu = 1.0e5 / (2.0 * (1.0 + nu));
            ((lam + 2.0 * mu) * eps_x + lam * eps_y, lam * eps_x + (lam + 2.0 * mu) * eps_y, lam * (eps_x + eps_y))
        };
        // eps_x = 1e-5 loses ~5 digits on O(1) coordinates; nonlinear midpoint adds O(eps) Hencky term.
        let geom_tol = if nonlinear { 1.0e-4 } else { 1.0e-10 };
        for es in &drv.state.elements {
            let s = es.point.stress;
            assert!((s[0] - exp_xx).abs() / exp_xx.abs() < geom_tol, "patch sxx={} expected={exp_xx}", s[0]);
            assert!((s[1] - exp_yy).abs() < geom_tol * exp_xx.abs(), "patch syy={} expected={exp_yy}", s[1]);
            assert!(s[3].abs() < geom_tol * exp_xx.abs(), "patch sxy={} expected=0", s[3]);
            if plane_stress {
                assert_eq!(s[2], 0.0);
            } else {
                assert!((s[2] - exp_zz).abs() < geom_tol * exp_xx.abs(), "patch szz={} expected={exp_zz}", s[2]);
            }
        }
    }
}

#[test]
fn finite_rotation_90_deg_objectivity() {
    for (kind, plane_stress, stress_rate) in [
        (ElementKind::Quad4, true, StressRate::Jaumann),
        (ElementKind::Quad4, false, StressRate::GreenNaghdi),
        (ElementKind::Tri3, true, StressRate::GreenNaghdi),
        (ElementKind::Tri3, false, StressRate::Jaumann),
    ] {
        let mut m = build_rect(1, 1, 1.0, 1.0, kind);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 100.0, poisson: 0.3 }), density: Some(1.0), ..Material::default() },
        )
        .unwrap();
        m.add_section("sec", make_section(plane_stress, 0.4, kind, "all", "Mat")).unwrap();

        let mut step = ExplicitDynamic::new(1.0);
        step.nonlinear_geometry = true;
        step.stress_rate = stress_rate;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let mut drv = Driver::new(&m);
        let s0 = [12.0, -4.0, if plane_stress { 0.0 } else { 0.3 * 8.0 }, 5.0, 0.0, 0.0];
        for es in &mut drv.state.elements {
            es.point.stress = s0;
        }
        let steps = 180usize;
        let dtheta = std::f64::consts::FRAC_PI_2 / steps as f64;
        let mut s_end = s0;
        for k in 1..=steps {
            let th = k as f64 * dtheta;
            let (c, s) = (libm::cos(th), libm::sin(th));
            s_end = drv.go(|x| [c * x[0] - s * x[1], s * x[0] + c * x[1], 0.0], 1.0 / steps as f64);
        }
        assert!((s_end[0] - s0[1]).abs() < 0.08, "sxx={}", s_end[0]);
        assert!((s_end[1] - s0[0]).abs() < 0.08, "syy={}", s_end[1]);
        assert!((s_end[3] + s0[3]).abs() < 0.08, "sxy={}", s_end[3]);
        if plane_stress {
            assert_eq!(s_end[2], 0.0);
        } else {
            assert!((s_end[2] - s0[2]).abs() < 1.0e-9);
        }
    }
}

#[test]
fn dienes_simple_shear_plane_stress_and_strain() {
    let young = 250.0;
    let nu = 0.25;
    let g_mod = young / (2.0 * (1.0 + nu));
    let gamma_max = 2.0;

    for (kind, plane_stress, rate) in [
        (ElementKind::Quad4, true, StressRate::Jaumann),
        (ElementKind::Quad4, false, StressRate::GreenNaghdi),
        (ElementKind::Tri3, true, StressRate::GreenNaghdi),
        (ElementKind::Tri3, false, StressRate::Jaumann),
    ] {
        let mut m = build_rect(1, 1, 1.0, 1.0, kind);
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density: Some(1.0), ..Material::default() })
            .unwrap();
        m.add_section("sec", make_section(plane_stress, 1.0, kind, "all", "Mat")).unwrap();
        let mut step = ExplicitDynamic::new(1.0);
        step.nonlinear_geometry = true;
        step.stress_rate = rate;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let mut drv = Driver::new(&m);
        let steps = 400usize;
        let mut s = [0.0; 6];
        for k in 1..=steps {
            let g = gamma_max * k as f64 / steps as f64;
            s = drv.go(|x| [x[0] + g * x[1], x[1], 0.0], 1.0 / steps as f64);
        }
        let (exp11, exp12) = dienes_analytical(rate, gamma_max);
        assert!((s[0] / g_mod - exp11).abs() < 0.015, "{kind:?} ps={plane_stress} {rate:?}: sxx/G={} vs {exp11}", s[0] / g_mod);
        assert!((s[1] / g_mod + exp11).abs() < 0.015, "{kind:?} ps={plane_stress} {rate:?}: syy/G={} vs {}", s[1] / g_mod, -exp11);
        assert!((s[3] / g_mod - exp12).abs() < 0.015, "{kind:?} ps={plane_stress} {rate:?}: sxy/G={} vs {exp12}", s[3] / g_mod);
        assert!(s[2].abs() < 1.0e-7, "simple shear sigma_zz={}", s[2]);
    }
}

#[test]
fn j2_uniaxial_plasticity_plane_stress_and_strain() {
    let (young, poisson, y0, h) = (200_000.0, 0.3, 250.0, 2000.0);
    for (kind, plane_stress) in [(ElementKind::Quad4, true), (ElementKind::Quad4, false), (ElementKind::Tri3, true)] {
        let mut m = build_rect(1, 1, 1.0, 1.0, kind);
        let plastic = Plastic::Bilinear { yield_stress: y0, hardening_modulus: h, hardening: Hardening::Isotropic };
        m.add_material(
            "Steel",
            Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(7.8e-9), plastic: Some(plastic), ..Material::default() },
        )
        .unwrap();
        let t0 = 0.5;
        m.add_section("sec", make_section(plane_stress, t0, kind, "all", "Steel")).unwrap();
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(1.0))), None).unwrap();

        let mut d = Driver::new(&m);
        let mut path: Vec<f64> = (1..=300).map(|k| 0.15 * k as f64 / 300.0).collect();
        path.extend((1..=100).map(|k| 0.15 - 0.004 * k as f64 / 100.0));
        let mut lateral = 0.0f64;
        let mut worst = 0.0f64;
        let mut peak = (0.0, 0.0, 0.0);
        let dt = 1.0e-6; // unit-factors: fixed explicit sub-increment in Driver
        for (step_idx, axial) in path.iter().enumerate() {
            let s = if plane_stress {
                // Secant iteration on lateral log strain so sigma_yy == 0 (uniaxial stress).
                let saved = (d.state.clone(), d.u.clone(), d.time);
                let mut trial = |lat: f64| -> [f64; 6] {
                    (d.state, d.u, d.time) = saved.clone();
                    let (a, l) = (libm::exp(*axial), libm::exp(lat));
                    d.go(|x| [a * x[0], l * x[1], 0.0], dt)
                };
                let (mut a, mut b) = (lateral, lateral - 1.0e-4);
                let (mut fa, mut fb) = (trial(a)[1], trial(b)[1]);
                for _ in 0..40 {
                    if fb.abs() < 1.0e-7 || fb == fa {
                        break;
                    }
                    let c = b - fb * (b - a) / (fb - fa);
                    (a, fa) = (b, fb);
                    b = c;
                    fb = trial(b)[1];
                }
                lateral = b;
                trial(b)
            } else {
                // Plane strain uniaxial stretch (eps_yy = 0, eps_zz = 0): purely monotonic strain.
                let a = libm::exp(*axial);
                d.go(|x| [a * x[0], x[1], 0.0], dt)
            };
            let p = d.state.elements[0].point.plastic_strain;
            if plane_stress {
                assert_eq!(s[2], 0.0);
                if step_idx < 300 {
                    let et = young * h / (young + h);
                    let exact = if *axial * young <= y0 { young * axial } else { y0 + et * (axial - y0 / young) };
                    worst = worst.max((s[0] - exact).abs() / exact);
                    peak = (*axial, s[0], p);
                } else {
                    let exact = peak.1 - young * (peak.0 - axial);
                    worst = worst.max((s[0] - exact).abs() / peak.1);
                    assert!((p - peak.2).abs() < 1.0e-12, "no plastic flow while unloading"); // unit-factors: relative tolerance
                }
            } else if step_idx < 300 {
                peak = (*axial, s[0], p);
            } else {
                assert!((p - peak.2).abs() < 1.0e-12, "no plastic flow while unloading in plane strain"); // unit-factors: relative tolerance
                assert!(s[2].abs() > 100.0, "plane strain retains sigma_zz");
            }
        }
        assert!(peak.2 > 0.09, "expected large plastic strain, got {}", peak.2);
        if plane_stress {
            assert!(worst < 2.0e-3, "{kind:?} J2 uniaxial error {worst}");
            assert!(d.state.elements[0].thickness < 0.94 * t0, "plane stress thickness thins under tension: {}", d.state.elements[0].thickness);
        }
    }
}

#[test]
fn hyperelastic_neo_hookean_plane_stress_and_strain() {
    let young = 100.0;
    let nu = 0.4;
    let elastic = Elastic::Isotropic { young, poisson: nu };
    let hyper = Hyperelastic::NeoHookean {};
    let mat_model = MaterialModel::from_model(&elastic, Some(&hyper)).unwrap();

    for (kind, plane_stress) in [(ElementKind::Quad4, false), (ElementKind::Quad4, true), (ElementKind::Tri3, false), (ElementKind::Tri3, true)] {
        let mut m = build_rect(2, 2, 1.0, 1.0, kind);
        m.add_material("Rubber", Material { elastic: Some(elastic), density: Some(1.0), hyperelastic: Some(hyper), ..Material::default() }).unwrap();
        m.add_section("sec", make_section(plane_stress, 0.5, kind, "all", "Rubber")).unwrap();

        let stretch = 1.25;
        let end = 25.0; // > 200 wave transits at c ~ 10 for quasi-static settling
        let mut step = ExplicitDynamic::new(end);
        step.output_interval = Some(end / 2.0);
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: 20.0, end_value: 1.0 }).unwrap();
        add_active_disp_bc(&mut m, "Dynamic", "x0", "x0", 0, 0.0);
        add_active_disp_bc(&mut m, "Dynamic", "y0", "y0", 1, 0.0);
        if !plane_stress {
            add_active_disp_bc(&mut m, "Dynamic", "y1", "y1", 1, 0.0);
        }
        add_active_disp_bc(&mut m, "Dynamic", "x1", "x1", 0, stretch - 1.0);
        m.set_boundary_condition_amplitude("x1", Some("ramp")).unwrap();

        let r = solve_step(&m);
        assert!(r.completed);
        let s = r.frames.last().unwrap().stress[0];
        if !plane_stress {
            let f = [[stretch, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            let resp = mat_model.response(&f, None, &[], &mut []).unwrap();
            let expected = resp.stress.map(|t| t / stretch);
            assert!((s[0] - expected[0]).abs() / expected[0].abs() < 0.02, "PStrain NH sxx={} exp={}", s[0], expected[0]);
            assert!((s[1] - expected[1]).abs() / expected[1].abs() < 0.02, "PStrain NH syy={} exp={}", s[1], expected[1]);
            assert!((s[2] - expected[2]).abs() / expected[2].abs() < 0.02, "PStrain NH szz={} exp={}", s[2], expected[2]);
        } else {
            // Solve exact uniaxial plane-stress lateral stretch `lam` where `tau_yy = tau_zz = 0` via MaterialModel::response.
            let (mut lo, mut hi) = (0.5f64, 1.0f64);
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                let f = [[stretch, 0.0, 0.0], [0.0, mid, 0.0], [0.0, 0.0, mid]];
                let resp = mat_model.response(&f, None, &[], &mut []).unwrap();
                if resp.stress[1] < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let lam = 0.5 * (lo + hi);
            let f = [[stretch, 0.0, 0.0], [0.0, lam, 0.0], [0.0, 0.0, lam]];
            let resp = mat_model.response(&f, None, &[], &mut []).unwrap();
            let expected_sxx = resp.stress[0] / (stretch * lam * lam);
            assert!((s[0] - expected_sxx).abs() / expected_sxx.abs() < 0.02, "PStress NH sxx={} expected={expected_sxx} (lam={lam})", s[0]);
            assert!(s[1].abs() < 0.02 * expected_sxx.abs(), "PStress NH syy={}", s[1]);
            assert_eq!(s[2], 0.0);
        }
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.02);
    }
}

#[test]
fn plane_wave_propagation_and_convergence() {
    let length = 10.0;
    let width = 0.25;
    let thickness = 0.2;
    let v0 = 0.02;

    // 1. Check both PlaneStrain (`c = sqrt((lambda + 2 mu)/rho)`) and constrained PlaneStress
    //    (`c = sqrt(E / (rho (1 - nu^2)))`) step-velocity wave propagation + mesh convergence.
    let mut quad_errors = Vec::new();
    for &cells in &[20usize, 40, 80] {
        for &(kind, plane_stress) in &[(ElementKind::Quad4, false), (ElementKind::Quad4, true), (ElementKind::Tri3, false), (ElementKind::Tri3, true)]
        {
            if cells != 40 && !(kind == ElementKind::Quad4 && !plane_stress) {
                continue;
            }
            let c = if plane_stress {
                plane_stress_constrained_wave_speed(YOUNG, POISSON, DENSITY)
            } else {
                plane_strain_wave_speed(YOUNG, POISSON, DENSITY)
            };
            let sigma_exact = -DENSITY * c * v0;
            let t_half = 0.5 * length / c;

            let mut m = build_rect(cells, 1, length, width, kind);
            m.add_material(
                "Mat",
                Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
            )
            .unwrap();
            m.add_section("sec", make_section(plane_stress, thickness, kind, "all", "Mat")).unwrap();

            let mut step = ExplicitDynamic::new(t_half);
            step.output_interval = Some(t_half);
            step.nonlinear_geometry = false;
            m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

            m.add_amplitude(
                "linear",
                Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: t_half, value: 1.0 }].into() },
            )
            .unwrap();
            add_active_disp_bc(&mut m, "Dynamic", "y0", "y0", 1, 0.0);
            add_active_disp_bc(&mut m, "Dynamic", "y1", "y1", 1, 0.0);
            add_active_disp_bc(&mut m, "Dynamic", "drive", "x0", 0, v0 * t_half);
            m.set_boundary_condition_amplitude("drive", Some("linear")).unwrap();

            let r = solve_step(&m);
            let f = r.frames.last().unwrap();
            let mut l2_num = 0.0;
            let mut l2_den = 0.0;
            for (idx, &nlbl) in r.nodes.iter().enumerate() {
                let x = m.node(nlbl).unwrap().xyz[0];
                if (x - 0.5 * length).abs() < 0.08 * length {
                    continue;
                }
                let vx_exact = if x < 0.5 * length { v0 } else { 0.0 };
                let dv = f.velocity[idx][0] - vx_exact;
                l2_num += dv * dv;
                l2_den += v0 * v0;
            }
            let err = (l2_num / l2_den).sqrt();
            if kind == ElementKind::Quad4 && !plane_stress {
                quad_errors.push(err);
            }
            if cells >= 40 {
                let rear_stresses: Vec<f64> = r
                    .elements
                    .iter()
                    .enumerate()
                    .filter_map(|(ei, &elbl)| {
                        let e = m.element(elbl).unwrap();
                        let cx: f64 = e.nodes.iter().map(|n| m.node(*n).unwrap().xyz[0]).sum::<f64>() / e.nodes.len() as f64;
                        (cx > 0.15 * length && cx < 0.35 * length).then_some(f.stress[ei][0])
                    })
                    .collect();
                let mean_sxx = rear_stresses.iter().sum::<f64>() / rear_stresses.len() as f64;
                assert!(
                    (mean_sxx - sigma_exact).abs() / sigma_exact.abs() < 0.04,
                    "{kind:?} ps={plane_stress} mean_sxx={mean_sxx} exact={sigma_exact}"
                );
                if plane_stress {
                    for s in &f.stress {
                        assert_eq!(s[2], 0.0);
                    }
                }
            }
        }
    }
    assert!(quad_errors[1] < quad_errors[0] && quad_errors[2] < quad_errors[1], "mesh refinement should converge: {quad_errors:?}");

    // 2. Time-step convergence (`dt_scale` 0.4 -> 0.2 -> 0.1) + rigid wall rebound at `2L/c` in PlaneStress (`nu=0`).
    let c_rod = (YOUNG / DENSITY).sqrt();
    let t_contact = 2.0 * length / c_rod;
    let mut dt_errors = Vec::new();
    for dt_scale in [0.4, 0.2, 0.1] {
        let mut m = build_rect(120, 1, length, width, ElementKind::Quad4);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.0 }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_section("sec", make_section(true, thickness, ElementKind::Quad4, "all", "Mat")).unwrap();

        let end = 1.25 * t_contact;
        let mut step = ExplicitDynamic::new(end);
        step.output_interval = Some(end / 10.0);
        step.history_interval = Some(end / 400.0);
        step.bulk_viscosity.linear = 0.0;
        step.dt_scale = dt_scale;
        step.initial_velocities = vec![InitialVelocity { set: "all_nodes".into(), velocity: [-v0, 0.0, 0.0] }];
        step.rigid_walls = vec![RigidWall { set: "x0".into(), point: [0.0, 0.0, 0.0], normal: [1.0, 0.0, 0.0], friction: Friction::NONE }];
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let r = solve_step(&m);
        let v_end = r.history.momentum.last().unwrap()[0] / r.total_mass;
        dt_errors.push((v_end - v0).abs() / v0);
        assert!((v_end - v0).abs() / v0 < 0.015, "dt_scale={dt_scale} rebound mean v={v_end} expected={v0}");
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.015, "energy balance {}", r.energy.relative_error(r.initial_kinetic));
    }
    // The central-difference rebound error differs from its semi-discrete (spatial) limit by an
    // O(dt^2) term (central differences are second order in time: T. Belytschko, W. K. Liu, B. Moran,
    // K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd ed., Wiley 2014),
    // so successive halvings of dt shrink the gap by 4 with an O(dt^4) remainder: the observed
    // order lies in [1.8, 2.2].
    let (d1, d2) = (dt_errors[1] - dt_errors[0], dt_errors[2] - dt_errors[1]);
    assert!(d1 > 0.0 && d2 > 0.0, "the error should approach its spatial limit monotonically: {dt_errors:?}");
    let order = libm::log2(d1 / d2);
    assert!((1.8..2.2).contains(&order), "observed time order {order} for errors {dt_errors:?}");
}

#[test]
fn loads_bcs_thickness_mass_scaling_and_mixed() {
    // 1. Thickness scaling: doubling thickness doubles mass and external/internal forces,
    //    preserving displacement, stress, and critical time step.
    let solve_with_thickness = |t: f64| -> ExplicitResult {
        let mut m = build_rect(4, 2, 2.0, 1.0, ElementKind::Quad4);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_section("sec", make_section(true, t, ElementKind::Quad4, "all", "Mat")).unwrap();
        let end = 0.02;
        let mut step = ExplicitDynamic::new(end);
        step.output_interval = Some(end / 2.0);
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        add_active_disp_bc(&mut m, "Dynamic", "fix_x", "x0", 0, 0.0);
        add_active_disp_bc(&mut m, "Dynamic", "fix_y", "y0", 1, 0.0);
        m.add_load("press", Load::Pressure { set: "x1_edges".into(), magnitude: -50.0 }).unwrap();
        m.set_load_active("Dynamic", "press", true).unwrap();
        solve_step(&m)
    };
    let r1 = solve_with_thickness(0.1);
    let r2 = solve_with_thickness(0.2);
    assert!((r2.total_mass - 2.0 * r1.total_mass).abs() < 1.0e-12); // unit-factors: relative tolerance
    assert!((r2.initial_increment - r1.initial_increment).abs() < 1.0e-12); // unit-factors: relative tolerance
    assert!((r2.energy.external - 2.0 * r1.energy.external).abs() / r2.energy.external.abs() < 1.0e-11);
    for (u1, u2) in r1.frames.last().unwrap().displacement.iter().zip(&r2.frames.last().unwrap().displacement) {
        for k in 0..3 {
            assert!((u1[k] - u2[k]).abs() < 1.0e-12); // unit-factors: relative tolerance
        }
    }

    // 2. Gravity + BodyForce + Centrifugal + Symmetry + Frictionless BC + MassScaling on Tri3.
    let mut m = build_rect(2, 2, 1.0, 1.0, ElementKind::Tri3);
    m.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m.add_section("sec", make_section(true, 0.2, ElementKind::Tri3, "all", "Mat")).unwrap();
    let mut step = ExplicitDynamic::new(0.05);
    step.mass_scaling = Some(MassScaling { target_increment: 0.005, set: None });
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

    m.add_boundary_condition("sym_x", BoundaryCondition::Symmetry { target: Target::Set("x0".into()), plane: Symmetry::X }).unwrap();
    m.add_boundary_condition("fric_y", BoundaryCondition::Frictionless { target: Target::Set("y0_edges".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "sym_x", true).unwrap();
    m.set_boundary_condition_active("Dynamic", "fric_y", true).unwrap();
    for (lname, load) in [
        ("grav", Load::Gravity { acceleration: [0.0, -9.81, 0.0], set: None }),
        ("body", Load::BodyForce { set: "all".into(), vector: [1.0, 0.0, 0.0] }),
        ("spin", Load::Centrifugal { angular_velocity: 2.0, angular_acceleration: None, point: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], set: None }),
    ] {
        m.add_load(lname, load).unwrap();
        m.set_load_active("Dynamic", lname, true).unwrap();
    }
    let r = solve_step(&m);
    assert!(r.completed);
    let ms = r.mass_scaling.as_ref().unwrap();
    assert_eq!(ms.elements, 8, "all 8 Tri3 elements should be scaled: {ms:?}");
    assert!(ms.added_mass > 0.0, "expected positive added mass: {ms:?}");
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.02, "{:?}", r.energy);

    // 2b. Thermal strain in 2D: free expansion in PlaneStress produces alpha * DT strain with zero stress.
    let mut th_m = build_rect(1, 1, 2.0, 1.0, ElementKind::Quad4);
    let alpha = 1.0e-4;
    let dt_temp = 50.0;
    th_m.add_material(
        "Mat",
        Material {
            elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.0 }),
            density: Some(DENSITY),
            thermal: Some(Thermal { expansion: Some(Directional::Isotropic(alpha)), ..Thermal::default() }),
            ..Material::default()
        },
    )
    .unwrap();
    th_m.add_section("sec", make_section(true, 0.2, ElementKind::Quad4, "all", "Mat")).unwrap();
    let th_step = Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.5)));
    th_m.add_step(th_step, None).unwrap();
    th_m.add_boundary_condition("sx", BoundaryCondition::Symmetry { target: Target::Set("x0".into()), plane: Symmetry::X }).unwrap();
    th_m.add_boundary_condition("sy", BoundaryCondition::Symmetry { target: Target::Set("y0".into()), plane: Symmetry::Y }).unwrap();
    th_m.set_boundary_condition_active("Dynamic", "sx", true).unwrap();
    th_m.set_boundary_condition_active("Dynamic", "sy", true).unwrap();
    th_m.add_load("warm", Load::Temperature { target: Target::Set("all_nodes".into()), value: fieldcraft_model::units::celsius_to_kelvin(dt_temp) })
        .unwrap();
    th_m.set_load_active("Dynamic", "warm", true).unwrap();
    let th_r = solve_step(&th_m);
    let tip_idx = th_r.nodes.iter().position(|&l| l == 2).unwrap();
    let want_u = alpha * dt_temp * 2.0;
    assert!((th_r.frames.last().unwrap().displacement[tip_idx][0] - want_u).abs() < 0.05 * want_u);
    let max_s = th_r.frames.last().unwrap().stress[0].iter().fold(0.0f64, |m, s| m.max(s.abs()));
    assert!(max_s < 0.05 * YOUNG * alpha * dt_temp, "free thermal expansion stress {max_s}");

    // 3. Mixed PlaneStress Quad4 + PlaneStrain Tri3 + Rod2 truss bar + bit-identical CPU determinism.
    let mut mix = Model::default();
    for (l, xyz) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [2.0, 0.0, 0.0]),
        (6, [2.0, 1.0, 0.0]),
        (7, [3.0, 0.5, 0.0]),
    ] {
        mix.set_node(l, xyz).unwrap();
    }
    mix.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    mix.set_element(2, ElementKind::Tri3, vec![2, 5, 3]).unwrap();
    mix.set_element(3, ElementKind::Tri3, vec![5, 6, 3]).unwrap();
    mix.set_element(4, ElementKind::Rod2, vec![5, 7]).unwrap();
    mix.add_set("ps_set", Set { elements: vec![1], ..Set::default() }).unwrap();
    mix.add_set("pe_set", Set { elements: vec![2, 3], ..Set::default() }).unwrap();
    mix.add_set("rod_set", Set { elements: vec![4], ..Set::default() }).unwrap();
    mix.add_set("fix", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    mix.add_set("pull_n", Set { nodes: vec![7], ..Set::default() }).unwrap();
    mix.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    mix.add_section("s1", make_section(true, 0.3, ElementKind::Quad4, "ps_set", "Mat")).unwrap();
    mix.add_section("s2", make_section(false, 0.3, ElementKind::Tri3, "pe_set", "Mat")).unwrap();
    mix.add_section(
        "s3",
        Section {
            set: "rod_set".into(),
            material: "Mat".into(),
            kind: SectionKind::Rod { area: 0.1 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    let end = 0.02;
    let mut step = ExplicitDynamic::new(end);
    step.output_interval = Some(end / 3.0);
    mix.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    add_active_disp_bc(&mut mix, "Dynamic", "fx", "fix", 0, 0.0);
    add_active_disp_bc(&mut mix, "Dynamic", "fy", "fix", 1, 0.0);
    mix.add_load("f7", Load::Force { target: Target::Set("pull_n".into()), vector: [5.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    mix.set_load_active("Dynamic", "f7", true).unwrap();

    let run_1 = fieldcraft_parallel::with_threads(1, || solve_step(&mix));
    let run_4 = fieldcraft_parallel::with_threads(4, || solve_step(&mix));
    assert!(run_1.completed);
    assert_eq!(run_1.increments, run_4.increments);
    assert_eq!(run_1.initial_increment.to_bits(), run_4.initial_increment.to_bits());
    assert_eq!(run_1.energy.internal.to_bits(), run_4.energy.internal.to_bits());
    for (u1, u4) in run_1.frames.last().unwrap().displacement.iter().zip(&run_4.frames.last().unwrap().displacement) {
        for k in 0..3 {
            assert_eq!(u1[k].to_bits(), u4[k].to_bits());
        }
    }
}

#[test]
fn explicit_refusals_for_unsupported_2d_features() {
    let expect_not_supported = |label: &str, m: &Model, needle: &str| {
        let err = solve_explicit(m, Some("Dynamic"), &Limits::default()).expect_err(label);
        assert!(matches!(err, Error::NotSupported(_)), "{label}: expected NotSupported, got {err:?}");
        let msg = err.to_string();
        assert!(msg.contains(needle), "{label}: expected `{needle}` in `{msg}`");
    };
    let expect_invalid = |label: &str, m: &Model, needle: &str| {
        let err = solve_explicit(m, Some("Dynamic"), &Limits::default()).expect_err(label);
        assert!(matches!(err, Error::Invalid(_) | Error::Model(fieldcraft_model::Error::Invalid(_))), "{label}: expected Invalid, got {err:?}");
        let msg = err.to_string();
        assert!(msg.contains(needle), "{label}: expected `{needle}` in `{msg}`");
    };

    let mut m = build_rect(1, 1, 1.0, 1.0, ElementKind::Quad4);
    m.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::PlaneStress { thickness: 0.1 },
            formulation: Formulation { integration: Integration::Full, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("quad4_full", &m, "fully integrated or incompatible-mode quad4");

    // Quad4 incompatible_modes refused (with Reduced at model check, and with Full at explicit check).
    let err = m
        .replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStress { thickness: 0.1 },
                formulation: Formulation { integration: Integration::Reduced, incompatible_modes: true, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap_err();
    assert!(err.to_string().contains("incompatible"), "unexpected error: {err}");
    m.replace_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::PlaneStress { thickness: 0.1 },
            formulation: Formulation { integration: Integration::Full, incompatible_modes: true, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    expect_not_supported("quad4_inc_modes", &m, "incompatible-mode quad4");

    // Hybrid formulation on PlaneStrain (model accepts it, explicit refuses it).
    m.replace_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::PlaneStrain { thickness: 0.1 },
            formulation: Formulation { integration: Integration::Full, hybrid: true, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    expect_not_supported("hybrid_plane_strain", &m, "hybrid elements");

    // GeneralizedPlaneStrain & Axisymmetric with twist refused explicitly by the solver.
    m.add_reference_point("RP", ReferencePoint { xyz: [0.0; 3], label: 0 }).unwrap();
    for (label, kind, rp, needle) in [
        ("gen_plane_strain", SectionKind::GeneralizedPlaneStrain { thickness: 0.1 }, Some("RP".into()), "generalized_plane_strain"),
        ("axisymmetric_twist", SectionKind::Axisymmetric { twist: true }, None, "twist"),
    ] {
        m.replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind,
                formulation: Formulation { integration: Integration::Full, ..Formulation::default() },
                reference_point: rp,
            },
        )
        .unwrap();
        expect_not_supported(label, &m, needle);
    }

    // Contact on 2D continuum refused.
    m.replace_section("sec", make_section(true, 0.1, ElementKind::Quad4, "all", "Mat")).unwrap();
    m.add_contact("c", Contact::new(ContactSurfaces::General { surface: None })).unwrap();
    expect_not_supported("contact_2d", &m, "2D continuum");
    m.remove_contact("c").unwrap();

    // Z-velocity and Z-rigid-wall refused in 2D.
    let mut bad_vel = ExplicitDynamic::new(0.01);
    bad_vel.initial_velocities = vec![InitialVelocity { set: "all_nodes".into(), velocity: [0.0, 0.0, 1.0] }];
    m.replace_step(Step::new("Dynamic", Procedure::ExplicitDynamic(bad_vel))).unwrap();
    expect_invalid("z_vel_2d", &m, "Z");

    let mut bad_wall = ExplicitDynamic::new(0.01);
    bad_wall.rigid_walls = vec![RigidWall { set: "all_nodes".into(), point: [0.0, 0.0, 0.0], normal: [0.0, 0.0, 1.0], friction: Friction::NONE }];
    m.replace_step(Step::new("Dynamic", Procedure::ExplicitDynamic(bad_wall))).unwrap();
    expect_invalid("z_wall_2d", &m, "Z");

    // Rod2 and discrete nodes off z = 0 refused in a 2D planar model.
    m.replace_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01)))).unwrap();
    {
        let mut m_rod = m.clone();
        m_rod.set_node(99, [2.0, 0.0, 0.5]).unwrap();
        m_rod.set_element(99, ElementKind::Rod2, vec![2, 99]).unwrap();
        m_rod.add_set("rod_set", Set { elements: vec![99], ..Set::default() }).unwrap();
        m_rod
            .add_section(
                "rod_sec",
                Section {
                    set: "rod_set".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Rod { area: 0.1 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        expect_invalid("rod_off_z0", &m_rod, "XY plane");
    }
    {
        let mut m_mass = m.clone();
        m_mass.set_node(99, [2.0, 0.0, 0.5]).unwrap();
        m_mass.add_set("mass_set", Set { nodes: vec![99], ..Set::default() }).unwrap();
        m_mass.add_mass("pm", PointMass { target: Target::Set("mass_set".into()), mass: Some(Mass::Isotropic(1.0)), inertia: None }).unwrap();
        expect_invalid("discrete_off_z0", &m_mass, "z = 0");
    }

    // Tri3 Reduced integration & higher-order Quad8 refused.
    let mut m_tri = build_rect(1, 1, 1.0, 1.0, ElementKind::Tri3);
    m_tri
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
    m_tri
        .add_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStrain { thickness: 0.1 },
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
    m_tri.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("tri3_reduced", &m_tri, "reduced integration of tri3");

    let mut m_q8 = Model::default();
    let q8_pts =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.5, 0.0], [0.5, 1.0, 0.0], [0.0, 0.5, 0.0]];
    for (i, p) in q8_pts.iter().enumerate() {
        m_q8.set_node(i as u32 + 1, *p).unwrap();
    }
    m_q8.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
    m_q8.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m_q8.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m_q8.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::PlaneStress { thickness: 0.1 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m_q8.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("quad8_2d", &m_q8, "quad8 elements");

    let mut m_spin = build_rect(1, 1, 1.0, 1.0, ElementKind::Quad4);
    m_spin
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
    m_spin.add_section("sec", make_section(true, 0.1, ElementKind::Quad4, "all", "Mat")).unwrap();
    m_spin
        .add_load(
            "spin",
            Load::Centrifugal { angular_velocity: 0.0, angular_acceleration: Some(5.0), point: [0.0; 3], axis: [0.0, 0.0, 1.0], set: None },
        )
        .unwrap();
    let mut s = Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01)));
    s.loads.insert("spin".into());
    m_spin.add_step(s, None).unwrap();
    expect_not_supported("angular_acceleration", &m_spin, "angular acceleration");
}

#[test]
fn energy_and_momentum_balance_checks() {
    for (hg_kind, plastic) in [(HourglassKind::Viscous, false), (HourglassKind::Stiffness, true)] {
        let mut m = build_rect(4, 4, 2.0, 2.0, ElementKind::Quad4);
        let mut mat =
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() };
        if plastic {
            mat.plastic = Some(Plastic::Bilinear { yield_stress: 20.0, hardening_modulus: 200.0, hardening: Hardening::Isotropic });
        }
        m.add_material("Mat", mat).unwrap();
        m.add_section("sec", make_section(true, 0.5, ElementKind::Quad4, "all", "Mat")).unwrap();

        let end = 0.04;
        let mut step = ExplicitDynamic::new(end);
        step.dt_scale = 0.2;
        step.output_interval = Some(end / 4.0);
        step.history_interval = Some(end / 20.0);
        step.hourglass = Hourglass { kind: hg_kind, coefficient: 0.1 };
        let mut init_vels = Vec::new();
        let node_coords: Vec<(u32, [f64; 3])> = m.nodes().iter().map(|(&lbl, n)| (lbl, n.xyz)).collect();
        for (lbl, xyz) in node_coords {
            let s = format!("n_{lbl}");
            m.add_set(&s, Set { nodes: vec![lbl], ..Set::default() }).unwrap();
            let dx = xyz[0] - 1.0;
            let dy = xyz[1] - 1.0;
            init_vels.push(InitialVelocity { set: s, velocity: [-dx, 0.5 * dy * dx.abs(), 0.0] });
        }
        step.initial_velocities = init_vels;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let r = solve_step(&m);
        assert!(r.completed);
        assert_eq!(r.energy.external, 0.0);
        assert_eq!(r.energy.constraint, 0.0);
        assert!(r.initial_kinetic > 0.0);
        assert!(r.energy.internal > 0.0);
        assert!(r.energy.viscous > 0.0);
        assert!(r.energy.hourglass >= 0.0);
        if plastic {
            assert!(r.energy.plastic > 0.0);
        }
        assert!(r.energy.relative_error(r.initial_kinetic) < 1.0e-2, "{:?}", r.energy);
        for p in &r.history.momentum {
            assert!(p[0].abs() < 1.0e-10 && p[1].abs() < 1.0e-10 && p[2] == 0.0, "momentum {p:?}");
        }
    }
}
