//! Finite-rotation shells in nonlinear static steps against closed forms: the cantilever rolled into
//! a circle by an end moment, the elastica under an end force, the snap-through of a shallow arch
//! by arc length, a ring inflated by a follower pressure; and what these steps refuse.
//!
//! Every expected value is a closed form or a quadrature of one; nothing comes from another program.

use std::f64::consts::PI;

use fieldcraft_model::*;
use fieldcraft_solver::nonlinear::CriticalKind;
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear};

const FREE: Option<f64> = None;
const HELD: Option<f64> = Some(0.0);

/// A strip of shells one element wide, nodes 1..=n+1 along one edge and n+2..=2n+2 along the other.
struct Strip {
    model: Model,
    n: u32,
}

impl Strip {
    fn new(n: u32, kind: ElementKind, thickness: f64, young: f64, step: NonlinearStatic, map: impl Fn(f64, f64) -> [f64; 3]) -> Strip {
        let mut model = Model::default();
        let elastic = Elastic::Isotropic { young, poisson: 0.0 };
        model.add_material("Mat", Material { elastic: Some(elastic), density: Some(1.0), ..Material::default() }).unwrap();
        model.add_step(Step::new("Step", Procedure::NonlinearStatic(step)), None).unwrap();
        for j in 0..2 {
            for i in 0..=n {
                model.set_node(1 + i + j * (n + 1), map(f64::from(i) / f64::from(n), f64::from(j))).unwrap();
            }
        }
        let mut elements = Vec::new();
        for i in 1..=n {
            let (a, b, c, d) = (i, i + 1, i + n + 2, i + n + 1);
            let cells = if kind == ElementKind::Quad4 { vec![vec![a, b, c, d]] } else { vec![vec![a, b, c], vec![a, c, d]] };
            for nodes in cells {
                let label = elements.len() as u32 + 1;
                model.set_element(label, kind, nodes).unwrap();
                elements.push(label);
            }
        }
        model.add_set("all", Set { elements, ..Set::default() }).unwrap();
        let section = SectionKind::Shell { thickness, offset: 0.0, points: 5 };
        model
            .add_section(
                "shell",
                Section { set: "all".into(), material: "Mat".into(), kind: section, formulation: Formulation::default(), reference_point: None },
            )
            .unwrap();
        Strip { model, n }
    }

    /// The two nodes at position `i` along the strip.
    fn pair(&self, i: u32) -> Vec<u32> {
        vec![1 + i, 2 + i + self.n]
    }

    fn hold(&mut self, name: &str, nodes: Vec<u32>, values: [Option<f64>; 6]) {
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        self.model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
        self.model.set_boundary_condition_active("Step", name, true).unwrap();
    }

    fn load(&mut self, name: &str, load: Load) {
        self.model.add_load(name, load).unwrap();
        self.model.set_load_active("Step", name, true).unwrap();
    }

    fn end_load(&mut self, name: &str, nodes: Vec<u32>, vector: [f64; 3], moment: bool) {
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        let (target, distribution) = (Target::Set(name.into()), Distribution::Total);
        self.load(name, if moment { Load::Moment { target, vector, distribution } } else { Load::Force { target, vector, distribution } });
    }

    fn solve(&self) -> StaticResult {
        solve_nonlinear(&self.model, None, &Limits::default()).unwrap()
    }
}

fn displacement(r: &StaticResult, label: u32) -> [f64; 3] {
    r.displacement[r.nodes.binary_search(&label).unwrap()]
}

/// The most Newton iterations of a converged increment, and the number of cutbacks.
fn effort(r: &StaticResult) -> (usize, usize) {
    let h = r.nonlinear.as_ref().unwrap();
    let most = h.increments.iter().filter(|i| i.converged).map(|i| i.iterations.len()).max().unwrap();
    (most, h.increments.iter().filter(|i| !i.converged).count())
}

/// The strip of K. Y. Sze, X. H. Liu, S. H. Lo, *Popular benchmark problems for geometric nonlinear
/// analysis of shells*, Finite Elements in Analysis and Design 40:1551–1569, 2004: L = 12, b = 1,
/// h = 0.1, E = 1.2 × 10⁶, ν = 0, clamped, under the end moment M = 2πEI/L that rolls it into a full
/// circle, so the tip comes back to the root: u = −L, w = 0.
fn rolled(n: u32, kind: ElementKind) -> StaticResult {
    let step = NonlinearStatic { initial_increment: 0.05, max_increment: 0.05, max_iterations: 25, ..NonlinearStatic::default() };
    let mut s = Strip::new(n, kind, 0.1, 1.2e6, step, |x, y| [12.0 * x, y, 0.0]);
    s.hold("root", s.pair(0), [HELD; 6]);
    let inertia = 0.1f64.powi(3) / 12.0;
    s.end_load("tip", s.pair(n), [0.0, -2.0 * PI * 1.2e6 * inertia / 12.0, 0.0], true);
    s.solve()
}

#[test]
fn an_end_moment_rolls_a_strip_into_a_circle() {
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let error = |n: u32| {
            let r = rolled(n, kind);
            let (most, cutbacks) = effort(&r);
            let u = displacement(&r, n + 1);
            eprintln!("{kind:?} {n}: u = {:.4}, w = {:.4}, at most {most} iterations, {cutbacks} cutbacks", u[0], u[2]);
            // Without the skew part of the tangent at the tip the triangles stall short of the circle.
            assert!(most <= 12 && cutbacks <= 2, "{kind:?} {n}: {most} iterations, {cutbacks} cutbacks");
            assert!(u[1].abs() < 1e-6, "{kind:?} {n}: {u:?}");
            ((u[0] + 12.0).powi(2) + u[2].powi(2)).sqrt() / 12.0
        };
        let (coarse, fine) = (error(16), error(32));
        // Chords instead of arcs: second order in the element's angle.
        assert!(fine < 0.01, "{kind:?}: {fine}");
        assert!(coarse / fine > 3.5, "{kind:?}: {coarse} → {fine}");
    }
}

/// Tip deflections (u, w)/L of an inextensible, shear-rigid cantilever under a transverse dead end
/// force α = P L²/(EI): EI θ″ = −P cos θ, θ(0) = 0, θ′(L) = 0 (K. Mattiasson, *Numerical results from
/// large deflection beam and frame problems analysed by means of elliptic integrals*, IJNME
/// 17:145–153, 1981), by shooting on θ′(0) with the classical Runge–Kutta rule.
fn elastica(alpha: f64) -> [f64; 2] {
    let shoot = |start: f64| {
        let steps = 4000;
        let h = 1.0 / f64::from(steps);
        let rate = |y: [f64; 4]| [y[1], -alpha * y[0].cos(), y[0].cos(), y[0].sin()];
        let mut y = [0.0, start, 0.0, 0.0];
        for _ in 0..steps {
            let ahead = |k: [f64; 4], c: f64| std::array::from_fn(|i| y[i] + c * h * k[i]);
            let k1 = rate(y);
            let k2 = rate(ahead(k1, 0.5));
            let k3 = rate(ahead(k2, 0.5));
            let k4 = rate(ahead(k3, 1.0));
            y = std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        }
        y
    };
    // θ′(L) grows with θ′(0).
    let (mut low, mut high) = (0.0, alpha);
    for _ in 0..60 {
        let mid = 0.5 * (low + high);
        if shoot(mid)[1] > 0.0 { high = mid } else { low = mid }
    }
    let y = shoot(0.5 * (low + high));
    [y[2] - 1.0, y[3]]
}

/// L = 10, b = 1, h = 0.1, E = 1.2 × 10⁶, ν = 0 under an end force of 4 (Sze, Liu & Lo 2004): α = 4,
/// a tip deflection of two thirds of the length. Its stretch and shear are of order 10⁻⁵ here.
#[test]
fn an_end_force_bends_a_strip_into_the_elastica() {
    let [u, w] = elastica(4.0);
    assert!((w - 0.66996).abs() < 1e-5 && (u + 0.32894).abs() < 1e-5, "{u} {w}");
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut s = Strip::new(32, kind, 0.1, 1.2e6, NonlinearStatic::default(), |x, y| [10.0 * x, y, 0.0]);
        s.hold("root", s.pair(0), [HELD; 6]);
        s.end_load("tip", s.pair(32), [0.0, 0.0, 4.0], false);
        let r = s.solve();
        let tip = displacement(&r, 33);
        eprintln!("{kind:?}: u = {:.5}, w = {:.5} against {:.5}, {:.5}", tip[0], tip[2], 10.0 * u, 10.0 * w);
        assert!((tip[0] / 10.0 - u).abs() < 1e-3 && (tip[2] / 10.0 - w).abs() < 1e-3, "{kind:?}: {tip:?}");
        // The root's section moment is M = P (L + u), taken half an element away.
        let root = r.shells.iter().find(|s| s.label == 1).unwrap();
        let moment = root.stress.forces[0][3].abs();
        assert!((moment - 4.0 * 10.0 * (1.0 + u)).abs() < 0.05 * moment, "{kind:?}: {moment}");
        // Quadratic at the end: the last correction gains at least two digits.
        let last = r.nonlinear.as_ref().unwrap().increments.last().unwrap();
        let force: Vec<f64> = last.iterations.iter().map(|i| i.force).collect();
        if let [.., a, b] = force[..] {
            assert!(b < 1e-2 * a, "{kind:?}: {force:?}");
        }
    }
}

const SPAN: f64 = 100.0;
const ARCH_E: f64 = 1.0e4;

/// A shallow sinusoidal arch y₀ = a sin(πx/L) of unit thickness on pins at a fixed span under
/// q₀ sin(πx/L), a/r = 3.5: q₀ = EI k⁴ [c + (a − c)(2ac − c²)/(4r²)] for a midspan deflection c, with
/// limit points at c = a ∓ r √((a²/r² − 4)/3) (S. P. Timoshenko, J. M. Gere, *Theory of Elastic
/// Stability*, 2nd ed., 1961, §7.6; Y. C. Fung, A. Kaplan, NACA TN 2840, 1952), as in
/// `arc_length.rs` with solids.
#[test]
fn a_shallow_arch_of_shells_snaps_through() {
    let r = 1.0 / 12f64.sqrt();
    let a = 3.5 * r;
    let k = PI / SPAN;
    let load = |c: f64| ARCH_E / 12.0 * k.powi(4) * (c + (a - c) * (2.0 * a * c - c * c) / (4.0 * r * r));
    let d = r * ((a * a / (r * r) - 4.0) / 3.0).sqrt();
    let reference = load(a - d);
    let n = 40u32;
    let arc = ArcLength {
        displacement_limit: Some(DisplacementLimit { node: n / 2 + 1, direction: 3, displacement: -2.2 * a }),
        max_load_factor: 10.0,
        ..ArcLength::default()
    };
    let step = NonlinearStatic { arc_length: Some(arc), initial_increment: 0.1, max_increments: 200, ..NonlinearStatic::default() };
    let mut s = Strip::new(n, ElementKind::Quad4, 1.0, ARCH_E, step, |x, y| [SPAN * x, y, a * (PI * x).sin()]);
    s.hold("pins", [s.pair(0), s.pair(n)].concat(), [HELD, HELD, HELD, FREE, FREE, FREE]);
    for i in 1..n {
        let total = -reference * (PI * f64::from(i) / f64::from(n)).sin() * SPAN / f64::from(n);
        s.end_load(&format!("q{i}"), s.pair(i), [0.0, 0.0, total], false);
    }
    let result = s.solve();
    let h = result.nonlinear.as_ref().unwrap();
    let at = result.nodes.binary_search(&(n / 2 + 1)).unwrap();
    let worst = h.frames.iter().map(|f| (f.load_factor * reference - load(-f.displacement[at][2])).abs() / reference).fold(0.0f64, f64::max);
    eprintln!("{} increments, worst path error {worst:.4}, {:?}", h.increments.len(), h.critical_points);
    assert!(worst < 0.02, "{worst}");
    let [peak, valley] = h.critical_points.as_slice() else { panic!("{:?}", h.critical_points) };
    assert_eq!((peak.kind, valley.kind), (CriticalKind::Limit, CriticalKind::Limit));
    assert!((peak.load_factor - 1.0).abs() < 0.02 && (valley.load_factor - load(a + d) / reference).abs() < 0.02, "{peak:?} {valley:?}");
}

/// A quarter of a thin ring (radius R, thickness h, ν = 0) under an internal follower pressure:
/// with the St Venant–Kirchhoff hoop resultant S h = E h (λ² − 1)/2 and the pressure acting on the
/// stretched ring, equilibrium λ S h = p λ R gives λ² = 1 + 2 p R/(E h). A dead pressure would give
/// λ (λ² − 1) = 2 p R/(E h) instead. With chords of angle φ, R becomes R cos(φ/2).
#[test]
fn a_follower_pressure_inflates_a_ring() {
    let (radius, thickness, young, n) = (10.0, 0.05, 1.0e3, 18u32);
    let pressure = 0.22 * young * thickness / radius;
    let mut s = Strip::new(n, ElementKind::Quad4, thickness, young, NonlinearStatic::default(), |x, y| {
        [radius * (0.5 * PI * x).cos(), y, radius * (0.5 * PI * x).sin()]
    });
    s.hold("x-axis", s.pair(0), [FREE, FREE, HELD, HELD, HELD, HELD]);
    s.hold("z-axis", s.pair(n), [HELD, FREE, FREE, HELD, HELD, HELD]);
    s.hold("width", (1..=n + 1).collect(), [FREE, HELD, FREE, FREE, FREE, FREE]);
    // The normal, circumference × y, points to the axis: a positive pressure pushes outwards.
    let faces = (1..=n).map(|e| ElementFace { element: e, face: 1 }).collect();
    s.model.add_set("inside", Set { faces, ..Set::default() }).unwrap();
    s.load("p", Load::Pressure { set: "inside".into(), magnitude: pressure });
    let r = s.solve();
    let chord = (0.25 * PI / f64::from(n)).cos();
    let want = (1.0 + 2.0 * pressure * radius * chord / (young * thickness)).sqrt();
    let got = 1.0 + displacement(&r, 1)[0] / radius;
    eprintln!("λ = {got:.6} against {want:.6}");
    assert!((got - want).abs() < 1e-3 * want, "{got} {want}");
    // The Cauchy hoop stress is λ S (the section keeps its thickness, the width does not strain).
    let s2 = 0.5 * young * (want * want - 1.0) * want;
    let mid = r.shells[(n / 2) as usize].stress.middle[0];
    let trace = mid[0] + mid[1] + mid[2];
    assert!((trace - s2).abs() < 0.01 * s2, "{trace} {s2}");
}

/// A temperature strains no shell here yet, and the result says so, whether the load gives a value
/// or an expression.
#[test]
fn a_temperature_on_shells_is_warned_about() {
    for expression in [false, true] {
        let mut s = Strip::new(2, ElementKind::Quad4, 0.1, 1.0e6, NonlinearStatic::default(), |x, y| [x, y, 0.0]);
        s.hold("root", s.pair(0), [HELD; 6]);
        s.end_load("tip", s.pair(2), [0.0, 0.0, 0.01], false);
        let target = Target::Set("all".into());
        s.load(
            "warm",
            if expression {
                let (length_unit, temperature_unit) = ("m".into(), "K".into());
                Load::TemperatureField { target, expression: "300 + 10*x".into(), length_unit, temperature_unit }
            } else {
                Load::Temperature { target, value: 300.0 }
            },
        );
        let r = s.solve();
        assert!(r.warnings.iter().any(|w| w.contains("strains the solid elements only")), "{:?}", r.warnings);
    }
}

#[test]
fn shell_results_do_not_depend_on_the_thread_count() {
    let run = |threads| fieldcraft_parallel::with_threads(threads, || rolled(16, ElementKind::Tri3));
    let one = run(1);
    for threads in [2, 7] {
        assert_eq!(run(threads), one, "{threads} threads");
    }
}

#[test]
fn unsupported_shell_steps_are_refused_by_name() {
    let strip = |step: NonlinearStatic| {
        let mut s = Strip::new(2, ElementKind::Quad4, 0.1, 1.2e6, step, |x, y| [x, y, 0.0]);
        s.hold("root", s.pair(0), [HELD; 6]);
        s.end_load("tip", s.pair(2), [0.0, 0.0, 1.0], false);
        s
    };
    let refusal = |s: &Strip| match solve_nonlinear(&s.model, None, &Limits::default()) {
        Err(Error::NotSupported(m)) => m,
        other => panic!("{other:?}"),
    };
    let small = refusal(&strip(NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() }));
    assert!(small.contains("shells and beams without nonlinear geometry"), "{small}");
    let mut partial = strip(NonlinearStatic::default());
    partial.hold("drill", partial.pair(1), [FREE, FREE, FREE, FREE, FREE, HELD]);
    let partial = refusal(&partial);
    assert!(partial.contains("partial rotational constraint on node 2 of a shell or beam"), "{partial}");
    // A connector would tie the rotations of its two nodes component by component.
    let mut hinged = Strip::new(2, ElementKind::Quad4, 0.1, 1.2e6, NonlinearStatic::default(), |x, y| [x, y, 0.0]);
    hinged.hold("root", hinged.pair(0), [HELD, HELD, HELD, HELD, Some(0.1), HELD]);
    for (name, node) in [("a", 1), ("b", 3)] {
        hinged.model.add_set(name, Set { nodes: vec![node], ..Set::default() }).unwrap();
    }
    let hinge = Connector {
        kind: ConnectorKind::Hinge,
        first: Target::Set("a".into()),
        second: Some(Target::Set("b".into())),
        axis: Some([1.0, 1.0, 0.0]),
        axis2: None,
        stiffness: None,
        damping: None,
    };
    hinged.model.add_connector("hinge", hinge).unwrap();
    let hinged = refusal(&hinged);
    assert!(hinged.contains("connector `hinge`, node 1"), "{hinged}");
    let mut plastic = strip(NonlinearStatic::default());
    let mut material = plastic.model.material("Mat").unwrap().clone();
    material.hyperelastic = Some(Hyperelastic::NeoHookean {});
    plastic.model.replace_material("Mat", material).unwrap();
    let plastic = refusal(&plastic);
    assert!(plastic.contains("plastic or hyperelastic shells"), "{plastic}");
}
