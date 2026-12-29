//! Fully developed magnetohydrodynamic flow in ducts ([`fieldcraft_solver::mhd`]) against closed forms.
//!
//! - **A wide channel** of half depth a across the field, its walls of conductance C: with
//!   c = C/(σa), w = (Ga²/μHa) (c + 1)/(c Ha + tanh Ha) (1 − cosh(Ha y/a)/cosh Ha), Ha = Ba√(σ/μ)
//!   (J. Hartmann 1937 for insulating walls; C. C. Chang, T. S. Lundgren, *Duct flow in
//!   magnetohydrodynamics*, Z. Angew. Math. Phys. 12:100–114, 1961).
//! - **A rectangular duct** with insulating walls (J. A. Shercliff 1953). The sum X of the two scaled
//!   unknowns has ∇²X + β ∂X/∂y = −1 and is 0 on every wall, so with 1 = Σ c_k cos λ_k x,
//!   X = Σ (c_k/λ_k²)(1 − A e^{m₁y} − B e^{m₂y}) cos λ_k x, m = (−β ± √(β² + 4λ²))/2, and the velocity is
//!   its even part in y: the same flow, and the same at the middle.
//! - **A round pipe** without a field, w = G(R² − r²)/(4μ).
//! - **The power**: what the pressure puts in is lost to viscosity and the currents.

use std::f64::consts::PI;

use fieldcraft_model::*;
use fieldcraft_solver::mhd::{ConductingWall, Drive, DuctInput, DuctResult, MAX_BOUNDARIES, solve_duct};
use fieldcraft_solver::{Error, Limits};

const VISCOSITY: f64 = 2e-3;
const CONDUCTIVITY: f64 = 3e6;
const PUSH: f64 = 1.0;

/// A block [−1, 1]² of quadrilaterals or pairs of triangles, mapped, its sides named. Cells are thinner
/// towards the sides where `graded`.
fn block(n: [usize; 2], kind: ElementKind, graded: bool, map: impl Fn([f64; 2]) -> [f64; 2]) -> Model {
    let mut m = Model::default();
    let param = |i: usize, n: usize| {
        let t = i as f64 / n as f64 - 1.0;
        if graded { (0.5 * PI * t).sin() } else { t }
    };
    let quadratic = matches!(kind, ElementKind::Quad8 | ElementKind::Tri6);
    let label = |i: usize, j: usize| (1 + i + (2 * n[0] + 1) * j) as u32;
    // The mid-side nodes halfway between their corners in the parameters.
    let at = |i: usize, n: usize| if i.is_multiple_of(2) { param(i, n) } else { 0.5 * (param(i - 1, n) + param(i + 1, n)) };
    let mut next = 1;
    for j in 0..n[1] {
        for i in 0..n[0] {
            let [a, b, c, d] = [[2 * i, 2 * j], [2 * i + 2, 2 * j], [2 * i + 2, 2 * j + 2], [2 * i, 2 * j + 2]];
            let shapes =
                if matches!(kind, ElementKind::Quad4 | ElementKind::Quad8) { vec![vec![a, b, c, d]] } else { vec![vec![a, b, c], vec![a, c, d]] };
            for corners in shapes {
                let mut nodes = corners.clone();
                if quadratic {
                    for k in 0..corners.len() {
                        let (p, q) = (corners[k], corners[(k + 1) % corners.len()]);
                        nodes.push([(p[0] + q[0]) / 2, (p[1] + q[1]) / 2]);
                    }
                }
                let nodes: Vec<u32> = nodes
                    .iter()
                    .map(|[i, j]| {
                        let [x, y] = map([at(*i, n[0]), at(*j, n[1])]);
                        m.set_node(label(*i, *j), [x, y, 0.0]).unwrap();
                        label(*i, *j)
                    })
                    .collect();
                m.set_element(next, kind, nodes).unwrap();
                next += 1;
            }
        }
    }
    let grid = |l: u32| [(l as usize - 1) % (2 * n[0] + 1), (l as usize - 1) / (2 * n[0] + 1)];
    for (name, axis, line) in [("left", 0, 0), ("right", 0, 2 * n[0]), ("low", 1, 0), ("high", 1, 2 * n[1])] {
        let mut edges = Vec::new();
        for (l, e) in m.elements() {
            for (k, edge) in e.kind.edges().iter().enumerate() {
                if edge.iter().all(|a| grid(e.nodes[*a])[axis] == line) {
                    edges.push(ElementEdge { element: *l, edge: k as u8 + 1 });
                }
            }
        }
        m.add_set(name, Set { edges, ..Set::default() }).unwrap();
    }
    let fluid = Some(Fluid::Newtonian { viscosity: VISCOSITY });
    m.add_material("Metal", Material { density: Some(6000.0), fluid, ..Material::default() }).unwrap();
    m
}

/// The field that has a Hartmann number over a half depth.
fn field(hartmann: f64, a: f64) -> f64 {
    hartmann / a * (VISCOSITY / CONDUCTIVITY).sqrt()
}

fn duct(field: [f64; 2]) -> DuctInput {
    DuctInput {
        material: "Metal".into(),
        conductivity: CONDUCTIVITY,
        field,
        drive: Drive::PressureGradient(PUSH),
        region: None,
        walls: Vec::new(),
        symmetry: Vec::new(),
    }
}

fn solve(m: &Model, i: &DuctInput) -> DuctResult {
    let r = solve_duct(m, i, &Limits::default()).unwrap();
    assert!((r.losses.iter().sum::<f64>() - 1.0).abs() < 1e-8, "{:?}", r.losses);
    r
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

#[test]
fn a_channel_flows_as_hartmann_says_whatever_its_walls() {
    let (a, width) = (0.004, 0.001);
    for (kind, cells, tolerance) in
        [(ElementKind::Quad8, 16, 1e-3), (ElementKind::Tri6, 32, 1e-3), (ElementKind::Quad4, 80, 5e-3), (ElementKind::Tri3, 80, 5e-3)]
    {
        let m = block([1, cells], kind, true, |[x, y]| [0.5 * width * x, a * y]);
        for ha in [2.0, 15.0] {
            for c in [0.0, 0.1, 3.0, f64::INFINITY] {
                let wall = |set: &str| ConductingWall { set: set.into(), conductance: c * CONDUCTIVITY * a };
                let i = DuctInput {
                    walls: if c > 0.0 { vec![wall("low"), wall("high")] } else { Vec::new() },
                    symmetry: vec!["left".into(), "right".into()],
                    ..duct([0.0, field(ha, a)])
                };
                let r = solve(&m, &i);
                let share = if c.is_finite() { (c + 1.0) / (c * ha + ha.tanh()) } else { 1.0 / ha };
                let size = PUSH * a * a / (VISCOSITY * ha) * share;
                close(r.flow_rate, size * (1.0 - ha.tanh() / ha) * 2.0 * a * width, tolerance);
                close(r.hartmann, ha, 1e-9);
                for (n, w) in r.nodes.iter().zip(&r.velocity) {
                    let y = m.node(*n).unwrap().xyz[1];
                    let want = size * (1.0 - (ha * y / a).cosh() / ha.cosh());
                    assert!((w - want).abs() < 2.0 * tolerance * size, "{kind:?} {ha} {c} node {n}: {w} vs {want}");
                }
                assert_eq!(r.losses[2] > 0.0, c > 0.0 && c.is_finite(), "{:?}", r.losses);
                assert!(r.warnings.is_empty(), "{:?}", r.warnings);
            }
        }
    }
}

/// The scaled velocity in the middle and the flow of a duct [−b, b] × [−a, a], the field along y.
fn shercliff(ha: f64, a: f64, b: f64) -> [f64; 2] {
    let beta = ha / a;
    (0..400).fold([0.0; 2], |[middle, flow], k| {
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        let l = (2 * k + 1) as f64 * PI / (2.0 * b);
        let r = (beta * beta + 4.0 * l * l).sqrt();
        let (m1, m2) = (0.5 * (r - beta), -0.5 * (r + beta));
        // e^{ma} against e^{ra}, which is out of range for the last terms.
        let e = |x: f64| (x * a - r * a).exp();
        let d = 1.0 - (-2.0 * r * a).exp();
        let (p, q) = ((e(-m2) - e(m2)) / d, (e(m1) - e(-m1)) / d);
        // p·2 sinh(m₁a)/m₁, in the same way.
        let swept = |c: f64, m: f64| if c == 0.0 { 0.0 } else { c * ((m * a).exp() - (-m * a).exp()) / m };
        let size = 4.0 * sign / (PI * (2 * k + 1) as f64) / (l * l);
        let through = 2.0 * a - swept(p, m1) - swept(q, m2);
        let through = if through.is_finite() { through } else { 2.0 * a };
        [middle + size * (1.0 - p - q), flow + size * through * 2.0 * sign / l]
    })
}

#[test]
fn a_rectangular_duct_flows_as_shercliff_says() {
    let (a, b) = (0.004, 0.006);
    let scale = PUSH / VISCOSITY;
    for ha in [0.5, 10.0, 25.0] {
        let [middle, flow] = shercliff(ha, a, b);
        // At an angle to the axes, with the field.
        let (s, c) = 0.6f64.sin_cos();
        let turned = |[x, y]: [f64; 2]| [c * b * x - s * a * y, s * b * x + c * a * y];
        let m = block([14, 14], ElementKind::Quad8, true, turned);
        let size = field(ha, a);
        let whole = solve(&m, &duct([-s * size, c * size]));
        close(whole.flow_rate, scale * flow, 2e-3);
        let centre = whole.nodes.iter().position(|n| m.node(*n).unwrap().xyz[..2].iter().all(|x| x.abs() < 1e-12)).unwrap();
        close(whole.velocity[centre], scale * middle, 2e-3);
        close(whole.area, 4.0 * a * b, 1e-9);

        // A quarter of it, the field crossing one plane and in the other.
        let m = block([14, 14], ElementKind::Quad8, true, |[x, y]| [0.5 * b * (x + 1.0), 0.5 * a * (y + 1.0)]);
        let i = DuctInput { symmetry: vec!["low".into(), "left".into()], ..duct([0.0, size]) };
        let quarter = solve(&m, &i);
        close(4.0 * quarter.flow_rate, scale * flow, 2e-3);
        close(quarter.hartmann, whole.hartmann, 1e-9);
        // The flow drives as the pressure does.
        let by_flow = solve(&m, &DuctInput { drive: Drive::FlowRate(quarter.flow_rate), ..i.clone() });
        close(by_flow.pressure_gradient, PUSH, 1e-9);
        // Against the field it is the same.
        close(solve(&m, &DuctInput { field: [0.0, -size], ..i }).flow_rate, quarter.flow_rate, 1e-9);
    }
}

/// The disk of a square's concentric squares drawn round.
#[test]
fn a_round_pipe_without_a_field_is_poiseuilles() {
    let radius = 0.003;
    let round = |[x, y]: [f64; 2]| {
        let (largest, length) = (x.abs().max(y.abs()), x.hypot(y));
        // Squares near the middle, circles at the wall.
        let s = if length > 0.0 { 1.0 - largest + largest * largest / length } else { 1.0 };
        [radius * x * s, radius * y * s]
    };
    // Fast enough for a pipe to be turbulent without a field to calm it.
    let push = 500.0;
    let m = block([24, 24], ElementKind::Tri3, false, round);
    let r = solve(&m, &DuctInput { drive: Drive::PressureGradient(push), ..duct([0.0, 0.0]) });
    close(r.flow_rate, push * PI * radius.powi(4) / (8.0 * VISCOSITY), 4e-2);
    let fastest = r.velocity.iter().copied().fold(0.0, f64::max);
    close(fastest, push * radius * radius / (4.0 * VISCOSITY), 4e-2);
    assert_eq!((r.hartmann, r.largest_current, r.losses[1]), (0.0, 0.0, 0.0));
    assert!(r.reynolds.unwrap() > 2040.0 && r.warnings.iter().any(|w| w.contains("turbulent")), "{:?} {:?}", r.reynolds, r.warnings);
}

#[test]
fn a_mesh_too_coarse_for_its_layers_is_named() {
    let m = block([4, 4], ElementKind::Quad8, false, |[x, y]| [0.004 * x, 0.004 * y]);
    let r = solve(&m, &duct([0.0, field(200.0, 0.004)]));
    assert!(r.warnings.iter().any(|w| w.contains("Hartmann layer: refine")), "{:?}", r.warnings);
}

#[test]
fn what_is_no_duct_is_refused() {
    let mut m = block([4, 4], ElementKind::Quad8, false, |[x, y]| [0.004 * x, 0.004 * y]);
    let run = |m: &Model, i: &DuctInput, limits: Limits| solve_duct(m, i, &limits).map(|r| r.hartmann);
    let good = duct([0.0, 0.1]);
    run(&m, &good, Limits::default()).unwrap();
    m.add_material("Dry", Material { density: Some(1.0), ..Material::default() }).unwrap();
    m.add_set("ring", Set { elements: (1..=16).filter(|l| ![6, 7, 10, 11].contains(l)).collect(), ..Set::default() }).unwrap();
    m.add_set("bend", Set { edges: vec![ElementEdge { element: 1, edge: 1 }, ElementEdge { element: 1, edge: 4 }], ..Set::default() }).unwrap();
    m.add_set("inside", Set { edges: vec![ElementEdge { element: 1, edge: 2 }], ..Set::default() }).unwrap();
    m.add_set("points", Set { nodes: vec![1], ..Set::default() }).unwrap();
    let wall = |set: &str, conductance: f64| vec![ConductingWall { set: set.into(), conductance }];
    let planes = |sets: &[&str]| sets.iter().map(|s| s.to_string()).collect::<Vec<String>>();
    let bad = [
        DuctInput { material: "none".into(), ..good.clone() },
        DuctInput { material: "Dry".into(), ..good.clone() },
        DuctInput { conductivity: 0.0, ..good.clone() },
        DuctInput { conductivity: f64::NAN, ..good.clone() },
        DuctInput { field: [0.0, f64::INFINITY], ..good.clone() },
        DuctInput { drive: Drive::FlowRate(0.0), ..good.clone() },
        DuctInput { drive: Drive::PressureGradient(f64::NAN), ..good.clone() },
        DuctInput { region: Some("none".into()), ..good.clone() },
        DuctInput { region: Some("points".into()), ..good.clone() },
        // A hole.
        DuctInput { region: Some("ring".into()), ..good.clone() },
        DuctInput { walls: wall("low", 0.0), ..good.clone() },
        DuctInput { walls: wall("low", f64::NAN), ..good.clone() },
        DuctInput { walls: wall("inside", 1.0), ..good.clone() },
        DuctInput { walls: wall("points", 1.0), ..good.clone() },
        DuctInput { walls: [wall("low", 1.0), wall("low", 2.0)].concat(), ..good.clone() },
        DuctInput { walls: vec![ConductingWall { set: "low".into(), conductance: 1.0 }; MAX_BOUNDARIES + 1], ..good.clone() },
        DuctInput { symmetry: planes(&["bend"]), ..good.clone() },
        DuctInput { symmetry: planes(&["low", "high", "left", "right"]), ..good.clone() },
        // Neither across the plane nor in it.
        DuctInput { symmetry: planes(&["low"]), field: [0.1, 0.1], ..good.clone() },
    ];
    for i in bad {
        assert!(run(&m, &i, Limits::default()).is_err(), "{i:?}");
    }
    assert!(matches!(run(&m, &good, Limits { max_dofs: 5, ..Limits::default() }), Err(Error::Limit(_))));
    assert!(matches!(run(&m, &good, Limits { max_factor_entries: 5, ..Limits::default() }), Err(Error::Limit(_))));
    // Perfect conductors all round leave the currents' stream function a constant, which changes nothing.
    let round = ["low", "high", "left", "right"].iter().flat_map(|s| wall(s, f64::INFINITY)).collect();
    run(&m, &DuctInput { walls: round, ..good }, Limits::default()).unwrap();
}
