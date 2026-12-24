//! The analytic verification suite of the 2D elements (plane stress, plane strain,
//! axisymmetric): patch tests, a traction patch, a cantilever, Kirsch's plate, Lamé's cylinder
//! and rotating discs and cylinders against closed-form solutions. Run with `--nocapture` to see
//! the errors.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, ElementEdge, ElementKind, Formulation, Hyperelastic, Integration, Load, Material, Model,
    NonlinearStatic, Procedure, Section, SectionKind, Set, Step, Symmetry, Target, Tolerances,
};
use fieldcraft_solver::{FrequencyOptions, Limits, StaticResult, solve_buckle, solve_frequency, solve_nonlinear, solve_static};

/// A structured 2D mesh of `n` cells on [0, 1]², mapped by `map`; nodes on the doubled lattice so
/// quadratic elements take their mid-side nodes from the map.
struct Grid {
    model: Model,
    param: BTreeMap<u32, [f64; 2]>,
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn grid(n: [usize; 2], kind: ElementKind, map: impl Fn([f64; 2]) -> [f64; 2]) -> Grid {
    let size = [2 * n[0] + 1, 2 * n[1] + 1];
    let mut model = Model::default();
    let mut param = BTreeMap::new();
    let mut node = |model: &mut Model, i: [usize; 2]| -> u32 {
        let l = (1 + i[0] + size[0] * i[1]) as u32;
        param.entry(l).or_insert_with(|| {
            let p = [i[0] as f64 / (2 * n[0]) as f64, i[1] as f64 / (2 * n[1]) as f64];
            let x = map(p);
            model.set_node(l, [x[0], x[1], 0.0]).unwrap();
            p
        });
        l
    };
    let mut next = 1u32;
    for cy in 0..n[1] {
        for cx in 0..n[0] {
            let at = |d: [usize; 2]| [2 * cx + d[0], 2 * cy + d[1]];
            let polygons: Vec<Vec<[usize; 2]>> = match kind {
                ElementKind::Quad4 | ElementKind::Quad8 => vec![vec![[0, 0], [2, 0], [2, 2], [0, 2]]],
                _ => vec![vec![[0, 0], [2, 0], [2, 2]], vec![[0, 0], [2, 2], [0, 2]]],
            };
            for corners in polygons {
                let mut nodes: Vec<u32> = corners.iter().map(|c| node(&mut model, at(*c))).collect();
                if kind.is_quadratic() {
                    for e in kind.edges() {
                        let (a, b) = (corners[e[0]], corners[e[1]]);
                        nodes.push(node(&mut model, at([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2])));
                    }
                }
                model.set_element(next, kind, nodes).unwrap();
                next += 1;
            }
        }
    }
    Grid { model, param }
}

impl Grid {
    fn nodes_where(&self, f: impl Fn([f64; 2]) -> bool) -> Vec<u32> {
        self.param.iter().filter(|(_, p)| f(**p)).map(|(l, _)| *l).collect()
    }

    fn edges_where(&self, f: impl Fn([f64; 2]) -> bool) -> Vec<ElementEdge> {
        let mut out = Vec::new();
        for (label, e) in self.model.elements() {
            for (i, edge) in e.kind.edges().iter().enumerate() {
                if edge.iter().all(|k| f(self.param[&e.nodes[*k]])) {
                    out.push(ElementEdge { element: *label, edge: i as u8 + 1 });
                }
            }
        }
        out
    }

    fn define(&mut self, kind: SectionKind, young: f64, nu: f64, density: Option<f64>, formulation: Formulation, procedure: Procedure) {
        let all: Vec<u32> = self.model.elements().keys().copied().collect();
        self.model.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
        self.model
            .add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density, ..Material::default() })
            .unwrap();
        self.model.add_section("plane", Section { set: "all".into(), material: "Mat".into(), kind, formulation, reference_point: None }).unwrap();
        self.model.add_step(Step::new("Step", procedure), None).unwrap();
    }

    fn bc(&mut self, name: &str, bc: BoundaryCondition) {
        self.model.add_boundary_condition(name, bc).unwrap();
        self.model.set_boundary_condition_active("Step", name, true).unwrap();
    }

    fn load(&mut self, name: &str, load: Load) {
        self.model.add_load(name, load).unwrap();
        self.model.set_load_active("Step", name, true).unwrap();
    }

    fn symmetry(&mut self, name: &str, plane: Symmetry, f: impl Fn([f64; 2]) -> bool) {
        let nodes = self.nodes_where(f);
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        self.bc(name, BoundaryCondition::Symmetry { target: Target::Set(name.into()), plane });
    }

    fn fixed(&mut self, name: &str, f: impl Fn([f64; 2]) -> bool) {
        let nodes = self.nodes_where(f);
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        self.bc(name, BoundaryCondition::Fixed { target: Target::Set(name.into()) });
    }

    fn edge_set(&mut self, name: &str, f: impl Fn([f64; 2]) -> bool) {
        let edges = self.edges_where(f);
        self.model.add_set(name, Set { edges, ..Set::default() }).unwrap();
    }

    fn solve(&self) -> StaticResult {
        solve_static(&self.model, Some("Step"), &Limits::default()).unwrap()
    }
}

fn at(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

fn full() -> Formulation {
    Formulation::default()
}

fn reduced() -> Formulation {
    Formulation { integration: Integration::Reduced, ..Formulation::default() }
}

fn incompatible() -> Formulation {
    Formulation { incompatible_modes: true, ..Formulation::default() }
}

fn variants() -> Vec<(ElementKind, Formulation, &'static str)> {
    vec![
        (ElementKind::Tri3, full(), "tri3"),
        (ElementKind::Tri6, full(), "tri6"),
        (ElementKind::Quad4, full(), "quad4"),
        (ElementKind::Quad4, incompatible(), "quad4 incompatible"),
        (ElementKind::Quad8, full(), "quad8"),
        (ElementKind::Quad8, reduced(), "quad8 reduced"),
    ]
}

const STRESS: SectionKind = SectionKind::PlaneStress { thickness: 0.5 };
const STRAIN: SectionKind = SectionKind::PlaneStrain { thickness: 1.0 };
const AXI: SectionKind = SectionKind::Axisymmetric { twist: false };

/// Displacement patch test on a distorted 2 × 2 patch over [1, 2] × [0, 1]: a linear
/// displacement prescribed on the boundary is reproduced inside, with exactly constant strain
/// and stress (plane: a general linear field; axisymmetric: u_r = a r, u_z = b z, the
/// constant-strain state a body of revolution can be in without body forces; a constant shear
/// γ_rz would need an axial body force τ/r).
#[test]
fn patch_test_every_element_and_theory() {
    let (young, nu) = (1000.0, 0.25);
    let map = |p: [f64; 2]| {
        let b = (PI * p[0]).sin() * (PI * p[1]).sin();
        [1.0 + p[0] + 0.15 * b, p[1] - 0.1 * b]
    };
    let lambda = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = young / (2.0 * (1.0 + nu));
    for theory in [STRESS, STRAIN, AXI] {
        // u = field(x); strain (xx, yy, zz, xy).
        let (field, strain): (fn([f64; 3]) -> [f64; 2], [f64; 4]) = if theory == AXI {
            (|x| [1e-3 * x[0], -5e-4 * x[1]], [1e-3, -5e-4, 1e-3, 0.0])
        } else {
            (|x| [1e-3 * x[0] + 2e-4 * x[1], 5e-4 * x[0] - 2e-3 * x[1]], [1e-3, -2e-3, 0.0, 7e-4])
        };
        let mut e = strain;
        if let SectionKind::PlaneStress { .. } = theory {
            e[2] = -nu / (1.0 - nu) * (e[0] + e[1]);
        }
        let tr = e[0] + e[1] + e[2];
        let stress = [lambda * tr + 2.0 * mu * e[0], lambda * tr + 2.0 * mu * e[1], lambda * tr + 2.0 * mu * e[2], mu * e[3]];
        for (kind, formulation, name) in variants() {
            let mut g = grid([2, 2], kind, map);
            if theory == AXI {
                // Straight sides: on a curved quadratic element the axisymmetric integrand
                // (r ∂N/∂r + N) det J is rational, so no Gauss rule integrates it exactly and the
                // patch test holds only to the rule's accuracy.
                straighten(&mut g.model);
            }
            g.define(theory, young, nu, None, formulation, Procedure::Static {});
            let boundary = g.nodes_where(|p| near(p[0], 0.0) || near(p[0], 1.0) || near(p[1], 0.0) || near(p[1], 1.0));
            for (i, label) in boundary.into_iter().enumerate() {
                let u = field(g.model.node(label).unwrap().xyz);
                let set = format!("b{i}");
                g.model.add_set(&set, Set { nodes: vec![label], ..Set::default() }).unwrap();
                g.bc(
                    &set,
                    BoundaryCondition::Displacement { target: Target::Set(set.clone()), values: [Some(u[0]), Some(u[1]), None, None, None, None] },
                );
            }
            let r = g.solve();
            let (mut eu, mut es): (f64, f64) = (0.0, 0.0);
            for (label, u) in r.nodes.iter().zip(&r.displacement) {
                let want = field(g.model.node(*label).unwrap().xyz);
                eu = eu.max((u[0] - want[0]).abs().max((u[1] - want[1]).abs()));
                assert_eq!(u[2], 0.0);
            }
            for el in &r.elements {
                for p in &el.points {
                    for (got, want) in p.stress.iter().zip(&stress) {
                        es = es.max((got - want).abs() / young);
                    }
                }
            }
            eprintln!("patch {} {name}: displacement error {eu:.1e}, stress error {es:.1e}", theory.name());
            assert!(eu < 1e-15 && es < 1e-14, "{} {name}: {eu:e} {es:e}", theory.name());
        }
    }
}

/// Put every mid-side node at the middle of its edge's ends.
fn straighten(model: &mut Model) {
    let elements: Vec<(ElementKind, Vec<u32>)> = model.elements().values().map(|e| (e.kind, e.nodes.clone())).collect();
    for (kind, nodes) in elements {
        for e in kind.edges() {
            if let [a, b, m] = **e {
                let (pa, pb) = (model.node(nodes[a]).unwrap().xyz, model.node(nodes[b]).unwrap().xyz);
                model.set_node(nodes[m], [0, 1, 2].map(|k| (pa[k] + pb[k]) / 2.0)).unwrap();
            }
        }
    }
}

/// A uniform traction on the free edge of a plate (plane stress), a slab (plane strain) and a
/// tube's end (axisymmetric), held by symmetry: the exact stress and displacement everywhere.
#[test]
fn uniform_traction_is_exact() {
    let (young, nu, s0) = (1000.0, 0.3, 2.0);
    for theory in [STRESS, STRAIN, AXI] {
        for (kind, formulation, name) in variants() {
            // Axisymmetric: a tube r ∈ [1, 2], pulled along its axis (Y); plane: pulled along X.
            let mut g = grid([3, 2], kind, |p| [1.0 + p[0], 2.0 * p[1]]);
            g.define(theory, young, nu, None, formulation, Procedure::Static {});
            if theory == AXI {
                g.symmetry("bottom", Symmetry::Y, |p| near(p[1], 0.0));
                g.edge_set("top", |p| near(p[1], 1.0));
                g.load("pull", Load::Traction { set: "top".into(), vector: [0.0, s0, 0.0] });
            } else {
                g.symmetry("left", Symmetry::X, |p| near(p[0], 0.0));
                g.symmetry("bottom", Symmetry::Y, |p| near(p[1], 0.0));
                g.edge_set("right", |p| near(p[0], 1.0));
                g.load("pull", Load::Pressure { set: "right".into(), magnitude: -s0 });
            }
            let r = g.solve();
            // Strains: along the load s/E' and across −ν' s/E'.
            let (along, across) = match theory {
                SectionKind::PlaneStrain { .. } => (s0 * (1.0 - nu * nu) / young, -nu * (1.0 + nu) * s0 / young),
                _ => (s0 / young, -nu * s0 / young),
            };
            let mut eu: f64 = 0.0;
            for (label, u) in r.nodes.iter().zip(&r.displacement) {
                let x = g.model.node(*label).unwrap().xyz;
                let want = if theory == AXI { [across * x[0], along * x[1]] } else { [along * (x[0] - 1.0), across * x[1]] };
                eu = eu.max((u[0] - want[0]).abs().max((u[1] - want[1]).abs()));
            }
            let total: f64 = r.reaction_total.iter().map(|c| c.abs()).sum();
            let area = if theory == AXI {
                PI * (4.0 - 1.0)
            } else {
                2.0 * if let SectionKind::PlaneStress { thickness } = theory { thickness } else { 1.0 }
            };
            eprintln!("traction {} {name}: displacement error {eu:.1e}, reaction {total:.6} vs {:.6}", theory.name(), s0 * area);
            assert!(eu < 1e-13, "{} {name}: {eu:e}", theory.name());
            assert!((total - s0 * area).abs() < 1e-11 * s0 * area, "{} {name}: {total} vs {}", theory.name(), s0 * area);
        }
    }
}

/// Cantilever L × h of thickness t in plane stress, clamped at x = 0, a shear traction on the free
/// end; Timoshenko's deflection δ = P L³/(3 E I) + P L/(κ G A), κ = 5/6, with ν = 0.
fn cantilever_tip(kind: ElementKind, formulation: Formulation, n: [usize; 2]) -> f64 {
    let (l, h, t, young, p) = (10.0, 1.0, 1.0, 1000.0, 1.0);
    let mut g = grid(n, kind, |q| [l * q[0], h * q[1]]);
    g.define(SectionKind::PlaneStress { thickness: t }, young, 0.0, None, formulation, Procedure::Static {});
    g.fixed("root", |q| near(q[0], 0.0));
    g.edge_set("end", |q| near(q[0], 1.0));
    g.load("shear", Load::Traction { set: "end".into(), vector: [0.0, -p / (h * t), 0.0] });
    let r = g.solve();
    let end = g.nodes_where(|q| near(q[0], 1.0));
    -end.iter().map(|l| r.displacement[at(&r, *l)][1]).sum::<f64>() / end.len() as f64
}

#[test]
fn cantilever_in_plane_stress() {
    let (l, h, young, p) = (10.0f64, 1.0f64, 1000.0, 1.0);
    let exact = p * l.powi(3) / (3.0 * young * h.powi(3) / 12.0) + p * l / (5.0 / 6.0 * young / 2.0 * h);
    let err = |d: f64| (d - exact).abs() / exact;
    let study = |kind, f, meshes: &[[usize; 2]], name: &str| -> Vec<f64> {
        meshes
            .iter()
            .map(|n| {
                let d = cantilever_tip(kind, f, *n);
                eprintln!("cantilever {name} {n:?}: {d:.5} vs {exact:.5} (error {:.2}%)", 100.0 * err(d));
                err(d)
            })
            .collect()
    };
    let q8 = study(ElementKind::Quad8, full(), &[[10, 1], [20, 2]], "quad8");
    assert!(q8[1] < 0.005, "{q8:?}");
    let q8r = study(ElementKind::Quad8, reduced(), &[[10, 2]], "quad8 reduced");
    assert!(q8r[0] < 0.005, "{q8r:?}");
    let im = study(ElementKind::Quad4, incompatible(), &[[10, 1], [20, 2]], "quad4 incompatible");
    assert!(im[0] < 0.03 && im[1] < 0.01, "{im:?}");
    let t6 = study(ElementKind::Tri6, full(), &[[10, 2]], "tri6");
    assert!(t6[0] < 0.01, "{t6:?}");
    let meshes = [[5, 1], [10, 2], [20, 4], [40, 8]];
    for (kind, name) in [(ElementKind::Quad4, "quad4"), (ElementKind::Tri3, "tri3")] {
        let e = study(kind, full(), &meshes, name);
        let rates: Vec<f64> = e.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
        eprintln!("  {name} convergence rates {rates:.2?}");
        assert!(e.windows(2).all(|w| w[1] < w[0]), "{name} converges monotonically");
        assert!(*rates.last().unwrap() > 1.5, "{name} approaches second order: {rates:?}");
    }
}

/// Kirsch's plate with a hole of radius a under remote tension, plane stress, quarter model of
/// half-width 20a: the hoop stress at the top of the hole tends to 3σ₀.
#[test]
fn kirsch_plate_with_hole() {
    let (a, w, s0) = (1.0f64, 20.0f64, 1.0);
    let ratio: f64 = 40.0;
    let map = |q: [f64; 2]| {
        let th = PI / 2.0 * q[1];
        let outer = if th <= PI / 4.0 { [w, w * th.tan()] } else { [w / th.tan(), w] };
        let s = (ratio.powf(q[0]) - 1.0) / (ratio - 1.0);
        let inner = [a * th.cos(), a * th.sin()];
        [inner[0] + s * (outer[0] - inner[0]), inner[1] + s * (outer[1] - inner[1])]
    };
    let mut results = Vec::new();
    for (kind, formulation, n, name) in [
        (ElementKind::Quad8, full(), [6, 8], "quad8 coarse"),
        (ElementKind::Quad8, full(), [12, 16], "quad8 fine"),
        (ElementKind::Tri6, full(), [12, 16], "tri6"),
        (ElementKind::Quad4, incompatible(), [24, 32], "quad4 incompatible"),
    ] {
        let mut g = grid(n, kind, map);
        g.define(SectionKind::PlaneStress { thickness: 0.1 }, 1000.0, 0.3, None, formulation, Procedure::Static {});
        g.symmetry("x0", Symmetry::X, |q| near(q[1], 1.0));
        g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
        g.edge_set("right", |q| near(q[0], 1.0) && q[1] <= 0.5 + 1e-9);
        g.load("pull", Load::Traction { set: "right".into(), vector: [s0, 0.0, 0.0] });
        let r = g.solve();
        let top = g.nodes_where(|q| near(q[0], 0.0) && near(q[1], 1.0));
        let kt = top.iter().map(|l| r.stress[at(&r, *l)][0]).sum::<f64>() / top.len() as f64 / s0;
        eprintln!("kirsch {name} {n:?}: Kt = {kt:.4} (error vs 3: {:.2}%)", 100.0 * (kt - 3.0).abs() / 3.0);
        assert!(r.stress.iter().all(|s| s[2] == 0.0), "plane stress has no σzz");
        results.push(kt);
    }
    assert!((results[1] - 3.0).abs() < (results[0] - 3.0).abs(), "{results:?}");
    assert!((results[1] - 3.0).abs() / 3.0 < 0.02, "{results:?}");
    assert!((results[2] - 3.0).abs() / 3.0 < 0.03, "{results:?}");
    assert!((results[3] - 3.0).abs() / 3.0 < 0.04, "{results:?}");
}

/// Lamé's thick cylinder a ≤ r ≤ b under internal pressure p in plane strain:
/// σ_r = A − B/r², σ_θ = A + B/r², σ_z = 2νA, u_r = (1 + ν)/E ((1 − 2ν) A r + B/r),
/// A = p a²/(b² − a²), B = p a² b²/(b² − a²). Solved as a quarter section in plane strain and as
/// an axisymmetric slice held axially on both faces.
#[test]
fn lame_thick_cylinder() {
    let (a, b, p, young, nu) = (1.0f64, 2.0f64, 10.0, 1000.0, 0.3);
    let big_a = p * a * a / (b * b - a * a);
    let big_b = p * a * a * b * b / (b * b - a * a);
    let ur = |r: f64| (1.0 + nu) / young * ((1.0 - 2.0 * nu) * big_a * r + big_b / r);
    let sigma_t = |r: f64| big_a + big_b / (r * r);
    for (kind, formulation, n, name) in [
        (ElementKind::Quad8, full(), [6, 8], "quad8"),
        (ElementKind::Quad4, incompatible(), [12, 16], "quad4 incompatible"),
        (ElementKind::Tri6, full(), [6, 8], "tri6"),
    ] {
        // Plane strain quarter: (r, θ) mapped.
        let mut g = grid(n, kind, |q| {
            let (r, th) = (a + (b - a) * q[0], PI / 2.0 * q[1]);
            [r * th.cos(), r * th.sin()]
        });
        g.define(STRAIN, young, nu, None, formulation, Procedure::Static {});
        g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
        g.symmetry("x0", Symmetry::X, |q| near(q[1], 1.0));
        g.edge_set("bore", |q| near(q[0], 0.0));
        g.load("p", Load::Pressure { set: "bore".into(), magnitude: p });
        let r = g.solve();
        let mut eu: f64 = 0.0;
        for (label, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*label).unwrap().xyz;
            let rad = x[0].hypot(x[1]);
            eu = eu.max(((u[0] * x[0] + u[1] * x[1]) / rad - ur(rad)).abs() / ur(a));
        }
        let bore = g.nodes_where(|q| near(q[0], 0.0) && near(q[1], 0.5));
        let st = bore
            .iter()
            .map(|l| {
                let s = r.stress[at(&r, *l)];
                let x = g.model.node(*l).unwrap().xyz;
                let (c, sn) = (x[0] / x[0].hypot(x[1]), x[1] / x[0].hypot(x[1]));
                s[0] * sn * sn - 2.0 * s[3] * sn * c + s[1] * c * c
            })
            .sum::<f64>()
            / bore.len() as f64;
        let es = (st - sigma_t(a)).abs() / sigma_t(a);
        eprintln!("lamé plane strain {name} {n:?}: u_r error {:.3}%, bore hoop {st:.4} vs {:.4} ({:.2}%)", 100.0 * eu, sigma_t(a), 100.0 * es);
        assert!(eu < 0.01 && es < 0.03, "{name}");

        // Axisymmetric slice r ∈ [a, b], 0 ≤ y ≤ 0.5, held axially on both faces.
        let mut g = grid([n[1], 2], kind, |q| [a + (b - a) * q[0], 0.5 * q[1]]);
        g.define(AXI, young, nu, None, formulation, Procedure::Static {});
        g.symmetry("ends", Symmetry::Y, |q| near(q[1], 0.0) || near(q[1], 1.0));
        g.edge_set("bore", |q| near(q[0], 0.0));
        g.load("p", Load::Pressure { set: "bore".into(), magnitude: p });
        let r = g.solve();
        let mut eu: f64 = 0.0;
        for (label, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*label).unwrap().xyz;
            eu = eu.max((u[0] - ur(x[0])).abs() / ur(a));
        }
        let bore = g.nodes_where(|q| near(q[0], 0.0));
        let st = bore.iter().map(|l| r.stress[at(&r, *l)][2]).sum::<f64>() / bore.len() as f64;
        let sz = r.stress.iter().zip(&r.nodes).map(|(s, _)| s[1]).sum::<f64>() / r.nodes.len() as f64;
        let es = (st - sigma_t(a)).abs() / sigma_t(a);
        eprintln!(
            "lamé axisymmetric {name}: u_r error {:.3}%, bore hoop {st:.4} vs {:.4} ({:.2}%), mean σ_z {sz:.4} vs {:.4}",
            100.0 * eu,
            sigma_t(a),
            100.0 * es,
            2.0 * nu * big_a
        );
        assert!(eu < 0.01 && es < 0.03 && (sz - 2.0 * nu * big_a).abs() < 0.02 * sigma_t(a), "{name}");
    }
}

/// Rotating discs and cylinders (S. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed.,
/// McGraw-Hill 1970, §32), solid, radius b, speed ω, density ρ:
/// - a thin disc (plane stress, rotating about Z): σ_r = (3 + ν)/8 ρω² (b² − r²),
///   σ_θ = ρω²/8 ((3 + ν) b² − (1 + 3ν) r²);
/// - a long cylinder (axisymmetric, axial strain held at zero):
///   σ_r = (3 − 2ν)/(8(1 − ν)) ρω² (b² − r²), σ_θ = ρω²/(8(1 − ν)) ((3 − 2ν) b² − (1 + 2ν) r²).
#[test]
fn rotating_solid_disc_and_cylinder() {
    let (b, rho, w, young, nu) = (1.0f64, 1e-3, 30.0, 1000.0, 0.3);
    let k = rho * w * w;
    let disc = |r: f64| [(3.0 + nu) / 8.0 * k * (b * b - r * r), k / 8.0 * ((3.0 + nu) * b * b - (1.0 + 3.0 * nu) * r * r)];
    let cylinder = |r: f64| {
        let c = k / (8.0 * (1.0 - nu));
        [c * (3.0 - 2.0 * nu) * (b * b - r * r), c * ((3.0 - 2.0 * nu) * b * b - (1.0 + 2.0 * nu) * r * r)]
    };
    let peak = disc(0.0)[0];
    // Linear elements resolve the quadratic stress field to about their size (h/b of the peak
    // in nodal averages); they get a finer mesh.
    for (kind, formulation, n, tol, name) in [
        (ElementKind::Quad8, full(), 8, 0.01, "quad8"),
        (ElementKind::Tri6, full(), 8, 0.01, "tri6"),
        (ElementKind::Quad4, incompatible(), 32, 0.04, "quad4 incompatible"),
    ] {
        // Plane stress quarter disc, polar-mapped from a pin hole of radius b/50 (a polar map
        // folds at the centre); the hole's disturbance decays as (r₀/r)², so the solid disc's
        // field is compared at r ≥ b/2.
        let mut g = grid([n, 8], kind, |q| {
            let (r, th) = (b * (0.02 + 0.98 * q[0]), PI / 2.0 * q[1]);
            [r * th.cos(), r * th.sin()]
        });
        g.define(SectionKind::PlaneStress { thickness: 0.05 }, young, nu, Some(rho), formulation, Procedure::Static {});
        g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
        g.symmetry("x0", Symmetry::X, |q| near(q[1], 1.0));
        g.load("spin", Load::Centrifugal { angular_velocity: w, point: [0.0; 3], axis: [0.0, 0.0, 1.0], set: None });
        let r = g.solve();
        let mut e: f64 = 0.0;
        for (label, s) in r.nodes.iter().zip(&r.stress) {
            let x = g.model.node(*label).unwrap().xyz;
            let rad = x[0].hypot(x[1]);
            if rad < 0.5 * b {
                continue;
            }
            let (c, sn) = (x[0] / rad, x[1] / rad);
            let sr = s[0] * c * c + 2.0 * s[3] * sn * c + s[1] * sn * sn;
            let st = s[0] * sn * sn - 2.0 * s[3] * sn * c + s[1] * c * c;
            let want = disc(rad);
            e = e.max((sr - want[0]).abs().max((st - want[1]).abs()) / peak);
        }
        eprintln!("rotating disc (plane stress) {name}: stress error {:.3}% of the peak (r ≥ b/2)", 100.0 * e);
        assert!(e < tol, "{name}: {e}");

        // Axisymmetric solid cylinder 0 ≤ r ≤ b, a slice held axially on both faces: nodes on the
        // axis are held radially by the solver.
        let mut g = grid([n, 2], kind, |q| [b * q[0], 0.2 * q[1]]);
        g.define(AXI, young, nu, Some(rho), formulation, Procedure::Static {});
        g.symmetry("ends", Symmetry::Y, |q| near(q[1], 0.0) || near(q[1], 1.0));
        g.load("spin", Load::Centrifugal { angular_velocity: w, point: [0.0; 3], axis: [0.0, 1.0, 0.0], set: None });
        let r = g.solve();
        let cyl_peak = cylinder(0.0)[0];
        let mut e: f64 = 0.0;
        for (label, s) in r.nodes.iter().zip(&r.stress) {
            let x = g.model.node(*label).unwrap().xyz[0];
            let want = cylinder(x);
            e = e.max((s[0] - want[0]).abs().max((s[2] - want[1]).abs()) / cyl_peak);
        }
        let on_axis = g.nodes_where(|q| near(q[0], 0.0));
        assert!(on_axis.iter().all(|l| r.displacement[at(&r, *l)][0] == 0.0), "the axis does not move radially");
        eprintln!("rotating cylinder (axisymmetric) {name}: stress error {:.3}% of the peak", 100.0 * e);
        assert!(e < 2.0 * tol, "{name}: {e}");
    }
}

/// The total mass of a 2D model is its area times its thickness, or the volume of revolution
/// (Pappus) when axisymmetric; a free plate has three rigid-body modes in its plane.
#[test]
fn masses_and_rigid_modes() {
    let rho = 2.0;
    for (theory, mass) in [(STRESS, rho * 2.0 * 0.5), (AXI, rho * 2.0 * PI * 1.5 * 2.0)] {
        let mut g = grid([4, 2], ElementKind::Quad8, |p| [1.0 + p[0], 2.0 * p[1]]);
        g.define(theory, 1000.0, 0.3, Some(rho), full(), Procedure::Frequency { modes: 4, min_hz: None, max_hz: None });
        let f = solve_frequency(&g.model, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
        eprintln!("{}: mass {} vs {mass}, frequencies {:?}", theory.name(), f.total_mass, f.modes.iter().map(|m| m.frequency).collect::<Vec<_>>());
        assert!((f.total_mass - mass).abs() < 1e-12 * mass);
        let rigid = f.modes.iter().filter(|m| m.frequency < 1e-3 * f.modes.last().unwrap().frequency).count();
        // In-plane: two translations and a rotation; axisymmetric: the axial translation only.
        assert_eq!(rigid, if theory == AXI { 1 } else { 3 }, "{}", theory.name());
    }
}

/// A body of revolution has its centre of mass on the axis, only its axial translation is rigid
/// (no radial one, no rotation about a radial axis), and the free body's axial mode carries all its mass.
#[test]
fn an_axisymmetric_body_has_only_axial_rigid_motion() {
    let rho = 2.0;
    let mut g = grid([4, 2], ElementKind::Quad8, |p| [1.0 + p[0], 2.0 * p[1]]);
    g.define(AXI, 1000.0, 0.3, Some(rho), full(), Procedure::Frequency { modes: 4, min_hz: None, max_hz: None });
    let f = solve_frequency(&g.model, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
    let mass = rho * 2.0 * PI * 1.5 * 2.0;
    assert_eq!(f.total_mass_axis[0], 0.0, "a radial translation is not a rigid motion");
    assert_eq!(f.total_mass_axis[2], 0.0);
    assert!((f.total_mass_axis[1] - mass).abs() < 1e-12 * mass, "{:?}", f.total_mass_axis);
    assert!(f.center_of_mass[0] == 0.0 && f.center_of_mass[2] == 0.0 && (f.center_of_mass[1] - 1.0).abs() < 1e-12, "{:?}", f.center_of_mass);
    assert_eq!(f.total_inertia, [0.0; 3], "no twist, no rotation about the axis");
    let axial = f.modes.iter().map(|m| m.effective_mass[1]).fold(0.0, f64::max);
    assert!((axial - mass).abs() < 1e-9 * mass, "the axial rigid mode carries the mass: {axial} of {mass}");
    assert!(f.modes.iter().all(|m| m.effective_mass[0] == 0.0 && m.rotation_effective_mass == [0.0; 3]));
}

#[test]
fn two_dimensional_results_are_deterministic_and_errors_name_the_problem() {
    let make = || {
        let mut g = grid([4, 2], ElementKind::Quad4, |p| [1.0 + p[0] + 0.1 * p[1] * p[0], p[1]]);
        g.define(AXI, 1000.0, 0.3, Some(1.0), incompatible(), Procedure::Static {});
        g.symmetry("bottom", Symmetry::Y, |p| near(p[1], 0.0));
        g.edge_set("bore", |p| near(p[0], 0.0));
        g.load("p", Load::Pressure { set: "bore".into(), magnitude: 3.0 });
        g.load("g", Load::Gravity { acceleration: [0.0, -9.81, 0.0], set: None });
        g
    };
    let g = make();
    assert_eq!(g.solve(), g.solve());
    // A coupling is not supported in 2D yet.
    let mut g = make();
    g.model.add_reference_point("RP", fieldcraft_model::ReferencePoint { xyz: [0.0, 2.0, 0.0], label: 0 }).unwrap();
    g.model
        .add_coupling(
            "c",
            fieldcraft_model::Coupling {
                reference_point: "RP".into(),
                set: "bottom".into(),
                kind: fieldcraft_model::CouplingKind::Kinematic,
                dofs: fieldcraft_model::Dofs::all(),
            },
        )
        .unwrap();
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("couplings in 2D models"), "{e}");
    // A load with a Z component, and a rotation about a wrong axis, are refused by the check.
    let mut g = make();
    g.load("lift", Load::Gravity { acceleration: [0.0, 0.0, 1.0], set: None });
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("Z component"), "{e}");
    // No support: singular, naming a node and direction.
    let mut g = grid([2, 1], ElementKind::Quad4, |p| [p[0], p[1]]);
    g.define(STRESS, 1000.0, 0.3, None, full(), Procedure::Static {});
    g.edge_set("right", |p| near(p[0], 1.0));
    g.load("p", Load::Pressure { set: "right".into(), magnitude: 1.0 });
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("singular") && e.contains("node"), "{e}");
}

/// Give the material an expansion coefficient and heat every node by `dt` above the reference.
fn heat(g: &mut Grid, alpha: f64, dt: f64) {
    let mut m = g.model.material("Mat").unwrap().clone();
    m.thermal = Some(fieldcraft_model::Thermal {
        expansion: Some(fieldcraft_model::Directional::Isotropic(alpha)),
        reference_temperature: 20.0,
        ..Default::default()
    });
    g.model.replace_material("Mat", m).unwrap();
    let nodes: Vec<u32> = g.param.keys().copied().collect();
    g.model.add_set("hot", Set { nodes, ..Set::default() }).unwrap();
    g.load("heat", Load::Temperature { target: Target::Set("hot".into()), value: 20.0 + dt });
}

#[test]
fn thermal_expansion_in_every_theory() {
    // Uniform ΔT, held only by symmetry: plane stress and axisymmetric expand freely
    // (u = αΔT x, no stress; εzz or the hoop strain αΔT), plane strain holds εzz = 0, so
    // σzz = −EαΔT and the in-plane strain is (1 + ν)αΔT.
    let (e, nu, alpha, dt) = (2e5, 0.3, 1.2e-5, 80.0);
    for (kind, f, name) in variants() {
        for section in
            [SectionKind::PlaneStress { thickness: 0.5 }, SectionKind::PlaneStrain { thickness: 0.5 }, SectionKind::Axisymmetric { twist: false }]
        {
            let axisymmetric = matches!(section, SectionKind::Axisymmetric { .. });
            let mut g = grid([2, 2], kind, |p| [0.5 + 2.0 * p[0] + 0.2 * p[1], p[1]]);
            g.define(section, e, nu, None, f, Procedure::Static {});
            heat(&mut g, alpha, dt);
            g.symmetry("bottom", Symmetry::Y, |p| near(p[1], 0.0) && near(p[0], 0.0));
            if !axisymmetric {
                g.symmetry("left", Symmetry::X, |p| near(p[0], 0.0) && near(p[1], 0.0));
                let corner = g.nodes_where(|p| near(p[0], 1.0) && near(p[1], 0.0));
                g.model.add_set("roller", Set { nodes: corner, ..Set::default() }).unwrap();
                g.bc("roller", BoundaryCondition::Symmetry { target: Target::Set("roller".into()), plane: Symmetry::Y });
            }
            let r = g.solve();
            let plane_strain = matches!(section, SectionKind::PlaneStrain { .. });
            let strain = if plane_strain { (1.0 + nu) * alpha * dt } else { alpha * dt };
            for (l, i) in r.nodes.iter().zip(0..) {
                let x = g.model.node(*l).unwrap().xyz;
                let x0 = g.model.node(g.nodes_where(|p| near(p[0], 0.0) && near(p[1], 0.0))[0]).unwrap().xyz;
                // Axisymmetric: the radial displacement is αΔT r (no rigid radial motion).
                let ux = if axisymmetric { strain * x[0] } else { strain * (x[0] - x0[0]) };
                assert!((r.displacement[i][0] - ux).abs() < 1e-9, "{name} {section:?} node {l}: {:?}", r.displacement[i]);
                let uy = if axisymmetric { alpha * dt * x[1] } else { strain * x[1] };
                assert!((r.displacement[i][1] - uy).abs() < 1e-9, "{name} {section:?} node {l}: {:?}", r.displacement[i]);
            }
            for s in &r.stress {
                let zz = if plane_strain { -e * alpha * dt } else { 0.0 };
                assert!((s[0].abs() + s[1].abs() + s[3].abs()) < 1e-6 && (s[2] - zz).abs() < 1e-6, "{name} {section:?}: {s:?}");
            }
        }
    }
}

#[test]
fn a_plate_held_on_every_edge_carries_the_biaxial_thermal_stress() {
    // Plane stress, normal displacements held on all four edges: σxx = σyy = −EαΔT / (1 − ν).
    let (e, nu, alpha, dt) = (2e5, 0.3, 1.2e-5, 50.0);
    let want = -e * alpha * dt / (1.0 - nu);
    for (kind, f, name) in variants() {
        let mut g = grid([2, 2], kind, |p| [p[0], p[1]]);
        g.define(SectionKind::PlaneStress { thickness: 1.0 }, e, nu, None, f, Procedure::Static {});
        heat(&mut g, alpha, dt);
        g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("x1", Symmetry::X, |p| near(p[0], 1.0));
        g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("y1", Symmetry::Y, |p| near(p[1], 1.0));
        let r = g.solve();
        for s in &r.stress {
            assert!((s[0] - want).abs() < 1e-8 * want.abs() && (s[1] - want).abs() < 1e-8 * want.abs() && s[3].abs() < 1e-6, "{name}: {s:?}");
        }
    }
}

const TWIST: SectionKind = SectionKind::Axisymmetric { twist: true };

/// A shaft r ∈ [r0, 2], 0 ≤ y ≤ 5, held at y = 0 with the torque T on its end y = 5 (Saint-Venant:
/// u_z = −κ r z, κ = T / (G J), J = π (b⁴ − a⁴) / 2, τ_yz = −T r / J, τ_rθ = 0): the largest hoop
/// displacement error over κ b L, the largest shear stress error over T b / J, and the reaction
/// torque over −T.
fn shaft(kind: ElementKind, formulation: Formulation, n: [usize; 2], r0: f64) -> (f64, f64, f64) {
    let (young, nu, torque, b, length) = (1000.0, 0.25, 7.0, 2.0f64, 5.0);
    let shear = young / (2.0 * (1.0 + nu));
    let polar = PI * (b.powi(4) - r0.powi(4)) / 2.0;
    let kappa = torque / (shear * polar);
    let mut g = grid(n, kind, |p| [r0 + (b - r0) * p[0], length * p[1]]);
    g.define(TWIST, young, nu, None, formulation, Procedure::Static {});
    g.fixed("bottom", |p| near(p[1], 0.0));
    g.edge_set("top", |p| near(p[1], 1.0));
    g.load("torque", Load::Moment { target: Target::Set("top".into()), vector: [0.0, torque, 0.0], distribution: Distribution::Total });
    let r = g.solve();
    assert!(!r.warnings.iter().any(|w| w.contains("differ")), "{:?}", r.warnings);
    let (mut eu, mut es, mut reaction) = (0.0f64, 0.0f64, 0.0);
    for ((label, u), f) in r.nodes.iter().zip(&r.displacement).zip(&r.reaction) {
        let x = g.model.node(*label).unwrap().xyz;
        assert!(u[0] == 0.0 && u[1] == 0.0, "torsion moves nothing in the meridian plane: {u:?}");
        eu = eu.max((u[2] + kappa * x[0] * x[1]).abs() / (kappa * b * length));
        reaction += x[0] * f[2];
    }
    for el in &r.elements {
        for p in &el.points {
            es = es.max((p.stress[5] + torque * p.xyz[0] / polar).abs().max(p.stress[4].abs()) / (torque * b / polar));
        }
    }
    (eu, es, reaction / torque)
}

/// Saint-Venant torsion of a solid and a hollow shaft. Rectangular quad4 and quad8 (3 × 3) hold
/// u_θ = κ r z and integrate its forces exactly; tri6 and reduced quad8 hold it but their rules
/// (degree 2, 2 × 2) do not integrate ∂N/∂z r² exactly; tri3 does not hold it and converges at
/// second order. The reaction torque is exact on every element (a rigid rotation strains none).
#[test]
fn shafts_in_torsion_follow_saint_venant() {
    for r0 in [0.0, 1.0] {
        for (kind, formulation, name) in
            [(ElementKind::Quad4, full(), "quad4"), (ElementKind::Quad4, incompatible(), "quad4 incompatible"), (ElementKind::Quad8, full(), "quad8")]
        {
            let (eu, es, torque) = shaft(kind, formulation, [2, 4], r0);
            eprintln!("shaft r0 = {r0} {name}: u {eu:.1e}, stress {es:.1e}, torque {torque}");
            assert!(eu < 1e-10 && es < 1e-10 && (torque - 1.0).abs() < 1e-10, "{name} {r0}: {eu:e} {es:e} {torque}");
        }
        for (kind, formulation, name) in [(ElementKind::Tri6, full(), "tri6"), (ElementKind::Quad8, reduced(), "quad8 reduced")] {
            let (coarse, _, _) = shaft(kind, formulation, [2, 4], r0);
            let (eu, es, torque) = shaft(kind, formulation, [4, 8], r0);
            eprintln!("shaft r0 = {r0} {name}: u {coarse:.2e} -> {eu:.2e}, stress {es:.2e}, torque {torque}");
            assert!(eu < 5e-4 && eu < 0.3 * coarse && es < 1.2e-2 && (torque - 1.0).abs() < 1e-10, "{name} {r0}: {coarse:e} {eu:e} {es:e}");
        }
        let (coarse, _, _) = shaft(ElementKind::Tri3, full(), [2, 4], r0);
        let (eu, _, torque) = shaft(ElementKind::Tri3, full(), [4, 8], r0);
        eprintln!("shaft r0 = {r0} tri3: u {coarse:.2e} -> {eu:.2e}, torque {torque}");
        assert!(eu < 6e-2 && eu < 0.4 * coarse && (torque - 1.0).abs() < 1e-10, "tri3 {r0}: {coarse:e} {eu:e}");
    }
}

/// A tube a ≤ r ≤ b held at the bore, a hoop shear traction τ₀ on the outside: τ_rθ = τ₀ b² / r²,
/// u_θ = (τ₀ b² / 2G) r (1/a² − 1/r²). Returns the largest hoop displacement error over u_θ(b).
fn tube(kind: ElementKind, n: usize) -> f64 {
    let (young, nu, a, b, tau) = (1000.0, 0.25, 1.0, 2.0, 3.0);
    let shear = young / (2.0 * (1.0 + nu));
    let exact = |r: f64| tau * b * b / (2.0 * shear) * r * (1.0 / (a * a) - 1.0 / (r * r));
    let mut g = grid([n, 1], kind, |p| [a + (b - a) * p[0], 0.5 * p[1]]);
    g.define(TWIST, young, nu, None, full(), Procedure::Static {});
    g.fixed("bore", |p| near(p[0], 0.0));
    g.edge_set("outside", |p| near(p[0], 1.0));
    g.load("shear", Load::Traction { set: "outside".into(), vector: [0.0, 0.0, tau] });
    let r = g.solve();
    assert!(!r.warnings.iter().any(|w| w.contains("differ")), "{:?}", r.warnings);
    r.nodes.iter().zip(&r.displacement).map(|(l, u)| (u[2] - exact(g.model.node(*l).unwrap().xyz[0])).abs() / exact(b)).fold(0.0, f64::max)
}

/// The exact u_θ is not a polynomial: quad4 converges at second order and quad8 faster than
/// third; the triangles of these one-cell-high meshes get more skewed as the radial count
/// grows, and tri3 about halves its error per refinement.
#[test]
fn a_hoop_traction_twists_a_tube_about_its_bore() {
    let quad4 = (tube(ElementKind::Quad4, 8), tube(ElementKind::Quad4, 16));
    let quad8 = (tube(ElementKind::Quad8, 4), tube(ElementKind::Quad8, 8));
    let tri6 = tube(ElementKind::Tri6, 8);
    let tri3 = (tube(ElementKind::Tri3, 8), tube(ElementKind::Tri3, 16));
    eprintln!("tube: quad4 {quad4:?}, quad8 {quad8:?}, tri6 {tri6:e}, tri3 {tri3:?}");
    assert!(quad4.1 < 3e-4 && quad4.1 < 0.3 * quad4.0, "{quad4:?}");
    assert!(quad8.1 < 5e-6 && quad8.1 < 0.125 * quad8.0, "{quad8:?}");
    assert!(tri6 < 2e-4, "{tri6:e}");
    assert!(tri3.1 < 1.5e-3 && tri3.1 < 0.6 * tri3.0, "{tri3:?}");
}

/// The conical shaft (Timoshenko and Goodier, Theory of Elasticity, ch. 10, torsion of circular
/// shafts of variable diameter): apex at the origin, half angle α, ψ = c ρ⁻³ with ρ² = r² + z²,
/// u_θ = r ψ, c = −T / (2πG (2 − 3 cos α + cos³ α)); the conical surface is free. The exact u_θ
/// is prescribed on the ends z = 2 and z = 4. Returns the largest hoop displacement error over
/// the largest u_θ, and minus the reaction torque on the end z = 4 over T (the function returns Σ r·F_z / T).
fn cone(kind: ElementKind, formulation: Formulation, n: [usize; 2]) -> (f64, f64) {
    let (young, nu, torque, alpha, z1, z2) = (1000.0, 0.25, 7.0, 20.0f64.to_radians(), 2.0, 4.0);
    let shear = young / (2.0 * (1.0 + nu));
    let c = -torque / (2.0 * PI * shear * (2.0 - 3.0 * alpha.cos() + alpha.cos().powi(3)));
    let exact = |x: [f64; 3]| x[0] * c * (x[0] * x[0] + x[1] * x[1]).powf(-1.5);
    let mut g = grid(n, kind, |p| {
        let z = z1 + (z2 - z1) * p[1];
        [p[0] * z * alpha.tan(), z]
    });
    g.define(TWIST, young, nu, None, formulation, Procedure::Static {});
    for (i, label) in g.nodes_where(|p| near(p[1], 0.0) || near(p[1], 1.0)).into_iter().enumerate() {
        let u = exact(g.model.node(label).unwrap().xyz);
        let set = format!("end{i}");
        g.model.add_set(&set, Set { nodes: vec![label], ..Set::default() }).unwrap();
        g.bc(&set, BoundaryCondition::Displacement { target: Target::Set(set.clone()), values: [None, Some(0.0), Some(u), None, None, None] });
    }
    let r = g.solve();
    assert!(!r.warnings.iter().any(|w| w.contains("differ")), "{:?}", r.warnings);
    let top = g.nodes_where(|p| near(p[1], 1.0));
    let (mut eu, mut scale, mut reaction) = (0.0f64, 0.0f64, 0.0);
    for ((label, u), f) in r.nodes.iter().zip(&r.displacement).zip(&r.reaction) {
        let x = g.model.node(*label).unwrap().xyz;
        eu = eu.max((u[2] - exact(x)).abs());
        scale = scale.max(exact(x).abs());
        if top.contains(label) {
            reaction += x[0] * f[2];
        }
    }
    (eu / scale, reaction / torque)
}

#[test]
fn a_conical_shaft_in_torsion_matches_the_closed_form() {
    let (eu, torque) = cone(ElementKind::Quad8, full(), [4, 8]);
    eprintln!("cone quad8: u {eu:.2e}, torque {torque}");
    assert!(eu < 2e-4 && (torque - 1.0).abs() < 5e-5, "{eu:e} {torque}");
    let (eu, torque) = cone(ElementKind::Tri6, full(), [4, 8]);
    eprintln!("cone tri6: u {eu:.2e}, torque {torque}");
    assert!(eu < 1e-3 && (torque - 1.0).abs() < 3e-4, "{eu:e} {torque}");
    for (kind, name, limit, rate, moment) in [(ElementKind::Quad4, "quad4", 6e-4, 0.3, 2e-3), (ElementKind::Tri3, "tri3", 3e-3, 0.45, 2.5e-2)] {
        let (coarse, _) = cone(kind, full(), [4, 8]);
        let (eu, torque) = cone(kind, full(), [8, 16]);
        eprintln!("cone {name}: u {coarse:.2e} -> {eu:.2e}, torque {torque}");
        assert!(eu < limit && eu < rate * coarse && (torque - 1.0).abs() < moment, "{name}: {coarse:e} {eu:e} {torque}");
    }
}

/// Torsional vibration of a shaft held at one end: u_θ = r sin(k z), f₁ = √(G/ρ) / (4 L) at any
/// radius. With eight elements along the length the quadratic element is within 10⁻⁵ and the
/// linear one stiff by its dispersion error (k h)² / 24, k h = π / 16.
#[test]
fn torsional_frequency_of_a_shaft_held_at_one_end() {
    let (young, nu, rho, b, length) = (1000.0f64, 0.25, 3.0, 2.0, 5.0);
    let exact = (young / (2.0 * (1.0 + nu)) / rho).sqrt() / (4.0 * length);
    for (kind, name) in [(ElementKind::Quad8, "quad8"), (ElementKind::Quad4, "quad4")] {
        let mut g = grid([2, 8], kind, |p| [b * p[0], length * p[1]]);
        g.define(TWIST, young, nu, Some(rho), full(), Procedure::Frequency { modes: 1, min_hz: None, max_hz: None });
        g.fixed("bottom", |p| near(p[1], 0.0));
        // Hold the meridian motion, so the modes are the torsional ones.
        let nodes = g.nodes_where(|_| true);
        g.model.add_set("nodes", Set { nodes, ..Set::default() }).unwrap();
        g.bc(
            "meridian",
            BoundaryCondition::Displacement { target: Target::Set("nodes".into()), values: [Some(0.0), Some(0.0), None, None, None, None] },
        );
        let f = solve_frequency(&g.model, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
        let mass = rho * PI * b * b * length;
        assert!((f.total_mass - mass).abs() < 1e-12 * mass, "{} vs {mass}", f.total_mass);
        let error = f.modes[0].frequency / exact - 1.0;
        eprintln!("torsional frequency {name}: {} (exact {exact}), error {error:.3e}", f.modes[0].frequency);
        if kind == ElementKind::Quad8 {
            assert!(error.abs() < 1e-5, "{error:e}");
            // The mode: u_θ ∝ r sin(π z / 2L).
            let tip = f
                .nodes
                .iter()
                .position(|l| {
                    let x = g.model.node(*l).unwrap().xyz;
                    near(x[0], b) && near(x[1], length)
                })
                .unwrap();
            for (label, u) in f.nodes.iter().zip(&f.modes[0].shape) {
                let x = g.model.node(*label).unwrap().xyz;
                let want = x[0] / b * (PI * x[1] / (2.0 * length)).sin();
                assert!((u[2] / f.modes[0].shape[tip][2] - want).abs() < 1e-3 && u[0] == 0.0 && u[1] == 0.0, "{x:?}: {u:?}");
            }
        } else {
            let dispersion = (PI / 16.0f64).powi(2) / 24.0;
            assert!((error - dispersion).abs() < 1e-4, "{error:e} vs {dispersion:e}");
        }
    }
}

#[test]
fn twist_is_refused_where_it_has_no_formulation() {
    for (procedure, what) in [
        (Procedure::NonlinearStatic(fieldcraft_model::NonlinearStatic::default()), "nonlinear"),
        (Procedure::Buckle { modes: 1, shift: None }, "buckling"),
    ] {
        let mut g = grid([1, 2], ElementKind::Quad4, |p| [1.0 + p[0], p[1]]);
        g.define(TWIST, 1000.0, 0.25, None, full(), procedure.clone());
        g.fixed("bottom", |p| near(p[1], 0.0));
        g.edge_set("top", |p| near(p[1], 1.0));
        g.load("torque", Load::Moment { target: Target::Set("top".into()), vector: [0.0, 1.0, 0.0], distribution: Distribution::Total });
        let e = match procedure {
            Procedure::Buckle { .. } => solve_buckle(&g.model, None, &Limits::default()).map(|_| ()),
            _ => solve_nonlinear(&g.model, None, &Limits::default()).map(|_| ()),
        }
        .unwrap_err()
        .to_string();
        assert!(e.contains("not supported yet") && e.contains("twist") && e.contains(what), "{e}");
    }
}

/// Make the grid's section generalized plane strain of thickness `t` about reference point `RP`
/// at `rp`.
fn generalize(g: &mut Grid, t: f64, rp: [f64; 2], formulation: Formulation) {
    g.model.add_reference_point("RP", fieldcraft_model::ReferencePoint { xyz: [rp[0], rp[1], 0.0], label: 0 }).unwrap();
    let section = Section {
        set: "all".into(),
        material: "Mat".into(),
        kind: SectionKind::GeneralizedPlaneStrain { thickness: t },
        formulation,
        reference_point: Some("RP".into()),
    };
    g.model.replace_section("plane", section).unwrap();
}

/// Hold the in-plane rigid motions only: X and Y at the origin corner, Y at the corner (1, 0).
fn pin(g: &mut Grid) {
    g.symmetry("left", Symmetry::X, |p| near(p[0], 0.0) && near(p[1], 0.0));
    g.symmetry("bottom", Symmetry::Y, |p| near(p[0], 0.0) && near(p[1], 0.0));
    let corner = g.nodes_where(|p| near(p[0], 1.0) && near(p[1], 0.0));
    g.model.add_set("roller", Set { nodes: corner, ..Set::default() }).unwrap();
    g.bc("roller", BoundaryCondition::Symmetry { target: Target::Set("roller".into()), plane: Symmetry::Y });
}

fn reference(r: &StaticResult) -> [f64; 6] {
    r.reference_points.iter().find(|p| p.name == "RP").unwrap().displacement
}

/// A free prism under a uniform temperature rise in generalized plane strain: its ends move
/// apart, so it expands freely (u = αΔT x, εzz = αΔT, w = αΔT t) without stress, where plane
/// strain holds εzz and carries σzz = −EαΔT.
#[test]
fn a_free_prism_in_generalized_plane_strain_expands_without_stress() {
    let (e, nu, alpha, dt, t) = (2e5, 0.3, 1.2e-5, 80.0, 0.5);
    for (kind, f, name) in variants() {
        let mut g = grid([2, 2], kind, |p| [0.5 + 2.0 * p[0] + 0.2 * p[1], p[1]]);
        g.define(STRAIN, e, nu, None, f, Procedure::Static {});
        generalize(&mut g, t, [1.0, 0.4], f);
        heat(&mut g, alpha, dt);
        pin(&mut g);
        let r = g.solve();
        let x0 = g.model.node(g.nodes_where(|p| near(p[0], 0.0) && near(p[1], 0.0))[0]).unwrap().xyz;
        for (l, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*l).unwrap().xyz;
            let want = [alpha * dt * (x[0] - x0[0]), alpha * dt * x[1]];
            assert!((u[0] - want[0]).abs() < 1e-12 && (u[1] - want[1]).abs() < 1e-12, "{name} node {l}: {u:?} {want:?}");
        }
        for s in &r.stress {
            assert!(s.iter().all(|v| v.abs() < 1e-7 * e * alpha * dt), "{name}: {s:?}");
        }
        let q = reference(&r);
        eprintln!("free prism {name}: w {:.6e} (αΔT t = {:.6e}), θ {:.1e} {:.1e}", q[2], alpha * dt * t, q[3], q[4]);
        assert!((q[2] - alpha * dt * t).abs() < 1e-12 * alpha * dt * t && q[3].abs() < 1e-15 && q[4].abs() < 1e-15, "{name}: {q:?}");
        assert!(r.elements.iter().flat_map(|el| &el.points).all(|p| (p.strain[2] - alpha * dt).abs() < 1e-12), "{name}");
    }
}

/// An axial force N on a reference point at the centroid stretches the prism uniformly
/// (Saint-Venant tension of a free bar): σzz = N/A, εzz = N/(EA), the in-plane strains
/// −ν N/(EA), w = N t/(EA). On a reference point off the centroid by d the force is eccentric:
/// σzz = N/A + N d_y (y − y_c)/I_x + N d_x (x − x_c)/I_y, exact for the elements that hold the
/// anticlastic bending motion.
#[test]
fn an_axial_force_on_the_reference_point_is_tension_or_eccentric_tension() {
    let (e, nu, t, n) = (2e5, 0.3, 2.0, 500.0);
    let (b, h) = (2.0f64, 1.0f64);
    let (area, ix, iy) = (b * h, b * h.powi(3) / 12.0, h * b.powi(3) / 12.0);
    let c = [b / 2.0, h / 2.0];
    let load = |kind, f, rp: [f64; 2]| {
        let mut g = grid([2, 2], kind, |p| [b * p[0], h * p[1]]);
        g.define(STRAIN, e, nu, None, f, Procedure::Static {});
        generalize(&mut g, t, rp, f);
        pin(&mut g);
        g.load("N", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [0.0, 0.0, n], distribution: Distribution::Total });
        let r = g.solve();
        (g, r)
    };
    for (kind, f, name) in variants() {
        let (g, r) = load(kind, f, c);
        let ezz = n / (e * area);
        for s in &r.stress {
            assert!((s[2] - n / area).abs() < 1e-10 * n / area && s[0].abs() + s[1].abs() + s[3].abs() < 1e-10 * n / area, "{name}: {s:?}");
        }
        for (l, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*l).unwrap().xyz;
            assert!((u[0] + nu * ezz * x[0]).abs() < 1e-12 && (u[1] + nu * ezz * x[1]).abs() < 1e-12, "{name} node {l}: {u:?}");
        }
        let q = reference(&r);
        assert!((q[2] - ezz * t).abs() < 1e-10 * ezz * t && q[3].abs() < 1e-15 && q[4].abs() < 1e-15, "{name}: {q:?}");
        let rp = r.reference_points.iter().find(|p| p.name == "RP").unwrap();
        assert!(rp.reaction.iter().all(|v| *v == 0.0), "a free reference point has no reaction: {:?}", rp.reaction);
    }
    let rp = [-0.3, 2.5];
    let d = [rp[0] - c[0], rp[1] - c[1]];
    for (kind, f, name) in
        [(ElementKind::Quad8, full(), "quad8"), (ElementKind::Tri6, full(), "tri6"), (ElementKind::Quad4, incompatible(), "quad4 incompatible")]
    {
        let (_, r) = load(kind, f, rp);
        let peak = n / area + n * (d[1].abs() * h / 2.0 / ix + d[0].abs() * b / 2.0 / iy);
        for p in r.elements.iter().flat_map(|el| &el.points) {
            let want = n / area + n * d[1] * (p.xyz[1] - c[1]) / ix + n * d[0] * (p.xyz[0] - c[0]) / iy;
            assert!((p.stress[2] - want).abs() < 1e-9 * peak, "{name}: {} {want}", p.stress[2]);
            assert!(p.stress[0].abs() + p.stress[1].abs() + p.stress[3].abs() < 1e-9 * peak, "{name}: {:?}", p.stress);
        }
    }
}

/// Pure bending of a long rectangular prism b × h by moments on its reference point, about X
/// and about Y: Euler–Bernoulli's σzz = M y / I with the anticlastic in-plane motion
/// (u = −ν κ x y, v = ν κ (x² − y²) / 2 about the centroid) is exact for quadratic elements
/// (Timoshenko & Goodier 1970, §102), and the planes rotate by θ = M t / (E I).
#[test]
fn a_prism_in_pure_bending_follows_beam_theory() {
    let (e, nu, t, m) = (2e5, 0.3, 3.0, 40.0);
    let (b, h) = (2.0f64, 1.0f64);
    let (ix, iy) = (b * h.powi(3) / 12.0, h * b.powi(3) / 12.0);
    let c = [b / 2.0, h / 2.0];
    // Linear elements cannot hold the quadratic anticlastic motion: full quad4 shears
    // parasitically in its plane, tri3 is first order. Their bounds are the errors measured at
    // 16 × 8 (σzz 1.5·10⁻² and 1.7·10⁻², in-plane 5.1·10⁻² and 5.7·10⁻², θ 2.4·10⁻³ and
    // 7.0·10⁻³) rounded up, to catch a regression rather than to claim an order.
    for (kind, f, n, name, tolerance, in_plane) in [
        (ElementKind::Quad8, full(), [2, 2], "quad8", 1e-9, 1e-9),
        (ElementKind::Quad8, reduced(), [2, 2], "quad8 reduced", 1e-9, 1e-9),
        (ElementKind::Tri6, full(), [2, 2], "tri6", 1e-9, 1e-9),
        (ElementKind::Quad4, incompatible(), [8, 4], "quad4 incompatible", 1e-9, 1e-9),
        (ElementKind::Quad4, full(), [16, 8], "quad4", 0.02, 0.06),
        (ElementKind::Tri3, full(), [16, 8], "tri3", 0.02, 0.06),
    ] {
        // About X through the centroid, then about Y through a reference point off it.
        for (moment, rp) in [([m, 0.0, 0.0], c), ([0.0, m, 0.0], [0.0, 0.0])] {
            let mut g = grid(n, kind, |p| [b * p[0], h * p[1]]);
            g.define(STRAIN, e, nu, None, f, Procedure::Static {});
            generalize(&mut g, t, rp, f);
            pin(&mut g);
            g.load("M", Load::Moment { target: Target::ReferencePoint("RP".into()), vector: moment, distribution: Distribution::Total });
            let r = g.solve();
            let exact = |x: [f64; 3]| if moment[0] != 0.0 { m * (x[1] - c[1]) / ix } else { -m * (x[0] - c[0]) / iy };
            let peak = m * h / 2.0 / ix;
            let (mut ezz, mut eplane): (f64, f64) = (0.0, 0.0);
            for el in &r.elements {
                for p in &el.points {
                    ezz = ezz.max((p.stress[2] - exact(p.xyz)).abs() / peak);
                    eplane = eplane.max((p.stress[0].abs() + p.stress[1].abs() + p.stress[3].abs()) / peak);
                }
            }
            let q = reference(&r);
            let theta = if moment[0] != 0.0 { q[3] / (m * t / (e * ix)) } else { q[4] / (m * t / (e * iy)) } - 1.0;
            eprintln!("bending {name} {moment:?}: σzz error {ezz:.2e}, in-plane stress {eplane:.2e}, rotation error {theta:.2e}");
            assert!(ezz < tolerance && theta.abs() < tolerance && eplane < in_plane, "{name} {moment:?}: {ezz:e} {eplane:e} {theta:e}");
        }
    }
}

/// Lamé's thick cylinder a ≤ r ≤ b under internal pressure p with free ends (N = 0) and with
/// closed ends (the end caps' force N = p π a² on the section), in generalized plane strain:
/// σr, σθ = A ∓ B/r², σz = 0 or A, u_r = ((1 − ν) A r + (1 + ν) B / r) / E free and
/// ((1 − 2ν) A r + (1 + ν) B / r) / E closed, εz = −2νA/E or (1 − 2ν) A/E (Timoshenko & Goodier
/// 1970, §33). A quarter section: its reference point on the axis, its rotations held by
/// symmetry, and a quarter of the end force.
#[test]
fn lame_thick_cylinder_with_free_and_closed_ends() {
    let (a, b, p, young, nu, t) = (1.0f64, 2.0f64, 10.0, 1000.0, 0.3, 1.0);
    let big_a = p * a * a / (b * b - a * a);
    let big_b = p * a * a * b * b / (b * b - a * a);
    for closed in [false, true] {
        let sz = if closed { big_a } else { 0.0 };
        let ur = |r: f64| ((1.0 - nu) * big_a * r + (1.0 + nu) * big_b / r - nu * sz * r) / young;
        let ez = (sz - 2.0 * nu * big_a) / young;
        // εz balances the end force over the mesh's section, which quad4's straight edges make
        // smaller than the annulus by O(h²) (the quadratic elements' curved edges by far less).
        for (kind, formulation, n, name, axial) in [
            (ElementKind::Quad8, full(), [6, 8], "quad8", 1e-4),
            (ElementKind::Quad4, incompatible(), [12, 16], "quad4 incompatible", 1e-2),
            (ElementKind::Tri6, full(), [6, 8], "tri6", 1e-4),
        ] {
            let mut g = grid(n, kind, |q| {
                let (r, th) = (a + (b - a) * q[0], PI / 2.0 * q[1]);
                [r * th.cos(), r * th.sin()]
            });
            g.define(STRAIN, young, nu, None, formulation, Procedure::Static {});
            generalize(&mut g, t, [0.0, 0.0], formulation);
            g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
            g.symmetry("x0", Symmetry::X, |q| near(q[1], 1.0));
            g.bc(
                "planes",
                BoundaryCondition::Displacement {
                    target: Target::ReferencePoint("RP".into()),
                    values: [None, None, None, Some(0.0), Some(0.0), None],
                },
            );
            g.edge_set("bore", |q| near(q[0], 0.0));
            g.load("p", Load::Pressure { set: "bore".into(), magnitude: p });
            if closed {
                g.load(
                    "caps",
                    Load::Force {
                        target: Target::ReferencePoint("RP".into()),
                        vector: [0.0, 0.0, p * PI * a * a / 4.0],
                        distribution: Distribution::Total,
                    },
                );
            }
            let r = g.solve();
            let mut eu: f64 = 0.0;
            for (label, u) in r.nodes.iter().zip(&r.displacement) {
                let x = g.model.node(*label).unwrap().xyz;
                let rad = x[0].hypot(x[1]);
                eu = eu.max(((u[0] * x[0] + u[1] * x[1]) / rad - ur(rad)).abs() / ur(a));
            }
            let mut ez_err: f64 = 0.0;
            let mut sz_err: f64 = 0.0;
            for el in &r.elements {
                for q in &el.points {
                    ez_err = ez_err.max((q.strain[2] - ez).abs() / ez.abs());
                    // σz = E εz + ν (σr + σθ) carries the in-plane stresses' point errors.
                    sz_err = sz_err.max((q.stress[2] - sz).abs() / p);
                }
            }
            let w = reference(&r)[2];
            eprintln!(
                "lamé generalized {} {name}: u_r error {:.3}%, εz error {ez_err:.1e}, σz error {sz_err:.2e}, w {w:.6e} vs {:.6e}",
                if closed { "closed" } else { "free" },
                100.0 * eu,
                ez * t
            );
            assert!(eu < 0.01 && ez_err < axial && sz_err < 0.03 && (w - ez * t).abs() < axial * (ez * t).abs(), "{name} closed {closed}");
        }
    }
}

/// Displacement patch test: a linear in-plane field on the boundary of a distorted patch and a
/// prescribed axial motion w of the bounding planes give the exact constant strain and stress
/// inside (the constant states; the linear εzz of bending is the beam test's).
#[test]
fn generalized_plane_strain_patch_test() {
    let (young, nu, t) = (1000.0, 0.25, 0.8);
    let map = |p: [f64; 2]| {
        let b = (PI * p[0]).sin() * (PI * p[1]).sin();
        [1.0 + p[0] + 0.15 * b, p[1] - 0.1 * b]
    };
    let rp = [1.3, 0.4];
    let w = 4e-4;
    let field = |x: [f64; 3]| [1e-3 * x[0] + 2e-4 * x[1], 5e-4 * x[0] - 2e-3 * x[1]];
    let lambda = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = young / (2.0 * (1.0 + nu));
    for (kind, formulation, name) in variants() {
        let mut g = grid([2, 2], kind, map);
        g.define(STRAIN, young, nu, None, formulation, Procedure::Static {});
        generalize(&mut g, t, rp, formulation);
        let boundary = g.nodes_where(|p| near(p[0], 0.0) || near(p[0], 1.0) || near(p[1], 0.0) || near(p[1], 1.0));
        for (i, label) in boundary.into_iter().enumerate() {
            let u = field(g.model.node(label).unwrap().xyz);
            let set = format!("b{i}");
            g.model.add_set(&set, Set { nodes: vec![label], ..Set::default() }).unwrap();
            g.bc(
                &set,
                BoundaryCondition::Displacement { target: Target::Set(set.clone()), values: [Some(u[0]), Some(u[1]), None, None, None, None] },
            );
        }
        g.bc(
            "planes",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("RP".into()),
                values: [None, None, Some(w), Some(0.0), Some(0.0), None],
            },
        );
        let r = g.solve();
        let mut es: f64 = 0.0;
        for el in &r.elements {
            for p in &el.points {
                let e = [1e-3, -2e-3, w / t, 7e-4];
                let tr = e[0] + e[1] + e[2];
                let want = [lambda * tr + 2.0 * mu * e[0], lambda * tr + 2.0 * mu * e[1], lambda * tr + 2.0 * mu * e[2], mu * e[3]];
                for (got, want) in p.stress.iter().zip(&want) {
                    es = es.max((got - want).abs() / young);
                }
            }
        }
        eprintln!("generalized patch {name}: stress error {es:.1e}");
        assert!(es < 1e-14, "{name}: {es:e}");
    }
}

/// Holding the reference point is plane strain: the same displacements and stresses as a plane
/// strain model, statically and in the frequencies; freed, the frequencies can only drop (one
/// constraint less, the same mass).
#[test]
fn a_held_reference_point_is_plane_strain() {
    let (young, nu, rho, t) = (1000.0, 0.3, 2.0, 1.0);
    for (kind, f, name) in variants() {
        let make = |generalized: Option<bool>, procedure: Procedure| {
            let mut g = grid([3, 2], kind, |p| [2.0 * p[0] + 0.3 * p[1], p[1]]);
            g.define(SectionKind::PlaneStrain { thickness: t }, young, nu, Some(rho), f, procedure);
            if let Some(held) = generalized {
                generalize(&mut g, t, [0.7, 0.2], f);
                if held {
                    g.bc("planes", BoundaryCondition::Fixed { target: Target::ReferencePoint("RP".into()) });
                }
            }
            g.fixed("root", |p| near(p[0], 0.0));
            g
        };
        let mut plane = make(None, Procedure::Static {});
        let mut held = make(Some(true), Procedure::Static {});
        for g in [&mut plane, &mut held] {
            g.edge_set("tip", |p| near(p[0], 1.0));
            g.load("pull", Load::Traction { set: "tip".into(), vector: [3.0, -1.0, 0.0] });
        }
        let (rp, rh) = (plane.solve(), held.solve());
        let scale = rp.displacement.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        for (a, b) in rp.displacement.iter().flatten().zip(rh.displacement.iter().flatten()) {
            assert!((a - b).abs() < 1e-12 * scale, "{name}: {a} {b}");
        }
        for (a, b) in rp.stress.iter().flatten().zip(rh.stress.iter().flatten()) {
            assert!((a - b).abs() < 1e-10 * 3.0, "{name}: {a} {b}");
        }
        let freq = |g: Grid| {
            let f = solve_frequency(&g.model, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
            f.modes.iter().map(|m| m.frequency).collect::<Vec<_>>()
        };
        let modes = Procedure::Frequency { modes: 4, min_hz: None, max_hz: None };
        let (fp, fh, ff) = (freq(make(None, modes.clone())), freq(make(Some(true), modes.clone())), freq(make(Some(false), modes)));
        eprintln!("frequencies {name}: plane strain {fp:?}, held {fh:?}, free {ff:?}");
        for ((p, h), free) in fp.iter().zip(&fh).zip(&ff) {
            assert!((p - h).abs() < 1e-9 * p, "{name}: {p} {h}");
            assert!(*free <= p * (1.0 + 1e-12), "{name}: {free} > {p}");
        }
    }
}

/// What generalized plane strain refuses: buckling steps, and a load on its reference point in a
/// direction it does not have.
#[test]
fn generalized_plane_strain_is_refused_where_it_has_no_formulation() {
    {
        let (procedure, what) = (Procedure::Buckle { modes: 1, shift: None }, "buckling");
        let mut g = grid([1, 2], ElementKind::Quad4, |p| [p[0], p[1]]);
        g.define(STRAIN, 1000.0, 0.25, None, full(), procedure.clone());
        generalize(&mut g, 1.0, [0.5, 0.5], full());
        g.fixed("bottom", |p| near(p[1], 0.0));
        g.load("N", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::Total });
        let e = match procedure {
            Procedure::Buckle { .. } => solve_buckle(&g.model, None, &Limits::default()).map(|_| ()),
            _ => solve_nonlinear(&g.model, None, &Limits::default()).map(|_| ()),
        }
        .unwrap_err()
        .to_string();
        assert!(e.contains("not supported yet") && e.contains("generalized plane strain") && e.contains(what), "{e}");
    }
    let mut g = grid([1, 1], ElementKind::Quad4, |p| [p[0], p[1]]);
    g.define(STRAIN, 1000.0, 0.25, None, full(), Procedure::Static {});
    generalize(&mut g, 1.0, [0.5, 0.5], full());
    pin(&mut g);
    g.load("side", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total });
    let e = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("load `side`") && e.contains("axial force along Z"), "{e}");
}

/// The closed form of a uniaxial stretch λ of a decoupled Mooney–Rivlin bar (c01 = 0: neo-Hookean)
/// with lateral stretch l and the Cauchy stresses (lateral zero, axial): (l, σzz).
fn uniaxial(c10: f64, c01: f64, kappa: f64, lambda: f64) -> (f64, f64) {
    let sigma = |l: f64| -> (f64, f64) {
        let j = lambda * l * l;
        let s = j.powf(-2.0 / 3.0);
        let (bt, bz) = (s * l * l, s * lambda * lambda);
        let a = c10 + c01 * (2.0 * bt + bz);
        let t = |b: f64| a * b - c01 * b * b;
        let mean = (2.0 * t(bt) + t(bz)) / 3.0;
        ((2.0 / j) * (t(bt) - mean) + kappa * (j - 1.0), (2.0 / j) * (t(bz) - mean) + kappa * (j - 1.0))
    };
    let (mut lo, mut hi) = if lambda < 1.0 { (1.0f64, 2.0f64) } else { (0.3f64, 1.0f64) };
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if sigma(mid).0 < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let l = 0.5 * (lo + hi);
    (l, sigma(l).1)
}

/// A quarter prism 10 × 5 of the grid, its section generalized plane strain of thickness `t`
/// about the origin, with the hyperelastic law `option` and the stretch `lambda` prescribed on
/// its reference point's Uz.
fn stretched_prism(kind: ElementKind, f: Formulation, option: Option<Hyperelastic>, lambda: f64, t: f64, procedure: Procedure) -> Grid {
    let mut g = grid([2, 2], kind, |p| [10.0 * p[0], 5.0 * p[1]]);
    g.define(STRAIN, 10.0, 0.3, None, f, procedure);
    g.model
        .replace_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 10.0, poisson: 0.3 }), hyperelastic: option, ..Material::default() },
        )
        .unwrap();
    generalize(&mut g, t, [0.0, 0.0], f);
    g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    g.bc(
        "pull",
        BoundaryCondition::Displacement {
            target: Target::ReferencePoint("RP".into()),
            values: [None, None, Some((lambda - 1.0) * t), Some(0.0), Some(0.0), None],
        },
    );
    g
}

fn solve_nonlinear_grid(g: &Grid) -> StaticResult {
    solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap()
}

/// A hyperelastic prism stretched along its axis through its reference point: axial force, lateral stretch, stress and strain of the closed form at four stretches.
#[test]
fn a_prism_in_generalized_plane_strain_stretches_as_the_closed_form() {
    let (young, nu, t, area) = (10.0f64, 0.3f64, 2.0f64, 50.0f64);
    let mu = young / (2.0 * (1.0 + nu));
    let kappa = young / (3.0 * (1.0 - 2.0 * nu));
    let (l, s) = uniaxial(mu / 2.0, 0.0, kappa, 2.0);
    assert!((l / 0.8131437194272214 - 1.0).abs() < 1e-12 && (s / 8.060135422196785 - 1.0).abs() < 1e-12, "{l} {s}");
    assert!((s * l * l * area / 266.469168579071 - 1.0).abs() < 1e-12);
    let (l, s) = uniaxial(mu / 2.0 - 0.5, 0.5, kappa, 2.0);
    assert!((l / 0.8047991159933897 - 1.0).abs() < 1e-12 && (s / 7.385080855187076 - 1.0).abs() < 1e-12, "{l} {s}");
    assert!((s * l * l * area / 239.1664406173276 - 1.0).abs() < 1e-12);
    let (l, s) = uniaxial(mu / 2.0, 0.0, kappa, 1.5);
    assert!((s * l * l * area / 169.1985831182756 - 1.0).abs() < 1e-12);

    let kinds = [
        (ElementKind::Quad8, full(), "quad8"),
        (ElementKind::Quad8, reduced(), "quad8 reduced"),
        (ElementKind::Quad4, full(), "quad4"),
        (ElementKind::Quad4, incompatible(), "quad4 incompatible"),
        (ElementKind::Tri6, full(), "tri6"),
        (ElementKind::Tri3, full(), "tri3"),
    ];
    let laws = [
        (Hyperelastic::NeoHookean {}, mu / 2.0, 0.0, "neo-Hookean"),
        (Hyperelastic::MooneyRivlin { c01: 0.5 }, mu / 2.0 - 0.5, 0.5, "Mooney–Rivlin"),
    ];
    for (kind, f, _name) in kinds {
        for (option, c10, c01, law) in laws {
            for lambda in [1.1, 1.25, 1.5, 2.0] {
                let g = stretched_prism(kind, f, Some(option), lambda, t, Procedure::NonlinearStatic(NonlinearStatic::default()));
                let r = solve_nonlinear_grid(&g);
                let (l, sz) = uniaxial(c10, c01, kappa, lambda);
                let n_axial = sz * l * l * area;
                let what = format!("{law} {kind:?} λ {lambda}");
                let rp = r.reference_points.iter().find(|p| p.name == "RP").unwrap();
                let close = |a: f64, b: f64| (a - b).abs() <= 1e-6 * b.abs();
                assert!(close(rp.reaction[2], n_axial), "{what}: N {} vs {n_axial}", rp.reaction[2]);
                assert!(rp.displacement[2] == (lambda - 1.0) * t, "{what}: w {}", rp.displacement[2]);
                assert!(close(rp.reaction[3], n_axial * 2.5 * l), "{what}: Mx {} vs {}", rp.reaction[3], n_axial * 2.5 * l);
                assert!(close(rp.reaction[4], -n_axial * 5.0 * l), "{what}: My {} vs {}", rp.reaction[4], -n_axial * 5.0 * l);
                let corner = at(&r, g.nodes_where(|p| near(p[0], 1.0) && near(p[1], 1.0))[0]);
                let u = r.displacement[corner];
                assert!(close(u[0], 10.0 * (l - 1.0)) && close(u[1], 5.0 * (l - 1.0)), "{what}: corner {u:?}");
                for p in r.elements.iter().flat_map(|el| &el.points) {
                    assert!(close(p.stress[2], sz), "{what}: σzz {} vs {sz}", p.stress[2]);
                    assert!(close(p.strain[2], lambda.ln()), "{what}: εzz {} vs {}", p.strain[2], lambda.ln());
                    assert!(p.stress[0].abs() + p.stress[1].abs() + p.stress[3].abs() < 1e-6 * sz, "{what}: {:?}", p.stress);
                }
            }
        }
    }
}

/// The semi-inverse flexure of a block of thickness h at curvature k (Rivlin 1949; Ogden 1997, §5.2.4):
/// the fibre radius r0 at Y = 0 and the moment per unit width M = ∫ P₂ r dY, for the material `m`.
/// The shooting on r0 starts at `r0_guess`.
fn flexure(m: &MaterialModel, k: f64, h: f64, r0_guess: f64) -> (f64, f64) {
    // P₁, P₂ and dP₁/dl₁ at the stretches l1 (along Y) and l2 = k r (along Z).
    let stresses = |l1: f64, l2: f64| {
        let r = m.response(&[[1.0, 0.0, 0.0], [0.0, l1, 0.0], [0.0, 0.0, l2]], None, &[], &mut []).unwrap();
        (r.stress[1] / l1, r.stress[2] / l2, (r.tangent[1][1] + r.stress[1]) / (l1 * l1))
    };
    let l1_of = |p1: f64, l2: f64, guess: f64| {
        let mut l1 = guess;
        for _ in 0..60 {
            let (q1, _, dq1) = stresses(l1, l2);
            let step = (q1 - p1) / dq1;
            l1 -= step;
            if step.abs() <= 1e-15 * l1 {
                break;
            }
        }
        l1
    };
    // The state (r, P₁, M) with r′ = l₁, P₁′ = k P₂, M′ = P₂ r; `guess` carries the last stretch.
    let rhs = |r: f64, p1: f64, guess: &mut f64| {
        let l1 = l1_of(p1, k * r, *guess);
        *guess = l1;
        let (_, p2, _) = stresses(l1, k * r);
        (l1, k * p2, p2 * r)
    };
    let integrate = |r0: f64| -> (f64, f64) {
        const STEPS: usize = 4000;
        let dy = h / STEPS as f64;
        let mut guess = 1.0 / (k * r0);
        let (mut r, mut p1, mut mo) = (r0, 0.0, 0.0);
        for _ in 0..STEPS {
            let a = rhs(r, p1, &mut guess);
            let b = rhs(r + 0.5 * dy * a.0, p1 + 0.5 * dy * a.1, &mut guess);
            let c = rhs(r + 0.5 * dy * b.0, p1 + 0.5 * dy * b.1, &mut guess);
            let d = rhs(r + dy * c.0, p1 + dy * c.1, &mut guess);
            r += dy / 6.0 * (a.0 + 2.0 * b.0 + 2.0 * c.0 + d.0);
            p1 += dy / 6.0 * (a.1 + 2.0 * b.1 + 2.0 * c.1 + d.1);
            mo += dy / 6.0 * (a.2 + 2.0 * b.2 + 2.0 * c.2 + d.2);
        }
        (p1, mo)
    };
    // Secant on r0 for P₁(h) = 0.
    let (mut x0, mut x1) = (r0_guess, r0_guess * (1.0 + 1e-4));
    let (mut f0, mut f1) = (integrate(x0).0, integrate(x1).0);
    for _ in 0..60 {
        let x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
        let done = (x2 - x1).abs() <= 1e-15 * x1;
        x0 = x1;
        f0 = f1;
        x1 = x2;
        if done {
            break;
        }
        f1 = integrate(x1).0;
    }
    (x1, integrate(x1).1)
}

/// Rivlin's closed-form moment per unit width of the flexure of a block into a ring sector (incompressible).
fn rivlin(mu: f64, k: f64, h: f64) -> f64 {
    let la2 = -k * h + (k * k * h * h + 1.0).sqrt();
    let (la, lb) = (la2.sqrt(), 1.0 / la2.sqrt());
    let f = |l: f64| l.powi(4) / 4.0 + l.ln() - l * l;
    -(mu / (2.0 * k * k)) * ((f(lb) - f(la)) - (la2 + 1.0 / la2 - 2.0) * (lb * lb - la2) / 2.0)
}

/// A block bent between its bounding planes at k h = 1: moment and axial motion converge at order 4 to the semi-inverse solution (the fibre stretch is taken at the current position).
#[test]
fn a_strip_in_generalized_plane_strain_bends_as_a_ring_sector() {
    let (young, nu, t, h, width, theta) = (10.0f64, 0.3f64, 5.0f64, 10.0f64, 2.5f64, 0.5f64);
    let k = theta / t;
    let mu = young / (2.0 * (1.0 + nu));
    let kappa = young / (3.0 * (1.0 - 2.0 * nu));
    // The shooting's start: r0 = λ_a / k with λ_a² = −kh + √(k²h² + 1) (Rivlin's limit).
    let guess = (-k * h + (k * k * h * h + 1.0).sqrt()).sqrt() / k;
    let (r0, m_per_width) = flexure(&MaterialModel::NeoHookean { shear: mu, bulk: kappa }, k, h, guess);
    assert!((width * m_per_width / 177.42288129219 - 1.0).abs() < 1e-10, "{}", width * m_per_width);
    assert!(((theta * r0 - t) / -1.9139680328076 - 1.0).abs() < 1e-10, "{}", theta * r0 - t);
    let (_, m_stiff) = flexure(&MaterialModel::NeoHookean { shear: mu, bulk: 1e4 * mu }, k, h, r0);
    let riv = rivlin(mu, k, h);
    assert!((m_stiff / riv - 1.0).abs() < 2e-4, "{m_stiff} vs {riv}");

    // Relative errors of the reaction moment M_x and of the fibre's axial motion w at ny cells.
    let error = |ny: usize| -> (f64, f64) {
        let mut g = grid([1, ny], ElementKind::Quad8, |p| [width * p[0], 10.0 * p[1]]);
        let tight = Tolerances { force: 1e-10, displacement: 1e-10, energy: 1e-20 };
        g.define(STRAIN, young, nu, None, full(), Procedure::NonlinearStatic(NonlinearStatic { tolerances: tight, ..NonlinearStatic::default() }));
        g.model
            .replace_material(
                "Mat",
                Material {
                    elastic: Some(Elastic::Isotropic { young, poisson: nu }),
                    hyperelastic: Some(Hyperelastic::NeoHookean {}),
                    ..Material::default()
                },
            )
            .unwrap();
        generalize(&mut g, t, [0.0, 0.0], full());
        g.symmetry("width", Symmetry::X, |_| true);
        g.symmetry("base", Symmetry::Y, |p| near(p[1], 0.0));
        g.bc(
            "bend",
            BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values: [None, None, None, Some(theta), Some(0.0), None] },
        );
        let r = solve_nonlinear_grid(&g);
        let rp = r.reference_points.iter().find(|p| p.name == "RP").unwrap();
        assert!(rp.reaction[2] == 0.0, "the free axial motion carries no reaction: {}", rp.reaction[2]);
        (rp.reaction[3] / 177.42288129219 - 1.0, rp.displacement[2] / -1.9139680328076 - 1.0)
    };
    let (e8, _) = error(8);
    let (e16, w16) = error(16);
    assert!(e16.abs() <= 1e-5 && e8.abs() / e16.abs() >= 2f64.powf(3.5), "moment errors {e8} {e16}");
    assert!(w16.abs() <= 1e-5, "w error {w16}");
}

/// A small axial force and moment on a reference point: the nonlinear generalized plane strain result is the linear one to first order in the strain.
#[test]
fn a_small_load_in_a_nonlinear_step_is_the_linear_result() {
    let (e, nu, t, b, h) = (2e5, 0.3, 2.0, 2.0, 1.0);
    let area = b * h;
    let force = 1e-7 * e * area;
    let run = |procedure: Procedure| {
        let mut g = grid([2, 2], ElementKind::Quad8, |p| [b * p[0], h * p[1]]);
        g.define(STRAIN, e, nu, None, full(), procedure);
        generalize(&mut g, t, [1.0, 0.5], full());
        pin(&mut g);
        g.load("N", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [0.0, 0.0, force], distribution: Distribution::Total });
        g.load("M", Load::Moment { target: Target::ReferencePoint("RP".into()), vector: [0.004, -0.004, 0.0], distribution: Distribution::Total });
        g
    };
    // Default tolerances and increments: a force tolerance below the residual's resolution
    // (about 2e-9 of the force scale here) could not be met in double precision.
    let linear = run(Procedure::Static {}).solve();
    let nonlinear = solve_nonlinear_grid(&run(Procedure::NonlinearStatic(NonlinearStatic::default())));
    let scale = linear.displacement.iter().flatten().chain(&reference(&linear)[2..5]).fold(0.0f64, |m, v| m.max(v.abs()));
    let nl_rp = nonlinear.reference_points.iter().find(|p| p.name == "RP").unwrap();
    let lin_rp = reference(&linear);
    let mut worst: f64 = 0.0;
    for (a, b) in nonlinear.displacement.iter().flatten().zip(linear.displacement.iter().flatten()) {
        worst = worst.max((a - b).abs());
    }
    for (a, b) in nl_rp.displacement.iter().zip(&lin_rp).skip(2).take(3) {
        worst = worst.max((a - b).abs());
    }
    assert!(worst <= 1e-5 * scale, "{worst} against {scale}");
}

/// With its reference point held a generalized plane strain model takes the Newton iterations of plane strain and gives the same displacements and stresses.
#[test]
fn a_held_reference_point_is_plane_strain_in_a_nonlinear_step() {
    let (young, nu, t) = (10.0, 0.3, 1.0);
    let make = |generalized: bool| {
        let mut g = grid([3, 2], ElementKind::Quad8, |p| [2.0 * p[0] + 0.3 * p[1], p[1]]);
        let nonlinear = Procedure::NonlinearStatic(NonlinearStatic::default());
        g.define(SectionKind::PlaneStrain { thickness: t }, young, nu, None, full(), nonlinear);
        g.model
            .replace_material(
                "Mat",
                Material {
                    elastic: Some(Elastic::Isotropic { young, poisson: nu }),
                    hyperelastic: Some(Hyperelastic::NeoHookean {}),
                    ..Material::default()
                },
            )
            .unwrap();
        if generalized {
            generalize(&mut g, t, [0.7, 0.2], full());
            g.bc("planes", BoundaryCondition::Fixed { target: Target::ReferencePoint("RP".into()) });
        }
        g.fixed("root", |p| near(p[0], 0.0));
        let tip = g.nodes_where(|p| near(p[0], 1.0));
        g.model.add_set("tip", Set { nodes: tip, ..Set::default() }).unwrap();
        g.load("pull", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.2, 0.0], distribution: Distribution::Total });
        g
    };
    let a = solve_nonlinear_grid(&make(false));
    let b = solve_nonlinear_grid(&make(true));
    let (ia, ib) = (a.nonlinear.as_ref().unwrap().iterations, b.nonlinear.as_ref().unwrap().iterations);
    eprintln!("held reference: plane strain {ia} iterations, generalized {ib}");
    assert_eq!(ia, ib, "the Newton iterations of plane strain and of the held generalized section");
    assert!(a.displacement == b.displacement, "displacements");
    assert!(a.stress == b.stress, "stresses");
    let rp = b.reference_points.iter().find(|p| p.name == "RP").unwrap();
    assert!(rp.reaction[2] != 0.0, "the held planes carry the axial stress: {:?}", rp.reaction);
}

/// The lateral and axial stretches of a decoupled neo-Hookean prism with Cauchy stresses (−p, −p, 0). The mean stress
/// −2p/3 = κ (J − 1) gives J; with the isochoric axial stretch a, the axial deviator 2p/3 = (2/3)(μ/J)(a² − 1/a) gives a.
fn squeezed(mu: f64, kappa: f64, p: f64) -> (f64, f64) {
    let j = 1.0 - 2.0 * p / (3.0 * kappa);
    let (mut lo, mut hi) = (1.0f64, 3.0f64);
    for _ in 0..200 {
        let a = 0.5 * (lo + hi);
        if mu / j * (a * a - 1.0 / a) < p {
            lo = a;
        } else {
            hi = a;
        }
    }
    let a = 0.5 * (lo + hi);
    (j.cbrt() / a.sqrt(), j.cbrt() * a)
}

/// A pressure round a prism whose ends are free to move apart: the uniform state (−p, −p, 0) of the closed form. A pressure
/// on the unstretched thickness would leave p/λz.
#[test]
fn a_prism_under_lateral_pressure_lengthens_as_the_closed_form() {
    let (young, nu, t, p) = (10.0f64, 0.3f64, 2.0f64, 1.0f64);
    let (mu, kappa) = (young / (2.0 * (1.0 + nu)), young / (3.0 * (1.0 - 2.0 * nu)));
    let (l, lz) = squeezed(mu, kappa, p);
    assert!(lz > 1.04, "the ends move apart: {lz}");
    let tight = NonlinearStatic { tolerances: Tolerances { force: 1e-8, displacement: 1e-7, energy: 1e-14 }, ..NonlinearStatic::default() };
    for (kind, f) in [
        (ElementKind::Quad8, full()),
        (ElementKind::Quad8, reduced()),
        (ElementKind::Quad4, full()),
        (ElementKind::Quad4, incompatible()),
        (ElementKind::Tri6, full()),
        (ElementKind::Tri3, full()),
    ] {
        let mut g = stretched_prism(kind, f, Some(Hyperelastic::NeoHookean {}), 1.0, t, Procedure::NonlinearStatic(tight.clone()));
        let planes =
            BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values: [None, None, None, Some(0.0), Some(0.0), None] };
        g.model.replace_boundary_condition("pull", planes).unwrap();
        g.edge_set("side", |q| near(q[0], 1.0));
        g.edge_set("top", |q| near(q[1], 1.0));
        g.load("side", Load::Pressure { set: "side".into(), magnitude: p });
        g.load("top", Load::Pressure { set: "top".into(), magnitude: p });
        let r = solve_nonlinear_grid(&g);
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-6 * b.abs();
        let rp = r.reference_points.iter().find(|q| q.name == "RP").unwrap();
        assert!(close(rp.displacement[2], (lz - 1.0) * t), "{kind:?}: w {} vs {}", rp.displacement[2], (lz - 1.0) * t);
        let u = r.displacement[at(&r, g.nodes_where(|q| near(q[0], 1.0) && near(q[1], 1.0))[0])];
        assert!(close(u[0], 10.0 * (l - 1.0)) && close(u[1], 5.0 * (l - 1.0)), "{kind:?}: corner {u:?}");
        for q in r.elements.iter().flat_map(|e| &e.points) {
            assert!(close(q.stress[0], -p) && close(q.stress[1], -p) && q.stress[2].abs() < 1e-6 * p, "{kind:?}: {:?}", q.stress);
        }
    }
}

/// A strip bent between its bounding planes into a sector, with a pressure on its inner face: the pressure acts on the arc
/// t λz of that face, and the sector is in radial balance, N θ = R + p b t λz with the axial force N and the outer face's
/// reaction R, whatever the mesh.
#[test]
fn a_bent_strip_under_pressure_balances() {
    let (t, b, h, p, w, theta) = (5.0f64, 2.5f64, 10.0f64, 0.5f64, 0.5f64, 0.3f64);
    let mut g = grid([1, 4], ElementKind::Quad8, |q| [b * q[0], h * q[1]]);
    let tight = NonlinearStatic { tolerances: Tolerances { force: 1e-9, displacement: 1e-7, energy: 1e-14 }, ..NonlinearStatic::default() };
    g.define(STRAIN, 10.0, 0.3, None, full(), Procedure::NonlinearStatic(tight));
    let elastic = Some(Elastic::Isotropic { young: 10.0, poisson: 0.3 });
    g.model.replace_material("Mat", Material { elastic, hyperelastic: Some(Hyperelastic::NeoHookean {}), ..Material::default() }).unwrap();
    generalize(&mut g, t, [0.0, 0.0], full());
    g.symmetry("width", Symmetry::X, |_| true);
    g.symmetry("outer", Symmetry::Y, |q| near(q[1], 1.0));
    g.bc(
        "bend",
        BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values: [None, None, Some(w), Some(theta), Some(0.0), None] },
    );
    g.edge_set("inner", |q| near(q[1], 0.0));
    g.load("p", Load::Pressure { set: "inner".into(), magnitude: p });
    let r = solve_nonlinear_grid(&g);
    let inner = r.displacement[at(&r, g.nodes_where(|q| near(q[0], 0.0) && near(q[1], 0.0))[0])][1];
    let push = p * b * (t + w + theta * inner);
    assert!((push / (p * b * t) - 1.0).abs() > 0.05, "the stretch of the loaded face matters: {push}");
    assert!((r.applied_total[1] - push).abs() < 1e-9 * push, "applied {:?} vs {push}", r.applied_total);
    let reaction: f64 = g.nodes_where(|q| near(q[1], 1.0)).iter().map(|n| r.reaction[at(&r, *n)][1]).sum();
    let axial = r.reference_points.iter().find(|q| q.name == "RP").unwrap().reaction[2];
    assert!((axial * theta - (reaction + push)).abs() < 1e-6 * push, "{axial} θ vs {reaction} + {push}");
}

/// Two blocks of one generalized plane strain section, meshed 3 and 2 elements wide, squeezed together with their sides held
/// and their ends free: one prism with the stretches (1, λ, l) and no axial stress, whose contact passes −σyy on the current
/// area 10 · t l. A contact on the unstretched thickness would miss the factor l. (Free sides would leave the two blocks'
/// corners level on the interface, where the overlap has a kink.)
#[test]
fn blocks_in_generalized_plane_strain_press_as_one_prism() {
    let (young, nu, t, squeeze) = (10.0f64, 0.3f64, 2.0f64, 1.5f64);
    let (mu, kappa) = (young / (2.0 * (1.0 + nu)), young / (3.0 * (1.0 - 2.0 * nu)));
    // The neo-Hookean Cauchy stresses at the stretches (1, λ, l); l is where the axial one vanishes.
    let stresses = |l: f64| {
        let squares = [1.0, (1.0 - squeeze / 10.0).powi(2), l * l];
        let j = (1.0 - squeeze / 10.0) * l;
        let mean = squares.iter().sum::<f64>() / 3.0;
        squares.map(|b| mu * j.powf(-5.0 / 3.0) * (b - mean) + kappa * (j - 1.0))
    };
    let (mut lo, mut hi) = (1.0f64, 2.0f64);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if stresses(mid)[2] < 0.0 { lo = mid } else { hi = mid }
    }
    let l = 0.5 * (lo + hi);
    let [side, stress, _] = stresses(l);
    assert!(l > 1.04 && stress < 0.0, "the prism lengthens: {l} {stress}");
    let mut g = Grid { model: Model::default(), param: BTreeMap::new() };
    for (block, wide) in [(0u32, 3u32), (1, 2)] {
        let label = |i: u32, j: u32| 100 * block + 1 + i + (wide + 1) * j;
        for j in 0..=2 {
            for i in 0..=wide {
                let p = [f64::from(i) / f64::from(wide), 0.5 * f64::from(block) + 0.25 * f64::from(j)];
                g.model.set_node(label(i, j), [10.0 * p[0], 10.0 * p[1], 0.0]).unwrap();
                g.param.insert(label(i, j), p);
            }
        }
        for j in 0..2 {
            for i in 0..wide {
                let nodes = vec![label(i, j), label(i + 1, j), label(i + 1, j + 1), label(i, j + 1)];
                g.model.set_element(100 * block + 1 + i + wide * j, ElementKind::Quad4, nodes).unwrap();
            }
        }
    }
    let tight = NonlinearStatic { tolerances: Tolerances { force: 1e-8, displacement: 1e-7, energy: 1e-14 }, ..NonlinearStatic::default() };
    g.define(STRAIN, young, nu, None, full(), Procedure::NonlinearStatic(tight));
    let elastic = Some(Elastic::Isotropic { young, poisson: nu });
    g.model.replace_material("Mat", Material { elastic, hyperelastic: Some(Hyperelastic::NeoHookean {}), ..Material::default() }).unwrap();
    generalize(&mut g, t, [0.0, 0.0], full());
    let (upper, lower): (Vec<_>, Vec<_>) = g.edges_where(|p| near(p[1], 0.5)).into_iter().partition(|e| e.element > 100);
    g.model.add_set("upper", Set { edges: upper, ..Set::default() }).unwrap();
    g.model.add_set("lower", Set { edges: lower, ..Set::default() }).unwrap();
    let surfaces = fieldcraft_model::ContactSurfaces::Pair { main: "lower".into(), secondary: "upper".into() };
    g.model.add_contact("touch", fieldcraft_model::Contact::new(surfaces)).unwrap();
    g.symmetry("sides", Symmetry::X, |_| true);
    g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    let top = g.nodes_where(|p| near(p[1], 1.0));
    g.model.add_set("top", Set { nodes: top, ..Set::default() }).unwrap();
    let down = [None, Some(-squeeze), None, None, None, None];
    g.bc("squeeze", BoundaryCondition::Displacement { target: Target::Set("top".into()), values: down });
    let level = [None, None, None, Some(0.0), Some(0.0), None];
    g.bc("level", BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values: level });
    let r = solve_nonlinear_grid(&g);

    // The gaps the augmentation leaves enter the forces with finite sliding (tests/contact.rs has the same bound).
    let close = |a: f64, b: f64, scale: f64| (a - b).abs() < 1e-4 * scale;
    let force = -stress * 10.0 * (t * l);
    let contact = &r.contacts[0];
    assert!(close(contact.normal_force, force, force), "contact force {} vs {force}", contact.normal_force);
    assert!(contact.pressure.iter().all(|p| close(*p, -stress, -stress)), "{:?} vs {}", contact.pressure, -stress);
    let pushed: f64 = g.nodes_where(|p| near(p[1], 0.0)).iter().map(|n| r.reaction[at(&r, *n)][1]).sum();
    assert!(close(pushed, force, force), "reaction {pushed} vs {force}");
    let w = reference(&r)[2];
    assert!(close(w, t * (l - 1.0), t), "the ends move apart by {w} vs {}", t * (l - 1.0));
    for q in r.elements.iter().flat_map(|e| &e.points) {
        let s = q.stress;
        assert!(close(s[1], stress, -stress) && close(s[0], side, -stress) && close(s[2], 0.0, -stress), "{s:?} vs {stress}");
    }
}

/// A pressure on a generalized plane strain section solves with nonlinear geometry and without, and hostile reference motion is an error.
#[test]
fn generalized_plane_strain_takes_a_pressure_and_refuses_folded_fibres() {
    let build = |nonlinear_geometry: bool| {
        let mut g = grid([1, 2], ElementKind::Quad4, |p| [p[0], p[1]]);
        let procedure = Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry, ..NonlinearStatic::default() });
        g.define(STRAIN, 10.0, 0.3, None, full(), procedure);
        if nonlinear_geometry {
            g.model
                .replace_material(
                    "Mat",
                    Material {
                        elastic: Some(Elastic::Isotropic { young: 10.0, poisson: 0.3 }),
                        hyperelastic: Some(Hyperelastic::NeoHookean {}),
                        ..Material::default()
                    },
                )
                .unwrap();
        }
        generalize(&mut g, 1.0, [0.5, 0.5], full());
        g.fixed("bottom", |p| near(p[1], 0.0));
        g.bc("planes", BoundaryCondition::Fixed { target: Target::ReferencePoint("RP".into()) });
        g.edge_set("top", |p| near(p[1], 1.0));
        g.load("p", Load::Pressure { set: "top".into(), magnitude: 1.0 });
        g
    };
    assert!(solve_nonlinear(&build(true).model, Some("Step"), &Limits::default()).is_ok());
    assert!(solve_nonlinear(&build(false).model, Some("Step"), &Limits::default()).is_ok());

    // A prescribed Uz that folds the fibres (λz ≤ 0 at r = 1/t, q = −2t) is an error, not a panic.
    let mut folded = stretched_prism(
        ElementKind::Quad8,
        full(),
        Some(Hyperelastic::NeoHookean {}),
        1.0,
        2.0,
        Procedure::NonlinearStatic(NonlinearStatic::default()),
    );
    folded
        .model
        .replace_boundary_condition(
            "pull",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("RP".into()),
                values: [None, None, Some(-2.0 * 2.0), Some(0.0), Some(0.0), None],
            },
        )
        .unwrap();
    assert!(solve_nonlinear(&folded.model, Some("Step"), &Limits::default()).is_err());

    // The cap on increments bounds the solve.
    let capped_step = Procedure::NonlinearStatic(NonlinearStatic { max_increments: 1, initial_increment: 0.01, ..NonlinearStatic::default() });
    let capped = stretched_prism(ElementKind::Quad8, full(), Some(Hyperelastic::NeoHookean {}), 1.5, 2.0, capped_step);
    assert!(solve_nonlinear(&capped.model, Some("Step"), &Limits::default()).is_err());
}

/// A plane strain region carrying follower pressure or contact beside a generalized plane strain
/// region carrying neither is allowed with nonlinear geometry, using each section's own thickness
/// (not the first 2D section's); so are a pressure and a contact on the generalized plane strain region itself.
#[test]
fn plane_strain_next_to_generalized_plane_strain_allows_pressure_and_contact() {
    let (young, poisson, t_ps, t_gps) = (10.0, 0.3, 3.0, 1.0);
    let mut model = Model::default();
    let block = |model: &mut Model, first_node: u32, el: u32, x0: f64, y0: f64| {
        for (k, [dx, dy]) in [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]].iter().enumerate() {
            model.set_node(first_node + k as u32, [x0 + dx, y0 + dy, 0.0]).unwrap();
        }
        model.set_element(el, ElementKind::Quad4, vec![first_node, first_node + 1, first_node + 2, first_node + 3]).unwrap();
    };
    block(&mut model, 1, 1, 0.0, 0.0);
    block(&mut model, 5, 2, 0.0, 1.0);
    block(&mut model, 9, 3, 5.0, 0.0);

    model
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young, poisson }), hyperelastic: Some(Hyperelastic::NeoHookean {}), ..Material::default() },
        )
        .unwrap();
    model.add_reference_point("RP", fieldcraft_model::ReferencePoint { xyz: [5.5, 0.5, 0.0], label: 0 }).unwrap();
    model.add_set("ps", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    model.add_set("gps", Set { elements: vec![3], ..Set::default() }).unwrap();
    // `"gps"` sorts before `"ps"`, so `mesh.theory` carries `t_gps` while the loaded/contacting
    // plane-strain blocks have a different thickness `t_ps`.
    model
        .add_section(
            "ps",
            Section {
                set: "ps".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStrain { thickness: t_ps },
                formulation: full(),
                reference_point: None,
            },
        )
        .unwrap();
    model
        .add_section(
            "gps",
            Section {
                set: "gps".into(),
                material: "Mat".into(),
                kind: SectionKind::GeneralizedPlaneStrain { thickness: t_gps },
                formulation: full(),
                reference_point: Some("RP".into()),
            },
        )
        .unwrap();

    let edge_at = |el: u32, y_target: f64| -> ElementEdge {
        let e = model.element(el).unwrap();
        let idx = e.kind.edges().iter().position(|edge| edge.iter().all(|k| near(model.node(e.nodes[*k]).unwrap().xyz[1], y_target))).unwrap();
        ElementEdge { element: el, edge: idx as u8 + 1 }
    };
    let (e1, e2, e3) = (edge_at(1, 1.0), edge_at(2, 1.0), edge_at(3, 1.0));
    model.add_set("ps_top", Set { edges: vec![e1], ..Set::default() }).unwrap();
    model.add_set("ps2_bot", Set { edges: vec![e2], ..Set::default() }).unwrap();
    model.add_set("gps_top", Set { edges: vec![e3], ..Set::default() }).unwrap();
    model.add_set("bottom_y", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
    model.add_set("x0_ps", Set { nodes: vec![1, 4, 5, 8], ..Set::default() }).unwrap();
    model.add_set("fixed_gps", Set { nodes: vec![9, 10], ..Set::default() }).unwrap();
    model.add_set("upper_top", Set { nodes: vec![7, 8], ..Set::default() }).unwrap();

    let step = Procedure::NonlinearStatic(NonlinearStatic {
        nonlinear_geometry: true,
        // Default `force = 1e-6` bounds `|r_x| / |F_y| ≈ (|σ_xx| / |σ_yy|) * (l_y / l_x)`, which
        // permits `|σ_xx| / |σ_yy|` slightly above `1e-6` under compression (`l_y < l_x`).
        tolerances: Tolerances { force: 1e-8, displacement: 1e-7, energy: 1e-12 },
        ..NonlinearStatic::default()
    });
    model.add_step(Step::new("Step", step), None).unwrap();
    for (name, bc) in [
        ("bottom_y", BoundaryCondition::Symmetry { target: Target::Set("bottom_y".into()), plane: Symmetry::Y }),
        ("x0_ps", BoundaryCondition::Symmetry { target: Target::Set("x0_ps".into()), plane: Symmetry::X }),
        ("fixed_gps", BoundaryCondition::Fixed { target: Target::Set("fixed_gps".into()) }),
        ("upper_top", BoundaryCondition::Displacement { target: Target::Set("upper_top".into()), values: [None, Some(0.0), None, None, None, None] }),
        ("rp", BoundaryCondition::Fixed { target: Target::ReferencePoint("RP".into()) }),
    ] {
        model.add_boundary_condition(name, bc).unwrap();
        model.set_boundary_condition_active("Step", name, true).unwrap();
    }

    // Follower pressure on the plane-strain section succeeds alongside an unloaded GPS section,
    // with the applied force and reaction scaled by `t_ps` (not `t_gps`).
    let p_load = 1.0;
    let mut pressure_ps = model.clone();
    pressure_ps.add_load("p", Load::Pressure { set: "ps_top".into(), magnitude: p_load }).unwrap();
    pressure_ps.set_load_active("Step", "p", true).unwrap();
    let r = solve_nonlinear(&pressure_ps, Some("Step"), &Limits::default()).unwrap();
    let u3 = r.displacement[r.nodes.binary_search(&3).unwrap()];
    assert!(u3[1] < 0.0, "expected downward compression: {u3:?}");
    let width = 1.0 + u3[0];
    let want_force = p_load * t_ps * width;
    assert!((r.applied_total[1] + want_force).abs() < 1e-9 * want_force, "applied {:?} vs -{want_force}", r.applied_total);
    assert!((r.reaction_total[1] - want_force).abs() < 1e-9 * want_force, "reaction {:?} vs {want_force}", r.reaction_total);
    for pt in &r.elements.iter().find(|e| e.label == 1).unwrap().points {
        assert!((pt.stress[1] + p_load).abs() < 1e-9 * p_load, "σyy {:?} vs -{p_load}", pt.stress);
    }

    // Contact between the plane-strain blocks succeeds alongside an uncontacted GPS section,
    // with contact force and pressure using `t_ps` (not `t_gps`).
    let delta = 0.05;
    let mut contact_ps = model.clone();
    contact_ps
        .replace_boundary_condition(
            "upper_top",
            BoundaryCondition::Displacement { target: Target::Set("upper_top".into()), values: [None, Some(-delta), None, None, None, None] },
        )
        .unwrap();
    contact_ps
        .add_contact(
            "touch",
            fieldcraft_model::Contact::new(fieldcraft_model::ContactSurfaces::Pair { main: "ps_top".into(), secondary: "ps2_bot".into() }),
        )
        .unwrap();
    let r = solve_nonlinear(&contact_ps, Some("Step"), &Limits::default()).unwrap();
    let u3 = r.displacement[r.nodes.binary_search(&3).unwrap()];
    let (lx, ly) = (1.0 + u3[0], 1.0 + u3[1]);
    assert!((ly - (1.0 - delta / 2.0)).abs() < 1e-5, "uniform compression stretch {ly}");
    let (mu, bulk) = (young / (2.0 * (1.0 + poisson)), young / (3.0 * (1.0 - 2.0 * poisson)));
    let j = lx * ly;
    let scale = j.powf(-2.0 / 3.0);
    let (bx, by, bz) = (scale * lx * lx, scale * ly * ly, scale);
    let tr = bx + by + bz;
    let sigma_xx = mu / j * (bx - tr / 3.0) + bulk * (j - 1.0);
    let sigma_yy = mu / j * (by - tr / 3.0) + bulk * (j - 1.0);
    assert!(sigma_xx.abs() < 1e-6 * sigma_yy.abs(), "lateral stress {sigma_xx} vs {sigma_yy}");
    let want_pressure = -sigma_yy;
    let want_normal_force = want_pressure * lx * t_ps;
    let c = &r.contacts[0];
    assert!((c.normal_force - want_normal_force).abs() < 1e-4 * want_normal_force, "normal_force {} vs {want_normal_force}", c.normal_force);
    assert!((c.force[1] - want_normal_force).abs() < 1e-4 * want_normal_force, "force {:?} vs {want_normal_force}", c.force);
    assert!(c.pressure.iter().all(|p| (*p - want_pressure).abs() < 1e-4 * want_pressure), "pressure {:?} vs {want_pressure}", c.pressure);
    assert!(c.multiplier.iter().all(|m| (*m - want_pressure).abs() < 1e-4 * want_pressure), "multiplier {:?} vs {want_pressure}", c.multiplier);
    let top_reaction: f64 = [7u32, 8].iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()][1]).sum();
    assert!((c.normal_force + top_reaction).abs() < 1e-4 * want_normal_force, "normal_force {} vs top reaction {top_reaction}", c.normal_force);

    // On the GPS section itself in the same mixed model a pressure is taken, and so is a contact.
    let mut pressure_gps = model.clone();
    pressure_gps.add_load("p_gps", Load::Pressure { set: "gps_top".into(), magnitude: 1.0 }).unwrap();
    pressure_gps.set_load_active("Step", "p_gps", true).unwrap();
    let r = solve_nonlinear(&pressure_gps, Some("Step"), &Limits::default()).unwrap();
    let width = 1.0 + r.displacement[at(&r, 11)][0] - r.displacement[at(&r, 12)][0];
    assert!((r.applied_total[1] + t_gps * width).abs() < 1e-9 * width, "applied {:?} vs -{width}", r.applied_total);

    let mut contact_gps = pressure_gps;
    contact_gps
        .add_contact("touch_gps", fieldcraft_model::Contact::new(fieldcraft_model::ContactSurfaces::General { surface: Some("gps_top".into()) }))
        .unwrap();
    let touching = solve_nonlinear(&contact_gps, Some("Step"), &Limits::default()).unwrap();
    assert_eq!(touching.displacement, r.displacement, "the edge faces nothing, so its contact changes nothing");
}

/// Each frame of a nonlinear step carries the reference points' motion and reaction.
#[test]
fn the_reference_point_is_in_every_frame() {
    let (t, lambda) = (2.0, 1.5);
    let g = stretched_prism(
        ElementKind::Quad8,
        full(),
        Some(Hyperelastic::NeoHookean {}),
        lambda,
        t,
        Procedure::NonlinearStatic(NonlinearStatic::default()),
    );
    let r = solve_nonlinear_grid(&g);
    let h = r.nonlinear.clone().unwrap();
    for frame in &h.frames {
        assert_eq!(frame.reference_points.len(), 1);
    }
    assert!(h.frames[0].reference_points[0].displacement.iter().all(|v| *v == 0.0));
    let last = h.frames.last().unwrap();
    let rp = &r.reference_points[0];
    assert!(last.reference_points[0].displacement == rp.displacement && last.reference_points[0].reaction == rp.reaction);
    for frame in &h.frames {
        let w = frame.reference_points[0].displacement[2];
        assert!((w - frame.load_factor * (lambda - 1.0) * t).abs() < 1e-12, "{w} at {}", frame.load_factor);
    }
}
