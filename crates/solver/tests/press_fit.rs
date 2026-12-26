//! Interference fits in nonlinear static steps: a shaft pressed into a hub against Lamé's
//! solution of the built-up cylinder (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd
//! ed., McGraw-Hill 1970, §28), axisymmetric and in 3D, on matching and non-matching meshes; the
//! axial force it carries by Coulomb friction; and how the interference grows, holds and is
//! refused.
//! Run with `--nocapture` to see the numbers against the closed form.

use std::f64::consts::{FRAC_PI_2, PI};

use fieldcraft_model::*;
use fieldcraft_solver::contact::{ContactResult, Status};
use fieldcraft_solver::{Limits, StaticResult, solve_nonlinear, solve_nonlinear_from};

/// The fit of the tests: a hollow steel shaft, radii A to B, in a steel hub, B to C (metres,
/// pascals), pressed by DELTA on the radius.
const A: f64 = 0.010;
const B: f64 = 0.030;
const C: f64 = 0.060;
const DELTA: f64 = 3e-5;
const YOUNG: f64 = 210e9;
const POISSON: f64 = 0.3;

/// Lamé's pressure of the fit in plane strain, both parts of one material:
/// p = E' δ (b² − a²)(c² − b²) / (2 b³ (c² − a²)), E' = E / (1 − ν²).
fn lame_pressure() -> f64 {
    let (a2, b2, c2) = (A * A, B * B, C * C);
    YOUNG / (1.0 - POISSON * POISSON) * DELTA * (b2 - a2) * (c2 - b2) / (2.0 * B * b2 * (c2 - a2))
}

/// Lamé's radial and hoop stress at radius `r` of the shaft (pressed on its outside) or the hub
/// (pressed on its bore).
fn lame_stress(hub: bool, r: f64) -> (f64, f64) {
    let (k, free) = if hub { (B * B / (C * C - B * B), C) } else { (-B * B / (B * B - A * A), A) };
    let (k, s) = (lame_pressure() * k, free * free / (r * r));
    (k * (1.0 - s), k * (1.0 + s))
}

/// A shaft in a hub, as it is meshed.
#[derive(Clone)]
struct Shape {
    /// Cells of the shaft and the hub over their thickness and along the axis.
    shaft: [usize; 2],
    hub: [usize; 2],
    /// Cells around a quarter of the shaft and of the hub in 3D; `None`: axisymmetric.
    around: Option<[usize; 2]>,
    /// How much larger than the bore the shaft is drawn.
    drawn: f64,
    length: f64,
    solid: ElementKind,
}

impl Default for Shape {
    fn default() -> Shape {
        Shape { shaft: [8, 2], hub: [12, 2], around: None, drawn: 0.0, length: 0.01, solid: ElementKind::Hex8 }
    }
}

impl Shape {
    /// `n` cells per 10 mm of thickness, the hub's nodes along the axis and around off the
    /// shaft's when `apart`.
    fn of(n: usize, apart: bool, drawn: f64) -> Shape {
        Shape { shaft: [2 * n, 2], hub: [3 * n, if apart { 3 } else { 2 }], drawn, ..Shape::default() }
    }
}

/// The model of a shape: its nodes' places, and where the axis points (Y axisymmetric, Z in 3D).
struct Built {
    model: Model,
    shape: Shape,
    next_node: u32,
    next_element: u32,
}

const SHAFT: &str = "shaft";
const HUB: &str = "hub";

impl Built {
    fn new(shape: &Shape, contact: Contact, settings: NonlinearStatic) -> Built {
        let mut b = Built { model: Model::default(), shape: shape.clone(), next_node: 0, next_element: 0 };
        b.part(SHAFT, [A, B + shape.drawn], shape.shaft, shape.around.map(|n| n[0]));
        b.part(HUB, [B, C], shape.hub, shape.around.map(|n| n[1]));
        b.surface("shaft_surface", SHAFT, B + shape.drawn);
        b.surface("hub_surface", HUB, B);
        b.model
            .add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), ..Material::default() })
            .unwrap();
        for part in [SHAFT, HUB] {
            let kind = if shape.around.is_some() { SectionKind::Solid {} } else { SectionKind::Axisymmetric { twist: false } };
            let section = Section { set: part.into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None };
            b.model.add_section(part, section).unwrap();
        }
        b.model.add_contact("Fit", contact).unwrap();
        b.model.add_step(Step::new("Press", Procedure::NonlinearStatic(settings)), None).unwrap();
        // Plane strain: both ends of both parts keep their place along the axis.
        let axis = b.axis();
        let length = shape.length;
        let mut ends = [None; 6];
        ends[axis] = Some(0.0);
        for part in [SHAFT, HUB] {
            b.hold(&format!("{part}_ends"), part, ends, move |x| near(x[axis], 0.0) || near(x[axis], length));
        }
        if shape.around.is_some() {
            for part in [SHAFT, HUB] {
                b.hold(&format!("{part}_x0"), part, [Some(0.0), None, None, None, None, None], |x| near(x[0], 0.0));
                b.hold(&format!("{part}_y0"), part, [None, Some(0.0), None, None, None, None], |x| near(x[1], 0.0));
            }
        }
        b
    }

    /// The axis's coordinate: Y in an axisymmetric model, Z in 3D.
    fn axis(&self) -> usize {
        if self.shape.around.is_some() { 2 } else { 1 }
    }

    /// The part between radii `r` as quad4 (axisymmetric) or as solids over a quarter turn.
    fn part(&mut self, name: &str, r: [f64; 2], [nr, na]: [usize; 2], around: Option<usize>) {
        let length = self.shape.length;
        let quadratic = self.shape.solid == ElementKind::Hex20;
        let at = |s: f64, t: f64, h: f64| {
            let radius = r[0] + (r[1] - r[0]) * s;
            // Exactly on the planes of symmetry.
            let (sin, cos) = if t == 1.0 { (1.0, 0.0) } else { (t * FRAC_PI_2).sin_cos() };
            match around {
                Some(_) => [radius * cos, radius * sin, h * length],
                None => [radius, h * length, 0.0],
            }
        };
        let (nt, first) = (around.unwrap_or(0), self.next_node + 1);
        let label = |i: usize, j: usize, k: usize| first + (i + (nr + 1) * (j + (nt + 1) * k)) as u32;
        for k in 0..=na {
            for j in 0..=nt {
                for i in 0..=nr {
                    let x = at(i as f64 / nr as f64, j as f64 / nt.max(1) as f64, k as f64 / na as f64);
                    self.next_node = label(i, j, k);
                    self.model.set_node(self.next_node, x).unwrap();
                }
            }
        }
        let mut elements = Vec::new();
        let mut mids: std::collections::BTreeMap<(u32, u32), u32> = std::collections::BTreeMap::new();
        for k in 0..na {
            for j in 0..nt.max(1) {
                for i in 0..nr {
                    self.next_element += 1;
                    elements.push(self.next_element);
                    let ring = |k: usize| [label(i, j, k), label(i + 1, j, k), label(i + 1, j + 1, k), label(i, j + 1, k)];
                    let (kind, mut nodes) = match around {
                        Some(_) => (self.shape.solid, [ring(k), ring(k + 1)].concat()),
                        None => (ElementKind::Quad4, vec![label(i, 0, k), label(i + 1, 0, k), label(i + 1, 0, k + 1), label(i, 0, k + 1)]),
                    };
                    if around.is_some() && quadratic {
                        // Mid-side nodes on the cylinders.
                        let corner = |n: usize| {
                            let c = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]][n];
                            [(i + c[0]) as f64 / nr as f64, (j + c[1]) as f64 / nt as f64, (k + c[2]) as f64 / na as f64]
                        };
                        for e in kind.edges() {
                            let (a, b) = (nodes[e[0]], nodes[e[1]]);
                            let (p, q) = (corner(e[0]), corner(e[1]));
                            let next = &mut self.next_node;
                            let model = &mut self.model;
                            nodes.push(*mids.entry((a.min(b), a.max(b))).or_insert_with(|| {
                                *next += 1;
                                model.set_node(*next, at(0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2]))).unwrap();
                                *next
                            }));
                        }
                    }
                    self.model.set_element(self.next_element, kind, nodes).unwrap();
                }
            }
        }
        self.model.add_set(name, Set { elements, ..Set::default() }).unwrap();
    }

    fn radius(&self, x: [f64; 3]) -> f64 {
        if self.shape.around.is_some() { x[0].hypot(x[1]) } else { x[0] }
    }

    fn place(&self, node: u32) -> [f64; 3] {
        self.model.node(node).unwrap().xyz
    }

    /// The nodes of a part whose place satisfies `f`.
    fn nodes(&self, part: &str, f: impl Fn([f64; 3]) -> bool) -> Vec<u32> {
        let elements = &self.model.set(part).unwrap().elements;
        let mut out: Vec<u32> =
            elements.iter().flat_map(|e| self.model.element(*e).unwrap().nodes.iter().copied()).filter(|n| f(self.place(*n))).collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// A part's surface at radius `r` as the set `name`: faces, or edges in an axisymmetric model.
    fn surface(&mut self, name: &str, part: &str, r: f64) {
        let on = self.nodes(part, |x| near(self.radius(x), r));
        let mut set = Set::default();
        for e in &self.model.set(part).unwrap().elements {
            let el = self.model.element(*e).unwrap();
            let sides = if self.shape.around.is_some() { el.kind.faces() } else { el.kind.edges() };
            for (i, side) in sides.iter().enumerate() {
                if side.iter().all(|k| on.binary_search(&el.nodes[*k]).is_ok()) {
                    let side = i as u8 + 1;
                    match self.shape.around {
                        Some(_) => set.faces.push(ElementFace { element: *e, face: side }),
                        None => set.edges.push(ElementEdge { element: *e, edge: side }),
                    }
                }
            }
        }
        assert!(!(set.faces.is_empty() && set.edges.is_empty()));
        self.model.add_set(name, set).unwrap();
    }

    /// A displacement of a part's nodes, active in the step `Press`.
    fn hold(&mut self, name: &str, part: &str, values: [Option<f64>; 6], f: impl Fn([f64; 3]) -> bool) {
        let nodes = self.nodes(part, f);
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        self.model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
        self.model.set_boundary_condition_active("Press", name, true).unwrap();
    }

    fn solve(&self) -> StaticResult {
        self.solve_step("Press")
    }

    fn solve_step(&self, step: &str) -> StaticResult {
        solve_nonlinear(&self.model, Some(step), &Limits::default()).unwrap()
    }

    fn refusal(&self) -> String {
        solve_nonlinear(&self.model, Some("Press"), &Limits::default()).unwrap_err().to_string()
    }

    /// The mean over a part's nodes at radius `r` of the radial and the hoop stress.
    fn stress(&self, result: &StaticResult, part: &str, r: f64) -> (f64, f64) {
        let nodes = self.nodes(part, |x| near(self.radius(x), r));
        let (mut radial, mut hoop) = (0.0, 0.0);
        for n in &nodes {
            let s = result.stress[result.nodes.binary_search(n).unwrap()];
            let x = self.place(*n);
            if self.shape.around.is_some() {
                let (c, d) = (x[0] / self.radius(x), x[1] / self.radius(x));
                radial += c * c * s[0] + d * d * s[1] + 2.0 * c * d * s[3];
                hoop += d * d * s[0] + c * c * s[1] - 2.0 * c * d * s[3];
            } else {
                radial += s[0];
                hoop += s[2];
            }
        }
        (radial / nodes.len() as f64, hoop / nodes.len() as f64)
    }
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// The fit: the hub's bore on the shaft's surface.
fn fit(interference: Interference) -> Contact {
    Contact { initial_penetration: InitialPenetration::Interference(interference), ..touching() }
}

fn touching() -> Contact {
    Contact::new(ContactSurfaces::Pair { main: "hub_surface".into(), secondary: "shaft_surface".into() })
}

/// One increment without nonlinear geometry: Lamé's problem.
fn linear() -> NonlinearStatic {
    NonlinearStatic { nonlinear_geometry: false, initial_increment: 1.0, ..NonlinearStatic::default() }
}

fn off(value: f64, reference: f64) -> f64 {
    (value - reference).abs() / reference.abs()
}

/// The mean contact pressure over the closed area.
fn pressure(c: &ContactResult) -> f64 {
    c.normal_force / c.closed_area.unwrap()
}

/// The errors of the pressure, the hub's hoop stress at its bore and the shaft's hoop stress at
/// its bore and at the fit.
fn lame_errors(b: &Built, r: &StaticResult) -> [f64; 4] {
    let surface = B + b.shape.drawn;
    [
        off(pressure(&r.contacts[0]), lame_pressure()),
        off(b.stress(r, HUB, B).1, lame_stress(true, B).1),
        off(b.stress(r, SHAFT, A).1, lame_stress(false, A).1),
        off(b.stress(r, SHAFT, surface).1, lame_stress(false, B).1),
    ]
}

/// The error of the pressure falls with the square of the mesh size (a quarter when it is halved)
/// and that of the largest surface stress with the mesh size (a half): nodal stresses on a surface
/// come from inside the elements there. Both with room for meshes that are not fine yet, and the
/// pressure for the terms of relative size δ/b that Lamé's formula leaves out where the shaft is
/// drawn larger or smaller than the bore.
fn converges(what: &str, [coarse, fine]: [[f64; 4]; 2]) {
    let largest = |e: [f64; 4]| e[1].max(e[2]).max(e[3]);
    println!("{what}: pressure {:.2e} to {:.2e}, stresses {:.2e} to {:.2e}", coarse[0], fine[0], largest(coarse), largest(fine));
    assert!(fine[0] < 0.4 * coarse[0] + DELTA / B && largest(fine) < 0.75 * largest(coarse), "{what}: {coarse:?} to {fine:?}");
}

/// The same fit 100 km along its axis, where its interference is less than a billionth of the
/// coordinates: the overlap of the mesh presses as it does at the origin, in small and finite
/// sliding.
#[test]
fn a_fit_far_from_the_origin_presses_as_at_it() {
    let shape = Shape { shaft: [4, 2], hub: [6, 3], drawn: DELTA, ..Shape::default() };
    for nonlinear_geometry in [false, true] {
        let [near, far] = [0.0, 1e5].map(|along| {
            let settings = NonlinearStatic { nonlinear_geometry, ..linear() };
            let mut b = Built::new(&shape, fit(Interference::Mesh), settings);
            for n in [SHAFT, HUB].map(|part| b.nodes(part, |_| true)).concat() {
                let [x, y, z] = b.place(n);
                b.model.set_node(n, [x, y + along, z]).unwrap();
            }
            b.solve().contacts.remove(0)
        });
        assert!((far.interference.unwrap() - DELTA).abs() < 1e-9 * DELTA, "{:?}", far.interference);
        assert_eq!(far.closed(), far.nodes.len());
        assert!(off(pressure(&near), lame_pressure()) < 0.1, "{} against {}", pressure(&near), lame_pressure());
        assert!(off(pressure(&far), pressure(&near)) < 1e-5, "{} against {}", pressure(&far), pressure(&near));
    }
}

/// The numbers of the case as it is known, so that the closed form is the one meant.
#[test]
fn the_closed_form_gives_the_published_case() {
    assert!((lame_pressure() / 1e6 - 79.121).abs() < 1e-3);
    assert!((lame_stress(true, B).1 / 1e6 - 131.868).abs() < 1e-3);
    assert!((lame_stress(false, A).1 / 1e6 + 178.022).abs() < 1e-3);
    assert!((lame_stress(false, B).1 / 1e6 + 98.901).abs() < 1e-3);
}

/// Lamé's pressure and hoop stresses for a length on a mesh drawn touching, a length on meshes
/// drawn overlapping by another amount or apart, and the overlap of the mesh, with nodes that
/// match and that do not; the error falls with the mesh.
#[test]
fn a_press_fit_has_lames_pressure_and_stresses() {
    let length = Interference::Length(DELTA);
    for (what, interference, drawn) in [
        ("length, drawn touching", length, 0.0),
        ("length, drawn overlapping by half", length, 0.5 * DELTA),
        ("length, drawn apart", length, -DELTA),
        ("overlap of the mesh", Interference::Mesh, DELTA),
    ] {
        for apart in [false, true] {
            let what = format!("{what}, nodes {}", if apart { "that do not match" } else { "that match" });
            let errors = [4, 8].map(|n| {
                let b = Built::new(&Shape::of(n, apart, drawn), fit(interference), linear());
                let r = b.solve();
                let c = &r.contacts[0];
                assert!((c.interference.unwrap() - DELTA).abs() < 1e-9 * DELTA, "{what}: {:?}", c.interference);
                assert_eq!(c.closed(), c.nodes.len(), "{what}");
                assert!(off(c.closed_area.unwrap(), 2.0 * PI * B * b.shape.length) < 2.0 * DELTA / B, "{what}: {:?}", c.closed_area);
                lame_errors(&b, &r)
            });
            converges(&what, errors);
        }
    }
}

/// The radial and the hoop stress over the radius of both parts against Lamé, on nodes that do
/// not match, for a length and for the overlap of the mesh: the mean over each element's
/// integration points at their mean radius, where a linear element's stress is the most accurate.
#[test]
fn the_stresses_follow_lame_over_the_radius() {
    for (interference, drawn) in [(Interference::Length(DELTA), 0.0), (Interference::Mesh, DELTA)] {
        let largest = [4, 8].map(|n| {
            let b = Built::new(&Shape::of(n, true, drawn), fit(interference), linear());
            let r = b.solve();
            let shaft = &b.model.set(SHAFT).unwrap().elements;
            let mut largest = 0.0f64;
            for e in &r.elements {
                let mean = |f: &dyn Fn(&fieldcraft_fem::PointStress) -> f64| e.points.iter().map(f).sum::<f64>() / e.points.len() as f64;
                let (radius, radial, hoop) = (mean(&|p| p.xyz[0]), mean(&|p| p.stress[0]), mean(&|p| p.stress[2]));
                let (lame_radial, lame_hoop) = lame_stress(shaft.binary_search(&e.label).is_err(), radius);
                largest = largest.max((radial - lame_radial).abs()).max((hoop - lame_hoop).abs());
            }
            largest / lame_pressure()
        });
        println!("{interference:?}: the largest error over the radius {:.2e} to {:.2e} of the pressure", largest[0], largest[1]);
        assert!(largest[1] < 0.4 * largest[0] && largest[1] < 0.01, "{largest:?}");
    }
}

/// The same fit as a quarter in 3D: matching and non-matching meshes around the shaft.
fn quarter(
    shaft: [usize; 2],
    hub: [usize; 2],
    around: [usize; 2],
    drawn: f64,
    interference: Interference,
    solid: ElementKind,
) -> (Built, StaticResult) {
    let shape = Shape { shaft, hub, around: Some(around), drawn, length: 0.005, solid };
    let b = Built::new(&shape, fit(interference), linear());
    let r = b.solve();
    (b, r)
}

#[test]
fn a_quarter_in_3d_has_lames_pressure_and_stresses() {
    let length = Interference::Length(DELTA);
    for (what, interference, drawn, around) in [
        ("length, matching", length, 0.0, [[6, 6], [12, 12]]),
        ("length, nodes apart", length, 0.0, [[6, 8], [12, 16]]),
        ("overlap of the mesh, matching", Interference::Mesh, DELTA, [[6, 6], [12, 12]]),
    ] {
        let around: [[usize; 2]; 2] = around;
        let errors = [(4, around[0]), (8, around[1])].map(|(n, around)| {
            let (b, r) = quarter([n, 1], [n, if around[0] == around[1] { 1 } else { 2 }], around, drawn, interference, ElementKind::Hex8);
            lame_errors(&b, &r)
        });
        converges(&format!("3D, {what}"), errors);
    }
}

/// Facets that do not match overlap by a different amount at every place, and the overlap of the
/// mesh presses with that: with the mean distance b Δθ²/12 of a facet from the cylinder of radius b
/// its corners are on, the parts press on each other with the share 1 − b (Δθ_s² − Δθ_h²) / 12 δ of
/// the force of the full interference, which the refined meshes reach. A length on the same mesh
/// gives the full force on every mesh.
#[test]
fn facets_that_do_not_match_press_with_their_mean_overlap() {
    for (around, swap) in [([20, 28], false), ([20, 28], true), ([40, 56], false), ([40, 56], true)] {
        let force = |interference| {
            let shape = Shape { shaft: [8, 1], hub: [12, 1], around: Some(around), drawn: DELTA, length: 0.001, ..Shape::default() };
            let contact = if swap { swapped(fit(interference)) } else { fit(interference) };
            Built::new(&shape, contact, linear()).solve().contacts[0].normal_force
        };
        let angle = |n: usize| FRAC_PI_2 / n as f64;
        let share = 1.0 - B * (angle(around[0]).powi(2) - angle(around[1]).powi(2)) / (12.0 * DELTA);
        let reached = force(Interference::Mesh) / force(Interference::Length(DELTA));
        println!("facets {around:?}, swapped {swap}: {reached:.4} of the full force, {share:.4} by the mean overlap");
        // On the coarse mesh the facets touch only in part, which stiffens the joint a little.
        assert!(off(reached, share) < if around[0] == 20 { 0.03 } else { 3e-3 }, "{reached} against {share}");
    }
}

/// No interference on surfaces that touch is the contact as it always was, bit for bit, in small
/// and finite sliding, with a load on it and (axisymmetric) friction, for a length of nothing and
/// for a mesh that does not overlap (which is reported).
#[test]
fn no_interference_on_touching_surfaces_changes_nothing() {
    for finite in [false, true] {
        for around in [None, Some([4, 4])] {
            let solve = |contact: Contact| {
                let settings = NonlinearStatic { nonlinear_geometry: finite, initial_increment: 0.5, ..NonlinearStatic::default() };
                let friction = Friction::coulomb(if around.is_none() { 0.2 } else { 0.0 });
                let contact = Contact { friction, ..contact };
                let mut b = Built::new(&Shape { shaft: [3, 2], hub: [4, 3], around, length: 0.02, ..Shape::default() }, contact, settings);
                b.surface("bore", SHAFT, A);
                b.model.add_load("bore", Load::Pressure { set: "bore".into(), magnitude: 1e8 }).unwrap();
                b.model.set_load_active("Press", "bore", true).unwrap();
                b.solve()
            };
            let plain = solve(touching());
            assert!(plain.contacts[0].closed() > 0);
            for interference in [Interference::Length(0.0), Interference::Mesh] {
                let mut zero = solve(fit(interference));
                assert_eq!(zero.contacts[0].interference, Some(0.0));
                if interference == Interference::Mesh {
                    let note = zero.warnings.remove(0);
                    assert!(note.contains("contact `Fit`: the meshes do not overlap"), "{note}");
                }
                zero.contacts[0].interference = None;
                assert_eq!(plain.displacement, zero.displacement);
                assert_eq!(plain.stress, zero.stress);
                assert_eq!(plain.reaction, zero.reaction);
                assert_eq!(plain.contacts, zero.contacts);
                assert_eq!(plain.warnings, zero.warnings);
            }
        }
    }
}

/// How the interference is brought on makes no difference to the fit: in one increment or in ten,
/// and, for one so large that the whole of it at once does not converge, in the smaller ones it is
/// cut back to; and the frames on the way hold the share of their load factor.
#[test]
fn many_increments_and_cutbacks_reach_the_fit_of_one() {
    let shape = Shape { shaft: [6, 2], hub: [6, 3], ..Shape::default() };
    let tolerances = Tolerances { force: 1e-9, displacement: 1e-8, energy: 1e-14 };
    // (interference, friction, increment, whether it is cut back)
    for (delta, mu, sizes) in [(DELTA, 0.1, [(1.0, false), (0.1, false)]), (6e-4, 0.0, [(1.0, true), (0.02, false)])] {
        let [one, many] = sizes.map(|(size, cut)| {
            let settings = NonlinearStatic { initial_increment: size, max_increment: size, tolerances, ..NonlinearStatic::default() };
            let contact = Contact { friction: Friction::coulomb(mu), ..fit(Interference::Length(delta)) };
            let r = Built::new(&shape, contact, settings).solve();
            let h = r.nonlinear.as_ref().unwrap();
            assert_eq!(h.increments.iter().any(|i| i.cutback.is_some()), cut, "{delta} by {size}");
            assert_eq!((r.contacts[0].interference, h.end_state.contact[0].applied), (Some(delta), 1.0));
            for f in h.frames.iter().filter(|f| !f.contacts.is_empty()) {
                assert!((f.contacts[0].interference.unwrap() - f.load_factor * delta).abs() < 1e-12 * delta);
            }
            r
        });
        let (p, q) = (pressure(&one.contacts[0]), pressure(&many.contacts[0]));
        println!(
            "{delta}: {p:.9e} in {}, {q:.9e} in {} increments",
            one.nonlinear.as_ref().unwrap().increments.len(),
            many.nonlinear.as_ref().unwrap().increments.len()
        );
        assert!(off(q, p) < 1e-7, "{q} against {p}");
        for (u, v) in one.displacement.iter().zip(&many.displacement) {
            assert!((0..3).all(|k| (u[k] - v[k]).abs() < 1e-7 * delta), "{u:?} against {v:?}");
        }
    }
}

/// A step that continues from the fit holds it; one that continues from a part of it brings on
/// the rest; and a load path of the first step carries the interference with it.
#[test]
fn continued_steps_hold_the_fit() {
    let shape = Shape { shaft: [6, 2], hub: [6, 3], ..Shape::default() };
    let whole = Built::new(&shape, fit(Interference::Length(DELTA)), linear()).solve();
    for (share, path) in [(1.0, None), (0.4, Some(vec![[0.0, 0.0], [1.0, 0.4]])), (0.0, Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]))] {
        let mut b = Built::new(&shape, fit(Interference::Length(DELTA)), NonlinearStatic { load_path: path, ..linear() });
        let mut next = Step::new("Next", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Press".into()), ..linear() }));
        next.boundary_conditions = b.model.step("Press").unwrap().boundary_conditions.clone();
        b.model.add_step(next, None).unwrap();
        let first = b.solve();
        assert!((first.contacts[0].interference.unwrap() - share * DELTA).abs() < 1e-18);
        assert!((pressure_or_none(&first.contacts[0]) - share * pressure(&whole.contacts[0])).abs() < 1e-5 * lame_pressure());
        let second = solve_nonlinear_from(&b.model, Some("Next"), &Limits::default(), Some(&first)).unwrap();
        assert_eq!(second.contacts[0].interference, Some(DELTA));
        assert!(off(pressure(&second.contacts[0]), pressure(&whole.contacts[0])) < 1e-5);
        // Every frame of a step that starts with the whole of it holds the whole of it.
        for f in &second.nonlinear.as_ref().unwrap().frames {
            let held = share + f.load_factor * (1.0 - share);
            assert!((f.contacts[0].interference.unwrap() - held * DELTA).abs() < 1e-15);
        }
    }
}

/// The mean pressure, nothing where the fit is open.
fn pressure_or_none(c: &ContactResult) -> f64 {
    if c.closed_area.unwrap() > 0.0 { pressure(c) } else { 0.0 }
}

/// Pulled along its axis after it is pressed in, the shaft sticks below the friction it can carry
/// and slips at F = μ p · 2 π b L.
#[test]
fn a_pressed_shaft_slips_at_the_friction_of_its_pressure() {
    let (mu, length) = (0.15, 0.02);
    let shape = Shape { shaft: [10, 4], hub: [15, 6], length, ..Shape::default() };
    let holds = 2.0 * PI * B * length * mu * lame_pressure();
    let mut b = Built::new(&shape, Contact { friction: Friction::coulomb(mu), ..fit(Interference::Length(DELTA)) }, linear());
    // The shaft moves along the axis as a whole, so that its own strain changes the fit by as
    // little as friction must.
    let nodes = b.nodes(SHAFT, |_| true);
    b.model.add_set("whole_shaft", Set { nodes, ..Set::default() }).unwrap();
    for (name, pull) in [("held", 0.0), ("pulled", 2e-6)] {
        let values = [None, Some(pull), None, None, None, None];
        b.model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set("whole_shaft".into()), values }).unwrap();
    }
    let mut pull = Step::new(
        "Pull",
        Procedure::NonlinearStatic(NonlinearStatic {
            continues_from: Some("Press".into()),
            initial_increment: 0.05,
            max_increment: 0.05,
            ..linear()
        }),
    );
    pull.boundary_conditions.extend(["hub_ends".to_string(), "pulled".to_string()]);
    b.model.add_step(pull, None).unwrap();
    b.model.set_boundary_condition_active("Press", "shaft_ends", false).unwrap();
    b.model.set_boundary_condition_active("Press", "held", true).unwrap();

    let pressed = b.solve();
    assert!(off(pressure(&pressed.contacts[0]), lame_pressure()) < 0.01);
    let pulled = solve_nonlinear_from(&b.model, Some("Pull"), &Limits::default(), Some(&pressed)).unwrap();
    let c = &pulled.contacts[0];
    println!("slips at {:.1} N, 2 π b L μ p = {holds:.1} N", c.force[1].abs());
    assert_eq!(c.interference, Some(DELTA));
    assert!(c.status.iter().all(|s| *s == Status::Slip), "{:?}", c.status);
    assert!(off(c.force[1].abs(), holds) < 0.01, "{} against {holds}", c.force[1].abs());
    // The hub's supports carry it.
    let hub: f64 = b.nodes(HUB, |_| true).iter().map(|n| pulled.reaction[pulled.nodes.binary_search(n).unwrap()][1]).sum();
    assert!(off(hub.abs(), holds) < 0.01, "{hub} against {holds}");
    // The force grows while the fit sticks, never above what it can carry.
    let forces: Vec<f64> = pulled.nonlinear.as_ref().unwrap().frames.iter().map(|f| f.contacts[0].force[1].abs()).collect();
    assert!(forces.windows(2).all(|w| w[1] >= w[0] * (1.0 - 1e-6)), "{forces:?}");
    assert!(forces.iter().all(|f| *f < 1.01 * holds), "{forces:?}");
}

/// A hollow shaft in a hub, both free along the axis, the hub held at its outside: only friction
/// holds the shaft.
fn free_shaft(shaft: [usize; 2], hub: [usize; 2], contact: Contact, settings: NonlinearStatic) -> Built {
    let shape = Shape { shaft, hub, length: 0.02, ..Shape::default() };
    let mut b = Built::new(&shape, contact, settings);
    for name in ["shaft_ends", "hub_ends"] {
        b.model.set_boundary_condition_active("Press", name, false).unwrap();
    }
    b.hold("hub_outside", HUB, [None, Some(0.0), None, None, None, None], |x| near(x[0], C));
    b
}

/// The surfaces of a contact the other way round.
fn swapped(contact: Contact) -> Contact {
    let ContactSurfaces::Pair { main, secondary } = contact.surfaces else { panic!("a pair") };
    Contact { surfaces: ContactSurfaces::Pair { main: secondary, secondary: main }, ..contact }
}

/// The normal force of a fit with friction whose parts are free along the axis and slide on each
/// other near their ends, on a mesh of `cells`: pressed in without friction that exceeds μ p at a
/// node or adds up to a force on the free shaft.
fn pressed_with_free_ends(cells: ([usize; 2], [usize; 2]), swap: bool, nonlinear_geometry: bool) -> f64 {
    let mu = 0.15;
    let rough = Contact { friction: Friction::coulomb(mu), ..fit(Interference::Length(DELTA)) };
    let contact = if swap { swapped(rough) } else { rough };
    let r = free_shaft(cells.0, cells.1, contact, NonlinearStatic { nonlinear_geometry, ..NonlinearStatic::default() }).solve();
    let c = &r.contacts[0];
    assert_eq!(c.interference, Some(DELTA));
    assert!(c.status.contains(&Status::Stick) && c.status.contains(&Status::Slip), "{:?}", c.status);
    for (t, p) in c.shear.iter().zip(&c.pressure) {
        let t = t.iter().map(|t| t * t).sum::<f64>().sqrt();
        assert!(t <= mu * p * 1.001, "{t} above {mu} × {p}");
    }
    assert!(c.force[1].abs() < 1e-5 * mu * c.normal_force, "{:?}", c.force);
    assert!(r.nonlinear.as_ref().unwrap().increments.len() <= 12);
    c.normal_force
}

/// Parts that are free along the axis contract differently as they are pressed together: the step
/// takes the friction of their ends with either surface as the main one, in small and finite
/// sliding.
#[test]
fn free_ends_slide_while_a_fit_with_friction_is_pressed() {
    for finite in [false, true] {
        let [n, swapped] = [false, true].map(|swap| pressed_with_free_ends(([8, 4], [12, 6]), swap, finite));
        assert!(off(n, swapped) < 1e-3, "{n} against {swapped}");
    }
}

/// The same on finer meshes, where it settles.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn free_ends_settle_as_the_mesh_is_refined() {
    for finite in [false, true] {
        for swap in [false, true] {
            let forces = [([8, 4], [12, 6]), ([16, 8], [24, 12]), ([16, 16], [24, 20])].map(|cells| pressed_with_free_ends(cells, swap, finite));
            println!("finite {finite}, swapped {swap}: normal force {:.4} {:.4} {:.4} N", forces[0], forces[1], forces[2]);
            assert!(off(forces[1], forces[2]) < 1e-3 && off(forces[1], forces[2]) < 0.5 * off(forces[0], forces[2]), "{forces:?}");
        }
    }
}

/// A force on its end pulls the shaft out when it exceeds the friction μ N the fit carries, with
/// the normal force N that is left on the pulled shaft, which contracts: a step to below that
/// converges, with the whole force in the joint; one beyond it has no equilibrium, stops where the
/// friction ends and says so.
#[test]
fn a_force_pulls_the_shaft_out_at_its_friction() {
    let mu = 0.15;
    let rough = Contact { friction: Friction::coulomb(mu), ..fit(Interference::Length(DELTA)) };
    for contact in [rough.clone(), swapped(rough)] {
        let mut b = free_shaft([8, 4], [12, 6], contact, linear());
        let pressed = b.solve();
        let nodes = b.nodes(SHAFT, |x| near(x[1], b.shape.length));
        b.model.add_set("end", Set { nodes, ..Set::default() }).unwrap();
        let pull = |share: f64| {
            let mut model = b.model.clone();
            let force = share * mu * pressed.contacts[0].normal_force;
            let load = Load::Force { target: Target::Set("end".into()), vector: [0.0, force, 0.0], distribution: Distribution::Total };
            model.add_load("pull", load).unwrap();
            let mut step = Step::new("Pull", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Press".into()), ..linear() }));
            step.boundary_conditions.insert("hub_outside".into());
            step.loads.insert("pull".into());
            model.add_step(step, None).unwrap();
            (force, solve_nonlinear_from(&model, Some("Pull"), &Limits::default(), Some(&pressed)))
        };
        let mut holds = 0.0;
        for share in [0.5, 0.8, 0.95] {
            let (force, pulled) = pull(share);
            let c = &pulled.unwrap().contacts[0];
            assert!(off(c.force[1].abs(), force) < 1e-5, "{} of {force}", c.force[1]);
            assert!(c.status.contains(&Status::Stick), "{:?}", c.status);
            holds = mu * c.normal_force;
        }
        let (force, pulled) = pull(1.05);
        let refused = pulled.unwrap_err().to_string();
        assert!(refused.contains("slide on each other as a whole"), "{refused}");
        let reached = refused.split("load factor ").nth(1).and_then(|s| s.split(' ').next()).and_then(|s| s.parse::<f64>().ok()).unwrap();
        println!("pulled out at {:.1} N, μ N = {holds:.1} N", reached * force);
        assert!(off(reached * force, holds) < 5e-3, "{} against {holds}", reached * force);
    }
}

/// Finite sliding (what a step does unless it is told otherwise) presses the parts to the same
/// fit as small sliding, but for the terms of relative size δ/b that Lamé's small strain leaves
/// out and, on facets that do not match, for the share of the facets' height in the thickness.
/// Newton converges quadratically: in a handful of iterations each time.
#[test]
fn finite_sliding_presses_to_the_same_fit() {
    let finite = NonlinearStatic { nonlinear_geometry: true, initial_increment: 0.5, ..NonlinearStatic::default() };
    let facets = |cells: usize| {
        let angle = FRAC_PI_2 / cells as f64;
        B * angle * angle / 8.0 / (B - A)
    };
    for (interference, drawn) in [(Interference::Length(DELTA), 0.0), (Interference::Length(DELTA), DELTA), (Interference::Mesh, DELTA)] {
        for (shape, tolerance) in [
            (Shape { shaft: [4, 2], hub: [6, 3], drawn, ..Shape::default() }, 0.0),
            (Shape { shaft: [3, 1], hub: [3, 2], around: Some([5, 5]), drawn, length: 0.005, ..Shape::default() }, 0.0),
            (Shape { shaft: [3, 2], hub: [4, 3], around: Some([4, 5]), drawn, ..Shape::default() }, facets(4)),
            (Shape { shaft: [3, 1], hub: [4, 2], around: Some([8, 11]), drawn, length: 0.005, ..Shape::default() }, facets(8)),
        ] {
            // The overlap of a mesh whose facets do not match is not the interference.
            if interference == Interference::Mesh && tolerance > 0.0 {
                continue;
            }
            let small = Built::new(&shape, fit(interference), linear()).solve();
            let large = Built::new(&shape, fit(interference), finite.clone()).solve();
            let (p, q) = (pressure(&small.contacts[0]), pressure(&large.contacts[0]));
            println!("{:?}: small {p:.5e}, finite {q:.5e}: {:.2e}", shape.around, off(q, p));
            assert!(off(q, p) < 5.0 * DELTA / B + tolerance, "{q} against {p}");
            assert_eq!(large.contacts[0].closed(), large.contacts[0].nodes.len());
            assert!(large.warnings.iter().all(|w| w.contains("overlap of the meshes")), "{:?}", large.warnings);
            for i in &large.nonlinear.as_ref().unwrap().increments {
                assert!(i.converged && i.iterations.iter().filter(|it| it.augmentation == 0).count() <= 6, "{i:?}");
            }
        }
    }
}

/// With friction, on facets that do not match, in small and finite sliding: Lamé's pressure stays
/// (nothing slides, the surfaces move apart along their normals), and the fit is as tight.
#[test]
fn a_quarter_with_friction_presses_to_the_same_fit() {
    for finite in [false, true] {
        let solve = |mu: f64| {
            let settings = NonlinearStatic { nonlinear_geometry: finite, initial_increment: 0.5, ..NonlinearStatic::default() };
            let contact = Contact { friction: Friction::coulomb(mu), ..fit(Interference::Length(DELTA)) };
            Built::new(&Shape { shaft: [3, 1], hub: [4, 2], around: Some([8, 11]), length: 0.005, ..Shape::default() }, contact, settings).solve()
        };
        let (without, with) = (solve(0.0), solve(0.15));
        let (p, q) = (pressure(&without.contacts[0]), pressure(&with.contacts[0]));
        println!("finite sliding {finite}: {p:.5e} without friction, {q:.5e} with it");
        assert!(off(q, p) < 5e-3 && with.warnings.is_empty(), "{q} against {p}, {:?}", with.warnings);
        assert_eq!(with.contacts[0].closed(), with.contacts[0].nodes.len());
    }
}

/// A shaft that goes on past its hub is pressed over the hub's length only, with ends of the two
/// that do not coincide; and one that starts flush with the hub is pressed over less of it once
/// it is pushed out: by the overlap that is left, and the bit the fit is carried on at its end.
#[test]
fn a_fit_presses_where_the_parts_overlap() {
    let settings = NonlinearStatic { initial_increment: 0.5, ..NonlinearStatic::default() };
    let shape = Shape { shaft: [4, 8], hub: [4, 7], length: 0.02, ..Shape::default() };
    let whole = Built::new(&shape, fit(Interference::Length(DELTA)), settings.clone()).solve();
    let around = 2.0 * PI * B;
    assert!(off(whole.contacts[0].closed_area.unwrap(), around * 0.02) < 1e-2);
    // The hub half as long as the shaft: its nodes on the shaft's.
    let mut short = Built::new(&shape, fit(Interference::Length(DELTA)), settings.clone());
    let nodes = short.nodes(HUB, |_| true);
    for n in nodes {
        let [x, y, z] = short.place(n);
        short.model.set_node(n, [x, 0.5 * y, z]).unwrap();
    }
    short.hold("short_hub_ends", HUB, [None, Some(0.0), None, None, None, None], |x| near(x[1], 0.0) || near(x[1], 0.01));
    let r = short.solve();
    assert!(off(r.contacts[0].closed_area.unwrap(), around * 0.01) < 0.15, "{:?}", r.contacts[0].closed_area);
    // Pushed out by a quarter of its length without friction.
    let mut pushed = Built::new(&shape, fit(Interference::Length(DELTA)), settings.clone());
    let nodes = pushed.nodes(SHAFT, |x| near(x[1], 0.0) || near(x[1], 0.02));
    pushed.model.add_set("out", Set { nodes, ..Set::default() }).unwrap();
    let values = [None, Some(0.005), None, None, None, None];
    pushed.model.add_boundary_condition("out", BoundaryCondition::Displacement { target: Target::Set("out".into()), values }).unwrap();
    let mut push = Step::new(
        "Push",
        Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Press".into()), initial_increment: 0.1, max_increment: 0.1, ..settings }),
    );
    push.boundary_conditions.extend(["hub_ends".to_string(), "out".to_string()]);
    pushed.model.add_step(push, None).unwrap();
    let r = pushed.solve_step("Push");
    let c = &r.contacts[0];
    println!(
        "pushed out by a quarter: {:.4e} m² closed of {:.4e}, {:.4e} N of {:.4e}",
        c.closed_area.unwrap(),
        around * 0.02,
        c.normal_force,
        whole.contacts[0].normal_force
    );
    assert!(off(c.closed_area.unwrap(), around * 0.015) < 0.02, "{:?}", c.closed_area);
    assert_eq!(c.interference, Some(DELTA));
}

/// Quadratic faces (hex20, mid-side nodes on the cylinders) come close to Lamé's pressure on one
/// element over each part's thickness, in small and finite sliding, on nodes that do not match.
#[test]
fn quadratic_faces_press_to_lame() {
    let shape = Shape { shaft: [1, 1], hub: [1, 1], around: Some([4, 5]), length: 0.005, solid: ElementKind::Hex20, ..Shape::default() };
    for finite in [false, true] {
        let settings = NonlinearStatic { nonlinear_geometry: finite, initial_increment: 0.25, max_increment: 1.0, ..NonlinearStatic::default() };
        let r = Built::new(&shape, fit(Interference::Length(DELTA)), settings).solve();
        let c = &r.contacts[0];
        println!("hex20, finite sliding {finite}: {:.4e} after {} augmentations", pressure(c), c.augmentations);
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        assert_eq!(c.closed(), c.nodes.len());
        assert!(off(pressure(c), lame_pressure()) < 0.01, "{}", pressure(c));
    }
}

/// The result is the same bit for bit on any number of threads.
#[test]
fn a_press_fit_does_not_depend_on_the_thread_count() {
    let shape = Shape { shaft: [3, 1], hub: [3, 2], around: Some([5, 6]), length: 0.005, ..Shape::default() };
    let b = Built::new(&shape, fit(Interference::Length(DELTA)), NonlinearStatic { nonlinear_geometry: true, ..linear() });
    let run = |threads| fieldcraft_parallel::with_threads(threads, || b.solve());
    let (one, many) = (run(1), run(4));
    assert_eq!(one.displacement, many.displacement);
    assert_eq!(one.contacts, many.contacts);
}

/// What the elements at the fit cannot take, and surfaces with nothing to press, are refused by
/// name; an overlap of the mesh that is not there is reported.
#[test]
fn what_an_interference_fit_refuses() {
    let shape = Shape { shaft: [4, 2], hub: [6, 2], ..Shape::default() };
    let refusal = |interference, drawn| Built::new(&Shape { drawn, ..shape.clone() }, fit(interference), linear()).refusal();
    // The elements at the fit are 5 mm thick on both sides.
    let e = refusal(Interference::Length(5.1e-3), 0.0);
    assert!(e.contains("contact `Fit`: the interference is 5.1000e-3 m at node") && e.contains("5.0000e-3 m thickness"), "{e}");
    let e = refusal(Interference::Length(1e9), 0.0);
    assert!(e.contains("contact `Fit`: the interference is 1.0000e9 m"), "{e}");
    for i in [Interference::Mesh, Interference::Length(DELTA)] {
        let e = refusal(i, 6e-3);
        assert!(e.contains("contact `Fit`: the meshes overlap by 6.0000e-3 m at node"), "{e}");
    }
    // Drawn far apart.
    let e = refusal(Interference::Length(DELTA), -0.015);
    assert!(e.contains("contact `Fit`: its surfaces do not face each other"), "{e}");
    // A load path that carries the interference past what its length alone would be.
    let path = NonlinearStatic { load_path: Some(vec![[0.0, 0.0], [0.5, 1e6], [1.0, 1.0]]), ..linear() };
    let e = Built::new(&shape, fit(Interference::Length(DELTA)), path).refusal();
    assert!(e.contains("contact `Fit`: the interference is 3.0000e1 m"), "{e}");
    // No overlap in the mesh.
    let r = Built::new(&shape, fit(Interference::Mesh), linear()).solve();
    assert!(r.warnings.iter().any(|w| w.contains("contact `Fit`: the meshes do not overlap")), "{:?}", r.warnings);
    assert_eq!((r.contacts[0].interference, r.contacts[0].normal_force), (Some(0.0), 0.0));
}

/// Linear analyses refuse the contact, whatever it is set to, by its name.
#[test]
fn linear_steps_refuse_an_interference_fit() {
    let mut b = Built::new(&Shape::default(), fit(Interference::Length(DELTA)), linear());
    let held = b.model.step("Press").unwrap().boundary_conditions.clone();
    b.model.add_step(Step { boundary_conditions: held, ..Step::new("Linear", Procedure::Static {}) }, None).unwrap();
    let e = fieldcraft_solver::solve_static(&b.model, Some("Linear"), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("contact (`Fit`)"), "{e}");
}
