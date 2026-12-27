//! Linear 2D magnetostatics against closed forms on triangles and quads, linear and quadratic
//! (docs/rfc/0004-magnetostatics.md): a patch of \(A_z\), a magnetized slab (the magnet source),
//! the Ampère force of two wires (Maxwell stress), and what the force refuses.
//!
//! The circular cases (a wire, a coaxial conductor, a magnetized cylinder) and the iron C-core are
//! the oracle cases `tests/oracle/mag-*`, with their convergence runs in
//! `crates/engine/tests/magnetostatic_oracle.rs`.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{
    BoundaryCondition, Electromagnetic, ElementKind, Formulation, Load, Material, Model, Procedure, Section, SectionKind, Set, Step, Target,
    VACUUM_PERMEABILITY,
};
use fieldcraft_solver::{Limits, MagnetostaticResult, solve_magnetostatic};

use fieldcraft_solver::magnetostatic::{BodyForce, MagneticBodyForce};

fn planar(body: &BodyForce) -> ([f64; 2], f64) {
    let MagneticBodyForce::Planar { force, torque } = body.load else { panic!("expected planar force") };
    (force, torque)
}

const KINDS: [ElementKind; 4] = [ElementKind::Tri3, ElementKind::Quad4, ElementKind::Tri6, ElementKind::Quad8];

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

/// A structured 2D mesh of `n` cells on the rectangle `origin` + `size`.
struct Grid {
    model: Model,
    xyz: BTreeMap<u32, [f64; 2]>,
}

fn grid(n: [usize; 2], origin: [f64; 2], size: [f64; 2], kind: ElementKind) -> Grid {
    let cells = [2 * n[0] + 1, 2 * n[1] + 1];
    let mut model = Model::default();
    let mut xyz = BTreeMap::new();
    let mut node = |model: &mut Model, i: [usize; 2]| -> u32 {
        let l = (1 + i[0] + cells[0] * i[1]) as u32;
        xyz.entry(l).or_insert_with(|| {
            let p = [origin[0] + size[0] * i[0] as f64 / (2 * n[0]) as f64, origin[1] + size[1] * i[1] as f64 / (2 * n[1]) as f64];
            model.set_node(l, [p[0], p[1], 0.0]).unwrap();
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
    Grid { model, xyz }
}

fn section(set: &str, material: &str) -> Section {
    Section {
        set: set.into(),
        material: material.into(),
        kind: SectionKind::PlaneStrain { thickness: 1.0 },
        formulation: Formulation::default(),
        reference_point: None,
    }
}

fn material(permeability: f64, magnetization: [f64; 2]) -> Material {
    Material { electromagnetic: Some(Electromagnetic { permittivity: 1.0, permeability, magnetization }), ..Material::default() }
}

/// A region of the model: a material and the elements it fills.
struct Region<'a> {
    name: &'a str,
    elements: Vec<u32>,
    permeability: f64,
    magnetization: [f64; 2],
    /// J_z (A/m²), when it carries a current.
    current: Option<f64>,
}

impl Grid {
    fn nodes_where(&self, f: impl Fn([f64; 2]) -> bool) -> Vec<u32> {
        self.xyz.iter().filter(|(_, p)| f(**p)).map(|(l, _)| *l).collect()
    }

    /// The centroid of an element's corner nodes.
    fn centroid(&self, label: u32) -> [f64; 2] {
        let Some(e) = self.model.element(label) else { return [f64::NAN; 2] };
        let corners = e.kind.corner_count();
        let c = e.nodes.iter().take(corners).filter_map(|n| self.xyz.get(n)).fold([0.0, 0.0], |s, p| [s[0] + p[0], s[1] + p[1]]);
        [c[0] / corners as f64, c[1] / corners as f64]
    }

    fn elements_where(&self, f: impl Fn([f64; 2]) -> bool) -> Vec<u32> {
        self.model.elements().keys().copied().filter(|l| f(self.centroid(*l))).collect()
    }

    /// Defines the regions (sets, materials, sections, and the J_z loads of the current ones), the
    /// nodes held at their own A_z (one condition per node), and one magnetostatic step that drives
    /// every current.
    fn define(&mut self, regions: &[Region], held: &[(u32, f64)]) {
        for r in regions {
            self.model.add_set(r.name, Set { elements: r.elements.clone(), ..Set::default() }).unwrap();
            self.model.add_material(r.name, material(r.permeability, r.magnetization)).unwrap();
            self.model.add_section(r.name, section(r.name, r.name)).unwrap();
            if let Some(j) = r.current {
                self.model.add_load(r.name, Load::CurrentDensity { set: r.name.into(), density: j }).unwrap();
            }
        }
        let mut step = Step::new("Step", Procedure::Magnetostatic {});
        for &(label, value) in held {
            let name = format!("a{label}");
            self.model.add_set(&name, Set { nodes: vec![label], ..Set::default() }).unwrap();
            self.model.add_boundary_condition(&name, BoundaryCondition::MagneticPotential { target: Target::Set(name.clone()), value }).unwrap();
            step.boundary_conditions.insert(name);
        }
        step.loads = regions.iter().filter(|r| r.current.is_some()).map(|r| r.name.to_string()).collect();
        self.model.add_step(step, None).unwrap();
    }

    fn solve(&self) -> MagnetostaticResult {
        solve_magnetostatic(&self.model, Some("Step"), &Limits::default()).unwrap()
    }
}

/// The nodes on the edge of the box of half-width `half`, each at A_z = `value(p)`.
fn box_nodes(g: &Grid, half: f64, value: impl Fn([f64; 2]) -> f64) -> Vec<(u32, f64)> {
    g.xyz.iter().filter(|(_, p)| (p[0].abs() - half).abs() < 1e-12 || (p[1].abs() - half).abs() < 1e-12).map(|(l, p)| (*l, value(*p))).collect()
}

#[test]
fn a_linear_az_on_the_boundary_gives_uniform_b() {
    // A_z = y on ∂Ω of the unit square, one condition per node: B = (1, 0, 0) to rounding on
    // every element kind (the patch test; Jin 2014, §8.2).
    for kind in KINDS {
        let mut g = grid([4, 4], [0.0, 0.0], [1.0, 1.0], kind);
        let all = g.model.elements().keys().copied().collect();
        g.model.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
        g.model.add_material("Air", material(1.0, [0.0, 0.0])).unwrap();
        g.model.add_section("air", section("all", "Air")).unwrap();
        let wall = g.nodes_where(|p| p[0] == 0.0 || p[0] == 1.0 || p[1] == 0.0 || p[1] == 1.0);
        let mut step = Step::new("Step", Procedure::Magnetostatic {});
        for &label in &wall {
            let name = format!("a{label}");
            g.model.add_set(&name, Set { nodes: vec![label], ..Set::default() }).unwrap();
            let value = g.xyz[&label][1];
            g.model.add_boundary_condition(&name, BoundaryCondition::MagneticPotential { target: Target::Set(name.clone()), value }).unwrap();
            step.boundary_conditions.insert(name);
        }
        g.model.add_step(step, None).unwrap();
        let r = g.solve();
        let expected = 0.5 / VACUUM_PERMEABILITY;
        assert!(near(r.magnetic_energy().unwrap(), expected, 1e-10));
        assert!(r.energies.iter().all(|e| near(e.density, expected, 1e-10)));
        for b in &r.b {
            assert!((b[0] - 1.0).abs() < 1e-10 && b[1].abs() < 1e-10 && b[2].abs() < 1e-10, "{kind:?} {b:?}");
        }
    }
}

#[test]
fn energy_matches_the_unreduced_system_with_prescribed_potential_and_sources() {
    use fieldcraft_fem::magnetostatic::Magnetostatic;
    for kind in KINDS {
        for axial in [false, true] {
            let solve = |scale: f64, boundary: f64, offset: f64, thickness: f64| {
                let mut g = grid([2, 2], [0.0; 2], [1.0; 2], kind);
                let regions = [Region {
                    name: "Coil",
                    elements: g.elements_where(|_| true),
                    permeability: 2.0,
                    magnetization: [0.0, scale],
                    current: Some(3.0 * scale),
                }];
                let held: Vec<_> = g
                    .nodes_where(|p| p[0] == 1.0)
                    .into_iter()
                    .map(|l| (l, VACUUM_PERMEABILITY * (boundary * (1.0 + g.xyz[&l][1]) + offset)))
                    .collect();
                if axial {
                    g.revolve(&regions, &held);
                } else {
                    g.define(&regions, &held);
                    let mut sec = section("Coil", "Coil");
                    sec.kind = SectionKind::PlaneStrain { thickness };
                    g.model.replace_section("Coil", sec).unwrap();
                }
                let r = g.solve();
                // Assemble an independent dense K before eliminating *any* row or column.
                let mut k = vec![vec![0.0; r.nodes.len()]; r.nodes.len()];
                let mut f = vec![0.0; r.nodes.len()];
                for e in g.model.elements().values() {
                    let xyz: Vec<_> = e.nodes.iter().map(|l| [g.xyz[l][0], g.xyz[l][1], 0.0]).collect();
                    let kernel = Magnetostatic::with_formulation(kind, &xyz, r.formulation).unwrap();
                    let ke = kernel.reluctivity(0.5 / VACUUM_PERMEABILITY).unwrap();
                    let j = kernel.current(3.0 * scale).unwrap();
                    let m = kernel.magnetization([0.0, 0.5 * scale]).unwrap();
                    let indices: Vec<_> = e.nodes.iter().map(|l| r.nodes.binary_search(l).unwrap()).collect();
                    for (i, &row) in indices.iter().enumerate() {
                        f[row] += j[i] + m[i];
                        for (j, &col) in indices.iter().enumerate() {
                            k[row][col] += ke.get(i, j);
                        }
                    }
                }
                let a = &r.potential;
                let expected = 0.5 * k.iter().zip(a).map(|(row, x)| x * row.iter().zip(a).map(|(v, y)| v * y).sum::<f64>()).sum::<f64>();
                let w = r.magnetic_energy().unwrap();
                assert!(w > 0.0 && near(w, expected, 1e-10), "{kind:?} axial={axial} {w} vs {expected}");
                if boundary == 0.0 && offset == 0.0 {
                    let work = a.iter().zip(f).map(|(v, load)| v * load).sum::<f64>();
                    assert!(near(2.0 * w, work, 1e-10));
                }
                w
            };
            solve(1.0, 0.0, 0.0, 1.0);
            let w = solve(1.0, 1.0, 0.0, 1.0);
            assert!(near(solve(-2.0, -2.0, 0.0, 1.0), 4.0 * w, 1e-10));
            if !axial {
                assert!(near(solve(1.0, 1.0, 3.0, 1.0), w, 1e-10));
                assert!(near(solve(1.0, 1.0, 0.0, 2.0), w, 1e-10));
            }
        }
    }
}

#[test]
fn a_magnet_slab_has_the_closed_form_field() {
    // A strip 0 ≤ y ≤ 1 with A_z = 0 on y = 0 and y = 1 and a magnet of relative permeability μr
    // and magnetization (M, 0) over a fraction t of it, in air elsewhere. B_x depends on y only;
    // H_x is continuous and ∫B_x dy = A_z(1) − A_z(0) = 0, so with B = μ0 μr H + μ0 M in the magnet
    //   B_magnet = μ0 M (1 − t) / (1 − t + μr t),   B_air = −μ0 M t / (1 − t + μr t).
    // The source is curl(M/μr), not curl M: μr = 1.05 (NdFeB) is a 5 % difference.
    let (mu_r, m, t) = (1.05, 8.0e5, 0.5);
    let denominator = 1.0 - t + mu_r * t;
    let (b_magnet, b_air) = (VACUUM_PERMEABILITY * m * (1.0 - t) / denominator, -VACUUM_PERMEABILITY * m * t / denominator);
    for kind in KINDS {
        let mut g = grid([4, 8], [0.0, 0.0], [1.0, 1.0], kind);
        let inside = |c: [f64; 2]| c[1] > 0.25 && c[1] < 0.75;
        let regions = [
            Region { name: "magnet", elements: g.elements_where(inside), permeability: mu_r, magnetization: [m, 0.0], current: None },
            Region { name: "air", elements: g.elements_where(|c| !inside(c)), permeability: 1.0, magnetization: [0.0, 0.0], current: None },
        ];
        let held: Vec<(u32, f64)> = g.nodes_where(|p| p[1] == 0.0 || p[1] == 1.0).into_iter().map(|l| (l, 0.0)).collect();
        g.define(&regions, &held);
        let r = g.solve();
        for e in &r.elements {
            let want = if inside(g.centroid(e.label)) { b_magnet } else { b_air };
            for p in &e.points {
                assert!(near(p.b[0], want, 1e-9) && p.b[1].abs() < 1e-9 * want.abs(), "{kind:?} element {}: {:?} want {want}", e.label, p.b);
            }
        }
    }
}

/// Side of a square wire and spacing of the two wires' centres (m).
const WIRE_SIDE: f64 = 0.1;
const WIRE_SPACING: f64 = 0.5;

/// The force per unit depth on the left of two square wires (side `WIRE_SIDE`, current 1 A each, at
/// ±`WIRE_SPACING`/2 on the x axis; `sign` −1 reverses the right wire's current) in a square box of
/// half-width 1 whose edge holds the free-space A_z of the two filaments. Cells are `WIRE_SIDE`/`per_side`
/// wide, so `per_side` must be even for the wire edges to fall on grid lines.
fn two_wire_force(per_side: usize, kind: ElementKind, sign: f64) -> [f64; 2] {
    let (s, d, half) = (WIRE_SIDE, WIRE_SPACING, 1.0);
    let n = (2.0 * half / s).round() as usize * per_side;
    let mut g = grid([n, n], [-half, -half], [2.0 * half, 2.0 * half], kind);
    let wire = |g: &Grid, x: f64| g.elements_where(move |c| (c[0] - x).abs() < s / 2.0 && c[1].abs() < s / 2.0);
    let (left, right) = (wire(&g, -d / 2.0), wire(&g, d / 2.0));
    let rest = g.elements_where(|c| (c[0].abs() - d / 2.0).abs() >= s / 2.0 || c[1].abs() >= s / 2.0);
    let regions = [
        Region { name: "left", elements: left, permeability: 1.0, magnetization: [0.0, 0.0], current: Some(1.0 / (s * s)) },
        Region { name: "right", elements: right, permeability: 1.0, magnetization: [0.0, 0.0], current: Some(sign / (s * s)) },
        Region { name: "air", elements: rest, permeability: 1.0, magnetization: [0.0, 0.0], current: None },
    ];
    // A_z = −(μ0/4π)[ln((x + d/2)² + y²) + sign · ln((x − d/2)² + y²)]: the two filaments' potential.
    let filaments = |p: [f64; 2]| {
        let r2 = |x: f64| (p[0] - x) * (p[0] - x) + p[1] * p[1];
        -VACUUM_PERMEABILITY / (4.0 * std::f64::consts::PI) * ((r2(-d / 2.0)).ln() + sign * (r2(d / 2.0)).ln())
    };
    let held = box_nodes(&g, half, filaments);
    g.define(&regions, &held);
    let r = g.solve();
    r.bodies.iter().find(|b| b.name == "left").map(|b| planar(b).0).unwrap()
}

fn ampere(d: f64) -> f64 {
    VACUUM_PERMEABILITY / (2.0 * std::f64::consts::PI * d)
}

/// The closed force per unit depth of the two square wires, the filament force less its
/// multipole correction (s/d)⁴/30 (Griffiths 2013, §5.2.2; the square's ⟨z⁴⟩ = −s⁴/60).
fn wire_reference() -> f64 {
    ampere(WIRE_SPACING) * (1.0 - (WIRE_SIDE / WIRE_SPACING).powi(4) / 30.0)
}

#[test]
fn equal_currents_attract_and_opposite_currents_repel() {
    // Equal currents in two parallel wires attract, F/ℓ = μ0 I² / (2π d) toward the other wire
    // (Griffiths 2013, §5.2.2); opposite currents repel by the same magnitude.
    let want = wire_reference();
    let attract = two_wire_force(2, ElementKind::Quad4, 1.0);
    let repel = two_wire_force(2, ElementKind::Quad4, -1.0);
    assert!(attract[0] > 0.0 && repel[0] < 0.0, "{attract:?} {repel:?}");
    // Quad4 at two cells per wire side: the measured errors are 1.8e-3 (attract) and 2.0e-3 (repel),
    // of second order; 4e-3 is twice the error of the mesh √2 coarser.
    assert!(near(attract[0], want, 4e-3) && near(-repel[0], want, 4e-3), "{attract:?} {repel:?} want {want}");
}

#[test]
fn the_two_wire_force_converges_at_second_order() {
    // The error against the closed force by cells per wire side, for every kind. Each kind's error
    // at two cells per side is below its budget, and the observed order log₂(e(k)/e(2k)) is at
    // least 1.8 (the linear elements measure 1.92–1.99, the quadratic 2.7–2.9).
    let want = wire_reference();
    let error = |per_side, kind| (two_wire_force(per_side, kind, 1.0)[0] / want - 1.0).abs();
    let cases = [
        (ElementKind::Tri3, 6.4e-3, vec![2, 4, 8]),
        (ElementKind::Quad4, 3.7e-3, vec![2, 4, 8]),
        (ElementKind::Tri6, 3.0e-4, vec![2, 4]),
        (ElementKind::Quad8, 2.1e-4, vec![2, 4]),
    ];
    for (kind, budget, sides) in cases {
        let errors: Vec<f64> = sides.iter().map(|k| error(*k, kind)).collect();
        for (k, e) in sides.iter().zip(&errors) {
            println!("{kind:?} per_side {k}: error {e:.3e}");
        }
        assert!(errors[0] < budget, "{kind:?}: error {:.3e} at per_side 2 above {budget:.1e}", errors[0]);
        for (pair, k) in errors.windows(2).zip(sides.windows(2)) {
            let order = (pair[0] / pair[1]).log2();
            println!("{kind:?} order from per_side {} to {}: {order:.2}", k[0], k[1]);
            assert!(order >= 1.8, "{kind:?}: order {order:.2} from per_side {} to {}", k[0], k[1]);
        }
    }
}

#[test]
fn a_symmetric_body_keeps_its_zero_force() {
    // A 2 × 2-cell wire at the centre of a symmetric box feels no net force; the set still has its entry.
    let (s, half) = (0.1, 1.0);
    let n = (2.0 * half / s) as usize;
    let mut g = grid([n, n], [-half, -half], [2.0 * half, 2.0 * half], ElementKind::Quad4);
    let wire = g.elements_where(|c| c[0].abs() < s && c[1].abs() < s);
    let rest = g.elements_where(|c| c[0].abs() >= s || c[1].abs() >= s);
    let regions = [
        Region { name: "wire", elements: wire, permeability: 1.0, magnetization: [0.0, 0.0], current: Some(1.0 / (4.0 * s * s)) },
        Region { name: "air", elements: rest, permeability: 1.0, magnetization: [0.0, 0.0], current: None },
    ];
    let held = box_nodes(&g, half, |_| 0.0);
    g.define(&regions, &held);
    let r = g.solve();
    let body = r.bodies.iter().find(|b| b.name == "wire").expect("the wire has an entry");
    let scale = ampere(0.1);
    assert!(planar(body).0.iter().all(|f| f.abs() < 1e-9 * scale) && planar(body).1.abs() < 1e-9 * scale, "{body:?}");
}

#[test]
fn a_body_that_meets_iron_has_no_force_and_a_warning() {
    // A 0.2 m wire against a 0.2 m iron block, in air: the wire's layer holds iron and the iron's
    // layer holds the current-carrying wire, neither is vacuum, so both are left out with a warning.
    let (s, half) = (0.2, 1.0);
    let n = (2.0 * half / 0.1) as usize;
    let mut g = grid([n, n], [-half, -half], [2.0 * half, 2.0 * half], ElementKind::Quad4);
    let in_wire = |c: [f64; 2]| (c[0] + s).abs() < s / 2.0 && c[1].abs() < s / 2.0;
    let in_iron = |c: [f64; 2]| c[0].abs() < s / 2.0 && c[1].abs() < s / 2.0;
    let wire = g.elements_where(in_wire);
    let iron = g.elements_where(in_iron);
    let rest = g.elements_where(|c| !in_wire(c) && !in_iron(c));
    let regions = [
        Region { name: "wire", elements: wire, permeability: 1.0, magnetization: [0.0, 0.0], current: Some(1.0 / (s * s)) },
        Region { name: "iron", elements: iron, permeability: 1000.0, magnetization: [0.0, 0.0], current: None },
        Region { name: "air", elements: rest, permeability: 1.0, magnetization: [0.0, 0.0], current: None },
    ];
    let held = box_nodes(&g, half, |_| 0.0);
    g.define(&regions, &held);
    let r = g.solve();
    for set in ["wire", "iron"] {
        assert!(r.bodies.iter().all(|b| b.name != set), "{:?}", r.bodies);
        assert!(r.warnings.iter().any(|w| w.contains(&format!("set `{set}`")) && w.contains("not air")), "{set}: {:?}", r.warnings);
    }
}

#[test]
fn a_body_with_a_cell_of_air_to_iron_keeps_its_force() {
    // The same pair with one 0.1 m cell of air between them: both layers are vacuum, so both keep
    // their force, the iron pulled toward the wire (−x) and the wire toward the iron (+x).
    let (s, half) = (0.2, 1.0);
    let n = (2.0 * half / 0.1) as usize;
    let mut g = grid([n, n], [-half, -half], [2.0 * half, 2.0 * half], ElementKind::Quad4);
    let in_wire = |c: [f64; 2]| (c[0] + 0.3).abs() < s / 2.0 && c[1].abs() < s / 2.0;
    let in_iron = |c: [f64; 2]| c[0].abs() < s / 2.0 && c[1].abs() < s / 2.0;
    let wire = g.elements_where(in_wire);
    let iron = g.elements_where(in_iron);
    let rest = g.elements_where(|c| !in_wire(c) && !in_iron(c));
    let regions = [
        Region { name: "wire", elements: wire, permeability: 1.0, magnetization: [0.0, 0.0], current: Some(1.0 / (s * s)) },
        Region { name: "iron", elements: iron, permeability: 1000.0, magnetization: [0.0, 0.0], current: None },
        Region { name: "air", elements: rest, permeability: 1.0, magnetization: [0.0, 0.0], current: None },
    ];
    let held = box_nodes(&g, half, |_| 0.0);
    g.define(&regions, &held);
    let r = g.solve();
    let wire = r.bodies.iter().find(|b| b.name == "wire").expect("the wire has a force");
    let iron = r.bodies.iter().find(|b| b.name == "iron").expect("the iron has a force");
    assert!(planar(wire).0[0] > 0.0 && planar(iron).0[0] < 0.0, "{wire:?} {iron:?}");
}

#[test]
fn solid_sections_are_refused() {
    let mut g = grid([2, 2], [0.0, 0.0], [1.0, 1.0], ElementKind::Quad4);
    let all = g.model.elements().keys().copied().collect();
    g.model.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    g.model.add_material("Air", material(1.0, [0.0, 0.0])).unwrap();
    g.model.add_section("solid", Section { kind: SectionKind::Solid {}, ..section("all", "Air") }).unwrap();
    g.model.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    g.model.add_boundary_condition("far", BoundaryCondition::MagneticPotential { target: Target::Set("n1".into()), value: 0.0 }).unwrap();
    let mut step = Step::new("Step", Procedure::Magnetostatic {});
    step.boundary_conditions = BTreeSet::from(["far".into()]);
    g.model.add_step(step, None).unwrap();
    let e = solve_magnetostatic(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("plane"), "{e}");
}

impl Grid {
    fn revolve(&mut self, regions: &[Region], held: &[(u32, f64)]) {
        self.define(regions, held);
        for region in regions {
            let mut sec = section(region.name, region.name);
            sec.kind = SectionKind::Axisymmetric { twist: false };
            self.model.replace_section(region.name, sec).unwrap();
        }
    }
}

#[test]
fn azimuthal_potential_has_the_regular_axis_limit() {
    // A_phi = r(1+Gz)/2, B = (-Gr/2, 1+Gz). A triangle needs order 2 for rz.
    for kind in KINDS {
        for inner in [0.0, 0.5] {
            let mut g = grid([6, 8], [inner, -1.0], [1.0, 2.0], kind);
            let grad = if kind == ElementKind::Tri3 { 0.0 } else { 1.0 };
            let a = |[r, z]: [f64; 2]| 0.5 * r * (1.0 + grad * z);
            let held: Vec<_> = g
                .xyz
                .iter()
                .filter(|(_, p)| p[0] > 0.0 && (p[0] == inner || p[0] == inner + 1.0 || p[1].abs() == 1.0))
                .map(|(l, p)| (*l, a(*p)))
                .collect();
            g.revolve(
                &[Region { name: "Air", elements: g.elements_where(|_| true), permeability: 1.0, magnetization: [0.0; 2], current: None }],
                &held,
            );
            let result = g.solve();
            // Integrate |B|² over the whole annulus with the 2πr Jacobian.
            let outer = inner + 1.0;
            let expected = std::f64::consts::PI / VACUUM_PERMEABILITY
                * ((outer.powi(2) - inner.powi(2)) * (1.0 + grad * grad / 3.0) + grad * grad * (outer.powi(4) - inner.powi(4)) / 8.0);
            assert!(near(result.magnetic_energy().unwrap(), expected, 1e-10));
            for ((label, b), v) in result.nodes.iter().zip(&result.b).zip(&result.potential) {
                let [r, z] = g.xyz[label];
                assert!((v - a([r, z])).abs() < 1e-11, "{kind:?} {r} {z} {v}");
                assert!((b[0] + grad * r / 2.0).abs() < 1e-10 && (b[1] - 1.0 - grad * z).abs() < 1e-10, "{kind:?} {r} {z} {b:?}");
            }
        }
    }
}

#[test]
fn an_annulus_needs_a_magnetic_potential_reference() {
    let mut g = grid([3, 2], [1.0, 0.0], [1.0, 1.0], ElementKind::Quad4);
    g.revolve(&[Region { name: "Coil", elements: g.elements_where(|_| true), permeability: 1.0, magnetization: [0.0; 2], current: Some(1.0) }], &[]);
    let error = solve_magnetostatic(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(error.contains("magnetic-potential boundary condition"), "{error}");
}

#[test]
fn a_floating_coil_needs_its_own_reference() {
    let mut g = grid([2, 1], [0.0, 0.0], [2.0, 1.0], ElementKind::Quad4);
    // Split the interface at r=1: the coil touches the air geometrically but shares no nodes.
    g.model.set_node(21, [1.0, 0.0, 0.0]).unwrap();
    g.model.set_node(22, [1.0, 1.0, 0.0]).unwrap();
    g.model.set_element(2, ElementKind::Quad4, vec![21, 5, 15, 22]).unwrap();
    g.revolve(
        &[
            Region { name: "Air", elements: vec![1], permeability: 1.0, magnetization: [0.0; 2], current: None },
            Region { name: "Coil", elements: vec![2], permeability: 1.0, magnetization: [0.0; 2], current: Some(1.0) },
        ],
        &[(3, 0.0)],
    );
    let diagnostics = g.model.check();
    let result = solve_magnetostatic(&g.model, None, &Limits::default());
    assert!(result.is_err(), "the solver accepted a floating coil, diagnostics {diagnostics:?}");
    let error = result.unwrap_err().to_string();
    assert!(error.contains("node 5"), "{error}");
    assert!(diagnostics.iter().any(|d| d.message.contains("magnetic potential") && d.message.contains("node 5")), "{diagnostics:?}");

    g.model.add_set("reference", Set { nodes: vec![5], ..Set::default() }).unwrap();
    g.model
        .add_boundary_condition("reference", BoundaryCondition::MagneticPotential { target: Target::Set("reference".into()), value: 0.0 })
        .unwrap();
    g.model.set_boundary_condition_active("Step", "reference", true).unwrap();
    // The air needs no explicit condition once only the axis holds it.
    g.model.set_boundary_condition_active("Step", "a3", false).unwrap();
    let diagnostics = g.model.check();
    assert!(!diagnostics.iter().any(|d| d.message.contains("magnetic potential is undetermined")), "{diagnostics:?}");
    g.solve();
}

#[test]
fn thick_solenoid_obeys_amperes_law() {
    // Translation invariance: natural conditions at the ends and at r=3
    // impose H_r=0 and H_z=0 respectively. Ampère gives Bz/mu0 = 1, 2-r, 0.
    for n in [4, 8, 16] {
        let mut g = grid([3 * n, 2], [0.0, 0.0], [3.0, 1.0], ElementKind::Quad4);
        let coil = |[r, _]: [f64; 2]| (1.0..2.0).contains(&r);
        g.revolve(
            &[
                Region { name: "Air", elements: g.elements_where(|p| !coil(p)), permeability: 1.0, magnetization: [0.0; 2], current: None },
                Region { name: "Coil", elements: g.elements_where(coil), permeability: 1.0, magnetization: [0.0; 2], current: Some(1.0) },
            ],
            &[],
        );
        let result = g.solve();
        assert!(result.bodies.is_empty());
        for p in result.elements.iter().flat_map(|e| &e.points) {
            let exact = (2.0 - p.xyz[0]).clamp(0.0, 1.0);
            assert!((p.b[1] / VACUUM_PERMEABILITY - exact).abs() < 1.0 / n as f64, "{p:?}");
        }
    }
}

fn axial(result: &MagnetostaticResult, name: &str) -> f64 {
    let b = result.bodies.iter().find(|b| b.name == name).unwrap();
    let MagneticBodyForce::Axisymmetric { axial_force } = b.load else { panic!("expected axial force") };
    axial_force
}

// Cylinder of radius and half-height 1 in a box of half-width L. Superpose
// the source-free gradient field above by prescribing its trace on the box.
fn cylinder(n: usize, l: usize, gradient: f64, coil: bool, sphere: bool, mu: f64) -> MagnetostaticResult {
    let size = l as f64;
    let mut g = grid([n * l, 2 * n * l], [0.0, -size], [size, 2.0 * size], ElementKind::Quad4);
    let magnet = |[r, z]: [f64; 2]| if sphere { r * r + z * z < 1.0 } else { r < 1.0 && z.abs() < 1.0 };
    let winding = |[r, z]: [f64; 2]| coil && (1.0..2.0).contains(&r) && (2.0..3.0).contains(&z);
    let mut regions = vec![
        Region { name: "Air", elements: g.elements_where(|p| !magnet(p) && !winding(p)), permeability: 1.0, magnetization: [0.0; 2], current: None },
        Region { name: "Magnet", elements: g.elements_where(magnet), permeability: mu, magnetization: [0.0, 1.0], current: None },
    ];
    if coil {
        regions.push(Region { name: "Coil", elements: g.elements_where(winding), permeability: 1.0, magnetization: [0.0; 2], current: Some(1.0) });
    }
    let held = box_nodes(&g, size, |[r, z]| gradient * r * z / 2.0);
    g.revolve(&regions, &held);
    g.solve()
}

#[test]
fn axial_stress_measures_total_force_in_a_gradient() {
    // Fz = M V dBz/dz (Griffiths §6.1), M=1, V=2 pi. The magnet's
    // own field has zero net force by reflection symmetry about z=0.
    let scale = std::f64::consts::TAU * VACUUM_PERMEABILITY;
    // Relative errors at 2,4,8 cells per radius: 3.37%, 1.06%, 0.31%.
    let mut previous = 0.04;
    for (n, l, sign) in [(2, 3, 1.0), (4, 3, 1.0), (8, 3, 1.0), (8, 5, 1.0), (4, 3, -1.0), (4, 3, 0.0)] {
        let r = cylinder(n, l, sign * VACUUM_PERMEABILITY, false, false, 1.0);
        let f = axial(&r, "Magnet") / scale;
        let error = (f - sign).abs();
        if l == 3 && sign > 0.0 {
            assert!(error < previous, "{n} cells per radius: {error}");
            previous = error;
        }
        let bound = if sign == 0.0 {
            1e-12
        } else if n == 8 {
            0.004
        } else {
            0.04
        };
        assert!(error < bound, "n={n} L={l} sign={sign}, F/(MVG)={f}");
    }
}

#[test]
fn cylinder_and_sphere_axis_fields() {
    // Bound current on the cylinder = finite solenoid (Griffiths §5.4);
    // sphere H = -M_total/3 (§6.2), with M_total = M + (mu_r-1) H.
    for (sphere, mu, exact) in [(false, 1.0, 1.0 / 2.0f64.sqrt()), (true, 1.0, 2.0 / 3.0), (true, 2.0, 0.5)] {
        // The sphere is stair-stepped. Compare the center field on three
        // grids, then double-check the fine grid in a larger air box.
        let mut previous: Option<f64> = None;
        for (n, l) in [(2, 5), (4, 5), (8, 5), (8, 8)] {
            let r = cylinder(n, l, 0.0, false, sphere, mu);
            let center = r.b[n * l * (n * l + 1)][1] / VACUUM_PERMEABILITY;
            if let Some(old) = previous {
                if l == 5 && sphere {
                    assert!((center - exact).abs() < (old - exact).abs());
                }
                if l == 8 {
                    assert!(near(center, exact, 0.012), "sphere={sphere}, mu={mu}: {center}");
                    if !sphere {
                        assert!((center - exact).abs() < (old - exact).abs());
                    }
                }
            }
            previous = Some(center);
        }
    }
}

#[test]
fn magnet_coil_forces_converge_to_the_lorentz_integral() {
    // J_phi = 1. Integrate -J_phi Br over the winding independently of
    // the stress layer, using the quad4 full rule on squares of side 1/n.
    let mut previous = 0.06;
    for (n, l) in [(2, 6), (4, 6), (8, 6), (8, 9), (8, 12)] {
        let r = cylinder(n, l, 0.0, true, false, 1.0);
        let lorentz: f64 = r
            .elements
            .iter()
            .flat_map(|e| &e.points)
            .filter(|p| (1.0..2.0).contains(&p.xyz[0]) && (2.0..3.0).contains(&p.xyz[1]))
            .map(|p| -std::f64::consts::TAU * p.xyz[0] * p.b[0] / (4 * n * n) as f64)
            .sum();
        assert!(lorentz < 0.0);
        let f = axial(&r, "Coil");
        let error = (f / lorentz - 1.0).abs();
        if l == 6 {
            // 5.17%, 1.01%, 0.23% on consecutive grids.
            assert!(error < previous);
            previous = error;
        }
        if n == 8 {
            assert!(error < 0.003);
        }
        // A finite box can carry stress. At L >= 9 the residual imbalance
        // is below the fine-grid stress integration error.
        if l >= 9 {
            assert!(near(axial(&r, "Magnet"), -f, 0.003));
        }
    }
}
