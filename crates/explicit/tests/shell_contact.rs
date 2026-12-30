//! Contact on the sides of explicit shells, against momentum, Coulomb friction and the absence
//! of contact:
//!
//! - equal free plates collide and exchange their velocities, touching when their sides meet
//!   (half a thickness from the middle surface, wherever the section's offset puts the nodes);
//! - a plate sliding on a solid stops after v₀/(μ g) at v₀²/(2 μ g);
//! - a sheet pulled between two solids rubs on both, on each with μ times the force pressing them;
//! - a strip that only bends moves bit for bit as without contact.

use fieldcraft_explicit::{ExplicitResult, Limits, solve_explicit};
use fieldcraft_model::*;

const THICKNESS: f64 = 0.1;

struct Mesh {
    model: Model,
    node: u32,
    element: u32,
}

impl Mesh {
    fn new() -> Mesh {
        let mut model = Model::default();
        let elastic = Elastic::Isotropic { young: 1.0e5, poisson: 0.3 };
        model.add_material("Mat", Material { elastic: Some(elastic), density: Some(1.0), ..Material::default() }).unwrap();
        Mesh { model, node: 1, element: 1 }
    }

    /// The labels of the nodes of a grid of `n` cells from `origin`, and a cell corner's label.
    fn grid(&mut self, origin: [f64; 3], size: [f64; 3], n: [u32; 3]) -> (Vec<u32>, impl Fn(u32, u32, u32) -> u32 + use<>) {
        let base = self.node;
        let at = move |i: u32, j: u32, k: u32| base + i + (n[0] + 1) * (j + (n[1] + 1) * k);
        let mut nodes = Vec::new();
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    let part = [f64::from(i) / f64::from(n[0]), f64::from(j) / f64::from(n[1]), f64::from(k) / f64::from(n[2].max(1))];
                    self.model.set_node(at(i, j, k), std::array::from_fn(|d| origin[d] + size[d] * part[d])).unwrap();
                    nodes.push(at(i, j, k));
                }
            }
        }
        self.node += nodes.len() as u32;
        (nodes, at)
    }

    fn element(&mut self, kind: ElementKind, nodes: Vec<u32>) -> u32 {
        let label = self.element;
        self.model.set_element(label, kind, nodes).unwrap();
        self.element += 1;
        label
    }

    /// Sets `name` (elements and nodes), `name-1` and `name-2` (their faces 1 and 2), and a section on them.
    fn part(&mut self, name: &str, nodes: Vec<u32>, elements: Vec<u32>, kind: SectionKind, integration: Integration) {
        for face in [1, 2] {
            let faces = elements.iter().map(|e| ElementFace { element: *e, face }).collect();
            self.model.add_set(&format!("{name}-{face}"), Set { faces, ..Set::default() }).unwrap();
        }
        self.model.add_set(name, Set { elements, nodes, ..Set::default() }).unwrap();
        let formulation = Formulation { integration, ..Formulation::default() };
        self.model.add_section(name, Section { set: name.into(), material: "Mat".into(), kind, formulation, reference_point: None }).unwrap();
    }

    /// A horizontal plate of shells with its nodes at height `corner[2]`, their normals up.
    fn plate(&mut self, name: &str, corner: [f64; 3], size: [f64; 2], n: [u32; 2], kind: ElementKind, offset: f64) {
        let (nodes, at) = self.grid(corner, [size[0], size[1], 0.0], [n[0], n[1], 0]);
        let mut elements = Vec::new();
        for j in 0..n[1] {
            for i in 0..n[0] {
                let [a, b, c, d] = [at(i, j, 0), at(i + 1, j, 0), at(i + 1, j + 1, 0), at(i, j + 1, 0)];
                if kind == ElementKind::Quad4 {
                    elements.push(self.element(kind, vec![a, b, c, d]));
                } else {
                    elements.push(self.element(kind, vec![a, b, c]));
                    elements.push(self.element(kind, vec![a, c, d]));
                }
            }
        }
        let integration = if kind == ElementKind::Quad4 { Integration::Reduced } else { Integration::Full };
        self.part(name, nodes, elements, SectionKind::Shell { thickness: THICKNESS, offset, points: 3 }, integration);
    }

    /// A block of hexahedra; its faces 1 are its bottom and faces 2 its top when it is one cell high.
    fn block(&mut self, name: &str, corner: [f64; 3], size: [f64; 3], n: [u32; 2]) {
        let (nodes, at) = self.grid(corner, size, [n[0], n[1], 1]);
        let mut elements = Vec::new();
        for j in 0..n[1] {
            for i in 0..n[0] {
                let ring = |k: u32| [at(i, j, k), at(i + 1, j, k), at(i + 1, j + 1, k), at(i, j + 1, k)];
                elements.push(self.element(ElementKind::Hex8, [ring(0), ring(1)].concat()));
            }
        }
        self.part(name, nodes, elements, SectionKind::Solid {}, Integration::Reduced);
    }

    fn contact(&mut self, name: &str, surfaces: ContactSurfaces, friction: Friction, penalty_scale: f64) {
        self.model.add_contact(name, Contact { surfaces, friction, penalty_scale, initial_penetration: InitialPenetration::Refuse }).unwrap();
    }

    fn step(&mut self, step: ExplicitDynamic, bcs: &[(&str, BoundaryCondition)], loads: &[(&str, Load)]) {
        self.model.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        for (name, bc) in bcs {
            self.model.add_boundary_condition(name, bc.clone()).unwrap();
            self.model.set_boundary_condition_active("Dynamic", name, true).unwrap();
        }
        for (name, load) in loads {
            self.model.add_load(name, load.clone()).unwrap();
            self.model.set_load_active("Dynamic", name, true).unwrap();
        }
    }

    fn solve(&self) -> ExplicitResult {
        let r = solve_explicit(&self.model, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed);
        r
    }

    /// The mean of the last frame's `field` over the nodes of a set.
    fn mean(&self, r: &ExplicitResult, set: &str, field: &[[f64; 3]]) -> [f64; 3] {
        let nodes = &self.model.sets()[set].nodes;
        let at = |n: &u32| field[r.nodes.iter().position(|l| l == n).unwrap()];
        std::array::from_fn(|d| nodes.iter().map(|n| at(n)[d]).sum::<f64>() / nodes.len() as f64)
    }

    /// The last velocity of the centre of mass of a part of equal elements: each node weighs as
    /// many of them as it is in.
    fn drift(&self, r: &ExplicitResult, set: &str) -> [f64; 3] {
        let velocity = &r.frames.last().unwrap().velocity;
        let (mut sum, mut count) = ([0.0; 3], 0.0);
        for e in &self.model.sets()[set].elements {
            for n in &self.model.element(*e).unwrap().nodes {
                let v = velocity[r.nodes.iter().position(|l| l == n).unwrap()];
                sum = std::array::from_fn(|d| sum[d] + v[d]);
                count += 1.0;
            }
        }
        sum.map(|s| s / count)
    }
}

fn launched(end: f64, set: &str, velocity: [f64; 3]) -> ExplicitDynamic {
    let mut step = ExplicitDynamic::new(end);
    step.initial_velocities = vec![InitialVelocity { set: set.into(), velocity }];
    step
}

/// A plate thrown at an equal one at rest stops and the other leaves with its velocity. They touch
/// when their sides meet: the nodes of the upper plate are at its middle, its top or its bottom,
/// and it starts the same gap away each time. The meshes do not match.
#[test]
fn plates_collide_at_their_sides_and_exchange_their_velocities() {
    let gap = 0.01;
    for (offset, kind, pair) in
        [(0.0, ElementKind::Quad4, false), (0.0, ElementKind::Tri3, true), (0.5, ElementKind::Quad4, true), (-0.5, ElementKind::Tri3, false)]
    {
        let mut m = Mesh::new();
        m.plate("lower", [0.0; 3], [1.0, 1.0], [2, 2], ElementKind::Quad4, 0.0);
        // The bottom of the upper plate is (1/2 + offset) t below its nodes.
        let height = 0.5 * THICKNESS + gap + (0.5 + offset) * THICKNESS;
        m.plate("upper", [0.0, 0.0, height], [1.0, 1.0], [3, 3], kind, offset);
        let surfaces = if pair {
            ContactSurfaces::Pair { main: "lower-1".into(), secondary: "upper-2".into() }
        } else {
            ContactSurfaces::General { surface: None }
        };
        m.contact("hit", surfaces, Friction::NONE, 0.1);
        m.step(launched(0.06, "lower", [0.0, 0.0, 1.0]), &[], &[]);
        let r = m.solve();
        // Mass-weighted: the nodes of a plate do not carry equal masses, so an equal-weight mean can hide a momentum error.
        let (lower, upper) = (m.drift(&r, "lower")[2], m.drift(&r, "upper")[2]);
        let first = r.contacts[0].first_contact.unwrap();
        eprintln!(
            "{} offset {offset}: velocities {lower:.5}, {upper:.5}; touching at {first:.5} ({gap}), {:.2e} deep",
            kind.name(),
            r.contacts[0].max_penetration
        );
        assert!((lower + upper - 1.0).abs() < 1e-9, "momentum: {lower} + {upper}");
        assert!(lower.abs() < 0.01 && (upper - 1.0).abs() < 0.01, "{lower} {upper}");
        assert!(first >= gap && first < gap + 2.0 * r.initial_increment, "{first}");
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "{:?}", r.energy);
    }
}

/// Coulomb friction between a shell and a solid: deceleration μ g.
#[test]
fn a_plate_slides_to_a_stop_on_a_solid() {
    let (v0, g, mu) = (1.0, 10.0, 0.3);
    let mut m = Mesh::new();
    m.block("slab", [-0.5, -0.5, -0.5], [2.5, 2.0, 0.5], [5, 4]);
    m.plate("plate", [0.0, 0.0, 0.5 * THICKNESS], [1.0, 1.0], [3, 3], ElementKind::Quad4, 0.0);
    m.contact("slide", ContactSurfaces::Pair { main: "slab-2".into(), secondary: "plate-2".into() }, Friction::coulomb(mu), 1.0);
    let hold = BoundaryCondition::Fixed { target: Target::Set("slab".into()) };
    let weight = Load::Gravity { acceleration: [0.0, 0.0, -g], set: Some("plate".into()) };
    m.step(launched(1.3 * v0 / (mu * g), "plate", [v0, 0.0, 0.0]), &[("hold", hold)], &[("weight", weight)]);
    let r = m.solve();
    let f = r.frames.last().unwrap();
    let (travelled, still) = (m.mean(&r, "plate", &f.displacement)[0], m.mean(&r, "plate", &f.velocity)[0]);
    let want = v0 * v0 / (2.0 * mu * g);
    eprintln!("plate on a slab: {travelled:.5} against {want:.5}, final velocity {still:.2e}");
    assert!((travelled / want - 1.0).abs() < 0.03, "{travelled} against {want}");
    assert!(still.abs() < 0.02 * v0, "{still}");
}

/// A sheet pulled out from between a fixed block and a free one that a pressure holds down: the
/// free block is dragged by the friction on its own side of the sheet alone, μ F for the time of
/// the pull. The sheet is much faster than the block and the block's shear waves, so it never sticks. The load
/// is light: the friction under the block tilts it on the penalty, and a load ten times this one leans
/// 4 % of the friction back onto the normal force.
#[test]
fn a_sheet_between_two_solids_rubs_on_both() {
    let (pressure, mu, speed, end) = (5.0, 0.2, 6.0, 0.05);
    let mut m = Mesh::new();
    m.block("base", [-0.5, -0.5, -0.5], [2.0, 2.0, 0.5], [4, 4]);
    m.plate("sheet", [0.0, 0.0, 0.5 * THICKNESS], [1.0, 1.0], [2, 2], ElementKind::Quad4, 0.0);
    m.block("top", [-0.5, -0.5, THICKNESS], [2.0, 2.0, 0.5], [4, 4]);
    m.contact("press", ContactSurfaces::General { surface: None }, Friction::coulomb(mu), 1.0);
    let pull = BoundaryCondition::Displacement {
        target: Target::Set("sheet".into()),
        values: [Some(speed * end), Some(0.0), None, Some(0.0), Some(0.0), Some(0.0)],
    };
    let hold = BoundaryCondition::Fixed { target: Target::Set("base".into()) };
    let push = Load::Pressure { set: "top-2".into(), magnitude: pressure };
    m.step(ExplicitDynamic::new(end), &[("hold", hold), ("pull", pull)], &[("push", push)]);
    let r = m.solve();
    // The block bounces on the penalty, so what presses it on the sheet is what its own momentum
    // leaves of the load: ∫ N dt = p A t + m v_z, and the friction's impulse is μ of that.
    let [velocity, _, rising] = m.drift(&r, "top");
    let (area, mass) = (4.0, 2.0);
    let want = mu * (pressure * area * end / mass + rising);
    eprintln!("dragged block: {velocity:.4} against {want:.4}, rising at {rising:.4}; friction {:.4}", r.energy.friction);
    assert!(want > 0.05 && (velocity / want - 1.0).abs() < 0.03, "{velocity} against {want}");
}

/// A strip bent through more than a radian never meets itself: both sides of its elements
/// are in the contact, and it moves as without one.
#[test]
fn a_bending_strip_feels_no_self_contact() {
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let run = |contact: bool| {
            let mut m = Mesh::new();
            m.plate("strip", [0.0; 3], [2.0, 0.4], [10, 2], kind, 0.0);
            let end = |x: f64, middle: Option<bool>| {
                let on = |n: &[f64; 3]| (n[0] - x).abs() < 1e-9 && middle.is_none_or(|m| ((n[1] - 0.2).abs() < 1e-9) == m);
                let nodes = m.model.nodes().iter().filter(|(_, n)| on(&n.xyz)).map(|(l, _)| *l).collect();
                Set { nodes, ..Set::default() }
            };
            let sets = [("root", end(0.0, None)), ("middle", end(2.0, Some(true))), ("corners", end(2.0, Some(false)))];
            for (name, set) in sets {
                m.model.add_set(name, set).unwrap();
            }
            if contact {
                m.contact("self", ContactSurfaces::General { surface: None }, Friction::coulomb(0.2), 1.0);
            }
            let hold = BoundaryCondition::Fixed { target: Target::Set("root".into()) };
            // A moment spread evenly over the width: half on the middle node, a quarter on each
            // corner. Equal shares would drive the one-point quads' bending hourglass mode.
            let bend = |set: &str| Load::Moment { target: Target::Set(set.into()), vector: [0.0, -1.0, 0.0], distribution: Distribution::Total };
            let mut step = ExplicitDynamic::new(0.3);
            step.hourglass.kind = HourglassKind::Stiffness;
            m.step(step, &[("hold", hold)], &[("bend-middle", bend("middle")), ("bend-corners", bend("corners"))]);
            m.solve()
        };
        let (with, without) = (run(true), run(false));
        let (a, b) = (with.frames.last().unwrap(), without.frames.last().unwrap());
        let turned = a.rotation.iter().map(|r| r[1].abs()).fold(0.0, f64::max);
        eprintln!("{} strip: turned by {turned:.2} rad", kind.name());
        assert!(turned > 1.2);
        assert!(with.contacts[0].first_contact.is_none() && with.contacts[0].peak_force == 0.0);
        assert!(a.displacement == b.displacement && a.rotation == b.rotation && with.energy.internal == without.energy.internal);
    }
}

/// At a crease each shell's side lies along that shell's own normal: a block that reaches past the
/// side of the horizontal shell over their shared node starts inside it, although the mean of the two
/// normals would put that side lower.
#[test]
fn a_block_over_a_crease_starts_inside_the_side_of_each_shell() {
    // The side of the horizontal shell is THICKNESS/2 = 0.05 up; along the mean normal it would be 0.035.
    let build = |bottom: f64| {
        let mut m = Mesh::new();
        for (label, x) in [(1, [0.0; 3]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [0.0, 0.0, -1.0])] {
            m.model.set_node(label, x).unwrap();
        }
        m.node = 5;
        let elements = vec![m.element(ElementKind::Tri3, vec![1, 2, 3]), m.element(ElementKind::Tri3, vec![1, 3, 4])];
        m.part("crease", vec![1, 2, 3, 4], elements, SectionKind::Shell { thickness: THICKNESS, offset: 0.0, points: 3 }, Integration::Full);
        // Its corners miss both shells and nodes 2 and 3 miss it: only node 1 can be inside.
        m.block("block", [-0.2, -0.2, bottom], [1.1, 1.1, 0.4], [1, 1]);
        m.contact("hit", ContactSurfaces::General { surface: None }, Friction::NONE, 0.1);
        m.step(ExplicitDynamic::new(1e-4), &[], &[]);
        solve_explicit(&m.model, Some("Dynamic"), &Limits::default())
    };
    let e = build(0.045).unwrap_err().to_string();
    assert!(e.contains("node 1 starts 5.0000e-3 inside face"), "{e}");
    assert!(build(0.051).unwrap().completed);
}
