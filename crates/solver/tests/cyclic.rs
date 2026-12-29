//! Cyclic symmetry in linear static steps (#1248): one sector against the whole part made of its
//! turned copies, and against closed forms. The sectors have no mirror plane and their axis leans
//! against the global ones, so nothing but the tie u_high = R u_low gives the right answer. Run
//! with `--nocapture` to see the errors.

mod common;

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use common::*;
use fieldcraft_model::cyclic::{axis_unit, rotate_about};
use fieldcraft_model::{
    BeamProfile, BoundaryCondition, CyclicSymmetry, Directional, Elastic, ElementFace, ElementKind, Load, Material, Model, Procedure, Section,
    SectionKind, Set, Step, Symmetry, Target, Thermal,
};
use fieldcraft_solver::{Limits, StaticResult, solve_static};

type Vec3 = [f64; 3];

const ORIGIN: Vec3 = [0.3, -0.2, 0.5];
const AXIS: Vec3 = [1.0, 2.0, 3.0];

fn solve(m: &Model) -> fieldcraft_solver::Result<StaticResult> {
    solve_static(m, None, &Limits::default())
}

fn set(name: &str) -> Target {
    Target::Set(name.into())
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}

/// A vector turned by `j` of `n` sectors about `axis`.
fn turn(v: Vec3, axis: Vec3, j: u32, n: u32) -> Vec3 {
    rotate_about(v, [0.0; 3], axis_unit(axis).unwrap(), TAU * f64::from(j) / f64::from(n))
}

/// Cylindrical coordinates (r, θ, z) about the leaning axis as a global point.
fn place(r: f64, theta: f64, z: f64) -> Vec3 {
    let a = axis_unit(AXIS).unwrap();
    let [e1, _] = Symmetry::Normal(AXIS).in_plane().unwrap();
    let radial = rotate_about(e1, [0.0; 3], a, theta);
    [0, 1, 2].map(|k| ORIGIN[k] + r * radial[k] + z * a[k])
}

fn symmetry(n: u32) -> CyclicSymmetry {
    CyclicSymmetry { axis_origin: ORIGIN, axis_direction: AXIS, sectors: n, low: "low".into(), high: "high".into(), tolerance: None }
}

/// A sector of a ring with curved cuts, a sloping top and inside nodes off the middle.
fn blade(kind: ElementKind, n: u32) -> Grid {
    let mut g = grid([2, 3, 2], kind, |q| {
        let bump = q[1] * (1.0 - q[1]);
        let theta = 0.2 + TAU / f64::from(n) * q[1] + 0.2 * (PI * q[0]).sin() + 0.1 * q[2];
        place(1.0 + q[0] + 0.15 * bump * q[0], theta, 0.6 * q[2] * (1.0 + 0.3 * q[0]) + 0.2 * bump * q[0])
    });
    g.define(iso(1000.0, 0.3), Some(2.0), full(), Procedure::Static {});
    g.node_set("low", |q| near(q[1], 0.0));
    g.node_set("high", |q| near(q[1], 1.0));
    g.model.add_cyclic_symmetry("cyc", symmetry(n)).unwrap();
    g
}

/// The whole part of a sector: its copies turned about the axis, the nodes of every pair made
/// one. Returns the model and the label of node `l` of sector `j`.
fn whole(m: &Model) -> (Model, BTreeMap<(u32, u32), u32>) {
    let c = m.cyclic_symmetry("cyc").unwrap().clone();
    let n = c.sectors;
    let partner: BTreeMap<u32, u32> = m.sector_pairs(&c).unwrap().pairs.into_iter().map(|(l, h)| (h, l)).collect();
    let stride = m.nodes().keys().max().unwrap().max(m.elements().keys().max().unwrap()) + 1;
    let mut out = Model::default();
    let mut label = BTreeMap::new();
    for j in 0..n {
        for (&l, node) in m.nodes() {
            let at = match partner.get(&l) {
                Some(&low) if low == l => l,
                Some(&low) => ((j + 1) % n) * stride + low,
                None => j * stride + l,
            };
            label.insert((j, l), at);
            if partner.get(&l).is_none_or(|low| *low == l && j == 0) {
                out.set_node(at, rotate_about(node.xyz, c.axis_origin, axis_unit(c.axis_direction).unwrap(), TAU * f64::from(j) / f64::from(n)))
                    .unwrap();
            }
        }
    }
    for j in 0..n {
        for (&l, e) in m.elements() {
            out.set_element(j * stride + l, e.kind, e.nodes.iter().map(|k| label[&(j, *k)]).collect()).unwrap();
        }
    }
    for (name, s) in m.sets().iter().filter(|(k, _)| *k != "low" && *k != "high") {
        let mut every = Set::default();
        for j in 0..n {
            every.nodes.extend(s.nodes.iter().map(|k| label[&(j, *k)]));
            every.elements.extend(s.elements.iter().map(|e| j * stride + e));
            every.faces.extend(s.faces.iter().map(|f| ElementFace { element: j * stride + f.element, face: f.face }));
        }
        every.nodes.sort_unstable();
        every.nodes.dedup();
        out.add_set(name, every).unwrap();
    }
    for (name, x) in m.materials() {
        out.add_material(name, x.clone()).unwrap();
    }
    for (name, x) in m.sections() {
        out.add_section(name, x.clone()).unwrap();
    }
    for (name, x) in m.boundary_conditions() {
        out.add_boundary_condition(name, x.clone()).unwrap();
    }
    let mut step = m.steps()[0].clone();
    for (name, x) in m.loads() {
        match x {
            // A force on a set turns with its sector.
            Load::Force { target: Target::Set(on), vector, distribution } => {
                step.loads.remove(name);
                for j in 0..n {
                    let nodes = m.set(on).unwrap().nodes.iter().map(|k| label[&(j, *k)]).collect();
                    let (own, copy) = (format!("{on}{j}"), format!("{name}{j}"));
                    out.add_set(&own, Set { nodes, ..Set::default() }).unwrap();
                    let vector = turn(*vector, c.axis_direction, j, n);
                    out.add_load(&copy, Load::Force { target: set(&own), vector, distribution: *distribution }).unwrap();
                    step.loads.insert(copy);
                }
            }
            _ => out.add_load(name, x.clone()).unwrap(),
        }
    }
    out.add_step(step, None).unwrap();
    (out, label)
}

fn close<const N: usize>(what: &str, a: [f64; N], b: [f64; N], scale: f64) {
    assert!(a.iter().chain(&b).all(|x| x.is_finite()), "{what}: {a:?} or {b:?} is not finite");
    let e = (0..N).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
    assert!(e <= 1e-8 * scale, "{what}: {a:?} and {b:?} differ by {e:.1e} (scale {scale:.1e})");
}

fn largest<const N: usize>(v: &[[f64; N]]) -> f64 {
    assert!(v.iter().flatten().all(|x| x.is_finite()), "a component of {v:?} is not finite");
    v.iter().flatten().fold(0.0, |m, x| m.max(x.abs()))
}

/// The sector's displacements, rotations, stresses and reactions are the whole part's, in its
/// first sector and turned in another.
fn matches_whole(what: &str, sector: &Model) -> StaticResult {
    let n = sector.cyclic_symmetry("cyc").unwrap().sectors;
    let axis = sector.cyclic_symmetry("cyc").unwrap().axis_direction;
    let (all, label) = whole(sector);
    let (s, w) = (solve(sector).unwrap(), solve(&all).unwrap());
    let at = |l: u32| w.nodes.binary_search(&l).unwrap();
    let (u, rot, sig, rea) = (largest(&w.displacement), largest(&w.rotation), largest(&w.stress), largest(&w.reaction));
    assert!(u > 0.0 && sig > 0.0, "{what}: nothing moves");
    let highs = sector.resolve_set("high").unwrap().nodes;
    let lows = sector.resolve_set("low").unwrap().nodes;
    for (i, &l) in s.nodes.iter().enumerate() {
        let k = at(label[&(0, l)]);
        close(what, s.displacement[i], w.displacement[k], u);
        close(what, s.rotation[i], w.rotation[k], rot);
        close(what, s.stress[i], w.stress[k], sig);
        let far = at(label[&(n - 1, l)]);
        close(what, turn(s.displacement[i], axis, n - 1, n), w.displacement[far], u);
        // The low node carries the reaction of the whole node; an axis node, the sector's share.
        let reaction = match (lows.contains(&l), highs.contains(&l)) {
            (false, true) => [0.0; 3],
            (true, true) => w.reaction[k].map(|c| c / f64::from(n)),
            _ => w.reaction[k],
        };
        close(what, s.reaction[i], reaction, rea.max(largest(&s.reaction)));
    }
    let (fs, fw) = (s.stats.factor_entries, w.stats.factor_entries);
    eprintln!("{what}: factor entries {fs} for the sector, {fw} for the whole");
    let a = axis_unit(axis).unwrap();
    let whole_reaction = dot(w.reaction_total, a);
    assert!((f64::from(n) * dot(s.reaction_total, a) - whole_reaction).abs() <= 1e-8 * f64::from(n) * rea, "{what}: axial reaction");
    // The forces along the axis and the torques about it balance over one sector.
    assert!(!s.warnings.iter().any(|w| w.contains("loads and reactions")), "{what}: {:?}", s.warnings);
    s
}

fn loaded(g: &mut Grid) {
    g.load("spin", Load::Centrifugal { angular_velocity: 3.0, point: ORIGIN, axis: AXIS, set: None });
    g.face_set("side", |q| near(q[2], 1.0));
    g.load("press", Load::Pressure { set: "side".into(), magnitude: 2.0 });
    g.node_set("tip", |q| near(q[0], 1.0) && q[1] > 0.3 && q[1] < 0.7);
    g.load("push", Load::Force { target: set("tip"), vector: [1.0, -2.0, 0.5], distribution: Default::default() });
    g.load("weight", Load::Gravity { acceleration: AXIS.map(|c| -c), set: None });
}

/// Every kind of support across the cuts, on several elements and sector counts.
#[test]
fn a_sector_is_the_whole_part() {
    for (kind, n) in [(ElementKind::Hex8, 2), (ElementKind::Hex8, 5), (ElementKind::Hex20, 3), (ElementKind::Tet4, 7), (ElementKind::Wedge6, 4)] {
        let mut g = blade(kind, n);
        loaded(&mut g);
        g.fixed("hub", |q| near(q[0], 0.0));
        matches_whole(&format!("{} × {n}, fixed", kind.name()), &g.model);

        // Clamped on the high cut alone: the reaction is still the low node's.
        let mut g = blade(kind, n);
        loaded(&mut g);
        g.fixed("hub", |q| near(q[0], 0.0) && near(q[1], 1.0));
        matches_whole(&format!("{} × {n}, fixed on the high cut", kind.name()), &g.model);

        // The bore turns and slides by given amounts and is free to grow.
        let mut g = blade(kind, n);
        loaded(&mut g);
        g.node_set("bore", |q| near(q[0], 0.0));
        let hub =
            |radial, axial, tangential| BoundaryCondition::Cylindrical { target: set("bore"), origin: ORIGIN, axis: AXIS, radial, axial, tangential };
        g.bc("hub", hub(None, Some(2e-3), Some(1e-3)));
        matches_whole(&format!("{} × {n}, cylindrical", kind.name()), &g.model);

        // Held along the leaning axis by a symmetry plane, and against turning on the low cut or
        // the high cut alone. (With two sectors the two pins of the whole part face each other and
        // leave it free to slide between them, a motion that does not repeat.)
        if n == 2 {
            continue;
        }
        for cut in [0.0, 1.0] {
            let mut g = blade(kind, n);
            loaded(&mut g);
            g.node_set("bore", |q| near(q[0], 0.0));
            g.bc("plane", BoundaryCondition::Symmetry { target: set("bore"), plane: Symmetry::Normal(AXIS) });
            g.node_set("pin", |q| near(q[0], 0.0) && near(q[1], cut) && near(q[2], 0.0));
            g.bc(
                "pin",
                BoundaryCondition::Cylindrical { target: set("pin"), origin: ORIGIN, axis: AXIS, radial: None, axial: None, tangential: Some(0.0) },
            );
            matches_whole(&format!("{} × {n}, pinned on cut {cut}", kind.name()), &g.model);
        }
    }
}

/// A half turn leaves a plane through the axis where it is, so with two sectors a condition on it
/// across the cuts repeats: symmetry and antisymmetry alike.
#[test]
fn two_sectors_repeat_a_plane_through_the_axis() {
    let [normal, _] = Symmetry::Normal(AXIS).in_plane().unwrap();
    let plane = Symmetry::Normal(normal);
    for (what, bc) in [
        ("symmetry", BoundaryCondition::Symmetry { target: set("rim"), plane }),
        ("antisymmetry", BoundaryCondition::Antisymmetry { target: set("rim"), plane }),
    ] {
        let mut g = blade(ElementKind::Hex8, 2);
        loaded(&mut g);
        g.fixed("hub", |q| near(q[0], 0.0));
        g.node_set("rim", |q| near(q[0], 1.0) && near(q[2], 0.0));
        g.bc("mirror", bc);
        matches_whole(&format!("{what} about a plane through the axis"), &g.model);
    }
}

/// A bore held radially at its cuts, by one support or by one at each cut, the high one at
/// `value`; the high cut is turned by `off` (rad) from its place, within `tolerance`.
fn held_at_the_cuts(split: bool, off: f64, tolerance: Option<f64>, value: f64) -> fieldcraft_solver::Result<StaticResult> {
    let mut g = blade(ElementKind::Hex8, 5);
    loaded(&mut g);
    for l in g.model.resolve_set("high").unwrap().nodes {
        let x = g.model.node(l).unwrap().xyz;
        g.model.set_node(l, rotate_about(x, ORIGIN, axis_unit(AXIS).unwrap(), off)).unwrap();
    }
    g.model.remove_cyclic_symmetry("cyc").unwrap();
    g.model.add_cyclic_symmetry("cyc", CyclicSymmetry { tolerance, ..symmetry(5) }).unwrap();
    let hold = |on: &str, radial, axial, tangential| BoundaryCondition::Cylindrical {
        target: set(on),
        origin: ORIGIN,
        axis: AXIS,
        radial,
        axial,
        tangential,
    };
    g.node_set("bore_low", |q| near(q[0], 0.0) && near(q[1], 0.0));
    g.node_set("bore_high", |q| near(q[0], 0.0) && near(q[1], 1.0));
    g.node_set("bore_cuts", |q| near(q[0], 0.0) && (near(q[1], 0.0) || near(q[1], 1.0)));
    g.node_set("bore_inside", |q| near(q[0], 0.0) && q[1] > 0.1 && q[1] < 0.9);
    g.bc("inside", hold("bore_inside", None, Some(0.0), Some(0.0)));
    if split {
        g.bc("radial_a", hold("bore_low", Some(0.0), None, None));
        g.bc("radial_b", hold("bore_high", Some(value), None, None));
    } else {
        g.bc("radial", hold("bore_cuts", Some(0.0), None, None));
    }
    solve(&g.model)
}

/// One support of both cuts and a support of each are the same, whatever their names: a high node
/// off its place by less than the pairing tolerance does not hold a second direction.
#[test]
fn supports_of_the_cuts_are_the_same_under_any_name() {
    for (off, tolerance) in [(1e-7, None), (1e-4, Some(2e-3))] {
        let one = held_at_the_cuts(false, off, tolerance, 0.0).unwrap();
        let two = held_at_the_cuts(true, off, tolerance, 0.0).unwrap();
        let u = largest(&one.displacement);
        assert!(u > 0.0);
        for (a, b) in one.displacement.iter().zip(&two.displacement) {
            close("one support or two", *a, *b, u);
        }
    }
    // Directions too far apart to be one row, and one direction held at two values, are refused:
    // eliminating the second row would divide by the small angle between them.
    for (what, result) in [
        ("one support, 5e-4 rad off", held_at_the_cuts(false, 5e-4, Some(2e-3), 0.0)),
        ("two supports, 5e-4 rad off", held_at_the_cuts(true, 5e-4, Some(2e-3), 0.0)),
        ("two values", held_at_the_cuts(true, 1e-7, None, 1e-3)),
    ] {
        let e = result.map(|_| ()).expect_err(what).to_string();
        assert!(e.contains("same in every sector") && e.contains("`radial"), "{what}: {e}");
    }
}

/// A shell on the high cut alone, its rotations held: refused as cuts that do not match.
#[test]
fn a_shell_at_one_cut_alone_is_refused() {
    let mut g = blade(ElementKind::Hex8, 5);
    g.fixed("hub", |q| near(q[0], 0.0));
    let corner = |r: f64, z: f64| g.nodes_where(|q| near(q[0], r) && near(q[1], 1.0) && near(q[2], z))[0];
    let nodes = vec![corner(0.5, 0.0), corner(1.0, 0.0), corner(1.0, 0.5), corner(0.5, 0.5)];
    let element = g.model.elements().keys().max().unwrap() + 1;
    g.model.set_element(element, ElementKind::Quad4, nodes.clone()).unwrap();
    g.model.add_set("skin", Set { elements: vec![element], nodes, ..Set::default() }).unwrap();
    let kind = SectionKind::Shell { thickness: 0.05, offset: 0.0, points: 5 };
    g.model.add_section("skin", Section { set: "skin".into(), material: "Mat".into(), kind, formulation: full(), reference_point: None }).unwrap();
    g.bc("skin", BoundaryCondition::Symmetry { target: set("skin"), plane: Symmetry::Normal(AXIS) });
    let e = solve(&g.model).unwrap_err().to_string();
    assert!(e.contains("shells or beams end at one and not at the other"), "{e}");
}

/// A sector of a disc whose tip is on the axis: `shell` elements, or solids of one layer.
fn disc(n: u32, shell: bool) -> Model {
    let mut m = Model::default();
    let (rings, levels) = (3u32, if shell { 1 } else { 2 });
    let label = |level: u32, ring: u32, side: u32| 1 + level * 100 + if ring == 0 { 0 } else { 2 * ring - 1 + side };
    for level in 0..levels {
        for ring in 0..=rings {
            for side in 0..if ring == 0 { 1 } else { 2 } {
                let theta = 0.3 + 0.1 * f64::from(ring) + TAU / f64::from(n) * f64::from(side);
                m.set_node(label(level, ring, side), place(f64::from(ring) / f64::from(rings), theta, 0.2 * f64::from(level))).unwrap();
            }
        }
    }
    for ring in 0..rings {
        let layer = |level: u32| -> Vec<u32> {
            if ring == 0 {
                vec![label(level, 0, 0), label(level, 1, 0), label(level, 1, 1)]
            } else {
                vec![label(level, ring, 0), label(level, ring + 1, 0), label(level, ring + 1, 1), label(level, ring, 1)]
            }
        };
        let kind = match (shell, ring) {
            (true, 0) => ElementKind::Tri3,
            (true, _) => ElementKind::Quad4,
            (false, 0) => ElementKind::Wedge6,
            (false, _) => ElementKind::Hex8,
        };
        m.set_element(ring + 1, kind, (0..levels).flat_map(layer).collect()).unwrap();
    }
    let all: Vec<u32> = m.elements().keys().copied().collect();
    let on = |side: u32| (0..levels).flat_map(|l| (0..=rings).map(move |r| label(l, r, if r == 0 { 0 } else { side }))).collect::<Vec<u32>>();
    m.add_set("low", Set { nodes: on(0), ..Set::default() }).unwrap();
    m.add_set("high", Set { nodes: on(1), ..Set::default() }).unwrap();
    m.add_set("rim", Set { nodes: (0..levels).flat_map(|l| [label(l, rings, 0), label(l, rings, 1)]).collect(), ..Set::default() }).unwrap();
    m.add_set("bottom", Set { faces: all.iter().map(|e| ElementFace { element: *e, face: 1 }).collect(), ..Set::default() }).unwrap();
    m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    m.add_material("steel", Material { elastic: Some(iso(1000.0, 0.3)), density: Some(1.0), ..Material::default() }).unwrap();
    let kind = if shell { SectionKind::Shell { thickness: 0.05, offset: 0.0, points: 5 } } else { SectionKind::Solid {} };
    m.add_section("sec", Section { set: "all".into(), material: "steel".into(), kind, formulation: full(), reference_point: None }).unwrap();
    m.add_cyclic_symmetry("cyc", symmetry(n)).unwrap();
    m.add_boundary_condition("rim", BoundaryCondition::Fixed { target: set("rim") }).unwrap();
    m.add_load("press", Load::Pressure { set: "bottom".into(), magnitude: 0.1 }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("rim".into());
    step.loads.insert("press".into());
    m.add_step(step, None).unwrap();
    m
}

/// Nodes on the axis move along it only, with shells (rotations) and solids.
#[test]
fn a_sector_that_reaches_the_axis_is_the_whole_disc() {
    for (n, shell) in [(3, true), (6, true), (3, false), (8, false)] {
        let m = disc(n, shell);
        let r = matches_whole(&format!("disc × {n}, shell {shell}"), &m);
        let (u, a) = (r.displacement[0], axis_unit(AXIS).unwrap());
        let along = dot(u, a);
        assert!(along.abs() > 0.0);
        close("the axis node", u, a.map(|c| c * along), along.abs());
        close("its rotation", r.rotation[0], [0.0; 3], largest(&r.rotation).max(1e-30));
    }
    // Held along the axis at the axis node, which every sector shares.
    let mut m = disc(6, false);
    m.add_set("tip", Set { nodes: vec![1], ..Set::default() }).unwrap();
    let hold = BoundaryCondition::Cylindrical { target: set("tip"), origin: ORIGIN, axis: AXIS, radial: None, axial: Some(0.0), tangential: None };
    m.add_boundary_condition("tip", hold).unwrap();
    let mut step = m.steps()[0].clone();
    step.boundary_conditions.insert("tip".into());
    m.replace_step(step).unwrap();
    let r = matches_whole("disc × 6, held at the axis", &m);
    assert!(largest(&r.reaction[..1]) > 0.0);

    // Left out of the cuts, the axis node is asked for, not left free across the axis.
    let mut m = disc(6, true);
    for cut in ["low", "high"] {
        let mut s = m.set(cut).unwrap().clone();
        s.nodes.retain(|n| *n != 1);
        m.replace_set(cut, s).unwrap();
    }
    let e = solve(&m).unwrap_err().to_string();
    assert!(e.contains("node 1 lies on the axis"), "{e}");
}

/// A disc of 6 sectors turned so that its axis is along `axis`, its node on the axis held by `hold`.
fn held_on_the_axis(axis: Vec3, shell: bool, hold: BoundaryCondition) -> Model {
    let mut m = disc(6, shell);
    let (from, to) = (axis_unit(AXIS).unwrap(), axis_unit(axis).unwrap());
    let normal = [from[1] * to[2] - from[2] * to[1], from[2] * to[0] - from[0] * to[2], from[0] * to[1] - from[1] * to[0]];
    if let Some(normal) = axis_unit(normal).ok().filter(|_| dot(from, to) < 1.0 - 1e-9) {
        for (l, x) in m.nodes().iter().map(|(l, n)| (*l, n.xyz)).collect::<Vec<_>>() {
            m.set_node(l, rotate_about(x, ORIGIN, normal, dot(from, to).acos())).unwrap();
        }
    }
    m.remove_cyclic_symmetry("cyc").unwrap();
    m.add_cyclic_symmetry("cyc", CyclicSymmetry { axis_direction: axis, ..symmetry(6) }).unwrap();
    m.add_set("tip", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_boundary_condition("tip", hold).unwrap();
    let mut step = m.steps()[0].clone();
    step.boundary_conditions.insert("tip".into());
    m.replace_step(step).unwrap();
    m
}

/// A node on the axis moves along it and is pushed along it. Directions held there that contain
/// the axis hold that motion, directions across it hold nothing, and any other would push the
/// whole part's node to one side: refused.
#[test]
fn what_is_held_at_an_axis_node_repeats_or_is_refused() {
    let only = |held: &[usize], value: f64| {
        let values = [0, 1, 2, 3, 4, 5].map(|k| held.contains(&k).then_some(value));
        BoundaryCondition::Displacement { target: set("tip"), values }
    };
    // Its own axis passes beside the node, which so has all three directions.
    let beside = |held: [Option<f64>; 3]| BoundaryCondition::Cylindrical {
        target: set("tip"),
        origin: [ORIGIN[0] + 1.0, ORIGIN[1], ORIGIN[2]],
        axis: [0.0, 0.0, 1.0],
        radial: held[0],
        axial: held[1],
        tangential: held[2],
    };
    let zero = Some(0.0);
    for (what, axis, shell, hold, pushed) in [
        ("two directions with the axis in their plane", [1.0, 1.0, 0.0], false, only(&[0, 1], 0.0), true),
        ("the axis at a value along it", [1.0, 1.0, 0.0], false, only(&[0, 1], 1e-4), true),
        ("a direction across the axis", [0.0, 1.0, 1.0], false, only(&[0], 0.0), false),
        ("every direction and rotation", AXIS, true, only(&[0, 1, 2, 3, 4, 5], 0.0), true),
        ("every direction of another cylinder", AXIS, false, beside([zero; 3]), true),
        ("the axis in the plane of two of another cylinder", [0.0, 1.0, 1.0], false, beside([None, zero, zero]), true),
        ("a direction of another cylinder across the axis", [0.0, 1.0, 1.0], false, beside([zero, None, None]), false),
    ] {
        let r = matches_whole(what, &held_on_the_axis(axis, shell, hold));
        let push = largest(&r.reaction[..1]);
        assert_eq!(push > 1e-6 * largest(&r.reaction), pushed, "{what}: {push:.1e}");
    }
    for (what, axis, shell, hold) in [
        ("one global direction", [0.6, 0.0, 0.8], false, only(&[0], 0.0)),
        ("one global direction of an axis in a plane", [1.0, 1.0, 0.0], false, only(&[0], 0.0)),
        ("one global rotation", AXIS, true, only(&[3], 0.0)),
        ("a value across the axis", [0.0, 0.0, 1.0], false, only(&[0, 1, 2], 1e-4)),
        ("along another cylinder", AXIS, false, beside([None, zero, None])),
        ("a value of another cylinder across the axis", [0.0, 1.0, 1.0], false, beside([Some(1e-4), None, None])),
    ] {
        let e = solve(&held_on_the_axis(axis, shell, hold)).map(|_| ()).expect_err(what).to_string();
        assert!(e.contains("boundary condition `tip`") && e.contains("same in every sector") && e.contains("node 1 "), "{what}: {e}");
    }
}

/// A plane normal to the leaning axis holds a shell's rotations across it by two directions that
/// turn within it from cut to cut: the same support in every sector.
#[test]
fn a_plane_across_the_axis_holds_the_rotations_of_a_shell() {
    let mut m = disc(3, true);
    m.add_boundary_condition("plane", BoundaryCondition::Symmetry { target: set("rim"), plane: Symmetry::Normal(AXIS) }).unwrap();
    let hold = BoundaryCondition::Cylindrical { target: set("rim"), origin: ORIGIN, axis: AXIS, radial: None, axial: None, tangential: Some(0.0) };
    m.add_boundary_condition("turn", hold).unwrap();
    let mut step = m.steps()[0].clone();
    step.boundary_conditions = ["plane".to_string(), "turn".to_string()].into();
    m.replace_step(step).unwrap();
    let r = matches_whole("disc × 3, a plane at the rim", &m);
    assert!(largest(&r.rotation) > 0.0);
}

/// A node in both cuts that is off the axis by more than the tolerance is refused, however close
/// the cuts are there.
#[test]
fn a_node_on_both_cuts_off_the_axis_is_refused() {
    let moved = |r: f64| {
        let mut m = disc(8, false);
        m.set_node(1, place(r, 0.3, 0.0)).unwrap();
        m.remove_cyclic_symmetry("cyc").unwrap();
        m.add_cyclic_symmetry("cyc", CyclicSymmetry { tolerance: Some(1e-3), ..symmetry(8) }).unwrap();
        solve(&m)
    };
    // At 1.2 tolerances from the axis the cuts of 8 sectors are 0.92 tolerances apart.
    let e = moved(1.2e-3).unwrap_err().to_string();
    assert!(e.contains("node 1 is on both cuts, off the axis"), "{e}");
    moved(0.9e-3).unwrap();
}

/// In a 2D model an axis a round-off off Z leaves the rotation about it free at the axis: beams
/// from it turn with the part.
#[test]
fn a_round_off_in_a_2d_axis_leaves_its_rotation_free() {
    let delta = 1e-3;
    for x in [0.0, 1e-13] {
        let mut m = Model::default();
        let angle = TAU / 6.0;
        for (l, p) in [(1, [0.0; 3]), (2, [1.0, 0.0, 0.0]), (3, [angle.cos(), angle.sin(), 0.0])] {
            m.set_node(l, p).unwrap();
        }
        m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        m.set_element(2, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(3, ElementKind::Beam2, vec![1, 3]).unwrap();
        for (name, elements) in [("plate", vec![1]), ("beams", vec![2, 3])] {
            m.add_set(name, Set { elements, ..Set::default() }).unwrap();
        }
        for (name, nodes) in [("low", vec![1, 2]), ("high", vec![1, 3]), ("rim", vec![2, 3])] {
            m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        }
        m.add_material("steel", Material { elastic: Some(iso(1000.0, 0.3)), ..Material::default() }).unwrap();
        let beam = SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.05 }, orientation: [0.0, 0.0, 1.0] };
        for (name, kind) in [("plate", SectionKind::PlaneStress { thickness: 0.1 }), ("beams", beam)] {
            let section = Section { set: name.into(), material: "steel".into(), kind, formulation: full(), reference_point: None };
            m.add_section(name, section).unwrap();
        }
        let axis = CyclicSymmetry { axis_origin: [0.0; 3], axis_direction: [x, 0.0, 1.0], ..symmetry(6) };
        m.add_cyclic_symmetry("cyc", axis).unwrap();
        let turn = BoundaryCondition::Cylindrical {
            target: set("rim"),
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            radial: Some(0.0),
            axial: None,
            tangential: Some(delta),
        };
        m.add_boundary_condition("turn", turn).unwrap();
        let mut step = Step::new("Step", Procedure::Static {});
        step.boundary_conditions.insert("turn".into());
        m.add_step(step, None).unwrap();
        let r = solve(&m).unwrap();
        for (l, rotation) in r.nodes.iter().zip(&r.rotation) {
            close(&format!("axis off by {x:e}, node {l}"), *rotation, [0.0, 0.0, delta], delta);
        }
    }
}

/// The bore turned by δ about the axis with nothing else holding the part: a rigid turn, the
/// k = 0 motion that costs no energy, u_θ = δ r / a and no stress.
#[test]
fn a_turn_about_the_axis_strains_nothing() {
    let mut g = blade(ElementKind::Hex8, 5);
    g.node_set("bore", |q| near(q[0], 0.0));
    let delta = 1e-3;
    g.bc(
        "turn",
        BoundaryCondition::Cylindrical { target: set("bore"), origin: ORIGIN, axis: AXIS, radial: None, axial: Some(0.0), tangential: Some(delta) },
    );
    let r = solve(&g.model).unwrap();
    let a = axis_unit(AXIS).unwrap();
    for (l, u) in r.nodes.iter().zip(&r.displacement) {
        let x = g.model.node(*l).unwrap().xyz;
        let d = [0, 1, 2].map(|k| x[k] - ORIGIN[k]);
        // The bore's radius is 1.
        let exact = [a[1] * d[2] - a[2] * d[1], a[2] * d[0] - a[0] * d[2], a[0] * d[1] - a[1] * d[0]].map(|c| delta * c);
        close("a rigid turn", *u, exact, 2.0 * delta);
    }
    assert!(largest(&r.stress) < 1e-9 * 1000.0 * delta, "{}", largest(&r.stress));
}

/// The same bits on any number of threads.
#[test]
fn a_sector_is_deterministic() {
    let mut g = blade(ElementKind::Hex20, 3);
    loaded(&mut g);
    g.fixed("hub", |q| near(q[0], 0.0));
    let [a, b] = [1, 4].map(|threads| fieldcraft_parallel::with_threads(threads, || solve(&g.model).unwrap()));
    // Bits, not values: 0 and -0 are equal.
    fn bits<const N: usize>(v: &[[f64; N]]) -> Vec<u64> {
        v.iter().flatten().map(|x| x.to_bits()).collect()
    }
    assert_eq!(bits(&a.displacement), bits(&b.displacement));
    assert_eq!(bits(&a.stress), bits(&b.stress));
    assert_eq!(bits(&a.reaction), bits(&b.reaction));
}

fn refused(what: &str, change: impl FnOnce(&mut Grid), words: &[&str]) {
    let mut g = blade(ElementKind::Hex8, 5);
    g.fixed("hub", |q| near(q[0], 0.0));
    change(&mut g);
    let e = match solve(&g.model) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("{what}: solved"),
    };
    assert!(words.iter().all(|w| e.contains(w)), "{what}: {e}");
}

/// Loads and conditions that do not repeat are refused by name.
#[test]
fn what_does_not_repeat_is_refused_by_name() {
    let off = "same in every sector";
    refused("gravity", |g| g.load("g", Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: None }), &["load `g`", off]);
    let spin = |point, axis| Load::Centrifugal { angular_velocity: 1.0, point, axis, set: None };
    refused("another axis", |g| g.load("w", spin(ORIGIN, [0.0, 0.0, 1.0])), &["load `w`", off]);
    refused("an axis beside it", |g| g.load("w", spin([0.0; 3], AXIS)), &["load `w`", off]);
    let traction = |vector| Load::Traction { set: "top".into(), vector };
    refused(
        "traction across the cuts",
        |g| {
            g.face_set("top", |q| near(q[2], 1.0));
            g.load("t", traction([1.0, 0.0, 0.0]));
        },
        &["load `t`", off],
    );
    refused(
        "body force",
        |g| {
            let elements = g.model.elements().keys().copied().collect();
            g.model.add_set("body", Set { elements, ..Set::default() }).unwrap();
            g.load("b", Load::BodyForce { set: "body".into(), vector: [0.0, 1.0, 0.0] });
        },
        &["load `b`", off],
    );
    refused(
        "one global direction across the cuts",
        |g| {
            g.node_set("top", |q| near(q[2], 1.0) && q[0] > 0.6);
            g.bc("x", BoundaryCondition::Displacement { target: set("top"), values: [Some(0.0), None, None, None, None, None] });
        },
        &["boundary condition `x`", off],
    );
    refused(
        "a symmetry plane through the axis",
        |g| {
            g.node_set("top", |q| near(q[2], 1.0) && q[0] > 0.6);
            g.bc("s", BoundaryCondition::Symmetry { target: set("top"), plane: Symmetry::Normal([2.0, -1.0, 0.0]) });
        },
        &["boundary condition `s`", off],
    );
    refused(
        "a frictionless rim with other normals at the two cuts",
        |g| {
            g.face_set("rim", |q| near(q[0], 1.0));
            g.bc("f", BoundaryCondition::Frictionless { target: set("rim") });
        },
        &["boundary condition `f`", off],
    );
    refused("a temperature on one cut", |g| g.load("hot", Load::Temperature { target: set("high"), value: 400.0 }), &["temperature", "high cut"]);
    refused(
        "a reference point",
        |g| g.couple("rp", ORIGIN, fieldcraft_model::CouplingKind::Kinematic, &[1, 2, 3], |q| near(q[0], 1.0)),
        &["cyclic symmetry `cyc`", "`rp"],
    );
    refused(
        "an orthotropic material",
        |g| {
            let name = g.model.materials().keys().next().unwrap().clone();
            let elastic = Elastic::EngineeringConstants { young: [10.0, 20.0, 30.0], poisson: [0.1; 3], shear: [5.0; 3] };
            g.model.replace_material(&name, Material { elastic: Some(elastic), density: Some(1.0), ..Material::default() }).unwrap();
        },
        &["orthotropic"],
    );
}

/// The mesh the cuts were paired on may have moved since.
#[test]
fn cuts_that_no_longer_pair_are_refused() {
    refused(
        "a moved node",
        |g| {
            let node = g.model.resolve_set("high").unwrap().nodes[0];
            let x = g.model.node(node).unwrap().xyz;
            g.model.set_node(node, [x[0] + 0.01, x[1], x[2]]).unwrap();
        },
        &["cyclic symmetry `cyc`", "no partner"],
    );
}

/// Only linear static steps take a sector; every other analysis would solve it as a whole part.
#[test]
fn other_analyses_refuse_a_sector() {
    let mut g = blade(ElementKind::Hex8, 5);
    g.fixed("hub", |q| near(q[0], 0.0));
    let with = |procedure: Procedure| {
        let mut m = g.model.clone();
        let mut step = m.steps()[0].clone();
        step.name = "Other".into();
        step.procedure = procedure;
        m.add_step(step, None).unwrap();
        m
    };
    let limits = Limits::default();
    let m = with(Procedure::Frequency { modes: 2, min_hz: None, max_hz: None });
    let e = fieldcraft_solver::solve_frequency(&m, Some("Other"), &Default::default(), &limits).unwrap_err().to_string();
    assert!(e.contains("cyclic symmetry `cyc`"), "{e}");
    let m = with(Procedure::Buckle { modes: 1, shift: None });
    let e = fieldcraft_solver::solve_buckle(&m, Some("Other"), &limits).unwrap_err().to_string();
    assert!(e.contains("cyclic symmetry `cyc`"), "{e}");
    let mut m = with(Procedure::CoupledTemperatureDisplacement {});
    let conducts = Directional::Isotropic(1.0);
    let thermal = Thermal { conductivity: Some(conducts), specific_heat: None, expansion: Some(conducts), reference_temperature: 293.0 };
    m.replace_material("Mat", Material { thermal: Some(thermal), ..m.material("Mat").unwrap().clone() }).unwrap();
    let e = solve_static(&m, Some("Other"), &limits).unwrap_err().to_string();
    assert!(e.contains("cyclic symmetry `cyc`"), "{e}");
}
