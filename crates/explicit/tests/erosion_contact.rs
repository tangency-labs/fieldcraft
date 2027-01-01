//! Eroding contact: a column of three layers, one of them weak, struck from above. When the weak
//! layer erodes, the surfaces behind it take over, so the strike ends on the next layer and bounces
//! back instead of falling through the rest of the column.

use fieldcraft_explicit::{ExplicitResult, Limits, solve_explicit};
use fieldcraft_model::*;

const LAYER: f64 = 0.5;

/// Blocks of 2 × 2 elements in plan, 1 × 1 wide: three layers sharing their nodes from z = 0 (the
/// `weak` one, 0 at the bottom, yields and erodes) and the striker just above them, the parts `thrown` moving down.
fn struck_column(weak: usize, whole: bool, thrown: &[&str]) -> (Model, ExplicitResult) {
    let mut m = Model::default();
    let elastic = Some(Elastic::Isotropic { young: 1.0e5, poisson: 0.0 });
    m.add_material("strong", Material { elastic, density: Some(1.0), ..Material::default() }).unwrap();
    // In the middle it is soft too. Crushed between two layers it cannot spread, so a stiff one would erode under a pressure
    // far above its yield stress, let go of all of it in one increment, and leave the increment ten times as long.
    let (young, yield_stress) = if weak == 1 { (1.0e3, 10.0) } else { (1.0e5, 100.0) };
    let soft = Some(Elastic::Isotropic { young, poisson: 0.0 });
    let plastic = Some(Plastic::Bilinear { yield_stress, hardening_modulus: 0.0, hardening: Hardening::Isotropic });
    let erosion = Some(Erosion { plastic_strain: 0.05 });
    // Light, so the strike crushes it instead of handing it its momentum.
    m.add_material("weak", Material { elastic: soft, density: Some(0.01), plastic, erosion, ..Material::default() }).unwrap();
    let mut element = 1;
    // Node labels: 100 per level, levels 0 to 3 the column, 4 and 5 the striker.
    let node = |level: usize, i: usize, j: usize| (100 * level + 3 * j + i + 1) as u32;
    let gap = 0.01;
    for level in 0..6 {
        let z = if level < 4 { level as f64 * LAYER } else { (level - 1) as f64 * LAYER + gap };
        for j in 0..3 {
            for i in 0..3 {
                m.set_node(node(level, i, j), [0.5 * i as f64, 0.5 * j as f64, z]).unwrap();
            }
        }
    }
    let (mut bottoms, mut tops) = (Vec::new(), Vec::new());
    for (part, level) in [("layer-0", 0), ("layer-1", 1), ("layer-2", 2), ("striker", 4)] {
        let mut elements = Vec::new();
        for j in 0..2 {
            for i in 0..2 {
                let ring = |l: usize| [node(l, i, j), node(l, i + 1, j), node(l, i + 1, j + 1), node(l, i, j + 1)];
                m.set_element(element, ElementKind::Hex8, [ring(level), ring(level + 1)].concat()).unwrap();
                elements.push(element);
                element += 1;
            }
        }
        if level == 2 {
            tops = elements.iter().map(|e| ElementFace { element: *e, face: 2 }).collect();
        }
        if level == 4 {
            bottoms = elements.iter().map(|e| ElementFace { element: *e, face: 1 }).collect();
        }
        let nodes = [level, level + 1].iter().flat_map(|l| (0..9).map(move |k| (100 * l + k + 1) as u32)).collect();
        m.add_set(part, Set { elements, nodes, ..Set::default() }).unwrap();
        let material = if part == format!("layer-{weak}") { "weak" } else { "strong" };
        let formulation = Formulation { integration: Integration::Reduced, ..Formulation::default() };
        let section = Section { set: part.into(), material: material.into(), kind: SectionKind::Solid {}, formulation, reference_point: None };
        m.add_section(part, section).unwrap();
    }
    m.add_set("top", Set { faces: tops, ..Set::default() }).unwrap();
    m.add_set("bottom", Set { faces: bottoms, ..Set::default() }).unwrap();
    m.add_set("base", Set { nodes: (1..=9).collect(), ..Set::default() }).unwrap();
    let surfaces =
        if whole { ContactSurfaces::General { surface: None } } else { ContactSurfaces::Pair { main: "top".into(), secondary: "bottom".into() } };
    m.add_contact("strike", Contact { surfaces, friction: Friction::NONE, penalty_scale: 1.0, initial_penetration: InitialPenetration::Refuse })
        .unwrap();
    let mut step = ExplicitDynamic::new(0.09);
    step.initial_velocities = thrown.iter().map(|p| InitialVelocity { set: (*p).into(), velocity: [0.0, 0.0, -10.0] }).collect();
    step.output_interval = Some(0.001);
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "hold", true).unwrap();
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    (m, r)
}

/// The mean height of a level's nodes in a frame.
fn height(m: &Model, r: &ExplicitResult, frame: usize, level: u32) -> f64 {
    let at = |label: u32| {
        let k = r.nodes.iter().position(|l| *l == label).unwrap();
        m.node(label).unwrap().xyz[2] + r.frames[frame].displacement[k][2]
    };
    (1..=9).map(|k| at(100 * level + k)).sum::<f64>() / 9.0
}

/// The weak layer on top erodes under the striker, which goes on to the layer below: that layer's
/// top was inside the column, in no surface, until then.
#[test]
fn what_breaks_through_a_layer_lands_on_the_next() {
    for whole in [true, false] {
        let (m, r) = struck_column(2, whole, &["striker"]);
        assert!(r.completed && r.eroded.len() == 4, "{:?}", r.eroded);
        // How far the striker's bottom (level 4) has gone below the top of the layer under the weak one (level 2).
        let deepest = (0..r.frames.len()).map(|f| height(&m, &r, f, 2) - height(&m, &r, f, 4)).fold(f64::NEG_INFINITY, f64::max);
        let last = r.frames.last().unwrap();
        let striker: Vec<f64> = r.nodes.iter().zip(&last.velocity).filter(|(l, _)| **l > 400).map(|(_, v)| v[2]).collect();
        let velocity = striker.iter().sum::<f64>() / striker.len() as f64;
        eprintln!("whole {whole}: deepest {deepest:.4}, final velocity {velocity:.3}, balance {:.2e}", r.energy.relative_error(r.initial_kinetic));
        assert!(deepest > -0.02 && deepest < 0.1, "the striker lands on the layer: {deepest}");
        assert!(velocity > 1.0, "and bounces: {velocity}");
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.02, "{:?}", r.energy);
    }
}

/// The weak layer in the middle erodes first: general contact on the whole model takes both walls of
/// the cavity, and the layer above it, thrown down with the striker, lands on the one below.
#[test]
fn a_cavity_closes_on_its_own_walls() {
    let (m, r) = struck_column(1, true, &["striker", "layer-2"]);
    assert!(r.completed && r.eroded.len() == 4, "{:?}", r.eroded);
    let deepest = (0..r.frames.len()).map(|f| height(&m, &r, f, 1) - height(&m, &r, f, 2)).fold(f64::NEG_INFINITY, f64::max);
    eprintln!("cavity: deepest {deepest:.4}, balance {:.2e}", r.energy.relative_error(r.initial_kinetic));
    assert!(deepest > -0.02 && deepest < 0.1, "the upper layer lands on the lower: {deepest}");
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.02, "{:?}", r.energy);
}
