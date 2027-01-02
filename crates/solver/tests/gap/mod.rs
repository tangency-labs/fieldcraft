//! Meshes of the space between conductors, for the electrostatic field and the beams through it.
#![allow(dead_code)]

use fieldcraft_model::*;
use fieldcraft_solver::electrostatic::{Conductor, Held};

/// A grid of n₁ × n₂ `quad8` cells over [0, 1]², mapped; or of `hex8`, one deep, over their corners.
/// Sets `low`, `middle` and `high` are its nodes at s = 0, ½ and 1, `cathode` its sides at s = 0, and `inner`
/// and `outer` its elements below and above s = ½.
pub fn grid(n: [usize; 2], depth: Option<f64>, map: impl Fn([f64; 2]) -> [f64; 2]) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize, k: usize| (1 + i + (2 * n[0] + 1) * (j + (2 * n[1] + 1) * k)) as u32;
    let mut sets: [Vec<u32>; 3] = Default::default();
    let mut add = |m: &mut Model, i: usize, j: usize, k: usize| {
        let [x, y] = map([i as f64 / (2 * n[0]) as f64, j as f64 / (2 * n[1]) as f64]);
        let l = label(i, j, k);
        m.set_node(l, [x, y, k as f64 * depth.unwrap_or(0.0)]).unwrap();
        if let Some(s) = [0, n[0], 2 * n[0]].iter().position(|at| *at == i) {
            sets[s].push(l);
        }
        l
    };
    let mut halves: [Vec<u32>; 2] = Default::default();
    let mut next = 1;
    for j in 0..n[1] {
        for i in 0..n[0] {
            let (a, b) = (2 * i, 2 * j);
            let corners = [[a, b], [a + 2, b], [a + 2, b + 2], [a, b + 2]];
            let sides = [[a + 1, b], [a + 2, b + 1], [a + 1, b + 2], [a, b + 1]];
            let (kind, nodes): (_, Vec<u32>) = match depth {
                None => (ElementKind::Quad8, corners.iter().chain(&sides).map(|[i, j]| add(&mut m, *i, *j, 0)).collect()),
                Some(_) => {
                    (ElementKind::Hex8, [0, 1].iter().flat_map(|k| corners.map(|[i, j]| (i, j, *k))).map(|(i, j, k)| add(&mut m, i, j, k)).collect())
                }
            };
            m.set_element(next, kind, nodes).unwrap();
            halves[usize::from(2 * i >= n[0])].push(next);
            next += 1;
        }
    }
    let low = sets[0].clone();
    for (name, mut nodes) in ["low", "middle", "high"].into_iter().zip(sets).filter(|s| !s.1.is_empty()) {
        nodes.sort_unstable();
        nodes.dedup();
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    for (name, elements) in ["inner", "outer"].into_iter().zip(halves).filter(|s| !s.1.is_empty()) {
        m.add_set(name, Set { elements, ..Set::default() }).unwrap();
    }
    for (name, permittivity) in [("Two", 2.0), ("Five", 5.0)] {
        let electromagnetic = Some(Electromagnetic { permittivity, ..Electromagnetic::default() });
        m.add_material(name, Material { electromagnetic, ..Material::default() }).unwrap();
    }
    m.add_material("Plain", Material { density: Some(1000.0), ..Material::default() }).unwrap();
    let on = |nodes: Option<Vec<u32>>| nodes.unwrap().iter().all(|n| low.contains(n));
    let (mut edges, mut faces) = (Vec::new(), Vec::new());
    for (l, e) in m.elements() {
        if depth.is_some() {
            let sides = (1..=e.kind.faces().len() as u8).map(|face| ElementFace { element: *l, face });
            faces.extend(sides.filter(|f| on(m.face_nodes(*f))));
        } else {
            let sides = (1..=e.kind.edges().len() as u8).map(|edge| ElementEdge { element: *l, edge });
            edges.extend(sides.filter(|s| on(m.edge_nodes(*s))));
        }
    }
    m.add_set("cathode", Set { edges, faces, ..Set::default() }).unwrap();
    m
}

pub fn at(set: &str, volts: f64) -> Conductor {
    Conductor { set: set.into(), held: Held::Potential(volts) }
}

pub fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

/// Radii from a to b, by equal ratios.
pub fn radius(a: f64, b: f64, s: f64) -> f64 {
    a * (b / a).powf(s)
}
