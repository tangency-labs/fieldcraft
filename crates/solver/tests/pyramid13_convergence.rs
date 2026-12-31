//! A manufactured cubic harmonic displacement on conforming quadratic pyramid meshes.
//! With div u = 0 and Δu = 0, Navier's homogeneous elastic equation holds exactly.
mod common;

use std::collections::BTreeMap;

use common::{Grid, full, iso};
use fieldcraft_model::{BoundaryCondition, ElementKind, Model, Procedure, Set, Target};
use fieldcraft_solver::{Limits, solve_static};

fn field([x, y, _]: [f64; 3]) -> [f64; 3] {
    [x * x * x - 3.0 * x * y * y, y * y * y - 3.0 * x * x * y, 0.0]
}

/// Split each cube into six pyramids with a common cell-centre apex and shared edge nodes.
fn pyramid_grid(n: usize) -> Grid {
    let mut model = Model::default();
    let mut param = BTreeMap::new();
    let mut vertices = BTreeMap::<[usize; 3], u32>::new();
    let mut edges = BTreeMap::<(u32, u32), u32>::new();
    let mut next_node = 1u32;
    let corner_offsets = [[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0, 0, 2], [2, 0, 2], [2, 2, 2], [0, 2, 2]];
    let mut element = 1u32;
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let base = [2 * x, 2 * y, 2 * z];
                let mut vertex = |offset: [usize; 3]| {
                    let ijk = [0, 1, 2].map(|k| base[k] + offset[k]);
                    *vertices.entry(ijk).or_insert_with(|| {
                        let p = ijk.map(|a| a as f64 / (2 * n) as f64);
                        let id = next_node;
                        next_node += 1;
                        model.set_node(id, p).unwrap();
                        param.insert(id, p);
                        id
                    })
                };
                let corners: Vec<u32> = corner_offsets.iter().map(|&o| vertex(o)).collect();
                let apex = vertex([1, 1, 1]);
                for face in ElementKind::Hex8.faces() {
                    let mut nodes: Vec<u32> = face.iter().rev().map(|&i| corners[i]).collect();
                    nodes.push(apex);
                    for edge in ElementKind::Pyramid5.edges() {
                        let [a, b] = **edge else { panic!("pyramid edge") };
                        let pair = (nodes[a].min(nodes[b]), nodes[a].max(nodes[b]));
                        let id = *edges.entry(pair).or_insert_with(|| {
                            let p = [0, 1, 2].map(|k| (param[&pair.0][k] + param[&pair.1][k]) * 0.5);
                            let id = next_node;
                            next_node += 1;
                            model.set_node(id, p).unwrap();
                            param.insert(id, p);
                            id
                        });
                        nodes.push(id);
                    }
                    model.set_element(element, ElementKind::Pyramid13, nodes).unwrap();
                    element += 1;
                }
            }
        }
    }
    Grid { model, param, kind: ElementKind::Pyramid13 }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn quadratic_pyramids_converge_to_a_cubic_harmonic_elastic_solution() {
    let mut errors = Vec::new();
    for n in [2, 4, 8] {
        let mut g = pyramid_grid(n);
        g.define(iso(1000.0, 0.25), None, full(), Procedure::Static { inertia_relief: false });
        let boundary = g.nodes_where(|p| p.iter().any(|v| *v == 0.0 || *v == 1.0));
        for label in boundary {
            let name = format!("boundary_{label}");
            let u = field(g.model.node(label).unwrap().xyz);
            g.model.add_set(&name, Set { nodes: vec![label], ..Default::default() }).unwrap();
            g.bc(
                &name,
                BoundaryCondition::Displacement { target: Target::Set(name.clone()), values: [Some(u[0]), Some(u[1]), Some(u[2]), None, None, None] },
            );
        }
        let result = solve_static(&g.model, Some("Step"), &Limits::default()).unwrap();
        let error = result
            .nodes
            .iter()
            .zip(&result.displacement)
            .map(|(&label, u)| {
                let exact = field(g.model.node(label).unwrap().xyz);
                (0..3).map(|k| (u[k] - exact[k]).powi(2)).sum::<f64>()
            })
            .sum::<f64>()
            .sqrt()
            / (result.nodes.len() as f64).sqrt();
        eprintln!("pyramid13 n={n}, RMS displacement error={error:.6e}");
        errors.push(error);
    }
    // Halving h should approach an eightfold reduction for the smooth cubic field.
    // Allow coarse-grid effects while still detecting a drop to second-order convergence.
    assert!(errors.windows(2).all(|e| e[1] < e[0] / 6.0), "{errors:?}");
}
