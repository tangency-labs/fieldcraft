//! A solid sphere under external pressure, compared with the hydrostatic Lamé solution
//! (Timoshenko and Goodier, Theory of Elasticity, 3rd ed., §141).
mod common;

use std::collections::BTreeMap;
use std::f64::consts::PI;

use common::{Grid, full, iso};
use fieldcraft_mesh::hex::{HexOptions, Surface, hex_mesh};
use fieldcraft_mesh::size::UniformSize;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_model::{BoundaryCondition, ElementFace, Load, Model, Procedure, Set, Target};
use fieldcraft_solver::{Limits, solve_static};

fn sphere() -> BoundarySurface {
    let (nu, nv) = (32usize, 16usize);
    let mut points = vec![[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
    for j in 1..nv {
        let phi = PI * j as f64 / nv as f64;
        for i in 0..nu {
            let theta = 2.0 * PI * i as f64 / nu as f64;
            points.push([phi.sin() * theta.cos(), phi.sin() * theta.sin(), phi.cos()]);
        }
    }
    let id = |j: usize, i: usize| (2 + (j - 1) * nu + i % nu) as u32;
    let mut triangles = Vec::new();
    for i in 0..nu {
        triangles.push([0, id(1, i), id(1, i + 1)]);
        triangles.push([1, id(nv - 1, i + 1), id(nv - 1, i)]);
    }
    for j in 1..nv - 1 {
        for i in 0..nu {
            let q = [id(j, i), id(j + 1, i), id(j + 1, i + 1), id(j, i + 1)];
            triangles.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
        }
    }
    BoundarySurface::new(&points, &triangles, &[], &SurfaceOptions::default()).unwrap()
}

#[test]
fn mapped_sphere_under_external_pressure_follows_lame() {
    let boundary = sphere();
    for quadratic in [false, true] {
        let mesh = hex_mesh(
            &boundary,
            &[Some(Surface::Sphere { center: [0.0; 3], radius: 1.0 })],
            &UniformSize(0.4),
            &HexOptions { quadratic, ..Default::default() },
        )
        .unwrap();
        let mut model = Model::default();
        let mut param = BTreeMap::new();
        for (i, &point) in mesh.nodes.iter().enumerate() {
            let label = i as u32 + 1;
            model.set_node(label, point).unwrap();
            param.insert(label, point);
        }
        for (i, nodes) in mesh.connectivity.chunks_exact(mesh.kind.node_count()).enumerate() {
            model.set_element(i as u32 + 1, mesh.kind, nodes.iter().map(|n| n + 1).collect()).unwrap();
        }
        let mut grid = Grid { model, param, kind: mesh.kind };
        let (young, nu, pressure) = (1000.0, 0.25, 1.0);
        let strain = -pressure * (1.0 - 2.0 * nu) / young;
        grid.define(iso(young, nu), None, full(), Procedure::Static { inertia_relief: false });
        // A 3-2-1 gauge removes rigid motions while allowing the exact hydrostatic strain.
        // Pick separated nodes so the gauge does not rely on nodes remaining on symmetry planes.
        let nearest = |target: [f64; 3]| {
            grid.param
                .iter()
                .min_by(|a, b| {
                    let distance = |p: &[f64; 3]| (0..3).map(|i| (p[i] - target[i]).powi(2)).sum::<f64>();
                    distance(a.1).total_cmp(&distance(b.1))
                })
                .map(|(&label, &point)| (label, point))
                .unwrap()
        };
        let anchors = [nearest([1.0, 0.0, 0.0]), nearest([-1.0, 0.0, 0.0]), nearest([0.0, 1.0, 0.0])];
        assert!(anchors[0].1[0] - anchors[1].1[0] > 1.0 && anchors[2].1[1] - anchors[0].1[1] > 0.5);
        for (name, (label, point), axes) in [
            ("anchor_a", anchors[0], [true, true, true]),
            ("anchor_b", anchors[1], [false, true, true]),
            ("anchor_c", anchors[2], [false, false, true]),
        ] {
            grid.model.add_set(name, Set { nodes: vec![label], ..Default::default() }).unwrap();
            let mut values = [None; 6];
            for axis in 0..3 {
                if axes[axis] {
                    values[axis] = Some(strain * point[axis]);
                }
            }
            grid.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values });
        }
        let faces = mesh.boundary.iter().map(|f| ElementFace { element: f.element + 1, face: f.face }).collect();
        grid.model.add_set("surface", Set { faces, ..Default::default() }).unwrap();
        grid.load("pressure", Load::Pressure { set: "surface".into(), magnitude: pressure });
        let result = solve_static(&grid.model, Some("Step"), &Limits::default()).unwrap();
        let mut worst: f64 = 0.0;
        for (&label, displacement) in result.nodes.iter().zip(&result.displacement) {
            let point = grid.model.node(label).unwrap().xyz;
            for k in 0..3 {
                worst = worst.max((displacement[k] - strain * point[k]).abs());
            }
        }
        assert!(worst < 1e-8, "quadratic={quadratic}, displacement error {worst}");
    }
}
