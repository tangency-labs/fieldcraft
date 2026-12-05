//! The cases of the twin and device tests: our own models from their published descriptions.
#![allow(dead_code)]

use std::f64::consts::PI;

use fieldcraft_fv::boundary::{Boundaries, Condition, Start};
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_model::ElementKind;

// The test crate's root declares `fv_common` (the fv tests' mesh helpers).
use crate::fv_common::channel::{CYL, H, INLET, OUTLET, WALL, build_mesh, min_cell_size};
use crate::fv_common::{ALL, Wrap, X0, X1, Y0, Y1, Z0, Z1, box_mesh, fluid};

/// A velocity profile of an inflow patch (`Condition` is not `Clone`).
#[derive(Debug, Clone, Copy)]
pub enum Profile {
    Uniform([f64; 3]),
    /// 4 peak y (h − y)/h² along x.
    Parabola {
        peak: f64,
        height: f64,
    },
}

/// What a boundary patch of a case holds (`Condition` is not `Clone`).
#[derive(Debug, Clone, Copy)]
pub enum Patch {
    Wall([f64; 3]),
    Outflow(f64),
    Inflow(Profile, Option<Start>),
}

pub struct Case {
    pub name: &'static str,
    pub mesh: Mesh,
    pub patches: Vec<(u16, Patch)>,
    pub fluid: Fluid,
    pub dt: f64,
    pub initial: Box<dyn Fn([f64; 3]) -> (f64, [f64; 3])>,
    pub steps: usize,
}

fn conditions_of(mesh: &Mesh, patches: &[(u16, Patch)]) -> Boundaries {
    let conditions = patches
        .iter()
        .map(|&(p, c)| {
            (
                p,
                match c {
                    Patch::Wall(v) => Condition::wall(v),
                    Patch::Outflow(pressure) => Condition::Outflow { pressure },
                    Patch::Inflow(profile, start) => Condition::Inflow {
                        velocity: match profile {
                            Profile::Uniform(u) => Box::new(move |_: [f64; 3]| u),
                            Profile::Parabola { peak, height } => {
                                Box::new(move |x: [f64; 3]| [4.0 * peak * x[1] * (height - x[1]) / (height * height), 0.0, 0.0])
                            }
                        },
                        start,
                    },
                },
            )
        })
        .collect();
    Boundaries::new(mesh, conditions).expect("the case's boundaries")
}

impl Case {
    /// The case's boundary conditions, built anew.
    pub fn boundaries(&self) -> Boundaries {
        conditions_of(&self.mesh, &self.patches)
    }
}

fn viscous_limit(mesh: &Mesh, patches: &[(u16, Patch)], fluid: &Fluid) -> f64 {
    Solver::viscous_time_step(mesh, &conditions_of(mesh, patches), fluid).expect("viscous limit")
}

/// The Taylor–Green vortex on a periodic box, Ma 0.25.
pub fn taylor_green() -> Case {
    let mesh = box_mesh(ElementKind::Hex8, [2.0 * PI, 2.0 * PI, 2.0 * PI / 16.0], [16, 16, 1], ALL, 0.0);
    let fluid = fluid(4.0, 0.05);
    let c2 = fluid.sound_speed * fluid.sound_speed;
    let dt = (0.25 * 2.0 * PI / 16.0).min(viscous_limit(&mesh, &[], &fluid));
    Case {
        name: "Taylor-Green",
        mesh,
        patches: Vec::new(),
        fluid,
        dt,
        initial: Box::new(move |x| {
            (1.0 + 0.25 * ((2.0 * x[0]).cos() + (2.0 * x[1]).cos()) / c2, [x[0].sin() * x[1].cos(), -x[0].cos() * x[1].sin(), 0.0])
        }),
        steps: 20,
    }
}

/// The lid-driven cavity, Ma 0.2.
pub fn cavity() -> Case {
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0 / 16.0], [16, 16, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let patches = vec![(X0, Patch::Wall([0.0; 3])), (X1, Patch::Wall([0.0; 3])), (Y0, Patch::Wall([0.0; 3])), (Y1, Patch::Wall([1.0, 0.0, 0.0]))];
    let fluid = fluid(5.0, 0.01);
    let dt = viscous_limit(&mesh, &patches, &fluid).min(0.25 / 16.0);
    Case { name: "cavity", mesh, patches, fluid, dt, initial: Box::new(|_| (1.0, [0.0; 3])), steps: 40 }
}

/// Walls (one sliding) and a pressure outflow on distorted cells, with a body force. The walled box on Hex8 and on
/// Wedge6, which is walled on x and y with z periodic.
pub fn walls_and_outflow(kind: ElementKind) -> Case {
    let wedge = kind == ElementKind::Wedge6;
    let wrap = Wrap { x: false, y: false, z: wedge };
    let mesh = box_mesh(kind, [1.2, 1.0, 0.8], [6, 5, 4], wrap, 0.2);
    let mut patches = vec![(X0, Patch::Wall([0.0; 3])), (X1, Patch::Outflow(0.0))];
    if wedge {
        patches[0].1 = Patch::Wall([0.0, 0.3, 0.0]);
        patches.extend([(Y0, Patch::Wall([0.0; 3])), (Y1, Patch::Wall([0.0; 3]))]);
    } else {
        patches.extend([(Z0, Patch::Wall([0.0; 3])), (Z1, Patch::Wall([0.3, 0.0, 0.0])), (Y0, Patch::Wall([0.0; 3])), (Y1, Patch::Wall([0.0; 3]))]);
    }
    let fluid = Fluid { density: 1.0, sound_speed: 2.0, viscosity: 0.02, bulk_viscosity: 0.02 * 2.0 / 3.0, body_force: [0.5, 0.0, 0.0] };
    let dt = 0.5 * viscous_limit(&mesh, &patches, &fluid).min(0.2 / 2.0);
    Case {
        name: if wedge { "walls and outflow, Wedge6" } else { "walls and outflow, Hex8" },
        mesh,
        patches,
        fluid,
        dt,
        initial: Box::new(|x| (1.0 + 0.01 * (2.0 * PI * x[0] / 1.2).sin(), [0.2 * (PI * x[2] / 0.8).sin(), 0.0, 0.0])),
        steps: 20,
    }
}

/// A channel from rest: a uniform inflow rising over 30 steps with a transverse gust, walls, a pressure outflow. Ma 0.2.
pub fn ramped_channel() -> Case {
    let mesh = box_mesh(ElementKind::Hex8, [2.0, 1.0, 1.0 / 8.0], [16, 8, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let fluid = fluid(5.0, 0.01);
    let steady = vec![
        (X0, Patch::Inflow(Profile::Uniform([1.0, 0.0, 0.0]), None)),
        (X1, Patch::Outflow(0.0)),
        (Y0, Patch::Wall([0.0; 3])),
        (Y1, Patch::Wall([0.0; 3])),
    ];
    let dt = viscous_limit(&mesh, &steady, &fluid).min(0.25 / 8.0);
    let mut patches = steady;
    patches[0].1 = Patch::Inflow(Profile::Uniform([1.0, 0.0, 0.0]), Some(Start { ramp: 30.0 * dt, gust: [0.0, 0.05, 0.0] }));
    Case { name: "ramped channel", mesh, patches, fluid, dt, initial: Box::new(|_| (1.0, [0.0; 3])), steps: 40 }
}

/// The Schäfer–Turek channel (n_c = 8, n_r = 4) from rest: the parabolic inflow of 2D-1 (U_m = 0.3) rising over 16 steps,
/// at Ma 0.2 (c_s = 1.5) as the other cases.
pub fn cylinder_channel() -> Case {
    let (mesh, _) = build_mesh(8, 4);
    let fluid = fluid(1.5, 1e-3);
    let inlet = |start| Patch::Inflow(Profile::Parabola { peak: 0.3, height: H }, start);
    let steady = vec![(CYL, Patch::Wall([0.0; 3])), (WALL, Patch::Wall([0.0; 3])), (INLET, inlet(None)), (OUTLET, Patch::Outflow(0.0))];
    let dt = viscous_limit(&mesh, &steady, &fluid).min(0.25 * min_cell_size(&mesh) / (1.5 * 0.3));
    let mut patches = steady;
    patches[2].1 = inlet(Some(Start { ramp: 16.0 * dt, gust: [0.0; 3] }));
    Case { name: "cylinder channel", mesh, patches, fluid, dt, initial: Box::new(|_| (1.0, [0.0; 3])), steps: 20 }
}

/// The cases: Taylor–Green, the cavity, walls and outflow on Hex8 and on Wedge6, the ramped channel and the cylinder channel.
pub fn all() -> Vec<Case> {
    vec![taylor_green(), cavity(), walls_and_outflow(ElementKind::Hex8), walls_and_outflow(ElementKind::Wedge6), ramped_channel(), cylinder_channel()]
}
