//! A finite-volume fluid step is solved by FieldCraft's own solver and not written to decks: every structural
//! writer refuses it, naming the step, as it refuses a lattice fluid step.

mod common;

use common::{abaqus, lsdyna, nastran};
use fieldcraft_decks::Error;
use fieldcraft_model::{ElementKind, Fluid, FluidFv, FluidRegion, GeometryRef, Material, Model, Procedure, RegionBoundary, RegionCondition, Step};

/// One hex8 cell of air in a fluid region with an inflow, and a finite-volume step solving it.
fn model() -> Model {
    let mut m = Model::default();
    let corners =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
    for (l, x) in (1..).zip(corners) {
        m.set_node(l, x).unwrap();
    }
    m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
    m.add_material("Air", Material { density: Some(1.2), fluid: Some(Fluid::Newtonian { viscosity: 1.8e-5 }), ..Material::default() }).unwrap();
    let inflow = RegionBoundary {
        faces: vec![GeometryRef::face("Box", "left").unwrap()],
        condition: RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None },
    };
    let region = FluidRegion {
        material: "Air".into(),
        bodies: Vec::new(),
        boundaries: vec![inflow],
        periodic: Vec::new(),
        layers: Vec::new(),
        depth: Default::default(),
        initial_velocity: [0.0; 3],
        acceleration: [0.0; 3],
        mach: None,
    };
    m.add_fluid_region("Wake", region).unwrap();
    let step = FluidFv {
        domain: "Wake".into(),
        end_time: 1.0,
        time_step: None,
        frames: 10,
        frames_from: None,
        ramp: None,
        reference: None,
        probes: Vec::new(),
        vorticity_range: None,
    };
    m.add_step(Step::new("Flow", Procedure::FluidFv(step)), None).unwrap();
    m
}

#[test]
fn every_format_refuses_a_finite_volume_step() {
    let m = model();
    for (format, result) in
        [("abaqus", abaqus::write(&m).map(drop)), ("nastran", nastran::write(&m).map(drop)), ("lsdyna", lsdyna::write(&m).map(drop))]
    {
        match result {
            Err(Error::Unsupported { what, .. }) => assert!(what.contains("fluid step `Flow`"), "{format}: {what}"),
            other => panic!("{format}: expected unsupported, got {other:?}"),
        }
    }
}
