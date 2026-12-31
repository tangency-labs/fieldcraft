//! A transient coupled temperature–displacement step is solved by FieldCraft's own solver and
//! not written to Abaqus, Nastran or LS-DYNA decks: every writer refuses it by step name rather
//! than silently writing a steady step or dropping it.

mod common;

use common::{abaqus, lsdyna, nastran};
use fieldcraft_decks::Error;
use fieldcraft_model::{
    BoundaryCondition, Directional, Elastic, ElementKind, Load, Material, Model, Procedure, Section, SectionKind, Set, Step, Target, Thermal,
    Transient,
};

fn transient_coupled_model() -> Model {
    let mut m = Model::default();
    for (l, x) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [0.0, 0.0, 1.0])] {
        m.set_node(l, x).unwrap();
    }
    m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("base", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    let steel = Material {
        elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }),
        density: Some(7.85e-9),
        thermal: Some(Thermal {
            conductivity: Some(Directional::Isotropic(45.0)),
            specific_heat: Some(460.0),
            expansion: Some(Directional::Isotropic(1.2e-5)),
            reference_temperature: 20.0,
        }),
        ..Material::default()
    };
    m.add_material("Steel", steel).unwrap();
    m.add_section(
        "all",
        Section { set: "all".into(), material: "Steel".into(), kind: SectionKind::Solid {}, formulation: Default::default(), reference_point: None },
    )
    .unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.add_boundary_condition("cold", BoundaryCondition::Temperature { target: Target::Set("base".into()), value: 20.0 }).unwrap();
    m.add_load("heat", Load::HeatSource { set: "all".into(), power: 1.0e5 }).unwrap();
    let mut step = Step::new(
        "Quench",
        Procedure::CoupledTemperatureDisplacement {
            transient: Some(Transient { initial_temperature: 20.0, ..Transient::new(10.0, 0.5) }),
            output_interval: Some(1.0),
        },
    );
    step.boundary_conditions.insert("fix".into());
    step.boundary_conditions.insert("cold".into());
    step.loads.insert("heat".into());
    m.add_step(step, None).unwrap();
    m
}

#[test]
fn every_format_refuses_transient_coupled_step_by_name() {
    let m = transient_coupled_model();
    for (format, result) in
        [("abaqus", abaqus::write(&m).map(drop)), ("nastran", nastran::write(&m).map(drop)), ("lsdyna", lsdyna::write(&m).map(drop))]
    {
        match result {
            Err(Error::Unsupported { what, .. }) => {
                assert!(what.contains("step `Quench`") && what.contains("transient coupled_temperature_displacement"), "{format}: {what}");
            }
            other => panic!("{format}: expected unsupported, got {other:?}"),
        }
    }
}
