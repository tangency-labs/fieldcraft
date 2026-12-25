//! Elastic constants and expansions that follow the temperature: no writer expresses the tables
//! yet, and a deck with the constants beside them would describe another material, so each format
//! refuses it by name. The tables of the heat properties stay out of the decks as before.

mod common;

use common::{abaqus, lsdyna, nastran};
use fieldcraft_decks::Error;
use fieldcraft_model::{
    BoundaryCondition, Elastic, ElementKind, Material, Model, Procedure, Section, SectionKind, Set, Step, Target, TemperatureDependent,
    TemperatureTable,
};

fn model(temperature_dependent: TemperatureDependent) -> Model {
    let mut m = Model::default();
    for (l, x) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [0.0, 0.0, 1.0])] {
        m.set_node(l, x).unwrap();
    }
    m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    let steel = Material {
        elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }),
        density: Some(7850.0),
        temperature_dependent: Some(temperature_dependent),
        ..Material::default()
    };
    m.add_material("Steel", steel).unwrap();
    let section =
        Section { set: "all".into(), material: "Steel".into(), kind: SectionKind::Solid {}, formulation: Default::default(), reference_point: None };
    m.add_section("all", section).unwrap();
    m.add_set("base", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    let mut step = Step::new("Load", Procedure::Static {});
    step.boundary_conditions.insert("fix".into());
    m.add_step(step, None).unwrap();
    m
}

#[test]
fn every_format_refuses_a_modulus_table_by_name() {
    let table = |a: f64, b: f64| Some(TemperatureTable(vec![[300.0, a], [700.0, b]]));
    let write =
        |m: &Model| [("abaqus", abaqus::write(m).map(drop)), ("nastran", nastran::write(m).map(drop)), ("lsdyna", lsdyna::write(m).map(drop))];
    for (format, result) in write(&model(TemperatureDependent { young: table(210e9, 170e9), ..TemperatureDependent::default() })) {
        match result {
            Err(Error::Unsupported { what, .. }) => {
                assert!(what.contains("material `Steel` has a temperature table of its Young's modulus"), "{format}: {what}")
            }
            other => panic!("{format}: expected unsupported, got {other:?}"),
        }
    }
    for (format, result) in write(&model(TemperatureDependent { density: table(7850.0, 7700.0), ..TemperatureDependent::default() })) {
        assert!(result.is_ok(), "{format}: {result:?}");
    }
}
