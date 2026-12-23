//! An implicit dynamic step is solved by FieldCraft's own solver and not written to decks yet:
//! every writer refuses it, naming the step, rather than writing it as another procedure or
//! leaving it out.

mod common;

use common::{abaqus, lsdyna, nastran};
use fieldcraft_decks::Error;
use fieldcraft_model::steps::ImplicitDynamic;
use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, ElementKind, Load, Material, Model, Procedure, Section, SectionKind, Set, Step, Target,
};

/// One tetrahedron held at its base, a force on its apex, and an implicit dynamic step (or a
/// static one).
fn model(procedure: Procedure) -> Model {
    let mut m = Model::default();
    for (l, x) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [0.0, 0.0, 1.0])] {
        m.set_node(l, x).unwrap();
    }
    m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("base", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    m.add_set("apex", Set { nodes: vec![4], ..Set::default() }).unwrap();
    let steel = Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), density: Some(7.85e-9), ..Material::default() };
    m.add_material("Steel", steel).unwrap();
    m.add_section(
        "all",
        Section { set: "all".into(), material: "Steel".into(), kind: SectionKind::Solid {}, formulation: Default::default(), reference_point: None },
    )
    .unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.add_load("push", Load::Force { target: Target::Set("apex".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Shake", procedure);
    step.boundary_conditions.insert("fix".into());
    step.loads.insert("push".into());
    m.add_step(step, None).unwrap();
    m
}

#[test]
fn every_format_refuses_an_implicit_dynamic_step() {
    let m = model(Procedure::ImplicitDynamic(ImplicitDynamic::new(1e-3, 1e-5)));
    for (format, result) in
        [("abaqus", abaqus::write(&m).map(drop)), ("nastran", nastran::write(&m).map(drop)), ("lsdyna", lsdyna::write(&m).map(drop))]
    {
        match result {
            Err(Error::Unsupported { what, .. }) => assert!(what.contains("step `Shake`: implicit"), "{format}: {what}"),
            other => panic!("{format}: expected unsupported, got {other:?}"),
        }
    }
    // The same model with a static step is written.
    let m = model(Procedure::Static { inertia_relief: false });
    for (format, result) in
        [("abaqus", abaqus::write(&m).map(drop)), ("nastran", nastran::write(&m).map(drop)), ("lsdyna", lsdyna::write(&m).map(drop))]
    {
        assert!(result.is_ok(), "{format}: {result:?}");
    }
}
