//! The `magnetostatic` kind: a magnetic vector potential and flux density over the step's nodes, the element field
//! points, optional element energies and mean densities, and the body forces.
//!
//! The fields `potential` and `b` are over the nodes. The table `elements` holds each element's field points (xyz then
//! the flux density). The table `bodies` holds each body's name, force and torque.

use fieldcraft_fem::magnetostatic::PointB;
use fieldcraft_model::MagnetostaticFormulation;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::magnetostatic::{BodyForce, ElementB, ElementEnergy, MagneticBodyForce, MagnetostaticResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{ascending, check_count, flat, head_value, read_element_table, read_head, records, write_element_table};
use crate::rstore::{Encoding, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::{Error, Result};

pub const KIND: &str = "magnetostatic";
/// Newest schema this reader supports. Keep planar writes readable by schema-1 readers.
pub const SCHEMA: u32 = 2;

pub(super) fn schema(formulation: MagnetostaticFormulation) -> u32 {
    match formulation {
        MagnetostaticFormulation::PlanarAz => 1,
        MagnetostaticFormulation::AxisymmetricAphi => SCHEMA,
    }
}

fn is_planar(formulation: &MagnetostaticFormulation) -> bool {
    *formulation == MagnetostaticFormulation::PlanarAz
}

/// A missing formulation identifies the original planar layout.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    #[serde(skip_serializing_if = "is_planar")]
    formulation: MagnetostaticFormulation,
    step: String,
    stats: Stats,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &MagnetostaticResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &MagnetostaticResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    w.labels(store, "nodes", &r.nodes)?;
    w.field_f64(store, "potential", "nodes", 1, Some("magnetic_vector_potential"), &r.potential, enc)?;
    w.field_f64(store, "b", "nodes", 3, Some("magnetic_flux_density"), &flat(&r.b), enc)?;
    if !r.elements.is_empty() {
        write_elements(store, w, &r.elements)?;
    }
    if !r.energies.is_empty() {
        w.column_u32(store, "energy", "label", &r.energies.iter().map(|e| e.label).collect::<Vec<_>>())?;
        w.column_f64(store, "energy", "value", 1, &r.energies.iter().map(|e| e.energy).collect::<Vec<_>>())?;
        w.column_f64(store, "energy", "density", 1, &r.energies.iter().map(|e| e.density).collect::<Vec<_>>())?;
    }
    w.strings(store, "warnings", &r.warnings)?;
    write_bodies(store, w, r)?;
    let head = Head { formulation: r.formulation, step: r.step.clone(), stats: r.stats.clone() };
    Ok((head_value(&head, "the magnetostatic head")?, Vec::new()))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<MagnetostaticResult> {
    let head: Head = read_head(r, "the magnetostatic head")?;
    let nodes = r.labels("nodes")?;
    let potential = r.field_f64("potential", "nodes", 1)?;
    let b = records::<3>(&r.field_f64("b", "nodes", 3)?)?;
    let labels = r.column_u32("energy", "label")?;
    let values = r.column_f64("energy", "value", 1)?;
    let densities = r.column_f64("energy", "density", 1)?;
    if labels.is_empty() && ["tables/energy/label", "tables/energy/value", "tables/energy/density"].iter().any(|path| r.has(path)) {
        return Err(Error::Invalid("magnetic energy table has no element labels".into()));
    }
    check_count("the magnetic energies", values.len(), labels.len(), false)?;
    check_count("the magnetic energy densities", densities.len(), labels.len(), false)?;
    let result = MagnetostaticResult {
        formulation: head.formulation,
        step: head.step,
        nodes,
        potential,
        b,
        elements: read_elements(r)?,
        energies: labels.into_iter().zip(values).zip(densities).map(|((label, energy), density)| ElementEnergy { label, energy, density }).collect(),
        bodies: read_bodies(r, head.formulation)?,
        stats: head.stats,
        warnings: r.strings("warnings")?,
    };
    check(&result)?;
    Ok(result)
}

fn write_elements<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, elements: &[ElementB]) -> Result<()> {
    write_element_table(store, w, elements, |e| e.label, |e| e.kind, |e| e.points.as_slice(), point_values)
}

fn read_elements<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ElementB>> {
    read_element_table(r, |label, kind, points| ElementB { label, kind, points }, point_of)
}

/// The record of one field point: xyz, then the flux density.
fn point_values(p: &PointB) -> [f64; 6] {
    let [x, y, z] = p.xyz;
    let [bx, by, bz] = p.b;
    [x, y, z, bx, by, bz]
}

fn point_of(v: [f64; 6]) -> PointB {
    let [x, y, z, bx, by, bz] = v;
    PointB { xyz: [x, y, z], b: [bx, by, bz] }
}

fn write_bodies<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, result: &MagnetostaticResult) -> Result<()> {
    let bodies = &result.bodies;
    if bodies.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = bodies.iter().map(|b| b.name.clone()).collect();
    w.strings(store, "tables/bodies/name", &names)?;
    let mut force = Vec::new();
    let mut torque = Vec::new();
    for b in bodies {
        match b.load {
            MagneticBodyForce::Planar { force: f, torque: t } => {
                force.extend(f);
                torque.push(t);
            }
            MagneticBodyForce::Axisymmetric { axial_force } => force.push(axial_force),
        }
    }
    if result.formulation == MagnetostaticFormulation::AxisymmetricAphi {
        return w.column_f64(store, "bodies", "axial_force", 1, &force);
    }
    w.column_f64(store, "bodies", "force", 2, &force)?;
    w.column_f64(store, "bodies", "torque", 1, &torque)
}

fn read_bodies<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, formulation: MagnetostaticFormulation) -> Result<Vec<BodyForce>> {
    let names = r.strings("tables/bodies/name")?;
    if formulation == MagnetostaticFormulation::AxisymmetricAphi {
        let force = r.column_f64("bodies", "axial_force", 1)?;
        check_count("the axial forces", force.len(), names.len(), false)?;
        return Ok(names
            .into_iter()
            .zip(force)
            .map(|(name, axial_force)| BodyForce { name, load: MagneticBodyForce::Axisymmetric { axial_force } })
            .collect());
    }
    let force = records::<2>(&r.column_f64("bodies", "force", 2)?)?;
    check_count("the body forces", force.len(), names.len(), false)?;
    let torque = r.column_f64("bodies", "torque", 1)?;
    check_count("the body torques", torque.len(), names.len(), false)?;
    Ok(names
        .into_iter()
        .zip(force)
        .zip(torque)
        .map(|((name, force), torque)| BodyForce { name, load: MagneticBodyForce::Planar { force, torque } })
        .collect())
}

/// A magnetostatic result is checked for what reading it relies on: ascending nodes and a potential and field per node.
pub fn check(m: &MagnetostaticResult) -> Result<()> {
    if !ascending(&m.nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    if let Some(total) = m.magnetic_energy()
        && (!total.is_finite()
            || m.energies.iter().any(|e| e.energy < 0.0 || e.density < 0.0 || !e.density.is_finite())
            || m.energies.windows(2).any(|w| matches!(w, [a, b] if a.label >= b.label))
            || m.energies.iter().map(|e| e.label).ne(m.elements.iter().map(|e| e.label)))
    {
        return Err(Error::Invalid("invalid magnetic energy values or element labels".into()));
    }
    for body in &m.bodies {
        let formulation = match body.load {
            MagneticBodyForce::Planar { .. } => MagnetostaticFormulation::PlanarAz,
            MagneticBodyForce::Axisymmetric { .. } => MagnetostaticFormulation::AxisymmetricAphi,
        };
        if formulation != m.formulation {
            return Err(Error::Invalid("body force does not match the magnetic formulation".into()));
        }
    }
    check_count("the magnetic potential", m.potential.len(), m.nodes.len(), false)?;
    check_count("the magnetic field", m.b.len(), m.nodes.len(), false)
}
