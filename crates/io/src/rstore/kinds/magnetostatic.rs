//! The `magnetostatic` kind: a magnetic vector potential and flux density over the step's nodes, the element field
//! points, and the body forces.
//!
//! The fields `potential` and `b` are over the nodes. The table `elements` holds each element's field points (xyz then
//! the flux density). The table `bodies` holds each body's name, force and torque.

use fieldcraft_fem::magnetostatic::PointB;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::magnetostatic::{BodyForce, ElementB, MagnetostaticResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{ascending, check_count, flat, head_value, read_element_table, read_head, records, write_element_table};
use crate::rstore::{Encoding, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::{Error, Result};

pub const KIND: &str = "magnetostatic";
pub const SCHEMA: u32 = 1;

/// The head: the step's name and the stats.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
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
    w.strings(store, "warnings", &r.warnings)?;
    write_bodies(store, w, &r.bodies)?;
    let head = Head { step: r.step.clone(), stats: r.stats.clone() };
    Ok((head_value(&head, "the magnetostatic head")?, Vec::new()))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<MagnetostaticResult> {
    let head: Head = read_head(r, "the magnetostatic head")?;
    let nodes = r.labels("nodes")?;
    let n = nodes.len();
    let potential = r.field_f64("potential", "nodes", 1)?;
    check_count("the magnetic potential", potential.len(), n, false)?;
    let b = records::<3>(&r.field_f64("b", "nodes", 3)?)?;
    check_count("the magnetic field", b.len(), n, false)?;
    Ok(MagnetostaticResult {
        step: head.step,
        nodes,
        potential,
        b,
        elements: read_elements(r)?,
        bodies: read_bodies(r)?,
        stats: head.stats,
        warnings: r.strings("warnings")?,
    })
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

fn write_bodies<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, bodies: &[BodyForce]) -> Result<()> {
    if bodies.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = bodies.iter().map(|b| b.name.clone()).collect();
    w.strings(store, "tables/bodies/name", &names)?;
    let force: Vec<f64> = bodies.iter().flat_map(|b| b.force).collect();
    w.column_f64(store, "bodies", "force", 2, &force)?;
    let torque: Vec<f64> = bodies.iter().map(|b| b.torque).collect();
    w.column_f64(store, "bodies", "torque", 1, &torque)
}

fn read_bodies<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<BodyForce>> {
    let names = r.strings("tables/bodies/name")?;
    let force = records::<2>(&r.column_f64("bodies", "force", 2)?)?;
    check_count("the body forces", force.len(), names.len(), false)?;
    let torque = r.column_f64("bodies", "torque", 1)?;
    check_count("the body torques", torque.len(), names.len(), false)?;
    Ok(names.into_iter().zip(force).zip(torque).map(|((name, force), torque)| BodyForce { name, force, torque }).collect())
}

/// A magnetostatic result is checked for what reading it relies on: ascending nodes and a potential and field per node.
pub fn check(m: &MagnetostaticResult) -> Result<()> {
    if !ascending(&m.nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    check_count("the magnetic potential", m.potential.len(), m.nodes.len(), false)?;
    check_count("the magnetic field", m.b.len(), m.nodes.len(), false)
}
