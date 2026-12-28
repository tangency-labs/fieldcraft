//! A finite-volume step's cell fields as the results display shows them: averaged at the model's nodes, picked by
//! frame, and probed at points.

use fieldcraft_fv::result::{FvFrame, FvResult};
use fieldcraft_model::Model;
use serde_json::{Value, json};

use crate::results::{Field, Pick, magnitude};
use crate::{EngineError, Result};

/// The frame `pick` asks for: the last by default.
pub fn pick_frame(r: &FvResult, pick: Pick) -> Result<(usize, &FvFrame)> {
    let last = r.frames.len().checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{}` has no field frames", r.step)))?;
    let k = pick.frame.unwrap_or(last);
    let frame = r.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has frames 0 to {last}; there is no frame {k}", r.step)))?;
    Ok((k, frame))
}

/// A field per cell (SI) of one frame; None for a field this kind of result does not have.
fn cell_values(frame: &FvFrame, field: Field) -> Option<Vec<f64>> {
    let velocity = |f: fn([f64; 3]) -> f64| frame.velocity.iter().map(|v| f(v.map(f64::from))).collect();
    Some(match field {
        Field::Velocity => velocity(magnitude),
        Field::VelocityX => velocity(|v| v[0]),
        Field::VelocityY => velocity(|v| v[1]),
        Field::VelocityZ => velocity(|v| v[2]),
        Field::Pressure => frame.pressure.iter().map(|p| f64::from(*p)).collect(),
        Field::Vorticity => frame.vorticity.iter().map(|w| f64::from(*w)).collect(),
        _ => return None,
    })
}

/// The nodes of the result's wall layer (the cells next to a wall face), sorted: a contour's automatic range leaves them
/// out, as the wall's shear dwarfs the flow away from it.
pub fn wall_nodes(model: &Model, r: &FvResult) -> Vec<u32> {
    let mut nodes: Vec<u32> = r.wall_cells.iter().filter_map(|&e| model.element(e)).flat_map(|e| e.nodes.iter().copied()).collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// A field at every node of the result (`r.nodes` order): the mean over the cells around the node.
pub fn node_values(model: &Model, r: &FvResult, field: Field, pick: Pick) -> Result<Vec<f64>> {
    let (_, frame) = pick_frame(r, pick)?;
    let cells = cell_values(frame, field).ok_or_else(|| EngineError::Params(format!("{} is not available for step `{}`", field.label(), r.step)))?;
    Ok(cell_to_node(model, &r.cells, &r.nodes, &cells))
}

/// Cell values (in `cells` order) averaged at `nodes` over the cells around them; a node no cell reaches gets NaN.
pub fn cell_to_node(model: &Model, cells: &[u32], nodes: &[u32], values: &[f64]) -> Vec<f64> {
    average_at_nodes(model, cells, nodes, values.iter().map(|v| [*v])).into_iter().map(|[v]| v).collect()
}

/// [`cell_to_node`] for N components at once, one pass over the cells.
pub fn average_at_nodes<const N: usize>(model: &Model, cells: &[u32], nodes: &[u32], values: impl Iterator<Item = [f64; N]>) -> Vec<[f64; N]> {
    let mut sum = vec![[0.0; N]; nodes.len()];
    let mut count = vec![0u32; nodes.len()];
    for (label, v) in cells.iter().zip(values) {
        let Some(e) = model.element(*label) else { continue };
        for n in &e.nodes {
            let Ok(i) = nodes.binary_search(n) else { continue };
            if let (Some(s), Some(c)) = (sum.get_mut(i), count.get_mut(i)) {
                s.iter_mut().zip(v).for_each(|(s, v)| *s += v);
                *c += 1;
            }
        }
    }
    sum.into_iter().zip(count).map(|(s, c)| if c == 0 { [f64::NAN; N] } else { s.map(|s| s / f64::from(c)) }).collect()
}

/// The centre of a cell: the mean of its nodes (not its volume centroid).
fn centre(model: &Model, label: u32) -> Option<[f64; 3]> {
    let e = model.element(label)?;
    let mut sum = [0.0; 3];
    for n in &e.nodes {
        let x = model.node(*n)?.xyz;
        sum.iter_mut().zip(x).for_each(|(s, v)| *s += v);
    }
    let k = e.nodes.len();
    (k > 0).then(|| sum.map(|s| s / k as f64))
}

/// The cell nearest each of `at` (lowest label on a tie), by the mean of its nodes, with its fields in the frame `pick`
/// asks for (SI): `{step, frame, time, points: [{at, cell, xyz, distance, velocity, speed, pressure, vorticity}]}`.
pub fn probe(model: &Model, r: &FvResult, at: &[[f64; 3]], pick: Pick) -> Result<Value> {
    let (k, frame) = pick_frame(r, pick)?;
    let centres: Vec<(usize, [f64; 3])> = r.cells.iter().enumerate().filter_map(|(i, l)| Some((i, centre(model, *l)?))).collect();
    let points = at
        .iter()
        .map(|p| {
            let (i, xyz) = centres
                .iter()
                .copied()
                .min_by(|a, b| distance(a.1, *p).total_cmp(&distance(b.1, *p)))
                .ok_or_else(|| EngineError::Params(format!("step `{}` has no cells to probe", r.step)))?;
            let velocity =
                frame.velocity.get(i).map(|v| v.map(f64::from)).ok_or_else(|| EngineError::Params("the frame is shorter than the cells".into()))?;
            let at = |v: &[f32]| v.get(i).map(|x| f64::from(*x));
            Ok(json!({"at": p, "cell": r.cells.get(i), "xyz": xyz, "distance": distance(xyz, *p), "velocity": velocity,
                "speed": magnitude(velocity), "pressure": at(&frame.pressure), "vorticity": at(&frame.vorticity)}))
        })
        .collect::<Result<Vec<Value>>>()?;
    Ok(json!({"step": r.step, "frame": k, "time": frame.time, "points": points}))
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (fieldcraft_model::powi(a[0] - b[0], 2) + fieldcraft_model::powi(a[1] - b[1], 2) + fieldcraft_model::powi(a[2] - b[2], 2)).sqrt()
}
