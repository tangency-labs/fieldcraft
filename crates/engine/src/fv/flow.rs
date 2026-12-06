//! Streamlines of a finite-volume step: the model's hex8 and wedge6 cells as a render mesh, the cell velocity averaged
//! at the nodes, and seeds on the inflow faces when none are given ([`fieldcraft_render::flow_mesh`]).

use fieldcraft_fv::Limits;
use fieldcraft_fv::mesh::Side;
use fieldcraft_fv::result::{FvFrame, FvResult};
use fieldcraft_model::{ElementKind, Model};
use fieldcraft_render::Aabb3;
use fieldcraft_render::flow::Streamline;
use fieldcraft_render::flow_mesh::{Cell, FlowMesh, Shape};

use super::case::{FvCase, PatchKind, case};
use super::fields::average_at_nodes;
use crate::{EngineError, Result};

/// The render mesh of a finite-volume result's cells, its points in the result's node order.
pub fn mesh(model: &Model, r: &FvResult) -> Result<FlowMesh> {
    let points = r
        .nodes
        .iter()
        .map(|n| model.node(*n).map(|x| x.xyz).ok_or_else(|| EngineError::Params(format!("node {n} of step `{}` is missing", r.step))))
        .collect::<Result<Vec<_>>>()?;
    let cells = r
        .cells
        .iter()
        .map(|label| {
            let e = model.element(*label).ok_or_else(|| EngineError::Params(format!("element {label} of step `{}` is missing", r.step)))?;
            let shape = match e.kind {
                ElementKind::Hex8 => Shape::Hex8,
                ElementKind::Wedge6 => Shape::Wedge6,
                other => {
                    return Err(EngineError::Params(format!(
                        "streamlines are traced through hex8 and wedge6 cells; element {label} is {}",
                        other.name()
                    )));
                }
            };
            let mut nodes = [0u32; 8];
            for (slot, n) in nodes.iter_mut().zip(&e.nodes) {
                let i = r.nodes.binary_search(n).map_err(|_| EngineError::Params(format!("node {n} of step `{}` is missing", r.step)))?;
                *slot = u32::try_from(i).map_err(|_| EngineError::Params("the result has more nodes than an index holds".into()))?;
            }
            Ok(Cell { shape, nodes })
        })
        .collect::<Result<Vec<_>>>()?;
    FlowMesh::new(points, cells).map_err(|e| EngineError::Params(format!("step `{}`: {e}", r.step)))
}

/// The velocity of a frame averaged at the result's nodes, in the order of [`mesh`]'s points.
pub fn velocity(model: &Model, r: &FvResult, frame: &FvFrame) -> Vec<[f64; 3]> {
    average_at_nodes(model, &r.cells, &r.nodes, frame.velocity.iter().map(|v| v.map(f64::from)))
}

/// The box of the result's nodes.
pub fn bounds(model: &Model, r: &FvResult) -> Aabb3 {
    let mut b = Aabb3::EMPTY;
    for n in &r.nodes {
        if let Some(x) = model.node(*n) {
            b.add(fieldcraft_render::Vec3::from(x.xyz));
        }
    }
    b
}

/// Up to `count` seeds on the inflow faces of the case, evenly along them across the flow: the faces' centres are
/// sorted along the axis of their largest spread, and the seed of bin `i` sits half a cell inside the face at the
/// middle of that bin's share of the sorted faces. Refused when the case has no inflow face.
pub fn inflow_seeds(c: &FvCase, count: usize) -> Result<Vec<[f64; 3]>> {
    let centres = c.mesh.centres();
    let mut inflow: Vec<(usize, [f64; 3])> = Vec::new();
    for face in c.mesh.faces() {
        let on_inflow = matches!(face.side, Side::Patch(p) if c.patches.get(usize::from(p)).is_some_and(|q| q.kind == PatchKind::Inflow));
        if !on_inflow {
            continue;
        }
        let owner = face.owner as usize;
        let Some(o) = centres.get(owner) else { continue };
        let seed = [0, 1, 2].map(|a| o[a] + 0.5 * face.delta[a]);
        inflow.push((owner, seed));
    }
    if inflow.is_empty() {
        return Err(EngineError::Params("the step has no inflow face to start streamlines from: give `seeds` or `line`".into()));
    }
    let spread = |a: usize| {
        let (lo, hi) = inflow.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| (lo.min(f.1[a]), hi.max(f.1[a])));
        hi - lo
    };
    let across = (1..3).fold(0, |best, a| if spread(a) > spread(best) { a } else { best });
    inflow.sort_by(|a, b| a.1[across].total_cmp(&b.1[across]).then(a.0.cmp(&b.0)));
    let n = count.min(inflow.len());
    let len = inflow.len();
    Ok((0..n)
        .filter_map(|i| {
            let k = ((2 * i + 1) * len) / (2 * n);
            inflow.get(k).map(|f| f.1)
        })
        .collect())
}

/// Streamlines of frame `frame` of step `r`, from `given` seeds or else `count` inflow seeds, at most `max_steps`
/// steps each. The case is rebuilt from the model only for the inflow faces the default seeds start on.
pub fn trace(
    model: &Model,
    r: &FvResult,
    frame: &FvFrame,
    given: Option<&[[f64; 3]]>,
    count: usize,
    max_steps: usize,
) -> Result<(usize, Vec<Streamline>)> {
    let seeds = match given {
        Some(points) => points.to_vec(),
        None => inflow_seeds(&case(model, &r.step, &Limits::default())?, count)?,
    };
    let grid = mesh(model, r)?;
    let velocity = velocity(model, r, frame);
    let lines = grid.streamlines(&velocity, &seeds, r.normal, max_steps).map_err(|e| EngineError::Params(format!("step `{}`: {e}", r.step)))?;
    Ok((seeds.len(), lines))
}
