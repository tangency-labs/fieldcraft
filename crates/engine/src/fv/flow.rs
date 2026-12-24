//! Streamlines and slices of a finite-volume step. Streamlines: the model's hex8 and wedge6 cells as a render mesh, the
//! cell velocity averaged at the nodes, and seeds on the inflow faces when none are given
//! ([`fieldcraft_render::flow_mesh`]). A slice cuts the same cells on a plane ([`fieldcraft_render::section`]): each
//! corner of the cut lies on an edge between two nodes, so a field averaged at the nodes is linear along it.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fv::Limits;
use fieldcraft_fv::mesh::Side;
use fieldcraft_fv::result::{FvFrame, FvResult};
use fieldcraft_model::{ElementKind, Model};
use fieldcraft_render::flow::Streamline;
use fieldcraft_render::flow_mesh::{Cell, FlowMesh, Shape};
use fieldcraft_render::section::{CapPoint, CapTri, Plane, element_caps};
use fieldcraft_render::{Aabb3, Vec3};

use super::case::{FvCase, PatchKind, case};
use super::fields::average_at_nodes;
use crate::flow::Axis;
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
            b.add(Vec3::from(x.xyz));
        }
    }
    b
}

/// The cells of a result cut on a plane: triangles whose corners lie on the edges between nodes.
#[derive(Clone, Debug, PartialEq)]
pub struct Cut {
    pub plane: Plane,
    pub caps: Vec<CapTri>,
}

impl Cut {
    /// Whether any of it has an area: a plane that touches a cell at an edge or a corner cuts nothing.
    pub fn shows(&self) -> bool {
        self.caps.iter().any(|t| {
            let [a, b, c] = t.positions();
            (b - a).cross(c - a).len() > 0.0
        })
    }
}

/// The cells of `r` cut on `plane`, without the `hidden` ones. Cells that only touch the plane with a face show it: those
/// the plane's normal points into, and those behind it where no cell in front shares the face (the far end of the box, a
/// step in it).
pub fn cut(model: &Model, r: &FvResult, plane: Plane, hidden: &BTreeSet<u32>) -> Cut {
    let on = |plane: &Plane, done: &BTreeSet<u32>| {
        let cells = r.cells.iter().filter(|c| !hidden.contains(c) && !done.contains(c)).filter_map(|&label| Some((label, model.element(label)?)));
        element_caps(cells, &|n| model.node(n).map(|x| Vec3::from(x.xyz)), plane)
    };
    let mut caps = on(&plane, &BTreeSet::new());
    let done: BTreeSet<u32> = caps.iter().map(|t| t.element).collect();
    // What the plane cut is done; the rest lies on one side, so from the plane's other side it gives touching faces alone.
    let behind = on(&Plane { normal: plane.normal * -1.0, ..plane }, &done);
    if caps.is_empty() {
        return Cut { plane: Plane { normal: plane.normal * -1.0, ..plane }, caps: behind };
    }
    // The nodes on the plane, per cell: a face two cells share has the same.
    let touching = |caps: &[CapTri]| {
        let mut at: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        for t in caps {
            at.entry(t.element).or_default().extend(t.p.iter().filter(|p| p.t == 0.0).map(|p| p.a));
        }
        at
    };
    let shown: BTreeSet<BTreeSet<u32>> = touching(&caps).into_values().filter(|n| n.len() >= 3).collect();
    let faces = touching(&behind);
    caps.extend(behind.into_iter().filter(|t| faces.get(&t.element).is_some_and(|n| n.len() >= 3 && !shown.contains(n))));
    Cut { plane, caps }
}

/// The axis a 3D step's first slice is normal to: the horizontal one across its mean flow (Z is up), so the slice holds
/// the flow and the vertical, as a lattice step's does.
pub fn across(frame: &FvFrame) -> Axis {
    let mut mean = [0.0f64; 3];
    for v in &frame.velocity {
        mean.iter_mut().zip(v).for_each(|(m, v)| *m += f64::from(*v));
    }
    let [x, y, z] = mean.map(f64::abs);
    if y > x && y > z { Axis::X } else { Axis::Y }
}

/// A cut as a mesh of its own, for the exports: a tri3 model whose node `k + 1` is `points[k]`. Corners two triangles
/// share are one node, and a triangle the plane only grazes (two corners at one node) is left out.
pub struct CutMesh {
    pub model: Model,
    pub points: Vec<CapPoint>,
}

/// The mesh of `cut`.
pub fn cut_mesh(cut: &Cut) -> Result<CutMesh> {
    let mut labels: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    let mut out = CutMesh { model: Model::default(), points: Vec::new() };
    let mut next = 1u32;
    for t in &cut.caps {
        let mut corners = Vec::with_capacity(3);
        for p in &t.p {
            // At its first node, the point is the same on every edge from there.
            let key = if p.t == 0.0 { (p.a, p.a) } else { (p.a, p.b) };
            let label = match labels.get(&key) {
                Some(l) => *l,
                None => {
                    let l = u32::try_from(out.points.len() + 1)
                        .map_err(|_| EngineError::Params("the slice has more points than a label holds".into()))?;
                    out.model.set_node(l, [p.p.x, p.p.y, p.p.z])?;
                    out.points.push(*p);
                    labels.insert(key, l);
                    l
                }
            };
            corners.push(label);
        }
        if let [a, b, c] = corners[..]
            && a != b
            && b != c
            && c != a
        {
            out.model.set_element(next, ElementKind::Tri3, corners)?;
            next = next.checked_add(1).ok_or_else(|| EngineError::Params("the slice has more triangles than a label holds".into()))?;
        }
    }
    if next == 1 {
        return Err(EngineError::Params("the slice cuts no cells".into()));
    }
    Ok(out)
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
