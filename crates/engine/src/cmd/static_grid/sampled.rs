//! The sampled surface of a grid solve as the results display draws it ([`GridResult`]): its
//! triangles with their points' labels, the points as nodes and the outlines as feature lines.
//! The solve and the refinement of the surface are [`fieldcraft_fcm_step::sampled`].
//!
//! [`GridResult`]: crate::results::GridResult

use fieldcraft_fcm_step::sampled::{Sampled, side, sides};
use fieldcraft_model::ElementKind;
use fieldcraft_render::{DisplayEdge, DisplayMesh, DisplayNode, DisplayTri, Vec3};

use crate::results::GRID_LABELS;
use crate::{EngineError, Result};

fn at(points: &[[f64; 3]], i: u32) -> Vec3 {
    Vec3::from(points.get(i as usize).copied().unwrap_or([0.0; 3]))
}

/// The label of point `i` of a sampled surface.
fn label(i: usize) -> Result<u32> {
    u32::try_from(i)
        .ok()
        .and_then(|i| GRID_LABELS.checked_add(i))
        .ok_or_else(|| EngineError::Params("the sampled surface has too many points".into()))
}

/// The sampled surface as the results display draws it: its triangles with their points'
/// labels, every point as a node, and as feature lines the sides between two faces and the
/// sides of one triangle only.
pub(super) fn display<T>(sampled: &Sampled<T>) -> Result<DisplayMesh> {
    // Every label fits once the largest does.
    label(sampled.points.len().max(sampled.triangles.len()))?;
    let labelled = |i: u32| GRID_LABELS + i;
    let mut out = DisplayMesh::default();
    for (i, p) in (0u32..).zip(&sampled.points) {
        out.nodes.push(DisplayNode { label: labelled(i), p: Vec3::from(*p) });
        out.bounds.add(Vec3::from(*p));
    }
    // Every side with the face of a triangle that has it, sorted: a side's run has one entry
    // a triangle, and its faces differ when its first and last do.
    let mut faced: Vec<((u32, u32), u32)> = Vec::with_capacity(3 * sampled.triangles.len());
    for ((t, face), element) in sampled.triangles.iter().zip(&sampled.tri_face).zip(0u32..) {
        let p = t.map(|i| at(&sampled.points, i));
        let normal = (p[1] - p[0]).cross(p[2] - p[0]).normalized().unwrap_or(Vec3::Z);
        out.tris.push(DisplayTri { p, nodes: t.map(labelled), normal, kind: ElementKind::Tri3, element: labelled(element), face: 1, wire: false });
        faced.extend(sides(*t).map(|(a, b)| (side(a, b), *face)));
    }
    faced.sort_unstable();
    for run in faced.chunk_by(|x, y| x.0 == y.0) {
        let (Some(((a, b), first)), Some((_, last))) = (run.first(), run.last()) else { continue };
        if run.len() == 1 || first != last {
            let nodes = [labelled(*a), labelled(*b)];
            out.edges.push(DisplayEdge {
                p: [at(&sampled.points, *a), at(&sampled.points, *b)],
                nodes,
                corners: nodes,
                feature: true,
                wire: false,
                shared: false,
                outline: true,
            });
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
