//! Test meshes for the unit tests: boxes from the block mesher, patch k on block face k (hex8 face
//! order: 0 z = 0, 1 z = max, 2 y = 0, 3 x = max, 4 y = max, 5 x = 0).

use fieldcraft_mesh::block::{Block, BlockMesh, block};
use fieldcraft_model::ElementKind;

use crate::Limits;
use crate::mesh::{Mesh, Periodic};
use crate::vec3::V3;

pub(crate) const PATCH_OF_FACE: [u16; 6] = [0, 1, 2, 3, 4, 5];

/// The box [0, size] with `divisions` cells along x, y and z.
pub(crate) fn box_block(kind: ElementKind, size: V3, divisions: [usize; 3]) -> Block {
    let [sx, sy, sz] = size;
    Block {
        kind,
        corners: [[0.0, 0.0, 0.0], [sx, 0.0, 0.0], [sx, sy, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz], [sx, 0.0, sz], [sx, sy, sz], [0.0, sy, sz]],
        divisions,
        bias: [1.0; 3],
        curves: Vec::new(),
    }
}

pub(crate) fn mesh_of(b: &Block, periodic: &[Periodic]) -> Mesh {
    let bm = block(b).expect("block");
    Mesh::from_block(&bm, b.kind, PATCH_OF_FACE, periodic, &Limits::default()).expect("mesh")
}

pub(crate) fn box_mesh(kind: ElementKind, size: V3, divisions: [usize; 3], periodic: &[Periodic]) -> Mesh {
    mesh_of(&box_block(kind, size, divisions), periodic)
}

/// Moves every point strictly inside the box [0, size] by up to `fraction` of a cell along each axis,
/// from a fixed seed.
pub(crate) fn jitter(bm: &mut BlockMesh, size: V3, divisions: [usize; 3], fraction: f64) {
    let h = [0, 1, 2].map(|k| size[k] / divisions[k] as f64);
    let mut s: u64 = 1;
    for p in bm.points.iter_mut() {
        if p.iter().zip(size).all(|(&x, len)| x > 1e-9 && x < len - 1e-9) {
            for (c, cell) in p.iter_mut().zip(h) {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                *c += (2.0 * ((s >> 11) as f64 / (1u64 << 53) as f64) - 1.0) * fraction * cell;
            }
        }
    }
}

/// The box with its interior points moved by up to `fraction` of a cell (faces not planar).
pub(crate) fn jittered_box(kind: ElementKind, size: V3, divisions: [usize; 3], fraction: f64) -> Mesh {
    let mut bm = block(&box_block(kind, size, divisions)).expect("block");
    jitter(&mut bm, size, divisions, fraction);
    Mesh::from_block(&bm, kind, PATCH_OF_FACE, &[], &Limits::default()).expect("mesh")
}
