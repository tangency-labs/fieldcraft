//! The face geometry the operators read every step, as flat arrays computed once from the mesh's faces.
//!
//! Each stored value has the bits of its expression in the [`Face`] records and the centres. Cell sums run over
//! `cell_face`, each cell's faces in face order, with `cell_sign` giving each entry's sign.

use crate::mesh::{Face, Side};
use crate::vec3::{V3, add, dot, sub};
use crate::{Error, Result};
use fieldcraft_parallel::chunks_mut;

/// The neighbour of a boundary face.
pub const NO_CELL: u32 = u32::MAX;

/// Faces per fixed parallel block (results do not depend on the thread count).
pub(crate) const FACES_PER_TASK: usize = 4096;
/// Cells per fixed parallel block (results do not depend on the thread count).
pub(crate) const CELLS_PER_TASK: usize = 1024;

/// The mesh's face geometry in flat arrays. Indices are validated by [`Geometry::new`].
#[derive(Debug, Clone)]
pub struct Geometry {
    pub(crate) owner: Vec<u32>,
    /// The other cell; [`NO_CELL`] on a boundary face, the owner itself on a self-periodic face.
    pub(crate) neighbour: Vec<u32>,
    /// The boundary patch of a boundary face (0 elsewhere).
    pub(crate) patch: Vec<u16>,
    pub(crate) area: Vec<V3>,
    pub(crate) delta: Vec<V3>,
    pub(crate) lambda: Vec<f64>,
    pub(crate) coeff: Vec<f64>,
    /// x_f − x_P.
    pub(crate) to_face: Vec<V3>,
    /// x_f − (x_P + d).
    pub(crate) to_face_from_neighbour: Vec<V3>,
    /// d·d per face.
    pub(crate) dd: Vec<f64>,
    /// 1 / (d·d) per face: the least-squares weight.
    pub(crate) inv_dd: Vec<f64>,
    /// Compressed rows of each cell's faces: cell c's entries are `cell_ptr[c]..cell_ptr[c + 1]`.
    pub(crate) cell_ptr: Vec<usize>,
    pub(crate) cell_face: Vec<u32>,
    /// Per entry: +1 where the cell owns the face, −1 where it is the neighbour, 0 on a self-periodic face.
    pub(crate) cell_sign: Vec<f64>,
}

impl Geometry {
    /// Builds the arrays from the mesh's faces, centres, volumes and cell-face rows. `patches` is the
    /// number of boundary patches. Refuses an index out of range, a non-compressed row list, or a
    /// face whose d·d or a cell whose volume is not positive and finite.
    pub(crate) fn new(faces: &[Face], centres: &[V3], volumes: &[f64], cell_ptr: &[usize], cell_face: &[u32], patches: usize) -> Result<Geometry> {
        let cells = volumes.len();
        if centres.len() != cells
            || cell_ptr.len() != cells + 1
            || cell_ptr.last() != Some(&cell_face.len())
            || cell_ptr.windows(2).any(|w| w[0] > w[1])
        {
            return Err(Error::Internal("the cell-face rows do not match the mesh's cells".into()));
        }
        if let Some((c, v)) = volumes.iter().enumerate().find(|(_, v)| !(**v > 0.0 && v.is_finite())) {
            return Err(Error::Internal(format!("cell {c} has volume {v}")));
        }
        let mut g = Geometry {
            owner: Vec::with_capacity(faces.len()),
            neighbour: Vec::with_capacity(faces.len()),
            patch: Vec::with_capacity(faces.len()),
            area: Vec::with_capacity(faces.len()),
            delta: Vec::with_capacity(faces.len()),
            lambda: Vec::with_capacity(faces.len()),
            coeff: Vec::with_capacity(faces.len()),
            to_face: Vec::with_capacity(faces.len()),
            to_face_from_neighbour: Vec::with_capacity(faces.len()),
            dd: Vec::with_capacity(faces.len()),
            inv_dd: Vec::with_capacity(faces.len()),
            cell_ptr: cell_ptr.to_vec(),
            cell_face: cell_face.to_vec(),
            cell_sign: Vec::with_capacity(cell_face.len()),
        };
        for (f, face) in faces.iter().enumerate() {
            let o = face.owner as usize;
            let xo = *centres.get(o).ok_or_else(|| Error::Internal(format!("face {f} names owner {o}")))?;
            let (neighbour, patch) = match face.side {
                Side::Cell { cell, .. } if (cell as usize) < cells => (cell, 0),
                Side::Cell { cell, .. } => return Err(Error::Internal(format!("face {f} names cell {cell}"))),
                Side::Patch(p) if usize::from(p) < patches => (NO_CELL, p),
                Side::Patch(p) => return Err(Error::Internal(format!("face {f} names patch {p} of {patches}"))),
            };
            let dd = dot(face.delta, face.delta);
            if !(dd > 0.0 && dd.is_finite()) {
                return Err(Error::Internal(format!("face {f} has no delta length")));
            }
            g.owner.push(face.owner);
            g.neighbour.push(neighbour);
            g.patch.push(patch);
            g.area.push(face.area);
            g.delta.push(face.delta);
            g.lambda.push(face.lambda);
            g.coeff.push(face.coeff);
            g.to_face.push(sub(face.centre, xo));
            g.to_face_from_neighbour.push(sub(face.centre, add(xo, face.delta)));
            g.dd.push(dd);
            g.inv_dd.push(1.0 / dd);
        }
        for c in 0..cells {
            for &f in &cell_face[cell_ptr[c]..cell_ptr[c + 1]] {
                let face = faces.get(f as usize).ok_or_else(|| Error::Internal(format!("cell {c} lists face {f}")))?;
                let sign = if g.neighbour[f as usize] == face.owner {
                    0.0
                } else if face.owner as usize == c {
                    1.0
                } else if g.neighbour[f as usize] as usize == c {
                    -1.0
                } else {
                    return Err(Error::Internal(format!("face {f} does not touch cell {c}")));
                };
                g.cell_sign.push(sign);
            }
        }
        Ok(g)
    }

    /// The read-only arrays, for a device backend that uploads them (per face unless stated).
    pub fn owner(&self) -> &[u32] {
        &self.owner
    }
    /// The other cell per face, [`NO_CELL`] on a boundary face.
    pub fn neighbour(&self) -> &[u32] {
        &self.neighbour
    }
    /// The patch of a boundary face (0 elsewhere).
    pub fn patch(&self) -> &[u16] {
        &self.patch
    }
    pub fn area(&self) -> &[V3] {
        &self.area
    }
    pub fn delta(&self) -> &[V3] {
        &self.delta
    }
    pub fn lambda(&self) -> &[f64] {
        &self.lambda
    }
    pub fn coeff(&self) -> &[f64] {
        &self.coeff
    }
    /// x_f − x_P.
    pub fn to_face(&self) -> &[V3] {
        &self.to_face
    }
    /// x_f − (x_P + d).
    pub fn to_face_from_neighbour(&self) -> &[V3] {
        &self.to_face_from_neighbour
    }
    pub fn dd(&self) -> &[f64] {
        &self.dd
    }
    pub fn inv_dd(&self) -> &[f64] {
        &self.inv_dd
    }
    /// Per cell (cells + 1): where its entries of [`Geometry::cell_face`] start.
    pub fn cell_ptr(&self) -> &[usize] {
        &self.cell_ptr
    }
    pub fn cell_face(&self) -> &[u32] {
        &self.cell_face
    }
    pub fn cell_sign(&self) -> &[f64] {
        &self.cell_sign
    }
    /// The cell's face indices and their signs, in face order.
    pub fn faces_of(&self, cell: usize) -> (&[u32], &[f64]) {
        match (self.cell_ptr.get(cell), self.cell_ptr.get(cell.saturating_add(1))) {
            (Some(&start), Some(&end)) => (self.cell_face.get(start..end).unwrap_or(&[]), self.cell_sign.get(start..end).unwrap_or(&[])),
            _ => (&[], &[]),
        }
    }

    /// Whether face `face` is a boundary face.
    pub fn is_boundary(&self, face: usize) -> bool {
        self.neighbour.get(face).is_some_and(|&n| n == NO_CELL)
    }
}

/// `out[i] = term(i)` for every i, in parallel on fixed blocks of `grain`.
pub(crate) fn fill<T: Send>(out: &mut [T], grain: usize, term: impl Fn(usize) -> T + Sync + Send) {
    chunks_mut(out, grain, |k, part| {
        for (i, slot) in part.iter_mut().enumerate() {
            *slot = term(k * grain + i);
        }
    });
}

/// `out[i] = term(i, out[i])` for every i, in parallel on fixed blocks of `grain`.
pub(crate) fn map_in_place<T: Copy + Send>(out: &mut [T], grain: usize, term: impl Fn(usize, T) -> T + Sync + Send) {
    chunks_mut(out, grain, |k, part| {
        for (i, slot) in part.iter_mut().enumerate() {
            *slot = term(k * grain + i, *slot);
        }
    });
}

/// Σ sign·term(f) over cell `c`'s faces in face order; self-periodic faces (sign 0) are skipped.
pub(crate) fn cell_sum<const K: usize>(g: &Geometry, c: usize, term: impl Fn(usize) -> [f64; K]) -> [f64; K] {
    let mut sum = [0.0; K];
    let (faces, signs) = g.faces_of(c);
    for (&f, &sign) in faces.iter().zip(signs) {
        if sign == 0.0 {
            continue;
        }
        let v = term(f as usize);
        for (s, &x) in sum.iter_mut().zip(v.iter()) {
            *s += sign * x;
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{Mesh, Periodic};
    use crate::testing::{jittered_box, mesh_of};
    use crate::vec3::dot;
    use fieldcraft_mesh::block::Block;
    use fieldcraft_model::ElementKind;

    /// Each stored per-face and per-cell value equals its face arithmetic bit for bit on a jittered wedge mesh.
    #[test]
    fn stored_differences_are_the_face_arithmetic() {
        let m: Mesh = jittered_box(ElementKind::Wedge6, [6.0, 5.0, 4.0], [6, 5, 4], 0.2);
        let g = m.geometry();
        for (f, face) in m.faces().iter().enumerate() {
            let xo = m.centres()[face.owner as usize];
            assert!(g.to_face[f] == sub(face.centre, xo), "face {f}");
            assert!(g.to_face_from_neighbour[f] == sub(face.centre, add(xo, face.delta)), "face {f}");
            assert!(g.dd[f] == dot(face.delta, face.delta), "face {f}");
            assert!(g.inv_dd[f] == 1.0 / dot(face.delta, face.delta), "face {f}");
        }
    }

    /// A one-cell-thick periodic box: a face whose two sides are one cell has sign 0, the others ±1 by owner.
    #[test]
    fn cell_signs_follow_owner_neighbour_and_self_periodic() {
        let block = Block {
            kind: ElementKind::Hex8,
            corners: [
                [0.0, 0.0, 0.0],
                [3.0, 0.0, 0.0],
                [3.0, 3.0, 0.0],
                [0.0, 3.0, 0.0],
                [0.0, 0.0, 1.0],
                [3.0, 0.0, 1.0],
                [3.0, 3.0, 1.0],
                [0.0, 3.0, 1.0],
            ],
            divisions: [3, 3, 1],
            bias: [1.0; 3],
            curves: Vec::new(),
        };
        let m = mesh_of(&block, &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }]);
        let g = m.geometry();
        let mut self_periodic = 0;
        for c in 0..m.cells() {
            let (faces, signs) = g.faces_of(c);
            for (&f, &sign) in faces.iter().zip(signs) {
                let f = f as usize;
                let want = if g.neighbour[f] == m.faces()[f].owner {
                    self_periodic += 1;
                    0.0
                } else if m.faces()[f].owner as usize == c {
                    1.0
                } else {
                    -1.0
                };
                assert!(sign == want, "cell {c} face {f}: sign {sign}, want {want}");
            }
        }
        assert!(self_periodic > 0, "the periodic box has no self-periodic face");
    }
}
