//! Shared B-rep geometry adapter, exact block-orientation predicates, and geometric helpers
//! for automatic 3D multi-block decomposition ([`super::decompose_3d`], [`super::decompose_fillets`]).
//!
//! Block corner orientation uses Shewchuk's adaptive-precision [`orient3d`] predicate
//! (J. R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
//! Predicates*, Discrete & Computational Geometry 18(3):305–363, 1997).

use std::borrow::Cow;
use std::collections::BTreeMap;

use super::Ctx;
use super::brep::{Brep, Face, RELATIVE_EPS};
use super::geom::{Surface, TriangleTree, add, scale, unit};
use crate::predicates::{Point3, Sign, orient3d};
use crate::project::Geometry;
use crate::project::topology::{CORNERS, FACE_SIDES, corner_at};
use crate::surface::BoundarySurface;
use crate::vec3::{P, cross, dot, norm, sub};
use crate::{Error, Result};

/// Cosine tolerance for parallel and perpendicular axis checks.
pub(super) const AXIS_TOL: f64 = 1e-4;

/// Tie-breaking tolerance for canonicalizing unit-vector components.
const DIR_TIE_TOL: f64 = 1e-12; // unit-factors: dimensionless direction-component tie-breaker

/// Relative planarity tolerance matching [`super::brep`]'s `FLAT`.
const PLANE_FLAT_TOL: f64 = 1e-9; // unit-factors: relative to distance on a planar face

/// Geometry adapter exposing the B-rep's exact analytic surfaces and cached vertex-fitted planes
/// to [`crate::project`] over dense local face indices `0..brep.faces.len()`.
pub(super) struct BrepGeometry<'a> {
    brep: &'a Brep<'a>,
    tree: &'a TriangleTree<'a>,
    /// Cached verified `(point, outward_normal)` per dense face index `0..brep.faces.len()`.
    planes: Vec<Option<(P, P)>>,
    /// Per-triangle dense face index (borrowed when original tags are already dense `0..N`).
    dense_tri_face: Cow<'a, [u32]>,
    /// Remapped boundary surface with dense face tags `0..N`, built only when original tags are
    /// sparse (e.g. `u32::MAX`) so [`crate::project`] never allocates sparse tag tables.
    dense_surface: Option<BoundarySurface>,
}

impl<'a> BrepGeometry<'a> {
    pub(super) fn new(ctx: &'a Ctx<'a>) -> Result<Self> {
        let faces = &ctx.brep.faces;
        let planes: Vec<Option<(P, P)>> = faces.iter().map(|f| fit_verified_plane(ctx.brep, f)).collect();
        let already_dense = faces.iter().enumerate().all(|(i, f)| f.id as usize == i);
        let (dense_tri_face, dense_surface) = if already_dense {
            (Cow::Borrowed(ctx.brep.surface.tri_face()), None)
        } else {
            let mut remap = BTreeMap::new();
            for (i, face) in faces.iter().enumerate() {
                remap.insert(face.id, i as u32);
            }
            let surf = ctx.brep.surface.with_remapped_face_tags(|t| remap.get(&t).copied().unwrap_or(0));
            let mapped = surf.tri_face().to_vec();
            (Cow::Owned(mapped), Some(surf))
        };
        Ok(BrepGeometry { brep: ctx.brep, tree: ctx.tree, planes, dense_tri_face, dense_surface })
    }

    pub(super) fn surface(&self) -> &BoundarySurface {
        self.dense_surface.as_ref().unwrap_or(self.brep.surface)
    }

    pub(super) fn face(&self, dense_tag: u32) -> Option<&Face> {
        self.brep.faces.get(dense_tag as usize)
    }

    pub(super) fn plane(&self, dense_idx: usize) -> Option<(P, P)> {
        self.planes.get(dense_idx).copied().flatten()
    }
}

/// Fit a verified `(point, outward_normal)` for planar face `face`:
/// - When `face.snap` is a verified `Surface::Plane`, returns `face.plane` (oriented outward).
/// - When `face.snap` is `None` (omitted metadata or a mismatched claimed plane rejected by
///   `Brep::new`), fits the plane directly from the face's own triangles and verifies all
///   vertices lie on it within [`RELATIVE_EPS`] of the B-rep diagonal, matching `brep.rs`.
pub(super) fn fit_verified_plane(brep: &Brep<'_>, face: &Face) -> Option<(P, P)> {
    match face.snap {
        Some(Surface::Plane { .. }) => face.plane,
        Some(_) => None,
        None => {
            if face.triangles.is_empty() || face.vertices.is_empty() {
                return None;
            }
            let pts = brep.surface.points();
            let tris = brep.surface.triangles();
            let mut nsum = [0.0; 3];
            for &t in &face.triangles {
                let tri = *tris.get(t as usize)?;
                let a = *pts.get(tri[0] as usize)?;
                let b = *pts.get(tri[1] as usize)?;
                let c = *pts.get(tri[2] as usize)?;
                nsum = add(nsum, cross(sub(b, a), sub(c, a)));
            }
            let n = unit(nsum)?;
            let mut sum = [0.0; 3];
            for &v in &face.vertices {
                sum = add(sum, *pts.get(v as usize)?);
            }
            let pt = scale(sum, 1.0 / face.vertices.len() as f64);
            let eps = RELATIVE_EPS * brep.diagonal;
            let flat = face.vertices.iter().all(|&v| {
                pts.get(v as usize).is_some_and(|&p| {
                    let d = sub(p, pt);
                    dot(d, n).abs() <= eps.max(PLANE_FLAT_TOL * norm(d))
                })
            });
            flat.then_some((pt, n))
        }
    }
}

impl Geometry for BrepGeometry<'_> {
    fn project(&self, face_tag: u32, p: P) -> Option<P> {
        if let Some(face) = self.face(face_tag) {
            if let Some(surf) = face.snap {
                return surf.project(p);
            }
            if let Some((pt, n)) = self.plane(face_tag as usize) {
                return Some(sub(p, scale(n, dot(sub(p, pt), n))));
            }
        }
        let tri_face = self.dense_tri_face.as_ref();
        self.tree.closest(p, &|t| tri_face.get(t as usize) == Some(&face_tag)).map(|h| h.point)
    }

    fn normal(&self, face_tag: u32, p: P) -> Option<P> {
        if let Some(face) = self.face(face_tag) {
            if let Some((_, n)) = self.plane(face_tag as usize) {
                return Some(n);
            }
            if let Some(surf) = face.snap {
                return surf.normal(p);
            }
        }
        let tri_face = self.dense_tri_face.as_ref();
        self.tree.closest(p, &|t| tri_face.get(t as usize) == Some(&face_tag)).map(|h| self.tree.normal(h.triangle))
    }
}

/// Refuse meshing when any B-rep edge carries a user-specified edge seed, naming every matched
/// seed in the returned [`Error::Unsupported`] message.
pub(super) fn refuse_edge_seeds(ctx: &Ctx<'_>, method_name: &str) -> Result<()> {
    if ctx.edge_seeds.iter().any(Option::is_some) {
        let mut matched: Vec<String> = Vec::new();
        for e in 0..ctx.edge_seeds.len() {
            if let Some((seed, _)) = ctx.seed_of(e) {
                let desc = seed.describe();
                if !matched.contains(&desc) {
                    matched.push(desc);
                }
            }
        }
        let msg = if matched.is_empty() {
            format!("{method_name} does not preserve edge seeds")
        } else {
            format!("{method_name} does not preserve edge seeds: {}", matched.join(", "))
        };
        return Err(Error::Unsupported(msg));
    }
    Ok(())
}

/// Signed distance along unit `dir` from `origin` to the plane `(pt, normal)`.
///
/// Using the exact ray-plane intersection `dot(pt - origin, normal) / dot(dir, normal)` makes
/// the offset invariant to the choice of reference point `pt` on a slightly tilted plane.
pub(super) fn plane_axis_offset(origin: P, dir: P, pt: P, normal: P) -> Option<f64> {
    let denom = dot(dir, normal);
    if !denom.is_finite() || denom.abs() <= AXIS_TOL {
        return None;
    }
    let d = dot(sub(pt, origin), normal) / denom;
    d.is_finite().then_some(d)
}

/// Canonicalize a unit vector deterministically so its largest-magnitude component is positive,
/// normalizing `-0.0` to `+0.0`.
pub(super) fn canonical_dir(d: P) -> P {
    let mut best = 0;
    for k in 1..3 {
        if d[k].abs() > d[best].abs() + DIR_TIE_TOL {
            best = k;
        }
    }
    let out = if d[best] < 0.0 { scale(d, -1.0) } else { d };
    out.map(|x| if x == 0.0 { 0.0 } else { x })
}

/// Exact adaptive-precision sign of corner `k`'s right-handed Jacobian determinant in a hex block,
/// using Shewchuk's [`orient3d`] predicate directly on the original corner coordinates with a
/// parity sign flip (no coordinate reflection).
fn corner_orient_sign(c: &[Point3; 8], k: usize, bits: [usize; 3]) -> Sign {
    let mut nb = [c[0]; 3];
    for d in 0..3 {
        let mut b = bits;
        b[d] = 1 - b[d];
        nb[d] = c[corner_at(b)];
    }
    // `orient3d(c_k, nb[0], nb[1], nb[2])` has the sign of `-det(nb[0]-c_k, nb[1]-c_k, nb[2]-c_k)`,
    // while `det(e_0, e_1, e_2) = (-1)^(bits[0]+bits[1]+bits[2]) * det(nb[0]-c_k, ...)`.
    let raw = orient3d(&c[k], &nb[0], &nb[1], &nb[2]);
    let flip = (bits[0] + bits[1] + bits[2]).is_multiple_of(2);
    match (raw, flip) {
        (Sign::Zero, _) => Sign::Zero,
        (Sign::Positive, true) | (Sign::Negative, false) => Sign::Negative,
        (Sign::Negative, true) | (Sign::Positive, false) => Sign::Positive,
    }
}

/// Ensure a block's 8 vertex indices have strictly positive corner orientations (via exact
/// adaptive [`orient3d`]); reverse bottom/top winding if uniformly inverted, and reject mixed or
/// zero corner signs.
pub(super) fn orient_block(vertices: &[P], mut block: [u32; 8]) -> Result<[u32; 8]> {
    let corners = |b: &[u32; 8]| -> Result<[Point3; 8]> {
        let mut out = [Point3::new(0.0, 0.0, 0.0)?; 8];
        for (slot, &v) in out.iter_mut().zip(b) {
            let p = *vertices.get(v as usize).ok_or_else(|| Error::Failed(format!("block vertex {v} out of range")))?;
            *slot = Point3::try_from(p)?;
        }
        Ok(out)
    };
    let classify = |c: &[Point3; 8]| -> (bool, bool) {
        let mut all_pos = true;
        let mut all_neg = true;
        for (k, &bits) in CORNERS.iter().enumerate() {
            match corner_orient_sign(c, k, bits) {
                Sign::Positive => all_neg = false,
                Sign::Negative => all_pos = false,
                Sign::Zero => {
                    all_pos = false;
                    all_neg = false;
                }
            }
        }
        (all_pos, all_neg)
    };
    let (all_pos, all_neg) = classify(&corners(&block)?);
    if all_pos {
        return Ok(block);
    }
    if all_neg {
        block = [block[0], block[3], block[2], block[1], block[4], block[7], block[6], block[5]];
        if classify(&corners(&block)?).0 {
            return Ok(block);
        }
    }
    Err(Error::Failed("decomposed block is degenerate".into()))
}

/// Find the 1-based hex8 face number of `block` whose 4 vertices match `quad` (in any order).
pub(super) fn block_face_for_quad(block: &[u32; 8], quad: [u32; 4]) -> Option<u8> {
    let mut want = quad;
    want.sort_unstable();
    for (fi, &(d, s)) in FACE_SIDES.iter().enumerate() {
        let (e1, e2) = match d {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let mut got = [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[a, b]| {
            let mut bits = [0; 3];
            bits[d] = s;
            bits[e1] = a;
            bits[e2] = b;
            block[corner_at(bits)]
        });
        got.sort_unstable();
        if got == want {
            return Some(fi as u8 + 1);
        }
    }
    None
}

/// Compute the vertex centroid of B-rep face `face`.
pub(super) fn face_centroid(ctx: &Ctx<'_>, face: &Face) -> Option<P> {
    if face.vertices.is_empty() {
        return None;
    }
    let pts = ctx.brep.surface.points();
    let mut sum = [0.0; 3];
    let mut count = 0usize;
    for &v in &face.vertices {
        if let Some(&p) = pts.get(v as usize) {
            sum = add(sum, p);
            count += 1;
        }
    }
    (count > 0).then(|| scale(sum, 1.0 / count as f64))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_dir_is_sign_invariant() {
        for d in [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0], [0.6, -0.8, 0.0]] {
            let neg = [-d[0], -d[1], -d[2]];
            assert_eq!(canonical_dir(d).map(f64::to_bits), canonical_dir(neg).map(f64::to_bits));
        }
    }

    #[test]
    fn orient_block_fixes_inverted_and_rejects_degenerate() {
        let verts =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let inverted = [0, 3, 2, 1, 4, 7, 6, 5];
        let fixed = orient_block(&verts, inverted).unwrap();
        assert_eq!(fixed, [0, 1, 2, 3, 4, 5, 6, 7]);

        let flat = [[0.0, 0.0, 0.0]; 8];
        assert!(orient_block(&flat, [0, 1, 2, 3, 4, 5, 6, 7]).is_err());

        assert!(orient_block(&verts, [0, 1, 2, 3, 4, 5, 6, 99]).is_err());
    }
}
