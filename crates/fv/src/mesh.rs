//! Face-based topology of a mesh of hex8 and wedge6 cells: the face list with owner, neighbour or
//! patch, areas and centres, cell volumes and centroids, periodic pairs merged into single faces,
//! and the per-face geometry the operators share.
//!
//! The geometry is the cell-centred finite-volume convention (Ferziger, Perić & Street 2020,
//! §9.6–9.7): a face's area vector is the sum of the vector areas of its triangles about the
//! vertex mean, and a cell's volume is the sum of the signed volumes of the tetrahedra from its
//! vertex mean to its outward triangles.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_mesh::block::BlockMesh;
use fieldcraft_model::ElementKind;

use crate::geometry::Geometry;
use crate::vec3::{V3, add, cross, dot, norm, scale, sub};
use crate::{Error, Limits, Result};

/// A periodic face's nodes land on its partner's within this fraction of the shortest edge: both
/// sides come from the same arithmetic, so the gap is rounding, while distinct nodes are an edge apart.
pub const PERIODIC_MATCH: f64 = 1e-6; // unit-factors: a fraction of an edge length

/// The other side of a face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Side {
    /// Another cell (or the same one, through a periodic pair of a one-cell-thick mesh).
    /// `shift` carries the neighbour's centre to its image beside the owner: zero inside,
    /// the pair's translation across a periodic pair.
    Cell { cell: u32, shift: [f64; 3] },
    /// A boundary face on this patch.
    Patch(u16),
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Face {
    pub owner: u32,
    pub side: Side,
    /// Normal out of the owner, length the face's area (m²).
    pub area: [f64; 3],
    pub centre: [f64; 3],
    /// From the owner's centre to the neighbour's image, or to the face centre on a boundary.
    pub delta: [f64; 3],
    /// Linear interpolation weight of the owner: φ_f = λ φ_P + (1 − λ) φ_N. 1 on a boundary.
    pub lambda: f64,
    /// |S|² / (d·S): the coefficient of the two-point pressure difference along d.
    pub coeff: f64,
}

impl Face {
    /// The cell across the face from `cell`: the neighbour or the owner (itself across a
    /// self-periodic face), None on a boundary or when `cell` is on neither side.
    pub fn other(&self, cell: usize) -> Option<usize> {
        match self.side {
            Side::Cell { cell: n, .. } if self.owner as usize == cell => Some(n as usize),
            Side::Cell { cell: n, .. } if n as usize == cell => Some(self.owner as usize),
            _ => None,
        }
    }

    /// The neighbour cell, None on a boundary.
    pub fn neighbour(&self) -> Option<usize> {
        match self.side {
            Side::Cell { cell, .. } => Some(cell as usize),
            Side::Patch(_) => None,
        }
    }

    /// Whether both sides are one cell (a periodic pair of a one-cell-thick mesh).
    pub fn is_self_periodic(&self) -> bool {
        self.neighbour() == Some(self.owner as usize)
    }
}

/// Two boundary patches that are one periodic pair: patch `b`'s faces are patch `a`'s moved by `shift`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Periodic {
    pub a: u16,
    pub b: u16,
    pub shift: [f64; 3],
}

#[derive(Debug, Clone)]
pub struct Mesh {
    points: Vec<[f64; 3]>,
    centres: Vec<[f64; 3]>,
    volumes: Vec<f64>,
    faces: Vec<Face>,
    /// Number of patches (one more than the largest patch number tagged).
    patches: usize,
    kinds: Vec<ElementKind>,
    /// Cell `c`'s local faces are `local_faces[local_ptr[c]..local_ptr[c + 1]]`, in `kind.faces()` order.
    local_ptr: Vec<usize>,
    /// The face index of each local face of each cell.
    local_faces: Vec<u32>,
    /// The cells with a node on a boundary face (periodic faces included), ascending: only they can need vertex
    /// neighbours. Kept cell `k`'s node ids are `nodes[node_ptr[k]..node_ptr[k + 1]]`, in element order.
    node_cells: Vec<u32>,
    node_ptr: Vec<u32>,
    nodes: Vec<u32>,
    geometry: Geometry,
}

/// The cells of the wall zone: hexahedra, and wedges where a layer grows from triangles.
const CELL_KINDS: [ElementKind; 2] = [ElementKind::Wedge6, ElementKind::Hex8];

/// One face as the cells list it: the owner's node order (outward from the owner) and the second cell.
struct RawFace {
    owner: u32,
    local: u8,
    neighbour: Option<(u32, u8)>,
    nodes: Vec<u32>,
    patch: Option<u16>,
}

fn index32(i: usize) -> Result<u32> {
    u32::try_from(i).map_err(|_| Error::Limit(format!("{i} exceeds the 32-bit index range")))
}

fn point(points: &[V3], id: u32) -> Result<V3> {
    points.get(id as usize).copied().ok_or_else(|| Error::Invalid(format!("point {id} is not in the mesh")))
}

fn gather(points: &[V3], ids: &[u32]) -> Result<Vec<V3>> {
    ids.iter().map(|&i| point(points, i)).collect()
}

fn mean(x: &[V3]) -> V3 {
    scale(x.iter().fold([0.0; 3], |acc, &p| add(acc, p)), 1.0 / x.len() as f64)
}

/// The consecutive corner pairs of a polygon, the last closing on the first.
fn ring(x: &[V3]) -> impl Iterator<Item = (V3, V3)> + '_ {
    x.iter().zip(x.iter().cycle().skip(1)).map(|(&p, &q)| (p, q))
}

/// Vector area and centroid of a polygon with corners `x` in order: the triangles (mean, x_i, x_{i+1})
/// give the area, and their centroids weighted by area the centre.
fn face_geometry(x: &[V3]) -> (V3, V3) {
    let m = mean(x);
    let mut area = [0.0; 3];
    let mut weighted = [0.0; 3];
    let mut total = 0.0;
    for (p, q) in ring(x) {
        let a = scale(cross(sub(p, m), sub(q, m)), 0.5);
        let mag = norm(a);
        area = add(area, a);
        weighted = add(weighted, scale(add(m, add(p, q)), mag / 3.0));
        total += mag;
    }
    let centre = if total > 0.0 { scale(weighted, 1.0 / total) } else { m };
    (area, centre)
}

/// The moment Σ v·(centroid) and volume Σ v of a cell from its outward triangles: each tetrahedron
/// from the vertex mean c0 to a triangle has signed volume v, positive when the triangle faces out.
fn cell_volume(kind: ElementKind, nodes: &[V3]) -> Result<(f64, V3)> {
    let c0 = mean(nodes);
    let mut volume = 0.0;
    let mut moment = [0.0; 3];
    for local in kind.faces() {
        let x: Vec<V3> = local
            .iter()
            .map(|&i| nodes.get(i).copied().ok_or_else(|| Error::Internal(format!("cell face names node {i}"))))
            .collect::<Result<_>>()?;
        let m = mean(&x);
        for (p, q) in ring(&x) {
            let v = dot(sub(m, c0), cross(sub(p, c0), sub(q, c0))) / 6.0;
            volume += v;
            moment = add(moment, scale(add(add(c0, m), add(p, q)), v * 0.25));
        }
    }
    Ok((volume, moment))
}

/// The lattice bucket of a point for a search of width `h`.
fn bucket(x: V3, h: f64) -> [i64; 3] {
    [(x[0] / h).floor() as i64, (x[1] / h).floor() as i64, (x[2] / h).floor() as i64]
}

/// The shortest edge of any element of `blocks`; the weld tolerance is a fraction of it.
fn shortest_edge(blocks: &[BlockMesh], kind: ElementKind) -> Result<f64> {
    let mut h = f64::INFINITY;
    for block in blocks {
        for element in &block.elements {
            for edge in kind.edges() {
                let (Some(&i), Some(&j)) = (edge.first(), edge.get(1)) else {
                    return Err(Error::Internal(format!("a {} edge has fewer than two corners", kind.name())));
                };
                let a = point(&block.points, *element.get(i).ok_or_else(|| Error::Invalid("element is missing a corner".into()))?)?;
                let b = point(&block.points, *element.get(j).ok_or_else(|| Error::Invalid("element is missing a corner".into()))?)?;
                let d = norm(sub(a, b));
                if !d.is_finite() {
                    return Err(Error::Invalid("a block point is not finite".into()));
                }
                h = h.min(d);
            }
        }
    }
    Ok(h)
}

/// The points of all blocks with coincident points merged, and each block's map from its own point
/// indices to merged ones. A point welds only to a point of an earlier block: the block mesher never
/// makes two equal points within one block.
fn weld(blocks: &[BlockMesh], h: f64) -> Result<(Vec<V3>, Vec<Vec<u32>>)> {
    let tol = PERIODIC_MATCH * h;
    let mut merged: Vec<(V3, usize)> = Vec::new();
    let mut buckets: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
    let mut maps = Vec::with_capacity(blocks.len());
    for (b, block) in blocks.iter().enumerate() {
        let mut map = Vec::with_capacity(block.points.len());
        for &x in &block.points {
            let key = bucket(x, h);
            let mut found: Vec<u32> = Vec::new();
            for dx in -1i64..=1 {
                for dy in -1i64..=1 {
                    for dz in -1i64..=1 {
                        let k = [key[0].saturating_add(dx), key[1].saturating_add(dy), key[2].saturating_add(dz)];
                        for &n in buckets.get(&k).into_iter().flatten() {
                            let (y, creator) =
                                merged.get(n as usize).copied().ok_or_else(|| Error::Internal(format!("merged point {n} is missing")))?;
                            if creator != b && norm(sub(y, x)) <= tol {
                                found.push(n);
                            }
                        }
                    }
                }
            }
            let id = match found.as_slice() {
                [] => {
                    let id = index32(merged.len())?;
                    merged.push((x, b));
                    buckets.entry(key).or_default().push(id);
                    id
                }
                [n] => *n,
                _ => return Err(Error::Invalid("points of the blocks are closer than the weld tolerance".into())),
            };
            map.push(id);
        }
        maps.push(map);
    }
    Ok((merged.into_iter().map(|(x, _)| x).collect(), maps))
}

/// The node of patch b that each node of patch a's faces maps to under the pair's shift, each
/// partner within `PERIODIC_MATCH` of the shortest edge `h`.
fn match_periodic_nodes(points: &[V3], raw: &[RawFace], fa: &[usize], fb: &[usize], pair: &Periodic, h: f64) -> Result<BTreeMap<u32, u32>> {
    let tol = PERIODIC_MATCH * h;
    let b_nodes: BTreeSet<u32> = fb.iter().flat_map(|&bi| raw[bi].nodes.iter().copied()).collect();
    let mut buckets: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
    for &n in &b_nodes {
        buckets.entry(bucket(point(points, n)?, h)).or_default().push(n);
    }
    let a_nodes: BTreeSet<u32> = fa.iter().flat_map(|&ai| raw[ai].nodes.iter().copied()).collect();
    let mut partner = BTreeMap::new();
    for &p in &a_nodes {
        let x = point(points, p)?;
        let q = add(x, pair.shift);
        let key = bucket(q, h);
        let mut found = BTreeSet::new();
        for dx in -1i64..=1 {
            for dy in -1i64..=1 {
                for dz in -1i64..=1 {
                    let k = [key[0].saturating_add(dx), key[1].saturating_add(dy), key[2].saturating_add(dz)];
                    for &n in buckets.get(&k).into_iter().flatten() {
                        if norm(sub(point(points, n)?, q)) <= tol {
                            found.insert(n);
                        }
                    }
                }
            }
        }
        let n = match found.len() {
            1 => found.iter().next().copied(),
            _ => None,
        };
        let Some(n) = n else {
            return Err(Error::Invalid(format!("periodic patches {} and {}: node at {x:?} has no partner", pair.a, pair.b)));
        };
        partner.insert(p, n);
    }
    Ok(partner)
}

impl Mesh {
    /// The same mesh with the two-point coefficient of face f times `factor[f]`: the matrix of a zone with absorbing layers.
    pub(crate) fn with_scaled_coefficients(&self, factor: &[f64]) -> Mesh {
        let mut mesh = self.clone();
        for ((face, coeff), k) in mesh.faces.iter_mut().zip(&mut mesh.geometry.coeff).zip(factor) {
            face.coeff *= k;
            *coeff *= k;
        }
        mesh
    }

    /// The mesh of hex8 and wedge6 cells. `connectivity` holds every cell's nodes back to back in
    /// model order; `boundary` tags each boundary face `(cell, face index into kind.faces(), patch)`.
    pub fn new(
        points: &[[f64; 3]],
        kinds: &[ElementKind],
        connectivity: &[u32],
        boundary: &[(u32, u8, u16)],
        periodic: &[Periodic],
        limits: &Limits,
    ) -> Result<Mesh> {
        if kinds.len() > limits.max_cells {
            return Err(Error::Limit(format!("a finite-volume mesh has at most {} cells; this one has {}", limits.max_cells, kinds.len())));
        }
        let cells = kinds.len();
        let mut volumes = Vec::with_capacity(cells);
        let mut centres = Vec::with_capacity(cells);
        let mut by_key: BTreeMap<Vec<u32>, usize> = BTreeMap::new();
        let mut raw: Vec<RawFace> = Vec::new();
        let mut at = 0usize;
        let mut cell_starts = Vec::with_capacity(cells + 1);
        let mut local_ptr = Vec::with_capacity(cells + 1);
        let mut local_total = 0usize;
        for (c, &kind) in kinds.iter().enumerate() {
            if !CELL_KINDS.contains(&kind) {
                return Err(Error::NotSupported(format!("finite-volume cells are hex8 and wedge6, not {}", kind.name())));
            }
            let end = at + kind.node_count();
            let ids = connectivity.get(at..end).ok_or_else(|| Error::Invalid(format!("cell {c}: its nodes are missing from the connectivity")))?;
            cell_starts.push(at);
            let nodes: Vec<V3> = ids
                .iter()
                .map(|&i| point(points, i).map_err(|_| Error::Invalid(format!("cell {c} uses point {i}, but there are {} points", points.len()))))
                .collect::<Result<_>>()?;
            if nodes.iter().any(|p| p.iter().any(|v| !v.is_finite())) {
                return Err(Error::Invalid(format!("cell {c} has a non-finite coordinate")));
            }
            let (volume, moment) = cell_volume(kind, &nodes)?;
            if volume.is_nan() || volume <= 0.0 {
                return Err(Error::Invalid(format!("cell {c} has no positive volume (inverted or degenerate)")));
            }
            volumes.push(volume);
            centres.push(scale(moment, 1.0 / volume));

            let cell = index32(c)?;
            local_ptr.push(local_total);
            local_total += kind.faces().len();
            for (k, local) in kind.faces().iter().enumerate() {
                let face_nodes: Vec<u32> = local
                    .iter()
                    .map(|&i| ids.get(i).copied().ok_or_else(|| Error::Internal(format!("cell {c} face names node {i}"))))
                    .collect::<Result<_>>()?;
                let local_face = u8::try_from(k).map_err(|_| Error::Internal(format!("cell {c} has {k} faces")))?;
                let mut key = face_nodes.clone();
                key.sort_unstable();
                match by_key.get(&key).copied() {
                    None => {
                        by_key.insert(key, raw.len());
                        raw.push(RawFace { owner: cell, local: local_face, neighbour: None, nodes: face_nodes, patch: None });
                    }
                    Some(i) => {
                        let face = raw.get_mut(i).ok_or_else(|| Error::Internal(format!("face {i} is missing")))?;
                        if face.neighbour.is_some() {
                            return Err(Error::Invalid(format!("face {} of cell {c} is shared by more than two cells", k + 1)));
                        }
                        if face.owner == cell {
                            return Err(Error::Invalid(format!("face {} of cell {c} is shared with itself", k + 1)));
                        }
                        face.neighbour = Some((cell, local_face));
                    }
                }
            }
            at = end;
        }
        if at != connectivity.len() {
            return Err(Error::Invalid(format!("the connectivity holds {} nodes, but the cells take {at}", connectivity.len())));
        }
        local_ptr.push(local_total);
        cell_starts.push(at);
        let boundary_nodes: BTreeSet<u32> = raw.iter().filter(|f| f.neighbour.is_none()).flat_map(|f| f.nodes.iter().copied()).collect();
        let (mut node_cells, mut node_ptr, mut kept_nodes) = (Vec::new(), vec![0u32], Vec::new());
        for (c, span) in cell_starts.windows(2).enumerate() {
            let ids = connectivity.get(span[0]..span[1]).ok_or_else(|| Error::Internal(format!("cell {c} has no node range")))?;
            if ids.iter().any(|n| boundary_nodes.contains(n)) {
                node_cells.push(index32(c)?);
                kept_nodes.extend_from_slice(ids);
                node_ptr.push(index32(kept_nodes.len())?);
            }
        }

        // Boundary tags: each boundary face exactly once, no tag on an interior face.
        let mut boundary_face: BTreeMap<(u32, u8), usize> = BTreeMap::new();
        for (i, f) in raw.iter().enumerate() {
            if f.neighbour.is_none() {
                boundary_face.insert((f.owner, f.local), i);
            }
        }
        for &(cell, face, tag) in boundary {
            let &i = boundary_face
                .get(&(cell, face))
                .ok_or_else(|| Error::Invalid(format!("cell {cell} face {} is not a boundary face", usize::from(face) + 1)))?;
            let slot = raw.get_mut(i).ok_or_else(|| Error::Internal(format!("face {i} is missing")))?;
            if slot.patch.replace(tag).is_some() {
                return Err(Error::Invalid(format!("cell {cell} face {} is tagged twice", usize::from(face) + 1)));
            }
        }
        for &i in boundary_face.values() {
            if let Some(f) = raw.get(i).filter(|f| f.patch.is_none()) {
                return Err(Error::Invalid(format!("cell {} face {} is on the boundary but no patch is given", f.owner, usize::from(f.local) + 1)));
            }
        }
        let patches = raw.iter().filter_map(|f| f.patch).max().map_or(0, |m| usize::from(m) + 1);

        let geometry: Vec<(V3, V3)> = raw.iter().map(|f| gather(points, &f.nodes).map(|x| face_geometry(&x))).collect::<Result<_>>()?;

        // Periodic pairs: each partner face is removed and its owner's face takes the partner's cell
        // as neighbour, shifted to its image beside the owner.
        let mut by_patch: Vec<Vec<usize>> = vec![Vec::new(); patches];
        for (i, f) in raw.iter().enumerate() {
            if let (None, Some(p)) = (f.neighbour, f.patch) {
                by_patch.get_mut(usize::from(p)).ok_or_else(|| Error::Internal(format!("patch {p} is missing")))?.push(i);
            }
        }
        let mut paired = vec![false; patches];
        let mut removed = vec![false; raw.len()];
        let mut side_of: Vec<Option<Side>> = vec![None; raw.len()];
        let mut removed_from: Vec<Option<usize>> = vec![None; raw.len()];
        for pair in periodic {
            let (a, b) = (usize::from(pair.a), usize::from(pair.b));
            if a == b || a >= patches || b >= patches {
                return Err(Error::Invalid(format!("periodic patches {} and {} must be two different patches", pair.a, pair.b)));
            }
            if !pair.shift.iter().all(|v| v.is_finite()) {
                return Err(Error::Invalid(format!("periodic patches {} and {}: the shift is not finite", pair.a, pair.b)));
            }
            for p in [a, b] {
                let slot = paired.get_mut(p).ok_or_else(|| Error::Internal(format!("patch {p} is missing")))?;
                if *slot {
                    return Err(Error::Invalid(format!("patch {p} is in more than one periodic pair")));
                }
                *slot = true;
            }
            let fa = by_patch.get(a).map_or(&[][..], Vec::as_slice);
            let fb = by_patch.get(b).map_or(&[][..], Vec::as_slice);
            if fa.is_empty() || fa.len() != fb.len() {
                return Err(Error::Invalid(format!("periodic patches {} and {} have {} and {} faces", pair.a, pair.b, fa.len(), fb.len())));
            }
            let mut h = f64::INFINITY;
            for &ai in fa {
                for (p, q) in ring(&gather(points, &raw[ai].nodes)?) {
                    h = h.min(norm(sub(q, p)));
                }
            }
            if !(h.is_finite() && h > 0.0) {
                return Err(Error::Invalid(format!("periodic patches {} and {}: a face has no positive edge", pair.a, pair.b)));
            }
            let partner = match_periodic_nodes(points, &raw, fa, fb, pair, h)?;
            let mut b_faces: BTreeMap<Vec<u32>, usize> = BTreeMap::new();
            for &bi in fb {
                let mut key = raw[bi].nodes.clone();
                key.sort_unstable();
                if b_faces.insert(key, bi).is_some() {
                    return Err(Error::Invalid(format!("periodic patch {} has two faces on the same nodes", pair.b)));
                }
            }
            let mut matched = BTreeSet::new();
            for &ai in fa {
                let mut key: Vec<u32> = raw[ai]
                    .nodes
                    .iter()
                    .map(|n| partner.get(n).copied().ok_or_else(|| Error::Internal(format!("node {n} has no partner"))))
                    .collect::<Result<_>>()?;
                key.sort_unstable();
                let &bi = b_faces.get(&key).ok_or_else(|| {
                    Error::Invalid(format!("periodic patches {} and {}: the face of cell {} has no partner face", pair.a, pair.b, raw[ai].owner))
                })?;
                if !matched.insert(bi) {
                    return Err(Error::Invalid(format!("periodic patches {} and {}: a partner face is matched twice", pair.a, pair.b)));
                }
                removed[bi] = true;
                removed_from[bi] = Some(ai);
                side_of[ai] = Some(Side::Cell { cell: raw[bi].owner, shift: scale(pair.shift, -1.0) });
            }
        }

        // Interior faces in the owners' order, then the boundary faces in theirs.
        let mut faces: Vec<Face> = Vec::with_capacity(raw.len());
        let mut raw_to_face: Vec<Option<u32>> = vec![None; raw.len()];
        for want_interior in [true, false] {
            for (i, f) in raw.iter().enumerate() {
                if removed[i] || f.neighbour.is_some() != want_interior {
                    continue;
                }
                raw_to_face[i] = Some(index32(faces.len())?);
                let side = match f.neighbour {
                    Some((cell, _)) => Side::Cell { cell, shift: [0.0; 3] },
                    None => match side_of[i] {
                        Some(s) => s,
                        None => Side::Patch(f.patch.ok_or_else(|| Error::Internal(format!("boundary face {i} has no patch")))?),
                    },
                };
                let (area, centre) = geometry[i];
                faces.push(Face { owner: f.owner, side, area, centre, delta: [0.0; 3], lambda: 0.0, coeff: 0.0 });
            }
        }
        for (index, face) in faces.iter_mut().enumerate() {
            let (delta, lambda, coeff) = face_coefficients(face, &centres, index)?;
            face.delta = delta;
            face.lambda = lambda;
            face.coeff = coeff;
        }

        // A removed partner face is the face its surviving partner became, seen from its own owner.
        let mut local_slots: Vec<Option<u32>> = vec![None; local_total];
        for (i, f) in raw.iter().enumerate() {
            let face = raw_to_face[i]
                .or_else(|| removed_from[i].and_then(|a| raw_to_face[a]))
                .ok_or_else(|| Error::Internal(format!("raw face {i} has no face")))?;
            set_local_slot(&local_ptr, &mut local_slots, f.owner, f.local, face)?;
            if let Some((cell, local)) = f.neighbour {
                set_local_slot(&local_ptr, &mut local_slots, cell, local, face)?;
            }
        }
        let local_faces: Vec<u32> =
            local_slots.into_iter().map(|s| s.ok_or_else(|| Error::Internal("a cell's local face has no face".into()))).collect::<Result<_>>()?;

        let (cell_face_ptr, cell_face_idx) = cell_faces(cells, &faces)?;
        let geometry = Geometry::new(&faces, &centres, &volumes, &cell_face_ptr, &cell_face_idx, patches)?;
        Ok(Mesh {
            points: points.to_vec(),
            centres,
            volumes,
            faces,
            patches,
            kinds: kinds.to_vec(),
            local_ptr,
            local_faces,
            node_cells,
            node_ptr,
            nodes: kept_nodes,
            geometry,
        })
    }

    /// The mesh of a structured block: its elements of `kind`, each block face tagged with `patch_of`
    /// (block faces in hex8 order).
    pub fn from_block(block: &BlockMesh, kind: ElementKind, patch_of: [u16; 6], periodic: &[Periodic], limits: &Limits) -> Result<Mesh> {
        if block.elements.len() > limits.max_cells {
            return Err(Error::Limit(format!("a finite-volume mesh has at most {} cells; this one has {}", limits.max_cells, block.elements.len())));
        }
        let kinds = vec![kind; block.elements.len()];
        let connectivity: Vec<u32> = block.elements.iter().flatten().copied().collect();
        let boundary = block
            .faces
            .iter()
            .map(|&(element, face, block_face)| {
                let tag = patch_of
                    .get(usize::from(block_face))
                    .copied()
                    .ok_or_else(|| Error::Invalid(format!("block face {block_face} is not one of 0 to 5")))?;
                let local = face.checked_sub(1).ok_or_else(|| Error::Invalid("element face numbers start at 1".into()))?;
                Ok((element, local, tag))
            })
            .collect::<Result<Vec<_>>>()?;
        Mesh::new(&block.points, &kinds, &connectivity, &boundary, periodic, limits)
    }

    /// The mesh of several structured blocks of one `kind`: points of different blocks that coincide
    /// (within `PERIODIC_MATCH` of the shortest element edge) are one point, so blocks meeting face to face
    /// share their faces. `patch_of[b][k]` tags block b's face k (hex8 face order); a shared block face
    /// carries no boundary face, so its tag is never read.
    pub fn from_blocks(blocks: &[BlockMesh], kind: ElementKind, patch_of: &[[u16; 6]], periodic: &[Periodic], limits: &Limits) -> Result<Mesh> {
        if blocks.is_empty() || blocks.len() != patch_of.len() {
            return Err(Error::Invalid(format!(
                "{} blocks need one patch list each, and at least one block; got {} patch lists",
                blocks.len(),
                patch_of.len()
            )));
        }
        let per_cell = kind.node_count();
        let total = blocks.iter().fold(0usize, |n, b| n.saturating_add(b.elements.len()));
        if total > limits.max_cells {
            return Err(Error::Limit(format!("a finite-volume mesh has at most {} cells; this one has {total}", limits.max_cells)));
        }
        let h = shortest_edge(blocks, kind)?;
        if !(h > 0.0 && h.is_finite()) {
            return Err(Error::Invalid("the blocks have no element edge of positive length".into()));
        }
        let (points, maps) = weld(blocks, h)?;

        let mut kinds = Vec::with_capacity(total);
        let mut connectivity: Vec<u32> = Vec::with_capacity(total.saturating_mul(per_cell));
        let mut first_cell = Vec::with_capacity(blocks.len());
        for (b, (block, map)) in blocks.iter().zip(&maps).enumerate() {
            first_cell.push(kinds.len());
            for element in &block.elements {
                if element.len() != per_cell {
                    return Err(Error::Invalid(format!("block {b}: an element has {} nodes, a {} has {per_cell}", element.len(), kind.name())));
                }
                for &p in element {
                    let id = map
                        .get(p as usize)
                        .copied()
                        .ok_or_else(|| Error::Invalid(format!("block {b}: element node {p} is not one of its points")))?;
                    connectivity.push(id);
                }
                kinds.push(kind);
            }
        }

        // A block face is interior when a second block carries the same element face; both entries
        // are dropped, so only faces that end on one block remain boundary faces.
        let mut tagged: Vec<(Vec<u32>, u32, u8, u16)> = Vec::new();
        for (b, block) in blocks.iter().enumerate() {
            let tags = patch_of.get(b).ok_or_else(|| Error::Internal(format!("block {b} has no patch list")))?;
            let base = first_cell.get(b).copied().ok_or_else(|| Error::Internal(format!("block {b} has no first cell")))?;
            for &(element, face, block_face) in &block.faces {
                let element = element as usize;
                if element >= block.elements.len() {
                    return Err(Error::Invalid(format!("block {b}: face of element {element}, which it does not have")));
                }
                let local = face.checked_sub(1).ok_or_else(|| Error::Invalid("element face numbers start at 1".into()))?;
                let local_nodes =
                    kind.faces().get(usize::from(local)).ok_or_else(|| Error::Invalid(format!("face {face} is not a face of a {}", kind.name())))?;
                let first = (base + element) * per_cell;
                let mut key = Vec::with_capacity(local_nodes.len());
                for &i in local_nodes.iter() {
                    key.push(connectivity.get(first + i).copied().ok_or_else(|| Error::Internal("face node outside the connectivity".into()))?);
                }
                key.sort_unstable();
                let tag = tags
                    .get(usize::from(block_face))
                    .copied()
                    .ok_or_else(|| Error::Invalid(format!("block face {block_face} is not one of 0 to 5")))?;
                tagged.push((key, index32(base + element)?, local, tag));
            }
        }
        let mut uses: BTreeMap<&[u32], usize> = BTreeMap::new();
        for (key, ..) in &tagged {
            *uses.entry(key.as_slice()).or_insert(0) += 1;
        }
        let mut boundary = Vec::with_capacity(tagged.len());
        for (key, cell, local, tag) in &tagged {
            match uses.get(key.as_slice()).copied() {
                Some(1) => boundary.push((*cell, *local, *tag)),
                Some(2) => {}
                _ => return Err(Error::Invalid("a block face is shared by more than two blocks".into())),
            }
        }
        Mesh::new(&points, &kinds, &connectivity, &boundary, periodic, limits)
    }

    pub fn points(&self) -> &[[f64; 3]] {
        &self.points
    }

    /// Cell centroids.
    pub fn centres(&self) -> &[[f64; 3]] {
        &self.centres
    }

    pub fn volumes(&self) -> &[f64] {
        &self.volumes
    }

    pub fn faces(&self) -> &[Face] {
        &self.faces
    }

    /// Number of patches (one more than the largest patch number tagged).
    pub fn patches(&self) -> usize {
        self.patches
    }

    /// The face geometry in flat arrays, computed once when the mesh is built.
    pub fn geometry(&self) -> &Geometry {
        &self.geometry
    }

    pub fn cells(&self) -> usize {
        self.volumes.len()
    }

    /// The cells with a node on a boundary face, each with its node ids in element order (a periodic partner's
    /// nodes are other ids). Every other cell is absent: a vertex neighbour of a boundary-touching cell touches the
    /// boundary at the shared node.
    pub fn boundary_node_cells(&self) -> impl Iterator<Item = (usize, &[u32])> {
        self.node_cells.iter().zip(self.node_ptr.windows(2)).filter_map(|(&c, span)| {
            let nodes = self.nodes.get(*span.first()? as usize..*span.get(1)? as usize)?;
            Some((c as usize, nodes))
        })
    }

    /// The node ids of a cell in element order; empty for a cell with no node on a boundary face.
    pub fn nodes_of(&self, cell: usize) -> &[u32] {
        let Ok(k) = u32::try_from(cell).map(|c| self.node_cells.binary_search(&c)) else { return &[] };
        match k.ok().and_then(|k| Some((self.node_ptr.get(k)?, self.node_ptr.get(k + 1)?))) {
            Some((&a, &b)) => self.nodes.get(a as usize..b as usize).unwrap_or(&[]),
            None => &[],
        }
    }

    /// The faces of a cell, in increasing face index.
    pub fn faces_of(&self, cell: usize) -> &[u32] {
        self.geometry.faces_of(cell).0
    }

    /// The face index of face `local` of `cell`, in the element kind's own face order.
    pub fn local_face(&self, cell: usize, local: usize) -> Option<usize> {
        let (&start, &end) = (self.local_ptr.get(cell)?, self.local_ptr.get(cell.checked_add(1)?)?);
        self.local_faces.get(start..end)?.get(local).map(|&f| f as usize)
    }

    /// The face across `cell` from `face`: the cell face that shares no node with it (hex8: each face;
    /// wedge6: the two triangles). None for a wedge's quad, or when `face` is not one of the cell's.
    pub fn opposite(&self, cell: usize, face: usize) -> Option<usize> {
        let (&start, &end) = (self.local_ptr.get(cell)?, self.local_ptr.get(cell.checked_add(1)?)?);
        let slots = self.local_faces.get(start..end)?;
        let k = slots.iter().position(|&f| f as usize == face)?;
        let j = opposite_local(*self.kinds.get(cell)?, k)?;
        slots.get(j).map(|&f| f as usize)
    }

    /// Whether `cell` is the owner of `face` (else its neighbour).
    pub fn owns(&self, cell: usize, face: usize) -> bool {
        self.faces.get(face).is_some_and(|f| f.owner as usize == cell)
    }

    /// Largest angle (radians) between a face's area vector and its delta, over all faces. The angle
    /// is atan2(|S × d|, S·d), exact near zero where acos of the cosine is not.
    pub fn max_non_orthogonality(&self) -> f64 {
        self.faces.iter().map(|f| libm::atan2(norm(cross(f.area, f.delta)), dot(f.area, f.delta))).fold(0.0, f64::max)
    }
}

/// Owner-side and neighbour-side coefficients of a face: the delta to the neighbour's image (or the
/// face centre), the interpolation weight λ and the two-point flux coefficient |S|²/(d·S).
fn face_coefficients(face: &Face, centres: &[V3], index: usize) -> Result<(V3, f64, f64)> {
    let owner = centres.get(face.owner as usize).copied().ok_or_else(|| Error::Internal(format!("face {index} names owner {}", face.owner)))?;
    let target = match face.side {
        Side::Cell { cell, shift } => {
            let c = centres.get(cell as usize).copied().ok_or_else(|| Error::Internal(format!("face {index} names cell {cell}")))?;
            add(c, shift)
        }
        Side::Patch(_) => face.centre,
    };
    let delta = sub(target, owner);
    let ds = dot(delta, face.area);
    if ds.is_nan() || ds <= 0.0 {
        return Err(Error::Invalid(format!(
            "face {index} of cell {}: the vector from the owner to the neighbour's image or the face is not out of the cell",
            face.owner
        )));
    }
    let lambda = match face.side {
        Side::Cell { .. } => dot(sub(target, face.centre), face.area) / ds,
        Side::Patch(_) => 1.0,
    };
    let coeff = dot(face.area, face.area) / ds;
    if !lambda.is_finite() || !coeff.is_finite() {
        return Err(Error::Invalid(format!("face {index} of cell {}: its interpolation weight is not finite", face.owner)));
    }
    Ok((delta, lambda, coeff))
}

/// The local face of `kind` that shares no node with local face `k`, when exactly one does.
fn opposite_local(kind: ElementKind, k: usize) -> Option<usize> {
    let faces = kind.faces();
    let mine = faces.get(k)?;
    let mut found = None;
    for (j, other) in faces.iter().enumerate() {
        if j == k || other.iter().any(|n| mine.contains(n)) {
            continue;
        }
        if found.is_some() {
            return None;
        }
        found = Some(j);
    }
    found
}

/// Records `face` as local face `local` of `cell`; each slot is set once.
fn set_local_slot(local_ptr: &[usize], local_slots: &mut [Option<u32>], cell: u32, local: u8, face: u32) -> Result<()> {
    let base = *local_ptr.get(cell as usize).ok_or_else(|| Error::Internal(format!("cell {cell} has no local faces")))?;
    let slot = local_slots.get_mut(base + usize::from(local)).ok_or_else(|| Error::Internal(format!("cell {cell} local face {local} is missing")))?;
    if slot.replace(face).is_some() {
        return Err(Error::Internal(format!("cell {cell} local face {local} is set twice")));
    }
    Ok(())
}

/// Compressed rows of each cell's faces in increasing index; a face whose two sides are one cell is listed once.
fn cell_faces(cells: usize, faces: &[Face]) -> Result<(Vec<usize>, Vec<u32>)> {
    let neighbour = |f: &Face| match f.side {
        Side::Cell { cell, .. } if cell != f.owner => Some(cell),
        _ => None,
    };
    let mut ptr = vec![0usize; cells + 1];
    for f in faces {
        for c in std::iter::once(f.owner).chain(neighbour(f)) {
            let slot = ptr.get_mut(c as usize + 1).ok_or_else(|| Error::Internal(format!("cell {c} is out of range")))?;
            *slot += 1;
        }
    }
    for c in 1..ptr.len() {
        ptr[c] += ptr[c - 1];
    }
    let mut next = ptr.clone();
    let mut idx = vec![0u32; ptr.last().copied().unwrap_or(0)];
    for (f, face) in faces.iter().enumerate() {
        let f = index32(f)?;
        for c in std::iter::once(face.owner).chain(neighbour(face)) {
            let slot = next.get_mut(c as usize).ok_or_else(|| Error::Internal(format!("cell {c} is out of range")))?;
            *idx.get_mut(*slot).ok_or_else(|| Error::Internal("a cell's face slot is missing".into()))? = f;
            *slot += 1;
        }
    }
    Ok((ptr, idx))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{PATCH_OF_FACE, box_block, box_mesh, jitter};
    use fieldcraft_mesh::block::{self, Block, Curve};
    use std::f64::consts::PI;

    type Inputs = (Vec<V3>, Vec<ElementKind>, Vec<u32>, Vec<(u32, u8, u16)>);

    fn mesh_of(b: &Block, periodic: &[Periodic]) -> Result<Mesh> {
        let bm = block::block(b).expect("block");
        Mesh::from_block(&bm, b.kind, PATCH_OF_FACE, periodic, &Limits::default())
    }

    /// The flat inputs of `Mesh::new` for a block, each boundary face tagged with its block face.
    fn inputs(b: &Block) -> Inputs {
        let bm = block::block(b).expect("block");
        let kinds = vec![b.kind; bm.elements.len()];
        let connectivity = bm.elements.iter().flatten().copied().collect();
        let boundary = bm.faces.iter().map(|&(e, f, bf)| (e, f - 1, PATCH_OF_FACE[usize::from(bf)])).collect();
        (bm.points, kinds, connectivity, boundary)
    }

    fn build(points: &[V3], kinds: &[ElementKind], conn: &[u32], boundary: &[(u32, u8, u16)], periodic: &[Periodic]) -> Result<Mesh> {
        Mesh::new(points, kinds, conn, boundary, periodic, &Limits::default())
    }

    /// Σ ± S over each cell's faces vanishes: the owner's outward area, the neighbour's inward.
    fn assert_closed(m: &Mesh, tol: f64) {
        let mut sum = vec![[0.0f64; 3]; m.cells()];
        for f in m.faces() {
            let o = f.owner as usize;
            sum[o] = add(sum[o], f.area);
            if let Side::Cell { cell, .. } = f.side {
                let n = cell as usize;
                sum[n] = sub(sum[n], f.area);
            }
        }
        for s in &sum {
            for c in s {
                assert!(c.abs() < tol, "cell does not close: {s:?}");
            }
        }
    }

    #[test]
    fn unit_cube_hex_volumes_sum_and_faces_close() {
        let m = mesh_of(&box_block(ElementKind::Hex8, [2.0, 1.5, 1.0], [4, 3, 2]), &[]).expect("mesh");
        let total: f64 = m.volumes().iter().sum();
        assert!((total - 3.0).abs() <= 1e-14 * 3.0);
        assert_eq!(m.faces().len(), 98);
        assert_eq!(m.patches(), 6);
        assert_closed(&m, 1e-14);
        for (c, centre) in m.centres().iter().enumerate() {
            let (i, j, k) = (c % 4, (c / 4) % 3, c / 12);
            let want = [0.25 + 0.5 * i as f64, 0.25 + 0.5 * j as f64, 0.25 + 0.5 * k as f64];
            for d in 0..3 {
                assert!((centre[d] - want[d]).abs() <= 1e-14, "cell {c} centre {centre:?}");
            }
        }
    }

    #[test]
    fn wedge_block_volumes() {
        let m = mesh_of(&box_block(ElementKind::Wedge6, [2.0, 1.5, 1.0], [4, 3, 2]), &[]).expect("mesh");
        let total: f64 = m.volumes().iter().sum();
        assert!((total - 3.0).abs() <= 1e-14 * 3.0);
        assert_closed(&m, 1e-14);
    }

    #[test]
    fn distorted_hex_closes_and_volume_is_exact() {
        let b = box_block(ElementKind::Hex8, [2.0, 1.5, 1.0], [4, 3, 2]);
        let mut bm = block::block(&b).expect("block");
        // Cells of 0.5: a fifth of a cell is 0.1.
        jitter(&mut bm, [2.0, 1.5, 1.0], [4, 3, 2], 0.2);
        let m = Mesh::from_block(&bm, ElementKind::Hex8, PATCH_OF_FACE, &[], &Limits::default()).expect("mesh");
        let total: f64 = m.volumes().iter().sum();
        assert!((total - 3.0).abs() <= 1e-13 * 3.0);
        assert_closed(&m, 1e-13);
    }

    /// Periodic x (patch 5 to 3) and z (0 to 1) merge their partner faces: 98 less 6 and 12.
    #[test]
    fn periodic_pairs_merge() {
        let b = box_block(ElementKind::Hex8, [2.0, 1.5, 1.0], [4, 3, 2]);
        let periodic = [Periodic { a: 5, b: 3, shift: [2.0, 0.0, 0.0] }, Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }];
        let m = mesh_of(&b, &periodic).expect("mesh");
        assert_eq!(m.faces().len(), 80);
        for f in m.faces() {
            if let Side::Patch(p) = f.side {
                assert!(![0, 1, 3, 5].contains(&p), "face on a merged patch {p}");
            }
            if let Side::Cell { .. } = f.side {
                assert!((dot(f.delta, f.delta).sqrt() - 0.5).abs() <= 1e-14, "delta {:?}", f.delta);
            }
        }
    }

    /// A one-cell-thick periodic mesh: each z face's neighbour is its own cell, one period away.
    #[test]
    fn one_cell_thick_periodic_is_its_own_neighbour() {
        let b = box_block(ElementKind::Hex8, [3.0, 3.0, 1.0], [3, 3, 1]);
        let m = mesh_of(&b, &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }]).expect("mesh");
        assert_eq!(m.faces().len(), 33);
        let z_faces: Vec<&Face> = m.faces().iter().filter(|f| f.area[0].abs() < 1e-12 && f.area[1].abs() < 1e-12).collect();
        assert_eq!(z_faces.len(), 9);
        for f in z_faces {
            assert_eq!(f.side, Side::Cell { cell: f.owner, shift: [0.0, 0.0, -1.0] });
            for d in 0..3 {
                assert!((f.delta[d] - [0.0, 0.0, -1.0][d]).abs() <= 1e-14, "delta {:?}", f.delta);
            }
            assert!((f.lambda - 0.5).abs() <= 1e-14);
        }
    }

    /// The opposite of a hex face is the face it shares no node with; a wedge's triangles oppose each other and its quads have none.
    #[test]
    fn opposite_faces_of_hex_and_wedge() {
        let hex = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [2, 2, 2], &[]);
        let mut local: Vec<u32> = (0..6).map(|k| hex.local_face(0, k).expect("six faces") as u32).collect();
        local.sort_unstable();
        assert_eq!(local, hex.faces_of(0));
        assert_eq!((hex.local_face(0, 6), hex.local_face(hex.cells(), 0)), (None, None));
        for &f in hex.faces_of(0) {
            let f = f as usize;
            let g = hex.opposite(0, f).expect("a hex face has an opposite");
            assert_ne!(f, g);
            assert_eq!(hex.opposite(0, g), Some(f));
            let (s1, s2) = (hex.faces()[f].area, hex.faces()[g].area);
            assert!(norm(cross(s1, s2)) < 1e-12, "faces {f} and {g} are not parallel");
        }
        let wedge = box_mesh(ElementKind::Wedge6, [1.0, 1.0, 1.0], [1, 1, 1], &[]);
        let is_triangle = |f: usize| wedge.faces()[f].area[0].abs() < 1e-12 && wedge.faces()[f].area[1].abs() < 1e-12;
        for &f in wedge.faces_of(0) {
            let f = f as usize;
            if is_triangle(f) {
                let g = wedge.opposite(0, f).expect("a triangle has an opposite");
                assert!(g != f && is_triangle(g));
            } else {
                assert_eq!(wedge.opposite(0, f), None);
            }
        }
        let thin = box_mesh(ElementKind::Hex8, [3.0, 3.0, 1.0], [3, 3, 1], &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }]);
        let z = thin.faces_of(0).iter().map(|&f| f as usize).find(|&f| thin.faces()[f].area[2].abs() > 1e-12).expect("a z face");
        assert_eq!(thin.opposite(0, z), Some(z));
        assert_eq!(thin.opposite(0, thin.faces().len()), None);
    }

    /// A quarter annulus with arc edges: the volume converges at second order in the angular divisions.
    #[test]
    fn annulus_block_volume() {
        let z = 0.1;
        let annulus = |divisions: [usize; 3]| Block {
            kind: ElementKind::Hex8,
            corners: [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, z], [2.0, 0.0, z], [0.0, 2.0, z], [0.0, 1.0, z]],
            divisions,
            bias: [1.0; 3],
            curves: vec![
                ([1, 2], Curve::Arc { center: [0.0; 3] }),
                ([0, 3], Curve::Arc { center: [0.0; 3] }),
                ([5, 6], Curve::Arc { center: [0.0, 0.0, z] }),
                ([4, 7], Curve::Arc { center: [0.0, 0.0, z] }),
            ],
        };
        let exact = PI * 3.0 / 4.0 * z;
        let error = |d: [usize; 3]| {
            let m = mesh_of(&annulus(d), &[]).expect("mesh");
            (m.volumes().iter().sum::<f64>() - exact).abs()
        };
        let coarse = error([8, 16, 1]);
        let fine = error([8, 32, 1]);
        assert!(coarse < exact * 1e-2, "coarse error {coarse}");
        let ratio = coarse / fine;
        assert!(ratio > 3.5 && ratio < 4.5, "error ratio {ratio}");
    }

    /// Each rejected input returns an error (the control input is accepted).
    #[test]
    fn refuses_bad_input() {
        let b = box_block(ElementKind::Hex8, [2.0, 1.5, 1.0], [4, 3, 2]);
        let (points, kinds, conn, boundary) = inputs(&b);
        assert!(build(&points, &kinds, &conn, &boundary, &[]).is_ok());

        let mut untagged = boundary.clone();
        untagged.pop();
        assert!(build(&points, &kinds, &conn, &untagged, &[]).is_err());

        // Cell 0's top face is shared with cell 4: a tag there is not a boundary tag.
        let mut interior = boundary.clone();
        interior.push((0, 1, 0));
        assert!(build(&points, &kinds, &conn, &interior, &[]).is_err());

        assert!(build(&points, &[ElementKind::Tet10], &[0; 10], &[], &[]).is_err());
        assert!(build(&points, &[ElementKind::Tet4], &[0, 1, 2, 3], &[], &[]).is_err());

        let mut bad_index = conn.clone();
        bad_index[0] = points.len() as u32;
        assert!(build(&points, &kinds, &bad_index, &boundary, &[]).is_err());

        let mut nan = points.clone();
        nan[conn[0] as usize][0] = f64::NAN;
        assert!(build(&nan, &kinds, &conn, &boundary, &[]).is_err());

        let mismatched = [Periodic { a: 5, b: 3, shift: [2.5, 0.0, 0.0] }];
        assert!(build(&points, &kinds, &conn, &boundary, &mismatched).is_err());
    }

    #[test]
    fn non_orthogonality_of_a_box_is_zero() {
        let m = mesh_of(&box_block(ElementKind::Hex8, [2.0, 1.5, 1.0], [4, 3, 2]), &[]).expect("mesh");
        assert!(m.max_non_orthogonality() < 1e-12);
    }

    fn unit_box(x0: f64) -> Block {
        let mut b = box_block(ElementKind::Hex8, [1.0; 3], [3; 3]);
        b.corners = b.corners.map(|c| [c[0] + x0, c[1], c[2]]);
        b
    }

    fn weld(blocks: &[Block]) -> Result<Mesh> {
        let meshes: Vec<BlockMesh> = blocks.iter().map(|b| block::block(b).expect("block")).collect();
        let patch_of = vec![PATCH_OF_FACE; blocks.len()];
        Mesh::from_blocks(&meshes, ElementKind::Hex8, &patch_of, &[], &Limits::default())
    }

    /// The boundary faces whose centre lies on the plane `x[axis] = value`.
    fn boundary_on_plane(m: &Mesh, axis: usize, value: f64) -> usize {
        m.faces().iter().filter(|f| matches!(f.side, Side::Patch(_)) && (f.centre[axis] - value).abs() < 1e-12).count()
    }

    /// Two unit boxes meeting at x = 1 weld into one 54-cell mesh whose shared faces are interior.
    #[test]
    fn two_boxes_side_by_side_are_one_mesh() {
        let m = weld(&[unit_box(0.0), unit_box(1.0)]).expect("mesh");
        assert_eq!(m.cells(), 54);
        let volume: f64 = m.volumes().iter().sum();
        assert!((volume - 2.0).abs() < 1e-14, "volume {volume}");
        let boundary = m.faces().iter().filter(|f| matches!(f.side, Side::Patch(_))).count();
        assert_eq!(boundary, 90);
        for (axis, value, want) in [(0, 0.0, 9), (0, 2.0, 9), (1, 0.0, 18), (1, 1.0, 18), (2, 0.0, 18), (2, 1.0, 18), (0, 1.0, 0)] {
            assert_eq!(boundary_on_plane(&m, axis, value), want, "boundary faces on axis {axis} = {value}");
        }
    }

    /// Four quarter blocks of a ring weld into one 128-cell annulus: the radial cuts are interior, leaving
    /// 32 inner-arc, 32 outer-arc and 256 end-plane faces.
    #[test]
    fn four_quarters_make_an_annulus() {
        let z = 0.1;
        let quarter = |k: u32| {
            let (s, c) = (PI / 2.0 * f64::from(k)).sin_cos();
            let rot = |p: V3| [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]];
            let corners =
                [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, z], [2.0, 0.0, z], [0.0, 2.0, z], [0.0, 1.0, z]];
            Block {
                kind: ElementKind::Hex8,
                corners: corners.map(rot),
                divisions: [4, 8, 1],
                bias: [1.0; 3],
                curves: vec![
                    ([1, 2], Curve::Arc { center: [0.0; 3] }),
                    ([0, 3], Curve::Arc { center: [0.0; 3] }),
                    ([5, 6], Curve::Arc { center: [0.0, 0.0, z] }),
                    ([4, 7], Curve::Arc { center: [0.0, 0.0, z] }),
                ],
            }
        };
        let blocks: Vec<Block> = (0..4).map(quarter).collect();
        let m = weld(&blocks).expect("mesh");
        assert_eq!(m.cells(), 128);
        let exact = 0.3 * PI;
        let volume: f64 = m.volumes().iter().sum();
        assert!((volume - exact).abs() < 0.01 * exact, "volume {volume}");
        let boundary: Vec<&Face> = m.faces().iter().filter(|f| matches!(f.side, Side::Patch(_))).collect();
        assert_eq!(boundary.len(), 320);
        for f in boundary {
            let [x, y, w] = f.centre;
            let r = x.hypot(y);
            let on_arc = (r - 1.0).abs() < 0.02 || (r - 2.0).abs() < 0.02;
            let on_end = w.abs() < 1e-12 || (w - z).abs() < 1e-12;
            assert!(on_arc || on_end, "boundary face centre {:?} is on a radial cut", f.centre);
        }
    }

    /// Blocks with a gap between them share no point, so each keeps its six faces (54 boundary faces each).
    #[test]
    fn blocks_that_do_not_touch_stay_apart() {
        let m = weld(&[unit_box(0.0), unit_box(1.5)]).expect("mesh");
        let boundary = m.faces().iter().filter(|f| matches!(f.side, Side::Patch(_))).count();
        assert_eq!(boundary, 108);
    }

    /// A patch list of the wrong length, an empty block list and a mesh over the cell limit are refused.
    #[test]
    fn from_blocks_refuses_bad_input() {
        let mesh = block::block(&unit_box(0.0)).expect("block");
        assert!(Mesh::from_blocks(&[], ElementKind::Hex8, &[], &[], &Limits::default()).is_err());
        assert!(Mesh::from_blocks(std::slice::from_ref(&mesh), ElementKind::Hex8, &[], &[], &Limits::default()).is_err());
        assert!(Mesh::from_blocks(std::slice::from_ref(&mesh), ElementKind::Hex8, &[PATCH_OF_FACE], &[], &Limits::default()).is_ok());
        let small = Limits { max_cells: 26, ..Limits::default() };
        assert!(Mesh::from_blocks(std::slice::from_ref(&mesh), ElementKind::Hex8, &[PATCH_OF_FACE], &[], &small).is_err());
    }
}
