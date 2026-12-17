//! Finish the material regions of one CDT separately, keeping their recovered interface triangles.
//! A CDT vertex ID identifies a shared node through local compaction. Only nodes on a selected
//! face are joined. Interior and exterior-boundary vertices can move independently in each region.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{SeedConstraint, seeds::MAX_SEED_COUNT};

use super::complex::face_toward;
use super::geometry::AnalyticSurface;
use super::{ON_EDGE, Order, QualityMesh, QualityOptions, bounds, quality_mesh_with_sources, raw_mesh};
use crate::cdt::TetMesh;
use crate::seeds::EdgeSeed;
use crate::surface::BoundarySurface;
use crate::{Error, Result};

/// One material region's result. Each interface face is indexed by its inward-oriented global
/// CDT vertex triple, with the corresponding local nodes in that order. The verified topology
/// stays immutable until the mesh and shared node map are consumed together.
///
/// ```compile_fail
/// use fieldcraft_mesh::tet::regions::RegionQuality;
/// fn change_verified_connectivity(region: &mut RegionQuality) {
///     region.mesh().elements.clear();
/// }
/// ```
#[derive(Debug)]
pub struct RegionQuality {
    mesh: QualityMesh,
    /// Local quality-mesh node to global CDT vertex, only for nodes on a selected interface.
    shared_nodes: BTreeMap<u32, u32>,
    faces: BTreeMap<u32, BTreeMap<[u32; 3], [u32; 3]>>,
}

impl RegionQuality {
    /// The finished mesh, with the connectivity used to certify its interfaces.
    pub fn mesh(&self) -> &QualityMesh {
        &self.mesh
    }

    /// The local-to-global CDT vertex IDs of the selected interface nodes.
    pub fn shared_nodes(&self) -> &BTreeMap<u32, u32> {
        &self.shared_nodes
    }

    /// Release the mesh and node map after the interfaces have been verified.
    pub fn into_parts(self) -> (QualityMesh, BTreeMap<u32, u32>) {
        (self.mesh, self.shared_nodes)
    }

    /// Verify the particular ordered PLC subchain selected during surface assembly.
    /// Exact seeds retain every segment. Minimum seeds may gain recovery vertices.
    pub fn verify_seed(&self, face: u32, seed: &EdgeSeed, chain: &[u32]) -> Result<usize> {
        let facets = self.faces.get(&face).ok_or_else(|| Error::Invalid(format!("missing regional interface face {face}")))?;
        if seed.constraint == SeedConstraint::Free {
            return Ok(0);
        }
        let invalid = |why: &str| Error::Invalid(format!("{} seed `{}` on interface face {face}: {why}", seed.constraint.name(), seed.name));
        if seed.count == 0 || seed.count > MAX_SEED_COUNT as usize || seed.points.len() < 2 || !seed.tolerance.is_finite() || seed.tolerance < 0.0 {
            return Err(invalid("invalid division count, polyline, or tolerance"));
        }
        let mut rim = BTreeSet::new();
        let mut coords = BTreeMap::new();
        let edge = |a: u32, b: u32| (a.min(b), a.max(b));
        for (global, local) in facets {
            for i in 0..3 {
                let v = global[i];
                let p = self.mesh.points.get(local[i] as usize).ok_or_else(|| invalid("missing rim vertex"))?;
                coords.insert(v, *p);
                let e = edge(v, global[(i + 1) % 3]);
                if !rim.insert(e) {
                    rim.remove(&e);
                }
            }
        }
        let pos = |v| coords.get(&v).copied().ok_or_else(|| invalid("an original rim vertex was lost"));
        if chain.len() < 2 {
            return Err(invalid("the prescribed rim has no connected segments"));
        }
        let (lo, hi) = bounds(&seed.points);
        let tol = 2.0 * seed.tolerance + ON_EDGE * super::measure::dist(lo, hi);
        if seed.constraint == SeedConstraint::Exact {
            let positions = crate::seeds::place(&seed.points, &seed.fractions(seed.count, false))?;
            if !chain.windows(2).all(|w| rim.contains(&edge(w[0], w[1])))
                || chain.len() != positions.len()
                || chain.iter().zip(positions).any(|(&v, p)| !pos(v).is_ok_and(|q| super::measure::dist(p, q) <= tol))
            {
                return Err(invalid("the connected rim does not match the exact division count and spacing"));
            }
            return Ok(chain.len() - 1);
        }

        let mut neighbors: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for &(u, v) in &rim {
            neighbors.entry(u).or_default().push(v);
            neighbors.entry(v).or_default().push(u);
        }
        let anchors: BTreeSet<u32> = chain.iter().copied().collect();
        let mut used = BTreeSet::new();
        let mut divisions = 0usize;
        for w in chain.windows(2) {
            let (first, last) = (w[0], w[1]);
            if rim.contains(&edge(first, last)) {
                divisions += 1;
                continue;
            }
            let (a, b) = (pos(first)?, pos(last)?);
            let d = crate::vec3::sub(b, a);
            let k = (0..3).max_by(|&i, &j| d[i].abs().total_cmp(&d[j].abs())).unwrap_or(0);
            let forward = d[k].signum();
            let trace = |mut at: u32| -> Option<(f64, Vec<u32>)> {
                let (mut prev, mut x, mut deviation) = (first, a[k], 0.0_f64);
                let mut interior = Vec::new();
                for _ in 0..neighbors.len() {
                    let p = pos(at).ok()?;
                    if forward * (p[k] - x) <= 0.0 || forward * (b[k] - p[k]) < 0.0 {
                        return None;
                    }
                    if at == last {
                        return Some((deviation, interior));
                    }
                    let distance = crate::seeds::distance_to(&[a, b], p);
                    if distance > tol || anchors.contains(&at) || used.contains(&at) {
                        return None;
                    }
                    interior.push(at);
                    deviation = deviation.max(distance);
                    let &[u, v] = neighbors.get(&at)?.as_slice() else { return None };
                    (prev, at, x) = (at, if u == prev { v } else { u }, p[k]);
                }
                None
            };
            let mut paths: Vec<_> = neighbors.get(&first).into_iter().flatten().copied().filter_map(trace).collect();
            paths.sort_by(|a, b| a.0.total_cmp(&b.0));
            let (deviation, interior) = paths.first().ok_or_else(|| invalid("a prescribed segment was lost from the rim"))?;
            if paths.get(1).is_some_and(|p| p.0 == *deviation) {
                return Err(invalid("two rim paths match a prescribed segment equally"));
            }
            divisions = divisions.saturating_add(interior.len() + 1);
            used.extend(interior.iter().copied());
        }
        if divisions < seed.count {
            return Err(invalid("the finished rim has fewer divisions than requested"));
        }
        Ok(divisions)
    }
}

/// Orient a face by its tet, starting at its smallest global ID. Rotation preserves its sign.
fn oriented(nodes: [u32; 3], mut global: impl FnMut(u32) -> Result<u32>) -> Result<([u32; 3], [u32; 3])> {
    let mut ids = [global(nodes[0])?, global(nodes[1])?, global(nodes[2])?];
    if ids[0] == ids[1] || ids[0] == ids[2] || ids[1] == ids[2] {
        return Err(Error::Invalid(format!("interface triangle has repeated CDT vertex IDs {ids:?}")));
    }
    let start = if ids[0] < ids[1] && ids[0] < ids[2] {
        0
    } else if ids[1] < ids[2] {
        1
    } else {
        2
    };
    let mut local = nodes;
    ids.rotate_left(start);
    local.rotate_left(start);
    Ok((ids, local))
}

/// Finish a region cut from a joint CDT. The input boundary references local triangles of
/// `surface`; their tags identify complete material interface faces. `point_ids` maps the
/// compact CDT nodes of this region to their global IDs in the joint tetrahedralization.
pub fn finish_region(
    surface: &BoundarySurface,
    cdt: &TetMesh,
    point_ids: &[u32],
    interface_tags: &[u32],
    analytic: Vec<Option<AnalyticSurface>>,
    options: &QualityOptions,
    quality: bool,
) -> Result<RegionQuality> {
    if options.order != Order::Linear {
        return Err(Error::Unsupported("joint material regions require Tet4 elements".into()));
    }
    if point_ids.len() != cdt.points.len() {
        return Err(Error::Invalid("the region needs one global CDT vertex ID for each point".into()));
    }
    let tags: BTreeSet<u32> = interface_tags.iter().copied().collect();
    let mut expected = BTreeSet::new();
    for b in &cdt.boundary {
        let tag = *surface
            .tri_face()
            .get(b.triangle as usize)
            .ok_or_else(|| Error::Invalid("region boundary refers to a missing input triangle".into()))?;
        if tags.contains(&tag) {
            let tet =
                cdt.tets.get(b.tet as usize).filter(|_| b.opposite < 4).ok_or_else(|| Error::Invalid("invalid interface tetrahedron face".into()))?;
            let nodes = face_toward(*tet, usize::from(b.opposite));
            let (ids, _) =
                oriented(nodes, |v| point_ids.get(v as usize).copied().ok_or_else(|| Error::Invalid("invalid CDT interface vertex".into())))?;
            if !expected.insert((tag, ids)) {
                return Err(Error::Invalid(format!("duplicate interface triangle {ids:?} on face {tag}")));
            }
        }
    }
    let (mesh, source) = if quality {
        let mut options = options.clone();
        options.frozen_faces.extend(&tags);
        options.frozen_faces.sort_unstable();
        options.frozen_faces.dedup();
        let (mesh, source) = quality_mesh_with_sources(surface, cdt, analytic, None, &options)?;
        (mesh, Some(source))
    } else {
        (raw_mesh(surface, cdt)?, None)
    };
    let mut faces: BTreeMap<u32, BTreeMap<_, _>> = BTreeMap::new();
    let mut shared_nodes = BTreeMap::new();
    for b in &mesh.boundary {
        if !tags.contains(&b.face) {
            continue;
        }
        let tet: [u32; 4] = mesh
            .elements
            .get(b.tet as usize)
            .and_then(|t| t.as_slice().try_into().ok())
            .filter(|_| b.opposite < 4)
            .ok_or_else(|| Error::Failed("invalid Tet4 face in the regional mesh".into()))?;
        let (ids, local) = oriented(face_toward(tet, usize::from(b.opposite)), |v| {
            let old = match &source {
                Some(map) => *map.get(v as usize).ok_or_else(|| Error::Failed("missing source for a compacted interface vertex".into()))?,
                None => v,
            };
            let id = point_ids.get(old as usize).copied().ok_or_else(|| Error::Failed(format!("new vertex on frozen interface face {}", b.face)))?;
            let xyz = mesh.points.get(v as usize).ok_or_else(|| Error::Failed("missing output interface vertex".into()))?;
            if !cdt.points.get(old as usize).is_some_and(|p| p.map(f64::to_bits) == xyz.map(f64::to_bits)) {
                return Err(Error::Failed(format!("CDT vertex {id} moved on frozen interface face {}", b.face)));
            }
            shared_nodes.insert(v, id);
            Ok(id)
        })?;
        if !expected.remove(&(b.face, ids)) {
            return Err(Error::Failed(format!("unexpected triangle {ids:?} on frozen interface face {}", b.face)));
        }
        faces.entry(b.face).or_default().insert(ids, local);
    }
    if let Some((tag, ids)) = expected.first() {
        return Err(Error::Failed(format!("missing triangle {ids:?} on frozen interface face {tag}")));
    }
    if let Some(tag) = tags.iter().find(|f| !faces.contains_key(f)) {
        return Err(Error::Failed(format!("interface face {tag} has no tetrahedron faces")));
    }
    if shared_nodes.values().collect::<BTreeSet<_>>().len() != shared_nodes.len() {
        return Err(Error::Invalid("multiple local interface nodes claim the same global CDT vertex".into()));
    }
    Ok(RegionQuality { mesh, shared_nodes, faces })
}

/// Check the two sides before joining their nodes. Each triangle must occur exactly once on
/// each of the named faces with opposite orientation and bit-identical vertex coordinates.
/// Returns the number of shared triangles.
pub fn verify_interface(a: &RegionQuality, a_tag: u32, b: &RegionQuality, b_tag: u32) -> Result<usize> {
    let left = a.faces.get(&a_tag).ok_or_else(|| Error::Invalid(format!("missing regional interface face {a_tag}")))?;
    let right = b.faces.get(&b_tag).ok_or_else(|| Error::Invalid(format!("missing regional interface face {b_tag}")))?;
    if left.len() != right.len() {
        return Err(Error::Failed(format!("interface faces {a_tag} and {b_tag} have {} and {} triangles", left.len(), right.len())));
    }
    for (&[i, j, k], &local) in left {
        let &[x, z, y] = right
            .get(&[i, k, j])
            .ok_or_else(|| Error::Failed(format!("triangle [{i}, {j}, {k}] on face {a_tag} has no oppositely oriented mate on face {b_tag}")))?;
        for (u, v) in local.into_iter().zip([x, y, z]) {
            let p = a.mesh.points.get(u as usize).ok_or_else(|| Error::Failed("missing interface node on the first region".into()))?;
            let q = b.mesh.points.get(v as usize).ok_or_else(|| Error::Failed("missing interface node on the second region".into()))?;
            if p.map(f64::to_bits) != q.map(f64::to_bits) {
                return Err(Error::Failed(format!("triangle [{i}, {j}, {k}] on interface faces {a_tag} and {b_tag} has mismatched coordinates")));
            }
        }
    }
    Ok(left.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cdt::BoundaryFace;
    use crate::surface::SurfaceOptions;

    // Two square pyramids with a 1:2 biased division of one base edge. Their local point orders
    // differ, and their shared nodes are identified by global CDT IDs.
    fn pyramid(height: f64, other_diagonal: bool, quality: bool, size: f64) -> RegionQuality {
        let mut points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.5, height], [1.0 / 3.0, 0.0, 0.0]];
        let mut ids = vec![10, 11, 12, 13, if height > 0.0 { 14 } else { 15 }, 16];
        let mut tets = if other_diagonal { vec![[0, 5, 3, 4], [5, 1, 3, 4], [1, 2, 3, 4]] } else { vec![[0, 5, 2, 4], [5, 1, 2, 4], [0, 2, 3, 4]] };
        if height < 0.0 {
            points.reverse();
            ids.reverse();
            for t in &mut tets {
                *t = t.map(|i| 5 - i);
                t.swap(0, 1);
            }
        }
        let mut boundary = Vec::new();
        let mut triangles = Vec::new();
        let mut tags = Vec::new();
        for (i, &t) in tets.iter().enumerate() {
            for k in 0..4 {
                let [a, b, c] = face_toward(t, k);
                if tets.iter().enumerate().any(|(j, other)| i != j && [a, b, c].iter().all(|v| other.contains(v))) {
                    continue;
                }
                let f = [a, c, b];
                let base = f.iter().all(|&v| points[v as usize][2] == 0.0);
                tags.push(if base { 0 } else { 1 + triangles.len() as u32 });
                boundary.push(BoundaryFace { tet: i as u32, opposite: k as u8, triangle: triangles.len() as u32 });
                triangles.push(f);
            }
        }
        let surface = BoundarySurface::new(&points, &triangles, &tags, &SurfaceOptions::default()).unwrap();
        let cdt = TetMesh { points, tets, boundary, steiner: vec![], stats: Default::default() };
        // Keep this fixture's original ten improvement passes. The acute angle on the frozen
        // base cannot be removed by inserting interior points. Running up to the general
        // work limit can exhaust this small test's tetrahedron budget.
        let options = QualityOptions {
            size: Some(size),
            max_tets: 1000,
            max_points: 500,
            improve_options: crate::tet::improve::ImproveOptions { max_passes: 10, ..Default::default() },
            ..QualityOptions::default()
        };
        let region = finish_region(&surface, &cdt, &ids, &[0], vec![], &options, quality).unwrap();
        if quality {
            assert!(region.mesh.report.improve.passes > 0);
        }
        region
    }

    #[test]
    fn shared_faces_survive_regional_sizes_and_local_numbering() {
        for quality in [false, true] {
            let a = pyramid(1.0, false, quality, 0.55);
            let b = pyramid(-1.0, false, quality, 0.3);
            assert_eq!(verify_interface(&a, 0, &b, 0).unwrap(), 3);
            assert_eq!(a.shared_nodes.len(), 5);
            assert_eq!(b.shared_nodes.len(), 5);
            assert!((a.mesh.report.volume - 1.0 / 3.0).abs() < 1e-12);
            assert!((b.mesh.report.volume - 1.0 / 3.0).abs() < 1e-12);
            if quality {
                assert_eq!(a.mesh.report.size, 0.55);
                assert_eq!(b.mesh.report.size, 0.3);
            }
        }
    }

    #[test]
    fn exact_interface_seeds_require_the_prescribed_chain_and_bias_in_both_modes() {
        for quality in [false, true] {
            let region = pyramid(1.0, false, quality, 0.55);
            let mut seed = EdgeSeed {
                name: "base edge".into(),
                points: vec![[0.0; 3], [1.0, 0.0, 0.0]],
                tolerance: 0.0,
                count: 2,
                bias: Some(fieldcraft_model::Bias { ratio: 2.0, toward: fieldcraft_model::BiasToward::Start }),
                constraint: SeedConstraint::Exact,
            };
            region.verify_seed(0, &seed, &[10, 16, 11]).unwrap();
            seed.tolerance = 0.2; // The first biased division also lies within tolerance of the start.
            region.verify_seed(0, &seed, &[10, 16, 11]).unwrap();
            seed.tolerance = 0.0;
            seed.bias = None;
            assert!(region.verify_seed(0, &seed, &[10, 16, 11]).is_err(), "right count, wrong bias");
            seed.count = 1;
            assert!(region.verify_seed(0, &seed, &[10, 16, 11]).is_err(), "both endpoints exist but their edge was split");
            seed.constraint = SeedConstraint::Min;
            region.verify_seed(0, &seed, &[10, 11]).unwrap();
            seed.count = 2;
            region.verify_seed(0, &seed, &[10, 11]).unwrap(); // Count includes the extra recovered division.
            seed.count = 3;
            assert!(region.verify_seed(0, &seed, &[10, 16, 11]).is_err(), "only two connected edges");
        }
    }

    #[test]
    fn exact_seed_uses_the_assembled_edge_of_a_thin_triangular_rim() {
        let mut region = pyramid(1.0, false, false, 1.0);
        region.mesh.points[..3].copy_from_slice(&[[0.0; 3], [1.0, 0.0, 0.0], [0.5, 0.001, 0.0]]);
        region.faces.insert(0, BTreeMap::from([([10, 11, 12], [0, 1, 2])]));
        let seed = EdgeSeed {
            name: "Thin edge".into(),
            points: vec![[0.0; 3], [1.0, 0.0, 0.0]],
            tolerance: 0.001,
            count: 1,
            bias: None,
            constraint: SeedConstraint::Exact,
        };
        region.verify_seed(0, &seed, &[10, 11]).unwrap();
        assert!(region.verify_seed(0, &seed, &[10, 12, 11]).is_err());
    }

    #[test]
    fn final_assembly_rejects_an_intersection_created_after_regional_quality() {
        let a = pyramid(1.0, false, false, 1.0);
        let mut b = pyramid(1.0, false, false, 1.0);
        for p in &mut b.mesh.points {
            p[0] += 2.0;
            p[1] += 0.2;
            p[2] += 0.25;
        }
        crate::region_surface::verify_finished_regions(&[("A", &a), ("B", &b)], &[]).unwrap();
        for p in &mut b.mesh.points {
            p[0] -= 1.8;
        }
        let error = crate::region_surface::verify_finished_regions(&[("A", &a), ("B", &b)], &[]).unwrap_err().to_string();
        assert!(error.contains("intersect outside"), "{error}");
    }

    #[test]
    fn a_matching_vertex_set_and_face_count_do_not_hide_an_incompatible_interface() {
        let a = pyramid(1.0, false, false, 1.0);
        let crossed = pyramid(-1.0, true, false, 1.0);
        assert!(verify_interface(&a, 0, &crossed, 0).is_err());
        assert!(verify_interface(&a, 0, &a, 0).is_err(), "same orientation");
        let mut moved = pyramid(-1.0, false, false, 1.0);
        let v = moved.shared_nodes.keys().next().copied().unwrap() as usize;
        moved.mesh.points[v][2] = 0.01;
        assert!(verify_interface(&a, 0, &moved, 0).is_err());
    }
}
