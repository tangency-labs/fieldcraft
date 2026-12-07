//! Constrained Delaunay tetrahedralization of a marked piecewise linear complex.
//!
//! The segment and facet recovery of Diazzi et al. (2023), §§3.3–4.4, runs once for all
//! material interfaces. Each facet names the regions on its two sides. Propagating these
//! labels on the dual graph generalizes their exterior flood fill (§4.5): crossing a
//! constraint must leave its near region and enter its far region. The sign of the opposite
//! tet vertex against the original oriented facet determines which side is near, including
//! when the recovered face has implicit Steiner vertices.

use std::collections::BTreeMap;

use fieldcraft_model::{MAX_ELEMENTS, progress};

use super::complex::{NONE, corrupt, face_toward, sorted3};
use super::{BoundaryFace, CdtOptions, CdtStats, Recovery, Rounded, SteinerPoint, TetMesh, repair};
use crate::predicates::Sign;
use crate::quality::enclosed_volume;
use crate::tet::{TaggedFace, linear_gate};
use crate::{Error, Result};

/// One material region of the common CDT, with compact connectivity.
#[derive(Debug, Clone, PartialEq)]
pub struct RegionMesh {
    /// Nonzero material region label supplied by the caller.
    pub region: u32,
    /// Its boundary faces refer to the assembly-wide input triangle indices. Recovery
    /// statistics are shared across regions, except `repaired`, which is region-local.
    pub mesh: TetMesh,
    /// Assembly-wide point id of each local vertex, also for Steiner points on interfaces.
    pub point_ids: Vec<u32>,
}

/// Mesh a prepared, nonintersecting PLC. Each interface occurs once. `sides[f] = [r, s]`
/// when triangle `f`'s right-hand normal points from region `r` into region `s`. Zero
/// denotes the exterior (including voids); material regions are numbered from one.
/// Every region must have a closed boundary. Its outward-oriented input facets supply
/// its reference volume. Results are ordered by region.
pub fn tetrahedralize_regions(points: &[[f64; 3]], triangles: &[[u32; 3]], sides: &[[u32; 2]], options: &CdtOptions) -> Result<Vec<RegionMesh>> {
    tetrahedralize_regions_with_budgets(points, triangles, sides, options, options.max_tets, false)
}

/// Recover a material complex with separate limits on temporary cells and material output.
/// The working cells, including the exterior, count against `options.max_tets`. With
/// `refine`, the caller must check full validity after repairing the regional elements.
pub fn tetrahedralize_regions_with_budgets(
    points: &[[f64; 3]],
    triangles: &[[u32; 3]],
    sides: &[[u32; 2]],
    options: &CdtOptions,
    max_output_tets: usize,
    refine: bool,
) -> Result<Vec<RegionMesh>> {
    if triangles.len() != sides.len() || triangles.is_empty() {
        return Err(Error::Invalid("each facet of a nonempty material complex needs two region labels".into()));
    }
    // A complex with T tetrahedra can have at most 4T distinct facets or vertices.
    let max_corners = max_output_tets.saturating_mul(4);
    if triangles.len() > MAX_ELEMENTS.min(max_corners) || points.len() > (crate::delaunay::MAX_POINTS - 8).min(max_corners) {
        return Err(Error::Limit("the marked material complex exceeds the point, facet or tetrahedron cap".into()));
    }
    let mut regions = BTreeMap::<u32, RegionParts>::new();
    for (f, &[negative, positive]) in sides.iter().enumerate() {
        if negative == positive {
            return Err(Error::Invalid(format!("facet {f} has the same region {negative} on both sides")));
        }
        for (r, reverse) in [(negative, false), (positive, true)] {
            if r != 0 {
                regions.entry(r).or_default().facets.push((f as u32, reverse));
            }
        }
    }
    if regions.keys().copied().ne(1..=regions.len() as u32) {
        return Err(Error::Invalid("the material region labels must be consecutive from one".into()));
    }
    let recovery = Recovery::recover(points, triangles, options)?;
    let labels = recovery.label_regions(sides)?;
    let rounded = recovery.rounded_points()?;
    let mut remaining = max_output_tets;
    for (t, vs) in recovery.cx.live_tets() {
        let r = *labels.get(t as usize).ok_or_else(|| corrupt("missing region label"))?;
        if r != 0 {
            remaining = remaining.checked_sub(1).ok_or_else(|| Error::Limit("joint CDT exceeds the tetrahedron output cap".into()))?;
            let part = regions.get_mut(&r).ok_or_else(|| corrupt("unknown material region"))?;
            recovery.append_tet(vs, &rounded, &mut part.tets, &mut part.boundary)?;
        }
    }
    let stats = CdtStats { box_tets: recovery.cx.live_count(), ..recovery.stats };
    // Release the exact construction before rounding repair and the validity gates.
    drop(recovery);
    let mut spare = remaining;
    let mut output = Vec::with_capacity(regions.len());
    for (r, part) in regions {
        let cap = spare + part.tets.len();
        let (region, volume) = part.finish(r, &rounded, triangles, sides, stats, cap)?;
        check_recovery(&region.mesh, volume, refine)?;
        spare =
            cap.checked_sub(region.mesh.tets.len()).ok_or_else(|| Error::Limit("rounding repair exceeded the assembly tetrahedron cap".into()))?;
        output.push(region);
    }
    Ok(output)
}

fn check_recovery(mesh: &TetMesh, volume: f64, refine: bool) -> Result<()> {
    let boundary = mesh.boundary.iter().map(|b| TaggedFace { tet: b.tet, opposite: b.opposite, face: b.triangle }).collect::<Vec<_>>();
    let report = linear_gate(&mesh.points, &mesh.tets, &boundary, volume)?;
    if !refine || !report.volume_matches() {
        report.into_result()?;
    }
    Ok(())
}

impl Recovery {
    fn label_regions(&self, sides: &[[u32; 2]]) -> Result<Vec<u32>> {
        let corners = self.surface..self.surface + 8;
        let (start, _) = self
            .cx
            .live_tets()
            .find(|(_, vs)| vs.iter().any(|&v| corners.contains(&(v as usize))))
            .ok_or_else(|| corrupt("no tetrahedron touches the bounding box"))?;
        let mut labels = vec![NONE; self.cx.slots()];
        *labels.get_mut(start as usize).ok_or_else(|| corrupt("exterior tetrahedron"))? = 0;
        let mut work = vec![start];
        while let Some(t) = work.pop() {
            let here = *labels.get(t as usize).ok_or_else(|| corrupt("region label"))?;
            let vs = self.cx.tet(t)?;
            for (k, next) in self.cx.adj(t)?.into_iter().enumerate() {
                let key = sorted3(face_toward(vs, k));
                let want = if let Some(&f) = self.constraint.get(&key) {
                    let [a, b, c] = *self.triangles.get(f as usize).ok_or_else(|| corrupt("facet id"))?;
                    let [negative, positive] = *sides.get(f as usize).ok_or_else(|| corrupt("facet markers"))?;
                    let (near, far) = match self.cx.volume([a, b, c, vs[k]])? {
                        Sign::Negative => (negative, positive),
                        Sign::Positive => (positive, negative),
                        Sign::Zero => return Err(corrupt("tetrahedron flat on a recovered facet")),
                    };
                    if near != here {
                        return Err(Error::Invalid(format!(
                            "facet {f} separates regions {negative} and {positive}, but its region {near} side was reached from region {here}"
                        )));
                    }
                    far
                } else {
                    here
                };
                if next == NONE {
                    if want != 0 {
                        return Err(Error::Invalid(format!("material region {want} reaches the bounding box")));
                    }
                    continue;
                }
                let seen = labels.get_mut(next as usize).ok_or_else(|| corrupt("neighbor region label"))?;
                if *seen == NONE {
                    *seen = want;
                    work.push(next);
                } else if *seen != want {
                    return Err(Error::Invalid(format!(
                        "the marked facets give both regions {want} and {seen} to the tetrahedron across face {key:?}"
                    )));
                }
            }
        }
        Ok(labels)
    }
}

#[derive(Default)]
struct RegionParts {
    /// Original PLC facets and whether to reverse them for the outward region boundary.
    facets: Vec<(u32, bool)>,
    tets: Vec<[u32; 4]>,
    boundary: Vec<BoundaryFace>,
}

impl RegionParts {
    fn finish(
        mut self,
        region: u32,
        rounded: &Rounded,
        triangles: &[[u32; 3]],
        sides: &[[u32; 2]],
        mut stats: CdtStats,
        max_tets: usize,
    ) -> Result<(RegionMesh, f64)> {
        progress::check()?;
        if self.tets.is_empty() {
            return Err(Error::Invalid(format!("material region {region} contains no tetrahedra")));
        }
        // Keep only used points, in global id order. All input points precede the Steiner
        // points in each region, just as in a one-body TetMesh.
        let mut point_ids: Vec<u32> = self.tets.iter().flatten().copied().collect();
        point_ids.sort_unstable();
        point_ids.dedup();
        let local = |v: u32| point_ids.binary_search(&v).map(|i| i as u32).map_err(|_| corrupt("region facet or segment has a missing vertex"));
        let mut points = Vec::with_capacity(point_ids.len());
        let mut steiner = Vec::new();
        let original_points = rounded.points.len() - rounded.steiner.len();
        for &v in &point_ids {
            points.push(*rounded.points.get(v as usize).ok_or_else(|| corrupt("global point id"))?);
            if let Some(i) = (v as usize).checked_sub(original_points) {
                let sp = rounded.steiner.get(i).ok_or_else(|| corrupt("Steiner point id"))?;
                steiner.push(SteinerPoint { segment: [local(sp.segment[0])?, local(sp.segment[1])?], t: sp.t });
            }
        }
        for v in self.tets.iter_mut().flatten() {
            *v = local(*v)?;
        }
        let mut oriented = Vec::with_capacity(self.facets.len());
        let mut interfaces = Vec::new();
        for &(f, reverse) in &self.facets {
            let [a, b, c] = *triangles.get(f as usize).ok_or_else(|| corrupt("input facet"))?;
            let (a, b, c) = (local(a)? as usize, local(b)? as usize, local(c)? as usize);
            oriented.push(if reverse { [a, c, b] } else { [a, b, c] });
            if sides.get(f as usize).is_some_and(|s| !s.contains(&0)) {
                interfaces.push(f);
            }
        }
        let volume = enclosed_volume(&points, &oriented)?;
        let before = self.interface_faces(&interfaces)?;
        stats.repaired = repair::repair(&points, &mut self.tets, &mut self.boundary, max_tets, &interfaces)?;
        if self.interface_faces(&interfaces)? != before {
            return Err(Error::Failed(format!("rounding repair would change the material interface of region {region}")));
        }
        let mesh = TetMesh { points, steiner, tets: self.tets, boundary: self.boundary, stats };
        Ok((RegionMesh { region, mesh, point_ids }, volume))
    }

    fn interface_faces(&self, interfaces: &[u32]) -> Result<Vec<(u32, [u32; 3])>> {
        let mut faces = Vec::new();
        for b in &self.boundary {
            if interfaces.binary_search(&b.triangle).is_ok() {
                let t = self.tets.get(b.tet as usize).ok_or_else(|| corrupt("region boundary tetrahedron"))?;
                faces.push((b.triangle, sorted3(face_toward(*t, usize::from(b.opposite)))));
            }
        }
        faces.sort_unstable();
        Ok(faces)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_refinement_may_receive_a_rounded_flat_tet() {
        // A tetrahedron split at an interior vertex that rounded onto its base.
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.25, 0.25, 0.0]];
        let tets = (0..4)
            .map(|k| {
                let [a, b, c] = face_toward([0, 1, 2, 3], k);
                [a, b, c, 4]
            })
            .collect();
        let boundary = (0..4).map(|tet| BoundaryFace { tet, opposite: 3, triangle: tet }).collect();
        let mut mesh = TetMesh { points, tets, boundary, steiner: vec![], stats: Default::default() };
        let volume = 1.0 / 6.0;
        assert!(check_recovery(&mesh, volume, false).is_err());
        check_recovery(&mesh, volume, true).unwrap();
        assert!(check_recovery(&mesh, volume * 2.0, true).is_err());
        mesh.boundary.pop();
        assert!(check_recovery(&mesh, volume, true).is_err());
    }
}
