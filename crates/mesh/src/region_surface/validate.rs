//! A bounding volume hierarchy of closed boxes, followed by exact triangle/triangle tests.
//! No contact is admitted beyond the vertices and edges of selected interfaces.

use std::collections::{BTreeMap, BTreeSet};

use super::{Edge, Facet, Points, edge, internal};
use crate::predicates::Point3;
use crate::surface::intersect::surface_pair_intersects;
use crate::surface::{Box3, MAX_PAIR_TESTS, bvh};
use crate::{Error, Result};

/// For each simplex used by multiple regions, their incident material interfaces must connect
/// the regions there. This includes a junction at which A reaches C through an interface with B.
#[derive(Default)]
struct Uses {
    regions: BTreeSet<u32>,
    connected: BTreeSet<Edge>,
}

impl Uses {
    fn record(&mut self, sides: [u32; 2]) {
        self.regions.insert(sides[0]);
        if sides[1] != 0 {
            self.regions.insert(sides[1]);
            self.connected.insert(edge(sides[0], sides[1]));
        }
    }

    fn disconnected(&self) -> Option<(u32, u32)> {
        if self.regions.len() < 2 {
            return None;
        }
        let mut neighbors: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for &[a, b] in &self.connected {
            neighbors.entry(a).or_default().push(b);
            neighbors.entry(b).or_default().push(a);
        }
        let &first = self.regions.first()?;
        let mut seen: BTreeSet<u32> = [first].into();
        let mut stack = vec![first];
        while let Some(r) = stack.pop() {
            for &n in neighbors.get(&r).into_iter().flatten() {
                if seen.insert(n) {
                    stack.push(n);
                }
            }
        }
        self.regions.difference(&seen).next().map(|&r| (first, r))
    }
}

pub(super) fn intersections(points: &Points, fs: &[Facet], names: &[&str]) -> Result<()> {
    let name = |r: u32| names.get(r.saturating_sub(1) as usize).copied().unwrap_or("unknown");
    let at = |t: [u32; 3]| -> Result<[Point3; 3]> {
        Ok([Point3::try_from(points.at(t[0])?)?, Point3::try_from(points.at(t[1])?)?, Point3::try_from(points.at(t[2])?)?])
    };
    let mut boxes = Vec::with_capacity(fs.len());
    let mut uses: BTreeMap<Edge, Uses> = BTreeMap::new();
    for f in fs {
        let mut b = Box3::EMPTY;
        for j in 0..3 {
            let v = f.tri[j];
            b.add_point(points.at(v)?);
            for e in [[v, v], edge(v, f.tri[(j + 1) % 3])] {
                uses.entry(e).or_default().record(f.sides);
            }
        }
        boxes.push(b);
    }
    for (e, u) in uses {
        if let Some((a, b)) = u.disconnected() {
            return Err(Error::invalid(crate::message![
                format!("regions '{}' and '{}' touch outside their selected interfaces at ", name(a), name(b)),
                crate::message::point(points.at(e[0])?)
            ]));
        }
    }
    cross_region_pairs(&boxes, fs, MAX_PAIR_TESTS, |fa, fb| {
        let (ta, tb) = (at(fa.tri)?, at(fb.tri)?);
        if surface_pair_intersects([fa.tri, fb.tri], [&ta[0], &ta[1], &ta[2]], [&tb[0], &tb[1], &tb[2]]) {
            return Err(Error::Invalid(format!(
                "regions '{}' (face {}) and '{}' (face {}) intersect outside a selected interface",
                name(fa.sides[0]),
                fa.tags[0].unwrap_or_default(),
                name(fb.sides[0]),
                fb.tags[0].unwrap_or_default()
            )));
        }
        Ok(())
    })
}

fn cross_region_pairs(boxes: &[Box3], facets: &[Facet], limit: u64, mut visit: impl FnMut(&Facet, &Facet) -> Result<()>) -> Result<()> {
    let tree = bvh::build(boxes);
    // A nonzero ID in a subtree summary occurs on every facet below that node. Two subtrees
    // sharing that region have already been checked together by its BoundarySurface.
    let common = |a: [u32; 2], b: [u32; 2]| a.map(|r| if b.contains(&r) { r } else { 0 });
    if boxes.len() != facets.len() {
        return Err(internal());
    }
    let facet = |id: u32| facets.get(id as usize).ok_or_else(internal);
    let regions = tree.summarize([0; 2], |id| Ok(facet(id)?.sides), common)?;
    let region = |i: usize| regions.get(i).copied().ok_or_else(internal);
    let bounds = |id: u32| boxes.get(id as usize).ok_or_else(internal);
    let mut work = 0u64;
    tree.pairs(
        |a, b| {
            work += 1;
            if work > limit {
                return Err(Error::Limit(format!("joint region intersections exceeded {limit} box pairs")));
            }
            if work.is_multiple_of(256) {
                fieldcraft_model::progress::check()?;
            }
            Ok(common(region(a)?, region(b)?) != [0; 2])
        },
        |a, b| {
            let (fa, fb) = (facet(a)?, facet(b)?);
            if bounds(a)?.touches(bounds(b)?) && common(fa.sides, fb.sides) == [0; 2] {
                visit(fa, fb)?;
            }
            Ok(true)
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::region_surface::{FacePair, RegionInput, assemble, assemble_with_controls};
    use crate::surface::BoundarySurface;

    #[test]
    fn mismatched_boxes_and_facets_return_an_error() {
        assert!(cross_region_pairs(&[Box3::EMPTY], &[], 1, |_, _| Ok(())).is_err());
    }

    #[test]
    fn dense_coplanar_facets_are_pruned_as_region_subtrees() {
        let mut boxes = Vec::new();
        let mut facets = Vec::new();
        for r in [1, 2] {
            for i in 0..32 {
                for j in 0..32 {
                    // The longest axis is perpendicular to both dense sheets. All facets of
                    // each sheet overlap on that axis even though the sheets are disjoint.
                    let x = 64. * f64::from(r);
                    let mut b = Box3::EMPTY;
                    b.add_point([x, f64::from(i), f64::from(j)]);
                    b.add_point([x, f64::from(i + 1), f64::from(j + 1)]);
                    boxes.push(b);
                    facets.push(Facet { tri: [0; 3], sides: [r, 0], tags: [Some(0), None] });
                }
            }
        }
        let mut visits = 0;
        cross_region_pairs(&boxes, &facets, 4, |_, _| {
            visits += 1;
            Ok(())
        })
        .unwrap();
        assert_eq!(visits, 0);
    }

    fn tetrahedron_with_dense_base(height: f64) -> BoundarySurface {
        let mut points = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., height]];
        let mut triangles = vec![[0u32, 2, 1]];
        // Add only interior points. Each face rim keeps its three original straight edges.
        for _ in 0..3 {
            let mut pieces = Vec::new();
            for [a, b, c] in triangles {
                let v = points.len() as u32;
                points.push(std::array::from_fn(|k| (points[a as usize][k] + points[b as usize][k] + points[c as usize][k]) / 3.));
                pieces.extend([[a, b, v], [b, c, v], [c, a, v]]);
            }
            triangles = pieces;
        }
        let mut tags = vec![0; triangles.len()];
        triangles.extend([[0, 1, 3], [1, 2, 3], [2, 0, 3]]);
        tags.extend([1, 2, 3]);
        if height < 0. {
            for tri in &mut triangles {
                tri.swap(1, 2);
            }
        }
        BoundarySurface::new(&points, &triangles, &tags, &Default::default()).unwrap()
    }

    #[test]
    fn replaced_face_interiors_do_not_consume_the_assembled_facet_budget() {
        let upper = tetrahedron_with_dense_base(1.);
        let lower = tetrahedron_with_dense_base(-1.);
        let regions = [
            RegionInput { analytic: &[], name: "Upper", surface: &upper, size: 10. },
            RegionInput { analytic: &[], name: "Lower", surface: &lower, size: 10. },
        ];
        let pairs = [FacePair { name: "Base", regions: [1, 2], tags: [0, 0] }];
        assert_eq!(upper.triangles().len() + lower.triangles().len(), 60);
        let mesh = assemble(&regions, &pairs, 7).unwrap();
        assert_eq!(mesh.triangles.len(), 7);
        assert!(matches!(assemble(&regions, &pairs, 6), Err(Error::Limit(_))));
        let compact = assemble_with_controls(&regions, &pairs, 7, 5, &[], None).unwrap();
        assert_eq!(compact.points.len(), 5);
        assert!(matches!(assemble_with_controls(&regions, &pairs, 7, 4, &[], None), Err(Error::Limit(_))));
    }
}
