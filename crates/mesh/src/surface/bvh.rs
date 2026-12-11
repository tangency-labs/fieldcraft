//! The self-intersection search: a bounding volume hierarchy of axis-aligned triangle boxes,
//! built top-down by median split on the longest centroid extent, and the self-collision
//! traversal that pairs nodes whose boxes touch (Ericson 2005, ch. 6). Boxes are compared with
//! closed `<=` on the exact coordinates, so touching triangles are always paired; every pair is
//! then decided exactly ([`super::intersect::surface_pair_intersects`]).

use super::intersect::surface_pair_intersects;
use super::{Box3, Defect, Defects, MAX_PAIR_TESTS, Surface};
use crate::{Error, Result};

/// Triangles per leaf.
const LEAF: usize = 4;

/// Twice the centre of a box (no rounding from halving).
fn centre2(b: &Box3) -> [f64; 3] {
    [0, 1, 2].map(|k| b.lo[k] + b.hi[k])
}

#[derive(Debug, Clone, Copy)]
struct Node {
    bounds: Box3,
    /// The left child (the right one follows it), or `None` for a leaf over `order[start..end]`.
    children: Option<usize>,
    start: usize,
    end: usize,
}

pub(crate) struct Bvh {
    nodes: Vec<Node>,
    order: Vec<u32>,
}

pub(crate) fn build(boxes: &[Box3]) -> Bvh {
    let mut order: Vec<u32> = (0..boxes.len()).map(super::index).collect();
    let empty = Node { bounds: Box3::EMPTY, children: None, start: 0, end: 0 };
    let mut nodes = vec![empty];
    let mut work = vec![(0usize, 0usize, boxes.len())];
    while let Some((ni, start, end)) = work.pop() {
        let Some(slice) = order.get_mut(start..end) else { continue };
        let mut bounds = Box3::EMPTY;
        let mut centres = Box3::EMPTY;
        for &t in slice.iter() {
            if let Some(b) = boxes.get(t as usize) {
                bounds.add(b);
                centres.add_point(centre2(b));
            }
        }
        let mut node = Node { bounds, children: None, start, end };
        if end - start > LEAF {
            let extent = [0, 1, 2].map(|k| centres.hi[k] - centres.lo[k]);
            let axis = if extent[0] >= extent[1] && extent[0] >= extent[2] {
                0
            } else if extent[1] >= extent[2] {
                1
            } else {
                2
            };
            let key = |t: &u32| boxes.get(*t as usize).map_or(0.0, |b| centre2(b)[axis]);
            let mid = (end - start) / 2;
            slice.select_nth_unstable_by(mid, |a, b| key(a).total_cmp(&key(b)).then(a.cmp(b)));
            let l = nodes.len();
            nodes.push(empty);
            nodes.push(empty);
            node.children = Some(l);
            work.push((l, start, start + mid));
            work.push((l + 1, start + mid, end));
        }
        if let Some(n) = nodes.get_mut(ni) {
            *n = node;
        }
    }
    Bvh { nodes, order }
}

impl Bvh {
    /// Visit individual boxes that meet a closed query box. The subtree boxes prune
    /// distant entries in all three dimensions before testing any leaf item.
    pub(crate) fn query(&self, boxes: &[Box3], query: &Box3, mut visit: impl FnMut(u32) -> Result<()>) -> Result<()> {
        let mut stack = vec![0];
        while let Some(i) = stack.pop() {
            let Some(node) = self.nodes.get(i) else { continue };
            if !node.bounds.touches(query) {
                continue;
            }
            if let Some(left) = node.children {
                stack.extend([left + 1, left]);
            } else {
                for &id in self.order.get(node.start..node.end).unwrap_or_default() {
                    if boxes.get(id as usize).is_some_and(|b| b.touches(query)) {
                        visit(id)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Combine per-facet values bottom-up, yielding one value for each subtree.
    pub(crate) fn summarize<T: Copy>(&self, empty: T, facet: impl Fn(u32) -> T, combine: impl Fn(T, T) -> T) -> Vec<T> {
        let mut values = vec![empty; self.nodes.len()];
        for (i, node) in self.nodes.iter().enumerate().rev() {
            values[i] = match node.children {
                Some(l) => combine(values[l], values[l + 1]),
                None => self.order[node.start..node.end].iter().copied().map(&facet).reduce(&combine).unwrap_or(empty),
            };
        }
        values
    }

    /// Visit each potentially overlapping pair once. Subtree pairs may be skipped,
    /// and the facet visitor can stop the traversal after collecting enough results.
    pub(crate) fn pairs(&self, mut skip: impl FnMut(usize, usize) -> Result<bool>, mut pair: impl FnMut(u32, u32) -> Result<bool>) -> Result<()> {
        let leaf = |n: &Node| self.order.get(n.start..n.end).unwrap_or(&[]);
        let mut stack = vec![(0usize, 0usize)];
        while let Some((a, b)) = stack.pop() {
            let (Some(na), Some(nb)) = (self.nodes.get(a), self.nodes.get(b)) else { continue };
            if skip(a, b)? {
                continue;
            }
            if a == b {
                match na.children {
                    Some(l) => stack.extend([(l, l + 1), (l + 1, l + 1), (l, l)]),
                    None => {
                        let tris = leaf(na);
                        for (i, &s) in tris.iter().enumerate() {
                            for &t in tris.iter().skip(i + 1) {
                                if !pair(s, t)? {
                                    return Ok(());
                                }
                            }
                        }
                    }
                }
                continue;
            }
            if !na.bounds.touches(&nb.bounds) {
                continue;
            }
            match (na.children, nb.children) {
                (None, None) => {
                    for &s in leaf(na) {
                        for &t in leaf(nb) {
                            if !pair(s, t)? {
                                return Ok(());
                            }
                        }
                    }
                }
                (Some(l), None) => stack.extend([(l + 1, b), (l, b)]),
                (None, Some(l)) => stack.extend([(a, l + 1), (a, l)]),
                (Some(l), Some(_)) if na.end - na.start >= nb.end - nb.start => stack.extend([(l + 1, b), (l, b)]),
                (Some(_), Some(l)) => stack.extend([(a, l + 1), (a, l)]),
            }
        }
        Ok(())
    }
}

struct Search<'a> {
    surface: &'a Surface<'a>,
    boxes: &'a [Box3],
    tests: u64,
    defects: Defects,
}

impl Search<'_> {
    /// Test one pair; `false` once the defect list is full.
    fn pair(&mut self, s: u32, t: u32) -> Result<bool> {
        let (Some(bs), Some(bt)) = (self.boxes.get(s as usize), self.boxes.get(t as usize)) else { return Ok(true) };
        if s == t || !bs.touches(bt) {
            return Ok(true);
        }
        self.tests += 1;
        if self.tests > MAX_PAIR_TESTS {
            return Err(Error::Limit(format!("self-intersection check: more than {MAX_PAIR_TESTS} triangle pairs to test")));
        }
        let (Some(ts), Some(tt)) = (self.surface.triangles.get(s as usize), self.surface.triangles.get(t as usize)) else { return Ok(true) };
        if surface_pair_intersects([*ts, *tt], self.surface.corners(ts)?, self.surface.corners(tt)?) {
            let (s, t) = (s.min(t) as usize, s.max(t) as usize);
            self.defects
                .push(Defect::SelfIntersection { triangles: [self.surface.source_tri(s), self.surface.source_tri(t)], at: self.surface.centroid(s) });
        }
        Ok(!self.defects.is_full())
    }
}

/// Every pair of triangles that meet outside what they share, up to the listing cap.
pub(crate) fn self_intersections(surface: &Surface) -> Result<Defects> {
    let boxes: Vec<Box3> = surface
        .triangles
        .iter()
        .map(|t| {
            let mut b = Box3::EMPTY;
            for v in t {
                b.add_point(surface.xyz(*v));
            }
            b
        })
        .collect();
    let bvh = build(&boxes);
    let mut search = Search { surface, boxes: &boxes, tests: 0, defects: Defects::new() };
    bvh.pairs(|_, _| Ok(false), |s, t| search.pair(s, t))?;
    let mut defects = search.defects;
    defects.listed.sort_by_key(|d| match d {
        Defect::SelfIntersection { triangles, .. } => *triangles,
        _ => [u32::MAX; 2],
    });
    Ok(defects)
}
