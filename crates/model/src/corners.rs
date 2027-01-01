//! Sharp inner corners of a mesh, where the exact elastic stress is infinite.
//!
//! Where the free surface turns inwards, more than half a turn of material lies around the edge
//! (in 2D, the corner), and the stress grows without bound towards it (M. L. Williams, *Stress
//! singularities resulting from various boundary conditions in angular corners of plates in
//! extension*, J. Appl. Mech. 19:526–528, 1952). A stress read there only depends on the element
//! size.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_4, PI};

use crate::{Element, Model};

/// The material around an edge (radians) above which it is a sharp corner: half a turn and an eighth.
/// Between two facets of a rounded corner the surface turns by less: a quarter turn meshed with as
/// little as one flat element turns by an eighth at each of its ends.
const SHARP: f64 = PI + FRAC_PI_4;

/// Round-off of a sum of angles.
const ROUND_OFF: f64 = 1e-6; // unit-factors: radians

/// The nodes at the sharp inner corners of a model.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SharpCorners {
    /// The element corners on the corners' edges, without mid-side nodes.
    pub nodes: BTreeSet<u32>,
    /// Those and the nodes of the element edges that leave them along the free surface.
    pub near: BTreeSet<u32>,
}

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The angle between `a` and `b`, each without its part along `axis`; `None` where one vanishes.
fn angle_about(a: V, b: V, axis: Option<V>) -> Option<f64> {
    let across = |v: V| match axis {
        Some(t) => {
            let along = dot(v, t) / dot(t, t);
            [0, 1, 2].map(|k| v[k] - along * t[k])
        }
        None => v,
    };
    let (a, b) = (across(a), across(b));
    let cosine = dot(a, b) / (dot(a, a) * dot(b, b)).sqrt();
    cosine.is_finite().then(|| libm::acos(cosine.clamp(-1.0, 1.0)))
}

impl Model {
    /// The tangent at the corner `from` of the element's edge to the corner `to`, both positions
    /// in its node list: of a quadratic edge, that of the parabola through its three nodes.
    fn edge_tangent(&self, e: &Element, from: usize, to: usize) -> Option<V> {
        let at = |k: usize| Some(self.node(*e.nodes.get(k)?)?.xyz);
        let edge = e.kind.edges().iter().find(|g| matches!(g, [p, q, ..] if (*p, *q) == (from, to) || (*q, *p) == (from, to)))?;
        let (a, b) = (at(from)?, at(to)?);
        Some(match edge.get(2) {
            Some(middle) => {
                let m = at(*middle)?;
                [0, 1, 2].map(|k| 4.0 * m[k] - 3.0 * a[k] - b[k])
            }
            None => [0, 1, 2].map(|k| b[k] - a[k]),
        })
    }

    /// The angle an element fills around its edge from corner `p` to corner `q`, measured at `p`.
    fn angle_at_edge(&self, e: &Element, p: usize, q: usize) -> Option<f64> {
        let mut sides = e.kind.faces().iter().filter_map(|face| {
            let corners = face.get(..face_corners(face))?;
            let i = corners.iter().position(|c| *c == p)?;
            let n = corners.len();
            let (next, before) = (*corners.get((i + 1) % n)?, *corners.get((i + n - 1) % n)?);
            // The face's other edge at `p`.
            if next == q {
                Some(before)
            } else if before == q {
                Some(next)
            } else {
                None
            }
        });
        let (r, s) = (sides.next()?, sides.next()?);
        angle_about(self.edge_tangent(e, p, r)?, self.edge_tangent(e, p, s)?, Some(self.edge_tangent(e, p, q)?))
    }

    /// The sharp inner corners of the free surface of the solid elements and of the free edges of the
    /// 2D elements and shells.
    pub fn sharp_corners(&self) -> SharpCorners {
        let mut out = SharpCorners::default();
        let label = |e: &Element, k: usize| e.nodes.get(k).copied().unwrap_or(u32::MAX);
        // Solids: the edges between exactly two free faces, with the material around each at its ends.
        let mut edges: BTreeMap<[u32; 2], (usize, [f64; 2])> = BTreeMap::new();
        let mut surface: Vec<[u32; 3]> = Vec::new();
        for f in self.exterior_faces() {
            let Some(e) = self.element(f.element) else { continue };
            let Some(face) = usize::from(f.face).checked_sub(1).and_then(|i| e.kind.faces().get(i)) else { continue };
            let n = face_corners(face);
            for i in 0..n {
                let (Some(p), Some(q)) = (face.get(i), face.get((i + 1) % n)) else { continue };
                let (a, b) = (label(e, *p), label(e, *q));
                edges.entry([a.min(b), a.max(b)]).or_default().0 += 1;
                surface.push([a, b, face.get(n + i).map_or(a, |m| label(e, *m))]);
            }
        }
        // 2D: the nodes between exactly two free edges, likewise.
        let mut points: BTreeMap<u32, (usize, f64)> = BTreeMap::new();
        for g in self.exterior_edges() {
            let Some(e) = self.element(g.element) else { continue };
            let Some([p, q, rest @ ..]) = usize::from(g.edge).checked_sub(1).and_then(|i| e.kind.edges().get(i)) else { continue };
            let (a, b) = (label(e, *p), label(e, *q));
            points.entry(a).or_default().0 += 1;
            points.entry(b).or_default().0 += 1;
            surface.push([a, b, rest.first().map_or(a, |m| label(e, *m))]);
        }
        for e in self.elements().values() {
            match e.kind.dimension() {
                3 if !edges.is_empty() => {
                    for g in e.kind.edges() {
                        let [p, q, ..] = **g else { continue };
                        let (a, b) = (label(e, p), label(e, q));
                        let (p, q) = if a < b { (p, q) } else { (q, p) };
                        let Some((2, sums)) = edges.get_mut(&[a.min(b), a.max(b)]) else { continue };
                        sums[0] += self.angle_at_edge(e, p, q).unwrap_or(0.0);
                        sums[1] += self.angle_at_edge(e, q, p).unwrap_or(0.0);
                    }
                }
                2 if !points.is_empty() => {
                    let n = e.kind.corner_count();
                    for p in 0..n {
                        let Some((2, sum)) = points.get_mut(&label(e, p)) else { continue };
                        let sides = self.edge_tangent(e, p, (p + 1) % n).zip(self.edge_tangent(e, p, (p + n - 1) % n));
                        *sum += sides.and_then(|(r, s)| angle_about(r, s, None)).unwrap_or(0.0);
                    }
                }
                _ => {}
            }
        }
        let sharp = |angle: f64| angle > SHARP + ROUND_OFF;
        let ends = edges.iter().flat_map(|(ends, (_, sums))| ends.iter().zip(sums)).filter(|(_, sum)| sharp(**sum)).map(|(n, _)| *n);
        out.nodes = ends.chain(points.iter().filter(|(_, (_, sum))| sharp(*sum)).map(|(n, _)| *n)).collect();
        out.near = surface.iter().filter(|[a, b, _]| out.nodes.contains(a) || out.nodes.contains(b)).flatten().copied().collect();
        out
    }
}

/// The corners a face's node list starts with.
fn face_corners(face: &[usize]) -> usize {
    if matches!(face.len(), 3 | 6) { 3 } else { 4 }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ElementKind;

    /// Elements given by their corners' coordinates; nodes at the same place are one node.
    fn mesh(kind: ElementKind, elements: &[Vec<V>]) -> Model {
        let mut m = Model::default();
        let mut seen: Vec<V> = Vec::new();
        for (i, corners) in elements.iter().enumerate() {
            let nodes = corners
                .iter()
                .map(|x| {
                    let k = seen.iter().position(|y| y == x).unwrap_or_else(|| {
                        seen.push(*x);
                        seen.len() - 1
                    });
                    k as u32 + 1
                })
                .collect();
            for (k, x) in seen.iter().enumerate() {
                if m.node(k as u32 + 1).is_none() {
                    m.set_node(k as u32 + 1, *x).unwrap();
                }
            }
            m.set_element(i as u32 + 1, kind, nodes).unwrap();
        }
        m
    }

    fn at(m: &Model, nodes: &BTreeSet<u32>) -> Vec<V> {
        nodes.iter().map(|n| m.node(*n).unwrap().xyz).collect()
    }

    fn square(x: f64, y: f64) -> Vec<V> {
        vec![[x, y, 0.0], [x + 1.0, y, 0.0], [x + 1.0, y + 1.0, 0.0], [x, y + 1.0, 0.0]]
    }

    fn lifted(q: Vec<V>) -> Vec<V> {
        let top: Vec<V> = q.iter().map(|x| [x[0], x[1], 1.0]).collect();
        q.into_iter().chain(top).collect()
    }

    /// Three squares or cubes round a point make one sharp corner; two or four make none, and
    /// neither do the outer corners.
    #[test]
    fn an_l_has_one_sharp_corner() {
        let l = [square(0.0, 0.0), square(1.0, 0.0), square(0.0, 1.0)];
        let flat = mesh(ElementKind::Quad4, &l);
        assert_eq!(at(&flat, &flat.sharp_corners().nodes), [[1.0, 1.0, 0.0]]);
        let solid = mesh(ElementKind::Hex8, &l.clone().map(lifted));
        let found = solid.sharp_corners();
        assert_eq!(at(&solid, &found.nodes), [[1.0, 1.0, 0.0], [1.0, 1.0, 1.0]]);
        // Along the free surface: to (2, 1), (1, 2), (0, 1) and (1, 0) at both levels.
        assert_eq!(found.near.len(), 10);
        assert_eq!(mesh(ElementKind::Hex8, &l[..2].iter().cloned().map(lifted).collect::<Vec<_>>()).sharp_corners(), SharpCorners::default());
        let mut full = l.to_vec();
        full.push(square(1.0, 1.0));
        assert_eq!(mesh(ElementKind::Hex8, &full.into_iter().map(lifted).collect::<Vec<_>>()).sharp_corners(), SharpCorners::default());
    }

    /// An edge that opens along its length is sharp only where enough material lies around it: the L
    /// of cubes with one arm turned from 270° at the bottom to 180° + atan(1/2) at the top.
    #[test]
    fn each_end_of_an_edge_counts_for_itself() {
        let l = [square(0.0, 0.0), square(1.0, 0.0), square(0.0, 1.0)].map(lifted);
        let turned: Vec<Vec<V>> = l.iter().map(|e| e.iter().map(|x| [x[0] - 2.0 * x[2] * (x[1] - 1.0), x[1], x[2]]).collect()).collect();
        let m = mesh(ElementKind::Hex8, &turned);
        assert_eq!(at(&m, &m.sharp_corners().nodes), [[1.0, 1.0, 0.0]]);
    }

    /// A ring of `n` flat elements round a hole: the surface turns by 1/n of a turn at each, sharp
    /// from seven on down.
    #[test]
    fn a_meshed_hole_is_not_a_sharp_corner() {
        let ring = |n: usize| {
            let p = |i: usize, r: f64| {
                let a = 2.0 * PI * (i % n) as f64 / n as f64;
                [r * libm::cos(a), r * libm::sin(a), 0.0]
            };
            let quads: Vec<Vec<V>> = (0..n).map(|i| vec![p(i, 1.0), p(i, 3.0), p(i + 1, 3.0), p(i + 1, 1.0)]).collect();
            mesh(ElementKind::Hex8, &quads.into_iter().map(lifted).collect::<Vec<_>>()).sharp_corners().nodes.len()
        };
        assert_eq!([ring(24), ring(8), ring(6)], [0, 0, 12]);
    }

    /// A hole meshed with four quadratic elements, their mid-side nodes on the circle, is round: the
    /// tangents of neighbours differ by 2 (45° − atan(2 tan 22.5°)) = 10.7°.
    #[test]
    fn curved_sides_count_as_curved() {
        let p = |eighth: usize, r: f64| {
            let a = FRAC_PI_4 * (eighth % 8) as f64;
            [r * libm::cos(a), r * libm::sin(a), 0.0]
        };
        let quads: Vec<Vec<V>> = (0..4)
            .map(|i| {
                let (a, b) = (2 * i, 2 * i + 2);
                vec![p(a, 1.0), p(a, 3.0), p(b, 3.0), p(b, 1.0), p(a, 2.0), p(a + 1, 3.0), p(b, 2.0), p(a + 1, 1.0)]
            })
            .collect();
        assert_eq!(mesh(ElementKind::Quad8, &quads).sharp_corners(), SharpCorners::default());
        let corners: Vec<Vec<V>> = quads.iter().map(|q| q[..4].to_vec()).collect();
        assert_eq!(mesh(ElementKind::Quad4, &corners).sharp_corners().nodes.len(), 4);
    }
}
