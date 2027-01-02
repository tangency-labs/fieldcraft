//! Curves of straight beams: how the cut through a member turns where one element continues another.
//!
//! An arc meshed with two-node beams is a polygon whose elements each stand square to their own chord. The member's
//! cross-section stands square to the curve, whose direction at a node is, to the second order in the elements'
//! length, that of the circle through the node and the two next to it: it leaves each chord by half the angle the chord
//! subtends, the angle at the far end of the other chord (Euclid, *Elements*, III.20 and III.32). That is
//! atan(L₁ sin θ / (L₀ + L₁ cos θ)) for the chord of length L₁, θ being the turn from the one of length L₀: θ/2 where
//! the two are as long, and exact on an arc however it is divided. Taken on that one cut, the section forces either side of an
//! unloaded node are the same (equilibrium of the node), and so is the section drawn; taken square to each chord,
//! the torque jumps by M sin θ at every turn θ of an arc that is bent out of its plane, which a curved beam's does
//! not (S. P. Timoshenko, *Strength of Materials, Part II*, 3rd ed., Van Nostrand 1956, ch. VII: dT/ds = M/R).
//!
//! Which elements are one curve is what the geometry says. Elements tagged with the same curve of a sketch or edge of a
//! body ([`crate::Classification`]) continue each other however coarsely it was divided: a line, an arc or a spline has
//! no corner of its own. Elements of two curves never do, however little they turn at a joint, as two rafters at a low
//! ridge are two members. Where a tagged curve ends, its cut stands square to the curve there, not to the last chord:
//! the circle through its last three nodes has turned on from that chord by half the angle it subtends too. So a line that runs on smoothly into an arc ends on the arc's own cut, and a corner keeps two.
//!
//! Elements with no curve of their own (an imported deck's, a script's) continue each other when they turn by no more
//! than [`MOST_TURN`]. Of several at a node that could, the straightest pairs do.

use std::collections::BTreeMap;

use crate::{ElementKind, Entity, Model, SectionKind};

/// The sharpest turn (radians) at a node of a curve that only its elements tell of, 15°: a circle of 24 elements. By
/// definition of what is still taken for a curve; on each side the cut leans from the chord's by half of it at most.
/// Straight elements that turn by more stray from a known curve by over 1 − cos 7.5° = 0.9% of its radius.
pub const MOST_TURN: f64 = std::f64::consts::PI / 12.0;
/// The sharpest turn of a known curve that is still cut as one, 120°: a circle of three elements, the fewest it is meshed
/// into. Each cut then leans from its chord's by 60° at most.
const MOST_ON_A_CURVE: f64 = 2.0 * std::f64::consts::PI / 3.0;
/// Less than this is straight on.
const STRAIGHT: f64 = 1e-9; // unit-factors: radians, far below any turn a mesh has
/// Beams at a node that are looked at for one that continues another.
const MOST_AT_A_NODE: usize = 32;

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn add(a: V, s: f64, b: V) -> V {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

fn unit(a: V) -> Option<V> {
    let n = dot(a, a).sqrt();
    (n.is_finite() && n > 0.0).then(|| a.map(|v| v / n))
}

/// `v` turned by the rotation vector `w` (Rodrigues).
pub fn turned(v: V, w: V) -> V {
    let angle = dot(w, w).sqrt();
    let Some(k) = unit(w) else { return v };
    let (s, c) = (libm::sin(angle), libm::cos(angle));
    add(add(v.map(|x| x * c), s, cross(k, v)), (1.0 - c) * dot(k, v), k)
}

/// `v` turned as the shortest turn takes the unit vector `from` onto `to`, less than a half turn away.
fn carried(v: V, from: V, to: V) -> V {
    let w = cross(from, to);
    add(add(v, 1.0, cross(w, v)), 1.0 / (1.0 + dot(from, to)), cross(w, cross(w, v)))
}

/// Half the angle a chord of length `chord` subtends on the circle it shares with the next one, of length `other`, which
/// turns from it by `turn`: how far the circle's tangent at either end of the chord leaves it.
fn half_arc(chord: f64, other: f64, turn: f64) -> f64 {
    libm::atan2(chord * libm::sin(turn), other + chord * libm::cos(turn))
}

/// The rotation vector that takes the axes `from` onto `to`, less than a quarter turn away.
fn rotation(from: [V; 3], to: [V; 3]) -> V {
    // R = Σ to ⊗ from; its antisymmetric part is sin θ times the axis.
    let twice = from.iter().zip(&to).fold([0.0; 3], |w, (f, t)| add(w, 1.0, cross(*f, *t)));
    let sine = 0.5 * dot(twice, twice).sqrt();
    unit(twice).map_or([0.0; 3], |k| k.map(|v| v * libm::asin(sine.min(1.0))))
}

/// A two-node beam at a node.
struct End {
    element: u32,
    /// Which of its nodes.
    end: usize,
    /// Its direction, node 1 to node 2, and its section's width axis.
    x: V,
    y: V,
    length: f64,
    /// The tag of the curve it is meshed on.
    curve: Option<u32>,
}

impl End {
    /// The direction into the node.
    fn into(&self) -> V {
        if self.end == 1 { self.x } else { self.x.map(|v| -v) }
    }

    /// The sharpest turn by which `other` still continues it; `None` where they are two members.
    fn most_turn(&self, other: &End) -> Option<f64> {
        match (self.curve, other.curve) {
            (Some(a), Some(b)) => (a == b).then_some(MOST_ON_A_CURVE),
            (None, None) => Some(MOST_TURN),
            _ => None,
        }
    }

    /// How its section turns to stand square to `tangent` with its width along `width` (either way round).
    fn turn(&self, tangent: V, width: V) -> V {
        let same = |v: V, as_: V| if dot(v, as_) < 0.0 { v.map(|c| -c) } else { v };
        let (x, y) = (same(tangent, self.x), same(width, self.y));
        rotation([self.x, self.y, cross(self.x, self.y)], [x, y, cross(x, y)])
    }
}

/// For each two-node beam of a curve: the rotation vectors (global axes) that turn its own axes onto the cut's at its
/// two ends, zero at an end whose cut is square to it.
pub fn beam_turns(model: &Model) -> BTreeMap<u32, [V; 2]> {
    let tags = model.classification();
    let mut at: BTreeMap<u32, Vec<End>> = BTreeMap::new();
    for section in model.sections().values() {
        let SectionKind::Beam { orientation, .. } = section.kind else { continue };
        let Ok(set) = model.resolve_set(&section.set) else { continue };
        for &element in &set.elements {
            let Some(e) = model.element(element).filter(|e| e.kind == ElementKind::Beam2) else { continue };
            let &[a, b] = e.nodes.as_slice() else { continue };
            let Some((p, q)) = model.node(a).zip(model.node(b)) else { continue };
            let v = e.beam_orientation.unwrap_or(orientation);
            let chord = add(q.xyz, -1.0, p.xyz);
            let Some(x) = unit(chord) else { continue };
            let length = dot(chord, chord).sqrt();
            let on = tags.elements().get(&element).and_then(|t| t.region);
            let curve = on.filter(|t| tags.entity(*t).is_some_and(|g| matches!(g.entity, Entity::Edge(_))));
            let Some(y) = unit(add(v, -dot(v, x), x)) else { continue };
            for (end, n) in [a, b].into_iter().enumerate() {
                at.entry(n).or_default().push(End { element, end, x, y, length, curve });
            }
        }
    }
    let mut out: BTreeMap<u32, [V; 2]> = BTreeMap::new();
    // The ends of a tagged curve's elements where it goes on, and how the curve turns past each on its way to the
    // element's other end, along that element.
    let mut goes_on: BTreeMap<(u32, usize), V> = BTreeMap::new();
    for ends in at.values().filter(|v| (2..=MOST_AT_A_NODE).contains(&v.len())) {
        let mut pairs: Vec<(f64, usize, usize)> = Vec::new();
        for (i, a) in ends.iter().enumerate() {
            for (j, b) in ends.iter().enumerate().skip(i + 1) {
                let Some(most) = a.most_turn(b) else { continue };
                let (u, v) = (a.into(), b.into().map(|c| -c));
                let c = cross(u, v);
                let angle = libm::atan2(dot(c, c).sqrt(), dot(u, v));
                if angle <= most * (1.0 + STRAIGHT) {
                    pairs.push((angle, i, j));
                }
            }
        }
        // The straightest first, each beam once; ties by where they stand, which follows the labels.
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut taken = vec![false; ends.len()];
        for (angle, i, j) in pairs {
            let (Some(a), Some(b)) = (ends.get(i), ends.get(j)) else { continue };
            if taken.get(i).zip(taken.get(j)) != Some((&false, &false)) {
                continue;
            }
            for k in [i, j] {
                if let Some(t) = taken.get_mut(k) {
                    *t = true;
                }
            }
            let (u, v) = (a.into(), b.into().map(|c| -c));
            let axis = if angle <= STRAIGHT { [0.0; 3] } else { unit(cross(u, v)).unwrap_or_default() };
            let (past_a, past_b) = (half_arc(a.length, b.length, angle), half_arc(b.length, a.length, angle));
            if a.curve.is_some() {
                // From `a` into `b` the curve turns about the axis; from `b` into `a` the other way.
                goes_on.insert((b.element, b.end), axis.map(|c| c * past_b));
                goes_on.insert((a.element, a.end), axis.map(|c| -c * past_a));
            }
            if angle <= STRAIGHT {
                continue;
            }
            // Neither cut leans from its chord's by more than half the sharpest turn.
            let most = 0.5 * MOST_ON_A_CURVE;
            let Some(tangent) = unit(turned(u, axis.map(|c| c * past_a.min(most).max(angle - most)))) else { continue };
            let width = |e: &End, along: V| carried(e.y, along, tangent);
            let (ya, yb) = (width(a, u), width(b, v));
            let facing = dot(ya, yb);
            // Sections turned from each other about the axis are not one: each keeps its own way round.
            let shared = |own: V| if facing.abs() >= libm::cos(MOST_TURN) { unit(add(ya, facing.signum(), yb)).unwrap_or(own) } else { own };
            for (e, own) in [(a, ya), (b, yb)] {
                if let Some(w) = out.entry(e.element).or_default().get_mut(e.end) {
                    *w = e.turn(tangent, shared(own));
                }
            }
        }
    }
    // Where a tagged curve ends, square to it.
    for e in at.values().flatten().filter(|e| e.curve.is_some() && !goes_on.contains_key(&(e.element, e.end))) {
        let Some(&w) = goes_on.get(&(e.element, 1 - e.end)) else { continue };
        let angle = dot(w, w).sqrt();
        if angle <= STRAIGHT {
            continue;
        }
        let w = w.map(|c| c * (0.5 * MOST_ON_A_CURVE / angle).min(1.0));
        let (along, width) = (turned(e.into(), w), turned(e.y, w));
        if let Some(out) = out.entry(e.element).or_default().get_mut(e.end) {
            *out = e.turn(along, width);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BeamProfile, Elastic, GeometryRef, Material, Section, Set};

    /// Beams between `points`, each `(node, node)` with its own width direction.
    fn beams(points: &[V], of: &[([u32; 2], V)]) -> Model {
        let mut m = Model::default();
        for (n, p) in (1..).zip(points) {
            m.set_node(n, *p).unwrap();
        }
        for (e, (nodes, y)) in (1..).zip(of) {
            m.set_element(e, ElementKind::Beam2, nodes.to_vec()).unwrap();
            m.set_beam_orientation(e, *y).unwrap();
        }
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        m.add_set("beams", Set { elements: (1..=of.len() as u32).collect(), ..Default::default() }).unwrap();
        let kind = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.04 }, orientation: [0.0, 0.0, 1.0] };
        m.add_section(
            "beams",
            Section { set: "beams".into(), material: "Steel".into(), kind, formulation: Default::default(), reference_point: None },
        )
        .unwrap();
        m
    }

    fn on_circle(degrees: f64) -> V {
        let a = degrees.to_radians();
        [a.cos(), a.sin(), 0.0]
    }

    /// Tag elements 1, 2, … with the curves named, one after the other.
    fn drawn(mut m: Model, curves: &[&str]) -> Model {
        for (e, curve) in (1..).zip(curves).filter(|(_, c)| !c.is_empty()) {
            let tag = m.geometry_tag(&GeometryRef::new("Frame", Entity::Edge((*curve).into())).unwrap()).unwrap();
            m.tag_element(e, tag).unwrap();
        }
        m
    }

    /// The direction of element `label`'s cut at its `end`.
    fn across(m: &Model, label: u32, end: usize) -> V {
        let nodes = &m.element(label).unwrap().nodes;
        let p = |k: usize| m.node(nodes[k]).unwrap().xyz;
        let x = unit(add(p(1), -1.0, p(0))).unwrap();
        turned(x, beam_turns(m).get(&label).copied().unwrap_or_default()[end])
    }

    fn near(a: V, b: V) -> bool {
        a.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-12)
    }

    /// Chords of a circle, numbered either way: at each node both cuts hold the circle's radius and its normal.
    #[test]
    fn the_cuts_of_an_arc_stand_square_to_it() {
        let points: Vec<V> = (0..5).map(|k| on_circle(10.0 * f64::from(k))).collect();
        let up = [0.0, 0.0, 1.0];
        let m = beams(&points, &[([1, 2], up), ([3, 2], up), ([3, 4], up), ([5, 4], up)]);
        let turns = beam_turns(&m);
        assert_eq!(turns.len(), 4);
        for (label, w) in &turns {
            let nodes = m.element(*label).unwrap().nodes.clone();
            let p = |n: u32| m.node(n).unwrap().xyz;
            let x = unit(add(p(nodes[1]), -1.0, p(nodes[0]))).unwrap();
            for (n, w) in nodes.iter().zip(w) {
                if matches!(n, 1 | 5) {
                    assert_eq!(*w, [0.0; 3], "nothing goes on past the ends");
                    continue;
                }
                let tangent = turned(x, *w);
                assert!(dot(tangent, p(*n)).abs() < 1e-12, "{label} at {n}: {tangent:?}");
                assert!(near(turned(up, *w), up));
            }
        }
    }

    /// A sharp corner, a straight run and a beam that branches off turn no cut; where a curve goes on through a joint
    /// with other beams, its two do.
    #[test]
    fn corners_and_branches_keep_their_own_cuts() {
        let up = [0.0, 0.0, 1.0];
        let corner = beams(&[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], &[([1, 2], up), ([2, 3], up)]);
        assert!(beam_turns(&corner).is_empty());
        let straight = beams(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], &[([1, 2], up), ([3, 2], up)]);
        assert!(beam_turns(&straight).is_empty());
        let out = add(on_circle(10.0), 1.0, on_circle(10.0));
        let joint = beams(&[on_circle(0.0), on_circle(10.0), on_circle(20.0), out], &[([1, 2], up), ([2, 3], up), ([2, 4], up)]);
        assert_eq!(beam_turns(&joint).into_keys().collect::<Vec<_>>(), [1, 2]);
        let just = |degrees: f64| {
            let end = add([1.0, 0.0, 0.0], 1.0, on_circle(degrees));
            !beam_turns(&beams(&[[0.0; 3], [1.0, 0.0, 0.0], end], &[([1, 2], up), ([2, 3], up)])).is_empty()
        };
        assert_eq!([14.9, 15.1].map(just), [true, false]);
    }

    /// In space the two widths differ a little: both sides take the mean; sections a quarter turn apart keep theirs.
    #[test]
    fn both_sides_of_a_node_share_one_cut() {
        let points = [[0.0; 3], [1.0, 0.0, 0.0], [1.98, 0.15, 0.12]];
        let ends = |y: V| {
            let m = beams(&points, &[([1, 2], [0.0, 0.3, 1.0]), ([2, 3], y)]);
            let turns = beam_turns(&m);
            [(1u32, 1usize), (2, 0)].map(|(e, end)| {
                let nodes = &m.element(e).unwrap().nodes;
                let p = |k: usize| m.node(nodes[k]).unwrap().xyz;
                let x = unit(add(p(1), -1.0, p(0))).unwrap();
                let v = m.element(e).unwrap().beam_orientation.unwrap();
                let y = unit(add(v, -dot(v, x), x)).unwrap();
                [x, y].map(|a| turned(a, turns[&e][end]))
            })
        };
        let [a, b] = ends([0.0, 0.3, 1.0]);
        assert!(near(a[0], b[0]) && near(a[1], b[1]), "{a:?} {b:?}");
        let [a, b] = ends([0.0, 1.0, -0.3]);
        assert!(near(a[0], b[0]) && dot(a[1], b[1]).abs() < 0.05, "{a:?} {b:?}");
    }

    /// An arc of a sketch is one curve however coarse its elements, its two ends included: every cut holds the radius.
    #[test]
    fn a_sketched_arc_is_one_curve_at_any_division() {
        let up = [0.0, 0.0, 1.0];
        for step in [5.0, 40.0, 90.0, 120.0] {
            let points: Vec<V> = (0..4).map(|k| on_circle(step * f64::from(k) * if step == 120.0 { 0.999 } else { 1.0 })).collect();
            let m = drawn(beams(&points, &[([1, 2], up), ([3, 2], up), ([3, 4], up)]), &["a1"; 3]);
            for label in 1..=3 {
                let nodes = m.element(label).unwrap().nodes.clone();
                for (end, n) in nodes.iter().enumerate() {
                    let cut = across(&m, label, end);
                    assert!(dot(cut, m.node(*n).unwrap().xyz).abs() < 1e-9, "{step}: {label} at {n}: {cut:?}");
                }
            }
        }
    }

    /// An arc divided unevenly is the same arc: the cuts at its ends and between its elements hold the radius.
    #[test]
    fn an_unevenly_divided_arc_keeps_its_cuts() {
        let up = [0.0, 0.0, 1.0];
        for angles in [[0.0, 20.0, 120.0], [0.0, 100.0, 120.0], [0.0, 1.0, 15.0]] {
            let points = angles.map(on_circle);
            let m = drawn(beams(&points, &[([1, 2], up), ([3, 2], up)]), &["a1"; 2]);
            for label in 1..=2 {
                let nodes = m.element(label).unwrap().nodes.clone();
                for (end, n) in nodes.iter().enumerate() {
                    let cut = across(&m, label, end);
                    assert!(dot(cut, m.node(*n).unwrap().xyz).abs() < 1e-9, "{angles:?}: {label} at {n}: {cut:?}");
                }
            }
        }
    }

    /// Two lines of a sketch are two members, however little they turn at the joint; so are a line and a beam of no curve.
    #[test]
    fn a_low_ridge_of_two_lines_keeps_two_square_cuts() {
        let up = [0.0, 0.0, 1.0];
        let ridge = || beams(&[[0.0; 3], [1.0, 0.1, 0.0], [2.0, 0.0, 0.0]], &[([1, 2], up), ([2, 3], up)]);
        assert_eq!(beam_turns(&ridge()).len(), 2, "with no sketch to say so it is a curve");
        for curves in [["l1", "l2"], ["l1", ""]] {
            assert!(beam_turns(&drawn(ridge(), &curves)).is_empty(), "{curves:?}");
        }
        // The same line of each of two bodies is two lines.
        let mut m = ridge();
        for (e, body) in [(1, "Left"), (2, "Right")] {
            let tag = m.geometry_tag(&GeometryRef::new(body, Entity::Edge("l1".into())).unwrap()).unwrap();
            m.tag_element(e, tag).unwrap();
        }
        assert!(beam_turns(&m).is_empty());
    }

    /// A column that runs smoothly into an arc: the two curves end on one cut, with no rule about their angle.
    #[test]
    fn a_line_that_runs_into_an_arc_shares_its_cut() {
        let up = [0.0, 0.0, 1.0];
        let points = [[1.0, -1.0, 0.0], on_circle(0.0), on_circle(40.0), on_circle(80.0)];
        let m = drawn(beams(&points, &[([1, 2], up), ([2, 3], up), ([3, 4], up)]), &["l1", "a1", "a1"]);
        assert!(near(across(&m, 1, 1), [0.0, 1.0, 0.0]));
        assert!(near(across(&m, 2, 0), [0.0, 1.0, 0.0]), "{:?}", across(&m, 2, 0));
        assert!(near(across(&m, 2, 1), across(&m, 3, 0)));
        // A rafter that meets the arc's other end at an angle changes nothing of the arc's cut.
        let roof = [points[0], points[1], points[2], points[3], add(points[3], 1.0, [-1.0, 0.0, 0.0])];
        let with = drawn(beams(&roof, &[([1, 2], up), ([2, 3], up), ([3, 4], up), ([4, 5], up)]), &["l1", "a1", "a1", "l2"]);
        assert_eq!(beam_turns(&with), beam_turns(&m));
    }
}
