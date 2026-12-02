//! Bodies that their supports and joints leave free to move.
//!
//! A joint that slides holds less than a bond, and bodies that can still slide or turn have no
//! static solution: the stiffness of the assembly is singular, which says nothing on what is
//! wrong. A rigid motion strains nothing, so whether one is free is a matter of the supports
//! and the joints alone, and is seen to before the system is put together ([`free_motions`]),
//! with a refusal that names the bodies ([`left_free`]).
//!
//! A body is taken for one rigid piece. One whose surface encloses several pieces of material
//! that do not touch is not looked into: a piece of it that nothing holds is not found here,
//! and its system fails as singular, as it does for a body solved alone.

use std::collections::BTreeMap;

use super::{Joints, Part, broken};
use crate::cell::{self, Way};
use crate::dense;
use crate::gauss::gauss_legendre;
use crate::grid::{cross, dot, sub};
use crate::islands::Sets;
use crate::solve::Body;
use crate::{Error, Result};

/// What a restraint holds of M rigid motions: ∫ hᵢ · hⱼ over its area, hᵢ what it holds of
/// the displacement of motion i there (the components a support fixes, what is along the
/// normal for a joint that slides), and the area.
///
/// The integral is a sum over many points, and what is free is told from sums that cancel. So
/// every entry is a compensated sum (W. Kahan's: what an addition rounds off is taken off the
/// next term), which is the exact sum of its terms with each changed by no more than two
/// rounding errors, whatever their number N, and a term of the order of N ε² (D. Goldberg,
/// *What every computer scientist should know about floating-point arithmetic*, ACM Computing
/// Surveys 23(1):5–48, 1991, theorem 8; DOI 10.1145/103162.103163). A plain sum can lose N
/// rounding errors, and the bodies would seem the better held the finer their surfaces are.
/// The matrix is symmetric: the entries from the diagonal on are summed. The area is a plain
/// sum: it divides the restraint as a whole, which changes nothing in what the restraint
/// holds.
#[derive(Debug, Clone)]
struct Restraint<const M: usize> {
    sums: [[f64; M]; M],
    lost: [[f64; M]; M],
    area: f64,
}

impl<const M: usize> Restraint<M> {
    fn new() -> Self {
        Self { sums: [[0.0; M]; M], lost: [[0.0; M]; M], area: 0.0 }
    }

    /// A point of the restraint with its weight (an area), and what is held there of each
    /// motion.
    fn add(&mut self, weight: f64, held: &[[f64; 3]; M]) {
        self.area += weight;
        for (i, ((sums, lost), first)) in self.sums.iter_mut().zip(&mut self.lost).zip(held).enumerate() {
            for ((sum, lost), second) in sums.iter_mut().zip(lost).zip(held).skip(i) {
                let term = weight * dot(*first, *second) - *lost;
                let next = *sum + term;
                *lost = (next - *sum) - term;
                *sum = next;
            }
        }
    }

    /// Adds the restraint to the matrix `gram` of all the motions (n × n), its motion i being
    /// motion `place(i)` there: divided by its area, so that a small restraint counts as a
    /// large one does.
    fn add_to(&self, gram: &mut [f64], n: usize, place: impl Fn(usize) -> usize) {
        if !(self.area > 0.0) {
            return;
        }
        for i in 0..M {
            for j in 0..M {
                let value = self.sums.get(i.min(j)).and_then(|row| row.get(i.max(j)));
                if let (Some(value), Some(sum)) = (value, gram.get_mut(place(i) * n + place(j))) {
                    *sum += value / self.area;
                }
            }
        }
    }
}

/// A point that rigid motions are told about and the length their turns are scaled by: the
/// middle of a box and half its diagonal.
type Frame = ([f64; 3], f64);

/// The lowest and the highest corner of a box.
type Bounds = ([f64; 3], [f64; 3]);

/// The box around nothing.
const NOTHING: Bounds = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);

/// The box around two boxes.
fn around((lo, hi): Bounds, (low, high): Bounds) -> Bounds {
    ([0, 1, 2].map(|a| lo[a].min(low[a])), [0, 1, 2].map(|a| hi[a].max(high[a])))
}

/// The frame of a box: the origin and one for a box that has no size.
fn frame((lo, hi): Bounds) -> Frame {
    let reach = 0.5 * dot(sub(hi, lo), sub(hi, lo)).sqrt();
    if reach > 0.0 && reach.is_finite() { ([0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a])), reach) } else { ([0.0; 3], 1.0) }
}

/// The displacements at `x` of the six rigid motions of a frame: along each axis, and about
/// each axis through its point, by the angle that moves a point its length away as far as the
/// first three move every point.
fn rigid(x: [f64; 3], (centre, reach): Frame) -> [[f64; 3]; 6] {
    let arm = sub(x, centre).map(|c| c / reach);
    let [a, b, c] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    [a, b, c, cross(a, arm), cross(b, arm), cross(c, arm)]
}

/// A rigid motion of the bodies that nothing resists: of each body in turn, how the middle of
/// its box moves and how the body turns about that point, the turn a vector along its axis as
/// long as the displacement it gives a point half the box's diagonal away. The largest of all
/// the numbers is one.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Motion(Vec<([f64; 3], [f64; 3])>);

/// The rigid motions of the bodies that no support and no joint resists, as many as there are
/// independent ones. With any, the step has no static solution.
///
/// Bodies that a bond holds together where Γ has a triangle of theirs move as one: a group has
/// six rigid motions, and every restraint resists some of them: a support those that move its
/// face in a component it holds, a joint that slides those that move its two groups apart
/// across the face, along the normal of the triangle or of the surface the face is named with.
/// What a restraint holds of the motions is a positive semi-definite matrix ([`Restraint`]),
/// and the sum of them all has six rows a group. The motions it gives no energy are the free
/// ones ([`dense::null_space`]); a rigid motion strains nothing, so the stiffness of the bodies
/// has no part in it.
///
/// The supports are read from the bodies' surfaces and the joints from Γ as it was found, by a
/// rule of two points along each direction of a triangle, which is exact where the normal does
/// not change over the triangle (what is held of a rigid motion is then linear in the place,
/// and its square quadratic). Across a curved surface the normal changes from point to point
/// and no rule is exact: such a triangle is summed by its own rule ([`Way::AcrossSurface`]),
/// at the points where the system holds the two bodies to each other, so that what it holds
/// of the motions here is what it holds of them there. The turns are about the middle of a
/// group's box and scaled by half its diagonal, so that the six motions of a group move its
/// points by about as much.
///
/// What an entry of the sum may be off by, in rounding errors (half of ε each) of the largest
/// diagonal entry: two from the compensated sum, three from the products and the additions of
/// a term, one from its weight, one from the division by the area, and one for every restraint
/// that is summed (the terms of an entry are no larger together than the diagonal entries it
/// lies between). That is no more than 4 + the number of restraints, times ε. The restraints
/// and the rows are those of the whole assembly, also where it falls into parts that hold
/// nothing of each other.
pub(super) fn free_motions(parts: &[Part], bodies: &[Body], joints: &Joints) -> Result<Vec<Motion>> {
    let mut sets = Sets::new(parts.len());
    for (first, second, patch) in joints.held() {
        if matches!(patch.way, Way::Whole) {
            sets.join(first, second);
        }
    }
    // The group of each body, the groups in the order of their first bodies; the box of each
    // group, and the frame of each body.
    let mut group: Vec<usize> = Vec::with_capacity(parts.len());
    let mut boxes: Vec<Bounds> = Vec::new();
    let mut own: Vec<Frame> = Vec::with_capacity(parts.len());
    for (body, part) in parts.iter().enumerate() {
        let of_body = part.surface.points().iter().fold(NOTHING, |bounds, point| around(bounds, (*point, *point)));
        // A set is named by the first of its bodies, which has its place by now.
        let at = group.get(sets.find(body)).copied().unwrap_or(boxes.len());
        match boxes.get_mut(at) {
            Some(whole) => *whole = around(*whole, of_body),
            None => boxes.push(of_body),
        }
        group.push(at);
        own.push(frame(of_body));
    }
    let frames: Vec<Frame> = boxes.into_iter().map(frame).collect();
    let placed = |body: usize| -> Result<(usize, Frame)> {
        group.get(body).and_then(|at| Some((*at, *frames.get(*at)?))).ok_or_else(|| broken("a restraint names a missing body"))
    };
    let n = 6 * frames.len();
    let rule = gauss_legendre(2);
    let mut gram = vec![0.0; n * n];
    let mut restraints = 0usize;
    for (body, part) in parts.iter().enumerate() {
        let (at, about) = placed(body)?;
        // The components that are held of each face, and what that holds of the motions.
        let mut fixed: BTreeMap<u32, [bool; 3]> = BTreeMap::new();
        for support in part.supports {
            let held = fixed.entry(support.face).or_insert([false; 3]);
            *held = [0, 1, 2].map(|k| held[k] || support.fixed[k]);
        }
        let mut supports: BTreeMap<u32, Restraint<6>> = BTreeMap::new();
        let points = part.surface.points();
        for (triangle, face) in part.surface.triangles().iter().zip(part.surface.tri_face()) {
            let Some(fixed) = fixed.get(face).filter(|fixed| fixed.contains(&true)) else { continue };
            let [Some(a), Some(b), Some(c)] = triangle.map(|vertex| points.get(vertex as usize).copied()) else { continue };
            let held = supports.entry(*face).or_insert_with(Restraint::new);
            cell::triangle_points(&[a, b, c], &rule, |x, weight| {
                held.add(weight, &rigid(x, about).map(|motion| [0, 1, 2].map(|k| if fixed[k] { motion[k] } else { 0.0 })));
            });
        }
        for held in supports.values() {
            held.add_to(&mut gram, n, |i| 6 * at + i);
            restraints += 1;
        }
    }
    // What each two bodies that slide on each other hold of their groups one way: the motions
    // of the first one's group, then those of the second one's, which move the two apart the
    // other way.
    let mut between: BTreeMap<(usize, usize), Restraint<12>> = BTreeMap::new();
    // The rule of a triangle that slides across a curved surface, kept from one to the next.
    let mut round: Vec<(f64, f64)> = Vec::new();
    for (first, second, patch) in joints.held() {
        let ((at, about), (other, about_other)) = (placed(first)?, placed(second)?);
        // Within a group nothing moves apart.
        if at == other {
            continue;
        }
        let (surface, rule) = match &patch.way {
            Way::Whole => continue,
            Way::Across => (None, &rule),
            Way::AcrossSurface { surface, points } => {
                if round.len() != *points {
                    round = gauss_legendre(*points);
                }
                (Some(surface), &round)
            }
        };
        let Some(facet) = bodies.get(first).and_then(|body| body.normal(patch.piece.triangle)) else {
            return Err(broken("a patch names a missing triangle"));
        };
        let held = between.entry((first, second)).or_insert_with(Restraint::new);
        cell::triangle_points(&patch.piece.corners, rule, |x, weight| {
            let normal = surface.map_or(facet, |surface| surface.normal(x, facet));
            let (ours, theirs) = (rigid(x, about), rigid(x, about_other));
            held.add(weight, &std::array::from_fn(|i| [dot(if i < 6 { ours[i] } else { theirs[i - 6].map(|c| -c) }, normal), 0.0, 0.0]));
        });
    }
    for ((first, second), held) in &between {
        let ((at, _), (other, _)) = (placed(*first)?, placed(*second)?);
        held.add_to(&mut gram, n, |i| if i < 6 { 6 * at + i } else { 6 * other + i - 6 });
        restraints += 1;
    }
    let off = (4.0 + restraints as f64) * f64::EPSILON;
    let free = dense::null_space(&gram, n, off).ok_or_else(|| broken("what holds the bodies is no numbers"))?;
    let mut motions = Vec::with_capacity(free.len());
    for vector in free {
        // The motion of each body from that of its group: the same turn, and what the turn
        // moves the middle of the body's box by.
        let (of_groups, _) = vector.as_chunks::<6>();
        let mut of_bodies = Vec::with_capacity(parts.len());
        for (at, (middle, reach)) in group.iter().zip(&own) {
            let (Some(&[x, y, z, about_x, about_y, about_z]), Some((centre, whole))) = (of_groups.get(*at), frames.get(*at)) else {
                return Err(broken("a free motion lacks a group"));
            };
            let turn = [about_x, about_y, about_z];
            let carried = cross(turn, sub(*middle, *centre).map(|c| c / whole));
            of_bodies.push(([x + carried[0], y + carried[1], z + carried[2]], turn.map(|c| c * (reach / whole))));
        }
        // The largest number of the motion is one.
        let numbers = of_bodies.iter().flat_map(|(slide, turn)| slide.iter().chain(turn));
        // A number that is none is taken for the largest, and refused with it.
        let most = numbers.copied().fold(0.0f64, |most, x| if x.abs() > most.abs() || x.is_nan() { x } else { most });
        if !(most != 0.0 && most.is_finite()) {
            return Err(broken("a free motion is no motion"));
        }
        motions.push(Motion(of_bodies.into_iter().map(|(slide, turn)| (slide.map(|c| c / most), turn.map(|c| c / most))).collect()));
    }
    Ok(motions)
}

/// Bodies that a refusal names, at most: the others are counted.
const NAMED: usize = 8;

/// What a step with bodies that can still move is refused with: how many of their motions are
/// free, the bodies that move in any of them, and the first of the motions body by body, to
/// three decimals (a body that does not move to that many is left out; of many bodies the
/// first [`NAMED`] are told and the others counted).
pub(super) fn left_free(motions: &[Motion]) -> Option<Error> {
    let Motion(first) = motions.first()?;
    let shown = |vector: [f64; 3]| {
        let text = format!("({:.3}, {:.3}, {:.3})", vector[0], vector[1], vector[2]).replace("-0.000", "0.000");
        (text != "(0.000, 0.000, 0.000)").then_some(text)
    };
    let listed = |all: Vec<String>, between: &str, more: &str| {
        let left = all.len().saturating_sub(NAMED);
        let told = all.into_iter().take(NAMED).collect::<Vec<_>>().join(between);
        if left > 0 { format!("{told}{more} {left} more") } else { told }
    };
    let moves = |body: usize| motions.iter().any(|Motion(of)| of.get(body).is_some_and(|(slide, turn)| shown(*slide).or(shown(*turn)).is_some()));
    let moving: Vec<String> = (0..first.len()).filter(|body| moves(*body)).map(|body| body.to_string()).collect();
    let how: Vec<String> = (first.iter().enumerate())
        .filter_map(|(body, (slide, turn))| match (shown(*slide), shown(*turn)) {
            (Some(slide), Some(turn)) => Some(format!("body {body} slides along {slide} and turns about {turn}")),
            (Some(slide), None) => Some(format!("body {body} slides along {slide}")),
            (None, Some(turn)) => Some(format!("body {body} turns about {turn}")),
            (None, None) => None,
        })
        .collect();
    Some(Error::Invalid(format!(
        "the supports and the joints leave the bodies {} of their rigid motions, so the step has no static solution. Bodies that can move: {}. \
         In one of the motions {}. Hold every body so that it can neither slide nor turn",
        motions.len(),
        listed(moving, ", ", " and"),
        listed(how, "; ", "; and")
    )))
}

#[cfg(test)]
mod tests {
    use fieldcraft_mesh::surface::BoundarySurface;
    use fieldcraft_solver::Limits;

    use super::super::tests::block;
    use super::super::{Bond, CAPS, Pair, joints, prepared, ties};
    use super::*;
    use crate::cell::{Curved, Grip, Hold};
    use crate::grid::Piece;
    use crate::solve::{ISLAND_NUMBERS, Material, Options, Round, Support};

    /// Blocks from corner to corner, each with its supports, joined by `bonds`: on their grids,
    /// with Γ of the joints between them.
    fn assembled(blocks: &[[[f64; 3]; 2]], supports: &[&[Support]], bonds: &[Bond], then: impl FnOnce(&[Part], &[Body], &Joints)) {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let surfaces: Vec<BoundarySurface> = blocks.iter().map(|[lo, hi]| block(*lo, *hi)).collect();
        let options = Options { degree: 1, depth: 1, ..Options::new(0.25) };
        let parts: Vec<Part> = (surfaces.iter().zip(supports))
            .map(|(surface, &supports)| Part { surface, material: steel, supports, loads: &[], options, curved: &[] })
            .collect();
        let ties = ties(&parts, bonds).unwrap();
        let lames = vec![steel.lame().unwrap(); parts.len()];
        let mut rounds: Vec<Round> = parts.iter().map(|_| Round::default()).collect();
        let fictitious = vec![options.fictitious; parts.len()];
        let bodies = prepared(&parts, &lames, &ties, &fictitious, &mut rounds, &Limits::default(), None, ISLAND_NUMBERS).unwrap();
        let (joints, _) = joints(&bodies, &ties, CAPS).unwrap();
        then(&parts, &bodies, &joints);
    }

    /// What `motion` moves the point `x` of the body in the box `block` by: the middle of the
    /// box as the motion says, and the turn about it.
    fn moved(motion: &Motion, body: usize, block: &[[f64; 3]; 2], x: [f64; 3]) -> [f64; 3] {
        let [lo, hi] = *block;
        let (middle, reach) = ([0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a])), 0.5 * dot(sub(hi, lo), sub(hi, lo)).sqrt());
        let (slide, turn) = motion.0[body];
        let turned = cross(turn, sub(x, middle).map(|c| c / reach));
        [0, 1, 2].map(|k| slide[k] + turned[k])
    }

    /// What is left of a motion where something holds: the most a support's face moves in a
    /// component the support fixes, and the most two bodies move apart at a corner of a
    /// triangle of Γ, wholly where they are bonded and across the face where they slide.
    fn held_back(motion: &Motion, blocks: &[[[f64; 3]; 2]], parts: &[Part], bodies: &[Body], joints: &Joints) -> f64 {
        let mut most = 0.0f64;
        for (body, part) in parts.iter().enumerate() {
            for support in part.supports {
                for (triangle, face) in part.surface.triangles().iter().zip(part.surface.tri_face()) {
                    for vertex in triangle.iter().filter(|_| *face == support.face) {
                        let u = moved(motion, body, &blocks[body], part.surface.points()[*vertex as usize]);
                        most = (0..3).filter(|k| support.fixed[*k]).fold(most, |most, k| most.max(u[k].abs()));
                    }
                }
            }
        }
        for (first, second, patch) in joints.held() {
            let facet = bodies[first].normal(patch.piece.triangle).unwrap();
            for x in patch.piece.corners {
                let apart = sub(moved(motion, first, &blocks[first], x), moved(motion, second, &blocks[second], x));
                most = match &patch.way {
                    Way::Whole => apart.iter().fold(most, |most, c| most.max(c.abs())),
                    Way::Across => most.max(dot(apart, facet).abs()),
                    Way::AcrossSurface { surface, .. } => most.max(dot(apart, surface.normal(x, facet)).abs()),
                };
            }
        }
        most
    }

    fn slide(face: u32, axis: usize) -> Support {
        Support { face, fixed: std::array::from_fn(|k| k == axis), value: [0.0; 3] }
    }

    const FIXED: Support = Support { face: 0, fixed: [true; 3], value: [0.0; 3] };
    const STILL: ([f64; 3], [f64; 3]) = ([0.0; 3], [0.0; 3]);

    fn near(found: &([f64; 3], [f64; 3]), wanted: &([f64; 3], [f64; 3])) -> bool {
        (0..3).all(|k| (found.0[k] - wanted.0[k]).abs() < 1e-12 && (found.1[k] - wanted.1[k]).abs() < 1e-12)
    }

    /// How many rigid motions supports and a joint leave two blocks that touch across x, the
    /// second as large as the first or larger and shifted. A plane that slides leaves the two
    /// ways along it and the turn about its normal; a support of one component on a face takes
    /// the way along it and the turns that move the face along it. Bonded, the two are one
    /// body. Whatever is left moves nothing where something holds.
    #[test]
    fn what_supports_and_joints_leave_bodies_free_in() {
        let cases: [([&[Support]; 2], Grip, usize); 10] = [
            // The first block is held whole.
            ([&[FIXED], &[]], Grip::Bonded, 0),
            ([&[FIXED], &[]], Grip::Sliding, 3),
            ([&[FIXED], &[slide(2, 1)]], Grip::Sliding, 1),
            ([&[FIXED], &[slide(2, 1), slide(4, 2)]], Grip::Sliding, 0),
            // Held across its far face alone, it slides along the face and turns about x: the
            // second with it when bonded, and as it likes along the joint when sliding.
            ([&[slide(0, 0)], &[]], Grip::Bonded, 3),
            ([&[slide(0, 0)], &[]], Grip::Sliding, 6),
            // Held along y on a second face as well, it still slides along z.
            ([&[slide(0, 0), slide(2, 1)], &[]], Grip::Bonded, 1),
            ([&[slide(0, 0), slide(2, 1)], &[]], Grip::Sliding, 4),
            // Only the second is held, and holds the first through the joint.
            ([&[], &[Support { face: 1, ..FIXED }]], Grip::Bonded, 0),
            ([&[], &[Support { face: 1, ..FIXED }]], Grip::Sliding, 3),
        ];
        let first = [[0.0; 3], [0.25; 3]];
        for second in [[[0.25, 0.0, 0.0], [0.5, 0.25, 0.25]], [[0.25, -0.05, -0.1], [0.65, 0.3, 0.35]]] {
            for (supports, grip, expected) in cases {
                let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip };
                assembled(&[first, second], &supports, std::slice::from_ref(&bond), |parts, bodies, joints| {
                    let free = free_motions(parts, bodies, joints).unwrap();
                    assert_eq!(free.len(), expected, "{supports:?}, {grip:?}: {free:?}");
                    for motion in &free {
                        let left = held_back(motion, &[first, second], parts, bodies, joints);
                        assert!(left < 1e-12, "{supports:?}, {grip:?}: {left:.2e} is left of {motion:?}");
                    }
                    assert_eq!(left_free(&free).is_some(), expected > 0);
                });
            }
        }
    }

    /// The motions themselves. A cube that slides on one that is held: along y, along z and
    /// about x, with the held one still. Held along y on its face at y = 0 as well: along z.
    /// And two cubes bonded into one body that is held across its face at x = 0 alone: the
    /// same three, of both cubes alike (the turn is about the line through both middles).
    #[test]
    fn the_motions_that_are_left_free() {
        let blocks = [[[0.0; 3], [0.25; 3]], [[0.25, 0.0, 0.0], [0.5, 0.25, 0.25]]];
        let (along_y, along_z, about_x) = (([0.0, 1.0, 0.0], [0.0; 3]), ([0.0, 0.0, 1.0], [0.0; 3]), ([0.0; 3], [1.0, 0.0, 0.0]));
        let cases: [(&[Support], &[([f64; 3], [f64; 3])]); 2] = [(&[], &[along_y, along_z, about_x]), (&[slide(2, 1)], &[along_z])];
        for (on_second, expected) in cases {
            let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Sliding };
            assembled(&blocks, &[&[FIXED], on_second], std::slice::from_ref(&bond), |parts, bodies, joints| {
                let free = free_motions(parts, bodies, joints).unwrap();
                assert_eq!(free.len(), expected.len(), "{free:?}");
                for wanted in expected {
                    assert!(free.iter().any(|Motion(of)| near(&of[0], &STILL) && near(&of[1], wanted)), "{on_second:?}: {free:?}");
                }
            });
        }
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Bonded };
        assembled(&blocks, &[&[slide(0, 0)], &[]], std::slice::from_ref(&bond), |parts, bodies, joints| {
            let free = free_motions(parts, bodies, joints).unwrap();
            assert_eq!(free.len(), 3, "{free:?}");
            for wanted in [along_y, along_z, about_x] {
                assert!(free.iter().any(|Motion(of)| near(&of[0], &wanted) && near(&of[1], &wanted)), "{free:?}");
            }
        });
    }

    /// Four blocks in a row: the first held, the second sliding on it, the third bonded to the
    /// second and the fourth to the third. The three that are bonded slide and turn on the
    /// first as one body: three motions, in which the third and the fourth go where the second
    /// takes them.
    #[test]
    fn bodies_that_are_bonded_move_as_one() {
        let blocks = [
            [[0.0; 3], [0.25; 3]],
            [[0.25, 0.0, 0.0], [0.5, 0.25, 0.25]],
            [[0.5, 0.05, -0.1], [0.9, 0.3, 0.2]],
            [[0.9, 0.1, -0.05], [1.1, 0.3, 0.2]],
        ];
        let bonds = [
            Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Sliding },
            Bond { first: (2, vec![0]), second: (1, vec![1]), tolerance: 1e-9, grip: Grip::Bonded },
            Bond { first: (2, vec![1]), second: (3, vec![0]), tolerance: 1e-9, grip: Grip::Bonded },
        ];
        assembled(&blocks, &[&[FIXED], &[], &[], &[]], &bonds, |parts, bodies, joints| {
            let free = free_motions(parts, bodies, joints).unwrap();
            assert_eq!(free.len(), 3, "{free:?}");
            for motion in &free {
                assert!(near(&motion.0[0], &STILL), "{motion:?}");
                let left = held_back(motion, &blocks, parts, bodies, joints);
                assert!(left < 1e-12, "{left:.2e} is left of {motion:?}");
            }
            // One of them turns the three about x, and the middles of the third and the
            // fourth, which are off the second's, move with the turn.
            let turns = |of: &([f64; 3], [f64; 3])| of.1[0].abs() > 0.1;
            let carried = |of: &([f64; 3], [f64; 3])| turns(of) && dot(of.0, of.0) > 1e-4;
            assert!(free.iter().any(|Motion(of)| turns(&of[1]) && carried(&of[2]) && carried(&of[3])), "{free:?}");
            let Some(Error::Invalid(refusal)) = left_free(&free) else { panic!("{free:?}") };
            assert!(
                refusal.contains("leave the bodies 3 of their rigid motions") && refusal.contains("Bodies that can move: 1, 2, 3. "),
                "{refusal}"
            );
        });
    }

    /// The triangles of a patch of a surface, `across` by `along` squares of it cut in two: Γ
    /// of one pair of elements made by hand, held across `surface`.
    fn patch_of(surface: Curved, (across, along): (usize, usize), on: impl Fn(f64, f64) -> [f64; 3]) -> Joints {
        let mut patches = Vec::new();
        for i in 0..across {
            for j in 0..along {
                let (from, to) = (i as f64 / across as f64, (i + 1) as f64 / across as f64);
                let (low, high) = (j as f64 / along as f64, (j + 1) as f64 / along as f64);
                for corners in [[on(from, low), on(to, low), on(from, high)], [on(to, low), on(to, high), on(from, high)]] {
                    patches.push(Hold { piece: Piece { corners, triangle: 0 }, way: Way::AcrossSurface { surface, points: 4 } });
                }
            }
        }
        Joints { pairs: vec![Pair { first: (0, 0), second: (1, 0), patches: 0..patches.len() }], patches }
    }

    /// A body held across a cylinder whose axis is inclined to every axis and passes its box
    /// by: it slides along that axis and turns about it, and each of the two is a turn about
    /// the middle of the box together with a displacement of it, found from sums that cancel.
    /// Γ is made by hand, of forty-two thousand triangles with their corners on the cylinder:
    /// a plain sum over their points is off by more than what tells a free motion from a held
    /// one, and finds the turn held.
    #[test]
    fn a_body_on_a_cylinder_slides_along_its_axis_and_turns_about_it() {
        let (origin, axis, radius) = ([0.1, -0.2, 0.0], [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0], 0.3);
        let (across, other) = ([2.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0], [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0]);
        let out = |angle: f64| [0, 1, 2].map(|k| libm::cos(angle) * across[k] + libm::sin(angle) * other[k]);
        let on = |angle: f64, along: f64| -> [f64; 3] { [0, 1, 2].map(|k| origin[k] + along * axis[k] + radius * out(angle)[k]) };
        let blocks = [[[0.0; 3], [0.25; 3]], [[0.25, 0.0, 0.0], [0.5, 0.25, 0.25]]];
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Sliding };
        assembled(&blocks, &[&[FIXED], &[]], std::slice::from_ref(&bond), |parts, bodies, _| {
            let joints = patch_of(Curved::Cylinder { origin, axis }, (300, 70), |s, t| on(2.0 * s, 0.2 * t));
            let free = free_motions(parts, bodies, &joints).unwrap();
            assert_eq!(free.len(), 2, "{free:?}");
            for motion in &free {
                assert!(near(&motion.0[0], &STILL), "{free:?}");
                let left = held_back(motion, &blocks, parts, bodies, &joints);
                assert!(left < 1e-11, "{left:.2e} is left of {motion:?}");
                // The turn is about the cylinder's axis, and nothing moves across the cylinder.
                assert!(cross(motion.0[1].1, axis).iter().all(|x| x.abs() < 1e-11), "{free:?}");
                for (angle, along) in [(0.0, 0.0), (0.7, 0.13), (1.9, 0.05), (4.0, -0.3)] {
                    let x = on(angle, along);
                    assert!(dot(moved(motion, 1, &blocks[1], x), out(angle)).abs() < 1e-11, "{free:?} at {x:?}");
                }
            }
            assert!(free.iter().any(|Motion(of)| dot(of[1].1, of[1].1) > 0.01), "{free:?}");
            let Some(Error::Invalid(refusal)) = left_free(&free) else { panic!("{free:?}") };
            assert!(
                refusal.contains("leave the bodies 2 of their rigid motions")
                    && refusal.contains("Bodies that can move: 1. In one of the motions body 1 "),
                "{refusal}"
            );
        });
    }

    /// A body held across a sphere whose centre is off the middle of its box turns about that
    /// centre every way and slides no way: three motions, none of which moves the centre or
    /// anything across the sphere.
    #[test]
    fn a_body_on_a_sphere_turns_about_its_centre() {
        let (centre, radius) = ([0.1, -0.2, 0.05], 0.3);
        let on = |polar: f64, around: f64| -> [f64; 3] {
            let level = radius * libm::sin(polar);
            [centre[0] + level * libm::cos(around), centre[1] + level * libm::sin(around), centre[2] + radius * libm::cos(polar)]
        };
        let blocks = [[[0.0; 3], [0.25; 3]], [[0.25, 0.0, 0.0], [0.5, 0.25, 0.25]]];
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Sliding };
        assembled(&blocks, &[&[FIXED], &[]], std::slice::from_ref(&bond), |parts, bodies, _| {
            let joints = patch_of(Curved::Sphere { centre }, (40, 40), |s, t| on(0.3 + 1.2 * s, 1.5 * t));
            let free = free_motions(parts, bodies, &joints).unwrap();
            assert_eq!(free.len(), 3, "{free:?}");
            for motion in &free {
                assert!(near(&motion.0[0], &STILL), "{free:?}");
                let left = held_back(motion, &blocks, parts, bodies, &joints);
                assert!(left < 1e-11, "{left:.2e} is left of {motion:?}");
                assert!(moved(motion, 1, &blocks[1], centre).iter().all(|c| c.abs() < 1e-11), "{free:?}");
                for (polar, around) in [(0.2, 0.0), (0.9, 1.3), (2.0, 4.0)] {
                    let x = on(polar, around);
                    assert!(dot(moved(motion, 1, &blocks[1], x), sub(x, centre)).abs() < 1e-11, "{free:?} at {x:?}");
                }
            }
        });
    }

    /// A body held across one triangle of a cone, over which the normal turns, is left the
    /// turn about the cone's axis and nothing else: the triangle is summed by its own rule, as
    /// the system sums it. Two points each way are four places, which hold four motions of
    /// the six, and a triangle whose rule that is leaves a second motion.
    #[test]
    fn one_triangle_of_a_cone_is_summed_by_its_own_rule() {
        let (apex, axis, half_angle) = ([0.1, -0.2, 0.05], [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0], 0.4);
        let (across, other) = ([2.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0], [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0]);
        let on = |angle: f64, along: f64| -> [f64; 3] {
            let (out, up) = (along * libm::tan(half_angle) * libm::cos(angle), along * libm::tan(half_angle) * libm::sin(angle));
            [0, 1, 2].map(|k| apex[k] + along * axis[k] + out * across[k] + up * other[k])
        };
        let blocks = [[[0.0; 3], [0.25; 3]], [[0.25, 0.0, 0.0], [0.5, 0.25, 0.25]]];
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Sliding };
        assembled(&blocks, &[&[FIXED], &[]], std::slice::from_ref(&bond), |parts, bodies, _| {
            let free = |points: usize| {
                let piece = Piece { corners: [on(0.0, 0.3), on(0.9, 0.3), on(0.4, 0.6)], triangle: 0 };
                let way = Way::AcrossSurface { surface: Curved::Cone { apex, axis, half_angle }, points };
                let joints = Joints { pairs: vec![Pair { first: (0, 0), second: (1, 0), patches: 0..1 }], patches: vec![Hold { piece, way }] };
                free_motions(parts, bodies, &joints).unwrap()
            };
            let left = free(4);
            assert_eq!(left.len(), 1, "{left:?}");
            let motion = &left[0];
            assert!(near(&motion.0[0], &STILL), "{motion:?}");
            assert!(dot(motion.0[1].1, motion.0[1].1) > 0.01, "{motion:?}");
            assert!(cross(motion.0[1].1, axis).iter().all(|x| x.abs() < 1e-11), "{motion:?}");
            assert!(moved(motion, 1, &blocks[1], apex).iter().all(|c| c.abs() < 1e-11), "{motion:?}");
            assert_eq!(free(2).len(), 2);
        });
    }

    /// The refusal says how many motions are free, names every body that moves in any of them
    /// and tells the first of them, leaving out what does not move to three decimals; of many
    /// bodies it names the first eight and counts the others.
    #[test]
    fn the_refusal_of_bodies_left_free_says_how_they_move() {
        assert!(left_free(&[]).is_none());
        let motions = [
            Motion(vec![STILL, ([0.0, -0.0001, 0.5], [0.0, 0.0, 1.0]), ([0.0002, 0.0, 0.0], [-0.25, 0.0, 0.0]), STILL, STILL]),
            Motion(vec![STILL, STILL, STILL, STILL, ([1.0, 0.0, 0.0], [0.0; 3])]),
        ];
        let Some(Error::Invalid(refusal)) = left_free(&motions) else { panic!() };
        assert!(
            refusal.contains(
                "leave the bodies 2 of their rigid motions, so the step has no static solution. Bodies that can move: 1, 2, 4. In one of the \
                 motions body 1 slides along (0.000, 0.000, 0.500) and turns about (0.000, 0.000, 1.000); body 2 turns about (-0.250, 0.000, \
                 0.000). Hold every body"
            ),
            "{refusal}"
        );
        let along_x = ([1.0, 0.0, 0.0], [0.0; 3]);
        let Some(Error::Invalid(refusal)) = left_free(&[Motion(vec![along_x; 11])]) else { panic!() };
        assert!(refusal.contains("Bodies that can move: 0, 1, 2, 3, 4, 5, 6, 7 and 3 more. In one of the motions body 0 slides"), "{refusal}");
        assert!(refusal.contains("; body 7 slides along (1.000, 0.000, 0.000); and 3 more. Hold every body"), "{refusal}");
    }
}
