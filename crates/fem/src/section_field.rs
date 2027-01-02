//! The stress over a beam section of any shape, from the unit stresses solved on a mesh of it
//! (`fieldcraft_solver::section`): at any point, and the largest in the section.
//!
//! **Normal stress.** Plane sections stay plane, so σ = a + b y + c z about the centroid, with
//! N = ∫ σ dA, M_y = ∫ σ z dA and M_z = −∫ σ y dA as in [`crate::beam`]. For any axes
//! (W. D. Pilkey, *Analysis and Design of Elastic Beams: Computational Methods*, Wiley 2002, ch. 1)
//!
//! σ = N/A + ((M_y I_z + M_z I_yz) z − (M_z I_y + M_y I_yz) y) / D, D = I_y I_z − I_yz².
//!
//! It is linear, so its largest and smallest values are at corners of the outline's convex hull.
//!
//! **Shear stress** (τ_xy, τ_xz): Saint-Venant's flexure by V_y and V_z and his torsion by T, each
//! solved for a unit force and superposed. Poisson's ratio enters the flexure through one factor,
//! n = ν / (2 (1 + ν)), so one solution serves every material. T is the torque about the shear
//! centre, and V_y and V_z act through it.
//!
//! **Von Mises.** √(σ² + 3 (τ_xy² + τ_xz²)), the other stresses of a beam being zero. The largest is
//! looked for at every node, inside the section too: in a solid section shear may peak there.
//! Between nodes the shear is taken linear, so nothing in a triangle exceeds its corners.
//!
//! **Sharp re-entrant corners.** At a corner that turns into the material the elastic shear stress has no
//! limit: near it the stress grows as r^(π/θ − 1), θ > π the angle the material fills (M. L. Williams,
//! *Stress singularities resulting from various boundary conditions in angular corners of plates in
//! extension*, J. Appl. Mech. 19:526–528, 1952, for plates; for Saint-Venant's problems, where the stress is
//! the gradient of a potential, the exponent is that of Laplace's equation in a wedge). A number read there
//! tells the size of the elements, not the strength of the section, whose corner has some
//! radius. So the shear within [`ZONE`] of a wall's thickness from such a corner is left out, and what is
//! taken there is the shear at the zone's edge: the same distance at which the recommendations for
//! welded joints read the stress of a plate beside a notch, whose own influence has practically
//! ended there (A. F. Hobbacher, *Recommendations for Fatigue Design of Welded Joints and Components*,
//! International Institute of Welding, IIW-1823-07, 2008, §2.2.3.3). They say it of a weld toe on a plate; here it is
//! applied to a section's corner. The wall is the thinner of the two that meet there, which leaves
//! out the least, or the shorter of the corner's two sides, each up to the next corner, where that is less: round a
//! hole smaller than the walls are thick, zones as wide as the walls ask would meet and hide the stress the whole hole
//! raises. Where another side of the outline is nearer still through the material, as a hole's beside the corner, it is
//! the distance to that. Those two limits are FieldCraft's own. [`SectionField::zones`] lists the zones: whoever reports a stress says they
//! were left out.
//! A corner is sharp from a turn of [`CORNER_TURN`] on. A rounded one, whose sides turn less each, is part of the
//! shape, and the stress it raises is kept.
//!
//! **What it leaves out:** the stress raised at those corners, the normal stress of restrained warping, and what
//! a joint, a hole or a load does near itself.

use std::sync::Arc;

use fieldcraft_model::outline::Geometric;

use crate::beam::BeamForces;
use crate::{Error, Result};

/// The radius of the zone left out round a sharp re-entrant corner, as a share of the thinner wall there, of the shorter
/// side or of the distance to any other side, whichever is least.
pub const ZONE: f64 = 0.4;
/// The turn (radians) between two sides of an outline that makes a corner of them: the planar mesher's.
pub const CORNER_TURN: f64 = std::f64::consts::FRAC_PI_6;
/// Most sharp re-entrant corners of one outline: each is compared with every side and every node.
pub const MAX_CORNERS: usize = 500;

/// Room for rounding in a turn (radians), and in where a ray meets a side (a share of the side).
const ROUND_OFF: f64 = 1e-9; // unit-factors: an angle and a share
/// How far outside a triangle, as a share of it, a point still counts as on it.
const ON: f64 = 1e-6; // unit-factors: a share of a triangle
/// Most cells along one side of the grid the triangles are found by.
const CELLS: f64 = 2000.0;

/// Shear stresses per unit force: τ_xy and τ_xz, each of V_y, V_z and T.
pub type Unit = [[f64; 3]; 2];

/// The unit shear stresses at a node of the section's mesh: `base` + n `anticlastic`, n = ν / (2 (1 + ν)).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NodeStress {
    /// (y, z) from the centroid.
    pub at: [f64; 2],
    pub base: Unit,
    /// τ_xy and τ_xz, each of V_y and V_z.
    pub anticlastic: [[f64; 2]; 2],
}

/// Where the shear stress is left out: round a sharp re-entrant corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Zone {
    pub corner: [f64; 2],
    pub radius: f64,
}

/// The unit stresses over a section, for any material.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionField {
    geometric: Geometric,
    /// Those in a zone carry the stress of its edge.
    nodes: Vec<NodeStress>,
    /// Three nodes each, counterclockwise.
    triangles: Vec<[u32; 3]>,
    zones: Vec<Zone>,
    /// The share of the area in them.
    left_out: f64,
    /// The outline's convex hull.
    hull: Vec<[f64; 2]>,
    grid: Grid,
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn minus(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    libm::hypot(a[0] - b[0], a[1] - b[1])
}

impl SectionField {
    /// The field on `triangles` of `nodes` in the section bounded by `loops` (the outer one counterclockwise, the holes
    /// clockwise), all from the centroid, whose properties are `geometric`.
    pub fn new(geometric: Geometric, loops: &[Vec<[f64; 2]>], nodes: Vec<NodeStress>, triangles: Vec<[u32; 3]>) -> Result<SectionField> {
        let finite = |n: &NodeStress| n.at.iter().chain(n.base.iter().flatten()).chain(n.anticlastic.iter().flatten()).all(|v| v.is_finite());
        if !nodes.iter().all(finite) {
            return Err(Error::Invalid("the section's stresses must be finite numbers".into()));
        }
        if triangles.iter().flatten().any(|v| *v as usize >= nodes.len()) {
            return Err(Error::Invalid("a triangle of the section names a node it does not have".into()));
        }
        let zones = zones(loops)?;
        let left_out = share_in(&zones, &nodes, &triangles);
        let grid = Grid::new(&nodes, &triangles)?;
        let nodes = without_peaks(nodes, &triangles, &grid, &zones)?;
        let hull = hull(loops.first().map(Vec::as_slice).unwrap_or_default());
        Ok(SectionField { geometric, nodes, triangles, zones, left_out, hull, grid })
    }

    /// The zones the shear stress is left out of.
    pub fn zones(&self) -> &[Zone] {
        &self.zones
    }

    /// The share of the section's area the zones cover, to about an element.
    pub fn left_out(&self) -> f64 {
        self.left_out
    }

    /// The stresses in a section of a material with this Poisson's ratio.
    pub fn with_poisson(self: &Arc<Self>, poisson: f64) -> SectionStress {
        let n = 0.5 * poisson / (1.0 + poisson);
        let points: Arc<[Point]> = self
            .nodes
            .iter()
            .map(|p| {
                let along = |d: usize| {
                    let ([vy, vz, t], [ay, az]) = (p.base[d], p.anticlastic[d]);
                    [vy + n * ay, vz + n * az, t]
                };
                Point { at: p.at, shear: [along(0), along(1)] }
            })
            .collect();
        let largest = |k: usize| points.iter().map(|p| libm::hypot(p.shear[0][k], p.shear[1][k])).fold(0.0, f64::max);
        SectionStress { peaks: [largest(0), largest(1), largest(2)], field: self.clone(), poisson, points }
    }
}

/// A node with its shear stresses per unit force.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Point {
    at: [f64; 2],
    shear: Unit,
}

/// A stress and the point (y, z) of the section it acts at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Found {
    pub stress: f64,
    pub at: [f64; 2],
}

/// The stresses over a section of one material, under section forces N, V_y, V_z, T, M_y, M_z.
#[derive(Debug, Clone)]
pub struct SectionStress {
    field: Arc<SectionField>,
    poisson: f64,
    points: Arc<[Point]>,
    /// The largest shear stress of a unit V_y, V_z and T.
    peaks: [f64; 3],
}

/// Of one material on one field, the rest following from those: most are one field shared, known without comparing its nodes.
impl PartialEq for SectionStress {
    fn eq(&self, other: &SectionStress) -> bool {
        self.poisson == other.poisson && (Arc::ptr_eq(&self.field, &other.field) || self.field == other.field)
    }
}

impl SectionStress {
    /// The field it is of.
    pub fn field(&self) -> &SectionField {
        &self.field
    }

    /// The largest shear stress of a unit V_y, of a unit V_z and of a unit T, outside the zones.
    pub fn unit_peaks(&self) -> [f64; 3] {
        self.peaks
    }

    /// (a, b, c) of σ = a + b y + c z.
    fn plane(&self, [n, _, _, _, my, mz]: [f64; 6]) -> [f64; 3] {
        let Geometric { area, iy, iz, iyz, .. } = self.field.geometric;
        let d = iy * iz - iyz * iyz;
        [n / area, -(mz * iy + my * iyz) / d, (my * iz + mz * iyz) / d]
    }

    /// The normal stress at (y, z).
    pub fn normal(&self, forces: [f64; 6], at: [f64; 2]) -> f64 {
        on(self.plane(forces), at)
    }

    /// The shear stresses τ_xy and τ_xz at (y, z), those of the zone's edge in a zone.
    pub fn shear(&self, forces: [f64; 6], at: [f64; 2]) -> [f64; 2] {
        let corners = self.field.grid.find(&self.field.nodes, &self.field.triangles, at);
        corners.iter().fold([0.0; 2], |sum, &(node, share)| {
            let [y, z] = self.points.get(node).map(|p| sheared(&p.shear, forces)).unwrap_or_default();
            [sum[0] + share * y, sum[1] + share * z]
        })
    }

    /// Von Mises' equivalent stress at (y, z).
    pub fn von_mises(&self, forces: [f64; 6], at: [f64; 2]) -> f64 {
        equivalent(self.normal(forces, at), self.shear(forces, at))
    }

    /// The largest equivalent stress in the section and the smallest at its nodes.
    pub fn equivalents(&self, forces: [f64; 6]) -> [Found; 2] {
        let plane = self.plane(forces);
        let mut best = [f64::NEG_INFINITY, f64::INFINITY].map(|stress| Found { stress, at: [0.0; 2] });
        for p in self.points.iter() {
            let found = Found { stress: equivalent(on(plane, p.at), sheared(&p.shear, forces)), at: p.at };
            let [most, least] = &mut best;
            if found.stress > most.stress {
                *most = found;
            }
            if found.stress < least.stress {
                *least = found;
            }
        }
        best
    }

    /// The places (y, z) the stress is solved at and the triangles between them, counterclockwise.
    pub fn mesh(&self) -> (impl Iterator<Item = [f64; 2]> + '_, &[[u32; 3]]) {
        (self.points.iter().map(|p| p.at), self.field.triangles.as_slice())
    }

    /// How large the shear stresses are beside the normal one, as the normal stress they count as in von Mises'
    /// (√3 times): the mean one of the shear forces, V/A, and the largest of the torque.
    pub fn shear_measure(&self, [_, vy, vz, t, _, _]: [f64; 6]) -> f64 {
        3f64.sqrt() * (libm::hypot(vy, vz) / self.field.geometric.area + t.abs() * self.peaks[2])
    }

    /// The largest (most tensile) and the smallest (most compressive) normal stress in the section.
    pub fn extremes(&self, forces: [f64; 6]) -> [Found; 2] {
        let plane = self.plane(forces);
        let mut best = [f64::NEG_INFINITY, f64::INFINITY].map(|stress| Found { stress, at: [0.0; 2] });
        for &at in &self.field.hull {
            let stress = on(plane, at);
            let [most, least] = &mut best;
            if stress > most.stress {
                *most = Found { stress, at };
            }
            if stress < least.stress {
                *least = Found { stress, at };
            }
        }
        best
    }

    /// The fractions strictly between the ends of a straight element of length `length` where the largest and the
    /// smallest normal stress of the whole element are, unless they are at its ends, its forces varying as
    /// [`crate::beam`] has them: the shear forces linear between the ends, the moments parabolas.
    pub fn peaks(&self, forces: &BeamForces, length: f64) -> Vec<f64> {
        // The stress at a corner of the hull is a parabola c₀ + c₁ t + c₂ t²: N and the moments are.
        let [a, b] = forces.ends;
        let bulge = |shear: usize| 0.5 * length * (a[shear] - b[shear]);
        let quadratic = |c: usize, k: f64| [a[c], b[c] - a[c] + k, -k];
        let (n, my, mz) = (quadratic(0, 0.0), quadratic(4, bulge(2)), quadratic(5, -bulge(1)));
        let planes = [0, 1, 2].map(|k| self.plane([n[k], 0.0, 0.0, 0.0, my[k], mz[k]]));
        let mut best: [Option<(f64, f64)>; 2] = [None; 2];
        for &at in &self.field.hull {
            let c = planes.map(|plane| on(plane, at));
            if c[2] == 0.0 {
                continue;
            }
            let t = -c[1] / (2.0 * c[2]);
            if !(t > 0.0 && t < 1.0) {
                continue;
            }
            let stress = c[0] + t * (c[1] + t * c[2]);
            let [most, least] = &mut best;
            if most.is_none_or(|(s, _)| stress > s) {
                *most = Some((stress, t));
            }
            if least.is_none_or(|(s, _)| stress < s) {
                *least = Some((stress, t));
            }
        }
        let mut out: Vec<f64> = best.into_iter().flatten().map(|(_, t)| t).collect();
        out.dedup();
        out
    }
}

fn on([a, b, c]: [f64; 3], [y, z]: [f64; 2]) -> f64 {
    a + b * y + c * z
}

/// The shear stresses of `forces` from those per unit force.
fn sheared(unit: &Unit, [_, vy, vz, t, _, _]: [f64; 6]) -> [f64; 2] {
    unit.map(|[a, b, c]| a * vy + b * vz + c * t)
}

fn equivalent(normal: f64, [a, b]: [f64; 2]) -> f64 {
    (normal * normal + 3.0 * (a * a + b * b)).sqrt()
}

/// The zones of an outline's sharp re-entrant corners, the material on the left of every side.
pub fn zones(loops: &[Vec<[f64; 2]>]) -> Result<Vec<Zone>> {
    let sides: Vec<[[f64; 2]; 2]> = loops.iter().flat_map(|l| l.iter().zip(l.iter().cycle().skip(1)).map(|(a, b)| [*a, *b])).collect();
    let mut out = Vec::new();
    let mut first = 0;
    for l in loops {
        let n = l.len();
        let side = |k: usize| sides.get(first + k % n).map(|[a, b]| minus(*b, *a)).unwrap_or_default();
        // The turn at each point, to the left positive.
        let turns: Vec<f64> = (0..n).map(|k| (side(k + n - 1), side(k))).map(|(a, b)| libm::atan2(cross(a, b), dot(a, b))).collect();
        let is_corner = |k: usize| turns.get(k % n).is_some_and(|t| t.abs() > CORNER_TURN + ROUND_OFF);
        for (k, (&corner, turn)) in l.iter().zip(&turns).enumerate() {
            if *turn >= -(CORNER_TURN + ROUND_OFF) {
                continue;
            }
            let own = [first + (k + n - 1) % n, first + k];
            let along = [side(k + n - 1), side(k)];
            if out.len() >= MAX_CORNERS {
                return Err(Error::Invalid(format!(
                    "the outline has more than {MAX_CORNERS} sharp re-entrant corners, the most its stresses are solved for"
                )));
            }
            // The walls either side: straight into the material from each of the two sides.
            let wall = along.iter().map(|d| thickness(&sides, own, corner, *d)).fold(f64::INFINITY, f64::min);
            if !(wall > 0.0 && wall.is_finite()) {
                return Err(Error::Invalid(format!("the wall at the outline's corner ({}, {}) has no thickness", corner[0], corner[1])));
            }
            // Each side goes on, round curves too, to the next corner: back from this one, and ahead.
            let (mut back, mut ahead) = ((0.0, 0), (0.0, 0));
            for i in 1..=n {
                let [y, z] = side(k + n - i);
                back = (back.0 + libm::hypot(y, z), i);
                if is_corner(k + n - i) {
                    break;
                }
            }
            for i in 0..n {
                let [y, z] = side(k + i);
                ahead = (ahead.0 + libm::hypot(y, z), i + 1);
                if is_corner(k + i + 1) {
                    break;
                }
            }
            // Any other side reached through the material, as a hole's that neither wall's thickness meets: the gap
            // outside is to the right of both of the corner's sides.
            let goes_on = |i: usize| (first..first + n).contains(&i) && ((i - first + n - k) % n < ahead.1 || (k + n - 1 - (i - first)) % n < back.1);
            let others = sides.iter().enumerate().filter(|(i, _)| !goes_on(*i));
            let through = others.map(|(_, s)| to_side(corner, *s)).filter(|v| along.iter().any(|d| cross(*d, *v) > 0.0));
            let nearest = through.map(|[y, z]| libm::hypot(y, z)).fold(f64::INFINITY, f64::min);
            out.push(Zone { corner, radius: ZONE * wall.min(back.0).min(ahead.0).min(nearest) });
        }
        first += n;
    }
    Ok(out)
}

/// From `p` to the nearest point of the side from `a` to `b`.
fn to_side(p: [f64; 2], [a, b]: [[f64; 2]; 2]) -> [f64; 2] {
    let along = minus(b, a);
    let share = (dot(minus(p, a), along) / dot(along, along)).clamp(0.0, 1.0);
    minus([a[0] + share * along[0], a[1] + share * along[1]], p)
}

/// How far the material reaches from `corner` square to a side along `side`, to the nearest of `sides` but the corner's `own`.
fn thickness(sides: &[[[f64; 2]; 2]], own: [usize; 2], corner: [f64; 2], side: [f64; 2]) -> f64 {
    let length = libm::hypot(side[0], side[1]);
    let inward = [-side[1] / length, side[0] / length];
    let mut nearest = f64::INFINITY;
    for (_, [a, b]) in sides.iter().enumerate().filter(|(i, _)| !own.contains(i)) {
        // corner + s inward = a + u (b − a)
        let (along, from) = (minus(*b, *a), minus(*a, corner));
        let across = cross(inward, along);
        if across.abs() <= ROUND_OFF * libm::hypot(along[0], along[1]) {
            continue;
        }
        let (s, u) = (cross(from, along) / across, cross(from, inward) / across);
        if s > 0.0 && (-ROUND_OFF..=1.0 + ROUND_OFF).contains(&u) {
            nearest = nearest.min(s);
        }
    }
    nearest
}

/// `nodes` with the stress of each one in a zone replaced by that where the line from the corner through it leaves the zone,
/// `grid` finding the triangle there. Not by that of a node near there: beside the corner the stress falls so fast that one
/// a little farther out has several per cent less. Only where it cannot be read, the nearest node outside every zone gives it.
fn without_peaks(nodes: Vec<NodeStress>, triangles: &[[u32; 3]], grid: &Grid, zones: &[Zone]) -> Result<Vec<NodeStress>> {
    if zones.is_empty() {
        return Ok(nodes);
    }
    // The zone each node is deepest in.
    let deepest: Vec<Option<usize>> = nodes
        .iter()
        .map(|n| {
            let mut best: Option<(f64, usize)> = None;
            for (k, zone) in zones.iter().enumerate() {
                let depth = distance(n.at, zone.corner) / zone.radius;
                if depth < 1.0 - ROUND_OFF && best.is_none_or(|(d, _)| depth < d) {
                    best = Some((depth, k));
                }
            }
            best.map(|(_, k)| k)
        })
        .collect();
    let outside: Vec<NodeStress> = nodes.iter().zip(&deepest).filter(|(_, zone)| zone.is_none()).map(|(n, _)| *n).collect();
    if outside.is_empty() {
        return Err(Error::Invalid("the section's mesh is too coarse for its stresses: every node is beside a sharp corner".into()));
    }
    let mut out = nodes.clone();
    for (k, zone) in zones.iter().enumerate() {
        // The nodes round the zone, all of them on a mesh too coarse to have any there.
        let near: Vec<&NodeStress> = outside.iter().filter(|n| distance(n.at, zone.corner) <= 2.0 * zone.radius).collect();
        let near = if near.is_empty() { outside.iter().collect() } else { near };
        for (n, _) in out.iter_mut().zip(&deepest).filter(|(_, zone)| **zone == Some(k)) {
            let (from, d) = (minus(n.at, zone.corner), distance(n.at, zone.corner));
            let reach = if d > 0.0 { zone.radius / d } else { 0.0 };
            let edge = [zone.corner[0] + reach * from[0], zone.corner[1] + reach * from[1]];
            let nearest = || near.iter().min_by(|a, b| distance(a.at, edge).total_cmp(&distance(b.at, edge))).map(|n| **n);
            if let Some(read) = read_at(&nodes, triangles, grid, zones, edge).or_else(nearest) {
                (n.base, n.anticlastic) = (read.base, read.anticlastic);
            }
        }
    }
    Ok(out)
}

/// The stresses at `p`, straight between the corners of the triangle it is in. `None` in a zone, off the mesh, and in a
/// triangle at a zone's corner, whose own stress tells the size of the mesh.
fn read_at(nodes: &[NodeStress], triangles: &[[u32; 3]], grid: &Grid, zones: &[Zone], p: [f64; 2]) -> Option<NodeStress> {
    if zones.iter().any(|z| distance(p, z.corner) < z.radius * (1.0 - ROUND_OFF)) {
        return None;
    }
    let mut out = NodeStress { at: [0.0; 2], base: [[0.0; 3]; 2], anticlastic: [[0.0; 2]; 2] };
    for (node, share) in grid.find(nodes, triangles, p).into_iter().filter(|(_, share)| *share > ROUND_OFF) {
        let n = nodes.get(node)?;
        if zones.iter().any(|z| distance(n.at, z.corner) <= ROUND_OFF * z.radius) {
            return None;
        }
        let add = |sum: &mut [f64], terms: &[f64]| sum.iter_mut().zip(terms).for_each(|(s, v)| *s += share * v);
        add(&mut out.at, &n.at);
        add(out.base.as_flattened_mut(), n.base.as_flattened());
        add(out.anticlastic.as_flattened_mut(), n.anticlastic.as_flattened());
    }
    let reach = zones.iter().map(|z| z.radius).fold(f64::INFINITY, f64::min);
    (distance(out.at, p) <= ON * reach).then_some(out)
}

/// The share of the triangles' area whose centres lie in `zones`.
fn share_in(zones: &[Zone], nodes: &[NodeStress], triangles: &[[u32; 3]]) -> f64 {
    let (mut inside, mut all) = (0.0, 0.0);
    for t in triangles {
        let [a, b, c] = corners_of(nodes, t);
        let (twice, centre) = (cross(minus(b, a), minus(c, a)), [0, 1].map(|d| (a[d] + b[d] + c[d]) / 3.0));
        all += twice;
        if zones.iter().any(|z| distance(z.corner, centre) < z.radius) {
            inside += twice;
        }
    }
    if all > 0.0 { inside / all } else { 0.0 }
}

/// The corners of the convex hull of `points`, counterclockwise (A. M. Andrew, *Another efficient algorithm for convex
/// hulls in two dimensions*, Inf. Process. Lett. 9(5):216–219, 1979).
fn hull(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut sorted = points.to_vec();
    sorted.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    let chain = |points: &mut dyn Iterator<Item = [f64; 2]>| {
        let mut out: Vec<[f64; 2]> = Vec::new();
        for p in points {
            while let [.., a, b] = out.as_slice() {
                if cross(minus(*b, *a), minus(p, *b)) > 0.0 {
                    break;
                }
                out.pop();
            }
            out.push(p);
        }
        // The other chain starts with it.
        out.pop();
        out
    };
    let mut out = chain(&mut sorted.iter().copied());
    out.extend(chain(&mut sorted.iter().rev().copied()));
    out
}

/// Cells over the section, each with the triangles whose boxes touch it.
#[derive(Debug, Clone, PartialEq)]
struct Grid {
    low: [f64; 2],
    cell: [f64; 2],
    count: [usize; 2],
    /// Where each cell's triangles start, and the end of the last.
    starts: Vec<usize>,
    triangles: Vec<u32>,
}

impl Grid {
    fn new(nodes: &[NodeStress], triangles: &[[u32; 3]]) -> Result<Grid> {
        let (low, high) = nodes.iter().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |(lo, hi), n| {
            ([lo[0].min(n.at[0]), lo[1].min(n.at[1])], [hi[0].max(n.at[0]), hi[1].max(n.at[1])])
        });
        let extent = minus(high, low);
        if !extent.iter().all(|e| *e > 0.0 && e.is_finite()) {
            return Err(Error::Degenerate("the section's mesh has no extent".into()));
        }
        // About as many square cells as triangles.
        let side = libm::sqrt(extent[0] / triangles.len().max(1) as f64 * extent[1]);
        let count = extent.map(|e| (e / side).clamp(1.0, CELLS) as usize);
        let cell = [extent[0] / count[0] as f64, extent[1] / count[1] as f64];
        let mut grid = Grid { low, cell, count, starts: Vec::new(), triangles: Vec::new() };
        let mut pairs: Vec<(usize, u32)> = Vec::new();
        for (t, corners) in (0u32..).zip(triangles) {
            let at = corners_of(nodes, corners);
            let least = |d: usize| at.iter().map(|p| p[d]).fold(f64::INFINITY, f64::min);
            let most = |d: usize| at.iter().map(|p| p[d]).fold(f64::NEG_INFINITY, f64::max);
            let (from, to) = (grid.cell_of([least(0), least(1)]), grid.cell_of([most(0), most(1)]));
            for i in from[0]..=to[0] {
                pairs.extend((from[1]..=to[1]).map(|j| (i * count[1] + j, t)));
            }
        }
        pairs.sort_unstable();
        let mut starts = vec![0usize; count[0] * count[1] + 1];
        for (cell, _) in &pairs {
            if let Some(n) = starts.get_mut(cell + 1) {
                *n += 1;
            }
        }
        let mut total = 0;
        for n in &mut starts {
            total += *n;
            *n = total;
        }
        (grid.starts, grid.triangles) = (starts, pairs.into_iter().map(|(_, t)| t).collect());
        Ok(grid)
    }

    fn cell_of(&self, p: [f64; 2]) -> [usize; 2] {
        [0, 1].map(|d| ((p[d] - self.low[d]) / self.cell[d]).clamp(0.0, (self.count[d] - 1) as f64) as usize)
    }

    /// The nodes round `p` and their shares: the corners of the triangle it is in. A point a little outside the mesh (on a side
    /// drawn with fewer corners) is taken on the nearest triangle of its cell, one farther out at the nearest node.
    fn find(&self, nodes: &[NodeStress], triangles: &[[u32; 3]], p: [f64; 2]) -> [(usize, f64); 3] {
        let [i, j] = self.cell_of(p);
        let cell = i * self.count[1] + j;
        let range = self.starts.get(cell).copied().unwrap_or(0)..self.starts.get(cell + 1).copied().unwrap_or(0);
        let mut best: Option<(f64, [(usize, f64); 3])> = None;
        for t in self.triangles.get(range).unwrap_or_default() {
            let Some(corners) = triangles.get(*t as usize) else { continue };
            let [a, b, c] = corners_of(nodes, corners);
            let twice = cross(minus(b, a), minus(c, a));
            if !(twice > 0.0) {
                continue;
            }
            let shares = [cross(minus(b, p), minus(c, p)), cross(minus(c, p), minus(a, p)), cross(minus(a, p), minus(b, p))].map(|s| s / twice);
            let inside = shares.iter().copied().fold(f64::INFINITY, f64::min);
            if best.is_none_or(|(most, _)| inside > most) {
                let kept = shares.map(|s| s.max(0.0));
                let sum: f64 = kept.iter().sum();
                best = Some((inside, [0, 1, 2].map(|k| (corners[k] as usize, kept[k] / sum))));
            }
            if inside >= -ON {
                break;
            }
        }
        match best {
            Some((inside, found)) if inside >= -1.0 => found,
            _ => {
                let nearest = nodes.iter().enumerate().min_by(|(_, a), (_, b)| distance(a.at, p).total_cmp(&distance(b.at, p)));
                [(nearest.map_or(0, |(k, _)| k), 1.0), (0, 0.0), (0, 0.0)]
            }
        }
    }
}

fn corners_of(nodes: &[NodeStress], triangle: &[u32; 3]) -> [[f64; 2]; 3] {
    triangle.map(|v| nodes.get(v as usize).map(|n| n.at).unwrap_or_default())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rect(y: f64, z: f64) -> Vec<[f64; 2]> {
        vec![[-y, -z], [y, -z], [y, z], [-y, z]]
    }

    fn reversed(mut l: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        l.reverse();
        l
    }

    /// An I 100 wide and 200 high, its web 6 and its flanges 10.
    fn i_section() -> Vec<[f64; 2]> {
        let half = [[50.0, -100.0], [50.0, -90.0], [3.0, -90.0], [3.0, 90.0], [50.0, 90.0], [50.0, 100.0]];
        half.into_iter().chain(half.into_iter().map(|[y, z]| [-y, -z])).collect()
    }

    #[test]
    fn sharp_re_entrant_corners_have_a_zone_of_the_thinner_wall() {
        assert!(zones(&[rect(30.0, 45.0)]).unwrap().is_empty());
        let found = zones(&[i_section()]).unwrap();
        assert_eq!(found.len(), 4);
        for zone in found {
            assert_eq!((zone.corner[0].abs(), zone.corner[1].abs()), (3.0, 90.0));
            assert!((zone.radius - 0.4 * 6.0).abs() < 1e-12, "{zone:?}");
        }
        // A box: the hole's corners, also when the section is turned.
        for angle in [0.0, 0.3, 1.0] {
            let (s, c) = (libm::sin(angle), libm::cos(angle));
            let turn = |l: Vec<[f64; 2]>| l.into_iter().map(|[y, z]| [c * y - s * z, s * y + c * z]).collect::<Vec<_>>();
            let found = zones(&[turn(rect(40.0, 60.0)), turn(reversed(rect(35.0, 55.0)))]).unwrap();
            assert_eq!(found.len(), 4);
            assert!(found.iter().all(|z| (z.radius - 2.0).abs() < 1e-9), "{found:?}");
        }
    }

    /// Round a hole smaller than the walls are thick the zones leave most of its sides in, however many points draw them.
    #[test]
    fn a_short_side_makes_the_zone_smaller() {
        let radii = |hole: Vec<[f64; 2]>| zones(&[rect(30.0, 30.0), reversed(hole)]).unwrap().iter().map(|z| z.radius).collect::<Vec<_>>();
        let split = vec![[-5.0, -5.0], [0.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
        for hole in [rect(5.0, 5.0), split] {
            let found = radii(hole);
            assert!(found.len() == 4 && found.iter().all(|r| (r - 4.0).abs() < 1e-9), "{found:?}");
        }
        assert!(radii(rect(15.0, 15.0)).iter().all(|r| (r - 6.0).abs() < 1e-9));
    }

    /// A hole off a corner's diagonal, where the thickness of neither wall meets it, is outside the corner's zone.
    #[test]
    fn a_zone_stays_clear_of_a_hole_beside_the_corner() {
        // An angle of legs 100 and walls 30, its corner at (30, 30), and a hole of 4 whose corner (26, 26) is 4√2 from it.
        let angle = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 30.0], [30.0, 30.0], [30.0, 100.0], [0.0, 100.0]];
        let hole = vec![[22.0, 22.0], [22.0, 26.0], [26.0, 26.0], [26.0, 22.0]];
        let radius = |loops: &[Vec<[f64; 2]>]| zones(loops).unwrap().iter().find(|z| z.corner == [30.0, 30.0]).unwrap().radius;
        assert!((radius(std::slice::from_ref(&angle)) - 12.0).abs() < 1e-9);
        assert!((radius(&[angle, hole]) - 0.4 * 4.0 * 2f64.sqrt()).abs() < 1e-9);
        // A lip 5 from the corner across the gap is not in its walls.
        let lip = vec![
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 90.0],
            [34.0, 90.0],
            [34.0, 33.0],
            [44.0, 33.0],
            [44.0, 80.0],
            [90.0, 80.0],
            [90.0, 30.0],
            [30.0, 30.0],
            [30.0, 100.0],
            [0.0, 100.0],
        ];
        assert!((radius(&[lip]) - 12.0).abs() < 1e-9);
    }

    #[test]
    fn a_rounded_corner_is_part_of_the_shape() {
        // A round bore of 24 sides turns 15° at each; one of 8 sides turns 45°.
        let bore = |n: u32| {
            let at = |k: u32| f64::from(k) / f64::from(n) * std::f64::consts::TAU;
            (0..n).rev().map(|k| [10.0 * libm::cos(at(k)), 10.0 * libm::sin(at(k))]).collect::<Vec<_>>()
        };
        assert!(zones(&[rect(30.0, 30.0), bore(24)]).unwrap().is_empty());
        assert_eq!(zones(&[rect(30.0, 30.0), bore(8)]).unwrap().len(), 8);
        // A star has a corner at every second point.
        let star = |n: u32| {
            let at = |k: u32| (f64::from(k) / f64::from(n) * std::f64::consts::TAU, if k.is_multiple_of(2) { 2.0 } else { 1.0 });
            (0..n).map(at).map(|(a, r)| [r * libm::cos(a), r * libm::sin(a)]).collect::<Vec<_>>()
        };
        assert!(zones(&[star(4 * MAX_CORNERS as u32)]).unwrap_err().to_string().contains("more than 500"));
    }

    /// A field on a 2 × 2 square split in four, with a unit shear of 1 at its corners and `middle` at its centre.
    fn square(middle: f64, zone: &[Zone]) -> Result<SectionStress> {
        let node = |at: [f64; 2], shear: f64| NodeStress { at, base: [[shear, 0.0, 0.0], [0.0, shear, 0.0]], anticlastic: [[1.0, 0.0], [0.0, 0.0]] };
        let corners = rect(1.0, 1.0);
        let nodes: Vec<NodeStress> = corners.iter().map(|p| node(*p, 1.0)).chain([node([0.0, 0.0], middle)]).collect();
        let triangles = vec![[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]];
        let grid = Grid::new(&nodes, &triangles)?;
        let nodes = without_peaks(nodes, &triangles, &grid, zone)?;
        let geometric = Geometric { area: 4.0, centroid: [0.0; 2], iy: 4.0 / 3.0, iz: 4.0 / 3.0, iyz: 0.0 };
        Ok(Arc::new(SectionField::new(geometric, &[corners], nodes, triangles)?).with_poisson(0.0))
    }

    #[test]
    fn stresses_are_found_anywhere_in_the_section() {
        let s = square(3.0, &[]).unwrap();
        let force = [0.0, 1.0, 0.0, 0.0, 0.0, 0.0];
        for (at, want) in [([0.0, 0.0], 3.0), ([0.5, 0.5], 2.0), ([0.0, -0.5], 2.0), ([1.0, 1.0], 1.0), ([1.0, 0.0], 1.0), ([9.0, 9.0], 1.0)] {
            let [y, z] = s.shear(force, at);
            assert!((y - want).abs() < 1e-12 && z == 0.0, "{at:?}: {y} {z}");
        }
        let [most, least] = s.equivalents(force);
        assert!((most.stress - 3.0 * 3f64.sqrt()).abs() < 1e-12 && most.at == [0.0, 0.0]);
        assert!((least.stress - 3f64.sqrt()).abs() < 1e-12);
        assert_eq!(s.unit_peaks(), [3.0, 3.0, 0.0]);
        // Poisson's ratio: n = 1/6 for ν = 0.5.
        let [y, _] = s.field.with_poisson(0.5).shear(force, [0.0, 0.0]);
        assert!((y - 3.0 - 1.0 / 6.0).abs() < 1e-12, "{y}");
    }

    #[test]
    fn a_zone_takes_the_stress_of_its_edge() {
        let s = square(1e6, &[Zone { corner: [0.0, 0.0], radius: 0.4 }]).unwrap();
        assert_eq!(s.unit_peaks(), [1.0, 1.0, 0.0]);
        let all = [Zone { corner: [0.0, 0.0], radius: 9.0 }];
        assert!(square(1e6, &all).unwrap_err().to_string().contains("too coarse"));
    }

    /// A node in a zone takes the stress at the zone's edge itself, between the nodes round it: here a linear field, so exactly.
    #[test]
    fn the_edge_is_read_between_the_nodes() {
        let linear = |[y, z]: [f64; 2]| 1.0 + 2.0 * y + 3.0 * z;
        let node = |at: [f64; 2]| {
            let v = linear(at);
            NodeStress { at, base: [[v, 0.0, -v], [0.0, 2.0 * v, 0.0]], anticlastic: [[v, 0.0], [0.0, -v]] }
        };
        let nodes: Vec<NodeStress> = (0..6).flat_map(|i| (0..6).map(move |j| [0.4 * f64::from(i), 0.4 * f64::from(j)])).map(node).collect();
        let triangles: Vec<[u32; 3]> =
            (0..5u32).flat_map(|i| (0..5u32).map(move |j| 6 * i + j)).flat_map(|a| [[a, a + 6, a + 7], [a, a + 7, a + 1]]).collect();
        let corner = nodes[14].at;
        let grid = Grid::new(&nodes, &triangles).unwrap();
        let out = without_peaks(nodes.clone(), &triangles, &grid, &[Zone { corner, radius: 0.5 }]).unwrap();
        for (k, side) in [(8, [-0.5, 0.0]), (20, [0.5, 0.0]), (13, [0.0, -0.5]), (15, [0.0, 0.5])] {
            let want = node([corner[0] + side[0], corner[1] + side[1]]);
            let got = out[k];
            let pairs = got.base.as_flattened().iter().zip(want.base.as_flattened());
            let mut both = pairs.chain(got.anticlastic.as_flattened().iter().zip(want.anticlastic.as_flattened()));
            assert!(both.all(|(a, b)| (a - b).abs() < 1e-9), "node {k}: {got:?}, not {want:?}");
            assert_eq!(got.at, nodes[k].at);
        }
        assert_eq!(out[35], nodes[35], "outside the zone");
    }

    /// The normal stress carries back the forces it came from, with a product of inertia, and its extremes are on the hull.
    #[test]
    fn the_normal_stress_has_the_section_forces() {
        // An L, 60 × 100 with walls of 8, about its centroid.
        let l = [[0.0, 0.0], [60.0, 0.0], [60.0, 8.0], [8.0, 8.0], [8.0, 100.0], [0.0, 100.0]];
        let g = fieldcraft_model::outline::polygon_moments(&[l.to_vec()]).unwrap();
        let outline: Vec<[f64; 2]> = l.iter().map(|p| minus(*p, g.centroid)).collect();
        let nodes = outline.iter().map(|at| NodeStress { at: *at, base: [[0.0; 3]; 2], anticlastic: [[0.0; 2]; 2] }).collect();
        // A fan from the corner all of an L is seen from.
        let field = SectionField::new(
            Geometric { centroid: [0.0; 2], ..g },
            std::slice::from_ref(&outline),
            nodes,
            vec![[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5]],
        );
        let s = Arc::new(field.unwrap()).with_poisson(0.3);
        let forces = [1e3, 0.0, 0.0, 0.0, 2e4, -5e4];
        let [a, b, c] = s.plane(forces);
        // ∫ σ dA, ∫ σ z dA and −∫ σ y dA, with y and z from the centroid.
        let back = [a * g.area, b * g.iyz + c * g.iy, -(b * g.iz + c * g.iyz)];
        for (got, want) in back.into_iter().zip([1e3, 2e4, -5e4]) {
            assert!((got - want).abs() < 1e-9 * 5e4, "{back:?}");
        }
        assert_eq!(s.field.hull.len(), 5, "without the re-entrant corner: {:?}", s.field.hull);
        let [most, least] = s.extremes(forces);
        let all: Vec<f64> = outline.iter().map(|p| s.normal(forces, *p)).collect();
        assert_eq!(most.stress, all.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        assert_eq!(least.stress, all.iter().copied().fold(f64::INFINITY, f64::min));
    }

    /// Under a uniform load with no moment at the ends the bending stress peaks at mid-span.
    #[test]
    fn a_bending_peak_between_the_ends_is_found() {
        let s = square(0.0, &[]).unwrap();
        let axes = [[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]; 2];
        let ends = [[0.0, 0.0, 5.0, 0.0, 0.0, 0.0], [0.0, 0.0, -5.0, 0.0, 0.0, 0.0]];
        assert_eq!(s.peaks(&BeamForces { axes, ends }, 2.0), vec![0.5]);
        assert!(s.peaks(&BeamForces { axes, ends: [[1.0; 6]; 2] }, 2.0).is_empty());
    }
}
