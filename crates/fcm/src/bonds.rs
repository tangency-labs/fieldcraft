//! Several bodies in one solve, joined where faces of theirs touch.
//!
//! Every body is solved as one body is ([`crate::solve`]): on a grid of its own, with its own
//! cell size, degree, material, supports and loads, its cells cut by its own surface. Two
//! bodies share no unknown, however close they are, so nothing joins them by accident; what
//! joins them is a [`Bond`], which names faces of the two that may touch and says how the two
//! hold each other there: bonded, or sliding ([`Grip`]).
//!
//! # A bond
//! Where the faces touch, the displacements of the two bodies are made equal weakly, by
//! Nitsche's method for an interface (A. Hansbo, P. Hansbo, *An unfitted finite element method,
//! based on Nitsche's method, for elliptic interface problems*, Comput. Methods Appl. Mech.
//! Engrg. 191(47–48):5537–5552, 2002). That method takes the traction on Γ as a weighted average
//! of the two bodies' tractions, with weights that sum to one; how they are best chosen is the
//! subject of C. Annavarapu, M. Hautefeuille, J. E. Dolbow, *A robust Nitsche's formulation for
//! interface problems*, Comput. Methods Appl. Mech. Engrg. 225–228:44–54, 2012. Here all the
//! weight is on one body, the one-sided form of P. Hansbo, *Nitsche's method for interface
//! problems in computational mechanics*, GAMM-Mitteilungen 28(2):183–206, 2005 (section 3,
//! remark 3.1). With A that body, B the other, Γ where they touch,
//! t(u) = σ_A(u) n the traction of A's displacement on Γ and \[u\] = u_A − u_B the jump:
//!
//! a(u, v) += − ∫ t(u_A) · \[v\] dΓ − ∫ t(v_A) · \[u\] dΓ + β ∫ \[u\] · \[v\] dΓ.
//!
//! The traction is continuous across Γ for the exact solution and the jump vanishes, so the
//! terms are consistent for any β, whatever the two materials. On A alone they are those of a
//! support that holds every component on Γ ([`crate::cell`]), so A's cells get them as they get
//! a support's, with their parameter β: twice the largest eigenvalue of the cell's own problem,
//! computed and not chosen. The bond adds the blocks that couple the two bodies,
//!
//! K_AB = ∫ t(v_A) · u_B dΓ − β ∫ v_A · u_B dΓ, K_BB = β ∫ u_B · v_B dΓ.
//!
//! The traction is continuous only where nothing else acts on Γ. A support or a load on a
//! piece of surface that is bonded would make it jump there, so a piece that carries one is
//! not bonded: the solve is refused where a bond finds one.
//!
//! # A joint that slides
//! Two bodies that keep touching and slide along each other without friction share only the
//! component of the displacement across the faces, and pull or push on each other only across
//! them. With n the normal of A's face, tₙ(u) = n · σ_A(u) n and \[u\]ₙ = \[u\] · n, the terms
//! are those of a bond with the traction and the jump replaced by their parts along n:
//!
//! a(u, v) += − ∫ tₙ(u_A) \[v\]ₙ dΓ − ∫ tₙ(v_A) \[u\]ₙ dΓ + β ∫ \[u\]ₙ \[v\]ₙ dΓ,
//!
//! the frictionless case of the sliding interface of C. Annavarapu, M. Hautefeuille,
//! J. E. Dolbow, *A Nitsche stabilized finite element method for frictional sliding on embedded
//! interfaces. Part I: Single interface*, Comput. Methods Appl. Mech. Engrg. 268:417–436, 2014,
//! for two bodies that do not part: the solve is linear, so such a joint pulls as well as it
//! pushes, and it is no contact. The tangential traction of the exact solution vanishes on Γ,
//! so the terms are consistent as a bond's are. A's cells get them as those of a support of
//! the one component across the face ([`crate::cell`]); the blocks that couple the two bodies
//! have n nᵀ where a bond's have the unit matrix.
//!
//! **The normal of a curved face.** The triangles of a round face are flat, and held across
//! every one of them a pin could not turn in its hole: the facets would lock it like a
//! spline. Where one of the two faces that slide on each other is named by [`Part::curved`]
//! with the surface it lies on (a cylinder, a sphere, a cone, a torus), the normal is that
//! surface's at every point ([`Curved`]), and the pin turns and slides; it does not matter
//! which of the two bodies names it, and where both do, the surface of the body whose traction
//! is taken counts. Where neither is named the normal is that of A's triangle, which is right
//! for a flat face, and for one swept along a line as far as sliding along the line goes. With
//! a normal that changes over a triangle nothing can be summed before the normal is known, so
//! such a face is integrated point by point: for A's own cells (`cell::across_surface`) and
//! for the blocks between the bodies ([`couple`]), all by one rule that is exact for the
//! functions of both bodies; the normal is no polynomial, so nothing is exact there.
//!
//! A joint that slides holds less than a bond. Bodies that the supports and the joints leave
//! free to slide or to turn have no static solution, and the step is refused once Γ is found
//! and before its system is put together, with the bodies that can move and how they do in
//! one of the motions that are left ([`free::free_motions`]): a rigid motion strains nothing,
//! so it is free when no support and no joint resists it, whatever the bodies are made of.
//!
//! **Which body gives the traction.** β is an eigenvalue of A's cell: it grows with A's
//! stiffness over the size of the cell, and K_BB puts it on B's functions as well. Taken from
//! a body much stiffer than the other it would hold the softer one's functions on Γ by a
//! stiffness far above their own, which costs the system its conditioning. So A is the less
//! rigid body, the one with the smaller shear modulus, and the first one a bond names where
//! the two are equal. That is the rule of the master and slave formulation of T. Gustafsson,
//! R. Stenberg, J. Videman, *On Nitsche's method for elastic contact problems*, SIAM J. Sci.
//! Comput. 42(2):B425–B446, 2020 (section 3: with μ₁ ≥ μ₂ only the second, less rigid body
//! is mortared, equation 3.27), and of method II of their *Error analysis of Nitsche's mortar
//! method*, Numer. Math. 142(4):973–994, 2019. It is also where weights that follow the
//! coefficients end as the contrast grows: in E. Burman, P. Zunino, *A domain decomposition
//! method based on weighted interior penalties for advection-diffusion-reaction problems*,
//! SIAM J. Numer. Anal. 44(4):1612–1638, 2006, the weight of a side is the other side's
//! coefficient over the sum of the two (equation 2.22). The shear modulus is the one measure
//! taken: the sizes of the two bodies' cells, how full the cells at Γ are and the rest of the
//! material count in β as well and are not looked at.
//!
//! # Where two faces touch
//! Γ is not drawn; it is found. The cells of each body own the pieces of its surface that lie
//! in them ([`crate::grid`]), each a flat triangle. A piece of A's named faces and a piece of
//! B's meet where B's piece, seen along the normal of A's, covers A's, faces the other way, and
//! is no farther than the bond's tolerance from A's plane along that normal: a convex polygon
//! in the plane of A's piece ([`meet`]). Γ is all those polygons. So faces that lie on each
//! other are bonded over exactly what the two share, an edge of the one across a face of the
//! other included, and faces that only come near each other over a part are bonded over the
//! part. The polygons of facets that follow one curved face from two sides (a pin in its hole)
//! cover it as the facets do: the tolerance is to be above the two triangulations' distance
//! there. What Γ is cut into, a polygon for each two pieces, is what the segments of a mortar
//! method are cut into (M. A. Puso, T. A. Laursen, *A mortar segment-to-segment contact method
//! for large deformation solid mechanics*, Comput. Methods Appl. Mech. Engrg.
//! 193(6–8):601–629, 2004).
//!
//! A polygon lies in one cell of A, and the piece of B it is under in one cell of B, whose
//! polynomial is read on it (as far outside that cell as the two faces are apart, which the
//! tolerance bounds and which may be no more than the smallest cell of either body). So the
//! functions of both bodies are polynomials on a polygon, and it is integrated by a rule that
//! is exact for their products ([`couple`]). Where the two faces lie on each other, the bond
//! therefore adds no error of its own to a constant stress: between any two grids it goes
//! through to rounding where no cell holds anything fictitious, and to what the fictitious
//! stiffness of the cut cells leaves where some do, as in one body. That is the patch test of
//! the bond. Where the faces are apart, within the tolerance, B's polynomial is read on A's
//! face and not on its own: the bond takes the two for one surface, which is wrong by the
//! distance between them. For the facets of two triangulations of one curved face that is an
//! error of the size the triangulations have themselves.
//!
//! The polygons are cut in floating point. That decides nothing but how much area a polygon
//! has: an error of a rounding in a corner moves the integrals by as little.
//!
//! # One system
//! The bodies' unknowns are ordered together, by nested dissection of all their cells and of
//! the pairs of cells a bond couples, and factored as one matrix ([`crate::solve`]). A body that
//! only bonds hold needs no support of its own.
//!
//! # What is not there
//! The bodies do not part under tension, and where they slide there is no friction. A curved
//! face that slides and is not named with its surface is held across its facets. A face that
//! slides on a curved surface takes as many times the work of a flat one as its triangles have
//! quadrature points. What a single body's solve falls back on (fewer levels where gaps end
//! when the step is too large, the pieces of material joined when one of them is held by
//! nothing) an assembly does not: it is refused with the limit, or as singular. The rounds that
//! follow the solution ([`Options::adapt`]) are not run over several bodies.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_solver::Limits;
use fieldcraft_solver::sparse::{Csr, add_block};

use crate::cell::{self, Curved, Grip, Hold, Lame, Way};
use crate::gauss::gauss_legendre;
use crate::grid::{Piece, SNAP, cross, dot, sub};
use crate::islands::Sets;
use crate::solve::{self, BLOCK_BYTES, Body, ISLAND_NUMBERS, Load, MOST_BLOCK, Marker, Material, Options, Round, Solution, Support};
use crate::{Error, Result};

mod free;
mod touching;

pub use touching::{MAX_TOUCH_LOOKS, MAX_TOUCHES, Touch, TouchBudget, touching, touching_shared};

/// Bodies of one solve, at most.
pub const MAX_PARTS: usize = 64;
/// Bonds of one solve, at most: sixteen for every body there may be.
pub const MAX_BONDS: usize = 16 * MAX_PARTS;
/// Triangles that the bonds of one solve are cut into, at most: what the polygons of all pairs
/// of pieces come to.
const MOST_PATCHES: usize = 1 << 22;
/// What finding where the bonds of one solve touch may look at, at most: every cell of a
/// body's tree and every piece of its surface that is read to tell which cells own a piece of
/// which face, every piece of a cut cell that is read for a bond, every cell of a body's grid
/// and of its tree that is searched for the cells near a cell of another body, and every
/// piece that is then held against a piece. Cells of the one body far larger than the
/// other's would search many of them for each.
const MOST_MEETINGS: usize = 1 << 30;
/// What the cuts of a polygon are rounded by, as a part of the size S of its two pieces: the
/// largest coordinate of their corners from the first corner of the first ([`least_height`]).
/// It is counted from the operations of [`meet`], each right to half of ε of its result, to
/// first order, as how far a corner may come to lie beyond a side of the first piece. Seen
/// along the normal, a corner of the second piece has coordinates of (1 + √3) S at most, its
/// own and its distance from the plane, and so has every corner that is cut between two.
/// - 4.1 ε S, a corner of the second piece in the plane of the first: its coordinates from
///   the first corner (a rounding of S), less the normal times its distance (a rounding of
///   √3 S at most for the product, and one of (1 + √3) S for the difference), over the three
///   coordinates: (3 + 3√3) / 2.
/// - 0.9 ε S, the corner of the first piece that a side starts at: a rounding of S in each
///   coordinate, √3 / 2.
/// - 26.1 ε S, the side of a side that a corner is on: the triple product of the side, the
///   corner from the side's start and the normal is six products of three numbers, each with
///   seven roundings (the side, the corner, their product, the difference of two products,
///   the product with the normal, two sums). They sum to at most twice the length of the
///   side times the largest coordinate of the corner from the start, (2 + √3) S, which over
///   the length of the side is a height of 7 (2 + √3).
/// - 21.3 ε S for each of the five cuts a corner may go through (the three sides, the two
///   of the tolerance): the corner between two, `from + t (to − from)`, has four roundings
///   of the step (two of `t`, the difference, the product), which is 2 (1 + √3) S at most,
///   and one of itself, over the three coordinates: 9 (3 + √3) / 2.
///
/// The sum is 137.6.
const SLIVER: f64 = 138.0 * f64::EPSILON;
/// What the corners of the pieces themselves are rounded by, as a part of the largest
/// coordinate R of the surfaces of the two bodies ([`Body::reach`]): counted as above from
/// the cut of a triangle by the planes of a cell ([`crate::grid`]). The corner where the
/// segment from p to q crosses a plane, `p + s (q − p)`, has the plane's coordinate itself,
/// and in each of the two others five roundings of the step (three of `s`, the difference,
/// the product), which is 2 R at most, and one of itself: 11 roundings of R, which is
/// 11 √2 / 2 = 7.8 ε R from the segment. The segment is between corners that the planes
/// before have cut, and a cell has six planes, so a corner is as far from the plane of its
/// triangle, and from the line of the side it is on, as six cuts come to: 46.7 ε R. The
/// corners of two pieces come to twice that, 93.4 ε R. The size is that of the triangle and
/// not of the piece: a corner cut from a long triangle is rounded by how far the triangle's
/// own corners are, which is no farther than the body's.
const CUT: f64 = 94.0 * f64::EPSILON;

/// The two caps on finding where bonds touch: [`MOST_MEETINGS`] and [`MOST_PATCHES`], or less
/// where a unit test holds a search to less.
#[derive(Debug, Clone, Copy)]
struct Caps {
    meetings: usize,
    patches: usize,
}

const CAPS: Caps = Caps { meetings: MOST_MEETINGS, patches: MOST_PATCHES };

/// One body of an assembly: what [`crate::solve()`] takes for one body.
#[derive(Debug, Clone, Copy)]
pub struct Part<'a> {
    pub surface: &'a BoundarySurface,
    pub material: Material,
    pub supports: &'a [Support],
    pub loads: &'a [Load],
    /// The grid of this body, and its degree.
    pub options: Options,
    /// The faces that lie on a cylinder, a sphere, a cone or a torus, each with its surface.
    /// Where such a face slides on another body ([`Grip::Sliding`]), or another body's face on
    /// it, the two are held across that surface's normal; a face that is listed by neither
    /// body is held across its triangles, which is right for a flat one. A surface whose
    /// numbers cannot be is refused; that the face lies on it is not checked.
    pub curved: &'a [(u32, Curved)],
}

/// Two bodies joined where faces of theirs touch.
#[derive(Debug, Clone, PartialEq)]
pub struct Bond {
    /// A body (its index among the parts) and the faces of it (their tags) that may touch the
    /// other's. A face that is joined carries no support and no load where it is.
    pub first: (usize, Vec<u32>),
    pub second: (usize, Vec<u32>),
    /// How far apart the faces of the one and of the other may be and still touch, a length:
    /// above the rounding of flat faces that lie on each other, above the chordal tolerance
    /// of the triangulations where curved faces do, and no more than the smallest cell of
    /// either body. Faces that are apart within it are bonded as if they lay on each other:
    /// the distance between them is not accounted for, so it is a tolerance for what the
    /// triangulations and the rounding leave, not a gap to bridge. It is measured between the
    /// surfaces as the two solves read them: each
    /// moved onto the planes of its own body's finest cells where it is within 1e-9 of their
    /// size of one ([`crate::grid`]), so faces that lie on each other may come out that far
    /// apart, each body by its own cells.
    pub tolerance: f64,
    /// How the two hold each other where they touch.
    pub grip: Grip,
}

/// A solved assembly.
#[derive(Debug, Clone)]
pub struct Assembly {
    /// The solution of each body, in the bodies' order. [`crate::Stats::stiffness_entries`] and
    /// [`crate::Stats::factor_entries`] of each are those of the one system of them all.
    pub solutions: Vec<Solution>,
    /// The area each bond joins, in the bonds' order: what the faces it names share.
    pub areas: Vec<f64>,
}

/// A bond as the solve reads it: the body whose traction it takes with its faces, and the other
/// body with its faces.
struct Tie {
    flux: usize,
    faces: BTreeSet<u32>,
    other: usize,
    others: BTreeSet<u32>,
    tolerance: f64,
    grip: Grip,
    /// Where the two slide: the curved surfaces that faces of the first body lie on
    /// ([`Part::curved`]), and those of the other's faces.
    curved: BTreeMap<u32, Curved>,
    facing: BTreeMap<u32, Curved>,
}

impl Tie {
    /// How the bond holds a piece of the first body's triangle `own` where it lies on the
    /// other's triangle `theirs`. Where the two slide and either face is named with a curved
    /// surface, across that surface: the first body's before the other's.
    fn way(&self, one: &Body, own: u32, other: &Body, theirs: u32) -> Way {
        if self.grip == Grip::Bonded {
            return Way::Whole;
        }
        let named = |body: &Body, triangle: u32, surfaces: &BTreeMap<u32, Curved>| body.face(triangle).and_then(|face| surfaces.get(&face)).copied();
        match named(one, own, &self.curved).or_else(|| named(other, theirs, &self.facing)) {
            Some(surface) => Way::AcrossSurface { surface, points: 3 * one.shapes().p.max(other.shapes().p) + 1 },
            None => Way::Across,
        }
    }
}

fn broken(what: &str) -> Error {
    Error::Internal(format!("bonds: {what}"))
}

/// The bonds of an assembly, checked.
fn ties(parts: &[Part], bonds: &[Bond]) -> Result<Vec<Tie>> {
    if parts.is_empty() || parts.len() > MAX_PARTS {
        return Err(Error::Invalid(format!("an assembly has 1 to {MAX_PARTS} bodies; this one has {}", parts.len())));
    }
    if bonds.len() > MAX_BONDS {
        return Err(Error::Invalid(format!("an assembly has at most {MAX_BONDS} bonds; this one has {}", bonds.len())));
    }
    // The faces each body has, read from its triangles when a curved surface or a bond first
    // names one of them.
    let mut present: Vec<Option<BTreeSet<u32>>> = vec![None; parts.len()];
    // The curved surfaces of each body's faces, a face once.
    let mut curved: Vec<BTreeMap<u32, Curved>> = Vec::with_capacity(parts.len());
    for ((body, part), present) in parts.iter().enumerate().zip(&mut present) {
        let mut surfaces = BTreeMap::new();
        for (face, surface) in part.curved {
            if !present.get_or_insert_with(|| part.surface.tri_face().iter().copied().collect()).contains(face) {
                return Err(Error::Invalid(format!("a curved surface is given for face {face} of body {body}, which its surface does not have")));
            }
            let surface =
                surface.checked().map_err(|what| Error::Invalid(format!("the curved surface of face {face} of body {body} cannot be: {what}")))?;
            if surfaces.insert(*face, surface).is_some() {
                return Err(Error::Invalid(format!("face {face} of body {body} is given two curved surfaces")));
            }
        }
        curved.push(surfaces);
    }
    // A face of a body against another body, once: named twice, it would be bonded twice.
    let mut named: BTreeSet<(usize, usize, u32)> = BTreeSet::new();
    let mut ties = Vec::with_capacity(bonds.len());
    for bond in bonds {
        if !(bond.tolerance > 0.0 && bond.tolerance.is_finite()) {
            return Err(Error::Invalid(format!("a bond's tolerance {} is not a positive length", bond.tolerance)));
        }
        let ((first, faces), (second, others)) = (&bond.first, &bond.second);
        if first == second {
            return Err(Error::Invalid(format!("a bond joins body {first} to itself")));
        }
        for ((body, faces), against) in [((first, faces), second), ((second, others), first)] {
            let part = parts.get(*body).ok_or_else(|| Error::Invalid(format!("a bond names body {body}; there are {}", parts.len())))?;
            if faces.is_empty() {
                return Err(Error::Invalid(format!("a bond names no face of body {body}")));
            }
            let Some(present) = present.get_mut(*body) else { return Err(broken("a body is missing")) };
            let present = present.get_or_insert_with(|| part.surface.tri_face().iter().copied().collect());
            for face in faces {
                if !present.contains(face) {
                    return Err(Error::Invalid(format!("a bond names face {face} of body {body}, which its surface does not have")));
                }
                if !named.insert((*body, *against, *face)) {
                    return Err(Error::Invalid(format!("face {face} of body {body} is bonded to body {against} more than once")));
                }
            }
        }
        // The traction is taken from the less rigid body, by its shear modulus, and from the
        // first where they are alike.
        let rigid = |body: &usize| parts.get(*body).and_then(|part| part.material.lame().ok()).map_or(f64::INFINITY, |lame| lame.mu);
        let ((flux, faces), (other, others)) = if rigid(second) < rigid(first) { (&bond.second, &bond.first) } else { (&bond.first, &bond.second) };
        // The surfaces count where the two slide: a bond holds every component.
        let surfaces = |body: &usize, faces: &[u32]| -> BTreeMap<u32, Curved> {
            let named = curved.get(*body).filter(|_| bond.grip == Grip::Sliding);
            faces.iter().filter_map(|face| Some((*face, *named?.get(face)?))).collect()
        };
        ties.push(Tie {
            flux: *flux,
            faces: faces.iter().copied().collect(),
            other: *other,
            others: others.iter().copied().collect(),
            tolerance: bond.tolerance,
            grip: bond.grip,
            curved: surfaces(flux, faces),
            facing: surfaces(other, others),
        });
    }
    Ok(ties)
}

/// Two elements that a bond couples: the first of the body whose traction is taken, each by
/// its body and its place among that body's elements; and their part of Γ.
#[derive(Debug, Clone)]
struct Pair {
    first: (usize, usize),
    second: (usize, usize),
    patches: Range<usize>,
}

/// Γ of all the bonds of a solve, by the pairs of elements it couples: the pairs in the order
/// of their elements, and the triangles Γ is cut into, each a part of a piece of surface of the
/// body whose traction is taken, with how its bond holds the two there, in the pairs' order.
#[derive(Debug, Default)]
pub(crate) struct Joints {
    patches: Vec<Hold>,
    pairs: Vec<Pair>,
}

impl Joints {
    /// The part of Γ on the pieces of surface of an element whose traction a bond takes:
    /// nothing for any other element.
    pub fn of(&self, body: usize, element: usize) -> &[Hold] {
        let from = self.pairs.partition_point(|pair| pair.first < (body, element));
        let to = self.pairs.partition_point(|pair| pair.first <= (body, element));
        match (self.pairs.get(from), to.checked_sub(1).and_then(|last| self.pairs.get(last))) {
            (Some(first), Some(last)) if from < to => self.patches.get(first.patches.start..last.patches.end).unwrap_or_default(),
            _ => &[],
        }
    }

    /// Every triangle of Γ with the two bodies it joins, the one whose traction is taken first.
    fn held(&self) -> impl Iterator<Item = (usize, usize, &Hold)> + '_ {
        self.pairs.iter().flat_map(|pair| {
            let patches = self.patches.get(pair.patches.clone()).unwrap_or_default();
            patches.iter().map(move |patch| (pair.first.0, pair.second.0, patch))
        })
    }

    /// For each pair a bond couples, the functions of its two elements as the `bodies` number
    /// them now: an element of the ordering and of the matrix.
    pub fn unions(&self, bodies: &[Body]) -> Vec<Vec<usize>> {
        let functions = |(body, element): (usize, usize)| bodies.get(body).map(|body| body.functions(element)).unwrap_or_default();
        self.pairs.iter().map(|pair| functions(pair.first).iter().chain(functions(pair.second)).copied().collect()).collect()
    }

    /// For each pair, the middle of the centres of its two cells.
    pub fn centres<'a>(&'a self, bodies: &'a [Body]) -> impl Iterator<Item = [f64; 3]> + 'a {
        let centre = |(body, element): (usize, usize)| bodies.get(body).map_or([0.0; 3], |body| body.centre(element));
        self.pairs.iter().map(move |pair| {
            let (first, second) = (centre(pair.first), centre(pair.second));
            [0, 1, 2].map(|a| 0.5 * (first[a] + second[a]))
        })
    }

    /// Add the blocks of the bonds to the system's `stiffness`, pair by pair in order, each
    /// with the `parameter` of the element whose traction it takes (by its body and its
    /// place). A thread holds a block of both cells' functions and what it is made from at a
    /// time, within [`BLOCK_BYTES`].
    pub fn add_blocks(
        &self,
        bodies: &[Body],
        parameter: &(dyn Fn((usize, usize)) -> f64 + Sync),
        stiffness: &mut Csr<f64>,
        layout: &DofLayout,
    ) -> Result<()> {
        let widest = 6 * bodies.iter().map(|body| body.shapes().len()).max().unwrap_or(1);
        let at_a_time = (BLOCK_BYTES / (4 * 8 * widest * widest)).clamp(1, MOST_BLOCK);
        for run in fieldcraft_parallel::blocks(self.pairs.len(), at_a_time) {
            let first = run.start;
            let blocks = fieldcraft_parallel::map(run.len(), |i| -> Result<(Vec<usize>, Vec<f64>)> {
                let pair = self.pairs.get(first + i).ok_or_else(|| broken("a pair is missing"))?;
                let (Some(one), Some(other)) = (bodies.get(pair.first.0), bodies.get(pair.second.0)) else { return Err(broken("a body is missing")) };
                let beta = parameter(pair.first);
                if !(beta > 0.0 && beta.is_finite()) {
                    return Err(broken("a bonded cell has no parameter"));
                }
                let patches = self.patches.get(pair.patches.clone()).unwrap_or_default();
                let nodes = one.functions(pair.first.1).iter().chain(other.functions(pair.second.1)).copied().collect();
                Ok((nodes, couple(one, pair.first.1, other, pair.second.1, patches, beta)?))
            });
            for coupled in blocks {
                let (nodes, block) = coupled?;
                add_block(stiffness, layout, &nodes, DofSet::TRANSLATIONS, &block)?;
            }
        }
        Ok(())
    }
}

/// The part of a convex polygon where `value`, which is linear over it, is not negative. A
/// corner carries a fourth number that is cut with it.
fn kept(polygon: &[[f64; 4]], value: impl Fn(&[f64; 4]) -> f64) -> Vec<[f64; 4]> {
    let mut out = Vec::with_capacity(polygon.len() + 1);
    for (at, from) in polygon.iter().enumerate() {
        let Some(to) = polygon.get((at + 1) % polygon.len()) else { continue };
        let (here, there) = (value(from), value(to));
        if here >= 0.0 {
            out.push(*from);
        }
        if (here >= 0.0) != (there >= 0.0) {
            let t = here / (here - there);
            out.push([0, 1, 2, 3].map(|i| from[i] + t * (to[i] - from[i])));
        }
    }
    out
}

/// Where the piece `first` of a body's surface, with the unit normal `normal`, meets the piece
/// `second` of another's: the part of `first` that `second` covers when it is seen along the
/// normal and that `second` is within `tolerance` of, along the normal on either side. A convex
/// polygon in the plane of `first`, its corners counted from the first corner of `first`;
/// fewer than three corners where the two do not meet.
///
/// Everything is cut in coordinates from that corner, so the cuts are rounded by the size of
/// the two pieces and not by how far they are from the origin: two bodies moved together meet
/// in the same polygon.
fn meet(first: &[[f64; 3]; 3], normal: [f64; 3], second: &[[f64; 3]; 3], tolerance: f64) -> Vec<[f64; 3]> {
    let origin = first[0];
    let (a, b, c) = ([0.0; 3], sub(first[1], origin), sub(first[2], origin));
    // The corners of `first` may run either way about its normal.
    let turn = dot(cross(b, c), normal);
    if !(turn != 0.0 && turn.is_finite()) {
        return Vec::new();
    }
    let turn = turn.signum();
    // `second` in the plane of `first`, each corner with how far it was from it.
    let mut polygon: Vec<[f64; 4]> = (second.iter())
        .map(|corner| {
            let corner = sub(*corner, origin);
            let apart = dot(corner, normal);
            [corner[0] - apart * normal[0], corner[1] - apart * normal[1], corner[2] - apart * normal[2], apart]
        })
        .collect();
    // The three sides of `first`, then the two sides of the tolerance.
    for cut in 0..5 {
        polygon = match [(a, b), (b, c), (c, a)].get(cut) {
            Some(&(from, to)) => {
                let edge = sub(to, from);
                kept(&polygon, |corner| turn * dot(cross(edge, sub([corner[0], corner[1], corner[2]], from)), normal))
            }
            None if cut == 3 => kept(&polygon, |corner| tolerance - corner[3]),
            None => kept(&polygon, |corner| tolerance + corner[3]),
        };
        if polygon.len() < 3 {
            return Vec::new();
        }
    }
    polygon.into_iter().map(|corner| [corner[0], corner[1], corner[2]]).collect()
}

/// The height below which a triangle of the polygon in which the pieces `first` and `second`
/// meet is none. Three things can leave two pieces that share an edge and no area with a strip
/// in common, and it is the sum of them:
/// - what the cuts of the polygon are rounded by, [`SLIVER`] of the size of the two pieces
///   from the first corner of `first`;
/// - what the corners of the pieces are rounded by themselves, [`CUT`] of `reach`, the
///   largest coordinate of the surfaces of the two bodies, whose triangles they are cut from;
/// - `moved`, how far the two solves may have moved the two surfaces against each other when
///   each put its own on the planes of its grid.
///
/// What it leaves out of a polygon that is one is as little: a strip of that height.
fn least_height(first: &[[f64; 3]; 3], second: &[[f64; 3]; 3], moved: f64, reach: f64) -> f64 {
    let size = first.iter().chain(second).flat_map(|corner| sub(*corner, first[0])).fold(0.0f64, |most, x| most.max(x.abs()));
    moved + SLIVER * size + CUT * reach
}

/// Where the piece `first` of a body's surface, with the unit normal `normal`, meets the piece
/// `second` of another's, with its unit outward normal `outward`, as a bond joins them: the
/// triangles of the polygon they meet in ([`meet`]) that are higher than [`least_height`]
/// ([`fan`]), each with twice its area, their corners counted from the first corner of
/// `first`. None where the material of the two is on one side of where they would touch.
fn met(
    first: &[[f64; 3]; 3],
    normal: [f64; 3],
    second: &[[f64; 3]; 3],
    outward: [f64; 3],
    tolerance: f64,
    moved: f64,
    reach: f64,
) -> Vec<([[f64; 3]; 3], f64)> {
    if !(dot(normal, outward) < 0.0) {
        return Vec::new();
    }
    let polygon = meet(first, normal, second, tolerance);
    if polygon.is_empty() {
        return Vec::new();
    }
    fan(&polygon, least_height(first, second, moved, reach))
}

/// The triangles of a convex polygon, from its first corner to each of its sides, each with
/// twice its area: those that are higher than `least` on their longest side
/// ([`least_height`]).
fn fan(polygon: &[[f64; 3]], least: f64) -> Vec<([[f64; 3]; 3], f64)> {
    let Some((&apex, rest)) = polygon.split_first() else { return Vec::new() };
    let triangles = rest.windows(2).filter_map(|pair| {
        let corners = [apex, pair[0], pair[1]];
        let doubled = cross(sub(corners[1], corners[0]), sub(corners[2], corners[0]));
        let doubled = dot(doubled, doubled).sqrt();
        // Twice the area is the longest side times the height on it.
        let longest = [(0, 1), (1, 2), (2, 0)]
            .map(|(from, to)| sub(corners[to], corners[from]))
            .iter()
            .fold(0.0f64, |most, side| most.max(dot(*side, *side).sqrt()));
        (doubled > least * longest && doubled.is_finite()).then_some((corners, doubled))
    });
    triangles.collect()
}

/// The box of the corners of a triangle, wider by `margin` on every side.
fn reach_of(corners: &[[f64; 3]; 3], margin: f64) -> ([f64; 3], [f64; 3]) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for corner in corners {
        for a in 0..3 {
            lo[a] = lo[a].min(corner[a] - margin);
            hi[a] = hi[a].max(corner[a] + margin);
        }
    }
    (lo, hi)
}

/// Γ of the bonds `ties` between the prepared `bodies`, and the area of each bond, found
/// within `caps`.
fn joints(bodies: &[Body], ties: &[Tie], caps: Caps) -> Result<(Joints, Vec<f64>)> {
    let mut meetings = caps.meetings;
    let too_many = || {
        Error::Limit(format!(
            "finding where the bonds touch takes more than {} looks at cells, pieces and pairs of pieces (use cells of more alike sizes in the two bodies, or a smaller tolerance)",
            caps.meetings
        ))
    };
    let unplaced = |body: usize| {
        Error::Limit(format!(
            "a bond joins body {body} on a piece of surface that bounds no material its cell can tell \
             (use another cell size, or move the grid with the offset)"
        ))
    };
    let carried = |body: usize, face: u32| {
        Error::Invalid(format!(
            "face {face} of body {body} is bonded where it is supported or loaded: a piece of surface takes a bond, or a support or a load"
        ))
    };
    let mut found: Vec<((usize, usize), (usize, usize), Hold)> = Vec::new();
    let mut areas = vec![0.0; ties.len()];
    // Of each body whose traction a bond takes: the cut cells that own a piece of each face,
    // read from its tree once, however many bonds it is in.
    let mut by_face: Vec<Option<BTreeMap<u32, Vec<usize>>>> = bodies.iter().map(|_| None).collect();
    // The size of the smallest cells of each body.
    let cell_of: Vec<f64> = bodies.iter().map(Body::smallest_cell).collect();
    for (tie, area) in ties.iter().zip(&mut areas) {
        let (Some(one), Some(other)) = (bodies.get(tie.flux), bodies.get(tie.other)) else { return Err(broken("a body is missing")) };
        let (Some(own), Some(their)) = (cell_of.get(tie.flux), cell_of.get(tie.other)) else { return Err(broken("a body is missing")) };
        // Farther than a cell, the piece of the other body a point is under is not in the
        // cell next to it, and that cell's polynomial would be read far outside it.
        let smallest = own.min(*their);
        if tie.tolerance > smallest {
            return Err(Error::Invalid(format!(
                "a bond's tolerance {} is above the size {smallest} of the smallest cells of the bodies it joins",
                tie.tolerance
            )));
        }
        // What the two solves may have moved the two surfaces against each other. Each put
        // its own on planes of cells no larger than the smallest it has, a coordinate at a
        // time where it was within [`SNAP`] of their size of one: a corner by √3 of that at
        // most, and twice it is above that.
        let moved = 2.0 * SNAP * (own + their);
        let reach = one.reach().max(other.reach());
        let cells: BTreeSet<usize> = {
            let Some(slot) = by_face.get_mut(tie.flux) else { return Err(broken("a body is missing")) };
            if slot.is_none() {
                *slot = Some(one.cells_by_face(&mut meetings).ok_or_else(too_many)?);
            }
            let of_face = slot.as_ref().ok_or_else(|| broken("a body's cells are missing"))?;
            tie.faces.iter().filter_map(|face| of_face.get(face)).flatten().copied().collect()
        };
        for node in cells {
            // The cells of the other body within the tolerance of this cell's pieces of the
            // bond's faces, and their pieces of its faces: each with its cell, its place
            // among that cell's pieces, its normal and its box.
            meetings = meetings.checked_sub(one.owned(node)).ok_or_else(too_many)?;
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for (_, piece, _) in one.faced(node, &tie.faces) {
                let (from, to) = reach_of(&piece.corners, tie.tolerance);
                (lo, hi) = ([0, 1, 2].map(|a| lo[a].min(from[a])), [0, 1, 2].map(|a| hi[a].max(to[a])));
            }
            if lo[0] > hi[0] {
                continue;
            }
            let mut opposites = Vec::new();
            for across in other.cut_leaves(lo, hi, &mut meetings).ok_or_else(too_many)? {
                meetings = meetings.checked_sub(other.owned(across)).ok_or_else(too_many)?;
                opposites.extend(
                    other
                        .faced(across, &tie.others)
                        .map(|(there, opposite, outward)| (across, there, opposite, outward, reach_of(&opposite.corners, 0.0))),
                );
            }
            for (place, piece, normal) in one.faced(node, &tie.faces) {
                let (lo, hi) = reach_of(&piece.corners, tie.tolerance);
                for &(across, there, opposite, outward, (from, to)) in &opposites {
                    meetings = meetings.checked_sub(1).ok_or_else(too_many)?;
                    // Apart by their boxes: no meeting.
                    if (0..3).any(|a| from[a] > hi[a] || to[a] < lo[a]) {
                        continue;
                    }
                    let origin = piece.corners[0];
                    for (corners, doubled) in met(&piece.corners, normal, &opposite.corners, outward, tie.tolerance, moved, reach) {
                        let corners = corners.map(|corner| [0, 1, 2].map(|a| corner[a] + origin[a]));
                        if let Some(face) = one.carrying(piece) {
                            return Err(carried(tie.flux, face));
                        }
                        if let Some(face) = other.carrying(opposite) {
                            return Err(carried(tie.other, face));
                        }
                        let own = one.element_of_piece(node, place)?.ok_or_else(|| unplaced(tie.flux))?;
                        let theirs = other.element_of_piece(across, there)?.ok_or_else(|| unplaced(tie.other))?;
                        if found.len() >= caps.patches {
                            return Err(Error::Limit(format!(
                                "the faces of the bonds meet in more than {} pieces (use a larger cell size, or coarser triangulations of the faces)",
                                caps.patches
                            )));
                        }
                        found.push((
                            (tie.flux, own),
                            (tie.other, theirs),
                            Hold { piece: Piece { corners, triangle: piece.triangle }, way: tie.way(one, piece.triangle, other, opposite.triangle) },
                        ));
                        *area += 0.5 * doubled;
                    }
                }
            }
        }
    }
    // By pairs of elements, the patches of a pair in the order they were found.
    found.sort_by_key(|(first, second, _)| (*first, *second));
    let mut joints = Joints { patches: Vec::with_capacity(found.len()), pairs: Vec::new() };
    for (first, second, patch) in found {
        let at = joints.patches.len();
        joints.patches.push(patch);
        match joints.pairs.last_mut().filter(|pair| pair.first == first && pair.second == second) {
            Some(pair) => pair.patches.end = at + 1,
            None => joints.pairs.push(Pair { first, second, patches: at..at + 1 }),
        }
    }
    Ok((joints, areas))
}

/// The six products of two components of a vector: which two each is of.
const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

/// The points of a rule along each direction of a triangle of Γ between a body of degree
/// `first`, whose traction is taken, and one of degree `second`. On a patch inclined to the
/// axes of both grids a function of degree p is a polynomial of the degree 3p, and the area
/// element of the rule's collapsed direction adds one: ∫ N_A N_B has the degree
/// 3 (p_A + p_B) + 1 at most, ∫ ∂N_A N_B less, and ∫ N_B N_B′ the degree 6 p_B + 1. A rule of n
/// points is exact to the degree 2n − 1.
fn rule_points(first: usize, second: usize) -> usize {
    (3 * (first + second) + 2).div_ceil(2).max(3 * second + 1)
}

/// What a bond adds between two elements it couples: the block of the functions of the element
/// `element` of the body `one`, whose traction is taken, and then those of the element `at` of
/// the body `other`, three unknowns a function and row-major. It holds K_AB of the module with
/// its transpose and K_BB, for the parameter `beta` of the first element; that element's own
/// block is in its matrix already ([`Body`]). Integrated exactly ([`rule_points`]) where the
/// normal does not change over a patch; by the rule of [`Way::AcrossSurface`] where it does.
fn couple(one: &Body, element: usize, other: &Body, at: usize, patches: &[Hold], beta: f64) -> Result<Vec<f64>> {
    couple_by(one, element, other, at, patches, beta, &gauss_legendre(rule_points(one.shapes().p, other.shapes().p)))
}

/// [`couple`], with the Gauss rule `rule` along each direction of a patch.
fn couple_by(one: &Body, element: usize, other: &Body, at: usize, patches: &[Hold], beta: f64, rule: &[(f64, f64)]) -> Result<Vec<f64>> {
    let (shapes, others) = (one.shapes(), other.shapes());
    let (m, n) = (shapes.len(), others.len());
    let ((lo, size), (corner, step)) = (one.frame(element)?, other.frame(at)?);
    // On the modes of the two cells: K_AB, a row for each component of a mode of the first;
    // ∫ N N′ of the second's modes where the two are bonded; and K_BB of where they slide.
    let mut across = vec![0.0; 9 * m * n];
    let mut mass = vec![0.0; n * n];
    let mut own = vec![0.0; 9 * n * n];
    // Of the patches of one surface triangle that are held one way, which share its normal:
    // ∫ ∂_c N_a N_b and ∫ N_a N_b, a mode of the first by a mode of the second, and ∫ N N′ of
    // the second's where they slide. The traction of a mode follows from its gradient by the
    // same coefficients on all of them.
    let (mut slopes, mut products, mut slid) = (vec![0.0; 3 * m * n], vec![0.0; m * n], Vec::new());
    let (mut values, mut gradients) = (vec![0.0; m], vec![[0.0; 3]; m]);
    let (mut theirs, mut unused) = (vec![0.0; n], vec![[0.0; 3]; n]);
    // Of the patches that slide on a curved surface: ∫ N_b N_c n_k n_l of the second's modes,
    // for the six products of two components of the normal and for c from b on (the rest is
    // its mirror). K_BB is β times it. Empty until there is such a patch.
    let mut round: Vec<f64> = Vec::new();
    let mut round_rule: Vec<(f64, f64)> = Vec::new();
    let alike = |first: &Hold, second: &Hold| first.piece.triangle == second.piece.triangle && first.way == second.way;
    for flat in patches.chunk_by(alike) {
        let Some(head) = flat.first() else { continue };
        let Some(normal) = one.normal(head.piece.triangle) else { return Err(broken("a patch names a missing triangle")) };
        let sliding = match head.way {
            Way::Whole => false,
            Way::Across => true,
            Way::AcrossSurface { surface, points } => {
                // Held across a curved surface: the normal is the surface's at every point, so
                // nothing is summed before the normal is known. For a function a of the first
                // body in the component k, τ is its traction along the normal and ν = Nₐ n_k
                // its displacement along it; against a function b of the second in the
                // component l, K_AB has ∫ (τ − β ν) n_l N_b and K_BB ∫ β N_b N_c n_k n_l.
                if round_rule.len() != points {
                    round_rule = gauss_legendre(points);
                }
                round.resize(6 * n * n, 0.0);
                let lame = one.lame();
                for patch in flat {
                    cell::triangle_points(&patch.piece.corners, &round_rule, |x, weight| {
                        cell::eval(shapes, cell::natural(x, lo, size), 2.0 / size, &mut values, &mut gradients);
                        cell::eval(others, cell::natural(x, corner, step), 2.0 / step, &mut theirs, &mut unused);
                        let n_at = surface.normal(x, normal);
                        for a in 0..m {
                            let tau = cell::across_traction(gradients[a], n_at, lame);
                            for k in 0..3 {
                                let held = weight * (tau[k] - beta * values[a] * n_at[k]);
                                let out = (3 * a + k) * 3 * n;
                                for b in 0..n {
                                    for l in 0..3 {
                                        across[out + 3 * b + l] += held * n_at[l] * theirs[b];
                                    }
                                }
                            }
                        }
                        let weights = PAIRS.map(|(k, l)| weight * n_at[k] * n_at[l]);
                        for b in 0..n {
                            for c in b..n {
                                let square = theirs[b] * theirs[c];
                                let Some(sums) = round.get_mut(6 * (b * n + c)..6 * (b * n + c) + 6) else { continue };
                                for (sum, product) in sums.iter_mut().zip(weights) {
                                    *sum += square * product;
                                }
                            }
                        }
                    });
                }
                continue;
            }
        };
        slopes.iter_mut().chain(&mut products).for_each(|sum| *sum = 0.0);
        if sliding {
            slid.clear();
            slid.resize(n * n, 0.0);
        }
        let squares = if sliding { &mut slid } else { &mut mass };
        for patch in flat {
            cell::triangle_points(&patch.piece.corners, rule, |x, weight| {
                cell::eval(shapes, cell::natural(x, lo, size), 2.0 / size, &mut values, &mut gradients);
                cell::eval(others, cell::natural(x, corner, step), 2.0 / step, &mut theirs, &mut unused);
                for a in 0..m {
                    let (value, gradient) = (weight * values[a], gradients[a].map(|slope| weight * slope));
                    for b in 0..n {
                        products[a * n + b] += value * theirs[b];
                        for c in 0..3 {
                            slopes[(3 * a + c) * n + b] += gradient[c] * theirs[b];
                        }
                    }
                }
                for (row, first) in squares.chunks_exact_mut(n.max(1)).zip(&theirs) {
                    for (out, second) in row.iter_mut().zip(&theirs) {
                        *out += weight * first * second;
                    }
                }
            });
        }
        if sliding {
            // Held across the face: the traction along the normal against the displacement
            // along it, n nᵀ where a bond has the unit matrix.
            let coefficients = cell::across_coefficients(normal, one.lame());
            for a in 0..m {
                for k in 0..3 {
                    for b in 0..n {
                        let out = (3 * a + k) * 3 * n + 3 * b;
                        for l in 0..3 {
                            across[out + l] += (0..3).map(|c| coefficients[l][k][c] * slopes[(3 * a + c) * n + b]).sum::<f64>();
                            across[out + l] -= beta * normal[k] * normal[l] * products[a * n + b];
                        }
                    }
                }
            }
            for b in 0..n {
                for c in 0..n {
                    for k in 0..3 {
                        for l in 0..3 {
                            own[(3 * b + k) * 3 * n + 3 * c + l] += beta * normal[k] * normal[l] * slid[b * n + c];
                        }
                    }
                }
            }
            continue;
        }
        // Component l of the traction of component k of a mode with the gradient d is
        // Σ_c C[l][k][c] d_c.
        let coefficients = cell::traction_coefficients(normal, [true; 3], one.lame());
        for a in 0..m {
            for k in 0..3 {
                for b in 0..n {
                    let out = (3 * a + k) * 3 * n + 3 * b;
                    for l in 0..3 {
                        across[out + l] += (0..3).map(|c| coefficients[l][k][c] * slopes[(3 * a + c) * n + b]).sum::<f64>();
                    }
                    across[out + k] -= beta * products[a * n + b];
                }
            }
        }
    }
    // K_BB of where the two slide on a curved surface.
    if !round.is_empty() {
        for b in 0..n {
            for c in 0..n {
                let from = 6 * (b.min(c) * n + b.max(c));
                for (at, (k, l)) in PAIRS.into_iter().enumerate() {
                    let value = beta * round[from + at];
                    own[(3 * b + k) * 3 * n + 3 * c + l] += value;
                    if k != l {
                        own[(3 * b + l) * 3 * n + 3 * c + k] += value;
                    }
                }
            }
        }
    }
    // K_BB of where the two are bonded: β ∫ N N′ on each component.
    for b in 0..n {
        for c in 0..n {
            for k in 0..3 {
                own[(3 * b + k) * 3 * n + 3 * c + k] += beta * mass[b * n + c];
            }
        }
    }
    drop(mass);
    // From the modes of the cells to the functions of the elements.
    let (map, their_map) = (one.map(element), other.map(at));
    let functions = map.map_or(m, |map| map.functions());
    let their_functions = their_map.map_or(n, |map| map.functions());
    if let Some(map) = map {
        across = map.rows(m, &across, 3 * n);
    }
    // The transpose: a row for each component of a mode of the second.
    let mut back = vec![0.0; 9 * n * functions];
    for row in 0..3 * functions {
        for column in 0..3 * n {
            back[column * 3 * functions + row] = across[row * 3 * n + column];
        }
    }
    drop(across);
    if let Some(map) = their_map {
        back = map.rows(n, &back, 3 * functions);
        own = map.matrix(n, &own);
    }
    let (width, from) = (3 * (functions + their_functions), 3 * functions);
    let mut block = vec![0.0; width * width];
    for row in 0..3 * their_functions {
        for column in 0..from {
            let value = back[row * from + column];
            block[(from + row) * width + column] = value;
            block[column * width + from + row] = value;
        }
        for column in 0..3 * their_functions {
            block[(from + row) * width + from + column] = own[row * 3 * their_functions + column];
        }
    }
    Ok(block)
}

/// Solve several bodies as one linear static step, joined where the faces a [`Bond`] names
/// touch: bonded, or sliding on each other ([`Grip`]). A body needs supports of its own, or
/// bonds that lead to a body that has some; one with neither is refused before anything is
/// solved. Supports and joints that leave a body a way to slide or to turn are refused as
/// well, with the bodies that can move and how they do in one of the motions that are left.
///
/// Fails like a single body's solve ([`crate::solve()`]), for any of the bodies and for the
/// system of them all, and with [`Error::Invalid`] for a bond that names what is not there,
/// whose faces do not touch, or that finds a support or a load where they do. Before it fails
/// for a singular system it falls back on a larger fictitious stiffness for every body
/// ([`crate::Stats::fictitious`]), as one body's solve does, and on nothing else.
pub fn solve_assembly(parts: &[Part], bonds: &[Bond], limits: &Limits) -> Result<Assembly> {
    solve_marked(parts, bonds, limits, None)
}

/// The bodies of an assembly on their grids ([`solve::prepare`]), with the fictitious stiffness
/// `fictitious` of each. What the separate pieces of material keep in the cut cells of all
/// of them together is held to `islands` ([`ISLAND_NUMBERS`], as for one body): each body has
/// what those before it left, and the one that would pass it is refused before the next is
/// put on its grid.
#[allow(clippy::too_many_arguments)]
fn prepared(
    parts: &[Part],
    lames: &[Lame],
    ties: &[Tie],
    fictitious: &[f64],
    rounds: &mut [Round],
    limits: &Limits,
    marker: Option<Marker>,
    islands: usize,
) -> Result<Vec<Body>> {
    let mut bodies: Vec<Body> = Vec::with_capacity(parts.len());
    let mut left = islands;
    for (at, part) in parts.iter().enumerate() {
        let (Some(lame), Some(fictitious), Some(round)) = (lames.get(at), fictitious.get(at), rounds.get_mut(at)) else {
            return Err(broken("a body is missing"));
        };
        round.hold_islands_to(left);
        // The faces of this body that bonds name. That something holds every body was seen
        // to before ([`solve_marked`]), so none needs a support of its own here.
        let mut bonded = BTreeSet::new();
        for tie in ties {
            if tie.flux == at {
                bonded.extend(&tie.faces);
            }
            if tie.other == at {
                bonded.extend(&tie.others);
            }
        }
        let body = solve::prepare(
            part.surface,
            &part.material,
            lame,
            part.supports,
            part.loads,
            &part.options,
            limits,
            *fictitious,
            marker,
            round,
            Some(&bonded),
        )?;
        left = left.saturating_sub(body.island_numbers());
        bodies.push(body);
    }
    Ok(bodies)
}

/// [`solve_assembly`], dividing the cells of every body that `marker` names when there is one
/// (the unit tests divide cells at a bond with it).
fn solve_marked(parts: &[Part], bonds: &[Bond], limits: &Limits, marker: Option<Marker>) -> Result<Assembly> {
    let ties = ties(parts, bonds)?;
    let mut lames = Vec::with_capacity(parts.len());
    for part in parts {
        lames.push(part.material.lame()?);
        part.options.check()?;
        if part.options.adapt > 0 {
            return Err(Error::Invalid("not supported yet: rounds that follow the solution over several bodies (set adapt to 0)".into()));
        }
    }
    // One system, solved one way: parts that differ are refused here, before anything is
    // integrated.
    solve::one_solver(parts.iter().map(|part| part.options.solver))?;
    // A body is held by a support of its own or by bonds that lead to a body with one.
    let mut groups = Sets::new(parts.len());
    for tie in &ties {
        groups.join(tie.flux, tie.other);
    }
    let supported = |part: &Part| part.supports.iter().any(|support| support.fixed.iter().any(|fixed| *fixed));
    let held: BTreeSet<usize> = parts.iter().enumerate().filter(|(_, part)| supported(part)).map(|(body, _)| groups.find(body)).collect();
    if let Some(body) = (0..parts.len()).find(|body| !held.contains(&groups.find(*body))) {
        return Err(Error::Invalid(format!("nothing holds body {body}: it has no support, and no bond leads from it to a body that has one")));
    }
    let most: Vec<f64> = lames.iter().map(solve::most_fictitious).collect();
    // What a body's solve keeps for the next one: the integrals of its cut cells, which the
    // fictitious stiffness does not change.
    let mut rounds: Vec<Round> = parts.iter().map(|_| Round::default()).collect();
    // Whether the supports and the joints leave a body free is still to be seen: once, for it
    // is the same at every fictitious stiffness.
    let mut unseen = true;
    let mut attempt = |fictitious: &[f64]| -> Result<Assembly> {
        let mut bodies = prepared(parts, &lames, &ties, fictitious, &mut rounds, limits, marker, ISLAND_NUMBERS)?;
        let (joints, areas) = joints(&bodies, &ties, CAPS)?;
        if let Some(bond) = areas.iter().position(|area| !(*area > 0.0)) {
            return Err(Error::Invalid(format!(
                "bond {bond} joins nothing: the faces it names do not touch within its tolerance, or do not face each other"
            )));
        }
        if std::mem::take(&mut unseen)
            && let Some(refusal) = free::left_free(&free::free_motions(parts, &bodies, &joints)?)
        {
            return Err(refusal);
        }
        let solved = solve::system(&mut bodies, &joints, None, limits)?;
        let solutions = bodies.into_iter().zip(solved).map(|(body, solved)| body.finish(solved)).collect::<Result<_>>()?;
        Ok(Assembly { solutions, areas })
    };
    // As small a fictitious stiffness as the factorization allows, as for one body: a step
    // more at a time for every body that has one left. Each pass raises one at least and a
    // body is at most six steps from its largest, so the loop ends.
    let mut fictitious: Vec<f64> = parts.iter().map(|part| part.options.fictitious).collect();
    loop {
        match attempt(&fictitious) {
            Err(Error::Singular(_)) if fictitious.iter().zip(&most).any(|(now, most)| now < most) => {
                for (now, most) in fictitious.iter_mut().zip(&most) {
                    if *now < *most {
                        *now = solve::raised(*now, *most);
                    }
                }
            }
            result => return result,
        }
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_mesh::surface::SurfaceOptions;

    use super::*;
    use crate::solve::tests::blocks;

    /// A box from `lo` to `hi`: the face at the lower end of axis a has the tag 2a, the one at
    /// its upper end 2a + 1.
    pub(super) fn block(lo: [f64; 3], hi: [f64; 3]) -> BoundarySurface {
        blocks(&[(lo, [0, 1, 2].map(|a| hi[a] - lo[a]))])
    }

    /// Cells divided at a bond, in both bodies and to unlike depths: the functions of the cells
    /// above the divided ones reach the bond with those of their children, and a constant
    /// stress still goes through it to rounding.
    #[test]
    fn constant_stress_goes_through_a_bond_between_divided_cells() {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let (stress, meet, end, across) = (100e6, 0.5, 1.0, [0.5, 0.25]);
        let surfaces = [block([0.0; 3], [meet, across[0], across[1]]), block([meet, 0.0, 0.0], [end, across[0], across[1]])];
        let slide = |face: u32, axis: usize| {
            let mut fixed = [false; 3];
            fixed[axis] = true;
            Support { face, fixed, value: [0.0; 3] }
        };
        let near = [slide(0, 0), slide(2, 1), slide(4, 2)];
        let far = [slide(2, 1), slide(4, 2)];
        let loads = [Load::Traction { face: 1, traction: [stress, 0.0, 0.0] }];
        // The cells that touch the plane of the bond, and of those every other one along y a
        // level further.
        let marker = move |level: usize, lo: [f64; 3], size: f64| {
            let touches = lo[0] <= meet + 1e-9 && lo[0] + size >= meet - 1e-9;
            touches && (level == 0 || (level == 1 && ((lo[1] / size).round() as i64) % 2 == 0))
        };
        for (degrees, cells) in [([1, 1], [0.25, 0.125]), ([2, 3], [0.25, 0.125]), ([3, 2], [0.125, 0.25])] {
            let options = |at: usize| Options { degree: degrees[at], refine: 2, depth: 1, ..Options::new(cells[at]) };
            let parts = [
                Part { surface: &surfaces[0], material: steel, supports: &near, loads: &[], options: options(0), curved: &[] },
                Part { surface: &surfaces[1], material: steel, supports: &far, loads: &loads, options: options(1), curved: &[] },
            ];
            let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Bonded };
            let assembly = solve_marked(&parts, &[bond], &Limits::default(), Some(&marker)).unwrap();
            assert!((assembly.areas[0] - across[0] * across[1]).abs() < 1e-14);
            for (body, solution) in assembly.solutions.iter().enumerate() {
                assert!(solution.stats.levels[1] > 0 && solution.stats.levels[2] > 0, "{degrees:?}: levels {:?}", solution.stats.levels);
                let (from, to) = if body == 0 { (0.0, meet) } else { (meet, end) };
                for fx in [0.0, 0.3, 0.77, 0.95, 1.0] {
                    for (fy, fz) in [(0.0, 0.0), (0.4, 0.9), (1.0, 0.5), (0.13, 1.0)] {
                        let x = [from + fx * (to - from), fy * across[0], fz * across[1]];
                        let (u, s) = solution.at(x).unwrap();
                        let exact =
                            [stress * x[0] / steel.young, -steel.poisson * stress * x[1] / steel.young, -steel.poisson * stress * x[2] / steel.young];
                        for i in 0..3 {
                            assert!((u[i] - exact[i]).abs() < 1e-9 * stress * end / steel.young, "{degrees:?}, body {body}: u {u:?} at {x:?}");
                        }
                        assert!(
                            (s[0] - stress).abs() < 1e-9 * stress && s[1..].iter().all(|other| other.abs() < 1e-9 * stress),
                            "{degrees:?}, body {body}: {s:?} at {x:?}"
                        );
                    }
                }
            }
        }
    }

    fn area(polygon: &[[f64; 3]]) -> f64 {
        fan(polygon, 0.0).iter().map(|(_, doubled)| 0.5 * doubled).sum()
    }

    /// Two cubes side by side, each one cell of its grid: the cell owns the twelve triangles
    /// of its cube whole, two of them the face the bond names. Finding where the two touch
    /// reads the one cell of the first cube's tree and its twelve pieces to tell which cells
    /// own a piece of which face, reads the twelve pieces of the cell that owns the bond's
    /// face, looks at the one cell of the other cube's grid and at that cell in its tree,
    /// reads its twelve pieces, and holds each of the first cube's two triangles against the
    /// other's two: forty-three looks. Each of the first two lies on one of the other two (the
    /// faces are cut along the same diagonal) and shares only that diagonal with the other
    /// one: two patches.
    #[test]
    fn finding_where_bonds_touch_has_caps() {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let surfaces = [block([0.0; 3], [0.25; 3]), block([0.25, 0.0, 0.0], [0.5, 0.25, 0.25])];
        let held = [Support { face: 0, fixed: [true; 3], value: [0.0; 3] }];
        let options = Options { degree: 1, depth: 1, ..Options::new(0.25) };
        let parts = [
            Part { surface: &surfaces[0], material: steel, supports: &held, loads: &[], options, curved: &[] },
            Part { surface: &surfaces[1], material: steel, supports: &[], loads: &[], options, curved: &[] },
        ];
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Bonded };
        let ties = ties(&parts, std::slice::from_ref(&bond)).unwrap();
        let lames = [steel.lame().unwrap(); 2];
        let mut rounds = [Round::default(), Round::default()];
        let bodies = prepared(&parts, &lames, &ties, &[options.fictitious; 2], &mut rounds, &Limits::default(), None, ISLAND_NUMBERS).unwrap();
        assert_eq!(bodies.iter().map(|body| body.cut_cells().count()).collect::<Vec<_>>(), vec![1, 1]);
        // Each reaches as far as the corners of its surface do.
        assert!((bodies[0].reach() - 0.25).abs() < 1e-9 && (bodies[1].reach() - 0.5).abs() < 1e-9);
        let needed = Caps { meetings: 1 + 12 + 12 + 1 + 1 + 12 + 2 * 2, patches: 2 };
        let (found, areas) = joints(&bodies, &ties, needed).unwrap();
        assert_eq!((found.pairs.len(), found.patches.len(), found.of(0, 0).len(), found.of(1, 0).len()), (1, 2, 2, 0));
        assert!((areas[0] - 0.0625).abs() < 1e-15);
        for (caps, what) in [(Caps { meetings: 42, ..needed }, "more than 42 looks"), (Caps { patches: 1, ..needed }, "meet in more than 1 pieces")] {
            let error = joints(&bodies, &ties, caps).unwrap_err();
            assert!(matches!(&error, Error::Limit(message) if message.contains(what)), "{caps:?}: {error}");
        }
        // The looks run out at each step as well: at the first body's tree, at its pieces,
        // at the pieces of the cell with the bond's face, at the other body's grid, at its
        // tree, and at its cell's pieces.
        for meetings in [0, 12, 24, 25, 26, 38] {
            assert!(matches!(joints(&bodies, &ties, Caps { meetings, ..needed }), Err(Error::Limit(_))));
        }
        // A tolerance above the cells is refused, whatever the caps.
        let wide = Tie { tolerance: 0.3, ..ties.into_iter().next().unwrap() };
        let error = joints(&bodies, &[wide], CAPS).unwrap_err();
        assert!(matches!(&error, Error::Invalid(message) if message.contains("smallest cells")), "{error}");
    }

    /// A bond on a piece of surface that bounds no material its cell can tell is refused, from
    /// whichever body its traction would be taken. A plate with a wafer beside it on the lowest
    /// plane of its one cell, thinner than the grid tells from that plane (the part of
    /// `a_support_on_a_face_that_nothing_places_is_refused` in `solve.rs`): no point behind
    /// the wafer's lower face places it. A block stands against that face.
    #[test]
    fn a_bond_on_a_face_that_nothing_places_is_refused() {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let plate = blocks(&[([0.6, 0.1, 0.1], [0.3, 0.8, 0.8]), ([0.0, 0.2, 0.2], [5e-13, 0.6, 0.6])]);
        let against = block([-0.5, 0.2, 0.2], [0.0, 0.8, 0.8]);
        let held = [Support { face: 2, fixed: [true; 3], value: [0.0; 3] }];
        let parts = [
            Part {
                surface: &plate,
                material: steel,
                supports: &held,
                loads: &[],
                options: Options { degree: 2, offset: [0.0, 0.1, 0.1], ..Options::new(1.0) },
                curved: &[],
            },
            Part { surface: &against, material: steel, supports: &[], loads: &[], options: Options { degree: 1, ..Options::new(0.5) }, curved: &[] },
        ];
        // The wafer's lower face is face 6 of the first body; the block's upper x face meets it.
        for bond in [
            Bond { first: (0, vec![6]), second: (1, vec![1]), tolerance: 1e-9, grip: Grip::Bonded },
            Bond { first: (1, vec![1]), second: (0, vec![6]), tolerance: 1e-9, grip: Grip::Bonded },
        ] {
            let error = solve_assembly(&parts, &[bond], &Limits::default()).unwrap_err();
            assert!(
                matches!(&error, Error::Limit(message) if message.contains("joins body 0 on a piece of surface that bounds no material")),
                "{error}"
            );
        }
        // The wafer's upper face is moved onto the same plane and no cell holds it: a bond on
        // it is refused as the body is put on its grid, whichever body the bond names first.
        for bond in [
            Bond { first: (0, vec![7]), second: (1, vec![1]), tolerance: 1e-9, grip: Grip::Bonded },
            Bond { first: (1, vec![1]), second: (0, vec![7]), tolerance: 1e-9, grip: Grip::Bonded },
        ] {
            let error = solve_assembly(&parts, &[bond], &Limits::default()).unwrap_err();
            assert!(
                matches!(&error, Error::Invalid(message) if message.contains("a part of face 7, which a bond names, is held by no cell")),
                "{error}"
            );
        }
        // Against the plate itself the block is bonded.
        let plate_alone = blocks(&[([0.0, 0.1, 0.1], [0.3, 0.8, 0.8])]);
        let parts = [Part { surface: &plate_alone, ..parts[0] }, parts[1]];
        let bond = Bond { first: (0, vec![0]), second: (1, vec![1]), tolerance: 1e-9, grip: Grip::Bonded };
        let assembly = solve_assembly(&parts, &[bond], &Limits::default()).unwrap();
        assert!((assembly.areas[0] - 0.6 * 0.6).abs() < 1e-12, "{:?}", assembly.areas);
    }

    /// The rule of a bond is exact on a patch inclined to all three axes of both grids, between
    /// bodies of unlike degrees either way round: more points change nothing, and one point
    /// fewer does.
    #[test]
    fn the_rule_of_a_bond_is_exact_on_an_inclined_patch() {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let surfaces = [block([0.0; 3], [0.25; 3]), block([0.25, 0.0, 0.0], [0.5, 0.25, 0.25])];
        let held = [Support { face: 0, fixed: [true; 3], value: [0.0; 3] }];
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Bonded };
        let patch = Hold { piece: Piece { corners: [[0.05, 0.02, 0.2], [0.22, 0.06, 0.03], [0.08, 0.21, 0.11]], triangle: 0 }, way: Way::Whole };
        for degrees in [[2, 1], [1, 2], [2, 2]] {
            let options = |at: usize| Options { degree: degrees[at], depth: 1, ..Options::new(0.25) };
            let parts = [
                Part { surface: &surfaces[0], material: steel, supports: &held, loads: &[], options: options(0), curved: &[] },
                Part { surface: &surfaces[1], material: steel, supports: &[], loads: &[], options: options(1), curved: &[] },
            ];
            let ties = ties(&parts, std::slice::from_ref(&bond)).unwrap();
            let (lames, mut rounds) = ([steel.lame().unwrap(); 2], [Round::default(), Round::default()]);
            let bodies = prepared(&parts, &lames, &ties, &[options(0).fictitious; 2], &mut rounds, &Limits::default(), None, ISLAND_NUMBERS).unwrap();
            let beta = steel.young / 0.25;
            let block = |points: usize| couple_by(&bodies[0], 0, &bodies[1], 0, &[patch], beta, &gauss_legendre(points)).unwrap();
            let points = rule_points(degrees[0], degrees[1]);
            let (exact, finer, coarser) = (block(points), block(points + 4), block(points - 1));
            assert_eq!(exact, couple(&bodies[0], 0, &bodies[1], 0, &[patch], beta).unwrap());
            let scale = exact.iter().fold(0.0f64, |most, x| most.max(x.abs()));
            let apart = |other: &[f64]| exact.iter().zip(other).fold(0.0f64, |most, (a, b)| most.max((a - b).abs())) / scale;
            assert!(scale > 0.0 && apart(&finer) < 1e-12, "{degrees:?}: {points} points are {:.1e} from {}", apart(&finer), points + 4);
            assert!(apart(&coarser) > 1e-9, "{degrees:?}: {} points are only {:.1e} from {points}", points - 1, apart(&coarser));
        }
    }

    /// Two cubes side by side that slide on each other, of the degrees given, with the curved
    /// surfaces the two are named with: the bond as it was checked, and the cubes on their
    /// grids.
    fn sliding_cubes(degrees: [usize; 2], curved: [&[(u32, Curved)]; 2], grip: Grip) -> (Tie, Vec<Body>) {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let surfaces = [block([0.0; 3], [0.25; 3]), block([0.25, 0.0, 0.0], [0.5, 0.25, 0.25])];
        let held = [Support { face: 0, fixed: [true; 3], value: [0.0; 3] }];
        let options = |at: usize| Options { degree: degrees[at], depth: 1, ..Options::new(0.25) };
        let parts = [
            Part { surface: &surfaces[0], material: steel, supports: &held, loads: &[], options: options(0), curved: curved[0] },
            Part { surface: &surfaces[1], material: steel, supports: &[], loads: &[], options: options(1), curved: curved[1] },
        ];
        let bond = Bond { first: (0, vec![1]), second: (1, vec![0]), tolerance: 1e-9, grip };
        let mut ties = ties(&parts, std::slice::from_ref(&bond)).unwrap();
        let (lames, mut rounds) = ([steel.lame().unwrap(); 2], [Round::default(), Round::default()]);
        let bodies = prepared(&parts, &lames, &ties, &[options(0).fictitious; 2], &mut rounds, &Limits::default(), None, ISLAND_NUMBERS).unwrap();
        (ties.remove(0), bodies)
    }

    /// Where two bodies slide and either of the two faces is named with a curved surface, a
    /// piece is held across that surface, whichever body names it, by the rule of the higher
    /// of the two degrees; where neither is, across its own plane; and bonded, in every
    /// component whatever is named.
    #[test]
    fn a_piece_slides_on_the_surface_either_face_is_named_with() {
        let cylinder = Curved::Cylinder { origin: [0.25, 0.1, 0.0], axis: [0.0, 0.0, 2.0] };
        let other = Curved::Sphere { centre: [0.5, 0.1, 0.1] };
        let on = |body: &Body, face: u32| (0..12).find(|triangle| body.face(*triangle) == Some(face)).unwrap();
        for (degrees, points) in [([2, 1], 7), ([1, 3], 10)] {
            let unit = Curved::Cylinder { origin: [0.25, 0.1, 0.0], axis: [0.0, 0.0, 1.0] };
            for (curved, expected) in [
                ([&[(1, cylinder)][..], &[][..]], Way::AcrossSurface { surface: unit, points }),
                ([&[][..], &[(0, cylinder)][..]], Way::AcrossSurface { surface: unit, points }),
                ([&[(1, cylinder)][..], &[(0, other)][..]], Way::AcrossSurface { surface: unit, points }),
                // A surface of a face the bond does not name counts for nothing.
                ([&[(3, cylinder)][..], &[(5, other)][..]], Way::Across),
                ([&[][..], &[][..]], Way::Across),
            ] {
                let (tie, bodies) = sliding_cubes(degrees, curved, Grip::Sliding);
                assert_eq!(tie.way(&bodies[0], on(&bodies[0], 1), &bodies[1], on(&bodies[1], 0)), expected, "{degrees:?}, {curved:?}");
            }
            let (tie, bodies) = sliding_cubes(degrees, [&[(1, cylinder)], &[(0, other)]], Grip::Bonded);
            assert_eq!(tie.way(&bodies[0], on(&bodies[0], 1), &bodies[1], on(&bodies[1], 0)), Way::Whole);
        }
    }

    /// The blocks between two bodies where a patch slides on a curved surface, on a triangle
    /// inclined to all three axes. On a sphere so large that its normal is the triangle's own
    /// to a billionth they are those of the patch held across the triangle's plane
    /// ([`the_blocks_of_a_joint_that_slides_hold_what_is_across_it`]), entry by entry and so
    /// with every entry of n nᵀ, between unlike degrees either way round; on a cylinder near
    /// the patch they are others.
    #[test]
    fn a_patch_that_slides_on_a_curved_surface_is_coupled_across_its_normal() {
        let piece = Piece { corners: [[0.15, 0.1, 0.125], [0.06, 0.24, 0.1], [0.09, 0.08, 0.25]], triangle: 3 };
        for (degrees, points) in [([2, 1], 7), ([1, 2], 7)] {
            let bodies = tilted(degrees);
            let normal = bodies[0].normal(3).unwrap();
            let beta = 210e9 / 0.5;
            let block = |way: Way| couple(&bodies[0], 0, &bodies[1], 0, &[Hold { piece, way }], beta).unwrap();
            let flat = block(Way::Across);
            let far =
                block(Way::AcrossSurface { surface: Curved::Sphere { centre: [0, 1, 2].map(|i| piece.corners[0][i] - 1e9 * normal[i]) }, points });
            let near = block(Way::AcrossSurface { surface: Curved::Cylinder { origin: [0.0; 3], axis: [0.0, 1.0, 0.0] }, points });
            let scale = flat.iter().fold(0.0f64, |most, x| most.max(x.abs()));
            let apart = |other: &[f64]| flat.iter().zip(other).fold(0.0f64, |most, (a, b)| most.max((a - b).abs())) / scale;
            assert!(scale > 0.0 && apart(&far) < 1e-7, "{degrees:?}: {:.2e}", apart(&far));
            assert!(apart(&near) > 1e-3, "{degrees:?}: {:.2e}", apart(&near));
            // And both are other than the blocks of a bond.
            assert!(apart(&block(Way::Whole)) > 1e-3);
        }
    }

    /// The traction of a bond is taken from the less rigid of its two bodies, the one with the
    /// smaller shear modulus, whichever the bond names first, and from the first where they
    /// are alike.
    #[test]
    fn the_softer_body_gives_the_traction() {
        let surface = block([0.0; 3], [1.0; 3]);
        let of = |young: f64, poisson: f64| Part {
            surface: &surface,
            material: Material { young, poisson, density: 0.0 },
            supports: &[],
            loads: &[],
            options: Options::new(0.5),
            curved: &[],
        };
        let part = |young: f64| of(young, 0.3);
        let bond = |first: usize, second: usize| Bond { first: (first, vec![1]), second: (second, vec![0, 2]), tolerance: 1e-9, grip: Grip::Bonded };
        let read = |ties: Vec<Tie>| {
            (ties[0].flux, ties[0].faces.iter().copied().collect::<Vec<_>>(), ties[0].other, ties[0].others.iter().copied().collect::<Vec<_>>())
        };
        let parts = [part(210e9), part(70e9), part(210e9)];
        assert_eq!(read(ties(&parts, &[bond(0, 1)]).unwrap()), (1, vec![0, 2], 0, vec![1]));
        assert_eq!(read(ties(&parts, &[bond(1, 0)]).unwrap()), (1, vec![1], 0, vec![0, 2]));
        assert_eq!(read(ties(&parts, &[bond(0, 2)]).unwrap()), (0, vec![1], 2, vec![0, 2]));
        assert_eq!(read(ties(&parts, &[bond(2, 0)]).unwrap()), (2, vec![1], 0, vec![0, 2]));
        // The shear modulus, not Young's: 80 GPa of 200 at ν = 0.25 are below 82 GPa of 180
        // at ν = 0.1, and the two are alike in 200 at ν = 0.25 and 160 at ν = 0.
        let parts = [of(200e9, 0.25), of(180e9, 0.1), of(160e9, 0.0)];
        assert_eq!(read(ties(&parts, &[bond(1, 0)]).unwrap()), (0, vec![0, 2], 1, vec![1]));
        assert_eq!(read(ties(&parts, &[bond(0, 2)]).unwrap()).0, 0);
        assert_eq!(read(ties(&parts, &[bond(2, 0)]).unwrap()).0, 2);
    }

    /// A tetrahedron whose fourth face (the triangle 3) is inclined to all three axes, and a
    /// cube, on their grids of the degrees given, one cell each. They do not touch: the tests
    /// hand the blocks between the two a patch of their own.
    fn tilted(degrees: [usize; 2]) -> Vec<Body> {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let corners = [[0.0; 3], [0.3, 0.0, 0.0], [0.0, 0.4, 0.0], [0.0, 0.0, 0.5]];
        let faces = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        let options = SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() };
        let surfaces = [BoundarySurface::new(&corners, &faces, &[0, 1, 2, 3], &options).unwrap(), block([0.0; 3], [0.5; 3])];
        let held = [Support { face: 0, fixed: [true; 3], value: [0.0; 3] }];
        let options = |at: usize| Options { degree: degrees[at], depth: 1, ..Options::new(0.5) };
        let parts = [
            Part { surface: &surfaces[0], material: steel, supports: &held, loads: &[], options: options(0), curved: &[] },
            Part { surface: &surfaces[1], material: steel, supports: &[], loads: &[], options: options(1), curved: &[] },
        ];
        let bond = Bond { first: (0, vec![3]), second: (1, vec![0]), tolerance: 1e-9, grip: Grip::Sliding };
        let ties = ties(&parts, std::slice::from_ref(&bond)).unwrap();
        let (lames, mut rounds) = ([steel.lame().unwrap(); 2], [Round::default(), Round::default()]);
        prepared(&parts, &lames, &ties, &[options(0).fictitious; 2], &mut rounds, &Limits::default(), None, ISLAND_NUMBERS).unwrap()
    }

    /// The blocks between two bodies where a patch slides on a triangle inclined to all three
    /// axes, against what the form gives for displacements that are constant or linear: with A
    /// the patch's area and n its normal, K_BB is β A n nᵀ between two constant displacements
    /// of the second body, and K_AB the same with the other sign between one of each body;
    /// for a displacement g · x of the first body in the component k, K_AB has the traction
    /// along the normal, λ g_k + 2μ n_k (n · g), less β times the displacement along the
    /// normal at the middle of the patch, times A n. Every entry of n nᵀ counts on such a
    /// triangle: the second body moved along the face is held by nothing.
    #[test]
    fn the_blocks_of_a_joint_that_slides_hold_what_is_across_it() {
        let piece = Piece { corners: [[0.15, 0.1, 0.125], [0.06, 0.24, 0.1], [0.09, 0.08, 0.25]], triangle: 3 };
        let [a, b, c] = piece.corners;
        let doubled = cross(sub(b, a), sub(c, a));
        let (area, middle) = (0.5 * dot(doubled, doubled).sqrt(), [0, 1, 2].map(|i| (a[i] + b[i] + c[i]) / 3.0));
        let slope = [0.7, -1.3, 0.4];
        for degrees in [[2, 1], [1, 2]] {
            let bodies = tilted(degrees);
            let (one, other) = (&bodies[0], &bodies[1]);
            let normal = one.normal(3).unwrap();
            // The patch lies on the triangle, whose normal has no small component.
            assert!(dot(normal, sub(a, [0.3, 0.0, 0.0])).abs() < 1e-15 && normal.iter().all(|n| n.abs() > 0.4), "{normal:?}");
            assert!(one.map(0).is_none() && other.map(0).is_none());
            let (first, width) = (3 * one.shapes().len(), 3 * (one.shapes().len() + other.shapes().len()));
            let beta = 210e9 / 0.5;
            let block = couple(one, 0, other, 0, &[Hold { piece, way: Way::Across }], beta).unwrap();
            assert_eq!(block.len(), width * width);
            // The numbers of a displacement that is `field` in the component k: its values at
            // the corners of the cell on the modes of the corners (a function that is linear
            // has nothing of the other modes).
            let numbers = |body: &Body, from: usize, k: usize, field: &dyn Fn([f64; 3]) -> f64| {
                let (lo, size) = body.frame(0).unwrap();
                let mut u = vec![0.0; width];
                for corner in 0..8usize {
                    u[from + 3 * body.shapes().vertex(corner) + k] = field([0, 1, 2].map(|i| lo[i] + size * ((corner >> i) & 1) as f64));
                }
                u
            };
            let between = |u: &[f64], v: &[f64]| (0..width).map(|i| u[i] * (0..width).map(|j| block[i * width + j] * v[j]).sum::<f64>()).sum::<f64>();
            let close = |found: f64, expected: f64, what: &str| {
                assert!((found - expected).abs() < 1e-10 * beta * area, "{degrees:?}, {what}: {found:e} against {expected:e}");
            };
            let lame = one.lame();
            for k in 0..3 {
                for l in 0..3 {
                    let held = beta * area * normal[k] * normal[l];
                    let (ours, theirs) = (numbers(one, 0, k, &|_| 1.0), numbers(other, first, l, &|_| 1.0));
                    close(between(&numbers(other, first, k, &|_| 1.0), &theirs), held, "K_BB");
                    close(between(&ours, &theirs), -held, "K_AB");
                    close(between(&theirs, &ours), -held, "its transpose");
                    let traction = lame.lambda * slope[k] + 2.0 * lame.mu * normal[k] * dot(normal, slope);
                    let expected = area * normal[l] * (traction - beta * normal[k] * dot(slope, middle));
                    close(between(&numbers(one, 0, k, &|x| dot(slope, x)), &theirs), expected, "K_AB of a linear displacement");
                }
            }
        }
    }

    /// A triangle no higher than the least height is no part of where two pieces meet, and one
    /// a little higher is; the least height is what the cuts are rounded by, a part of the size
    /// of the two pieces wherever they are, and what the solves may have moved the surfaces.
    #[test]
    fn a_sliver_of_a_polygon_is_no_patch() {
        let strip = |height: f64| [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, height, 0.0]];
        assert!(fan(&strip(0.5e-12), 1e-12).is_empty());
        let kept = fan(&strip(4e-12), 1e-12);
        assert!(kept.len() == 1 && (kept[0].1 - 4e-12).abs() < 1e-24, "{kept:?}");
        // A square is two triangles; a sliver beside a triangle leaves the triangle.
        let square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        assert_eq!(fan(&square, 1e-12).iter().map(|(_, doubled)| *doubled).collect::<Vec<_>>(), vec![1.0, 1.0]);
        let beside = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0 - 1e-13, 1.0, 0.0]];
        assert_eq!(fan(&beside, 1e-12).len(), 1);
        // Nothing of fewer corners than three, and nothing of numbers that are none.
        assert!(fan(&square[..2], 1e-12).is_empty() && fan(&[], 1e-12).is_empty());
        assert!(fan(&[[f64::NAN; 3]; 3], 1e-12).is_empty() && fan(&square, f64::NAN).is_empty());

        // The least height: of the size of the pieces, the same wherever they are; of how far
        // the surfaces reach that they are cut from; and what the surfaces were moved besides.
        let (first, second) = ([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]], [[0.5, 0.0, 0.0], [2.5, 0.0, 0.0], [0.5, 2.0, 0.0]]);
        assert_eq!(least_height(&first, &second, 0.0, 4.0), 2.5 * SLIVER + 4.0 * CUT);
        assert_eq!(least_height(&first, &second, 3e-10, 4.0), 3e-10 + 2.5 * SLIVER + 4.0 * CUT);
        let far = |piece: [[f64; 3]; 3]| piece.map(|corner| [corner[0] + 524288.0, corner[1], corner[2] - 1048576.0]);
        assert_eq!(least_height(&far(first), &far(second), 0.0, 2097152.0), 2.5 * SLIVER + 2097152.0 * CUT);
    }

    /// The largest coordinate of pieces, whatever its sign: how far a surface reaches that has
    /// no more than them.
    fn reach(pieces: &[[[f64; 3]; 3]]) -> f64 {
        pieces.iter().flatten().flatten().fold(0.0f64, |most, x| most.max(x.abs()))
    }

    /// A corner that a cell cuts from a triangle is rounded by the size of the triangle and
    /// not by its own: where a triangle reaches a million times as far as the cell is wide,
    /// the corners of what the cell cuts from it are farther from the triangle's plane than
    /// [`CUT`] of their own coordinates, and nearer than a piece's half of [`CUT`] of the
    /// triangle's.
    #[test]
    fn the_corners_of_a_piece_are_rounded_by_the_size_of_its_triangle() {
        let far = 1048576.0;
        // The plane goes through the origin, so a corner's distance from it is read from
        // the corner's own small coordinates, to a rounding of them.
        let triangle = [[0.0; 3], [far, 0.3 * far, 0.1 * far], [0.2 * far, far, -0.3 * far]];
        let normal = cross(triangle[1], triangle[2]);
        let length = dot(normal, normal).sqrt();
        let corners = crate::grid::clip(&triangle, [0.35, 0.4, -0.35], [0.85, 0.9, 0.15]);
        assert!(corners.len() >= 3, "{corners:?}");
        let own = corners.iter().flat_map(|(corner, _)| corner).fold(0.0f64, |most, x| most.max(x.abs()));
        let off = corners.iter().map(|(corner, _)| (dot(*corner, normal) / length).abs()).fold(0.0f64, f64::max);
        assert!(own < 1.0 && off > CUT * own, "{off:e} from the plane, corners within {own}");
        assert!(off < 0.5 * CUT * reach(&[triangle]), "{off:e} from the plane");
    }

    /// Two pieces meet in the same polygon wherever the two are: a common move of both, along
    /// their normal or in their plane, changes not a bit of it. One pair shares a strip far
    /// narrower than the pieces are wide, which is kept there as here; the other crosses at
    /// points that are no numbers of the grid of floating point (a third of the way along a
    /// side), which a cut in the coordinates of where the pieces are would round by how far
    /// away that is.
    #[test]
    fn two_pieces_meet_in_the_same_polygon_wherever_they_are() {
        let width = 1.0 / 4194304.0;
        let first = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        // The same triangle from the other side, moved along x until only a corner of that
        // width is left under the first.
        let strip = [[2.0 - width, 0.0, 0.0], [2.0 - width, 2.0, 0.0], [4.0 - width, 0.0, 0.0]];
        // A triangle two of whose sides cross the first's side along x a third of the way up.
        let across = [[0.5, -1.0, 0.0], [1.5, 2.0, 0.0], [-0.25, 0.5, 0.0]];
        let up = [0.0, 0.0, 1.0];
        let kept = fan(&meet(&first, up, &strip, 1e-9), least_height(&first, &strip, 1e-9, reach(&[first, strip])));
        assert_eq!(kept.len(), 1);
        assert!((kept[0].1 - width * width).abs() < 1e-12 * width * width, "{} against {}", kept[0].1, width * width);
        let crossed = meet(&first, up, &across, 1e-9);
        assert!(crossed.iter().any(|corner| corner[0] != (corner[0] * 1048576.0).round() / 1048576.0), "{crossed:?}");
        for by in [[0.0, 0.0, 524288.0], [524288.0, 0.0, 0.0], [-1048576.0, 524288.0, 262144.0]] {
            let moved = |piece: [[f64; 3]; 3]| piece.map(|corner| [corner[0] + by[0], corner[1] + by[1], corner[2] + by[2]]);
            for second in [strip, across] {
                let (here, there) = (meet(&first, up, &second, 1e-9), meet(&moved(first), up, &moved(second), 1e-9));
                assert_eq!(there, here, "moved by {by:?}");
            }
            // The strip is kept there as well: it is higher than the pieces are rounded by.
            let least = least_height(&moved(first), &moved(strip), 1e-9, reach(&[moved(first), moved(strip)]));
            assert_eq!(fan(&meet(&moved(first), up, &moved(strip), 1e-9), least), kept, "moved by {by:?}");
        }
    }

    /// Two pieces that lie against each other along a side, on unlike lengths of it, share an
    /// edge and no area: they meet in nothing, near the origin, where the side is one line to
    /// the bit, and far from it at coordinates that are rounded, where it is two lines a
    /// rounding of the coordinates apart.
    #[test]
    fn two_pieces_that_share_an_edge_meet_in_nothing() {
        let first = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        // Beyond the first's longest side, x + y = 2, with a side of its own along it from
        // beyond one end to beyond the other.
        let beside = [[2.5, -0.5, 0.0], [-0.5, 2.5, 0.0], [3.0, 3.0, 0.0]];
        let up = [0.0, 0.0, 1.0];
        assert!(fan(&meet(&first, up, &beside, 1e-9), least_height(&first, &beside, 0.0, reach(&[first, beside]))).is_empty());
        // (Moved in two steps each way: the second rounds the corners.)
        let moved = |piece: [[f64; 3]; 3]| piece.map(|corner| [corner[0] + 524288.0 + 0.3, corner[1] + 1048576.0 + 0.1, corner[2]]);
        let (far, far_beside) = (moved(first), moved(beside));
        // The two sides are no longer one line there, and at these coordinates they come out
        // overlapping: a strip is cut, of a height the rounding of the cuts alone does not
        // cover, and the rounding of the pieces does.
        let met = meet(&far, up, &far_beside, 1e-9);
        assert!(!fan(&met, SLIVER * 4.0).is_empty(), "{met:?}");
        assert!(fan(&met, least_height(&far, &far_beside, 0.0, reach(&[far, far_beside]))).is_empty(), "{met:?}");
    }

    /// The separate pieces of material of all the bodies of an assembly share one cap on what
    /// they keep. Two bodies, each two plates side by side through three cells (the part of
    /// `the_moments_of_separate_pieces_have_a_cap_for_all_cells` in `solve.rs`): each keeps a
    /// set of moments beyond the first in three cells, 5³ numbers at degree 2. With room for
    /// the six sets both are put on their grids; with less the second is refused, having what
    /// the first left; and the first alone is refused with less than its own three.
    #[test]
    fn the_separate_pieces_of_all_bodies_share_one_cap() {
        let steel = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
        let plates = |at: f64| blocks(&[([at + 0.3, 0.1, 0.1], [0.1, 2.8, 0.8]), ([at + 0.6, 0.1, 0.1], [0.3, 2.8, 0.8])]);
        let surfaces = [plates(0.0), plates(4.0)];
        let held = [Support { face: 2, fixed: [true; 3], value: [0.0; 3] }, Support { face: 8, fixed: [true; 3], value: [0.0; 3] }];
        let options = Options { degree: 2, offset: [0.0, 0.1, 0.1], ..Options::new(1.0) };
        let parts = [
            Part { surface: &surfaces[0], material: steel, supports: &held, loads: &[], options, curved: &[] },
            Part { surface: &surfaces[1], material: steel, supports: &held, loads: &[], options, curved: &[] },
        ];
        let lames = [steel.lame().unwrap(); 2];
        let on_grids = |islands: usize| {
            let mut rounds = [Round::default(), Round::default()];
            prepared(&parts, &lames, &[], &[options.fictitious; 2], &mut rounds, &Limits::default(), None, islands)
                .map(|bodies| bodies.iter().map(Body::island_numbers).collect::<Vec<_>>())
        };
        assert_eq!(on_grids(ISLAND_NUMBERS).unwrap(), vec![375, 375]);
        assert_eq!(on_grids(750).unwrap(), vec![375, 375]);
        for (islands, limit) in [(749, 374), (375, 0), (374, 374)] {
            let error = on_grids(islands).unwrap_err();
            let message = format!("there is room for {limit} ");
            assert!(matches!(&error, Error::Limit(text) if text.contains("separate pieces") && text.contains(&message)), "{islands}: {error}");
        }
    }

    #[test]
    fn two_pieces_meet_over_what_they_share() {
        let first = [[0.0, 0.0, 1.0], [2.0, 0.0, 1.0], [0.0, 2.0, 1.0]];
        let up = [0.0, 0.0, 1.0];
        // The same triangle from the other side: all of it, whichever way its corners run.
        let same = [[0.0, 0.0, 1.0], [0.0, 2.0, 1.0], [2.0, 0.0, 1.0]];
        assert!((area(&meet(&first, up, &same, 1e-9)) - 2.0).abs() < 1e-14);
        let turned = [first[0], first[2], first[1]];
        assert!((area(&meet(&turned, up, &same, 1e-9)) - 2.0).abs() < 1e-14);
        // The same shifted by a half along x: the two share x ≥ ½ of the first, a triangle
        // with legs of 1½.
        let shifted = [[0.5, 0.0, 1.0], [2.5, 0.0, 1.0], [0.5, 2.0, 1.0]];
        assert!((area(&meet(&first, up, &shifted, 1e-9)) - 1.125).abs() < 1e-14, "{}", area(&meet(&first, up, &shifted, 1e-9)));
        // Farther than the tolerance: nothing, on either side.
        for apart in [0.01, -0.01] {
            let lifted = same.map(|corner| [corner[0], corner[1], corner[2] + apart]);
            assert!(meet(&first, up, &lifted, 1e-3).len() < 3);
            assert!((area(&meet(&first, up, &lifted, 0.02)) - 2.0).abs() < 1e-14);
        }
        // A piece that leans away is met as far as it is within the tolerance: here from
        // x = 0, where it touches, to x = 1, where it is the tolerance away.
        let leaning = [[0.0, 0.0, 1.0], [0.0, 2.0, 1.0], [2.0, 0.0, 1.2]];
        let met = meet(&first, up, &leaning, 0.1);
        // (The corners are counted from the first corner of the first piece, which is in its
        // plane.)
        assert!(met.iter().all(|corner| corner[0] <= 1.0 + 1e-12 && corner[2].abs() < 1e-15), "{met:?}");
        assert!((area(&met) - 1.5).abs() < 1e-13, "{}", area(&met));
        // Hostile numbers give nothing.
        assert!(meet(&first, [0.0; 3], &same, 1e-9).is_empty());
        assert!(meet(&first, [f64::NAN; 3], &same, 1e-9).is_empty());
    }
}
