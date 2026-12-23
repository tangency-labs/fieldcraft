//! Shell meshing of surfaces: triangles of a target size on the faces of surface (open) bodies,
//! the midsurface models shell elements are made on, conforming wherever faces and bodies share
//! an edge.
//!
//! **Method.** Incremental isotropic remeshing of the face-tagged tessellation (Botsch and
//! Kobbelt, *A remeshing approach to multiresolution modeling*, SGP 2004, 185–192; the feature
//! handling of Botsch, Kobbelt, Pauly, Alliez and Lévy, *Polygon Mesh Processing*, AK Peters 2010,
//! §6.5.3). The tessellation is welded (the bodies' copies of a shared edge become one), then
//! every pass
//! 1. splits the edges longer than 4/3 of the target length at their midpoints,
//! 2. collapses the edges shorter than 4/5 of it, unless the collapse would make an edge longer
//!    than 4/3 or fold a triangle,
//! 3. flips edges inside a face where that brings the vertices' valences nearer 6 (4 on a curve),
//! 4. moves every vertex towards the average of its neighbours in its tangent plane,
//!
//! and puts every new or moved vertex back on the geometry. The target length is the size, or
//! less near a curved face: at most its radius of curvature times the tet mesher's curvature
//! angle per element ([`crate::tet::DEFAULT_CURVATURE_ANGLE`]; the geometric size map of Frey and
//! George, *Mesh Generation*, 2nd ed., Wiley–ISTE 2008), so a small hole or a narrow cylinder keeps
//! enough elements round it that none spans across it, growing away from it by at most
//! [`ShellOptions::growth`] per unit length; split and collapse read it per edge, as in the
//! adaptive remeshing of Dunyach, Vanderhaeghe, Barthe and Botsch (*Adaptive remeshing for
//! real-time mesh deformation*, Eurographics 2013 short papers). A size control wholly inside a
//! triangle, that growth hides from the triangle's edges, is found by a Lipschitz bound on the
//! length field ([`Work::hides_control`]) and the triangle's longest edge split (M.-C. Rivara,
//! *Algorithms for refining triangular grids suitable for adaptive and multigrid techniques*,
//! IJNME 20(4):745–756, 1984); a collapse never hides one again.
//! Last, edges inside faces are flipped
//! to the Delaunay criterion (the two angles facing an edge add up to at most 180°; Lawson,
//! *Software for C¹ surface interpolation*, Mathematical Software III, Academic Press 1977), which
//! removes the needles valence flips leave where curves crowd the mesh.
//!
//! **Features.** An edge of the tessellation is a *curve* edge where the B-rep face changes across
//! it, where it has one triangle (a free edge of a surface) or more than two (where three or more
//! sheets meet, a T-junction of a shell model). Curve edges chain into curves between *corners*:
//! vertices where the curves meet, end, change faces or turn by more than
//! [`ShellOptions::corner_angle`]. Corners never move; a curve vertex stays on its curve (the
//! input polyline of that curve, accurate to the tessellation's chordal tolerance); every other
//! vertex stays on its face (the exact surface when the kernel gives it, else the face's
//! triangles: [`Tessellation::project_trimmed`]). An edge is split or collapsed only along its
//! curve, so every curve keeps its ends and the faces on both sides of it keep sharing their
//! nodes: the mesh conforms across faces and bodies by construction.
//!
//! **Quadrilaterals** ([`ShellKind::Quad4`], [`quad`]): the triangles are remeshed at twice
//! the size, recombined in pairs (as many quadrilaterals as the triangles allow, of the least
//! total 1 − η among those: Blossom-Quad's matching; a pair whose quadrilateral would have a
//! corner within [`POOR_ANGLE`] of nothing or of a straight angle stays two triangles) and every
//! element split once, which makes the mesh all-quad and
//! conforming wherever the triangles were. A face with four sides whose opposite sides take equal
//! counts is meshed instead as a mapped grid ([`mapped`]: transfinite interpolation, Gordon and
//! Hall 1973), and a planar face whose corners are all right angles as a submapped one (Whiteley
//! et al. 1996), on the same side nodes, so it conforms with its neighbours as the split does.
//! Quad-dominant ([`ShellKind::QuadDominant`]): the triangles are remeshed at the size and
//! recombined in pairs the same way, not split, and the grids are drawn on the side nodes themselves.
//! Held curves ([`ShellOptions::held`]) keep the nodes a caller placed on a curve: never moved,
//! none added between them; their ends are corners, the nodes inside follow the curve, whose
//! given geometry measures a corner's turn at its ends.
//!
//! **Blocks.** [`blocks`] gives a planar face's block cuts (a window and a bore apart, a frame round
//! a round hole, an O-grid's cuts, a right-angled face's lattice): `mesh.shell` splits the B-rep's
//! faces with the first two, a swept section lays them into its arrangement as curves.
//! With [`QuadMethod::Field`] ([`lattice`]) a quad-dominant mesh is made another way: the
//! triangles at the size carry Instant Meshes' orientation and position fields, whose lattice
//! points each face is triangulated on and paired, so its rows run along the curves.
//!
//! **Cleanup** ([`ShellOptions::cleanup`], [`cleanup`]): the irregular vertices of a finished
//! quadrilateral mesh, of either method, are made fewer by local topological operations.
//!
//! **Second order** ([`ShellOptions::order`] 2, [`order`]): the finished mesh gets a node on the
//! middle of every element edge, shared by the elements along it: on its chord, or with
//! [`ShellOptions::project_midside`] on the curve or face the edge lies on, where one that would
//! fold an element (its Jacobian not proven positive) goes back on its chord, and the report
//! counts it.
//!
//! **Corners on the edges** ([`ShellOptions::project_corners`], [`corners`]): the finished mesh's
//! nodes inside a curve moved from the tessellation's polyline onto the B-rep edge itself, by the
//! exact geometry [`shell_mesh_on`] is given, where no element folds; at either order, before the
//! mid-side nodes are placed.
//!
//! **Measures.** [`shell_quality`] gives the element counts, the spreads of corner angle, scaled
//! Jacobian, warp and η, the share of regular interior vertices (d4) and the size efficiency τ of
//! a finished mesh ([`measure`]).
//!
//! **Checks.** A collapse, flip, move or split that turns a triangle's normal by more than
//! [`FOLD_ANGLE`] against the triangle before it, turns it over or leaves it without area is not
//! made (a split whose midpoint would do so keeps the midpoint on the chord). Facing and area are
//! decided exactly (Shewchuk's predicates). The finished mesh is checked once more: a triangle
//! turned over against its face, or without area seen from it, fails the mesh rather than
//! reaching the model (docs/architecture.md, Quality). Every loop is bounded: passes, sub-passes,
//! and the element count ([`ShellOptions::max_elements`]); the report says which stopped early.

pub mod blocks;
mod cleanup;
mod corners;
mod exact;
pub mod field;
mod imprint;
mod lattice;
mod mapped;
mod measure;
mod order;
pub mod overlap;
mod quad;
mod repair;
mod segments;
#[cfg(test)]
mod tests;

pub use cleanup::CleanupReport;
pub use imprint::Imprinted;
pub use lattice::{LatticeReport, Leftover};
pub use measure::{PERCENTILES, ShellQuality, Spread, shell_quality};
pub use order::ExactGeometry;

use segments::Segments;

use crate::predicates::Sign;
use crate::size::{LocalSize, Region, RegionSize, SizeField};
use crate::surface::weld::weld;
use crate::tet::geometry::{AnalyticSurface, GradedSize, Tessellation, Tree, closest_on_segment, closest_on_triangle};
use crate::vec3::{add, cross, dist, dot, mid, norm, scale, sub};
use crate::{Error, Result};

type P = [f64; 3];

/// Most passes of [`ShellOptions::passes`].
pub const MAX_PASSES: usize = 50;
/// The defaults of [`ShellOptions`] (and of `mesh.shell`'s parameters).
pub const DEFAULT_CORNER_ANGLE: f64 = 30.0; // degrees
pub const DEFAULT_PASSES: usize = 8;
pub const DEFAULT_MAX_ELEMENTS: usize = 1_000_000;
/// The most pieces of a triangle [`Work::hides_control`] looks at: a control it has not found by
/// then dips below what the edges read by less than the growth over a small part of the triangle.
const HIDDEN_TRIES: usize = 256;
/// Sub-passes of one operation (split or collapse) in a pass; each makes a set of operations that
/// do not touch each other.
const MAX_SUBPASSES: usize = 64;
/// Sub-passes of collapses and of valence flips in one pass: each rebuilds the edge list, and
/// the passes after it carry on, so a pass need not finish them (Botsch and Kobbelt make one
/// sweep of each per pass).
const COLLAPSE_SUBPASSES: usize = 8;
const FLIP_SUBPASSES: usize = 4;
/// The fraction of its target length below which the remesher collapses an edge (Botsch and
/// Kobbelt's 4/5): a curve whose edges a grid would make shorter than this is pulled off its
/// length field.
pub(crate) const COLLAPSE_BELOW: f64 = 0.8;
/// The multiple of its target length above which the remesher splits an edge (Botsch and
/// Kobbelt's 4/3).
const SPLIT_ABOVE: f64 = 4.0 / 3.0;
/// Sub-passes of the closing Delaunay flips.
const DELAUNAY_SUBPASSES: usize = 16;
/// The largest turn (degrees) of a triangle's normal, against the triangle it replaces, that an
/// operation inside one face may make: a larger one is a fold, not the face's curvature. Twice
/// [`DEFAULT_CORNER_ANGLE`]: a face boundary turning by that much has a corner, so a mesh that
/// follows its faces turns by well under it from one triangle to the next.
pub const FOLD_ANGLE: f64 = 2.0 * DEFAULT_CORNER_ANGLE; // degrees
/// The cosine of [`FOLD_ANGLE`]: cos 60° = 1/2 exactly.
const FOLD_COSINE: f64 = 0.5; // the cosine of an angle
/// A triangle with an angle below this (degrees) is poor: Delaunay refinement guarantees every
/// angle above arcsin(1/(2√2)) ≈ 20.7° (J. Ruppert, *A Delaunay refinement algorithm for quality
/// 2-dimensional mesh generation*, J. Algorithms 18(3):548–585, 1995), so a mesh with one is worse
/// than refinement gives.
pub const POOR_ANGLE: f64 = 20.0; // degrees
/// Two angles facing an edge must add up to this much more than 180° (degrees) for a Delaunay
/// flip, so round-off cannot flip an edge back and forth.
const DELAUNAY_SLACK: f64 = 1e-6; // unit-factors: an angle in degrees
/// A triangle's area below which it has none, over the target length h times h + m, m its largest
/// coordinate. The cross product of two edges of at most h has components with rounding error below
/// 4ε·h² (each a difference of two products), so a normal below √3 of that (under 8ε·h²) has no
/// direction, and the area is half the normal. A corner's coordinates are themselves rounded: one
/// put on a line is off it by up to ε·m along each axis (a rounding of half that in each of the
/// product and the sum that place it), √3·ε·m in all, which is an area of up to half that times an
/// edge, so three nodes of a straight edge away from the origin have an area by rounding alone.
const MIN_AREA: f64 = 4.0 * f64::EPSILON;

/// The least area triangle `x` of a mesh of target length `size` may keep ([`MIN_AREA`]).
fn min_area(x: &[P; 3], size: f64) -> f64 {
    let reach = x.iter().flatten().fold(0.0, |m: f64, c| m.max(c.abs()));
    MIN_AREA * size * (size + reach)
}

/// How [`shell_mesh`] meshes.
#[derive(Debug, Clone, PartialEq)]
pub struct ShellOptions {
    /// The target edge length.
    pub size: f64,
    /// A curve turning more than this (degrees) at a vertex has a corner there.
    pub corner_angle: f64,
    /// Remeshing passes (each splits, collapses, flips and smooths).
    pub passes: usize,
    /// Most elements, at any time.
    pub max_elements: usize,
    /// The largest change of element size per unit length away from a curved face, where the
    /// elements are finer ([`length_field`]).
    pub growth: f64,
    /// Triangles, or quadrilaterals ([`quad`]: the triangles remeshed at twice the size,
    /// recombined in pairs and split), or quadrilaterals with triangles where no pair makes a good
    /// one (recombined at the size, not split).
    pub kind: ShellKind,
    /// How a quad-dominant mesh is made ([`ShellKind::QuadDominant`]; the other kinds take only
    /// [`QuadMethod::Fast`]).
    pub method: QuadMethod,
    /// Curves kept as they are ([`HeldCurve`]), so a mesh keeps the nodes a caller placed on a
    /// curve (a swept section's boundary, divided as its neighbours need). An edge between two
    /// consecutive nodes that is not one of the surface's curve edges is refused.
    pub held: Vec<HeldCurve>,
    /// Where the field method's fields are smoothed ([`field::FieldBackend`]): the CPU, or the
    /// registered field device (a GPU). The mesh is made and checked on the CPU either way.
    pub backend: field::FieldBackend,
    /// 1: first-order elements (tri3, quad4); 2: second order, a node on the middle of every edge
    /// (tri6, quad8: [`order`]). Not with held curves yet.
    pub order: u8,
    /// Second order: put the mid-side nodes on the surface and its curves (the exact geometry
    /// [`shell_mesh_on`] is given, else the tessellation's), each element checked and
    /// straightened where a node would fold it ([`order`]); else they stay on their chords
    /// (straight-sided elements, no extra work). Off by default.
    pub project_midside: bool,
    /// Put the nodes inside each curve (a B-rep edge) on the edge itself, not on its
    /// tessellation's polyline: the exact geometry [`shell_mesh_on`] is given, where no element
    /// would fold ([`corners`]); nothing without one. Either order. Not with held curves. Off by
    /// default: it moves the nodes of every first-order mesh with curved edges.
    pub project_corners: bool,
    /// Quadrilateral kinds: refill small cavities round irregular vertices with more regular
    /// patterns, where the worst quality around does not drop ([`cleanup`]). Off by default.
    pub cleanup: bool,
    /// Local sizes (`mesh.size.set`'s face, box and sphere controls, in the surface's units):
    /// the length at a point is at most each one's size plus its own growth rate, or else `growth`, times the distance to it,
    /// as in the tet and hex meshers. With quadrilaterals, a face one refines is meshed by the
    /// free method, not as a grid ([`ShellReport::left_out`]). The field method's lattice has one
    /// spacing, so a control that refines the surface is refused there.
    pub locals: Vec<LocalSize>,
}

/// A curve [`shell_mesh`] keeps as given ([`ShellOptions::held`]).
#[derive(Debug, Clone, PartialEq)]
pub struct HeldCurve {
    /// Its nodes in order (input points, two or more; first == last for a closed curve): never
    /// moved, no node added between them. Its ends are corners; the nodes inside are not.
    pub nodes: Vec<P>,
    /// With [`ShellKind::Quad4`], the node the split puts on each edge (one fewer than `nodes`);
    /// else empty.
    pub mids: Vec<P>,
    /// The curve from its first node to its last (two points or more): a corner's turn at its
    /// ends is measured along it.
    pub geometry: Vec<P>,
}

/// A held curve on the working mesh: its nodes (vertices) and its geometry.
#[derive(Debug, Clone)]
struct HeldChain {
    nodes: Vec<u32>,
    geometry: Vec<P>,
}

/// The held curves on the working mesh: each edge (low, high) with the node the split puts on
/// it, the chains, and each edge's chain.
struct Held {
    edges: std::collections::BTreeMap<(u32, u32), Option<P>>,
    chains: Vec<HeldChain>,
    chain_of: std::collections::BTreeMap<(u32, u32), usize>,
}

/// The elements of a shell mesh.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ShellKind {
    #[default]
    Tri3,
    Quad4,
    /// Quadrilaterals, and triangles where recombining would make a poor quadrilateral.
    QuadDominant,
}

/// How a quad-dominant shell mesh is made.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum QuadMethod {
    /// The triangles recombined by Blossom-Quad's matching, with mapped, submapped and O-grid
    /// faces ([`quad`]); every kind.
    #[default]
    Fast,
    /// Option D of #1353: lattice points of Instant Meshes' fields, triangulated per face and
    /// paired ([`lattice`]): quad-dominant only, rows along the curves and across blends.
    Field,
}

impl Default for ShellOptions {
    fn default() -> Self {
        ShellOptions {
            size: 1.0,
            corner_angle: DEFAULT_CORNER_ANGLE,
            passes: DEFAULT_PASSES,
            max_elements: DEFAULT_MAX_ELEMENTS,
            growth: fieldcraft_model::sizes::DEFAULT_GROWTH,
            kind: ShellKind::Tri3,
            held: Vec::new(),
            method: QuadMethod::Fast,
            backend: field::FieldBackend::Cpu,
            order: 1,
            project_midside: false,
            project_corners: false,
            cleanup: false,
            locals: Vec::new(),
        }
    }
}

impl ShellOptions {
    /// Whether the kind, the method and the backend go together. [`shell_mesh`] checks it too; a
    /// caller with costly geometry to prepare asks first.
    pub fn check_method(&self) -> Result<()> {
        if self.method != QuadMethod::Field && self.backend == field::FieldBackend::Device {
            return Err(Error::Invalid("the GPU backend smooths the field method's fields: mesh with the field method, or on the CPU".into()));
        }
        if self.cleanup && self.kind == ShellKind::Tri3 {
            return Err(Error::Invalid("the cleanup changes quadrilaterals: mesh with a quadrilateral kind".into()));
        }
        match (self.method, self.kind) {
            (QuadMethod::Fast, _) | (QuadMethod::Field, ShellKind::QuadDominant) => Ok(()),
            (QuadMethod::Field, ShellKind::Tri3) => Err(Error::Invalid("the field method makes quadrilaterals: mesh with a quadrilateral kind".into())),
            (QuadMethod::Field, ShellKind::Quad4) => Err(Error::Unsupported(
                "not supported yet: an all-quadrilateral mesh by the field method (#1353); allow triangles for a quad-dominant mesh, or use the fast method for all quadrilaterals".into(),
            )),
        }
    }
}

/// The surface to mesh: a face-tagged triangle soup (all the bodies together, faces numbered
/// across them), triangles counter-clockwise seen from the side the shell's normal points to.
#[derive(Debug, Clone, Copy)]
pub struct ShellInput<'a> {
    pub positions: &'a [P],
    pub triangles: &'a [[u32; 3]],
    /// Each triangle's face, numbered from 0 densely (below the number of triangles or of
    /// analytic surfaces).
    pub tri_face: &'a [u32],
    /// Copies of one point closer than this are the same point.
    pub weld_distance: f64,
    /// Per face, its exact surface when known.
    pub analytic: &'a [Option<AnalyticSurface>],
    /// A free edge within this of another face is imprinted on it (0: none is).
    pub imprint_distance: f64,
}

/// A curve of the input: the faces it bounds and its polyline (closed curves repeat no point).
#[derive(Debug, Clone, PartialEq)]
pub struct Curve {
    /// The faces of the triangles along it, ascending, without repeats.
    pub faces: Vec<u32>,
    pub points: Vec<P>,
    pub closed: bool,
}

/// A curve edge of the triangles: its length, its ends and its range of the edge list.
type CurveEdge = (f64, u32, u32, std::ops::Range<usize>);

/// What [`shell_mesh`] did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ShellReport {
    pub passes: usize,
    pub splits: usize,
    pub collapses: usize,
    pub flips: usize,
    pub curves: usize,
    pub corners: usize,
    /// The smallest and largest element corner angles, in degrees.
    pub min_angle: f64,
    pub max_angle: f64,
    /// Elements with an angle below [`POOR_ANGLE`].
    pub poor: usize,
    /// Quadrilateral meshes: triangle pairs recombined before the split.
    pub recombined: usize,
    /// Quadrilateral meshes: faces meshed as mapped grids, and as submapped ones ([`mapped`]).
    pub mapped: usize,
    pub submapped: usize,
    /// Quadrilateral meshes: faces round one hole meshed as O-grids, and disks as butterflies
    /// ([`mapped`]).
    pub o_grids: usize,
    /// Quadrilateral meshes: the elements the free method made outside the grids (recombined
    /// pairs and triangles left), before the split; none when every face is a grid.
    pub free_elements: usize,
    /// Quadrilateral meshes: node moves made to improve a worst corner outside 30°–150°.
    pub optimized: usize,
    /// Quad-dominant meshes: the flips and moves that lifted a triangle's corner under
    /// [`POOR_ANGLE`] before the recombination.
    pub unslivered: usize,
    /// The field method's meshes: curves not divided into the number of equal segments nearest
    /// the size (the triangles around them were in the way).
    pub undivided_curves: usize,
    /// Edges with one triangle (free edges) and with more than two (junctions).
    pub free_edges: usize,
    pub junction_edges: usize,
    /// Free edges joined to the faces they lie on.
    pub imprinted: Imprinted,
    /// The sub-pass caps reached, each in the last pass that ran it.
    pub stopped: Stopped,
    /// Quadrilateral meshes: the faces planned as O-grids, bands or butterflies and left to the
    /// free method, each with why ([`mapped`]).
    pub left_out: Vec<(u32, String)>,
    /// What the field method did ([`QuadMethod::Field`]).
    pub lattice: Option<LatticeReport>,
    /// What the cleanup did, when asked for ([`ShellOptions::cleanup`]).
    pub cleanup: Option<CleanupReport>,
    /// Second-order meshes: the mid-side nodes put back on their chords because on the surface
    /// they would fold an element ([`order`]).
    pub straightened: usize,
    /// Second-order meshes: the elements those nodes would have folded, numbered as
    /// [`ShellMesh::curve_edges`] numbers them (quadrilaterals first, then triangles).
    pub straightened_elements: Vec<u32>,
    /// Second-order meshes projected with exact geometry ([`shell_mesh_on`]): the mid-side nodes
    /// it gave no point near the tessellation for, which stay on the tessellation's geometry
    /// ([`order`]).
    pub exact_fallbacks: usize,
    /// With [`ShellOptions::project_corners`]: the nodes moved onto their B-rep edges
    /// ([`corners`]), those the exact geometry gave no point to keep for, and those kept on the
    /// polyline because on the edge they would fold an element.
    pub corners_projected: usize,
    pub corner_fallbacks: usize,
    pub corners_kept: usize,
}

/// Which sub-pass caps [`shell_mesh`] reached, each in the
/// last pass that ran it: the mesh is valid, but that operation had more to do.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Stopped {
    /// Splits: edges may be left longer than asked.
    pub split: bool,
    /// Collapses: edges may be left shorter than asked.
    pub collapse: bool,
    /// Valence flips: valences may be further from 6 than they could be.
    pub flip: bool,
    /// The closing Delaunay flips: a few triangles may be thinner than they could be.
    pub delaunay: bool,
    /// Quadrilateral meshes: the moves that improve the worst corners; a few corners may be
    /// further from square than they could be.
    pub quality: bool,
    /// Quad-dominant meshes: the flips and moves that lift triangle corners under
    /// [`POOR_ANGLE`]; a few may be left.
    pub slivers: bool,
}

impl Stopped {
    /// Whether any cap was reached.
    pub fn any(&self) -> bool {
        self.split || self.collapse || self.flip || self.delaunay || self.quality || self.slivers
    }
}

/// A shell mesh of triangles (tri3), quadrilaterals (quad4), or both (quad-dominant). A
/// second-order mesh also gives each element's mid-side nodes.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ShellMesh {
    pub points: Vec<P>,
    /// Counter-clockwise seen from the input triangles' side.
    pub triangles: Vec<[u32; 3]>,
    pub tri_face: Vec<u32>,
    /// Counter-clockwise seen from the input triangles' side.
    pub quads: Vec<[u32; 4]>,
    pub quad_face: Vec<u32>,
    pub curves: Vec<Curve>,
    /// The element edges on curves: (element, edge number from 1 (edge k joins corners k and
    /// k + 1), curve). Elements count the quadrilaterals first, then the triangles.
    pub curve_edges: Vec<(u32, u8, u32)>,
    /// Second-order meshes: each triangle's mid-side nodes, of its edges 1–2, 2–3 and 3–1 (the
    /// model's tri6 order after the corners); else empty.
    pub tri_mids: Vec<[u32; 3]>,
    /// Second-order meshes: each quadrilateral's mid-side nodes, of its edges 1–2, 2–3, 3–4 and
    /// 4–1 (the model's quad8 order after the corners); else empty.
    pub quad_mids: Vec<[u32; 4]>,
    pub report: ShellReport,
}

/// Where a vertex may go.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Place {
    Face(u32),
    Curve(u32),
    Corner,
}

fn index(n: usize) -> Result<u32> {
    u32::try_from(n).map_err(|_| Error::Limit(format!("{n} items exceed the mesh's index range")))
}

fn normal(a: P, b: P, c: P) -> P {
    cross(sub(b, a), sub(c, a))
}

/// The edges of `tris` as (smaller vertex, larger vertex, triangle), sorted: bucketed by the
/// smaller vertex (linear in the edges), each bucket (a vertex's few edges) sorted.
fn edge_list(tris: &[[u32; 3]]) -> Vec<(u32, u32, u32)> {
    let n = tris.iter().flatten().max().map_or(0, |&v| v as usize + 1);
    let all = || tris.iter().enumerate().flat_map(|(t, tri)| (0..3).map(move |k| (tri[k], tri[(k + 1) % 3], t as u32)));
    let mut start = vec![0usize; n + 1];
    for (a, b, _) in all() {
        if let Some(c) = start.get_mut(a.min(b) as usize + 1) {
            *c += 1;
        }
    }
    for i in 0..n {
        let before = start.get(i).copied().unwrap_or(0);
        if let Some(c) = start.get_mut(i + 1) {
            *c += before;
        }
    }
    let mut next = start.clone();
    let mut edges = vec![(0u32, 0u32, 0u32); tris.len() * 3];
    for (a, b, t) in all() {
        if let Some(slot) = next.get_mut(a.min(b) as usize)
            && let Some(e) = edges.get_mut(*slot)
        {
            *e = (a.min(b), a.max(b), t);
            *slot += 1;
        }
    }
    for w in start.windows(2) {
        if let Some(bucket) = edges.get_mut(w[0]..w[1]) {
            bucket.sort_unstable();
        }
    }
    edges
}

/// Runs of `edges` with the same vertices: (a, b, range).
fn edge_groups(edges: &[(u32, u32, u32)]) -> Vec<(u32, u32, std::ops::Range<usize>)> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < edges.len() {
        let (a, b, _) = edges[i];
        let mut j = i + 1;
        while edges.get(j).is_some_and(|e| e.0 == a && e.1 == b) {
            j += 1;
        }
        out.push((a, b, i..j));
        i = j;
    }
    out
}

/// A list per vertex, all in one array (compressed rows): building `Vec<Vec<_>>` for a million
/// vertices every sub-pass costs more than the remeshing itself.
struct Rows<T = u32> {
    start: Vec<usize>,
    items: Vec<T>,
}

impl<T: Copy + Default> Rows<T> {
    /// The rows of `n` vertices from (vertex, item) pairs, each row in the pairs' order.
    fn build<I: Iterator<Item = (u32, T)>>(n: usize, pairs: impl Fn() -> I) -> Rows<T> {
        let mut start = vec![0usize; n + 1];
        for (v, _) in pairs() {
            if let Some(c) = start.get_mut(v as usize + 1) {
                *c += 1;
            }
        }
        for i in 0..n {
            let before = start.get(i).copied().unwrap_or(0);
            if let Some(c) = start.get_mut(i + 1) {
                *c += before;
            }
        }
        let mut next = start.clone();
        let mut items = vec![T::default(); start.last().copied().unwrap_or(0)];
        for (v, x) in pairs() {
            if let Some(slot) = next.get_mut(v as usize)
                && let Some(item) = items.get_mut(*slot)
            {
                *item = x;
                *slot += 1;
            }
        }
        Rows { start, items }
    }

    fn of(&self, v: u32) -> &[T] {
        match (self.start.get(v as usize), self.start.get(v as usize + 1)) {
            (Some(&a), Some(&b)) => self.items.get(a..b).unwrap_or(&[]),
            _ => &[],
        }
    }
}

/// Vertices smoothed and midpoints projected per parallel task (a constant of the algorithm,
/// so the result does not depend on the thread count).
const GRAIN: usize = 1024;

/// The working mesh.
struct Work<'a> {
    points: Vec<P>,
    place: Vec<Place>,
    tris: Vec<[u32; 3]>,
    face: Vec<u32>,
    curves: Vec<Curve>,
    /// Each curve's segments, indexed for [`Work::on_curve`].
    segments: Vec<Segments>,
    /// The curves that end at each corner (by vertex), sorted.
    corner_curves: std::collections::BTreeMap<u32, Vec<u32>>,
    /// The curve of every curve edge by vertices (low, high), from the chaining in
    /// [`Work::classify`], carried through every split, collapse and renumbering (flips never
    /// touch a curve edge).
    curve_of: std::collections::BTreeMap<(u32, u32), u32>,
    target: &'a Tessellation,
    size: f64,
    /// The target length ([`length_field`]).
    lengths: GradedSize,
    /// The local sizes evaluated exactly ([`exact_field`]), so a control finer than the
    /// background grid's cell keeps its size: the target length is the smaller of the two.
    exact: Option<LocalLengths>,
    /// The held edges ([`ShellOptions::held`]) by vertices (low, high), with their midpoints.
    held: std::collections::BTreeMap<(u32, u32), Option<P>>,
    /// The held curves, each edge's curve, and every node of them (never moved or removed).
    held_chains: Vec<HeldChain>,
    held_chain: std::collections::BTreeMap<(u32, u32), usize>,
    fixed: std::collections::BTreeSet<u32>,
    /// Whether the quadrilateral stage splits every element (all quadrilaterals) or keeps the
    /// recombined ones and the triangles left.
    halve: bool,
    max_elements: usize,
    /// The faces a local size refines below the remesh length somewhere: meshed by the free
    /// method, which follows the length field, not as grids of even counts.
    refined: std::collections::BTreeSet<u32>,
    report: ShellReport,
}

/// The faces of `surface` (points, triangles, each triangle's face) where one of `locals`, with
/// its own growth rate or else `growth`, asks for less than `remesh` somewhere: `scale_up` takes the controls'
/// element sizes to the remesh's lengths (twice for quadrilaterals), as [`length_field`] does.
/// A control asks for less within `reach = (remesh − size) / rate` of its region, so a face
/// is refined when one of its triangles comes that close to the region ([`region_to_triangle`]),
/// at its vertices or inside (a small sphere in the middle of a large face). Controls not finer
/// than `remesh` are skipped before any distance.
fn refined_faces(
    remesh: f64,
    scale_up: f64,
    growth: f64,
    surface: (&[P], &[[u32; 3]], &[u32]),
    locals: &[LocalSize],
) -> std::collections::BTreeSet<u32> {
    let (points, tris, face) = surface;
    let mut out = std::collections::BTreeSet::new();
    // Each refining control with its reach and its region's bounds grown by it.
    let reaching: Vec<(&Region, f64, P, P)> = locals
        .iter()
        .filter_map(|l| {
            // As `LocalSize::scaled`, without a copy of the region.
            let (region, h, g) = (&l.region, l.size * scale_up, l.growth.unwrap_or(growth) * scale_up);
            if !(h > 0.0 && h < remesh && g > 0.0 && g.is_finite()) {
                return None;
            }
            let reach = (remesh - h) / g;
            let (lo, hi) = region.bounds();
            (reach.is_finite() && (0..3).all(|k| lo[k] <= hi[k])).then(|| (region, reach, lo.map(|c| c - reach), hi.map(|c| c + reach)))
        })
        .collect();
    if reaching.is_empty() {
        return out;
    }
    for (t, &f) in tris.iter().zip(face) {
        if out.contains(&f) {
            continue;
        }
        let (Some(&p0), Some(&p1), Some(&p2)) = (points.get(t[0] as usize), points.get(t[1] as usize), points.get(t[2] as usize)) else { continue };
        let tri = [p0, p1, p2];
        let (tlo, thi) = triangle_bounds(&tri);
        if reaching.iter().any(|&(region, reach, lo, hi)| overlaps((tlo, thi), (lo, hi)) && region_to_triangle(region, &tri, reach) < reach) {
            out.insert(f);
        }
    }
    out
}

/// A triangle's bounding box.
fn triangle_bounds(t: &[P; 3]) -> (P, P) {
    ([0, 1, 2].map(|k| t[0][k].min(t[1][k]).min(t[2][k])), [0, 1, 2].map(|k| t[0][k].max(t[1][k]).max(t[2][k])))
}

/// Whether two boxes overlap.
fn overlaps(a: (P, P), b: (P, P)) -> bool {
    (0..3).all(|k| a.0[k] <= b.1[k] && b.0[k] <= a.1[k])
}

/// The distance from `region` to triangle `t`, for distances below `reach`. Exact for a sphere.
/// Two convex polytopes are closest at a vertex of one and the other, or at an edge of each,
/// unless they meet: a box is zero away when a triangle edge passes through it or a box edge
/// through the triangle, else the least of the vertices' distances to the other and the edges'
/// to each other; a surface likewise per triangle ([`triangle_distance`]), over its triangles
/// within `reach` of `t`'s bounds.
fn region_to_triangle(region: &Region, t: &[P; 3], reach: f64) -> f64 {
    match region {
        Region::Sphere { center, radius } => (dist(*center, closest_on_any_triangle(*center, t)) - radius).max(0.0),
        Region::Box { lo, hi } => box_to_triangle(*lo, *hi, t),
        Region::Triangles(tris) => {
            let (tlo, thi) = triangle_bounds(t);
            let near = (tlo.map(|x| x - reach), thi.map(|x| x + reach));
            let mut best = f64::INFINITY;
            for u in tris {
                if best < reach {
                    break;
                }
                if overlaps(triangle_bounds(u), near) {
                    best = best.min(triangle_distance(t, u));
                }
            }
            best
        }
    }
}

/// The closest point on triangle `t`, which may have no area: there [`closest_on_triangle`] can
/// divide nothing by nothing, and the nearest point of the edges, which cover the triangle, is
/// taken. Finite for finite corners, so no triangle upsets a search for the nearest.
fn closest_on_any_triangle(p: P, t: &[P; 3]) -> P {
    let q = closest_on_triangle(p, t[0], t[1], t[2]);
    if q.iter().all(|x| x.is_finite()) {
        return q;
    }
    let on = triangle_edges(t).map(|(a, b)| closest_on_segment(p, a, b));
    on.into_iter().min_by(|x, y| dist(p, *x).total_cmp(&dist(p, *y))).unwrap_or(t[0])
}

/// A triangle's edges.
fn triangle_edges(t: &[P; 3]) -> [(P, P); 3] {
    [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]
}

/// The distance from box `lo`–`hi` to triangle `t` ([`region_to_triangle`]).
fn box_to_triangle(lo: P, hi: P, t: &[P; 3]) -> f64 {
    let corner = |i: usize| [0, 1, 2].map(|k| if i & (1 << k) == 0 { lo[k] } else { hi[k] });
    // The box's twelve edges: from each corner along each axis it is at the low end of.
    let edges: Vec<(P, P)> =
        (0..8).flat_map(|i| (0..3).filter(move |k| i & (1 << k) == 0).map(move |k| (i, i | (1 << k)))).map(|(i, j)| (corner(i), corner(j))).collect();
    let meets =
        triangle_edges(t).iter().any(|&(p, q)| segment_meets_box(p, q, lo, hi)) || edges.iter().any(|&(p, q)| segment_meets_triangle(p, q, t));
    if meets {
        return 0.0;
    }
    let boxed = Region::Box { lo, hi };
    let mut best = t.iter().map(|&v| boxed.distance(v)).fold(f64::INFINITY, f64::min);
    for c in (0..8).map(corner) {
        best = best.min(dist(c, closest_on_any_triangle(c, t)));
    }
    for (p, q) in triangle_edges(t) {
        for &(r, s) in &edges {
            best = best.min(segment_distance(p, q, r, s));
        }
    }
    best
}

/// The distance between triangles `t` and `u`: zero when they meet (an edge of one through the
/// other, or edges that cross in one plane, both decided exactly; coplanar ones otherwise meet
/// with a vertex of one inside the other, which the distances find), else the least of the
/// vertex-to-triangle and edge-to-edge distances.
fn triangle_distance(t: &[P; 3], u: &[P; 3]) -> f64 {
    let through = |x: &[P; 3], y: &[P; 3]| triangle_edges(x).iter().any(|&(p, q)| segment_meets_triangle(p, q, y));
    let crossing = || triangle_edges(t).iter().any(|&(p, q)| triangle_edges(u).iter().any(|&(r, s)| exact::coplanar_crossing([p, q], [r, s])));
    if through(t, u) || through(u, t) || crossing() {
        return 0.0;
    }
    let mut best = f64::INFINITY;
    for &v in t {
        best = best.min(dist(v, closest_on_any_triangle(v, u)));
    }
    for &w in u {
        best = best.min(dist(w, closest_on_any_triangle(w, t)));
    }
    for (p, q) in triangle_edges(t) {
        for (r, s) in triangle_edges(u) {
            best = best.min(segment_distance(p, q, r, s));
        }
    }
    best
}

/// Whether segment `p`–`q` meets triangle `t` off its plane: its ends not strictly on one side
/// and its line through the triangle (touching counts), by the exact orientations
/// ([`exact::facing`]). A segment in the triangle's plane does not count.
fn segment_meets_triangle(p: P, q: P, t: &[P; 3]) -> bool {
    let (sp, sq) = (exact::facing(*t, p), exact::facing(*t, q));
    if sp == sq {
        return false;
    }
    let [a, b, c] = *t;
    let around = [exact::facing([p, q, a], b), exact::facing([p, q, b], c), exact::facing([p, q, c], a)];
    !(around.contains(&Sign::Positive) && around.contains(&Sign::Negative))
}

/// Whether segment `p`–`q` meets box `lo`–`hi` (Liang & Barsky 1984: the segment's parameter
/// range clipped to each axis's slab).
fn segment_meets_box(p: P, q: P, lo: P, hi: P) -> bool {
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for k in 0..3 {
        let d = q[k] - p[k];
        if d == 0.0 {
            if !(lo[k]..=hi[k]).contains(&p[k]) {
                return false;
            }
            continue;
        }
        let (a, b) = ((lo[k] - p[k]) / d, (hi[k] - p[k]) / d);
        t0 = t0.max(a.min(b));
        t1 = t1.min(a.max(b));
        if t0 > t1 {
            return false;
        }
    }
    true
}

/// The distance between segments `p1`–`q1` and `p2`–`q2`: the closest points of their lines,
/// each clamped to its segment and the other recomputed (Ericson, *Real-Time Collision
/// Detection*, 2005, §5.1.9). The lines' closest points come from the cross product of the
/// directions, `s = ((p2 − p1) × d2) · n / |n|²` with `n = d1 × d2`, whose square is Ericson's
/// `a e − b²` without the cancellation that loses it between long, nearly parallel segments.
fn segment_distance(p1: P, q1: P, p2: P, q2: P) -> f64 {
    let (d1, d2, r) = (sub(q1, p1), sub(q2, p2), sub(p1, p2));
    let (a, e, f) = (dot(d1, d1), dot(d2, d2), dot(d2, r));
    let (s, t) = if !(a > 0.0 || e > 0.0) {
        (0.0, 0.0)
    } else if !(a > 0.0) {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = dot(d1, r);
        if !(e > 0.0) {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = dot(d1, d2);
            let n = cross(d1, d2);
            let nn = dot(n, n);
            let s = if nn > 0.0 { (dot(cross(d2, r), n) / nn).clamp(0.0, 1.0) } else { 0.0 };
            let t = (b * s + f) / e;
            if t < 0.0 {
                ((-c / a).clamp(0.0, 1.0), 0.0)
            } else if t > 1.0 {
                (((b - c) / a).clamp(0.0, 1.0), 1.0)
            } else {
                (s, t)
            }
        }
    };
    dist(add(p1, scale(d1, s)), add(p2, scale(d2, t)))
}

/// The most triangles a surface control may have for [`exact_field`] to go through them all at
/// every length query; larger ones (a body control's whole surface) are searched with a tree
/// ([`TreeSurface`]).
const EXACT_TRIANGLES: usize = 512;

/// A large surface control evaluated exactly: its triangles in a bounding-box tree
/// ([`crate::tet::geometry::Tree`]), so a query looks at the few near its closest point.
struct TreeSurface {
    size: f64,
    growth: f64,
    /// How far from the surface the control asks for less than the remesh length, and the
    /// surface's bounds grown by it.
    reach: f64,
    lo: P,
    hi: P,
    tris: Vec<[P; 3]>,
    tree: Tree,
}

impl TreeSurface {
    fn new(tris: &[[P; 3]], size: f64, growth: f64, reach: f64) -> Result<TreeSurface> {
        if u32::try_from(tris.len()).is_err() {
            return Err(Error::Limit(format!("a size control's surface has {} triangles; the limit is {}", tris.len(), u32::MAX)));
        }
        let boxes: Vec<(P, P)> = tris.iter().map(triangle_bounds).collect();
        let (lo, hi) = boxes.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), (a, b)| {
            ([0, 1, 2].map(|k| lo[k].min(a[k])), [0, 1, 2].map(|k| hi[k].max(b[k])))
        });
        let tree = Tree::build(&boxes);
        Ok(TreeSurface { size, growth, reach, lo: lo.map(|x| x - reach), hi: hi.map(|x| x + reach), tris: tris.to_vec(), tree })
    }

    /// The control's length at `p`, its size plus the growth times the distance to its surface;
    /// infinity beyond its reach, where it asks for no less than the remesh length.
    fn length(&self, p: P) -> f64 {
        if (0..3).any(|k| !(self.lo[k]..=self.hi[k]).contains(&p[k])) {
            return f64::INFINITY;
        }
        let to = |t: u32| match self.tris.get(t as usize) {
            Some(x) => {
                let q = closest_on_any_triangle(p, x);
                let d = sub(p, q);
                (dot(d, d), [q[0], q[1], q[2], 0.0])
            }
            None => (f64::INFINITY, [f64::INFINITY; 4]),
        };
        let d = self.tree.nearest4(p, &|_| true, &to).map_or(f64::INFINITY, |[x, y, z, _]| dist(p, [x, y, z]));
        if d <= self.reach { self.size + self.growth * d } else { f64::INFINITY }
    }
}

/// The local sizes evaluated exactly at each length query ([`exact_field`]).
struct LocalLengths {
    /// Boxes, spheres and surfaces of at most [`EXACT_TRIANGLES`] triangles.
    small: Option<RegionSize>,
    /// Larger surfaces.
    large: Vec<TreeSurface>,
    /// How fast the lengths grow with the distance, at most: the largest of the controls' rates.
    growth: f64,
}

impl LocalLengths {
    fn size(&self, p: P) -> f64 {
        let small = self.small.as_ref().map_or(f64::INFINITY, |f| f.size(p));
        self.large.iter().map(|s| s.length(p)).fold(small, f64::min)
    }
}

/// The local sizes (in the remesh's lengths, as [`length_field`] takes them) that refine
/// `remesh`, evaluated exactly (no grid) wherever they refine it: boxes, spheres and surfaces of
/// at most [`EXACT_TRIANGLES`] triangles by [`RegionSize`], larger surfaces by [`TreeSurface`].
/// The background grid's cell can be much larger than a small control (it is at least
/// `diag / 128` and grows to keep [`crate::tet::geometry::MAX_GRID_NODES`]): interpolating
/// between its nodes loses the control's size at the control and exceeds its growth away from
/// it. `None` when no control refines; a size that is not finite and positive is an error.
fn exact_field(remesh: f64, scale_up: f64, growth: f64, locals: &[LocalSize]) -> Result<Option<LocalLengths>> {
    let shared = growth * scale_up;
    // The fastest of the rates the lengths grow at: the bound of all of them.
    let mut fastest = shared;
    let mut small = Vec::new();
    let mut large = Vec::new();
    for l in locals {
        let (h, g) = (l.size * scale_up, l.growth.map_or(shared, |own| own * scale_up));
        if h < remesh {
            fastest = fastest.max(g);
        }
        match &l.region {
            Region::Triangles(t) if t.len() > EXACT_TRIANGLES => {
                fieldcraft_model::check_coordinates(t.as_flattened().as_flattened())?;
                if !(l.size > 0.0 && h.is_finite()) {
                    return Err(Error::invalid(crate::message!["a local size must be finite and positive, got ", crate::message::length(l.size)]));
                }
                if !(g > 0.0 && g.is_finite()) {
                    return Err(Error::Invalid(format!("a local size's growth rate must be finite and positive, got {}", g / scale_up)));
                }
                let reach = (remesh - h) / g;
                if h < remesh && reach.is_finite() {
                    large.push(TreeSurface::new(t, h, g, reach)?);
                }
            }
            _ => small.push(l.scaled(scale_up)),
        }
    }
    let field = RegionSize::new(remesh, shared, small)?;
    let small = (!field.is_uniform()).then_some(field);
    Ok((small.is_some() || !large.is_empty()).then_some(LocalLengths { small, large, growth: fastest }))
}

/// The remesh's target length: `remesh` (the size, twice it for quadrilaterals), less near
/// curved faces, graded. Each input vertex on a face of radius of curvature `ρ` there asks for
/// `θ ρ` per element ([`crate::tet::DEFAULT_CURVATURE_ANGLE`], at least
/// [`crate::tet::DEFAULT_MIN_SIZE`] of the size), and the length grows away from it by at most
/// `growth` per unit length ([`GradedSize`], as the tet mesher's field), so a fillet's fine strip
/// relaxes into the faces beside it over a few rows. `ρ` is the exact surface's where the face
/// has one, else the turn of the normal between an edge's two triangles over the distance between
/// their centroids (as [`crate::tet::geometry::curvature_radii`]). Lengths are the elements':
/// quadrilaterals halve the remesh's edges, so its samples and growth are scaled by
/// `remesh / size`. `held`: remesh lengths sampled along the held curves, so a region's inside is
/// the graded extension of its boundary's spacing (Persson 2006). `surface`: its points,
/// triangles and each triangle's face.
fn length_field(
    remesh: f64,
    size: f64,
    growth: f64,
    surface: (&[P], &[[u32; 3]], &[u32]),
    analytic: &[Option<AnalyticSurface>],
    held: &[(P, f64)],
    locals: &[LocalSize],
) -> GradedSize {
    let (points, tris, face) = surface;
    let scale_up = remesh / size;
    let per_radius = crate::tet::DEFAULT_CURVATURE_ANGLE * scale_up;
    let floor = crate::tet::DEFAULT_MIN_SIZE * remesh;
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let mut samples: Vec<(P, f64)> = Vec::new();
    let mut ask = |p: P, r: f64| {
        let h = (per_radius * r).max(floor);
        if h < remesh {
            samples.push((p, h));
        }
    };
    for (t, f) in tris.iter().zip(face) {
        if let Some(Some(s)) = analytic.get(*f as usize) {
            for &v in t {
                ask(pt(v), s.radius_at(pt(v)));
            }
        }
    }
    let unit_normal = |t: &[u32; 3]| {
        let n = normal(pt(t[0]), pt(t[1]), pt(t[2]));
        let l = norm(n);
        (l > 0.0).then(|| scale(n, 1.0 / l))
    };
    let centroid = |t: &[u32; 3]| scale(add(add(pt(t[0]), pt(t[1])), pt(t[2])), 1.0 / 3.0);
    let edges = edge_list(tris);
    for (a, b, r) in edge_groups(&edges) {
        let Some(&[(_, _, i), (_, _, j)]) = edges.get(r) else { continue };
        let (Some(&f), Some(&g)) = (face.get(i as usize), face.get(j as usize)) else { continue };
        if f != g || analytic.get(f as usize).is_some_and(Option::is_some) {
            continue;
        }
        let (Some(t), Some(u)) = (tris.get(i as usize), tris.get(j as usize)) else { continue };
        let (Some(n), Some(m)) = (unit_normal(t), unit_normal(u)) else { continue };
        // The chord between the unit normals: the turn to second order.
        let turn = norm(sub(n, m));
        let d = dist(centroid(t), centroid(u));
        if turn > crate::tet::geometry::MIN_TURN && d > 0.0 {
            ask(pt(a), d / turn);
            ask(pt(b), d / turn);
        }
    }
    let (lo, hi) = points
        .iter()
        .fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| ([0, 1, 2].map(|k| lo[k].min(p[k])), [0, 1, 2].map(|k| hi[k].max(p[k]))));
    samples.extend_from_slice(held);
    // The local sizes are elements' too: in the remesh's lengths, as the curvature's.
    let locals: Vec<LocalSize> = locals.iter().map(|l| l.scaled(scale_up)).collect();
    GradedSize::new(remesh, &samples, &locals, lo, hi, growth * scale_up)
}

/// Mesh the faces of `input` with triangles of about `options.size`.
pub fn shell_mesh(input: &ShellInput, options: &ShellOptions) -> Result<ShellMesh> {
    shell_mesh_on(input, options, None)
}

/// [`shell_mesh`], with the exact geometry under `input` (the geometry kernel's closest points)
/// for a second-order mesh's mid-side nodes ([`ShellOptions::project_midside`], [`order`]).
pub fn shell_mesh_on(input: &ShellInput, options: &ShellOptions, exact: Option<&dyn ExactGeometry>) -> Result<ShellMesh> {
    let size = options.size;
    // Quadrilaterals split the triangles' edges in two: remesh at twice the size.
    let remesh = match options.kind {
        ShellKind::Tri3 | ShellKind::QuadDominant => size,
        ShellKind::Quad4 => 2.0 * size,
    };
    options.check_method()?;
    if !(size > 0.0 && size.is_finite() && size <= fieldcraft_model::MAX_COORD) {
        return Err(Error::invalid(crate::message!["the element size must be a positive length, got ", crate::message::length(size)]));
    }
    if !(options.corner_angle > 0.0 && options.corner_angle <= 180.0) {
        return Err(Error::Invalid(format!("the corner angle must be in (0, 180] degrees, got {}", options.corner_angle)));
    }
    if !(options.growth > 0.0 && options.growth.is_finite()) {
        return Err(Error::Invalid(format!("the growth rate must be finite and positive, got {}", options.growth)));
    }
    if options.passes > MAX_PASSES {
        return Err(Error::Invalid(format!("at most {MAX_PASSES} passes, got {}", options.passes)));
    }
    if !(1..=2).contains(&options.order) {
        return Err(Error::Invalid(format!("the element order is 1 or 2, got {}", options.order)));
    }
    if options.order == 2 && !options.held.is_empty() {
        return Err(Error::Unsupported("second-order shell meshes with held curves".into()));
    }
    if options.project_corners && !options.held.is_empty() {
        return Err(Error::Unsupported("nodes projected onto the exact edges with held curves".into()));
    }
    if input.triangles.is_empty() {
        return Err(Error::Invalid("the surface has no triangles".into()));
    }
    if input.tri_face.len() != input.triangles.len() {
        return Err(Error::Invalid(format!("{} face tags for {} triangles", input.tri_face.len(), input.triangles.len())));
    }
    // Faces are numbered densely (the projection target keeps one search tree per number).
    let faces = input.triangles.len().max(input.analytic.len());
    if let Some(f) = input.tri_face.iter().find(|&&f| f as usize >= faces) {
        return Err(Error::Invalid(format!("face tag {f} for a surface of {faces} faces at most (tags number the faces from 0)")));
    }
    if input.triangles.len() > options.max_elements {
        return Err(Error::Limit(format!(
            "the surface has {} triangles, more than the {} elements allowed",
            input.triangles.len(),
            options.max_elements
        )));
    }
    let n = input.positions.len();
    if input.positions.iter().flatten().any(|c| !c.is_finite() || c.abs() > fieldcraft_model::MAX_COORD) {
        return Err(Error::Invalid("a surface coordinate is not a finite number within the model's limits".into()));
    }
    if input.triangles.iter().flatten().any(|&v| v as usize >= n) {
        return Err(Error::Invalid("a triangle refers to a vertex that does not exist".into()));
    }
    if !(input.weld_distance >= 0.0 && input.weld_distance.is_finite()) {
        return Err(Error::Invalid("the weld distance must be a length of at least 0".into()));
    }
    if !(input.imprint_distance >= 0.0 && input.imprint_distance.is_finite()) {
        return Err(Error::Invalid("the imprint distance must be a length of at least 0".into()));
    }
    let welded = weld(input.positions, input.triangles, 0.0, input.weld_distance, options.max_elements)?;
    let face: Vec<u32> = welded.source_triangle.iter().map(|&t| input.tri_face.get(t as usize).copied().unwrap_or(0)).collect();
    // Triangles with no area (collinear corners after welding) carry no face.
    let (mut tris, mut tface) = (Vec::with_capacity(welded.triangles.len()), Vec::with_capacity(welded.triangles.len()));
    let pts = &welded.points;
    let pt = |v: u32| pts.get(v as usize).copied().unwrap_or([0.0; 3]);
    for (tri, f) in welded.triangles.iter().zip(&face) {
        if !exact::collinear(pt(tri[0]), pt(tri[1]), pt(tri[2])) {
            tris.push(*tri);
            tface.push(*f);
        }
    }
    if tris.is_empty() {
        return Err(Error::Invalid("every triangle of the surface has no area".into()));
    }
    if tris.len() > options.max_elements {
        return Err(Error::Limit(format!(
            "the surface has {} triangles after welding, more than the {} elements allowed",
            tris.len(),
            options.max_elements
        )));
    }
    let mut points = welded.points;
    let imprinted = imprint::imprint(&mut points, &mut tris, &mut tface, input.imprint_distance, options.max_elements)?;
    let pts = &points;
    let pt = |v: u32| pts.get(v as usize).copied().unwrap_or([0.0; 3]);
    // The estimated element count, from the area.
    let area: f64 = tris.iter().map(|t| 0.5 * norm(normal(pt(t[0]), pt(t[1]), pt(t[2])))).sum();
    let estimate = match options.kind {
        ShellKind::Tri3 => area / (size * size * 3f64.sqrt() / 4.0),
        ShellKind::Quad4 | ShellKind::QuadDominant => area / (size * size),
    };
    if estimate > options.max_elements as f64 {
        return Err(Error::limit(crate::message![
            format!(
                "about {estimate:.0} {} of ",
                match options.kind {
                    ShellKind::Tri3 => "triangles",
                    ShellKind::Quad4 | ShellKind::QuadDominant => "quadrilaterals",
                }
            ),
            crate::message::length(size),
            format!(" cover the surface, more than the {} elements allowed: mesh coarser or allow more", options.max_elements)
        ]));
    }
    let Held { edges: held, chains: held_chains, chain_of: held_chain } = held_curves(&options.held, &points, &tris, &tface)?;
    let fixed = held_chains.iter().flat_map(|c| c.nodes.iter().copied()).collect();
    // The field device, if asked for, opened before the remesh: a build or a machine without one
    // is refused before the work, not after it.
    let device = field::device::open(options.backend)?;
    let target = Tessellation::of_faces(points.clone(), tris.clone(), tface.clone(), input.analytic.to_vec());
    // Each held edge shorter than the remesh length, at its ends and middle.
    let held_lengths: Vec<(P, f64)> = held
        .keys()
        .filter_map(|&(a, b)| {
            let (pa, pb) = (points.get(a as usize).copied()?, points.get(b as usize).copied()?);
            let l = dist(pa, pb);
            (l > 0.0 && l < remesh).then_some([(pa, l), (pb, l), (mid(pa, pb), l)])
        })
        .flatten()
        .collect();
    let lengths = length_field(remesh, size, options.growth, (&points, &tris, &tface), input.analytic, &held_lengths, &options.locals);
    let exact_lengths = exact_field(remesh, remesh / size, options.growth, &options.locals)?;
    // Triangles follow the field anyway: only the quadrilateral grids ask which faces it refines.
    let refined = match options.kind {
        ShellKind::Tri3 => Default::default(),
        ShellKind::Quad4 | ShellKind::QuadDominant => refined_faces(remesh, remesh / size, options.growth, (&points, &tris, &tface), &options.locals),
    };
    if options.method == QuadMethod::Field && !refined.is_empty() {
        return Err(Error::Unsupported(
            "not supported yet: size controls that refine the surface with the field method, whose lattice has one spacing; use the fast method, or clear the controls (mesh.size.clear)".into(),
        ));
    }
    let mut w = Work {
        points,
        place: Vec::new(),
        tris,
        face: tface,
        curves: Vec::new(),
        segments: Vec::new(),
        corner_curves: Default::default(),
        curve_of: Default::default(),
        target: &target,
        size: remesh,
        lengths,
        exact: exact_lengths,
        held,
        held_chains,
        held_chain,
        fixed,
        halve: options.kind == ShellKind::Quad4,
        max_elements: options.max_elements,
        refined,
        report: ShellReport { imprinted, ..ShellReport::default() },
    };
    w.classify(options.corner_angle)?;
    for _ in 0..options.passes {
        fieldcraft_model::progress::stage("shell: remesh", None, "");
        fieldcraft_model::progress::check()?;
        w.split()?;
        w.collapse()?;
        w.flip(false);
        w.smooth();
        w.report.passes += 1;
    }
    if options.method == QuadMethod::Field {
        w.divide_curves(crate::quad::QuadOptions::default().smoothing_sweeps)?;
    }
    // Needles left where curves and junctions crowd the mesh go by Delaunay flips. The last
    // smoothing moves the field method's curve nodes a little off their even spacing too;
    // keeping them there gave more triangles left (#1492's bracket: 28 instead of 22).
    w.flip(true);
    w.smooth();
    w.flip(true);
    let mut mesh = match (options.kind, options.method) {
        (ShellKind::Tri3, _) => w.finish(),
        (ShellKind::QuadDominant, QuadMethod::Field) => w.lattice_quads(device),
        (ShellKind::Quad4 | ShellKind::QuadDominant, _) => {
            w.quadrangulate(crate::quad::QuadOptions::default().smoothing_sweeps, options.corner_angle)
        }
    }?;
    if options.cleanup {
        mesh = cleanup::clean(mesh, &target, options.max_elements)?;
    }
    if options.project_corners
        && let Some(exact) = exact
    {
        // The fast method's quadrilateral meshes report their quadrilaterals' angles alone.
        let quads_only = options.kind != ShellKind::Tri3 && options.method == QuadMethod::Fast;
        corners::project_corners(&mut mesh, exact, size, quads_only)?;
    }
    if options.order == 2 { order::second_order(mesh, &target, exact, options.project_midside) } else { Ok(mesh) }
}

/// The report's corner angles of `elements` (corners each, triangles or quadrilaterals) on `points`:
/// the smallest and largest, and how many elements have one under [`POOR_ANGLE`]. A quadrilateral's
/// are quality's (a reflex corner reads over 180°), so the report agrees with mesh.quality.
fn corner_angles<'a>(points: &[P], elements: impl Iterator<Item = &'a [u32]>) -> (f64, f64, usize) {
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let (mut lo, mut hi, mut poor) = (360.0f64, 0.0f64, 0usize);
    let mut take = |angles: &[f64]| {
        let least = angles.iter().copied().fold(360.0f64, f64::min);
        lo = lo.min(least);
        hi = angles.iter().copied().fold(hi, f64::max);
        if least < POOR_ANGLE {
            poor += 1;
        }
    };
    for e in elements {
        match *e {
            [a, b, c] => {
                let x = [a, b, c].map(pt);
                take(&[0, 1, 2].map(|k| crate::vec3::angle_deg(sub(x[(k + 1) % 3], x[k]), sub(x[(k + 2) % 3], x[k]))));
            }
            [a, b, c, d] => take(&crate::quality::shape::quad_corner_angles([a, b, c, d].map(pt))),
            _ => {}
        }
    }
    (lo, hi, poor)
}

/// Whether no curve but `c` has its polyline within `reach` of `q` (`segments` indexes each of
/// `curves`): the kernel's point for a node on `c` is on the B-rep edge nearest the node, which
/// near a neighbouring edge may be that one rather than `c`'s own. An edge's points lie within the
/// reach of its own polyline, so a point with only `c`'s that near is on `c`'s edge; with
/// another's too either edge may own it, whichever polyline is the nearer.
fn only_curve_near(curves: &[Curve], segments: &[Segments], c: u32, q: P, reach: f64) -> bool {
    curves.get(c as usize).is_some() && curves.iter().zip(segments).enumerate().all(|(k, (other, s))| k == c as usize || !s.within(other, q, reach))
}

/// The held curves on `points` after welding: every node must be one of the points exactly, and
/// each edge between consecutive nodes one of the triangles' curve edges (a free edge, or one
/// between two faces).
fn held_curves(held: &[HeldCurve], points: &[P], tris: &[[u32; 3]], face: &[u32]) -> Result<Held> {
    let mut out = Held { edges: Default::default(), chains: Vec::new(), chain_of: Default::default() };
    if held.is_empty() {
        return Ok(out);
    }
    let key = |p: &P| p.map(f64::to_bits);
    let mut at: std::collections::BTreeMap<[u64; 3], u32> = std::collections::BTreeMap::new();
    for (i, p) in points.iter().enumerate() {
        at.entry(key(p)).or_insert(index(i)?);
    }
    let edges = edge_list(tris);
    let mut curve: std::collections::BTreeSet<(u32, u32)> = std::collections::BTreeSet::new();
    for (a, b, r) in edge_groups(&edges) {
        let Some(group) = edges.get(r) else { continue };
        let f = |i: usize| group.get(i).and_then(|e| face.get(e.2 as usize));
        if group.len() != 2 || f(0) != f(1) {
            curve.insert((a, b));
        }
    }
    for h in held {
        if h.nodes.len() < 2 || h.geometry.len() < 2 {
            return Err(Error::Invalid(format!(
                "a held curve needs two nodes and two points of geometry or more, got {} and {}",
                h.nodes.len(),
                h.geometry.len()
            )));
        }
        if !h.mids.is_empty() && h.mids.len() + 1 != h.nodes.len() {
            return Err(Error::Invalid(format!("a held curve of {} nodes has {} midpoints", h.nodes.len(), h.mids.len())));
        }
        let mut ids = Vec::with_capacity(h.nodes.len());
        for p in &h.nodes {
            let Some(&v) = at.get(&key(p)) else {
                return Err(Error::invalid(crate::message!["a held edge's end is not a point of the surface, at ", crate::message::point(*p)]));
            };
            ids.push(v);
        }
        let chain = out.chains.len();
        for (k, w) in ids.windows(2).enumerate() {
            let e = (w[0].min(w[1]), w[0].max(w[1]));
            if !curve.contains(&e) {
                let at = h.nodes.get(k).copied().unwrap_or([0.0; 3]);
                return Err(Error::invalid(crate::message!["a held edge is not a curve edge of the surface, at ", crate::message::point(at)]));
            }
            out.edges.insert(e, h.mids.get(k).copied());
            out.chain_of.insert(e, chain);
        }
        out.chains.push(HeldChain { nodes: ids, geometry: h.geometry.clone() });
    }
    Ok(out)
}

impl Work<'_> {
    fn pt(&self, v: u32) -> P {
        self.points.get(v as usize).copied().unwrap_or([0.0; 3])
    }

    /// The target length of edge `a`–`b`: the graded grid's at its midpoint, and the exact
    /// controls' at its midpoint and its ends, the least of them (a small control at a vertex
    /// asks for its size there, which the midpoint alone would miss).
    fn edge_length(&self, a: u32, b: u32) -> f64 {
        self.length_between(self.pt(a), self.pt(b))
    }

    /// [`Work::edge_length`] of an edge from `pa` to `pb`.
    fn length_between(&self, pa: P, pb: P) -> f64 {
        let m = mid(pa, pb);
        let grid = self.lengths.size(m);
        self.exact.as_ref().map_or(grid, |e| grid.min(e.size(m)).min(e.size(pa)).min(e.size(pb))).min(self.size)
    }

    /// The most edges chain `nodes` may be split into beside a freely meshed face: as many as
    /// keep every edge at least [`COLLAPSE_BELOW`] of its target length, or one more than its
    /// length field's own count (at least one), the change a free mesh makes itself to a curve's
    /// count to even its loop ([`crate::size::loop_divisions`]), when that is more. The second
    /// holds on a chain shorter than an element, which keeps one edge below the collapse length
    /// between its fixed ends and may still take the one node a grid beside it needs.
    fn most_edges(&self, nodes: &[u32]) -> usize {
        let field: f64 = nodes.windows(2).map(|w| dist(self.pt(w[0]), self.pt(w[1])) / self.edge_length(w[0], w[1])).sum();
        let room = (field / COLLAPSE_BELOW).floor() as usize;
        room.max((field.round() as usize).max(1) + 1)
    }

    /// The fewest edges chain `nodes` needs for none to be longer than the remesher keeps (4/3
    /// of its target length, [`Work::split`]'s rule): a run whose nodes were moved onto a grid's
    /// held positions takes at least these.
    fn least_edges(&self, nodes: &[u32]) -> usize {
        let field: f64 = nodes.windows(2).map(|w| dist(self.pt(w[0]), self.pt(w[1])) / self.edge_length(w[0], w[1])).sum();
        ((field / SPLIT_ABOVE).ceil() as usize).max(1)
    }

    fn tri_normal(&self, t: &[u32; 3]) -> P {
        normal(self.pt(t[0]), self.pt(t[1]), self.pt(t[2]))
    }

    fn place_of(&self, v: u32) -> Place {
        self.place.get(v as usize).copied().unwrap_or(Place::Corner)
    }

    /// Classify the vertices and chain the curve edges into curves.
    fn classify(&mut self, corner_angle: f64) -> Result<()> {
        let edges = edge_list(&self.tris);
        let n = self.points.len();
        // Curve edges with their faces.
        let mut curve_edges: Vec<(u32, u32, Vec<u32>)> = Vec::new();
        for (a, b, r) in edge_groups(&edges) {
            let Some(group) = edges.get(r.clone()) else { continue };
            let mut faces: Vec<u32> = group.iter().filter_map(|e| self.face.get(e.2 as usize).copied()).collect();
            faces.sort_unstable();
            faces.dedup();
            if self.is_curve_edge(group) {
                curve_edges.push((a, b, faces));
            }
        }
        // Per vertex, its curve edges.
        let mut at: Vec<Vec<u32>> = vec![Vec::new(); n];
        for (i, (a, b, _)) in curve_edges.iter().enumerate() {
            for v in [a, b] {
                if let Some(list) = at.get_mut(*v as usize) {
                    list.push(i as u32);
                }
            }
        }
        let other = |e: u32, v: u32| curve_edges.get(e as usize).map_or(v, |(a, b, _)| if *a == v { *b } else { *a });
        let faces_of = |e: u32| curve_edges.get(e as usize).map(|c| c.2.as_slice()).unwrap_or(&[]);
        let cos_corner = libm::cos(corner_angle.to_radians());
        let mut corner = vec![false; n];
        for (v, list) in at.iter().enumerate() {
            let v32 = v as u32;
            match list.as_slice() {
                [] => {}
                [e1, e2] if faces_of(*e1) == faces_of(*e2) => {
                    let p = self.pt(v32);
                    let (d1, d2) = (sub(p, self.pt(other(*e1, v32))), sub(self.pt(other(*e2, v32)), p));
                    let l = norm(d1) * norm(d2);
                    corner[v] = !(l > 0.0 && dot(d1, d2) >= cos_corner * l);
                }
                _ => corner[v] = true,
            }
        }
        // A held curve runs on through its inner nodes (where its two edges border the same
        // faces); its ends are corners (after the inner nodes, so an end wins).
        for ch in &self.held_chains {
            let closed = ch.nodes.len() > 2 && ch.nodes.first() == ch.nodes.last();
            let inner = if closed { ch.nodes.get(..ch.nodes.len() - 1) } else { ch.nodes.get(1..ch.nodes.len() - 1) };
            for &v in inner.unwrap_or(&[]) {
                if let (Some([e1, e2]), Some(c)) = (at.get(v as usize).map(Vec::as_slice), corner.get_mut(v as usize))
                    && faces_of(*e1) == faces_of(*e2)
                {
                    *c = false;
                }
            }
        }
        for ch in self.held_chains.iter().filter(|ch| ch.nodes.first() != ch.nodes.last()) {
            for v in [ch.nodes.first(), ch.nodes.last()].into_iter().flatten() {
                if let Some(c) = corner.get_mut(*v as usize) {
                    *c = true;
                }
            }
        }
        // Chain the curve edges: from every corner, then the closed loops left.
        let mut used = vec![false; curve_edges.len()];
        let mut place = vec![Place::Corner; n];
        let starts: Vec<(u32, u32)> = (0..n as u32)
            .filter(|v| corner.get(*v as usize) == Some(&true))
            .flat_map(|v| at.get(v as usize).into_iter().flatten().map(move |&e| (v, e)))
            .collect();
        let loops: Vec<(u32, u32)> = curve_edges.iter().enumerate().map(|(i, (a, _, _))| (*a, i as u32)).collect();
        for (start, first) in starts.into_iter().chain(loops) {
            if used.get(first as usize) != Some(&false) {
                continue;
            }
            let curve = index(self.curves.len())?;
            let faces = faces_of(first).to_vec();
            let mut points = vec![self.pt(start)];
            let (mut v, mut e) = (start, first);
            let mut closed = false;
            let mut end = start;
            for _ in 0..=curve_edges.len() {
                if let Some(u) = used.get_mut(e as usize) {
                    *u = true;
                }
                if let Some((a, b, _)) = curve_edges.get(e as usize) {
                    self.curve_of.insert((*a, *b), curve);
                }
                let next = other(e, v);
                end = next;
                if next == start {
                    closed = !corner.get(start as usize).copied().unwrap_or(true);
                    if !closed {
                        points.push(self.pt(next));
                    }
                    break;
                }
                points.push(self.pt(next));
                if corner.get(next as usize).copied().unwrap_or(true) {
                    break;
                }
                if let Some(p) = place.get_mut(next as usize) {
                    *p = Place::Curve(curve);
                }
                let Some(&cont) = at.get(next as usize).into_iter().flatten().find(|&&x| x != e && used.get(x as usize) == Some(&false)) else {
                    break;
                };
                v = next;
                e = cont;
            }
            if closed {
                // A loop with no corner: its start is a curve vertex too.
                if let Some(p) = place.get_mut(start as usize) {
                    *p = Place::Curve(curve);
                }
            } else {
                for v in [start, end] {
                    self.corner_curves.entry(v).or_default().push(curve);
                }
            }
            // A whole held curve: its own geometry, run the way the chaining went.
            let held = curve_edges
                .get(first as usize)
                .and_then(|(a, b, _)| self.held_chain.get(&(*a.min(b), *a.max(b))))
                .and_then(|&c| self.held_chains.get(c));
            if let Some(ch) = held {
                let ring = ch.nodes.first() == ch.nodes.last();
                let whole = if closed {
                    ring
                } else {
                    !ring && [ch.nodes.first(), ch.nodes.last()].contains(&Some(&start)) && [ch.nodes.first(), ch.nodes.last()].contains(&Some(&end))
                };
                if whole {
                    let mut g = ch.geometry.clone();
                    if ch.nodes.first() != Some(&start) {
                        g.reverse();
                    }
                    if closed && g.len() > 2 && g.first() == g.last() {
                        g.pop();
                    }
                    points = g;
                }
            }
            let curve = Curve { faces, points, closed };
            self.segments.push(Segments::new(&curve));
            self.curves.push(curve);
        }
        for list in self.corner_curves.values_mut() {
            list.sort_unstable();
            list.dedup();
        }
        // The rest lie on their faces; a vertex two faces share with no curve to follow (fans
        // welded at a point) stays where it is, on both.
        let mut shared = vec![false; n];
        for (t, tri) in self.tris.iter().enumerate() {
            let f = self.face.get(t).copied().unwrap_or(0);
            for &v in tri {
                if let Some(p) = place.get_mut(v as usize)
                    && at.get(v as usize).is_some_and(Vec::is_empty)
                {
                    match *p {
                        Place::Face(g) if g != f => {
                            if let Some(x) = shared.get_mut(v as usize) {
                                *x = true;
                            }
                        }
                        _ => *p = Place::Face(f),
                    }
                }
            }
        }
        for (p, s) in place.iter_mut().zip(&shared) {
            if *s {
                *p = Place::Corner;
            }
        }
        self.place = place;
        self.report.curves = self.curves.len();
        self.report.corners = corner.iter().filter(|c| **c).count();
        Ok(())
    }

    /// The closest point to `p` on curve `c`.
    fn on_curve(&self, c: u32, p: P) -> P {
        match (self.curves.get(c as usize), self.segments.get(c as usize)) {
            (Some(curve), Some(segments)) => segments.nearest(curve, p),
            _ => p,
        }
    }

    /// `p` put back on the geometry of a vertex placed `place`.
    fn on_geometry(&self, place: Place, p: P) -> P {
        match place {
            Place::Face(f) => self.target.project_trimmed(f, p).unwrap_or(p),
            Place::Curve(c) => self.on_curve(c, p),
            Place::Corner => p,
        }
    }

    /// The curve the curve edge `a`–`b` lies on: the curve it was chained into or split from
    /// ([`Work::curve_of`]); for an edge it does not know, the curve of an end on one (a quad
    /// split's midpoint). An edge between two corners it does not know has none: no curve is
    /// guessed by distance.
    fn edge_curve(&self, a: u32, b: u32) -> Option<u32> {
        if let Some(&c) = self.curve_of.get(&(a.min(b), a.max(b))) {
            return Some(c);
        }
        match (self.place_of(a), self.place_of(b)) {
            (Place::Curve(c), _) | (_, Place::Curve(c)) => Some(c),
            _ => None,
        }
    }

    /// The curve edge `a`–`b` (if it is one) split at the new vertex `m`: both halves keep its
    /// curve.
    fn split_curve_edge(&mut self, a: u32, b: u32, m: u32) {
        if let Some(c) = self.curve_of.remove(&(a.min(b), a.max(b))) {
            self.curve_of.insert((a.min(m), a.max(m)), c);
            self.curve_of.insert((b.min(m), b.max(m)), c);
        }
    }

    /// Whether the edge with triangles `group` is a curve edge.
    fn is_curve_edge(&self, group: &[(u32, u32, u32)]) -> bool {
        if group.len() != 2 {
            return true;
        }
        let f = |i: usize| group.get(i).and_then(|e| self.face.get(e.2 as usize));
        f(0) != f(1)
    }

    /// Whether triangle `t` hides a size control from its edges: none that may be split (not
    /// `held`, per edge from corner 0) is long at the
    /// lengths read on them ([`Work::edge_length`]), but somewhere inside the exact controls ask
    /// for so much less, under 4/5 of the least read, that the longest of those edges is long there.
    /// Without controls, or with every edge held, never. `None` when it is not known.
    ///
    /// The length grows at most `growth` per unit distance and every point of a triangle of
    /// longest edge `l` is within `l / (2√3)` of a corner or an edge's midpoint (the midpoints cut
    /// it into four of longest edge `l / 2`, and a triangle's corners cover it at the longest edge
    /// over √3, Jung 1901), so a triangle whose least length there less that growth is
    /// no less than asked for is done with; the others are cut in four and looked at again, at
    /// most [`HIDDEN_TRIES`] in all; with some still open then, it is not known.
    fn hides_control(&self, t: [P; 3], held: [bool; 3]) -> Option<bool> {
        let Some(exact) = &self.exact else { return Some(false) };
        let (mut least, mut longest, mut across) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        for ((a, b), held) in triangle_edges(&t).into_iter().zip(held) {
            let (l, target) = (dist(a, b), self.length_between(a, b));
            (least, across) = (least.min(target), across.max(l));
            if held {
                continue;
            }
            if l > SPLIT_ABOVE * target {
                return Some(false);
            }
            longest = longest.max(l);
        }
        if !(longest > 0.0) {
            return Some(false);
        }
        let asked = (COLLAPSE_BELOW * least).min(longest / SPLIT_ABOVE);
        let mut open = std::collections::VecDeque::from([(t, across)]);
        for _ in 0..HIDDEN_TRIES {
            let Some((t, l)) = open.pop_front() else { return Some(false) };
            let [a, b, c] = t;
            let (ab, bc, ca) = (mid(a, b), mid(b, c), mid(c, a));
            let here = [a, b, c, ab, bc, ca].into_iter().map(|p| exact.size(p)).fold(self.size, f64::min);
            if here < asked {
                return Some(true);
            }
            if here - exact.growth * l / (2.0 * 3f64.sqrt()) < asked {
                open.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]].map(|t| (t, 0.5 * l)));
            }
        }
        open.is_empty().then_some(false)
    }

    /// Which edges of triangle `t` are held as given, per edge from corner 0.
    fn held_edges(&self, t: &[u32; 3]) -> [bool; 3] {
        [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])].map(|(a, b)| self.held.contains_key(&(a.min(b), a.max(b))))
    }

    /// The longest edge not held of each triangle that hides a size control ([`Work::hides_control`]), as
    /// [`Work::split`]'s candidates: its length, its ends, and its range in `groups`. And
    /// whether some triangle's answer is not known.
    fn hiding(&self, groups: &[(u32, u32, std::ops::Range<usize>)]) -> (Vec<(f64, u32, u32, std::ops::Range<usize>)>, bool) {
        if self.exact.is_none() {
            return (Vec::new(), false);
        }
        let longest = |tri: &[u32; 3]| {
            let edges = [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])].map(|(a, b)| (dist(self.pt(a), self.pt(b)), a.min(b), a.max(b)));
            let free = edges.into_iter().filter(|&(_, a, b)| !self.held.contains_key(&(a, b)));
            free.max_by(|x, y| x.0.total_cmp(&y.0).then((y.1, y.2).cmp(&(x.1, x.2))))
        };
        let mut unknown = false;
        let found = self
            .tris
            .iter()
            .filter(|tri| {
                let hides = self.hides_control(tri.map(|v| self.pt(v)), self.held_edges(tri));
                unknown |= hides.is_none();
                hides == Some(true)
            })
            .filter_map(longest)
            .filter_map(|(l, a, b)| {
                let at = groups.binary_search_by_key(&(a, b), |g| (g.0, g.1)).ok()?;
                Some((l, a, b, groups.get(at)?.2.clone()))
            })
            .collect();
        (found, unknown)
    }

    /// Split every edge longer than 4/3 of its target length, then the longest edge of each
    /// triangle a size control is hidden in ([`Work::hides_control`]).
    fn split(&mut self) -> Result<()> {
        self.report.stopped.split = false;
        for _ in 0..MAX_SUBPASSES {
            let edges = edge_list(&self.tris);
            let groups = edge_groups(&edges);
            let mut candidates: Vec<(f64, u32, u32, std::ops::Range<usize>)> = groups
                .iter()
                .filter(|(a, b, _)| !self.held.contains_key(&(*a, *b)))
                .filter_map(|(a, b, r)| {
                    let l = dist(self.pt(*a), self.pt(*b));
                    let long = SPLIT_ABOVE * self.edge_length(*a, *b);
                    (l > long).then(|| (l, *a, *b, r.clone()))
                })
                .collect();
            if candidates.is_empty() {
                // A control it could not rule out inside a triangle is work left, as a cap is.
                (candidates, self.report.stopped.split) = self.hiding(&groups);
            }
            if candidates.is_empty() {
                return Ok(());
            }
            candidates.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
            self.split_apart(&edges, candidates.into_iter().map(|(_, a, b, r)| (a, b, r)))?;
        }
        self.report.stopped.split = true;
        Ok(())
    }

    /// The place and position of the midpoint that splits the edge `a`–`b` of triangles `tris`.
    fn remesh_split_point(&self, a: u32, b: u32, tris: &[u32], curve_edge: bool) -> (Place, P) {
        let place = if curve_edge {
            // A curve edge on no known curve: its midpoint stays on the chord.
            self.edge_curve(a, b).map_or(Place::Corner, Place::Curve)
        } else {
            Place::Face(tris.first().and_then(|&t| self.face.get(t as usize)).copied().unwrap_or(0))
        };
        let chord = mid(self.pt(a), self.pt(b));
        let m = self.on_geometry(place, chord);
        // The halves of every triangle on the edge must keep facing its way with area; where the
        // projected midpoint would fold one (on a hole's rim it may pass the opposite vertex), it
        // stays on the chord, which halves them exactly.
        let keeps = tris.iter().all(|&t| self.tris.get(t as usize).is_none_or(|tri| self.splits_cleanly(tri, a, b, m)));
        (place, if keeps { m } else { chord })
    }

    /// Split the edge `a`–`b` of triangles `tris` at a new vertex `m`.
    fn split_edge_at(&mut self, a: u32, b: u32, tris: &[u32], place: Place, m: P) -> Result<()> {
        let mv = index(self.points.len())?;
        self.points.push(m);
        self.place.push(place);
        self.split_curve_edge(a, b, mv);
        for &t in tris {
            let Some(tri) = self.tris.get(t as usize).copied() else { continue };
            let Some(k) = (0..3).find(|&k| {
                let (u, v) = (tri[k], tri[(k + 1) % 3]);
                (u == a && v == b) || (u == b && v == a)
            }) else {
                continue;
            };
            let (u, v, x) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let f = self.face.get(t as usize).copied().unwrap_or(0);
            if let Some(slot) = self.tris.get_mut(t as usize) {
                *slot = [u, mv, x];
            }
            self.tris.push([mv, v, x]);
            self.face.push(f);
        }
        self.report.splits += 1;
        Ok(())
    }

    /// Split at its midpoint each edge of `picked` (in order; `edges` is the [`edge_list`] the
    /// ranges index) that shares no triangle with an edge split before it.
    fn split_apart(&mut self, edges: &[(u32, u32, u32)], picked: impl Iterator<Item = (u32, u32, std::ops::Range<usize>)>) -> Result<()> {
        let mut busy = vec![false; self.tris.len()];
        let mut chosen = Vec::new();
        for (a, b, r) in picked {
            // A held edge keeps its nodes.
            if self.held.contains_key(&(a.min(b), a.max(b))) {
                continue;
            }
            let Some(group) = edges.get(r) else { continue };
            if group.iter().any(|e| busy.get(e.2 as usize) != Some(&false)) {
                continue;
            }
            for e in group {
                if let Some(x) = busy.get_mut(e.2 as usize) {
                    *x = true;
                }
            }
            chosen.push((a, b, group.iter().map(|e| e.2).collect::<Vec<_>>(), self.is_curve_edge(group)));
        }
        let added: usize = chosen.iter().map(|c| c.2.len()).sum();
        if self.tris.len() + added > self.max_elements {
            return Err(Error::Limit(format!("refining reached the {} elements allowed: mesh coarser or allow more", self.max_elements)));
        }
        // Each midpoint's place and position (in parallel: the projection is the cost).
        let this = &*self;
        let mids = fieldcraft_parallel::map_grained(chosen.len(), GRAIN, |i| {
            let Some((a, b, tris, curve_edge)) = chosen.get(i) else { return (Place::Corner, [0.0; 3]) };
            this.remesh_split_point(*a, *b, tris, *curve_edge)
        });
        for ((a, b, tris, _), (place, m)) in chosen.into_iter().zip(mids) {
            self.split_edge_at(a, b, &tris, place, m)?;
        }
        Ok(())
    }

    /// Whether splitting the edge `a`–`b` of `tri` at `m` leaves two triangles that face as
    /// `tri` does, unfolded and with area.
    fn splits_cleanly(&self, tri: &[u32; 3], a: u32, b: u32, m: P) -> bool {
        let Some(k) = (0..3).find(|&k| {
            let (u, v) = (tri[k], tri[(k + 1) % 3]);
            (u == a && v == b) || (u == b && v == a)
        }) else {
            return true;
        };
        let (u, v, x) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
        let before = tri.map(|w| self.pt(w));
        [[self.pt(u), m, self.pt(x)], [m, self.pt(v), self.pt(x)]].into_iter().all(|after| self.keeps(before, after))
    }

    /// Whether triangle `after`, replacing `before`, keeps area, turns by at most
    /// [`FOLD_ANGLE`] and faces the same way (exactly).
    fn keeps(&self, before: [P; 3], after: [P; 3]) -> bool {
        let (nb, na) = (normal(before[0], before[1], before[2]), normal(after[0], after[1], after[2]));
        let (lb, la) = (norm(nb), norm(na));
        0.5 * la > min_area(&after, self.size) && dot(nb, na) > FOLD_COSINE * lb * la && exact::same_facing(before, after)
    }

    /// Per vertex, the triangles around it.
    fn vertex_tris(&self) -> Rows {
        Rows::build(self.points.len(), || self.tris.iter().enumerate().flat_map(|(t, tri)| tri.iter().map(move |&v| (v, t as u32))))
    }

    /// Whether moving vertex `v` to `p` keeps every triangle of `around` (those not removed)
    /// unfolded and with area.
    fn keeps_triangles(&self, v: u32, p: P, around: &[u32], skip: &[u32]) -> bool {
        around.iter().filter(|t| !skip.contains(t)).all(|&t| {
            let Some(tri) = self.tris.get(t as usize) else { return true };
            self.keeps(tri.map(|u| self.pt(u)), tri.map(|u| if u == v { p } else { self.pt(u) }))
        })
    }

    /// Whether moving vertex `v` to `p` leaves a triangle of `around` (those not removed) that
    /// hides a size control ([`Work::hides_control`]).
    fn moving_hides(&self, v: u32, p: P, around: &[u32], skip: &[u32]) -> bool {
        self.exact.is_some()
            && around
                .iter()
                .filter(|t| !skip.contains(t))
                .filter_map(|&t| self.tris.get(t as usize))
                .any(|tri| self.hides_control(tri.map(|u| if u == v { p } else { self.pt(u) }), self.held_edges(tri)) == Some(true))
    }

    /// Collapse every edge shorter than 4/5 of its target length where that is safe.
    fn collapse(&mut self) -> Result<()> {
        self.report.stopped.collapse = false;
        for _ in 0..COLLAPSE_SUBPASSES {
            let edges = edge_list(&self.tris);
            let groups = edge_groups(&edges);
            let candidates: Vec<(f64, u32, u32, std::ops::Range<usize>)> = groups
                .into_iter()
                .filter_map(|(a, b, r)| {
                    let l = dist(self.pt(a), self.pt(b));
                    let short = COLLAPSE_BELOW * self.edge_length(a, b);
                    (l < short).then_some((l, a, b, r))
                })
                .collect();
            if candidates.is_empty() {
                return Ok(());
            }
            if self.collapse_once(&edges, candidates, None, None) == 0 {
                return Ok(());
            }
        }
        // The next pass goes on where this one stopped.
        self.report.stopped.collapse = true;
        Ok(())
    }

    /// One sub-pass of collapses: each of `candidates` (length, ends and its range of `edges`),
    /// shortest first, where that is safe, makes no edge longer than `long` (by default 4/3 of
    /// its target length) and touches no vertex near one already made. With `quota`, only edges on its curves, at most its number
    /// on each. How many were made.
    fn collapse_once(
        &mut self,
        edges: &[(u32, u32, u32)],
        mut candidates: Vec<(f64, u32, u32, std::ops::Range<usize>)>,
        long: Option<f64>,
        mut quota: Option<std::collections::BTreeMap<u32, usize>>,
    ) -> usize {
        candidates.sort_by(|x, y| x.0.total_cmp(&y.0).then((x.1, x.2).cmp(&(y.1, y.2))));
        let around = self.vertex_tris();
        let neighbours = |v: u32| -> Vec<u32> {
            let mut n: Vec<u32> = around.of(v).iter().filter_map(|&t| self.tris.get(t as usize)).flatten().copied().filter(|&u| u != v).collect();
            n.sort_unstable();
            n.dedup();
            n
        };
        let mut locked = vec![false; self.points.len()];
        let mut remap: Vec<(u32, u32)> = Vec::new();
        for (_, a, b, r) in candidates {
            let Some(group) = edges.get(r) else { continue };
            if locked.get(a as usize) != Some(&false) || locked.get(b as usize) != Some(&false) {
                continue;
            }
            let curve_edge = self.is_curve_edge(group);
            let edge_tris: Vec<u32> = group.iter().map(|e| e.2).collect();
            let curve = if quota.is_some() && curve_edge { self.edge_curve(a, b) } else { None };
            if let Some(q) = &quota
                && curve.and_then(|c| q.get(&c)).is_none_or(|left| *left == 0)
            {
                continue;
            }
            // Which end goes: one that may move onto the other.
            let may_go = |from: u32, to: u32| -> bool {
                if self.fixed.contains(&from) {
                    return false;
                }
                match self.place_of(from) {
                    Place::Corner => false,
                    Place::Face(_) => !curve_edge,
                    Place::Curve(c) => {
                        curve_edge
                            && match self.place_of(to) {
                                Place::Curve(d) => c == d,
                                Place::Corner => self.corner_curves.get(&to).is_some_and(|l| l.contains(&c)),
                                Place::Face(_) => false,
                            }
                    }
                }
            };
            let (na, nb) = (neighbours(a), neighbours(b));
            // The link condition: the common neighbours are the edge's opposite vertices.
            let common: Vec<u32> = na.iter().copied().filter(|v| nb.binary_search(v).is_ok()).collect();
            if common.len() != group.len() {
                continue;
            }
            let ta = around.of(a);
            let tb = around.of(b);
            // ...and no edge between two of them is in both links (a, u, w and b, u, w both
            // triangles: collapsing would leave two copies of u, w's triangle).
            let link_edges = |v: u32, other: u32, tris: &[u32]| -> Vec<(u32, u32)> {
                let mut l: Vec<(u32, u32)> = tris
                    .iter()
                    .filter_map(|&t| self.tris.get(t as usize))
                    .filter(|tri| !tri.contains(&other))
                    .filter_map(|tri| {
                        let mut rest = tri.iter().copied().filter(|&u| u != v);
                        let (u, w) = (rest.next()?, rest.next()?);
                        (common.contains(&u) && common.contains(&w)).then_some((u.min(w), u.max(w)))
                    })
                    .collect();
                l.sort_unstable();
                l
            };
            // A collapse that would leave neither end a triangle removes the last of their
            // component (a lone triangle).
            if ta.iter().chain(tb).all(|t| edge_tris.contains(t)) {
                continue;
            }
            let la = link_edges(a, b, ta);
            if !la.is_empty() && link_edges(b, a, tb).iter().any(|e| la.binary_search(e).is_ok()) {
                continue;
            }
            let fits = |from: u32, to: u32, n_from: &[u32], t_from: &[u32]| {
                let p = self.pt(to);
                may_go(from, to)
                    && n_from.iter().all(|&u| u == to || dist(self.pt(u), p) <= long.unwrap_or_else(|| SPLIT_ABOVE * self.edge_length(u, to)))
                    && self.keeps_triangles(from, p, t_from, &edge_tris)
                    && !self.moving_hides(from, p, t_from, &edge_tris)
            };
            let pair = if fits(a, b, &na, ta) {
                (a, b)
            } else if fits(b, a, &nb, tb) {
                (b, a)
            } else {
                continue;
            };
            for v in na.iter().chain(&nb).chain([&a, &b]) {
                if let Some(l) = locked.get_mut(*v as usize) {
                    *l = true;
                }
            }
            if let Some(left) = quota.as_mut().zip(curve).and_then(|(q, c)| q.get_mut(&c)) {
                *left = left.saturating_sub(1);
            }
            remap.push(pair);
        }
        if remap.is_empty() {
            return 0;
        }
        let mut to: Vec<u32> = (0..self.points.len() as u32).collect();
        for &(from, onto) in &remap {
            if let Some(x) = to.get_mut(from as usize) {
                *x = onto;
            }
        }
        self.report.collapses += remap.len();
        let (tris, face) = (std::mem::take(&mut self.tris), std::mem::take(&mut self.face));
        for (tri, f) in tris.into_iter().zip(face) {
            let t = tri.map(|v| to.get(v as usize).copied().unwrap_or(v));
            if t[0] != t[1] && t[1] != t[2] && t[2] != t[0] {
                self.tris.push(t);
                self.face.push(f);
            }
        }
        // A curve edge along a collapse goes; the others of the vertex that went now end at
        // the vertex it went onto.
        self.curve_of = std::mem::take(&mut self.curve_of)
            .into_iter()
            .filter_map(|((a, b), c)| {
                let (a, b) = (to.get(a as usize).copied().unwrap_or(a), to.get(b as usize).copied().unwrap_or(b));
                (a != b).then_some(((a.min(b), a.max(b)), c))
            })
            .collect();
        // The vertices collapsed away stay, unused, until `finish` drops them.
        remap.len()
    }

    /// The segments of every curve: its curve edges' lengths, ends and triangles.
    fn curve_segments(&self, edges: &[(u32, u32, u32)]) -> std::collections::BTreeMap<u32, Vec<CurveEdge>> {
        let mut curves: std::collections::BTreeMap<u32, Vec<CurveEdge>> = Default::default();
        for (a, b, r) in edge_groups(edges) {
            let Some(group) = edges.get(r.clone()) else { continue };
            if self.is_curve_edge(group)
                && let Some(c) = self.edge_curve(a, b)
            {
                curves.entry(c).or_default().push((dist(self.pt(a), self.pt(b)), a, b, r));
            }
        }
        curves
    }

    /// Divide every curve into equal segments, as many as come nearest the size (the field
    /// method): the remesher leaves a curve's segments anywhere between 4/5 and 4/3 of the size, and
    /// rows of a lattice of the size cannot meet such nodes one to one. Its longest segments are
    /// split or its shortest collapsed until the number is right, then `sweeps` rounds space the
    /// nodes evenly, flipping and smoothing the triangles after them. A curve the triangles
    /// around it keep from its number is counted in the report.
    fn divide_curves(&mut self, sweeps: usize) -> Result<()> {
        let segments: Vec<usize> = self
            .curves
            .iter()
            .map(|c| {
                let close = if c.closed { c.points.last().zip(c.points.first()) } else { None };
                let length: f64 = c.points.windows(2).map(|w| dist(w[0], w[1])).sum::<f64>() + close.map_or(0.0, |(a, b)| dist(*a, *b));
                // A loop keeps three segments, with a corner on it or not.
                let least = if c.closed || c.points.first() == c.points.last() { 3 } else { 1 };
                ((length / self.size).round() as usize).max(least)
            })
            .collect();
        let wanted = |c: u32, now: usize| segments.get(c as usize).copied().unwrap_or(now);
        for _ in 0..MAX_SUBPASSES {
            fieldcraft_model::progress::check()?;
            let edges = edge_list(&self.tris);
            let mut busy = vec![false; self.tris.len()];
            let mut chosen: Vec<(u32, u32, Vec<u32>, Place, P)> = Vec::new();
            for (c, mut list) in self.curve_segments(&edges) {
                let missing = wanted(c, list.len()).saturating_sub(list.len());
                list.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
                let mut made = 0;
                for (_, a, b, r) in list {
                    if made == missing {
                        break;
                    }
                    // A held edge keeps its nodes.
                    if self.held.contains_key(&(a.min(b), a.max(b))) {
                        continue;
                    }
                    let tris: Vec<u32> = edges.get(r).unwrap_or_default().iter().map(|e| e.2).collect();
                    if tris.iter().any(|&t| busy.get(t as usize) != Some(&false)) {
                        continue;
                    }
                    let (place, m) = self.remesh_split_point(a, b, &tris, true);
                    if !tris.iter().all(|&t| self.tris.get(t as usize).is_none_or(|tri| self.splits_cleanly(tri, a, b, m))) {
                        continue;
                    }
                    for &t in &tris {
                        if let Some(x) = busy.get_mut(t as usize) {
                            *x = true;
                        }
                    }
                    chosen.push((a, b, tris, place, m));
                    made += 1;
                }
            }
            let added: usize = chosen.iter().map(|c| c.2.len()).sum();
            if self.tris.len() + added > self.max_elements {
                return Err(Error::Limit(format!("refining reached the {} elements allowed: mesh coarser or allow more", self.max_elements)));
            }
            let mut changed = chosen.len();
            for (a, b, tris, place, m) in chosen {
                self.split_edge_at(a, b, &tris, place, m)?;
            }

            let edges = edge_list(&self.tris);
            let (mut quota, mut candidates) = (std::collections::BTreeMap::new(), Vec::new());
            for (c, list) in self.curve_segments(&edges) {
                let extra = list.len().saturating_sub(wanted(c, list.len()));
                if extra > 0 {
                    quota.insert(c, extra);
                    candidates.extend(list);
                }
            }
            if !candidates.is_empty() {
                // Two segments of the size may become one until the nodes are spaced.
                changed += self.collapse_once(&edges, candidates, Some(2.0 * self.size), Some(quota));
            }
            if changed == 0 {
                break;
            }
        }
        for _ in 0..sweeps {
            fieldcraft_model::progress::check()?;
            self.space_curve_nodes();
            self.flip(false);
            self.smooth();
        }
        self.space_curve_nodes();
        let edges = edge_list(&self.tris);
        self.report.undivided_curves = self.curve_segments(&edges).iter().filter(|(c, list)| wanted(**c, list.len()) != list.len()).count();
        Ok(())
    }

    /// Move the nodes of every curve towards equal spacing along it, each as far as no triangle
    /// folds: all the way, else half, else a quarter.
    fn space_curve_nodes(&mut self) {
        let edges = edge_list(&self.tris);
        let around = self.vertex_tris();
        for (c, list) in self.curve_segments(&edges) {
            let Some(chain) = self.chain(&list) else { continue };
            let mut along = Vec::with_capacity(chain.len());
            let mut length = 0.0;
            for (k, &v) in chain.iter().enumerate() {
                if let Some(&u) = k.checked_sub(1).and_then(|j| chain.get(j)) {
                    length += dist(self.pt(u), self.pt(v));
                }
                along.push(length);
            }
            let before: Vec<P> = chain.iter().map(|&v| self.pt(v)).collect();
            let mut from = 0;
            for (k, &v) in chain.iter().enumerate().take(list.len()).skip(1) {
                if self.place_of(v) != Place::Curve(c) || self.fixed.contains(&v) {
                    continue;
                }
                let s = length * k as f64 / list.len() as f64;
                while along.get(from + 1).is_some_and(|x| *x < s) {
                    from += 1;
                }
                let (Some(&a), Some(&b), Some(&p), Some(&q)) = (along.get(from), along.get(from + 1), before.get(from), before.get(from + 1)) else {
                    break;
                };
                let t = if b > a { (s - a) / (b - a) } else { 0.0 };
                let (to, old) = (add(p, scale(sub(q, p), t)), self.pt(v));
                for part in [1.0, 0.5, 0.25] {
                    let x = self.on_curve(c, add(old, scale(sub(to, old), part)));
                    if self.keeps_triangles(v, x, around.of(v), &[]) {
                        if let Some(slot) = self.points.get_mut(v as usize) {
                            *slot = x;
                        }
                        break;
                    }
                }
            }
        }
    }

    /// The vertices of a curve's segments in order, from an end of an open one and from a corner
    /// (else the smallest vertex) round a closed one, which is repeated at the end. `None` when
    /// they do not make one chain.
    fn chain(&self, list: &[CurveEdge]) -> Option<Vec<u32>> {
        let mut next: std::collections::BTreeMap<u32, Vec<u32>> = Default::default();
        for &(_, a, b, _) in list {
            next.entry(a).or_default().push(b);
            next.entry(b).or_default().push(a);
        }
        let start = next
            .iter()
            .find(|(_, n)| n.len() == 1)
            .or_else(|| next.iter().find(|(v, _)| self.place_of(**v) == Place::Corner))
            .or_else(|| next.iter().next());
        let start = *start?.0;
        let mut chain = vec![start];
        let (mut before, mut v) = (start, start);
        for _ in 0..list.len() {
            let n = next.get(&v).filter(|n| n.len() <= 2)?;
            let to = if v == start { *n.first()? } else { *n.iter().find(|&&u| u != before)? };
            (before, v) = (v, to);
            chain.push(v);
            if v == start {
                break;
            }
        }
        (chain.len() == list.len() + 1).then_some(chain)
    }

    /// Drop the vertices no triangle uses.
    fn compact(&mut self) -> Result<()> {
        let mut used = vec![false; self.points.len()];
        for v in self.tris.iter().flatten() {
            if let Some(u) = used.get_mut(*v as usize) {
                *u = true;
            }
        }
        let mut new = vec![u32::MAX; self.points.len()];
        let (mut points, mut place) = (Vec::new(), Vec::new());
        let mut corner_curves = std::collections::BTreeMap::new();
        for (v, u) in used.iter().enumerate() {
            if *u {
                let nv = index(points.len())?;
                if let Some(slot) = new.get_mut(v) {
                    *slot = nv;
                }
                points.push(self.pt(v as u32));
                place.push(self.place_of(v as u32));
                if let Some(l) = self.corner_curves.get(&(v as u32)) {
                    corner_curves.insert(nv, l.clone());
                }
            }
        }
        for tri in &mut self.tris {
            *tri = tri.map(|v| new.get(v as usize).copied().unwrap_or(v));
        }
        self.points = points;
        self.place = place;
        self.corner_curves = corner_curves;
        let renumber = |v: u32| new.get(v as usize).copied().unwrap_or(v);
        self.held = std::mem::take(&mut self.held)
            .into_iter()
            .map(|((a, b), m)| {
                let (a, b) = (renumber(a), renumber(b));
                ((a.min(b), a.max(b)), m)
            })
            .collect();
        self.held_chain = std::mem::take(&mut self.held_chain)
            .into_iter()
            .map(|((a, b), c)| {
                let (a, b) = (renumber(a), renumber(b));
                ((a.min(b), a.max(b)), c)
            })
            .collect();
        self.curve_of = std::mem::take(&mut self.curve_of)
            .into_iter()
            .map(|((a, b), c)| {
                let (a, b) = (renumber(a), renumber(b));
                ((a.min(b), a.max(b)), c)
            })
            .collect();
        for ch in &mut self.held_chains {
            for v in &mut ch.nodes {
                *v = renumber(*v);
            }
        }
        self.fixed = std::mem::take(&mut self.fixed).into_iter().map(renumber).collect();
        Ok(())
    }

    /// Flip the edges inside faces where that evens out the valences (`delaunay` false), or
    /// where the two angles facing the edge add up to more than 180° (true: the Delaunay
    /// criterion, which removes needles).
    fn flip(&mut self, delaunay: bool) {
        let mut capped = true;
        for _ in 0..if delaunay { DELAUNAY_SUBPASSES } else { FLIP_SUBPASSES } {
            let edges = edge_list(&self.tris);
            let groups = edge_groups(&edges);
            let mut valence = vec![0i64; self.points.len()];
            for &(a, b, _) in &groups {
                for v in [a, b] {
                    if let Some(x) = valence.get_mut(v as usize) {
                        *x += 1;
                    }
                }
            }
            let ideal = |v: u32| match self.place_of(v) {
                Place::Face(_) => Some(6),
                Place::Curve(_) => Some(4),
                Place::Corner => None,
            };
            let val = |v: u32| valence.get(v as usize).copied().unwrap_or(0);
            let deviation = |v: u32, delta: i64| ideal(v).map_or(0, |i| (val(v) + delta - i).abs());
            let mut locked = vec![false; self.points.len()];
            let mut flips: Vec<(u32, u32, [u32; 3], [u32; 3])> = Vec::new();
            for (a, b, r) in groups {
                let Some(group) = edges.get(r) else { continue };
                if self.is_curve_edge(group) {
                    continue;
                }
                let (Some(&(_, _, t1)), Some(&(_, _, t2))) = (group.first(), group.get(1)) else { continue };
                let (Some(&tri1), Some(&tri2)) = (self.tris.get(t1 as usize), self.tris.get(t2 as usize)) else { continue };
                // Orient: tri1 runs a → b, tri2 runs b → a.
                let runs = |t: &[u32; 3], u: u32, v: u32| (0..3).find(|&k| t[k] == u && t[(k + 1) % 3] == v).map(|k| t[(k + 2) % 3]);
                let (u, v, c, d) = match (runs(&tri1, a, b), runs(&tri2, b, a), runs(&tri1, b, a), runs(&tri2, a, b)) {
                    (Some(c), Some(d), _, _) => (a, b, c, d),
                    (_, _, Some(c), Some(d)) => (b, a, c, d),
                    _ => continue,
                };
                if c == d || [u, v, c, d].iter().any(|x| locked.get(*x as usize) != Some(&false)) {
                    continue;
                }
                if delaunay {
                    let face = self.face.get(t1 as usize).copied().unwrap_or(0);
                    let flat = exact::PlaneFrame::of(self.target.analytic(face));
                    let angle = |at: u32| crate::vec3::angle_deg(sub(self.pt(u), self.pt(at)), sub(self.pt(v), self.pt(at)));
                    let unfit = match flat {
                        // On a plane, exactly: d inside the circle through u, v, c.
                        Some(frame) => !frame.in_circle(self.pt(u), self.pt(v), self.pt(c), self.pt(d)),
                        // On a curved face, the angles in space (no plane holds the four points).
                        None => angle(c) + angle(d) <= 180.0 + DELAUNAY_SLACK,
                    };
                    if unfit {
                        continue;
                    }
                } else {
                    let before = deviation(u, 0) + deviation(v, 0) + deviation(c, 0) + deviation(d, 0);
                    let after = deviation(u, -1) + deviation(v, -1) + deviation(c, 1) + deviation(d, 1);
                    if after >= before {
                        continue;
                    }
                }
                // The new edge c–d must not exist already.
                let key = (c.min(d), c.max(d));
                if edges.get(edges.partition_point(|e| (e.0, e.1) < key)).is_some_and(|e| (e.0, e.1) == key) {
                    continue;
                }
                let new1 = [c, u, d];
                let new2 = [c, d, v];
                if !self.flip_keeps(tri1, tri2, new1, new2) {
                    continue;
                }
                for x in [u, v, c, d] {
                    if let Some(l) = locked.get_mut(x as usize) {
                        *l = true;
                    }
                }
                flips.push((t1, t2, new1, new2));
            }
            if flips.is_empty() {
                capped = false;
                break;
            }
            self.report.flips += flips.len();
            for (t1, t2, n1, n2) in flips {
                if let Some(s) = self.tris.get_mut(t1 as usize) {
                    *s = n1;
                }
                if let Some(s) = self.tris.get_mut(t2 as usize) {
                    *s = n2;
                }
            }
        }
        // The next pass goes on where this one stopped.
        if delaunay {
            self.report.stopped.delaunay = capped;
        } else {
            self.report.stopped.flip = capped;
        }
    }

    /// Whether triangles `new1` and `new2` may replace `tri1` and `tri2` (a flip of their shared
    /// edge): each keeps area and turns by at most [`FOLD_ANGLE`] from the pair's normal, they do
    /// not fold against each other, and neither turns over against either one it replaces
    /// (exactly).
    fn flip_keeps(&self, tri1: [u32; 3], tri2: [u32; 3], new1: [u32; 3], new2: [u32; 3]) -> bool {
        let (n1, n2) = (self.tri_normal(&tri1), self.tri_normal(&tri2));
        let old = add(scale(n1, 1.0 / norm(n1).max(f64::MIN_POSITIVE)), scale(n2, 1.0 / norm(n2).max(f64::MIN_POSITIVE)));
        let (m1, m2) = (self.tri_normal(&new1), self.tri_normal(&new2));
        let kept =
            |n: P, x: &[u32; 3]| 0.5 * norm(n) > min_area(&x.map(|v| self.pt(v)), self.size) && dot(n, old) > FOLD_COSINE * norm(n) * norm(old);
        let at = |t: &[u32; 3]| t.map(|x| self.pt(x));
        let turned = [new1, new2].iter().any(|m| [tri1, tri2].iter().any(|o| !exact::same_facing(at(o), at(m))));
        kept(m1, &new1) && kept(m2, &new2) && !turned && dot(m1, m2) > FOLD_COSINE * norm(m1) * norm(m2)
    }

    /// The least corner (degrees) of the triangle on positions `p`.
    fn least_corner(p: [P; 3]) -> f64 {
        (0..3).map(|k| crate::vec3::angle_deg(sub(p[(k + 1) % 3], p[k]), sub(p[(k + 2) % 3], p[k]))).fold(180.0, f64::min)
    }

    /// Lift every triangle corner under [`POOR_ANGLE`], the 20° rule the recombination keeps
    /// (Remacle et al. 2012): such a triangle is a cap (a corner near 180°) or a needle (a short
    /// edge; Shewchuk, *What is a good linear finite element?*, 2002). It is flipped across the
    /// edge opposite its largest corner where that raises the least corner of the two triangles,
    /// else a vertex of it free on its face moves to the middle of its neighbours where that
    /// raises the least corner round it. A triangle every vertex of which is held stays. Bounded
    /// by [`MAX_SUBPASSES`] rounds ([`Stopped::slivers`] when it ends with work left), each
    /// counted in [`ShellReport::unslivered`].
    fn unsliver(&mut self) {
        self.report.stopped.slivers = false;
        let corner = |w: &Self, t: &[u32; 3]| Self::least_corner(t.map(|v| w.pt(v)));
        for _ in 0..MAX_SUBPASSES {
            let slivers: Vec<usize> = (0..self.tris.len()).filter(|&t| self.tris.get(t).is_some_and(|x| corner(self, x) < POOR_ANGLE)).collect();
            if slivers.is_empty() {
                return;
            }
            let around = self.vertex_tris();
            let mut locked = vec![false; self.points.len()];
            let is_locked = |l: &[bool], v: u32| l.get(v as usize) != Some(&false);
            let mut changed = 0;
            for t in slivers {
                let Some(&tri) = self.tris.get(t) else { continue };
                if tri.iter().any(|&v| is_locked(&locked, v)) || corner(self, &tri) >= POOR_ANGLE {
                    continue;
                }
                // The cap's flip: the edge u–v opposite the largest corner, at c.
                let p = tri.map(|v| self.pt(v));
                let k = (0..3)
                    .max_by(|&i, &j| {
                        let a = |i: usize| crate::vec3::angle_deg(sub(p[(i + 1) % 3], p[i]), sub(p[(i + 2) % 3], p[i]));
                        a(i).total_cmp(&a(j))
                    })
                    .unwrap_or(0);
                let (c, u, v) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
                let face = self.face.get(t).copied();
                let others: Vec<u32> =
                    around.of(u).iter().copied().filter(|&o| o as usize != t && self.tris.get(o as usize).is_some_and(|x| x.contains(&v))).collect();
                let flipped = match others.as_slice() {
                    [t2] if self.face.get(*t2 as usize).copied() == face && !self.held.contains_key(&(u.min(v), u.max(v))) => {
                        let tri2 = self.tris.get(*t2 as usize).copied().unwrap_or(tri);
                        let d = tri2.iter().copied().find(|&x| x != u && x != v).unwrap_or(c);
                        let exists = around.of(c).iter().any(|&o| self.tris.get(o as usize).is_some_and(|x| x.contains(&d)));
                        let (new1, new2) = ([c, u, d], [c, d, v]);
                        let gains = corner(self, &new1).min(corner(self, &new2)) > corner(self, &tri).min(corner(self, &tri2));
                        if d != c && !exists && !is_locked(&locked, d) && gains && self.flip_keeps(tri, tri2, new1, new2) {
                            if let Some(x) = self.tris.get_mut(t) {
                                *x = new1;
                            }
                            if let Some(x) = self.tris.get_mut(*t2 as usize) {
                                *x = new2;
                            }
                            for x in [u, v, c, d] {
                                if let Some(l) = locked.get_mut(x as usize) {
                                    *l = true;
                                }
                            }
                            true
                        } else {
                            false
                        }
                    }
                    _ => false,
                };
                if flipped {
                    changed += 1;
                    continue;
                }
                // The needle's move: a vertex free on its face, to the middle of its neighbours.
                for &w in &tri {
                    let place = self.place_of(w);
                    if !matches!(place, Place::Face(_)) || self.fixed.contains(&w) {
                        continue;
                    }
                    let ring = around.of(w);
                    let mut near: Vec<u32> = ring.iter().filter_map(|&o| self.tris.get(o as usize)).flatten().copied().filter(|&x| x != w).collect();
                    near.sort_unstable();
                    near.dedup();
                    if near.is_empty() || near.iter().any(|&x| is_locked(&locked, x)) {
                        continue;
                    }
                    let mean = scale(near.iter().fold([0.0; 3], |s, &x| add(s, self.pt(x))), 1.0 / near.len() as f64);
                    let to = self.on_geometry(place, mean);
                    let least = |at: &dyn Fn(u32) -> P| {
                        ring.iter().filter_map(|&o| self.tris.get(o as usize)).map(|x| Self::least_corner(x.map(at))).fold(180.0, f64::min)
                    };
                    let before = least(&|x| self.pt(x));
                    let after = least(&|x| if x == w { to } else { self.pt(x) });
                    if after > before && self.keeps_triangles(w, to, ring, &[]) {
                        if let Some(slot) = self.points.get_mut(w as usize) {
                            *slot = to;
                        }
                        for x in near.iter().copied().chain([w]) {
                            if let Some(l) = locked.get_mut(x as usize) {
                                *l = true;
                            }
                        }
                        changed += 1;
                        break;
                    }
                }
            }
            self.report.unslivered += changed;
            if changed == 0 {
                return;
            }
        }
        self.report.stopped.slivers = true;
    }

    /// Move each vertex towards its neighbours' average in its tangent plane (along its curve
    /// for a curve vertex), back onto the geometry, where no triangle folds.
    fn smooth(&mut self) {
        let around = self.vertex_tris();
        let edges = edge_list(&self.tris);
        // Per vertex, its neighbours, and for a curve vertex its neighbours along curve edges.
        let groups: Vec<(u32, u32, bool)> =
            edge_groups(&edges).into_iter().map(|(a, b, r)| (a, b, edges.get(r).is_some_and(|g| self.is_curve_edge(g)))).collect();
        let n = self.points.len();
        let nbr = Rows::build(n, || groups.iter().flat_map(|&(a, b, _)| [(a, b), (b, a)]));
        let along = Rows::build(n, || groups.iter().filter(|g| g.2).flat_map(|&(a, b, _)| [(a, b), (b, a)]));
        // Where each vertex would go, from the positions before the sweep (in parallel: the
        // projection is the cost), then each move made in vertex order where nothing folds.
        let this = &*self;
        let moves = fieldcraft_parallel::map_grained(n, GRAIN, |v| {
            let v = v as u32;
            if this.fixed.contains(&v) {
                return None;
            }
            let place = this.place_of(v);
            let list = match place {
                Place::Corner => return None,
                Place::Face(_) => nbr.of(v),
                Place::Curve(_) => along.of(v),
            };
            if list.is_empty() {
                return None;
            }
            let p = this.pt(v);
            let avg = scale(list.iter().fold([0.0; 3], |s, &u| add(s, this.pt(u))), 1.0 / list.len() as f64);
            let q = match place {
                Place::Face(_) => {
                    // The vertex normal, area-weighted.
                    let n = around.of(v).iter().filter_map(|&t| this.tris.get(t as usize)).fold([0.0; 3], |s, t| add(s, this.tri_normal(t)));
                    let l = norm(n);
                    if l <= 0.0 {
                        return None;
                    }
                    let n = scale(n, 1.0 / l);
                    let d = sub(avg, p);
                    add(p, sub(d, scale(n, dot(d, n))))
                }
                _ => avg,
            };
            Some(this.on_geometry(place, q))
        });
        for (v, q) in moves.into_iter().enumerate() {
            let Some(q) = q else { continue };
            if self.keeps_triangles(v as u32, q, around.of(v as u32), &[])
                && let Some(x) = self.points.get_mut(v)
            {
                *x = q;
            }
        }
    }

    /// The mesh with its curve edges and quality.
    fn finish(mut self) -> Result<ShellMesh> {
        self.compact()?;
        let edges = edge_list(&self.tris);
        let mut curve_edges = Vec::new();
        for (a, b, r) in edge_groups(&edges) {
            let Some(group) = edges.get(r) else { continue };
            // Counted on the final mesh, its boundary split as the size asks.
            if group.len() == 1 {
                self.report.free_edges += 1;
            } else if group.len() > 2 {
                self.report.junction_edges += 1;
            }
            if !self.is_curve_edge(group) {
                continue;
            }
            let Some(c) = self.edge_curve(a, b) else { continue };
            for &(_, _, t) in group {
                let Some(tri) = self.tris.get(t as usize) else { continue };
                if let Some(k) = (0..3).find(|&k| {
                    let (u, v) = (tri[k], tri[(k + 1) % 3]);
                    (u.min(v), u.max(v)) == (a, b)
                }) {
                    curve_edges.push((t, k as u8 + 1, c));
                }
            }
        }
        curve_edges.sort_unstable();
        let (lo, hi, poor) = corner_angles(&self.points, self.tris.iter().map(|t| &t[..]));
        self.check_facing()?;
        self.report.min_angle = lo;
        self.report.max_angle = hi;
        self.report.poor = poor;
        Ok(ShellMesh {
            points: self.points,
            triangles: self.tris,
            tri_face: self.face,
            quads: Vec::new(),
            quad_face: Vec::new(),
            curves: self.curves,
            curve_edges,
            tri_mids: Vec::new(),
            quad_mids: Vec::new(),
            report: self.report,
        })
    }

    /// How the triangle at `x` faces face `face`, decided exactly: its orientation about the
    /// face's normal at its centroid (`None` where the face has none).
    fn facing_face(&self, x: [P; 3], face: u32) -> Option<Sign> {
        let c = exact::centroid(x);
        let n = self.target.face_normal(face, c)?;
        Some(exact::facing(x, add(c, scale(n, self.size))))
    }

    /// Fails on the first triangle (in order) that is turned over against its face, has no area
    /// seen from it, or has no face normal to be checked against: the face's normal at the
    /// triangle's centroid, from the input tessellation (oriented as its nearest input triangle)
    /// or the exact surface, decided exactly ([`exact::facing`]).
    fn check_facing(&self) -> Result<()> {
        let this = self;
        // Per triangle, what is wrong with it (`None`: no normal) and where.
        let check = |t: usize| {
            let Some(tri) = this.tris.get(t) else { return Some((None, [0.0; 3])) };
            let x = tri.map(|v| this.pt(v));
            let f = this.face.get(t).copied().unwrap_or(u32::MAX);
            match this.facing_face(x, f) {
                Some(Sign::Positive) => None,
                sign => Some((sign, exact::centroid(x))),
            }
        };
        // In blocks of many tasks, cancellable between them; the first one wrong is the same.
        let block = 64 * GRAIN;
        for start in (0..self.tris.len()).step_by(block) {
            fieldcraft_model::progress::check()?;
            let count = block.min(self.tris.len() - start);
            let wrong = fieldcraft_parallel::map_grained(count, GRAIN, |t| check(start + t));
            // A cancel during the block wins over what it found.
            fieldcraft_model::progress::check()?;
            if let Some((sign, at)) = wrong.into_iter().flatten().next() {
                return Err(Error::failed(crate::message![
                    match sign {
                        None => "a shell element whose face has no normal there to check it against",
                        Some(Sign::Zero) => "a shell element with no area",
                        Some(_) => "a shell element turned over against its face",
                    },
                    " at ",
                    crate::message::point(at),
                    ": the remeshing went wrong there; mesh with another size or tolerance"
                ]));
            }
        }
        // A cancel during the last block still stops the mesh.
        fieldcraft_model::progress::check()?;
        Ok(())
    }
}
