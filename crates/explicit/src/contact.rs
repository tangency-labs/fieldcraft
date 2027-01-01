//! Penalty contact between element faces, with Coulomb friction.
//!
//! **Kinematics: segment to segment, both ways.** The normal contact pressure is integrated over
//! the overlap of each pair of facing faces: a secondary face and a main face it faces are
//! projected onto the secondary face's plane, each split into triangles, clipped against each
//! other (Sutherland–Hodgman), and the overlap is integrated with a three-point rule per
//! sub-triangle; at each point the gap g = (x_s − x_m) · n_m between the two faces (n_m the main
//! face's outward normal) gives a penalty pressure p = ε (−g) where they overlap, which acts on
//! the secondary face's nodes with weights N_i^s and on the main face's with −N_j^m. This is the
//! segmentation and integration of mortar contact (M. A. Puso, T. A. Laursen, *A mortar
//! segment-to-segment contact method for large deformation solid mechanics*, CMAME
//! 193:601–629, 2004) with the penalty applied at the integration points (K. A. Fischer, P.
//! Wriggers, *Frictionless 2D contact formulations for finite deformations based on the mortar
//! method*, Comput. Mech. 36:226–244, 2005): for a uniform pressure across flat faces both sides
//! receive exactly the consistent nodal forces ∫ p N dA, whatever the meshes, so the contact
//! patch test is passed — node-to-segment contact fails it on non-matching meshes (R. L. Taylor,
//! P. Papadopoulos, *On a patch test for contact problems in two dimensions*, 1991). Every
//! contact runs both ways — a pair with each surface as the secondary in turn, single-surface
//! (general and self) contact with every face against every other one that shares no node with
//! it — at half the penalty each, so neither side is privileged and no corner of either surface
//! sinks into the other. Two faces are in contact where they face each other (their normals more
//! than [`FACING`] from parallel, which keeps the faces of one body that meet at an edge apart)
//! and the gap is negative but no deeper than half the main face's element is thick, undeformed
//! and as it is now (deeper, the surfaces have passed through each other). Faces of eroded
//! elements leave the contact.
//!
//! **Self contact** is general contact on one body's faces: nothing in the search or the
//! integration asks which body a face belongs to, so a body that folds onto itself meets itself
//! as two bodies meet (single-surface contact: D. J. Benson, J. O. Hallquist, CMAME 78:141–163,
//! 1990; T. Belytschko, W. K. Liu, B. Moran, K. I. Elkhodary, *Nonlinear Finite Elements for
//! Continua and Structures*, 2nd ed., Wiley 2014, ch. 10). Three rules keep a body
//! from touching itself where it only bends or squeezes, and each holds for a reason:
//!
//! 1. *A face never meets a face that shares a node with it* (its neighbours, however sharply the
//!    surface folds). Two faces with a node in common meet at an edge or a corner of the surface:
//!    they touch by construction, not because the body closed on itself.
//! 2. *A face never meets a face of its own element.* A hexahedron's opposite faces share no node,
//!    so rule 1 does not exclude them. They are the two sides of one piece of material: the
//!    element's stiffness is what carries a squeeze between them, and a contact force across it
//!    would count the squeeze twice. The far face could only be passed by turning the element
//!    inside out (a volume that is not positive), and that is the element's failure, not a
//!    contact. A contact between two parts always involves two elements, so no genuine contact
//!    is lost.
//! 3. *The depth limit is half the smallest of the main face's element's undeformed thickness, its
//!    current thickness (its volume over the face's area) and its smallest current local
//!    thickness under the face* (how far behind the face, along its normal at the closest point,
//!    the element's nodes that are not on it lie; positive values only, and where there is none
//!    the other two stand). The limit tells a point that has passed through a surface from one
//!    that rests on it. The far exterior face of a squeezed layer lies behind the element's far
//!    side, so at least the element's local thickness away from the face (the element's far
//!    nodes are that far behind it, and the layers between do not bring the far face nearer
//!    unless an element is turned inside out), and the limit, half of the smallest local
//!    thickness, cannot reach it without the surfaces crossing. Half the undeformed thickness
//!    did once the layer was squeezed below half, and half the average thickness did where the
//!    element is much thinner over one corner than on average: those were the false forces. A
//!    penetration that the penalty law gives is p/ε, set by the pressure p and the penalty ε, and
//!    it does not grow when the element is squeezed; the limit shrinks with the element, so it
//!    can cut a genuine contact only where p/ε passes half of the thinnest part of an element
//!    crushed under the face (a limit listed in the manual). The limit is never larger than the
//!    undeformed one, so no point is newly accepted, and a point is newly refused only where it
//!    lies deeper than half the current thickness of a squeezed element: everywhere else, and
//!    where the current thickness is even, the accepted points and the results are unchanged.
//!    The limit is a bound on the penetration of a genuine contact too: under a pressure that
//!    drives p/ε past half a crushed element's current thickness, the deepest points release
//!    (the far side of a crushed element cannot be told from a real penetration by its geometry,
//!    so the run does not warn). The remedy is a larger `penalty_scale` or a finer mesh.
//!
//! Each normal force and its reaction act along the main face's normal through both points, so
//! the contact keeps linear momentum, and angular momentum where the foot of the closest point on
//! the main face is not clamped to an edge (`qm.lateral == 0`: the force line then runs through
//! both points). The friction force at a node and its reaction at the point of the face under it
//! are a couple with an arm of the penetration plus the lateral offset of the foot, so with
//! friction, and where the lateral offset is zero, angular momentum changes by at most
//! δ_max μ ∫ F_n dt.
//!
//! **Search.** Every increment, from the positions alone (no search state is kept from one
//! increment to the next, so a run resumed from saved displacements rebuilds it exactly): each
//! surface's faces go into a bucket grid with their boxes grown by their depth limit
//! ([`fieldcraft_fem::contact::Grid`]: D. J. Benson, J. O. Hallquist, *A single surface contact
//! algorithm for the post-buckling analysis of shell structures*, CMAME 78:141–163, 1990); each
//! secondary face takes the main faces listed in the cells its box overlaps. The faces are
//! integrated in parallel, each on its own, and their forces added face by face in a fixed order,
//! so the result does not depend on how the faces are split among threads.
//!
//! **Penalty.** The penalty per area comes from the masses and the stable increment Δt:
//! ε = s γ min_i (m_i / A_i) / Δt², with m_i the lumped mass of node i and A_i the area that
//! bounds its contact stiffness, over the nodes of the contact. The stiffness entries of node i
//! in direction d sum to at most 2 ε Σ_f a_f |n_f,d| Σ_d′ |n_f,d′| over its faces f (a_f its
//! share of the face, a quarter of a quadrilateral or a third of a triangle, n_f the unit normal;
//! its weights over a face sum to one on both sides), so A_i = κ_i max_d Σ_f a_f |n_f,d| with
//! κ_i = max_f Σ_d |n_f,d| ∈ [1, √3]: the node's area on a flat surface in any orientation, and
//! no more than the largest of its areas facing one way at an edge or a corner. By Gershgorin's
//! theorem the contact then adds at most 2 s γ / Δt² to the square of any frequency (Weyl's
//! inequality adds it to the elements'); with γ = [`GAMMA`] and the
//! default increment scale (0.9 of the critical increment, ω Δt ≤ 1.8) the step stays under the
//! stability limit ω Δt = 2 (1.8² + 2γ ≤ 4) and contact never shortens the increment. The penalty
//! scale s ≤ 1 only softens it. The pressure stiffness this gives is about a fifth of the
//! smallest element's M/h (M the constrained modulus): stiffer than the element-based penalty
//! f K A²/V with its usual f = 0.1 (J. O. Hallquist, G. L. Goudreau, D. J. Benson, *Sliding
//! interfaces with contact-impact in large-scale Lagrangian computations*, CMAME 51:107–137,
//! 1985), and a uniform ε keeps a uniform pressure uniform.
//!
//! **Friction** at the secondary nodes by a regularised return map (P. Wriggers, *Computational
//! Contact Mechanics*, 2nd ed., Springer 2006, §5.2 and §10.3; J. C. Simo, T. A. Laursen, *An
//! augmented Lagrangian treatment of contact problems involving friction*, Comput. Struct.
//! 42(1):97–116, 1992): a node's normal force f_n is its share of the pressure, its tangential
//! force an elastic predictor, the previous force moved onto the current tangent plane less
//! k_t times the tangential motion of the node relative to the closest point of the main face that
//! pressed it most over the increment, t* = P t_n − k_t Δu_T with k_t the node's normal stiffness ε A_i / 2; if
//! |t*| ≤ μ f_n the node sticks (t = t*), otherwise it slips and the force returns to the cone,
//! t = μ f_n t*/|t*|, dissipating μ f_n (|t*| − μ f_n)/k_t. The reaction goes to the main face's
//! nodes with −N_j. The coefficient μ = μ_k + (μ_s − μ_k) e^{−d γ̇} follows the slip rate
//! γ̇ = |Δu_T|/Δt ([`fieldcraft_model::Friction`]). A node that leaves contact forgets its
//! tangential force.
//!
//! **Energy.** The contact forces enter the equations of motion like external forces; their work
//! (the penalty energy stored, plus what friction dissipates) is integrated with the trapezoidal
//! rule like the internal forces' (see [`crate::integrate`]), and the friction dissipation is
//! reported too.
//!
//! **Initial penetration.** Before the analysis each node of a secondary surface is projected
//! onto the faces of the main surface ([`fieldcraft_fem::contact::closest_point`]); a node behind
//! a face it lies over (within a fiftieth of the face's size), within the depth limit and with its
//! own faces facing it, is moved onto it (strain-free: the reference coordinates change before the
//! elements are built) or the analysis is refused with the node, the face and the depth, as the
//! contact's `initial_penetration` says.
//!
//! **Shells** touch with their sides, half the current thickness from the middle surface: each
//! side is a face of its own, the shell's face moved along its normal (an offset section's sides
//! follow the offset), and what presses on it goes to the shell's nodes. The moved face stays
//! over its nodes along the shell's normal, so a normal force has no moment about them where the
//! shell's normal is the main face's (the force then acts along the line through the nodes). Where
//! the two normals differ, the normal force is transferred along the main face's normal without the
//! moment of its lateral offset from the nodes: that moment is left out, and it vanishes where the
//! normals agree. Friction acts on the nodes too, its arm of half a thickness left out. General contact takes both sides of
//! every shell, a pair the sides its surfaces name. The two sides of one sheet never meet: those
//! of an element, and of elements with a common node, by the rules above, and the others because
//! a side lies a whole thickness behind the other, past the depth limit of half of one. A node's
//! stiffness counts the area of both sides, which can be pressed at once, and it rubs on each
//! separately.
//!
//! **Erosion.** The faces of eroded elements leave the contact, and the faces of the living solids
//! behind them join the surfaces that held a face of an eroded element (eroding contact: T.
//! Belytschko, J. I. Lin, *A three-dimensional impact-penetration algorithm with erosion*, Int.
//! J. Impact Eng. 5:111–127, 1987), so what breaks through one layer meets the next.
//! An element that failed inside the body before the surface got there is passed through when it
//! does; general contact on the whole model takes the walls of such a cavity at once. The nodes
//! that stay in a surface keep their friction state, and the penalty is worked out again for the
//! faces and the increment that are left.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Deref;
use std::sync::{Arc, OnceLock};

use fieldcraft_fem::contact::{Aabb, Grid, Projection, bounds, closest_point};
use fieldcraft_fem::frame::{cross, dot, norm, sub};
use fieldcraft_model::{Contact, ContactSurfaces, ElementFace, ElementKind, Friction, InitialPenetration, Model, Resolved, SectionKind};
use serde::Serialize;

use crate::elements::State;
use crate::{Error, Result};

/// The penalty's share of the stability budget: ε = s γ min(m/A) / Δt² (see the module docs).
pub const GAMMA: f64 = 0.3;

/// A node lies over a face when its lateral offset is at most this fraction of the face's size
/// (the initial-penetration check).
pub const EDGE_TOLERANCE: f64 = 0.02;

/// A point deeper than this fraction of the thickness of a face's element has passed through it.
pub const DEPTH_FRACTION: f64 = 0.5;

/// Facing faces: the dot product of their unit normals is below minus this.
pub const FACING: f64 = 0.1;

/// A node behind a face by less than this fraction of the coordinates' size is touching it:
/// coordinates are exact to a few units in the last place.
const ROUND_OFF: f64 = 1e-9; // unit-factors: relative to the coordinates' size
/// The rounds of moves one contact pass may take before its penetration is refused (a bound on the iteration).
const ADJUST_ROUNDS: usize = 8;

/// Faces per parallel integration / depth task.
const BLOCK: usize = 64;

/// Faces per parallel position / bounding-box task.
const POS_BLOCK: usize = 256;

/// Maximum vertices produced by clipping two triangles (convex bound is 6; even with
/// adversarial sign flips across 3 clip edges, 3 -> 4 -> 6 -> 9 <= 16).
const MAX_CLIP_POINTS: usize = 16;

/// The three-point rule on a triangle, exact for quadratics: barycentric points (of the second
/// and third corners), weights summing to one.
const TRIANGLE_RULE: [([f64; 2], f64); 3] =
    [([1.0 / 6.0, 1.0 / 6.0], 1.0 / 3.0), ([2.0 / 3.0, 1.0 / 6.0], 1.0 / 3.0), ([1.0 / 6.0, 2.0 / 3.0], 1.0 / 3.0)];

type Vec3 = [f64; 3];

/// The thickness of each shell element, by label, and its offset (the reference surface's place
/// from the middle along the element's normal, over the thickness).
type Shells = BTreeMap<u32, (f64, f64)>;

/// A face of a contact surface.
#[derive(Debug, Clone)]
pub struct Face {
    /// The corner nodes (system indices), in the face's order; the last unused on a triangle.
    pub nodes: [usize; 4],
    pub count: usize,
    /// The element's label, its position in [`crate::system::System::elements`] and the face
    /// number.
    pub element: u32,
    pub index: usize,
    pub face: u8,
    /// The nodes of the face's element (a node of it is never in contact with the face).
    pub owner: Vec<usize>,
    /// The penetration beyond which a point has passed through: [`DEPTH_FRACTION`] of the
    /// element's thickness under the face, undeformed (the initial-penetration check; during the
    /// analysis no more than that fraction of its current thickness, `Surface::fill_face_info`).
    pub depth: f64,
    /// For a face of a shell: its side.
    pub side: Option<ShellSide>,
}

/// One side of a shell: the surface half a thickness from its middle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShellSide {
    /// Undeformed thickness.
    pub thickness: f64,
    /// How far the side lies from the nodes along its outward normal, over the thickness.
    pub reach: f64,
}

impl Face {
    /// Face `f` of the element at `index` with nodes `owner`, its corners `corners`.
    fn new(kind: ElementKind, f: ElementFace, index: usize, corners: &[usize], owner: Vec<usize>, side: Option<ShellSide>, xyz: &[Vec3]) -> Face {
        let mut x = [[0.0; 3]; 4];
        let x_len = corners.len().min(4);
        for (slot, &n) in x.iter_mut().zip(corners) {
            *slot = xyz.get(n).copied().unwrap_or_default();
        }
        let x_slice = x.get(..x_len).unwrap_or_default();
        let mut ex = [[0.0; 3]; 8];
        let ex_len = if owner.len() <= 8 { owner.len() } else { 0 };
        for (slot, &n) in ex.iter_mut().zip(owner.iter().take(ex_len)) {
            *slot = xyz.get(n).copied().unwrap_or_default();
        }
        let ex_slice = ex.get(..ex_len).unwrap_or_default();
        let area = norm(area_vector(x_slice));
        // Thickness V/A; a face of no area or an element of no volume falls back on its size.
        let thickness = match side {
            Some(s) => s.thickness,
            None => volume(kind, ex_slice).filter(|v| *v > 0.0 && area > 0.0).map_or(size(x_slice), |v| v / area),
        };
        let mut nodes = [usize::MAX; 4];
        for (slot, n) in nodes.iter_mut().zip(corners) {
            *slot = *n;
        }
        Face { nodes, count: corners.len(), element: f.element, index, face: f.face, owner, depth: DEPTH_FRACTION * thickness, side }
    }

    /// The distance of the face from its nodes along its outward normal when a shell's thickness
    /// is `thickness` (0 on a solid).
    fn outward(&self, thickness: f64) -> f64 {
        self.side.map_or(0.0, |s| s.reach * thickness)
    }

    /// The undeformed thickness of a shell (0 on a solid).
    fn rest_thickness(&self) -> f64 {
        self.side.map_or(0.0, |s| s.thickness)
    }

    /// Tells the entries of a node's faces apart in a surface: 0 for solids, the side's face
    /// number for shells (a sheet pressed from both sides rubs on both).
    fn key(&self) -> u8 {
        if self.side.is_some() { self.face } else { 0 }
    }

    fn corners(&self) -> &[usize] {
        self.nodes.get(..self.count).unwrap_or_default()
    }
}

/// A solid element beside one that can erode.
#[derive(Debug, Clone)]
struct Solid {
    label: u32,
    kind: ElementKind,
    nodes: Vec<usize>,
}

/// The solids around the elements that can erode: what their removal exposes.
#[derive(Debug, Clone, Default)]
struct Solids {
    /// By position in [`crate::system::System::elements`].
    around: BTreeMap<usize, Solid>,
    /// Per element that can erode, the faces of its neighbours that lie on its own: the
    /// neighbour's position and its face number.
    across: BTreeMap<usize, Vec<(usize, u8)>>,
}

impl Solids {
    /// The neighbours of the solids whose material has damage or an erosion strain.
    fn new(model: &Model, resolved: &Resolved, node: &impl Fn(u32) -> Option<usize>, element: &impl Fn(u32) -> Option<usize>) -> Solids {
        let mut erodible: BTreeSet<u32> = BTreeSet::new();
        for section in model.sections().values() {
            let fails = model.material(&section.material).is_some_and(|m| m.plastic.is_some() && (m.erosion.is_some() || m.damage.is_some()));
            if fails && let Some(set) = resolved.sets.get(&section.set) {
                erodible.extend(&set.elements);
            }
        }
        let mut out = Solids::default();
        if erodible.is_empty() {
            return out;
        }
        // Two elements share a face when its corners are the same.
        let mut sides: Vec<([u32; 4], u32, u8)> = Vec::new();
        for (label, e) in model.elements() {
            if !matches!(e.kind, ElementKind::Hex8 | ElementKind::Tet4) {
                continue;
            }
            for (i, local) in e.kind.faces().iter().enumerate() {
                let mut key = [u32::MAX; 4];
                for (slot, n) in key.iter_mut().zip(*local) {
                    *slot = e.nodes.get(*n).copied().unwrap_or(u32::MAX);
                }
                key.sort_unstable();
                sides.push((key, *label, i as u8 + 1));
            }
        }
        sides.sort_unstable();
        for run in sides.chunk_by(|a, b| a.0 == b.0) {
            let [a, b] = run else { continue };
            for ((_, gone, _), (_, behind, face)) in [(a, b), (b, a)] {
                let (Some(i), Some(j), Some(e)) = (element(*gone), element(*behind), model.element(*behind)) else { continue };
                if !erodible.contains(gone) {
                    continue;
                }
                out.across.entry(i).or_default().push((j, *face));
                out.around.entry(j).or_insert_with(|| Solid {
                    label: *behind,
                    kind: e.kind,
                    nodes: e.nodes.iter().filter_map(|l| node(*l)).collect(),
                });
            }
        }
        out
    }

    /// Face `face` of the element at `index`.
    fn face(&self, index: usize, face: u8, xyz: &[Vec3]) -> Option<Face> {
        let solid = self.around.get(&index)?;
        let local = solid.kind.faces().get(usize::from(face).checked_sub(1)?)?;
        let corners: Vec<usize> = local.iter().filter_map(|k| solid.nodes.get(*k).copied()).collect();
        Some(Face::new(solid.kind, ElementFace { element: solid.label, face }, index, &corners, solid.nodes.clone(), None, xyz))
    }
}

/// Corner positions of a face (three for a triangle, four for a quadrilateral), kept inline.
#[derive(Debug, Clone, Copy, Default)]
struct FacePositions {
    nodes: [Vec3; 4],
    count: usize,
}

impl FacePositions {
    /// The corners at displacements `u`, a shell's moved out to its side at thickness `thickness`.
    fn from_face(face: &Face, xyz: &[Vec3], u: &[f64], node_offset: &[usize], thickness: f64) -> FacePositions {
        let mut nodes = [[0.0; 3]; 4];
        let corners = face.corners();
        for (slot, &n) in nodes.iter_mut().zip(corners) {
            *slot = position(xyz, u, node_offset, n);
        }
        let count = corners.len();
        if face.side.is_some()
            && let Some(x) = nodes.get_mut(..count)
        {
            let area = area_vector(x);
            let length = norm(area);
            if length > 0.0 {
                let out = area.map(|a| a / length * face.outward(thickness));
                for corner in x {
                    for (c, o) in corner.iter_mut().zip(out) {
                        *c += o;
                    }
                }
            }
        }
        FacePositions { nodes, count }
    }

    fn as_slice(&self) -> &[Vec3] {
        self.nodes.get(..self.count).unwrap_or_default()
    }
}

/// The nodes of a face's owning element (tet4 or hex8), kept inline for volume evaluation.
#[derive(Debug, Clone, Copy, Default)]
struct OwnerNodes {
    nodes: [usize; 8],
    count: usize,
}

impl OwnerNodes {
    fn from_slice(owner: &[usize]) -> OwnerNodes {
        let mut nodes = [0; 8];
        let count = if owner.len() <= 8 { owner.len() } else { 0 };
        for (slot, &n) in nodes.iter_mut().zip(owner.iter().take(count)) {
            *slot = n;
        }
        OwnerNodes { nodes, count }
    }

    fn positions(&self, xyz: &[Vec3], u: &[f64], node_offset: &[usize]) -> ([Vec3; 8], usize) {
        let mut buf = [[0.0; 3]; 8];
        for (slot, &n) in buf.iter_mut().zip(self.nodes.get(..self.count).unwrap_or_default()) {
            *slot = position(xyz, u, node_offset, n);
        }
        (buf, self.count)
    }
}

/// The nodes of a face's owning element that are not corners of the face itself
/// (1 for tet4, 4 for hex8), kept inline for [`local_thickness_opposites`].
#[derive(Debug, Clone, Copy, Default)]
struct OppositeNodes {
    nodes: [usize; 8],
    count: usize,
}

impl OppositeNodes {
    fn from_face(face: &Face) -> OppositeNodes {
        let mut nodes = [0; 8];
        let mut count = 0;
        let corners = face.corners();
        for &n in &face.owner {
            if !corners.contains(&n)
                && let Some(slot) = nodes.get_mut(count)
            {
                *slot = n;
                count += 1;
            }
        }
        OppositeNodes { nodes, count }
    }

    fn as_slice(&self) -> &[usize] {
        self.nodes.get(..self.count).unwrap_or_default()
    }
}

/// The faces and nodes of one surface.
#[derive(Debug, Clone, Default)]
pub struct Surface {
    pub faces: Vec<Face>,
    /// Its nodes, sorted (system indices); a node of a shell once per side in the surface.
    pub nodes: Vec<usize>,
    /// Per node, which of its faces the entry is for ([`Face::key`]).
    keys: Vec<u8>,
    /// Whether the surface is the whole outside of the model, cavities included.
    whole: bool,
    /// Eroded elements whose neighbours' faces have joined the surface.
    gone: BTreeSet<usize>,
    /// Per node (in `nodes` order), the faces that hold it.
    node_faces: Vec<Vec<usize>>,
    /// Per node, the area of the surface that bounds its contact stiffness (undeformed; see
    /// [`Interface::forces`]).
    area: Vec<f64>,
    /// Unique owning elements of the surface's faces, for deduplicated volume evaluation.
    owners: Vec<OwnerNodes>,
    /// Per face, its owning element's slot in `owners`.
    face_owner: Vec<usize>,
    /// Per face, the nodes of its owning element that are not corners of the face itself.
    opposites: Vec<OppositeNodes>,
    /// Per face, each corner's index in `nodes` (`usize::MAX` if unused).
    face_local_nodes: Vec<[usize; 4]>,
}

/// A node's friction state in one pass.
#[derive(Debug, Clone, Copy, Default)]
struct Slip {
    /// The tangential force on the node.
    force: Vec3,
}

/// One pass: the faces of a surface (secondary) against the faces of a surface (main).
#[derive(Debug, Clone)]
struct Pass {
    secondary: usize,
    main: usize,
    /// Per node of the secondary surface.
    slip: Vec<Slip>,
}

/// Reusable per-increment workspace for [`Interface::forces`]. Every buffer is cleared or
/// overwritten at the start of an increment; no search state carries across increments.
#[derive(Debug, Clone, Default)]
struct Scratch {
    positions: Vec<Vec<FacePositions>>,
    volumes: Vec<Vec<f64>>,
    info: Vec<Vec<FaceInfo>>,
    boxes: Vec<Vec<Aabb>>,
    blocks: Vec<BlockScratch>,
    normal: Vec<f64>,
    partner: Vec<Option<(usize, f64)>>,
}

/// A contact as the solver runs it.
#[derive(Debug, Clone)]
pub struct Interface {
    pub name: String,
    pub friction: Friction,
    pub scale: f64,
    pub surfaces: Vec<Surface>,
    passes: Vec<Pass>,
    /// Nodes moved onto the other surface before the analysis.
    pub adjusted: Vec<Adjustment>,
    /// min over the contact's nodes of mass / area, once the masses are known.
    mass_per_area: Option<f64>,
    solids: Arc<Solids>,
    scratch: Scratch,
}

/// A node moved onto a face before the analysis.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, serde::Deserialize)]
pub struct Adjustment {
    pub node: u32,
    pub element: u32,
    pub face: u8,
    /// How far it started inside.
    pub depth: f64,
}

/// What one evaluation of the contact forces found, per contact.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Evaluation {
    /// The normal force across the contact (the integrated pressure, both ways).
    pub normal_force: f64,
    /// The deepest penetration.
    pub penetration: f64,
    /// Integration points in contact.
    pub active: usize,
    /// Friction dissipated over the increment that led here.
    pub dissipation: f64,
}

fn invalid(m: impl Into<String>) -> Error {
    Error::Invalid(m.into())
}

/// The volume of a solid element of corners `x` (hex8 or tet4), for the thickness under a face.
fn volume(kind: ElementKind, x: &[Vec3]) -> Option<f64> {
    match kind {
        ElementKind::Hex8 => <[Vec3; 8]>::try_from(x).ok().and_then(|a| fieldcraft_fem::uniform::Hex8::hex8(&a).ok()).map(|k| k.volume),
        ElementKind::Tet4 => <[Vec3; 4]>::try_from(x).ok().and_then(|a| fieldcraft_fem::uniform::Tet4::tet4(&a).ok()).map(|k| k.volume),
        _ => None,
    }
}

/// Precomputed natural shape-function derivatives of `hex8` at its 2 × 2 × 2 Gauss points.
fn hex8_gauss_derivatives() -> &'static [[[f64; 3]; 8]; 8] {
    static DN: OnceLock<[[[f64; 3]; 8]; 8]> = OnceLock::new();
    DN.get_or_init(|| {
        let g = 1.0 / 3f64.sqrt();
        std::array::from_fn(|gp| {
            let p = fieldcraft_fem::shape::HEX_CORNERS[gp];
            let s = fieldcraft_fem::shape::hex8(p.map(|c| c * g));
            std::array::from_fn(|i| s.dn[i])
        })
    })
}

/// The volume of a solid element of corners `x` as it is now: a tet4's, or a hex8's trilinear
/// map's by the 2 × 2 × 2 Gauss rule (exact: det J is at most quadratic in each natural
/// coordinate); no check, so a distorted element gives what it gives (the caller falls back when
/// it is not positive).
fn current_volume(x: &[Vec3]) -> f64 {
    match x {
        [a, b, c, d] => dot(sub(*b, *a), cross(sub(*c, *a), sub(*d, *a))) / 6.0,
        _ if x.len() == 8 => {
            let mut v = 0.0;
            for gp_dn in hex8_gauss_derivatives() {
                let mut j = [[0.0; 3]; 3];
                for (dn, y) in gp_dn.iter().zip(x) {
                    for (row, d) in j.iter_mut().zip(dn) {
                        for k in 0..3 {
                            row[k] += d * y[k];
                        }
                    }
                }
                v += dot(j[0], cross(j[1], j[2]));
            }
            v
        }
        _ => 0.0,
    }
}

/// The smallest current local thickness of a face's element under it: the smallest distance
/// behind the face of the element's precomputed `opposites` (nodes not on the face), each taken
/// at the closest point of the face's own (bilinear) surface along the normal there, the same
/// measure the contact's gap uses, so a warped face or a sheared element is measured as it is.
/// Only positive, finite distances count (`None` when there are none: an element turned inside
/// out). `x` are the face's corners now. For a tetrahedron it is the opposite node's height,
/// three times V/A; for a hexahedron squeezed evenly it is V/A.
fn local_thickness_opposites(opposites: &[usize], x: &[Vec3], xyz: &[Vec3], u: &[f64], node_offset: &[usize]) -> Option<f64> {
    opposites
        .iter()
        .filter_map(|&node| closest_point(x, position(xyz, u, node_offset, node)))
        .map(|p| -p.gap)
        .filter(|h| *h > 0.0 && h.is_finite())
        .min_by(f64::total_cmp)
}

/// A face's area vector (its outward normal times its area, flat or bilinear).
fn area_vector(x: &[Vec3]) -> Vec3 {
    match x {
        [a, b, c] => cross(sub(*b, *a), sub(*c, *a)).map(|v| 0.5 * v),
        [a, b, c, d] => cross(sub(*c, *a), sub(*d, *b)).map(|v| 0.5 * v),
        _ => [0.0; 3],
    }
}

/// The largest side of a face's bounding box.
fn size(x: &[Vec3]) -> f64 {
    let b = bounds(x, 0.0);
    (0..3).map(|k| b[1][k] - b[0][k]).fold(0.0, f64::max)
}

/// Where a node is: its rest position plus its displacement.
fn position(xyz: &[Vec3], u: &[f64], node_offset: &[usize], node: usize) -> Vec3 {
    let x = xyz.get(node).copied().unwrap_or_default();
    let off = node_offset.get(node).copied().unwrap_or(0);
    [0, 1, 2].map(|k| x[k] + u.get(off + k).copied().unwrap_or(0.0))
}

/// A node's displacement increment.
fn shift(du: &[f64], node_offset: &[usize], node: usize) -> Vec3 {
    let off = node_offset.get(node).copied().unwrap_or(0);
    [0, 1, 2].map(|k| du.get(off + k).copied().unwrap_or(0.0))
}

fn add_force(force: &mut [f64], node_offset: &[usize], node: usize, v: &[f64; 3]) {
    let off = node_offset.get(node).copied().unwrap_or(0);
    for (k, c) in v.iter().enumerate() {
        if let Some(slot) = force.get_mut(off + k) {
            *slot += c;
        }
    }
}

impl Surface {
    /// The surface of element faces `faces`, its nodes, their faces and areas. `node` and
    /// `element` give a label's index among the analysed nodes and elements; `shells` holds the
    /// thickness and offset of the shell elements.
    fn new(
        model: &Model,
        shells: &Shells,
        faces: &[ElementFace],
        xyz: &[Vec3],
        node: &impl Fn(u32) -> Option<usize>,
        element: &impl Fn(u32) -> Option<usize>,
    ) -> Result<Surface> {
        let mut out = Vec::with_capacity(faces.len());
        for f in faces {
            let at = |what: &str| invalid(format!("element {} face {}: {what}", f.element, f.face));
            let el = model.element(f.element).ok_or_else(|| at("the element is missing"))?;
            // Face 1 is the side of the element's normal, which the offset (the reference
            // surface's place from the middle, over the thickness) is measured along.
            let side = shells
                .get(&f.element)
                .map(|&(thickness, offset)| ShellSide { thickness, reach: if f.face == 1 { 0.5 - offset } else { 0.5 + offset } });
            let taken = match el.kind {
                ElementKind::Hex8 | ElementKind::Tet4 => true,
                ElementKind::Tri3 | ElementKind::Quad4 => side.is_some(),
                _ => false,
            };
            if !taken {
                return Err(Error::NotSupported(format!(
                    "contact on the faces of {} elements (element {}); explicit contact acts on hex8 and tet4 faces and on tri3 and quad4 shells",
                    el.kind.name(),
                    f.element
                )));
            }
            let labels = model.face_nodes(*f).ok_or_else(|| at("no such face"))?;
            let corners: Vec<usize> = labels.iter().map(|l| node(*l).ok_or_else(|| at("a node is not analysed"))).collect::<Result<_>>()?;
            let owner: Vec<usize> = el.nodes.iter().filter_map(|l| node(*l)).collect();
            let index = element(f.element).ok_or_else(|| at("the element is not analysed"))?;
            out.push(Face::new(el.kind, *f, index, &corners, owner, side, xyz));
        }
        Ok(Surface::build(out, xyz))
    }

    /// The surface of `faces`: its nodes, their faces and areas.
    fn build(faces: Vec<Face>, xyz: &[Vec3]) -> Surface {
        let mut out = Surface::default();
        let mut owner_map: BTreeMap<usize, usize> = BTreeMap::new();
        for face in &faces {
            let owner_slot = *owner_map.entry(face.index).or_insert_with(|| {
                let slot = out.owners.len();
                // A shell has a thickness, not a volume to measure one from.
                out.owners.push(OwnerNodes::from_slice(if face.side.is_some() { &[] } else { &face.owner }));
                slot
            });
            out.face_owner.push(owner_slot);
            out.opposites.push(OppositeNodes::from_face(face));
        }
        out.faces = faces;
        let mut entries: Vec<(usize, u8)> = out.faces.iter().flat_map(|f| f.corners().iter().map(move |n| (*n, f.key()))).collect();
        entries.sort_unstable();
        entries.dedup();
        out.nodes = entries.iter().map(|(n, _)| *n).collect();
        out.keys = entries.iter().map(|(_, k)| *k).collect();
        out.node_faces = vec![Vec::new(); out.nodes.len()];
        out.face_local_nodes = Vec::with_capacity(out.faces.len());
        // Per node and direction, Σ_f A_f |n_f,d| / count, and the largest Σ_d |n_d| of its faces.
        let mut directional = vec![[0.0; 3]; out.nodes.len()];
        let mut spread = vec![1.0f64; out.nodes.len()];
        for (i, f) in out.faces.iter().enumerate() {
            let mut x = [[0.0; 3]; 4];
            let corners = f.corners();
            for (slot, &n) in x.iter_mut().zip(corners) {
                *slot = xyz.get(n).copied().unwrap_or_default();
            }
            let a = area_vector(x.get(..corners.len()).unwrap_or_default());
            let l = norm(a);
            let share = a.map(|c| c.abs() / f.count as f64);
            let kappa = if l > 0.0 { a.iter().map(|c| c.abs()).sum::<f64>() / l } else { 1.0 };
            let mut local = [usize::MAX; 4];
            for (slot, n) in local.iter_mut().zip(corners) {
                if let Ok(k) = entries.binary_search(&(*n, f.key())) {
                    *slot = k;
                    if let Some(list) = out.node_faces.get_mut(k) {
                        list.push(i);
                    }
                    if let (Some(d), Some(s)) = (directional.get_mut(k), spread.get_mut(k)) {
                        for c in 0..3 {
                            d[c] += share[c];
                        }
                        *s = s.max(kappa);
                    }
                }
            }
            out.face_local_nodes.push(local);
        }
        out.area = directional.iter().zip(&spread).map(|(d, s)| s * d.iter().copied().fold(0.0, f64::max)).collect();
        out
    }

    /// Whether elements eroded since the last call (`eroded`) change the surface: their faces
    /// leave it, and the faces of the living solids behind them join it. An element that eroded
    /// inside the body earlier is walked through when the surface reaches it.
    fn expose(&mut self, eroded: &[usize], failed: &impl Fn(usize) -> bool, solids: &Solids, xyz: &[Vec3]) -> bool {
        let held: BTreeSet<usize> = self.faces.iter().map(|f| f.index).collect();
        let mut reached: Vec<usize> = eroded.iter().copied().filter(|i| held.contains(i) || (self.whole && solids.across.contains_key(i))).collect();
        if reached.is_empty() {
            return false;
        }
        let mut joining: BTreeSet<(usize, u8)> = BTreeSet::new();
        // Each element is walked through once.
        while let Some(i) = reached.pop() {
            if !self.gone.insert(i) {
                continue;
            }
            for &(behind, face) in solids.across.get(&i).map(Vec::as_slice).unwrap_or_default() {
                if failed(behind) {
                    reached.push(behind);
                } else {
                    joining.insert((behind, face));
                }
            }
        }
        let mut faces = std::mem::take(&mut self.faces);
        faces.retain(|f| !failed(f.index));
        // A face the surface already holds is not counted twice: it would push back twice as hard.
        let held: BTreeSet<(usize, u8)> = faces.iter().map(|f| (f.index, f.face)).collect();
        faces.extend(joining.into_iter().filter(|key| !held.contains(key)).filter_map(|(index, face)| solids.face(index, face, xyz)));
        let (whole, gone) = (self.whole, std::mem::take(&mut self.gone));
        *self = Surface { whole, gone, ..Surface::build(faces, xyz) };
        true
    }

    /// Fill `out` with the faces' corner positions at displacements `u` and shell thicknesses
    /// `thickness`.
    fn fill_positions(
        &self,
        xyz: &[Vec3],
        u: &[f64],
        node_offset: &[usize],
        thickness: &(impl Fn(&Face) -> f64 + Sync),
        out: &mut Vec<FacePositions>,
    ) {
        out.resize(self.faces.len(), FacePositions::default());
        fieldcraft_parallel::chunks_mut(out, POS_BLOCK, |b, chunk| {
            let base = b * POS_BLOCK;
            for (offset, slot) in chunk.iter_mut().enumerate() {
                if let Some(f) = self.faces.get(base + offset) {
                    *slot = FacePositions::from_face(f, xyz, u, node_offset, thickness(f));
                }
            }
        });
    }

    /// The faces' corner positions before the analysis.
    fn positions(&self, xyz: &[Vec3]) -> Vec<FacePositions> {
        let mut out = Vec::new();
        self.fill_positions(xyz, &[], &[], &Face::rest_thickness, &mut out);
        out
    }

    /// Fill `out` with each face's geometry and depth limit at displacements `u` (corners at
    /// `positions`): [`DEPTH_FRACTION`] of the smallest of its element's undeformed thickness,
    /// its current thickness V/A (where it has a positive volume now) and its smallest current
    /// local thickness under the face ([`local_thickness_opposites`]). A body squeezed through
    /// its thickness brings the far side of its own layers of elements nearer than half an
    /// undeformed element without anything passing through; the far side stays at least the main
    /// face's element's local thickness away, even where the element is much thinner than it is
    /// on average, and the element's own opposite face is never a candidate (see
    /// [`integrate_face`]).
    #[allow(clippy::too_many_arguments)]
    fn fill_face_info(
        &self,
        xyz: &[Vec3],
        u: &[f64],
        node_offset: &[usize],
        positions: &[FacePositions],
        alive: &(impl Fn(&Face) -> bool + Sync),
        thickness: &(impl Fn(&Face) -> f64 + Sync),
        volumes: &mut Vec<f64>,
        out: &mut Vec<FaceInfo>,
    ) {
        let dedup = self.owners.len() < self.faces.len();
        if dedup {
            volumes.resize(self.owners.len(), 0.0);
            fieldcraft_parallel::chunks_mut(volumes, BLOCK, |b, chunk| {
                let base = b * BLOCK;
                for (offset, slot) in chunk.iter_mut().enumerate() {
                    if let Some(owner) = self.owners.get(base + offset) {
                        let (buf, count) = owner.positions(xyz, u, node_offset);
                        *slot = current_volume(buf.get(..count).unwrap_or_default());
                    }
                }
            });
        }
        let cached_volumes: &[f64] = if dedup { volumes.as_slice() } else { &[] };
        out.resize(self.faces.len(), FaceInfo::default());
        fieldcraft_parallel::chunks_mut(out, BLOCK, |b, chunk| {
            let base = b * BLOCK;
            for (offset, slot) in chunk.iter_mut().enumerate() {
                let i = base + offset;
                let (Some(f), Some(pos)) = (self.faces.get(i), positions.get(i)) else { continue };
                let x = pos.as_slice();
                let area = area_vector(x);
                let length = norm(area);
                let vol = if dedup {
                    self.face_owner.get(i).and_then(|&owner_slot| cached_volumes.get(owner_slot)).copied().unwrap_or(0.0)
                } else if let Some(owner) = self.face_owner.get(i).and_then(|&owner_slot| self.owners.get(owner_slot)) {
                    let (buf, count) = owner.positions(xyz, u, node_offset);
                    current_volume(buf.get(..count).unwrap_or_default())
                } else {
                    0.0
                };
                let average = vol / length;
                let mut depth = if f.side.is_some() { DEPTH_FRACTION * thickness(f) } else { f.depth };
                if average > 0.0 && average.is_finite() {
                    depth = depth.min(DEPTH_FRACTION * average);
                }
                if let Some(opposites) = self.opposites.get(i)
                    && let Some(local) = local_thickness_opposites(opposites.as_slice(), x, xyz, u, node_offset)
                {
                    depth = depth.min(DEPTH_FRACTION * local);
                }
                *slot = FaceInfo { area, length, edge: EDGE_TOLERANCE * size(x), depth, alive: alive(f) };
            }
        });
    }

    /// The nodes' outward normals (the sum of their faces' area vectors; not normalised).
    fn node_normals(&self, faces: &[FacePositions]) -> Vec<Vec3> {
        self.node_faces
            .iter()
            .map(|list| {
                let mut n = [0.0; 3];
                for a in list.iter().filter_map(|i| faces.get(*i)).map(|x| area_vector(x.as_slice())) {
                    for k in 0..3 {
                        n[k] += a[k];
                    }
                }
                n
            })
            .collect()
    }
}

/// Fill `out` with each face's bounding box grown by its depth limit in `info`.
fn fill_boxes(positions: &[FacePositions], info: &[FaceInfo], out: &mut Vec<Aabb>) {
    out.resize(positions.len(), [[0.0; 3]; 2]);
    fieldcraft_parallel::chunks_mut(out, POS_BLOCK, |b, chunk| {
        let base = b * POS_BLOCK;
        for (offset, slot) in chunk.iter_mut().enumerate() {
            let i = base + offset;
            if let (Some(pos), Some(fi)) = (positions.get(i), info.get(i)) {
                *slot = bounds(pos.as_slice(), fi.depth);
            }
        }
    });
}

/// The faces' grid for the global search at positions `positions`, each face's box grown by its
/// depth limit in `depths`.
fn grid(positions: &[FacePositions], depths: &[f64]) -> Grid {
    let boxes: Vec<Aabb> = positions.iter().zip(depths).map(|(x, d)| bounds(x.as_slice(), *d)).collect();
    Grid::new(&boxes, 4 * boxes.len() + 64)
}

/// The face a node at `x` (index `node`, outward normal `normal`) starts inside, among the grid's
/// candidates: over it, behind it within its depth limit, facing it; the nearest.
fn inside(surface: &Surface, positions: &[FacePositions], grid: &Grid, node: usize, x: Vec3, normal: Vec3) -> Option<(usize, Projection)> {
    let mut best: Option<(usize, Projection)> = None;
    for &c in grid.candidates(x) {
        let c = c as usize;
        let (Some(face), Some(fx_pos)) = (surface.faces.get(c), positions.get(c)) else { continue };
        if face.owner.contains(&node) {
            continue;
        }
        let fx = fx_pos.as_slice();
        let Some(q) = closest_point(fx, x) else { continue };
        let over = q.lateral <= EDGE_TOLERANCE * size(fx);
        let n = norm(normal);
        let facing = n == 0.0 || dot(normal, q.normal) < -FACING * n;
        if q.gap < 0.0 && -q.gap <= face.depth && over && facing && best.is_none_or(|b| q.distance < b.1.distance) {
            best = Some((c, q));
        }
    }
    best
}

/// A point of a plane in its own 2D coordinates.
type Point = [f64; 2];

fn cross2(o: Point, a: Point, b: Point) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// The signed area of a polygon (counter-clockwise positive).
fn signed_area(p: &[Point]) -> f64 {
    let mut s = 0.0;
    for (i, a) in p.iter().enumerate() {
        let b = p.get((i + 1) % p.len()).copied().unwrap_or(*a);
        s += a[0] * b[1] - a[1] * b[0];
    }
    0.5 * s
}

/// A small 2D polygon kept inline on the stack.
#[derive(Debug, Clone, Copy)]
struct Polygon {
    points: [Point; MAX_CLIP_POINTS],
    len: usize,
}

impl Polygon {
    fn new() -> Polygon {
        Polygon { points: [[0.0; 2]; MAX_CLIP_POINTS], len: 0 }
    }

    fn as_slice(&self) -> &[Point] {
        self.points.get(..self.len).unwrap_or_default()
    }

    fn push(&mut self, p: Point) {
        if let Some(slot) = self.points.get_mut(self.len) {
            *slot = p;
            self.len += 1;
        }
    }
}

impl Deref for Polygon {
    type Target = [Point];

    fn deref(&self) -> &[Point] {
        self.as_slice()
    }
}

/// `subject` clipped by the convex counter-clockwise polygon `clip` (Sutherland–Hodgman).
fn clip(subject: &[Point], clip: &[Point]) -> Polygon {
    let mut cur = Polygon::new();
    for &p in subject {
        cur.push(p);
    }
    let mut next = Polygon::new();
    for (i, a) in clip.iter().enumerate() {
        let Some(b) = clip.get((i + 1) % clip.len()).copied() else { break };
        next.len = 0;
        let input = cur.as_slice();
        let side = |p: Point| cross2(*a, b, p);
        for (j, p) in input.iter().enumerate() {
            let Some(q) = input.get((j + 1) % input.len()).copied() else { break };
            let (sp, sq) = (side(*p), side(q));
            if sp >= 0.0 {
                next.push(*p);
            }
            if (sp >= 0.0) != (sq >= 0.0) {
                let t = sp / (sp - sq);
                next.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
            }
        }
        std::mem::swap(&mut cur, &mut next);
        if cur.is_empty() {
            break;
        }
    }
    cur
}

/// Corner coordinates of a face projected onto a 2D plane (3 or 4 corners), kept inline.
#[derive(Debug, Clone, Copy, Default)]
struct FacePoints {
    points: [Point; 4],
    len: usize,
}

impl FacePoints {
    fn as_slice(&self) -> &[Point] {
        self.points.get(..self.len).unwrap_or_default()
    }
}

fn project_corners(fx: &[Vec3], flat: impl Fn(Vec3) -> Point) -> FacePoints {
    let mut out = FacePoints::default();
    for &x in fx {
        if let Some(slot) = out.points.get_mut(out.len) {
            *slot = flat(x);
            out.len += 1;
        }
    }
    out
}

/// Up to three 2D corners of a triangle, kept inline.
#[derive(Debug, Clone, Copy, Default)]
struct TriPoints {
    points: [Point; 3],
    len: usize,
}

impl TriPoints {
    fn as_slice(&self) -> &[Point] {
        self.points.get(..self.len).unwrap_or_default()
    }
}

/// The corners `t` of `points`, counter-clockwise.
fn counter_clockwise(t: &[usize; 3], points: &[Point]) -> TriPoints {
    let mut out = TriPoints::default();
    for &i in t {
        if let Some(&p) = points.get(i)
            && let Some(slot) = out.points.get_mut(out.len)
        {
            *slot = p;
            out.len += 1;
        }
    }
    if signed_area(out.as_slice()) < 0.0
        && let Some(slice) = out.points.get_mut(..out.len)
    {
        slice.reverse();
    }
    out
}

/// The triangles a face splits into (corner positions in its order).
fn triangles(count: usize) -> &'static [[usize; 3]] {
    if count == 3 { &[[0, 1, 2]] } else { &[[0, 1, 2], [0, 2, 3]] }
}

/// What the integration needs of each main face, worked out once per increment.
#[derive(Debug, Clone, Copy, Default)]
struct FaceInfo {
    /// Area vector and its length.
    area: Vec3,
    length: f64,
    /// The lateral offset beyond which a point is past the face's edge.
    edge: f64,
    /// The penetration beyond which a point has passed through it (see `Surface::fill_face_info`).
    depth: f64,
    alive: bool,
}

/// One parallel block of secondary faces against the main surface: reusable scratch for its
/// contributions to the nodal forces and to each secondary node's normal force.
#[derive(Debug, Clone)]
struct BlockScratch {
    /// Candidate main faces returned by `Grid::candidates_in`.
    found: Vec<u32>,
    /// (node, force) contributions, in face and integration-point order.
    forces: Vec<(usize, Vec3)>,
    /// (secondary node local index, normal force share, main face) when friction is active.
    normal: Vec<(usize, f64, usize)>,
    /// Per-face normal force total, summed sequentially in face order for bit-identical totals.
    face_totals: [f64; BLOCK],
    face_count: usize,
    penetration: f64,
    points: usize,
}

impl Default for BlockScratch {
    fn default() -> BlockScratch {
        BlockScratch {
            found: Vec::new(),
            forces: Vec::new(),
            normal: Vec::new(),
            face_totals: [0.0; BLOCK],
            face_count: 0,
            penetration: 0.0,
            points: 0,
        }
    }
}

impl BlockScratch {
    fn clear(&mut self) {
        self.forces.clear();
        self.normal.clear();
        self.face_count = 0;
        self.penetration = 0.0;
        self.points = 0;
    }
}

/// The penalty pressure integrated over the overlaps of secondary face `f` (corners `fx`) with
/// the main faces facing it, at penalty `eps` per area. Appends into `out` and returns this
/// face's normal-force sum.
#[allow(clippy::too_many_arguments)]
fn integrate_face(
    f: &Face,
    local_nodes: &[usize; 4],
    fx: &[Vec3],
    alive: bool,
    main: &Surface,
    mx: &[FacePositions],
    info: &[FaceInfo],
    grid: &Grid,
    eps: f64,
    track_normal: bool,
    out: &mut BlockScratch,
) -> f64 {
    let mut face_total = 0.0;
    if !alive {
        return face_total;
    }
    let area = area_vector(fx);
    let a = norm(area);
    if !(a > 0.0 && a.is_finite()) {
        return face_total;
    }
    let normal = area.map(|c| c / a);
    let n = fx.len() as f64;
    let center: Vec3 = [0, 1, 2].map(|k| fx.iter().map(|p| p[k]).sum::<f64>() / n);
    let Some(first) = fx.first().copied() else { return face_total };
    // A basis of the face's plane, (e1, e2, normal) right-handed.
    let r = sub(first, center);
    let r = sub(r, normal.map(|c| c * dot(r, normal)));
    let rl = norm(r);
    if !(rl > 0.0) {
        return face_total;
    }
    let e1 = r.map(|c| c / rl);
    let e2 = cross(normal, e1);
    let flat = |x: Vec3| -> Point {
        let d = sub(x, center);
        [dot(d, e1), dot(d, e2)]
    };
    let lift = |p: Point| -> Vec3 { [0, 1, 2].map(|k| center[k] + p[0] * e1[k] + p[1] * e2[k]) };
    let own = project_corners(fx, flat);
    let own_tris = triangles(f.count);
    let mut own_triangles = [TriPoints::default(); 2];
    let own_tri_count = own_tris.len().min(2);
    for (slot, t) in own_triangles.iter_mut().zip(own_tris) {
        *slot = counter_clockwise(t, own.as_slice());
    }
    grid.candidates_in(&bounds(fx, 0.0), &mut out.found);
    for idx in 0..out.found.len() {
        let Some(&c) = out.found.get(idx) else { break };
        let c = c as usize;
        let (Some(m), Some(x_pos), Some(mi)) = (main.faces.get(c), mx.get(c), info.get(c)) else { continue };
        // Never a face of the same element (a hexahedron's opposite faces share no node), nor
        // one that shares a node with this face.
        if !mi.alive || m.index == f.index || m.corners().iter().any(|k| f.corners().contains(k)) {
            continue;
        }
        if !(mi.length > 0.0) || dot(mi.area, normal) >= -FACING * mi.length {
            continue;
        }
        let x = x_pos.as_slice();
        let theirs = project_corners(x, flat);
        for s in own_triangles.get(..own_tri_count).unwrap_or_default() {
            for tm in triangles(m.count) {
                let t = counter_clockwise(tm, theirs.as_slice());
                let overlap = clip(t.as_slice(), s.as_slice());
                if overlap.len() < 3 {
                    continue;
                }
                let poly = overlap.as_slice();
                let Some(o) = poly.first().copied() else { continue };
                for w in poly.windows(2).skip(1) {
                    let (p, q) = (w[0], w[1]);
                    let tri_area = 0.5 * cross2(o, p, q);
                    if !(tri_area > 0.0) {
                        continue;
                    }
                    for (bary, weight) in TRIANGLE_RULE {
                        let y = [0, 1].map(|k| o[k] + bary[0] * (p[k] - o[k]) + bary[1] * (q[k] - o[k]));
                        let point = lift(y);
                        let Some(qm) = closest_point(x, point) else { continue };
                        // Over the main face (its foot not clamped to an edge), behind it, within
                        // its depth.
                        if !(qm.lateral <= mi.edge) {
                            continue;
                        }
                        let Some(qs) = closest_point(fx, point) else { continue };
                        let gap = dot(sub(qs.point, qm.point), qm.normal);
                        if !(gap < 0.0 && -gap <= mi.depth) {
                            continue;
                        }
                        let push = eps * (-gap) * weight * tri_area;
                        if !push.is_finite() {
                            continue;
                        }
                        let force = qm.normal.map(|k| push * k);
                        if track_normal {
                            for ((node, local), w) in f.corners().iter().zip(local_nodes).zip(qs.weights) {
                                out.forces.push((*node, force.map(|k| w * k)));
                                out.normal.push((*local, w * push, c));
                            }
                        } else {
                            for (node, w) in f.corners().iter().zip(qs.weights) {
                                out.forces.push((*node, force.map(|k| w * k)));
                            }
                        }
                        for (node, w) in m.corners().iter().zip(qm.weights) {
                            out.forces.push((*node, force.map(|k| -w * k)));
                        }
                        out.penetration = out.penetration.max(-gap);
                        out.points += 1;
                        face_total += push;
                    }
                }
            }
        }
    }
    face_total
}

impl Interface {
    /// The contact `name` of the model on the analysed nodes and elements: its surfaces, and the
    /// initial penetrations adjusted in `xyz` (or refused).
    #[allow(clippy::too_many_arguments)]
    fn new(
        model: &Model,
        resolved: &Resolved,
        name: &str,
        contact: &Contact,
        shells: &Shells,
        solids: &Arc<Solids>,
        xyz: &mut [Vec3],
        labels: &[u32],
        elements: &[u32],
    ) -> Result<Interface> {
        if resolved.is_planar() {
            return Err(Error::NotSupported(format!(
                "contact `{name}` on 2D continuum elements (explicit contact acts on 3D solid hex8 and tet4 faces and on shells so far)"
            )));
        }
        let context = |e: Error| match e {
            Error::Invalid(m) => invalid(format!("contact `{name}`: {m}")),
            other => other,
        };
        let node = |l: u32| labels.binary_search(&l).ok();
        let element = |l: u32| elements.binary_search(&l).ok();
        let faces_of = |set: &str| resolved.sets.get(set).map(|s| s.faces.clone()).unwrap_or_default();
        let (surfaces, passes) = match &contact.surfaces {
            ContactSurfaces::Pair { main, secondary } => {
                let main = Surface::new(model, shells, &faces_of(main), xyz, &node, &element).map_err(context)?;
                let secondary = Surface::new(model, shells, &faces_of(secondary), xyz, &node, &element).map_err(context)?;
                (vec![main, secondary], vec![(1, 0), (0, 1)])
            }
            ContactSurfaces::General { surface } => {
                // Both sides of every shell, whichever the surface names.
                let both = |e: u32| [1, 2].map(|face| ElementFace { element: e, face });
                let (sheets, mut faces): (BTreeSet<u32>, Vec<ElementFace>) = match surface {
                    Some(s) => {
                        let (sheets, faces): (Vec<ElementFace>, _) = faces_of(s).into_iter().partition(|f| shells.contains_key(&f.element));
                        (sheets.iter().map(|f| f.element).collect(), faces)
                    }
                    None => (shells.keys().copied().collect(), model.exterior_faces()),
                };
                faces.extend(sheets.into_iter().flat_map(both));
                let skin = Surface::new(model, shells, &faces, xyz, &node, &element).map_err(context)?;
                (vec![Surface { whole: surface.is_none(), ..skin }], vec![(0, 0)])
            }
        };
        let passes = passes
            .into_iter()
            .map(|(secondary, main)| Pass { secondary, main, slip: vec![Slip::default(); surfaces.get(secondary).map_or(0, |s| s.nodes.len())] })
            .collect();
        let mut interface = Interface {
            name: name.to_string(),
            friction: contact.friction,
            scale: contact.penalty_scale,
            surfaces,
            passes,
            adjusted: Vec::new(),
            mass_per_area: None,
            solids: Arc::clone(solids),
            scratch: Scratch::default(),
        };
        interface.adjust(xyz, labels, contact.initial_penetration)?;
        Ok(interface)
    }

    /// Move the nodes that start inside a face onto it, or refuse them.
    fn adjust(&mut self, xyz: &mut [Vec3], labels: &[u32], mode: InitialPenetration) -> Result<()> {
        // The model's extent: the round-off of a coordinate is relative to the larger of it and
        // this (so the test reads the same in any unit of length).
        let extent = xyz.iter().flatten().fold(0.0f64, |m, c| m.max(c.abs()));
        for pass in &self.passes {
            let (Some(nodes), Some(faces)) = (self.surfaces.get(pass.secondary), self.surfaces.get(pass.main)) else { continue };
            let undeformed: Vec<f64> = faces.faces.iter().map(|f| f.depth).collect();
            // A move turns the sides of the shells it touches, so the pass repeats on the new positions until no
            // node moves. Penetration that remains after the last round is refused, not left in the model.
            let mut settled = false;
            for _ in 0..ADJUST_ROUNDS {
                let positions = faces.positions(xyz);
                let grid = grid(&positions, &undeformed);
                let own = nodes.positions(xyz);
                let normals = nodes.node_normals(&own);
                // Each move is decided on the positions before any move of this round.
                let mut moves: Vec<(usize, Vec3, Adjustment)> = Vec::new();
                for (i, &n) in nodes.nodes.iter().enumerate() {
                    let at = xyz.get(n).copied().unwrap_or_default();
                    let node_normal = normals.get(i).copied().unwrap_or_default();
                    // A shell's node touches with its side, not with itself: each shell attached to the node places
                    // its own side (at its own thickness and side), and the deepest penetration is the one moved to.
                    let mut deepest: Option<(f64, Vec3, Adjustment)> = None;
                    for &f in nodes.node_faces.get(i).into_iter().flatten() {
                        let (Some(face_of_node), Some(place)) = (nodes.faces.get(f), own.get(f)) else { continue };
                        // At a crease each shell's side is off along that shell's own normal, as in the contact
                        // itself, not along the node's mean one.
                        let normal = if face_of_node.side.is_some() { area_vector(place.as_slice()) } else { node_normal };
                        let length = norm(normal);
                        let out = face_of_node.outward(face_of_node.rest_thickness());
                        let to_side = if out != 0.0 && length > 0.0 { normal.map(|c| c / length * out) } else { [0.0; 3] };
                        let x = [0, 1, 2].map(|k| at[k] + to_side[k]);
                        let Some((c, q)) = inside(faces, &positions, &grid, n, x, normal) else { continue };
                        let Some(face) = faces.faces.get(c) else { continue };
                        // Coordinates are exact to a few units in the last place: a node a hair behind a
                        // face it was meshed on is touching, not inside.
                        let scale = x.iter().fold(extent, |m, c| m.max(c.abs()));
                        if -q.gap <= ROUND_OFF * scale {
                            continue;
                        }
                        let label = labels.get(n).copied().unwrap_or(0);
                        if mode == InitialPenetration::Refuse {
                            return Err(invalid(format!(
                                "contact `{}`: node {label} starts {:.4e} inside face {} of element {} (move it out, or let the contact adjust it: initial_penetration \"adjust\")",
                                self.name, -q.gap, face.face, face.element
                            )));
                        }
                        let depth = -q.gap;
                        if deepest.as_ref().is_none_or(|d| depth > d.0) {
                            let adjustment = Adjustment { node: label, element: face.element, face: face.face, depth };
                            deepest = Some((depth, sub(q.point, to_side), adjustment));
                        }
                    }
                    if let Some((_, point, adjustment)) = deepest {
                        moves.push((n, point, adjustment));
                    }
                }
                if moves.is_empty() {
                    settled = true;
                    break;
                }
                for (n, point, a) in moves {
                    if let Some(x) = xyz.get_mut(n) {
                        *x = point;
                    }
                    self.adjusted.push(a);
                }
            }
            if !settled {
                return Err(invalid(format!(
                    "contact `{}`: the shell sides still penetrate after {ADJUST_ROUNDS} adjustment rounds (move the shells apart, or give them a common side)",
                    self.name
                )));
            }
        }
        Ok(())
    }

    /// The number of faces.
    pub fn faces(&self) -> usize {
        self.surfaces.iter().map(|s| s.faces.len()).sum()
    }

    /// Bring the surfaces up to date with the elements that eroded in this increment, keeping
    /// the friction state of the nodes that stay.
    fn expose(&mut self, state: &State, xyz: &[Vec3]) {
        if state.eroded.is_empty() {
            return;
        }
        let eroded: Vec<usize> = state.eroded.iter().map(|(i, _)| *i).collect();
        let failed = |i: usize| state.elements.get(i).is_some_and(|e| e.failed.is_some());
        let solids = Arc::clone(&self.solids);
        for (s, surface) in self.surfaces.iter_mut().enumerate() {
            let before: Vec<(usize, u8)> = surface.nodes.iter().copied().zip(surface.keys.iter().copied()).collect();
            if !surface.expose(&eroded, &failed, &solids, xyz) {
                continue;
            }
            for pass in self.passes.iter_mut().filter(|p| p.secondary == s) {
                let old = std::mem::take(&mut pass.slip);
                let kept = |entry: (usize, u8)| before.binary_search(&entry).ok().and_then(|k| old.get(k)).copied().unwrap_or_default();
                pass.slip = surface.nodes.iter().copied().zip(surface.keys.iter().copied()).map(kept).collect();
            }
            // The nodes that leave, light ones of an eroded layer say, no longer bound the penalty: the increment they set
            // goes with them.
            self.mass_per_area = None;
        }
    }

    /// Add the contact forces at displacements `u` into `force` (per degree of freedom), with
    /// `du` the displacement increment that led to `u` over `dt_prev`, the stable increment
    /// `dt` and the lumped masses per degree of freedom `mass`; update the friction state.
    #[allow(clippy::too_many_arguments)]
    pub fn forces(
        &mut self,
        xyz: &[Vec3],
        node_offset: &[usize],
        u: &[f64],
        du: &[f64],
        dt_prev: f64,
        dt: f64,
        mass: &[f64],
        state: &State,
        force: &mut [f64],
    ) -> Evaluation {
        let mut e = Evaluation::default();
        self.expose(state, xyz);
        let node_mass = |n: usize| {
            let off = node_offset.get(n).copied().unwrap_or(0);
            (0..3).map(|k| mass.get(off + k).copied().unwrap_or(0.0)).fold(f64::INFINITY, f64::min)
        };
        let mass_per_area = *self.mass_per_area.get_or_insert_with(|| {
            // A node's area sums over every surface it sits on: both sides of a shell's node can be
            // pressed at once, by the same pair or by two of its surfaces.
            let mut area_of: BTreeMap<usize, f64> = BTreeMap::new();
            for s in &self.surfaces {
                for (n, a) in s.nodes.iter().copied().zip(s.area.iter().copied()) {
                    *area_of.entry(n).or_insert(0.0) += a;
                }
            }
            let mut least = f64::INFINITY;
            for (n, area) in area_of {
                if area > 0.0 {
                    least = least.min(node_mass(n) / area);
                }
            }
            least
        });
        // Every contact runs both ways, at half the penalty each.
        let eps = 0.5 * self.scale * GAMMA * mass_per_area / (dt * dt);
        if !(eps > 0.0 && eps.is_finite()) {
            for pass in &mut self.passes {
                pass.slip.fill(Slip::default());
            }
            return e;
        }
        let alive = |f: &Face| state.elements.get(f.index).is_none_or(|s| s.failed.is_none());
        let thickness = |f: &Face| if f.side.is_some() { state.elements.get(f.index).map_or(f.rest_thickness(), |s| s.thickness) } else { 0.0 };
        let friction = self.friction;
        let track_normal = !friction.is_frictionless();
        let Interface { surfaces, passes, scratch, .. } = self;
        let n_surfaces = surfaces.len();
        if scratch.positions.len() != n_surfaces {
            scratch.positions.resize_with(n_surfaces, Vec::new);
            scratch.volumes.resize_with(n_surfaces, Vec::new);
            scratch.info.resize_with(n_surfaces, Vec::new);
            scratch.boxes.resize_with(n_surfaces, Vec::new);
        }
        // Everything the search needs is rebuilt from the positions every increment: no search
        // state carries from one increment to the next.
        for s_idx in 0..n_surfaces {
            let Some(surface) = surfaces.get(s_idx) else { continue };
            let (Some(pos), Some(vols), Some(info), Some(boxes)) =
                (scratch.positions.get_mut(s_idx), scratch.volumes.get_mut(s_idx), scratch.info.get_mut(s_idx), scratch.boxes.get_mut(s_idx))
            else {
                continue;
            };
            surface.fill_positions(xyz, u, node_offset, &thickness, pos);
            surface.fill_face_info(xyz, u, node_offset, pos, &alive, &thickness, vols, info);
            fill_boxes(pos, info, boxes);
        }
        let grids: Vec<Grid> = fieldcraft_parallel::map(n_surfaces, |s_idx| {
            let boxes = scratch.boxes.get(s_idx).map_or(&[][..], Vec::as_slice);
            Grid::new(boxes, 4 * boxes.len() + 64)
        });
        for pass in passes.iter_mut() {
            let (Some(secondary), Some(main), Some(sx), Some(mx), Some(info), Some(grid)) = (
                surfaces.get(pass.secondary),
                surfaces.get(pass.main),
                scratch.positions.get(pass.secondary),
                scratch.positions.get(pass.main),
                scratch.info.get(pass.main),
                grids.get(pass.main),
            ) else {
                continue;
            };
            let num_blocks = secondary.faces.len().div_ceil(BLOCK);
            if scratch.blocks.len() < num_blocks {
                scratch.blocks.resize_with(num_blocks, BlockScratch::default);
            }
            let blocks = scratch.blocks.get_mut(..num_blocks).unwrap_or_default();
            fieldcraft_parallel::for_each_mut(blocks, |b, block| {
                block.clear();
                let start = b * BLOCK;
                let end = (start + BLOCK).min(secondary.faces.len());
                for i in start..end {
                    let face_total = match (secondary.faces.get(i), secondary.face_local_nodes.get(i), sx.get(i)) {
                        (Some(f), Some(local_nodes), Some(fx)) => {
                            integrate_face(f, local_nodes, fx.as_slice(), alive(f), main, mx, info, grid, eps, track_normal, block)
                        }
                        _ => 0.0,
                    };
                    if let Some(slot) = block.face_totals.get_mut(block.face_count) {
                        *slot = face_total;
                        block.face_count += 1;
                    }
                }
            });
            // Per secondary node: its normal force, and the main face that gave it the most.
            if track_normal {
                scratch.normal.clear();
                scratch.normal.resize(secondary.nodes.len(), 0.0);
                scratch.partner.clear();
                scratch.partner.resize(secondary.nodes.len(), None);
            }
            for block in blocks.iter() {
                for (node, f) in &block.forces {
                    add_force(force, node_offset, *node, f);
                }
                if track_normal {
                    for &(k, share, c) in &block.normal {
                        if let (Some(slot), Some(best)) = (scratch.normal.get_mut(k), scratch.partner.get_mut(k)) {
                            *slot += share;
                            if best.is_none_or(|(_, s)| share > s) {
                                *best = Some((c, share));
                            }
                        }
                    }
                }
                for &total in block.face_totals.get(..block.face_count).unwrap_or_default() {
                    e.normal_force += total;
                }
                e.penetration = e.penetration.max(block.penetration);
                e.active += block.points;
            }
            if !track_normal {
                continue;
            }
            // Friction at the secondary nodes, in node order, against the point under the node
            // of the main face that pressed it most.
            for (k, (&n, slip)) in secondary.nodes.iter().zip(pass.slip.iter_mut()).enumerate() {
                let fn_ = scratch.normal.get(k).copied().unwrap_or(0.0);
                let kt = eps * secondary.area.get(k).copied().unwrap_or(0.0);
                let hit = scratch
                    .partner
                    .get(k)
                    .copied()
                    .flatten()
                    .filter(|_| fn_ > 0.0 && kt > 0.0)
                    .and_then(|(c, _)| mx.get(c).and_then(|x| closest_point(x.as_slice(), position(xyz, u, node_offset, n))).map(|q| (c, q)));
                let Some((c, q)) = hit else {
                    *slip = Slip::default();
                    continue;
                };
                let Some(face) = main.faces.get(c) else { continue };
                let mut rel = shift(du, node_offset, n);
                for (m, w) in face.corners().iter().zip(q.weights) {
                    let d = shift(du, node_offset, *m);
                    for c in 0..3 {
                        rel[c] -= w * d[c];
                    }
                }
                let normal = q.normal;
                let rn = dot(rel, normal);
                let slide = [0, 1, 2].map(|c| rel[c] - rn * normal[c]);
                let old = slip.force;
                let on = dot(old, normal);
                let trial: Vec3 = std::array::from_fn(|c| old[c] - on * normal[c] - kt * slide[c]);
                let size = norm(trial);
                let rate = if dt_prev > 0.0 { norm(slide) / dt_prev } else { 0.0 };
                let limit = friction.coefficient(rate) * fn_;
                let tangential = if size <= limit {
                    trial
                } else {
                    e.dissipation += limit * (size - limit) / kt;
                    trial.map(|c| c * limit / size)
                };
                slip.force = tangential;
                add_force(force, node_offset, n, &tangential);
                for (m, w) in face.corners().iter().zip(q.weights) {
                    add_force(force, node_offset, *m, &tangential.map(|c| -w * c));
                }
            }
        }
        e
    }
}

/// Every contact of the model, built on the analysed nodes and elements (with the initial
/// adjustments made in `xyz`), and no more than `max_faces` faces in all.
pub fn interfaces(
    model: &Model,
    resolved: &Resolved,
    xyz: &mut [Vec3],
    labels: &[u32],
    elements: &[u32],
    max_faces: usize,
) -> Result<Vec<Interface>> {
    let mut out = Vec::with_capacity(model.contacts().len());
    if model.contacts().is_empty() {
        return Ok(out);
    }
    let mut shells = Shells::new();
    for section in model.sections().values() {
        if let SectionKind::Shell { thickness, offset, .. } = section.kind {
            let elements = resolved.sets.get(&section.set).map(|s| s.elements.as_slice()).unwrap_or_default();
            shells.extend(elements.iter().map(|e| (*e, (thickness, offset))));
        }
    }
    let solids = Arc::new(Solids::new(model, resolved, &|l| labels.binary_search(&l).ok(), &|l| elements.binary_search(&l).ok()));
    let mut faces = 0usize;
    for (name, c) in model.contacts() {
        let i = Interface::new(model, resolved, name, c, &shells, &solids, xyz, labels, elements)?;
        faces = faces.saturating_add(i.faces());
        if faces > max_faces {
            return Err(Error::Limit(format!(
                "the contacts hold more than {max_faces} faces (contact `{name}` passes the cap); name smaller surfaces"
            )));
        }
        out.push(i);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::{
        Elastic, ExplicitDynamic, Formulation, InitialVelocity, Integration, Material, Procedure, Section, SectionKind, Set, Step,
    };

    use super::*;
    use crate::{ExplicitResult, Limits, solve_explicit};

    struct TestMesh {
        model: Model,
        next_node: u32,
        next_element: u32,
    }

    impl TestMesh {
        fn new() -> TestMesh {
            TestMesh { model: Model::default(), next_node: 1, next_element: 1 }
        }

        fn add_hex_block(&mut self, origin: Vec3, size: Vec3, n: [usize; 3]) -> Vec<u32> {
            let base = self.next_node;
            let at = |i: usize, j: usize, k: usize| base + (i + (n[0] + 1) * (j + (n[1] + 1) * k)) as u32;
            for k in 0..=n[2] {
                for j in 0..=n[1] {
                    for i in 0..=n[0] {
                        let x = [0, 1, 2].map(|d| origin[d] + size[d] * [i, j, k][d] as f64 / n[d] as f64);
                        self.model.set_node(at(i, j, k), x).unwrap();
                    }
                }
            }
            self.next_node = at(n[0], n[1], n[2]) + 1;
            let mut out = Vec::with_capacity(n[0] * n[1] * n[2]);
            for k in 0..n[2] {
                for j in 0..n[1] {
                    for i in 0..n[0] {
                        let nodes = vec![
                            at(i, j, k),
                            at(i + 1, j, k),
                            at(i + 1, j + 1, k),
                            at(i, j + 1, k),
                            at(i, j, k + 1),
                            at(i + 1, j, k + 1),
                            at(i + 1, j + 1, k + 1),
                            at(i, j + 1, k + 1),
                        ];
                        self.model.set_element(self.next_element, ElementKind::Hex8, nodes).unwrap();
                        out.push(self.next_element);
                        self.next_element += 1;
                    }
                }
            }
            out
        }

        fn add_tet_block(&mut self, origin: Vec3, size: Vec3, n: [usize; 3]) -> Vec<u32> {
            let base = self.next_node;
            let at = |i: usize, j: usize, k: usize| base + (i + (n[0] + 1) * (j + (n[1] + 1) * k)) as u32;
            for k in 0..=n[2] {
                for j in 0..=n[1] {
                    for i in 0..=n[0] {
                        let x = [0, 1, 2].map(|d| origin[d] + size[d] * [i, j, k][d] as f64 / n[d] as f64);
                        self.model.set_node(at(i, j, k), x).unwrap();
                    }
                }
            }
            self.next_node = at(n[0], n[1], n[2]) + 1;
            let mut out = Vec::with_capacity(6 * n[0] * n[1] * n[2]);
            for k in 0..n[2] {
                for j in 0..n[1] {
                    for i in 0..n[0] {
                        for perm in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
                            let mut v = [[0usize; 3]; 4];
                            for s in 0..3 {
                                v[s + 1] = v[s];
                                v[s + 1][perm[s]] = 1;
                            }
                            let e = |a: usize| [0, 1, 2].map(|d| v[a][d] as f64 - v[0][d] as f64);
                            let (a, b, c) = (e(1), e(2), e(3));
                            let vol = dot(a, cross(b, c));
                            if vol < 0.0 {
                                v.swap(1, 2);
                            }
                            let nodes = v.iter().map(|c| at(i + c[0], j + c[1], k + c[2])).collect();
                            self.model.set_element(self.next_element, ElementKind::Tet4, nodes).unwrap();
                            out.push(self.next_element);
                            self.next_element += 1;
                        }
                    }
                }
            }
            out
        }

        fn faces_where(&self, elements: &[u32], f: impl Fn(Vec3) -> bool) -> Vec<ElementFace> {
            let mut out = Vec::new();
            for &e in elements {
                let el = self.model.element(e).unwrap();
                for (i, local) in el.kind.faces().iter().enumerate() {
                    let c = [0, 1, 2].map(|d| local.iter().map(|n| self.model.node(el.nodes[*n]).unwrap().xyz[d]).sum::<f64>() / local.len() as f64);
                    if f(c) {
                        out.push(ElementFace { element: e, face: i as u8 + 1 });
                    }
                }
            }
            out
        }

        fn add_material(&mut self, name: &str, young: f64, poisson: f64, density: f64) {
            let m = Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(density), ..Material::default() };
            self.model.add_material(name, m).unwrap();
        }

        fn add_solid_section(&mut self, name: &str, elements: &[u32], material: &str, integration: Integration) {
            self.model.add_set(name, Set { elements: elements.to_vec(), ..Set::default() }).unwrap();
            let formulation = Formulation { integration, ..Formulation::default() };
            self.model
                .add_section(
                    name,
                    Section { set: name.into(), material: material.into(), kind: SectionKind::Solid {}, formulation, reference_point: None },
                )
                .unwrap();
        }
    }

    fn fnv1a_f64(mut hash: u64, value: f64) -> u64 {
        for byte in value.to_bits().to_le_bytes() {
            hash ^= u64::from(byte);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
        hash
    }

    fn field_checksum(r: &ExplicitResult) -> u64 {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        if let Some(frame) = r.frames.last() {
            for &v in frame.displacement.iter().flatten().chain(frame.velocity.iter().flatten()) {
                h = fnv1a_f64(h, v);
            }
        }
        h
    }

    fn assert_results_bit_identical(a: &ExplicitResult, b: &ExplicitResult, label: &str) {
        assert_eq!(a.increments, b.increments, "{label}: increments");
        assert_eq!(a.time.to_bits(), b.time.to_bits(), "{label}: time");
        let energies = |e: crate::Energies| {
            [
                e.kinetic.to_bits(),
                e.internal.to_bits(),
                e.hourglass.to_bits(),
                e.viscous.to_bits(),
                e.external.to_bits(),
                e.constraint.to_bits(),
                e.contact.to_bits(),
                e.added_kinetic.to_bits(),
                e.friction.to_bits(),
                e.plastic.to_bits(),
                e.eroded.to_bits(),
                e.balance.to_bits(),
            ]
        };
        assert_eq!(energies(a.energy), energies(b.energy), "{label}: energy bits");
        assert_eq!(a.contacts.len(), b.contacts.len(), "{label}: contacts len");
        for (ca, cb) in a.contacts.iter().zip(&b.contacts) {
            assert_eq!(ca.peak_force.to_bits(), cb.peak_force.to_bits(), "{label}: peak_force");
            assert_eq!(ca.peak_time.to_bits(), cb.peak_time.to_bits(), "{label}: peak_time");
            assert_eq!(ca.max_penetration.to_bits(), cb.max_penetration.to_bits(), "{label}: max_penetration");
            assert_eq!(ca.friction.to_bits(), cb.friction.to_bits(), "{label}: friction");
        }
        assert_eq!(a.history.contact_force.len(), b.history.contact_force.len(), "{label}: history len");
        for (ha, hb) in a.history.contact_force.iter().zip(&b.history.contact_force) {
            let bits_a: Vec<u64> = ha.iter().map(|v| v.to_bits()).collect();
            let bits_b: Vec<u64> = hb.iter().map(|v| v.to_bits()).collect();
            assert_eq!(bits_a, bits_b, "{label}: contact_force history bits");
        }
        assert_eq!(a.frames.len(), b.frames.len(), "{label}: frames len");
        for (fa, fb) in a.frames.iter().zip(&b.frames) {
            assert_eq!(fa.time.to_bits(), fb.time.to_bits(), "{label}: frame time");
            let disp_a: Vec<u64> = fa.displacement.iter().flatten().map(|v| v.to_bits()).collect();
            let disp_b: Vec<u64> = fb.displacement.iter().flatten().map(|v| v.to_bits()).collect();
            assert_eq!(disp_a, disp_b, "{label}: displacement bits");
            let vel_a: Vec<u64> = fa.velocity.iter().flatten().map(|v| v.to_bits()).collect();
            let vel_b: Vec<u64> = fb.velocity.iter().flatten().map(|v| v.to_bits()).collect();
            assert_eq!(vel_a, vel_b, "{label}: velocity bits");
        }
    }

    #[test]
    fn clipping_two_triangles_gives_their_overlap() {
        let a = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        let b = [[1.0, -1.0], [1.0, 3.0], [-1.0, 1.0]];
        // b clockwise: reversed it is counter-clockwise.
        let mut b2 = b.to_vec();
        if signed_area(&b2) < 0.0 {
            b2.reverse();
        }
        let o = clip(&a, &b2);
        // The overlap: the part of a with x ≤ 1 and y ≤ x + 2… here the triangle's left half,
        // area 2 − ½ = 1.5.
        assert!((signed_area(&o) - 1.5).abs() < 1e-12, "{o:?} {}", signed_area(&o));
        assert!(clip(&a, &[[5.0, 5.0], [6.0, 5.0], [5.0, 6.0]]).is_empty());
        let same = clip(&a, &a);
        assert!((signed_area(&same) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn clip_handles_collinear_and_degenerate_triangles_without_overflow() {
        // Two triangles sharing an edge and a vertex (collinear boundary).
        let a = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        let shared_edge = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]];
        let o = clip(&a, &shared_edge);
        assert!(o.len() <= MAX_CLIP_POINTS);
        assert!((signed_area(&o) - 0.5).abs() < 1e-12, "{o:?} {}", signed_area(&o));
        // Six-vertex overlap (hexagram: two opposing triangles).
        let up = [[0.0, 2.0], [-2.0, -1.0], [2.0, -1.0]];
        let down = [[0.0, -2.0], [2.0, 1.0], [-2.0, 1.0]];
        let star = clip(&up, &down);
        assert_eq!(star.len(), 6);
        assert!(signed_area(&star) > 0.0);
        // Clockwise winding reversed by counter_clockwise.
        let cw = [[0.0, 0.0], [0.0, 2.0], [2.0, 0.0]];
        let ccw = counter_clockwise(&[0, 1, 2], &cw);
        assert!(signed_area(ccw.as_slice()) > 0.0);
    }

    #[test]
    fn contact_forces_bit_identical_across_threads_tri3_and_quad4() {
        // Case 1: Mixed quad4 (hex8) and tri3 (tet4) general contact with Coulomb friction,
        // spanning > 2 * BLOCK faces so parallel blocks and owner deduplication are exercised.
        let mut mixed = TestMesh::new();
        let hex_block = mixed.add_hex_block([0.0, 0.0, 0.0], [1.0, 1.0, 0.5], [4, 4, 2]);
        let tet_block = mixed.add_tet_block([0.0, 0.0, 0.5], [1.0, 1.0, 0.5], [3, 3, 2]);
        mixed.add_material("Mat", 1.0e4, 0.3, 1.0);
        mixed.add_solid_section("hex", &hex_block, "Mat", Integration::Reduced);
        mixed.add_solid_section("tet", &tet_block, "Mat", Integration::Full);
        mixed
            .model
            .add_contact("general", Contact { friction: Friction::coulomb(0.2), ..Contact::new(ContactSurfaces::General { surface: None }) })
            .unwrap();
        let mut step = ExplicitDynamic::new(0.025);
        step.initial_velocities =
            vec![InitialVelocity { set: "hex".into(), velocity: [0.3, 0.1, 0.5] }, InitialVelocity { set: "tet".into(), velocity: [0.0, 0.0, -0.5] }];
        step.history_interval = Some(0.0025);
        step.output_interval = Some(0.025);
        mixed.model.add_step(Step::new("Impact", Procedure::ExplicitDynamic(step)), None).unwrap();

        let one = fieldcraft_parallel::with_threads(1, || solve_explicit(&mixed.model, Some("Impact"), &Limits::default()).unwrap());
        let two = fieldcraft_parallel::with_threads(2, || solve_explicit(&mixed.model, Some("Impact"), &Limits::default()).unwrap());
        let four = fieldcraft_parallel::with_threads(4, || solve_explicit(&mixed.model, Some("Impact"), &Limits::default()).unwrap());
        assert!(one.completed, "{:?}", one.warnings);
        assert!(one.increments > 0);
        assert!(one.contacts[0].peak_force > 0.0, "expected active tri3/quad4 contact");
        assert!(one.energy.friction > 0.0, "expected active friction dissipation");
        assert!(one.energy.contact != 0.0, "expected non-zero contact energy");
        assert_results_bit_identical(&one, &two, "mixed tri3+quad4 1 vs 2 threads");
        assert_results_bit_identical(&one, &four, "mixed tri3+quad4 1 vs 4 threads");

        // Case 2: Frictionless pair contact (quad4 vs quad4, > BLOCK faces per surface) covering
        // the frictionless fast path and non-deduplicated owner path.
        let mut pair = TestMesh::new();
        let lower = pair.add_hex_block([0.0, 0.0, 0.0], [1.0, 1.0, 0.2], [9, 9, 1]);
        let upper = pair.add_hex_block([0.0, 0.0, 0.2], [1.0, 1.0, 0.2], [9, 9, 1]);
        pair.add_material("Mat", 1.0e4, 0.3, 1.0);
        pair.add_solid_section("lower", &lower, "Mat", Integration::Reduced);
        pair.add_solid_section("upper", &upper, "Mat", Integration::Reduced);
        let lower_top = pair.faces_where(&lower, |c| (c[2] - 0.2).abs() < 1e-9);
        let upper_bot = pair.faces_where(&upper, |c| (c[2] - 0.2).abs() < 1e-9);
        pair.model.add_set("lower_top", Set { faces: lower_top, ..Set::default() }).unwrap();
        pair.model.add_set("upper_bot", Set { faces: upper_bot, ..Set::default() }).unwrap();
        pair.model.add_contact("pair", Contact::new(ContactSurfaces::Pair { main: "lower_top".into(), secondary: "upper_bot".into() })).unwrap();
        let mut step = ExplicitDynamic::new(0.015);
        step.initial_velocities = vec![
            InitialVelocity { set: "lower".into(), velocity: [0.0, 0.0, 0.5] },
            InitialVelocity { set: "upper".into(), velocity: [0.0, 0.0, -0.5] },
        ];
        step.history_interval = Some(0.003);
        step.output_interval = Some(0.015);
        pair.model.add_step(Step::new("Pair", Procedure::ExplicitDynamic(step)), None).unwrap();

        let p1 = fieldcraft_parallel::with_threads(1, || solve_explicit(&pair.model, Some("Pair"), &Limits::default()).unwrap());
        let p4 = fieldcraft_parallel::with_threads(4, || solve_explicit(&pair.model, Some("Pair"), &Limits::default()).unwrap());
        assert!(p1.completed, "{:?}", p1.warnings);
        assert!(p1.contacts[0].peak_force > 0.0);
        assert_eq!(p1.energy.friction, 0.0);
        assert_results_bit_identical(&p1, &p4, "frictionless quad4 pair 1 vs 4 threads");
    }

    #[test]
    #[ignore = "benchmark: run explicitly with -- --ignored --nocapture"]
    fn bench_explicit_contact_forces_scaling() {
        let mut mesh = TestMesh::new();
        let lower = mesh.add_hex_block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [12, 12, 12]);
        let upper = mesh.add_hex_block([0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [12, 12, 12]);
        mesh.add_material("Mat", 1.0e4, 0.3, 1.0);
        mesh.add_solid_section("lower", &lower, "Mat", Integration::Reduced);
        mesh.add_solid_section("upper", &upper, "Mat", Integration::Reduced);
        mesh.model
            .add_contact("general", Contact { friction: Friction::coulomb(0.2), ..Contact::new(ContactSurfaces::General { surface: None }) })
            .unwrap();
        let mut step = ExplicitDynamic::new(0.05);
        step.initial_velocities = vec![
            InitialVelocity { set: "lower".into(), velocity: [0.2, 0.0, 1.0] },
            InitialVelocity { set: "upper".into(), velocity: [0.0, 0.0, -1.0] },
        ];
        step.history_interval = Some(0.005);
        step.output_interval = Some(0.05);
        mesh.model.add_step(Step::new("Impact", Procedure::ExplicitDynamic(step)), None).unwrap();

        let t0 = std::time::Instant::now();
        let r = solve_explicit(&mesh.model, Some("Impact"), &Limits::default()).unwrap();
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1_000.0;
        assert!(r.completed, "{:?}", r.warnings);
        assert_eq!(r.elements.len(), 3456);
        assert!((50..=120).contains(&r.increments), "increments={}", r.increments);
        let summary = &r.contacts[0];
        assert!(summary.peak_force > 0.0);
        let disp_checksum = field_checksum(&r);
        println!(
            "bench_explicit_contact_forces_scaling: threads={} elements={} increments={} elapsed_ms={:.3} peak_force={:.12e} (0x{:016x}) contact_energy={:.12e} (0x{:016x}) friction_energy={:.12e} (0x{:016x}) kinetic={:.12e} (0x{:016x}) internal={:.12e} (0x{:016x}) disp_checksum=0x{:016x}",
            fieldcraft_parallel::current_threads(),
            r.elements.len(),
            r.increments,
            elapsed_ms,
            summary.peak_force,
            summary.peak_force.to_bits(),
            r.energy.contact,
            r.energy.contact.to_bits(),
            r.energy.friction,
            r.energy.friction.to_bits(),
            r.energy.kinetic,
            r.energy.kinetic.to_bits(),
            r.energy.internal,
            r.energy.internal.to_bits(),
            disp_checksum,
        );
    }
}
