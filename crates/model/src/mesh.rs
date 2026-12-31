//! Nodes and elements.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::{Error, MAX_COORD, MAX_ELEMENTS, MAX_LABEL, MAX_NODES, Model, Result};

/// A node: a point in model space.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Node {
    pub xyz: [f64; 3],
}

/// Element topology. Node order is corners first, then mid-side nodes, with positive volume for
/// a right-handed ordering:
/// - rod3, beam3: the two ends, then the middle node;
/// - tet10: mid-side nodes 5–10 on edges 1-2, 2-3, 3-1, 1-4, 2-4, 3-4;
/// - wedge6: triangle 1-2-3, then 4-5-6 on the side its right-hand normal points to;
/// - pyramid5: base 1-2-3-4, then the apex 5 on the side its right-hand normal points to;
/// - hex8/hex20: face 1-2-3-4, then 5-6-7-8 above it; hex20's mid-side nodes 9–12 lie on the
///   edges of 1-2-3-4, 13–16 on those of 5-6-7-8, and 17–20 on edges 1-5, 2-6, 3-7, 4-8.
///
/// This is the VTK order, and Abaqus's for every kind but the three-node lines (Abaqus lists
/// end, middle, end); a VTK wedge too has its base 0-1-2 normal pointing to 3-4-5 (its
/// parametric coordinates put 0-1-2 at ζ = 0 counter-clockwise seen from ζ = 1). Formats that
/// order nodes differently, such as Abaqus's three-node lines and Nastran's CHEXA with 20 nodes
/// (vertical edges before the top face's edges), are reordered by their deck readers and
/// writers; the model never stores another order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElementKind {
    /// Two-node axial member (truss).
    Rod2,
    /// Three-node axial member (quadratic truss, straight or curved).
    Rod3,
    /// Two-node line element whose nodes rotate: a beam, or the meridian of an axisymmetric shell.
    Beam2,
    /// Three-node triangle (shell or membrane).
    Tri3,
    /// Six-node triangle.
    Tri6,
    /// Four-node quadrilateral.
    Quad4,
    /// Eight-node quadrilateral.
    Quad8,
    /// Four-node tetrahedron.
    Tet4,
    /// Ten-node tetrahedron.
    Tet10,
    /// Six-node wedge (pentahedron).
    Wedge6,
    /// Five-node pyramid: a quadrilateral base and an apex; the transition between a hexahedron's
    /// face and tetrahedra.
    Pyramid5,
    /// Eight-node hexahedron.
    Hex8,
    /// Twenty-node hexahedron.
    Hex20,
    /// Three-node (quadratic) beam, straight or curved.
    Beam3,
    /// Thirteen-node quadratic pyramid. Last, so the variants before it keep their indices in
    /// encodings that store them (`results.bin`).
    Pyramid13,
}

impl ElementKind {
    pub const ALL: [ElementKind; 15] = [
        ElementKind::Rod2,
        ElementKind::Rod3,
        ElementKind::Beam2,
        ElementKind::Beam3,
        ElementKind::Tri3,
        ElementKind::Tri6,
        ElementKind::Quad4,
        ElementKind::Quad8,
        ElementKind::Tet4,
        ElementKind::Tet10,
        ElementKind::Wedge6,
        ElementKind::Pyramid5,
        ElementKind::Hex8,
        ElementKind::Hex20,
        ElementKind::Pyramid13,
    ];

    pub fn node_count(self) -> usize {
        match self {
            ElementKind::Rod2 | ElementKind::Beam2 => 2,
            ElementKind::Rod3 | ElementKind::Beam3 | ElementKind::Tri3 => 3,
            ElementKind::Quad4 | ElementKind::Tet4 => 4,
            ElementKind::Pyramid5 => 5,
            ElementKind::Tri6 | ElementKind::Wedge6 => 6,
            ElementKind::Quad8 | ElementKind::Hex8 => 8,
            ElementKind::Tet10 => 10,
            ElementKind::Pyramid13 => 13,
            ElementKind::Hex20 => 20,
        }
    }

    /// Corner nodes: the first ones in the node list (the rest are mid-side nodes).
    pub fn corner_count(self) -> usize {
        match self {
            ElementKind::Rod2 | ElementKind::Rod3 | ElementKind::Beam2 | ElementKind::Beam3 => 2,
            ElementKind::Tri3 | ElementKind::Tri6 => 3,
            ElementKind::Quad4 | ElementKind::Quad8 | ElementKind::Tet4 | ElementKind::Tet10 => 4,
            ElementKind::Pyramid5 | ElementKind::Pyramid13 => 5,
            ElementKind::Wedge6 => 6,
            ElementKind::Hex8 | ElementKind::Hex20 => 8,
        }
    }

    /// Whether the element is a beam (it carries bending and can have its own orientation).
    pub fn is_beam(self) -> bool {
        matches!(self, ElementKind::Beam2 | ElementKind::Beam3)
    }

    /// Whether the element has mid-side nodes.
    pub fn is_quadratic(self) -> bool {
        self.node_count() > self.corner_count()
    }

    /// Topological dimension: 1 for line elements, 2 for shells, 3 for solids.
    pub fn dimension(self) -> u8 {
        match self {
            ElementKind::Rod2 | ElementKind::Rod3 | ElementKind::Beam2 | ElementKind::Beam3 => 1,
            ElementKind::Tri3 | ElementKind::Tri6 | ElementKind::Quad4 | ElementKind::Quad8 => 2,
            ElementKind::Tet4
            | ElementKind::Tet10
            | ElementKind::Wedge6
            | ElementKind::Pyramid5
            | ElementKind::Pyramid13
            | ElementKind::Hex8
            | ElementKind::Hex20 => 3,
        }
    }

    /// The name used in commands and `.fieldcraft` files (`hex8`, `tet10`, …).
    pub fn name(self) -> &'static str {
        match self {
            ElementKind::Rod2 => "rod2",
            ElementKind::Rod3 => "rod3",
            ElementKind::Beam2 => "beam2",
            ElementKind::Beam3 => "beam3",
            ElementKind::Tri3 => "tri3",
            ElementKind::Tri6 => "tri6",
            ElementKind::Quad4 => "quad4",
            ElementKind::Quad8 => "quad8",
            ElementKind::Tet4 => "tet4",
            ElementKind::Tet10 => "tet10",
            ElementKind::Wedge6 => "wedge6",
            ElementKind::Pyramid5 => "pyramid5",
            ElementKind::Pyramid13 => "pyramid13",
            ElementKind::Hex8 => "hex8",
            ElementKind::Hex20 => "hex20",
        }
    }

    pub fn from_name(name: &str) -> Option<ElementKind> {
        ElementKind::ALL.into_iter().find(|k| k.name() == name)
    }

    /// The faces, numbered from 1 in this order, as positions in the element's node list: the
    /// corners, then (quadratic kinds) the mid-side nodes in the same cyclic order.
    ///
    /// - Solids: each face's corners run counter-clockwise seen from outside, so the right-hand
    ///   normal points out of the element. Hexahedra: 1 is the face of nodes 1-2-3-4, 2 the face
    ///   of 5-6-7-8, then the four sides along edges 1-2, 2-3, 3-4 and 4-1. Tetrahedra: 1 is
    ///   1-2-3, then the faces opposite node 3, node 1 and node 2. Wedges: the two triangles, then
    ///   the sides along edges 1-2, 2-3 and 3-1. Pyramids: 1 is the base 1-2-3-4, then the
    ///   triangles on edges 1-2, 2-3, 3-4 and 4-1 with the apex 5.
    /// - Shells: face 1 is the side the element's right-hand normal points to, face 2 the other.
    /// - Line elements have none.
    pub fn faces(self) -> &'static [&'static [usize]] {
        match self {
            ElementKind::Rod2 | ElementKind::Rod3 | ElementKind::Beam2 | ElementKind::Beam3 => &[],
            ElementKind::Tri3 => &[&[0, 1, 2], &[0, 2, 1]],
            ElementKind::Tri6 => &[&[0, 1, 2, 3, 4, 5], &[0, 2, 1, 5, 4, 3]],
            ElementKind::Quad4 => &[&[0, 1, 2, 3], &[0, 3, 2, 1]],
            ElementKind::Quad8 => &[&[0, 1, 2, 3, 4, 5, 6, 7], &[0, 3, 2, 1, 7, 6, 5, 4]],
            ElementKind::Tet4 => &[&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[0, 3, 2]],
            ElementKind::Tet10 => &[&[0, 2, 1, 6, 5, 4], &[0, 1, 3, 4, 8, 7], &[1, 2, 3, 5, 9, 8], &[0, 3, 2, 7, 9, 6]],
            ElementKind::Wedge6 => &[&[0, 2, 1], &[3, 4, 5], &[0, 1, 4, 3], &[1, 2, 5, 4], &[2, 0, 3, 5]],
            ElementKind::Pyramid5 => &[&[0, 3, 2, 1], &[0, 1, 4], &[1, 2, 4], &[2, 3, 4], &[3, 0, 4]],
            ElementKind::Pyramid13 => {
                &[&[0, 3, 2, 1, 8, 7, 6, 5], &[0, 1, 4, 5, 10, 9], &[1, 2, 4, 6, 11, 10], &[2, 3, 4, 7, 12, 11], &[3, 0, 4, 8, 9, 12]]
            }
            ElementKind::Hex8 => &[&[0, 3, 2, 1], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]],
            ElementKind::Hex20 => &[
                &[0, 3, 2, 1, 11, 10, 9, 8],
                &[4, 5, 6, 7, 12, 13, 14, 15],
                &[0, 1, 5, 4, 8, 17, 12, 16],
                &[1, 2, 6, 5, 9, 18, 13, 17],
                &[2, 3, 7, 6, 10, 19, 14, 18],
                &[3, 0, 4, 7, 11, 16, 15, 19],
            ],
        }
    }

    /// The edges, numbered from 1 in this order, as positions in the element's node list: the two
    /// corners, then the mid-side node for quadratic kinds. The order follows the mid-side nodes
    /// (see [`ElementKind`]); linear kinds use the same order.
    pub fn edges(self) -> &'static [&'static [usize]] {
        match self {
            ElementKind::Rod2 | ElementKind::Beam2 => &[&[0, 1]],
            ElementKind::Rod3 | ElementKind::Beam3 => &[&[0, 1, 2]],
            ElementKind::Tri3 => &[&[0, 1], &[1, 2], &[2, 0]],
            ElementKind::Tri6 => &[&[0, 1, 3], &[1, 2, 4], &[2, 0, 5]],
            ElementKind::Quad4 => &[&[0, 1], &[1, 2], &[2, 3], &[3, 0]],
            ElementKind::Quad8 => &[&[0, 1, 4], &[1, 2, 5], &[2, 3, 6], &[3, 0, 7]],
            ElementKind::Tet4 => &[&[0, 1], &[1, 2], &[2, 0], &[0, 3], &[1, 3], &[2, 3]],
            ElementKind::Tet10 => &[&[0, 1, 4], &[1, 2, 5], &[2, 0, 6], &[0, 3, 7], &[1, 3, 8], &[2, 3, 9]],
            ElementKind::Wedge6 => &[&[0, 1], &[1, 2], &[2, 0], &[3, 4], &[4, 5], &[5, 3], &[0, 3], &[1, 4], &[2, 5]],
            ElementKind::Pyramid5 => &[&[0, 1], &[1, 2], &[2, 3], &[3, 0], &[0, 4], &[1, 4], &[2, 4], &[3, 4]],
            ElementKind::Pyramid13 => &[&[0, 1, 5], &[1, 2, 6], &[2, 3, 7], &[3, 0, 8], &[0, 4, 9], &[1, 4, 10], &[2, 4, 11], &[3, 4, 12]],
            ElementKind::Hex8 => &[&[0, 1], &[1, 2], &[2, 3], &[3, 0], &[4, 5], &[5, 6], &[6, 7], &[7, 4], &[0, 4], &[1, 5], &[2, 6], &[3, 7]],
            ElementKind::Hex20 => &[
                &[0, 1, 8],
                &[1, 2, 9],
                &[2, 3, 10],
                &[3, 0, 11],
                &[4, 5, 12],
                &[5, 6, 13],
                &[6, 7, 14],
                &[7, 4, 15],
                &[0, 4, 16],
                &[1, 5, 17],
                &[2, 6, 18],
                &[3, 7, 19],
            ],
        }
    }
}

impl ElementKind {
    /// The node order that reverses a shell's normal, as positions in its node list: the first
    /// corner kept, the others in the reverse cyclic order, and each mid-side node following its
    /// edge (the order of the shell's face 2). The flipped element's face 1 is the old face 2
    /// ([`ElementKind::flipped_face`]) and its edge k the old edge n + 1 − k for n corners
    /// ([`ElementKind::flipped_edge`]). `None` for line and solid elements, which have no normal
    /// to flip.
    pub fn flipped(self) -> Option<&'static [usize]> {
        match self {
            ElementKind::Tri3 => Some(&[0, 2, 1]),
            ElementKind::Tri6 => Some(&[0, 2, 1, 5, 4, 3]),
            ElementKind::Quad4 => Some(&[0, 3, 2, 1]),
            ElementKind::Quad8 => Some(&[0, 3, 2, 1, 7, 6, 5, 4]),
            _ => None,
        }
    }

    /// The number a shell's face `face` takes once the shell is flipped: 1 and 2 swap (the same
    /// physical side). A number the shell does not have keeps its value.
    pub fn flipped_face(self, face: u8) -> u8 {
        match (self.dimension(), face) {
            (2, 1) => 2,
            (2, 2) => 1,
            _ => face,
        }
    }

    /// The number a shell's edge `edge` takes once the shell is flipped: n + 1 − k for n corners
    /// (the same nodes, run the other way). A number the shell does not have keeps its value.
    pub fn flipped_edge(self, edge: u8) -> u8 {
        let n = u8::try_from(self.corner_count()).unwrap_or(0);
        if self.dimension() == 2 && (1..=n).contains(&edge) { n + 1 - edge } else { edge }
    }
}

/// One face of an element, a member of a surface: the element's label and its face number
/// (1-based, [`ElementKind::faces`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ElementFace {
    pub element: u32,
    pub face: u8,
}

/// One edge of an element: the element's label and its edge number (1-based,
/// [`ElementKind::edges`]). In a 2D model (plane stress, plane strain, axisymmetric) the edges on
/// the boundary are what pressures and tractions act on, as faces are for solids (and the one edge
/// of an axisymmetric shell's line element).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ElementEdge {
    pub element: u32,
    pub edge: u8,
}

/// An element: a topology and its node labels.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Element {
    pub kind: ElementKind,
    pub nodes: Vec<u32>,
    /// A beam's own orientation vector (global frame), in place of its section's; only beams
    /// carry one ([`Model::set_beam_orientation`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beam_orientation: Option<[f64; 3]>,
}

/// Check that every coordinate is a finite number within ±[`MAX_COORD`] (the rule for nodes,
/// shared by everything that takes coordinates from outside).
pub fn check_coordinates(xyz: &[f64]) -> Result<()> {
    match xyz.iter().find(|c| !(c.abs() <= MAX_COORD)) {
        Some(c) => Err(Error::Invalid(format!("coordinate {c} is not a finite number within ±{MAX_COORD}"))),
        None => Ok(()),
    }
}

/// The smallest normalized Jacobian ([`normalized_jacobian`]) of an admissible solid element.
///
/// This is FieldCraft's one definition of an inverted or degenerate element. The solvers
/// (implicit and explicit) refuse an element whose Jacobian at one of their integration points is
/// not admissible ([`admissible_jacobian`]); the meshers' validity gate proves the same bound on
/// the whole element (`fieldcraft_mesh::quality`), so a mesh that passes the gate always passes
/// the solvers. A linear tetrahedron has one constant Jacobian ([`tet4_jacobian`]), which the gate
/// and the solvers compute from the same coordinate differences, so they agree on it bit for bit.
pub const MIN_NORMALIZED_JACOBIAN: f64 = 1e-12; // unit-factors: a normalized Jacobian

/// The normalized Jacobian `det J / (|J₁| |J₂| |J₃|)` of a Jacobian matrix with rows
/// `J_a = ∂x/∂ξ_a`: the signed volume of the parallelepiped its rows span over that of a box with
/// the same edge lengths. It lies in `[-1, 1]` (Hadamard's inequality), does not depend on the
/// scale of each reference direction, is 1 for orthogonal rows and 0 for a flat element. A zero
/// row, or a matrix that is not finite, gives 0.
pub fn normalized_jacobian(j: &[[f64; 3]; 3]) -> f64 {
    let [a, b, c] = j;
    let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
    let norms: f64 = j.iter().map(|r| (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt()).product();
    let q = det / norms;
    if q.is_finite() { q.clamp(-1.0, 1.0) } else { 0.0 }
}

/// Whether a Jacobian matrix belongs to an admissible (not inverted, not degenerate) element:
/// its normalized Jacobian exceeds [`MIN_NORMALIZED_JACOBIAN`].
pub fn admissible_jacobian(j: &[[f64; 3]; 3]) -> bool {
    normalized_jacobian(j) > MIN_NORMALIZED_JACOBIAN
}

/// The Jacobian matrix of a linear tetrahedron with corners `xyz` in tet4 order: its edges from
/// the first corner (`∂x/∂ξ_a` of the linear map), the form the solvers and the gate share.
pub fn tet4_jacobian(xyz: &[[f64; 3]; 4]) -> [[f64; 3]; 3] {
    let [o, a, b, c] = xyz;
    let e = |p: &[f64; 3]| [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
    [e(a), e(b), e(c)]
}

pub(crate) fn check_label(what: &str, label: u32) -> Result<()> {
    if label == 0 || label > MAX_LABEL {
        return Err(Error::Invalid(format!("{what} label {label} is outside 1..={MAX_LABEL}")));
    }
    Ok(())
}

impl Model {
    pub fn nodes(&self) -> &BTreeMap<u32, Node> {
        &self.nodes
    }

    pub fn elements(&self) -> &BTreeMap<u32, Element> {
        &self.elements
    }

    pub fn node(&self, label: u32) -> Option<&Node> {
        self.nodes.get(&label)
    }

    pub fn element(&self, label: u32) -> Option<&Element> {
        self.elements.get(&label)
    }

    /// Add a node, or move an existing one (decks redefine nodes the same way).
    pub fn set_node(&mut self, label: u32, xyz: [f64; 3]) -> Result<()> {
        check_label("node", label)?;
        check_coordinates(&xyz).map_err(|e| match e {
            Error::Invalid(m) => Error::Invalid(format!("node {label}: {m}")),
            e => e,
        })?;
        if !self.nodes.contains_key(&label) && self.nodes.len() >= MAX_NODES {
            return Err(Error::Limit(format!("a model holds at most {MAX_NODES} nodes")));
        }
        self.nodes.insert(label, Node { xyz });
        Ok(())
    }

    /// Add an element, or replace an existing one. Its nodes must exist and be distinct.
    pub fn set_element(&mut self, label: u32, kind: ElementKind, nodes: Vec<u32>) -> Result<()> {
        check_label("element", label)?;
        if nodes.len() != kind.node_count() {
            return Err(Error::Invalid(format!("element {label}: {} needs {} nodes, got {}", kind.name(), kind.node_count(), nodes.len())));
        }
        for (i, n) in nodes.iter().enumerate() {
            if !self.nodes.contains_key(n) {
                return Err(Error::NotFound(format!("element {label}: node {n}")));
            }
            if nodes.get(..i).is_some_and(|before| before.contains(n)) {
                return Err(Error::Invalid(format!("element {label}: node {n} appears twice")));
            }
        }
        if !self.elements.contains_key(&label) && self.elements.len() >= MAX_ELEMENTS {
            return Err(Error::Limit(format!("a model holds at most {MAX_ELEMENTS} elements")));
        }
        // A replaced element's face and edge numbers no longer mean what its tags recorded.
        self.classification.forget_element(label);
        // A beam replaced by a beam keeps its orientation; any other kind has none.
        let beam_orientation = self.elements.get(&label).and_then(|e| e.beam_orientation).filter(|_| kind.is_beam());
        self.elements.insert(label, Element { kind, nodes, beam_orientation });
        Ok(())
    }

    /// The highest node label the model has or a set lists (0 with none): new labels go above it,
    /// so a node that was removed does not come back elsewhere in a set that still lists it.
    pub fn last_node_label(&self) -> u32 {
        let listed = self.sets.values().flat_map(|s| &s.nodes).max();
        self.nodes.keys().next_back().max(listed).copied().unwrap_or(0)
    }

    /// The highest element label the model has or a set lists, as [`Model::last_node_label`].
    pub fn last_element_label(&self) -> u32 {
        let listed = self
            .sets
            .values()
            .flat_map(|s| s.elements.iter().copied().chain(s.faces.iter().map(|f| f.element)).chain(s.edges.iter().map(|e| e.element)));
        listed.max().max(self.elements.keys().next_back().copied()).unwrap_or(0)
    }

    /// Remove a node that no element uses.
    pub fn remove_node(&mut self, label: u32) -> Result<()> {
        if let Some((e, _)) = self.elements.iter().find(|(_, e)| e.nodes.contains(&label)) {
            return Err(Error::Invalid(format!("node {label} is used by element {e}")));
        }
        self.nodes.remove(&label).ok_or_else(|| Error::NotFound(format!("node {label}")))?;
        self.classification.forget_node(label);
        Ok(())
    }

    /// Remove those of `labels` that no element uses, with their classification, checking the
    /// elements once for all of them (where [`Model::remove_node`] checks them per node).
    /// Labels that are used or are not nodes are left alone. Returns how many were removed.
    pub fn remove_unused_nodes(&mut self, labels: &[u32]) -> usize {
        let used: std::collections::BTreeSet<u32> = self.elements.values().flat_map(|e| e.nodes.iter().copied()).collect();
        let mut removed = 0;
        for &label in labels {
            if !used.contains(&label) && self.nodes.remove(&label).is_some() {
                self.classification.forget_node(label);
                removed += 1;
            }
        }
        removed
    }

    pub fn remove_element(&mut self, label: u32) -> Result<()> {
        self.elements.remove(&label).ok_or_else(|| Error::NotFound(format!("element {label}")))?;
        self.classification.forget_element(label);
        Ok(())
    }

    /// Replace the two-node line element `label` by elements of its kind joining consecutive
    /// nodes of `chain`, which runs from its first node to its second. Each takes its set
    /// memberships and geometry tags. Their labels follow the largest in the model, so `label`
    /// is not reused. Returns them in chain order; refused, with nothing changed, otherwise.
    pub fn split_element(&mut self, label: u32, chain: &[u32]) -> Result<Vec<u32>> {
        let element = self.elements.get(&label).ok_or_else(|| Error::NotFound(format!("element {label}")))?;
        let (kind, beam_orientation) = (element.kind, element.beam_orientation);
        let (Some(&[a, b]), 2) = (element.nodes.first_chunk::<2>(), element.nodes.len()) else {
            return Err(Error::Invalid(format!("element {label}: only a two-node element can be split")));
        };
        if chain.first() != Some(&a) || chain.last() != Some(&b) {
            return Err(Error::Invalid(format!("element {label}: the chain must run from node {a} to node {b}")));
        }
        if let Some(n) = chain.iter().find(|&n| !self.nodes.contains_key(n)) {
            return Err(Error::NotFound(format!("element {label}: node {n}")));
        }
        if chain.windows(2).any(|w| w.first() == w.last()) {
            return Err(Error::Invalid(format!("element {label}: the chain repeats a node")));
        }
        let pieces = chain.len() - 1;
        if pieces > MAX_ELEMENTS.saturating_sub(self.elements.len() - 1) {
            return Err(Error::Limit(format!("a model holds at most {MAX_ELEMENTS} elements")));
        }
        let largest = self.elements.keys().next_back().copied().unwrap_or(label);
        let last = u32::try_from(pieces).ok().and_then(|n| largest.checked_add(n)).ok_or_else(|| Error::Limit("element labels exhausted".into()))?;
        check_label("element", last)?;
        let labels: Vec<u32> = (largest + 1..=last).collect();
        for (&piece, ends) in labels.iter().zip(chain.windows(2)) {
            // The pieces run the same way: a beam's own orientation holds for each.
            self.elements.insert(piece, Element { kind, nodes: ends.to_vec(), beam_orientation });
        }
        self.elements.remove(&label);
        self.classification.split_element(label, &labels);
        for set in self.sets.values_mut() {
            if set.elements.contains(&label) {
                set.elements.retain(|&e| e != label);
                set.elements.extend_from_slice(&labels);
                set.elements.sort_unstable();
                set.elements.dedup();
            }
            // The pieces run the same way, so an edge number means the same on each.
            let edges: Vec<u8> = set.edges.iter().filter(|e| e.element == label).map(|e| e.edge).collect();
            if !edges.is_empty() {
                set.edges.retain(|e| e.element != label);
                set.edges.extend(labels.iter().flat_map(|&element| edges.iter().map(move |&edge| ElementEdge { element, edge })));
                set.edges.sort_unstable();
                set.edges.dedup();
            }
        }
        Ok(labels)
    }

    /// Merge nodes: each node `from` in `map` is replaced by the node `map[from]` (its survivor)
    /// in every element and in the node lists of sets, then removed. The survivor keeps its
    /// coordinates; it takes the merged node's geometry vertex tag when it has none. Survivors
    /// must exist and not be merged themselves. Refused, with nothing changed, when an element
    /// would hold one node twice (the merge would collapse it).
    pub fn merge_nodes(&mut self, map: &BTreeMap<u32, u32>) -> Result<()> {
        for (&from, &to) in map {
            if from == to {
                return Err(Error::Invalid(format!("node {from} cannot be merged into itself")));
            }
            if !self.nodes.contains_key(&from) {
                return Err(Error::NotFound(format!("node {from}")));
            }
            if !self.nodes.contains_key(&to) || map.contains_key(&to) {
                return Err(Error::Invalid(format!("node {to}, the survivor of node {from}, must be a node that is not merged")));
            }
        }
        let target = |n: u32| map.get(&n).copied().unwrap_or(n);
        let mut renamed: Vec<(u32, Vec<u32>)> = Vec::new();
        for (&label, e) in &self.elements {
            if !e.nodes.iter().any(|n| map.contains_key(n)) {
                continue;
            }
            let nodes: Vec<u32> = e.nodes.iter().map(|&n| target(n)).collect();
            if let Some(n) = nodes.iter().enumerate().find_map(|(i, n)| nodes.get(..i).filter(|b| b.contains(n)).map(|_| n)) {
                return Err(Error::Invalid(format!("merging would collapse element {label}: node {n} would appear twice")));
            }
            renamed.push((label, nodes));
        }
        // A merged node's carried force goes to its survivor; a sum that overflows is refused before anything changes.
        let mut carried: Vec<(String, crate::Load)> = Vec::new();
        for (name, load) in &self.loads {
            if let crate::Load::NodalForces { values, .. } = load
                && values.keys().any(|n| map.contains_key(n))
            {
                let mut load = load.clone();
                if let crate::Load::NodalForces { values, places, .. } = &mut load {
                    for (&from, &to) in map {
                        let Some(f) = values.remove(&from) else { continue };
                        // Forces carried before the node moved stay ones the check refuses, whatever the survivor's are.
                        let stale = places.remove(&from).filter(|at| self.nodes.get(&from).is_some_and(|n| crate::check::moved(n.xyz, *at)));
                        let sum = values.entry(to).or_insert([0.0; 3]);
                        *sum = [sum[0] + f[0], sum[1] + f[1], sum[2] + f[2]];
                        if let Some(at) = stale {
                            places.insert(to, at);
                        } else if let Some(survivor) = self.nodes.get(&to) {
                            places.entry(to).or_insert(survivor.xyz);
                        }
                    }
                }
                load.validate().map_err(|e| Error::Invalid(format!("load `{name}` after the merge: {e}")))?;
                carried.push((name.clone(), load));
            }
        }
        self.loads.extend(carried);
        for (label, nodes) in renamed {
            // The node order is kept, so the element's face and edge tags still hold.
            if let Some(e) = self.elements.get_mut(&label) {
                e.nodes = nodes;
            }
        }
        for set in self.sets.values_mut() {
            if set.nodes.iter().any(|n| map.contains_key(n)) {
                let mut nodes: Vec<u32> = set.nodes.iter().map(|&n| target(n)).collect();
                nodes.sort_unstable();
                nodes.dedup();
                set.nodes = nodes;
            }
        }
        self.relabel_step_nodes(&target);
        for (&from, &to) in map {
            if let Some(tag) = self.classification.nodes().get(&from).copied()
                && !self.classification.nodes().contains_key(&to)
            {
                self.classification.tag_node_unchecked(to, tag);
            }
            self.classification.forget_node(from);
            self.nodes.remove(&from);
        }
        Ok(())
    }

    /// The elements of plane stress, plane strain, generalized plane strain and axisymmetric
    /// sections: 2D elements that are not shells (their sets resolved without a shell side, which
    /// adds no elements).
    pub fn continuum_2d_elements(&self) -> BTreeSet<u32> {
        self.sections
            .values()
            .filter(|s| s.kind.is_continuum_2d())
            .filter_map(|s| self.sets.get(&s.set))
            .flat_map(|s| self.resolve_definition(&crate::Set { side: None, ..s.clone() }).0.elements)
            .collect()
    }

    /// The shell elements whose section puts its reference surface off the mid-surface, and that
    /// section's name.
    fn offset_shells(&self) -> BTreeMap<u32, &str> {
        self.sections
            .iter()
            .filter(|(_, s)| matches!(s.kind, crate::SectionKind::Shell { offset, .. } if offset != 0.0))
            .filter_map(|(name, s)| Some((name, self.sets.get(&s.set)?)))
            .flat_map(|(name, s)| {
                let elements = self.resolve_definition(&crate::Set { side: None, ..s.clone() }).0.elements;
                elements.into_iter().map(move |e| (e, name.as_str()))
            })
            .collect()
    }

    /// Reverse the normals of the shell elements `labels` ([`ElementKind::flipped`]): each
    /// element's node order is reversed, its mid-side nodes kept on their edges, and everything
    /// that names its faces and edges by number follows, so it still names the same physical side
    /// and the same nodes: the element faces and edges of sets (and so the loads, boundary
    /// conditions and contacts on them) and the element's geometry tags. A set's `side` keeps its
    /// rule: `positive` and `negative` follow the new normal. Refused, with nothing changed, when a
    /// label is not a shell element of the mesh, or is an element of a plane stress, plane strain
    /// or axisymmetric section ([`Model::continuum_2d_elements`]), or has a section with an offset:
    /// that is measured along the normal, so the flip would move the plate to the other side of its
    /// nodes. A label listed twice is flipped once.
    pub fn flip_shells(&mut self, labels: &[u32]) -> Result<()> {
        let mut labels = labels.to_vec();
        labels.sort_unstable();
        labels.dedup();
        let planar = self.continuum_2d_elements();
        let offset = self.offset_shells();
        if let Some((label, name)) = labels.iter().find_map(|l| Some((l, offset.get(l)?))) {
            return Err(Error::Invalid(format!(
                "element {label} has section `{name}`, whose offset is measured along the shell's normal: flipping it would move the plate to the other side of its nodes; set the section's offset to 0, flip, then set the offset for the new normals"
            )));
        }
        let mut flipped: Vec<(u32, Vec<u32>)> = Vec::with_capacity(labels.len());
        let mut kinds: BTreeMap<u32, ElementKind> = BTreeMap::new();
        for &label in &labels {
            let e = self.elements.get(&label).ok_or_else(|| Error::NotFound(format!("element {label}")))?;
            if planar.contains(&label) {
                return Err(Error::Invalid(format!(
                    "element {label} is a {} of a plane stress, plane strain or axisymmetric section, not a shell: its nodes run counter-clockwise in the XY plane, so it has no normal to flip",
                    e.kind.name()
                )));
            }
            let order = e.kind.flipped().ok_or_else(|| {
                Error::Invalid(format!("element {label} is a {}, not a shell: only shell elements have a normal to flip", e.kind.name()))
            })?;
            let nodes: Vec<u32> = order.iter().filter_map(|&i| e.nodes.get(i).copied()).collect();
            if nodes.len() != e.nodes.len() {
                return Err(Error::Invalid(format!("element {label} has {} nodes, not the {} of a {}", e.nodes.len(), order.len(), e.kind.name())));
            }
            kinds.insert(label, e.kind);
            flipped.push((label, nodes));
        }
        for (label, nodes) in flipped {
            if let Some(e) = self.elements.get_mut(&label) {
                e.nodes = nodes;
            }
        }
        for set in self.sets.values_mut() {
            let mut changed = false;
            for f in &mut set.faces {
                if let Some(kind) = kinds.get(&f.element) {
                    f.face = kind.flipped_face(f.face);
                    changed = true;
                }
            }
            for e in &mut set.edges {
                if let Some(kind) = kinds.get(&e.element) {
                    e.edge = kind.flipped_edge(e.edge);
                    changed = true;
                }
            }
            if changed {
                set.faces.sort_unstable();
                set.faces.dedup();
                set.edges.sort_unstable();
                set.edges.dedup();
            }
        }
        for (&label, &kind) in &kinds {
            self.classification.renumber_element_sides(label, &|f: u8| kind.flipped_face(f), &|e: u8| kind.flipped_edge(e));
        }
        Ok(())
    }

    /// Give nodes and elements new labels: `nodes[old]` and `elements[old]` (labels not listed
    /// keep theirs). Everything that names them follows: element connectivity, set members,
    /// geometry tags and an arc-length step's displacement limit. The new labels must be valid,
    /// distinct, and no node may take a reference point's label (decks write reference points as
    /// nodes). Refused, with nothing changed, otherwise.
    pub fn renumber(&mut self, nodes: &BTreeMap<u32, u32>, elements: &BTreeMap<u32, u32>) -> Result<()> {
        fn check(what: &str, map: &BTreeMap<u32, u32>, labels: &mut dyn Iterator<Item = u32>, exists: &dyn Fn(u32) -> bool) -> Result<()> {
            for (&from, &to) in map {
                if !exists(from) {
                    return Err(Error::NotFound(format!("{what} {from}")));
                }
                check_label(what, to)?;
            }
            let mut seen = std::collections::BTreeSet::new();
            for l in labels {
                if !seen.insert(l) {
                    return Err(Error::Invalid(format!("two {what}s would both be {what} {l}")));
                }
            }
            Ok(())
        }
        let node = |l: u32| nodes.get(&l).copied().unwrap_or(l);
        let element = |l: u32| elements.get(&l).copied().unwrap_or(l);
        check("node", nodes, &mut self.nodes.keys().map(|&l| node(l)), &|l| self.nodes.contains_key(&l))?;
        check("element", elements, &mut self.elements.keys().map(|&l| element(l)), &|l| self.elements.contains_key(&l))?;
        for (name, p) in &self.reference_points {
            if let Some((&from, _)) = nodes.iter().find(|(_, to)| **to == p.label) {
                return Err(Error::Invalid(format!("node {from} would take label {}, reference point `{name}`'s", p.label)));
            }
        }
        if nodes.is_empty() && elements.is_empty() {
            return Ok(());
        }
        // A carried load can still name a node that is gone: no other node may take that label and its force.
        for (name, load) in &self.loads {
            if let crate::Load::NodalForces { values, .. } = load
                && let Some(to) = nodes.values().find(|to| values.contains_key(to) && !nodes.contains_key(to))
            {
                return Err(Error::Invalid(format!(
                    "load `{name}` still names node {to}, which is gone: run model.load.from_fluid again or remove the load before another node takes its label"
                )));
            }
        }
        self.nodes = std::mem::take(&mut self.nodes).into_iter().map(|(l, n)| (node(l), n)).collect();
        self.elements = std::mem::take(&mut self.elements)
            .into_iter()
            .map(|(l, mut e)| {
                for n in &mut e.nodes {
                    *n = node(*n);
                }
                (element(l), e)
            })
            .collect();
        self.classification.relabel(&node, &element);
        for set in self.sets.values_mut() {
            set.nodes = set.nodes.iter().map(|&n| node(n)).collect();
            set.nodes.sort_unstable();
            set.nodes.dedup();
            set.elements = set.elements.iter().map(|&e| element(e)).collect();
            set.elements.sort_unstable();
            set.elements.dedup();
            for f in &mut set.faces {
                f.element = element(f.element);
            }
            set.faces.sort_unstable();
            set.faces.dedup();
            for e in &mut set.edges {
                e.element = element(e.element);
            }
            set.edges.sort_unstable();
            set.edges.dedup();
        }
        self.relabel_step_nodes(&node);
        for load in self.loads.values_mut() {
            if let crate::Load::NodalForces { values, places, .. } = load {
                for by_node in [values, places] {
                    *by_node = std::mem::take(by_node).into_iter().map(|(n, v)| (node(n), v)).collect();
                }
            }
        }
        Ok(())
    }

    /// The nodes steps name by label (an arc-length step's displacement limit), relabelled.
    fn relabel_step_nodes(&mut self, node: &dyn Fn(u32) -> u32) {
        for step in &mut self.steps {
            if let crate::steps::Procedure::NonlinearStatic(ns) = &mut step.procedure
                && let Some(limit) = ns.arc_length.as_mut().and_then(|a| a.displacement_limit.as_mut())
            {
                limit.node = node(limit.node);
            }
        }
    }

    /// Element counts by kind, in [`ElementKind::ALL`] order, kinds with none left out.
    pub fn element_counts(&self) -> Vec<(ElementKind, usize)> {
        ElementKind::ALL.into_iter().map(|k| (k, self.elements.values().filter(|e| e.kind == k).count())).filter(|(_, n)| *n > 0).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube() -> Model {
        let mut m = Model::default();
        let corners = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
        for (i, c) in corners.into_iter().enumerate() {
            m.set_node(i as u32 + 1, c).unwrap();
        }
        m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        m
    }

    #[test]
    fn builds_a_hex() {
        let m = cube();
        assert_eq!(m.nodes().len(), 8);
        assert_eq!(m.element_counts(), vec![(ElementKind::Hex8, 1)]);
    }

    #[test]
    fn rejects_bad_labels_and_coordinates() {
        let mut m = Model::default();
        assert!(m.set_node(0, [0.; 3]).is_err());
        assert!(m.set_node(MAX_LABEL + 1, [0.; 3]).is_err());
        assert!(m.set_node(1, [f64::NAN, 0., 0.]).is_err());
        assert!(m.set_node(1, [f64::INFINITY, 0., 0.]).is_err());
        assert!(m.set_node(1, [2e9, 0., 0.]).is_err());
        assert!(m.nodes().is_empty());
    }

    #[test]
    fn rejects_bad_connectivity() {
        let mut m = cube();
        assert!(matches!(m.set_element(2, ElementKind::Tet4, vec![1, 2, 3]), Err(Error::Invalid(_))));
        assert!(matches!(m.set_element(2, ElementKind::Tet4, vec![1, 2, 3, 99]), Err(Error::NotFound(_))));
        assert!(matches!(m.set_element(2, ElementKind::Tet4, vec![1, 2, 3, 3]), Err(Error::Invalid(_))));
        assert_eq!(m.elements().len(), 1);
    }

    #[test]
    fn used_nodes_cannot_be_removed() {
        let mut m = cube();
        assert!(m.remove_node(1).is_err());
        m.remove_element(1).unwrap();
        m.remove_node(1).unwrap();
        assert!(m.remove_node(1).is_err());
    }

    /// The bulk removal keeps used nodes and skips labels that are not nodes.
    #[test]
    fn unused_nodes_are_removed_in_one_pass() {
        let mut m = cube();
        m.set_node(9, [2., 0., 0.]).unwrap();
        m.set_node(10, [3., 0., 0.]).unwrap();
        assert_eq!(m.remove_unused_nodes(&[1, 9, 10, 77]), 2);
        assert_eq!(m.nodes().len(), 8);
        m.remove_element(1).unwrap();
        assert_eq!(m.remove_unused_nodes(&(1..=8).collect::<Vec<_>>()), 8);
        assert!(m.nodes().is_empty());
    }

    /// Reference coordinates with positive volume for each kind (mid-side nodes at edge midpoints).
    fn reference(kind: ElementKind) -> Vec<[f64; 3]> {
        let corners: Vec<[f64; 3]> = match kind {
            ElementKind::Rod2 | ElementKind::Rod3 | ElementKind::Beam2 | ElementKind::Beam3 => vec![[0., 0., 0.], [1., 0., 0.]],
            ElementKind::Tri3 | ElementKind::Tri6 => vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]],
            ElementKind::Quad4 | ElementKind::Quad8 => vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]],
            ElementKind::Tet4 | ElementKind::Tet10 => vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            ElementKind::Wedge6 => vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [0., 1., 1.]],
            ElementKind::Pyramid13 => vec![
                [0., 0., 0.],
                [1., 0., 0.],
                [1., 1., 0.],
                [0., 1., 0.],
                [0.5, 0.5, 1.],
                [0.5, 0., 0.],
                [1., 0.5, 0.],
                [0.5, 1., 0.],
                [0., 0.5, 0.],
                [0.25, 0.25, 0.5],
                [0.75, 0.25, 0.5],
                [0.75, 0.75, 0.5],
                [0.25, 0.75, 0.5],
            ],
            ElementKind::Pyramid5 => vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0.5, 0.5, 1.]],
            ElementKind::Hex8 | ElementKind::Hex20 => {
                vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]]
            }
        };
        let mut xyz = corners.clone();
        xyz.resize(kind.node_count(), [f64::NAN; 3]);
        for e in kind.edges() {
            if let [a, b, m] = **e {
                xyz[m] = [0, 1, 2].map(|i| (corners[a][i] + corners[b][i]) / 2.0);
            }
        }
        xyz
    }

    /// A flipped shell's node order is its face 2, its mid-side nodes stay on their edges, its
    /// face numbers swap and its edge k is the old edge n + 1 − k on the same nodes.
    #[test]
    fn a_flipped_shell_keeps_its_sides_and_edges() {
        for kind in ElementKind::ALL {
            let Some(order) = kind.flipped() else {
                assert_ne!(kind.dimension(), 2, "{kind:?}");
                continue;
            };
            assert_eq!(order, kind.faces()[1], "{kind:?}");
            let old: Vec<usize> = (0..kind.node_count()).collect();
            let new: Vec<usize> = order.to_vec();
            for (k, edge) in kind.edges().iter().enumerate() {
                let k = k as u8 + 1;
                let mut before: Vec<usize> = edge.iter().map(|&i| old[i]).collect();
                let mut after: Vec<usize> = kind.edges()[usize::from(kind.flipped_edge(k)) - 1].iter().map(|&i| new[i]).collect();
                // The mid-side node (last) is the same one; the corners run the other way.
                assert_eq!(before.get(2), after.get(2), "{kind:?} edge {k}");
                before.sort_unstable();
                after.sort_unstable();
                assert_eq!(before, after, "{kind:?} edge {k}");
                assert_eq!(kind.flipped_edge(kind.flipped_edge(k)), k);
            }
            for face in 1..=2u8 {
                let before: Vec<usize> = kind.faces()[usize::from(face) - 1].iter().map(|&i| old[i]).collect();
                let after: Vec<usize> = kind.faces()[usize::from(kind.flipped_face(face)) - 1].iter().map(|&i| new[i]).collect();
                assert_eq!(before, after, "{kind:?} face {face}: the same nodes in the same order");
            }
        }
        assert_eq!(ElementKind::Hex8.flipped_face(1), 1);
        assert_eq!(ElementKind::Quad4.flipped_edge(9), 9);
    }

    /// A section's offset is measured along the normal, so flipping its shells would move the plate:
    /// refused, naming the section, with nothing changed. Without an offset they flip, and so do
    /// shells of other sections.
    #[test]
    fn flipping_shells_with_a_section_offset_is_refused() {
        use crate::{Elastic, Formulation, Material, Section, SectionKind};
        let mut m = Model::default();
        for (label, xyz) in (1..).zip([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]]) {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        m.set_element(2, ElementKind::Tri3, vec![2, 4, 3]).unwrap();
        m.add_set("skin", crate::Set { elements: vec![2], ..crate::Set::default() }).unwrap();
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        let section = |offset| Section {
            set: "skin".into(),
            material: "steel".into(),
            kind: SectionKind::Shell { thickness: 0.01, offset, points: 5 },
            formulation: Formulation::default(),
            reference_point: None,
        };
        let mut plain = m.clone();
        m.add_section("offset_skin", section(0.5)).unwrap();
        let before = m.clone();
        let e = m.flip_shells(&[1, 2]).unwrap_err().to_string();
        assert!(e.contains("element 2 ") && e.contains("`offset_skin`"), "{e}");
        assert_eq!(m, before);
        assert!(m.flip_shells(&[1]).is_ok());
        plain.add_section("skin", section(0.0)).unwrap();
        assert!(plain.flip_shells(&[1, 2]).is_ok());
    }

    /// One tri6 and one quad8 shell, a set naming their faces and edges, and geometry tags on
    /// their edges: after a flip every face and edge of the set names the same nodes, the tags
    /// stay on the same nodes, and a second flip gives back the model as it was.
    #[test]
    fn flipping_shells_keeps_sets_and_tags_on_the_same_nodes() {
        let mut m = Model::default();
        for (label, xyz) in
            (1..).zip([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [2., 2., 0.], [2., 1., 0.], [1., 2., 0.]])
        {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Tri6, vec![1, 2, 3, 4, 5, 6]).unwrap();
        m.set_element(2, ElementKind::Quad8, vec![2, 7, 3, 1, 8, 9, 5, 4]).unwrap();
        m.set_node(10, [0., 0., 1.]).unwrap();
        m.set_element(3, ElementKind::Rod2, vec![1, 10]).unwrap();
        let edge_tag = m.geometry_tag(&crate::GeometryRef::new("B", crate::geometry::Entity::Edge("e".into())).unwrap()).unwrap();
        m.tag_element_edge(1, 1, edge_tag).unwrap();
        m.tag_element_edge(2, 3, edge_tag).unwrap();
        let faces = vec![ElementFace { element: 1, face: 1 }, ElementFace { element: 2, face: 2 }];
        let edges = vec![ElementEdge { element: 1, edge: 2 }, ElementEdge { element: 2, edge: 1 }, ElementEdge { element: 2, edge: 4 }];
        m.add_set("s", crate::Set { faces, edges, ..crate::Set::default() }).unwrap();
        let original = m.clone();
        let face_nodes = |m: &Model| m.set("s").unwrap().faces.iter().map(|f| m.face_nodes(*f).unwrap()).collect::<Vec<_>>();
        let edge_nodes = |m: &Model| {
            let mut all: Vec<Vec<u32>> = m
                .set("s")
                .unwrap()
                .edges
                .iter()
                .map(|e| {
                    let mut n = m.edge_nodes(*e).unwrap();
                    n.sort_unstable();
                    n
                })
                .collect();
            all.sort();
            all
        };
        let tagged = |m: &Model| {
            let mut all: Vec<Vec<u32>> = m
                .classification()
                .elements()
                .iter()
                .flat_map(|(&e, t)| {
                    t.edges.keys().map(move |&k| {
                        let mut n = m.edge_nodes(ElementEdge { element: e, edge: k }).unwrap();
                        n.sort_unstable();
                        n
                    })
                })
                .collect();
            all.sort();
            all
        };
        let (f0, e0, t0) = (face_nodes(&m), edge_nodes(&m), tagged(&m));
        m.flip_shells(&[1, 2, 2]).unwrap();
        assert_eq!(m.element(1).unwrap().nodes, vec![1, 3, 2, 6, 5, 4]);
        assert_eq!(m.element(2).unwrap().nodes, vec![2, 1, 3, 7, 4, 5, 9, 8]);
        assert_eq!(m.set("s").unwrap().faces, vec![ElementFace { element: 1, face: 2 }, ElementFace { element: 2, face: 1 }]);
        assert_eq!((face_nodes(&m), edge_nodes(&m), tagged(&m)), (f0, e0, t0));
        m.flip_shells(&[2, 1]).unwrap();
        assert_eq!(m, original, "flipping twice is the identity");
        // A solid, line or missing element is refused, and nothing changes.
        assert!(m.flip_shells(&[1, 3]).is_err());
        assert!(m.flip_shells(&[1, 99]).is_err());
        assert_eq!(m, original);
        // So is a 2D continuum element: its nodes must stay counter-clockwise.
        use crate::{Elastic, Formulation, Material, Section, SectionKind};
        m.add_set("plate", crate::Set { elements: vec![2], ..crate::Set::default() }).unwrap();
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        let section = Section {
            set: "plate".into(),
            material: "steel".into(),
            kind: SectionKind::PlaneStress { thickness: 1.0 },
            formulation: Formulation::default(),
            reference_point: None,
        };
        m.add_section("plate", section).unwrap();
        assert_eq!(m.continuum_2d_elements(), BTreeSet::from([2]));
        let before = m.clone();
        let e = m.flip_shells(&[1, 2]).unwrap_err().to_string();
        assert!(e.contains("element 2") && e.contains("plane stress"), "{e}");
        assert_eq!(m, before);
    }

    #[test]
    fn edges_cover_every_node_and_faces_point_out() {
        for kind in ElementKind::ALL {
            let xyz = reference(kind);
            assert!(xyz.iter().flatten().all(|c| c.is_finite()), "{kind:?}: every mid-side node is on an edge");
            let centroid = [0, 1, 2].map(|i| xyz.iter().map(|p| p[i]).sum::<f64>() / xyz.len() as f64);
            for (f, face) in kind.faces().iter().enumerate() {
                let n = if face.len() > 4 { face.len() / 2 } else { face.len() };
                let c: Vec<[f64; 3]> = face[..n].iter().map(|&i| xyz[i]).collect();
                // Newell normal of the corner polygon, against the direction out of the centroid.
                let mut normal = [0.0; 3];
                for k in 0..n {
                    let (p, q) = (c[k], c[(k + 1) % n]);
                    normal = [normal[0] + p[1] * q[2] - p[2] * q[1], normal[1] + p[2] * q[0] - p[0] * q[2], normal[2] + p[0] * q[1] - p[1] * q[0]];
                }
                let out = [0, 1, 2].map(|i| c[0][i] - centroid[i]);
                if kind.dimension() == 3 {
                    assert!(normal[0] * out[0] + normal[1] * out[1] + normal[2] * out[2] > 0.0, "{kind:?} face {} points in", f + 1);
                }
                // A quadratic face's mid-side nodes sit on its own corner edges, in cyclic order.
                for (k, &m) in face[n..].iter().enumerate() {
                    let (a, b) = (face[k], face[(k + 1) % n]);
                    assert_eq!(xyz[m], [0, 1, 2].map(|i| (xyz[a][i] + xyz[b][i]) / 2.0), "{kind:?} face {} mid-side {}", f + 1, k + 1);
                }
            }
            if kind.dimension() == 2 {
                let [p, q] = kind.faces() else { panic!("{kind:?}: two sides") };
                assert_eq!(p.len(), kind.node_count());
                let mut sorted = q.to_vec();
                sorted.sort_unstable();
                assert_eq!(sorted, (0..kind.node_count()).collect::<Vec<_>>());
            }
        }
        assert_eq!(ElementKind::Hex8.faces().len(), 6);
        assert_eq!(ElementKind::Tet4.faces().len(), 4);
        assert_eq!(ElementKind::Wedge6.faces().len(), 5);
        assert_eq!(ElementKind::Pyramid5.faces().len(), 5);
        assert_eq!(ElementKind::Hex20.edges().len(), 12);
        for kind in ElementKind::ALL {
            let mid_sides = kind.edges().iter().filter(|e| e.len() == 3).count();
            assert_eq!(kind.corner_count() + mid_sides, kind.node_count(), "{kind:?}");
        }
    }

    #[test]
    fn kind_names_round_trip() {
        for k in ElementKind::ALL {
            assert_eq!(ElementKind::from_name(k.name()), Some(k));
            assert_eq!(serde_json::to_value(k).unwrap(), serde_json::json!(k.name()));
        }
        assert_eq!(ElementKind::from_name("C3D8"), None);
    }

    #[test]
    fn merging_nodes_rewrites_elements_sets_and_tags_and_refuses_a_collapse() {
        use crate::{GeometryRef, Set};
        let mut m = Model::default();
        // Two tet4 sharing a face whose nodes are duplicated (4, 5, 6 copy 1, 2, 3).
        for (l, p) in [
            (1, [0., 0., 0.]),
            (2, [1., 0., 0.]),
            (3, [0., 1., 0.]),
            (7, [0., 0., 1.]),
            (4, [0., 0., 0.]),
            (5, [1., 0., 0.]),
            (6, [0., 1., 0.]),
            (8, [0., 0., -1.]),
        ] {
            m.set_node(l, p).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 7]).unwrap();
        m.set_element(2, ElementKind::Tet4, vec![4, 6, 5, 8]).unwrap();
        let face = m.geometry_tag(&GeometryRef::face("B", "bottom").unwrap()).unwrap();
        m.tag_element_face(2, 1, face).unwrap();
        let vertex = m.geometry_tag(&GeometryRef::new("B", crate::geometry::Entity::Vertex("v".into())).unwrap()).unwrap();
        m.tag_node(4, vertex).unwrap();
        m.add_set("pins", Set { nodes: vec![1, 4, 5], ..Set::default() }).unwrap();

        let collapse: BTreeMap<u32, u32> = [(8, 7), (7, 1)].into();
        assert!(m.merge_nodes(&collapse).is_err());
        assert!(m.merge_nodes(&[(1, 2)].into()).is_err(), "collapses element 1");
        assert!(m.merge_nodes(&[(9, 1)].into()).is_err());

        // Two carried forces whose sum overflows are refused; others go to the survivor, at its place.
        let carried = |f: f64| crate::Load::NodalForces {
            set: "pins".into(),
            values: [(1, [f, 0.0, 0.0]), (4, [f, 0.0, 0.0])].into(),
            places: [(1, [0.0; 3]), (4, [0.0; 3])].into(),
            source: String::new(),
        };
        let mut loaded = m.clone();
        loaded.add_load("Wind", carried(1e308)).unwrap();
        let whole = loaded.clone();
        assert!(loaded.merge_nodes(&[(4, 1)].into()).unwrap_err().to_string().contains("`Wind`") && loaded == whole);
        loaded.replace_load("Wind", carried(2.0)).unwrap();
        loaded.merge_nodes(&[(4, 1)].into()).unwrap();
        let Some(crate::Load::NodalForces { values, places, .. }) = loaded.load("Wind") else { panic!() };
        assert_eq!((values, places), (&[(1, [4.0, 0.0, 0.0])].into(), &[(1, [0.0; 3])].into()));
        // Forces of a node that had moved stay stale on a survivor with its own.
        let mut stale = m.clone();
        let mut wind = carried(2.0);
        if let crate::Load::NodalForces { places, .. } = &mut wind {
            places.insert(4, [0.0, 0.0, 0.5]);
        }
        stale.add_load("Wind", wind).unwrap();
        stale.merge_nodes(&[(4, 1)].into()).unwrap();
        let Some(crate::Load::NodalForces { places, .. }) = stale.load("Wind") else { panic!() };
        assert_eq!(places, &[(1, [0.0, 0.0, 0.5])].into());
        let before = m.clone();
        assert!(m.merge_nodes(&[(4, 1), (5, 2), (6, 6)].into()).is_err());
        assert_eq!(m, before, "a refused merge changes nothing");

        m.merge_nodes(&[(4, 1), (5, 2), (6, 3)].into()).unwrap();
        assert_eq!(m.nodes().len(), 5);
        assert_eq!(m.element(2).unwrap().nodes, vec![1, 3, 2, 8]);
        assert_eq!(m.set("pins").unwrap().nodes, vec![1, 2]);
        assert_eq!(m.classification().nodes().get(&1), Some(&vertex));
        assert_eq!(m.classification().elements().get(&2).and_then(|t| t.faces.get(&1)), Some(&face));
    }

    /// Renumbering moves every reference to a label with it (#234): connectivity, set members,
    /// tags and a step's displacement limit; colliding labels and a reference point's label are
    /// refused, changing nothing.
    #[test]
    fn renumbering_keeps_every_reference() {
        use crate::steps::{ArcLength, DisplacementLimit, NonlinearStatic, Procedure, Step};
        use crate::{GeometryRef, Set};
        let mut m = cube();
        m.set_element(2, ElementKind::Tet4, vec![1, 2, 4, 5]).unwrap();
        let face = m.geometry_tag(&GeometryRef::face("B", "bottom").unwrap()).unwrap();
        m.tag_element_face(1, 1, face).unwrap();
        let vertex = m.geometry_tag(&GeometryRef::new("B", crate::geometry::Entity::Vertex("v".into())).unwrap()).unwrap();
        m.tag_node(8, vertex).unwrap();
        m.add_set("s", Set { nodes: vec![1, 8], elements: vec![2], faces: vec![ElementFace { element: 1, face: 2 }], ..Set::default() }).unwrap();
        let limit = DisplacementLimit { node: 8, direction: 3, displacement: 1.0 };
        let arc = ArcLength { displacement_limit: Some(limit), ..ArcLength::default() };
        m.add_step(Step::new("Riks", Procedure::NonlinearStatic(NonlinearStatic { arc_length: Some(arc), ..NonlinearStatic::default() })), None)
            .unwrap();
        m.add_reference_point("RP", crate::ReferencePoint { xyz: [0.0; 3], label: 50 }).unwrap();

        let before = m.clone();
        assert!(m.renumber(&[(1, 2)].into(), &BTreeMap::new()).is_err(), "node 2 is taken");
        assert!(m.renumber(&[(1, 50)].into(), &BTreeMap::new()).is_err(), "the reference point's label");
        assert!(m.renumber(&[(9, 10)].into(), &BTreeMap::new()).is_err());
        assert!(m.renumber(&[(1, 0)].into(), &BTreeMap::new()).is_err());
        assert!(m.renumber(&BTreeMap::new(), &[(1, 2)].into()).is_err());
        // A carried force of a node that is gone keeps its label from others.
        let mut carried = m.clone();
        let (values, places) = ([(1, [3.0, 0.0, 0.0]), (70, [2.0, 0.0, 0.0])].into(), [(1, [0.0; 3]), (70, [0.0; 3])].into());
        carried.add_load("Wind", crate::Load::NodalForces { set: "s".into(), values, places, source: String::new() }).unwrap();
        let whole = carried.clone();
        assert!(carried.renumber(&[(1, 70)].into(), &BTreeMap::new()).unwrap_err().to_string().contains("`Wind`") && carried == whole);
        assert_eq!(m, before, "a refused renumbering changes nothing");

        // Swap nodes 1 and 8, move elements to 11 and 12.
        m.renumber(&[(1, 8), (8, 1)].into(), &[(1, 11), (2, 12)].into()).unwrap();
        assert_eq!(m.node(8).unwrap().xyz, before.node(1).unwrap().xyz);
        assert_eq!(m.element(11).unwrap().nodes, vec![8, 2, 3, 4, 5, 6, 7, 1]);
        assert_eq!(m.element(12).unwrap().nodes, vec![8, 2, 4, 5]);
        let set = m.set("s").unwrap();
        assert_eq!((set.nodes.clone(), set.elements.clone(), set.faces.clone()), (vec![1, 8], vec![12], vec![ElementFace { element: 11, face: 2 }]));
        assert_eq!(m.classification().nodes().get(&1), Some(&vertex));
        assert_eq!(m.classification().elements().get(&11).and_then(|t| t.faces.get(&1)), Some(&face));
        let Procedure::NonlinearStatic(ns) = &m.steps()[0].procedure else { panic!() };
        assert_eq!(ns.arc_length.as_ref().and_then(|a| a.displacement_limit.as_ref()).map(|l| l.node), Some(1));
        // Merging moves the limit to the survivor.
        m.set_node(21, [0.0, 0.0, 1.0]).unwrap();
        m.merge_nodes(&[(1, 21)].into()).unwrap();
        let Procedure::NonlinearStatic(ns) = &m.steps()[0].procedure else { panic!() };
        assert_eq!(ns.arc_length.as_ref().and_then(|a| a.displacement_limit.as_ref()).map(|l| l.node), Some(21));
    }

    /// A beam's own orientation moves with it when labels are offset, stays when a beam replaces it
    /// and goes with any other kind; only beams take one, finite and nonzero.
    #[test]
    fn a_beam_orientation_follows_its_element() {
        let mut m = Model::default();
        for (l, x) in [(1, 0.0), (2, 1.0), (3, 2.0)] {
            m.set_node(l, [x, 0.0, 0.0]).unwrap();
        }
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Beam2, vec![2, 3]).unwrap();
        m.set_beam_orientation(2, [0.0, 0.0, 1.0]).unwrap();
        m.renumber(&BTreeMap::new(), &[(1, 101), (2, 102)].into()).unwrap();
        assert_eq!((m.beam_orientation(101), m.beam_orientation(102), m.beam_orientation(2)), (None, Some([0.0, 0.0, 1.0]), None));
        m.set_element(102, ElementKind::Beam2, vec![3, 2]).unwrap();
        assert_eq!(m.beam_orientation(102), Some([0.0, 0.0, 1.0]), "a beam replaced by a beam");
        m.set_element(102, ElementKind::Rod2, vec![2, 3]).unwrap();
        assert_eq!(m.beam_orientation(102), None, "a rod has none");
        m.set_element(102, ElementKind::Beam2, vec![2, 3]).unwrap();
        assert_eq!(m.beam_orientation(102), None, "the beam that replaces the rod starts on its section's");
        m.set_beam_orientation(102, [0.0, 1.0, 1.0]).unwrap();
        m.set_node(4, [1.5, 0.0, 0.0]).unwrap();
        let pieces = m.split_element(102, &[2, 4, 3]).unwrap();
        assert!(pieces.iter().all(|&p| m.beam_orientation(p) == Some([0.0, 1.0, 1.0])), "split pieces keep it");
        m.set_element(201, ElementKind::Rod2, vec![1, 3]).unwrap();
        assert!(m.set_beam_orientation(201, [0.0, 0.0, 1.0]).is_err(), "not a beam");
        assert!(m.set_beam_orientation(202, [0.0, 0.0, 1.0]).is_err(), "no element");
        for bad in [[0.0; 3], [f64::NAN, 0.0, 1.0], [f64::INFINITY, 0.0, 0.0]] {
            assert!(m.set_beam_orientation(101, bad).is_err(), "{bad:?}");
        }
        assert!(!m.clear_beam_orientation(101));
        // Loading checks the same: the orientation round-trips on a beam and is refused on a rod.
        m.set_beam_orientation(101, [0.0, 1.0, 0.0]).unwrap();
        let text = serde_json::to_string(&m).unwrap();
        assert_eq!(serde_json::from_str::<Model>(&text).unwrap(), m);
        let mut v = serde_json::to_value(&m).unwrap();
        v["elements"]["201"]["beam_orientation"] = serde_json::json!([0.0, 0.0, 1.0]);
        assert!(serde_json::from_value::<Model>(v).is_err());
    }
}
