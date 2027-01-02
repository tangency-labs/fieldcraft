//! The system of Nédélec edge elements that the electromagnetic steps share (the cavity step,
//! [`crate::cavity`], and the driven step, [`crate::driven`]): the step's tetrahedra and their
//! materials, the perfect and good conductors, the layout of the edge (and face) unknowns, each
//! element's slots, the matrix pattern, the free unknowns in a fill-reducing order, the
//! curl–curl and mass matrices, the element faces a boundary condition names, and the terms
//! those faces add.
//!
//! **Faces.** A face's integrals use the collapsed product rule of
//! `fieldcraft_fem::quadrature` (`Rule::TriConical(3)`, exact for polynomials of degree 4), so
//! a face matrix of the tangential functions is exact at both orders.
//!
//! **Face terms.** A good conductor holds E_t = Z_s (H × n), n into the metal, and an open
//! boundary absorbs an outgoing wave by its wave impedance; with H = j curl E / (ω μ₀ μᵣ) both
//! give the weak form's boundary term j k₀ η₀ / Z ∮ E_t · W_t dS (docs/rfc/0001-phase3-driven.md
//! §1.2). Each [`FaceTerm`] keeps the entries ∮ W_t,i · W_t,j dS its faces touch and its own
//! [`Impedance`], so the sweep adds j k₀ η₀ / Z(ω) times them at each frequency.
//!
//! **Complex media.** A tetrahedron may carry a complex diagonal ν and ε that vary over it, such
//! as a perfectly matched layer's ν Λ⁻¹ and ε Λ (docs/rfc/0001-phase4-open.md):
//! [`EdgeSystem::add_medium`] integrates its K − k₀² M with them ([`EdgeTet::weighted`]) and adds
//! it to a frequency's matrix in place, so such elements are left out of [`EdgeSystem::volume`].

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dof::{DofLayout, Entity};
use fieldcraft_fem::frame::{Vec3, cross, dot, sub};
use fieldcraft_fem::nedelec::{Barycentric, EdgeTet, Order, declare, slots};
use fieldcraft_fem::pml::diagonal;
use fieldcraft_fem::quadrature::Rule;
use fieldcraft_model::{Model, Resolved};
use num_complex::Complex64;

use crate::cavity::{SPEED_OF_LIGHT, Tet, VACUUM_PERMEABILITY, Walls, restrict, tetrahedra, walls};
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter, add_entry};
use crate::{Error, Limits, Result};

/// The order of edge elements of a step's `order` (1 or 2).
pub(crate) fn element_order(degree: u8) -> Result<Order> {
    match degree {
        1 => Ok(Order::One),
        2 => Ok(Order::Two),
        d => Err(Error::Invalid(format!("edge elements are of order 1 or 2, got {d}"))),
    }
}

/// An element face: the tetrahedron behind it (its place in the step's tetrahedra) and its
/// corners' places in that element's sorted corners.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Face {
    pub(crate) tet: usize,
    pub(crate) corners: [usize; 3],
}

/// A face's geometry in its element: unit outward normal, area and the rule's points.
pub(crate) struct FaceGeometry {
    pub(crate) normal: Vec3,
    pub(crate) area: f64,
    /// Each rule point's barycentric coordinates in the element, its position and its weight.
    pub(crate) points: Vec<(Barycentric, Vec3, f64)>,
}

/// A face's geometry in `e`, the element of `label`.
pub(crate) fn geometry(e: &EdgeTet, face: &Face, label: u32) -> Result<FaceGeometry> {
    let corners = e.corners();
    let [ia, ib, ic] = face.corners;
    let opposite = (0..4).find(|k| !face.corners.contains(k));
    let (Some(pa), Some(pb), Some(pc), Some(po)) = (corners.get(ia), corners.get(ib), corners.get(ic), opposite.and_then(|k| corners.get(k))) else {
        return Err(Error::Internal(format!("element {label}: a boundary face is not one of its faces")));
    };
    let c = cross(sub(*pb, *pa), sub(*pc, *pa));
    // |c| without squaring its parts, which underflow on a tiny face.
    let twice = libm::hypot(libm::hypot(c[0], c[1]), c[2]);
    if !(twice.is_finite() && twice > 0.0) {
        return Err(Error::Invalid(format!("element {label}: a boundary face has no area")));
    }
    let mut normal = c.map(|x| x / twice);
    // Outward: away from the corner the face leaves out.
    if dot(normal, sub(*po, *pa)) > 0.0 {
        normal = normal.map(|x| -x);
    }
    // The rule's points on the reference triangle (ξ, η), area coordinates (1 − ξ − η, ξ, η); its
    // weights sum to the reference area 1/2, so twice each is the point's share of the area.
    let points = Rule::TriConical(3)
        .points()
        .into_iter()
        .map(|q| {
            let l = [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]];
            let mut bary = [0.0; 4];
            for (k, v) in face.corners.iter().zip(l) {
                if let Some(b) = bary.get_mut(*k) {
                    *b = v;
                }
            }
            let at: Vec3 = std::array::from_fn(|d| l[0] * pa[d] + l[1] * pb[d] + l[2] * pc[d]);
            (bary, at, 2.0 * q.weight)
        })
        .collect();
    Ok(FaceGeometry { normal, area: twice / 2.0, points })
}

/// ∮ W_t,i · W_t,j dS over one face, the tangential parts of the element's functions, row-major.
pub(crate) fn tangential_block(e: &EdgeTet, face: &Face, label: u32) -> Result<Vec<f64>> {
    let g = geometry(e, face, label)?;
    let width = e.values([0.25; 4]).len();
    let mut block = vec![0.0; width * width];
    for (l, _, w) in &g.points {
        let tangential: Vec<Vec3> = e.values(*l).into_iter().map(|v| sub(v, g.normal.map(|n| n * dot(v, g.normal)))).collect();
        for (i, vi) in tangential.iter().enumerate() {
            for (j, vj) in tangential.iter().enumerate() {
                if let Some(x) = block.get_mut(i * width + j) {
                    *x += w * g.area * dot(*vi, *vj);
                }
            }
        }
    }
    Ok(block)
}

/// What a face term's surface impedance is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Impedance {
    /// A good conductor of conductivity σ (S/m) and relative permeability μ_c:
    /// Z_s = (1 + j) R_s, R_s = √(ω μ₀ μ_c / (2σ)) (Pozar eq. 1.131).
    Metal { conductivity: f64, permeability: f64 },
    /// An open boundary in a medium of ν = 1/μᵣ and ε = εᵣ, absorbing an outgoing wave by the
    /// medium's wave impedance Z = η₀ √(μᵣ/εᵣ): the first-order condition
    /// n × curl E + j k n × (n × E) = 0 (A. F. Peterson, Microwave Opt. Technol. Lett.
    /// 1(2):62–64, 1988), whose coefficient is j k₀ √(εᵣ/μᵣ).
    Open { nu: f64, eps: f64 },
    /// A uniform resistive sheet of Z_s = R_s (Ω): a lumped port's.
    Sheet { resistance: f64 },
}

impl Impedance {
    /// j k₀ η₀ / Z at angular frequency `omega`: the term's coefficient.
    pub(crate) fn coefficient(&self, omega: f64) -> Complex64 {
        let k0 = omega / SPEED_OF_LIGHT;
        let eta0 = VACUUM_PERMEABILITY * SPEED_OF_LIGHT;
        let z = match *self {
            Impedance::Metal { conductivity, permeability } => {
                let rs = (omega * VACUUM_PERMEABILITY * permeability / (2.0 * conductivity)).sqrt();
                Complex64::new(rs, rs)
            }
            Impedance::Open { nu, eps } => Complex64::new(eta0 / (eps * nu).sqrt(), 0.0),
            Impedance::Sheet { resistance } => Complex64::new(resistance, 0.0),
        };
        Complex64::new(0.0, k0 * eta0) / z
    }
}

/// The faces of one impedance: the entries of ∮ W_t,i · W_t,j dS they touch, by (row, column)
/// of the layout until [`FaceTerm::restrict`] maps them to the free unknowns.
pub(crate) struct FaceTerm {
    pub(crate) impedance: Impedance,
    pub(crate) entries: Vec<(usize, usize, f64)>,
}

impl FaceTerm {
    /// The entries on the free unknowns, `row_of` each unknown's row.
    pub(crate) fn restrict(self, row_of: &BTreeMap<usize, usize>) -> FaceTerm {
        let entries = self.entries.into_iter().filter_map(|(i, j, v)| Some((*row_of.get(&i)?, *row_of.get(&j)?, v))).collect();
        FaceTerm { impedance: self.impedance, entries }
    }
}

/// Face terms, one per impedance, in the order their faces come.
#[derive(Default)]
pub(crate) struct FaceTerms {
    terms: Vec<(Impedance, BTreeMap<(usize, usize), f64>)>,
}

impl FaceTerms {
    /// Adds a face of `impedance` with its element's `dofs` and block.
    pub(crate) fn add(&mut self, impedance: Impedance, dofs: &[usize], block: &[f64]) {
        let at = match self.terms.iter().position(|(z, _)| *z == impedance) {
            Some(at) => at,
            None => {
                self.terms.push((impedance, BTreeMap::new()));
                self.terms.len() - 1
            }
        };
        let entries = &mut self.terms[at].1;
        // The block is the element's, row by row, `dofs.len()` wide.
        for (di, row) in dofs.iter().zip(block.chunks(dofs.len().max(1))) {
            for (dj, v) in dofs.iter().zip(row) {
                let v = *v;
                if v != 0.0 {
                    *entries.entry((*di, *dj)).or_default() += v;
                }
            }
        }
    }

    /// The terms, each on the free unknowns.
    pub(crate) fn restricted(self, row_of: &BTreeMap<usize, usize>) -> Vec<FaceTerm> {
        self.terms
            .into_iter()
            .map(|(impedance, entries)| FaceTerm { impedance, entries: entries.into_iter().map(|((i, j), v)| (i, j, v)).collect() }.restrict(row_of))
            .collect()
    }
}

/// The step's edge-element system before any matrix: its tetrahedra, walls and layout.
pub(crate) struct EdgeSystem {
    pub(crate) order: Order,
    pub(crate) tets: Vec<Tet>,
    /// Each tetrahedron's place in `tets`, by label.
    pub(crate) index: BTreeMap<u32, usize>,
    pub(crate) walls: Walls,
    pub(crate) layout: DofLayout,
    /// Each tetrahedron's slots in the layout, in its local order.
    pub(crate) slots: Vec<Vec<usize>>,
    /// The number of tetrahedra on each face (sorted corner labels): 1 on the boundary.
    pub(crate) sides: BTreeMap<[u32; 3], u32>,
    /// The good conductors' faces (sorted corner labels).
    lossy: BTreeSet<[u32; 3]>,
    /// Those faces' edges (sorted corner labels).
    lossy_edges: BTreeSet<[u32; 2]>,
    /// Each slot's point (an edge's or a face's centre), for the fill-reducing order.
    pub(crate) points: Vec<Vec3>,
    /// The corners of every tetrahedron, by place.
    xyz: Vec<[Vec3; 4]>,
}

impl EdgeSystem {
    /// The system of the step's tetrahedra at `degree` 1 or 2, with the walls of its boundary
    /// conditions `bcs` (a good conductor held as a perfect one when `hold_conductors`). The
    /// layout's size is checked against [`Limits::max_dofs`] before any element's basis is built.
    pub(crate) fn new(
        model: &Model,
        resolved: &Resolved,
        bcs: &BTreeSet<String>,
        degree: u8,
        hold_conductors: bool,
        limits: &Limits,
        warnings: &mut Vec<String>,
    ) -> Result<EdgeSystem> {
        let order = element_order(degree)?;
        let tets = tetrahedra(model, resolved, warnings)?;
        if tets.is_empty() {
            return Err(Error::Invalid("the model has no tetrahedra for the field".into()));
        }
        let corners: BTreeMap<u32, [u32; 4]> = tets.iter().map(|t| (t.label, t.corners)).collect();
        let walls = walls(model, resolved, bcs, &corners, hold_conductors)?;
        let index: BTreeMap<u32, usize> = tets.iter().enumerate().map(|(i, t)| (t.label, i)).collect();
        let mut builder = DofLayout::builder();
        for t in &tets {
            declare(&mut builder, t.corners, order).map_err(|e| Error::Element { label: t.label, source: e })?;
        }
        let layout = builder.build();
        if layout.dofs() > limits.max_dofs {
            return Err(Error::Limit(format!("the model has {} unknowns; the limit is {}", layout.dofs(), limits.max_dofs)));
        }
        let slots: Vec<Vec<usize>> = tets
            .iter()
            .map(|t| slots(&layout, t.corners, order).ok_or_else(|| Error::Internal(format!("element {}: an edge the layout lacks", t.label))))
            .collect::<Result<_>>()?;
        let mut sides: BTreeMap<[u32; 3], u32> = BTreeMap::new();
        for t in &tets {
            for f in faces_of_tet(t.corners) {
                *sides.entry(f).or_default() += 1;
            }
        }
        let node = |l: u32| model.nodes().get(&l).map(|n| n.xyz).unwrap_or_default();
        let centre = |ls: &[u32]| {
            let w = 1.0 / ls.len() as f64;
            ls.iter().fold([0.0; 3], |[x, y, z], l| {
                let [a, b, c] = node(*l);
                [x + w * a, y + w * b, z + w * c]
            })
        };
        let points: Vec<Vec3> = (0..layout.slots())
            .map(|s| match layout.entity(s) {
                Some(Entity::Edge(e)) => centre(&e),
                Some(Entity::Face(f)) => centre(&f),
                Some(Entity::Node(l) | Entity::Point(l)) => node(l),
                None => [0.0; 3],
            })
            .collect();
        let xyz = tets.iter().map(|t| t.corners.map(node)).collect();
        let lossy: BTreeSet<[u32; 3]> = walls.lossy.iter().map(|f| f.nodes).collect();
        let lossy_edges = lossy.iter().flat_map(|[a, b, c]| [[*a, *b], [*a, *c], [*b, *c]]).collect();
        Ok(EdgeSystem { order, tets, index, walls, layout, slots, sides, lossy, lossy_edges, points, xyz })
    }

    /// The edge element at place `i` of the tetrahedra.
    pub(crate) fn element(&self, i: usize) -> Result<EdgeTet> {
        let (Some(t), Some(xyz)) = (self.tets.get(i), self.xyz.get(i)) else {
            return Err(Error::Internal(format!("no tetrahedron {i}")));
        };
        EdgeTet::of_labels(self.order, *xyz, t.corners).map(|(e, _)| e).map_err(|e| Error::Element { label: t.label, source: e })
    }

    /// Every edge element, in the tetrahedra's order.
    pub(crate) fn elements(&self) -> Result<Vec<EdgeTet>> {
        (0..self.tets.len())
            .map(|i| {
                fieldcraft_model::progress::check()?;
                self.element(i)
            })
            .collect()
    }

    /// The layout unknowns of tetrahedron `i`, in its local order. One the layout lacks is an
    /// internal error ([`crate::cavity::element_dofs`]), never an element with fewer unknowns.
    pub(crate) fn dofs(&self, i: usize) -> Result<Vec<usize>> {
        let (Some(s), Some(t)) = (self.slots.get(i), self.tets.get(i)) else {
            return Err(Error::Internal(format!("tetrahedron {i} of the step out of range")));
        };
        crate::cavity::element_dofs(&self.layout, s, self.order.kinds(), t.label)
    }

    /// Whether a slot is held: an edge or a face on a perfect conductor (and every other
    /// entity, which an edge-element layout has none of).
    pub(crate) fn held(&self, s: usize) -> bool {
        match self.layout.entity(s) {
            Some(Entity::Edge(e)) => self.walls.edges.contains(&e),
            Some(Entity::Face(f)) => self.walls.faces.contains(&f),
            _ => true,
        }
    }

    /// The matrix pattern: the elements' slots, and each of `couplings` (the slots a dense term
    /// joins, such as a port's) as one group.
    pub(crate) fn pattern<'a>(&'a self, couplings: impl Iterator<Item = &'a [usize]>) -> NodeGraph {
        NodeGraph::new(self.layout.slots(), self.slots.iter().map(Vec::as_slice).chain(couplings))
    }

    /// The free unknowns in a fill-reducing order of the slots by their points: all but the
    /// perfect conductors' faces.
    pub(crate) fn free(&self, graph: &NodeGraph) -> Vec<usize> {
        fill_reducing_order(&self.points, &graph.adjacency).into_iter().filter(|s| !self.held(*s)).flat_map(|s| self.layout.range(s)).collect()
    }

    /// Each free unknown's row, by its place in the layout.
    pub(crate) fn rows(free: &[usize]) -> BTreeMap<usize, usize> {
        free.iter().enumerate().map(|(r, d)| (*d, r)).collect()
    }

    /// The curl–curl and mass matrices K and M of the tetrahedra `included` takes (their edge
    /// elements `elements`, [`EdgeSystem::elements`]), on `graph`'s pattern, restricted to the
    /// `free` unknowns (one full matrix at a time beside them). A matched layer's are left out:
    /// they are integrated point by point.
    pub(crate) fn volume(&self, elements: &[EdgeTet], graph: &NodeGraph, free: &[usize], included: impl Fn(usize) -> bool) -> Result<(Csr, Csr)> {
        let kinds = self.order.kinds();
        let active: Vec<usize> = (0..self.tets.len()).filter(|i| included(*i)).collect();
        let mut scatter = Scatter::new(self.layout.slots());
        let mut k = graph.zero_matrix(&self.layout);
        for round in fieldcraft_parallel::blocks(active.len(), crate::analysis::ROUND) {
            fieldcraft_model::progress::check()?;
            let batch = active.get(round).unwrap_or_default();
            let computed: Vec<_> = fieldcraft_parallel::map_grained(batch.len(), crate::analysis::GRAIN, |bi| -> Result<_> {
                let &i = batch.get(bi).ok_or_else(|| Error::Internal("edge batch index".into()))?;
                let t = self.tets.get(i).ok_or_else(|| Error::Internal(format!("no edge tet {i}")))?;
                let e = elements.get(i).ok_or_else(|| Error::Internal(format!("no edge element {i}")))?;
                Ok(e.curl_curl([t.nu; 3]).map_err(|source| Error::Element { label: t.label, source })?.data)
            })
            .into_iter()
            .collect::<Result<_>>()?;
            let entries: Vec<ElementMatrix<'_>> = batch
                .iter()
                .zip(&computed)
                .map(|(&i, data)| {
                    let s = self.slots.get(i).ok_or_else(|| Error::Internal(format!("no edge slots {i}")))?;
                    Ok(ElementMatrix::Block { nodes: s, kinds, data })
                })
                .collect::<Result<_>>()?;
            scatter.add(&mut k, &self.layout, &entries)?;
        }
        let kf = restrict(&k, free);
        drop(k);
        let mut m = graph.zero_matrix(&self.layout);
        for round in fieldcraft_parallel::blocks(active.len(), crate::analysis::ROUND) {
            fieldcraft_model::progress::check()?;
            let batch = active.get(round).unwrap_or_default();
            let computed: Vec<_> = fieldcraft_parallel::map_grained(batch.len(), crate::analysis::GRAIN, |bi| -> Result<_> {
                let &i = batch.get(bi).ok_or_else(|| Error::Internal("edge batch index".into()))?;
                let t = self.tets.get(i).ok_or_else(|| Error::Internal(format!("no edge tet {i}")))?;
                let e = elements.get(i).ok_or_else(|| Error::Internal(format!("no edge element {i}")))?;
                Ok(e.mass([t.eps; 3]).map_err(|source| Error::Element { label: t.label, source })?.data)
            })
            .into_iter()
            .collect::<Result<_>>()?;
            let entries: Vec<ElementMatrix<'_>> = batch
                .iter()
                .zip(&computed)
                .map(|(&i, data)| {
                    let s = self.slots.get(i).ok_or_else(|| Error::Internal(format!("no edge slots {i}")))?;
                    Ok(ElementMatrix::Block { nodes: s, kinds, data })
                })
                .collect::<Result<_>>()?;
            scatter.add(&mut m, &self.layout, &entries)?;
        }
        Ok((kf, restrict(&m, free)))
    }

    /// Adds the K − k₀² M at `k0` of tetrahedron `i` (its edge element `e`) to the complex matrix
    /// `a` of the free unknowns (`row_of` each one's row), with the complex diagonal ν and ε that
    /// `medium` gives at a point, integrated by [`EdgeTet::weighted`]. Its entries are in the
    /// pattern already, so they are added in place.
    pub(crate) fn add_medium(
        &self,
        a: &mut Csr<Complex64>,
        row_of: &BTreeMap<usize, usize>,
        i: usize,
        e: &EdgeTet,
        k0: f64,
        mut medium: impl FnMut(Vec3) -> fieldcraft_fem::Result<([Complex64; 3], [Complex64; 3])>,
    ) -> Result<()> {
        let t = self.tets.get(i).ok_or_else(|| Error::Internal(format!("no tetrahedron {i}")))?;
        let (k, m) =
            e.weighted(|p| medium(p).map(|(nu, eps)| (diagonal(nu), diagonal(eps)))).map_err(|source| Error::Element { label: t.label, source })?;
        let rows: Vec<Option<usize>> = self.dofs(i)?.iter().map(|d| row_of.get(d).copied()).collect();
        let n = rows.len();
        if n == 0 {
            return Ok(());
        }
        for (r, (kr, mr)) in rows.iter().zip(k.data.chunks(n).zip(m.data.chunks(n))) {
            let Some(r) = r else { continue };
            for (c, (kv, mv)) in rows.iter().zip(kr.iter().zip(mr)) {
                if let Some(c) = c {
                    add_entry(a, *r, *c, kv - k0 * k0 * mv)?;
                }
            }
        }
        Ok(())
    }

    /// The faces of a boundary condition's set, each with its tetrahedron and its corners there.
    pub(crate) fn faces_of(&self, model: &Model, resolved: &Resolved, name: &str, target: &fieldcraft_model::Target) -> Result<Vec<Face>> {
        let set = set_of(resolved, name, target)?;
        let mut out = Vec::new();
        for f in &set.faces {
            let nodes = model
                .face_nodes(*f)
                .ok_or_else(|| Error::Invalid(format!("boundary condition `{name}`: element {} has no face {}", f.element, f.face)))?;
            let Some(&t) = self.index.get(&f.element) else {
                return Err(Error::Invalid(format!(
                    "boundary condition `{name}`: element {} face {} is on no tetrahedron of a section",
                    f.element, f.face
                )));
            };
            let tet = self.tets.get(t).ok_or_else(|| Error::Internal("a tetrahedron out of range".into()))?;
            let mut sorted = tet.corners;
            sorted.sort_unstable();
            let mut corners: Vec<usize> = nodes.iter().filter_map(|n| sorted.iter().position(|c| c == n)).collect();
            corners.sort_unstable();
            corners.dedup();
            let [a, b, c] = corners[..] else {
                return Err(Error::Invalid(format!("boundary condition `{name}`: element {} face {} is not a triangle", f.element, f.face)));
            };
            out.push(Face { tet: t, corners: [a, b, c] });
        }
        Ok(out)
    }

    /// The elements that hold any of `faces`, by place: for a face inside the model, those on both
    /// its sides.
    pub(crate) fn behind(&self, faces: &[Face]) -> Result<BTreeSet<usize>> {
        let mut behind: BTreeSet<usize> = faces.iter().map(|f| f.tet).collect();
        let keys: BTreeSet<[u32; 3]> = faces.iter().map(|f| self.key(f)).collect::<Result<_>>()?;
        // On the boundary a face's own element is the only one.
        if keys.iter().any(|k| !self.on_boundary(k)) {
            for (i, t) in self.tets.iter().enumerate() {
                if faces_of_tet(t.corners).iter().any(|k| keys.contains(k)) {
                    behind.insert(i);
                }
            }
        }
        Ok(behind)
    }

    /// The tetrahedra of a boundary condition's element set, by place.
    pub(crate) fn elements_of(&self, resolved: &Resolved, name: &str, target: &fieldcraft_model::Target) -> Result<BTreeSet<usize>> {
        set_of(resolved, name, target)?
            .elements
            .iter()
            .map(|l| {
                self.index
                    .get(l)
                    .copied()
                    .ok_or_else(|| Error::Invalid(format!("boundary condition `{name}`: element {l} is no tetrahedron of a section")))
            })
            .collect()
    }

    /// Whether a face (sorted corner labels) is on the model's boundary: a face of one
    /// tetrahedron only.
    pub(crate) fn on_boundary(&self, key: &[u32; 3]) -> bool {
        self.sides.get(key).copied() == Some(1)
    }

    /// Whether a face (sorted corner labels) is a perfect or a good conductor's.
    pub(crate) fn conductor_face(&self, key: &[u32; 3]) -> bool {
        self.walls.faces.contains(key) || self.lossy.contains(key)
    }

    /// Whether an edge (sorted labels) lies on a perfect or a good conductor's face.
    pub(crate) fn conductor_edge(&self, edge: &[u32; 2]) -> bool {
        self.walls.edges.contains(edge) || self.lossy_edges.contains(edge)
    }

    /// The corners (m) of tetrahedron `i`'s face `key` (its node labels, [`faces_of_tet`]).
    pub(crate) fn face_points(&self, i: usize, key: &[u32; 3]) -> Result<[Vec3; 3]> {
        let (Some(t), Some(xyz)) = (self.tets.get(i), self.xyz.get(i)) else {
            return Err(Error::Internal(format!("no tetrahedron {i}")));
        };
        let at = |n: u32| t.corners.iter().position(|c| *c == n).and_then(|k| xyz.get(k)).copied();
        let [a, b, c] = *key;
        match (at(a), at(b), at(c)) {
            (Some(a), Some(b), Some(c)) => Ok([a, b, c]),
            _ => Err(Error::Internal(format!("element {}: a face's corner is not one of its own", t.label))),
        }
    }

    /// The corners (m) of tetrahedron `i`'s faces on a conductor ([`EdgeSystem::conductor_face`]).
    pub(crate) fn conductor_faces(&self, i: usize) -> Result<Vec<[Vec3; 3]>> {
        let t = self.tets.get(i).ok_or_else(|| Error::Internal(format!("no tetrahedron {i}")))?;
        faces_of_tet(t.corners).iter().filter(|f| self.conductor_face(f)).map(|f| self.face_points(i, f)).collect()
    }

    /// Adds `face`'s ∮ W_t,i · W_t,j dS to `terms` under `impedance`, from the edge elements
    /// `elements` ([`EdgeSystem::elements`]).
    pub(crate) fn add_face(&self, terms: &mut FaceTerms, impedance: Impedance, face: &Face, elements: &[EdgeTet]) -> Result<()> {
        let (Some(t), Some(e)) = (self.tets.get(face.tet), elements.get(face.tet)) else {
            return Err(Error::Internal("a face's tetrahedron out of range".into()));
        };
        let block = tangential_block(e, face, t.label)?;
        terms.add(impedance, &self.dofs(face.tet)?, &block);
        Ok(())
    }

    /// A face's sorted corner labels, the key of the face maps.
    pub(crate) fn key(&self, face: &Face) -> Result<[u32; 3]> {
        let t = self.tets.get(face.tet).ok_or_else(|| Error::Internal("a face's tetrahedron out of range".into()))?;
        let mut sorted = t.corners;
        sorted.sort_unstable();
        let mut key = [0; 3];
        for (k, c) in key.iter_mut().zip(face.corners) {
            *k = *sorted.get(c).ok_or_else(|| Error::Internal("a face's corner out of range".into()))?;
        }
        key.sort_unstable();
        Ok(key)
    }

    /// The face of a good conductor on tetrahedron `element` with corner labels `nodes`.
    pub(crate) fn face_on(&self, element: u32, nodes: [u32; 3]) -> Result<Face> {
        let tet =
            self.index.get(&element).copied().ok_or_else(|| Error::Internal(format!("a face on element {element}, which is no tetrahedron")))?;
        let t = self.tets.get(tet).ok_or_else(|| Error::Internal(format!("element {element}: out of range")))?;
        let mut sorted = t.corners;
        sorted.sort_unstable();
        let [Some(a), Some(b), Some(c)] = nodes.map(|n| sorted.iter().position(|x| *x == n)) else {
            return Err(Error::Internal(format!("element {element}: a face is not one of its faces")));
        };
        Ok(Face { tet, corners: [a, b, c] })
    }

    /// The good conductors' face terms, one per metal, in the order the walls list them, from
    /// the edge elements `elements` ([`EdgeSystem::elements`]).
    pub(crate) fn conductor_terms(&self, elements: &[EdgeTet]) -> Result<FaceTerms> {
        let mut terms = FaceTerms::default();
        for f in &self.walls.lossy {
            fieldcraft_model::progress::check()?;
            let face = self.face_on(f.element, f.nodes)?;
            self.add_face(&mut terms, Impedance::Metal { conductivity: f.conductivity, permeability: f.permeability }, &face, elements)?;
        }
        Ok(terms)
    }
}

/// The resolved set a boundary condition names.
fn set_of<'a>(resolved: &'a Resolved, name: &str, target: &fieldcraft_model::Target) -> Result<&'a fieldcraft_model::ResolvedSet> {
    target.set().and_then(|s| resolved.sets.get(s)).ok_or_else(|| Error::Invalid(format!("boundary condition `{name}`: its set is not resolved")))
}

/// The four faces of a tetrahedron, each by its sorted corner labels.
pub(crate) fn faces_of_tet([a, b, c, d]: [u32; 4]) -> [[u32; 3]; 4] {
    [[a, b, c], [a, b, d], [a, c, d], [b, c, d]].map(|mut f| {
        f.sort_unstable();
        f
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_tiny_face_has_its_area() {
        // Legs of 1e-90 m: the cross product's parts are near 1e-180, whose squares underflow.
        let h = 1e-90;
        let e = EdgeTet::new(Order::One, [[0.0, 0.0, 0.0], [h, 0.0, 0.0], [0.0, h, 0.0], [0.0, 0.0, h]]).unwrap();
        let g = geometry(&e, &Face { tet: 0, corners: [0, 1, 2] }, 1).unwrap();
        assert!((g.area / (h * h / 2.0) - 1.0).abs() < 1e-12, "{}", g.area);
        assert_eq!(g.normal, [0.0, 0.0, -1.0]);
    }
}
