//! The driven electromagnetic step (docs/rfc/0001-phase3-driven.md): at each frequency of a
//! sweep, the field E with
//!
//! curl (1/μᵣ) curl E − k₀² εᵣ E = 0
//!
//! inside the model, k₀ = 2π f / c₀, E × n = 0 on the perfect conductors, a surface impedance on
//! the good conductors and a modal condition on each waveguide port; each port is driven in turn
//! with the others matched, and the ports' S-matrix follows. On Nédélec edge elements the weak
//! form is the complex symmetric system
//!
//! (K − k₀² M + Σ_c j k₀ η₀ / Z_c B_c + Σ_p j β_p ν_p c_p c_pᵀ) x = 2 j β_p ν_p c_p,
//!
//! K and M the cavity step's curl–curl and mass matrices, B_c = ∮ W_t,i · W_t,j dS over the faces
//! of the conductors of one metal, c_p,i = ∫ e_p · W_i dS the projection of port p's mode on the
//! unknowns and ν_p = 1/μᵣ behind the port.
//!
//! **Port.** On a port face with outward normal n and inward coordinate ζ a single transverse
//! mode e (∫ e · e dS = 1) carries an incident wave a e e^{−jβζ} and a reflected one
//! b e e^{+jβζ}. For a TE mode n × curl E = ∂E_t/∂ζ, so at the port
//! n × curl E = −jβ (a − b) e with b = cᵀ x − a, and the boundary term ∮ ν (n × curl E) · W dS of
//! the weak form gives the matrix term and the source above. The mode is TE₁₀ of the port's
//! rectangle a × b (a the broad side): e = √(2/(ab)) sin(π u / a) along the short side, with
//! β = √(k₀² εᵣ μᵣ − (π/a)²) (D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley 2012, §3.3,
//! eqs. 3.79 and 3.84), −j√((π/a)² − k₀² εᵣ μᵣ) below cutoff, where the term absorbs the
//! decaying field.
//!
//! **Conductors.** A good conductor's face holds E_t = Z_s (H × n), n into the metal,
//! Z_s = (1 + j) R_s, R_s = √(ω μ₀ μ_c / (2σ)) (Pozar eq. 1.131). With H = j curl E / (ω μ₀ μᵣ)
//! the same boundary term is j k₀ η₀ / Z_s ∮ E_t · W dS, η₀ = μ₀ c₀. Its faces are left free (the
//! cavity step holds them). The same term with Z_s replaced by the port's wave impedance is the
//! port's matched load, a check on the signs.
//!
//! **S-parameters.** A mode carries the power |a|² / (2 Z_TE), Z_TE = ω μ₀ μᵣ / β (Pozar
//! eq. 3.86), so with port p driven by a_p = 1, S_qp = b_q √Z_p / √Z_q: the waves normalised to
//! unit power, the reference planes at the ports' faces. Below a port's cutoff Z_TE is imaginary
//! and S is no power ratio; the step warns. The share of a driven port's power the model absorbs
//! is 1 − Σ |S_qp|² over the ports whose mode propagates; it has none when the driven port's own
//! mode is evanescent.
//!
//! **Faces of ports and conductors.** A port's faces are faces of the model's boundary (each a
//! triangle of one tetrahedron) and belong to one port. A conductor's faces, left free here for
//! their surface impedance, may not be held by a perfect conductor too.
//!
//! **Faces.** Both B_c and c_p are integrated on each face with the collapsed product rule of
//! `fieldcraft_fem::quadrature` (`Rule::TriConical(3)`, exact for polynomials of degree 4), so
//! B_c is exact at both orders and c_p, whose mode is a sine, within the mesh's own error.
//!
//! **Ports in this step.** The faces of a port lie in one plane normal to a coordinate axis,
//! fill the rectangle of their extent, and have one medium behind them. The geometric tests take
//! the solver's [`TOLERANCE`] relative to the port's size: a node off the plane by δ tilts the
//! mode's field, and so its projection c_p, by δ / size, and a sum of face areas carries the
//! rounding of each, far below it for any face count a factor can hold; a face missing from
//! the rectangle changes the area by its own share, far above it.
//!
//! **One mode.** The condition holds TE₁₀ alone. Above the next mode's cutoff (TE₂₀ at
//! k_c = 2π/a, TE₀₁ at π/b when b > a/2) a second mode would carry power through the port
//! unabsorbed, so the step warns there; a square port, whose TE₁₀ and TE₀₁ coincide, is
//! refused. At the cutoff itself β = 0: the port term vanishes and Z_TE is infinite, so a
//! frequency whose β² is within [`TOLERANCE`] of k_c² is refused.
//!
//! **Size.** Each port adds the dense block c_p c_pᵀ over its unknowns to the matrix. Its
//! entries count against the factor's cap ([`Limits::max_factor_entries`]): a port face too
//! large for it is refused, not left to grow the factor without bound.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dof::{DofLayout, Entity};
use fieldcraft_fem::frame::{Vec3, cross, dot, sub};
use fieldcraft_fem::nedelec::{Barycentric, EdgeTet, Order, declare, slots};
use fieldcraft_fem::quadrature::Rule;
use fieldcraft_model::{BoundaryCondition, Model, Procedure, Resolved};
use num_complex::Complex64;

use crate::analysis::{Stats, TOLERANCE};
use crate::cavity::{LossyFace, SPEED_OF_LIGHT, Tet, VACUUM_PERMEABILITY, factor_error, restrict, tetrahedra, walls};
use crate::cholesky::{FactorError, UpperColumns};
use crate::ldlt::LdltFactor;
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, NodeGraph, add_block, add_entry};
use crate::{Error, Limits, Result};

/// One frequency of the sweep.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct DrivenPoint {
    /// Frequency, Hz.
    pub frequency: f64,
    /// S\[q\]\[p\]: the wave leaving port q when port p is driven, as (real, imaginary); ports in
    /// [`DrivenResult::ports`]' order.
    pub s: Vec<Vec<[f64; 2]>>,
    /// Each port mode's propagation constant β, 1/m, as (real, imaginary): real above cutoff,
    /// negative imaginary below it.
    pub beta: Vec<[f64; 2]>,
    /// For each driven port p, the share of its incident power the model absorbs:
    /// 1 − Σ_q |S_qp|² over the ports q whose mode propagates (an evanescent mode carries no
    /// power away). `None` when p's own mode is below cutoff: it brings no power in.
    pub absorbed: Vec<Option<f64>>,
}

/// A port's mode.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PortMode {
    /// The port's number (its boundary condition's `port`).
    pub port: u32,
    /// The mode's name.
    pub mode: String,
    /// The broad and the narrow side of the port's rectangle, m.
    pub width: f64,
    pub height: f64,
    /// The cutoff frequency, Hz.
    pub cutoff: f64,
    /// The next mode's cutoff frequency, Hz: above it the port holds TE₁₀ alone no more.
    pub next_cutoff: f64,
}

/// What a driven step computes.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct DrivenResult {
    pub step: String,
    /// The ports, by ascending number.
    pub ports: Vec<PortMode>,
    /// The sweep, by ascending frequency.
    pub points: Vec<DrivenPoint>,
    /// The order of the edge elements.
    pub order: u8,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// What a port's dense entry weighs against the factor's cap (see the sweep's size checks).
const DENSE_WEIGHT: usize = 9;

/// A boundary face: the tetrahedron behind it (its place in the step's tetrahedra) and its
/// corners' places in that element's sorted corners.
struct Face {
    tet: usize,
    corners: [usize; 3],
}

/// A face's geometry in its element: unit outward normal, area and the rule's points.
struct FaceGeometry {
    normal: Vec3,
    area: f64,
    /// Each rule point's barycentric coordinates in the element, its position and its weight.
    points: Vec<(Barycentric, Vec3, f64)>,
}

fn geometry(e: &EdgeTet, face: &Face, label: u32) -> Result<FaceGeometry> {
    let corners = e.corners();
    let [ia, ib, ic] = face.corners;
    let opposite = (0..4).find(|k| !face.corners.contains(k));
    let (Some(pa), Some(pb), Some(pc), Some(po)) = (corners.get(ia), corners.get(ib), corners.get(ic), opposite.and_then(|k| corners.get(k))) else {
        return Err(Error::Internal(format!("element {label}: a boundary face is not one of its faces")));
    };
    let c = cross(sub(*pb, *pa), sub(*pc, *pa));
    let twice = dot(c, c).sqrt();
    if twice.is_nan() || twice <= 0.0 {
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
            let p = [0, 1, 2].map(|d| l[0] * pa[d] + l[1] * pb[d] + l[2] * pc[d]);
            (bary, p, 2.0 * q.weight)
        })
        .collect();
    Ok(FaceGeometry { normal, area: twice / 2.0, points })
}

/// A waveguide port: its faces and its TE₁₀ mode.
struct Port {
    number: u32,
    faces: Vec<Face>,
    /// The axis across the broad side, the axis of the field, and the broad side's lower edge.
    across: usize,
    along: usize,
    start: f64,
    width: f64,
    height: f64,
    nu: f64,
    eps: f64,
}

impl Port {
    /// e at a point of the port.
    fn mode(&self, p: Vec3) -> Vec3 {
        let u = p.get(self.across).copied().unwrap_or(0.0) - self.start;
        let amplitude = (2.0 / (self.width * self.height)).sqrt() * libm::sin(std::f64::consts::PI * u / self.width);
        std::array::from_fn(|k| if k == self.along { amplitude } else { 0.0 })
    }

    /// k_c², 1/m².
    fn cutoff2(&self) -> f64 {
        let k = std::f64::consts::PI / self.width;
        k * k
    }

    /// The next mode's k_c²: TE₂₀'s (2π/a)², or TE₀₁'s (π/b)² when b > a/2.
    fn next_cutoff2(&self) -> f64 {
        let (k20, k01) = (2.0 * std::f64::consts::PI / self.width, std::f64::consts::PI / self.height);
        (k20 * k20).min(k01 * k01)
    }

    /// The cutoff frequency of a k_c², Hz.
    fn hz(&self, cutoff2: f64) -> f64 {
        SPEED_OF_LIGHT * (cutoff2 * self.nu / self.eps).sqrt() / (2.0 * std::f64::consts::PI)
    }

    /// β at k₀: real above cutoff, negative imaginary below.
    fn beta(&self, k0: f64) -> Complex64 {
        let d = k0 * k0 * self.eps / self.nu - self.cutoff2();
        if d >= 0.0 { Complex64::new(d.sqrt(), 0.0) } else { Complex64::new(0.0, -(-d).sqrt()) }
    }
}

/// The faces of a boundary condition's set: each with its tetrahedron and its corners there.
fn faces_of(
    model: &Model,
    resolved: &Resolved,
    name: &str,
    target: &fieldcraft_model::Target,
    tets: &BTreeMap<u32, usize>,
    all: &[Tet],
) -> Result<Vec<Face>> {
    let set = target
        .set()
        .and_then(|s| resolved.sets.get(s))
        .ok_or_else(|| Error::Invalid(format!("boundary condition `{name}`: its set is not resolved")))?;
    let mut out = Vec::new();
    for f in &set.faces {
        let nodes = model
            .face_nodes(*f)
            .ok_or_else(|| Error::Invalid(format!("boundary condition `{name}`: element {} has no face {}", f.element, f.face)))?;
        let Some(&t) = tets.get(&f.element) else {
            return Err(Error::Invalid(format!(
                "boundary condition `{name}`: element {} face {} is on no tetrahedron of a section",
                f.element, f.face
            )));
        };
        let tet = all.get(t).ok_or_else(|| Error::Internal("a tetrahedron out of range".into()))?;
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

/// A port's rectangle and medium from its faces.
fn port(number: u32, name: &str, faces: Vec<Face>, tets: &[Tet], elements: &[EdgeTet]) -> Result<Port> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut area = 0.0;
    let mut medium: Option<(f64, f64)> = None;
    for face in &faces {
        let (Some(t), Some(e)) = (tets.get(face.tet), elements.get(face.tet)) else {
            return Err(Error::Internal("a port face's element out of range".into()));
        };
        let g = geometry(e, face, t.label)?;
        let corners = e.corners();
        for k in face.corners {
            if let Some(p) = corners.get(k) {
                lo = [0, 1, 2].map(|d| lo[d].min(p[d]));
                hi = [0, 1, 2].map(|d| hi[d].max(p[d]));
            }
        }
        area += g.area;
        match medium {
            Some((nu, eps)) if nu != t.nu || eps != t.eps => {
                return Err(Error::NotSupported(format!("port `{name}`: more than one material behind its faces (homogeneous ports only, for now)")));
            }
            _ => medium = Some((t.nu, t.eps)),
        }
    }
    let Some((nu, eps)) = medium else {
        return Err(Error::Invalid(format!("port `{name}`: its set has no faces")));
    };
    // The plane: the axis along which the faces have no extent, to the module's tolerance.
    let extent = [0, 1, 2].map(|d| hi[d] - lo[d]);
    let size = extent.iter().copied().fold(0.0, f64::max);
    let Some(axis) = (0..3).find(|d| extent.get(*d).is_some_and(|t| *t <= TOLERANCE * size)) else {
        return Err(Error::NotSupported(format!(
            "port `{name}`: its faces do not lie in one plane normal to a coordinate axis (rectangular ports in the axis planes only, for now)"
        )));
    };
    let others: Vec<usize> = (0..3).filter(|d| *d != axis).collect();
    let [u, v] = others[..] else { return Err(Error::Internal("axes".into())) };
    let (eu, ev) = (extent.get(u).copied().unwrap_or(0.0), extent.get(v).copied().unwrap_or(0.0));
    if !((area - eu * ev).abs() <= TOLERANCE * eu * ev && eu > 0.0 && ev > 0.0) {
        return Err(Error::NotSupported(format!(
            "port `{name}`: its faces do not fill the rectangle of their extent (rectangular ports only, for now)"
        )));
    }
    // The area alone cannot see a gap that an overlap fills: the faces must also join edge to
    // edge, each edge on one or two of them, and an edge on one only lies on the rectangle's rim.
    let mut edges: BTreeMap<[u32; 2], (u32, [Vec3; 2])> = BTreeMap::new();
    for face in &faces {
        let (Some(t), Some(e)) = (tets.get(face.tet), elements.get(face.tet)) else { continue };
        let mut labels = t.corners;
        labels.sort_unstable();
        let corners = e.corners();
        let at = |k: usize| (labels.get(k).copied().unwrap_or(0), corners.get(k).copied().unwrap_or_default());
        let [a, b, c] = face.corners.map(at);
        for (p, q) in [(a, b), (b, c), (a, c)] {
            let key = if p.0 < q.0 { [p.0, q.0] } else { [q.0, p.0] };
            edges.entry(key).or_insert((0, [p.1, q.1])).0 += 1;
        }
    }
    let sides = [(u, lo), (u, hi), (v, lo), (v, hi)].map(|(d, bound)| (d, bound.get(d).copied().unwrap_or(0.0)));
    let on = |x: Vec3, (d, bound): (usize, f64)| x.get(d).is_some_and(|c| (c - bound).abs() <= TOLERANCE * size);
    for (count, [p, q]) in edges.values() {
        let on_rim = sides.iter().any(|side| on(*p, *side) && on(*q, *side));
        if *count > 2 || (*count == 1 && !on_rim) {
            return Err(Error::NotSupported(format!(
                "port `{name}`: its faces overlap or leave a gap (an edge on {count} of them inside the rectangle); a port's faces tile its rectangle"
            )));
        }
    }
    if (eu - ev).abs() <= TOLERANCE * size {
        return Err(Error::NotSupported(format!(
            "port `{name}`: a square port's TE₁₀ and TE₀₁ have one cutoff, and a single-mode port cannot tell them apart"
        )));
    }
    // TE₁₀: the field along the narrow side, varying across the broad one.
    let (across, along, width, height) = if eu >= ev { (u, v, eu, ev) } else { (v, u, ev, eu) };
    let start = lo.get(across).copied().unwrap_or(0.0);
    Ok(Port { number, faces, across, along, start, width, height, nu, eps })
}

/// Rows of a sum: each row of `a` with `extra`'s entries (sorted by column) merged in.
fn merged(a: &Csr<Complex64>, extra: &BTreeMap<usize, Vec<(usize, Complex64)>>) -> Csr<Complex64> {
    let (mut ptr, mut idx, mut val) = (vec![0], Vec::with_capacity(a.idx.len()), Vec::with_capacity(a.val.len()));
    for r in 0..a.n {
        let (cols, vals) = a.row(r);
        let more = extra.get(&r).map(Vec::as_slice).unwrap_or_default();
        let (mut i, mut j) = (0, 0);
        loop {
            let left = cols.get(i).zip(vals.get(i));
            let right = more.get(j);
            match (left, right) {
                (Some((c, v)), Some((d, w))) if c == d => {
                    idx.push(*c);
                    val.push(*v + *w);
                    i += 1;
                    j += 1;
                }
                (Some((c, v)), Some((d, _))) if c < d => {
                    idx.push(*c);
                    val.push(*v);
                    i += 1;
                }
                (Some((c, v)), None) => {
                    idx.push(*c);
                    val.push(*v);
                    i += 1;
                }
                (_, Some((d, w))) => {
                    idx.push(*d);
                    val.push(*w);
                    j += 1;
                }
                (None, None) => break,
            }
        }
        ptr.push(idx.len());
    }
    Csr { n: a.n, ptr, idx, val }
}

/// The field of one frequency of the sweep: for each port driven in turn (a = 1, the others
/// matched), the coefficients of E on the whole layout, held unknowns 0, as (real, imaginary).
/// The layout is the one [`declare`] builds over the step's tetrahedra in label order, so a
/// caller that builds it the same way reads the coefficients by its slots.
#[derive(Debug, Clone, PartialEq)]
pub struct DrivenField {
    /// Frequency, Hz.
    pub frequency: f64,
    /// `fields[p]`: the field with port p driven, ports in [`DrivenResult::ports`]' order.
    pub fields: Vec<Vec<Complex64>>,
}

/// The S-matrix of the model's driven step (`step`, or its only one) over its sweep.
pub fn solve_driven(model: &Model, step: Option<&str>, limits: &Limits) -> Result<DrivenResult> {
    sweep(model, step, limits, false).map(|(r, _)| r)
}

/// [`solve_driven`] with the field of every frequency (for what samples E and H from the edge
/// coefficients, such as a far-field transformation). The fields are ports × layout unknowns
/// complex values per frequency; together they count against the factor's cap, two entries a
/// value, and a sweep beyond it is refused.
pub fn solve_driven_fields(model: &Model, step: Option<&str>, limits: &Limits) -> Result<(DrivenResult, Vec<DrivenField>)> {
    sweep(model, step, limits, true)
}

fn sweep(model: &Model, step: Option<&str>, limits: &Limits, keep_fields: bool) -> Result<(DrivenResult, Vec<DrivenField>)> {
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Driven { .. }), "driven")?;
    let Procedure::Driven { start_hz, stop_hz, points, order } = step.procedure else {
        return Err(Error::Invalid(format!("step `{}` is a {} step, not a driven one", step.name, step.procedure.name())));
    };
    step.procedure.validate()?;
    let degree = order;
    let order = match degree {
        1 => Order::One,
        2 => Order::Two,
        d => return Err(Error::Invalid(format!("edge elements are of order 1 or 2, got {d}"))),
    };
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).collect();
    let tets = tetrahedra(model, &resolved, &mut warnings)?;
    if tets.is_empty() {
        return Err(Error::Invalid("the model has no tetrahedra for the field".into()));
    }
    let corners: BTreeMap<u32, [u32; 4]> = tets.iter().map(|t| (t.label, t.corners)).collect();
    let walls = walls(model, &resolved, &step.boundary_conditions, &corners, false)?;
    let index: BTreeMap<u32, usize> = tets.iter().enumerate().map(|(i, t)| (t.label, i)).collect();
    let xyz = |l: u32| model.nodes().get(&l).map(|n| n.xyz).unwrap_or_default();
    // The layout first: its size is checked before any element's basis is built.
    let mut builder = DofLayout::builder();
    for t in &tets {
        declare(&mut builder, t.corners, order).map_err(|e| Error::Element { label: t.label, source: e })?;
    }
    let layout = builder.build();
    if layout.dofs() > limits.max_dofs {
        return Err(Error::Limit(format!("the model has {} unknowns; the limit is {}", layout.dofs(), limits.max_dofs)));
    }
    let elements: Vec<EdgeTet> = tets
        .iter()
        .map(|t| EdgeTet::of_labels(order, t.corners.map(xyz), t.corners).map(|(e, _)| e).map_err(|e| Error::Element { label: t.label, source: e }))
        .collect::<Result<_>>()?;

    // The ports, by number. A port's faces are on the model's boundary (a triangle of one
    // tetrahedron only: inside, the mode would not leave the model there), no face is two
    // ports', and none is a conductor's.
    let mut sides: BTreeMap<[u32; 3], u32> = BTreeMap::new();
    for t in &tets {
        let [a, b, c, d] = t.corners;
        for mut f in [[a, b, c], [a, b, d], [a, c, d], [b, c, d]] {
            f.sort_unstable();
            *sides.entry(f).or_default() += 1;
        }
    }
    let mut taken: BTreeMap<[u32; 3], u32> = BTreeMap::new();
    // A wall's faces: a port face on one would be part wall, part aperture.
    let lossy: BTreeSet<[u32; 3]> = walls.lossy.iter().map(|f| f.nodes).collect();
    let mut ports: Vec<Port> = Vec::new();
    for name in &step.boundary_conditions {
        if let Some(BoundaryCondition::WaveguidePort { target, port: number }) = model.boundary_condition(name) {
            if ports.iter().any(|p| p.number == *number) {
                return Err(Error::Invalid(format!("port {number} is given twice (boundary condition `{name}`)")));
            }
            let faces = faces_of(model, &resolved, name, target, &index, &tets)?;
            for face in &faces {
                let key = tets.get(face.tet).map(|t| {
                    let mut sorted = t.corners;
                    sorted.sort_unstable();
                    let mut key = face.corners.map(|k| sorted.get(k).copied().unwrap_or(0));
                    key.sort_unstable();
                    key
                });
                let Some(key) = key else { return Err(Error::Internal("a port face's element out of range".into())) };
                if sides.get(&key).copied().unwrap_or(0) != 1 {
                    return Err(Error::Invalid(format!(
                        "port `{name}`: element faces inside the model (on two tetrahedra); a port is a face of the model's boundary"
                    )));
                }
                if walls.faces.contains(&key) || lossy.contains(&key) {
                    return Err(Error::Invalid(format!(
                        "port `{name}`: a face of it is also a conductor's; a port's faces are its aperture alone (edges on its rim may be shared)"
                    )));
                }
                if let Some(other) = taken.insert(key, *number) {
                    return Err(Error::Invalid(format!("ports {other} and {number} share a face (boundary condition `{name}`)")));
                }
            }
            ports.push(port(*number, name, faces, &tets, &elements)?);
        }
    }
    ports.sort_by_key(|p| p.number);
    if ports.is_empty() {
        return Err(Error::Invalid(format!("step `{}` has no waveguide port to drive it", step.name)));
    }

    // The volume matrices, as the cavity step builds them.
    let element_slots: Vec<Vec<usize>> = tets
        .iter()
        .map(|t| slots(&layout, t.corners, order).ok_or_else(|| Error::Internal(format!("element {}: an edge the layout lacks", t.label))))
        .collect::<Result<_>>()?;
    let graph = NodeGraph::new(layout.slots(), element_slots.iter());
    let (mut k, mut m) = (graph.zero_matrix(&layout), graph.zero_matrix(&layout));
    for ((t, s), e) in tets.iter().zip(&element_slots).zip(&elements) {
        fieldcraft_model::progress::check()?;
        let element_error = |source| Error::Element { label: t.label, source };
        add_block(&mut k, &layout, s, order.kinds(), &e.curl_curl([t.nu; 3]).map_err(element_error)?.data)?;
        add_block(&mut m, &layout, s, order.kinds(), &e.mass([t.eps; 3]).map_err(element_error)?.data)?;
    }

    // The conductors' face matrices, one per metal (σ, μ_c), in the order the walls list them:
    // only the entries the faces touch, summed by (row, column) of the layout.
    let mut metals: Vec<((f64, f64), BTreeMap<(usize, usize), f64>)> = Vec::new();
    for LossyFace { element, nodes, conductivity, permeability } in &walls.lossy {
        fieldcraft_model::progress::check()?;
        let t =
            index.get(element).copied().ok_or_else(|| Error::Internal(format!("conductor face on element {element}, which is no tetrahedron")))?;
        let (Some(tet), Some(e), Some(s)) = (tets.get(t), elements.get(t), element_slots.get(t)) else {
            return Err(Error::Internal(format!("element {element}: out of range")));
        };
        let mut sorted = tet.corners;
        sorted.sort_unstable();
        let [Some(a), Some(b), Some(c)] = nodes.map(|n| sorted.iter().position(|x| *x == n)) else {
            return Err(Error::Internal(format!("element {element}: a conductor face is not one of its faces")));
        };
        let g = geometry(e, &Face { tet: t, corners: [a, b, c] }, *element)?;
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
        let key = (*conductivity, *permeability);
        let at = match metals.iter().position(|(m, _)| *m == key) {
            Some(at) => at,
            None => {
                metals.push((key, BTreeMap::new()));
                metals.len() - 1
            }
        };
        let dofs = layout.element_dofs(s, order.kinds()).unwrap_or_default();
        if let Some((_, b)) = metals.get_mut(at) {
            for (i, di) in dofs.iter().enumerate() {
                for (jj, dj) in dofs.iter().enumerate() {
                    let v = block.get(i * width + jj).copied().unwrap_or(0.0);
                    if v != 0.0 {
                        *b.entry((*di, *dj)).or_default() += v;
                    }
                }
            }
        }
    }

    // Each port's projection c_p,i = ∫ e_p · W_i dS on the layout's unknowns.
    let mut projections: Vec<BTreeMap<usize, f64>> = Vec::new();
    for p in &ports {
        let mut c: BTreeMap<usize, f64> = BTreeMap::new();
        for face in &p.faces {
            let (Some(t), Some(e), Some(s)) = (tets.get(face.tet), elements.get(face.tet), element_slots.get(face.tet)) else {
                return Err(Error::Internal("a port face's element out of range".into()));
            };
            let g = geometry(e, face, t.label)?;
            let dofs = layout.element_dofs(s, order.kinds()).unwrap_or_default();
            for (l, x, w) in &g.points {
                let mode = p.mode(*x);
                for (d, v) in dofs.iter().zip(e.values(*l)) {
                    *c.entry(*d).or_default() += w * g.area * dot(mode, v);
                }
            }
        }
        projections.push(c);
    }

    // The free unknowns in a fill-reducing order: all but the perfect conductors' faces.
    let centre = |ls: &[u32]| {
        let w = 1.0 / ls.len() as f64;
        ls.iter().fold([0.0; 3], |p, l| [0, 1, 2].map(|a| p[a] + w * xyz(*l)[a]))
    };
    let slot_points: Vec<Vec3> = (0..layout.slots())
        .map(|s| match layout.entity(s) {
            Some(Entity::Edge(e)) => centre(&e),
            Some(Entity::Face(f)) => centre(&f),
            Some(Entity::Node(l) | Entity::Point(l)) => xyz(l),
            None => [0.0; 3],
        })
        .collect();
    let held = |s: usize| match layout.entity(s) {
        Some(Entity::Edge(e)) => walls.edges.contains(&e),
        Some(Entity::Face(f)) => walls.faces.contains(&f),
        _ => true,
    };
    let free: Vec<usize> =
        fill_reducing_order(&slot_points, &graph.adjacency).into_iter().filter(|s| !held(*s)).flat_map(|s| layout.range(s)).collect();
    if free.is_empty() {
        return Err(Error::Invalid("every edge lies on a perfect conductor; there is no field".into()));
    }
    let kf = restrict(&k, &free);
    drop(k);
    let mf = restrict(&m, &free);
    drop(m);
    let mut row_of: BTreeMap<usize, usize> = BTreeMap::new();
    for (r, d) in free.iter().enumerate() {
        row_of.insert(*d, r);
    }
    let metals: Vec<((f64, f64), Vec<(usize, usize, f64)>)> = metals
        .into_iter()
        .map(|(key, b)| (key, b.into_iter().filter_map(|((i, jj), v)| Some((*row_of.get(&i)?, *row_of.get(&jj)?, v))).collect()))
        .collect();
    let projections: Vec<Vec<(usize, f64)>> = projections
        .iter()
        .map(|c| {
            let mut out: Vec<(usize, f64)> = c.iter().filter(|(_, v)| **v != 0.0).filter_map(|(d, v)| Some((*row_of.get(d)?, *v))).collect();
            out.sort_unstable_by_key(|e| e.0);
            out
        })
        .collect();
    for (p, c) in ports.iter().zip(&projections) {
        if c.is_empty() {
            return Err(Error::Invalid(format!("port {}: its mode reaches no free unknown (are its faces on a perfect conductor?)", p.number)));
        }
    }
    // Every point keeps its ports × ports S-matrix (16 bytes an entry, two of the cap's units).
    let s_entries = (points as usize).saturating_mul(ports.len()).saturating_mul(ports.len()).saturating_mul(2);
    if s_entries > limits.max_factor_entries {
        return Err(Error::Limit(format!(
            "the sweep's S-matrices ({} frequencies × {} × {} ports) exceed the factor's limit of {}",
            points as usize,
            ports.len(),
            ports.len(),
            limits.max_factor_entries
        )));
    }
    // The ports' dense blocks against the factor's cap (the module's **Size**). The cap counts
    // factor entries of 8 bytes; a dense entry is held three times before the factor checks
    // its own size, at 24 bytes each (a column index and a complex value: the list of port
    // entries, the merged matrix and its upper columns), so it counts as 9.
    let dense: usize = projections.iter().map(|c| c.len().saturating_mul(c.len())).fold(0, usize::saturating_add);
    if dense.saturating_mul(DENSE_WEIGHT) > limits.max_factor_entries {
        return Err(Error::Limit(format!(
            "the ports' dense blocks hold {dense} entries, which with their copies exceed the factor's limit of {}; mesh the port faces coarser",
            limits.max_factor_entries
        )));
    }
    // Each port's complex right-hand side (16 bytes a value, two factor entries) beside the
    // factor, against the same cap.
    if ports.len().saturating_mul(free.len()).saturating_mul(2) > limits.max_factor_entries {
        return Err(Error::Limit(format!(
            "{} ports' right-hand sides over {} unknowns exceed the factor's limit of {}",
            ports.len(),
            free.len(),
            limits.max_factor_entries
        )));
    }

    // The sweep.
    let frequencies: Vec<f64> = (0..points)
        .map(|i| match i {
            0 => start_hz,
            // The last one is the stop frequency as given, not as the interpolation rounds it.
            i if i + 1 == points => stop_hz,
            i => start_hz + (stop_hz - start_hz) * f64::from(i) / f64::from(points - 1),
        })
        .collect();
    let eta0 = VACUUM_PERMEABILITY * SPEED_OF_LIGHT;
    let j = Complex64::new(0.0, 1.0);
    if keep_fields {
        let values = frequencies.len().saturating_mul(ports.len()).saturating_mul(layout.dofs()).saturating_mul(2);
        if values > limits.max_factor_entries {
            return Err(Error::Limit(format!(
                "the sweep's fields ({} frequencies × {} ports × {} unknowns) exceed the factor's limit of {}",
                frequencies.len(),
                ports.len(),
                layout.dofs(),
                limits.max_factor_entries
            )));
        }
    }
    let mut fields: Vec<DrivenField> = Vec::new();
    let mut out = Vec::with_capacity(frequencies.len());
    let mut factor_entries = 0;
    let (mut evanescent, mut multimode): (BTreeSet<u32>, BTreeSet<u32>) = (BTreeSet::new(), BTreeSet::new());
    for f in frequencies {
        fieldcraft_model::progress::check()?;
        let omega = 2.0 * std::f64::consts::PI * f;
        let k0 = omega / SPEED_OF_LIGHT;
        let mut a: Csr<Complex64> = kf.add_scaled(-k0 * k0, &mf)?.map_values(|v| Complex64::new(v, 0.0));
        for ((sigma, mu_c), b) in &metals {
            let rs = (omega * VACUUM_PERMEABILITY * mu_c / (2.0 * sigma)).sqrt();
            let coefficient = j * k0 * eta0 / Complex64::new(rs, rs);
            for (row, col, v) in b {
                add_entry(&mut a, *row, *col, coefficient * *v)?;
            }
        }
        for p in &ports {
            let k2 = k0 * k0 * p.eps / p.nu;
            if (k2 - p.cutoff2()).abs() <= TOLERANCE * p.cutoff2() {
                return Err(Error::Invalid(format!(
                    "{f} Hz is port {}'s cutoff: its mode carries no power there (β = 0); leave it out of the sweep",
                    p.number
                )));
            }
            if k2 > p.next_cutoff2() {
                multimode.insert(p.number);
            }
        }
        let betas: Vec<Complex64> = ports.iter().map(|p| p.beta(k0)).collect();
        let mut extra: BTreeMap<usize, Vec<(usize, Complex64)>> = BTreeMap::new();
        for ((p, c), beta) in ports.iter().zip(&projections).zip(&betas) {
            if beta.im != 0.0 {
                evanescent.insert(p.number);
            }
            let coefficient = j * beta * p.nu;
            for (r, cr) in c {
                let row = extra.entry(*r).or_default();
                row.extend(c.iter().map(|(s, cs)| (*s, coefficient * cr * cs)));
            }
        }
        for row in extra.values_mut() {
            row.sort_by_key(|e| e.0);
            row.dedup_by(|later, kept| {
                if later.0 == kept.0 {
                    kept.1 += later.1;
                    true
                } else {
                    false
                }
            });
        }
        let a = merged(&a, &extra);
        // A complex value is 16 bytes, two of the cap's 8-byte entries: the factor gets half the
        // cap, and a refusal reports the cap as given.
        let factor = LdltFactor::<Complex64>::new(&UpperColumns::from_symmetric(&a), limits.max_factor_entries / 2).map_err(|e| match e {
            FactorError::TooLarge { entries, .. } => {
                factor_error(FactorError::TooLarge { entries: entries.saturating_mul(2), limit: limits.max_factor_entries })
            }
            e => factor_error(e),
        })?;
        factor_entries = factor_entries.max(factor.entries());
        // Each port driven with a = 1.
        let mut rhs: Vec<Vec<Complex64>> = ports
            .iter()
            .zip(&projections)
            .zip(&betas)
            .map(|((p, c), beta)| {
                let mut b = vec![Complex64::new(0.0, 0.0); a.n];
                for (r, cr) in c {
                    if let Some(x) = b.get_mut(*r) {
                        *x = 2.0 * j * beta * p.nu * cr;
                    }
                }
                b
            })
            .collect();
        {
            let mut views: Vec<&mut [Complex64]> = rhs.iter_mut().map(Vec::as_mut_slice).collect();
            factor.solve_many(&mut views)?;
        }
        let impedance: Vec<Complex64> =
            ports.iter().zip(&betas).map(|(p, beta)| Complex64::new(omega * VACUUM_PERMEABILITY / p.nu, 0.0) / beta).collect();
        let mut s = vec![vec![[0.0; 2]; ports.len()]; ports.len()];
        for (pi, x) in rhs.iter().enumerate() {
            for (qi, c) in projections.iter().enumerate() {
                // cᵀ x, transposed, never conjugated.
                let projected: Complex64 = c.iter().map(|(r, v)| x.get(*r).copied().unwrap_or_default() * *v).sum();
                let b = projected - if qi == pi { Complex64::new(1.0, 0.0) } else { Complex64::new(0.0, 0.0) };
                let (Some(zp), Some(zq)) = (impedance.get(pi), impedance.get(qi)) else { continue };
                let sqp = b * zp.sqrt() / zq.sqrt();
                if !(sqp.re.is_finite() && sqp.im.is_finite()) {
                    return Err(Error::Singular(format!("S{}{} at {f} Hz is not finite: the model resonates without loss there", qi + 1, pi + 1)));
                }
                if let Some(cell) = s.get_mut(qi).and_then(|row| row.get_mut(pi)) {
                    *cell = [sqp.re, sqp.im];
                }
            }
        }
        let propagating: Vec<bool> = betas.iter().map(|b| b.im == 0.0).collect();
        let absorbed = (0..ports.len())
            .map(|pi| {
                propagating.get(pi).copied().unwrap_or(false).then(|| {
                    let out: f64 =
                        s.iter().zip(&propagating).filter(|(_, p)| **p).filter_map(|(row, _)| row.get(pi)).map(|[re, im]| re * re + im * im).sum();
                    1.0 - out
                })
            })
            .collect();
        out.push(DrivenPoint { frequency: f, s, beta: betas.iter().map(|b| [b.re, b.im]).collect(), absorbed });
        if keep_fields {
            // From the free unknowns back to the whole layout, the held ones 0.
            let whole = rhs
                .iter()
                .map(|x| {
                    let mut e = vec![Complex64::new(0.0, 0.0); layout.dofs()];
                    for (d, v) in free.iter().zip(x) {
                        if let Some(slot) = e.get_mut(*d) {
                            *slot = *v;
                        }
                    }
                    e
                })
                .collect();
            fields.push(DrivenField { frequency: f, fields: whole });
        }
    }
    for number in evanescent {
        warnings.push(format!("port {number}'s mode is below cutoff at some frequencies of the sweep; S there is no power ratio"));
    }
    for number in multimode {
        warnings.push(format!(
            "port {number} carries more than TE₁₀ above its next mode's cutoff, at some frequencies of the sweep; the port absorbs TE₁₀ alone, so S there is wrong"
        ));
    }
    let modes = ports
        .iter()
        .map(|p| PortMode {
            port: p.number,
            mode: "TE10".into(),
            width: p.width,
            height: p.height,
            cutoff: p.hz(p.cutoff2()),
            next_cutoff: p.hz(p.next_cutoff2()),
        })
        .collect();
    let stats = Stats { dofs: layout.dofs(), equations: free.len(), factor_entries, lanczos_vectors: 0 };
    Ok((DrivenResult { step: step.name.clone(), ports: modes, points: out, order: degree, stats, warnings }, fields))
}
