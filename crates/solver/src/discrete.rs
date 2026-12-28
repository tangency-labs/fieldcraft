//! Point masses, rotary inertia, springs and dashpots in the implicit system.
//!
//! The model resolves each definition to its nodes ([`fieldcraft_model::Resolved::masses`] and
//! `springs`); here each copy is turned into global degrees of freedom and its matrix:
//!
//! - a point mass adds m_x, m_y, m_z on the node's translations and its inertia tensor J (3 × 3,
//!   off-diagonal products included) on its rotations, the same in the consistent and the lumped
//!   mass matrix;
//! - a spring with stiffness k and unit direction coefficients c on each end's six degrees of
//!   freedom adds k c cᵀ to each end and −k c cᵀ between them (Cook, Malkus, Plesha, Witt 2002,
//!   §2.2): the elongation is cᵀ(u_second − u_first);
//! - a dashpot has the same form on velocities; static and frequency steps have no velocities, so
//!   they ignore dashpots with a warning (damping enters dynamic and harmonic steps);
//! - a connector travel stop adds zero force and zero stiffness inside `[min, max]` and penalty
//!   force `k (q − bound)` with tangent stiffness `k` outside. Once the active set chatters
//!   (`crate::contact::CHATTER_LIMIT`), [`Discrete::evaluate_stops`] reuses the tangent-only
//!   grazing band (`crate::contact::ENGAGED_BAND`, see [`crate::contact`]) scaled by the
//!   clearance span or observed travel `|q|`: the force inside `[min, max]` stays exact zero while
//!   the tangent keeps `k` near the boundary so Newton does not flip between open and closed at
//!   zero force.
//!
//! What each copy needs at its nodes ([`needs`]) goes into the mesh's [`fieldcraft_fem::DofLayout`]
//! like an element's declared kinds; [`dof_of`] then finds its unknowns there.

use fieldcraft_fem::{DofKind, DofSet};
use fieldcraft_model::connector::axis_zero;
use fieldcraft_model::{Resolved, ResolvedConnector, ResolvedSpring};

use crate::constraints::lever_zero;
use crate::sparse::{Csr, add_entry};
use crate::system::Mesh;
use crate::{Error, Result};

/// A point mass on global degrees of freedom.
#[derive(Debug, Clone, PartialEq)]
pub struct MassAt {
    pub name: String,
    /// Translations along X, Y, Z: (degree of freedom, mass).
    pub translations: Vec<(usize, f64)>,
    /// The rotations (axis 0–2, degree of freedom) and the inertia tensor on their axes (empty
    /// without inertia; the rotation about Z alone in a 2D model).
    pub rotations: Vec<(usize, usize)>,
    pub inertia: [[f64; 3]; 3],
}

/// A spring, dashpot or elastic/damped connector component on global degrees of freedom: the
/// relative motion is Σ c u over `terms`, whose coefficients are the direction's on the second
/// end and their negatives on the first.
#[derive(Debug, Clone, PartialEq)]
pub struct SpringAt {
    pub name: String,
    pub dashpot: bool,
    pub connector: bool,
    /// Connected to the ground (one end only).
    pub grounded: bool,
    pub terms: Vec<(usize, f64)>,
    pub value: f64,
}

/// Full 6 × 6 symmetric positive-semidefinite stiffness matrix of a connector, expressed on
/// the global degrees of freedom of its six local relative motions.
#[derive(Debug, Clone, PartialEq)]
pub struct ConnectorMatrix {
    pub name: String,
    pub grounded: bool,
    pub terms: [Vec<(usize, f64)>; 6],
    pub matrix: [[f64; 6]; 6],
}

/// Travel stop on one local relative DOF of a connector: zero force and stiffness inside
/// `[min, max]`, constant penalty/contact stiffness outside.
#[derive(Debug, Clone, PartialEq)]
pub struct StopAt {
    pub name: String,
    pub grounded: bool,
    pub terms: Vec<(usize, f64)>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub stiffness: f64,
}

/// Every discrete element of the model on the mesh's degrees of freedom.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Discrete {
    pub masses: Vec<MassAt>,
    pub springs: Vec<SpringAt>,
    pub matrices: Vec<ConnectorMatrix>,
    pub stops: Vec<StopAt>,
}

/// The kinds each discrete copy needs at the labels it acts on: translations for a mass,
/// rotations for an inertia, translations or rotations for a spring or dashpot. A 2D model's
/// are X and Y (and Z, the hoop one, with twist), and the rotation about Z alone.
pub fn needs(resolved: &Resolved, planar: bool) -> impl Iterator<Item = (u32, DofSet)> + '_ {
    let translations = crate::system::translation_kinds(planar, resolved.twist);
    let rotations = crate::system::rotation_kinds(planar);
    let masses = resolved.masses.iter().flat_map(move |m| {
        let mass = m.mass.iter().any(|c| *c != 0.0).then_some((m.node, translations));
        let inertia = m.inertia.iter().any(|c| *c != 0.0).then_some((m.node, rotations));
        mass.into_iter().chain(inertia)
    });
    // A node of a 3D model moves in all three directions (a spring along X does not take Y and
    // Z away), so a spring asks for every translation, or every rotation.
    let springs = resolved.springs.iter().flat_map(move |s| {
        let kinds = if s.direction.is_rotational() { rotations } else { translations };
        std::iter::once((s.first, kinds)).chain(s.second.map(|b| (b, kinds)))
    });
    let connectors = resolved.connectors.iter().flat_map(move |c| {
        let kinds = if c.needs_rotations() { translations.union(rotations) } else { translations };
        std::iter::once((c.first, kinds)).chain(c.second.map(|b| (b, kinds)))
    });
    masses.chain(springs).chain(connectors)
}

/// The global degree of freedom of direction `d` (0–2 translations, 3–5 rotations) of a node or
/// reference point label, or `None` when the node has no such direction.
pub fn dof_of(mesh: &Mesh, label: u32, d: usize) -> Option<usize> {
    mesh.layout.dof(mesh.layout.slot(label)?, DofKind::from_direction(d)?)
}

fn label_xyz(mesh: &Mesh, label: u32) -> Option<[f64; 3]> {
    let slot = mesh.layout.slot(label)?;
    if slot < mesh.labels.len() { mesh.xyz.get(slot).copied() } else { mesh.points.get(slot - mesh.labels.len()).map(|p| p.xyz) }
}

fn missing(what: &str, name: &str, label: u32, d: usize) -> Error {
    let direction = DofKind::from_direction(d).map_or("?", DofKind::describe);
    Error::Invalid(format!("{what} `{name}`: node {label} has no degree of freedom in {direction}"))
}

/// The spring's terms at one end, with the direction's coefficients times `sign`.
fn ends(mesh: &Mesh, s: &ResolvedSpring, label: u32, sign: f64) -> Result<Vec<(usize, f64)>> {
    s.direction
        .coefficients()
        .iter()
        .enumerate()
        .filter(|(_, c)| **c != 0.0)
        .map(|(d, c)| dof_of(mesh, label, d).map(|dof| (dof, sign * c)).ok_or_else(|| missing(s.kind(), &s.name, label, d)))
        .collect()
}

/// The connector terms at one end for local component `comp` (0..3 translations, 3..6 rotations).
fn connector_end(mesh: &Mesh, c: &ResolvedConnector, label: u32, comp: usize, sign: f64) -> Result<Vec<(usize, f64)>> {
    let rot = comp >= 3;
    let axis = c.frame[comp % 3];
    let offset = if rot { 3 } else { 0 };
    let mut terms = Vec::with_capacity(3);
    for (k, v) in axis.into_iter().enumerate() {
        if axis_zero(v) {
            continue;
        }
        let d = offset + k;
        let dof = dof_of(mesh, label, d).ok_or_else(|| missing("connector", &c.name, label, d))?;
        terms.push((dof, sign * v));
    }
    Ok(terms)
}

/// Global DOF coefficients of local relative motion `comp` (`0..3` translations, `3..6`
/// rotations) for connector `c`: `e_comp · (u_second - u_first - theta_first × r)` for two-point
/// joints (`second` present), or `e_comp · u_first` when grounded.
fn connector_terms(
    mesh: &Mesh,
    c: &ResolvedConnector,
    xa: Option<[f64; 3]>,
    xb: Option<[f64; 3]>,
    comp: usize,
    planar: bool,
) -> Result<Vec<(usize, f64)>> {
    let Some(b) = c.second else {
        return connector_end(mesh, c, c.first, comp, 1.0);
    };
    let mut terms = connector_end(mesh, c, c.first, comp, -1.0)?;
    terms.extend(connector_end(mesh, c, b, comp, 1.0)?);
    if comp < 3
        && c.kind != fieldcraft_model::ConnectorKind::Bushing
        && let (Some(xa), Some(xb)) = (xa, xb)
    {
        let r = [xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2]];
        let e = c.frame[comp];
        // −eᵢ · (θ × r) = −(r × eᵢ) · θ_first, matching `connector_rows`.
        let lever = [r[1] * e[2] - r[2] * e[1], r[2] * e[0] - r[0] * e[2], r[0] * e[1] - r[1] * e[0]];
        for (k, &lv) in lever.iter().enumerate() {
            if lever_zero(lv, r) || (planar && k != 2) {
                continue;
            }
            if let Some(dr) = dof_of(mesh, c.first, 3 + k) {
                terms.push((dr, -lv));
            }
        }
    }
    Ok(terms)
}

impl Discrete {
    /// The resolved discrete elements on the mesh's degrees of freedom.
    pub fn new(mesh: &Mesh, resolved: &Resolved) -> Result<Discrete> {
        let mut out = Discrete::default();
        for m in &resolved.masses {
            // The model's translations only (a 2D model's masses act in its plane).
            let planar = mesh.translation_kinds();
            let translations: Vec<(usize, f64)> = (0..3)
                .filter(|d| m.mass[*d] != 0.0 && DofKind::translation(*d).is_some_and(|k| planar.contains(k)))
                .map(|d| dof_of(mesh, m.node, d).map(|dof| (dof, m.mass[d])).ok_or_else(|| missing("point mass", &m.name, m.node, d)))
                .collect::<Result<_>>()?;
            let inertia = fieldcraft_model::discrete::inertia_matrix(m.inertia);
            let rotations = if m.inertia.iter().any(|c| *c != 0.0) {
                (3..6)
                    .filter(|d| DofKind::from_direction(*d).is_some_and(|k| mesh.rotation_kinds().contains(k)))
                    .map(|d| dof_of(mesh, m.node, d).map(|dof| (d - 3, dof)).ok_or_else(|| missing("point mass", &m.name, m.node, d)))
                    .collect::<Result<_>>()?
            } else {
                Vec::new()
            };
            out.masses.push(MassAt { name: m.name.clone(), translations, rotations, inertia });
        }
        for s in &resolved.springs {
            let mut terms = ends(mesh, s, s.first, -1.0)?;
            if let Some(b) = s.second {
                terms.extend(ends(mesh, s, b, 1.0)?);
            }
            out.springs.push(SpringAt {
                name: s.name.clone(),
                dashpot: s.dashpot,
                connector: false,
                grounded: s.second.is_none(),
                terms,
                value: s.value,
            });
        }
        let planar = mesh.theory.is_some();
        for c in &resolved.connectors {
            let xa = label_xyz(mesh, c.first);
            let xb = c.second.and_then(|b| label_xyz(mesh, b));
            if c.kind == fieldcraft_model::ConnectorKind::Bushing
                && let (Some(xa), Some(xb)) = (xa, xb)
                && !fieldcraft_model::connector::endpoints_coincide(xa, xb, mesh.coordinate_scale)
            {
                return Err(Error::Invalid(format!(
                    "connector `{}`: a two-point bushing acts directly on endpoint DOFs without a lever-arm offset and requires coincident endpoints (place the endpoints at the same point or use a grounded bushing)",
                    c.name
                )));
            }
            for comp in 0..6 {
                let k_val = c.stiffness[comp];
                let c_val = c.damping[comp];
                if k_val == 0.0 && c_val == 0.0 {
                    continue;
                }
                let terms = connector_terms(mesh, c, xa, xb, comp, planar)?;
                if k_val > 0.0 {
                    out.springs.push(SpringAt {
                        name: c.name.clone(),
                        dashpot: false,
                        connector: true,
                        grounded: c.second.is_none(),
                        terms: terms.clone(),
                        value: k_val,
                    });
                }
                if c_val > 0.0 {
                    out.springs.push(SpringAt {
                        name: c.name.clone(),
                        dashpot: true,
                        connector: true,
                        grounded: c.second.is_none(),
                        terms,
                        value: c_val,
                    });
                }
            }
            if let Some(matrix) = c.stiffness_matrix {
                let mut terms: [Vec<(usize, f64)>; 6] = Default::default();
                for (comp, row) in matrix.iter().enumerate() {
                    if row.iter().any(|&v| v != 0.0) {
                        terms[comp] = connector_terms(mesh, c, xa, xb, comp, planar)?;
                    }
                }
                out.matrices.push(ConnectorMatrix { name: c.name.clone(), grounded: c.second.is_none(), terms, matrix });
            }
            for s in &c.stops {
                let terms = connector_terms(mesh, c, xa, xb, s.component - 1, planar)?;
                out.stops.push(StopAt { name: c.name.clone(), grounded: c.second.is_none(), terms, min: s.min, max: s.max, stiffness: s.stiffness });
            }
        }
        Ok(out)
    }

    /// The groups of degrees of freedom each element couples, for the matrix pattern.
    pub fn couplings(&self) -> impl Iterator<Item = Vec<usize>> + '_ {
        let masses = self.masses.iter().map(|m| m.translations.iter().map(|t| t.0).chain(m.rotations.iter().map(|r| r.1)).collect());
        let springs = self.springs.iter().map(|s| s.terms.iter().map(|t| t.0).collect());
        let matrices = self.matrices.iter().map(|m| m.terms.iter().flatten().map(|t| t.0).collect());
        let stops = self.stops.iter().map(|s| s.terms.iter().map(|t| t.0).collect());
        masses.chain(springs).chain(matrices).chain(stops)
    }

    /// Every degree of freedom a discrete element acts on.
    pub fn dofs(&self) -> impl Iterator<Item = usize> + '_ {
        self.couplings().flatten()
    }

    /// Whether any spring or elastic connector adds stiffness.
    pub fn has_stiffness(&self) -> bool {
        self.springs.iter().any(|s| !s.dashpot) || !self.matrices.is_empty()
    }

    /// Names of the dashpots, which static and frequency steps ignore.
    pub fn dashpots(&self) -> Vec<&str> {
        let mut names: Vec<&str> = self.springs.iter().filter(|s| s.dashpot && !s.connector).map(|s| s.name.as_str()).collect();
        names.dedup();
        names
    }

    /// Names of connectors with viscous damping, which static and frequency steps ignore.
    pub fn damped_connectors(&self) -> Vec<&str> {
        let mut names: Vec<&str> = self.springs.iter().filter(|s| s.dashpot && s.connector).map(|s| s.name.as_str()).collect();
        names.dedup();
        names
    }

    /// Add the springs' and elastic connectors' stiffness.
    pub fn add_stiffness(&self, k: &mut Csr) -> Result<()> {
        for s in self.springs.iter().filter(|s| !s.dashpot) {
            for (i, ci) in &s.terms {
                for (j, cj) in &s.terms {
                    add_entry(k, *i, *j, s.value * ci * cj)?;
                }
            }
        }
        for mat in &self.matrices {
            for (a, row) in mat.matrix.iter().enumerate() {
                for (b, &k_ab) in row.iter().enumerate() {
                    if k_ab == 0.0 {
                        continue;
                    }
                    for (i, ci) in &mat.terms[a] {
                        for (j, cj) in &mat.terms[b] {
                            add_entry(k, *i, *j, k_ab * ci * cj)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Add the internal force and tangent stiffness of any active connector travel stops, and
    /// return the active state (`0` = open, `1` = lower bound, `2` = upper bound) and absolute
    /// relative travel `|q|` per stop.
    ///
    /// When `band > 0.0`, `motion_scale` must carry one observed motion scale per stop (the
    /// maximum `|q|` seen so far); for stops whose clearance bounds give no positive span (e.g.
    /// zero-gap `[0, 0]` or a one-sided stop at `0`), the grazing tangent band scales with
    /// `max(motion_scale[i], |q|)` and disables itself (`margin = 0`) when both bound and motion
    /// are zero.
    pub fn evaluate_stops(
        &self,
        u: &[f64],
        band: f64,
        motion_scale: &[f64],
        mut k: Option<&mut Csr>,
        internal: &mut [f64],
    ) -> Result<(Vec<u8>, Vec<f64>)> {
        if band > 0.0 && motion_scale.len() != self.stops.len() {
            return Err(Error::Internal(format!(
                "connector stop motion scale count {} does not match {} stop(s)",
                motion_scale.len(),
                self.stops.len()
            )));
        }
        let mut states = Vec::with_capacity(self.stops.len());
        let mut motions = Vec::with_capacity(self.stops.len());
        for (idx, s) in self.stops.iter().enumerate() {
            let mut q = 0.0;
            for &(d, c) in &s.terms {
                let ud =
                    u.get(d).copied().ok_or_else(|| Error::Internal(format!("connector `{}` stop degree of freedom {d} out of range", s.name)))?;
                q += c * ud;
            }
            let abs_q = q.abs();
            let (state, force, stiff) = if let Some(hi) = s.max
                && q > hi
            {
                (2u8, s.stiffness * (q - hi), s.stiffness)
            } else if let Some(lo) = s.min
                && q < lo
            {
                (1u8, s.stiffness * (q - lo), s.stiffness)
            } else if band > 0.0 {
                // Grazing stabilization band on the tangent only: internal force remains exact zero inside [min, max].
                let bound_scale = match (s.min, s.max) {
                    (Some(lo), Some(hi)) if hi > lo => hi - lo,
                    (Some(lo), Some(hi)) => lo.abs().max(hi.abs()),
                    (Some(b), None) | (None, Some(b)) => b.abs(),
                    (None, None) => 0.0,
                };
                let seen = motion_scale.get(idx).copied().ok_or_else(|| Error::Internal("connector stop motion scale index out of range".into()))?;
                let scale = if bound_scale > 0.0 { bound_scale } else { seen.max(abs_q) };
                let margin = band * scale;
                let near_hi = margin > 0.0 && s.max.is_some_and(|hi| hi - q <= margin);
                let near_lo = margin > 0.0 && s.min.is_some_and(|lo| q - lo <= margin);
                (0u8, 0.0, if near_hi || near_lo { s.stiffness } else { 0.0 })
            } else {
                (0u8, 0.0, 0.0)
            };
            states.push(state);
            motions.push(abs_q);
            if force != 0.0 {
                for &(d, c) in &s.terms {
                    let f = internal
                        .get_mut(d)
                        .ok_or_else(|| Error::Internal(format!("connector `{}` stop degree of freedom {d} out of range", s.name)))?;
                    *f += force * c;
                }
            }
            if stiff > 0.0
                && let Some(k_mat) = k.as_deref_mut()
            {
                for (i, ci) in &s.terms {
                    for (j, cj) in &s.terms {
                        add_entry(k_mat, *i, *j, stiff * ci * cj)?;
                    }
                }
            }
        }
        Ok((states, motions))
    }

    /// Add the dashpots' damping C_d: c dᵀd on the velocities, as a spring's k dᵀd on the
    /// displacements. The one assembly of the dashpots, for every step with velocities (harmonic
    /// and dynamic): the step's own Rayleigh part ([`fieldcraft_model::Damping`]) is added by the
    /// solve, αM + βK, to this C_d.
    pub fn add_damping(&self, c: &mut Csr) -> Result<()> {
        for s in self.springs.iter().filter(|s| s.dashpot) {
            for (i, ci) in &s.terms {
                for (j, cj) in &s.terms {
                    add_entry(c, *i, *j, s.value * ci * cj)?;
                }
            }
        }
        Ok(())
    }

    /// Add the point masses and rotary inertia.
    pub fn add_mass(&self, m: &mut Csr) -> Result<()> {
        for p in &self.masses {
            for (d, v) in &p.translations {
                add_entry(m, *d, *d, *v)?;
            }
            for (a, da) in &p.rotations {
                for (b, db) in &p.rotations {
                    let v = p.inertia.get(*a).and_then(|row| row.get(*b)).copied().unwrap_or(0.0);
                    if v != 0.0 {
                        add_entry(m, *da, *db, v)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// The sum of the forces springs to the ground exert on the model, along X, Y and Z (the
    /// loads they carry to the ground, besides the boundary conditions' reactions).
    pub fn ground_force(&self, u: &[f64], mesh: &Mesh) -> [f64; 3] {
        let mut total = [0.0; 3];
        for s in self.springs.iter().filter(|s| !s.dashpot && s.grounded) {
            // The spring's force on the model: −k (cᵀu) c over its terms.
            let stretch: f64 = s.terms.iter().map(|(d, c)| c * u.get(*d).copied().unwrap_or(0.0)).sum();
            for (d, c) in &s.terms {
                if let Some(t) = mesh.kind(*d).and_then(DofKind::direction).filter(|d| *d < 3).and_then(|d| total.get_mut(d)) {
                    *t -= s.value * stretch * c;
                }
            }
        }
        for mat in self.matrices.iter().filter(|m| m.grounded) {
            let delta: [f64; 6] = std::array::from_fn(|b| mat.terms[b].iter().filter_map(|(d, c)| u.get(*d).map(|ud| c * ud)).sum());
            for (a, row) in mat.matrix.iter().enumerate() {
                let force_a: f64 = row.iter().zip(&delta).map(|(k_ab, d)| k_ab * d).sum();
                if force_a == 0.0 {
                    continue;
                }
                for (d, c) in &mat.terms[a] {
                    if let Some(t) = mesh.kind(*d).and_then(DofKind::direction).filter(|d| *d < 3).and_then(|d| total.get_mut(d)) {
                        *t -= force_a * c;
                    }
                }
            }
        }
        for s in self.stops.iter().filter(|s| s.grounded) {
            let q: f64 = s.terms.iter().filter_map(|(d, c)| u.get(*d).map(|ud| c * ud)).sum();
            let force = if let Some(hi) = s.max
                && q > hi
            {
                s.stiffness * (q - hi)
            } else if let Some(lo) = s.min
                && q < lo
            {
                s.stiffness * (q - lo)
            } else {
                0.0
            };
            if force != 0.0 {
                for (d, c) in &s.terms {
                    if let Some(t) = mesh.kind(*d).and_then(DofKind::direction).filter(|d| *d < 3).and_then(|d| total.get_mut(d)) {
                        *t -= force * c;
                    }
                }
            }
        }
        total
    }

    /// Gravity on the point masses: m_d g_d on each translation.
    pub fn add_gravity(&self, f: &mut [f64], g: [f64; 3], mesh: &Mesh) {
        for p in &self.masses {
            for (dof, m) in &p.translations {
                if let (Some(x), Some(a)) = (f.get_mut(*dof), mesh.kind(*dof).and_then(DofKind::direction).and_then(|d| g.get(d))) {
                    *x += m * a;
                }
            }
        }
    }
}
