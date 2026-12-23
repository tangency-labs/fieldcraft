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
//!   they ignore dashpots with a warning (damping enters dynamic and harmonic steps).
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
    pub xyz: [f64; 3],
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

/// Every discrete element of the model on the mesh's degrees of freedom.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Discrete {
    pub masses: Vec<MassAt>,
    pub springs: Vec<SpringAt>,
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
        let rot = c.kind.locks_rotation() || c.stiffness[3..].iter().any(|&v| v > 0.0) || c.damping[3..].iter().any(|&v| v > 0.0);
        let kinds = if rot { translations.union(rotations) } else { translations };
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
            let xyz =
                label_xyz(mesh, m.node).ok_or_else(|| Error::Invalid(format!("point mass `{}`: node {} has no coordinates", m.name, m.node)))?;
            out.masses.push(MassAt { name: m.name.clone(), xyz, translations, rotations, inertia });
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
                let mut terms = connector_end(mesh, c, c.first, comp, -1.0)?;
                if let Some(b) = c.second {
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
                }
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
        }
        Ok(out)
    }

    /// The groups of degrees of freedom each element couples, for the matrix pattern.
    pub fn couplings(&self) -> impl Iterator<Item = Vec<usize>> + '_ {
        let masses = self.masses.iter().map(|m| m.translations.iter().map(|t| t.0).chain(m.rotations.iter().map(|r| r.1)).collect());
        masses.chain(self.springs.iter().map(|s| s.terms.iter().map(|t| t.0).collect()))
    }

    /// Every degree of freedom a discrete element acts on.
    pub fn dofs(&self) -> impl Iterator<Item = usize> + '_ {
        self.couplings().flatten()
    }

    /// Whether any spring or elastic connector adds stiffness.
    pub fn has_stiffness(&self) -> bool {
        self.springs.iter().any(|s| !s.dashpot)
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
        Ok(())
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

    /// Rotational loads on the point masses and rotary inertias: m_d (ω² r⊥ − α × (x − p))_d on
    /// each translation and (−I α − ω × (I ω))_d on each rotation.
    pub fn add_rotational(&self, f: &mut [f64], angular_velocity: f64, angular_acceleration: f64, point: [f64; 3], axis: [f64; 3], mesh: &Mesh) {
        let (omega, alpha) = fieldcraft_model::rotational_vectors(angular_velocity, angular_acceleration, axis);
        for p in &self.masses {
            let accel = fieldcraft_model::rotational_acceleration(angular_velocity, angular_acceleration, point, axis, p.xyz);
            for (dof, m) in &p.translations {
                if let (Some(x), Some(a)) = (f.get_mut(*dof), mesh.kind(*dof).and_then(DofKind::direction).and_then(|d| accel.get(d))) {
                    *x += m * a;
                }
            }
            if !p.rotations.is_empty() {
                let i_alpha: [f64; 3] = std::array::from_fn(|r| (0..3).map(|c| p.inertia[r][c] * alpha[c]).sum());
                let i_omega: [f64; 3] = std::array::from_fn(|r| (0..3).map(|c| p.inertia[r][c] * omega[c]).sum());
                let gyro = [
                    omega[1] * i_omega[2] - omega[2] * i_omega[1],
                    omega[2] * i_omega[0] - omega[0] * i_omega[2],
                    omega[0] * i_omega[1] - omega[1] * i_omega[0],
                ];
                for &(axis_idx, dof) in &p.rotations {
                    if let (Some(x), Some(ia), Some(c)) = (f.get_mut(dof), i_alpha.get(axis_idx), gyro.get(axis_idx)) {
                        *x += -ia - c;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_fem::DofLayout;
    use fieldcraft_model::{Resolved, ResolvedMass};

    use super::*;

    #[test]
    fn point_mass_without_node_coordinates_is_refused() {
        let mesh = Mesh {
            labels: vec![1],
            xyz: vec![],
            elements: vec![],
            points: vec![],
            layout: DofLayout::uniform([1], crate::system::translation_kinds(false, false)),
            theory: None,
            twist: false,
            trusses: vec![],
            structural: vec![],
            warnings: vec![],
            discrete: Discrete::default(),
            generalized: vec![],
            coordinate_scale: 1.0,
        };
        let resolved =
            Resolved { masses: vec![ResolvedMass { name: "tip".into(), node: 1, mass: [1.0; 3], inertia: [0.0; 6] }], ..Resolved::default() };
        let err = Discrete::new(&mesh, &resolved).unwrap_err().to_string();
        assert!(err.contains("point mass `tip`") && err.contains("node 1") && err.contains("coordinates"), "{err}");
    }
}
