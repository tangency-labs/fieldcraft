//! Mass, centre of mass and inertia tensor of a model, from the elements' mass matrices.
//!
//! One calculation, [`model_mass`], for every place that names these values: the mass check before
//! a solve, with no step and no elastic constants, a frequency step ([`crate::solve_frequency`])
//! and an implicit dynamic step ([`crate::solve_implicit_dynamic`]).
//!
//! **Rigid-body mass.** The kinetic energy of an element in a rigid motion, a translation t and a
//! rotation θ about a point p, is ½ [t θ] G [t θ]ᵀ with G = Rᵀ M R, where M is the element's mass
//! matrix and the columns of R are the nodal values of the six unit rigid motions (R. D. Cook,
//! D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element Analysis*,
//! 4th ed., Wiley 2002, ch. 11). For a body, G holds its mass, its first moments and its inertia
//! tensor about p (J. L. Meriam, L. G. Kraige, *Engineering Mechanics: Dynamics*, Wiley, app. B),
//! so the element's own quadrature gives them and nothing is integrated a second way. Moving p
//! (the parallel axis theorem) is a change of basis of the rotations.
//!
//! **Sign.** The tensor's off-diagonal components are those of J in H = J ω, as for a point mass
//! ([`fieldcraft_model::PointMass::inertia`]): I_xy = −∫ x y dm.
//!
//! **What each element counts**
//! - Solids: ∫ ρ dV over the element as its nodes shape it.
//! - 2D continua: the thickness, centred on the XY plane, or the full circumference about Y. An
//!   element holds the second moments S of its mass over its own plane. Across a thickness h the
//!   body adds m h²/12 to S_zz; revolved, it has S_xx = S_zz = S_rr/2 and its centre on the axis.
//! - Trusses: ρ A along the line, with no inertia of the cross-section about it (a rod section has
//!   an area and no shape).
//! - Beams: ρ A and the rotary inertia their mass matrix has. Euler–Bernoulli beams have none in
//!   bending ([`fieldcraft_fem::beam`]).
//! - Shells: ρ t and the rotary inertia of the thickness, at the mid-surface, so off the nodes by
//!   the section's offset. The drilling rotation, about the normal, is left out: the element gives
//!   it an inertia only to keep the mass matrix positive definite ([`fieldcraft_fem::shell`]), and
//!   no part of the body has it.
//! - Point masses: their mass and inertia at every node of their target.
//!
//! Lumped matrices give the lumped model's values: the same mass, all of it at the nodes (an offset
//! shell's too, which has its centre off them only in the consistent matrix).

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dense::Matrix;
use fieldcraft_fem::element::{Formulation, Solid};
use fieldcraft_fem::frame::{Vec3, cross, dot, scale, sub};
use fieldcraft_fem::plane::{Plane, Theory};
use fieldcraft_fem::rotation::{IDENTITY as AXES, Mat3};
use fieldcraft_fem::truss::Truss;
use fieldcraft_fem::{DofKind, DofSet};
use fieldcraft_model::linalg::symmetric_eigen;
use fieldcraft_model::{Elastic, ElementKind, Extent, Material, Model, ResolvedSet, SectionKind, Target};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, MassKind, ROUND};
use crate::system::{Mesh, Section, Structural, StructuralKernel, diagonal, line_sections, translation_kinds};
use crate::{Error, Result};

/// The displacement of the point at `x` from the axis under a unit rotation about axis `a`.
pub(crate) fn rotated(a: usize, x: Vec3) -> Vec3 {
    AXES.get(a).map_or([0.0; 3], |e| cross(*e, x))
}

/// The rigid-body mass of a body about a point: G = Rᵀ M R of the module docs.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct RigidMass {
    /// The point the rotations turn about.
    at: Vec3,
    /// The mass that resists a translation along X, Y and Z (they differ only with point masses
    /// that have one per direction).
    axis: Vec3,
    /// The mass: the mean over the translations the model has.
    mass: f64,
    /// Mass times the centre's position from `at`.
    moment: Vec3,
    /// Between the translations (rows) and the rotations about `at` (columns).
    coupling: Mat3,
    /// The inertia tensor about `at`.
    inertia: Mat3,
}

/// A product of inertia below this fraction of the tensor's largest component is round-off of the
/// sums over the elements (1e-15 to 1e-13 of it).
const ROUND_OFF: f64 = 1e-12; // unit-factors: relative to the tensor's largest component

/// Principal moments of inertia, smallest first, and the unit direction of each: a right-handed
/// set, the first two with their largest component positive.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Principal {
    pub moments: Vec3,
    pub axes: Mat3,
}

impl RigidMass {
    /// A body with the same mass in every direction, from its mass, first moments and second
    /// moments S = ∫ ρ r rᵀ dV about `at`: J = tr(S) 1 − S.
    fn of_body(at: Vec3, mass: f64, moment: Vec3, second: &Mat3) -> RigidMass {
        // Subtracting the axial moment from the trace loses both transverse moments
        // for a slender body. Add just the two moments perpendicular to each axis.
        let [xx, yy, zz] = [second[0][0], second[1][1], second[2][2]];
        let diagonal = [yy + zz, zz + xx, xx + yy];
        let turned = AXES.map(|e| cross(e, moment));
        RigidMass {
            at,
            axis: [mass; 3],
            mass,
            moment,
            coupling: std::array::from_fn(|d| std::array::from_fn(|a| turned[a][d])),
            inertia: std::array::from_fn(|a| std::array::from_fn(|b| if a == b { diagonal[a] } else { -second[a][b] })),
        }
    }

    /// A point of mass `mass` at `center`, or a body of which nothing else is known.
    pub fn at_point(mass: f64, center: Vec3) -> RigidMass {
        RigidMass { at: center, axis: [mass; 3], mass, ..RigidMass::default() }
    }

    pub fn mass(&self) -> f64 {
        self.mass
    }

    /// The mass along X, Y and Z.
    pub fn axis(&self) -> Vec3 {
        self.axis
    }

    /// The centre of mass (the origin for a body without mass).
    pub fn center(&self) -> Vec3 {
        if self.mass > 0.0 { std::array::from_fn(|k| self.at[k] + self.moment[k] / self.mass) } else { [0.0; 3] }
    }

    /// The inertia tensor about `point`.
    pub fn inertia_about(&self, point: Vec3) -> Mat3 {
        self.moved(point).inertia
    }

    /// The principal moments about the centre of mass; `None` when the tensor is not finite.
    pub fn principal(&self) -> Option<Principal> {
        let j = self.inertia_about(self.center());
        let scale = j.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        if scale == 0.0 {
            return Some(Principal { moments: [0.0; 3], axes: AXES });
        }
        // Round-off in the products would turn the axes of equal moments by any angle.
        let tensor = std::array::from_fn(|r| {
            std::array::from_fn(|c| {
                let v = j[r][c] / scale;
                if r != c && v.abs() < ROUND_OFF { 0.0 } else { v }
            })
        });
        let (values, vectors) = symmetric_eigen(&tensor)?;
        let mut order = [0, 1, 2];
        order.sort_by(|a, b| values[*a].total_cmp(&values[*b]));
        let direction = |k: usize| {
            let v: Vec3 = std::array::from_fn(|r| vectors[r][k]);
            let largest = v.iter().fold(0.0f64, |m, c| if c.abs() > m.abs() { *c } else { m });
            if largest < 0.0 { v.map(|c| -c) } else { v }
        };
        let (first, second) = (direction(order[0]), direction(order[1]));
        Some(Principal { moments: order.map(|k| values[k] * scale), axes: [first, second, cross(first, second)] })
    }

    /// The same body about `point`: a rotation θ about it is θ about `at` and the translation
    /// θ × (at − point).
    fn moved(&self, point: Vec3) -> RigidMass {
        let d = sub(self.at, point);
        // carried[a]: the translation a unit rotation about axis `a` through `point` gives `at`.
        let carried = AXES.map(|e| cross(e, d));
        let coupling = std::array::from_fn(|r| std::array::from_fn(|a| self.coupling[r][a] + self.axis[r] * carried[a][r]));
        let inertia = std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                self.inertia[a][b]
                    + (0..3)
                        .map(|r| {
                            carried[a][r] * self.coupling[r][b] + self.coupling[r][a] * carried[b][r] + self.axis[r] * carried[a][r] * carried[b][r]
                        })
                        .sum::<f64>()
            })
        });
        RigidMass {
            at: point,
            axis: self.axis,
            mass: self.mass,
            moment: std::array::from_fn(|k| self.moment[k] + self.mass * d[k]),
            coupling,
            inertia,
        }
    }

    /// The body with every mass times `factor` (a density, for a body of unit density).
    fn times(&self, factor: f64) -> RigidMass {
        RigidMass {
            at: self.at,
            axis: self.axis.map(|v| v * factor),
            mass: self.mass * factor,
            moment: self.moment.map(|v| v * factor),
            coupling: self.coupling.map(|r| r.map(|v| v * factor)),
            inertia: self.inertia.map(|r| r.map(|v| v * factor)),
        }
    }

    /// Whether nothing with mass or inertia was added.
    fn is_empty(&self) -> bool {
        self.axis == [0.0; 3] && self.inertia == [[0.0; 3]; 3]
    }

    /// Add `part`. The sum is kept about the first part's point, which is on the body, so a model
    /// far from the origin loses no digits.
    fn add(&mut self, part: &RigidMass) {
        if self.is_empty() {
            *self = *part;
            return;
        }
        let p = part.moved(self.at);
        self.mass += p.mass;
        for k in 0..3 {
            self.axis[k] += p.axis[k];
            self.moment[k] += p.moment[k];
            for l in 0..3 {
                self.coupling[k][l] += p.coupling[k][l];
                self.inertia[k][l] += p.inertia[k][l];
            }
        }
    }

    fn is_finite(&self) -> bool {
        let all = self.axis.iter().chain(&self.moment).chain(self.coupling.iter().flatten()).chain(self.inertia.iter().flatten());
        self.mass.is_finite() && all.into_iter().all(|v| v.is_finite())
    }
}

impl std::iter::Sum for RigidMass {
    fn sum<I: Iterator<Item = RigidMass>>(parts: I) -> RigidMass {
        parts.fold(RigidMass::default(), |mut all, part| {
            all.add(&part);
            all
        })
    }
}

/// What an element is, for its mass.
#[derive(Debug, Clone, Copy)]
enum Body {
    Solid,
    Plane(Theory),
    Truss { area: f64 },
    Structural(Section),
}

/// Σ m_ij, Σ m_ij x_j and Σ m_ij x_i x_jᵀ of a mass matrix over one unknown per node: ∫ ρ dV,
/// ∫ ρ x dV and ∫ ρ x xᵀ dV, as the shape functions reproduce the coordinates.
fn moments(m: &Matrix, x: &[Vec3]) -> (f64, Vec3, Mat3) {
    let (mut mass, mut first, mut second) = (0.0, [0.0; 3], [[0.0; 3]; 3]);
    for (i, xi) in x.iter().enumerate() {
        let (mut row, mut row_x) = (0.0, [0.0; 3]);
        for (j, xj) in x.iter().enumerate() {
            let v = m.get(i, j);
            row += v;
            for k in 0..3 {
                row_x[k] += v * xj[k];
            }
        }
        mass += row;
        for k in 0..3 {
            first[k] += row_x[k];
            for l in 0..3 {
                second[k][l] += xi[k] * row_x[l];
            }
        }
    }
    (mass, first, second)
}

/// The body a meridian of mass `m`, axial first moment `first` and second moments S_rr and S_yy
/// sweeps about the Y axis, about `at` on the axis.
fn revolved(at: Vec3, m: f64, first: f64, rr: f64, yy: f64) -> RigidMass {
    RigidMass::of_body(at, m, [0.0, first, 0.0], &[[rr / 2.0, 0.0, 0.0], [0.0, yy, 0.0], [0.0, 0.0, rr / 2.0]])
}

/// The rigid-body mass of one element of unit density.
fn element(kind: ElementKind, xyz: &[Vec3], body: &Body, mass: MassKind) -> fieldcraft_fem::Result<RigidMass> {
    let at = xyz.first().copied().unwrap_or_default();
    let on_axis = [0.0, at[1], 0.0];
    let from = |p: Vec3| -> Vec<Vec3> { xyz.iter().map(|x| sub(*x, p)).collect() };
    let lumped = mass == MassKind::Lumped;
    Ok(match body {
        Body::Solid => {
            let e = Solid::new(kind, xyz, Formulation::Full)?;
            let matrix = if lumped { diagonal(&e.lumped_mass(1.0)?) } else { e.mass(1.0)? };
            let (m, first, second) = moments(&matrix, &from(at));
            RigidMass::of_body(at, m, first, &second)
        }
        Body::Truss { area } => {
            let e = Truss::new(kind, xyz)?;
            let matrix = if lumped { diagonal(&e.lumped_mass(1.0, *area)?) } else { e.mass(1.0, *area)? };
            let (m, first, second) = moments(&matrix, &from(at));
            RigidMass::of_body(at, m, first, &second)
        }
        Body::Plane(theory) => {
            let e = Plane::new(kind, xyz, Formulation::Full, *theory)?;
            let matrix = if lumped { diagonal(&e.lumped_mass(1.0)?) } else { e.mass(1.0)? };
            match theory.extent() {
                Extent::Thickness(h) => {
                    let (m, first, mut second) = moments(&matrix, &from(at));
                    second[2][2] += m * h * h / 12.0;
                    RigidMass::of_body(at, m, first, &second)
                }
                Extent::Revolved => {
                    let (m, first, second) = moments(&matrix, &from(on_axis));
                    revolved(on_axis, m, first[1], second[0][0], second[1][1])
                }
            }
        }
        Body::Structural(section) => {
            let kernel = StructuralKernel::new(kind, xyz, section)?;
            let matrix = kernel.mass(1.0, mass)?;
            match &kernel {
                StructuralKernel::AxiShell(shell) => {
                    // The axial translation's block, and the rotary inertia of the thickness, which
                    // spreads the mass along the normal.
                    let block = |kind: usize| {
                        let mut m = Matrix::zeros(xyz.len());
                        for i in 0..xyz.len() {
                            for j in 0..xyz.len() {
                                m.add(i, j, matrix.get(6 * i + kind, 6 * j + kind));
                            }
                        }
                        m
                    };
                    let (m, first, second) = moments(&block(1), &from(on_axis));
                    let (rotary, ..) = moments(&block(5), &from(on_axis));
                    let normal = shell.axes()[2];
                    revolved(on_axis, m, first[1], second[0][0] + rotary * normal[0] * normal[0], second[1][1] + rotary * normal[1] * normal[1])
                }
                _ => six_dof(&matrix, at, &from(at), &normals(&kernel)),
            }
        }
    })
}

/// A shell's unit normal at each of its nodes; none for other elements.
fn normals(kernel: &StructuralKernel) -> Vec<Vec3> {
    match kernel {
        StructuralKernel::Shell(shell) => vec![shell.axes()[2]; shell.nodes_count()],
        StructuralKernel::CurvedShell(shell) => shell.directors().to_vec(),
        StructuralKernel::Beam(_) | StructuralKernel::Beam3(_) | StructuralKernel::AxiShell(_) => Vec::new(),
    }
}

/// G = Rᵀ M R of a mass matrix over three translations and three rotations per node, the nodes at
/// `x` from `at`. `normals`: a shell's at its nodes, whose drilling rotation carries no mass of the body.
fn six_dof(m: &Matrix, at: Vec3, x: &[Vec3], normals: &[Vec3]) -> RigidMass {
    let mut g = [[0.0; 6]; 6];
    let motions: [Vec<f64>; 6] = std::array::from_fn(|k| {
        x.iter()
            .enumerate()
            .flat_map(|(i, x)| {
                let (translation, rotation) = match AXES.get(k) {
                    Some(e) => (*e, [0.0; 3]),
                    None => {
                        let e = AXES[k % 3];
                        (cross(e, *x), normals.get(i).map_or(e, |n| sub(e, drilling_part(e, *n))))
                    }
                };
                translation.into_iter().chain(rotation)
            })
            .collect()
    });
    for (b, motion) in motions.iter().enumerate() {
        let force = m.mul_vec(motion);
        for (a, other) in motions.iter().enumerate() {
            g[a][b] = other.iter().zip(&force).map(|(u, f)| u * f).sum();
        }
    }
    let axis = [g[0][0], g[1][1], g[2][2]];
    // Two of the products hold each first moment: m x couples Uy with Rz and Uz with Ry.
    let moment = [(g[1][5] - g[2][4]) / 2.0, (g[2][3] - g[0][5]) / 2.0, (g[0][4] - g[1][3]) / 2.0];
    RigidMass {
        at,
        axis,
        mass: axis.iter().sum::<f64>() / 3.0,
        moment,
        coupling: std::array::from_fn(|r| std::array::from_fn(|a| g[r][a + 3])),
        inertia: std::array::from_fn(|a| std::array::from_fn(|b| 0.5 * (g[a + 3][b + 3] + g[b + 3][a + 3]))),
    }
}

/// The part of a rotation about the unit vector `normal`.
fn drilling_part(rotation: Vec3, normal: Vec3) -> Vec3 {
    scale(normal, dot(rotation, normal))
}

/// A point mass at `at`, on the `translations` its model has; their mean is its mass.
fn point(at: Vec3, axis: Vec3, inertia: Mat3, translations: DofSet) -> RigidMass {
    let has = |d: usize| DofKind::translation(d).is_some_and(|k| translations.contains(k));
    let axis: Vec3 = std::array::from_fn(|d| if has(d) { axis[d] } else { 0.0 });
    let count = (0..3).filter(|d| has(*d)).count().max(1);
    RigidMass { at, axis, mass: axis.iter().sum::<f64>() / count as f64, inertia, ..RigidMass::default() }
}

/// What `compute` gives for each element, computed a round at a time on threads and handed to `each` in order.
fn in_order<T: Send>(count: usize, compute: impl Fn(usize) -> Result<T> + Sync + Send, mut each: impl FnMut(usize, &T)) -> Result<()> {
    for round in parallel::blocks(count, ROUND) {
        fieldcraft_model::progress::check()?;
        let start = round.start;
        let parts: Vec<T> = parallel::map_grained(round.len(), GRAIN, |i| compute(start + i)).into_iter().collect::<Result<_>>()?;
        for (i, part) in parts.iter().enumerate() {
            each(start + i, part);
        }
    }
    Ok(())
}

fn index() -> Error {
    Error::Internal("element index".into())
}

fn density(label: u32, density: Option<f64>) -> Result<f64> {
    density.ok_or_else(|| Error::Invalid(format!("element {label} has no density")))
}

fn finite(m: RigidMass) -> Result<RigidMass> {
    if m.is_finite() { Ok(m) } else { Err(Error::Invalid("the mass or inertia of the model is not finite".into())) }
}

/// M r of the drilling inertia of the shells, for unit rotations r about X, Y and Z: what the
/// assembled mass matrix has of a rigid rotation and [`model_mass`] leaves out. Over the full
/// vectors of the mesh; `None` without shells.
pub(crate) fn drilling_products(mesh: &Mesh, mass: MassKind) -> Result<Option<[Vec<f64>; 3]>> {
    let shells: Vec<&Structural> = mesh.structural.iter().filter(|s| matches!(s.section, Section::Shell(_))).collect();
    if shells.is_empty() {
        return Ok(None);
    }
    let forces = |i: usize| -> Result<[Vec<f64>; 3]> {
        let s = shells.get(i).ok_or_else(index)?;
        let kernel = s.kernel()?;
        let normals = normals(&kernel);
        let matrix = kernel.mass(density(s.label, s.density)?, mass).map_err(|err| Error::element(s.label, err))?;
        Ok(AXES.map(|e| {
            let motion: Vec<f64> = normals.iter().flat_map(|n| [0.0; 3].into_iter().chain(drilling_part(e, *n))).collect();
            matrix.mul_vec(&motion)
        }))
    };
    let mut out: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0; mesh.dofs()]);
    in_order(shells.len(), forces, |i, forces| {
        let Some(s) = shells.get(i) else { return };
        for (products, force) in out.iter_mut().zip(forces) {
            for (node, f) in s.nodes.iter().zip(force.as_chunks::<6>().0) {
                for (d, v) in f.iter().enumerate() {
                    if let Some(x) = DofKind::from_direction(d).and_then(|k| mesh.layout.dof(*node, k)).and_then(|dof| products.get_mut(dof)) {
                        *x += v;
                    }
                }
            }
        }
    })?;
    Ok(Some(out))
}

/// What the elements of a model are grouped by.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MassBy {
    Section,
    /// The body of the geometry the elements mesh.
    Body,
    /// The same, for the elements of the highest dimension that mesh the body only: what stands for
    /// its volume, without beams along its edges or shells on its faces. Not a parameter's value.
    #[serde(skip)]
    BodyVolume,
    /// The part instance whose body the elements mesh.
    Instance,
}

/// The mass of some of a model's elements.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ElementGroup {
    /// The section, body or instance; `None` for elements that mesh no named body or instance.
    pub name: Option<String>,
    pub elements: usize,
    /// The volume the elements fill, those without a density too.
    pub volume: f64,
    /// Of the elements with a density.
    pub mass: RigidMass,
    /// Elements whose material has no density.
    pub without_density: usize,
    /// Elements that would be of this body or instance and have no section: they are in none of the
    /// values above, which are then of a part of it.
    pub without_section: usize,
}

/// A point mass definition's copies.
#[derive(Debug, Clone, PartialEq)]
pub struct PointMasses {
    pub name: String,
    pub nodes: usize,
    pub mass: RigidMass,
}

/// What a set names that is not on the mesh.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MissingMembers {
    /// The sections and point masses on the set.
    pub used_by: Vec<String>,
    /// Each member, or the first of many, with the reason ([`Model::resolve_definition`]).
    pub missing: Vec<String>,
}

/// The mass of a model, from its mesh, sections and densities ([`model_mass`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ModelMass {
    /// Every element with a density, and the point masses.
    pub total: RigidMass,
    /// The volume of every element with a section.
    pub volume: f64,
    pub elements: usize,
    /// For each [`MassBy`] asked for, in name order, the elements of no name last.
    pub groups: BTreeMap<MassBy, Vec<ElementGroup>>,
    pub points: Vec<PointMasses>,
    /// Elements whose material has no density or is missing, by material.
    pub without_density: BTreeMap<String, Vec<u32>>,
    /// Elements of no section, but for the cells of fluid regions.
    pub without_section: Vec<u32>,
    /// Elements that more than one section has: counted once, in the first by name.
    pub in_two_sections: Vec<u32>,
    /// Sets of element or node labels whose mesh a remesh replaced, with the sections and point
    /// masses on them: they name other elements now (`Set::stale`).
    pub stale_sets: BTreeMap<String, Vec<String>>,
    /// The other sets of sections and point masses that name members not on the mesh: what those
    /// carry is not counted.
    pub missing_members: BTreeMap<String, MissingMembers>,
    /// Cells of fluid regions, which are not structure.
    pub fluid_cells: usize,
}

impl ModelMass {
    /// Whether every element is counted, once, with a density and in the section it was given, and
    /// every section and point mass is on all of its set.
    pub fn is_complete(&self) -> bool {
        self.without_density.is_empty()
            && self.without_section.is_empty()
            && self.in_two_sections.is_empty()
            && self.stale_sets.is_empty()
            && self.missing_members.is_empty()
    }

    /// What `set` has on the mesh, for `user` (a section or a point mass). What it names besides is
    /// noted.
    fn members(&mut self, model: &Model, set: &str, user: String) -> ResolvedSet {
        let Some(definition) = model.set(set) else { return ResolvedSet::default() };
        let (members, missing) = model.resolve_definition(definition);
        if definition.stale.is_some() {
            self.stale_sets.entry(set.to_string()).or_default().push(user);
        } else if !missing.is_empty() {
            self.missing_members.entry(set.to_string()).or_insert(MissingMembers { used_by: Vec::new(), missing }).used_by.push(user);
        }
        members
    }
}

/// A section of the model, for its elements' mass.
struct Carrier<'a> {
    name: &'a str,
    material: &'a str,
    density: Option<f64>,
    body: Body,
}

/// Elastic constants for a section whose material has none its element takes: mass does not depend
/// on them, but for how a lumped Timoshenko beam shares its rotary inertia.
const UNIT_ELASTIC: Elastic = Elastic::Isotropic { young: 1.0, poisson: 0.0 };

fn carrier<'a>(name: &'a str, section: &'a fieldcraft_model::Section, material: Option<&Material>) -> Result<Carrier<'a>> {
    let theory = section.formulation.beam_theory;
    let elastic = material.and_then(|m| m.elastic.as_ref()).unwrap_or(&UNIT_ELASTIC);
    let structural = Section::of(&section.kind, elastic, theory).or_else(|_| Section::of(&section.kind, &UNIT_ELASTIC, theory));
    let body = match (structural.map_err(|e| Error::Invalid(format!("section `{name}`: {e}")))?, &section.kind) {
        (Some(structural), _) => Body::Structural(structural),
        (None, SectionKind::Rod { area }) => Body::Truss { area: *area },
        // The bounding planes of generalized plane strain have no mass, wherever they turn about.
        (None, kind) => Theory::from_section(kind, [0.0; 2]).map_or(Body::Solid, Body::Plane),
    };
    Ok(Carrier { name, material: &section.material, density: material.and_then(|m| m.density), body })
}

/// The geometry body each element meshes.
fn bodies(model: &Model) -> BTreeMap<u32, &str> {
    let tags = model.classification();
    tags.elements().iter().filter_map(|(label, t)| Some((*label, t.region.and_then(|r| tags.entity(r))?.body.as_str()))).collect()
}

/// The highest dimension of the elements that mesh each of `bodies`.
fn dimensions<'a>(model: &Model, bodies: &BTreeMap<u32, &'a str>) -> BTreeMap<&'a str, u8> {
    let mut of = BTreeMap::new();
    for (label, body) in bodies {
        if let Some(e) = model.element(*label) {
            let highest = of.entry(*body).or_insert(0);
            *highest = e.kind.dimension().max(*highest);
        }
    }
    of
}

/// The part instance of each body.
fn instances(model: &Model) -> BTreeMap<&str, &str> {
    let mut of = BTreeMap::new();
    for i in model.instances() {
        for b in &i.bodies {
            of.entry(b.as_str()).or_insert(if i.path.is_empty() { i.id.as_str() } else { i.path.as_str() });
        }
    }
    of
}

/// The mass, centre and inertia of a model from its mesh, sections and densities, with no step and
/// no elastic constants. Elements that cannot be counted (no section, no density) are named in the
/// result and left out of the sum ([`ModelMass::is_complete`]), and so are members of a section's or
/// point mass's set that are not on the mesh.
///
/// An element the solver could not integrate either (turned inside out, degenerate) is an error, and
/// so is a point mass without a node.
pub fn model_mass(model: &Model, by: &[MassBy], mass: MassKind) -> Result<ModelMass> {
    fieldcraft_model::progress::check()?;
    let sections: Vec<Carrier<'_>> = model.sections().iter().map(|(name, s)| carrier(name, s, model.material(&s.material))).collect::<Result<_>>()?;
    let revolves = model.sections().values().any(|s| s.kind.extent() == Some(Extent::Revolved));
    let planar = model.sections().values().any(|s| s.kind.extent().is_some());
    if revolves && let Some(what) = line_sections(model).or_else(|| (!model.masses().is_empty()).then_some("point masses")) {
        return Err(Error::NotSupported(format!("{what} in axisymmetric models")));
    }
    let mut out = ModelMass::default();
    // Each element once, in the first section by name that has it.
    let mut owner: BTreeMap<u32, usize> = BTreeMap::new();
    let mut twice = BTreeSet::new();
    for (i, (name, section)) in model.sections().iter().enumerate() {
        for label in out.members(model, &section.set, format!("section `{name}`")).elements {
            if *owner.entry(label).or_insert(i) != i {
                twice.insert(label);
            }
        }
    }
    out.in_two_sections = twice.into_iter().collect();
    let fluid = model.fluid_cells();
    out.without_section = model.elements().keys().filter(|l| !owner.contains_key(l) && !fluid.contains(l)).copied().collect();
    out.fluid_cells = fluid.iter().filter(|l| !owner.contains_key(l)).count();
    out.elements = owner.len();

    let items: Vec<(u32, &Carrier<'_>)> = owner.iter().filter_map(|(l, i)| Some((*l, sections.get(*i)?))).collect();
    let bodies = if by.iter().any(|by| *by != MassBy::Section) { bodies(model) } else { BTreeMap::new() };
    let dimensions = if by.contains(&MassBy::BodyVolume) { dimensions(model, &bodies) } else { BTreeMap::new() };
    let instances = instances(model);
    let mut groups: BTreeMap<MassBy, BTreeMap<Option<&str>, ElementGroup>> = by.iter().map(|by| (*by, BTreeMap::new())).collect();
    let compute = |i: usize| {
        let (label, carrier) = items.get(i).ok_or_else(index)?;
        let e = model.element(*label).ok_or_else(|| Error::Invalid(format!("element {label} is missing")))?;
        let xyz: Vec<Vec3> = e
            .nodes
            .iter()
            .map(|n| model.node(*n).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("element {label}: node {n} is missing"))))
            .collect::<Result<_>>()?;
        let body = match carrier.body {
            Body::Structural(Section::Beam { section, orientation }) => {
                Body::Structural(Section::Beam { section, orientation: model.beam_orientation(*label).unwrap_or(orientation) })
            }
            body => body,
        };
        element(e.kind, &xyz, &body, mass).map_err(|err| Error::element(*label, err))
    };
    // The body or instance `by` puts an element in.
    let place = |by: MassBy, label: u32| {
        let body = bodies.get(&label).copied();
        match by {
            MassBy::Section => None,
            MassBy::Body => body,
            MassBy::BodyVolume => {
                let dimension = model.element(label).map(|e| e.kind.dimension());
                body.filter(|b| dimensions.get(b).copied() == dimension)
            }
            MassBy::Instance => body.and_then(|b| instances.get(b).copied()),
        }
    };
    let mut without_density: BTreeMap<&str, Vec<u32>> = BTreeMap::new();
    in_order(items.len(), compute, |i, part| {
        let Some((label, carrier)) = items.get(i) else { return };
        let weighed = carrier.density.map(|rho| part.times(rho));
        out.volume += part.mass;
        match &weighed {
            Some(m) => out.total.add(m),
            None => without_density.entry(carrier.material).or_default().push(*label),
        }
        for (by, groups) in &mut groups {
            let name = if *by == MassBy::Section { Some(carrier.name) } else { place(*by, *label) };
            let group = groups.entry(name).or_default();
            group.elements += 1;
            group.volume += part.mass;
            match &weighed {
                Some(m) => group.mass.add(m),
                None => group.without_density += 1,
            }
        }
    })?;

    for label in &out.without_section {
        for (by, groups) in &mut groups {
            if let Some(group) = place(*by, *label).and_then(|name| groups.get_mut(&Some(name))) {
                group.without_section += 1;
            }
        }
    }
    out.without_density = without_density.into_iter().map(|(name, labels)| (name.to_string(), labels)).collect();

    let translations = translation_kinds(planar, false);
    let mut copies = 0usize;
    for (name, m) in model.masses() {
        let at: Vec<Vec3> = match &m.target {
            Target::ReferencePoint(p) => model.reference_point(p).map(|p| p.xyz).into_iter().collect(),
            Target::Set(s) => {
                out.members(model, s, format!("point mass `{name}`")).nodes.iter().filter_map(|n| model.node(*n).map(|n| n.xyz)).collect()
            }
        };
        if at.is_empty() {
            return Err(Error::Invalid(format!("point mass `{name}`: {} has no nodes on the mesh; pick its target again", m.target)));
        }
        copies = copies.saturating_add(at.len());
        if copies > fieldcraft_model::discrete::MAX_DISCRETE {
            return Err(Error::Limit(format!("more than {} copies of point masses", fieldcraft_model::discrete::MAX_DISCRETE)));
        }
        let axis = m.mass.map_or([0.0; 3], fieldcraft_model::Mass::components);
        let inertia = fieldcraft_model::discrete::inertia_matrix(m.inertia.unwrap_or_default());
        let parts = || at.iter().map(|at| point(*at, axis, inertia, translations));
        parts().for_each(|one| out.total.add(&one));
        out.points.push(PointMasses { name: name.clone(), nodes: at.len(), mass: finite(parts().sum())? });
    }
    let listed = |mut groups: BTreeMap<Option<&str>, ElementGroup>| {
        let unnamed = groups.remove(&None);
        groups.into_iter().map(|(name, g)| ElementGroup { name: name.map(str::to_string), ..g }).chain(unnamed).collect()
    };
    out.groups = groups.into_iter().map(|(by, groups)| (by, listed(groups))).collect();
    if !out.volume.is_finite() {
        return Err(Error::Invalid("the volume of the model is not finite".into()));
    }
    out.total = finite(out.total)?;
    Ok(out)
}
