//! Linear 2D magnetostatics: nodal \(A_z\) or \(A_\phi\), coil current, magnetization, Maxwell-stress force.
//!
//! Every node of the plane elements carries one magnetic potential
//! ([`fieldcraft_fem::magnetostatic::MAGNETOSTATIC_DOFS`]). The reluctivity \(K\) is assembled on
//! the node graph in element-label order ([`fieldcraft_fem::magnetostatic`]); prescribed potentials
//! are eliminated, the free ones numbered by nested dissection and solved by sparse Cholesky:
//! \(K A = f\). The curl is reported at integration points and averaged at nodes.
//! Integrate the vacuum Maxwell stress over the surrounding layer of air elements
//! (Coulomb 1983, Henrotte et al. 2004, Griffiths 2013 §8.2.2). Planar models
//! report force and torque per unit depth, revolved models total axial force.

use std::collections::BTreeSet;

use fieldcraft_fem::element::{Extrapolation, extrapolation};
use fieldcraft_fem::magnetostatic::{Magnetostatic, PointB};
use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_model::{
    ElementKind, Extent, Load, MAGNETIC_POTENTIAL_DOF, MagnetostaticFormulation, Model, Procedure, Resolved, SectionKind, Step, VACUUM_PERMEABILITY,
};

use crate::cholesky::{Factor, FactorError, UpperColumns};
use crate::constraints::{Budget, Reduction};
use crate::sparse::{ElementMatrix, NodeGraph, Scatter};
use crate::system::hold;
use crate::{Error, Limits, Result, Stats};

/// One plane element of a magnetostatic mesh.
#[derive(Debug, Clone)]
struct MagElem {
    label: u32,
    kind: ElementKind,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
    /// \(1/(\mu_0\mu_r)\).
    nu: f64,
    /// \(\mathbf{M}/\mu_r\): the magnetization's source in \(\nabla\times(\nu\nabla\times\mathbf{A})=\mathbf{J}+\nabla\times(\mathbf{M}/\mu_r)\).
    magnetization: [f64; 2],
    /// Vacuum permeability and no magnetization: the vacuum stress holds in it.
    air: bool,
}

impl MagElem {
    fn kernel(&self, formulation: MagnetostaticFormulation) -> Result<Magnetostatic<'_>> {
        Magnetostatic::with_formulation(self.kind, &self.xyz, formulation).map_err(|e| Error::element(self.label, e))
    }
}

/// The magnetostatic mesh: plane-element nodes by label, elements by label.
#[derive(Debug, Clone)]
struct MagMesh {
    formulation: MagnetostaticFormulation,
    labels: Vec<u32>,
    xyz: Vec<[f64; 3]>,
    elements: Vec<MagElem>,
    layout: DofLayout,
}

impl MagMesh {
    fn new(model: &Model, resolved: &Resolved, max_dofs: usize) -> Result<MagMesh> {
        let formulation = match resolved.extent() {
            Some(Extent::Revolved) => MagnetostaticFormulation::AxisymmetricAphi,
            Some(Extent::Thickness(_)) => MagnetostaticFormulation::PlanarAz,
            None => return Err(Error::NotSupported("magnetostatics requires 2D continuum sections".into())),
        };
        let mut elements = Vec::new();
        for (name, section) in model.sections() {
            if !matches!(section.kind, SectionKind::PlaneStress { .. } | SectionKind::PlaneStrain { .. } | SectionKind::Axisymmetric { .. }) {
                return Err(Error::NotSupported(format!(
                    "magnetostatics in {} sections (section `{name}`); use planar or axisymmetric continua (docs/rfc/0004-magnetostatics.md)",
                    section.kind.name()
                )));
            }
            let material = model
                .material(&section.material)
                .ok_or_else(|| Error::Invalid(format!("section `{name}`: material `{}` is missing", section.material)))?;
            let em = material
                .electromagnetic
                .ok_or_else(|| Error::Invalid(format!("material `{}` has no electromagnetic properties", section.material)))?;
            let mu = VACUUM_PERMEABILITY * em.permeability;
            if !(mu > 0.0 && mu.is_finite()) {
                return Err(Error::Invalid(format!("material `{}`: permeability is not usable", section.material)));
            }
            let nu = 1.0 / mu;
            let source = em.magnetization.map(|m| m / em.permeability);
            let air = em.permeability == 1.0 && em.magnetization == [0.0, 0.0];
            let set = resolved.sets.get(&section.set).ok_or_else(|| Error::Invalid(format!("set `{}` is not resolved", section.set)))?;
            for &label in &set.elements {
                let el = model.element(label).ok_or_else(|| Error::Invalid(format!("element {label} is missing")))?;
                if el.kind.dimension() != 2 {
                    return Err(Error::NotSupported(format!(
                        "element {label} is a {} element; magnetostatics uses plane triangles and quads",
                        el.kind.name()
                    )));
                }
                elements.push((label, el.kind, el.nodes.clone(), nu, source, air));
            }
        }
        elements.sort_by_key(|e| e.0);
        elements.dedup_by_key(|e| e.0);
        let layout = DofLayout::uniform(elements.iter().flat_map(|e| e.2.iter().copied()), DofSet::MAGNETIC_POTENTIAL);
        if layout.dofs() > max_dofs {
            return Err(Error::Limit(format!("the model has {} magnetic potentials; the limit is {max_dofs}", layout.dofs())));
        }
        let labels: Vec<u32> = (0..layout.nodes()).filter_map(|s| layout.label(s)).collect();
        let xyz: Vec<[f64; 3]> = labels
            .iter()
            .map(|l| model.node(*l).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {l} is missing"))))
            .collect::<Result<_>>()?;
        let mut mesh = MagMesh { formulation, labels, xyz, elements: Vec::with_capacity(elements.len()), layout };
        for (label, kind, nodes, nu, magnetization, air) in elements {
            let idx: Vec<usize> = nodes.iter().filter_map(|n| mesh.layout.node(*n)).collect();
            let xyz = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            mesh.elements.push(MagElem { label, kind, nodes: idx, xyz, nu, magnetization, air });
        }
        Ok(mesh)
    }

    fn element(&self, label: u32) -> Option<&MagElem> {
        self.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|i| self.elements.get(i))
    }
}

/// \(\mathbf{B}\) in one element.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ElementB {
    pub label: u32,
    pub kind: ElementKind,
    pub points: Vec<PointB>,
}

/// Quadratic reluctivity energy of one element, in label order.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ElementEnergy {
    pub label: u32,
    /// J/m for a planar section, J for a surface of revolution.
    pub energy: f64,
    /// Mean over the element area or revolved volume, in J/m³.
    pub density: f64,
}

/// Vacuum stress integrated around a named body.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum MagneticBodyForce {
    /// XY force in N/m and torque per unit depth in N.
    Planar { force: [f64; 2], torque: f64 },
    /// Signed force along the axis in N.
    Axisymmetric { axial_force: f64 },
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct BodyForce {
    pub name: String,
    pub load: MagneticBodyForce,
}

/// The result of a magnetostatic step.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct MagnetostaticResult {
    pub formulation: MagnetostaticFormulation,
    pub step: String,
    /// Node labels with a potential, sorted; per-node vectors follow this order.
    pub nodes: Vec<u32>,
    /// Scalar nodal potential in T·m, Az or A_phi.
    pub potential: Vec<f64>,
    /// Flux density averaged at nodes in model coordinates, [Br, Bz, 0] for Aφ.
    pub b: Vec<[f64; 3]>,
    /// \(\mathbf{B}\) at the integration points.
    pub elements: Vec<ElementB>,
    /// One row per element. Empty for results saved before energy was recorded.
    #[serde(default)]
    pub energies: Vec<ElementEnergy>,
    /// Maxwell-stress force on each named element set that is a proper subset of the mesh.
    pub bodies: Vec<BodyForce>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

impl MagnetostaticResult {
    /// Energy on the modeled domain, including prescribed potentials and magnetized regions.
    pub fn magnetic_energy(&self) -> Option<f64> {
        (!self.energies.is_empty()).then(|| self.energies.iter().map(|e| e.energy).sum())
    }

    pub fn element_energy(&self, label: u32) -> Option<&ElementEnergy> {
        self.energies.binary_search_by_key(&label, |e| e.label).ok().and_then(|i| self.energies.get(i))
    }
}

/// Solve a magnetostatic step: the step named `step`, or the model's only one.
pub fn solve_magnetostatic(model: &Model, step: Option<&str>, limits: &Limits) -> Result<MagnetostaticResult> {
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Magnetostatic {}), "magnetostatic")?;
    let warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).collect();
    let mesh = MagMesh::new(model, &resolved, limits.max_dofs)?;
    if let Some(message) = resolved.magnetic_reference_errors.get(&step.name) {
        return Err(Error::Invalid(message.clone()));
    }
    let graph = NodeGraph::new(mesh.labels.len(), mesh.elements.iter().map(|e| e.nodes.as_slice()));
    let layout = &mesh.layout;
    let mut k = graph.zero_matrix(layout);
    let mut f = vec![0.0; layout.dofs()];
    let add = |rhs: &mut [f64], nodes: &[usize], v: &[f64]| {
        for (n, x) in nodes.iter().zip(v) {
            if let Some(y) = rhs.get_mut(*n) {
                *y += x;
            }
        }
    };
    let mut scatter = Scatter::new(layout.slots());
    for round in fieldcraft_parallel::blocks(mesh.elements.len(), crate::analysis::ROUND) {
        let elements = mesh.elements.get(round).unwrap_or_default();
        let computed: Vec<_> = fieldcraft_parallel::map_grained(elements.len(), crate::analysis::GRAIN, |i| -> Result<_> {
            let e = elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let kernel = e.kernel(mesh.formulation)?;
            let at = |err| Error::element(e.label, err);
            let reluctivity = kernel.reluctivity(e.nu).map_err(at)?.data;
            let mag = if e.magnetization != [0.0, 0.0] { Some(kernel.magnetization(e.magnetization).map_err(at)?) } else { None };
            Ok((reluctivity, mag))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let k_entries: Vec<ElementMatrix<'_>> = elements
            .iter()
            .zip(&computed)
            .map(|(e, (reluctivity, _))| ElementMatrix::Block { nodes: &e.nodes, kinds: DofSet::MAGNETIC_POTENTIAL, data: reluctivity })
            .collect();
        scatter.add(&mut k, layout, &k_entries)?;
        for (e, (_, mag)) in elements.iter().zip(&computed) {
            if let Some(mag) = mag {
                add(&mut f, &e.nodes, mag);
            }
        }
    }
    // The elements that carry a current: a set around one is not vacuum even where it is air.
    let mut driven: BTreeSet<u32> = BTreeSet::new();
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        let Load::CurrentDensity { set, density } = load else { continue };
        for label in resolved.sets.get(set).map(|s| s.elements.as_slice()).unwrap_or_default() {
            let e = mesh
                .element(*label)
                .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {label} is not a plane element of the analysis")))?;
            let q = e.kernel(mesh.formulation)?.current(*density).map_err(|err| Error::element(e.label, err))?;
            add(&mut f, &e.nodes, &q);
            if *density != 0.0 {
                driven.insert(*label);
            }
        }
    }
    let fixed = prescribed(model, &resolved, &mesh, step)?;
    let budget = Budget { max_bytes: limits.max_store_entries().saturating_mul(8), pattern_entries: graph.entries(layout), matrices: 1 };
    let eqs = Reduction::ordered(layout, std::iter::empty(), &graph, &mesh.xyz, &[], |_| Ok(fixed), budget)?;
    if eqs.neq() == 0 {
        return Err(Error::Invalid("every magnetic potential is prescribed; there is nothing to solve".into()));
    }
    let [reduced] = eqs.reduce([&k])?;
    let factor = Factor::new(&UpperColumns::from_symmetric(&reduced), limits.max_factor_entries).map_err(|e| match e {
        FactorError::TooLarge { entries, limit } => Error::factor_limit(entries, limit),
        FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
        FactorError::Internal(what) => Error::Internal(what),
        FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
        FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => {
            let node = eqs.eq_dof.get(column).and_then(|d| mesh.layout.locate(*d)).map(|(slot, _)| slot);
            let label = node.and_then(|n| mesh.labels.get(n)).copied().unwrap_or(0);
            Error::Singular(format!(
                "the magnetic potential is undetermined at node {label}: no magnetic-potential boundary condition reaches its part of the model"
            ))
        }
    })?;
    let mut q = eqs.rhs(&f, &k);
    factor.solve(&mut q)?;
    let a = eqs.expand(&q, true);
    let mut energies = Vec::with_capacity(mesh.elements.len());
    let (b, elements) = fields(&mesh, &a, &mut energies)?;
    if !energies.iter().map(|e| e.energy).sum::<f64>().is_finite() {
        return Err(Error::Invalid("the total magnetic energy is not finite".into()));
    }
    let mut warnings = warnings;
    let bodies = body_forces(model, &resolved, &mesh, &a, &driven, &mut warnings)?;
    let stats = Stats { dofs: mesh.layout.dofs(), equations: eqs.neq(), factor_entries: factor.entries(), lanczos_vectors: 0 };
    if a.iter().any(|v| !v.is_finite()) || b.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::Invalid("the magnetic potential is not finite".into()));
    }
    Ok(MagnetostaticResult {
        formulation: mesh.formulation,
        step: step.name.clone(),
        nodes: mesh.labels,
        potential: a,
        b,
        elements,
        energies,
        bodies,
        stats,
        warnings,
    })
}

fn prescribed(model: &Model, resolved: &Resolved, mesh: &MagMesh, step: &Step) -> Result<Vec<Option<f64>>> {
    let mut out = vec![None; mesh.layout.dofs()];
    if mesh.formulation == MagnetostaticFormulation::AxisymmetricAphi {
        for (value, x) in out.iter_mut().zip(&mesh.xyz) {
            if x[0] == 0.0 {
                *value = Some(0.0);
            }
        }
    }
    for name in &step.boundary_conditions {
        let bc = model.boundary_condition(name).ok_or_else(|| Error::Invalid(format!("boundary condition `{name}` is missing")))?;
        let Some(v) = bc.value(MAGNETIC_POTENTIAL_DOF) else { continue };
        for &label in resolved.target_nodes(bc.target()) {
            let Some(n) = mesh.layout.node(label) else { continue };
            hold(out.get_mut(n), v, |old| format!("node {label} is held at both {old} and {v} (boundary condition `{name}` and another)"))?;
        }
    }
    Ok(out)
}

fn fields(mesh: &MagMesh, a: &[f64], energies: &mut Vec<ElementEnergy>) -> Result<(Vec<[f64; 3]>, Vec<ElementB>)> {
    let mut sum = vec![[0.0; 3]; mesh.labels.len()];
    let mut count = vec![0u32; mesh.labels.len()];
    let mut out = Vec::with_capacity(mesh.elements.len());
    let mut extrapolations: Vec<(ElementKind, Extrapolation)> = Vec::new();
    for e in &mesh.elements {
        let kernel = e.kernel(mesh.formulation)?;
        let at = |err| Error::element(e.label, err);
        let ae: Vec<f64> = e.nodes.iter().map(|n| a.get(*n).copied().unwrap_or(0.0)).collect();
        let (energy, density) = kernel.energy(e.nu, &ae).map_err(at)?;
        energies.push(ElementEnergy { label: e.label, energy, density });
        let points = kernel.b(&ae).map_err(at)?;
        let padded: Vec<[f64; 6]> = points.iter().map(|p| [p.b[0], p.b[1], p.b[2], 0.0, 0.0, 0.0]).collect();
        let index = match extrapolations.iter().position(|(k, _)| *k == e.kind) {
            Some(i) => i,
            None => {
                extrapolations.push((e.kind, extrapolation(kernel.ty, kernel.ty.full).map_err(at)?));
                extrapolations.len() - 1
            }
        };
        let nodal = extrapolations.get(index).map(|(_, x)| x.apply(&padded)).unwrap_or_default();
        for (i, (n, v)) in e.nodes.iter().zip(&nodal).enumerate() {
            let v = if mesh.formulation == MagnetostaticFormulation::AxisymmetricAphi && e.xyz.get(i).is_some_and(|x| x[0] == 0.0) {
                [0.0, kernel.axis_bz(&ae, i).map_err(at)?, 0.0]
            } else {
                [v[0], v[1], v[2]]
            };
            if let (Some(s), Some(c)) = (sum.get_mut(*n), count.get_mut(*n)) {
                for k in 0..3 {
                    s[k] += v[k];
                }
                *c += 1;
            }
        }
        out.push(ElementB { label: e.label, kind: e.kind, points });
    }
    let b = sum.iter().zip(&count).map(|(s, c)| s.map(|v| if *c > 0 { v / f64::from(*c) } else { 0.0 })).collect();
    Ok((b, out))
}

/// The stress over the air layer around each set (Coulomb 1983; Henrotte et al. 2004). A layer element
/// that is not vacuum or carries current leaves the set out with a warning: there the stress is
/// not divergence-free, so the layer's integral is not the force on the set.
fn body_forces(
    model: &Model,
    resolved: &Resolved,
    mesh: &MagMesh,
    a: &[f64],
    driven: &BTreeSet<u32>,
    warnings: &mut Vec<String>,
) -> Result<Vec<BodyForce>> {
    let all: BTreeSet<u32> = mesh.elements.iter().map(|e| e.label).collect();
    let mut out = Vec::new();
    // The virtual displacement must vanish on the exterior except on the
    // symmetry axis, whose revolved surface has zero area.
    let revolved = mesh.formulation == MagnetostaticFormulation::AxisymmetricAphi;
    let mut exterior = BTreeSet::new();
    if revolved {
        for edge in model.exterior_edges() {
            if let Some(nodes) = model.edge_nodes(edge)
                && nodes.iter().any(|n| model.node(*n).is_some_and(|p| p.xyz[0] != 0.0))
            {
                exterior.extend(nodes);
            }
        }
    }
    for (name, set) in resolved.sets.iter() {
        let body: BTreeSet<u32> = set.elements.iter().copied().filter(|l| mesh.element(*l).is_some()).collect();
        if body.is_empty() || body == all {
            continue;
        }
        let mut moved = vec![false; mesh.labels.len()];
        for label in &body {
            let Some(e) = mesh.element(*label) else { continue };
            for &n in &e.nodes {
                if let Some(m) = moved.get_mut(n) {
                    *m = true;
                }
            }
        }
        if exterior.iter().any(|n| mesh.layout.node(*n).and_then(|i| moved.get(i)).copied().unwrap_or(false)) {
            warnings.push(format!("set `{name}`: no axial force, the body touches the exterior boundary"));
            continue;
        }
        let touches = |e: &MagElem| e.nodes.iter().any(|n| moved.get(*n).copied().unwrap_or(false));
        let mut force = [0.0; 2];
        let mut torque = 0.0;
        let mut axial_force = 0.0;
        let mut layer = false;
        let mut refused = None;
        for e in mesh.elements.iter().filter(|e| !body.contains(&e.label) && touches(e)) {
            if !e.air || driven.contains(&e.label) {
                refused = Some(e.label);
                break;
            }
            let ae: Vec<f64> = e.nodes.iter().map(|n| a.get(*n).copied().unwrap_or(0.0)).collect();
            let flags: Vec<bool> = e.nodes.iter().map(|n| moved.get(*n).copied().unwrap_or(false)).collect();
            layer = true;
            if revolved {
                axial_force += e.kernel(mesh.formulation)?.axial_force(&ae, &flags).map_err(|err| Error::element(e.label, err))?;
                continue;
            }
            let (f, t) = e.kernel(mesh.formulation)?.shell_force(&ae, &flags).map_err(|err| Error::element(e.label, err))?;
            force[0] += f[0];
            force[1] += f[1];
            torque += t;
        }
        match refused {
            Some(label) => warnings.push(format!(
                "set `{name}`: no force or torque, element {label} at its surface is not air (permeability 1, no magnetization, no current)"
            )),
            None if revolved && !layer => warnings.push(format!("set `{name}`: no axial force, missing air layer")),
            None => {
                let load = if revolved {
                    if !axial_force.is_finite() {
                        return Err(Error::Invalid(format!("set `{name}`: non-finite axial force")));
                    }
                    MagneticBodyForce::Axisymmetric { axial_force }
                } else {
                    MagneticBodyForce::Planar { force, torque }
                };
                out.push(BodyForce { name: name.clone(), load });
            }
        }
    }
    Ok(out)
}
