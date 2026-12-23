//! Free-body section forces and moments across a cut plane or mortar tie of a solved static step.
//!
//! **Method.** Given a solved linear static (or coupled temperature–displacement) step and a
//! plane `(origin, normal)`, the selected elements are partitioned by their centroid into a
//! negative side (`n · (x_c − origin) < 0`) and a positive side (`n · (x_c − origin) > 0`);
//! elements crossing the plane go to one side by centroid. Nodes shared by elements on both sides
//! form the cut interface along the element boundaries adjacent to the plane (the resultant is
//! summed on that mesh boundary, not interpolated onto the geometric plane itself). At each cut
//! node, each element on a side contributes its internal nodal force and moment vector
//! `f_int,e = K_e u_e − f_elem,e`, where `f_elem,e` is assembled through the solver's own load
//! assembly ([`crate::system::assemble_loads`], [`crate::system::assemble_thermal_loads`], and
//! [`crate::system::InitialState::assemble_stress_loads`]) covering element volume, surface,
//! pipe-wall initial-strain, thermal-strain, and initial-stress loads (R. D. Cook, D. S. Malkus,
//! M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element Analysis*, 4th ed.,
//! Wiley 2002; O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu, *The Finite Element Method*, 7th ed.,
//! Butterworth-Heinemann 2013).
//!
//! Summing over the cut nodes gives the resultant force `F` and moment `M = Σ ((x − about) × f + m)`
//! about the reduction point `about`. By nodal equilibrium at unconstrained, unloaded cut nodes,
//! the negative-side and positive-side resultants cancel to machine round-off (`F_- + F_+ = 0`,
//! `M_- + M_+ = 0`). The negative side carries the Cauchy traction resultant on the cut with
//! outward normal `+normal` (`∫ σ · n dA`, positive in tension along `+normal`).

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::plane::Theory;
use fieldcraft_fem::{DofKind, DofSet};
use fieldcraft_model::{Model, Procedure, Resolved, Step};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, StaticResult};
use crate::system::{
    BALANCE_TOLERANCE, Bar, Elem, InitialState, LoadSink, Mesh, Section, Structural, StructuralKernel, assemble_loads, assemble_thermal_loads,
    kind_spread, temperature_loads, translation_block,
};
use crate::{Error, Limits, Result};

/// Minimum scaled norm component tolerance (`10⁴ × u`, `u = f64::EPSILON / 2`) for unit-vector
/// normalization; direction vectors are normalized after dividing by `max_i |n_i|` so arbitrarily
/// large or small finite normals (e.g. `1e200` or `1e-200`) never underflow or overflow.
const MIN_NORMAL: f64 = 1e-12; // unit-factors: dimensionless scaled-norm tolerance (10^4 * u)
/// Relative tolerance on signed distance to a cut plane (`10⁴ × u`, `u = f64::EPSILON / 2`) for
/// tie-breaking coplanar nodes relative to `mesh.coordinate_scale`.
const COPLANAR_TOL: f64 = 1e-12; // unit-factors: dimensionless relative coplanar tolerance (10^4 * u)

/// Which elements the cut plane is applied to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CutScope<'a> {
    /// Every analysed element in the model.
    All,
    /// Elements belonging to one named body.
    Body(&'a str),
    /// Elements belonging to one named set.
    Set(&'a str),
}

/// Resultant force and moment on one side of a tied interface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TieSide {
    pub nodes: usize,
    pub force: [f64; 3],
    pub moment: [f64; 3],
}

/// Free-body force and moment passing through a mortar tie.
#[derive(Debug, Clone, PartialEq)]
pub struct TieForceResult {
    pub tie: String,
    pub about: [f64; 3],
    pub secondary: TieSide,
    pub main: TieSide,
    pub sum_force: [f64; 3],
    pub sum_moment: [f64; 3],
    pub warnings: Vec<String>,
}

/// Resultant force and moment on one side of a free-body cut.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutSide {
    pub elements: usize,
    pub force: [f64; 3],
    pub moment: [f64; 3],
}

/// Free-body force and moment across a cut plane.
#[derive(Debug, Clone, PartialEq)]
pub struct CutForceResult {
    pub origin: [f64; 3],
    pub normal: [f64; 3],
    pub interface_center: [f64; 3],
    pub about: [f64; 3],
    pub cut_nodes: usize,
    pub negative: CutSide,
    pub positive: CutSide,
    pub sum_force: [f64; 3],
    pub sum_moment: [f64; 3],
    pub warnings: Vec<String>,
}

#[derive(Clone, Copy)]
enum ElementRef {
    Solid(usize),
    Truss(usize),
    Structural(usize),
}

/// Per-element consistent loads for the elements touching a cut or tied interface, collected
/// directly from [`assemble_loads`], [`assemble_thermal_loads`], and
/// [`InitialState::assemble_stress_loads`].
struct ElementLoads {
    solid_index: BTreeMap<usize, usize>,
    solid_by_label: BTreeMap<u32, usize>,
    solid_elems: Vec<usize>,
    solid: Vec<Vec<[f64; 3]>>,
    truss_index: BTreeMap<usize, usize>,
    truss: Vec<Vec<[f64; 3]>>,
    structural_index: BTreeMap<usize, usize>,
    structural_by_label: BTreeMap<u32, usize>,
    structural_elems: Vec<usize>,
    structural: Vec<Vec<[f64; 6]>>,
    nodal_loads: BTreeSet<u32>,
}

impl ElementLoads {
    fn build(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step, result: &StaticResult, touching: &[ElementRef]) -> Result<Self> {
        let mut loads = Self {
            solid_index: BTreeMap::new(),
            solid_by_label: BTreeMap::new(),
            solid_elems: Vec::new(),
            solid: Vec::new(),
            truss_index: BTreeMap::new(),
            truss: Vec::new(),
            structural_index: BTreeMap::new(),
            structural_by_label: BTreeMap::new(),
            structural_elems: Vec::new(),
            structural: Vec::new(),
            nodal_loads: BTreeSet::new(),
        };
        for &er in touching {
            match er {
                ElementRef::Solid(i) => {
                    if !loads.solid_index.contains_key(&i)
                        && let Some(e) = mesh.elements.get(i)
                    {
                        let slot = loads.solid.len();
                        loads.solid_index.insert(i, slot);
                        loads.solid_by_label.insert(e.label, slot);
                        loads.solid_elems.push(i);
                        loads.solid.push(vec![[0.0; 3]; e.nodes.len()]);
                    }
                }
                ElementRef::Truss(i) => {
                    if !loads.truss_index.contains_key(&i)
                        && let Some(t) = mesh.trusses.get(i)
                    {
                        let slot = loads.truss.len();
                        loads.truss_index.insert(i, slot);
                        loads.truss.push(vec![[0.0; 3]; t.nodes.len()]);
                    }
                }
                ElementRef::Structural(i) => {
                    if !loads.structural_index.contains_key(&i)
                        && let Some(s) = mesh.structural.get(i)
                    {
                        let slot = loads.structural.len();
                        loads.structural_index.insert(i, slot);
                        loads.structural_by_label.insert(s.label, slot);
                        loads.structural_elems.push(i);
                        loads.structural.push(vec![[0.0; 6]; s.nodes.len()]);
                    }
                }
            }
        }
        assemble_loads(model, resolved, mesh, step, &mut loads)?;
        let field = match step.procedure {
            Procedure::CoupledTemperatureDisplacement {} => result.temperature.as_ref().map(|t| t.iter().map(|v| Some(*v)).collect()),
            _ => temperature_loads(model, resolved, mesh, step)?,
        };
        let initial = InitialState::new(model, mesh, step, &mut Vec::new())?;
        if let Some(field) = &field {
            assemble_thermal_loads(mesh, field, &initial.temperature, &mut loads)?;
        }
        initial.assemble_stress_loads(mesh, &mut loads)?;
        Ok(loads)
    }

    fn solid_load(&self, idx: usize) -> &[[f64; 3]] {
        self.solid_index.get(&idx).and_then(|&k| self.solid.get(k)).map_or(&[], Vec::as_slice)
    }

    fn truss_load(&self, idx: usize) -> &[[f64; 3]] {
        self.truss_index.get(&idx).and_then(|&k| self.truss.get(k)).map_or(&[], Vec::as_slice)
    }

    fn structural_load(&self, idx: usize) -> &[[f64; 6]] {
        self.structural_index.get(&idx).and_then(|&k| self.structural.get(k)).map_or(&[], Vec::as_slice)
    }

    fn add_label_node(&mut self, mesh: &Mesh, elem_label: u32, slot: usize, f6: [f64; 6]) {
        if let Some(&k) = self.solid_by_label.get(&elem_label)
            && let Some(&elem_idx) = self.solid_elems.get(k)
            && let Some(e) = mesh.elements.get(elem_idx)
            && let Some(local) = e.nodes.iter().position(|n| *n == slot)
            && let Some(dst) = self.solid.get_mut(k).and_then(|v| v.get_mut(local))
        {
            for c in 0..3 {
                dst[c] += f6[c];
            }
            return;
        }
        if let Some(&k) = self.structural_by_label.get(&elem_label)
            && let Some(&elem_idx) = self.structural_elems.get(k)
            && let Some(s) = mesh.structural.get(elem_idx)
            && let Some(local) = s.nodes.iter().position(|n| *n == slot)
            && let Some(dst) = self.structural.get_mut(k).and_then(|v| v.get_mut(local))
        {
            for c in 0..6 {
                dst[c] += f6[c];
            }
        }
    }
}

impl LoadSink for ElementLoads {
    fn wants_solid(&self, idx: usize) -> bool {
        self.solid_index.contains_key(&idx)
    }

    fn wants_truss(&self, idx: usize) -> bool {
        self.truss_index.contains_key(&idx)
    }

    fn wants_structural(&self, idx: usize) -> bool {
        self.structural_index.contains_key(&idx)
    }

    fn wants_element_label(&self, label: u32) -> bool {
        self.solid_by_label.contains_key(&label) || self.structural_by_label.contains_key(&label)
    }

    fn solid(&mut self, _mesh: &Mesh, idx: usize, forces: &[[f64; 3]]) -> Result<()> {
        if let Some(&k) = self.solid_index.get(&idx)
            && let Some(dst) = self.solid.get_mut(k)
        {
            for (a, &b) in dst.iter_mut().zip(forces) {
                for c in 0..3 {
                    a[c] += b[c];
                }
            }
        }
        Ok(())
    }

    fn truss(&mut self, _mesh: &Mesh, idx: usize, forces: &[[f64; 3]]) -> Result<()> {
        if let Some(&k) = self.truss_index.get(&idx)
            && let Some(dst) = self.truss.get_mut(k)
        {
            for (a, &b) in dst.iter_mut().zip(forces) {
                for c in 0..3 {
                    a[c] += b[c];
                }
            }
        }
        Ok(())
    }

    fn structural(&mut self, _mesh: &Mesh, idx: usize, forces: &[f64]) -> Result<()> {
        if let Some(&k) = self.structural_index.get(&idx)
            && let Some(dst) = self.structural.get_mut(k)
        {
            for (i, a) in dst.iter_mut().enumerate() {
                for c in 0..6 {
                    a[c] += forces.get(i * 6 + c).copied().unwrap_or(0.0);
                }
            }
        }
        Ok(())
    }

    fn pipe_pressure(&mut self, mesh: &Mesh, idx: usize, _total: &[f64], initial_strain: &[f64]) -> Result<()> {
        self.structural(mesh, idx, initial_strain)
    }

    fn element_pressure(&mut self, mesh: &Mesh, elem_label: u32, slot: usize, v: [f64; 3]) -> Result<()> {
        self.add_label_node(mesh, elem_label, slot, [v[0], v[1], v[2], 0.0, 0.0, 0.0]);
        Ok(())
    }

    fn element_surface(
        &mut self,
        mesh: &Mesh,
        load_name: &str,
        elem_label: u32,
        slot: usize,
        node_label: u32,
        dofs: [Option<usize>; 3],
        v: [f64; 3],
        rotation: bool,
    ) -> Result<()> {
        for (dof, x) in dofs.into_iter().zip(v) {
            if dof.is_none() && x != 0.0 {
                return Err(Error::Invalid(format!(
                    "load `{load_name}`: node {node_label} of a 2D model takes forces in the XY plane and moments about Z"
                )));
            }
        }
        let f6 = if rotation { [0.0, 0.0, 0.0, v[0], v[1], v[2]] } else { [v[0], v[1], v[2], 0.0, 0.0, 0.0] };
        self.add_label_node(mesh, elem_label, slot, f6);
        Ok(())
    }

    fn nodal(&mut self, _mesh: &Mesh, _load_name: &str, node_label: u32, _dofs: [Option<usize>; 3], v: [f64; 3]) -> Result<()> {
        if v.iter().any(|&x| x != 0.0) {
            self.nodal_loads.insert(node_label);
        }
        Ok(())
    }
}

/// Reconstruct the global displacement vector `u` from a `StaticResult`, verifying mesh match.
pub(crate) fn reconstruct_u(mesh: &Mesh, result: &StaticResult) -> Result<Vec<f64>> {
    if mesh.labels != result.nodes || result.displacement.len() != mesh.labels.len() || result.rotation.len() != mesh.labels.len() {
        return Err(Error::Invalid("the model's mesh does not match the stored result; solve the step again".into()));
    }
    let mut u = vec![0.0; mesh.dofs()];
    for (n, (disp, rot)) in result.displacement.iter().zip(&result.rotation).enumerate() {
        for c in 0..3 {
            if let Some(k) = DofKind::translation(c)
                && let Some(d) = mesh.layout.dof(n, k)
            {
                u[d] = disp[c];
            }
            if let Some(k) = DofKind::rotation(c)
                && let Some(d) = mesh.layout.dof(n, k)
            {
                u[d] = rot[c];
            }
        }
    }
    for (k, pt) in mesh.points.iter().enumerate() {
        let pr = result
            .reference_points
            .iter()
            .find(|r| r.name == pt.name)
            .ok_or_else(|| Error::Invalid(format!("reference point `{}` is missing from the stored result; solve the step again", pt.name)))?;
        let slot = mesh.layout.point_slot(k);
        for c in 0..6 {
            if let Some(kind) = DofKind::from_direction(c)
                && let Some(d) = mesh.layout.dof(slot, kind)
            {
                u[d] = pr.displacement[c];
            }
        }
    }
    Ok(u)
}

fn solid_nodal_forces(mesh: &Mesh, u: &[f64], elem_load: &[[f64; 3]], e: &Elem) -> Result<Vec<[f64; 6]>> {
    let kernel = e.kernel()?;
    let kinds = kernel.dofs().node;
    let stride = kinds.len();
    let dofs = e.dofs(&mesh.layout, kinds)?;
    let ue: Vec<f64> = dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
    let f = kernel.stiffness(&e.d).map_err(|err| Error::element(e.label, err))?.mul_vec(&ue);
    Ok((0..e.nodes.len())
        .map(|i| {
            let l = elem_load.get(i).copied().unwrap_or([0.0; 3]);
            let mut v = [0.0; 6];
            for c in 0..stride.min(3) {
                v[c] = f.get(i * stride + c).copied().unwrap_or(0.0) - l[c];
            }
            v
        })
        .collect())
}

fn truss_nodal_forces(mesh: &Mesh, u: &[f64], elem_load: &[[f64; 3]], t: &Bar) -> Result<Vec<[f64; 6]>> {
    let truss = t.truss()?;
    let kinds = mesh.translation_kinds();
    let stride = kinds.len();
    let dofs = mesh.layout.element_dofs(&t.nodes, kinds).ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", t.label)))?;
    let ue: Vec<f64> = dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
    let k_full = truss.stiffness(t.young, t.area).map_err(|err| Error::element(t.label, err))?;
    let k = translation_block(&k_full.data, t.nodes.len(), kinds);
    let m = dofs.len();
    let f: Vec<f64> = (0..m).map(|r| (0..m).map(|c| k.get(r * m + c).copied().unwrap_or(0.0) * ue.get(c).copied().unwrap_or(0.0)).sum()).collect();
    Ok((0..t.nodes.len())
        .map(|i| {
            let l = elem_load.get(i).copied().unwrap_or([0.0; 3]);
            let mut v = [0.0; 6];
            for c in 0..stride.min(3) {
                v[c] = f.get(i * stride + c).copied().unwrap_or(0.0) - l[c];
            }
            v
        })
        .collect())
}

fn structural_nodal_forces(mesh: &Mesh, u: &[f64], elem_load: &[[f64; 6]], s: &Structural) -> Result<Vec<[f64; 6]>> {
    let at = |err| Error::element(s.label, err);
    let structural = mesh.structural_kinds();
    let dofs = mesh.layout.element_dofs(&s.nodes, structural).ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", s.label)))?;
    let own: Vec<f64> = dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
    let ue = kind_spread(&own, s.nodes.len(), DofSet::STRUCTURAL, structural);
    let kernel = s.kernel()?;
    if matches!(kernel, StructuralKernel::AxiShell(_)) {
        return Err(Error::NotSupported(format!("free-body forces on axisymmetric shell element {}", s.label)));
    }
    let f = kernel.stiffness().map_err(at)?.mul_vec(&ue);
    Ok((0..s.nodes.len())
        .map(|i| {
            let l = elem_load.get(i).copied().unwrap_or([0.0; 6]);
            std::array::from_fn(|c| f.get(i * 6 + c).copied().unwrap_or(0.0) - l[c])
        })
        .collect())
}

fn elem_nodes(mesh: &Mesh, er: ElementRef) -> &[usize] {
    match er {
        ElementRef::Solid(i) => mesh.elements.get(i).map_or(&[], |e| e.nodes.as_slice()),
        ElementRef::Truss(i) => mesh.trusses.get(i).map_or(&[], |t| t.nodes.as_slice()),
        ElementRef::Structural(i) => mesh.structural.get(i).map_or(&[], |s| s.nodes.as_slice()),
    }
}

fn elem_nodal_forces(mesh: &Mesh, u: &[f64], loads: &ElementLoads, er: ElementRef) -> Result<Vec<[f64; 6]>> {
    match er {
        ElementRef::Solid(i) => {
            let e = mesh.elements.get(i).ok_or_else(|| Error::Internal("solid element index".into()))?;
            solid_nodal_forces(mesh, u, loads.solid_load(i), e)
        }
        ElementRef::Truss(i) => {
            let t = mesh.trusses.get(i).ok_or_else(|| Error::Internal("truss element index".into()))?;
            truss_nodal_forces(mesh, u, loads.truss_load(i), t)
        }
        ElementRef::Structural(i) => {
            let s = mesh.structural.get(i).ok_or_else(|| Error::Internal("structural element index".into()))?;
            structural_nodal_forces(mesh, u, loads.structural_load(i), s)
        }
    }
}

fn check_unsupported(mesh: &Mesh, scoped: &[ElementRef]) -> Result<()> {
    if mesh.theory == Some(Theory::Axisymmetric) {
        return Err(Error::NotSupported("free-body cut forces on axisymmetric models".into()));
    }
    for &er in scoped {
        match er {
            ElementRef::Solid(i) => {
                if let Some(e) = mesh.elements.get(i)
                    && (e.theory == Some(Theory::Axisymmetric) || e.twist)
                {
                    return Err(Error::NotSupported(format!("free-body cut forces on axisymmetric element {}", e.label)));
                }
            }
            ElementRef::Structural(i) => {
                if let Some(s) = mesh.structural.get(i)
                    && matches!(s.section, Section::AxiShell(_))
                {
                    return Err(Error::NotSupported(format!("free-body cut forces on axisymmetric shell element {}", s.label)));
                }
            }
            ElementRef::Truss(_) => {}
        }
    }
    Ok(())
}

fn scope_elements(model: &Model, resolved: &Resolved, mesh: &Mesh, scope: CutScope<'_>) -> Result<Vec<ElementRef>> {
    let filter: Option<BTreeSet<u32>> = match scope {
        CutScope::All => None,
        CutScope::Body(name) => {
            let labels: BTreeSet<u32> = model.body_elements(name).into_iter().collect();
            if labels.is_empty() {
                return Err(Error::Invalid(format!("body `{name}` has no mesh elements")));
            }
            Some(labels)
        }
        CutScope::Set(name) => {
            let set = resolved.sets.get(name).ok_or_else(|| Error::Invalid(format!("set `{name}` is not resolved")))?;
            if set.elements.is_empty() {
                return Err(Error::Invalid(format!("set `{name}` has no elements to cut")));
            }
            Some(set.elements.iter().copied().collect())
        }
    };
    let keep = |label: u32| filter.as_ref().is_none_or(|f| f.contains(&label));
    let mut out = Vec::new();
    for (i, e) in mesh.elements.iter().enumerate() {
        if keep(e.label) {
            out.push(ElementRef::Solid(i));
        }
    }
    for (i, t) in mesh.trusses.iter().enumerate() {
        if keep(t.label) {
            out.push(ElementRef::Truss(i));
        }
    }
    for (i, s) in mesh.structural.iter().enumerate() {
        if keep(s.label) {
            out.push(ElementRef::Structural(i));
        }
    }
    if out.is_empty() {
        return Err(Error::Invalid(match scope {
            CutScope::All => "the model has no analysed elements".into(),
            CutScope::Body(name) => format!("body `{name}` has no analysed elements"),
            CutScope::Set(name) => format!("set `{name}` has no analysed elements"),
        }));
    }
    Ok(out)
}

fn nodal_centroid(xyz: &[[f64; 3]], nodes: &[usize]) -> [f64; 3] {
    if nodes.is_empty() {
        return [0.0; 3];
    }
    let count = nodes.len() as f64;
    let mut c = [0.0; 3];
    for &n in nodes {
        if let Some(xyz_n) = xyz.get(n) {
            for k in 0..3 {
                c[k] += xyz_n[k] / count;
            }
        }
    }
    c
}

fn add_nodal_about(force: &mut [f64; 3], moment: &mut [f64; 3], x: [f64; 3], about: [f64; 3], f: &[f64; 6]) {
    let r = [x[0] - about[0], x[1] - about[1], x[2] - about[2]];
    force[0] += f[0];
    force[1] += f[1];
    force[2] += f[2];
    moment[0] += r[1] * f[2] - r[2] * f[1] + f[3];
    moment[1] += r[2] * f[0] - r[0] * f[2] + f[4];
    moment[2] += r[0] * f[1] - r[1] * f[0] + f[5];
}

fn sides_imbalanced_scaled(sum_f: [f64; 3], sum_m: [f64; 3], f_scale: f64, m_scale: f64) -> bool {
    let f_err = sum_f.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let m_err = sum_m.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    (f_scale > 0.0 && f_err > BALANCE_TOLERANCE * f_scale) || (m_scale > 0.0 && m_err > BALANCE_TOLERANCE * m_scale)
}

fn sides_imbalanced(a_f: [f64; 3], a_m: [f64; 3], b_f: [f64; 3], b_m: [f64; 3], sum_f: [f64; 3], sum_m: [f64; 3]) -> bool {
    let f_scale = a_f.iter().chain(&b_f).fold(0.0_f64, |m, v| m.max(v.abs()));
    let m_scale = a_m.iter().chain(&b_m).fold(0.0_f64, |m, v| m.max(v.abs()));
    sides_imbalanced_scaled(sum_f, sum_m, f_scale, m_scale)
}

fn points_span(pts: impl Iterator<Item = [f64; 3]>) -> f64 {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for p in pts {
        any = true;
        for c in 0..3 {
            min[c] = min[c].min(p[c]);
            max[c] = max[c].max(p[c]);
        }
    }
    if !any {
        return 0.0;
    }
    let (dx, dy, dz) = (max[0] - min[0], max[1] - min[1], max[2] - min[2]);
    libm::sqrt(dx * dx + dy * dy + dz * dz)
}

fn all_mesh_elements(mesh: &Mesh) -> Vec<ElementRef> {
    let mut out = Vec::with_capacity(mesh.elements.len() + mesh.trusses.len() + mesh.structural.len());
    out.extend((0..mesh.elements.len()).map(ElementRef::Solid));
    out.extend((0..mesh.trusses.len()).map(ElementRef::Truss));
    out.extend((0..mesh.structural.len()).map(ElementRef::Structural));
    out
}

/// Free-body resultant force and moment across a cut plane `(origin, normal)` of a solved static
/// step (`result`). Elements are partitioned by centroid relative to the plane, and internal nodal
/// forces are summed at the shared element boundary nodes between the two sides (not interpolated
/// on the geometric plane itself).
pub fn cut_forces(
    model: &Model,
    result: &StaticResult,
    origin: [f64; 3],
    normal: [f64; 3],
    about: Option<[f64; 3]>,
    scope: CutScope<'_>,
) -> Result<CutForceResult> {
    fieldcraft_model::progress::check()?;
    if result.nonlinear.is_some() {
        return Err(Error::NotSupported("free-body cut forces for nonlinear static steps".into()));
    }
    if origin.iter().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("cut plane origin must be finite".into()));
    }
    let max_abs = normal.iter().fold(0.0_f64, |m, &c| m.max(c.abs()));
    if normal.iter().any(|c| !c.is_finite()) || !(max_abs > 0.0 && max_abs.is_finite()) {
        return Err(Error::Invalid("cut plane normal must be finite and non-zero".into()));
    }
    let scaled = normal.map(|c| c / max_abs);
    let s_len = (scaled[0] * scaled[0] + scaled[1] * scaled[1] + scaled[2] * scaled[2]).sqrt();
    if !s_len.is_finite() || s_len <= MIN_NORMAL {
        return Err(Error::Invalid("cut plane normal must be finite and non-zero".into()));
    }
    let normal = scaled.map(|c| c / s_len);
    if let Some(a) = about
        && a.iter().any(|c| !c.is_finite())
    {
        return Err(Error::Invalid("moment reduction point `about` must be finite".into()));
    }

    let resolved = model.resolve()?;
    let step = model.select_step(
        Some(&result.step),
        |p| matches!(p, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}),
        "static or coupled temperature–displacement",
    )?;
    let max_dofs = Limits::MAX_DOFS.max(result.stats.dofs);
    let mesh = Mesh::new(model, &resolved, max_dofs)?;
    let u = reconstruct_u(&mesh, result)?;
    let scoped = scope_elements(model, &resolved, &mesh, scope)?;
    check_unsupported(&mesh, &scoped)?;

    let tol = COPLANAR_TOL * mesh.coordinate_scale.max(1.0);
    // Orient with a canonical sign (positive on the largest-magnitude normal component) before
    // breaking ties on coplanar element centroids, then swap sides if the caller flipped it, so
    // `normal` and `-normal` partition the exact same cut interface.
    let (dom_idx, _) = normal.iter().enumerate().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs())).unwrap_or((0, &normal[0]));
    let reversed = normal.get(dom_idx).is_some_and(|&c| c < 0.0);
    let canon_normal = if reversed { normal.map(|c| -c) } else { normal };
    let dist =
        |xyz: [f64; 3]| (xyz[0] - origin[0]) * canon_normal[0] + (xyz[1] - origin[1]) * canon_normal[1] + (xyz[2] - origin[2]) * canon_normal[2];

    let mut neg_elems = Vec::new();
    let mut pos_elems = Vec::new();
    let mut tied_elems = Vec::new();
    for &er in &scoped {
        let nodes = elem_nodes(&mesh, er);
        if nodes.is_empty() {
            continue;
        }
        let mut sum_d = 0.0;
        let (mut has_neg, mut has_pos) = (false, false);
        for &n in nodes {
            if let Some(&xyz) = mesh.xyz.get(n) {
                let d = dist(xyz);
                sum_d += d;
                if d < -tol {
                    has_neg = true;
                } else if d > tol {
                    has_pos = true;
                }
            }
        }
        let d_bar = sum_d / nodes.len() as f64;
        if d_bar < -tol {
            neg_elems.push(er);
        } else if d_bar > tol {
            pos_elems.push(er);
        } else if has_neg || has_pos {
            tied_elems.push(er);
        }
    }

    let had_tied = !tied_elems.is_empty();
    if neg_elems.is_empty() && !pos_elems.is_empty() {
        neg_elems.extend(tied_elems);
    } else if pos_elems.is_empty() && !neg_elems.is_empty() {
        pos_elems.extend(tied_elems);
    } else {
        neg_elems.extend(tied_elems);
    }
    if reversed {
        std::mem::swap(&mut neg_elems, &mut pos_elems);
    }

    let mut neg_nodes = BTreeSet::new();
    for &er in &neg_elems {
        neg_nodes.extend(elem_nodes(&mesh, er).iter().copied());
    }
    let mut pos_nodes = BTreeSet::new();
    for &er in &pos_elems {
        pos_nodes.extend(elem_nodes(&mesh, er).iter().copied());
    }
    let cut_nodes: Vec<usize> = neg_nodes.intersection(&pos_nodes).copied().collect();
    if cut_nodes.is_empty() {
        return Err(Error::Invalid(if neg_elems.is_empty() || pos_elems.is_empty() {
            if had_tied {
                "the cut plane crosses a single layer of elements without dividing an element interface (refine the mesh or move the plane)".into()
            } else {
                "the cut plane meets no elements (every selected element lies on one side of the plane)".into()
            }
        } else {
            "the cut plane passes between disconnected parts and crosses no elements".into()
        }));
    }

    let interface_center = nodal_centroid(&mesh.xyz, &cut_nodes);
    let about = about.unwrap_or(interface_center);

    let mut is_cut = vec![false; mesh.labels.len()];
    for &n in &cut_nodes {
        if let Some(flag) = is_cut.get_mut(n) {
            *flag = true;
        }
    }

    let neg_touching: Vec<ElementRef> =
        neg_elems.iter().copied().filter(|&er| elem_nodes(&mesh, er).iter().any(|n| is_cut.get(*n).copied().unwrap_or(false))).collect();
    let pos_touching: Vec<ElementRef> =
        pos_elems.iter().copied().filter(|&er| elem_nodes(&mesh, er).iter().any(|n| is_cut.get(*n).copied().unwrap_or(false))).collect();
    let all_touching: Vec<ElementRef> = neg_touching.iter().chain(&pos_touching).copied().collect();

    let loads = ElementLoads::build(model, &resolved, &mesh, step, result, &all_touching)?;
    let sum_side = |total_elems: usize, touching: Vec<ElementRef>| -> Result<(CutSide, BTreeMap<usize, [f64; 6]>)> {
        let computed = parallel::map_grained(touching.len(), GRAIN, |i| -> Result<Vec<[f64; 6]>> {
            let Some(&er) = touching.get(i) else { return Err(Error::Internal("cut element index".into())) };
            elem_nodal_forces(&mesh, &u, &loads, er)
        });
        let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
        let mut by_node: BTreeMap<usize, [f64; 6]> = BTreeMap::new();
        for (er, nodal) in touching.into_iter().zip(computed) {
            let nodal = nodal?;
            for (&n, f) in elem_nodes(&mesh, er).iter().zip(&nodal) {
                if !is_cut.get(n).copied().unwrap_or(false) {
                    continue;
                }
                let x = mesh.xyz.get(n).copied().ok_or_else(|| Error::Internal(format!("cut node {n} missing coordinates")))?;
                add_nodal_about(&mut force, &mut moment, x, about, f);
                let entry = by_node.entry(n).or_insert([0.0; 6]);
                for c in 0..6 {
                    entry[c] += f[c];
                }
            }
        }
        Ok((CutSide { elements: total_elems, force, moment }, by_node))
    };

    let (negative, neg_by_node) = sum_side(neg_elems.len(), neg_touching)?;
    let (positive, pos_by_node) = sum_side(pos_elems.len(), pos_touching)?;
    let sum_force = [0, 1, 2].map(|c| negative.force[c] + positive.force[c]);
    let sum_moment = [0, 1, 2].map(|c| negative.moment[c] + positive.moment[c]);
    let mut cut_span = points_span(cut_nodes.iter().filter_map(|&n| mesh.xyz.get(n).copied()));
    if cut_span == 0.0 {
        cut_span = points_span(all_touching.iter().flat_map(|&er| elem_nodes(&mesh, er).iter().filter_map(|&n| mesh.xyz.get(n).copied())));
    }
    let mut max_node_f = 0.0_f64;
    let mut max_node_m = 0.0_f64;
    for &n in &cut_nodes {
        for side in [neg_by_node.get(&n), pos_by_node.get(&n)].into_iter().flatten() {
            for c in 0..3 {
                max_node_f = max_node_f.max(side[c].abs());
                max_node_m = max_node_m.max(side[c + 3].abs());
            }
        }
    }
    let node_m_scale = max_node_m.max(max_node_f * cut_span);
    let total_f_scale = negative.force.iter().chain(&positive.force).fold(0.0_f64, |m, v| m.max(v.abs()));
    let total_m_scale = negative.moment.iter().chain(&positive.moment).fold(0.0_f64, |m, v| m.max(v.abs())).max(total_f_scale * cut_span);
    let has_nodal_load = cut_nodes.iter().any(|&n| mesh.labels.get(n).is_some_and(|lbl| loads.nodal_loads.contains(lbl)));
    let node_imbalanced = cut_nodes.iter().any(|&n| {
        let nf = neg_by_node.get(&n).copied().unwrap_or([0.0; 6]);
        let pf = pos_by_node.get(&n).copied().unwrap_or([0.0; 6]);
        let sum_f = [0, 1, 2].map(|c| nf[c] + pf[c]);
        let sum_m = [3, 4, 5].map(|c| nf[c] + pf[c]);
        sides_imbalanced_scaled(sum_f, sum_m, max_node_f, node_m_scale)
    });
    let mut warnings = Vec::new();
    if has_nodal_load || node_imbalanced || sides_imbalanced_scaled(sum_force, sum_moment, total_f_scale, total_m_scale) {
        warnings.push(
            "the two sides of the cut do not cancel to round-off: external nodal loads, boundary-condition reactions, couplings, or elements outside the selection act at the cut nodes"
                .into(),
        );
    }

    Ok(CutForceResult { origin, normal, interface_center, about, cut_nodes: cut_nodes.len(), negative, positive, sum_force, sum_moment, warnings })
}

/// Free-body resultant force and moment passing through mortar tie `tie_name` of a solved
/// static step (`result`).
///
/// Sums element internal nodal forces at the tie's participating `secondary` nodes and at its
/// coupled `main` nodes. `about` defaults to the centroid of the participating secondary nodes.
/// By equilibrium at unloaded, unconstrained tie nodes, `secondary` carries the resultant exerted
/// on the secondary surface by the main surface, and `secondary + main == 0` to round-off.
pub fn tie_forces(model: &Model, result: &StaticResult, tie_name: &str, about: Option<[f64; 3]>) -> Result<TieForceResult> {
    fieldcraft_model::progress::check()?;
    if result.nonlinear.is_some() {
        return Err(Error::NotSupported("free-body tie forces for nonlinear static steps".into()));
    }
    if model.tie(tie_name).is_none() {
        return Err(Error::Invalid(format!("no tie `{tie_name}`")));
    }
    if let Some(a) = about
        && a.iter().any(|c| !c.is_finite())
    {
        return Err(Error::Invalid("moment reduction point `about` must be finite".into()));
    }

    let resolved = model.resolve()?;
    let step = model.select_step(
        Some(&result.step),
        |p| matches!(p, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}),
        "static or coupled temperature–displacement",
    )?;
    let max_dofs = Limits::MAX_DOFS.max(result.stats.dofs);
    let mesh = Mesh::new(model, &resolved, max_dofs)?;
    let u = reconstruct_u(&mesh, result)?;
    let tied = crate::tie::participants(model, &resolved, &mesh, tie_name)?;
    if tied.secondary.is_empty() || tied.main.is_empty() {
        return Err(Error::Invalid(format!("tie `{tie_name}` ties no secondary nodes within its position tolerance")));
    }

    let about = about.unwrap_or_else(|| nodal_centroid(&mesh.xyz, &tied.secondary));
    let mut is_tie_node = vec![false; mesh.labels.len()];
    for &n in tied.secondary.iter().chain(&tied.main) {
        if let Some(flag) = is_tie_node.get_mut(n) {
            *flag = true;
        }
    }

    let touching: Vec<ElementRef> = all_mesh_elements(&mesh)
        .into_iter()
        .filter(|&er| elem_nodes(&mesh, er).iter().any(|n| is_tie_node.get(*n).copied().unwrap_or(false)))
        .collect();
    check_unsupported(&mesh, &touching)?;

    let loads = ElementLoads::build(model, &resolved, &mesh, step, result, &touching)?;
    let computed = parallel::map_grained(touching.len(), GRAIN, |i| -> Result<Vec<[f64; 6]>> {
        let Some(&er) = touching.get(i) else { return Err(Error::Internal("tie element index".into())) };
        elem_nodal_forces(&mesh, &u, &loads, er)
    });

    let mut nodal: BTreeMap<usize, [f64; 6]> = BTreeMap::new();
    for (er, forces) in touching.into_iter().zip(computed) {
        let forces = forces?;
        for (&n, f) in elem_nodes(&mesh, er).iter().zip(&forces) {
            if !is_tie_node.get(n).copied().unwrap_or(false) {
                continue;
            }
            let entry = nodal.entry(n).or_insert([0.0; 6]);
            for c in 0..6 {
                entry[c] += f[c];
            }
        }
    }

    let reduce_side = |nodes: &[usize]| -> Result<TieSide> {
        let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
        for &n in nodes {
            if let Some(f) = nodal.get(&n) {
                let x = mesh.xyz.get(n).copied().ok_or_else(|| Error::Internal(format!("tie node {n} missing coordinates")))?;
                add_nodal_about(&mut force, &mut moment, x, about, f);
            }
        }
        Ok(TieSide { nodes: nodes.len(), force, moment })
    };

    let secondary = reduce_side(&tied.secondary)?;
    let main = reduce_side(&tied.main)?;
    let sum_force = [0, 1, 2].map(|c| secondary.force[c] + main.force[c]);
    let sum_moment = [0, 1, 2].map(|c| secondary.moment[c] + main.moment[c]);
    let has_tie_nodal_load = tied.secondary.iter().chain(&tied.main).any(|&n| mesh.labels.get(n).is_some_and(|lbl| loads.nodal_loads.contains(lbl)));

    let mut warnings = Vec::new();
    if tied.untied > 0 {
        warnings
            .push(format!("tie `{tie_name}`: {} secondary node(s) have no main face within the position tolerance and were left out", tied.untied));
    }
    if tied.shared > 0 {
        warnings.push(format!(
            "tie `{tie_name}`: {} secondary node(s) are shared with other ties; the force on them includes every shared tie",
            tied.shared
        ));
    }
    if has_tie_nodal_load || sides_imbalanced(secondary.force, secondary.moment, main.force, main.moment, sum_force, sum_moment) {
        warnings.push(
            "the two sides of the tie do not cancel to round-off: external nodal loads, boundary-condition reactions, couplings, or another tie act directly on the tie nodes"
                .into(),
        );
    }

    Ok(TieForceResult { tie: tie_name.to_string(), about, secondary, main, sum_force, sum_moment, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve_static;
    use fieldcraft_model::{
        BeamProfile, BoundaryCondition, Distribution, Elastic, ElementKind, Formulation, Load, Material, Procedure, Section, SectionKind, Set, Step,
        Target, Thermal,
    };

    fn close_vec(a: [f64; 3], b: [f64; 3], tol: f64) {
        for c in 0..3 {
            assert!((a[c] - b[c]).abs() <= tol, "component {c}: got {:?}, expected {:?} (tol {tol:.3e})", a, b);
        }
    }

    fn cantilever_beam(kind: ElementKind) -> (Model, StaticResult) {
        let mut model = Model::default();
        let n_elems = 4u32;
        let step_count = if kind == ElementKind::Beam3 { 2 * n_elems } else { n_elems };
        let length = 10.0;
        for i in 0..=step_count {
            model.set_node(i + 1, [length * f64::from(i) / f64::from(step_count), 0.0, 0.0]).unwrap();
        }
        let mut elems = Vec::new();
        for e in 0..n_elems {
            let label = e + 1;
            let nodes = if kind == ElementKind::Beam3 { vec![2 * e + 1, 2 * e + 3, 2 * e + 2] } else { vec![e + 1, e + 2] };
            model.set_element(label, kind, nodes).unwrap();
            elems.push(label);
        }
        let tip = step_count + 1;
        model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        model.add_set("tip", Set { nodes: vec![tip], ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "beam",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.1, height: 0.2 }, orientation: [0.0, 1.0, 0.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model
            .add_load("tip_force", Load::Force { target: Target::Set("tip".into()), vector: [200.0, 0.0, -500.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("tip_force".into());
        model.add_step(step, None).unwrap();
        let res = solve_static(&model, None, &Limits::default()).unwrap();
        (model, res)
    }

    #[test]
    fn cantilever_beam_gives_exact_shear_and_linear_moment_everywhere() {
        for kind in [ElementKind::Beam2, ElementKind::Beam3] {
            let (model, res) = cantilever_beam(kind);
            for x in [1.25, 2.5, 5.0, 6.25, 7.5, 8.75] {
                let cut = cut_forces(&model, &res, [x, 0.0, 0.0], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
                let expected_m = 500.0 * (10.0 - cut.about[0]);
                close_vec(cut.negative.force, [200.0, 0.0, -500.0], 1e-8);
                close_vec(cut.negative.moment, [0.0, expected_m, 0.0], 1e-7);
                close_vec(cut.positive.force, [-200.0, 0.0, 500.0], 1e-8);
                close_vec(cut.positive.moment, [0.0, -expected_m, 0.0], 1e-7);
                close_vec(cut.sum_force, [0.0, 0.0, 0.0], 1e-8);
                close_vec(cut.sum_moment, [0.0, 0.0, 0.0], 1e-7);
                assert!(cut.warnings.is_empty(), "{:?}", cut.warnings);
            }
            // Explicit reduction point shifts moment by (about - origin) × (-F) = (x_cut - x_about) × F.
            let cut_origin = cut_forces(&model, &res, [5.0, 0.0, 0.0], [1.0, 0.0, 0.0], Some([0.0, 0.0, 0.0]), CutScope::All).unwrap();
            assert_eq!(cut_origin.about, [0.0, 0.0, 0.0]);
            close_vec(cut_origin.negative.moment, [0.0, 5000.0, 0.0], 1e-7);
            close_vec(cut_origin.sum_moment, [0.0, 0.0, 0.0], 1e-8);
        }
    }

    #[test]
    fn shell_cantilever_gives_exact_shear_and_moment() {
        let mut model = Model::default();
        // 4 quad4 elements along X from 0 to 4, width 1 in Y (y in [0, 1]), thickness 0.1.
        for i in 0..=4u32 {
            model.set_node(2 * i + 1, [f64::from(i), 0.0, 0.0]).unwrap();
            model.set_node(2 * i + 2, [f64::from(i), 1.0, 0.0]).unwrap();
        }
        for e in 0..4u32 {
            let n = 2 * e + 1;
            model.set_element(e + 1, ElementKind::Quad4, vec![n, n + 2, n + 3, n + 1]).unwrap();
        }
        model.add_set("all", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
        model.add_set("tip", Set { nodes: vec![9, 10], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 100e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "shell",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model
            .add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -100.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("push".into());
        model.add_step(step, None).unwrap();
        let res = solve_static(&model, None, &Limits::default()).unwrap();

        for x in [1.0, 2.0, 3.0] {
            let cut = cut_forces(&model, &res, [x, 0.5, 0.0], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
            assert_eq!(cut.about, [x, 0.5, 0.0]);
            close_vec(cut.negative.force, [0.0, 0.0, -100.0], 1e-8);
            close_vec(cut.negative.moment, [0.0, 100.0 * (4.0 - x), 0.0], 1e-7);
            close_vec(cut.sum_force, [0.0, 0.0, 0.0], 1e-9);
            close_vec(cut.sum_moment, [0.0, 0.0, 0.0], 1e-8);
        }
    }

    #[test]
    fn solid_cantilever_and_gravity_cancel_and_match_exact_resultant() {
        let mut model = Model::default();
        // 4 hex8 elements along X: x in [0, 4], y in [0, 1], z in [0, 1].
        for i in 0..=4u32 {
            let base = 4 * i + 1;
            let x = f64::from(i);
            model.set_node(base, [x, 0.0, 0.0]).unwrap();
            model.set_node(base + 1, [x, 1.0, 0.0]).unwrap();
            model.set_node(base + 2, [x, 1.0, 1.0]).unwrap();
            model.set_node(base + 3, [x, 0.0, 1.0]).unwrap();
        }
        for e in 0..4u32 {
            let a = 4 * e + 1;
            let b = 4 * (e + 1) + 1;
            model.set_element(e + 1, ElementKind::Hex8, vec![a, b, b + 1, a + 1, a + 3, b + 3, b + 2, a + 2]).unwrap();
        }
        model.add_set("all", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        model.add_set("front", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        model.add_set("tip", Set { nodes: vec![17, 18, 19, 20], ..Set::default() }).unwrap();
        model
            .add_material(
                "Mat",
                Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), density: Some(1000.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model.add_load("grav", Load::Gravity { acceleration: [0.0, 0.0, -10.0], set: None }).unwrap();
        let mut step = Step::new("Grav", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("grav".into());
        model.add_step(step, None).unwrap();
        let res = solve_static(&model, None, &Limits::default()).unwrap();

        // Weight per unit length = 1000 * 1 * 1 * 10 = 10_000 N/m. At x = 2: remaining length = 2 -> Fz = -20_000, My = +20_000 * 1 = +20_000.
        let cut = cut_forces(&model, &res, [2.0, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(cut.negative.force, [0.0, 0.0, -20_000.0], 1e-6);
        close_vec(cut.negative.moment, [0.0, 20_000.0, 0.0], 1e-5);
        close_vec(cut.sum_force, [0.0, 0.0, 0.0], 1e-7);
        close_vec(cut.sum_moment, [0.0, 0.0, 0.0], 1e-6);

        // Set-scoped cut inside "front" (elements 1, 2) at x = 1.0 still gives exact total weight of x in [1, 4] = -30_000 N.
        let scoped = cut_forces(&model, &res, [1.0, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::Set("front")).unwrap();
        close_vec(scoped.negative.force, [0.0, 0.0, -30_000.0], 1e-6);
        close_vec(scoped.sum_force, [0.0, 0.0, 0.0], 1e-7);

        // Cut outside mesh is refused clearly.
        assert!(cut_forces(&model, &res, [10.0, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).is_err());
        assert!(cut_forces(&model, &res, [2.0, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::Set("front")).is_err());
    }

    fn node_set_at_x(model: &mut Model, name: &str, elems: &[u32], x_want: f64) {
        let mut nodes = BTreeSet::new();
        for &e in elems {
            for &n in &model.element(e).unwrap().nodes {
                if (model.node(n).unwrap().xyz[0] - x_want).abs() < 1e-9 {
                    nodes.insert(n);
                }
            }
        }
        assert!(!nodes.is_empty(), "empty node set `{name}`");
        model.add_set(name, Set { nodes: nodes.into_iter().collect(), ..Set::default() }).unwrap();
    }

    fn add_hex8_grid(model: &mut Model, next_node: &mut u32, next_elem: &mut u32, origin: [f64; 3], size: [f64; 3], divs: [u32; 3]) -> Vec<u32> {
        let [nx, ny, nz] = divs;
        let base_node = *next_node;
        let idx = move |i: u32, j: u32, k: u32| -> u32 { base_node + (i * (ny + 1) + j) * (nz + 1) + k };
        for i in 0..=nx {
            for j in 0..=ny {
                for k in 0..=nz {
                    let xyz = [
                        origin[0] + size[0] * f64::from(i) / f64::from(nx),
                        origin[1] + size[1] * f64::from(j) / f64::from(ny),
                        origin[2] + size[2] * f64::from(k) / f64::from(nz),
                    ];
                    model.set_node(idx(i, j, k), xyz).unwrap();
                }
            }
        }
        *next_node += (nx + 1) * (ny + 1) * (nz + 1);
        let mut elems = Vec::new();
        for i in 0..nx {
            for j in 0..ny {
                for k in 0..nz {
                    let nodes = vec![
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ];
                    model.set_element(*next_elem, ElementKind::Hex8, nodes).unwrap();
                    elems.push(*next_elem);
                    *next_elem += 1;
                }
            }
        }
        elems
    }

    fn face_set_where(model: &mut Model, name: &str, elems: &[u32], pred: impl Fn([f64; 3]) -> bool) {
        let mut faces = Vec::new();
        for &e in elems {
            let el = model.element(e).unwrap();
            for f in 1..=el.kind.faces().len() as u8 {
                let fc = fieldcraft_model::ElementFace { element: e, face: f };
                let nodes = model.face_nodes(fc).unwrap();
                if nodes.iter().all(|n| pred(model.node(*n).unwrap().xyz)) {
                    faces.push(fc);
                }
            }
        }
        assert!(!faces.is_empty(), "empty face set `{name}`");
        model.add_set(name, Set { faces, ..Set::default() }).unwrap();
    }

    fn solid_cantilever_with_top_load(load: Load) -> (Model, StaticResult) {
        let mut model = Model::default();
        let (mut nn, mut ne) = (1u32, 1u32);
        let elems = add_hex8_grid(&mut model, &mut nn, &mut ne, [0.0, 0.0, 0.0], [4.0, 1.0, 1.0], [4, 1, 1]);
        model.add_set("all", Set { elements: elems.clone(), ..Set::default() }).unwrap();
        node_set_at_x(&mut model, "root", &elems, 0.0);
        face_set_where(&mut model, "top", &elems, |p| (p[2] - 1.0).abs() < 1e-9);
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model.add_load("top_load", load).unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("top_load".into());
        model.add_step(step, None).unwrap();
        let res = solve_static(&model, None, &Limits::default()).unwrap();
        (model, res)
    }

    #[test]
    fn solid_cantilever_pressure_and_traction_give_identical_cut_forces() {
        let q = 1000.0;
        let (mp, rp) = solid_cantilever_with_top_load(Load::Pressure { set: "top".into(), magnitude: q });
        let (mt, rt) = solid_cantilever_with_top_load(Load::Traction { set: "top".into(), vector: [0.0, 0.0, -q] });
        let (mf, rf) = solid_cantilever_with_top_load(Load::Force {
            target: Target::Set("top".into()),
            vector: [0.0, 0.0, -4.0 * q],
            distribution: Distribution::Total,
        });

        for ((up, ut), uf) in rp.displacement.iter().zip(&rt.displacement).zip(&rf.displacement) {
            close_vec(*up, *ut, 1e-12);
            close_vec(*up, *uf, 1e-12);
        }

        for x in [1.0, 2.0, 3.0] {
            let cp = cut_forces(&mp, &rp, [x, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
            let ct = cut_forces(&mt, &rt, [x, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
            let cf = cut_forces(&mf, &rf, [x, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
            let rem = 4.0 - x;
            let expected_f = [0.0, 0.0, -q * rem];
            let expected_m = [0.0, q * rem * (0.5 * rem), 0.0];
            for cut in [&cp, &ct, &cf] {
                close_vec(cut.negative.force, expected_f, 1e-7);
                close_vec(cut.negative.moment, expected_m, 1e-6);
                close_vec(cut.positive.force, [-expected_f[0], -expected_f[1], -expected_f[2]], 1e-7);
                close_vec(cut.positive.moment, [-expected_m[0], -expected_m[1], -expected_m[2]], 1e-6);
                close_vec(cut.sum_force, [0.0, 0.0, 0.0], 1e-8);
                close_vec(cut.sum_moment, [0.0, 0.0, 0.0], 1e-7);
                assert!(cut.warnings.is_empty(), "{:?}", cut.warnings);
            }
            close_vec(cp.negative.force, ct.negative.force, 1e-9);
            close_vec(cp.negative.moment, ct.negative.moment, 1e-8);
            close_vec(cp.negative.force, cf.negative.force, 1e-9);
            close_vec(cp.negative.moment, cf.negative.moment, 1e-8);
        }
    }

    #[test]
    fn solid_wall_hydrostatic_pressure_and_remote_load_match_exact_resultant() {
        // Vertical wall x in [0, 1], y in [0, 1], z in [0, 4], clamped at z = 0, water on face x = 0 up to z = 4.
        let mut model = Model::default();
        let (mut nn, mut ne) = (1u32, 1u32);
        let elems = add_hex8_grid(&mut model, &mut nn, &mut ne, [0.0, 0.0, 0.0], [1.0, 1.0, 4.0], [1, 1, 4]);
        model.add_set("all", Set { elements: elems.clone(), ..Set::default() }).unwrap();
        let base_nodes: Vec<u32> = model.nodes().iter().filter(|(_, n)| n.xyz[2].abs() < 1e-9).map(|(l, _)| *l).collect();
        model.add_set("base", Set { nodes: base_nodes, ..Set::default() }).unwrap();
        face_set_where(&mut model, "wall", &elems, |p| p[0].abs() < 1e-9);
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
        model
            .add_load(
                "water",
                Load::HydrostaticPressure { set: "wall".into(), density: 1000.0, level: 4.0, gravity: Some(10.0), up: Some([0.0, 0.0, 1.0]) },
            )
            .unwrap();
        let mut step = Step::new("Water", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("water".into());
        model.add_step(step, None).unwrap();
        let res = solve_static(&model, None, &Limits::default()).unwrap();

        // Above z = 2: h = 2, rho*g = 10_000 -> Fx = 0.5 * 10_000 * 1 * 2^2 = 20_000,
        // centre of pressure at z = 2 + 2/3 -> My = (2/3) * 20_000 = 40_000 / 3 about [0.5, 0.5, 2.0].
        let cut = cut_forces(&model, &res, [0.5, 0.5, 2.0], [0.0, 0.0, 1.0], None, CutScope::All).unwrap();
        close_vec(cut.negative.force, [20_000.0, 0.0, 0.0], 1e-6);
        close_vec(cut.negative.moment, [0.0, 40_000.0 / 3.0, 0.0], 1e-5);
        close_vec(cut.sum_force, [0.0, 0.0, 0.0], 1e-7);
        close_vec(cut.sum_moment, [0.0, 0.0, 0.0], 1e-6);
        assert!(cut.warnings.is_empty(), "{:?}", cut.warnings);

        // Remote load distributed across the top face of a cantilever also cancels to round-off across a cut.
        let (mr, rr) = solid_cantilever_with_top_load(Load::RemoteLoad {
            set: "top".into(),
            point: [4.0, 0.5, 1.0],
            force: [0.0, 0.0, -400.0],
            moment: [0.0, 200.0, 0.0],
        });
        let cr = cut_forces(&mr, &rr, [2.0, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(cr.sum_force, [0.0, 0.0, 0.0], 1e-8);
        close_vec(cr.sum_moment, [0.0, 0.0, 0.0], 1e-7);
        assert!(cr.warnings.is_empty(), "{:?}", cr.warnings);
    }

    #[test]
    fn bearing_load_pipe_pressure_and_nodal_cut_warning() {
        // 16-segment cylindrical ring z in [0, 1], 2 layers along z, clamped at z = 0, bearing load on bore.
        let n = 16usize;
        let mut ring = Model::default();
        let node_id = |ir: usize, jt: usize, kz: usize| -> u32 { (1 + ir + 2 * ((jt % n) + n * kz)) as u32 };
        for kz in 0..=2 {
            for jt in 0..n {
                let theta = 2.0 * std::f64::consts::PI * (jt as f64) / (n as f64);
                for ir in 0..=1 {
                    let r = 1.0 + ir as f64;
                    ring.set_node(node_id(ir, jt, kz), [r * libm::cos(theta), r * libm::sin(theta), 0.5 * kz as f64]).unwrap();
                }
            }
        }
        let mut elems = Vec::new();
        let mut eid = 1u32;
        for kz in 0..2 {
            for jt in 0..n {
                let nodes = vec![
                    node_id(0, jt, kz),
                    node_id(1, jt, kz),
                    node_id(1, jt + 1, kz),
                    node_id(0, jt + 1, kz),
                    node_id(0, jt, kz + 1),
                    node_id(1, jt, kz + 1),
                    node_id(1, jt + 1, kz + 1),
                    node_id(0, jt + 1, kz + 1),
                ];
                ring.set_element(eid, ElementKind::Hex8, nodes).unwrap();
                elems.push(eid);
                eid += 1;
            }
        }
        ring.add_set("all", Set { elements: elems.clone(), ..Set::default() }).unwrap();
        let root: Vec<u32> = ring.nodes().iter().filter(|(_, p)| p.xyz[2].abs() < 1e-9).map(|(l, _)| *l).collect();
        ring.add_set("root", Set { nodes: root, ..Set::default() }).unwrap();
        face_set_where(&mut ring, "bore", &elems, |p| ((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs() < 1e-9);
        ring.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        ring.add_section(
            "solid",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        ring.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        ring.add_load("pin", Load::BearingLoad { set: "bore".into(), origin: [0.0, 0.0, 0.5], axis: [0.0, 0.0, 1.0], force: [1000.0, 0.0, 0.0] })
            .unwrap();
        let mut step = Step::new("Bear", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("pin".into());
        ring.add_step(step, None).unwrap();
        let res_ring = solve_static(&ring, None, &Limits::default()).unwrap();
        let cut_ring = cut_forces(&ring, &res_ring, [0.0, 0.0, 0.5], [0.0, 0.0, 1.0], None, CutScope::All).unwrap();
        close_vec(cut_ring.negative.force, [500.0, 0.0, 0.0], 1e-6);
        close_vec(cut_ring.sum_force, [0.0, 0.0, 0.0], 1e-7);
        close_vec(cut_ring.sum_moment, [0.0, 0.0, 0.0], 1e-7);
        assert!(cut_ring.warnings.is_empty(), "{:?}", cut_ring.warnings);

        // Straight closed-end pressurized pipe: cut recovers wall axial tension N = p_i * pi * r_i^2.
        let mut pipe = Model::default();
        for i in 0..=4u32 {
            pipe.set_node(i + 1, [f64::from(i), 0.0, 0.0]).unwrap();
        }
        for e in 1..=4u32 {
            pipe.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
        }
        pipe.add_set("all", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        pipe.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        pipe.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        let (r_out, thick) = (0.05, 0.005);
        pipe.add_section(
            "pipe",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Pipe { radius: r_out, thickness: thick }, orientation: [0.0, 1.0, 0.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        pipe.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        let p_in = 10.0e6;
        pipe.add_load("press", Load::PipePressure { set: "all".into(), internal: p_in, external: 0.0 }).unwrap();
        let mut step = Step::new("Pipe", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("press".into());
        pipe.add_step(step, None).unwrap();
        let res_pipe = solve_static(&pipe, None, &Limits::default()).unwrap();
        let cut_pipe = cut_forces(&pipe, &res_pipe, [2.0, 0.0, 0.0], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        let r_in = r_out - thick;
        let expected_n = p_in * std::f64::consts::PI * r_in * r_in;
        close_vec(cut_pipe.negative.force, [expected_n, 0.0, 0.0], 1e-6);
        close_vec(cut_pipe.sum_force, [0.0, 0.0, 0.0], 1e-6);
        assert!(cut_pipe.warnings.is_empty(), "{:?}", cut_pipe.warnings);

        // A concentrated nodal load directly on a cut node is reported in `sum` with a warning.
        let (mut mb, _) = cantilever_beam(ElementKind::Beam2);
        mb.add_set("mid", Set { nodes: vec![3], ..Set::default() }).unwrap();
        mb.add_load("mid_push", Load::Force { target: Target::Set("mid".into()), vector: [0.0, 0.0, -100.0], distribution: Distribution::Total })
            .unwrap();
        mb.set_load_active("Load", "mid_push", true).unwrap();
        let rb = solve_static(&mb, None, &Limits::default()).unwrap();
        let cb = cut_forces(&mb, &rb, [5.0, 0.0, 0.0], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(cb.sum_force, [0.0, 0.0, -100.0], 1e-8);
        assert!(!cb.warnings.is_empty(), "expected imbalance warning for nodal load on cut node");
    }

    #[test]
    fn thermal_bar_clamped_vs_free() {
        let build = |clamp_both: bool| {
            let mut model = Model::default();
            for i in 0..=2u32 {
                model.set_node(i + 1, [f64::from(i), 0.0, 0.0]).unwrap();
            }
            model.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
            model.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
            model.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
            model.add_set("all_nodes", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
            model.add_set("transverse_nodes", Set { nodes: vec![2, 3], ..Set::default() }).unwrap();
            model.add_set("left", Set { nodes: vec![1], ..Set::default() }).unwrap();
            model.add_set("right", Set { nodes: vec![3], ..Set::default() }).unwrap();
            model
                .add_material(
                    "Mat",
                    Material {
                        elastic: Some(Elastic::Isotropic { young: 1000.0, poisson: 0.3 }),
                        thermal: Some(Thermal {
                            expansion: Some(fieldcraft_model::Directional::Isotropic(0.01)),
                            reference_temperature: 0.0,
                            ..Thermal::default()
                        }),
                        ..Material::default()
                    },
                )
                .unwrap();
            model
                .add_section(
                    "rod",
                    Section {
                        set: "all".into(),
                        material: "Mat".into(),
                        kind: SectionKind::Rod { area: 2.0 },
                        formulation: Formulation::default(),
                        reference_point: None,
                    },
                )
                .unwrap();
            model.add_boundary_condition("hold_l", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
            model
                .add_boundary_condition(
                    "hold_transverse",
                    BoundaryCondition::Displacement {
                        target: Target::Set("transverse_nodes".into()),
                        values: [None, Some(0.0), Some(0.0), None, None, None],
                    },
                )
                .unwrap();
            model
                .add_boundary_condition(
                    "hold_r",
                    BoundaryCondition::Displacement { target: Target::Set("right".into()), values: [Some(0.0), None, None, None, None, None] },
                )
                .unwrap();
            model.add_load("heat", Load::Temperature { target: Target::Set("all_nodes".into()), value: 10.0 }).unwrap();
            let mut step = Step::new("Therm", Procedure::Static {});
            step.boundary_conditions.insert("hold_l".into());
            step.boundary_conditions.insert("hold_transverse".into());
            if clamp_both {
                step.boundary_conditions.insert("hold_r".into());
            }
            step.loads.insert("heat".into());
            model.add_step(step, None).unwrap();
            let res = solve_static(&model, None, &Limits::default()).unwrap();
            (model, res)
        };

        // Clamped: σ = -E α ΔT = -100, A = 2 => compression N = -200.
        let (m1, r1) = build(true);
        let c1 = cut_forces(&m1, &r1, [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(c1.negative.force, [-200.0, 0.0, 0.0], 1e-9);
        close_vec(c1.sum_force, [0.0, 0.0, 0.0], 1e-9);

        // Free at right end: free thermal expansion gives zero stress and zero section force.
        let (m2, r2) = build(false);
        let c2 = cut_forces(&m2, &r2, [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(c2.negative.force, [0.0, 0.0, 0.0], 1e-9);
    }

    fn face_set(model: &mut Model, name: &str, elems: &[u32], x_want: f64) {
        let mut faces = Vec::new();
        for &e in elems {
            let el = model.element(e).unwrap();
            for f in 1..=el.kind.faces().len() as u8 {
                let fc = fieldcraft_model::ElementFace { element: e, face: f };
                let nodes = model.face_nodes(fc).unwrap();
                if nodes.iter().all(|n| (model.node(*n).unwrap().xyz[0] - x_want).abs() < 1e-9) {
                    faces.push(fc);
                }
            }
        }
        assert!(!faces.is_empty(), "empty face set `{name}`");
        model.add_set(name, Set { faces, ..Set::default() }).unwrap();
    }

    #[test]
    fn linear_tie_cantilever_transfers_exact_shear_and_bending() {
        let mut model = Model::default();
        let (mut nn, mut ne) = (1u32, 1u32);
        let left = add_hex8_grid(&mut model, &mut nn, &mut ne, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [1, 1, 1]);
        let right = add_hex8_grid(&mut model, &mut nn, &mut ne, [1.0, 0.0, 0.0], [2.0, 1.0, 1.0], [2, 2, 2]);
        let all: Vec<u32> = left.iter().chain(&right).copied().collect();
        model.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
        node_set_at_x(&mut model, "root", &left, 0.0);
        node_set_at_x(&mut model, "tip", &right, 3.0);
        face_set(&mut model, "tie_sec", &left, 1.0);
        face_set(&mut model, "tie_main", &right, 1.0);
        model.add_tie("Weld", fieldcraft_model::Tie::new("tie_main", "tie_sec")).unwrap();
        model.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model
            .add_load("tip_load", Load::Force { target: Target::Set("tip".into()), vector: [200.0, 0.0, -500.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("tip_load".into());
        model.add_step(step, None).unwrap();

        let res = solve_static(&model, None, &Limits::default()).unwrap();
        let t = tie_forces(&model, &res, "Weld", None).unwrap();
        assert_eq!(t.tie, "Weld");
        assert_eq!(t.secondary.nodes, 4);
        assert_eq!(t.main.nodes, 9);
        close_vec(t.about, [1.0, 0.5, 0.5], 1e-12);
        close_vec(t.secondary.force, [200.0, 0.0, -500.0], 1e-8);
        close_vec(t.secondary.moment, [0.0, 1000.0, 0.0], 1e-7);
        close_vec(t.main.force, [-200.0, 0.0, 500.0], 1e-8);
        close_vec(t.main.moment, [0.0, -1000.0, 0.0], 1e-7);
        close_vec(t.sum_force, [0.0, 0.0, 0.0], 1e-8);
        close_vec(t.sum_moment, [0.0, 0.0, 0.0], 1e-7);
        assert!(t.warnings.is_empty(), "{:?}", t.warnings);

        let t_origin = tie_forces(&model, &res, "Weld", Some([0.0, 0.5, 0.5])).unwrap();
        close_vec(t_origin.secondary.moment, [0.0, 1500.0, 0.0], 1e-7);
        close_vec(t_origin.sum_moment, [0.0, 0.0, 0.0], 1e-7);
        assert!(tie_forces(&model, &res, "Missing", None).is_err());
    }

    #[test]
    fn quadratic_tie_cantilever_cancels_and_transfers_exact_load() {
        let mut model = Model::default();
        let corners =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)];
        for (i, p) in corners.iter().enumerate() {
            model.set_node(i as u32 + 1, *p).unwrap();
        }
        for (k, (a, b)) in edges.iter().enumerate() {
            let (pa, pb) = (corners[*a], corners[*b]);
            model.set_node(9 + k as u32, [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])]).unwrap();
        }
        model.set_element(1, ElementKind::Hex20, (1..=20).collect()).unwrap();

        let (mut nn, mut ne) = (21u32, 2u32);
        let right = add_hex8_grid(&mut model, &mut nn, &mut ne, [1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2, 2, 2]);
        let all: Vec<u32> = std::iter::once(1).chain(right.iter().copied()).collect();
        model.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
        node_set_at_x(&mut model, "root", &[1], 0.0);
        node_set_at_x(&mut model, "tip", &right, 2.0);
        face_set(&mut model, "tie_sec", &[1], 1.0);
        face_set(&mut model, "tie_main", &right, 1.0);
        model.add_tie("QuadWeld", fieldcraft_model::Tie::new("tie_main", "tie_sec")).unwrap();
        model.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model
            .add_load("tip_load", Load::Force { target: Target::Set("tip".into()), vector: [100.0, 0.0, -240.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("tip_load".into());
        model.add_step(step, None).unwrap();

        let res = solve_static(&model, None, &Limits::default()).unwrap();
        let t = tie_forces(&model, &res, "QuadWeld", None).unwrap();
        assert_eq!(t.secondary.nodes, 8);
        assert_eq!(t.main.nodes, 9);
        close_vec(t.about, [1.0, 0.5, 0.5], 1e-12);
        close_vec(t.secondary.force, [100.0, 0.0, -240.0], 1e-8);
        close_vec(t.secondary.moment, [0.0, 240.0, 0.0], 1e-7);
        close_vec(t.main.force, [-100.0, 0.0, 240.0], 1e-8);
        close_vec(t.main.moment, [0.0, -240.0, 0.0], 1e-7);
        close_vec(t.sum_force, [0.0, 0.0, 0.0], 1e-8);
        close_vec(t.sum_moment, [0.0, 0.0, 0.0], 1e-7);
        assert!(t.warnings.is_empty(), "{:?}", t.warnings);
    }

    #[test]
    fn flipped_centroid_cut_extreme_normals_and_cancelling_interface_loads() {
        // 1. Odd number of elements (3 hex8 along X): plane at x = 1.5 passes directly through the
        //    centroid of element 2. Reversing normal must cut the exact same interface and flip signs.
        let mut model = Model::default();
        let (mut nn, mut ne) = (1u32, 1u32);
        let elems = add_hex8_grid(&mut model, &mut nn, &mut ne, [0.0, 0.0, 0.0], [3.0, 1.0, 1.0], [3, 1, 1]);
        model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
        node_set_at_x(&mut model, "root", &[1, 2, 3], 0.0);
        node_set_at_x(&mut model, "tip", &[1, 2, 3], 3.0);
        model.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model
            .add_load("tip_load", Load::Force { target: Target::Set("tip".into()), vector: [50.0, 0.0, -80.0], distribution: Distribution::Total })
            .unwrap();
        // Self-cancelling pair of nodal forces at cut interface x = 2.0 (nodes with x == 2):
        // total force = 0 and total moment about [2, 0.5, 0.5] = 0, yet the cut interface warning must trigger.
        let mut y0_z0 = Vec::new();
        let mut y1_z1 = Vec::new();
        for (&lbl, node) in model.nodes() {
            if (node.xyz[0] - 2.0).abs() < 1e-12 {
                if node.xyz[1] < 0.5 && node.xyz[2] < 0.5 {
                    y0_z0.push(lbl);
                } else if node.xyz[1] > 0.5 && node.xyz[2] > 0.5 {
                    y1_z1.push(lbl);
                }
            }
        }
        model.add_set("cut_a", Set { nodes: y0_z0, ..Set::default() }).unwrap();
        model.add_set("cut_b", Set { nodes: y1_z1, ..Set::default() }).unwrap();
        model
            .add_load("cancel_a", Load::Force { target: Target::Set("cut_a".into()), vector: [0.0, 60.0, 60.0], distribution: Distribution::Total })
            .unwrap();
        model
            .add_load("cancel_b", Load::Force { target: Target::Set("cut_b".into()), vector: [0.0, -60.0, -60.0], distribution: Distribution::Total })
            .unwrap();

        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.insert("clamp".into());
        step.loads.insert("tip_load".into());
        step.loads.insert("cancel_a".into());
        step.loads.insert("cancel_b".into());
        model.add_step(step, None).unwrap();
        let res = solve_static(&model, None, &Limits::default()).unwrap();

        let pos = cut_forces(&model, &res, [1.5, 0.5, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        let neg = cut_forces(&model, &res, [1.5, 0.5, 0.5], [-1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(pos.interface_center, neg.interface_center, 1e-12);
        close_vec(pos.about, neg.about, 1e-12);
        assert_eq!(pos.negative.elements, neg.positive.elements);
        assert_eq!(pos.positive.elements, neg.negative.elements);
        close_vec(pos.negative.force, neg.positive.force, 1e-8);
        close_vec(pos.negative.moment, neg.positive.moment, 1e-8);
        assert!(!pos.warnings.is_empty(), "self-cancelling nodal loads at cut must still warn");

        // Extreme normal scales (1e-200 and 1e200) must normalize without underflow/overflow.
        let tiny = cut_forces(&model, &res, [1.5, 0.5, 0.5], [1e-200, 0.0, 0.0], None, CutScope::All).unwrap();
        let huge = cut_forces(&model, &res, [1.5, 0.5, 0.5], [1e200, 0.0, 0.0], None, CutScope::All).unwrap();
        close_vec(tiny.normal, [1.0, 0.0, 0.0], 1e-12);
        close_vec(huge.normal, [1.0, 0.0, 0.0], 1e-12);
        close_vec(tiny.negative.force, pos.negative.force, 1e-8);
        close_vec(huge.negative.force, pos.negative.force, 1e-8);
    }

    #[test]
    fn unloaded_cut_zone_and_pure_tension_beam_emit_no_false_warning() {
        // 1. Loaded cantilever x in [0..4], y in [0..1] with unloaded lug x in [2..4], y in [1..2]
        //    welded on y = 1 across [2..3] and free across [3..4], so cut x = 3.5 spans loaded
        //    main cantilever + free unloaded lug nodes.
        let mut solid = Model::default();
        let (mut nn, mut ne) = (1u32, 1u32);
        let main = add_hex8_grid(&mut solid, &mut nn, &mut ne, [0.0, 0.0, 0.0], [4.0, 1.0, 1.0], [4, 1, 1]);
        let node_at = |m: &Model, x: f64, y: f64, z: f64| -> u32 {
            m.nodes()
                .iter()
                .find(|(_, n)| (n.xyz[0] - x).abs() < 1e-12 && (n.xyz[1] - y).abs() < 1e-12 && (n.xyz[2] - z).abs() < 1e-12)
                .map(|(l, _)| *l)
                .unwrap()
        };
        for x in [2.0, 3.0, 4.0] {
            for z in [0.0, 1.0] {
                solid.set_node(nn, [x, 2.0, z]).unwrap();
                nn += 1;
            }
        }
        let mut lug_tip = Vec::new();
        for z in [0.0, 1.0] {
            solid.set_node(nn, [4.0, 1.0, z]).unwrap();
            lug_tip.push(nn);
            nn += 1;
        }
        let n = |x, y, z| node_at(&solid, x, y, z);
        let c1 = vec![
            n(2.0, 1.0, 0.0),
            n(3.0, 1.0, 0.0),
            n(3.0, 2.0, 0.0),
            n(2.0, 2.0, 0.0),
            n(2.0, 1.0, 1.0),
            n(3.0, 1.0, 1.0),
            n(3.0, 2.0, 1.0),
            n(2.0, 2.0, 1.0),
        ];
        let c2 =
            vec![n(3.0, 1.0, 0.0), lug_tip[0], n(4.0, 2.0, 0.0), n(3.0, 2.0, 0.0), n(3.0, 1.0, 1.0), lug_tip[1], n(4.0, 2.0, 1.0), n(3.0, 2.0, 1.0)];
        let mut all_elems = main;
        solid.set_element(ne, ElementKind::Hex8, c1).unwrap();
        all_elems.push(ne);
        ne += 1;
        solid.set_element(ne, ElementKind::Hex8, c2).unwrap();
        all_elems.push(ne);
        solid.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
        let clamp_nodes: Vec<u32> = solid.nodes().iter().filter(|(_, p)| p.xyz[0].abs() < 1e-12).map(|(l, _)| *l).collect();
        let tip_nodes: Vec<u32> = solid
            .nodes()
            .iter()
            .filter(|(l, p)| (p.xyz[0] - 4.0).abs() < 1e-12 && p.xyz[1] <= 1.0 + 1e-12 && !lug_tip.contains(l))
            .map(|(l, _)| *l)
            .collect();
        solid.add_set("clamp", Set { nodes: clamp_nodes, ..Set::default() }).unwrap();
        solid.add_set("tip1", Set { nodes: tip_nodes, ..Set::default() }).unwrap();
        solid.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        solid
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        solid.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("clamp".into()) }).unwrap();
        solid
            .add_load("push1", Load::Force { target: Target::Set("tip1".into()), vector: [1.0e5, 0.0, -2.0e4], distribution: Distribution::Total })
            .unwrap();
        let mut st = Step::new("Load", Procedure::Static {});
        st.boundary_conditions.insert("clamp".into());
        st.loads.insert("push1".into());
        solid.add_step(st, None).unwrap();
        let res_solid = solve_static(&solid, None, &Limits::default()).unwrap();
        let cut_solid = cut_forces(&solid, &res_solid, [3.5, 1.0, 0.5], [1.0, 0.0, 0.0], None, CutScope::All).unwrap();
        assert!(cut_solid.warnings.is_empty(), "unloaded cut zone produced false warning: {:?}", cut_solid.warnings);
        close_vec(cut_solid.negative.force, [1.0e5, 0.0, -2.0e4], 1e-5);

        // 2. Oblique 3D beam in pure axial tension along [3, 4, 1]: cut-node moments are zero to
        //    floating-point round-off, so moment checks must scale with max(max_node_m, max_node_f * cut_span).
        let mut beam = Model::default();
        let norm = libm::sqrt(26.0);
        let dir = [3.0 / norm, 4.0 / norm, 1.0 / norm];
        for i in 0..=4u32 {
            beam.set_node(i + 1, [i as f64 * dir[0], i as f64 * dir[1], i as f64 * dir[2]]).unwrap();
            if i > 0 {
                beam.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
            }
        }
        beam.add_set("all", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        beam.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        beam.add_set("tip", Set { nodes: vec![5], ..Set::default() }).unwrap();
        beam.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        beam.add_section(
            "beam",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.05, height: 0.1 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        beam.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        beam.add_load(
            "pull",
            Load::Force {
                target: Target::Set("tip".into()),
                vector: [5000.0 * dir[0], 5000.0 * dir[1], 5000.0 * dir[2]],
                distribution: Distribution::Total,
            },
        )
        .unwrap();
        let mut bst = Step::new("Pull", Procedure::Static {});
        bst.boundary_conditions.insert("clamp".into());
        bst.loads.insert("pull".into());
        beam.add_step(bst, None).unwrap();
        let res_beam = solve_static(&beam, None, &Limits::default()).unwrap();
        let cut_beam = cut_forces(&beam, &res_beam, [2.0 * dir[0], 2.0 * dir[1], 2.0 * dir[2]], dir, None, CutScope::All).unwrap();
        assert!(cut_beam.warnings.is_empty(), "pure-tension beam produced false warning: {:?}", cut_beam.warnings);
        close_vec(cut_beam.negative.force, [5000.0 * dir[0], 5000.0 * dir[1], 5000.0 * dir[2]], 1e-8);
    }
}
