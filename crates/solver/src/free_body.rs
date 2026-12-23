//! Free-body section forces and moments across a cut plane of a solved static step.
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

/// Minimum length of a user-supplied plane normal.
const MIN_NORMAL: f64 = 1e-12; // unit-factors: minimum normal vector length
/// Relative tolerance on signed distance to a cut plane for tie-breaking coplanar nodes.
const COPLANAR_TOL: f64 = 1e-12; // unit-factors: relative to coordinate scale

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

    fn nodal(&mut self, _mesh: &Mesh, _load_name: &str, _node_label: u32, _dofs: [Option<usize>; 3], _v: [f64; 3]) -> Result<()> {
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
    let n_len = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
    if normal.iter().any(|c| !c.is_finite()) || !n_len.is_finite() || n_len <= MIN_NORMAL {
        return Err(Error::Invalid("cut plane normal must be finite and non-zero".into()));
    }
    let normal = normal.map(|c| c / n_len);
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
    let dist = |xyz: [f64; 3]| (xyz[0] - origin[0]) * normal[0] + (xyz[1] - origin[1]) * normal[1] + (xyz[2] - origin[2]) * normal[2];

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

    let about = match about {
        Some(a) => a,
        None => {
            let count = cut_nodes.len() as f64;
            let mut c = [0.0; 3];
            for &n in &cut_nodes {
                if let Some(xyz) = mesh.xyz.get(n) {
                    for k in 0..3 {
                        c[k] += xyz[k] / count;
                    }
                }
            }
            c
        }
    };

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
    let sum_side = |total_elems: usize, touching: Vec<ElementRef>| -> Result<CutSide> {
        let computed = parallel::map_grained(touching.len(), GRAIN, |i| -> Result<Vec<[f64; 6]>> {
            let Some(&er) = touching.get(i) else { return Err(Error::Internal("cut element index".into())) };
            elem_nodal_forces(&mesh, &u, &loads, er)
        });
        let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
        for (er, nodal) in touching.into_iter().zip(computed) {
            let nodal = nodal?;
            for (&n, f) in elem_nodes(&mesh, er).iter().zip(&nodal) {
                if !is_cut.get(n).copied().unwrap_or(false) {
                    continue;
                }
                let x = mesh.xyz.get(n).copied().unwrap_or([0.0; 3]);
                let r = [x[0] - about[0], x[1] - about[1], x[2] - about[2]];
                force[0] += f[0];
                force[1] += f[1];
                force[2] += f[2];
                moment[0] += r[1] * f[2] - r[2] * f[1] + f[3];
                moment[1] += r[2] * f[0] - r[0] * f[2] + f[4];
                moment[2] += r[0] * f[1] - r[1] * f[0] + f[5];
            }
        }
        Ok(CutSide { elements: total_elems, force, moment })
    };

    let negative = sum_side(neg_elems.len(), neg_touching)?;
    let positive = sum_side(pos_elems.len(), pos_touching)?;
    let sum_force = [0, 1, 2].map(|c| negative.force[c] + positive.force[c]);
    let sum_moment = [0, 1, 2].map(|c| negative.moment[c] + positive.moment[c]);
    let mut warnings = Vec::new();
    let f_scale = negative.force.iter().chain(&positive.force).fold(0.0_f64, |m, v| m.max(v.abs()));
    let m_scale = negative.moment.iter().chain(&positive.moment).fold(0.0_f64, |m, v| m.max(v.abs()));
    let f_err = sum_force.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let m_err = sum_moment.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if (f_scale > 0.0 && f_err > BALANCE_TOLERANCE * f_scale) || (m_scale > 0.0 && m_err > BALANCE_TOLERANCE * m_scale) {
        warnings.push(
            "the two sides of the cut do not cancel to round-off: external nodal loads, boundary-condition reactions, couplings, or elements outside the selection act at the cut nodes"
                .into(),
        );
    }

    Ok(CutForceResult { origin, normal, about, cut_nodes: cut_nodes.len(), negative, positive, sum_force, sum_moment, warnings })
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
                let expected_m = 500.0 * (10.0 - x);
                close_vec(cut.negative.force, [200.0, 0.0, -500.0], 1e-8);
                close_vec(cut.negative.moment, [0.0, expected_m, 0.0], 1e-7);
                close_vec(cut.positive.force, [-200.0, 0.0, 500.0], 1e-8);
                close_vec(cut.positive.moment, [0.0, -expected_m, 0.0], 1e-7);
                close_vec(cut.sum_force, [0.0, 0.0, 0.0], 1e-9);
                close_vec(cut.sum_moment, [0.0, 0.0, 0.0], 1e-8);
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
                    "hold_r",
                    BoundaryCondition::Displacement { target: Target::Set("right".into()), values: [Some(0.0), None, None, None, None, None] },
                )
                .unwrap();
            model.add_load("heat", Load::Temperature { target: Target::Set("all_nodes".into()), value: 10.0 }).unwrap();
            let mut step = Step::new("Therm", Procedure::Static {});
            step.boundary_conditions.insert("hold_l".into());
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
}
