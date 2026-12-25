//! Linear staggered quasi-static transient coupled thermo-mechanical analysis.
//!
//! Solves one-way coupled linear quasi-static thermoelasticity (Boley & Weiner, *Theory of
//! Thermal Stresses*, 1960; Hughes, *The Finite Element Method*, 2000; Carslaw & Jaeger,
//! *Conduction of Heat in Solids*, 1959):
//! 1. **Thermal pass** ([`crate::heat::solve_history`]): generalized trapezoidal θ-method
//!    `(C + θΔt K_th) T_{n+1} = (C − (1 − θ)Δt K_th) T_n + Δt f_th`, supporting convection,
//!    surface flux, volumetric heat sources, ambient radiation, temperature-dependent thermal
//!    properties, dual-mortar thermal ties, and time amplitudes.
//! 2. **Structural pass**: assembles and sparse-Cholesky-factors the reduced mechanical stiffness
//!    `K_ff = T_fᵀ K_mech T_f` **once**, then marches over the sampled frames `t_0 = 0, …, t_end`,
//!    solving `K_mech u(t_k) = f_mech(t_k) + f_th(T(t_k))` with one triangular substitution per
//!    frame (including amplitude-scaled mechanical loads and prescribed displacements), recovering
//!    reactions and (when requested) nodal stresses `σ = D (ε − ε_th)` in deterministic element
//!    label order.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::element::{Extrapolation, extrapolation};
use fieldcraft_fem::quadrature::Rule;
use fieldcraft_fem::{DofKind, ElementType, von_mises};
use fieldcraft_model::{Amplitude, BoundaryCondition, Model, OutputVariable, Resolved, SectionKind, Step, Transient};
use fieldcraft_parallel as parallel;
use serde::{Deserialize, Serialize};

use crate::analysis::{
    ElementStress, GRAIN, PointResult, Setup, StaticResult, Stats, assemble, budget, factor_error, factor_raw, ignored_dashpots, pattern,
    reduction_with, split,
};
use crate::nonlinear::PointFrame;
use crate::system::{Mesh, add_load, add_thermal_loads, prescribed};
use crate::{Error, Limits, Result};

/// One saved time frame of a transient coupled thermo-mechanical step.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TransientCoupledFrame {
    /// Physical time of this frame (seconds in SI).
    pub time: f64,
    /// Nodal displacements, in [`StaticResult::nodes`] order.
    pub displacement: Vec<[f64; 3]>,
    /// Sparse reaction forces at constrained or prescribed nodes as `(node_index, force)` in
    /// ascending `node_index` order (omitted nodes carry zero reaction force).
    pub reaction: Vec<(usize, [f64; 3])>,
    /// Coupled reference points' displacements and reactions at this frame, in
    /// [`StaticResult::reference_points`] order; empty without reference points.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub reference_points: Vec<PointFrame>,
    /// Nodal temperatures, in [`StaticResult::nodes`] order.
    pub temperature: Vec<f64>,
    /// Averaged nodal stresses `(xx, yy, zz, xy, xz, yz)`, in [`StaticResult::nodes`] order;
    /// empty when [`OutputVariable::Stress`] is not requested.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stress: Vec<[f64; 6]>,
}

impl TransientCoupledFrame {
    /// Whether this frame stores nodal stresses.
    pub fn has_stress(&self) -> bool {
        !self.stress.is_empty()
    }

    /// Reaction force at node index `i` (zero when omitted).
    pub fn reaction_at(&self, i: usize) -> [f64; 3] {
        self.reaction.binary_search_by_key(&i, |(k, _)| *k).ok().and_then(|k| self.reaction.get(k)).map_or([0.0; 3], |(_, f)| *f)
    }
}

/// Time history of a transient coupled thermo-mechanical step.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct TransientCoupledHistory {
    /// Saved frames from `t = 0` to `end_time`, in strictly increasing time order.
    pub frames: Vec<TransientCoupledFrame>,
}

impl TransientCoupledHistory {
    /// Physical time of every saved frame.
    pub fn times(&self) -> Vec<f64> {
        self.frames.iter().map(|f| f.time).collect()
    }

    /// Whether frame `k` is the final state stored at the top level of [`StaticResult`].
    pub fn is_final_frame(&self, k: usize) -> bool {
        k.checked_add(1) == Some(self.frames.len())
    }
}

/// Refuse materials and sections that linear transient coupled thermo-mechanical steps cannot
/// represent, naming the offending item explicitly.
fn check_supported(model: &Model, step: &Step) -> Result<()> {
    let mut used = BTreeSet::new();
    for (name, section) in model.sections() {
        if !matches!(section.kind, SectionKind::Solid {}) {
            return Err(Error::NotSupported(format!(
                "transient coupled temperature–displacement in {} sections (section `{name}`); it has solid elements so far",
                section.kind.name()
            )));
        }
        used.insert(section.material.as_str());
    }
    for name in used {
        let material = model.material(name).ok_or_else(|| Error::Invalid(format!("material `{name}` is missing")))?;
        if material.plastic.is_some() || material.damage.is_some() || material.erosion.is_some() || material.hyperelastic.is_some() {
            return Err(Error::NotSupported(format!(
                "material `{name}` is plastic, damaged or hyperelastic: transient coupled step `{}` is linear elastic (plasticity and hyperelasticity require nonlinear static or explicit dynamic steps)",
                step.name
            )));
        }
        if material.density.is_none() {
            return Err(Error::Invalid(format!(
                "material `{name}` has no density, which transient coupled step `{}` requires for heat capacity",
                step.name
            )));
        }
        let thermal = material.thermal.ok_or_else(|| {
            Error::Invalid(format!(
                "material `{name}` has no thermal properties (conductivity and specific heat), which transient coupled step `{}` requires",
                step.name
            ))
        })?;
        if thermal.conductivity.is_none() {
            return Err(Error::Invalid(format!("material `{name}` has no conductivity, which transient coupled step `{}` requires", step.name)));
        }
        if thermal.specific_heat.is_none() {
            return Err(Error::Invalid(format!(
                "material `{name}` has no specific heat, which transient coupled step `{}` requires for heat capacity",
                step.name
            )));
        }
    }
    Ok(())
}

/// Mechanical prescribed degrees of freedom that follow an amplitude: `(dof, amplitude, base)`.
/// Refuses an amplitude on a non-displacement driving BC or a DOF held by two mechanical BCs
/// when one follows an amplitude.
fn followed_mechanical_bcs<'m>(
    model: &'m Model,
    resolved: &Resolved,
    mesh: &Mesh,
    step: &Step,
    active: &[bool],
) -> Result<Vec<(usize, &'m Amplitude, f64)>> {
    let mut out = Vec::new();
    let mut holders = vec![0u8; mesh.dofs()];
    for name in &step.boundary_conditions {
        let bc = model.boundary_condition(name).ok_or_else(|| Error::Invalid(format!("boundary condition `{name}` is missing")))?;
        if bc.is_thermal() {
            continue;
        }
        let amplitude = model.amplitude_of_boundary_condition(name);
        if amplitude.is_some() && !matches!(bc, BoundaryCondition::Displacement { .. }) && bc.drives() {
            return Err(Error::NotSupported(format!(
                "amplitude on boundary condition `{name}` in transient coupled step `{}`: only displacement and temperature boundary conditions take amplitudes",
                step.name
            )));
        }
        for slot in resolved.target_nodes(bc.target()).iter().filter_map(|l| mesh.layout.slot(*l)) {
            for kind in mesh.layout.kinds(slot).iter() {
                let Some(v) = kind.number().and_then(|dof| bc.value(dof)) else { continue };
                let index = mesh.dof(slot, kind)?;
                if active.get(index) != Some(&true) {
                    continue;
                }
                if let Some(h) = holders.get_mut(index) {
                    *h = h.saturating_add(1);
                }
                if let Some(a) = amplitude {
                    out.push((index, a, v));
                }
            }
        }
    }
    if let Some(&(dof, ..)) = out.iter().find(|(d, ..)| holders.get(*d).is_some_and(|h| *h > 1)) {
        return Err(Error::Invalid(format!(
            "{} is held by two mechanical boundary conditions, one of them following an amplitude",
            mesh.describe_dof(dof)
        )));
    }
    Ok(out)
}

/// Top-level fields retained from the final frame of a transient coupled solve.
struct FinalState {
    displacement: Vec<[f64; 3]>,
    rotation: Vec<[f64; 3]>,
    reaction: Vec<[f64; 3]>,
    reaction_moment: Vec<[f64; 3]>,
    stress: Vec<[f64; 6]>,
    von_mises: Vec<f64>,
    elements: Vec<ElementStress>,
    reference_points: Vec<PointResult>,
    applied_total: [f64; 3],
    reaction_total: [f64; 3],
    temperature: Vec<f64>,
}

/// Solve a linear staggered quasi-static transient coupled thermo-mechanical step.
pub(crate) fn solve_transient_coupled(setup: &Setup<'_>, tr: Transient, output_interval: Option<f64>, limits: &Limits) -> Result<StaticResult> {
    fieldcraft_model::progress::check()?;
    let (model, resolved, mesh, step) = (setup.model, setup.resolved, setup.mesh, setup.step);
    if setup.sector.is_some() {
        return Err(Error::NotSupported(format!("cyclic symmetry in transient coupled step `{}`", step.name)));
    }
    tr.validate()?;
    check_supported(model, step)?;

    let n_nodes = mesh.labels.len();
    let n_points = mesh.points.len();
    let want_stress = step.output.contains(&OutputVariable::Stress);
    let planned_frames = tr.frame_count(output_interval);
    // Displacement (3), temperature (1), sparse reaction upper bound (3), optional stress (6),
    // and reference-point motion + reaction (12 each).
    let per_frame: u128 =
        (n_nodes as u128).saturating_mul(3 + 1 + 3 + 6 * u128::from(want_stress)).saturating_add((n_points as u128).saturating_mul(12));
    let planned_values = (planned_frames as u128).saturating_mul(per_frame);
    if planned_values > limits.max_result_values as u128 {
        return Err(Error::Limit(format!(
            "transient coupled step `{}` keeps {planned_frames} frames ({planned_values} values); the max_result_values limit is {} (increase output_interval or omit stress output)",
            step.name, limits.max_result_values
        )));
    }

    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(fieldcraft_model::initial::left_out(model, step));

    // 1. Transient thermal pass.
    let mut thermal = crate::heat::solve_history(model, resolved, step, limits, output_interval)?;
    warnings.append(&mut thermal.warnings);
    let table_ranges = thermal.table_ranges;
    if thermal.times.len() != thermal.frames.len() || thermal.frames.is_empty() {
        return Err(Error::Internal("transient thermal history frame count mismatch".into()));
    }
    let actual_frames = thermal.frames.len();
    let actual_values = (actual_frames as u128).saturating_mul(per_frame);
    if actual_values > limits.max_result_values as u128 {
        return Err(Error::Limit(format!(
            "transient coupled step `{}` keeps {actual_frames} frames ({actual_values} values); the max_result_values limit is {} (increase output_interval or omit stress output)",
            step.name, limits.max_result_values
        )));
    }

    // Map structural mesh nodes to thermal mesh nodes once; every solid element node must exist in
    // the thermal mesh.
    let node_to_heat: Vec<Option<usize>> = mesh.labels.iter().map(|l| thermal.nodes.binary_search(l).ok()).collect();
    for e in &mesh.elements {
        for &ni in &e.nodes {
            if node_to_heat.get(ni).copied().flatten().is_none() {
                let label = mesh.labels.get(ni).copied().ok_or_else(|| Error::Internal("solid node index".into()))?;
                return Err(Error::Internal(format!("solid node {label} missing from thermal mesh")));
            }
        }
    }

    // 2. Structural constraint reduction, mechanical load decomposition, and ONE Cholesky factor.
    // Scale amplitude-driven prescriptions at the first saved frame before checking tie/coupling
    // compatibility so valid matched prescriptions (e.g. face Ux = 0.002 * 0.5 vs RP Ux = 0.001)
    // are accepted; later frames re-check consistency via `red.set_values`.
    let graph = pattern(mesh);
    ignored_dashpots(mesh, &mut warnings);
    let t0 = thermal.times[0];
    let mut followed_bcs = Vec::new();
    let mut bc_values = Vec::new();
    let mut red = reduction_with(setup, true, &graph, budget(limits, mesh, &graph, 1), None, &mut warnings, |active, warnings| {
        let mut base = prescribed(model, resolved, mesh, step, true, active, warnings)?;
        followed_bcs = followed_mechanical_bcs(model, resolved, mesh, step, active)?;
        if !followed_bcs.is_empty() {
            bc_values = base.iter().copied().map(Option::unwrap_or_default).collect();
            for &(dof, amp, v) in &followed_bcs {
                if let Some(slot) = base.get_mut(dof) {
                    *slot = Some(v * amp.value(t0));
                }
            }
        }
        Ok(base)
    })?;
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to solve".into()));
    }
    let mut f_const = vec![0.0; mesh.dofs()];
    let mut scaled_map: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        if load.is_thermal() {
            continue;
        }
        if load.is_temperature() {
            warnings.push(format!(
                "temperature load `{name}` is ignored in transient coupled step `{}`: temperatures come from transient heat conduction",
                step.name
            ));
            continue;
        }
        match model.load_amplitude(name) {
            Some(amp_name) => {
                let target = scaled_map.entry(amp_name.to_string()).or_insert_with(|| vec![0.0; mesh.dofs()]);
                add_load(target, model, resolved, mesh, name, load, &red.active)?;
            }
            None => add_load(&mut f_const, model, resolved, mesh, name, load, &red.active)?,
        }
    }
    let f_scaled: Vec<(&Amplitude, Vec<f64>)> = scaled_map
        .into_iter()
        .map(|(amp_name, vec)| {
            let amp = model.amplitude(&amp_name).ok_or_else(|| Error::Invalid(format!("amplitude `{amp_name}` is missing")))?;
            Ok((amp, vec))
        })
        .collect::<Result<_>>()?;

    let k = assemble(mesh, &graph, None)?.k;
    let [kff] = red.reduce([&k])?;
    let chol = factor_raw(&kff, limits).map_err(|e| factor_error(e, mesh, &red))?;
    drop(kff);

    // Precompute element stress extrapolations once for the entire transient history.
    let mut extrapolations: Vec<(&'static ElementType, Rule, Extrapolation)> = Vec::new();
    let mut elem_extrap: Vec<usize> = Vec::with_capacity(mesh.elements.len());
    for e in &mesh.elements {
        let kernel = e.kernel()?;
        let (ty, rule) = (kernel.ty(), kernel.rule());
        let idx = match extrapolations.iter().position(|(t, r, _)| std::ptr::eq(*t, ty) && *r == rule) {
            Some(i) => i,
            None => {
                extrapolations.push((ty, rule, extrapolation(ty, rule).map_err(|err| Error::element(e.label, err))?));
                extrapolations.len() - 1
            }
        };
        elem_extrap.push(idx);
    }

    // 3. Staggered quasi-static back-solve and stress recovery at each sampled frame.
    let mut frames = Vec::with_capacity(actual_frames);
    let mut final_state = None;
    let mut max_imbalance: Option<(usize, f64, f64)> = None;
    let no_initial: Vec<Option<f64>> = Vec::new();
    fieldcraft_model::progress::stage("Coupled frame", Some(actual_frames as f64), "");

    for (frame_idx, (&time, heat_t)) in thermal.times.iter().zip(&thermal.frames).enumerate() {
        fieldcraft_model::progress::check()?;
        fieldcraft_model::progress::count(frame_idx as f64);
        let is_last = frame_idx + 1 == actual_frames;

        if !followed_bcs.is_empty() {
            for &(dof, amp, base) in &followed_bcs {
                let slot = bc_values.get_mut(dof).ok_or_else(|| Error::Internal("prescribed dof index".into()))?;
                *slot = base * amp.value(time);
            }
            red.set_values(&bc_values).map_err(|e| match e {
                Error::Invalid(what) => Error::Invalid(format!("frame {frame_idx}, time {time}: {what}")),
                other => other,
            })?;
        }

        let mut temp_opt: Vec<Option<f64>> = Vec::with_capacity(n_nodes);
        let mut temperature: Vec<f64> = Vec::with_capacity(n_nodes);
        for &mapped in &node_to_heat {
            match mapped {
                Some(hi) => {
                    let tv = *heat_t.get(hi).ok_or_else(|| Error::Internal("thermal frame temperature index".into()))?;
                    temp_opt.push(Some(tv));
                    temperature.push(tv);
                }
                None => {
                    temp_opt.push(None);
                    temperature.push(tr.initial_temperature);
                }
            }
        }

        let mut f = f_const.clone();
        for (amp, g) in &f_scaled {
            let scale = amp.value(time);
            for (fi, gi) in f.iter_mut().zip(g) {
                *fi += scale * gi;
            }
        }
        add_thermal_loads(&mut f, mesh, &temp_opt, &no_initial)?;

        let mut q = red.rhs(&f, &k);
        chol.solve(&mut q)?;
        let u = red.expand(&q, true);
        if u.iter().any(|x| !x.is_finite()) {
            return Err(Error::Singular(format!("the solution is not finite at frame {frame_idx} (t = {time}); the model is ill-conditioned")));
        }

        let (displacement, rotation, point_motion) = split(&u, mesh);
        let reactions = red.reactions(&k, &u, &f);
        let (reaction_dense, reaction_moment, point_reaction) = split(&reactions, mesh);

        let (mut applied_total, mut reaction_total) = ([0.0; 3], [0.0; 3]);
        for (dof, (fv, rv)) in f.iter().zip(&reactions).enumerate() {
            let Some(d) = mesh.kind(dof).and_then(DofKind::direction) else { continue };
            if let (Some(a), Some(r)) = (applied_total.get_mut(d), reaction_total.get_mut(d)) {
                *a += fv;
                *r += rv;
            }
        }
        let scale = crate::system::balance_scale(&applied_total, &reaction_total, &reaction_dense);
        let ground = mesh.discrete.ground_force(&u, mesh);
        let imbalance = (0..3).map(|c| (applied_total[c] + reaction_total[c] + ground[c]).abs()).fold(0.0, f64::max);
        if scale > 0.0 && imbalance > crate::system::BALANCE_TOLERANCE * scale {
            let rel = imbalance / scale;
            if max_imbalance.is_none_or(|(_, _, prev)| rel > prev) {
                max_imbalance = Some((frame_idx, imbalance, rel));
            }
        }

        let reaction_sparse: Vec<(usize, [f64; 3])> =
            reaction_dense.iter().enumerate().filter(|(_, r)| r.iter().any(|c| *c != 0.0)).map(|(i, r)| (i, *r)).collect();
        let frame_points: Vec<PointFrame> =
            point_motion.iter().zip(&point_reaction).map(|(&displacement, &reaction)| PointFrame { displacement, reaction }).collect();

        let (frame_stress, elements) = if want_stress || is_last {
            let all_points = parallel::map_grained(mesh.elements.len(), GRAIN, |i| -> Result<_> {
                let e = mesh.elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
                let kernel = e.kernel()?;
                let mut ue = Vec::with_capacity(e.nodes.len());
                for &n in &e.nodes {
                    ue.push(*displacement.get(n).ok_or_else(|| Error::Internal("node displacement index".into()))?);
                }
                let thermal_strain = e.thermal_strain(&temp_opt, &no_initial);
                let reference = e.reference_motion(&mesh.layout, &u)?;
                let points =
                    kernel.stresses_from(&e.d, &ue, &reference, thermal_strain.as_ref(), None).map_err(|err| Error::element(e.label, err))?;
                Ok(points)
            });
            let mut sum = vec![[0.0; 6]; n_nodes];
            let mut count = vec![0u32; n_nodes];
            let mut elements = if is_last { Vec::with_capacity(mesh.elements.len()) } else { Vec::new() };
            for ((e, &extrap_idx), computed) in mesh.elements.iter().zip(&elem_extrap).zip(all_points) {
                let points = computed?;
                let values: Vec<[f64; 6]> = points.iter().map(|p| p.stress).collect();
                let (_, _, extrap) = extrapolations.get(extrap_idx).ok_or_else(|| Error::Internal("extrapolation index".into()))?;
                let nodal = extrap.apply(&values);
                for (&n, s) in e.nodes.iter().zip(&nodal) {
                    let acc = sum.get_mut(n).ok_or_else(|| Error::Internal("nodal stress accumulator index".into()))?;
                    let c = count.get_mut(n).ok_or_else(|| Error::Internal("nodal stress count index".into()))?;
                    for comp in 0..6 {
                        acc[comp] += s[comp];
                    }
                    *c += 1;
                }
                if is_last {
                    elements.push(ElementStress { label: e.label, kind: e.kind, points, nodal, plastic_strain: Vec::new() });
                }
            }
            if is_last {
                elements.sort_by_key(|e| e.label);
            }
            let nodal_stress: Vec<[f64; 6]> = sum.iter().zip(&count).map(|(s, c)| s.map(|v| if *c > 0 { v / f64::from(*c) } else { 0.0 })).collect();
            (nodal_stress, elements)
        } else {
            (Vec::new(), Vec::new())
        };

        if is_last {
            let reference_points = mesh
                .points
                .iter()
                .zip(point_motion.iter().zip(&point_reaction))
                .map(|(p, (d, r))| PointResult { name: p.name.clone(), label: p.label, displacement: *d, reaction: *r })
                .collect();
            let von_mises = frame_stress.iter().map(von_mises).collect();
            final_state = Some(FinalState {
                displacement: displacement.clone(),
                rotation,
                reaction: reaction_dense,
                reaction_moment,
                stress: frame_stress.clone(),
                von_mises,
                elements,
                reference_points,
                applied_total,
                reaction_total,
                temperature: temperature.clone(),
            });
        }

        frames.push(TransientCoupledFrame {
            time,
            displacement,
            reaction: reaction_sparse,
            reference_points: frame_points,
            temperature,
            stress: if want_stress { frame_stress } else { Vec::new() },
        });
    }
    fieldcraft_model::progress::count(actual_frames as f64);

    if let Some((frame_idx, imbalance, rel)) = max_imbalance {
        warnings.push(format!("frame {frame_idx}: loads and reactions differ by {imbalance:.3e} (relative {rel:.1e})"));
    }

    let FinalState {
        displacement,
        rotation,
        reaction,
        reaction_moment,
        stress,
        von_mises,
        elements,
        reference_points,
        applied_total,
        reaction_total,
        temperature,
    } = final_state.ok_or_else(|| Error::Internal("transient coupled step produced no final frame".into()))?;

    Ok(StaticResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        displacement,
        rotation,
        reaction,
        reaction_moment,
        stress,
        von_mises,
        elements,
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points,
        applied_total,
        reaction_total,
        stats: Stats { dofs: mesh.dofs(), equations: red.neq(), factor_entries: chol.entries(), lanczos_vectors: 0 },
        warnings,
        table_ranges,
        temperature: Some(temperature),
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
        transient_coupled: Some(TransientCoupledHistory { frames }),
    })
}
