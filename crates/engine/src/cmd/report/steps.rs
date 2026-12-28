use super::*;

pub(super) fn describe_procedure(proc: &Procedure, display: &DisplaySystem) -> String {
    match proc {
        Procedure::Static {} => "Linear static equilibrium".to_string(),
        Procedure::Frequency { modes, min_hz, max_hz } => {
            let mut s = format!("{modes} natural modes");
            if let Some(lo) = min_hz {
                let _ = write!(s, ", min = {}", format_qty(display, Quantity::Frequency, *lo));
            }
            if let Some(hi) = max_hz {
                let _ = write!(s, ", max = {}", format_qty(display, Quantity::Frequency, *hi));
            }
            s
        }
        Procedure::Buckle { modes, shift } => {
            let mut s = format!("{modes} linear buckling modes");
            if let Some(sh) = shift {
                let _ = write!(s, ", shift = {}", format_number(*sh));
            }
            s
        }
        Procedure::ExplicitDynamic(e) => {
            format!("end_time = {}, dt_scale = {}", format_qty(display, Quantity::Time, e.end_time), format_number(e.dt_scale))
        }
        Procedure::ImplicitDynamic(imp) => format!(
            "end_time = {}, dt = {}, HHT-alpha = {}",
            format_qty(display, Quantity::Time, imp.end_time),
            format_qty(display, Quantity::Time, imp.increment),
            format_number(imp.hht_alpha)
        ),
        Procedure::Fluid { domain, end_time, steps, frames, .. } => {
            let len = match (end_time, steps) {
                (Some(t), _) => format!("end_time = {}", format_qty(display, Quantity::Time, *t)),
                (None, Some(n)) => format!("{n} steps"),
                (None, None) => "default length".to_string(),
            };
            format!("domain `{domain}`, {len}, {frames} frames")
        }
        Procedure::HeatTransfer { transient } => match transient {
            None => "Steady-state heat conduction".to_string(),
            Some(t) => format!(
                "Transient heat conduction: end_time = {}, dt = {}, theta = {}, T0 = {}",
                format_qty(display, Quantity::Time, t.end_time),
                format_qty(display, Quantity::Time, t.increment),
                format_number(t.theta),
                format_qty(display, Quantity::Temperature, t.initial_temperature)
            ),
        },
        Procedure::Cavity { modes, order, .. } => format!("{modes} cavity modes, order {order}"),
        Procedure::Driven { start_hz, stop_hz, points, order } => format!(
            "{} to {} ({points} points, order {order})",
            format_qty(display, Quantity::Frequency, *start_hz),
            format_qty(display, Quantity::Frequency, *stop_hz)
        ),
        Procedure::CoupledTemperatureDisplacement {} => "One-way steady thermal-structural coupling".to_string(),
        Procedure::NonlinearStatic(ns) => format!(
            "nlgeom = {}, initial_inc = {}, max_inc = {}",
            ns.nonlinear_geometry,
            format_number(ns.initial_increment),
            format_number(ns.max_increment)
        ),
        Procedure::Harmonic(h) => format!(
            "{} to {} ({} points)",
            format_qty(display, Quantity::Frequency, h.start_hz),
            format_qty(display, Quantity::Frequency, h.stop_hz),
            h.points
        ),
        Procedure::Magnetostatic {} => "Linear 2D magnetostatics".to_string(),
        Procedure::FluidFv(fv) => {
            format!("region `{}`, end_time = {}, {} frames", fv.domain, format_qty(display, Quantity::Time, fv.end_time), fv.frames)
        }
    }
}

pub(super) fn default_fields_for_step(model: &Model, result: &StepResult) -> Vec<Field> {
    if !is_supported(result) {
        return Vec::new();
    }
    let avail = available_in(model, result);
    let mut fields = Vec::new();
    let mut push_if_avail = |f: Field| {
        if avail.contains(&f) && !fields.contains(&f) {
            fields.push(f);
        }
    };
    match result.kind() {
        Kind::Static(st) => {
            if !st.stress.is_empty() {
                push_if_avail(Field::VonMises);
            }
            if !st.displacement.is_empty() {
                push_if_avail(Field::Displacement);
            }
            if st.temperature.is_some() {
                push_if_avail(Field::Temperature);
            }
            if !st.plastic_strain.is_empty() {
                push_if_avail(Field::PlasticStrain);
            }
            if !st.contacts.is_empty() {
                push_if_avail(Field::ContactPressure);
            }
            if avail.contains(&Field::SafetyFactor) && stresses_and_yields(model, result, Pick::default()).is_ok() {
                fields.push(Field::SafetyFactor);
            }
            if avail.contains(&Field::FatigueSafetyFactor) {
                fields.push(Field::FatigueSafetyFactor);
            } else if avail.contains(&Field::FatigueDamage) {
                fields.push(Field::FatigueDamage);
            }
        }
        Kind::Frequency(_) | Kind::Buckling(_) => {
            push_if_avail(Field::Displacement);
        }
        Kind::Explicit(e) => {
            push_if_avail(Field::Displacement);
            if e.frames.last().is_some_and(|f| !f.velocity.is_empty()) {
                push_if_avail(Field::Velocity);
            }
            if e.frames.last().is_some_and(|f| !f.stress.is_empty()) {
                push_if_avail(Field::VonMises);
            }
            if e.frames.last().is_some_and(|f| !f.plastic_strain.is_empty()) {
                push_if_avail(Field::PlasticStrain);
            }
        }
        Kind::Heat(_) => {
            push_if_avail(Field::Temperature);
            push_if_avail(Field::HeatFlux);
        }
        Kind::Harmonic(_) => {
            push_if_avail(Field::Harmonic(HarmonicField::Amplitude));
        }
        Kind::Cavity(_) => {
            push_if_avail(Field::Electric(ElectricField::Magnitude));
        }
        Kind::Magnetostatic(_) => {
            push_if_avail(Field::Magnetic(MagneticField::Magnitude));
        }
        Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Driven(_) => {}
    }
    fields
}

pub(super) fn field_usable_in_step(model: &Model, result: &StepResult, field: Field) -> bool {
    if !is_supported(result) {
        return false;
    }
    if !available_in(model, result).contains(&field) {
        return false;
    }
    if field == Field::SafetyFactor {
        return stresses_and_yields(model, result, Pick::default()).is_ok();
    }
    true
}

pub(super) fn default_bc_sets(model: &Model, step: &str) -> Vec<String> {
    let mut names: Vec<String> = model
        .step(step)
        .map(|st| st.boundary_conditions.iter().filter_map(|bc| model.boundary_condition(bc)?.target().set().map(str::to_string)).collect())
        .unwrap_or_default();
    names.sort();
    names.dedup();
    names
}

pub(super) fn nodal_reaction_sum_si(
    model: &Model,
    r: &fieldcraft_solver::StaticResult,
    nodes: impl Iterator<Item = u32>,
    about: [f64; 3],
) -> (usize, [f64; 3], [f64; 3]) {
    let (mut force, mut moment, mut count) = ([0.0; 3], [0.0; 3], 0usize);
    for label in nodes {
        let (Ok(i), Some(node)) = (r.nodes.binary_search(&label), model.node(label)) else {
            continue;
        };
        let Some(&f) = r.reaction.get(i) else {
            continue;
        };
        let d = [node.xyz[0] - about[0], node.xyz[1] - about[1], node.xyz[2] - about[2]];
        for (dst, &src) in force.iter_mut().zip(&f) {
            *dst += src;
        }
        moment[0] += d[1] * f[2] - d[2] * f[1];
        moment[1] += d[2] * f[0] - d[0] * f[2];
        moment[2] += d[0] * f[1] - d[1] * f[0];
        count += 1;
    }
    (count, force, moment)
}

pub(super) fn force_balance_si(
    applied: [f64; 3],
    reaction: [f64; 3],
    nodal_reactions: &[[f64; 3]],
    ref_point_reactions: &[[f64; 6]],
) -> ([f64; 3], f64, bool) {
    let imbalance = [applied[0] + reaction[0], applied[1] + reaction[1], applied[2] + reaction[2]];
    let max_imb = imbalance.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let net_scale = applied.iter().chain(&reaction).fold(0.0_f64, |m, v| m.max(v.abs()));
    let mut gross_axis = [0.0_f64; 3];
    for r in nodal_reactions {
        for (acc, &v) in gross_axis.iter_mut().zip(r) {
            *acc += v.abs();
        }
    }
    for rp in ref_point_reactions {
        for (acc, &v) in gross_axis.iter_mut().zip(rp.iter().take(3)) {
            *acc += v.abs();
        }
    }
    let scale = net_scale.max(gross_axis.into_iter().fold(0.0_f64, f64::max));
    let rel = if scale > 0.0 { max_imb / scale } else { 0.0 };
    (imbalance, rel, rel <= BALANCE_TOLERANCE)
}

pub(super) fn build_static_reactions(
    model: &Model,
    step: &str,
    st: &fieldcraft_solver::StaticResult,
    requested_sets: Option<&[String]>,
    display: &DisplaySystem,
    warnings: &mut Vec<String>,
) -> Result<ReactionSummary> {
    let about_si = [0.0; 3];
    let set_names: Vec<String> = match requested_sets {
        Some(sets) => sets.to_vec(),
        None => default_bc_sets(model, step),
    };
    let mut per_set = Vec::with_capacity(set_names.len());
    for name in &set_names {
        match model.resolve_set(name) {
            Ok(resolved) => {
                let (nodes, force_si, moment_si) = nodal_reaction_sum_si(model, st, resolved.nodes.iter().copied(), about_si);
                per_set.push(ReactionSetEntry {
                    set: name.clone(),
                    nodes: Some(nodes),
                    faces: None,
                    force: express_vec3(display, Quantity::Force, force_si)?,
                    moment: Some(express_vec3(display, Quantity::Moment, moment_si)?),
                });
            }
            Err(e) => warnings.push(format!("could not resolve reaction set `{name}`: {e}")),
        }
    }
    let (total_nodes, total_force_si, total_moment_si) = nodal_reaction_sum_si(model, st, st.nodes.iter().copied(), about_si);
    let has_cyclic = st.nonlinear.is_none() && !model.cyclic_symmetries().is_empty();
    let has_twist = model.sections().values().any(|sec| matches!(sec.kind, SectionKind::Axisymmetric { twist: true }));
    let has_grounded_spring = model.springs().values().any(|sp| matches!(sp, Spring::Spring { second: None, .. }));
    let (imbalance, relative_imbalance, balanced, note) = if has_cyclic {
        (
            None,
            None,
            None,
            Some(
                "equilibrium check omitted: model uses cyclic symmetry, so transverse forces cross sector cuts and do not balance within one sector (see step warnings for the solver's axial force and torque check)"
                    .to_string(),
            ),
        )
    } else if has_twist {
        (
            None,
            None,
            None,
            Some(
                "equilibrium check omitted: axisymmetric model with twist balances hoop forces as torque about the axis rather than a Cartesian Z sum (see step warnings for the solver's balance check)"
                    .to_string(),
            ),
        )
    } else if has_grounded_spring {
        (
            None,
            None,
            None,
            Some(
                "equilibrium check omitted: model includes grounded springs whose support forces are not stored separately in StaticResult (see step warnings for the solver's balance check)"
                    .to_string(),
            ),
        )
    } else {
        let rp_reactions: Vec<[f64; 6]> = st.reference_points.iter().map(|rp| rp.reaction).collect();
        let (imb_si, rel_imb, bal) = force_balance_si(st.applied_total, st.reaction_total, &st.reaction, &rp_reactions);
        (Some(express_vec3(display, Quantity::Force, imb_si)?), Some(rel_imb), Some(bal), None)
    };
    Ok(ReactionSummary {
        about: Some(express_vec3(display, Quantity::Length, about_si)?),
        force_unit: display.symbol(Quantity::Force).to_string(),
        moment_unit: Some(display.symbol(Quantity::Moment).to_string()),
        length_unit: display.symbol(Quantity::Length).to_string(),
        sets: per_set,
        total: ReactionTotalEntry {
            nodes: Some(total_nodes),
            faces: None,
            force: express_vec3(display, Quantity::Force, total_force_si)?,
            moment: Some(express_vec3(display, Quantity::Moment, total_moment_si)?),
        },
        reaction_total: express_vec3(display, Quantity::Force, st.reaction_total)?,
        applied_total: express_vec3(display, Quantity::Force, st.applied_total)?,
        imbalance,
        relative_imbalance,
        balanced,
        note,
    })
}

pub(super) fn build_grid_reactions(
    model: &Model,
    step: &str,
    grid: &crate::results::GridResult,
    requested_sets: Option<&[String]>,
    display: &DisplaySystem,
    warnings: &mut Vec<String>,
) -> Result<ReactionSummary> {
    let set_names: Vec<String> = match requested_sets {
        Some(sets) => sets.to_vec(),
        None => default_bc_sets(model, step),
    };
    let mut per_set = Vec::with_capacity(set_names.len());
    for name in &set_names {
        let Some(set) = model.set(name) else { continue };
        let mesh = !(set.nodes.is_empty() && set.elements.is_empty() && set.faces.is_empty() && set.edges.is_empty());
        let other = set.geometry.iter().any(|g| !grid.bodies.contains(&g.body) || g.entity.dimension() < 2);
        if mesh || other {
            warnings.push(format!("set `{name}` is not a face set of {} (omitted from grid reaction sums)", grid.named()));
            continue;
        }
        let mut force_si = [0.0; 3];
        let mut faces = 0usize;
        for r in &grid.reactions {
            let matches_set = fieldcraft_model::GeometryRef::face(r.body.as_str(), r.face.as_str())
                .is_ok_and(|face| set.geometry.iter().any(|g| (g.entity == Entity::Body && g.body == r.body) || g.selects(&face)));
            if matches_set {
                for (dst, &src) in force_si.iter_mut().zip(&r.force) {
                    *dst += src;
                }
                faces += 1;
            }
        }
        per_set.push(ReactionSetEntry {
            set: name.clone(),
            nodes: None,
            faces: Some(faces),
            force: express_vec3(display, Quantity::Force, force_si)?,
            moment: None,
        });
    }
    let mut total_force_si = [0.0; 3];
    for r in &grid.reactions {
        for (dst, &src) in total_force_si.iter_mut().zip(&r.force) {
            *dst += src;
        }
    }
    let face_forces: Vec<[f64; 3]> = grid.reactions.iter().map(|r| r.force).collect();
    let (imb_si, rel_imb, balanced) = force_balance_si(grid.result.applied_total, grid.result.reaction_total, &face_forces, &[]);
    Ok(ReactionSummary {
        about: None,
        force_unit: display.symbol(Quantity::Force).to_string(),
        moment_unit: None,
        length_unit: display.symbol(Quantity::Length).to_string(),
        sets: per_set,
        total: ReactionTotalEntry {
            nodes: None,
            faces: Some(grid.reactions.len()),
            force: express_vec3(display, Quantity::Force, total_force_si)?,
            moment: None,
        },
        reaction_total: express_vec3(display, Quantity::Force, grid.result.reaction_total)?,
        applied_total: express_vec3(display, Quantity::Force, grid.result.applied_total)?,
        imbalance: Some(express_vec3(display, Quantity::Force, imb_si)?),
        relative_imbalance: Some(rel_imb),
        balanced: Some(balanced),
        note: Some("solved on a grid: per-face reaction forces are summed with no moment".to_string()),
    })
}

pub(super) fn build_nonlinear_summary(st: &fieldcraft_solver::StaticResult, display: &DisplaySystem) -> Result<Option<NonlinearSummary>> {
    let Some(h) = &st.nonlinear else {
        return Ok(None);
    };
    let increments_total = h.increments.len();
    let increments_converged = h.increments.iter().filter(|i| i.converged).count();
    let cutbacks = increments_total.saturating_sub(increments_converged);
    let final_load_factor = h.increments.iter().rev().find(|i| i.converged).map(|i| i.load_factor);
    let mut contacts = Vec::with_capacity(st.contacts.len());
    for c in &st.contacts {
        contacts.push(NonlinearContactSummary {
            name: c.name.clone(),
            force: express_vec3(display, Quantity::Force, c.force)?,
            normal_force: express_opt(display, Quantity::Force, c.normal_force)?,
            max_penetration: express_opt(display, Quantity::Length, c.penetration)?,
            augmentations: c.augmentations,
            force_unit: display.symbol(Quantity::Force).to_string(),
            length_unit: display.symbol(Quantity::Length).to_string(),
        });
    }
    Ok(Some(NonlinearSummary {
        increments_total,
        increments_converged,
        cutbacks,
        newton_iterations: h.iterations,
        final_load_factor,
        frames: h.frames.len(),
        critical_points: h.critical_points.len(),
        contacts,
    }))
}

pub(super) fn build_modal_summary(freq: &fieldcraft_solver::FrequencyResult, display: &DisplaySystem) -> Result<ModalSummary> {
    let cum = freq.cumulative_mass_fraction();
    let mut modes = Vec::with_capacity(freq.modes.len());
    for (idx, (mode, &cum_pct)) in freq.modes.iter().zip(&cum).enumerate() {
        let eff_pct = freq.mode_mass_fraction(mode);
        modes.push(ModalModeEntry {
            mode: idx + 1,
            frequency: express_opt(display, Quantity::Frequency, mode.frequency)?,
            eigenvalue: express_opt(display, Quantity::Eigenvalue, mode.eigenvalue)?,
            effective_mass_pct: eff_pct,
            cumulative_mass_pct: cum_pct,
        });
    }
    let cumulative_mass_pct = cum.last().copied().unwrap_or([0.0; 6]);
    Ok(ModalSummary {
        frequency_unit: display.symbol(Quantity::Frequency).to_string(),
        mass_unit: display.symbol(Quantity::Mass).to_string(),
        inertia_unit: display.symbol(Quantity::RotaryInertia).to_string(),
        length_unit: display.symbol(Quantity::Length).to_string(),
        total_mass: express_opt(display, Quantity::Mass, freq.total_mass)?,
        total_mass_axis: express_vec3(display, Quantity::Mass, freq.total_mass_axis)?,
        center_of_mass: express_vec3(display, Quantity::Length, freq.center_of_mass)?,
        total_inertia: express_vec3(display, Quantity::RotaryInertia, freq.total_inertia)?,
        modes,
        cumulative_mass_pct,
    })
}

pub(super) fn build_buckling_summary(buckle: &fieldcraft_solver::BucklingResult) -> BucklingSummary {
    let modes = buckle.modes.iter().enumerate().map(|(i, m)| BucklingModeEntry { mode: i + 1, load_factor: m.eigenvalue }).collect();
    BucklingSummary { modes, negative_load_factors: buckle.found.negative.clone(), shift: buckle.found.shift, below_shift: buckle.found.below_shift }
}

pub(super) fn build_heat_summary(model: &Model, step: &str, heat: &fieldcraft_solver::HeatResult, display: &DisplaySystem) -> Result<HeatSummary> {
    let transient = matches!(model.step(step).map(|s| &s.procedure), Some(Procedure::HeatTransfer { transient: Some(_) })) || heat.frames.len() > 1;
    let end_time = if transient { heat.times.last().map(|&t| express_opt(display, Quantity::Time, t)).transpose()? } else { None };
    let mut loads = Vec::with_capacity(heat.loads.len());
    for l in &heat.loads {
        loads.push(HeatLoadFlowEntry { name: l.name.clone(), kind: l.kind.clone(), heat: express_opt(display, Quantity::Power, l.heat)? });
    }
    let applied_si = heat.applied_total;
    let imb_si = applied_si + heat.reaction_total;
    // Measure against gross flows so equal-and-opposite prescribed temperatures cancel cleanly.
    let reaction_gross: f64 = heat.reaction.iter().map(|v| v.abs()).sum();
    let load_gross: f64 = heat.loads.iter().map(|l| l.heat.abs()).sum();
    let scale = applied_si.abs().max(heat.reaction_total.abs()).max(reaction_gross).max(load_gross);
    let rel = if scale > 0.0 { imb_si.abs() / scale } else { 0.0 };
    let balanced = (!transient).then_some(rel <= BALANCE_TOLERANCE);
    Ok(HeatSummary {
        power_unit: display.symbol(Quantity::Power).to_string(),
        time_unit: display.symbol(Quantity::Time).to_string(),
        transient,
        frames: heat.frames.len(),
        end_time,
        loads,
        applied_total: express_opt(display, Quantity::Power, applied_si)?,
        reaction_total: express_opt(display, Quantity::Power, heat.reaction_total)?,
        imbalance: express_opt(display, Quantity::Power, imb_si)?,
        relative_imbalance: rel,
        balanced,
        heat_flows: heat_flows(heat, display),
    })
}

pub(super) fn build_dynamic_energy_summary(
    model: &Model,
    step: &str,
    exp: &fieldcraft_explicit::ExplicitResult,
    display: &DisplaySystem,
) -> Result<DynamicEnergySummary> {
    let is_implicit = matches!(model.step(step).map(|s| &s.procedure), Some(Procedure::ImplicitDynamic(_)));
    let e = exp.energy;
    let en = |v: f64| express_opt(display, Quantity::Energy, v);
    let mass_scaling = match &exp.mass_scaling {
        None => None,
        Some(ms) => Some(MassScalingReport {
            target_increment: express_opt(display, Quantity::Time, ms.target_increment)?,
            elements: ms.elements,
            added_mass: express_opt(display, Quantity::Mass, ms.added_mass)?,
            fraction: ms.fraction,
        }),
    };
    Ok(DynamicEnergySummary {
        is_implicit_dynamic: is_implicit,
        completed: exp.completed,
        increments: exp.increments,
        initial_increment: express_opt(display, Quantity::Time, exp.initial_increment)?,
        end_time: express_opt(display, Quantity::Time, exp.time)?,
        total_mass: express_opt(display, Quantity::Mass, exp.total_mass)?,
        frames: exp.frames.len(),
        history_samples: exp.history.time.len(),
        eroded_elements: exp.eroded.len(),
        time_unit: display.symbol(Quantity::Time).to_string(),
        mass_unit: display.symbol(Quantity::Mass).to_string(),
        energy_unit: display.symbol(Quantity::Energy).to_string(),
        initial_kinetic: en(exp.initial_kinetic)?,
        kinetic: en(e.kinetic)?,
        internal: en(e.internal)?,
        hourglass: en(e.hourglass)?,
        viscous: en(e.viscous)?,
        external: en(e.external)?,
        constraint: en(e.constraint)?,
        contact: en(e.contact)?,
        friction: en(e.friction)?,
        plastic: en(e.plastic)?,
        eroded: en(e.eroded)?,
        added_kinetic: en(e.added_kinetic)?,
        balance: en(e.balance)?,
        relative_error: e.relative_error(exp.initial_kinetic),
        mass_scaling,
    })
}

pub(super) fn build_fluid_lbm_summary(fluid: &fieldcraft_lbm::FluidResult, display: &DisplaySystem) -> Result<FluidLbmSummary> {
    let ports = fluid.frames.len().checked_sub(1).map(|last| fluid_ports(fluid, last, display));
    let mut components = Vec::new();
    for c in fluid.components() {
        components.push(FluidComponentEntry {
            body: c.body,
            peak_temperature: c.peak.map(|p| express_opt(display, Quantity::Temperature, p.temperature)).transpose()?,
            limit: c.limit.map(|t| express_opt(display, Quantity::Temperature, t)).transpose()?,
            margin: c.margin.map(|m| express_opt(display, Quantity::TemperatureDifference, m)).transpose()?,
            ok: c.ok,
        });
    }
    Ok(FluidLbmSummary {
        cells: fluid.stats.cells,
        fluid_cells: fluid.stats.fluid_cells,
        steps: fluid.stats.steps,
        time_step: express_opt(display, Quantity::Time, fluid.stats.time_step)?,
        end_time: express_opt(display, Quantity::Time, fluid.stats.end_time)?,
        velocity_scale: express_opt(display, Quantity::Velocity, fluid.stats.velocity)?,
        mach: fluid.stats.mach,
        backend: fluid.stats.backend.clone(),
        frames: fluid.frames.len(),
        time_unit: display.symbol(Quantity::Time).to_string(),
        velocity_unit: display.symbol(Quantity::Velocity).to_string(),
        temperature_unit: display.symbol(Quantity::Temperature).to_string(),
        steady_reason: fluid.steady.as_ref().map(|s| s.reason.name().to_string()),
        ports,
        components,
    })
}

pub(super) fn build_fluid_fv_summary(fv: &fieldcraft_fv::result::FvResult, display: &DisplaySystem) -> Result<FluidFvSummary> {
    let end_time = fv.frames.last().map(|f| express_opt(display, Quantity::Time, f.time)).transpose()?;
    let mut groups = Vec::with_capacity(fv.history.groups.len());
    for g in &fv.history.groups {
        let (Some(&last_f), Some(&last_m)) = (g.forces.last(), g.moments.last()) else { continue };
        let coeffs = fv.coefficients(last_f);
        groups.push(FluidFvGroupEntry {
            name: g.name.clone(),
            final_force: express_vec3(display, Quantity::Force, last_f)?,
            final_moment: express_vec3(display, Quantity::Moment, last_m)?,
            c_d: coeffs.map(|(cd, _)| cd),
            c_l: coeffs.map(|(_, cl)| cl),
        });
    }
    Ok(FluidFvSummary {
        cells: fv.stats.cells,
        steps: fv.stats.steps,
        time_step: express_opt(display, Quantity::Time, fv.stats.dt)?,
        end_time,
        mach: fv.stats.mach,
        backend: fv.stats.backend.clone(),
        stop_reason: fv.stop.name().to_string(),
        frames: fv.frames.len(),
        time_unit: display.symbol(Quantity::Time).to_string(),
        force_unit: display.symbol(Quantity::Force).to_string(),
        moment_unit: display.symbol(Quantity::Moment).to_string(),
        groups,
    })
}

pub(super) struct StepBuildOptions<'a> {
    pub(super) requested_fields: Option<&'a [Field]>,
    pub(super) requested_sets: Option<&'a [String]>,
    pub(super) top: usize,
    pub(super) display: &'a DisplaySystem,
}

pub(super) fn build_step_report(model: &Model, step_name: &str, result: &StepResult, opts: &StepBuildOptions<'_>) -> Result<StepReport> {
    fieldcraft_model::progress::check()?;
    let step_def = model.step(step_name);
    let active_boundary_conditions: Vec<String> = step_def.map(|st| st.boundary_conditions.iter().cloned().collect()).unwrap_or_default();
    let active_loads: Vec<String> = step_def.map(|st| st.loads.iter().cloned().collect()).unwrap_or_default();
    let mut warnings = Vec::new();

    let (procedure, default_details) = match result {
        StepResult::Grid(g) => ("static_grid", format!("Grid solve on {}", g.named())),
        StepResult::Fluid(_) => ("fluid", "Lattice-Boltzmann fluid flow".to_string()),
        StepResult::FluidFv(_) => ("fluid_fv", "Finite-volume fluid flow".to_string()),
        StepResult::Explicit(_) => {
            let is_imp = matches!(step_def.map(|st| &st.procedure), Some(Procedure::ImplicitDynamic(_)));
            if is_imp {
                ("implicit_dynamic", "Implicit transient dynamics".to_string())
            } else {
                ("explicit_dynamic", "Explicit transient dynamics".to_string())
            }
        }
        StepResult::Implicit(imp) => match imp {
            fieldcraft_solver::StepResult::Static(st) => {
                if st.nonlinear.is_some() {
                    ("nonlinear_static", "Nonlinear static equilibrium".to_string())
                } else if st.temperature.is_some() {
                    ("coupled_temperature_displacement", "Coupled thermal-structural equilibrium".to_string())
                } else {
                    ("static", "Linear static equilibrium".to_string())
                }
            }
            fieldcraft_solver::StepResult::Frequency(_) => ("frequency", "Natural frequency extraction".to_string()),
            fieldcraft_solver::StepResult::Buckling(_) => ("buckling", "Linear buckling analysis".to_string()),
            fieldcraft_solver::StepResult::Heat(_) => ("heat_transfer", "Heat conduction analysis".to_string()),
            fieldcraft_solver::StepResult::Cavity(_) => ("cavity", "Electromagnetic cavity resonance".to_string()),
            fieldcraft_solver::StepResult::Harmonic(_) => ("harmonic", "Direct harmonic response".to_string()),
            fieldcraft_solver::StepResult::Magnetostatic(_) => ("magnetostatic", "Linear 2D magnetostatics".to_string()),
            fieldcraft_solver::StepResult::Driven(_) => ("driven", "Driven electromagnetic sweep".to_string()),
        },
    };
    let procedure_details = step_def.map_or(default_details, |st| describe_procedure(&st.procedure, opts.display));

    let mut solver_stats = SolverStats::default();
    let mut reactions = None;
    let mut nonlinear = None;
    let mut modal = None;
    let mut buckling = None;
    let mut heat = None;
    let mut dynamic_energy = None;
    let mut harmonic = None;
    let mut cavity = None;
    let mut magnetostatic = None;
    let mut driven = None;
    let mut fluid = None;
    let mut fluid_fv = None;

    match result {
        StepResult::Grid(g) => {
            solver_stats.nodes = Some(g.result.nodes.len());
            solver_stats.dofs = Some(g.result.stats.dofs);
            solver_stats.equations = Some(g.result.stats.equations);
            solver_stats.factor_entries = Some(g.result.stats.factor_entries);
            warnings.extend(g.result.warnings.iter().cloned());
            reactions = Some(build_grid_reactions(model, step_name, g, opts.requested_sets, opts.display, &mut warnings)?);
        }
        StepResult::Explicit(e) => {
            solver_stats.nodes = Some(e.nodes.len());
            solver_stats.frames = Some(e.frames.len());
            solver_stats.increments = Some(e.increments);
            warnings.extend(e.warnings.iter().cloned());
            dynamic_energy = Some(build_dynamic_energy_summary(model, step_name, e, opts.display)?);
        }
        StepResult::Fluid(f) => {
            solver_stats.cells = Some(f.stats.cells as u64);
            solver_stats.fluid_cells = Some(f.stats.fluid_cells);
            solver_stats.steps = Some(f.stats.steps);
            solver_stats.frames = Some(f.frames.len());
            solver_stats.backend = Some(f.stats.backend.clone());
            solver_stats.stop_reason = f.steady.as_ref().map(|s| s.reason.name().to_string());
            warnings.extend(f.warnings.iter().cloned());
            fluid = Some(build_fluid_lbm_summary(f, opts.display)?);
        }
        StepResult::FluidFv(f) => {
            solver_stats.cells = Some(f.stats.cells);
            solver_stats.steps = Some(f.stats.steps);
            solver_stats.frames = Some(f.frames.len());
            solver_stats.backend = Some(f.stats.backend.clone());
            solver_stats.stop_reason = Some(f.stop.name().to_string());
            warnings.extend(f.warnings.iter().cloned());
            fluid_fv = Some(build_fluid_fv_summary(f, opts.display)?);
        }
        StepResult::Implicit(imp) => match imp {
            fieldcraft_solver::StepResult::Static(st) => {
                solver_stats.nodes = Some(st.nodes.len());
                solver_stats.dofs = Some(st.stats.dofs);
                solver_stats.equations = Some(st.stats.equations);
                solver_stats.factor_entries = Some(st.stats.factor_entries);
                if let Some(h) = &st.nonlinear {
                    solver_stats.frames = Some(h.frames.len());
                    solver_stats.increments = Some(h.increments.len() as u64);
                }
                warnings.extend(st.warnings.iter().cloned());
                reactions = Some(build_static_reactions(model, step_name, st, opts.requested_sets, opts.display, &mut warnings)?);
                nonlinear = build_nonlinear_summary(st, opts.display)?;
            }
            fieldcraft_solver::StepResult::Frequency(f) => {
                solver_stats.nodes = Some(f.nodes.len());
                solver_stats.dofs = Some(f.stats.dofs);
                solver_stats.equations = Some(f.stats.equations);
                solver_stats.factor_entries = Some(f.stats.factor_entries);
                solver_stats.lanczos_vectors = Some(f.stats.lanczos_vectors);
                warnings.extend(f.warnings.iter().cloned());
                modal = Some(build_modal_summary(f, opts.display)?);
            }
            fieldcraft_solver::StepResult::Buckling(b) => {
                solver_stats.nodes = Some(b.nodes.len());
                solver_stats.dofs = Some(b.stats.dofs);
                solver_stats.equations = Some(b.stats.equations);
                solver_stats.factor_entries = Some(b.stats.factor_entries);
                solver_stats.lanczos_vectors = Some(b.stats.lanczos_vectors);
                warnings.extend(b.warnings.iter().cloned());
                buckling = Some(build_buckling_summary(b));
            }
            fieldcraft_solver::StepResult::Heat(h) => {
                solver_stats.nodes = Some(h.nodes.len());
                solver_stats.dofs = Some(h.stats.dofs);
                solver_stats.equations = Some(h.stats.equations);
                solver_stats.factor_entries = Some(h.stats.factor_entries);
                solver_stats.frames = Some(h.frames.len());
                warnings.extend(h.warnings.iter().cloned());
                heat = Some(build_heat_summary(model, step_name, h, opts.display)?);
            }
            fieldcraft_solver::StepResult::Harmonic(h) => {
                solver_stats.nodes = Some(h.nodes.len());
                solver_stats.dofs = Some(h.stats.dofs);
                solver_stats.equations = Some(h.stats.equations);
                solver_stats.factor_entries = Some(h.stats.factor_entries);
                solver_stats.frames = Some(h.frames.len());
                warnings.extend(h.warnings.iter().cloned());
                let mut freqs = Vec::with_capacity(h.frames.len());
                for frame in &h.frames {
                    freqs.push(express_opt(opts.display, Quantity::Frequency, frame.frequency)?);
                }
                harmonic = Some(HarmonicSummary {
                    frequency_unit: opts.display.symbol(Quantity::Frequency).to_string(),
                    frames: freqs.len(),
                    min_frequency: freqs.first().copied(),
                    max_frequency: freqs.last().copied(),
                    frequencies: freqs,
                });
            }
            fieldcraft_solver::StepResult::Cavity(c) => {
                solver_stats.nodes = Some(c.nodes.len());
                solver_stats.dofs = Some(c.stats.dofs);
                solver_stats.equations = Some(c.stats.equations);
                solver_stats.factor_entries = Some(c.stats.factor_entries);
                solver_stats.lanczos_vectors = Some(c.stats.lanczos_vectors);
                solver_stats.order = Some(c.order);
                warnings.extend(c.warnings.iter().cloned());
                let mut modes = Vec::with_capacity(c.modes.len());
                for (i, m) in c.modes.iter().enumerate() {
                    modes.push(CavityModeEntry {
                        mode: i + 1,
                        frequency: express_opt(opts.display, Quantity::Frequency, m.frequency)?,
                        quality: m.quality,
                    });
                }
                cavity = Some(CavitySummary {
                    frequency_unit: opts.display.symbol(Quantity::Frequency).to_string(),
                    order: c.order,
                    null_space: c.null_space,
                    modes,
                });
            }
            fieldcraft_solver::StepResult::Magnetostatic(m) => {
                solver_stats.nodes = Some(m.nodes.len());
                solver_stats.dofs = Some(m.stats.dofs);
                solver_stats.equations = Some(m.stats.equations);
                solver_stats.factor_entries = Some(m.stats.factor_entries);
                warnings.extend(m.warnings.iter().cloned());
                let mut bodies = Vec::with_capacity(m.bodies.len());
                for b in &m.bodies {
                    bodies.push(MagnetostaticBodyEntry {
                        name: b.name.clone(),
                        force: express_vec2(opts.display, Quantity::ForcePerLength, b.force)?,
                        torque: express_opt(opts.display, Quantity::Force, b.torque)?,
                    });
                }
                magnetostatic = Some(MagnetostaticSummary {
                    force_per_length_unit: opts.display.symbol(Quantity::ForcePerLength).to_string(),
                    torque_per_length_unit: opts.display.symbol(Quantity::Force).to_string(),
                    bodies,
                });
            }
            fieldcraft_solver::StepResult::Driven(d) => {
                solver_stats.dofs = Some(d.stats.dofs);
                solver_stats.equations = Some(d.stats.equations);
                solver_stats.factor_entries = Some(d.stats.factor_entries);
                solver_stats.order = Some(d.order);
                warnings.extend(d.warnings.iter().cloned());
                let mut ports = Vec::with_capacity(d.ports.len());
                for port in &d.ports {
                    ports.push(DrivenPortEntry {
                        port: port.port,
                        mode: port.mode.clone(),
                        width: express_opt(opts.display, Quantity::Length, port.width)?,
                        height: express_opt(opts.display, Quantity::Length, port.height)?,
                        cutoff: express_opt(opts.display, Quantity::Frequency, port.cutoff)?,
                        next_cutoff: express_opt(opts.display, Quantity::Frequency, port.next_cutoff)?,
                    });
                }
                let min_frequency = d.points.first().map(|pt| express_opt(opts.display, Quantity::Frequency, pt.frequency)).transpose()?;
                let max_frequency = d.points.last().map(|pt| express_opt(opts.display, Quantity::Frequency, pt.frequency)).transpose()?;
                driven = Some(DrivenSummary {
                    frequency_unit: opts.display.symbol(Quantity::Frequency).to_string(),
                    length_unit: opts.display.symbol(Quantity::Length).to_string(),
                    order: d.order,
                    ports,
                    frequency_points: d.points.len(),
                    min_frequency,
                    max_frequency,
                    has_far_field: d.points.iter().any(|pt| pt.far_field.is_some()),
                });
            }
        },
    }

    let mut extremes = Vec::new();
    if is_supported(result) {
        let fields_to_eval: Vec<Field> = match opts.requested_fields {
            Some(req) => {
                let mut usable = Vec::new();
                for &f in req {
                    if field_usable_in_step(model, result, f) {
                        usable.push(f);
                    } else {
                        warnings.push(format!("field `{}` is not available on step `{step_name}` (skipped)", f.id()));
                    }
                }
                usable
            }
            None => default_fields_for_step(model, result),
        };
        let mode = result.kind().modes().map(|_| 1);
        for &field in &fields_to_eval {
            let global_query =
                ExtremesQuery { step: step_name, field, set: None, body: None, frame: FrameSpec::Default, mode, top: opts.top, min_distance: None };
            let ext = compute_extremes(model, result, &global_query, opts.display)?;
            extremes.push(ext);
            if let Some(sets) = opts.requested_sets {
                for set_name in sets {
                    let set_query = ExtremesQuery { set: Some(set_name), ..global_query };
                    match compute_extremes(model, result, &set_query, opts.display) {
                        Ok(scoped) => extremes.push(scoped),
                        Err(EngineError::Param(prob)) if prob.path == "set" => {
                            warnings.push(format!("set `{set_name}` has no result nodes in step `{step_name}` for `{}` (skipped)", field.id()));
                        }
                        Err(e) => return Err(e),
                    }
                }
            }
        }
    }

    Ok(StepReport {
        name: step_name.to_string(),
        procedure: procedure.to_string(),
        procedure_details,
        active_boundary_conditions,
        active_loads,
        solver_stats,
        extremes,
        reactions,
        nonlinear,
        modal,
        buckling,
        heat,
        dynamic_energy,
        harmonic,
        cavity,
        magnetostatic,
        driven,
        fluid,
        fluid_fv,
        warnings,
    })
}

// ---- Escaping & pure-Rust RFC 4648 base64 ----
