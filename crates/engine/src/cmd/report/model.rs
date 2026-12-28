use super::*;

pub(super) fn build_metadata(s: &Session, title: String, display: &DisplaySystem) -> ReportMetadata {
    let source = |src: &fieldcraft_io::SourceFile| SourceProvenance {
        path: src.path().to_string(),
        sha256: src.sha256().to_string(),
        embedded: src.embedded().map(str::to_string),
        unit: src.unit().map(str::to_string),
    };
    let geometry = GeometryProvenance { design: s.sources.design.as_ref().map(source), meshes: s.sources.meshes.iter().map(source).collect() };
    ReportMetadata {
        title,
        fieldcraft_version: env!("CARGO_PKG_VERSION").to_string(),
        unit_system: display.label(),
        units: build_unit_map(display),
        model_revision: s.revision(),
        model_path: s.path.clone(),
        sample: s.sample.map(str::to_string),
        geometry,
        generation_note: "Deterministic engineering report generated from current solved results in display units (no timestamps).".to_string(),
    }
}

pub(super) fn element_kind_label(kind: ElementKind) -> &'static str {
    match kind {
        ElementKind::Rod2 => "rod2",
        ElementKind::Rod3 => "rod3",
        ElementKind::Beam2 => "beam2",
        ElementKind::Beam3 => "beam3",
        ElementKind::Tri3 => "tri3",
        ElementKind::Tri6 => "tri6",
        ElementKind::Quad4 => "quad4",
        ElementKind::Quad8 => "quad8",
        ElementKind::Tet4 => "tet4",
        ElementKind::Tet10 => "tet10",
        ElementKind::Wedge6 => "wedge6",
        ElementKind::Pyramid5 => "pyramid5",
        ElementKind::Hex8 => "hex8",
        ElementKind::Hex20 => "hex20",
        ElementKind::Pyramid13 => "pyramid13",
    }
}

pub(super) fn severity_label(severity: Severity) -> &'static str {
    match severity {
        Severity::Error => "error",
        Severity::Warning => "warning",
    }
}

pub(super) fn collect_diagnostics(s: &Session) -> ModelCheckSummary {
    let mut diagnostics = s.model.check();
    if let Some(design) = s.design.as_deref() {
        let surfaces: BTreeSet<_> = s.surfaces.iter().map(|surface| surface.name.as_str()).collect();
        for (set, definition) in s.model.sets() {
            let bodies: BTreeSet<_> = definition
                .geometry
                .iter()
                .filter(|reference| matches!(reference.entity, Entity::Edge(_) | Entity::Vertex(_)) || !surfaces.contains(reference.body.as_str()))
                .map(|reference| reference.body.as_str())
                .collect();
            for body in bodies {
                if crate::cmd::names::missing_partition_cell(design, body) {
                    diagnostics.push(Diagnostic {
                        severity: Severity::Error,
                        subject: format!("set `{set}`"),
                        message: format!("the open CAD design no longer has partition cell `{body}`. Update the set"),
                    });
                }
            }
        }
        for (body, n) in crate::cmd::replace::stale(&s.model, design) {
            diagnostics.push(Diagnostic {
                severity: Severity::Warning,
                subject: format!("body `{body}`"),
                message: format!(
                    "{n} elements mesh a body the open design no longer has (its partitions changed since it was meshed); mesh.clear removes them"
                ),
            });
        }
    }
    if let Some(why) = s.mesh_outdated() {
        diagnostics.push(Diagnostic { severity: Severity::Warning, subject: "mesh".into(), message: why });
    }
    diagnostics.sort();
    let errors = diagnostics.iter().filter(|d| d.severity == Severity::Error).count();
    let warnings = diagnostics.len().saturating_sub(errors);
    let entries = diagnostics
        .into_iter()
        .map(|d| DiagnosticEntry { severity: severity_label(d.severity).to_string(), subject: d.subject, message: d.message })
        .collect();
    ModelCheckSummary { ready: errors == 0, errors, warnings, diagnostics: entries }
}

pub(super) fn describe_material(mat: &Material, display: &DisplaySystem) -> String {
    let mut parts = Vec::new();
    if let Some(elastic) = &mat.elastic {
        match *elastic {
            Elastic::Isotropic { young, poisson } => {
                parts.push(format!("isotropic E = {}, nu = {}", format_qty(display, Quantity::Pressure, young), format_number(poisson)));
            }
            Elastic::EngineeringConstants { young, poisson, shear } => {
                parts.push(format!(
                    "orthotropic E = {}, nu = [{}, {}, {}], G = {}",
                    format_vec3_qty(display, Quantity::Pressure, young),
                    format_number(poisson[0]),
                    format_number(poisson[1]),
                    format_number(poisson[2]),
                    format_vec3_qty(display, Quantity::Pressure, shear)
                ));
            }
        }
    }
    if let Some(hyper) = &mat.hyperelastic {
        match *hyper {
            Hyperelastic::NeoHookean {} => parts.push("hyperelastic: neo-Hookean".to_string()),
            Hyperelastic::MooneyRivlin { c01 } => {
                parts.push(format!("hyperelastic: Mooney-Rivlin (C01 = {})", format_qty(display, Quantity::Pressure, c01)));
            }
            Hyperelastic::Yeoh { c20, c30 } => {
                parts.push(format!(
                    "hyperelastic: Yeoh (C20 = {}, C30 = {})",
                    format_qty(display, Quantity::Pressure, c20),
                    format_qty(display, Quantity::Pressure, c30)
                ));
            }
        }
    }
    if let Some(rho) = mat.density {
        parts.push(format!("rho = {}", format_qty(display, Quantity::Density, rho)));
    }
    if let Some(strength) = &mat.strength {
        let mut s = format!("Sy = {}", format_qty(display, Quantity::Pressure, strength.yield_strength));
        if let Some(su) = strength.ultimate {
            let _ = write!(s, ", Su = {}", format_qty(display, Quantity::Pressure, su));
        }
        parts.push(s);
    }
    if let Some(plastic) = &mat.plastic {
        match plastic {
            Plastic::Bilinear { yield_stress, hardening_modulus, hardening } => {
                let h_kind = match hardening {
                    Hardening::Isotropic => "isotropic",
                    Hardening::Kinematic => "kinematic",
                };
                parts.push(format!(
                    "plasticity: bilinear ({h_kind}, Sy0 = {}, H = {})",
                    format_qty(display, Quantity::Pressure, *yield_stress),
                    format_qty(display, Quantity::Pressure, *hardening_modulus)
                ));
            }
            Plastic::Table { points } => {
                parts.push(format!(
                    "plasticity: tabulated ({} points, Sy0 = {})",
                    points.len(),
                    format_qty(display, Quantity::Pressure, plastic.initial_yield())
                ));
            }
            Plastic::JohnsonCook { a, b, n, c, m, .. } => {
                parts.push(format!(
                    "plasticity: Johnson-Cook (A = {}, B = {}, n = {}, C = {}, m = {})",
                    format_qty(display, Quantity::Pressure, *a),
                    format_qty(display, Quantity::Pressure, *b),
                    format_number(*n),
                    format_number(*c),
                    format_number(*m)
                ));
            }
        }
    }
    if let Some(damage) = &mat.damage {
        match *damage {
            Damage::JohnsonCook { d1, d2, d3, d4, d5 } => {
                parts.push(format!(
                    "damage: Johnson-Cook (D1={}, D2={}, D3={}, D4={}, D5={})",
                    format_number(d1),
                    format_number(d2),
                    format_number(d3),
                    format_number(d4),
                    format_number(d5)
                ));
            }
        }
    }
    if let Some(erosion) = &mat.erosion {
        parts.push(format!("erosion: eps_p >= {}", format_number(erosion.plastic_strain)));
    }
    if let Some(thermal) = &mat.thermal {
        let mut t = Vec::new();
        if let Some(k) = thermal.conductivity {
            t.push(format!("k = {}", format_dir_qty(display, Quantity::ThermalConductivity, k)));
        }
        if let Some(cp) = thermal.specific_heat {
            t.push(format!("cp = {}", format_qty(display, Quantity::SpecificHeat, cp)));
        }
        if let Some(alpha) = thermal.expansion {
            t.push(format!("alpha = {}", format_dir_qty(display, Quantity::ThermalExpansion, alpha)));
            t.push(format!("T_ref = {}", format_qty(display, Quantity::Temperature, thermal.reference_temperature)));
        }
        if !t.is_empty() {
            parts.push(format!("thermal: {}", t.join(", ")));
        }
    }
    if let Some(fluid) = &mat.fluid {
        match *fluid {
            Fluid::Newtonian { viscosity } => {
                parts.push(format!("fluid: Newtonian (mu = {})", format_qty(display, Quantity::DynamicViscosity, viscosity)));
            }
            Fluid::PowerLaw { consistency, index, .. } => {
                parts.push(format!("fluid: power-law (K = {}, n = {})", format_number(consistency), format_number(index)));
            }
            Fluid::CarreauYasuda { zero_shear_viscosity, index, .. } => {
                parts.push(format!(
                    "fluid: Carreau-Yasuda (eta0 = {}, n = {})",
                    format_qty(display, Quantity::DynamicViscosity, zero_shear_viscosity),
                    format_number(index)
                ));
            }
            Fluid::Cross { zero_shear_viscosity, index, .. } => {
                parts.push(format!(
                    "fluid: Cross (eta0 = {}, n = {})",
                    format_qty(display, Quantity::DynamicViscosity, zero_shear_viscosity),
                    format_number(index)
                ));
            }
            Fluid::CrossWlf { index, .. } => {
                parts.push(format!("fluid: Cross-WLF (n = {})", format_number(index)));
            }
        }
    }
    if let Some(em) = &mat.electromagnetic {
        let mut s = format!("EM: eps_r = {}, mu_r = {}", format_number(em.permittivity), format_number(em.permeability));
        if em.magnetization != [0.0, 0.0] {
            let _ = write!(s, ", M = {}", format_vec2_qty(display, Quantity::Magnetization, em.magnetization));
        }
        parts.push(s);
    }
    if let Some(pc) = &mat.phase_change {
        parts.push(format!(
            "phase change: L = {}, T_s = {}, T_l = {}",
            format_qty(display, Quantity::SpecificEnergy, pc.latent_heat),
            format_qty(display, Quantity::Temperature, pc.solidus),
            format_qty(display, Quantity::Temperature, pc.liquidus)
        ));
    }
    if mat.pvt.is_some() {
        parts.push("PVT: Tait equation".to_string());
    }
    if mat.temperature_dependent.is_some() {
        parts.push("temperature-dependent curves".to_string());
    }
    if let Some(fatigue) = &mat.fatigue {
        let end = fatigue.endurance_limit.map(|e| format!(", Se = {}", format_qty(display, Quantity::Pressure, e))).unwrap_or_default();
        parts.push(format!("fatigue S-N curve{end}"));
    }
    if parts.is_empty() { "empty".to_string() } else { parts.join("; ") }
}

pub(super) fn describe_section(name: &str, sec: &Section, display: &DisplaySystem) -> SectionEntry {
    let mut form_parts = Vec::new();
    match sec.formulation.integration {
        Integration::Full => form_parts.push("full integration"),
        Integration::Reduced => form_parts.push("reduced integration"),
    }
    if sec.formulation.incompatible_modes {
        form_parts.push("incompatible modes");
    }
    if sec.formulation.hybrid {
        form_parts.push("hybrid");
    }
    if matches!(sec.kind, SectionKind::Beam { .. }) {
        match sec.formulation.beam_theory {
            BeamTheory::Timoshenko => form_parts.push("Timoshenko"),
            BeamTheory::EulerBernoulli => form_parts.push("Euler-Bernoulli"),
        }
    }
    let details = match sec.kind {
        SectionKind::Solid {} => "3D continuum solid".to_string(),
        SectionKind::Shell { thickness, offset, points } => format!(
            "thickness = {}, offset = {}, {} through-thickness points",
            format_qty(display, Quantity::Length, thickness),
            format_number(offset),
            points
        ),
        SectionKind::Beam { profile, .. } => {
            let prof_desc = match profile {
                BeamProfile::Rectangle { width, height } => {
                    format!("rectangle {} x {}", format_qty(display, Quantity::Length, width), format_qty(display, Quantity::Length, height))
                }
                BeamProfile::Circle { radius } => format!("circle r = {}", format_qty(display, Quantity::Length, radius)),
                BeamProfile::Pipe { radius, thickness } => {
                    format!("pipe r = {}, t = {}", format_qty(display, Quantity::Length, radius), format_qty(display, Quantity::Length, thickness))
                }
                BeamProfile::I { height, width, web, flange } => format!(
                    "I-section h = {}, w = {}, tw = {}, tf = {}",
                    format_qty(display, Quantity::Length, height),
                    format_qty(display, Quantity::Length, width),
                    format_qty(display, Quantity::Length, web),
                    format_qty(display, Quantity::Length, flange)
                ),
                BeamProfile::Box { width, height, thickness } => format!(
                    "box {} x {}, t = {}",
                    format_qty(display, Quantity::Length, width),
                    format_qty(display, Quantity::Length, height),
                    format_qty(display, Quantity::Length, thickness)
                ),
                BeamProfile::General { area, .. } => format!("general A = {}", format_qty(display, Quantity::Area, area)),
            };
            format!("beam ({prof_desc})")
        }
        SectionKind::Rod { area } => format!("area = {}", format_qty(display, Quantity::Area, area)),
        SectionKind::PlaneStress { thickness } => format!("thickness = {}", format_qty(display, Quantity::Length, thickness)),
        SectionKind::PlaneStrain { thickness } => format!("thickness = {}", format_qty(display, Quantity::Length, thickness)),
        SectionKind::GeneralizedPlaneStrain { thickness } => {
            let rp = sec.reference_point.as_deref().unwrap_or("(none)");
            format!("thickness = {}, reference point = {rp}", format_qty(display, Quantity::Length, thickness))
        }
        SectionKind::Axisymmetric { twist } => {
            if twist {
                "axisymmetric with twist".to_string()
            } else {
                "axisymmetric".to_string()
            }
        }
        SectionKind::AxisymmetricShell { thickness } => format!("thickness = {}", format_qty(display, Quantity::Length, thickness)),
    };
    SectionEntry {
        name: name.to_string(),
        set: sec.set.clone(),
        material: sec.material.clone(),
        kind: sec.kind.name().to_string(),
        formulation: form_parts.join(", "),
        details,
    }
}

pub(super) fn describe_target(target: &Target) -> String {
    match target {
        Target::Set(s) => format!("set `{s}`"),
        Target::ReferencePoint(rp) => format!("reference point `{rp}`"),
    }
}

pub(super) fn describe_bc(name: &str, bc: &BoundaryCondition, amplitude: Option<&str>, display: &DisplaySystem) -> BoundaryConditionEntry {
    let (kind, details) = match bc {
        BoundaryCondition::Fixed { .. } => ("fixed", "all active DOFs = 0".to_string()),
        BoundaryCondition::Displacement { values, .. } => {
            let labels = ["u_x", "u_y", "u_z", "r_x", "r_y", "r_z"];
            let held: Vec<String> = values
                .iter()
                .enumerate()
                .filter_map(|(i, val)| {
                    val.map(|v| {
                        let q = if i < 3 { Quantity::Length } else { Quantity::Angle };
                        format!("{} = {}", labels[i], format_qty(display, q, v))
                    })
                })
                .collect();
            ("displacement", held.join(", "))
        }
        BoundaryCondition::Symmetry { plane, .. } => {
            let desc = match *plane {
                Symmetry::X => "plane normal X".to_string(),
                Symmetry::Y => "plane normal Y".to_string(),
                Symmetry::Z => "plane normal Z".to_string(),
                Symmetry::Normal(n) => format!("plane normal [{}, {}, {}]", format_number(n[0]), format_number(n[1]), format_number(n[2])),
            };
            ("symmetry", desc)
        }
        BoundaryCondition::Temperature { value, .. } => ("temperature", format!("T = {}", format_qty(display, Quantity::Temperature, *value))),
        BoundaryCondition::MagneticPotential { value, .. } => {
            ("magnetic_potential", format!("A_z = {}", format_qty(display, Quantity::MagneticVectorPotential, *value)))
        }
        BoundaryCondition::PerfectConductor { .. } => ("perfect_conductor", "E x n = 0".to_string()),
        BoundaryCondition::Conductor { conductivity, permeability, .. } => (
            "conductor",
            format!("sigma = {}, mu_r = {}", format_qty(display, Quantity::ElectricalConductivity, *conductivity), format_number(*permeability)),
        ),
        BoundaryCondition::WaveguidePort { port, .. } => ("waveguide_port", format!("port {port}")),
        BoundaryCondition::Frictionless { .. } => ("frictionless", "normal displacement = 0".to_string()),
        BoundaryCondition::Cylindrical { origin, axis, radial, axial, tangential, .. } => {
            let mut comps = Vec::new();
            if let Some(r) = radial {
                comps.push(format!("radial = {}", format_qty(display, Quantity::Length, *r)));
            }
            if let Some(a) = axial {
                comps.push(format!("axial = {}", format_qty(display, Quantity::Length, *a)));
            }
            if let Some(t) = tangential {
                comps.push(format!("tangential = {}", format_qty(display, Quantity::Length, *t)));
            }
            (
                "cylindrical",
                format!(
                    "origin = {}, axis = [{}, {}, {}], {}",
                    format_vec3_qty(display, Quantity::Length, *origin),
                    format_number(axis[0]),
                    format_number(axis[1]),
                    format_number(axis[2]),
                    comps.join(", ")
                ),
            )
        }
        BoundaryCondition::Absorbing { .. } => ("absorbing", "first-order absorbing boundary".to_string()),
        BoundaryCondition::MatchedLayer { reflection, .. } => ("matched_layer", format!("reflection = {}", format_number(*reflection))),
    };
    BoundaryConditionEntry {
        name: name.to_string(),
        kind: kind.to_string(),
        target: describe_target(bc.target()),
        amplitude: amplitude.map(str::to_string),
        details,
    }
}

pub(super) fn describe_distribution(d: Distribution) -> &'static str {
    match d {
        Distribution::Total => "total",
        Distribution::PerNode => "per node",
    }
}

pub(super) fn describe_load(name: &str, load: &Load, amplitude: Option<&str>, display: &DisplaySystem) -> LoadEntry {
    let (kind, target, details) = match load {
        Load::Force { target, vector, distribution } => (
            "force",
            describe_target(target),
            format!("F = {} ({})", format_vec3_qty(display, Quantity::Force, *vector), describe_distribution(*distribution)),
        ),
        Load::Moment { target, vector, distribution } => (
            "moment",
            describe_target(target),
            format!("M = {} ({})", format_vec3_qty(display, Quantity::Moment, *vector), describe_distribution(*distribution)),
        ),
        Load::Traction { set, vector } => {
            ("traction", format!("set `{set}`"), format!("t = {}", format_vec3_qty(display, Quantity::Pressure, *vector)))
        }
        Load::Pressure { set, magnitude } => {
            ("pressure", format!("set `{set}`"), format!("p = {}", format_qty(display, Quantity::Pressure, *magnitude)))
        }
        Load::Gravity { acceleration, set } => (
            "gravity",
            set.as_deref().map_or_else(|| "whole model".to_string(), |s| format!("set `{s}`")),
            format!("g = {}", format_vec3_qty(display, Quantity::Acceleration, *acceleration)),
        ),
        Load::BodyForce { set, vector } => {
            ("body_force", format!("set `{set}`"), format!("b = {}", format_vec3_qty(display, Quantity::ForcePerVolume, *vector)))
        }
        Load::Centrifugal { angular_velocity, point, axis, set } => (
            "centrifugal",
            set.as_deref().map_or_else(|| "whole model".to_string(), |s| format!("set `{s}`")),
            format!(
                "omega = {}, point = {}, axis = [{}, {}, {}]",
                format_qty(display, Quantity::AngularVelocity, *angular_velocity),
                format_vec3_qty(display, Quantity::Length, *point),
                format_number(axis[0]),
                format_number(axis[1]),
                format_number(axis[2])
            ),
        ),
        Load::SurfaceFlux { set, flux } => {
            ("surface_flux", format!("set `{set}`"), format!("q = {}", format_qty(display, Quantity::HeatFlux, *flux)))
        }
        Load::Convection { set, film, sink } => (
            "convection",
            format!("set `{set}`"),
            format!(
                "h = {}, T_sink = {}",
                format_qty(display, Quantity::HeatTransferCoefficient, *film),
                format_qty(display, Quantity::Temperature, *sink)
            ),
        ),
        Load::Radiation { set, emissivity, ambient } => (
            "radiation",
            format!("set `{set}`"),
            format!("emissivity = {}, T_amb = {}", format_number(*emissivity), format_qty(display, Quantity::Temperature, *ambient)),
        ),
        Load::HeatSource { set, power } => {
            ("heat_source", format!("set `{set}`"), format!("Q = {}", format_qty(display, Quantity::HeatGeneration, *power)))
        }
        Load::CurrentDensity { set, density } => {
            ("current_density", format!("set `{set}`"), format!("J_z = {}", format_qty(display, Quantity::ElectricCurrentDensity, *density)))
        }
        Load::Temperature { target, value } => {
            ("temperature", describe_target(target), format!("T = {}", format_qty(display, Quantity::Temperature, *value)))
        }
        Load::TemperatureField { target, expression, length_unit, temperature_unit } => {
            ("temperature_field", describe_target(target), format!("T(x,y,z) = {expression} ({length_unit} -> {temperature_unit})"))
        }
        Load::PipePressure { set, internal, external } => (
            "pipe_pressure",
            format!("set `{set}`"),
            format!("p_in = {}, p_out = {}", format_qty(display, Quantity::Pressure, *internal), format_qty(display, Quantity::Pressure, *external)),
        ),
        Load::HydrostaticPressure { set, density, level, gravity, .. } => {
            let mut s =
                format!("rho = {}, level = {}", format_qty(display, Quantity::Density, *density), format_qty(display, Quantity::Length, *level));
            if let Some(g) = gravity {
                let _ = write!(s, ", g = {}", format_qty(display, Quantity::Acceleration, *g));
            }
            ("hydrostatic_pressure", format!("set `{set}`"), s)
        }
        Load::BearingLoad { set, origin, axis, force } => (
            "bearing_load",
            format!("set `{set}`"),
            format!(
                "F = {}, origin = {}, axis = [{}, {}, {}]",
                format_vec3_qty(display, Quantity::Force, *force),
                format_vec3_qty(display, Quantity::Length, *origin),
                format_number(axis[0]),
                format_number(axis[1]),
                format_number(axis[2])
            ),
        ),
        Load::RemoteLoad { set, point, force, moment } => (
            "remote_load",
            format!("set `{set}`"),
            format!(
                "point = {}, F = {}, M = {}",
                format_vec3_qty(display, Quantity::Length, *point),
                format_vec3_qty(display, Quantity::Force, *force),
                format_vec3_qty(display, Quantity::Moment, *moment)
            ),
        ),
        Load::Dipole { point, moment } => (
            "dipole",
            format!("point {}", format_vec3_qty(display, Quantity::Length, *point)),
            format!("I*l = [{}, {}, {}] A*m", format_number(moment[0]), format_number(moment[1]), format_number(moment[2])),
        ),
        Load::PlaneWave { direction, field } => (
            "plane_wave",
            "model".to_string(),
            format!(
                "k = [{}, {}, {}], E0 = [{}, {}, {}] V/m",
                format_number(direction[0]),
                format_number(direction[1]),
                format_number(direction[2]),
                format_number(field[0]),
                format_number(field[1]),
                format_number(field[2])
            ),
        ),
    };
    LoadEntry { name: name.to_string(), kind: kind.to_string(), target, amplitude: amplitude.map(str::to_string), details }
}

pub(super) fn describe_direction(dir: Direction) -> String {
    match dir {
        Direction::Dof(d) => format!("DOF {d}"),
        Direction::Vector(v) => format!("[{}, {}, {}]", format_number(v[0]), format_number(v[1]), format_number(v[2])),
        Direction::Line => "line between ends".to_string(),
    }
}

pub(super) fn collect_interactions(model: &Model, display: &DisplaySystem) -> Vec<InteractionEntry> {
    let mut out = Vec::new();
    for (name, contact) in model.contacts() {
        let surf = match &contact.surfaces {
            ContactSurfaces::Pair { main, secondary } => format!("pair `{main}` <-> `{secondary}`"),
            ContactSurfaces::General { surface } => match surface {
                Some(s) => format!("general on `{s}`"),
                None => "general (all exterior faces)".to_string(),
            },
        };
        let pen = match contact.initial_penetration {
            InitialPenetration::Adjust => "adjust",
            InitialPenetration::Refuse => "refuse",
        };
        let fric = if contact.friction.is_frictionless() {
            "frictionless".to_string()
        } else {
            format!("mu_s = {}", format_number(contact.friction.static_coefficient))
        };
        out.push(InteractionEntry {
            category: "contact".to_string(),
            name: name.clone(),
            details: format!("{surf}, {fric}, initial penetration: {pen}"),
        });
    }
    for (name, tie) in model.ties() {
        let tol = tie.position_tolerance.map(|t| format!(", tol = {}", format_qty(display, Quantity::Length, t))).unwrap_or_default();
        out.push(InteractionEntry {
            category: "tie".to_string(),
            name: name.clone(),
            details: format!("`{}` -> `{}`{tol}", tie.main, tie.secondary),
        });
    }
    for (name, bond) in model.bonds() {
        let grip = match bond.grip {
            Grip::Bonded => "bonded",
            Grip::Sliding => "sliding",
        };
        let tol = bond.tolerance.map(|t| format!(", tol = {}", format_qty(display, Quantity::Length, t))).unwrap_or_default();
        out.push(InteractionEntry {
            category: "bond".to_string(),
            name: name.clone(),
            details: format!("`{}` <-> `{}` ({grip}{tol})", bond.first, bond.second),
        });
    }
    for (name, coupling) in model.couplings() {
        let kind = match coupling.kind {
            CouplingKind::Kinematic => "kinematic",
            CouplingKind::Distributing => "distributing",
        };
        let dofs: Vec<String> = coupling.dofs.list().into_iter().map(|d| d.to_string()).collect();
        out.push(InteractionEntry {
            category: "coupling".to_string(),
            name: name.clone(),
            details: format!("{kind}, RP `{}` -> set `{}` (DOFs [{}])", coupling.reference_point, coupling.set, dofs.join(", ")),
        });
    }
    for (name, spring) in model.springs() {
        let ends = match spring.second() {
            Some(sec) => format!("{} <-> {}", describe_target(spring.first()), describe_target(sec)),
            None => format!("{} <-> ground", describe_target(spring.first())),
        };
        let (category, val_str) = match spring {
            Spring::Spring { direction, stiffness, .. } => {
                let q = if direction.is_rotational() { Quantity::RotationalStiffness } else { Quantity::Stiffness };
                ("spring", format!("k = {}", format_qty(display, q, *stiffness)))
            }
            Spring::Dashpot { direction, coefficient, .. } => {
                let q = if direction.is_rotational() { Quantity::RotationalDamping } else { Quantity::Damping };
                ("dashpot", format!("c = {}", format_qty(display, q, *coefficient)))
            }
        };
        out.push(InteractionEntry {
            category: category.to_string(),
            name: name.clone(),
            details: format!("{ends}, {}, {val_str}", describe_direction(spring.direction())),
        });
    }
    for (name, conn) in model.connectors() {
        let ends = match &conn.second {
            Some(sec) => format!("{} <-> {}", describe_target(&conn.first), describe_target(sec)),
            None => format!("{} <-> ground", describe_target(&conn.first)),
        };
        out.push(InteractionEntry { category: "connector".to_string(), name: name.clone(), details: format!("{}, {ends}", conn.kind.label()) });
    }
    for (name, pm) in model.masses() {
        let mut parts = vec![describe_target(&pm.target)];
        if let Some(m) = pm.mass {
            match m {
                Mass::Isotropic(v) => parts.push(format!("m = {}", format_qty(display, Quantity::Mass, v))),
                Mass::Directional(v) => parts.push(format!("m = {}", format_vec3_qty(display, Quantity::Mass, v))),
            }
        }
        if pm.inertia.is_some() {
            parts.push("rotary inertia defined".to_string());
        }
        out.push(InteractionEntry { category: "point_mass".to_string(), name: name.clone(), details: parts.join(", ") });
    }
    for (name, cyc) in model.cyclic_symmetries() {
        out.push(InteractionEntry {
            category: "cyclic_symmetry".to_string(),
            name: name.clone(),
            details: format!("{} sectors, low `{}` -> high `{}`", cyc.sectors, cyc.low, cyc.high),
        });
    }
    out
}

pub(super) fn build_model_summary(s: &Session, display: &DisplaySystem) -> Result<ModelSummary> {
    let model = &s.model;
    let element_counts: Vec<ElementCount> =
        model.element_counts().into_iter().map(|(kind, count)| ElementCount { kind: element_kind_label(kind).to_string(), count }).collect();

    let bounding_box = if model.nodes().is_empty() {
        None
    } else {
        let mut min_si = [f64::INFINITY; 3];
        let mut max_si = [f64::NEG_INFINITY; 3];
        for node in model.nodes().values() {
            for ((lo, hi), &coord) in min_si.iter_mut().zip(&mut max_si).zip(&node.xyz) {
                if coord.is_finite() {
                    *lo = lo.min(coord);
                    *hi = hi.max(coord);
                }
            }
        }
        if min_si.iter().all(|v| v.is_finite()) && max_si.iter().all(|v| v.is_finite()) {
            let size_si = [max_si[0] - min_si[0], max_si[1] - min_si[1], max_si[2] - min_si[2]];
            Some(BoundingBox {
                min: express_vec3(display, Quantity::Length, min_si)?,
                max: express_vec3(display, Quantity::Length, max_si)?,
                size: express_vec3(display, Quantity::Length, size_si)?,
                unit: display.symbol(Quantity::Length).to_string(),
            })
        } else {
            None
        }
    };

    let materials =
        model.materials().iter().map(|(name, mat)| MaterialEntry { name: name.clone(), summary: describe_material(mat, display) }).collect();
    let sections = model.sections().iter().map(|(name, sec)| describe_section(name, sec, display)).collect();
    let boundary_conditions =
        model.boundary_conditions().iter().map(|(name, bc)| describe_bc(name, bc, model.boundary_condition_amplitude(name), display)).collect();
    let loads = model.loads().iter().map(|(name, load)| describe_load(name, load, model.load_amplitude(name), display)).collect();
    let interactions = collect_interactions(model, display);

    Ok(ModelSummary {
        nodes: model.nodes().len(),
        elements: model.elements().len(),
        element_counts,
        bounding_box,
        check: collect_diagnostics(s),
        materials,
        sections,
        boundary_conditions,
        loads,
        interactions,
    })
}
