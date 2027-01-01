//! The `results.bin` encoding as the library wrote it before format 7: a test-only writer, so the legacy reader is
//! tested against bytes it did not write. Its layout is the one [`fieldcraft_io::results::legacy`] documents.

use fieldcraft_explicit::{
    ContactSummary, ControllingElement, Energies, ErodedElement, ExplicitResult, Frame as ExplicitFrame, History as ExplicitHistory,
    MassScalingSummary,
};
use fieldcraft_io::codec::{self, CodecError};
use fieldcraft_io::results::legacy::MAGIC;
use fieldcraft_io::results::{MAX_STEPS, PART, SolvedRef, StoredRef};
use fieldcraft_io::{Error, Result};
use fieldcraft_solver::analysis::{BeamResult, ElementStress, PointResult, ShellResult, StaticResult};
use fieldcraft_solver::contact::ContactResult;
use fieldcraft_solver::driven::{DrivenPoint, DrivenResult, PatternPoint, PortMode};
use fieldcraft_solver::nonlinear;
use fieldcraft_solver::{Buckling, BucklingResult, FrequencyResult, Mode, Stats, StepResult};

/// The kind code of a result.
fn kind(solved: SolvedRef<'_>) -> u8 {
    match solved {
        SolvedRef::Implicit(StepResult::Static(_)) => 0,
        SolvedRef::Implicit(StepResult::Frequency(_) | StepResult::Buckling(_)) => 1,
        SolvedRef::Implicit(StepResult::Heat(_)) => 2,
        SolvedRef::Explicit(_) => 3,
        SolvedRef::Fluid(_) => 4,
        SolvedRef::Implicit(StepResult::Cavity(_)) => 5,
        SolvedRef::Implicit(StepResult::Harmonic(_)) => 6,
        SolvedRef::Implicit(StepResult::Magnetostatic(_)) => 7,
        SolvedRef::FluidFv(_) => 8,
        SolvedRef::Implicit(StepResult::Driven(_)) => 9,
    }
}

/// The payload of a result: the codec encoding of the solver's type, or of [`StaticRef`] for kind 0 and of
/// [`ModalRef`] for kind 1.
fn payload(solved: SolvedRef<'_>, out: &mut Vec<u8>) -> std::result::Result<(), CodecError> {
    match solved {
        SolvedRef::Implicit(StepResult::Static(r)) => codec::encode_into(&StaticRef::of(r), out),
        SolvedRef::Implicit(StepResult::Frequency(r)) => codec::encode_into(&ModalRef::frequency(r), out),
        SolvedRef::Implicit(StepResult::Buckling(r)) => codec::encode_into(&ModalRef::buckling(r), out),
        SolvedRef::Implicit(StepResult::Heat(r)) => codec::encode_into(r, out),
        SolvedRef::Explicit(r) => codec::encode_into(&ExplicitV16Ref::from(r), out),
        SolvedRef::Fluid(r) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Cavity(r)) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Harmonic(r)) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Magnetostatic(r)) => codec::encode_into(r, out),
        SolvedRef::FluidFv(r) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Driven(r)) => codec::encode_into(&DrivenV16Ref::from(r), out),
    }
}

/// Kind 0 as the encoding holds it: a static result's fields before the equivalent plastic strain at the nodes.
#[derive(serde::Serialize)]
struct StaticRef<'a> {
    step: &'a str,
    nodes: &'a [u32],
    displacement: &'a [[f64; 3]],
    rotation: &'a [[f64; 3]],
    reaction: &'a [[f64; 3]],
    reaction_moment: &'a [[f64; 3]],
    stress: &'a [[f64; 6]],
    von_mises: &'a [f64],
    elements: &'a [ElementStress],
    shells: &'a [ShellResult],
    beams: &'a [BeamResult],
    reference_points: &'a [PointResult],
    applied_total: [f64; 3],
    reaction_total: [f64; 3],
    stats: &'a Stats,
    warnings: &'a [String],
    temperature: Option<&'a Vec<f64>>,
    nonlinear: Option<HistoryRef<'a>>,
    contacts: &'a [ContactResult],
}

/// A nonlinear history as kind 0 holds it.
#[derive(serde::Serialize)]
struct HistoryRef<'a> {
    increments: &'a [nonlinear::Increment],
    frames: Vec<FrameRef<'a>>,
    iterations: usize,
    critical_points: &'a [nonlinear::CriticalPoint],
    end_state: &'a nonlinear::EndState,
}

/// A frame as kind 0 holds it: before the equivalent plastic strain.
#[derive(serde::Serialize)]
struct FrameRef<'a> {
    load_factor: f64,
    displacement: &'a [[f64; 3]],
    reaction: &'a [(usize, [f64; 3])],
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    reference_points: &'a [nonlinear::PointFrame],
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    stress: &'a [[f64; 6]],
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    contacts: &'a [ContactResult],
}

impl<'a> StaticRef<'a> {
    fn of(r: &'a StaticResult) -> Self {
        let nonlinear = r.nonlinear.as_ref().map(|h| HistoryRef {
            increments: &h.increments,
            frames: h
                .frames
                .iter()
                .map(|f| FrameRef {
                    load_factor: f.load_factor,
                    displacement: &f.displacement,
                    reaction: &f.reaction,
                    reference_points: &f.reference_points,
                    stress: &f.stress,
                    contacts: &f.contacts,
                })
                .collect(),
            iterations: h.iterations,
            critical_points: &h.critical_points,
            end_state: &h.end_state,
        });
        Self {
            step: &r.step,
            nodes: &r.nodes,
            displacement: &r.displacement,
            rotation: &r.rotation,
            reaction: &r.reaction,
            reaction_moment: &r.reaction_moment,
            stress: &r.stress,
            von_mises: &r.von_mises,
            elements: &r.elements,
            shells: &r.shells,
            beams: &r.beams,
            reference_points: &r.reference_points,
            applied_total: r.applied_total,
            reaction_total: r.reaction_total,
            stats: &r.stats,
            warnings: &r.warnings,
            temperature: r.temperature.as_ref(),
            nonlinear,
            contacts: &r.contacts,
        }
    }
}

/// Kind 1 as the encoding holds it: a frequency result's fields with an optional buckling field.
#[derive(serde::Serialize)]
struct ModalRef<'a> {
    step: &'a str,
    nodes: &'a [u32],
    reference_points: &'a [(String, u32)],
    modes: &'a [Mode],
    total_mass: f64,
    stats: &'a Stats,
    warnings: &'a [String],
    total_mass_axis: [f64; 3],
    center_of_mass: [f64; 3],
    total_inertia: [f64; 3],
    buckling: Option<&'a Buckling>,
}

impl<'a> ModalRef<'a> {
    fn frequency(r: &'a FrequencyResult) -> Self {
        Self {
            step: &r.step,
            nodes: &r.nodes,
            reference_points: &r.reference_points,
            modes: &r.modes,
            total_mass: r.total_mass,
            stats: &r.stats,
            warnings: &r.warnings,
            total_mass_axis: r.total_mass_axis,
            center_of_mass: r.center_of_mass,
            total_inertia: r.total_inertia,
            buckling: None,
        }
    }

    fn buckling(r: &'a BucklingResult) -> Self {
        Self {
            step: &r.step,
            nodes: &r.nodes,
            reference_points: &r.reference_points,
            modes: &r.modes,
            total_mass: 0.0,
            stats: &r.stats,
            warnings: &r.warnings,
            total_mass_axis: [0.0; 3],
            center_of_mass: [0.0; 3],
            total_inertia: [0.0; 3],
            buckling: Some(&r.found),
        }
    }
}

/// Kind 9 as `MCRSLT16` holds it: before lumped ports (every port has a mode, so a missing cutoff or β is written NaN)
/// and before the far fields and gains of a port-driven step.
#[derive(serde::Serialize)]
struct DrivenV16Ref<'a> {
    step: &'a str,
    ports: Vec<PortModeV16Ref<'a>>,
    points: Vec<DrivenPointV16Ref<'a>>,
    order: u8,
    stats: &'a Stats,
    warnings: &'a [String],
}

#[derive(serde::Serialize)]
struct PortModeV16Ref<'a> {
    port: u32,
    mode: &'a str,
    width: f64,
    height: f64,
    cutoff: f64,
    next_cutoff: f64,
}

#[derive(serde::Serialize)]
struct DrivenPointV16Ref<'a> {
    frequency: f64,
    s: &'a [Vec<[f64; 2]>],
    beta: Vec<[f64; 2]>,
    absorbed: &'a [Option<f64>],
    #[serde(skip_serializing_if = "Option::is_none")]
    far_field: Option<FarFieldPointV16Ref>,
}

#[derive(serde::Serialize)]
struct FarFieldPointV16Ref {
    power: f64,
    pattern: Vec<PatternPointV16Ref>,
}

#[derive(serde::Serialize)]
struct PatternPointV16Ref {
    theta: f64,
    phi: f64,
    e_theta: [f64; 2],
    e_phi: [f64; 2],
    directivity: Option<f64>,
    cross_section: Option<f64>,
}

impl<'a> From<&'a DrivenResult> for DrivenV16Ref<'a> {
    fn from(r: &'a DrivenResult) -> Self {
        let port = |p: &'a PortMode| PortModeV16Ref {
            port: p.port,
            mode: &p.mode,
            width: p.width,
            height: p.height,
            cutoff: p.cutoff.unwrap_or(f64::NAN),
            next_cutoff: p.next_cutoff.unwrap_or(f64::NAN),
        };
        let direction = |p: &PatternPoint| PatternPointV16Ref {
            theta: p.theta,
            phi: p.phi,
            e_theta: p.e_theta,
            e_phi: p.e_phi,
            directivity: p.directivity,
            cross_section: p.cross_section,
        };
        let point = |p: &'a DrivenPoint| DrivenPointV16Ref {
            frequency: p.frequency,
            s: &p.s,
            beta: p.beta.iter().map(|b| b.unwrap_or([f64::NAN; 2])).collect(),
            absorbed: &p.absorbed,
            far_field: p.far_field.as_ref().map(|f| FarFieldPointV16Ref { power: f.power, pattern: f.pattern.iter().map(direction).collect() }),
        };
        Self {
            step: &r.step,
            ports: r.ports.iter().map(port).collect(),
            points: r.points.iter().map(point).collect(),
            order: r.order,
            stats: &r.stats,
            warnings: &r.warnings,
        }
    }
}

/// Kind 3 as `MCRSLT16` holds it: before rotational and beam results were added in format 7.
#[derive(serde::Serialize)]
struct ExplicitFrameV16Ref<'a> {
    time: f64,
    displacement: &'a [[f64; 3]],
    velocity: &'a [[f64; 3]],
    stress: &'a [[f64; 6]],
    strain: &'a [[f64; 6]],
    plastic_strain: &'a [f64],
    damage: &'a [f64],
    temperature: &'a [f64],
    failed: &'a [bool],
}

#[derive(serde::Serialize)]
struct ExplicitHistoryV16Ref<'a> {
    time: &'a [f64],
    increment: &'a [f64],
    energies: &'a [Energies],
    momentum: &'a [[f64; 3]],
    constraint_force: &'a [[f64; 3]],
    contact_force: &'a [Vec<f64>],
    nodes: &'a [u32],
    displacement: &'a [Vec<[f64; 3]>],
    velocity: &'a [Vec<[f64; 3]>],
}

#[derive(serde::Serialize)]
struct ExplicitV16Ref<'a> {
    step: &'a str,
    nodes: &'a [u32],
    elements: &'a [u32],
    frames: Vec<ExplicitFrameV16Ref<'a>>,
    history: ExplicitHistoryV16Ref<'a>,
    controlling: &'a [ControllingElement],
    initial_increment: f64,
    increments: u64,
    time: f64,
    completed: bool,
    total_mass: f64,
    energy: &'a Energies,
    initial_kinetic: f64,
    eroded: &'a [ErodedElement],
    contacts: &'a [ContactSummary],
    mass_scaling: Option<&'a MassScalingSummary>,
    warnings: &'a [String],
}

impl<'a> From<&'a ExplicitResult> for ExplicitV16Ref<'a> {
    fn from(r: &'a ExplicitResult) -> Self {
        let frames = r
            .frames
            .iter()
            .map(|f: &ExplicitFrame| ExplicitFrameV16Ref {
                time: f.time,
                displacement: &f.displacement,
                velocity: &f.velocity,
                stress: &f.stress,
                strain: &f.strain,
                plastic_strain: &f.plastic_strain,
                damage: &f.damage,
                temperature: &f.temperature,
                failed: &f.failed,
            })
            .collect();
        let h: &ExplicitHistory = &r.history;
        Self {
            step: &r.step,
            nodes: &r.nodes,
            elements: &r.elements,
            frames,
            history: ExplicitHistoryV16Ref {
                time: &h.time,
                increment: &h.increment,
                energies: &h.energies,
                momentum: &h.momentum,
                constraint_force: &h.constraint_force,
                contact_force: &h.contact_force,
                nodes: &h.nodes,
                displacement: &h.displacement,
                velocity: &h.velocity,
            },
            controlling: &r.controlling,
            initial_increment: r.initial_increment,
            increments: r.increments,
            time: r.time,
            completed: r.completed,
            total_mass: r.total_mass,
            energy: &r.energy,
            initial_kinetic: r.initial_kinetic,
            eroded: &r.eroded,
            contacts: &r.contacts,
            mass_scaling: r.mass_scaling.as_ref(),
            warnings: &r.warnings,
        }
    }
}

/// The encoding of `results` (step name and result, names unique), each result checked before it is written.
pub fn encode(results: &[(&str, StoredRef<'_>)]) -> Result<Vec<u8>> {
    if results.len() > MAX_STEPS {
        return Err(Error::Limit(format!("{PART}: at most {MAX_STEPS} steps' results")));
    }
    let mut sorted: Vec<&(&str, StoredRef<'_>)> = results.iter().collect();
    sorted.sort_by(|a, b| a.0.cmp(b.0));
    if sorted.windows(2).any(|w| w.first().map(|a| a.0) == w.get(1).map(|b| b.0)) {
        return Err(Error::Invalid(format!("{PART}: a step's result is listed twice")));
    }
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&u32::try_from(sorted.len()).unwrap_or(u32::MAX).to_le_bytes());
    for (name, stored) in sorted {
        if stored.result.step() != *name {
            return Err(Error::Invalid(format!("{PART}: the result of step `{name}` is step `{}`'s", stored.result.step())));
        }
        out.extend_from_slice(&(name.len() as u64).to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&stored.definition);
        out.push(kind(stored.result));
        let at = out.len();
        out.extend_from_slice(&[0; 8]);
        payload(stored.result, &mut out).map_err(|e| Error::Invalid(format!("{PART}: step `{name}`: {e}")))?;
        let len = (out.len() - at - 8) as u64;
        if let Some(slot) = out.get_mut(at..at + 8) {
            slot.copy_from_slice(&len.to_le_bytes());
        }
    }
    Ok(out)
}

/// A results part of one step whose result of `kind` is `payload` (the bytes as they are), with the current magic.
pub fn part(name: &str, kind: u8, payload: &[u8]) -> Vec<u8> {
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&(name.len() as u64).to_le_bytes());
    out.extend_from_slice(name.as_bytes());
    out.extend_from_slice(&[0; 32]);
    out.push(kind);
    out.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    out.extend_from_slice(payload);
    out
}
