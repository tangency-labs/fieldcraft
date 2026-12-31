//! The legacy `results.bin` decoder: formats 3 to 6 keep their solved results in this part, in the results
//! encoding current at format 7 (MCRSLT16; MCRSLT14 and MCRSLT15 read as they are).
//! `crates/engine/tests/results/MCRSLT16/` holds the files that must keep reading; a change to a solver type that breaks them adds a frozen mirror
//! type here. Nothing writes this encoding any more.
//!
//! Little-endian:
//!
//! ```text
//! "MCRSLT16"                     magic, 8 bytes (the results encoding's version is 16)
//! u32 steps
//! steps × { u64 length, step name (UTF-8),
//!           32 bytes: SHA-256 of the definition it was solved from ([`super::definition_hash`]),
//!           u8 kind (0 static, 1 frequency or buckling, 2 heat transfer, 3 explicit dynamic,
//!                    4 fluid, 5 cavity, 6 harmonic, 7 magnetostatic, 8 finite-volume fluid,
//!                    9 driven electromagnetic),
//!           u64 length, the result in the [`crate::codec`] encoding }   names ascending
//! ```
//!
//! **Version 16** adds kind 9, a driven electromagnetic step's port modes and, per frequency, its
//! S-matrix, propagation constants, absorbed shares and far field. Kinds 0 to 8 are encoded as in
//! version 15, so parts of versions 14 and 15 ([`READ_AS_IS`]) are read as they are; a version 15
//! reader opens a version 16 file without its results, as it does any other encoding.
//! Version 15 added kind 8, a finite-volume fluid step's frames, force and probe histories,
//! reference, statistics, monitors and stop reason.
//! Version 14 added a nonlinear static step's end state (the state a continuing step starts
//! from) to its history, which changed the bytes of kind 0 with nonlinear increments. Version 13
//! added the 6-DOF modal fields to kind 1, version 12 the pyramid13 element kind, version 11 kind 7
//! (a magnetostatic step's nodal potential and field), version 10 kind 6 (a harmonic step's
//! frames). Version 13 and before open without their results.
//!
//! **Kind 1** holds the modes of a frequency step or of a buckling step, in the layout this
//! encoding always gave a frequency result ([`Modal`]): its last field is `None` for a frequency
//! step and what the eigenproblem found for a buckling step. Reading splits kind 1 by that last field.
//!
//! Reading treats the part as hostile, as `mesh.bin`: the number of steps is capped, every length
//! is checked against the bytes present before anything is read for it, nothing may be left
//! over, and every result is checked before it is used by the checks this encoding's reader always ran
//! (`check_ref`, frozen here so a file that opened keeps opening; not
//! [`crate::rstore::kinds::check_solved`], which adds to them).

use std::collections::BTreeMap;

use fieldcraft_explicit::{
    ContactSummary, ControllingElement, Energies, ErodedElement, ExplicitResult, Frame as ExplicitFrame, History as ExplicitHistory,
    MassScalingSummary,
};
use fieldcraft_solver::analysis::{BeamResult, ElementStress, PointResult, ShellResult, StaticResult};
use fieldcraft_solver::contact::{Committed, ContactResult, Status};
use fieldcraft_solver::nonlinear;
use fieldcraft_solver::{Buckling, BucklingResult, FrequencyResult, Mode, Stats, StepResult};

use super::{MAX_BYTES, MAX_CELLS, MAX_STEPS, PART, Solved, SolvedRef, Stored};
use crate::{Error, Result, codec, invalid};
use fieldcraft_lbm::FluidResult;

/// The magic bytes the part starts with (the `16` is the results encoding's version).
pub const MAGIC: &[u8; 8] = b"MCRSLT16";

/// The earlier encodings, whose bytes for every kind they have are this one's: read as it is.
pub const READ_AS_IS: &[&[u8; 8]] = &[b"MCRSLT14", b"MCRSLT15"];

/// The kind code of a finite-volume fluid result.
const FLUID_FV_KIND: u8 = 8;

/// The kind code of a driven electromagnetic result.
const DRIVEN_KIND: u8 = 9;

/// The version number in a results magic (`MCRSLTnn`), when it has one.
fn version(magic: &[u8]) -> Option<u32> {
    magic.strip_prefix(b"MCRSLT").and_then(|v| std::str::from_utf8(v).ok()).and_then(|v| v.parse().ok())
}

/// Whether results of encoding `magic` (as [`Decoded::OtherVersion`] gives it) were written by
/// a later version than this one, which cannot read them.
pub fn is_newer(magic: &str) -> bool {
    version(magic.as_bytes()).zip(version(MAGIC)).is_some_and(|(theirs, ours)| theirs > ours)
}

/// What a results part gave.
#[derive(Debug, Clone, PartialEq)]
pub enum Decoded {
    /// Every step's result, by name.
    Results(Vec<Stored>),
    /// The results were written in another results encoding (its magic, printable): the file
    /// opens without them.
    OtherVersion(String),
}

/// Kind 1 as the file holds it: a frequency step's result with its 6-DOF inertia fields and an
/// optional `buckling` field (`None` for a frequency step, `Some` for a buckling step).
#[derive(serde::Deserialize)]
struct Modal {
    step: String,
    nodes: Vec<u32>,
    reference_points: Vec<(String, u32)>,
    modes: Vec<Mode>,
    total_mass: f64,
    stats: Stats,
    warnings: Vec<String>,
    total_mass_axis: [f64; 3],
    center_of_mass: [f64; 3],
    total_inertia: [f64; 3],
    buckling: Option<Buckling>,
}

impl Modal {
    /// The frequency result, or the buckling result when the file says it is one.
    fn into_result(self) -> StepResult {
        let Modal { step, nodes, reference_points, modes, total_mass, stats, warnings, total_mass_axis, center_of_mass, total_inertia, buckling } =
            self;
        match buckling {
            None => StepResult::Frequency(FrequencyResult {
                step,
                nodes,
                reference_points,
                modes,
                total_mass,
                stats,
                warnings,
                total_mass_axis,
                center_of_mass,
                total_inertia,
            }),
            Some(found) => StepResult::Buckling(BucklingResult { step, nodes, reference_points, modes, stats, warnings, found }),
        }
    }
}

/// Kind 0 as the file holds it: [`StaticResult`] and its nonlinear frames before they kept the
/// equivalent plastic strain (#1305), field for field.
#[derive(serde::Deserialize)]
struct Static {
    step: String,
    nodes: Vec<u32>,
    displacement: Vec<[f64; 3]>,
    rotation: Vec<[f64; 3]>,
    reaction: Vec<[f64; 3]>,
    reaction_moment: Vec<[f64; 3]>,
    stress: Vec<[f64; 6]>,
    von_mises: Vec<f64>,
    elements: Vec<ElementStress>,
    shells: Vec<ShellResult>,
    beams: Vec<BeamResult>,
    reference_points: Vec<PointResult>,
    applied_total: [f64; 3],
    reaction_total: [f64; 3],
    stats: Stats,
    warnings: Vec<String>,
    temperature: Option<Vec<f64>>,
    nonlinear: Option<History>,
    contacts: Vec<Contact>,
}

/// [`ContactResult`] as kind 0 holds it: before the closed area and the interference (#1780).
#[derive(serde::Deserialize)]
#[cfg_attr(test, derive(serde::Serialize))]
struct Contact {
    name: String,
    nodes: Vec<u32>,
    pressure: Vec<f64>,
    multiplier: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    shear: Vec<[f64; 3]>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    slip: Vec<[f64; 3]>,
    gap: Vec<Option<f64>>,
    status: Vec<Status>,
    force: [f64; 3],
    normal_force: f64,
    penetration: f64,
    augmentations: usize,
}

impl From<Contact> for ContactResult {
    fn from(c: Contact) -> ContactResult {
        let Contact { name, nodes, pressure, multiplier, shear, slip, gap, status, force, normal_force, penetration, augmentations } = c;
        ContactResult {
            name,
            nodes,
            pressure,
            multiplier,
            shear,
            slip,
            gap,
            status,
            force,
            normal_force,
            closed_area: None,
            interference: None,
            penetration,
            augmentations,
        }
    }
}

/// [`nonlinear::EndState`] as kind 0 holds it.
#[derive(serde::Deserialize)]
struct EndState {
    u: Vec<f64>,
    committed: Vec<Vec<f64>>,
    contact: Vec<ContactState>,
    external: Vec<f64>,
    dead_external: Vec<f64>,
    internal: Vec<f64>,
    follower_mags: BTreeMap<String, f64>,
    temperatures: Option<(Vec<f64>, Vec<f64>)>,
}

/// [`Committed`] as kind 0 holds it: before the interference applied (#1780).
#[derive(serde::Deserialize)]
#[cfg_attr(test, derive(serde::Serialize))]
struct ContactState {
    multipliers: Vec<f64>,
    traction: Vec<[f64; 3]>,
    slipping: Vec<bool>,
}

impl From<ContactState> for Committed {
    fn from(ContactState { multipliers, traction, slipping }: ContactState) -> Committed {
        Committed { multipliers, traction, slipping, applied: 0.0 }
    }
}

impl From<EndState> for nonlinear::EndState {
    fn from(e: EndState) -> nonlinear::EndState {
        let EndState { u, committed, contact, external, dead_external, internal, follower_mags, temperatures } = e;
        let contact = contact.into_iter().map(Committed::from).collect();
        nonlinear::EndState { u, committed, contact, external, dead_external, internal, follower_mags, temperatures }
    }
}

/// [`nonlinear::History`] as kind 0 holds it.
#[derive(serde::Deserialize)]
struct History {
    increments: Vec<nonlinear::Increment>,
    frames: Vec<Frame>,
    iterations: usize,
    critical_points: Vec<nonlinear::CriticalPoint>,
    end_state: EndState,
}

/// [`nonlinear::Frame`] as kind 0 holds it.
#[derive(serde::Deserialize)]
struct Frame {
    load_factor: f64,
    displacement: Vec<[f64; 3]>,
    reaction: Vec<(usize, [f64; 3])>,
    #[serde(default)]
    reference_points: Vec<nonlinear::PointFrame>,
    #[serde(default)]
    stress: Vec<[f64; 6]>,
    #[serde(default)]
    contacts: Vec<Contact>,
}

impl Static {
    /// The static result, without plastic strains at the nodes or in the frames.
    fn into_result(self) -> StaticResult {
        let Static {
            step,
            nodes,
            displacement,
            rotation,
            reaction,
            reaction_moment,
            stress,
            von_mises,
            elements,
            shells,
            beams,
            reference_points,
            applied_total,
            reaction_total,
            stats,
            warnings,
            temperature,
            nonlinear,
            contacts,
        } = self;
        let nonlinear = nonlinear.map(|h| nonlinear::History {
            increments: h.increments,
            frames: h
                .frames
                .into_iter()
                .map(|f| nonlinear::Frame {
                    load_factor: f.load_factor,
                    displacement: f.displacement,
                    reaction: f.reaction,
                    reference_points: f.reference_points,
                    stress: f.stress,
                    contacts: f.contacts.into_iter().map(ContactResult::from).collect(),
                    plastic_strain: Vec::new(),
                    element_plastic_strain: Vec::new(),
                })
                .collect(),
            iterations: h.iterations,
            critical_points: h.critical_points,
            end_state: h.end_state.into(),
        });
        StaticResult {
            step,
            nodes,
            displacement,
            rotation,
            reaction,
            reaction_moment,
            stress,
            von_mises,
            elements,
            shells,
            beams,
            reference_points,
            applied_total,
            reaction_total,
            stats,
            warnings,
            table_ranges: Vec::new(),
            temperature,
            nonlinear,
            contacts: contacts.into_iter().map(ContactResult::from).collect(),
            plastic_strain: Vec::new(),
        }
    }
}

/// Kind 3 as `MCRSLT14`..`MCRSLT16` hold it: an explicit frame before rotational and beam results.
#[derive(serde::Deserialize)]
struct ExplicitFrameV16 {
    time: f64,
    displacement: Vec<[f64; 3]>,
    velocity: Vec<[f64; 3]>,
    stress: Vec<[f64; 6]>,
    strain: Vec<[f64; 6]>,
    plastic_strain: Vec<f64>,
    damage: Vec<f64>,
    temperature: Vec<f64>,
    failed: Vec<bool>,
}

/// Kind 3 as `MCRSLT14`..`MCRSLT16` hold it: an explicit history before rotational fields.
#[derive(serde::Deserialize)]
struct ExplicitHistoryV16 {
    time: Vec<f64>,
    increment: Vec<f64>,
    energies: Vec<Energies>,
    momentum: Vec<[f64; 3]>,
    constraint_force: Vec<[f64; 3]>,
    contact_force: Vec<Vec<f64>>,
    nodes: Vec<u32>,
    displacement: Vec<Vec<[f64; 3]>>,
    velocity: Vec<Vec<[f64; 3]>>,
}

/// Kind 3 as `MCRSLT14`..`MCRSLT16` hold it: frozen so those legacy `results.bin` fixtures keep opening.
#[derive(serde::Deserialize)]
struct ExplicitV16 {
    step: String,
    nodes: Vec<u32>,
    elements: Vec<u32>,
    frames: Vec<ExplicitFrameV16>,
    history: ExplicitHistoryV16,
    controlling: Vec<ControllingElement>,
    initial_increment: f64,
    increments: u64,
    time: f64,
    completed: bool,
    total_mass: f64,
    energy: Energies,
    initial_kinetic: f64,
    eroded: Vec<ErodedElement>,
    contacts: Vec<ContactSummary>,
    mass_scaling: Option<MassScalingSummary>,
    warnings: Vec<String>,
}

/// A port of a driven result as encoding 16 holds it: every port has a mode.
#[derive(serde::Deserialize)]
struct PortModeV16 {
    port: u32,
    mode: String,
    width: f64,
    height: f64,
    cutoff: f64,
    next_cutoff: f64,
}

/// One frequency of a driven result as encoding 16 holds it.
#[derive(serde::Deserialize)]
struct DrivenPointV16 {
    frequency: f64,
    s: Vec<Vec<[f64; 2]>>,
    beta: Vec<[f64; 2]>,
    absorbed: Vec<Option<f64>>,
    #[serde(default)]
    far_field: Option<fieldcraft_solver::FarFieldPoint>,
}

/// A driven result as encoding 16 holds it.
#[derive(serde::Deserialize)]
struct DrivenV16 {
    step: String,
    ports: Vec<PortModeV16>,
    points: Vec<DrivenPointV16>,
    order: u8,
    stats: fieldcraft_solver::analysis::Stats,
    warnings: Vec<String>,
}

impl DrivenV16 {
    fn into_result(self) -> fieldcraft_solver::DrivenResult {
        let port = |p: PortModeV16| fieldcraft_solver::PortMode {
            port: p.port,
            mode: p.mode,
            width: p.width,
            height: p.height,
            cutoff: Some(p.cutoff),
            next_cutoff: Some(p.next_cutoff),
            resistance: None,
        };
        let point = |p: DrivenPointV16| fieldcraft_solver::DrivenPoint {
            frequency: p.frequency,
            s: p.s,
            beta: p.beta.into_iter().map(Some).collect(),
            absorbed: p.absorbed,
            far_field: p.far_field,
        };
        fieldcraft_solver::DrivenResult {
            step: self.step,
            ports: self.ports.into_iter().map(port).collect(),
            points: self.points.into_iter().map(point).collect(),
            order: self.order,
            stats: self.stats,
            warnings: self.warnings,
        }
    }
}

impl ExplicitV16 {
    fn into_result(self) -> ExplicitResult {
        ExplicitResult {
            step: self.step,
            nodes: self.nodes,
            elements: self.elements,
            frames: self
                .frames
                .into_iter()
                .map(|f| ExplicitFrame {
                    time: f.time,
                    displacement: f.displacement,
                    velocity: f.velocity,
                    stress: f.stress,
                    strain: f.strain,
                    plastic_strain: f.plastic_strain,
                    damage: f.damage,
                    temperature: f.temperature,
                    failed: f.failed,
                    rotation: Vec::new(),
                    angular_velocity: Vec::new(),
                    beams: Vec::new(),
                    shells: Vec::new(),
                })
                .collect(),
            history: ExplicitHistory {
                time: self.history.time,
                increment: self.history.increment,
                energies: self.history.energies,
                momentum: self.history.momentum,
                constraint_force: self.history.constraint_force,
                contact_force: self.history.contact_force,
                nodes: self.history.nodes,
                displacement: self.history.displacement,
                velocity: self.history.velocity,
                constraint_moment: Vec::new(),
                rotation: Vec::new(),
                angular_velocity: Vec::new(),
            },
            controlling: self.controlling,
            initial_increment: self.initial_increment,
            increments: self.increments,
            time: self.time,
            completed: self.completed,
            total_mass: self.total_mass,
            energy: self.energy,
            initial_kinetic: self.initial_kinetic,
            eroded: self.eroded,
            contacts: self.contacts,
            mass_scaling: self.mass_scaling,
            warnings: self.warnings,
        }
    }
}

/// Reads the part's fields in order, each length checked against the bytes left.
struct Reader<'a> {
    bytes: &'a [u8],
}

impl<'a> Reader<'a> {
    fn take(&mut self, n: u64, what: &str) -> Result<&'a [u8]> {
        let n = usize::try_from(n)
            .ok()
            .filter(|n| *n <= self.bytes.len())
            .ok_or_else(|| Error::Invalid(format!("{PART} is damaged: {what} of {n} bytes where {} are left", self.bytes.len())))?;
        let (head, rest) = self.bytes.split_at(n);
        self.bytes = rest;
        Ok(head)
    }

    fn array<const N: usize>(&mut self, what: &str) -> Result<[u8; N]> {
        let mut a = [0u8; N];
        a.copy_from_slice(self.take(N as u64, what)?);
        Ok(a)
    }
}

/// The results part `bytes` read and checked.
pub fn decode(bytes: &[u8]) -> Result<Decoded> {
    if bytes.len() as u64 > MAX_BYTES {
        return Err(Error::Limit(format!("{PART} is {} MB (at most {} MB)", bytes.len() >> 20, MAX_BYTES >> 20)));
    }
    let mut r = Reader { bytes };
    let magic: [u8; 8] = r.array("the magic")?;
    if &magic != MAGIC && !READ_AS_IS.contains(&&magic) {
        if magic.starts_with(b"MCRSLT") {
            return Ok(Decoded::OtherVersion(magic.iter().map(|b| if b.is_ascii_graphic() { *b as char } else { '?' }).collect()));
        }
        return invalid(format!("{PART} is not a results part (no {} magic)", String::from_utf8_lossy(MAGIC)));
    }
    let count = u32::from_le_bytes(r.array("the step count")?) as usize;
    if count > MAX_STEPS {
        return Err(Error::Limit(format!("{PART} holds {count} steps' results (at most {MAX_STEPS})")));
    }
    let mut out: Vec<Stored> = Vec::new();
    let mut last: Option<&str> = None;
    for _ in 0..count {
        let len = u64::from_le_bytes(r.array("a step name's length")?);
        let name = std::str::from_utf8(r.take(len, "a step name")?).map_err(|_| Error::Invalid(format!("{PART}: a step name is not UTF-8")))?;
        fieldcraft_model::check_name("step", name).map_err(|e| Error::Invalid(format!("{PART}: {e}")))?;
        if last.is_some_and(|l| l >= name) {
            return invalid(format!("{PART}: steps must be in name order, each once (`{name}`)"));
        }
        last = Some(name);
        let definition: [u8; 32] = r.array("a definition hash")?;
        let [kind] = r.array::<1>("a result kind")?;
        let len = u64::from_le_bytes(r.array("a result's length")?);
        let payload = r.take(len, "a result")?;
        let damaged = |e: codec::CodecError| Error::Invalid(format!("{PART}: the result of step `{name}` is damaged: {e}"));
        let result = match kind {
            0 => Solved::Implicit(StepResult::Static(codec::decode::<Static>(payload).map_err(damaged)?.into_result())),
            1 => Solved::Implicit(codec::decode::<Modal>(payload).map_err(damaged)?.into_result()),
            2 => Solved::Implicit(StepResult::Heat(codec::decode(payload).map_err(damaged)?)),
            3 => Solved::Explicit(codec::decode::<ExplicitV16>(payload).map_err(damaged)?.into_result()),
            4 => Solved::Fluid(Box::new(codec::decode(payload).map_err(damaged)?)),
            5 => Solved::Implicit(StepResult::Cavity(codec::decode(payload).map_err(damaged)?)),
            6 => Solved::Implicit(StepResult::Harmonic(codec::decode(payload).map_err(damaged)?)),
            7 => Solved::Implicit(StepResult::Magnetostatic(codec::decode(payload).map_err(damaged)?)),
            FLUID_FV_KIND => Solved::FluidFv(Box::new(codec::decode(payload).map_err(damaged)?)),
            DRIVEN_KIND => Solved::Implicit(StepResult::Driven(codec::decode::<DrivenV16>(payload).map_err(damaged)?.into_result())),
            k => {
                return invalid(format!(
                    "{PART}: step `{name}` has a result of unknown kind {k} (a newer encoding than this version reads, or a damaged file)"
                ));
            }
        };
        if result.step() != name {
            return invalid(format!(
                "{PART}: the result listed for step `{name}` is step `{}`'s",
                result.step().chars().take(80).collect::<String>()
            ));
        }
        check_ref(result.as_ref()).map_err(|e| Error::Invalid(format!("{PART}: the result of step `{name}`: {e}")))?;
        out.push(Stored { definition, result });
    }
    if !r.bytes.is_empty() {
        return invalid(format!("{PART} has {} trailing bytes", r.bytes.len()));
    }
    Ok(Decoded::Results(out))
}

// The checks the MCRSLT16 decoder ran on every result: a file it read keeps opening (format 7's own checks, which a
// head held in JSON adds to, are not applied to results.bin).

/// A driven result checked for what its readers index: per frequency (positive, ascending) an
/// S-matrix of ports × ports, a β and an absorbed share per port, and far fields that all hold
/// the same directions, each finite.
fn check_driven(d: &fieldcraft_solver::DrivenResult) -> std::result::Result<(), String> {
    let n = d.ports.len();
    if !ascending(&d.ports.iter().map(|m| m.port).collect::<Vec<_>>()) {
        return Err("its ports do not ascend".into());
    }
    if d.ports.iter().any(|m| ![Some(m.width), Some(m.height), m.cutoff, m.next_cutoff].iter().flatten().all(|x| x.is_finite())) {
        return Err("a port's sides or cutoffs are not finite numbers".into());
    }
    let mut last = 0.0;
    let mut directions = None;
    for p in &d.points {
        if !(p.frequency.is_finite() && p.frequency > last) {
            return Err(format!("a frequency {} is not positive and above the one before", p.frequency));
        }
        last = p.frequency;
        if p.s.iter().any(|row| row.len() != n) {
            return Err(format!("an S-matrix row is not {n} long"));
        }
        lengths(n, &[("an S-matrix", p.s.len(), false), ("a β", p.beta.len(), false), ("an absorbed share", p.absorbed.len(), false)])?;
        let bad = |x: &f64| !x.is_finite();
        if p.s.iter().flatten().chain(p.beta.iter().flatten()).flatten().any(bad) || p.absorbed.iter().flatten().any(bad) {
            return Err(format!("an S-matrix, β or absorbed share at {} Hz is not a finite number", p.frequency));
        }
        if let Some(f) = &p.far_field {
            let any_bad = |d: &fieldcraft_solver::PatternPoint| {
                [d.theta, d.phi].into_iter().chain(d.e_theta).chain(d.e_phi).chain(d.directivity).chain(d.cross_section).any(|x| bad(&x))
            };
            if bad(&f.power) || f.pattern.iter().any(any_bad) {
                return Err("a far field's direction, field, power or directivity is not a finite number".into());
            }
            match directions {
                Some(k) if k != f.pattern.len() => return Err(format!("a far field has {} directions for {k}", f.pattern.len())),
                _ => directions = Some(f.pattern.len()),
            }
        }
    }
    Ok(())
}

/// Whether labels strictly ascend (results look them up by binary search).
fn ascending(labels: &[u32]) -> bool {
    labels.windows(2).all(|w| matches!(w, [a, b] if a < b))
}

/// `Err(what)` unless every array `lens` names is `n` long (or, for those marked optional,
/// empty).
fn lengths(n: usize, lens: &[(&str, usize, bool)]) -> std::result::Result<(), String> {
    match lens.iter().find(|(_, len, optional)| *len != n && !(*optional && *len == 0)) {
        Some((what, len, _)) => Err(format!("{what} has {len} values for {n}")),
        None => Ok(()),
    }
}

fn check_ref(r: SolvedRef<'_>) -> std::result::Result<(), String> {
    use fieldcraft_solver::StepResult as S;
    match r {
        SolvedRef::Implicit(S::Static(s)) => {
            if !ascending(&s.nodes) {
                return Err("its nodes do not ascend".into());
            }
            let n = s.nodes.len();
            lengths(
                n,
                &[
                    ("the displacement", s.displacement.len(), false),
                    ("the rotation", s.rotation.len(), true),
                    ("the reaction", s.reaction.len(), true),
                    ("the reaction moment", s.reaction_moment.len(), true),
                    ("the stress", s.stress.len(), true),
                    ("the von Mises stress", s.von_mises.len(), true),
                    ("the temperature", s.temperature.as_ref().map_or(0, Vec::len), true),
                ],
            )?;
            if let Some(h) = &s.nonlinear {
                let points = s.reference_points.len();
                for f in &h.frames {
                    lengths(n, &[("a frame's displacement", f.displacement.len(), false), ("a frame's stress", f.stress.len(), true)])?;
                    lengths(points, &[("a frame's reference points", f.reference_points.len(), false)])?;
                    if !f.reaction.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0)) || f.reaction.iter().any(|(i, _)| *i >= n) {
                        return Err("a frame's reactions are not at ascending nodes of the result".into());
                    }
                }
                let es = &h.end_state;
                lengths(
                    s.stats.dofs,
                    &[
                        ("the end state's displacement", es.u.len(), false),
                        ("the end state's external forces", es.external.len(), false),
                        ("the end state's dead external forces", es.dead_external.len(), false),
                        ("the end state's internal forces", es.internal.len(), false),
                    ],
                )?;
                lengths(s.elements.len(), &[("the end state's element histories", es.committed.len(), false)])?;
                lengths(s.contacts.len(), &[("the end state's contact states", es.contact.len(), false)])?;
                for (cc, cr) in es.contact.iter().zip(&s.contacts) {
                    lengths(
                        cr.nodes.len(),
                        &[
                            ("an end-state contact's multipliers", cc.multipliers.len(), false),
                            ("an end-state contact's tractions", cc.traction.len(), true),
                            ("an end-state contact's slip states", cc.slipping.len(), true),
                        ],
                    )?;
                }
                if let Some((weights, offsets)) = &es.temperatures {
                    lengths(
                        n,
                        &[
                            ("the end state's temperature weights", weights.len(), false),
                            ("the end state's temperature offsets", offsets.len(), false),
                        ],
                    )?;
                }
            }
            let frame_contacts = s.nonlinear.iter().flat_map(|h| &h.frames).flat_map(|f| &f.contacts);
            for c in s.contacts.iter().chain(frame_contacts) {
                if !ascending(&c.nodes) {
                    return Err(format!("contact `{}`'s nodes do not ascend", c.name));
                }
                let m = c.nodes.len();
                lengths(
                    m,
                    &[
                        ("a contact's pressure", c.pressure.len(), false),
                        ("a contact's gap", c.gap.len(), false),
                        ("a contact's status", c.status.len(), false),
                        ("a contact's multipliers", c.multiplier.len(), true),
                        ("a contact's shear", c.shear.len(), true),
                        ("a contact's slip", c.slip.len(), true),
                    ],
                )?;
            }
            Ok(())
        }
        SolvedRef::Implicit(S::Frequency(f)) => check_modes(&f.nodes, &f.modes),
        SolvedRef::Implicit(S::Buckling(b)) => check_modes(&b.nodes, &b.modes),
        SolvedRef::Implicit(S::Cavity(c)) => {
            if !ascending(&c.nodes) {
                return Err("its nodes do not ascend".into());
            }
            for m in &c.modes {
                lengths(c.nodes.len(), &[("a mode's field", m.field.len(), false)])?;
            }
            Ok(())
        }
        SolvedRef::Implicit(S::Harmonic(h)) => {
            if !ascending(&h.nodes) {
                return Err("its nodes do not ascend".into());
            }
            let (n, points) = (h.nodes.len(), h.reference_points.len());
            for f in &h.frames {
                if !(f.frequency.is_finite() && f.frequency > 0.0) {
                    return Err(format!("a frame's frequency {} is not a positive number", f.frequency));
                }
                lengths(
                    n,
                    &[
                        ("a frame's displacement", f.displacement.len(), false),
                        ("a frame's imaginary displacement", f.displacement_imag.len(), false),
                        ("a frame's rotation", f.rotation.len(), true),
                        ("a frame's imaginary rotation", f.rotation_imag.len(), true),
                    ],
                )?;
                if f.rotation.len() != f.rotation_imag.len() {
                    return Err("a frame's real and imaginary rotations differ in length".into());
                }
                lengths(
                    points,
                    &[
                        ("a frame's point motion", f.point_motion.len(), false),
                        ("a frame's imaginary point motion", f.point_motion_imag.len(), false),
                    ],
                )?;
            }
            Ok(())
        }
        SolvedRef::Implicit(S::Heat(h)) => {
            if !ascending(&h.nodes) {
                return Err("its nodes do not ascend".into());
            }
            if h.times.len() != h.frames.len() {
                return Err(format!("{} frame times for {} frames", h.times.len(), h.frames.len()));
            }
            for f in &h.frames {
                lengths(h.nodes.len(), &[("a temperature frame", f.len(), false)])?;
            }
            lengths(h.nodes.len(), &[("the heat flux", h.flux.len(), true), ("the reaction", h.reaction.len(), true)])
        }
        SolvedRef::Implicit(S::Driven(d)) => check_driven(d),
        SolvedRef::Implicit(S::Magnetostatic(m)) => {
            if !ascending(&m.nodes) {
                return Err("its nodes do not ascend".into());
            }
            lengths(m.nodes.len(), &[("the magnetic potential", m.potential.len(), false), ("the magnetic field", m.b.len(), false)])
        }
        SolvedRef::Explicit(e) => {
            if !ascending(&e.nodes) || !ascending(&e.elements) {
                return Err("its node or element labels do not ascend".into());
            }
            for f in &e.frames {
                lengths(e.nodes.len(), &[("a frame's displacement", f.displacement.len(), true), ("a frame's velocity", f.velocity.len(), true)])?;
                lengths(
                    e.elements.len(),
                    &[
                        ("a frame's stress", f.stress.len(), true),
                        ("a frame's strain", f.strain.len(), true),
                        ("a frame's plastic strain", f.plastic_strain.len(), true),
                        ("a frame's damage", f.damage.len(), true),
                        ("a frame's temperature", f.temperature.len(), true),
                        ("a frame's erosion", f.failed.len(), true),
                    ],
                )?;
            }
            Ok(())
        }
        SolvedRef::Fluid(f) => check_fluid(f),
        SolvedRef::FluidFv(r) => r.check().map_err(|e| e.to_string()),
    }
}

/// The nodes of a frequency or buckling result ascend and every mode has a shape per node.
fn check_modes(nodes: &[u32], modes: &[Mode]) -> std::result::Result<(), String> {
    if !ascending(nodes) {
        return Err("its nodes do not ascend".into());
    }
    for m in modes {
        lengths(nodes.len(), &[("a mode's shape", m.shape.len(), false), ("a mode's rotation", m.rotation.len(), true)])?;
    }
    Ok(())
}

fn check_fluid(f: &FluidResult) -> std::result::Result<(), String> {
    if f.port_properties
        .is_some_and(|p| !(p.density > 0.0 && p.density.is_finite()) || p.specific_heat.is_some_and(|cp| !(cp > 0.0 && cp.is_finite())))
    {
        return Err("its port properties need a finite positive density and specific heat".into());
    }
    let g = &f.grid;
    if !(g.spacing.is_finite() && g.spacing > 0.0) || g.origin.iter().any(|x| !x.is_finite()) {
        return Err("its grid has no finite origin and positive spacing".into());
    }
    let cells = g.cells.iter().try_fold(1usize, |n, c| n.checked_mul(*c).filter(|_| *c > 0)).filter(|n| *n <= MAX_CELLS);
    let Some(n) = cells else { return Err(format!("its grid of {:?} cells is not 1 to {MAX_CELLS} cells", g.cells)) };
    lengths(n, &[("the solid cells", f.solid.len(), false)])?;
    for frame in &f.frames {
        lengths(
            n,
            &[
                ("a frame's velocity", frame.velocity.len(), false),
                ("a frame's pressure", frame.pressure.len(), false),
                ("a frame's temperature", frame.temperature.len(), true),
                ("a frame's fill level", frame.fill.len(), true),
                ("a frame's density", frame.density.len(), true),
            ],
        )?;
        if frame.density.iter().zip(&f.solid).any(|(rho, solid)| !solid && !(rho.is_finite() && *rho > 0.0)) {
            return Err("a frame's density is not positive in a fluid cell".into());
        }
    }
    let samples = f.history_times.len();
    let histories = f.forces.iter().map(|h| ("a force history", h.force.len())).chain(f.heat.iter().map(|h| ("a heat history", h.power.len())));
    for (what, len) in histories {
        lengths(samples, &[(what, len, false)])?;
    }
    for solid in &f.solids {
        lengths(samples, &[("a solid's radiation history", solid.radiated.len(), true)])?;
    }
    for z in &f.zones {
        lengths(
            samples,
            &[("a zone's flow", z.flow.len(), false), ("a zone's pressure", z.pressure.len(), false), ("a fan's rise", z.fan_rise.len(), true)],
        )?;
    }
    if let Some(s) = &f.surface {
        lengths(
            samples,
            &[
                ("the liquid's lower extent", s.min.len(), false),
                ("the liquid's upper extent", s.max.len(), false),
                ("the liquid's volume", s.volume.len(), false),
            ],
        )?;
    }
    if f.solids.iter().any(|s| s.cells.iter().any(|c| *c as usize >= n)) {
        return Err("a conducting solid has a cell outside the grid".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A contact's result and carried state in the old encoding open with everything the file
    /// holds, without the values it does not (#1780).
    #[test]
    fn contacts_from_before_interference_fits_open() {
        let old = Contact {
            name: "slide".into(),
            nodes: vec![1, 5],
            pressure: vec![10.0, 0.0],
            multiplier: vec![9.0, 0.0],
            shear: Vec::new(),
            slip: vec![[0.0; 3], [0.1, 0.2, 0.3]],
            gap: vec![None, Some(-1e-6)],
            status: vec![Status::Closed, Status::Open],
            force: [0.0, 0.0, 10.0],
            normal_force: 10.0,
            penetration: 1e-6,
            augmentations: 2,
        };
        let c: ContactResult = codec::decode::<Contact>(&codec::encode(&old).unwrap()).unwrap().into();
        assert_eq!((c.name.as_str(), c.nodes, c.normal_force, c.penetration, c.augmentations), ("slide", vec![1, 5], 10.0, 1e-6, 2));
        assert_eq!((c.closed_area, c.interference), (None, None));
        let old = ContactState { multipliers: vec![9.0, 0.0], traction: vec![[1.0, 2.0, 3.0]; 2], slipping: vec![true, false] };
        let c: Committed = codec::decode::<ContactState>(&codec::encode(&old).unwrap()).unwrap().into();
        assert_eq!((c.multipliers, c.slipping, c.applied), (vec![9.0, 0.0], vec![true, false], 0.0));
    }
}
