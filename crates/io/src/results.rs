//! The solved results part of a `.fieldcraft` file (`results.bin`, optional): per solved step
//! what its solver reported, with the hash of the definition it was solved from, so a model
//! opens with its results and shows them without solving again.
//!
//! Little-endian:
//!
//! ```text
//! "MCRSLT17"                     magic, 8 bytes (the results encoding's version is 17)
//! u32 steps
//! steps × { u64 length, step name (UTF-8),
//!           32 bytes: SHA-256 of the definition it was solved from ([`definition_hash`]),
//!           u8 kind (0 static, 1 frequency or buckling, 2 heat transfer, 3 explicit dynamic,
//!                    4 fluid, 5 cavity, 6 harmonic, 7 magnetostatic, 8 finite-volume fluid,
//!                    9 driven electromagnetic),
//!           u64 length, the result in the [`crate::codec`] encoding }   names ascending
//! ```
//!
//! **Version 17** adds rotational and beam results to kind 3 (`ExplicitResult`: per-frame nodal
//! rotations, angular velocities, and beam end forces; per-sample reaction moments, nodal
//! rotations, and angular velocities). Parts written in versions 14, 15, and 16 (`MCRSLT14`,
//! `MCRSLT15`, `MCRSLT16`) remain readable with those new fields defaulted to empty and kinds
//! 0–2 and 4–9 read as they are. **Version 16** added kind 9, a driven electromagnetic step's
//! port modes and, per frequency, its S-matrix, propagation constants, absorbed shares and far
//! field. **Version 15** added kind 8, a finite-volume fluid step's frames, force and probe
//! histories, reference, statistics, monitors and stop reason. Version 14 added a nonlinear static
//! step's end state (the state a continuing step starts from) to its history, which changed the
//! bytes of kind 0 with nonlinear increments. Version 13 added the 6-DOF modal fields to kind 1,
//! version 12 the pyramid13 element kind, version 11 kind 7 (a magnetostatic step's nodal
//! potential and field), version 10 kind 6 (a harmonic step's frames). Version 13 and before open
//! without their results.
//!
//! **Kind 1** holds the modes of a frequency step or of a buckling step, in the layout this
//! encoding always gave a frequency result (`Modal`): its last field is `None` for a frequency
//! step and what the eigenproblem found (negative load factors, shift) for a buckling step. In
//! memory they are two types, [`fieldcraft_solver::FrequencyResult`] and
//! [`fieldcraft_solver::BucklingResult`]; reading splits kind 1 by that last field, so files
//! written before the buckling result had a type of its own open as buckling results.
//!
//! The result is what the solver reported, every number in SI: a static step's displacements,
//! rotations, reactions, stresses (nodal, element and integration point, shells and beams),
//! reference points, contacts and nonlinear increments with their frames (displacements,
//! reactions, nodal stresses and contact states); a frequency or
//! buckling step's modes; a heat transfer step's temperature frames, fluxes and heat flows; a
//! harmonic step's frequencies and complex displacements, rotations and point motions; a
//! magnetostatic step's nodal potential and element field; a driven step's S-matrix and far
//! field per frequency; an
//! explicit step's field frames, histories, energies, contacts and erosion; a fluid step's grid
//! (origin, spacing, cells), cell fields per frame (velocity, pressure, temperature, and a
//! density where the result carries one), wall
//! forces, heat and zone histories, statistics and steady-state monitors.
//!
//! The payload follows the field and variant order of the solvers' result types, so the
//! encoding's version changes with any change to the bytes they encode to ([`MAGIC`]). A file whose results are of
//! another version opens without them ([`Decoded::OtherVersion`]): results are what solving
//! gives again, unlike the definition.
//!
//! Reading treats the part as hostile, as `mesh.bin`: the number of steps is capped, every length
//! is checked against the bytes present before anything is read for it, nothing may be left
//! over, and every result is checked ([`check`]) before it is used: names, ascending labels, and
//! per node, element and cell arrays the lengths of what they follow.

use fieldcraft_explicit::{ContactSummary, ControllingElement, Energies, ErodedElement, ExplicitResult, Frame, History, MassScalingSummary};
use fieldcraft_lbm::FluidResult;
use fieldcraft_model::Model;
use fieldcraft_solver::{Buckling, BucklingResult, FrequencyResult, Mode, Stats, StepResult};
use sha2::{Digest, Sha256};

use crate::{Error, Geometry, MAX_FILE_BYTES, Result, codec, invalid};

/// The magic bytes the part starts with (the `17` is the results encoding's version).
pub const MAGIC: &[u8; 8] = b"MCRSLT17";

/// Earlier results encodings (`MCRSLT14`, `MCRSLT15`, `MCRSLT16`) whose non-explicit kinds match
/// this encoding and whose kind 3 (`ExplicitResult`) decodes via [`ExplicitResultV14`] with empty
/// rotational/beam defaults.
const LEGACY_EXPLICIT_MAGICS: &[&[u8; 8]] = &[b"MCRSLT14", b"MCRSLT15", b"MCRSLT16"];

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

/// The part's name.
pub const PART: &str = "results.bin";

/// Largest results part read or written.
pub const MAX_BYTES: u64 = MAX_FILE_BYTES;

/// Most steps a results part holds.
pub const MAX_STEPS: usize = 10_000;

/// Most cells of a stored fluid grid.
pub const MAX_CELLS: usize = u32::MAX as usize;

/// A step's result as a solver reported it.
#[derive(Debug, Clone, PartialEq)]
pub enum Solved {
    /// A static, frequency, buckling or heat transfer step.
    Implicit(fieldcraft_solver::StepResult),
    Explicit(ExplicitResult),
    Fluid(Box<FluidResult>),
    FluidFv(Box<fieldcraft_fv::result::FvResult>),
}

/// A step's result to write, borrowed.
#[derive(Debug, Clone, Copy)]
pub enum SolvedRef<'a> {
    Implicit(&'a fieldcraft_solver::StepResult),
    Explicit(&'a ExplicitResult),
    Fluid(&'a FluidResult),
    FluidFv(&'a fieldcraft_fv::result::FvResult),
}

impl Solved {
    pub fn as_ref(&self) -> SolvedRef<'_> {
        match self {
            Solved::Implicit(r) => SolvedRef::Implicit(r),
            Solved::Explicit(r) => SolvedRef::Explicit(r),
            Solved::Fluid(r) => SolvedRef::Fluid(r),
            Solved::FluidFv(r) => SolvedRef::FluidFv(r),
        }
    }

    pub fn step(&self) -> &str {
        self.as_ref().step()
    }
}

impl<'a> SolvedRef<'a> {
    pub fn step(&self) -> &'a str {
        match self {
            SolvedRef::Implicit(r) => r.step(),
            SolvedRef::Explicit(r) => &r.step,
            SolvedRef::Fluid(r) => &r.step,
            SolvedRef::FluidFv(r) => &r.step,
        }
    }

    /// The kind code of the format.
    fn kind(&self) -> u8 {
        match self {
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Static(_)) => 0,
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Frequency(_) | fieldcraft_solver::StepResult::Buckling(_)) => 1,
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Heat(_)) => 2,
            SolvedRef::Explicit(_) => 3,
            SolvedRef::Fluid(_) => 4,
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Cavity(_)) => 5,
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Harmonic(_)) => 6,
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Magnetostatic(_)) => 7,
            SolvedRef::FluidFv(_) => FLUID_FV_KIND,
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Driven(_)) => DRIVEN_KIND,
        }
    }

    fn encode_into(&self, out: &mut Vec<u8>) -> std::result::Result<(), codec::CodecError> {
        match self {
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Static(r)) => codec::encode_into(r, out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Frequency(r)) => codec::encode_into(&ModalRef::frequency(r), out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Buckling(r)) => codec::encode_into(&ModalRef::buckling(r), out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Heat(r)) => codec::encode_into(r, out),
            SolvedRef::Explicit(r) => codec::encode_into(r, out),
            SolvedRef::Fluid(r) => codec::encode_into(r, out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Cavity(r)) => codec::encode_into(r, out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Harmonic(r)) => codec::encode_into(r, out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Magnetostatic(r)) => codec::encode_into(r, out),
            SolvedRef::FluidFv(r) => codec::encode_into(r, out),
            SolvedRef::Implicit(fieldcraft_solver::StepResult::Driven(r)) => codec::encode_into(r, out),
        }
    }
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

/// [`Modal`] to write, borrowed.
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

/// Kind 3 (`ExplicitResult`) as `MCRSLT14` and `MCRSLT15` wrote it, before rotational and beam
/// fields were serialized. Decoded for backwards-compatible loading with empty defaults.
#[derive(serde::Deserialize)]
struct FrameV14 {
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

#[derive(serde::Deserialize)]
struct HistoryV14 {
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

#[derive(serde::Deserialize)]
struct ExplicitResultV14 {
    step: String,
    nodes: Vec<u32>,
    elements: Vec<u32>,
    frames: Vec<FrameV14>,
    history: HistoryV14,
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

impl ExplicitResultV14 {
    fn into_result(self) -> ExplicitResult {
        ExplicitResult {
            step: self.step,
            nodes: self.nodes,
            elements: self.elements,
            frames: self
                .frames
                .into_iter()
                .map(|f| Frame {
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
                })
                .collect(),
            history: History {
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

/// A step's result as a file holds it: the definition it was solved from, by its hash.
#[derive(Debug, Clone, PartialEq)]
pub struct Stored {
    /// [`definition_hash`] when the step was solved.
    pub definition: [u8; 32],
    pub result: Solved,
}

/// A step's result to write.
#[derive(Debug, Clone, Copy)]
pub struct StoredRef<'a> {
    pub definition: [u8; 32],
    pub result: SolvedRef<'a>,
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

/// The SHA-256 of what solving step `step` of `model` reads ([`Model::step_inputs`]: the mesh,
/// the definitions the step uses and the step itself) and of the geometry files the model is
/// built on (by their content's hash; a fluid step's obstacles come from them), or `None` when
/// there is no such step. A result whose step's hash is the same describes the model as it is.
pub fn definition_hash(model: &Model, step: &str, geometry: &Geometry) -> Option<[u8; 32]> {
    /// Hashes what is written to it.
    struct HashWriter(Sha256);
    impl std::io::Write for HashWriter {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.0.update(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let inputs = model.step_inputs(step)?;
    let mut h = HashWriter(Sha256::new());
    serde_json::to_writer(&mut h, &inputs).ok()?;
    for source in geometry.design.iter().chain(&geometry.meshes) {
        h.0.update(b"\0");
        h.0.update(source.sha256().as_bytes());
    }
    Some(h.0.finalize().into())
}

/// The results part holding `results` (in step name order; names must be unique).
pub fn encode(results: &[(&str, StoredRef<'_>)]) -> Result<Vec<u8>> {
    if results.len() > MAX_STEPS {
        return Err(Error::Limit(format!("{PART}: at most {MAX_STEPS} steps' results")));
    }
    let mut sorted: Vec<&(&str, StoredRef<'_>)> = results.iter().collect();
    sorted.sort_by(|a, b| a.0.cmp(b.0));
    if sorted.windows(2).any(|w| w.first().map(|a| a.0) == w.get(1).map(|b| b.0)) {
        return invalid(format!("{PART}: a step's result is listed twice"));
    }
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&u32::try_from(sorted.len()).unwrap_or(u32::MAX).to_le_bytes());
    for (name, stored) in sorted {
        if stored.result.step() != *name {
            return invalid(format!("{PART}: the result of step `{name}` is step `{}`'s", stored.result.step()));
        }
        out.extend_from_slice(&(name.len() as u64).to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&stored.definition);
        check_ref(stored.result).map_err(|why| Error::Invalid(format!("{PART}: the result of step `{name}`: {why}")))?;
        out.push(stored.result.kind());
        // The payload is encoded in place, its length written before it once known.
        let at = out.len();
        out.extend_from_slice(&[0; 8]);
        stored.result.encode_into(&mut out).map_err(|e| Error::Invalid(format!("{PART}: step `{name}`: {e}")))?;
        let len = (out.len() - at - 8) as u64;
        if let Some(slot) = out.get_mut(at..at + 8) {
            slot.copy_from_slice(&len.to_le_bytes());
        }
        if out.len() as u64 > MAX_BYTES {
            return Err(Error::Limit(format!(
                "the results are more than {} MB (at most that in a file): save without them (`results: false`)",
                MAX_BYTES >> 20
            )));
        }
    }
    Ok(out)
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
    let v14 = if &magic == MAGIC {
        false
    } else if LEGACY_EXPLICIT_MAGICS.contains(&&magic) {
        true
    } else {
        if magic.starts_with(b"MCRSLT") {
            return Ok(Decoded::OtherVersion(magic.iter().map(|b| if b.is_ascii_graphic() { *b as char } else { '?' }).collect()));
        }
        return invalid(format!("{PART} is not a results part (no {} magic)", String::from_utf8_lossy(MAGIC)));
    };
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
            0 => Solved::Implicit(fieldcraft_solver::StepResult::Static(codec::decode(payload).map_err(damaged)?)),
            1 => Solved::Implicit(codec::decode::<Modal>(payload).map_err(damaged)?.into_result()),
            2 => Solved::Implicit(fieldcraft_solver::StepResult::Heat(codec::decode(payload).map_err(damaged)?)),
            3 => Solved::Explicit(if v14 {
                codec::decode::<ExplicitResultV14>(payload).map_err(damaged)?.into_result()
            } else {
                codec::decode(payload).map_err(damaged)?
            }),
            4 => Solved::Fluid(Box::new(codec::decode(payload).map_err(damaged)?)),
            5 => Solved::Implicit(fieldcraft_solver::StepResult::Cavity(codec::decode(payload).map_err(damaged)?)),
            6 => Solved::Implicit(fieldcraft_solver::StepResult::Harmonic(codec::decode(payload).map_err(damaged)?)),
            7 => Solved::Implicit(fieldcraft_solver::StepResult::Magnetostatic(codec::decode(payload).map_err(damaged)?)),
            FLUID_FV_KIND => Solved::FluidFv(Box::new(codec::decode(payload).map_err(damaged)?)),
            DRIVEN_KIND => Solved::Implicit(fieldcraft_solver::StepResult::Driven(codec::decode(payload).map_err(damaged)?)),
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
        check(&result).map_err(|why| Error::Invalid(format!("{PART}: the result of step `{name}`: {why}")))?;
        out.push(Stored { definition, result });
    }
    if !r.bytes.is_empty() {
        return invalid(format!("{PART} has {} trailing bytes", r.bytes.len()));
    }
    Ok(Decoded::Results(out))
}

/// A driven result checked for what its readers index: per frequency (positive, ascending) an
/// S-matrix of ports × ports, a β and an absorbed share per port, and far fields that all hold
/// the same directions, each finite.
fn check_driven(d: &fieldcraft_solver::DrivenResult) -> std::result::Result<(), String> {
    let n = d.ports.len();
    if !ascending(&d.ports.iter().map(|m| m.port).collect::<Vec<_>>()) {
        return Err("its ports do not ascend".into());
    }
    if d.ports.iter().any(|m| ![m.width, m.height, m.cutoff, m.next_cutoff].iter().all(|x| x.is_finite())) {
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
        if p.s.iter().flatten().chain(&p.beta).flatten().any(bad) || p.absorbed.iter().flatten().any(bad) {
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

/// A stored result checked for what reading it relies on: ascending labels, arrays of the
/// lengths of what they follow, and a fluid grid that is a grid.
pub fn check(r: &Solved) -> std::result::Result<(), String> {
    check_ref(r.as_ref())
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
                lengths(
                    e.nodes.len(),
                    &[
                        ("a frame's displacement", f.displacement.len(), true),
                        ("a frame's velocity", f.velocity.len(), true),
                        ("a frame's rotation", f.rotation.len(), true),
                        ("a frame's angular velocity", f.angular_velocity.len(), true),
                    ],
                )?;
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
            lengths(
                e.history.time.len(),
                &[
                    ("the constraint moment history", e.history.constraint_moment.len(), true),
                    ("the rotation history", e.history.rotation.len(), true),
                    ("the angular velocity history", e.history.angular_velocity.len(), true),
                ],
            )?;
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
