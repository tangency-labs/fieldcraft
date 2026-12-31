//! The `driven` kind: a driven electromagnetic step's port modes and, per frequency, its S-matrix, propagation
//! constants, absorbed shares and far field. It holds no nodal field.
//!
//! The table `ports` holds one row per port: its number, mode name, sides (broad, narrow; a lumped port's width across
//! the gap, then the gap's length, whichever is longer) and cutoffs (its own, the next mode's), and with a lumped port
//! among them its reference resistance (Ω), absent for a mode. The table `points` holds one row per frequency: the frequency,
//! the S-matrix as ragged (re, im) records row by row (`ports²` of them), β per port as (re, im), the absorbed share per
//! port, the far field's flag and power, and its pattern as ragged records (θ, φ, E_θ re, im, E_φ re, im, directivity, cross-section). An absent absorbed share, directivity,
//! cross-section, power or resistance is NaN, as are a lumped port's cutoffs and β: the check holds every present one
//! finite, so NaN stands for absent alone.
//!
//! A step solved with its wall losses says so in the head, and adds the text `wall_conductors/name`, the table
//! `walls` (element, face, conductor by its place among the names, area: one row per conductor face) and, per
//! frequency, ragged `radiated` (a share per port, NaN for a port below cutoff) and `wall_share` (the faces' shares,
//! port by port, a port below cutoff left out).

use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::driven::{DrivenPoint, DrivenResult, FarFieldPoint, LUMPED, PatternPoint, PortMode};
use fieldcraft_solver::wall_loss::{LossyWalls, PortLosses, WallFace};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{ascending, check_count, head_value, next_of, ragged, ragged_offsets, read_head, records, scalars};
use crate::rstore::{Encoding, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::{Error, Result};

pub const KIND: &str = "driven";
/// Schema 2 has lumped ports.
pub const SCHEMA: u32 = 2;

/// The schema `r` is written with: 1 without a lumped port, which every version reads, so only a result an older
/// version would misread is newer than it.
pub fn schema(r: &DrivenResult) -> u32 {
    if r.ports.iter().any(|p| p.resistance.is_some()) { SCHEMA } else { 1 }
}

/// The values of one pattern record.
const PATTERN: usize = 8;

/// The head: the step's name, the order of the edge elements, and the stats.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    order: u8,
    stats: Stats,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    wall_losses: bool,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &DrivenResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &DrivenResult,
    _enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    if !r.ports.is_empty() {
        write_ports(store, w, &r.ports)?;
    }
    if !r.points.is_empty() {
        write_points(store, w, &r.points)?;
    }
    if let Some(walls) = &r.walls {
        write_walls(store, w, walls, &r.points)?;
    }
    w.strings(store, "warnings", &r.warnings)?;
    let head = Head { step: r.step.clone(), order: r.order, stats: r.stats.clone(), wall_losses: r.walls.is_some() };
    Ok((head_value(&head, "the driven head")?, Vec::new()))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<DrivenResult> {
    let head: Head = read_head(r, "the driven head")?;
    let ports = read_ports(r)?;
    let mut points = read_points(r)?;
    let walls = if head.wall_losses { Some(read_walls(r, &mut points)?) } else { None };
    Ok(DrivenResult { step: head.step, ports, points, order: head.order, stats: head.stats, warnings: r.strings("warnings")?, walls })
}

fn write_ports<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, ports: &[PortMode]) -> Result<()> {
    let numbers: Vec<u32> = ports.iter().map(|p| p.port).collect();
    w.column_u32(store, "ports", "port", &numbers)?;
    let modes: Vec<String> = ports.iter().map(|p| p.mode.clone()).collect();
    w.strings(store, "tables/ports/mode", &modes)?;
    let sides: Vec<f64> = ports.iter().flat_map(|p| [p.width, p.height]).collect();
    w.column_f64(store, "ports", "sides", 2, &sides)?;
    let cutoffs: Vec<f64> = ports.iter().flat_map(|p| [p.cutoff, p.next_cutoff]).map(|c| c.unwrap_or(f64::NAN)).collect();
    w.column_f64(store, "ports", "cutoffs", 2, &cutoffs)?;
    if ports.iter().any(|p| p.resistance.is_some()) {
        let resistances: Vec<f64> = ports.iter().map(|p| p.resistance.unwrap_or(f64::NAN)).collect();
        w.column_f64(store, "ports", "resistance", 1, &resistances)?;
    }
    Ok(())
}

fn read_ports<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<PortMode>> {
    let numbers = r.column_u32("ports", "port")?;
    let modes = r.strings("tables/ports/mode")?;
    check_count("the port modes", modes.len(), numbers.len(), false)?;
    let sides = records::<2>(&r.column_f64("ports", "sides", 2)?)?;
    check_count("the port sides", sides.len(), numbers.len(), false)?;
    let cutoffs = records::<2>(&r.column_f64("ports", "cutoffs", 2)?)?;
    check_count("the port cutoffs", cutoffs.len(), numbers.len(), false)?;
    let resistances = if modes.iter().any(|m| m == LUMPED) { r.column_f64("ports", "resistance", 1)? } else { vec![f64::NAN; numbers.len()] };
    check_count("the port resistances", resistances.len(), numbers.len(), false)?;
    let present = |x: f64| (!x.is_nan()).then_some(x);
    Ok(numbers
        .into_iter()
        .zip(modes)
        .zip(sides.into_iter().zip(cutoffs))
        .zip(resistances)
        .map(|(((port, mode), ([width, height], [cutoff, next_cutoff])), resistance)| PortMode {
            port,
            mode,
            width,
            height,
            cutoff: present(cutoff),
            next_cutoff: present(next_cutoff),
            resistance: present(resistance),
        })
        .collect())
}

fn write_points<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, points: &[DrivenPoint]) -> Result<()> {
    let frequency: Vec<f64> = points.iter().map(|p| p.frequency).collect();
    w.column_f64(store, "points", "frequency", 1, &frequency)?;
    let s_at = ragged_offsets(points.iter().map(|p| p.s.iter().map(Vec::len).sum::<usize>()))?;
    let s: Vec<f64> = points.iter().flat_map(|p| p.s.iter().flatten().flatten().copied()).collect();
    w.ragged_f64(store, "tables/points/s", 2, &s_at, &s)?;
    let beta_at = ragged_offsets(points.iter().map(|p| p.beta.len()))?;
    let beta: Vec<f64> = points.iter().flat_map(|p| p.beta.iter().flat_map(|b| b.unwrap_or([f64::NAN; 2]))).collect();
    w.ragged_f64(store, "tables/points/beta", 2, &beta_at, &beta)?;
    let absorbed_at = ragged_offsets(points.iter().map(|p| p.absorbed.len()))?;
    let absorbed: Vec<f64> = points.iter().flat_map(|p| p.absorbed.iter().map(|a| a.unwrap_or(f64::NAN))).collect();
    w.ragged_f64(store, "tables/points/absorbed", 1, &absorbed_at, &absorbed)?;

    let present: Vec<bool> = points.iter().map(|p| p.far_field.is_some()).collect();
    w.column_bool(store, "points", "far_field_present", &present)?;
    let power: Vec<f64> = points.iter().map(|p| p.far_field.as_ref().map_or(f64::NAN, |f| f.power)).collect();
    w.column_f64(store, "points", "far_field_power", 1, &power)?;
    let pattern_at = ragged_offsets(points.iter().map(|p| p.far_field.as_ref().map_or(0, |f| f.pattern.len())))?;
    let pattern: Vec<f64> = points.iter().flat_map(|p| p.far_field.iter().flat_map(|f| &f.pattern)).flat_map(pattern_values).collect();
    w.ragged_f64(store, "tables/points/pattern", PATTERN, &pattern_at, &pattern)
}

fn read_points<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<DrivenPoint>> {
    let frequency = r.column_f64("points", "frequency", 1)?;
    let count = frequency.len();
    let s = ragged::<_, 2>(r, "tables/points/s", count)?;
    let beta = ragged::<_, 2>(r, "tables/points/beta", count)?;
    let absorbed = scalars(ragged::<_, 1>(r, "tables/points/absorbed", count)?);
    let present = r.column_bool("points", "far_field_present")?;
    check_count("the far-field flags", present.len(), count, false)?;
    let power = r.column_f64("points", "far_field_power", 1)?;
    check_count("the far-field powers", power.len(), count, false)?;
    let pattern = ragged::<_, PATTERN>(r, "tables/points/pattern", count)?;

    let (mut s, mut beta, mut absorbed) = (s.into_iter(), beta.into_iter(), absorbed.into_iter());
    let (mut present, mut power, mut pattern) = (present.into_iter(), power.into_iter(), pattern.into_iter());
    frequency
        .into_iter()
        .map(|frequency| {
            let s = square(next_of(&mut s, "points")?)?;
            let absorbed = next_of(&mut absorbed, "points")?.into_iter().map(|a| (!a.is_nan()).then_some(a)).collect();
            let (has_far_field, power, pattern) =
                (next_of(&mut present, "points")?, next_of(&mut power, "points")?, next_of(&mut pattern, "points")?);
            let far_field = if has_far_field {
                Some(FarFieldPoint { power, pattern: pattern.into_iter().map(pattern_of).collect() })
            } else if pattern.is_empty() {
                None
            } else {
                return Err(Error::Invalid("a frequency without a far field has a pattern".into()));
            };
            let beta = next_of(&mut beta, "points")?.into_iter().map(|b| (!b.iter().all(|x| x.is_nan())).then_some(b)).collect();
            Ok(DrivenPoint { frequency, s, beta, absorbed, far_field, wall_losses: Vec::new() })
        })
        .collect()
}

fn write_walls<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, walls: &LossyWalls, points: &[DrivenPoint]) -> Result<()> {
    // A guide without good conductors has no faces: its losses are none, not unknown.
    if !walls.faces.is_empty() {
        w.strings(store, "tables/wall_conductors/name", &walls.conductors)?;
        w.column_u32(store, "walls", "element", &walls.faces.iter().map(|f| f.element).collect::<Vec<_>>())?;
        w.column_u32(store, "walls", "face", &walls.faces.iter().map(|f| u32::from(f.face)).collect::<Vec<_>>())?;
        w.column_u32(store, "walls", "conductor", &walls.faces.iter().map(|f| f.conductor).collect::<Vec<_>>())?;
        w.column_f64(store, "walls", "area", 1, &walls.faces.iter().map(|f| f.area).collect::<Vec<_>>())?;
    }
    if points.is_empty() {
        return Ok(());
    }
    let radiated_at = ragged_offsets(points.iter().map(|p| p.wall_losses.len()))?;
    let radiated: Vec<f64> = points.iter().flat_map(|p| p.wall_losses.iter().map(|l| l.as_ref().map_or(f64::NAN, |l| l.radiated))).collect();
    w.ragged_f64(store, "tables/points/radiated", 1, &radiated_at, &radiated)?;
    let share_at = ragged_offsets(points.iter().map(|p| p.wall_losses.iter().flatten().map(|l| l.faces.len()).sum::<usize>()))?;
    let share: Vec<f64> = points.iter().flat_map(|p| p.wall_losses.iter().flatten().flat_map(|l| l.faces.iter().copied())).collect();
    w.ragged_f64(store, "tables/points/wall_share", 1, &share_at, &share)
}

/// The conductors' faces, and their shares into `points`.
fn read_walls<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, points: &mut [DrivenPoint]) -> Result<LossyWalls> {
    let elements = r.column_u32("walls", "element")?;
    let n = elements.len();
    let (faces, conductor, area) = (r.column_u32("walls", "face")?, r.column_u32("walls", "conductor")?, r.column_f64("walls", "area", 1)?);
    check_count("the walls' faces", faces.len(), n, false)?;
    check_count("the walls' conductors", conductor.len(), n, false)?;
    check_count("the walls' areas", area.len(), n, false)?;
    let faces = elements
        .into_iter()
        .zip(faces)
        .zip(conductor.into_iter().zip(area))
        .map(|((element, face), (conductor, area))| {
            let face = u8::try_from(face).map_err(|_| Error::Invalid(format!("a conductor's face is number {face} of its element")))?;
            Ok(WallFace { element, face, conductor, area })
        })
        .collect::<Result<Vec<_>>>()?;
    let radiated = scalars(ragged::<_, 1>(r, "tables/points/radiated", points.len())?);
    let share = scalars(ragged::<_, 1>(r, "tables/points/wall_share", points.len())?);
    for ((p, radiated), share) in points.iter_mut().zip(radiated).zip(share) {
        let present = radiated.iter().filter(|x| !x.is_nan()).count();
        check_count("the wall losses of a frequency", share.len(), present.saturating_mul(n), false)?;
        let mut share = share.into_iter();
        p.wall_losses = radiated
            .into_iter()
            .map(|radiated| (!radiated.is_nan()).then(|| PortLosses { faces: share.by_ref().take(n).collect(), radiated }))
            .collect();
    }
    Ok(LossyWalls { conductors: r.strings("tables/wall_conductors/name")?, faces })
}

/// The S-matrix of one frequency from its records row by row: a square count of them, split into its rows.
fn square(entries: Vec<[f64; 2]>) -> Result<Vec<Vec<[f64; 2]>>> {
    let n = entries.len().isqrt();
    if n * n != entries.len() {
        return Err(Error::Invalid(format!("an S-matrix of {} entries is not square", entries.len())));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    Ok(entries.chunks(n).map(<[[f64; 2]]>::to_vec).collect())
}

/// The record of one pattern direction; an absent directivity or cross-section is NaN.
fn pattern_values(p: &PatternPoint) -> [f64; PATTERN] {
    let ([theta_re, theta_im], [phi_re, phi_im]) = (p.e_theta, p.e_phi);
    [p.theta, p.phi, theta_re, theta_im, phi_re, phi_im, p.directivity.unwrap_or(f64::NAN), p.cross_section.unwrap_or(f64::NAN)]
}

fn pattern_of(v: [f64; PATTERN]) -> PatternPoint {
    let [theta, phi, theta_re, theta_im, phi_re, phi_im, directivity, cross_section] = v;
    PatternPoint {
        theta,
        phi,
        e_theta: [theta_re, theta_im],
        e_phi: [phi_re, phi_im],
        directivity: (!directivity.is_nan()).then_some(directivity),
        cross_section: (!cross_section.is_nan()).then_some(cross_section),
    }
}

/// A driven result is checked for what its readers index: ascending ports with finite sides and cutoffs; per
/// frequency (positive, ascending) an S-matrix of ports × ports, a β and an absorbed share per port, and far fields
/// that all hold the same directions, each value finite; and wall losses per port on every conductor face, or none.
pub fn check(d: &DrivenResult) -> Result<()> {
    let n = d.ports.len();
    if !ascending(&d.ports.iter().map(|m| m.port).collect::<Vec<_>>()) {
        return Err(Error::Invalid("its ports do not ascend".into()));
    }
    if d.ports.iter().any(|m| ![Some(m.width), Some(m.height), m.cutoff, m.next_cutoff].iter().flatten().all(|x| x.is_finite())) {
        return Err(Error::Invalid("a port's sides or cutoffs are not finite numbers".into()));
    }
    // A lumped port has a resistance and no mode; every other port the reverse.
    for m in &d.ports {
        let lumped = m.mode == LUMPED;
        if m.resistance.is_some() != lumped || m.cutoff.is_some() == lumped || m.next_cutoff.is_some() == lumped {
            return Err(Error::Invalid(format!("port {} is neither a mode with its cutoffs nor a lumped port with its resistance", m.port)));
        }
        if m.resistance.is_some_and(|r| !(r.is_finite() && r > 0.0)) {
            return Err(Error::Invalid(format!("port {}'s resistance is not a positive finite number", m.port)));
        }
    }
    let bad = |x: &f64| !x.is_finite();
    let mut last = 0.0;
    let mut directions = None;
    for p in &d.points {
        if !(p.frequency.is_finite() && p.frequency > last) {
            return Err(Error::Invalid(format!("a frequency {} is not positive and above the one before", p.frequency)));
        }
        last = p.frequency;
        if p.s.iter().any(|row| row.len() != n) {
            return Err(Error::Invalid(format!("an S-matrix row is not {n} long")));
        }
        check_count("an S-matrix", p.s.len(), n, false)?;
        check_count("a β", p.beta.len(), n, false)?;
        check_count("an absorbed share", p.absorbed.len(), n, false)?;
        if d.ports.iter().zip(&p.beta).any(|(m, b)| m.resistance.is_some() == b.is_some()) {
            return Err(Error::Invalid(format!("at {} Hz a mode has no β, or a lumped port has one", p.frequency)));
        }
        if p.s.iter().flatten().chain(p.beta.iter().flatten()).flatten().any(bad) || p.absorbed.iter().flatten().any(bad) {
            return Err(Error::Invalid(format!("an S-matrix, β or absorbed share at {} Hz is not a finite number", p.frequency)));
        }
        if let Some(f) = &p.far_field {
            let any_bad = |d: &PatternPoint| {
                [d.theta, d.phi].into_iter().chain(d.e_theta).chain(d.e_phi).chain(d.directivity).chain(d.cross_section).any(|x| bad(&x))
            };
            if bad(&f.power) || f.pattern.iter().any(any_bad) {
                return Err(Error::Invalid("a far field's direction, field, power or directivity is not a finite number".into()));
            }
            match directions {
                Some(k) if k != f.pattern.len() => return Err(Error::Invalid(format!("a far field has {} directions for {k}", f.pattern.len()))),
                _ => directions = Some(f.pattern.len()),
            }
        }
    }
    check_walls(d)
}

/// The wall losses, checked for what their readers index: each face on a conductor of the list with an area, and per
/// frequency an entry per port with a finite share per face, none without the walls themselves.
fn check_walls(d: &DrivenResult) -> Result<()> {
    let Some(walls) = &d.walls else {
        return match d.points.iter().all(|p| p.wall_losses.is_empty()) {
            true => Ok(()),
            false => Err(Error::Invalid("wall losses without the walls they are on".into())),
        };
    };
    if walls.faces.is_empty() && !walls.conductors.is_empty() {
        return Err(Error::Invalid("conductors without a face".into()));
    }
    if walls.faces.iter().any(|f| f.conductor as usize >= walls.conductors.len() || !(f.area.is_finite() && f.area > 0.0)) {
        return Err(Error::Invalid("a conductor's face has no conductor or no area".into()));
    }
    // A listed conductor with no face has no area to report its flux over.
    if (0..walls.conductors.len()).any(|i| !walls.faces.iter().any(|f| f.conductor as usize == i)) {
        return Err(Error::Invalid("a listed conductor has no face".into()));
    }
    for p in &d.points {
        check_count("the wall losses", p.wall_losses.len(), d.ports.len(), false)?;
        for l in p.wall_losses.iter().flatten() {
            check_count("a port's wall losses", l.faces.len(), walls.faces.len(), false)?;
            if !(l.radiated.is_finite() && l.faces.iter().all(|x| x.is_finite())) {
                return Err(Error::Invalid(format!("a wall loss at {} Hz is not a finite number", p.frequency)));
            }
        }
    }
    Ok(())
}
