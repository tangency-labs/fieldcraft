//! The `driven` kind: a driven electromagnetic step's port modes and, per frequency, its S-matrix, propagation
//! constants, absorbed shares and source- or port-driven far fields. It holds no nodal field.
//!
//! The table `ports` holds one row per port: its number, mode name, sides (broad, narrow; a lumped port's width across
//! the gap, then the gap's length, whichever is longer) and cutoffs (its own, the next mode's), and with a lumped port
//! among them its reference resistance (Ω), absent for a mode. The table `points` holds one row per frequency: the frequency,
//! the S-matrix as ragged (re, im) records row by row (`ports²` of them), β per port as (re, im), the absorbed share per
//! port, the source far field's flag and power, and its pattern as ragged records. Schema 3 adds
//! one far field and pattern per port and frequency, including the IEEE gain and realized gain.
//! Schema 4 has a port of several modes: a row of `ports`, and so of S and of each array per port, for each
//! mode, a port's rows together and in the order of its mode numbers, which are not stored; its head says
//! whether there are port far fields.
//! An absent absorbed share, directivity, cross-section, gain, power or resistance is NaN, as are
//! a lumped port's cutoffs and β: the check holds every present one finite, so NaN stands for
//! absent alone.

use std::collections::BTreeSet;

use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::driven::{DrivenPoint, DrivenResult, FarFieldPoint, LUMPED, PatternPoint, PortFarField, PortMode};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{check_count, head_value, next_of, ragged, ragged_offsets, read_head, records, scalars};
use crate::rstore::{Encoding, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::{Error, Result};

pub const KIND: &str = "driven";
/// The newest schema.
pub const SCHEMA: u32 = MODES_SCHEMA;
/// Schema 4 has ports of several modes.
pub const MODES_SCHEMA: u32 = 4;
/// Schema 3 has port-driven far fields and gains.
pub const PORT_FAR_FIELD_SCHEMA: u32 = 3;
pub const LUMPED_SCHEMA: u32 = 2;

/// A driven result's schema: schema 1 has waveguide ports, schema 2 adds lumped ports, schema
/// 3 port-driven far fields and schema 4 ports of several modes.
pub fn schema(r: &DrivenResult) -> u32 {
    if r.mode_numbers().is_some() {
        MODES_SCHEMA
    } else if r.points.iter().any(|p| p.port_far_fields.is_some()) {
        PORT_FAR_FIELD_SCHEMA
    } else if r.ports.iter().any(|p| p.resistance.is_some()) {
        LUMPED_SCHEMA
    } else {
        1
    }
}

/// The values of one pattern record.
const PATTERN: usize = 8;
const PORT_PATTERN: usize = 10;

/// The head: the step's name, the order of the edge elements, and the stats.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    order: u8,
    stats: Stats,
    /// Whether a result of schema 4 or later has port far fields; schema 3 always has them.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    port_far_fields: bool,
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
    w.strings(store, "warnings", &r.warnings)?;
    let port_far_fields = schema(r) >= MODES_SCHEMA && r.points.iter().any(|p| p.port_far_fields.is_some());
    let head = Head { step: r.step.clone(), order: r.order, stats: r.stats.clone(), port_far_fields };
    Ok((head_value(&head, "the driven head")?, Vec::new()))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, schema: u32) -> Result<DrivenResult> {
    let head: Head = read_head(r, "the driven head")?;
    let ports = read_ports(r)?;
    let port_far_fields = schema == PORT_FAR_FIELD_SCHEMA || head.port_far_fields;
    let points = read_points(r, port_far_fields, &ports)?;
    Ok(DrivenResult { step: head.step, ports, points, order: head.order, stats: head.stats, warnings: r.strings("warnings")? })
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
    w.ragged_f64(store, "tables/points/pattern", PATTERN, &pattern_at, &pattern)?;

    if points.iter().any(|p| p.port_far_fields.is_some()) {
        if points.iter().any(|p| p.port_far_fields.is_none()) {
            return Err(Error::Invalid("port far fields are missing at a frequency".into()));
        }
        let port_fields: Vec<_> = points.iter().flat_map(|p| p.port_far_fields.iter().flatten()).collect();
        let present: Vec<bool> = port_fields.iter().map(|p| p.far_field.is_some()).collect();
        w.column_bool(store, "port_points", "far_field_present", &present)?;
        let power: Vec<f64> = port_fields.iter().map(|p| p.far_field.as_ref().map_or(f64::NAN, |f| f.power)).collect();
        w.column_f64(store, "port_points", "far_field_power", 1, &power)?;
        let pattern_at = ragged_offsets(port_fields.iter().map(|p| p.far_field.as_ref().map_or(0, |f| f.pattern.len())))?;
        let pattern: Vec<f64> = port_fields.iter().flat_map(|p| p.far_field.iter().flat_map(|f| &f.pattern)).flat_map(port_pattern_values).collect();
        w.ragged_f64(store, "tables/port_points/pattern", PORT_PATTERN, &pattern_at, &pattern)?;
    }
    Ok(())
}

fn read_points<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, has_port_far_fields: bool, ports: &[PortMode]) -> Result<Vec<DrivenPoint>> {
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
    let port_far_fields = if has_port_far_fields {
        let rows = count.checked_mul(ports.len()).ok_or_else(|| Error::Limit("the port far-field count overflows".into()))?;
        if ports.is_empty() {
            return Err(Error::Invalid("it has port far fields but no ports".into()));
        }
        let present = r.column_bool("port_points", "far_field_present")?;
        check_count("the port far-field flags", present.len(), rows, false)?;
        let power = r.column_f64("port_points", "far_field_power", 1)?;
        check_count("the port far-field powers", power.len(), rows, false)?;
        let pattern = ragged::<_, PORT_PATTERN>(r, "tables/port_points/pattern", rows)?;
        let mut present = present.into_iter();
        let mut power = power.into_iter();
        let mut pattern = pattern.into_iter();
        (0..count)
            .map(|_| {
                ports
                    .iter()
                    .map(|port| {
                        let (has_field, power, pattern) = (
                            next_of(&mut present, "port far fields")?,
                            next_of(&mut power, "port far fields")?,
                            next_of(&mut pattern, "port far fields")?,
                        );
                        let far_field = if has_field {
                            Some(FarFieldPoint { power, pattern: pattern.into_iter().map(port_pattern_of).collect() })
                        } else if pattern.is_empty() {
                            None
                        } else {
                            return Err(Error::Invalid("a port without a far field has a pattern".into()));
                        };
                        Ok(PortFarField { port: port.port, far_field })
                    })
                    .collect::<Result<Vec<_>>>()
                    .map(Some)
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        vec![None; count]
    };

    let (mut s, mut beta, mut absorbed) = (s.into_iter(), beta.into_iter(), absorbed.into_iter());
    let (mut present, mut power, mut pattern) = (present.into_iter(), power.into_iter(), pattern.into_iter());
    frequency
        .into_iter()
        .zip(port_far_fields)
        .map(|(frequency, port_far_fields)| {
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
            Ok(DrivenPoint { frequency, s, beta, absorbed, far_field, port_far_fields })
        })
        .collect()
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

fn port_pattern_values(p: &PatternPoint) -> [f64; PORT_PATTERN] {
    let [theta, phi, theta_re, theta_im, phi_re, phi_im, directivity, cross_section] = pattern_values(p);
    [theta, phi, theta_re, theta_im, phi_re, phi_im, directivity, cross_section, p.gain.unwrap_or(f64::NAN), p.realized_gain.unwrap_or(f64::NAN)]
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
        gain: None,
        realized_gain: None,
    }
}

fn port_pattern_of(v: [f64; PORT_PATTERN]) -> PatternPoint {
    let [theta, phi, theta_re, theta_im, phi_re, phi_im, directivity, cross_section, gain, realized_gain] = v;
    PatternPoint {
        gain: (!gain.is_nan()).then_some(gain),
        realized_gain: (!realized_gain.is_nan()).then_some(realized_gain),
        ..pattern_of([theta, phi, theta_re, theta_im, phi_re, phi_im, directivity, cross_section])
    }
}

/// One far field: every value finite, and as many directions as the ones before it.
fn check_far_field(f: &FarFieldPoint, directions: &mut Option<usize>) -> Result<()> {
    let bad = |x: &f64| !x.is_finite();
    let any_bad = |d: &PatternPoint| {
        [d.theta, d.phi]
            .into_iter()
            .chain(d.e_theta)
            .chain(d.e_phi)
            .chain(d.directivity)
            .chain(d.cross_section)
            .chain(d.gain)
            .chain(d.realized_gain)
            .any(|x| bad(&x))
    };
    if bad(&f.power) || f.pattern.iter().any(any_bad) {
        return Err(Error::Invalid("a far field's direction, field, power, directivity or gain is not a finite number".into()));
    }
    match directions {
        Some(k) if *k != f.pattern.len() => return Err(Error::Invalid(format!("a far field has {} directions for {k}", f.pattern.len()))),
        _ => *directions = Some(f.pattern.len()),
    }
    Ok(())
}

/// A driven result is checked for what its readers index: ascending ports with finite sides and cutoffs, one of several
/// modes as rows side by side with names of their own; per
/// frequency (positive, ascending) an S-matrix of ports × ports, a β and an absorbed share per port, and far fields
/// that all hold the same directions, each value finite.
pub fn check(d: &DrivenResult) -> Result<()> {
    let n = d.ports.len();
    if !d.ports.is_sorted_by_key(|m| m.port) {
        return Err(Error::Invalid("its ports do not ascend".into()));
    }
    let mut names = BTreeSet::new();
    for (k, m) in d.ports.iter().enumerate() {
        let beside = k.checked_sub(1).and_then(|k| d.ports.get(k)).is_some_and(|a| a.port == m.port && (a.mode == LUMPED || m.mode == LUMPED));
        if beside || !names.insert((m.port, m.mode.as_str())) {
            return Err(Error::Invalid(format!(
                "port {} has the mode `{}` beside another: a port's modes have names of their own, and a lumped port is one alone",
                m.port, m.mode
            )));
        }
    }
    if d.ports.iter().any(|m| ![Some(m.width), Some(m.height), m.cutoff, m.next_cutoff].iter().flatten().all(|x| x.is_finite())) {
        return Err(Error::Invalid("a port's sides or cutoffs are not finite numbers".into()));
    }
    let has_port_far_fields = d.points.iter().any(|p| p.port_far_fields.is_some());
    if has_port_far_fields && d.points.iter().any(|p| p.port_far_fields.is_none()) {
        return Err(Error::Invalid("port far fields are missing at a frequency".into()));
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
        if p.far_field.is_some() && p.port_far_fields.is_some() {
            return Err(Error::Invalid(format!("a driven step at {} Hz has both source and port far fields", p.frequency)));
        }
        if let Some(f) = &p.far_field {
            check_far_field(f, &mut directions)?;
            if f.pattern.iter().any(|d| d.gain.is_some() || d.realized_gain.is_some()) {
                return Err(Error::Invalid(format!("a far field of sources at {} Hz has a gain, which is a port's", p.frequency)));
            }
        }
        if let Some(port_far_fields) = &p.port_far_fields {
            check_count("the port far fields", port_far_fields.len(), n, false)?;
            if n == 0 {
                return Err(Error::Invalid("a port far field has no ports".into()));
            }
            for ((port, beta), far_field) in d.ports.iter().zip(&p.beta).zip(port_far_fields) {
                if port.port != far_field.port {
                    return Err(Error::Invalid(format!("the far field for port {} is out of order", far_field.port)));
                }
                let propagates = port.resistance.is_some() || beta.is_some_and(|b| b[1] == 0.0);
                match (&far_field.far_field, propagates) {
                    (Some(_), false) => return Err(Error::Invalid(format!("port {} has a far field below cutoff", port.port))),
                    (None, true) => return Err(Error::Invalid(format!("port {} has no far field though its mode propagates", port.port))),
                    (Some(f), true) => check_far_field(f, &mut directions)?,
                    (None, false) => {}
                }
            }
        }
    }
    Ok(())
}
