//! The `harmonic` kind: a steady-state response at a set of frequencies, over the step's nodes.
//!
//! The frame set `frames` holds one frame per frequency: the complex displacement (and rotation, when a frame has one)
//! over the nodes, with the frequency as its axis. The table `frames` holds one row per frame: the rotation flag and
//! the complex motion of each reference point (re[6] then im[6]). A frame with no rotation holds NaN rows in the
//! rotation frames, and its `rotation_present` flag tells the two apart.

use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::harmonic::{HarmonicFrame, HarmonicResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{ascending, check_count, flat, frame_count, frame_of, head_value, ragged, ragged_offsets, read_head, records};
use crate::rstore::{Encoding, FrameData, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const KIND: &str = "harmonic";
pub const SCHEMA: u32 = 1;

/// The frame set of the frames, and its axis (the frequency of each frame).
const FRAMES: &str = "frames";
const FREQUENCY_AXIS: &str = "frequency";

/// The head: the step's name and the stats.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    stats: Stats,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &HarmonicResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &HarmonicResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    w.labels(store, "nodes", &r.nodes)?;
    if !r.reference_points.is_empty() {
        let names: Vec<String> = r.reference_points.iter().map(|(name, _)| name.clone()).collect();
        let labels: Vec<u32> = r.reference_points.iter().map(|(_, label)| *label).collect();
        w.column_u32(store, "reference_points", "label", &labels)?;
        w.strings(store, "tables/reference_points/name", &names)?;
    }
    let frames = if r.frames.is_empty() { Vec::new() } else { vec![(FRAMES.to_string(), write_frames(store, w, &r.nodes, &r.frames, enc)?)] };
    w.strings(store, "warnings", &r.warnings)?;
    let head = Head { step: r.step.clone(), stats: r.stats.clone() };
    Ok((head_value(&head, "the harmonic head")?, frames))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<HarmonicResult> {
    let head: Head = read_head(r, "the harmonic head")?;
    let nodes = r.labels("nodes")?;
    let labels = r.column_u32("reference_points", "label")?;
    let names = r.strings("tables/reference_points/name")?;
    check_count("the reference point names", names.len(), labels.len(), false)?;
    let reference_points: Vec<(String, u32)> = names.into_iter().zip(labels).collect();

    let count = frame_count(r, FRAMES)?;
    let frequencies = r.axis(FRAMES)?;
    let rotation_present = r.column_bool("frames", "rotation_present")?;
    check_count("the rotation flags", rotation_present.len(), count, false)?;
    let motion = ragged::<_, 12>(r, "tables/frames/point_motion", count)?;

    let n = nodes.len();
    let displacement = if count == 0 { (Vec::new(), Vec::new()) } else { r.frames_c128(FRAMES, "displacement")? };
    let rotation = if rotation_present.contains(&true) { r.frames_c128(FRAMES, "rotation")? } else { (Vec::new(), Vec::new()) };
    let frames = frequencies
        .into_iter()
        .zip(&rotation_present)
        .zip(motion)
        .enumerate()
        .map(|(k, ((frequency, present), motion))| {
            let rotation = if *present { complex_records::<3>(&rotation, k, n)? } else { (Vec::new(), Vec::new()) };
            read_frame(frequency, complex_records::<3>(&displacement, k, n)?, rotation, &reference_points, motion)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(HarmonicResult { step: head.step, nodes, reference_points, frames, stats: head.stats, warnings: r.strings("warnings")? })
}

/// Writes the frame set and the frame table; returns the durable frame count.
fn write_frames<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, nodes: &[u32], frames: &[HarmonicFrame], enc: Encoding) -> Result<u64> {
    let n = nodes.len();
    let any_rotation = frames.iter().any(|f| !f.rotation.is_empty());
    let rotation_present: Vec<bool> = frames.iter().map(|f| !f.rotation.is_empty()).collect();
    let mut set = w.frames(store, FRAMES, FREQUENCY_AXIS, frames.len() as u64)?;
    set.declare(store, "displacement", DataType::C128, "nodes", 3, Some("length"), enc)?;
    if any_rotation {
        set.declare(store, "rotation", DataType::C128, "nodes", 3, Some("angle"), enc)?;
    }
    for frame in frames {
        let (re, im) = (flat(&frame.displacement), flat(&frame.displacement_imag));
        if any_rotation {
            let (rotation_re, rotation_im) = if frame.rotation.is_empty() {
                (vec![f64::NAN; 3 * n], vec![f64::NAN; 3 * n])
            } else {
                (flat(&frame.rotation), flat(&frame.rotation_imag))
            };
            let fields = [FrameData::C128 { re: &re, im: &im }, FrameData::C128 { re: &rotation_re, im: &rotation_im }];
            set.push(store, frame.frequency, &fields)?;
        } else {
            set.push(store, frame.frequency, &[FrameData::C128 { re: &re, im: &im }])?;
        }
    }
    let durable = set.finish(store)?;

    w.column_bool(store, "frames", "rotation_present", &rotation_present)?;
    let at = ragged_offsets(frames.iter().map(|f| f.point_motion.len()))?;
    let motion: Vec<f64> = frames
        .iter()
        .flat_map(|f| f.point_motion.iter().zip(&f.point_motion_imag).flat_map(|(re, im)| re.iter().chain(im.iter()).copied()))
        .collect();
    w.ragged_f64(store, "tables/frames/point_motion", 12, &at, &motion)?;
    Ok(durable)
}

/// One frame read back from its frequency, its complex displacement and rotation records, and its point motion.
fn read_frame(
    frequency: f64,
    (displacement, displacement_imag): (Vec<[f64; 3]>, Vec<[f64; 3]>),
    (rotation, rotation_imag): (Vec<[f64; 3]>, Vec<[f64; 3]>),
    reference_points: &[(String, u32)],
    motion: Vec<[f64; 12]>,
) -> Result<HarmonicFrame> {
    if !(frequency.is_finite() && frequency > 0.0) {
        return Err(Error::Invalid(format!("a frame's frequency {frequency} is not a positive number")));
    }
    check_count("a frame's point motion", motion.len(), reference_points.len(), false)?;
    let (point_motion, point_motion_imag) = motion.into_iter().map(motion_of).unzip();
    Ok(HarmonicFrame { frequency, displacement, displacement_imag, rotation, rotation_imag, point_motion, point_motion_imag })
}

/// The real and imaginary records of frame `frame` of a complex field read whole, over `n` nodes.
fn complex_records<const K: usize>((re, im): &(Vec<f64>, Vec<f64>), frame: usize, n: usize) -> Result<(Vec<[f64; K]>, Vec<[f64; K]>)> {
    let len = n.checked_mul(K).ok_or_else(|| Error::Limit("a frame is too large".into()))?;
    Ok((records::<K>(frame_of(re, frame, len)?)?, records::<K>(frame_of(im, frame, len)?)?))
}

/// A reference point's motion as stored: its real six components, then its imaginary six.
fn motion_of(v: [f64; 12]) -> ([f64; 6], [f64; 6]) {
    let [r0, r1, r2, r3, r4, r5, i0, i1, i2, i3, i4, i5] = v;
    ([r0, r1, r2, r3, r4, r5], [i0, i1, i2, i3, i4, i5])
}

/// A harmonic result is checked for what reading it relies on: ascending nodes, positive frequencies, and arrays of the
/// lengths of the nodes and reference points they follow.
pub fn check(h: &HarmonicResult) -> Result<()> {
    if !ascending(&h.nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    let (n, points) = (h.nodes.len(), h.reference_points.len());
    for f in &h.frames {
        if !(f.frequency.is_finite() && f.frequency > 0.0) {
            return Err(Error::Invalid(format!("a frame's frequency {} is not a positive number", f.frequency)));
        }
        check_count("a frame's displacement", f.displacement.len(), n, false)?;
        check_count("a frame's imaginary displacement", f.displacement_imag.len(), n, false)?;
        check_count("a frame's rotation", f.rotation.len(), n, true)?;
        check_count("a frame's imaginary rotation", f.rotation_imag.len(), n, true)?;
        if f.rotation.len() != f.rotation_imag.len() {
            return Err(Error::Invalid("a frame's real and imaginary rotations differ in length".into()));
        }
        check_count("a frame's point motion", f.point_motion.len(), points, false)?;
        check_count("a frame's imaginary point motion", f.point_motion_imag.len(), points, false)?;
    }
    Ok(())
}
