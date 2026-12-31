//! The frame members of an opened design (SolidCraft's Frame Member feature, solidcraft#4003):
//! for each member, the sketch curve it runs along, its body, its profile as a beam section and
//! the directions the profile's axes take in the world, so that `mesh.line.generate` makes beam
//! elements of a frame drawn in SolidCraft with the sections and orientations it was drawn with.
//!
//! A member's profile becomes a beam section only where the section is exactly one of the beam
//! profiles FieldCraft computes in closed form, from the profile's own dimensions: a bar with
//! square corners (a rectangle), a round bar (a circle), a round tube (a pipe), a rectangular tube
//! with square corners (a box) and an I beam with no root radius. The others (rounded corners,
//! angles, channels, profiles drawn in a sketch) need the section solver's shear areas and are
//! left without a section, each with the reason, as is a member whose line is off its profile's
//! centroid (beam offsets are not supported yet) or whose profile turns along a curved line (a
//! section has one orientation). The member's elements are made either way.
//!
//! A member's section is read off the body SolidCraft built for it, not worked out again from the
//! feature's settings: SolidCraft turns a member by the feature's angle, its own Rotate step, its
//! group's angle and Auto's corner axes, and moves it by its anchor or `locate`, and the body is
//! where all of them meet. The body's surface points, seen along the member, must be exactly the
//! profile, centred on the line: the corners of a bar, a tube or an I beam (outside and inside),
//! the circle of a round bar or tube. The directions they are found in are the section's axes, the
//! profile's x (its width) the orientation, as a FieldCraft beam profile's local 1 is. A body that
//! does not show its profile so (off the line, cut along its length, an arc whose profile turns
//! along it) gives no section, and says why.
//!
//! Members are found by SolidCraft's member records (a member's line and body), and a body of the
//! feature with no record (an arc, which SolidCraft sweeps along its path) by the drawn curve of
//! the frame's sketch it lies along.

use std::collections::BTreeSet;

use serde::Serialize;
use solidcore_record::Vec3;
use solidcraft_doc::frame::{Anchor, MemberProfile, Profile, UpAxis};
use solidcraft_doc::{Document, FeatureKind};
use solidcraft_kernel::guard;

use crate::curves::Skipped;
use crate::{Design, Error, Result, SketchCurve};

/// Most frame member records a design may hold to be read.
pub const MAX_FRAME_MEMBERS: usize = 100_000;
/// How many chords a curved member's orientation is checked along.
const ORIENTATION_SAMPLES: usize = 16;
/// The profile's x along a curved member stays one direction when it is square to every chord to
/// within this (a cosine).
const SAME_AXIS: f64 = 1e-9; // unit-factors: a cosine, unitless
/// The profile's point on the line is its centroid when they are this close, relative to the
/// profile's size.
const CENTRED: f64 = 1e-9; // unit-factors: relative to the profile's size
/// A member's body is tessellated to within this to read its section, relative to the profile's
/// size (the points lie on the surface; this only sets how many there are round a curve).
const SECTION_SAG: f64 = 1e-3; // unit-factors: relative to the profile's size
/// A surface point lies on a profile's corner, outline or end plane to within this, relative to
/// the profile's size: far above the kernel's rounding, far below any real offset or cut.
const FIT: f64 = 1e-6; // unit-factors: relative to the profile's size
/// The station a curved member's direction is taken over at its start, relative to its length.
const TANGENT_STEP: f64 = 1e-8;
/// Most surface points of one frame's bodies read for their sections and lines; past it the other
/// members get no section, with why.
const MAX_SECTION_POINTS: usize = 2_000_000;
/// Most point-to-curve distances worked out to find the curves bodies without a record lie along.
const MAX_MATCH_WORK: u64 = 2_000_000;

/// The members of one Frame Member feature.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FrameMembers {
    /// The feature, by id and name.
    pub feature: u64,
    pub name: String,
    pub members: Vec<FrameMember>,
    /// Members that are not meshed (a member between two points, a continuous path), each with
    /// why: by its line, or by its body when it has no line.
    pub skipped: Vec<Skipped>,
}

/// One member: its body, the curve it runs along and its section.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FrameMember {
    /// The member's body in the design.
    pub body: String,
    /// The curve of the path sketch it runs along (its id there, `l3`).
    pub curve: SketchCurve,
    /// The profile's description (`Round Tube 60x4`, a standard size's name, or a sketch's name).
    pub profile: String,
    /// The section, in millimetres; `None` with [`FrameMember::unsectioned`] saying why.
    pub section: Option<MemberSection>,
    pub unsectioned: Option<String>,
    /// The profile's x (its width, the section's local 1) and y in the world, unit vectors: as
    /// the body shows them with a section, else as the feature's angle and up axis place them at
    /// the middle of the line.
    pub x_axis: [f64; 3],
    pub y_axis: [f64; 3],
}

/// A member's section as a FieldCraft beam profile, in millimetres: `width` along the profile's
/// x, `height` along its y.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum MemberSection {
    Rectangle { width: f64, height: f64 },
    Circle { radius: f64 },
    Pipe { radius: f64, thickness: f64 },
    I { height: f64, width: f64, web: f64, flange: f64 },
    Box { width: f64, height: f64, thickness: f64 },
}

impl MemberSection {
    /// The radius of the circle round the section's centre that holds it.
    fn reach(self) -> f64 {
        match self {
            MemberSection::Circle { radius } | MemberSection::Pipe { radius, .. } => radius,
            MemberSection::Rectangle { width, height } | MemberSection::Box { width, height, .. } | MemberSection::I { width, height, .. } => {
                libm::hypot(width, height) / 2.0
            }
        }
    }
}

impl Design {
    /// The Frame Member features of the design, in timeline order: id and name.
    pub fn frames(&self) -> Vec<(u64, String)> {
        let Some(history) = self.history.as_deref() else { return Vec::new() };
        history
            .doc
            .features
            .iter()
            .filter(|f| !f.suppressed && matches!(f.kind, FeatureKind::FrameMember { .. }))
            .map(|f| (f.id, f.name.clone()))
            .collect()
    }

    /// The curve ids each frame member's body may carry as an edge, across the design's frames,
    /// without reading a body: `mesh.line.generate` tags a member `{"body": body, "edge": id}` and
    /// its ends `id.start` and `id.end`. A recorded member has its own curve; a body with no record
    /// any free curve of its frame (which one is found from its surface when it is meshed). Empty
    /// past the cap on members, or when the design has no timeline.
    pub fn frame_member_curves(&self) -> std::collections::BTreeMap<String, BTreeSet<String>> {
        let mut out: std::collections::BTreeMap<String, BTreeSet<String>> = std::collections::BTreeMap::new();
        let Some(history) = self.history.as_deref() else { return out };
        if history.state.frame_members.len() > MAX_FRAME_MEMBERS {
            return out;
        }
        let Ok(sketches) = self.sketch_curves() else { return out };
        let renamed = history.renamed.as_slice();
        let own = |body: &str| renamed.iter().find(|(old, _)| old == body).map_or_else(|| body.to_string(), |(_, new)| new.clone());
        for (id, _) in self.frames() {
            let Ok(Some(read)) = guard("frame members", || Ok(read_frame(&history.doc, &history.state, &sketches, id))) else { continue };
            for (body, curve) in read.recorded {
                out.entry(own(&body)).or_default().insert(curve.id);
            }
            for body in &read.unrecorded {
                out.entry(own(body)).or_default().extend(read.free.iter().map(|c| c.id.clone()));
            }
        }
        out
    }

    /// The members of the Frame Member feature `frame` (its `F<id>`, else its name when no other
    /// frame has it), each with its section read off its body ([`FrameMembers`]); a member whose
    /// body a later feature removed is left out.
    pub fn frame_members(&self, frame: &str) -> Result<FrameMembers> {
        let history = self.history.as_deref().ok_or_else(|| Error::Invalid("the design has no feature timeline".into()))?;
        if history.state.frame_members.len() > MAX_FRAME_MEMBERS {
            return Err(Error::Invalid(format!(
                "the design has {} frame members; at most {MAX_FRAME_MEMBERS} are read",
                history.state.frame_members.len()
            )));
        }
        let shown: String = frame.chars().take(64).collect();
        let frames = self.frames();
        let id = match frames.iter().find(|(id, _)| format!("F{id}") == frame) {
            Some((id, _)) => *id,
            None => match frames.iter().filter(|(_, n)| n == frame).map(|(id, _)| *id).collect::<Vec<_>>().as_slice() {
                [id] => *id,
                [] => return Err(Error::Invalid(format!("the design has no frame member feature `{shown}` (geometry.features lists them)"))),
                more => return Err(Error::Invalid(format!("{} frame member features are named `{shown}`: give one by its F<id>", more.len()))),
            },
        };
        let sketches = self.sketch_curves()?;
        let read = guard("frame members", || Ok(read_frame(&history.doc, &history.state, &sketches, id)))
            .map_err(Error::from)?
            .ok_or_else(|| Error::Invalid(format!("the design has no frame member feature `{shown}`")))?;
        self.place(read)
    }

    /// The members of `read` with their sections read off their bodies, and its bodies without a
    /// record matched to the curves they lie along.
    fn place(&self, read: Read) -> Result<FrameMembers> {
        let Read { feature, name, mut skipped, recorded, unrecorded, free, continuous, section, description, why, span, turn, up } = read;
        // SolidCraft's records name the bodies as it does; the design may have renamed them (the
        // members of one feature are pieces of a split to it, numbered by position here).
        let renamed = self.history.as_deref().map_or(&[][..], |h| h.renamed.as_slice());
        let own = |body: &str| renamed.iter().find(|(old, _)| old == body).map_or_else(|| body.to_string(), |(_, new)| new.clone());
        let recorded: Vec<(String, SketchCurve)> = recorded.into_iter().map(|(body, curve)| (own(&body), curve)).collect();
        let unrecorded: Vec<String> = unrecorded.iter().map(|body| own(body.as_str())).collect();
        for s in &mut skipped {
            s.curve = own(&s.curve);
        }
        // An angle that does not evaluate turns no member: each is left out with why, not meshed
        // as if unturned.
        let turn = match turn {
            Ok(turn) => turn,
            Err(why) => {
                for body in recorded.iter().map(|(body, _)| body).chain(&unrecorded) {
                    skip(&mut skipped, body, why.clone());
                }
                return Ok(FrameMembers { feature, name, members: Vec::new(), skipped });
            }
        };
        let mut budget = MAX_SECTION_POINTS;
        let mut points_of = |body: &str, reach: f64| -> Result<Option<Vec<[f64; 3]>>> {
            let Some(shape) = self.bodies.iter().find(|b| b.name == body) else { return Ok(None) };
            if budget == 0 {
                return Ok(None);
            }
            let mesh = shape.tessellate((reach * SECTION_SAG).max(f64::MIN_POSITIVE))?;
            if mesh.positions.len() > budget {
                budget = 0;
                return Ok(None);
            }
            budget -= mesh.positions.len();
            Ok(Some(mesh.positions))
        };
        let reach = section.map(MemberSection::reach);
        // The arc a body without a record lies along is found by the profile's size whether or
        // not the profile becomes a section: an unsectioned arc is still meshed.
        let path_reach = reach.or(span);
        let mut members: Vec<(String, SketchCurve, Option<Vec<[f64; 3]>>)> = Vec::new();
        for (body, curve) in recorded {
            let points = match reach {
                Some(r) => points_of(&body, r)?,
                None => None,
            };
            members.push((body, curve, points));
        }
        // A body with no record lies along the free curve all its surface is within the
        // profile's reach of, ends included. Every body's candidates are found first; then, in
        // passes, a body left with one candidate takes it and that curve leaves the others', until
        // nothing changes, so the outcome does not depend on the bodies' order.
        let mut work = 0u64;
        let mut open: Vec<(String, Vec<[f64; 3]>, Vec<usize>)> = Vec::new();
        for body in unrecorded {
            let why = if continuous {
                Some("a continuous path is not meshed yet".to_string())
            } else if let Some(r) = path_reach {
                match points_of(&body, r)? {
                    None => Some("its body could not be read (it is not in the design, or past the cap on points read)".into()),
                    Some(points) => match along(&points, &free, r, &mut work)? {
                        Ok(candidates) => {
                            open.push((body.clone(), points, candidates));
                            None
                        }
                        Err(why) => Some(why),
                    },
                }
            } else {
                Some("its line cannot be found without a profile FieldCraft can read".into())
            };
            if let Some(why) = why {
                skip(&mut skipped, &body, why);
            }
        }
        // The body (by its place in `open`) each curve went to.
        let mut owner: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
        // Each pass gives one curve at least, or stops.
        for _ in 0..=open.len() {
            let before = owner.len();
            for (bi, (_, _, candidates)) in open.iter_mut().enumerate() {
                candidates.retain(|ci| owner.get(ci).is_none_or(|o| *o == bi));
                if let [ci] = candidates.as_slice() {
                    owner.entry(*ci).or_insert(bi);
                }
            }
            if owner.len() == before {
                break;
            }
        }
        let mut assigned: Vec<(String, usize, Vec<[f64; 3]>)> = Vec::new();
        for (bi, (body, points, mut candidates)) in open.into_iter().enumerate() {
            let any = !candidates.is_empty();
            candidates.retain(|ci| owner.get(ci).is_none_or(|o| *o == bi));
            match candidates.as_slice() {
                [ci] if owner.get(ci) == Some(&bi) => assigned.push((body, *ci, points)),
                [] if any => skip(&mut skipped, &body, "it lies along a drawn curve another of the frame's bodies lies along too".into()),
                [] => skip(&mut skipped, &body, "it lies along no drawn curve of the frame's sketch (a continuous path is not meshed yet)".into()),
                _ => skip(&mut skipped, &body, "it lies along more than one drawn curve of the frame's sketch".into()),
            }
        }
        for (body, ci, points) in assigned {
            if let Some(curve) = free.get(ci) {
                members.push((body, curve.clone(), Some(points)));
            }
        }
        let mut out = FrameMembers { feature, name, members: Vec::with_capacity(members.len()), skipped };
        for (body, curve, points) in members {
            let Some((x, y)) = axes_along(&curve, turn, up) else {
                skip(&mut out.skipped, &curve.id, "the profile's directions along the member cannot be worked out".into());
                continue;
            };
            let placed = match (section, &why) {
                (_, Some(why)) => Err(why.clone()),
                (None, None) => Err("the profile has no section".to_string()),
                (Some(sec), None) => match points {
                    None => Err("its body could not be read (it is not in the design, or past the cap on points read)".to_string()),
                    Some(points) => fitted(sec, &curve, &points, turn, up)?,
                },
            };
            let (section, unsectioned, x, y) = match placed {
                Ok((x, y)) => (section, None, x, y),
                Err(why) => (None, Some(why), x, y),
            };
            out.members.push(FrameMember { body, curve, profile: description.clone(), section, unsectioned, x_axis: x, y_axis: y });
        }
        Ok(out)
    }
}

fn skip(skipped: &mut Vec<Skipped>, curve: &str, why: String) {
    skipped.push(Skipped { curve: curve.to_string(), why });
}

/// What the feature says of its members, read from the timeline (no body is looked at).
struct Read {
    feature: u64,
    name: String,
    skipped: Vec<Skipped>,
    /// Members SolidCraft recorded: body and line.
    recorded: Vec<(String, SketchCurve)>,
    /// The feature's bodies with no record (arcs, swept along their paths), and the drawn curves
    /// of its sketch no record claims.
    unrecorded: Vec<String>,
    free: Vec<SketchCurve>,
    continuous: bool,
    section: Option<MemberSection>,
    description: String,
    why: Option<String>,
    /// The profile's diagonal, mm: the farthest a member's body lies from its line, however the
    /// profile sits on it (finds an unsectioned arc's path).
    span: Option<f64>,
    /// The feature's angle, or why it cannot be evaluated (every member is then left out).
    turn: std::result::Result<f64, String>,
    up: UpAxis,
}

fn read_frame(doc: &Document, st: &solidcraft_doc::ModelState, sketches: &[crate::SketchCurves], id: u64) -> Option<Read> {
    let f = doc.features.iter().find(|f| f.id == id && !f.suppressed)?;
    let FeatureKind::FrameMember { path_sketch, profile, anchor, locate, angle, up, continuous, .. } = &f.kind else { return None };
    let (vals, _) = doc.param_values();
    // The feature's angle sets the axes an unsectioned member reports; a sectioned member's are
    // read off its body.
    let turn = match angle.as_ref().map(|e| Document::eval_in(&vals, e, solidcraft_doc::expr::Kind::Angle)) {
        None => Ok(0.0),
        Some(Ok(t)) => Ok(t),
        Some(Err(e)) => Err(format!("the feature's angle cannot be evaluated ({e}), so the profile's directions are not known")),
    };
    let path = path_sketch.as_ref().and_then(|id| sketches.iter().find(|s| s.sketch == id.0));
    let (section, description, why, span) = section_of(profile, *anchor, *locate, &vals);
    // The members this feature made whose bodies are still its own, each once.
    let mut seen: BTreeSet<&str> = BTreeSet::new();
    let (mut recorded, mut skipped) = (Vec::new(), Vec::new());
    // A member another one overlapping it split is recorded as its line (the first body) and as
    // `line>other` (the rest): neither body spans the whole line, so neither is meshed on it.
    let split: BTreeSet<&str> =
        st.frame_members.iter().filter(|r| r.feature == id).filter_map(|r| r.line.split_once('>').map(|(line, _)| line)).collect();
    for r in st.frame_members.iter().filter(|r| r.feature == id) {
        let current = st.frame_member(&r.body).is_some_and(|m| m.feature == r.feature && m.line == r.line);
        if !current || !seen.insert(r.body.as_str()) {
            continue;
        }
        let line = r.line.split_once('>').map_or(r.line.as_str(), |(line, _)| line);
        if split.contains(line) {
            skip(&mut skipped, &r.body, format!("an overlapping member split it from its line `{line}`; split members are not meshed yet"));
            continue;
        }
        match path.and_then(|p| p.curves.iter().find(|c| c.id == r.line)) {
            Some(curve) => recorded.push((r.body.clone(), curve.clone())),
            None => {
                let why = if solidcraft_doc::frame::parse_pair_id(&r.line).is_some() {
                    "a member between two points is not meshed yet; draw its line in the sketch".to_string()
                } else {
                    format!("its path `{}` is not a drawn curve of the frame's sketch (a continuous path is not meshed yet)", r.line)
                };
                skip(&mut skipped, &r.line, why);
            }
        }
    }
    let claimed: BTreeSet<&str> = recorded.iter().map(|(_, c): &(String, SketchCurve)| c.id.as_str()).collect();
    // A body with no record is swept along a curved path (an arc): a straight curve no record
    // claims (a line between a point pair's points, which SolidCraft builds as its own member) is
    // never its path.
    let free = path
        .map(|p| {
            p.curves
                .iter()
                .filter(|c| !claimed.contains(c.id.as_str()) && !c.pieces.iter().all(|piece| matches!(piece, crate::Piece::Line { .. })))
                .cloned()
                .collect()
        })
        .unwrap_or_default();
    let unrecorded = st.bodies.iter().filter(|b| b.feature == id && !seen.contains(b.name.as_str())).map(|b| b.name.clone()).collect();
    Some(Read {
        feature: f.id,
        name: f.name.clone(),
        skipped,
        recorded,
        unrecorded,
        free,
        continuous: *continuous,
        section,
        description,
        why,
        span,
        turn,
        up: *up,
    })
}

/// The curves of `free` that `points` (a body's surface) lie along: every point within `reach`
/// of it and both its ends within `reach` of a point; or why the search stopped. Charges `work`,
/// the end scans too, before it does it.
fn along(points: &[[f64; 3]], free: &[SketchCurve], reach: f64, work: &mut u64) -> Result<std::result::Result<Vec<usize>, String>> {
    let lim = reach * (1.0 + FIT);
    let mut found = Vec::new();
    'curves: for (ci, c) in free.iter().enumerate() {
        *work = work.saturating_add(2 * points.len() as u64);
        if *work > MAX_MATCH_WORK {
            return Ok(Err("finding its line passed the cap on the work done".into()));
        }
        let near_end = |e: [f64; 3]| points.iter().any(|p| dist(*p, e) <= lim);
        if !(near_end(c.point_at(0.0)?) && near_end(c.point_at(c.length)?)) {
            continue;
        }
        for p in points {
            *work = work.saturating_add(c.pieces.len() as u64);
            if *work > MAX_MATCH_WORK {
                return Ok(Err("finding its line passed the cap on the work done".into()));
            }
            if c.closest(*p)?.1 > lim {
                continue 'curves;
            }
        }
        found.push(ci);
    }
    Ok(Ok(found))
}

/// The axes `section` lies along in the body whose surface is `points`, seen along `curve` at its
/// start: the directions in which the points are exactly the profile centred on the line (its
/// corners, inside and out, found, and nothing outside it), and on a curved member the one that
/// stays square to the curve. `Err` with why when no direction fits.
fn fitted(
    section: MemberSection,
    curve: &SketchCurve,
    points: &[[f64; 3]],
    turn: f64,
    up: UpAxis,
) -> Result<std::result::Result<([f64; 3], [f64; 3]), String>> {
    let straight = curve.pieces.iter().all(|p| matches!(p, crate::Piece::Line { .. }));
    let a = curve.point_at(0.0)?;
    let ahead = if straight { curve.point_at(curve.length)? } else { curve.point_at(curve.length * TANGENT_STEP)? };
    let Some(t) = unit(sub(ahead, a)) else { return Ok(Err("the member's line has no direction".into())) };
    let Some((x0, y0)) = solidcraft_doc::frame::member_axes(v3(t), turn, up).map(|(x, y)| (arr(x), arr(y))) else {
        return Ok(Err("the member's line has no direction".into()));
    };
    let reach = section.reach();
    let tol = FIT * reach;
    // The points in the plane square to the line, in (x0, y0): all of a straight member's (its
    // sides run along the line), the start face's of a curved one.
    let flat: Vec<[f64; 2]> = points
        .iter()
        .map(|p| sub(*p, a))
        .filter(|d| straight || (dot(*d, t).abs() <= tol && dot(*d, *d).sqrt() <= reach + tol))
        .map(|d| [dot(d, x0), dot(d, y0)])
        .collect();
    let off = "its body is not the profile centred on its line (it is off the line, or cut along its length), and beam offsets are not supported yet (#1306)";
    if flat.len() < 3 {
        return Ok(Err("its body shows too little of its profile to read its section".into()));
    }
    let r = |q: &[f64; 2]| libm::hypot(q[0], q[1]);
    if flat.iter().any(|q| r(q) > reach + tol) {
        return Ok(Err(off.into()));
    }
    let steady = |x: [f64; 3]| {
        straight
            || curve.points(ORIENTATION_SAMPLES).is_ok_and(|ps| {
                ps.windows(2).all(|w| match w {
                    [p, q] => unit(sub(*q, *p)).is_some_and(|c| dot(x, c).abs() <= SAME_AXIS),
                    _ => false,
                })
            })
    };
    let world = |th: f64| {
        let (sn, cs) = (libm::sin(th), libm::cos(th));
        let x = [cs * x0[0] + sn * y0[0], cs * x0[1] + sn * y0[1], cs * x0[2] + sn * y0[2]];
        let y = [cs * y0[0] - sn * x0[0], cs * y0[1] - sn * x0[1], cs * y0[2] - sn * x0[2]];
        (x, y)
    };
    let (w, h, inner) = match section {
        MemberSection::Circle { .. } | MemberSection::Pipe { .. } => {
            // Round: the outline reached, and a tube's bore empty.
            let bore = match section {
                MemberSection::Pipe { radius, thickness } => radius - thickness,
                _ => 0.0,
            };
            let fits = flat.iter().any(|q| r(q) >= reach - tol) && flat.iter().all(|q| r(q) >= bore - tol);
            return Ok(if fits { Ok((x0, y0)) } else { Err(off.into()) });
        }
        MemberSection::Rectangle { width, height } => (width, height, Vec::new()),
        MemberSection::Box { width, height, thickness } => (width, height, corners(width - 2.0 * thickness, height - 2.0 * thickness)),
        MemberSection::I { height, width, web, flange } => (width, height, corners(web, height - 2.0 * flange)),
    };
    // A corner of the outline seen at angle phi is one of its four, whose own angles are ±alpha
    // and pi ± alpha: each gives the turn of the profile's x from x0 to try.
    let Some(first) = flat.iter().find(|q| (r(q) - reach).abs() <= tol) else { return Ok(Err(off.into())) };
    let phi = libm::atan2(first[1], first[0]);
    let alpha = libm::atan2(h, w);
    let wanted: Vec<[f64; 2]> = corners(w, h).into_iter().chain(inner).collect();
    let mut turned_along = false;
    for kappa in [alpha, std::f64::consts::PI - alpha, std::f64::consts::PI + alpha, -alpha] {
        let th = phi - kappa;
        let (sn, cs) = (libm::sin(th), libm::cos(th));
        let local: Vec<[f64; 2]> = flat.iter().map(|q| [cs * q[0] + sn * q[1], cs * q[1] - sn * q[0]]).collect();
        let inside = local.iter().all(|q| q[0].abs() <= w / 2.0 + tol && q[1].abs() <= h / 2.0 + tol);
        let shown = wanted.iter().all(|c| local.iter().any(|q| libm::hypot(q[0] - c[0], q[1] - c[1]) <= tol));
        if !(inside && shown) {
            continue;
        }
        let (x, y) = world(th);
        if steady(x) {
            return Ok(Ok((x, y)));
        }
        turned_along = true;
    }
    Ok(Err(if turned_along { "the profile turns along the curved member, and a section has one orientation (#1549)".into() } else { off.into() }))
}

/// The four corners of a `w` × `h` rectangle centred on the origin.
fn corners(w: f64, h: f64) -> Vec<[f64; 2]> {
    let (u, v) = (w / 2.0, h / 2.0);
    vec![[u, v], [-u, v], [-u, -v], [u, -v]]
}

/// The profile's section in millimetres and its description, or why it has none.
fn section_of(
    profile: &MemberProfile,
    anchor: Anchor,
    locate: Option<[f64; 2]>,
    vals: &std::collections::BTreeMap<String, solidcraft_doc::expr::Value>,
) -> (Option<MemberSection>, String, Option<String>, Option<f64>) {
    let spec = match profile {
        MemberProfile::Library { profile } => profile,
        MemberProfile::Sketch { .. } => {
            return (
                None,
                "a sketch profile".into(),
                Some("a profile drawn in a sketch needs the section solver's shear areas (#1306)".into()),
                None,
            );
        }
        MemberProfile::Custom { label, .. } => {
            return (
                None,
                format!("a custom profile ({label})"),
                Some("an imported custom profile needs the section solver's shear areas (#1306)".into()),
                None,
            );
        }
    };
    let p = match spec.resolve(|_, e, k| Document::eval_in(vals, e, k)) {
        Ok(p) => p,
        Err(e) => return (None, spec.kind.clone(), Some(format!("the profile cannot be worked out: {e}")), None),
    };
    let description = spec.size.clone().unwrap_or_else(|| p.description());
    let square = |r: Option<f64>| r.is_some_and(|r| r == 0.0);
    let rounded = || Some("its rounded corners need the section solver's shear areas (#1306)".to_string());
    let (section, why) = match p.clone() {
        Profile::Bar { width, height, corner_radius } if corner_radius.is_none_or(|r| r == 0.0) => {
            (Some(MemberSection::Rectangle { width, height }), None)
        }
        Profile::Bar { .. } => (None, rounded()),
        Profile::RoundBar { diameter } => (Some(MemberSection::Circle { radius: diameter / 2.0 }), None),
        Profile::RoundTube { diameter, wall } => (Some(MemberSection::Pipe { radius: diameter / 2.0, thickness: wall }), None),
        Profile::RectTube { width, height, wall, outer_radius, inner_radius } if square(outer_radius) && inner_radius.is_none_or(|r| r == 0.0) => {
            (Some(MemberSection::Box { width, height, thickness: wall }), None)
        }
        Profile::RectTube { .. } => (None, rounded()),
        Profile::IBeam { height, width, web, flange, root_radius } if square(root_radius) => {
            (Some(MemberSection::I { height, width, web, flange }), None)
        }
        Profile::IBeam { .. } => (None, rounded()),
        Profile::Angle { .. } | Profile::Channel { .. } => {
            (None, Some(format!("{} sections are not symmetric; they need the section solver (#1306)", p.kind())))
        }
    };
    // Every profile mapped is doubly symmetric about its bounding box's centre, its centroid.
    let (w, h) = p.size();
    // SolidCraft puts the profile's point origin + locate on the line (`frame::located_point`),
    // and an anchor's point otherwise (`frame::anchor_point`), in coordinates centred on the
    // profile's bounding box: `Origin` is that centre, whatever point `locate` measures from.
    let o = p.origin();
    let centred = |x: f64, y: f64| libm::hypot(x, y) <= CENTRED * w.max(h);
    let off = match (locate, anchor) {
        (Some([x, y]), _) => !centred(o.x + x, o.y + y),
        (None, Anchor::Center | Anchor::Centroid | Anchor::Origin) => false,
        (None, _) => true,
    };
    let why = why.or_else(|| off.then(|| "the line is off the profile's centroid, and beam offsets are not supported yet (#1306)".to_string()));
    // However the profile sits on the line, its body lies within the profile's diagonal of it:
    // enough to find the curve an unsectioned body lies along.
    let span = libm::hypot(w, h);
    (section.filter(|_| why.is_none()), description, why, (span.is_finite() && span > 0.0).then_some(span))
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a` as a unit vector; `None` for no direction.
fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(a, a).sqrt();
    (n > 0.0 && n.is_finite()).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

/// The profile's x and y at the middle of `curve`, as [`solidcraft_doc::frame::member_axes`]
/// gives them for its direction there (a straight member's whole line).
fn axes_along(curve: &SketchCurve, turn: f64, up: UpAxis) -> Option<([f64; 3], [f64; 3])> {
    let d = if curve.pieces.iter().all(|p| matches!(p, crate::Piece::Line { .. })) {
        sub(curve.point_at(curve.length).ok()?, curve.point_at(0.0).ok()?)
    } else {
        let s = curve.length / 2.0;
        let step = curve.length * TANGENT_STEP;
        sub(curve.point_at(s + step).ok()?, curve.point_at(s - step).ok()?)
    };
    let (x, y) = solidcraft_doc::frame::member_axes(v3(d), turn, up)?;
    Some((arr(x), arr(y)))
}
