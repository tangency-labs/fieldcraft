//! `results.beam.diagram`: the section forces of beams along the members they make.
//!
//! **Members.** The chosen beam elements are joined into members wherever exactly two of them meet
//! at a node; a member ends where one, or three or more, do. A member runs in the direction
//! (node 1 to node 2) of its lowest-labelled element, and elements numbered the other way are
//! read from their other end, so a diagram does not change sign with the mesh.
//!
//! **Signs.** As the beam elements' ([`fieldcraft_fem::beam`]): the forces and moments that act on
//! the cut whose outward normal points along the member, in the section's axes: N positive in
//! tension; V_y, V_z along y and z; T, M_y, M_z about x, y and z by the right-hand rule. So
//! σ = N/A + M_y z/I_y − M_z y/I_z, M_y′ = V_z and M_z′ = −V_y.
//!
//! **Between the nodes** of a two-node beam the diagrams follow from equilibrium under its uniform
//! load ([`fieldcraft_fem::beam::BeamForces::along`]): exact, not interpolated. Three-node beams
//! give their end values.
//!
//! **Curves** of straight beams are cut square to the curve, not to each chord
//! ([`fieldcraft_model::beam_joints`]): either side of a node that carries nothing the forces are then the same, and
//! an arc's torque does not jump at each of its elements. Between an element's two cuts the section turns evenly.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::beam::BeamForces;
use fieldcraft_fem::frame::Axes;
use fieldcraft_model::{BeamProfile, Model, SectionKind};
use fieldcraft_solver::BeamResult;
use serde_json::{Value, json};

use super::results::{Cell, Table, Want, step_for};
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most points a reply holds, over all members.
const MAX_POINTS: usize = 200_000;
/// Stations per element: at least its ends.
const STATIONS: std::ops::RangeInclusive<usize> = 2..=101;
const DEFAULT_STATIONS: usize = 5;
/// Most element labels `elements` lists.
const MAX_ELEMENTS: usize = 10_000;
/// The six section forces, in the order of [`BeamForces::ends`].
const NAMES: [&str; 6] = ["N", "V_y", "V_z", "T", "M_y", "M_z"];

pub const DIAGRAM: CommandSpec = CommandSpec {
    id: "results.beam.diagram",
    label: "Beam Forces",
    params: r#"{"step": "Load", "elements": [1, 2, 3] | "set": "girder" (default every beam), "stations": 5, "path": "girder.csv"} — axial force N, shears V_y and V_z, torque T and bending moments M_y and M_z along the members the beam elements make (static steps). Elements join into a member where exactly two of the chosen ones meet at a node; it runs in the direction of its lowest-labelled element. Signs: the forces on the cut whose outward normal points along the member, in the section's axes `axes` (x along it, y the profile's width direction, z its height direction): N positive in tension, σ = N/A + M_y z/I_y − M_z y/I_z, and on a straight member with one direction of its axes dM_y/dx = V_z, dM_z/dx = −V_y. Each member lists its `elements`, the labels of its two end nodes, `length`, and per point `s` (the distance along it), `element` and the six forces: at `stations` points per element (2 to 101, both ends included, so a point load's jump shows as two values at one `s`), and where a bending moment peaks between them. `extremes` gives each force's `min` and `max` with `s` and `element`. Between nodes the values follow from equilibrium under the element's uniform load, exactly; three-node beams give their ends only. Where one element continues another at a turn of up to 15° (an arc of two-node beams), both are cut square to the curve there, so the forces jump only under a load or at a joint. `axes_turn` says that the axes change along the member (a bend or a turned section): the forces are in the section's own at that point, and `axes` are those at the start. `path` also writes a CSV file, a row per point: member,element,s,x,y,z,N,V_y,V_z,T,M_y,M_z"#,
    form: Some(super::forms::RESULTS_BEAM_DIAGRAM),
    kind: CommandKind::Session,
    requires: &[crate::requirement::Requirement::Result],
    run: diagram,
};

pub const SHOW: CommandSpec = CommandSpec {
    id: "results.beam.show",
    label: "Beam Diagrams",
    params: r#"{"step": "Load", "quantity": "M_y" (N, V_y, V_z, T, M_y, M_z, von_mises, stress, utilisation, or "none" to stop), "set": "girders" (default every beam; null for every beam again), "diagram": true, "members": false, "labels": true, "size": 0.1, "bands": 12, "smooth": false, "range": {"min"?: 0, "max"?: 200} | "auto"} — draws a static step's section forces on its beams, in place of a contour: `diagram` the curve along each member, `members` the members themselves in the legend's colours (grey without it), `labels` each member's largest and smallest value (in the window the largest first, as far as there is room: zoom in for more). Values and signs are results.beam.diagram's. Bending moments are drawn on the side they pull on (M_y > 0 towards the section's +z, M_z > 0 towards −y), the others towards +z (V_y: +y) where positive. `von_mises` colours the sections' surfaces by von Mises' stress from all six section forces, each point of the profile by its own value, `utilisation` by it over the yield strength (at its largest one over results.beam.stress's safety factor) and `stress` by the normal stress from axial force and bending alone, which the legend says; they have no diagram. `size` is the height of the largest value as a share of the model's size (0.01 to 1, default 0.1). What is left out stays as shown. results.contour shows a field again; `smooth` true lets the colours run into each other instead of drawing bands (the same values); `range` limits a stress's legend: what is above `max` is drawn in the over colour, what is below `min` in the lowest, each end following the values when left out or "auto", and another quantity starts without one"#,
    form: Some(super::forms::RESULTS_BEAM_SHOW),
    kind: CommandKind::Session,
    requires: &[crate::requirement::Requirement::Result],
    run: show,
};

/// One element of a member, read in the member's direction.
pub(crate) struct Part<'a> {
    pub(crate) beam: &'a BeamResult,
    /// Its end nodes, first the one the member meets first.
    pub(crate) ends: [u32; 2],
    /// Read from the element's second node.
    pub(crate) reversed: bool,
    /// How the cuts at its ends turn from its own section, where the member curves on.
    turns: [[f64; 3]; 2],
    /// (y, z) of the shear centre, which the torque is about, in the axes of [`Part::forces`].
    shear_centre: [f64; 2],
}

/// The section forces along an element, on cuts square to the member.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Cuts {
    forces: BeamForces,
    length: f64,
    turns: [[f64; 3]; 2],
    shear_centre: [f64; 2],
}

impl Cuts {
    /// Whether the cuts turn along the element.
    pub(crate) fn turn(&self) -> bool {
        self.turns != [[0.0; 3]; 2]
    }

    /// The element's own axes, those the cuts turn from: of the nearer end, where a three-node beam has two.
    fn own(&self, t: f64) -> Axes {
        self.forces.axes[usize::from(t > 0.5)]
    }

    /// The section's axes at the fraction `t`.
    pub(crate) fn axes(&self, t: f64) -> Axes {
        if !self.turn() {
            return self.own(t);
        }
        let [a, b] = self.turns;
        let turn = [0, 1, 2].map(|k| a[k] * (1.0 - t) + b[k] * t);
        self.own(t).map(|v| fieldcraft_model::beam_joints::turned(v, turn))
    }

    /// N, V_y, V_z, T, M_y, M_z at the fraction `t`.
    pub(crate) fn along(&self, t: f64) -> [f64; 6] {
        let forces = self.forces.along(self.length, t);
        if !self.turn() {
            return forces;
        }
        // The same force and moment, in the turned axes. Both sections are in one point, the centroid, and the torque is
        // about the shear centre of each: T = T_C − y_s V_z + z_s V_y.
        let (from, to) = (self.own(t), self.axes(t));
        let [n, vy, vz, tx, my, mz] = forces;
        let [ys, zs] = self.shear_centre;
        let arm = |vy: f64, vz: f64| ys * vz - zs * vy;
        let tx = tx + arm(vy, vz);
        let read = |v: [f64; 3]| {
            let global = [0, 1, 2].map(|k| from[0][k] * v[0] + from[1][k] * v[1] + from[2][k] * v[2]);
            to.map(|axis| axis[0] * global[0] + axis[1] * global[1] + axis[2] * global[2])
        };
        let ([n, vy, vz], [tx, my, mz]) = (read([n, vy, vz]), read([tx, my, mz]));
        [n, vy, vz, tx - arm(vy, vz), my, mz]
    }
}

impl Part<'_> {
    /// Its section forces, read along the member.
    pub(crate) fn forces(&self) -> BeamForces {
        if self.reversed { self.beam.forces.reversed() } else { self.beam.forces }
    }

    /// Its section forces on cuts square to the member.
    pub(crate) fn cuts(&self, model: &Model) -> Result<Cuts> {
        Ok(Cuts { forces: self.forces(), length: self.length(model)?, turns: self.turns, shear_centre: self.shear_centre })
    }

    /// The fractions of its length to look at: `stations` evenly spaced on a two-node element,
    /// with those of `peaks` between them; its ends on a three-node one.
    pub(crate) fn fractions(&self, model: &Model, stations: usize, peaks: impl FnOnce(&BeamForces, f64) -> Vec<f64>) -> Result<Vec<f64>> {
        let long = self.length(model)?;
        if model.element(self.beam.label).is_none_or(|e| e.nodes.len() != 2) {
            return Ok(vec![0.0, 1.0]);
        }
        let last = stations.max(2) - 1;
        let mut ts: Vec<f64> = (0..=last).map(|k| k as f64 / last as f64).chain(peaks(&self.forces(), long)).collect();
        ts.sort_by(f64::total_cmp);
        ts.dedup();
        Ok(ts)
    }

    /// The length of its axis.
    pub(crate) fn length(&self, model: &Model) -> Result<f64> {
        let label = self.beam.label;
        let gone = || EngineError::Params(format!("beam element {label} has lost its nodes: solve the step again"));
        let nodes = &model.element(label).ok_or_else(gone)?.nodes;
        let xyz = nodes.iter().map(|n| model.node(*n).map(|n| n.xyz)).collect::<Option<Vec<_>>>().ok_or_else(gone)?;
        let long = length(&xyz);
        if long.is_finite() && long > 0.0 { Ok(long) } else { Err(EngineError::Params(format!("beam element {label} has no length"))) }
    }
}

/// A point of a member's diagram.
struct Point {
    element: u32,
    s: f64,
    xyz: [f64; 3],
    forces: [f64; 6],
}

/// The end nodes of a beam element of the model.
fn end_nodes(model: &Model, label: u32) -> Result<[u32; 2]> {
    // Every line element lists its two ends first.
    match model.element(label).map(|e| e.nodes.as_slice()) {
        Some(&[a, b, ..]) => Ok([a, b]),
        _ => Err(EngineError::Params(format!("beam element {label} is no longer in the model: solve the step again"))),
    }
}

/// (y, z) of the shear centre from the centroid, of the beams whose torque the solver takes about another point than that.
fn shear_centres(model: &Model) -> BTreeMap<u32, [f64; 2]> {
    let mut out = BTreeMap::new();
    for section in model.sections().values() {
        let SectionKind::Beam { profile: BeamProfile::Outline { asymmetry: Some(own), .. }, .. } = &section.kind else { continue };
        // The forces stay readable after an edit that took the set away.
        let elements = model.resolve_set(&section.set).map(|s| s.elements).unwrap_or_default();
        out.extend(elements.into_iter().map(|e| (e, own.shear_centre)));
    }
    out
}

/// `beams` (sorted by label) joined into members.
pub(crate) fn members<'a>(model: &Model, beams: &[&'a BeamResult]) -> Result<Vec<Vec<Part<'a>>>> {
    let ends = beams.iter().map(|b| end_nodes(model, b.label)).collect::<Result<Vec<_>>>()?;
    let mut at: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, pair) in ends.iter().enumerate() {
        for n in pair {
            at.entry(*n).or_default().push(i);
        }
    }
    let turns = fieldcraft_model::beam_joints::beam_turns(model);
    let centres = shear_centres(model);
    let mut left: BTreeSet<usize> = (0..beams.len()).collect();
    // The chain from element `i`'s end `node` on, taking its elements from `left`.
    let walk = |mut node: u32, left: &mut BTreeSet<usize>| {
        let mut chain = Vec::new();
        while let Some([a, b]) = at.get(&node).and_then(|v| <[usize; 2]>::try_from(v.as_slice()).ok()) {
            let Some(next) = [a, b].into_iter().find(|i| left.remove(i)) else { break };
            let Some(&[first, second]) = ends.get(next) else { break };
            let far = if first == node { second } else { first };
            chain.push((next, [node, far]));
            node = far;
        }
        chain
    };
    let mut out = Vec::new();
    while let Some(first) = left.pop_first() {
        let Some(&[a, b]) = ends.get(first) else { continue };
        let ahead = walk(b, &mut left);
        // Walked away from the member's start: turned round.
        let mut chain: Vec<(usize, [u32; 2])> = walk(a, &mut left).into_iter().rev().map(|(i, [near, far])| (i, [far, near])).collect();
        chain.push((first, [a, b]));
        chain.extend(ahead);
        let part = |(i, pair): (usize, [u32; 2])| {
            let (beam, own) = (*beams.get(i)?, *ends.get(i)?);
            let [a, b] = turns.get(&beam.label).copied().unwrap_or_default();
            let reversed = own != pair;
            let [y, z] = centres.get(&beam.label).copied().unwrap_or_default();
            let shear_centre = [y, if reversed { -z } else { z }];
            Some(Part { beam, ends: pair, reversed, turns: if reversed { [b, a] } else { [a, b] }, shear_centre })
        };
        out.push(chain.into_iter().filter_map(part).collect());
    }
    Ok(out)
}

/// The length of a line element's axis: the chord of two nodes, the arc through a third.
fn length(xyz: &[[f64; 3]]) -> f64 {
    let norm = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    match *xyz {
        [a, b] => norm([0, 1, 2].map(|k| b[k] - a[k])),
        // x′(ξ) of the quadratic axis with the three points of the element's own rule.
        [a, b, c] => fieldcraft_fem::quadrature::gauss_legendre(3)
            .iter()
            .map(|&(xi, w)| w * norm([0, 1, 2].map(|k| a[k] * (xi - 0.5) + b[k] * (xi + 0.5) - 2.0 * xi * c[k])))
            .sum(),
        _ => f64::NAN,
    }
}

/// The points of one member: `stations` per two-node element and its moments' peaks.
fn points(model: &Model, member: &[Part<'_>], stations: usize) -> Result<(Vec<Point>, f64)> {
    let mut out = Vec::new();
    let mut start = 0.0;
    for part in member {
        let label = part.beam.label;
        let gone = || EngineError::Params(format!("beam element {label} has lost its nodes: solve the step again"));
        let long = part.length(model)?;
        let at = |n: u32| model.node(n).map(|n| n.xyz).ok_or_else(gone);
        let [from, to] = [at(part.ends[0])?, at(part.ends[1])?];
        let cuts = part.cuts(model)?;
        let ts = part.fractions(model, stations, |f, long| f.moment_peaks(long).into_iter().flatten().collect())?;
        for t in ts {
            let xyz = [0, 1, 2].map(|k| from[k] * (1.0 - t) + to[k] * t);
            out.push(Point { element: label, s: start + t * long, xyz, forces: cuts.along(t) });
        }
        start += long;
    }
    Ok((out, start))
}

/// The static step a query of `command` reads, solved and current.
pub(crate) fn static_step<'a>(s: &'a Session, p: &Value, command: &'static str) -> Result<(String, &'a fieldcraft_solver::StaticResult)> {
    let step = step_for(s, p, Want::Static(command))?;
    let (result, current) = s.latest_result(&step).ok_or_else(|| EngineError::Params(format!("step `{step}` has no result")))?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::Params(format!("step `{step}` is not a static step: beam forces along a member are read from static steps")));
    };
    if !current {
        return Err(EngineError::Params(format!("the result of step `{step}` is stale (the model changed since it was solved); solve it again")));
    }
    Ok((step, r))
}

/// The beams of `r` a query names: its `elements`, those of its `set`, or every one.
pub(crate) fn chosen<'a>(s: &Session, r: &'a fieldcraft_solver::StaticResult, step: &str, p: &Value) -> Result<Vec<&'a BeamResult>> {
    let listed = p.get("elements").is_some_and(|v| !v.is_null());
    let set = super::opt::<String>(p, "set")?;
    let beams: Vec<&BeamResult> = match (listed, &set) {
        (true, Some(_)) => return Err(EngineError::invalid("set", "give `elements` or `set`, not both")),
        (true, None) => {
            let wanted: BTreeSet<u32> = super::labels(p, "elements", MAX_ELEMENTS)?.into_iter().collect();
            let found: Vec<_> = r.beams.iter().filter(|b| wanted.contains(&b.label)).collect();
            if let Some(other) = wanted.iter().find(|l| !found.iter().any(|b| b.label == **l)) {
                return Err(EngineError::invalid("elements", format!("element {other} is not a beam solved in step `{step}`")));
            }
            found
        }
        (false, Some(name)) => {
            let within: BTreeSet<u32> = s.model.resolve_set(name)?.elements.into_iter().collect();
            r.beams.iter().filter(|b| within.contains(&b.label)).collect()
        }
        (false, None) => r.beams.iter().collect(),
    };
    if beams.is_empty() {
        let of = set.map_or_else(|| format!("step `{step}`"), |n| format!("set `{n}`"));
        return Err(EngineError::Params(format!(
            "{of} has no beam elements with section forces (trusses have a stress, solids and shells none of these)"
        )));
    }
    Ok(beams)
}

/// The smallest and largest value of force `c` over `points`, the first of equal ones.
fn extremes(points: &[Point], c: usize) -> Value {
    let pick = |better: fn(f64, f64) -> bool| {
        let mut best: Option<(&Point, f64)> = None;
        for p in points {
            let v = p.forces.get(c).copied().unwrap_or(f64::NAN);
            if v.is_finite() && best.is_none_or(|(_, b)| better(v, b)) {
                best = Some((p, v));
            }
        }
        best.map(|(p, v)| json!({"value": v, "s": p.s, "element": p.element}))
    };
    json!({"min": pick(|a, b| a < b), "max": pick(|a, b| a > b)})
}

/// The axes of the member's cut at its start, and whether they change along it by more than round-off.
fn cut_axes(model: &Model, member: &[Part<'_>]) -> Result<(Option<Axes>, bool)> {
    let ends = member.iter().map(|p| p.cuts(model).map(|c| [c.axes(0.0), c.axes(1.0)])).collect::<Result<Vec<_>>>()?;
    let Some(first) = ends.first().map(|[a, _]| *a) else { return Ok((None, false)) };
    let differs = |a: &Axes| a.as_flattened().iter().zip(first.as_flattened()).any(|(a, b)| (a - b).abs() > f64::EPSILON.sqrt());
    Ok((Some(first), ends.iter().flatten().any(differs)))
}

/// `results.beam.show`: the beam diagrams of the results display.
pub(crate) fn show(s: &mut Session, p: &Value) -> Result<Value> {
    use crate::beam_plot::{BeamPlot, BeamQuantity, BeamView, DEFAULT_SIZE, SIZES};
    use crate::results::{MAX_BANDS, MIN_BANDS};
    let step = step_for(s, p, Want::Static("results.beam.show"))?;
    let id = super::opt::<String>(p, "quantity")?;
    let shown = s.results_view.as_ref().filter(|v| v.step == step).and_then(|v| v.beams.clone());
    if id.as_deref() == Some("none") {
        super::results::view_of(s, &step)?.beams = None;
        return Ok(s.results_report());
    }
    let quantity = match &id {
        Some(id) => BeamQuantity::parse(id).ok_or_else(|| {
            EngineError::invalid("quantity", format!("must be one of {}, or none", BeamQuantity::ALL.map(BeamQuantity::id).join(", ")))
        })?,
        None => shown.as_ref().map_or(BeamQuantity::My, |v| v.quantity),
    };
    let mut view = shown.unwrap_or(BeamView { quantity, set: None, diagram: true, members: false, labels: true, size: DEFAULT_SIZE });
    view.quantity = quantity;
    if let Some(set) = super::opt::<Option<String>>(p, "set")? {
        view.set = set;
    }
    for (key, on) in [("diagram", &mut view.diagram), ("members", &mut view.members), ("labels", &mut view.labels)] {
        if let Some(v) = super::opt::<bool>(p, key)? {
            *on = v;
        }
    }
    if !quantity.is_stress() && !view.diagram && !view.members {
        return Err(EngineError::invalid("diagram", "draw the diagram, the members in colour, or both (\"quantity\": \"none\" stops)"));
    }
    if let Some(size) = super::opt::<f64>(p, "size")? {
        if !SIZES.contains(&size) {
            return Err(EngineError::invalid("size", format!("must be from {} to {}", SIZES.start(), SIZES.end())));
        }
        view.size = size;
    }
    let smooth = super::opt::<bool>(p, "smooth")?;
    let bands = super::opt::<u32>(p, "bands")?;
    if bands.is_some_and(|b| !(MIN_BANDS..=MAX_BANDS).contains(&b)) {
        return Err(EngineError::invalid("bands", format!("must be a whole number from {MIN_BANDS} to {MAX_BANDS}")));
    }
    // A stress's legend is kept in SI, as a field's.
    let range = match p.get("range") {
        Some(r) if !r.is_null() && r != "auto" && !quantity.is_stress() => {
            return Err(EngineError::invalid("range", "is for a stress: a force's legend follows its values, as the size of its diagrams does"));
        }
        Some(r) => {
            let input = s.input_units().clone();
            Some(super::results::legend_range(r, &|k, v| match quantity.quantity() {
                Some(q) if v.is_number() => {
                    v.as_f64().map(|x| input.to_si(q, x).map_err(|e| EngineError::invalid(format!("range/{k}"), e.to_string())))
                }
                Some(q) => crate::units::read(v, q, &input).map(|x| x.map_err(|e| EngineError::invalid(format!("range/{k}"), e.to_string()))),
                None => v.as_f64().filter(|x| x.is_finite()).map(Ok),
            })?)
        }
        None => None,
    };
    // Refused here, not left to the picture.
    let (result, _) = s.latest_result(&step).ok_or_else(|| EngineError::Params(format!("step `{step}` has no result")))?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::Params(format!("step `{step}` is not a static step: beam diagrams are drawn for static steps")));
    };
    BeamPlot::new(s, r, &view, MIN_BANDS, s.units())?;
    let v = super::results::view_of(s, &step)?;
    // The range is of the quantity shown: another follows its own values.
    if v.beams.as_ref().is_none_or(|b| b.quantity != quantity) {
        (v.range_min, v.range_max) = (None, None);
    }
    if let Some(range) = range {
        (v.range_min, v.range_max) = range;
    }
    v.contour = None;
    if let Some(b) = bands {
        v.bands = b;
    }
    if let Some(smooth) = smooth {
        v.smooth = smooth;
    }
    v.beams = Some(view);
    Ok(s.results_report())
}

fn diagram(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r) = static_step(s, p, "results.beam.diagram")?;
    let stations = super::opt::<usize>(p, "stations")?.unwrap_or(DEFAULT_STATIONS);
    if !STATIONS.contains(&stations) {
        return Err(EngineError::invalid("stations", format!("must be from {} to {}", STATIONS.start(), STATIONS.end())));
    }
    let beams = chosen(s, r, &step, p)?;
    // Two more per element for the peaks.
    if beams.len().saturating_mul(stations + 2) > MAX_POINTS {
        return Err(EngineError::invalid(
            "stations",
            format!("{} beams with {stations} stations each are more than {MAX_POINTS} points: choose fewer stations or a set", beams.len()),
        ));
    }
    let path = p.get("path").filter(|v| !v.is_null()).map(|_| super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)).transpose()?;
    let mut rows = Vec::new();
    let mut list = Vec::new();
    for (m, member) in members(&s.model, &beams)?.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let (points, long) = points(&s.model, member, stations)?;
        let (axes, turn) = cut_axes(&s.model, member)?;
        let mut row = json!({
            "elements": member.iter().map(|p| p.beam.label).collect::<Vec<_>>(),
            "nodes": [member.first().map(|p| p.ends[0]), member.last().map(|p| p.ends[1])],
            "length": long,
            "axes": axes,
            "axes_turn": turn,
            "s": points.iter().map(|p| p.s).collect::<Vec<_>>(),
            "element": points.iter().map(|p| p.element).collect::<Vec<_>>(),
        });
        let mut ends = serde_json::Map::new();
        for (c, name) in NAMES.iter().enumerate() {
            row[*name] = points.iter().map(|p| json!(p.forces.get(c))).collect();
            ends.insert((*name).into(), extremes(&points, c));
        }
        row["extremes"] = Value::Object(ends);
        list.push(row);
        if path.is_some() {
            rows.extend(points.into_iter().map(|p| (m + 1, p)));
        }
    }
    let mut reply = json!({"step": step, "stations": stations, "members": list});
    if let Some(path) = path {
        use fieldcraft_model::units::Quantity as Q;
        let shown = |q, v| s.units().express(q, v).map(Cell::Number).map_err(|e| EngineError::Params(e.to_string()));
        let rows = rows
            .into_iter()
            .map(|(m, p)| {
                let mut row = vec![Cell::Number(m as f64), Cell::Number(f64::from(p.element)), shown(Q::Length, p.s)?];
                for x in p.xyz {
                    row.push(shown(Q::Length, x)?);
                }
                for (c, v) in p.forces.into_iter().enumerate() {
                    row.push(shown(if c < 3 { Q::Force } else { Q::Moment }, v)?);
                }
                Ok(row)
            })
            .collect::<Result<Vec<_>>>()?;
        let header = ["member", "element", "s", "x", "y", "z"].iter().chain(&NAMES).map(|h| (*h).to_owned()).collect();
        let table = Table { header, rows };
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), table.csv().as_bytes())?;
        reply["path"] = json!(path);
        reply["rows"] = json!(table.rows.len());
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Beams of steel in a 20 × 40 section (y along Y, z the height along Z for a beam along X),
    /// by the Euler–Bernoulli theory the hand formulas are of, in mm, N and MPa.
    fn frame(nodes: &[(u32, [f64; 3])], beams: &[(u32, [u32; 2])], rest: Value) -> Session {
        let mut s = Session::default();
        let mut script: Vec<Value> = nodes.iter().map(|(n, xyz)| json!({"command": "mesh.node.add", "params": {"label": n, "xyz": xyz}})).collect();
        script.extend(beams.iter().map(|(e, n)| json!({"command": "mesh.element.add", "params": {"label": e, "kind": "beam2", "nodes": n}})));
        script.extend(nodes.iter().map(|(n, _)| json!({"command": "model.set.create", "params": {"name": format!("n{n}"), "nodes": [n]}})));
        let labels: Vec<u32> = beams.iter().map(|(e, _)| *e).collect();
        script.extend([
            json!({"command": "model.set.create", "params": {"name": "beams", "elements": labels}}),
            json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}}),
            json!({"command": "model.section.create", "params": {"name": "beam", "set": "beams", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 40}, "orientation": [0, 1, 0]}, "formulation": {"beam_theory": "euler_bernoulli"}}}),
        ]);
        script.extend(rest.as_array().unwrap().iter().cloned());
        s.run_script(&Value::Array(script)).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s
    }

    fn support(node: u32, values: Value) -> Value {
        json!({"command": "model.boundary_condition.create", "params": {"name": format!("s{node}"), "type": "displacement", "target": {"set": format!("n{node}")}, "values": values}})
    }

    fn load(name: &str, kind: &str, node: u32, vector: [f64; 3]) -> Value {
        json!({"command": "model.load.create", "params": {"name": name, "type": kind, "target": {"set": format!("n{node}")}, "vector": vector}})
    }

    /// A force `q` per length on every beam: a body force on the 800 mm² section.
    fn line_load(q: [f64; 3]) -> Value {
        json!({"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "beams", "vector": q.map(|v| v / 800.0)}})
    }

    fn step(supports: &[&str], loads: &[&str]) -> Value {
        json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": supports, "loads": loads}})
    }

    const FIXED: [f64; 6] = [0.0; 6];

    fn numbers(v: &Value) -> Vec<f64> {
        v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
    }

    /// Every point of `member` against the six forces `exact(s)`, within 1e-9 of `size`
    /// (forces) and of `size` times the member's length (moments).
    fn check(member: &Value, size: f64, exact: impl Fn(f64) -> [f64; 6]) {
        let s = numbers(&member["s"]);
        let long = member["length"].as_f64().unwrap();
        for (c, name) in NAMES.iter().enumerate() {
            let scale = if c < 3 { size } else { size * long };
            for (s, v) in s.iter().zip(numbers(&member[*name])) {
                let want = exact(*s)[c];
                assert!((v - want).abs() < 1e-9 * scale, "{name} at {s}: {v}, not {want}");
            }
        }
    }

    fn extreme(member: &Value, name: &str, side: &str) -> (f64, f64) {
        let e = &member["extremes"][name][side];
        (e["s"].as_f64().unwrap(), e["value"].as_f64().unwrap())
    }

    /// A cantilever along X, clamped at 0, with a force (P_x, P_y, P_z) and a twist at its tip
    /// L: N = P_x, V = (P_y, P_z), T, M_y = −P_z (L − s), M_z = P_y (L − s). Its elements are
    /// numbered both ways, and a chain read from the other end changes only V_y and M_y's sign.
    #[test]
    fn a_cantilever_matches_statics_whichever_way_its_elements_run() {
        let nodes = [(1, [0.0, 0.0, 0.0]), (2, [300.0, 0.0, 0.0]), (3, [500.0, 0.0, 0.0]), (4, [900.0, 0.0, 0.0])];
        let rest = || {
            json!([
                support(1, json!(FIXED)),
                load("P", "force", 4, [700.0, 50.0, -200.0]),
                load("T", "moment", 4, [3000.0, 0.0, 0.0]),
                step(&["s1"], &["P", "T"])
            ])
        };
        let exact = |s: f64| [700.0, 50.0, -200.0, 3000.0, 200.0 * (900.0 - s), 50.0 * (900.0 - s)];
        let mut s = frame(&nodes, &[(1, [1, 2]), (2, [3, 2]), (3, [3, 4])], rest());
        let r = s.execute("results.beam.diagram", &json!({"step": "Load"})).unwrap();
        assert_eq!(r["members"].as_array().unwrap().len(), 1, "{r}");
        let m = &r["members"][0];
        assert_eq!((&m["elements"], &m["nodes"], &m["axes_turn"]), (&json!([1, 2, 3]), &json!([1, 4]), &json!(false)), "{m}");
        check(m, 700.0, exact);
        // The lowest-labelled element runs the other way: so does the member, from the tip.
        let mut s = frame(&nodes, &[(1, [2, 1]), (2, [3, 2]), (3, [3, 4])], rest());
        let r = s.execute("results.beam.diagram", &json!({})).unwrap();
        let m = &r["members"][0];
        assert_eq!((&m["elements"], &m["nodes"]), (&json!([3, 2, 1]), &json!([4, 1])), "{m}");
        check(m, 700.0, |s| {
            let [n, vy, vz, t, my, mz] = exact(900.0 - s);
            [n, -vy, vz, t, -my, mz]
        });
    }

    /// The signs of a bending moment are those of σ = M_y z/I_y − M_z y/I_z, against what is
    /// plain to see: a cantilever pushed up at its tip is compressed on top (σ < 0 at z > 0).
    #[test]
    fn positive_moments_pull_on_plus_z_and_on_minus_y() {
        let mut s = frame(
            &[(1, [0.0; 3]), (2, [400.0, 0.0, 0.0])],
            &[(1, [1, 2])],
            // Pushed up and towards +y at the tip: the clamp's underside and −y side are pulled.
            json!([support(1, json!(FIXED)), load("P", "force", 2, [0.0, 10.0, 30.0]), step(&["s1"], &["P"])]),
        );
        let r = s.execute("results.beam.diagram", &json!({})).unwrap();
        let m = &r["members"][0];
        let axes = &m["axes"];
        assert_eq!((numbers(&axes[1]), numbers(&axes[2])), (vec![0.0, 1.0, 0.0], vec![0.0, 0.0, 1.0]));
        assert!(m["M_y"][0].as_f64().unwrap() < 0.0 && m["M_z"][0].as_f64().unwrap() > 0.0, "{m}");
    }

    /// A simply supported beam of span L under a load q per length: V_z = q L/2 − q s, up on the
    /// cut's far side as −, M_y = −q s (L − s)/2, its largest q L²/8 at midspan, found inside a
    /// single element and beside the stations.
    #[test]
    fn a_line_load_gives_a_parabola_and_its_peak() {
        let (long, q) = (1200.0, 1.5);
        let exact = |s: f64| [0.0, 0.0, -(q * long / 2.0 - q * s), 0.0, -q * s * (long - s) / 2.0, 0.0];
        let ends = |far: u32| {
            json!([
                support(1, json!([0, 0, 0, 0, null, 0])),
                support(far, json!([null, 0, 0, null, null, null])),
                line_load([0.0, 0.0, -q]),
                step(&["s1", &format!("s{far}")], &["q"])
            ])
        };
        let mut one = frame(&[(1, [0.0; 3]), (2, [long, 0.0, 0.0])], &[(1, [1, 2])], ends(2));
        let nodes = [(1, [0.0; 3]), (2, [250.0, 0.0, 0.0]), (3, [900.0, 0.0, 0.0]), (4, [long, 0.0, 0.0])];
        let mut three = frame(&nodes, &[(1, [1, 2]), (2, [2, 3]), (3, [3, 4])], ends(4));
        for (single, stations) in [(true, 2), (false, 2), (false, 7)] {
            let s = if single { &mut one } else { &mut three };
            let r = s.execute("results.beam.diagram", &json!({"stations": stations})).unwrap();
            let m = &r["members"][0];
            check(m, q * long, exact);
            let (at, peak) = extreme(m, "M_y", "min");
            assert!((at - long / 2.0).abs() < 1e-6 && (peak + q * long * long / 8.0).abs() < 1e-6 * q * long, "{at}: {peak}");
        }
    }

    /// Clamped at both ends (indeterminate) under q per length along −y: M_z = ∓q L²/12 at the
    /// clamps and ±q L²/24 at midspan (Timoshenko, Strength of Materials, Part I).
    #[test]
    fn a_clamped_beam_under_a_line_load() {
        let (long, q) = (1000.0, 2.0);
        let rest = json!([support(1, json!(FIXED)), support(3, json!(FIXED)), line_load([0.0, -q, 0.0]), step(&["s1", "s3"], &["q"])]);
        let mut s = frame(&[(1, [0.0; 3]), (2, [300.0, 0.0, 0.0]), (3, [long, 0.0, 0.0])], &[(1, [1, 2]), (2, [2, 3])], rest);
        let r = s.execute("results.beam.diagram", &json!({})).unwrap();
        // M_z′ = −V_y, V_y′ = q.
        check(&r["members"][0], q * long, |s| [0.0, -(q * long / 2.0 - q * s), 0.0, 0.0, 0.0, -q * long * long / 12.0 + q * s * (long - s) / 2.0]);
        let (at, peak) = extreme(&r["members"][0], "M_z", "max");
        assert!((at - 500.0).abs() < 1e-6 && (peak - q * long * long / 24.0).abs() < 1e-3, "{at}: {peak}");
    }

    /// A point load P at a of a simply supported span: the shear jumps by P there, with both
    /// values in the table, and the moment is P a b/L.
    #[test]
    fn a_point_load_makes_the_shear_jump() {
        let (long, a, p) = (1000.0, 350.0, 80.0);
        let rest = json!([
            support(1, json!([0, 0, 0, 0, null, 0])),
            support(3, json!([null, 0, 0, null, null, null])),
            load("P", "force", 2, [0.0, 0.0, -p]),
            step(&["s1", "s3"], &["P"])
        ]);
        let mut s = frame(&[(1, [0.0; 3]), (2, [a, 0.0, 0.0]), (3, [long, 0.0, 0.0])], &[(1, [1, 2]), (2, [2, 3])], rest);
        let r = s.execute("results.beam.diagram", &json!({"stations": 2})).unwrap();
        let m = &r["members"][0];
        assert_eq!((numbers(&m["s"]), &m["element"]), (vec![0.0, a, a, long], &json!([1, 1, 2, 2])));
        let (left, right) = (p * (long - a) / long, p * a / long);
        for (v, want) in numbers(&m["V_z"]).iter().zip([-left, -left, right, right]) {
            assert!((v - want).abs() < 1e-9 * p, "{m}");
        }
        assert!((extreme(m, "M_y", "min").1 + p * a * (long - a) / long).abs() < 1e-6, "{m}");
    }

    /// An end release: a beam clamped at A runs a to a hinge that carries a second beam, b long
    /// and held up at its far end, all under q per length. Statics alone gives the hinge's force
    /// q b/2, no moment there, and −(q b/2 a + q a²/2) at the clamp.
    #[test]
    fn a_hinge_between_two_beams_carries_shear_and_no_moment() {
        let (a, b, q) = (600.0, 800.0, 1.25);
        let nodes = [(1, [0.0; 3]), (2, [a, 0.0, 0.0]), (3, [a, 0.0, 0.0]), (4, [a + b, 0.0, 0.0])];
        let rest = json!([
            {"command": "model.connector.create", "params": {"name": "hinge", "kind": "hinge", "first": {"set": "n2"}, "second": {"set": "n3"}, "axis": [0, 1, 0]}},
            support(1, json!(FIXED)),
            support(4, json!([null, null, 0, null, null, null])),
            line_load([0.0, 0.0, -q]),
            step(&["s1", "s4"], &["q"])
        ]);
        let mut s = frame(&nodes, &[(1, [1, 2]), (2, [3, 4])], rest);
        let r = s.execute("results.beam.diagram", &json!({})).unwrap();
        let members = r["members"].as_array().unwrap();
        assert_eq!(members.len(), 2, "{r}");
        let size = q * (a + b);
        // From the hinge towards the clamp: V grows by q, sagging is negative and hogging positive.
        check(&members[0], size, |s| {
            let x = a - s;
            [0.0, 0.0, -(q * b / 2.0 + q * x), 0.0, q * b / 2.0 * x + q * x * x / 2.0, 0.0]
        });
        check(&members[1], size, |s| [0.0, 0.0, -(q * b / 2.0 - q * s), 0.0, -q * s * (b - s) / 2.0, 0.0]);
    }

    /// A post with a bracket: three beams at one node are three members; a set of the post alone
    /// is one, and its moment jumps by the bracket's.
    #[test]
    fn a_joint_of_three_ends_the_members_and_a_set_runs_through() {
        let nodes = [(1, [0.0; 3]), (2, [0.0, 0.0, 500.0]), (3, [0.0, 0.0, 900.0]), (4, [300.0, 0.0, 500.0])];
        let rest = json!([
            support(1, json!(FIXED)),
            load("P", "force", 4, [0.0, 0.0, -100.0]),
            {"command": "model.set.create", "params": {"name": "post", "elements": [1, 2]}},
            step(&["s1"], &["P"])
        ]);
        let mut s = frame(&nodes, &[(1, [1, 2]), (2, [2, 3]), (3, [2, 4])], rest);
        let all = s.execute("results.beam.diagram", &json!({})).unwrap();
        assert_eq!(all["members"].as_array().unwrap().len(), 3, "{all}");
        let r = s.execute("results.beam.diagram", &json!({"set": "post", "stations": 2})).unwrap();
        assert_eq!(r["members"].as_array().unwrap().len(), 1, "{r}");
        let m = &r["members"][0];
        for (name, want) in [("N", [-100.0, -100.0, 0.0, 0.0]), ("M_y", [30000.0, 30000.0, 0.0, 0.0])] {
            assert!(numbers(&m[name]).iter().zip(want).all(|(v, w)| (v - w).abs() < 1e-6), "{name}: {m}");
        }
        // With the bracket, a corner: the axes turn there.
        let r = s.execute("results.beam.diagram", &json!({"elements": [1, 3]})).unwrap();
        assert_eq!((r["members"].as_array().unwrap().len(), &r["members"][0]["axes_turn"]), (1, &json!(true)), "{r}");
    }

    /// Three-node beams round a quarter circle of radius R from a clamp, a force P up at the tip:
    /// their end values only, along the arc, and the moment P times the lever at every node.
    #[test]
    fn a_curved_member_gives_the_ends_of_its_three_node_beams() {
        let (radius, p) = (400.0, 60.0);
        let at = |k: u32| {
            let angle = f64::from(k) * std::f64::consts::FRAC_PI_2 / 8.0;
            [radius * angle.sin(), 0.0, radius * (1.0 - angle.cos())]
        };
        let nodes: Vec<(u32, [f64; 3])> = (0..=8).map(|k| (k + 1, at(k))).collect();
        let mut script: Vec<Value> = nodes.iter().map(|(n, xyz)| json!({"command": "mesh.node.add", "params": {"label": n, "xyz": xyz}})).collect();
        for e in 0..4u32 {
            let first = 2 * e + 1;
            script.push(json!({"command": "mesh.element.add", "params": {"label": e + 1, "kind": "beam3", "nodes": [first, first + 2, first + 1]}}));
        }
        script.extend([
            json!({"command": "model.set.create", "params": {"name": "beams", "elements": [1, 2, 3, 4]}}),
            json!({"command": "model.set.create", "params": {"name": "n1", "nodes": [1]}}),
            json!({"command": "model.set.create", "params": {"name": "n9", "nodes": [9]}}),
            json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}}),
            json!({"command": "model.section.create", "params": {"name": "beam", "set": "beams", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 40}, "orientation": [0, 1, 0]}}}),
            support(1, json!(FIXED)),
            load("P", "force", 9, [0.0, 0.0, p]),
            step(&["s1"], &["P"]),
        ]);
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let r = s.execute("results.beam.diagram", &json!({})).unwrap();
        let m = &r["members"][0];
        assert_eq!((&m["elements"], &m["element"], &m["axes_turn"]), (&json!([1, 2, 3, 4]), &json!([1, 1, 2, 2, 3, 3, 4, 4]), &json!(true)));
        let arc = std::f64::consts::FRAC_PI_2 * radius;
        assert!((m["length"].as_f64().unwrap() / arc - 1.0).abs() < 1e-4, "{m}");
        for (k, v) in numbers(&m["M_y"]).iter().enumerate() {
            let node = 2 * k.div_ceil(2) as u32;
            // As on the straight cantilever: −P_z times what is left to the tip.
            assert!((v + p * (radius - at(node)[0])).abs() < 1e-9 * p * radius, "{k}: {m}");
        }
    }

    /// A quarter arc of straight beams, numbered either way, pushed out of its plane at its tip: at each node the
    /// forces either side are one cut's, those of the arc itself (statics on the cut square to it). Square to the
    /// chords the torque would jump by the bending moment times the sine of the 10° turn. At a sharp corner it does.
    #[test]
    fn an_arc_of_straight_beams_is_cut_square_to_the_arc() {
        let (radius, p) = (400.0, 60.0);
        let at = |k: u32| {
            let a = f64::from(k) * std::f64::consts::FRAC_PI_2 / 9.0;
            [radius * a.sin(), 0.0, radius * (1.0 - a.cos())]
        };
        let nodes: Vec<(u32, [f64; 3])> = (0..=9).map(|k| (k + 1, at(k))).collect();
        let beams: Vec<(u32, [u32; 2])> = (1..=9).map(|e| (e, if e % 3 == 0 { [e + 1, e] } else { [e, e + 1] })).collect();
        let rest = json!([support(1, json!(FIXED)), load("P", "force", 10, [0.0, p, 0.0]), step(&["s1"], &["P"])]);
        let mut s = frame(&nodes, &beams, rest);
        let r = s.execute("results.beam.diagram", &json!({"stations": 2})).unwrap();
        let m = &r["members"][0];
        assert_eq!((r["members"].as_array().unwrap().len(), m["s"].as_array().unwrap().len()), (1, 18), "{r}");
        let rows = NAMES.map(|name| numbers(&m[name]));
        let size = p * radius;
        for node in 2..=9u32 {
            let a = f64::from(node - 1) * std::f64::consts::FRAC_PI_2 / 9.0;
            let (here, tip) = (at(node - 1), at(9));
            // (tip − here) × P e_y, along the tangent and along z = x × y.
            let moment = [-(tip[2] - here[2]) * p, 0.0, (tip[0] - here[0]) * p];
            let (x, z) = ([a.cos(), 0.0, a.sin()], [-a.sin(), 0.0, a.cos()]);
            let dot = |u: [f64; 3], v: [f64; 3]| u.iter().zip(v).map(|(u, v)| u * v).sum::<f64>();
            let want = [0.0, p, 0.0, dot(moment, x), 0.0, dot(moment, z)];
            for side in [2 * node as usize - 3, 2 * node as usize - 2] {
                for ((row, want), name) in rows.iter().zip(want).zip(NAMES) {
                    assert!((row[side] - want).abs() < 1e-9 * size, "{name} at node {node}: {}, not {want}", row[side]);
                }
            }
        }
        // Largest stress: its table's place is in the section, and the cut there reads the same.
        let table = s.execute("results.beam.stress", &json!({})).unwrap();
        assert!(table["members"][0].is_object(), "{table}");

        let bent = [(1, [0.0; 3]), (2, [400.0, 0.0, 0.0]), (3, [400.0, 0.0, 300.0])];
        let rest = json!([support(1, json!(FIXED)), load("P", "force", 3, [0.0, p, 0.0]), step(&["s1"], &["P"])]);
        let mut s = frame(&bent, &[(1, [1, 2]), (2, [2, 3])], rest);
        let r = s.execute("results.beam.diagram", &json!({"stations": 2})).unwrap();
        let t = numbers(&r["members"][0]["T"]);
        assert!((t[1] + 300.0 * p).abs() < 1e-9 * size && t[2].abs() < 1e-9 * size, "a corner keeps its jump: {t:?}");
    }

    /// A closed ring has no end: one member, from its lowest element round to it again.
    /// One cut through a section whose shear centre is off its centroid, taken by two elements that meet there at an angle:
    /// the torque about the shear centre is the same, though neither element's own cut has it.
    #[test]
    fn a_turned_cut_takes_its_torque_about_the_shear_centre() {
        let axes: Axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (force, moment) = ([700.0, -300.0, 500.0], [40.0, 90.0, -60.0]);
        let shear_centre = [-0.3, 0.2];
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        // The force and the moment about the centroid, read on `own` by hand.
        let read = |own: Axes| {
            let [n, vy, vz] = own.map(|a| dot(a, force));
            let [t, my, mz] = own.map(|a| dot(a, moment));
            [n, vy, vz, t - shear_centre[0] * vz + shear_centre[1] * vy, my, mz]
        };
        let want = read(axes);
        for turn in [[0.0, 0.0, 0.3], [0.0, -0.2, 0.1]] {
            // The element leans from the cut, and its cut turns back by as much.
            let own = axes.map(|a| fieldcraft_model::beam_joints::turned(a, turn));
            let forces = BeamForces { axes: [own; 2], ends: [read(own); 2] };
            let got = Cuts { forces, length: 1.0, turns: [turn.map(|v| -v); 2], shear_centre }.along(0.0);
            assert!(got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9 * 700.0), "{got:?}, not {want:?}");
            assert!((read(own)[3] - want[3]).abs() > 1.0);
        }
    }

    #[test]
    fn a_closed_ring_is_one_member() {
        let nodes = [(1, [0.0; 3]), (2, [100.0, 0.0, 0.0]), (3, [100.0, 0.0, 100.0]), (4, [0.0, 0.0, 100.0])];
        let rest = json!([support(1, json!(FIXED)), load("P", "force", 3, [0.0, 0.0, 5.0]), step(&["s1"], &["P"])]);
        let mut s = frame(&nodes, &[(1, [1, 2]), (2, [3, 2]), (3, [3, 4]), (4, [1, 4])], rest);
        let r = s.execute("results.beam.diagram", &json!({"stations": 2})).unwrap();
        assert_eq!((r["members"].as_array().unwrap().len(), &r["members"][0]["elements"]), (1, &json!([1, 2, 3, 4])), "{r}");
        assert_eq!(r["members"][0]["nodes"], json!([1, 1]));
    }

    /// The table has the reply's numbers in the display units, a row per point.
    #[test]
    fn the_table_is_in_the_display_units() {
        let rest = json!([support(1, json!(FIXED)), load("P", "force", 2, [0.0, 0.0, -2000.0]), step(&["s1"], &["P"])]);
        let mut s = frame(&[(1, [0.0; 3]), (2, [1000.0, 0.0, 0.0])], &[(1, [1, 2])], rest);
        s.execute("model.units", &json!({"system": "SI"})).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-beam-{}.csv", std::process::id()));
        let r = s.execute("results.beam.diagram", &json!({"stations": 3, "path": path})).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!((lines.len(), lines[0], &r["rows"]), (4, "member,element,s,x,y,z,N,V_y,V_z,T,M_y,M_z", &json!(3)));
        let first: Vec<f64> = lines[1].split(',').map(|v| v.parse().unwrap()).collect();
        let m = &r["members"][0];
        assert!((first[8] + 2000.0).abs() < 1e-6 && (first[10] - 2000.0).abs() < 1e-6, "{text}");
        assert!((m["M_y"][0].as_f64().unwrap() - first[10]).abs() < 1e-9 && (m["length"].as_f64().unwrap() - 1.0).abs() < 1e-12, "{m}");
    }

    #[test]
    fn what_has_no_beam_forces_is_refused() {
        let rest = json!([support(1, json!(FIXED)), load("P", "force", 2, [0.0, 0.0, -1.0]), step(&["s1"], &["P"])]);
        let mut s = frame(&[(1, [0.0; 3]), (2, [10.0, 0.0, 0.0])], &[(1, [1, 2])], rest);
        for bad in [
            json!({"stations": 1}),
            json!({"stations": 102}),
            json!({"elements": [2]}),
            json!({"elements": [1], "set": "beams"}),
            json!({"set": "n1"}),
            json!({"set": "none"}),
            json!({"step": "none"}),
        ] {
            assert!(s.execute("results.beam.diagram", &bad).is_err(), "{bad}");
        }
        // Beside a frequency step, which is shown, the static one is meant.
        s.execute(
            "model.material.edit",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        s.execute("model.step.create", &json!({"name": "A_mode", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["s1"]}))
            .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s.execute("solve.frequency", &json!({"step": "A_mode"})).unwrap();
        s.execute("results.modes", &json!({"step": "A_mode", "mode": 1})).unwrap();
        assert_eq!(s.execute("results.beam.diagram", &json!({})).unwrap()["step"], "Load");
        let e = s.execute("results.beam.diagram", &json!({"step": "A_mode"})).unwrap_err().to_string();
        assert!(e.contains("not a static step"), "{e}");
        s.execute("mesh.node.add", &json!({"label": 9, "xyz": [0, 0, 5]})).unwrap();
        let e = s.execute("results.beam.diagram", &json!({})).unwrap_err().to_string();
        assert!(e.contains("stale"), "{e}");
    }
}
