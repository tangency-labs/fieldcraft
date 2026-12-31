//! The finite-volume case of a model: the mesh of a fluid region's cells, its boundary patches and conditions,
//! the fluid, the time step, the start-up and the force-coefficient reference, each derived value with the rule
//! that set it. Values are SI; the model's units are converted at the command boundary, not here.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fv::Limits;
use fieldcraft_fv::absorb::{Layer, Layers};
use fieldcraft_fv::boundary::{Boundaries, Condition, Start};
use fieldcraft_fv::mesh::{Mesh, PERIODIC_MATCH, Periodic};
use fieldcraft_fv::result::Reference;
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_model::{Classification, Depth, ElementKind, Fluid as ModelFluid, FluidRegion, GeometryRef, Model, Procedure, RegionCondition};

use crate::{EngineError, Result};

/// How far from its plane, as a fraction of the layer's width, a face with an absorbing layer may lie.
const FLATNESS: f64 = 1e-6; // unit-factors: a ratio of two lengths, not a conversion

/// The Mach number of the artificial sound speed when the region sets none: the compressibility error is O(Ma²), 1e-4.
pub const DEFAULT_MACH: f64 = 0.01;
/// The convective number the time step is limited to: the step pair is stable up to ½ (`fieldcraft_fv::step`).
pub const CONVECTIVE_NUMBER: f64 = 0.5;
/// The largest speed is taken as twice the reference speed: a cylinder's potential-flow peak.
pub const SPEED_FACTOR: f64 = 2.0;
/// Acoustic periods of the start-up ramp: the quarter-wave mode between inflow and outflow then keeps 1/(4·81 − 1) of U.
pub const RAMP_ACOUSTIC_PERIODS: f64 = 9.0;

/// A finite-volume case: what the solver needs for one fluid step.
pub struct FvCase {
    pub mesh: Mesh,
    pub boundaries: Boundaries,
    pub fluid: Fluid,
    /// Model element labels of the cells, ascending (cell `i` of `mesh` is `cells[i]`).
    pub cells: Vec<u32>,
    /// Per patch (index = patch number): what it is, for reports and force groups.
    pub patches: Vec<Patch>,
    pub periodic: Vec<Periodic>,
    pub two_dimensional: Option<TwoD>,
    pub dt: Derived,
    pub sound_speed: Derived,
    pub ramp: Derived,
    /// None for a 3D region without a step reference (no coefficients are reported then).
    pub reference: Option<Reference>,
    pub end_time: f64,
    pub initial_velocity: [f64; 3],
    /// Frames kept, evenly from `frames_from` (s) to the end.
    pub frames: u32,
    pub frames_from: f64,
    /// Points the history samples the fields at.
    pub probes: Vec<[f64; 3]>,
}

/// One boundary patch of the case.
#[derive(Debug, Clone, PartialEq)]
pub struct Patch {
    pub name: String,
    pub kind: PatchKind,
    /// Boundary faces on the patch (a periodic patch's faces are merged into the mesh's cells).
    pub faces: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PatchKind {
    Wall,
    MovingWall,
    RotatingWall,
    Inflow,
    Outflow,
    Periodic,
}

/// A one-cell-deep mesh: its unit normal (from the back plane toward the front) and its depth (m).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TwoD {
    pub normal: [f64; 3],
    pub depth: f64,
}

/// A value and the rule that set it: "given", or the derivation ("viscous limit", "convective limit", …).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Derived {
    pub value: f64,
    pub rule: &'static str,
}

/// The case of fluid step `step` of the model: the fluid region its `FluidFv` names, meshed from its cells.
/// Errors with `EngineError::Params` when the step or the region cannot make a case (the message names it).
pub fn case(model: &Model, step: &str, limits: &Limits) -> Result<FvCase> {
    let st = model.step(step).ok_or_else(|| params(format!("there is no step `{step}`")))?;
    let Procedure::FluidFv(flow) = &st.procedure else {
        return Err(params(format!("step `{step}` is not a finite-volume fluid step")));
    };
    let name = flow.domain.as_str();
    let region = model.fluid_region(name).ok_or_else(|| params(format!("step `{step}` names no fluid region `{name}`")))?;
    let material = model
        .material(&region.material)
        .ok_or_else(|| params(format!("fluid region `{name}`: material `{}` is not in the model", region.material)))?;
    let (density, viscosity) = match (material.density, material.fluid.as_ref()) {
        (Some(density), Some(ModelFluid::Newtonian { viscosity })) => (density, *viscosity),
        _ => return Err(params(format!("fluid region `{name}`: material `{}` is not a Newtonian fluid with a density", region.material))),
    };
    let classification = model.classification();
    let cells = Cells::of_region(model, name, &region.bodies, limits)?;
    let (mut boundary, mask) = boundary_faces(&cells, classification)?;
    let pairing = match region.depth {
        Depth::Auto => two_dimensional(&cells, &mask)?,
        Depth::ThreeDimensional => None,
    };

    // Patch numbers: the rows, then each periodic pair's two sides, then the two front and back faces of a
    // one-cell-deep mesh, then the walls at rest (last, so they are left out when no face is left for them).
    let rows = region.boundaries.len();
    let paired = rows + 2 * region.periodic.len();
    let walls = paired + if pairing.is_some() { 2 } else { 0 };
    let sides = patch_sides(region);
    let matched: BTreeMap<u32, Option<usize>> =
        boundary.iter().filter_map(|f| f.tag).collect::<BTreeSet<u32>>().into_iter().map(|tag| (tag, side_of(classification, &sides, tag))).collect();
    if let Some(pg) = &pairing {
        for f in &boundary {
            let Some(side) = f.tag.and_then(|t| matched.get(&t).copied().flatten()) else { continue };
            if pg.role(f) != Role::Free {
                let what = sides.get(side).map_or("a boundary", |s| s.what.as_str());
                return Err(params(format!(
                    "{what} of fluid region `{name}` names faces of the two-dimensional front and back, which are paired periodic; leave them out, or set the region's depth to three_dimensional"
                )));
            }
        }
    }
    let mut counts = vec![0usize; walls + 1];
    let mut sums = vec![[0.0; 3]; walls + 1];
    for f in boundary.iter_mut() {
        let role = pairing.as_ref().map_or(Role::Free, |pg| pg.role(f));
        f.patch = match role {
            Role::Front => paired,
            Role::Back => paired + 1,
            Role::Free => f.tag.and_then(|t| matched.get(&t).copied().flatten()).map_or(walls, |s| sides.get(s).map_or(walls, |s| s.patch)),
        };
        if let (Some(c), Some(s)) = (counts.get_mut(f.patch), sums.get_mut(f.patch)) {
            *c += 1;
            *s = add(*s, f.centre);
        }
    }
    for side in &sides {
        if counts.get(side.patch).copied().unwrap_or(0) == 0 {
            return Err(params(format!("{} of fluid region `{name}` selects no boundary face", side.what)));
        }
    }

    let mut patches = Vec::with_capacity(walls + 1);
    let count = |patch: usize| counts.get(patch).copied().unwrap_or(0);
    for (r, row) in region.boundaries.iter().enumerate() {
        patches.push(Patch { name: names_of(&row.faces), kind: patch_kind(&row.condition), faces: count(r) });
    }
    for (p, pair) in region.periodic.iter().enumerate() {
        patches.push(Patch { name: names_of(&pair.a), kind: PatchKind::Periodic, faces: count(rows + 2 * p) });
        patches.push(Patch { name: names_of(&pair.b), kind: PatchKind::Periodic, faces: count(rows + 2 * p + 1) });
    }
    if pairing.is_some() {
        patches.push(Patch { name: "front".into(), kind: PatchKind::Periodic, faces: count(paired) });
        patches.push(Patch { name: "back".into(), kind: PatchKind::Periodic, faces: count(paired + 1) });
    }
    if count(walls) > 0 {
        patches.push(Patch { name: "walls".into(), kind: PatchKind::Wall, faces: count(walls) });
    }

    // The reference speed U: the largest inflow or moving-wall speed, or a rotating wall's |spin| r_max.
    let mut speed = 0.0_f64;
    for (r, row) in region.boundaries.iter().enumerate() {
        let moving = match row.condition {
            RegionCondition::Inflow { velocity, .. } | RegionCondition::MovingWall { velocity } => norm(velocity),
            RegionCondition::RotatingWall { spin, about } => {
                let r_max = match unit(spin) {
                    None => 0.0,
                    Some(axis) => boundary
                        .iter()
                        .filter(|f| f.patch == r)
                        .map(|f| {
                            let d = sub(f.centre, about);
                            norm(sub(d, scale(axis, dot(d, axis))))
                        })
                        .fold(0.0, f64::max),
                };
                norm(spin) * r_max
            }
            RegionCondition::Wall {} | RegionCondition::Outflow { .. } => 0.0,
        };
        speed = speed.max(moving);
    }
    if !(speed.is_finite() && speed > 0.0) {
        return Err(params(format!(
            "fluid region `{name}` has no inflow or moving wall, so it has no flow speed to set its time step and sound speed"
        )));
    }

    let mach = region.mach.unwrap_or(DEFAULT_MACH);
    let sound_speed = Derived { value: speed / mach, rule: "U / Mach" };
    let fluid =
        Fluid { density, sound_speed: sound_speed.value, viscosity: viscosity / density, bulk_viscosity: 0.0, body_force: region.acceleration };

    // The flow direction is the first inflow's; the start-up ramp and the 2D reference length follow it.
    let inflow = region.boundaries.iter().enumerate().find_map(|(r, row)| match row.condition {
        RegionCondition::Inflow { velocity, gust } => Some((r, velocity, gust)),
        _ => None,
    });
    let flow_direction = match inflow {
        Some((r, velocity, _)) => Some(unit(velocity).ok_or_else(|| {
            params(format!("boundary row {} of fluid region `{name}` is an inflow with no velocity: give it a velocity, or make it a wall", r + 1))
        })?),
        None => None,
    };
    let ramp = match (flow.ramp, flow_direction) {
        (Some(t), _) => Derived { value: t, rule: "given" },
        (None, None) => Derived { value: 0.0, rule: "no inflow" },
        (None, Some(dir)) => {
            let (lo, hi) = extent(cells.points.iter().map(|&p| dot(p, dir)));
            Derived { value: RAMP_ACOUSTIC_PERIODS * 4.0 * (hi - lo) / sound_speed.value, rule: "nine acoustic periods" }
        }
    };

    // The periodic pair of a one-cell-deep mesh, and the explicit pairs: patch b's faces are patch a's moved by shift.
    let mut periodic = Vec::with_capacity(region.periodic.len() + 1);
    for p in 0..region.periodic.len() {
        let (a, b) = (rows + 2 * p, rows + 2 * p + 1);
        let shift = sub(mean_of(&sums, &counts, b), mean_of(&sums, &counts, a));
        periodic.push(Periodic { a: patch16(a)?, b: patch16(b)?, shift });
    }
    if let Some(pg) = &pairing {
        periodic.push(Periodic { a: patch16(paired)?, b: patch16(paired + 1)?, shift: scale(pg.normal, -pg.depth) });
    }

    let mut conditions = Vec::with_capacity(walls + 1);
    for (r, row) in region.boundaries.iter().enumerate() {
        let condition = match row.condition {
            RegionCondition::Wall {} => Condition::wall([0.0; 3]),
            RegionCondition::MovingWall { velocity } => Condition::wall(velocity),
            RegionCondition::RotatingWall { spin, about } => Condition::rotating_wall(spin, about),
            RegionCondition::Inflow { velocity, gust } => {
                let normal = pairing.as_ref().map(|pg| pg.normal);
                let gust = gust_velocity(velocity, gust, normal);
                let ramp = ramp.value;
                Condition::Inflow { velocity: Box::new(move |_: [f64; 3]| velocity), start: Some(Start { ramp, gust }) }
            }
            RegionCondition::Outflow { pressure } => Condition::Outflow { pressure },
        };
        conditions.push((patch16(r)?, condition));
    }
    if count(walls) > 0 {
        conditions.push((patch16(walls)?, Condition::wall([0.0; 3])));
    }

    let mut boundary_tags = Vec::with_capacity(boundary.len());
    for f in &boundary {
        let local = u8::try_from(f.local).map_err(|_| internal("face number"))?;
        boundary_tags.push((index32(f.cell)?, local, patch16(f.patch)?));
    }
    let mesh = Mesh::new(&cells.points, &cells.kinds, &cells.conn, &boundary_tags, &periodic, limits)?;
    let boundaries = Boundaries::new(&mesh, conditions)?
        .with_layers(Layers { layers: absorbing_layers(region, name, &boundary, &cells, &mesh, classification)?, ramp: ramp.value })?;

    let viscous = Solver::viscous_time_step(&mesh, &boundaries, &fluid)?;
    let convective = CONVECTIVE_NUMBER * smallest_cell(&mesh) / (SPEED_FACTOR * speed);
    let dt = match flow.time_step {
        Some(t) => Derived { value: t, rule: "given" },
        None if viscous < convective => Derived { value: viscous, rule: "viscous limit" },
        None => Derived { value: convective, rule: "convective limit" },
    };

    // Drag is along the flow, lift across it (in the plane of a 2D case); without an inflow no coefficients are taken.
    let normal = pairing.as_ref().map(|pg| pg.normal);
    let reference = match (flow_direction, &flow.reference) {
        (None, _) => None,
        (Some(dir), given) => {
            let lift = across(dir, normal).ok_or_else(|| internal("a direction across the flow"))?;
            match (given, &pairing) {
                (Some(r), _) => Some(Reference { density, speed: r.speed, length: r.length, depth: r.depth, drag: dir, lift }),
                (None, Some(pg)) => {
                    let walls_only = boundary.iter().filter(|f| patches.get(f.patch).is_some_and(|p| is_wall(p.kind)));
                    let (lo, hi) = extent(walls_only.map(|f| dot(f.centre, lift)));
                    if lo > hi {
                        return Err(params(format!("fluid region `{name}` has no wall to set the reference length across the flow")));
                    }
                    Some(Reference { density, speed, length: hi - lo, depth: pg.depth, drag: dir, lift })
                }
                (None, None) => None,
            }
        }
    };

    Ok(FvCase {
        mesh,
        boundaries,
        fluid,
        cells: cells.labels,
        patches,
        periodic,
        two_dimensional: pairing.as_ref().map(|pg| TwoD { normal: pg.normal, depth: pg.depth }),
        dt,
        sound_speed,
        ramp,
        reference,
        end_time: flow.end_time,
        initial_velocity: region.initial_velocity,
        frames: flow.frames,
        frames_from: flow.frames_from.unwrap_or(0.0),
        probes: flow.probes.clone(),
    })
}

fn params(message: impl Into<String>) -> EngineError {
    EngineError::Params(message.into())
}

fn internal(what: &str) -> EngineError {
    EngineError::FiniteVolume(fieldcraft_fv::Error::Internal(format!("finite-volume case: {what} out of range")))
}

fn index32(i: usize) -> Result<u32> {
    u32::try_from(i).map_err(|_| EngineError::FiniteVolume(fieldcraft_fv::Error::Limit(format!("index {i} exceeds the 32-bit range"))))
}

fn patch16(p: usize) -> Result<u16> {
    u16::try_from(p).map_err(|_| EngineError::FiniteVolume(fieldcraft_fv::Error::Limit(format!("patch {p} exceeds the 16-bit range"))))
}

type V3 = [f64; 3];

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// The unit vector along `a`; None for a zero or non-finite vector.
fn unit(a: V3) -> Option<V3> {
    let n = norm(a);
    (n.is_finite() && n > 0.0).then(|| scale(a, 1.0 / n))
}

/// The mean of points (a face's or a cell's corners: never empty).
fn mean(points: &[V3]) -> V3 {
    scale(points.iter().fold([0.0; 3], |s, &p| add(s, p)), 1.0 / points.len() as f64)
}

/// The (min, max) of values; (+∞, −∞) for none.
fn extent(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)))
}

/// The vector area of a polygon (Newell's formula): its length is the area, its direction the right-hand normal.
fn newell(x: &[V3]) -> V3 {
    x.iter().zip(x.iter().cycle().skip(1)).fold([0.0; 3], |n, (&p, &q)| add(n, cross(p, q)))
}

fn mean_of(sums: &[V3], counts: &[usize], patch: usize) -> V3 {
    match (sums.get(patch), counts.get(patch)) {
        (Some(&s), Some(&c)) if c > 0 => scale(s, 1.0 / c as f64),
        _ => [0.0; 3],
    }
}

fn is_cell(kind: ElementKind) -> bool {
    matches!(kind, ElementKind::Hex8 | ElementKind::Wedge6)
}

/// Whether a body is `of` or one of its pieces (`Air/a` within `Air`).
fn body_within(body: &str, of: &str) -> bool {
    body == of || body.strip_prefix(of).is_some_and(|rest| rest.starts_with('/'))
}

fn in_bodies(classification: &Classification, label: u32, bodies: &[String]) -> bool {
    let body = classification.elements().get(&label).and_then(|t| t.region).and_then(|tag| classification.entity(tag));
    body.is_some_and(|g| bodies.iter().any(|want| body_within(&g.body, want)))
}

/// Whether a region of these `bodies` (none: the whole mesh) takes element `label`, of this kind, as a cell.
pub(crate) fn takes(classification: &Classification, bodies: &[String], label: u32, kind: ElementKind) -> bool {
    if bodies.is_empty() { is_cell(kind) } else { in_bodies(classification, label, bodies) }
}

/// The cells of a region, as the solver takes them.
struct Cells {
    labels: Vec<u32>,
    kinds: Vec<ElementKind>,
    /// Cell `c`'s nodes are `conn[ptr[c]..ptr[c + 1]]`: dense point indices, in model order.
    ptr: Vec<usize>,
    conn: Vec<u32>,
    points: Vec<V3>,
}

impl Cells {
    fn of_region(model: &Model, name: &str, bodies: &[String], limits: &Limits) -> Result<Cells> {
        let classification = model.classification();
        let mut chosen: Vec<(u32, ElementKind, &[u32])> = Vec::new();
        for (&label, el) in model.elements() {
            if !takes(classification, bodies, label, el.kind) {
                continue;
            }
            if !is_cell(el.kind) {
                return Err(params(format!(
                    "fluid region `{name}` takes hex8 and wedge6 cells, but element {label} in its bodies is a {}",
                    el.kind.name()
                )));
            }
            if chosen.len() >= limits.max_cells {
                return Err(EngineError::FiniteVolume(fieldcraft_fv::Error::Limit(format!(
                    "a finite-volume mesh has at most {} cells; fluid region `{name}` has more",
                    limits.max_cells
                ))));
            }
            chosen.push((label, el.kind, el.nodes.as_slice()));
        }
        if chosen.is_empty() {
            return Err(params(format!("fluid region `{name}` has no cells: mesh its bodies with hex8 or wedge6 elements")));
        }

        let used: BTreeSet<u32> = chosen.iter().flat_map(|(_, _, nodes)| nodes.iter().copied()).collect();
        let mut index: BTreeMap<u32, u32> = BTreeMap::new();
        let mut points = Vec::with_capacity(used.len());
        for &label in &used {
            let node = model.node(label).ok_or_else(|| params(format!("fluid region `{name}`: node {label} of its cells is not in the model")))?;
            index.insert(label, index32(points.len())?);
            points.push(node.xyz);
        }

        let mut labels = Vec::with_capacity(chosen.len());
        let mut kinds = Vec::with_capacity(chosen.len());
        let mut ptr = Vec::with_capacity(chosen.len() + 1);
        let mut conn = Vec::new();
        ptr.push(0);
        for (label, kind, nodes) in chosen {
            for n in nodes {
                conn.push(*index.get(n).ok_or_else(|| internal("node label"))?);
            }
            labels.push(label);
            kinds.push(kind);
            ptr.push(conn.len());
        }
        Ok(Cells { labels, kinds, ptr, conn, points })
    }

    fn len(&self) -> usize {
        self.labels.len()
    }

    fn kind(&self, c: usize) -> Result<ElementKind> {
        self.kinds.get(c).copied().ok_or_else(|| internal("cell"))
    }

    fn nodes(&self, c: usize) -> &[u32] {
        match (self.ptr.get(c), self.ptr.get(c + 1)) {
            (Some(&a), Some(&b)) => self.conn.get(a..b).unwrap_or(&[]),
            _ => &[],
        }
    }

    /// The dense point indices of face `k` of cell `c`, in the face's order.
    fn face_ids(&self, c: usize, k: usize) -> Result<Vec<u32>> {
        let corners = self.kind(c)?.faces().get(k).ok_or_else(|| internal("face number"))?;
        let nodes = self.nodes(c);
        corners.iter().map(|&i| nodes.get(i).copied().ok_or_else(|| internal("node position"))).collect()
    }

    fn face_points(&self, c: usize, k: usize) -> Result<Vec<V3>> {
        self.face_ids(c, k)?.into_iter().map(|id| self.points.get(id as usize).copied().ok_or_else(|| internal("point"))).collect()
    }

    /// The vertex mean of a cell's corners.
    fn centre(&self, c: usize) -> Result<V3> {
        let pts: Vec<V3> =
            self.nodes(c).iter().map(|&id| self.points.get(id as usize).copied().ok_or_else(|| internal("point"))).collect::<Result<_>>()?;
        Ok(mean(&pts))
    }
}

/// The geometry tag of face `face` of an element (the classification's face number is 1-based).
fn face_tag(classification: &Classification, label: u32, face: usize) -> Option<u32> {
    let number = u8::try_from(face + 1).ok()?;
    classification.elements().get(&label)?.faces.get(&number).copied()
}

/// A boundary face of the cells: its cell and face number, its geometry face's tag, its centre (the mean of its
/// corners) and the patch it is assigned to.
struct BoundaryFace {
    cell: usize,
    local: usize,
    tag: Option<u32>,
    centre: V3,
    patch: usize,
}

/// The boundary faces, sorted by cell and face number, and per cell a bit per boundary face.
fn boundary_faces(cells: &Cells, classification: &Classification) -> Result<(Vec<BoundaryFace>, Vec<u8>)> {
    // A face is shared by two cells when its sorted corners match; one entry is a boundary face.
    let mut entries: Vec<([u32; 4], usize, usize)> = Vec::new();
    for c in 0..cells.len() {
        for k in 0..cells.kind(c)?.faces().len() {
            let mut ids = cells.face_ids(c, k)?;
            ids.sort_unstable();
            let mut key = [u32::MAX; 4];
            for (slot, id) in key.iter_mut().zip(ids) {
                *slot = id;
            }
            entries.push((key, c, k));
        }
    }
    entries.sort_unstable();
    let mut boundary = Vec::new();
    for (idx, e) in entries.iter().enumerate() {
        let before = idx.checked_sub(1).and_then(|p| entries.get(p)).map(|x| x.0);
        let after = entries.get(idx + 1).map(|x| x.0);
        if before != Some(e.0) && after != Some(e.0) {
            let (_, c, k) = *e;
            let label = cells.labels.get(c).copied().ok_or_else(|| internal("cell label"))?;
            boundary.push(BoundaryFace {
                cell: c,
                local: k,
                tag: face_tag(classification, label, k),
                centre: mean(&cells.face_points(c, k)?),
                patch: 0,
            });
        }
    }
    boundary.sort_unstable_by_key(|f| (f.cell, f.local));
    let mut mask = vec![0u8; cells.len()];
    for f in &boundary {
        if let Some(bits) = mask.get_mut(f.cell) {
            *bits |= 1 << f.local;
        }
    }
    Ok((boundary, mask))
}

/// Opposite local faces of a cell (hex8: three pairs; wedge6: the two triangles).
fn opposite_pairs(kind: ElementKind) -> &'static [(usize, usize)] {
    match kind {
        ElementKind::Hex8 => &[(0, 1), (2, 4), (3, 5)],
        ElementKind::Wedge6 => &[(0, 1)],
        _ => &[],
    }
}

/// A one-cell-deep mesh between two parallel planes: its unit normal (from the back plane toward the front), its
/// depth, and per cell the local faces of its front and back.
struct Pairing {
    normal: V3,
    depth: f64,
    /// (front, back) local face of each cell.
    pairs: Vec<(usize, usize)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    Front,
    Back,
    Free,
}

impl Pairing {
    fn role(&self, face: &BoundaryFace) -> Role {
        match self.pairs.get(face.cell) {
            Some(&(front, _)) if front == face.local => Role::Front,
            Some(&(_, back)) if back == face.local => Role::Back,
            _ => Role::Free,
        }
    }
}

/// Whether every cell has exactly one opposite pair of boundary faces and the two pairs' faces lie on two planes
/// across the cells, `PERIODIC_MATCH` of the shortest edge apart: the mesh is one cell deep. None otherwise.
fn two_dimensional(cells: &Cells, mask: &[u8]) -> Result<Option<Pairing>> {
    let mut opposite = Vec::with_capacity(cells.len());
    for c in 0..cells.len() {
        let bits = mask.get(c).copied().unwrap_or(0);
        let mut found = opposite_pairs(cells.kind(c)?).iter().filter(|&&(i, j)| bits & (1 << i) != 0 && bits & (1 << j) != 0);
        match (found.next(), found.next()) {
            (Some(&pair), None) => opposite.push(pair),
            _ => return Ok(None),
        }
    }
    let Some(&(first, _)) = opposite.first() else { return Ok(None) };
    let first_face = cells.face_points(0, first)?;
    let Some(n) = unit(newell(&first_face)) else { return Ok(None) };
    let n = if dot(sub(mean(&first_face), cells.centre(0)?), n) < 0.0 { scale(n, -1.0) } else { n };

    let mut min_edge = f64::INFINITY;
    let mut deviation = 0.0_f64;
    let (mut gap_min, mut gap_max) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut pairs = Vec::with_capacity(cells.len());
    for (c, &(i, j)) in opposite.iter().enumerate() {
        let centre = cells.centre(c)?;
        let (fi, fj) = (cells.face_points(c, i)?, cells.face_points(c, j)?);
        let (di, dj) = (dot(sub(mean(&fi), centre), n), dot(sub(mean(&fj), centre), n));
        if di * dj >= 0.0 {
            return Ok(None);
        }
        let ((front, front_pts), (back, back_pts)) = if di > 0.0 { ((i, fi), (j, fj)) } else { ((j, fj), (i, fi)) };
        for face in [&front_pts, &back_pts] {
            let base = face[0];
            for &x in face.iter() {
                deviation = deviation.max(dot(sub(x, base), n).abs());
            }
            for (a, b) in face.iter().zip(face.iter().cycle().skip(1)) {
                min_edge = min_edge.min(norm(sub(*b, *a)));
            }
        }
        let gap = dot(sub(front_pts[0], back_pts[0]), n);
        gap_min = gap_min.min(gap);
        gap_max = gap_max.max(gap);
        pairs.push((front, back));
    }
    let tolerance = PERIODIC_MATCH * min_edge;
    if deviation > tolerance || gap_max - gap_min > tolerance || gap_min <= 0.0 {
        return Ok(None);
    }
    Ok(Some(Pairing { normal: n, depth: gap_min, pairs }))
}

/// One side of a boundary row or a periodic pair: the geometry it names and the patch its faces go to.
struct PatchSide<'a> {
    refs: &'a [GeometryRef],
    patch: usize,
    /// What the side is, for the errors that name it ("boundary row 2", "periodic pair 1, side a").
    what: String,
}

fn patch_sides(region: &FluidRegion) -> Vec<PatchSide<'_>> {
    let rows = region.boundaries.len();
    let mut sides: Vec<PatchSide<'_>> = region
        .boundaries
        .iter()
        .enumerate()
        .map(|(r, row)| PatchSide { refs: &row.faces, patch: r, what: format!("boundary row {}", r + 1) })
        .collect();
    for (p, pair) in region.periodic.iter().enumerate() {
        sides.push(PatchSide { refs: &pair.a, patch: rows + 2 * p, what: format!("periodic pair {}, side a", p + 1) });
        sides.push(PatchSide { refs: &pair.b, patch: rows + 2 * p + 1, what: format!("periodic pair {}, side b", p + 1) });
    }
    sides
}

/// Whether a geometry reference of a side names a face (the body, or a body it is a part of; the face's name or a
/// piece of it).
fn names(g: &GeometryRef, face: &GeometryRef) -> bool {
    body_within(&face.body, &g.body) && GeometryRef { body: face.body.clone(), entity: g.entity.clone() }.selects(face)
}

/// The first side that names the geometry face `tag`.
fn side_of(classification: &Classification, sides: &[PatchSide<'_>], tag: u32) -> Option<usize> {
    let face = classification.entity(tag)?;
    sides.iter().position(|s| s.refs.iter().any(|g| names(g, face)))
}

/// The region's absorbing layers with the planes of their faces.
fn absorbing_layers(
    region: &FluidRegion,
    name: &str,
    boundary: &[BoundaryFace],
    cells: &Cells,
    mesh: &Mesh,
    classification: &Classification,
) -> Result<Vec<Layer>> {
    // Sound square to an inflow meets the far field's pressure too: the one the flow leaves at.
    let outflows: Vec<f64> = region
        .boundaries
        .iter()
        .filter_map(|r| match r.condition {
            RegionCondition::Outflow { pressure } => Some(pressure),
            _ => None,
        })
        .collect();
    let outflow = outflows.first().copied().unwrap_or(0.0);
    let mut layers = Vec::with_capacity(region.layers.len());
    for l in &region.layers {
        let refused = |why: &str| params(format!("the absorbing layer on {} of fluid region `{name}` {why}", l.face));
        let named: Vec<&BoundaryFace> =
            boundary.iter().filter(|f| f.tag.and_then(|t| classification.entity(t)).is_some_and(|e| names(&l.face, e))).collect();
        let faces: Vec<_> = named.iter().filter_map(|f| mesh.faces().get(mesh.local_face(f.cell, f.local)?)).collect();
        let area = faces.iter().fold([0.0; 3], |s, f| add(s, f.area));
        let normal = unit(area).ok_or_else(|| refused("has no boundary face of the cells, or one that closes on itself"))?;
        // A face of another row by a name of its own (a piece of this one) has that row's far field.
        let row = region.boundaries.iter().position(|r| r.faces.contains(&l.face));
        if named.iter().any(|f| Some(f.patch) != row) {
            return Err(refused("covers faces that another boundary row takes: give each its own layer"));
        }
        // From one of the centres, so a region far from the origin loses no digits.
        let from = faces.first().map(|f| f.centre).unwrap_or_default();
        let point = add(from, scale(faces.iter().fold([0.0; 3], |s, f| add(s, sub(f.centre, from))), 1.0 / faces.len() as f64));
        let mut flat = faces.iter().all(|f| dot(f.area, normal) >= (1.0 - FLATNESS) * norm(f.area));
        for f in &named {
            // The corners too: a warped face has its centre on its own mean plane.
            flat &= cells.face_points(f.cell, f.local)?.iter().all(|x| dot(sub(*x, point), normal).abs() <= FLATNESS * l.width);
        }
        if !flat {
            return Err(refused("needs a flat face: the layer is measured from its plane"));
        }
        let (velocity, pressure) = match (region.condition_of(&l.face), l.reference_velocity) {
            (Some(RegionCondition::Inflow { .. }), _) if outflows.iter().any(|p| *p != outflow) => {
                return Err(refused("is on an inflow, and takes the outflow's pressure as the far field's: the outflows' pressures differ"));
            }
            (Some(RegionCondition::Inflow { velocity, .. }), _) => (*velocity, outflow),
            (Some(RegionCondition::Outflow { pressure }), Some(v)) => (v, *pressure),
            _ => return Err(refused("is on no inflow or outflow")),
        };
        layers.push(Layer { point, normal, width: l.width, reflection: l.reflection, velocity, pressure });
    }
    Ok(layers)
}

fn names_of(refs: &[GeometryRef]) -> String {
    refs.iter().map(|g| g.entity.name().unwrap_or(g.body.as_str())).collect::<Vec<_>>().join(", ")
}

fn patch_kind(condition: &RegionCondition) -> PatchKind {
    match condition {
        RegionCondition::Wall {} => PatchKind::Wall,
        RegionCondition::MovingWall { .. } => PatchKind::MovingWall,
        RegionCondition::RotatingWall { .. } => PatchKind::RotatingWall,
        RegionCondition::Inflow { .. } => PatchKind::Inflow,
        RegionCondition::Outflow { .. } => PatchKind::Outflow,
    }
}

fn is_wall(kind: PatchKind) -> bool {
    matches!(kind, PatchKind::Wall | PatchKind::MovingWall | PatchKind::RotatingWall)
}

/// The start-up gust of an inflow: `gust` of its speed, across the flow (in the plane of a one-cell-deep mesh, along
/// n × v̂; otherwise along the unit vector of the coordinate axis least aligned with v̂). Zero without a gust.
fn gust_velocity(velocity: V3, gust: Option<f64>, normal: Option<V3>) -> V3 {
    let (Some(g), Some(dir)) = (gust, unit(velocity)) else { return [0.0; 3] };
    across(dir, normal).map_or([0.0; 3], |a| scale(a, g * norm(velocity)))
}

/// The unit direction across the flow direction `dir`: in the plane of a 2D case (`normal` its depth direction), else
/// the coordinate axis least aligned with `dir` made normal to it (lowest index on a tie).
fn across(dir: V3, normal: Option<V3>) -> Option<V3> {
    match normal {
        Some(n) => unit(cross(n, dir)),
        None => {
            let axis = (0..3).min_by(|&a, &b| dir[a].abs().total_cmp(&dir[b].abs())).unwrap_or(0);
            let e = [0usize, 1, 2].map(|i| if i == axis { 1.0 } else { 0.0 });
            unit(sub(e, scale(dir, dot(e, dir))))
        }
    }
}

/// The smallest cell size: the least of volume over largest face area.
pub(crate) fn smallest_cell(mesh: &Mesh) -> f64 {
    mesh.volumes()
        .iter()
        .enumerate()
        .map(|(c, &volume)| {
            let largest = mesh.faces_of(c).iter().filter_map(|&f| mesh.faces().get(f as usize)).map(|face| norm(face.area)).fold(0.0_f64, f64::max);
            volume / largest
        })
        .fold(f64::INFINITY, f64::min)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::Session;
    use fieldcraft_fv::boundary::Condition;
    use fieldcraft_fv::mesh::Side;
    use fieldcraft_model::steps::FluidFv;
    use fieldcraft_model::{
        Depth, Fluid as ModelFluid, FluidRegion, GeometryRef, Material, Procedure, RegionBoundary, RegionCondition, RegionLayer, Step,
    };
    use serde_json::json;

    const CORNERS: [[f64; 3]; 8] =
        [[0., 0., 0.], [4., 0., 0.], [4., 2., 0.], [0., 2., 0.], [0., 0., 0.1], [4., 0., 0.1], [4., 2., 0.1], [0., 2., 0.1]];

    pub(crate) fn air() -> Material {
        Material { density: Some(1.2), fluid: Some(ModelFluid::Newtonian { viscosity: 1.8e-5 }), ..Material::default() }
    }

    pub(crate) fn limits() -> Limits {
        Limits {
            max_cells: Limits::MAX_CELLS,
            max_steps: Limits::MAX_STEPS,
            max_line_cells: Limits::MAX_LINE_CELLS,
            max_solve_iterations: Limits::MAX_SOLVE_ITERATIONS,
        }
    }

    /// A 4 × 2 × 0.1 m block `Wake`: `front`/`back` on the thin direction, `left`/`right` along x, `bottom`/`top` along y.
    pub(crate) fn wake(divisions: [usize; 3]) -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.model.add_material("Air", air()).unwrap();
        s.execute(
            "mesh.block",
            &json!({
                "body": "Wake", "kind": "hex8", "corners": CORNERS, "divisions": divisions,
                "faces": {"1": "front", "2": "back", "3": "bottom", "4": "right", "5": "top", "6": "left"}
            }),
        )
        .unwrap();
        s
    }

    pub(crate) fn row(face: &str, condition: RegionCondition) -> RegionBoundary {
        RegionBoundary { faces: vec![GeometryRef::face("Wake", face).unwrap()], condition }
    }

    pub(crate) fn region(boundaries: Vec<RegionBoundary>) -> FluidRegion {
        FluidRegion {
            material: "Air".into(),
            bodies: vec![],
            boundaries,
            periodic: vec![],
            layers: vec![],
            depth: Depth::Auto,
            initial_velocity: [0.0; 3],
            acceleration: [0.0; 3],
            mach: None,
        }
    }

    pub(crate) fn flow(time_step: Option<f64>, ramp: Option<f64>) -> FluidFv {
        FluidFv {
            domain: "Wake".into(),
            end_time: 1.0,
            time_step,
            frames: 10,
            frames_from: None,
            ramp,
            reference: None,
            probes: vec![],
            vorticity_range: None,
        }
    }

    pub(crate) fn with_flow(mut s: Session, r: FluidRegion, f: FluidFv) -> Session {
        s.model.add_fluid_region("Wake", r).unwrap();
        s.model.add_step(Step::new("Flow", Procedure::FluidFv(f)), None).unwrap();
        s
    }

    /// The channel with an inflow on `left` and an outflow on `right`: the flow along +x, 1 m/s.
    pub(crate) fn channel(divisions: [usize; 3]) -> Session {
        let r = region(vec![
            row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
            row("right", RegionCondition::Outflow { pressure: 0.0 }),
        ]);
        with_flow(wake(divisions), r, flow(None, None))
    }

    pub(crate) fn built(s: &Session) -> FvCase {
        case(&s.model, "Flow", &limits()).unwrap()
    }

    fn patch(c: &FvCase, name: &str) -> usize {
        c.patches.iter().position(|p| p.name == name).unwrap()
    }

    #[test]
    fn a_one_cell_deep_block_is_two_dimensional() {
        let c = built(&channel([8, 4, 1]));
        let two = c.two_dimensional.unwrap();
        assert!((two.depth - 0.1).abs() < 1e-12, "depth {}", two.depth);
        assert!((two.normal[2].abs() - 1.0).abs() < 1e-12, "normal {:?}", two.normal);
        assert_eq!(c.mesh.cells(), 32);
        assert_eq!(c.periodic.len(), 1);
        assert_eq!(c.patches[patch(&c, "front")].kind, PatchKind::Periodic);
        assert_eq!(c.patches[patch(&c, "back")].kind, PatchKind::Periodic);
        assert_eq!(c.patches[patch(&c, "walls")].faces, 16, "bottom and top");
    }

    #[test]
    fn two_cells_deep_is_not_paired() {
        let c = built(&channel([8, 4, 2]));
        assert!(c.two_dimensional.is_none());
        assert!(c.periodic.is_empty());
        assert_eq!(c.patches[patch(&c, "walls")].faces, 96, "front and back are walls");
    }

    #[test]
    fn derived_settings_follow_their_rules() {
        let c = built(&channel([8, 4, 1]));
        assert_eq!(c.sound_speed.rule, "U / Mach");
        assert!((c.sound_speed.value - 100.0).abs() < 1e-9, "U / 0.01");
        assert_eq!(c.ramp.rule, "nine acoustic periods");
        assert!((c.ramp.value - 9.0 * 4.0 * 4.0 / 100.0).abs() < 1e-12, "9 · 4L / c with L = 4 m: {}", c.ramp.value);
        // Convective limit: ½ h_min / (2 U) with h_min = V / largest face = 0.025 / 0.25 = 0.1 m.
        assert_eq!(c.dt.rule, "convective limit");
        assert!((c.dt.value - 0.025).abs() < 1e-9, "dt {}", c.dt.value);

        let given = built(&with_flow(
            wake([8, 4, 1]),
            region(vec![row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None })]),
            flow(Some(0.01), Some(0.3)),
        ));
        assert_eq!((given.dt.value, given.dt.rule), (0.01, "given"));
        assert_eq!((given.ramp.value, given.ramp.rule), (0.3, "given"));
    }

    #[test]
    fn an_absorbing_layer_takes_its_faces_plane_and_far_field() {
        let mut r = region(vec![
            row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
            row("right", RegionCondition::Outflow { pressure: 0.25 }),
        ]);
        let layer = |name: &str, width, reference_velocity| RegionLayer {
            face: GeometryRef::face("Wake", name).unwrap(),
            width,
            reflection: 0.01,
            reference_velocity,
        };
        r.layers = vec![layer("left", 0.5, None), layer("right", 1.0, Some([0.8, 0.0, 0.0]))];
        // Outflows at two pressures leave an inflow's layer no far field; an outflow's layer has its own.
        let mut two = r.clone();
        two.boundaries.push(row("top", RegionCondition::Outflow { pressure: 0.5 }));
        let e = case(&with_flow(wake([8, 4, 1]), two.clone(), flow(None, None)).model, "Flow", &limits()).err().unwrap().to_string();
        assert!(e.contains("pressures differ"), "{e}");
        two.layers.remove(0);
        assert_eq!(built(&with_flow(wake([8, 4, 1]), two, flow(None, None))).boundaries.layers().layers[0].pressure, 0.25);
        let c = built(&with_flow(wake([8, 4, 1]), r, flow(None, Some(0.3))));
        let layers = c.boundaries.layers();
        assert_eq!(layers.ramp, 0.3, "the far field rises with the inflow");
        let [inlet, outlet] = layers.layers.as_slice() else { panic!("two layers: {layers:?}") };
        assert!((inlet.normal[0] + 1.0).abs() < 1e-12 && inlet.point[0].abs() < 1e-12, "{inlet:?}");
        assert!((outlet.normal[0] - 1.0).abs() < 1e-12 && (outlet.point[0] - 4.0).abs() < 1e-12, "{outlet:?}");
        assert_eq!((inlet.velocity, inlet.pressure, inlet.width), ([1.0, 0.0, 0.0], 0.25, 0.5));
        assert_eq!((outlet.velocity, outlet.pressure, outlet.width), ([0.8, 0.0, 0.0], 0.25, 1.0));
    }

    #[test]
    fn the_gust_is_across_the_flow_in_the_plane() {
        let r = region(vec![row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: Some(0.05) })]);
        let c = built(&with_flow(wake([8, 4, 1]), r, flow(None, None)));
        let p = patch(&c, "left");
        let idx = c.mesh.faces().iter().position(|f| f.side == Side::Patch(p as u16)).unwrap();
        let condition: &Condition = c.boundaries.at_face(&c.mesh, idx).unwrap();
        let v = condition.velocity(c.mesh.faces()[idx].centre, c.ramp.value / 2.0).unwrap();
        assert!((v[0] - 0.5).abs() < 1e-12, "half the speed at half the ramp: {v:?}");
        assert!((v[1].abs() - 0.05).abs() < 1e-12, "the gust across the stream: {v:?}");
        assert!(v[2].abs() < 1e-12, "{v:?}");
    }

    #[test]
    fn the_reference_length_is_the_walls_extent_across_the_flow() {
        let c = built(&channel([8, 4, 1]));
        let r = c.reference.unwrap();
        assert!((r.length - 2.0).abs() < 1e-12, "walls at y = 0 and 2: {}", r.length);
        assert!((r.depth - 0.1).abs() < 1e-12);
        assert!((r.speed - 1.0).abs() < 1e-12);
    }

    #[test]
    fn hostile_cases_are_refused() {
        let no_inflow = with_flow(wake([8, 4, 1]), region(vec![]), flow(None, None));
        assert!(matches!(case(&no_inflow.model, "Flow", &limits()), Err(EngineError::Params(_))), "no inflow or moving wall");
        // The model check says so before the solve.
        let said = |s: &Session| format!("{:?}", s.model.check());
        assert!(said(&no_inflow).contains("no inflow or moving wall"), "{}", said(&no_inflow));
        assert!(!said(&channel([8, 4, 1])).contains("no inflow"), "{}", said(&channel([8, 4, 1])));

        let mut tet = Session::default();
        tet.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        tet.model.add_material("Air", air()).unwrap();
        tet.execute("mesh.block", &json!({"body": "Tet", "kind": "tet4", "corners": CORNERS, "divisions": [2, 2, 2]})).unwrap();
        let mut r = region(vec![row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None })]);
        r.bodies = vec!["Tet".into()];
        let tet = with_flow(tet, r, flow(None, None));
        assert!(matches!(case(&tet.model, "Flow", &limits()), Err(EngineError::Params(_))), "a tet4 body is not a cell");
        assert!(said(&tet).contains("no hex8 or wedge6 elements") && said(&tet).contains("can't leave"), "{}", said(&tet));

        let nothing = with_flow(
            wake([8, 4, 1]),
            region(vec![
                row("nowhere", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
                row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
            ]),
            flow(None, None),
        );
        assert!(matches!(case(&nothing.model, "Flow", &limits()), Err(EngineError::Params(_))), "a row selecting no face");

        let mut other = channel([8, 4, 1]);
        other.model.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
        assert!(matches!(case(&other.model, "Static", &limits()), Err(EngineError::Params(_))), "not a finite-volume step");
        assert!(matches!(case(&other.model, "Missing", &limits()), Err(EngineError::Params(_))), "no such step");
    }

    #[test]
    fn a_row_on_the_paired_faces_is_refused() {
        let r = region(vec![row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }), row("front", RegionCondition::Wall {})]);
        let s = with_flow(wake([8, 4, 1]), r, flow(None, None));
        assert!(matches!(case(&s.model, "Flow", &limits()), Err(EngineError::Params(m)) if m.contains("two-dimensional")));
    }
}
