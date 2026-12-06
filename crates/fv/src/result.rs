//! A solved finite-volume step as the application keeps, shows and saves it: SI, cell fields per frame in f32,
//! histories of forces and probe points, the reference for coefficients, the run's statistics and monitors.

use serde::{Deserialize, Serialize};

use crate::{Error, Result};

/// How far a stored direction's squared length may be from 1: its three squares and two sums, each rounded once.
const UNIT_TOLERANCE: f64 = 8.0 * f64::EPSILON;

/// The solved step. Every per-cell array follows `cells`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FvResult {
    pub step: String,
    /// Model element labels of the cells, strictly ascending.
    pub cells: Vec<u32>,
    /// Model node labels of the cells' corners, strictly ascending.
    pub nodes: Vec<u32>,
    pub frames: Vec<FvFrame>,
    pub history: FvHistory,
    /// The reference of force coefficients; None when the case has no flow direction (no inflow) or, in 3D, none was given.
    pub reference: Option<Reference>,
    pub stats: FvStats,
    pub monitors: Vec<MonitorSeries>,
    pub warnings: Vec<String>,
    pub stop: StopReason,
    /// The 2D slab's normal when the mesh is one cell deep and its front and back are paired; None in 3D.
    pub normal: Option<[f64; 3]>,
    /// The labels of the cells next to a wall face, sorted: the wall layer a contour's automatic range leaves out.
    pub wall_cells: Vec<u32>,
}

/// The velocity and pressure of every cell at one time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FvFrame {
    pub time: f64,
    pub velocity: Vec<[f32; 3]>,
    pub pressure: Vec<f32>,
    /// Per cell: the component along the normal of a one-cell-deep mesh, else the magnitude.
    pub vorticity: Vec<f32>,
}

/// Sampled at `times`; `groups[g].forces[k]` is group g's force at time k, its moments about the group's point.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FvHistory {
    pub times: Vec<f64>,
    pub groups: Vec<ForceGroup>,
    pub probes: Vec<ProbeHistory>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ForceGroup {
    pub name: String,
    pub about: [f64; 3],
    pub forces: Vec<[f64; 3]>,
    pub moments: Vec<[f64; 3]>,
}

/// The velocity and pressure at a point, at each history time; `cell` is the cell the point lies in, if any.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProbeHistory {
    pub at: [f64; 3],
    pub cell: Option<u32>,
    pub velocity: Vec<[f32; 3]>,
    pub pressure: Vec<f32>,
}

/// The density, speed, length and depth the coefficients are made dimensionless with (SI).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reference {
    pub density: f64,
    pub speed: f64,
    pub length: f64,
    pub depth: f64,
    /// Unit directions of drag (along the flow) and lift (across it).
    pub drag: [f64; 3],
    pub lift: [f64; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FvStats {
    pub cells: u64,
    pub steps: u64,
    pub dt: f64,
    pub sound_speed: f64,
    pub mach: f64,
    pub line_bound: f64,
    pub sweeps: u64,
    pub backend: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MonitorSeries {
    pub id: String,
    pub times: Vec<f64>,
    pub values: Vec<f64>,
}

/// Why the run ended. Externally tagged: the results encoding reads enums by variant index, not by a tag field.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StopReason {
    Completed {},
    Cancelled { step: u64 },
    Unstable { step: u64, detail: String },
    Limit { detail: String },
}

impl StopReason {
    /// `completed`, `cancelled`, `unstable` or `limit`.
    pub fn name(&self) -> &'static str {
        match self {
            StopReason::Completed {} => "completed",
            StopReason::Cancelled { .. } => "cancelled",
            StopReason::Unstable { .. } => "unstable",
            StopReason::Limit { .. } => "limit",
        }
    }

    /// Why the run stopped unstable or at a limit; none for a completed or cancelled run.
    pub fn detail(&self) -> Option<&str> {
        match self {
            StopReason::Unstable { detail, .. } | StopReason::Limit { detail } => Some(detail.as_str()),
            StopReason::Completed {} | StopReason::Cancelled { .. } => None,
        }
    }
}

impl FvResult {
    /// Refuses a result whose arrays do not match its cells and times, or whose reference is not positive and finite.
    pub fn check(&self) -> Result<()> {
        let n = self.cells.len();
        if !self.cells.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
            return Err(Error::Invalid("the result's cells are not strictly ascending".into()));
        }
        if !self.nodes.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
            return Err(Error::Invalid("the result's nodes are not strictly ascending".into()));
        }
        for (k, frame) in self.frames.iter().enumerate() {
            if !frame.time.is_finite() {
                return Err(Error::Invalid(format!("frame {k} has the time {}, not a finite number", frame.time)));
            }
            if frame.velocity.len() != n || frame.pressure.len() != n || frame.vorticity.len() != n {
                return Err(Error::Invalid(format!(
                    "frame {k} has {} velocities, {} pressures and {} vorticities for {n} cells",
                    frame.velocity.len(),
                    frame.pressure.len(),
                    frame.vorticity.len()
                )));
            }
        }
        let times = &self.history.times;
        if !times.iter().all(|t| t.is_finite()) || !times.windows(2).all(|w| matches!(w, [a, b] if a <= b)) {
            return Err(Error::Invalid("the history times are not finite and non-decreasing".into()));
        }
        let m = times.len();
        for group in &self.history.groups {
            if group.forces.len() != m || group.moments.len() != m {
                return Err(Error::Invalid(format!(
                    "group '{}' has {} forces and {} moments for {m} history times",
                    group.name,
                    group.forces.len(),
                    group.moments.len()
                )));
            }
        }
        for probe in &self.history.probes {
            if probe.velocity.len() != m || probe.pressure.len() != m {
                return Err(Error::Invalid(format!(
                    "a probe has {} velocities and {} pressures for {m} history times",
                    probe.velocity.len(),
                    probe.pressure.len()
                )));
            }
        }
        if let Some(r) = &self.reference {
            if ![r.density, r.speed, r.length, r.depth].iter().all(|v| v.is_finite() && *v > 0.0) {
                return Err(Error::Invalid("the reference density, speed, length and depth must be positive and finite".into()));
            }
            let unit = |v: &[f64; 3]| (v.iter().map(|x| x * x).sum::<f64>() - 1.0).abs() <= UNIT_TOLERANCE;
            if !(unit(&r.drag) && unit(&r.lift)) {
                return Err(Error::Invalid("the reference drag and lift directions must be unit vectors".into()));
            }
        }
        Ok(())
    }

    /// The drag and lift coefficients of a force: its components along the reference's drag and lift directions over
    /// ½ ρ U² L D. None without a reference.
    pub fn coefficients(&self, force: [f64; 3]) -> Option<(f64, f64)> {
        Some(self.reference.as_ref()?.coefficients(force))
    }
}

impl Reference {
    /// The vorticity scale U / L (1/s).
    pub fn rate(&self) -> f64 {
        self.speed / self.length
    }

    /// The drag and lift coefficients of a force: its components along the drag and lift directions over ½ ρ U² L D.
    pub fn coefficients(&self, force: [f64; 3]) -> (f64, f64) {
        let q = 0.5 * self.density * self.speed * self.speed * self.length * self.depth;
        let along = |d: [f64; 3]| (force[0] * d[0] + force[1] * d[1] + force[2] * d[2]) / q;
        (along(self.drag), along(self.lift))
    }
}
