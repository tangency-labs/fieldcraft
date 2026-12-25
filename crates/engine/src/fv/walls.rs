//! The forces a kept frame of a finite-volume flow puts on the wall faces, face by face, for carrying them to a
//! structure (`model.load.from_fluid`). A frame keeps the cells' velocity and gauge pressure; the wall pressure and
//! the viscous stress are taken from them as the solver's own force history takes them
//! ([`fieldcraft_fv::step::Evaluator::wall_face_forces`]).

use fieldcraft_fem::surface_load::SourceFace;
use fieldcraft_fv::Limits;
use fieldcraft_fv::result::FvResult;
use fieldcraft_fv::step::{Evaluator, State};
use fieldcraft_model::Model;

use super::case::{PatchKind, case};
use crate::{EngineError, Result};

/// Which part of the wall forces to take.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Take {
    pub pressure: bool,
    pub shear: bool,
    /// The gauge pressure on the dry side of the wall, taken off the wall's.
    pub dry_pressure: f64,
}

/// The faces of wall groups `walls` (every wall when `None`) of `step` in `model`, with the mean force on each over
/// `frames` of its result `r`.
pub fn faces(
    model: &Model,
    step: &str,
    r: &FvResult,
    walls: Option<&[String]>,
    frames: std::ops::Range<usize>,
    take: Take,
) -> Result<Vec<SourceFace>> {
    let params = |m: String| EngineError::Params(m);
    let c = case(model, step, &Limits::default())?;
    if c.cells != r.cells {
        return Err(params(format!("the results of step `{step}` are of another mesh than its model's; solve it again")));
    }
    let is_wall = |k: PatchKind| matches!(k, PatchKind::Wall | PatchKind::MovingWall | PatchKind::RotatingWall);
    let groups: Vec<(&str, u16)> =
        c.patches.iter().enumerate().filter(|(_, p)| is_wall(p.kind)).filter_map(|(k, p)| Some((p.name.as_str(), u16::try_from(k).ok()?))).collect();
    let patches: Vec<u16> = match walls {
        None => groups.iter().map(|g| g.1).collect(),
        Some(names) => names
            .iter()
            .map(|n| {
                groups.iter().find(|g| g.0 == n).map(|g| g.1).ok_or_else(|| {
                    let known: Vec<&str> = groups.iter().map(|g| g.0).collect();
                    let shown: String = n.chars().take(64).collect();
                    EngineError::invalid("walls", format!("no wall group `{shown}`; the walls are {}", known.join(", ")))
                })
            })
            .collect::<Result<_>>()?,
    };
    if patches.is_empty() {
        return Err(params(format!("step `{step}` has no walls")));
    }
    let kept = r.frames.get(frames).filter(|f| !f.is_empty()).ok_or_else(|| params(format!("step `{step}` keeps no such frame")))?;

    let evaluator = Evaluator::new(&c.mesh, &c.boundaries, c.fluid)?;
    let (cells, faces) = (c.cells.len(), c.mesh.faces().len());
    let mut sums: Vec<(usize, [f64; 3])> = Vec::new();
    for frame in kept {
        fieldcraft_model::progress::check()?;
        if frame.pressure.len() != cells || frame.velocity.len() != cells {
            return Err(params(format!("the frame at {} s of step `{step}` does not have one value per cell", frame.time)));
        }
        // p = c²(ρ − ρ_ref).
        let speed2 = c.fluid.sound_speed * c.fluid.sound_speed;
        let density: Vec<f64> = frame.pressure.iter().map(|p| c.fluid.density + f64::from(*p) / speed2).collect();
        let momentum = frame.velocity.iter().zip(&density).map(|(u, rho)| u.map(|x| f64::from(x) * rho)).collect();
        let state = State { time: frame.time, density, momentum, flux: vec![0.0; faces] };
        let forces = evaluator.wall_face_forces(&state, &patches)?;
        if sums.is_empty() {
            sums = forces.iter().map(|f| (f.0, [0.0; 3])).collect();
        }
        for ((_, sum), (f, pressure, shear)) in sums.iter_mut().zip(forces) {
            let area = c.mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.area);
            for k in 0..3 {
                let normal = if take.pressure { pressure[k] - take.dry_pressure * area[k] } else { 0.0 };
                sum[k] += normal + if take.shear { shear[k] } else { 0.0 };
            }
        }
    }
    let share = 1.0 / kept.len() as f64;
    sums.into_iter()
        .map(|(f, sum)| {
            let corners =
                corners(model, &c, f).ok_or_else(|| params(format!("wall face {f} of step `{step}` has no corners in its model's mesh")))?;
            Ok(SourceFace { corners, force: sum.map(|v| v * share) })
        })
        .collect()
}

/// The corners of boundary face `f`: of its cell's faces, the one whose middle is nearest the face's centre.
fn corners(model: &Model, c: &super::case::FvCase, f: usize) -> Option<Vec<[f64; 3]>> {
    let face = c.mesh.faces().get(f)?;
    let element = model.element(*c.cells.get(face.owner as usize)?)?;
    let count = element.kind.corner_count();
    let mut best: Option<(f64, Vec<[f64; 3]>)> = None;
    for places in element.kind.faces() {
        let ring: Option<Vec<[f64; 3]>> = places.iter().take_while(|i| **i < count).map(|i| Some(model.node(*element.nodes.get(*i)?)?.xyz)).collect();
        let ring = ring?;
        let apart: f64 = (0..3)
            .map(|k| {
                let d = ring.iter().map(|x| x[k]).sum::<f64>() / ring.len() as f64 - face.centre[k];
                d * d
            })
            .sum();
        if best.as_ref().is_none_or(|b| apart < b.0) {
            best = Some((apart, ring));
        }
    }
    best.map(|b| b.1)
}
