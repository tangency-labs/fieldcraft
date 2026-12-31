//! Whether what `results.openfoam` is about to read is all of one case: every processor
//! directory the case was written for, the same written times in each, and one mesh throughout.
//!
//! A lattice cell takes its values from the nearest OpenFOAM cell within reach, so a missing
//! rank, or a mesh that moved after its centres were written, can leave each lattice cell a wrong
//! cell near enough to take. The distance alone does not show it; these checks do.

use std::path::{Path, PathBuf};

use fieldcraft_decks::openfoam::MAX_PROCESSES;
use fieldcraft_decks::openfoam::fields::Count;
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use super::read::{Budget, field, times};
use crate::{EngineError, Result};

/// The largest shift of a cell centre that is the rounding of its written digits, as a share of
/// the finest regular cell: far below what moves a sample to another cell.
const ROUNDING: f64 = 1e-3; // unit-factors: a share of the cell, not a conversion

/// The directories a case's results are read from.
pub(super) struct Partitions {
    /// The case itself, or its processor directories in rank order.
    pub parts: Vec<PathBuf>,
    pub decomposed: bool,
    /// The ranks the case was written for, when its marker says.
    expected: Option<u32>,
}

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::invalid("path", message.into())
}

/// The processor directories of a case, by their rank.
fn ranks(root: &Path) -> Result<Vec<(usize, PathBuf)>> {
    let mut ranks: Vec<(usize, PathBuf)> = fieldcraft_io::fs::list_dirs(root)?
        .into_iter()
        .filter_map(|d| Some((d.file_name()?.to_str()?.strip_prefix("processor")?.parse().ok()?, d)))
        .collect();
    ranks.sort_by_key(|r| r.0);
    Ok(ranks)
}

fn shown(units: &DisplaySystem, time: f64) -> String {
    crate::units::shown(units, crate::units::si(), Quantity::Time, time)
}

/// The refusal of a mesh that changed: a polyMesh where the centres of 0/C say the mesh is.
fn moved(what: &Path) -> EngineError {
    invalid(format!(
        "{}: the mesh changed after the case started, and the results are read on the one mesh of 0/C (moving and refining meshes are not supported yet)",
        what.display()
    ))
}

fn name(dir: &Path) -> String {
    dir.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

impl Partitions {
    /// The reconstructed case when it has written times, or else its processor directories, each
    /// with its own `0/C` and times: all of the `expected` ones, when that is known.
    pub fn find(root: &Path, expected: Option<u32>) -> Result<Partitions> {
        if !times(root)?.is_empty() {
            return Ok(Partitions { parts: vec![root.to_path_buf()], decomposed: false, expected });
        }
        let ranks = ranks(root)?;
        if ranks.is_empty() {
            return Err(invalid("the case has no written times yet: run it (sh Allrun)"));
        }
        if ranks.len() > MAX_PROCESSES as usize {
            return Err(invalid(format!("{} processor directories (a case is written for at most {MAX_PROCESSES})", ranks.len())));
        }
        if ranks.iter().enumerate().any(|(i, r)| r.0 != i) {
            return Err(invalid("the processor directories are not numbered 0 to N − 1"));
        }
        if let Some(n) = expected.filter(|n| *n as usize != ranks.len()) {
            return Err(invalid(format!(
                "the case was written for {n} processors and has {} processor directories: copy every one of them, or reconstruct the case (reconstructPar) if it was run on another number",
                ranks.len()
            )));
        }
        Ok(Partitions { parts: ranks.into_iter().map(|r| r.1).collect(), decomposed: true, expected })
    }

    /// Refuses a processor directory whose written times differ from the first one's among those
    /// `wanted`: a copy cut short, or a run stopped while it wrote.
    pub fn same_times(&self, units: &DisplaySystem, wanted: impl Fn(f64) -> bool) -> Result<()> {
        let of = |part: &Path| -> Result<Vec<f64>> { Ok(times(part)?.into_iter().map(|t| t.0).filter(|t| wanted(*t)).collect()) };
        let Some((first, others)) = self.parts.split_first() else { return Ok(()) };
        let reference = of(first)?;
        for part in others {
            let own = of(part)?;
            let only_in = |a: &[f64], b: &[f64]| a.iter().copied().find(|t| !b.contains(t));
            let differs = only_in(&reference, &own).map(|t| (t, first, part)).or_else(|| only_in(&own, &reference).map(|t| (t, part, first)));
            if let Some((t, with, without)) = differs {
                return Err(invalid(format!(
                    "{} has results at {} and {} has none: the copy is incomplete, or the run stopped while it wrote (choose complete times with `from` and `to`)",
                    name(with),
                    shown(units, t),
                    name(without)
                )));
            }
        }
        Ok(())
    }

    /// Refuses a written time (its directory `time` in every part) whose mesh is not the one the
    /// `centres` were written for: they are read once, for every time.
    pub fn same_mesh(&self, time: &Path, sizes: &[usize], centres: &[[f64; 3]], spacing: f64, budget: Budget) -> Result<()> {
        let mut start = 0usize;
        for (part, &n) in self.parts.iter().zip(sizes) {
            let own = centres.get(start..start.saturating_add(n)).unwrap_or_default();
            start = start.saturating_add(n);
            let dir = part.join(time);
            // A polyMesh of any kind, a symlink included: a link is not followed, but it is still a mesh.
            if fieldcraft_io::fs::has_entry(&dir.join("polyMesh")) {
                return Err(moved(&dir.join("polyMesh")));
            }
            let path = dir.join("C");
            if !fieldcraft_io::fs::is_file(&path) {
                continue;
            }
            let held = Budget::centres(centres.len()).saturating_add(std::mem::size_of_val(own) as u64);
            budget.check(held, "checking the cell centres")?;
            let then = field(&path, Count::Exactly(n), budget.file_cap(held))?;
            for (i, c) in own.iter().enumerate() {
                let at = then.vector(i).ok_or_else(|| invalid(format!("{}: not a vector field", path.display())))?;
                let off = c.iter().zip(at).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt();
                if off.is_nan() || off > ROUNDING * spacing {
                    return Err(moved(&path));
                }
            }
        }
        Ok(())
    }

    /// Refuses a polyMesh at a positive time up to `last` (the last one read) in any processor
    /// directory, or the reconstructed case: the times read are on the mesh of 0/C, so a mesh that
    /// changed before them cannot be read on it, though the times the run ended before can.
    pub fn no_mesh_before(&self, last: f64) -> Result<()> {
        for part in &self.parts {
            for (t, dir) in times(part)? {
                let mesh = dir.join("polyMesh");
                if t > 0.0 && t <= last && fieldcraft_io::fs::has_entry(&mesh) {
                    return Err(moved(&mesh));
                }
            }
        }
        Ok(())
    }

    /// What the reader of the results should know of where they came from: a decomposed case
    /// whose completeness is unknown, or processor directories with times the reconstructed case
    /// (which is read when there is one) does not have.
    pub fn warnings(&self, root: &Path, units: &DisplaySystem, wanted: impl Fn(f64) -> bool) -> Result<Vec<String>> {
        let mut out = Vec::new();
        if self.decomposed {
            if self.expected.is_none() {
                out.push(format!(
                    "the case does not record how many processors it was written for: {} were read, and a missing one would not be noticed",
                    self.parts.len()
                ));
            }
            return Ok(out);
        }
        let own: Vec<f64> = times(root)?.into_iter().map(|t| t.0).collect();
        // More directories than a case can have are no case's; the reconstructed one is read.
        for (_, dir) in ranks(root)?.into_iter().take(MAX_PROCESSES as usize) {
            // A directory the reconstructed case does not use cannot stop its read: a warning instead.
            let found = match times(&dir) {
                Ok(found) => found,
                Err(e) => {
                    out.push(format!("{} is not read, as the reconstructed case is: {e}", name(&dir)));
                    continue;
                }
            };
            if let Some(t) = found.into_iter().map(|t| t.0).find(|t| wanted(*t) && !own.contains(t)) {
                out.push(format!(
                    "the reconstructed case is read, and {} has results at {} that it lacks: reconstruct again (reconstructPar) to see them",
                    name(&dir),
                    shown(units, t)
                ));
                break;
            }
        }
        Ok(out)
    }

    /// The reply's account of a decomposed case: `verified` is whether the number of ranks read is
    /// known to be all of them. Null for a reconstructed one.
    pub fn report(&self) -> Value {
        if self.decomposed { json!({"read": self.parts.len(), "expected": self.expected, "verified": self.expected.is_some()}) } else { Value::Null }
    }
}
