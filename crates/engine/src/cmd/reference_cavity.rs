//! `model.check.cavity`: the resonances of a closed rectangular cavity from its closed form, in
//! groups of equal frequency, and the solved modes matched to those groups.
//!
//! A box of sides a, b and d filled with one lossless material, its six walls perfect conductors,
//! resonates at f = c₀/(2√(εᵣ μᵣ)) √((m/a)² + (n/b)² + (l/d)²) for whole numbers m, n and l of
//! which at most one is zero: two modes (a TE and a TM one) when none is, one otherwise (D. M.
//! Pozar, *Microwave Engineering*, 4th ed., Wiley 2012, §6.3).
//!
//! Modes of one frequency have no order and no shapes of their own: any mixture of them is as
//! good a mode. So a solved mode is matched to a group by its frequency, never by its place in the
//! list, and gets no name.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::reference_bar::{connections, material, stale_sets};
use super::req;
use crate::prism;
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};
use fieldcraft_model::{BoundaryCondition, ElementFace, Error, Model, Procedure, Step};
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;

pub const CAVITY: CommandSpec = CommandSpec {
    id: "model.check.cavity",
    label: "Check Cavity",
    params: r#"{"step": "Modes"} — the resonances of a closed rectangular cavity, f = c₀√((m/a)² + (n/b)² + (l/d)²)/(2√(εᵣμᵣ)), without solving or changing the model. It applies to a cavity step on one rectangular block of solid elements whose whole surface is perfect electric conductor, filled with one material; the box is read from every free face of the mesh. `applies` is false otherwise, with every `reasons` (an open wall, a lossy one, two materials) and no frequency. `inputs` lists the three `sides`, εᵣ and μᵣ and where they come from. `groups` lists the frequencies the step asks for, lowest first: `frequency`, `multiplicity` (how many modes share it: two for indices without a zero, one otherwise, over every `indices` [m, n, l] along the `sides` that gives it) and `requested` (fewer than the multiplicity when the step's number of modes ends inside the group). With a result of the step each group also has `found`, `lowest`, `highest`, `spread` and `largest_distance` (of its solved modes from its frequency) and a `status`: `complete`, `truncated` (the step asked for only some of it), `missing` (fewer modes than requested) or `extra`. Solved modes go to the nearest group whatever their order, and none is given a name; `ambiguous` lists the frequencies further from their group than a quarter of the way to the next one. `complete` is true when every group is and nothing is ambiguous. `status` is `compared`, `unsolved` or `stale` (the model changed since the solve). A query: not journalled"#,
    form: Some(super::forms::CHECK_CAVITY),
    kind: CommandKind::Session,
    requires: &[Requirement::Step],
    run: cavity,
};

/// The most index triples looked at.
const MAX_TRIPLES: f64 = 2e6;

/// The largest relative difference of two frequencies that are one: what the sides are read to.
const SAME: f64 = 1e-6; // unit-factors: a relative tolerance, not a conversion

/// Modes of one frequency.
#[derive(Debug, Clone, PartialEq)]
struct Group {
    frequency: f64,
    multiplicity: usize,
    indices: Vec<[u32; 3]>,
}

/// The frequency of the indices `at`, for the first resonance `step` along each side.
fn frequency(step: [f64; 3], at: [u32; 3]) -> f64 {
    at.iter().zip(step).map(|(i, f)| (f64::from(*i) * f).powi(2)).sum::<f64>().sqrt()
}

/// The modes of the indices `at`: the two polarisations, one where an index is 0.
fn modes_of(at: [u32; 3]) -> usize {
    if at.contains(&0) { 1 } else { 2 }
}

/// Every group up to the frequency `most`, lowest first, for a box of `sides` in which waves
/// travel at `speed`; none when that takes more than [`MAX_TRIPLES`] index triples.
fn groups_up_to(sides: [f64; 3], speed: f64, most: f64) -> Option<Vec<Group>> {
    // Along a side s alone an index i resonates at i · speed / (2 s).
    let step = sides.map(|s| 0.5 * speed / s);
    let count = step.map(|f| (most / f).floor());
    let triples: f64 = count.iter().map(|c| c + 1.0).product();
    if triples.is_nan() || triples > MAX_TRIPLES {
        return None;
    }
    let [m, n, l] = count.map(|c| c as u32);
    let mut found: Vec<(f64, [u32; 3])> = Vec::new();
    for i in 0..=m {
        for j in 0..=n {
            for k in 0..=l {
                let at = [i, j, k];
                let f = frequency(step, at);
                if at.iter().filter(|i| **i == 0).count() <= 1 && f <= most {
                    found.push((f, at));
                }
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut out: Vec<Group> = Vec::new();
    for (frequency, at) in found {
        let modes = modes_of(at);
        match out.last_mut() {
            Some(g) if frequency - g.frequency <= SAME * frequency => {
                g.multiplicity += modes;
                g.indices.push(at);
            }
            _ => out.push(Group { frequency, multiplicity: modes, indices: vec![at] }),
        }
    }
    Some(out)
}

/// What a step asks for: every group from the lowest to one past the last one it reaches, and for
/// those it reaches (their places in the list) how many modes of each.
struct Asked {
    groups: Vec<Group>,
    requested: BTreeMap<usize, usize>,
}

/// The groups of the step's `modes` lowest frequencies between `least` and `most`.
fn asked(sides: [f64; 3], speed: f64, modes: usize, least: f64, most: f64) -> Option<Asked> {
    // The lowest resonance of all has two nonzero indices, so it is no lower than the least norm of
    // two sides' first resonances: a thin side must not raise the start of the search.
    let step = sides.map(|s| 0.5 * speed / s);
    let first = [[1, 1, 0], [1, 0, 1], [0, 1, 1]].map(|at| frequency(step, at)).into_iter().fold(f64::INFINITY, f64::min);
    let mut reach = least.max(first);
    // Each pass looks half as far again; the triples it may look at end the search.
    loop {
        let groups = groups_up_to(sides, speed, reach)?;
        let mut requested = BTreeMap::new();
        let mut left = modes;
        for (i, g) in groups.iter().enumerate() {
            // A limit of the band may lie between frequencies that count as one.
            let within: usize = g.indices.iter().filter(|at| (least..=most).contains(&frequency(step, **at))).map(|at| modes_of(*at)).sum();
            let taken = left.min(within);
            if taken > 0 {
                requested.insert(i, taken);
                left -= taken;
            }
        }
        // One group past the last: the last is then whole, and has its neighbour above.
        let past =
            groups.last().is_some_and(|g| g.frequency > most) || (left == 0 && requested.last_key_value().is_some_and(|(i, _)| i + 1 < groups.len()));
        if past {
            let keep = requested.last_key_value().map_or(groups.len(), |(i, _)| i + 2);
            return Some(Asked { groups: groups.into_iter().take(keep).collect(), requested });
        }
        reach *= 1.5;
        if !reach.is_finite() {
            return None;
        }
    }
}

/// The solved frequencies of each group, by its place in `groups`: each goes to the nearest
/// group. The second list has those further from it than a quarter of the way to the next group.
fn matched(groups: &[Group], solved: &[f64]) -> (BTreeMap<usize, Vec<f64>>, Vec<f64>) {
    let mut found: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut ambiguous = Vec::new();
    for f in solved {
        let distance = |g: &Group| (g.frequency - f).abs();
        // The groups rise: the nearest is the last below or the first not below, the lower of two as near.
        let above = groups.partition_point(|g| g.frequency < *f);
        let near = [above.checked_sub(1), Some(above)].into_iter().flatten().filter_map(|i| groups.get(i).map(|g| (i, g)));
        let Some((i, nearest)) = near.min_by(|a, b| distance(a.1).total_cmp(&distance(b.1))) else { continue };
        let beside = [i.checked_sub(1), i.checked_add(1)].into_iter().flatten().filter_map(|j| groups.get(j));
        let gap = beside.map(|g| (g.frequency - nearest.frequency).abs()).fold(f64::INFINITY, f64::min);
        if distance(nearest) > 0.25 * gap {
            ambiguous.push(*f);
        }
        found.entry(i).or_default().push(*f);
    }
    ambiguous.sort_by(f64::total_cmp);
    (found, ambiguous)
}

/// Why the step's walls are not perfect conductors over exactly the surface `surface`.
fn walls(m: &Model, step: &Step, surface: &BTreeSet<ElementFace>) -> Vec<String> {
    let mut out = Vec::new();
    let mut covered = BTreeSet::new();
    for name in &step.boundary_conditions {
        let Some(bc) = m.boundary_condition(name) else { continue };
        if let BoundaryCondition::PerfectConductor { target } = bc {
            covered.extend(target.set().and_then(|s| m.resolve_set(s).ok()).map(|s| s.faces).unwrap_or_default());
        } else if let Some(kind) = bc.em_kind() {
            out.push(format!("boundary condition `{name}` is a {kind}, not a perfect conductor"));
        }
    }
    let open = surface.difference(&covered).count();
    if open > 0 {
        out.push(format!("{open} of the {} element faces of the surface are not perfect conductor: the cavity is open there", surface.len()));
    }
    if !covered.is_subset(surface) {
        out.push("a perfect conductor lies inside the cavity".into());
    }
    out
}

fn cavity(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = req(p, "step")?;
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let Procedure::Cavity { modes, min_hz, max_hz, .. } = step.procedure else {
        let reason = format!("step `{name}` is a {} step, not a cavity one", step.procedure.name());
        return Ok(json!({"step": name, "applies": false, "reasons": [reason]}));
    };
    let mut reasons = connections(m);
    reasons.extend(stale_sets(m, step, &[]));
    let fill = material(m).and_then(|name| match m.material(&name).and_then(|x| x.electromagnetic) {
        Some(e) => Ok((name, e.permittivity, e.permeability)),
        None => Err(format!("material `{name}` has no electromagnetic properties")),
    });
    reasons.extend(fill.as_ref().err().cloned());
    let shape = prism::block(m);
    match &shape {
        Ok(block) => reasons.extend(walls(m, step, &block.surface)),
        Err(why) => reasons.push(why.clone()),
    }
    let (Ok((material, permittivity, permeability)), Ok(block), true) = (fill, shape, reasons.is_empty()) else {
        return Ok(json!({"step": name, "applies": false, "reasons": reasons}));
    };

    let speed = SPEED_OF_LIGHT / (permittivity * permeability).sqrt();
    let modes = usize::try_from(modes).unwrap_or(usize::MAX);
    let Some(asked) = asked(block.sides, speed, modes, min_hz.unwrap_or(0.0), max_hz.unwrap_or(f64::INFINITY)) else {
        return Err(EngineError::invalid("step", "asks for more modes, or higher ones, than this check counts: ask for fewer or lower ones"));
    };
    let latest = s.latest_result(&name);
    let solved: Option<Vec<f64>> = latest.as_ref().and_then(|(result, current)| match result.kind() {
        Kind::Cavity(r) if *current => Some(r.modes.iter().map(|x| x.frequency).collect()),
        _ => None,
    });
    let comparison = solved.as_ref().map(|f| matched(&asked.groups, f));
    let mut complete = true;
    // The groups the step reaches, and any other a solved mode is nearest to.
    let mut shown: BTreeSet<usize> = asked.requested.keys().copied().collect();
    shown.extend(comparison.iter().flat_map(|(found, _)| found.keys().copied()));
    let mut groups = Vec::new();
    for i in shown {
        let Some(g) = asked.groups.get(i) else { continue };
        let requested = asked.requested.get(&i).copied().unwrap_or(0);
        let mut group = json!({"frequency": g.frequency, "multiplicity": g.multiplicity, "indices": g.indices, "requested": requested});
        if let Some((found, _)) = &comparison {
            let of = found.get(&i).map(Vec::as_slice).unwrap_or_default();
            let status = match of.len() {
                n if n < requested => "missing",
                n if n > requested => "extra",
                _ if requested < g.multiplicity => "truncated",
                _ => "complete",
            };
            complete &= status == "complete";
            let (low, high) = of.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| (lo.min(*f), hi.max(*f)));
            // An empty group has none of these: a JSON null.
            group["found"] = json!(of.len());
            group["lowest"] = json!(low);
            group["highest"] = json!(high);
            group["spread"] = json!(high - low);
            group["largest_distance"] = json!((high - g.frequency).max(g.frequency - low));
            group["status"] = json!(status);
        }
        groups.push(group);
    }
    let mut out = json!({
        "step": name,
        "applies": true,
        "inputs": {
            "sides": {"value": block.sides, "from": "the surface of the mesh"},
            "permittivity": {"value": permittivity, "from": format!("material `{material}`")},
            "permeability": {"value": permeability, "from": format!("material `{material}`")},
            "modes": {"value": modes, "from": format!("step `{name}`")},
        },
        "groups": groups,
        "status": if latest.is_some() { "stale" } else { "unsolved" },
    });
    if let Some((_, ambiguous)) = comparison {
        out["complete"] = json!(complete && ambiguous.is_empty());
        out["ambiguous"] = json!(ambiguous);
        out["status"] = json!("compared");
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
