//! Cyclic symmetry: a rotationally periodic part (an impeller, a bladed disk, a flange with N
//! bolt holes) modelled as one sector.
//!
//! A cyclic symmetry names the rotation axis, the number of sectors `N`, and the two cut surfaces
//! of the sector: `low` and `high`. The high cut is the low cut rotated by `2π/N` about the axis,
//! so every node of `low` has exactly one partner on `high` at that rotated position, and the
//! two sets hold the same number of nodes. [`pair_sector_nodes`] finds those pairs; a node
//! without a partner is refused by its label, never dropped.
//!
//! This module only defines and pairs. Linear static steps tie the cut faces (the solver's
//! `cyclic` module); [`Model::resolve`] refuses a model that holds a cyclic symmetry for every
//! other analysis and for the decks, so the sector is never taken for the whole part.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::{Error, Model, Procedure, Result, Step, context, insert_new, remove_existing, replace_existing, require};

/// Most cyclic symmetries in a model.
pub const MAX_CYCLIC_SYMMETRIES: usize = 100;
/// What analyses take a sector, for messages ([`Model::solves_a_sector`]).
pub const SECTOR_STEPS: &str = "only linear static steps on a mesh solve a sector so far";
/// Fewest sectors: one sector is the whole part, so two is the first periodic case.
pub const MIN_SECTORS: u32 = 2;
/// Most sectors (a periodic part with more is not a bladed disk or a bolted flange).
pub const MAX_SECTORS: u32 = 1000;
/// Most nodes on one cut surface.
pub const MAX_CUT_NODES: usize = 1_000_000;
/// Most candidate partners one node may have within the tolerance (a tolerance larger than the
/// spacing of the cut is refused, not paired by guesswork).
pub const MAX_PARTNERS: usize = 64;
/// Most steps the pairing takes in all (grid lookups and augmenting-path visits).
pub const MAX_PAIRING_WORK: usize = 50_000_000;
/// The default pairing tolerance, relative to the cut's size.
pub const DEFAULT_RELATIVE_TOLERANCE: f64 = 1e-6; // unit-factors: relative to the cut's size

/// A cyclic symmetry definition. Every length is in metres.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CyclicSymmetry {
    /// A point on the rotation axis (m).
    pub axis_origin: [f64; 3],
    /// The rotation axis direction (need not be unit length).
    pub axis_direction: [f64; 3],
    /// The number of sectors in the full part.
    pub sectors: u32,
    /// The cut surface the rotation starts from (a set of nodes).
    pub low: String,
    /// The cut surface the low cut maps onto after `2π/sectors` (a set of nodes).
    pub high: String,
    /// How far a rotated low node may lie from its partner (`None`: a relative default).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
}

impl CyclicSymmetry {
    pub fn validate(&self) -> Result<()> {
        if self.low == self.high {
            return Err(Error::Invalid(format!("a cyclic symmetry needs two different cut sets, got `{}` twice", self.low)));
        }
        check_numbers(self.sectors, self.axis_origin, self.axis_direction, self.tolerance)
    }
}

/// The numbers of a cyclic symmetry, checked: the sector count, a finite axis point, a nonzero
/// finite axis direction and a positive finite tolerance when one is given.
pub fn check_numbers(sectors: u32, origin: [f64; 3], direction: [f64; 3], tolerance: Option<f64>) -> Result<()> {
    if !(MIN_SECTORS..=MAX_SECTORS).contains(&sectors) {
        return Err(Error::Invalid(format!("a cyclic symmetry has {MIN_SECTORS} to {MAX_SECTORS} sectors, got {sectors}")));
    }
    if origin.iter().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("a cyclic symmetry's axis origin must be finite".into()));
    }
    axis_unit(direction)?;
    if let Some(t) = tolerance
        && !(t > 0.0 && t.is_finite())
    {
        return Err(Error::Invalid(format!("a cyclic symmetry's tolerance is a positive length, got {t}")));
    }
    Ok(())
}

/// The unit direction of an axis, or an error when it is zero or not finite.
pub fn axis_unit(direction: [f64; 3]) -> Result<[f64; 3]> {
    if direction.iter().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("a cyclic symmetry's axis direction must be finite".into()));
    }
    // Scale by the largest component first, so that squaring cannot overflow or underflow.
    let scale = direction.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    if !(scale > 0.0 && scale.is_finite()) {
        return Err(Error::Invalid("a cyclic symmetry's axis direction must not be zero".into()));
    }
    let scaled = direction.map(|c| c / scale);
    let len = scaled.iter().map(|c| c * c).sum::<f64>().sqrt();
    Ok([scaled[0] / len, scaled[1] / len, scaled[2] / len])
}

/// Rotate `p` by `angle` (radians) about the axis through `origin` with unit direction `axis`
/// (Rodrigues' formula).
pub fn rotate_about(p: [f64; 3], origin: [f64; 3], axis: [f64; 3], angle: f64) -> [f64; 3] {
    let v = [p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]];
    let (s, c) = (libm::sin(angle), libm::cos(angle));
    let dot = axis[0] * v[0] + axis[1] * v[1] + axis[2] * v[2];
    let cross = [axis[1] * v[2] - axis[2] * v[1], axis[2] * v[0] - axis[0] * v[2], axis[0] * v[1] - axis[1] * v[0]];
    [0, 1, 2].map(|k| origin[k] + v[k] * c + cross[k] * s + axis[k] * dot * (1.0 - c))
}

/// The pairs `(low node, high node)` of a sector: each low node rotated by `2π/sectors` about the
/// axis lands within `tolerance` of its high node, and every node of both sets is paired once.
///
/// The pairing is a maximum bipartite matching between the rotated low nodes and the high nodes
/// within the tolerance (augmenting paths), so a node whose nearest partner is taken by another
/// node is re-matched rather than refused. The work is capped by [`MAX_PAIRING_WORK`] and each
/// node has at most [`MAX_PARTNERS`] candidates. `low` and `high` are `(label, position)`; the
/// result is sorted. A node without a partner is an error naming its label.
pub fn pair_sector_nodes(
    low: &[(u32, [f64; 3])],
    high: &[(u32, [f64; 3])],
    origin: [f64; 3],
    direction: [f64; 3],
    sectors: u32,
    tolerance: f64,
) -> Result<Vec<(u32, u32)>> {
    check_numbers(sectors, origin, direction, Some(tolerance))?;
    if low.len() != high.len() {
        return Err(Error::Invalid(format!(
            "a cyclic symmetry's cut surfaces must hold the same number of nodes, got {} and {}",
            low.len(),
            high.len()
        )));
    }
    if low.len() > MAX_CUT_NODES {
        return Err(Error::Limit(format!("a cyclic cut surface holds at most {MAX_CUT_NODES} nodes, got {}", low.len())));
    }
    if low.iter().chain(high).any(|(_, p)| p.iter().any(|c| !c.is_finite())) {
        return Err(Error::Invalid("a cyclic symmetry's nodes must have finite positions".into()));
    }
    let axis = axis_unit(direction)?;
    let angle = std::f64::consts::TAU / f64::from(sectors);

    // A grid of cells as wide as the tolerance: a rotated node's partner is in its own cell or a
    // neighbour's.
    let cell = |p: [f64; 3]| -> Result<(i64, i64, i64)> {
        let mut key = [0i64; 3];
        for (k, c) in p.iter().enumerate() {
            let q = (c / tolerance).floor();
            if q.abs() > 9.0e15 {
                return Err(Error::Limit("a cyclic symmetry's tolerance is too small for the model's positions".into()));
            }
            key[k] = q as i64;
        }
        Ok((key[0], key[1], key[2]))
    };
    let mut grid: BTreeMap<(i64, i64, i64), Vec<usize>> = BTreeMap::new();
    for (i, (_, p)) in high.iter().enumerate() {
        grid.entry(cell(*p)?).or_default().push(i);
    }

    // Each low node's candidate partners, nearest first, ties by label.
    let mut work = 0usize;
    let mut partners: Vec<Vec<usize>> = Vec::with_capacity(low.len());
    for &(label, p) in low {
        let q = rotate_about(p, origin, axis, angle);
        let (cx, cy, cz) = cell(q)?;
        let mut found: Vec<(f64, usize)> = Vec::new();
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = (cx.saturating_add(dx), cy.saturating_add(dy), cz.saturating_add(dz));
                    for &j in grid.get(&key).into_iter().flatten() {
                        work += 1;
                        if work > MAX_PAIRING_WORK {
                            return Err(Error::Limit(format!(
                                "pairing the cuts takes more than {MAX_PAIRING_WORK} steps; the cuts are too coarse for their tolerance"
                            )));
                        }
                        let r = high[j].1;
                        let d = ((r[0] - q[0]).powi(2) + (r[1] - q[1]).powi(2) + (r[2] - q[2]).powi(2)).sqrt();
                        if d <= tolerance {
                            found.push((d, j));
                        }
                    }
                }
            }
        }
        if found.len() > MAX_PARTNERS {
            return Err(Error::Limit(format!(
                "node {label} of the low cut has {} partners within {tolerance} m; the tolerance is too coarse for this cut",
                found.len()
            )));
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0).then(high[a.1].0.cmp(&high[b.1].0)));
        partners.push(found.into_iter().map(|(_, j)| j).collect());
    }

    // Maximum matching by augmenting paths, one breadth-first search per low node. The stamps
    // mark what a search visited, so no search clears the arrays.
    let n = low.len();
    let mut match_low: Vec<Option<usize>> = vec![None; n];
    let mut match_high: Vec<Option<usize>> = vec![None; n];
    let mut prev_high = vec![0usize; n];
    let mut seen_high = vec![0usize; n];
    let mut seen_low = vec![0usize; n];
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| low[i].0);
    for (round, &start) in order.iter().enumerate() {
        let round = round + 1;
        seen_low[start] = round;
        let mut queue = std::collections::VecDeque::from([start]);
        let mut free: Option<usize> = None;
        'search: while let Some(u) = queue.pop_front() {
            for &j in &partners[u] {
                work += 1;
                if work > MAX_PAIRING_WORK {
                    return Err(Error::Limit(format!(
                        "pairing the cuts takes more than {MAX_PAIRING_WORK} steps; the cuts are too coarse for their tolerance"
                    )));
                }
                if seen_high[j] == round {
                    continue;
                }
                seen_high[j] = round;
                prev_high[j] = u;
                match match_high[j] {
                    None => {
                        free = Some(j);
                        break 'search;
                    }
                    Some(v) => {
                        if seen_low[v] != round {
                            seen_low[v] = round;
                            queue.push_back(v);
                        }
                    }
                }
            }
        }
        // Flip the path: each low node on it takes the high node that reached it.
        let mut j = free;
        while let Some(hj) = j {
            let u = prev_high[hj];
            let before = match_low[u];
            match_low[u] = Some(hj);
            match_high[hj] = Some(u);
            j = before;
        }
    }

    if let Some(i) = order.iter().copied().find(|&i| match_low[i].is_none()) {
        return Err(Error::Invalid(format!(
            "node {} of the low cut has no partner on the high cut within {tolerance} m after rotating by 2π/{sectors}",
            low[i].0
        )));
    }
    let mut pairs: Vec<(u32, u32)> = (0..n).filter_map(|i| match_low[i].map(|j| (low[i].0, high[j].0))).collect();
    pairs.sort_unstable();
    Ok(pairs)
}

/// The nodes of a sector's cuts, paired.
#[derive(Debug, Clone, PartialEq)]
pub struct SectorPairs {
    /// `(low node, high node)`, sorted; a node on the axis is paired with itself.
    pub pairs: Vec<(u32, u32)>,
    /// The tolerance the pairs were found with (m).
    pub tolerance: f64,
}

/// The diagonal of the nodes' bounding box (0 for no nodes).
fn cut_size<'a>(nodes: impl Iterator<Item = &'a (u32, [f64; 3])>) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (_, p) in nodes {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    if lo[0] > hi[0] {
        return 0.0;
    }
    (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt()
}

impl Model {
    /// The nodes of a cyclic symmetry's two cuts, paired on the current mesh
    /// ([`pair_sector_nodes`]) within its tolerance, or [`DEFAULT_RELATIVE_TOLERANCE`] of the
    /// cuts' size.
    pub fn sector_pairs(&self, c: &CyclicSymmetry) -> Result<SectorPairs> {
        let cut = |set: &str| -> Result<Vec<(u32, [f64; 3])>> {
            let nodes = self.resolve_set(set)?.nodes;
            if nodes.is_empty() {
                return Err(Error::Invalid(format!("the cut `{set}` has no nodes")));
            }
            let place =
                |label: u32| self.node(label).map(|n| (label, n.xyz)).ok_or_else(|| Error::NotFound(format!("node {label} of the cut `{set}`")));
            nodes.into_iter().map(place).collect()
        };
        let (low, high) = (cut(&c.low)?, cut(&c.high)?);
        let tolerance = match c.tolerance {
            Some(t) => t,
            None => {
                let size = cut_size(low.iter().chain(&high));
                if !(size > 0.0 && size.is_finite()) {
                    return Err(Error::Invalid(format!("the cuts `{}` and `{}` have no size to take a default tolerance from", c.low, c.high)));
                }
                DEFAULT_RELATIVE_TOLERANCE * size
            }
        };
        Ok(SectorPairs { pairs: pair_sector_nodes(&low, &high, c.axis_origin, c.axis_direction, c.sectors, tolerance)?, tolerance })
    }

    /// Whether the solver ties a sector's cuts in `step` (linear static steps without inertia
    /// relief so far).
    pub fn solves_a_sector(step: &Step) -> bool {
        matches!(step.procedure, Procedure::Static { inertia_relief: false })
    }

    pub fn cyclic_symmetries(&self) -> &BTreeMap<String, CyclicSymmetry> {
        &self.cyclic_symmetries
    }

    pub fn cyclic_symmetry(&self, name: &str) -> Option<&CyclicSymmetry> {
        self.cyclic_symmetries.get(name)
    }

    fn check_cyclic_symmetry(&self, name: &str, c: &CyclicSymmetry) -> Result<()> {
        c.validate().map_err(|e| context("cyclic symmetry", name, e))?;
        for set in [&c.low, &c.high] {
            require(&self.sets, "set", set).map_err(|e| context("cyclic symmetry", name, e))?;
        }
        Ok(())
    }

    pub fn add_cyclic_symmetry(&mut self, name: &str, c: CyclicSymmetry) -> Result<()> {
        self.check_cyclic_symmetry(name, &c)?;
        if self.cyclic_symmetries.len() >= MAX_CYCLIC_SYMMETRIES {
            return Err(Error::Limit(format!("a model holds at most {MAX_CYCLIC_SYMMETRIES} cyclic symmetries")));
        }
        insert_new(&mut self.cyclic_symmetries, "cyclic symmetry", name, c)
    }

    pub fn replace_cyclic_symmetry(&mut self, name: &str, c: CyclicSymmetry) -> Result<()> {
        self.check_cyclic_symmetry(name, &c)?;
        replace_existing(&mut self.cyclic_symmetries, "cyclic symmetry", name, c)
    }

    pub fn remove_cyclic_symmetry(&mut self, name: &str) -> Result<()> {
        remove_existing(&mut self.cyclic_symmetries, "cyclic symmetry", name).map(|_| ())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Nodes on a ring of radius `r` at height `z`, at the given angles (radians).
    fn ring(first: u32, r: f64, z: f64, angles: &[f64]) -> Vec<(u32, [f64; 3])> {
        angles.iter().enumerate().map(|(i, a)| (first + i as u32, [r * a.cos(), r * a.sin(), z])).collect()
    }

    const Z: [f64; 3] = [0.0, 0.0, 1.0];
    const O: [f64; 3] = [0.0, 0.0, 0.0];

    #[test]
    fn a_sector_pairs_each_low_node_with_its_rotated_partner() {
        let step = std::f64::consts::TAU / 6.0;
        let low = ring(1, 1.0, 0.0, &[0.0, 0.2, 0.4]);
        let mut high = ring(10, 1.0, 0.0, &[step + 0.4, step, step + 0.2]);
        high.extend(ring(20, 2.0, 1.0, &[step]));
        let mut low_all = low.clone();
        low_all.extend(ring(5, 2.0, 1.0, &[0.0]));
        let pairs = pair_sector_nodes(&low_all, &high, O, Z, 6, 1e-9).unwrap();
        assert_eq!(pairs, vec![(1, 11), (2, 12), (3, 10), (5, 20)]);
    }

    #[test]
    fn a_node_without_a_partner_is_named() {
        let step = std::f64::consts::TAU / 4.0;
        let low = ring(1, 1.0, 0.0, &[0.0, 0.5]);
        let high = ring(10, 1.0, 0.0, &[step, step + 0.9]);
        let e = pair_sector_nodes(&low, &high, O, Z, 4, 1e-6).unwrap_err().to_string();
        assert!(e.contains("node 2 of the low cut"), "{e}");
    }

    #[test]
    fn a_node_moved_beyond_the_tolerance_is_refused() {
        let step = std::f64::consts::TAU / 4.0;
        let low = ring(1, 1.0, 0.0, &[0.0]);
        let high = vec![(10, [step.cos() * 1.01, step.sin() * 1.01, 0.0])];
        assert!(pair_sector_nodes(&low, &high, O, Z, 4, 1e-3).is_err());
        assert_eq!(pair_sector_nodes(&low, &high, O, Z, 4, 0.05).unwrap(), vec![(1, 10)]);
    }

    #[test]
    fn unequal_cuts_and_bad_numbers_are_refused_not_paired() {
        let low = ring(1, 1.0, 0.0, &[0.0, 0.1]);
        let high = ring(10, 1.0, 0.0, &[1.0]);
        assert!(pair_sector_nodes(&low, &high, O, Z, 4, 1e-6).is_err());
        let one = ring(1, 1.0, 0.0, &[0.0]);
        let two = ring(10, 1.0, 0.0, &[0.0]);
        for sectors in [0, 1, MAX_SECTORS + 1] {
            assert!(pair_sector_nodes(&one, &two, O, Z, sectors, 1e-6).is_err(), "sectors {sectors}");
        }
        assert!(pair_sector_nodes(&one, &two, O, [0.0; 3], 4, 1e-6).is_err());
        assert!(pair_sector_nodes(&one, &two, O, [f64::NAN, 0.0, 1.0], 4, 1e-6).is_err());
        assert!(pair_sector_nodes(&one, &two, O, Z, 4, 0.0).is_err());
        assert!(pair_sector_nodes(&[(1, [f64::INFINITY, 0.0, 0.0])], &two, O, Z, 4, 1e-6).is_err());
        assert!(pair_sector_nodes(&one, &two, O, Z, 4, 1e-300).is_err());
    }

    #[test]
    fn an_axis_of_any_magnitude_normalises_to_the_same_unit_vector() {
        for scale in [1e-200, 1.0, 1e200] {
            let unit = axis_unit([0.0, 0.0, scale]).expect("a finite nonzero axis");
            assert_eq!(unit, [0.0, 0.0, 1.0], "scale {scale}");
        }
        assert!(axis_unit([0.0, 0.0, 0.0]).is_err());
    }

    #[test]
    fn the_cut_size_is_the_bounding_box_diagonal() {
        let nodes = [(1, [0.0, 0.0, 0.0]), (2, [3.0, 4.0, 0.0])];
        assert!((cut_size(nodes.iter()) - 5.0).abs() < 1e-12);
        assert_eq!(cut_size(std::iter::empty()), 0.0);
    }

    #[test]
    fn a_step_s_inputs_hold_the_symmetry_and_its_cuts() {
        let mut m = Model::default();
        for (set, node) in [("low", 1), ("high", 2)] {
            m.add_set(set, crate::Set { nodes: vec![node], ..Default::default() }).unwrap();
        }
        m.add_step(Step::new("Spin", Procedure::Static { inertia_relief: false }), None).unwrap();
        let inputs = |m: &Model| serde_json::to_string(&m.step_inputs("Spin").unwrap()).unwrap();
        let before = inputs(&m);
        let c = CyclicSymmetry { axis_origin: O, axis_direction: Z, sectors: 6, low: "low".into(), high: "high".into(), tolerance: None };
        m.add_cyclic_symmetry("cyc", c.clone()).unwrap();
        let six = inputs(&m);
        assert_ne!(before, six, "a result solved without the symmetry is out of date");
        assert!(six.contains("\"low\""), "{six}");
        m.replace_cyclic_symmetry("cyc", CyclicSymmetry { sectors: 7, ..c }).unwrap();
        assert_ne!(six, inputs(&m));
    }

    #[test]
    fn the_model_checks_its_sets_and_counts() {
        let mut m = Model::default();
        m.add_set("low", crate::Set { nodes: vec![1], ..Default::default() }).unwrap();
        let c = CyclicSymmetry { axis_origin: O, axis_direction: Z, sectors: 6, low: "low".into(), high: "high".into(), tolerance: None };
        assert!(m.add_cyclic_symmetry("cyc", c.clone()).is_err(), "the high set is missing");
        m.add_set("high", crate::Set { nodes: vec![2], ..Default::default() }).unwrap();
        m.add_cyclic_symmetry("cyc", c.clone()).unwrap();
        assert!(m.add_cyclic_symmetry("cyc", c.clone()).is_err(), "names are unique");
        // Only linear static steps tie the cuts.
        let refused = |m: &Model| m.check().iter().any(|d| d.severity == crate::Severity::Error && d.subject == "cyclic symmetry `cyc`");
        assert!(!refused(&m), "a sector alone is no error");
        m.add_step(Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }), None).unwrap();
        assert!(refused(&m), "no step of the model can solve the sector");
        m.add_step(Step::new("Spin", Procedure::Static { inertia_relief: false }), None).unwrap();
        assert!(!refused(&m), "the static step can");
        m.add_cyclic_symmetry("another", c.clone()).unwrap();
        assert!(refused(&m), "one sector, one symmetry");
        assert!(CyclicSymmetry { sectors: 1, ..c.clone() }.validate().is_err());
        assert!(CyclicSymmetry { high: "low".into(), ..c }.validate().is_err());
    }
}

#[cfg(test)]
mod matching_tests {
    use super::*;

    const Z: [f64; 3] = [0.0, 0.0, 1.0];
    const O: [f64; 3] = [0.0, 0.0, 0.0];

    #[test]
    fn a_node_whose_nearest_partner_is_taken_is_matched_elsewhere() {
        // Four sectors about Z: low 1 and 2 rotate to (0, 0.5) and (0, 0.4). High 10 is within
        // the tolerance of both, high 11 only of node 1, so a nearest-first pass would fail.
        let low = [(1, [0.5, 0.0, 0.0]), (2, [0.4, 0.0, 0.0])];
        let high = [(10, [0.0, 0.45, 0.0]), (11, [0.0, 0.95, 0.0])];
        assert_eq!(pair_sector_nodes(&low, &high, O, Z, 4, 0.5).unwrap(), vec![(1, 11), (2, 10)]);
    }

    #[test]
    fn a_tolerance_too_coarse_for_the_cut_is_refused_not_guessed() {
        let low: Vec<(u32, [f64; 3])> = (1..=65).map(|i| (i, [0.5, 0.0, 0.0])).collect();
        let high: Vec<(u32, [f64; 3])> = (101..=165).map(|i| (i, [0.0, 0.5, 0.0])).collect();
        let e = pair_sector_nodes(&low, &high, O, Z, 4, 0.1).unwrap_err().to_string();
        assert!(e.contains("too coarse"), "{e}");
    }
}
