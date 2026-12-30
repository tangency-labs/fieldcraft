//! Damage that grows by the average of its surroundings, so that the band it gathers in has a width of its own and not the
//! elements' (G. Pijaudier-Cabot, Z. P. Bažant, *Nonlocal damage theory*, J. Eng. Mech. 113(10):1512–1533, 1987; the rate of
//! the damage averaged over the undeformed body: V. Tvergaard, A. Needleman, *Effects of nonlocal damage in porous plastic
//! solids*, Int. J. Solids Struct. 32(8–9):1063–1077, 1995).
//!
//! ΔD(x) = ∫ α(|x − y|) ΔD_local(y) dV / ∫ α(|x − y|) dV, with the bell α(r) = (1 − r²/R²)² for r < R and 0 beyond (Z. P.
//! Bažant, M. Jirásek, *Nonlocal integral formulations of plasticity and damage: survey of progress*, J. Eng. Mech.
//! 128(11):1119–1149, 2002).
//!
//! The integrals are sums over the elements' centres and undeformed volumes. The elements of one material average among
//! themselves, without the ones that have eroded. The weights are divided by their sum, so an even damage stays as it is up to
//! the edge of the body.

use std::collections::BTreeMap;

use crate::elements::ElementState;
use crate::system::System;
use crate::{Error, Result};

/// The most pairs of elements that average with one another (16 bytes each).
const MAX_PAIRS: usize = 20_000_000;
/// Elements per block of the parallel sums.
const GRAIN: usize = 256;

/// The elements that average their damage and, for each, its neighbours (itself among them) with their weights α V.
#[derive(Debug, Clone, Default)]
pub struct Averages {
    /// Positions in [`System::elements`], with their material.
    members: Vec<(usize, usize)>,
    /// Where each member's neighbours start in `neighbours`, and the end of the last.
    starts: Vec<usize>,
    neighbours: Vec<(usize, f64)>,
}

/// An element of a material that averages.
struct Member {
    index: usize,
    centre: [f64; 3],
    volume: f64,
}

/// The undeformed solid and plane elements of material `material`.
fn members(sys: &System, material: usize) -> Vec<Member> {
    let member = |index: usize, nodes: &[usize], volume: f64| {
        let mut centre = [0.0; 3];
        for node in nodes {
            let x = sys.xyz.get(*node).copied().unwrap_or_default();
            for k in 0..3 {
                centre[k] += x[k] / nodes.len() as f64;
            }
        }
        Member { index, centre, volume }
    };
    let mut out = Vec::new();
    out.extend(sys.hexes.iter().filter(|e| e.material == material).map(|e| member(e.index, &e.nodes, e.kinematics.volume)));
    out.extend(sys.tets.iter().filter(|e| e.material == material).map(|e| member(e.index, &e.nodes, e.kinematics.volume)));
    out.extend(sys.quads.iter().filter(|e| e.material == material).map(|e| member(e.index, &e.nodes, e.kinematics.volume)));
    out.extend(sys.tris.iter().filter(|e| e.material == material).map(|e| member(e.index, &e.nodes, e.kinematics.volume)));
    out
}

impl Averages {
    /// The averages of the materials with a `nonlocal_radius`; `None` without one. Warns about elements too large to average.
    pub fn new(sys: &System, warnings: &mut Vec<String>) -> Result<Option<Averages>> {
        let mut out = Averages { starts: vec![0], ..Averages::default() };
        for (material, m) in sys.materials.iter().enumerate() {
            let Some(radius) = m.nonlocal_radius else { continue };
            let elements = members(sys, material);
            let cell = |x: &[f64; 3]| x.map(|c| (c / radius).floor());
            // Within these the cells are whole numbers apart from one another.
            if elements.iter().any(|e| cell(&e.centre).iter().any(|c| !(c.abs() < 2f64.powi(52)))) {
                return Err(Error::Limit(format!("material `{}`: the averaging radius {radius:e} is too small for a model of this size", m.name)));
            }
            let mut cells: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
            for (i, e) in elements.iter().enumerate() {
                cells.entry(cell(&e.centre).map(|c| c as i64)).or_default().push(i);
            }
            let mut alone = 0usize;
            for e in &elements {
                let [a, b, c] = cell(&e.centre).map(|c| c as i64);
                let first = out.neighbours.len();
                for near in (0..27).map(|k| [a + k % 3 - 1, b + k / 3 % 3 - 1, c + k / 9 - 1]) {
                    for other in cells.get(&near).into_iter().flatten().filter_map(|i| elements.get(*i)) {
                        let apart: f64 = (0..3).map(|k| ((other.centre[k] - e.centre[k]) / radius).powi(2)).sum();
                        if apart < 1.0 {
                            out.neighbours.push((other.index, (1.0 - apart) * (1.0 - apart) * other.volume));
                        }
                    }
                }
                if out.neighbours.len() > MAX_PAIRS {
                    return Err(Error::Limit(format!(
                        "material `{}`: more than {MAX_PAIRS} pairs of elements lie within the averaging radius {radius:e}; use a smaller radius or a coarser mesh",
                        m.name
                    )));
                }
                alone += usize::from(out.neighbours.len() - first <= 1);
                out.members.push((e.index, material));
                out.starts.push(out.neighbours.len());
            }
            if alone > 0 {
                warnings.push(format!(
                    "material `{}`: {alone} of its {} elements have no other one within the averaging radius {radius:e}, so their damage still depends on their size; use elements of a third of the radius or less",
                    m.name,
                    elements.len()
                ));
            }
        }
        Ok((!out.members.is_empty()).then_some(out))
    }

    /// Give each element the average of the damage its surroundings have taken in this increment.
    pub fn apply(&self, sys: &System, states: &mut [ElementState]) {
        let takes = |index: usize| states.get(index).is_some_and(|s| s.failed.is_none() && s.point.pending != [0.0; 2]);
        if !self.members.iter().any(|(index, _)| takes(*index)) {
            return;
        }
        let added: Vec<[f64; 2]> = fieldcraft_parallel::map_grained(self.members.len(), GRAIN, |i| {
            let range = self.starts.get(i).copied().unwrap_or(0)..self.starts.get(i + 1).copied().unwrap_or(0);
            let (mut sum, mut all) = ([0.0; 2], 0.0);
            for (index, weight) in self.neighbours.get(range).unwrap_or_default() {
                if let Some(s) = states.get(*index).filter(|s| s.failed.is_none()) {
                    all += weight;
                    for k in 0..2 {
                        sum[k] += weight * s.point.pending[k];
                    }
                }
            }
            if all > 0.0 { sum.map(|s| s / all) } else { [0.0; 2] }
        });
        for ((index, material), added) in self.members.iter().zip(added) {
            if let (Some(s), Some(j2)) = (states.get_mut(*index), sys.materials.get(*material).and_then(|m| m.j2.as_ref()))
                && s.failed.is_none()
            {
                j2.take_damage(&mut s.point, added);
            }
        }
    }
}
