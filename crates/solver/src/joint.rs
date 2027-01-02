//! Joints whose beams are all released from them (#2352). Where every beam at a node is pinned to it, the node itself can
//! still turn, about one axis or more, and strains nothing: K x = 0 for that motion x, which nobody asks about. It is
//! held here, which changes no other motion: K + z zᵀ, with z = D x for a positive diagonal D of stiffnesses, has the
//! same solution with z·u = 0. A load that works on it has nothing to carry it and is refused.
//!
//! **Finding them.** The motion of a joint may be that of others: a node coupled to a reference point turns with the
//! point. So the search is in the free equations E the joint's translations and rotations follow. K is positive
//! semi-definite, so a motion of E alone without strain, xᵀ K x = 0, is one of the whole model's, K x = 0, and the block
//! K_EE has it. A motion that carries the joint away is a mechanism of the structure, not of the pins, and is left for
//! the factorization to report: springs on the joint's translations take it out of the search. What is left without
//! stiffness is read off the Cholesky factorization of the block with complete pivoting, which ends at the rank
//! (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, §10.3).
//!
//! **Past a limit point** the tangent of a nonlinear step is indefinite: a motion with a negative stiffness has one, and is not
//! free. So pivots are taken by their magnitude, whatever their sign, and a motion is free only where nothing at all is
//! left of its rows. Nor is a motion that carries the joint away ever one of the pins, should the springs above happen to
//! cancel its negative stiffness.
//!
//! **In dynamics** the element's released ends bring the node no inertia (`fieldcraft_fem::beam`), so the motion has no
//! mass either and its acceleration is as undetermined as its displacement: an implicit dynamic step gives it both
//! ([`Held::weigh`]). Where the node has an inertia of its own, a point mass's, or a dashpot ties it to another, the
//! motion is real and stays free: only the combinations of free motions that are idle in mass and damping too are held.
//! An implicit dynamic step then refuses a motion with a dashpot and no inertia, whose first acceleration is undetermined.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::DofKind;

use crate::constraints::Reduction;
use crate::sparse::{Csr, add_entry};
use crate::system::{Mesh, Section, StructuralKernel};
use crate::{Error, Result};

/// A motion of a joint less stiff than this share of the stiffnesses around it is free: far above the round-off of the
/// sums it comes from, and far below the torsion of any section that could still hold it. Inertia likewise.
const FREE: f64 = 1e-10; // a ratio of stiffnesses
/// A load on a free motion that is more than this share of the largest load is one, not round-off.
const LOADED: f64 = 1e-9; // unit-factors: a ratio of loads
/// The most equations a joint may follow for its free motions to be looked for: the block is dense. A rigid coupling
/// follows six; one spread over more than this many is carried by what it is spread over.
const MOST_FOLLOWED: usize = 64;

/// A free motion of a joint that was held: x and z = D x over the free equations, with z·x = 1.
pub(crate) struct Held {
    motion: Vec<(usize, f64)>,
    hold: Vec<(usize, f64)>,
    /// The inertia [`Held::weigh`] gives it, per unit of its stiffness: the largest mass of the model at the beam's
    /// length (any will do where nothing else moves).
    inertia: f64,
}

impl Held {
    /// Add `scale` z zᵀ to `a`.
    fn add(&self, a: &mut Csr, scale: f64) -> Result<()> {
        for &(i, x) in &self.hold {
            for &(j, y) in &self.hold {
                add_entry(a, i, j, scale * x * y)?;
            }
        }
        Ok(())
    }

    /// Give the motion an inertia in the reduced mass `m`, where it has none. Nothing excites it, so it changes no result.
    pub fn weigh(&self, m: &mut Csr) -> Result<()> {
        self.add(m, self.inertia)
    }

    /// Take the motion out of `v`.
    pub fn still(&self, v: &mut [f64]) {
        let share: f64 = self.hold.iter().filter_map(|(e, z)| Some(z * v.get(*e)?)).sum();
        for (e, x) in &self.motion {
            if let Some(v) = v.get_mut(*e) {
                *v -= share * x;
            }
        }
    }
}

/// The stiffness of the beams released at a joint: the largest bending stiffness of their ends and that beam's length.
#[derive(Clone, Copy, Default)]
struct Measure {
    stiffness: f64,
    length: f64,
}

/// Hold the free motions of joints with released beam ends in the reduced stiffness `k`, under the reduced `loads`, but
/// for those the reduced `mass` or `damping` resists; the motions held.
pub(crate) fn hold_loose(mesh: &Mesh, reduction: &Reduction, k: &mut Csr, [mass, damping]: [Option<&Csr>; 2], loads: &[&[f64]]) -> Result<Vec<Held>> {
    let mut joints: BTreeMap<usize, Measure> = BTreeMap::new();
    for s in &mesh.structural {
        let Section::Beam { releases, .. } = s.section else { continue };
        if releases.is_none() {
            continue;
        }
        let StructuralKernel::Beam(beam) = s.kernel()? else { continue };
        for (slot, released) in s.nodes.iter().zip(releases.0) {
            let joint = joints.entry(*slot).or_default();
            if released.iter().skip(3).any(|r| *r) && beam.end_stiffness() > joint.stiffness {
                *joint = Measure { stiffness: beam.end_stiffness(), length: beam.length() };
            }
        }
    }
    joints.retain(|_, j| j.stiffness > 0.0 && j.length > 0.0);
    if joints.is_empty() {
        return Ok(Vec::new());
    }
    let loads: Vec<(&[f64], f64)> = loads.iter().map(|load| (*load, largest(load.iter().copied()))).collect();
    let translates = |e: usize| reduction.eq_dof.get(e).and_then(|dof| mesh.kind(*dof)).is_some_and(|kind| kind.index() < 3);
    // The largest mass that moves anywhere.
    let heaviest = mass.map_or(0.0, |m| largest(m.diagonal().into_iter().enumerate().filter(|(e, _)| translates(*e)).map(|(_, v)| v)));

    let mut held = Vec::new();
    for (slot, Measure { stiffness, length }) in joints {
        let row = |kind: Option<DofKind>| -> Vec<(usize, f64)> {
            kind.and_then(|kind| mesh.layout.dof(slot, kind)).map(|dof| reduction.free_row(dof).collect::<Vec<_>>()).unwrap_or_default()
        };
        let (moves, turns) = ([0, 1, 2].map(|a| row(DofKind::translation(a))), [0, 1, 2].map(|a| row(DofKind::rotation(a))));
        let followed: BTreeSet<usize> = moves.iter().chain(&turns).flatten().map(|(e, _)| *e).collect();
        let followed: Vec<usize> = followed.into_iter().collect();
        let n = followed.len();
        if n == 0 || n > MOST_FOLLOWED {
            continue;
        }
        let spring = stiffness / (length * length);
        // D: the stiffness a motion of each equation is measured by.
        let unit: Vec<f64> = followed.iter().map(|e| if translates(*e) { spring } else { stiffness }).collect();
        let mut block = block_of(k, &followed);
        let carried = moves
            .each_ref()
            .map(|along| -> Vec<(usize, f64)> { along.iter().filter_map(|(e, c)| Some((followed.binary_search(e).ok()?, *c))).collect() });
        for along in &carried {
            for &(i, a) in along {
                for &(j, b) in along {
                    block[i * n + j] += spring * a * b;
                }
            }
        }
        // In units of its own diagonal, or of D where that is next to nothing.
        let scale: Vec<f64> = unit.iter().enumerate().map(|(i, d)| 1.0 / block[i * n + i].max(*d).sqrt()).collect();
        for (i, a) in scale.iter().enumerate() {
            for (j, b) in scale.iter().enumerate() {
                block[i * n + j] *= a * b;
            }
        }
        let mut found = without_stiffness(block, n);
        for x in &mut found {
            for (x, s) in x.iter_mut().zip(&scale) {
                *x *= s;
            }
        }
        // The springs' share of what a motion meets: without stiffness, next to none.
        found.retain(|x| {
            let moved = |along: &Vec<(usize, f64)>| along.iter().map(|&(i, c)| c * x[i]).sum::<f64>();
            spring * carried.iter().map(moved).map(|d| d * d).sum::<f64>() <= 2.0 * FREE
        });
        let others: Vec<Vec<f64>> = [mass, damping].into_iter().flatten().map(|a| block_of(a, &followed)).collect();
        for x in idle(orthonormal(found, &unit), &unit, &others) {
            for (load, most) in &loads {
                let work: f64 = followed.iter().zip(&x).filter_map(|(e, x)| Some(x * load.get(*e)?)).sum();
                if work.abs() > LOADED * most * x.iter().map(|x| x.abs()).sum::<f64>() {
                    let label = mesh.labels.get(slot).copied().unwrap_or_default();
                    return Err(Error::Invalid(format!(
                        "node {label} carries a moment, but every beam there is released from it and it turns freely: keep one beam fixed to it, or take the moment away"
                    )));
                }
            }
            let over = |values: Vec<f64>| -> Vec<(usize, f64)> { followed.iter().copied().zip(values).filter(|(_, v)| *v != 0.0).collect() };
            let free = Held {
                hold: over(x.iter().zip(&unit).map(|(x, d)| x * d).collect()),
                motion: over(x),
                inertia: if heaviest > 0.0 { heaviest * length * length / stiffness } else { 1.0 },
            };
            free.add(k, 1.0)?;
            held.push(free);
        }
    }
    Ok(held)
}

/// The motions `found` made independent: xᵀ D y = 0 between two of them and xᵀ D x = 1, with D the diagonal `unit`.
fn orthonormal(found: Vec<Vec<f64>>, unit: &[f64]) -> Vec<Vec<f64>> {
    let product = |x: &[f64], y: &[f64]| -> f64 { x.iter().zip(y).zip(unit).map(|((x, y), d)| x * y * d).sum() };
    let mut out: Vec<Vec<f64>> = Vec::new();
    for mut x in found {
        for other in &out {
            let share = product(&x, other);
            for (x, y) in x.iter_mut().zip(other) {
                *x -= share * y;
            }
        }
        let size = product(&x, &x).sqrt();
        if size.is_finite() && size > 0.0 {
            x.iter_mut().for_each(|x| *x /= size);
            out.push(x);
        }
    }
    out
}

/// The combinations of the motions `found` ([`orthonormal`]) that none of the matrices `others` resists: those without
/// stiffness in them, each matrix measured by its own largest entry.
fn idle(found: Vec<Vec<f64>>, unit: &[f64], others: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let (n, count) = (unit.len(), found.len());
    let mut active = vec![0.0; count * count];
    for a in others {
        let most = largest(unit.iter().enumerate().map(|(i, d)| a[i * n + i] / d));
        if most <= 0.0 {
            continue;
        }
        for (i, x) in found.iter().enumerate() {
            for (j, y) in found.iter().enumerate() {
                let work: f64 = (0..n).map(|r| x[r] * (0..n).map(|c| a[r * n + c] * y[c]).sum::<f64>()).sum();
                active[i * count + j] += work / most;
            }
        }
    }
    let combined = |shares: Vec<f64>| -> Vec<f64> { (0..n).map(|r| found.iter().zip(&shares).map(|(x, s)| s * x[r]).sum()).collect() };
    orthonormal(without_stiffness(active, count).into_iter().map(combined).collect(), unit)
}

/// The largest magnitude among `values`.
fn largest(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, |m, v| m.max(v.abs()))
}

/// The block of `a` on the equations `of`, which are in order, row by row.
fn block_of(a: &Csr, of: &[usize]) -> Vec<f64> {
    let n = of.len();
    let mut out = vec![0.0; n * n];
    for (i, e) in of.iter().enumerate() {
        let (columns, values) = a.row(*e);
        for (c, v) in columns.iter().zip(values) {
            if let Ok(j) = of.binary_search(c) {
                out[i * n + j] = *v;
            }
        }
    }
    out
}

/// The vectors y with A y = 0 of the symmetric n × n matrix `a` with a diagonal of one at most in magnitude, by its
/// factorization Rᵀ S R, S the signs of the pivots, with diagonal pivoting: where no pivot above [`FREE`] in magnitude is left,
/// each column left over whose rows are as empty gives one, 1 in its own place and −R₁₁⁻¹ R₁₂ in the pivots'. Of a positive
/// semi-definite matrix it is the Cholesky factorization with complete pivoting, and every column left over is one.
fn without_stiffness(mut a: Vec<f64>, n: usize) -> Vec<Vec<f64>> {
    let mut left: Vec<usize> = (0..n).collect();
    let mut rows: Vec<(usize, Vec<f64>)> = Vec::new();
    while let Some((at, pivot)) = left.iter().map(|&i| a[i * n + i]).enumerate().reduce(|m, d| if d.1.abs() > m.1.abs() { d } else { m })
        && pivot.abs() > FREE
    {
        let p = left.remove(at);
        let (root, sign) = (pivot.abs().sqrt(), pivot.signum());
        let mut row = vec![0.0; n];
        row[p] = root;
        for &j in &left {
            row[j] = sign * a[p * n + j] / root;
        }
        for &i in &left {
            for &j in &left {
                a[i * n + j] -= sign * row[i] * row[j];
            }
        }
        rows.push((p, row));
    }
    // Two motions may have a stiffness between them and none of their own, where the matrix is indefinite.
    let empty = |i: usize| left.iter().all(|&j| a[i * n + j].abs() <= 2.0 * FREE);
    let solve = |free: usize| {
        let mut y = vec![0.0; n];
        y[free] = 1.0;
        for (p, row) in rows.iter().rev() {
            // The rows after this one hold the pivots already found; `row` is zero at the pivots before it.
            let pull: f64 = row.iter().zip(&y).enumerate().filter(|(j, _)| j != p).map(|(_, (r, y))| r * y).sum();
            y[*p] = -pull / row[*p];
        }
        y
    };
    left.iter().filter(|&&free| empty(free)).map(|&free| solve(free)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_has_no_stiffness_is_found_to_the_rank() {
        // Springs along (1, 1, 0)/√2 and (0, 1, 1)/√2 leave (1, −1, 1) free.
        let springs = [[1.0, 1.0, 0.0], [0.0, 1.0, 1.0]];
        let a: Vec<f64> = (0..9).map(|at| springs.iter().map(|s| 0.5 * s[at / 3] * s[at % 3]).sum()).collect();
        let free = without_stiffness(a, 3);
        assert_eq!(free.len(), 1);
        let y = &free[0];
        assert!((y[0] + y[1]).abs() < 1e-15 && (y[1] + y[2]).abs() < 1e-15 && y[0] != 0.0, "{y:?}");
        assert!(without_stiffness(vec![1.0, 0.5, 0.5, 1.0], 2).is_empty());
        assert_eq!(without_stiffness(vec![0.0; 4], 2), [[1.0, 0.0], [0.0, 1.0]]);
        assert!(without_stiffness(Vec::new(), 0).is_empty());
        // A negative stiffness is one, and so is one between two motions that have none alone.
        assert_eq!(without_stiffness(vec![-0.5, 0.0, 0.0, 0.0], 2), [[0.0, 1.0]]);
        assert!(without_stiffness(vec![0.0, 0.5, 0.5, 0.0], 2).is_empty());
    }

    #[test]
    fn only_what_nothing_else_resists_is_idle() {
        let unit = [4.0, 1.0];
        let free = || orthonormal(vec![vec![1.0, 0.0], vec![1.0, 1.0]], &unit);
        assert_eq!(free(), [[0.5, 0.0], [0.0, 1.0]]);
        assert_eq!(idle(free(), &unit, &[vec![0.0; 4]]).len(), 2);
        assert!(idle(free(), &unit, &[vec![2.0, 0.0, 0.0, 2.0]]).is_empty());
        // An inertia (or a dashpot) that resists the two together leaves their difference.
        let difference = idle(free(), &unit, &[vec![0.0; 4], vec![1e-3, 1e-3, 1e-3, 1e-3]]);
        assert!(difference.len() == 1 && (difference[0][0] + difference[0][1]).abs() < 1e-12 && difference[0][0] != 0.0, "{difference:?}");
        // Each of two matrices resists one: none is left.
        assert!(idle(free(), &unit, &[vec![1e9, 0.0, 0.0, 0.0], vec![0.0, 0.0, 0.0, 1e-9]]).is_empty());
    }
}
