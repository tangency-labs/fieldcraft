//! Ties: non-matching meshes bonded by mortar constraints with dual shape functions.
//!
//! Each node A of a tie's secondary surface follows the main surface under it through the
//! mortar condition ∫ ψ_A (u_s − u_m) dA = 0 per direction, integrated over the overlaps of the
//! secondary faces with the main faces in the reference configuration
//! ([`fieldcraft_fem::mortar::integrate_faces`]).
//! The multiplier space uses the dual shape functions of each secondary face, ψ_a = Σ_b A_ab Φ_b
//! with A = D M⁻¹ (M_ab = ∫ Φ_a Φ_b over the face, D = diag ∫ Φ_a), biorthogonal to the face's
//! transformed basis Φ, ∫ ψ_a Φ_b = δ_ab ∫ Φ_a (B. I. Wohlmuth, *A mortar finite element method
//! using dual spaces for the Lagrange multiplier*, SIAM J. Numer. Anal. 38(3):989–1012, 2000;
//! M. A. Puso, T. A. Laursen, J. Solberg, *A segment-to-segment mortar contact method for
//! quadratic elements and large deformations*, CMAME 197:555–566, 2008;
//! A. Popp, B. I. Wohlmuth, M. W. Gee, W. A. Wall, *Dual quadratic mortar finite element methods
//! for 3D finite deformation contact*, SIAM J. Sci. Comput. 34(4):B421–B446, 2012, §2.2–2.3).
//! On linear faces (tri3, quad4) the transformed basis Φ coincides with N; on quadratic faces
//! (tri6, quad8) Φ = T N is the positive-integral transformed basis (α = 1/4 for tri6, α = 3/8 for
//! quad8), so every corner and mid-side node receives a strictly positive diagonal entry D_aa
//! while preserving exact biorthogonality to Φ and exact pointwise constant reproduction
//! Σ_a ψ_a(ξ) = 1 (since M 1 = D 1 implies 1ᵀ A = 1ᵀ). Expanding the secondary field in Φ gives
//! the transformed nodal values û = T⁻ᵀ u (û_c = u_c at corners, û_m = (u_m − α(u_c1 + u_c2))/(1 − 2α)
//! at a mid-side node m between corners c1, c2). The mortar matrix of the secondary side is then
//! diagonal in û, giving
//!
//!   û_A = Σ_J w_AJ u_J,   w_AJ = M_AJ / Σ_K M_AK,   M_AJ = Σ_overlaps ∫ ψ_A N_J dA,
//!
//! i.e. u_c = Σ_J w_cJ u_J at corner and linear nodes, and
//! u_m = α(u_c1 + u_c2) + (1 − 2α) Σ_J w_mJ u_J at quadratic mid-side nodes,
//! a linear constraint row per direction that the constraint elimination takes like a coupling's
//! ([`crate::constraints`]): the secondary node is the intended dependent. Where a secondary
//! face is wholly covered, Σ_K M_AK = ∫ Φ_A, the plain mortar condition; dividing by the sum keeps
//! rigid motions exact at the surface's edges, where it is not. A uniform stress crosses a tie on
//! flat faces exactly (the tie patch test), because the dual mortar conditions are satisfied by
//! the linear field on both sides.
//!
//! **Nodes in several ties.** A node on the secondary surfaces of several ties (two secondary
//! surfaces meeting at an edge: a partition's cut faces and a body's outer faces, a chip's
//! underside and its sides) gets one constraint, over the main faces of all of them together, as
//! if they were one tie. Two constraints, one per tie, would nearly repeat each other, and
//! eliminating the second divides by round-off: the solution is then silently wrong (#389).
//! Two ties holding one interface both ways (a node following a node that follows it) are an
//! error naming them, and so are constraints that still nearly repeat each other (a tie and a
//! coupling on one node, longer loops; [`crate::constraints`]).
//!
//! **Pairing.** Each secondary face takes the main faces whose boxes, grown by the position
//! tolerance, overlap its own, and that it overlaps along its normal with a mean gap within the
//! tolerance (by default half the thickness of the main element). A secondary node with no main
//! face under it stays free, with a warning. The constraints are small-displacement (linear)
//! constraints in nonlinear steps too.
//!
//! **Temperature.** The same weights tie each secondary node's temperature to the main nodes'
//! (T_A = Σ_J w_AJ T_J) in heat transfer and in the heat part of coupled temperature–displacement
//! steps: the temperature analogue of the displacement tie, so a linear temperature field crosses
//! a flat tie exactly, and since the constraint is eliminated (no interface resistance), the heat
//! leaving one side enters the other.
//!
//! **Scope.** Linear and quadratic solid faces (tri3, quad4, tri6, quad8, including mixed
//! linear/quadratic pairs) in 3D models; explicit dynamics refuses ties by name.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::DofKind;
use fieldcraft_fem::contact::{Aabb, Grid, bounds};
use fieldcraft_fem::mortar::{FACE_NODES, alpha, integrate_faces, reversed};
use fieldcraft_model::{Model, Resolved};

use crate::constraints::{Row, Source};
use crate::contact::faces;
use crate::system::Mesh;
use crate::{Error, Result};

type Vec3 = fieldcraft_fem::frame::Vec3;

/// Faces per main grid cell budget (the grid's cap is this times the faces).
const GRID_CELLS_PER_FACE: usize = 4;

/// A secondary coefficient below this fraction of its node's total is round-off.
const NEGLIGIBLE: f64 = 1e-12; // unit-factors: relative to the node's total

/// x = M⁻¹ b for a small symmetric positive definite M (Gauss–Jordan with partial pivoting);
/// `None` when it is singular.
fn solve(m: &[[f64; FACE_NODES]; FACE_NODES], n: usize, b: [f64; FACE_NODES]) -> Option<[f64; FACE_NODES]> {
    if n == 0 || n > FACE_NODES {
        return None;
    }
    let mut a = *m;
    let mut x = b;
    for c in 0..n {
        let p = (c..n).max_by(|i, j| a[*i][c].abs().total_cmp(&a[*j][c].abs()))?;
        if !(a[p][c].abs() > 0.0) {
            return None;
        }
        a.swap(c, p);
        x.swap(c, p);
        for r in 0..n {
            if r != c {
                let f = a[r][c] / a[c][c];
                for k in c..n {
                    a[r][k] -= f * a[c][k];
                }
                x[r] -= f * x[c];
            }
        }
    }
    for c in 0..n {
        x[c] /= a[c][c];
    }
    x.iter().take(n).all(|v| v.is_finite()).then_some(x)
}

/// The dual coefficients A = D M⁻¹ of a face of 3, 4, 6 or 8 nodes (rows a: ψ_a = Σ_b A_ab Φ_b),
/// with M_ab = ∫ Φ_a Φ_b dA and D_aa = ∫ Φ_a dA from the positive-integral transformed basis Φ
/// (Puso et al. 2008; Popp et al. 2012, §2.2–2.3).
fn dual(x: &[Vec3]) -> Option<[[f64; FACE_NODES]; FACE_NODES]> {
    let n = x.len();
    if !matches!(n, 3 | 4 | 6 | 8) {
        return None;
    }
    let mirror = reversed(x);
    let mut mass = [[0.0; FACE_NODES]; FACE_NODES];
    let mut diag = [0.0; FACE_NODES];
    integrate_faces(x, &mirror, |p| {
        for a in 0..n {
            diag[a] += p.weight * p.multiplier[a];
            for b in 0..n {
                mass[a][b] += p.weight * p.multiplier[a] * p.multiplier[b];
            }
        }
    })?;
    // A M = D, M symmetric: row a of A solves M (row a)ᵀ = D_aa e_a.
    let mut out = [[0.0; FACE_NODES]; FACE_NODES];
    for a in 0..n {
        if !(diag[a] > 0.0 && diag[a].is_finite()) {
            return None;
        }
        let mut e = [0.0; FACE_NODES];
        e[a] = diag[a];
        out[a] = solve(&mass, n, e)?;
    }
    Some(out)
}

/// One face of a tie surface: its nodes (slots of the caller's numbering, in the face's order)
/// and the depth of the element under it (the default position tolerance is half of it).
pub(crate) struct TieFace {
    pub nodes: Vec<usize>,
    pub thickness: f64,
}

/// The nodes a tie works on: their coordinates and labels by slot, and the faces of a set
/// (`faces(owner, set)`, refusing what the analysis cannot tie).
pub(crate) struct TieNodes<'a, F> {
    pub xyz: &'a [Vec3],
    pub labels: &'a [u32],
    pub faces: F,
}

/// Participating node slots of one named mortar tie.
pub(crate) struct TieParticipants {
    /// Tied secondary node slots (plus corner slots referenced by tied quadratic mid-side rows).
    pub secondary: Vec<usize>,
    /// Main node slots receiving non-negligible mortar weights from this tie.
    pub main: Vec<usize>,
    /// Secondary nodes left untied outside the position tolerance.
    pub untied: usize,
    /// Tied secondary nodes shared with at least one other tie.
    pub shared: usize,
}

struct Paired<'m> {
    follows: BTreeMap<usize, (Vec<&'m str>, Vec<(usize, f64)>)>,
    per_tie: BTreeMap<&'m str, TieParticipants>,
}

#[derive(Default)]
struct TieAccum {
    secondary: BTreeSet<usize>,
    main: BTreeSet<usize>,
    untied: usize,
    shared: usize,
}

fn pair<'m, F>(model: &'m Model, nodes: &TieNodes<'_, F>, warnings: &mut Vec<String>) -> Result<Paired<'m>>
where
    F: Fn(&str, &str) -> Result<Vec<TieFace>>,
{
    // Per secondary node (slot): the ties it is a secondary node of, and its main nodes'
    // weights M_AJ summed over them.
    let mut held: BTreeMap<usize, (Vec<&'m str>, BTreeMap<usize, f64>)> = BTreeMap::new();
    // Per (tie, secondary node): main node raw mortar weights M_AJ from that tie alone.
    let mut by_tie: BTreeMap<(&'m str, usize), BTreeMap<usize, f64>> = BTreeMap::new();
    // Per secondary quadratic mid-side node (slot): its two corner slots (sorted) and face node
    // count (6 for tri6, 8 for quad8), which fixes the basis transformation parameter α.
    let mut mid_sides: BTreeMap<usize, (usize, usize, usize)> = BTreeMap::new();
    let corners = |f: &TieFace| -> Vec<Vec3> { f.nodes.iter().map(|n| nodes.xyz.get(*n).copied().unwrap_or_default()).collect() };
    let label = |n: usize| nodes.labels.get(n).copied().unwrap_or(0);
    for (name, tie) in model.ties() {
        let owner = format!("tie `{name}`");
        let secondary = (nodes.faces)(&owner, &tie.secondary)?;
        let main = (nodes.faces)(&owner, &tie.main)?;
        for f in secondary.iter().filter(|f| f.nodes.len() > 4) {
            let c = f.nodes.len() / 2;
            for k in 0..c {
                if let (Some(&m), Some(&a), Some(&b)) = (f.nodes.get(c + k), f.nodes.get(k), f.nodes.get((k + 1) % c)) {
                    let entry = (a.min(b), a.max(b), f.nodes.len());
                    let prev = *mid_sides.entry(m).or_insert(entry);
                    if prev.2 != entry.2 {
                        return Err(Error::NotSupported(format!(
                            "{owner}: mid-side node {} is shared by a tri6 face and a quad8 face of the secondary surface (their multiplier bases differ there); mesh that surface with one kind of quadratic face, or make the other surface secondary",
                            label(m)
                        )));
                    }
                    if prev.0 != entry.0 || prev.1 != entry.1 {
                        return Err(Error::Invalid(format!(
                            "{owner}: mid-side node {} lies on two different edges of the secondary surface",
                            label(m)
                        )));
                    }
                }
            }
        }
        let main_x: Vec<Vec<Vec3>> = main.iter().map(corners).collect();
        let reach = |f: &TieFace| tie.position_tolerance.unwrap_or(0.5 * f.thickness);
        let boxes: Vec<Aabb> = main.iter().zip(&main_x).map(|(f, x)| bounds(x, reach(f))).collect();
        let grid = Grid::new(&boxes, GRID_CELLS_PER_FACE * boxes.len() + 64);
        let mut candidates = Vec::new();
        for f in &secondary {
            let xs = corners(f);
            let first = f.nodes.first().map_or(0, |n| label(*n));
            let coefficients = dual(&xs).ok_or_else(|| Error::Invalid(format!("{owner}: a secondary face at node {first} has no area")))?;
            for n in &f.nodes {
                let (ties, _) = held.entry(*n).or_default();
                if ties.last() != Some(&name.as_str()) {
                    ties.push(name.as_str());
                }
            }
            grid.candidates_in(&bounds(&xs, 0.0), &mut candidates);
            for &c in &candidates {
                let (Some(m), Some(xm)) = (main.get(c as usize), main_x.get(c as usize)) else { continue };
                if m.nodes.iter().any(|n| f.nodes.contains(n)) {
                    continue;
                }
                let (ns, nm) = (f.nodes.len().min(FACE_NODES), m.nodes.len().min(FACE_NODES));
                let mut local = [[0.0; FACE_NODES]; FACE_NODES];
                let (mut area, mut gap) = (0.0, 0.0);
                integrate_faces(&xs, xm, |p| {
                    area += p.weight;
                    gap += p.weight * p.gap().abs();
                    for a in 0..ns {
                        let psi: f64 = (0..ns).map(|b| coefficients[a][b] * p.multiplier[b]).sum();
                        for j in 0..nm {
                            local[a][j] += p.weight * psi * p.main[j];
                        }
                    }
                });
                if !(area > 0.0) || gap / area > reach(m) {
                    continue;
                }
                for (a, s) in f.nodes.iter().enumerate() {
                    let (_, row) = held.entry(*s).or_default();
                    let tie_row = by_tie.entry((name.as_str(), *s)).or_default();
                    for (j, mn) in m.nodes.iter().enumerate() {
                        *row.entry(*mn).or_insert(0.0) += local[a][j];
                        *tie_row.entry(*mn).or_insert(0.0) += local[a][j];
                    }
                }
            }
        }
    }
    // One constraint per secondary node, over the main faces of all its ties together: two ties
    // holding one node (secondary surfaces meeting at an edge) would otherwise give it two
    // constraints that nearly repeat each other (#389).
    let mut free: BTreeMap<&str, Vec<u32>> = BTreeMap::new();
    let mut shared: BTreeMap<Vec<&str>, Vec<u32>> = BTreeMap::new();
    let mut per_tie_sets: BTreeMap<&'m str, TieAccum> = model.ties().keys().map(|n| (n.as_str(), TieAccum::default())).collect();
    // Per held node: its ties and the nodes it follows (main nodes, plus the two edge corners
    // with weight α at quadratic mid-side nodes from u_m = α(u_c1 + u_c2) + (1 − 2α) û_m).
    let mut follows: BTreeMap<usize, (Vec<&'m str>, Vec<(usize, f64)>)> = BTreeMap::new();
    for (node, (ties, row)) in &held {
        let Some(&name) = ties.first() else { continue };
        let total: f64 = row.values().sum();
        if !(total.abs() > 0.0 && total.is_finite()) {
            free.entry(name).or_default().push(label(*node));
            for &tie_name in ties {
                per_tie_sets.entry(tie_name).or_default().untied += 1;
            }
            continue;
        }
        let active_ties: Vec<&'m str> = ties
            .iter()
            .copied()
            .filter(|&tie_name| {
                by_tie.get(&(tie_name, *node)).is_some_and(|w_map| {
                    let s: f64 = w_map.values().sum();
                    s.abs() > 0.0 && s.is_finite()
                })
            })
            .collect();
        if active_ties.len() > 1 {
            shared.entry(active_ties.clone()).or_default().push(label(*node));
        }
        let scale = if let Some(&(_, _, count)) = mid_sides.get(node) { 1.0 - 2.0 * alpha(count) } else { 1.0 };
        for &tie_name in ties {
            let entry = per_tie_sets.entry(tie_name).or_default();
            if !active_ties.contains(&tie_name) {
                entry.untied += 1;
                continue;
            }
            entry.secondary.insert(*node);
            if let Some(&(c1, c2, _)) = mid_sides.get(node) {
                entry.secondary.insert(c1);
                entry.secondary.insert(c2);
            }
            if active_ties.len() > 1 {
                entry.shared += 1;
            }
            for (mn, w) in by_tie.get(&(tie_name, *node)).into_iter().flatten() {
                if (scale * (*w / total)).abs() > NEGLIGIBLE {
                    entry.main.insert(*mn);
                }
            }
        }
        let terms: Vec<(usize, f64)> = if let Some(&(c1, c2, count)) = mid_sides.get(node) {
            let a = alpha(count);
            let mut merged: BTreeMap<usize, f64> = BTreeMap::new();
            for (j, w) in row {
                *merged.entry(*j).or_insert(0.0) += scale * (w / total);
            }
            *merged.entry(c1).or_insert(0.0) += a;
            *merged.entry(c2).or_insert(0.0) += a;
            merged.into_iter().filter(|(_, w)| w.abs() > NEGLIGIBLE).collect()
        } else {
            row.iter().map(|(j, w)| (*j, w / total)).filter(|(_, w)| w.abs() > NEGLIGIBLE).collect()
        };
        follows.insert(*node, (ties.clone(), terms));
    }
    // A node may not follow a node that follows it (a tie each way on one interface): the two
    // constraints would hold both twice.
    for (node, (ties, terms)) in &follows {
        for (j, _) in terms {
            let Some((back, theirs)) = follows.get(j) else { continue };
            if theirs.iter().any(|(k, _)| k == node) {
                let names = |t: &Vec<&str>| t.iter().map(|n| format!("tie `{n}`")).collect::<Vec<_>>().join(" and ");
                let at = nodes.xyz.get(*node).copied().unwrap_or_default();
                return Err(Error::Invalid(format!(
                    "{} and {} hold one interface both ways: node {} at ({:.6}, {:.6}, {:.6}) follows node {}, which follows it back, over-constraining both; tie each interface one way only",
                    names(ties),
                    names(back),
                    label(*node),
                    at[0],
                    at[1],
                    at[2],
                    label(*j)
                )));
            }
        }
    }
    for (name, list) in &free {
        warnings.push(format!(
            "tie `{name}`: {} secondary node(s) have no main face within the position tolerance and stay free (node {} first)",
            list.len(),
            list.first().copied().unwrap_or(0)
        ));
    }
    for (ties, list) in &shared {
        let names: Vec<String> = ties.iter().map(|t| format!("`{t}`")).collect();
        warnings.push(format!(
            "ties {}: {} node(s) are secondary nodes of each, and follow their main surfaces together (node {} first)",
            names.join(", "),
            list.len(),
            list.first().copied().unwrap_or(0)
        ));
    }
    let per_tie = per_tie_sets
        .into_iter()
        .map(|(k, a)| {
            (
                k,
                TieParticipants {
                    secondary: a.secondary.into_iter().collect(),
                    main: a.main.into_iter().collect(),
                    untied: a.untied,
                    shared: a.shared,
                },
            )
        })
        .collect();
    Ok(Paired { follows, per_tie })
}

/// The constraint rows of the ties, one per secondary node (of one tie or several) and kind in
/// `kinds` (secondary nodes by slot, kinds in order); `dof(slot, kind)` numbers the degrees of
/// freedom. The same mortar weights tie displacements (the translations) and temperatures (one
/// scalar per node). Warnings name the secondary nodes left free and those several ties share.
pub(crate) fn rows_of<'m, F>(
    model: &'m Model,
    nodes: &TieNodes<'_, F>,
    kinds: &[DofKind],
    dof: impl Fn(usize, DofKind) -> Result<usize>,
    warnings: &mut Vec<String>,
) -> Result<Vec<Row<'m>>>
where
    F: Fn(&str, &str) -> Result<Vec<TieFace>>,
{
    let paired = pair(model, nodes, warnings)?;
    let mut out = Vec::new();
    for (node, (ties, terms)) in &paired.follows {
        let Some(&name) = ties.first() else { continue };
        for &kind in kinds {
            let pivot = dof(*node, kind)?;
            let mut row = vec![(pivot, 1.0)];
            for (j, w) in terms {
                row.push((dof(*j, kind)?, -w));
            }
            out.push(Row { terms: row, pivot, value: 0.0, coupling: name, source: Source::Tie });
        }
    }
    Ok(out)
}

/// The participating secondary and main node slots of tie `tie_name`.
pub(crate) fn participants(model: &Model, resolved: &Resolved, mesh: &Mesh, tie_name: &str) -> Result<TieParticipants> {
    if model.tie(tie_name).is_none() {
        return Err(Error::Invalid(format!("no tie `{tie_name}`")));
    }
    if mesh.theory.is_some() {
        return Err(Error::NotSupported(format!("free-body forces on tie `{tie_name}` in 2D models")));
    }
    let nodes = TieNodes {
        xyz: &mesh.xyz,
        labels: &mesh.labels,
        faces: |owner: &str, set: &str| -> Result<Vec<TieFace>> {
            Ok(faces(model, resolved, mesh, owner, set, true)?.into_iter().map(|f| TieFace { nodes: f.nodes, thickness: f.thickness }).collect())
        },
    };
    let mut paired = pair(model, &nodes, &mut Vec::new())?;
    paired.per_tie.remove(tie_name).ok_or_else(|| Error::Invalid(format!("no tie `{tie_name}`")))
}

/// The displacement constraint rows of every tie in a structural analysis (three translations
/// per secondary node).
pub fn rows<'m>(model: &'m Model, resolved: &Resolved, mesh: &Mesh, warnings: &mut Vec<String>) -> Result<Vec<Row<'m>>> {
    if model.ties().is_empty() {
        return Ok(Vec::new());
    }
    if mesh.theory.is_some() {
        let name = model.ties().keys().next().map_or("", String::as_str);
        return Err(Error::NotSupported(format!("ties (tie `{name}`) in 2D models")));
    }
    let nodes = TieNodes {
        xyz: &mesh.xyz,
        labels: &mesh.labels,
        faces: |owner: &str, set: &str| -> Result<Vec<TieFace>> {
            Ok(faces(model, resolved, mesh, owner, set, true)?.into_iter().map(|f| TieFace { nodes: f.nodes, thickness: f.thickness }).collect())
        },
    };
    let translations = [DofKind::Ux, DofKind::Uy, DofKind::Uz];
    rows_of(model, &nodes, &translations, |slot, kind| mesh.dof(slot, kind), warnings)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dual_functions_are_biorthogonal_to_the_face_s_own() {
        let quad4 = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.2, 1.0, 0.0], [0.1, 1.3, 0.0]];
        let tri6 = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.3, 1.5, 0.0], [1.0, 0.0, 0.0], [1.15, 0.75, 0.0], [0.15, 0.75, 0.0]];
        let quad8 = [
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.2, 1.0, 0.0],
            [0.1, 1.3, 0.0],
            [1.0, 0.0, 0.0],
            [2.1, 0.5, 0.0],
            [1.15, 1.15, 0.0],
            [0.05, 0.65, 0.0],
        ];
        for face in [&quad4[..3], &quad4[..], &tri6[..], &quad8[..]] {
            let n = face.len();
            // Linear faces solve a 3x3 / 4x4 mass matrix (cond ~ 10) to 1e-12; quadratic faces
            // solve a 6x6 / 8x8 transformed-basis mass matrix (cond ~ 10^2..10^3 on distorted
            // faces), losing ~1-2 digits in Gauss-Jordan elimination.
            let tol = if n <= 4 { 1e-12 } else { 1e-11 };
            let a = dual(face).unwrap();
            let mirror = reversed(face);
            let mut check = [[0.0; FACE_NODES]; FACE_NODES];
            let mut own = [0.0; FACE_NODES];
            let mut ones = [0.0; FACE_NODES];
            let mut max_pou_err = 0.0_f64;
            integrate_faces(face, &mirror, |p| {
                let mut psi_sum = 0.0;
                for i in 0..n {
                    own[i] += p.weight * p.multiplier[i];
                    let psi: f64 = (0..n).map(|b| a[i][b] * p.multiplier[b]).sum();
                    psi_sum += psi;
                    ones[i] += p.weight * psi;
                    for j in 0..n {
                        check[i][j] += p.weight * psi * p.multiplier[j];
                    }
                }
                max_pou_err = max_pou_err.max((psi_sum - 1.0).abs());
            });
            assert!(max_pou_err < tol, "n={n}: max pointwise |Σψ_a(ξ) − 1| = {max_pou_err:.3e} (tol {tol:.0e})");
            for i in 0..n {
                assert!(own[i] > 0.0, "n={n} node {i}: diagonal {} must be positive", own[i]);
                assert!((ones[i] - own[i]).abs() < tol, "n={n} node {i}: ∫ψ_i = {} vs {}", ones[i], own[i]);
                for j in 0..n {
                    let want = if i == j { own[i] } else { 0.0 };
                    assert!((check[i][j] - want).abs() < tol, "n={n} ({i},{j}): {} vs {want}", check[i][j]);
                }
            }
        }
        // Degenerate linear and quadratic faces must return None without panicking.
        assert!(dual(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]).is_none());
        assert!(dual(&[[0.0; 3]; 6]).is_none());
        assert!(dual(&[[0.0; 3]; 8]).is_none());
        assert!(dual(&[[0.0; 3]; 5]).is_none());
    }
}
