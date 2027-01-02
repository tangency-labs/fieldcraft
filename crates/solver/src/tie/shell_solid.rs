//! Shell-edge-to-solid-face ties: bonding a linear 3D shell edge (6 DOFs per node: translations
//! and rotations) to a 3D solid surface (3 translational DOFs per node) with bending-moment
//! transfer across the shell thickness.
//!
//! Each linear shell edge `(A, B)` of thickness `t`, eccentricity `e = -offset * t`, and unit
//! shell normal `n` sweeps a rectangular virtual strip `S_e` along its reference edge and across
//! `z ∈ [e - t/2, e + t/2]`. By Mindlin–Reissner fibre kinematics (K.-J. Bathe, *Finite Element
//! Procedures*, 2nd ed., 2014; R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and
//! Applications of Finite Element Analysis*, 4th ed., Wiley, 2002), a point on the strip at
//! `(s, z)` moves with
//!
//!   u_s(s, z) = u_0(s) + θ(s) × r(s, z),
//!
//! where `u_0(s) = (1 - s) u_A + s u_B`, `θ(s) = (1 - s) θ_A + s θ_B`, and `r = x_m - x_ref(s)` is
//! the lever arm from the shell reference edge `x_ref(s) = (1 - s) x_A + s x_B` to the paired point
//! `x_m` on the solid face (at zero gap, `r = z n`; across a standoff gap, shell offset, or bevelled
//! solid face, `x_m - x_ref(s)` varies with `(s, z)`).
//!
//! Overlaps `D` of `S_e` with the main solid faces within `position_tolerance` (default half the
//! main element's thickness) are integrated with [`fieldcraft_fem::mortar::integrate_faces`]
//! (M. A. Puso, T. A. Laursen, J. Solberg, *A segment-to-segment mortar contact method for
//! quadratic elements and large deformations*, CMAME 197:555–566, 2008). On the overlap, minimizing
//! the linear-mortar least-squares displacement mismatch
//!
//!   Π = ½ Σ ∫_D |u_0(s) + θ(s) × r - u_m|² dA
//!
//! with respect to `(u_A, θ_A)` for every shell edge node `A` (summing across all incident shell
//! edges and across multiple shell-edge ties naming `A`, avoiding near-duplicate constraints) gives
//! the consistent coupled equilibrium equations (G. H. K. Heirman, W. Desmet, *Interface reduction
//! of flexible bodies for efficient modeling of body flexibility in multibody dynamics*, Multibody
//! Syst. Dyn. 24(2):219–234, 2010):
//!
//! - Translation rows `F_A^u = Σ ∫_D N_a(s) [u_0(s) + θ(s) × r - u_m] dA = 0`:
//!   `Σ_B (m_AB u_B - p_AB × θ_B) - Σ_J m_AJ u_J = 0`, where `N_0(s) = 1 - s`, `N_1(s) = s`.
//! - Rotation rows shifted by `c_A × F_A^u` with `W_A = Σ ∫_D N_a dA` and
//!   `c_A = (Σ ∫_D N_a r dA) / W_A`:
//!   `F_A^θ = Σ ∫_D N_a(s) (r - c_A) × [u_0(s) + θ(s) × r - u_m] dA = 0`, i.e.
//!   `Σ_B (q_AB × u_B + R_AB θ_B) - Σ_J q_AJ × u_J = 0` with `q_AB = p_AB - m_AB c_A`,
//!   `R_AB = k_AB - (c_A · p_AB) I + p_AB c_Aᵀ`, and `q_AJ = p_AJ - m_AJ c_A`.
//!
//! Using the non-negative linear shape functions `N_a(s)` (instead of an uncoupled full-edge dual
//! basis `ψ_a(s)`) keeps `W_A > 0` and the shifted rotational inertia
//! `K_A = Σ ∫_D N_a (|r - c_A|² I - (r - c_A)(r - c_A)ᵀ) dA` symmetric positive semidefinite for
//! every overlap — including partial edge overlaps (even sub-intervals where `ψ_a` changes sign)
//! and bevelled solid faces. Keeping `r = x_m - x_ref(s)` (rather than `x_m - x_A`) avoids
//! contaminating `K_A` with along-edge span `(x_B - x_A)²`, so thin shells preserve their bending
//! subspace cleanly. Because `Σ N_b x_b = x_ref(s)` and `Σ N_J x_J = x_m` hold pointwise at every
//! quadrature point, the residual `u_0(s) + θ(s) × r - u_m` vanishes identically under all six
//! rigid-body motions on full overlaps, partial overlaps, bevelled faces, grazing slivers, offsets,
//! standoff gaps, and folded corners.
//!
//! Spectral decomposition of the through-thickness rotational inertia `K_thick`
//! ([`fieldcraft_model::linalg::symmetric_eigen`]) — accumulated per strip from the pure
//! through-thickness variance along the shell normal `n`, independent of along-edge gap variation
//! — determines the active bending/drilling subspace without a local frame or penalty numbers:
//! - **Rank 2** (flat, smoothly curved, or bevelled shell edge): the smallest eigenvector `n_null`
//!   is the shell drilling axis, which remains unconstrained; the two bending/twisting equations
//!   are formed by projecting `F_A^θ` onto `U = [v_0, v_1]` via `E = U (Uᵀ K_A U)⁻¹ Uᵀ` and
//!   pivoting on the two global rotational axes other than `argmax_i |n_null[i]|` (frame-invariant,
//!   pivot conditioning ≤ √2).
//! - **Rank 3** (folded corner where non-coplanar shells meet at `A`): all three rotational rows
//!   `K_A⁻¹ F_A^θ = 0` are emitted.
//! - **Rank < 2** (grazing/sliver overlap): no independent rotational rows are emitted (with a
//!   warning), while the translation rows `F_A^u = 0` retain the full `-p_AB × θ_B` lever terms so
//!   all six rigid-body motions stay exact.
//!
//! All rotational rows are emitted before the translational rows, coupling rotations even when
//! shell edge nodes are shared conformally with the solid face.

use std::collections::BTreeMap;

use fieldcraft_fem::DofKind;
use fieldcraft_fem::contact::{Aabb, Grid, bounds};
use fieldcraft_fem::frame::{Vec3, add, dot, norm, scale, sub, unit};
use fieldcraft_fem::mortar::{FACE_NODES, face_area_vector, integrate_faces};
use fieldcraft_model::linalg::symmetric_eigen;
use fieldcraft_model::{Model, Resolved, Tie};

use super::{GRID_CELLS_PER_FACE, NEGLIGIBLE};
use crate::constraints::{Row, Source};
use crate::contact::{FACING, faces};
use crate::system::{Mesh, Section, StructuralKernel};
use crate::{Error, Result};

/// Minimum covered area fraction `W_A / W_full_A` for a shell edge node to be tied.
/// Since `N_a(s) ≥ 0`, `W_A` is strictly positive on every non-empty overlap; requiring
/// `W_A / W_full_A > 10⁻³` leaves nodes with negligible overhang coverage free (for a single
/// linear edge covered over `[0, L_c]`, `W_1 / W_full_1 = (L_c / L)²`, so `10⁻³` corresponds to
/// `L_c / L ≈ 3.2%`).
const MIN_COVERAGE: f64 = 1e-3; // unit-factors: dimensionless fraction of the shell edge's full half-strip area

/// Relative eigenvalue threshold `λ_k / λ_0` for an active rotational direction of `K_A`.
/// Bounds the rotational projection's condition number to `λ_0 / λ_k ≤ 100` and leaves the
/// drilling axis free on smoothly faceted edges: for two equal-area facets meeting at kink angle
/// `α`, `λ_2 / λ_0 = sin²(α/2) = 10⁻²` corresponds to `α = 2 arcsin(0.1) ≈ 11.5°`.
const ROT_RANK_TOL: f64 = 1e-2;

/// Minimum through-thickness moment fraction `λ_k / (W_A · t² / 12)` required to couple bending
/// rotations. For a uniform sub-strip of height `h` within thickness `t`, the ratio equals
/// `(h / t)²`, so `10⁻³` rejects grazing slivers narrower than `h / t ≈ 3.2%`.
const MIN_THICK_MOMENT: f64 = 1e-3; // unit-factors: dimensionless fraction of the shell section's through-thickness moment of inertia

const TRANSLATIONS: [DofKind; 3] = [DofKind::Ux, DofKind::Uy, DofKind::Uz];
const ROTATIONS: [DofKind; 3] = [DofKind::Rx, DofKind::Ry, DofKind::Rz];

/// One virtual thickness strip built from a linear shell edge `(A, B)`.
struct EdgeStrip {
    slots: [usize; 2],
    xa: Vec3,
    xb: Vec3,
    corners: [Vec3; 4],
    normal: Vec3,
    shell_normal: Vec3,
    z_lo: f64,
    thickness: f64,
    half_area: f64,
    half_inertia: f64,
}

/// Coupled secondary-side mortar moments `∫ N_a N_b (1, r, |r|² I - r rᵀ) dA`.
#[derive(Default)]
struct SecMoments {
    m: f64,
    p: Vec3,
    k: [[f64; 3]; 3],
}

/// Mortar moments accumulated at one secondary shell-edge node across all incident edges and ties.
#[derive(Default)]
struct NodeAcc<'m> {
    ties: Vec<&'m str>,
    w_full: f64,
    i_ref: f64,
    w: f64,
    p: Vec3,
    j: [[f64; 3]; 3],
    /// Pure through-thickness rotational inertia `Σ_strip var_z(strip, A) (I - n nᵀ)`, free of
    /// along-edge gap variation so bevels cannot mask thin-shell bending axes.
    k_thick: [[f64; 3]; 3],
    /// Per coupled secondary shell-edge node slot (including the node itself).
    sec: BTreeMap<usize, SecMoments>,
    /// Per main solid node slot: `(m_AJ, p_AJ)`.
    main: BTreeMap<usize, (f64, Vec3)>,
}

/// Spectral decomposition of the 3 × 3 through-thickness inertia `K_thick`, sorted `λ_0 ≥ λ_1 ≥ λ_2`.
struct InertiaSpectrum {
    #[cfg(test)]
    values: [f64; 3],
    /// Unit eigenvectors corresponding to `values`.
    vectors: [Vec3; 3],
    /// Number of active rotational directions (0, 2, or 3).
    rank: usize,
}

/// Symmetric 3 × 3 dyadic inertia contribution `|r|² I - r rᵀ`.
fn inertia_tensor(r: Vec3) -> [[f64; 3]; 3] {
    let r2 = dot(r, r);
    [[r2 - r[0] * r[0], -r[0] * r[1], -r[0] * r[2]], [-r[1] * r[0], r2 - r[1] * r[1], -r[1] * r[2]], [-r[2] * r[0], -r[2] * r[1], r2 - r[2] * r[2]]]
}

/// Symmetric 3 × 3 matrix-vector product `a * v`.
fn mat3_vec(a: &[[f64; 3]; 3], v: Vec3) -> Vec3 {
    [dot(a[0], v), dot(a[1], v), dot(a[2], v)]
}

/// Invert a symmetric positive-definite 3 × 3 matrix via its eigendecomposition, returning `None`
/// if it is numerically singular or indefinite.
fn invert_spd3(a: &[[f64; 3]; 3]) -> std::result::Result<Option<[[f64; 3]; 3]>, &'static str> {
    let trace = a[0][0] + a[1][1] + a[2][2];
    if !trace.is_finite() {
        return Err("non-finite rotational inertia tensor");
    }
    if !(trace > 0.0) {
        return Ok(None);
    }
    let scaled = a.map(|row| row.map(|v| v / trace));
    let (raw, cols) = symmetric_eigen(&scaled).ok_or("rotational inertia eigensolve did not converge")?;
    let max_ev = raw[0].max(raw[1]).max(raw[2]);
    let min_ev = raw[0].min(raw[1]).min(raw[2]);
    if !(max_ev > 0.0 && min_ev > NEGLIGIBLE * max_ev) {
        return Ok(None);
    }
    let mut inv = [[0.0; 3]; 3];
    for k in 0..3 {
        let vk = [cols[0][k], cols[1][k], cols[2][k]];
        let inv_l = 1.0 / (raw[k] * trace);
        for row in 0..3 {
            for col in 0..3 {
                inv[row][col] += vk[row] * vk[col] * inv_l;
            }
        }
    }
    Ok(Some(inv))
}

/// Invert `K_A` restricted to the 2D orthonormal bending subspace `U = [u0, u1]`, returning the
/// 3 × 3 symmetric projector `E = U (Uᵀ K_A U)⁻¹ Uᵀ`, or `None` if `Uᵀ K_A U` is singular.
fn invert_subspace2(k_a: &[[f64; 3]; 3], u0: Vec3, u1: Vec3) -> Option<[[f64; 3]; 3]> {
    let ku0 = mat3_vec(k_a, u0);
    let ku1 = mat3_vec(k_a, u1);
    let m00 = dot(u0, ku0);
    let m01 = 0.5 * (dot(u0, ku1) + dot(u1, ku0));
    let m11 = dot(u1, ku1);
    let det = m00 * m11 - m01 * m01;
    if !(m00 > 0.0 && m11 > 0.0 && det > NEGLIGIBLE * m00 * m11 && det.is_finite()) {
        return None;
    }
    let inv_det = 1.0 / det;
    let inv00 = m11 * inv_det;
    let inv01 = -m01 * inv_det;
    let inv11 = m00 * inv_det;
    let mut inv = [[0.0; 3]; 3];
    for row in 0..3 {
        for col in 0..3 {
            inv[row][col] = inv00 * u0[row] * u0[col] + inv01 * (u0[row] * u1[col] + u1[row] * u0[col]) + inv11 * u1[row] * u1[col];
        }
    }
    Some(inv)
}

/// Spectral decomposition and active rotational rank of the through-thickness inertia `K_thick`.
///
/// Returns `Ok(None)` when `K_thick` has non-positive trace or is indefinite beyond round-off, and
/// `Err` when Jacobi iteration fails to converge.
fn decompose_inertia(k_a: &[[f64; 3]; 3], i_scale: f64) -> std::result::Result<Option<InertiaSpectrum>, &'static str> {
    let trace = k_a[0][0] + k_a[1][1] + k_a[2][2];
    if !trace.is_finite() {
        return Err("non-finite rotational inertia tensor");
    }
    if !(trace > 0.0) {
        return Ok(None);
    }
    let scaled = k_a.map(|row| row.map(|v| v / trace));
    let (raw, cols) = symmetric_eigen(&scaled).ok_or("rotational inertia eigensolve did not converge")?;
    let mut order = [0usize, 1, 2];
    order.sort_by(|a, b| raw[*b].total_cmp(&raw[*a]));
    let values = order.map(|i| raw[i] * trace);
    let vectors = order.map(|i| [cols[0][i], cols[1][i], cols[2][i]]);
    if !(values[0] > 0.0) || values[2] < -ROT_RANK_TOL * values[0] {
        return Ok(None);
    }
    let floor = (ROT_RANK_TOL * values[0]).max(MIN_THICK_MOMENT * i_scale);
    let rank = values.iter().filter(|&&l| l > floor).count();
    Ok(Some(InertiaSpectrum {
        #[cfg(test)]
        values,
        vectors,
        rank,
    }))
}

/// Build a [`Row`] from a map of `(dof, coeff)` terms, dropping negligible round-off entries and
/// ensuring the intended pivot stays non-zero (falling back to the largest entry if a shared
/// conformal node cancelled its own diagonal entry). Returns `None` if the row is identically zero.
fn finalize_row<'m>(terms: BTreeMap<usize, f64>, intended_pivot: usize, name: &'m str) -> Option<Row<'m>> {
    let scale = terms.values().fold(0.0_f64, |m, v| m.max(v.abs()));
    if !(scale > 0.0 && scale.is_finite()) {
        return None;
    }
    let kept: Vec<(usize, f64)> = terms.into_iter().filter(|(_, v)| v.abs() > NEGLIGIBLE * scale).collect();
    if kept.is_empty() {
        return None;
    }
    let pivot = if kept.iter().any(|(d, _)| *d == intended_pivot) {
        intended_pivot
    } else if let Some(&first) = kept.first() {
        kept.iter().fold(first, |best, &t| if t.1.abs() > best.1.abs() { t } else { best }).0
    } else {
        return None;
    };
    Some(Row { terms: kept, pivot, value: 0.0, coupling: name, source: Source::Tie })
}

/// Form `Σ_m weight[m] * forms[m]` as a single sparse DOF map.
fn combine_forms(forms: &[BTreeMap<usize, f64>; 3], weight: Vec3) -> BTreeMap<usize, f64> {
    let mut terms = BTreeMap::new();
    for m in 0..3 {
        let wm = weight[m];
        if wm == 0.0 {
            continue;
        }
        for (&dof, &coeff) in &forms[m] {
            *terms.entry(dof).or_insert(0.0) += wm * coeff;
        }
    }
    terms
}

/// Accumulate the rotational and translational constraint rows for one covered shell edge node
/// `slot` into `rot_rows` and `trans_rows`.
fn emit_node_rows<'m>(
    slot: usize,
    name: &'m str,
    acc: &NodeAcc<'m>,
    mesh: &Mesh,
    rot_rows: &mut Vec<Row<'m>>,
    trans_rows: &mut Vec<Row<'m>>,
    unrotated: &mut BTreeMap<&'m str, Vec<u32>>,
) -> Result<()> {
    let node_label = mesh.labels.get(slot).copied().ok_or_else(|| Error::Internal(format!("shell tie node label index {slot}")))?;
    let inv_w = 1.0 / acc.w;
    let c = scale(acc.p, inv_w);
    let c_inertia = inertia_tensor(c);
    let mut k_a = [[0.0; 3]; 3];
    for r in 0..3 {
        for col in 0..3 {
            k_a[r][col] = acc.j[r][col] - acc.w * c_inertia[r][col];
        }
    }
    let i_scale = if acc.w_full > 0.0 { acc.w * (acc.i_ref / acc.w_full) } else { 0.0 };
    let spectrum = decompose_inertia(&acc.k_thick, i_scale).map_err(|why| Error::Invalid(format!("tie `{name}`: node {node_label}: {why}")))?;

    let u_dofs = [mesh.dof(slot, TRANSLATIONS[0])?, mesh.dof(slot, TRANSLATIONS[1])?, mesh.dof(slot, TRANSLATIONS[2])?];
    let r_dofs = [mesh.dof(slot, ROTATIONS[0])?, mesh.dof(slot, ROTATIONS[1])?, mesh.dof(slot, ROTATIONS[2])?];

    // Pre-resolve coupled secondary shell nodes and their shifted moments for d_A = r - c_A:
    //   q_AB = p_AB - m_AB c_A,
    //   R_AB = k_AB - (c_A · p_AB) I + p_AB c_Aᵀ.
    let mut sec_terms: Vec<([usize; 3], [usize; 3], f64, Vec3, Vec3, [[f64; 3]; 3])> = Vec::with_capacity(acc.sec.len());
    for (&sb, sm) in &acc.sec {
        let ub = [mesh.dof(sb, TRANSLATIONS[0])?, mesh.dof(sb, TRANSLATIONS[1])?, mesh.dof(sb, TRANSLATIONS[2])?];
        let rb = [mesh.dof(sb, ROTATIONS[0])?, mesh.dof(sb, ROTATIONS[1])?, mesh.dof(sb, ROTATIONS[2])?];
        let q_ab = sub(sm.p, scale(c, sm.m));
        let c_dot_p = dot(c, sm.p);
        let mut r_ab = sm.k;
        for row in 0..3 {
            for col in 0..3 {
                r_ab[row][col] += sm.p[row] * c[col];
            }
            r_ab[row][row] -= c_dot_p;
        }
        sec_terms.push((ub, rb, sm.m, sm.p, q_ab, r_ab));
    }

    // Pre-resolve main solid nodes' translational DOFs and shifted levers q_AJ = p_AJ - m_AJ c_A.
    let mut main_terms: Vec<([usize; 3], f64, Vec3)> = Vec::with_capacity(acc.main.len());
    for (&mn, &(m_aj, p_aj)) in &acc.main {
        let dofs = [mesh.dof(mn, TRANSLATIONS[0])?, mesh.dof(mn, TRANSLATIONS[1])?, mesh.dof(mn, TRANSLATIONS[2])?];
        let q_aj = sub(p_aj, scale(c, m_aj));
        main_terms.push((dofs, m_aj, q_aj));
    }

    // 1. Rotational rows: F_A^θ = Σ_B (q_AB × u_B + R_AB θ_B) - Σ_J (q_AJ × u_J) = 0,
    //    projected onto the active bending/drilling subspace determined from K_thick and inverted
    //    through K_A on that subspace.
    let mut emitted_rot = false;
    if let Some(spec) = spectrum
        && spec.rank >= 2
    {
        let active = spec.rank.min(3);
        let projected_inv = if active == 3 {
            invert_spd3(&k_a).map_err(|why| Error::Invalid(format!("tie `{name}`: node {node_label}: {why}")))?
        } else {
            invert_subspace2(&k_a, spec.vectors[0], spec.vectors[1])
        };
        if let Some(inv_k) = projected_inv {
            let mut f_rot: [BTreeMap<usize, f64>; 3] = [BTreeMap::new(), BTreeMap::new(), BTreeMap::new()];
            for &(ub, rb, _, _, q_ab, r_ab) in &sec_terms {
                for row in 0..3 {
                    for col in 0..3 {
                        *f_rot[row].entry(rb[col]).or_insert(0.0) += r_ab[row][col];
                    }
                    let (a, b) = ((row + 1) % 3, (row + 2) % 3);
                    // +(q_AB × u_B)_row = +q_AB[a] u_B[b] - q_AB[b] u_B[a].
                    *f_rot[row].entry(ub[b]).or_insert(0.0) += q_ab[a];
                    *f_rot[row].entry(ub[a]).or_insert(0.0) -= q_ab[b];
                }
            }
            for &(uj, _, q_aj) in &main_terms {
                for row in 0..3 {
                    let (a, b) = ((row + 1) % 3, (row + 2) % 3);
                    // -(q_AJ × u_J)_row = -q_AJ[a] u_J[b] + q_AJ[b] u_J[a].
                    *f_rot[row].entry(uj[b]).or_insert(0.0) -= q_aj[a];
                    *f_rot[row].entry(uj[a]).or_insert(0.0) += q_aj[b];
                }
            }
            if active == 3 {
                for row_idx in 0..3 {
                    let terms = combine_forms(&f_rot, inv_k[row_idx]);
                    if let Some(row) = finalize_row(terms, r_dofs[row_idx], name) {
                        rot_rows.push(row);
                    }
                }
            } else {
                // Rank 2: null vector is v_2 (shell drilling axis). Pivot on the two global
                // rotational axes other than q = argmax_i |n_null[i]|, leaving θ_{A,q} (and
                // therefore the drilling component θ_A · n_null) unconstrained.
                let n_null = spec.vectors[2];
                let mut q = 0usize;
                if n_null[1].abs() > n_null[q].abs() {
                    q = 1;
                }
                if n_null[2].abs() > n_null[q].abs() {
                    q = 2;
                }
                let inv_nq = 1.0 / n_null[q];
                for p in 0..3 {
                    if p == q {
                        continue;
                    }
                    let ratio = n_null[p] * inv_nq;
                    let weight = [0, 1, 2].map(|m| inv_k[p][m] - ratio * inv_k[q][m]);
                    let terms = combine_forms(&f_rot, weight);
                    if let Some(row) = finalize_row(terms, r_dofs[p], name) {
                        rot_rows.push(row);
                    }
                }
            }
            emitted_rot = true;
        }
    }
    if !emitted_rot {
        unrotated.entry(name).or_default().push(node_label);
    }

    // 2. Translational rows: Σ_B (m_AB u_B - p_AB × θ_B) - Σ_J m_AJ u_J = 0 (divided by W_A).
    //    The lever term -p_AB × θ_B is always retained — even on grazing/sliver overlaps where
    //    no independent rotational rows are emitted — so all six rigid-body motions stay exact.
    for k in 0..3 {
        let pivot = u_dofs[k];
        let (a, b) = ((k + 1) % 3, (k + 2) % 3);
        let mut terms: BTreeMap<usize, f64> = BTreeMap::new();
        for &(ub, rb, m_ab, p_ab, _, _) in &sec_terms {
            *terms.entry(ub[k]).or_insert(0.0) += m_ab * inv_w;
            // -(p_AB × θ_B)_k = -p_AB[a] θ_B[b] + p_AB[b] θ_B[a].
            *terms.entry(rb[b]).or_insert(0.0) -= p_ab[a] * inv_w;
            *terms.entry(rb[a]).or_insert(0.0) += p_ab[b] * inv_w;
        }
        for &(uj, m_aj, _) in &main_terms {
            *terms.entry(uj[k]).or_insert(0.0) -= m_aj * inv_w;
        }
        if let Some(row) = finalize_row(terms, pivot, name) {
            trans_rows.push(row);
        }
    }
    Ok(())
}

/// Build the virtual strips of all shell edges in `set` for tie `owner`.
fn build_strips(model: &Model, resolved: &Resolved, mesh: &Mesh, owner: &str, set: &str) -> Result<Vec<EdgeStrip>> {
    let edges = &resolved.sets.get(set).ok_or_else(|| Error::Internal(format!("{owner}: unresolved secondary set `{set}`")))?.edges;
    let mut strips = Vec::with_capacity(edges.len());
    for edge in edges {
        let at = |what: String| Error::Invalid(format!("{owner}: element {} edge {}: {what}", edge.element, edge.edge));
        let labels = model.edge_nodes(*edge).ok_or_else(|| at("no such edge".into()))?;
        let [la, lb] = labels.as_slice() else {
            return Err(Error::NotSupported(format!(
                "{owner}: element {} edge {} has {} nodes (shell-edge ties support linear 2-node shell edges so far)",
                edge.element,
                edge.edge,
                labels.len()
            )));
        };
        let st_idx = mesh.structural_index(edge.element).ok_or_else(|| at("the element is not an analysed shell element".into()))?;
        let st = mesh.structural.get(st_idx).ok_or_else(|| Error::Internal("structural element index".into()))?;
        let Section::Shell(section) = st.section else {
            return Err(at("the element is not a shell element".into()));
        };
        let StructuralKernel::Shell(shell) = st.kernel()? else {
            return Err(at("the element is not a shell element".into()));
        };
        let slot_a = mesh.node(*la).ok_or_else(|| at(format!("node {la} is not analysed")))?;
        let slot_b = mesh.node(*lb).ok_or_else(|| at(format!("node {lb} is not analysed")))?;
        let xa = mesh.xyz.get(slot_a).copied().ok_or_else(|| Error::Internal("node coordinate index".into()))?;
        let xb = mesh.xyz.get(slot_b).copied().ok_or_else(|| Error::Internal("node coordinate index".into()))?;
        if !(norm(sub(xb, xa)) > 0.0) {
            return Err(at("the shell edge has zero length".into()));
        }
        let n = shell.axes()[2];
        let (t, e) = (section.thickness, section.eccentricity);
        let z_lo = e - 0.5 * t;
        let z_hi = e + 0.5 * t;
        let corners = [add(xa, scale(n, z_lo)), add(xb, scale(n, z_lo)), add(xb, scale(n, z_hi)), add(xa, scale(n, z_hi))];
        let area_vec = face_area_vector(&corners).ok_or_else(|| at("the shell thickness strip is degenerate".into()))?;
        let area = norm(area_vec);
        let normal = unit(area_vec).ok_or_else(|| at("the shell thickness strip has zero area".into()))?;
        strips.push(EdgeStrip {
            slots: [slot_a, slot_b],
            xa,
            xb,
            corners,
            normal,
            shell_normal: n,
            z_lo,
            thickness: t,
            half_area: 0.5 * area,
            half_inertia: 0.5 * area * t * t / 12.0,
        });
    }
    Ok(strips)
}

/// Displacement and rotational constraint rows for all shell-edge-to-solid-face ties in a 3D
/// linear implicit structural analysis.
pub(crate) fn rows<'m>(
    model: &'m Model,
    resolved: &Resolved,
    mesh: &Mesh,
    shell_ties: &[(&'m str, &'m Tie)],
    solid_secondary: &BTreeMap<usize, &'m str>,
    warnings: &mut Vec<String>,
) -> Result<Vec<Row<'m>>> {
    let label = |slot: usize| mesh.labels.get(slot).copied().ok_or_else(|| Error::Internal(format!("shell tie node label index {slot}")));
    let mut held: BTreeMap<usize, NodeAcc<'m>> = BTreeMap::new();

    for &(name, tie) in shell_ties {
        let owner = format!("tie `{name}`");
        let main = faces(model, resolved, mesh, &owner, &tie.main, true)?;
        let strips = build_strips(model, resolved, mesh, &owner, &tie.secondary)?;

        let main_x: Vec<Vec<Vec3>> = main
            .iter()
            .map(|f| {
                f.nodes
                    .iter()
                    .map(|&n| mesh.xyz.get(n).copied().ok_or_else(|| Error::Internal(format!("main face node coordinate index {n}"))))
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let main_normals: Vec<Option<Vec3>> = main_x.iter().map(|x| face_area_vector(x).and_then(unit)).collect();
        let reach = |thickness: f64| tie.position_tolerance.unwrap_or(0.5 * thickness);
        let boxes: Vec<Aabb> = main.iter().zip(&main_x).map(|(f, x)| bounds(x, reach(f.thickness))).collect();
        let grid = Grid::new(&boxes, GRID_CELLS_PER_FACE * boxes.len() + 64);
        let mut candidates = Vec::new();

        for strip in &strips {
            for &slot in &strip.slots {
                if let Some(&solid_tie) = solid_secondary.get(&slot) {
                    return Err(Error::Invalid(format!(
                        "tie `{name}` conflicts with tie `{solid_tie}`: node {} is a secondary node of both a shell-edge tie and a solid-face tie; keep one tie on that node",
                        label(slot)?
                    )));
                }
                let acc = held.entry(slot).or_default();
                if acc.ties.last() != Some(&name) {
                    acc.ties.push(name);
                }
                acc.w_full += strip.half_area;
                acc.i_ref += strip.half_inertia;
            }

            let mut strip_w = [0.0; 2];
            let mut strip_z1 = [0.0; 2];
            let mut strip_z2 = [0.0; 2];
            grid.candidates_in(&bounds(&strip.corners, 0.0), &mut candidates);
            for &c in &candidates {
                let (Some(m), Some(xm), Some(main_n)) =
                    (main.get(c as usize), main_x.get(c as usize), main_normals.get(c as usize).copied().flatten())
                else {
                    continue;
                };
                if dot(strip.normal, main_n).abs() <= FACING {
                    continue;
                }
                let nm = m.nodes.len().min(FACE_NODES);
                let (mut area, mut gap) = (0.0, 0.0);
                let mut loc_w = [0.0; 2];
                let mut loc_z1 = [0.0; 2];
                let mut loc_z2 = [0.0; 2];
                let mut loc_p = [[0.0; 3]; 2];
                let mut loc_j = [[[0.0; 3]; 3]; 2];
                let mut loc_m_sec = [[0.0; 2]; 2];
                let mut loc_p_sec = [[[0.0; 3]; 2]; 2];
                let mut loc_k_sec = [[[[0.0; 3]; 3]; 2]; 2];
                let mut loc_m = [[0.0; FACE_NODES]; 2];
                let mut loc_q = [[[0.0; 3]; FACE_NODES]; 2];

                integrate_faces(&strip.corners, xm, |p| {
                    let w_pt = p.weight;
                    area += w_pt;
                    gap += w_pt * p.gap().abs();
                    // Parameter s ∈ [0, 1] runs from strip.slots[0] (A) to strip.slots[1] (B);
                    // parameter v ∈ [0, 1] runs across the shell thickness from z_lo to z_hi.
                    let s = p.secondary[1] + p.secondary[2];
                    let v = p.secondary[2] + p.secondary[3];
                    let z = strip.z_lo + v * strip.thickness;
                    let n_lin = [1.0 - s, s];
                    let x_ref = add(scale(strip.xa, 1.0 - s), scale(strip.xb, s));
                    let r = sub(p.xm, x_ref);
                    let inertia = inertia_tensor(r);
                    for a in 0..2 {
                        let wa = w_pt * n_lin[a];
                        loc_w[a] += wa;
                        loc_z1[a] += wa * z;
                        loc_z2[a] += wa * z * z;
                        for k in 0..3 {
                            loc_p[a][k] += wa * r[k];
                            for l in 0..3 {
                                loc_j[a][k][l] += wa * inertia[k][l];
                            }
                        }
                        for b in 0..2 {
                            let wab = wa * n_lin[b];
                            loc_m_sec[a][b] += wab;
                            for k in 0..3 {
                                loc_p_sec[a][b][k] += wab * r[k];
                                for l in 0..3 {
                                    loc_k_sec[a][b][k][l] += wab * inertia[k][l];
                                }
                            }
                        }
                        for j in 0..nm {
                            let waj = wa * p.main[j];
                            loc_m[a][j] += waj;
                            for k in 0..3 {
                                loc_q[a][j][k] += waj * r[k];
                            }
                        }
                    }
                });

                if !(area > 0.0) || gap / area > reach(m.thickness) {
                    continue;
                }
                for (a, &slot) in strip.slots.iter().enumerate() {
                    strip_w[a] += loc_w[a];
                    strip_z1[a] += loc_z1[a];
                    strip_z2[a] += loc_z2[a];
                    let acc = held.entry(slot).or_default();
                    acc.w += loc_w[a];
                    for k in 0..3 {
                        acc.p[k] += loc_p[a][k];
                        for l in 0..3 {
                            acc.j[k][l] += loc_j[a][k][l];
                        }
                    }
                    for (b, &slot_b) in strip.slots.iter().enumerate() {
                        let entry = acc.sec.entry(slot_b).or_default();
                        entry.m += loc_m_sec[a][b];
                        for k in 0..3 {
                            entry.p[k] += loc_p_sec[a][b][k];
                            for l in 0..3 {
                                entry.k[k][l] += loc_k_sec[a][b][k][l];
                            }
                        }
                    }
                    for (j, &mn) in m.nodes.iter().take(nm).enumerate() {
                        let entry = acc.main.entry(mn).or_insert((0.0, [0.0; 3]));
                        entry.0 += loc_m[a][j];
                        for k in 0..3 {
                            entry.1[k] += loc_q[a][j][k];
                        }
                    }
                }
            }
            let n_s = strip.shell_normal;
            let proj = [
                [1.0 - n_s[0] * n_s[0], -n_s[0] * n_s[1], -n_s[0] * n_s[2]],
                [-n_s[1] * n_s[0], 1.0 - n_s[1] * n_s[1], -n_s[1] * n_s[2]],
                [-n_s[2] * n_s[0], -n_s[2] * n_s[1], 1.0 - n_s[2] * n_s[2]],
            ];
            for (a, &slot) in strip.slots.iter().enumerate() {
                if strip_w[a] > 0.0 {
                    let var_z = (strip_z2[a] - strip_z1[a] * strip_z1[a] / strip_w[a]).max(0.0);
                    let acc = held.entry(slot).or_default();
                    for row in 0..3 {
                        for col in 0..3 {
                            acc.k_thick[row][col] += var_z * proj[row][col];
                        }
                    }
                }
            }
        }
    }

    let mut rot_rows = Vec::new();
    let mut trans_rows = Vec::new();
    let mut free: BTreeMap<&str, Vec<u32>> = BTreeMap::new();
    let mut unrotated: BTreeMap<&str, Vec<u32>> = BTreeMap::new();
    let mut shared: BTreeMap<Vec<&str>, Vec<u32>> = BTreeMap::new();

    for (&slot, acc) in &held {
        let Some(&name) = acc.ties.first() else { continue };
        let node_label = label(slot)?;
        if !(acc.w > MIN_COVERAGE * acc.w_full && acc.w.is_finite()) {
            free.entry(name).or_default().push(node_label);
            continue;
        }
        if acc.ties.len() > 1 {
            shared.entry(acc.ties.clone()).or_default().push(node_label);
        }
        emit_node_rows(slot, name, acc, mesh, &mut rot_rows, &mut trans_rows, &mut unrotated)?;
    }

    for (name, list) in &free {
        let Some(&first) = list.first() else { continue };
        warnings.push(format!(
            "tie `{name}`: {} secondary shell-edge node(s) have no main face within the position tolerance and stay free (node {first} first)",
            list.len()
        ));
    }
    for (name, list) in &unrotated {
        let Some(&first) = list.first() else { continue };
        warnings.push(format!(
            "tie `{name}`: {} secondary shell-edge node(s) have insufficient through-thickness overlap to constrain bending rotations independently; their translations are tied with the centroid lever arm (node {first} first)",
            list.len()
        ));
    }
    for (ties, list) in &shared {
        let Some(&first) = list.first() else { continue };
        let names: Vec<String> = ties.iter().map(|t| format!("`{t}`")).collect();
        warnings.push(format!(
            "ties {}: {} shell-edge node(s) are secondary nodes of each, and follow their main surfaces together (node {first} first)",
            names.join(", "),
            list.len()
        ));
    }
    rot_rows.extend(trans_rows);
    Ok(rot_rows)
}

#[cfg(test)]
mod tests {
    use fieldcraft_fem::frame::cross;
    use fieldcraft_model::{Elastic, ElementFace, ElementKind, Formulation, Material, Section as ModelSection, SectionKind, Set};

    use super::*;

    /// Exact 1D linear mortar Gram matrix and partition of unity over a virtual strip integrated
    /// by `integrate_faces`: ∫ N_a N_b dA = L t [[1/3, 1/6], [1/6, 1/3]] and Σ N_a = 1 pointwise.
    #[test]
    fn strip_linear_basis_gram_and_partition_of_unity() {
        let (l, t, e) = (2.5, 0.4, -0.1);
        let strip = [[0.0, 0.0, e - 0.5 * t], [0.0, l, e - 0.5 * t], [0.0, l, e + 0.5 * t], [0.0, 0.0, e + 0.5 * t]];
        let main = [[0.0, 0.0, e - 0.5 * t], [0.0, 0.0, e + 0.5 * t], [0.0, l, e + 0.5 * t], [0.0, l, e - 0.5 * t]];
        let mut gram = [[0.0; 2]; 2];
        let mut max_pou = 0.0_f64;
        integrate_faces(&strip, &main, |p| {
            let s = p.secondary[1] + p.secondary[2];
            let n_lin = [1.0 - s, s];
            max_pou = max_pou.max((n_lin[0] + n_lin[1] - 1.0).abs());
            for a in 0..2 {
                for b in 0..2 {
                    gram[a][b] += p.weight * n_lin[a] * n_lin[b];
                }
            }
        })
        .unwrap();
        assert!(max_pou < 1e-14, "partition of unity error {max_pou:.3e}");
        let area = l * t;
        assert!((gram[0][0] - area / 3.0).abs() < 1e-13);
        assert!((gram[1][1] - area / 3.0).abs() < 1e-13);
        assert!((gram[0][1] - area / 6.0).abs() < 1e-13);
        assert!((gram[1][0] - area / 6.0).abs() < 1e-13);
    }

    /// Inertia decomposition classifies rank 2 (flat edge), rank 3 (90° folded corner), and
    /// rank 0 (grazing sliver) accurately without frame dependence.
    #[test]
    fn inertia_spectrum_classifies_flat_folded_and_grazing() {
        // Flat shell with normal n = (1, 2, 2)/3: K = (I - n nᵀ) * (W t² / 12).
        let n = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
        let scale = 0.5;
        let mut j_flat = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                j_flat[r][c] = scale * ((if r == c { 1.0 } else { 0.0 }) - n[r] * n[c]);
            }
        }
        let spec = decompose_inertia(&j_flat, scale).unwrap().unwrap();
        assert_eq!(spec.rank, 2);
        assert!((spec.values[0] - scale).abs() < 1e-13);
        assert!((spec.values[1] - scale).abs() < 1e-13);
        assert!(spec.values[2].abs() < 1e-13);
        assert!((dot(spec.vectors[2], n).abs() - 1.0).abs() < 1e-13);

        // 90° folded corner: sum of two orthogonal normals e_y and e_z -> diag(2, 1, 1) * scale.
        let j_fold = [[2.0 * scale, 0.0, 0.0], [0.0, scale, 0.0], [0.0, 0.0, scale]];
        let spec = decompose_inertia(&j_fold, scale).unwrap().unwrap();
        assert_eq!(spec.rank, 3);

        // Grazing sliver: thickness moment 1e-5 of full section -> rank 0.
        let tiny = 1e-5 * scale;
        let j_grazing = [[tiny, 0.0, 0.0], [0.0, tiny, 0.0], [0.0, 0.0, 0.0]];
        let spec = decompose_inertia(&j_grazing, scale).unwrap().unwrap();
        assert_eq!(spec.rank, 0);
    }

    /// Build a single `hex8` solid facing a single `quad4` shell along edge `(0, s, 0)`,
    /// `s ∈ [0, 1]`, and assert every emitted constraint row vanishes to round-off under all six
    /// unit rigid-body modes.
    fn assert_single_edge_rigid_modes(
        y_range: [f64; 2],
        z_range: [f64; 2],
        bevel_slope: f64,
        position_tolerance: Option<f64>,
        expect_grazing_warning: bool,
    ) {
        let mut model = Model::default();
        let [y0, y1] = y_range;
        let [z0, z1] = z_range;
        let solid_pts = [
            [-1.0, y0, z0],
            [bevel_slope * y0, y0, z0],
            [bevel_slope * y1, y1, z0],
            [-1.0, y1, z0],
            [-1.0, y0, z1],
            [bevel_slope * y0, y0, z1],
            [bevel_slope * y1, y1, z1],
            [-1.0, y1, z1],
        ];
        for (i, p) in solid_pts.into_iter().enumerate() {
            model.set_node(i as u32 + 1, p).unwrap();
        }
        model.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();

        let shell_pts = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        for (i, p) in shell_pts.into_iter().enumerate() {
            model.set_node(i as u32 + 9, p).unwrap();
        }
        model.set_element(2, ElementKind::Quad4, vec![9, 10, 11, 12]).unwrap();

        // Right-side face of hex8 is nodes [2, 3, 7, 6] (local 1, 2, 6, 5).
        let main_face = (1..=ElementKind::Hex8.faces().len() as u8)
            .map(|face| ElementFace { element: 1, face })
            .find(|fc| model.face_nodes(*fc).unwrap().iter().all(|&n| [2, 3, 6, 7].contains(&n)))
            .unwrap();
        // Shell edge along x = 0 connects nodes 12 and 9 (local 3, 0).
        let shell_edge = (1..=ElementKind::Quad4.edges().len() as u8)
            .map(|edge| fieldcraft_model::ElementEdge { element: 2, edge })
            .find(|ed| model.edge_nodes(*ed).unwrap().iter().all(|&n| [9, 12].contains(&n)))
            .unwrap();

        model.add_set("solid", Set { elements: vec![1], ..Set::default() }).unwrap();
        model.add_set("shell", Set { elements: vec![2], ..Set::default() }).unwrap();
        model.add_set("main_f", Set { faces: vec![main_face], ..Set::default() }).unwrap();
        model.add_set("sec_e", Set { edges: vec![shell_edge], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1e5, poisson: 0.0 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid_sec",
                ModelSection {
                    set: "solid".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model
            .add_section(
                "shell_sec",
                ModelSection {
                    set: "shell".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Shell { thickness: 1.0, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_tie("t", Tie { main: "main_f".into(), secondary: "sec_e".into(), position_tolerance }).unwrap();
        model.add_step(fieldcraft_model::Step::new("Static", fieldcraft_model::Procedure::Static {}), None).unwrap();

        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, 1000).unwrap();
        let mut warnings = Vec::new();
        let shell_ties = [("t", model.tie("t").unwrap())];
        let emitted = rows(&model, &resolved, &mesh, &shell_ties, &BTreeMap::new(), &mut warnings).unwrap();
        assert!(!emitted.is_empty());
        let has_grazing = warnings.iter().any(|w| w.contains("insufficient through-thickness overlap"));
        assert_eq!(has_grazing, expect_grazing_warning, "warnings: {warnings:?}");

        let modes = [
            ([1.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
            ([0.0, 1.0, 0.0], [0.0, 0.0, 0.0]),
            ([0.0, 0.0, 1.0], [0.0, 0.0, 0.0]),
            ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            ([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        ];
        for (mode_idx, (u0, omega)) in modes.into_iter().enumerate() {
            let mut u = vec![0.0; mesh.layout.dofs()];
            for slot in 0..mesh.labels.len() {
                let x = mesh.xyz[slot];
                let disp = add(u0, cross(omega, x));
                for k in 0..3 {
                    u[mesh.dof(slot, TRANSLATIONS[k]).unwrap()] = disp[k];
                }
                if mesh.layout.kinds(slot).includes(fieldcraft_fem::DofSet::ROTATIONS) {
                    for k in 0..3 {
                        u[mesh.dof(slot, ROTATIONS[k]).unwrap()] = omega[k];
                    }
                }
            }
            for (row_idx, row) in emitted.iter().enumerate() {
                let mut res = 0.0;
                let mut gross = 0.0;
                for &(dof, coeff) in &row.terms {
                    res += coeff * u[dof];
                    gross += (coeff * u[dof]).abs();
                }
                let scale = gross.max(1.0);
                assert!(
                    res.abs() <= 1e-13 * scale,
                    "mode {mode_idx} row {row_idx} residual {res:.3e} (scale {scale:.3e}) on y={y_range:?} z={z_range:?} slope={bevel_slope}"
                );
            }
        }
    }

    #[test]
    fn rigid_body_modes_are_exact_for_partial_bevel_and_grazing() {
        // Partial edge overlaps: s ∈ [0, 3/4], [0, 2/3], and [0, 1/2].
        assert_single_edge_rigid_modes([0.0, 0.75], [-0.5, 0.5], 0.0, None, false);
        assert_single_edge_rigid_modes([0.0, 2.0 / 3.0], [-0.5, 0.5], 0.0, None, false);
        assert_single_edge_rigid_modes([0.0, 0.5], [-0.5, 0.5], 0.0, None, false);

        // Bevelled main faces: 1:20 (x_m = s/20) and steep 45° (x_m = s).
        assert_single_edge_rigid_modes([0.0, 1.0], [-0.5, 0.5], 0.05, Some(0.1), false);
        assert_single_edge_rigid_modes([0.0, 1.0], [-0.5, 0.5], 1.0, Some(1.5), false);

        // Grazing sliver: z ∈ [0.49, 0.50] (1% of thickness) over full edge length.
        assert_single_edge_rigid_modes([0.0, 1.0], [0.49, 0.50], 0.0, None, true);
    }

    /// Combined thin shell (`t = 0.001`, normal Z) + bevelled main face (`x_m = 0.05 s`,
    /// `tolerance = 0.1`): along-edge gap variance (~1.4e-4) exceeds the through-thickness
    /// moment (~8.3e-8) by >1600×, yet the bending/twisting subspace `{Rx, Ry}` must stay
    /// constrained (drilling `Rz` stays free) and all six rigid-body modes must remain exact.
    #[test]
    fn thin_shell_on_bevel_preserves_bending_subspace_and_rigid_modes() {
        let t = 0.001;
        let bevel_slope = 0.05;
        let mut model = Model::default();
        let solid_pts = [
            [-1.0, 0.0, -0.5 * t],
            [0.0, 0.0, -0.5 * t],
            [bevel_slope, 1.0, -0.5 * t],
            [-1.0, 1.0, -0.5 * t],
            [-1.0, 0.0, 0.5 * t],
            [0.0, 0.0, 0.5 * t],
            [bevel_slope, 1.0, 0.5 * t],
            [-1.0, 1.0, 0.5 * t],
        ];
        for (i, p) in solid_pts.into_iter().enumerate() {
            model.set_node(i as u32 + 1, p).unwrap();
        }
        model.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();

        let shell_pts = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        for (i, p) in shell_pts.into_iter().enumerate() {
            model.set_node(i as u32 + 9, p).unwrap();
        }
        model.set_element(2, ElementKind::Quad4, vec![9, 10, 11, 12]).unwrap();

        let main_face = (1..=ElementKind::Hex8.faces().len() as u8)
            .map(|face| ElementFace { element: 1, face })
            .find(|fc| model.face_nodes(*fc).unwrap().iter().all(|&n| [2, 3, 6, 7].contains(&n)))
            .unwrap();
        let shell_edge = (1..=ElementKind::Quad4.edges().len() as u8)
            .map(|edge| fieldcraft_model::ElementEdge { element: 2, edge })
            .find(|ed| model.edge_nodes(*ed).unwrap().iter().all(|&n| [9, 12].contains(&n)))
            .unwrap();

        model.add_set("solid", Set { elements: vec![1], ..Set::default() }).unwrap();
        model.add_set("shell", Set { elements: vec![2], ..Set::default() }).unwrap();
        model.add_set("main_f", Set { faces: vec![main_face], ..Set::default() }).unwrap();
        model.add_set("sec_e", Set { edges: vec![shell_edge], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1e5, poisson: 0.0 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid_sec",
                ModelSection {
                    set: "solid".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model
            .add_section(
                "shell_sec",
                ModelSection {
                    set: "shell".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Shell { thickness: t, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_tie("t", Tie { main: "main_f".into(), secondary: "sec_e".into(), position_tolerance: Some(0.1) }).unwrap();
        model.add_step(fieldcraft_model::Step::new("Static", fieldcraft_model::Procedure::Static {}), None).unwrap();

        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, 1000).unwrap();
        let mut warnings = Vec::new();
        let shell_ties = [("t", model.tie("t").unwrap())];
        let emitted = rows(&model, &resolved, &mesh, &shell_ties, &BTreeMap::new(), &mut warnings).unwrap();
        assert!(warnings.is_empty(), "unexpected warnings: {warnings:?}");

        // Four rotational rows (Rx and Ry for each of the two edge nodes) and six translation rows.
        assert_eq!(emitted.len(), 10);
        let rot_rows = &emitted[..4];

        // Probe uniform shell θ_x = 1 with all translations and main DOFs zero: bending/twisting
        // around X must be constrained (max rotational residual = 1.0, matching a flat face).
        let mut u_rx = vec![0.0; mesh.layout.dofs()];
        for label in [9u32, 12u32] {
            let slot = mesh.node(label).unwrap();
            u_rx[mesh.dof(slot, DofKind::Rx).unwrap()] = 1.0;
        }
        let max_rx_res = rot_rows.iter().map(|r| r.terms.iter().map(|&(d, c)| c * u_rx[d]).sum::<f64>().abs()).fold(0.0_f64, f64::max);
        assert!((max_rx_res - 1.0).abs() < 1e-12, "expected max Rx rotational residual 1.0, got {max_rx_res}");

        // Probe uniform shell θ_y = 1: bending around Y must also be constrained (residual = 1.0).
        let mut u_ry = vec![0.0; mesh.layout.dofs()];
        for label in [9u32, 12u32] {
            let slot = mesh.node(label).unwrap();
            u_ry[mesh.dof(slot, DofKind::Ry).unwrap()] = 1.0;
        }
        let max_ry_res = rot_rows.iter().map(|r| r.terms.iter().map(|&(d, c)| c * u_ry[d]).sum::<f64>().abs()).fold(0.0_f64, f64::max);
        assert!((max_ry_res - 1.0).abs() < 1e-12, "expected max Ry rotational residual 1.0, got {max_ry_res}");

        // All six rigid-body modes still vanish to round-off on every emitted row.
        let modes = [
            ([1.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
            ([0.0, 1.0, 0.0], [0.0, 0.0, 0.0]),
            ([0.0, 0.0, 1.0], [0.0, 0.0, 0.0]),
            ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            ([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        ];
        for (mode_idx, (u0, omega)) in modes.into_iter().enumerate() {
            let mut u = vec![0.0; mesh.layout.dofs()];
            for slot in 0..mesh.labels.len() {
                let x = mesh.xyz[slot];
                let disp = add(u0, cross(omega, x));
                for k in 0..3 {
                    u[mesh.dof(slot, TRANSLATIONS[k]).unwrap()] = disp[k];
                }
                if mesh.layout.kinds(slot).includes(fieldcraft_fem::DofSet::ROTATIONS) {
                    for k in 0..3 {
                        u[mesh.dof(slot, ROTATIONS[k]).unwrap()] = omega[k];
                    }
                }
            }
            for (row_idx, row) in emitted.iter().enumerate() {
                let res: f64 = row.terms.iter().map(|&(d, c)| c * u[d]).sum();
                let gross: f64 = row.terms.iter().map(|&(d, c)| (c * u[d]).abs()).sum();
                let scale = gross.max(1.0);
                assert!(res.abs() <= 1e-12 * scale, "mode {mode_idx} row {row_idx} residual {res:.3e} (scale {scale:.3e})");
            }
        }
    }
}
