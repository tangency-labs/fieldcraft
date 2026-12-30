//! Mechanical connectors: rigid links, kinematic joints and 6-DOF bushings between points.
//!
//! A [`Connector`] joins `first` (a vertex set or reference point, or node set when grounded) to
//! `second` (a second end, or ground when `None`) in a right-handed local frame `E = [e1, e2, e3]`.
//! Each [`ConnectorKind`] constrains zero to six relative degrees of freedom `[u1, u2, u3, r1, r2,
//! r3]` along those local axes, and any unconstrained degrees of freedom may carry linear
//! `stiffness` and viscous `damping`. For non-coincident two-point joints, the joint pivot sits
//! at `second` with `first` carrying the rigid offset `r = x_second − x_first`: `u_b − u_a − θ_a × r = 0`
//! for locked local translations and `θ_b − θ_a = 0` for locked rotations in `[e1, e2, e3]`
//! (rigid-body offset kinematics and local-triad joint constraints as treated in A. A. Shabana,
//! *Computational Dynamics*, 3rd ed., Wiley, and M. Géradin & A. Cardona, *Flexible Multibody
//! Dynamics*, Wiley; cited at book level).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::bcs::Target;
use crate::{Error, Model, Result, context, finite, insert_new, nonnegative, positive, remove_existing, replace_existing};

/// Relative error bound of a unit vector's components: normalising divides three components by a
/// norm of three squares (about four roundings, each at most `f64::EPSILON`). A component or a
/// frame entry within it of zero (or of the identity) is zero by rounding.
pub const UNIT_ROUNDING: f64 = 4.0 * f64::EPSILON;

/// Whether a component of a unit local axis is zero by rounding ([`UNIT_ROUNDING`]). The one
/// predicate for "this axis has no component along that global axis", in the check, the solver
/// and the decks.
pub fn axis_zero(component: f64) -> bool {
    component.abs() <= UNIT_ROUNDING
}

/// Smallest sine of the angle between `axis` and `axis2` for a secondary axis to fix `e2`: the
/// perpendicular part `v − (v·e1)e1` loses digits to cancellation (relative error
/// `f64::EPSILON / sine`), so below `sqrt(EPSILON)` fewer than half of the digits remain.
fn parallel_sine() -> f64 {
    f64::EPSILON.sqrt()
}

/// Relative separation of two endpoints below which they are one point: two routes to the same
/// location (transforms, unit conversion) differ by a few roundings of the magnitudes that made
/// the coordinates, and each endpoint carries about four, so the bound is eight of them.
const COINCIDENT_ROUNDING: f64 = 8.0 * f64::EPSILON;

/// Whether two endpoints coincide within [`COINCIDENT_ROUNDING`] of `scale`, the model's largest
/// coordinate magnitude ([`Model::coordinate_scale`]): a coordinate that is zero by rounding
/// (5.55e-17 for 0) is the same point in a model that spans metres, in any length unit.
pub fn endpoints_coincide(a: [f64; 3], b: [f64; 3], scale: f64) -> bool {
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() <= COINCIDENT_ROUNDING * scale
}

/// Degree-of-freedom labels for error messages (1–3 local translations, 4–6 local rotations).
const DOF_NAMES: [&str; 6] = ["u1", "u2", "u3", "ur1", "ur2", "ur3"];

/// Kinematic type of a mechanical connector in its local frame `[e1, e2, e3]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConnectorKind {
    /// All six relative DOFs constrained.
    Rigid,
    /// Rotation about `e1` free; three translations and the remaining two rotations constrained.
    #[serde(alias = "revolute")]
    Hinge,
    /// Translation along `e1` free; the other two translations and all three rotations constrained.
    #[serde(alias = "prismatic")]
    Slider,
    /// Translation along `e1` and rotation about `e1` free; the other four DOFs constrained.
    Cylindrical,
    /// All three rotations free; the three translations constrained.
    #[serde(alias = "ball")]
    Spherical,
    /// In-plane translations (`e2`, `e3`) and rotation about the plane normal (`e1`) free.
    Planar,
    /// All six relative DOFs unconstrained kinematically, carrying 6-DOF stiffness and damping.
    Bushing,
}

impl ConnectorKind {
    /// Mask of kinematically locked local DOFs `[u1, u2, u3, ur1, ur2, ur3]`.
    pub const fn locked_dofs(self) -> [bool; 6] {
        match self {
            ConnectorKind::Rigid => [true, true, true, true, true, true],
            ConnectorKind::Hinge => [true, true, true, false, true, true],
            ConnectorKind::Slider => [false, true, true, true, true, true],
            ConnectorKind::Cylindrical => [false, true, true, false, true, true],
            ConnectorKind::Spherical => [true, true, true, false, false, false],
            ConnectorKind::Planar => [true, false, false, false, true, true],
            ConnectorKind::Bushing => [false, false, false, false, false, false],
        }
    }

    /// Mask of kinematically free local DOFs `[u1, u2, u3, ur1, ur2, ur3]`.
    pub const fn free_dofs(self) -> [bool; 6] {
        let locked = self.locked_dofs();
        [!locked[0], !locked[1], !locked[2], !locked[3], !locked[4], !locked[5]]
    }

    /// Whether the joint kinematics require rotational DOFs on its endpoints (`Rigid`, `Hinge`,
    /// `Slider`, `Cylindrical`, `Planar`).
    pub const fn locks_rotation(self) -> bool {
        let l = self.locked_dofs();
        l[3] || l[4] || l[5]
    }

    /// Human-readable lowercase name of the connector kind.
    pub const fn label(self) -> &'static str {
        match self {
            ConnectorKind::Rigid => "rigid",
            ConnectorKind::Hinge => "hinge",
            ConnectorKind::Slider => "slider",
            ConnectorKind::Cylindrical => "cylindrical",
            ConnectorKind::Spherical => "spherical",
            ConnectorKind::Planar => "planar",
            ConnectorKind::Bushing => "bushing",
        }
    }
}

/// Travel stop on one unconstrained local degree of freedom of a [`Connector`].
///
/// Inside `[min, max]` the stop transmits zero force and zero stiffness; outside the bound it
/// engages with constant slope `stiffness`: `k * (q - max)` above `max`, and `k * (q - min)`
/// below `min`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConnectorStop {
    /// Local DOF component index (`1..=3` translations, `4..=6` rotations).
    pub component: usize,
    /// Optional lower travel bound (`m` for `1..=3`, `rad` for `4..=6`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min: Option<f64>,
    /// Optional upper travel bound (`m` for `1..=3`, `rad` for `4..=6`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max: Option<f64>,
    /// Penalty/contact stiffness engaged once relative travel crosses `min` or `max`
    /// (`N/m` for `1..=3`, `N·m/rad` for `4..=6`).
    pub stiffness: f64,
}

/// A mechanical connector between `first` and `second` (or ground when `second` is `None`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Connector {
    pub kind: ConnectorKind,
    pub first: Target,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub second: Option<Target>,
    /// Local primary axis `e1` (joint axis, or plane normal for `Planar`). Global X when omitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// Optional local secondary axis `e2` in the 1–2 plane (requires `axis`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis2: Option<[f64; 3]>,
    /// Optional local stiffness `[k1, k2, k3, kr1, kr2, kr3]` (N/m for 1–3, N·m/rad for 4–6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stiffness: Option<[f64; 6]>,
    /// Optional symmetric positive-semidefinite 6 × 6 local stiffness matrix (N/m for 1–3 × 1–3,
    /// N/rad for translational–rotational coupling, N·m/rad for 4–6 × 4–6); mutually exclusive
    /// with diagonal `stiffness`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stiffness_matrix: Option<[[f64; 6]; 6]>,
    /// Optional local damping `[c1, c2, c3, cr1, cr2, cr3]` (N·s/m for 1–3, N·m·s/rad for 4–6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping: Option<[f64; 6]>,
    /// Optional travel stops on unconstrained local DOFs (active only in nonlinear static steps).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stops: Vec<ConnectorStop>,
}

/// Relative tolerance for symmetry of a user-supplied 6 × 6 stiffness matrix: matches the `1e-12`
/// unit-system consistency tolerance (`units::display`) so decimal/imperial conversion round-off
/// passes while genuinely asymmetric entries are rejected.
const SYMMETRY_TOLERANCE: f64 = 1e-12; // unit-factors: relative symmetry tolerance

/// Relative eigenvalue tolerance for positive semidefiniteness of a diagonally scaled `n × n`
/// (`n <= 6`) matrix: by Weyl's inequality (Golub & Van Loan, *Matrix Computations*, 4th ed.,
/// 2013), a symmetry perturbation bounded by [`SYMMETRY_TOLERANCE`] shifts eigenvalues by at most
/// `||ΔA||_F <= sqrt(30) * 1e-12 ≈ 5.5e-12`, plus `O(n · ε_mach)` Jacobi rounding; `1e-11` sits
/// cleanly above that floor while rejecting indefinite matrices.
const PSD_EIGENVALUE_TOLERANCE: f64 = 1e-11;

/// Per-pair skip threshold for cyclic Jacobi rotations, derived from [`f64::EPSILON`] (matching
/// [`UNIT_ROUNDING`]): a rotation is skipped once `|a_pq| <= tol * (|a_pp| + |a_qq|)`, adapting
/// the cyclic Jacobi stopping test in Golub & Van Loan (*Matrix Computations*, 4th ed., 2013,
/// §8.5.2) to each pair so rounding noise cannot cause endless sweeps.
const JACOBI_SKIP_TOLERANCE: f64 = 4.0 * f64::EPSILON;

/// Smallest eigenvalue of a symmetric `n × n` leading block (`1 <= n <= 6`) by cyclic Jacobi
/// rotations (Golub & Van Loan, *Matrix Computations*, 4th ed., 2013, §8.5.2).
///
/// Returns an error if any entry becomes non-finite or if off-diagonal entries remain after the
/// bounded sweep cap.
fn min_symmetric_eigenvalue(a: &mut [[f64; 6]; 6], n: usize) -> Result<f64> {
    // Cyclic Jacobi converges quadratically for n <= 6 in ~5–10 sweeps; 50 is a generous safety cap.
    const MAX_SWEEPS: usize = 50;
    let mut converged = false;
    for _ in 0..MAX_SWEEPS {
        let mut off = 0.0f64;
        for (p, row) in a.iter().take(n).enumerate() {
            for &v in row.iter().take(n).skip(p + 1) {
                if !v.is_finite() {
                    return Err(Error::Invalid("connector stiffness matrix eigenvalue computation produced a non-finite off-diagonal entry".into()));
                }
                off = off.max(v.abs());
            }
        }
        if off == 0.0 {
            converged = true;
            break;
        }
        let mut changed = false;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p][p];
                let aqq = a[q][q];
                if !app.is_finite() || !aqq.is_finite() {
                    return Err(Error::Invalid("connector stiffness matrix eigenvalue computation produced a non-finite diagonal entry".into()));
                }
                let thresh = JACOBI_SKIP_TOLERANCE * (app.abs() + aqq.abs());
                if apq.abs() <= thresh {
                    continue;
                }
                changed = true;
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 { 1.0 / (tau + libm::hypot(tau, 1.0)) } else { -1.0 / (-tau + libm::hypot(tau, 1.0)) };
                let c = 1.0 / libm::hypot(t, 1.0);
                let s = t * c;
                let rho = s / (1.0 + c);
                let mut new_p = a[p];
                let mut new_q = a[q];
                new_p[p] = app - t * apq;
                new_q[q] = aqq + t * apq;
                new_p[q] = 0.0;
                new_q[p] = 0.0;
                for (r, row) in a.iter_mut().take(n).enumerate() {
                    if r == p || r == q {
                        continue;
                    }
                    let arp = row[p];
                    let arq = row[q];
                    let np = arp - s * (arq + rho * arp);
                    let nq = arq + s * (arp - rho * arq);
                    if !np.is_finite() || !nq.is_finite() {
                        return Err(Error::Invalid("connector stiffness matrix eigenvalue computation produced a non-finite entry".into()));
                    }
                    row[p] = np;
                    row[q] = nq;
                    new_p[r] = np;
                    new_q[r] = nq;
                }
                a[p] = new_p;
                a[q] = new_q;
            }
        }
        if !changed {
            converged = true;
            break;
        }
    }
    if !converged {
        let mut rem = 0.0f64;
        for (p, row) in a.iter().take(n).enumerate() {
            for &v in row.iter().take(n).skip(p + 1) {
                if !v.is_finite() {
                    return Err(Error::Invalid("connector stiffness matrix eigenvalue computation produced a non-finite off-diagonal entry".into()));
                }
                rem = rem.max(v.abs());
            }
        }
        return Err(Error::Invalid(format!(
            "connector stiffness matrix eigenvalue check did not converge in {MAX_SWEEPS} Jacobi sweeps (largest remaining off-diagonal entry {rem:.6e})"
        )));
    }
    let mut min_ev = a[0][0];
    for row in a.iter().take(n).skip(1).enumerate() {
        let idx = row.0 + 1;
        if !row.1[idx].is_finite() {
            return Err(Error::Invalid("connector stiffness matrix eigenvalue computation produced a non-finite eigenvalue".into()));
        }
        if row.1[idx] < min_ev {
            min_ev = row.1[idx];
        }
    }
    if !min_ev.is_finite() {
        return Err(Error::Invalid("connector stiffness matrix eigenvalue computation produced a non-finite eigenvalue".into()));
    }
    Ok(min_ev)
}

/// Whether `m` has any non-zero off-diagonal coupling entry.
pub fn has_off_diagonal(m: &[[f64; 6]; 6]) -> bool {
    for (i, row) in m.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            if i != j && v != 0.0 {
                return true;
            }
        }
    }
    false
}

/// Symmetrize `m` by averaging `(m[i][j] + m[j][i]) / 2` after symmetry validation.
pub fn symmetrize_matrix(m: [[f64; 6]; 6]) -> [[f64; 6]; 6] {
    std::array::from_fn(|i| std::array::from_fn(|j| if i == j { m[i][i] } else { 0.5 * m[i][j] + 0.5 * m[j][i] }))
}

/// Whether the symmetric matrix `m` restricted to `indices` (each in `0..6`) is strictly
/// positive definite.
pub fn is_positive_definite_on(m: &[[f64; 6]; 6], indices: &[usize]) -> bool {
    let n = indices.len();
    if n == 0 {
        return true;
    }
    for &i in indices {
        if i >= 6 || m[i][i] <= 0.0 {
            return false;
        }
    }
    let mut norm = [[0.0f64; 6]; 6];
    for (a, &ia) in indices.iter().enumerate() {
        for (b, &ib) in indices.iter().enumerate() {
            let entry = if a == b { 1.0 } else { ((0.5 * m[ia][ib] + 0.5 * m[ib][ia]) / m[ia][ia].sqrt()) / m[ib][ib].sqrt() };
            if !entry.is_finite() {
                return false;
            }
            norm[a][b] = entry;
        }
    }
    min_symmetric_eigenvalue(&mut norm, n).is_ok_and(|min_ev| min_ev > PSD_EIGENVALUE_TOLERANCE)
}

/// Validate a 6 × 6 connector stiffness matrix: finite, symmetric, zero on locked DOFs,
/// non-negative diagonal with at least one positive entry, and positive semidefinite.
fn validate_stiffness_matrix(m: &[[f64; 6]; 6], locked: [bool; 6], label: &str) -> Result<()> {
    for (i, row) in m.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            if !v.is_finite() {
                return Err(Error::Invalid(format!("connector stiffness matrix entry ({}, {}) must be finite, got {v}", i + 1, j + 1)));
            }
        }
    }
    for (i, row) in m.iter().enumerate() {
        for (j, &a) in row.iter().enumerate().skip(i + 1) {
            let b = m[j][i];
            let scale = a.abs().max(b.abs());
            if (a - b).abs() > SYMMETRY_TOLERANCE * scale {
                return Err(Error::Invalid(format!("connector stiffness matrix is not symmetric at ({}, {}): {a} != {b}", i + 1, j + 1)));
            }
        }
    }
    for (i, &is_locked) in locked.iter().enumerate() {
        if is_locked {
            for (j, &v) in m[i].iter().enumerate() {
                if v != 0.0 {
                    return Err(Error::Invalid(format!(
                        "a {label} connector locks local {}, so stiffness matrix entry ({}, {}) must be zero, got {v}",
                        DOF_NAMES[i],
                        i + 1,
                        j + 1
                    )));
                }
            }
        }
    }
    let mut active = [0usize; 6];
    let mut n_active = 0usize;
    for (i, row) in m.iter().enumerate() {
        let d = row[i];
        if d < 0.0 {
            return Err(Error::Invalid(format!("connector stiffness matrix diagonal ({}, {}) must be non-negative, got {d}", i + 1, i + 1)));
        }
        if d == 0.0 {
            for (j, &v) in row.iter().enumerate() {
                if v != 0.0 {
                    return Err(Error::Invalid(format!(
                        "connector stiffness matrix is not positive semidefinite: zero diagonal ({}, {}) with entry {v} at ({}, {})",
                        i + 1,
                        i + 1,
                        i + 1,
                        j + 1
                    )));
                }
            }
        } else {
            active[n_active] = i;
            n_active += 1;
        }
    }
    if n_active == 0 {
        return Err(Error::Invalid("connector stiffness matrix needs at least one positive diagonal entry".into()));
    }
    let mut norm = [[0.0f64; 6]; 6];
    let mut raw = [[0.0f64; 6]; 6];
    for (a, &ia) in active.iter().take(n_active).enumerate() {
        for (b, &ib) in active.iter().take(n_active).enumerate() {
            let sym = if a == b { m[ia][ia] } else { 0.5 * m[ia][ib] + 0.5 * m[ib][ia] };
            let entry = if a == b { 1.0 } else { (sym / m[ia][ia].sqrt()) / m[ib][ib].sqrt() };
            if !entry.is_finite() {
                return Err(Error::Invalid(format!(
                    "connector stiffness matrix normalized entry ({}, {}) is not finite (extreme diagonal scaling)",
                    ia + 1,
                    ib + 1
                )));
            }
            raw[a][b] = sym;
            norm[a][b] = entry;
        }
    }
    let min_norm = min_symmetric_eigenvalue(&mut norm, n_active)?;
    if !(min_norm >= -PSD_EIGENVALUE_TOLERANCE) {
        return match min_symmetric_eigenvalue(&mut raw, n_active) {
            Ok(min_raw) if min_raw.is_finite() => {
                Err(Error::Invalid(format!("connector stiffness matrix is not positive semidefinite (smallest eigenvalue {min_raw:.6e})")))
            }
            _ => Err(Error::Invalid(format!(
                "connector stiffness matrix is not positive semidefinite (smallest normalized eigenvalue {min_norm:.6e})"
            ))),
        };
    }
    Ok(())
}

/// Normalize a finite non-zero 3-vector, preserving exact unit vectors bit-for-bit.
fn unit_vector(what: &str, v: [f64; 3]) -> Result<[f64; 3]> {
    for c in v {
        finite(what, c)?;
    }
    let scale = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if !scale.is_finite() || scale == 0.0 {
        return Err(Error::Invalid(format!("the {what} must not be zero")));
    }
    let s = v.map(|c| c / scale);
    // Scaled by its largest component the norm lies in [1, √3], so no absolute floor is needed.
    let snorm = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
    if scale <= 1.0 + UNIT_ROUNDING && (scale * snorm - 1.0).abs() <= UNIT_ROUNDING {
        return Ok(v);
    }
    Ok(s.map(|c| c / snorm))
}

/// Construct a right-handed orthonormal frame `[e1, e2, e3]` from optional local axes.
pub fn orthonormal_frame(axis: Option<[f64; 3]>, axis2: Option<[f64; 3]>) -> Result<[[f64; 3]; 3]> {
    let Some(a1) = axis else {
        if axis2.is_some() {
            return Err(Error::Invalid("a secondary axis requires a primary axis".into()));
        }
        return Ok([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    };
    let e1 = unit_vector("primary axis", a1)?;
    let e1_sq = e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2];
    let project_perp = |v: [f64; 3]| {
        let s = (e1[0] * v[0] + e1[1] * v[1] + e1[2] * v[2]) / e1_sq;
        [v[0] - s * e1[0], v[1] - s * e1[1], v[2] - s * e1[2]]
    };
    let e2 = match axis2 {
        Some(a2) => {
            let u2 = unit_vector("secondary axis", a2)?;
            let perp = project_perp(u2);
            let plen = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();
            if !plen.is_finite() || plen <= parallel_sine() {
                return Err(Error::Invalid("the secondary axis is parallel to the primary axis".into()));
            }
            if (plen - 1.0).abs() <= UNIT_ROUNDING { perp } else { perp.map(|c| c / plen) }
        }
        None => {
            // Canonical completion choosing the global coordinate axis least aligned with e1.
            let seed = if e1[0].abs() <= e1[1].abs() && e1[0].abs() <= e1[2].abs() {
                [1.0, 0.0, 0.0]
            } else if e1[1].abs() <= e1[2].abs() {
                [0.0, 1.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            let perp = project_perp(seed);
            let plen = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();
            perp.map(|c| c / plen)
        }
    };
    let e3_raw = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
    let l3 = (e3_raw[0] * e3_raw[0] + e3_raw[1] * e3_raw[1] + e3_raw[2] * e3_raw[2]).sqrt();
    let e3 = if (l3 - 1.0).abs() <= UNIT_ROUNDING { e3_raw } else { e3_raw.map(|c| c / l3) };
    Ok([e1, e2, e3])
}

impl Connector {
    /// Build a rigid connector between two targets.
    pub fn rigid(first: Target, second: Option<Target>) -> Self {
        Self {
            kind: ConnectorKind::Rigid,
            first,
            second,
            axis: None,
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        }
    }

    /// Build a bushing connector with 6-DOF stiffness and optional damping.
    pub fn bushing(first: Target, second: Option<Target>, stiffness: [f64; 6], damping: Option<[f64; 6]>) -> Self {
        Self {
            kind: ConnectorKind::Bushing,
            first,
            second,
            axis: None,
            axis2: None,
            stiffness: Some(stiffness),
            stiffness_matrix: None,
            damping,
            stops: Vec::new(),
        }
    }

    /// The targets it connects (`first`, and `second` when present).
    pub fn targets(&self) -> impl Iterator<Item = &Target> {
        std::iter::once(&self.first).chain(self.second.as_ref())
    }

    /// Local orthonormal frame `[e1, e2, e3]`.
    pub fn frame(&self) -> Result<[[f64; 3]; 3]> {
        orthonormal_frame(self.axis, self.axis2)
    }

    /// Validate all geometry-independent invariants of the connector definition.
    pub fn validate(&self) -> Result<()> {
        if self.second.as_ref() == Some(&self.first) {
            return Err(Error::Invalid("a connector cannot connect a target to itself".into()));
        }
        let _ = self.frame()?;
        let locked = self.kind.locked_dofs();
        let check_values = |what: &str, values: [f64; 6]| -> Result<()> {
            let mut any_pos = false;
            for (i, v) in values.into_iter().enumerate() {
                nonnegative(what, v)?;
                if v > 0.0 {
                    if locked[i] {
                        return Err(Error::Invalid(format!(
                            "a {} connector locks local {}, so its {what} on component {} must be zero",
                            self.kind.label(),
                            DOF_NAMES[i],
                            i + 1
                        )));
                    }
                    any_pos = true;
                }
            }
            if !any_pos {
                return Err(Error::Invalid(format!("connector {what} needs at least one positive value")));
            }
            Ok(())
        };
        if self.stiffness.is_some() && self.stiffness_matrix.is_some() {
            return Err(Error::Invalid("specify either `stiffness` or `stiffness_matrix`, not both".into()));
        }
        if let Some(k) = self.stiffness {
            check_values("stiffness", k)?;
        }
        if let Some(m) = &self.stiffness_matrix {
            validate_stiffness_matrix(m, locked, self.kind.label())?;
        }
        if let Some(c) = self.damping {
            check_values("damping", c)?;
        }
        let mut stop_seen = [false; 6];
        for stop in &self.stops {
            if !(1..=6).contains(&stop.component) {
                return Err(Error::Invalid(format!("connector stop component must be in 1..=6, got {}", stop.component)));
            }
            let idx = stop.component - 1;
            if locked[idx] {
                return Err(Error::Invalid(format!(
                    "a {} connector locks local {}, so it cannot carry a stop on component {}",
                    self.kind.label(),
                    DOF_NAMES[idx],
                    stop.component
                )));
            }
            if stop_seen[idx] {
                return Err(Error::Invalid(format!("duplicate stop on connector component {} ({})", stop.component, DOF_NAMES[idx])));
            }
            stop_seen[idx] = true;
            if stop.min.is_none() && stop.max.is_none() {
                return Err(Error::Invalid(format!("connector stop on component {} needs at least one bound (`min` or `max`)", stop.component)));
            }
            if let Some(lo) = stop.min {
                finite("stop lower bound", lo)?;
            }
            if let Some(hi) = stop.max {
                finite("stop upper bound", hi)?;
            }
            if let (Some(lo), Some(hi)) = (stop.min, stop.max)
                && lo > hi
            {
                return Err(Error::Invalid(format!("connector stop lower bound {lo} exceeds upper bound {hi} on component {}", stop.component)));
            }
            if let Some(lo) = stop.min
                && lo > 0.0
            {
                return Err(Error::Invalid(format!("connector stop lower bound {lo} must be <= 0 on component {}", stop.component)));
            }
            if let Some(hi) = stop.max
                && hi < 0.0
            {
                return Err(Error::Invalid(format!("connector stop upper bound {hi} must be >= 0 on component {}", stop.component)));
            }
            positive("stop stiffness", stop.stiffness)?;
        }
        if self.kind == ConnectorKind::Bushing
            && self.stiffness.is_none()
            && self.stiffness_matrix.is_none()
            && self.damping.is_none()
            && self.stops.is_empty()
        {
            return Err(Error::Invalid("a bushing needs stiffness, stiffness_matrix, damping, stops or a combination".into()));
        }
        Ok(())
    }

    /// Whether stiffness, stiffness matrix, damping or stops involve a rotational component
    /// (indices 3..6 / components 4..=6).
    pub fn has_rotational_behavior(&self) -> bool {
        self.stiffness.is_some_and(|k| k[3..].iter().any(|&v| v > 0.0))
            || self.stiffness_matrix.is_some_and(|m| (3..6).any(|i| m[i][i] > 0.0))
            || self.damping.is_some_and(|c| c[3..].iter().any(|&v| v > 0.0))
            || self.stops.iter().any(|s| s.component >= 4)
    }

    /// Whether the connector involves rotational DOFs on its endpoints.
    pub fn needs_rotations(&self) -> bool {
        self.kind.locks_rotation() || self.has_rotational_behavior()
    }
}

/// A connector resolved to concrete node labels and an orthonormal local frame.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedConnector {
    pub name: String,
    pub kind: ConnectorKind,
    pub first: u32,
    pub second: Option<u32>,
    /// Right-handed orthonormal basis `[e1, e2, e3]` in global axes.
    pub frame: [[f64; 3]; 3],
    pub stiffness: [f64; 6],
    pub stiffness_matrix: Option<[[f64; 6]; 6]>,
    pub damping: [f64; 6],
    pub stops: Vec<ConnectorStop>,
}

impl ResolvedConnector {
    /// Diagonal stiffness vector (from `stiffness`, or the diagonal of `stiffness_matrix`).
    pub fn effective_stiffness(&self) -> [f64; 6] {
        match self.stiffness_matrix {
            Some(m) => std::array::from_fn(|i| m[i][i]),
            None => self.stiffness,
        }
    }

    /// Whether the resolved connector involves rotational DOFs on its endpoints.
    pub fn needs_rotations(&self) -> bool {
        self.kind.locks_rotation()
            || self.stiffness[3..].iter().any(|&v| v > 0.0)
            || self.stiffness_matrix.is_some_and(|m| (3..6).any(|i| m[i][i] > 0.0))
            || self.damping[3..].iter().any(|&v| v > 0.0)
            || self.stops.iter().any(|s| s.component >= 4)
    }
}

impl Model {
    /// Mechanical connectors, by name.
    pub fn connectors(&self) -> &BTreeMap<String, Connector> {
        &self.connectors
    }

    pub fn connector(&self, name: &str) -> Option<&Connector> {
        self.connectors.get(name)
    }

    fn check_connector(&self, name: &str, c: &Connector) -> Result<()> {
        c.validate().map_err(|e| context("connector", name, e))?;
        for t in c.targets() {
            t.check_exists(self).map_err(|e| context("connector", name, e))?;
        }
        Ok(())
    }

    pub fn add_connector(&mut self, name: &str, connector: Connector) -> Result<()> {
        self.check_connector(name, &connector)?;
        insert_new(&mut self.connectors, "connector", name, connector)
    }

    pub fn replace_connector(&mut self, name: &str, connector: Connector) -> Result<()> {
        self.check_connector(name, &connector)?;
        replace_existing(&mut self.connectors, "connector", name, connector)
    }

    pub fn remove_connector(&mut self, name: &str) -> Result<()> {
        remove_existing(&mut self.connectors, "connector", name).map(|_| ())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Set;

    #[test]
    fn orthonormal_frame_and_aliases_round_trip() {
        let mut m = Model::default();
        m.add_set("a", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("b", Set { nodes: vec![2], ..Set::default() }).unwrap();

        let rev: Connector = serde_json::from_value(serde_json::json!({
            "kind": "revolute",
            "first": {"set": "a"},
            "second": {"set": "b"},
            "axis": [0.0, 0.0, 2.0],
            "stiffness": [0.0, 0.0, 0.0, 120.0, 0.0, 0.0]
        }))
        .unwrap();
        assert_eq!(rev.kind, ConnectorKind::Hinge);
        let f = rev.frame().unwrap();
        assert!((f[0][2] - 1.0).abs() < 1e-12);
        // Orthonormality & right-handedness: e1 · e2 == 0 and (e1 × e2) == e3.
        let dot12: f64 = (0..3).map(|k| f[0][k] * f[1][k]).sum();
        assert!(dot12.abs() < 1e-12);
        let cross = [f[0][1] * f[1][2] - f[0][2] * f[1][1], f[0][2] * f[1][0] - f[0][0] * f[1][2], f[0][0] * f[1][1] - f[0][1] * f[1][0]];
        for k in 0..3 {
            assert!((cross[k] - f[2][k]).abs() < 1e-12);
        }
        m.add_connector("hinge1", rev).unwrap();

        let pris: Connector = serde_json::from_value(serde_json::json!({"kind": "prismatic", "first": {"set": "a"}})).unwrap();
        assert_eq!(pris.kind, ConnectorKind::Slider);
        let ball: Connector = serde_json::from_value(serde_json::json!({"kind": "ball", "first": {"set": "a"}})).unwrap();
        assert_eq!(ball.kind, ConnectorKind::Spherical);

        let bush = Connector {
            kind: ConnectorKind::Bushing,
            first: Target::Set("a".into()),
            second: Some(Target::Set("b".into())),
            axis: Some([1.0, 1.0, 0.0]),
            axis2: Some([0.0, 1.0, 0.0]),
            stiffness: Some([1e5, 2e5, 3e5, 1e3, 2e3, 3e3]),
            stiffness_matrix: None,
            damping: Some([10.0, 20.0, 30.0, 1.0, 2.0, 3.0]),
            stops: Vec::new(),
        };
        let bf = bush.frame().unwrap();
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        assert!((bf[0][0] - s2).abs() < 1e-12 && (bf[0][1] - s2).abs() < 1e-12);
        assert!((bf[1][0] + s2).abs() < 1e-12 && (bf[1][1] - s2).abs() < 1e-12);
        assert!((bf[2][2] - 1.0).abs() < 1e-12);
        m.add_connector("bush1", bush).unwrap();

        for bad in [
            serde_json::json!({"kind": "rigid", "first": {"set": "a"}, "second": {"set": "a"}}),
            serde_json::json!({"kind": "rigid", "first": {"set": "a"}, "axis": [0, 0, 0]}),
            serde_json::json!({"kind": "rigid", "first": {"set": "a"}, "axis2": [0, 1, 0]}),
            serde_json::json!({"kind": "rigid", "first": {"set": "a"}, "axis": [1, 0, 0], "axis2": [2, 0, 0]}),
            serde_json::json!({"kind": "bushing", "first": {"set": "a"}}),
            serde_json::json!({"kind": "bushing", "first": {"set": "a"}, "stiffness": [0, 0, 0, 0, 0, 0]}),
            serde_json::json!({"kind": "bushing", "first": {"set": "a"}, "stiffness": [-1, 0, 0, 0, 0, 0]}),
            serde_json::json!({"kind": "hinge", "first": {"set": "a"}, "stiffness": [100, 0, 0, 0, 0, 0]}),
            serde_json::json!({"kind": "rigid", "first": {"set": "a"}, "damping": [0, 0, 0, 1, 0, 0]}),
        ] {
            let Ok(c) = serde_json::from_value::<Connector>(bad.clone()) else { continue };
            assert!(m.add_connector("bad", c).is_err(), "{bad}");
        }
        let missing: Connector = serde_json::from_value(serde_json::json!({"kind": "rigid", "first": {"set": "nope"}})).unwrap();
        assert!(matches!(m.add_connector("bad", missing), Err(Error::NotFound(_))));
    }

    #[test]
    fn resolves_checks_renames_and_converts_units() {
        use crate::units::Preset;
        use crate::{DisplaySystem, Elastic, ElementKind, Formulation, Integration, Material, ReferencePoint, Section, SectionKind};
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.add_set("all_elems", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("n2", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        m.add_section(
            "beam",
            Section {
                set: "all_elems".into(),
                material: "steel".into(),
                kind: SectionKind::Beam { profile: crate::BeamProfile::Circle { radius: 0.02 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation { integration: Integration::Full, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        m.add_reference_point("rp1", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 10 }).unwrap();
        m.add_step(crate::Step::new("Step", crate::Procedure::Static {}), None).unwrap();
        m.add_connector(
            "j1",
            Connector {
                kind: ConnectorKind::Hinge,
                first: Target::Set("n2".into()),
                second: Some(Target::ReferencePoint("rp1".into())),
                axis: Some([0.0, 0.0, 1.0]),
                axis2: None,
                stiffness: Some([0.0, 0.0, 0.0, 50.0, 0.0, 0.0]),
                stiffness_matrix: None,
                damping: Some([0.0, 0.0, 0.0, 2.0, 0.0, 0.0]),
                stops: Vec::new(),
            },
        )
        .unwrap();

        let (r, diag) = m.analyze();
        assert!(diag.iter().all(|x| x.severity != crate::Severity::Error), "{diag:?}");
        assert_eq!(r.connectors.len(), 1);
        assert_eq!(r.connectors[0].first, 2);
        assert_eq!(r.connectors[0].second, Some(10));

        // Targets used by connectors cannot be deleted.
        assert!(matches!(m.remove_set("n2"), Err(Error::InUse(_))));
        assert!(matches!(m.remove_reference_point("rp1"), Err(Error::InUse(_))));

        // Renaming a target or connector updates everything.
        m.rename(crate::rename::Kind::ReferencePoint, "rp1", "rp_end").unwrap();
        assert_eq!(m.connector("j1").unwrap().second, Some(Target::ReferencePoint("rp_end".into())));
        m.rename(crate::rename::Kind::Connector, "j1", "hinge_end").unwrap();
        assert!(m.connector("hinge_end").is_some());

        // Legacy JSON without `connectors` still deserializes identically.
        let without = m.without_mesh();
        let json = serde_json::to_value(&without).unwrap();
        assert!(json.get("connectors").is_some());
        let mut legacy = json.clone();
        legacy.as_object_mut().unwrap().remove("connectors");
        let parsed: Model = serde_json::from_value(legacy).unwrap();
        assert!(parsed.connectors().is_empty());

        // Unit conversion round-trip.
        let mm = DisplaySystem::new(Preset::MmTonneS);
        let converted = without.converted(&|q, v| mm.express(q, v).ok()).unwrap();
        let mut modified = converted.clone();
        let mut c_mod = modified.connector("hinge_end").unwrap().clone();
        c_mod.stiffness = Some([0.0, 0.0, 0.0, 2500.0, 0.0, 0.0]);
        modified.replace_connector("hinge_end", c_mod).unwrap();
        let back = modified.from_converted(&converted, &without, &|q, v| mm.to_si(q, v).ok()).unwrap();
        let k_back = back.connector("hinge_end").unwrap().stiffness.unwrap()[3];
        let c_back = back.connector("hinge_end").unwrap().damping.unwrap()[3];
        assert!((k_back - 2.5).abs() < 1e-10, "{k_back}");
        assert!((c_back - 2.0).abs() < 1e-10, "{c_back}");
    }

    #[test]
    fn near_unit_primary_axis_keeps_orthogonality_and_bit_exactness() {
        let a1 = [0.6 * (1.0 + f64::EPSILON), 0.8 * (1.0 + f64::EPSILON), 0.0];
        let frame = orthonormal_frame(Some(a1), Some([0.0, 1.0, 0.0])).unwrap();
        assert_eq!(frame[0], a1);
        // An axis off unit length by more than rounding is normalised, not kept.
        let off = orthonormal_frame(Some([0.6 * (1.0 + 5e-13), 0.8 * (1.0 + 5e-13), 0.0]), None).unwrap();
        let len: f64 = off[0].iter().map(|c| c * c).sum::<f64>().sqrt();
        assert!((len - 1.0).abs() <= UNIT_ROUNDING, "{len}");
        let dot12: f64 = (0..3).map(|k| frame[0][k] * frame[1][k]).sum();
        assert!(dot12.abs() < 1e-15, "non-orthogonal e1·e2 = {dot12}");

        // Large finite direction vectors must normalize without squaring overflow.
        let huge = orthonormal_frame(Some([1e155, 0.0, 0.0]), None).unwrap();
        assert_eq!(huge[0], [1.0, 0.0, 0.0]);
        let max_diag = orthonormal_frame(Some([1e308, 1e308, 1e308]), None).unwrap();
        let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
        for c in max_diag[0] {
            assert!((c - inv_sqrt3).abs() < 1e-15, "max_diag component {c}");
        }
    }

    #[test]
    fn grounded_rigid_connector_checks_each_node_and_grounds_model() {
        use crate::{Distribution, Elastic, ElementKind, Formulation, Load, Material, Procedure, ReferencePoint, Section, SectionKind, Step};
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(3, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(4, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(5, [0.0, 1.0, 0.0]).unwrap();
        m.set_node(6, [0.0, 0.0, 1.0]).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Tet4, vec![3, 4, 5, 6]).unwrap();
        m.add_set("beams", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("solids", Set { elements: vec![2], ..Set::default() }).unwrap();
        m.add_set("mixed", Set { nodes: vec![1, 3], ..Set::default() }).unwrap();
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        m.add_section(
            "beam",
            Section {
                set: "beams".into(),
                material: "steel".into(),
                kind: SectionKind::Beam { profile: crate::BeamProfile::Circle { radius: 0.02 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_section(
            "solid",
            Section {
                set: "solids".into(),
                material: "steel".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_connector("rig_mix", Connector::rigid(Target::Set("mixed".into()), None)).unwrap();
        let diag = m.check();
        assert!(
            diag.iter().any(|d| d.severity == crate::check::Severity::Error && d.message.contains("connect reference points")),
            "mixed beam+solid set must fail check(): {diag:?}"
        );

        let mut g = Model::default();
        g.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        g.add_connector("ground", Connector::rigid(Target::ReferencePoint("rp".into()), None)).unwrap();
        g.add_load("f", Load::Force { target: Target::ReferencePoint("rp".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Static", Procedure::Static {});
        step.loads.insert("f".into());
        g.add_step(step, None).unwrap();
        let diag = g.check();
        assert!(
            !diag.iter().any(|d| d.message.contains("free to move as a rigid body")),
            "grounded rigid connector should not warn about free body: {diag:?}"
        );

        // Disconnected ungrounded beam alongside a grounded beam must still keep the free-body warning.
        let mut two_beams = Model::default();
        for (l, x, y) in [(1, 0.0, 0.0), (2, 1.0, 0.0), (3, 0.0, 2.0), (4, 1.0, 2.0)] {
            two_beams.set_node(l, [x, y, 0.0]).unwrap();
        }
        two_beams.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        two_beams.set_element(2, ElementKind::Beam2, vec![3, 4]).unwrap();
        two_beams.add_set("all_beams", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        two_beams.add_set("beam_a_root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        two_beams
            .add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() })
            .unwrap();
        two_beams
            .add_section(
                "beam",
                Section {
                    set: "all_beams".into(),
                    material: "steel".into(),
                    kind: SectionKind::Beam { profile: crate::BeamProfile::Circle { radius: 0.02 }, orientation: [0.0, 0.0, 1.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        two_beams.add_connector("ground_a", Connector::rigid(Target::Set("beam_a_root".into()), None)).unwrap();
        two_beams.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
        let diag = two_beams.check();
        assert!(
            diag.iter().any(|d| d.message.contains("free to move as a rigid body")),
            "disconnected ungrounded beam B must still emit free-body warning: {diag:?}"
        );
        // Connecting beam A and beam B through a two-point connector grounds the whole component.
        two_beams.add_set("beam_a_tip", Set { nodes: vec![2], ..Set::default() }).unwrap();
        two_beams.add_set("beam_b_root", Set { nodes: vec![3], ..Set::default() }).unwrap();
        two_beams.add_connector("tie_ab", Connector::rigid(Target::Set("beam_a_tip".into()), Some(Target::Set("beam_b_root".into())))).unwrap();
        let diag = two_beams.check();
        assert!(
            !diag.iter().any(|d| d.message.contains("free to move as a rigid body")),
            "connected two-beam model with grounded connector should not warn: {diag:?}"
        );

        // Non-coincident Spherical requires rotations on `first`; solid `first` + RP `second` fails,
        // while RP `first` + solid `second` and coincident solid-to-solid Spherical both pass.
        let mut s = Model::default();
        s.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        s.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        s.set_node(3, [0.0, 1.0, 0.0]).unwrap();
        s.set_node(4, [0.0, 0.0, 1.0]).unwrap();
        s.set_node(5, [0.0, 0.0, 0.0]).unwrap();
        s.set_node(6, [-1.0, 0.0, 0.0]).unwrap();
        s.set_node(7, [0.0, -1.0, 0.0]).unwrap();
        s.set_node(8, [0.0, 0.0, -1.0]).unwrap();
        s.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        s.set_element(2, ElementKind::Tet4, vec![5, 6, 7, 8]).unwrap();
        s.add_set("solids", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        s.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
        s.add_set("n5", Set { nodes: vec![5], ..Set::default() }).unwrap();
        s.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        s.add_section(
            "solid",
            Section {
                set: "solids".into(),
                material: "steel".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        s.add_reference_point("rp_sep", ReferencePoint { xyz: [2.0, 0.0, 0.0], label: 10 }).unwrap();
        s.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
        s.add_connector(
            "sph",
            Connector {
                kind: ConnectorKind::Spherical,
                first: Target::Set("n1".into()),
                second: Some(Target::ReferencePoint("rp_sep".into())),
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
        let diag = s.check();
        assert!(
            diag.iter().any(|d| d.severity == crate::check::Severity::Error && d.message.contains("rotations on `first`")),
            "non-coincident spherical with solid first must fail check(): {diag:?}"
        );
        s.replace_connector(
            "sph",
            Connector {
                kind: ConnectorKind::Spherical,
                first: Target::ReferencePoint("rp_sep".into()),
                second: Some(Target::Set("n1".into())),
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
        let diag = s.check();
        assert!(diag.iter().all(|d| d.severity != crate::check::Severity::Error), "{diag:?}");
        s.replace_connector(
            "sph",
            Connector {
                kind: ConnectorKind::Spherical,
                first: Target::Set("n1".into()),
                second: Some(Target::Set("n5".into())),
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
        let diag = s.check();
        assert!(diag.iter().all(|d| d.severity != crate::check::Severity::Error), "{diag:?}");
    }

    #[test]
    fn planar_twist_grounding_and_partial_restraint_checks() {
        use crate::{Direction, Elastic, ElementKind, Formulation, Material, Procedure, ReferencePoint, Section, SectionKind, Spring, Step};

        // 6. Axisymmetric with twist allows global Z translational stiffness/damping on connectors,
        // while non-twist 2D models still reject it.
        let make_axi = |twist: bool| {
            let mut m = Model::default();
            for (l, x, y) in [(1, 1.0, 0.0), (2, 2.0, 0.0), (3, 2.0, 1.0), (4, 1.0, 1.0)] {
                m.set_node(l, [x, y, 0.0]).unwrap();
            }
            m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
            m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
            m.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
            m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
            m.add_section(
                "axi",
                Section {
                    set: "all".into(),
                    material: "steel".into(),
                    kind: SectionKind::Axisymmetric { twist },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
            m.add_connector(
                "bush",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::Set("n1".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: Some([100.0, 100.0, 100.0, 0.0, 0.0, 0.0]),
                    stiffness_matrix: None,
                    damping: Some([0.0, 0.0, 5.0, 0.0, 0.0, 0.0]),
                    stops: Vec::new(),
                },
            )
            .unwrap();
            m.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
            m
        };
        let twist_diag = make_axi(true).check();
        assert!(!twist_diag.iter().any(|d| d.severity == crate::check::Severity::Error), "{twist_diag:?}");
        let plain_diag = make_axi(false).check();
        assert!(
            plain_diag
                .iter()
                .any(|d| d.severity == crate::check::Severity::Error && d.message.contains("translational stiffness and damping lie in the XY plane")),
            "{plain_diag:?}"
        );

        // 7. XY planar grounded bushing with positive stiffness in both XY directions and about Z
        // (even in rotated local axes) suppresses the free-body warning, while missing Z rotation
        // stiffness keeps it.
        let make_planar = |axis: Option<[f64; 3]>, axis2: Option<[f64; 3]>, stiffness: [f64; 6]| {
            let mut m = Model::default();
            for (l, x, y) in [(1, 0.0, 0.0), (2, 1.0, 0.0), (3, 1.0, 1.0), (4, 0.0, 1.0)] {
                m.set_node(l, [x, y, 0.0]).unwrap();
            }
            m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
            m.set_element(2, ElementKind::Beam2, vec![1, 2]).unwrap();
            m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
            m.add_set("beams", Set { elements: vec![2], ..Set::default() }).unwrap();
            m.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
            m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
            m.add_section(
                "plate",
                Section {
                    set: "all".into(),
                    material: "steel".into(),
                    kind: SectionKind::PlaneStress { thickness: 1.0 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
            m.add_section(
                "beam",
                Section {
                    set: "beams".into(),
                    material: "steel".into(),
                    kind: SectionKind::Beam { profile: crate::BeamProfile::Circle { radius: 0.02 }, orientation: [0.0, 0.0, 1.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
            m.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 10 }).unwrap();
            m.add_connector("rig", Connector::rigid(Target::ReferencePoint("rp".into()), Some(Target::Set("n1".into())))).unwrap();
            m.add_connector(
                "mount",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis,
                    axis2,
                    stiffness: Some(stiffness),
                    stiffness_matrix: None,
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap();
            m.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
            m
        };
        let planar_ok = make_planar(Some([0.0, 0.0, 1.0]), Some([1.0, 0.0, 0.0]), [0.0, 100.0, 100.0, 50.0, 0.0, 0.0]).check();
        assert!(!planar_ok.iter().any(|d| d.message.contains("free to move as a rigid body")), "{planar_ok:?}");
        let planar_missing_rz = make_planar(None, None, [100.0, 100.0, 0.0, 0.0, 0.0, 0.0]).check();
        assert!(planar_missing_rz.iter().any(|d| d.message.contains("free to move as a rigid body")), "{planar_missing_rz:?}");

        // 8. Two-point Hinge (no rotational stiffness) or axial spring between grounded beam A and
        // ungrounded beam B must NOT suppress the free-body warning.
        let make_two_beams = |use_spring: bool| {
            let mut m = Model::default();
            for (l, x, y) in [(1, 0.0, 0.0), (2, 1.0, 0.0), (3, 1.0, 0.0), (4, 2.0, 0.0)] {
                m.set_node(l, [x, y, 0.0]).unwrap();
            }
            m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
            m.set_element(2, ElementKind::Beam2, vec![3, 4]).unwrap();
            m.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
            m.add_set("root_a", Set { nodes: vec![1], ..Set::default() }).unwrap();
            m.add_set("tip_a", Set { nodes: vec![2], ..Set::default() }).unwrap();
            m.add_set("root_b", Set { nodes: vec![3], ..Set::default() }).unwrap();
            m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
            m.add_section(
                "beam",
                Section {
                    set: "all".into(),
                    material: "steel".into(),
                    kind: SectionKind::Beam { profile: crate::BeamProfile::Circle { radius: 0.02 }, orientation: [0.0, 0.0, 1.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
            m.add_connector("ground_a", Connector::rigid(Target::Set("root_a".into()), None)).unwrap();
            if use_spring {
                m.add_spring(
                    "spr",
                    Spring::Spring {
                        first: Target::Set("tip_a".into()),
                        second: Some(Target::Set("root_b".into())),
                        direction: Direction::Dof(1),
                        stiffness: 1000.0,
                    },
                )
                .unwrap();
            } else {
                m.add_connector(
                    "hinge",
                    Connector {
                        kind: ConnectorKind::Hinge,
                        first: Target::Set("tip_a".into()),
                        second: Some(Target::Set("root_b".into())),
                        axis: Some([0.0, 0.0, 1.0]),
                        axis2: None,
                        stiffness: None,
                        stiffness_matrix: None,
                        damping: None,
                        stops: Vec::new(),
                    },
                )
                .unwrap();
            }
            m.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
            m.check()
        };
        assert!(make_two_beams(false).iter().any(|d| d.message.contains("free to move as a rigid body")));
        assert!(make_two_beams(true).iter().any(|d| d.message.contains("free to move as a rigid body")));
    }

    /// A two-point bushing between separated reference points is refused by `check`, as the solver refuses it.
    #[test]
    fn check_refuses_a_separated_bushing() {
        use crate::ReferencePoint;
        let mut m = Model::default();
        m.add_reference_point("a", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("b", ReferencePoint { xyz: [0.1, 0.0, 0.0], label: 2 }).unwrap();
        m.add_connector("bush", Connector::bushing(Target::ReferencePoint("a".into()), Some(Target::ReferencePoint("b".into())), [1e6; 6], None))
            .unwrap();
        let refused = |m: &Model| m.check().iter().any(|d| d.severity == crate::check::Severity::Error && d.message.contains("coincident endpoints"));
        assert!(refused(&m));
        m.replace_reference_point("b", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
        assert!(!refused(&m));
    }

    /// Coincidence scales with the endpoints' coordinates: a nanometre-sized model is not "coincident" by an absolute floor.
    #[test]
    fn endpoint_coincidence_is_relative_to_the_coordinates() {
        assert!(endpoints_coincide([1.0, 2.0, 3.0], [1.0, 2.0, 3.0 + 1e-15], 3.0));
        assert!(!endpoints_coincide([1.0, 2.0, 3.0], [1.0, 2.0, 3.0 + 1e-9], 3.0));
        assert!(!endpoints_coincide([1e-9, 0.0, 0.0], [2e-9, 0.0, 0.0], 2e-9));
        // A coordinate that is zero by rounding is the origin in a model that spans metres.
        assert!(endpoints_coincide([5.55e-17, 0.0, 0.0], [0.0; 3], 1.0));
    }

    /// A tiny but non-zero axis keeps its direction (no absolute length floor).
    #[test]
    fn a_tiny_axis_gives_its_direction() {
        let f = orthonormal_frame(Some([1e-13, 0.0, 0.0]), None).unwrap();
        assert_eq!(f[0], [1.0, 0.0, 0.0]);
    }

    #[test]
    fn stiffness_matrix_validation_units_and_grounding() {
        use crate::units::Preset;
        use crate::{DisplaySystem, ReferencePoint, Step};

        let mut m = Model::default();
        m.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_step(Step::new("Static", crate::Procedure::Static {}), None).unwrap();

        // Coupled radial-tilt bearing stiffness matrix (SPD).
        let mut bearing = [[0.0; 6]; 6];
        bearing[0][0] = 1.0e6;
        bearing[1][1] = 2.0e6;
        bearing[2][2] = 2.0e6;
        bearing[3][3] = 5.0e2;
        bearing[4][4] = 8.0e2;
        bearing[5][5] = 8.0e2;
        bearing[1][5] = 1.5e4;
        bearing[5][1] = 1.5e4;
        bearing[2][4] = -1.5e4;
        bearing[4][2] = -1.5e4;
        m.add_connector(
            "bearing",
            Connector {
                kind: ConnectorKind::Bushing,
                first: Target::ReferencePoint("rp".into()),
                second: None,
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: Some(bearing),
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
        let diag = m.check();
        assert!(!diag.iter().any(|d| d.message.contains("free to move as a rigid body")), "{diag:?}");

        // Unit conversion round-trip for 3x3 translational, coupling, and 3x3 rotational blocks.
        let mm = DisplaySystem::new(Preset::MmTonneS);
        let converted = m.without_mesh().converted(&|q, v| mm.express(q, v).ok()).unwrap();
        let mc = converted.connector("bearing").unwrap().stiffness_matrix.unwrap();
        // N/m -> N/mm (* 1e-3), N/rad -> N/rad (* 1), N·m/rad -> N·mm/rad (* 1e3).
        assert!((mc[0][0] - 1.0e3).abs() < 1e-9, "{mc:?}");
        assert!((mc[1][5] - 1.5e4).abs() < 1e-9, "{mc:?}");
        assert!((mc[4][4] - 8.0e5).abs() < 1e-6, "{mc:?}");

        // Non-unit CouplingStiffness conversion (MmKgMs: N/m -> kN/mm *1e-6, N/rad -> kN/rad *1e-3, N·m/rad -> kN·mm/rad *1).
        let ms = DisplaySystem::new(Preset::MmKgMs);
        let conv_ms = m.without_mesh().converted(&|q, v| ms.express(q, v).ok()).unwrap();
        let m_ms = conv_ms.connector("bearing").unwrap().stiffness_matrix.unwrap();
        assert!((m_ms[0][0] - 1.0).abs() < 1e-12, "{m_ms:?}");
        assert!((m_ms[1][5] - 15.0).abs() < 1e-12, "{m_ms:?}");
        assert!((m_ms[4][4] - 800.0).abs() < 1e-9, "{m_ms:?}");

        // Legacy JSON without `stiffness_matrix` or `stops` deserializes identically and omits new keys on save.
        let legacy_json = r#"{"kind":"bushing","first":{"reference_point":"rp"},"stiffness":[10,20,30,1,2,3]}"#;
        let legacy: Connector = serde_json::from_str(legacy_json).unwrap();
        assert!(legacy.stiffness_matrix.is_none() && legacy.stops.is_empty());
        let reserialized = serde_json::to_string(&legacy).unwrap();
        assert!(!reserialized.contains("stiffness_matrix") && !reserialized.contains("stops"), "{reserialized}");

        // Non-finite and all-zero matrices are refused.
        for (bad_val, expected) in [(f64::NAN, "must be finite"), (f64::INFINITY, "must be finite"), (0.0, "at least one positive diagonal")] {
            let mut bad = [[0.0; 6]; 6];
            bad[0][0] = bad_val;
            let err = m
                .add_connector(
                    "bad_entry",
                    Connector {
                        kind: ConnectorKind::Bushing,
                        first: Target::ReferencePoint("rp".into()),
                        second: None,
                        axis: None,
                        axis2: None,
                        stiffness: None,
                        stiffness_matrix: Some(bad),
                        damping: None,
                        stops: Vec::new(),
                    },
                )
                .unwrap_err()
                .to_string();
            assert!(err.contains(expected), "expected `{expected}` in `{err}`");
        }

        // Huge-diagonal indefinite matrix does not overflow diagonal normalization.
        let mut huge_indef = [[0.0; 6]; 6];
        huge_indef[0][0] = 1e200;
        huge_indef[1][1] = 1e200;
        huge_indef[0][1] = 2e200;
        huge_indef[1][0] = 2e200;
        let huge_err = m
            .add_connector(
                "bad_huge",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(huge_indef),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(huge_err.contains("not positive semidefinite"), "{huge_err}");

        // Extreme diagonal scaling that overflows normalization (1e-300 diagonal, 1e100 off-diagonal)
        // must fail closed rather than letting NaN/Inf pass the PSD check.
        let mut overflow_indef = [[0.0; 6]; 6];
        for (i, row) in overflow_indef.iter_mut().enumerate().take(3) {
            for (j, cell) in row.iter_mut().enumerate().take(3) {
                *cell = if i == j { 1e-300 } else { 1e100 };
            }
        }
        assert!(!is_positive_definite_on(&overflow_indef, &[0, 1, 2]));
        let overflow_err = m
            .add_connector(
                "bad_scaling_overflow",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(overflow_indef),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(overflow_err.contains("not finite"), "{overflow_err}");

        // Rank-deficient PSD matrix (min eigenvalue 0) is accepted on definition, but does not fully restrain rigid-body motion.
        let mut singular = [[0.0; 6]; 6];
        for (i, row) in singular.iter_mut().enumerate() {
            row[i] = 100.0;
        }
        singular[0][1] = 100.0;
        singular[1][0] = 100.0;
        let mut m_sing = Model::default();
        m_sing.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m_sing.add_step(Step::new("Static", crate::Procedure::Static {}), None).unwrap();
        m_sing
            .add_connector(
                "sing_bearing",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(singular),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap();
        let diag_sing = m_sing.check();
        assert!(diag_sing.iter().any(|d| d.message.contains("free to move as a rigid body")), "{diag_sing:?}");

        // Asymmetric matrix is refused naming indices and offending values.
        let mut asym = bearing;
        asym[1][5] = 1.6e4;
        let err = m
            .add_connector(
                "bad_asym",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(asym),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("not symmetric") && err.contains("16000") && err.contains("15000"), "{err}");

        // Indefinite matrix (coupling violates Cauchy-Schwarz) is refused with the negative eigenvalue.
        let mut indef = [[0.0; 6]; 6];
        indef[0][0] = 100.0;
        indef[1][1] = 100.0;
        indef[0][1] = 200.0;
        indef[1][0] = 200.0;
        let err = m
            .add_connector(
                "bad_indef",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(indef),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("not positive semidefinite") && err.contains("-1.000000e2"), "{err}");

        // Negative diagonal is refused with its value.
        let mut neg = [[0.0; 6]; 6];
        neg[0][0] = 100.0;
        neg[2][2] = -25.0;
        let err = m
            .add_connector(
                "bad_neg",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(neg),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("non-negative") && err.contains("-25"), "{err}");

        // Zero diagonal with non-zero off-diagonal is refused with the off-diagonal value.
        let mut zero_diag = [[0.0; 6]; 6];
        zero_diag[0][0] = 100.0;
        zero_diag[0][1] = 50.0;
        zero_diag[1][0] = 50.0;
        let err = m
            .add_connector(
                "bad_zd",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(zero_diag),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("zero diagonal") && err.contains("50"), "{err}");

        // Both stiffness and stiffness_matrix at once is refused.
        let err = m
            .add_connector(
                "bad_both",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: Some([1.0; 6]),
                    stiffness_matrix: Some(bearing),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("not both"), "{err}");

        // Locked DOF with non-zero matrix entry is refused.
        let err = m
            .add_connector(
                "bad_locked",
                Connector {
                    kind: ConnectorKind::Hinge,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: Some(bearing),
                    damping: None,
                    stops: Vec::new(),
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("locks local"), "{err}");
    }

    #[test]
    fn connector_stops_validation_units_and_rotations() {
        use crate::units::Preset;
        use crate::{ConnectorStop, DisplaySystem, ReferencePoint};

        let mut m = Model::default();
        m.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();

        let valid = Connector {
            kind: ConnectorKind::Cylindrical,
            first: Target::ReferencePoint("rp".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: Some([100.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: vec![
                ConnectorStop { component: 1, min: Some(-0.01), max: Some(0.02), stiffness: 1e6 },
                ConnectorStop { component: 4, min: Some(-0.2), max: None, stiffness: 5e3 },
            ],
        };
        assert!(valid.needs_rotations());
        m.add_connector("cyl", valid).unwrap();

        // Unit conversion: translational m -> mm (* 1e3), N/m -> N/mm (* 1e-3); rotational rad and N*m/rad -> N*mm/rad (* 1e3).
        let mm = DisplaySystem::new(Preset::MmTonneS);
        let converted = m.without_mesh().converted(&|q, v| mm.express(q, v).ok()).unwrap();
        let stops = &converted.connector("cyl").unwrap().stops;
        assert!((stops[0].min.unwrap() - (-10.0)).abs() < 1e-12);
        assert!((stops[0].max.unwrap() - 20.0).abs() < 1e-12);
        assert!((stops[0].stiffness - 1.0e3).abs() < 1e-9);
        assert!((stops[1].min.unwrap() - (-0.2)).abs() < 1e-12);
        assert!((stops[1].stiffness - 5.0e6).abs() < 1e-6);

        // Bushing with stops only (no baseline stiffness or damping) is valid.
        let stop_only_bushing = Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("rp".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: vec![ConnectorStop { component: 1, min: None, max: Some(0.005), stiffness: 1e5 }],
        };
        assert!(!stop_only_bushing.needs_rotations());
        m.add_connector("bump", stop_only_bushing).unwrap();

        // Invalid stop configurations are refused with clear reasons.
        for (bad_stop, expected) in [
            (ConnectorStop { component: 0, min: Some(0.0), max: None, stiffness: 100.0 }, "1..=6"),
            (ConnectorStop { component: 7, min: Some(0.0), max: None, stiffness: 100.0 }, "1..=6"),
            (ConnectorStop { component: 2, min: Some(0.0), max: None, stiffness: 100.0 }, "locks local u2"),
            (ConnectorStop { component: 1, min: None, max: None, stiffness: 100.0 }, "at least one bound"),
            (ConnectorStop { component: 1, min: Some(0.02), max: Some(0.01), stiffness: 100.0 }, "exceeds upper bound"),
            (ConnectorStop { component: 1, min: Some(0.005), max: Some(0.02), stiffness: 100.0 }, "must be <= 0"),
            (ConnectorStop { component: 1, min: Some(-0.02), max: Some(-0.005), stiffness: 100.0 }, "must be >= 0"),
            (ConnectorStop { component: 1, min: Some(f64::NAN), max: None, stiffness: 100.0 }, "finite"),
            (ConnectorStop { component: 1, min: Some(0.0), max: Some(0.01), stiffness: 0.0 }, "stop stiffness"),
            (ConnectorStop { component: 1, min: Some(0.0), max: Some(0.01), stiffness: -10.0 }, "stop stiffness"),
            (ConnectorStop { component: 1, min: Some(0.0), max: Some(0.01), stiffness: f64::INFINITY }, "stop stiffness"),
        ] {
            let err = m
                .add_connector(
                    "bad_stop",
                    Connector {
                        kind: ConnectorKind::Slider,
                        first: Target::ReferencePoint("rp".into()),
                        second: None,
                        axis: None,
                        axis2: None,
                        stiffness: None,
                        stiffness_matrix: None,
                        damping: None,
                        stops: vec![bad_stop],
                    },
                )
                .unwrap_err()
                .to_string();
            assert!(err.contains(expected), "expected `{expected}` in `{err}`");
        }

        // Duplicate component is refused.
        let dup_err = m
            .add_connector(
                "dup_stop",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: None,
                    stiffness_matrix: None,
                    damping: None,
                    stops: vec![
                        ConnectorStop { component: 1, min: Some(-0.01), max: None, stiffness: 1e4 },
                        ConnectorStop { component: 1, min: None, max: Some(0.01), stiffness: 1e4 },
                    ],
                },
            )
            .unwrap_err()
            .to_string();
        assert!(dup_err.contains("duplicate stop"), "{dup_err}");

        // Zero-clearance stop [0, 0] is valid; legacy JSON without `stops` deserializes cleanly.
        m.add_connector(
            "zero_gap",
            Connector {
                kind: ConnectorKind::Slider,
                first: Target::ReferencePoint("rp".into()),
                second: None,
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: None,
                damping: None,
                stops: vec![ConnectorStop { component: 1, min: Some(0.0), max: Some(0.0), stiffness: 1e4 }],
            },
        )
        .unwrap();
        let legacy_json = r#"{"kind":"bushing","first":{"reference_point":"rp"},"stiffness":[10,20,30,1,2,3]}"#;
        let legacy: Connector = serde_json::from_str(legacy_json).unwrap();
        assert!(legacy.stops.is_empty());
        let re_json = serde_json::to_string(&legacy).unwrap();
        assert!(!re_json.contains("stops"), "{re_json}");
    }
}
