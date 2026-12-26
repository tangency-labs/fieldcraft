//! Finite-rotation kinematic reference-point couplings for nonlinear static analysis
//! (`nonlinear_geometry: true`).
//!
//! **Formulation** (J. C. Simo, L. Vu-Quoc, *A three-dimensional finite-strain rod model. Part II:
//! Computational aspects*, CMAME 58(1):79–116, 1986; M. A. Crisfield, *Non-linear Finite Element
//! Analysis of Solids and Structures*, vol. 2, Wiley 1997, ch. 16; T. Belytschko, W. K. Liu,
//! B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd ed.,
//! Wiley 2014):
//!
//! Each kinematically coupled reference point `r` carries a translation `u_r ∈ ℝ³` and an
//! orthogonal rotation `Q_r ∈ SO(3)` (`Q_r = I` in the reference configuration `X`). Every node
//! `s` of its coupled set follows the rigid motion
//!
//! ```text
//!   x_s = X_r + u_r + Q_r (X_s − X_r),   u_s = u_r + r_s − R_s,
//! ```
//!
//! where `R_s = X_s − X_r` is the reference lever arm and `r_s = Q_r R_s` is the spatial lever
//! arm in the current configuration.
//!
//! **Virtual work and spatial update.** Taking spatial variations `(δu_r, δθ_r)` where
//! `δQ_r = [δθ_r]× Q_r` gives the instantaneous kinematic relation
//!
//! ```text
//!   δu_s = δu_r + δθ_r × r_s = δu_r − [r_s]× δθ_r.
//! ```
//!
//! By virtual work, the reduced out-of-balance forces on `r` are
//!
//! ```text
//!   g_u,r = g_r,trans + Σ_s g_s,   g_θ,r = m_r,ext/int + Σ_s r_s × g_s,
//! ```
//!
//! so at equilibrium the reference point force and spatial moment (and reactions when held)
//! balance the nodal resultants in the deformed configuration `x_s − x_r = r_s` in the global
//! spatial frame.
//!
//! Newton corrections `δθ_r` (spatial spin) update the rotation multiplicatively via the Rodrigues
//! exponential map [`fieldcraft_fem::rotation::exp_so3`]:
//!
//! ```text
//!   Q_r ← exp([s δθ_r]×) Q_r.
//! ```
//!
//! Committed rotations `Q_r^(n)` are held apart from trial iterations and updated only when an
//! increment converges, so rejected increments restore the committed coupling state cleanly.
//!
//! **Prescribed rotations and composition.** A prescribed three-component rotation
//! `[φ_x, φ_y, φ_z]` on a coupled reference point specifies the total rotation vector `λ φ` at
//! load factor `λ` (`Q_r(λ) = exp([λ φ]×)`): rotation by angle `λ ‖φ‖` about the arbitrary axis
//! `φ / ‖φ‖`, recovering `u_s = u_r + (λ φ) × R_s` in the small-rotation limit. Single-axis
//! rotations (two rotational components held at zero, or a symmetry plane on the reference point)
//! commute along that fixed axis. Sequential load-driven or incremental updates compose
//! multiplicatively in `SO(3)` (`Q_{n+1} = exp([Δθ]×) Q_n`).
//!
//! **Consistent tangent.** Differentiating `g_red = T_f(Q_r)ᵀ g` yields the material + element
//! geometric term `T_f(Q_r)ᵀ K T_f(Q_r)` plus the coupling geometric stiffness on the reference
//! point's rotational block:
//!
//! ```text
//!   K_G,r = Σ_s [ r_s ⊗ g_s − (g_s · r_s) I ] = K_G,r^sym − ½ [m_nodal,r]×,
//! ```
//!
//! where `m_nodal,r = Σ_s r_s × g_s`. The symmetric part `K_G,r^sym` enters the symmetric sparse
//! tangent factored by Cholesky / LDLᵀ, and the rank-3 skew part `−½ [m_nodal,r]×` (which
//! vanishes at equilibrium when no external spatial moment acts on `r`, and is non-zero when an
//! external spatial moment is carried) is applied exactly via Sherman–Morrison–Woodbury without
//! sacrificing the symmetric sparse factorization.
//!
//! **Shell and beam nodes.** The rotation of every node of a finite-rotation shell or beam
//! ([`fieldcraft_fem::finite_shell`], [`fieldcraft_fem::finite_beam`]) is held the same way, as an item without coupled nodes: the
//! same spatial spins, multiplicative updates, commits and cutbacks. The elements return the
//! symmetric part of their tangent. The skew part of a node's rotational block is −½ [m]×, with m
//! the node's internal moment: it vanishes at equilibrium on a node without an external moment, and
//! is applied through Woodbury like a reference point's on the nodes that carry one. It matters
//! there: a strip rolled into a circle by an end moment converges in at most seven iterations an
//! increment with it, and not at all past three quarters of the circle without it on a 32 × 1 triangle
//! mesh. Where the nodes that carry one are too many for the correction's budget
//! ([`check_workspace`]), as when an offset shell's weight puts a moment on every node, those with
//! the largest moments keep theirs and the step warns of the others: a state Newton converges to is
//! the same, but it may take smaller increments or stall.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dense::inverse3;
use fieldcraft_fem::rotation::{IDENTITY, Mat3, apply, exp_so3, log_so3, mul, skew, transpose};
use fieldcraft_fem::{DofKind, DofSet};
use fieldcraft_model::{CouplingKind, Model, Resolved, Step, Target};

use crate::constraints::{Reduction, gigabytes};
use crate::ldlt::Symmetric;
use crate::system::Mesh;
use crate::{Error, Result};

/// How a coupled reference point's rotational degrees of freedom behave in nonlinear geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum RotationMode {
    /// All three rotational degrees of freedom are free in `SO(3)`.
    Free3,
    /// Rotation is restricted to a single fixed global axis `0..3` (the other two held at 0).
    FreeAxis(usize),
    /// Rotation is restricted to a single fixed axis (an inclined symmetry plane's unit normal).
    FreeNormal,
    /// All three rotational degrees of freedom are prescribed (`Q_r(λ) = exp([λ φ]×)`).
    Prescribed([f64; 3]),
}

/// One coupled mesh node belonging to a finite-rotation kinematic coupling.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CoupledNode {
    /// Global DOF indices `[ux, uy, uz]` of the node.
    pub(crate) dofs: [usize; 3],
    /// Reference lever arm `X_s − X_r`.
    pub(crate) lever: [f64; 3],
}

/// One reference point with finite-rotation kinematic coupling(s) attached to it, or one shell or beam node
/// (without coupled nodes).
#[derive(Debug, Clone)]
pub(crate) struct FiniteCoupling {
    /// Global DOF indices `[ux, uy, uz, rx, ry, rz]` of the reference point or node.
    pub(crate) rp_dofs: [usize; 6],
    pub(crate) mode: RotationMode,
    pub(crate) nodes: Vec<CoupledNode>,
}

/// All finite rotations of a nonlinear step: its kinematic couplings' reference points, then its
/// shell and beam nodes (empty when `nonlinear_geometry` is false or the model has neither).
#[derive(Debug, Clone, Default)]
pub(crate) struct FiniteCouplings {
    pub(crate) items: Vec<FiniteCoupling>,
}

/// Trial or committed rotational state of all coupled reference points.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct CouplingState {
    pub(crate) rots: Vec<Mat3>,
    /// Accumulated / prescribed rotation vector for single-axis and prescribed reporting.
    pub(crate) unwrapped: Vec<[f64; 3]>,
}

/// Rank-3 skew perturbation `E Δ Eᵀ` on a single free `Free3` reference point's rotational
/// equations (`Δ = −½ [m_nodal]×`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct SkewBlock {
    pub(crate) eqs: [usize; 3],
    pub(crate) delta: Mat3,
    /// Left out rather than refused when the correction would exceed its budget: a shell node's.
    /// The state Newton converges to is the same without it, but Newton may stall.
    pub(crate) optional: bool,
}

/// Pre-solved Woodbury correction data for `(K_sym + E Δ Eᵀ) x = b` where `K_sym` is factored as
/// `Symmetric` and `E Δ Eᵀ` holds the rank-`3m` skew parts of `Free3` reference-point couplings.
#[derive(Clone)]
pub(crate) struct TangentPrep {
    /// Equation indices for each column `0..k` of `E`.
    cols_eq: Vec<usize>,
    /// Pre-solved columns `Y = K_sym⁻¹ E` (`k` vectors of length `neq`), empty when `k == 0`.
    y_cols: Vec<Vec<f64>>,
    /// Block-diagonal `Δ` (`m` blocks of `3 × 3`).
    deltas: Vec<Mat3>,
    /// Dense `k × k` inverse `(I + Δ (Eᵀ Y))⁻¹`.
    m_inv: Vec<f64>,
    /// The optional blocks left out, over the correction's budget.
    pub(crate) left_out: usize,
}

impl CouplingState {
    pub(crate) fn identity(count: usize) -> CouplingState {
        CouplingState { rots: vec![IDENTITY; count], unwrapped: vec![[0.0; 3]; count] }
    }
}

impl FiniteCouplings {
    /// Validate coupling compatibility for `nonlinear_geometry: true` and collect coupled
    /// reference points and nodes. Returns an empty `FiniteCouplings` when `finite` is false or
    /// the model has no couplings.
    pub(crate) fn new(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step, red: &Reduction, finite: bool) -> Result<FiniteCouplings> {
        if !finite || model.couplings().is_empty() {
            return Ok(FiniteCouplings::default());
        }
        let mut by_rp: BTreeMap<String, (String, Vec<u32>)> = BTreeMap::new();
        let mut node_owner: BTreeMap<u32, (&str, &str)> = BTreeMap::new();

        for (name, c) in model.couplings() {
            if c.kind == CouplingKind::Distributing {
                return Err(Error::NotSupported(format!(
                    "distributing coupling `{name}` with nonlinear geometry in step `{}` (kinematic couplings are supported; finite-rotation distributing couplings are not implemented yet)",
                    step.name
                )));
            }
            if !(1..=3).all(|d| c.dofs.contains(d)) {
                return Err(Error::NotSupported(format!(
                    "partial translational coupling `{name}` (dofs {:?}) with nonlinear geometry in step `{}` (couple all three translations 1-3)",
                    c.dofs.list(),
                    step.name
                )));
            }
            let set = resolved.sets.get(&c.set).ok_or_else(|| Error::Invalid(format!("coupling `{name}`: set `{}` is not resolved", c.set)))?;
            let couples_rotations = (4..=6).any(|d| c.dofs.contains(d));
            for &label in &set.nodes {
                if couples_rotations
                    && let Some(n) = mesh.node(label)
                    && mesh.layout.kinds(n).includes(DofSet::ROTATIONS)
                {
                    return Err(Error::NotSupported(format!(
                        "rotational DOFs in kinematic coupling `{name}` on node {label} (which carries rotations) with nonlinear geometry in step `{}`",
                        step.name
                    )));
                }
                if let Some(&(other_rp, other_name)) = node_owner.get(&label)
                    && other_rp != c.reference_point
                {
                    return Err(Error::NotSupported(format!(
                        "node {label} is coupled to multiple reference points (`{other_rp}` by `{other_name}` and `{}` by `{name}`) with nonlinear geometry in step `{}`",
                        c.reference_point, step.name
                    )));
                }
                node_owner.insert(label, (c.reference_point.as_str(), name.as_str()));
            }
            let entry = by_rp.entry(c.reference_point.clone()).or_insert_with(|| (name.clone(), Vec::new()));
            entry.1.extend_from_slice(&set.nodes);
        }

        // Reject ties touching coupled nodes (linear small-displacement ties cannot coexist with
        // finite-rotation rigid links on the same node).
        for (tie_name, tie) in model.ties() {
            for set_name in [&tie.secondary, &tie.main] {
                if let Some(s) = resolved.sets.get(set_name) {
                    for &label in &s.nodes {
                        if let Some(&(_, coup_name)) = node_owner.get(&label) {
                            return Err(Error::NotSupported(format!(
                                "tie `{tie_name}` on node {label}, which is kinematically coupled by `{coup_name}` with nonlinear geometry in step `{}`",
                                step.name
                            )));
                        }
                    }
                }
            }
        }

        // Reject nodal boundary conditions on coupled mesh nodes.
        for bc_name in &step.boundary_conditions {
            let Some(bc) = model.boundary_condition(bc_name) else { continue };
            if matches!(bc.target(), Target::Set(_)) {
                for &label in resolved.target_nodes(bc.target()) {
                    if let Some(&(_, coup_name)) = node_owner.get(&label) {
                        return Err(Error::NotSupported(format!(
                            "boundary condition `{bc_name}` on node {label}, which is kinematically coupled by `{coup_name}` with nonlinear geometry in step `{}`",
                            step.name
                        )));
                    }
                }
            }
        }

        // Reject incompatible boundary conditions and rotational springs on coupled reference points.
        let mut items = Vec::with_capacity(by_rp.len());
        for (rp_name, (_first_coup, mut labels)) in by_rp {
            labels.sort_unstable();
            labels.dedup();
            let point_idx = mesh.point(&rp_name).ok_or_else(|| Error::Internal(format!("reference point `{rp_name}`")))?;
            let xr = mesh.points.get(point_idx).map(|p| p.xyz).ok_or_else(|| Error::Internal("reference point index".into()))?;
            let slot = mesh.layout.point_slot(point_idx);
            let mut rp_dofs = [0usize; 6];
            for (c, out) in rp_dofs.iter_mut().enumerate() {
                let kind = DofKind::from_direction(c).ok_or_else(|| Error::Internal("direction".into()))?;
                *out = mesh.dof(slot, kind)?;
            }

            // Reject rotational springs on coupled reference points (they assume fixed global axes).
            for s in &mesh.discrete.springs {
                if !s.dashpot && s.terms.iter().any(|(d, _)| rp_dofs[3..6].contains(d)) {
                    return Err(Error::NotSupported(format!(
                        "rotational spring `{}` on coupled reference point `{rp_name}` with nonlinear geometry in step `{}`",
                        s.name, step.name
                    )));
                }
            }

            let mode = classify_rotation_mode(&format!("coupled reference point `{rp_name}`"), &step.name, &rp_dofs, red)?;

            let mut nodes = Vec::with_capacity(labels.len());
            for label in labels {
                let n = mesh.node(label).ok_or_else(|| Error::Internal(format!("node {label} has no mesh slot")))?;
                let xs = mesh.xyz.get(n).copied().unwrap_or_default();
                let dofs = [mesh.dof(n, DofKind::Ux)?, mesh.dof(n, DofKind::Uy)?, mesh.dof(n, DofKind::Uz)?];
                let lever = [xs[0] - xr[0], xs[1] - xr[1], xs[2] - xr[2]];
                nodes.push(CoupledNode { dofs, lever });
            }
            items.push(FiniteCoupling { rp_dofs, mode, nodes });
        }

        Ok(FiniteCouplings { items })
    }

    /// Hold the rotation of every node in `slots` (layout slots of shell and beam nodes, ascending) in
    /// `SO(3)`.
    pub(crate) fn add_structural_nodes(&mut self, slots: &[usize], mesh: &Mesh, step: &Step, red: &Reduction) -> Result<()> {
        self.items.reserve(slots.len());
        let mut sprung = BTreeMap::new();
        for s in mesh.discrete.springs.iter().filter(|s| !s.dashpot) {
            for (d, _) in &s.terms {
                sprung.entry(*d).or_insert(s.name.as_str());
            }
        }
        for &slot in slots {
            let mut dofs = [0usize; 6];
            for (c, out) in dofs.iter_mut().enumerate() {
                let kind = DofKind::from_direction(c).ok_or_else(|| Error::Internal("direction".into()))?;
                *out = mesh.dof(slot, kind)?;
            }
            let label = mesh.labels.get(slot).copied().unwrap_or_default();
            if let Some(name) = dofs[3..6].iter().find_map(|d| sprung.get(d)) {
                return Err(Error::NotSupported(format!(
                    "rotational spring `{name}` on node {label} of a shell or beam with nonlinear geometry in step `{}`",
                    step.name
                )));
            }
            let mode = classify_rotation_mode(&format!("node {label} of a shell or beam"), &step.name, &dofs, red)?;
            self.items.push(FiniteCoupling { rp_dofs: dofs, mode, nodes: Vec::new() });
        }
        Ok(())
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// Install the coupled rows' pattern in `red` on first use and set the spatial lever arms.
    pub(crate) fn sync_reduction(&self, state: &CouplingState, red: &mut Reduction) {
        if self.items.iter().all(|c| c.nodes.is_empty()) {
            return;
        }
        if !red.kinematic_installed() {
            let pairs: Vec<([usize; 3], [usize; 6])> = self.items.iter().flat_map(|c| c.nodes.iter().map(|n| (n.dofs, c.rp_dofs))).collect();
            red.install_kinematic_couplings(&pairs);
        }
        red.update_kinematic_arms(self.items.iter().zip(&state.rots).flat_map(|(c, q)| c.nodes.iter().map(move |n| apply(q, &n.lever))));
    }

    /// Set prescribed rotation matrices at load factor `lambda` (leaving free rotations untouched).
    pub(crate) fn with_lambda(&self, state: &CouplingState, lambda: f64) -> CouplingState {
        if self.is_empty() {
            return state.clone();
        }
        let mut next = state.clone();
        for (i, c) in self.items.iter().enumerate() {
            if let RotationMode::Prescribed(phi) = c.mode {
                let theta = [lambda * phi[0], lambda * phi[1], lambda * phi[2]];
                if let (Some(r), Some(u)) = (next.rots.get_mut(i), next.unwrapped.get_mut(i)) {
                    *r = exp_so3(theta);
                    *u = theta;
                }
            }
        }
        next
    }

    /// Advance coupling rotations by `s * dq` (spatial incremental spin) and update prescribed
    /// rotations to `lambda`.
    pub(crate) fn advance(&self, state: &CouplingState, red: &Reduction, dq: &[f64], s: f64, lambda: f64) -> CouplingState {
        if self.is_empty() {
            return state.clone();
        }
        let mut next = state.clone();
        for (i, c) in self.items.iter().enumerate() {
            match c.mode {
                RotationMode::Prescribed(phi) => {
                    let theta = [lambda * phi[0], lambda * phi[1], lambda * phi[2]];
                    if let (Some(r), Some(u)) = (next.rots.get_mut(i), next.unwrapped.get_mut(i)) {
                        *r = exp_so3(theta);
                        *u = theta;
                    }
                }
                RotationMode::Free3 | RotationMode::FreeAxis(_) | RotationMode::FreeNormal => {
                    let dtheta: [f64; 3] = std::array::from_fn(|a| s * red.free_dot(c.rp_dofs[3 + a], dq));
                    if let (Some(r), Some(u)) = (next.rots.get_mut(i), next.unwrapped.get_mut(i)) {
                        *r = mul(&exp_so3(dtheta), r);
                        for k in 0..3 {
                            u[k] += dtheta[k];
                        }
                    }
                }
            }
        }
        next
    }

    /// Write the incremental spatial rotation vector between `from` and `to` into the free
    /// equation slice `dq` for convergence and predictor extrapolation.
    pub(crate) fn diff_rotations(&self, from: &CouplingState, to: &CouplingState, red: &Reduction, dq: &mut [f64]) {
        for (i, c) in self.items.iter().enumerate() {
            let (Some(q0), Some(q1)) = (from.rots.get(i), to.rots.get(i)) else { continue };
            match c.mode {
                RotationMode::Prescribed(_) => {}
                RotationMode::Free3 => {
                    let dtheta = log_so3(&mul(q1, &transpose(q0)));
                    for a in 0..3 {
                        if let Some((eq, coeff)) = red.free_row(c.rp_dofs[3 + a]).next()
                            && coeff != 0.0
                            && let Some(slot) = dq.get_mut(eq)
                        {
                            *slot = dtheta[a] / coeff;
                        }
                    }
                }
                RotationMode::FreeAxis(axis) => {
                    let (Some(u0), Some(u1)) = (from.unwrapped.get(i), to.unwrapped.get(i)) else { continue };
                    if let Some((eq, coeff)) = red.free_row(c.rp_dofs[3 + axis]).next()
                        && coeff != 0.0
                        && let Some(slot) = dq.get_mut(eq)
                    {
                        *slot = (u1[axis] - u0[axis]) / coeff;
                    }
                }
                RotationMode::FreeNormal => {
                    let (Some(u0), Some(u1)) = (from.unwrapped.get(i), to.unwrapped.get(i)) else { continue };
                    // Find the single free equation and project the spatial delta onto it.
                    let mut eq_opt = None;
                    let mut denom = 0.0;
                    let mut numer = 0.0;
                    for a in 0..3 {
                        for (eq, coeff) in red.free_row(c.rp_dofs[3 + a]) {
                            eq_opt = Some(eq);
                            denom += coeff * coeff;
                            numer += coeff * (u1[a] - u0[a]);
                        }
                    }
                    if let Some(eq) = eq_opt
                        && denom > 0.0
                        && let Some(slot) = dq.get_mut(eq)
                    {
                        *slot = numer / denom;
                    }
                }
            }
        }
    }

    /// Expand the full displacement vector `u` from free equations `q`, coupling rotations `state`,
    /// and load factor `lambda`: `u_s = u_r + Q_r (X_s − X_r) − (X_s − X_r)`.
    pub(crate) fn expand(&self, state: &CouplingState, red: &Reduction, q: &[f64], lambda: f64) -> Vec<f64> {
        let mut u = red.expand_scaled(q, lambda);
        for (i, c) in self.items.iter().enumerate() {
            let Some(rot) = state.rots.get(i) else { continue };
            let ur = [
                u.get(c.rp_dofs[0]).copied().unwrap_or(0.0),
                u.get(c.rp_dofs[1]).copied().unwrap_or(0.0),
                u.get(c.rp_dofs[2]).copied().unwrap_or(0.0),
            ];
            let reported = match c.mode {
                RotationMode::Free3 => log_so3(rot),
                RotationMode::FreeAxis(_) | RotationMode::FreeNormal | RotationMode::Prescribed(_) => {
                    state.unwrapped.get(i).copied().unwrap_or_default()
                }
            };
            for a in 0..3 {
                if let Some(slot) = u.get_mut(c.rp_dofs[3 + a]) {
                    *slot = reported[a];
                }
            }
            for node in &c.nodes {
                let rs = apply(rot, &node.lever);
                for k in 0..3 {
                    if let Some(slot) = u.get_mut(node.dofs[k]) {
                        *slot = ur[k] + rs[k] - node.lever[k];
                    }
                }
            }
        }
        u
    }

    /// Symmetric coupling geometric stiffness entries (projected to free equations) and any
    /// rank-3 skew blocks `Δ = −½ [m_nodal]×` for `Free3` reference points.
    ///
    /// `out_of_balance` is `f_int − f_ext` over all degrees of freedom and `external` is `f_ext`.
    pub(crate) fn geometric_stiffness(
        &self,
        state: &CouplingState,
        red: &Reduction,
        out_of_balance: &[f64],
        external: &[f64],
    ) -> (Vec<(usize, usize, f64)>, Vec<SkewBlock>) {
        if self.is_empty() {
            return (Vec::new(), Vec::new());
        }
        let mut sym_entries = Vec::new();
        let mut skew_blocks = Vec::new();
        let mut node_blocks = Vec::new();
        let moment = |v: &[f64], c: &FiniteCoupling| [3, 4, 5].map(|a| v.get(c.rp_dofs[a]).copied().unwrap_or(0.0));
        // Distributed loads leave the round-off of the moments that cancel between elements. A part of the tangent left
        // out that is √ε of the rest slows Newton only below half of the digits, which its last iteration doubles.
        let largest = self.items.iter().filter(|c| c.nodes.is_empty()).flat_map(|c| moment(external, c)).fold(0.0f64, |m, v| m.max(v.abs()));
        let negligible = f64::EPSILON.sqrt() * largest;
        for (i, c) in self.items.iter().enumerate() {
            if c.nodes.is_empty() {
                let applied = moment(external, c);
                if matches!(c.mode, RotationMode::Free3) && applied.iter().any(|v| v.abs() > negligible) {
                    // The internal moment: what is out of balance plus what is applied.
                    let g = moment(out_of_balance, c);
                    let half = [0, 1, 2].map(|a| -0.5 * (g[a] + applied[a]));
                    let eqs = [3, 4, 5].map(|a| red.free_row(c.rp_dofs[a]).next().map(|t| t.0));
                    if half.iter().any(|v| *v != 0.0)
                        && let [Some(e0), Some(e1), Some(e2)] = eqs
                    {
                        node_blocks.push(SkewBlock { eqs: [e0, e1, e2], delta: skew(&half), optional: true });
                    }
                }
                continue;
            }
            let Some(rot) = state.rots.get(i) else { continue };
            let mut kg = [[0.0; 3]; 3];
            let mut m_nodal = [0.0; 3];
            for node in &c.nodes {
                let r = apply(rot, &node.lever);
                let g = [
                    out_of_balance.get(node.dofs[0]).copied().unwrap_or(0.0),
                    out_of_balance.get(node.dofs[1]).copied().unwrap_or(0.0),
                    out_of_balance.get(node.dofs[2]).copied().unwrap_or(0.0),
                ];
                let gr = g[0] * r[0] + g[1] * r[1] + g[2] * r[2];
                for a in 0..3 {
                    for b in 0..3 {
                        kg[a][b] += r[a] * g[b] - if a == b { gr } else { 0.0 };
                    }
                }
                m_nodal[0] += r[1] * g[2] - r[2] * g[1];
                m_nodal[1] += r[2] * g[0] - r[0] * g[2];
                m_nodal[2] += r[0] * g[1] - r[1] * g[0];
            }
            // Symmetric part: ½(K_G + K_Gᵀ), projected through `red.free` on `rp_dofs[3..6]`.
            let mut kg_sym = [[0.0; 3]; 3];
            for a in 0..3 {
                for b in 0..3 {
                    kg_sym[a][b] = 0.5 * (kg[a][b] + kg[b][a]);
                }
            }
            for a in 0..3 {
                for (eq_i, ci) in red.free_row(c.rp_dofs[3 + a]) {
                    for b in 0..3 {
                        let kab = kg_sym[a][b];
                        if kab == 0.0 {
                            continue;
                        }
                        for (eq_j, cj) in red.free_row(c.rp_dofs[3 + b]) {
                            sym_entries.push((eq_i, eq_j, ci * kab * cj));
                        }
                    }
                }
            }
            if matches!(c.mode, RotationMode::Free3) && m_nodal.iter().any(|v| *v != 0.0) {
                let eq0 = red.free_row(c.rp_dofs[3]).next().map(|t| t.0);
                let eq1 = red.free_row(c.rp_dofs[4]).next().map(|t| t.0);
                let eq2 = red.free_row(c.rp_dofs[5]).next().map(|t| t.0);
                if let (Some(e0), Some(e1), Some(e2)) = (eq0, eq1, eq2) {
                    let half_m = m_nodal.map(|v| -0.5 * v);
                    skew_blocks.push(SkewBlock { eqs: [e0, e1, e2], delta: skew(&half_m), optional: false });
                }
            }
        }
        skew_blocks.append(&mut node_blocks);
        (sym_entries, skew_blocks)
    }

    /// Compute reactions `T_pᵀ g` plus `FreeNormal` reference-point reaction moments: for a
    /// reference point whose rotation is constrained to a single symmetry-plane normal `n̂`,
    /// `Reduction::reactions_of` only sees `g_rp` and omits the slave lever-arm moments
    /// `Σ r_s × g_s` (whose free rows are absent from `T_p`). We form `g_rp_rot + Σ r_s × g_s`
    /// and project onto the constrained directions `(I − n̂ n̂ᵀ)`.
    pub(crate) fn reactions(&self, state: &CouplingState, red: &Reduction, out_of_balance: &[f64]) -> Vec<f64> {
        let mut out = red.reactions_of(out_of_balance);
        for (i, c) in self.items.iter().enumerate() {
            if !matches!(c.mode, RotationMode::FreeNormal) {
                continue;
            }
            let Some(rot) = state.rots.get(i) else { continue };
            let mut axis = [0.0f64; 3];
            for (a, slot) in axis.iter_mut().enumerate() {
                *slot = red.free_row(c.rp_dofs[3 + a]).next().map_or(0.0, |(_, coeff)| coeff);
            }
            let norm = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
            if !(norm > 0.0 && norm.is_finite()) {
                continue;
            }
            let n_hat = axis.map(|v| v / norm);
            let mut m_total = [0, 1, 2].map(|a| out_of_balance.get(c.rp_dofs[3 + a]).copied().unwrap_or(0.0));
            for node in &c.nodes {
                let r = apply(rot, &node.lever);
                let g = [
                    out_of_balance.get(node.dofs[0]).copied().unwrap_or(0.0),
                    out_of_balance.get(node.dofs[1]).copied().unwrap_or(0.0),
                    out_of_balance.get(node.dofs[2]).copied().unwrap_or(0.0),
                ];
                m_total[0] += r[1] * g[2] - r[2] * g[1];
                m_total[1] += r[2] * g[0] - r[0] * g[2];
                m_total[2] += r[0] * g[1] - r[1] * g[0];
            }
            let proj = m_total[0] * n_hat[0] + m_total[1] * n_hat[1] + m_total[2] * n_hat[2];
            for a in 0..3 {
                if let Some(slot) = out.get_mut(c.rp_dofs[3 + a]) {
                    *slot = m_total[a] - proj * n_hat[a];
                }
            }
        }
        out
    }
}

/// Determine how the rotational DOFs of a coupled reference point or a shell's or beam's node (`owner`) are constrained, rejecting ambiguous
/// partial rotational boundary conditions in finite-rotation mode.
fn classify_rotation_mode(owner: &str, step_name: &str, rp_dofs: &[usize; 6], red: &Reduction) -> Result<RotationMode> {
    let free_eqs: [Vec<(usize, f64)>; 3] = std::array::from_fn(|a| red.free_row(rp_dofs[3 + a]).collect());
    let no_free = [0, 1, 2].map(|a| free_eqs[a].is_empty());
    let vals = [0, 1, 2].map(|a| red.prescribed_motion(rp_dofs[3 + a]));

    if no_free.iter().all(|&f| f) {
        return Ok(RotationMode::Prescribed(vals));
    }

    let mut eqs = BTreeSet::new();
    for row in &free_eqs {
        for &(eq, _) in row {
            eqs.insert(eq);
        }
    }

    if no_free.iter().all(|&f| !f) && eqs.len() == 3 && free_eqs.iter().all(|r| r.len() == 1 && r[0].1 == 1.0) {
        return Ok(RotationMode::Free3);
    }

    // Single-axis free rotation (axis-aligned or inclined symmetry plane where 0, 1, or 2
    // components of the normal vanish, provided nothing is prescribed about it: a rotation tied to
    // the free one with an offset would start off the axis the free one turns about.
    let fixed_zero = vals.iter().all(|v| *v == 0.0);
    if fixed_zero && eqs.len() == 1 {
        let fixed_count = no_free.iter().filter(|f| **f).count();
        if fixed_count == 2
            && let Some(axis) = (0..3).find(|&a| !no_free[a])
            && free_eqs[axis].len() == 1
            && free_eqs[axis][0].1 == 1.0
        {
            return Ok(RotationMode::FreeAxis(axis));
        }
        return Ok(RotationMode::FreeNormal);
    }

    Err(Error::NotSupported(format!(
        "partial rotational constraint on {owner} with nonlinear geometry in step `{step_name}` (rotations must be all free, all prescribed, or constrained to a single fixed axis)"
    )))
}

/// Refuse a Woodbury correction of order `k` on `neq` equations whose workspace does not fit beside
/// the factor in `max_bytes`, or whose dense inversion costs more than the `k` solves it follows.
///
/// Peak workspace, in doubles: `k` solved columns of length `neq`, plus `4k²` in `invert_dense` (the
/// matrix, its `k × 2k` augmented copy and the inverse). The inversion is `2k³` flops against the
/// `k` triangular solves' `4·k·entries`, so `k² ≤ 2·entries`.
fn check_workspace(k: usize, neq: usize, factor_entries: usize, max_bytes: usize) -> Result<()> {
    const DOUBLE: usize = std::mem::size_of::<f64>();
    let needed = k.saturating_mul(neq).saturating_add(k.saturating_mul(k).saturating_mul(4)).saturating_mul(DOUBLE);
    let available = max_bytes.saturating_sub(factor_entries.saturating_mul(DOUBLE));
    if needed > available {
        return Err(Error::Limit(format!(
            "the finite-rotation coupling workspace needs {} (the factor budget leaves {} beside the factor): too many free-rotation reference points ({}) for {neq} equations",
            gigabytes(needed),
            gigabytes(available),
            k / 3
        )));
    }
    if k.saturating_mul(k) > factor_entries.saturating_mul(2) {
        return Err(Error::Limit(format!(
            "the finite-rotation coupling dense inversion of order {k} (from {} free-rotation reference points) costs more than its {k} solves of a {factor_entries}-entry factor",
            k / 3
        )));
    }
    Ok(())
}

impl TangentPrep {
    /// Prepare Woodbury skew correction for `(K_sym + E Δ Eᵀ) x = b` from the factored symmetric
    /// matrix `factor` and any rank-3 skew blocks `skew_blocks`. Returns `None` if
    /// `I + Δ (Eᵀ K_sym⁻¹ E)` is singular (caller should treat as a singular-tangent cutback),
    /// or `Error::Limit` if the dense workspace exceeds `max_bytes`; of the optional
    /// blocks the largest that fit are kept.
    pub(crate) fn new(factor: &Symmetric, neq: usize, skew_blocks: &[SkewBlock], max_bytes: usize) -> Result<Option<TangentPrep>> {
        let required = skew_blocks.iter().filter(|b| !b.optional).count();
        let fits = |m: &usize| check_workspace(m.saturating_mul(3), neq, factor.entries(), max_bytes).is_ok();
        let kept = (required..=skew_blocks.len()).rev().find(fits).unwrap_or(required);
        let left_out = skew_blocks.len() - kept;
        // The required blocks, then the largest of the others (the first of equal ones).
        let size = |b: &SkewBlock| if b.optional { b.delta.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs())) } else { f64::INFINITY };
        let mut skew_blocks: Vec<&SkewBlock> = skew_blocks.iter().collect();
        if left_out > 0 {
            skew_blocks.sort_by(|a, b| size(b).total_cmp(&size(a)));
            skew_blocks.truncate(kept);
        }
        if skew_blocks.is_empty() {
            return Ok(Some(TangentPrep { cols_eq: Vec::new(), y_cols: Vec::new(), deltas: Vec::new(), m_inv: Vec::new(), left_out }));
        }
        let m = skew_blocks.len();
        let k = 3 * m;
        check_workspace(k, neq, factor.entries(), max_bytes)?;
        let mut cols_eq = Vec::with_capacity(k);
        let mut deltas = Vec::with_capacity(m);
        for sb in skew_blocks {
            cols_eq.extend_from_slice(&sb.eqs);
            deltas.push(sb.delta);
        }
        let mut y_cols: Vec<Vec<f64>> = Vec::new();
        y_cols.try_reserve_exact(k).map_err(|_| Error::Limit("cannot allocate finite-rotation coupling tangent workspace".into()))?;
        for _ in 0..k {
            let mut col = Vec::new();
            col.try_reserve_exact(neq).map_err(|_| Error::Limit("cannot allocate finite-rotation coupling tangent workspace".into()))?;
            col.resize(neq, 0.0);
            y_cols.push(col);
        }
        for (col, &eq) in cols_eq.iter().enumerate() {
            if let Some(v) = y_cols.get_mut(col).and_then(|c| c.get_mut(eq)) {
                *v = 1.0;
            }
        }
        {
            let mut slices: Vec<&mut [f64]> = y_cols.iter_mut().map(Vec::as_mut_slice).collect();
            factor.solve_many(&mut slices)?;
        }
        // Build M = I + Δ (Eᵀ Y) of size k × k.
        let mut mat: Vec<f64> = Vec::new();
        mat.try_reserve_exact(k.saturating_mul(k)).map_err(|_| Error::Limit("cannot allocate finite-rotation coupling tangent workspace".into()))?;
        mat.resize(k * k, 0.0);
        for i in 0..k {
            mat[i * k + i] = 1.0;
        }
        for (block_idx, delta) in deltas.iter().enumerate() {
            let row0 = 3 * block_idx;
            for local_r in 0..3 {
                let r = row0 + local_r;
                for c in 0..k {
                    let mut sum = 0.0;
                    for local_t in 0..3 {
                        let eq_t = cols_eq[row0 + local_t];
                        let y_tc = y_cols[c].get(eq_t).copied().unwrap_or(0.0);
                        sum += delta[local_r][local_t] * y_tc;
                    }
                    mat[r * k + c] += sum;
                }
            }
        }
        let Some(m_inv) = invert_dense(&mat, k)? else {
            return Ok(None);
        };
        Ok(Some(TangentPrep { cols_eq, y_cols, deltas, m_inv, left_out }))
    }

    /// Solve `(K_sym + E Δ Eᵀ) x = b` in place.
    pub(crate) fn solve(&self, factor: &Symmetric, b: &mut [f64]) -> Result<()> {
        factor.solve(b)?;
        if self.y_cols.is_empty() {
            return Ok(());
        }
        let k = self.cols_eq.len();
        let mut z = vec![0.0; k];
        for (block_idx, delta) in self.deltas.iter().enumerate() {
            let row0 = 3 * block_idx;
            let et_y = [0, 1, 2].map(|t| b.get(self.cols_eq[row0 + t]).copied().unwrap_or(0.0));
            for r in 0..3 {
                z[row0 + r] = delta[r][0] * et_y[0] + delta[r][1] * et_y[1] + delta[r][2] * et_y[2];
            }
        }
        let mut w = vec![0.0; k];
        for i in 0..k {
            let mut sum = 0.0;
            for j in 0..k {
                sum += self.m_inv[i * k + j] * z[j];
            }
            w[i] = sum;
        }
        for (col, wi) in self.y_cols.iter().zip(&w) {
            if *wi == 0.0 {
                continue;
            }
            for (bi, yi) in b.iter_mut().zip(col) {
                *bi -= wi * yi;
            }
        }
        Ok(())
    }
}

/// Invert a small `k × k` row-major dense matrix (uses `inverse3` for `k == 3`, Gauss–Jordan with
/// partial pivoting otherwise); returns `Ok(None)` if singular or non-finite.
fn invert_dense(a: &[f64], k: usize) -> Result<Option<Vec<f64>>> {
    if k == 3 {
        let m = [[a[0], a[1], a[2]], [a[3], a[4], a[5]], [a[6], a[7], a[8]]];
        let Some((inv, _)) = inverse3(&m) else {
            return Ok(None);
        };
        let out: Vec<f64> = inv.into_iter().flatten().collect();
        return Ok(out.iter().all(|v| v.is_finite()).then_some(out));
    }
    let mut aug: Vec<f64> = Vec::new();
    aug.try_reserve_exact(k.saturating_mul(2 * k)).map_err(|_| Error::Limit("cannot allocate finite-rotation coupling tangent workspace".into()))?;
    aug.resize(k * 2 * k, 0.0);
    let w = 2 * k;
    for i in 0..k {
        for j in 0..k {
            aug[i * w + j] = a[i * k + j];
        }
        aug[i * w + k + i] = 1.0;
    }
    for col in 0..k {
        let (mut pivot_row, mut best) = (col, 0.0f64);
        for row in col..k {
            let v = aug[row * w + col].abs();
            if v > best {
                best = v;
                pivot_row = row;
            }
        }
        if !(best > 0.0 && best.is_finite()) {
            return Ok(None);
        }
        if pivot_row != col {
            for j in 0..w {
                aug.swap(col * w + j, pivot_row * w + j);
            }
        }
        let inv_p = 1.0 / aug[col * w + col];
        for j in col..w {
            aug[col * w + j] *= inv_p;
        }
        for row in 0..k {
            if row == col {
                continue;
            }
            let factor = aug[row * w + col];
            if factor == 0.0 {
                continue;
            }
            for j in col..w {
                aug[row * w + j] -= factor * aug[col * w + j];
            }
        }
    }
    let mut out = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let v = aug[i * w + k + j];
            if !v.is_finite() {
                return Ok(None);
            }
            out.push(v);
        }
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{Setup, pattern, reduction};
    use crate::cholesky::UpperColumns;
    use crate::ldlt::Kind;
    use crate::sparse::Csr;
    use fieldcraft_model::{
        Coupling, CouplingKind, Dofs, Elastic, ElementKind, Formulation, Material, NonlinearStatic, Procedure, ReferencePoint, Section, SectionKind,
        Set, Step,
    };

    #[test]
    fn ordered_so3_advance_is_non_commutative_and_matches_exact_product() {
        let mut model = Model::default();
        for (lbl, xyz) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [1.0, 1.0, 0.0]),
            (4, [0.0, 1.0, 0.0]),
            (5, [0.0, 0.0, 1.0]),
            (6, [1.0, 0.0, 1.0]),
            (7, [1.0, 1.0, 1.0]),
            (8, [0.0, 1.0, 1.0]),
        ] {
            model.set_node(lbl, xyz).unwrap();
        }
        model.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        model.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        model.add_set("face", Set { nodes: vec![2, 3, 6, 7], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1e6, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "Sec",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        let xr = [2.0, 0.5, 0.5];
        model.add_reference_point("RP", ReferencePoint { xyz: xr, label: 0 }).unwrap();
        model
            .add_coupling("c", Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        let step = Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: true, ..NonlinearStatic::default() }));
        model.add_step(step, None).unwrap();

        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, usize::MAX).unwrap();
        let step_ref = model.step("Step").unwrap();
        let setup = Setup { model: &model, resolved: &resolved, mesh: &mesh, step: step_ref, sector: None };
        let graph = pattern(&mesh);
        let red =
            reduction(&setup, true, &graph, crate::constraints::Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 }, &mut Vec::new())
                .unwrap();
        let couplings = FiniteCouplings::new(&model, &resolved, &mesh, step_ref, &red, true).unwrap();
        let state0 = CouplingState::identity(couplings.items.len());
        let neq = red.neq();

        let dy = [0.0, 0.9, 0.0];
        let dz = [0.0, 0.0, 0.9];
        let mut dq_y = vec![0.0; neq];
        let mut dq_z = vec![0.0; neq];
        for a in 0..3 {
            let eq = red.free_row(couplings.items[0].rp_dofs[3 + a]).next().unwrap().0;
            dq_y[eq] = dy[a];
            dq_z[eq] = dz[a];
        }

        let s_yz = couplings.advance(&couplings.advance(&state0, &red, &dq_y, 1.0, 1.0), &red, &dq_z, 1.0, 1.0);
        let s_zy = couplings.advance(&couplings.advance(&state0, &red, &dq_z, 1.0, 1.0), &red, &dq_y, 1.0, 1.0);
        let expect_yz = mul(&exp_so3(dz), &exp_so3(dy));
        let expect_zy = mul(&exp_so3(dy), &exp_so3(dz));
        let err_yz = s_yz.rots[0].iter().flatten().zip(expect_yz.iter().flatten()).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let err_zy = s_zy.rots[0].iter().flatten().zip(expect_zy.iter().flatten()).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let cross_diff = s_yz.rots[0].iter().flatten().zip(s_zy.rots[0].iter().flatten()).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err_yz < 1e-14, "Y-then-Z mismatch {err_yz}");
        assert!(err_zy < 1e-14, "Z-then-Y mismatch {err_zy}");
        assert!(cross_diff > 0.3, "expected distinct ordered rotations, diff={cross_diff}");
    }

    #[test]
    fn tangent_prep_enforces_workspace_limit_and_setup_refuses_slave_rotations() {
        let csr = Csr { n: 3, ptr: vec![0, 1, 2, 3], idx: vec![0, 1, 2], val: vec![1.0, 1.0, 1.0] };
        let sym = Symmetric::new(&UpperColumns::from_symmetric(&csr), 100, Kind::Definite).unwrap();
        let sb = SkewBlock { eqs: [0, 1, 2], delta: IDENTITY, optional: false };
        let err = TangentPrep::new(&sym, 10, &[sb], 32).err().unwrap();
        assert!(matches!(err, Error::Limit(_)), "expected Error::Limit, got {err:?}");
        let message = |r: Result<()>| match r {
            Err(Error::Limit(m)) => m,
            other => format!("not a limit error: {other:?}"),
        };
        // Memory: k = 3, 10 equations need 3·10 + 4·9 = 66 doubles, counted beside the factor's 100 entries.
        assert!(check_workspace(3, 10, 100, (66 + 100) * 8).is_ok());
        assert!(message(check_workspace(3, 10, 100, (66 + 100) * 8 - 8)).contains("workspace needs"));
        // 1000 free-rotation points on 1e5 equations (2.7 GB of workspace) beside a 1e8-entry factor
        // (0.8 GB) overrun the default 3.2 GB cap through memory, not through the work bound.
        let default_bytes = crate::Limits::MAX_FACTOR_ENTRIES * 8;
        assert!(message(check_workspace(3000, 100_000, 100_000_000, default_bytes)).contains("workspace needs"));
        // Work: plenty of memory, but k² = 36 > 2·6 entries.
        assert!(message(check_workspace(6, 6, 6, usize::MAX)).contains("dense inversion"));
        assert!(check_workspace(6, 6, 18, usize::MAX).is_ok());
        assert!(TangentPrep::new(&sym, 3, &[sb], usize::MAX).is_err(), "k² = 9 > 2·3 entries");
        // A shell node's block is left out instead, and never spares a reference point's its check.
        let node = SkewBlock { optional: true, ..sb };
        let without = TangentPrep::new(&sym, 3, &[node, node], usize::MAX).unwrap().unwrap();
        assert!(without.cols_eq.is_empty() && without.left_out == 2);
        assert!(TangentPrep::new(&sym, 3, &[sb, node], usize::MAX).is_err());
        // Room for one block (k² = 9 ≤ 2·9 < 36): the reference point's before any node's, else the larger node's.
        let csr = Csr { n: 9, ptr: (0..=9).collect(), idx: (0..9).collect(), val: vec![1.0; 9] };
        let nine = Symmetric::new(&UpperColumns::from_symmetric(&csr), 100, Kind::Definite).unwrap();
        let of = |first: usize, size: f64, optional| SkewBlock { eqs: [first, first + 1, first + 2], delta: skew(&[size, 0.0, 0.0]), optional };
        for (blocks, kept) in [([of(0, 1.0, true), of(3, 2.0, true)], [3, 4, 5]), ([of(0, 9.0, true), of(6, 1.0, false)], [6, 7, 8])] {
            let prep = TangentPrep::new(&nine, 9, &blocks, usize::MAX).unwrap().unwrap();
            assert_eq!((prep.cols_eq, prep.left_out), (kept.to_vec(), 1));
        }

        // Shell node carries rotational DOFs: coupling DOFs 4..=6 under nonlinear_geometry is refused explicitly.
        let mut model = Model::default();
        for (lbl, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [1.0, 1.0, 0.0]), (4, [0.0, 1.0, 0.0])] {
            model.set_node(lbl, xyz).unwrap();
        }
        model.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        model.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        model.add_set("edge", Set { nodes: vec![2, 3], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1e6, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "Sec",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_reference_point("RP", ReferencePoint { xyz: [1.0, 0.5, 0.0], label: 0 }).unwrap();
        model
            .add_coupling("c", Coupling { reference_point: "RP".into(), set: "edge".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        let step = Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: true, ..NonlinearStatic::default() }));
        model.add_step(step, None).unwrap();
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, usize::MAX).unwrap();
        let step_ref = model.step("Step").unwrap();
        let setup = Setup { model: &model, resolved: &resolved, mesh: &mesh, step: step_ref, sector: None };
        let graph = pattern(&mesh);
        let red =
            reduction(&setup, true, &graph, crate::constraints::Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 }, &mut Vec::new())
                .unwrap();
        let err = FiniteCouplings::new(&model, &resolved, &mesh, step_ref, &red, true).unwrap_err();
        assert!(matches!(err, Error::NotSupported(_)), "expected NotSupported, got {err:?}");
        assert!(err.to_string().contains("rotational DOFs"), "{err}");
    }
}
