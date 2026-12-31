//! How much deflection a linear static solve loses to its linear tetrahedra: a bound from the
//! solution itself, without solving the finer model.
//!
//! The straight-sided tet10 holds every displacement of the tet4 and, on each edge ab, a bubble
//! 4 λₐ λ_b that vanishes at the nodes (the hierarchical basis: O. C.
//! Zienkiewicz, J. P. de S. R. Gago, D. W. Kelly, *The hierarchical concept in finite element
//! analysis*, Computers & Structures 16:53–65, 1983). At the solution u of K u = f the bubbles w
//! see the residual g = f_w − K_wu u, with f_w the loads' own share on them. Among the
//! displacements s u + t w the potential energy is least where the loads do the work
//!
//! W' = Fᵀ A⁻¹ F, F = (W, P), A = [[W, P − G], [P − G, G]],
//!
//! with W = fᵀ u, P = f_wᵀ w and G = gᵀ w = wᵀ K_ww w, whatever w is, so the second-order mesh under
//! the same loads does at least that much (W / (1 − G / W) when the bubbles carry no load). With
//! prescribed motion instead of loads, u + w is a trial displacement and the reactions do at most
//! the work W − G. The best w solves K_ww w = g. Conjugate gradients on it, preconditioned by each
//! edge's own block, raise G at every step (for their iterates gᵀ w = wᵀ K_ww w), so any step may be
//! the last.
//!
//! The loads' share is taken where it is simple and left out with its bubble elsewhere: a body force
//! b(x) that is linear in the element puts V/30 (Σ_c b_c + bₐ + b_b) on the bubble of ab, with b_c its
//! values at the corners (∫ λₐ λ_b λ_c dV = V/120, twice that with one index repeated). A load on a
//! face acts on the bubbles of that face's edges alone, whose ends it loads too, so edges with a load
//! at both ends have none.
//!
//! The bubbles of an edge are also left out where they could break something the model holds: along a
//! direction that is free at neither of its ends, on an edge with one end in a tie, coupling or
//! inclined support and the other in one too or held in any direction, and on an edge that another
//! kind of element shares. Leaving them out only lowers the bound.
//!
//! The products with K_ww need no matrices. With the constant gradients gₐ of λₐ, the bubbles w
//! have the gradient Σₐ λₐ Gₐ, Gₐ = 4 Σ_b w_ab ⊗ g_b, so the stress is Σₐ λₐ Sₐ with Sₐ = D : Gₐ,
//! and with ∫ λₐ λ_b dV = V (1 + δₐ_b) / 20 the force on the bubble of ab is
//! V/5 ((S + Sₐ) g_b + (S + S_b) gₐ), S = Σ Sₐ.

use fieldcraft_fem::dense::inverse3;
use fieldcraft_fem::element::Formulation;
use fieldcraft_model::{ElementKind, Load, Step, centrifugal_acceleration};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, ROUND, Setup};
use crate::constraints::Reduction;
use crate::sparse::Csr;
use crate::system::{Elem, loads};
use crate::{Error, Result};

/// Conjugate-gradient steps at most. Every iterate gives a bound that holds, only a lower one when it stops early,
/// so stopping at the cap is not reported: the warning says "at least" either way. A choice of cost, as [`SETTLED`]
/// is: the number is given in whole percent.
const STEPS: usize = 40;

/// The steps stop when one raises the bound by less than this part of it.
const SETTLED: f64 = 1e-3; // unit-factors: a share of the bound

type Vec3 = [f64; 3];

/// A symmetric stress in the order xx, yy, zz, xy, xz, yz.
type Stress = [f64; 6];

/// A tetrahedron's edges as pairs of its corners.
const EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

/// A tetrahedron with straight sides: its edges' places in the list of them, the gradients of its
/// volume coordinates and its volume.
struct Tet<'a> {
    element: &'a Elem,
    edges: [usize; 6],
    gradients: [Vec3; 4],
    volume: f64,
}

impl Tet<'_> {
    /// D : (w ⊗ g), the stress of the displacement gradient w ⊗ g.
    fn stress(&self, gradient: &[Vec3; 3]) -> Stress {
        let h = gradient;
        let strain = [h[0][0], h[1][1], h[2][2], h[0][1] + h[1][0], h[0][2] + h[2][0], h[1][2] + h[2][1]];
        self.element.d.map(|row| row.iter().zip(&strain).map(|(d, e)| d * e).sum())
    }

    /// The forces on the six bubbles of the bubble displacements `w`.
    fn forces(&self, w: &[Vec3; 6]) -> [Vec3; 6] {
        let mut gradients = [[[0.0; 3]; 3]; 4];
        for (w, [a, b]) in w.iter().zip(EDGES) {
            for (at, along) in [(a, self.gradients[b]), (b, self.gradients[a])] {
                for r in 0..3 {
                    for c in 0..3 {
                        gradients[at][r][c] += 4.0 * w[r] * along[c];
                    }
                }
            }
        }
        let stress = gradients.map(|g| self.stress(&g));
        let total: Stress = std::array::from_fn(|k| stress.iter().map(|s| s[k]).sum());
        EDGES.map(|[a, b]| self.pair(&add(&total, &stress[a]), &add(&total, &stress[b]), a, b, self.volume / 5.0))
    }

    /// `scale` (P g_b + Q gₐ).
    fn pair(&self, p: &Stress, q: &Stress, a: usize, b: usize, scale: f64) -> Vec3 {
        let (p, q) = (times(p, &self.gradients[b]), times(q, &self.gradients[a]));
        std::array::from_fn(|c| scale * (p[c] + q[c]))
    }

    /// The bubble of edge `e` on itself: its 3 × 3 block of K_ww.
    fn block(&self, e: usize) -> [Vec3; 3] {
        let mut out = [[0.0; 3]; 3];
        for c in 0..3 {
            let mut w = [[0.0; 3]; 6];
            w[e][c] = 1.0;
            let force = self.forces(&w)[e];
            for r in 0..3 {
                out[r][c] = force[r];
            }
        }
        out
    }
}

fn add(a: &Stress, b: &Stress) -> Stress {
    std::array::from_fn(|k| a[k] + b[k])
}

/// A stress times a vector.
fn times(s: &Stress, v: &Vec3) -> Vec3 {
    [s[0] * v[0] + s[3] * v[1] + s[4] * v[2], s[3] * v[0] + s[1] * v[1] + s[5] * v[2], s[4] * v[0] + s[5] * v[1] + s[2] * v[2]]
}

/// A body load of the step and the elements it acts on (`None`: all of them).
struct BodyLoad<'a> {
    load: &'a Load,
    elements: Option<&'a [u32]>,
}

/// The step's body loads, in name order.
fn body_loads<'a>(setup: &Setup<'a>) -> Vec<BodyLoad<'a>> {
    let elements = |set: &str| setup.resolved.sets.get(set).map(|s| s.elements.as_slice()).unwrap_or_default();
    let of = |load: &'a Load| match load {
        Load::Gravity { set, .. } | Load::Centrifugal { set, .. } => Some(BodyLoad { load, elements: set.as_deref().map(elements) }),
        Load::BodyForce { set, .. } => Some(BodyLoad { load, elements: Some(elements(set)) }),
        _ => None,
    };
    setup.step.loads.iter().filter_map(|name| setup.model.load(name).and_then(of)).collect()
}

/// The forces per volume of `loads` at the corners of tetrahedron `e`.
fn body_forces(loads: &[BodyLoad<'_>], e: &Elem) -> Result<[Vec3; 4]> {
    let mut out = [[0.0; 3]; 4];
    let density = || e.density.ok_or_else(|| Error::Invalid(format!("element {} has no density", e.label)));
    for BodyLoad { load, .. } in loads.iter().filter(|b| b.elements.is_none_or(|set| set.binary_search(&e.label).is_ok())) {
        let at: [Vec3; 4] = match load {
            Load::Gravity { acceleration, .. } => {
                let rho = density()?;
                [acceleration.map(|a| rho * a); 4]
            }
            Load::BodyForce { vector, .. } => [*vector; 4],
            Load::Centrifugal { angular_velocity, point, axis, .. } => {
                let rho = density()?;
                std::array::from_fn(|c| {
                    let x = e.xyz.get(c).copied().unwrap_or_default();
                    centrifugal_acceleration(*angular_velocity, *point, *axis, x).map(|a| rho * a)
                })
            }
            _ => continue,
        };
        for (o, b) in out.iter_mut().zip(at) {
            for c in 0..3 {
                o[c] += b[c];
            }
        }
    }
    Ok(out)
}

/// How much more work, as a part of what they do, the loads `f` would do at least with
/// second-order tetrahedra (see the module documentation), or with prescribed motion how much the
/// reactions' work is too large; 0 without any linear tetrahedra. `k` and `u` are the solved system.
pub(crate) fn lost_part(setup: &Setup<'_>, red: &Reduction, k: &Csr, f: &[f64], u: &[f64]) -> Result<f64> {
    let mesh = setup.mesh;
    let linear = |e: &Elem| e.kind == ElementKind::Tet4 && e.formulation == Formulation::Full;
    if !mesh.elements.iter().any(linear) {
        return Ok(0.0);
    }
    let Some(work) = crate::analysis::strain_work(k, u) else { return Ok(0.0) };
    // The nodes that loads other than body forces act on.
    let is_body = |name: &String| matches!(setup.model.load(name), Some(Load::Gravity { .. } | Load::BodyForce { .. } | Load::Centrifugal { .. }));
    let bodies = body_loads(setup);
    let surface = if !bodies.is_empty() {
        let rest = Step { loads: setup.step.loads.iter().filter(|name| !is_body(name)).cloned().collect(), ..setup.step.clone() };
        loads(setup.model, setup.resolved, mesh, &rest, &red.active)?
    } else {
        f.to_vec()
    };
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let ends = |kind: ElementKind, nodes: &[usize], out: &mut Vec<(usize, usize)>| {
        for edge in kind.edges() {
            if let [a, b, ..] = **edge
                && let (Some(a), Some(b)) = (nodes.get(a), nodes.get(b))
            {
                out.push(key(*a, *b));
            }
        }
    };
    let (mut edges, mut shared) = (Vec::new(), Vec::new());
    for e in &mesh.elements {
        ends(e.kind, &e.nodes, if linear(e) { &mut edges } else { &mut shared });
    }
    mesh.structural.iter().for_each(|s| ends(s.kind, &s.nodes, &mut shared));
    mesh.trusses.iter().for_each(|t| ends(t.kind, &t.nodes, &mut shared));
    for list in [&mut edges, &mut shared] {
        list.sort_unstable();
        list.dedup();
    }
    // What each edge's bubbles may do.
    let mut free = vec![false; u.len()];
    for dof in &red.eq_dof {
        if let Some(f) = free.get_mut(*dof) {
            *f = true;
        }
    }
    // The degrees of freedom that follow others, and those they follow.
    let mut tied = vec![false; u.len()];
    for dof in (0..u.len()).filter(|dof| !free.get(*dof).copied().unwrap_or(false)) {
        for (eq, _) in red.free_row(dof) {
            for d in [Some(dof), red.eq_dof.get(eq).copied()].into_iter().flatten() {
                if let Some(t) = tied.get_mut(d) {
                    *t = true;
                }
            }
        }
    }
    let kinds = mesh.translation_kinds();
    let dofs = |slot: usize| -> Result<[usize; 3]> {
        let mut out = [0; 3];
        for (o, kind) in out.iter_mut().zip(kinds.iter()) {
            *o = mesh.dof(slot, kind)?;
        }
        Ok(out)
    };
    let open: Vec<[bool; 3]> = edges
        .iter()
        .map(|(a, b)| {
            if shared.binary_search(&(*a, *b)).is_ok() {
                return Ok([false; 3]);
            }
            // Per end: the free directions, whether it takes part in a constraint, and whether a load
            // other than a body force acts there.
            let state = |slot: usize| -> Result<([bool; 3], bool, bool)> {
                let dofs = dofs(slot)?;
                let is = |list: &[bool], dof: usize| list.get(dof).copied().unwrap_or(false);
                let loaded = dofs.iter().any(|dof| surface.get(*dof).is_some_and(|f| *f != 0.0));
                Ok((dofs.map(|dof| is(&free, dof)), dofs.iter().any(|dof| is(&tied, *dof)), loaded))
            };
            let ((oa, ta, la), (ob, tb, lb)) = (state(*a)?, state(*b)?);
            let held = |open: [bool; 3]| open.contains(&false);
            let closed = (la && lb) || (ta && (tb || held(ob))) || (tb && held(oa));
            Ok(if closed { [false; 3] } else { std::array::from_fn(|c| oa[c] || ob[c]) })
        })
        .collect::<Result<_>>()?;
    let tets = mesh
        .elements
        .iter()
        .filter(|e| linear(e))
        .map(|element| {
            let bad = || Error::Internal(format!("element {} is not a tetrahedron", element.label));
            let ([p0, p1, p2, p3], &[n0, n1, n2, n3]) = (&element.xyz[..], &element.nodes[..]) else { return Err(bad()) };
            let nodes = [n0, n1, n2, n3];
            let j: [Vec3; 3] = [p1, p2, p3].map(|p| std::array::from_fn(|c| p[c] - p0[c]));
            // The rows of J are the edges from corner 1, so the columns of J⁻¹ are ∇λ₂, ∇λ₃, ∇λ₄.
            let (inverse, det) = inverse3(&j).ok_or_else(bad)?;
            let g: [Vec3; 3] = std::array::from_fn(|a| std::array::from_fn(|c| inverse[c][a]));
            let mut own = [0; 6];
            for (o, [a, b]) in own.iter_mut().zip(EDGES) {
                *o = edges.binary_search(&key(nodes[a], nodes[b])).map_err(|_| bad())?;
            }
            let first = std::array::from_fn(|c| -(g[0][c] + g[1][c] + g[2][c]));
            Ok(Tet { element, edges: own, gradients: [first, g[0], g[1], g[2]], volume: det.abs() / 6.0 })
        })
        .collect::<Result<Vec<_>>>()?;
    // g, the loads' share f_w, and each edge's own block of K_ww.
    let mut g = vec![[0.0; 3]; edges.len()];
    let mut own_load = vec![[0.0; 3]; edges.len()];
    let mut blocks = vec![[[0.0; 3]; 3]; edges.len()];
    sweep(
        &tets,
        |t| {
            let mut gradient = [[0.0; 3]; 3];
            for (slot, along) in t.element.nodes.iter().zip(&t.gradients) {
                for (row, dof) in gradient.iter_mut().zip(dofs(*slot)?) {
                    let ui = u.get(dof).copied().unwrap_or(0.0);
                    for c in 0..3 {
                        row[c] += ui * along[c];
                    }
                }
            }
            // The constant stress σ on ∇(4 λₐ λ_b), whose integral is V (gₐ + g_b).
            let stress = t.stress(&gradient);
            let body = body_forces(&bodies, t.element)?;
            Ok(std::array::from_fn(|e| {
                let [a, b] = EDGES[e];
                let load = std::array::from_fn(|c| t.volume / 30.0 * (body.iter().map(|b| b[c]).sum::<f64>() + body[a][c] + body[b][c]));
                (t.pair(&stress, &stress, a, b, -t.volume), load, t.block(e))
            }))
        },
        |edge, (force, load, block): (Vec3, Vec3, [Vec3; 3])| {
            if let (Some(g), Some(own), Some(b)) = (g.get_mut(edge), own_load.get_mut(edge), blocks.get_mut(edge)) {
                for r in 0..3 {
                    g[r] += force[r] + load[r];
                    own[r] += load[r];
                    for c in 0..3 {
                        b[r][c] += block[r][c];
                    }
                }
            }
        },
    )?;
    for (((g, own), b), open) in g.iter_mut().zip(&mut own_load).zip(&mut blocks).zip(&open) {
        for r in 0..3 {
            if !open[r] {
                g[r] = 0.0;
                own[r] = 0.0;
                for c in 0..3 {
                    b[r][c] = 0.0;
                    b[c][r] = 0.0;
                }
                b[r][r] = 1.0;
            }
        }
        *b = inverse3(b).map_or([[0.0; 3]; 3], |(inverse, _)| inverse);
    }
    let dot = |a: &[Vec3], b: &[Vec3]| -> f64 { a.iter().zip(b).map(|(a, b)| a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).sum() };
    let precondition = |r: &[Vec3]| -> Vec<Vec3> {
        r.iter().zip(&blocks).map(|(r, b)| std::array::from_fn(|i| b[i][0] * r[0] + b[i][1] * r[1] + b[i][2] * r[2])).collect()
    };
    // G = gᵀ w and P = f_wᵀ w of the iterate.
    let (mut r, mut gain, mut share) = (g, 0.0, 0.0);
    let mut p = precondition(&r);
    let mut rz = dot(&r, &p);
    for _ in 0..STEPS {
        fieldcraft_model::progress::check()?;
        let mut kp = vec![[0.0; 3]; edges.len()];
        sweep(
            &tets,
            |t| Ok(t.forces(&t.edges.map(|e| p.get(e).copied().unwrap_or_default()))),
            |edge, force: Vec3| {
                if let (Some(x), Some(open)) = (kp.get_mut(edge), open.get(edge)) {
                    for c in (0..3).filter(|c| open[*c]) {
                        x[c] += force[c];
                    }
                }
            },
        )?;
        let pkp = dot(&p, &kp);
        if !(rz > 0.0 && pkp > 0.0) {
            break;
        }
        // The step α = rᵀz / pᵀK p raises gᵀ w by α rᵀz.
        let alpha = rz / pkp;
        gain += alpha * rz;
        share += alpha * dot(&own_load, &p);
        if alpha * rz < SETTLED * gain {
            break;
        }
        for (r, kp) in r.iter_mut().zip(&kp) {
            for c in 0..3 {
                r[c] -= alpha * kp[c];
            }
        }
        let z = precondition(&r);
        let next = dot(&r, &z);
        let beta = next / rz;
        rz = next;
        for (p, z) in p.iter_mut().zip(&z) {
            for c in 0..3 {
                p[c] = z[c] + beta * p[c];
            }
        }
    }
    if share == 0.0 {
        return Ok(if gain < work { gain / (work - gain) } else { 0.0 });
    }
    let cross = share - gain;
    let determinant = work * gain - cross * cross;
    let least = (work * work * gain - 2.0 * work * share * cross + share * share * work) / determinant;
    Ok(if determinant > 0.0 && least.is_finite() { least / work - 1.0 } else { 0.0 })
}

/// Every tetrahedron's `own` values, one per edge, computed in parallel and given to `add` in
/// element order, so the sums do not depend on the threads.
fn sweep<T: Send>(tets: &[Tet<'_>], own: impl Fn(&Tet<'_>) -> Result<[T; 6]> + Sync, mut add: impl FnMut(usize, T)) -> Result<()> {
    for round in parallel::blocks(tets.len(), ROUND) {
        let round = tets.get(round).unwrap_or_default();
        let parts = parallel::map_grained(round.len(), GRAIN, |i| round.get(i).map(&own));
        for (t, part) in round.iter().zip(parts) {
            let part = part.ok_or_else(|| Error::Internal("element index".into()))??;
            for (edge, value) in t.edges.iter().zip(part) {
                add(*edge, value);
            }
        }
    }
    Ok(())
}
