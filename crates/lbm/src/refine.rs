//! Refined levels: the flows of a refined domain advanced together.
//!
//! Each level is a [`Flow`] on its own grid, twice as fine as the level below. A finer level's two ghost layers are
//! filled from the level above, and the coarser cells under a finer box are refilled from their eight children, once
//! per step of the coarser level (Qi, Klimach & Roller 2019, §2.2), in the order of Schornbaum & Rüde's Algorithm 1
//! (SIAM J. Sci. Comput. 38:C96, 2016, arXiv 1508.07982).
//!
//! # Transfers
//! A cell's state is its density, its velocity `u = (Σ f c + F/2)/ρ` (Guo's scheme) and its non-equilibrium
//! `m_q = f_q − f^eq_q + S_q/2`, with Guo's source `S_q` (Guo, Zheng & Shi 2002). With the force the lattice
//! populations' non-equilibrium is `f − f^eq = −τ (D f^eq − S) − S/2`: the `S/2` is the half step of Guo's scheme, not
//! part of the gradient, so `m = −τ (D f^eq − S)` is the quantity proportional to τ that scales between levels. Under acoustic scaling ρ and u are
//! the same numbers on both levels while every derivative halves, so `m` scales per part of the two-relaxation-time
//! operator: `m^±_fine = (τ^±_fine / 2τ^±_coarse) m^±_coarse` (Dupuis & Chopard 2003; Lagrava, Malaspinas, Latt &
//! Chopard 2012, eq. 26–30). A transferred population is `f^eq(ρ, u) + k⁺ m⁺ + k⁻ m⁻ − S/2` (`compose`). A cell's
//! strain is `S_ab = −P_ab / (2ρ c_s² τ⁺)` with `P_ab = Σ c_a c_b m_q` (Qi, eq. 6).
//!
//! **Coarse to fine (eight sources).** A ghost cell lies at `ξ = t` in the unit cube of eight coarse cells, with
//! `t_a = ¼ s_a d_a`: `s_a` is its child sign and `d_a` the side the block lies on (±1; the block is mirrored by `d`).
//! With the trilinear weights `w_o = Π_a (o_a ? t_a : 1 − t_a)`, the density and `m` are `Σ_o w_o (·)_o`, exact for
//! linear fields. The velocity is `u(ξ) = Σ_o w_o u_o + ½ Σ_a D_a t_a (t_a − 1)`, with `D_a = ∂²u/∂x_a²`: the bubble
//! `ξ_a(ξ_a − 1)` vanishes at the eight corners and so carries no cell value, and the quadratic it adds is exact once
//! `D` is. The second derivatives come from the corner strains: `∂²u_i/∂x_i² = ∂S_ii/∂x_i`, and for a ≠ i,
//! `∂²u_i/∂x_a² = 2 ∂S_ia/∂x_a − ∂²u_a/∂x_a∂x_i` with the mixed derivative from the velocities. Geier, Greiner &
//! Korvink (2009) give the bubble-function interpolation on a square, which Qi, Klimach & Roller (2019) extend to four
//! sources; the eight-source form in three dimensions is FieldCraft's (#1107). `second` and `interpolate` implement it.
//!
//! **Fine to coarse.** The children of a coarse cell sit at `±½` of their own spacing, so the mean of their velocities
//! is the centre value plus `∇²u/8`; `centre` removes that term, exact for every quadratic; the plain mean is not.
//!
//! # Eddy viscosity
//! With a subgrid model a cell's total relaxation time is `τ⁺ = τ₀⁺ + 3ν_t` (Hou et al. 1996; Vreman 2004), so a
//! transfer scales each source's non-equilibrium by the source's own `τ`: `m' = r τ' Σ_o w_o m_o/τ_o`, `r` the time ratio
//! (Touil, Ricot & Lévêque 2014, eq. 15b–15c with the total relaxation time of their eq. 5; Lagrava et al. 2012, eq. 26–30).
//! The receiver's `ν_t` is the sources' average scaled by `½` to the finer level and by `2` to the coarser one, the
//! subgrid models' `Δ²` at the receiver's own spacing for the strain the transfer hands over (Touil et al. eq. 16–17).
//! Touil et al. eq. 18 closes that step with `2^(-1/3)` instead, from the inertial-range law `δu(Δ) ~ Δ^(1/3)`: a
//! smooth flow has the `Δ²` ratio exactly, and the receiver's collision uses its own model at its own spacing, so the
//! two values differ by `2^(2/3)` in `ν_t'`. A cell's record holds the `ν_t` of its last collision, the one its transfer
//! reads; under dynamic σ the model's `ν_t` stays out of the rate and the record reads 0 (`Flow::eddy_in_rate`).
//!
//! # Time loop
//! `advance(l)`: level `l` steps, then, if a finer level exists, that level steps twice with `hold(l)` between its two
//! steps, `restrict(l)` fills level `l`'s covered cells from it, and `fill(l)` refills its ghosts. One `step` is one
//! coarse step; a level's momentum exchange is in its own lattice units, scaled by `8^-L` into level 0's, the mass
//! likewise. One step of three levels runs `S0, S1, S2, h1, S2, R1, F1, h0, S1, S2, h1, S2, R1, F1, R0, F0` (S a step,
//! h a hold, R a restriction, F a fill, the digit the coarser level of the pair). The restrictions run finest pair
//! first, so each reads cells restricted one recursion deeper. A fill reads level `l`'s owned cells and the covered
//! ring just restricted, never its own ghosts, so the fills of two pairs touch disjoint cells. `synchronise` is the same
//! order at one time, and `Refined::new` ends with it.
//!
//! # Finite differences at an interface
//! The hybrid collision's strain rate and Vreman's gradient are centred differences of the neighbours' velocities,
//! gathered before each collision. A coarse cell under a finer box reads the covered ring's velocity, which `restrict`
//! set from the fine cells that cover it (Schukmann et al. 2023, §4). A finer level's outermost ghost layer is spent at
//! its second step: its populations from beyond the grid are placeholders, yet the inner layer's centred difference
//! reads its velocity. That velocity is held at `½ (u(t) + u(t + Δt_c))` (Schukmann et al. 2023, §3.2 eq. 53), `u(t)`
//! the value the last fill gave and `u(t + Δt_c)` the coarser level's state after its step, interpolated at the ghost's
//! point. Only the velocity the difference reads is replaced; populations are never interpolated in time (Qi et al.
//! 2019, §2.2).
//!
//! # Obstacles
//! Every level voxelises the obstacles on its own grid, but only the finest level owns an obstacle's wall links: a
//! coarser level that owns one is refused (`obstacles_on_the_finest_level`). A coarse cell under the box with solid
//! children is refilled from its fluid children alone, their plain mean (`Covered::count`): the eight-corner second
//! derivative needs all eight. Such a cell is at least two parent cells from the box's inner face, so no fill source
//! and no cell an owned coarse cell streams from is one; it is kept for the output and so that no coarse cell runs free.

use crate::flow::{Flow, Group, density_momentum, filled};
use crate::lattice::{CS2, Q, W, c, equilibrium};
use crate::setup::{GHOST_LAYERS, LevelSetup, Obstacle, Setup};
use crate::{Error, Result};
use fieldcraft_model::Collision;
use fieldcraft_parallel as parallel;

/// Cells per parallel task of a transfer (as `flow.rs`'s `OPEN_BLOCK`).
const TRANSFER_BLOCK: usize = 1024;

/// The symmetric pairs of a strain rate, in the order xx yy zz xy xz yz.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The index in [`PAIRS`] of the symmetric entry (i, a).
const SYM: [[usize; 3]; 3] = [[0, 3, 4], [3, 1, 5], [4, 5, 2]];

/// Δt_fine/Δt_coarse under acoustic scaling at ratio 2 (Qi et al. 2019, eq. 8), and its inverse.
const TO_FINE: f64 = 0.5;
const TO_COARSE: f64 = 2.0;

/// A cell's lattice eddy viscosity over its parent's for the same strain rate: (Δ_f/Δ_c)² Δt_f/Δt_c (Δx_c/Δx_f)² = ½, and
/// its inverse (the subgrid models' Δ² at the cell's own spacing; see the module's "Eddy viscosity").
const NU_T_TO_FINE: f64 = 0.5;
const NU_T_TO_COARSE: f64 = 2.0;

/// The flows of a refined domain's levels, coarsest first, advanced together.
pub struct Refined {
    levels: Vec<Flow>,
    pairs: Vec<Pair>,
    /// Each level's momentum sums over one coarse step, by group.
    sums: Vec<Vec<[f64; 3]>>,
    forces: Vec<[f64; 3]>,
    /// The transfer results of one pass, one entry per ghost or covered cell.
    scratch: Vec<Moved>,
}

/// A finer level's ghost cell: its populations come from eight coarse sources.
struct Ghost {
    cell: u32,
    sources: [u32; 8],
    /// The side of the coarse block the ghost lies on, per axis (±1).
    d: [i8; 3],
    /// The ghost's position in the block's unit cube, per axis (±¼).
    t: [f64; 3],
}

/// A coarse cell under a finer box: its populations come from its children. The first `count` children are fluid; the
/// rest repeat the first, and carry no weight.
struct Covered {
    cell: u32,
    children: [u32; 8],
    count: u8,
}

/// The coupling of level L with level L + 1: the transfer tables.
struct Pair {
    ghosts: Vec<Ghost>,
    covered: Vec<Covered>,
    /// Positions in `ghosts`, ascending, of the outermost ghost layer.
    outer: Vec<u32>,
    /// Each outer ghost's velocity as the last fill gave it, in `outer`'s order.
    outer_u: Vec<[f64; 3]>,
}

/// A level's populations and the constants its transfers read as a source.
struct View<'a> {
    flow: &'a Flow,
    f: &'a [f64],
    stride: usize,
    tau0: f64,
    magic: f64,
    regularized: bool,
    acceleration: [f64; 3],
}

impl<'a> View<'a> {
    fn of(flow: &'a Flow) -> View<'a> {
        let (tau0, magic) = relaxation(flow);
        View { flow, f: &flow.f, stride: flow.stride, tau0, magic, regularized: flow.collision().is_regularized(), acceleration: flow.acceleration() }
    }

    /// A cell's total relaxation time τ⁺: the molecular one plus 3ν_t of the eddy viscosity it last collided with.
    fn tau_plus(&self, cell: usize) -> f64 {
        self.tau0 + 3.0 * self.flow.eddy_in_rate(cell)
    }

    fn populations(&self, cell: usize) -> Option<[f64; Q]> {
        let mut out = [0.0; Q];
        for (q, v) in out.iter_mut().enumerate() {
            *v = *self.f.get(q * self.stride + cell)?;
        }
        Some(out)
    }
}

/// A level's molecular τ⁺ and its magic number Λ = (τ⁺ − ½)(τ⁻ − ½), as the collision sets them.
fn relaxation(flow: &Flow) -> (f64, f64) {
    let (omega_plus, omega_minus) = flow.omegas();
    let tau0 = 1.0 / omega_plus;
    (tau0, (tau0 - 0.5) * (1.0 / omega_minus - 0.5))
}

/// The antisymmetric relaxation time of a cell with total `tau_plus` and magic number `magic`.
fn tau_minus(tau_plus: f64, magic: f64) -> f64 {
    0.5 + magic / (tau_plus - 0.5)
}

/// A receiving level's constants: its molecular τ⁺ and magic number, its acceleration, and the transfer's time and
/// eddy-viscosity factors.
#[derive(Clone, Copy)]
struct Receiver {
    tau0: f64,
    magic: f64,
    acceleration: [f64; 3],
    time: f64,
    nu: f64,
}

impl Receiver {
    fn of(flow: &Flow, time: f64, nu: f64) -> Receiver {
        let (tau0, magic) = relaxation(flow);
        Receiver { tau0, magic, acceleration: flow.acceleration(), time, nu }
    }
}

/// A transferred cell: its populations and the eddy viscosity it takes (lattice units of its level).
#[derive(Clone, Copy)]
struct Moved {
    f: [f64; Q],
    nu: f64,
}

impl Moved {
    /// The marker of a failed transfer: a NaN population.
    fn failed() -> Moved {
        Moved { f: [f64::NAN; Q], nu: 0.0 }
    }
}

/// One cell's state for a transfer.
struct Node {
    rho: f64,
    u: [f64; 3],
    m: [f64; Q],
    /// The strain rate in [`PAIRS`] order.
    s: [f64; 6],
}

/// Guo's source of force `force` at velocity `u`, per direction.
fn guo_source(force: [f64; 3], u: [f64; 3]) -> [f64; Q] {
    let uf = u[0] * force[0] + u[1] * force[1] + u[2] * force[2];
    std::array::from_fn(|q| {
        let cq = c(q);
        let cf = cq[0] * force[0] + cq[1] * force[1] + cq[2] * force[2];
        let cu = cq[0] * u[0] + cq[1] * u[1] + cq[2] * u[2];
        W[q] * (3.0 * cf + 9.0 * cu * cf - 3.0 * uf)
    })
}

/// The state of a cell whose populations are `fq`, in acceleration `a`: `None` unless its density is a positive number.
/// The regularised collision reads only the second moment of `m`, so under it `m` is rebuilt from that moment.
fn node(fq: &[f64; Q], a: [f64; 3], tau_plus: f64, regularized: bool) -> Option<Node> {
    let (rho, j) = density_momentum(fq);
    if !(rho > 0.0 && rho.is_finite()) {
        return None;
    }
    let force = a.map(|x| rho * x);
    let u = [0, 1, 2].map(|k| (j[k] + 0.5 * force[k]) / rho);
    let source = guo_source(force, u);
    let mut m: [f64; Q] = std::array::from_fn(|q| fq[q] - equilibrium(q, rho, u) + 0.5 * source[q]);
    let mut p = [0.0; 6];
    for (q, mq) in m.iter().enumerate() {
        let cq = c(q);
        for (k, &(x, y)) in PAIRS.iter().enumerate() {
            p[k] += cq[x] * cq[y] * mq;
        }
    }
    if regularized {
        let trace = p[0] + p[1] + p[2];
        for (q, mq) in m.iter_mut().enumerate() {
            *mq = W[q] * 4.5 * (quadratic_form(&p, c(q)) - trace / 3.0);
        }
    }
    let s = p.map(|v| -v / (2.0 * CS2 * tau_plus * rho));
    Some(Node { rho, u, m, s })
}

/// `c · P · c` for the symmetric tensor `p` in [`PAIRS`] order.
fn quadratic_form(p: &[f64; 6], v: [f64; 3]) -> f64 {
    let mut sum = 0.0;
    for (k, &(x, y)) in PAIRS.iter().enumerate() {
        let twice = if x == y { 1.0 } else { 2.0 };
        sum += twice * p[k] * v[x] * v[y];
    }
    sum
}

/// The populations of a cell with density `rho`, velocity `u` and non-equilibrium `m`, in acceleration `a`.
fn compose(rho: f64, u: [f64; 3], m: &[f64; Q], a: [f64; 3]) -> [f64; Q] {
    let source = guo_source(a.map(|x| rho * x), u);
    std::array::from_fn(|q| equilibrium(q, rho, u) + m[q] - 0.5 * source[q])
}

/// Scales a non-equilibrium by the TRT factors: `k[0]` on its symmetric part, `k[1]` on its antisymmetric one.
fn rescale(m: &mut [f64; Q], k: [f64; 2]) {
    m[0] *= k[0];
    for q in (1..Q).step_by(2) {
        let o = q + 1;
        let sym = 0.5 * (m[q] + m[o]);
        let anti = 0.5 * (m[q] - m[o]);
        m[q] = k[0] * sym + k[1] * anti;
        m[o] = k[0] * sym - k[1] * anti;
    }
}

/// The trilinear weights of a unit cube's point `t`: corner `o` has `Π_a (o_a ? t_a : 1 − t_a)`.
fn weights(t: [f64; 3]) -> [f64; 8] {
    std::array::from_fn(|o| (0..3).map(|a| if (o >> a) & 1 == 1 { t[a] } else { 1.0 - t[a] }).product())
}

/// `D[i][a] = ∂²u_i/∂x_a²` of the quadratic through eight cells at the corners of a unit cube (corner
/// `o = o_x + 2 o_y + 4 o_z`), from their velocities `u` and strain rates `s`: the diagonal is `¼ Σ_o σ_i S_o,ii`, and
/// off it `D[i][a] = ½ Σ_o σ_a S_o,ia − ½ Σ_o σ_a σ_i u_o,a`, with `σ_a = 2 o_a − 1`.
fn second(u: &[[f64; 3]; 8], s: &[[f64; 6]; 8]) -> [[f64; 3]; 3] {
    let sigma = |o: usize, a: usize| if (o >> a) & 1 == 1 { 1.0 } else { -1.0 };
    let mut d = [[0.0; 3]; 3];
    for i in 0..3 {
        let mut diagonal = 0.0;
        for o in 0..8 {
            diagonal += sigma(o, i) * s[o][SYM[i][i]];
        }
        d[i][i] = 0.25 * diagonal;
        for a in 0..3 {
            if a == i {
                continue;
            }
            let (mut strain, mut mixed) = (0.0, 0.0);
            for o in 0..8 {
                strain += sigma(o, a) * s[o][SYM[i][a]];
                mixed += sigma(o, a) * sigma(o, i) * u[o][a];
            }
            d[i][a] = 0.5 * strain - 0.5 * mixed;
        }
    }
    d
}

/// The velocity at the unit cube's point `t` from its corner velocities and strain rates: the trilinear part plus the
/// bubble terms `½ D_a t_a (t_a − 1)`.
fn interpolate(u: &[[f64; 3]; 8], s: &[[f64; 6]; 8], t: [f64; 3]) -> [f64; 3] {
    let d = second(u, s);
    let w = weights(t);
    let mut out = [0.0; 3];
    for (o, uo) in u.iter().enumerate() {
        for i in 0..3 {
            out[i] += w[o] * uo[i];
        }
    }
    for i in 0..3 {
        for a in 0..3 {
            out[i] += 0.5 * d[i][a] * t[a] * (t[a] - 1.0);
        }
    }
    out
}

/// The velocity at the centre of eight children sitting at `±½` of their spacing: their mean less `∇²u/8`.
fn centre(u: &[[f64; 3]; 8], s: &[[f64; 6]; 8]) -> [f64; 3] {
    let d = second(u, s);
    [0, 1, 2].map(|i| {
        let mean: f64 = u.iter().map(|uo| uo[i]).sum::<f64>() / 8.0;
        mean - 0.125 * (0..3).map(|a| d[i][a]).sum::<f64>()
    })
}

/// The state of a receiving cell's eight sources: densities, non-equilibria, total relaxation times and eddy
/// viscosities, and velocities and strains in the receiver's frame (`u' = d u`, `S' = d d S`).
struct Sources {
    rho: [f64; 8],
    u: [[f64; 3]; 8],
    s: [[f64; 6]; 8],
    m: [[f64; Q]; 8],
    tau_plus: [f64; 8],
    tau_minus: [f64; 8],
    nu: [f64; 8],
}

/// The state of eight source cells, mirrored by `d` (`[1.0; 3]` for a covered cell's children). `None` when a source's
/// density fails or its total relaxation time is not a finite number above ½.
fn gather(view: &View, cells: &[u32; 8], d: [f64; 3]) -> Option<Sources> {
    let mut src =
        Sources { rho: [0.0; 8], u: [[0.0; 3]; 8], s: [[0.0; 6]; 8], m: [[0.0; Q]; 8], tau_plus: [0.0; 8], tau_minus: [0.0; 8], nu: [0.0; 8] };
    for (o, &cell) in cells.iter().enumerate() {
        let cell = cell as usize;
        let fq = view.populations(cell)?;
        let tau = view.tau_plus(cell);
        if !(tau.is_finite() && tau > 0.5) {
            return None;
        }
        let n = node(&fq, view.acceleration, tau, view.regularized)?;
        src.rho[o] = n.rho;
        src.m[o] = n.m;
        src.tau_plus[o] = tau;
        src.tau_minus[o] = tau_minus(tau, view.magic);
        src.nu[o] = (tau - view.tau0) / 3.0;
        for i in 0..3 {
            src.u[o][i] = d[i] * n.u[i];
        }
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            src.s[o][k] = d[i] * d[j] * n.s[k];
        }
    }
    Some(src)
}

/// The receiver's populations and eddy viscosity from sources `src` with weights `w`, their density `rho` and velocity
/// `u` (in the receiver's frame). Each source's non-equilibrium is scaled by `(time τ'/τ_o, time τ'⁻/τ_o⁻)`, with τ' the
/// receiver's total relaxation time and ν' = `nu` Σ_o w_o ν_o. `None` unless τ' is a finite number above ½.
fn receive(src: &Sources, w: &[f64; 8], rho: f64, u: [f64; 3], dst: Receiver) -> Option<Moved> {
    let nu = dst.nu * (0..8).map(|o| w[o] * src.nu[o]).sum::<f64>();
    let tau = dst.tau0 + 3.0 * nu;
    if !(tau.is_finite() && tau > 0.5) {
        return None;
    }
    let tau_m = tau_minus(tau, dst.magic);
    let mut m = [0.0; Q];
    for o in 0..8 {
        let mut mo = src.m[o];
        rescale(&mut mo, [dst.time * tau / src.tau_plus[o], dst.time * tau_m / src.tau_minus[o]]);
        for q in 0..Q {
            m[q] += w[o] * mo[q];
        }
    }
    Some(Moved { f: compose(rho, u, &m, dst.acceleration), nu })
}

/// A ghost's populations and eddy viscosity: its eight sources in the mirrored frame of its block, the state interpolated
/// there, then received at the finer level's constants.
fn ghost_moved(coarse: &View, g: &Ghost, dst: Receiver) -> Option<Moved> {
    let d = g.d.map(f64::from);
    let src = gather(coarse, &g.sources, d)?;
    let w = weights(g.t);
    let rho: f64 = (0..8).map(|o| w[o] * src.rho[o]).sum();
    let u_block = interpolate(&src.u, &src.s, g.t);
    let u = [0, 1, 2].map(|i| d[i] * u_block[i]);
    receive(&src, &w, rho, u, dst)
}

/// A ghost's velocity from the coarse level's current state: its sources interpolated at its point, in the block's
/// frame. `None` as [`gather`].
fn ghost_velocity(coarse: &View, g: &Ghost) -> Option<[f64; 3]> {
    let d = g.d.map(f64::from);
    let src = gather(coarse, &g.sources, d)?;
    let u = interpolate(&src.u, &src.s, g.t);
    Some([0, 1, 2].map(|i| d[i] * u[i]))
}

/// A covered coarse cell's populations and eddy viscosity, received at the coarser level's constants: the centre velocity
/// of its eight children, or with solid children the mean of its fluid ones. `None` as [`gather`] and [`receive`].
fn covered_moved(fine: &View, cv: &Covered, dst: Receiver) -> Option<Moved> {
    let src = gather(fine, &cv.children, [1.0; 3])?;
    let count = usize::from(cv.count);
    let w: [f64; 8] = std::array::from_fn(|o| if o < count { 1.0 / f64::from(cv.count) } else { 0.0 });
    let rho: f64 = (0..8).map(|o| w[o] * src.rho[o]).sum();
    let u = if cv.count == 8 {
        centre(&src.u, &src.s)
    } else {
        let mut mean = [0.0; 3];
        for (o, uo) in src.u.iter().enumerate() {
            for i in 0..3 {
                mean[i] += w[o] * uo[i];
            }
        }
        mean
    };
    receive(&src, &w, rho, u, dst)
}

/// The error of a failed transfer: a density stopped being a positive number at an interface.
fn unstable_interface() -> Error {
    Error::Unstable(
        "the flow went unstable at a refinement interface: a density stopped being a positive number; lower the time step, refine the spacing or move the refinement box".into(),
    )
}

/// Writes one cell's 19 populations and its eddy viscosity record.
fn store(flow: &mut Flow, cell: usize, moved: &Moved) -> Result<()> {
    let stride = flow.stride;
    for (q, v) in moved.f.iter().enumerate() {
        let slot = flow.f.get_mut(q * stride + cell).ok_or_else(|| Error::Invalid("a refinement transfer cell is outside its level".into()))?;
        *slot = *v;
    }
    flow.set_eddy_in_rate(cell, moved.nu);
    Ok(())
}

/// The coupling of a level (`coarse`) with the finer level above it (`fine`), every table in cell order.
fn couple(coarse_setup: &Setup, fine_setup: &Setup, coarse: &Flow, fine: &Flow) -> Result<Pair> {
    let LevelSetup { covered, .. } = coarse_setup.level.ok_or_else(|| Error::Invalid("a refined level has no level record".into()))?;
    let (clo, chi) = covered.ok_or_else(|| Error::Invalid("a level below a finer one covers no cells".into()))?;
    let LevelSetup { index: fine_index, interface, .. } =
        fine_setup.level.ok_or_else(|| Error::Invalid("a refined level has no level record".into()))?;
    let g_lo: [i64; 3] = [0, 1, 2].map(|a| if interface[2 * a] { GHOST_LAYERS as i64 } else { 0 });
    let g_hi: [i64; 3] = [0, 1, 2].map(|a| if interface[2 * a + 1] { GHOST_LAYERS as i64 } else { 0 });
    let nb = fine.grid.cells.map(|v| v as i64);
    let na = coarse.grid.cells.map(|v| v as i64);
    let (clo, chi) = (clo.map(|v| v as i64), chi.map(|v| v as i64));
    for a in 0..3 {
        if nb[a] != 2 * (chi[a] + 1 - clo[a]) + g_lo[a] + g_hi[a] {
            return Err(Error::Invalid(format!("level {fine_index}'s grid does not fit the cells level {} says it covers", fine_index - 1)));
        }
    }
    let inside = |v: i64, a: usize| v >= 0 && v < na[a];
    let mut ghosts = Vec::new();
    let mut outer = Vec::new();
    for cell in 0..fine.grid.len() {
        let ijk = fine.grid.coords(cell).map(|v| v as i64);
        if !(0..3).any(|a| ijk[a] < g_lo[a] || ijk[a] >= nb[a] - g_hi[a]) {
            continue;
        }
        if (0..3).any(|a| (g_lo[a] > 0 && ijk[a] == 0) || (g_hi[a] > 0 && ijk[a] == nb[a] - 1)) {
            outer.push(ghosts.len() as u32);
        }
        let (mut parent, mut sign, mut side) = ([0i64; 3], [0i64; 3], [0i8; 3]);
        for a in 0..3 {
            let r = ijk[a] - g_lo[a];
            parent[a] = clo[a] + r.div_euclid(2);
            sign[a] = 2 * r.rem_euclid(2) - 1;
            side[a] = if inside(parent[a] + sign[a], a) || coarse.periodic[a] {
                sign[a] as i8
            } else if inside(parent[a] - sign[a], a) {
                (-sign[a]) as i8
            } else {
                return Err(Error::Invalid(format!(
                    "level {} is one cell across a face that is not periodic: a refined level needs two",
                    fine_index - 1
                )));
            };
        }
        let mut sources = [0u32; 8];
        for (o, slot) in sources.iter_mut().enumerate() {
            let mut p = [0usize; 3];
            for a in 0..3 {
                let v = parent[a] + ((o >> a) & 1) as i64 * i64::from(side[a]);
                let v = if coarse.periodic[a] { v.rem_euclid(na[a]) } else { v };
                if !inside(v, a) {
                    return Err(Error::Invalid("a refinement transfer reads outside its coarse level".into()));
                }
                p[a] = v as usize;
            }
            let index = coarse.grid.index(p);
            if !coarse.is_fluid(index) {
                return Err(Error::Invalid(format!(
                    "refinement level {fine_index}: a cell its ghost layers are filled from is solid on level {}",
                    fine_index - 1
                )));
            }
            *slot = index as u32;
        }
        let t = [0, 1, 2].map(|a| 0.25 * f64::from(sign[a] as i8 * side[a]));
        ghosts.push(Ghost { cell: cell as u32, sources, d: side, t });
    }
    let mut covered_cells = Vec::new();
    for cell in 0..coarse.grid.len() {
        let ijk = coarse.grid.coords(cell).map(|v| v as i64);
        if !(0..3).all(|a| clo[a] <= ijk[a] && ijk[a] <= chi[a]) {
            continue;
        }
        if !coarse.is_fluid(cell) {
            continue;
        }
        let mut children = [0u32; 8];
        let mut count = 0usize;
        for o in 0..8 {
            let p: [usize; 3] = std::array::from_fn(|a| (g_lo[a] + 2 * (ijk[a] - clo[a]) + ((o >> a) & 1) as i64) as usize);
            let index = fine.grid.index(p);
            if !fine.is_fluid(index) {
                continue;
            }
            if let Some(slot) = children.get_mut(count) {
                *slot = index as u32;
                count += 1;
            }
        }
        let first = match children.first() {
            Some(&first) if count > 0 => first,
            _ => continue,
        };
        for slot in children.iter_mut().skip(count) {
            *slot = first;
        }
        covered_cells.push(Covered { cell: cell as u32, children, count: count as u8 });
    }
    let outer_u = vec![[0.0; 3]; outer.len()];
    Ok(Pair { ghosts, covered: covered_cells, outer, outer_u })
}

/// The refusals of a refined run that later changes lift one by one.
fn refuse(s: &Setup) -> Result<()> {
    if !matches!(s.collision, Collision::Trt | Collision::Regularized | Collision::Hrr) {
        return Err(Error::Invalid(format!("not supported yet: the `{}` collision on a refined domain", s.collision.name())));
    }
    Ok(())
}

/// The refusal of an obstacle's wall that a level below the finest owns: the finest level must hold every obstacle.
/// Refuses an obstacle whose wall a coarser level owns: its force is the finest level's momentum exchange alone.
fn obstacles_on_the_finest_level(levels: &[Flow]) -> Result<()> {
    let finest = levels.len().saturating_sub(1);
    for (l, flow) in levels.iter().enumerate().take(finest) {
        for link in flow.links() {
            let Some(g) = link.rule.wall_group() else { continue };
            let Some(body) = flow.groups().get(g as usize).and_then(|group| group.body.as_deref()) else { continue };
            if flow.is_owned(link.cell as usize) {
                return Err(Error::Invalid(format!(
                    "not supported yet: obstacle `{body}` outside the finest refinement level: level {l} owns part of its wall; grow level {finest}'s box (and the boxes around it) to hold the obstacle"
                )));
            }
        }
    }
    Ok(())
}

/// The refusal of a wall model or Van Driest's damping with a no-slip wall that a level below the finest owns: their
/// wall distances come from the finest level's own walls, so every no-slip wall must lie inside that level.
fn walls_on_the_finest_level(setups: &[Setup], levels: &[Flow]) -> Result<()> {
    if !setups.iter().any(|s| s.wall_model.is_some() || s.van_driest.is_some()) {
        return Ok(());
    }
    let finest = levels.len().saturating_sub(1);
    for (l, flow) in levels.iter().enumerate().take(finest) {
        let Some(walls) = flow.walls() else { continue };
        if walls.wall_cells().any(|(cell, ..)| flow.is_owned(cell)) {
            return Err(Error::Invalid(format!(
                "not supported yet: a wall model or Van Driest's damping where refinement level {l} owns a no-slip wall: with them every no-slip wall must lie inside level {finest}"
            )));
        }
    }
    Ok(())
}

impl Refined {
    /// From [`Setup::levels`]' setups, level 0 first. More than one level refuses what is not supported yet.
    pub fn new(setups: &[Setup], obstacles: &[Obstacle]) -> Result<Refined> {
        if setups.is_empty() {
            return Err(Error::Invalid("a refined run needs at least one level".into()));
        }
        if setups.len() > 1 {
            for (k, s) in setups.iter().enumerate() {
                if s.level.map(|l| l.index) != Some(k as u32) {
                    return Err(Error::Invalid("the levels are not in order".into()));
                }
                refuse(s)?;
            }
        }
        let levels = setups.iter().map(|s| Flow::new(s, obstacles)).collect::<Result<Vec<Flow>>>()?;
        obstacles_on_the_finest_level(&levels)?;
        walls_on_the_finest_level(setups, &levels)?;
        let pairs = setups.windows(2).zip(levels.windows(2)).map(|(s, f)| couple(&s[0], &s[1], &f[0], &f[1])).collect::<Result<Vec<Pair>>>()?;
        let groups = levels.first().map_or(0, |f| f.groups().len());
        if levels.iter().any(|f| f.groups().len() != groups) {
            return Err(Error::Invalid("the levels do not share their force groups".into()));
        }
        let longest = pairs.iter().map(|p| p.ghosts.len().max(p.covered.len())).max().unwrap_or(0);
        let mut refined = Refined {
            sums: levels.iter().map(|_| vec![[0.0; 3]; groups]).collect(),
            levels,
            pairs,
            forces: vec![[0.0; 3]; groups],
            scratch: filled(longest, Moved { f: [0.0; Q], nu: 0.0 }, "refinement transfer cells")?,
        };
        refined.synchronise()?;
        Ok(refined)
    }

    /// The levels' flows, coarsest first.
    pub fn levels(&self) -> &[Flow] {
        &self.levels
    }

    /// A level's flow, to give it an initial state; call [`Refined::synchronise`] afterwards.
    pub fn level_mut(&mut self, level: usize) -> Option<&mut Flow> {
        self.levels.get_mut(level)
    }

    /// Refills every covered cell from the level below it, finest first, then every ghost layer from the level above,
    /// coarsest first.
    pub fn synchronise(&mut self) -> Result<()> {
        for l in (0..self.pairs.len()).rev() {
            self.restrict(l)?;
        }
        for l in 0..self.pairs.len() {
            self.fill(l)?;
        }
        Ok(())
    }

    /// One time step of level 0, and the steps of the finer levels that fill it.
    pub fn step(&mut self) -> Result<()> {
        for s in &mut self.sums {
            s.fill([0.0; 3]);
        }
        self.advance(0)?;
        for (g, force) in self.forces.iter_mut().enumerate() {
            *force = [0.0; 3];
            for (l, sums) in self.sums.iter().enumerate() {
                let scale = 0.125f64.powi(l as i32);
                if let Some(s) = sums.get(g) {
                    for a in 0..3 {
                        force[a] += s[a] * scale;
                    }
                }
            }
        }
        Ok(())
    }

    /// The fluid's mass in level-0 cell volumes: each level's owned mass, scaled by `8^-L`.
    pub fn mass(&self) -> f64 {
        self.levels.iter().enumerate().fold(0.0, |m, (l, f)| m + f.mass() * 0.125f64.powi(l as i32))
    }

    /// The momentum the last step gave each force group (level 0's groups), in level-0 lattice units.
    pub fn forces(&self) -> &[[f64; 3]] {
        &self.forces
    }

    /// The force groups, the same on every level (level 0's).
    pub fn groups(&self) -> &[Group] {
        self.levels.first().map_or(&[], |f| f.groups())
    }

    /// One step of level `l`, its momentum added to the sums; then, under a finer level, two of its steps, the
    /// restriction and the fill (Schornbaum & Rüde's Algorithm 1).
    fn advance(&mut self, l: usize) -> Result<()> {
        let flow = self.levels.get_mut(l).ok_or_else(|| Error::Invalid(format!("no refinement level {l}")))?;
        flow.step()?;
        let sums = self.sums.get_mut(l).ok_or_else(|| Error::Invalid(format!("no momentum sums for level {l}")))?;
        for (sum, f) in sums.iter_mut().zip(flow.forces()) {
            for a in 0..3 {
                sum[a] += f[a];
            }
        }
        if l + 1 < self.levels.len() {
            self.advance(l + 1)?;
            self.hold(l)?;
            self.advance(l + 1)?;
            self.restrict(l)?;
            self.fill(l)?;
        }
        Ok(())
    }

    /// Holds level `l + 1`'s outermost ghost velocities for its second step: the mean of the velocity the last fill gave
    /// each and the coarse level's current state at its point (Schukmann et al. 2023, §3.2 eq. 53). Nothing without
    /// gradients on the finer level.
    fn hold(&mut self, l: usize) -> Result<()> {
        let Refined { levels, pairs, .. } = self;
        let pair = pairs.get(l).ok_or_else(|| Error::Invalid(format!("no refinement coupling at level {l}")))?;
        let (below, above) = levels.split_at_mut(l + 1);
        let coarse = below.last().ok_or_else(|| Error::Invalid(format!("no refinement level {l}")))?;
        let fine = above.first_mut().ok_or_else(|| Error::Invalid(format!("no refinement level {}", l + 1)))?;
        if !fine.gradients() {
            return Ok(());
        }
        let source = View::of(coarse);
        let mut held = Vec::with_capacity(pair.outer.len());
        for (&gi, &u_then) in pair.outer.iter().zip(pair.outer_u.iter()) {
            let ghost = pair.ghosts.get(gi as usize).ok_or_else(|| Error::Invalid("an outer ghost is outside its level".into()))?;
            let u_now = ghost_velocity(&source, ghost).ok_or_else(unstable_interface)?;
            held.push((ghost.cell, [0, 1, 2].map(|a| 0.5 * (u_then[a] + u_now[a]))));
        }
        fine.hold_velocities(held);
        Ok(())
    }

    /// Level `l`'s ghost layers, from level `l` (the coupling `l` to `l + 1`).
    fn fill(&mut self, l: usize) -> Result<()> {
        let Refined { levels, pairs, scratch, .. } = self;
        let pair = pairs.get_mut(l).ok_or_else(|| Error::Invalid(format!("no refinement coupling at level {l}")))?;
        let (below, above) = levels.split_at_mut(l + 1);
        let coarse = below.last().ok_or_else(|| Error::Invalid(format!("no refinement level {l}")))?;
        let fine = above.first_mut().ok_or_else(|| Error::Invalid(format!("no refinement level {}", l + 1)))?;
        let source = View::of(coarse);
        let dst = Receiver::of(fine, TO_FINE, NU_T_TO_FINE);
        let out = scratch.get_mut(..pair.ghosts.len()).ok_or_else(|| Error::Invalid("the transfer scratch is too short".into()))?;
        parallel::chunks_mut(out, TRANSFER_BLOCK, |k, chunk| {
            for (i, o) in chunk.iter_mut().enumerate() {
                *o = pair.ghosts.get(k * TRANSFER_BLOCK + i).and_then(|g| ghost_moved(&source, g, dst)).unwrap_or_else(Moved::failed);
            }
        });
        if out.iter().any(|m| m.f[0].is_nan()) {
            return Err(unstable_interface());
        }
        for (g, m) in pair.ghosts.iter().zip(out.iter()) {
            store(fine, g.cell as usize, m)?;
        }
        for (slot, &gi) in pair.outer_u.iter_mut().zip(pair.outer.iter()) {
            let cell = pair.ghosts.get(gi as usize).ok_or_else(|| Error::Invalid("an outer ghost is outside its level".into()))?.cell;
            *slot = fine.moments(cell as usize).ok_or_else(unstable_interface)?.1;
        }
        Ok(())
    }

    /// Level `l`'s covered cells, from level `l + 1`.
    fn restrict(&mut self, l: usize) -> Result<()> {
        let Refined { levels, pairs, scratch, .. } = self;
        let pair = pairs.get(l).ok_or_else(|| Error::Invalid(format!("no refinement coupling at level {l}")))?;
        let (below, above) = levels.split_at_mut(l + 1);
        let coarse = below.last_mut().ok_or_else(|| Error::Invalid(format!("no refinement level {l}")))?;
        let fine = above.first().ok_or_else(|| Error::Invalid(format!("no refinement level {}", l + 1)))?;
        let children = View::of(fine);
        let dst = Receiver::of(coarse, TO_COARSE, NU_T_TO_COARSE);
        let out = scratch.get_mut(..pair.covered.len()).ok_or_else(|| Error::Invalid("the transfer scratch is too short".into()))?;
        parallel::chunks_mut(out, TRANSFER_BLOCK, |k, chunk| {
            for (i, o) in chunk.iter_mut().enumerate() {
                *o = pair.covered.get(k * TRANSFER_BLOCK + i).and_then(|cv| covered_moved(&children, cv, dst)).unwrap_or_else(Moved::failed);
            }
        });
        if out.iter().any(|m| m.f[0].is_nan()) {
            return Err(unstable_interface());
        }
        for (cv, m) in pair.covered.iter().zip(out.iter()) {
            store(coarse, cv.cell as usize, m)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lattice::{W, equilibrium};
    use crate::setup::Setup;
    use crate::{Error, Limits};
    use fieldcraft_model::{Collision, FluidDomain, Material, Model, Procedure, Refinement, Step, Turbulence};

    /// The manufactured field: u_i(x) = a_i + Σ_a b_ia x_a + Σ_{a≤b} c_iab x_a x_b, with the coefficients of each
    /// component in the order a_i, b_i0..b_i2, c_i00, c_i01, c_i02, c_i11, c_i12, c_i22.
    struct Quadratic {
        k: [[f64; 10]; 3],
    }

    const QPAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

    impl Quadratic {
        /// All 30 coefficients non-zero, from the fixed list of the piece's brief.
        fn manufactured() -> Quadratic {
            let mut k = [[0.0; 10]; 3];
            for (i, row) in k.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = (((10 * i + j) * 37) % 23) as f64 / 23.0 - 0.5;
                }
            }
            Quadratic { k }
        }

        fn velocity(&self, x: [f64; 3]) -> [f64; 3] {
            [0, 1, 2].map(|i| {
                let row = &self.k[i];
                let mut v = row[0];
                for a in 0..3 {
                    v += row[1 + a] * x[a];
                }
                for (p, &(a, b)) in QPAIRS.iter().enumerate() {
                    v += row[4 + p] * x[a] * x[b];
                }
                v
            })
        }

        /// ∂u_i/∂x_a at `x`.
        fn grad(&self, i: usize, a: usize, x: [f64; 3]) -> f64 {
            let row = &self.k[i];
            let mut g = row[1 + a];
            for (p, &(pa, pb)) in QPAIRS.iter().enumerate() {
                if pa == a {
                    g += row[4 + p] * x[pb];
                }
                if pb == a {
                    g += row[4 + p] * x[pa];
                }
            }
            g
        }

        /// The symmetric strain rate at `x` in the order xx yy zz xy xz yz.
        fn strain(&self, x: [f64; 3]) -> [f64; 6] {
            SYM_PAIRS.map(|(i, a)| 0.5 * (self.grad(i, a, x) + self.grad(a, i, x)))
        }

        /// ∂²u_i/∂x_a², constant for a quadratic.
        fn second_derivative(&self, i: usize, a: usize) -> f64 {
            let p = QPAIRS.iter().position(|&pair| pair == (a, a)).unwrap_or(0);
            2.0 * self.k[i][4 + p]
        }
    }

    /// The symmetric entries of a strain rate: xx yy zz xy xz yz.
    const SYM_PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

    fn corner(o: usize) -> [f64; 3] {
        [(o & 1) as f64, ((o >> 1) & 1) as f64, ((o >> 2) & 1) as f64]
    }

    /// A unit cube's corner values of a field: its velocities and strain rates.
    fn cube(field: &Quadratic, shift: f64) -> ([[f64; 3]; 8], [[f64; 6]; 8]) {
        let x = |o: usize| corner(o).map(|v| v + shift);
        (std::array::from_fn(|o| field.velocity(x(o))), std::array::from_fn(|o| field.strain(x(o))))
    }

    fn largest(u: &[[f64; 3]; 8]) -> f64 {
        u.iter().flatten().fold(0.0, |m, v| m.max(v.abs()))
    }

    #[test]
    fn the_eight_source_stencil_reproduces_every_quadratic_velocity() {
        let field = Quadratic::manufactured();
        let (u, s) = cube(&field, 0.0);
        let bar = 64.0 * f64::EPSILON * largest(&u);
        for signs in 0..8usize {
            let t = [0, 1, 2].map(|a| if (signs >> a) & 1 == 1 { 0.25 } else { -0.25 });
            let rec = interpolate(&u, &s, t);
            let exact = field.velocity(t);
            for i in 0..3 {
                assert!((rec[i] - exact[i]).abs() <= bar, "component {i} at t {t:?}: {} vs {}", rec[i], exact[i]);
            }
        }
        // The test sees the strain: one corner's strain off by 0.1 % moves the reconstruction.
        let mut s2 = s;
        s2[5] = s2[5].map(|v| v * 1.001);
        let t = [0.25, -0.25, 0.25];
        let moved = interpolate(&u, &s2, t);
        let exact = field.velocity(t);
        assert!((0..3).any(|i| (moved[i] - exact[i]).abs() > bar), "a 0.1 % strain change must show above round-off");
    }

    #[test]
    fn the_restriction_takes_the_centre_value_of_a_quadratic() {
        let field = Quadratic::manufactured();
        // The children sit at ±½ of their own spacing, the centre at the origin.
        let (u, s) = cube(&field, -0.5);
        let bar = 64.0 * f64::EPSILON * largest(&u);
        let centre = centre(&u, &s);
        let exact = field.velocity([0.0; 3]);
        let mean = [0, 1, 2].map(|i| u.iter().map(|uo| uo[i]).sum::<f64>() / 8.0);
        for i in 0..3 {
            assert!((centre[i] - exact[i]).abs() <= bar, "centre {i}: {} vs {}", centre[i], exact[i]);
            let laplace: f64 = (0..3).map(|a| field.second_derivative(i, a)).sum();
            assert!((mean[i] - exact[i] - laplace / 8.0).abs() <= bar, "plain mean {i} differs by the Laplacian over 8");
        }
        assert!((0..3).any(|i| (mean[i] - exact[i]).abs() > bar), "the plain mean misses the centre value");
    }

    /// The transfers carry a quadratic velocity and a linear density exactly, both ways, on the two levels (bar: 64 ε of
    /// the field's largest velocity).
    #[test]
    fn the_transfers_reproduce_a_quadratic_velocity_and_a_linear_density() {
        let (setups, mut r) = refined_pair();
        let origin = setups[0].grid.origin;
        let h0 = setups[0].grid.spacing;
        let fixed = |k: usize| ((k * 37) % 23) as f64 / 23.0 - 0.5;
        let amp: [[f64; 10]; 3] = std::array::from_fn(|i| std::array::from_fn(|k| 2e-3 * fixed(10 * i + k)));
        let rc = [1.0, 2e-4 * fixed(30), 2e-4 * fixed(31), 2e-4 * fixed(32)];
        let basis = |x: [f64; 3]| [1.0, x[0], x[1], x[2], x[0] * x[0], x[1] * x[1], x[2] * x[2], x[0] * x[1], x[1] * x[2], x[0] * x[2]];
        let dbasis = |x: [f64; 3], axis: usize| -> [f64; 10] {
            let (x0, y, z) = (x[0], x[1], x[2]);
            match axis {
                0 => [0.0, 1.0, 0.0, 0.0, 2.0 * x0, 0.0, 0.0, y, 0.0, z],
                1 => [0.0, 0.0, 1.0, 0.0, 0.0, 2.0 * y, 0.0, x0, z, 0.0],
                _ => [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0 * z, 0.0, y, x0],
            }
        };
        let dot = |row: &[f64; 10], v: &[f64; 10]| row.iter().zip(v).map(|(p, q)| p * q).sum::<f64>();
        let velocity = |x: [f64; 3]| {
            let b = basis(x);
            [0, 1, 2].map(|i| dot(&amp[i], &b))
        };
        let density = |x: [f64; 3]| rc[0] + rc[1] * x[0] + rc[2] * x[1] + rc[3] * x[2];
        // A cell's centre in level-0 cell units.
        let position = |flow: &Flow, cell: usize| {
            let p = flow.grid().centre(cell);
            [0, 1, 2].map(|a| (p[a] - origin[a]) / h0)
        };
        let mut scale = 0.0f64;
        for l in 0..r.levels.len() {
            for cell in 0..r.levels[l].grid().len() {
                if r.levels[l].is_fluid(cell) {
                    scale = velocity(position(&r.levels[l], cell)).iter().fold(scale, |m, v| m.max(v.abs()));
                }
            }
        }
        // Each level's populations: the Chapman–Enskog state of the field on that level's grid.
        for l in 0..r.levels.len() {
            let level_scale = 0.5f64.powi(l as i32);
            let flow = &mut r.levels[l];
            let tau = 1.0 / flow.omegas().0;
            let (stride, grid) = (flow.stride, *flow.grid());
            for cell in 0..grid.len() {
                if !flow.is_fluid(cell) {
                    continue;
                }
                let x = position(flow, cell);
                let (rho, u) = (density(x), velocity(x));
                let grad = |i: usize, a: usize| level_scale * dot(&amp[i], &dbasis(x, a));
                let strain: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|a| 0.5 * (grad(i, a) + grad(a, i))));
                let p: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|a| -2.0 * CS2 * tau * rho * strain[i][a]));
                let trace = p[0][0] + p[1][1] + p[2][2];
                for q in 0..Q {
                    let cq = c(q);
                    let cpc: f64 = (0..3).map(|i| (0..3).map(|a| cq[i] * cq[a] * p[i][a]).sum::<f64>()).sum();
                    let value = equilibrium(q, rho, u) + W[q] * 4.5 * (cpc - trace / 3.0);
                    flow.f[q * stride + cell] = value;
                }
            }
        }
        let bar_u = 64.0 * f64::EPSILON * scale;
        let bar_rho = 64.0 * f64::EPSILON;
        let check = |r: &Refined, l: usize, cell: usize| {
            let flow = &r.levels[l];
            let stride = flow.stride;
            let fq: [f64; Q] = std::array::from_fn(|q| flow.f[q * stride + cell]);
            let n = node(&fq, flow.acceleration(), 1.0 / flow.omegas().0, false).expect("a positive density");
            let x = position(flow, cell);
            assert!((n.rho - density(x)).abs() <= bar_rho, "density at level {l} cell {cell}: {} vs {}", n.rho, density(x));
            for i in 0..3 {
                assert!((n.u[i] - velocity(x)[i]).abs() <= bar_u, "velocity {i} at level {l} cell {cell}");
            }
        };
        // Ghosts from level 0, zeroed first.
        let ghosts: Vec<usize> = r.pairs[0].ghosts.iter().map(|g| g.cell as usize).collect();
        let stride1 = r.levels[1].stride;
        for &cell in &ghosts {
            for q in 0..Q {
                r.levels[1].f[q * stride1 + cell] = 0.0;
            }
        }
        r.fill(0).expect("the fill");
        for &cell in &ghosts {
            check(&r, 1, cell);
        }
        // Covered cells of level 0, zeroed, from level 1.
        let covered: Vec<usize> = r.pairs[0].covered.iter().map(|c| c.cell as usize).collect();
        let stride0 = r.levels[0].stride;
        for &cell in &covered {
            for q in 0..Q {
                r.levels[0].f[q * stride0 + cell] = 0.0;
            }
        }
        r.restrict(0).expect("the restriction");
        for &cell in &covered {
            check(&r, 0, cell);
        }
    }

    /// A source cell whose populations are lost makes the fill of its ghost fail as unstable.
    #[test]
    fn a_transfer_reports_a_lost_density() {
        let (_, mut r) = refined_pair();
        let source = r.pairs[0].ghosts[0].sources[0] as usize;
        let stride = r.levels[0].stride;
        for q in 0..Q {
            r.levels[0].f[q * stride + source] = 0.0;
        }
        assert!(matches!(r.fill(0), Err(Error::Unstable(_))));
    }

    /// A model of the unit tests: fluid `Fluid` of kinematic viscosity `nu`, the domain `d`, one fluid step.
    fn model_of(d: FluidDomain, nu: f64, turbulence: Option<Turbulence>) -> Model {
        let mut m = Model::default();
        m.add_material(
            "Fluid",
            Material { density: Some(1.0), fluid: Some(fieldcraft_model::Fluid::Newtonian { viscosity: nu }), ..Material::default() },
        )
        .unwrap_or_default();
        m.add_fluid_domain("Flow", d).unwrap_or_default();
        let p = Procedure::Fluid {
            domain: "Flow".into(),
            end_time: Some(1.0),
            steps: None,
            time_step: Some(1.0),
            frames: 2,
            magic: None,
            sigma: None,
            collision: Some(Collision::Trt),
            turbulence,
            steady: None,
            walls: Default::default(),
            inlet_ramp: None,
            trace_bulk_one: false,
        };
        m.add_step(Step::new("Run", p), None).unwrap_or_default();
        m
    }

    /// The box `[3, 0, 2]..[6, 4, 6]` of an 8-cube of walls, one level of refinement (the piece's test 10 domain).
    fn refined_pair() -> (Vec<Setup>, Refined) {
        refined_pair_with(None)
    }

    /// [`refined_pair`] with a subgrid model on both levels.
    fn refined_pair_with(turbulence: Option<Turbulence>) -> (Vec<Setup>, Refined) {
        let d = FluidDomain {
            material: "Fluid".into(),
            min: [0.0; 3],
            max: [8.0; 3],
            spacing: 1.0,
            faces: Default::default(),
            obstacles: vec![],
            surfaces: vec![],
            initial_velocity: [0.0; 3],
            acceleration: [0.0; 3],
            tolerance: None,
            thermal: None,
            porous: vec![],
            fans: vec![],
            baffles: vec![],
            free_surface: None,
            layers: Vec::new(),
            refinement: vec![Refinement { level: 1, min: [3.0, 0.0, 2.0], max: [6.0, 4.0, 6.0] }],
        };
        let m = model_of(d, 0.1, turbulence);
        let setups = Setup::levels(&m, None, &[], &Limits::default()).unwrap_or_default();
        let r = Refined::new(&setups, &[]).unwrap();
        (setups, r)
    }

    /// The eddy viscosity of the eddy-viscosity tests: `0.02 + Σ_a 1e-3 f_a x_a`, `x` in level-0 cell units, the same
    /// field on every level.
    fn eddy_at(x: [f64; 3]) -> f64 {
        let fixed = |k: usize| ((k * 37) % 23) as f64 / 23.0 - 0.5;
        0.02 + (0..3).map(|a| 1e-3 * fixed(33 + a) * x[a]).sum::<f64>()
    }

    /// A transfer scales each cell's non-equilibrium by its own total relaxation time, with the eddy viscosity of Touil,
    /// Ricot & Lévêque 2014 (eq. 15b–15c, 16): the ghosts' flux is `τ'·S_fine` with `ν' = ½ ν_coarse`, the covered
    /// cells' `τ'·2 S_fine` with `ν' = 2 ν_fine`, and each receives that eddy viscosity in its record.
    #[test]
    fn a_transfer_scales_by_each_cells_own_relaxation_time() {
        let smagorinsky = Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest: None, wall_model: None };
        let (setups, mut r) = refined_pair_with(Some(smagorinsky));
        let origin = setups[0].grid.origin;
        let h0 = setups[0].grid.spacing;
        let fixed = |k: usize| ((k * 37) % 23) as f64 / 23.0 - 0.5;
        let amp: [[f64; 10]; 3] = std::array::from_fn(|i| std::array::from_fn(|k| 2e-3 * fixed(10 * i + k)));
        let basis = |x: [f64; 3]| [1.0, x[0], x[1], x[2], x[0] * x[0], x[1] * x[1], x[2] * x[2], x[0] * x[1], x[1] * x[2], x[0] * x[2]];
        let dbasis = |x: [f64; 3], axis: usize| -> [f64; 10] {
            let (x0, y, z) = (x[0], x[1], x[2]);
            match axis {
                0 => [0.0, 1.0, 0.0, 0.0, 2.0 * x0, 0.0, 0.0, y, 0.0, z],
                1 => [0.0, 0.0, 1.0, 0.0, 0.0, 2.0 * y, 0.0, x0, z, 0.0],
                _ => [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0 * z, 0.0, y, x0],
            }
        };
        let dot = |row: &[f64; 10], v: &[f64; 10]| row.iter().zip(v).map(|(p, q)| p * q).sum::<f64>();
        let velocity = |x: [f64; 3]| {
            let b = basis(x);
            [0, 1, 2].map(|i| dot(&amp[i], &b))
        };
        // The strain rate in PAIRS order of a field at `level_scale` (lattice units of that level).
        let strain = |x: [f64; 3], level_scale: f64| -> [f64; 6] {
            let grad = |i: usize, a: usize| level_scale * dot(&amp[i], &dbasis(x, a));
            std::array::from_fn(|k| {
                let (i, j) = PAIRS[k];
                0.5 * (grad(i, j) + grad(j, i))
            })
        };
        // Σ_q c c m in PAIRS order.
        let flux = |m: &[f64; Q]| -> [f64; 6] {
            std::array::from_fn(|k| {
                let (x, y) = PAIRS[k];
                (0..Q).map(|q| c(q)[x] * c(q)[y] * m[q]).sum()
            })
        };
        let position = |flow: &Flow, cell: usize| {
            let p = flow.grid().centre(cell);
            [0, 1, 2].map(|a| (p[a] - origin[a]) / h0)
        };
        // Each level's populations: the Chapman–Enskog state with P = −2 CS² τ S, τ = τ₀ + 3 ν_t(x), on its own grid.
        for l in 0..r.levels.len() {
            let level_scale = 0.5f64.powi(l as i32);
            let flow = &mut r.levels[l];
            let tau0 = 1.0 / flow.omegas().0;
            let (stride, grid) = (flow.stride, *flow.grid());
            for cell in 0..grid.len() {
                if !flow.is_fluid(cell) {
                    continue;
                }
                let x = position(flow, cell);
                let u = velocity(x);
                let nu = eddy_at(x);
                let s = strain(x, level_scale);
                let p: [[f64; 3]; 3] = std::array::from_fn(|i| {
                    std::array::from_fn(|a| {
                        let k = SYM[i][a];
                        -2.0 * CS2 * (tau0 + 3.0 * nu) * s[k]
                    })
                });
                let trace = p[0][0] + p[1][1] + p[2][2];
                for q in 0..Q {
                    let cq = c(q);
                    let cpc: f64 = (0..3).map(|i| (0..3).map(|a| cq[i] * cq[a] * p[i][a]).sum::<f64>()).sum();
                    flow.f[q * stride + cell] = equilibrium(q, 1.0, u) + W[q] * 4.5 * (cpc - trace / 3.0);
                }
                flow.set_eddy_in_rate(cell, nu);
            }
        }
        let mut flux_error = 0.0f64;
        let mut nu_error = 0.0f64;
        let mut nu_scale = 0.0f64;
        let mut compare = |expected_p: [f64; 6], actual_p: [f64; 6], expected_nu: f64, actual_nu: f64| {
            for k in 0..6 {
                flux_error = flux_error.max((actual_p[k] - expected_p[k]).abs());
            }
            nu_error = nu_error.max((actual_nu - expected_nu).abs());
            nu_scale = nu_scale.max(expected_nu.abs());
        };
        let node_of = |r: &Refined, l: usize, cell: usize| {
            let flow = &r.levels[l];
            let stride = flow.stride;
            let fq: [f64; Q] = std::array::from_fn(|q| flow.f[q * stride + cell]);
            node(&fq, flow.acceleration(), 1.0 / flow.omegas().0, false).expect("a positive density")
        };
        // Ghosts of level 1 from level 0, zeroed first: ν' = ½ ν(x), τ' = τ₀' + 3 ν', flux −2 CS² τ' S_fine(x).
        let ghosts: Vec<usize> = r.pairs[0].ghosts.iter().map(|g| g.cell as usize).collect();
        let stride1 = r.levels[1].stride;
        for &cell in &ghosts {
            for q in 0..Q {
                r.levels[1].f[q * stride1 + cell] = 0.0;
            }
        }
        r.fill(0).expect("the fill");
        let tau0_fine = 1.0 / r.levels[1].omegas().0;
        for &cell in &ghosts {
            let x = position(&r.levels[1], cell);
            let tau = tau0_fine + 3.0 * 0.5 * eddy_at(x);
            let s_fine = strain(x, 0.5);
            let expected: [f64; 6] = std::array::from_fn(|k| -2.0 * CS2 * tau * s_fine[k]);
            let actual = flux(&node_of(&r, 1, cell).m);
            compare(expected, actual, 0.5 * eddy_at(x), r.levels[1].eddy_in_rate(cell));
        }
        // Covered cells of level 0, zeroed, from level 1: ν' = 2 ν(x), τ' = τ₀' + 3 ν', flux −2 CS² τ' 2 S_fine(x).
        let covered: Vec<usize> = r.pairs[0].covered.iter().map(|c| c.cell as usize).collect();
        let stride0 = r.levels[0].stride;
        for &cell in &covered {
            for q in 0..Q {
                r.levels[0].f[q * stride0 + cell] = 0.0;
            }
        }
        r.restrict(0).expect("the restriction");
        let tau0_coarse = 1.0 / r.levels[0].omegas().0;
        for &cell in &covered {
            let x = position(&r.levels[0], cell);
            let tau = tau0_coarse + 3.0 * 2.0 * eddy_at(x);
            let s_fine = strain(x, 0.5);
            let expected: [f64; 6] = std::array::from_fn(|k| -2.0 * CS2 * tau * 2.0 * s_fine[k]);
            let actual = flux(&node_of(&r, 0, cell).m);
            compare(expected, actual, 2.0 * eddy_at(x), r.levels[0].eddy_in_rate(cell));
        }
        // The flux is Σ c c (f − f^eq + S/2): its terms are populations, each at most ρ = 1, so their round-off is
        // absolute (as test 10's density bar), not relative to the much smaller flux.
        let bar_flux = 64.0 * f64::EPSILON;
        let bar_nu = 64.0 * f64::EPSILON * nu_scale;
        println!("transfer flux error {flux_error:e} (bar {bar_flux:e}), eddy error {nu_error:e} (bar {bar_nu:e})");
        assert!(flux_error <= bar_flux, "flux error {flux_error:e} above {bar_flux:e}");
        assert!(nu_error <= bar_nu, "eddy viscosity error {nu_error:e} above {bar_nu:e}");
    }

    /// A source whose relaxation time is not a number makes the fill of its ghost fail as unstable.
    #[test]
    fn a_transfer_refuses_a_relaxation_time_that_is_not_a_number() {
        let smagorinsky = Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest: None, wall_model: None };
        let (_, mut r) = refined_pair_with(Some(smagorinsky));
        let source = r.pairs[0].ghosts[0].sources[0] as usize;
        r.levels[0].set_eddy_in_rate(source, f64::NAN);
        assert!(matches!(r.fill(0), Err(Error::Unstable(_))));
    }
}
