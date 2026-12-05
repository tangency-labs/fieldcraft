//! The device step's kernels in Rust on the host tables, generic over the number type.
//! Every kernel is a loop over the slots; the buffers and the operation order are the device's.
#![allow(dead_code)]

use fieldcraft_fv_gpu::layout::LANES;
use fieldcraft_fv_gpu::tables::{BOUNDARY, CHUNK_WORDS, LATERALS, NEIGH, SELF, Tables, WALL};

use super::num::{Num, add3, dot3, scale3, sub3};

/// Reads the host tables as the device holds them (`rounded`: each value through f32) or exactly.
pub struct View<'a> {
    pub tables: &'a Tables,
    pub rounded: bool,
    /// The start-up factors of the step (rise, gust at its start; rise, gust at its end), as the device's clock holds them.
    pub clock: [f64; 4],
}

/// The device's field buffers, by slot or device face.
pub struct Fields<T> {
    pub st: [Vec<[T; 4]>; 2],
    pub fl: [Vec<T>; 2],
    pub grad: Vec<[T; 4]>,
    pub pred: Vec<[T; 4]>,
    pub own: Vec<[T; 4]>,
    pub rhs: Vec<T>,
    pub xa: Vec<T>,
    pub xb: Vec<T>,
    pub yy: Vec<T>,
}

impl<T: Num> Fields<T> {
    pub fn zeros(tables: &Tables) -> Fields<T> {
        let z = T::leaf(0.0);
        let (n, faces) = (tables.slots, tables.faces);
        Fields {
            st: [vec![[z; 4]; n], vec![[z; 4]; n]],
            fl: [vec![z; faces], vec![z; faces]],
            grad: vec![[z; 4]; 4 * n],
            pred: vec![[z; 4]; 4 * n],
            own: vec![[z; 4]; 4 * n],
            rhs: vec![z; n],
            xa: vec![z; n],
            xb: vec![z; n],
            yy: vec![z; n],
        }
    }
}

/// (ab_now, ab_before): (1, 0) on a first step, (1.5, 0.5) after.
pub fn weights(first: bool) -> (f64, f64) {
    if first { (1.0, 0.0) } else { (1.5, 0.5) }
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// Both sides of the face are this cell.
    SelfFace,
    Wall(usize),
    Outflow(usize),
    Interior,
}

/// One cell-face entry of a slot.
#[derive(Clone, Copy)]
struct Entry {
    phi: usize,
    /// The other cell's slot (the cell's own for a self face; unused on a boundary).
    other: usize,
    /// This cell is the face's owner side.
    own: bool,
    kind: Kind,
}

impl Entry {
    /// (owner slot, neighbour slot) of an interior face seen from `c`.
    fn pair(&self, c: usize) -> (usize, usize) {
        if self.own { (c, self.other) } else { (self.other, c) }
    }

    /// +1 on the owner side, −1 on the neighbour side.
    fn sign(&self) -> f64 {
        if self.own { 1.0 } else { -1.0 }
    }
}

/// A face's geometry as numbers: S, a, d, λ, t, w.
struct FaceGeo<T> {
    s: [T; 3],
    a: T,
    d: [T; 3],
    lambda: T,
    t: [T; 3],
    w: T,
}

/// The step's constants as numbers.
struct K<T> {
    dt: T,
    half_dt: T,
    two_over_dt: T,
    c2: T,
    inv_c2: T,
    rho_ref: T,
    mu: T,
    bulk: T,
    body: [T; 3],
    ab_now: T,
    ab_before: T,
    zero: T,
    one: T,
}

impl<'a> View<'a> {
    fn val(&self, x: f64) -> f64 {
        if self.rounded { f64::from(x as f32) } else { x }
    }

    fn leaf<T: Num>(&self, x: f64) -> T {
        T::leaf(self.val(x))
    }

    fn xyz<T: Num>(&self, r: [f64; 4]) -> [T; 3] {
        [self.leaf(r[0]), self.leaf(r[1]), self.leaf(r[2])]
    }

    fn consts<T: Num>(&self, ab: (f64, f64)) -> K<T> {
        let c = &self.tables.constants;
        K {
            dt: self.leaf(c.dt),
            half_dt: self.leaf(c.half_dt),
            two_over_dt: self.leaf(c.two_over_dt),
            c2: self.leaf(c.c2),
            inv_c2: self.leaf(c.inv_c2),
            rho_ref: self.leaf(c.rho_ref),
            mu: self.leaf(c.mu),
            bulk: self.leaf(c.bulk),
            body: [self.leaf(c.body[0]), self.leaf(c.body[1]), self.leaf(c.body[2])],
            ab_now: self.leaf(ab.0),
            ab_before: self.leaf(ab.1),
            zero: T::leaf(0.0),
            one: T::leaf(1.0),
        }
    }

    /// The entries of slot `c`, in the table's order.
    fn entries(&self, c: usize) -> Vec<Entry> {
        let t = self.tables;
        let entries_at = t.slots + 1;
        let (from, to) = (t.cell_faces[c] as usize, t.cell_faces[c + 1] as usize);
        (from..to)
            .map(|k| {
                let (e0, e1) = (t.cell_faces[entries_at + 2 * k], t.cell_faces[entries_at + 2 * k + 1]);
                let phi = (e0 & !(NEIGH | SELF | BOUNDARY)) as usize;
                let own = e0 & NEIGH == 0;
                let kind = if e0 & SELF != 0 {
                    Kind::SelfFace
                } else if e0 & BOUNDARY != 0 {
                    let beta = (e1 & !WALL) as usize;
                    if e1 & WALL != 0 { Kind::Wall(beta) } else { Kind::Outflow(beta) }
                } else {
                    Kind::Interior
                };
                Entry { phi, other: e1 as usize, own, kind }
            })
            .collect()
    }

    /// Slot `c`'s vertex points (kind 0 density, 1 velocity): the neighbour's slot and d, rounded as the device holds it.
    fn vertex<T: Num>(&self, c: usize, kind: usize) -> Vec<(usize, [T; 3])> {
        let t = self.tables;
        let at = t.vtx_at + 2 * c + kind;
        let (from, to) = (t.cell_faces[at] as usize, t.cell_faces[at + 1] as usize);
        t.vtx[from..to].iter().map(|&(n, d)| (n as usize, [self.leaf(d[0]), self.leaf(d[1]), self.leaf(d[2])])).collect()
    }

    /// The weight that the vertex points whose paths cross device face `phi` add to it: Σ sign · d·β_c/|d|² over its steps,
    /// β_c from the xyz of GR's rows 0.
    fn path_weight<T: Num>(&self, k: &K<T>, phi: usize, f: &Fields<T>) -> T {
        let t = self.tables;
        let (a, b) = (t.path_ptr[phi] as usize, t.path_ptr[phi + 1] as usize);
        let mut sum = k.zero;
        for step in &t.paths[a..b] {
            let d = self.xyz::<T>([step.d[0], step.d[1], step.d[2], 0.0]);
            let term = (k.one / dot3(d, d)) * dot3(d, xyz(f.grad[4 * step.slot as usize]));
            sum = if step.sign < 0.0 { sum - term } else { sum + term };
        }
        sum
    }

    fn face<T: Num>(&self, phi: usize) -> FaceGeo<T> {
        let g = &self.tables.face_geo;
        let (sa, dl, tw) = (g[3 * phi], g[3 * phi + 1], g[3 * phi + 2]);
        FaceGeo { s: self.xyz(sa), a: self.leaf(sa[3]), d: self.xyz(dl), lambda: self.leaf(dl[3]), t: self.xyz(tw), w: self.leaf(tw[3]) }
    }

    /// The velocity a wall or an inflow face imposes at the step's start (`next` false) or end: U, or U·rise + G·gust
    /// for a started inflow (the device's `imposed`).
    fn imposed<T: Num>(&self, beta: usize, next: bool) -> [T; 3] {
        let at = 3 * self.tables.faces;
        let (u, g) = (self.tables.face_geo[at + beta], self.tables.face_geo[at + self.tables.boundary_faces + beta]);
        if g[3] == 0.0 {
            return self.xyz::<T>(u);
        }
        let (rise, gust) = if next { (self.clock[2], self.clock[3]) } else { (self.clock[0], self.clock[1]) };
        add3(scale3(self.xyz::<T>(u), self.leaf(rise)), scale3(self.xyz::<T>(g), self.leaf(gust)))
    }

    /// (u_wall, p_out) of boundary face β.
    fn boundary<T: Num>(&self, beta: usize) -> ([T; 3], T) {
        let r = self.tables.face_geo[3 * self.tables.faces + beta];
        (self.xyz(r), self.leaf(r[3]))
    }

    fn cell_geo(&self, c: usize, k: usize) -> [f64; 4] {
        self.tables.cell_geo[6 * c + k]
    }

    /// 1/V of slot c.
    fn inv_volume<T: Num>(&self, c: usize) -> T {
        self.leaf(self.cell_geo(c, 0)[3])
    }

    fn volume<T: Num>(&self, c: usize) -> T {
        self.leaf(self.cell_geo(c, 1)[3])
    }

    /// The symmetric matrix stored at `CG[6c+k]`, `CG[6c+k+1]` times `b`.
    fn sym<T: Num>(&self, c: usize, k: usize, b: [T; 3]) -> [T; 3] {
        let (r0, r1) = (self.cell_geo(c, k), self.cell_geo(c, k + 1));
        let (xx, xy, xz) = (self.leaf::<T>(r0[0]), self.leaf::<T>(r0[1]), self.leaf::<T>(r0[2]));
        let (yy, yz, zz) = (self.leaf::<T>(r1[0]), self.leaf::<T>(r1[1]), self.leaf::<T>(r1[2]));
        [T::sum(&[xx * b[0], xy * b[1], xz * b[2]]), T::sum(&[xy * b[0], yy * b[1], yz * b[2]]), T::sum(&[xz * b[0], yz * b[1], zz * b[2]])]
    }
}

/// The share of the two linear extrapolations in a face pressure, the CPU's.
const SHARE: f64 = fieldcraft_fv::flux::EXTRAPOLATION_SHARE;

fn xyz<T: Num>(r: [T; 4]) -> [T; 3] {
    [r[0], r[1], r[2]]
}

fn v4<T: Num>(v: [T; 3], w: T) -> [T; 4] {
    [v[0], v[1], v[2], w]
}

fn div3<T: Num>(v: [T; 3], s: T) -> [T; 3] {
    [v[0] / s, v[1] / s, v[2] / s]
}

/// Each component times ±2ⁿ.
fn exact3<T: Num>(v: [T; 3], k: f64) -> [T; 3] {
    [v[0].scale2(k), v[1].scale2(k), v[2].scale2(k)]
}

/// λ a + (1 − λ) b per component.
fn blend3<T: Num>(k: &K<T>, lambda: T, a: [T; 3], b: [T; 3]) -> [T; 3] {
    let mu = k.one - lambda;
    [lambda * a[0] + mu * b[0], lambda * a[1] + mu * b[1], lambda * a[2] + mu * b[2]]
}

/// The velocity of a stored state: ST.xyz / (ρ_ref + ρ′).
fn velocity<T: Num>(k: &K<T>, st: [T; 4]) -> [T; 3] {
    div3(xyz(st), k.rho_ref + st[3])
}

/// The viscous traction on a face from three rows of the velocity gradient and the velocity difference.
fn stress_dot<T: Num>(k: &K<T>, g: [[T; 3]; 3], du: [T; 3], d: [T; 3], w: T, s: [T; 3]) -> [T; 3] {
    let mut h = [[k.zero; 3]; 3];
    for i in 0..3 {
        let c = (du[i] - dot3(g[i], d)) * w;
        h[i] = add3(g[i], scale3(d, c));
    }
    let tr = T::sum(&[h[0][0], h[1][1], h[2][2]]);
    let mut tau = [[k.zero; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            tau[i][j] = k.mu * (h[i][j] + h[j][i]);
        }
        tau[i][i] = tau[i][i] + k.bulk * tr;
    }
    [dot3(tau[0], s), dot3(tau[1], s), dot3(tau[2], s)]
}

/// The pressure integral Σ ±(q S) and the fit sum Σ d (a/2) r of a cell, from the GR rows (K2's pressure lines).
fn pressure_terms<T: Num>(v: &View, k: &K<T>, c: usize, f: &Fields<T>) -> ([T; 3], [T; 3]) {
    let gp = |i: usize| [f.grad[4 * i][3], f.grad[4 * i + 1][3], f.grad[4 * i + 2][3]];
    let (gpc, g1, p) = (gp(c), xyz(f.grad[4 * c + 3]), f.grad[4 * c + 3][3]);
    let (mut pint, mut bf2) = ([k.zero; 3], [k.zero; 3]);
    for e in v.entries(c) {
        let fg = v.face::<T>(e.phi);
        match e.kind {
            Kind::SelfFace => {}
            Kind::Wall(_) => {
                let q = dot3(gpc, fg.d);
                pint = add3(pint, scale3(fg.s, q));
            }
            Kind::Outflow(b) => {
                let (_, pb) = v.boundary::<T>(b);
                let q = pb - p;
                pint = add3(pint, scale3(fg.s, q));
                bf2 = add3(bf2, scale3(fg.d, fg.a * (q - dot3(g1, fg.d))));
            }
            Kind::Interior => {
                let (io, inn) = e.pair(c);
                let (gp_o, gp_n) = (gp(io), gp(inn));
                let (g1_o, g1_n) = (xyz(f.grad[4 * io + 3]), xyz(f.grad[4 * inn + 3]));
                let (p_o, p_n) = (f.grad[4 * io + 3][3], f.grad[4 * inn + 3][3]);
                let dpf = p_n - p_o;
                let slope = dot3(gp_o, fg.t) + dot3(gp_n, sub3(fg.t, fg.d));
                let qo = dpf.scale2(0.5) + slope.scale2(0.5 * SHARE);
                let q = if e.own { qo } else { qo - dpf };
                pint = add3(pint, exact3(scale3(fg.s, q), e.sign()));
                let r1 = dpf - dot3(add3(g1_o, g1_n), fg.d).scale2(0.5);
                bf2 = add3(bf2, scale3(fg.d, fg.a.scale2(0.5) * r1));
            }
        }
    }
    (pint, bf2)
}

/// K1: velocity and pressure gradients, the fit of the pressure differences, the convection and its AB2.
pub fn gradients<T: Num>(v: &View, s: usize, ab: (f64, f64), f: &mut Fields<T>) {
    let k = v.consts::<T>(ab);
    for c in 0..v.tables.slots {
        let st = f.st[s][c];
        let u = velocity(&k, st);
        let (mut bu, mut bp, mut bf, mut conv) = ([[k.zero; 3]; 3], [k.zero; 3], [k.zero; 3], [k.zero; 3]);
        for e in v.entries(c) {
            let fg = v.face::<T>(e.phi);
            match e.kind {
                Kind::SelfFace => {}
                Kind::Wall(b) => {
                    let uw = v.imposed::<T>(b, false);
                    let du = sub3(uw, u);
                    for i in 0..3 {
                        bu[i] = add3(bu[i], scale3(fg.d, fg.w * du[i]));
                    }
                    conv = add3(conv, scale3(uw, f.fl[s][e.phi]));
                }
                Kind::Outflow(b) => {
                    let (_, pb) = v.boundary::<T>(b);
                    let dpb = pb - k.c2 * st[3];
                    bp = add3(bp, scale3(fg.d, fg.w * dpb));
                    bf = add3(bf, scale3(fg.d, fg.a * dpb));
                    conv = add3(conv, scale3(u, f.fl[s][e.phi]));
                }
                Kind::Interior => {
                    let so = f.st[s][e.other];
                    let uo = velocity(&k, so);
                    let du = sub3(uo, u);
                    let dc = exact3(fg.d, e.sign());
                    for i in 0..3 {
                        bu[i] = add3(bu[i], scale3(dc, fg.w * du[i]));
                    }
                    let dpr = k.c2 * (so[3] - st[3]);
                    bp = add3(bp, scale3(dc, fg.w * dpr));
                    bf = add3(bf, scale3(dc, fg.a.scale2(0.5) * dpr));
                    let mean = exact3(add3(u, uo), 0.5);
                    conv = add3(conv, exact3(scale3(mean, f.fl[s][e.phi]), e.sign()));
                }
            }
        }
        for (n, d) in v.vertex::<T>(c, 1) {
            let du = sub3(velocity(&k, f.st[s][n]), u);
            let w = k.one / dot3(d, d);
            for i in 0..3 {
                bu[i] = add3(bu[i], scale3(d, w * du[i]));
            }
        }
        for (n, d) in v.vertex::<T>(c, 0) {
            let w = k.one / dot3(d, d);
            bp = add3(bp, scale3(d, w * (k.c2 * (f.st[s][n][3] - st[3]))));
        }
        let gp = v.sym(c, 0, bp);
        for i in 0..3 {
            f.grad[4 * c + i] = v4(v.sym(c, 2, bu[i]), gp[i]);
        }
        f.grad[4 * c + 3] = v4(v.sym(c, 4, bf), k.c2 * st[3]);
        let old = xyz(f.own[4 * c + 1]);
        f.own[4 * c] = v4(sub3(scale3(conv, k.ab_now), scale3(old, k.ab_before)), k.zero);
        f.own[4 * c + 1] = v4(conv, k.zero);
    }
}

/// K2: the pressure and viscous forces, the first prediction and the second fit.
pub fn forces<T: Num>(v: &View, s: usize, ab: (f64, f64), f: &mut Fields<T>) {
    let k = v.consts::<T>(ab);
    for c in 0..v.tables.slots {
        let st = f.st[s][c];
        let rho = k.rho_ref + st[3];
        let u = velocity(&k, st);
        let rows = [xyz(f.grad[4 * c]), xyz(f.grad[4 * c + 1]), xyz(f.grad[4 * c + 2])];
        let mut visc = [k.zero; 3];
        for e in v.entries(c) {
            let fg = v.face::<T>(e.phi);
            match e.kind {
                Kind::SelfFace | Kind::Outflow(_) => {}
                Kind::Wall(b) => {
                    let uw = v.imposed::<T>(b, false);
                    visc = add3(visc, stress_dot(&k, rows, sub3(uw, u), fg.d, fg.w, fg.s));
                }
                Kind::Interior => {
                    let (io, inn) = e.pair(c);
                    let (u_o, u_n) = (velocity(&k, f.st[s][io]), velocity(&k, f.st[s][inn]));
                    let r = [0, 1, 2].map(|i| blend3(&k, fg.lambda, xyz(f.grad[4 * io + i]), xyz(f.grad[4 * inn + i])));
                    visc = add3(visc, exact3(stress_dot(&k, r, sub3(u_n, u_o), fg.d, fg.w, fg.s), e.sign()));
                }
            }
        }
        let (pint, bf2) = pressure_terms(v, &k, c, f);
        let p = f.grad[4 * c + 3][3];
        let (inv_v, vol) = (v.inv_volume::<T>(c), v.volume::<T>(c));
        let gg = scale3(pint, inv_v);
        let rest = add3(visc, scale3(k.body, rho * vol));
        let rest_ab = sub3(scale3(rest, k.ab_now), scale3(xyz(f.own[4 * c + 2]), k.ab_before));
        let ahead = add3(xyz(st), scale3(scale3(sub3(rest_ab, xyz(f.own[4 * c])), inv_v), k.dt));
        let b = add3(xyz(st), scale3(scale3(sub3(rest_ab, exact3(xyz(f.own[4 * c + 1]), 0.5)), inv_v), k.dt));
        let old = f.st[1 - s][c];
        f.pred[4 * c] = v4(sub3(ahead, scale3(gg, k.dt)), p);
        f.pred[4 * c + 1] = v4(v.sym(c, 4, bf2), st[3].scale2(2.0) - old[3]);
        f.pred[4 * c + 2] = v4(ahead, k.zero);
        f.pred[4 * c + 3] = [k.zero; 4];
        f.own[4 * c] = v4(b, k.zero);
        f.own[4 * c + 2] = v4(rest, k.zero);
    }
}

/// FM: β_c = A_c⁻¹ W_c of the predicted momentum into the xyz of GR's rows 0 (the velocity-gradient rows are dead here).
pub fn flux_moments<T: Num>(v: &View, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let mh = xyz(f.pred[4 * c]);
        let rho_a = k.rho_ref + f.pred[4 * c + 1][3];
        let mut w = [k.zero; 3];
        for e in v.entries(c) {
            let fg = v.face::<T>(e.phi);
            match e.kind {
                Kind::SelfFace | Kind::Outflow(_) => {}
                Kind::Wall(b) => {
                    let uw = v.imposed::<T>(b, true);
                    w = add3(w, scale3(fg.d, dot3(mh, fg.s) - rho_a * dot3(uw, fg.s)));
                }
                Kind::Interior => {
                    let (io, inn) = e.pair(c);
                    let jump = dot3(fg.s, sub3(xyz(f.pred[4 * io]), xyz(f.pred[4 * inn])));
                    let beside = if e.own { fg.t } else { sub3(fg.t, fg.d) };
                    w = add3(w, scale3(beside, jump.scale2(0.5 * SHARE)));
                }
            }
        }
        let beta = v.sym(c, 0, w);
        f.grad[4 * c] = v4(beta, f.grad[4 * c][3]);
    }
}

/// FR: the face fluxes F* and the Helmholtz right side. Serves both passes.
pub fn flux_rhs<T: Num>(v: &View, s: usize, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let mh = xyz(f.pred[4 * c]);
        let ph = f.pred[4 * c][3];
        let g2 = xyz(f.pred[4 * c + 1]);
        let rho_a = k.rho_ref + f.pred[4 * c + 1][3];
        let g1 = xyz(f.grad[4 * c + 3]);
        let beta = xyz(f.grad[4 * c]);
        let mut net = k.zero;
        for e in v.entries(c) {
            let fg = v.face::<T>(e.phi);
            let fs = match e.kind {
                Kind::SelfFace => {
                    f.fl[1 - s][e.phi] = dot3(mh, fg.s);
                    continue;
                }
                Kind::Wall(b) => {
                    let uw = v.imposed::<T>(b, true);
                    rho_a * dot3(uw, fg.s)
                }
                Kind::Outflow(b) => {
                    let (_, pb) = v.boundary::<T>(b);
                    let r2 = ((pb - ph) - dot3(g1, fg.d)) - dot3(g2, fg.d);
                    (dot3(mh, fg.s) + fg.w * dot3(fg.d, beta)) - k.dt * (fg.a * r2)
                }
                Kind::Interior => {
                    let (io, inn) = e.pair(c);
                    let (mh_o, mh_n) = (xyz(f.pred[4 * io]), xyz(f.pred[4 * inn]));
                    let (ph_o, ph_n) = (f.pred[4 * io][3], f.pred[4 * inn][3]);
                    let (g1_o, g1_n) = (xyz(f.grad[4 * io + 3]), xyz(f.grad[4 * inn + 3]));
                    let (g2_o, g2_n) = (xyz(f.pred[4 * io + 1]), xyz(f.pred[4 * inn + 1]));
                    let r2 = ((ph_n - ph_o) - dot3(add3(g1_o, g1_n), fg.d).scale2(0.5)) - dot3(add3(g2_o, g2_n), fg.d).scale2(0.5);
                    let (b_o, b_n) = (xyz(f.grad[4 * io]), xyz(f.grad[4 * inn]));
                    let mid = dot3(add3(mh_o, mh_n), fg.s).scale2(0.5);
                    (mid + (fg.w * dot3(fg.d, add3(b_o, b_n)) + v.path_weight(&k, e.phi, f))) - k.dt * (fg.a * r2)
                }
            };
            if e.kind != Kind::Interior || e.own {
                f.fl[1 - s][e.phi] = fs;
            }
            net = net + (fs + f.fl[s][e.phi]).scale2(e.sign());
        }
        let m_c = v.leaf::<T>(v.cell_geo(c, 2)[3]);
        f.rhs[c] = net.scale2(-1.0) * k.two_over_dt - m_c * f.pred[4 * c + 3][3];
    }
}

/// S: sweep `i` (0-based) of the Chebyshev iteration; the result of the last sweep is in `xa`.
pub fn sweep<T: Num>(v: &View, i: usize, f: &mut Fields<T>) {
    let t = v.tables;
    let first = i == 0;
    let (beta, alpha) = (v.leaf::<T>(t.coef[i].0), v.leaf::<T>(t.coef[i].1));
    let zero = T::leaf(0.0);
    let next_is_a = (t.iterations() - 1 - i).is_multiple_of(2);
    let mut next = std::mem::take(if next_is_a { &mut f.xa } else { &mut f.xb });
    let cur = if next_is_a { &f.xb } else { &f.xa };
    let xval = |q: usize| if first { zero } else { cur[q] };
    let old_zero = i <= 1;
    let swf = |sl: usize, k: usize| t.sweep_f[3 * sl + k];
    for g in 0..t.line_tbl.len() / CHUNK_WORDS {
        let rec = &t.line_tbl[CHUNK_WORDS * g..CHUNK_WORDS * (g + 1)];
        let (base, lines) = (rec[0] as usize, rec[2] as usize);
        for lane in 0..lines {
            let len = rec[4 + lane] as usize;
            let mut y = zero;
            for l in 0..len {
                let sl = base + l * LANES + lane;
                let r = swf(sl, 0);
                let x = xval(sl);
                let mut ax = v.leaf::<T>(r[0]) * x;
                if l > 0 {
                    ax = ax + v.leaf::<T>(r[1]).scale2(-1.0) * (x - xval(sl - LANES));
                }
                if l + 1 < len {
                    ax = ax + v.leaf::<T>(swf(sl + LANES, 0)[1]).scale2(-1.0) * (x - xval(sl + LANES));
                }
                for lat in 0..LATERALS {
                    let a = swf(sl, 1 + lat / 4)[lat % 4];
                    ax = ax + v.leaf::<T>(a) * (x - xval(t.sweep_i[LATERALS * sl + lat] as usize));
                }
                y = (f.rhs[sl] - ax) - v.leaf::<T>(r[2]) * y;
                f.yy[sl] = y;
            }
            let (mut z, mut e_next) = (zero, zero);
            for l in (0..len).rev() {
                let sl = base + l * LANES + lane;
                let r = swf(sl, 0);
                z = (f.yy[sl] - e_next * z) * v.leaf::<T>(r[3]);
                e_next = v.leaf::<T>(r[1]);
                let x = xval(sl);
                let dprev = x - if old_zero { zero } else { next[sl] };
                next[sl] = x + beta * dprev + alpha * z;
            }
        }
    }
    if next_is_a {
        f.xa = next;
    } else {
        f.xb = next;
    }
}

/// The device's solve: `tables.iterations()` sweeps.
pub fn sweeps<T: Num>(v: &View, f: &mut Fields<T>) {
    for i in 0..v.tables.iterations() {
        sweep(v, i, f);
    }
}

/// Q1: the half-step pressure of pass 1, its gradient and the fit.
pub fn pass_gradients<T: Num>(v: &View, s: usize, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let e_c = f.xa[c];
        let st_w = f.st[s][c][3];
        let ph = k.c2 * st_w + e_c.scale2(0.5);
        let (mut bp, mut bf) = ([k.zero; 3], [k.zero; 3]);
        for e in v.entries(c) {
            let fg = v.face::<T>(e.phi);
            match e.kind {
                Kind::SelfFace | Kind::Wall(_) => {}
                Kind::Outflow(b) => {
                    let (_, pb) = v.boundary::<T>(b);
                    let dpb = pb - ph;
                    bp = add3(bp, scale3(fg.d, fg.w * dpb));
                    bf = add3(bf, scale3(fg.d, fg.a * dpb));
                }
                Kind::Interior => {
                    let dc = exact3(fg.d, e.sign());
                    let dph = k.c2 * (f.st[s][e.other][3] - st_w) + (f.xa[e.other] - e_c).scale2(0.5);
                    bp = add3(bp, scale3(dc, fg.w * dph));
                    bf = add3(bf, scale3(dc, fg.a.scale2(0.5) * dph));
                }
            }
        }
        for (n, d) in v.vertex::<T>(c, 0) {
            let w = k.one / dot3(d, d);
            let dph = k.c2 * (f.st[s][n][3] - st_w) + (f.xa[n] - e_c).scale2(0.5);
            bp = add3(bp, scale3(d, w * dph));
        }
        let gp = v.sym(c, 0, bp);
        for (i, &g) in gp.iter().enumerate() {
            f.grad[4 * c + i] = [k.zero, k.zero, k.zero, g];
        }
        f.grad[4 * c + 3] = v4(v.sym(c, 4, bf), ph);
    }
}

/// Q2: pass 1's momentum and velocity, and the second fit.
pub fn pass_predict<T: Num>(v: &View, s: usize, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let (pint, bf2) = pressure_terms(v, &k, c, f);
        let grad = scale3(pint, v.inv_volume::<T>(c));
        let e = f.xa[c];
        let m1 = sub3(xyz(f.pred[4 * c + 2]), scale3(grad, k.dt));
        let u1 = div3(m1, k.rho_ref + (f.st[s][c][3] + e * k.inv_c2));
        f.pred[4 * c + 1] = v4(v.sym(c, 4, bf2), f.pred[4 * c + 1][3]);
        f.pred[4 * c + 3] = v4(u1, e);
        f.own[4 * c + 3] = v4(grad, k.zero);
    }
}

/// Q3: pass 1's flux correction, the convection of the predicted state, and pass 2's momentum.
pub fn pass_convect<T: Num>(v: &View, s: usize, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let (u1, e) = (xyz(f.pred[4 * c + 3]), f.pred[4 * c + 3][3]);
        let mut conv = [k.zero; 3];
        for en in v.entries(c) {
            let fl_new = f.fl[1 - s][en.phi];
            match en.kind {
                Kind::SelfFace => {}
                Kind::Wall(b) => {
                    let uw = v.imposed::<T>(b, true);
                    conv = add3(conv, scale3(uw, fl_new));
                }
                Kind::Outflow(_) => {
                    let fg = v.face::<T>(en.phi);
                    let f1 = fl_new - k.half_dt * (fg.a * (k.zero - e));
                    conv = add3(conv, scale3(u1, f1));
                }
                Kind::Interior => {
                    let fg = v.face::<T>(en.phi);
                    let (io, inn) = en.pair(c);
                    let (e_o, e_n) = (f.pred[4 * io + 3][3], f.pred[4 * inn + 3][3]);
                    let (u_o, u_n) = (xyz(f.pred[4 * io + 3]), xyz(f.pred[4 * inn + 3]));
                    let f1 = fl_new - k.half_dt * (fg.a * (e_n - e_o));
                    conv = add3(conv, exact3(scale3(exact3(add3(u_o, u_n), 0.5), f1), en.sign()));
                }
            }
        }
        let ahead2 = sub3(xyz(f.own[4 * c]), scale3(conv, k.half_dt * v.inv_volume::<T>(c)));
        f.pred[4 * c] = v4(sub3(ahead2, scale3(xyz(f.own[4 * c + 3]), k.dt)), f.grad[4 * c + 3][3]);
        f.pred[4 * c + 2] = v4(ahead2, k.zero);
    }
}

/// Q5: pass 2's flux correction and the pressure fit of the last gradient.
pub fn final_flux<T: Num>(v: &View, s: usize, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let e_c = f.xa[c];
        let p0 = f.pred[4 * c][3];
        let ph = p0 + e_c.scale2(0.5);
        let mut bp = [k.zero; 3];
        for en in v.entries(c) {
            let fg = v.face::<T>(en.phi);
            match en.kind {
                Kind::SelfFace | Kind::Wall(_) => {}
                Kind::Outflow(b) => {
                    let (_, pb) = v.boundary::<T>(b);
                    f.fl[1 - s][en.phi] = f.fl[1 - s][en.phi] - k.half_dt * (fg.a * (k.zero - e_c));
                    bp = add3(bp, scale3(fg.d, fg.w * (pb - ph)));
                }
                Kind::Interior => {
                    let dc = exact3(fg.d, en.sign());
                    let dph = (f.pred[4 * en.other][3] - p0) + (f.xa[en.other] - e_c).scale2(0.5);
                    bp = add3(bp, scale3(dc, fg.w * dph));
                    if en.own {
                        f.fl[1 - s][en.phi] = f.fl[1 - s][en.phi] - k.half_dt * (fg.a * (f.xa[en.other] - e_c));
                    }
                }
            }
        }
        for (n, d) in v.vertex::<T>(c, 0) {
            let w = k.one / dot3(d, d);
            let dph = (f.pred[4 * n][3] - p0) + (f.xa[n] - e_c).scale2(0.5);
            bp = add3(bp, scale3(d, w * dph));
        }
        let gp = v.sym(c, 0, bp);
        for (i, &g) in gp.iter().enumerate() {
            f.grad[4 * c + i] = [k.zero, k.zero, k.zero, g];
        }
        f.grad[4 * c + 3] = [k.zero, k.zero, k.zero, ph];
    }
}

/// Q6: the state at tⁿ⁺¹ into the other parity's buffer.
pub fn final_state<T: Num>(v: &View, s: usize, f: &mut Fields<T>) {
    let k = v.consts::<T>((1.0, 0.0));
    for c in 0..v.tables.slots {
        let (pint, _) = pressure_terms(v, &k, c, f);
        let grad = scale3(pint, v.inv_volume::<T>(c));
        let m = sub3(xyz(f.pred[4 * c + 2]), scale3(grad, k.dt));
        let rho = f.st[s][c][3] + (f.pred[4 * c + 3][3] + f.xa[c]) * k.inv_c2;
        f.st[1 - s][c] = v4(m, rho);
    }
}

/// One step with parity `s`; `solve` fills `xa` from `rhs` (both by slot). The caller flips `s`.
pub fn step<T: Num>(v: &View, s: usize, first: bool, f: &mut Fields<T>, solve: &mut dyn FnMut(&View, &mut Fields<T>)) {
    let ab = weights(first);
    gradients(v, s, ab, f);
    forces(v, s, ab, f);
    flux_moments(v, f);
    flux_rhs(v, s, f);
    solve(v, f);
    pass_gradients(v, s, f);
    pass_predict(v, s, f);
    pass_convect(v, s, f);
    flux_moments(v, f);
    flux_rhs(v, s, f);
    solve(v, f);
    final_flux(v, s, f);
    final_state(v, s, f);
}
