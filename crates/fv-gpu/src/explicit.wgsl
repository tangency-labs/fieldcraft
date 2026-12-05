// The explicit-stage kernels of the finite-volume step: `gradients` and `forces`, and the helpers the projection stage shares.
// They fuse the CPU's fields_into, the least-squares and difference fits, convection_into, face stresses and the AB2 predictions.
// Sources: Kim & Moin 1985; van Kan 1986; Ferziger, Peric & Street 2020 sec. 9.6-9.8; Morinishi et al. 1998.
const BETA: u32 = 0x7fffffffu;

struct Face { s: vec3<f32>, a: f32, d: vec3<f32>, lambda: f32, t: vec3<f32>, w: f32 }

fn face_at(phi: u32) -> Face {
    let sa = face_geo[3u * phi];
    let dl = face_geo[3u * phi + 1u];
    let tw = face_geo[3u * phi + 2u];
    return Face(sa.xyz, sa.w, dl.xyz, dl.w, tw.xyz, tw.w);
}

// The boundary record of a boundary entry's second word: (u_wall, p_out).
fn boundary_at(e1: u32) -> vec4<f32> {
    return face_geo[P.bface_at + (e1 & BETA)];
}

// The velocity a wall or an inflow face imposes at the clock time k = (rise, gust): U, or U·rise + G·gust for a started inflow.
fn imposed(e1: u32, k: vec2<f32>) -> vec3<f32> {
    let u = face_geo[P.bface_at + (e1 & BETA)].xyz;
    let g = face_geo[P.gust_at + (e1 & BETA)];
    if g.w == 0.0 { return u; }
    return u * k.x + g.xyz * k.y;
}

// The velocity of a stored state (m, rho').
fn vel(s: vec4<f32>) -> vec3<f32> {
    return s.xyz / (P.rho_ref + s.w);
}

fn row_of(k: u32, c: u32) -> vec3<f32> {
    return grad[4u * c + k].xyz;
}

fn gradp_of(c: u32) -> vec3<f32> {
    return vec3<f32>(grad[4u * c].w, grad[4u * c + 1u].w, grad[4u * c + 2u].w);
}

// The viscous traction on a face from the velocity gradient's rows and the velocity difference.
fn stress_dot(g0: vec3<f32>, g1: vec3<f32>, g2: vec3<f32>, du: vec3<f32>, d: vec3<f32>, w: f32, s: vec3<f32>) -> vec3<f32> {
    let h0 = g0 + d * ((du.x - dot(g0, d)) * w);
    let h1 = g1 + d * ((du.y - dot(g1, d)) * w);
    let h2 = g2 + d * ((du.z - dot(g2, d)) * w);
    let tr = h0.x + h1.y + h2.z;
    let t0 = vec3<f32>(P.mu * (h0.x + h0.x) + P.bulk * tr, P.mu * (h0.y + h1.x), P.mu * (h0.z + h2.x));
    let t1 = vec3<f32>(P.mu * (h1.x + h0.y), P.mu * (h1.y + h1.y) + P.bulk * tr, P.mu * (h1.z + h2.y));
    let t2 = vec3<f32>(P.mu * (h2.x + h0.z), P.mu * (h2.y + h1.z), P.mu * (h2.z + h2.z) + P.bulk * tr);
    return vec3<f32>(dot(t0, s), dot(t1, s), dot(t2, s));
}

struct Pressure { integral: vec3<f32>, fit: vec3<f32> }

// The pressure integral and the fit sum of slot c from the pressure rows of `grad`; shared by forces, pass_predict, final_state.
fn pressure_terms(c: u32) -> Pressure {
    let gpc = gradp_of(c);
    let g1c = grad[4u * c + 3u].xyz;
    let p = grad[4u * c + 3u].w;
    var integral = vec3<f32>(0.0);
    var fit = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let fc = face_at(e0 & FACE);
        if (e0 & BOUNDARY) != 0u {
            if (e1 & WALL) != 0u {
                integral += fc.s * dot(gpc, fc.d);
            } else {
                let q = boundary_at(e1).w - p;
                integral += fc.s * q;
                fit += fc.d * (fc.a * (q - dot(g1c, fc.d)));
            }
            continue;
        }
        let owner = (e0 & NEIGH) == 0u;
        let io = select(e1, c, owner);
        let nn = select(c, e1, owner);
        let sg = select(-1.0, 1.0, owner);
        let g1o = grad[4u * io + 3u];
        let g1n = grad[4u * nn + 3u];
        let dpf = g1n.w - g1o.w;
        let slope = dot(gradp_of(io), fc.t) + dot(gradp_of(nn), fc.t - fc.d);
        let qo = 0.5 * dpf + (0.5 * SHARE) * slope;
        let q = select(qo - dpf, qo, owner);
        integral += (fc.s * q) * sg;
        let r1 = dpf - 0.5 * dot(g1o.xyz + g1n.xyz, fc.d);
        fit += fc.d * ((0.5 * fc.a) * r1);
    }
    return Pressure(integral, fit);
}

// Velocity and pressure gradients, the fit of the pressure differences, the convection and its AB2 combination.
@compute @workgroup_size(WG)
fn gradients(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let sc = st[c];
    let u = vel(sc);
    var bu0 = vec3<f32>(0.0);
    var bu1 = vec3<f32>(0.0);
    var bu2 = vec3<f32>(0.0);
    var bp = vec3<f32>(0.0);
    var bf = vec3<f32>(0.0);
    var conv = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let phi = e0 & FACE;
        let fc = face_at(phi);
        if (e0 & BOUNDARY) != 0u {
            let b = boundary_at(e1);
            if (e1 & WALL) != 0u {
                let ub = imposed(e1, T.now);
                let du = ub - u;
                bu0 += fc.d * (fc.w * du.x);
                bu1 += fc.d * (fc.w * du.y);
                bu2 += fc.d * (fc.w * du.z);
                conv += ub * fl[phi];
            } else {
                let dpb = b.w - P.c2 * sc.w;
                bp += fc.d * (fc.w * dpb);
                bf += fc.d * (fc.a * dpb);
                conv += u * fl[phi];
            }
            continue;
        }
        let owner = (e0 & NEIGH) == 0u;
        let sg = select(-1.0, 1.0, owner);
        let so = st[e1];
        let uo = vel(so);
        let du = uo - u;
        let dc = fc.d * sg;
        bu0 += dc * (fc.w * du.x);
        bu1 += dc * (fc.w * du.y);
        bu2 += dc * (fc.w * du.z);
        let dpr = P.c2 * (so.w - sc.w);
        bp += dc * (fc.w * dpr);
        bf += dc * ((0.5 * fc.a) * dpr);
        conv += ((0.5 * (u + uo)) * fl[phi]) * sg;
    }
    // The vertex points of the rank-deficient cells (a5), after the face points as the CPU adds them. The difference fit
    // (cell_geo rows 4 and 5) needs none: a5 changes only its inverse, and its wall faces carry a zero difference.
    let ur = vtx_range(c, 1u);
    for (var q = ur.x; q < ur.y; q += 1u) {
        let d = vtx[q].xyz;
        let du = vel(st[vtx_slot(q)]) - u;
        let w = vtx_weight(d);
        bu0 += d * (w * du.x);
        bu1 += d * (w * du.y);
        bu2 += d * (w * du.z);
    }
    let pr = vtx_range(c, 0u);
    for (var q = pr.x; q < pr.y; q += 1u) {
        let d = vtx[q].xyz;
        bp += d * (vtx_weight(d) * (P.c2 * (st[vtx_slot(q)].w - sc.w)));
    }
    let gp = sym(0u, c, bp);
    grad[4u * c] = vec4<f32>(sym(2u, c, bu0), gp.x);
    grad[4u * c + 1u] = vec4<f32>(sym(2u, c, bu1), gp.y);
    grad[4u * c + 2u] = vec4<f32>(sym(2u, c, bu2), gp.z);
    grad[4u * c + 3u] = vec4<f32>(sym(4u, c, bf), P.c2 * sc.w);
    own[4u * c] = vec4<f32>(conv * P.ab_now - own[4u * c + 1u].xyz * P.ab_before, 0.0);
    own[4u * c + 1u] = vec4<f32>(conv, 0.0);
}

// The pressure and viscous forces, the first prediction of the momentum and the second fit.
@compute @workgroup_size(WG)
fn forces(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let sc = st[c];
    let rho = P.rho_ref + sc.w;
    let u = vel(sc);
    let r0 = row_of(0u, c);
    let r1 = row_of(1u, c);
    let r2 = row_of(2u, c);
    var visc = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let fc = face_at(e0 & FACE);
        if (e0 & BOUNDARY) != 0u {
            if (e1 & WALL) != 0u {
                visc += stress_dot(r0, r1, r2, imposed(e1, T.now) - u, fc.d, fc.w, fc.s);
            }
            continue;
        }
        let owner = (e0 & NEIGH) == 0u;
        let io = select(e1, c, owner);
        let nn = select(c, e1, owner);
        let sg = select(-1.0, 1.0, owner);
        let du = vel(st[nn]) - vel(st[io]);
        let rr0 = fc.lambda * row_of(0u, io) + (1.0 - fc.lambda) * row_of(0u, nn);
        let rr1 = fc.lambda * row_of(1u, io) + (1.0 - fc.lambda) * row_of(1u, nn);
        let rr2 = fc.lambda * row_of(2u, io) + (1.0 - fc.lambda) * row_of(2u, nn);
        visc += stress_dot(rr0, rr1, rr2, du, fc.d, fc.w, fc.s) * sg;
    }
    let pt = pressure_terms(c);
    let inv_v = cell_geo[6u * c].w;
    let vol = cell_geo[6u * c + 1u].w;
    let gg = pt.integral * inv_v;
    let rest = visc + P.body.xyz * (rho * vol);
    let rest_ab = rest * P.ab_now - own[4u * c + 2u].xyz * P.ab_before;
    let ahead = sc.xyz + ((rest_ab - own[4u * c].xyz) * inv_v) * P.dt;
    let b = sc.xyz + ((rest_ab - 0.5 * own[4u * c + 1u].xyz) * inv_v) * P.dt;
    pred[4u * c] = vec4<f32>(ahead - gg * P.dt, grad[4u * c + 3u].w);
    pred[4u * c + 1u] = vec4<f32>(sym(4u, c, pt.fit), 2.0 * sc.w - st_alt[c].w);
    pred[4u * c + 2u] = vec4<f32>(ahead, 0.0);
    pred[4u * c + 3u] = vec4<f32>(0.0);
    own[4u * c] = vec4<f32>(b, 0.0);
    own[4u * c + 2u] = vec4<f32>(rest, 0.0);
}
