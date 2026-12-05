// The projection-stage kernels of the finite-volume step: the Helmholtz right side, the half-step pressure and its fits,
// the predicted convection, and the final flux and state. They fuse the CPU's pass-1 and pass-2 stencil loops of `Solver::step`.
// Sources: Kim & Moin 1985; van Kan 1986; Ferziger, Peric & Street 2020 sec. 9.6-9.8; Morinishi et al. 1998.

// β_c = A_c⁻¹ W_c of a pass's predicted momentum, into grad[4c+k].xyz (the velocity-gradient rows are dead here): the moments
// of the face-pressure extrapolations whose transpose is the mass flux (`fieldcraft_fv::flux::transposed_mass_flux_into`).
@compute @workgroup_size(WG)
fn flux_moments(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let mh = pred[4u * c].xyz;
    let rho_a = P.rho_ref + pred[4u * c + 1u].w;
    var w = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let fc = face_at(e0 & FACE);
        if (e0 & BOUNDARY) != 0u {
            if (e1 & WALL) != 0u {
                w += fc.d * (dot(mh, fc.s) - rho_a * dot(imposed(e1, T.next), fc.s));
            }
            continue;
        }
        let owner = (e0 & NEIGH) == 0u;
        let io = select(e1, c, owner);
        let nn = select(c, e1, owner);
        let jump = dot(fc.s, pred[4u * io].xyz - pred[4u * nn].xyz);
        w += select(fc.t - fc.d, fc.t, owner) * ((0.5 * SHARE) * jump);
    }
    grad[4u * c] = vec4<f32>(sym(0u, c, w), grad[4u * c].w);
}

// The face fluxes F* of a pass and the Helmholtz right side; one kernel for both passes.
@compute @workgroup_size(WG)
fn flux_rhs(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let pc = pred[4u * c];
    let mh = pc.xyz;
    let ph = pc.w;
    let pc1 = pred[4u * c + 1u];
    let g2 = pc1.xyz;
    let rho_a = P.rho_ref + pc1.w;
    let g1 = grad[4u * c + 3u].xyz;
    let beta = grad[4u * c].xyz;
    var net = 0.0;
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        let phi = e0 & FACE;
        let fc = face_at(phi);
        if (e0 & SELF) != 0u {
            fl_alt[phi] = dot(mh, fc.s);
            continue;
        }
        var fs = 0.0;
        var sg = 1.0;
        var store = true;
        if (e0 & BOUNDARY) != 0u {
            let b = boundary_at(e1);
            if (e1 & WALL) != 0u {
                fs = rho_a * dot(imposed(e1, T.next), fc.s);
            } else {
                let r2 = ((b.w - ph) - dot(g1, fc.d)) - dot(g2, fc.d);
                fs = (dot(mh, fc.s) + fc.w * dot(fc.d, beta)) - P.dt * (fc.a * r2);
            }
        } else {
            let owner = (e0 & NEIGH) == 0u;
            let io = select(e1, c, owner);
            let nn = select(c, e1, owner);
            sg = select(-1.0, 1.0, owner);
            store = owner;
            let po = pred[4u * io];
            let pn = pred[4u * nn];
            let g1o = grad[4u * io + 3u].xyz;
            let g1n = grad[4u * nn + 3u].xyz;
            let g2o = pred[4u * io + 1u].xyz;
            let g2n = pred[4u * nn + 1u].xyz;
            let r2 = ((pn.w - po.w) - 0.5 * dot(g1o + g1n, fc.d)) - 0.5 * dot(g2o + g2n, fc.d);
            let mid = 0.5 * dot(po.xyz + pn.xyz, fc.s);
            fs = (mid + (fc.w * dot(fc.d, grad[4u * io].xyz + grad[4u * nn].xyz) + path_weight(phi))) - P.dt * (fc.a * r2);
        }
        if store { fl_alt[phi] = fs; }
        net += (fs + fl[phi]) * sg;
    }
    rhs[c] = -net * P.two_over_dt - cell_geo[6u * c + 2u].w * pred[4u * c + 3u].w;
}

// The half-step pressure of pass 1 from the first solve, its gradient fit and the fit's right side.
@compute @workgroup_size(WG)
fn pass_gradients(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let e = xa[c];
    let stw = st[c].w;
    let ph = P.c2 * stw + 0.5 * e;
    var bp = vec3<f32>(0.0);
    var bf = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let fc = face_at(e0 & FACE);
        if (e0 & BOUNDARY) != 0u {
            if (e1 & WALL) == 0u {
                let dpb = boundary_at(e1).w - ph;
                bp += fc.d * (fc.w * dpb);
                bf += fc.d * (fc.a * dpb);
            }
            continue;
        }
        let sg = select(-1.0, 1.0, (e0 & NEIGH) == 0u);
        let dc = fc.d * sg;
        let dph = P.c2 * (st[e1].w - stw) + 0.5 * (xa[e1] - e);
        bp += dc * (fc.w * dph);
        bf += dc * ((0.5 * fc.a) * dph);
    }
    let pr = vtx_range(c, 0u);
    for (var q = pr.x; q < pr.y; q += 1u) {
        let d = vtx[q].xyz;
        let n = vtx_slot(q);
        bp += d * (vtx_weight(d) * (P.c2 * (st[n].w - stw) + 0.5 * (xa[n] - e)));
    }
    let gp = sym(0u, c, bp);
    grad[4u * c] = vec4<f32>(0.0, 0.0, 0.0, gp.x);
    grad[4u * c + 1u] = vec4<f32>(0.0, 0.0, 0.0, gp.y);
    grad[4u * c + 2u] = vec4<f32>(0.0, 0.0, 0.0, gp.z);
    grad[4u * c + 3u] = vec4<f32>(sym(4u, c, bf), ph);
}

// Pass 1's momentum and velocity from the half-step pressure, and the second fit.
@compute @workgroup_size(WG)
fn pass_predict(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let pt = pressure_terms(c);
    let g = pt.integral * cell_geo[6u * c].w;
    let e = xa[c];
    let m1 = pred[4u * c + 2u].xyz - g * P.dt;
    let u1 = m1 / (P.rho_ref + (st[c].w + e * P.inv_c2));
    pred[4u * c + 1u] = vec4<f32>(sym(4u, c, pt.fit), pred[4u * c + 1u].w);
    pred[4u * c + 3u] = vec4<f32>(u1, e);
    own[4u * c + 3u] = vec4<f32>(g, 0.0);
}

// Pass 1's flux correction, the convection of the predicted state, and pass 2's momentum.
@compute @workgroup_size(WG)
fn pass_convect(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let pc = pred[4u * c + 3u];
    var conv = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let phi = e0 & FACE;
        let fln = fl_alt[phi];
        if (e0 & BOUNDARY) != 0u {
            if (e1 & WALL) != 0u {
                conv += imposed(e1, T.next) * fln;
            } else {
                let f1 = fln - P.half_dt * (face_geo[3u * phi].w * (0.0 - pc.w));
                conv += pc.xyz * f1;
            }
            continue;
        }
        let owner = (e0 & NEIGH) == 0u;
        let io = select(e1, c, owner);
        let nn = select(c, e1, owner);
        let sg = select(-1.0, 1.0, owner);
        let po = pred[4u * io + 3u];
        let pn = pred[4u * nn + 3u];
        let f1 = fln - P.half_dt * (face_geo[3u * phi].w * (pn.w - po.w));
        conv += ((0.5 * (po.xyz + pn.xyz)) * f1) * sg;
    }
    let ahead2 = own[4u * c].xyz - conv * (P.half_dt * cell_geo[6u * c].w);
    pred[4u * c] = vec4<f32>(ahead2 - own[4u * c + 3u].xyz * P.dt, grad[4u * c + 3u].w);
    pred[4u * c + 2u] = vec4<f32>(ahead2, 0.0);
}

// Pass 2's flux correction, and the pressure fit of the last gradient.
@compute @workgroup_size(WG)
fn final_flux(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let e = xa[c];
    let p0 = pred[4u * c].w;
    let ph = p0 + 0.5 * e;
    var bp = vec3<f32>(0.0);
    let begin = P.entries_at + 2u * cell_faces[c];
    let end = P.entries_at + 2u * cell_faces[c + 1u];
    for (var k = begin; k < end; k += 2u) {
        let e0 = cell_faces[k];
        let e1 = cell_faces[k + 1u];
        if (e0 & SELF) != 0u { continue; }
        let phi = e0 & FACE;
        let fc = face_at(phi);
        if (e0 & BOUNDARY) != 0u {
            if (e1 & WALL) == 0u {
                fl_alt[phi] = fl_alt[phi] - P.half_dt * (fc.a * (0.0 - e));
                bp += fc.d * (fc.w * (boundary_at(e1).w - ph));
            }
            continue;
        }
        let owner = (e0 & NEIGH) == 0u;
        let sg = select(-1.0, 1.0, owner);
        let dph = (pred[4u * e1].w - p0) + 0.5 * (xa[e1] - e);
        bp += (fc.d * sg) * (fc.w * dph);
        if owner {
            fl_alt[phi] = fl_alt[phi] - P.half_dt * (fc.a * (xa[e1] - e));
        }
    }
    let pr = vtx_range(c, 0u);
    for (var q = pr.x; q < pr.y; q += 1u) {
        let d = vtx[q].xyz;
        let n = vtx_slot(q);
        bp += d * (vtx_weight(d) * ((pred[4u * n].w - p0) + 0.5 * (xa[n] - e)));
    }
    let gp = sym(0u, c, bp);
    grad[4u * c] = vec4<f32>(0.0, 0.0, 0.0, gp.x);
    grad[4u * c + 1u] = vec4<f32>(0.0, 0.0, 0.0, gp.y);
    grad[4u * c + 2u] = vec4<f32>(0.0, 0.0, 0.0, gp.z);
    grad[4u * c + 3u] = vec4<f32>(0.0, 0.0, 0.0, ph);
}

// The state at the new time into the other parity's buffer.
@compute @workgroup_size(WG)
fn final_state(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if c >= P.slots { return; }
    let g = pressure_terms(c).integral * cell_geo[6u * c].w;
    let m = pred[4u * c + 2u].xyz - g * P.dt;
    st_alt[c] = vec4<f32>(m, st[c].w + (pred[4u * c + 3u].w + xa[c]) * P.inv_c2);
}
