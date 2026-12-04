// One Chebyshev sweep of the line-preconditioned pressure solve: each thread solves its line of the chunk's
// tridiagonal system (residual, Thomas forward and back substitution) and updates its unknowns, Saad 2003 Alg. 12.1.
// The sources are fieldcraft_fv's LineSolve::sweep; a chunk is one workgroup, a line one thread.
fn sw_x(q: u32) -> f32 {
    return select(x_cur[q], 0.0, K.first == 1u);
}

fn sw_lateral(sl: u32, l: u32) -> f32 {
    if l < 4u {
        return sweep_f[3u * sl + 1u][l];
    }
    return sweep_f[3u * sl + 2u][l - 4u];
}

@compute @workgroup_size(WG)
fn sweep(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) lane: u32) {
    let g = wid.y * P.chunk_row + wid.x;
    if g >= P.chunks {
        return;
    }
    let base = line_tbl[68u * g];
    let lines = line_tbl[68u * g + 2u];
    if lane >= lines {
        return;
    }
    let len = line_tbl[68u * g + 4u + lane];
    var y = 0.0;
    var i = 0u;
    loop {
        if i >= len {
            break;
        }
        let sl = base + i * WG + lane;
        let f = sweep_f[3u * sl];
        let x = sw_x(sl);
        var ax = f.x * x;
        if i > 0u {
            ax += -f.y * (x - sw_x(sl - WG));
        }
        if i + 1u < len {
            ax += -sweep_f[3u * (sl + WG)].y * (x - sw_x(sl + WG));
        }
        for (var l = 0u; l < 6u; l += 1u) {
            ax += sw_lateral(sl, l) * (x - sw_x(sweep_i[6u * sl + l]));
        }
        y = (rhs[sl] - ax) - f.z * y;
        yy[sl] = y;
        i += 1u;
    }
    var z = 0.0;
    var e_next = 0.0;
    var j = len;
    loop {
        if j == 0u {
            break;
        }
        j -= 1u;
        let sl = base + j * WG + lane;
        let f = sweep_f[3u * sl];
        z = (yy[sl] - e_next * z) * f.w;
        e_next = f.y;
        let x = sw_x(sl);
        let old = select(x_next[sl], 0.0, K.old_zero == 1u);
        let dprev = x - old;
        x_next[sl] = x + K.beta * dprev + K.alpha * z;
    }
}
