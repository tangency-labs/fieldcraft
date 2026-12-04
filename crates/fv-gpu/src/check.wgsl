const F32_MAX: f32 = 3.4028234663852886e38;

// A bit test, not a float comparison: a compiler under fast-math may assume no NaN.
fn finite(x: f32) -> bool {
    return (bitcast<u32>(x) & 0x7f800000u) != 0x7f800000u;
}

// Sets status[0] when a state value is not finite or a density is not positive and finite.
@compute @workgroup_size(WG)
fn check_state(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if (c >= P.slots) {
        return;
    }
    let s = st_alt[c];
    // ρ = ρ_ref + ρ′ is judged on the halves, which cannot overflow once the inputs are finite (ρ_ref is checked on the host).
    let half = 0.5 * P.rho_ref + 0.5 * s.w;
    let bad = !(finite(s.x) && finite(s.y) && finite(s.z) && finite(s.w)) || !(half > 0.0 && half <= 0.5 * F32_MAX);
    if (bad) {
        atomicOr(&status[0], 1u);
    }
}

// The streaming calibration of the profile: one vec4 read and written per slot.
@compute @workgroup_size(WG)
fn copy(@builtin(global_invocation_id) gid: vec3<u32>) {
    let c = slot_of(gid);
    if (c >= P.slots) {
        return;
    }
    cal_b[c] = cal_a[c];
}
