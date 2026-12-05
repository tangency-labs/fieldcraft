// Shared declarations of the finite-volume step's kernels; every kernel binds only what it uses.
const WG: u32 = 64u;
const NEIGH: u32 = 0x80000000u;
const SELF: u32 = 0x40000000u;
const BOUNDARY: u32 = 0x20000000u;
const WALL: u32 = 0x80000000u;
const FACE: u32 = 0x1fffffffu;
const PATH_ENTERS: u32 = 0x80000000u;
// The share of the two linear extrapolations in a face pressure: `fieldcraft_fv::flux::EXTRAPOLATION_SHARE` (checked in lib.rs).
const SHARE: f32 = 0.5;

struct Params {
    slots: u32, faces: u32, row: u32, chunks: u32,
    chunk_row: u32, entries_at: u32,
    bface_at: u32,
    vtx_at: u32,
    dt: f32, half_dt: f32, two_over_dt: f32, c2: f32,
    inv_c2: f32, rho_ref: f32, mu: f32, bulk: f32,
    ab_now: f32, ab_before: f32, _p1: f32, _p2: f32,
    body: vec4<f32>,
    path_at: u32, gust_at: u32, _q1: u32, _q2: u32,
}

// first: sweep 0 (the current iterate x₀ = 0); old_zero: sweeps 0 and 1 (the old iterate x₋₁ or x₀ is 0), as the CPU starts
// both iterates at zero, so no earlier solve's values enter.
struct Coef { beta: f32, alpha: f32, first: u32, old_zero: u32 }

// The start-up factors (rise, gust) of the step's inflows at its two times (`Tables::clock`).
struct Clock { now: vec2<f32>, next: vec2<f32> }

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> cell_faces: array<u32>;
@group(0) @binding(2) var<storage, read> face_geo: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> cell_geo: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> st: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read_write> st_alt: array<vec4<f32>>;
@group(0) @binding(6) var<storage, read> fl: array<f32>;
@group(0) @binding(7) var<storage, read_write> fl_alt: array<f32>;
@group(0) @binding(8) var<storage, read_write> grad: array<vec4<f32>>;
@group(0) @binding(9) var<storage, read_write> pred: array<vec4<f32>>;
@group(0) @binding(10) var<storage, read_write> own: array<vec4<f32>>;
@group(0) @binding(11) var<storage, read_write> rhs: array<f32>;
@group(0) @binding(12) var<storage, read> xa: array<f32>;
@group(0) @binding(13) var<storage, read> x_cur: array<f32>;
@group(0) @binding(14) var<storage, read_write> x_next: array<f32>;
@group(0) @binding(15) var<storage, read_write> yy: array<f32>;
@group(0) @binding(16) var<storage, read> sweep_f: array<vec4<f32>>;
@group(0) @binding(17) var<storage, read> sweep_i: array<u32>;
@group(0) @binding(18) var<storage, read> line_tbl: array<u32>;
@group(0) @binding(19) var<storage, read_write> status: array<atomic<u32>, 4>;
@group(0) @binding(20) var<uniform> K: Coef;
@group(0) @binding(21) var<storage, read> cal_a: array<vec4<f32>>;
@group(0) @binding(22) var<storage, read_write> cal_b: array<vec4<f32>>;
@group(0) @binding(24) var<uniform> T: Clock;

fn slot_of(gid: vec3<u32>) -> u32 {
    return gid.y * P.row + gid.x;
}

// The symmetric matrix stored as rows (xx, xy, xz), (yy, yz, zz) at cell_geo[6c+k], cell_geo[6c+k+1], times b.
fn sym(k: u32, c: u32, b: vec3<f32>) -> vec3<f32> {
    let r0 = cell_geo[6u * c + k];
    let r1 = cell_geo[6u * c + k + 1u];
    return vec3<f32>(
        r0.x * b.x + r0.y * b.y + r0.z * b.z,
        r0.y * b.x + r1.x * b.y + r1.y * b.z,
        r0.z * b.x + r1.y * b.y + r1.z * b.z,
    );
}
// The path steps of face phi (see `Tables::path_at`): entries [x, y) of the step list, which starts after the faces + 1 offsets.
fn path_range(phi: u32) -> vec2<u32> {
    return vec2<u32>(cell_faces[P.path_at + phi], cell_faces[P.path_at + phi + 1u]);
}

// The weight that the vertex points whose paths cross face phi add to it, with beta = grad[4c].xyz of the point's cell c:
// the sum of sign * d.beta / |d|^2 over the steps (`LeastSquares::transpose_into`).
fn path_weight(phi: u32) -> f32 {
    let r = path_range(phi);
    var sum = 0.0;
    for (var q = r.x; q < r.y; q += 1u) {
        let at = P.path_at + P.faces + 1u + 4u * q;
        let word = cell_faces[at];
        let d = vec3<f32>(bitcast<f32>(cell_faces[at + 1u]), bitcast<f32>(cell_faces[at + 2u]), bitcast<f32>(cell_faces[at + 3u]));
        let term = vtx_weight(d) * dot(d, grad[4u * (word & ~PATH_ENTERS)].xyz);
        sum += select(term, -term, (word & PATH_ENTERS) != 0u);
    }
    return sum;
}
@group(0) @binding(23) var<storage, read> vtx: array<vec4<f32>>;

// The vertex points of slot c's least-squares stencil (kind 0 density, 1 velocity): entries [x, y) of `vtx`, each the vector
// d from the cell centre (xyz); entry q's neighbour slot is the u32 after the 2·slots + 1 offsets in `cell_faces`.
// The weight is 1/|d|^2, the CPU's.
fn vtx_range(c: u32, kind: u32) -> vec2<u32> {
    let at = P.vtx_at + 2u * c + kind;
    return vec2<u32>(cell_faces[at], cell_faces[at + 1u]);
}

fn vtx_slot(q: u32) -> u32 {
    return cell_faces[P.vtx_at + 2u * P.slots + 1u + q];
}

fn vtx_weight(d: vec3<f32>) -> f32 {
    return 1.0 / dot(d, d);
}
