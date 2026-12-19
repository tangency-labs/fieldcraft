// One colour phase of fieldcraft_mesh's shell fields (shell/field.rs, shell/field/position.rs),
// in single precision: the orientation (cross) field's update (`orient_phase`) or the position field's
// (`position_phase`), one thread per vertex of the phase, then `sum_moves`, which adds up a sweep's moves
// per workgroup in a fixed order. No two vertices of a phase are neighbours, so a thread reads only
// vertices no other thread of the dispatch writes, and each updates its own vertex in place.
//
// The position field is kept relative to each vertex: a vertex's state is its lattice point less
// its own place, and each link holds the vector from the vertex to the neighbour, so everything a
// thread computes is of the size of an element, wherever the mesh lies (single precision is then
// relative to the element, not to the model).

struct Params {
    // Where the phase's vertices start in `ids`, and how many there are.
    start: u32,
    count: u32,
    // Vertices of the level.
    n: u32,
    // Where the neighbour numbers start in `ids` (after the n + 1 row starts).
    links: u32,
    // The lattice spacing (position field).
    size: f32,
    pad0: u32,
    pad1: u32,
    pad2: u32,
}

@group(0) @binding(0) var<uniform> prm: Params;
// The row starts (n + 1), the neighbour numbers, then every phase's vertices.
@group(0) @binding(1) var<storage, read> ids: array<u32>;
// Per neighbour: the vector from the vertex to it (position field only), and its weight.
@group(0) @binding(2) var<storage, read> links: array<vec4<f32>>;
@group(0) @binding(8) var<storage, read> weights: array<f32>;
@group(0) @binding(3) var<storage, read> normals: array<vec4<f32>>;
// Per vertex: its direction (orientation field), or its lattice point less its place.
@group(0) @binding(4) var<storage, read_write> state: array<vec4<f32>>;
// The position field's frames: every vertex's axis o first (n rows, what neighbours read; the
// other axis is n × o), then two rows per vertex from row n: the pin's point less the vertex's
// place with its kind in w (0 free, 1 a line, 2 a point), and the line's direction.
@group(0) @binding(5) var<storage, read> frame: array<vec4<f32>>;
// Per vertex its last move; per workgroup of `sum_moves` their sum.
@group(0) @binding(6) var<storage, read_write> moves: array<f32>;
@group(0) @binding(7) var<storage, read_write> partials: array<f32>;

const BIG: f32 = 3.0e38;
// Workgroups in one row of a dispatch (fieldcraft_gpu::compute::MAX_GROUPS_X).
const ROW: u32 = 32768u;
const GROUP: u32 = 64u;
const REDUCE: u32 = 256u;

// `o` turned by 90° about `n`.
fn turn(o: vec3<f32>, n: vec3<f32>) -> vec3<f32> {
    return cross(n, o);
}

// `v` put in the plane square to `n` at unit length, or `fallback` when it has no direction there.
fn tangent_or(v: vec3<f32>, n: vec3<f32>, fallback: vec3<f32>) -> vec3<f32> {
    let f = v - n * dot(v, n);
    let l = length(f);
    if (l > 0.0 && l < BIG) {
        return f * (1.0 / l);
    }
    return fallback;
}

// Rust's f64::round: halves away from zero (WGSL's round takes them to even).
fn round_away(x: f32) -> f32 {
    let t = trunc(x);
    return select(t, t + sign(x), abs(x - t) >= 0.5);
}

struct Pair {
    a: vec3<f32>,
    b: vec3<f32>,
}

// The representatives of two crosses that agree best (the first pair of the largest |a · b|),
// the second turned to a non-negative dot product.
fn compat(a: vec3<f32>, na: vec3<f32>, b: vec3<f32>, nb: vec3<f32>) -> Pair {
    let a1 = turn(a, na);
    let b1 = turn(b, nb);
    var xs = array<vec3<f32>, 4>(a, a, a1, a1);
    var ys = array<vec3<f32>, 4>(b, b1, b, b1);
    var best = 0u;
    var score = -1.0;
    for (var k = 0u; k < 4u; k++) {
        let d = abs(dot(xs[k], ys[k]));
        if (d > score) {
            best = k;
            score = d;
        }
    }
    let x = xs[best];
    let y = ys[best];
    return Pair(x, select(y, -y, dot(x, y) < 0.0));
}

@compute @workgroup_size(GROUP)
fn orient_phase(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x + gid.y * ROW * GROUP;
    if (i >= prm.count) {
        return;
    }
    let v = ids[prm.start + i];
    let n = normals[v].xyz;
    let old = state[v].xyz;
    var q = old;
    var sum = 0.0;
    for (var j = ids[v]; j < ids[v + 1u]; j++) {
        let u = ids[prm.links + j];
        let w = weights[j];
        let p = compat(q, n, state[u].xyz, normals[u].xyz);
        let next = p.a * sum + p.b * w;
        sum += w;
        q = tangent_or(next, n, p.a);
    }
    // 1 − cos of the turn, the cross's representatives considered: |r × q|² / (1 + cos), which
    // keeps the small turns single precision would round away from 1 − cos.
    let c0 = abs(dot(old, q));
    let c1 = abs(dot(turn(old, n), q));
    let r = select(old, turn(old, n), c1 > c0);
    let s = cross(r, q);
    state[v] = vec4<f32>(q, 0.0);
    moves[v] = dot(s, s) / (1.0 + max(c0, c1));
}

// The point nearest the middle of the edge from vi to vj on both tangent planes, or the middle
// when that line lies farther from it than the edge is long (planes nearly parallel). The
// determinant 1 − (ni · nj)² is taken as |ni × nj|², the same in exact arithmetic and not lost
// to rounding for nearly parallel normals.
fn middle(vi: vec3<f32>, ni: vec3<f32>, vj: vec3<f32>, nj: vec3<f32>) -> vec3<f32> {
    let m = 0.5 * (vi + vj);
    let c = dot(ni, nj);
    let di = dot(ni, vi - m);
    let dj = dot(nj, vj - m);
    let k = cross(ni, nj);
    let det = dot(k, k);
    if (det > 0.0) {
        let l = (di - c * dj) / det;
        let u = (dj - c * di) / det;
        let q = m + ni * l + nj * u;
        let off = q - m;
        let edge = vj - vi;
        if (dot(off, off) <= dot(edge, edge)) {
            return q;
        }
    }
    return m;
}

// The lattice point of (p, o, o1) at the corner of the cell that holds q.
fn cell(p: vec3<f32>, o: vec3<f32>, o1: vec3<f32>, q: vec3<f32>, h: f32) -> vec3<f32> {
    let d = q - p;
    return p + o * (h * floor(dot(d, o) / h)) + o1 * (h * floor(dot(d, o1) / h));
}

struct Lattice {
    v: vec3<f32>,
    n: vec3<f32>,
    o: vec3<f32>,
    o1: vec3<f32>,
    p: vec3<f32>,
}

// The points of two lattices that should coincide: of the corners of the cells around the middle
// of their edge, the two nearest each other (the first such pair on ties).
fn compat_position(i: Lattice, j: Lattice, h: f32) -> Pair {
    let q = middle(i.v, i.n, j.v, j.n);
    let ci = cell(i.p, i.o, i.o1, q, h);
    let cj = cell(j.p, j.o, j.o1, q, h);
    var a = array<vec3<f32>, 4>(ci, ci + i.o * h, ci + i.o1 * h, ci + (i.o * h + i.o1 * h));
    var b = array<vec3<f32>, 4>(cj, cj + j.o * h, cj + j.o1 * h, cj + (j.o * h + j.o1 * h));
    var best = BIG;
    var pair = Pair(ci, cj);
    for (var x = 0u; x < 4u; x++) {
        for (var y = 0u; y < 4u; y++) {
            let d = a[x] - b[y];
            let dd = dot(d, d);
            if (dd < best) {
                best = dd;
                pair = Pair(a[x], b[y]);
            }
        }
    }
    return pair;
}

@compute @workgroup_size(GROUP)
fn position_phase(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x + gid.y * ROW * GROUP;
    if (i >= prm.count) {
        return;
    }
    let h = prm.size;
    let v = ids[prm.start + i];
    let n = normals[v].xyz;
    let o = frame[v].xyz;
    let o1 = turn(o, n);
    let old = state[v].xyz;
    // Everything relative to the vertex's place.
    let zero = vec3<f32>(0.0);
    var q = old;
    var sum = 0.0;
    for (var j = ids[v]; j < ids[v + 1u]; j++) {
        let u = ids[prm.links + j];
        let e = links[j].xyz;
        let w = weights[j];
        let mine = Lattice(zero, n, o, o1, q);
        let nu = normals[u].xyz;
        let ou = frame[u].xyz;
        let theirs = Lattice(e, nu, ou, turn(ou, nu), e + state[u].xyz);
        let p = compat_position(mine, theirs, h);
        q = (p.a * sum + p.b * w) * (1.0 / (sum + w));
        sum += w;
        q = q - n * dot(n, q);
    }
    // Settled: in the tangent plane, the lattice point nearest the vertex, then on its pin.
    q = q - n * dot(n, q);
    q = q + o * (h * round_away(dot(-q, o) / h)) + o1 * (h * round_away(dot(-q, o1) / h));
    let pin = frame[prm.n + 2u * v];
    if (pin.w == 2.0) {
        q = pin.xyz;
    } else if (pin.w == 1.0) {
        let across = turn(frame[prm.n + 2u * v + 1u].xyz, n);
        q = q - across * dot(across, q - pin.xyz);
    }
    // The move in lattice steps squared, whole steps left out.
    let d = q - old;
    var x = dot(d, o) / h;
    var y = dot(d, o1) / h;
    x = x - round_away(x);
    y = y - round_away(y);
    state[v] = vec4<f32>(q, 0.0);
    moves[v] = x * x + y * y;
}

var<workgroup> acc: array<f32, REDUCE>;

// The sum of `REDUCE` vertices' moves per workgroup, in a fixed tree order. Each move is taken
// once: it is cleared as it is read.
@compute @workgroup_size(REDUCE)
fn sum_moves(@builtin(local_invocation_index) li: u32, @builtin(workgroup_id) wid: vec3<u32>) {
    let g = wid.x + wid.y * ROW;
    // A group that only fills the dispatch's last row has no vertices, and no partial sum.
    if (g * REDUCE >= prm.n) {
        return;
    }
    let i = g * REDUCE + li;
    var m = 0.0;
    if (i < prm.n) {
        m = moves[i];
        moves[i] = 0.0;
    }
    acc[li] = m;
    workgroupBarrier();
    for (var s = REDUCE / 2u; s > 0u; s = s / 2u) {
        if (li < s) {
            acc[li] = acc[li] + acc[li + s];
        }
        workgroupBarrier();
    }
    if (li == 0u) {
        partials[g] = acc[0];
    }
}
