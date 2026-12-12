// The lattice Boltzmann step of fieldcraft_lbm::flow on the GPU: the same D3Q19 two-relaxation-
// time collision with Guo forcing, pull streaming with the per-link rules the CPU prepared
// (bounce-back with Ladd's moving-wall term, specular reflection, open placeholders), the Zou–He
// open boundaries, and the momentum exchange per force group. Populations are stored direction-
// major. The default AA pattern uses one population buffer (Bailey et al., ICPP 2009;
// Wittmann et al., Comput. Math. Appl. 65 (2013), 924–935). Even steps read a cell and
// write its opposite directions; odd steps read opposite directions at the upstream
// neighbours and write each outgoing direction at the downstream neighbour. Each thread
// writes exactly the addresses it read, so distinct cells never race. Physical coordinates
// wrap; the existing per-link rules still supply walls, reflection and open placeholders.
// A gather pass saves those boundary values before a scatter pass overrides their targets:
// overwriting in the gather itself could destroy another link's post-collision source.
// The optional A–B diagnostic path retains the original two-buffer collide/pull scheme.
//
// Single precision, with every population stored as its deviation from the weight, h_q = f_q − w_q
// (Krüger et al. 2017, §13.3.4: the deviations are small, so f32 keeps their digits instead of
// the weight's): ρ = 1 + Σ h, momentum Σ h c (Σ w c = 0), and every rule below is written for h.
// The CPU scheme (double precision, fixed sums) is the reference; see the crate's tests for the
// tolerances.
//
// With heat, a D3Q7 scalar lattice (the rest direction and the six axes of D3Q19, weights ¼ and
// ⅛) rides on the flow in the buffers t and t2, stored as deviations from w_q T₀ (T₀ the initial
// temperature) so that f32 keeps the digits of the differences: θ = T − T₀ = Σ t. It collides
// (two relaxation times, as the CPU) with the velocity the momentum collision left in `moments`, streams with the links' rules
// read through the group's thermal condition (anti-bounce-back for a held temperature, bounce-
// back for an adiabatic face, a flux added to the bounced population), takes its inlet
// temperatures and outlet neighbours, and gives each group the heat its links exchanged (in
// contrib.w and forces.w). The temperature feeds back as the buoyant acceleration −β g θ.
//
// Conducting solids (fieldcraft_lbm::conduction) step as the CPU's SolidHeat does, in f32 with
// temperatures as θ = T − T₀: `solid_ab` sums each conducting cell's fluid links (their heat is
// a − b θ_s), the sub-steps alternate between the two halves of the temperatures (`solid_sub0`,
// `solid_sub1`; a sub-step needs the whole previous one, so each is its own dispatch) with the
// links implicit and the faces explicit, and `solid_scatter` sets each link's population at the
// solid's mean temperature over the step, so the heat the fluid loses is what the solid gains.
//
// Smagorinsky's eddy viscosity (fieldcraft_lbm::turbulence) sets each cell's own relaxation rate
// from its non-equilibrium flux, τ = ½(τ₀ + √(τ₀² + 18√2 C² |P| / ρ)): in the regularised
// collision the rate the flux relaxes with, in the two-relaxation-time one τ⁺ (τ⁻ follows,
// keeping Λ). It is local, so it needs no neighbour and no buffer. With heat the scalar lattice
// needs the cell's ν_t too: the momentum collision leaves it in `moments`' w (the density there
// is only read after `cell_moments` has rewritten it), so it costs no memory and no binding.
// The last step's largest ν_t goes to stats[3] (cleared by clear_eddy).
//
// The wall model (fieldcraft_lbm::wall, Malaspinas & Sagaut 2014): before the collision
// `wall_sample` reads each wall cell's second cell (one link further along the wall's normal),
// takes u_τ from Musker's profile there and leaves the wall cell's modelled velocity and rate in
// `walls`; the collision then rebuilds the wall cell's populations from them (equilibrium at the
// modelled velocity and the density of its known populations, plus the regularised stress of its
// known populations, the unknown ones mirrored) and relaxes it at that rate, and records the
// momentum the rebuild took, which `wall_forces` adds to the exchange of the cell's nearest wall
// link. A wall cell's flag word in `fluid` holds its row in `walls` (k + 1, past the fluid bit),
// so other cells cost nothing.
//
// Van Driest's damping (fieldcraft_lbm::wall, `VAN_DRIEST`): before the collision
// `damping_refresh` takes each wall cell's friction velocity from Spalding's law at its own
// velocity parallel to its wall (relative to the wall's), and the collision scales each cell's
// Smagorinsky constant by 1 − exp(−y u_τ / ν / A⁺), y its wall distance and u_τ its wall cell's,
// both from `damping`. With the wall model too, its wall cells relax at its rate as before.
//
// The hybrid recursive regularised collision (fieldcraft_lbm::hrr, `HRR`), Vreman's subgrid model
// (fieldcraft_lbm::vreman, `VREMAN`) and the hybrid collision's dynamic σ (`DYNAMIC`) take the
// finite-difference velocity gradient of each cell's six axis neighbours, which must all be at the
// same time level: `gradient_velocity` runs before the collision (after the wall samples) and
// leaves every cell's velocity, as the collision computes it, in `velocity` (three f32 per cell);
// `collide` reads its neighbours' from there. The hybrid collision blends the regularised flux
// with the strain rate's, σ P + (1 − σ)(−2 ρ c_s² S / ω); Vreman's ν_t is explicit, ω from
// τ̄ = 3 (ν + ν_t) + ½ (every collision); with dynamic σ the model's ν_t sets σ and stays out of
// ω. `collide` then binds 8 storage buffers, the most of any kernel. A fixed σ of 1 compiles to
// the regularised kernels (native.rs), so it is that collision bit for bit.
//
// Interpolated walls (fieldcraft_lbm::flow, `INTERPOLATED`; M. Bouzidi, M. Firdaouss, P. Lallemand,
// Phys. Fluids 13:3452, 2001): a bounce link flagged INTERP sends back the linear interpolation at
// the fraction q of the link where the obstacle's surface crosses it, from the post-collision
// populations of its cell and, for q < ½, of the next fluid cell away from the wall (the link's
// second word). The rule is linear with weights summing to one, so it holds for the deviations h
// as written. All its reads are post-collision values the gather takes before the scatter writes.
// Its momentum exchange is Galilean invariant (Y. Wen et al., JCP 266:161, 2014), with the
// group's wall velocity. `link_f` then holds per link its moving-wall term [0, L), its q
// [L, 2L) and per group its wall velocity (4 floats each) from 2L. With QUADRATIC, `link_u`
// holds after its L links each link's third node, four to an entry (`link_u[L + l / 4][l % 4]`).
//
// Han, Ooka and Kikumoto's on-node wall-function bounce (fieldcraft_lbm::bounce, `ON_NODE`): the
// outermost cell layer at each wall face is boundary nodes, the wall through their centres. They
// stream like fluid cells but do not collide and are left out of the gradients, moments, mass
// and mean velocity (`is_fluid`). Before the collision `bounce_sample` takes each node's stress
// from Spalding's law, or with SA_LAW the Spalart–Allmaras model's own, at its sample cell (its interior
// node one cell into the fluid, distance 1; the matched wall's MATCHING_ROWS cells from the wall, `node_sample`),
// and its layer cells relax with the mixing-length rates (`layer_omega`); after it `node_bounce` runs eq. 14
// on each node in place of a collision, with the AA addressing of a collision (each node reads and writes only its own
// populations), handing the fluid the stress less ½ρa and recording what the node took plus ½ρa
// (ρ the sample's density, from its populations), which `wall_forces` gives the node's box face.
//
// Spalart–Allmaras (`SA`) f32 guards: r = ν̃/(S̃ κ² d²) only where the denominator is positive,
// r⁶ and g⁶ by multiplication, pow only for the ^(1/6) of a positive argument.

override AA_MODE: bool = true;
// Staged TRT velocity-inlet trace and high-pass density residual.
override INLETS: bool = false;
// The recursive regularised collision instead of the two-relaxation-time one
// (fieldcraft_lbm::regularized).
override REGULARIZED: bool = false;
// The D3Q19 multiple-relaxation-time collision instead (fieldcraft_lbm::mrt).
override MRT: bool = false;
// Smagorinsky's eddy viscosity (its constant is in `params.smag`). An override rather than a
// uniform test: with it off the kernels compile to what they were without the model, so their
// results stay bit-for-bit (a branch on a uniform changed the driver's roundings of the rest).
override SMAGORINSKY: bool = false;
// The wall model (with Smagorinsky's model); an override for the same reason.
override WALL_MODEL: bool = false;
// Van Driest's damping of Smagorinsky's constant near no-slip walls; likewise.
override VAN_DRIEST: bool = false;
// Our halfway variant of the wall-function bounce (`spalding_bounce_halfway`); likewise.
override WALL_BOUNCE: bool = false;
// Han, Ooka and Kikumoto's on-node wall-function bounce (`spalding_bounce`, their eq. 14);
// likewise.
override ON_NODE: bool = false;
// Interpolated walls; likewise.
override INTERPOLATED: bool = false;
// Some interpolated links take the quadratic form (`link_u` then holds each link's third node
// after the links); likewise.
override QUADRATIC: bool = false;
// The hybrid recursive regularised collision (fieldcraft_lbm::hrr, with REGULARIZED): its σ in
// `params.les.x`; likewise.
override HRR: bool = false;
// Vreman's subgrid model (fieldcraft_lbm::vreman): its c = 2.5 C_s² in `params.les.y`; likewise.
override VREMAN: bool = false;
// The hybrid collision's dynamic σ from the subgrid model's eddy viscosity (with HRR); likewise.
override DYNAMIC: bool = false;
// The hybrid collision's trace relaxation (Flow::set_trace_bulk_one): the non-equilibrium density mode is removed in every cell.
override TRACE_BULK: bool = false;
// Fans and porous zones (fieldcraft_lbm::flow's zone actions, data in `fluid`: zones.rs); likewise.
override ZONES: bool = false;
// The Spalart–Allmaras model (fieldcraft_lbm::sa): ν̃'s passes and its ν_t in the collision; likewise.
override SA: bool = false;
// The most ν̃ sub-steps one lattice step may take (fieldcraft_lbm::sa::MAX_SUBSTEPS).
override SA_MAX_SUBSTEPS: u32 = 64u;
// The model's von Karman constant κ and c_v1³ (fieldcraft_lbm::sa::{KAPPA, C_V1}, set by native.rs for every
// pipeline: no default, so no value is written twice).
override SA_KAPPA: f32;
override SA_CV1_3: f32;
// The Spalart–Allmaras model's own wall law on the on-node wall (`spalart_allmaras_bounce`,
// fieldcraft_lbm::sa_law, with ON_NODE and SA): `bounce_sample` takes u_τ from it and `sa_impose`
// sets ν̃ at the interior nodes; likewise.
override SA_LAW: bool = false;
// The law's two quadratic factors x² + p x + q and their partial fractions (A x + B)
// (fieldcraft_lbm::sa_law::factors, set by native.rs for every pipeline: no value of the law is
// written here, so none has a default).
override SA_LAW_P1: f32;
override SA_LAW_Q1: f32;
override SA_LAW_A1: f32;
override SA_LAW_B1: f32;
override SA_LAW_P2: f32;
override SA_LAW_Q2: f32;
override SA_LAW_A2: f32;
override SA_LAW_B2: f32;
// The most steps of the law's inversion (native.rs, SA_LAW_STEPS) and the largest Reynolds number
// U y / ν it takes (native.rs, `sa_law_re_max`: (κ y⁺)³ stays finite below it).
override SA_LAW_STEPS: u32;
override SA_LAW_RE_MAX: f32;
// The largest lattice speed (fieldcraft_lbm::setup::MAX_LATTICE_SPEED): the cap of a convective
// outlet's convection speed.
override MAX_SPEED: f32 = 0.5;

const Q: u32 = 19u;
const QT: u32 = 7u;
// native.rs supplies the workgroup width and link kinds for every pipeline.
override WG: u32;
override KIND_PULL: u32;
override KIND_BOUNCE: u32;
override KIND_REFLECT: u32;
override KIND_OPEN: u32;
// Set in a link's first word when its cell is an inlet or outlet cell, whose scalar populations
// the open boundary sets after streaming: the heat the link gives never stays in the fluid, and
// the wall heat leaves it out (fieldcraft_lbm::flow::ThermalState::resets).
// native.rs, RESET, sets it for every pipeline.
override RESET: u32;
// Set in a bounce link's first word when it interpolates where the surface crosses it (with
// INTERPOLATED; its second word is the next fluid cell away from the wall).
// native.rs, INTERP, sets it for every pipeline.
override INTERP: u32;
// Set with INTERP when the link takes the quadratic form (with QUADRATIC; fieldcraft_lbm::flow::
// bouzidi_quadratic): `link_u[L + l / 4][l % 4]` is the cell two links further from the wall.
// native.rs, QUAD, sets it for every pipeline.
override QUAD: u32;
// The flag word of a boundary node of the on-node bounce (native.rs, NODE, which sets it for every pipeline).
override NODE: u32;
// The matched on-node wall's layer rows per node (native.rs: MATCHING_ROWS − 1; 0 without the matched
// wall). Layer cells relax with the mixing-length rate of their node's friction velocity (`layer_omega`).
override LAYER_ROWS: u32;
// Han et al.'s Kármán constant and intercept, the mixing-length layer's κ and A⁺ (Malaspinas and Sagaut's
// 0.384 and 26), and Spalding's bisection cap: fieldcraft_lbm::wall's BOUNCE_KAPPA, BOUNCE_B, MIXING_KAPPA,
// MIXING_A_PLUS and SPALDING_ITERATIONS, passed by native.rs as SA_KAPPA is.
override BOUNCE_KAPPA: f32;
override BOUNCE_B: f32;
override MIXING_KAPPA: f32;
override MIXING_A_PLUS: f32;
override SPALDING_ITERATIONS: u32;

struct Params {
    n: u32,
    nx: u32,
    ny: u32,
    nz: u32,
    // The row width of every dispatch wider than one row (MAX_GROUPS_X in native.rs).
    groups_x: u32,
    links: u32,
    open: u32,
    groups: u32,
    omega_plus: f32,
    omega_minus: f32,
    s_plus: f32,
    s_minus: f32,
    // The body acceleration (xyz) and whether there is one (w).
    acc: vec4<f32>,
    // The buoyancy −β g in lattice units (xyz) and whether there is any (w).
    buoy: vec4<f32>,
    // The scalar lattice: its antisymmetric relaxation rate 1/τ_T⁻ (x), T₀ (y), whether there
    // is heat (z), its symmetric relaxation rate 1/τ_T⁺ (w).
    therm: vec4<f32>,
    // Current AA orientation (x); with fans and porous zones (ZONES) their number (y), the fans'
    // number (z) and the first word of the fan table in `fluid` (w; zones.rs).
    phase: vec4<u32>,
    // Conducting solids: cells m (x), interface links k (y), padding (z), and 1 / sub-steps (w,
    // as f32 bits).
    solid: vec4<u32>,
    // Smagorinsky's model: C² (x; 0 without it), 1 / Pr_t (y), the two relaxation times' Λ (z),
    // and the fluid's own viscosity (w), from the host's double precision: (1/ω − ½)/3 in f32
    // keeps few digits with τ near ½.
    smag: vec4<f32>,
    // The wall model: its wall cells (x); the axis `mean_velocity` sums (y); Van Driest's
    // damping: its wall cells (z) and 1 / A⁺ (w, as f32 bits).
    wall: vec4<u32>,
    // The hybrid collision's fixed σ (x), Vreman's c = 2.5 C_s² (y) and dynamic σ's cap on the
    // von Kármán length, the box's shortest extent in cells (z).
    les: vec4<f32>,
    // Whether each axis is periodic (xyz: 1 or 0), for the finite-difference gradient's
    // neighbours; and with the lagged gradient velocity (w, native.rs `lag_gradient_velocity`) 1 plus the
    // first word of the half the step reads (the collision writes the other), else 0.
    periodic: vec4<u32>,
    // The Spalart–Allmaras model: each box face's kind for ν̃ (x, 2 bits per face −x, +x, −y, +y,
    // −z, +z: 1 wall, 2 inflow, 3 open), the inflow ν̃ (y, as f32 bits), a fixed sub-step count (z;
    // 0: as many as the monotone bound needs), and whether the model's sources act (w: 1, or 0
    // for the transport alone).
    sa: vec4<u32>,
};

// Each kernel's bind group holds only the bindings it reaches (native.rs reads them from this
// shader), so no kernel binds more storage buffers than WebGPU's default of 8 per stage; all of
// them in one layout would need 22, more than GL allows (16, #640).
@group(0) @binding(0) var<uniform> params: Params;
// Per cell its flag word (native.rs); with fans and porous zones (ZONES) then each cell's zone
// plus one, the zones' 20-word headers, the fans' curves, the fan table and the fans' cell lists
// (zones.rs). Read-only here, so a value loaded at a uniform index is uniform: only `fan_update`
// writes a fan's rise, through `zones_rw`, which is the same buffer and which no other kernel
// binds.
@group(0) @binding(1) var<storage, read> fluid: array<u32>;
@group(0) @binding(2) var<storage, read_write> f: array<f32>;
@group(0) @binding(3) var<storage, read_write> g: array<f32>;
// Per link: (q | kind << 8 | q2 << 16 | RESET | INTERP, from, group, cell) and the moving-wall
// term (with INTERPOLATED, then the links' fractions and the groups' wall velocities: see above).
@group(0) @binding(5) var<storage, read> link_u: array<vec4<u32>>;
// Per pressure cell (fieldcraft_lbm::outlet), OUTLET floats at its slot: its five unknown
// populations after the last step (h, 0..5) and its convection speed (5), kept between steps;
// this step's convected unknowns (6..11), the density shift (11) and whether it convects (12),
// from `outlet_convect` for `open_boundaries`. With INLETS every velocity cell has a row too:
// its staged density residual (14) and trace correction (15), from `inlet_prepare`.
@group(0) @binding(4) var<storage, read_write> outlet: array<f32>;
@group(0) @binding(6) var<storage, read> link_f: array<f32>;
// Per open cell: (cell, axis, kind: 0 velocity / 1 density / 2 convective outlet, its slot in `outlet`) and (target xyz or density in x, inward sign in w).
@group(0) @binding(7) var<storage, read> open_u: array<vec4<u32>>;
@group(0) @binding(8) var<storage, read> open_f: array<vec4<f32>>;
// Per cell: velocity (with the half force) and density, from the moments kernel.
@group(0) @binding(9) var<storage, read_write> moments: array<vec4<f32>>;
// [0]: the largest squared lattice speed of the chunk (as f32 bits); [1]: a density was not positive;
// [2]: a temperature was not a number; [3]: the last step's largest eddy viscosity (f32 bits);
// [4]: the chunk's largest ν̃ transport coefficient sum (f32 bits, `sa_plan`); [5]: a ν̃ was not
// a finite number (`sa_update`); [6]: why ν̃'s sub-stepping stopped (0: it did not; SA_STOP_*);
// [7]: the most sub-steps one lattice step of the chunk took; [8]: the current sub-step's largest
// coefficient sum (f32 bits, `sa_rate`); [9]: the time left of the lattice step, [10]: the current
// sub-step's dt (f32 bits); [11]: the sub-steps taken in the lattice step; [12]: the chunk's
// largest dt × coefficient sum (f32 bits); [13] to [15]: unused.
@group(0) @binding(10) var<storage, read_write> stats: array<atomic<u32>>;
// Per link, the momentum it transferred to its group in the last step.
@group(0) @binding(11) var<storage, read_write> contrib: array<vec4<f32>>;
// Link indices ordered by group, and each group's range in that order (groups + 1 entries).
@group(0) @binding(12) var<storage, read> by_group: array<u32>;
@group(0) @binding(13) var<storage, read> group_start: array<u32>;
@group(0) @binding(14) var<storage, read_write> forces: array<vec4<f32>>;
// Per workgroup, the mass of its cells.
@group(0) @binding(15) var<storage, read_write> partials: array<f32>;
// The scalar populations remain A–B (t[q n + cell]; see the notes above).
@group(0) @binding(16) var<storage, read_write> t: array<f32>;
@group(0) @binding(17) var<storage, read_write> t2: array<f32>;
// Per force group: its thermal condition (x: 0 adiabatic, 1 temperature, 2 flux) and the value
// (y: the held temperature − T₀, or the flux as a temperature per step).
@group(0) @binding(18) var<storage, read> group_t: array<vec4<f32>>;
// Per open cell: whether it holds a temperature (x) and that temperature − T₀ (y).
@group(0) @binding(19) var<storage, read> open_t: array<vec4<f32>>;
// Conducting solids, m cells and k interface links, in three buffers whose layouts the `s_*`
// functions below name: u32 data (cells, each cell's first link, the links, the faces), f32
// values (capacities, sources, the faces' conductances and values, the links' weights) and the
// state (θ, the links' sums, the mean θ, the heat into each box face, the links' terms).
@group(0) @binding(20) var<storage, read> solid_u: array<u32>;
@group(0) @binding(21) var<storage, read> solid_f: array<f32>;
@group(0) @binding(22) var<storage, read_write> solid_s: array<f32>;
// The wall model's wall cells, four rows each: the unit normal into the fluid (xyz) and the
// distance to the wall (w); the wall's velocity (xyz) and the second cell's index (w, as bits);
// the modelled velocity (xyz) and relaxation rate (w), written by `wall_sample`; the momentum the
// last collision's reconstruction took from the cell (xyz, written by `collide`) and the index of
// the cell's nearest wall link (w, as bits), whose group takes it in `wall_forces`. The
// wall-function bounces' rows hold instead, in the third row, the sampled stress (xyz) and its
// friction velocity u_τ (w), from `bounce_sample`.
@group(0) @binding(23) var<storage, read_write> walls: array<vec4<f32>>;
// Van Driest's damping, d its wall cells: per wall cell its friction velocity, written by
// `damping_refresh`, from 0 (first, so the host reads them back alone); per wall cell its unit
// normal into the fluid, its distance, its wall's velocity and its cell (as bits), 8 floats from
// d; per cell its wall distance and its wall cell (as bits, d or more where no wall reaches it),
// 2 floats from 9 d.
@group(0) @binding(24) var<storage, read_write> damping: array<f32>;
// With the hybrid collision or Vreman's model: every cell's velocity before the collision (with
// the half force, after the wall model's reconstruction; 0 in solid cells), component-major
// (velocity[a n + cell]), for the finite-difference gradient the collision takes of its neighbours. Two halves of
// 3 n: without the lag the first, written by `gradient_velocity` each step; with it (params.periodic.w) a step reads
// one and its collision writes the other (a collision that finds no density writes nothing, and the run stops).
@group(0) @binding(25) var<storage, read_write> velocity: array<f32>;
// The flags buffer (`fluid`), writable, for `fan_update` alone.
@group(0) @binding(26) var<storage, read_write> zones_rw: array<u32>;
// The Spalart–Allmaras model: ν̃ per cell (0 outside the fluid); each cell's transport rate and
// coefficient sum of the current sub-step (`sa_rate`); each cell's vorticity (x, `sa_prepare`)
// and wall distance (y, from the host).
@group(0) @binding(27) var<storage, read_write> nu_tilde: array<f32>;
@group(0) @binding(28) var<storage, read_write> sa_rates: array<vec2<f32>>;
@group(0) @binding(29) var<storage, read_write> sa_cell: array<vec2<f32>>;
// The workgroup counts of ν̃'s gated passes, read by indirect dispatches: [0..3) `sa_rate`'s and
// [3..6) `sa_update`'s (x, y, z), each the cells' counts or 0, written by `sa_begin` and `sa_plan`;
// [6], [7] the cells' counts (x, y), from the host.
@group(0) @binding(30) var<storage, read_write> sa_gate: array<u32>;

var<workgroup> red: array<vec4<f32>, WG>;
// The largest squared speed of a workgroup's cells (collide): one atomic per workgroup, not
// per cell, which serialise on a single address.
var<workgroup> speed: array<f32, WG>;
// The largest eddy viscosity of a workgroup's cells, likewise.
var<workgroup> eddy: array<f32, WG>;

fn c_of(q: u32) -> vec3<i32> {
    switch q {
        case 0u: { return vec3<i32>(0, 0, 0); }
        case 1u: { return vec3<i32>(1, 0, 0); }
        case 2u: { return vec3<i32>(-1, 0, 0); }
        case 3u: { return vec3<i32>(0, 1, 0); }
        case 4u: { return vec3<i32>(0, -1, 0); }
        case 5u: { return vec3<i32>(0, 0, 1); }
        case 6u: { return vec3<i32>(0, 0, -1); }
        case 7u: { return vec3<i32>(1, 1, 0); }
        case 8u: { return vec3<i32>(-1, -1, 0); }
        case 9u: { return vec3<i32>(1, -1, 0); }
        case 10u: { return vec3<i32>(-1, 1, 0); }
        case 11u: { return vec3<i32>(1, 0, 1); }
        case 12u: { return vec3<i32>(-1, 0, -1); }
        case 13u: { return vec3<i32>(1, 0, -1); }
        case 14u: { return vec3<i32>(-1, 0, 1); }
        case 15u: { return vec3<i32>(0, 1, 1); }
        case 16u: { return vec3<i32>(0, -1, -1); }
        case 17u: { return vec3<i32>(0, 1, -1); }
        default: { return vec3<i32>(0, -1, 1); }
    }
}

fn opp(q: u32) -> u32 {
    if q == 0u { return 0u; }
    if (q & 1u) == 1u { return q + 1u; }
    return q - 1u;
}

fn w_of(q: u32) -> f32 {
    if q == 0u { return 1.0 / 3.0; }
    if q < 7u { return 1.0 / 18.0; }
    return 1.0 / 36.0;
}

fn wt_of(q: u32) -> f32 {
    if q == 0u { return 0.25; }
    return 0.125;
}

fn has_heat() -> bool {
    return params.therm.z > 0.5;
}

// The temperature of a cell above T₀: the sum of its scalar populations.
fn theta_of(cell: u32) -> f32 {
    var s = 0.0;
    for (var q = 0u; q < QT; q = q + 1u) {
        s = s + t[q * params.n + cell];
    }
    return s;
}

// The body acceleration of a cell: the constant one plus the buoyant one.
fn acc_of(cell: u32) -> vec3<f32> {
    var a = params.acc.xyz;
    if params.buoy.w > 0.5 { a = a + params.buoy.xyz * theta_of(cell); }
    return a;
}

fn forced() -> bool {
    return params.acc.w > 0.5 || params.buoy.w > 0.5 || ZONES;
}

// Guo & Zhao (2002), as on the CPU: solve the implicit half-force porous velocity.
// Fan rise is a force per volume; porous resistance is an acceleration times density.
struct ZoneMotion { u: vec3<f32>, force: vec3<f32> }
const ZONE_WORDS: u32 = 20u;
// The header of zone z, after the flags and the cells' zones.
fn zone_base(z: u32) -> u32 { return 2u * params.n + ZONE_WORDS * z; }
fn zone_float(b: u32, k: u32) -> f32 { return bitcast<f32>(fluid[b + k]); }
// Every velocity the CPU takes from `velocity_force` (the collision, the moments, the wall
// samples, the gradient's velocities) comes from here, so a zone cell next to a wall or in the
// gradient's stencil sees its zone as on the CPU.
fn zone_motion(cell: u32, rho: f32, j: vec3<f32>) -> ZoneMotion {
    var force = rho * acc_of(cell);
    if !ZONES { return ZoneMotion((j + 0.5 * force) / rho, force); }
    let z = fluid[params.n + cell];
    if z == 0u { return ZoneMotion((j + 0.5 * force) / rho, force); }
    let b = zone_base(z - 1u);
    let alpha = zone_float(b, 8u);
    let beta = zone_float(b, 9u);
    if fluid[b] == 1u {
        let axis = fluid[b + 1u];
        force[axis] = force[axis] + zone_float(b, 10u) * zone_float(b, 12u) / f32(fluid[b + 15u]);
    }
    let v = (j + 0.5 * force) / rho;
    if alpha == 0.0 && beta == 0.0 { return ZoneMotion(v, force); }
    let c0 = 0.5 * (1.0 + 0.5 * alpha);
    let speed = length(v);
    // Scale the root: c0*c0 can overflow f32 for a strong, still representable Darcy term.
    let term = sqrt(0.5 * beta) * sqrt(speed);
    let norm = max(c0, term);
    let c = c0 / norm;
    let s = term / norm;
    let scale = (1.0 / norm) / (c + sqrt(c*c + s*s));
    let u = v * scale;
    force = force - rho * (alpha * u + (beta * speed * scale) * u);
    return ZoneMotion(u, force);
}

// The scalar equilibrium w_q T (1 + 4 c_q·u), shifted by w_q T₀ like the populations.
fn eq_t(q: u32, theta: f32, u: vec3<f32>) -> f32 {
    let cu = 4.0 * dot(vec3<f32>(c_of(q)), u);
    return wt_of(q) * (theta * (1.0 + cu) + params.therm.y * cu);
}

fn cell_of(lid: u32, wg: vec3<u32>) -> u32 {
    return (wg.y * params.groups_x + wg.x) * WG + lid;
}

// Whether `cell` is a fluid cell, which collides. Under the on-node bounce a boundary node's flag
// word is 2 (native.rs, NODE: the fluid bit clear): it streams, but it is the wall, not fluid
// (see `node_bounce`). The wall model's and the halfway bounce's rows past the fluid bit never
// meet it: the wall models exclude each other.
fn is_fluid(cell: u32) -> bool {
    if ON_NODE { return (fluid[cell] & 1u) != 0u; }
    return fluid[cell] != 0u;
}

// A cell's grid coordinates (integer divisions once per cell, not once per direction).
fn coords(cell: u32) -> vec3<i32> {
    let plane = params.nx * params.ny;
    return vec3<i32>(i32(cell % params.nx), i32((cell % plane) / params.nx), i32(cell / plane));
}

// The cell at `p`, wrapped periodically. A lattice step moves at most one cell per axis, so a
// compare and an add per axis replace the remainder.
fn wrapped(p: vec3<i32>) -> u32 {
    let size = vec3<i32>(i32(params.nx), i32(params.ny), i32(params.nz));
    var w = select(p, p + size, p < vec3<i32>(0));
    w = select(w, w - size, w >= size);
    return u32((w.z * size.y + w.y) * size.x + w.x);
}

// Where population q of the cell at `xyz` is stored in the given AA orientation: in place when
// even, reversed at the upstream neighbour when odd.
fn population_index(q: u32, cell: u32, xyz: vec3<i32>, phase: u32) -> u32 {
    if phase == 0u { return q * params.n + cell; }
    return opp(q) * params.n + wrapped(xyz - c_of(q));
}

fn population(q: u32, cell: u32, xyz: vec3<i32>) -> f32 {
    if AA_MODE { return f[population_index(q, cell, xyz, params.phase.x)]; }
    return f[q * params.n + cell];
}

// Collision's output at its source cell, before the boundary rules.
fn post_index(q: u32, cell: u32, xyz: vec3<i32>) -> u32 {
    if !AA_MODE { return q * params.n + cell; }
    if params.phase.x == 0u { return opp(q) * params.n + cell; }
    return q * params.n + wrapped(xyz + c_of(q));
}

fn post(q: u32, cell: u32) -> f32 {
    return f[post_index(q, cell, aa_coords(cell))];
}

fn streamed(q: u32, cell: u32, xyz: vec3<i32>) -> f32 {
    if AA_MODE { return f[population_index(q, cell, xyz, params.phase.x ^ 1u)]; }
    return g[q * params.n + cell];
}

fn store_streamed(q: u32, cell: u32, xyz: vec3<i32>, v: f32) {
    if AA_MODE { f[population_index(q, cell, xyz, params.phase.x ^ 1u)] = v; }
    else { g[q * params.n + cell] = v; }
}

// The coordinates the AA addressing needs; none in the two-buffer layout.
fn aa_coords(cell: u32) -> vec3<i32> {
    if AA_MODE { return coords(cell); }
    return vec3<i32>(0);
}

// Two-relaxation-time collision with Guo forcing, in place in f (Ginzburg et al. 2008; Guo et
// al. 2002; Krüger et al. 2017 ch. 10), and the chunk's largest speed.
@compute @workgroup_size(WG)
fn collide(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    speed[lid] = 0.0;
    eddy[lid] = 0.0;
    if cell < params.n && is_fluid(cell) {
        collide_cell(cell, lid);
    }
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k {
            speed[lid] = max(speed[lid], speed[lid + k]);
            eddy[lid] = max(eddy[lid], eddy[lid + k]);
        }
        workgroupBarrier();
    }
    if lid == 0u {
        atomicMax(&stats[0], bitcast<u32>(speed[0]));
        if turbulent() { atomicMax(&stats[3], bitcast<u32>(eddy[0])); }
    }
}

fn turbulent() -> bool {
    return SMAGORINSKY || VREMAN || SA;
}

// The non-equilibrium flux P = Σ c c h − δρ c_s² I − ρ u u + ½ (u F + F u): its diagonal (xx, yy,
// zz) and off-diagonal (xy, xz, yz) parts.
struct Flux {
    d: vec3<f32>,
    o: vec3<f32>,
};

fn flux(fq: ptr<function, array<f32, 19>>, drho: f32, rho: f32, u: vec3<f32>, force: vec3<f32>, forced: bool) -> Flux {
    // (Opposite directions share c c, so by pairs.)
    var d = vec3<f32>(0.0);
    var o = vec3<f32>(0.0);
    for (var q = 1u; q < Q; q = q + 2u) {
        let c = vec3<f32>(c_of(q));
        let v = (*fq)[q] + (*fq)[q + 1u];
        d = d + c * c * v;
        o = o + vec3<f32>(c.x * c.y, c.x * c.z, c.y * c.z) * v;
    }
    let cs2 = 1.0 / 3.0;
    var pd = d - vec3<f32>(drho * cs2) - rho * u * u;
    var po = o - rho * vec3<f32>(u.x * u.y, u.x * u.z, u.y * u.z);
    if forced {
        pd = pd + u * force;
        po = po + 0.5 * vec3<f32>(u.x * force.y + force.x * u.y, u.x * force.z + force.x * u.z, u.y * force.z + force.y * u.z);
    }
    return Flux(pd, po);
}

// A cell's relaxation rate under Smagorinsky's model (fieldcraft_lbm::turbulence::omega): never
// faster than the fluid's `omega0`, and `omega0` where the flux is not a usable number.
// `c2` is the cell's C² (`smagorinsky_c2`).
fn smagorinsky_omega(p: Flux, rho: f32, omega0: f32, c2: f32) -> f32 {
    let tau0 = 1.0 / omega0;
    let pp = dot(p.d, p.d) + 2.0 * dot(p.o, p.o);
    let tau = 0.5 * (tau0 + sqrt(tau0 * tau0 + 18.0 * 1.4142135 * c2 * sqrt(pp) / rho));
    if tau >= tau0 && tau < 1e30 { return 1.0 / tau; }
    return omega0;
}

// The eddy viscosity of `smagorinsky_omega`'s rate, (τ − τ₀)/3, written as
// ½ X / (√(τ₀² + X) + τ₀) / 3 with X = 18√2 C² |P| / ρ: the difference 1/ω − 1/ω₀ of two nearly
// equal numbers keeps few f32 digits where ν_t ≪ ν, and dynamic σ takes ν_t itself. 0 where |P|
// is below `floor`, the rounding of the flux's sum (see `flux_floor`).
fn smagorinsky_nu(p: Flux, rho: f32, omega0: f32, c2: f32, floor: f32) -> f32 {
    let tau0 = 1.0 / omega0;
    let pp = dot(p.d, p.d) + 2.0 * dot(p.o, p.o);
    if !(pp > floor * floor) { return 0.0; }
    let x = 18.0 * 1.4142135 * c2 * sqrt(pp) / rho;
    let nu = 0.5 * x / (sqrt(tau0 * tau0 + x) + tau0) / 3.0;
    if nu > 0.0 && nu < 1e30 { return nu; }
    return 0.0;
}

// What |P| of a cell of density deviation `drho` and velocity `u` is not resolved in f32: each
// population's deviation is rounded to about ε (|δρ| + ρ |u|) of itself, and the flux sums them
// (16 ε of that). Below it the flux is the rounding of a state near equilibrium, not a strain;
// dynamic σ multiplies ν_t by L_VK² (large where ∇²u is small), so it would take that noise for
// an eddy viscosity (a channel started at equilibrium differed from the CPU by 6e-3 of its speed
// after the first step).
fn flux_floor(drho: f32, rho: f32, u: vec3<f32>) -> f32 {
    return 16.0 * 1.1920929e-7 * (abs(drho) + rho * length(u));
}

// Smagorinsky's C² of `cell`: with Van Driest's damping, the constant times the cell's factor
// 1 − exp(−y u_τ / ν / A⁺) squared (fieldcraft_lbm::wall::Walls::factor: 1 where no wall
// reaches the cell, and once the exponent passes 40).
fn smagorinsky_c2(cell: u32) -> f32 {
    if !VAN_DRIEST { return params.smag.x; }
    let d = params.wall.z;
    let owner = bitcast<u32>(damping[9u * d + 2u * cell + 1u]);
    if owner >= d { return params.smag.x; }
    let ut = damping[owner];
    let x = damping[9u * d + 2u * cell] * ut / params.smag.w * bitcast<f32>(params.wall.w);
    var factor = 1.0;
    if x == x && x < 40.0 { factor = 1.0 - exp(-x); }
    return params.smag.x * factor * factor;
}

// Spalding's y⁺(u⁺) (x) and its slope dy⁺/du⁺ (y) with Kármán's constant `kappa` and the
// intercept `b` (fieldcraft_lbm::wall::spalding).
fn spalding(up: f32, kappa: f32, b: f32) -> vec2<f32> {
    let e = exp(-kappa * b);
    let k = kappa * up;
    let rest = exp(k) - 1.0 - k - k * k / 2.0;
    return vec2<f32>(up + e * (rest - k * k * k / 6.0), 1.0 + kappa * e * rest);
}

// The friction velocity from Spalding's law at speed `speed` and distance `y`
// (fieldcraft_lbm::wall::friction_velocity): u⁺ y⁺(u⁺) = U y / ν by Newton steps from the log
// law, guarded by bisection below the sublayer's √(U y / ν); 0 at rest or with a number that is
// not usable.
fn spalding_friction(speed: f32, y: f32, nu: f32) -> f32 {
    return spalding_root(speed, y, nu, 0.4, 5.5);
}

// [`spalding_friction`] with Kármán's constant `kappa` and the intercept `b`.
fn spalding_root(speed: f32, y: f32, nu: f32, kappa: f32, b: f32) -> f32 {
    let re = speed * y / nu;
    if !(re > 0.0) || re > 1e30 { return 0.0; }
    var lo = 0.0;
    var hi = sqrt(re);
    var up = clamp(log(re) / kappa + b, 1e-30, hi);
    var last = 3.0e38;
    for (var i = 0u; i < 100u; i = i + 1u) {
        let s = spalding(up, kappa, b);
        let value = up * s.x - re;
        if value == 0.0 { break; }
        if value > 0.0 { hi = up; } else { lo = up; }
        if hi - lo <= 1e-6 * hi { break; }
        // Newton while it lands inside the bracket and at least halves the residual.
        let newton = up - value / (s.x + up * s.y);
        let fast = newton > lo && newton < hi && abs(value) <= 0.5 * last;
        last = abs(value);
        if fast { up = newton; } else { up = 0.5 * (lo + hi); }
    }
    if up > 0.0 { return speed / up; }
    return 0.0;
}

// ---- The Spalart–Allmaras model's own wall law (fieldcraft_lbm::sa_law, in f32) ----
//
// u⁺(y⁺) = F(κ y⁺) / κ, F the integral from 0 of (x³ + a) / (x⁴ + x³ + a), a = c_v1³, in closed
// form: per quadratic factor x² + p x + q of the quartic, with its partial fraction (A x + B) and
// d = √(4q − p²), ½ A ln((x² + p x + q) / q) + ((2B − A p) / d) (atan((2x + p) / d) − atan(p / d)).

// ln(1 + s) as 2 atanh(t), t = s / (2 + s), by its series t + t³/3 + t⁵/5 + t⁷/7: WGSL has no
// log1p and log(1 + s) loses s's digits. For the law's two factors and x < 1, s = x (x + p) / q
// lies in (−0.27, 0.38), so |t| < 0.16 and the terms left out, from t⁹/9, are below 2⁻²⁴ of the sum.
fn sa_law_log1p(s: f32) -> f32 {
    let t = s / (2.0 + s);
    let t2 = t * t;
    return 2.0 * t * (1.0 + t2 * (1.0 / 3.0 + t2 * (1.0 / 5.0 + t2 * (1.0 / 7.0))));
}

// One factor's integral from 0 to x (sa_law::factor_integral). The two arctangents' difference is
// atan2(2x / d, 1 + p (2x + p) / d²), the same angle without their cancellation at small x. The
// logarithm below x = 1 is `sa_law_log1p`'s; from 1 it is 2 ln x + ln(1 + (p + q/x) / x) − ln q,
// which never forms x².
fn sa_law_factor(x: f32, p: f32, q: f32, a: f32, b: f32) -> f32 {
    let d = sqrt(4.0 * q - p * p);
    var l = 0.0;
    if x < 1.0 {
        l = sa_law_log1p(x * (x + p) / q);
    } else {
        l = 2.0 * log(x) + log(1.0 + (p + q / x) / x) - log(q);
    }
    return 0.5 * a * l + (2.0 * b - a * p) / d * atan2(2.0 * x / d, 1.0 + p * (2.0 * x + p) / (d * d));
}

// u⁺(y⁺) of the model's constant-stress layer (sa_law::u_plus); 0 at y⁺ ≤ 0 or for a number that
// is not usable.
fn sa_law_u_plus(yp: f32) -> f32 {
    let x = SA_KAPPA * yp;
    if !(x > 0.0) { return 0.0; }
    return (sa_law_factor(x, SA_LAW_P1, SA_LAW_Q1, SA_LAW_A1, SA_LAW_B1) + sa_law_factor(x, SA_LAW_P2, SA_LAW_Q2, SA_LAW_A2, SA_LAW_B2)) / SA_KAPPA;
}

// The y⁺ with y⁺ u⁺(y⁺) = re (sa_law::y_plus_for_reynolds); 0 for a `re` that is not usable. The
// root is between √re (u⁺ ≤ y⁺) and re / u⁺(√re) (u⁺ rises). g(y) = y u⁺(y) − re is convex, so
// Newton's steps from the upper end come down on the root from above; each is taken when it lands
// strictly inside the bracket, which then shrinks, and a bisection is taken when one does not. It
// stops on a zero residual, on a Newton step that does not move y, or when the bracket holds no
// number strictly inside. SA_LAW_STEPS bounds it and is not reached: a step cuts the distance to
// the root by more than half.
fn sa_law_y_plus(re: f32) -> f32 {
    if !(re > 0.0 && re <= SA_LAW_RE_MAX) { return 0.0; }
    var lo = sqrt(re);
    let u_lo = sa_law_u_plus(lo);
    if !(u_lo > 0.0) { return 0.0; }
    var hi = re / u_lo;
    var y = hi;
    for (var i = 0u; i < SA_LAW_STEPS; i = i + 1u) {
        let u = sa_law_u_plus(y);
        let value = y * u - re;
        if value > 0.0 { hi = y; } else if value < 0.0 { lo = y; } else { break; }
        // d/dy (y u⁺) = u⁺ + y / (1 + ν_t⁺), ν_t⁺ = κ y⁺ f_v1(κ y⁺).
        let x = SA_KAPPA * y;
        let newton = y - value / (u + y / (1.0 + x * sa_fv1(x)));
        if newton > lo && newton < hi {
            y = newton;
            continue;
        }
        if newton == y { break; }
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) { break; }
        y = mid;
    }
    if y > 0.0 { return y; }
    return 0.0;
}

// The friction velocity of a flow of speed `speed` at distance `y` from the wall, from the model's
// own law (sa_law::friction_velocity): u_τ with u_τ u⁺(y u_τ / ν) = U; 0 at rest or with a number
// that is not usable.
fn sa_law_friction(speed: f32, y: f32, nu: f32) -> f32 {
    if !(speed > 0.0 && y > 0.0 && nu > 0.0) { return 0.0; }
    return nu * sa_law_y_plus(speed * y / nu) / y;
}

// The wall-function bounce's shift of a population streamed in from the wall (fieldcraft_lbm::
// flow::Flow::apply_stress): direction q into wall cell `cell` (flagged with its row) along its
// normal plus one tangential axis a takes ½ τ_a c_a off, so the two such populations per axis take
// the stress from the cell's momentum and nothing from its mass; 0 for any other population.
fn bounce_shift(q: u32, cell: u32) -> f32 {
    let k = fluid[cell] >> 1u;
    if k == 0u { return 0.0; }
    let d = c_of(q) - vec3<i32>(round(walls[4u * (k - 1u)].xyz));
    if dot(d, d) != 1 { return 0.0; }
    return 0.5 * dot(walls[4u * (k - 1u) + 2u].xyz, vec3<f32>(d));
}

// The cell an on-node wall's law reads (fieldcraft_lbm::bounce::WallNode::sample): its interior node `interior`
// moved `row0.w − 1` cells into the fluid along the inward normal `row0.xyz`, where row0.w is the sample's
// distance in rows (1 for Han et al.'s interior node, MATCHING_ROWS for the matched wall).
fn node_sample(row0: vec4<f32>, interior: u32) -> u32 {
    let p = coords(interior) + vec3<i32>(round(row0.xyz)) * (i32(round(row0.w)) - 1);
    return u32((p.z * i32(params.ny) + p.y) * i32(params.nx) + p.x);
}

// The wall-function bounce's sample before the collision (fieldcraft_lbm::wall::Walls::
// sample_stress): wall cell k's stress ρ u_τ² along its own velocity parallel to its wall, u_τ
// from Spalding's law, or with SA_LAW from the Spalart–Allmaras model's own, at its distance; into row
// 2 (with u_τ in w) and row 3 (row 3 is what `wall_forces` gives the wall). Its rows: the unit normal into
// the fluid and the distance; the wall's velocity and the cell (as bits).
@compute @workgroup_size(WG)
fn bounce_sample(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let k = cell_of(lid, wg);
    if !(WALL_BOUNCE || ON_NODE) || k >= params.wall.x { return; }
    let a = walls[4u * k];
    let b = walls[4u * k + 1u];
    var cell = bitcast<u32>(b.w);
    if ON_NODE { cell = node_sample(a, cell); }
    var xyz = vec3<i32>(0);
    if AA_MODE && params.phase.x == 1u { xyz = coords(cell); }
    var drho = 0.0;
    var j = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        let v = population(q, cell, xyz);
        drho = drho + v;
        j = j + vec3<f32>(c_of(q)) * v;
    }
    let rho = 1.0 + drho;
    var stress = vec3<f32>(0.0);
    var friction = 0.0;
    if rho > 0.0 && rho < 1e30 {
        var u = (j + 0.5 * rho * acc_of(cell)) / rho;
        if ZONES { u = zone_motion(cell, rho, j).u; }
        let rel = u - b.xyz;
        let t = rel - dot(rel, a.xyz) * a.xyz;
        let speed = length(t);
        var ut = 0.0;
        if SA_LAW {
            ut = sa_law_friction(speed, a.w, params.smag.w);
        } else {
            ut = spalding_root(speed, a.w, params.smag.w, BOUNCE_KAPPA, BOUNCE_B);
        }
        let scale = rho * ut * ut / speed;
        if speed > 0.0 && scale < 1e30 {
            stress = scale * t;
            friction = ut;
        }
    }
    walls[4u * k + 2u] = vec4<f32>(stress, friction);
    walls[4u * k + 3u] = vec4<f32>(stress, walls[4u * k + 3u].w);
}

// Han, Ooka and Kikumoto's on-node wall-function bounce (`spalding_bounce`, their eq. 14;
// fieldcraft_lbm::bounce, whose notes state the scheme): boundary node k, after the collision of
// the fluid cells, in place of its own collision. Its rows in `walls`: the unit normal into the
// fluid and the distance `rows` (1 for spalding_bounce, MATCHING_ROWS for the matched wall); zero and its
// interior node (as bits), one cell into the fluid; the stress `bounce_sample` took at the sample row (xyz);
// and the momentum the node took from the
// fluid this step plus its half-cell body force (xyz, written here), with the index of one of the node's links (w, as bits),
// whose group (the node's box face) takes it in `wall_forces`. With n the inward normal and e1,
// e2 the two axes along the wall, every population of the node is assigned explicitly (no loop
// over the lattice directions that tests c_q: the NVIDIA GB10 driver, 580.159, miscompiles such
// loops; see `fd_neighbour`): each axis and wall-parallel population bounced back, each diagonal
// into the fluid n ± e the specular image −n ± e of the one arriving from the fluid less ½ τ·(±e),
// each one into the wall its opposite's new value, the rest population kept. The populations
// arriving from outside the box are never read (the CPU's free-slip ghost reaches nothing eq. 14
// sends back). The node's flag is NODE, so it streams but does not collide.
@compute @workgroup_size(WG)
fn node_bounce(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let k = cell_of(lid, wg);
    if !ON_NODE || k >= params.wall.x { return; }
    let normal = walls[4u * k].xyz;
    let interior = bitcast<u32>(walls[4u * k + 1u].w);
    let stress = walls[4u * k + 2u].xyz;
    let n = vec3<i32>(round(normal));
    // The node, one cell from its interior node against the normal (inside the box).
    let xyz = coords(interior) - n;
    let cell = u32((xyz.z * i32(params.ny) + xyz.y) * i32(params.nx) + xyz.x);
    var fq: array<f32, 19>;
    for (var q = 0u; q < Q; q = q + 1u) {
        fq[q] = population(q, cell, xyz);
    }
    // The node's half cell's body force, ½ ρ a (fieldcraft_lbm::bounce::WallNode::body): ρ the sample's
    // density, 1 plus its deviations. The collision conserves mass, so these are the populations
    // `bounce_sample` took the density from, and no row carries it.
    let sample_cell = node_sample(walls[4u * k], interior);
    let sxyz = coords(sample_cell);
    var rho_s = 1.0;
    for (var q = 0u; q < Q; q = q + 1u) {
        rho_s = rho_s + population(q, sample_cell, sxyz);
    }
    let body = 0.5 * rho_s * acc_of(cell);
    // For the inward normal along +axis: the axis directions into (a_in) and out of (a_out) the
    // fluid; the diagonals into the fluid along +e (dp) and −e (dm), and their images into the
    // wall (mp = −n + e, mm = −n − e), for e1 (…1) and e2 (…2); the four wall-parallel pairs
    // (q, q + 1).
    var a_in = 1u;
    var a_out = 2u;
    var dp1 = 7u;
    var dm1 = 9u;
    var mp1 = 10u;
    var mm1 = 8u;
    var dp2 = 11u;
    var dm2 = 13u;
    var mp2 = 14u;
    var mm2 = 12u;
    var pa = 3u;
    var pb = 5u;
    var pc = 15u;
    var pd = 17u;
    var e1 = vec3<f32>(0.0, 1.0, 0.0);
    var e2 = vec3<f32>(0.0, 0.0, 1.0);
    if n.y != 0 {
        // e1 = z, e2 = x.
        a_in = 3u;
        a_out = 4u;
        dp1 = 15u;
        dm1 = 17u;
        mp1 = 18u;
        mm1 = 16u;
        dp2 = 7u;
        dm2 = 10u;
        mp2 = 9u;
        mm2 = 8u;
        pa = 5u;
        pb = 1u;
        pc = 11u;
        pd = 13u;
        e1 = vec3<f32>(0.0, 0.0, 1.0);
        e2 = vec3<f32>(1.0, 0.0, 0.0);
    } else if n.z != 0 {
        // e1 = x, e2 = y.
        a_in = 5u;
        a_out = 6u;
        dp1 = 11u;
        dm1 = 14u;
        mp1 = 13u;
        mm1 = 12u;
        dp2 = 15u;
        dm2 = 18u;
        mp2 = 17u;
        mm2 = 16u;
        pa = 1u;
        pb = 3u;
        pc = 7u;
        pd = 9u;
        e1 = vec3<f32>(1.0, 0.0, 0.0);
        e2 = vec3<f32>(0.0, 1.0, 0.0);
    }
    if n.x + n.y + n.z < 0 {
        // The inward normal along −axis: into the fluid and into the wall trade places.
        let t0 = a_in;
        a_in = a_out;
        a_out = t0;
        let t1 = dp1;
        dp1 = mp1;
        mp1 = t1;
        let t2 = dm1;
        dm1 = mm1;
        mm1 = t2;
        let t3 = dp2;
        dp2 = mp2;
        mp2 = t3;
        let t4 = dm2;
        dm2 = mm2;
        mm2 = t4;
    }
    let s1 = dot(stress - body, e1);
    let s2 = dot(stress - body, e2);
    // Eq. 14: into the fluid.
    let o_in = fq[a_out];
    let o_p1 = fq[mp1] - 0.5 * s1;
    let o_m1 = fq[mm1] + 0.5 * s1;
    let o_p2 = fq[mp2] - 0.5 * s2;
    let o_m2 = fq[mm2] + 0.5 * s2;
    // The momentum the node takes from the fluid: what arrived from it less what goes back.
    let nf = vec3<f32>(n);
    var taken = -nf * fq[a_out] + (e1 - nf) * fq[mp1] - (nf + e1) * fq[mm1] + (e2 - nf) * fq[mp2] - (nf + e2) * fq[mm2];
    taken = taken - (nf * o_in + (nf + e1) * o_p1 + (nf - e1) * o_m1 + (nf + e2) * o_p2 + (nf - e2) * o_m2);
    f[post_index(0u, cell, xyz)] = fq[0];
    f[post_index(a_in, cell, xyz)] = o_in;
    f[post_index(dp1, cell, xyz)] = o_p1;
    f[post_index(dm1, cell, xyz)] = o_m1;
    f[post_index(dp2, cell, xyz)] = o_p2;
    f[post_index(dm2, cell, xyz)] = o_m2;
    // Into the wall: the opposite's value (it streams out of the box).
    f[post_index(a_out, cell, xyz)] = o_in;
    f[post_index(mm1, cell, xyz)] = o_p1;
    f[post_index(mp1, cell, xyz)] = o_m1;
    f[post_index(mm2, cell, xyz)] = o_p2;
    f[post_index(mp2, cell, xyz)] = o_m2;
    // Along the wall: bounced back.
    f[post_index(pa, cell, xyz)] = fq[pa + 1u];
    f[post_index(pa + 1u, cell, xyz)] = fq[pa];
    f[post_index(pb, cell, xyz)] = fq[pb + 1u];
    f[post_index(pb + 1u, cell, xyz)] = fq[pb];
    f[post_index(pc, cell, xyz)] = fq[pc + 1u];
    f[post_index(pc + 1u, cell, xyz)] = fq[pc];
    f[post_index(pd, cell, xyz)] = fq[pd + 1u];
    f[post_index(pd + 1u, cell, xyz)] = fq[pd];
    walls[4u * k + 3u] = vec4<f32>(taken + body, walls[4u * k + 3u].w);
}

// Van Driest's refresh (fieldcraft_lbm::wall::Walls::refresh): wall cell k's friction velocity
// from its own velocity before the collision.
@compute @workgroup_size(WG)
fn damping_refresh(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let k = cell_of(lid, wg);
    let d = params.wall.z;
    if !VAN_DRIEST || k >= d { return; }
    let base = d + 8u * k;
    let normal = vec3<f32>(damping[base], damping[base + 1u], damping[base + 2u]);
    let y = damping[base + 3u];
    let wall = vec3<f32>(damping[base + 4u], damping[base + 5u], damping[base + 6u]);
    let cell = bitcast<u32>(damping[base + 7u]);
    var xyz = vec3<i32>(0);
    if AA_MODE && params.phase.x == 1u { xyz = coords(cell); }
    var drho = 0.0;
    var j = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        let v = population(q, cell, xyz);
        drho = drho + v;
        j = j + vec3<f32>(c_of(q)) * v;
    }
    let rho = 1.0 + drho;
    var ut = 0.0;
    if rho > 0.0 && rho < 1e30 {
        var rel = (j + 0.5 * rho * acc_of(cell)) / rho - wall;
        if ZONES { rel = zone_motion(cell, rho, j).u - wall; }
        ut = spalding_friction(length(rel - dot(rel, normal) * normal), y, params.smag.w);
    }
    damping[k] = ut;
}

// Musker's u⁺ at y⁺ (x) and its slope du⁺/dy⁺ (y) (fieldcraft_lbm::wall::musker).
fn musker(yp: f32) -> vec2<f32> {
    let a = 2.0 / 16.7;
    let t = a * yp - 8.15 / 16.7;
    let q = yp * yp - 8.15 * yp + 86.0;
    let u = 5.424 * atan(t) + 0.434 * (9.6 * log(yp + 10.6) - 2.0 * log(q)) - 3.5072790;
    let du = 5.424 * a / (1.0 + t * t) + 0.434 * (9.6 / (yp + 10.6) - 2.0 * (2.0 * yp - 8.15) / q);
    return vec2<f32>(u, du);
}

// The friction velocity from Musker's profile at speed `speed` and distance `y`
// (fieldcraft_lbm::wall::musker_friction): u_τ u⁺(y u_τ / ν) = U by Newton steps guarded by
// bisection, the bracket grown from the sublayer's √(ν U / y); 0 at rest.
fn musker_friction(speed: f32, y: f32, nu: f32) -> f32 {
    if !(speed > 0.0) || speed > 1e30 { return 0.0; }
    var lo = 0.0;
    var hi = sqrt(nu * speed / y);
    for (var i = 0u; i < 60u; i = i + 1u) {
        if hi * musker(y * hi / nu).x - speed > 0.0 { break; }
        lo = hi;
        hi = 2.0 * hi;
    }
    var ut = 0.5 * (lo + hi);
    for (var i = 0u; i < 60u; i = i + 1u) {
        let m = musker(y * ut / nu);
        let value = ut * m.x - speed;
        if value == 0.0 { break; }
        if value > 0.0 { hi = ut; } else { lo = ut; }
        if hi - lo <= 1e-6 * hi { break; }
        let newton = ut - value / (m.x + y * ut / nu * m.y);
        if newton > lo && newton < hi { ut = newton; } else { ut = 0.5 * (lo + hi); }
    }
    return ut;
}

// The wall model's sample (fieldcraft_lbm::wall::Walls::sample): wall cell k's second cell's
// velocity before the collision gives u_τ, then the wall cell's modelled velocity ũ(y₁) along the
// direction parallel to the wall (ũ Musker's profile) and its rate 1 / (3 (ν + ν_t) + ½), ν_t the mixing length
// (κ y₁ (1 − exp(−y₁⁺/A⁺)))² |∂ũ/∂y|, κ = 0.384, A⁺ = 26.
@compute @workgroup_size(WG)
fn wall_sample(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let k = cell_of(lid, wg);
    if !WALL_MODEL || k >= params.wall.x { return; }
    let a = walls[4u * k];
    let b = walls[4u * k + 1u];
    let second = bitcast<u32>(b.w);
    var xyz = vec3<i32>(0);
    if AA_MODE && params.phase.x == 1u { xyz = coords(second); }
    var drho = 0.0;
    var j = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        let v = population(q, second, xyz);
        drho = drho + v;
        j = j + vec3<f32>(c_of(q)) * v;
    }
    let rho = 1.0 + drho;
    let nu = params.smag.w;
    var out = vec4<f32>(b.xyz, 1.0 / (3.0 * nu + 0.5));
    if rho > 0.0 && rho < 1e30 {
        var u2 = (j + 0.5 * rho * acc_of(second)) / rho;
        if ZONES { u2 = zone_motion(second, rho, j).u; }
        let rel = u2 - b.xyz;
        let t = rel - dot(rel, a.xyz) * a.xyz;
        let speed = length(t);
        let ut = musker_friction(speed, 3.0 * a.w, nu);
        if ut > 0.0 {
            let y_plus = a.w * ut / nu;
            let m = musker(y_plus);
            let up = m.x;
            let dudy = ut * ut / nu * m.y;
            let l = MIXING_KAPPA * a.w * (1.0 - exp(-y_plus / MIXING_A_PLUS));
            let nu_t = l * l * abs(dudy);
            let u1 = ut * up;
            if u1 < 1e30 && nu_t < 1e30 {
                out = vec4<f32>(b.xyz + (u1 / speed) * t, 1.0 / (3.0 * (nu + nu_t) + 0.5));
            }
        }
    }
    walls[4u * k + 2u] = out;
}

// The wall model's reconstruction of `cell` (fieldcraft_lbm::wall::Walls::reconstruct), in the
// populations' deviations from the weights: false when it is not a modelled wall cell.
fn wall_rebuild(cell: u32, fq: ptr<function, array<f32, 19>>, acc: vec3<f32>) -> bool {
    let k = fluid[cell] >> 1u;
    if k == 0u { return false; }
    let n = walls[4u * (k - 1u)].xyz;
    let u = walls[4u * (k - 1u) + 2u].xyz - 0.5 * acc;
    // ρ₀ + 2 ρ₊ over the known populations (c·n ≤ 0): Σ w over them is 1.
    var s = 0.0;
    for (var q = 0u; q < Q; q = q + 1u) {
        let cn = dot(vec3<f32>(c_of(q)), n);
        if cn == 0.0 { s = s + (*fq)[q]; } else if cn < 0.0 { s = s + 2.0 * (*fq)[q]; }
    }
    let rho = (1.0 + s) / (1.0 - dot(u, n));
    if !(rho > 0.0) || rho > 1e30 { return false; }
    let uu = dot(u, u);
    var d = vec3<f32>(0.0);
    var o = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        var kq = q;
        if dot(vec3<f32>(c_of(q)), n) > 0.0 { kq = opp(q); }
        let ck = vec3<f32>(c_of(kq));
        let cu = dot(ck, u);
        let f1 = (*fq)[kq] - w_of(kq) * (rho - 1.0 + rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * uu));
        let c = vec3<f32>(c_of(q));
        d = d + (c * c - vec3<f32>(1.0 / 3.0)) * f1;
        o = o + vec3<f32>(c.x * c.y, c.x * c.z, c.y * c.z) * f1;
    }
    for (var q = 0u; q < Q; q = q + 1u) {
        let c = vec3<f32>(c_of(q));
        let cu = dot(c, u);
        let qp = dot(c * c - vec3<f32>(1.0 / 3.0), d) + 2.0 * dot(vec3<f32>(c.x * c.y, c.x * c.z, c.y * c.z), o);
        (*fq)[q] = w_of(q) * (rho - 1.0 + rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * uu) + 4.5 * qp);
    }
    return true;
}

// The wall model's rate of `cell` from the last sample, or a negative number when it is not a
// modelled wall cell.
fn wall_omega(cell: u32) -> f32 {
    let k = fluid[cell] >> 1u;
    if k == 0u { return -1.0; }
    return walls[4u * (k - 1u) + 2u].w;
}

// Spalding's slope du⁺/dy⁺ at y⁺ (fieldcraft_lbm::wall::spalding_u_plus): bisection on y⁺(u⁺), which rises
// with u⁺ from 0. It stops when the bracket is 1e-6 of its upper end, about 8 f32 ulps (one ulp is 2⁻²³ ≈ 1.2e-7
// of the value): the slope needs no more, and the CPU's 1e-14 is below f32's resolution. The cap is the CPU's
// SPALDING_ITERATIONS: the bracket halves each step, so the cap is reached only at a bracket near 2⁻¹⁰⁰ of y⁺.
fn spalding_slope(y_plus: f32) -> f32 {
    var lo = 0.0;
    var hi = y_plus;
    for (var i = 0u; i < SPALDING_ITERATIONS; i = i + 1u) {
        if hi - lo <= 1e-6 * hi { break; }
        let mid = 0.5 * (lo + hi);
        if spalding(mid, BOUNCE_KAPPA, BOUNCE_B).x < y_plus { lo = mid; } else { hi = mid; }
    }
    return 1.0 / spalding(0.5 * (lo + hi), BOUNCE_KAPPA, BOUNCE_B).y;
}

// The matched wall's mixing-length rate of the layer cell `row` cells from the wall for the node's friction
// velocity `ut_in` (fieldcraft_lbm::bounce::mixing_rate, with the fluid's ν = params.smag.w); 0 when not finite.
fn mixing_rate(ut_in: f32, row: u32) -> f32 {
    let nu = params.smag.w;
    let ut = select(0.0, ut_in, ut_in > 0.0 && ut_in < 1e30);
    let y = f32(row);
    let y_plus = y * ut / nu;
    let dudy = ut * ut / nu * spalding_slope(y_plus);
    let l = MIXING_KAPPA * y * (1.0 - exp(-y_plus / MIXING_A_PLUS));
    let nu_t = l * l * dudy;
    let rate = 1.0 / (3.0 * (nu + nu_t) + 0.5);
    return select(0.0, rate, rate > 0.0 && rate < 1e30);
}

// The rate of a matched wall's layer cell from its node's last sample (its flag word holds slot + 1, with
// slot = node · LAYER_ROWS + row − 1, native.rs); −1 for any other cell.
fn layer_omega(cell: u32) -> f32 {
    let s = fluid[cell] >> 1u;
    // The divisor is clamped: with no layers (LAYER_ROWS 0) the pipeline still folds the division, and a
    // division by a constant zero is refused when the kernels are created.
    let layers = max(LAYER_ROWS, 1u);
    if LAYER_ROWS == 0u || s == 0u { return -1.0; }
    let slot = s - 1u;
    return mixing_rate(walls[4u * (slot / layers) + 2u].w, slot % layers + 1u);
}

// The rate a cell relaxes with from its wall: the wall model's, or the matched wall's layer rate; −1 for none.
fn own_omega(cell: u32) -> f32 {
    if WALL_MODEL { return wall_omega(cell); }
    return layer_omega(cell);
}

// The eddy viscosity of a cell relaxing at `w` (c_s² = ⅓), kept for the reply and, with heat, for
// the scalar lattice.
fn record_eddy(cell: u32, lid: u32, w: f32, u: vec3<f32>) {
    record_eddy_nu(cell, lid, max((1.0 / w - 1.0 / params.omega_plus) / 3.0, 0.0), u);
}

// A cell's eddy viscosity `nu_t` itself, recorded as `record_eddy` does (dynamic σ: the model's
// ν_t sets σ and stays out of the rate).
fn record_eddy_nu(cell: u32, lid: u32, nu_t: f32, u: vec3<f32>) {
    eddy[lid] = nu_t;
    if has_heat() { moments[cell] = vec4<f32>(u, nu_t); }
}

// ---- The finite-difference velocity gradient (the hybrid collision, Vreman's model) ----
//
// fieldcraft_lbm::hrr::gradient and ::laplacian on the GPU. `gradient_velocity` runs before the
// collision and leaves every cell's velocity in `velocity`, so the collision reads its six axis
// neighbours' velocities of the same time level. The neighbours are the explicit ±x, ±y, ±z cells
// (no loop over the lattice directions: see the note at `fd_neighbour`), across a periodic face
// the periodic image, as fieldcraft_lbm::flow::neighbour defines them; a solid cell or one beyond
// a face that is not periodic is missing. Centred differences with both neighbours, first-order
// one-sided with one, 0 with none; the Laplacian's second difference along an axis only with both.

const NONE: u32 = 0xffffffffu;

fn gradients() -> bool {
    return HRR || VREMAN || SA;
}

// Whether the collision itself takes the gradient (the Spalart–Allmaras model's vorticity is
// `sa_prepare`'s).
fn collision_gradient() -> bool {
    return HRR || VREMAN;
}

// Every cell's velocity before the collision, computed as `collide_cell` computes it (the wall
// model's reconstruction included), into `velocity`; 0 in solid cells and where the density is
// not a positive number (the collision then stops the run).
@compute @workgroup_size(WG)
fn gradient_velocity(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if !gradients() || cell >= params.n { return; }
    var u = vec3<f32>(0.0);
    if is_fluid(cell) {
        var xyz = vec3<i32>(0);
        if AA_MODE && params.phase.x == 1u { xyz = coords(cell); }
        var fq: array<f32, 19>;
        var drho = 0.0;
        var j = vec3<f32>(0.0);
        for (var q = 0u; q < Q; q = q + 1u) {
            let v = population(q, cell, xyz);
            fq[q] = v;
            drho = drho + v;
            j = j + vec3<f32>(c_of(q)) * v;
        }
        if WALL_MODEL && (fluid[cell] >> 1u) > 0u {
            if wall_rebuild(cell, &fq, acc_of(cell)) {
                drho = 0.0;
                j = vec3<f32>(0.0);
                for (var q = 0u; q < Q; q = q + 1u) {
                    drho = drho + fq[q];
                    j = j + vec3<f32>(c_of(q)) * fq[q];
                }
            }
        }
        let rho = 1.0 + drho;
        if rho > 0.0 && rho == rho && abs(rho) <= 1e30 {
            let force = rho * acc_of(cell);
            u = (j + 0.5 * force) / rho;
            if ZONES { u = zone_motion(cell, rho, j).u; }
        }
    }
    let n = params.n;
    let b = velocity_base();
    velocity[b + cell] = u.x;
    velocity[b + n + cell] = u.y;
    velocity[b + 2u * n + cell] = u.z;
}

fn velocity_of(cell: u32) -> vec3<f32> {
    let n = params.n;
    let b = velocity_base();
    return vec3<f32>(velocity[b + cell], velocity[b + n + cell], velocity[b + 2u * n + cell]);
}

// The first word of the gradient velocities this step reads: 0, or with the lagged velocity the half the previous
// step's collision wrote.
fn velocity_base() -> u32 {
    let w = params.periodic.w;
    return select(0u, w - 1u, w != 0u);
}

// The fluid cell one unit step `d` along an axis from the cell at `p`, or NONE. Each caller
// passes a constant axis vector: the NVIDIA GB10 driver (580.159) miscompiles some loops over the
// lattice directions that test a condition on c_q, so the stencil has no such loop.
fn fd_neighbour(p: vec3<i32>, d: vec3<i32>) -> u32 {
    let size = vec3<i32>(i32(params.nx), i32(params.ny), i32(params.nz));
    let periodic = params.periodic.xyz != vec3<u32>(0u);
    let w = p + d;
    if any(((w < vec3<i32>(0)) | (w >= size)) & !periodic) { return NONE; }
    let cell = wrapped(w);
    if !is_fluid(cell) { return NONE; }
    return cell;
}

// The derivative of u along one axis (d) and its second difference (dd) from the neighbours below
// (m) and above (p).
struct FdAxis {
    d: vec3<f32>,
    dd: vec3<f32>,
};

fn fd_axis(u: vec3<f32>, m: u32, p: u32) -> FdAxis {
    if m != NONE && p != NONE {
        let um = velocity_of(m);
        let up = velocity_of(p);
        return FdAxis(0.5 * (up - um), up - 2.0 * u + um);
    }
    if m != NONE { return FdAxis(u - velocity_of(m), vec3<f32>(0.0)); }
    if p != NONE { return FdAxis(velocity_of(p) - u, vec3<f32>(0.0)); }
    return FdAxis(vec3<f32>(0.0), vec3<f32>(0.0));
}

// The velocity gradient by rows, x = ∂_x u, y = ∂_y u, z = ∂_z u (α_ij = ∂_i u_j), and the
// Laplacian of each component.
struct Gradient {
    x: vec3<f32>,
    y: vec3<f32>,
    z: vec3<f32>,
    lap: vec3<f32>,
};

fn fd_gradient(cell: u32) -> Gradient {
    let p = coords(cell);
    let u = velocity_of(cell);
    let ax = fd_axis(u, fd_neighbour(p, vec3<i32>(-1, 0, 0)), fd_neighbour(p, vec3<i32>(1, 0, 0)));
    let ay = fd_axis(u, fd_neighbour(p, vec3<i32>(0, -1, 0)), fd_neighbour(p, vec3<i32>(0, 1, 0)));
    let az = fd_axis(u, fd_neighbour(p, vec3<i32>(0, 0, -1)), fd_neighbour(p, vec3<i32>(0, 0, 1)));
    return Gradient(ax.d, ay.d, az.d, ax.dd + ay.dd + az.dd);
}

fn gradient_norm2(g: Gradient) -> f32 {
    return dot(g.x, g.x) + dot(g.y, g.y) + dot(g.z, g.z);
}

// The strain rate ½ (∂_a u_b + ∂_b u_a) as a flux: xx, yy, zz and xy, xz, yz.
fn strain(g: Gradient) -> Flux {
    return Flux(vec3<f32>(g.x.x, g.y.y, g.z.z), 0.5 * vec3<f32>(g.x.y + g.y.x, g.x.z + g.z.x, g.y.z + g.z.y));
}

// Vreman's eddy viscosity (fieldcraft_lbm::vreman::eddy_viscosity), c √(B_β / α:α). B_β is the
// sum of the squared 2 × 2 minors of α, and the minors of rows i and j are the components of
// their cross product: never negative, and exactly 0 where α has one nonzero row or column. 0
// where the gradient is zero or not a usable number.
fn vreman_nu(g: Gradient) -> f32 {
    let aa = gradient_norm2(g);
    if !(aa > 0.0) || aa > 1e30 { return 0.0; }
    let a = cross(g.x, g.y);
    let b = cross(g.x, g.z);
    let c = cross(g.y, g.z);
    let nu = params.les.y * sqrt((dot(a, a) + dot(b, b) + dot(c, c)) / aa);
    if nu > 0.0 && nu < 1e30 { return nu; }
    return 0.0;
}

// The explicit eddy viscosity of a cell: the Spalart–Allmaras model's ν̃ f_v1 or Vreman's.
fn eddy_nu(cell: u32, g: Gradient) -> f32 {
    // `sa_update` left it in `moments`' w (free without heat, which the model refuses on the
    // device), so the collision binds no ν̃ buffer and stays within 8 storage buffers.
    if SA { return moments[cell].w; }
    return vreman_nu(g);
}

// ---- The Spalart–Allmaras model (fieldcraft_lbm::sa, in f32) ----

const SA_CB1: f32 = 0.1355;
const SA_SIGMA: f32 = 0.6666667;
const SA_CB2: f32 = 0.622;
const SA_CW2: f32 = 0.3;
const SA_CW3_6: f32 = 64.0;
const SA_CT3: f32 = 1.2;
const SA_CT4: f32 = 0.5;
const SA_CV2: f32 = 0.7;
const SA_CV3: f32 = 0.9;
const SA_CN1: f32 = 16.0;
const SA_RMAX: f32 = 10.0;
const SA_CELL: u32 = 0u;
const SA_WALL: u32 = 1u;
const SA_INFLOW: u32 = 2u;
const SA_OPEN: u32 = 3u;
// Not a box face's kind: a boundary node of the on-node wall across a face (sa::Side::Node).
const SA_NODE: u32 = 4u;
// stats words (see `stats`) and sa_gate offsets of ν̃'s sub-stepping.
const SA_MOST: u32 = 4u;
const SA_STOPPED: u32 = 6u;
const SA_COUNT_MOST: u32 = 7u;
const SA_SUB_MOST: u32 = 8u;
const SA_REMAINING: u32 = 9u;
const SA_DT: u32 = 10u;
const SA_COUNT: u32 = 11u;
const SA_BOUND: u32 = 12u;
const SA_GATE_RATE: u32 = 0u;
const SA_GATE_UPDATE: u32 = 3u;
// Why the sub-stepping stopped: the coefficients are not finite; more than SA_MAX_SUBSTEPS
// sub-steps; the fixed count breaks the monotone bound.
const SA_STOP_COEFFICIENTS: u32 = 1u;
const SA_STOP_SUBSTEPS: u32 = 2u;
const SA_STOP_FIXED: u32 = 3u;
// The lattice step needs more sub-steps than the slots the host encoded (`params.sa.z >> 16`): the host restores the
// chunk's start and runs it again with every slot.
const SA_STOP_BUDGET: u32 = 4u;

fn sa_cw1() -> f32 {
    return SA_CB1 / (SA_KAPPA * SA_KAPPA) + (1.0 + SA_CB2) / SA_SIGMA;
}

fn sa_fv1(chi: f32) -> f32 {
    let c3 = chi * chi * chi;
    return c3 / (c3 + SA_CV1_3);
}

fn sa_fv2(chi: f32) -> f32 {
    return 1.0 - chi / (1.0 + chi * sa_fv1(chi));
}

fn sa_ft2(chi: f32) -> f32 {
    return SA_CT3 * exp(-SA_CT4 * chi * chi);
}

fn sa_fn(chi: f32) -> f32 {
    if chi >= 0.0 { return 1.0; }
    let c3 = chi * chi * chi;
    return (SA_CN1 + c3) / (SA_CN1 - c3);
}

// f_w(r), r in [0, R_MAX]: r⁶ ≤ 1e6 and g⁶ ≤ 7.3e32 stay within f32; pow only for the ^(1/6) of
// a positive number.
fn sa_fw(r: f32) -> f32 {
    let r2 = r * r;
    let g = r + SA_CW2 * (r2 * r2 * r2 - r);
    let g2 = g * g;
    return g * pow((1.0 + SA_CW3_6) / (g2 * g2 * g2 + SA_CW3_6), 1.0 / 6.0);
}

// ν_t = ν̃ f_v1(ν̃/ν), 0 where ν̃ is not above 0 or a number is not usable.
fn sa_nu_t(v: f32, nu: f32) -> f32 {
    if !(v > 0.0 && nu > 0.0) { return 0.0; }
    let x = v * sa_fv1(v / nu);
    if x > 0.0 && x < 1e30 { return x; }
    return 0.0;
}

fn sa_diffusivity(v: f32, nu: f32) -> f32 {
    if v >= 0.0 { return nu + v; }
    return nu + v * sa_fn(v / nu);
}

// S̃ with Allmaras et al.'s limiter (Ω, d > 0; only for ν̃ ≥ 0, so Ω = 0 never meets S̄ < 0).
fn sa_s_tilde(omega: f32, v: f32, nu: f32, d: f32) -> f32 {
    let s_bar = v * sa_fv2(v / nu) / (SA_KAPPA * SA_KAPPA * d * d);
    if s_bar >= -SA_CV2 * omega { return omega + s_bar; }
    return omega + omega * (SA_CV2 * SA_CV2 * omega + SA_CV3 * s_bar) / ((SA_CV3 - 2.0 * SA_CV2) * omega - s_bar);
}

// P and D per unit ν̃, (p, k) with P = p ν̃ and D = k ν̃, never dividing by ν̃ (sa::coefficients);
// z = 0 where an input is not usable.
fn sa_coefficients(v: f32, nu: f32, omega: f32, d: f32) -> vec3<f32> {
    if !(nu > 0.0 && d > 0.0 && omega >= 0.0 && abs(v) < 1e30 && omega < 1e30 && d < 1e30) { return vec3<f32>(0.0); }
    var p = 0.0;
    var k = 0.0;
    if v >= 0.0 {
        let ft2 = sa_ft2(v / nu);
        let st = sa_s_tilde(omega, v, nu, d);
        let den = st * SA_KAPPA * SA_KAPPA * d * d;
        var r = SA_RMAX;
        if den > 0.0 { r = min(v / den, SA_RMAX); }
        p = SA_CB1 * (1.0 - ft2) * st;
        k = (sa_cw1() * sa_fw(r) - SA_CB1 / (SA_KAPPA * SA_KAPPA) * ft2) * v / (d * d);
    } else {
        p = SA_CB1 * (1.0 - SA_CT3) * omega;
        k = -sa_cw1() * v / (d * d);
    }
    if abs(p) < 1e30 && abs(k) < 1e30 { return vec3<f32>(p, k, 1.0); }
    return vec3<f32>(0.0);
}

// Each fluid cell's vorticity |curl u| (sa::vorticity) from the finite-difference gradient, beside
// its wall distance; 0 outside the fluid.
@compute @workgroup_size(WG)
fn sa_prepare(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if !SA || cell >= params.n { return; }
    var w = 0.0;
    if is_fluid(cell) {
        let g = fd_gradient(cell);
        let wx = g.y.z - g.z.y;
        let wy = g.z.x - g.x.z;
        let wz = g.x.y - g.y.x;
        w = sqrt(wx * wx + wy * wy + wz * wz);
        if !(w < 1e30) { w = 0.0; }
    }
    sa_cell[cell] = vec2<f32>(w, sa_cell[cell].y);
}

// Open or close a gated pass: the cells' workgroup counts, or none.
fn sa_set_gate(first: u32, open: bool) {
    sa_gate[first] = select(0u, sa_gate[6], open);
    sa_gate[first + 1u] = select(0u, sa_gate[7], open);
    sa_gate[first + 2u] = select(0u, 1u, open);
}

// The start of a lattice step of ν̃ (SaField::substeps): all of it left, no sub-step taken, the
// first rate pass open unless the sub-stepping has stopped.
@compute @workgroup_size(1)
fn sa_begin() {
    if !SA { return; }
    atomicStore(&stats[SA_REMAINING], bitcast<u32>(1.0));
    atomicStore(&stats[SA_COUNT], 0u);
    atomicStore(&stats[SA_SUB_MOST], 0u);
    sa_set_gate(SA_GATE_RATE, atomicLoad(&stats[SA_STOPPED]) == 0u);
    sa_set_gate(SA_GATE_UPDATE, false);
}

// One sub-step's dt from its largest coefficient sum, between `sa_rate` and `sa_update`
// (SaField::substeps): parts = ceil(most · remaining), dt = remaining / parts, so dt · most ≤ 1
// (the monotone bound); with a fixed count n, most ≤ n and parts = n − taken. In f32 the product
// is rounded before the ceil and the quotient after it, so dt · most is verified, and one more
// part taken where it is not below 1: then it is at most parts / (parts + 1) times (1 + 2⁻²⁴)³,
// below 1 for every count to SA_MAX_SUBSTEPS. A lattice step that is complete, or a stop, closes
// both gated passes; a stop stays for the chunk and the host reports it.
@compute @workgroup_size(1)
fn sa_plan() {
    if !SA { return; }
    let remaining = bitcast<f32>(atomicLoad(&stats[SA_REMAINING]));
    if atomicLoad(&stats[SA_STOPPED]) != 0u || !(remaining > 0.0) {
        sa_set_gate(SA_GATE_RATE, false);
        sa_set_gate(SA_GATE_UPDATE, false);
        return;
    }
    let bits = atomicLoad(&stats[SA_SUB_MOST]);
    atomicStore(&stats[SA_SUB_MOST], 0u);
    atomicMax(&stats[SA_MOST], bits);
    let most = bitcast<f32>(bits);
    let count = atomicLoad(&stats[SA_COUNT]);
    let fixed = params.sa.z & 0xffffu;
    let budget = params.sa.z >> 16u;
    var stop = 0u;
    var parts = 1.0;
    // On the bit pattern: +inf is 0x7f800000, a NaN is above it (`sa_rate`), and a sum is never
    // below 0 (−0 is 0x80000000).
    if bits >= 0x7f800000u && bits != 0x80000000u {
        stop = SA_STOP_COEFFICIENTS;
    } else if most > f32(SA_MAX_SUBSTEPS) {
        stop = SA_STOP_SUBSTEPS;
    } else if fixed != 0u {
        if most <= f32(fixed) { parts = f32(fixed - min(count, fixed)); } else { stop = SA_STOP_FIXED; }
    } else {
        parts = max(ceil(most * remaining), 1.0);
    }
    var dt = remaining;
    if parts > 1.0 { dt = remaining / parts; }
    if stop == 0u && fixed == 0u && !(dt * most < 1.0) {
        parts = parts + 1.0;
        dt = remaining / parts;
    }
    // The CPU refuses when time is left after SA_MAX_SUBSTEPS sub-steps: this would be the last.
    if stop == 0u && parts > 1.0 && count + 1u >= SA_MAX_SUBSTEPS { stop = SA_STOP_SUBSTEPS; }
    if stop == 0u && parts > 1.0 && budget != 0u && count + 1u >= budget { stop = SA_STOP_BUDGET; }
    if stop != 0u {
        atomicStore(&stats[SA_STOPPED], stop);
        sa_set_gate(SA_GATE_RATE, false);
        sa_set_gate(SA_GATE_UPDATE, false);
        return;
    }
    var left = 0.0;
    if parts > 1.0 { left = remaining - dt; }
    atomicStore(&stats[SA_DT], bitcast<u32>(dt));
    atomicMax(&stats[SA_BOUND], bitcast<u32>(dt * most));
    atomicStore(&stats[SA_REMAINING], bitcast<u32>(left));
    atomicStore(&stats[SA_COUNT], count + 1u);
    atomicMax(&stats[SA_COUNT_MOST], count + 1u);
    sa_set_gate(SA_GATE_UPDATE, true);
    sa_set_gate(SA_GATE_RATE, left > 0.0);
}

// What lies across the face of the cell at `p` one step `d` along an axis (`face` its index,
// 2 axis + up): (SA_CELL, the cell), (SA_WALL, 0) for a solid cell, (SA_NODE, 0) for a boundary node
// of the on-node wall, or the box face's kind.
fn sa_side(p: vec3<i32>, d: vec3<i32>, face: u32) -> vec2<u32> {
    let size = vec3<i32>(i32(params.nx), i32(params.ny), i32(params.nz));
    let periodic = params.periodic.xyz != vec3<u32>(0u);
    let w = p + d;
    if any(((w < vec3<i32>(0)) | (w >= size)) & !periodic) { return vec2<u32>((params.sa.x >> (2u * face)) & 3u, 0u); }
    let cell = wrapped(w);
    if !is_fluid(cell) {
        if ON_NODE && fluid[cell] == NODE { return vec2<u32>(SA_NODE, 0u); }
        return vec2<u32>(SA_WALL, 0u);
    }
    return vec2<u32>(SA_CELL, cell);
}

// One face of SaField::rate: the face value's contribution to the rate and the coefficient sum
// (x, y, with z = 1 when the face has a value) and the slope per half spacing (w).
fn sa_face(side: vec2<u32>, v: f32, uc: f32, axis: u32, sign: f32, nu: f32, eta_c: f32) -> vec4<f32> {
    var face = 0.0;
    var un = 0.0;
    var d = 0.0;
    var slope = 0.0;
    var has = true;
    switch side.x {
        case 0u: {
            let vn = nu_tilde[side.y];
            un = 0.5 * (uc + velocity[velocity_base() + axis * params.n + side.y]) * sign;
            d = 0.5 * (eta_c + sa_diffusivity(vn, nu)) / SA_SIGMA;
            slope = vn - v;
            face = vn;
        }
        case 1u: {
            slope = -2.0 * v;
            d = 2.0 * nu / SA_SIGMA;
        }
        case 2u: {
            let inflow = bitcast<f32>(params.sa.y);
            slope = 2.0 * (inflow - v);
            face = inflow;
            un = uc * sign;
            d = 2.0 * sa_diffusivity(inflow, nu) / SA_SIGMA;
        }
        case 4u: {
            // SA_NODE: the on-node wall, ν̃ = 0 on the node one cell away, no flow through it.
            slope = -v;
            d = 0.5 * (eta_c + nu) / SA_SIGMA;
        }
        default: {
            un = uc * sign;
            has = false;
        }
    }
    if !has { return vec4<f32>(0.0, 0.0, 0.0, 0.0); }
    let upwind = max(-un, 0.0);
    return vec4<f32>((upwind + d) * (face - v), upwind + d, 1.0, slope);
}

// The c_b2 term's squared gradient along one axis from its two faces' slopes.
fn sa_grad2(m: vec4<f32>, p: vec4<f32>) -> f32 {
    if m.z > 0.0 && p.z > 0.0 { return 0.5 * (m.w * m.w + p.w * p.w); }
    if m.z > 0.0 { return m.w * m.w; }
    if p.z > 0.0 { return p.w * p.w; }
    return 0.0;
}

// Each fluid cell's explicit transport rate and coefficient sum from the old ν̃ (SaField::rate),
// the six faces unrolled (no loop over directions: see `fd_neighbour`); the sub-step's largest sum to
// stats[SA_SUB_MOST] (one atomic per workgroup).
@compute @workgroup_size(WG)
fn sa_rate(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    speed[lid] = 0.0;
    if SA && cell < params.n {
        var out = vec2<f32>(0.0);
        if is_fluid(cell) {
            let nu = params.smag.w;
            let v = nu_tilde[cell];
            let uc = velocity_of(cell);
            let eta_c = sa_diffusivity(v, nu);
            let p = coords(cell);
            let xm = sa_face(sa_side(p, vec3<i32>(-1, 0, 0), 0u), v, uc.x, 0u, -1.0, nu, eta_c);
            let xp = sa_face(sa_side(p, vec3<i32>(1, 0, 0), 1u), v, uc.x, 0u, 1.0, nu, eta_c);
            let ym = sa_face(sa_side(p, vec3<i32>(0, -1, 0), 2u), v, uc.y, 1u, -1.0, nu, eta_c);
            let yp = sa_face(sa_side(p, vec3<i32>(0, 1, 0), 3u), v, uc.y, 1u, 1.0, nu, eta_c);
            let zm = sa_face(sa_side(p, vec3<i32>(0, 0, -1), 4u), v, uc.z, 2u, -1.0, nu, eta_c);
            let zp = sa_face(sa_side(p, vec3<i32>(0, 0, 1), 5u), v, uc.z, 2u, 1.0, nu, eta_c);
            var rate = xm.x + xp.x + ym.x + yp.x + zm.x + zp.x;
            let coef = xm.y + xp.y + ym.y + yp.y + zm.y + zp.y;
            rate = rate + SA_CB2 / SA_SIGMA * (sa_grad2(xm, xp) + sa_grad2(ym, yp) + sa_grad2(zm, zp));
            out = vec2<f32>(rate, coef);
            // A coefficient that is not a number shows as the largest bits (NaN above +inf).
            speed[lid] = select(bitcast<f32>(0x7fc00000u), coef, coef == coef);
        }
        sa_rates[cell] = out;
    }
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k {
            let a = speed[lid];
            let b = speed[lid + k];
            speed[lid] = select(max(a, b), a, a != a);
            if b != b { speed[lid] = b; }
        }
        workgroupBarrier();
    }
    if lid == 0u && SA { atomicMax(&stats[SA_SUB_MOST], bitcast<u32>(speed[0])); }
}

// ν̃ after one sub-step dt (stats[SA_DT], from `sa_plan`): explicit transport, then the model's sources
// point-implicitly in their division-free forms (SaField::update); a value that is not finite to
// stats[5].
@compute @workgroup_size(WG)
fn sa_update(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if !SA || cell >= params.n || !is_fluid(cell) { return; }
    let dt = bitcast<f32>(atomicLoad(&stats[SA_DT]));
    var v = nu_tilde[cell] + dt * sa_rates[cell].x;
    let c = sa_cell[cell];
    let s = sa_coefficients(v, params.smag.w, c.x, c.y);
    if params.sa.w != 0u && s.z > 0.0 {
        if v > 0.0 {
            v = (v + dt * v * (max(s.x, 0.0) + max(-s.y, 0.0))) / (1.0 + dt * (max(s.y, 0.0) + max(-s.x, 0.0)));
        } else if v < 0.0 {
            v = v / (1.0 + dt * max(s.y - s.x, 0.0));
        }
    }
    if !(abs(v) < 1e30) { atomicStore(&stats[5], 1u); }
    nu_tilde[cell] = v;
    moments[cell] = vec4<f32>(moments[cell].xyz, sa_nu_t(v, params.smag.w));
}

// The model's own wall law (fieldcraft_lbm::flow::Flow::advance_sa; Spalart & Allmaras 1994, §3),
// after ν̃'s sub-steps and before the collision: ν̃ = κ u_τ d at the interior node of boundary node
// k, with this step's u_τ (`bounce_sample`, row 2's w) and the interior node's wall distance d;
// its ν_t into `moments`' w, where `sa_update` leaves every cell's for the collision. Not with the
// sources off (the transport alone). A value that is not finite to stats[5]. Where two nodes share
// an interior node (a box 3 cells across its walls) the max face's node sets it, as the CPU's
// list in cell order does, and the min face's leaves it: one write per cell.
@compute @workgroup_size(WG)
fn sa_impose(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let k = cell_of(lid, wg);
    if !SA_LAW || k >= params.wall.x || params.sa.w == 0u { return; }
    let n = vec3<i32>(round(walls[4u * k].xyz));
    let cell = bitcast<u32>(walls[4u * k + 1u].w);
    if n.x + n.y + n.z > 0 {
        // The cell beyond the interior node, inside the box (it is at least 3 cells across).
        let p = coords(cell) + n;
        if fluid[u32((p.z * i32(params.ny) + p.y) * i32(params.nx) + p.x)] == NODE { return; }
    }
    let v = SA_KAPPA * walls[4u * k + 2u].w * sa_cell[cell].y;
    if !(abs(v) < 1e30) { atomicStore(&stats[5], 1u); }
    nu_tilde[cell] = v;
    moments[cell] = vec4<f32>(moments[cell].xyz, sa_nu_t(v, params.smag.w));
}

// The rate of an explicit eddy viscosity, τ̄ = 3 (ν + ν_t) + ½.
fn explicit_omega(nu_t: f32) -> f32 {
    return 1.0 / (1.0 / params.omega_plus + 3.0 * nu_t);
}

// The dynamic σ (fieldcraft_lbm::hrr::dynamic_sigma), 1 / (1 + 6 L² ν_t / ν) in [0, 1] with the
// von Kármán length capped at the box's shortest extent in cells (`params.les.z`),
// L² = min(|∇u|² / |∇²u|², L_max²): |∇²u| = 0 gives L = L_max without a division, no gradient
// L = 0; 1 where ν_t is not above 0 or a number is not usable.
fn dynamic_sigma(g: Gradient, nu_t: f32) -> f32 {
    let nu = params.smag.w;
    if !(nu_t > 0.0 && nu > 0.0) { return 1.0; }
    let grad2 = gradient_norm2(g);
    let lap2 = dot(g.lap, g.lap);
    let l_max2 = params.les.z * params.les.z;
    var l2 = 0.0;
    if grad2 > 0.0 {
        if grad2 < lap2 * l_max2 { l2 = grad2 / lap2; } else { l2 = l_max2; }
    }
    let s = 1.0 / (1.0 + 6.0 * l2 * nu_t / nu);
    if s == s && abs(s) < 1e30 { return clamp(s, 0.0, 1.0); }
    return 1.0;
}

fn collide_cell(cell: u32, lid: u32) {
    let n = params.n;
    // Only the odd AA orientation addresses neighbours.
    var xyz = vec3<i32>(0);
    if AA_MODE && params.phase.x == 1u { xyz = coords(cell); }
    var fq: array<f32, 19>;
    var drho = 0.0;
    var j = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        let v = population(q, cell, xyz);
        fq[q] = v;
        drho = drho + v;
        j = j + vec3<f32>(c_of(q)) * v;
    }
    if WALL_MODEL && (fluid[cell] >> 1u) > 0u {
        // The momentum the reconstruction takes from the cell, which its wall receives.
        let row = 4u * ((fluid[cell] >> 1u) - 1u) + 3u;
        var removed = vec3<f32>(0.0);
        if wall_rebuild(cell, &fq, acc_of(cell)) {
            let before = j;
            drho = 0.0;
            j = vec3<f32>(0.0);
            for (var q = 0u; q < Q; q = q + 1u) {
                drho = drho + fq[q];
                j = j + vec3<f32>(c_of(q)) * fq[q];
            }
            removed = before - j;
        }
        walls[row] = vec4<f32>(removed, walls[row].w);
    }
    let rho = 1.0 + drho;
    if !(rho > 0.0) || rho != rho || abs(rho) > 1e30 {
        atomicStore(&stats[1], 1u);
        return;
    }
    let a = acc_of(cell);
    var force = rho * a;
    var u = (j + 0.5 * force) / rho;
    if ZONES {
        let motion = zone_motion(cell, rho, j);
        force = motion.force;
        u = motion.u;
    }
    let uu = dot(u, u);
    speed[lid] = uu;
    if has_heat() { moments[cell] = vec4<f32>(u, rho); }
    // The lagged gradient velocity: this cell's velocity for the next step's gradients, in the half this step does
    // not read (`gradient_velocity` computes the same u).
    if params.periodic.w != 0u {
        let b = select(3u * n, 0u, velocity_base() != 0u);
        velocity[b + cell] = u.x;
        velocity[b + n + cell] = u.y;
        velocity[b + 2u * n + cell] = u.z;
    }
    let uf = dot(u, force);
    let forced = forced();
    // The finite-difference gradient of the neighbours' velocities (zero without the models).
    var g = Gradient(vec3<f32>(0.0), vec3<f32>(0.0), vec3<f32>(0.0), vec3<f32>(0.0));
    if collision_gradient() { g = fd_gradient(cell); }
    if REGULARIZED {
        collide_regularized(cell, lid, xyz, &fq, drho, rho, u, force, forced, g);
        return;
    }
    if MRT {
        collide_mrt(cell, lid, xyz, &fq, drho, rho, u, force, forced, g);
        return;
    }
    if turbulent() {
        // The cell's own rate: the wall model's, Smagorinsky's of its flux, or Vreman's explicit
        // one; with none (Vreman's ν_t = 0) the fluid's own rates below, exactly.
        var wp = own_omega(cell);
        if !(wp > 0.0) {
            if SMAGORINSKY {
                wp = smagorinsky_omega(flux(&fq, drho, rho, u, force, forced), rho, params.omega_plus, smagorinsky_c2(cell));
            } else {
                let nu_t = eddy_nu(cell, g);
                if nu_t > 0.0 { wp = explicit_omega(nu_t); }
            }
        }
        if wp > 0.0 {
            collide_trt_rate(cell, lid, xyz, &fq, drho, rho, u, force, forced, wp);
            return;
        }
        record_eddy(cell, lid, params.omega_plus, u);
    }
    let wp = params.omega_plus;
    let wm = params.omega_minus;
    let sp = params.s_plus;
    let sm = params.s_minus;
    // In exact arithmetic collision conserves mass, including Guo's force (its zeroth moment is
    // zero). Close the rest population with the actual rounded outputs: closing just the
    // equilibria fixed #776, but relaxation still rounded the mass away on NVIDIA (#906).
    // The rest direction carries neither momentum nor momentum flux.
    var others = 0.0;
    for (var q = 1u; q < Q; q = q + 2u) {
        let o = q + 1u;
        let cv = vec3<f32>(c_of(q));
        let cu = dot(cv, u);
        let w = w_of(q);
        let eq_plus = w * (drho + rho * (4.5 * cu * cu - 1.5 * uu));
        let eq_minus = w * rho * 3.0 * cu;
        let plus = 0.5 * (fq[q] + fq[o]);
        let minus = 0.5 * (fq[q] - fq[o]);
        let relax_plus = wp * (plus - eq_plus);
        let relax_minus = wm * (minus - eq_minus);
        var s_plus = 0.0;
        var s_minus = 0.0;
        if forced {
            let cf = dot(cv, force);
            s_plus = sp * w * (9.0 * cu * cf - 3.0 * uf);
            s_minus = sm * w * 3.0 * cf;
        }
        let out_q = fq[q] - relax_plus - relax_minus + s_plus + s_minus;
        let out_o = fq[o] - relax_plus + relax_minus + s_plus - s_minus;
        others = others + (out_q + out_o);
        f[post_index(q, cell, xyz)] = out_q;
        f[post_index(o, cell, xyz)] = out_o;
    }
    f[post_index(0u, cell, xyz)] = drho - others;
}

// The two-relaxation-time collision with the cell's own rate `wp` (a subgrid model's or the wall
// model's): τ⁺ from it, τ⁻ following it so that Λ stays the fluid's.
fn collide_trt_rate(cell: u32, lid: u32, xyz: vec3<i32>, fq: ptr<function, array<f32, 19>>, drho: f32, rho: f32, u: vec3<f32>, force: vec3<f32>, forced: bool, wp: f32) {
    record_eddy(cell, lid, wp, u);
    let wm = 1.0 / (0.5 + params.smag.z / (1.0 / wp - 0.5));
    let sp = 1.0 - 0.5 * wp;
    let sm = 1.0 - 0.5 * wm;
    let uu = dot(u, u);
    let uf = dot(u, force);
    // Close the mass with the actual rounded post-collision pairs, not just their equilibria.
    var others = 0.0;
    for (var q = 1u; q < Q; q = q + 2u) {
        let o = q + 1u;
        let cv = vec3<f32>(c_of(q));
        let cu = dot(cv, u);
        let w = w_of(q);
        let eq_plus = w * (drho + rho * (4.5 * cu * cu - 1.5 * uu));
        let eq_minus = w * rho * 3.0 * cu;
        let plus = 0.5 * ((*fq)[q] + (*fq)[o]);
        let minus = 0.5 * ((*fq)[q] - (*fq)[o]);
        let relax_plus = wp * (plus - eq_plus);
        let relax_minus = wm * (minus - eq_minus);
        var s_plus = 0.0;
        var s_minus = 0.0;
        if forced {
            let cf = dot(cv, force);
            s_plus = sp * w * (9.0 * cu * cf - 3.0 * uf);
            s_minus = sm * w * 3.0 * cf;
        }
        let out_q = (*fq)[q] - relax_plus - relax_minus + s_plus + s_minus;
        let out_o = (*fq)[o] - relax_plus + relax_minus + s_plus - s_minus;
        others = others + (out_q + out_o);
        f[post_index(q, cell, xyz)] = out_q;
        f[post_index(o, cell, xyz)] = out_o;
    }
    f[post_index(0u, cell, xyz)] = drho - others;
}

// Moment k's polynomial at direction q (fieldcraft_lbm::mrt: d'Humières et al. 2002's D3Q19
// basis).
fn mrt_row(k: u32, q: u32) -> f32 {
    let c = c_of(q);
    let x = c.x;
    let y = c.y;
    let z = c.z;
    let c2 = x * x + y * y + z * z;
    var v = 0;
    switch k {
        case 0u: { v = 1; }
        case 1u: { v = 19 * c2 - 30; }
        case 2u: { v = (21 * c2 * c2 - 53 * c2 + 24) / 2; }
        case 3u: { v = x; }
        case 4u: { v = (5 * c2 - 9) * x; }
        case 5u: { v = y; }
        case 6u: { v = (5 * c2 - 9) * y; }
        case 7u: { v = z; }
        case 8u: { v = (5 * c2 - 9) * z; }
        case 9u: { v = 3 * x * x - c2; }
        case 10u: { v = (3 * c2 - 5) * (3 * x * x - c2); }
        case 11u: { v = y * y - z * z; }
        case 12u: { v = (3 * c2 - 5) * (y * y - z * z); }
        case 13u: { v = x * y; }
        case 14u: { v = y * z; }
        case 15u: { v = x * z; }
        case 16u: { v = (y * y - z * z) * x; }
        case 17u: { v = (z * z - x * x) * y; }
        default: { v = (x * x - y * y) * z; }
    }
    return f32(v);
}

// The D3Q19 multiple-relaxation-time collision with Guo forcing (fieldcraft_lbm::mrt), in the
// populations' deviations from the weights: the moments of the deviations relax towards the
// equilibrium moments less those of the weights (ρ = 1 at rest: 1, −11 and 3 in the first three),
// the stresses at the cell's own rate (Smagorinsky's model or the wall model) or the fluid's.
fn collide_mrt(cell: u32, lid: u32, xyz: vec3<i32>, fq: ptr<function, array<f32, 19>>, drho: f32, rho: f32, u: vec3<f32>, force: vec3<f32>, forced: bool, g: Gradient) {
    var omega = params.omega_plus;
    if turbulent() {
        let wall = own_omega(cell);
        if wall > 0.0 {
            omega = wall;
        } else if SMAGORINSKY {
            omega = smagorinsky_omega(flux(fq, drho, rho, u, force, forced), rho, omega, smagorinsky_c2(cell));
        } else {
            let nu_t = eddy_nu(cell, g);
            if nu_t > 0.0 { omega = explicit_omega(nu_t); }
        }
        record_eddy(cell, lid, omega, u);
    }
    let uu = dot(u, u);
    let pxx = rho * (2.0 * u.x * u.x - u.y * u.y - u.z * u.z);
    let pww = rho * (u.y * u.y - u.z * u.z);
    var eq: array<f32, 19>;
    eq[0] = drho;
    eq[1] = -11.0 * drho + 19.0 * rho * uu;
    eq[2] = 3.0 * drho - 5.5 * rho * uu;
    eq[3] = rho * u.x;
    eq[4] = -2.0 / 3.0 * rho * u.x;
    eq[5] = rho * u.y;
    eq[6] = -2.0 / 3.0 * rho * u.y;
    eq[7] = rho * u.z;
    eq[8] = -2.0 / 3.0 * rho * u.z;
    eq[9] = pxx;
    eq[10] = -0.5 * pxx;
    eq[11] = pww;
    eq[12] = -0.5 * pww;
    eq[13] = rho * u.x * u.y;
    eq[14] = rho * u.y * u.z;
    eq[15] = rho * u.x * u.z;
    eq[16] = 0.0;
    eq[17] = 0.0;
    eq[18] = 0.0;
    var source: array<f32, 19>;
    for (var q = 0u; q < Q; q = q + 1u) {
        source[q] = 0.0;
        if forced {
            let c = vec3<f32>(c_of(q));
            source[q] = w_of(q) * dot(3.0 * (c - u) + 9.0 * dot(c, u) * c, force);
        }
    }
    var change: array<f32, 19>;
    for (var k = 0u; k < Q; k = k + 1u) {
        var m = 0.0;
        var mf = 0.0;
        var norm = 0.0;
        for (var q = 0u; q < Q; q = q + 1u) {
            let r = mrt_row(k, q);
            m = m + r * (*fq)[q];
            mf = mf + r * source[q];
            norm = norm + r * r;
        }
        var s = 0.0;
        switch k {
            case 1u: { s = 1.19; }
            case 2u, 10u, 12u: { s = 1.4; }
            case 4u, 6u, 8u: { s = 1.2; }
            case 9u, 11u, 13u, 14u, 15u: { s = omega; }
            case 16u, 17u, 18u: { s = 1.98; }
            default: { s = 0.0; }
        }
        change[k] = (-s * (m - eq[k]) + (1.0 - 0.5 * s) * mf) / norm;
    }
    for (var q = 0u; q < Q; q = q + 1u) {
        var d = 0.0;
        for (var k = 0u; k < Q; k = k + 1u) {
            d = d + mrt_row(k, q) * change[k];
        }
        f[post_index(q, cell, xyz)] = (*fq)[q] + d;
    }
}

// The recursive regularised collision with Guo forcing (fieldcraft_lbm::regularized, whose notes
// derive it): every population rebuilt from ρ, u, the non-equilibrium flux
// P = Π − ρ (c_s² I + u u) + ½ (u F + F u) and the third-order moments D3Q19 holds (equilibrium
// ρ u_a u_b u_c, non-equilibrium u_a P_bc + u_b P_ac + u_c P_ab, as the orthogonal sums and
// differences of each pair), then f* = f^eq + (1 − ω) f^(1)[P] + ½ F_q. In deviations from the
// weights, Π − ρ c_s² I = Σ c c h − δρ c_s² I.
//
// With HRR, the hybrid collision (fieldcraft_lbm::hrr): the flux the populations are rebuilt from
// is the blend σ P + (1 − σ)(−2 ρ c_s² S / ω) with S the finite-difference strain rate of `g` and
// ω the rate the cell relaxes with, skipped exactly where σ = 1. With DYNAMIC, σ per cell from
// the subgrid model's ν_t (Smagorinsky's from its implicit rate, or Vreman's), which then stays
// out of the rate; a wall cell under the wall model keeps σ = 1 and its own rate.
fn collide_regularized(cell: u32, lid: u32, xyz: vec3<i32>, fq: ptr<function, array<f32, 19>>, drho: f32, rho: f32, u: vec3<f32>, force: vec3<f32>, forced: bool, g: Gradient) {
    var p = flux(fq, drho, rho, u, force, forced);
    var omega = params.omega_plus;
    var sigma = 1.0;
    if HRR && !DYNAMIC { sigma = params.les.x; }
    if turbulent() {
        let wall = own_omega(cell);
        if wall > 0.0 {
            omega = wall;
            record_eddy(cell, lid, omega, u);
        } else if DYNAMIC {
            var nu_t = 0.0;
            if SMAGORINSKY {
                nu_t = smagorinsky_nu(p, rho, omega, smagorinsky_c2(cell), flux_floor(drho, rho, u));
            } else {
                nu_t = eddy_nu(cell, g);
            }
            record_eddy_nu(cell, lid, nu_t, u);
            sigma = dynamic_sigma(g, nu_t);
        } else {
            if SMAGORINSKY {
                omega = smagorinsky_omega(p, rho, omega, smagorinsky_c2(cell));
            } else {
                let nu_t = eddy_nu(cell, g);
                if nu_t > 0.0 { omega = explicit_omega(nu_t); }
            }
            record_eddy(cell, lid, omega, u);
        }
    }
    if HRR && sigma != 1.0 {
        let s = strain(g);
        let fd = -2.0 * (1.0 / 3.0) * rho / omega;
        p = Flux(sigma * p.d + (1.0 - sigma) * fd * s.d, sigma * p.o + (1.0 - sigma) * fd * s.o);
    }
    let pd = p.d;
    let po = p.o;
    let trace = pd.x + pd.y + pd.z;
    let relax = 1.0 - omega;
    // Third-order coefficients (equilibrium plus (1 − ω) times the recursive part).
    let xyy = rho * u.x * u.y * u.y + relax * (2.0 * u.y * po.x + u.x * pd.y);
    let xzz = rho * u.x * u.z * u.z + relax * (2.0 * u.z * po.y + u.x * pd.z);
    let xxy = rho * u.x * u.x * u.y + relax * (2.0 * u.x * po.x + u.y * pd.x);
    let yzz = rho * u.y * u.z * u.z + relax * (2.0 * u.z * po.z + u.y * pd.z);
    let xxz = rho * u.x * u.x * u.z + relax * (2.0 * u.x * po.y + u.z * pd.x);
    let yyz = rho * u.y * u.y * u.z + relax * (2.0 * u.y * po.z + u.z * pd.y);
    let sums = 13.5 * vec3<f32>(xyy + xzz, xxy + yzz, xxz + yyz);
    let diffs = 4.5 * vec3<f32>(xyy - xzz, xxy - yzz, xxz - yyz);
    let uu = dot(u, u);
    let uf = dot(u, force);
    let third = 1.0 / 3.0;
    // The rest population, then each pair of opposite directions: the even terms are shared, the
    // odd ones (orders 1 and 3, the force's first) change sign.
    var rest = w_of(0u) * (drho - 1.5 * rho * uu - relax * 1.5 * trace);
    if forced { rest = rest - 1.5 * w_of(0u) * uf; }
    var out: array<f32, 19>;
    out[0] = rest;
    for (var q = 1u; q < Q; q = q + 2u) {
        let c = vec3<f32>(c_of(q));
        let w = w_of(q);
        let cu = dot(c, u);
        // H_abb = c_a c_b² − c_a/3, paired as in fieldcraft_lbm::regularized.
        let hxyy = c.x * c.y * c.y - c.x * third;
        let hxzz = c.x * c.z * c.z - c.x * third;
        let hxxy = c.x * c.x * c.y - c.y * third;
        let hyzz = c.y * c.z * c.z - c.y * third;
        let hxxz = c.x * c.x * c.z - c.z * third;
        let hyyz = c.y * c.y * c.z - c.z * third;
        let h3 = dot(vec3<f32>(hxyy + hxzz, hxxy + hyzz, hxxz + hyyz), sums) + dot(vec3<f32>(hxyy - hxzz, hxxy - hyzz, hxxz - hyyz), diffs);
        let cpc = dot(c * c, pd) + 2.0 * dot(vec3<f32>(c.x * c.y, c.x * c.z, c.y * c.z), po);
        let second = 4.5 * (cpc - trace * third);
        var even = w * (drho + rho * (4.5 * cu * cu - 1.5 * uu) + relax * second);
        var odd = w * (rho * 3.0 * cu + h3);
        if forced {
            let cf = dot(c, force);
            even = even + 0.5 * w * (9.0 * cu * cf - 3.0 * uf);
            odd = odd + 1.5 * w * cf;
        }
        out[q] = even + odd;
        out[q + 1u] = even - odd;
    }
    // The trace relaxation: with h_q = c² − 1 and a = Σ out_q h_q − ρ u² − u·F (the deviations from the weights have Σ w h = 0; Guo's forcing
    // keeps u·F of the trace at this rate), out_q −= 1.5 a w_q h_q; density and momentum are untouched.
    if TRACE_BULK {
        var a = -rho * uu;
        if forced { a = a - uf; }
        for (var q = 0u; q < Q; q = q + 1u) {
            let cq = vec3<f32>(c_of(q));
            a = a + out[q] * (dot(cq, cq) - 1.0);
        }
        for (var q = 0u; q < Q; q = q + 1u) {
            let cq = vec3<f32>(c_of(q));
            out[q] = out[q] - 1.5 * a * w_of(q) * (dot(cq, cq) - 1.0);
        }
    }
    // The f32 rebuild keeps mass and momentum only to rounding, which beside walls has one sign every step;
    // project back onto the exact budget, summing the defects as per-direction differences so small meets small.
    var dm = 0.0;
    var dj = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        let d = (*fq)[q] - out[q];
        dm = dm + d;
        dj = dj + vec3<f32>(c_of(q)) * d;
    }
    if forced { dj = dj + force; }
    for (var q = 0u; q < Q; q = q + 1u) {
        f[post_index(q, cell, xyz)] = out[q] + w_of(q) * (dm + 3.0 * dot(vec3<f32>(c_of(q)), dj));
    }
}

// Pull streaming of f into g, first pass: every population from the neighbour at −c_q
// (wrapped; a wall or an open face overrides it in the second pass).
@compute @workgroup_size(WG)
fn stream(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if cell >= params.n { return; }
    // Fluid cells and the on-node bounce's boundary nodes.
    if fluid[cell] == 0u { return; }
    let n = params.n;
    let nx = i32(params.nx);
    let ny = i32(params.ny);
    let nz = i32(params.nz);
    let i = i32(cell % params.nx);
    let jj = i32((cell / params.nx) % params.ny);
    let k = i32(cell / (params.nx * params.ny));
    for (var q = 0u; q < Q; q = q + 1u) {
        let c = c_of(q);
        let si = (i - c.x + nx) % nx;
        let sj = (jj - c.y + ny) % ny;
        let sk = (k - c.z + nz) % nz;
        let src = u32((sk * ny + sj) * nx + si);
        g[q * n + cell] = f[q * n + src];
    }
}

// Second pass, one thread per link: the populations with a rule (a periodic image, a wall, a
// slip face, an open face). Every (cell, direction) has at most one link, so no two threads
// write the same population.
@compute @workgroup_size(WG)
fn stream_links(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    gather_link(cell_of(lid, wg), false);
}

// The same on the step whose wall forces are read back (a chunk's last): the AA layout
// overwrites the post-collision sources in the scatter, so the momentum exchange is taken here.
@compute @workgroup_size(WG)
fn stream_links_exchange(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    gather_link(cell_of(lid, wg), true);
}

fn gather_link(l: u32, exchange: bool) {
    if l >= params.links { return; }
    let n = params.n;
    let lu = link_u[l];
    let q = lu.x & 0xffu;
    let kind = (lu.x >> 8u) & 0xffu;
    let q2 = (lu.x >> 16u) & 0xffu;
    let cell = lu.w;
    var v = 0.0;
    if kind == KIND_PULL {
        v = post(q, lu.y);
    } else if kind == KIND_BOUNCE {
        if is_interpolated(lu) {
            v = interpolated_back(l, lu, q, cell);
        } else {
            v = post(opp(q), cell) + link_f[l];
        }
    } else if kind == KIND_REFLECT {
        // The mirrored direction has the same weight, so h reflects like f.
        v = post(q2, lu.y);
        if WALL_BOUNCE { v = v - bounce_shift(q, cell); }
    } else {
        v = post(opp(q), cell);
    }
    if AA_MODE {
        g[l] = v;
        if exchange { contrib[l] = vec4<f32>(momentum_exchange(l, lu, q, kind, q2), 0.0); }
    } else {
        g[q * n + cell] = v;
    }
}

// The gather above must complete before any AA boundary population is overwritten.
@compute @workgroup_size(WG)
fn scatter_links(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let l = cell_of(lid, wg);
    if l >= params.links { return; }
    let lu = link_u[l];
    store_streamed(lu.x & 0xffu, lu.w, aa_coords(lu.w), g[l]);
}

// Every streamed population of an open cell set to the equilibrium of `rho` and `bare` (the
// velocity without the half force), as deviations from the weights: what an outflow cell holds
// in the regularised collision's local fallback (fieldcraft_lbm::flow::hold_equilibrium). Only where `apply`
// (see OPEN_CELLS_WALK_TOGETHER).
fn hold_equilibrium(cell: u32, xyz: vec3<i32>, rho: f32, bare: vec3<f32>, apply: bool) {
    let uu = dot(bare, bare);
    for (var q = 0u; q < Q; q = q + 1u) {
        let cu = dot(vec3<f32>(c_of(q)), bare);
        if apply {
            store_streamed(q, cell, xyz, w_of(q) * ((rho - 1.0) + rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * uu)));
        }
    }
}

// OPEN_CELLS_WALK_TOGETHER. Every thread of the open-cell kernels below walks the same loops
// over the directions, whatever its cell's kind: the kind decides which values a thread reads and
// stores, never whether a loop that touches a buffer runs. lavapipe before Mesa 26.2 crashes on
// the other shape. It runs threads in SIMD groups; a value set inside a loop that only some
// threads of a group entered, the group's first not among them, is read for that first thread
// wherever the group's mask is empty, and when the value is a buffer's descriptor address it is
// unset there, so the access dereferences null (fixed by Mesa commit 63b89856, "gallivm: don't
// deref a NULL buffer descriptor with an empty exec mask"). Zou–He run only by the convective
// cells whose flow came back in crashed every CI run on a software GPU (Ubuntu 24.04, Mesa
// 25.2.8). Threads past the last open cell may return early: they are the last of their group.

// Floats per outlet record, supplied by native.rs from DEVICE_OUTLET_WORDS.
override OUTLET: u32;
// The open-cell kind whose closure a convective outlet cell takes where the flow comes back in:
// the uniform pressure outlet's (fieldcraft_lbm::outlet::backflow).
const BACKFLOW_KIND: u32 = 1u;

// Whether direction q enters an open cell of normal `axis` (inward sign `sign`) from outside.
fn is_unknown(q: u32, axis: u32, sign: f32) -> bool {
    return f32(c_of(q)[axis]) * sign > 0.0;
}

// The index step of `axis` and the cell one layer in from an open cell.
fn inside_of(cell: u32, axis: u32, sign: f32) -> u32 {
    var step = 1u;
    if axis == 1u { step = params.nx; }
    if axis == 2u { step = params.nx * params.ny; }
    if sign > 0.0 { return cell + step; }
    return cell - step;
}

// The outward velocity (with the half force) of a cell of an open face from its density and
// normal momentum.
fn outward(rho: f32, jn: f32, cell: u32, axis: u32, sign: f32) -> f32 {
    if !(rho > 0.0) { return 0.0; }
    return -sign * (jn + 0.5 * rho * acc_of(cell)[axis]) / rho;
}

// Pressure preparation (fieldcraft_lbm::outlet), first pass, one thread per open cell:
// uniform faces gather non-equilibrium extrapolation in slots 0..19; convective faces gather the
// unknown populations convected from the cell's own after the last step and the streamed ones of
// the cell inside, (own + λ inside) / (1 + λ); the density shift to the face's density, and
// whether the flow leaves. Reads only populations, so every cell sees them before any open
// boundary changes them.
// The other open cells walk along (OPEN_CELLS_WALK_TOGETHER) and store nothing.
@compute @workgroup_size(WG)
fn outlet_convect(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let o = cell_of(lid, wg);
    if o >= params.open { return; }
    let ou = open_u[o];
    let convective = ou.z == 2u;
    let cell = ou.x;
    let axis = ou.y;
    let sign = open_f[o].w;
    let xyz = aa_coords(cell);
    let inside = inside_of(cell, axis, sign);
    let has_inside = is_fluid(inside);
    var inside_xyz = vec3<i32>(0);
    if has_inside { inside_xyz = aa_coords(inside); }
    let base = ou.w * OUTLET;
    var lambda = 0.0;
    if convective { lambda = outlet[base + 5u]; }
    var k = 0u;
    var drho = 0.0;
    var jn = 0.0;
    for (var q = 0u; q < Q; q = q + 1u) {
        var v = 0.0;
        if !is_unknown(q, axis, sign) {
            v = streamed(q, cell, xyz);
        } else {
            if convective {
                v = outlet[base + k];
                if has_inside { v = (v + lambda * streamed(q, inside, inside_xyz)) / (1.0 + lambda); }
                outlet[base + 6u + k] = v;
            }
            k = k + 1u;
        }
        drho = drho + v;
        jn = jn + f32(c_of(q)[axis]) * v;
    }
    // Uniform pressure: stage the whole reconstructed cell before any open cell changes.
    // Reads of an inner cell that also belongs to another open face are consequently race-free.
    // Slots 0..18 hold populations, 19 says whether an inner fluid cell exists.
    let pressure = ou.z == 1u;
    var inner_drho = 0.0;
    var inner_j = vec3<f32>(0.0);
    for (var q = 0u; q < Q; q = q + 1u) {
        var h = 0.0;
        if pressure && has_inside { h = streamed(q, inside, inside_xyz); }
        inner_drho = inner_drho + h;
        inner_j = inner_j + h * vec3<f32>(c_of(q));
    }
    let inner_rho = 1.0 + inner_drho;
    let inner_u = inner_j / inner_rho;
    let half = 0.5 * acc_of(cell);
    var inner_half = vec3<f32>(0.0);
    if pressure && has_inside {
        inner_half = 0.5 * zone_motion(inside, inner_rho, inner_j).force / inner_rho;
    }
    let bare = select(-half, inner_u + inner_half - half, vec3<u32>(0u, 1u, 2u) == vec3<u32>(axis));
    let target_rho = open_f[o].x;
    for (var q = 0u; q < Q; q = q + 1u) {
        let c = vec3<f32>(c_of(q));
        let ci = dot(c, inner_u);
        let cb = dot(c, bare);
        let ei = w_of(q) * (inner_drho + inner_rho * (3.0 * ci + 4.5 * ci * ci - 1.5 * dot(inner_u, inner_u)));
        let eb = w_of(q) * ((target_rho - 1.0) + target_rho * (3.0 * cb + 4.5 * cb * cb - 1.5 * dot(bare, bare)));
        if pressure && has_inside { outlet[base + q] = eb + (streamed(q, inside, inside_xyz) - ei); }
    }
    if pressure { outlet[base + 19u] = select(0.0, 1.0, has_inside); }
    if convective {
        outlet[base + 11u] = (open_f[o].x - 1.0) - drho;
        outlet[base + 12u] = select(0.0, 1.0, outward(1.0 + drho, jn, cell, axis, sign) > 0.0);
    }
}

// Geometry uses three vec4 words per open cell, after the open-cell headers.
fn inlet_word(o: u32, word: u32) -> u32 {
    return open_u[params.open + 3u * o + word / 4u][word % 4u];
}
fn inlet_weight(j: u32) -> f32 {
    if j == 2u { return 10.0 / 16.0; }
    if j == 1u || j == 3u { return 4.0 / 16.0; }
    return -1.0 / 16.0;
}

// Snapshot the unfiltered density residual and non-equilibrium trace correction before any
// boundary is written. The CPU derivation is in fieldcraft_lbm::inlet. All cells walk the
// population loops (OPEN_CELLS_WALK_TOGETHER); inactive rows use their own cell as a safe source.
@compute @workgroup_size(WG)
fn inlet_prepare(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    if !INLETS { return; }
    let o = cell_of(lid, wg);
    if o >= params.open { return; }
    let ou = open_u[o];
    let eligible = ou.z == 0u && inlet_word(o, 0u) != 0xffffffffu;
    let cell = ou.x;
    let inner1 = select(cell, inlet_word(o, 0u), eligible);
    let inner2 = select(cell, inlet_word(o, 1u), eligible);
    let xyz = aa_coords(cell);
    let xyz1 = aa_coords(inner1);
    let xyz2 = aa_coords(inner2);
    let bare = select(vec3<f32>(0.0), open_f[o].xyz - 0.5 * acc_of(cell), ou.z == 0u);
    let sign = open_f[o].w;
    let un = sign * bare[ou.y];
    var tangential = 0.0;
    var outgoing = 0.0;
    var d1 = 0.0;
    var d2 = 0.0;
    var j1 = vec3<f32>(0.0);
    var j2 = vec3<f32>(0.0);
    var t1 = 0.0;
    var t2 = 0.0;
    for (var q = 0u; q < Q; q = q + 1u) {
        let c = vec3<f32>(c_of(q));
        let own = streamed(q, cell, xyz);
        let h1 = streamed(q, inner1, xyz1);
        let h2 = streamed(q, inner2, xyz2);
        let cn = c[ou.y] * sign;
        if cn == 0.0 { tangential = tangential + own; }
        else if cn < 0.0 { outgoing = outgoing + own; }
        d1 = d1 + h1;
        d2 = d2 + h2;
        j1 = j1 + c * h1;
        j2 = j2 + c * h2;
        t1 = t1 + dot(c, c) * h1;
        t2 = t2 + dot(c, c) * h2;
    }
    let drho = ((tangential + 2.0 * outgoing) + un) / (1.0 - un);
    let rho = 1.0 + drho;
    var trace = -drho - rho * dot(bare, bare);
    for (var q = 0u; q < Q; q = q + 1u) {
        let c = vec3<f32>(c_of(q));
        var h = streamed(q, cell, xyz);
        if is_unknown(q, ou.y, sign) {
            h = streamed(opp(q), cell, xyz) + 6.0 * w_of(q) * rho * dot(c, bare);
        }
        trace = trace + dot(c, c) * h;
    }
    t1 = t1 - d1 - dot(j1, j1) / (1.0 + d1);
    t2 = t2 - d2 - dot(j2, j2) / (1.0 + d2);
    // Pressure rows belong to outlet_convect, which stages all 20 slots.
    if ou.z == 0u {
        let valid = eligible && 1.0 + d1 > 0.0 && 1.0 + d2 > 0.0;
        outlet[ou.w * OUTLET + 14u] = select(0.0, 2.0 * d1 - d2 - drho, valid);
        outlet[ou.w * OUTLET + 15u] = select(0.0, 2.0 * t1 - t2 - trace, valid);
    }
}

// The filter reads immutable staged residuals, never a neighbouring boundary's new populations.
fn inlet_apply(o: u32, cell: u32, xyz: vec3<i32>) {
    if !INLETS { return; }
    let ou = open_u[o];
    let eligible = ou.z == 0u && inlet_word(o, 0u) != 0xffffffffu;
    // Slots 14/15 of velocity rows are immutable through this dispatch; filter neighbours are
    // velocity rows of the same face or the cell itself.
    let base = ou.w * OUTLET + 14u;
    var low = 0.0;
    for (var b = 0u; b < 5u; b = b + 1u) {
        let row = inlet_word(o, 7u + b);
        var line = 0.0;
        for (var a = 0u; a < 5u; a = a + 1u) {
            let neighbour = open_u[inlet_word(row, 2u + a)];
            let slot = neighbour.w * OUTLET + 14u;
            line = line + inlet_weight(a) * outlet[slot];
        }
        low = low + inlet_weight(b) * line;
    }
    let density = outlet[base] - low;
    let trace = outlet[base + 1u];
    let bare = select(vec3<f32>(0.0), open_f[o].xyz - 0.5 * acc_of(cell), ou.z == 0u);
    for (var q = 0u; q < Q; q = q + 1u) {
        let c = vec3<f32>(c_of(q));
        let cu = dot(c, bare);
        let change = w_of(q) * (density * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * dot(bare, bare))
            + 1.5 * (dot(c, c) - 1.0) * trace);
        let h = streamed(q, cell, xyz);
        if eligible { store_streamed(q, cell, xyz, h + change); }
    }
}

// Zou–He velocity and pressure boundaries on the streamed populations in g (Zou & He 1997;
// Hecht & Harting 2010 for the D3Q19 transverse correction), and the second pass of the
// convective outlet: where the flow leaves, the convected unknowns and every population shifted
// by w_q times the density shift; where it comes back in, the Zou–He pressure outlet. A
// convective cell then keeps its unknowns and its outward velocity for the next step. Every
// cell walks through both (OPEN_CELLS_WALK_TOGETHER): Zou–He stores nothing where the outlet
// convects, and Zou–He leaves the known populations the convection reads as they are (the
// regularised hold, which sets them all, is not applied there either).
@compute @workgroup_size(WG)
fn open_boundaries(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let o = cell_of(lid, wg);
    if o >= params.open { return; }
    let ou = open_u[o];
    let cell = ou.x;
    let axis = ou.y;
    let sign = open_f[o].w;
    let xyz = aa_coords(cell);
    let base = ou.w * OUTLET;
    let convective = ou.z == 2u;
    var convects = false;
    var shift = 0.0;
    if convective {
        convects = outlet[base + 12u] > 0.5;
        shift = outlet[base + 11u];
    }
    var extrapolates = false;
    if ou.z == 1u { extrapolates = outlet[base + 19u] > 0.5; }
    zou_he(o, select(ou.z, BACKFLOW_KIND, convective), cell, axis, sign, xyz, !convects && !extrapolates);
    inlet_apply(o, cell, xyz);
    var k = 0u;
    var drho = 0.0;
    var jn = 0.0;
    for (var q = 0u; q < Q; q = q + 1u) {
        let unknown = is_unknown(q, axis, sign);
        var v = streamed(q, cell, xyz);
        if extrapolates {
            v = outlet[base + q];
            store_streamed(q, cell, xyz, v);
        }
        if convects {
            if unknown { v = outlet[base + 6u + k]; }
            v = v + w_of(q) * shift;
            store_streamed(q, cell, xyz, v);
        }
        if unknown {
            if convective { outlet[base + k] = v; }
            k = k + 1u;
        }
        drho = drho + v;
        jn = jn + f32(c_of(q)[axis]) * v;
    }
    if convective {
        outlet[base + 5u] = clamp(outward(1.0 + drho, jn, cell, axis, sign), 0.0, MAX_SPEED);
    }
}

// Zou–He on open cell `o`: the velocity (kind 0) or the density (kind 1) of its target, stored
// only where `apply` (OPEN_CELLS_WALK_TOGETHER).
fn zou_he(o: u32, kind: u32, cell: u32, axis: u32, sign: f32, xyz: vec3<i32>, apply: bool) {
    let ot = open_f[o];
    let a_half = 0.5 * acc_of(cell);
    // The sums of h over the tangential (c_n = 0) and outgoing (c_n < 0) directions. The sums of
    // f add the weights' (2/3 and 1/6 for D3Q19, so tangential + 2 outgoing gains exactly 1): the
    // weight is added after the deviations are summed, not before, which in single precision would
    // round away the deviations' last digits at low speed.
    var tangential = 0.0;
    var outgoing = 0.0;
    for (var q = 0u; q < Q; q = q + 1u) {
        let v = streamed(q, cell, xyz);
        let cn = f32(c_of(q)[axis]) * sign;
        if cn == 0.0 {
            tangential = tangential + v;
        } else if cn < 0.0 {
            outgoing = outgoing + v;
        }
    }
    var rho = 0.0;
    var bare = vec3<f32>(0.0);
    if kind == 0u {
        bare = ot.xyz - a_half;
        let un = sign * bare[axis];
        rho = (1.0 + (tangential + 2.0 * outgoing)) / (1.0 - un);
        if INLETS && inlet_word(o, 0u) != 0xffffffffu {
            // Match inlet_prepare exactly and retain the small density deviation before adding
            // the reference density. Different rounding here biases the staged stress trace.
            rho = 1.0 + ((tangential + 2.0 * outgoing) + un) / (1.0 - un);
        }
    } else {
        rho = ot.x;
        let un = ((rho - 1.0) - (tangential + 2.0 * outgoing)) / rho;
        // Not `bare[axis] = …`: DX12's shader compiler (FXC) refuses a write through a
        // dynamic index into a local vector (X3500).
        bare = select(-a_half, vec3<f32>(sign * un), vec3<u32>(0u, 1u, 2u) == vec3<u32>(axis));
    }
    // With the regularised collision a density target holds the equilibrium of its density and
    // the normal velocity just found (fieldcraft_lbm::flow::zou_he): a pressure outlet, and a
    // convective outlet's cell where the flow comes back in (BACKFLOW_KIND).
    let hold = REGULARIZED && kind == 1u;
    hold_equilibrium(cell, xyz, rho, bare, apply && hold);
    let closure = apply && !hold;
    for (var q = 1u; q < Q; q = q + 1u) {
        let c = c_of(q);
        if closure && f32(c[axis]) * sign > 0.0 {
            let cu = dot(vec3<f32>(c), bare);
            store_streamed(q, cell, xyz, streamed(opp(q), cell, xyz) + 6.0 * w_of(q) * rho * cu);
        }
    }
    // The tangential momentum along each axis but the normal one (the normal's pass stores
    // nothing).
    for (var t = 0u; t < 3u; t = t + 1u) {
        var m = -rho * bare[t];
        for (var q = 0u; q < Q; q = q + 1u) {
            m = m + streamed(q, cell, xyz) * f32(c_of(q)[t]);
        }
        for (var q = 1u; q < Q; q = q + 1u) {
            let c = c_of(q);
            if closure && t != axis && f32(c[axis]) * sign > 0.0 && c[t] != 0 {
                store_streamed(q, cell, xyz, streamed(q, cell, xyz) - 0.5 * m * f32(c[t]));
            }
        }
    }
    // A velocity inlet under MRT keeps only the hydrodynamic part of its non-equilibrium
    // (fieldcraft_lbm::flow::zou_he, `project`): Latt et al. 2008's regularised closure,
    // f_q = f_q^eq + w_q / (2 c_s⁴) (c_q c_q − c_s² I) : Π^neq. The populations are deviations from
    // the weights, so Σ f c c = Σ h c c + I/3 and Π^neq = Σ h c c − ρ u u − (ρ − 1) I/3.
    if MRT && kind == 0u && closure {
        var pi: array<f32, 9>;
        for (var q = 0u; q < Q; q = q + 1u) {
            let c = vec3<f32>(c_of(q));
            let v = streamed(q, cell, xyz);
            for (var a = 0u; a < 3u; a = a + 1u) {
                for (var b = 0u; b < 3u; b = b + 1u) {
                    pi[3u * a + b] = pi[3u * a + b] + v * c[a] * c[b];
                }
            }
        }
        for (var a = 0u; a < 3u; a = a + 1u) {
            for (var b = 0u; b < 3u; b = b + 1u) {
                var shift = 0.0;
                if a == b { shift = (rho - 1.0) / 3.0; }
                pi[3u * a + b] = pi[3u * a + b] - rho * bare[a] * bare[b] - shift;
            }
        }
        let trace = pi[0] + pi[4] + pi[8];
        let uu = dot(bare, bare);
        for (var q = 0u; q < Q; q = q + 1u) {
            let c = vec3<f32>(c_of(q));
            var contracted = -trace / 3.0;
            for (var a = 0u; a < 3u; a = a + 1u) {
                for (var b = 0u; b < 3u; b = b + 1u) {
                    contracted = contracted + c[a] * c[b] * pi[3u * a + b];
                }
            }
            let cu = dot(c, bare);
            store_streamed(q, cell, xyz, w_of(q) * ((rho - 1.0) + rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * uu) + 4.5 * contracted));
        }
    }
}

// Whether bounce link `lu` interpolates (INTERPOLATED).
fn is_interpolated(lu: vec4<u32>) -> bool {
    return INTERPOLATED && (lu.x & INTERP) != 0u;
}

// The population interpolated bounce link l (direction q into `cell`) sends back
// (fieldcraft_lbm::flow::bouzidi): for q < ½ from the cell's and the next cell's populations
// leaving toward the wall, otherwise from the cell's toward the wall and away from it.
fn interpolated_back(l: u32, lu: vec4<u32>, q: u32, cell: u32) -> f32 {
    let frac = link_f[params.links + l];
    let out = post(opp(q), cell);
    let du = link_f[l];
    if QUADRATIC && (lu.x & QUAD) != 0u {
        // Lagrange interpolation on three nodes in line (walls at rest: no moving-wall term).
        if frac < 0.5 {
            let next2 = link_u[params.links + l / 4u][l % 4u];
            return frac * (1.0 + 2.0 * frac) * out + (1.0 - 4.0 * frac * frac) * post(opp(q), lu.y) - frac * (1.0 - 2.0 * frac) * post(opp(q), next2);
        }
        return out / (frac * (2.0 * frac + 1.0)) + (2.0 * frac - 1.0) / frac * post(q, cell) - (2.0 * frac - 1.0) / (2.0 * frac + 1.0) * post(q, lu.y);
    }
    if frac < 0.5 {
        return 2.0 * frac * out + (1.0 - 2.0 * frac) * post(opp(q), lu.y) + du;
    }
    return (out + (2.0 * frac - 1.0) * post(q, cell) + du) / (2.0 * frac);
}

fn momentum_exchange(l: u32, lu: vec4<u32>, q: u32, kind: u32, q2: u32) -> vec3<f32> {
    var v = vec3<f32>(0.0);
    if kind == KIND_BOUNCE {
        let out = post(opp(q), lu.w);
        if is_interpolated(lu) {
            // (c_out − u_w) f* − (c_in − u_w) f' with c_out = −c_q (Wen et al. 2014); the
            // weights cancel in out − back.
            let back = interpolated_back(l, lu, q, lu.w);
            let w = 2u * params.links + 4u * lu.z;
            let uw = vec3<f32>(link_f[w], link_f[w + 1u], link_f[w + 2u]);
            v = -vec3<f32>(c_of(q)) * (out + back) - uw * (out - back);
        } else {
            let back = out + link_f[l];
            v = -vec3<f32>(c_of(q)) * (out + back);
        }
    } else if kind == KIND_REFLECT {
        let out = post(q2, lu.y);
        v = vec3<f32>(c_of(q2)) * out - vec3<f32>(c_of(q)) * out;
    }
    return v;
}

// The momentum each link transferred to its group in the last step, from the post-collision
// populations in f (Ladd 1994; Mei et al. 2002): c_out f* − c_in f'.
@compute @workgroup_size(WG)
fn link_forces(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let l = cell_of(lid, wg);
    if l >= params.links { return; }
    let n = params.n;
    let lu = link_u[l];
    let q = lu.x & 0xffu;
    let kind = (lu.x >> 8u) & 0xffu;
    let q2 = (lu.x >> 16u) & 0xffu;
    let cell = lu.w;
    // The deviations only: the weights' share of the exchange (2 w_q c_q per bounced link, which
    // cancels between a wall's links in exact arithmetic but is 10⁴ times the shear they carry)
    // is added on the host in double precision, so the sum keeps the deviations' digits.
    var v = contrib[l].xyz;
    if !AA_MODE { v = momentum_exchange(l, lu, q, kind, q2); }
    var heat = 0.0;
    // The heat the link gave its wall: what left the fluid minus what came back.
    if has_heat() && q < QT && (kind == KIND_BOUNCE || kind == KIND_REFLECT) && (lu.x & RESET) == 0u {
        heat = t[opp(q) * n + cell] - thermal_rule(lu, q, kind, cell);
    }
    contrib[l] = vec4<f32>(v, heat);
}

// ---- The scalar lattice ----

// Two-relaxation-time collision of the scalar lattice, in place in t, with the velocity of the
// momentum collision: each axis pair's symmetric part relaxes with 1/τ_T⁺, its antisymmetric
// part with 1/τ_T⁻, the rest population with 1/τ_T⁺ (fieldcraft_lbm::flow).
@compute @workgroup_size(WG)
fn collide_thermal(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if cell >= params.n { return; }
    if !is_fluid(cell) { return; }
    let n = params.n;
    var tq: array<f32, 7>;
    var theta = 0.0;
    for (var q = 0u; q < QT; q = q + 1u) {
        let v = t[q * n + cell];
        tq[q] = v;
        theta = theta + v;
    }
    let u = moments[cell].xyz;
    var wm = params.therm.x;
    var wp = params.therm.w;
    // With Smagorinsky's model the turbulent diffusivity ν_t / Pr_t raises τ_T by 4 ν_t / Pr_t
    // (fieldcraft_lbm::flow::collide_thermal): a single rate stays single, two keep their Λ.
    let nu_t = moments[cell].w;
    if turbulent() && nu_t > 0.0 && params.smag.y > 0.0 {
        let tau = 1.0 / wm + 4.0 * nu_t * params.smag.y;
        if abs(wp - wm) <= 1.1920929e-7 * abs(wm) {
            wp = 1.0 / tau;
        } else {
            let magic = (1.0 / wp - 0.5) * (1.0 / wm - 0.5);
            wp = 1.0 / (0.5 + magic / (tau - 0.5));
        }
        wm = 1.0 / tau;
    }
    t[cell] = tq[0] - wp * (tq[0] - eq_t(0u, theta, u));
    // the pairs (1, 2), (3, 4), (5, 6)
    for (var q = 1u; q < QT; q = q + 2u) {
        let a = tq[q];
        let b = tq[q + 1u];
        let ea = eq_t(q, theta, u);
        let eb = eq_t(q + 1u, theta, u);
        let even = wp * 0.5 * (a + b - ea - eb);
        let odd = wm * 0.5 * (a - b - ea + eb);
        t[q * n + cell] = a - even - odd;
        t[(q + 1u) * n + cell] = b - even + odd;
    }
}

// Pull streaming of t into t2, first pass (as `stream`).
@compute @workgroup_size(WG)
fn stream_thermal(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if cell >= params.n { return; }
    if !is_fluid(cell) { return; }
    let n = params.n;
    let nx = i32(params.nx);
    let ny = i32(params.ny);
    let nz = i32(params.nz);
    let i = i32(cell % params.nx);
    let jj = i32((cell / params.nx) % params.ny);
    let k = i32(cell / (params.nx * params.ny));
    for (var q = 0u; q < QT; q = q + 1u) {
        let c = c_of(q);
        let si = (i - c.x + nx) % nx;
        let sj = (jj - c.y + ny) % ny;
        let sk = (k - c.z + nz) % nz;
        let src = u32((sk * ny + sj) * nx + si);
        t2[q * n + cell] = t[q * n + src];
    }
}

// The scalar population a link's rule gives, from t: a pull as the flow's; at a wall or a slip
// face the group's thermal condition on the bounced population; an open placeholder.
fn thermal_rule(lu: vec4<u32>, q: u32, kind: u32, cell: u32) -> f32 {
    let n = params.n;
    if kind == KIND_PULL { return t[q * n + lu.y]; }
    let back = t[opp(q) * n + cell];
    if kind == KIND_OPEN { return back; }
    let cond = group_t[lu.z];
    let k = u32(cond.x);
    if k == 1u { return -back + 2.0 * wt_of(q) * cond.y; }
    if k == 2u { return back + cond.y; }
    return back;
}

// Second pass, one thread per link of the first seven directions.
@compute @workgroup_size(WG)
fn stream_links_thermal(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let l = cell_of(lid, wg);
    if l >= params.links { return; }
    let lu = link_u[l];
    let q = lu.x & 0xffu;
    if q >= QT { return; }
    let kind = (lu.x >> 8u) & 0xffu;
    let cell = lu.w;
    t2[q * params.n + cell] = thermal_rule(lu, q, kind, cell);
}

// Inlets hold their temperature (the equilibrium at the cell's velocity); outlets take the
// streamed populations of the neighbour one cell inward.
@compute @workgroup_size(WG)
fn open_thermal(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let o = cell_of(lid, wg);
    if o >= params.open { return; }
    let n = params.n;
    let ou = open_u[o];
    let cell = ou.x;
    let held = open_t[o];
    if held.x > 0.5 {
        let u = moments[cell].xyz;
        for (var q = 0u; q < QT; q = q + 1u) {
            t2[q * n + cell] = eq_t(q, held.y, u);
        }
    } else {
        var step = 1;
        if ou.y == 1u { step = i32(params.nx); }
        if ou.y == 2u { step = i32(params.nx * params.ny); }
        let src = u32(i32(cell) + i32(open_f[o].w) * step);
        for (var q = 0u; q < QT; q = q + 1u) {
            t2[q * n + cell] = t2[q * n + src];
        }
    }
}

// Clears the largest eddy viscosity before a chunk's last step, so stats[3] holds that step's
// alone, as the CPU reports it.
@compute @workgroup_size(1)
fn clear_eddy() {
    atomicStore(&stats[3], 0u);
}

// Flags a temperature that stopped being a number.
@compute @workgroup_size(WG)
fn thermal_check(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if cell >= params.n { return; }
    if !is_fluid(cell) { return; }
    let theta = theta_of(cell);
    if theta != theta || abs(theta) > 1e30 { atomicStore(&stats[2], 1u); }
}

// The wall model's share of the last step's exchange: each wall cell's reconstruction gave its
// momentum to the wall of its nearest link (after `link_forces`; one link per wall cell).
@compute @workgroup_size(WG)
fn wall_forces(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let k = cell_of(lid, wg);
    if !(WALL_MODEL || WALL_BOUNCE || ON_NODE) || k >= params.wall.x { return; }
    let row = walls[4u * k + 3u];
    let l = bitcast<u32>(row.w);
    if l >= params.links { return; }
    contrib[l] = vec4<f32>(contrib[l].xyz + row.xyz, contrib[l].w);
}

// One workgroup per group: the sum of its links' contributions.
@compute @workgroup_size(WG)
fn group_forces(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let group = wg.y * params.groups_x + wg.x;
    if group >= params.groups { return; }
    let lo = group_start[group];
    let hi = group_start[group + 1u];
    var s = vec4<f32>(0.0);
    for (var i = lo + lid; i < hi; i = i + WG) {
        s = s + contrib[by_group[i]];
    }
    red[lid] = s;
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k { red[lid] = red[lid] + red[lid + k]; }
        workgroupBarrier();
    }
    if lid == 0u { forces[group] = red[0]; }
}

// The density and velocity (with the half force) of every cell from f; zero in solid cells.
@compute @workgroup_size(WG)
fn cell_moments(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if cell >= params.n { return; }
    if !is_fluid(cell) {
        moments[cell] = vec4<f32>(0.0);
        return;
    }
    let n = params.n;
    var drho = 0.0;
    var j = vec3<f32>(0.0);
    let xyz = aa_coords(cell);
    for (var q = 0u; q < Q; q = q + 1u) {
        let v = population(q, cell, xyz);
        drho = drho + v;
        j = j + vec3<f32>(c_of(q)) * v;
    }
    let rho = 1.0 + drho;
    var u = (j + 0.5 * rho * acc_of(cell)) / rho;
    if ZONES { u = zone_motion(cell, rho, j).u; }
    moments[cell] = vec4<f32>(u, rho);
}

// The wall model's cells as `fields` reports them: the velocity the last reconstruction imposed
// (fieldcraft_lbm::wall::Walls::modelled), over `cell_moments`' streamed state, which the next
// reconstruction overwrites. Dispatched only when the fields are read, after `cell_moments` and
// after the first step, so `mean_velocity` and the forcing see the populations as before.
@compute @workgroup_size(WG)
fn wall_moments(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let cell = cell_of(lid, wg);
    if !WALL_MODEL || cell >= params.n || !is_fluid(cell) { return; }
    let k = fluid[cell] >> 1u;
    if k == 0u { return; }
    moments[cell] = vec4<f32>(walls[4u * (k - 1u) + 2u].xyz, moments[cell].w);
}

// A fixed tree within one workgroup. The final barrier also protects the next use of red.
fn zone_reduce(lid: u32, v: vec4<f32>) -> vec4<f32> {
    red[lid] = v;
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k { red[lid] = red[lid] + red[lid + k]; }
        workgroupBarrier();
    }
    let total = red[0];
    workgroupBarrier();
    return total;
}

fn zone_lo(b: u32) -> vec3<u32> { return vec3<u32>(fluid[b+2u], fluid[b+3u], fluid[b+4u]); }
fn zone_hi(b: u32) -> vec3<u32> { return vec3<u32>(fluid[b+5u], fluid[b+6u], fluid[b+7u]); }
fn zone_cell(lo: vec3<u32>, extent: vec3<u32>, k: u32) -> u32 {
    let xyz = lo + vec3<u32>(k % extent.x, (k / extent.x) % extent.y, k / (extent.x * extent.y));
    return xyz.x + params.nx * (xyz.y + params.ny * xyz.z);
}

// Before every collision, as the CPU's `refresh_fans`: each fan's flow from the populations
// with its previous push. `fan_partials` sums the axial velocity of the fans' cells, one
// workgroup per WG entries of their padded cell lists (each workgroup within one fan), into
// `partials`; `fan_update` then adds each fan's workgroups in order and moves its rise toward
// its curve. Fixed sums in a fixed order: deterministic on a device.
@compute @workgroup_size(WG)
fn fan_partials(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let group = wg.y * params.groups_x + wg.x;
    let lists = params.phase.w + params.phase.z;
    // The lists end the buffer; a dispatch of several rows has workgroups past them. A uniform
    // test (the workgroup's index and the buffer's length), so the barriers below stay uniform.
    if (group + 1u) * WG > arrayLength(&fluid) - lists { return; }
    let cell = fluid[lists + group * WG + lid];
    var flow = 0.0;
    if cell != 0xffffffffu {
        let b = zone_base(fluid[params.n + cell] - 1u);
        var drho = 0.0;
        var j = vec3<f32>(0.0);
        let xyz = aa_coords(cell);
        for (var q = 0u; q < Q; q = q + 1u) {
            let v = population(q, cell, xyz);
            drho = drho + v;
            j = j + vec3<f32>(c_of(q)) * v;
        }
        let rho = 1.0 + drho;
        if rho > 0.0 && rho < 1e30 { flow = zone_motion(cell, rho, j).u[fluid[b + 1u]]; }
    }
    let total = zone_reduce(lid, vec4<f32>(flow, 0.0, 0.0, 0.0)).x;
    if lid == 0u { partials[group] = total; }
}

fn fan_target(b: u32, flow: f32) -> f32 {
    let first = zones_rw[b + 13u];
    let count = zones_rw[b + 14u];
    if count == 0u { return 0.0; }
    let x0 = bitcast<f32>(zones_rw[first]);
    let y0 = bitcast<f32>(zones_rw[first + 1u]);
    if !(flow > x0) { return y0; }
    var previous = vec2<f32>(x0, y0);
    for (var k = 1u; k < count; k = k + 1u) {
        let point = vec2<f32>(bitcast<f32>(zones_rw[first + 2u*k]), bitcast<f32>(zones_rw[first + 2u*k + 1u]));
        if flow <= point.x {
            return previous.y + (flow - previous.x) / (point.x - previous.x) * (point.y - previous.y);
        }
        previous = point;
    }
    return previous.y;
}

// One invocation per fan (the fan table's entry wg.x): no barrier, so its loads need not be
// uniform.
@compute @workgroup_size(1)
fn fan_update(@builtin(workgroup_id) wg: vec3<u32>) {
    if wg.x >= params.phase.z { return; }
    let b = zone_base(zones_rw[params.phase.w + wg.x]);
    let first = zones_rw[b + 16u];
    var total = 0.0;
    for (var k = 0u; k < zones_rw[b + 17u]; k = k + 1u) { total = total + partials[first + k]; }
    let q = bitcast<f32>(zones_rw[b + 10u]) * total / f32(zones_rw[b + 15u]);
    let old = bitcast<f32>(zones_rw[b + 12u]);
    zones_rw[b + 12u] = bitcast<u32>(old + bitcast<f32>(zones_rw[b + 11u]) * (fan_target(b, q) - old));
}

// Density deviation and count over one footprint/layer. Use deviations directly instead of
// subtracting two rounded densities near 1: low pressure drops retain their f32 precision.
fn zone_layer(b: u32, layer: u32, lid: u32) -> vec2<f32> {
    let axis = fluid[b + 1u];
    let a = (axis + 1u) % 3u;
    let c = (axis + 2u) % 3u;
    let lo = zone_lo(b);
    let hi = zone_hi(b);
    let width = hi[a] - lo[a] + 1u;
    let count = width * (hi[c] - lo[c] + 1u);
    var sum = vec2<f32>(0.0);
    // The trip count is the workgroup's, not the invocation's, so the barriers of the reductions
    // after this stay in uniform control flow (WGSL's uniformity analysis).
    for (var base = 0u; base < count; base = base + WG) {
        let k = base + lid;
        var xyz = lo;
        xyz[axis] = layer;
        xyz[a] = lo[a] + k % width;
        xyz[c] = lo[c] + k / width;
        let cell = xyz.x + params.nx * (xyz.y + params.ny * xyz.z);
        if k < count && is_fluid(cell) {
            var drho = 0.0;
            let address = aa_coords(cell);
            for (var q = 0u; q < Q; q = q + 1u) { drho = drho + population(q, cell, address); }
            sum = sum + vec2<f32>(drho, 1.0);
        }
    }
    return sum;
}

@compute @workgroup_size(WG)
fn zone_samples(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let z = wg.x;
    if z >= params.phase.y { return; }
    let b = zone_base(z);
    let lo = zone_lo(b);
    let hi = zone_hi(b);
    let extent = hi - lo + vec3<u32>(1u);
    let axis = fluid[b + 1u];
    var flow = 0.0;
    let count = extent.x * extent.y * extent.z;
    for (var base = 0u; base < count; base = base + WG) {
        let k = base + lid;
        if k < count {
            let cell = zone_cell(lo, extent, k);
            if fluid[params.n + cell] == z + 1u { flow = flow + moments[cell][axis]; }
        }
    }
    let q = zone_float(b, 10u) * zone_reduce(lid, vec4<f32>(flow, 0.0, 0.0, 0.0)).x / f32(fluid[b + 15u]);
    let sides = vec3<u32>(params.nx, params.ny, params.nz);
    let before = zone_layer(b, select(0u, lo[axis]-1u, lo[axis] > 0u), lid);
    let after = zone_layer(b, min(hi[axis]+1u, sides[axis]-1u), lid);
    let outside = zone_reduce(lid, vec4<f32>(before, after));
    let first = zone_layer(b, lo[axis], lid);
    let last = zone_layer(b, hi[axis], lid);
    let inside = zone_reduce(lid, vec4<f32>(first, last));
    var up = 0.0;
    var down = 0.0;
    if outside.y > 0.0 { up = outside.x / outside.y; }
    else if inside.y > 0.0 { up = inside.x / inside.y; }
    if outside.w > 0.0 { down = outside.z / outside.w; }
    else if inside.w > 0.0 { down = inside.z / inside.w; }
    let drop = (up - down) / 3.0;
    if lid == 0u {
        var pressure = select(drop, -drop, q < 0.0);
        if fluid[b] == 1u { pressure = -zone_float(b, 10u) * drop; }
        partials[4u*z] = q;
        partials[4u*z + 1u] = pressure;
        partials[4u*z + 2u] = zone_float(b, 12u);
        partials[4u*z + 3u] = 0.0;
    }
}

// Per workgroup, the sum of its cells' densities (the mass, since every cell has unit volume).
@compute @workgroup_size(WG)
fn mass(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let group = wg.y * params.groups_x + wg.x;
    let cell = group * WG + lid;
    var v = 0.0;
    if cell < params.n && is_fluid(cell) {
        v = moments[cell].w;
    }
    red[lid] = vec4<f32>(v, 0.0, 0.0, 0.0);
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k { red[lid] = red[lid] + red[lid + k]; }
        workgroupBarrier();
    }
    if lid == 0u { partials[group] = red[0].x; }
}

// Per workgroup, the sum of its fluid cells' velocities along axis `params.wall.y` (from
// `cell_moments`), for the mean velocity of a flow held at a constant flow rate.
@compute @workgroup_size(WG)
fn mean_velocity(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let group = wg.y * params.groups_x + wg.x;
    let cell = group * WG + lid;
    var v = 0.0;
    if cell < params.n && is_fluid(cell) {
        v = moments[cell][min(params.wall.y, 2u)];
    }
    red[lid] = vec4<f32>(v, 0.0, 0.0, 0.0);
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k { red[lid] = red[lid] + red[lid + k]; }
        workgroupBarrier();
    }
    if lid == 0u { partials[group] = red[0].x; }
}

// ---- Conducting solids ----

// Face tags written by native.rs when it packs the solid buffer.
override FACE_NONE: u32;
override FACE_SOLID: u32;
override FACE_HELD: u32;
override FACE_FLUX: u32;

fn s_m() -> u32 { return params.solid.x; }
fn s_k() -> u32 { return params.solid.y; }
fn s_share() -> f32 { return bitcast<f32>(params.solid.w); }

// solid_u: the cells' grid indices [0, m), each cell's first link [m, 2m + 1), the links ordered
// by cell, four each (fluid cell, q, conducting cell, link index), then per cell its six faces
// (+x, −x, +y, −y, +z, −z), two each: the kind and the other cell (a wall's: its box face).
fn s_first(c: u32) -> u32 { return solid_u[s_m() + c]; }
fn s_link(i: u32) -> vec4<u32> {
    let o = 2u * s_m() + 1u + 4u * i;
    return vec4<u32>(solid_u[o], solid_u[o + 1u], solid_u[o + 2u], solid_u[o + 3u]);
}
fn s_face(c: u32, k: u32) -> vec2<u32> {
    let o = 2u * s_m() + 1u + 4u * s_k() + 12u * c + 2u * k;
    return vec2<u32>(solid_u[o], solid_u[o + 1u]);
}
// solid_f: capacity [0, m), source per step [m, 2m), per cell its faces' (g, value) [2m, 14m),
// the links' weights k_s / (k_s + k_f) [14m, 14m + k).
fn s_capacity(c: u32) -> f32 { return solid_f[c]; }
fn s_source(c: u32) -> f32 { return solid_f[s_m() + c]; }
fn s_face_value(c: u32, k: u32) -> vec2<f32> {
    let o = 2u * s_m() + 12u * c + 2u * k;
    return vec2<f32>(solid_f[o], solid_f[o + 1u]);
}
fn s_weight(i: u32) -> f32 { return solid_f[14u * s_m() + i]; }
// solid_s: θ in two halves [0, 2m), the links' sums a [2m, 3m) and b [3m, 4m), the mean θ over
// the step [4m, 5m), the heat into box face f per cell [5m + 6c + f], then per link its heat
// [11m, 11m + k), its population leaving the fluid and its a [11m + k, 11m + 3k).
fn s_theta(half: u32, c: u32) -> u32 { return half * s_m() + c; }
fn s_a(c: u32) -> u32 { return 2u * s_m() + c; }
fn s_b(c: u32) -> u32 { return 3u * s_m() + c; }
fn s_mean(c: u32) -> u32 { return 4u * s_m() + c; }
fn s_wall(c: u32, f: u32) -> u32 { return 5u * s_m() + 6u * c + f; }
fn s_heat(i: u32) -> u32 { return 11u * s_m() + i; }
fn s_out(i: u32) -> u32 { return 11u * s_m() + s_k() + 2u * i; }

// Per conducting cell: the sums a and b of its fluid links (a link's heat is
// `2 out − 2 w (1 − weight) θ_f − 2 w weight θ_s`, kept per link for `solid_scatter`), and the
// step's accumulators zeroed.
@compute @workgroup_size(WG)
fn solid_ab(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let c = cell_of(lid, wg);
    if c >= s_m() { return; }
    var a = 0.0;
    var b = 0.0;
    for (var i = s_first(c); i < s_first(c + 1u); i = i + 1u) {
        let l = s_link(i);
        let out = t[opp(l.y) * params.n + l.x];
        let w2 = 2.0 * wt_of(l.y);
        let weight = s_weight(i);
        let ai = 2.0 * out - w2 * (1.0 - weight) * theta_of(l.x);
        solid_s[s_out(i)] = out;
        solid_s[s_out(i) + 1u] = ai;
        a = a + ai;
        b = b + w2 * weight;
    }
    solid_s[s_a(c)] = a;
    solid_s[s_b(c)] = b;
    solid_s[s_mean(c)] = 0.0;
    for (var f = 0u; f < 6u; f = f + 1u) { solid_s[s_wall(c, f)] = 0.0; }
}

// One sub-step from half `src` into half `dst`: C (θ' − θ) = share (a + source + Σ faces − b θ'),
// the faces explicit at θ; a wall's heat goes to its box face.
fn solid_sub(c: u32, src: u32, dst: u32) {
    let share = s_share();
    let theta = solid_s[s_theta(src, c)];
    let cap = s_capacity(c);
    var heat = solid_s[s_a(c)] + s_source(c);
    for (var k = 0u; k < 6u; k = k + 1u) {
        let face = s_face(c, k);
        let gv = s_face_value(c, k);
        var into = 0.0;
        if face.x == FACE_SOLID {
            heat = heat + gv.x * (solid_s[s_theta(src, face.y)] - theta);
        } else if face.x == FACE_HELD {
            into = gv.x * (gv.y - theta);
        } else if face.x == FACE_FLUX {
            into = gv.y;
        }
        if face.x == FACE_HELD || face.x == FACE_FLUX {
            solid_s[s_wall(c, face.y)] = solid_s[s_wall(c, face.y)] - into * share;
            heat = heat + into;
        }
    }
    let next = (theta + heat * share / cap) / (1.0 + solid_s[s_b(c)] * share / cap);
    solid_s[s_theta(dst, c)] = next;
    solid_s[s_mean(c)] = solid_s[s_mean(c)] + next * share;
    if next != next || abs(next) > 1e30 { atomicStore(&stats[2], 1u); }
}

@compute @workgroup_size(WG)
fn solid_sub0(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let c = cell_of(lid, wg);
    if c >= s_m() { return; }
    solid_sub(c, 0u, 1u);
}

@compute @workgroup_size(WG)
fn solid_sub1(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let c = cell_of(lid, wg);
    if c >= s_m() { return; }
    solid_sub(c, 1u, 0u);
}

// After an odd number of sub-steps: the temperatures back into the first half.
@compute @workgroup_size(WG)
fn solid_copy(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let c = cell_of(lid, wg);
    if c >= s_m() { return; }
    solid_s[s_theta(0u, c)] = solid_s[s_theta(1u, c)];
}

// Per interface link: its population at the solid's mean temperature, and the heat it took.
@compute @workgroup_size(WG)
fn solid_scatter(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let i = cell_of(lid, wg);
    if i >= s_k() { return; }
    let l = s_link(i);
    let heat = solid_s[s_out(i) + 1u] - 2.0 * wt_of(l.y) * s_weight(i) * solid_s[s_mean(l.z)];
    t2[l.y * params.n + l.x] = solid_s[s_out(i)] - heat;
    solid_s[s_heat(i)] = heat;
}

// The last step's link heats into their groups' exchange (after `link_forces`).
@compute @workgroup_size(WG)
fn solid_contrib(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let i = cell_of(lid, wg);
    if i >= s_k() { return; }
    let l = s_link(i).w;
    contrib[l] = vec4<f32>(contrib[l].xyz, solid_s[s_heat(i)]);
}

// One workgroup per box face (groups 0..6): the heat the solids gave it, added to its exchange
// (after `group_forces`).
@compute @workgroup_size(WG)
fn solid_wall_heat(@builtin(local_invocation_index) lid: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let face = wg.x;
    if face >= 6u { return; }
    var s = 0.0;
    for (var c = lid; c < s_m(); c = c + WG) { s = s + solid_s[s_wall(c, face)]; }
    red[lid] = vec4<f32>(s, 0.0, 0.0, 0.0);
    workgroupBarrier();
    for (var k = WG / 2u; k > 0u; k = k >> 1u) {
        if lid < k { red[lid] = red[lid] + red[lid + k]; }
        workgroupBarrier();
    }
    if lid == 0u && face < params.groups { forces[face] = forces[face] + vec4<f32>(0.0, 0.0, 0.0, red[0].x); }
}
