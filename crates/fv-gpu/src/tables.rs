//! The host tables of the device step: the layout's entries, face and cell geometry, the pressure
//! rows and the constants, every value in f64. The device rounds each value to f32 when it uploads.

use fieldcraft_fv::Error as FvError;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition, start_factors};
use fieldcraft_fv::geometry::NO_CELL as MESH_NO_CELL;
use fieldcraft_fv::gradient::{DifferenceFit, LeastSquares};
use fieldcraft_fv::lines::Lines;
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::pressure::{LineSolve, Row, mass, zone_lines};
use fieldcraft_fv::step::{Fluid, State, check_inputs};

use crate::Error;
use crate::Result;
use crate::layout::{LANES, Layout, NO_CELL};
use crate::to_u32;

/// The pressure solve's tolerance on the device: the unit round-off of f32.
pub const TAU: f64 = f32::EPSILON as f64 / 2.0;

/// The step's constants, f64; the device rounds each once.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Constants {
    pub dt: f64,
    pub half_dt: f64,
    pub two_over_dt: f64,
    pub c2: f64,
    pub inv_c2: f64,
    pub rho_ref: f64,
    pub mu: f64,
    pub bulk: f64,
    pub body: [f64; 3],
}

/// The vertex points of a least-squares stencil per slot: slot `s`'s are `entries[ptr[s]..ptr[s + 1]]`, each the
/// neighbour's slot and its vector from the cell centre. Empty for every slot whose face stencil spans.
#[derive(Debug, Clone, Default, PartialEq)]
struct VertexStencil {
    ptr: Vec<u32>,
    entries: Vec<(u32, [f64; 3])>,
}

/// Everything the device stores that does not change in a run, in the layout's order.
#[derive(Debug, Clone)]
pub struct Tables {
    pub layout: Layout,
    pub cells: usize,
    pub slots: usize,
    pub faces: usize,
    pub boundary_faces: usize,
    /// `slots + 1` entry offsets, the entries (two words each), then from `vtx_at` the `2·slots + 1` offsets into `vtx`:
    /// slot `s`'s density points are `vtx[off[2s]..off[2s + 1]]`, its velocity points `vtx[off[2s + 1]..off[2s + 2]]`.
    /// After those offsets, the neighbour slot of each entry of `vtx`, in order.
    pub cell_faces: Vec<u32>,
    pub vtx_at: usize,
    /// The vertex points of every slot, density then velocity: the neighbour's slot and its vector from the cell centre.
    pub vtx: Vec<(u32, [f64; 3])>,
    /// Where the density fit's face paths start in `cell_faces`: `faces + 1` offsets into the steps, then each step as
    /// four words (the point's cell slot, bit 31 set when the step enters the face's owner; the bits of d.x, d.y, d.z).
    pub path_at: usize,
    /// Per device face, the path steps in the CPU's summation order.
    pub path_ptr: Vec<u32>,
    pub paths: Vec<PathStep>,
    pub face_geo: Vec<[f64; 4]>,
    pub cell_geo: Vec<[f64; 4]>,
    pub sweep_f: Vec<[f64; 4]>,
    pub sweep_i: Vec<u32>,
    pub line_tbl: Vec<u32>,
    /// (β, α) per sweep.
    pub coef: Vec<(f64, f64)>,
    pub constants: Constants,
    pub rho: f64,
    /// The ramp time of the zone's started inflows; None without one.
    pub ramp: Option<f64>,
}

/// A vertex point's step across a face: the slot of the cell the point belongs to, +1 or −1, and the point's vector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PathStep {
    pub slot: u32,
    pub sign: f64,
    pub d: [f64; 3],
}

/// The start-up factors a step from time `t` reads: (rise, gust) at `t` and at `t + dt`; (1, 0, 1, 0) without a ramp.
pub fn clock(ramp: Option<f64>, dt: f64, t: f64) -> [f64; 4] {
    let Some(ramp) = ramp else { return [1.0, 0.0, 1.0, 0.0] };
    let (now, next) = (start_factors(ramp, t), start_factors(ramp, t + dt));
    [now.0, now.1, next.0, next.1]
}

/// Entry flag: this cell is the face's neighbour side (sign −1).
pub const NEIGH: u32 = 1 << 31;
/// Entry flag: both sides of the face are this cell (a self-periodic face, in no sum).
pub const SELF: u32 = 1 << 30;
/// Entry flag: the face is on a boundary patch.
pub const BOUNDARY: u32 = 1 << 29;
/// In an entry's second word on a boundary face: the face imposes its velocity and its flux: a wall or an inflow (an
/// outflow without it).
pub const WALL: u32 = 1 << 31;
/// In a path step's first word: the step enters the face's owner (sign −1); the other bits are the cell's slot.
pub const PATH_ENTERS: u32 = 1 << 31;
/// Words of one chunk's record in `line_tbl`: base, layers, lines, 0, then a length per lane.
pub const CHUNK_WORDS: usize = 4 + LANES;
/// Lateral couplings a slot stores: a hex8 or wedge6 cell has at most six faces.
pub const LATERALS: usize = 6;

/// The vertex points of `ls` per slot, neighbours as slots, in the stencil's ascending cell order.
fn vertex_stencil(ls: &LeastSquares, layout: &Layout, slots: usize) -> Result<VertexStencil> {
    let mut out = VertexStencil { ptr: vec![0], entries: Vec::new() };
    for slot in 0..slots {
        let cell = at(layout.cell_of_slot(), slot)?;
        if cell != NO_CELL {
            let (cells, d) = ls.extra(cell as usize);
            for (&n, &d) in cells.iter().zip(d) {
                out.entries.push((at(layout.slot_of_cell(), n as usize)?, d));
            }
        }
        out.ptr.push(to_u32(out.entries.len(), "vertex point count")?);
    }
    Ok(out)
}

impl Tables {
    /// Sweeps per pressure solve.
    pub fn iterations(&self) -> usize {
        self.coef.len()
    }

    /// The start-up factors of a step from time `t` ([`clock`]).
    pub fn clock(&self, t: f64) -> [f64; 4] {
        clock(self.ramp, self.constants.dt, t)
    }

    /// The tables of a zone in the Hilbert layout. Refuses what `Solver::new` refuses, and a receiver port.
    pub fn new(mesh: &Mesh, boundaries: &Boundaries, fluid: Fluid, dt: f64, limits: &Limits) -> Result<Tables> {
        refuse_unsupported(mesh, boundaries)?;
        check_inputs(mesh, boundaries, &fluid, dt, limits)?;
        let (lines, solve) = device_solve(mesh, boundaries, fluid.sound_speed, dt, TAU, limits)?;
        let layout = Layout::new(mesh, &lines)?;
        build(mesh, boundaries, fluid, dt, &solve, layout, limits)
    }

    /// The same in a given layout of the same lines. `solve` is the device's own solve ([`device_solve`], its τ may
    /// differ) at this `dt` and speed of sound; `Error::Invalid` when its rows are not that solve's: another matrix, or
    /// the same matrix on other lines (the CPU's untrimmed walks). `Error::Limit` above the solve-iteration or
    /// line-length limit.
    #[allow(clippy::too_many_arguments)]
    pub fn with_layout(
        mesh: &Mesh,
        boundaries: &Boundaries,
        fluid: Fluid,
        dt: f64,
        limits: &Limits,
        solve: &LineSolve,
        layout: Layout,
    ) -> Result<Tables> {
        refuse_unsupported(mesh, boundaries)?;
        check_inputs(mesh, boundaries, &fluid, dt, limits)?;
        let (_, expected) = device_solve(mesh, boundaries, fluid.sound_speed, dt, TAU, limits)?;
        let same = solve.unknowns() == expected.unknowns() && (0..solve.unknowns()).all(|j| solve.row(j) == expected.row(j));
        if !same {
            return Err(Error::Invalid(
                "the prepared solve is not the device's: another pressure matrix, or this zone's matrix on lines that are not the device's trimmed lines".into(),
            ));
        }
        build(mesh, boundaries, fluid, dt, solve, layout, limits)
    }

    /// A state in device order: (m, ρ − ρ_ref) per slot (zeros in padding) and the flux per device face.
    pub fn pack(&self, state: &State) -> Result<(Vec<[f64; 4]>, Vec<f64>)> {
        if state.density.len() != self.cells || state.momentum.len() != self.cells || state.flux.len() != self.faces {
            return Err(Error::Invalid(format!(
                "the state has {} cells and {} faces; the tables have {} and {}",
                state.density.len(),
                state.flux.len(),
                self.cells,
                self.faces
            )));
        }
        let rho_ref = self.constants.rho_ref;
        let mut cells = vec![[0.0; 4]; self.slots];
        for (slot, record) in cells.iter_mut().enumerate() {
            let cell = at(self.layout.cell_of_slot(), slot)?;
            if cell == NO_CELL {
                continue;
            }
            let c = cell as usize;
            let m = at(&state.momentum, c)?;
            *record = [m[0], m[1], m[2], at(&state.density, c)? - rho_ref];
        }
        let mut flux = vec![0.0; self.faces];
        for (phi, value) in flux.iter_mut().enumerate() {
            *value = at(&state.flux, at(self.layout.face_order(), phi)? as usize)?;
        }
        Ok((cells, flux))
    }

    /// The state of device values ([`unpack_state`]).
    pub fn unpack(&self, cells: &[[f32; 4]], flux: &[f32], time: f64) -> Result<State> {
        unpack_state(&self.layout, self.constants.rho_ref, cells, flux, time)
    }
}

/// The state of device values in `layout`'s order: ρ = ρ_ref + ρ′ in f64.
pub fn unpack_state(layout: &Layout, rho_ref: f64, cells: &[[f32; 4]], flux: &[f32], time: f64) -> Result<State> {
    let (slots, faces, cell_count) = (layout.slots(), layout.face_order().len(), layout.slot_of_cell().len());
    if cells.len() != slots || flux.len() != faces {
        return Err(Error::Invalid(format!("the device holds {} slots and {} faces; the layout has {slots} and {faces}", cells.len(), flux.len(),)));
    }
    let mut density = vec![rho_ref; cell_count];
    let mut momentum = vec![[0.0; 3]; cell_count];
    for (slot, record) in cells.iter().enumerate() {
        let cell = at(layout.cell_of_slot(), slot)?;
        if cell == NO_CELL {
            continue;
        }
        let c = cell as usize;
        set(&mut density, c, rho_ref + f64::from(record[3]))?;
        set(&mut momentum, c, [f64::from(record[0]), f64::from(record[1]), f64::from(record[2])])?;
    }
    let mut mesh_flux = vec![0.0; faces];
    for (phi, &value) in flux.iter().enumerate() {
        set(&mut mesh_flux, at(layout.face_order(), phi)? as usize, f64::from(value))?;
    }
    Ok(State { time, density, momentum, flux: mesh_flux })
}

/// A boundary face's index in the device order, for faces not on a patch.
const NOT_BOUNDARY: u32 = u32::MAX;
/// Faces the entry word can index: the flags take the top three bits of e0.
const FACE_LIMIT: usize = 1 << 29;
/// Boundary faces the entry word can index: the wall flag takes the top bit of e1.
const BOUNDARY_LIMIT: usize = 1 << 31;

fn internal(what: String) -> Error {
    Error::Fv(FvError::Internal(what))
}

fn at<T: Copy>(values: &[T], index: usize) -> Result<T> {
    values.get(index).copied().ok_or_else(|| internal(format!("index {index} of {} is out of range", values.len())))
}

fn set<T>(values: &mut [T], index: usize, value: T) -> Result<()> {
    let len = values.len();
    *values.get_mut(index).ok_or_else(|| internal(format!("index {index} of {len} is out of range")))? = value;
    Ok(())
}

/// Receiver ports and slip walls are not on the device yet: refused, not approximated.
fn refuse_unsupported(mesh: &Mesh, boundaries: &Boundaries) -> Result<()> {
    let not_supported = |what: String| {
        Error::Fv(FvError::NotSupported(format!(
            "{what}: the GPU zone takes periodic pairs, no-slip walls, inflows and pressure outflows (slip walls on the GPU: issue #1378)"
        )))
    };
    for p in 0..mesh.patches() {
        let patch = u16::try_from(p).map_err(|_| Error::Limit(format!("{p} patches do not fit a patch index")))?;
        match boundaries.condition(patch) {
            Some(Condition::Port) => return Err(not_supported(format!("a receiver port on patch {patch}"))),
            Some(Condition::Slip) => return Err(not_supported(format!("a slip wall on patch {patch}"))),
            _ => {}
        }
    }
    Ok(())
}

/// The device's lines and solve of a zone: the walks of `for_zone` trimmed to the links the line bound needs. The CPU
/// reference keeps the walks; both have the same matrix, bound ρ and Chebyshev count.
pub fn device_solve(mesh: &Mesh, boundaries: &Boundaries, sound_speed: f64, dt: f64, tau: f64, limits: &Limits) -> Result<(Lines, LineSolve)> {
    let (walks, mass) = zone_lines(mesh, boundaries, sound_speed, dt, limits)?;
    let lines = walks.trimmed(mesh, &mass)?;
    let solve = LineSolve::new(mesh, &lines, &mass, &boundaries.pressure_given(), tau, limits.max_solve_iterations)?;
    Ok((lines, solve))
}

/// The tables for a validated zone: the device order of its faces, cells, rows and lines.
fn build(mesh: &Mesh, boundaries: &Boundaries, fluid: Fluid, dt: f64, solve: &LineSolve, layout: Layout, limits: &Limits) -> Result<Tables> {
    if solve.iterations() > limits.max_solve_iterations {
        return Err(Error::Limit(format!(
            "the prepared solve takes {} sweeps, more than the limit of {}",
            solve.iterations(),
            limits.max_solve_iterations
        )));
    }
    let geometry = mesh.geometry();
    let cells = mesh.cells();
    let faces = mesh.faces().len();
    let slots = layout.slots();
    let face_order = layout.face_order();
    if face_order.len() != faces {
        return Err(internal(format!("the layout orders {} faces of {faces}", face_order.len())));
    }
    if faces >= FACE_LIMIT {
        return Err(Error::Limit(format!("the mesh has {faces} faces, more than the device's {FACE_LIMIT}")));
    }
    let mut phi_of = vec![0u32; faces];
    for (phi, &f) in face_order.iter().enumerate() {
        set(&mut phi_of, f as usize, phi as u32)?;
    }
    // Boundary faces are numbered in device order.
    let mut beta_of = vec![NOT_BOUNDARY; faces];
    let mut boundary_faces = 0usize;
    for (phi, &f) in face_order.iter().enumerate() {
        if at(geometry.neighbour(), f as usize)? == MESH_NO_CELL {
            set(&mut beta_of, phi, to_u32(boundary_faces, "boundary face")?)?;
            boundary_faces += 1;
        }
    }
    if boundary_faces >= BOUNDARY_LIMIT {
        return Err(Error::Limit(format!("the mesh has {boundary_faces} boundary faces, more than the device's {BOUNDARY_LIMIT}")));
    }

    let bface_at = 3 * faces;
    let gust_at = bface_at + boundary_faces;
    let mut face_geo = vec![[0.0; 4]; gust_at + boundary_faces];
    let mut ramp: Option<f64> = None;
    for (phi, &f) in face_order.iter().enumerate() {
        let f = f as usize;
        let s = at(geometry.area(), f)?;
        let d = at(geometry.delta(), f)?;
        let t = at(geometry.to_face(), f)?;
        set(&mut face_geo, 3 * phi, [s[0], s[1], s[2], at(geometry.coeff(), f)?])?;
        set(&mut face_geo, 3 * phi + 1, [d[0], d[1], d[2], at(geometry.lambda(), f)?])?;
        set(&mut face_geo, 3 * phi + 2, [t[0], t[1], t[2], at(geometry.inv_dd(), f)?])?;
        let beta = at(&beta_of, phi)?;
        if beta != NOT_BOUNDARY {
            let condition = boundaries.at_face(mesh, f).ok_or_else(|| internal(format!("boundary face {f} has no condition")))?;
            let centre = at(mesh.faces(), f)?.centre;
            let record = match condition {
                Condition::Wall { .. } => {
                    let u = condition.velocity(centre, 0.0).ok_or_else(|| internal(format!("wall face {f} has no velocity")))?;
                    [u[0], u[1], u[2], 0.0]
                }
                Condition::Inflow { .. } => {
                    let (u, start) = condition.inflow(centre).ok_or_else(|| internal(format!("inflow face {f} has no velocity")))?;
                    if let Some(s) = start {
                        match ramp {
                            Some(r) if r != s.ramp => {
                                return Err(Error::Fv(FvError::NotSupported(format!(
                                    "inflows with different start-up times ({r} and {}): the GPU zone takes one",
                                    s.ramp
                                ))));
                            }
                            _ => ramp = Some(s.ramp),
                        }
                        set(&mut face_geo, gust_at + beta as usize, [s.gust[0], s.gust[1], s.gust[2], 1.0])?;
                    }
                    [u[0], u[1], u[2], 0.0]
                }
                Condition::Outflow { pressure } => [0.0, 0.0, 0.0, *pressure],
                _ => return Err(internal(format!("boundary face {f} is a receiver port or a slip wall, refused before the build"))),
            };
            set(&mut face_geo, bface_at + beta as usize, record)?;
        }
    }

    // Offsets per slot (in entries), then two words per entry in the mesh's face order.
    let mut offsets = Vec::with_capacity(slots + 1);
    let mut words = Vec::new();
    let mut entries = 0usize;
    for slot in 0..slots {
        offsets.push(to_u32(entries, "entry count")?);
        let cell = at(layout.cell_of_slot(), slot)?;
        if cell == NO_CELL {
            continue;
        }
        let cell = cell as usize;
        let (cell_faces, signs) = geometry.faces_of(cell);
        for (&f, &sign) in cell_faces.iter().zip(signs) {
            let fu = f as usize;
            let phi = at(&phi_of, fu)?;
            let owner = at(geometry.owner(), fu)?;
            let neighbour = at(geometry.neighbour(), fu)?;
            let mut e0 = phi;
            if sign < 0.0 {
                e0 |= NEIGH;
            } else if sign == 0.0 {
                e0 |= SELF;
            }
            let e1 = if neighbour == MESH_NO_CELL {
                e0 |= BOUNDARY;
                let beta = at(&beta_of, phi as usize)?;
                let flux = boundaries.at_face(mesh, fu).is_some_and(Condition::prescribes_flux);
                beta | if flux { WALL } else { 0 }
            } else {
                let other = if sign == 0.0 {
                    cell as u32
                } else if sign < 0.0 {
                    owner
                } else {
                    neighbour
                };
                at(layout.slot_of_cell(), other as usize)?
            };
            words.push(e0);
            words.push(e1);
            entries += 1;
        }
    }
    offsets.push(to_u32(entries, "entry count")?);
    let mut cell_faces = offsets;
    cell_faces.extend(words);

    let lr = LeastSquares::new(mesh, &boundaries.density_given())?;
    let lu = LeastSquares::new(mesh, &boundaries.velocity_given())?;
    let fit = DifferenceFit::new(mesh, &boundaries.pressure_given(), &boundaries.walls())?;
    let c2 = fluid.sound_speed * fluid.sound_speed;
    let masses = mass(mesh, fluid.sound_speed, dt);
    let mut cell_geo = vec![[0.0; 4]; 6 * slots];
    for slot in 0..slots {
        let cell = at(layout.cell_of_slot(), slot)?;
        if cell == NO_CELL {
            continue;
        }
        let c = cell as usize;
        let v = at(mesh.volumes(), c)?;
        let (l, u, f) = (at(lr.inverse(), c)?, at(lu.inverse(), c)?, at(fit.inverse(), c)?);
        let m = at(&masses, c)?;
        let record = [
            [l[0][0], l[0][1], l[0][2], 1.0 / v],
            [l[1][1], l[1][2], l[2][2], v],
            [u[0][0], u[0][1], u[0][2], m],
            [u[1][1], u[1][2], u[2][2], 0.0],
            [f[0][0], f[0][1], f[0][2], 0.0],
            [f[1][1], f[1][2], f[2][2], 0.0],
        ];
        cell_geo[6 * slot..6 * slot + 6].copy_from_slice(&record);
    }

    let unknowns = solve.unknowns();
    let rows = (0..unknowns).map(|j| solve.row(j).ok_or_else(|| internal(format!("the solve has no row {j}")))).collect::<Result<Vec<Row>>>()?;
    let slot_of = |cell: usize| -> Result<usize> { Ok(at(layout.slot_of_cell(), cell)? as usize) };
    let mut sweep_f = vec![[0.0; 4]; 3 * slots];
    let mut sweep_i: Vec<u32> = (0..slots).flat_map(|s| [s as u32; LATERALS]).collect();
    for row in &rows {
        let s = slot_of(row.cell)?;
        if row.laterals.len() > LATERALS {
            return Err(internal(format!("slot {s} has {} lateral couplings, more than {LATERALS}", row.laterals.len())));
        }
        set(&mut sweep_f, 3 * s, [row.fixed, row.lower, row.multiplier, row.inv_pivot])?;
        for (l, &(lateral, a)) in row.laterals.iter().enumerate() {
            let lateral_cell = rows.get(lateral).ok_or_else(|| internal(format!("lateral slot {lateral} has no row")))?.cell;
            set(&mut sweep_i, LATERALS * s + l, slot_of(lateral_cell)? as u32)?;
            let k = 3 * s + 1 + l / 4;
            let mut record = at(&sweep_f, k)?;
            record[l % 4] = a;
            set(&mut sweep_f, k, record)?;
        }
    }

    let chunks = layout.chunks();
    let mut line_tbl = vec![0u32; CHUNK_WORDS * chunks.len()];
    for (g, chunk) in chunks.iter().enumerate() {
        let (base, layers, lines) = (chunk.base as usize, chunk.layers as usize, chunk.lines as usize);
        if lines > LANES {
            return Err(internal(format!("chunk {g} has {lines} lines, more than {LANES} lanes")));
        }
        let record = CHUNK_WORDS * g;
        set(&mut line_tbl, record, chunk.base)?;
        set(&mut line_tbl, record + 1, chunk.layers)?;
        set(&mut line_tbl, record + 2, chunk.lines)?;
        for lane in 0..lines {
            let mut len = 0;
            while len < layers && at(layout.cell_of_slot(), base + len * LANES + lane)? != NO_CELL {
                len += 1;
            }
            if len > limits.max_line_cells {
                return Err(Error::Limit(format!("a line of {len} cells is longer than the limit of {}", limits.max_line_cells)));
            }
            set(&mut line_tbl, record + 4 + lane, to_u32(len, "line length")?)?;
        }
    }

    let rho_ref = fluid.density;
    let mu = rho_ref * fluid.viscosity;
    let constants = Constants {
        dt,
        half_dt: 0.5 * dt,
        two_over_dt: 2.0 / dt,
        c2,
        inv_c2: 1.0 / c2,
        rho_ref,
        mu,
        bulk: rho_ref * fluid.bulk_viscosity - 2.0 * mu / 3.0,
        body: fluid.body_force,
    };
    let vertex_rho = vertex_stencil(&lr, &layout, slots)?;
    let vertex_u = vertex_stencil(&lu, &layout, slots)?;
    let vtx_at = cell_faces.len();
    let mut vtx = Vec::with_capacity(vertex_rho.entries.len() + vertex_u.entries.len());
    cell_faces.push(0);
    for slot in 0..slots {
        for stencil in [&vertex_rho, &vertex_u] {
            let (a, b) = (at(&stencil.ptr, slot)? as usize, at(&stencil.ptr, slot + 1)? as usize);
            vtx.extend_from_slice(stencil.entries.get(a..b).ok_or_else(|| internal("a vertex stencil is out of range".into()))?);
            cell_faces.push(to_u32(vtx.len(), "vertex point count")?);
        }
    }
    // The points' neighbour slots follow the offsets: indices stay in u32 words (never bits inside an f32).
    for &(n, _) in &vtx {
        cell_faces.push(n);
    }
    // The density fit's face paths, per device face: the transposed mass flux's weight at walled corner cells.
    let path_at = cell_faces.len();
    let mut path_ptr = vec![0u32];
    let mut paths = Vec::new();
    for &f in face_order {
        for (cell, d, sign) in lr.face_path_steps(f as usize)? {
            paths.push(PathStep { slot: at(layout.slot_of_cell(), cell as usize)?, sign, d });
        }
        path_ptr.push(to_u32(paths.len(), "path step count")?);
    }
    cell_faces.extend_from_slice(&path_ptr);
    for step in &paths {
        if step.slot & PATH_ENTERS != 0 {
            return Err(Error::Limit(format!("slot {} does not fit a path step's word", step.slot)));
        }
        cell_faces.push(step.slot | if step.sign < 0.0 { PATH_ENTERS } else { 0 });
        cell_faces.extend(step.d.iter().map(|&x| (x as f32).to_bits()));
    }
    Ok(Tables {
        layout,
        cells,
        slots,
        faces,
        boundary_faces,
        cell_faces,
        vtx_at,
        vtx,
        path_at,
        path_ptr,
        paths,
        face_geo,
        cell_geo,
        sweep_f,
        sweep_i,
        line_tbl,
        coef: solve.coefficients().to_vec(),
        constants,
        rho: solve.rho(),
        ramp,
    })
}

#[cfg(test)]
mod tests {
    use fieldcraft_fv::boundary::Start;
    use fieldcraft_fv::mesh::Periodic;
    use fieldcraft_fv::step::{Solver, initial_state};
    use fieldcraft_mesh::block::{Block, block};
    use fieldcraft_model::ElementKind;

    use fieldcraft_fv::pressure::for_zone;

    use super::*;
    use crate::layout::NO_CELL;

    const PATCH_OF_FACE: [u16; 6] = [0, 1, 2, 3, 4, 5];
    /// Patches are the block faces: 0 z = 0, 1 z = max, 2 y = 0, 3 x = max, 4 y = max, 5 x = 0.
    const Z0: u16 = 0;
    const Z1: u16 = 1;
    const Y0: u16 = 2;
    const X1: u16 = 3;
    const Y1: u16 = 4;
    const X0: u16 = 5;

    /// The box [0, size] with `cells` divisions; `wrap` pairs the opposite faces; `jitter` moves every interior
    /// point by up to that fraction of a cell, from a fixed seed.
    fn mesh_of(kind: ElementKind, size: [f64; 3], cells: [usize; 3], wrap: [bool; 3], jitter: f64) -> Mesh {
        let [sx, sy, sz] = size;
        let b = Block {
            kind,
            corners: [[0.0, 0.0, 0.0], [sx, 0.0, 0.0], [sx, sy, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz], [sx, 0.0, sz], [sx, sy, sz], [0.0, sy, sz]],
            divisions: cells,
            bias: [1.0; 3],
            curves: Vec::new(),
        };
        let mut bm = block(&b).expect("block");
        if jitter > 0.0 {
            let h = [sx / cells[0] as f64, sy / cells[1] as f64, sz / cells[2] as f64];
            let mut s: u64 = 0x2545_f491_4f6c_dd1d;
            let mut next = || {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
            };
            let tol = 1e-9 * sx.min(sy).min(sz);
            for p in &mut bm.points {
                let inside = (0..3).all(|k| p[k] > tol && p[k] < size[k] - tol);
                for k in 0..3 {
                    let r = next();
                    if inside {
                        p[k] += jitter * h[k] * r;
                    }
                }
            }
        }
        let mut periodic = Vec::new();
        if wrap[0] {
            periodic.push(Periodic { a: X0, b: X1, shift: [sx, 0.0, 0.0] });
        }
        if wrap[1] {
            periodic.push(Periodic { a: Y0, b: Y1, shift: [0.0, sy, 0.0] });
        }
        if wrap[2] {
            periodic.push(Periodic { a: Z0, b: Z1, shift: [0.0, 0.0, sz] });
        }
        Mesh::from_block(&bm, kind, PATCH_OF_FACE, &periodic, &Limits::default()).expect("mesh")
    }

    #[derive(Clone, Copy)]
    enum Case {
        /// Jittered hex8, walls on five patches, a pressure outflow on X1.
        Hex,
        /// The same with wedge6 cells.
        Wedge,
        /// A unit-cell-thick box periodic in all three directions (self-periodic faces in z).
        Periodic,
    }

    fn fluid() -> Fluid {
        Fluid { density: 1.0, sound_speed: 2.0, viscosity: 0.02, bulk_viscosity: 0.02 * 2.0 / 3.0, body_force: [0.5, 0.0, 0.0] }
    }

    fn walls_and_outflow() -> Vec<(u16, Condition)> {
        vec![
            (Z0, Condition::wall([0.0; 3])),
            (Z1, Condition::wall([0.3, 0.0, 0.0])),
            (Y0, Condition::wall([0.0; 3])),
            (Y1, Condition::wall([0.0; 3])),
            (X0, Condition::wall([0.0; 3])),
            (X1, Condition::Outflow { pressure: 0.5 }),
        ]
    }

    /// The walls and the outflow of `walls_and_outflow`, without the z walls (z periodic).
    fn walls_and_outflow_xy() -> Vec<(u16, Condition)> {
        walls_and_outflow().into_iter().filter(|(p, _)| *p != Z0 && *p != Z1).collect()
    }

    /// The mesh, its boundaries, the fluid and a step of half the viscous limit.
    fn setup(case: Case) -> (Mesh, Boundaries, Fluid, f64) {
        let (mesh, conditions) = match case {
            Case::Hex => (mesh_of(ElementKind::Hex8, [1.2, 1.0, 0.8], [6, 5, 4], [false; 3], 0.2), walls_and_outflow()),
            Case::Wedge => (mesh_of(ElementKind::Wedge6, [1.2, 1.0, 0.8], [6, 5, 4], [false, false, true], 0.25), walls_and_outflow_xy()),
            Case::Periodic => (mesh_of(ElementKind::Hex8, [3.0, 3.0, 1.0], [3, 3, 1], [true; 3], 0.0), Vec::new()),
        };
        let boundaries = Boundaries::new(&mesh, conditions).expect("boundaries");
        let fluid = fluid();
        let dt = 0.5 * Solver::viscous_time_step(&mesh, &boundaries, &fluid).expect("viscous limit");
        (mesh, boundaries, fluid, dt)
    }

    fn tables_of(case: Case) -> (Mesh, Boundaries, Tables) {
        let (mesh, boundaries, fluid, dt) = setup(case);
        let tables = Tables::new(&mesh, &boundaries, fluid, dt, &Limits::default()).expect("tables");
        (mesh, boundaries, tables)
    }

    /// The entries of device slot `slot` as (e0, e1) words.
    fn entries(t: &Tables, slot: usize) -> Vec<(u32, u32)> {
        let (start, end) = (t.cell_faces[slot] as usize, t.cell_faces[slot + 1] as usize);
        let base = t.slots + 1;
        (start..end).map(|k| (t.cell_faces[base + 2 * k], t.cell_faces[base + 2 * k + 1])).collect()
    }

    const ALL: [Case; 3] = [Case::Hex, Case::Wedge, Case::Periodic];

    #[test]
    fn entries_mirror_the_geometry() {
        for case in ALL {
            let (mesh, boundaries, t) = tables_of(case);
            let geometry = mesh.geometry();
            let mut self_entries = 0;
            for slot in 0..t.slots {
                let cell = t.layout.cell_of_slot()[slot];
                let found = entries(&t, slot);
                if cell == NO_CELL {
                    assert!(found.is_empty(), "padding slot {slot} has entries");
                    continue;
                }
                let (faces, signs) = geometry.faces_of(cell as usize);
                assert_eq!(found.len(), faces.len());
                for (k, (&f, &sign)) in faces.iter().zip(signs).enumerate() {
                    let (e0, e1) = found[k];
                    let phi = (e0 & !(NEIGH | SELF | BOUNDARY)) as usize;
                    assert_eq!(t.layout.face_order()[phi], f, "entry {k} of slot {slot} is the cell's k-th face");
                    assert_eq!(e0 & NEIGH != 0, sign < 0.0);
                    assert_eq!(e0 & SELF != 0, sign == 0.0);
                    let f = f as usize;
                    let boundary = geometry.neighbour()[f] == fieldcraft_fv::geometry::NO_CELL;
                    assert_eq!(e0 & BOUNDARY != 0, boundary);
                    if boundary {
                        let flux = boundaries.at_face(&mesh, f).is_some_and(Condition::prescribes_flux);
                        assert_eq!(e1 & WALL != 0, flux, "boundary face {f} flux bit");
                    } else {
                        let other = if geometry.owner()[f] == cell { geometry.neighbour()[f] } else { geometry.owner()[f] };
                        assert_eq!(e1, t.layout.slot_of_cell()[other as usize], "other side of face {f}");
                        if sign == 0.0 {
                            self_entries += 1;
                        }
                    }
                }
            }
            if matches!(case, Case::Periodic) {
                assert!(self_entries > 0, "the single-layer periodic box has self-periodic faces in z");
            }
        }
    }

    #[test]
    fn face_records_are_the_geometry() {
        for case in [Case::Hex, Case::Wedge] {
            let (mesh, boundaries, t) = tables_of(case);
            let geometry = mesh.geometry();
            let mut beta = 0;
            for phi in 0..t.faces {
                let f = t.layout.face_order()[phi] as usize;
                assert_eq!(t.face_geo[3 * phi], [geometry.area()[f][0], geometry.area()[f][1], geometry.area()[f][2], geometry.coeff()[f]]);
                let d = geometry.delta()[f];
                assert_eq!(t.face_geo[3 * phi + 1], [d[0], d[1], d[2], geometry.lambda()[f]]);
                let tf = geometry.to_face()[f];
                assert_eq!(t.face_geo[3 * phi + 2], [tf[0], tf[1], tf[2], geometry.inv_dd()[f]]);
                if geometry.neighbour()[f] == fieldcraft_fv::geometry::NO_CELL {
                    let centre = mesh.faces()[f].centre;
                    let condition = boundaries.at_face(&mesh, f);
                    let record = match condition {
                        Some(c @ Condition::Wall { .. }) => {
                            let u = c.velocity(centre, 0.0).expect("wall velocity");
                            Some([u[0], u[1], u[2], 0.0])
                        }
                        Some(Condition::Outflow { pressure }) => Some([0.0, 0.0, 0.0, *pressure]),
                        _ => None,
                    }
                    .expect("a boundary face of the test is a wall or an outflow");
                    assert_eq!(t.face_geo[3 * t.faces + beta], record, "boundary record {beta}");
                    beta += 1;
                }
            }
            assert_eq!(beta, t.boundary_faces);
            assert_eq!(t.face_geo.len(), 3 * t.faces + 2 * t.boundary_faces);
        }
    }

    /// A walled wedge box exports its vertex points (the extra neighbours of its rank-deficient cells).
    #[test]
    fn vertex_points_of_the_walled_wedge_are_exported() {
        let (mesh, boundaries, t) = tables_of(Case::Wedge);
        let lr = LeastSquares::new(&mesh, &boundaries.density_given()).expect("lsq");
        let offsets = &t.cell_faces[t.vtx_at..t.vtx_at + 2 * t.slots + 1];
        let mut total = 0;
        for slot in 0..t.slots {
            let cell = t.layout.cell_of_slot()[slot];
            let (a, b) = (offsets[2 * slot] as usize, offsets[2 * slot + 1] as usize);
            if cell == NO_CELL {
                assert_eq!(a, b);
                continue;
            }
            let (cells, d) = lr.extra(cell as usize);
            assert_eq!(b - a, cells.len());
            for (k, (&n, &dk)) in cells.iter().zip(d).enumerate() {
                assert_eq!(t.vtx[a + k], (t.layout.slot_of_cell()[n as usize], dk));
            }
            total += b - a;
        }
        assert!(total > 0, "a walled wedge box has vertex points");
    }

    /// The walled wedge box's face paths are exported per device face, in the CPU's order, as the words the shader reads.
    #[test]
    fn face_paths_of_the_walled_wedge_are_exported() {
        let (mesh, boundaries, t) = tables_of(Case::Wedge);
        let lr = LeastSquares::new(&mesh, &boundaries.density_given()).expect("lsq");
        let mut total = 0;
        for (phi, &f) in t.layout.face_order().iter().enumerate() {
            let (a, b) = (t.path_ptr[phi] as usize, t.path_ptr[phi + 1] as usize);
            let steps = lr.face_path_steps(f as usize).expect("path steps");
            assert_eq!(b - a, steps.len());
            for (k, (cell, d, sign)) in steps.into_iter().enumerate() {
                assert_eq!(t.paths[a + k], PathStep { slot: t.layout.slot_of_cell()[cell as usize], sign, d });
                let at = t.path_at + t.faces + 1 + 4 * (a + k);
                let word = t.cell_faces[at];
                assert_eq!((word & !PATH_ENTERS, word & PATH_ENTERS != 0), (t.paths[a + k].slot, sign < 0.0));
                let bits: Vec<u32> = d.iter().map(|&x| (x as f32).to_bits()).collect();
                assert_eq!(&t.cell_faces[at + 1..at + 4], &bits[..]);
            }
            assert_eq!((t.cell_faces[t.path_at + phi], t.cell_faces[t.path_at + phi + 1]), (a as u32, b as u32));
            total += b - a;
        }
        assert_eq!(t.path_ptr.len(), t.faces + 1);
        assert!(total > 0, "a walled wedge box has vertex paths");
    }

    #[test]
    fn cell_records_hold_the_inverses() {
        let (mesh, boundaries, t) = tables_of(Case::Hex);
        let lr = LeastSquares::new(&mesh, &boundaries.density_given()).expect("lsq");
        let lu = LeastSquares::new(&mesh, &boundaries.velocity_given()).expect("lsq");
        let fit = DifferenceFit::new(&mesh, &boundaries.pressure_given(), &boundaries.walls()).expect("fit");
        let c2 = fluid().sound_speed * fluid().sound_speed;
        for slot in 0..t.slots {
            let cell = t.layout.cell_of_slot()[slot];
            let rec = &t.cell_geo[6 * slot..6 * slot + 6];
            if cell == NO_CELL {
                assert!(rec.iter().all(|r| *r == [0.0; 4]), "padding slot {slot} is zero");
                continue;
            }
            let c = cell as usize;
            let v = mesh.volumes()[c];
            let (l, u, f) = (lr.inverse()[c], lu.inverse()[c], fit.inverse()[c]);
            let m = (4.0 / (c2 * t.constants.dt * t.constants.dt)) * v;
            assert_eq!(rec[0], [l[0][0], l[0][1], l[0][2], 1.0 / v]);
            assert_eq!(rec[1], [l[1][1], l[1][2], l[2][2], v]);
            assert_eq!(rec[2], [u[0][0], u[0][1], u[0][2], m]);
            assert_eq!(rec[3], [u[1][1], u[1][2], u[2][2], 0.0]);
            assert_eq!(rec[4], [f[0][0], f[0][1], f[0][2], 0.0]);
            assert_eq!(rec[5], [f[1][1], f[1][2], f[2][2], 0.0]);
        }
    }

    #[test]
    fn sweep_tables_are_the_matrix() {
        for case in ALL {
            let (mesh, boundaries, fluid, dt) = setup(case);
            let limits = Limits::default();
            let (lines, solve) = device_solve(&mesh, &boundaries, fluid.sound_speed, dt, TAU, &limits).expect("device solve");
            let layout = Layout::new(&mesh, &lines).expect("layout");
            let t = Tables::with_layout(&mesh, &boundaries, fluid, dt, &limits, &solve, layout.clone()).expect("tables");
            let x: Vec<f64> = (0..t.slots).map(|s| ((s * 37 % 101) as f64) / 101.0 - 0.5).collect();

            // Device: the sweep's residual terms, slot by slot.
            let lower = |s: usize| t.sweep_f[3 * s][1];
            let mut y_dev = vec![0.0; t.slots];
            for (s, y) in y_dev.iter_mut().enumerate() {
                if t.layout.cell_of_slot()[s] == NO_CELL {
                    continue;
                }
                let f = t.sweep_f[3 * s];
                let xs = x[s];
                let mut ax = f[0] * xs;
                if lower(s) != 0.0 {
                    ax += -lower(s) * (xs - x[s - LANES]);
                }
                if s + LANES < t.slots && lower(s + LANES) != 0.0 {
                    ax += -lower(s + LANES) * (xs - x[s + LANES]);
                }
                for l in 0..LATERALS {
                    let a = if l < 4 { t.sweep_f[3 * s + 1][l] } else { t.sweep_f[3 * s + 2][l - 4] };
                    ax += a * (xs - x[t.sweep_i[LATERALS * s + l] as usize]);
                }
                *y = ax;
            }

            // Reference: the solve's rows, in solve order.
            let rows: Vec<Row> = (0..solve.unknowns()).map(|j| solve.row(j).expect("row")).collect();
            let slot_of = |cell: usize| t.layout.slot_of_cell()[cell] as usize;
            let scale = y_dev.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            let mut worst = 0.0_f64;
            for (j, row) in rows.iter().enumerate() {
                let xj = x[slot_of(row.cell)];
                let mut y = row.fixed * xj;
                if row.lower != 0.0 {
                    y += -row.lower * (xj - x[slot_of(rows[j - 1].cell)]);
                }
                if let Some(next) = rows.get(j + 1).filter(|n| n.lower != 0.0) {
                    y += -next.lower * (xj - x[slot_of(next.cell)]);
                }
                for &(lat, a) in &row.laterals {
                    y += a * (xj - x[slot_of(rows[lat].cell)]);
                }
                worst = worst.max((y - y_dev[slot_of(row.cell)]).abs());
            }
            assert!(worst <= scale * 2f64.powi(-40), "matrix mismatch {worst} against scale {scale}");

            // Lower is set exactly at layers 1.. of each lane's length; lane lengths sum to the cells.
            let mut total = 0usize;
            for (g, chunk) in t.layout.chunks().iter().enumerate() {
                let rec = &t.line_tbl[CHUNK_WORDS * g..CHUNK_WORDS * (g + 1)];
                let (base, layers) = (chunk.base as usize, chunk.layers as usize);
                for lane in 0..chunk.lines as usize {
                    let len = rec[4 + lane] as usize;
                    total += len;
                    for i in 0..layers {
                        let s = base + i * LANES + lane;
                        assert_eq!(lower(s) != 0.0, (1..len).contains(&i), "lower at layer {i} of lane {lane}");
                    }
                }
            }
            assert_eq!(total, t.cells, "lane lengths sum to the cells");
        }
    }

    /// An inflow on X0 carries its profile value, its start-up's gust (flagged started) and the wall flag; the other
    /// boundary faces carry no gust.
    #[test]
    fn an_inflow_face_carries_its_velocity_its_gust_and_the_wall_flag() {
        let (mesh, _, fluid, dt) = setup(Case::Hex);
        let mut conditions = walls_and_outflow();
        let start = Start { ramp: 1.0, gust: [0.0, 0.1, 0.0] };
        conditions[4] = (X0, Condition::Inflow { velocity: Box::new(|_: [f64; 3]| [0.4, 0.0, 0.0]), start: Some(start) });
        let b = Boundaries::new(&mesh, conditions).expect("boundaries");
        let t = Tables::new(&mesh, &b, fluid, dt, &Limits::default()).expect("tables");
        let geometry = mesh.geometry();
        let gust_at = 3 * t.faces + t.boundary_faces;
        let mut inflow_faces = 0;
        let mut beta = 0;
        for phi in 0..t.faces {
            let f = t.layout.face_order()[phi] as usize;
            if geometry.neighbour()[f] != fieldcraft_fv::geometry::NO_CELL {
                continue;
            }
            if b.at_face(&mesh, f).is_some_and(|c| matches!(c, Condition::Inflow { .. })) {
                inflow_faces += 1;
                assert_eq!(t.face_geo[3 * t.faces + beta], [0.4, 0.0, 0.0, 0.0], "inflow record {beta}");
                assert_eq!(t.face_geo[gust_at + beta], [0.0, 0.1, 0.0, 1.0], "gust record {beta}");
            } else {
                assert_eq!(t.face_geo[gust_at + beta], [0.0; 4], "no gust on boundary face {beta}");
            }
            beta += 1;
        }
        assert_eq!(beta, t.boundary_faces);
        assert!(inflow_faces > 0, "X0 has boundary faces");
        assert_eq!(t.face_geo.len(), 3 * t.faces + 2 * t.boundary_faces);
        for slot in 0..t.slots {
            for (e0, e1) in entries(&t, slot) {
                if e0 & BOUNDARY == 0 || e0 & SELF != 0 {
                    continue;
                }
                let f = t.layout.face_order()[(e0 & !(NEIGH | SELF | BOUNDARY)) as usize] as usize;
                let flux = b.at_face(&mesh, f).is_some_and(Condition::prescribes_flux);
                assert_eq!(e1 & WALL != 0, flux, "boundary face {f} flux flag");
            }
        }
        assert_eq!(t.ramp, Some(1.0));
        assert_eq!(t.clock(2.0), [1.0, 0.0, 1.0, 0.0]);
    }

    #[test]
    fn refusals() {
        let (mesh, _, fluid, dt) = setup(Case::Hex);
        let mut port = walls_and_outflow();
        port[5] = (X1, Condition::Port);
        let b = Boundaries::new(&mesh, port).expect("boundaries");
        let err = Tables::new(&mesh, &b, fluid, dt, &Limits::default()).expect_err("port refused");
        assert!(err.to_string().starts_with("not supported yet"), "{err}");

        let (mesh, b, fluid, dt) = setup(Case::Hex);
        // The inputs are checked by the solver's own check (`fieldcraft_fv::step::check_inputs`), so its error.
        let err = Tables::new(&mesh, &b, fluid, 4.0 * dt, &Limits::default()).expect_err("dt past the limit");
        assert!(matches!(err, Error::Fv(FvError::Invalid(_))), "{err}");
        let negative = Fluid { density: -1.0, ..fluid };
        let err = Tables::new(&mesh, &b, negative, dt, &Limits::default()).expect_err("negative density");
        assert!(matches!(err, Error::Fv(FvError::Invalid(_))), "{err}");
    }

    /// A prepared solve is refused above the iteration limit, when its matrix is another time step's, and when the
    /// limits shorten its lines.
    #[test]
    fn a_prepared_solve_is_checked() {
        let (mesh, b, fluid, dt) = setup(Case::Hex);
        let limits = Limits::default();
        let (lines, solve) = device_solve(&mesh, &b, fluid.sound_speed, dt, TAU, &limits).expect("device solve");
        let layout = || Layout::new(&mesh, &lines).expect("layout");
        assert!(Tables::with_layout(&mesh, &b, fluid, dt, &limits, &solve, layout()).is_ok());
        let few = Limits { max_solve_iterations: 1, ..limits };
        let err = Tables::with_layout(&mesh, &b, fluid, dt, &few, &solve, layout()).expect_err("over the iteration limit");
        assert!(matches!(err, Error::Limit(_) | Error::Fv(FvError::Limit(_))), "{err}");
        let err = Tables::with_layout(&mesh, &b, fluid, 0.5 * dt, &limits, &solve, layout()).expect_err("another time step");
        assert!(matches!(err, Error::Invalid(_)), "{err}");
        let short = Limits { max_line_cells: 1, ..limits };
        assert!(Tables::with_layout(&mesh, &b, fluid, dt, &short, &solve, layout()).is_err(), "lines past the line limit");
    }

    /// In a box walled all round, the device trims its lines to the links the bound needs and keeps the CPU's ρ and
    /// Chebyshev count.
    #[test]
    fn the_device_trims_its_lines_and_keeps_the_count() {
        let mesh = mesh_of(ElementKind::Hex8, [1.0, 1.0, 1.0], [6, 6, 2], [false; 3], 0.0);
        let boundaries = Boundaries::new(&mesh, (0u16..6).map(|p| (p, Condition::wall([0.0; 3]))).collect()).expect("boundaries");
        // Mass 4V/(c²Δt²) = 0.25 per cell with V = 1/72 and c = 1.
        let (sound_speed, dt) = (1.0, (2.0f64 / 9.0).sqrt());
        let limits = Limits::default();
        let (walks, cpu) = for_zone(&mesh, &boundaries, sound_speed, dt, TAU, &limits).expect("zone");
        assert_eq!((walks.count(), walks.longest()), (36, 2), "the CPU keeps its walks");
        let (lines, device) = device_solve(&mesh, &boundaries, sound_speed, dt, TAU, &limits).expect("device solve");
        assert_eq!((lines.count(), lines.longest()), (16 + 2 * 20, 2));
        assert_eq!((device.rho(), device.iterations(), device.coefficients()), (cpu.rho(), cpu.iterations(), cpu.coefficients()));
    }

    #[test]
    fn a_state_round_trips() {
        let (mesh, boundaries, t) = tables_of(Case::Hex);
        let initial = |x: [f64; 3]| (1.0 + 0.1 * x[0], [0.2 * x[1], -0.1, 0.05 * x[2]]);
        let state = initial_state(&mesh, &boundaries, &initial).expect("state");
        let (cells, flux) = t.pack(&state).expect("pack");
        let cells32: Vec<[f32; 4]> = cells.iter().map(|v| v.map(|x| x as f32)).collect();
        let flux32: Vec<f32> = flux.iter().map(|&x| x as f32).collect();
        let back = t.unpack(&cells32, &flux32, state.time).expect("unpack");
        let rho_ref = t.constants.rho_ref;
        for c in 0..t.cells {
            assert_eq!(back.density[c], rho_ref + (state.density[c] - rho_ref) as f32 as f64, "density of cell {c}");
            let m = state.momentum[c];
            assert_eq!(back.momentum[c], [m[0] as f32 as f64, m[1] as f32 as f64, m[2] as f32 as f64], "momentum of cell {c}");
        }
        for (phi, &f) in t.layout.face_order().iter().enumerate() {
            assert_eq!(back.flux[f as usize], flux32[phi] as f64, "flux of face {f}");
        }
    }
}
