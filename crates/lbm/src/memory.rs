//! What a run needs in memory, worked out from its setup (or from the model alone, for a form
//! before the run) before anything is allocated, and the checks against the caps and the
//! machine's bound, whose refusals say what to change.
//!
//! The figures follow the arrays the solver allocates, per cell: the momentum populations
//! (19 doubles, and the same again for the streaming targets on the CPU), the cell flags, the
//! temperature lattice with heat (and each cell's eddy viscosity with a turbulence model too), each
//! cell's velocity for the finite-difference gradient with the hybrid collision or Vreman's model,
//! the output frames (single precision: velocity and pressure,
//! and temperature with heat, and the fill level with a free surface), the free surface's cell
//! kinds, masses and fill levels, and one frame's fields while it is written. Links at the box faces
//! are counted; links at obstacles depend on their surface and are not, so a run with obstacles
//! takes a little more (the tests state the margin).

use fieldcraft_model::{Collision, FaceCondition, FluidDomain, Model, Procedure};

use crate::backend::Choice;
use crate::flow::{Link, OpenCell};
use crate::lattice::Q;
use crate::setup::{Setup, fluid_step};
use crate::{Error, Limits, Result};

/// Bytes in a megabyte and a gigabyte, for messages.
const MEGABYTE: f64 = 1e6; // unit-factors: bytes of memory, not a physical quantity
const GIGABYTE: f64 = 1e9; // unit-factors: bytes of memory, not a physical quantity

/// Directions of the temperature lattice (D3Q7).
const QT: u64 = 7;
const F64: u64 = 8;
const F32: u64 = 4;

/// Per cell while a flow is prepared: its momentum populations, then its fluid flag, owner,
/// obstacle and open-cell marks.
const POPULATIONS: u64 = Q as u64 * F64;
const FLAGS: u64 = 1 + 4 + 1 + 1;
/// Per cell with heat: the temperature populations, the temperature and the velocity the scalar
/// equilibrium uses; with buoyancy also the cell's body force.
const HEAT: u64 = QT * F64 + F64 + 3 * F64;
const BUOYANCY: u64 = 3 * F64;
/// Per cell with heat and a turbulence model: the eddy viscosity the temperature lattice's
/// turbulent diffusivity comes from.
const EDDY_VISCOSITY: u64 = F64;
/// Per cell with the hybrid collision or Vreman's model: its velocity before the collision, for
/// the finite-difference gradient (on the GPU a device buffer of three f32, smaller than the
/// population buffer, so the check of that buffer covers it).
const GRADIENT_VELOCITY: u64 = 3 * F64;
/// Per cell with Van Driest's damping: its wall distance and the index of its wall cell (the
/// wall cells' own records are on the surface and not counted); with the wall model alone, the
/// index only ([`INDEX`]).
const WALL_DISTANCE: u64 = F64 + 4;
/// Per cell with the Spalart–Allmaras model: its field ([`crate::sa::BYTES_PER_CELL`]: ν̃, faces,
/// mask and scratch), wall distance and vorticity. The distance transform's working memory, while
/// the flow is prepared, is [`crate::distance::transform_bytes`] of the grid.
const SPALART_ALLMARAS: u64 = crate::sa::BYTES_PER_CELL + 2 * F64;
/// Per cell the GPU backend stages on the host for the Spalart–Allmaras model: the wall distance and the
/// initial ν̃ in single precision. The device's own buffers are not host memory and are not counted.
const DEVICE_SA_STAGING: u64 = 2 * F32;
/// Per cell with fans or porous zones, and with conducting obstacles: an index.
const INDEX: u64 = 4;
/// Per cell with a free surface: its kind, its mass and fill level, whether it is populated,
/// its conversion mark and its inlet mark; and in a frame and a readback, its fill level.
const SURFACE: u64 = 1 + 2 * F64 + 3;
const FRAME_FILL: u64 = F32;
const READBACK_FILL: u64 = F64;
/// Links per cell of a box face: the directions that cross it (5 of D3Q19).
const FACE_LINKS: u64 = 5;
/// Per cell of an output frame: velocity and pressure, and temperature with heat.
const FRAME: u64 = 4 * F32;
const FRAME_HEAT: u64 = F32;
/// Per cell of a frame being written: density and velocity in double precision (and the
/// temperature), and on the GPU the single-precision moments (and temperature populations) read
/// back first.
const READBACK: u64 = 4 * F64;
const READBACK_HEAT: u64 = F64;
const DEVICE_READBACK: u64 = 4 * F32;
const DEVICE_READBACK_HEAT: u64 = QT * F32;
/// Per cell of the result's solid flags, and of the GPU backend's host copy of them.
const RESULT: u64 = 1;
/// Per cell the GPU backend stages on the host while it uploads the flow: the flags twice and
/// one direction of populations.
const DEVICE_STAGING: u64 = 1 + 4 + F32;
/// Per cell the GPU backend stages with Van Driest's damping: the wall distance and the wall
/// cell's index in single precision, and their bytes as they go up.
const DEVICE_DAMPING: u64 = 2 * 2 * F32;
/// Per cell of the GPU backend's population buffer (one buffer, single precision).
pub const DEVICE_POPULATIONS: u64 = Q as u64 * F32;

/// Words per pressure cell staged by the GPU backend: 19 populations and a validity flag.
/// Convective cells use the same row for their smaller history/scratch state.
pub const DEVICE_OUTLET_WORDS: usize = 20;

/// Words in a GPU fan/porous header, appended to its flags buffer (lbm-gpu/zones.rs).
pub const DEVICE_ZONE_WORDS: usize = 20;
/// Lanes per parallel GPU workgroup. The device's tree reductions require a power of two.
pub const DEVICE_WORKGROUP_SIZE: u32 = 256;
const _: () = assert!(DEVICE_WORKGROUP_SIZE.is_power_of_two());

/// Per cell with fans or porous zones, in the GPU flags buffer: its zone, and at most one entry
/// in a fan's cell list (lbm-gpu/zones.rs).
const DEVICE_ZONE_CELL: u64 = 2 * F32;
/// Bound the padding of one fan's cell list by one workgroup.
const DEVICE_FAN_PADDING: u64 = DEVICE_WORKGROUP_SIZE as u64;

/// The fewest bytes a cell takes on the host (a GPU run of a flow without heat while it is
/// prepared): what bounds the cells a machine's memory can hold.
pub const MIN_BYTES_PER_CELL: u64 = POPULATIONS + FLAGS + DEVICE_STAGING;

/// What a run needs in memory, in bytes (host memory unless named otherwise).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Memory {
    pub backend: Choice,
    pub cells: u64,
    /// The frames the run keeps, the initial one included.
    pub frames: u64,
    /// While the flow is prepared and handed to its backend.
    pub setup: u64,
    /// The flow's state while it steps.
    pub state: u64,
    /// The output frames.
    pub frame_bytes: u64,
    /// One frame's fields while it is written.
    pub readback: u64,
    /// On the GPU: the population buffer, and the most one buffer may hold on the device (when
    /// the backend reports it).
    pub device: Option<DeviceBuffer>,
}

/// The GPU backend's population buffer against the device's limit on one buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DeviceBuffer {
    pub populations: u64,
    pub limit: Option<u64>,
}

/// What sizes a run's memory.
#[derive(Debug, Clone, Copy)]
struct Shape {
    cells: [u64; 3],
    frames: u64,
    heat: bool,
    buoyancy: bool,
    /// A turbulence model (an eddy viscosity), its wall damping and its wall model.
    turbulence: bool,
    damping: bool,
    /// The finite-difference velocity gradient (the hybrid collision, Vreman's model, the
    /// Spalart–Allmaras model).
    gradients: bool,
    /// The Spalart–Allmaras model's field.
    spalart_allmaras: bool,
    wall_model: bool,
    zones: bool,
    actuator_disks: bool,
    zone_data: u64,
    zone_count: u64,
    conducting: bool,
    open_faces: [bool; 6],
    inlets: bool,
    /// The cells of a characteristic outlet's face (each keeps its boundary state).
    characteristic_cells: u64,
    /// The cells of the absorbing layers.
    absorbing_cells: u64,
    surface: bool,
    baffle_bytes: u64,
    /// The momentum links at the thin walls, both sides.
    baffle_links: u64,
}

impl Shape {
    /// The shape of a run over `domain` keeping `frames` frames after the initial one, with or
    /// without a turbulence model, its wall damping and its wall model.
    fn new(
        domain: &FluidDomain,
        frames: u64,
        turbulence: bool,
        damping: bool,
        wall_model: bool,
        gradients: bool,
        trt: bool,
        spalart_allmaras: bool,
    ) -> Result<Shape> {
        let thermal = domain.thermal.as_ref();
        let cells = domain.cells()?;
        // Each thin wall's momentum links (five per side of each face of its plane, the most it has when it takes only
        // part of it) and name length.
        let baffles: Vec<(u64, u64)> = domain
            .baffles
            .iter()
            .map(|b| {
                let a = b.axis.index();
                let faces = cells[(a + 1) % 3].saturating_mul(cells[(a + 2) % 3]);
                (faces.saturating_mul(2 * FACE_LINKS), b.name.len() as u64)
            })
            .collect();
        Ok(Shape {
            cells,
            frames: frames.max(1) + 1,
            heat: thermal.is_some(),
            // The setup's buoyancy is −β g: nonzero with both.
            buoyancy: thermal.is_some_and(|t| t.gravity != [0.0; 3] && t.expansion.is_some_and(|b| b != 0.0)),
            turbulence,
            damping,
            wall_model,
            gradients,
            spalart_allmaras,
            zones: !domain.fans.is_empty() || !domain.porous.is_empty() || !domain.actuator_disks.is_empty(),
            actuator_disks: !domain.actuator_disks.is_empty(),
            zone_count: (domain.fans.len() + domain.porous.len() + domain.actuator_disks.len()) as u64,
            // Headers, curves, and per fan its table entry, its list's padding and its slots of
            // the partial sums.
            zone_data: ((domain.fans.len() + domain.porous.len() + domain.actuator_disks.len()) as u64 * DEVICE_ZONE_WORDS as u64
                + domain.fans.iter().map(|f| 2 * f.curve.len() as u64 + 2 + DEVICE_FAN_PADDING).sum::<u64>())
                * F32,
            conducting: thermal.is_some_and(|t| !t.solids.is_empty()),
            open_faces: fieldcraft_model::BoxFace::ALL.map(|f| is_open(domain.faces.get(f))),
            inlets: trt
                && domain.free_surface.is_none()
                && fieldcraft_model::BoxFace::ALL.iter().any(|face| matches!(domain.faces.get(*face), FaceCondition::Velocity { .. })),
            characteristic_cells: {
                let [nx, ny, nz] = domain.cells()?;
                domain
                    .characteristic_outlets()
                    .map(|(f, _)| [ny * nz, nx * nz, nx * ny].get(f.axis()).copied().unwrap_or(0))
                    .fold(0, u64::saturating_add)
            },
            absorbing_cells: {
                let [nx, ny, nz] = domain.cells()?;
                domain
                    .layers
                    .iter()
                    .map(|l| {
                        let face = [ny * nz, nx * nz, nx * ny].get(l.face.axis()).copied().unwrap_or(0);
                        face.saturating_mul((l.width / domain.spacing).round() as u64)
                    })
                    .fold(0, u64::saturating_add)
            },
            surface: domain.free_surface.is_some(),
            baffle_bytes: baffles
                .iter()
                .map(|(links, name)| {
                    // The links, plus group metadata and histories.
                    links
                        .saturating_mul(size_of::<Link>() as u64)
                        .saturating_add(1024 + 4 * name)
                        .saturating_add((frames + 1).saturating_mul(8 * F64))
                })
                .fold(0, u64::saturating_add),
            baffle_links: baffles.iter().map(|(links, _)| *links).fold(0, u64::saturating_add),
        })
    }
}

impl Memory {
    /// The memory of the run `setup` prepares on `backend`.
    pub fn of(setup: &Setup, backend: Choice) -> Result<Memory> {
        let shape = Shape::new(
            &setup.domain,
            u64::from(setup.frames).min(setup.steps),
            setup.turbulent(),
            setup.van_driest.is_some(),
            setup.wall_model.is_some(),
            setup.collision == Collision::Hrr || setup.vreman > 0.0 || setup.spalart_allmaras.is_some(),
            setup.collision == Collision::Trt,
            setup.spalart_allmaras.is_some(),
        )?;
        Ok(Memory::from_shape(&shape, backend))
    }

    /// The memory of fluid step `step` of `model` on `backend`, from the model alone (no
    /// obstacle is triangulated): what a form shows before the run. The same as [`Memory::of`]
    /// but for a step with fewer time steps than frames.
    pub fn estimate(model: &Model, step: Option<&str>, backend: Choice) -> Result<Memory> {
        let (s, domain) = fluid_step(model, step)?;
        let Procedure::Fluid { frames, turbulence, collision, .. } = &s.procedure else {
            return Err(Error::Invalid(format!("step `{}` is not a fluid step", s.name)));
        };
        let (damping, wall_model) = turbulence.map_or((false, false), |t| (t.van_driest().is_some(), t.wall_model().is_some()));
        let sa = matches!(turbulence, Some(fieldcraft_model::Turbulence::SpalartAllmaras { .. }));
        let gradients = *collision == Some(Collision::Hrr) || matches!(turbulence, Some(fieldcraft_model::Turbulence::Vreman { .. })) || sa;
        Ok(Memory::from_shape(
            &Shape::new(
                domain,
                u64::from(*frames),
                turbulence.is_some(),
                damping,
                wall_model,
                gradients,
                collision.unwrap_or_default() == Collision::Trt,
                sa,
            )?,
            backend,
        ))
    }

    fn from_shape(s: &Shape, backend: Choice) -> Memory {
        let [nx, ny, nz] = s.cells;
        let n = nx.saturating_mul(ny).saturating_mul(nz);
        let per_cell = |bytes: u64| n.saturating_mul(bytes);
        // The cells of each box face, and the links and open cells they hold.
        let face_cells = [ny * nz, ny * nz, nx * nz, nx * nz, nx * ny, nx * ny].map(|c| c.min(n));
        let boundary: u64 = face_cells
            .iter()
            .zip(s.open_faces)
            .map(|(c, open)| {
                c.saturating_mul(
                    FACE_LINKS * size_of::<Link>() as u64
                        + if open {
                            (size_of::<OpenCell>() + size_of::<[f64; crate::lattice::Q]>()) as u64
                                // Stencils, corrections/filter scratch and construction lookup.
                                + if s.inlets { (size_of::<crate::inlet::Stencil>() + size_of::<[f64; 3]>() + size_of::<(u32, u32)>()) as u64 } else { 0 }
                        } else { 0 },
                )
            })
            .fold(0, u64::saturating_add);
        // The CPU flow's shares of a batch of those links and the thin walls' in their groups'
        // forces, made on the first step.
        let links = face_cells.iter().map(|c| c.saturating_mul(FACE_LINKS)).fold(s.baffle_links, u64::saturating_add);
        let link_terms = links.min(crate::flow::LINK_BATCH as u64).saturating_mul(size_of::<[f64; 3]>() as u64);
        let mut flow = POPULATIONS + FLAGS;
        let mut targets = POPULATIONS;
        if s.heat {
            flow += HEAT;
            targets += QT * F64;
        }
        if s.buoyancy {
            flow += BUOYANCY;
        }
        if s.heat && s.turbulence {
            flow += EDDY_VISCOSITY;
        }
        if s.damping {
            flow += WALL_DISTANCE;
        } else if s.wall_model {
            flow += INDEX;
        }
        if s.spalart_allmaras {
            flow += SPALART_ALLMARAS;
        }
        if s.zones {
            // Both ownership per cell and the zones' lists of owned fluid cells.
            flow += 2 * INDEX;
        }
        if s.actuator_disks {
            // Per-cell body force density vector `[f64; 3]` (`zone_push`).
            flow += 3 * F64;
        }
        // The CPU's gradient velocities are allocated with the flow (none on the host for the GPU).
        let gradients = if s.gradients { GRADIENT_VELOCITY } else { 0 };
        if s.conducting {
            flow += INDEX;
        }
        if s.surface {
            flow += SURFACE;
        }
        let characteristic = s.characteristic_cells.saturating_mul(size_of::<crate::outlet::Characteristic>() as u64);
        let absorbing = s.absorbing_cells.saturating_mul(size_of::<crate::absorb::LayerCell>() as u64);
        let prepared =
            per_cell(flow).saturating_add(boundary).saturating_add(characteristic).saturating_add(absorbing).saturating_add(s.baffle_bytes);
        // The wall distance is the last thing the flow builds: its transform's passes sit on top
        // of the prepared flow, and are gone before the steps.
        let transform = if s.spalart_allmaras { crate::distance::transform_bytes(s.cells) } else { 0 };
        // Count every open face conservatively (edges may occur more than once). The pressure
        // rows and their upload bytes coexist on the host while the device buffers are created.
        // With TRT inlet reconstruction, velocity cells take a row as well: counted here too.
        let open_cells = face_cells.iter().zip(s.open_faces).filter(|(_, open)| *open).fold(0u64, |sum, (cells, _)| sum.saturating_add(*cells));
        let outlet_staging = open_cells.saturating_mul(2 * DEVICE_OUTLET_WORDS as u64 * F32);
        let zone_cells = if s.zones { per_cell(DEVICE_ZONE_CELL) } else { 0 };
        // The inlet stencils appended to the open-cell words, including upload copies.
        let inlet_staging = if s.inlets { open_cells.saturating_mul(3 * size_of::<crate::inlet::Stencil>() as u64) } else { 0 };
        let (setup, state, readback) = match backend {
            // The CPU flow allocates its streaming targets on the first step and keeps
            // everything to the end.
            Choice::Cpu => {
                let state = prepared.saturating_add(per_cell(targets + gradients)).saturating_add(per_cell(RESULT)).saturating_add(link_terms);
                (
                    state.max(prepared.saturating_add(transform)),
                    state,
                    per_cell(READBACK + if s.heat { READBACK_HEAT } else { 0 } + if s.surface { READBACK_FILL } else { 0 }),
                )
            }
            // The device backend copies the flow up, and the flow is dropped before the steps.
            Choice::Device => (
                prepared
                    .saturating_add(transform)
                    .saturating_add(outlet_staging)
                    .saturating_add(per_cell(
                        DEVICE_STAGING + if s.damping { DEVICE_DAMPING } else { 0 } + if s.spalart_allmaras { DEVICE_SA_STAGING } else { 0 },
                    ))
                    .saturating_add(inlet_staging)
                    .saturating_add(s.zone_data.saturating_add(zone_cells).saturating_mul(3)),
                per_cell(2 * RESULT).saturating_add(s.zone_data).saturating_add(zone_cells),
                per_cell(READBACK + DEVICE_READBACK + if s.heat { READBACK_HEAT + DEVICE_READBACK_HEAT } else { 0 })
                    .saturating_add(s.zone_count.saturating_mul(4 * F32)),
            ),
        };
        let device = (backend == Choice::Device)
            .then(|| DeviceBuffer { populations: per_cell(DEVICE_POPULATIONS), limit: crate::backend::device_buffer_limit() });
        Memory {
            backend,
            cells: n,
            frames: s.frames,
            setup,
            state: state.saturating_add((crate::validity::MAX_SAMPLES * size_of::<crate::validity::Sample>()) as u64),
            frame_bytes: per_cell(FRAME + if s.heat { FRAME_HEAT } else { 0 } + if s.surface { FRAME_FILL } else { 0 }).saturating_mul(s.frames),
            readback,
            device,
        }
    }

    /// The most the run holds at once.
    pub fn total(&self) -> u64 {
        self.setup.max(self.state.saturating_add(self.frame_bytes).saturating_add(self.readback))
    }

    /// What the flow holds at its largest (while it is prepared or while it steps).
    pub fn flow_bytes(&self) -> u64 {
        self.state.max(self.setup)
    }

    /// The most frames (the initial one included) `bytes` hold.
    fn frames_in(&self, bytes: u64) -> u64 {
        bytes / (self.frame_bytes / self.frames.max(1)).max(1)
    }

    /// What the frames may take beside the flow within the machine's bound.
    fn frame_room(&self, limits: &Limits) -> u64 {
        limits.max_memory.saturating_sub(self.state.saturating_add(self.readback))
    }

    /// The most frames (the initial one included) that fit `limits`: the frame cap and, with a
    /// cap raised above its default, the machine's bound.
    pub fn frames_that_fit(&self, limits: &Limits) -> u64 {
        let mut fit = self.frames_in(limits.max_frame_bytes);
        if limits.raised() {
            fit = fit.min(self.frames_in(self.frame_room(limits)));
        }
        fit
    }

    /// Check the run against `limits`, before anything is allocated: the GPU's buffer, the frame
    /// cap and, when a cap is raised above its default, the machine's bound. Each refusal says
    /// what to change.
    pub fn check(&self, limits: &Limits) -> Result<()> {
        if let Some(DeviceBuffer { populations, limit: Some(limit) }) = self.device
            && populations > limit
        {
            return Err(Error::Limit(format!(
                "{} cells need {} of populations in one GPU buffer; this GPU allows {} per buffer, which holds {} cells: coarsen the spacing",
                self.cells,
                megabytes(populations),
                megabytes(limit),
                limit / DEVICE_POPULATIONS
            )));
        }
        self.check_frames(limits)?;
        if limits.raised() && self.total() > limits.max_memory {
            return Err(Error::Limit(format!(
                "the run needs {} ({} of flow state, {} for {} frames), above this machine's bound of {} for runs with raised caps: {}",
                megabytes(self.total()),
                megabytes(self.flow_bytes()),
                megabytes(self.frame_bytes),
                self.frames,
                megabytes(limits.max_memory),
                fewer_frames(self.frames_that_fit(limits))
            )));
        }
        Ok(())
    }

    /// Check the frames against the frame cap.
    pub fn check_frames(&self, limits: &Limits) -> Result<()> {
        if self.frame_bytes > limits.max_frame_bytes {
            // What the frames of this run may take on this machine, beside its flow.
            let room = self.frame_room(limits).clamp(Limits::MAX_FRAME_BYTES, limits.max_frame_ceiling());
            let raise = limits.raise("max_frame_bytes", self.frame_bytes, room);
            return Err(Error::Limit(format!(
                "{} frames of {} cells need {}, above the cap of {}: {}{raise}",
                self.frames,
                self.cells,
                megabytes(self.frame_bytes),
                megabytes(limits.max_frame_bytes),
                fewer_frames(self.frames_that_fit(limits))
            )));
        }
        Ok(())
    }
}

/// What to say when only `fit` frames (the initial one included) fit.
fn fewer_frames(fit: u64) -> String {
    if fit >= 2 {
        format!("{fit} frames fit: set the step's `frames` to at most {}", fit - 1)
    } else {
        "not even two frames fit: coarsen the spacing".into()
    }
}

/// Bytes for a message: megabytes below 10 GB, gigabytes above.
pub fn megabytes(bytes: u64) -> String {
    let b = bytes as f64;
    if b < 10.0 * GIGABYTE { format!("{:.0} MB", b / MEGABYTE) } else { format!("{:.1} GB", b / GIGABYTE) }
}

/// Whether a box face is an inlet or an outlet.
pub(crate) fn is_open(face: &FaceCondition) -> bool {
    matches!(face, FaceCondition::Velocity { .. } | FaceCondition::Pressure { .. })
}
