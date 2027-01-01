//! What the results display shows ([`ResultsView`], set by the `results.*` commands) and the
//! nodal values it draws: displacements, mode shapes, explicit field frames and stress fields,
//! read from a solved step's [`StepResult`]; a fluid step's cell fields are drawn by
//! [`crate::flow`]. An explicit frame's one-point element stresses are
//! averaged to the nodes (unweighted, like the implicit solver's nodal stresses).
//!
//! The view is session state, like the camera: changing it is not an edit, so it is neither
//! journalled nor undone, and it does not change the session revision. A result kept from an
//! earlier revision is still shown, marked stale ([`Session::latest_result`]).

use fieldcraft_explicit::{ExplicitResult, Frame};
use fieldcraft_model::Model;
use fieldcraft_model::units::DisplaySystem;
pub use fieldcraft_model::units::Quantity;
use fieldcraft_render::DisplayMesh;
use fieldcraft_solver::{
    BucklingResult, CavityResult, DrivenResult, FrequencyResult, HarmonicResult, HeatResult, MagnetostaticResult, Mode, StaticResult,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::{EngineError, Result, Session, StepResult};

/// Loads and reactions balance when they differ by less than this fraction of the largest.
pub use fieldcraft_fv::result::StopReason;
pub use fieldcraft_lbm::{ComponentCheck, FluidResult, Peak};
pub use fieldcraft_solver::system::BALANCE_TOLERANCE;

/// The largest deformation scale factor.
pub const MAX_DEFORMATION_SCALE: f64 = 1e12; // unit-factors: a cap on a scale factor

pub mod electromagnetic;
pub use electromagnetic::{ElectricField, MagneticField};

pub mod harmonic;
pub use harmonic::HarmonicField;

#[cfg(test)]
mod grid_tests;

impl From<Field> for &'static str {
    fn from(f: Field) -> &'static str {
        f.id()
    }
}

impl TryFrom<String> for Field {
    type Error = String;
    fn try_from(id: String) -> std::result::Result<Field, String> {
        Field::parse(&id).ok_or_else(|| format!("unknown results field `{id}`"))
    }
}

/// A result by its procedure.
pub enum Kind<'a> {
    Static(&'a StaticResult),
    Frequency(&'a FrequencyResult),
    /// A buckling step's load factors (the modes' eigenvalues) and mode shapes.
    Buckling(&'a BucklingResult),
    Explicit(&'a ExplicitResult),
    /// Per cell, not per node: drawn by [`crate::flow`].
    Fluid(&'a fieldcraft_lbm::FluidResult),
    /// Per cell of the model's mesh.
    FluidFv(&'a fieldcraft_fv::result::FvResult),
    Heat(&'a HeatResult),
    /// An electromagnetic cavity's modes: their electric fields at the nodes.
    Cavity(&'a CavityResult),
    /// A harmonic step's response, a frame per frequency: the displacement fields are its real
    /// part, [`HarmonicField`] its amplitude, phase and imaginary part.
    Harmonic(&'a HarmonicResult),
    /// Linear 2D magnetostatics: nodal \(A_z\) and \(\mathbf{B}\).
    Magnetostatic(&'a MagnetostaticResult),
    /// A driven electromagnetic step: its ports' S-matrix and its far field per frequency, no
    /// nodal field (`results.sparameters`, `results.far_field`).
    Driven(&'a DrivenResult),
}

/// What a frequency result and a buckling result share: the modes' shapes at the nodes.
#[derive(Clone, Copy)]
pub struct Modal<'a> {
    pub nodes: &'a [u32],
    pub modes: &'a [Mode],
    /// Whether the modes' eigenvalues are buckling load factors (not λ = ω²).
    pub buckling: bool,
}

impl<'a> Kind<'a> {
    /// Whether it is a fluid flow (lattice or finite-volume): fields per cell, no displacements.
    pub fn is_flow(&self) -> bool {
        matches!(self, Kind::Fluid(_) | Kind::FluidFv(_))
    }

    /// Whether Animate has something to play: a proportional or modal shape to scale, or two or more frames. A steady
    /// state (one frame), a temperature field, a cavity or a magnetostatic field has none.
    pub fn animates(&self) -> bool {
        match self {
            Kind::Static(r) => r.nonlinear.as_ref().is_none_or(|h| h.frames.len() > 1),
            Kind::Frequency(_) | Kind::Buckling(_) | Kind::Harmonic(_) => true,
            Kind::Explicit(e) => e.frames.len() > 1,
            Kind::Fluid(f) => f.frames.len() > 1,
            Kind::FluidFv(f) => f.frames.len() > 1,
            Kind::Heat(_) | Kind::Cavity(_) | Kind::Magnetostatic(_) | Kind::Driven(_) => false,
        }
    }

    /// Whether its nodes move: [`displacements`] has a shape for it.
    pub fn has_displacements(&self) -> bool {
        matches!(self, Kind::Static(_) | Kind::Frequency(_) | Kind::Buckling(_) | Kind::Explicit(_) | Kind::Harmonic(_))
    }

    /// How many modes it has (frequency, buckling and cavity steps, a mode picked from 1); `None`
    /// for a result of frames or of one state.
    pub fn modes(&self) -> Option<usize> {
        match self {
            Kind::Frequency(f) => Some(f.modes.len()),
            Kind::Buckling(b) => Some(b.modes.len()),
            Kind::Cavity(c) => Some(c.modes.len()),
            Kind::Static(_)
            | Kind::Explicit(_)
            | Kind::Fluid(_)
            | Kind::FluidFv(_)
            | Kind::Heat(_)
            | Kind::Harmonic(_)
            | Kind::Magnetostatic(_)
            | Kind::Driven(_) => None,
        }
    }

    /// The mode shapes of a frequency or buckling result.
    pub fn modal(&self) -> Option<Modal<'a>> {
        match *self {
            Kind::Frequency(f) => Some(Modal { nodes: &f.nodes, modes: &f.modes, buckling: false }),
            Kind::Buckling(b) => Some(Modal { nodes: &b.nodes, modes: &b.modes, buckling: true }),
            Kind::Static(_)
            | Kind::Explicit(_)
            | Kind::Fluid(_)
            | Kind::FluidFv(_)
            | Kind::Heat(_)
            | Kind::Cavity(_)
            | Kind::Harmonic(_)
            | Kind::Magnetostatic(_)
            | Kind::Driven(_) => None,
        }
    }
}

impl StepResult {
    pub fn kind(&self) -> Kind<'_> {
        match self {
            StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)) => Kind::Static(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Frequency(r)) => Kind::Frequency(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Buckling(r)) => Kind::Buckling(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Heat(r)) => Kind::Heat(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Cavity(r)) => Kind::Cavity(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Harmonic(r)) => Kind::Harmonic(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Magnetostatic(r)) => Kind::Magnetostatic(r),
            StepResult::Implicit(fieldcraft_solver::StepResult::Driven(r)) => Kind::Driven(r),
            StepResult::Explicit(r) => Kind::Explicit(r),
            StepResult::Fluid(r) => Kind::Fluid(r),
            // A static result like any other to the display: its nodes are points of a surface.
            StepResult::Grid(r) => Kind::Static(&r.result),
            StepResult::FluidFv(r) => Kind::FluidFv(r),
        }
    }

    /// The result of a grid solve (`solve.static.grid`), kept on the body's surface.
    pub fn grid(&self) -> Option<&GridResult> {
        match self {
            StepResult::Grid(r) => Some(r),
            StepResult::Implicit(_) | StepResult::Explicit(_) | StepResult::Fluid(_) | StepResult::FluidFv(_) => None,
        }
    }

    /// Whether `s` shows what the result is drawn on. A grid solve's result is drawn on its
    /// bodies, so it has nothing to draw while every one of them is hidden; the model is drawn
    /// instead.
    pub fn drawn_in(&self, s: &Session) -> bool {
        self.grid().is_none_or(|g| g.bodies.iter().any(|b| s.shows(fieldcraft_io::ItemKind::Body, b)))
    }

    /// What the result is drawn on when that is not the model's mesh: the surface a grid
    /// solve's result is sampled on, in place of its bodies. `base` is the session's display and
    /// `bodies` names its first surfaces in order (the design's bodies; imported surfaces may
    /// follow, named or not). Every other surface of `base` stays beside the result as its
    /// geometry, as bodies without elements stay beside a mesh. The model's mesh is not drawn
    /// with this result, so a body with elements is drawn as its geometry too. The sampled
    /// surface of a body of the result that is not `shown` is left out, as the body is, its
    /// points with it: the range of a contour and the framing follow what is drawn.
    pub fn own_display(&self, base: &DisplayMesh, bodies: &[&str], shown: impl Fn(&str) -> bool) -> Option<DisplayMesh> {
        let g = self.grid()?;
        let mut d = g.display.clone();
        let keep: Vec<bool> = g.bodies.iter().map(|b| shown(b)).collect();
        if keep.contains(&false) {
            // A triangle or a line is of the body of its first point, as all its points are.
            let kept = |label: u32| g.face_of(label).is_none_or(|face| keep.get(face.body).copied().unwrap_or(true));
            d.tris.retain(|t| kept(t.nodes[0]));
            d.edges.retain(|e| kept(e.nodes[0]));
            d.nodes.retain(|n| kept(n.label));
            d.bounds = fieldcraft_render::Aabb3::EMPTY;
            for p in d.tris.iter().flat_map(|t| t.p) {
                d.bounds.add(p);
            }
        }
        d.update_mesh_bounds();
        d.node_bounds = fieldcraft_render::Aabb3::EMPTY;
        for n in &d.nodes {
            d.node_bounds.add(n.p);
        }
        (d.bodies, d.colors) = (base.bodies, base.colors.clone());
        d.meshed = (0..base.bodies as usize).map(|k| bodies.get(k).is_some_and(|b| g.bodies.iter().any(|own| own == b))).collect();
        d.surface_bounds = (0..)
            .zip(&base.surface_bounds)
            .map(|(body, &bounds)| if d.is_context(body) { bounds } else { fieldcraft_render::Aabb3::EMPTY })
            .collect();
        d.surface_tris = base.surface_tris.iter().filter(|t| d.is_context(t.body)).copied().collect();
        let edges = base.surface_edges.iter().zip(&base.surface_edge_bodies).filter(|(_, b)| d.is_context(**b));
        (d.surface_edges, d.surface_edge_bodies) = edges.map(|(e, b)| (*e, *b)).unzip();
        for p in d.surface_tris.iter().flat_map(|t| t.p) {
            d.bounds.add(p);
        }
        Some(d)
    }

    /// Refuse a result that is not on the model's mesh, for `what`: a command that reads values
    /// at the mesh's nodes and elements.
    pub fn on_mesh(&self, what: &str) -> Result<()> {
        if let Kind::Driven(_) = self.kind() {
            return Err(no_nodal_field(self.step()));
        }
        match self.grid() {
            Some(g) => Err(EngineError::Params(format!(
                "step `{}` was solved on a grid (solve.static.grid): its result is kept on the surface of {}, with no mesh, and {what} reads a result on a mesh (solve.static)",
                short(self.step()),
                g.named()
            ))),
            None => Ok(()),
        }
    }
}

use fieldcraft_model::bodies_named;
pub(crate) use fieldcraft_model::short;

/// The refusal for what reads a nodal field from a driven step, which holds none.
pub(crate) fn no_nodal_field(step: &str) -> EngineError {
    EngineError::Params(format!(
        "step `{}` is a driven step: it holds no nodal field; read results.sparameters, results.port_modes or results.far_field",
        short(step)
    ))
}

/// The first label of the points a grid result is sampled at: above every label a mesh can
/// have ([`fieldcraft_model::MAX_LABEL`]), so a value kept on a body's surface is never read
/// as a mesh node's.
pub const GRID_LABELS: u32 = fieldcraft_model::MAX_LABEL + 1;

/// The reaction of one supported face of a grid solve.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceReaction {
    /// The body the face is of.
    pub body: String,
    /// The face's name in the body.
    pub face: String,
    /// The force the support exerts on the body.
    pub force: [f64; 3],
}

/// The design a result was solved on, by identity. The design is shared, so the session's is
/// the same one until a command replaces it: a defeature, a partition, a face merge or split,
/// another design opened, or an edit replayed from the start, which builds it again; undo
/// brings the one before back. Mesh results do not need it, since they are solved on the mesh,
/// which those edits leave as it is. The pointer is weak, which keeps the design's address from
/// being reused while it is held.
#[derive(Clone, Debug, Default)]
pub struct DesignStamp(Option<std::sync::Weak<fieldcraft_geometry::Design>>);

impl DesignStamp {
    pub fn of(design: Option<&std::sync::Arc<fieldcraft_geometry::Design>>) -> DesignStamp {
        DesignStamp(design.map(std::sync::Arc::downgrade))
    }

    /// Whether `design` is the one stamped (no design is no design).
    pub fn is(&self, design: Option<&std::sync::Arc<fieldcraft_geometry::Design>>) -> bool {
        match (&self.0, design) {
            (Some(weak), Some(design)) => std::ptr::eq(weak.as_ptr(), std::sync::Arc::as_ptr(design)),
            (None, None) => true,
            _ => false,
        }
    }
}

impl PartialEq for DesignStamp {
    fn eq(&self, other: &DesignStamp) -> bool {
        match (&self.0, &other.0) {
            (Some(a), Some(b)) => a.ptr_eq(b),
            (None, None) => true,
            _ => false,
        }
    }
}

/// A static step solved on a grid for one body or several (`solve.static.grid`): the
/// displacement and the stress read from the cells' polynomials at points of the bodies'
/// triangulated surfaces.
///
/// [`Self::result`] is a [`StaticResult`] whose nodes are those points, labelled
/// [`GRID_LABELS`], [`GRID_LABELS`] + 1, … in order as the nodes of [`Self::display`] are
/// ([`Self::index`]), so the results display reads it as
/// it reads a mesh solve's and draws it on [`Self::display`] in place of the model's mesh. A
/// point in no cell that holds material has no value (NaN). Its reactions are per supported
/// face, not per point. What reads a result through the mesh's elements refuses it
/// ([`StepResult::on_mesh`]), and files do not keep it.
#[derive(Debug, Clone, PartialEq)]
pub struct GridResult {
    /// The design it was solved on: the result is current only while the session's is that one.
    pub design: DesignStamp,
    /// The bodies solved, in the order of the solve.
    pub bodies: Vec<String>,
    /// The values at the sampled points.
    pub result: StaticResult,
    /// The sampled surfaces as drawn: their triangles with their points' labels, the points as
    /// nodes, and the sides where two faces of a body meet as feature lines.
    pub display: DisplayMesh,
    /// The face (its index in [`Self::faces`]) of every point, in the order of the points: that
    /// of the first triangle that has it (a point on an edge between faces lies on several).
    pub point_face: Vec<Option<u32>>,
    /// The faces of the bodies.
    pub faces: Vec<GridFace>,
    /// The reaction of every supported face.
    pub reactions: Vec<FaceReaction>,
}

impl GridResult {
    /// Where the values of point `label` are in [`Self::result`]'s lists.
    pub fn index(&self, label: u32) -> Option<usize> {
        let i = usize::try_from(label.checked_sub(GRID_LABELS)?).ok()?;
        (i < self.result.nodes.len()).then_some(i)
    }

    /// The face point `label` lies on.
    pub fn face_of(&self, label: u32) -> Option<&GridFace> {
        let face = (*self.point_face.get(self.index(label)?)?)?;
        self.faces.get(face as usize)
    }

    /// The name of the body point `label` lies on.
    pub fn body_of(&self, label: u32) -> Option<&str> {
        self.bodies.get(self.face_of(label)?.body).map(String::as_str)
    }

    /// The bodies, for a message: "body `A`" or "bodies `A`, `B`".
    pub fn named(&self) -> String {
        bodies_named(self.bodies.iter().map(String::as_str))
    }
}

/// A face of a body a grid result is kept on.
#[derive(Debug, Clone, PartialEq)]
pub struct GridFace {
    /// The body (its index in [`GridResult::bodies`]).
    pub body: usize,
    /// The face's name in the body.
    pub name: String,
}

/// Which part of a result is shown: the mode (from 1, frequency steps) and the field frame
/// (explicit steps, or a harmonic step's frequency; `None` is the last).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pick {
    pub mode: usize,
    pub frame: Option<usize>,
}

/// The temperature frame of a heat result `pick` asks for.
pub fn heat_frame(r: &HeatResult, pick: Pick) -> Result<(f64, &[f64])> {
    let last = r.frames.len().checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{}` has no temperatures", r.step)))?;
    let k = pick.frame.unwrap_or(last);
    match (r.times.get(k), r.frames.get(k)) {
        (Some(t), Some(f)) => Ok((*t, f)),
        _ => Err(EngineError::Params(format!("step `{}` has frames 0 to {last}; there is no frame {k}", r.step))),
    }
}

/// The field frame of an explicit result `pick` asks for.
pub fn frame(r: &ExplicitResult, pick: Pick) -> Result<&Frame> {
    let last = r.frames.len().checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{}` has no field frames", r.step)))?;
    let k = pick.frame.unwrap_or(last);
    r.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has frames 0 to {last}; there is no frame {k}", r.step)))
}

/// A nodal quantity drawn as contours, written by its [`Field::id`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(into = "&'static str", try_from = "String")]
pub enum Field {
    /// Displacement magnitude (a mode's shape magnitude for a frequency step).
    Displacement,
    DisplacementX,
    DisplacementY,
    DisplacementZ,
    /// Velocity magnitude (explicit steps; per cell in fluid steps).
    Velocity,
    /// A velocity component (finite-volume steps).
    VelocityX,
    VelocityY,
    VelocityZ,
    /// The vorticity of a finite-volume step: along the normal of a one-cell-deep mesh, else its magnitude.
    Vorticity,
    /// Gauge pressure (per cell, fluid steps).
    Pressure,
    VonMises,
    SafetyFactor,
    MaxPrincipal,
    MidPrincipal,
    MinPrincipal,
    StressXx,
    StressYy,
    StressZz,
    StressXy,
    StressXz,
    StressYz,
    /// Temperature (heat transfer and coupled steps).
    Temperature,
    /// Heat flux magnitude (heat transfer steps, at the end of the step).
    HeatFlux,
    /// Signed fluid heat received by an obstacle face per geometric area.
    WallHeatFlux,
    /// Contact pressure (nonlinear static steps with contact: 0 off the contacts' secondary
    /// surfaces).
    ContactPressure,
    /// The normalised contact gap of the secondary surfaces' nodes (negative: penetration).
    ContactGap,
    /// Contact status of the secondary surfaces' nodes: 0 open, 1 closed (frictionless) or
    /// sticking, 2 slipping.
    ContactStatus,
    /// The magnitude of the friction's shear traction (0 off the secondary surfaces).
    ContactShear,
    /// A cavity mode's electric field ([`electromagnetic`]).
    Electric(ElectricField),
    /// A harmonic step's amplitude, phase or imaginary displacement ([`harmonic`]).
    Harmonic(HarmonicField),
    /// A magnetostatic \(A_z\) or \(\mathbf{B}\) ([`electromagnetic::MagneticField`]).
    Magnetic(MagneticField),
    /// The magnitude of the frictional slip over the last increment (secondary surfaces' nodes).
    ContactSlip,
    /// The equivalent plastic strain (nonlinear static steps with a plastic material, averaged at
    /// the nodes over the plastic elements; explicit frames, averaged over the elements).
    PlasticStrain,
    /// log₁₀ of the fatigue life: cycles of a constant amplitude loading, blocks of a history
    /// (linear static steps with a fatigue assessment, [`crate::fatigue`]); infinite below the
    /// endurance limit.
    FatigueLogLife,
    /// Palmgren–Miner fatigue damage of one cycle, or one block of a history.
    FatigueDamage,
    /// The fatigue safety factor against the endurance limit.
    FatigueSafetyFactor,
}

impl Field {
    pub const ALL: [Field; 52] = [
        Field::Displacement,
        Field::DisplacementX,
        Field::DisplacementY,
        Field::DisplacementZ,
        Field::Velocity,
        Field::VelocityX,
        Field::VelocityY,
        Field::VelocityZ,
        Field::Vorticity,
        Field::Pressure,
        Field::VonMises,
        Field::SafetyFactor,
        Field::MaxPrincipal,
        Field::MidPrincipal,
        Field::MinPrincipal,
        Field::StressXx,
        Field::StressYy,
        Field::StressZz,
        Field::StressXy,
        Field::StressXz,
        Field::StressYz,
        Field::PlasticStrain,
        Field::Temperature,
        Field::HeatFlux,
        Field::WallHeatFlux,
        Field::ContactPressure,
        Field::ContactGap,
        Field::ContactStatus,
        Field::ContactShear,
        Field::ContactSlip,
        Field::Electric(ElectricField::Magnitude),
        Field::Electric(ElectricField::X),
        Field::Electric(ElectricField::Y),
        Field::Electric(ElectricField::Z),
        Field::Harmonic(HarmonicField::Amplitude),
        Field::Harmonic(HarmonicField::AmplitudeX),
        Field::Harmonic(HarmonicField::AmplitudeY),
        Field::Harmonic(HarmonicField::AmplitudeZ),
        Field::Harmonic(HarmonicField::PhaseX),
        Field::Harmonic(HarmonicField::PhaseY),
        Field::Harmonic(HarmonicField::PhaseZ),
        Field::Harmonic(HarmonicField::ImaginaryX),
        Field::Harmonic(HarmonicField::ImaginaryY),
        Field::Harmonic(HarmonicField::ImaginaryZ),
        Field::Magnetic(MagneticField::Potential),
        Field::Magnetic(MagneticField::Magnitude),
        Field::Magnetic(MagneticField::X),
        Field::Magnetic(MagneticField::Y),
        Field::Magnetic(MagneticField::Z),
        Field::FatigueLogLife,
        Field::FatigueDamage,
        Field::FatigueSafetyFactor,
    ];

    /// The id commands take (`von_mises`…).
    pub fn id(self) -> &'static str {
        match self {
            Field::Displacement => "displacement",
            Field::DisplacementX => "displacement_x",
            Field::DisplacementY => "displacement_y",
            Field::DisplacementZ => "displacement_z",
            Field::Velocity => "velocity",
            Field::VelocityX => "velocity_x",
            Field::VelocityY => "velocity_y",
            Field::VelocityZ => "velocity_z",
            Field::Vorticity => "vorticity",
            Field::Pressure => "pressure",
            Field::VonMises => "von_mises",
            Field::SafetyFactor => "safety_factor",
            Field::MaxPrincipal => "max_principal",
            Field::MidPrincipal => "mid_principal",
            Field::MinPrincipal => "min_principal",
            Field::StressXx => "stress_xx",
            Field::StressYy => "stress_yy",
            Field::StressZz => "stress_zz",
            Field::StressXy => "stress_xy",
            Field::StressXz => "stress_xz",
            Field::StressYz => "stress_yz",
            Field::PlasticStrain => "equivalent_plastic_strain",
            Field::Temperature => "temperature",
            Field::HeatFlux => "heat_flux",
            Field::WallHeatFlux => "wall_heat_flux",
            Field::ContactPressure => "contact_pressure",
            Field::ContactGap => "contact_gap",
            Field::ContactStatus => "contact_status",
            Field::ContactShear => "contact_shear",
            Field::ContactSlip => "contact_slip",
            Field::Electric(e) => e.id(),
            Field::Harmonic(h) => h.id(),
            Field::Magnetic(m) => m.id(),
            Field::FatigueLogLife => "fatigue_log_life",
            Field::FatigueDamage => "fatigue_damage",
            Field::FatigueSafetyFactor => "fatigue_safety_factor",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Field::Displacement => "Displacement magnitude",
            Field::DisplacementX => "Displacement X",
            Field::DisplacementY => "Displacement Y",
            Field::DisplacementZ => "Displacement Z",
            Field::Velocity => "Velocity magnitude",
            Field::VelocityX => "Velocity X",
            Field::VelocityY => "Velocity Y",
            Field::VelocityZ => "Velocity Z",
            Field::Vorticity => "Vorticity",
            Field::Pressure => "Pressure (gauge)",
            Field::VonMises => "Von Mises stress",
            Field::SafetyFactor => "Factor of safety (von Mises)",
            Field::MaxPrincipal => "Max. principal stress",
            Field::MidPrincipal => "Mid. principal stress",
            Field::MinPrincipal => "Min. principal stress",
            Field::StressXx => "Stress XX",
            Field::StressYy => "Stress YY",
            Field::StressZz => "Stress ZZ",
            Field::StressXy => "Stress XY",
            Field::StressXz => "Stress XZ",
            Field::StressYz => "Stress YZ",
            Field::PlasticStrain => "Equivalent plastic strain",
            Field::Temperature => "Temperature",
            Field::HeatFlux => "Heat flux magnitude",
            Field::WallHeatFlux => "Wall heat flux (into wall)",
            Field::ContactPressure => "Contact pressure",
            Field::ContactGap => "Contact gap",
            Field::ContactStatus => "Contact status (0 open, 1 closed or stick, 2 slip)",
            Field::ContactShear => "Contact shear traction",
            Field::ContactSlip => "Contact slip",
            Field::Electric(e) => e.label(),
            Field::Harmonic(h) => h.label(),
            Field::Magnetic(m) => m.label(),
            Field::FatigueLogLife => "Fatigue life, log10 of cycles (blocks of a repeating history)",
            Field::FatigueDamage => "Fatigue damage per cycle (per block of a history)",
            Field::FatigueSafetyFactor => "Fatigue safety factor against the endurance limit",
        }
    }

    /// What it measures; `None` for a code (a contact status) or a pure number (the fatigue
    /// fields: shown as they are, an infinite life or safety factor in the top band).
    pub fn quantity(self) -> Option<Quantity> {
        Some(match self {
            Field::Displacement | Field::DisplacementX | Field::DisplacementY | Field::DisplacementZ | Field::ContactSlip | Field::ContactGap => {
                Quantity::Length
            }
            Field::Velocity | Field::VelocityX | Field::VelocityY | Field::VelocityZ => Quantity::Velocity,
            Field::Vorticity => Quantity::StrainRate,
            Field::Pressure => Quantity::Pressure,
            Field::Temperature => Quantity::Temperature,
            Field::HeatFlux | Field::WallHeatFlux => Quantity::HeatFlux,
            // A status code; a ratio; a strain; the fatigue fields are pure numbers; a cavity mode's
            // field, normalised; magnetostatic A_z and B in SI (the units system has no current dimension).
            Field::ContactStatus
            | Field::SafetyFactor
            | Field::PlasticStrain
            | Field::Electric(_)
            | Field::Magnetic(_)
            | Field::FatigueLogLife
            | Field::FatigueDamage
            | Field::FatigueSafetyFactor => return None,
            Field::Harmonic(h) => h.quantity(),
            Field::ContactPressure
            | Field::ContactShear
            | Field::VonMises
            | Field::MaxPrincipal
            | Field::MidPrincipal
            | Field::MinPrincipal
            | Field::StressXx
            | Field::StressYy
            | Field::StressZz
            | Field::StressXy
            | Field::StressXz
            | Field::StressYz => Quantity::Pressure,
        })
    }

    /// Whether `r` holds it as a mode shape: normalised, with no unit.
    pub fn is_mode_shape(self, r: &StepResult) -> bool {
        r.kind().modal().is_some() && self.quantity() == Some(Quantity::Length)
    }

    /// Its unit for result `r` in `display`: none for a mode shape (it is normalised).
    pub fn unit(self, r: &StepResult, display: &DisplaySystem) -> Option<String> {
        if self.is_mode_shape(r) { None } else { self.quantity().and_then(|q| unit_of(q, display)) }
    }

    /// Its title over result `r`: the label with its unit (`Von Mises stress [MPa]`), or, for
    /// a mode shape, saying it is normalised.
    pub fn title(self, r: &StepResult, display: &DisplaySystem) -> String {
        if self.is_mode_shape(r) {
            let label = self.label().trim_end_matches(" magnitude");
            return format!("{label} (mode shape, normalised)");
        }
        // A cavity mode's field has no scale of its own: its largest |E| is 1.
        if matches!(self, Field::Electric(_)) {
            return format!("{} (normalised)", self.label());
        }
        if self == Field::SafetyFactor && matches!(r.kind(), Kind::Static(s) if s.nonlinear.is_some()) {
            return "Factor of safety (von Mises, initial yield)".into();
        }
        with_unit(&self.label_in(r), self.unit(r, display).as_deref())
    }

    /// [`Field::label`], and what it leaves open in `r`: a harmonic step's displacement is that of one
    /// moment, when the load at phase 0 is largest, and near resonance a small part of the amplitude.
    pub fn label_in(self, r: &StepResult) -> String {
        let moment = matches!(r.kind(), Kind::Harmonic(_))
            && matches!(self, Field::Displacement | Field::DisplacementX | Field::DisplacementY | Field::DisplacementZ);
        if moment { format!("{} at phase 0, not the amplitude", self.label()) } else { self.label().into() }
    }

    /// A value of this field over `r`, stored in SI, as `display` shows it (a mode shape
    /// normalised as the display system's mass unit makes it, [`mode_scale`]).
    pub fn shown(self, r: &StepResult, si: f64, display: &DisplaySystem) -> f64 {
        if self.is_mode_shape(r) {
            return si * mode_scale(r, display).0;
        }
        match self.quantity() {
            Some(q) => shown(q, si, display),
            None => si,
        }
    }

    /// A value of this field over `r` as `display` shows it, stored in SI: the inverse of
    /// [`Field::shown`].
    pub fn stored(self, r: &StepResult, v: f64, display: &DisplaySystem) -> f64 {
        if self.is_mode_shape(r) {
            let k = mode_scale(r, display).0;
            return if k != 0.0 { v / k } else { v };
        }
        match self.quantity() {
            Some(q) => display.to_si(q, v).unwrap_or(f64::NAN),
            None => v,
        }
    }

    pub fn parse(id: &str) -> Option<Field> {
        Field::ALL.into_iter().find(|f| f.id() == id)
    }

    /// Whether it is a stress.
    pub fn is_stress(self) -> bool {
        !matches!(
            self,
            Field::Displacement
                | Field::DisplacementX
                | Field::DisplacementY
                | Field::DisplacementZ
                | Field::Velocity
                | Field::Pressure
                | Field::Temperature
                | Field::HeatFlux
                | Field::WallHeatFlux
                | Field::PlasticStrain
        ) && !self.is_finite_volume()
            && !self.is_contact()
            && !self.is_electromagnetic()
            && !self.is_harmonic()
            && !self.is_fatigue()
    }

    /// Whether it changes sign by nature, so its bands are symmetric about zero and drawn with the diverging map
    /// (a finite-volume velocity component or vorticity).
    pub fn is_signed(self) -> bool {
        self.is_finite_volume()
    }

    /// Whether it is a finite-volume step's velocity component or vorticity.
    pub fn is_finite_volume(self) -> bool {
        matches!(self, Field::VelocityX | Field::VelocityY | Field::VelocityZ | Field::Vorticity)
    }

    /// Whether it is a harmonic response quantity (amplitude, phase, imaginary part).
    pub fn is_harmonic(self) -> bool {
        matches!(self, Field::Harmonic(_))
    }

    /// Whether it is an electromagnetic quantity.
    pub fn is_electromagnetic(self) -> bool {
        matches!(self, Field::Electric(_) | Field::Magnetic(_))
    }

    /// Whether it is a fatigue quantity (computed from a linear static step's stress and its
    /// fatigue assessment, [`crate::fatigue`]).
    pub fn is_fatigue(self) -> bool {
        matches!(self, Field::FatigueLogLife | Field::FatigueDamage | Field::FatigueSafetyFactor)
    }

    /// Whether it combines the stored stresses with the model's current definitions (the factor of
    /// safety with the yield strength, a fatigue field with the sections' materials, their
    /// fatigue data and the assessment), so that a stale solve cannot be drawn.
    pub fn needs_current_solve(self) -> bool {
        self == Field::SafetyFactor || self.is_fatigue()
    }

    /// Why a [`Field::needs_current_solve`] field is withheld while the solve is stale.
    pub fn stale_message(self) -> &'static str {
        if self.is_fatigue() {
            "fatigue fields require a current static result; solve again"
        } else {
            "factor of safety requires a current static result; solve again"
        }
    }

    /// Whether it is a contact quantity.
    pub fn is_contact(self) -> bool {
        matches!(self, Field::ContactPressure | Field::ContactGap | Field::ContactStatus | Field::ContactShear | Field::ContactSlip)
    }

    /// Whether a beam has it at its nodes: a motion or a temperature. A stress differs over a
    /// beam's section, so the nodal value there is of the other elements at the node, or of none.
    pub fn on_beams(self) -> bool {
        matches!(
            self,
            Field::Displacement
                | Field::DisplacementX
                | Field::DisplacementY
                | Field::DisplacementZ
                | Field::Velocity
                | Field::VelocityX
                | Field::VelocityY
                | Field::VelocityZ
                | Field::Harmonic(_)
                | Field::Temperature
        )
    }

    /// Whether it is a heat transfer quantity.
    pub fn is_thermal(self) -> bool {
        matches!(self, Field::Temperature | Field::HeatFlux)
    }

    /// The ids a contour form offers for `step` (the shown step when `None`): that step's available fields, then
    /// `none`; and the id it starts on, the field shown if it is one of them, else the first, else `none` (a driven
    /// result has no field, so its form offers `none` alone). `None` when the step has no result.
    pub fn form_choices(s: &Session, step: Option<&str>) -> Option<(Vec<&'static str>, &'static str)> {
        let view = s.results_view.as_ref();
        let step = step.or(view.map(|v| v.step.as_str()))?;
        let (result, _) = s.latest_result(step)?;
        let mut ids: Vec<&'static str> = available_in(&s.model, result).into_iter().map(Field::id).collect();
        let shown = view.filter(|v| v.step == step).and_then(|v| v.contour).map(Field::id).filter(|id| ids.contains(id));
        let start = shown.or(ids.first().copied()).unwrap_or("none");
        ids.push("none");
        Some((ids, start))
    }

    /// The fields a result has: displacements everywhere, stresses for static steps and explicit
    /// frames that kept them (mode shapes have no stress scale), velocity for explicit frames.
    pub fn available(r: &StepResult) -> impl Iterator<Item = Field> + '_ {
        let contact = matches!(r.kind(), Kind::Static(s) if !s.contacts.is_empty());
        let plastic = match r.kind() {
            Kind::Static(s) => !s.plastic_strain.is_empty(),
            Kind::Explicit(e) => e.frames.last().is_some_and(|f| !f.plastic_strain.is_empty()),
            _ => false,
        };
        let (stress, velocity, temperature, flux) = match r.kind() {
            Kind::Static(s) => (r.grid().is_some() || has_nodal_stress(s), false, s.temperature.is_some(), false),
            Kind::Frequency(_) | Kind::Buckling(_) => (false, false, false, false),
            Kind::Explicit(e) => {
                e.frames.last().map_or((false, false, false, false), |f| (!f.stress.is_empty(), !f.velocity.is_empty(), false, false))
            }
            // Cell fields averaged at the nodes ([`crate::fv::fields`]).
            Kind::FluidFv(_) => {
                let fields = [Field::Velocity, Field::VelocityX, Field::VelocityY, Field::VelocityZ, Field::Pressure, Field::Vorticity];
                return fields.into_iter().collect::<Vec<_>>().into_iter();
            }
            // Cell fields, drawn by `crate::flow`.
            Kind::Fluid(f) => {
                let mut fields = vec![Field::Velocity, Field::Pressure];
                if !f.frames.is_empty() && f.frames.iter().all(|frame| !frame.temperature.is_empty() && frame.temperature.len() == f.grid.len()) {
                    fields.push(Field::Temperature);
                    if f.heat.iter().any(|h| h.body.is_some()) {
                        fields.push(Field::WallHeatFlux);
                    }
                }
                return fields.into_iter();
            }
            Kind::Heat(_) => return Field::ALL.into_iter().filter(|f| f.is_thermal()).collect::<Vec<_>>().into_iter(),
            Kind::Cavity(_) => return Field::ALL.into_iter().filter(|f| matches!(f, Field::Electric(_))).collect::<Vec<_>>().into_iter(),
            // The real part as displacements, then the amplitude, phase and imaginary part.
            Kind::Harmonic(_) => {
                let real = [Field::Displacement, Field::DisplacementX, Field::DisplacementY, Field::DisplacementZ];
                return real.into_iter().chain(Field::ALL.into_iter().filter(|f| f.is_harmonic())).collect::<Vec<_>>().into_iter();
            }
            Kind::Magnetostatic(_) => {
                return Field::ALL.into_iter().filter(|f| matches!(f, Field::Magnetic(_))).collect::<Vec<_>>().into_iter();
            }
            Kind::Driven(_) => return Vec::new().into_iter(),
        };
        Field::ALL
            .into_iter()
            .filter(move |f| match f {
                f if f.is_fatigue() => false,
                Field::Velocity => velocity,
                Field::SafetyFactor => matches!(r.kind(), Kind::Static(s) if has_nodal_stress(s)) && r.grid().is_none(),
                Field::Pressure => false,
                f if f.is_finite_volume() => false,
                Field::WallHeatFlux => false,
                Field::Temperature => temperature,
                Field::HeatFlux => flux,
                Field::PlasticStrain => plastic,
                f if f.is_contact() => contact,
                f if f.is_electromagnetic() || f.is_harmonic() => false,
                f => stress || !f.is_stress(),
            })
            .collect::<Vec<_>>()
            .into_iter()
    }
}

/// `display` as a plot of step result `r` uses it: an `auto` frequency settled to the one unit
/// the step's largest frequency (of its modes or its frames) takes, so an axis shares one unit.
pub fn plot_units(r: &StepResult, display: &DisplaySystem) -> DisplaySystem {
    let modes = r.kind().modal().into_iter().flat_map(|m| m.modes.iter().map(|m| m.frequency));
    let frames: Vec<f64> = match r.kind() {
        Kind::Harmonic(h) => h.frames.iter().map(|f| f.frequency).collect(),
        _ => Vec::new(),
    };
    let largest = modes.chain(frames).filter(|f| f.is_finite()).fold(0.0, |m: f64, f| m.max(f.abs()));
    display.settled(Quantity::Frequency, largest)
}

/// The fields `r` has in `model`: [`Field::available`] and, for a linear static step with a
/// fatigue assessment, the fatigue fields (the safety factor when a material in use has an
/// endurance limit).
pub fn available_in(model: &Model, r: &StepResult) -> Vec<Field> {
    let mut fields: Vec<Field> = Field::available(r).collect();
    if let Ok(e) = crate::fatigue::availability(model, r) {
        if !e.once {
            fields.push(Field::FatigueLogLife);
        }
        fields.push(Field::FatigueDamage);
        if e.endurance {
            fields.push(Field::FatigueSafetyFactor);
        }
    }
    fields
}

/// The unit of `q` in `display`: `None` for a number without one.
pub fn unit_of(q: Quantity, display: &DisplaySystem) -> Option<String> {
    let symbol = display.symbol(q);
    (symbol != "1").then(|| symbol.to_string())
}

/// An SI value of `q` as `display` shows it (not a number when it cannot be expressed).
pub fn shown(q: Quantity, si: f64, display: &DisplaySystem) -> f64 {
    display.express(q, si).unwrap_or(f64::NAN)
}

/// SI values of `q` as `display` shows them.
pub fn shown_all<const N: usize>(q: Quantity, si: [f64; N], display: &DisplaySystem) -> [f64; N] {
    si.map(|v| shown(q, v, display))
}

/// The factors a natural mode's shape, mass-normalised (φᵀ M φ = 1) in SI, takes to be
/// mass-normalised in `display`: (translations, rotations). The normalisation fixes the scale by
/// the mass unit: φ in a system of mass unit M and length unit L is √M (translations) and L √M
/// (rotations, per length) times φ in SI, where M and L are the units' sizes in kg and m. A
/// buckling mode is scaled to a largest translation of 1 and needs neither.
pub fn mode_scale(r: &StepResult, display: &DisplaySystem) -> (f64, f64) {
    match r.kind() {
        Kind::Frequency(_) => {
            let mass = display.unit_ref(Quantity::Mass).factor().sqrt();
            (mass, display.unit_ref(Quantity::Length).factor() * mass)
        }
        _ => (1.0, 1.0),
    }
}

/// The displacement in SI that one unit of a result's shape, as `display` shows it, stands for:
/// a deformation scale multiplies the shown shape. A static or explicit displacement is a length
/// (1: the scale is a ratio); a mode shape is drawn as the display units normalise it (a
/// frequency mode by the mass, [`mode_scale`]; a buckling mode to a largest translation of one
/// length unit), so a scale of 5 draws it as large in every system as before SI storage.
pub fn deformation_unit(r: &StepResult, display: &DisplaySystem) -> f64 {
    match r.kind() {
        Kind::Frequency(_) => mode_scale(r, display).1,
        Kind::Buckling(_) => display.unit_ref(Quantity::Length).factor(),
        Kind::Static(_)
        | Kind::Explicit(_)
        | Kind::Fluid(_)
        | Kind::FluidFv(_)
        | Kind::Heat(_)
        | Kind::Cavity(_)
        | Kind::Harmonic(_)
        | Kind::Magnetostatic(_)
        | Kind::Driven(_) => 1.0,
    }
}

/// The deformation scale `view` draws `r` with, as it is shown (the view's, or the automatic
/// one, [`auto_scale`], for a model `size` across in metres): the displacement drawn is the SI
/// one times this and [`deformation_unit`]. `model` has the beams, which can move most between their nodes: `None`
/// for a stale result, whose beams are drawn straight.
pub fn shown_scale(view: &ResultsView, model: Option<&Model>, r: &StepResult, pick: Pick, size: f64, display: &DisplaySystem) -> f64 {
    view.scale.unwrap_or_else(|| {
        let unit = deformation_unit(r, display);
        if unit > 0.0 { auto_scale(r, pick, size, model.map_or(0.0, |m| crate::beam_shape::largest(m, r, pick))) / unit } else { 0.0 }
    })
}

/// `label` with `unit` in brackets when there is one: `Von Mises stress [MPa]`.
pub fn with_unit(label: &str, unit: Option<&str>) -> String {
    match unit {
        Some(u) => format!("{label} [{u}]"),
        None => label.to_string(),
    }
}

/// Most contour bands.
pub const MAX_BANDS: u32 = 24;
/// Fewest contour bands.
pub const MIN_BANDS: u32 = 2;
/// Contour bands when none are asked for.
pub const DEFAULT_BANDS: u32 = 12;

/// What the results display shows.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResultsView {
    /// The solved step shown.
    pub step: String,
    /// Draw the deformed shape.
    pub deformed: bool,
    /// Deformation scale factor; `None` scales the largest displacement to a tenth of the
    /// model's size.
    pub scale: Option<f64>,
    /// Contours of this field; `None` draws the deformed shape in element colours.
    pub contour: Option<Field>,
    pub bands: u32,
    /// Draw the colours running into each other, not in bands; the values are the same, and `bands` divides the
    /// legend.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub smooth: bool,
    /// The legend's range, clamped below the field's smallest or above its largest value (each
    /// `None` follows the field): a singular peak no longer squeezes the field into one band.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range_min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range_max: Option<f64>,
    /// The mode shown, from 1 (frequency steps).
    pub mode: usize,
    /// The field frame shown (explicit steps); `None` is the last.
    #[serde(default)]
    pub frame: Option<usize>,
    /// Animate the deformation (a mode swings through ±, a static step grows from 0).
    pub animate: bool,
    /// A fluid step's slice, surface colours and streamlines.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow: Option<crate::flow::FlowView>,
    /// A static step's beam diagrams, in place of a contour.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beams: Option<crate::beam_plot::BeamView>,
}

/// A finite-volume step's saved vorticity range, from the model's step: its multiple of U/D and the bound it gives,
/// the multiple times the result's reference speed over its length. None without a saved range or a reference.
fn saved_vorticity(model: &fieldcraft_model::Model, f: &fieldcraft_fv::result::FvResult) -> Option<(f64, f64)> {
    let fieldcraft_model::Procedure::FluidFv(flow) = &model.step(&f.step)?.procedure else { return None };
    let multiple = flow.vorticity_range?;
    let reference = f.reference.as_ref()?;
    Some((multiple, multiple * reference.rate()))
}

/// The automatic bound of a signed field of a finite-volume step: the largest magnitude off the wall layer. None when the
/// field is zero everywhere.
fn automatic_bound(model: &fieldcraft_model::Model, f: &fieldcraft_fv::result::FvResult, field: Field) -> Option<f64> {
    let values = crate::fv::fields::node_values(model, f, field, Pick::default()).ok()?;
    let range = fieldcraft_render::contour::layer_range(&f.nodes, &values, &crate::fv::fields::wall_nodes(model, f), true).range;
    Some(range.1).filter(|m| *m > 0.0)
}

impl ResultsView {
    /// How a step's result is shown first: a linear static step undeformed with von Mises
    /// contours, so they are read on the true geometry (`results.deformed` shows the deformed
    /// shape, at the automatic scale); a frequency step's first mode deformed with displacement
    /// contours (a mode shape is a deformation); an explicit step at its last frame and a
    /// nonlinear static step at its last increment, deformed to true scale ([`true_scale`];
    /// with von Mises contours when they kept stresses); a heat step undeformed; a fluid step's
    /// velocity magnitude on a slice, the obstacles and streamlines ([`crate::flow::FlowView`]).
    pub fn for_result(r: &StepResult, model: &fieldcraft_model::Model) -> ResultsView {
        let heat = matches!(r.kind(), Kind::Heat(_));
        let cavity = matches!(r.kind(), Kind::Cavity(_));
        let harmonic = matches!(r.kind(), Kind::Harmonic(_));
        let magnetostatic = matches!(r.kind(), Kind::Magnetostatic(_));
        let fv = matches!(r.kind(), Kind::FluidFv(_));
        let flow = match r.kind() {
            Kind::Fluid(f) => Some(crate::flow::FlowView::for_result(f, crate::flow::symmetry_faces(model, f))),
            _ => None,
        };
        let contour = if heat {
            Field::Temperature
        } else if cavity {
            Field::Electric(ElectricField::Magnitude)
        } else if harmonic {
            Field::Harmonic(HarmonicField::Amplitude)
        } else if magnetostatic {
            Field::Magnetic(MagneticField::Magnitude)
        } else if flow.is_some() {
            Field::Velocity
        } else if fv {
            Field::Vorticity
        } else if Field::available(r).any(|f| f == Field::VonMises) {
            Field::VonMises
        } else {
            Field::Displacement
        };
        let true_scale = true_scale(r);
        // Beams alone show von Mises too, on their sections.
        let beams = (!true_scale && beams_alone(r, model)).then(crate::beam_plot::BeamView::von_mises);
        // A signed field's bands are symmetric about zero, over the nodes off the wall layer when there are any (the wall's
        // shear would flatten the wake).
        let largest = match r.kind() {
            Kind::FluidFv(f) if contour.is_signed() => (contour == Field::Vorticity)
                .then(|| saved_vorticity(model, f))
                .flatten()
                .map(|(_, bound)| bound)
                .or_else(|| automatic_bound(model, f, contour)),
            _ => None,
        };
        ResultsView {
            step: r.step().to_string(),
            deformed: true_scale || r.kind().modal().is_some() || harmonic,
            scale: true_scale.then_some(1.0),
            // None for a result without the field (a driven step has no nodal field at all).
            contour: Field::available(r).any(|f| f == contour).then_some(contour).filter(|_| beams.is_none()),
            bands: DEFAULT_BANDS,
            smooth: false,
            range_min: largest.map(|m| -m),
            range_max: largest,
            mode: 1,
            frame: None,
            animate: false,
            flow,
            beams,
        }
    }

    pub fn pick(&self) -> Pick {
        Pick { mode: self.mode, frame: self.frame }
    }

    /// The contour bands for a field ranging from `min` to `max`, clamped to the view's range.
    pub fn bands(&self, min: f64, max: f64) -> fieldcraft_render::contour::Bands {
        let bands = fieldcraft_render::contour::Bands::clamped(min, max, self.range_min, self.range_max, self.bands);
        // A signed field has zero mid-band.
        let bands = if self.contour.is_some_and(Field::is_signed) { bands.centred() } else { bands };
        if self.smooth { bands.smoothed() } else { bands }
    }
}

/// The automatic deformation scale draws the largest displacement this fraction of the model's
/// size.
pub const AUTO_FRACTION: f64 = 0.1;

/// Whether a result's deformation is drawn at true scale even when the scale is automatic: an
/// explicit step's and a nonlinear static step's displacements are already large (finite strain,
/// contact), and magnifying them draws the part crushed through its neighbours. Linear static,
/// frequency and buckling results are magnified.
pub fn true_scale(r: &StepResult) -> bool {
    match r.kind() {
        Kind::Explicit(_) => true,
        Kind::Static(s) => s.nonlinear.is_some(),
        Kind::Frequency(_)
        | Kind::Buckling(_)
        | Kind::Fluid(_)
        | Kind::FluidFv(_)
        | Kind::Heat(_)
        | Kind::Cavity(_)
        | Kind::Harmonic(_)
        | Kind::Magnetostatic(_)
        | Kind::Driven(_) => false,
    }
}

/// The automatic deformation scale of `r` at `pick` on a model `size` across (its bounding box
/// diagonal): 1 for a [`true_scale`] result, else the factor that draws the largest
/// displacement [`AUTO_FRACTION`] of the size; 0 when nothing moves. `between` is the largest between
/// the nodes ([`crate::beam_shape::largest`]).
pub fn auto_scale(r: &StepResult, pick: Pick, size: f64, between: f64) -> f64 {
    if true_scale(r) {
        return 1.0;
    }
    let largest = match r.kind() {
        Kind::Harmonic(h) => {
            harmonic::HarmonicField::Amplitude.values(h, pick).map_or(0.0, |v| v.into_iter().filter(|m| m.is_finite()).fold(0.0, f64::max))
        }
        _ => displacements(r, pick).map_or(0.0, |u| u.iter().map(|v| magnitude(*v)).filter(|m| m.is_finite()).fold(0.0, f64::max)),
    };
    let largest = largest.max(between);
    if largest > 0.0 && size.is_finite() && size > 0.0 { AUTO_FRACTION * size / largest } else { 0.0 }
}

/// The shape of the mode `pick` asks for (from 1) of a frequency or buckling step's `modes`.
fn mode_shape<'a>(step: &str, modes: &'a [Mode], pick: Pick) -> Result<&'a [[f64; 3]]> {
    let shape = pick.mode.checked_sub(1).and_then(|k| modes.get(k)).map(|m| m.shape.as_slice());
    shape.ok_or_else(|| EngineError::Params(format!("step `{step}` has modes 1 to {}; there is no mode {}", modes.len(), pick.mode)))
}

/// The nodal displacements a result's deformed shape uses: the static displacement, the shape
/// of the picked mode or the picked frame's displacement, in [`StepResult::nodes`] order.
pub fn displacements(r: &StepResult, pick: Pick) -> Result<&[[f64; 3]]> {
    match r.kind() {
        Kind::Static(s) => match (pick.frame, &s.nonlinear) {
            (Some(k), Some(h)) => h.frames.get(k).map(|f| f.displacement.as_slice()).ok_or_else(|| {
                EngineError::Params(format!("step `{}` has frames 0 to {}; there is no frame {k}", s.step, h.frames.len().saturating_sub(1)))
            }),
            _ => Ok(&s.displacement),
        },
        Kind::Frequency(f) => mode_shape(&f.step, &f.modes, pick),
        Kind::Buckling(b) => mode_shape(&b.step, &b.modes, pick),
        Kind::Explicit(e) => {
            let f = frame(e, pick)?;
            if f.displacement.is_empty() {
                return Err(EngineError::Params(format!("step `{}` kept no displacements in its field frames", e.step)));
            }
            Ok(&f.displacement)
        }
        Kind::Fluid(f) => Err(EngineError::Params(format!("step `{}` is a fluid step: its fields are per cell (solve.probe)", f.step))),
        Kind::FluidFv(f) => Err(EngineError::Params(format!("step `{}` is a finite-volume fluid step and has no displacements", f.step))),
        Kind::Heat(h) => Err(EngineError::Params(format!("step `{}` is heat transfer and has no displacements", h.step))),
        Kind::Cavity(c) => Err(EngineError::Params(format!("step `{}` is a cavity and has no displacements", c.step))),
        // The real part: the response at phase 0.
        Kind::Harmonic(h) => Ok(&harmonic::frame(h, pick)?.displacement),
        Kind::Magnetostatic(m) => Err(EngineError::Params(format!("step `{}` is magnetostatic and has no displacements", m.step))),
        Kind::Driven(d) => Err(EngineError::Params(format!("step `{}` is a driven step and has no displacements", d.step))),
    }
}

/// The nonlinear static frame `field` is read from at `pick`: `None` for the final state.
fn saved_frame(r: &StepResult, field: Field, pick: Pick) -> Result<Option<&fieldcraft_solver::nonlinear::Frame>> {
    // A nonlinear static step's frame keeps its own stress and plastic strain (when the step's
    // output requests them) and contact state, as long as the step's frames had room for them
    // (nonlinear::MAX_FIELD_VALUES); without the field asked for only the
    // complete final frame may use the final solved fields. A frame cap may truncate the
    // history, so its last saved frame alone is not proof of the final state.
    let mut frame_fields = None;
    if (field.is_stress() || field.is_contact() || field == Field::PlasticStrain)
        && let Kind::Static(s) = r.kind()
        && let (Some(k), Some(h)) = (pick.frame, &s.nonlinear)
    {
        frame_fields = h.frames.get(k).filter(|f| {
            if field.is_stress() {
                f.has_stress()
            } else if field == Field::PlasticStrain {
                f.has_plastic_strain()
            } else {
                f.has_contacts()
            }
        });
        if frame_fields.is_none() && !h.is_final_frame(k, &s.displacement) {
            return Err(EngineError::Params(format!(
                "{} was not saved at nonlinear increment {k} of step `{}` (frames keep stress only when the step's output requests stress, plastic strain only when it requests plastic_strain, and stress, plastic strain and contact fields only up to {} values); only final-state stress, plastic strain and contact fields are available",
                field.label(),
                s.step,
                fieldcraft_solver::nonlinear::MAX_FIELD_VALUES
            )));
        }
    }
    Ok(frame_fields)
}

/// Whether a static result on a mesh has stress anywhere: a model of beams and springs alone has
/// section forces (per element, `solve.probe`), and its saved nodal stresses are zeros that say
/// nothing. A grid solve's result has stress and no elements: ask [`StepResult::grid`] first.
pub(crate) fn has_nodal_stress(r: &StaticResult) -> bool {
    !r.stress.is_empty() && !(r.elements.is_empty() && r.shells.is_empty())
}

/// Whether a static result has beams with section forces and, for a `stress`, the model a beam section to draw it on.
pub(crate) fn has_beams(r: &StepResult, model: &Model, stress: bool) -> bool {
    let Kind::Static(s) = r.kind() else { return false };
    let drawn = |k: &fieldcraft_model::SectionKind| matches!(k, fieldcraft_model::SectionKind::Beam { profile, .. } if !matches!(profile, fieldcraft_model::BeamProfile::General { .. }));
    !s.beams.is_empty() && (!stress || model.sections().values().any(|x| drawn(&x.kind)))
}

/// Whether a static result is of beams with sections to draw a stress on, and of nothing with a stress at its nodes.
pub(crate) fn beams_alone(r: &StepResult, model: &Model) -> bool {
    r.grid().is_none() && has_beams(r, model, true) && !matches!(r.kind(), Kind::Static(s) if has_nodal_stress(s))
}

/// What a contour of a stress, a factor of safety or a fatigue field says of the beams, whose stress no node has: how
/// many there are. `None` for another field, for the von Mises stress, which the beams' sections are drawn with
/// ([`crate::beam_plot::BeamPlot::beside`]), and without beams.
pub fn beams_left_out(r: &StepResult, field: Field) -> Option<String> {
    let Kind::Static(r) = r.kind() else { return None };
    let count = Some(r.beams.len())
        .filter(|n| *n > 0 && field != Field::VonMises && (field.is_stress() || field == Field::SafetyFactor || field.is_fatigue()))?;
    Some(if count == 1 { "1 beam is not included".into() } else { format!("{count} beams are not included") })
}

/// The nodes (positions in the order of a result on a mesh) no element with a stress reaches, only beams or
/// springs: the zero saved there is no value. The elements are the model's as it is now: a node
/// whose saved stress is not zero had an element with stress when it was solved, whatever was
/// edited since, and is not one of them.
pub(crate) fn nodes_without_stress(model: &Model, r: &StaticResult) -> std::collections::BTreeSet<usize> {
    // Without beams and springs every node of the result has a stress, and nothing is looked for.
    if r.beams.is_empty() && model.springs().is_empty() && model.connectors().is_empty() && model.masses().is_empty() {
        return Default::default();
    }
    let zero = r.stress.iter().enumerate().filter(|(_, t)| t.iter().all(|v| *v == 0.0));
    let mut without: std::collections::BTreeSet<usize> = zero.map(|(i, _)| i).collect();
    if without.is_empty() {
        return without;
    }
    let stressed = r.elements.iter().map(|e| e.label).chain(r.shells.iter().map(|e| e.label));
    for n in stressed.filter_map(|l| model.element(l)).flat_map(|e| &e.nodes) {
        if let Ok(i) = r.nodes.binary_search(n) {
            without.remove(&i);
        }
    }
    without
}

/// The stress at every node of a static or explicit result, from `frame_fields` when given;
/// NaN at the nodes only beams or springs reach.
fn nodal_stresses<'a>(
    model: &Model,
    r: &'a StepResult,
    field: Field,
    pick: Pick,
    frame_fields: Option<&'a fieldcraft_solver::nonlinear::Frame>,
) -> Result<std::borrow::Cow<'a, [[f64; 6]]>> {
    let unavailable = || EngineError::Params(format!("{} is not available for step `{}`", field.label(), r.step()));
    match r.kind() {
        Kind::Static(s) => {
            let mut stress = std::borrow::Cow::Borrowed(frame_fields.map_or(s.stress.as_slice(), |f| f.stress.as_slice()));
            let without = if r.grid().is_some() { Default::default() } else { nodes_without_stress(model, s) };
            for i in without {
                if let Some(t) = stress.to_mut().get_mut(i) {
                    *t = [f64::NAN; 6];
                }
            }
            Ok(stress)
        }
        Kind::Frequency(_)
        | Kind::Buckling(_)
        | Kind::Fluid(_)
        | Kind::FluidFv(_)
        | Kind::Heat(_)
        | Kind::Cavity(_)
        | Kind::Harmonic(_)
        | Kind::Magnetostatic(_)
        | Kind::Driven(_) => Err(unavailable()),
        Kind::Explicit(e) => {
            let f = frame(e, pick)?;
            if f.stress.is_empty() {
                return Err(unavailable());
            }
            Ok(std::borrow::Cow::Owned(nodal_average(model, &e.nodes, &e.elements, &f.stress)))
        }
    }
}

/// What a factor of safety between the nodes is made of: the nodal stresses and each element's
/// yield strength. Errors as the factor of safety field does.
pub(crate) fn stresses_and_yields<'a>(
    model: &Model,
    r: &'a StepResult,
    pick: Pick,
) -> Result<(std::borrow::Cow<'a, [[f64; 6]]>, std::collections::BTreeMap<u32, f64>)> {
    let field = Field::SafetyFactor;
    let stress = nodal_stresses(model, r, field, pick, saved_frame(r, field, pick)?)?;
    Ok((stress, element_yields(model, r.nodes())?))
}

/// A field's value at every node of the result, in [`StepResult::nodes`] order. `model` gives
/// the element connectivity an explicit frame's element stresses are averaged over.
pub fn field_values(model: &Model, r: &StepResult, field: Field, pick: Pick) -> Result<Vec<f64>> {
    let unavailable = || EngineError::Params(format!("{} is not available for step `{}`", field.label(), r.step()));
    let frame_fields = saved_frame(r, field, pick)?;
    let component = |f: fn(&[f64; 3]) -> f64| -> Result<Vec<f64>> { Ok(displacements(r, pick)?.iter().map(f).collect()) };
    let stresses = || nodal_stresses(model, r, field, pick, frame_fields);
    let each = |f: &dyn Fn(&[f64; 6]) -> f64| -> Result<Vec<f64>> { Ok(stresses()?.iter().map(f).collect()) };
    let principal = |k: usize| each(&|t| fieldcraft_fem::principal(t).get(k).copied().unwrap_or(f64::NAN));
    match field {
        Field::Displacement => component(|v| magnitude(*v)),
        Field::DisplacementX => component(|v| v[0]),
        Field::DisplacementY => component(|v| v[1]),
        Field::DisplacementZ => component(|v| v[2]),
        Field::Velocity => match r.kind() {
            Kind::Explicit(e) => {
                let f = frame(e, pick)?;
                if f.velocity.is_empty() { Err(unavailable()) } else { Ok(f.velocity.iter().map(|v| magnitude(*v)).collect()) }
            }
            Kind::FluidFv(f) => crate::fv::fields::node_values(model, f, field, pick),
            Kind::Static(_)
            | Kind::Frequency(_)
            | Kind::Buckling(_)
            | Kind::Fluid(_)
            | Kind::Heat(_)
            | Kind::Cavity(_)
            | Kind::Harmonic(_)
            | Kind::Magnetostatic(_)
            | Kind::Driven(_) => Err(unavailable()),
        },
        // A lattice step's pressure is per cell (crate::flow::cell_values), not per node.
        Field::VelocityX | Field::VelocityY | Field::VelocityZ | Field::Vorticity | Field::Pressure => match r.kind() {
            Kind::FluidFv(f) => crate::fv::fields::node_values(model, f, field, pick),
            _ => Err(unavailable()),
        },
        Field::WallHeatFlux => Err(unavailable()),
        Field::Temperature => match r.kind() {
            Kind::Heat(h) => Ok(heat_frame(h, pick)?.1.to_vec()),
            Kind::Static(StaticResult { temperature: Some(t), .. }) => Ok(t.clone()),
            _ => Err(unavailable()),
        },
        Field::HeatFlux => match r.kind() {
            Kind::Heat(h) => Ok(h.flux.iter().map(|v| magnitude(*v)).collect()),
            _ => Err(unavailable()),
        },
        Field::ContactPressure | Field::ContactGap | Field::ContactStatus | Field::ContactShear | Field::ContactSlip => match r.kind() {
            Kind::Static(s) if !s.contacts.is_empty() => Ok(contact_values(&s.nodes, frame_fields.map_or(&s.contacts, |f| &f.contacts), field)),
            _ => Err(unavailable()),
        },
        Field::PlasticStrain => match r.kind() {
            Kind::Static(s) => {
                let values = frame_fields.map_or(&s.plastic_strain, |f| &f.plastic_strain);
                if values.is_empty() { Err(unavailable()) } else { Ok(values.clone()) }
            }
            Kind::Explicit(e) => {
                let f = frame(e, pick)?;
                if f.plastic_strain.is_empty() {
                    return Err(unavailable());
                }
                let records: Vec<[f64; 1]> = f.plastic_strain.iter().map(|v| [*v]).collect();
                Ok(nodal_average(model, &e.nodes, &e.elements, &records).into_iter().map(|[v]| v).collect())
            }
            _ => Err(unavailable()),
        },
        Field::Electric(e) => match r.kind() {
            Kind::Cavity(c) => e.values(c, pick),
            _ => Err(unavailable()),
        },
        Field::Harmonic(h) => match r.kind() {
            Kind::Harmonic(hr) => h.values(hr, pick),
            _ => Err(unavailable()),
        },
        Field::Magnetic(m) => match r.kind() {
            Kind::Magnetostatic(r) => Ok(m.values(r)),
            _ => Err(unavailable()),
        },
        Field::VonMises => each(&fieldcraft_fem::von_mises),
        Field::SafetyFactor => {
            if !matches!(r.kind(), Kind::Static(_)) || r.grid().is_some() {
                return Err(unavailable());
            }
            safety_factors(model, r.nodes(), &stresses()?)
        }
        Field::MaxPrincipal => principal(0),
        Field::MidPrincipal => principal(1),
        Field::MinPrincipal => principal(2),
        Field::StressXx => each(&|t| t[0]),
        Field::StressYy => each(&|t| t[1]),
        Field::StressZz => each(&|t| t[2]),
        Field::StressXy => each(&|t| t[3]),
        Field::StressXz => each(&|t| t[4]),
        Field::StressYz => each(&|t| t[5]),
        Field::FatigueLogLife => crate::fatigue::field(model, r, crate::fatigue::Quantity::LogLife),
        Field::FatigueDamage => crate::fatigue::field(model, r, crate::fatigue::Quantity::Damage),
        Field::FatigueSafetyFactor => crate::fatigue::field(model, r, crate::fatigue::Quantity::SafetyFactor),
    }
}

/// Distortion-energy yield criterion (von Mises, 1913; Shigley, Mechanical Engineering
/// Design, failures resulting from static loading). At a shared node, use the least
/// yield strength of its incident elements with the same averaged nodal stress.
fn safety_factors(model: &Model, nodes: &[u32], stress: &[[f64; 6]]) -> Result<Vec<f64>> {
    let yields = node_yields(model, nodes, stress)?;
    Ok(yields.into_iter().zip(stress).map(|(y, t)| y / fieldcraft_fem::von_mises(t)).collect())
}

/// Each element's yield strength by its section (the least of several). Refuses a material
/// without one on an element with a result node.
fn element_yields(model: &Model, nodes: &[u32]) -> Result<std::collections::BTreeMap<u32, f64>> {
    let mut yields = std::collections::BTreeMap::new();
    let mut missing = std::collections::BTreeSet::new();
    for section in model.sections().values() {
        let set = model.resolve_set(&section.set)?;
        let strength = model.material(&section.material).and_then(|m| m.strength);
        for label in set.elements {
            let Some(element) = model.element(label) else { continue };
            if let Some(strength) = strength {
                let least = yields.entry(label).or_insert(strength.yield_strength);
                *least = least.min(strength.yield_strength);
            } else if element.nodes.iter().any(|n| nodes.binary_search(n).is_ok()) {
                missing.insert(section.material.as_str());
            }
        }
    }
    if !missing.is_empty() {
        return Err(EngineError::Params(format!(
            "factor of safety requires yield strength for materials: {}",
            missing.into_iter().collect::<Vec<_>>().join(", ")
        )));
    }
    Ok(yields)
}

/// The least yield strength of the elements at each node; NaN at a node of no section.
fn node_yields(model: &Model, nodes: &[u32], stress: &[[f64; 6]]) -> Result<Vec<f64>> {
    if nodes.len() != stress.len() || stress.is_empty() {
        return Err(EngineError::Params("factor of safety requires saved nodal stresses".into()));
    }
    let mut yields = vec![f64::NAN; nodes.len()];
    for (label, strength) in element_yields(model, nodes)? {
        for node in model.element(label).into_iter().flat_map(|e| &e.nodes) {
            if let Some(least) = nodes.binary_search(node).ok().and_then(|i| yields.get_mut(i)) {
                *least = least.min(strength);
            }
        }
    }
    Ok(yields)
}

/// A contact field at every node of a static result (`nodes`, from `contacts`, the final state's
/// or a nonlinear frame's): the largest pressure, shear, slip or status code, or the smallest
/// gap, over the contacts a node is a secondary node of; off them 0 pressure and shear, and no
/// gap, status or slip (NaN).
fn contact_values(nodes: &[u32], contacts: &[fieldcraft_solver::contact::ContactResult], field: Field) -> Vec<f64> {
    use fieldcraft_solver::contact::Status;
    let zero = matches!(field, Field::ContactPressure | Field::ContactShear);
    let mut out = vec![if zero { 0.0 } else { f64::NAN }; nodes.len()];
    let larger = |v: &mut f64, x: f64| *v = if v.is_nan() { x } else { v.max(x) };
    for c in contacts {
        for (k, label) in c.nodes.iter().enumerate() {
            let Some(v) = nodes.binary_search(label).ok().and_then(|i| out.get_mut(i)) else { continue };
            match field {
                Field::ContactPressure => larger(v, c.pressure.get(k).copied().unwrap_or(0.0)),
                Field::ContactShear => larger(v, c.shear.get(k).map_or(0.0, |t| magnitude(*t))),
                Field::ContactSlip => {
                    if let Some(g) = c.slip.get(k) {
                        larger(v, magnitude(*g));
                    }
                }
                Field::ContactGap => {
                    if let Some(Some(g)) = c.gap.get(k) {
                        *v = if v.is_nan() { *g } else { v.min(*g) };
                    }
                }
                Field::ContactStatus => {
                    let code = match c.status.get(k) {
                        Some(Status::Closed | Status::Stick) => 1.0,
                        Some(Status::Slip) => 2.0,
                        Some(Status::Open) | None => 0.0,
                    };
                    larger(v, code);
                }
                _ => {}
            }
        }
    }
    out
}

/// Element values (in `elements` order) averaged at the nodes (in `nodes` order) of the
/// elements around them; a node no element reaches gets NaN.
fn nodal_average<const N: usize>(model: &Model, nodes: &[u32], elements: &[u32], values: &[[f64; N]]) -> Vec<[f64; N]> {
    let mut sum = vec![[0.0; N]; nodes.len()];
    let mut count = vec![0u32; nodes.len()];
    for (label, v) in elements.iter().zip(values) {
        let Some(e) = model.element(*label) else { continue };
        for n in &e.nodes {
            let Ok(i) = nodes.binary_search(n) else { continue };
            if let (Some(s), Some(c)) = (sum.get_mut(i), count.get_mut(i)) {
                for (a, b) in s.iter_mut().zip(v) {
                    *a += b;
                }
                *c += 1;
            }
        }
    }
    sum.into_iter().zip(count).map(|(s, c)| if c == 0 { [f64::NAN; N] } else { s.map(|x| x / f64::from(c)) }).collect()
}

/// The smallest and largest finite value, with the nodes they are at (`labels` in the same
/// order as `values`).
pub fn range(labels: &[u32], values: &[f64]) -> Option<((u32, f64), (u32, f64))> {
    let mut out: Option<((u32, f64), (u32, f64))> = None;
    for (&l, &v) in labels.iter().zip(values).filter(|(_, v)| v.is_finite()) {
        out = Some(match out {
            None => ((l, v), (l, v)),
            Some((lo, hi)) => (if v < lo.1 { (l, v) } else { lo }, if v > hi.1 { (l, v) } else { hi }),
        });
    }
    out
}

/// True extrema of a safety-factor field, including an infinite factor at zero stress.
pub fn safety_factor_extrema(labels: &[u32], values: &[f64]) -> Option<((u32, f64), (u32, f64))> {
    let finite = range(labels, values);
    let infinite = labels.iter().zip(values).find(|(_, v)| **v == f64::INFINITY).map(|(&node, _)| (node, f64::INFINITY));
    match (finite, infinite) {
        (Some((lo, _)), Some(hi)) => Some((lo, hi)),
        (Some(bounds), None) => Some(bounds),
        (None, Some(hi)) => Some((hi, hi)),
        (None, None) => None,
    }
}

/// Finite colour-scale bounds for safety factors, with a dimensionless fallback for an
/// entirely unloaded mesh. Infinite factors remain infinite in reports.
pub fn safety_factor_plot_range(labels: &[u32], values: &[f64]) -> Option<((u32, f64), (u32, f64))> {
    let infinite = labels.iter().zip(values).find(|(_, v)| **v == f64::INFINITY);
    match (range(labels, values), infinite) {
        (Some((min, max)), Some(_)) if min.1 == max.1 => Some(((min.0, 0.0), (max.0, if max.1 > 0.0 { max.1 } else { 1.0 }))),
        (Some(bounds), _) => Some(bounds),
        (None, Some((&node, _))) => Some(((node, 0.0), (node, 1.0))),
        (None, None) => None,
    }
}

/// The colour-scale bounds of a contour of `field`: [`range`], except for the fields that can be
/// infinite at every node (the safety factor of an unloaded part, a fatigue life or safety factor
/// below the endurance limit everywhere), which take [`safety_factor_plot_range`] so that they
/// are still drawn.
pub fn plot_range(field: Field, labels: &[u32], values: &[f64]) -> Option<((u32, f64), (u32, f64))> {
    if field == Field::SafetyFactor || field.is_fatigue() { safety_factor_plot_range(labels, values) } else { range(labels, values) }
}

/// The extrema the legend of a fatigue field reports: its finite range, leaving out the infinite
/// values (an infinite life or safety factor is drawn in the top band), and infinite only where
/// every value is.
pub fn fatigue_extrema(labels: &[u32], values: &[f64]) -> Option<((u32, f64), (u32, f64))> {
    range(labels, values).or_else(|| safety_factor_extrema(labels, values))
}

/// Infinite factors occupy the over band. Replace infinity only in the geometry passed to
/// the linear band interpolator, so its arithmetic stays finite.
pub fn safety_factor_plot_values(values: &mut [f64], bands: &mut fieldcraft_render::contour::Bands) {
    if values.contains(&f64::INFINITY) {
        bands.over = true;
        let over = bands.max.next_up();
        for value in values {
            if *value == f64::INFINITY {
                *value = over;
            }
        }
    }
}

/// The value an infinite fatigue life or safety factor is drawn at: the top of the colour scale
/// (`bands.max`, or just above it where the scale has an "over" band, which then is the top band),
/// so the geometry the band interpolation cuts stays finite. An edge from a finite node to an
/// infinite one is interpolated up to that value, so the top band starts where the value reaches
/// the band's level. Everything else is drawn as it is.
pub fn fatigue_plot_value(value: f64, bands: &fieldcraft_render::contour::Bands) -> f64 {
    if value != f64::INFINITY {
        value
    } else if bands.over {
        bands.max.next_up()
    } else {
        bands.max
    }
}

/// [`fatigue_plot_value`] for every value (the geometry passed to the band interpolator; take the
/// extrema first).
pub fn fatigue_plot_values(values: &mut [f64], bands: &fieldcraft_render::contour::Bands) {
    for value in values {
        *value = fatigue_plot_value(*value, bands);
    }
}

/// The principal values of a stress (xx, yy, zz, xy, xz, yz), largest first.
pub fn principal(t: &[f64; 6]) -> [f64; 3] {
    fieldcraft_fem::principal(t)
}

pub fn magnitude(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

impl Session {
    /// The latest result of a step and whether it describes the current state (`false`: the
    /// model changed since it was solved; it is stale).
    pub fn latest_result(&self, step: &str) -> Option<(&std::sync::Arc<StepResult>, bool)> {
        self.results.get(step).map(|(revision, r)| (r, *revision == self.revision))
    }

    /// What the results display shows: the view, whether its result is stale, the contour
    /// field's range, a frequency step's modes and an explicit step's frame times (the
    /// `results.*` commands' reply), every number in the display system ([`Session::units`]).
    pub fn results_report(&self) -> Value {
        self.report(true)
    }

    /// [`Session::results_report`] for the window: a fatigue field that takes long and is not evaluated yet is said to be
    /// unavailable, not evaluated here.
    pub fn results_report_now(&self) -> Value {
        self.report(false)
    }

    fn report(&self, evaluate: bool) -> Value {
        let display = self.units();
        let Some(v) = &self.results_view else { return json!({"view": null}) };
        let Some((r, current)) = self.latest_result(&v.step) else { return json!({"view": view_json(v, None, display)}) };
        let mut out = json!({"view": view_json(v, Some(r), display), "stale": !current});
        let legend =
            |field: Field| json!({"min": v.range_min.map(|x| field.shown(r, x, display)), "max": v.range_max.map(|x| field.shown(r, x, display))});
        if let Some(f) = v.contour
            && !matches!(r.kind(), Kind::Fluid(_))
        {
            let values = if f.needs_current_solve() && !current {
                Err(EngineError::Params(f.stale_message().into()))
            } else if !evaluate && f.is_fatigue() && self.fatigue_takes_long(&v.step) {
                Err(EngineError::Params(format!("{} is still being calculated", f.label().to_lowercase())))
            } else {
                self.field_values(r, f, v.pick())
            };
            match values {
                Ok(values) => {
                    let extrema = if f == Field::SafetyFactor { safety_factor_extrema(r.nodes(), &values) } else { range(r.nodes(), &values) };
                    let endpoint = |(node, value): (u32, f64)| {
                        let value = if value == f64::INFINITY { json!("infinity") } else { json!(f.shown(r, value, display)) };
                        json!({"node": node, "value": value})
                    };
                    let ends = extrema.map(|(lo, hi)| json!({"min": endpoint(lo), "max": endpoint(hi)}));
                    out["contour"] = json!({"field": f, "label": if f == Field::SafetyFactor { f.title(r, display) } else { f.label_in(r) }, "unit": f.unit(r, display), "range": ends});
                    // The beams' own largest, beside the nodes'.
                    if let (Field::VonMises, Kind::Static(solved)) = (f, r.kind())
                        && let Some(plot) = crate::beam_plot::BeamPlot::beside(self, solved, v.bands, display)
                    {
                        let end = |p: &crate::beam_plot::Peak| json!({"value": p.value, "element": p.element});
                        out["contour"]["beams"] = json!({"min": end(&plot.min), "max": end(&plot.max), "notes": plot.notes});
                    }
                    if let Some(left_out) = beams_left_out(r, f) {
                        out["contour"]["left_out"] = json!(left_out);
                    }
                    if let Kind::FluidFv(fv) = r.kind()
                        && let Some((multiple, bound)) = saved_vorticity(&self.model, fv)
                        && f == Field::Vorticity
                        && v.range_max == Some(bound)
                    {
                        out["contour"]["range_source"] = json!(format!("the step's saved range ±{multiple} U/D"));
                    }
                    if v.range_min.is_some() || v.range_max.is_some() {
                        out["contour"]["legend"] = legend(f);
                    }
                }
                Err(error) => out["contour_unavailable"] = json!(error.to_string()),
            }
        }
        if let (Some(view), Kind::Static(solved)) = (&v.beams, r.kind()) {
            match crate::beam_plot::BeamPlot::new(self, solved, view, v.bands, display).map(|p| p.in_view(v, display)) {
                Ok(plot) => {
                    let legend = &plot.bands;
                    let end = |p: &crate::beam_plot::Peak| json!({"value": p.value, "element": p.element, "node": p.node});
                    out["beams"] = json!({"quantity": view.quantity, "label": view.quantity.label(), "unit": plot.unit, "convention": view.quantity.convention(view.diagram).join("; "), "range": {"min": end(&plot.min), "max": end(&plot.max)}, "legend": {"min": legend.min, "max": legend.max}});
                    if !plot.notes.is_empty() {
                        out["beams"]["notes"] = json!(plot.notes);
                    }
                    if let Some(factor) = plot.safety_factor {
                        out["beams"]["safety_factor"] = if factor.is_finite() { json!(factor) } else { json!("infinity") };
                    }
                }
                Err(e) => out["beams_unavailable"] = json!(e.to_string()),
            }
        }
        let time = |t: f64| shown(Quantity::Time, t, display);
        match r.kind() {
            Kind::Cavity(c) => {
                out["modes"] = c
                    .modes
                    .iter()
                    .enumerate()
                    .map(|(i, m)| {
                        let mut mode = json!({"mode": i + 1, "frequency": shown(Quantity::Frequency, m.frequency, display)});
                        if let Some(q) = m.quality {
                            mode["quality"] = json!(q);
                        }
                        mode
                    })
                    .collect();
            }
            Kind::Frequency(FrequencyResult { modes, .. }) | Kind::Buckling(BucklingResult { modes, .. }) => {
                out["modes"] = modes
                    .iter()
                    .enumerate()
                    .map(|(i, m)| json!({"mode": i + 1, "frequency": shown(Quantity::Frequency, m.frequency, display)}))
                    .collect();
            }
            Kind::Explicit(e) => {
                out["frames"] = e.frames.iter().map(|f| time(f.time)).collect();
                if let Ok(f) = frame(e, v.pick()) {
                    out["time"] = json!(time(f.time));
                }
            }
            Kind::FluidFv(f) => {
                out["frames"] = f.frames.iter().map(|f| time(f.time)).collect();
                if let Ok((_, frame)) = crate::fv::fields::pick_frame(f, v.pick()) {
                    out["time"] = json!(time(frame.time));
                }
                let slice = v.flow.as_ref().and_then(|flow| flow.slice.as_ref());
                out["slice"] = slice.map_or(Value::Null, |s| s.report(&crate::fv::flow::bounds(&self.model, f), display));
            }
            Kind::Fluid(f) => {
                out["frames"] = f.frames.iter().map(|f| time(f.time)).collect();
                if let Ok(frame) = crate::flow::frame_index(f, v.pick()) {
                    out["ports"] = fluid_ports(f, frame, display);
                }
                if let Value::Object(flow) = crate::flow::report(v, f, display) {
                    for (k, x) in flow {
                        out[k.as_str()] = x;
                    }
                }
                // A face held beyond the fluid's range is the extreme, as the legend shows it.
                if v.contour == Some(Field::Temperature) && out["contour"]["range"].is_object() {
                    for h in crate::flow::held_faces(self, f) {
                        let value = shown(Quantity::Temperature, h.value, display);
                        let end = json!({"body": h.body, "face": h.face, "value": value});
                        let range = &mut out["contour"]["range"];
                        if range["max"]["value"].as_f64().is_some_and(|m| value > m) {
                            range["max"] = end;
                        } else if range["min"]["value"].as_f64().is_some_and(|m| value < m) {
                            range["min"] = end;
                        }
                    }
                }
                if v.contour == Some(Field::WallHeatFlux)
                    && let Ok(faces) = crate::flow::wall::faces(self, f, v.pick())
                {
                    let flux = |q: f64| shown(Quantity::HeatFlux, q, display);
                    let values: Vec<f64> = faces.iter().map(|f| f.flux.map_or(f64::NAN, flux)).collect();
                    let end = |(k, value): (usize, f64)| json!({"body": faces.get(k).map(|f| &f.body), "face": faces.get(k).map(|f| &f.face), "value": value});
                    let range = crate::flow::cell_range(&values).map(|(a, b)| json!({"min": end(a), "max": end(b)}));
                    out["contour"] = json!({"field": Field::WallHeatFlux, "label": Field::WallHeatFlux.label(), "unit": unit_of(Quantity::HeatFlux, display), "range": range});
                    if v.range_min.is_some() || v.range_max.is_some() {
                        out["contour"]["legend"] = legend(Field::WallHeatFlux);
                    }
                    let mut faces_json = json!(faces);
                    crate::flow::wall::show(&mut faces_json, display);
                    out["wall_heat"] = json!({"faces": faces_json, "positive": "into wall", "history": "linear interpolation between recorded samples; no extrapolation", "unrecorded": "uncoloured", "units": crate::flow::wall::units(display)});
                }
            }
            Kind::Heat(h) => {
                out["heat_flows"] = heat_flows(h, display);
                out["frames"] = h.times.iter().map(|t| time(*t)).collect();
                if let Ok((t, _)) = heat_frame(h, v.pick()) {
                    out["time"] = json!(time(t));
                }
            }
            Kind::Magnetostatic(m) => {
                out["bodies"] = serde_json::Value::Array(
                    m.bodies
                        .iter()
                        .map(|b| {
                            json!({
                                "name": b.name,
                                "force": shown_all(Quantity::ForcePerLength, b.force, display),
                                "torque": shown(Quantity::Force, b.torque, display),
                            })
                        })
                        .collect(),
                );
            }
            Kind::Static(s) => {
                if let Some(h) = &s.nonlinear {
                    out["frames"] = json!(h.load_factors());
                    let shown = v.frame.and_then(|k| h.frames.get(k)).or(h.frames.last());
                    out["load_factor"] = json!(shown.map(|f| f.load_factor));
                }
            }
            // A frame per frequency of the sweep.
            Kind::Harmonic(h) => {
                let hz = |f: f64| shown(Quantity::Frequency, f, display);
                out["frames"] = h.frames.iter().map(|f| hz(f.frequency)).collect();
                if let Ok(f) = harmonic::frame(h, v.pick()) {
                    out["frequency"] = json!(hz(f.frequency));
                }
            }
            // No field to draw: its numbers are read by results.sparameters and results.far_field.
            Kind::Driven(d) => {
                out["frequencies"] = d.points.iter().map(|p| shown(Quantity::Frequency, p.frequency, display)).collect();
            }
        }
        out
    }

    /// Every step with a result, current or stale, by name.
    pub fn result_steps(&self) -> impl Iterator<Item = (&str, bool)> {
        self.results.iter().map(|(name, (revision, _))| (name.as_str(), *revision == self.revision))
    }
}

/// Open-face transport, already converted to display units. Both the solve reply and current
/// results view use this, so a reopened result and a selected earlier frame report the same
/// values. No complete energy-balance verdict is inferred from advective transport alone.
pub fn fluid_ports(r: &FluidResult, frame: usize, display: &DisplaySystem) -> Value {
    let ports = match r.ports(frame) {
        Ok(ports) => ports,
        Err(e) => return json!({"error": e.to_string()}),
    };
    let value = |q, v| shown(q, v, display);
    let stream = |s: &fieldcraft_lbm::Stream| {
        json!({
            "volume_flow": value(Quantity::VolumeFlow, s.volume_flow),
            "mass_flow": s.mass_flow.map(|v| value(Quantity::MassFlow, v)),
            "temperature": s.temperature.map(|v| value(Quantity::Temperature, v)),
            "pressure": s.pressure.map(|v| value(Quantity::Pressure, v)),
            "sensible_heat": s.sensible_heat.map(|v| value(Quantity::Power, v)),
        })
    };
    let faces: Vec<Value> = ports
        .iter()
        .map(|p| {
            let mean = p.mean.map(|m| {
                json!({
                    "pressure": value(Quantity::Pressure, m.pressure),
                    "temperature": m.temperature.map(|t| value(Quantity::Temperature, t)),
                    "velocity": m.velocity.map(|v| value(Quantity::Velocity, v)),
                })
            });
            json!({
                "face": p.face.name(), "area": value(Quantity::Area, p.area), "area_mean": mean,
                "inflow": stream(&p.inflow), "outflow": stream(&p.outflow),
            })
        })
        .collect();
    let net_volume: f64 = ports.iter().map(|p| p.outflow.volume_flow - p.inflow.volume_flow).sum();
    let compressible = r.frames.get(frame).is_some_and(|f| !f.density.is_empty());
    let net_mass = if compressible {
        ports.iter().try_fold(0.0, |sum, p| Some(sum + p.outflow.mass_flow? - p.inflow.mass_flow?))
    } else {
        r.port_properties.map(|p| p.density * net_volume)
    };
    let net_heat = ports.iter().try_fold(0.0, |sum, p| Some(sum + p.outflow.sensible_heat? - p.inflow.sensible_heat?));
    let units: serde_json::Map<String, Value> =
        [Quantity::Area, Quantity::VolumeFlow, Quantity::MassFlow, Quantity::Temperature, Quantity::Pressure, Quantity::Power, Quantity::Velocity]
            .into_iter()
            .map(|q| (q.name().into(), json!(unit_of(q, display))))
            .collect();
    json!({
        "faces": faces,
        "net_volume_flow": value(Quantity::VolumeFlow, net_volume),
        "net_mass_flow": net_mass.map(|v| value(Quantity::MassFlow, v)),
        "net_sensible_heat": if ports.is_empty() { None } else { net_heat.map(|v| value(Quantity::Power, v)) },
        "positive": "outward",
        "units": units,
        "heat_reference": fieldcraft_lbm::ports::inlet_temperature(&ports).map(|t| value(Quantity::Temperature, t)),
        "mass_convention": if compressible { "each cell's density (compressible)" } else { "reference density (incompressible)" },
        "heat_convention": "advective sensible heat relative to heat_reference, the mixed temperature of all the inflow; excludes port conduction, storage, wall heat and sources",
        "source": "saved boundary-layer cell fields; separate inflow and outflow, flow-weighted temperature and static gauge pressure; area_mean over every fluid cell of the face, stagnant ones included (null for a blocked face)",
    })
}

/// The heat balance of a heat transfer result: each heat load's flow into the body (`loads`:
/// `{name, type, heat}`, negative out of it), the prescribed temperatures' total (`reactions`),
/// and `imbalance`, their sum: about 0 in a steady state, the heat stored per time in a
/// transient one. Heat flows (powers) in `display`.
pub fn heat_flows(h: &HeatResult, display: &DisplaySystem) -> Value {
    let power = |w: f64| shown(Quantity::Power, w, display);
    let loads: Vec<Value> = h.loads.iter().map(|l| json!({"name": l.name, "type": l.kind, "heat": power(l.heat)})).collect();
    let applied: f64 = h.loads.iter().map(|l| l.heat).sum();
    json!({"loads": loads, "reactions": power(h.reaction_total), "imbalance": power(applied + h.reaction_total)})
}

/// A view as a reply shows it: its legend range in its field's unit, its slice position a
/// length, in `display`.
pub fn view_json(v: &ResultsView, r: Option<&StepResult>, display: &DisplaySystem) -> Value {
    let mut out = json!(v);
    if let (Some(field), Some(r)) = (v.contour, r) {
        for (key, x) in [("range_min", v.range_min), ("range_max", v.range_max)] {
            if let Some(x) = x {
                out[key] = json!(field.shown(r, x, display));
            }
        }
    }
    if let Some(position) = v.flow.as_ref().and_then(|f| f.slice.as_ref()).and_then(|s| s.position) {
        out["flow"]["slice"]["position"] = json!(shown(Quantity::Length, position, display));
    }
    if let Some(oblique) = v.flow.as_ref().and_then(|f| f.slice.as_ref()).and_then(|s| s.oblique) {
        out["flow"]["slice"]["oblique"]["origin"] = json!(shown_all(Quantity::Length, oblique.origin, display));
    }
    if let Some(seeds) = v.flow.as_ref().and_then(|f| f.streamlines.as_ref()).and_then(|s| s.seeds.as_ref()) {
        out["flow"]["streamlines"]["seeds"] = json!(seeds.iter().map(|p| shown_all(Quantity::Length, *p, display)).collect::<Vec<_>>());
    }
    out
}

#[cfg(test)]
mod tests {
    /// The legend and caption of a headless picture are drawn with a bitmap font that has only
    /// ASCII glyphs and draws anything else as `?`, so every field label is plain ASCII.
    #[test]
    fn every_field_label_is_ascii() {
        for f in Field::ALL {
            assert!(f.label().is_ascii(), "{}: the label {:?} has a non-ASCII character", f.id(), f.label());
        }
    }

    #[test]
    fn factor_of_safety_infinity_is_not_a_finite_marker() {
        let labels = [1, 2, 3];
        let mut values = [2.0, f64::INFINITY, f64::NAN];
        assert_eq!(safety_factor_extrema(&labels, &values), Some(((1, 2.0), (2, f64::INFINITY))));
        let (lo, hi) = safety_factor_plot_range(&labels, &values).unwrap();
        let mut bands = fieldcraft_render::contour::Bands::clamped(lo.1, hi.1, Some(0.0), Some(4.0), 8);
        safety_factor_plot_values(&mut values, &mut bands);
        assert!(bands.over);
        assert_eq!(bands.band(values[1]), Some(bands.count));
        assert!(values[2].is_nan());
        assert_eq!(safety_factor_extrema(&[10], &[f64::INFINITY]), Some(((10, f64::INFINITY), (10, f64::INFINITY))));
        assert!(safety_factor_plot_range(&[10], &[f64::INFINITY]).is_some());
    }

    #[test]
    fn factor_of_safety_uses_weakest_incident_material() {
        use fieldcraft_model::{Elastic, ElementKind, Material, Section, SectionKind, Set, Strength};
        let mut model = Model::default();
        for (i, xyz) in [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]].into_iter().enumerate() {
            model.set_node(i as u32 + 1, xyz).unwrap();
        }
        for (name, labels, yield_strength) in [("Strong", vec![1, 2], 400e6), ("Weak", vec![2, 3], 200e6)] {
            let element = labels[0];
            model.set_element(element, ElementKind::Rod2, labels).unwrap();
            model.add_set(name, Set { elements: vec![element], ..Set::default() }).unwrap();
            model
                .add_material(
                    name,
                    Material {
                        elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }),
                        strength: Some(Strength { yield_strength, ultimate: None }),
                        ..Material::default()
                    },
                )
                .unwrap();
            model
                .add_section(
                    name,
                    Section {
                        set: name.into(),
                        material: name.into(),
                        kind: SectionKind::Rod { area: 1.0 },
                        formulation: Default::default(),
                        reference_point: None,
                    },
                )
                .unwrap();
        }
        let stress = [[100e6, 0., 0., 0., 0., 0.], [100e6, 0., 0., 0., 0., 0.], [0.; 6]];
        let factors = safety_factors(&model, &[1, 2, 3], &stress).unwrap();
        assert_eq!(factors, vec![4.0, 2.0, f64::INFINITY]);
        // Between the nodes an element yields at its own strength, the shared node's included.
        assert_eq!(element_yields(&model, &[1, 2, 3]).unwrap().into_iter().collect::<Vec<_>>(), [(1, 400e6), (2, 200e6)]);
        let mut weak = model.material("Weak").unwrap().clone();
        weak.strength = None;
        model.replace_material("Weak", weak).unwrap();
        assert!(safety_factors(&model, &[1, 2, 3], &stress).unwrap_err().to_string().contains("Weak"));
    }

    use super::*;
    use crate::cmd::solve::tests::cantilever;
    use serde_json::json;

    /// A vorticity view's symmetric range puts zero mid-band (an odd count); another field keeps its count.
    /// The signed fields, drawn on the diverging map: the velocity components and vorticity; magnitudes and stresses are not.
    #[test]
    fn signed_fields_are_the_components_and_vorticity() {
        for f in [Field::VelocityX, Field::VelocityY, Field::VelocityZ, Field::Vorticity] {
            assert!(f.is_signed(), "{f:?}");
        }
        for f in [Field::Velocity, Field::Pressure, Field::VonMises] {
            assert!(!f.is_signed(), "{f:?}");
        }
    }

    #[test]
    fn a_symmetric_vorticity_range_centres_its_bands() {
        let mut view = ResultsView {
            step: "Flow".into(),
            deformed: false,
            scale: None,
            contour: Some(Field::Vorticity),
            bands: 12,
            smooth: false,
            range_min: Some(-2.0),
            range_max: Some(2.0),
            mode: 1,
            frame: None,
            animate: false,
            flow: None,
            beams: None,
        };
        assert_eq!(view.bands(-5.0, 5.0).count, 13);
        view.contour = Some(Field::Velocity);
        assert_eq!(view.bands(-5.0, 5.0).count, 12);
    }

    /// #205: each frame of a nonlinear static step shows its own stress and contact fields. Two
    /// linear elastic blocks (ν = 0, small strain) squeezed by a prescribed travel ramped with the
    /// load factor λ: uniaxial strain, so σ_zz = −10 λ everywhere and the contact pressure is
    /// 10 λ at every secondary node (E = 1000, 1 % strain at λ = 1).
    #[test]
    fn nonlinear_frames_show_their_own_fields() {
        let mut s = Session::default();
        crate::cmd::solve::tests::pressed_blocks(&mut s);
        s.run_script(&json!([
            {"command": "model.step.create", "params": {"name": "Thirds", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false,
                "initial_increment": 1.0 / 3.0, "max_increment": 1.0 / 3.0}, "boundary_conditions": ["base", "push"], "loads": []}},
            {"command": "solve.nonlinear", "params": {"step": "Thirds"}}
        ]))
        .unwrap();
        let r = s.result("Thirds").unwrap();
        let Kind::Static(st) = r.kind() else { panic!() };
        let h = st.nonlinear.as_ref().unwrap();
        assert_eq!(h.frames.len(), 4, "λ 0, 1/3, 2/3, 1");
        let at = |field, k| field_values(&s.model, r, field, Pick { mode: 1, frame: Some(k) }).unwrap();
        let largest = |v: Vec<f64>| v.into_iter().filter(|x| x.is_finite()).fold(f64::NEG_INFINITY, f64::max);
        // Stored in SI: 10 MPa at λ = 1.
        let full = 10.0e6;
        for (k, f) in h.frames.iter().enumerate() {
            let lambda = f.load_factor;
            // The augmented Lagrangian leaves a penetration within its (absolute) tolerance,
            // which softens the interface a little: an error of the same size at every frame.
            for zz in at(Field::StressZz, k) {
                assert!((zz + full * lambda).abs() < 1e-3 * full, "frame {k} (λ {lambda}): σzz {zz}");
            }
            let pressure = largest(at(Field::ContactPressure, k));
            assert!((pressure - full * lambda).abs() < 1e-3 * full, "frame {k} (λ {lambda}): {pressure}");
            if k > 0 {
                assert_eq!(largest(at(Field::ContactStatus, k)), 1.0, "frame {k}: closed");
            }
        }
        // Frame 1 is its own state, not the final one; the last frame is the final state.
        let final_vm = field_values(&s.model, r, Field::VonMises, Pick { mode: 1, frame: None }).unwrap();
        assert_ne!(at(Field::VonMises, 1), final_vm);
        assert_eq!(at(Field::VonMises, 3), final_vm);
        assert_eq!(at(Field::ContactPressure, 3), field_values(&s.model, r, Field::ContactPressure, Pick { mode: 1, frame: None }).unwrap());
        // The display follows the frame.
        s.execute("results.contour", &json!({"step": "Thirds", "field": "contact_pressure"})).unwrap();
        let reply = s.execute("results.frame", &json!({"frame": 1})).unwrap();
        assert!(reply.get("contour_unavailable").is_none(), "{reply}");
        let max = reply["contour"]["range"]["max"]["value"].as_f64().unwrap();
        assert!((max - 10.0 / 3.0).abs() < 1e-2, "{reply}");
    }

    /// A step whose output requests no stress keeps no per-frame stress (#205 review: the frames'
    /// size follows the step's `output`): stress contours are refused before the final frame with
    /// the reason, while every frame keeps its own contact state and the final frame the final
    /// stress.
    #[test]
    fn frames_keep_stress_only_when_the_output_requests_it() {
        let mut s = Session::default();
        crate::cmd::solve::tests::pressed_blocks(&mut s);
        s.run_script(&json!([
            {"command": "model.step.create", "params": {"name": "Thirds", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false,
                "initial_increment": 1.0 / 3.0, "max_increment": 1.0 / 3.0}, "output": ["displacement", "reaction_force"],
                "boundary_conditions": ["base", "push"], "loads": []}},
            {"command": "solve.nonlinear", "params": {"step": "Thirds"}}
        ]))
        .unwrap();
        let r = s.result("Thirds").unwrap();
        let Kind::Static(st) = r.kind() else { panic!() };
        let h = st.nonlinear.as_ref().unwrap();
        assert_eq!(h.frames.len(), 4, "λ 0, 1/3, 2/3, 1");
        assert!(h.frames.iter().all(|f| !f.has_stress() && f.contacts.len() == st.contacts.len()), "contact states without stresses");
        assert!(!st.stress.is_empty(), "the final stress is kept as before");
        let at = |field, k| field_values(&s.model, r, field, Pick { mode: 1, frame: Some(k) });
        let e = at(Field::VonMises, 1).unwrap_err().to_string();
        assert!(e.contains("not saved at nonlinear increment 1") && e.contains("output requests stress"), "{e}");
        assert_eq!(at(Field::VonMises, 3).unwrap(), field_values(&s.model, r, Field::VonMises, Pick { mode: 1, frame: None }).unwrap());
        let pressure = at(Field::ContactPressure, 1).unwrap().into_iter().filter(|x| x.is_finite()).fold(f64::NEG_INFINITY, f64::max);
        assert!((pressure - 10.0e6 / 3.0).abs() < 1e-2 * 10.0e6, "{pressure}");
        // results.xy plots the contact fields over the path, not the stresses.
        let plottable = crate::cmd::xy::plottable(r);
        assert!(plottable.contains(&Field::ContactPressure) && !plottable.iter().any(|f| f.is_stress()), "{plottable:?}");
    }

    /// Frames past the step's field cap keep displacements only: their stress and contact
    /// contours are refused with the reason, never borrowed from the final state, while the
    /// complete final frame keeps the final fields.
    #[test]
    fn frames_without_fields_do_not_borrow_final_stress() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.step.create", "params": {"name": "Large", "procedure": {"type": "nonlinear_static", "initial_increment": 0.25}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "solve.nonlinear", "params": {"step": "Large"}}
        ])).unwrap();
        let r = s.result("Large").unwrap();
        let Kind::Static(st) = r.kind() else { panic!() };
        let mut bare = st.clone();
        for f in &mut bare.nonlinear.as_mut().unwrap().frames {
            f.stress.clear();
            f.contacts.clear();
        }
        let last = bare.nonlinear.as_ref().unwrap().frames.len() - 1;
        let bare = StepResult::Implicit(fieldcraft_solver::StepResult::Static(bare));
        for field in Field::ALL.into_iter().filter(|f| f.is_stress()) {
            let e = field_values(&s.model, &bare, field, Pick { mode: 1, frame: Some(0) }).unwrap_err().to_string();
            assert!(e.contains("not saved at nonlinear increment 0"), "{e}");
        }
        assert!(field_values(&s.model, &bare, Field::Displacement, Pick { mode: 1, frame: Some(0) }).unwrap().iter().all(|v| *v == 0.0));
        let final_values = field_values(&s.model, r, Field::VonMises, Pick { mode: 1, frame: None }).unwrap();
        assert_eq!(field_values(&s.model, &bare, Field::VonMises, Pick { mode: 1, frame: Some(last) }).unwrap(), final_values);
        let Kind::Static(b) = bare.kind() else { panic!() };
        let mut capped = b.clone();
        capped.nonlinear.as_mut().unwrap().frames.pop();
        let capped = StepResult::Implicit(fieldcraft_solver::StepResult::Static(capped));
        assert!(
            field_values(&s.model, &capped, Field::VonMises, Pick { mode: 1, frame: Some(last - 1) }).is_err(),
            "a truncated history's last frame is not the final state"
        );
        // With its fields, frame 0 is the unloaded state.
        assert!(field_values(&s.model, r, Field::VonMises, Pick { mode: 1, frame: Some(0) }).unwrap().iter().all(|v| *v == 0.0));
    }

    #[test]
    fn fields_follow_the_result() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        let (bend, current) = s.latest_result("Bend").unwrap();
        assert!(current);
        let mag = field_values(&s.model, bend, Field::Displacement, Pick { mode: 1, frame: None }).unwrap();
        let uz = field_values(&s.model, bend, Field::DisplacementZ, Pick { mode: 1, frame: None }).unwrap();
        assert_eq!(mag.len(), bend.nodes().len());
        for (m, z) in mag.iter().zip(&uz) {
            assert!(*m >= z.abs() - 1e-12);
        }
        // The tip bends down the most (3.8 mm, in metres); the clamped root does not move.
        let ((lo_node, lo), (_, hi)) = range(bend.nodes(), &uz).unwrap();
        assert!(lo < -3.8e-3 && hi.abs() < 1e-15, "{lo} {hi}");
        assert!([11, 22, 33, 44].contains(&lo_node), "{lo_node}");
        let vm = field_values(&s.model, bend, Field::VonMises, Pick { mode: 1, frame: None }).unwrap();
        let max = field_values(&s.model, bend, Field::MaxPrincipal, Pick { mode: 1, frame: None }).unwrap();
        let min = field_values(&s.model, bend, Field::MinPrincipal, Pick { mode: 1, frame: None }).unwrap();
        for ((v, a), b) in vm.iter().zip(&max).zip(&min) {
            assert!(a >= b && *v >= 0.0, "{v} {a} {b}");
        }
        let (modes, _) = s.latest_result("Modes").unwrap();
        assert_eq!(Field::available(modes).count(), 4);
        assert_eq!(
            Field::available(bend).count(),
            Field::ALL.len() - 37,
            "all but velocity, pressure, the thermal, the contact, the electromagnetic, the harmonic, the finite-volume and the fatigue fields"
        );
        assert!(field_values(&s.model, modes, Field::VonMises, Pick { mode: 1, frame: None }).is_err());
        assert!(field_values(&s.model, modes, Field::Displacement, Pick { mode: 9, frame: None }).is_err());
        assert_eq!(field_values(&s.model, modes, Field::Displacement, Pick { mode: 2, frame: None }).unwrap().len(), modes.nodes().len());
        // An edit leaves the results stale, not gone.
        s.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 2000, "poisson": 0}, "density": 1}))
            .unwrap();
        assert!(s.result("Bend").is_none());
        assert_eq!(s.latest_result("Bend").map(|(_, current)| current), Some(false));
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Bend", false), ("Modes", false)]);
    }

    /// A step's result goes stale only when something it reads changes (#318); undoing the
    /// change makes it current again.
    #[test]
    fn unrelated_edits_keep_results_current() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        // A set, a boundary condition and a step that neither solved step uses.
        s.execute("model.set.create", &json!({"name": "extra", "nodes": [1]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "X", "type": "fixed", "target": {"set": "extra"}})).unwrap();
        s.execute("model.step.create", &json!({"name": "Other", "procedure": {"type": "static"}, "boundary_conditions": ["X"]})).unwrap();
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Bend", true), ("Modes", true)]);
        // The load only Bend lists: Bend goes stale, Modes (no loads) stays current.
        s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -2]})).unwrap();
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Bend", false), ("Modes", true)]);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Bend", true), ("Modes", true)]);
        // The clamp's set, which both use.
        s.execute("model.set.edit", &json!({"name": "root", "nodes": [1, 12]})).unwrap();
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Bend", false), ("Modes", false)]);
        s.execute("edit.undo", &json!({})).unwrap();
        // A step's own definition.
        s.execute("model.step.edit", &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 3}, "boundary_conditions": ["clamp"]}))
            .unwrap();
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Bend", true), ("Modes", false)]);
    }

    /// Changing an earlier step (or its load/BC) marks continued nonlinear static steps stale too;
    /// undoing makes both current again, while editing the later step leaves the earlier one current.
    #[test]
    fn continued_step_propagates_staleness_from_predecessor() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.create", "params": {"name": "pull2", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -2]}},
            {"command": "model.step.create", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "model.step.create", "params": {"name": "Service", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "continues_from": "Preload"}, "boundary_conditions": ["clamp"], "loads": ["push", "pull2"]}},
        ])).unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Preload"})).unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Service"})).unwrap();
        assert_eq!(
            s.result_steps().filter(|(k, _)| *k == "Preload" || *k == "Service").collect::<Vec<_>>(),
            vec![("Preload", true), ("Service", true)]
        );

        // Edit Preload's load: BOTH Preload and Service go stale.
        s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -3]})).unwrap();
        assert_eq!(
            s.result_steps().filter(|(k, _)| *k == "Preload" || *k == "Service").collect::<Vec<_>>(),
            vec![("Preload", false), ("Service", false)]
        );
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(
            s.result_steps().filter(|(k, _)| *k == "Preload" || *k == "Service").collect::<Vec<_>>(),
            vec![("Preload", true), ("Service", true)]
        );

        // Re-solve Preload after editing Preload's load leaves Service stale.
        s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -3]})).unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Preload"})).unwrap();
        assert_eq!(
            s.result_steps().filter(|(k, _)| *k == "Preload" || *k == "Service").collect::<Vec<_>>(),
            vec![("Preload", true), ("Service", false)]
        );

        // Solve Service, then edit Service's own load `pull2`: only Service goes stale.
        s.execute("solve.nonlinear", &json!({"step": "Service"})).unwrap();
        s.execute("model.load.edit", &json!({"name": "pull2", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -4]})).unwrap();
        assert_eq!(
            s.result_steps().filter(|(k, _)| *k == "Preload" || *k == "Service").collect::<Vec<_>>(),
            vec![("Preload", true), ("Service", false)]
        );
    }

    /// A material edit makes a whole continued chain stale, and solving the later step then solves
    /// the chain again from its start: a predecessor of other material properties never seeds it.
    #[test]
    fn a_material_edit_makes_a_continued_chain_stale_and_it_is_solved_afresh() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.step.create", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "model.step.create", "params": {"name": "Service", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "continues_from": "Preload"}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
        ])).unwrap();
        fn chain(s: &Session) -> Vec<(&str, bool)> {
            s.result_steps().filter(|(k, _)| *k == "Preload" || *k == "Service").collect()
        }
        let tip = |s: &mut Session| s.execute("solve.nonlinear", &json!({"step": "Service"})).unwrap()["max_displacement"]["value"].as_f64().unwrap();
        let soft = tip(&mut s);
        assert_eq!(chain(&s), vec![("Preload", true), ("Service", true)]);
        s.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 3000.0, "poisson": 0.0}, "density": 1}))
            .unwrap();
        assert_eq!(chain(&s), vec![("Preload", false), ("Service", false)]);
        let stiff = tip(&mut s);
        assert_eq!(chain(&s), vec![("Preload", true), ("Service", true)]);
        assert!(stiff != soft, "the chain was solved again with the new material: {soft} {stiff}");
    }

    #[test]
    fn units_follow_the_unit_system() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        let mm = &fieldcraft_model::DisplaySystem::default();
        let si = crate::units::si();
        let (bend, _) = s.latest_result("Bend").unwrap();
        let (modes, _) = s.latest_result("Modes").unwrap();
        assert_eq!(Field::VonMises.title(bend, mm), "Von Mises stress [MPa]");
        assert_eq!(Field::Displacement.title(bend, mm), "Displacement magnitude [mm]");
        assert_eq!(Field::Displacement.title(modes, mm), "Displacement (mode shape, normalised)");
        assert_eq!(Field::DisplacementZ.title(modes, mm), "Displacement Z (mode shape, normalised)");
        assert_eq!(Field::VonMises.title(bend, si), "Von Mises stress [Pa]");
        assert_eq!(Field::ContactStatus.unit(bend, mm), None);
        assert_eq!(Field::ContactGap.unit(bend, mm).as_deref(), Some("mm"));
        assert_eq!(unit_of(Quantity::Power, mm).as_deref(), Some("mW"));
        assert_eq!(unit_of(Quantity::Energy, mm).as_deref(), Some("mJ"));
        assert_eq!(unit_of(Quantity::Moment, mm).as_deref(), Some("N·mm"));
        assert_eq!(unit_of(Quantity::Energy, si).as_deref(), Some("J"));
        assert_eq!(unit_of(Quantity::Temperature, mm).as_deref(), Some("°C"));
        assert_eq!(unit_of(Quantity::Dimensionless, mm), None);
        // A natural mode is mass-normalised: in tonnes it is √1000 times its value in kilograms.
        assert_eq!(mode_scale(modes, mm).0, 1000f64.sqrt());
        assert_eq!(mode_scale(bend, mm), (1.0, 1.0));
    }

    /// A field is written as its id, as the derived form wrote every field before the electric
    /// ones were nested: saved views read back the same.
    #[test]
    fn fields_are_written_as_their_ids() {
        for f in Field::ALL {
            assert_eq!(serde_json::to_value(f).unwrap(), serde_json::json!(f.id()));
            assert_eq!(serde_json::from_value::<Field>(serde_json::json!(f.id())).unwrap(), f);
        }
        assert_eq!(serde_json::to_value(Field::MaxPrincipal).unwrap(), serde_json::json!("max_principal"));
        assert!(serde_json::from_value::<Field>(serde_json::json!("electric")).is_err());
    }

    #[test]
    fn field_ids_round_trip() {
        for f in Field::ALL {
            assert_eq!(Field::parse(f.id()), Some(f));
            assert_eq!(serde_json::to_value(f).unwrap(), json!(f.id()));
        }
        assert_eq!(Field::parse("nope"), None);
        assert_eq!(range(&[1, 2], &[f64::NAN, f64::INFINITY]), None);
        assert_eq!(range(&[1, 2, 3], &[2.0, -1.0, 5.0]), Some(((2, -1.0), (3, 5.0))));
    }

    /// A solved 2D finite-volume channel at the end of its run: the shown step, its result and the case's ramp.
    fn solved_channel() -> (Session, std::sync::Arc<StepResult>, f64) {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        let ramp = crate::fv::case::tests::built(&s).ramp.value;
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let r = s.latest_result("Flow").unwrap().0.clone();
        (s, r, ramp)
    }

    /// A finite-volume step shows vorticity and speed at the nodes of its mesh: one finite value per node, the speed at the
    /// inflow nodes the inflow speed times the start-up's rise.
    #[test]
    fn a_finite_volume_step_shows_its_vorticity_at_the_nodes() {
        let (s, r, ramp) = solved_channel();
        let StepResult::FluidFv(f) = r.as_ref() else { panic!("not a finite-volume result") };
        let last = f.frames.last().unwrap().time;
        let w = field_values(&s.model, &r, Field::Vorticity, Pick::default()).unwrap();
        assert_eq!(w.len(), r.nodes().len());
        assert!(!w.is_empty() && w.iter().all(|v| v.is_finite()));
        let speed = field_values(&s.model, &r, Field::Velocity, Pick::default()).unwrap();
        let rise = fieldcraft_fv::boundary::start_factors(ramp, last).0;
        let x_min = r.nodes().iter().filter_map(|l| s.model.node(*l)).map(|n| n.xyz[0]).fold(f64::INFINITY, f64::min);
        let inflow: Vec<f64> = r
            .nodes()
            .iter()
            .zip(&speed)
            .filter(|(l, _)| s.model.node(**l).is_some_and(|n| (n.xyz[0] - x_min).abs() < 1e-9))
            .map(|(_, v)| *v)
            .collect();
        assert!(!inflow.is_empty());
        for v in inflow {
            assert!((v - rise).abs() < 0.1, "speed {v} at the inflow, rise {rise}");
        }
        assert!(Field::available(&r).any(|f| f == Field::Vorticity));
        let view = ResultsView::for_result(&r, &s.model);
        assert_eq!(view.contour, Some(Field::Vorticity));
        assert_eq!(view.range_min.map(|v| -v), view.range_max);
    }

    /// A finite-volume step's saved vorticity range is its bound, the multiple of U/D its model carries; without one the
    /// automatic range stands.
    #[test]
    fn a_saved_vorticity_range_bounds_the_shown_vorticity() {
        let (mut s, r, _) = solved_channel();
        let StepResult::FluidFv(f) = r.as_ref() else { panic!("not a finite-volume result") };
        let reference = f.reference.as_ref().expect("the channel has walls to set the reference length");
        let scale = reference.speed / reference.length;
        let automatic = ResultsView::for_result(&r, &s.model).range_max.unwrap();
        let mut step = s.model.step("Flow").cloned().unwrap();
        let fieldcraft_model::Procedure::FluidFv(mut flow) = step.procedure.clone() else { panic!("a finite-volume step") };
        flow.vorticity_range = Some(2.0);
        step.set_procedure(fieldcraft_model::Procedure::FluidFv(flow));
        s.model.replace_step(step).unwrap();
        let view = ResultsView::for_result(&r, &s.model);
        assert_eq!((view.range_min, view.range_max), (Some(-2.0 * scale), Some(2.0 * scale)));
        assert_ne!(view.range_max, Some(automatic), "the saved range replaces the automatic one");
        s.results_view = Some(view);
        let report = s.results_report();
        assert_eq!(report["contour"]["range_source"], "the step's saved range ±2 U/D", "{report}");
    }

    /// The first and last frames of a finite-volume step are picked by `results.frame`; one past the last is refused.
    #[test]
    fn frames_of_a_finite_volume_step_are_picked_and_played() {
        let (mut s, r, _) = solved_channel();
        let StepResult::FluidFv(f) = r.as_ref() else { panic!("not a finite-volume result") };
        let reply = s.execute("results.frame", &json!({"step": "Flow", "frame": 0})).unwrap();
        assert_eq!(reply["view"]["frame"], 0, "{reply}");
        assert_eq!(reply["frames"].as_array().map(Vec::len), Some(f.frames.len()));
        let last = f.frames.len() - 1;
        s.execute("results.frame", &json!({"step": "Flow", "frame": last})).unwrap();
        assert!(s.execute("results.frame", &json!({"step": "Flow", "frame": last + 1})).is_err());
        let first = field_values(&s.model, &r, Field::Velocity, Pick { mode: 1, frame: Some(0) }).unwrap();
        assert!(first.iter().all(|v| *v == 0.0), "the flow starts at rest");
        let animated = s.execute("results.animate", &json!({}));
        assert!(animated.is_ok(), "{animated:?}");
    }

    /// A probe at a cell's centre returns that cell's label and its stored velocity.
    #[test]
    fn a_probe_reads_the_nearest_cell() {
        let (mut s, r, _) = solved_channel();
        let StepResult::FluidFv(f) = r.as_ref() else { panic!("not a finite-volume result") };
        let i = f.cells.len() / 2;
        let e = s.model.element(f.cells[i]).unwrap();
        let mut c = [0.0; 3];
        for n in &e.nodes {
            let x = s.model.node(*n).unwrap().xyz;
            c.iter_mut().zip(x).for_each(|(a, b)| *a += b / e.nodes.len() as f64);
        }
        let reply = s.execute("solve.probe", &json!({"step": "Flow", "points": [c]})).unwrap();
        let point = &reply["points"][0];
        assert_eq!(point["cell"], f.cells[i], "{reply}");
        let u = f.frames.last().unwrap().velocity[i];
        assert_eq!(point["velocity"], json!(u.map(f64::from)));
        assert!(point["distance"].as_f64().unwrap() < 1e-9);
        assert!(s.execute("solve.probe", &json!({"step": "Flow", "points": [c], "frame": 9999})).is_err());
    }
}
