//! The driven electromagnetic step (docs/rfc/0001-phase3-driven.md): at each frequency of a
//! sweep, the field E with
//!
//! curl (1/μᵣ) curl E − k₀² εᵣ E = 0
//!
//! inside the model, k₀ = 2π f / c₀, E × n = 0 on the perfect conductors, a surface impedance on
//! the good conductors and a modal condition on each waveguide port; each port is driven in turn
//! with the others matched, and the ports' S-matrix follows. On Nédélec edge elements the weak
//! form is the complex symmetric system
//!
//! (K − k₀² M + Σ_c j k₀ η₀ / Z_c B_c + Σ_p j β_p ν_p c_p c_pᵀ) x = 2 j β_p ν_p c_p,
//!
//! K and M the cavity step's curl–curl and mass matrices, B_c = ∮ W_t,i · W_t,j dS over the faces
//! of the conductors of one metal, c_p,i = ∫ e_p · W_i dS the projection of port p's mode on the
//! unknowns and ν_p = 1/μᵣ behind the port.
//!
//! **Port.** On a port face with outward normal n and inward coordinate ζ a single transverse
//! mode e (∫ e · e dS = 1) carries an incident wave a e e^{−jβζ} and a reflected one
//! b e e^{+jβζ}. For a TE mode n × curl E = ∂E_t/∂ζ, so at the port
//! n × curl E = −jβ (a − b) e with b = cᵀ x − a, and the boundary term ∮ ν (n × curl E) · W dS of
//! the weak form gives the matrix term and the source above. The mode is TE₁₀ of the port's
//! rectangle a × b (a the broad side): e = √(2/(ab)) sin(π u / a) along the short side, with
//! β = √(k₀² εᵣ μᵣ − (π/a)²) (D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley 2012, §3.3,
//! eqs. 3.79 and 3.84), −j√((π/a)² − k₀² εᵣ μᵣ) below cutoff, where the term absorbs the
//! decaying field.
//!
//! **TEM ports.** A port whose faces are a ring between two conductors, such as a coaxial line's,
//! carries the line's TEM mode instead (`crate::tem`): e = −∇φ of the static potential between
//! them, β = k₀ √(εᵣ μᵣ) with no cutoff. It has no field along the line either, so n × curl E =
//! ∂E_t/∂ζ, the port's terms and, with Z = ω μ₀ μᵣ / β = η₀ √(μᵣ/εᵣ), the S-parameters hold as
//! they stand.
//!
//! **Coupled strips.** A port on two strips in a shield carries two TEM modes, e₁ and e₂ with
//! ∫ eᵢ · eⱼ dS = δᵢⱼ, both with the β and Z above: the strips at equal voltages (even) and what is
//! orthogonal to that (odd on identical strips). Its field is Σ (aᵢ + bᵢ) eᵢ, so n × curl E =
//! −jβ Σ (aᵢ − bᵢ) eᵢ with bᵢ = cᵢᵀ x − aᵢ: one matrix term and one source a mode, as if the port
//! were two. S has a row and a column for each, the even mode's first. Two modes of one β are
//! absorbed alike whichever orthonormal pair stands for them, as Σ cᵢ cᵢᵀ is the same for all.
//!
//! **More than one medium.** The mode of a port with several media behind it, such as a shielded
//! microstrip line's, has a field along the line too, and its own field and β at each frequency
//! ([`crate::guide`]). Then ν n × curl E = −jβ (a − b) g on the port's tangential field (a + b) e_t, with
//! g = ν (e_t + ∇w/β), e_z = j w, in place of ν e_t. Scaled to ∫ e_t · g dS = 1 it also gives b = ∫ E · g dS − a,
//! for modes of one line are orthogonal in that product. So c_p,i = ∫ g · W_i dS, the matrix
//! term is j β c cᵀ, the source 2 j β a c and the power |a|² β / (2 ω μ₀): the equations above with ν_p = 1
//! and μᵣ = 1, and for one medium (g = ν e_t) the same.
//!
//! **Conductors.** A good conductor's face holds E_t = Z_s (H × n), n into the metal,
//! Z_s = (1 + j) R_s, R_s = √(ω μ₀ μ_c / (2σ)) (Pozar eq. 1.131). With H = j curl E / (ω μ₀ μᵣ)
//! the same boundary term is j k₀ η₀ / Z_s ∮ E_t · W dS, η₀ = μ₀ c₀. Its faces are left free (the
//! cavity step holds them). The same term with Z_s replaced by the port's wave impedance is the
//! port's matched load, a check on the signs.
//!
//! **S-parameters.** A mode carries the power |a|² / (2 Z_TE), Z_TE = ω μ₀ μᵣ / β (Pozar
//! eq. 3.86), so with port p driven by a_p = 1, S_qp = b_q √Z_p / √Z_q: the waves normalised to
//! unit power, the reference planes at the ports' faces. Below a port's cutoff Z_TE is imaginary
//! and S is no power ratio; the step warns. The share of a driven port's power the model absorbs
//! is 1 − Σ |S_qp|² over the ports whose mode propagates; it has none when the driven port's own
//! mode is evanescent.
//!
//! **Faces of ports and conductors.** A port's faces belong to one port and, but for a lumped
//! port's, are faces of the model's boundary (each a triangle of one tetrahedron). A conductor's
//! faces, left free here for their surface impedance, may not be held by a perfect conductor too.
//!
//! **Faces.** Both B_c and c_p are integrated on each face with the collapsed product rule of
//! `fieldcraft_fem::quadrature` (`Rule::TriConical(3)`, exact for polynomials of degree 4), so
//! B_c is exact at both orders and c_p, whose mode is a sine, within the mesh's own error.
//!
//! **Ports in this step.** The faces of a port lie in one plane normal to a coordinate axis,
//! fill the rectangle of their extent or a ring between two conductors, and have one medium
//! behind them and no conductor inside the rectangle or between the rims, but for the two strips
//! of a coupled line, in a shield of any shape. The geometric tests take the solver's
//! [`TOLERANCE`] relative to the port's size: a node off the plane by δ tilts the mode's field,
//! and so its projection c_p, by δ / size, and a sum of face areas carries the rounding of each,
//! far below it for any face count a factor can hold; a face missing from the rectangle changes
//! the area by its own share, far above it.
//!
//! **One mode.** The condition holds TE₁₀ alone. Above the next mode's cutoff (TE₂₀ at
//! k_c = 2π/a, TE₀₁ at π/b when b > a/2) a second mode would carry power through the port
//! unabsorbed, so the step warns there; a square port, whose TE₁₀ and TE₀₁ coincide, is
//! refused. At the cutoff itself β = 0: the port term vanishes and Z_TE is infinite, so a
//! frequency whose β² is within [`TOLERANCE`] of k_c² is refused. A TEM port likewise warns above
//! the cutoff of its section's next mode, found from above ([`crate::tem`]): near it, no warning is
//! no proof of one mode. So does a port on two strips, above the mode after its two.
//!
//! **Lumped ports.** A lumped port is a flat rectangle between two conductors, l long along the gap
//! and w wide across it: a uniform resistive sheet of Z_s = R w / l, which between its ends is a
//! resistor R, with an incident wave impressed on it.
//! With the uniform field e = l̂ / √(w l) (∫ e · e dS = 1) in a mode's place and Z_s in its wave
//! impedance's, the ports' equations above hold: the sheet's current is that of the conductors'
//! condition, so its term is j k₀ η₀ / Z_s ∮ E_t · W_t dS, the source 2 j k₀ η₀ / Z_s ∫ e · W dS
//! for a = 1, b = ∫ E · e dS − a, and the wave carries the power |a|² / (2 Z_s). The port's voltage
//! is the mean of ∫ E · dl over its width, V = (1/w) ∫ E · l̂ dS = √(l/w) (a + b), so |a|² / (2 Z_s)
//! is |V_inc|² / (2R): S is the matrix of a network of ports of reference R. The term is local to
//! the port's faces and adds no dense block. It also absorbs what of the tangential field is not
//! uniform, which V does not count, so the share `absorbed` holds that power too.
//!
//! The rectangle may be a part of the model's boundary or a sheet inside the model, with the field
//! on both its sides. There E_t is the same on the two sides and n × (H₂ − H₁) = J_s, n from side 1
//! to side 2 (Pozar §1.3), with J_s = E_t / Z_s by Ohm's law. The weak form's boundary terms of the two
//! sides are ∮ (n × ν curl E) · W dS of opposite n, so together they hold that jump: the one term
//! j k₀ η₀ / Z_s ∮ E_t · W_t dS, over the sheet once, and the same source. On the boundary H is 0
//! beyond the sheet, the magnetic wall of a free face, and the jump is the field's own H.
//!
//! The gap's two ends lie on conductors and no other edge of the port does, for a conductor along
//! a side of the gap or across it shorts it. The mean over a side d of a wave of phase k d along it
//! is sin(k d / 2) / (k d / 2) ≈ 1 − (k d)² / 24 of the wave: the step warns where that loses more
//! than [`LUMPED_LOSS`], the port being no lumped element there.
//!
//! **Size.** Each waveguide port adds the dense block c_p c_pᵀ to the matrix, those of its modes on the same entries. Its
//! entries count against the factor's cap ([`Limits::max_factor_entries`]): a port face too
//! large for it is refused, not left to grow the factor without bound.
//!
//! **Open space** (docs/rfc/0001-phase4-open.md). A step may instead be driven by its sources,
//! a Hertzian dipole's load −jωμ₀ N(r₀) · I l and a plane wave's scattered-field load
//! ([`crate::excitation`]), with the field radiating out of the model through
//!
//! - an absorbing boundary: n × curl E + j k n × (n × E) = 0 (A. F. Peterson, Microwave Opt.
//!   Technol. Lett. 1(2):62–64, 1988), the conductors' term with the medium's wave impedance in
//!   place of Z_s, so j k₀ √(εᵣ/μᵣ) ∮ E_t · W dS on its faces (one more face term of the edge
//!   system, `Impedance::Open`);
//! - a matched layer: a shell of elements round the box of the rest, whose ν and ε become ν Λ⁻¹
//!   and ε Λ with Λ = diag(s_y s_z / s_x, s_z s_x / s_y, s_x s_y / s_z) (Z. S. Sacks, D. M.
//!   Kingsland, R. Lee, J.-F. Lee, IEEE Trans. Antennas Propag. 43(12):1460–1463, 1995), each
//!   stretch graded across its slab ([`fieldcraft_fem::pml::Profile`]). Λ varies over an element
//!   and with k₀, so the layer's matrices are built at each frequency by the conical rule of
//!   [`EdgeTet::weighted`] and added to the frequency's matrix in place
//!   (`EdgeSystem::add_medium`); the volume matrices leave the layer out.
//!
//! A plane wave's unknown is the scattered field, so a wall of a scatterer would hold
//! E_s × n = −E_inc × n rather than zero; walls are taken only behind the layer for now, and
//! the layer's material must be vacuum (refused otherwise: the stretch is graded for k₀). Ports and sources do not drive one step together.
//!
//! **Far field.** [`solve_driven_with`] samples the solution on a box ([`box_surface`],
//! [`locate`], [`evaluate`]) in the elements outside the layer and transforms it ([`Huygens`]): the
//! power out, and per direction r e^{jkr} (E_θ, E_φ), the directivity and, for one plane wave,
//! the bistatic cross-section 4π |r E_s|² / |E₀|².
//!
//! A step driven by its ports has one far field per port, that port alone driven and the others
//! matched, its field scaled to 1 W of incident power: a wave a = 1 carries 1 / (2 Z) with Z the
//! port's wave impedance (or a lumped port's Z_s), so the scale is √(2 Z). Beside the directivity
//! 4πU / P_rad a direction has the gain 4πU / P_acc, P_acc = 1 − |S_pp|² the power the port accepts,
//! and the realized gain 4πU / P_inc (IEEE Std 145; C. A. Balanis, Antenna Theory, 4th ed., Wiley
//! 2016, ch. 2), so realized gain = (1 − |S_pp|²) gain.
//!
//! P_acc is exact for the discrete problem, not only in the limit of a fine mesh. With port p driven
//! by a = 1 the system is A x = 2 j g c, c its projection, g = β ν (k₀ η₀ / Z_s for a lumped port) and
//! cᵀ x = 1 + S_pp. A is symmetric with the imaginary part g c cᵀ + L, L what every other term loses
//! (the absorbing faces, the metal, the other ports, the matched layer, a lumped port's non-uniform
//! field). The imaginary part of xᴴ A x = 2 j g xᴴ c is therefore g |1 + S_pp|² + xᴴ L x =
//! 2 g (1 + Re S_pp), and so 1 − |S_pp|² = xᴴ L x / g. A computed x leaves a residual r = 2 j g c − A x,
//! which adds Im(xᴴ r) / g to the right side: rounding alone, up to Σ |xᵢ| |rᵢ| / g. Forming S_pp = cᵀ x − 1
//! and its square rounds too. An accepted power within the bound on both ([`accepted_rounding`]) cannot be
//! told from none, and has no gain.
//!
//! A port of several modes takes back what leaves through any of them: with mode p driven, P_acc =
//! 1 − Σ |S_qp|² over the modes q of p's port. L then holds their terms g_q c_q c_qᵀ, and xᴴ c_q c_qᵀ x =
//! |c_qᵀ x|² with c_qᵀ x = S_qp for q ≠ p, all in unit power, so the identity stands with those terms
//! moved to the left side.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::frame::{Vec3, add, cross, dot, scale, sub};
use fieldcraft_fem::nedelec::{Barycentric, EDGES, EdgeTet, FACES, Role};
use fieldcraft_fem::pml::{Profile, box_tensor, quotient};
use fieldcraft_model::{BoundaryCondition, Load, Model, Procedure};
use num_complex::Complex64;

use crate::analysis::{Stats, TOLERANCE};
use crate::cavity::{SPEED_OF_LIGHT, Tet, VACUUM_PERMEABILITY, factor_error};
use crate::cholesky::{FactorError, UpperColumns};
use crate::edges::{EdgeSystem, Face, Impedance, faces_of_tet, geometry};
use crate::excitation::{PlaneWave, dipole_load};
use crate::guide::{GuideMode, Section, quadratic};
use crate::ldlt::LdltFactor;
use crate::radiation::{FieldElement, Huygens, SurfacePoint, box_surface, evaluate, locate, surface_points};
use crate::sparse::{Csr, add_entry};
use crate::tem::{TemModes, Triangle};
use crate::{Error, Limits, Result};

/// One frequency of the sweep.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct DrivenPoint {
    /// Frequency, Hz.
    pub frequency: f64,
    /// S\[q\]\[p\]: the wave leaving port q when port p is driven, as (real, imaginary); ports in
    /// [`DrivenResult::ports`]' order, a port of two modes counting as two.
    pub s: Vec<Vec<[f64; 2]>>,
    /// Each port mode's propagation constant β, 1/m, as (real, imaginary): real above cutoff,
    /// negative imaginary below it; `None` for a lumped port, which has no mode.
    pub beta: Vec<Option<[f64; 2]>>,
    /// For each driven port p, the share of its incident power the model absorbs:
    /// 1 − Σ_q |S_qp|² over the ports q whose mode propagates (an evanescent mode carries no
    /// power away). `None` when p's own mode is below cutoff: it brings no power in.
    pub absorbed: Vec<Option<f64>>,
    /// The far field of a step driven by its sources, when it was asked for
    /// ([`FarFieldRequest`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub far_field: Option<FarFieldPoint>,
    /// The far fields of a step driven by its ports, in [`DrivenResult::ports`] order.
    /// `None` means that no far field was requested; an entry with no far field is a port below
    /// cutoff, which brings in no power.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub port_far_fields: Option<Vec<PortFarField>>,
}

/// Where a far field is wanted: a box round the sources and scatterers, inside the model and
/// clear of its matched layer, sampled by composite Gauss–Legendre rules of `points` per
/// direction on `panels` (along x, y, z) of each face ([`box_surface`]), and the directions.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FarFieldRequest {
    /// The box's corners, m.
    pub min: Vec3,
    pub max: Vec3,
    /// 4 per face side and 4 points per panel side unless given.
    #[serde(default = "four_panels")]
    pub panels: [usize; 3],
    #[serde(default = "four_points")]
    pub points: usize,
    /// The directions (θ, φ), radians: θ from +z, φ from +x towards +y.
    pub angles: Vec<[f64; 2]>,
}

fn four_panels() -> [usize; 3] {
    [4; 3]
}

fn four_points() -> usize {
    4
}

/// The most directions one request may ask for.
pub const MAX_ANGLES: usize = 1 << 16;

/// The far field at one frequency.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct FarFieldPoint {
    /// The power out through the box, W: what the sources radiate, or what the model scatters.
    pub power: f64,
    /// One entry per direction of the request, in its order.
    pub pattern: Vec<PatternPoint>,
}

/// The far field in one direction.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PatternPoint {
    /// The direction, radians.
    pub theta: f64,
    pub phi: f64,
    /// r e^{jkr} E_θ and r e^{jkr} E_φ, V, as (real, imaginary).
    pub e_theta: [f64; 2],
    pub e_phi: [f64; 2],
    /// 4π U / P; `None` when no power leaves the box.
    pub directivity: Option<f64>,
    /// With a single plane wave, the bistatic radar cross-section 4π |r E_s|² / |E₀|², m².
    pub cross_section: Option<f64>,
    /// Gain (IEEE Std 145), 4πU / accepted power, for a port-driven far field; `None` when the port
    /// accepts no power.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gain: Option<f64>,
    /// Realized gain (IEEE Std 145), 4πU / incident power, for a port-driven far field.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub realized_gain: Option<f64>,
}

/// One driven port mode's far field at a frequency, in [`DrivenResult::ports`]' order. The field is absent below cutoff.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PortFarField {
    /// The port number, as in [`DrivenResult::ports`].
    pub port: u32,
    /// The field when this mode of the port alone is driven with 1 W incident power.
    pub far_field: Option<FarFieldPoint>,
}

/// An S-parameter (real, imaginary) as its magnitude and angle (radians), with the portable
/// `libm` functions so the numbers are the same on every platform; `hypot` neither overflows for
/// large parts nor underflows for tiny ones.
pub fn magnitude_and_phase([re, im]: [f64; 2]) -> (f64, f64) {
    (libm::hypot(re, im), libm::atan2(im, re))
}

/// An S-parameter (real, imaginary) as 20 log₁₀ |S| (dB) and its angle (radians), by
/// [`magnitude_and_phase`]; a zero magnitude gives the smallest normal number's level rather
/// than −∞, and every other magnitude, subnormal ones too, its own. Finite parts whose magnitude
/// passes `f64::MAX` still give a finite level, from the larger part m and the smaller n:
/// 20 log₁₀ m + 10 log₁₀ (1 + (n/m)²).
pub fn decibels_and_phase(s: [f64; 2]) -> [f64; 2] {
    let (magnitude, phase) = magnitude_and_phase(s);
    let level = if magnitude == 0.0 {
        20.0 * libm::log10(f64::MIN_POSITIVE)
    } else if magnitude.is_finite() {
        20.0 * libm::log10(magnitude)
    } else {
        let [re, im] = s.map(f64::abs);
        let (m, n) = if re >= im { (re, im) } else { (im, re) };
        20.0 * libm::log10(m) + 10.0 * libm::log10(1.0 + (n / m) * (n / m))
    };
    [level, phase]
}

/// A port's mode.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PortMode {
    /// The port's number (its boundary condition's `port`).
    pub port: u32,
    /// The mode's name: `TE10` of a rectangle, `TEM` of a ring between two conductors, or
    /// [`LUMPED`] for a lumped port. A port on two strips in a shield has two entries of its
    /// number, [`TEM_EVEN`] and then [`TEM_ODD`].
    pub mode: String,
    /// The broad and the narrow side of the port's rectangle, or of a ring's extent, m; a
    /// lumped port's width across the gap and the gap's length.
    pub width: f64,
    pub height: f64,
    /// The cutoff frequency, Hz; 0 for TEM, `None` for a lumped port.
    pub cutoff: Option<f64>,
    /// The next mode's cutoff frequency, Hz: above it the port holds its mode alone no more. A
    /// TEM port's is estimated on its faces' mesh, from above: a little below it the port may
    /// already carry two modes, with no warning. `None` for a lumped port.
    pub next_cutoff: Option<f64>,
    /// A lumped port's reference resistance R, Ω; `None` for a mode.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resistance: Option<f64>,
}

/// The names in [`PortMode::mode`] of the two TEM modes of a port on two strips: the strips at
/// equal voltages, and the mode orthogonal to it.
pub const TEM_EVEN: &str = "TEM even";
pub const TEM_ODD: &str = "TEM odd";

/// A lumped port's name in [`PortMode::mode`].
pub const LUMPED: &str = "lumped";

/// The share of a wave's amplitude a lumped port's mean over a side may lose to the wave's phase
/// before the step warns: 1 %, which (k d)² / 24 reaches at d ≈ λ / 13 (the module's docs).
const LUMPED_LOSS: f64 = 0.01;

/// What a driven step computes.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct DrivenResult {
    pub step: String,
    /// The ports' modes, by ascending port number: one a port, two for a port on two strips.
    pub ports: Vec<PortMode>,
    /// The sweep, by ascending frequency.
    pub points: Vec<DrivenPoint>,
    /// The order of the edge elements.
    pub order: u8,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

impl DrivenResult {
    /// The places in [`DrivenResult::ports`], and so the rows of S, of port `number`'s modes, in order:
    /// mode number k, from 1, is the k-th. Empty when there is no such port.
    pub fn modes_of(&self, number: u32) -> Vec<usize> {
        self.ports.iter().enumerate().filter(|(_, p)| p.port == number).map(|(row, _)| row).collect()
    }

    /// The mode number of each place in [`DrivenResult::ports`], from 1 within its port; `None` when every
    /// port has one mode, which its number alone names.
    pub fn mode_numbers(&self) -> Option<Vec<u32>> {
        let mut seen: BTreeMap<u32, u32> = BTreeMap::new();
        let numbers: Vec<u32> = self
            .ports
            .iter()
            .map(|p| {
                let n = seen.entry(p.port).or_insert(0);
                *n = n.saturating_add(1);
                *n
            })
            .collect();
        numbers.iter().any(|n| *n > 1).then_some(numbers)
    }
}

/// What a port's dense entry weighs against the factor's cap, which counts entries of 8 bytes.
/// A port couples every unknown on the slots its modes reach (all of a slot's, two an edge at
/// order 2), and each such entry is held four times before the factor checks its own size: in K
/// and M (a column index and a real value, 16 bytes each), and in the sweep's complex matrix and
/// its upper columns (a column index and a complex value, 24 bytes each), 80 bytes in all. The
/// pattern keeps each pair of those slots for the whole sweep too (an index, one unit).
const DENSE_WEIGHT: usize = 10;

/// A port: its faces and its mode. A port on two strips is two of them, of one number and the
/// same faces.
struct Port {
    number: u32,
    faces: Vec<Face>,
    /// The longer and the shorter side of the faces' extent; a lumped port's side across the gap
    /// and the gap.
    width: f64,
    height: f64,
    mode: Mode,
    nu: f64,
    eps: f64,
    /// The elements on the faces, by place: on both sides of a sheet inside the model.
    behind: BTreeSet<usize>,
}

/// A port's mode.
enum Mode {
    /// TE₁₀ of a rectangle: the axis across the broad side, the axis of the field, and the broad
    /// side's lower edge.
    Te10 { across: usize, along: usize, start: f64 },
    /// A ring's TEM mode or one of the two of two strips in a shield: its name in a result and its
    /// field by the place of the port's faces.
    Tem { name: &'static str, field: Vec<[Vec3; 3]>, next_cutoff2: f64 },
    /// The mode of a section of more than one medium: its field and β are found at each frequency.
    Guide(Box<Section>),
    /// A lumped port: the axis of the gap, which way along it the voltage counts (±1), and R.
    Lumped { along: usize, sign: f64, resistance: f64 },
}

/// What a port's terms are made of at one frequency.
#[derive(Clone, Copy)]
enum PortWave {
    /// A mode's propagation constant β, 1/m.
    Mode(Complex64),
    /// A lumped port's sheet impedance Z_s, Ω per square.
    Sheet(f64),
}

impl PortWave {
    /// β of a mode; a lumped port has none.
    fn beta(self) -> Option<Complex64> {
        match self {
            PortWave::Mode(beta) => Some(beta),
            PortWave::Sheet(_) => None,
        }
    }
}

/// The names in [`PortMode::mode`] of the mode of a port of more than one medium: round a strip in a
/// shield, without cutoff, and in a guide with no conductor inside it.
pub const QUASI_TEM: &str = "quasi-TEM";
pub const HYBRID: &str = "hybrid";

fn guide_name(section: &Section) -> &'static str {
    if section.has_strip() { QUASI_TEM } else { HYBRID }
}

/// What a boundary condition asks of a port: its number, and for a lumped one R and the gap's
/// direction.
#[derive(Clone, Copy)]
struct Request {
    number: u32,
    lumped: Option<(f64, Vec3)>,
}

impl Port {
    /// e at a point of the port's face at place `face`: `p`, barycentric `l` in its element.
    fn mode_field(&self, face: usize, l: &Barycentric, p: Vec3) -> Vec3 {
        match &self.mode {
            Mode::Te10 { across, along, start } => {
                let u = p.get(*across).copied().unwrap_or(0.0) - start;
                let amplitude = (2.0 / (self.width * self.height)).sqrt() * libm::sin(std::f64::consts::PI * u / self.width);
                std::array::from_fn(|k| if k == *along { amplitude } else { 0.0 })
            }
            Mode::Lumped { along, sign, .. } => {
                let amplitude = sign * self.uniform();
                std::array::from_fn(|k| if k == *along { amplitude } else { 0.0 })
            }
            Mode::Tem { field, .. } => match (self.faces.get(face), field.get(face)) {
                (Some(face), Some(field)) => {
                    face.corners.iter().zip(field).fold([0.0; 3], |e, (k, v)| add(e, scale(*v, l.get(*k).copied().unwrap_or(0.0))))
                }
                _ => [0.0; 3],
            },
            // Its field is not one field for the sweep ([`guide_projection`]).
            Mode::Guide(_) => [0.0; 3],
        }
    }

    /// The mode's name in a result.
    fn result_name(&self) -> &'static str {
        match self.mode {
            Mode::Te10 { .. } => "TE10",
            Mode::Tem { name, .. } => name,
            Mode::Guide(ref section) => guide_name(section),
            Mode::Lumped { .. } => LUMPED,
        }
    }

    /// The mode's name in a message.
    fn display_name(&self) -> &'static str {
        match self.mode {
            Mode::Te10 { .. } => "TE₁₀",
            Mode::Tem { name, .. } => name,
            Mode::Guide(ref section) => guide_name(section),
            Mode::Lumped { .. } => LUMPED,
        }
    }

    /// The uniform field's size 1 / √(w l), without the product, which underflows on a tiny port.
    fn uniform(&self) -> f64 {
        1.0 / (self.width.sqrt() * self.height.sqrt())
    }

    /// A lumped port's sheet impedance Z_s = R w / l, Ω per square; `None` for a mode.
    fn sheet(&self) -> Option<f64> {
        match self.mode {
            Mode::Lumped { resistance, .. } => Some(resistance * (self.width / self.height)),
            _ => None,
        }
    }

    /// k_c², 1/m²: 0 for a lumped port, which has none.
    fn cutoff2(&self) -> f64 {
        match &self.mode {
            Mode::Guide(section) => section.cutoff2,
            Mode::Te10 { .. } => {
                let k = std::f64::consts::PI / self.width;
                k * k
            }
            Mode::Tem { .. } | Mode::Lumped { .. } => 0.0,
        }
    }

    /// The next mode's k_c²: TE₂₀'s (2π/a)², or TE₀₁'s (π/b)² when b > a/2; a ring's own; 0 for
    /// a lumped port, which has none.
    fn next_cutoff2(&self) -> f64 {
        match &self.mode {
            Mode::Te10 { .. } => {
                let (k20, k01) = (2.0 * std::f64::consts::PI / self.width, std::f64::consts::PI / self.height);
                (k20 * k20).min(k01 * k01)
            }
            Mode::Tem { next_cutoff2, .. } => *next_cutoff2,
            Mode::Guide(section) => section.next_cutoff2,
            Mode::Lumped { .. } => 0.0,
        }
    }

    /// The cutoff frequency of a k_c², Hz.
    fn hz(&self, cutoff2: f64) -> f64 {
        SPEED_OF_LIGHT * (cutoff2 * self.nu / self.eps).sqrt() / (2.0 * std::f64::consts::PI)
    }

    /// β at k₀ of a mode in one medium: real above cutoff, negative imaginary below.
    fn beta(&self, k0: f64) -> Complex64 {
        let d = k0 * k0 * self.eps / self.nu - self.cutoff2();
        if d >= 0.0 { Complex64::new(d.sqrt(), 0.0) } else { Complex64::new(0.0, -(-d).sqrt()) }
    }

    /// The port's wave at k₀: its sheet for a lumped port, β for a mode.
    fn wave(&self, k0: f64) -> PortWave {
        self.sheet().map_or_else(|| PortWave::Mode(self.beta(k0)), PortWave::Sheet)
    }
}

/// A port's shape, mode and medium from its faces: one [`Port`] a mode.
fn port(request: Request, name: &str, faces: Vec<Face>, system: &EdgeSystem, elements: &[EdgeTet], degree: u8, limits: &Limits) -> Result<Vec<Port>> {
    let Request { number, lumped } = request;
    let tets = &system.tets;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut area = 0.0;
    let mut medium: Option<(f64, f64)> = None;
    let mut mixed = false;
    for face in &faces {
        let (Some(t), Some(e)) = (tets.get(face.tet), elements.get(face.tet)) else {
            return Err(Error::Internal("a port face's element out of range".into()));
        };
        let g = geometry(e, face, t.label)?;
        let corners = e.corners();
        for k in face.corners {
            if let Some(p) = corners.get(k) {
                lo = [0, 1, 2].map(|d| lo[d].min(p[d]));
                hi = [0, 1, 2].map(|d| hi[d].max(p[d]));
            }
        }
        area += g.area;
    }
    let behind = system.behind(&faces)?;
    for t in behind.iter().filter_map(|i| tets.get(*i)) {
        match medium {
            // A lumped port's sheet does not depend on the medium: the slowest wave's, for its size.
            Some((nu, eps)) if lumped.is_some() => {
                if t.eps / t.nu > eps / nu {
                    medium = Some((t.nu, t.eps));
                }
            }
            Some((nu, eps)) if nu != t.nu || eps != t.eps => {
                mixed = true;
            }
            _ => medium = Some((t.nu, t.eps)),
        }
    }
    let Some((nu, eps)) = medium else {
        return Err(Error::Invalid(format!("port `{name}`: its set has no faces")));
    };
    // The plane: the axis along which the faces have no extent, to the module's tolerance.
    let extent = [0, 1, 2].map(|d| hi[d] - lo[d]);
    let size = extent.iter().copied().fold(0.0, f64::max);
    let Some(axis) = (0..3).find(|d| extent.get(*d).is_some_and(|t| *t <= TOLERANCE * size)) else {
        return Err(Error::NotSupported(format!(
            "port `{name}`: its faces do not lie in one plane normal to a coordinate axis (ports in the axis planes only, for now)"
        )));
    };
    let others: Vec<usize> = (0..3).filter(|d| *d != axis).collect();
    let [u, v] = others[..] else { return Err(Error::Internal("axes".into())) };
    let (eu, ev) = (extent.get(u).copied().unwrap_or(0.0), extent.get(v).copied().unwrap_or(0.0));
    // Two strips in a shield and a ring between two conductors are a line's port; anything else
    // has to be a rectangle.
    let triangles = triangles(&faces, tets, elements)?;
    if let Some((resistance, direction)) = lumped {
        let edges = rectangle(name, &triangles, area, (lo, hi), [u, v], "a lumped port is a flat rectangle")?;
        // The gap's axis: the side `direction` runs along, compared after scaling by its largest
        // part, so its length does not matter.
        let largest = direction.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        let part = |d: usize| direction.get(d).copied().unwrap_or(0.0) / largest;
        let runs = |d: usize| (0..3).all(|k| if k == d { part(k).abs() == 1.0 } else { part(k).abs() <= TOLERANCE });
        let Some(along) = [u, v].into_iter().find(|d| runs(*d)) else {
            return Err(Error::Invalid(format!(
                "lumped port `{name}`: its direction {direction:?} does not run along a side of its faces, from one conductor to the other"
            )));
        };
        let end = |x: Vec3, bound: Vec3| matches!((x.get(along), bound.get(along)), (Some(c), Some(b)) if (c - b).abs() <= TOLERANCE * size);
        // Whether an edge lies in an end of the gap, and whether on a conductor.
        let (mut open, mut shorted) = (false, false);
        for (nodes, (_, [p, q])) in &edges {
            let at_end = [lo, hi].into_iter().any(|bound| end(*p, bound) && end(*q, bound));
            let held = system.conductor_edge(nodes);
            open |= at_end && !held;
            shorted |= held && !at_end;
        }
        // The open end first: a direction along the wrong side gives both.
        if open {
            return Err(Error::Invalid(format!(
                "lumped port `{name}`: an end of its gap is not on a conductor (a perfect_conductor or conductor boundary condition); its direction runs from one conductor to the other"
            )));
        }
        if shorted {
            return Err(Error::Invalid(format!(
                "lumped port `{name}`: a conductor runs along a side of its gap or across it, which shorts the port; only the gap's two ends lie on conductors"
            )));
        }
        let (across, gap) = if along == u { (ev, eu) } else { (eu, ev) };
        let mode = Mode::Lumped { along, sign: part(along).signum(), resistance };
        return Ok(vec![Port { number, faces, width: across, height: gap, mode, nu, eps, behind }.finite(name)?]);
    }
    if mixed {
        let media = faces
            .iter()
            .map(|f| tets.get(f.tet).map(|t| [t.nu, t.eps]).ok_or_else(|| Error::Internal("a port face's element out of range".into())))
            .collect::<Result<Vec<_>>>()?;
        let section = Section::new(name, &triangles, &media, axis, |e| system.conductor_edge(&e), degree, limits)?;
        // ν and ε are within the section's own fields: the port's terms take vacuum's.
        let (width, height, mode) = (eu.max(ev), eu.min(ev), Mode::Guide(Box::new(section)));
        return Ok(vec![Port { number, faces, width, height, mode, nu: 1.0, eps: 1.0, behind }.finite(name)?]);
    }
    let line = |mode_name: &'static str, field: Vec<[Vec3; 3]>, next_cutoff2: f64| {
        let mode = Mode::Tem { name: mode_name, field, next_cutoff2 };
        Port { number, faces: faces.clone(), width: eu.max(ev), height: eu.min(ev), mode, nu, eps, behind: behind.clone() }.finite(name)
    };
    if let Some(strips) = crate::tem::find_coupled(name, &triangles, axis, |e| system.conductor_edge(&e))? {
        let TemModes { fields: [even, odd], next_cutoff2, .. } = crate::tem::solve_coupled(&triangles, &strips, degree, limits)?;
        return Ok(vec![line(TEM_EVEN, even, next_cutoff2)?, line(TEM_ODD, odd, next_cutoff2)?]);
    }
    if let Some(ring) = crate::tem::find_ring(name, &triangles, axis, |e| system.conductor_edge(&e))? {
        let TemModes { fields: [field], next_cutoff2, .. } = crate::tem::solve(&triangles, &ring, degree, limits)?;
        return Ok(vec![line("TEM", field, next_cutoff2)?]);
    }
    let edges =
        rectangle(name, &triangles, area, (lo, hi), [u, v], "nor a ring between two conductors (rectangular and two-conductor ports only, for now)")?;
    // A strip, a septum or another thin conductor leaves the faces whole, but not their mode TE₁₀.
    if edges.iter().any(|(nodes, (count, _))| *count == 2 && system.conductor_edge(nodes)) {
        return Err(Error::NotSupported(format!(
            "port `{name}`: a conductor meets its faces inside their rectangle, so its mode is not a rectangular guide's TE₁₀ (an empty rectangle only, for now)"
        )));
    }
    if (eu - ev).abs() <= TOLERANCE * size {
        return Err(Error::NotSupported(format!(
            "port `{name}`: a square port's TE₁₀ and TE₀₁ have one cutoff, and a single-mode port cannot tell them apart"
        )));
    }
    // TE₁₀: the field along the narrow side, varying across the broad one.
    let (across, along, width, height) = if eu >= ev { (u, v, eu, ev) } else { (v, u, ev, eu) };
    let start = lo.get(across).copied().unwrap_or(0.0);
    Ok(vec![Port { number, faces, width, height, mode: Mode::Te10 { across, along, start }, nu, eps, behind }.finite(name)?])
}

/// The edges of a port's faces, each by its sorted labels: how many faces hold it and its ends.
type FaceEdges = BTreeMap<[u32; 2], (u32, [Vec3; 2])>;

/// The edges of `triangles`, of total `area`, if they tile the rectangle from `lo` to `hi` along
/// the axes `u` and `v`; `other` ends the message of faces that do not fill it.
fn rectangle(name: &str, triangles: &[Triangle], area: f64, (lo, hi): (Vec3, Vec3), [u, v]: [usize; 2], other: &str) -> Result<FaceEdges> {
    let extent = |d: usize| hi.get(d).copied().unwrap_or(0.0) - lo.get(d).copied().unwrap_or(0.0);
    let (eu, ev) = (extent(u), extent(v));
    let size = eu.max(ev);
    if !((area - eu * ev).abs() <= TOLERANCE * eu * ev && eu > 0.0 && ev > 0.0) {
        return Err(Error::NotSupported(format!("port `{name}`: its faces do not fill the rectangle of their extent, {other}")));
    }
    // The area alone cannot see a gap that an overlap fills: the faces must also join edge to
    // edge, each edge on one or two of them, and an edge on one only lies on the rectangle's rim.
    let mut edges = FaceEdges::new();
    for t in triangles {
        let ([a, b, c], [pa, pb, pc]) = (t.labels, t.corners);
        for ((m, p), (n, q)) in [((a, pa), (b, pb)), ((b, pb), (c, pc)), ((a, pa), (c, pc))] {
            edges.entry([m.min(n), m.max(n)]).or_insert((0, [p, q])).0 += 1;
        }
    }
    let sides = [(u, lo), (u, hi), (v, lo), (v, hi)].map(|(d, bound)| (d, bound.get(d).copied().unwrap_or(0.0)));
    let on = |x: Vec3, (d, bound): (usize, f64)| x.get(d).is_some_and(|c| (c - bound).abs() <= TOLERANCE * size);
    for (count, [p, q]) in edges.values() {
        let on_rim = sides.iter().any(|side| on(*p, *side) && on(*q, *side));
        if *count > 2 || (*count == 1 && !on_rim) {
            return Err(Error::NotSupported(format!(
                "port `{name}`: its faces overlap or leave a gap (an edge on {count} of them inside the rectangle); a port's faces tile its rectangle"
            )));
        }
    }
    Ok(edges)
}

/// The faces' triangles, their corners in each face's order.
fn triangles(faces: &[Face], tets: &[Tet], elements: &[EdgeTet]) -> Result<Vec<Triangle>> {
    faces
        .iter()
        .map(|face| {
            let (Some(t), Some(e)) = (tets.get(face.tet), elements.get(face.tet)) else {
                return Err(Error::Internal("a port face's element out of range".into()));
            };
            let mut labels = t.corners;
            labels.sort_unstable();
            let corners = e.corners();
            let at = |k: usize| labels.get(k).copied().zip(corners.get(k).copied());
            let [Some(a), Some(b), Some(c)] = face.corners.map(at) else {
                return Err(Error::Internal("a port face's corner out of range".into()));
            };
            Ok(Triangle { labels: [a.0, b.0, c.0], corners: [a.1, b.1, c.1] })
        })
        .collect()
}

impl Port {
    /// The port, if its sides and both cutoffs are finite numbers. A side small enough, or a
    /// medium extreme enough, overflows k_c² or the cutoff frequency; such a port is refused
    /// rather than solved into a result the results file cannot hold.
    fn finite(self, name: &str) -> Result<Port> {
        let values = [self.width, self.height, self.hz(self.cutoff2()), self.hz(self.next_cutoff2())];
        let field = match &self.mode {
            Mode::Te10 { .. } | Mode::Guide(_) => true,
            Mode::Tem { field, .. } => field.iter().flatten().flatten().all(|v| v.is_finite()),
            Mode::Lumped { .. } => self.uniform().is_finite() && self.sheet().is_some_and(|z| z.is_finite() && z > 0.0),
        };
        if !(field && values.iter().all(|v| v.is_finite())) {
            return Err(Error::Invalid(format!(
                "port `{name}`: its sides or cutoff frequencies are not finite numbers (a side too small or a medium too extreme)"
            )));
        }
        Ok(self)
    }
}

/// The unknowns on `port`'s faces, each with ∫ g · W dS of the mode `mode` of its section, or with 0
/// without one: every unknown that has a tangential field there, whatever the frequency.
fn guide_projection(port: &Port, mode: Option<&GuideMode>, system: &EdgeSystem, elements: &[EdgeTet]) -> Result<BTreeMap<usize, f64>> {
    let mut c: BTreeMap<usize, f64> = BTreeMap::new();
    for (place, face) in port.faces.iter().enumerate() {
        let (Some(t), Some(e)) = (system.tets.get(face.tet), elements.get(face.tet)) else {
            return Err(Error::Internal("a port face's element out of range".into()));
        };
        let dofs = system.dofs(face.tet)?;
        let on = |corners: &[usize]| corners.iter().all(|k| face.corners.contains(k));
        let reached: Vec<(usize, usize)> = dofs
            .into_iter()
            .enumerate()
            .filter(|(k, _)| match e.order().role(*k) {
                Some(Role::Whitney { edge } | Role::Gradient { edge }) => EDGES.get(edge).is_some_and(|c| on(c)),
                Some(Role::Face { face, .. }) => FACES.get(face).is_some_and(|c| on(c)),
                None => false,
            })
            .collect();
        for (_, d) in &reached {
            c.entry(*d).or_default();
        }
        let Some(mode) = mode else { continue };
        let field = mode.field.get(place).ok_or_else(|| Error::Internal("a port face without a mode's field".into()))?;
        let g = geometry(e, face, t.label)?;
        for (l, _, w) in &g.points {
            let value = quadratic(field, face.corners.map(|k| l.get(k).copied().unwrap_or(0.0)));
            let functions = e.values(*l);
            for (k, d) in &reached {
                *c.entry(*d).or_default() += w * g.area * functions.get(*k).map_or(0.0, |v| dot(value, *v));
            }
        }
    }
    Ok(c)
}

/// The box round `elements`' corners.
fn bounds<'a>(elements: impl Iterator<Item = &'a EdgeTet>) -> (Vec3, Vec3) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in elements.flat_map(|e| e.corners()) {
        for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
            (*l, *h) = (l.min(x), h.max(x));
        }
    }
    (lo, hi)
}

/// A perfectly matched layer round the box of the rest of the model (docs/rfc/0001-phase4-open.md
/// §1.2): on each side of each axis, a slab as thick as the gap between that box and the box of
/// every element, graded for the layer's reflection.
struct Layer {
    /// The layer's elements, by place in the step's tetrahedra, with their ν and ε.
    members: BTreeMap<usize, (f64, f64)>,
    /// The inner box.
    lo: Vec3,
    hi: Vec3,
    /// Each axis's slabs below and above the inner box; `None` where the layer has no thickness.
    slabs: [[Option<Profile>; 2]; 3],
}

impl Layer {
    fn new(name: &str, members: BTreeSet<usize>, reflection: f64, tets: &[Tet], elements: &[EdgeTet]) -> Result<Layer> {
        if members.len() == elements.len() {
            return Err(Error::Invalid(format!("matched layer `{name}` takes every element: it is a shell round the rest of the model")));
        }
        let (outer_lo, outer_hi) = bounds(elements.iter());
        let (lo, hi) = bounds(elements.iter().enumerate().filter(|(i, _)| !members.contains(i)).map(|(_, e)| e));
        let slab = |d: f64| {
            if d > 0.0 { Profile::new(d, reflection).map(Some).map_err(|e| Error::Invalid(format!("matched layer `{name}`: {e}"))) } else { Ok(None) }
        };
        let mut slabs = [[None; 2]; 3];
        for (s, ((l, ol), (h, oh))) in slabs.iter_mut().zip(lo.iter().zip(outer_lo).zip(hi.iter().zip(outer_hi))) {
            *s = [slab(l - ol)?, slab(oh - h)?];
        }
        // Each member lies beyond the inner box: its centre is outside it along some axis. It is
        // vacuum: the stretch is graded for k₀, a medium's wavenumber differs.
        for &m in &members {
            let (Some(e), Some(t)) = (elements.get(m), tets.get(m)) else { return Err(Error::Internal("a layer element out of range".into())) };
            if !t.is_vacuum() {
                return Err(Error::NotSupported(format!(
                    "matched layer `{name}`: element {} is of a material other than vacuum; the layer is graded for vacuum, for now",
                    t.label
                )));
            }
            if e.point([0.25; 4]).iter().zip(lo.iter().zip(hi)).all(|(x, (l, h))| x > l && *x < h) {
                return Err(Error::Invalid(format!(
                    "matched layer `{name}`: element {} lies inside the box of the rest of the model; the layer is a shell round it",
                    t.label
                )));
            }
        }
        let members = members
            .into_iter()
            .map(|m| tets.get(m).map(|t| (m, (t.nu, t.eps))).ok_or_else(|| Error::Internal("a layer element out of range".into())))
            .collect::<Result<_>>()?;
        Ok(Layer { members, lo, hi, slabs })
    }

    /// Whether the tetrahedron at place `i` is the layer's.
    fn contains(&self, i: usize) -> bool {
        self.members.contains_key(&i)
    }

    /// Adds the layer's elements to the matrix `a` of the free unknowns at `k0`
    /// ([`EdgeSystem::add_medium`]); the volume matrices leave them out.
    fn add_to(&self, system: &EdgeSystem, elements: &[EdgeTet], a: &mut Csr<Complex64>, row_of: &BTreeMap<usize, usize>, k0: f64) -> Result<()> {
        for (&i, &(nu, eps)) in &self.members {
            fieldcraft_model::progress::check()?;
            let e = elements.get(i).ok_or_else(|| Error::Internal("a layer element out of range".into()))?;
            system.add_medium(a, row_of, i, e, k0, |p| self.medium(p, k0, nu, eps))?;
        }
        Ok(())
    }

    /// The stretches s_x, s_y, s_z at `p`: 1 − j (σ₀/k₀) ξ² in a slab, 1 outside the layer.
    fn stretches(&self, p: Vec3, k0: f64) -> fieldcraft_fem::Result<[Complex64; 3]> {
        let mut s = [Complex64::new(1.0, 0.0); 3];
        for ((out, [below, above]), (x, (lo, hi))) in s.iter_mut().zip(&self.slabs).zip(p.iter().zip(self.lo.iter().zip(self.hi))) {
            if let Some(profile) = below.filter(|_| x < lo) {
                *out = profile.stretch((lo - x) / profile.thickness(), k0)?;
            } else if let Some(profile) = above.filter(|_| *x > hi) {
                *out = profile.stretch((x - hi) / profile.thickness(), k0)?;
            }
        }
        Ok(s)
    }

    /// The diagonals of ν Λ⁻¹ and ε Λ at `p`, Λ = diag(s_y s_z / s_x, s_z s_x / s_y,
    /// s_x s_y / s_z) (Sacks et al. 1995).
    fn medium(&self, p: Vec3, k0: f64, nu: f64, eps: f64) -> fieldcraft_fem::Result<([Complex64; 3], [Complex64; 3])> {
        let lambda = box_tensor(self.stretches(p, k0)?);
        // ν / Λ by the scaled quotient: a deep stretch at a small k₀ has |Λ|² beyond f64 but a
        // reciprocal it can hold.
        Ok((lambda.map(|l| quotient(Complex64::new(nu, 0.0), l)), lambda.map(|l| eps * l)))
    }
}

/// A source of the step.
enum Source {
    /// A dipole in the element at that place in the step's tetrahedra.
    Dipole {
        element: usize,
        point: Vec3,
        moment: [Complex64; 3],
    },
    Wave {
        direction: Vec3,
        field: [Complex64; 3],
    },
}

/// A real vector as a complex one.
fn complex(v: Vec3) -> [Complex64; 3] {
    v.map(|x| Complex64::new(x, 0.0))
}

/// The sources' load at `frequency` on the free unknowns. A plane wave's scattered-field load
/// lies in the elements of other than vacuum.
fn source_load(system: &EdgeSystem, elements: &[EdgeTet], sources: &[Source], frequency: f64, free: &[usize]) -> Result<Vec<Complex64>> {
    let mut load = vec![Complex64::new(0.0, 0.0); system.layout.dofs()];
    let mut add = |t: usize, values: Vec<Complex64>| -> Result<()> {
        for (d, v) in system.dofs(t)?.iter().zip(values) {
            if let Some(x) = load.get_mut(*d) {
                *x += v;
            }
        }
        Ok(())
    };
    for source in sources {
        match source {
            Source::Dipole { element, point, moment } => {
                let e = elements.get(*element).ok_or_else(|| Error::Internal("a dipole's element out of range".into()))?;
                add(*element, dipole_load(e, frequency, *point, *moment)?)?;
            }
            Source::Wave { direction, field } => {
                let wave = PlaneWave::new(frequency, *direction, *field)?;
                for (i, (t, e)) in system.tets.iter().zip(elements).enumerate() {
                    fieldcraft_model::progress::check()?;
                    if !t.is_vacuum() {
                        add(i, wave.load(e, complex([t.nu; 3]), complex([t.eps; 3]))?)?;
                    }
                }
            }
        }
    }
    Ok(free.iter().map(|d| load.get(*d).copied().unwrap_or_default()).collect())
}

/// Where a far field is sampled: the box's points, each placed in an element ([`locate`]),
/// the elements they fell in, and the box's centre.
struct Sampling {
    angles: Vec<[f64; 2]>,
    surface: Vec<SurfacePoint>,
    located: Vec<(usize, Barycentric)>,
    field: Vec<FieldElement>,
    centre: Vec3,
}

impl Sampling {
    /// The request's box placed in the elements `outside` the layer, once for the sweep of
    /// `frequencies`: a box reaching into the layer is refused as a point in no element. Only
    /// the elements it meets are kept. The directions and the box are checked before any matrix
    /// is built:
    /// - the box encloses every dipole of `sources`, every face of `ports`, every element of a
    ///   material other than vacuum and every conductor face outside the layer, strictly inside
    ///   it, so it lies in the vacuum the free-space transformation assumes outside it (a box
    ///   through a material or a metal sheet, or beside one, is refused; a conductor behind the
    ///   layer is no scatterer);
    /// - the transformation's work, a unit per surface point, direction, frequency and port drive,
    ///   and the patterns the sweep keeps, against the factor's cap like the factor's own work and
    ///   size, counted before the surface is laid out;
    /// - the whole box, not only its points, lies in the elements outside the layer: no face on
    ///   the edge of that region (the model's boundary, the layer's inner side, a hole of a
    ///   scatterer) crosses it, so a corner the mesh cuts off between two points is refused
    ///   too. A face wholly inside the box is a scatterer's, which the box encloses.
    fn new(
        request: &FarFieldRequest,
        system: &EdgeSystem,
        elements: &[EdgeTet],
        outside: &[usize],
        sources: &[Source],
        ports: &[Port],
        frequencies: usize,
        limits: &Limits,
    ) -> Result<Sampling> {
        if request.angles.len() > MAX_ANGLES {
            return Err(Error::Limit(format!("{} far-field directions; the limit is {MAX_ANGLES}", request.angles.len())));
        }
        if let Some([theta, phi]) = request.angles.iter().find(|a| !a.iter().all(|x| x.is_finite())) {
            return Err(Error::Invalid(format!("the far field's direction ({theta}, {phi}) is not finite")));
        }
        let inside =
            |p: &Vec3| (0..3).all(|k| request.min.get(k).zip(p.get(k)).zip(request.max.get(k)).is_some_and(|((lo, x), hi)| lo < x && x < hi));
        for source in sources {
            if let Source::Dipole { point, .. } = source
                && !inside(point)
            {
                return Err(Error::Invalid(format!(
                    "the far field's box from {:?} to {:?} m does not enclose the dipole at {point:?} m; it must enclose every source",
                    request.min, request.max
                )));
            }
        }
        for port in ports {
            for face in &port.faces {
                let points = system.face_points(face.tet, &system.key(face)?)?;
                if !points.iter().all(inside) {
                    return Err(Error::Invalid(format!(
                        "the far field's box from {:?} to {:?} m does not strictly enclose every face of port {}; it must enclose every driven port",
                        request.min, request.max, port.number
                    )));
                }
            }
        }
        // Every element of a material inside the box: its corners, so its whole (convex) self.
        for i in outside {
            let (Some(t), Some(e)) = (system.tets.get(*i), elements.get(*i)) else {
                return Err(Error::Internal("an element outside the layer out of range".into()));
            };
            if !t.is_vacuum() && !e.corners().iter().all(inside) {
                return Err(Error::Invalid(format!(
                    "the far field's box from {:?} to {:?} m does not enclose element {}, of a material other than vacuum; the box lies in the vacuum round everything that radiates or scatters",
                    request.min, request.max, t.label
                )));
            }
            // A conductor face scatters too, though it is no material of an element.
            if system.conductor_faces(*i)?.iter().any(|f| !f.iter().all(inside)) {
                return Err(Error::Invalid(format!(
                    "the far field's box from {:?} to {:?} m does not enclose a conductor face of element {}; the box lies in the vacuum round everything that radiates or scatters",
                    request.min, request.max, t.label
                )));
            }
        }
        // Each pattern point is held as 8-byte entries of the cap. A source-driven pattern keeps the
        // ten-entry count it had before gain and realized gain joined `PatternPoint`; port-driven
        // patterns add those two entries and are counted per frequency and port drive.
        let drives = ports.len().max(1);
        let pattern_entries = if ports.is_empty() { 10 } else { std::mem::size_of::<PatternPoint>().div_ceil(8) };
        let pattern = frequencies.saturating_mul(drives).saturating_mul(request.angles.len()).saturating_mul(pattern_entries);
        if pattern > limits.max_factor_entries {
            return Err(Error::Limit(format!(
                "the far field's patterns ({frequencies} frequencies × {drives} drives × {} directions) exceed the factor's limit of {}",
                request.angles.len(),
                limits.max_factor_entries
            )));
        }
        let count = surface_points(request.panels, request.points)?;
        let work = count.saturating_mul(request.angles.len().max(1)).saturating_mul(frequencies).saturating_mul(drives);
        if work > limits.max_factor_entries {
            return Err(Error::Limit(format!(
                "the far field's transformation ({count} surface points × {} directions × {frequencies} frequencies × {drives} drives) exceeds the factor's limit of {}",
                request.angles.len(),
                limits.max_factor_entries
            )));
        }
        let surface = box_surface(request.min, request.max, request.panels, request.points)?;
        let candidates: Vec<&EdgeTet> = outside.iter().filter_map(|i| elements.get(*i)).collect();
        let mut located = locate(&candidates, &surface, limits.max_factor_entries)?;
        // The points lie in the region; with no edge of the region across the box, so does
        // every point between them.
        let mut edge: BTreeMap<[u32; 3], (usize, usize)> = BTreeMap::new();
        for i in outside {
            fieldcraft_model::progress::check()?;
            let t = system.tets.get(*i).ok_or_else(|| Error::Internal("an element outside the layer out of range".into()))?;
            for f in faces_of_tet(t.corners) {
                edge.entry(f).or_insert((0, *i)).0 += 1;
            }
        }
        for (key, (_, i)) in edge.iter().filter(|(_, (n, _))| *n == 1) {
            let face = system.face_points(*i, key)?;
            if !face.iter().all(inside) && crosses(face, request.min, request.max) {
                let label = system.tets.get(*i).map_or(0, |t| t.label);
                return Err(Error::Invalid(format!(
                    "the far field's box from {:?} to {:?} m crosses a face of element {label} on the edge of the model or of the matched layer; the whole box lies in the elements inside the layer",
                    request.min, request.max
                )));
            }
        }
        let mut kept: BTreeMap<usize, usize> = BTreeMap::new();
        let mut field = Vec::new();
        for (at, _) in &mut located {
            let i = outside.get(*at).copied().ok_or_else(|| Error::Internal("a sampled element out of range".into()))?;
            if let Some(k) = kept.get(&i) {
                *at = *k;
                continue;
            }
            let (Some(t), Some(e)) = (system.tets.get(i), elements.get(i)) else {
                return Err(Error::Internal("a sampled element out of range".into()));
            };
            field.push(FieldElement { tet: e.clone(), dofs: system.dofs(i)?, nu: complex([t.nu; 3]) });
            *at = field.len() - 1;
            kept.insert(i, *at);
        }
        let centre = scale(add(request.min, request.max), 0.5);
        Ok(Sampling { angles: request.angles.clone(), surface, located, field, centre })
    }

    /// The far field of one frequency's solution (every unknown of the layout) in each of the
    /// request's directions; `incident_field` is a single plane wave's |E₀|, for the cross-section,
    /// `accepted_power` and `incident_power` a driven port's, W, for the gain and realized gain.
    fn far_field(
        &self,
        frequency: f64,
        solution: &[Complex64],
        incident_field: Option<f64>,
        accepted_power: Option<f64>,
        incident_power: Option<f64>,
    ) -> Result<FarFieldPoint> {
        let samples = evaluate(&self.field, &self.located, solution, frequency, &self.surface)?;
        let huygens = Huygens::new(frequency, self.centre, &samples)?;
        let power = huygens.power();
        // Sources so strong that the power or a pattern value overflows: refused, so no result
        // the results file cannot hold is stored.
        if !power.is_finite() {
            return Err(Error::Invalid("the power through the Huygens box is not a finite number: the sources are too strong".into()));
        }
        let radiates = power > 0.0;
        let pattern = self
            .angles
            .iter()
            .map(|[theta, phi]| {
                fieldcraft_model::progress::check()?;
                let f = huygens.far_field(*theta, *phi)?;
                if ![f.e_theta.re, f.e_theta.im, f.e_phi.re, f.e_phi.im].iter().all(|v| v.is_finite()) {
                    return Err(Error::Invalid("the far field in a direction asked for is not a finite number: the sources are too strong".into()));
                }
                Ok(PatternPoint {
                    theta: *theta,
                    phi: *phi,
                    e_theta: [f.e_theta.re, f.e_theta.im],
                    e_phi: [f.e_phi.re, f.e_phi.im],
                    directivity: if radiates { Some(huygens.directivity_of(&f)?) } else { None },
                    cross_section: incident_field.map(|e0| cross_section(&f, e0)).transpose()?,
                    gain: accepted_power.map(|power| huygens.gain_of(&f, power)).transpose()?,
                    realized_gain: incident_power.map(|power| huygens.gain_of(&f, power)).transpose()?,
                })
            })
            .collect::<Result<_>>()?;
        Ok(FarFieldPoint { power, pattern })
    }
}

/// The right-hand side of `n` rows of a port driven by `source` times its projection `c`.
fn drive(n: usize, c: &[(usize, f64)], source: Complex64) -> Vec<Complex64> {
    let mut b = vec![Complex64::new(0.0, 0.0); n];
    for (r, v) in c {
        if let Some(b) = b.get_mut(*r) {
            *b = source * v;
        }
    }
    b
}

/// A bound on the rounding in the accepted power 1 − Σ |S_qp|² of a port driven by `source` = 2 j g times
/// its projection `c`, from the computed solution `x` of A x = 2 j g c and, for each mode q of the port, its
/// projection and S_qp in `returned`; a port of one mode has S_pp alone (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, §3.1, §3.6; ε = 2u):
///
/// - of the solve, Σ |xᵢ| |rᵢ| / g (the module docs, "Far field"), with |rᵢ| at most the computed residual
///   and its own rounding, (m + 4) ε (|A| |x| + |b|)ᵢ for rows of at most m entries, ε leaving the factor
///   √2 of complex products;
/// - of S_pp = cᵀ x − 1: n u Σ |cᵢ| |xᵢ| for the n products and their sum, then at most 6 u |S_pp| for the
///   subtraction, the product with √Z and the quotient by it (both real), each doubled in |S_pp|² by its
///   factor 2 |S_pp|;
/// - of |S_pp|² itself, 2 u |S_pp|². 1 − |S_pp|² is then exact for |S_pp|² from ½ to 2 (Sterbenz, §2.5),
///   which holds wherever little power is accepted.
///
/// The last two come to ε |S_pp| (n Σ |cᵢ| |xᵢ| + 7 |S_pp|). Another mode's S_qp = c_qᵀ x rounds no more than
/// that, and adding up m squares takes m − 1 sums more, each u of the total: 7 + m in place of 7 covers them
/// and the terms in u².
fn accepted_rounding(a: &Csr<Complex64>, c: &[(usize, f64)], source: Complex64, x: &[Complex64], returned: &[(&[(usize, f64)], [f64; 2])]) -> f64 {
    let b = drive(a.n, c, source);
    let mut bound = 0.0;
    for (row, (b, xr)) in b.iter().zip(x).enumerate() {
        let (columns, values) = a.row(row);
        let (mut residual, mut size) = (*b, b.norm());
        for (v, x) in values.iter().zip(columns).filter_map(|(v, k)| Some((v, x.get(*k)?))) {
            residual -= v * x;
            size += v.norm() * x.norm();
        }
        bound += xr.norm() * (residual.norm() + (columns.len() + 4) as f64 * f64::EPSILON * size);
    }
    let of_s: f64 = returned
        .iter()
        .map(|(c, [re, im])| {
            let s = libm::hypot(*re, *im);
            let projected: f64 = c.iter().filter_map(|(r, v)| Some(v.abs() * x.get(*r)?.norm())).sum();
            f64::EPSILON * s * (c.len() as f64 * projected + (7 + returned.len()) as f64 * s)
        })
        .sum();
    bound / (0.5 * source.norm()) + of_s
}

/// The bistatic cross-section 4π |F|² / |E₀|² of far field `f` under a plane wave of amplitude
/// |E₀| = `e0`: |F| / |E₀| before squaring, so neither square under- or overflows on its own.
/// Refuses a cross-section that is not finite.
fn cross_section(f: &crate::radiation::FarField, e0: f64) -> Result<f64> {
    let ratio = libm::hypot((f.e_theta / e0).norm(), (f.e_phi / e0).norm());
    let sigma = 4.0 * std::f64::consts::PI * ratio * ratio;
    if !sigma.is_finite() {
        return Err(Error::Invalid(format!(
            "the cross-section {sigma} m² is not finite: the incident field {e0} V/m is too small for the far field"
        )));
    }
    Ok(sigma)
}

/// Whether triangle `t` meets the closed box from `min` to `max`: none of the thirteen axes of
/// the separating-axis test parts them (T. Akenine-Möller, *Fast 3D triangle-box overlap
/// testing*, J. Graphics Tools 6(1):29–33, 2001). Touching counts as meeting.
fn crosses(t: [Vec3; 3], min: Vec3, max: Vec3) -> bool {
    let c = scale(add(min, max), 0.5);
    let h = scale(sub(max, min), 0.5);
    let [a, b, d] = t.map(|p| sub(p, c));
    // Parted along `axis` when the triangle's projection lies beyond the box's radius on it.
    let parted = |axis: Vec3| {
        let p = [dot(axis, a), dot(axis, b), dot(axis, d)];
        let r: f64 = (0..3).map(|k| h.get(k).zip(axis.get(k)).map_or(0.0, |(h, x)| h * x.abs())).sum();
        p.iter().fold(f64::INFINITY, |m, x| m.min(*x)) > r || p.iter().fold(f64::NEG_INFINITY, |m, x| m.max(*x)) < -r
    };
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let edges = [sub(b, a), sub(d, b), sub(a, d)];
    let [e0, e1, _] = edges;
    !(axes.iter().any(|x| parted(*x)) || parted(cross(e0, e1)) || axes.iter().any(|x| edges.iter().any(|e| parted(cross(*x, *e)))))
}

/// The field of one frequency of the sweep: for each port driven in turn (a = 1, the others
/// matched), or for the step's sources together, the coefficients of E on the whole layout, held unknowns 0, as (real, imaginary).
/// The layout is the one [`declare`] builds over the step's tetrahedra in label order, so a
/// caller that builds it the same way reads the coefficients by its slots.
#[derive(Debug, Clone, PartialEq)]
pub struct DrivenField {
    /// Frequency, Hz.
    pub frequency: f64,
    /// `fields[p]`: the field with port p driven, ports in [`DrivenResult::ports`]' order; a
    /// step its sources drive has one field, theirs.
    pub fields: Vec<Vec<Complex64>>,
}

/// The S-matrix of the model's driven step (`step`, or its only one) over its sweep. A step its
/// sources drive gives its frequencies alone here: [`solve_driven_with`] gives their far field,
/// [`solve_driven_fields`] their field's coefficients.
pub fn solve_driven(model: &Model, step: Option<&str>, limits: &Limits) -> Result<DrivenResult> {
    solve_driven_with(model, step, limits, None)
}

/// [`solve_driven`], with the far field at every frequency of the sweep when `far` asks for it: that of the
/// sources that drive the step ([`DrivenPoint::far_field`]), or one for each port that does
/// ([`DrivenPoint::port_far_fields`]). Sampling the box tests elements against its points, each test one unit
/// of work, capped by [`Limits::max_factor_entries`] like the factor's own work.
pub fn solve_driven_with(model: &Model, step: Option<&str>, limits: &Limits, far: Option<&FarFieldRequest>) -> Result<DrivenResult> {
    sweep(model, step, limits, false, far).map(|(r, _)| r)
}

/// [`solve_driven`] with the field of every frequency (for what samples E and H from the edge
/// coefficients, such as a far-field transformation). The fields are ports × layout unknowns
/// complex values per frequency; together they count against the factor's cap, two entries a
/// value, and a sweep beyond it is refused.
pub fn solve_driven_fields(model: &Model, step: Option<&str>, limits: &Limits) -> Result<(DrivenResult, Vec<DrivenField>)> {
    sweep(model, step, limits, true, None)
}

fn sweep(
    model: &Model,
    step: Option<&str>,
    limits: &Limits,
    keep_fields: bool,
    far: Option<&FarFieldRequest>,
) -> Result<(DrivenResult, Vec<DrivenField>)> {
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Driven { .. }), "driven")?;
    let Procedure::Driven { start_hz, stop_hz, points, order: degree } = step.procedure else {
        return Err(Error::Invalid(format!("step `{}` is a {} step, not a driven one", step.name, step.procedure.name())));
    };
    step.procedure.validate()?;
    // The sweep, checked before any work: frequencies too close for `f64` to tell apart would
    // repeat, and a stored result's frequencies ascend strictly.
    let frequencies: Vec<f64> = (0..points)
        .map(|i| match i {
            0 => start_hz,
            // The last one is the stop frequency as given, not as the interpolation rounds it.
            i if i + 1 == points => stop_hz,
            i => start_hz + (stop_hz - start_hz) * f64::from(i) / f64::from(points - 1),
        })
        .collect();
    if let Some(twice) = frequencies.windows(2).find_map(|w| match w {
        [a, b] if b <= a => Some(*a),
        _ => None,
    }) {
        return Err(Error::Invalid(format!(
            "step `{}`: its {points} frequencies from {start_hz} Hz to {stop_hz} Hz are too close to tell apart ({twice} Hz twice); give fewer points or a wider sweep",
            step.name
        )));
    }
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).collect();
    // The layout first: its size is checked before any element's basis is built.
    let system = EdgeSystem::new(model, &resolved, &step.boundary_conditions, degree, false, limits, &mut warnings)?;
    let (tets, layout) = (&system.tets, &system.layout);
    let elements = system.elements()?;

    // The ports, by number. A waveguide port's faces are on the model's boundary (a triangle of
    // one tetrahedron only: inside, the mode would not leave the model there), a lumped port's may
    // be a sheet inside it. No face is two ports', and none is a conductor's.
    let mut taken: BTreeMap<[u32; 3], u32> = BTreeMap::new();
    let mut ports: Vec<Port> = Vec::new();
    for name in &step.boundary_conditions {
        let asked = match model.boundary_condition(name) {
            Some(BoundaryCondition::WaveguidePort { target, port }) => Some((target, Request { number: *port, lumped: None })),
            Some(BoundaryCondition::LumpedPort { target, port, resistance, direction }) => {
                Some((target, Request { number: *port, lumped: Some((*resistance, *direction)) }))
            }
            _ => None,
        };
        if let Some((target, request)) = asked {
            let number = request.number;
            if ports.iter().any(|p| p.number == number) {
                return Err(Error::Invalid(format!("port {number} is given twice (boundary condition `{name}`)")));
            }
            // A set may name a face inside the model from both of its elements: one face.
            let mut faces: BTreeMap<[u32; 3], Face> = BTreeMap::new();
            for face in system.faces_of(model, &resolved, name, target)? {
                faces.entry(system.key(&face)?).or_insert(face);
            }
            for &key in faces.keys() {
                if request.lumped.is_none() && !system.on_boundary(&key) {
                    return Err(Error::Invalid(format!(
                        "port `{name}`: element faces inside the model (on two tetrahedra); a port is a face of the model's boundary"
                    )));
                }
                // A port face on a wall would be part wall, part aperture.
                if system.conductor_face(&key) {
                    return Err(Error::Invalid(format!(
                        "port `{name}`: a face of it is also a conductor's; a port's faces are its aperture alone (edges on its rim may be shared)"
                    )));
                }
                if let Some(other) = taken.insert(key, number) {
                    return Err(Error::Invalid(format!("ports {other} and {number} share a face (boundary condition `{name}`)")));
                }
            }
            ports.extend(port(request, name, faces.into_values().collect(), &system, &elements, degree, limits)?);
        }
    }
    ports.sort_by_key(|p| p.number);

    // The face terms: the conductors', one per metal (σ, μ_c) in the order the walls list them,
    // then the lumped ports', then the absorbing faces', one per medium behind them, each face
    // once. An absorbing face is a face of the model's boundary and no port's or conductor's. The
    // matched layer: one shell of elements round the rest.
    let mut faces = system.conductor_terms(&elements)?;
    for p in &ports {
        if let Some(resistance) = p.sheet() {
            for face in &p.faces {
                system.add_face(&mut faces, Impedance::Sheet { resistance }, face, &elements)?;
            }
        }
    }
    let mut open: BTreeSet<[u32; 3]> = BTreeSet::new();
    let mut layer: Option<Layer> = None;
    for name in &step.boundary_conditions {
        match model.boundary_condition(name) {
            Some(BoundaryCondition::Absorbing { target }) => {
                for face in system.faces_of(model, &resolved, name, target)? {
                    let key = system.key(&face)?;
                    if !system.on_boundary(&key) {
                        return Err(Error::Invalid(format!(
                            "absorbing boundary `{name}`: element faces inside the model (on two tetrahedra); it is a face of the model's boundary"
                        )));
                    }
                    if system.conductor_face(&key) || taken.contains_key(&key) {
                        return Err(Error::Invalid(format!(
                            "absorbing boundary `{name}`: a face of it is also a conductor's or a port's; give each face one condition"
                        )));
                    }
                    let t = tets.get(face.tet).ok_or_else(|| Error::Internal("an absorbing face's element out of range".into()))?;
                    if open.insert(key) {
                        system.add_face(&mut faces, Impedance::Open { nu: t.nu, eps: t.eps }, &face, &elements)?;
                    }
                }
            }
            Some(BoundaryCondition::MatchedLayer { target, reflection }) => {
                if layer.is_some() {
                    return Err(Error::NotSupported(format!(
                        "matched layer `{name}`: a step takes one matched layer, a single shell round the model"
                    )));
                }
                layer = Some(Layer::new(name, system.elements_of(&resolved, name, target)?, *reflection, tets, &elements)?);
            }
            _ => {}
        }
    }
    let in_layer = |t: usize| layer.as_ref().is_some_and(|l| l.contains(t));
    // In the layer space is stretched, so ∫ E · dl across a gap there is no voltage.
    if let Some(p) = ports.iter().find(|p| p.sheet().is_some() && p.behind.iter().any(|t| in_layer(*t))) {
        return Err(Error::Invalid(format!(
            "lumped port {} lies on the matched layer, which only absorbs waves; a port feeds the model inside it",
            p.number
        )));
    }

    // The sources, each dipole in the element that holds it ([`locate`], its tests counted
    // against the factor's cap like the far field's).
    let all: Vec<&EdgeTet> = elements.iter().collect();
    let mut sources = Vec::new();
    for name in &step.loads {
        match model.load(name) {
            Some(Load::Dipole { point, moment }) => {
                let at = SurfacePoint { point: *point, weight: 0.0, normal: [0.0; 3] };
                let element = match locate(&all, &[at], limits.max_factor_entries) {
                    Ok(found) => found.first().map(|(i, _)| *i).ok_or_else(|| Error::Internal(format!("dipole `{name}`: no place found")))?,
                    // `locate` refuses as invalid input only a point no element holds.
                    Err(Error::Invalid(_)) => return Err(Error::Invalid(format!("dipole `{name}` at {point:?} m is in no element of the step"))),
                    Err(e) => return Err(e),
                };
                if in_layer(element) {
                    return Err(Error::Invalid(format!("dipole `{name}` at {point:?} m is in the matched layer; a source lies inside it")));
                }
                sources.push(Source::Dipole { element, point: *point, moment: complex(*moment) });
            }
            Some(Load::PlaneWave { direction, field }) => sources.push(Source::Wave { direction: *direction, field: complex(*field) }),
            _ => {}
        }
    }
    match (ports.is_empty(), sources.is_empty()) {
        (true, true) => return Err(Error::Invalid(format!("step `{}` has no waveguide port, lumped port or source to drive it", step.name))),
        (false, false) => {
            return Err(Error::NotSupported(format!("step `{}` is driven by its ports and by sources; one or the other, for now", step.name)));
        }
        _ => {}
    }
    let outside: Vec<usize> = (0..tets.len()).filter(|i| !in_layer(*i)).collect();
    // The far field's sampling, before any matrix is built.
    let sampling = far.map(|request| Sampling::new(request, &system, &elements, &outside, &sources, &ports, points as usize, limits)).transpose()?;
    // A plane wave's scattered field: a wall of a scatterer would hold E_s × n = −E_inc × n, not
    // zero, and its load assumes vacuum wherever the layer stretches space. A wall behind the
    // layer, where the scattered field has decayed, holds zero as it should: a face of the
    // model's boundary (on one tetrahedron), of the layer. A conductor face between two
    // tetrahedra, of the layer or not, is a sheet the wave reaches. A far field too: a sheet
    // inside the layer scatters what reaches it, outside the box that would have to enclose it
    // (one outside the layer the box encloses, [`Sampling::new`]).
    let waves = sources.iter().any(|s| matches!(s, Source::Wave { .. }));
    if waves || far.is_some() {
        let mut held: BTreeMap<[u32; 3], (usize, u32)> = BTreeMap::new();
        for (i, t) in tets.iter().enumerate() {
            for f in faces_of_tet(t.corners).into_iter().filter(|f| system.conductor_face(f)) {
                if !in_layer(i) {
                    if waves {
                        return Err(Error::NotSupported(format!(
                            "element {}: a perfect conductor or a conductor in a plane wave's scattered field (its field there is not zero); only behind a matched layer, for now",
                            t.label
                        )));
                    }
                    continue;
                }
                held.entry(f).or_insert((0, t.label)).0 += 1;
            }
        }
        if let Some((_, (_, label))) = held.iter().find(|(_, (n, _))| *n > 1) {
            let under = if waves { "in a plane wave's scattered field" } else { "under a far field" };
            return Err(Error::NotSupported(format!(
                "element {label}: a perfect conductor or a conductor inside the matched layer, {under}; only behind the layer, on the model's boundary, for now"
            )));
        }
    }

    // Each port's projection c_p,i = ∫ e_p · W_i dS on the layout's unknowns.
    let mut projections: Vec<BTreeMap<usize, f64>> = Vec::new();
    for p in &ports {
        // At each frequency its own: here the places alone.
        if matches!(p.mode, Mode::Guide(_)) {
            projections.push(guide_projection(p, None, &system, &elements)?);
            continue;
        }
        let mut c: BTreeMap<usize, f64> = BTreeMap::new();
        for (place, face) in p.faces.iter().enumerate() {
            let (Some(t), Some(e)) = (tets.get(face.tet), elements.get(face.tet)) else {
                return Err(Error::Internal("a port face's element out of range".into()));
            };
            let g = geometry(e, face, t.label)?;
            let dofs = system.dofs(face.tet)?;
            for (l, x, w) in &g.points {
                let mode = p.mode_field(place, l, *x);
                for (d, v) in dofs.iter().zip(e.values(*l)) {
                    *c.entry(*d).or_default() += w * g.area * dot(mode, v);
                }
            }
        }
        c.retain(|_, v| *v != 0.0);
        projections.push(c);
    }

    // The pattern: the elements', and each waveguide port's dense coupling c_p c_pᵀ over the slots
    // its mode reaches, so the sweep adds the port terms in place. A lumped port's sheet couples
    // the unknowns of one element at a time, which the pattern has.
    let mut slot_of = vec![0; layout.dofs()];
    for s in 0..layout.slots() {
        for d in layout.range(s) {
            if let Some(x) = slot_of.get_mut(d) {
                *x = s;
            }
        }
    }
    // The free unknowns are the slots off the perfect conductors: the projections, and so the
    // couplings the pattern keeps and the dense check counts, take those alone.
    for c in &mut projections {
        c.retain(|d, _| slot_of.get(*d).is_some_and(|s| !system.held(*s)));
    }
    // One block a port: its modes lie on the same faces, and so on the same entries.
    let mut reached: BTreeMap<u32, BTreeSet<usize>> = BTreeMap::new();
    for (p, c) in ports.iter().zip(&projections).filter(|(p, _)| p.sheet().is_none()) {
        reached.entry(p.number).or_default().extend(c.keys().filter_map(|d| slot_of.get(*d).copied()));
    }
    let couplings: Vec<Vec<usize>> = reached.into_values().map(|slots| slots.into_iter().collect()).collect();
    for (p, c) in ports.iter().zip(&projections) {
        if c.is_empty() {
            return Err(Error::Invalid(format!("port {}: its mode reaches no free unknown (are its faces on a perfect conductor?)", p.number)));
        }
    }
    // Every point keeps its ports × ports S-matrix (16 bytes an entry, two of the cap's units).
    let s_entries = (points as usize).saturating_mul(ports.len()).saturating_mul(ports.len()).saturating_mul(2);
    if s_entries > limits.max_factor_entries {
        return Err(Error::Limit(format!(
            "the sweep's S-matrices ({} frequencies × {} × {} ports) exceed the factor's limit of {}",
            points as usize,
            ports.len(),
            ports.len(),
            limits.max_factor_entries
        )));
    }
    // The ports' dense blocks against the factor's cap ([`DENSE_WEIGHT`]), before the pattern or
    // any matrix holds them: every pair of unknowns on the slots a port's modes reach, and of the slots.
    let (mut slot_pairs, mut dof_pairs) = (0usize, 0usize);
    for c in &couplings {
        let dofs = c.iter().map(|s| layout.range(*s).len()).fold(0, usize::saturating_add);
        slot_pairs = slot_pairs.saturating_add(c.len().saturating_mul(c.len()));
        dof_pairs = dof_pairs.saturating_add(dofs.saturating_mul(dofs));
    }
    let dense = dof_pairs.saturating_mul(DENSE_WEIGHT).saturating_add(slot_pairs);
    if dense > limits.max_factor_entries {
        return Err(Error::Limit(format!(
            "the ports' dense blocks hold {dof_pairs} entries over {slot_pairs} pairs of edges, which with their copies exceed the factor's limit of {}; mesh the port faces coarser",
            limits.max_factor_entries
        )));
    }
    let graph = system.pattern(couplings.iter().map(Vec::as_slice));
    let free = system.free(&graph);
    if free.is_empty() {
        return Err(Error::Invalid("every edge lies on a perfect conductor; there is no field".into()));
    }
    let row_of = EdgeSystem::rows(&free);
    let on_rows = |c: &BTreeMap<usize, f64>| {
        let mut out: Vec<(usize, f64)> = c.iter().filter_map(|(d, v)| Some((*row_of.get(d)?, *v))).collect();
        out.sort_unstable_by_key(|e| e.0);
        out
    };
    let mut projections: Vec<Vec<(usize, f64)>> = projections.iter().map(on_rows).collect();
    // Each drive's complex right-hand side (16 bytes a value, two factor entries) beside the
    // factor, against the same cap: each port's, or the sources' one.
    let drives = ports.len().max(1);
    if drives.saturating_mul(free.len()).saturating_mul(2) > limits.max_factor_entries {
        return Err(Error::Limit(format!(
            "{drives} right-hand sides over {} unknowns exceed the factor's limit of {}",
            free.len(),
            limits.max_factor_entries
        )));
    }
    let (kf, mf) = system.volume(&elements, &graph, &free, |i| !in_layer(i))?;
    let faces = faces.restricted(&row_of);
    // A single plane wave's |E₀|, for the radar cross-section: its parts scaled by the largest
    // before squaring, so a small field does not round to none.
    let incident = match sources.as_slice() {
        [Source::Wave { field, .. }] => {
            let largest = field.iter().flat_map(|c| [c.re.abs(), c.im.abs()]).fold(0.0, f64::max);
            Some(if largest > 0.0 { largest * field.iter().map(|c| (c / largest).norm_sqr()).sum::<f64>().sqrt() } else { 0.0 })
        }
        _ => None,
    };

    let j = Complex64::new(0.0, 1.0);
    if keep_fields {
        let values = frequencies.len().saturating_mul(drives).saturating_mul(layout.dofs()).saturating_mul(2);
        if values > limits.max_factor_entries {
            return Err(Error::Limit(format!(
                "the sweep's fields ({} frequencies × {drives} drives × {} unknowns) exceed the factor's limit of {}",
                frequencies.len(),
                layout.dofs(),
                limits.max_factor_entries
            )));
        }
    }
    // From the free unknowns back to the whole layout, the held ones 0.
    let whole = |x: &[Complex64]| {
        let mut e = vec![Complex64::new(0.0, 0.0); layout.dofs()];
        for (d, v) in free.iter().zip(x) {
            if let Some(slot) = e.get_mut(*d) {
                *slot = *v;
            }
        }
        e
    };
    let mut fields: Vec<DrivenField> = Vec::new();
    let mut out = Vec::with_capacity(frequencies.len());
    let mut factor_entries = 0;
    let (mut evanescent, mut multimode): (BTreeSet<u32>, BTreeSet<u32>) = (BTreeSet::new(), BTreeSet::new());
    let mut long: BTreeSet<u32> = BTreeSet::new();
    for f in frequencies {
        fieldcraft_model::progress::check()?;
        let omega = 2.0 * std::f64::consts::PI * f;
        let k0 = omega / SPEED_OF_LIGHT;
        let mut a: Csr<Complex64> = kf.add_scaled(-k0 * k0, &mf)?.map_values(|v| Complex64::new(v, 0.0));
        for term in &faces {
            let coefficient = term.impedance.coefficient(omega);
            for (row, col, v) in &term.entries {
                add_entry(&mut a, *row, *col, coefficient * *v)?;
            }
        }
        // The layer's elements, their stretch depending on k₀.
        if let Some(l) = &layer {
            l.add_to(&system, &elements, &mut a, &row_of, k0)?;
        }
        for p in &ports {
            let k2 = k0 * k0 * p.eps / p.nu;
            if p.sheet().is_some() {
                let side = p.width.max(p.height);
                if k2 * side * side / 24.0 > LUMPED_LOSS {
                    long.insert(p.number);
                }
                continue;
            }
            if (k2 - p.cutoff2()).abs() <= TOLERANCE * p.cutoff2() {
                return Err(Error::Invalid(format!(
                    "{f} Hz is port {}'s cutoff: its mode carries no power there (β = 0); leave it out of the sweep",
                    p.number
                )));
            }
            if k2 > p.next_cutoff2() {
                multimode.insert(p.number);
            }
        }
        let mut waves: Vec<PortWave> = Vec::with_capacity(ports.len());
        for (p, c) in ports.iter().zip(&mut projections) {
            let Mode::Guide(section) = &p.mode else {
                waves.push(p.wave(k0));
                continue;
            };
            if k0 * k0 < section.cutoff2 {
                return Err(Error::NotSupported(format!(
                    "port {}: {f} Hz is below the cutoff of its mode, {} Hz; a port of more than one material carries a propagating mode only, for now",
                    p.number,
                    p.hz(section.cutoff2)
                )));
            }
            let mode = section.mode(k0, limits)?;
            *c = on_rows(&guide_projection(p, Some(&mode), &system, &elements)?);
            waves.push(PortWave::Mode(Complex64::new(mode.beta, 0.0)));
        }
        for ((p, c), wave) in ports.iter().zip(&projections).zip(&waves) {
            // A lumped port's sheet is among the face terms.
            let PortWave::Mode(beta) = wave else { continue };
            if beta.im != 0.0 {
                evanescent.insert(p.number);
            }
            let coefficient = j * beta * p.nu;
            for (r, cr) in c {
                for (col, cs) in c {
                    add_entry(&mut a, *r, *col, coefficient * cr * cs)?;
                }
            }
        }
        // A complex value is 16 bytes, two of the cap's 8-byte entries: the factor gets half the
        // cap, and a refusal reports the cap as given.
        let factor = LdltFactor::<Complex64>::new(&UpperColumns::from_symmetric(&a), limits.max_factor_entries / 2).map_err(|e| match e {
            FactorError::TooLarge { entries, .. } => {
                factor_error(FactorError::TooLarge { entries: entries.saturating_mul(2), limit: limits.max_factor_entries })
            }
            e => factor_error(e),
        })?;
        factor_entries = factor_entries.max(factor.entries());
        if !sources.is_empty() {
            let mut b = source_load(&system, &elements, &sources, f, &free)?;
            factor.solve_many(&mut [b.as_mut_slice()])?;
            if !b.iter().all(|x| x.re.is_finite() && x.im.is_finite()) {
                return Err(Error::Singular(format!("the field at {f} Hz is not finite: the model resonates without loss there")));
            }
            let solution = (sampling.is_some() || keep_fields).then(|| whole(&b));
            let far_field = match (&sampling, &solution) {
                (Some(sampling), Some(solution)) => Some(sampling.far_field(f, solution, incident, None, None)?),
                _ => None,
            };
            out.push(DrivenPoint { frequency: f, s: Vec::new(), beta: Vec::new(), absorbed: Vec::new(), far_field, port_far_fields: None });
            if let Some(solution) = solution.filter(|_| keep_fields) {
                fields.push(DrivenField { frequency: f, fields: vec![solution] });
            }
            continue;
        }
        // Each port driven with a = 1: 2 j g times its projection.
        let sources_of: Vec<Complex64> = ports
            .iter()
            .zip(&waves)
            .map(|(p, wave)| match *wave {
                PortWave::Mode(beta) => 2.0 * j * beta * p.nu,
                PortWave::Sheet(resistance) => 2.0 * Impedance::Sheet { resistance }.coefficient(omega),
            })
            .collect();
        let mut rhs: Vec<Vec<Complex64>> = projections.iter().zip(&sources_of).map(|(c, source)| drive(a.n, c, *source)).collect();
        {
            let mut views: Vec<&mut [Complex64]> = rhs.iter_mut().map(Vec::as_mut_slice).collect();
            factor.solve_many(&mut views)?;
        }
        let impedance: Vec<Complex64> = ports
            .iter()
            .zip(&waves)
            .map(|(p, wave)| match *wave {
                PortWave::Mode(beta) => Complex64::new(omega * VACUUM_PERMEABILITY / p.nu, 0.0) / beta,
                PortWave::Sheet(resistance) => Complex64::new(resistance, 0.0),
            })
            .collect();
        let mut s = vec![vec![[0.0; 2]; ports.len()]; ports.len()];
        for (pi, x) in rhs.iter().enumerate() {
            for (qi, c) in projections.iter().enumerate() {
                // cᵀ x, transposed, never conjugated.
                let projected: Complex64 = c.iter().map(|(r, v)| x.get(*r).copied().unwrap_or_default() * *v).sum();
                let b = projected - if qi == pi { Complex64::new(1.0, 0.0) } else { Complex64::new(0.0, 0.0) };
                let (Some(zp), Some(zq)) = (impedance.get(pi), impedance.get(qi)) else { continue };
                let sqp = b * zp.sqrt() / zq.sqrt();
                if !(sqp.re.is_finite() && sqp.im.is_finite()) {
                    let of = |row: usize| ports.get(row).map_or_else(String::new, |p| format!("port {} ({})", p.number, p.display_name()));
                    return Err(Error::Singular(format!(
                        "S at {f} Hz from {} to {} is not finite: the model resonates without loss there",
                        of(pi),
                        of(qi)
                    )));
                }
                if let Some(cell) = s.get_mut(qi).and_then(|row| row.get_mut(pi)) {
                    *cell = [sqp.re, sqp.im];
                }
            }
        }
        let propagating: Vec<bool> = waves.iter().map(|w| w.beta().is_none_or(|b| b.im == 0.0)).collect();
        let absorbed = (0..ports.len())
            .map(|pi| {
                propagating.get(pi).copied().unwrap_or(false).then(|| {
                    let out: f64 =
                        s.iter().zip(&propagating).filter(|(_, p)| **p).filter_map(|(row, _)| row.get(pi)).map(|[re, im]| re * re + im * im).sum();
                    1.0 - out
                })
            })
            .collect();
        let port_far_fields = sampling
            .as_ref()
            .map(|sampling| {
                ports
                    .iter()
                    .enumerate()
                    .map(|(pi, port)| {
                        let propagates = propagating.get(pi).copied().unwrap_or(false);
                        let far_field = if propagates {
                            let z = impedance
                                .get(pi)
                                .map(|z| z.re)
                                .ok_or_else(|| Error::Internal(format!("port {} has no incident impedance", port.number)))?;
                            if !(z.is_finite() && z > 0.0) {
                                return Err(Error::Invalid(format!("port {} has no positive finite incident impedance at {f} Hz", port.number)));
                            }
                            let scale = std::f64::consts::SQRT_2 * z.sqrt();
                            // What leaves through any of the port's modes is not accepted.
                            let returned: Vec<(&[(usize, f64)], [f64; 2])> = ports
                                .iter()
                                .zip(&projections)
                                .zip(&s)
                                .filter(|((q, _), _)| q.number == port.number)
                                .filter_map(|((_, c), row)| Some((c.as_slice(), *row.get(pi)?)))
                                .collect();
                            if returned.is_empty() {
                                return Err(Error::Internal(format!("port {} has no reflection coefficient", port.number)));
                            }
                            let accepted = 1.0 - returned.iter().map(|(_, [re, im])| re * re + im * im).sum::<f64>();
                            if !accepted.is_finite() {
                                return Err(Error::Invalid(format!("port {}'s accepted power at {f} Hz is not finite", port.number)));
                            }
                            let (Some(source), Some(c), Some(x)) = (sources_of.get(pi), projections.get(pi), rhs.get(pi)) else {
                                return Err(Error::Internal(format!("port {} has no drive", port.number)));
                            };
                            let rounding = accepted_rounding(&a, c, *source, x, &returned);
                            let mut field = whole(x);
                            field.iter_mut().for_each(|v| *v *= scale);
                            Some(sampling.far_field(f, &field, None, (accepted > rounding).then_some(accepted), Some(1.0))?)
                        } else {
                            None
                        };
                        Ok(PortFarField { port: port.number, far_field })
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .transpose()?;
        out.push(DrivenPoint {
            frequency: f,
            s,
            beta: waves.iter().map(|w| w.beta().map(|b| [b.re, b.im])).collect(),
            absorbed,
            far_field: None,
            port_far_fields,
        });
        if keep_fields {
            fields.push(DrivenField { frequency: f, fields: rhs.iter().map(|x| whole(x)).collect() });
        }
    }
    for number in evanescent {
        warnings.push(format!("port {number}'s mode is below cutoff at some frequencies of the sweep; S there is no power ratio"));
    }
    for number in multimode {
        let mode = ports.iter().filter(|p| p.number == number).map(Port::display_name).collect::<Vec<_>>().join(" and ");
        warnings.push(format!(
            "port {number} carries more than {mode} above its next mode's cutoff, at some frequencies of the sweep; the port absorbs {mode} alone, so S there is wrong"
        ));
    }
    for number in long {
        warnings.push(format!(
            "lumped port {number} is not small against the wavelength at some frequencies of the sweep: a side of it is longer than about 1/13 of it, so the field across it is not uniform and S there is not a lumped element's"
        ));
    }
    let modes = ports
        .iter()
        .map(|p| PortMode {
            port: p.number,
            mode: p.result_name().into(),
            width: p.width,
            height: p.height,
            cutoff: p.sheet().is_none().then(|| p.hz(p.cutoff2())),
            next_cutoff: p.sheet().is_none().then(|| p.hz(p.next_cutoff2())),
            resistance: match p.mode {
                Mode::Lumped { resistance, .. } => Some(resistance),
                _ => None,
            },
        })
        .collect();
    let stats = Stats { dofs: layout.dofs(), equations: free.len(), factor_entries, lanczos_vectors: 0 };
    Ok((DrivenResult { step: step.name.clone(), ports: modes, points: out, order: degree, stats, warnings }, fields))
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::radiation::FarField;

    /// A port whose sides are small enough for k_c² to overflow (1e-160 m), or whose medium
    /// makes the cutoff frequency overflow, is refused; an ordinary one passes.
    #[test]
    fn a_port_with_cutoffs_that_overflow_is_refused() {
        let port = |width: f64, height: f64, eps: f64| Port {
            number: 1,
            faces: Vec::new(),
            width,
            height,
            mode: Mode::Te10 { across: 0, along: 1, start: 0.0 },
            nu: 1.0,
            eps,
            behind: BTreeSet::new(),
        };
        assert!(port(0.02, 0.01, 1.0).finite("ok").is_ok());
        for (width, height, eps) in [(1e-160, 5e-161, 1.0), (0.02, 0.01, 1e-320)] {
            let e = port(width, height, eps).finite("tiny").err().map(|e| e.to_string()).unwrap_or_default();
            assert!(e.contains("not finite numbers"), "{width} {height} {eps}: {e}");
        }
    }

    #[test]
    fn a_triangle_crosses_a_box_when_no_axis_parts_them() {
        let (min, max) = ([-1.0; 3], [1.0; 3]);
        // Through a face, wholly inside, beyond a face, touching one.
        assert!(crosses([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.5, 0.0]], min, max));
        assert!(crosses([[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.0, 0.5, 0.0]], min, max));
        assert!(!crosses([[1.5, 0.0, 0.0], [2.0, 0.0, 0.0], [1.5, 0.5, 0.0]], min, max));
        assert!(crosses([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.5, 0.5, 0.0]], min, max));
        // Every corner outside, its middle through the box's corner: only the triangle's own
        // normal and the edge axes see it, and here it meets the box.
        assert!(crosses([[2.5, 0.0, 0.0], [0.0, 2.5, 0.0], [0.0, 0.0, 2.5]], min, max));
        // Every corner outside and the plane past the corner (x + y + z = 3.5 > 3): parted by
        // the normal only.
        assert!(!crosses([[3.5, 0.0, 0.0], [0.0, 3.5, 0.0], [0.0, 0.0, 3.5]], min, max));
    }

    #[test]
    fn a_small_incident_field_keeps_its_cross_section() {
        let c = |re: f64| Complex64::new(re, 0.0);
        let none = FarField { theta: 0.0, phi: 0.0, e_theta: c(0.0), e_phi: c(0.0) };
        assert_eq!(cross_section(&none, 1e-200).unwrap(), 0.0);
        // |F| / |E₀| = 1 on both sides of the squares' range.
        for e in [1e-200, 1.0, 1e200] {
            let f = FarField { theta: 0.0, phi: 0.0, e_theta: c(e), e_phi: c(0.0) };
            let sigma = cross_section(&f, e).unwrap();
            assert!((sigma / (4.0 * std::f64::consts::PI) - 1.0).abs() < 1e-15, "{e} {sigma}");
        }
        let far = FarField { theta: 0.0, phi: 0.0, e_theta: c(1e300), e_phi: c(0.0) };
        assert!(cross_section(&far, 1e-300).is_err());
        assert!(cross_section(&far, 0.0).is_err());
    }

    /// One unknown, A = k + j with g = c = 1, loses nothing: A's imaginary part is the port's own, so |S| = 1. What
    /// rounding leaves of 1 − |S|² stays within the bound, which stays far below a loss of 1e-12.
    #[test]
    fn rounding_in_a_lossless_ports_reflection_is_no_accepted_power() {
        let (source, c) = (Complex64::new(0.0, 2.0), [(0, 1.0)]);
        for k in -2000..=2000 {
            let a = Csr { n: 1, ptr: vec![0, 1], idx: vec![0], val: vec![Complex64::new(f64::from(k), 1.0)] };
            let x = [source / a.val[0]];
            let s = x[0] - 1.0;
            let accepted = 1.0 - (s.re * s.re + s.im * s.im);
            let bound = accepted_rounding(&a, &c, source, &x, &[(&c, [s.re, s.im])]);
            assert!(accepted <= bound && bound < 1e-13, "{k}: {accepted:e} {bound:e}");
        }
    }
}
