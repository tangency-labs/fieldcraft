//! The stress in a beam's cross-section from its six section forces: the normal stress of the axial force
//! and both bending moments, the shear stresses of both shear forces and the torque, and von Mises' equivalent
//! of them, at any point of the section.
//!
//! **Normal stress.** Plane sections stay plane, so with principal axes y, z through the centroid (Timoshenko,
//! *Strength of Materials, Part I*, 3rd ed., Van Nostrand 1955, ch. IV)
//!
//! σ(y, z) = N/A + M_y z/I_y − M_z y/I_z,
//!
//! with the signs of [`crate::beam`]: tension positive. It is linear over the section, so its
//! largest and smallest values lie on the outline: at a corner of the box around a rectangle, a
//! box or an I (their outermost points are its corners), and on a circle or a tube of radius R at
//! N/A ± R √(M_y² + M_z²)/I. A `general` profile has no outline, hence no such values.
//!
//! **Shear stress** (τ_xy, τ_xz), the sum of what each of V_y, V_z and T gives:
//! - *Rectangle.* Shear force: the exact flexure, which depends on Poisson's ratio (S. Timoshenko, J. N. Goodier,
//!   *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, §124): the parabola V (h²/4 − z²)/(2 I) is its mean across
//!   the width, and a bar wider than deep has much more at its sides. Torque: Saint-Venant's series (§109), the one
//!   behind the profile's torsion constant.
//! - *Circle and pipe.* Shear force: the exact flexure of a hollow circular cylinder, which depends on Poisson's
//!   ratio (A. E. H. Love, *A Treatise on the Mathematical Theory of Elasticity*, 4th ed., Cambridge 1927, ch. XV;
//!   the solid circle is Timoshenko, Goodier, §122). Torque: T r/J.
//! - *I.* The shear flow of a thin-walled open section, V Q/(I t), from the flanges' tips to the web and along
//!   it; the torque's T t/J at the faces of each wall, linear through its thickness (Timoshenko, *Strength of
//!   Materials, Part II*, 3rd ed., Van Nostrand 1956, ch. VI; W. D. Pilkey, *Analysis and Design of Elastic
//!   Beams*, Wiley 2002). Where web and flange meet, the flow of one tapers linearly to nothing in the other, and the
//!   thickness that gives the torque's stress at the flange's outer face is the diameter of the largest circle that
//!   touches the face there and fits in the joint ([`joint_circle`]). Its J is that of the strips with their free ends
//!   and joints ([`joined_torsion`]).
//! - *Box.* The shear flow of a closed section, none at the axis of symmetry by the shear force. Torque: the walls
//!   twist at one rate Θ as a closed tube, whose flow is uniform through them (Bredt: torque G Θ J₁, J₁ = 4 A_m² t/s
//!   with s the length of the middle line), and each as an open strip, linear through it (± G Θ t at its faces, torque
//!   G Θ J₂, J₂ = s t³/3; Timoshenko, Part II, ch. VI). Both make up T, so τ = T (2 A_m/s ± t)/(J₁ + J₂) at the
//!   outer and the inner face.
//!
//! Through a wall's thickness the shear flow is not uniform: a shear force V along p that bends the section without
//! twisting it asks for ∂τ_q/∂p − ∂τ_p/∂q = −ν/(1 + ν) V q/I (Love, ch. XV), and no shear crosses the wall's faces, so
//! the stress along the wall has that slope through it, about the flow's mean. It is what puts an I's flanges and a
//! box's walls at their largest on the outer face.
//!
//! **Von Mises.** √(σ² + 3 (τ_xy² + τ_xz²)), the other stresses of a beam being zero.
//!
//! **Thick webs.** A web nearly as wide as its flanges is a solid bar, in which Poisson's ratio pushes the shear of V_z
//! to the sides (Timoshenko, Goodier, §124) and the torque does not follow strips; the flow along thin walls leaves
//! both out and reads low. Against a finite element solution of Saint-Venant's problem for the same outlines (ν = 0.3,
//! random mixtures of all six forces, without the re-entrant corners), the largest von Mises stress here is at most 8 %
//! low in 36 sections with a web of 0.3 to 0.5 of the flanges' width (height 100, width 30 to 300, flange 3 to 35), the
//! lowest at width 30, web 15, flange 3. In the thicker webs tried it was up to 11 % low at 0.7, 23 % at 0.8 and 35 % at
//! 0.9. [`Fibres::has_shear`] says no beyond half, [`THICKEST_WEB`], a limit we chose from those numbers.
//!
//! **What it leaves out:** the hoop and radial stress of a pipe under pressure, the normal stress of restrained
//! warping, the stress raised in a re-entrant corner, and what a joint, a hole or a load does near itself.

use std::sync::Arc;

use fieldcraft_model::BeamProfile;

use crate::beam::BeamForces;

/// Where the outermost points of a section are.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Outline {
    /// Four corners (±y, ±z).
    Corners {
        y: f64,
        z: f64,
    },
    Round {
        radius: f64,
    },
}

/// A normal stress and the point of the section it acts at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fibre {
    pub stress: f64,
    pub y: f64,
    pub z: f64,
}

/// A point of the section where the equivalent stress may be largest, with the stresses there per unit force.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Point {
    y: f64,
    z: f64,
    shear: Unit,
}

/// Shear stresses per unit force: τ_xy and τ_xz, each of V_y, V_z and T.
type Unit = [[f64; 3]; 2];

/// A section's material cut into triangles, to draw a stress over it. Each straight piece of a wall is meshed by
/// itself: where two meet, the thin-wall shear flow changes abruptly and each side keeps its own points.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SectionMesh {
    /// The corners (y, z).
    pub points: Vec<[f64; 2]>,
    /// Where the stress of each corner is taken: in its own piece, by a hair.
    pub inside: Vec<[f64; 2]>,
    pub triangles: Vec<[u32; 3]>,
}

impl SectionMesh {
    /// A grid of `n` by `m` cells, `at` giving the place of its corner from the shares along both directions.
    fn grid(&mut self, n: usize, m: usize, at: impl Fn(f64, f64) -> [f64; 2]) {
        let first = self.points.len();
        let inward = |t: f64| t + (0.5 - t) * INWARD;
        for j in 0..=m {
            for i in 0..=n {
                let (s, t) = (i as f64 / n as f64, j as f64 / m as f64);
                self.points.push(at(s, t));
                self.inside.push(at(s, inward(t)));
            }
        }
        for j in 0..m {
            for i in 0..n {
                let k = (first + j * (n + 1) + i) as u32;
                let up = k + n as u32 + 1;
                self.triangles.extend([[k, k + 1, up + 1], [k, up + 1, up]]);
            }
        }
    }

    /// The rectangle from (y0, z0) to (y1, z1), in cells of about `size`.
    fn rectangle(&mut self, [y0, z0]: [f64; 2], [y1, z1]: [f64; 2], size: f64) {
        let cells = |long: f64| ((long / size).ceil() as usize).clamp(THROUGH, 2 * ACROSS);
        let inward = |t: f64| t + (0.5 - t) * INWARD;
        let from = self.inside.len();
        self.grid(cells((y1 - y0).abs()), cells((z1 - z0).abs()), |s, t| [y0 + (y1 - y0) * s, z0 + (z1 - z0) * t]);
        for p in self.inside.iter_mut().skip(from) {
            p[0] = y0 + (y1 - y0) * inward((p[0] - y0) / (y1 - y0));
        }
    }
}

/// Cells of a section's mesh across its larger side, the fewest through a wall, and how far inside its piece a corner's
/// stress is taken, as a share of the piece.
const ACROSS: usize = 40;
const THROUGH: usize = 4;
const INWARD: f64 = 1e-6; // unit-factors: a share of the section

/// What the stress in a section needs of it.
#[derive(Debug, Clone, PartialEq)]
pub struct Fibres {
    profile: BeamProfile,
    poisson: f64,
    area: f64,
    iy: f64,
    iz: f64,
    /// The torque over G and the rate of twist of the walls as their stresses are taken, J of a round or solid section.
    /// The beam's stiffness keeps the profile's own.
    torsion: f64,
    /// The length r of [`Fibres::shear_measure`]'s T r / J.
    arm: f64,
    outline: Outline,
    /// Where [`Fibres::equivalents`] looks.
    points: Arc<[Point]>,
}

/// Pieces a wall, a side or a diameter is searched in for the largest equivalent stress, and a circle; and the pieces
/// across a solid section, whose largest may be inside it, and along its radius. A maximum between the points is missed
/// by less than 0.5 %.
const ALONG: usize = 24;
const AROUND: usize = 72;
const GRID: usize = 24;
const RINGS: usize = 12;
/// Most terms of Saint-Venant's series, and the size below which one ends it.
const TERMS: u32 = 60;
const SMALL: f64 = 1e-14;
/// Most terms of a rectangle's flexure series.
const FLEXURE_TERMS: u32 = 200;
/// The widest web of an I, as a share of its flanges' width, whose shear stresses are given: see the module's text.
const THICKEST_WEB: f64 = 0.5;
/// A point this near a wall's end, as a share of the section's height, is at it.
const NEAR: f64 = 1e-9; // unit-factors: a share of the section

/// Pieces an element is searched in for the peaks of a round section's stress.
const PIECES: usize = 32;
/// Halvings of a piece: past the digits of a number.
const HALVINGS: usize = 60;

impl Fibres {
    /// `None` for a `general` profile: its outline is not known. `poisson` enters the shear stress of a round one.
    pub fn new(profile: &BeamProfile, poisson: f64) -> Option<Fibres> {
        let outline = match *profile {
            BeamProfile::Rectangle { width, height } | BeamProfile::I { width, height, .. } | BeamProfile::Box { width, height, .. } => {
                Outline::Corners { y: 0.5 * width, z: 0.5 * height }
            }
            BeamProfile::Circle { radius } | BeamProfile::Pipe { radius, .. } => Outline::Round { radius },
            BeamProfile::General { .. } => return None,
        };
        // The largest shear stress of torsion is T r / J with r the radius of a round section, the thickness of the
        // thickest strip of an open one (at an I's joint the circle in it), and for a box 2 A_m / s of its wall's middle line and the wall's thickness.
        // A solid rectangle's r is 0.68 of its short side for a square and grows to the whole of it (Timoshenko,
        // *Strength of Materials, Part II*, 3rd ed., Van Nostrand 1956, ch. VI).
        let arm = match *profile {
            BeamProfile::Rectangle { width, height } => width.min(height),
            BeamProfile::I { web, flange, .. } => joint_circle(flange, 0.5 * web),
            BeamProfile::Box { width, height, thickness: t } => (width - t) * (height - t) / (width + height - 2.0 * t) + t,
            BeamProfile::Circle { radius } | BeamProfile::Pipe { radius, .. } => radius,
            BeamProfile::General { .. } => return None,
        };
        // Poisson's ratio enters the shear areas only.
        let p = profile.properties(0.0);
        let torsion = match *profile {
            BeamProfile::I { height, width, web, flange } => joined_torsion(height, width, web, flange),
            BeamProfile::Box { width, height, thickness: t } => p.torsion + 2.0 * (width + height - 2.0 * t) * t * t * t / 3.0,
            _ => p.torsion,
        };
        let mut out = Fibres { profile: *profile, poisson, area: p.area, iy: p.iy, iz: p.iz, torsion, arm, outline, points: Arc::new([]) };
        out.points = out.searched().into_iter().map(|[y, z]| Point { y, z, shear: out.unit(y, z, true) }).collect();
        Some(out)
    }

    /// The points [`Fibres::equivalents`] looks at. Through a wall the stresses are linear, so the equivalent one, which is
    /// convex in them, is largest on a face. In a solid section shear peaks inside and normal stress outside, and the
    /// largest of both together may be between: it is looked at all over.
    fn searched(&self) -> Vec<[f64; 2]> {
        let mut out = Vec::new();
        // Along straight pieces through `stops`.
        let mut path = |stops: &[[f64; 2]]| {
            for w in stops.windows(2) {
                let [[y0, z0], [y1, z1]] = *w else { continue };
                out.extend((0..=ALONG).map(|k| k as f64 / ALONG as f64).map(|t| [y0 + (y1 - y0) * t, z0 + (z1 - z0) * t]));
            }
        };
        match self.profile {
            BeamProfile::Rectangle { width, height } => {
                let (y, z) = (0.5 * width, 0.5 * height);
                path(&[[-y, -z], [0.0, -z], [y, -z], [y, 0.0], [y, z], [0.0, z], [-y, z], [-y, 0.0], [-y, -z]]);
                path(&[[-y, 0.0], [0.0, 0.0], [y, 0.0]]);
                path(&[[0.0, -z], [0.0, 0.0], [0.0, z]]);
                let at = |k: usize| 2.0 * k as f64 / GRID as f64 - 1.0;
                out.extend((1..GRID).flat_map(|i| (1..GRID).map(move |k| [y * at(i), z * at(k)])));
            }
            BeamProfile::I { height, width, web, flange } => {
                let (y, z, half) = (0.5 * width, 0.5 * height, 0.5 * web);
                let inner = z - flange;
                // Just inside a flange: on the line where the web meets it the stresses are the web's.
                let past = inner + 2.0 * NEAR * height;
                for s in [-1.0, 1.0] {
                    for up in [past, 0.5 * (past + z)] {
                        path(&[[-half, s * up], [0.0, s * up], [half, s * up]]);
                    }
                    path(&[[-y, s * z], [-half, s * z], [0.0, s * z], [half, s * z], [y, s * z]]);
                    path(&[[-y, s * inner], [-half, s * inner]]);
                    path(&[[half, s * inner], [y, s * inner]]);
                    path(&[[s * half, -inner], [s * half, 0.0], [s * half, inner]]);
                    // Through the joint, where the web's flow turns into the flange's.
                    for up in [-1.0, 1.0] {
                        path(&[[s * half, up * past], [s * half, up * z]]);
                    }
                }
                // The shear along the flanges is largest in the middle of the web, which matters in a thick one.
                let across = (GRID as f64 * web / width).ceil().clamp(1.0, GRID as f64) as usize;
                let at = |k: usize, n: usize| 2.0 * k as f64 / n as f64 - 1.0;
                out.extend((1..across).flat_map(|i| (1..GRID).map(move |k| [half * at(i, across), inner * at(k, GRID)])));
            }
            BeamProfile::Box { width, height, thickness } => {
                let (y, z) = (0.5 * width, 0.5 * height);
                let (iy, iz) = (y - thickness, z - thickness);
                for s in [-1.0, 1.0] {
                    path(&[[-y, s * z], [-iy, s * z], [0.0, s * z], [iy, s * z], [y, s * z]]);
                    path(&[[s * y, -z], [s * y, -iz], [s * y, 0.0], [s * y, iz], [s * y, z]]);
                    path(&[[-iy, s * iz], [0.0, s * iz], [iy, s * iz]]);
                    path(&[[s * iy, -iz], [s * iy, 0.0], [s * iy, iz]]);
                    // Through the corners from the inner one, where one wall's flow turns into the other's.
                    let past = 2.0 * NEAR * height.max(width);
                    for up in [-1.0, 1.0] {
                        let from = [s * (iy + past), up * (iz + past)];
                        path(&[[s * y, from[1]], from, [from[0], up * z]]);
                        // Along both sides of the line where the walls meet.
                        path(&[[s * (iy + 2.0 * past), from[1]], [s * y, up * (z - past)]]);
                        path(&[[from[0], up * (iz + 2.0 * past)], [s * (y - past), up * z]]);
                    }
                }
            }
            // The rest of a round section's points follow the forces: [`Fibres::equivalents`].
            BeamProfile::Circle { .. } | BeamProfile::Pipe { .. } => {
                for r in self.rings() {
                    out.extend((0..AROUND).map(|k| k as f64 / AROUND as f64 * std::f64::consts::TAU).map(|a| [r * libm::cos(a), r * libm::sin(a)]));
                }
            }
            BeamProfile::General { .. } => {}
        }
        out
    }

    /// The section cut into triangles.
    pub fn mesh(&self) -> SectionMesh {
        let mut out = SectionMesh::default();
        let size = |width: f64, height: f64| width.max(height) / ACROSS as f64;
        match self.profile {
            BeamProfile::Rectangle { width, height } => {
                let (y, z) = (0.5 * width, 0.5 * height);
                out.rectangle([-y, -z], [y, z], size(width, height));
            }
            BeamProfile::I { height, width, web, flange } => {
                let (y, z, half, size) = (0.5 * width, 0.5 * height, 0.5 * web, size(width, height));
                for [low, high] in [[-z, flange - z], [z - flange, z]] {
                    for [from, to] in [[-y, -half], [-half, half], [half, y]] {
                        out.rectangle([from, low], [to, high], size);
                    }
                }
                out.rectangle([-half, flange - z], [half, z - flange], size);
            }
            BeamProfile::Box { width, height, thickness: t } => {
                let (y, z, size) = (0.5 * width, 0.5 * height, size(width, height));
                let (across, up) = ([[-y, t - y], [t - y, y - t], [y - t, y]], [[-z, t - z], [t - z, z - t], [z - t, z]]);
                for (i, [y0, y1]) in across.into_iter().enumerate() {
                    for (_, [z0, z1]) in up.into_iter().enumerate().filter(|(j, _)| (i, *j) != (1, 1)) {
                        out.rectangle([y0, z0], [y1, z1], size);
                    }
                }
            }
            BeamProfile::Circle { .. } | BeamProfile::Pipe { .. } => {
                let [outer, inner] = self.radii();
                let through = (((outer - inner) * ACROSS as f64 / (2.0 * outer)).ceil() as usize).clamp(THROUGH, ACROSS);
                out.grid(AROUND, through, |s, t| {
                    let (a, r) = (s * std::f64::consts::TAU, inner + (outer - inner) * t);
                    [r * libm::cos(a), r * libm::sin(a)]
                });
            }
            BeamProfile::General { .. } => {}
        }
        out
    }

    /// A round section's outer radius and its bore's, 0 for a solid one: its centre.
    fn radii(&self) -> [f64; 2] {
        match self.profile {
            BeamProfile::Circle { radius } => [radius, 0.0],
            BeamProfile::Pipe { radius, thickness } => [radius, (radius - thickness).max(0.0)],
            _ => [0.0; 2],
        }
    }

    /// The radii a round section is looked at, from the outer one to the bore's: [`RINGS`] pieces of a solid one's.
    fn rings(&self) -> impl Iterator<Item = f64> + Clone + use<> {
        let [outer, inner] = self.radii();
        let pieces = if outer > 0.0 { (RINGS as f64 * (outer - inner) / outer).ceil().max(1.0) as usize } else { 1 };
        (0..=pieces).map(move |k| outer + (inner - outer) * k as f64 / pieces as f64)
    }

    /// The shear stresses at (y, z) per unit V_y, V_z and T, that of T only when `twisted`.
    fn unit(&self, y: f64, z: f64, twisted: bool) -> Unit {
        let j = self.torsion;
        // The slope of a wall's flow through its thickness, over V q/I.
        let slope = self.poisson / (1.0 + self.poisson);
        match self.profile {
            BeamProfile::Rectangle { width, height } => {
                let [ty, tz] = if twisted { twist(width, height, y, z) } else { [0.0; 2] };
                let [yy, yz] = flexure(0.5 * width, 0.5 * height, self.poisson, y, z).map(|v| v / self.iz);
                let [zz, zy] = flexure(0.5 * height, 0.5 * width, self.poisson, z, y).map(|v| v / self.iy);
                [[yy, zy, ty / j], [yz, zz, tz / j]]
            }
            BeamProfile::Circle { .. } | BeamProfile::Pipe { .. } => {
                let [outer, inner] = self.radii();
                // V along p, q across it.
                let flexure = |p: f64, q: f64| {
                    let nu = self.poisson;
                    let k = 0.75 + 0.5 * nu;
                    let (a2, b2) = (outer * outer, inner * inner);
                    let r2 = (p * p + q * q).max(b2);
                    let bore = if b2 > 0.0 { a2 * b2 / (r2 * r2) } else { 0.0 };
                    let scale = -1.0 / (2.0 * (1.0 + nu) * self.iy);
                    let along = -k * (a2 + b2 + bore * (q * q - p * p)) + 0.75 * (p * p - q * q) + 0.5 * nu * p * p + (1.0 - 0.5 * nu) * q * q;
                    let across = (2.0 * k * bore - 1.5 + 2.0 + nu) * p * q;
                    (scale * along, scale * across)
                };
                let ((yy, yz), (zz, zy)) = (flexure(y, z), flexure(z, y));
                [[yy, zy, -z / j], [yz, zz, y / j]]
            }
            BeamProfile::I { height, width, web, flange } => {
                let (half, inner, middle) = (0.5 * web, 0.5 * height - flange, 0.5 * (height - flange));
                let (tip, near) = (0.5 * width, NEAR * height);
                // The flow a flange brings to the web, over the web's thickness.
                let joint = width * flange * middle / (self.iy * web);
                let (from, side, up) = (y.abs(), y.signum(), z.signum());
                if z.abs() < inner - near || (z.abs() <= inner + near && from <= half + near) {
                    let y = y.clamp(-half, half);
                    let along = joint + (inner * inner - z * z).max(0.0) / (2.0 * self.iy);
                    return [[(half * half - y * y) / (2.0 * self.iz), 0.0, 0.0], [0.0, along, 2.0 * y / j]];
                }
                let flow = |at: f64| up * middle * (tip - at).max(0.0) / self.iy;
                let (out, down) = if from > half + near {
                    (side * flow(from), 0.0)
                } else {
                    (flow(half) * y / half, joint * (1.0 - (z.abs() - inner) / flange).clamp(0.0, 1.0))
                };
                // Outside the flange's middle line the joint is as thick as the circle in it.
                let past = z - up * middle;
                let thicker = if from < half && past * up > 0.0 { joint_circle(flange, half - from) / flange } else { 1.0 };
                let along = (tip * tip - y * y).max(0.0) + slope * (z * z - middle * middle - flange * flange / 12.0);
                [[along / (2.0 * self.iz), out - slope * y * past / self.iy, -2.0 * past * thicker / j], [0.0, down, 0.0]]
            }
            BeamProfile::Box { width, height, thickness: t } => {
                // Along and across a unit shear force along p, for a box of w × h with h along p.
                let walls = |q: f64, p: f64, w: f64, h: f64, i: f64| {
                    let (iq, ip, middle) = (0.5 * w - t, 0.5 * h - t, 0.5 * (h - t));
                    let (past_q, past_p) = (q.abs() - iq, p.abs() - ip);
                    let joint = w * middle / (2.0 * i);
                    let turn = -p.signum() * middle / i;
                    let taper = |past: f64| (1.0 - past / t).clamp(0.0, 1.0);
                    let side = 0.5 * (w - t);
                    let (up, over) = (slope * (q * q - side * side - t * t / 12.0) / (2.0 * i), -slope * q * (p - p.signum() * middle) / i);
                    if past_q > NEAR * w.max(h) && past_p > NEAR * w.max(h) {
                        ((joint + up) * taper(past_p), (turn * iq * q.signum() + over) * taper(past_q))
                    } else if past_p >= past_q {
                        (0.0, turn * q + over)
                    } else {
                        (joint + (ip * ip - p * p).max(0.0) / (2.0 * i) + up, 0.0)
                    }
                };
                let (zz, zy) = walls(y, z, width, height, self.iy);
                let (yy, yz) = walls(z, y, height, width, self.iz);
                // The torque's, in a wall whose middle line is `past` inside the point.
                let flow = (width - t) * (height - t) / (width + height - 2.0 * t);
                let through = |past: f64| (flow + 2.0 * past) / j;
                let (out_y, out_z) = (y.abs() - 0.5 * (width - t), z.abs() - 0.5 * (height - t));
                let twist = if out_z > out_y { [-z.signum() * through(out_z), 0.0] } else { [0.0, y.signum() * through(out_y)] };
                [[yy, zy, twist[0]], [yz, zz, twist[1]]]
            }
            BeamProfile::General { .. } => [[0.0; 3]; 2],
        }
    }

    /// Whether the shear stresses, and the equivalent ones with them, are good enough to show: not for an I with a web
    /// wider than half its flanges. The normal stresses are, for every section.
    pub fn has_shear(&self) -> bool {
        !matches!(self.profile, BeamProfile::I { width, web, .. } if web > THICKEST_WEB * width)
    }

    /// The shear stresses τ_xy and τ_xz at (y, z), a point of the section's material.
    pub fn shear(&self, forces: [f64; 6], y: f64, z: f64) -> [f64; 2] {
        sheared(&self.unit(y, z, forces[3] != 0.0), forces)
    }

    /// Von Mises' equivalent stress at (y, z), a point of the section's material.
    pub fn von_mises(&self, forces: [f64; 6], y: f64, z: f64) -> f64 {
        equivalent(self.at(forces, y, z), self.shear(forces, y, z))
    }

    /// The largest equivalent stress in the section and the smallest, of the points it is searched at.
    pub fn equivalents(&self, forces: [f64; 6]) -> [Fibre; 2] {
        let [_, vy, vz, _, my, mz] = forces;
        let mut best = [f64::NEG_INFINITY, f64::INFINITY].map(|stress| Fibre { stress, y: 0.0, z: 0.0 });
        let mut take = |stress: f64, y: f64, z: f64| {
            let [most, least] = &mut best;
            if stress > most.stress {
                *most = Fibre { stress, y, z };
            }
            if stress < least.stress {
                *least = Fibre { stress, y, z };
            }
        };
        for p in self.points.iter() {
            take(equivalent(self.at(forces, p.y, p.z), sheared(&p.shear, forces)), p.y, p.z);
        }
        if matches!(self.outline, Outline::Round { .. }) {
            // Where bending pulls and pushes most, and the diameter across the shear force.
            for (y, z) in [(-mz, my), (-vz, vy)] {
                let m = libm::hypot(y, z);
                for (r, sign) in self.rings().flat_map(|r| [(r, 1.0), (r, -1.0)]).filter(|_| m > 0.0) {
                    let (y, z) = (sign * r * y / m, sign * r * z / m);
                    take(self.von_mises(forces, y, z), y, z);
                }
            }
        }
        best
    }

    /// The largest equivalent stress in the section.
    pub fn worst(&self, forces: [f64; 6]) -> Fibre {
        let [most, _] = self.equivalents(forces);
        most
    }

    /// How large the shear stresses are that [`Fibres::at`] leaves out, as the normal stress they count as in von
    /// Mises' (√3 times): the mean one of the shear forces, V/A, and the largest of the torque, T r / J. To
    /// tell whether they may matter, not to assess them.
    pub fn shear_measure(&self, [_, vy, vz, t, _, _]: [f64; 6]) -> f64 {
        3f64.sqrt() * (libm::hypot(vy, vz) / self.area + t.abs() * self.arm / self.torsion)
    }

    /// The normal stress that warping adds at the flanges' tips of an I under `torque` where an end is held against it,
    /// which [`Fibres::at`] leaves out: T a ω/I_w with a = √(E I_w/(G J)), I_w = t_f b³ h²/24 and ω = h b/4, h between the
    /// flanges' middles. That is the most a uniform torque gives, in a member long beside a and free to warp at its other
    /// end (V. Z. Vlasov, *Thin-Walled Elastic Beams*, 2nd ed., Israel Program for Scientific Translations 1961). To tell
    /// whether it may matter, not to assess it: how far a joint holds the warping is not known. J is the stresses'
    /// ([`joined_torsion`]), the real section's; the beam's stiffness has the profile's, a few percent more. 0 for the
    /// other sections: a round one does not warp, a box or a solid one little.
    pub fn warping_measure(&self, torque: f64) -> f64 {
        let BeamProfile::I { height, width, flange, .. } = self.profile else { return 0.0 };
        let between = height - flange;
        let constant = flange * width.powi(3) * between * between / 24.0;
        let decay = (2.0 * (1.0 + self.poisson) * constant / self.torsion).sqrt();
        torque.abs() * decay * 0.25 * between * width / constant
    }

    /// The stress at (y, z) under the section forces N, V_y, V_z, T, M_y, M_z.
    pub fn at(&self, [n, _, _, _, my, mz]: [f64; 6], y: f64, z: f64) -> f64 {
        n / self.area + my * z / self.iy - mz * y / self.iz
    }

    /// The largest (most tensile) and the smallest (most compressive) stress in the section.
    pub fn extremes(&self, forces: [f64; 6]) -> [Fibre; 2] {
        let [_, _, _, _, my, mz] = forces;
        let (y, z) = match self.outline {
            // Towards the corner both moments pull on: M_y > 0 pulls on +z, M_z > 0 on −y.
            Outline::Corners { y, z } => (if mz > 0.0 { -y } else { y }, if my < 0.0 { -z } else { z }),
            Outline::Round { radius } => {
                let m = libm::hypot(my, mz);
                if m > 0.0 { (-radius * mz / m, radius * my / m) } else { (0.0, radius) }
            }
        };
        [(y, z), (-y, -z)].map(|(y, z)| Fibre { stress: self.at(forces, y, z), y, z })
    }

    /// The fractions strictly between the ends of a straight element of length `length` where the
    /// largest or the smallest stress may peak, its forces varying as [`BeamForces::along`] says.
    pub fn peaks(&self, forces: &BeamForces, length: f64) -> Vec<f64> {
        // Each of N, M_y, M_z is c₀ + c₁ t + c₂ t².
        let [a, b] = forces.ends;
        let bulge = |shear: usize| 0.5 * length * (a[shear] - b[shear]);
        let quadratic = |c: usize, k: f64| [a[c], b[c] - a[c] + k, -k];
        let (n, my, mz) = (quadratic(0, 0.0), quadratic(4, bulge(2)), quadratic(5, -bulge(1)));
        let inside = |t: &f64| *t > 0.0 && *t < 1.0;
        match self.outline {
            // The stress at each corner is a parabola: the peaks are its vertices.
            Outline::Corners { y, z } => [(y, z), (y, -z), (-y, z), (-y, -z)]
                .into_iter()
                .filter_map(|(y, z)| {
                    let c = |k: usize| n[k] / self.area + my[k] * z / self.iy - mz[k] * y / self.iz;
                    (c(2) != 0.0).then(|| -c(1) / (2.0 * c(2)))
                })
                .filter(inside)
                .collect(),
            Outline::Round { radius } => {
                let value = |c: [f64; 3], t: f64| c[0] + t * (c[1] + t * c[2]);
                let rate = |c: [f64; 3], t: f64| c[1] + 2.0 * c[2] * t;
                // d/dt of N/A ± (R/I) |M|, times |M|: its sign, without dividing by |M|.
                let slope = |sign: f64, t: f64| {
                    let (y, z) = (value(my, t), value(mz, t));
                    rate(n, t) / self.area * libm::hypot(y, z) + sign * radius / self.iy * (y * rate(my, t) + z * rate(mz, t))
                };
                let mut out = Vec::new();
                for sign in [1.0, -1.0] {
                    for k in 0..PIECES {
                        let (mut lo, mut hi) = (k as f64 / PIECES as f64, (k + 1) as f64 / PIECES as f64);
                        let from = slope(sign, lo);
                        if from * slope(sign, hi) > 0.0 {
                            continue;
                        }
                        for _ in 0..HALVINGS {
                            let t = 0.5 * (lo + hi);
                            if from * slope(sign, t) > 0.0 { lo = t } else { hi = t }
                        }
                        out.push(0.5 * (lo + hi));
                    }
                }
                out.retain(inside);
                out
            }
        }
    }
}

/// The shear stresses of `forces` from those per unit force.
fn sheared(unit: &Unit, [_, vy, vz, t, _, _]: [f64; 6]) -> [f64; 2] {
    unit.map(|[a, b, c]| a * vy + b * vz + c * t)
}

fn equivalent(normal: f64, [a, b]: [f64; 2]) -> f64 {
    (normal * normal + 3.0 * (a * a + b * b)).sqrt()
}

/// The diameter of the largest circle in the joint of an I that touches the flange's outer face `inside` the web's
/// side: it ends at the re-entrant corner, t + `inside`²/t, or at the web's side if the web is thicker than twice the
/// flange. Opposite the web's middle that is t_f + t_w²/(4 t_f) (A. F. Hughes, D. C. Iles, A. S. Malik, *Design of
/// Steel Beams in Torsion*, SCI P385, 2011, app. B.2, for no fillet; after I. A. El Darwish, B. G. Johnston, *Torsion
/// of structural shapes*, J. Struct. Div. ASCE 91(ST1), 1965). Torsion's stress is largest where the largest circle
/// in a section touches a straight or convex side, and is G Θ times its diameter for one small beside the section
/// (G. W. Trayer, H. W. March, *The torsion of members having sections common in aircraft construction*, NACA
/// Report 334, 1930).
fn joint_circle(flange: f64, inside: f64) -> f64 {
    if inside <= flange { flange + inside * inside / flange } else { 2.0 * inside }
}

/// The torsion constant of an I with no fillets, its strips' free ends and joints counted: each flange a rectangle
/// (b t³/3 less 0.105 t⁴ at each end, for one wider than thick), the web between them a strip, h t³/3, and α D⁴ more at
/// each joint, with D its circle and
///
/// α = −0.042 + 0.2204 r − 0.0725 r², r = t_w/t_f
///
/// (SCI P385, app. B.2, after El Darwish and Johnston). In a flange narrower than thick the circle is as wide as the
/// flange: no larger one fits. That α is for webs that end at the flanges. Where the web is
/// so thick that the joint's circle is the web's own, t_w > 2 t_f, it is the web that runs through: a rectangle as
/// high as the section (Timoshenko and Goodier, §109) and the flanges' four outstands.
fn joined_torsion(height: f64, width: f64, web: f64, flange: f64) -> f64 {
    if web > 2.0 * flange {
        let through = BeamProfile::Rectangle { width: web, height }.properties(0.0).torsion;
        return through + 2.0 * (width - web) * flange.powi(3) / 3.0 - 0.42 * flange.powi(4);
    }
    let ratio = web / flange;
    let alpha = -0.042 + 0.2204 * ratio - 0.0725 * ratio * ratio;
    let flanges = 2.0 * BeamProfile::Rectangle { width, height: flange }.properties(0.0).torsion;
    flanges + (height - 2.0 * flange) * web.powi(3) / 3.0 + 2.0 * alpha * joint_circle(flange, 0.5 * web).min(width).powi(4)
}

/// The shear stresses along and across a shear force V on a rectangle, times I/V, at p along it and q across it, with
/// the half depth a along the force and the half width b: with c = ν/(1 + ν),
///
/// (a² − p²)/2 + ∂φ/∂q and −∂φ/∂p, where ∇²φ = c q and φ = 0 on the outline
///
/// (Timoshenko and Goodier, §124). φ is summed in the direction whose terms fall faster at the point, as
///
/// c (q³ − b² q)/6 + c Σ (−1)^{n+1} 2b²/(n²π²) k⁻¹ cosh(kp)/cosh(ka) sin(kq), k = nπ/b, or as
/// c q (p² − a²)/2 + c Σ (−1)^m 8ab/((2m+1)²π²) l⁻¹ sinh(lq)/sinh(lb) cos(lp), l = (2m+1)π/2a.
fn flexure(a: f64, b: f64, poisson: f64, p: f64, q: f64) -> [f64; 2] {
    let pi = std::f64::consts::PI;
    let (to_a, to_b) = ((a - p.abs()).max(0.0), (b - q.abs()).max(0.0));
    let (across_first, mut sign) = (to_a * a >= to_b * b, 1.0);
    let (mut slope_q, mut slope_p) = if across_first { ((3.0 * q * q - b * b) / 6.0, 0.0) } else { (0.5 * (p * p - a * a), p * q) };
    for n in 1..=FLEXURE_TERMS {
        // The term's rate, how far it has fallen at the point, its mirror image's share and its size.
        let (k, near, far, size) = if across_first {
            let n = f64::from(n);
            let k = n * pi / b;
            (k, libm::exp(-k * to_a) / (1.0 + libm::exp(-2.0 * k * a)), libm::exp(-2.0 * k * p.abs()), 2.0 * b * b / (n * n * pi * pi))
        } else {
            let n = f64::from(2 * n - 1);
            let k = 0.5 * n * pi / a;
            (k, libm::exp(-k * to_b) / (1.0 - libm::exp(-2.0 * k * b)), libm::exp(-2.0 * k * q.abs()), 8.0 * a * b / (n * n * pi * pi))
        };
        if near < SMALL {
            break;
        }
        let (even, odd) = (sign * size * near * (1.0 + far), sign * size * near * (1.0 - far));
        if across_first {
            slope_q += even * libm::cos(k * q);
            slope_p += odd * p.signum() * libm::sin(k * q);
        } else {
            slope_q += even * libm::cos(k * p);
            slope_p -= odd * q.signum() * libm::sin(k * p);
        }
        sign = -sign;
    }
    let c = poisson / (1.0 + poisson);
    // None crosses a side, which the series only comes close to in a corner.
    let along = if to_a > 0.0 { 0.5 * to_a * (a + p.abs()) + c * slope_q } else { 0.0 };
    let across = if to_b > 0.0 { -c * slope_p } else { 0.0 };
    [along, across]
}

/// Saint-Venant's shear stresses (τ_xy, τ_xz) in a twisted rectangle, times J/T: Prandtl's stress function φ of
/// Timoshenko and Goodier, §109, with X along the short side 2a and Y along the long one 2b,
///
/// φ = (32 a²/π³) Σ_{n odd} (−1)^{(n−1)/2} n⁻³ [1 − cosh(nπY/2a)/cosh(nπb/2a)] cos(nπX/2a),
///
/// whose part without the hyperbolic cosines is a² − X².
fn twist(width: f64, height: f64, y: f64, z: f64) -> [f64; 2] {
    let upright = width <= height;
    let (a, b, x, along) = if upright { (0.5 * width, 0.5 * height, y, z) } else { (0.5 * height, 0.5 * width, z, y) };
    let pi = std::f64::consts::PI;
    let (mut slope_x, mut slope_y, mut sign) = (0.0, 0.0, 1.0);
    for n in (0..TERMS).map(|k| f64::from(2 * k + 1)) {
        let k = n * pi / (2.0 * a);
        // cosh(kY)/cosh(kb) and sinh(kY)/cosh(kb), without overflow.
        let (near, far) = (libm::exp(k * (along.abs() - b)), libm::exp(-k * (along.abs() + b)));
        let whole = 1.0 + libm::exp(-2.0 * k * b);
        if near < SMALL {
            break;
        }
        slope_x += sign / (n * n) * (near + far) / whole * libm::sin(k * x);
        slope_y += sign / (n * n) * along.signum() * (near - far) / whole * libm::cos(k * x);
        sign = -sign;
    }
    let scale = 16.0 * a / (pi * pi);
    // −∂φ/∂X and ∂φ/∂Y.
    let (p, q) = (2.0 * x - scale * slope_x, -scale * slope_y);
    if upright { [q, p] } else { [-p, -q] }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;

    const FORCES: [f64; 6] = [12_000.0, 0.0, 0.0, 0.0, 3.0e6, -1.1e6];

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(1.0)
    }

    /// Hand formulas, section by section: N/A + |M_y|/W_y + |M_z|/W_z at a corner, with the
    /// section moduli W written out, and N/A + √(M_y² + M_z²)/W on a round one.
    #[test]
    fn every_sections_extremes_match_its_moduli() {
        let [n, .., my, mz] = FORCES;
        let (my, mz) = (my.abs(), mz.abs());
        let corner = |a: f64, wy: f64, wz: f64| [n / a + my / wy + mz / wz, n / a - my / wy - mz / wz];
        let round = |a: f64, w: f64| [n / a + libm::hypot(my, mz) / w, n / a - libm::hypot(my, mz) / w];
        // I 200 × 100, web 6, flanges 10: I_y = (100·200³ − 94·180³)/12, I_z = (2·10·100³ + 180·6³)/12.
        let (iy, iz) = ((100.0 * 8.0e6 - 94.0 * 5_832_000.0) / 12.0, (2.0e7 + 180.0 * 216.0) / 12.0);
        // Box 80 × 120, wall 5: 70 × 110 taken out.
        let (by, bz) = ((80.0 * 1_728_000.0 - 70.0 * 1_331_000.0) / 12.0, (120.0 * 512_000.0 - 110.0 * 343_000.0) / 12.0);
        for (profile, want) in [
            // b h²/6 and h b²/6.
            (BeamProfile::Rectangle { width: 60.0, height: 90.0 }, corner(5400.0, 81_000.0, 54_000.0)),
            (BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 }, corner(3080.0, iy / 100.0, iz / 50.0)),
            (BeamProfile::Box { width: 80.0, height: 120.0, thickness: 5.0 }, corner(1900.0, by / 60.0, bz / 40.0)),
            // π R³/4 and π (R⁴ − r⁴)/(4 R).
            (BeamProfile::Circle { radius: 40.0 }, round(1600.0 * PI, 16_000.0 * PI)),
            (BeamProfile::Pipe { radius: 50.0, thickness: 5.0 }, round(475.0 * PI, (6_250_000.0 - 4_100_625.0) * PI / 200.0)),
        ] {
            let fibres = Fibres::new(&profile, 0.3).unwrap();
            let got = fibres.extremes(FORCES);
            for (g, w) in got.iter().zip(want) {
                assert!(close(g.stress, w), "{profile:?}: {g:?}, not {w}");
                assert!(close(fibres.at(FORCES, g.y, g.z), g.stress));
            }
            // M_y > 0 pulls on +z and M_z < 0 on +y; no point of the section has more.
            assert!(got[0].y > 0.0 && got[0].z > 0.0);
            for k in 0..720 {
                let a = f64::from(k) * PI / 360.0;
                let (y, z) = match fibres.outline {
                    Outline::Corners { y, z } => (y * a.cos().signum() * a.cos().abs().sqrt(), z * a.sin()),
                    Outline::Round { radius } => (radius * a.cos(), radius * a.sin()),
                };
                let s = fibres.at(FORCES, y, z);
                assert!(s <= got[0].stress * (1.0 + 1e-12) && s >= got[1].stress - 1e-12 * got[1].stress.abs(), "{profile:?} at {a}");
            }
        }
        let general = BeamProfile::General { area: 1.0, iy: 1.0, iz: 1.0, torsion: 1.0, shear_y: 0.5, shear_z: 0.5 };
        assert!(Fibres::new(&general, 0.3).is_none());
    }

    /// A round bar twisted by T has 2 T/(π R³) at its surface; a square one of side a, T/(0.208 a³), of which the
    /// measure takes the arm as the whole side.
    #[test]
    fn the_shear_measure_is_the_torsion_stress() {
        let twist = [0.0, 0.0, 0.0, 1.0e6, 0.0, 0.0];
        let round = Fibres::new(&BeamProfile::Circle { radius: 20.0 }, 0.3).unwrap();
        assert!(close(round.shear_measure(twist), 3f64.sqrt() * 2.0e6 / (PI * 8000.0)));
        let square = Fibres::new(&BeamProfile::Rectangle { width: 40.0, height: 40.0 }, 0.3).unwrap();
        let ratio = square.shear_measure(twist) / (3f64.sqrt() * 1.0e6 / (0.208 * 64_000.0));
        assert!((1.0..1.5).contains(&ratio), "{ratio}");
        assert!(close(round.shear_measure([9.0, 300.0, -400.0, 0.0, 7.0, 7.0]), 3f64.sqrt() * 500.0 / (400.0 * PI)));
    }

    /// The extremes along an element, at its ends and the found peaks, against a fine sweep: two
    /// line loads whose moments peak at different places, with an axial force that grows.
    #[test]
    fn the_peaks_along_an_element_miss_nothing() {
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let length = 2000.0;
        for (vy, vz) in [([-900.0, 300.0], [-2500.0, 2100.0]), ([400.0, -1500.0], [-300.0, 2600.0]), ([0.0, 0.0], [-2000.0, 2000.0])] {
            // End moments in equilibrium with the shears: M_y grows by the area under V_z, M_z
            // falls by that under V_y.
            let (my, mz) = ([1.0e5, 1.0e5 + length * (vz[0] + vz[1]) / 2.0], [-2.0e5, -2.0e5 - length * (vy[0] + vy[1]) / 2.0]);
            let end = |k: usize| [[5000.0, 30_000.0][k], vy[k], vz[k], 0.0, my[k], mz[k]];
            let forces = BeamForces { axes: [axes; 2], ends: [end(0), end(1)] };
            for profile in [
                BeamProfile::Rectangle { width: 60.0, height: 90.0 },
                BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 },
                BeamProfile::Circle { radius: 40.0 },
                BeamProfile::Pipe { radius: 50.0, thickness: 5.0 },
            ] {
                let fibres = Fibres::new(&profile, 0.3).unwrap();
                let over = |ts: &mut dyn Iterator<Item = f64>| {
                    ts.map(|t| fibres.extremes(forces.along(length, t)))
                        .fold([f64::MIN, f64::MAX], |[hi, lo], [a, b]| [hi.max(a.stress), lo.min(b.stress)])
                };
                let found = over(&mut fibres.peaks(&forces, length).into_iter().chain([0.0, 1.0]));
                let swept = over(&mut (0..=20_000).map(|k| f64::from(k) / 20_000.0));
                for (f, s) in found.iter().zip(swept) {
                    // The sweep can only miss: by its step squared.
                    assert!((f - s).abs() < 1e-6 * s.abs().max(1.0), "{profile:?}: {found:?}, swept {swept:?}");
                }
                assert!(found[0] >= swept[0] - 1e-9 && found[1] <= swept[1] + 1e-9, "{profile:?}: {found:?}, swept {swept:?}");
            }
        }
    }

    const PROFILES: [BeamProfile; 7] = [
        BeamProfile::Rectangle { width: 60.0, height: 90.0 },
        BeamProfile::Rectangle { width: 80.0, height: 20.0 },
        BeamProfile::I { height: 80.0, width: 46.0, web: 3.8, flange: 5.2 },
        BeamProfile::Box { width: 80.0, height: 120.0, thickness: 4.0 },
        BeamProfile::Circle { radius: 40.0 },
        BeamProfile::Pipe { radius: 50.0, thickness: 5.0 },
        BeamProfile::Pipe { radius: 50.0, thickness: 30.0 },
    ];

    /// Whether (y, z) is in the material.
    fn inside(profile: &BeamProfile, y: f64, z: f64) -> bool {
        let (y, z) = (y.abs(), z.abs());
        match *profile {
            BeamProfile::Rectangle { width, height } => y < 0.5 * width && z < 0.5 * height,
            BeamProfile::I { height, width, web, flange } => z < 0.5 * height && y < if z > 0.5 * height - flange { 0.5 * width } else { 0.5 * web },
            BeamProfile::Box { width, height, thickness: t } => y < 0.5 * width && z < 0.5 * height && (y > 0.5 * width - t || z > 0.5 * height - t),
            BeamProfile::Circle { radius } => libm::hypot(y, z) < radius,
            BeamProfile::Pipe { radius, thickness } => (radius - thickness..radius).contains(&libm::hypot(y, z)),
            BeamProfile::General { .. } => false,
        }
    }

    /// The box around a section, half of it.
    fn half(profile: &BeamProfile) -> [f64; 2] {
        match *profile {
            BeamProfile::Rectangle { width, height } | BeamProfile::I { height, width, .. } | BeamProfile::Box { width, height, .. } => {
                [0.5 * width, 0.5 * height]
            }
            BeamProfile::Circle { radius } | BeamProfile::Pipe { radius, .. } => [radius; 2],
            BeamProfile::General { .. } => [0.0; 2],
        }
    }

    /// The shear stresses add up to the forces they come from: ∫ τ_xy dA = V_y, ∫ τ_xz dA = V_z and
    /// ∫ (y τ_xz − z τ_xy) dA = T, on a fine grid of points. In the thin walls of an I and a box a few percent of the
    /// force is in what thin-wall theory leaves out, and an open wall's torque is half in the turns at its ends.
    #[test]
    fn the_shear_stresses_add_up_to_their_forces() {
        const GRID: i32 = 400;
        for profile in PROFILES {
            let fibres = Fibres::new(&profile, 0.3).unwrap();
            let [b, h] = half(&profile);
            let cell = 4.0 * b * h / f64::from(GRID * GRID);
            let mut sums = [[0.0; 3]; 3];
            for i in 0..GRID {
                for k in 0..GRID {
                    let at = |i: i32, half: f64| (2.0 * (f64::from(i) + 0.5) / f64::from(GRID) - 1.0) * half;
                    let (y, z) = (at(i, b), at(k, h));
                    if !inside(&profile, y, z) {
                        continue;
                    }
                    for (c, sum) in sums.iter_mut().enumerate() {
                        let [ty, tz] = fibres.unit(y, z, c == 2).map(|row| row[c] * cell);
                        for (sum, v) in sum.iter_mut().zip([ty, tz, y * tz - z * ty]) {
                            *sum += v;
                        }
                    }
                }
            }
            let (thin, open) = (matches!(profile, BeamProfile::Box { .. }), matches!(profile, BeamProfile::I { .. }));
            for (c, sum) in sums.iter().enumerate() {
                for (k, got) in sum.iter().enumerate() {
                    let want = if c != k {
                        0.0
                    } else if c == 2 && open {
                        0.5
                    } else {
                        1.0
                    };
                    let tolerance = if thin || open { 0.05 } else { 0.01 };
                    // A moment against the forces' unit: over the section's size.
                    let scale = if k == 2 && c != 2 {
                        b.max(h)
                    } else if k != 2 && c == 2 {
                        1.0 / b.max(h)
                    } else {
                        1.0
                    };
                    assert!((got - want).abs() < tolerance * scale, "{profile:?}: force {c} gives {sum:?}");
                }
            }
        }
    }

    /// The mesh to draw covers the material once, and its stresses are those of the section: the largest is no more than
    /// the largest found, and comes near it.
    #[test]
    fn the_mesh_covers_the_section_and_has_its_stress() {
        let forces = [4e3, -2e3, 5e3, 3e4, 2e5, -1e5];
        for profile in [
            BeamProfile::Rectangle { width: 30.0, height: 50.0 },
            BeamProfile::Circle { radius: 20.0 },
            BeamProfile::Pipe { radius: 20.0, thickness: 2.0 },
            BeamProfile::I { height: 80.0, width: 46.0, web: 3.8, flange: 5.2 },
            BeamProfile::Box { width: 40.0, height: 60.0, thickness: 3.0 },
        ] {
            let f = Fibres::new(&profile, 0.3).unwrap();
            let m = f.mesh();
            assert_eq!(m.points.len(), m.inside.len());
            let area: f64 = m
                .triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.map(|k| m.points[k as usize]);
                    ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / 2.0
                })
                .sum();
            // A polygon of 72 sides has 0.13 % less than its circle.
            assert!((area.abs() / f.area - 1.0).abs() < 2e-3, "{profile:?}: {area}, not {}", f.area);
            let most = m.inside.iter().map(|[y, z]| f.von_mises(forces, *y, *z)).fold(0.0, f64::max);
            let found = f.worst(forces).stress;
            assert!(most <= found * 1.003 && most > 0.97 * found, "{profile:?}: {most}, not {found}");
        }
    }

    /// No shear stress crosses a free surface: exactly on a round section's, within the series' end on a rectangle's.
    #[test]
    fn no_shear_crosses_a_free_surface() {
        for (outer, thickness) in [(40.0, None), (50.0, Some(5.0)), (50.0, Some(30.0))] {
            let profile = thickness.map_or(BeamProfile::Circle { radius: outer }, |thickness| BeamProfile::Pipe { radius: outer, thickness });
            let fibres = Fibres::new(&profile, 0.3).unwrap();
            for r in fibres.radii().into_iter().filter(|r| *r > 0.0) {
                for k in 0..36 {
                    let (s, c) = (libm::sin(f64::from(k) * PI / 18.0), libm::cos(f64::from(k) * PI / 18.0));
                    let [ty, tz] = fibres.shear([0.0, 700.0, -400.0, 9000.0, 0.0, 0.0], r * c, r * s);
                    assert!((ty * c + tz * s).abs() < 1e-12, "{profile:?} at {r}, {k}");
                }
            }
        }
        for (width, height) in [(60.0, 90.0), (80.0, 20.0)] {
            let fibres = Fibres::new(&BeamProfile::Rectangle { width, height }, 0.3).unwrap();
            let forces = [0.0, 700.0, -400.0, 9000.0, 0.0, 0.0];
            let most = fibres.worst(forces).stress / 3f64.sqrt();
            for k in -9..=9 {
                let t = f64::from(k) / 20.0;
                assert!(fibres.shear(forces, 0.5 * width, t * height)[0].abs() < 1e-2 * most);
                assert!(fibres.shear(forces, t * width, 0.5 * height)[1].abs() < 1e-2 * most);
            }
        }
    }

    /// A rectangle's flexure balances the bending stress it goes with, ∂τ_along/∂p + ∂τ_across/∂q = −V p/I, and is one
    /// field whichever way it is summed.
    #[test]
    fn a_rectangles_flexure_is_in_equilibrium() {
        let h = 1e-4;
        for (a, b) in [(0.7, 1.0), (1.0, 1.0), (1.0, 0.1), (0.1, 1.0)] {
            for (p, q) in [(0.2, 0.3), (0.5, 0.8), (-0.3, 0.9), (0.6, -0.2), (-0.9, -0.5)] {
                let at = |dp: f64, dq: f64| flexure(a, b, 0.3, p * a + dp * a, q * b + dq * b);
                let rate = (at(h, 0.0)[0] - at(-h, 0.0)[0]) / (2.0 * h * a) + (at(0.0, h)[1] - at(0.0, -h)[1]) / (2.0 * h * b);
                assert!((rate + p * a).abs() < 1e-5 * (a + b), "{a} × {b} at {p}, {q}: {rate}");
            }
        }
    }

    /// A solved shear stress field: points with the stresses there per unit V_y, V_z and T.
    type Solved = Vec<([f64; 2], Unit)>;

    /// The shear stresses of a rectangle, box or I solved numerically, none of the formulas above in them: Saint-Venant's
    /// torsion and flexure for the warping U (W. D. Pilkey, *Analysis and Design of Elastic Beams*, Wiley 2002, ch. 6),
    ///
    /// τ = (∇U − g)/(c I) with ∇·τ = −y/I and no shear across the outline, c = 2 (1 + ν), for V_y with
    /// g = ν ((y² − z²)/2, y z), for V_z with the axes changed over, and for T τ = (∇U + (−z, y))/J with ∇·τ = 0,
    ///
    /// by nine-node elements on a grid through the section's corners and conjugate gradients. The points are the
    /// middles of the elements and of their sides on the outline, those next to a re-entrant corner left out.
    fn solved(profile: &BeamProfile, nu: f64) -> Solved {
        let [b, h] = half(profile);
        let (iy, iz, t) = match *profile {
            BeamProfile::I { web, flange, .. } => (0.5 * web, h - flange, web.max(flange)),
            BeamProfile::Box { thickness, .. } => (b - thickness, h - thickness, thickness),
            _ => (0.0, 0.0, 0.0),
        };
        let size = match *profile {
            BeamProfile::I { web, flange, .. } => 0.5 * web.min(flange),
            BeamProfile::Box { thickness, .. } => 0.5 * thickness,
            _ => 0.25 * b.min(h),
        };
        // Lines through 0, the inner corner and the outline, closer together towards each.
        let lines = |inner: f64, outer: f64| {
            let stops: Vec<f64> = if inner > 0.0 { vec![-outer, -inner, 0.0, inner, outer] } else { vec![-outer, 0.0, outer] };
            let mut out = vec![-outer];
            for w in stops.windows(2) {
                let n = ((w[1] - w[0]) / size).ceil().max(3.0);
                out.extend((1..=n as usize).map(|k| w[0] + (w[1] - w[0]) * 0.5 * (1.0 - libm::cos(PI * k as f64 / n))));
            }
            out
        };
        let (ys, zs) = (lines(iy, b), lines(iz, h));
        let (ny, nz) = (ys.len() - 1, zs.len() - 1);
        let mid = |v: &[f64], k: usize| 0.5 * (v[k] + v[k + 1]);
        let has = |i: usize, k: usize| i < ny && k < nz && inside(profile, mid(&ys, i), mid(&zs, k));
        let elements: Vec<[usize; 2]> = (0..ny).flat_map(|i| (0..nz).map(move |k| [i, k])).filter(|e| has(e[0], e[1])).collect();
        let node = |[i, k]: [usize; 2], n: usize| (2 * i + n / 3) * (2 * nz + 1) + 2 * k + n % 3;
        // The shape functions at (a, b) of an element, −1 to 1, and their gradients in the section.
        let shapes = |[i, k]: [usize; 2], a: f64, b: f64| {
            let line = |x: f64| ([0.5 * x * (x - 1.0), 1.0 - x * x, 0.5 * x * (x + 1.0)], [x - 0.5, -2.0 * x, x + 0.5]);
            let ((fa, da), (fb, db)) = (line(a), line(b));
            let (hy, hz) = (0.5 * (ys[i + 1] - ys[i]), 0.5 * (zs[k + 1] - zs[k]));
            let n: [[f64; 3]; 9] = std::array::from_fn(|n| {
                let (p, q) = (n / 3, n % 3);
                [fa[p] * fb[q], da[p] * fb[q] / hy, fa[p] * db[q] / hz]
            });
            ([mid(&ys, i) + a * hy, mid(&zs, k) + b * hz], n, hy * hz)
        };
        let loads = |[y, z]: [f64; 2]| {
            let (d, m) = (0.5 * nu * (y * y - z * z), nu * y * z);
            [[d, m], [m, -d], [z, -y]]
        };
        let c = 2.0 * (1.0 + nu);
        let gauss = [(-0.6f64.sqrt(), 5.0 / 9.0), (0.0, 8.0 / 9.0), (0.6f64.sqrt(), 5.0 / 9.0)];
        let rule: Vec<[f64; 3]> = gauss.iter().flat_map(|(a, v)| gauss.iter().map(move |(b, w)| [*a, *b, v * w])).collect();
        let count = (2 * ny + 1) * (2 * nz + 1);
        let (mut moments, mut force, mut stiffness) = ([0.0; 2], vec![[0.0; 3]; count], Vec::new());
        for &e in &elements {
            let mut k = [[0.0; 9]; 9];
            for &[a, b, w] in &rule {
                let (at, n, area) = shapes(e, a, b);
                let w = w * area;
                let g = loads(at);
                moments = [moments[0] + w * at[1] * at[1], moments[1] + w * at[0] * at[0]];
                for (p, [v, py, pz]) in n.iter().enumerate() {
                    for (q, [_, qy, qz]) in n.iter().enumerate() {
                        k[p][q] += w * (py * qy + pz * qz);
                    }
                    for (f, (g, body)) in force[node(e, p)].iter_mut().zip(g.iter().zip([at[0], at[1], 0.0])) {
                        *f += w * (py * g[0] + pz * g[1] + c * body * v);
                    }
                }
            }
            stiffness.push(k);
        }
        // U is free up to a constant, which conjugate gradients leave as it starts.
        let mut diagonal = vec![0.0; count];
        for (e, k) in elements.iter().zip(&stiffness) {
            (0..9).for_each(|p| diagonal[node(*e, p)] += k[p][p]);
        }
        let solve = |case: usize| {
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
            let scaled = |r: &[f64]| -> Vec<f64> { r.iter().zip(&diagonal).map(|(r, d)| if *d > 0.0 { r / d } else { 0.0 }).collect() };
            let mut u = vec![0.0; count];
            let mut r: Vec<f64> = force.iter().map(|f| f[case]).collect();
            let mut p = scaled(&r);
            let mut rho = dot(&r, &p);
            let end = 1e-16 * rho;
            for _ in 0..5000 {
                if rho <= end {
                    break;
                }
                let mut q = vec![0.0; count];
                for (e, k) in elements.iter().zip(&stiffness) {
                    let own: [f64; 9] = std::array::from_fn(|n| p[node(*e, n)]);
                    (0..9).for_each(|n| q[node(*e, n)] += dot(&k[n], &own));
                }
                let step = rho / dot(&p, &q);
                u.iter_mut().zip(&p).for_each(|(u, p)| *u += step * p);
                r.iter_mut().zip(&q).for_each(|(r, q)| *r -= step * q);
                let s = scaled(&r);
                let next = dot(&r, &s);
                p.iter_mut().zip(&s).for_each(|(p, s)| *p = s + next / rho * *p);
                rho = next;
            }
            assert!(rho <= end, "{profile:?}: case {case} did not converge");
            u
        };
        let warping = [solve(0), solve(1), solve(2)];
        // ∇U − g at a point of an element.
        let field = |e: [usize; 2], a: f64, b: f64| {
            let (at, n, area) = shapes(e, a, b);
            let g = loads(at);
            let of = |case: usize| {
                let sum = |d: usize| (0..9).map(|p| n[p][d] * warping[case][node(e, p)]).sum::<f64>();
                [sum(1) - g[case][0], sum(2) - g[case][1]]
            };
            (at, [of(0), of(1), of(2)], area)
        };
        let torsion: f64 = elements
            .iter()
            .flat_map(|e| rule.iter().map(|&[a, b, w]| (field(*e, a, b), w)))
            .map(|((_, [_, _, [ty, tz]], area), w)| w * area * (ty * ty + tz * tz))
            .sum();
        let scale = [c * moments[1], c * moments[0], torsion];
        let mut out = Vec::new();
        for &[i, k] in &elements {
            let sides =
                [(1.0, 0.0, has(i + 1, k)), (-1.0, 0.0, i > 0 && has(i - 1, k)), (0.0, 1.0, has(i, k + 1)), (0.0, -1.0, k > 0 && has(i, k - 1))];
            for (a, b, _) in sides.into_iter().filter(|s| !s.2).chain([(0.0, 0.0, false)]) {
                let (at, t3, _) = field([i, k], a, b);
                if t == 0.0 || libm::hypot(at[0].abs() - iy, at[1].abs() - iz) > 0.75 * t {
                    out.push((at, [0, 1].map(|d| [0, 1, 2].map(|case| t3[case][d] / scale[case]))));
                }
            }
        }
        out
    }

    /// The largest stress of each force against the section solved numerically: no profile's is more than 3 % low, and at
    /// the solution's own points none is more than 8 % high. Away from re-entrant corners, where the exact stress has no
    /// bound.
    #[test]
    fn no_sections_shear_is_below_the_solved_one() {
        let mut next = mixtures();
        for profile in [
            BeamProfile::Rectangle { width: 60.0, height: 90.0 },
            BeamProfile::Rectangle { width: 120.0, height: 30.0 },
            BeamProfile::Rectangle { width: 10.0, height: 80.0 },
            BeamProfile::Box { width: 80.0, height: 120.0, thickness: 5.0 },
            BeamProfile::Box { width: 50.0, height: 50.0, thickness: 5.0 },
            BeamProfile::Box { width: 150.0, height: 50.0, thickness: 5.0 },
            BeamProfile::Box { width: 50.0, height: 50.0, thickness: 8.0 },
            BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 },
            BeamProfile::I { height: 100.0, width: 100.0, web: 10.0, flange: 10.0 },
            BeamProfile::I { height: 160.0, width: 82.0, web: 5.0, flange: 7.4 },
            BeamProfile::I { height: 80.0, width: 46.0, web: 3.8, flange: 5.2 },
            BeamProfile::I { height: 200.0, width: 200.0, web: 9.0, flange: 15.0 },
            // Flanges or webs much thicker than the other.
            BeamProfile::I { height: 300.0, width: 300.0, web: 8.0, flange: 40.0 },
            BeamProfile::I { height: 300.0, width: 300.0, web: 20.0, flange: 40.0 },
            BeamProfile::I { height: 200.0, width: 100.0, web: 20.0, flange: 10.0 },
            BeamProfile::I { height: 200.0, width: 100.0, web: 30.0, flange: 10.0 },
            BeamProfile::I { height: 100.0, width: 100.0, web: 30.0, flange: 10.0 },
        ] {
            let fibres = Fibres::new(&profile, 0.3).unwrap();
            let points = solved(&profile, 0.3);
            for case in 0..3 {
                let mut forces = [0.0; 6];
                forces[1 + case] = 1.0;
                let size = |[ty, tz]: [f64; 2]| libm::hypot(ty, tz);
                let most = points.iter().map(|(_, t)| size([t[0][case], t[1][case]])).fold(0.0, f64::max);
                let ours = points.iter().map(|([y, z], _)| size(fibres.shear(forces, *y, *z))).fold(0.0, f64::max);
                let worst = fibres.worst(forces).stress / 3f64.sqrt();
                assert!(worst >= 0.97 * most, "{profile:?}, force {case}: {worst}, solved {most}");
                assert!(ours <= 1.08 * most, "{profile:?}, force {case}: {ours} at the solved points, solved {most}");
            }
            // All six together, in mixtures: each up to about as large as its own stress.
            let sizes =
                [fibres.area, fibres.area, fibres.area, fibres.torsion / fibres.arm, fibres.iy / half(&profile)[1], fibres.iz / half(&profile)[0]];
            for _ in 0..40 {
                let forces = sizes.map(|size| next() * size);
                let most = points.iter().map(|([y, z], t)| equivalent(fibres.at(forces, *y, *z), sheared(t, forces))).fold(0.0, f64::max);
                let worst = fibres.worst(forces).stress;
                assert!(worst >= 0.97 * most, "{profile:?}, {forces:?}: {worst}, solved {most}");
            }
        }
    }

    /// Numbers from −1 to 1, the same ones each time (D. H. Lehmer's generator, with the multiplier of S. K. Park and
    /// K. W. Miller, 1988).
    fn mixtures() -> impl FnMut() -> f64 {
        let mut seed = 1u64;
        move || {
            seed = seed * 16807 % 2_147_483_647;
            seed as f64 / 2_147_483_647.0 * 2.0 - 1.0
        }
    }

    /// Under forces of every mixture no point of a section, inside it or on it, has more than `worst` finds, to 0.5 %.
    #[test]
    fn nothing_in_a_section_is_above_its_worst() {
        let profiles = [
            BeamProfile::Rectangle { width: 2.0, height: 2.0 },
            BeamProfile::Rectangle { width: 1.0, height: 3.0 },
            BeamProfile::Circle { radius: 1.0 },
            BeamProfile::Pipe { radius: 1.0, thickness: 0.6 },
            BeamProfile::Pipe { radius: 1.0, thickness: 0.1 },
            BeamProfile::I { height: 2.0, width: 1.0, web: 0.06, flange: 0.1 },
            BeamProfile::I { height: 1.0, width: 1.0, web: 0.3, flange: 0.1 },
            BeamProfile::I { height: 1.0, width: 1.0, web: 0.8, flange: 0.4 },
            BeamProfile::I { height: 1.0, width: 2.0, web: 1.8, flange: 0.02 },
            BeamProfile::Box { width: 0.8, height: 1.2, thickness: 0.05 },
            BeamProfile::Box { width: 0.5, height: 0.5, thickness: 0.08 },
        ];
        let mut next = mixtures();
        for profile in profiles {
            for poisson in [0.0, 0.3] {
                let fibres = Fibres::new(&profile, poisson).unwrap();
                let [b, h] = half(&profile).map(|v| 2.0 * v);
                let inside = |y: f64, z: f64| match profile {
                    BeamProfile::I { height, web, flange, .. } => y.abs() < 0.5 * web || z.abs() > 0.5 * height - flange,
                    BeamProfile::Box { width, height, thickness } => y.abs() > 0.5 * width - thickness || z.abs() > 0.5 * height - thickness,
                    BeamProfile::Circle { .. } | BeamProfile::Pipe { .. } => {
                        let [outer, inner] = fibres.radii();
                        (inner..=outer).contains(&libm::hypot(y, z))
                    }
                    _ => true,
                };
                let n = 41;
                let at = |k: usize, size: f64| size * ((k as f64 + 0.5) / n as f64 - 0.5);
                let points: Vec<_> = (0..n * n)
                    .map(|k| (at(k % n, b), at(k / n, h)))
                    .filter(|(y, z)| inside(*y, *z))
                    .map(|(y, z)| (y, z, fibres.unit(y, z, true)))
                    .collect();
                for _ in 0..25 {
                    // Each force as large as its stress makes it matter.
                    let forces = [
                        next() * fibres.area,
                        next() * fibres.area,
                        next() * fibres.area,
                        next() * fibres.torsion / fibres.arm,
                        next() * fibres.iy / h,
                        next() * fibres.iz / b,
                    ];
                    let worst = fibres.worst(forces).stress;
                    for (y, z, unit) in &points {
                        let here = equivalent(fibres.at(forces, *y, *z), sheared(unit, forces));
                        assert!(here <= 1.005 * worst, "{profile:?}, {forces:?}: {here} at {y}, {z}, over {worst}");
                    }
                }
            }
        }
        // Two mixtures whose largest is inside, off the axes.
        let pi = std::f64::consts::PI;
        for (profile, poisson, forces, (y, z)) in [
            (BeamProfile::Circle { radius: 1.0 }, 0.3, [1.1 * pi, 2.6 * pi / 3.6, 0.0, 0.0, 0.0, -0.225 * pi], (0.2, 0.0)),
            (BeamProfile::Rectangle { width: 2.0, height: 2.0 }, 0.0, [8.0, 8.0 / 3.0, 8.0 / 3.0, 0.0, 0.8, -0.8], (0.25, 0.25)),
        ] {
            let fibres = Fibres::new(&profile, poisson).unwrap();
            let (worst, here) = (fibres.worst(forces).stress, fibres.von_mises(forces, y, z));
            assert!(worst >= 0.999 * here, "{profile:?}: {worst}, {here} inside");
        }
    }

    /// An I with a web wider than half its flanges has no shear stresses to show; every other section has.
    #[test]
    fn a_thick_web_has_no_shear_to_show() {
        let shows = |web: f64| Fibres::new(&BeamProfile::I { height: 2.0, width: 1.0, web, flange: 0.2 }, 0.3).unwrap().has_shear();
        assert!(shows(0.05) && shows(0.5) && !shows(0.51) && !shows(0.9));
        assert!(PROFILES.iter().all(|p| Fibres::new(p, 0.3).unwrap().has_shear()));
    }

    /// Any I that may be drawn has a torsion constant, near its flanges' alone or more.
    #[test]
    fn a_narrow_or_thick_flange_has_a_torsion_constant() {
        for width in [1.5, 5.0, 10.0, 20.0, 100.0] {
            for flange in [0.5, 5.0, 10.0, 40.0] {
                for web in [0.1, 1.0, 1.4].into_iter().chain([0.5 * width, 0.99 * width]).filter(|w| *w < width) {
                    let j = joined_torsion(100.0, width, web, flange);
                    let flanges = 2.0 * BeamProfile::Rectangle { width, height: flange }.properties(0.0).torsion;
                    let polar = BeamProfile::I { height: 100.0, width, web, flange }.properties(0.0);
                    assert!(j > 0.7 * flanges && j < polar.iy + polar.iz, "{width}, {flange}, {web}: {j}, flanges {flanges}");
                }
            }
        }
    }

    /// The stresses of a round section solve Saint-Venant's equations, which with no shear across its surfaces have one
    /// solution: ∇·τ = −V p/I and ∂τ_q/∂p − ∂τ_p/∂q = −ν/(1 + ν) V q/I, and for a torque 0 and 2 T/J.
    #[test]
    fn a_round_sections_shear_solves_the_equations() {
        let (nu, step) = (0.3, 1e-3);
        for profile in [
            BeamProfile::Circle { radius: 40.0 },
            BeamProfile::Pipe { radius: 50.0, thickness: 5.0 },
            BeamProfile::Pipe { radius: 50.0, thickness: 30.0 },
        ] {
            let fibres = Fibres::new(&profile, nu).unwrap();
            let [outer, inner] = fibres.radii();
            for k in 0..24 {
                let (angle, r) = (f64::from(k) * 1.1, inner + (outer - inner) * (0.1 + 0.8 * f64::from(k % 5) / 4.0));
                let (y, z) = (r * libm::cos(angle), r * libm::sin(angle));
                let slope = |dy: f64, dz: f64| {
                    let (a, b) = (fibres.unit(y + dy, z + dz, true), fibres.unit(y - dy, z - dz, true));
                    [0, 1].map(|d| [0, 1, 2].map(|c| (a[d][c] - b[d][c]) / (2.0 * step)))
                };
                let (by_y, by_z) = (slope(step, 0.0), slope(0.0, step));
                let n = nu / (1.0 + nu) / fibres.iy;
                let want = [[-y / fibres.iy, -n * z], [-z / fibres.iy, n * y], [0.0, 2.0 / fibres.torsion]];
                for (c, [divergence, curl]) in want.into_iter().enumerate() {
                    let got = [by_y[0][c] + by_z[1][c], by_y[1][c] - by_z[0][c]];
                    assert!((got[0] - divergence).abs().max((got[1] - curl).abs()) < 1e-6 * outer / fibres.iy, "{profile:?}, force {c}: {got:?}");
                }
            }
        }
    }

    /// Textbook peaks of one force at a time, as √3 τ.
    #[test]
    fn each_shear_stress_peaks_where_the_textbook_says() {
        let root = 3f64.sqrt();
        let peak = |profile: BeamProfile, forces: [f64; 6]| {
            let w = Fibres::new(&profile, 0.3).unwrap().worst(forces);
            (w.stress / root, w.y, w.z)
        };
        let (vz, t) = ([0.0, 0.0, 1000.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0e6, 0.0, 0.0]);
        // Rectangle, over 3 V/2 A: the table of Timoshenko and Goodier, §124, for ν = 1/4 by depth over width, at the
        // centre and at the sides' middles, where it is largest. T/(α b a²) at the middle of the long side, α = 0.208 (1:1), 0.246 (2:1) and
        // 0.282 (4:1) (Timoshenko, Goodier, §109).
        for (ratio, centre, side) in [(2.0, 0.983, 1.033), (1.0, 0.940, 1.126), (0.5, 0.856, 1.396), (0.25, 0.805, 1.988)] {
            for (width, height, forces) in [(40.0, 40.0 * ratio, vz), (40.0 * ratio, 40.0, [0.0, 1000.0, 0.0, 0.0, 0.0, 0.0])] {
                let fibres = Fibres::new(&BeamProfile::Rectangle { width, height }, 0.25).unwrap();
                let mean = 1500.0 / (width * height);
                let [ty, tz] = fibres.shear(forces, 0.0, 0.0);
                assert!((libm::hypot(ty, tz) / mean - centre).abs() < 6e-4, "{width} × {height}: {ty}, {tz}");
                let worst = fibres.worst(forces);
                assert!((worst.stress / root / mean - side).abs() < 6e-4, "{width} × {height}: {worst:?}");
                let (along, across) = if forces == vz { (worst.z, worst.y) } else { (worst.y, worst.z) };
                assert!(along == 0.0 && across.abs() == 20.0, "{width} × {height}: {worst:?}");
            }
        }
        for (ratio, alpha) in [(1.0, 0.208), (2.0, 0.246), (4.0, 0.282)] {
            for (width, height) in [(30.0, 30.0 * ratio), (30.0 * ratio, 30.0)] {
                let (got, y, z) = peak(BeamProfile::Rectangle { width, height }, t);
                assert!((got * alpha * ratio * 27_000.0 / 1.0e6 - 1.0).abs() < 3e-3, "{width} × {height}: {got}");
                assert!(ratio == 1.0 || (y.abs(), z.abs()) == if width < height { (15.0, 0.0) } else { (0.0, 15.0) });
            }
        }
        // Circle: (3 + 2ν)/(2 (1 + ν)) V/A = 1.385 V/A at the centre for ν = 0.3 (§122); a thin tube 2 V/A.
        let (got, y, z) = peak(BeamProfile::Circle { radius: 40.0 }, vz);
        assert!(close(got, 3.6 / 2.6 * 1000.0 / (1600.0 * PI)) && libm::hypot(y, z) < 1e-9, "{got} at {y}, {z}");
        let tube = BeamProfile::Pipe { radius: 50.0, thickness: 0.05 };
        let (got, _, z) = peak(tube, vz);
        assert!((got * tube.properties(0.3).area / 2000.0 - 1.0).abs() < 2e-3 && z.abs() < 1e-9, "{got}");
        // T/W_p.
        assert!(close(peak(BeamProfile::Circle { radius: 40.0 }, t).0, 2.0e6 / (PI * 64_000.0)));
        // Box: the outer face at the middle of a side, per unit torque, from a numerical solution of Saint-Venant's
        // problem on a grid of 0.25 to 0.5 mm (the review of #2377). Bredt's mean is 5 to 17 % below it.
        for (width, height, thickness, face) in
            [(80.0, 120.0, 5.0, 1.281e-5), (80.0, 80.0, 4.0, 2.381e-5), (50.0, 50.0, 5.0, 5.923e-5), (200.0, 200.0, 5.0, 2.762e-6)]
        {
            let fibres = Fibres::new(&BeamProfile::Box { width, height, thickness }, 0.3).unwrap();
            for (y, z) in [(0.5 * width, 0.0), (0.0, -0.5 * height)] {
                let [ty, tz] = fibres.shear(t, y, z);
                assert!((libm::hypot(ty, tz) / (1.0e6 * face) - 1.0).abs() < 5e-3, "{width} × {height}: {ty}, {tz}");
            }
            let most = fibres.worst(t).stress / root;
            assert!((most / (1.0e6 * face) - 1.0).abs() < 5e-3, "{width} × {height}: {most}");
            // The mean through the wall is the flow of the closed tube.
            let [inner, outer] = [0.5 * width - thickness, 0.5 * width].map(|y| fibres.shear(t, y, 0.0)[1]);
            let bredt = 1.0e6 / (2.0 * (width - thickness) * (height - thickness) * thickness);
            assert!(outer > inner && (0.5 * (inner + outer) / bredt - 1.0).abs() < 0.02, "{inner}, {outer}, {bredt}");
        }
        // I: V Q/(I t) at the axis with Q by hand; T D/J at the joint, D = 10 + 6²/40, and T t/J away from it.
        let i = BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 };
        let inertia = (100.0 * 8.0e6 - 94.0 * 5_832_000.0) / 12.0;
        let (got, _, z) = peak(i, vz);
        assert!(close(got, 1000.0 * (100.0 * 10.0 * 95.0 + 6.0 * 90.0 * 45.0) / (inertia * 6.0)) && z.abs() < 1e-9, "{got}");
        // J of SCI P385, app. B.2: α = −0.042 + 0.2204 · 0.6 − 0.0725 · 0.36.
        let j = (2.0 * 100.0 * 1000.0 + 180.0 * 216.0) / 3.0 + 2.0 * 0.06414 * 10.9f64.powi(4) - 4.0 * 0.105 * 1.0e4;
        let (got, y, z) = peak(i, t);
        // A rectangle's own constant has a term in (t/b)⁴ more.
        let near = |got: f64, want: f64| (got / want - 1.0).abs() < 1e-4;
        assert!(near(got, 1.0e6 * 10.9 / j) && y == 0.0 && z.abs() == 100.0, "{got} at {y}, {z}");
        let fibres = Fibres::new(&i, 0.3).unwrap();
        assert!([3.0, 30.0, 50.0].iter().all(|y| near(fibres.shear(t, *y, -100.0)[0], 1.0e6 * 10.0 / j)));
        // Its flange carries V (b/2 − y) h_m/(2 I) outwards on the side the shear points to.
        let [ty, tz] = Fibres::new(&i, 0.3).unwrap().shear(vz, 20.0, 95.0);
        assert!(close(ty, 1000.0 * 30.0 * 95.0 / inertia) && tz == 0.0);
    }

    /// Warping held at the end of a twisted I bends its flanges apart: each has T a/h in its own plane, over t_f b²/6.
    #[test]
    fn the_warping_measure_is_the_flanges_bending() {
        let (poisson, torque) = (0.3, 1.0e6);
        let i = Fibres::new(&BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 }, poisson).unwrap();
        // G J of the section, its ends (0.105 t⁴ each, rounded) and joints (r = 0.6, D = 10.9) counted, and
        // E I_f h²/2 of its flanges, over G.
        let j = (2.0e5 + 180.0 * 216.0) / 3.0 + 2.0 * (-0.042 + 0.2204 * 0.6 - 0.0725 * 0.36) * 10.9f64.powi(4) - 0.42 * 1.0e4;
        let flange = 1.0e7 / 12.0;
        let a = (2.0 * (1.0 + poisson) * flange * 190.0 * 190.0 / 2.0 / j).sqrt();
        let want = torque * a / 190.0 / (10.0 * 1.0e4 / 6.0);
        let got = i.warping_measure(-torque);
        assert!((got / want - 1.0).abs() < 1e-4, "{got}, not {want}");
        for profile in PROFILES.into_iter().filter(|p| !matches!(p, BeamProfile::I { .. })) {
            assert!(Fibres::new(&profile, poisson).unwrap().warping_measure(torque) == 0.0);
        }
    }

    /// Without shear and torque the equivalent stress is the normal one; with all six forces no point of the section
    /// has more than the largest found, and the flow is continuous where walls meet.
    #[test]
    fn no_point_of_a_section_has_more_than_the_worst() {
        for profile in PROFILES {
            let fibres = Fibres::new(&profile, 0.3).unwrap();
            let [a, b] = fibres.extremes(FORCES);
            assert!(close(fibres.worst(FORCES).stress, a.stress.abs().max(b.stress.abs())), "{profile:?}");
            let [hy, hz] = half(&profile);
            for forces in [
                [12_000.0, 9_000.0, -14_000.0, 2.0e5, 1.0e5, -2.0e5],
                [0.0, 9_000.0, 14_000.0, 0.0, 0.0, 0.0],
                [500.0, 0.0, 14_000.0, -4.0e5, 3.0e5, 0.0],
            ] {
                let worst = fibres.worst(forces);
                assert!((fibres.von_mises(forces, worst.y, worst.z) / worst.stress - 1.0).abs() < 1e-12, "{profile:?}: {worst:?}");
                for i in 0..=300 {
                    for k in 0..=300 {
                        let (y, z) = ((f64::from(i) / 150.0 - 1.0) * hy, (f64::from(k) / 150.0 - 1.0) * hz);
                        if inside(&profile, y, z) {
                            let v = fibres.von_mises(forces, y, z);
                            assert!(v <= worst.stress * 1.004, "{profile:?}: {v} at {y}, {z}, not {worst:?}");
                        }
                    }
                }
            }
        }
    }
}
