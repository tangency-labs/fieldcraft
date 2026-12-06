//! Far fields of open problems: what the fields on a closed surface round everything that
//! radiates send to infinity (docs/rfc/0001-electromagnetics.md, phase 4).
//!
//! **Equivalence.** Outside a closed surface S the field of the sources inside it is the field
//! of the equivalent currents J = n̂ × H and M = −n̂ × E on S (n̂ outward), radiating in free
//! space. Far away, with N = ∮ J e^{jk r̂·r'} dS' and L = ∮ M e^{jk r̂·r'} dS' (r' from a
//! reference point, the phase centre),
//! r e^{jkr} E_θ = −jk/(4π) (L_φ + η₀ N_θ) and r e^{jkr} E_φ = jk/(4π) (L_θ − η₀ N_φ)
//! (C. A. Balanis, *Advanced Engineering Electromagnetics*, 2nd ed., Wiley 2012, §6.8, eqs.
//! 6-122 and 6-125; time dependence e^{jωt}). The power out through S is
//! ½ Re ∮ (E × H*) · n̂ dS, and the directivity 4πU/P with the radiation intensity
//! U = |r E|²/(2η₀) (C. A. Balanis, *Antenna Theory*, 4th ed., Wiley 2016, §2.6).
//!
//! The surface is given as samples (a point, the area it stands for, its normal and the E and H
//! phasors there), so whatever fills it (a finite element solution on a box between the bodies
//! and a perfectly matched layer, or a closed form) chooses its own quadrature. The sums run over
//! the samples in their order, so the same samples give the same numbers bit for bit.
//! [`box_surface`] lays out a box's quadrature, and [`locate`] then [`evaluate`] fill it from an edge
//! element solution, E = Σ cᵢ Nᵢ and H = j ν curl E / (ωμ₀) (Faraday's law), element by element.
//!
//! Adapted from EMCraft's `radiation` modules (MIT OR Apache-2.0, by this module's author;
//! ATTRIBUTION.md).

use std::f64::consts::PI;

use fieldcraft_fem::frame::{Vec3, dot, sub, unit};
use fieldcraft_fem::locate::{Bounds, INSIDE, bounds};
use fieldcraft_fem::nedelec::{Barycentric, EdgeTet};
use fieldcraft_model::ElementKind;
use num_complex::Complex64;

use crate::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use crate::{Error, Result};

/// A complex vector: the phasor of a field at a point.
pub type Phasor = [Complex64; 3];

/// The impedance of free space η₀ = μ₀c, Ω.
pub const FREE_SPACE_IMPEDANCE: f64 = VACUUM_PERMEABILITY * SPEED_OF_LIGHT;

/// The unit vectors r̂, θ̂, φ̂ of direction (θ, φ): θ from +z, φ from +x toward +y.
pub fn spherical_axes(theta: f64, phi: f64) -> [Vec3; 3] {
    let (st, ct) = libm::sincos(theta);
    let (sp, cp) = libm::sincos(phi);
    [[st * cp, st * sp, ct], [ct * cp, ct * sp, -st], [-sp, cp, 0.0]]
}

/// One sample of the fields on a Huygens surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Where, m.
    pub point: Vec3,
    /// The area it stands for, m².
    pub weight: f64,
    /// The outward normal, of any length whose square f64 holds (neither zero nor beyond
    /// about 1e154); it is made a unit vector.
    pub normal: Vec3,
    /// The electric field, V/m.
    pub e: Phasor,
    /// The magnetic field, A/m.
    pub h: Phasor,
}

/// The fields on a closed surface round everything that radiates, at one frequency, held as
/// what the far field needs from each sample: its offset r' from the phase centre, its area
/// and n̂ × H, n̂ × E (the currents J and −M per unit area).
#[derive(Debug, Clone, PartialEq)]
pub struct Huygens {
    wavenumber: f64,
    currents: Vec<Current>,
    power: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Current {
    offset: Vec3,
    weight: f64,
    j: Phasor,
    m: Phasor,
}

/// The far field in one direction: r e^{jkr} E_θ and r e^{jkr} E_φ, V.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FarField {
    pub theta: f64,
    pub phi: f64,
    pub e_theta: Complex64,
    pub e_phi: Complex64,
}

impl Huygens {
    /// The surface's samples at `frequency` (Hz), the far field's phase referred to `centre`.
    /// Refuses a frequency that is not positive and finite, a sample with a number that is not
    /// finite, a negative weight or a normal with no direction.
    pub fn new(frequency: f64, centre: Vec3, samples: &[Sample]) -> Result<Huygens> {
        let wavenumber = 2.0 * PI * frequency / SPEED_OF_LIGHT;
        if !(frequency > 0.0 && wavenumber.is_finite()) {
            return Err(Error::Invalid(format!("a Huygens surface needs a positive, finite frequency (got {frequency} Hz)")));
        }
        if !centre.iter().all(|c| c.is_finite()) {
            return Err(Error::Invalid(format!("the far field's phase centre {centre:?} is not finite")));
        }
        let currents = samples
            .iter()
            .enumerate()
            .map(|(i, s)| {
                let fields = s.e.iter().chain(&s.h).all(|c| c.is_finite());
                if !(fields && s.point.iter().all(|c| c.is_finite()) && s.weight.is_finite() && s.weight >= 0.0) {
                    return Err(Error::Invalid(format!("Huygens sample {i} has a number that is not finite or a negative area")));
                }
                let normal = unit(s.normal).ok_or_else(|| Error::Invalid(format!("Huygens sample {i} has no normal direction ({:?})", s.normal)))?;
                Ok(Current { offset: sub(s.point, centre), weight: s.weight, j: cross(normal, s.h), m: cross(normal, s.e) })
            })
            .collect::<Result<Vec<_>>>()?;
        // ½ (E × H*) · n̂ = ½ (n̂ × E) · H*, each factor scaled by √(w/2) first so that neither a
        // small area nor the half keeps a power from the fields' bare product, which overflows.
        let power = currents
            .iter()
            .zip(samples)
            .map(|(c, s)| {
                // √w/√2, not √(w/2): halving a subnormal weight first could round it to zero.
                let w = c.weight.sqrt() * std::f64::consts::FRAC_1_SQRT_2;
                c.m.iter().zip(&s.h).map(|(m, h)| (m * w * (h * w).conj()).re).sum::<f64>()
            })
            .sum();
        Ok(Huygens { wavenumber, currents, power })
    }

    /// The far field in direction (θ, φ), radians. Refuses angles that are not finite, and
    /// fields so large that the sums overflow.
    pub fn far_field(&self, theta: f64, phi: f64) -> Result<FarField> {
        if !(theta.is_finite() && phi.is_finite()) {
            return Err(Error::Invalid(format!("the far field's direction ({theta}, {phi}) is not finite")));
        }
        let [r, th, ph] = spherical_axes(theta, phi);
        let k = self.wavenumber;
        let zero = Complex64::new(0.0, 0.0);
        let (mut n, mut l) = ([zero; 3], [zero; 3]);
        for s in &self.currents {
            let phase = polar(s.weight, k * dot(r, s.offset));
            for (((n, l), j), m) in n.iter_mut().zip(&mut l).zip(&s.j).zip(&s.m) {
                *n += j * phase;
                *l -= m * phase;
            }
        }
        let c = Complex64::new(0.0, k / (4.0 * PI));
        let e_theta = -c * (along(ph, &l) + FREE_SPACE_IMPEDANCE * along(th, &n));
        let e_phi = c * (along(th, &l) - FREE_SPACE_IMPEDANCE * along(ph, &n));
        if !(e_theta.is_finite() && e_phi.is_finite()) {
            return Err(Error::Invalid("the far field overflows: the surface's fields are too large".into()));
        }
        Ok(FarField { theta, phi, e_theta, e_phi })
    }

    /// The power out through the surface, W (not finite when the fields' products overflow).
    pub fn power(&self) -> f64 {
        self.power
    }

    /// The directivity in direction (θ, φ). Refuses a surface through which no power, or a
    /// power that is not finite, flows out.
    pub fn directivity(&self, theta: f64, phi: f64) -> Result<f64> {
        self.directivity_of(&self.far_field(theta, phi)?)
    }

    /// The directivity of a far field this surface gave ([`Huygens::far_field`]), without
    /// summing the currents again.
    pub fn directivity_of(&self, f: &FarField) -> Result<f64> {
        let power = self.power;
        if !(power > 0.0 && power.is_finite()) {
            return Err(Error::Invalid(format!("no directivity: the power out through the Huygens surface is {power} W")));
        }
        // F's parts scaled by √(2η) √P before their norm and its square, so that a representable
        // directivity does not overflow on the way, nor 2ηP for a power near the largest numbers.
        let scale = (2.0 * FREE_SPACE_IMPEDANCE).sqrt() * power.sqrt();
        let ratio = libm::hypot((f.e_theta / scale).norm(), (f.e_phi / scale).norm());
        let d = 4.0 * PI * ratio * ratio;
        if !d.is_finite() {
            return Err(Error::Invalid(format!("the directivity {d} is not finite")));
        }
        Ok(d)
    }
}

/// ρ e^{jα}, its sine and cosine from libm (the same bits on every platform; AGENTS.md
/// "Determinism").
fn polar(rho: f64, alpha: f64) -> Complex64 {
    let (s, c) = libm::sincos(alpha);
    Complex64::new(rho * c, rho * s)
}

/// a · v for a real a and a phasor v.
pub(crate) fn along(a: Vec3, v: &Phasor) -> Complex64 {
    v.iter().zip(a).map(|(v, a)| v * a).sum()
}

/// diag(d) v, component by component.
pub(crate) fn diagonal(d: [Complex64; 3], v: Phasor) -> Phasor {
    let ([d0, d1, d2], [v0, v1, v2]) = (d, v);
    [d0 * v0, d1 * v1, d2 * v2]
}

/// n̂ × v for a real n̂ and a phasor v.
pub(crate) fn cross(n: Vec3, v: Phasor) -> Phasor {
    [v[2] * n[1] - v[1] * n[2], v[0] * n[2] - v[2] * n[0], v[1] * n[0] - v[0] * n[1]]
}

/// E and H at barycentric coordinates `l` of the edge element `tet` whose functions carry
/// `coefficients` (its local unknowns, [`fieldcraft_fem::nedelec::Order::role`]) at `frequency`
/// (Hz), in a material of `nu` (1/μᵣ, diagonal in the global axes): E = Σ cᵢ Nᵢ and, by
/// Faraday's law, H = j ν curl E / (ωμ₀). Refuses a coefficient count that is not the element's,
/// a frequency that is not positive and finite, and fields that are not finite.
pub fn edge_fields(tet: &EdgeTet, coefficients: &[Complex64], l: Barycentric, frequency: f64, nu: [Complex64; 3]) -> Result<(Phasor, Phasor)> {
    let omega = crate::excitation::angular(frequency)?;
    if coefficients.len() != tet.order().functions() {
        return Err(Error::Internal(format!("{} coefficients for an element of {} functions", coefficients.len(), tet.order().functions())));
    }
    let sum = |values: Vec<Vec3>| {
        values
            .iter()
            .zip(coefficients)
            .fold([Complex64::new(0.0, 0.0); 3], |[a0, a1, a2], (&[v0, v1, v2], c)| [a0 + c * v0, a1 + c * v1, a2 + c * v2])
    };
    let e = sum(tet.values(l));
    let j = Complex64::new(0.0, 1.0 / (omega * VACUUM_PERMEABILITY));
    let h = diagonal(nu, sum(tet.curl_values(l))).map(|h| j * h);
    if e.iter().chain(&h).all(|c| c.is_finite()) { Ok((e, h)) } else { Err(Error::Invalid("the fields overflow: the solution is too large".into())) }
}

/// A point of a closed surface: where (m), the area it stands for (m²) and its outward normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfacePoint {
    pub point: Vec3,
    pub weight: f64,
    pub normal: Vec3,
}

/// The most points [`box_surface`] lays out.
pub const MAX_SURFACE_POINTS: usize = 1 << 22;

/// How many points [`box_surface`] lays out on `panels` of `points` × `points` each, without
/// laying them out. Refuses no panels or points, and more than [`MAX_SURFACE_POINTS`].
pub fn surface_points([px, py, pz]: [usize; 3], points: usize) -> Result<usize> {
    let (x, y, z, n) = (px as u128, py as u128, pz as u128, points as u128);
    let total = x
        .saturating_mul(y)
        .saturating_add(y.saturating_mul(z))
        .saturating_add(z.saturating_mul(x))
        .saturating_mul(n.saturating_mul(n).saturating_mul(2));
    match usize::try_from(total) {
        Ok(total) if px > 0 && py > 0 && pz > 0 && points > 0 && total <= MAX_SURFACE_POINTS => Ok(total),
        _ => Err(Error::Limit(format!(
            "a Huygens box of {:?} panels of {points}² points: at least one of each, at most {MAX_SURFACE_POINTS} points",
            [px, py, pz]
        ))),
    }
}

/// The surface of the box from `min` to `max` (m), each side cut into `panels` along x, y and z
/// and each panel integrated by the `points` × `points` Gauss–Legendre rule, so a face's rule is
/// exact for polynomials of degree 2·points − 1 on each panel; the faces −x, +x, −y, +y, −z, +z
/// in that order. The finite element field is a piecewise polynomial, smooth only within an
/// element, so panels about an element wide are what makes the rule converge. Refuses a box that
/// is not finite or has no volume, no panels or points, and more than [`MAX_SURFACE_POINTS`].
pub fn box_surface(min: Vec3, max: Vec3, panels: [usize; 3], points: usize) -> Result<Vec<SurfacePoint>> {
    let ([x0, y0, z0], [x1, y1, z1]) = (min, max);
    // Side by side, not their product, which underflows for a tiny box.
    if !(min.iter().chain(&max).all(|c| c.is_finite()) && x0 < x1 && y0 < y1 && z0 < z1) {
        return Err(Error::Invalid(format!("a Huygens box from {min:?} to {max:?} has no volume or is not finite")));
    }
    surface_points(panels, points)?;
    let g = fieldcraft_fem::quadrature::legendre(points).map_err(|e| Error::Invalid(e.to_string()))?;
    // A side's points from `lo` to `hi`: its `count` panels in order, each its Gauss points,
    // with weights.
    let line = |lo: f64, hi: f64, count: usize| -> Vec<(f64, f64)> {
        let h = (hi - lo) / count as f64;
        (0..count).flat_map(|p| g.iter().map(move |&(t, w)| (lo + h * (p as f64 + 0.5 * (t + 1.0)), 0.5 * h * w))).collect()
    };
    let [px, py, pz] = panels;
    let (lx, ly, lz) = (line(x0, x1, px), line(y0, y1, py), line(z0, z1, pz));
    // Each face: its two lines and where a pair of their coordinates and its level put a point.
    type Place = fn(f64, f64, f64) -> Vec3;
    let faces: [(f64, Vec3, &[(f64, f64)], &[(f64, f64)], Place); 6] = [
        (x0, [-1.0, 0.0, 0.0], &ly, &lz, |l, a, b| [l, a, b]),
        (x1, [1.0, 0.0, 0.0], &ly, &lz, |l, a, b| [l, a, b]),
        (y0, [0.0, -1.0, 0.0], &lz, &lx, |l, a, b| [b, l, a]),
        (y1, [0.0, 1.0, 0.0], &lz, &lx, |l, a, b| [b, l, a]),
        (z0, [0.0, 0.0, -1.0], &lx, &ly, |l, a, b| [a, b, l]),
        (z1, [0.0, 0.0, 1.0], &lx, &ly, |l, a, b| [a, b, l]),
    ];
    let surface: Vec<SurfacePoint> = faces
        .iter()
        .flat_map(|&(level, normal, u, v, place)| {
            u.iter().flat_map(move |&(a, wa)| v.iter().map(move |&(b, wb)| SurfacePoint { point: place(level, a, b), weight: wa * wb, normal }))
        })
        .collect();
    // A box finite at its corners can still have faces too large for their area.
    if let Some(p) = surface.iter().find(|p| !(p.weight.is_finite() && p.point.iter().all(|c| c.is_finite()))) {
        return Err(Error::Invalid(format!(
            "a Huygens box from {min:?} to {max:?}: a point at {:?} weighs {}, not a finite area",
            p.point, p.weight
        )));
    }
    Ok(surface)
}

/// An edge element of a finite element solution: the element, the solution's entries its
/// functions take, in their local order (`DofLayout::element_dofs`), and its material's ν.
#[derive(Debug, Clone)]
pub struct FieldElement {
    pub tet: EdgeTet,
    pub dofs: Vec<usize>,
    pub nu: [Complex64; 3],
}

/// How many element tests [`locate`] makes between checks for a cancel.
const CANCEL_EVERY: usize = 4096;

/// Most cells of the spatial grid built by [`locate`].
const MAX_GRID_CELLS: usize = 1 << 20;

/// Most entries (element × cell overlaps) of the spatial grid built by [`locate`].
const MAX_GRID_ITEMS: usize = 1 << 25;

/// The smallest grid cell, as a fraction of the boxes' span (point-like boxes).
const MIN_CELL: f64 = 1e-6; // unit-factors: relative to the boxes' span

/// Minimum elements and surface points before [`locate`] builds a spatial grid (tiny queries
/// such as a single dipole scan directly without grid overhead).
const GRID_MIN_ELEMENTS: usize = 32;
const GRID_MIN_POINTS: usize = 16;

/// Fixed chunk size for deterministic parallel loops in [`locate`] and [`evaluate`].
const PARALLEL_GRAIN: usize = 256;

/// Maximum local unknowns of an [`EdgeTet`] (`Order::Two` has 20); used for stack gathers in
/// [`evaluate`].
const MAX_LOCAL_DOFS: usize = 20;

/// Element bounding box expanded by the exact `INSIDE * span` band of [`Bounds::contains_near`].
fn expanded_bounds(b: Bounds) -> [Vec3; 2] {
    let span = (0..3).map(|k| b.max[k] - b.min[k]).fold(0.0, f64::max);
    let tolerance = if span.is_finite() { INSIDE * span } else { 0.0 };
    [[0, 1, 2].map(|k| b.min[k] - tolerance), [0, 1, 2].map(|k| b.max[k] + tolerance)]
}

/// Whether a finite `point` lies within an expanded box from [`expanded_bounds`], matching
/// [`Bounds::contains_near`] bit for bit.
fn in_box(b: [Vec3; 2], point: Vec3) -> bool {
    (0..3).all(|k| point[k] >= b[0][k] && point[k] <= b[1][k])
}

/// Uniform spatial grid of expanded element boxes in strictly ascending element order.
struct SpatialGrid {
    lowest: Vec3,
    highest: Vec3,
    inv_cell: f64,
    dims: [usize; 3],
    start: Vec<usize>,
    items: Vec<u32>,
}

impl SpatialGrid {
    fn new(boxes: &[[Vec3; 2]]) -> Option<SpatialGrid> {
        if boxes.is_empty() || u32::try_from(boxes.len()).is_err() {
            return None;
        }
        let mut lowest = [f64::INFINITY; 3];
        let mut highest = [f64::NEG_INFINITY; 3];
        let mut extent = 0.0;
        for b in boxes {
            if b.iter().flatten().any(|c| !c.is_finite()) || (0..3).any(|k| b[0][k] > b[1][k]) {
                return None;
            }
            for k in 0..3 {
                lowest[k] = lowest[k].min(b[0][k]);
                highest[k] = highest[k].max(b[1][k]);
            }
            extent += (0..3).map(|k| b[1][k] - b[0][k]).fold(0.0, f64::max);
        }
        let span = (0..3).map(|k| highest[k] - lowest[k]).fold(0.0, f64::max);
        if !(span.is_finite() && extent.is_finite()) {
            return None;
        }
        let max_cells = MAX_GRID_CELLS.min(8usize.saturating_mul(boxes.len().max(1)));
        let mut cell = (extent / boxes.len() as f64).max(MIN_CELL * span).max(f64::MIN_POSITIVE);
        for _ in 0..200 {
            if !(cell > 0.0 && cell.is_finite()) {
                return None;
            }
            let inv_cell = 1.0 / cell;
            if !(inv_cell > 0.0 && inv_cell.is_finite()) {
                return None;
            }
            let dims_f = [0, 1, 2].map(|k| ((highest[k] - lowest[k]) * inv_cell).floor() + 1.0);
            let cells = dims_f[0] * dims_f[1] * dims_f[2];
            if !(cells <= max_cells as f64) {
                cell *= libm::cbrt(cells / max_cells as f64).max(1.01) * 1.01;
                continue;
            }
            let dims = dims_f.map(|d| (d as usize).max(1));
            let total_cells = dims[0].checked_mul(dims[1]).and_then(|n| n.checked_mul(dims[2]))?;
            let mut grid = SpatialGrid { lowest, highest, inv_cell, dims, start: vec![0; total_cells + 1], items: Vec::new() };
            let mut total = 0usize;
            for b in boxes {
                let (lo, hi) = (grid.coordinates(b[0]), grid.coordinates(b[1]));
                let overlap = (hi[0] - lo[0] + 1).saturating_mul(hi[1] - lo[1] + 1).saturating_mul(hi[2] - lo[2] + 1);
                total = total.saturating_add(overlap);
                if total > MAX_GRID_ITEMS {
                    break;
                }
            }
            if total > MAX_GRID_ITEMS {
                cell *= 2.0;
                continue;
            }
            for b in boxes {
                let (lo, hi) = (grid.coordinates(b[0]), grid.coordinates(b[1]));
                for k in lo[2]..=hi[2] {
                    for j in lo[1]..=hi[1] {
                        let base = grid.dims[0] * (j + grid.dims[1] * k);
                        for i in lo[0]..=hi[0] {
                            if let Some(slot) = grid.start.get_mut(base + i + 1) {
                                *slot += 1;
                            }
                        }
                    }
                }
            }
            for c in 0..total_cells {
                let prev = grid.start.get(c).copied().unwrap_or(0);
                if let Some(next) = grid.start.get_mut(c + 1) {
                    *next += prev;
                }
            }
            let mut next = grid.start.clone();
            let mut items = vec![0u32; total];
            for (elem, b) in boxes.iter().enumerate() {
                let item = u32::try_from(elem).ok()?;
                let (lo, hi) = (grid.coordinates(b[0]), grid.coordinates(b[1]));
                for k in lo[2]..=hi[2] {
                    for j in lo[1]..=hi[1] {
                        let base = grid.dims[0] * (j + grid.dims[1] * k);
                        for i in lo[0]..=hi[0] {
                            let c = base + i;
                            if let Some(slot) = next.get_mut(c) {
                                if let Some(dst) = items.get_mut(*slot) {
                                    *dst = item;
                                }
                                *slot += 1;
                            }
                        }
                    }
                }
            }
            grid.items = items;
            return Some(grid);
        }
        None
    }

    /// Cell coordinates clamped to `0..dims`, monotonic in `x`.
    fn coordinates(&self, x: Vec3) -> [usize; 3] {
        [0, 1, 2].map(|k| {
            let c = ((x[k] - self.lowest[k]) * self.inv_cell).floor();
            if c > 0.0 { (c as usize).min(self.dims[k].saturating_sub(1)) } else { 0 }
        })
    }

    /// Candidate element indices in strictly ascending order (empty outside the grid).
    fn candidates(&self, p: Vec3) -> &[u32] {
        if self.items.is_empty() || (0..3).any(|k| !p[k].is_finite() || p[k] < self.lowest[k] || p[k] > self.highest[k]) {
            return &[];
        }
        let c = self.coordinates(p);
        let idx = c[0] + self.dims[0] * (c[1] + self.dims[1] * c[2]);
        match (self.start.get(idx), self.start.get(idx + 1)) {
            (Some(&a), Some(&b)) => self.items.get(a..b).unwrap_or_default(),
            _ => &[],
        }
    }
}

enum LocatePoint {
    Found { at: usize, bary: Barycentric, tests: usize },
    Missing { tests: usize },
    Limit,
    Cancelled,
}

fn locate_sequential(elements: &[&EdgeTet], boxes: &[[Vec3; 2]], surface: &[SurfacePoint], work: usize) -> Result<Vec<(usize, Barycentric)>> {
    let mut left = work;
    let mut last = 0;
    let mut tries = |point: Vec3, finite: bool, at: usize| -> Result<Option<Barycentric>> {
        left = left.checked_sub(1).ok_or_else(|| Error::Limit(format!("sampling the surface took more than {work} element tests")))?;
        // One point may scan the whole mesh: a cancel is heard within it, not only between points.
        if left.is_multiple_of(CANCEL_EVERY) {
            fieldcraft_model::progress::check()?;
        }
        let (Some(tet), Some(b)) = (elements.get(at), boxes.get(at)) else { return Ok(None) };
        Ok(if finite && in_box(*b, point) { tet.holds(point) } else { None })
    };
    surface
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let finite = s.point.iter().all(|c| c.is_finite());
            let mut found = tries(s.point, finite, last)?.map(|l| (last, l));
            // The element tried first is not charged again.
            for at in (0..elements.len()).filter(|at| *at != last) {
                if found.is_some() {
                    break;
                }
                found = tries(s.point, finite, at)?.map(|l| (at, l));
            }
            let (at, l) = found.ok_or_else(|| Error::Invalid(format!("surface point {i} at {:?} is in no element", s.point)))?;
            last = at;
            Ok((at, l))
        })
        .collect()
}

fn locate_grid(
    elements: &[&EdgeTet],
    boxes: &[[Vec3; 2]],
    grid: &SpatialGrid,
    surface: &[SurfacePoint],
    work: usize,
) -> Result<Vec<(usize, Barycentric)>> {
    if work == 0 {
        return Err(Error::Limit(format!("sampling the surface took more than {work} element tests")));
    }
    fieldcraft_model::progress::check()?;
    // Every point consumes at least one test, so at most `work` points can succeed.
    let count = surface.len().min(work);
    let progress = fieldcraft_model::progress::current();
    let cancelled = || progress.as_ref().is_some_and(|p| p.is_cancelled());
    let results = fieldcraft_parallel::map_grained(count, PARALLEL_GRAIN, |i| {
        if i.is_multiple_of(PARALLEL_GRAIN) && cancelled() {
            return LocatePoint::Cancelled;
        }
        let Some(s) = surface.get(i) else {
            return LocatePoint::Missing { tests: 1 };
        };
        let point = s.point;
        if !point.iter().all(|c| c.is_finite()) {
            return LocatePoint::Missing { tests: 1 };
        }
        let candidates = grid.candidates(point);
        if candidates.is_empty() {
            return LocatePoint::Missing { tests: 1 };
        }
        let mut tests = 0usize;
        for &cand in candidates {
            if tests == work {
                return LocatePoint::Limit;
            }
            tests += 1;
            if tests.is_multiple_of(CANCEL_EVERY) && cancelled() {
                return LocatePoint::Cancelled;
            }
            let at = cand as usize;
            if let (Some(tet), Some(b)) = (elements.get(at), boxes.get(at))
                && in_box(*b, point)
                && let Some(bary) = tet.holds(point)
            {
                return LocatePoint::Found { at, bary, tests };
            }
        }
        LocatePoint::Missing { tests }
    });

    let mut out = Vec::with_capacity(surface.len());
    let mut left = work;
    let mut last = 0usize;
    for (i, (s, res)) in surface.iter().zip(results).enumerate() {
        match res {
            LocatePoint::Cancelled => return Err(Error::Model(fieldcraft_model::Error::Cancelled)),
            LocatePoint::Limit => return Err(Error::Limit(format!("sampling the surface took more than {work} element tests"))),
            LocatePoint::Missing { tests } => {
                left.checked_sub(tests).ok_or_else(|| Error::Limit(format!("sampling the surface took more than {work} element tests")))?;
                return Err(Error::Invalid(format!("surface point {i} at {:?} is in no element", s.point)));
            }
            LocatePoint::Found { at, bary, tests } => {
                left = left.checked_sub(tests).ok_or_else(|| Error::Limit(format!("sampling the surface took more than {work} element tests")))?;
                // Preserve exact sequential `last`-element tie-breaking on shared faces:
                // the ascending grid search already proved no element `< at` holds `s.point`,
                // so `last` can only win over `at` when `last > at`.
                let chosen = if last > at
                    && let (Some(tet), Some(b)) = (elements.get(last), boxes.get(last))
                    && in_box(*b, s.point)
                    && let Some(last_bary) = tet.holds(s.point)
                {
                    (last, last_bary)
                } else {
                    (at, bary)
                };
                last = chosen.0;
                out.push(chosen);
            }
        }
    }
    if count < surface.len() {
        return Err(Error::Limit(format!("sampling the surface took more than {work} element tests")));
    }
    Ok(out)
}

/// The element of `elements` (its place) and the barycentric coordinates of each point of
/// `surface`: the element that held the point before it when it holds this one too
/// ([`EdgeTet::holds`]), else the first in order that does, so a surface laid out panel by panel
/// stays in one element for many points. It depends only on the mesh, so a sweep locates once.
/// Larger meshes and surfaces index the elements in a uniform spatial grid and search fixed
/// chunks in parallel with identical element selection across thread counts. Each element tried
/// costs one unit of `work` (its bounding box, `fieldcraft_fem::locate::Bounds`). Refuses a
/// point no element holds as invalid input, work beyond `work` as a limit, a cancel (checked
/// every few thousand tests) as cancelled, and an element with no bounding box as an internal
/// error (an edge element is checked when it is built). E's tangential part is continuous across
/// the elements' faces, H's is not, so a point on a face takes the first element's side.
pub fn locate(elements: &[&EdgeTet], surface: &[SurfacePoint], work: usize) -> Result<Vec<(usize, Barycentric)>> {
    let boxes = if elements.len() < PARALLEL_GRAIN {
        elements
            .iter()
            .enumerate()
            .map(|(i, tet)| {
                bounds(ElementKind::Tet4, &tet.corners())
                    .map(expanded_bounds)
                    .map_err(|e| Error::Internal(format!("element {i} has no bounding box: {e}")))
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        fieldcraft_parallel::map_grained(elements.len(), PARALLEL_GRAIN, |i| {
            let tet = elements.get(i).ok_or_else(|| Error::Internal(format!("element {i} out of range")))?;
            bounds(ElementKind::Tet4, &tet.corners())
                .map(expanded_bounds)
                .map_err(|e| Error::Internal(format!("element {i} has no bounding box: {e}")))
        })
        .into_iter()
        .collect::<Result<Vec<_>>>()?
    };
    if surface.is_empty() {
        return Ok(Vec::new());
    }
    if elements.len() >= GRID_MIN_ELEMENTS
        && surface.len() >= GRID_MIN_POINTS
        && work >= GRID_MIN_POINTS
        && let Some(grid) = SpatialGrid::new(&boxes)
    {
        return locate_grid(elements, &boxes, &grid, surface, work);
    }
    locate_sequential(elements, &boxes, surface, work)
}

/// The fields of `solution` at the points of `surface` that [`locate`] placed in `elements`.
/// Refuses an entry the solution lacks and a place out of range.
pub fn evaluate(
    elements: &[FieldElement],
    located: &[(usize, Barycentric)],
    solution: &[Complex64],
    frequency: f64,
    surface: &[SurfacePoint],
) -> Result<Vec<Sample>> {
    if located.len() != surface.len() {
        return Err(Error::Internal(format!("{} points located for a surface of {}", located.len(), surface.len())));
    }
    if surface.is_empty() {
        return Ok(Vec::new());
    }
    let eval_one = |i: usize| -> Result<Sample> {
        let (Some(s), Some(&(at, l))) = (surface.get(i), located.get(i)) else {
            return Err(Error::Internal(format!("surface point {i} out of range")));
        };
        let el = elements.get(at).ok_or_else(|| Error::Internal(format!("no element {at}")))?;
        let (e, h) = if el.dofs.len() <= MAX_LOCAL_DOFS {
            let mut buf = [Complex64::new(0.0, 0.0); MAX_LOCAL_DOFS];
            for (dst, d) in buf.iter_mut().zip(&el.dofs) {
                *dst = solution.get(*d).copied().ok_or_else(|| Error::Internal(format!("the solution has no unknown {d}")))?;
            }
            let slice = buf.get(..el.dofs.len()).unwrap_or(&[]);
            edge_fields(&el.tet, slice, l, frequency, el.nu)?
        } else {
            let x = el
                .dofs
                .iter()
                .map(|d| solution.get(*d).copied().ok_or_else(|| Error::Internal(format!("the solution has no unknown {d}"))))
                .collect::<Result<Vec<_>>>()?;
            edge_fields(&el.tet, &x, l, frequency, el.nu)?
        };
        Ok(Sample { point: s.point, weight: s.weight, normal: s.normal, e, h })
    };
    if surface.len() < PARALLEL_GRAIN {
        (0..surface.len()).map(eval_one).collect()
    } else {
        fieldcraft_parallel::map_grained(surface.len(), PARALLEL_GRAIN, eval_one).into_iter().collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_fem::nedelec::Order;

    /// [`locate`], then [`evaluate`], as the driven step samples its box.
    fn sample_fields(
        elements: &[FieldElement],
        solution: &[Complex64],
        frequency: f64,
        surface: &[SurfacePoint],
        work: usize,
    ) -> Result<Vec<Sample>> {
        let tets: Vec<&EdgeTet> = elements.iter().map(|el| &el.tet).collect();
        let located = locate(&tets, surface, work)?;
        evaluate(elements, &located, solution, frequency, surface)
    }

    fn c(re: f64, im: f64) -> Complex64 {
        Complex64::new(re, im)
    }

    fn gauss(n: usize) -> Vec<(f64, f64)> {
        fieldcraft_fem::quadrature::legendre(n).unwrap()
    }

    /// The exact field of a Hertzian dipole of moment `il` (A·m) along ẑ at `at` (C. A.
    /// Balanis, *Antenna Theory*, 4th ed., eqs. 4-8a to 4-10c) sampled on a sphere of `radius`
    /// round it: Gauss–Legendre in cos θ, equal steps in φ.
    fn dipole_on_a_sphere(il: f64, hz: f64, at: Vec3, radius: f64, centre: Vec3) -> Huygens {
        let k = 2.0 * PI * hz / SPEED_OF_LIGHT;
        let eta = FREE_SPACE_IMPEDANCE;
        let kr = c(0.0, k * radius);
        let wave = Complex64::from_polar(1.0, -k * radius);
        let turns = 48;
        let samples = gauss(24)
            .into_iter()
            .flat_map(|(mu, w)| (0..turns).map(move |i| (mu, w, 2.0 * PI * i as f64 / turns as f64)))
            .map(|(mu, w, phi)| {
                let theta = mu.acos();
                let [r, th, ph] = spherical_axes(theta, phi);
                let (st, ct) = theta.sin_cos();
                let er = eta * il * ct / (2.0 * PI * radius * radius) * (1.0 + 1.0 / kr) * wave;
                let et = c(0.0, eta * k * il * st / (4.0 * PI * radius)) * (1.0 + 1.0 / kr - 1.0 / (k * radius).powi(2)) * wave;
                let hp = c(0.0, k * il * st / (4.0 * PI * radius)) * (1.0 + 1.0 / kr) * wave;
                Sample {
                    point: [at[0] + radius * r[0], at[1] + radius * r[1], at[2] + radius * r[2]],
                    weight: w * 2.0 * PI / turns as f64 * radius * radius,
                    normal: r,
                    e: [0, 1, 2].map(|i| er * r[i] + et * th[i]),
                    h: ph.map(|x| hp * x),
                }
            })
            .collect::<Vec<_>>();
        Huygens::new(hz, centre, &samples).unwrap()
    }

    /// The relative bound of these sums: N terms summed err by at most about N·ε times the
    /// terms' absolute sum (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*,
    /// 2nd ed., SIAM 2002, §4.2), each term carries a few roundings of its own, and a sphere a
    /// sixth of a wavelength in radius (kr = π/3) makes the terms exceed the result by at most
    /// 1 + 1/kr + 1/(kr)² < 3; 32 N ε covers both. The quadrature itself errs far less: the
    /// integrands are polynomials of degree 2 in cos θ (the power) or entire with kr ≈ 1 (the
    /// far field), on 24 Gauss points and 48 steps of φ.
    fn bound(h: &Huygens) -> f64 {
        32.0 * h.currents.len() as f64 * f64::EPSILON
    }

    #[test]
    fn a_surface_round_a_dipole_radiates_the_dipoles_field() {
        // Its far field jη₀k Il sin θ/(4π) along θ̂ and none along φ̂, its power
        // η₀(k Il)²/(12π) and its directivity 3/2 sin²θ (Balanis, Antenna Theory, §4.2).
        let (il, hz) = (2e-3, 3e9);
        let k = 2.0 * PI * hz / SPEED_OF_LIGHT;
        let at = [0.01, -0.02, 0.03];
        let s = dipole_on_a_sphere(il, hz, at, SPEED_OF_LIGHT / hz / 6.0, at);
        let tol = bound(&s);
        let power = FREE_SPACE_IMPEDANCE * (k * il).powi(2) / (12.0 * PI);
        assert!((s.power() / power - 1.0).abs() < tol, "{} {power}", s.power());
        let peak = FREE_SPACE_IMPEDANCE * k * il / (4.0 * PI);
        for (theta, phi) in [(PI / 2.0, 0.0), (1.0, 2.0), (2.5, -1.0), (0.0, 0.3)] {
            let f = s.far_field(theta, phi).unwrap();
            let want = c(0.0, peak * theta.sin());
            assert!((f.e_theta - want).norm() < tol * peak && f.e_phi.norm() < tol * peak, "{f:?} {want}");
            assert!((s.directivity(theta, phi).unwrap() - 1.5 * theta.sin().powi(2)).abs() < 4.0 * tol);
        }
        // Referred to another point the far field turns by e^{jk r̂·(at − centre)}; the power
        // does not change.
        let moved = dipole_on_a_sphere(il, hz, at, SPEED_OF_LIGHT / hz / 6.0, [0.0; 3]);
        let [r, _, _] = spherical_axes(1.0, 2.0);
        let turn = Complex64::from_polar(1.0, k * dot(r, at));
        let (a, b) = (moved.far_field(1.0, 2.0).unwrap(), s.far_field(1.0, 2.0).unwrap());
        assert!((a.e_theta - b.e_theta * turn).norm() < 2.0 * tol * peak);
        assert!((moved.power() / power - 1.0).abs() < tol);
    }

    #[test]
    fn hostile_surfaces_are_refused() {
        let good = Sample { point: [0.0; 3], weight: 1.0, normal: [0.0, 0.0, 2.0], e: [c(1.0, 0.0); 3], h: [c(0.0, 1.0); 3] };
        // The normal is made a unit vector.
        let h = Huygens::new(1e9, [0.0; 3], &[good]).unwrap();
        let unit = Huygens::new(1e9, [0.0; 3], &[Sample { normal: [0.0, 0.0, 1.0], ..good }]).unwrap();
        assert_eq!(h, unit);
        for hz in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::MAX] {
            assert!(Huygens::new(hz, [0.0; 3], &[good]).is_err(), "{hz}");
        }
        assert!(Huygens::new(1e9, [f64::NAN, 0.0, 0.0], &[good]).is_err());
        let bad = [
            Sample { normal: [0.0; 3], ..good },
            Sample { normal: [f64::MIN_POSITIVE * 1e-10, 0.0, 0.0], ..good },
            Sample { weight: -1.0, ..good },
            Sample { weight: f64::NAN, ..good },
            Sample { point: [f64::INFINITY, 0.0, 0.0], ..good },
            Sample { e: [c(f64::NAN, 0.0); 3], ..good },
            Sample { h: [c(0.0, f64::INFINITY); 3], ..good },
        ];
        for s in bad {
            assert!(Huygens::new(1e9, [0.0; 3], &[good, s]).is_err(), "{s:?}");
        }
        assert!(h.far_field(f64::NAN, 0.0).is_err() && h.far_field(0.0, f64::INFINITY).is_err());
        // Fields whose sums overflow, and a surface with no power out.
        let huge = Sample { e: [c(f64::MAX, 0.0); 3], h: [c(f64::MAX, 0.0); 3], ..good };
        let h = Huygens::new(1e9, [0.0; 3], &[huge, huge]).unwrap();
        assert!(h.far_field(0.3, 0.2).is_err() && h.directivity(0.3, 0.2).is_err());
        // A small area under fields whose bare product overflows: the power of its flux.
        let small = Sample {
            weight: 1e-20,
            normal: [0.0, 0.0, 1.0],
            e: [c(1e160, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
            h: [c(0.0, 0.0), c(1e160, 0.0), c(0.0, 0.0)],
            ..good
        };
        let p = Huygens::new(1e9, [0.0; 3], &[small]).unwrap().power();
        assert!((p / 5e299 - 1.0).abs() < 1e-14, "{p}");
        // A unit area whose fields' product overflows before its half: about 1e308 W.
        let unit = Sample { weight: 1.0, e: [c(1e154, 0.0), c(0.0, 0.0), c(0.0, 0.0)], h: [c(0.0, 0.0), c(2e154, 0.0), c(0.0, 0.0)], ..small };
        let p = Huygens::new(1e9, [0.0; 3], &[unit]).unwrap().power();
        assert!((p / 1e308 - 1.0).abs() < 1e-14, "{p}");
        // The smallest weight there is, under fields of 1e160: about 2.47e-4 W, not none.
        let least = Sample { weight: f64::from_bits(1), ..small };
        let p = Huygens::new(1e9, [0.0; 3], &[least]).unwrap().power();
        assert!((p / (f64::from_bits(1) * 1e160 * 1e160 * 0.5) - 1.0).abs() < 1e-12, "{p}");
        let empty = Huygens::new(1e9, [0.0; 3], &[]).unwrap();
        assert_eq!(empty.power(), 0.0);
        assert!(empty.directivity(0.3, 0.2).is_err());
        // A directivity that is representable though |F|² is not; one that is not.
        let watt = Huygens { wavenumber: 1.0, currents: Vec::new(), power: 1.0 };
        let field = |e: f64| FarField { theta: 0.0, phi: 0.0, e_theta: c(e, 0.0), e_phi: c(0.0, 0.0) };
        let d = watt.directivity_of(&field(1e154)).unwrap();
        let want = 4.0 * PI / (2.0 * FREE_SPACE_IMPEDANCE) * 1e154 * 1e154;
        assert!((d / want - 1.0).abs() < 1e-14, "{d} {want}");
        assert!(watt.directivity_of(&field(1e160)).is_err());
        // A power whose 2ηP overflows: the directivity is still that of its field, not zero.
        let huge = Huygens { wavenumber: 1.0, currents: Vec::new(), power: 1e306 };
        let d = huge.directivity_of(&field(1e306)).unwrap();
        let want = 4.0 * PI / (2.0 * FREE_SPACE_IMPEDANCE) * 1e306;
        assert!((d / want - 1.0).abs() < 1e-14, "{d} {want}");
        // Both parts near the largest numbers, whose norm overflows unscaled: a finite directivity.
        let large = Huygens { wavenumber: 1.0, currents: Vec::new(), power: 1.25e307 };
        let both = FarField { theta: 0.0, phi: 0.0, e_theta: c(1.3e308, 0.0), e_phi: c(1.3e308, 0.0) };
        let d = large.directivity_of(&both).unwrap();
        let r = 1.3e308 / ((2.0 * FREE_SPACE_IMPEDANCE).sqrt() * 1.25e307f64.sqrt());
        assert!((d / (4.0 * PI * 2.0 * r * r) - 1.0).abs() < 1e-14, "{d}");
    }

    /// The cube [0, side]³ cut into Kuhn's six tetrahedra about its diagonal 0–7 (node i + 2j + 4k
    /// at (i, j, k) side), its layout at `order`, and the edge solution of E = a + b × r, which the
    /// Whitney functions span: each edge's unknown is ∫ E · t along it, E at its midpoint times
    /// its vector (exact for a linear E), every other unknown 0.
    fn kuhn_cube(order: Order, side: f64, field: impl Fn(Vec3) -> Phasor) -> (Vec<FieldElement>, Vec<Complex64>) {
        use fieldcraft_fem::dof::DofLayout;
        use fieldcraft_fem::nedelec::{EDGES, Role, declare, slots};
        let xyz = |n: u32| [f64::from(n & 1), f64::from((n >> 1) & 1), f64::from((n >> 2) & 1)].map(|c| c * side);
        let tets: Vec<[u32; 4]> =
            [[1, 2, 4], [1, 4, 2], [2, 1, 4], [2, 4, 1], [4, 1, 2], [4, 2, 1]].iter().map(|p| [0, p[0], p[0] + p[1], 7]).collect();
        let mut builder = DofLayout::builder();
        for t in &tets {
            declare(&mut builder, *t, order).unwrap();
        }
        let layout = builder.build();
        let mut solution = vec![c(0.0, 0.0); layout.dofs()];
        let elements = tets
            .iter()
            .map(|t| {
                let (tet, _) = EdgeTet::of_labels(order, t.map(xyz), *t).unwrap();
                let dofs = layout.element_dofs(&slots(&layout, *t, order).unwrap(), order.kinds()).unwrap();
                for (k, d) in dofs.iter().enumerate() {
                    if let Some(Role::Whitney { edge }) = order.role(k) {
                        let [i, j] = EDGES[edge];
                        let (p, q) = (tet.corners()[i], tet.corners()[j]);
                        let mid = std::array::from_fn(|a| 0.5 * (p[a] + q[a]));
                        solution[*d] = field(mid).iter().zip(sub(q, p)).map(|(e, t)| e * t).sum();
                    }
                }
                FieldElement { tet, dofs, nu: crate::excitation::VACUUM }
            })
            .collect();
        (elements, solution)
    }

    #[test]
    fn fields_sampled_from_an_edge_solution() {
        let (a, b) = ([c(1.0, 0.5), c(-0.3, 0.0), c(0.2, -0.7)], [c(0.4, 0.1), c(0.0, 0.9), c(-0.6, 0.2)]);
        let field = |r: Vec3| -> Phasor { std::array::from_fn(|k| a[k] + cross(r, b)[k] * -1.0) };
        let hz = 1e9;
        // curl (b × r) = 2b; H = j curl E / (ωμ₀).
        let h_want: Phasor = b.map(|b| c(0.0, 2.0 / (2.0 * PI * hz * VACUUM_PERMEABILITY)) * b);
        for order in [Order::One, Order::Two] {
            let (elements, solution) = kuhn_cube(order, 2.0, field);
            let surface = box_surface([0.3; 3], [1.7, 1.5, 1.6], [2, 3, 2], 3).unwrap();
            let samples = sample_fields(&elements, &solution, hz, &surface, usize::MAX).unwrap();
            assert_eq!(samples.len(), surface.len());
            // A sum of the element's functions, each a few products of corner coordinates and
            // gradients of size about 1: the rounding of |a| + |b| |r| a few times per function.
            let size = a.iter().chain(&b).map(|c| c.norm()).sum::<f64>() * 4.0;
            let tol = 64.0 * order.functions() as f64 * f64::EPSILON * size;
            for s in &samples {
                let want = field(s.point);
                assert!(s.e.iter().zip(&want).all(|(e, w)| (e - w).norm() < tol), "{order:?} E at {:?}: {:?} vs {want:?}", s.point, s.e);
                let h_tol = tol * h_want.iter().map(|h| h.norm()).sum::<f64>() / size;
                assert!(s.h.iter().zip(&h_want).all(|(h, w)| (h - w).norm() < h_tol), "{order:?} H at {:?}", s.point);
            }
            // Each element tested once a point: points in the first element and then the second
            // take three tests (the first, the first again for the second point, the second).
            let first_two: Vec<&EdgeTet> = elements.iter().take(2).map(|e| &e.tet).collect();
            let inside: Vec<SurfacePoint> = first_two
                .iter()
                .map(|t| {
                    let centre = t.corners().iter().fold([0.0; 3], |m, c| std::array::from_fn(|a| m[a] + 0.25 * c[a]));
                    SurfacePoint { point: centre, weight: 1.0, normal: [1.0, 0.0, 0.0] }
                })
                .collect();
            let found = locate(&first_two, &inside, 3).unwrap();
            assert_eq!(found.iter().map(|(at, _)| *at).collect::<Vec<_>>(), [0, 1]);
            // Outside the mesh, and out of work.
            let outside = [SurfacePoint { point: [2.5, 1.0, 1.0], weight: 1.0, normal: [1.0, 0.0, 0.0] }];
            assert!(matches!(sample_fields(&elements, &solution, hz, &outside, usize::MAX), Err(Error::Invalid(_))));
            assert!(matches!(sample_fields(&elements, &solution, hz, &surface, 10), Err(Error::Limit(_))));
            assert!(sample_fields(&elements, &solution[..1], hz, &surface, usize::MAX).is_err());
            assert!(sample_fields(&elements, &solution, 0.0, &surface, usize::MAX).is_err());
        }
        let (elements, _) = kuhn_cube(Order::One, 1.0, field);
        assert!(edge_fields(&elements[0].tet, &[c(1.0, 0.0); 5], [0.25; 4], hz, crate::excitation::VACUUM).is_err());
    }

    #[test]
    fn a_box_surface_is_closed() {
        let (min, max) = ([-0.5, 0.2, 1.0], [0.7, 1.0, 1.3]);
        let s = box_surface(min, max, [3, 2, 1], 4).unwrap();
        assert_eq!(surface_points([3, 2, 1], 4).unwrap(), s.len());
        assert_eq!(s.len(), 2 * (3 * 2 + 2 + 3) * 16);
        let d: Vec3 = std::array::from_fn(|k| max[k] - min[k]);
        let tol = 16.0 * s.len() as f64 * f64::EPSILON;
        // Its area, ∮ n dS = 0 and ∮ r · n dS = 3V (the divergence of r), each a sum of
        // terms of about the area's size.
        let area: f64 = s.iter().map(|p| p.weight).sum();
        let want = 2.0 * (d[0] * d[1] + d[1] * d[2] + d[2] * d[0]);
        assert!((area / want - 1.0).abs() < tol);
        let flux: Vec3 = std::array::from_fn(|k| s.iter().map(|p| p.weight * p.normal[k]).sum());
        assert!(flux.iter().all(|f| f.abs() < tol * want));
        let volume: f64 = s.iter().map(|p| p.weight * dot(p.point, p.normal)).sum();
        let scale_of: f64 = s.iter().map(|p| p.weight * dot(p.point, p.normal).abs()).sum();
        assert!((volume - 3.0 * d[0] * d[1] * d[2]).abs() < tol * scale_of);
        // A plane wave carries as much power in as out.
        let wave = crate::excitation::PlaneWave::new(1e9, [0.48, 0.6, -0.64], [c(0.6, 0.0), c(0.0, 0.64), c(0.45, 0.6)]).unwrap();
        let samples: Vec<Sample> = s
            .iter()
            .map(|p| Sample { point: p.point, weight: p.weight, normal: p.normal, e: wave.electric(p.point), h: wave.magnetic(p.point) })
            .collect();
        let h = Huygens::new(1e9, [0.0; 3], &samples).unwrap();
        let through: f64 = samples.iter().map(|p| p.weight * 0.5 * p.e.iter().map(|e| e.norm_sqr()).sum::<f64>() / FREE_SPACE_IMPEDANCE).sum();
        assert!(h.power().abs() < tol * through, "{}", h.power());
        for (min, max, panels, points) in [
            ([0.0; 3], [1.0, 1.0, 0.0], [1; 3], 2),
            ([0.0; 3], [f64::NAN, 1.0, 1.0], [1; 3], 2),
            ([0.0; 3], [1.0; 3], [0, 1, 1], 2),
            ([0.0; 3], [1.0; 3], [1; 3], 0),
            ([0.0; 3], [1.0; 3], [1; 3], 65),
            ([0.0; 3], [1.0; 3], [usize::MAX, 2, 1], 2),
            ([0.0; 3], [1.0; 3], [1; 3], usize::MAX),
            ([0.0; 3], [1.0; 3], [1000; 3], 2),
            // Finite corners, faces too large for a finite area.
            ([0.0; 3], [1e200; 3], [1; 3], 1),
            ([0.0; 3], [1e200, 1e200, 1e-300], [1; 3], 1),
        ] {
            assert!(box_surface(min, max, panels, points).is_err(), "{min:?} {max:?} {panels:?} {points}");
        }
        // A tiny box whose volume underflows: its faces still weigh their areas.
        let s = box_surface([0.0; 3], [1e-110; 3], [1; 3], 1).unwrap();
        assert!(s.len() == 6 && s.iter().all(|p| (p.weight / 1e-220 - 1.0).abs() < 1e-14), "{s:?}");
    }

    /// A structured `cells` × `cells` × `cells` grid of Kuhn's six tetrahedra on `[0, side]³`,
    /// its edge layout at `order`, and the edge solution of a linear field `E = a + b × r`.
    fn kuhn_grid(cells: usize, side: f64, order: Order, field: impl Fn(Vec3) -> Phasor) -> (Vec<FieldElement>, Vec<Complex64>) {
        use fieldcraft_fem::dof::DofLayout;
        use fieldcraft_fem::nedelec::{EDGES, Role, declare, slots};

        let h = side / cells as f64;
        let stride = cells + 1;
        let node = |ix: usize, iy: usize, iz: usize| -> u32 { (ix + stride * (iy + stride * iz)) as u32 };
        let xyz = |n: u32| -> Vec3 {
            let n = n as usize;
            let ix = n % stride;
            let iy = (n / stride) % stride;
            let iz = n / (stride * stride);
            [ix as f64 * h, iy as f64 * h, iz as f64 * h]
        };
        let perms: [[usize; 3]; 6] = [[1, 2, 4], [1, 4, 2], [2, 1, 4], [2, 4, 1], [4, 1, 2], [4, 2, 1]];
        let mut tets = Vec::with_capacity(6 * cells * cells * cells);
        for iz in 0..cells {
            for iy in 0..cells {
                for ix in 0..cells {
                    let corner = |m: usize| node(ix + (m & 1), iy + ((m >> 1) & 1), iz + ((m >> 2) & 1));
                    for p in &perms {
                        tets.push([corner(0), corner(p[0]), corner(p[0] + p[1]), corner(7)]);
                    }
                }
            }
        }
        let mut builder = DofLayout::builder();
        for t in &tets {
            declare(&mut builder, *t, order).unwrap();
        }
        let layout = builder.build();
        let mut solution = vec![c(0.0, 0.0); layout.dofs()];
        let elements = tets
            .iter()
            .map(|t| {
                let (tet, _) = EdgeTet::of_labels(order, t.map(xyz), *t).unwrap();
                let dofs = layout.element_dofs(&slots(&layout, *t, order).unwrap(), order.kinds()).unwrap();
                for (k, d) in dofs.iter().enumerate() {
                    if let Some(Role::Whitney { edge }) = order.role(k) {
                        let [i, j] = EDGES[edge];
                        let (p, q) = (tet.corners()[i], tet.corners()[j]);
                        let mid = std::array::from_fn(|a| 0.5 * (p[a] + q[a]));
                        solution[*d] = field(mid).iter().zip(sub(q, p)).map(|(e, t)| e * t).sum();
                    }
                }
                FieldElement { tet, dofs, nu: crate::excitation::VACUUM }
            })
            .collect();
        (elements, solution)
    }

    #[test]
    fn spatial_grid_locate_and_evaluate_match_sequential_bit_for_bit() {
        let (a, b) = ([c(1.0, 0.5), c(-0.3, 0.0), c(0.2, -0.7)], [c(0.4, 0.1), c(0.0, 0.9), c(-0.6, 0.2)]);
        let field = |r: Vec3| -> Phasor { std::array::from_fn(|k| a[k] + cross(r, b)[k] * -1.0) };
        let hz = 1e9;
        let (elements, solution) = kuhn_grid(4, 2.0, Order::Two, field);
        assert!(elements.len() >= GRID_MIN_ELEMENTS);
        let tets: Vec<&EdgeTet> = elements.iter().map(|el| &el.tet).collect();
        let boxes: Vec<[Vec3; 2]> = tets.iter().map(|tet| expanded_bounds(bounds(ElementKind::Tet4, &tet.corners()).unwrap())).collect();

        // Symmetric Huygens box (produces interior points plus diagonal shared-face points) plus
        // explicit boundary, shared-face (both `last > at` and `last < at`), shared-edge, shared-
        // vertex, and within-tolerance near-boundary points.
        let mut surface = box_surface([0.3; 3], [1.7; 3], [4, 4, 4], 3).unwrap();
        let pt = |point: Vec3| SurfacePoint { point, weight: 1.0, normal: [1.0, 0.0, 0.0] };
        let centroid = |tet: &EdgeTet| tet.corners().iter().fold([0.0; 3], |m, p| std::array::from_fn(|k| m[k] + 0.25 * p[k]));
        // Tet 0 and tet 1 share the diagonal face y = z in cube (0, 0, 0) (side 0.5).
        let shared_face = [0.375, 0.125, 0.125];
        assert!(tets[0].holds(shared_face).is_some() && tets[1].holds(shared_face).is_some());
        let shared_idx = surface.len();
        let near_eps = 0.25 * INSIDE * 0.5;
        surface.extend([
            pt(centroid(tets[1])),
            pt(shared_face), // last == 1 > 0: keeps element 1
            pt(centroid(tets[0])),
            pt(shared_face), // last == 0: keeps element 0
            pt([0.0, 0.25, 0.25]),
            pt([2.0, 1.75, 1.75]),
            pt([1.0, 1.0, 0.75]), // shared edge
            pt([1.0, 1.0, 1.0]),  // shared vertex
            pt([-near_eps, 0.25, 0.25]),
            pt([2.0 + near_eps, 1.75, 1.75]),
        ]);

        let expected_loc = locate_sequential(&tets, &boxes, &surface, usize::MAX).unwrap();
        let got_1 = fieldcraft_parallel::with_threads(1, || locate(&tets, &surface, usize::MAX).unwrap());
        let got_4 = fieldcraft_parallel::with_threads(4, || locate(&tets, &surface, usize::MAX).unwrap());

        assert_eq!(got_1[shared_idx + 1].0, 1);
        assert_eq!(got_1[shared_idx + 3].0, 0);

        assert_eq!(got_1.len(), expected_loc.len());
        assert_eq!(got_4.len(), expected_loc.len());
        for (i, ((want, g1), g4)) in expected_loc.iter().zip(&got_1).zip(&got_4).enumerate() {
            assert_eq!(g1.0, want.0, "1-thread element mismatch at point {i}");
            assert_eq!(g4.0, want.0, "4-thread element mismatch at point {i}");
            for k in 0..4 {
                assert_eq!(g1.1[k].to_bits(), want.1[k].to_bits(), "1-thread bary[{k}] mismatch at point {i}");
                assert_eq!(g4.1[k].to_bits(), want.1[k].to_bits(), "4-thread bary[{k}] mismatch at point {i}");
            }
        }

        // Parallel `evaluate` is bit-identical across thread counts and matches `edge_fields`.
        let samples_1 = fieldcraft_parallel::with_threads(1, || evaluate(&elements, &got_1, &solution, hz, &surface).unwrap());
        let samples_4 = fieldcraft_parallel::with_threads(4, || evaluate(&elements, &got_4, &solution, hz, &surface).unwrap());
        assert_eq!(samples_1.len(), surface.len());
        for (i, (s1, s4)) in samples_1.iter().zip(&samples_4).enumerate() {
            for k in 0..3 {
                assert_eq!(s1.e[k].re.to_bits(), s4.e[k].re.to_bits(), "E[{k}].re mismatch at {i}");
                assert_eq!(s1.e[k].im.to_bits(), s4.e[k].im.to_bits(), "E[{k}].im mismatch at {i}");
                assert_eq!(s1.h[k].re.to_bits(), s4.h[k].re.to_bits(), "H[{k}].re mismatch at {i}");
                assert_eq!(s1.h[k].im.to_bits(), s4.h[k].im.to_bits(), "H[{k}].im mismatch at {i}");
            }
        }

        // Outside-mesh error case on the spatial-grid path.
        let mut with_outside: Vec<SurfacePoint> = surface.iter().take(20).copied().collect();
        with_outside.push(pt([2.5, 1.0, 1.0]));
        let err = locate(&tets, &with_outside, usize::MAX).unwrap_err();
        assert!(matches!(err, Error::Invalid(ref msg) if msg.contains("surface point 20")), "{err:?}");

        // Work-limit error case on the spatial-grid path.
        assert!(matches!(locate(&tets, &surface, 20), Err(Error::Limit(_))));

        // Cancellation on the spatial-grid path.
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        let cancelled = fieldcraft_model::progress::scoped(Some(progress), || locate(&tets, &surface, usize::MAX));
        assert!(matches!(cancelled, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{cancelled:?}");
    }

    #[test]
    #[ignore = "benchmark: run explicitly with -- --ignored --nocapture"]
    fn bench_radiation_locate_and_evaluate_scaling() {
        use std::time::Instant;

        let cells = 18usize;
        let side = 1.0;
        let h = side / cells as f64;
        let stride = cells + 1;
        let node = |ix: usize, iy: usize, iz: usize| -> u32 { (ix + stride * (iy + stride * iz)) as u32 };
        let xyz = |n: u32| -> Vec3 {
            let n = n as usize;
            let ix = n % stride;
            let iy = (n / stride) % stride;
            let iz = n / (stride * stride);
            [ix as f64 * h, iy as f64 * h, iz as f64 * h]
        };
        let perms: [[usize; 3]; 6] = [[1, 2, 4], [1, 4, 2], [2, 1, 4], [2, 4, 1], [4, 1, 2], [4, 2, 1]];
        let n_cubes = cells * cells * cells;
        let n_dofs = Order::Two.functions();
        let elements: Vec<FieldElement> = fieldcraft_parallel::map_grained(n_cubes, 64, |cube| {
            let ix = cube % cells;
            let iy = (cube / cells) % cells;
            let iz = cube / (cells * cells);
            let corner = |m: usize| node(ix + (m & 1), iy + ((m >> 1) & 1), iz + ((m >> 2) & 1));
            perms
                .iter()
                .enumerate()
                .map(|(k, p)| {
                    let labels = [corner(0), corner(p[0]), corner(p[0] + p[1]), corner(7)];
                    let (tet, _) = EdgeTet::of_labels(Order::Two, labels.map(xyz), labels).unwrap();
                    let base = (cube * 6 + k) * n_dofs;
                    let dofs = (base..base + n_dofs).collect();
                    FieldElement { tet, dofs, nu: crate::excitation::VACUUM }
                })
                .collect::<Vec<_>>()
        })
        .into_iter()
        .flatten()
        .collect();
        let solution: Vec<Complex64> =
            (0..elements.len() * n_dofs).map(|d| c(((d % 97) as f64 - 48.0) * 0.01, ((d % 89) as f64 - 44.0) * 0.01)).collect();
        let tets: Vec<&EdgeTet> = elements.iter().map(|el| &el.tet).collect();
        let surface = box_surface([0.2; 3], [0.8; 3], [20, 20, 20], 3).unwrap();
        let hz = 1e9;

        let located = locate(&tets, &surface, usize::MAX).unwrap();
        let _ = evaluate(&elements, &located, &solution, hz, &surface).unwrap();

        let t0 = Instant::now();
        let located = locate(&tets, &surface, usize::MAX).unwrap();
        let locate_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t1 = Instant::now();
        let samples = evaluate(&elements, &located, &solution, hz, &surface).unwrap();
        let evaluate_ms = t1.elapsed().as_secs_f64() * 1e3;

        let mut loc_checksum = 0u64;
        for (at, bary) in &located {
            loc_checksum = loc_checksum.rotate_left(7) ^ (*at as u64);
            for x in bary {
                loc_checksum = loc_checksum.rotate_left(13) ^ x.to_bits();
            }
        }
        let mut eval_checksum = 0u64;
        for s in &samples {
            for v in s.e.iter().chain(&s.h) {
                eval_checksum = eval_checksum.rotate_left(11) ^ v.re.to_bits();
                eval_checksum = eval_checksum.rotate_left(5) ^ v.im.to_bits();
            }
        }
        println!(
            "bench_radiation_locate_and_evaluate_scaling: tets={} surface={} locate_ms={:.3} evaluate_ms={:.3} loc_checksum={:#018x} eval_checksum={:#018x}",
            tets.len(),
            surface.len(),
            locate_ms,
            evaluate_ms,
            loc_checksum,
            eval_checksum,
        );
        assert_eq!(located.len(), surface.len());
        assert_eq!(samples.len(), surface.len());
    }
}
