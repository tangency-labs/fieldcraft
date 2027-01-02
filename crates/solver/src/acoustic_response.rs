//! The sound in a cavity whose walls move and absorb: the steady pressure at each frequency of a
//! sweep.
//!
//! With every quantity the real part of its complex amplitude times e^{iωt}, the pressure of a
//! small sound wave in a still fluid of density ρ and sound speed c obeys the Helmholtz equation of
//! [`crate::acoustic`] with, on the walls (A. D. Pierce, *Acoustics: An Introduction to Its Physical
//! Principles and Applications*, 3rd ed., Springer 2019, ch. 3),
//!
//! ∂p/∂n = iωρ v − (ik/ζ) p,   k = ω/c,
//!
//! n out of the fluid, v the wall's velocity along its normal **into** the fluid and ζ = Z/(ρc) the
//! lining's specific impedance, the pressure on it over the velocity into it in units of the
//! fluid's own ρc: ζ = 1 takes a wave at right angles to the wall whole, ζ → ∞ is rigid. A positive
//! reactance (the imaginary part of ζ) is a mass's, a negative one a spring's. The lining is
//! locally reacting: each point answers to the pressure on it alone.
//!
//! The weak form (F. Ihlenburg, *Finite Element Analysis of Acoustic Scattering*, Springer 1998,
//! ch. 2) is the complex symmetric system
//!
//! (K − k² M + ik Σ C/ζ) p = iωρ Σ v ∫ N dS,   C = ∫ NᵀN dS over a lining,
//!
//! factored once per frequency by the sparse LDLᵀ ([`crate::ldlt`]) and refined.
//!
//! **Power.** The moving walls put in the mean power ½ Re ∫ p v̄ dS and each lining takes
//! ½ Re(1/Z) ∫ |p|² dS. The imaginary part of the system times p̄ says that the two are equal in
//! the discrete solution too, so their difference is a check of the solve, not of the mesh.
//!
//! **Resolution.** As for the modes: [`NODES_PER_WAVELENGTH`].

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::DofSet;
use fieldcraft_fem::heat::{face_film, face_weights};
use fieldcraft_model::{Harmonic, Model, Spacing};
use num_complex::Complex64;

use crate::acoustic::{Cavity, NODES_PER_WAVELENGTH};
use crate::analysis::Stats;
use crate::cavity::{factor_error, restrict};
use crate::cholesky::{FactorError, Symbolic, UpperColumns};
use crate::harmonic::{MAX_BACKWARD_ERROR, REFINEMENT_STEPS};
use crate::ldlt::LdltFactor;
use crate::sparse::{Csr, ElementMatrix, Scatter};
use crate::{Error, Limits, Result};

/// Most moving walls, and most linings.
pub const MAX_WALLS: usize = 100;

/// Most pressures reported: the nodes asked for times the frequencies.
pub const MAX_PRESSURES: usize = 100_000;

/// A wall that moves.
#[derive(Debug, Clone, PartialEq)]
pub struct MovingWall {
    /// A set of faces.
    pub set: String,
    /// The amplitude of its velocity along its normal, into the fluid, m/s; negative for a wall
    /// half a turn out of phase.
    pub velocity: f64,
}

/// A wall that absorbs.
#[derive(Debug, Clone, PartialEq)]
pub struct Lining {
    /// A set of faces.
    pub set: String,
    /// The real part of the specific impedance ζ, at least 0.
    pub resistance: f64,
    /// The imaginary part of ζ.
    pub reactance: f64,
}

/// What to solve.
#[derive(Debug, Clone, PartialEq)]
pub struct AcousticResponseInput {
    /// The speed of sound c, m/s.
    pub sound_speed: f64,
    /// The density of the fluid ρ, kg/m³.
    pub density: f64,
    pub start_hz: f64,
    pub stop_hz: f64,
    pub points: u32,
    pub spacing: Spacing,
    /// The set whose solid elements are the fluid; every solid element of the model when `None`.
    pub region: Option<String>,
    /// Sets of faces (or nodes) open to the outside, where the pressure is zero.
    pub open: Vec<String>,
    pub moving: Vec<MovingWall>,
    pub linings: Vec<Lining>,
    /// The nodes whose pressure to report.
    pub nodes: Vec<u32>,
}

/// The sound at one frequency.
#[derive(Debug, Clone, PartialEq)]
pub struct AcousticFrame {
    /// Hz.
    pub frequency: f64,
    /// The root mean square of the pressure over time and over the fluid's volume, Pa.
    pub rms: f64,
    /// The node with the largest amplitude, and the amplitude, Pa.
    pub peak: (u32, f64),
    /// The mean power the moving walls put in, W.
    pub power: f64,
    /// The mean power each lining takes, W.
    pub absorbed: Vec<f64>,
    /// The complex amplitude `[re, im]` at each of the input's nodes, Pa.
    pub pressure: Vec<[f64; 2]>,
}

/// The response over a sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct AcousticResponse {
    pub frames: Vec<AcousticFrame>,
    /// The fluid's volume, m³.
    pub volume: f64,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// A face of a wall: its nodes' places in the cavity's node list and their coordinates.
struct Face {
    element: u32,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
}

/// The faces of the cavity in each of `sets`, which must be on its surface and in one set only.
fn wall_faces(model: &Model, cavity: &Cavity, sets: &[&str], what: &str) -> Result<Vec<Vec<Face>>> {
    let (mut walls, mut seen, mut touched) = (Vec::new(), BTreeSet::new(), BTreeSet::new());
    let free: BTreeSet<usize> = cavity.free.iter().copied().collect();
    for name in sets {
        let mut faces = Vec::new();
        for f in model.resolve_set(name)?.faces {
            let Some(labels) = model.face_nodes(f) else { continue };
            // A face of an element outside the fluid may still lie on it, by its nodes.
            let nodes: Vec<usize> = labels.iter().filter_map(|n| cavity.place.get(n).copied()).collect();
            if nodes.len() < labels.len() {
                continue;
            }
            // Its load would fall on open nodes only, where no pressure is found: refused, not dropped.
            if !nodes.iter().any(|i| free.contains(i)) {
                return Err(Error::Invalid(format!(
                    "set `{name}`: every node of a face of element {} is open, so the {what} cannot act on the sound: a face needs one closed node",
                    f.element
                )));
            }
            let xyz: Vec<[f64; 3]> = labels.iter().filter_map(|n| model.node(*n).map(|n| n.xyz)).collect();
            let key: BTreeSet<usize> = nodes.iter().copied().collect();
            if !seen.insert(key) {
                return Err(Error::Invalid(format!("set `{name}`: a face of element {} is in the {what} twice", f.element)));
            }
            touched.extend(nodes.iter().copied());
            faces.push(Face { element: f.element, nodes, xyz });
        }
        if faces.is_empty() {
            return Err(Error::Invalid(format!("set `{name}` has no face on the cavity; a set of the {what} is a set of faces")));
        }
        walls.push(faces);
    }
    // How many of the fluid's elements have each face: one on its surface.
    let mut sharing: BTreeMap<BTreeSet<usize>, usize> = BTreeMap::new();
    for key in cavity.element_faces().filter(|f| f.is_subset(&touched)) {
        *sharing.entry(key).or_default() += 1;
    }
    for (name, faces) in sets.iter().zip(&walls) {
        for f in faces {
            let key: BTreeSet<usize> = f.nodes.iter().copied().collect();
            if sharing.get(&key) != Some(&1) {
                return Err(Error::Invalid(format!("set `{name}`: a face of element {} is not on the surface of the fluid", f.element)));
            }
        }
    }
    Ok(walls)
}

/// ½ Σ a·b, each sum taken on values scaled to a largest of 1 and the two scales put back after.
/// None when the result underflows while the scaled sum is not zero: it is below the smallest
/// number a float holds, so the wall velocities are too small for their power to be stated.
fn scaled_dot(a: &[f64], b: &[f64]) -> Option<f64> {
    let largest = |v: &[f64]| v.iter().fold(0.0_f64, |s, x| s.max(x.abs()));
    let (sa, sb) = (largest(a), largest(b));
    if sa == 0.0 || sb == 0.0 {
        return Some(0.0);
    }
    let core: f64 = a.iter().zip(b).map(|(x, y)| (x / sa) * (y / sb)).sum();
    let value = product([0.5, sa, sb, core]);
    (value != 0.0 || core == 0.0).then_some(value)
}

/// The product of `factors`, multiplied by mantissas and exponents apart, so that it under- or overflows only
/// where it does so itself and not on the way.
pub(crate) fn product<const N: usize>(factors: [f64; N]) -> f64 {
    let (mut mantissa, mut exponent) = (1.0, 0);
    for factor in factors {
        let (m, e) = libm::frexp(factor);
        let (whole, carried) = libm::frexp(mantissa * m);
        mantissa = whole;
        exponent += e + carried;
    }
    libm::ldexp(mantissa, exponent)
}

/// The mean power a lining of admittance `y` (its real part, over that of the fluid, whose impedance is `rho_c`)
/// takes from the pressures `p`: ½ y/(ρc) pᴴ C p, where `faces` have their nodes and their part of C. The squares
/// run on the pressures over the lining's own largest: a far larger one elsewhere would leave nothing of them.
/// None where the power underflows.
fn lining_power(faces: &[(&[usize], Vec<f64>)], y: f64, p: &[Complex64], rho_c: f64) -> Option<f64> {
    let pressure = |i: &usize| p.get(*i).copied().unwrap_or(Complex64::ZERO);
    let largest = faces.iter().flat_map(|(nodes, _)| nodes.iter()).map(pressure).fold(0.0_f64, |s, x| s.max(x.re.abs()).max(x.im.abs()));
    if largest == 0.0 || y == 0.0 {
        return Some(0.0);
    }
    let at = |i: &usize| {
        let x = pressure(i);
        Complex64::new(x.re / largest, x.im / largest)
    };
    let squares = faces.iter().map(|(nodes, data)| {
        let rows = data.chunks_exact(nodes.len().max(1)).zip(nodes.iter());
        rows.map(|(row, i)| row.iter().zip(nodes.iter()).map(|(v, j)| v * (at(i).conj() * at(j)).re).sum::<f64>()).sum::<f64>()
    });
    let value = product([0.5, y, 1.0 / rho_c, squares.sum(), largest, largest]);
    (value != 0.0).then_some(value)
}

fn tiny_power(frequency: f64) -> Error {
    Error::Invalid(format!("at {frequency} Hz the power of the walls is below what a number can hold: give the moving walls a larger velocity"))
}

fn validate(input: &AcousticResponseInput) -> Result<Vec<f64>> {
    if !(input.density.is_finite() && input.density > 0.0) {
        return Err(Error::Invalid(format!("the density of the fluid must be above zero, got {}", input.density)));
    }
    let sweep = Harmonic { spacing: input.spacing, ..Harmonic::new(input.start_hz, input.stop_hz, input.points) };
    sweep.validate()?;
    if input.moving.is_empty() {
        return Err(Error::Invalid("no wall moves, so there is no sound: name at least one moving wall".into()));
    }
    if input.moving.len().max(input.linings.len()) > MAX_WALLS {
        return Err(Error::Limit(format!("a cavity has at most {MAX_WALLS} moving walls and {MAX_WALLS} linings")));
    }
    if let Some(w) = input.moving.iter().find(|w| !w.velocity.is_finite()) {
        return Err(Error::Invalid(format!("the velocity of `{}` must be finite, got {}", w.set, w.velocity)));
    }
    for l in &input.linings {
        let size = libm::hypot(l.resistance, l.reactance);
        if !(l.resistance >= 0.0 && size.is_finite() && size > 0.0) {
            return Err(Error::Invalid(format!(
                "the lining `{}` needs a resistance of at least 0, and one of resistance and reactance not 0 (an open face has neither), got {} and {}",
                l.set, l.resistance, l.reactance
            )));
        }
        let admittance = reciprocal(Complex64::new(l.resistance, l.reactance));
        if !(admittance.re.is_finite() && admittance.im.is_finite()) {
            return Err(Error::Invalid(format!("the impedance of the lining `{}` is too small: list the face as open instead", l.set)));
        }
    }
    let frequencies = sweep.frequencies();
    if input.nodes.len().saturating_mul(frequencies.len()) > MAX_PRESSURES {
        return Err(Error::Limit(format!(
            "{} nodes at {} frequencies are more than the {MAX_PRESSURES} pressures one reply gives: ask for fewer",
            input.nodes.len(),
            frequencies.len()
        )));
    }
    Ok(frequencies)
}

/// 1/z, scaled so that an impedance whose squared norm underflows still has a representable
/// reciprocal (the library's `inv` squares the norm first).
fn reciprocal(z: Complex64) -> Complex64 {
    let n = libm::hypot(z.re, z.im);
    Complex64::new(z.re / n / n, -z.im / n / n)
}

/// The steady sound in a cavity at each frequency of a sweep (the module docs).
pub fn solve_acoustic_response(model: &Model, input: &AcousticResponseInput, limits: &Limits) -> Result<AcousticResponse> {
    fieldcraft_model::progress::check()?;
    let frequencies = validate(input)?;
    let (c, rho) = (input.sound_speed, input.density);
    let cavity = Cavity::new(model, c, input.region.as_deref(), &input.open, limits)?;
    let asked: Vec<usize> = input
        .nodes
        .iter()
        .map(|n| cavity.place.get(n).copied().ok_or_else(|| Error::Invalid(format!("node {n} is not in the fluid"))))
        .collect::<Result<_>>()?;
    if cavity.free.is_empty() {
        return Err(Error::Invalid("every node of the cavity is open: there is no pressure to find".into()));
    }
    let moving = wall_faces(model, &cavity, &input.moving.iter().map(|w| w.set.as_str()).collect::<Vec<_>>(), "moving walls")?;
    let linings = wall_faces(model, &cavity, &input.linings.iter().map(|l| l.set.as_str()).collect::<Vec<_>>(), "linings")?;
    // Each frequency keeps two pressure values per node asked for and one absorbed value per lining.
    let kept = frequencies.len().saturating_mul(asked.len().saturating_mul(2).saturating_add(input.linings.len()));
    if kept > limits.max_result_values {
        return Err(Error::Limit(format!(
            "{} frequencies keep {kept} values; the limit is {} (use fewer frequencies or nodes, or raise max_result_values)",
            frequencies.len(),
            limits.max_result_values
        )));
    }

    // Σ v ∫ N dS, and each lining's faces with their ∫ NᵀN dS.
    let total = cavity.nodes.len();
    let mut drive = vec![0.0; total];
    for (wall, faces) in input.moving.iter().zip(&moving) {
        for f in faces {
            for (i, w) in f.nodes.iter().zip(face_weights(&f.xyz).map_err(|e| Error::element(f.element, e))?) {
                if let Some(d) = drive.get_mut(*i) {
                    *d += wall.velocity * w;
                }
            }
        }
    }
    let films: Vec<Vec<(&[usize], Vec<f64>)>> = linings
        .iter()
        .map(|faces| {
            faces
                .iter()
                .map(|f| -> Result<_> { Ok((f.nodes.as_slice(), face_film(&f.xyz, 1.0).map_err(|e| Error::element(f.element, e))?.data)) })
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<_>>()?;
    let admittance: Vec<Complex64> = input.linings.iter().map(|l| reciprocal(Complex64::new(l.resistance, l.reactance))).collect();

    let (k, m) = cavity.matrices()?;
    let (mut g, mut b) = (cavity.graph.zero_matrix(&cavity.layout), cavity.graph.zero_matrix(&cavity.layout));
    let mut scatter = Scatter::new(cavity.layout.slots());
    for (faces, y) in films.iter().zip(&admittance) {
        for (matrix, share) in [(&mut g, y.re), (&mut b, y.im)] {
            let scaled: Vec<Vec<f64>> = faces.iter().map(|(_, data)| data.iter().map(|v| share * v).collect()).collect();
            let blocks: Vec<ElementMatrix<'_>> =
                faces.iter().zip(&scaled).map(|((nodes, _), data)| ElementMatrix::Block { nodes, kinds: DofSet::TEMPERATURE, data }).collect();
            scatter.add(matrix, &cavity.layout, &blocks)?;
        }
    }
    // Σ M_ij = ∫ (Σ N)² dV, the volume.
    let volume: f64 = m.val.iter().sum();
    let free = &cavity.free;
    let [k, m, g, b] = [k, m, g, b].map(|x| restrict(&x, free));
    if [&m, &g, &b].iter().any(|x| x.ptr != k.ptr || x.idx != k.idx) {
        return Err(Error::Internal("the cavity's matrices differ in pattern".into()));
    }
    let drive: Vec<f64> = free.iter().map(|i| drive.get(*i).copied().unwrap_or(0.0)).collect();

    let mut warnings = cavity.warnings.clone();
    if !input.linings.iter().any(|l| l.resistance > 0.0) {
        warnings.push("no wall absorbs, so the pressure near a natural frequency of the cavity is unbounded (solve.acoustic_modes finds them); give a wall a lining with a resistance for a finite peak".into());
    }
    let finest = c / input.stop_hz / cavity.spacing;
    if finest < NODES_PER_WAVELENGTH {
        warnings.push(format!(
            "the mesh is coarse at {} Hz: {finest:.1} nodes a wavelength over its longest element edge, where {NODES_PER_WAVELENGTH} keep linear elements within about 2 %; refine, use quadratic elements or stop the sweep lower",
            input.stop_hz
        ));
    }

    // One symbolic factorization for the sweep; a complex entry is two values, so it counts twice.
    let symbolic = Symbolic::new(&UpperColumns::from_symmetric(&k), limits.max_factor_entries / 2).map_err(|e| match e {
        FactorError::TooLarge { entries, .. } => Error::factor_limit(entries.saturating_mul(2), limits.max_factor_entries),
        e => factor_error(e),
    })?;
    let mut a = Csr::<Complex64> { n: k.n, ptr: k.ptr.clone(), idx: k.idx.clone(), val: vec![Complex64::ZERO; k.val.len()] };
    fieldcraft_model::progress::stage("Frequency", Some(frequencies.len() as f64), "");
    let mut frames = Vec::with_capacity(frequencies.len());
    for (done, &frequency) in frequencies.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let omega = std::f64::consts::TAU * frequency;
        let wave = omega / c;
        // K − k²M + ik(G + iB).
        for ((((x, k), m), g), b) in a.val.iter_mut().zip(&k.val).zip(&m.val).zip(&g.val).zip(&b.val) {
            *x = Complex64::new(k - wave * wave * m - wave * b, wave * g);
        }
        let resonance = || {
            Error::Singular(format!(
                "the pressure is unbounded at {frequency} Hz, a natural frequency of the cavity: give a wall a lining with a resistance or move the sweep off it"
            ))
        };
        let factor = LdltFactor::<Complex64>::from_symbolic(&symbolic, &UpperColumns::from_symmetric(&a)).map_err(|e| match e {
            FactorError::Singular { .. } => resonance(),
            e => factor_error(e),
        })?;
        let mut p: Vec<Complex64> = drive.iter().map(|d| Complex64::new(0.0, omega * rho * d)).collect();
        let refined = factor.solve_refined(&a, &mut p, REFINEMENT_STEPS)?;
        drop(factor);
        // NaN is refused as well.
        if !(refined.backward_error <= MAX_BACKWARD_ERROR) {
            return Err(resonance());
        }

        let (re, im): (Vec<f64>, Vec<f64>) = p.iter().map(|x| (x.re, x.im)).unzip();
        let mut full = vec![Complex64::ZERO; total];
        for (i, x) in free.iter().zip(&p) {
            if let Some(f) = full.get_mut(*i) {
                *f = *x;
            }
        }
        // The squares below underflow for pressures near 1e-160 and velocities near 1e-160, so the
        // sums run on values scaled to a largest of 1, and the scale is put back outside them.
        let sp = full.iter().fold(0.0_f64, |s, x| s.max(x.re.abs()).max(x.im.abs()));
        let shrink = |v: f64| if sp > 0.0 { v / sp } else { 0.0 };
        let mut product = vec![0.0; m.n];
        let mut square = 0.0;
        for part in [&re, &im] {
            let unit: Vec<f64> = part.iter().map(|v| shrink(*v)).collect();
            m.mul(&unit, &mut product);
            square += unit.iter().zip(&product).map(|(x, y)| x * y).sum::<f64>();
        }
        let rms = sp * (0.5 * square / volume).max(0.0).sqrt();
        // The power is ½ Σ p d: refused when its product underflows, where the sum is not zero.
        let power = scaled_dot(&re, &drive).ok_or_else(|| tiny_power(frequency))?;
        let absorbed = films
            .iter()
            .zip(&admittance)
            .map(|(faces, y)| lining_power(faces, y.re, &full, rho * c).ok_or_else(|| tiny_power(frequency)))
            .collect::<Result<Vec<f64>>>()?;
        // The first of the largest; hypot keeps a tiny pressure from underflowing to zero.
        let first = (cavity.nodes.first().copied().unwrap_or(0), 0.0_f64);
        let peak = cavity.nodes.iter().zip(&full).fold(first, |best, (n, x)| {
            let size = libm::hypot(x.re, x.im);
            if size > best.1 { (*n, size) } else { best }
        });
        let pressure = asked.iter().map(|i| full.get(*i).map_or([0.0; 2], |x| [x.re, x.im])).collect();
        frames.push(AcousticFrame { frequency, rms, peak, power, absorbed, pressure });
        fieldcraft_model::progress::count((done + 1) as f64);
    }
    let stats = Stats { dofs: cavity.layout.dofs(), equations: free.len(), factor_entries: symbolic.entries, lanczos_vectors: 0 };
    Ok(AcousticResponse { frames, volume, stats, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A lining in a quiet chamber beside a loud one, and a product whose parts are out of range while it is not.
    #[test]
    fn a_power_that_a_number_holds_is_not_lost() {
        let film = |node: &'static [usize]| vec![(node, vec![1.0])];
        let p = [Complex64::new(1e-150, 0.0), Complex64::new(1e30, 0.0)];
        let quiet = lining_power(&film(&[0]), 1.0, &p, 400.0).unwrap();
        assert!((quiet / (0.5 / 400.0 * 1e-300) - 1.0).abs() < 1e-12, "{quiet}");
        assert_eq!(lining_power(&film(&[0]), 1.0, &[Complex64::new(1e-170, 0.0)], 400.0), None);
        assert!(scaled_dot(&[1e-162; 100], &[1e-162; 100]).is_some_and(|v| v > 0.0));
        assert_eq!(product([1e-200, -3.0, 1e-200, 1e200, 1e200]), -3.0);
        assert_eq!(product([0.0, 1e300]), 0.0);
    }
}
