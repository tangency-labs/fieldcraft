//! Natural frequencies of a rotating shaft: whirl modes over the speed of rotation, their damping
//! and direction, and the critical speeds (the data of a Campbell diagram).
//!
//! **Equation.** Seen from the resting frame, small motions about a steady spin Ω obey
//! M ü + (C + Ω G) u̇ + K u = 0 (H. D. Nelson, J. M. McVaugh, *The Dynamics of Rotor-Bearing Systems
//! Using Finite Elements*, J. Eng. Ind. 98(2):593–600, 1976; G. Genta, *Dynamics of Rotating
//! Systems*, Springer 2005, ch. 4–5). C holds the dashpots and G the gyroscopic moments: a section
//! or disk of polar moment I_p about the unit axis a that spins at Ω and tilts at θ̇ has the angular
//! momentum I_p Ω (a + θ × a) from its spin, so the moment I_p Ω θ̇ × a. Its virtual work is
//! δθᵀ G θ̇ = I_p a · (δθ × θ̇): G is skew-symmetric, and neither adds nor removes energy.
//!
//! **What spins.** Beams of round sections and point masses, on the axis. A beam's I_p per length
//! is ρ (I_y + I_z), with the section rotations its consistent mass integrates
//! ([`fieldcraft_fem::beam::Beam::section_rotations`]); a point mass's is aᵀJa, and its J must be
//! round about the axis. Whatever is not in the set stands still: bearings (springs and dashpots)
//! and any housing of any element. The rotor must look the same at every angle, or the equation
//! would have coefficients periodic in time, so other shapes are refused.
//!
//! **Reduction.** The lowest n modes at rest, Φ with ΦᵀMΦ = I and ΦᵀKΦ = W², W = diag(ω), carry
//! u = Φq. With y = (W q, q̇) the equation is
//!
//! ```text
//! ẏ = [ 0    W             ] y
//!     [ −W  −Φᵀ(C + ΩG)Φ  ]
//! ```
//!
//! (the quadratic eigenproblem in a first-order form that keeps its structure, F. Tisseur,
//! K. Meerbergen, *The Quadratic Eigenvalue Problem*, SIAM Rev. 43(2):235–286, 2001, §3). Without
//! damping its matrix is skew-symmetric, so its eigenvalues are imaginary and as exact as the
//! matrix. The dense eigenproblem of each speed ([`crate::schur`]) gives pairs s = σ ± iω_d: the
//! frequency ω_d, the damping ratio −σ/|s|, and instability where σ > 0. The projection is an
//! approximation: the result says how far the frequencies move between two thirds of the modes and
//! all of them.
//!
//! **Curves.** The modes of one speed are joined to those of the next by their shape, the largest
//! |y₁ᴴ y₂| first, because curves cross. **Direction.** Displacements Re(U e^{iωt}), U = X + iY,
//! trace an ellipse whose sense about a is that of −a · (X × Y); summed over the rotor it says
//! whether the mode whirls forward (with the spin) or backward. **Critical speeds.** Where a curve
//! meets ω = nΩ, found by the Illinois variant of regula falsi (M. Dowell, P. Jarratt, *A modified
//! regula falsi method for computing the root of an equation*, BIT 11:168–174, 1971), each step a
//! new eigenproblem at its speed, so the result does not depend on how fine the speeds are.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::frame::{cross, dot, norm, scale, sub, unit};
use fieldcraft_model::{BeamTheory, Model, Resolved};
use num_complex::Complex64;

use crate::analysis::{FrequencyOptions, MassKind, natural_modes};
use crate::schur::eigen;
use crate::system::{Mesh, Section, StructuralKernel};
use crate::{Error, FrequencyResult, Limits, Result};

type Vec3 = [f64; 3];

/// Most speeds, modes of the reduction, orders and nodes with orbits of one analysis: each speed
/// costs two dense eigenproblems of up to twice the modes.
pub const MAX_SPEEDS: usize = 500;
pub const MAX_BASIS: usize = 120;
pub const MAX_ORDERS: usize = 20;
pub const MAX_ORBIT_NODES: usize = 1000;

/// The fewest modes the reduction takes when none are given, and how many per mode asked for: the
/// rest carries the change of shape with speed. The result reports what the choice costs.
const LEAST_BASIS: usize = 24;
const BASIS_PER_MODE: usize = 3;

/// How far a rotor may be from round, straight and on its axis, relative to its own size: well
/// above the round-off of coordinates typed or meshed.
const ROUND: f64 = 1e-6; // unit-factors: a relative tolerance

/// A free body's rigid modes come out near zero, not at it: within the eigensolver's tolerance
/// (1e-9) of its shift, which lies far below every mode that strains. Those within this fraction of
/// the shift are taken as rigid (ω = 0).
const RIGID: f64 = 1e-6; // unit-factors: relative to the shift

/// Steps of regula falsi for one critical speed, and the relative width at which it ends.
const ROOT_STEPS: usize = 60;
const ROOT_WIDTH: f64 = 1e-10;

/// An ellipse thinner than this is a line: the mode does not whirl.
const PLANAR: f64 = 1e-6; // unit-factors: a relative area

/// What to analyse, in SI (speeds in radians per second).
#[derive(Debug, Clone, PartialEq)]
pub struct RotorInput {
    /// The set of the beams and point masses that spin.
    pub rotating: String,
    /// A point on the axis, and its direction (the spin follows the right-hand rule).
    pub point: Vec3,
    pub direction: Vec3,
    /// Speeds, 0 or more, rising.
    pub speeds: Vec<f64>,
    /// Curves asked for: every one among the lowest this many at some speed.
    pub modes: usize,
    /// Modes at rest of the reduction.
    pub basis: Option<usize>,
    /// Multiples of the speed that excite the rotor (1: unbalance).
    pub orders: Vec<f64>,
    /// The speeds the machine runs at, for the critical speeds' margins.
    pub operating: Option<[f64; 2]>,
    /// Nodes whose orbits to give.
    pub nodes: Vec<u32>,
}

/// Which way a mode whirls about the axis, seen from the spin.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Whirl {
    Forward,
    Backward,
    /// It moves in a plane, along the axis or about it.
    None,
}

/// The ellipse a node traces across the axis, the longest of the rotor's nodes 1 at its half-width.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct Orbit {
    pub node: u32,
    /// Half its length and width; the width is negative against the spin.
    pub major: f64,
    pub minor: f64,
}

/// One mode at one speed.
#[derive(Debug, Clone, PartialEq)]
pub struct RotorPoint {
    /// Damped natural frequency, in cycles per second.
    pub frequency: f64,
    /// Damping ratio; negative when the mode grows.
    pub damping: f64,
    /// `None` at rest.
    pub whirl: Option<Whirl>,
    /// The mode grows with time.
    pub unstable: bool,
    /// Of [`RotorInput::nodes`], in their order.
    pub orbits: Vec<Orbit>,
}

/// One mode followed over the speeds; `None` where it does not oscillate.
#[derive(Debug, Clone, PartialEq)]
pub struct RotorCurve {
    pub points: Vec<Option<RotorPoint>>,
}

/// A speed at which an order of the rotation meets a natural frequency.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CriticalSpeed {
    pub order: f64,
    /// The index of its curve in [`RotorResult::curves`].
    pub curve: usize,
    pub speed: f64,
    pub frequency: f64,
    pub whirl: Whirl,
    /// Its distance from the operating range relative to the range's nearer end: 0 inside.
    pub margin: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RotorResult {
    pub step: String,
    pub speeds: Vec<f64>,
    pub curves: Vec<RotorCurve>,
    pub critical: Vec<CriticalSpeed>,
    /// The rotor's polar moment of inertia about the axis.
    pub polar_inertia: f64,
    /// The modes at rest of the reduction, and of the smaller one it is compared with.
    pub basis: usize,
    pub compared_basis: usize,
    /// The largest relative change of a reported frequency from the smaller reduction to this one.
    pub basis_change: f64,
    /// The first speed at which a motion grows without oscillating.
    pub diverges_at: Option<f64>,
    pub warnings: Vec<String>,
}

/// The modes at rest at the labels the rotor and its dampers use: translations, then rotations.
struct Shapes<'a> {
    freq: &'a FrequencyResult,
    mesh: &'a Mesh,
    /// Modes kept.
    n: usize,
}

impl Shapes<'_> {
    fn at(&self, mode: usize, slot: usize) -> [f64; 6] {
        let Some(m) = self.freq.modes.get(mode) else { return [0.0; 6] };
        match slot.checked_sub(self.mesh.labels.len()) {
            Some(point) => m.point_shape.get(point).copied().unwrap_or([0.0; 6]),
            None => {
                let ([a, b, c], [d, e, f]) = (m.shape.get(slot).copied().unwrap_or([0.0; 3]), m.rotation.get(slot).copied().unwrap_or([0.0; 3]));
                [a, b, c, d, e, f]
            }
        }
    }

    /// The complex displacement and rotation at a slot of the modal amplitudes `q`.
    fn combined(&self, q: &[Complex64], slot: usize) -> [Complex64; 6] {
        let mut out = [Complex64::ZERO; 6];
        for (mode, z) in q.iter().enumerate() {
            for (o, x) in out.iter_mut().zip(self.at(mode, slot)) {
                *o += z * x;
            }
        }
        out
    }
}

/// The spinning parts: the layout slots of their nodes, by label, and their gyroscopic matrix over
/// the modes for a unit spin (row-major).
struct Rotor {
    slots: BTreeMap<u32, usize>,
    /// Along the axis, end to end.
    length: f64,
    polar_inertia: f64,
    gyroscopic: Vec<f64>,
}

/// Add `inertia` a · (θᵢ × θⱼ) for every pair of modes, their rotations `theta`.
fn add_gyroscopic(g: &mut [f64], inertia: f64, axis: Vec3, theta: &[Vec3]) {
    let n = theta.len();
    for (i, row) in g.chunks_exact_mut(n.max(1)).enumerate() {
        let Some(ti) = theta.get(i) else { return };
        // a · (θᵢ × θⱼ) = (a × θᵢ) · θⱼ.
        let across = scale(cross(axis, *ti), inertia);
        for (x, tj) in row.iter_mut().zip(theta) {
            *x += dot(across, *tj);
        }
    }
}

/// The labels of the rotating set's nodes, its elements' included, and the elements it lists.
fn members(resolved: &Resolved, mesh: &Mesh, name: &str) -> Result<(BTreeSet<u32>, BTreeSet<u32>)> {
    let set = resolved.sets.get(name).ok_or_else(|| Error::Invalid(format!("set `{name}` does not exist")))?;
    let mut nodes: BTreeSet<u32> = set.nodes.iter().copied().collect();
    let listed: BTreeSet<u32> = set.elements.iter().copied().collect();
    for e in mesh.structural.iter().filter(|e| listed.contains(&e.label)) {
        nodes.extend(e.nodes.iter().filter_map(|n| mesh.labels.get(*n)));
    }
    Ok((nodes, listed))
}

fn slot_xyz(mesh: &Mesh, slot: usize) -> Option<Vec3> {
    match slot.checked_sub(mesh.labels.len()) {
        Some(point) => mesh.points.get(point).map(|p| p.xyz),
        None => mesh.xyz.get(slot).copied(),
    }
}

/// The rotor of `input`: checked round and on its axis, with its gyroscopic matrix.
fn rotor(resolved: &Resolved, shapes: &Shapes, input: &RotorInput, axis: Vec3, warnings: &mut Vec<String>) -> Result<Rotor> {
    let (mesh, n) = (shapes.mesh, shapes.n);
    let name = &input.rotating;
    let (nodes, listed) = members(resolved, mesh, name)?;
    // An element spins when the set lists it or, for a set of nodes, holds all its nodes.
    let spins = |label: u32, of: &[usize]| {
        if listed.is_empty() { of.iter().all(|s| mesh.labels.get(*s).is_some_and(|l| nodes.contains(l))) } else { listed.contains(&label) }
    };
    let mut other = mesh.elements.iter().map(|e| (e.label, e.kind, &e.nodes)).chain(mesh.trusses.iter().map(|e| (e.label, e.kind, &e.nodes)));
    if let Some((label, kind, _)) = other.find(|(label, _, of)| spins(*label, of)) {
        return Err(Error::NotSupported(format!(
            "element {label} ({kind:?}) of the rotating set `{name}`: only beams and point masses spin; model the shaft with beams and its disks as point masses with inertia"
        )));
    }
    let slots: BTreeMap<u32, usize> = nodes.iter().filter_map(|l| mesh.layout.slot(*l).map(|s| (*l, s))).collect();
    // Straight and on the axis.
    let (mut low, mut high, mut off) = (f64::INFINITY, f64::NEG_INFINITY, (0.0_f64, 0_u32));
    for (label, slot) in &slots {
        let Some(x) = slot_xyz(mesh, *slot) else { continue };
        let d = sub(x, input.point);
        let along = dot(d, axis);
        (low, high) = (low.min(along), high.max(along));
        let distance = norm(cross(axis, d));
        if distance > off.0 {
            off = (distance, *label);
        }
    }
    let length = (high - low).max(0.0);
    // The rotor's own size sets the tolerance; the model's coordinates only their round-off.
    if off.0 > (ROUND * length).max(64.0 * f64::EPSILON * mesh.coordinate_scale) {
        return Err(Error::Invalid(format!(
            "node {} of the rotating set `{name}` is off the axis of rotation: the rotor must lie on it (check the axis's point and direction)",
            off.1
        )));
    }
    let mut out = Rotor { slots, length, polar_inertia: 0.0, gyroscopic: vec![0.0; n * n] };
    let mut parts = 0usize;
    for e in mesh.structural.iter().filter(|e| spins(e.label, &e.nodes)) {
        let Section::Beam { section, .. } = e.section else {
            return Err(Error::NotSupported(format!(
                "element {} ({:?}) of the rotating set `{name}`: only beams and point masses spin; shells are not supported yet",
                e.label, e.kind
            )));
        };
        let p = section.properties;
        let polar = p.iy + p.iz;
        if (p.iy - p.iz).abs() > ROUND * polar {
            return Err(Error::NotSupported(format!(
                "beam {} of the rotating set `{name}`: its section is stiffer one way than the other, which makes the equations periodic in time; a rotating section must be round (or have equal second moments)",
                e.label
            )));
        }
        if (p.shear_y - p.shear_z).abs() > ROUND * (p.shear_y + p.shear_z) {
            return Err(Error::NotSupported(format!(
                "beam {} of the rotating set `{name}`: its section is stiffer in shear one way than the other, which makes the equations periodic in time; a rotating section needs equal shear areas",
                e.label
            )));
        }
        if section.theory == BeamTheory::EulerBernoulli {
            return Err(Error::NotSupported(format!(
                "beam {} of the rotating set `{name}`: the Euler–Bernoulli theory has no rotary inertia, so no gyroscopic moment; use the Timoshenko theory",
                e.label
            )));
        }
        let density = e.density.ok_or_else(|| Error::Invalid(format!("beam {} of the rotating set `{name}` has no density", e.label)))?;
        // The rotations of every mode at each Gauss point.
        let kernel = e.kernel()?;
        let mut stations: Vec<(f64, Vec<Vec3>)> = Vec::new();
        for mode in 0..n {
            let u: Vec<f64> = e.nodes.iter().flat_map(|s| shapes.at(mode, *s)).collect();
            let wrong = || Error::Internal(format!("beam {} has the wrong number of nodes", e.label));
            let field = match &kernel {
                StructuralKernel::Beam(b) => b.section_rotations(u.as_slice().try_into().map_err(|_| wrong())?).to_vec(),
                StructuralKernel::Beam3(b) => b.section_rotations(u.as_slice().try_into().map_err(|_| wrong())?),
                _ => return Err(wrong()),
            };
            if stations.is_empty() {
                stations = field.iter().map(|(ds, _)| (*ds, Vec::with_capacity(n))).collect();
            }
            for (station, (_, theta)) in stations.iter_mut().zip(field) {
                station.1.push(theta);
            }
        }
        for (ds, theta) in &stations {
            add_gyroscopic(&mut out.gyroscopic, density * polar * ds, axis, theta);
            out.polar_inertia += density * polar * ds;
        }
        parts += 1;
    }
    for m in &resolved.masses {
        let j = fieldcraft_model::discrete::inertia_matrix(m.inertia);
        if !nodes.contains(&m.node) {
            if m.inertia.iter().any(|x| *x != 0.0) {
                warnings.push(format!("point mass `{}` has rotary inertia but is not in the rotating set `{name}`, so it does not spin", m.name));
            }
            continue;
        }
        let (least, most) = m.mass.iter().fold((f64::INFINITY, 0.0_f64), |(a, b), x| (a.min(*x), b.max(*x)));
        let turned = j.map(|row| dot(row, axis));
        let polar = dot(turned, axis);
        let trace = j[0][0] + j[1][1] + j[2][2];
        let across = 0.5 * (trace - polar);
        let round = (0..3).all(|r| {
            (0..3).all(|c| {
                let same = if r == c { across } else { 0.0 };
                let want = same + (polar - across) * axis[r] * axis[c];
                (j[r][c] - want).abs() <= ROUND * trace.abs()
            })
        });
        if most - least > ROUND * most || !round {
            return Err(Error::NotSupported(format!(
                "point mass `{}` of the rotating set `{name}` is not round about the axis, which makes the equations periodic in time: it needs one mass in every direction and equal moments of inertia across the axis",
                m.name
            )));
        }
        if polar != 0.0 {
            let slot = mesh.layout.slot(m.node).ok_or_else(|| Error::Internal(format!("node {} has no unknowns", m.node)))?;
            let theta: Vec<Vec3> = (0..n)
                .map(|mode| {
                    let [_, _, _, a, b, c] = shapes.at(mode, slot);
                    [a, b, c]
                })
                .collect();
            add_gyroscopic(&mut out.gyroscopic, polar, axis, &theta);
            out.polar_inertia += polar;
        }
        parts += 1;
    }
    if parts == 0 {
        return Err(Error::Invalid(format!("the rotating set `{name}` holds no beam and no point mass")));
    }
    // Skew-symmetric to the last bit, as the theory has it: rounding must not add energy.
    for i in 0..n {
        out.gyroscopic[i * n + i] = 0.0;
        for j in i + 1..n {
            let x = 0.5 * (out.gyroscopic[i * n + j] - out.gyroscopic[j * n + i]);
            out.gyroscopic[i * n + j] = x;
            out.gyroscopic[j * n + i] = -x;
        }
    }
    Ok(out)
}

/// The dashpots over the modes (row-major). One between two spinning nodes turns with them, which
/// adds circulatory forces this equation leaves out.
fn damping(shapes: &Shapes, rotor: &Rotor, warnings: &mut Vec<String>) -> Result<Vec<f64>> {
    let (mesh, n) = (shapes.mesh, shapes.n);
    let mut c = vec![0.0; n * n];
    let spinning: BTreeSet<usize> = rotor.slots.values().copied().collect();
    let mut turning = BTreeSet::new();
    for s in &mesh.discrete.springs {
        let terms = s
            .terms
            .iter()
            .map(|(dof, x)| {
                let at = mesh.layout.locate(*dof).and_then(|(slot, kind)| kind.direction().map(|d| (slot, d)));
                at.map(|(slot, d)| (slot, d, *x)).ok_or_else(|| Error::Internal(format!("`{}` acts on no direction", s.name)))
            })
            .collect::<Result<Vec<_>>>()?;
        if !s.grounded && terms.iter().all(|(slot, ..)| spinning.contains(slot)) {
            if s.dashpot {
                return Err(Error::NotSupported(format!(
                    "dashpot `{}` joins two rotating nodes: damping inside the rotor turns with it and can make it unstable; only dampers to parts that stand still are supported",
                    s.name
                )));
            }
            turning.insert(s.name.as_str());
        }
        if !s.dashpot {
            continue;
        }
        let relative: Vec<f64> =
            (0..n).map(|mode| terms.iter().map(|(slot, d, x)| x * shapes.at(mode, *slot).get(*d).copied().unwrap_or(0.0)).sum()).collect();
        for (row, a) in c.chunks_exact_mut(n.max(1)).zip(&relative) {
            for (x, b) in row.iter_mut().zip(&relative) {
                *x += s.value * a * b;
            }
        }
    }
    for name in turning {
        warnings.push(format!("spring `{name}` joins two rotating nodes: it must be equally stiff in every direction across the axis"));
    }
    Ok(c)
}

/// One mode of the reduced problem: its eigenvalue s and vector y = (W q, q̇).
#[derive(Debug, Clone)]
struct Root {
    s: Complex64,
    y: Vec<Complex64>,
}

/// The reduced problem over the modes at rest.
struct Reduced {
    /// Modes, the length of a row of `damping` and `gyroscopic`.
    total: usize,
    omega: Vec<f64>,
    damping: Vec<f64>,
    gyroscopic: Vec<f64>,
}

/// The oscillating modes of a speed by rising frequency, and whether a motion that does not
/// oscillate grows.
struct Spectrum {
    roots: Vec<Root>,
    /// Below this a growth rate or frequency is round-off.
    noise: f64,
    diverges: bool,
}

impl Reduced {
    /// The modes at `speed` of the reduction to the lowest `n` modes at rest.
    fn spectrum(&self, n: usize, speed: f64) -> Result<Spectrum> {
        let size = 2 * n;
        let mut a = vec![0.0; size * size];
        for i in 0..n {
            let w = self.omega.get(i).copied().unwrap_or(0.0);
            a[i * size + n + i] = w;
            a[(n + i) * size + i] = -w;
            for j in 0..n {
                a[(n + i) * size + n + j] = -(self.damping[i * self.total + j] + speed * self.gyroscopic[i * self.total + j]);
            }
        }
        let norm = a.iter().map(|x| x * x).sum::<f64>().sqrt();
        // The eigenvalues are exact for a matrix this near (Golub & Van Loan 2013, §7.5.6).
        let noise = size as f64 * f64::EPSILON * norm;
        let pairs = eigen(&a, size)?;
        let diverges = pairs.iter().any(|(s, _)| s.im.abs() <= noise && s.re > noise);
        let mut roots: Vec<Root> = pairs.into_iter().filter(|(s, _)| s.im > noise).map(|(s, y)| Root { s, y }).collect();
        roots.sort_by(|a, b| a.s.im.total_cmp(&b.s.im));
        Ok(Spectrum { roots, noise, diverges })
    }
}

/// |y₁ᴴ y₂|: 1 for the same shape, 0 for shapes that share nothing.
fn likeness(a: &Root, b: &Root) -> f64 {
    a.y.iter().zip(&b.y).map(|(x, y)| x.conj() * y).sum::<Complex64>().norm_sqr().sqrt()
}

/// How `u` = X + iY moves across the axis: |X|² + |Y|² and −a · (X × Y), both of the part across it.
fn ellipse(u: [Complex64; 3], axis: Vec3) -> (f64, f64) {
    let across = |v: Vec3| sub(v, scale(axis, dot(v, axis)));
    let (x, y) = (across(u.map(|z| z.re)), across(u.map(|z| z.im)));
    (dot(x, x) + dot(y, y), -dot(axis, cross(x, y)))
}

struct Analysis<'a> {
    shapes: Shapes<'a>,
    rotor: Rotor,
    reduced: Reduced,
    axis: Vec3,
    nodes: Vec<(u32, usize)>,
}

impl Analysis<'_> {
    /// The sense of a mode's motion over the whole rotor, displacements and rotations alike (these
    /// times the rotor's length, to compare).
    fn whirl(&self, root: &Root) -> Whirl {
        let q = root.y.get(self.shapes.n..).unwrap_or_default();
        let (mut size, mut turn) = (0.0, 0.0);
        let lever = self.rotor.length * self.rotor.length;
        for slot in self.rotor.slots.values() {
            let [a, b, c, d, e, f] = self.shapes.combined(q, *slot);
            for (u, weight) in [([a, b, c], 1.0), ([d, e, f], if lever > 0.0 { lever } else { 1.0 })] {
                // Against the whole motion: what an axial or twisting mode has across the axis is
                // round-off, and may turn either way.
                size += weight * u.iter().map(Complex64::norm_sqr).sum::<f64>();
                turn += weight * ellipse(u, self.axis).1;
            }
        }
        // A circle has |X|² + |Y|² = 2 |X × Y|.
        if 2.0 * turn.abs() <= PLANAR * size || size == 0.0 {
            Whirl::None
        } else if turn > 0.0 {
            Whirl::Forward
        } else {
            Whirl::Backward
        }
    }

    fn orbits(&self, root: &Root) -> Vec<Orbit> {
        if self.nodes.is_empty() {
            return Vec::new();
        }
        let q = root.y.get(self.shapes.n..).unwrap_or_default();
        // Semi-axes p ≥ |r|: p² + r² = |X|² + |Y|² and p r = −a · (X × Y).
        let axes = |slot: usize| {
            let [a, b, c, ..] = self.shapes.combined(q, slot);
            let (s, t) = ellipse([a, b, c], self.axis);
            let (sum, difference) = ((s + 2.0 * t.abs()).max(0.0).sqrt(), (s - 2.0 * t.abs()).max(0.0).sqrt());
            let (major, minor) = (0.5 * (sum + difference), 0.5 * (sum - difference));
            (major, if t < 0.0 { -minor } else { minor })
        };
        let largest = self.rotor.slots.values().map(|s| axes(*s).0).fold(0.0, f64::max);
        let by = if largest > 0.0 { 1.0 / largest } else { 0.0 };
        self.nodes
            .iter()
            .map(|(node, slot)| {
                let (major, minor) = axes(*slot);
                Orbit { node: *node, major: major * by, minor: minor * by }
            })
            .collect()
    }

    fn point(&self, root: &Root, speed: f64, noise: f64) -> RotorPoint {
        let growth = if root.s.re.abs() <= noise { 0.0 } else { root.s.re };
        RotorPoint {
            frequency: root.s.im / std::f64::consts::TAU,
            damping: if growth == 0.0 { 0.0 } else { -growth / root.s.norm_sqr().sqrt() },
            whirl: (speed > 0.0).then(|| self.whirl(root)),
            unstable: growth > 0.0,
            orbits: self.orbits(root),
        }
    }

    /// Where the curve that has shape `a` at speed `from` and `b` at `to` meets ω = `order` Ω,
    /// between speeds where the difference changes sign.
    fn crossing(&self, order: f64, [(from, a), (to, b)]: [(f64, &Root); 2]) -> Result<(f64, Root)> {
        let gap = |speed: f64, root: &Root| root.s.im - order * speed;
        let (mut lo, mut hi) = ((from, gap(from, a)), (to, gap(to, b)));
        if hi.1 == 0.0 {
            return Ok((to, b.clone()));
        }
        let mut best = (from, a.clone());
        // Which end the last step kept.
        let mut kept: Option<bool> = None;
        for _ in 0..ROOT_STEPS {
            if lo.1 == 0.0 || hi.0 - lo.0 <= ROOT_WIDTH * hi.0 {
                break;
            }
            fieldcraft_model::progress::check()?;
            let inside = lo.0 + (hi.0 - lo.0) * (lo.1 / (lo.1 - hi.1));
            let speed = if inside > lo.0 && inside < hi.0 { inside } else { 0.5 * (lo.0 + hi.0) };
            let spectrum = self.reduced.spectrum(self.shapes.n, speed)?;
            let alike = |r: &Root| likeness(a, r) + likeness(b, r);
            let Some(root) = spectrum.roots.into_iter().max_by(|x, y| alike(x).total_cmp(&alike(y))) else { break };
            let f = gap(speed, &root);
            best = (speed, root);
            if f == 0.0 || f.abs() <= ROOT_WIDTH * order * speed {
                break;
            }
            // Illinois: an end kept twice running has its value halved, so both ends close in.
            let keeps_low = (f > 0.0) == (hi.1 > 0.0);
            if keeps_low {
                hi = (speed, f);
                lo.1 *= if kept == Some(true) { 0.5 } else { 1.0 };
            } else {
                lo = (speed, f);
                hi.1 *= if kept == Some(false) { 0.5 } else { 1.0 };
            }
            kept = Some(keeps_low);
        }
        Ok(best)
    }
}

/// The largest count up to `want` that does not part two modes of one frequency (a round shaft
/// bends the same in every plane, and half a pair would whirl neither way). The end of `omega` parts
/// a group only when the modes are `all` there are: otherwise the next one is not known. `None` when
/// one group reaches that end from the first mode.
fn whole_pairs(omega: &[f64], want: usize, all: bool) -> Option<usize> {
    let apart = |i: usize| match (omega.get(i.wrapping_sub(1)), omega.get(i)) {
        (Some(a), Some(b)) => b - a > ROUND * b,
        _ => all,
    };
    let want = want.min(omega.len());
    // Where the first modes are all one group (the first pair, asked for one mode), it is taken
    // whole.
    (1..=want).rev().find(|i| apart(*i)).or_else(|| (want + 1..=omega.len()).find(|i| apart(*i)))
}

/// The modes' angular frequencies, a free body's rigid ones at 0 (`shift` is 0 for a supported one).
fn angular(freq: &FrequencyResult, shift: f64) -> Vec<f64> {
    freq.modes.iter().map(|m| if m.eigenvalue <= RIGID * shift.abs() { 0.0 } else { m.eigenvalue.sqrt() }).collect()
}

fn validate(input: &RotorInput) -> Result<Vec3> {
    let bad = |what: String| Err(Error::Invalid(what));
    let finite = |x: &[f64]| x.iter().all(|v| v.is_finite());
    let Some(axis) = unit(input.direction).filter(|_| finite(&input.direction) && finite(&input.point)) else {
        return bad("the axis of rotation needs a finite point and a finite direction that is not zero".into());
    };
    if !(1..=MAX_SPEEDS).contains(&input.speeds.len()) {
        return bad(format!("give 1 to {MAX_SPEEDS} speeds, got {}", input.speeds.len()));
    }
    let rising = input.speeds.iter().zip(input.speeds.iter().skip(1)).all(|(a, b)| b > a);
    if !finite(&input.speeds) || input.speeds.iter().any(|s| *s < 0.0) || !rising {
        return bad("the speeds must be finite, 0 or more and rising; the axis's direction says which way the shaft turns".into());
    }
    if !(1..=MAX_BASIS).contains(&input.modes) {
        return bad(format!("ask for 1 to {MAX_BASIS} modes, got {}", input.modes));
    }
    if let Some(b) = input.basis
        && !(input.modes..=MAX_BASIS).contains(&b)
    {
        return bad(format!("the reduction takes from as many modes as are asked for ({}) to {MAX_BASIS}, got {b}", input.modes));
    }
    if input.orders.len() > MAX_ORDERS || input.orders.iter().any(|o| !(o.is_finite() && *o > 0.0)) {
        return bad(format!("give up to {MAX_ORDERS} orders, each above 0"));
    }
    if input.nodes.len() > MAX_ORBIT_NODES {
        return bad(format!("give up to {MAX_ORBIT_NODES} nodes, got {}", input.nodes.len()));
    }
    if let Some([from, to]) = input.operating
        && !(from.is_finite() && to.is_finite() && from >= 0.0 && to >= from && to > 0.0)
    {
        return bad("the operating range must rise from a speed of 0 or more".into());
    }
    Ok(axis)
}

/// The whirl modes of a rotating shaft over `input.speeds`, on the supports of a frequency step
/// (the step named `step`, or the model's only one).
pub fn solve_rotor(model: &Model, step: Option<&str>, input: &RotorInput, limits: &Limits) -> Result<RotorResult> {
    let axis = validate(input)?;
    // Each point of a curve keeps a frequency, a damping ratio and two axes per orbit.
    let kept_per_point = input.nodes.len().saturating_mul(2).saturating_add(2);
    let points = input.speeds.len().saturating_mul(MAX_BASIS.min(2 * input.modes)).saturating_mul(kept_per_point);
    if points > limits.max_result_values {
        return Err(Error::Limit(format!(
            "the curves and the orbits of {} nodes at {} speeds keep up to {points} values; the limit is {} (max_result_values)",
            input.nodes.len(),
            input.speeds.len(),
            limits.max_result_values
        )));
    }
    let resolved = model.resolve()?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    if mesh.theory.is_some() {
        return Err(Error::NotSupported("a rotating shaft in a 2D model: it bends in two planes, so the model must be 3D".into()));
    }
    let wanted = input.basis.unwrap_or((BASIS_PER_MODE * input.modes).clamp(LEAST_BASIS, MAX_BASIS));
    // One more, to see whether the last pair is whole.
    let count = u32::try_from(wanted + 1).unwrap_or(u32::MAX);
    let options = FrequencyOptions { mass: MassKind::Consistent, shift: None };
    let (freq, shift) = natural_modes(model, step, &options, Some(count), limits)?;
    let mut warnings = freq.warnings.clone();
    let omega = angular(&freq, shift);
    if omega.is_empty() {
        return Err(Error::NotConverged("the model has no mode at rest to reduce to".into()));
    }
    let all = omega.len() <= wanted;
    let n = whole_pairs(&omega, wanted, all).ok_or_else(|| {
        Error::Invalid(format!(
            "the first {} modes at rest have one frequency and may be more (a free rotor has six rigid ones): give a larger `basis`",
            omega.len()
        ))
    })?;
    let compared = whole_pairs(&omega, (2 * n).div_ceil(3), all).unwrap_or(n);
    let shapes = Shapes { freq: &freq, mesh: &mesh, n };
    let rotor = rotor(&resolved, &shapes, input, axis, &mut warnings)?;
    if rotor.polar_inertia == 0.0 {
        warnings.push("the rotor has no polar moment of inertia, so the speed changes nothing: give its disks an inertia".into());
    }
    let nodes = input
        .nodes
        .iter()
        .map(|l| mesh.layout.slot(*l).map(|s| (*l, s)).ok_or_else(|| Error::Invalid(format!("node {l} is not in the analysed mesh"))))
        .collect::<Result<Vec<_>>>()?;
    let reduced = Reduced { total: n, omega, damping: damping(&shapes, &rotor, &mut warnings)?, gyroscopic: rotor.gyroscopic.clone() };
    let analysis = Analysis { shapes, rotor, reduced, axis, nodes };

    fieldcraft_model::progress::stage("Speed", Some(input.speeds.len() as f64), "");
    // Each curve's root at every speed so far.
    let mut curves: Vec<Vec<Option<Root>>> = Vec::new();
    let mut noises = Vec::with_capacity(input.speeds.len());
    let mut coarse: Vec<Vec<f64>> = Vec::with_capacity(input.speeds.len());
    let mut wanted_curves = BTreeSet::new();
    let mut diverging = None;
    for (at, &speed) in input.speeds.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let Spectrum { roots, noise, diverges } = analysis.reduced.spectrum(n, speed)?;
        if diverges && diverging.is_none() {
            diverging = Some(speed);
        }
        noises.push(noise);
        coarse.push(if compared < n { analysis.reduced.spectrum(compared, speed)?.roots.iter().map(|r| r.s.im).collect() } else { Vec::new() });
        // Pair the curves' last shapes with this speed's, the most alike first.
        let mut pairs: Vec<(f64, usize, usize)> = curves
            .iter()
            .enumerate()
            .filter_map(|(c, curve)| curve.iter().rev().flatten().next().map(|last| (c, last)))
            .flat_map(|(c, last)| roots.iter().enumerate().map(move |(r, root)| (likeness(last, root), c, r)))
            .collect();
        pairs.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut taken: Vec<Option<usize>> = vec![None; roots.len()];
        let mut continued = BTreeSet::new();
        for (_, c, r) in pairs {
            if let Some(slot) = taken.get_mut(r)
                && slot.is_none()
                && continued.insert(c)
            {
                *slot = Some(c);
            }
        }
        for curve in &mut curves {
            curve.push(None);
        }
        for (rank, (root, curve)) in roots.into_iter().zip(taken).enumerate() {
            let c = curve.unwrap_or_else(|| {
                curves.push(vec![None; at + 1]);
                curves.len() - 1
            });
            if rank < input.modes {
                wanted_curves.insert(c);
            }
            if let Some(last) = curves.get_mut(c).and_then(|v| v.last_mut()) {
                *last = Some(root);
            }
        }
    }
    let kept: Vec<Vec<Option<Root>>> = curves.into_iter().enumerate().filter(|(c, _)| wanted_curves.contains(c)).map(|(_, v)| v).collect();

    let mut critical = Vec::new();
    let mut unsearched = false;
    for (index, curve) in kept.iter().enumerate() {
        for order in &input.orders {
            let gap = |speed: f64, root: &Root| root.s.im - order * speed;
            let mut found = |speed: f64, root: &Root| {
                let margin = input.operating.map(|[low, high]| {
                    if speed < low {
                        (low - speed) / low
                    } else if speed > high {
                        (speed - high) / high
                    } else {
                        0.0
                    }
                });
                let frequency = root.s.im / std::f64::consts::TAU;
                critical.push(CriticalSpeed { order: *order, curve: index, speed, frequency, whirl: analysis.whirl(root), margin });
            };
            // A first speed that is itself a root closes no interval.
            if let (Some(&speed), Some(Some(root))) = (input.speeds.first(), curve.first())
                && speed > 0.0
                && gap(speed, root) == 0.0
            {
                found(speed, root);
            }
            for ((from, a), (to, b)) in input.speeds.iter().zip(curve).zip(input.speeds.iter().zip(curve).skip(1)) {
                let (Some(a), Some(b)) = (a, b) else {
                    unsearched |= a.is_some() != b.is_some();
                    continue;
                };
                let (f, g) = (gap(*from, a), gap(*to, b));
                // An end that is a root itself belongs to the interval it closes.
                if f == 0.0 || (f > 0.0) == (g > 0.0) && g != 0.0 {
                    continue;
                }
                let (speed, root) = analysis.crossing(*order, [(*from, a), (*to, b)])?;
                found(speed, &root);
            }
        }
    }
    if unsearched {
        warnings.push(
            "a mode starts or stops oscillating between two of the speeds, where critical speeds are not looked for: give more speeds to close in on it"
                .into(),
        );
    }
    critical.sort_by(|a, b| a.speed.total_cmp(&b.speed).then(a.order.total_cmp(&b.order)).then(a.curve.cmp(&b.curve)));

    let mut basis_change = 0.0_f64;
    let mut unmatched = false;
    for curve in &kept {
        for (root, others) in curve.iter().zip(&coarse) {
            unmatched |= root.is_some() && compared < n && others.is_empty();
            if let Some(root) = root
                && !others.is_empty()
            {
                let nearest = others.iter().map(|w| (w - root.s.im).abs()).fold(f64::INFINITY, f64::min);
                basis_change = basis_change.max(nearest / root.s.im);
            }
        }
    }
    if unmatched {
        warnings.push(
            "at some speeds the smaller reduction keeps no oscillating mode to compare with, so the reduction's error is not fully estimated".into(),
        );
    }
    if compared == n {
        warnings.push(format!("the reduction holds all {n} modes it could be given, so its error is not estimated"));
    }
    if diverging.is_some() {
        warnings.push("a motion grows without oscillating: the rotor is unstable".into());
    }
    let curves = kept
        .iter()
        .map(|curve| RotorCurve {
            points: curve
                .iter()
                .zip(&input.speeds)
                .zip(&noises)
                .map(|((root, speed), noise)| root.as_ref().map(|r| analysis.point(r, *speed, *noise)))
                .collect(),
        })
        .collect();
    Ok(RotorResult {
        step: freq.step.clone(),
        speeds: input.speeds.clone(),
        curves,
        critical,
        polar_inertia: analysis.rotor.polar_inertia,
        basis: n,
        compared_basis: compared,
        basis_change,
        diverges_at: diverging,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pair is never parted, and the end of the modes found parts one only when there are no more.
    #[test]
    fn a_group_of_equal_modes_is_taken_whole() {
        let pairs = [1.0, 1.0, 2.0, 2.0, 3.0];
        assert_eq!([1, 2, 3, 4].map(|want| whole_pairs(&pairs, want, false)), [Some(2), Some(2), Some(2), Some(4)]);
        assert_eq!((whole_pairs(&pairs, 9, false), whole_pairs(&pairs, 9, true)), (Some(4), Some(5)));
        // Two of a free rotor's six rigid modes.
        assert_eq!((whole_pairs(&[0.0; 2], 1, false), whole_pairs(&[0.0; 6], 6, true)), (None, Some(6)));
    }
}
