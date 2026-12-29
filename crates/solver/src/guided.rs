//! Guided waves of layered plates, pipes and rods: dispersion curves by semi-analytical finite
//! elements.
//!
//! A flat plate of perfectly bonded layers, unbounded in its plane and free on both faces, carries
//! waves u = U(z) e^{i(kx − ωt)} along x. Only the thickness is discretised, the wave along x being
//! exact: the semi-analytical finite element method (T. Hayashi, W.-J. Song, J. L. Rose, *Guided
//! wave dispersion curves for a bar with an arbitrary cross-section, a rod and rail example*,
//! Ultrasonics 41(3):175–183, 2003; I. Bartoli, A. Marzani, F. Lanza di Scalea, E. Viola,
//! *Modeling wave propagation in damped waveguides of arbitrary cross-section*, Journal of Sound
//! and Vibration 295(3–5):685–707, 2006).
//!
//! **Real form.** With u_z = i w and real u_x, u_y, w the strains of each of the sets
//! {xx, yy, zz, xy} and {xz, yz} share one phase:
//! ε_xx = k u_x, ε_zz = w′, γ_xy = k u_y (all times i) and γ_xz = u_x′ − k w, γ_yz = u_y′.
//! Layers whose material axis 3 is the normal couple neither set with the other, so the virtual
//! work gives a real symmetric eigenproblem K(k) U = ω² M U at each wavenumber k.
//!
//! **Elements.** Fourth-degree elements on the Gauss–Lobatto–Legendre points, integrated at the
//! same points (A. T. Patera, *A spectral element method for fluid dynamics: laminar flow in a
//! channel expansion*, Journal of Computational Physics 54(3):468–488, 1984; for guided waves,
//! H. Gravenkamp, C. Song, J. Prager, *A numerical approach for the computation of dispersion
//! relations for plate structures using the Scaled Boundary Finite Element Method*, Journal of
//! Sound and Vibration 331(11):2543–2557, 2012). The mass matrix is diagonal, so the problem is a
//! standard dense one ([`crate::eigen::symmetric_eigen`]). The elements are halved until doing so
//! again moves no frequency by more than [`TOLERANCE`] of the highest asked for. This is looked at where the
//! sweep starts, halfway along it, and where the slowest branch of each family leaves it, for the
//! branches that are in the range asked for there; the points between are taken to be as good.
//!
//! **Group velocity.** From the mode itself: c_g = dω/dk = Uᵀ(dK/dk)U / (2ω UᵀMU). Both ω² and
//! its slope are taken from the strain energy of the mode, which keeps the digits of slow bending
//! waves that the eigenvalue of a stiff mesh loses. Modes too close for the eigensolver to tell apart are first
//! separated by their energies (the Rayleigh–Ritz step, B. N. Parlett, *The Symmetric Eigenvalue Problem*, SIAM 1998,
//! §11.3), and waves of one frequency, such as two that share a cutoff, by their slopes: those are the eigenvalues of dK/dk
//! on the shared modes (P. Lancaster, *On eigenvalues of matrices dependent on a parameter*, Numerische Mathematik
//! 6:377–387, 1964).
//!
//! **Families.** Without coupling between in-plane shear and the other strains (C₁₆ = C₂₆ = C₃₆ =
//! C₄₅ = 0) the shear-horizontal waves (u_y) are apart from the Lamb waves (u_x, u_z). A layup that
//! mirrors about its midplane is solved on its upper half, once with the midplane conditions of the
//! symmetric waves (w = 0) and once with those of the antisymmetric ones (u_x = u_y = 0). So each
//! branch is one eigenvalue index of its family, and no branch has to be traced through a crossing
//! with one of another family.
//!
//! **Pipes and rods.** With x along the pipe, y round it and z out along the radius r, a wave is
//! u = U(r) e^{i(kx + nθ − ωt)}, n whole waves to the circumference (D. C. Gazis, *Three-dimensional
//! investigation of the propagation of waves in hollow circular cylinders*, Journal of the Acoustical
//! Society of America 31(5):568–578, 1959). With u_r = i w again, the curvature adds
//! ε_θθ = (n u_θ + w)/r, n u_x/r to γ_xθ and −(u_θ + n w)/r to γ_θr, in the same phases, so the problem
//! stays real and symmetric, its integrals over r dr. The families are the orders n, each named by its
//! number from 1 as M. G. Silk and K. F. Bainton have it (*The propagation in metal tubing of ultrasonic
//! wave modes equivalent to Lamb waves*, Ultrasonics 17(1):11–19, 1979): for n = 0 the torsional waves
//! T(0,m) and the longitudinal L(0,m), which are apart without coupling to the shear γ_xθ, and else the
//! flexural F(n,m). A wrap that couples them tells a wave winding one way from one winding the other,
//! −n.
//!
//! **The axis of a rod.** The element that starts there takes the Gauss–Lobatto points for the weight
//! r, which has one on the axis with a share of the volume (C. Bernardi, M. Dauge, Y. Maday, *Spectral
//! Methods for Axisymmetric Domains*, Gauthier-Villars 1999). A displacement has one value there
//! whatever the angle, which leaves u_x alone for n = 0, one motion across, u_θ = −n w, for n = ±1 and
//! nothing else, and a quotient by r is the derivative.

use fieldcraft_fem::material::Elasticity;
use fieldcraft_model::progress;

use crate::eigen::symmetric_eigen;
use crate::{Error, Result};

/// Layers of a plate or a pipe.
pub const MAX_LAYERS: usize = 64;
/// Wavenumbers of a sweep.
pub const MAX_POINTS: usize = 400;
/// Branches returned.
pub const MAX_BRANCHES: usize = 200;
/// The thinnest layer, over the plate's thickness.
pub const THINNEST_LAYER: f64 = 1e-4;
/// The mesh is fine enough when halving its elements moves no frequency by more than this part of
/// the highest frequency asked for, where it is looked at (the module docs).
pub const TOLERANCE: f64 = 1e-6; // unit-factors: a relative tolerance
/// Waves round the circumference of a pipe.
pub const MAX_ORDER: u32 = 50;
/// The largest bore of a pipe, over its wall's thickness.
pub const LARGEST_BORE: f64 = 1e4;
/// Differences below this part are round-off.
const ROUND_OFF: f64 = 1e-12; // unit-factors: a relative tolerance
/// Two ω² this part apart are of one frequency: twice what the mesh leaves of either.
const ONE_FREQUENCY: f64 = 4.0 * TOLERANCE;
/// Unknowns of one family on the finer mesh of the check.
const MAX_UNKNOWNS: usize = 1600;
/// Doublings of the wavenumber when looking for the end of the sweep.
const MAX_DOUBLINGS: usize = 60;
const BISECTIONS: usize = 8;
/// Wavenumbers of a sweep looked at for the last one at which a family has a wave within the range.
const LOOKS: u32 = 32;
/// Wavenumbers looked at past the end of the sweep of a pipe whose wall is stiffer one way than another, for a wave that
/// comes back into the range.
const LOOKS_PAST: u32 = 64;
const ROOT_ITERATIONS: usize = 60;
const ROOT_TOLERANCE: f64 = 1e-10;

/// Nodes of an element.
const N: usize = 5;

/// One layer: its elasticity in the wave's axes (x along the wave, z the normal, see [`rotated`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GuidedLayer {
    pub elasticity: Elasticity,
    pub density: f64,
    pub thickness: f64,
}

/// A round section.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GuidedPipe {
    /// The bore's radius (m); 0 for a rod.
    pub inner_radius: f64,
    /// The most waves round the circumference, at most [`MAX_ORDER`].
    pub max_order: u32,
}

#[derive(Clone, Debug)]
pub struct GuidedInput {
    /// From the bottom face to the top one, or from the inside of a pipe out, y then round it and z
    /// along the radius.
    pub layers: Vec<GuidedLayer>,
    /// A pipe, or a rod, instead of a plate.
    pub pipe: Option<GuidedPipe>,
    /// The highest frequency of the curves (Hz).
    pub max_frequency: f64,
    /// Steps of the wavenumber, from zero to the largest one a wave has at `max_frequency`.
    pub points: usize,
    /// The most branches returned, those of the lowest cut-off frequencies.
    pub max_branches: usize,
    /// A frequency (Hz) to list every wave of.
    pub frequency: Option<f64>,
}

/// One wave of a branch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GuidedPoint {
    /// 2π over the wavelength (rad/m).
    pub wavenumber: f64,
    pub frequency: f64,
    /// ω/k; none at zero wavenumber.
    pub phase_velocity: Option<f64>,
    /// dω/dk; negative for a backward wave. None at zero frequency.
    pub group_velocity: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct GuidedBranch {
    /// `S0`, `A1`, `SH2`; `L0` for the in-plane waves of a layup that does not mirror about its
    /// midplane and `M0` when shear-horizontal motion couples too. In a pipe `T(0,1)`, `L(0,1)`,
    /// `F(1,1)`; `M(0,1)` and `F(-1,1)` when its wraps couple.
    pub name: String,
    /// The frequency at zero wavenumber (Hz); it may lie above the highest one asked for, when the
    /// branch first falls.
    pub cutoff: f64,
    /// The waves at the sweep's wavenumbers, up to the highest frequency, and those at it.
    pub points: Vec<GuidedPoint>,
}

#[derive(Clone, Debug)]
pub struct GuidedResult {
    pub thickness: f64,
    /// Whether the layup mirrors about its midplane; not of a pipe, whose wall never does.
    pub symmetric: bool,
    /// Whether shear-horizontal motion couples with the rest, or a pipe's torsion.
    pub coupled: bool,
    /// Whether waves with more round the circumference than asked for reach below the highest
    /// frequency.
    pub more_orders: bool,
    pub max_wavenumber: f64,
    /// Elements over the thickness modelled (half the plate's when it is symmetric).
    pub elements: usize,
    /// The largest change of a frequency when every element was halved, over the highest frequency: of
    /// those looked at (the module docs), not a bound on every point of the curves.
    pub mesh_change: f64,
    /// Branches with a wave up to the highest frequency, before `max_branches`.
    pub branches_found: usize,
    /// By cut-off frequency.
    pub branches: Vec<GuidedBranch>,
    /// The waves at [`GuidedInput::frequency`], from the shortest wavelength, by branch name.
    pub at_frequency: Vec<(String, GuidedPoint)>,
}

/// The elasticity, in axes x, y, z, of a material whose axis 1 lies at `angle` (radians) from x
/// towards y and whose axis 3 is z: D = Tᵀ D′ T with T the transformation of the engineering
/// strains (R. M. Jones, *Mechanics of Composite Materials*, 2nd ed., Taylor & Francis 1999, §2.6).
pub fn rotated(d: &Elasticity, angle: f64) -> Elasticity {
    let (s, c) = (libm::sin(angle), libm::cos(angle));
    let t: Elasticity = [
        [c * c, s * s, 0.0, c * s, 0.0, 0.0],
        [s * s, c * c, 0.0, -c * s, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [-2.0 * c * s, 2.0 * c * s, 0.0, c * c - s * s, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, c, s],
        [0.0, 0.0, 0.0, 0.0, -s, c],
    ];
    let mut out = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in i..6 {
            let mut sum = 0.0;
            for a in 0..6 {
                for b in 0..6 {
                    sum += t[a][i] * d[a][b] * t[b][j];
                }
            }
            out[i][j] = sum;
            out[j][i] = sum;
        }
    }
    // A coupling that is round-off of a quarter turn or of an isotropic material is none.
    let largest = out.iter().flatten().fold(0.0, |m: f64, c| m.max(c.abs()));
    for (i, j) in [(0, 3), (1, 3), (2, 3), (4, 5)] {
        if out[i][j].abs() <= ROUND_OFF * largest {
            out[i][j] = 0.0;
            out[j][i] = 0.0;
        }
    }
    out
}

/// The points, weights and derivatives of the element: `slope[q][a]` = N_a′(ξ_q).
struct Rule {
    at: [f64; N],
    weight: [f64; N],
    slope: [[f64; N]; N],
}

/// The points for ∫ f dξ, and those for ∫ f (1 + ξ) dξ of the element at a rod's axis.
struct Rules {
    line: Rule,
    axis: Rule,
}

impl Rules {
    fn new() -> Rules {
        let inner = (3.0_f64 / 7.0).sqrt();
        let line = Rule::new([-1.0, -inner, 0.0, inner, 1.0], [0.1, 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0, 0.1]);
        // The ends and the roots of ξ³ − ξ²/3 − ξ/3 + 1/21, the cubic at right angles to every
        // quadratic under (1 − ξ)(1 + ξ)², with the weights that make every quartic exact.
        let axis = Rule::new(
            [-1.0, -0.5077876295583149, 0.13230082077732322, 0.708820142114325, 1.0],
            [1.0 / 75.0, 0.28965669456116333, 0.7360043694816327, 0.794338935957204, 1.0 / 6.0],
        );
        Rules { line, axis }
    }

    fn of(&self, element: &Element) -> &Rule {
        if element.on_axis() { &self.axis } else { &self.line }
    }
}

impl Rule {
    fn new(at: [f64; N], weight: [f64; N]) -> Rule {
        // The barycentric form of the differentiation matrix (J.-P. Berrut, L. N. Trefethen,
        // Barycentric Lagrange Interpolation, SIAM Review 46(3):501–517, 2004, §9.3).
        let mut bary = [1.0; N];
        for a in 0..N {
            for b in 0..N {
                if a != b {
                    bary[a] /= at[a] - at[b];
                }
            }
        }
        let mut slope = [[0.0; N]; N];
        for q in 0..N {
            let mut sum = 0.0;
            for a in 0..N {
                if a != q {
                    slope[q][a] = bary[a] / bary[q] / (at[q] - at[a]);
                    sum += slope[q][a];
                }
            }
            slope[q][q] = -sum;
        }
        Rule { at, weight, slope }
    }
}

/// What a family holds at the lower end of the thickness modelled.
#[derive(Clone, Copy, PartialEq)]
enum Lower {
    Free,
    /// The midplane of the symmetric waves: w = 0.
    Symmetric,
    /// The midplane of the antisymmetric waves: u_x = u_y = 0.
    Antisymmetric,
}

/// The waves of some components of (u_x, u_y, w) under one condition at the lower end.
#[derive(Clone, Copy)]
struct Family {
    components: [bool; 3],
    lower: Lower,
    /// Waves round the circumference of a pipe.
    order: Option<i32>,
    /// Whether the lower end is the axis of a rod.
    axis: bool,
}

impl Family {
    fn name(&self, index: usize) -> String {
        if let Some(n) = self.order {
            let kind = match (n, self.components) {
                (0, [false, true, false]) => "T",
                (0, [_, false, _]) => "L",
                (0, _) => "M",
                _ => "F",
            };
            return format!("{kind}({n},{})", index + 1);
        }
        match (self.components, self.lower) {
            ([false, true, false], Lower::Free) => format!("SH{index}"),
            ([false, true, false], Lower::Symmetric) => format!("SH{}", 2 * index),
            ([false, true, false], Lower::Antisymmetric) => format!("SH{}", 2 * index + 1),
            (_, Lower::Symmetric) => format!("S{index}"),
            (_, Lower::Antisymmetric) => format!("A{index}"),
            ([_, true, _], Lower::Free) => format!("M{index}"),
            (_, Lower::Free) => format!("L{index}"),
        }
    }

    fn has(&self, node: usize, component: usize) -> bool {
        if node == 0 && self.axis {
            // The axial motion of no waves round, and the radial one of one, which the
            // circumferential follows.
            let free = match self.order.map(i32::abs) {
                Some(0) => component == 0,
                Some(1) => component == 2,
                _ => false,
            };
            return self.components[component] && free;
        }
        let held = node == 0
            && match self.lower {
                Lower::Free => false,
                Lower::Symmetric => component == 2,
                Lower::Antisymmetric => component != 2,
            };
        self.components[component] && !held
    }

    /// The number of each (node, component) and what of that unknown it is, and how many there are.
    fn numbering(&self, nodes: usize) -> (Vec<[Option<(usize, f64)>; 3]>, usize) {
        let mut count = 0;
        let mut map: Vec<[Option<(usize, f64)>; 3]> = (0..nodes)
            .map(|node| {
                std::array::from_fn(|c| {
                    self.has(node, c).then(|| {
                        count += 1;
                        (count - 1, 1.0)
                    })
                })
            })
            .collect();
        if let (true, Some(n @ (1 | -1)), Some(first)) = (self.axis, self.order, map.first_mut()) {
            first[1] = first[2].map(|(i, _)| (i, -f64::from(n)));
        }
        (map, count)
    }

    fn unknowns(&self, elements: usize) -> usize {
        self.numbering(elements * (N - 1) + 1).1
    }
}

/// An element: its layer's elasticity and density, half its length, and the radius of its lower end
/// in a pipe.
#[derive(Clone, Copy)]
struct Element {
    elasticity: Elasticity,
    density: f64,
    half: f64,
    radius: Option<f64>,
}

impl Element {
    fn on_axis(&self) -> bool {
        self.radius == Some(0.0)
    }

    /// The share of the section of its point `q`: a length, or a length times the radius.
    fn share(&self, rule: &Rule, q: usize) -> f64 {
        match self.radius {
            None => rule.weight[q] * self.half,
            // r = half (1 + ξ), which the rule's weights have.
            Some(_) if self.on_axis() => rule.weight[q] * self.half * self.half,
            Some(r) => rule.weight[q] * self.half * (r + self.half * (1.0 + rule.at[q])),
        }
    }
}

/// The strains of an element's unknowns at a point: strain, node, component.
type Strains = [[[f64; 3]; N]; 6];

/// A wave in the scaled units: ω² and dω²/dk.
#[derive(Clone, Copy)]
struct Wave {
    square: f64,
    slope: f64,
}

impl Wave {
    fn omega(&self) -> f64 {
        self.square.max(0.0).sqrt()
    }

    /// dω/dk.
    fn group(&self) -> Option<f64> {
        let omega = self.omega();
        (omega > 0.0).then(|| self.slope / (2.0 * omega))
    }
}

/// The strains (xx, yy, zz, xy, xz, yz) of each unknown of an element at its point `q`, for `n` waves
/// round a pipe: `m[i][a][c]`.
fn strains(rule: &Rule, element: &Element, k: f64, n: f64, q: usize) -> Strains {
    let mut b = [[[0.0; 3]; N]; 6];
    for a in 0..N {
        let slope = rule.slope[q][a] / element.half;
        b[2][a][2] = slope;
        b[4][a][0] = slope;
        b[5][a][1] = slope;
    }
    b[0][q][0] = k;
    b[3][q][1] = k;
    b[4][q][2] = -k;
    let Some(start) = element.radius else { return b };
    let r = start + element.half * (1.0 + rule.at[q]);
    if r > 0.0 {
        b[1][q][1] = n / r;
        b[1][q][2] = 1.0 / r;
        b[3][q][0] = n / r;
        b[5][q][1] -= 1.0 / r;
        b[5][q][2] = -n / r;
    } else {
        // On the axis n u_θ + w, n u_x and u_θ + n w are zero, and over r their derivatives.
        for a in 0..N {
            let slope = rule.slope[q][a] / element.half;
            b[1][a][1] = n * slope;
            b[1][a][2] = slope;
            b[3][a][0] = n * slope;
            b[5][a][1] = 0.0;
            b[5][a][2] = -n * slope;
        }
    }
    b
}

/// `f(i)` for `i` below `count` on the threads, stopping when the run is cancelled.
fn each<T: Send>(count: usize, f: impl Fn(usize) -> Result<T> + Sync + Send) -> Result<Vec<T>> {
    let run = progress::current();
    let all = fieldcraft_parallel::map(count, |i| {
        if let Some(run) = &run {
            run.check()?;
        }
        f(i)
    });
    all.into_iter().collect()
}

/// Every wave of `family` at wavenumber `k`, from the slowest.
fn waves(rules: &Rules, elements: &[Element], family: Family, k: f64) -> Result<Vec<Wave>> {
    let order = f64::from(family.order.unwrap_or(0));
    let nodes = elements.len() * (N - 1) + 1;
    let (map, n) = family.numbering(nodes);
    let number = |node: usize, c: usize| map.get(node).and_then(|m| m[c]);
    let mut mass = vec![0.0; n];
    let mut stiffness = vec![0.0; n * n];
    let mut points: Vec<(f64, Strains)> = Vec::with_capacity(elements.len() * N);
    for (e, element) in elements.iter().enumerate() {
        let first = e * (N - 1);
        let rule = rules.of(element);
        for q in 0..N {
            let weight = element.share(rule, q);
            let b = strains(rule, element, k, order, q);
            points.push((weight, b));
            for c in 0..3 {
                if let Some((i, part)) = number(first + q, c) {
                    mass[i] += weight * element.density * part * part;
                }
            }
            for a in 0..N {
                for c in 0..3 {
                    let Some((row, part)) = number(first + a, c) else { continue };
                    let stress: [f64; 6] = std::array::from_fn(|i| (0..6).map(|j| element.elasticity[i][j] * b[j][a][c]).sum::<f64>());
                    for a2 in 0..N {
                        for c2 in 0..3 {
                            let Some((column, part2)) = number(first + a2, c2) else { continue };
                            let work: f64 = (0..6).map(|i| stress[i] * b[i][a2][c2]).sum();
                            stiffness[row * n + column] += weight * part * part2 * work;
                        }
                    }
                }
            }
        }
    }
    let scale: Vec<f64> = mass.iter().map(|m| 1.0 / m.sqrt()).collect();
    for (row, si) in stiffness.chunks_exact_mut(n.max(1)).zip(&scale) {
        for (entry, sj) in row.iter_mut().zip(&scale) {
            *entry *= si * sj;
        }
    }
    // The two halves of a product differ by round-off: the solver reads a symmetric matrix.
    for i in 0..n {
        for j in 0..i {
            let mean = 0.5 * (stiffness[i * n + j] + stiffness[j * n + i]);
            stiffness[i * n + j] = mean;
            stiffness[j * n + i] = mean;
        }
    }
    let (values, vectors) = symmetric_eigen(&stiffness, n)?;
    let shape = |node: usize, c: usize, mode: usize| number(node, c).map_or(0.0, |(i, part)| part * vectors[i * n + mode] * scale[i]);
    told_apart(&values, |mode| {
        let mut out = Vec::with_capacity(points.len());
        for (e, (element, points)) in elements.iter().zip(points.as_chunks::<N>().0).enumerate() {
            let first = e * (N - 1);
            let u: [[f64; 3]; N] = std::array::from_fn(|a| std::array::from_fn(|c| shape(first + a, c, mode)));
            for ((weight, b), [x, y, w]) in points.iter().zip(u) {
                let strain: [f64; 6] =
                    std::array::from_fn(|i| b[i].iter().zip(&u).map(|(b, u)| b[0] * u[0] + b[1] * u[1] + b[2] * u[2]).sum::<f64>());
                let stress = std::array::from_fn(|i| weight * (0..6).map(|j| element.elasticity[i][j] * strain[j]).sum::<f64>());
                out.push(Strained { stress, strain, change: [x, 0.0, 0.0, y, -w, 0.0] });
            }
        }
        out
    })
}

/// A mode at a point of the mesh.
struct Strained {
    /// Times the point's share of the volume.
    stress: [f64; 6],
    strain: [f64; 6],
    /// The derivative of the strain with k at a fixed shape.
    change: [f64; 6],
}

/// The waves of the modes `strained` of the ascending eigenvalues `values`: ω² is twice the strain energy of the shape and its
/// slope the derivative with k. Modes the eigenvalues do not tell apart are separated first, by their energies and then, those
/// of one frequency to the mesh's tolerance, by their slopes, the lower one below as it is at the next larger k.
fn told_apart(values: &[f64], strained: impl Fn(usize) -> Vec<Strained>) -> Result<Vec<Wave>> {
    let dot = |a: &[f64; 6], b: &[f64; 6]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let round_off = ROUND_OFF * values.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    let mut out = Vec::with_capacity(values.len());
    while let Some(first) = values.get(out.len()..).filter(|left| !left.is_empty()) {
        let close = first.windows(2).take_while(|v| v[1] - v[0] <= round_off + ONE_FREQUENCY * v[1].abs()).count();
        let modes: Vec<Vec<Strained>> = (0..=close).map(|i| strained(out.len() + i)).collect();
        let m = modes.len();
        // Twice the work of one mode's stress on another's strain, and its derivative.
        let (mut energy, mut slope) = (vec![0.0; m * m], vec![0.0; m * m]);
        for (i, a) in modes.iter().enumerate() {
            for (j, b) in modes.iter().enumerate() {
                energy[i * m + j] = a.iter().zip(b).map(|(a, b)| dot(&a.stress, &b.strain)).sum();
                slope[i * m + j] = a.iter().zip(b).map(|(a, b)| dot(&a.stress, &b.change) + dot(&b.stress, &a.change)).sum();
            }
        }
        if m == 1 {
            out.push(Wave { square: energy[0], slope: slope[0] });
            continue;
        }
        let (squares, turn) = symmetric_eigen(&mean_of_halves(energy, m), m)?;
        let slope = mean_of_halves(turned(&slope, &turn, m), m);
        let mut from = 0;
        while from < m {
            let same = squares[from..].windows(2).take_while(|v| v[1] - v[0] <= ONE_FREQUENCY * v[1].abs()).count() + 1;
            let block: Vec<f64> = (0..same * same).map(|at| slope[(from + at / same) * m + from + at % same]).collect();
            let slopes = if same == 1 { block } else { symmetric_eigen(&block, same)?.0 };
            out.extend(squares[from..].iter().zip(slopes).map(|(square, slope)| Wave { square: *square, slope }));
            from += same;
        }
    }
    Ok(out)
}

/// A symmetric matrix of `m` rows whose two halves differ by round-off.
fn mean_of_halves(a: Vec<f64>, m: usize) -> Vec<f64> {
    (0..m * m).map(|at| 0.5 * (a[at] + a[(at % m) * m + at / m])).collect()
}

/// Tᵀ A T of square matrices of `m` rows.
fn turned(a: &[f64], t: &[f64], m: usize) -> Vec<f64> {
    let entry = |i: usize, j: usize| (0..m * m).map(|at| t[(at / m) * m + i] * a[at] * t[(at % m) * m + j]).sum::<f64>();
    (0..m * m).map(|at| entry(at / m, at % m)).collect()
}

/// The layup in units of its thickness, its largest stiffness and its largest density.
struct Scaled {
    layers: Vec<GuidedLayer>,
    thickness: f64,
    /// The unit of velocity.
    velocity: f64,
    /// The bore's radius, in a pipe.
    radius: Option<f64>,
}

fn checked(input: &GuidedInput) -> Result<Scaled> {
    let bad = |what: String| Err(Error::Invalid(what));
    if input.layers.is_empty() || input.layers.len() > MAX_LAYERS {
        return bad(format!("a plate or a pipe has 1 to {MAX_LAYERS} layers, not {}", input.layers.len()));
    }
    if let Some(pipe) = &input.pipe {
        if !(pipe.inner_radius >= 0.0 && pipe.inner_radius.is_finite()) {
            return bad("the inner radius of a pipe must be positive, or zero for a rod".into());
        }
        if pipe.max_order > MAX_ORDER {
            return bad(format!("at most {MAX_ORDER} waves round the circumference, not {}", pipe.max_order));
        }
    }
    if !(input.max_frequency > 0.0 && input.max_frequency.is_finite()) {
        return bad("the highest frequency must be positive".into());
    }
    if let Some(f) = input.frequency
        && !(f > 0.0 && f <= input.max_frequency)
    {
        return bad("the frequency to list must be above zero and at most the highest frequency".into());
    }
    if !(2..=MAX_POINTS).contains(&input.points) {
        return bad(format!("the sweep takes 2 to {MAX_POINTS} wavenumber steps, not {}", input.points));
    }
    if !(1..=MAX_BRANCHES).contains(&input.max_branches) {
        return bad(format!("1 to {MAX_BRANCHES} branches can be returned, not {}", input.max_branches));
    }
    let (mut thickness, mut stiffness, mut density) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (i, layer) in input.layers.iter().enumerate() {
        let at = i + 1;
        if !(layer.thickness > 0.0 && layer.thickness.is_finite()) {
            return bad(format!("the thickness of layer {at} must be positive"));
        }
        if !(layer.density > 0.0 && layer.density.is_finite()) {
            return bad(format!("the density of layer {at} must be positive"));
        }
        let d = &layer.elasticity;
        if d.iter().flatten().any(|c| !c.is_finite()) || (0..6).any(|c| !(d[c][c] > 0.0)) {
            return bad(format!("the elasticity of layer {at} is not that of a stable material"));
        }
        let scale = (0..6).fold(0.0_f64, |m, c| m.max(d[c][c]));
        if (0..6).any(|a| (0..a).any(|b| (d[a][b] - d[b][a]).abs() > ROUND_OFF * scale)) {
            return bad(format!("the elasticity of layer {at} is not symmetric"));
        }
        if !positive_definite(d) {
            return bad(format!("the elasticity of layer {at} is not positive definite"));
        }
        let crossed = (0..4).any(|a| (4..6).any(|b| d[a][b] != 0.0 || d[b][a] != 0.0));
        if crossed {
            return Err(Error::NotSupported(format!("layer {at}: a material whose axis 3 is not the plate's normal, or the pipe's radius")));
        }
        thickness += layer.thickness;
        stiffness = (0..6).fold(stiffness, |m, c| m.max(d[c][c]));
        density = density.max(layer.density);
    }
    if let Some(i) = input.layers.iter().position(|l| l.thickness < THINNEST_LAYER * thickness) {
        return bad(format!("layer {} is thinner than {THINNEST_LAYER:e} of the whole", i + 1));
    }
    let radius = input.pipe.map(|p| p.inner_radius / thickness);
    if radius.is_some_and(|r| !(r <= LARGEST_BORE)) {
        return bad(format!("the pipe's bore is more than {LARGEST_BORE:e} times its wall's thickness: solve it as a plate"));
    }
    let velocity = (stiffness / density).sqrt();
    if !(thickness.is_finite() && velocity.is_finite() && velocity > 0.0) {
        return bad("the layers' sizes or properties are out of range".into());
    }
    let mut layers: Vec<GuidedLayer> = Vec::with_capacity(input.layers.len());
    for layer in &input.layers {
        let next = GuidedLayer {
            elasticity: layer.elasticity.map(|row| row.map(|c| c / stiffness)),
            density: layer.density / density,
            thickness: layer.thickness / thickness,
        };
        match layers.last_mut() {
            // Neighbours of one material are one layer.
            Some(last) if same_material(last, &next) => last.thickness += next.thickness,
            _ => layers.push(next),
        }
    }
    Ok(Scaled { layers, thickness, velocity, radius })
}

/// Whether the layup mirrors about its midplane, thicknesses to round-off.
fn mirrors(layers: &[GuidedLayer]) -> bool {
    layers
        .iter()
        .zip(layers.iter().rev())
        .all(|(a, b)| same_material(a, b) && (a.thickness - b.thickness).abs() <= ROUND_OFF * a.thickness.max(b.thickness))
}

/// Whether two layers are one material, to the round-off of the two: a third layer may be far stiffer.
fn same_material(a: &GuidedLayer, b: &GuidedLayer) -> bool {
    let entries = || a.elasticity.iter().flatten().zip(b.elasticity.iter().flatten());
    let stiffest = entries().fold(0.0, |m: f64, (x, y)| m.max(x.abs()).max(y.abs()));
    (a.density - b.density).abs() <= ROUND_OFF * a.density.max(b.density) && entries().all(|(x, y)| (x - y).abs() <= ROUND_OFF * stiffest)
}

/// Whether a symmetric matrix is positive definite, by its Cholesky factorization.
fn positive_definite(d: &[[f64; 6]; 6]) -> bool {
    let mut l = [[0.0_f64; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let s: f64 = (0..j).map(|k| l[i][k] * l[j][k]).sum();
            if i == j {
                let v = d[i][i] - s;
                if !(v > 0.0 && v.is_finite()) {
                    return false;
                }
                l[i][i] = v.sqrt();
            } else {
                l[i][j] = (d[i][j] - s) / l[j][j];
            }
        }
    }
    true
}

/// The layers above the midplane.
fn upper_half(layers: &[GuidedLayer]) -> Vec<GuidedLayer> {
    let half = layers.len() / 2;
    let mut upper = layers.get(half..).unwrap_or_default().to_vec();
    if layers.len() % 2 == 1
        && let Some(middle) = upper.first_mut()
    {
        middle.thickness *= 0.5;
    }
    upper
}

/// `counts` elements of each layer, times `refine`, from `radius` out in a pipe.
fn mesh(layers: &[GuidedLayer], radius: Option<f64>, counts: &[usize], refine: usize) -> Vec<Element> {
    let mut out = Vec::new();
    let mut inside = 0.0;
    for (layer, count) in layers.iter().zip(counts) {
        let count = count * refine;
        let half = 0.5 * layer.thickness / count as f64;
        out.extend((0..count).map(|i| Element {
            elasticity: layer.elasticity,
            density: layer.density,
            half,
            radius: radius.map(|r| r + inside + 2.0 * half * i as f64),
        }));
        inside += layer.thickness;
    }
    out
}

/// The dispersion curves of a layered plate or pipe.
pub fn solve_guided_waves(input: &GuidedInput) -> Result<GuidedResult> {
    let scaled = checked(input)?;
    let rule = Rules::new();
    // In the scaled units ω is in velocity / thickness.
    let to_omega = 2.0 * std::f64::consts::PI * scaled.thickness / scaled.velocity;
    let top = input.max_frequency * to_omega;
    if !(top.is_finite() && top > 0.0) {
        return Err(Error::Invalid("the highest frequency is out of range".into()));
    }
    let symmetric = scaled.radius.is_none() && mirrors(&scaled.layers);
    let coupled = scaled.layers.iter().any(|l| {
        let d = &l.elasticity;
        [d[0][3], d[1][3], d[2][3], d[4][5]].iter().any(|c| *c != 0.0)
    });
    let layers = if symmetric { upper_half(&scaled.layers) } else { scaled.layers.clone() };
    let motions: &[[bool; 3]] = if coupled { &[[true; 3]] } else { &[[true, false, true], [false, true, false]] };
    let lowers: &[Lower] = if symmetric { &[Lower::Symmetric, Lower::Antisymmetric] } else { &[Lower::Free] };
    let axis = scaled.radius == Some(0.0);
    let family = |components: [bool; 3], lower: Lower, order: Option<i32>| Family { components, lower, order, axis };
    // The families of `order` waves round a pipe.
    let round = |order: i32| -> Vec<Family> {
        match order {
            0 => motions.iter().map(|m| family(*m, Lower::Free, Some(0))).collect(),
            n if coupled => vec![family([true; 3], Lower::Free, Some(n)), family([true; 3], Lower::Free, Some(-n))],
            n => vec![family([true; 3], Lower::Free, Some(n))],
        }
    };
    let highest = input.pipe.map(|p| p.max_order.min(MAX_ORDER) as i32);
    let families: Vec<Family> = match highest {
        Some(highest) => (0..=highest).flat_map(round).collect(),
        None => motions.iter().flat_map(|m| lowers.iter().map(move |l| family(*m, *l, None))).collect(),
    };

    // One element per wavelength of the layer's slowest shear wave to start from.
    let mut counts = Vec::with_capacity(layers.len());
    for l in &layers {
        let shear = (3..6).fold(f64::INFINITY, |m, c| m.min(l.elasticity[c][c]));
        let wavelengths = top * l.thickness / (2.0 * std::f64::consts::PI * (shear / l.density).sqrt());
        if !(wavelengths < MAX_UNKNOWNS as f64) {
            return Err(too_fine());
        }
        counts.push((wavelengths.ceil() as usize).max(1));
    }

    // Not by `coupled`: the couplings of a cloth at 45° cancel, and its waves come back all the same.
    let past = if scaled.radius.is_some() && !layers.iter().all(one_stiffness) { Some(top / slowest_bulk(&layers)?) } else { None };
    let (elements, max_wavenumber, mesh_change) = loop {
        let total: usize = counts.iter().sum();
        if families.iter().any(|f| f.unknowns(2 * total) > MAX_UNKNOWNS) {
            return Err(too_fine());
        }
        let coarse = mesh(&layers, scaled.radius, &counts, 1);
        let end = end_of_sweep(&rule, &coarse, &families, top, past)?;
        let change = mesh_change(&rule, &coarse, &mesh(&layers, scaled.radius, &counts, 2), &families, end, top)?;
        if change <= TOLERANCE {
            break (coarse, end, change);
        }
        for c in &mut counts {
            *c *= 2;
        }
    };

    // The lowest wave of an order starts near its lowest frequency.
    let more_orders = match highest {
        Some(highest) => round(highest + 1)
            .into_iter()
            .map(|f| waves(&rule, &elements, f, 0.0))
            .collect::<Result<Vec<_>>>()?
            .iter()
            .any(|w| w.first().is_some_and(|w| w.omega() <= top)),
        None => false,
    };

    progress::stage("Dispersion curves", None, "");
    let columns = input.points + 1;
    let at = |j: usize| max_wavenumber * j as f64 / input.points as f64;
    let mut sweep: Vec<Vec<Vec<Wave>>> = Vec::with_capacity(families.len());
    for family in &families {
        sweep.push(each(columns, |j| waves(&rule, &elements, *family, at(j)))?);
    }

    let point = |k: f64, wave: Wave| GuidedPoint {
        wavenumber: k / scaled.thickness,
        // The rigid motions at zero wavenumber, to round-off.
        frequency: if k == 0.0 && wave.omega() <= TOLERANCE * top { 0.0 } else { wave.omega() / to_omega },
        phase_velocity: (k > 0.0).then(|| wave.omega() / k * scaled.velocity),
        group_velocity: wave.group().filter(|_| k > 0.0 || wave.omega() > TOLERANCE * top).map(|g| g * scaled.velocity),
    };
    let mut found: Vec<GuidedBranch> = Vec::new();
    // Where the branches cross the highest frequency, which ends their curves, and the one listed.
    let mut crossings: Vec<Crossing> = Vec::new();
    // Branches whose cutoff is the listed frequency: met at zero wavenumber, which no bracket spans.
    let mut cutoff_hits: Vec<(String, GuidedPoint)> = Vec::new();
    let listed = input.frequency.map(|f| f * to_omega);
    for (family, columns) in families.iter().zip(&sweep) {
        for index in 0..columns.first().map_or(0, Vec::len) {
            let branch: Vec<Wave> = columns.iter().filter_map(|c| c.get(index).copied()).collect();
            let points: Vec<GuidedPoint> = branch.iter().enumerate().filter(|(_, w)| w.omega() <= top).map(|(j, w)| point(at(j), *w)).collect();
            if points.is_empty() {
                continue;
            }
            let cutoff = branch.first().map_or(0.0, |w| point(0.0, *w).frequency);
            found.push(GuidedBranch { name: family.name(index), cutoff, points });
            for (target, ends) in [(Some(top), true), (listed, false)] {
                let Some(target) = target else { continue };
                // At the cutoff to round-off, or to the mesh's tolerance on the side without a wave.
                let crosses = branch.get(1).is_some_and(|next| branch.first().is_some_and(|w| (w.omega() < target) != (next.omega() < target)));
                let near = if crosses { ROOT_TOLERANCE } else { TOLERANCE };
                let zero = branch.first().filter(|w| !ends && (w.omega() - target).abs() <= near * target);
                let first = usize::from(zero.is_some());
                if let Some(w) = zero {
                    cutoff_hits.push((family.name(index), point(0.0, *w)));
                }
                for (j, w) in branch.windows(2).enumerate().skip(first) {
                    let rises = w[0].omega() < target;
                    if rises != (w[1].omega() < target) {
                        let bracket = (at(j), at(j + 1));
                        crossings.push(Crossing { family: *family, index, branch: found.len() - 1, bracket, rises, target, ends });
                    }
                }
            }
        }
    }
    let run = progress::current();
    let roots = each(crossings.len(), |i| crossings.get(i).map(|c| root(&rule, &elements, c, run.as_deref())).transpose())?;
    let mut at_frequency: Vec<(String, GuidedPoint)> = Vec::new();
    for (crossing, (k, wave)) in crossings.iter().zip(roots.into_iter().flatten()) {
        if !crossing.ends {
            at_frequency.push((crossing.family.name(crossing.index), point(k, wave)));
        } else if let Some(branch) = found.get_mut(crossing.branch) {
            branch.points.push(point(k, wave));
        }
    }
    at_frequency.extend(cutoff_hits);
    for branch in &mut found {
        branch.points.sort_by(|a, b| a.wavenumber.total_cmp(&b.wavenumber));
    }
    at_frequency.sort_by(|a, b| b.1.wavenumber.total_cmp(&a.1.wavenumber).then_with(|| a.0.cmp(&b.0)));
    found.sort_by(|a, b| a.cutoff.total_cmp(&b.cutoff).then_with(|| a.name.cmp(&b.name)));
    let branches_found = found.len();
    found.truncate(input.max_branches);
    Ok(GuidedResult {
        thickness: scaled.thickness,
        symmetric,
        coupled,
        more_orders,
        max_wavenumber: max_wavenumber / scaled.thickness,
        elements: elements.len(),
        mesh_change,
        branches_found,
        branches: found,
        at_frequency,
    })
}

fn too_fine() -> Error {
    Error::Limit(format!(
        "the plate or pipe needs more than {MAX_UNKNOWNS} unknowns over its thickness at the highest frequency; lower the frequency, merge thin layers, or take a very narrow bore as none"
    ))
}

/// Whether a layer is as stiff in every direction along the wall, to round-off: C₁₁ = C₂₂ = C₁₂ + 2 C₆₆, C₁₃ = C₂₃, C₄₄ = C₅₅
/// and no coupling.
fn one_stiffness(layer: &GuidedLayer) -> bool {
    let d = &layer.elasticity;
    let scale = (0..6).fold(0.0_f64, |m, c| m.max(d[c][c].abs()));
    let apart = [d[0][0] - d[1][1], d[0][0] - d[0][1] - 2.0 * d[3][3], d[0][2] - d[1][2], d[4][4] - d[5][5], d[0][3], d[1][3], d[2][3], d[4][5]];
    apart.iter().all(|c| c.abs() <= ROUND_OFF * scale)
}

/// A speed below that of every bulk wave of the layers. A wave along n moving along a has ρc² = ε·Dε at the strain ε of a ⊗ n,
/// whose six components (the shears whole) square to at least 1/2: 1 + (a·n)² − Σ aᵢ²nᵢ², least for a and n across each
/// other between two axes.
fn slowest_bulk(layers: &[GuidedLayer]) -> Result<f64> {
    let mut least = f64::INFINITY;
    for l in layers {
        let (stiffness, _) = symmetric_eigen(l.elasticity.as_flattened(), 6)?;
        least = least.min(stiffness.first().map_or(0.0, |s| 0.5 * s / l.density));
    }
    // A material of no stiffness that the arithmetic can see would be looked for without end.
    Ok(least.max(f64::MIN_POSITIVE).sqrt())
}

/// The wavenumber from which every wave is above `top`: the slowest branch rises with k, so its
/// frequency is bracketed by doubling and then bisected, keeping the end above. That of a pipe whose wall is stiffer one
/// way than another may come back into the range where it runs along a soft direction: it is looked for at
/// [`LOOKS_PAST`] wavenumbers up to `past`, from which no bulk wave is that slow.
fn end_of_sweep(rule: &Rules, elements: &[Element], families: &[Family], top: f64, past: Option<f64>) -> Result<f64> {
    let slowest = |k: f64| -> Result<f64> {
        let lowest = each(families.len(), |f| match families.get(f) {
            Some(family) => waves(rule, elements, *family, k).map(|w| w.first().map_or(f64::INFINITY, Wave::omega)),
            None => Ok(f64::INFINITY),
        })?;
        Ok(lowest.into_iter().fold(f64::INFINITY, f64::min))
    };
    let bracketed = |mut below: f64, mut above: f64| -> Result<f64> {
        let mut doublings = 0;
        while slowest(above)? < top {
            doublings += 1;
            if doublings > MAX_DOUBLINGS {
                return Err(Error::NotConverged("no wavenumber was found above the highest frequency's".into()));
            }
            below = above;
            above *= 2.0;
        }
        for _ in 0..BISECTIONS {
            let middle = 0.5 * (below + above);
            if slowest(middle)? < top { below = middle } else { above = middle }
        }
        Ok(above)
    };
    // No wave of the scaled plate is much faster than 1, so the end is not far below `top`.
    let end = bracketed(0.0, top)?;
    let Some(past) = past.filter(|past| *past > end && past.is_finite()) else { return Ok(end) };
    let step = (past - end) / f64::from(LOOKS_PAST);
    for look in (1..=LOOKS_PAST).rev() {
        let k = end + step * f64::from(look);
        if slowest(k)? < top {
            return bracketed(k, k + step);
        }
    }
    Ok(end)
}

/// Stop a cancelled run between two dense eigenproblems: this thread may not have the run itself.
fn go_on(run: Option<&progress::Progress>) -> Result<()> {
    if let Some(run) = run {
        run.check()?;
    }
    Ok(())
}

/// The largest wavenumber found up to `end` at which a wave of `family` is still within `top`. Zero when none
/// is. The slowest branch of a plate rises with k, but that of a wrapped pipe may dip into the range and leave it
/// again: the last of [`LOOKS`] wavenumbers within it is found first, and the end bisected after it.
fn last_in_band(rule: &Rules, elements: &[Element], family: Family, end: f64, top: f64, run: Option<&progress::Progress>) -> Result<f64> {
    let within = |k: f64| -> Result<bool> {
        go_on(run)?;
        Ok(waves(rule, elements, family, k)?.first().is_some_and(|w| w.omega() <= top))
    };
    let (mut below, mut above) = (0.0, end);
    for look in (1..LOOKS).rev() {
        let k = end * f64::from(look) / f64::from(LOOKS);
        if within(k)? {
            below = k;
            break;
        }
        above = k;
    }
    for _ in 0..BISECTIONS {
        let middle = 0.5 * (below + above);
        if within(middle)? { below = middle } else { above = middle }
    }
    Ok(below)
}

/// The largest change of a frequency up to `top` between two meshes, over `top`, at the start and
/// the middle of the sweep and where each family's slowest branch leaves it: at the end itself no wave
/// is within `top`.
fn mesh_change(rule: &Rules, coarse: &[Element], fine: &[Element], families: &[Family], end: f64, top: f64) -> Result<f64> {
    let run = progress::current();
    let changes = each(3 * families.len(), |i| {
        let Some(family) = families.get(i / 3) else { return Ok(0.0) };
        let k = match i % 3 {
            0 => 0.0,
            1 => 0.5 * end,
            _ => last_in_band(rule, coarse, *family, end, top, run.as_deref())?,
        };
        go_on(run.as_deref())?;
        let a = waves(rule, coarse, *family, k)?;
        go_on(run.as_deref())?;
        let b = waves(rule, fine, *family, k)?;
        // Every wave that either mesh has up to `top`; one the coarse mesh lacks is a full change.
        let wanted = b.iter().filter(|w| w.omega() <= top).count().max(a.iter().filter(|w| w.omega() <= top).count());
        Ok(b.iter().take(wanted).enumerate().fold(0.0, |m: f64, (r, w)| a.get(r).map_or(1.0, |v| m.max((v.omega() - w.omega()).abs() / top))))
    })?;
    Ok(changes.into_iter().fold(0.0, f64::max))
}

/// A step of the sweep in which branch `index` of `family` passes the frequency `target`.
struct Crossing {
    family: Family,
    index: usize,
    /// Its place in the branches found.
    branch: usize,
    bracket: (f64, f64),
    /// Whether it is below the target at the lower end.
    rises: bool,
    target: f64,
    /// Whether the target is the highest frequency, not the one listed.
    ends: bool,
}

/// The wavenumber of a crossing and its wave: Newton's method on the group velocity, or a
/// bisection where its step leaves the bracket. `run` is the one to stop with: this thread may not
/// have it.
fn root(rule: &Rules, elements: &[Element], crossing: &Crossing, run: Option<&progress::Progress>) -> Result<(f64, Wave)> {
    let Crossing { family, index, target, .. } = *crossing;
    let (mut a, mut b) = crossing.bracket;
    let mut k = 0.5 * (a + b);
    for _ in 0..ROOT_ITERATIONS {
        go_on(run)?;
        let all = waves(rule, elements, family, k)?;
        let wave = *all.get(index).ok_or_else(|| Error::Internal("a branch of the dispersion curves was lost".into()))?;
        let miss = wave.omega() - target;
        if miss.abs() <= ROOT_TOLERANCE * target {
            return Ok((k, wave));
        }
        // No number is left between the two: as near as the arithmetic comes, or not near at all.
        if (b - a) <= 4.0 * f64::EPSILON * b {
            if miss.abs() <= TOLERANCE * target {
                return Ok((k, wave));
            }
            break;
        }
        if (miss < 0.0) == crossing.rises {
            a = k
        } else {
            b = k
        }
        let next = wave.group().map_or(f64::NAN, |g| k - miss / g);
        k = if next > a && next < b { next } else { 0.5 * (a + b) };
    }
    Err(Error::NotConverged(format!("the wavenumber of branch {} at a given frequency", family.name(index))))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A family's last wave within the range is found: SH0 of an even plate runs at the shear speed whatever its wavelength.
    #[test]
    fn a_familys_last_wave_in_the_range_is_found() {
        let elasticity = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i != j {
                    0.0
                } else if i < 3 {
                    1.0
                } else {
                    0.25
                }
            })
        });
        let plate = mesh(&[GuidedLayer { elasticity, density: 1.0, thickness: 1.0 }], None, &[2], 1);
        let shear = Family { components: [false, true, false], lower: Lower::Free, order: None, axis: false };
        let (top, end) = (2.0, 6.0);
        let k = last_in_band(&Rules::new(), &plate, shear, end, top, None).unwrap();
        assert!(k <= 4.0 + 1e-9 && k > 4.0 - end / 128.0, "{k}");
        // Above a cutoff that the range does not reach there is none.
        let odd = Family { lower: Lower::Antisymmetric, ..shear };
        assert_eq!(last_in_band(&Rules::new(), &plate, odd, end, 0.1, None).unwrap(), 0.0);
    }

    /// Two soft layers beside one 10¹² times as stiff are still two materials, and two of one are one.
    #[test]
    fn soft_neighbours_of_a_stiff_layer_are_told_apart() {
        let layer = |stiffness: f64| GuidedLayer {
            elasticity: std::array::from_fn(|i| std::array::from_fn(|j| if i == j { stiffness } else { 0.0 })),
            density: 1000.0,
            thickness: 1e-3,
        };
        assert!(!same_material(&layer(2.5e-13), &layer(7.5e-13)));
        assert!(same_material(&layer(2.5e-13), &layer(2.5e-13 * (1.0 + 1e-15))));
        assert!(mirrors(&[layer(2.5e-13), layer(1.0), layer(2.5e-13)]) && !mirrors(&[layer(2.5e-13), layer(1.0), layer(7.5e-13)]));
    }
}
