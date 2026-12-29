//! Guided waves of layered plates: dispersion curves by semi-analytical finite elements.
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

use fieldcraft_fem::material::Elasticity;
use fieldcraft_model::progress;

use crate::eigen::symmetric_eigen;
use crate::{Error, Result};

/// Layers of a plate.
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
/// Differences below this part are round-off.
const ROUND_OFF: f64 = 1e-12; // unit-factors: a relative tolerance
/// Two ω² this part apart are of one frequency: twice what the mesh leaves of either.
const ONE_FREQUENCY: f64 = 4.0 * TOLERANCE;
/// Unknowns of one family on the finer mesh of the check.
const MAX_UNKNOWNS: usize = 1600;
/// Doublings of the wavenumber when looking for the end of the sweep.
const MAX_DOUBLINGS: usize = 60;
const BISECTIONS: usize = 8;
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

#[derive(Clone, Debug)]
pub struct GuidedInput {
    /// From the bottom face to the top one.
    pub layers: Vec<GuidedLayer>,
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
    /// midplane and `M0` when shear-horizontal motion couples too.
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
    /// Whether the layup mirrors about its midplane.
    pub symmetric: bool,
    /// Whether shear-horizontal motion couples with the rest.
    pub coupled: bool,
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
    weight: [f64; N],
    slope: [[f64; N]; N],
}

impl Rule {
    fn new() -> Rule {
        let inner = (3.0_f64 / 7.0).sqrt();
        let at = [-1.0, -inner, 0.0, inner, 1.0];
        let weight = [0.1, 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0, 0.1];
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
        Rule { weight, slope }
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
}

impl Family {
    fn name(&self, index: usize) -> String {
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
        let held = node == 0
            && match self.lower {
                Lower::Free => false,
                Lower::Symmetric => component == 2,
                Lower::Antisymmetric => component != 2,
            };
        self.components[component] && !held
    }

    /// The number of each (node, component), and how many there are.
    fn numbering(&self, nodes: usize) -> (Vec<[Option<usize>; 3]>, usize) {
        let mut count = 0;
        let map = (0..nodes)
            .map(|node| {
                std::array::from_fn(|c| {
                    self.has(node, c).then(|| {
                        count += 1;
                        count - 1
                    })
                })
            })
            .collect();
        (map, count)
    }

    fn unknowns(&self, elements: usize) -> usize {
        self.numbering(elements * (N - 1) + 1).1
    }
}

/// An element: its layer's elasticity and density, and half its length.
#[derive(Clone, Copy)]
struct Element {
    elasticity: Elasticity,
    density: f64,
    half: f64,
}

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

/// The strains (xx, yy, zz, xy, xz, yz) of each unknown of an element at its point `q`: `m[i][a][c]`.
fn strains(rule: &Rule, half: f64, k: f64, q: usize) -> [[[f64; 3]; N]; 6] {
    let mut b = [[[0.0; 3]; N]; 6];
    for a in 0..N {
        let slope = rule.slope[q][a] / half;
        b[2][a][2] = slope;
        b[4][a][0] = slope;
        b[5][a][1] = slope;
    }
    b[0][q][0] = k;
    b[3][q][1] = k;
    b[4][q][2] = -k;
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
fn waves(rule: &Rule, elements: &[Element], family: Family, k: f64) -> Result<Vec<Wave>> {
    let nodes = elements.len() * (N - 1) + 1;
    let (map, n) = family.numbering(nodes);
    let number = |node: usize, c: usize| map.get(node).and_then(|m| m[c]);
    let mut mass = vec![0.0; n];
    let mut stiffness = vec![0.0; n * n];
    for (e, element) in elements.iter().enumerate() {
        let first = e * (N - 1);
        for q in 0..N {
            let weight = rule.weight[q] * element.half;
            let b = strains(rule, element.half, k, q);
            for c in 0..3 {
                if let Some(i) = number(first + q, c) {
                    mass[i] += weight * element.density;
                }
            }
            for a in 0..N {
                for c in 0..3 {
                    let Some(row) = number(first + a, c) else { continue };
                    let stress: [f64; 6] = std::array::from_fn(|i| (0..6).map(|j| element.elasticity[i][j] * b[j][a][c]).sum::<f64>());
                    for a2 in 0..N {
                        for c2 in 0..3 {
                            let Some(column) = number(first + a2, c2) else { continue };
                            let work: f64 = (0..6).map(|i| stress[i] * b[i][a2][c2]).sum();
                            stiffness[row * n + column] += weight * work;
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
    let shape = |node: usize, c: usize, mode: usize| number(node, c).map_or(0.0, |i| vectors[i * n + mode] * scale[i]);
    told_apart(&values, |mode| {
        let mut out = Vec::with_capacity(elements.len() * N);
        for (e, element) in elements.iter().enumerate() {
            let first = e * (N - 1);
            let u: [[f64; 3]; N] = std::array::from_fn(|a| std::array::from_fn(|c| shape(first + a, c, mode)));
            for q in 0..N {
                let derivative = |c: usize| (0..N).map(|a| rule.slope[q][a] * u[a][c]).sum::<f64>() / element.half;
                let [x, y, w] = u[q];
                let strain = [k * x, 0.0, derivative(2), k * y, derivative(0) - k * w, derivative(1)];
                let weight = rule.weight[q] * element.half;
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
}

fn checked(input: &GuidedInput) -> Result<Scaled> {
    let bad = |what: String| Err(Error::Invalid(what));
    if input.layers.is_empty() || input.layers.len() > MAX_LAYERS {
        return bad(format!("a plate has 1 to {MAX_LAYERS} layers, not {}", input.layers.len()));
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
            return Err(Error::NotSupported(format!("layer {at}: a material whose axis 3 is not the plate's normal")));
        }
        thickness += layer.thickness;
        stiffness = (0..6).fold(stiffness, |m, c| m.max(d[c][c]));
        density = density.max(layer.density);
    }
    if let Some(i) = input.layers.iter().position(|l| l.thickness < THINNEST_LAYER * thickness) {
        return bad(format!("layer {} is thinner than {THINNEST_LAYER:e} of the plate", i + 1));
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
    Ok(Scaled { layers, thickness, velocity })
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

/// `counts` elements of each layer, times `refine`.
fn mesh(layers: &[GuidedLayer], counts: &[usize], refine: usize) -> Vec<Element> {
    let mut out = Vec::new();
    for (layer, count) in layers.iter().zip(counts) {
        let count = count * refine;
        let half = 0.5 * layer.thickness / count as f64;
        out.extend(std::iter::repeat_n(Element { elasticity: layer.elasticity, density: layer.density, half }, count));
    }
    out
}

/// The dispersion curves of a layered plate.
pub fn solve_guided_waves(input: &GuidedInput) -> Result<GuidedResult> {
    let scaled = checked(input)?;
    let rule = Rule::new();
    // In the scaled units ω is in velocity / thickness.
    let to_omega = 2.0 * std::f64::consts::PI * scaled.thickness / scaled.velocity;
    let top = input.max_frequency * to_omega;
    if !(top.is_finite() && top > 0.0) {
        return Err(Error::Invalid("the highest frequency is out of range".into()));
    }
    let symmetric = mirrors(&scaled.layers);
    let coupled = scaled.layers.iter().any(|l| {
        let d = &l.elasticity;
        [d[0][3], d[1][3], d[2][3], d[4][5]].iter().any(|c| *c != 0.0)
    });
    let layers = if symmetric { upper_half(&scaled.layers) } else { scaled.layers.clone() };
    let motions: &[[bool; 3]] = if coupled { &[[true; 3]] } else { &[[true, false, true], [false, true, false]] };
    let lowers: &[Lower] = if symmetric { &[Lower::Symmetric, Lower::Antisymmetric] } else { &[Lower::Free] };
    let families: Vec<Family> = motions.iter().flat_map(|&components| lowers.iter().map(move |&lower| Family { components, lower })).collect();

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

    let (elements, max_wavenumber, mesh_change) = loop {
        let total: usize = counts.iter().sum();
        if families.iter().any(|f| f.unknowns(2 * total) > MAX_UNKNOWNS) {
            return Err(too_fine());
        }
        let coarse = mesh(&layers, &counts, 1);
        let end = end_of_sweep(&rule, &coarse, &families, top)?;
        let change = mesh_change(&rule, &coarse, &mesh(&layers, &counts, 2), &families, end, top)?;
        if change <= TOLERANCE {
            break (coarse, end, change);
        }
        for c in &mut counts {
            *c *= 2;
        }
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
        "the plate needs more than {MAX_UNKNOWNS} unknowns over its thickness at the highest frequency; lower the frequency or merge thin layers"
    ))
}

/// The wavenumber from which every wave is above `top`: the slowest branch rises with k, so its
/// frequency is bracketed by doubling and then bisected, keeping the end above.
fn end_of_sweep(rule: &Rule, elements: &[Element], families: &[Family], top: f64) -> Result<f64> {
    let slowest = |k: f64| -> Result<f64> {
        let lowest = each(families.len(), |f| match families.get(f) {
            Some(family) => waves(rule, elements, *family, k).map(|w| w.first().map_or(f64::INFINITY, Wave::omega)),
            None => Ok(f64::INFINITY),
        })?;
        Ok(lowest.into_iter().fold(f64::INFINITY, f64::min))
    };
    // No wave of the scaled plate is much faster than 1, so the end is not far below `top`.
    let (mut below, mut above) = (0.0, top);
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
}

/// Stop a cancelled run between two dense eigenproblems: this thread may not have the run itself.
fn go_on(run: Option<&progress::Progress>) -> Result<()> {
    if let Some(run) = run {
        run.check()?;
    }
    Ok(())
}

/// The largest wavenumber found up to `end` at which a wave of `family` is still within `top`: its slowest branch
/// rises with k. Zero when none is.
fn last_in_band(rule: &Rule, elements: &[Element], family: Family, end: f64, top: f64, run: Option<&progress::Progress>) -> Result<f64> {
    let (mut below, mut above) = (0.0, end);
    for _ in 0..BISECTIONS {
        go_on(run)?;
        let middle = 0.5 * (below + above);
        if waves(rule, elements, family, middle)?.first().is_some_and(|w| w.omega() <= top) { below = middle } else { above = middle }
    }
    Ok(below)
}

/// The largest change of a frequency up to `top` between two meshes, over `top`, at the start and
/// the middle of the sweep and where each family's slowest branch leaves it: at the end itself no wave
/// is within `top`.
fn mesh_change(rule: &Rule, coarse: &[Element], fine: &[Element], families: &[Family], end: f64, top: f64) -> Result<f64> {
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
fn root(rule: &Rule, elements: &[Element], crossing: &Crossing, run: Option<&progress::Progress>) -> Result<(f64, Wave)> {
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
        let plate = mesh(&[GuidedLayer { elasticity, density: 1.0, thickness: 1.0 }], &[2], 1);
        let shear = Family { components: [false, true, false], lower: Lower::Free };
        let (top, end) = (2.0, 6.0);
        let k = last_in_band(&Rule::new(), &plate, shear, end, top, None).unwrap();
        assert!(k <= 4.0 + 1e-9 && k > 4.0 - end / 128.0, "{k}");
        // Above a cutoff that the range does not reach there is none.
        let odd = Family { lower: Lower::Antisymmetric, ..shear };
        assert_eq!(last_in_band(&Rule::new(), &plate, odd, end, 0.1, None).unwrap(), 0.0);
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
