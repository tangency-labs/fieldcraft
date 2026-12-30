//! Linear buckling: the load factors λ at which a step's loads, applied as a linear preload,
//! make the structure lose stiffness, (K + λ K_σ) φ = 0, and the mode shapes φ (K.-J. Bathe,
//! *Finite Element Procedures*, 2nd ed., 2014, §6.8.2).
//!
//! **Preload.** The step is solved as a linear static step (its loads and prescribed motions);
//! the stresses at every element's stiffness points give the initial-stress stiffness
//! K_σ = ∫ (∇N_a · σ ∇N_b) I dV ([`fieldcraft_fem::finite`]). The eigenproblem holds every
//! boundary condition of the step at zero (the buckling motion is a perturbation of the
//! preloaded state). Pressures act as dead loads: the load stiffness of a follower pressure is
//! not part of K_σ.
//!
//! **Eigenproblem** by the block Lanczos of [`crate::eigen`], in the K inner product (K is
//! positive definite for a supported structure, while K_σ is indefinite), after R. G. Grimes,
//! J. G. Lewis, H. D. Simon, *A shifted block Lanczos algorithm for solving sparse symmetric
//! generalized eigenproblems*, SIAM J. Matrix Anal. Appl. 15(1):228–272, 1994, §3 (the buckling
//! transformations):
//! - **without a shift**, the operator K⁻¹(−K_σ) has eigenvalues θ = 1/λ: the lowest positive
//!   load factors are its largest positive θ, well separated, and K is factored by Cholesky.
//!   Converged negative θ are the load factors of the reversed load (reported, not returned as
//!   modes);
//! - **with a shift σ ≠ 0**, the buckling spectral transformation (K + σ K_σ)⁻¹ K has
//!   θ = λ/(λ − σ), largest for the load factors nearest above σ; K + σ K_σ is indefinite once σ
//!   passes the first load factor and is factored by LDLᵀ ([`crate::ldlt`]), whose inertia counts
//!   the load factors between 0 and σ (Sylvester's law), reported so none is missed silently.
//!
//! **Trusses and shells** add their own initial-stress stiffness: a member's string matrix
//! under its axial force ([`fieldcraft_fem::truss::Truss::geometric_stiffness`]) and a flat
//! shell's membrane forces acting on the slopes of its translations
//! ([`fieldcraft_fem::shell::Shell::geometric_stiffness`]), from the preload's section forces.
//! Beams and axisymmetric shells have none yet and are refused by name.
//!
//! Modes are scaled to a largest translation of 1 (positive; the largest rotation when a mode
//! has no translation).

use std::collections::BTreeMap;

use fieldcraft_fem::DofSet;
use fieldcraft_fem::dense::inverse3;
use fieldcraft_model::{Model, Procedure};
use serde::Serialize;

use crate::analysis::{
    BLOCK, Mode, Setup, Stats, TOLERANCE, assemble, budget, factor_error, factor_symmetric, lanczos_basis, pattern, reduction, split, static_on,
};
use crate::eigen::{Operator, Wanted, lanczos};
use crate::ldlt::{Kind, Symmetric};
use crate::sparse::{Csr, ElementMatrix, Scatter};
use crate::system::{Mesh, Section, StructuralKernel, kind_block, translation_block};
use crate::{Error, Limits, Result};

/// What a buckling eigenproblem found besides its modes.
#[derive(Debug, Clone, Default, PartialEq, Serialize, serde::Deserialize)]
pub struct Buckling {
    /// Converged negative load factors (the load reversed buckles at |λ|), nearest to zero
    /// first; found without a shift only.
    pub negative: Vec<f64>,
    /// The shift, and the number of load factors between 0 and it (the inertia of K + σ K_σ).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shift: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub below_shift: Option<usize>,
}

/// The result of a buckling step: the lowest load factors and their mode shapes.
///
/// Each [`Mode`]'s `eigenvalue` is the load factor λ and its `shape` is scaled to a largest
/// component of 1; `frequency`, `participation` and `effective_mass` are zero (a buckling mode
/// has none), so the shape consumers and the file encoding are shared with [`crate::FrequencyResult`].
#[derive(Debug, Clone, PartialEq, Serialize, serde::Deserialize)]
pub struct BucklingResult {
    pub step: String,
    pub nodes: Vec<u32>,
    /// The coupled reference points' names and labels.
    pub reference_points: Vec<(String, u32)>,
    pub modes: Vec<Mode>,
    pub stats: Stats,
    pub warnings: Vec<String>,
    /// What else the eigenproblem found: the negative load factors, the shift.
    pub found: Buckling,
}

/// K⁻¹(−K_σ) in the K inner product: θ = 1/λ.
struct Plain<'a> {
    k: &'a Csr,
    /// −K_σ.
    g: &'a Csr,
    factor: &'a Symmetric,
}

impl Operator for Plain<'_> {
    fn n(&self) -> usize {
        self.k.n
    }
    fn mass(&self, x: &[f64], y: &mut [f64]) {
        self.k.mul(x, y);
    }
    fn solve(&self, x: &mut [f64]) -> Result<()> {
        self.factor.solve(x)
    }
    fn solve_many(&self, xs: &mut [Vec<f64>]) -> Result<()> {
        self.factor.solve_many(&mut xs.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>())
    }
    fn operand(&self, x: &[f64], _kx: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.g.n];
        self.g.mul(x, &mut y);
        y
    }
    fn eigenvalue(&self, _shift: f64, theta: f64) -> f64 {
        1.0 / theta
    }
}

/// (K + σ K_σ)⁻¹ K in the K inner product: θ = λ/(λ − σ).
struct Shifted<'a> {
    k: &'a Csr,
    /// K + σ K_σ and its factor, for iterative refinement.
    shifted: &'a Csr,
    factor: &'a Symmetric,
}

impl Operator for Shifted<'_> {
    fn n(&self) -> usize {
        self.k.n
    }
    fn mass(&self, x: &[f64], y: &mut [f64]) {
        self.k.mul(x, y);
    }
    fn solve(&self, x: &mut [f64]) -> Result<()> {
        self.factor.solve_refined(self.shifted, x, 2)
    }
    fn eigenvalue(&self, shift: f64, theta: f64) -> f64 {
        shift * theta / (theta - 1.0)
    }
}

/// How far a sine wave sampled at `n` equal steps in a half wave bends between a node and the next, over its
/// value there: 1 − cos(π / n), at every node alike, wherever the nodes lie on the wave. The limit is between three
/// steps (0.5) and four (0.29): at three and a half.
const COARSE: f64 = 0.376_510_198_141_266_4;

/// A warning when the mode turns over within a few elements: a mesh that cannot follow the wave is too
/// stiff, and its load factor too high. At each node the motion of its neighbours along element edges (half
/// edges by the mid-side node of a quadratic one) is compared with a straight line through it: the linear field
/// that fits them best is taken away. What turns as it is, such as the section of a thin-walled member that
/// twists, is straight and counts for nothing. Solids and shells only (a truss is one straight member however
/// long the wave). A wave to one side only, as between two clamped ends (1 − cos), is measured from its foot,
/// twice its amplitude: it is found with fewer elements than a sine. Nodes at a free or held end have
/// neighbours to one side, which are always straight: a half wave with none inside is not found.
fn coarse_wave(mode: &Mode, mesh: &Mesh, model: &Model) -> Option<String> {
    let size = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let largest = mode.shape.iter().map(|u| size(*u)).fold(0.0, f64::max);
    let shells = mesh.structural.iter().filter(|e| matches!(e.section, Section::Shell(_)));
    let elements = mesh.elements.iter().map(|e| (e.label, &e.nodes)).chain(shells.map(|e| (e.label, &e.nodes)));
    let place: Vec<Option<[f64; 3]>> = mesh.labels.iter().map(|l| model.node(*l).map(|n| n.xyz)).collect();
    // Each pair of neighbours once, with an element they are of.
    let mut pairs: std::collections::BTreeMap<(usize, usize), u32> = std::collections::BTreeMap::new();
    for (label, nodes) in elements {
        let Some(kind) = model.element(label).map(|e| e.kind) else { continue };
        for edge in kind.edges() {
            let spans: &[[usize; 2]] = if edge.len() > 2 { &[[0, 2], [2, 1]] } else { &[[0, 1]] };
            for [a, b] in spans {
                let at = |i: &usize| edge.get(*i).and_then(|k| nodes.get(*k)).copied();
                if let (Some(a), Some(b)) = (at(a), at(b)) {
                    pairs.entry((a.min(b), a.max(b))).or_insert(label);
                }
            }
        }
    }
    let step = |a: usize, b: usize| -> Option<([f64; 3], [f64; 3])> {
        let (x, y) = (place.get(a).copied().flatten()?, place.get(b).copied().flatten()?);
        let (u, v) = (mode.shape.get(a)?, mode.shape.get(b)?);
        Some((std::array::from_fn(|k| y[k] - x[k]), std::array::from_fn(|k| v[k] - u[k])))
    };
    // Σ d dᵀ / |d|² and Σ Δu dᵀ / |d|² over the neighbours of each node.
    let mut sums = vec![([[0.0; 3]; 3], [[0.0; 3]; 3]); mode.shape.len()];
    for &(a, b) in pairs.keys() {
        let Some((d, du)) = step(a, b) else { continue };
        let square: f64 = d.iter().map(|x| x * x).sum();
        for n in [a, b] {
            if let (true, Some((metric, moved))) = (square > 0.0, sums.get_mut(n)) {
                for i in 0..3 {
                    for j in 0..3 {
                        metric[i][j] += d[i] * d[j] / square;
                        moved[i][j] += du[i] * d[j] / square;
                    }
                }
            }
        }
    }
    // The gradient that fits best, held towards 0 where there are hardly any neighbours. The unit matrix taken
    // that small is felt in directions no neighbour lies along, such as across a curved shell: the little way that
    // its neighbours fall off its tangent plane must not explain how a wave bends there. Along an
    // edge, which adds 1 or 2, a turn is still taken away but for a tenth at most.
    let gradients: Vec<[[f64; 3]; 3]> = sums
        .into_iter()
        .map(|(mut metric, moved)| {
            const LEAST: f64 = 0.1;
            (0..3).for_each(|i| metric[i][i] += LEAST);
            let inverse = inverse3(&metric).map_or([[0.0; 3]; 3], |(m, _)| m);
            moved.map(|row| std::array::from_fn(|j| (0..3).map(|k| row[k] * inverse[k][j]).sum()))
        })
        .collect();
    let mut worst = (0.0, 0);
    for (&(a, b), label) in &pairs {
        for (a, b) in [(a, b), (b, a)] {
            let (Some((d, du)), Some(g)) = (step(a, b), gradients.get(a)) else { continue };
            let bent = size(std::array::from_fn(|i| du[i] - (0..3).map(|j| g[i][j] * d[j]).sum::<f64>()));
            if bent > worst.0 {
                worst = (bent, *label);
            }
        }
    }
    (worst.0 > COARSE * largest).then(|| {
        format!(
            "the first mode is too short for the mesh: it has fewer than four linear or two quadratic elements in a half wave (element {}), so the load factor can be far too high; refine the mesh there until it stops falling",
            worst.1
        )
    })
}

/// Solve a buckling step (the step named `step`, or the model's only buckling step).
pub fn solve_buckle(model: &Model, step: Option<&str>, limits: &Limits) -> Result<BucklingResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Buckle { .. }), "buckling")?;
    let Procedure::Buckle { modes, shift } = step.procedure else {
        return Err(Error::Internal("buckling step".into()));
    };
    step.procedure.validate()?;
    let resolved = model.resolve()?;
    crate::system::refuse_contact(model, "buckling")?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    if !mesh.generalized.is_empty() {
        return Err(Error::NotSupported(
            "generalized plane strain sections in buckling steps: their initial-stress stiffness is not implemented".into(),
        ));
    }
    if mesh.twist {
        return Err(Error::NotSupported(
            "axisymmetric elements with twist in buckling steps: their initial-stress stiffness is not implemented".into(),
        ));
    }
    if let Some(s) = mesh.structural.iter().find(|s| !matches!(s.section, Section::Shell(_))) {
        let what = if matches!(s.section, Section::AxiShell(_)) { "axisymmetric shells" } else { "beams" };
        return Err(Error::NotSupported(format!(
            "{what} in buckling steps (element {}): their initial-stress stiffness is not implemented",
            s.label
        )));
    }
    // The preload: the step solved as a linear static step.
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let preload = static_on(&setup, limits)?;
    let mut warnings: Vec<String> = preload.warnings.clone();
    let stresses: BTreeMap<u32, Vec<[f64; 6]>> = preload.elements.iter().map(|e| (e.label, e.points.iter().map(|p| p.stress).collect())).collect();

    let graph = pattern(&mesh);
    let red = reduction(&setup, false, &graph, budget(limits, &mesh, &graph, 2), &mut Vec::new())?;
    let neq = red.neq();
    if neq == 0 {
        return Err(Error::Invalid("every degree of freedom is held; there is nothing to buckle".into()));
    }
    let k = assemble(&mesh, &graph, None)?.k;
    let mut kg = graph.zero_matrix(&mesh.layout);
    let mut scatter = Scatter::new(mesh.layout.slots());
    for round in fieldcraft_parallel::blocks(mesh.elements.len(), crate::analysis::ROUND) {
        let elements = mesh.elements.get(round).unwrap_or_default();
        let computed: Vec<_> = fieldcraft_parallel::map_grained(elements.len(), crate::analysis::GRAIN, |i| -> Result<_> {
            let e = elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let kernel = e.kernel()?;
            let stress = stresses.get(&e.label).ok_or_else(|| Error::Internal(format!("element {} has no preload stress", e.label)))?;
            Ok((kernel.dofs().node, kernel.geometric_stiffness(stress).map_err(|err| Error::element(e.label, err))?.data))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let entries: Vec<ElementMatrix<'_>> =
            elements.iter().zip(&computed).map(|(e, (kinds, data))| ElementMatrix::Block { nodes: &e.nodes, kinds: *kinds, data }).collect();
        scatter.add(&mut kg, &mesh.layout, &entries)?;
    }
    // Trusses from their integration-point stresses, shells from their nodal section forces,
    // each in label order after the solids, a round at a time as the solids (the matrices of one
    // round only are held).
    let translations = mesh.translation_kinds();
    for round in fieldcraft_parallel::blocks(mesh.trusses.len(), crate::analysis::ROUND) {
        let trusses = mesh.trusses.get(round).unwrap_or_default();
        let computed: Vec<Vec<f64>> = fieldcraft_parallel::map_grained(trusses.len(), crate::analysis::GRAIN, |i| -> Result<_> {
            let t = trusses.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let stress = stresses.get(&t.label).ok_or_else(|| Error::Internal(format!("element {} has no preload stress", t.label)))?;
            let data = t.truss()?.geometric_stiffness(t.area, stress).map_err(|err| Error::element(t.label, err))?.data;
            Ok(translation_block(&data, t.nodes.len(), translations))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let entries: Vec<ElementMatrix<'_>> =
            trusses.iter().zip(&computed).map(|(t, data)| ElementMatrix::Block { nodes: &t.nodes, kinds: translations, data }).collect();
        scatter.add(&mut kg, &mesh.layout, &entries)?;
    }
    if preload.shells.len() != mesh.structural.len() {
        return Err(Error::Internal("the preload has no section forces for every shell".into()));
    }
    let structural = mesh.structural_kinds();
    for round in fieldcraft_parallel::blocks(mesh.structural.len(), crate::analysis::ROUND) {
        let shells = mesh.structural.get(round.clone()).unwrap_or_default();
        let forces = preload.shells.get(round).unwrap_or_default();
        let computed: Vec<Vec<f64>> = fieldcraft_parallel::map_grained(shells.len(), crate::analysis::GRAIN, |i| -> Result<_> {
            let (s, r) = shells.get(i).zip(forces.get(i)).ok_or_else(|| Error::Internal("element index".into()))?;
            let StructuralKernel::Shell(shell) = s.kernel()? else {
                return Err(Error::Internal(format!("element {} is not a shell", s.label)));
            };
            if r.label != s.label {
                return Err(Error::Internal(format!("element {} has no preload section forces", s.label)));
            }
            let data = shell.geometric_stiffness(&r.stress.forces).map_err(|err| Error::element(s.label, err))?.data;
            Ok(kind_block(&data, s.nodes.len(), DofSet::STRUCTURAL, structural))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let entries: Vec<ElementMatrix<'_>> =
            shells.iter().zip(&computed).map(|(s, data)| ElementMatrix::Block { nodes: &s.nodes, kinds: structural, data }).collect();
        scatter.add(&mut kg, &mesh.layout, &entries)?;
    }
    let [kff, gff] = red.reduce([&k, &kg])?;
    drop((k, kg));
    if gff.val.iter().all(|v| *v == 0.0) {
        return Err(Error::Invalid(format!("step `{}` puts no stress into the model, so nothing can buckle (give it loads)", step.name)));
    }
    let max_basis = lanczos_basis(limits, neq);
    let count = usize::try_from(modes).unwrap_or(usize::MAX).min(neq);
    let sigma = shift.unwrap_or(0.0);
    let (pairs, entries, found) = if sigma == 0.0 {
        let factor = factor_symmetric(&kff, limits, Kind::Definite).map_err(|e| factor_error(e, &mesh, &red))?;
        let minus = Csr { val: gff.val.iter().map(|v| -v).collect(), ..gff.clone() };
        let op = Plain { k: &kff, g: &minus, factor: &factor };
        let pairs = lanczos(&op, 0.0, Wanted { count, min: 0.0, max: f64::INFINITY }, BLOCK, max_basis, TOLERANCE)?;
        let found = Buckling { negative: pairs.negative.clone(), shift: None, below_shift: None };
        (pairs, factor.entries(), found)
    } else {
        let shifted = kff.add_scaled(sigma, &gff)?;
        let factor = factor_symmetric(&shifted, limits, Kind::Indefinite).map_err(|e| match e {
            crate::cholesky::FactorError::Singular { .. } => {
                Error::Singular(format!("the shift {sigma} is a buckling load factor (K + σ K_σ is singular); move it a little"))
            }
            e => factor_error(e, &mesh, &red),
        })?;
        let below = factor.inertia().negative;
        if below > 0 {
            warnings.push(format!("{below} buckling load factor(s) lie between 0 and the shift {sigma}; the modes returned are those above it"));
        }
        let op = Shifted { k: &kff, shifted: &shifted, factor: &factor };
        let (min, max) = if sigma > 0.0 { (sigma, f64::INFINITY) } else { (f64::NEG_INFINITY, f64::INFINITY) };
        let pairs = lanczos(&op, sigma, Wanted { count, min, max }, BLOCK, max_basis, TOLERANCE)?;
        (pairs, factor.entries(), Buckling { negative: Vec::new(), shift: Some(sigma), below_shift: Some(below) })
    };
    if let Some(first) = found.negative.first() {
        warnings.push(format!("the reversed load buckles too: negative load factor {first:.6e} (and {} more found)", found.negative.len() - 1));
    }
    let mut out = Vec::with_capacity(pairs.values.len());
    for (lambda, phi) in pairs.values.iter().zip(&pairs.vectors) {
        // Scale to a largest translation of 1 (positive): a rotation of shells or coupled points
        // is a slope, whose size against the translations depends on the model's length unit.
        // A mode with no translation at all keeps its largest component instead.
        let (mut shape, mut rotation, mut point_shape) = split(&red.expand(phi, false), &mesh);
        let largest = |values: &mut dyn Iterator<Item = f64>| values.fold(0.0f64, |m, v| if v.abs() > m.abs() { v } else { m });
        let mut scale = largest(&mut shape.iter().flatten().copied().chain(point_shape.iter().flat_map(|p| p[..3].iter().copied())));
        if scale == 0.0 {
            scale = largest(&mut rotation.iter().flatten().copied().chain(point_shape.iter().flat_map(|p| p[3..].iter().copied())));
        }
        if scale != 0.0 {
            for v in shape.iter_mut().chain(rotation.iter_mut()).flatten().chain(point_shape.iter_mut().flatten()) {
                *v /= scale;
            }
        }
        out.push(Mode {
            eigenvalue: *lambda,
            frequency: 0.0,
            shape,
            rotation,
            participation: [0.0; 3],
            effective_mass: [0.0; 3],
            point_shape,
            rotation_participation: [0.0; 3],
            rotation_effective_mass: [0.0; 3],
        });
    }
    // With a shift the first one returned is not the lowest.
    if shift.is_none_or(|s| s == 0.0) {
        warnings.extend(out.first().and_then(|first| coarse_wave(first, &mesh, model)));
    }
    if out.len() < count {
        warnings.push(format!("found {} of the {modes} buckling modes asked for", out.len()));
    }
    Ok(BucklingResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        reference_points: mesh.points.iter().map(|p| (p.name.clone(), p.label)).collect(),
        modes: out,
        stats: Stats { dofs: mesh.dofs(), equations: neq, factor_entries: entries, lanczos_vectors: pairs.basis },
        warnings,
        found,
    })
}
