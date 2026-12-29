//! Acoustic cavity modes: the frequencies at which the air (or water) in a closed space rings.
//!
//! The pressure of a small sound wave in a still fluid of uniform density and sound speed c obeys
//! the wave equation (A. D. Pierce, *Acoustics: An Introduction to Its Physical Principles and
//! Applications*, 3rd ed., Springer 2019, ch. 1); at one frequency it is the Helmholtz equation
//!
//! ∇²p + (ω/c)² p = 0,   ∂p/∂n = 0 on rigid walls,   p = 0 on open faces.
//!
//! With one pressure per node its weak form is K p = k² M p, k = ω/c, K = ∫ ∇Nᵀ∇N dV and
//! M = ∫ NᵀN dV (F. Ihlenburg, *Finite Element Analysis of Acoustic Scattering*, Springer 1998,
//! ch. 2), the conduction and capacity matrices of [`fieldcraft_fem::heat`] with unit constants. A
//! rigid wall is the natural condition: every face of the cavity that is not open is one, and so is
//! a face between elements that share no nodes.
//!
//! **Uniform pressure.** Each part of the cavity with no open face has the solution k = 0, p
//! constant: no sound, so it is counted ([`AcousticResult::uniform`]) and left out of the modes.
//!
//! **The shift.** σ = −(π/D)², D the diagonal of the cavity's bounding box: below every mode, so
//! K − σM is positive definite, and on the scale of the lowest ones.
//!
//! **No mode missed.** K − σ′M is factored with σ′ just below the highest mode found: its negative
//! eigenvalues (Sylvester's law of inertia) are the modes below σ′, which must all have been found.
//!
//! **Resolution.** A wave is carried by the nodes it passes. On a line of linear elements h long
//! the frequency comes out too high by the fraction (kh)²/24 (T. J. R. Hughes, *The Finite Element
//! Method*, Dover 2000, ch. 7), 1.6 % at ten nodes a wavelength, the usual rule of thumb
//! (F. Ihlenburg, I. Babuška, *Finite element solution of the Helmholtz equation with high wave
//! number Part I: the h-version of the FEM*, Comput. Math. Appl. 30(9):9–37, 1995, on its limits).
//! A mode with fewer over the longest element edge gets a warning.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::heat::Conduction;
use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Model};

use crate::analysis::{BLOCK, GRAIN, ROUND, ShiftInvert, Stats, TOLERANCE, factor_raw, factor_symmetric, lanczos_basis};
use crate::cavity::{factor_error, restrict};
use crate::eigen::{Wanted, lanczos};
use crate::ldlt::Kind;
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::{Error, Limits, Result};

/// Most modes one solve finds.
pub const MAX_MODES: usize = 1000;

/// Most separate parts (cavities that share no node) in one solve.
pub const MAX_PARTS: usize = 64;

/// The nodes a wavelength needs for a frequency within about 2 % on linear elements (the module's
/// **Resolution**).
pub const NODES_PER_WAVELENGTH: f64 = 10.0;

/// What to solve.
#[derive(Debug, Clone, PartialEq)]
pub struct AcousticInput {
    /// The speed of sound c, m/s.
    pub sound_speed: f64,
    pub modes: usize,
    /// The set whose solid elements are the fluid; every solid element of the model when `None`.
    pub region: Option<String>,
    /// Sets of faces (or nodes) open to the outside, where the pressure is zero.
    pub open: Vec<String>,
}

/// One acoustic mode.
#[derive(Debug, Clone, PartialEq)]
pub struct AcousticMode {
    /// Frequency, Hz.
    pub frequency: f64,
    /// The wavelength of a plane wave at that frequency, m.
    pub wavelength: f64,
    /// The wavelength over the longest distance between neighbouring nodes.
    pub nodes_per_wavelength: f64,
    /// The pressure at each node of [`AcousticResult::nodes`], scaled so that the largest is 1.
    pub pressure: Vec<f64>,
}

/// The modes of a cavity.
#[derive(Debug, Clone, PartialEq)]
pub struct AcousticResult {
    pub nodes: Vec<u32>,
    /// Ascending frequency.
    pub modes: Vec<AcousticMode>,
    /// The parts with no open face, each of which also holds a uniform pressure at 0 Hz.
    pub uniform: usize,
    /// The cavity's volume, m³.
    pub volume: f64,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// A fluid element: label, kind, its nodes' places in the cavity's node list, their coordinates.
struct Element {
    label: u32,
    kind: ElementKind,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a.iter().zip(b).map(|(p, q)| (p - q) * (p - q)).sum::<f64>().sqrt()
}

/// The labels of the fluid's elements, ascending.
pub(crate) fn fluid(model: &Model, region: Option<&str>) -> Result<Vec<u32>> {
    let solid = |l: &u32| model.element(*l).is_some_and(|e| e.kind.dimension() == 3);
    let Some(name) = region else {
        let all: Vec<u32> = model.elements().keys().copied().filter(solid).collect();
        return if all.is_empty() { Err(Error::Invalid("the model has no solid elements to be the fluid".into())) } else { Ok(all) };
    };
    let labels = model.resolve_set(name)?.elements;
    if labels.is_empty() {
        return Err(Error::Invalid(format!("set `{name}` has no elements to be the fluid")));
    }
    match labels.iter().find(|&l| !solid(l)) {
        Some(l) => Err(Error::Invalid(format!("set `{name}`: element {l} is not a solid element; the fluid is a volume"))),
        None => Ok(labels.into_iter().collect::<BTreeSet<_>>().into_iter().collect()),
    }
}

/// The nodes of the cavity on the `open` sets.
fn open_nodes(model: &Model, open: &[String], place: &BTreeMap<u32, usize>) -> Result<BTreeSet<usize>> {
    let mut out = BTreeSet::new();
    for name in open {
        let set = model.resolve_set(name)?;
        let on_faces = set.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten();
        let mut any = false;
        for i in on_faces.chain(set.nodes.iter().copied()).filter_map(|n| place.get(&n).copied()) {
            any = true;
            out.insert(i);
        }
        if !any {
            return Err(Error::Invalid(format!("open set `{name}` has no face or node on the cavity")));
        }
    }
    Ok(out)
}

/// The number of connected parts of the cavity, and of those with no open node.
fn parts(graph: &NodeGraph, open: &BTreeSet<usize>) -> (usize, usize) {
    let mut seen = vec![false; graph.adjacency.len()];
    let (mut all, mut closed) = (0, 0);
    for start in 0..seen.len() {
        if seen.get(start).copied().unwrap_or(true) {
            continue;
        }
        let (mut stack, mut opens) = (vec![start], false);
        while let Some(i) = stack.pop() {
            if let Some(s) = seen.get_mut(i).filter(|s| !**s) {
                *s = true;
                opens |= open.contains(&i);
                stack.extend(graph.adjacency.get(i).into_iter().flatten().copied());
            }
        }
        all += 1;
        closed += usize::from(!opens);
    }
    (all, closed)
}

/// K = ∫ ∇Nᵀ∇N dV and M = ∫ NᵀN dV.
fn assemble(elements: &[Element], layout: &DofLayout, graph: &NodeGraph) -> Result<(Csr, Csr)> {
    let (mut k, mut m) = (graph.zero_matrix(layout), graph.zero_matrix(layout));
    let mut scatter = Scatter::new(layout.slots());
    for round in fieldcraft_parallel::blocks(elements.len(), ROUND) {
        fieldcraft_model::progress::check()?;
        let batch = elements.get(round).unwrap_or_default();
        let computed: Vec<(Vec<f64>, Vec<f64>)> = fieldcraft_parallel::map_grained(batch.len(), GRAIN, |i| -> Result<_> {
            let e = batch.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let at = |source| Error::element(e.label, source);
            let kernel = Conduction::new(e.kind, &e.xyz).map_err(at)?;
            Ok((kernel.conductivity([1.0; 3]).map_err(at)?.data, kernel.capacity(1.0).map_err(at)?.data))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let entry = |(e, data)| {
            let e: &Element = e;
            ElementMatrix::Block { nodes: &e.nodes, kinds: DofSet::TEMPERATURE, data }
        };
        let stiffness: Vec<ElementMatrix<'_>> = batch.iter().zip(computed.iter().map(|c| c.0.as_slice())).map(entry).collect();
        scatter.add(&mut k, layout, &stiffness)?;
        let mass: Vec<ElementMatrix<'_>> = batch.iter().zip(computed.iter().map(|c| c.1.as_slice())).map(entry).collect();
        scatter.add(&mut m, layout, &mass)?;
    }
    Ok((k, m))
}

/// A face of the fluid: its nodes' places in the cavity's node list and their coordinates.
pub(crate) struct Face {
    pub(crate) element: u32,
    pub(crate) nodes: Vec<usize>,
    pub(crate) xyz: Vec<[f64; 3]>,
}

impl Face {
    /// Its nodes in ascending order, the same from both sides.
    pub(crate) fn key(&self) -> Vec<usize> {
        let mut key = self.nodes.clone();
        key.sort_unstable();
        key
    }
}

/// The fluid of a cavity: its elements, its nodes and which of them are open.
pub(crate) struct Cavity {
    /// Ascending labels.
    pub(crate) nodes: Vec<u32>,
    pub(crate) place: BTreeMap<u32, usize>,
    pub(crate) xyz: Vec<[f64; 3]>,
    elements: Vec<Element>,
    pub(crate) layout: DofLayout,
    pub(crate) graph: NodeGraph,
    /// The nodes with a pressure to find, in a fill-reducing order.
    pub(crate) free: Vec<usize>,
    /// The parts that share no node, and those of them with no open node.
    pub(crate) parts: usize,
    pub(crate) uniform: usize,
    /// The diagonal of its bounding box.
    diagonal: f64,
    /// The longest distance between neighbouring nodes: an edge, or with a mid-side node the longer
    /// of its two halves (the mid-side node need not be central).
    pub(crate) spacing: f64,
    pub(crate) warnings: Vec<String>,
}

/// The warning for a fluid in `parts` parts that share no nodes.
pub(crate) fn separate_parts_warning(parts: usize) -> String {
    format!("the fluid is in {parts} parts that share no nodes: they are separate cavities, with a rigid wall between them")
}

impl Cavity {
    pub(crate) fn new(model: &Model, sound_speed: f64, region: Option<&str>, open: &[String], limits: &Limits) -> Result<Cavity> {
        Cavity::of(model, sound_speed, &fluid(model, region)?, open, limits)
    }

    /// The cavity of the elements `labels`, ascending.
    pub(crate) fn of(model: &Model, sound_speed: f64, labels: &[u32], open: &[String], limits: &Limits) -> Result<Cavity> {
        if !(sound_speed.is_finite() && sound_speed > 0.0) {
            return Err(Error::Invalid(format!("the speed of sound must be above zero, got {sound_speed}")));
        }
        let mut elements = Vec::new();
        for &label in labels {
            let e = model.element(label).ok_or_else(|| Error::Internal(format!("element {label} is missing")))?;
            elements.push((label, e.kind, &e.nodes));
        }
        let layout = DofLayout::uniform(elements.iter().flat_map(|e| e.2.iter().copied()), DofSet::TEMPERATURE);
        if layout.dofs() > limits.max_dofs {
            return Err(Error::Limit(format!("the cavity has {} pressures; the limit is {}", layout.dofs(), limits.max_dofs)));
        }
        let nodes: Vec<u32> = (0..layout.nodes()).filter_map(|s| layout.label(s)).collect();
        let place: BTreeMap<u32, usize> = nodes.iter().enumerate().map(|(i, n)| (*n, i)).collect();
        let xyz: Vec<[f64; 3]> = nodes
            .iter()
            .map(|n| model.node(*n).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {n} is missing"))))
            .collect::<Result<_>>()?;
        let elements: Vec<Element> = elements
            .into_iter()
            .map(|(label, kind, labels)| {
                let nodes: Vec<usize> = labels.iter().filter_map(|n| place.get(n).copied()).collect();
                let xyz = nodes.iter().filter_map(|i| xyz.get(*i).copied()).collect();
                Element { label, kind, nodes, xyz }
            })
            .collect();

        let open = open_nodes(model, open, &place)?;
        let store = limits.max_store_entries();
        // Bounded while it is built: a graph of repeated pairs is refused before it takes the memory.
        let rows: Vec<&[usize]> = elements.iter().map(|e| e.nodes.as_slice()).collect();
        let graph = NodeGraph::bounded(nodes.len(), &rows, store).map_err(|pairs| {
            Error::Limit(format!(
                "the cavity's matrices have more than {store} entries ({pairs} node pairs); refine less or raise max_factor_entries"
            ))
        })?;
        if graph.entries(&layout) > store {
            return Err(Error::Limit(format!("the cavity's matrices have more than {store} entries; refine less or raise max_factor_entries")));
        }
        let (parts, uniform) = parts(&graph, &open);
        if parts > MAX_PARTS {
            return Err(Error::Limit(format!(
                "the fluid is in {parts} separate parts; the limit is {MAX_PARTS} (are its elements joined at their nodes?)"
            )));
        }
        let mut warnings = Vec::new();
        if parts > 1 {
            warnings.push(separate_parts_warning(parts));
        }
        let free: Vec<usize> = fill_reducing_order(&xyz, &graph.adjacency).into_iter().filter(|i| !open.contains(i)).collect();
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &xyz {
            for ((l, h), v) in low.iter_mut().zip(&mut high).zip(p) {
                (*l, *h) = (l.min(*v), h.max(*v));
            }
        }
        let spacing = elements.iter().fold(0.0_f64, |longest, e| {
            e.kind.edges().iter().fold(longest, |longest, edge| match (edge.first(), edge.get(1)) {
                (Some(a), Some(b)) => match (e.xyz.get(*a), e.xyz.get(*b)) {
                    (Some(a), Some(b)) => {
                        let span = match edge.get(2).and_then(|m| e.xyz.get(*m)) {
                            Some(mid) if e.kind.is_quadratic() => distance(a, mid).max(distance(mid, b)),
                            _ if e.kind.is_quadratic() => 0.5 * distance(a, b),
                            _ => distance(a, b),
                        };
                        longest.max(span)
                    }
                    _ => longest,
                },
                _ => longest,
            })
        });
        Ok(Cavity { nodes, place, xyz, elements, layout, graph, free, parts, uniform, diagonal: distance(&low, &high), spacing, warnings })
    }

    /// K = ∫ ∇Nᵀ∇N dV and M = ∫ NᵀN dV over every node.
    pub(crate) fn matrices(&self) -> Result<(Csr, Csr)> {
        assemble(&self.elements, &self.layout, &self.graph)
    }

    /// Every face of every element, its normal out of the element.
    pub(crate) fn element_faces(&self) -> impl Iterator<Item = Face> + '_ {
        self.elements.iter().flat_map(|e| {
            e.kind.faces().iter().map(move |f| Face {
                element: e.label,
                nodes: f.iter().filter_map(|i| e.nodes.get(*i).copied()).collect(),
                xyz: f.iter().filter_map(|i| e.xyz.get(*i).copied()).collect(),
            })
        })
    }

    /// The warning of a mesh too coarse for the sound of speed `sound_speed` at `hz`.
    pub(crate) fn coarse(&self, sound_speed: f64, hz: f64) -> Option<String> {
        let finest = sound_speed / hz / self.spacing;
        (finest < NODES_PER_WAVELENGTH).then(|| {
            format!(
                "the mesh is coarse at {hz} Hz: {finest:.1} nodes a wavelength over its longest element edge, where {NODES_PER_WAVELENGTH} keep linear elements within about 2 %; refine, use quadratic elements or stop the sweep lower"
            )
        })
    }
}

/// The lowest acoustic modes of a cavity with rigid walls and open faces (the module docs).
pub fn solve_acoustic_modes(model: &Model, input: &AcousticInput, limits: &Limits) -> Result<AcousticResult> {
    fieldcraft_model::progress::check()?;
    let c = input.sound_speed;
    if !(1..=MAX_MODES).contains(&input.modes) {
        return Err(Error::Invalid(format!("the modes must be 1 to {MAX_MODES}, got {}", input.modes)));
    }
    let cavity = Cavity::new(model, c, input.region.as_deref(), &input.open, limits)?;
    // Each mode keeps one pressure per node: refused before anything is factored.
    let kept = input.modes.saturating_mul(cavity.nodes.len());
    if kept > limits.max_result_values {
        return Err(Error::Limit(format!(
            "{} modes of {} nodes keep {kept} values; the limit is {} (use fewer modes or nodes, or raise max_result_values)",
            input.modes,
            cavity.nodes.len(),
            limits.max_result_values
        )));
    }
    let (k, m) = cavity.matrices()?;
    let Cavity { nodes, free, parts: all, uniform, diagonal, spacing, mut warnings, .. } = cavity;
    // The modes that sound: every free node's but the uniform pressures.
    let available = free.len().saturating_sub(uniform);
    if available == 0 {
        return Err(Error::Invalid("every node of the cavity is open, or it has a single node: there is no pressure to ring".into()));
    }

    // Σ M_ij = ∫ (Σ N)² dV, the volume.
    let volume: f64 = m.val.iter().sum();
    let (k, m) = (restrict(&k, &free), restrict(&m, &free));
    let sigma = -(std::f64::consts::PI / diagonal).powi(2);
    if !sigma.is_finite() {
        return Err(Error::Invalid("the cavity has no size".into()));
    }
    let factor = factor_raw(&k.add_scaled(-sigma, &m)?, limits).map_err(factor_error)?;
    let wanted = Wanted { count: input.modes.min(available) + uniform, min: f64::NEG_INFINITY, max: f64::INFINITY };
    // As many equal modes as there are equal parts come out together.
    let block = BLOCK.max(all);
    let basis = lanczos_basis(limits, free.len());
    if block > basis {
        return Err(Error::Limit(format!("the fluid's {all} parts need a block of {block} Lanczos vectors; the store limit allows {basis}")));
    }
    let pairs = lanczos(&ShiftInvert { m: &m, factor: &factor }, sigma, wanted, block, basis, TOLERANCE)?;
    let factor_entries = factor.entries();
    drop(factor);

    // The uniform pressures are the lowest `uniform`, at zero to round-off beside |σ|.
    let still = pairs.values.iter().take(uniform).filter(|v| v.abs() <= TOLERANCE.sqrt() * sigma.abs()).count();
    if still < uniform {
        return Err(Error::NotConverged(format!("{still} of the {uniform} uniform pressures at 0 Hz were found")));
    }
    let hz = |lambda: f64| lambda.max(0.0).sqrt() * c / std::f64::consts::TAU;
    if let Some(s) = pairs.values.last().map(|top| top - 2.0 * TOLERANCE * (top - sigma)).filter(|s| *s > 0.0) {
        let check = factor_symmetric(&k.add_scaled(-s, &m)?, limits, Kind::Indefinite).map_err(factor_error)?;
        let below = check.inertia().negative;
        let found = pairs.values.iter().filter(|v| **v < s).count();
        if below != found {
            warnings.push(format!(
                "{} modes lie below {:.6e} Hz, and {} were found: ask for more modes",
                below.saturating_sub(uniform),
                hz(s),
                found.saturating_sub(uniform)
            ));
        }
    }

    let modes: Vec<AcousticMode> = pairs
        .values
        .iter()
        .zip(&pairs.vectors)
        .skip(uniform)
        .map(|(lambda, x)| {
            let largest = x.iter().copied().fold(0.0_f64, |a, v| if v.abs() > a.abs() { v } else { a });
            let scale = if largest == 0.0 { 1.0 } else { 1.0 / largest };
            let mut pressure = vec![0.0; nodes.len()];
            for (i, v) in free.iter().zip(x) {
                if let Some(p) = pressure.get_mut(*i) {
                    *p = v * scale;
                }
            }
            let frequency = hz(*lambda);
            let wavelength = c / frequency;
            AcousticMode { frequency, wavelength, nodes_per_wavelength: wavelength / spacing, pressure }
        })
        .collect();
    if modes.len() < input.modes {
        warnings.push(format!("found {} of the {} modes asked for", modes.len(), input.modes));
    }
    if let Some((i, mode)) = modes.iter().enumerate().find(|(_, m)| m.nodes_per_wavelength < NODES_PER_WAVELENGTH) {
        warnings.push(format!(
            "the mesh is coarse for mode {} and above: {:.1} nodes a wavelength over its longest element edge, where {NODES_PER_WAVELENGTH} keep linear elements within about 2 %; refine, or use quadratic elements",
            i + 1,
            mode.nodes_per_wavelength
        ));
    }
    let stats = Stats { dofs: nodes.len(), equations: free.len(), factor_entries, lanczos_vectors: pairs.basis };
    Ok(AcousticResult { nodes, modes, uniform, volume, stats, warnings })
}
