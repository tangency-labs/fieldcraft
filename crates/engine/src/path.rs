//! Read-only solid-field path sampling in SI. The spatial index retains only element labels
//! and conservative bounds, not copies of mesh coordinates or results. One cached index is
//! shared by session snapshots and reused while the exact result and its definition match.

use std::sync::{Arc, Weak};

use fieldcraft_fem::locate::{Bounds, Location, Work, bounds, locate};
use fieldcraft_model::{ElementKind, Model};

use crate::results::{Field, Pick};
use crate::{EngineError, Result, StepResult};

pub const MAX_POINTS: usize = 1000;
pub const MAX_SAMPLES: usize = 10_000;
const MAX_ELEMENTS: usize = 500_000;
const MAX_RESULT_NODES: usize = 2_000_000;
const MAX_INDEX_BYTES: usize = 96 * 1024 * 1024;
const MAX_CANDIDATES: usize = 4096;
const MAX_VISITS: usize = 2_000_000;
const MAX_WORK: usize = 4_000_000;
const MAX_BUILD_WORK: usize = 14_000_000;
const LEAF: usize = 8;

fn error(why: impl Into<String>) -> EngineError {
    EngineError::invalid("points", why)
}

#[derive(Debug, Clone)]
struct Entry {
    label: u32,
    bounds: Bounds,
}

#[derive(Debug, Clone)]
struct Branch {
    bounds: Bounds,
    start: usize,
    end: usize,
    children: Option<(usize, usize)>,
}

#[derive(Debug)]
pub struct Index {
    entries: Vec<Entry>,
    branches: Vec<Branch>,
}

/// One cache entry keeps at most 96 MiB of checked index allocations. A result's existing
/// nodal vectors are borrowed; queries separately cap result nodes, samples and total work.
#[derive(Debug, Clone, Default)]
pub struct Cache(Option<Cached>);

#[derive(Debug, Clone)]
struct Cached {
    result: Weak<StepResult>,
    definition: [u8; 32],
    index: Arc<Index>,
}

impl Cache {
    pub fn index(&mut self, model: &Model, result: &Arc<StepResult>, definition: [u8; 32]) -> Result<Arc<Index>> {
        if let Some(cached) = &self.0
            && cached.definition == definition
            && cached.result.upgrade().is_some_and(|r| Arc::ptr_eq(&r, result))
        {
            return Ok(cached.index.clone());
        }
        let index = Arc::new(Index::build(model, result.nodes())?);
        self.0 = Some(Cached { result: Arc::downgrade(result), definition, index: index.clone() });
        Ok(index)
    }
}

/// The last successful query, in SI and reference geometry. It is session view state,
/// not a model edit or journal entry. The exact result identity guards stale overlays.
#[derive(Debug, Clone)]
pub struct Plot {
    pub step: String,
    pub field: Field,
    pub pick: Pick,
    /// Original query mode, None for a result without modes (not a frequency or cavity step),
    /// even after the step is replaced.
    pub mode: Option<usize>,
    pub points: Vec<[f64; 3]>,
    pub distance: Vec<f64>,
    pub xyz: Vec<[f64; 3]>,
    pub values: Vec<Option<f64>>,
    pub elements: Vec<Option<u32>>,
    /// At most 10000 triples; the exact accepted location, for deformation of the overlay.
    pub natural: Vec<Option<[f64; 3]>>,
    pub result: Weak<StepResult>,
    /// A fatigue field's other inputs when it was sampled ([`crate::fatigue::inputs`]): an edit of
    /// the assessment or of a material's fatigue data keeps the result current but changes the
    /// field. `None` for every other field.
    pub fatigue: Option<String>,
}

/// A background path query returns the sum it sampled as well as the plot. The plot
/// keeps only a weak reference to its result, which may exist only on the worker.
pub struct Update {
    plot: Option<Arc<Plot>>,
    index: Cache,
    sum: Option<crate::combination::Combined>,
}

impl crate::Session {
    pub fn take_path_update(&mut self) -> Update {
        let plot = self.path_plot.take();
        let sum = plot.as_ref().and_then(|p| self.combined.remove(&p.step));
        Update { plot, index: std::mem::take(&mut self.path_index), sum }
    }

    pub fn apply_path_update(&mut self, update: Update) {
        self.path_plot = update.plot;
        self.path_index = update.index;
        if let (Some(plot), Some(sum)) = (&self.path_plot, update.sum) {
            self.combined.insert(plot.step.clone(), sum);
        }
        self.settle_combinations();
    }
}

impl Plot {
    /// Whether the plot still shows the session's state: the same result of its step and, for a
    /// fatigue field, the same assessment and fatigue data.
    pub fn current(&self, session: &crate::Session) -> bool {
        session.result(&self.step).is_some_and(|r| self.result.upgrade().is_some_and(|a| Arc::ptr_eq(&a, r)))
            && self.fatigue.as_ref().is_none_or(|was| *was == crate::fatigue::inputs(&session.model, &self.step))
    }

    /// The stored reference station plus the displayed frame/mode's interpolated displacement.
    /// `factor` is the existing viewport deformation scale * deformation_unit * animation swing.
    /// No guessed extrapolation is drawn across gaps; unrelated/stale views have no overlay.
    pub fn displayed_point(&self, session: &crate::Session, index: usize, display_step: &str, pick: Pick, factor: f64) -> Option<[f64; 3]> {
        if !self.current(session) {
            return None;
        }
        self.station(session, index, display_step, pick, factor)
    }

    /// [`Plot::displayed_point`] for a plot already known to be [`Plot::current`]: a caller that
    /// draws many stations checks once, since the check of a fatigue plot serialises the whole
    /// assessment and the materials' data.
    pub fn station(&self, session: &crate::Session, index: usize, display_step: &str, pick: Pick, factor: f64) -> Option<[f64; 3]> {
        if display_step != self.step || !factor.is_finite() {
            return None;
        }
        let point = *self.xyz.get(index)?;
        if factor == 0.0 {
            return Some(point);
        }
        let result = self.result.upgrade()?;
        let displacement = crate::results::displacements(&result, pick).ok()?;
        let label = self.elements.get(index).copied().flatten()?;
        let natural = self.natural.get(index).copied().flatten()?;
        let element = session.model.element(label)?;
        let shape = fieldcraft_fem::Basis::of(element.kind).eval(natural);
        let mut offset = [0.0; 3];
        for (n, node) in shape.values().iter().zip(&element.nodes) {
            if *n == 0.0 {
                continue;
            }
            let k = result.nodes().binary_search(node).ok()?;
            let value = displacement.get(k)?;
            if value.iter().any(|v| !v.is_finite()) {
                return None;
            }
            for a in 0..3 {
                offset[a] += n * value[a];
            }
        }
        let shown = [0, 1, 2].map(|k| point[k] + factor * offset[k]);
        shown.iter().all(|v| v.is_finite()).then_some(shown)
    }
}

/// Map a genuine displayed face-triangle hit back to its element's reference surface.
/// Barycentric interpolation is in *natural* coordinates, then the full FE map is evaluated:
/// quadratic surface picks stay on the FE face instead of its piecewise-linear drawing chord.
pub fn reference_surface_point(model: &Model, label: u32, triangle_nodes: [u32; 3], barycentric: [f64; 3]) -> Option<[f64; 3]> {
    let tolerance = 256.0 * f64::EPSILON;
    if barycentric.iter().any(|v| !v.is_finite() || *v < -tolerance || *v > 1.0 + tolerance)
        || (barycentric.iter().sum::<f64>() - 1.0).abs() > tolerance
    {
        return None;
    }
    let element = model.element(label)?;
    let basis = fieldcraft_fem::Basis::of(element.kind);
    if basis.dim() != 3 || element.nodes.len() != basis.count() {
        return None;
    }
    let mut natural = [0.0; 3];
    for (node, weight) in triangle_nodes.iter().zip(barycentric) {
        let i = element.nodes.iter().position(|n| n == node)?;
        let xi = basis.nodes().get(i)?;
        for k in 0..3 {
            natural[k] += weight * xi[k];
        }
    }
    let shape = basis.eval(natural);
    let origin = model.node(*element.nodes.first()?)?.xyz;
    let mut offset = [0.0; 3];
    for (n, node) in shape.values().iter().zip(&element.nodes) {
        let p = model.node(*node)?.xyz;
        for k in 0..3 {
            offset[k] += n * (p[k] - origin[k]);
        }
    }
    let point = [0, 1, 2].map(|k| origin[k] + offset[k]);
    point.iter().all(|v| v.is_finite()).then_some(point)
}

fn geometry(model: &Model, label: u32) -> Result<(ElementKind, [[f64; 3]; 27], usize)> {
    let element = model.elements().get(&label).ok_or_else(|| error("path index element is missing; rebuild the result"))?;
    let mut xyz = [[0.0; 3]; 27];
    if element.nodes.len() > xyz.len() {
        return Err(error("path element node count exceeds the supported basis"));
    }
    for (out, node) in xyz.iter_mut().zip(&element.nodes) {
        *out = model.nodes().get(node).ok_or_else(|| error("path element refers to a missing mesh node"))?.xyz;
    }
    Ok((element.kind, xyz, element.nodes.len()))
}

impl Index {
    fn build(model: &Model, nodes: &[u32]) -> Result<Self> {
        fieldcraft_model::progress::check()?;
        if model.elements().len() > MAX_ELEMENTS || nodes.len() > MAX_RESULT_NODES {
            return Err(error(format!(
                "path index supports at most {MAX_ELEMENTS} mesh elements and {MAX_RESULT_NODES} result nodes; use a smaller model"
            )));
        }
        if nodes.windows(2).any(|w| matches!(w,[a,b] if a>=b)) {
            return Err(error("path result node labels must be strictly increasing"));
        }
        let count = model.elements().len();
        // Balanced splits of a range larger than 8 leave at least 4 elements per leaf.
        let max_branches = count.div_ceil(LEAF / 2).saturating_mul(2).max(1);
        let bytes = count
            .checked_mul(std::mem::size_of::<Entry>())
            .and_then(|b| max_branches.checked_mul(std::mem::size_of::<Branch>()).and_then(|n| n.checked_add(b)));
        if bytes.is_none_or(|b| b > MAX_INDEX_BYTES) {
            return Err(error("path index memory limit exceeded; use a smaller model"));
        }
        let mut entries = Vec::new();
        entries.try_reserve_exact(count).map_err(|_| error("not enough memory for the bounded path index"))?;
        fieldcraft_model::progress::stage("Path index bounds", Some(count as f64), "elements");
        let mut remaining_build_work = MAX_BUILD_WORK;
        for (i, (&label, element)) in model.elements().iter().enumerate() {
            if i.is_multiple_of(128) {
                fieldcraft_model::progress::check()?;
                fieldcraft_model::progress::count(i as f64);
            }
            // Shells, beams, rods and 2D elements carry no volume to locate a point in: a solid
            // model with a shell skin or a beam stiffener samples its solids only.
            if fieldcraft_fem::Basis::of(element.kind).dim() != 3 || !element.nodes.iter().all(|n| nodes.binary_search(n).is_ok()) {
                continue;
            }
            let (kind, xyz, len) = geometry(model, label)?;
            remaining_build_work = remaining_build_work
                .checked_sub(if kind == ElementKind::Hex20 { 28 } else { 1 })
                .ok_or_else(|| error("path index construction work limit reached; use a smaller model"))?;
            let enclosure =
                bounds(kind, xyz.get(..len).ok_or_else(|| error("invalid path node count"))?).map_err(|e| error(format!("element {label}: {e}")))?;
            entries.push(Entry { label, bounds: enclosure });
        }
        if entries.is_empty() {
            return Err(error("the solved step has no supported solid elements with complete nodal data"));
        }
        let mut index = Self { entries, branches: Vec::new() };
        index.branches.try_reserve_exact(max_branches).map_err(|_| error("not enough memory for the bounded path index"))?;
        fieldcraft_model::progress::stage("Path index hierarchy", Some(index.entries.len() as f64), "elements");
        index.split(0, index.entries.len(), 0)?;
        fieldcraft_model::progress::check()?;
        Ok(index)
    }

    fn split(&mut self, start: usize, end: usize, depth: usize) -> Result<usize> {
        fieldcraft_model::progress::check()?;
        if depth > 20 {
            return Err(error("path index depth limit reached"));
        }
        let range = self.entries.get(start..end).filter(|e| !e.is_empty()).ok_or_else(|| error("invalid path index range"))?;
        let first = range.first().ok_or_else(|| error("empty path index range"))?;
        let enclosure = range.iter().skip(1).fold(first.bounds, |a, b| a.union(b.bounds));
        let id = self.branches.len();
        self.branches.push(Branch { bounds: enclosure, start, end, children: None });
        if end - start > LEAF {
            let axis = (0..3).max_by(|a, b| (enclosure.max[*a] - enclosure.min[*a]).total_cmp(&(enclosure.max[*b] - enclosure.min[*b]))).unwrap_or(0);
            let mid = start + (end - start) / 2;
            let range = self.entries.get_mut(start..end).ok_or_else(|| error("invalid path index split"))?;
            let center = |entry: &Entry| entry.bounds.min[axis] + (entry.bounds.max[axis] - entry.bounds.min[axis]) * 0.5;
            range.select_nth_unstable_by(mid - start, |a, b| center(a).total_cmp(&center(b)).then_with(|| a.label.cmp(&b.label)));
            let left = self.split(start, mid, depth + 1)?;
            let right = self.split(mid, end, depth + 1)?;
            self.branches.get_mut(id).ok_or_else(|| error("invalid path index branch"))?.children = Some((left, right));
        } else {
            fieldcraft_model::progress::count(end as f64);
        }
        Ok(id)
    }

    fn candidates(&self, point: [f64; 3], visits: &mut usize) -> Result<Vec<u32>> {
        let mut stack = Vec::with_capacity(22);
        stack.push(0);
        let mut candidates = Vec::new();
        while let Some(id) = stack.pop() {
            if (*visits).is_multiple_of(256) {
                fieldcraft_model::progress::check()?;
            }
            *visits = visits
                .checked_add(1)
                .filter(|v| *v <= MAX_VISITS)
                .ok_or_else(|| error("path index traversal limit reached; reduce samples or split the path"))?;
            let branch = self.branches.get(id).ok_or_else(|| error("invalid path index branch"))?;
            if !branch.bounds.contains_near(point) {
                continue;
            }
            if let Some((left, right)) = branch.children {
                stack.push(right);
                stack.push(left);
            } else {
                for entry in self.entries.get(branch.start..branch.end).ok_or_else(|| error("invalid path index leaf"))? {
                    if entry.bounds.contains_near(point) {
                        if candidates.len() >= MAX_CANDIDATES {
                            return Err(error("too many overlapping path elements; refine the model or move the path"));
                        }
                        candidates.push(entry.label);
                    }
                }
            }
        }
        // First containing candidate is the lowest label, independent of BVH traversal.
        candidates.sort_unstable();
        Ok(candidates)
    }

    /// The lowest-labelled element containing `point`, its node count and the location in it.
    fn find(&self, model: &Model, point: [f64; 3], work: &mut Work, visits: &mut usize) -> Result<Option<(u32, usize, Location)>> {
        for label in self.candidates(point, visits)? {
            fieldcraft_model::progress::check()?;
            let (kind, xyz, len) = geometry(model, label)?;
            if let Some(location) = locate(kind, xyz.get(..len).ok_or_else(|| error("invalid path node count"))?, point, work)
                .map_err(|e| error(format!("element {label}: {e}")))?
            {
                return Ok(Some((label, len, location)));
            }
        }
        Ok(None)
    }

    /// Locate every point, under one work budget and one progress stage, and read a value off
    /// each located element with `value(label, node count, location)`: `None` outside the solid
    /// elements.
    fn locate_all<T>(
        &self,
        model: &Model,
        points: &[[f64; 3]],
        mut value: impl FnMut(u32, usize, Location) -> Result<T>,
    ) -> Result<Vec<Option<(u32, Location, T)>>> {
        let mut work = Work::new(MAX_WORK);
        let mut visits = 0;
        let mut out = Vec::with_capacity(points.len());
        fieldcraft_model::progress::stage("Sampling path", Some(points.len() as f64), "stations");
        for (i, &point) in points.iter().enumerate() {
            fieldcraft_model::progress::check()?;
            if i.is_multiple_of(16) {
                fieldcraft_model::progress::count(i as f64);
            }
            out.push(match self.find(model, point, &mut work, &mut visits)? {
                Some((label, len, location)) => Some((label, location, value(label, len, location)?)),
                None => None,
            });
        }
        fieldcraft_model::progress::check()?;
        fieldcraft_model::progress::count(points.len() as f64);
        Ok(out)
    }

    /// A nodal scalar field (`values`, one per result node) at the nodes of element `label`,
    /// interpolated at `location`; undefined where a contributing node has no value.
    fn scalar(model: &Model, nodes: &[u32], values: &[f64], label: u32, len: usize, location: Location) -> Result<Option<f64>> {
        let element = model.elements().get(&label).ok_or_else(|| error("path element missing"))?;
        let mut nodal = [0.0; 27];
        for (out, n) in nodal.iter_mut().zip(&element.nodes) {
            *out = nodes.binary_search(n).ok().and_then(|k| values.get(k)).copied().unwrap_or(f64::NAN);
        }
        Ok(location.interpolate(nodal.get(..len).ok_or_else(|| error("invalid path field count"))?))
    }

    /// The six stress components interpolated at `location` from an element's nodal tensors;
    /// `None` where a contributing node has no value.
    fn tensor(values: &[[f64; 6]], location: Location) -> Result<Option<[f64; 6]>> {
        let mut component = [0.0; 27];
        let mut tensor = [0.0; 6];
        for (c, out) in tensor.iter_mut().enumerate() {
            for (slot, t) in component.iter_mut().zip(values) {
                *slot = t[c];
            }
            match location.interpolate(component.get(..values.len()).ok_or_else(|| error("invalid path field count"))?) {
                Some(v) => *out = v,
                None => return Ok(None),
            }
        }
        Ok(Some(tensor))
    }

    /// The factor of safety at `location` of element `label`: its yield strength over the von
    /// Mises value of the interpolated nodal stresses, ∞ where that is 0. Von Mises is nonlinear
    /// in the stress and quadratic shape functions go negative, so neither it nor the factor is
    /// interpolated; nor is the yield strength, which is the element's.
    fn safety_factor(model: &Model, nodes: &[u32], stress: &[[f64; 6]], yield_strength: f64, label: u32, location: Location) -> Result<Option<f64>> {
        let element = model.elements().get(&label).ok_or_else(|| error("path element missing"))?;
        let mut nodal = [[f64::NAN; 6]; 27];
        for (out, n) in nodal.iter_mut().zip(&element.nodes) {
            if let Some(t) = nodes.binary_search(n).ok().and_then(|k| stress.get(k)) {
                *out = *t;
            }
        }
        let tensor = Self::tensor(nodal.get(..element.nodes.len()).ok_or_else(|| error("invalid path field count"))?, location)?;
        Ok(tensor.map(|t| yield_strength / fieldcraft_fem::von_mises(&t)))
    }

    #[cfg(test)]
    fn station(
        &self,
        model: &Model,
        nodes: &[u32],
        values: &[f64],
        point: [f64; 3],
        work: &mut Work,
        visits: &mut usize,
    ) -> Result<(Option<u32>, Option<f64>, Option<[f64; 3]>)> {
        let Some((label, len, location)) = self.find(model, point, work, visits)? else { return Ok((None, None, None)) };
        Ok((Some(label), Self::scalar(model, nodes, values, label, len, location)?, Some(location.natural)))
    }

    /// The enclosure of every indexed solid element.
    pub fn bounds(&self) -> Option<Bounds> {
        self.branches.first().map(|b| b.bounds)
    }

    /// An element-wise tensor field interpolated at `points` with the containing element's shape
    /// functions: `nodal` gives an element's tensors at its own nodes, in its node order (each
    /// element's own extrapolated stresses, not the average over its neighbours, so a jump at a
    /// material or thickness change is kept). The element and the tensor, or `None` outside the
    /// solid elements or in an element `nodal` has no complete values for.
    pub fn tensors<'a>(
        &self,
        model: &Model,
        points: &[[f64; 3]],
        nodal: impl Fn(u32) -> Option<&'a [[f64; 6]]>,
    ) -> Result<Vec<Option<(u32, [f64; 6])>>> {
        let located = self.locate_all(model, points, |label, len, location| {
            let Some(values) = nodal(label).filter(|values| values.len() == len) else { return Ok(None) };
            Self::tensor(values, location)
        })?;
        Ok(located.into_iter().map(|at| at.and_then(|(label, _, tensor)| tensor.map(|t| (label, t)))).collect())
    }

    pub fn sample(
        &self,
        model: &Model,
        result: &Arc<StepResult>,
        field: Field,
        pick: Pick,
        points: Vec<[f64; 3]>,
        samples: usize,
        values: &[f64],
    ) -> Result<Plot> {
        if values.len() != result.nodes().len() {
            return Err(error("the selected field does not have one value per result node"));
        }
        let safety = (field == Field::SafetyFactor).then(|| crate::results::stresses_and_yields(model, result, pick)).transpose()?;
        let (distance, xyz) = stations(&points, samples)?;
        let mut plot = Plot {
            step: result.step().into(),
            field,
            pick,
            mode: result.kind().modes().map(|_| pick.mode),
            points,
            distance,
            values: Vec::with_capacity(samples),
            elements: Vec::with_capacity(samples),
            natural: Vec::with_capacity(samples),
            xyz,
            result: Arc::downgrade(result),
            fatigue: field.is_fatigue().then(|| crate::fatigue::inputs(model, result.step())),
        };
        let nodes = result.nodes();
        let sampled = self.locate_all(model, &plot.xyz, |label, len, location| match &safety {
            Some((stress, yields)) => match yields.get(&label) {
                Some(&y) => Self::safety_factor(model, nodes, stress, y, label, location),
                None => Ok(None),
            },
            None => Self::scalar(model, nodes, values, label, len, location),
        })?;
        for at in sampled {
            plot.elements.push(at.as_ref().map(|(label, _, _)| *label));
            plot.values.push(at.as_ref().and_then(|(_, _, value)| *value));
            plot.natural.push(at.map(|(_, location, _)| location.natural));
        }
        Ok(plot)
    }
}

/// Equally spaced reference-coordinate arc-length stations. Zero-length segments are skipped;
/// an entirely coincident path is refused. Endpoint coordinates are preserved exactly.
pub fn stations(points: &[[f64; 3]], samples: usize) -> Result<(Vec<f64>, Vec<[f64; 3]>)> {
    if !(2..=MAX_POINTS).contains(&points.len()) || !(2..=MAX_SAMPLES).contains(&samples) || points.iter().flatten().any(|v| !v.is_finite()) {
        return Err(error(format!("use 2 to {MAX_POINTS} finite polyline points and 2 to {MAX_SAMPLES} samples")));
    }
    let mut length = Vec::with_capacity(points.len());
    length.push(0.0);
    let mut total = 0.0;
    for pair in points.windows(2) {
        if let [a, b] = pair {
            total += libm::hypot(libm::hypot(b[0] - a[0], b[1] - a[1]), b[2] - a[2]);
            length.push(total);
        }
    }
    if !(total > 0.0 && total.is_finite()) {
        return Err(error("path must have a finite, nonzero arc length"));
    }
    let mut distance = Vec::with_capacity(samples);
    let mut xyz = Vec::with_capacity(samples);
    let mut segment = 1;
    for i in 0..samples {
        let d = if i + 1 == samples { total } else { total * (i as f64 / (samples - 1) as f64) };
        while segment + 1 < length.len() && length.get(segment).is_some_and(|v| *v <= d) {
            segment += 1;
        }
        let a = points.get(segment - 1).ok_or_else(|| error("invalid path segment"))?;
        let b = points.get(segment).ok_or_else(|| error("invalid path segment"))?;
        let start = length.get(segment - 1).copied().ok_or_else(|| error("invalid path length"))?;
        let end = length.get(segment).copied().ok_or_else(|| error("invalid path length"))?;
        let t = if end > start { (d - start) / (end - start) } else { 0.0 };
        let point = if i == 0 {
            *points.first().ok_or_else(|| error("empty path"))?
        } else if i + 1 == samples {
            *points.last().ok_or_else(|| error("empty path"))?
        } else {
            [0, 1, 2].map(|k| a[k] * (1.0 - t) + b[k] * t)
        };
        if point.iter().any(|v| !v.is_finite()) {
            return Err(error("path station coordinates overflow"));
        }
        distance.push(d);
        xyz.push(point);
    }
    Ok((distance, xyz))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polyline_stations_follow_arc_length_and_preserve_endpoints() {
        let points = [[0.0; 3], [0.0; 3], [3.0, 0.0, 0.0], [3.0, 4.0, 0.0], [3.0, 4.0, 0.0]];
        let (distance, xyz) = stations(&points, 8).unwrap();
        assert_eq!(distance, vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]);
        assert_eq!(xyz[0], points[0]);
        assert_eq!(xyz[3], points[2]);
        assert_eq!(xyz[7], points[4]);
        assert_eq!(xyz[5], [3.0, 2.0, 0.0]);
        assert!(stations(&[[0.0; 3]; 2], 5).is_err());
        assert!(stations(&points, MAX_SAMPLES + 1).is_err());
        assert!(stations(&vec![[0.0; 3]; MAX_POINTS + 1], 5).is_err());
        assert!(stations(&[[0.0; 3], [f64::NAN; 3]], 5).is_err());
        assert!(stations(&[[-f64::MAX; 3], [f64::MAX; 3]], 5).is_err());
    }

    #[test]
    fn deterministic_overlap_undefined_values_and_bounded_candidate_work() {
        let mut model = Model::default();
        for (i, p) in fieldcraft_fem::Basis::Hex8.nodes().iter().enumerate() {
            model.set_node(i as u32 + 1, *p).unwrap();
        }
        let nodes: Vec<_> = (1..=8).collect();
        model.set_element(17, ElementKind::Hex8, nodes.clone()).unwrap();
        model.set_element(3, ElementKind::Hex8, nodes.clone()).unwrap();
        let index = Index::build(&model, &nodes).unwrap();
        let found = index.station(&model, &nodes, &[2.0; 8], [0.0; 3], &mut Work::new(100), &mut 0).unwrap();
        assert_eq!(found, (Some(3), Some(2.0), Some([0.0; 3])));
        let unknown = index.station(&model, &nodes, &[f64::NAN; 8], [0.0; 3], &mut Work::new(100), &mut 0).unwrap();
        assert_eq!(unknown, (Some(3), None, Some([0.0; 3])));
        assert!(index.station(&model, &nodes, &[2.0; 8], [0.0; 3], &mut Work::new(0), &mut 0).is_err());
        let mut visits = MAX_VISITS;
        assert!(index.candidates([0.0; 3], &mut visits).is_err());
        for label in 1..=MAX_CANDIDATES as u32 + 1 {
            model.set_element(label, ElementKind::Hex8, nodes.clone()).unwrap();
        }
        let index = Index::build(&model, &nodes).unwrap();
        assert!(index.candidates([0.0; 3], &mut 0).unwrap_err().to_string().contains("overlapping"));
        assert!(Index::build(&model, &[2, 1]).unwrap_err().to_string().contains("increasing"));
    }

    #[test]
    fn shells_beams_and_rods_beside_solids_are_left_out_of_the_index() {
        let mut model = Model::default();
        for (i, p) in fieldcraft_fem::Basis::Hex8.nodes().iter().enumerate() {
            model.set_node(i as u32 + 1, *p).unwrap();
        }
        let nodes: Vec<_> = (1..=8).collect();
        // A shell skin on the bottom face, a beam and a rod along its edges, labelled below the
        // solid so they would come first in label order.
        model.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        model.set_element(2, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        model.set_element(3, ElementKind::Beam2, vec![1, 2]).unwrap();
        model.set_element(4, ElementKind::Rod2, vec![2, 3]).unwrap();
        model.set_element(5, ElementKind::Hex8, nodes.clone()).unwrap();
        let index = Index::build(&model, &nodes).unwrap();
        assert_eq!(index.entries.iter().map(|e| e.label).collect::<Vec<_>>(), vec![5]);
        // A point on the shell's face is located in the solid, never the shell.
        let found = index.station(&model, &nodes, &[2.0; 8], [0.0, 0.0, -1.0], &mut Work::new(1000), &mut 0).unwrap();
        assert_eq!((found.0, found.1), (Some(5), Some(2.0)));
        // Only non-solid elements: a named refusal, not an empty plot.
        model.remove_element(5).unwrap();
        assert!(Index::build(&model, &nodes).unwrap_err().to_string().contains("no supported solid elements"));
    }

    #[test]
    fn curved_display_face_pick_maps_natural_coordinates_not_the_drawing_chord() {
        let kind = ElementKind::Hex20;
        let basis = fieldcraft_fem::Basis::of(kind);
        let mut model = Model::default();
        for (i, [r, s, t]) in basis.nodes().iter().enumerate() {
            model.set_node(i as u32 + 1, [*r, s + r - (1.0 - r * r), *t]).unwrap();
        }
        model.set_element(1, kind, (1..=20).collect()).unwrap();
        let bary = [1.0 / 3.0; 3];
        let point = reference_surface_point(&model, 1, [1, 9, 12], bary).unwrap();
        let xi = [-2.0 / 3.0, -2.0 / 3.0, -1.0];
        let expected = [xi[0], xi[1] + xi[0] - (1.0 - xi[0] * xi[0]), xi[2]];
        assert!((0..3).all(|k| (point[k] - expected[k]).abs() < 1e-12));
        let chord = [1, 9, 12].map(|n| model.node(n).unwrap().xyz[1]).iter().sum::<f64>() / 3.0;
        assert!((point[1] - chord).abs() > 0.1);
        assert!(reference_surface_point(&model, 1, [1, 9, 999], bary).is_none());
        assert!(reference_surface_point(&model, 1, [1, 9, 12], [f64::NAN; 3]).is_none());
        assert!(reference_surface_point(&model, 1, [1, 9, 12], [2.0, -1.0, 0.0]).is_none());
    }

    /// Hex20 centre, shape functions negative at the corners: the factor is Sy over the von Mises
    /// stress of the interpolated tensor, not a nodal factor.
    #[test]
    fn hex20_factor_of_safety_is_from_the_interpolated_stress() {
        let kind = ElementKind::Hex20;
        let basis = fieldcraft_fem::Basis::of(kind);
        let mut model = Model::default();
        for (i, p) in basis.nodes().iter().enumerate() {
            model.set_node(i as u32 + 1, *p).unwrap();
        }
        let nodes: Vec<_> = (1..=20).collect();
        model.set_element(1, kind, nodes.clone()).unwrap();
        let index = Index::build(&model, &nodes).unwrap();
        let (_, _, location) = index.find(&model, [0.0; 3], &mut Work::new(100), &mut 0).unwrap().unwrap();
        // Sy = 2; σ_xx is 2 at the 8 corners and 0.2 at the 12 mid-sides. At the centre N is -1/4
        // at each corner and 1/4 at each mid-side: σ_xx = 8(-1/4)(2) + 12(1/4)(0.2) = -3.4,
        // uniaxial, so σ_vm = 3.4 and the factor is 2/3.4.
        let mut stress = [[0.2, 0.0, 0.0, 0.0, 0.0, 0.0]; 20];
        stress[..8].fill([2.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        let factor = Index::safety_factor(&model, &nodes, &stress, 2.0, 1, location).unwrap().unwrap();
        assert!((factor - 2.0 / 3.4).abs() < 1e-12, "{factor}");

        let infinite = Index::safety_factor(&model, &nodes, &[[0.0; 6]; 20], 2.0, 1, location).unwrap().unwrap();
        assert_eq!(infinite, f64::INFINITY);
    }
}
