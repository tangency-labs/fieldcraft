//! Bone that grows where it is loaded and withers where it is not ([`solve_remodelling`]).
//!
//! In the strain-adaptive theory (R. Huiskes, H. Weinans, H. J. Grootenboer, M. Dalstra, B. Fudala,
//! T. J. Slooff, "Adaptive bone-remodeling theory applied to prosthetic-design analysis",
//! *J. Biomech.* 20:1135–1150, 1987; H. Weinans, R. Huiskes, H. J. Grootenboer, "The behavior of
//! adaptive bone-remodeling simulation models", *J. Biomech.* 25:1425–1441, 1992) bone cells sense
//! the strain energy per mass S and change the apparent density ρ until it has its homeostatic
//! value k, with a lazy zone of relative half-width s in which nothing happens:
//!
//! ```text
//! dρ/dt = B (S − (1 + s) k)   where S > (1 + s) k,
//!         B (S − (1 − s) k)   where S < (1 − s) k,    0 in between,
//! S = Σ wᵢ Uᵢ / (ρ Σ wᵢ)
//! ```
//!
//! Uᵢ is the strain energy density under load case i and wᵢ how often it comes. The stiffness
//! follows the density, E = E₀ (ρ/ρ₀)^γ with γ near 3 (D. R. Carter, W. C. Hayes, "The compressive
//! behavior of bone as a two-phase porous structure", *J. Bone Joint Surg. Am.* 59:954–962, 1977),
//! at a constant Poisson's ratio.
//!
//! The density is a field on the nodes: with one density per element and γ > 1 the elements run to a
//! checkerboard of full and empty ones, which the node-based form avoids (C. R. Jacobs,
//! M. E. Levenston, G. S. Beaupré, J. C. Simo, D. R. Carter, "Numerical instabilities in bone
//! remodeling simulations: the advantages of a node-based finite element approach", *J. Biomech.*
//! 28:449–459, 1995). S at a node is that of the mean stress around it in bone of the node's own
//! density. The mean of the energy itself would not do: across an element, which strains evenly,
//! the denser side takes more of it, and ripples from node to node would grow.
//!
//! In time each increment is a backward Euler step at every node with the stress held: S then
//! follows ρ^−(γ+1), so the step is one equation in the new density, which has one root and never
//! passes the balance whatever the increment.

use std::collections::BTreeSet;

use fieldcraft_model::{Load, Model, Procedure, progress};

use crate::analysis::{Setup, Stats, budget, ignored_dashpots, pattern, reduction};
use crate::graded::{Part, Structure, gather, of_parts, parts, region_nodes, rest};
use crate::system::{Elem, InitialState, Mesh, inelastic_warnings, loads};
use crate::{Error, Limits, Result};

/// Most load cases.
const MAX_CASES: usize = 50;
/// Most time increments.
pub const MAX_INCREMENTS: usize = 10_000;
/// Most halvings of the interval a node's new density lies in, which end at round-off: enough from any two numbers.
const HALVINGS: usize = 2200;
/// A node is in balance within this share of the homeostatic stimulus.
const BALANCE: f64 = 0.01;

/// A static step and how often its loads come, against the others.
#[derive(Debug, Clone, PartialEq)]
pub struct LoadCase {
    pub step: String,
    pub weight: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RemodellingInput {
    /// The elements of bone.
    pub set: String,
    pub cases: Vec<LoadCase>,
    /// The density at which the bone has its material's Young's modulus, kg/m³.
    pub reference_density: f64,
    /// γ in E ∝ ρ^γ.
    pub exponent: f64,
    /// The density at the start, and the least and the most it may have, kg/m³.
    pub start_density: f64,
    pub least_density: f64,
    pub most_density: f64,
    /// k, the strain energy per mass in balance, J/kg.
    pub stimulus: f64,
    /// s, the half-width of the lazy zone relative to k.
    pub lazy: f64,
    /// B, kg/m³ per J/kg and unit of time.
    pub rate: f64,
    /// How long, in the rate's unit of time.
    pub duration: f64,
    pub increments: usize,
}

/// The bone after one increment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RemodellingIncrement {
    pub time: f64,
    /// kg; over the section's thickness, or the full circle, in 2D.
    pub mass: f64,
    /// The largest change of a node's density in the increment, kg/m³.
    pub change: f64,
    /// Nodes neither in balance nor at the least or most density, at the increment's start.
    pub active: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RemodellingResult {
    pub start_mass: f64,
    pub increments: Vec<RemodellingIncrement>,
    /// Whether every node came to balance or to a bound, which ends the analysis.
    pub settled: bool,
    /// The labels of the bone's nodes, ascending; the rest is per node.
    pub nodes: Vec<u32>,
    pub density: Vec<f64>,
    /// S at the last solve, J/kg.
    pub stimulus: Vec<f64>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

impl RemodellingInput {
    fn check(&self) -> Result<()> {
        for (what, v) in [
            ("reference density", self.reference_density),
            ("exponent", self.exponent),
            ("start density", self.start_density),
            ("least density", self.least_density),
            ("most density", self.most_density),
            ("homeostatic stimulus", self.stimulus),
            ("rate", self.rate),
            ("duration", self.duration),
        ] {
            if !(v > 0.0 && v.is_finite()) {
                return Err(Error::Invalid(format!("the {what} must be a positive number, got {v}")));
            }
        }
        if !(self.least_density <= self.start_density && self.start_density <= self.most_density) {
            return Err(Error::Invalid(format!(
                "the start density {} kg/m³ is outside the bounds {} to {} kg/m³",
                self.start_density, self.least_density, self.most_density
            )));
        }
        if !(0.0..1.0).contains(&self.lazy) {
            return Err(Error::Invalid(format!("the lazy zone is a share of the homeostatic stimulus from 0 up to 1, got {}", self.lazy)));
        }
        if self.increments == 0 || self.increments > MAX_INCREMENTS {
            return Err(Error::Limit(format!("{} increments; from 1 to {MAX_INCREMENTS}", self.increments)));
        }
        if self.cases.is_empty() || self.cases.len() > MAX_CASES {
            return Err(Error::Limit(format!("{} load cases; from 1 to {MAX_CASES}", self.cases.len())));
        }
        if let Some(c) = self.cases.iter().find(|c| !(c.weight > 0.0 && c.weight.is_finite())) {
            return Err(Error::Invalid(format!("load case `{}`: the weight must be a positive number, got {}", c.step, c.weight)));
        }
        Ok(())
    }

    /// The density `rho` within the bounds, which a quadratic element's shape functions may leave between its nodes.
    fn bounded(&self, rho: f64) -> f64 {
        rho.clamp(self.least_density, self.most_density)
    }

    /// E/E₀ at the density `rho`.
    fn share(&self, rho: f64) -> f64 {
        libm::pow(self.bounded(rho) / self.reference_density, self.exponent)
    }

    /// The edge of the lazy zone the stimulus `s` lies beyond; `None` inside.
    fn beyond(&self, s: f64) -> Option<f64> {
        let (low, high) = ((1.0 - self.lazy) * self.stimulus, (1.0 + self.lazy) * self.stimulus);
        if s > high {
            Some(high)
        } else if s < low {
            Some(low)
        } else {
            None
        }
    }

    /// Whether a node of density `rho` and stimulus `s` still has somewhere to go.
    fn active(&self, rho: f64, s: f64) -> bool {
        self.beyond(s).is_some_and(|edge| {
            (s - edge).abs() > BALANCE * self.stimulus && if s > edge { rho < self.most_density } else { rho > self.least_density }
        })
    }

    /// The density a step of B Δt = `step` after `rho` where the stimulus is `s`: the root r of
    /// r = ρ + B Δt (S (ρ/r)^(γ+1) − edge), kept within the bounds.
    fn grown(&self, rho: f64, s: f64, step: f64) -> f64 {
        let Some(edge) = self.beyond(s) else { return rho };
        if s == 0.0 {
            // Nothing but the loss is left, and the power alone may be past the largest number.
            return (rho - step * edge).clamp(self.least_density, rho);
        }
        // Rises with r.
        let excess = |r: f64| r - rho - step * (s * libm::pow(rho / r, self.exponent + 1.0) - edge);
        let (mut low, mut high) = if s > edge { (rho, self.most_density) } else { (self.least_density, rho) };
        if excess(low) >= 0.0 {
            return low;
        }
        if excess(high) <= 0.0 {
            return high;
        }
        for _ in 0..HALVINGS {
            let middle = low + 0.5 * (high - low);
            if middle <= low || middle >= high {
                break;
            }
            if excess(middle) > 0.0 {
                high = middle;
            } else {
                low = middle;
            }
        }
        low
    }
}

fn mass(input: &RemodellingInput, parts: &[Part<'_>], density: &[f64]) -> Result<f64> {
    let of = of_parts(parts, |_, p| {
        let density: Vec<f64> = p.kernel.values(&gather(density, &p.nodes))?.into_iter().map(|rho| input.bounded(rho)).collect();
        p.kernel.integral(&density)
    })?;
    Ok(of.iter().sum())
}

/// The sum over the parts of what each gives its nodes.
fn gathered<const M: usize>(parts: &[Part<'_>], nodes: usize, given: Vec<Vec<[f64; M]>>) -> Vec<[f64; M]> {
    let mut out = vec![[0.0; M]; nodes];
    for (p, given) in parts.iter().zip(given) {
        for (n, v) in p.nodes.iter().zip(given) {
            if let Some(sum) = out.get_mut(*n) {
                for (x, v) in sum.iter_mut().zip(v) {
                    *x += v;
                }
            }
        }
    }
    out
}

/// How the density of the bone in `input` changes under the static steps' loads (the module docs).
pub fn solve_remodelling(model: &Model, input: &RemodellingInput, limits: &Limits) -> Result<RemodellingResult> {
    progress::check()?;
    input.check()?;
    let resolved = model.resolve()?;
    crate::system::refuse_contact(model, "bone remodelling")?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    ignored_dashpots(&mesh, &mut warnings);

    let bone: BTreeSet<u32> = model.resolve_set(&input.set)?.elements.into_iter().collect();
    if bone.is_empty() {
        return Err(Error::Invalid(format!("the bone `{}` has no elements", input.set)));
    }
    let elements: Vec<&Elem> = mesh.elements.iter().filter(|e| bone.contains(&e.label)).collect();
    if elements.len() != bone.len() {
        return Err(Error::Invalid(format!("the bone `{}` has elements that are no solid or 2D elements of the analysis", input.set)));
    }
    let nodes = region_nodes(&elements);
    if let Some(other) = elements.iter().find(|e| elements.first().is_some_and(|first| first.d != e.d)) {
        return Err(Error::NotSupported(format!("bone of more than one material (element {}): its density alone sets its stiffness", other.label)));
    }
    let parts = parts(&mesh, &elements, &nodes, &mut warnings)?;
    let Some(bone) = parts.first().map(|p| p.kernel) else { return Err(Error::Internal("no bone element".into())) };
    // ∫ Nᵢ² dV over the elements around each node.
    let around = gathered(&parts, nodes.len(), of_parts(&parts, |_, p| p.kernel.around(&vec![[1.0]; p.kernel.points()]))?);

    let graph = pattern(&mesh);
    let rest = rest(&mesh, &graph, &parts)?;
    let mut structures = Vec::with_capacity(input.cases.len());
    // Divided by the largest weight first, so that a sum of huge weights cannot overflow.
    let peak = input.cases.iter().map(|c| c.weight).fold(0.0_f64, f64::max);
    let total: f64 = input.cases.iter().map(|c| c.weight / peak).sum();
    for case in &input.cases {
        let step = model.select_step(Some(&case.step), |p| matches!(p, Procedure::Static {}), "static")?;
        if let Some(name) = step.loads.iter().find(|name| model.load(name).is_some_and(Load::is_temperature)) {
            return Err(Error::NotSupported(format!("temperature load `{name}` in bone remodelling")));
        }
        // Built once from the material density: the load of a mass would not follow the remodelled density.
        for name in &step.loads {
            let kind = match model.load(name) {
                Some(Load::Gravity { .. }) => "gravity",
                Some(Load::Centrifugal { .. }) => "centrifugal",
                _ => continue,
            };
            return Err(Error::NotSupported(format!("{kind} load `{name}` in bone remodelling: its forces would not follow the density")));
        }
        if !InitialState::new(model, &mesh, step, &mut warnings)?.stress.is_empty() {
            return Err(Error::NotSupported("an initial stress in bone remodelling".into()));
        }
        let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
        let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 1), &mut warnings)?;
        if red.neq() == 0 {
            return Err(Error::Invalid(format!("step `{}` prescribes every degree of freedom; there is nothing to solve", step.name)));
        }
        let f = loads(model, &resolved, &mesh, step, &red.active)?;
        structures.push(((case.weight / peak) / total, Structure { mesh: &mesh, red, rest: &rest, f }));
    }
    // Each case repeats what holds for the mesh.
    let mut told = BTreeSet::new();
    warnings.retain(|w| told.insert(w.clone()));

    let mut density = vec![input.start_density; nodes.len()];
    let mut stimulus = vec![0.0; nodes.len()];
    let start_mass = mass(input, &parts, &density)?;
    // The time of an increment first: the rate times the whole time may overflow where its share does not.
    let step = input.rate * (input.duration / input.increments as f64);
    if !step.is_finite() {
        return Err(Error::Invalid("the rate times the time of an increment is too large a number: take more increments or a shorter time".into()));
    }
    let mut increments: Vec<RemodellingIncrement> = Vec::new();
    let (mut settled, mut entries) = (false, 0);
    // The stimulus of each node at `density`: the mean over the cases of the energy density.
    let stimulus_at = |density: &[f64], entries: &mut usize| -> Result<Vec<f64>> {
        let shares = of_parts(&parts, |_, p| {
            let density = p.kernel.values(&gather(density, &p.nodes))?;
            Ok(density.into_iter().map(|rho| input.share(rho)).collect::<Vec<f64>>())
        })?;
        let mut energy = vec![0.0; nodes.len()];
        for (weight, structure) in &structures {
            progress::check()?;
            let response = structure.solve(&parts, &shares, limits)?;
            *entries = (*entries).max(response.entries);
            let stresses = of_parts(&parts, |i, p| {
                let shares = shares.get(i).map(Vec::as_slice).unwrap_or_default();
                let whole = p.kernel.stresses(&gather(&response.u, &p.dofs))?;
                p.kernel.around(&whole.iter().zip(shares).map(|(s, share)| s.map(|v| v * share)).collect::<Vec<[f64; 6]>>())
            })?;
            let mean = gathered(&parts, nodes.len(), stresses);
            for (((e, mean), [around]), rho) in energy.iter_mut().zip(&mean).zip(&around).zip(density) {
                *e += weight * bone.energy_of(&mean.map(|s| s / around)) / input.share(*rho);
            }
        }
        let stimulus: Vec<f64> = energy.iter().zip(density).map(|(e, rho)| e / rho).collect();
        if stimulus.iter().any(|s| !s.is_finite()) {
            return Err(Error::Singular("the strain energy of the bone is not finite".into()));
        }
        Ok(stimulus)
    };
    progress::stage("Time increment", Some(input.increments as f64), "");
    for i in 1..=input.increments {
        stimulus = stimulus_at(&density, &mut entries)?;
        let active = density.iter().zip(&stimulus).filter(|(rho, s)| input.active(**rho, **s)).count();
        if active == 0 {
            settled = true;
            break;
        }
        let grown: Vec<f64> = density.iter().zip(&stimulus).map(|(rho, s)| input.grown(*rho, *s, step)).collect();
        let change = grown.iter().zip(&density).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        density = grown;
        let time = input.duration * (i as f64 / input.increments as f64);
        increments.push(RemodellingIncrement { time, mass: mass(input, &parts, &density)?, change, active });
        progress::count(i as f64);
    }
    if !settled {
        // The last growth moved the density after its stimulus was read: settled is judged on the
        // density returned, and the stimulus is of that density too.
        stimulus = stimulus_at(&density, &mut entries)?;
        settled = !density.iter().zip(&stimulus).any(|(rho, s)| input.active(*rho, *s));
    }
    Ok(RemodellingResult {
        start_mass,
        increments,
        settled,
        nodes: nodes.iter().filter_map(|n| mesh.labels.get(*n)).copied().collect(),
        density,
        stimulus,
        stats: Stats {
            dofs: mesh.dofs(),
            equations: structures.iter().map(|(_, s)| s.red.neq()).max().unwrap_or(0),
            factor_entries: entries,
            lanczos_vectors: 0,
        },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(lazy: f64) -> RemodellingInput {
        RemodellingInput {
            set: "bone".into(),
            cases: vec![LoadCase { step: "Stand".into(), weight: 1.0 }],
            reference_density: 1000.0,
            exponent: 3.0,
            start_density: 800.0,
            least_density: 10.0,
            most_density: 1740.0,
            stimulus: 4.0,
            lazy,
            rate: 1.0,
            duration: 1.0,
            increments: 1,
        }
    }

    /// The new density solves its equation, and a huge step ends at the balance at held stress.
    #[test]
    fn a_step_never_passes_the_balance() {
        let i = input(0.1);
        for (s, edge) in [(9.0, 4.4), (1.0, 3.6)] {
            let r = i.grown(800.0, s, 5.0);
            assert!((r - 800.0 - 5.0 * (s * (800.0 / r).powi(4) - edge)).abs() < 1e-9, "{r}");
            let balance = 800.0 * f64::powf(s / edge, 0.25);
            assert!((i.grown(800.0, s, 1e12) / balance - 1.0).abs() < 1e-6);
        }
        // Bounds far beyond any bone leave the root where it was.
        let wide = RemodellingInput { most_density: 1e24, ..input(0.1) };
        assert!((wide.grown(800.0, 9.0, 5.0) / i.grown(800.0, 9.0, 5.0) - 1.0).abs() < 1e-12);
        for s in [3.7, 4.0, 4.3] {
            assert_eq!(i.grown(800.0, s, 5.0), 800.0);
            assert!(!i.active(800.0, s));
        }
        assert_eq!(i.grown(800.0, 0.0, 1e12), 10.0);
        assert_eq!(i.grown(800.0, 1e9, 1e12), 1740.0);
        // Without a load an exponent as large as 200 leaves the loss alone: 3.6 a unit of the step.
        let steep = RemodellingInput { exponent: 200.0, ..input(0.1) };
        assert_eq!(steep.grown(800.0, 0.0, 1000.0), 10.0);
        assert!((steep.grown(800.0, 0.0, 5.0) - 782.0).abs() < 1e-9);
        assert!(!i.active(10.0, 0.0) && !i.active(1740.0, 1e9) && i.active(800.0, 9.0) && i.active(800.0, 0.0));
    }

    /// The mass is that of densities within the bounds. A corner's shape function in a quadratic tetrahedron has the
    /// integral −V/20, so one dense corner in the lightest bone would take mass away, and give a negative one.
    #[test]
    fn the_mass_is_of_densities_within_the_bounds() {
        use fieldcraft_model::{Elastic, ElementKind, Material, Procedure, Section, SectionKind, Set, Step};
        let mut m = Model::default();
        let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let sides =
            [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]].map(|[a, b]: [usize; 2]| [0, 1, 2].map(|k| 0.5 * (corners[a][k] + corners[b][k])));
        for (label, xyz) in (1u32..).zip(corners.into_iter().chain(sides)) {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Tet10, (1..=10).collect()).unwrap();
        m.add_set("bone", Set { elements: vec![1], ..Set::default() }).unwrap();
        let elastic = Some(Elastic::Isotropic { young: 5e9, poisson: 0.3 });
        m.add_material("Bone", Material { elastic, ..Material::default() }).unwrap();
        let formulation = Default::default();
        let section = Section { set: "bone".into(), material: "Bone".into(), kind: SectionKind::Solid {}, formulation, reference_point: None };
        m.add_section("Bone", section).unwrap();
        m.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
        let mesh = Mesh::new(&m, &m.resolve().unwrap(), Limits::default().max_dofs).unwrap();
        let elements: Vec<&Elem> = mesh.elements.iter().collect();
        let nodes = region_nodes(&elements);
        let parts = parts(&mesh, &elements, &nodes, &mut Vec::new()).unwrap();
        let (i, volume) = (input(0.0), 1.0 / 6.0);
        let (least, most) = (i.least_density * volume, i.most_density * volume);
        let of = |corner: f64, rest: f64| {
            let density: Vec<f64> = (0..nodes.len()).map(|n| if n == 0 { corner } else { rest }).collect();
            mass(&i, &parts, &density).unwrap()
        };
        assert!((of(i.least_density, i.least_density) / least - 1.0).abs() < 1e-12);
        assert!((of(i.most_density, i.most_density) / most - 1.0).abs() < 1e-12);
        for (corner, rest) in [(i.most_density, i.least_density), (i.least_density, i.most_density)] {
            let got = of(corner, rest);
            assert!(got > least && got < most, "{got} outside {least} to {most}");
        }
    }
}
