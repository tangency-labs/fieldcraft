//! A structure some of whose elements have a stiffness of their own at every integration point
//! ([`fieldcraft_fem::graded`]), as in cracking and in growing material: the rest is assembled
//! once, and each solve adds the graded elements' matrices for the shares they have by then.

use std::collections::BTreeSet;

use fieldcraft_fem::dense::Matrix;
use fieldcraft_fem::graded::Graded;
use fieldcraft_fem::{Formulation, dof::DofSet};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, ROUND, assemble, factor_error, factor_raw};
use crate::constraints::Reduction;
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::system::{Elem, Mesh};
use crate::{Error, Limits, Result};

/// The warning of graded elements whose section asks for another formulation.
pub(crate) const FULL_INTEGRATION: &str =
    "the elements of the regions are fully integrated displacement elements here, whatever their section's formulation";

/// A graded element.
pub(crate) struct Part<'a> {
    pub(crate) element: &'a Elem,
    pub(crate) kernel: Graded<'a>,
    /// Its nodes among the regions' ([`region_nodes`]).
    pub(crate) nodes: Vec<usize>,
    /// Its displacements among the structure's.
    pub(crate) dofs: Vec<usize>,
}

/// The mesh nodes of `elements`, ascending.
pub(crate) fn region_nodes(elements: &[&Elem]) -> Vec<usize> {
    elements.iter().flat_map(|e| e.nodes.iter().copied()).collect::<BTreeSet<usize>>().into_iter().collect()
}

/// `elements` as graded ones, their nodes numbered as in `nodes`.
pub(crate) fn parts<'a>(mesh: &Mesh, elements: &[&'a Elem], nodes: &[usize], warnings: &mut Vec<String>) -> Result<Vec<Part<'a>>> {
    if mesh.twist {
        return Err(Error::NotSupported("cracks or a changing density in axisymmetric elements with twist".into()));
    }
    if elements.iter().any(|e| e.formulation != Formulation::Full) {
        warnings.push(FULL_INTEGRATION.into());
    }
    elements
        .iter()
        .map(|&e| {
            let kernel = Graded::new(e.kind, &e.xyz, e.theory, &e.d).map_err(|err| Error::element(e.label, err))?;
            let missing = || Error::Internal(format!("element {} degrees of freedom", e.label));
            let dofs = mesh.layout.element_dofs(&e.nodes, mesh.translation_kinds()).ok_or_else(missing)?;
            let own: Vec<usize> = e.nodes.iter().filter_map(|n| nodes.binary_search(n).ok()).collect();
            if own.len() != e.nodes.len() || dofs.len() != e.nodes.len() * kernel.components() {
                return Err(missing());
            }
            Ok(Part { element: e, kernel, nodes: own, dofs })
        })
        .collect()
}

pub(crate) fn gather(from: &[f64], at: &[usize]) -> Vec<f64> {
    at.iter().map(|i| from.get(*i).copied().unwrap_or(0.0)).collect()
}

/// `f` of every part, computed in parallel and given to `take` in the parts' order.
pub(crate) fn each_part<T: Send>(
    parts: &[Part<'_>],
    f: impl Fn(usize, &Part<'_>) -> fieldcraft_fem::Result<T> + Sync + Send,
    mut take: impl FnMut(&[Part<'_>], Vec<T>) -> Result<()>,
) -> Result<()> {
    for round in parallel::blocks(parts.len(), ROUND) {
        let first = round.start;
        let some = parts.get(round).unwrap_or_default();
        let computed = parallel::map_grained(some.len(), GRAIN, |i| {
            let part = some.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            f(first + i, part).map_err(|e| Error::element(part.element.label, e))
        });
        take(some, computed.into_iter().collect::<Result<Vec<T>>>()?)?;
    }
    Ok(())
}

/// `f` of every part, in order.
pub(crate) fn of_parts<T: Send>(parts: &[Part<'_>], f: impl Fn(usize, &Part<'_>) -> fieldcraft_fem::Result<T> + Sync + Send) -> Result<Vec<T>> {
    let mut out = Vec::with_capacity(parts.len());
    each_part(parts, f, |_, computed| {
        out.extend(computed);
        Ok(())
    })?;
    Ok(out)
}

/// The structure: what is not graded, and the reduction by a step's supports.
pub(crate) struct Structure<'a> {
    pub(crate) mesh: &'a Mesh,
    pub(crate) red: Reduction,
    /// The stiffness of everything but the graded elements ([`rest`]).
    pub(crate) rest: &'a Csr,
    /// The step's loads.
    pub(crate) f: Vec<f64>,
}

/// The stiffness of the mesh without `parts`.
pub(crate) fn rest(mesh: &Mesh, graph: &NodeGraph, parts: &[Part<'_>]) -> Result<Csr> {
    let graded: BTreeSet<u32> = parts.iter().map(|p| p.element.label).collect();
    let mut others = mesh.clone();
    others.elements.retain(|e| !graded.contains(&e.label));
    Ok(assemble(&others, graph, None)?.k)
}

/// The response to a step's loads and prescribed motions.
pub(crate) struct Response {
    pub(crate) u: Vec<f64>,
    /// uᵀ K u.
    pub(crate) twice: f64,
    pub(crate) k: Csr,
    pub(crate) entries: usize,
}

impl Structure<'_> {
    /// Solve with `shares` of the graded elements' stiffness, by part and integration point.
    pub(crate) fn solve(&self, parts: &[Part<'_>], shares: &[Vec<f64>], limits: &Limits) -> Result<Response> {
        let kinds: DofSet = self.mesh.translation_kinds();
        let mut k = self.rest.clone();
        let mut scatter = Scatter::new(self.mesh.layout.slots());
        each_part(
            parts,
            |i, part| part.kernel.stiffness(shares.get(i).map(Vec::as_slice).unwrap_or_default()),
            |some, computed: Vec<Matrix>| {
                let entries: Vec<ElementMatrix<'_>> =
                    some.iter().zip(&computed).map(|(p, k)| ElementMatrix::Block { nodes: &p.element.nodes, kinds, data: &k.data }).collect();
                scatter.add(&mut k, &self.mesh.layout, &entries)
            },
        )?;
        let [reduced] = self.red.reduce([&k])?;
        let factor = factor_raw(&reduced, limits).map_err(|e| factor_error(e, self.mesh, &self.red))?;
        let mut q = self.red.rhs(&self.f, &k);
        factor.solve(&mut q)?;
        let u = self.red.expand(&q, true);
        if u.iter().any(|v| !v.is_finite()) {
            return Err(Error::Singular("the solution is not finite; the model is ill-conditioned".into()));
        }
        let mut ku = vec![0.0; u.len()];
        k.mul(&u, &mut ku);
        let twice = u.iter().zip(&ku).map(|(a, b)| a * b).sum();
        Ok(Response { u, twice, k, entries: factor.entries() })
    }
}

/// [ψ⁺, ψ⁻] at every part's integration points for the displacements `u`, at whole stiffness.
pub(crate) fn energies(parts: &[Part<'_>], u: &[f64]) -> Result<Vec<Vec<[f64; 2]>>> {
    of_parts(parts, |_, part| part.kernel.energies(&gather(u, &part.dofs)))
}
