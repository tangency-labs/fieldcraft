//! The results of linear static steps added with factors, without solving again.
//!
//! In a linear static analysis `K u = f`, so for steps that share `K` and the held degrees of
//! freedom the response to `Σ αᵢ fᵢ` is `Σ αᵢ uᵢ`, and strain, stress, section forces and
//! reactions, which are linear in `u`, add the same way (superposition: S. P. Timoshenko and
//! J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970; R. D. Cook, D. S. Malkus,
//! M. E. Plesha and R. J. Witt, *Concepts and Applications of Finite Element Analysis*, 4th ed.,
//! Wiley, 2002). The von Mises stress is not linear: it is computed from the summed tensor, never
//! summed itself, and the principal stresses and the safety factor, which callers derive from the
//! nodal stress, follow from the same tensor.
//!
//! Whether the steps may be added is the model's to say
//! ([`fieldcraft_model::Model::superposable`]); this module refuses results that do not match
//! each other (other nodes or elements) or are not proportional to their loads.

use crate::{Error, Result, StaticResult};

/// `Σ factor · result` over `terms`, as the result of `name`. The terms are added in their order,
/// and one with a factor of 0 adds nothing, so a step taken once with a factor of 1 gives that
/// step's numbers bit for bit.
pub fn combine(name: &str, terms: &[(&StaticResult, f64)]) -> Result<StaticResult> {
    let Some(&(first, _)) = terms.first() else { return Err(Error::Invalid("a combination needs at least one step's result".into())) };
    for &(r, factor) in terms {
        if !factor.is_finite() {
            return Err(Error::Invalid(format!("the factor of step `{}` is not finite", r.step)));
        }
        proportional(r)?;
        if !std::ptr::eq(first, r) {
            matching(first, r)?;
        }
    }
    let taken: Vec<(&StaticResult, f64)> = terms.iter().copied().filter(|(_, factor)| *factor != 0.0).collect();
    let (base, scale) = taken.first().copied().unwrap_or((first, 0.0));
    let mut sum = StaticResult { step: name.to_string(), ..base.clone() };
    each(&mut sum, base, |s, v| *s = if scale == 0.0 { 0.0 } else { scale * v });
    for &(r, factor) in taken.iter().skip(1) {
        each(&mut sum, r, |s, v| *s += factor * v);
        for w in &r.warnings {
            if !sum.warnings.contains(w) {
                sum.warnings.push(w.clone());
            }
        }
    }
    // A pipe's wall stresses are in a step's result only when a pipe pressure acts in it, so a
    // step without one does not say what it adds to the axial stress.
    if taken.iter().any(|(r, _)| r.beams.iter().zip(&sum.beams).any(|(b, s)| b.pipe.is_some() && s.pipe.is_none())) {
        sum.warnings.push("the wall stresses of pipes are left out: a pipe pressure acts in some of the combined steps only".into());
    }
    sum.von_mises = sum.stress.iter().map(fieldcraft_fem::von_mises).collect();
    // Once out of range, a sum stays there.
    let mut finite = sum.von_mises.iter().all(|v| v.is_finite());
    each(&mut sum, base, |s, _| finite &= s.is_finite());
    if !finite {
        return Err(Error::Invalid("the combined result is beyond the range of floating-point numbers: use smaller factors".into()));
    }
    Ok(sum)
}

/// Refuse a result with a part that is not proportional to its loads.
fn proportional(r: &StaticResult) -> Result<()> {
    let why = if r.nonlinear.is_some() || !r.contacts.is_empty() || !r.plastic_strain.is_empty() {
        "it is a nonlinear solution"
    } else if r.temperature.is_some() {
        "it has a thermal strain"
    } else {
        return Ok(());
    };
    Err(Error::Invalid(format!("step `{}` is not proportional to its loads ({why}): only linear static results are added", r.step)))
}

/// Refuse two results that are not on the same nodes and elements.
fn matching(a: &StaticResult, b: &StaticResult) -> Result<()> {
    let elements = a.elements.len() == b.elements.len()
        && a.elements.iter().zip(&b.elements).all(|(x, y)| {
            (x.label, x.kind, x.nodal.len(), x.points.len()) == (y.label, y.kind, y.nodal.len(), y.points.len())
                && x.points.iter().zip(&y.points).all(|(p, q)| p.xyz == q.xyz)
        });
    let shells = a.shells.len() == b.shells.len()
        && a.shells.iter().zip(&b.shells).all(|(x, y)| {
            let sizes = |s: &crate::analysis::ShellResult| (s.stress.forces.len(), s.stress.bottom.len(), s.stress.middle.len(), s.stress.top.len());
            (x.label, x.kind, sizes(x)) == (y.label, y.kind, sizes(y)) && x.stress.axes == y.stress.axes
        });
    let beams = a.beams.len() == b.beams.len()
        && a.beams.iter().zip(&b.beams).all(|(x, y)| (x.label, x.kind) == (y.label, y.kind) && x.forces.axes == y.forces.axes);
    let points = a.reference_points.len() == b.reference_points.len()
        && a.reference_points.iter().zip(&b.reference_points).all(|(x, y)| (&x.name, x.label) == (&y.name, y.label));
    let what = if a.nodes != b.nodes {
        "other nodes"
    } else if !(elements && shells && beams) {
        "other elements"
    } else if !points {
        "other reference points"
    } else {
        return Ok(());
    };
    Err(Error::Invalid(format!("step `{}` was solved on {what} than step `{}`: solve both on one mesh", b.step, a.step)))
}

/// Every number of `sum` that adds linearly, with its partner in `r` (a result on the same nodes
/// and elements, see [`matching`]); the von Mises stress is not among them. The wall stresses of a
/// pipe stay only where both have them.
fn each(sum: &mut StaticResult, r: &StaticResult, mut op: impl FnMut(&mut f64, f64)) {
    // Every field is named, so a new one cannot be forgotten here.
    let StaticResult {
        step: _,
        nodes: _,
        displacement,
        rotation,
        reaction,
        reaction_moment,
        stress,
        von_mises: _,
        elements,
        shells,
        beams,
        reference_points,
        applied_total,
        reaction_total,
        stats: _,
        warnings: _,
        table_ranges: _,
        temperature: _,
        nonlinear: _,
        contacts: _,
        plastic_strain: _,
    } = sum;
    fn rows<const N: usize>(to: &mut [[f64; N]], from: &[[f64; N]], op: &mut impl FnMut(&mut f64, f64)) {
        for (s, v) in to.iter_mut().flatten().zip(from.iter().flatten()) {
            op(s, *v);
        }
    }
    let op = &mut op;
    rows(displacement, &r.displacement, op);
    rows(rotation, &r.rotation, op);
    rows(reaction, &r.reaction, op);
    rows(reaction_moment, &r.reaction_moment, op);
    rows(stress, &r.stress, op);
    for (to, from) in elements.iter_mut().zip(&r.elements) {
        rows(&mut to.nodal, &from.nodal, op);
        for (p, q) in to.points.iter_mut().zip(&from.points) {
            rows(std::slice::from_mut(&mut p.strain), std::slice::from_ref(&q.strain), op);
            rows(std::slice::from_mut(&mut p.stress), std::slice::from_ref(&q.stress), op);
        }
    }
    for (to, from) in shells.iter_mut().zip(&r.shells) {
        let (to, from) = (&mut to.stress, &from.stress);
        rows(&mut to.forces, &from.forces, op);
        rows(&mut to.bottom, &from.bottom, op);
        rows(&mut to.middle, &from.middle, op);
        rows(&mut to.top, &from.top, op);
    }
    for (to, from) in beams.iter_mut().zip(&r.beams) {
        rows(&mut to.forces.ends, &from.forces.ends, op);
        to.pipe = to.pipe.zip(from.pipe).map(|(mut wall, w)| {
            for (to, from) in [(&mut wall.radial, &w.radial), (&mut wall.hoop, &w.hoop), (&mut wall.axial, &w.axial)] {
                rows(std::slice::from_mut(to), std::slice::from_ref(from), op);
            }
            wall
        });
    }
    for (to, from) in reference_points.iter_mut().zip(&r.reference_points) {
        rows(std::slice::from_mut(&mut to.displacement), std::slice::from_ref(&from.displacement), op);
        rows(std::slice::from_mut(&mut to.reaction), std::slice::from_ref(&from.reaction), op);
    }
    rows(std::slice::from_mut(applied_total), std::slice::from_ref(&r.applied_total), op);
    rows(std::slice::from_mut(reaction_total), std::slice::from_ref(&r.reaction_total), op);
}
