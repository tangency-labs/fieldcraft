//! What a solve strained past the hardening curve its material gives.
//!
//! A tabulated curve is constant after its last point ([`Plastic::Table`]), so a result past it
//! follows behaviour nobody gave: real metal goes on hardening, or necks and breaks. The solve says
//! where that happened, as it does for temperature tables read beyond their ranges.
//!
//! And a stress above what the material carries: the material law holds the stress to the hardening
//! curve at the integration points only. The nodal stress a result shows is extrapolated from them,
//! and past yield it can lie well above the curve. The solve says so, per material, where it is furthest
//! above.

use std::collections::{BTreeMap, BTreeSet};

use crate::units::format_number;
use crate::{Model, Plastic, Resolved};

/// Relative round-off of a plastic strain at the end of its curve.
const ROUND_OFF: f64 = 1e-9; // unit-factors: relative

/// The last plastic strain of a hardening curve that ends while it still changes. A
/// curve of one point, or one whose last two stresses are equal, is flat by choice.
fn end(plastic: &Plastic) -> Option<f64> {
    let Plastic::Table { points } = plastic else { return None };
    let [.., before, last] = points.as_slice() else { return None };
    (before.stress != last.stress).then_some(last.strain)
}

/// One warning per material whose curve ended before the plastic strain it reached: `strains` are
/// (element label, equivalent plastic strain) pairs, one element's together.
pub fn past_curves(model: &Model, resolved: &Resolved, strains: impl Iterator<Item = (u32, f64)>) -> Vec<String> {
    let ends: BTreeMap<&str, f64> = model.materials().iter().filter_map(|(name, m)| Some((name.as_str(), end(m.plastic.as_ref()?)?))).collect();
    let Some(least) = ends.values().copied().min_by(f64::total_cmp) else { return Vec::new() };
    let beyond = |strain: f64, end: f64| strain > end * (1.0 + ROUND_OFF);
    // The largest strain of each element past the shortest curve.
    let mut reached: BTreeMap<u32, f64> = BTreeMap::new();
    for (element, strain) in strains.filter(|(_, strain)| beyond(*strain, least)) {
        let most = reached.entry(element).or_insert(strain);
        *most = most.max(strain);
    }
    if reached.is_empty() {
        return Vec::new();
    }
    // Per material, the elements past its curve and the worst of them.
    let mut past: BTreeMap<&str, (usize, u32, f64)> = BTreeMap::new();
    for section in model.sections().values() {
        let Some((name, end)) = ends.get_key_value(section.material.as_str()) else { continue };
        for &element in resolved.sets.get(&section.set).map(|s| s.elements.as_slice()).unwrap_or_default() {
            let Some(&strain) = reached.get(&element).filter(|strain| beyond(**strain, *end)) else { continue };
            let (count, worst, most) = past.entry(name).or_insert((0, element, strain));
            *count += 1;
            if strain > *most {
                (*worst, *most) = (element, strain);
            }
        }
    }
    past.into_iter()
        .filter_map(|(material, (count, element, most))| {
            let end = ends.get(material)?;
            let elements = if count == 1 { "1 element".to_string() } else { format!("{count} elements") };
            Some(format!(
                "material `{material}`: the plastic strain passes the last point of its hardening curve ({}) in {elements}, most in element {element} ({}). Past it the yield stress stays at the curve's last value, which the curve does not say: extend the curve with test data, or do not use the result there",
                format_number(*end),
                format_number(most)
            ))
        })
        .collect()
}

/// How far above the hardening curve a nodal stress may lie before it is worth a word. A choice: a
/// yielded part shows its stress a few per cent off its curve on any mesh, and a reader who compares
/// it with the yield stress is not misled by that much.
const NOTABLE: f64 = 0.05;

/// The yield stress at an equivalent plastic strain, at the reference rate and room temperature (the
/// most a static Johnson–Cook material carries: heat only softens it). For
/// kinematic hardening it is the most a stress path of that plastic strain can reach: the stress lies
/// on a surface of radius σ_y about the back stress, which grows by H for each unit of plastic strain
/// and so is no larger than H times it (Prager's rule; the two add up at most).
fn yield_stress(plastic: &Plastic, strain: f64) -> f64 {
    match plastic {
        Plastic::Bilinear { yield_stress, hardening_modulus, .. } => yield_stress + hardening_modulus * strain,
        Plastic::Table { points } => {
            let after = points.partition_point(|p| p.strain <= strain);
            match (after.checked_sub(1).and_then(|i| points.get(i)), points.get(after)) {
                (Some(a), Some(b)) => a.stress + (b.stress - a.stress) * (strain - a.strain) / (b.strain - a.strain),
                (Some(a), None) | (None, Some(a)) => a.stress,
                (None, None) => 0.0,
            }
        }
        Plastic::JohnsonCook { a, b, n, .. } => a + b * libm::pow(strain.max(0.0), *n),
    }
}

/// One warning per material that shows a nodal von Mises stress (`stress`: nodes and their stresses)
/// above what the elements around the node can carry at the plastic strain they reached (`strains`, as
/// for [`past_curves`]), at the node where it is furthest above. Nodes that touch an elastic element, whose
/// stress has no such limit, or no yielded one are left out.
pub fn above_curve(
    model: &Model,
    resolved: &Resolved,
    stress: impl Iterator<Item = (u32, f64)>,
    strains: impl Iterator<Item = (u32, f64)>,
) -> Vec<String> {
    let mut points: BTreeMap<u32, Vec<f64>> = BTreeMap::new();
    for (element, strain) in strains {
        points.entry(element).or_default().push(strain);
    }
    if points.values().flatten().all(|strain| *strain == 0.0) {
        return Vec::new();
    }
    /// What the elements about a node carry: the most, of which material, and whether any has yielded.
    struct Carries<'a> {
        most: f64,
        material: &'a str,
        yielded: bool,
    }
    let mut around: BTreeMap<u32, Carries> = BTreeMap::new();
    let mut elastic: BTreeSet<u32> = BTreeSet::new();
    for section in model.sections().values() {
        let plastic = model.material(&section.material).and_then(|m| m.plastic.as_ref());
        for label in resolved.sets.get(&section.set).map(|s| s.elements.as_slice()).unwrap_or_default() {
            let Some(element) = model.element(*label) else { continue };
            // Point by point: a curve may fall, and then the least strained point carries the most.
            let strains = points.get(label).map(Vec::as_slice).unwrap_or_default();
            let carries = plastic.and_then(|p| strains.iter().map(|strain| yield_stress(p, *strain)).max_by(f64::total_cmp));
            let Some(carries) = carries else {
                elastic.extend(&element.nodes);
                continue;
            };
            let yielded = strains.iter().any(|strain| *strain > 0.0);
            for node in &element.nodes {
                let here = around.entry(*node).or_insert(Carries { most: carries, material: &section.material, yielded: false });
                here.yielded |= yielded;
                if carries > here.most {
                    (here.most, here.material) = (carries, &section.material);
                }
            }
        }
    }
    let mut worst: BTreeMap<&str, (u32, f64)> = BTreeMap::new();
    for (node, stress) in stress.filter(|(node, _)| !elastic.contains(node)) {
        let Some(here) = around.get(&node).filter(|c| c.yielded) else { continue };
        let over = stress / here.most - 1.0;
        if over > NOTABLE && over.is_finite() && worst.get(here.material).is_none_or(|(_, before)| over > *before) {
            worst.insert(here.material, (node, over));
        }
    }
    worst
        .into_iter()
        .map(|(material, (node, over))| {
            format!(
                "material `{material}`: the von Mises stress shown at node {node} is {:.0} % above what it can carry there: nodal stresses are extrapolated from inside the elements, where the material does stay on its hardening curve. Do not read it as a real stress; judge yielding by the plastic strain, or use a finer mesh there",
                100.0 * over
            )
        })
        .collect()
}
