//! What a solve strained past the hardening curve its material gives.
//!
//! A tabulated curve is constant after its last point ([`Plastic::Table`]), so a result past it
//! follows behaviour nobody gave: real metal goes on hardening, or necks and breaks. The solve says
//! where that happened, as it does for temperature tables read beyond their ranges.

use std::collections::BTreeMap;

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
