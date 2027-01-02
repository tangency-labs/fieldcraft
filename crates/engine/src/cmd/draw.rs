//! The nodal fields of a solve that has no step, and so no stored result, drawn in the session's place
//! for results that come with their own grid ([`crate::external_view`]): contoured, sectioned and saved
//! with the project as imported ones are.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_io::external::{Cell, Field, Frame, Grid, Series};
use fieldcraft_model::units::Quantity;

use crate::external_view::Component;
use crate::{EngineError, Result, Session};

/// A field at nodes.
pub(super) struct NodalField {
    pub name: &'static str,
    pub quantity: Quantity,
    /// 1, or 3 for a vector.
    pub components: u8,
    /// SI, by node; the first component is a scalar's. A node without a value has 0.
    pub values: BTreeMap<u32, [f64; 3]>,
}

/// Draw `fields` on `elements`, the first contoured, in place of the results imported before. The fields
/// are kept in the display units, which their names give; the names are returned.
pub(super) fn draw(s: &mut Session, elements: &BTreeSet<u32>, fields: &[NodalField]) -> Result<Vec<String>> {
    let display = s.units().clone();
    let kept: Vec<_> = elements.iter().filter_map(|l| s.model.element(*l)).collect();
    let nodes: BTreeSet<u32> = kept.iter().flat_map(|e| e.nodes.iter().copied()).collect();
    let points = nodes
        .iter()
        .map(|n| s.model.node(*n).map(|n| n.xyz).ok_or_else(|| EngineError::Params(format!("node {n} is missing"))))
        .collect::<Result<Vec<[f64; 3]>>>()?;
    let place: BTreeMap<u32, u32> = nodes.iter().copied().zip(0u32..).collect();
    let cells = kept
        .iter()
        .map(|e| Cell { vtk_type: fieldcraft_io::vtk::cell_type(e.kind), points: e.nodes.iter().filter_map(|n| place.get(n).copied()).collect() })
        .collect();
    let mut names = Vec::with_capacity(fields.len());
    let mut point_data = BTreeMap::new();
    for f in fields {
        let mut values = Vec::with_capacity(nodes.len().saturating_mul(usize::from(f.components)));
        for n in &nodes {
            let at = f.values.get(n).copied().unwrap_or_default();
            values.extend(at.iter().take(usize::from(f.components)).map(|v| crate::results::shown(f.quantity, *v, &display)));
        }
        let name = format!("{} ({})", f.name, display.symbol(f.quantity));
        point_data.insert(name.clone(), Field { components: f.components, values });
        names.push(name);
    }
    let frame = Frame { time: 0.0, displacement_unit: None, grid: Grid { points, cells }, point_data, cell_data: BTreeMap::new() };
    s.set_external_results(Series { frames: vec![frame] })?;
    if let (Some(view), Some(first), Some(name)) = (&mut s.external_view, fields.first(), names.first()) {
        view.field = Some(name.clone());
        view.component = if first.components > 1 { Component::Magnitude } else { Component::Value };
    }
    Ok(names)
}
