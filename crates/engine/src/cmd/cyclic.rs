//! `model.cyclic_symmetry.create`: a rotationally periodic part modelled as one sector.
//!
//! The two cut surfaces are paired now, when the command runs: each node of `low` rotated by
//! `2π/sectors` about the axis must land on its partner in `high`, and every node of both
//! surfaces must have one. A cut that does not pair is refused with the label of the node that
//! has no partner, so a sector is never defined on a mesh whose cuts do not match.
//!
//! `solve.static` ties the cuts and solves the sector; every other analysis and the decks refuse a
//! model that holds a cyclic symmetry.

use fieldcraft_model::CyclicSymmetry;
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CYCLIC_SYMMETRY_CREATE: CommandSpec = CommandSpec {
    id: "model.cyclic_symmetry.create",
    label: "Cyclic Symmetry",
    params: r#"{"name": "Cyc", "origin": [0, 0, 0] (a point on the axis, in the display length), "direction": [0, 0, 1] (the axis), "sectors": 12 (2 to 1000), "low": "cut_a" (the set of nodes the rotation starts from), "high": "cut_b" (the set it maps onto after 2π/sectors), "tolerance"?: 1e-6 (how far a partner may lie; default: 1e-6 of the cuts' size)} — a rotationally periodic part as one sector. The two cuts are paired by rotation and every node must have a partner; the reply counts the pairs. `solve.static` solves the sector as the whole part, every load repeating in each sector; a gravity, body force or force across the cuts that does not repeat is refused. Other analyses and the decks refuse the model."#,
    form: Some(super::forms::CYCLIC_SYMMETRY_CREATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: create,
};

pub const CYCLIC_SYMMETRY_DELETE: CommandSpec = CommandSpec {
    id: "model.cyclic_symmetry.delete",
    label: "Delete Cyclic Symmetry",
    params: r#"{"name": "Cyc"} — removes a cyclic symmetry definition. The sets it names are kept."#,
    form: Some(super::forms::CYCLIC_SYMMETRY_DELETE),
    kind: CommandKind::Model,
    requires: &[],
    run: delete,
};

fn create(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let origin = super::xyz(p, "origin")?;
    let direction = super::xyz(p, "direction")?;
    let sectors: u32 = super::req(p, "sectors")?;
    let low: String = super::req(p, "low")?;
    let high: String = super::req(p, "high")?;
    // A number is a tolerance; `auto`, null or no value takes the relative default. Anything
    // else is refused, never read as the default.
    let tolerance = match p.get("tolerance") {
        None => None,
        Some(v) if v.is_null() || v.as_str() == Some("auto") => None,
        Some(v) => Some(v.as_f64().ok_or_else(|| EngineError::Params("tolerance is a length, or auto".into()))?),
    };

    let definition = CyclicSymmetry { axis_origin: origin, axis_direction: direction, sectors, low: low.clone(), high: high.clone(), tolerance };
    definition.validate()?;
    let pairs = s.model.sector_pairs(&definition)?.pairs;
    s.model.add_cyclic_symmetry(&name, definition)?;
    Ok(json!({
        "name": name,
        "sectors": sectors,
        "pairs": pairs.len(),
        "low": low,
        "high": high,
    }))
}

/// `model.cyclic_symmetry.delete`: removes a cyclic symmetry definition.
fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    s.model.remove_cyclic_symmetry(&name)?;
    Ok(json!({ "name": name }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hostile_params_never_panic() {
        let mut s = Session::default();
        for bad in [
            json!({}),
            json!({"name": "c", "origin": [0, 0, 0], "direction": [0, 0, 1], "sectors": 0, "low": "a", "high": "b"}),
            json!({"name": "c", "origin": [0, 0, 0], "direction": [0, 0, 0], "sectors": 4, "low": "a", "high": "b"}),
            json!({"name": "c", "origin": [0, 0, 0], "direction": [0, 0, 1], "sectors": 4, "low": "a", "high": "a"}),
            json!({"name": "c", "origin": [0, 0, 0], "direction": [0, 0, 1], "sectors": 4, "low": "missing", "high": "b"}),
            json!({"name": "c", "origin": [0, 0, 0], "direction": [0, 0, 1], "sectors": 4, "low": "a", "high": "b", "tolerance": -1}),
        ] {
            assert!(create(&mut s, &bad).is_err(), "{bad}");
        }
    }
}
