//! `results.beam.section`: one cut through a beam member of a static step, with the section forces on it and the stress
//! over the whole of the section ([`fieldcraft_fem::beam_stress`]): inside a box, through a web, in the middle of a bar.
//!
//! The numbers are those of `results.beam.diagram` and `results.beam.stress`: the same members and signs, and the worst
//! cut is the one where the table has the member's largest von Mises stress.

use serde_json::{Value, json};

use super::beam_diagram::{Part, chosen, members, static_step};
use super::beam_stress::{BEYOND, STATIONS, assessed, notes};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// The six section forces, in the order of [`fieldcraft_fem::beam::BeamForces::ends`].
const NAMES: [&str; 6] = ["N", "V_y", "V_z", "T", "M_y", "M_z"];
/// The stresses a picture can show.
const QUANTITIES: [&str; 4] = ["von_mises", "normal", "shear", "utilisation"];

/// A cut this close to a place, relative to the member's length, is there.
const ROUND_OFF: f64 = 1e-9; // unit-factors: a share of the member's length

pub const SECTION: CommandSpec = CommandSpec {
    id: "results.beam.section",
    label: "Inspect Beam",
    params: r#"{"step": "Load", "element": 12, "s"?: 1250, "side"?: "after" | "before", "quantity"?: "von_mises" | "normal" | "shear" | "utilisation"} — one cut through the member a beam element is in (static steps), and the stress over its whole section. The members, their direction and the signs are results.beam.diagram's. `s` is the cut's distance from the member's start, left out the cut where the member's von Mises stress is largest; at a joint of two elements, where a load makes the forces jump, `side` says which one's forces are meant. Replies with `element`, `s`, `length`, `joints` (the distances of the elements' ends), `nodes` (the element's ends, the first the one nearer the start) and `fraction` of the way between them, `xyz` and the section's `axes` there (x along the member, y the width, z the height), the `forces` N, V_y, V_z, T, M_y, M_z on the cut, `largest` (`von_mises`, `tension` and `compression`: value, `y`, `z`), `safety_factor` (yield strength over the largest von Mises stress; "infinity" without stress, null without a yield strength), the `yield_strength`, `worst` (the member's worst cut: `s`, `side`, `element`, `value`) and `mesh`: the section's `points` (y, z), `triangles` of them, and at each point `normal` (σ), `shear_y` and `shear_z` (τ_xy, τ_xz) and `von_mises` √(σ² + 3τ²). `quantity` is the one the window shows first, or kept there. A three-node beam is cut at the nearer of its ends. Not included, as `left_out` repeats: restrained warping and what a joint, a hole or a load raises near itself. A `general` profile has no outline: its `mesh` is null and the forces are given; a pipe under pressure has no von Mises stress, as its hoop stress is not in it, and an I with a web wider than half its flanges neither that nor shear stresses, which are not supported yet for it"#,
    form: Some(super::forms::RESULTS_BEAM_SECTION),
    kind: CommandKind::Session,
    requires: &[crate::requirement::Requirement::Result],
    run: section,
};

/// An element of a member and where it starts along it.
struct Piece<'a, 'b> {
    part: &'b Part<'a>,
    start: f64,
    long: f64,
}

impl Piece<'_, '_> {
    /// The fraction along the element of the distance `s` along the member, on a three-node one that of the nearer end.
    fn fraction(&self, s: &Session, at: f64) -> f64 {
        let t = ((at - self.start) / self.long).clamp(0.0, 1.0);
        let straight = s.model.element(self.part.beam.label).is_some_and(|e| e.nodes.len() == 2);
        if straight { t } else { t.round() }
    }
}

fn section(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r) = static_step(s, p, "results.beam.section")?;
    let element = super::opt::<u32>(p, "element")?.ok_or_else(|| EngineError::param("element", crate::schema::ProblemKind::Required))?;
    let quantity = super::opt::<String>(p, "quantity")?.unwrap_or_else(|| "von_mises".into());
    if !QUANTITIES.contains(&quantity.as_str()) {
        return Err(EngineError::invalid("quantity", format!("must be one of {}", QUANTITIES.join(", "))));
    }
    let before = match super::opt::<String>(p, "side")?.as_deref() {
        None | Some("after") => false,
        Some("before") => true,
        Some(_) => return Err(EngineError::invalid("side", "must be \"after\" or \"before\"")),
    };
    let beams = chosen(s, r, &step, &json!({}))?;
    if !beams.iter().any(|b| b.label == element) {
        return Err(EngineError::invalid("element", format!("element {element} is not a beam solved in step `{step}`")));
    }
    let all = members(&s.model, &beams)?;
    let member = all
        .iter()
        .find(|m| m.iter().any(|q| q.beam.label == element))
        .ok_or_else(|| EngineError::invalid("element", format!("element {element} is in no member")))?;
    let mut pieces = Vec::with_capacity(member.len());
    let mut total = 0.0;
    for part in member {
        let long = part.length(&s.model)?;
        pieces.push(Piece { part, start: total, long });
        total += long;
    }
    let sections = assessed(&s.model)?;
    // Which side of a joint a cut is on. One at a joint but for round-off is the element's that it was found in.
    let side = |i: usize, t: f64| {
        let at_end = pieces.get(i).is_some_and(|q| (1.0 - t) * q.long <= ROUND_OFF * total) && i + 1 < pieces.len();
        if at_end { "before" } else { "after" }
    };

    // The member's worst cut, where its table has the largest von Mises stress.
    let mut worst: Option<(f64, usize, f64)> = None;
    for (i, piece) in pieces.iter().enumerate() {
        let Some(own) = sections.get(&piece.part.beam.label) else { continue };
        for q in own.along(&s.model, piece.part, STATIONS)? {
            if let Some([most, _]) = q.von_mises
                && worst.is_none_or(|(v, ..)| most.stress > v)
            {
                worst = Some((most.stress, i, q.t));
            }
        }
    }
    let asked = super::opt::<f64>(p, "s")?;
    let (index, t) = match asked {
        Some(at) => {
            // Round-off at the far end is not a cut beyond it.
            if !(at.is_finite() && at >= -ROUND_OFF * total && at <= total * (1.0 + ROUND_OFF)) {
                let length = crate::units::shown(s.units(), crate::units::si(), fieldcraft_model::units::Quantity::Length, total);
                return Err(EngineError::invalid("s", format!("must be from 0 to the member's length, {length}")));
            }
            // A joint is the end of one element and the start of the next, whatever a sum of lengths rounds to.
            let near = ROUND_OFF * total;
            let on = |q: &Piece<'_, '_>| at >= q.start - near && at <= q.start + q.long + near;
            let found = if before { pieces.iter().position(on) } else { pieces.iter().rposition(on) };
            let i = found.unwrap_or(0);
            (i, pieces.get(i).map_or(0.0, |q| q.fraction(s, at)))
        }
        None => worst.map_or_else(|| (pieces.iter().position(|q| q.part.beam.label == element).unwrap_or(0), 0.0), |(_, i, t)| (i, t)),
    };
    let piece = pieces.get(index).ok_or_else(|| EngineError::invalid("element", "its member has no elements"))?;
    let beam = piece.part.beam;
    let gone = || EngineError::Params(format!("beam element {} has lost its nodes: solve the step again", beam.label));
    let [a, b] = piece.part.ends.map(|n| s.model.node(n).map(|n| n.xyz));
    let (a, b) = (a.ok_or_else(gone)?, b.ok_or_else(gone)?);
    let cuts = piece.part.cuts(&s.model)?;
    let forces = cuts.along(t);
    let warnings = notes(&s.model, &r.beams, &[piece.part], &sections, true, true)?;
    let named: serde_json::Map<String, Value> = NAMES.iter().zip(forces).map(|(name, v)| (name.to_string(), json!(v))).collect();
    let own = sections.get(&beam.label);
    let xyz = [0, 1, 2].map(|k| a[k] * (1.0 - t) + b[k] * t);
    let mut reply = json!({
        "step": step, "element": beam.label, "s": piece.start + t * piece.long, "side": side(index, t),
        "length": total, "joints": pieces.iter().skip(1).map(|q| q.start).collect::<Vec<_>>(),
        "elements": pieces.iter().map(|q| q.part.beam.label).collect::<Vec<_>>(),
        "nodes": piece.part.ends, "fraction": t, "xyz": xyz, "axes": cuts.axes(t),
        "forces": named, "quantity": quantity, "left_out": BEYOND, "warnings": warnings,
        "mesh": null, "largest": null, "safety_factor": null, "yield_strength": own.and_then(|o| o.strength(beam)),
        "worst": worst.and_then(|(value, i, t)| {
            let q = pieces.get(i)?;
            Some(json!({"s": q.start + t * q.long, "side": side(i, t), "element": q.part.beam.label, "value": value}))
        }),
    });
    if let Some((own, fibres)) = own.and_then(|o| Some((o, o.fibres.as_ref()?))) {
        let mesh = fibres.mesh();
        let equivalent = own.equivalent(beam);
        let shear = fibres.has_shear().then(|| mesh.inside.iter().map(|[y, z]| fibres.shear(forces, *y, *z)).collect::<Vec<_>>());
        let along = |k: usize| shear.as_ref().map(|s| s.iter().map(|t| t[k]).collect::<Vec<_>>());
        let each = |f: &dyn Fn(f64, f64) -> f64| mesh.inside.iter().map(|[y, z]| f(*y, *z)).collect::<Vec<_>>();
        reply["mesh"] = json!({
            "points": mesh.points, "triangles": mesh.triangles,
            "normal": each(&|y, z| fibres.at(forces, y, z)),
            "shear_y": along(0), "shear_z": along(1),
            "von_mises": equivalent.then(|| each(&|y, z| fibres.von_mises(forces, y, z))),
        });
        let place = |f: fieldcraft_fem::beam_stress::Fibre| json!({"value": f.stress, "y": f.y, "z": f.z});
        let [tension, compression] = fibres.extremes(forces);
        let most = equivalent.then(|| fibres.worst(forces));
        reply["largest"] = json!({"von_mises": most.map(place), "tension": place(tension), "compression": place(compression)});
        reply["safety_factor"] = match (own.strength(beam), most) {
            (Some(strength), Some(most)) if most.stress > 0.0 => json!(strength / most.stress),
            (Some(_), Some(_)) => json!("infinity"),
            _ => Value::Null,
        };
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A portal: a 4 m beam of four elements on two posts, a force at its middle and one sideways, mm, N and MPa. The
    /// elements of the beam are numbered both ways.
    fn portal(profile: Value) -> Session {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [0, 0, 3000]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1000, 0, 3000]}},
            {"command": "mesh.node.add", "params": {"label": 4, "xyz": [2000, 0, 3000]}},
            {"command": "mesh.node.add", "params": {"label": 5, "xyz": [3000, 0, 3000]}},
            {"command": "mesh.node.add", "params": {"label": 6, "xyz": [4000, 0, 3000]}},
            {"command": "mesh.node.add", "params": {"label": 7, "xyz": [4000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "mesh.element.add", "params": {"label": 3, "kind": "beam2", "nodes": [4, 3]}},
            {"command": "mesh.element.add", "params": {"label": 4, "kind": "beam2", "nodes": [4, 5]}},
            {"command": "mesh.element.add", "params": {"label": 5, "kind": "beam2", "nodes": [6, 5]}},
            {"command": "mesh.element.add", "params": {"label": 6, "kind": "beam2", "nodes": [6, 7]}},
            {"command": "model.set.create", "params": {"name": "all", "elements": [1, 2, 3, 4, 5, 6]}},
            {"command": "model.set.create", "params": {"name": "feet", "nodes": [1, 7]}},
            {"command": "model.set.create", "params": {"name": "middle", "nodes": [4]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.material.strength", "params": {"name": "Steel", "yield": 235}},
            {"command": "model.section.create", "params": {"name": "all", "set": "all", "material": "Steel", "kind": {"type": "beam", "profile": profile, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "feet"}}},
            {"command": "model.load.create", "params": {"name": "P", "type": "force", "target": {"set": "middle"}, "vector": [0, 2000, -20000]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["P"]}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        s
    }

    fn number(v: &Value) -> f64 {
        v.as_f64().unwrap_or(f64::NAN)
    }

    fn near(a: f64, b: f64, scale: f64) -> bool {
        (a - b).abs() <= 1e-9 * scale.abs().max(1e-9)
    }

    /// The cuts are the tables': the worst one where results.beam.stress has the largest von Mises stress, and the forces
    /// of results.beam.diagram at every station, on both sides of a joint a load acts on.
    #[test]
    fn the_cuts_are_those_of_the_tables() {
        for profile in [
            json!({"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}),
            json!({"type": "box", "width": 80, "height": 120, "thickness": 5}),
            json!({"type": "pipe", "radius": 50, "thickness": 5}),
            json!({"type": "rectangle", "width": 60, "height": 90}),
        ] {
            let mut s = portal(profile);
            let table = s.execute("results.beam.stress", &json!({})).unwrap();
            let worst = s.execute("results.beam.section", &json!({"element": 4})).unwrap();
            let most = number(&table["von_mises"]["value"]);
            assert!(near(number(&worst["largest"]["von_mises"]["value"]), most, most), "{}, not {most}", worst["largest"]);
            assert!(near(number(&worst["worst"]["value"]), most, most) && near(number(&worst["s"]), number(&table["von_mises"]["s"]), 1e4));
            assert!(near(number(&worst["safety_factor"]), 235.0 / most, 1.0));
            assert!(near(number(&worst["length"]), 10_000.0, 1e4));
            // The mesh is the section's: no point above the largest, and one near it.
            let values: Vec<f64> = worst["mesh"]["von_mises"].as_array().unwrap().iter().map(number).collect();
            let top = values.iter().copied().fold(0.0, f64::max);
            assert!(top <= most * 1.003 && top > 0.97 * most, "{top}, not {most}");
            for (k, v) in values.iter().enumerate() {
                let [n, y, z] = ["normal", "shear_y", "shear_z"].map(|q| number(&worst["mesh"][q][k]));
                assert!(near(*v, (n * n + 3.0 * (y * y + z * z)).sqrt(), most));
            }
            let diagram = s.execute("results.beam.diagram", &json!({"stations": 3})).unwrap();
            let m = &diagram["members"][0];
            let (at, of) = (m["s"].as_array().unwrap(), m["element"].as_array().unwrap());
            for k in 0..at.len() {
                let first = of.iter().position(|e| *e == of[k]);
                let side = if Some(k) == first || at.get(k + 1).is_none_or(|next| next != &at[k]) { "after" } else { "before" };
                let cut = s.execute("results.beam.section", &json!({"element": 1, "s": at[k], "side": side})).unwrap();
                assert_eq!(cut["element"], of[k], "at {} {side}", at[k]);
                for name in NAMES {
                    assert!(
                        near(number(&cut["forces"][name]), number(&m[name][k]), 1e8),
                        "{name} at {}: {}, not {}",
                        at[k],
                        cut["forces"],
                        m[name][k]
                    );
                }
            }
            // The load at the middle makes the shear jump between the sides.
            let sides = ["before", "after"]
                .map(|side| number(&s.execute("results.beam.section", &json!({"element": 4, "s": 5000, "side": side})).unwrap()["forces"]["V_z"]));
            assert!((sides[0] - sides[1]).abs() > 19_999.0, "{sides:?}");
        }
    }

    /// An I with a web wider than half its flanges shows its normal stress, and says why it has no other.
    #[test]
    fn a_thick_web_has_its_normal_stress_alone() {
        let mut s = portal(json!({"type": "i", "height": 200, "width": 100, "web": 60, "flange": 10}));
        let r = s.execute("results.beam.section", &json!({"element": 2, "s": 3500})).unwrap();
        let mesh = &r["mesh"];
        assert!(mesh["normal"].as_array().is_some_and(|n| !n.is_empty()), "{r}");
        assert!(mesh["shear_y"].is_null() && mesh["shear_z"].is_null() && mesh["von_mises"].is_null(), "{r}");
        assert!(r["largest"]["von_mises"].is_null() && r["largest"]["tension"]["value"].is_number() && r["safety_factor"].is_null(), "{r}");
        assert!(r["warnings"][0].as_str().is_some_and(|w| w.contains("web is wider than half")), "{r}");
    }

    /// A general profile has forces and no picture; what is not there is refused by name.
    #[test]
    fn what_cannot_be_cut_says_so() {
        let mut s = portal(json!({"type": "general", "area": 2850, "iy": 1.943e7, "iz": 1.42e6, "torsion": 7e4, "shear_y": 1400, "shear_z": 1100}));
        let r = s.execute("results.beam.section", &json!({"element": 2, "s": 3500})).unwrap();
        assert!(r["mesh"].is_null() && r["worst"].is_null() && r["forces"]["M_y"].is_number(), "{r}");
        assert!(r["warnings"][0].as_str().is_some_and(|w| w.contains("general")), "{r}");
        for (params, about) in [
            (json!({}), "element"),
            (json!({"element": 99}), "99"),
            (json!({"element": 2, "s": 10_001}), "length"),
            (json!({"element": 2, "s": -1}), "length"),
            (json!({"element": 2, "s": 1e308}), "length"),
            (json!({"element": 2, "side": "left"}), "side"),
            (json!({"element": 2, "quantity": "colour"}), "quantity"),
            (json!({"element": 2, "step": "None"}), "None"),
        ] {
            let e = s.execute("results.beam.section", &params).unwrap_err().to_string();
            assert!(e.contains(about), "{params}: {e}");
        }
    }

    /// Distances are read and replied in the display units.
    #[test]
    fn a_cut_is_in_the_display_units() {
        let mut s = portal(json!({"type": "rectangle", "width": 60, "height": 90}));
        let mm = s.execute("results.beam.section", &json!({"element": 2, "s": 3500})).unwrap();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let m = s.execute("results.beam.section", &json!({"element": 2, "s": 3.5})).unwrap();
        for (path, factor) in [
            ("/s", 1e-3),
            ("/length", 1e-3),
            ("/forces/M_y", 1e-3),
            ("/forces/V_z", 1.0),
            ("/largest/von_mises/value", 1e6),
            ("/largest/von_mises/z", 1e-3),
            ("/mesh/points/0/0", 1e-3),
            ("/mesh/normal/0", 1e6),
        ] {
            let (a, b) = (number(mm.pointer(path).unwrap()) * factor, number(m.pointer(path).unwrap()));
            assert!(near(a, b, b), "{path}: {b}, not {a}");
        }
    }
}
