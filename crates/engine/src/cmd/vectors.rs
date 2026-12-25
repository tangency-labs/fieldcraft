//! `results.vectors`: arrows of a solved step's displacements, velocities, reactions or heat flux over its
//! plot ([`crate::vectors`]).

use serde_json::{Value, json};

use super::opt;
use super::path::current_result;
use super::results::{Want, step_for, view_of, whole};
use crate::requirement::Requirement;
use crate::results::{Field, Kind, ResultsView, magnitude, shown, unit_of};
use crate::vectors::{DEFAULT_COUNT, DEFAULT_SIZE, MAX_COUNT, VectorField, VectorView, values};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const VECTORS: CommandSpec = CommandSpec {
    id: "results.vectors",
    label: "Vectors",
    params: r#"{"step": "Load", "field": "reaction", "size": 0.1, "count": 500} — draws arrows of a nodal vector over the plot of a solved step: `field` "displacement" (static, dynamic, harmonic, frequency and buckling steps), "velocity" (explicit and implicit dynamics), "reaction" (static steps; the arrow's tip is at its node) or "heat_flux" (heat steps, at their last frame); left out: the one shown, at first the heat flux of a heat step and the displacement of another. The longest arrow is `size` (0.01 to 1) of the model's size and the others are in proportion; at most `count` (up to 5000) are drawn at the nodes on the surface, the largest standing for its neighbours, and those below 2 % of the largest are left out. The frame or mode shown, a section (view.section) and an iso-surface apply. `show: false` takes them away. Replies as results.contour does, with `vectors`: the field, its unit and the `largest` with its node. Fluid steps have results.streamlines instead"#,
    form: Some(super::forms::VECTORS),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run,
};

/// The vectors a step is first shown with.
fn first(result: &StepResult) -> VectorField {
    if matches!(result.kind(), Kind::Heat(_)) { VectorField::HeatFlux } else { VectorField::Displacement }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Mesh("results.vectors"))?;
    if opt::<bool>(p, "show")? == Some(false) {
        view_of(s, &step)?.vectors = None;
        return Ok(s.results_report());
    }
    let result = current_result(s, &step)?;
    if result.kind().is_flow() {
        return Err(EngineError::Params(format!("step `{step}` is a fluid step: its flow is shown by results.streamlines, not as arrows")));
    }
    let before = s.results_view.as_ref().filter(|v| v.step == step);
    let current = before.and_then(|v| v.vectors);
    let field = match opt::<String>(p, "field")? {
        None => current.map_or_else(|| first(&result), |v| v.field),
        Some(id) => VectorField::parse(&id).ok_or_else(|| {
            let ids: Vec<&str> = VectorField::ALL.iter().map(|f| f.id()).collect();
            EngineError::invalid("field", format!("must be one of {}", ids.join(", ")))
        })?,
    };
    let size = match opt::<f64>(p, "size")? {
        None => current.map_or(DEFAULT_SIZE, |v| v.size),
        Some(x) if (0.01..=1.0).contains(&x) => x,
        Some(_) => return Err(EngineError::invalid("size", "must be from 0.01 to 1")),
    };
    let count = match whole(p, "count", 1..=u64::from(MAX_COUNT))? {
        None => current.map_or(DEFAULT_COUNT, |v| v.count),
        Some(n) => u32::try_from(n).unwrap_or(MAX_COUNT),
    };
    let pick = before.map_or_else(|| ResultsView::for_result(&result, &s.model).pick(), |v| v.pick());
    let vectors = values(&result, field, pick)?;
    let largest = result
        .nodes()
        .iter()
        .zip(vectors.iter().map(|v| magnitude(*v)))
        .filter(|(_, m)| m.is_finite())
        .fold(None, |most: Option<(u32, f64)>, (node, m)| if most.is_none_or(|(_, x)| m > x) { Some((*node, m)) } else { most });
    let Some((node, value)) = largest.filter(|(_, m)| *m > 0.0) else {
        return Err(EngineError::invalid("field", format!("step `{step}` has no {} other than zero", field.id().replace('_', " "))));
    };
    let units = s.units();
    // A mode's shape has no unit.
    let (value, unit) = match field {
        VectorField::Displacement => (Field::Displacement.shown(&result, value, units), Field::Displacement.unit(&result, units)),
        _ => (shown(field.quantity(), value, units), unit_of(field.quantity(), units)),
    };
    let vectors = json!({"field": field, "unit": unit, "largest": {"node": node, "value": value}});
    view_of(s, &step)?.vectors = Some(VectorView { field, size, count });
    let mut out = s.results_report();
    out["vectors"] = vectors;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use fieldcraft_render::{SceneLine, Vec3};

    use super::*;
    use crate::cmd::solve::tests::cantilever;
    use crate::view::Palette;

    /// The shafts drawn: the first of each arrow's five lines.
    fn shafts(s: &Session) -> Vec<SceneLine> {
        let color = Palette::LIGHT.streamline;
        let (scene, ..) = crate::view::scene(s, &Palette::LIGHT);
        let lines: Vec<SceneLine> = scene.on_top.into_iter().filter(|l| l.color == color).collect();
        assert_eq!(lines.len() % 5, 0);
        lines.into_iter().step_by(5).collect()
    }

    fn solved() -> Session {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s
    }

    /// A cantilever pushed down at its tip: its displacement arrows point down, the longest at the tip and a
    /// tenth of the model's size; its reactions are at the clamped nodes, their tips there.
    #[test]
    fn a_cantilever_shows_its_displacements_and_reactions() {
        let mut s = solved();
        let journal = s.journal.len();
        let r = s.execute("results.vectors", &json!({"step": "Bend"})).unwrap();
        assert_eq!((r["vectors"]["field"].as_str(), s.journal.len()), (Some("displacement"), journal), "{r}");
        let label = r["vectors"]["largest"]["node"].as_u64().unwrap() as u32;
        assert_eq!(label % 11, 0, "a node of the tip");
        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [label]})).unwrap();
        let u = probe["nodes"][0]["displacement"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap().powi(2)).sum::<f64>().sqrt();
        assert!((r["vectors"]["largest"]["value"].as_f64().unwrap() / u - 1.0).abs() < 1e-9, "{r}");
        let arrows = shafts(&s);
        assert!(!arrows.is_empty() && arrows.iter().all(|l| l.b.z < l.a.z));
        // The bar is 10 × 1 × 1.
        let [root, far] = [1, 44].map(|label| Vec3::from(s.model.node(label).unwrap().xyz));
        let bar = root.dist(far);
        let longest = arrows.iter().map(|l| l.a.dist(l.b)).fold(0.0, f64::max);
        assert!((longest / (0.1 * bar) - 1.0).abs() < 1e-9, "{longest} of {bar}");

        let r = s.execute("results.vectors", &json!({"field": "reaction", "size": 0.2})).unwrap();
        assert_eq!(r["view"]["vectors"], json!({"field": "reaction", "size": 0.2, "count": 500}));
        let arrows = shafts(&s);
        assert!((1..=4).contains(&arrows.len()), "{arrows:?}");
        assert!(arrows.iter().all(|l| l.b.x == root.x), "a tip off the clamp: {arrows:?}");

        let one = s.execute("results.vectors", &json!({"field": "displacement", "count": 1})).unwrap();
        assert_eq!((one["view"]["vectors"]["count"].as_u64(), shafts(&s).len()), (Some(1), 1));
        let off = s.execute("results.vectors", &json!({"show": false})).unwrap();
        assert!(off["view"]["vectors"].is_null() && shafts(&s).is_empty(), "{off}");
    }

    /// A step of modes that is not on show starts at its first mode.
    #[test]
    fn a_step_not_on_show_starts_at_its_first_mode() {
        let mut s = solved();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        s.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap();
        let r = s.execute("results.vectors", &json!({"step": "Modes"})).unwrap();
        assert!(r["vectors"]["largest"]["value"].as_f64().unwrap() > 0.0, "{r}");
        assert_eq!((r["view"]["step"].as_str(), r["view"]["mode"].as_u64()), (Some("Modes"), Some(1)), "{r}");
        assert!(!shafts(&s).is_empty());
    }

    /// The iso-surface takes the arrows off the part it hides.
    #[test]
    fn arrows_stay_on_the_part_shown() {
        let mut s = solved();
        s.execute("results.vectors", &json!({"step": "Bend"})).unwrap();
        let all = shafts(&s).len();
        s.execute("results.isosurface", &json!({"field": "displacement"})).unwrap();
        let part = shafts(&s);
        assert!(!part.is_empty() && part.len() < all, "{} of {all}", part.len());
        let middle = 0.5 * (s.model.node(1).unwrap().xyz[0] + s.model.node(11).unwrap().xyz[0]);
        assert!(part.iter().all(|l| l.a.x > middle), "only by the tip");
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = solved();
        s.execute("results.vectors", &json!({"step": "Bend"})).unwrap();
        let before = s.results_view.clone();
        for p in [
            json!({"field": "stress"}),
            json!({"field": "velocity"}),
            json!({"field": "heat_flux"}),
            json!({"size": 0}),
            json!({"size": 1e9}),
            json!({"count": 0}),
            json!({"count": 1_000_000}),
            json!({"count": -1}),
            json!({"step": "Nope"}),
            json!({"step": "Modes"}),
        ] {
            let e = s.execute("results.vectors", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
            assert_eq!(s.results_view, before, "{p}");
        }
    }
}
