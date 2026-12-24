//! `results.fluid.energy` and `results.fluid.exchanger`: a lattice step's heat balance over a window of saved frames, and
//! what two streams exchange (the numerics: [`fieldcraft_lbm::budget`]).

use fieldcraft_lbm::FluidResult;
use fieldcraft_lbm::budget::{Arrangement, PortMean, Side, StreamMean, Window, exchanger};
use fieldcraft_model::units::Quantity as Q;
use fieldcraft_model::{BoxFace, DisplaySystem};
use serde_json::{Value, json};

use super::opt;
use super::results::{Cell, Table, Want, step_for};
use crate::requirement::Requirement;
use crate::results::{shown, unit_of};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const ENERGY: CommandSpec = CommandSpec {
    id: "results.fluid.energy",
    label: "Heat Balance",
    params: r#"{"step": "Flow", "start": 2.0, "end": 5.0} — the heat balance of a lattice fluid step with heat over the saved frames from `start` to `end` (left out: the last two): per open face the heat carried in and out above `reference_temperature` (the mixed temperature of all that enters over the window) with its mass flow and mixed temperature; per wall the heat it takes from the fluid (conducting solids included, negative for one that heats it), averaged over its recorded history; the rate at which the fluid stores heat, from the window's first and last frame. `residual` is in minus out, walls and storage, and `residual_fraction` it over the larger of all the heat given to the fluid and all it gave up. With one frame in the window the storage is null and the flow taken as steady (`steady_assumed`). The residual holds what is not measured: conduction through the open faces, transport between saved frames, fluid cut off at curved walls, weak compressibility. A measurement of how closed the run is, not a validation. Replies `rows` and the same table as `csv`. Refuses stale and free-surface results and melting or freezing fluids"#,
    form: Some(super::forms::FLUID_ENERGY),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::FluidResult],
    run: energy,
};

pub const EXCHANGER: CommandSpec = CommandSpec {
    id: "results.fluid.exchanger",
    label: "Heat Exchanger",
    params: r#"{"hot": {"step": "Flow", "inlet": "x_min", "outlet": "x_max"}, "cold": {"step": "Flow", "inlet": "x_max", "outlet": "x_min"} | {"temperature": 25}, "arrangement": "counterflow" | "parallel", "start": 2.0, "end": 5.0} — what a hot and a cold stream exchange, averaged over the saved frames from `start` to `end` (left out: the last two). A stream is what flows in through the open box face `inlet` and out through `outlet` of a solved lattice step with heat (`step`: the one shown), so two passages may share a pair of faces in opposite directions; or a side is held at a `temperature`. Replies per side the mixed inlet and outlet temperatures, the mass flows, their `flow_mismatch` and the `duty` (at the inlet mass flow); `capacity_ratio` Cmin/Cmax, `effectiveness` (the temperature change of the stream with Cmin over the inlets' difference), `log_mean_difference` for the `arrangement` (default counterflow; null where the temperatures cross) and `transfer_units` NTU = UA/Cmin from it; `rows` and `csv`. The duties are given apart: they differ by losses, storage and the run's error. Refuses stale results"#,
    form: Some(super::forms::FLUID_EXCHANGER),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::FluidResult],
    run: exchange,
};

/// The current lattice result `p` names, for a budget: with heat, without a free surface or a phase change.
fn heated(s: &Session, p: &Value) -> Result<(String, std::sync::Arc<StepResult>)> {
    let step = step_for(s, p, Want::Fluid)?;
    let result = super::path::current_result(s, &step)?;
    let StepResult::Fluid(r) = result.as_ref() else {
        return Err(EngineError::invalid("step", format!("step `{step}` is not a lattice fluid step")));
    };
    if r.surface.is_some() {
        return Err(EngineError::Params("heat budgets do not support free-surface results yet".into()));
    }
    let domain = s.model.step(&step).and_then(|x| x.procedure.fluid_domain()).and_then(|d| s.model.fluid_domains().get(d));
    if domain.and_then(|d| s.model.material(&d.material)).is_some_and(|m| m.phase_change.is_some()) {
        return Err(EngineError::Params("heat budgets do not count latent heat yet: the fluid melts or freezes".into()));
    }
    if r.port_properties.and_then(|p| p.specific_heat).is_none() {
        return Err(EngineError::invalid("step", format!("step `{step}` was solved without heat")));
    }
    Ok((step, result))
}

/// The window `p` gives in `r`.
fn window(r: &FluidResult, p: &Value) -> Result<Window> {
    let time = |key: &str| -> Result<Option<f64>> {
        match opt::<Option<f64>>(p, key)?.flatten() {
            Some(t) if !t.is_finite() => Err(EngineError::invalid(key, "must be a finite time")),
            t => Ok(t),
        }
    };
    Ok(r.window(time("start")?, time("end")?)?)
}

/// The reply's rows and their CSV: who (a face, a wall, a side), what, its value and unit.
struct Rows<'a> {
    display: &'a DisplaySystem,
    rows: Vec<Value>,
    table: Table,
}

impl<'a> Rows<'a> {
    fn new(display: &'a DisplaySystem) -> Rows<'a> {
        let header = ["of", "body", "quantity", "value", "unit"].map(String::from).to_vec();
        Rows { display, rows: Vec::new(), table: Table { header, rows: Vec::new() } }
    }

    fn add(&mut self, of: &str, body: Option<&str>, quantity: &str, q: Q, value: Option<f64>) {
        let value = value.map(|v| shown(q, v, self.display)).filter(|v| v.is_finite());
        let unit = unit_of(q, self.display);
        self.rows.push(json!({"of": of, "body": body, "quantity": quantity, "value": value, "unit": unit}));
        let text = |t: Option<&str>| t.map_or(Cell::Empty, |t| Cell::Text(t.into()));
        self.table.rows.push(vec![
            Cell::Text(of.into()),
            text(body),
            Cell::Text(quantity.into()),
            value.map_or(Cell::Empty, Cell::Number),
            text(unit.as_deref()),
        ]);
    }
}

fn window_json(w: &Window, display: &DisplaySystem) -> Value {
    json!({"start": shown(Q::Time, w.from, display), "end": shown(Q::Time, w.to, display), "frames": w.frames.len(), "unit": unit_of(Q::Time, display)})
}

fn energy(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, result) = heated(s, p)?;
    let StepResult::Fluid(r) = result.as_ref() else { return Err(EngineError::Params("the heat balance needs a lattice result".into())) };
    let b = r.energy_balance(&window(r, p)?)?;
    let display = s.units();
    let mut out = Rows::new(display);
    for (port, heat_in, heat_out) in &b.ports {
        let face = port.face.name();
        for (name, stream, heat) in [("inflow", &port.inflow, heat_in), ("outflow", &port.outflow, heat_out)] {
            out.add(face, None, &format!("{name}_mass_flow"), Q::MassFlow, stream.mass_flow);
            out.add(face, None, &format!("{name}_temperature"), Q::Temperature, stream.temperature);
            out.add(face, None, &format!("{name}_heat"), Q::Power, Some(*heat));
        }
    }
    for (wall, heat) in r.heat.iter().zip(&b.walls) {
        out.add(&wall.name, wall.body.as_deref(), "wall_heat", Q::Power, Some(*heat));
    }
    out.add("fluid", None, "storage", Q::Power, b.storage);
    out.add("fluid", None, "residual", Q::Power, Some(b.residual));
    let power = |v: f64| shown(Q::Power, v, display);
    Ok(json!({
        "step": step,
        "window": window_json(&b.window, display),
        "steady_assumed": b.storage.is_none(),
        "reference_temperature": shown(Q::Temperature, b.reference, display),
        "heat_in": power(b.ports.iter().map(|(_, i, _)| i).sum()),
        "heat_out": power(b.ports.iter().map(|(_, _, o)| o).sum()),
        "wall_heat": power(b.walls.iter().sum()),
        "storage": b.storage.map(power),
        "residual": power(b.residual),
        "residual_fraction": b.fraction,
        "units": {"power": unit_of(Q::Power, display), "temperature": unit_of(Q::Temperature, display)},
        "rows": out.rows,
        "csv": out.table.csv(),
    }))
}

/// One side of an exchanger as asked for: the stream measured, with where it was, or a held temperature.
enum Measured {
    Stream { step: String, inlet: BoxFace, outlet: BoxFace, window: Window, entering: StreamMean, leaving: StreamMean, side: Side },
    Held(Side),
}

impl Measured {
    fn side(&self) -> Side {
        match self {
            Measured::Stream { side, .. } | Measured::Held(side) => *side,
        }
    }
}

/// The side `key` of the exchanger; `whole` holds the window.
fn measured(s: &Session, whole: &Value, key: &str) -> Result<Measured> {
    let at = |field: &str| format!("{key}.{field}");
    let Some(p) = whole.get(key).filter(|v| v.is_object()) else {
        return Err(EngineError::invalid(key, "is required: {\"inlet\", \"outlet\"} of a stream, or {\"temperature\"}"));
    };
    let face = |field: &str| -> Result<Option<BoxFace>> {
        let Some(name) = opt::<Option<String>>(p, field)?.flatten() else { return Ok(None) };
        let face = BoxFace::ALL.into_iter().find(|f| f.name() == name);
        face.map(Some).ok_or_else(|| EngineError::invalid(at(field), "use x_min, x_max, y_min, y_max, z_min or z_max"))
    };
    let (inlet, outlet) = (face("inlet")?, face("outlet")?);
    if let Some(t) = opt::<Option<f64>>(p, "temperature")?.flatten() {
        if inlet.is_some() || outlet.is_some() {
            return Err(EngineError::invalid(at("temperature"), "is for a side without a stream: leave out `inlet` and `outlet`"));
        }
        if !(t.is_finite() && t >= 0.0) {
            return Err(EngineError::invalid(at("temperature"), "must be a temperature above absolute zero"));
        }
        return Ok(Measured::Held(Side { inlet: t, outlet: t, capacity_rate: None }));
    }
    let (Some(inlet), Some(outlet)) = (inlet, outlet) else {
        return Err(EngineError::invalid(key, "needs the faces its stream enters and leaves by (`inlet`, `outlet`), or a `temperature`"));
    };
    if inlet == outlet {
        return Err(EngineError::invalid(at("outlet"), "must be another face than the inlet"));
    }
    let (step, result) = heated(s, p)?;
    let StepResult::Fluid(r) = result.as_ref() else { return Err(EngineError::Params("an exchanger's streams are lattice results".into())) };
    let window = window(r, whole)?;
    let ports = r.mean_ports(&window)?;
    let stream = |face: BoxFace, field: &str, pick: fn(&PortMean) -> StreamMean| -> Result<(StreamMean, f64, f64)> {
        let port = ports.iter().find(|p| p.face == face);
        let port = port.ok_or_else(|| EngineError::invalid(at(field), format!("face `{}` of step `{step}` is not open", face.name())))?;
        let s = pick(port);
        match (s.temperature, s.mass_flow.filter(|m| *m > 0.0)) {
            (Some(t), Some(m)) => Ok((s, t, m)),
            _ => Err(EngineError::invalid(
                at(field),
                format!("nothing flows {} through `{}` in this window", if field == "inlet" { "in" } else { "out" }, face.name()),
            )),
        }
    };
    let (entering, t_in, mass) = stream(inlet, "inlet", |p| p.inflow)?;
    let (leaving, t_out, _) = stream(outlet, "outlet", |p| p.outflow)?;
    let capacity_rate = r.port_properties.and_then(|p| p.specific_heat).map(|c| c * mass);
    let side = Side { inlet: t_in, outlet: t_out, capacity_rate };
    Ok(Measured::Stream { step, inlet, outlet, window, entering, leaving, side })
}

fn exchange(s: &mut Session, p: &Value) -> Result<Value> {
    let arrangement = opt::<Option<Arrangement>>(p, "arrangement")?.flatten().unwrap_or(Arrangement::Counterflow);
    let (hot, cold) = (measured(s, p, "hot")?, measured(s, p, "cold")?);
    if let (Measured::Stream { step: a, inlet: i, outlet: m, .. }, Measured::Stream { step: b, inlet: j, outlet: n, .. }) = (&hot, &cold)
        && a == b
    {
        if i == j {
            return Err(EngineError::invalid("cold.inlet", "is the hot stream's inlet: what enters one face is one stream"));
        }
        if m == n {
            return Err(EngineError::invalid("cold.outlet", "is the hot stream's outlet: what leaves one face is one mixed stream"));
        }
    }
    let x = exchanger(hot.side(), cold.side(), arrangement)?;
    let display = s.units();
    let mut out = Rows::new(display);
    let mut side = |name: &str, m: &Measured, duty: Option<f64>| {
        let t = m.side();
        out.add(name, None, "inlet_temperature", Q::Temperature, Some(t.inlet));
        out.add(name, None, "outlet_temperature", Q::Temperature, Some(t.outlet));
        let temperatures = (shown(Q::Temperature, t.inlet, display), shown(Q::Temperature, t.outlet, display));
        let Measured::Stream { step, inlet, outlet, window, entering, leaving, .. } = m else {
            return json!({"held": true, "inlet_temperature": temperatures.0, "outlet_temperature": temperatures.1, "duty": null});
        };
        out.add(name, None, "inlet_mass_flow", Q::MassFlow, entering.mass_flow);
        out.add(name, None, "outlet_mass_flow", Q::MassFlow, leaving.mass_flow);
        let mismatch = entering.mass_flow.zip(leaving.mass_flow).map(|(a, b)| (b - a) / a);
        out.add(name, None, "flow_mismatch", Q::Dimensionless, mismatch);
        out.add(name, None, "duty", Q::Power, duty);
        json!({
            "held": false, "step": step, "inlet": inlet.name(), "outlet": outlet.name(), "window": window_json(window, display),
            "inlet_temperature": temperatures.0, "outlet_temperature": temperatures.1,
            "inlet_mass_flow": entering.mass_flow.map(|m| shown(Q::MassFlow, m, display)),
            "outlet_mass_flow": leaving.mass_flow.map(|m| shown(Q::MassFlow, m, display)),
            "flow_mismatch": mismatch,
            "duty": duty.map(|d| shown(Q::Power, d, display)),
        })
    };
    let (hot, cold) = (side("hot", &hot, x.hot_duty), side("cold", &cold, x.cold_duty));
    out.add("exchanger", None, "capacity_ratio", Q::Dimensionless, Some(x.capacity_ratio));
    out.add("exchanger", None, "effectiveness", Q::Dimensionless, Some(x.effectiveness));
    out.add("exchanger", None, "log_mean_difference", Q::TemperatureDifference, x.log_mean_difference);
    out.add("exchanger", None, "transfer_units", Q::Dimensionless, x.transfer_units);
    Ok(json!({
        "hot": hot, "cold": cold, "arrangement": arrangement,
        "capacity_ratio": x.capacity_ratio,
        "effectiveness": x.effectiveness,
        "log_mean_difference": x.log_mean_difference.map(|d| shown(Q::TemperatureDifference, d, display)),
        "transfer_units": x.transfer_units,
        "units": {
            "temperature": unit_of(Q::Temperature, display), "temperature_difference": unit_of(Q::TemperatureDifference, display),
            "mass_flow": unit_of(Q::MassFlow, display), "power": unit_of(Q::Power, display),
        },
        "rows": out.rows,
        "csv": out.table.csv(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::units::celsius_to_kelvin;

    /// A 10 x 4 x 4 m box of density 2, c_p 5, shown in SI: its lower half (z) flows along +x from 80 to 60 degrees and its
    /// upper half along -x from 20 to 30, at 1 and 2 m/s, over two frames; a wall takes the difference of the duties.
    fn two_passages() -> Session {
        passages(false)
    }

    /// [`two_passages`], with `side_inlet` a third open face: fluid also enters through `y_min`, at 1 m/s.
    fn passages(side_inlet: bool) -> Session {
        let mut s = Session { default_units: crate::units::si().clone(), ..Session::default() };
        let mut r = crate::flow::tests::channel();
        r.open_faces = [true, true, side_inlet, false, false, false];
        r.solid.fill(false);
        r.port_properties = Some(fieldcraft_lbm::PortProperties { density: 2.0, specific_heat: Some(5.0) });
        r.temperature_reference = celsius_to_kelvin(0.0);
        let grid = r.grid;
        for (k, f) in r.frames.iter_mut().enumerate() {
            f.time = 1.0 + k as f64;
            let upper = |c: usize| grid.coords(c)[2] >= 2;
            let first = |c: usize| grid.coords(c)[0] == 0;
            let side = |c: usize| if side_inlet && grid.coords(c)[1] == 0 { 1.0 } else { 0.0 };
            f.velocity = (0..grid.len()).map(|c| [if upper(c) { -2.0 } else { 1.0 }, side(c), 0.0]).collect();
            f.temperature = (0..grid.len())
                .map(|c| match (upper(c), first(c)) {
                    (false, true) => 80.0,
                    (false, false) => 60.0,
                    (true, true) => 30.0,
                    (true, false) => 20.0,
                })
                .collect();
        }
        r.history_times = vec![0.5, 2.5];
        // Hot: 8 m2 at 1 m/s, 80 W/K, 20 K: 1600 W given. Cold: 160 W/K, 10 K: 1600 W taken.
        r.heat = vec![fieldcraft_lbm::HeatHistory { name: "shell".into(), body: None, power: vec![0.0, 0.0] }];
        s.store_result(StepResult::Fluid(Box::new(r)));
        s.results_view = None;
        s
    }

    fn near(v: &Value, want: f64) {
        let got = v.as_f64().unwrap_or(f64::NAN);
        assert!((got - want).abs() < 1e-9 * want.abs().max(1.0), "{got} against {want}");
    }

    #[test]
    fn two_passages_through_the_same_faces_are_two_streams() {
        let mut s = two_passages();
        let p = json!({"hot": {"inlet": "x_min", "outlet": "x_max"}, "cold": {"inlet": "x_max", "outlet": "x_min"}});
        let r = s.execute(EXCHANGER.id, &p).unwrap();
        near(&r["hot"]["inlet_temperature"], celsius_to_kelvin(80.0));
        near(&r["cold"]["outlet_temperature"], celsius_to_kelvin(30.0));
        near(&r["hot"]["duty"], 1600.0);
        near(&r["cold"]["duty"], 1600.0);
        near(&r["hot"]["flow_mismatch"], 0.0);
        near(&r["capacity_ratio"], 0.5);
        // The hot stream has Cmin: 20 K of the 60 K between the inlets. The ends differ by 50 and 40 K.
        near(&r["effectiveness"], 1.0 / 3.0);
        let mean = 10.0 / (50.0f64 / 40.0).ln();
        near(&r["log_mean_difference"], mean);
        near(&r["transfer_units"], 20.0 / mean);
        assert_eq!(r["csv"].as_str().unwrap().lines().count(), r["rows"].as_array().unwrap().len() + 1);
        // Against a surface held at 0 degrees C the hot stream has the only capacity rate.
        let p = json!({"hot": {"inlet": "x_min", "outlet": "x_max"}, "cold": {"temperature": celsius_to_kelvin(0.0)}});
        let r = s.execute(EXCHANGER.id, &p).unwrap();
        near(&r["effectiveness"], 0.25);
        assert_eq!((r["capacity_ratio"].as_f64(), &r["cold"]["duty"]), (Some(0.0), &Value::Null));
    }

    #[test]
    fn the_heat_balance_of_known_fields_closes() {
        let mut s = two_passages();
        let r = s.execute(ENERGY.id, &json!({})).unwrap();
        assert_eq!((r["window"]["frames"].as_u64(), r["steady_assumed"].as_bool()), (Some(2), Some(false)), "{r}");
        // Entering: 80 W/K at 80 and 160 W/K at 20 degrees C.
        near(&r["reference_temperature"], celsius_to_kelvin(40.0));
        for key in ["heat_in", "heat_out", "wall_heat", "storage", "residual"] {
            assert!(r[key].as_f64().unwrap().abs() < 1e-6, "{key}: {r}");
        }
        let one = s.execute(ENERGY.id, &json!({"start": 1.5})).unwrap();
        assert_eq!((one["storage"].clone(), one["steady_assumed"].as_bool()), (Value::Null, Some(true)));
        assert_eq!(one["csv"].as_str().unwrap().lines().next(), Some("of,body,quantity,value,unit"));
    }

    /// Streams that enter by two faces and leave by one mix there: refused, naming the shared face.
    #[test]
    fn two_streams_cannot_share_a_face() {
        let mut s = passages(true);
        let hot = json!({"inlet": "x_min", "outlet": "x_max"});
        for (cold, at) in
            [(json!({"inlet": "y_min", "outlet": "x_max"}), "cold.outlet"), (json!({"inlet": "x_min", "outlet": "x_max"}), "cold.inlet")]
        {
            let e = s.execute(EXCHANGER.id, &json!({"hot": hot, "cold": cold})).unwrap_err().to_string();
            assert!(e.contains(at) && e.contains("is the hot stream's"), "{e}");
        }
    }

    #[test]
    fn budgets_refuse_what_they_cannot_measure() {
        let mut s = two_passages();
        let hot = json!({"inlet": "x_min", "outlet": "x_max"});
        for p in [
            json!({}),
            json!({"hot": hot}),
            json!({"hot": hot, "cold": hot}),
            json!({"hot": hot, "cold": {"inlet": "y_min", "outlet": "x_max"}}),
            json!({"hot": hot, "cold": {"inlet": "x_max"}}),
            json!({"hot": hot, "cold": {"inlet": "x_max", "outlet": "x_max"}}),
            json!({"hot": hot, "cold": {"inlet": "nowhere", "outlet": "x_min"}}),
            json!({"hot": hot, "cold": {"temperature": -5}}),
            json!({"hot": hot, "cold": {"temperature": 280, "inlet": "x_max"}}),
            json!({"hot": hot, "cold": {"temperature": 900}}),
            json!({"hot": {"temperature": 400}, "cold": {"temperature": 300}}),
            json!({"hot": hot, "cold": {"temperature": 280}, "start": 9}),
            json!({"hot": hot, "cold": {"temperature": 280}, "arrangement": "crossed"}),
            json!({"hot": 3, "cold": [1]}),
        ] {
            assert!(s.execute(EXCHANGER.id, &p).is_err(), "{p}");
        }
        for p in [json!({"start": 9}), json!({"end": 0}), json!({"start": "soon"}), json!({"step": "missing"})] {
            assert!(s.execute(ENERGY.id, &p).is_err(), "{p}");
        }
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        assert!(s.execute(ENERGY.id, &json!({})).unwrap_err().to_string().contains("stale"));
    }
}
