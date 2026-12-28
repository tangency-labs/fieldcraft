//! The cylinder-wake sample: air past a 10 mm cylinder at Reynolds number 100, a finite-volume
//! flow on the O-grid of 23 blocks ([`prepare`], [`seeds`]) one hexahedron deep. Its Strouhal
//! number is Williamson's fit ([`strouhal`]).

use fieldcraft_geometry::Shape;
use fieldcraft_model::units::{Quantity, Typed};
use fieldcraft_model::{Fluid, library};
use serde_json::{Value, json};

use super::sample_value;
use crate::{EngineError, Result};

/// The cylinder's diameter and the Reynolds number the flow is set at, ρ U D / μ.
pub const DIAMETER: Typed = Typed::new(10.0, "mm");
pub const REYNOLDS: f64 = 100.0;
/// The mesh: cells per quarter circle of the hole, the first cell off it (mm, 0.0195 D), and the
/// block size the blocks without seeds take.
const QUARTER_CELLS: u32 = 32;
const FIRST_CELL: f64 = 0.195;
const BLOCK_SIZE: f64 = 8.0;
/// Frames kept per shedding period (the period from [`strouhal`]), from the start to the end of the run: the sample's
/// replay choice, enough to follow each vortex across a period.
const FRAMES_PER_PERIOD: f64 = 8.0;
/// The probes' mid-plane height above the plate's (mm).
const PROBE_HEIGHT: f64 = 0.5;
/// The Wake view's upstream edge (mm), past the plate's: the contour legend covers the left of the app's viewport (about
/// 0.45 of its width at 1.6:1), and this edge puts the cylinder to the right of it.
const WAKE_UPSTREAM: f64 = -350.0;
/// The plate of [`DESIGN`] (mm): its outlet at 40 D, half its width, its thickness (a test holds [`DESIGN`] to them).
const OUTLET: f64 = 400.0;
const PLATE_HALF: f64 = 200.0;
const PLATE_THICKNESS: f64 = 1.0;
/// Simulated convective times D/U.
const CONVECTIVE_TIMES: f64 = 150.0;
/// The inflow's start-up gust, a fraction of the speed.
const GUST: f64 = 0.05;
/// The saved vorticity contour range, ± this multiple of U/D: a display choice of the sample, not physics. Measured on the
/// solved wake at its last frame: the largest |ω| beyond 1 D behind the cylinder, off the wall layer, 2.61 U/D, rounded up.
pub const VORTICITY_RANGE: f64 = 3.0;
/// Two converged discretisations of this flow (Re 100, lateral boundaries 16 D apart) give St 0.1624 and 0.1661: Behr,
/// Hastreiter, Mittal & Tezduyar, Comput. Methods Appl. Mech. Engrg. 123:309–316, 1995, Table 4 (mesh M320).
#[cfg(test)]
const BEHR_ST: [f64; 2] = [0.1624, 0.1661];
/// Acceptance of the measured Strouhal number, relative to [`strouhal`]: the spread between the two discretisations of
/// [`BEHR_ST`]. The sample's lateral boundaries are 20 D from the cylinder, past the 8 D beyond which they move St by less
/// than 1 % (Behr et al. 1995, p. 313), and Williamson's fit holds his data to 0.06 % (J. Fluid Mech. 206:579, p. 607): the
/// discretisation is what is left to bound.
#[cfg(test)]
const ST_TOLERANCE: f64 = (BEHR_ST[1] - BEHR_ST[0]) / BEHR_ST[0];

/// The plate: 600 × 400 × 1 mm of air with a Ø10 hole at the origin, x from −200 to 400.
pub const DESIGN: &str = r#"{"commands": [
    {"command": "solid.box", "params": {"length": 600, "width": 400, "height": 1, "corner": [-200, -200, 0], "body_name": "Air"}},
    {"command": "solid.cylinder", "params": {"diameter": 10, "height": 1, "base": [0, 0, 0], "axis": "Z", "operation": "cut", "targets": ["Air"]}}
]}"#;

/// The cell round the hole after [`prepare`]'s partitions: the partition rule names the negative
/// side of each cut `a` and the positive `b`, so it is `Air/b/a/b/a`; its diagonals cut it into
/// `…/a` and `…/b`.
const CENTRE: &str = "Air/b/a/b/a";

/// The datum planes (x = −15, 15, 150; y = −15, 15, −50, 50) and their partitions, then the two
/// diagonals of the cell round the hole.
pub fn prepare() -> Value {
    let planes = [("XL", "yz", -15), ("XR", "yz", 15), ("XW", "yz", 150), ("YB", "zx", -15), ("YT", "zx", 15), ("YBB", "zx", -50), ("YTT", "zx", 50)];
    let mut steps = Vec::new();
    for (name, plane, offset) in planes {
        steps.push(json!({"command": "geometry.datum", "params": {"name": name, "by": {"type": "offset", "plane": plane, "offset": offset}}}));
        steps.push(json!({"command": "geometry.partition", "params": {"name": format!("P{name}"), "datum": name}}));
    }
    for (name, normal) in [("D1", [1, -1, 0]), ("D2", [1, 1, 0])] {
        steps.push(
            json!({"command": "geometry.datum", "params": {"name": name, "by": {"type": "point_normal", "point": [0, 0, 0], "normal": normal}}}),
        );
    }
    steps.push(json!({"command": "geometry.partition", "params": {"name": "PD1", "datum": "D1", "bodies": [CENTRE]}}));
    steps.push(
        json!({"command": "geometry.partition", "params": {"name": "PD2", "datum": "D2", "bodies": [format!("{CENTRE}/a"), format!("{CENTRE}/b")]}}),
    );
    Value::Array(steps)
}

/// Williamson's least-squares fit of the shedding Strouhal number, St = A/Re + B + C·Re, for
/// parallel shedding in 2D simulations (J. Fluid Mech. 206, 1989, eq. 6).
pub fn strouhal(re: f64) -> f64 {
    const A: f64 = -3.3265;
    const B: f64 = 0.1816;
    const C: f64 = 1.600e-4;
    A / re + B + C * re
}

/// The graded lines of the mesh: each `(count, ratio)` (ratio of the last cell over the first)
/// for the square's sides and the arcs, the wake and the far field, and the radial series from
/// the hole to the square.
struct Grading {
    radial: (u32, f64),
    up: (u32, f64),
    wake: (u32, f64),
    far: (u32, f64),
    band: (u32, f64),
    side: (u32, f64),
}

/// The n cells of the geometric series of first cell `first` that fills `length`, growing by at most `growth`, and its
/// last cell over its first.
fn graded(length: f64, first: f64, growth: f64) -> (u32, f64) {
    let n = (libm::log(1.0 + length * (growth - 1.0) / first) / libm::log(growth)).ceil().max(1.0);
    (n as u32, fieldcraft_model::powi(series_ratio(length, first, n as i32), n as i32 - 1))
}

/// A growth ratio this close to 1 is 1: the series' closed form divides by q − 1, so it takes the n equal cells instead.
const UNIT_RATIO: f64 = 1e-12; // unit-factors: a dimensionless ratio's distance from 1, not a conversion
/// The bracket the bisection searches the growth ratio in: a graded mesh's ratios lie well inside it.
const RATIO_BRACKET: (f64, f64) = (1e-3, 10.0); // unit-factors: dimensionless growth ratios, not a conversion
/// Positions on the plate (mm) closer than this fraction of D are one point: far below the first cell (0.0195 D).
const SAME_POINT: f64 = 1e-7;

/// The ratio q of n cells, the first `first` long, that fill `length`: first·(qⁿ − 1)/(q − 1) = length.
fn series_ratio(length: f64, first: f64, n: i32) -> f64 {
    let fill = |q: f64| if (q - 1.0).abs() < UNIT_RATIO { first * f64::from(n) } else { first * (fieldcraft_model::powi(q, n) - 1.0) / (q - 1.0) };
    let (mut lo, mut hi) = RATIO_BRACKET;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if fill(mid) < length { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// The grading for `n_c` cells per quarter circle and a first cell `wall` off the hole (mm): the
/// square's edges are `n_c` even cells of length `edge`; radially the series from `wall` to
/// `edge` over the 10 mm between the hole and the square; away from the square 10 % growth, 1 %
/// along the wake to x = 150, 3 % across the bands to |y| = 50.
fn grading(n_c: u32, wall: f64) -> Grading {
    let edge = 30.0 / f64::from(n_c);
    let q = (10.0 - wall) / (10.0 - edge);
    let n_r = (libm::log(edge / wall) / libm::log(q)).round() as u32 + 1;
    let radial = (n_r, fieldcraft_model::powi(series_ratio(10.0, wall, n_r as i32), n_r as i32 - 1));
    let up = graded(185.0, edge, 1.1);
    let wake = graded(135.0, edge, 1.01);
    let far = graded(250.0, edge * wake.1, 1.1);
    let band = graded(35.0, edge, 1.03);
    let side = graded(150.0, edge * band.1, 1.1);
    Grading { radial, up, wake, far, band, side }
}

/// The hexahedra the blocks of [`grading`] hold: the 23 blocks' cells less the square's `n_c²`
/// cells, plus the `4 n_c n_r` radial cells of the four arcs.
#[cfg(test)]
pub fn hexahedra(n_c: u32, wall: f64) -> u64 {
    let g = grading(n_c, wall);
    let (columns, rows) = (g.up.0 + n_c + g.wake.0 + g.far.0, 2 * (g.side.0 + g.band.0) + n_c);
    u64::from(columns * rows - n_c * n_c + 4 * n_c * g.radial.0)
}

/// The edge seeds of the O-grid blocks of `bodies` (the design after [`prepare`]): every edge on
/// the plate's bottom face that lies on a line of the grading (or on the hole, a radial line)
/// gets its count and bias, an edge two cells share once.
pub fn seeds(bodies: &[Shape], n_c: u32, wall: f64) -> Result<Vec<Value>> {
    let g = grading(n_c, wall);
    let radial = g.radial;
    let columns = [(-200.0, -15.0, g.up, -15.0), (-15.0, 15.0, (n_c, 1.0), 0.0), (15.0, 150.0, g.wake, 15.0), (150.0, 400.0, g.far, 150.0)];
    let rows = [
        (-200.0, -50.0, g.side, -50.0),
        (-50.0, -15.0, g.band, -15.0),
        (-15.0, 15.0, (n_c, 1.0), 0.0),
        (15.0, 50.0, g.band, 15.0),
        (50.0, 200.0, g.side, 50.0),
    ];
    // Positions in the design's millimetres, compared and keyed at a fraction of D.
    let tolerance = SAME_POINT * DIAMETER.value;
    let near = |a: f64, b: f64| (a - b).abs() < tolerance;
    let mut seeded: Vec<[i64; 4]> = Vec::new();
    let mut commands = Vec::new();
    for body in bodies {
        for e in body.edges()? {
            let (a, b) = (e.points[0], e.points[e.points.len() - 1]);
            if !(near(a[2], 0.0) && near(b[2], 0.0)) {
                continue;
            }
            // The count, the ratio and the fine end of the edge's line.
            let line = |span: &[(f64, f64, (u32, f64), f64)], k: usize| {
                let (lo, hi) = (a[k].min(b[k]), a[k].max(b[k]));
                span.iter().find(|l| near(l.0, lo) && near(l.1, hi)).map(|l| {
                    let mut fine = a;
                    fine[k] = l.3;
                    (l.2, fine)
                })
            };
            let (ra, rb) = (libm::hypot(a[0], a[1]), libm::hypot(b[0], b[1]));
            let found = if near(a[1], b[1]) {
                line(&columns, 0)
            } else if near(a[0], b[0]) {
                line(&rows, 1)
            } else if near(ra.min(rb), 5.0) && !near(ra, rb) {
                Some((radial, if ra < rb { a } else { b }))
            } else {
                None
            };
            let Some(((count, ratio), fine)) = found else { continue };
            // An edge two cells share is seeded once.
            let mut key = [a, b].map(|p| [(p[0] / tolerance).round() as i64, (p[1] / tolerance).round() as i64]);
            key.sort_unstable();
            let key = [key[0][0], key[0][1], key[1][0], key[1][1]];
            if seeded.contains(&key) {
                continue;
            }
            seeded.push(key);
            let mut p = json!({"edges": [{"body": body.name, "edge": e.name}], "count": count});
            if ratio > 1.0 {
                let d = |p: [f64; 3]| libm::hypot(p[0] - fine[0], p[1] - fine[1]);
                p["bias"] = json!({"ratio": ratio, "toward": if d(a) < d(b) { "start" } else { "end" }});
            }
            commands.push(p);
        }
    }
    Ok(commands)
}

/// The Wake view: a top view fitted to the box from [`WAKE_UPSTREAM`] to the outlet (y across the plate), so the cylinder sits
/// clear of the legend. A camera only (no results): it applies once the step is shown.
fn wake_view() -> Value {
    json!({"name": "Wake", "camera": {"yaw": 0, "pitch": 90, "box": {
        "min": [WAKE_UPSTREAM, -PLATE_HALF, 0.0], "max": [OUTLET, PLATE_HALF, PLATE_THICKNESS]
    }}, "results": false})
}

/// The model: the samples' units, the O-grid's seeds and the blocks, Air from the library at
/// 20 °C, the region `Wake` (inflow on the left and the two sides with a gust, outflow on the
/// right, the cylinder a wall at rest) and the step `Flow`. The inflow speed U gives
/// Re = U D / ν with ν = μ/ρ of that library air.
pub fn script(bodies: &[Shape]) -> Result<Value> {
    let temperature = library::DEFAULT_TEMPERATURE;
    let air = library::entry("air")?.material(temperature, temperature)?;
    let (Some(density), Some(Fluid::Newtonian { viscosity })) = (air.density, air.fluid) else {
        return Err(EngineError::Params("the library's air has no density and viscosity".into()));
    };
    // A constant of a known unit always converts; a NaN would be refused by the command it went into.
    let diameter = DIAMETER.si(Quantity::Length).unwrap_or(f64::NAN);
    let speed = REYNOLDS * (viscosity / density) / diameter;
    let convective = diameter / speed;
    let period = convective / strouhal(REYNOLDS);
    let end = CONVECTIVE_TIMES * convective;
    // The whole run, from the start-up through the street forming to the settled street.
    let frames = (end / (period / FRAMES_PER_PERIOD)).ceil() as u32;
    let u = sample_value(Quantity::Velocity, Typed::new(speed, "m/s"));
    let d = sample_value(Quantity::Length, DIAMETER);
    let probe = |x: f64| json!([x, 0.0, PROBE_HEIGHT]);
    let face = |f: &str| json!({"body": "Air", "face": f});
    let inflow = json!({"type": "inflow", "velocity": [u, 0.0, 0.0], "gust": GUST});
    let mut script = vec![json!({"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}})];
    script.extend(seeds(bodies, QUARTER_CELLS, FIRST_CELL)?.into_iter().map(|p| json!({"command": "mesh.seed.edge", "params": p})));
    script.extend([
        json!({"command": "mesh.hex.blocks", "params": {"size": BLOCK_SIZE}}),
        json!({"command": "model.material.library.add", "params": {"entry": "air", "name": "Air", "temperature": "20 °C"}}),
        json!({"command": "model.fluid_region.create", "params": {"name": "Wake", "material": "Air", "boundaries": [
            {"faces": [face("F1:-x")], "condition": inflow.clone()},
            {"faces": [face("F1:-y"), face("F1:+y")], "condition": inflow},
            {"faces": [face("F1:+x")], "condition": {"type": "outflow", "pressure": 0}}
        ]}}),
        json!({"command": "model.step.create", "params": {"name": "Flow", "procedure": {
            "type": "fluid_fv", "domain": "Wake", "end_time": end, "frames": frames,
            "vorticity_range": VORTICITY_RANGE, "probes": [probe(2.0 * d), probe(5.0 * d)]
        }}}),
        json!({"command": "view.save", "params": wake_view()}),
    ]);
    Ok(Value::Array(script))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Session;

    /// The sample's model before its step: the blocks meshed and the region set up.
    fn opened() -> Session {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cylinder-wake"})).unwrap();
        s
    }

    /// The sample's Strouhal number is Williamson's fit at its Reynolds number.
    #[test]
    fn the_strouhal_fit_is_williamsons_at_re_100() {
        assert!((strouhal(REYNOLDS) - 0.164335).abs() < 1e-9, "{}", strouhal(REYNOLDS));
    }

    /// The grading of the O-grid blocks holds the example's 25,556 hexahedra (the sample's mesh, by its counts alone).
    #[test]
    fn the_wake_grading_holds_the_examples_hexahedra() {
        assert_eq!(hexahedra(32, FIRST_CELL), 25_556);
    }

    /// The sample opens ready to solve: its mesh of 25,556 hexahedra, a clean check and a ready region. 13 s (the mesh).
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn the_cylinder_wake_opens_ready_to_solve() {
        let mut s = opened();
        assert_eq!(s.model.elements().values().filter(|e| e.kind == fieldcraft_model::ElementKind::Hex8).count(), 25_556);
        let check = s.execute("model.check", &json!({})).unwrap();
        assert_eq!(check["errors"].as_u64(), Some(0), "{check}");
        let region = s.execute("model.fluid_region.check", &json!({"region": "Wake"})).unwrap();
        assert_eq!(region["ok"], true, "{region}");
    }

    /// The plate the design draws is the one the view and the probes are placed on: its outlet, half width and thickness.
    #[test]
    fn the_design_is_the_plate_of_the_constants() {
        let design: Value = serde_json::from_str(DESIGN).unwrap();
        let plate = &design["commands"][0]["params"];
        let (length, width, height) = (plate["length"].as_f64().unwrap(), plate["width"].as_f64().unwrap(), plate["height"].as_f64().unwrap());
        let corner = |i: usize| plate["corner"][i].as_f64().unwrap();
        assert_eq!((corner(0) + length, corner(1), width / 2.0, height), (OUTLET, -PLATE_HALF, PLATE_HALF, PLATE_THICKNESS));
    }

    /// The Wake view is the sample's current view: at any viewport aspect the cylinder sits at its box's share of the
    /// upstream run, and past the contour legend (about 0.45 of the width at 1.6:1, the app's legend); the box spans the
    /// picture's width below 2:1, where it is the wider of the two.
    #[test]
    fn the_wake_view_fits_its_box_with_the_cylinder_clear_of_the_legend() {
        let s = opened();
        assert_eq!(s.view.current.as_deref(), Some("Wake"));
        let Some(view) = s.view.saved("Wake") else { panic!("the sample's Wake view") };
        let camera = view.camera.as_ref().expect("a camera");
        let corner = |k: &str, i: usize| camera["box"][k][i].as_f64().expect("a box corner");
        assert!((corner("min", 0) - WAKE_UPSTREAM).abs() < 1e-9 && (corner("max", 0) - OUTLET).abs() < 1e-9, "{camera:?}");
        let aim = crate::view::camera(&Value::Object(camera.clone())).unwrap();
        let to_si = |mm: f64| s.units().to_si(fieldcraft_model::units::Quantity::Length, mm).unwrap();
        let (left, right, cylinder) = (to_si(WAKE_UPSTREAM), to_si(OUTLET), to_si(0.0));
        let margin = fieldcraft_render::FIT_MARGIN;
        let share = -WAKE_UPSTREAM / (OUTLET - WAKE_UPSTREAM);
        for aspect in [1.13, 1.6, 2.0] {
            let cam = crate::view::aim(&s, &aim, fieldcraft_render::Camera::default(), aspect).unwrap();
            let (w, h) = (aspect * 1000.0, 1000.0);
            let x = |p: f64| cam.to_screen(fieldcraft_render::Vec3::new(p, 0.0, 0.0), w, h, 1.0).unwrap().0 / w;
            let (fl, fr, fc) = (x(left), x(right), x(cylinder));
            assert!(fl >= margin - 1e-9 && fr <= 1.0 - margin + 1e-9, "aspect {aspect}: box {fl}..{fr}");
            assert!(((fc - fl) / (fr - fl) - share).abs() < 1e-9, "aspect {aspect}: cylinder at {fc}");
            if aspect == 1.6 {
                assert!(fc > 0.45, "aspect {aspect}: the cylinder clears the legend at {fc}");
            }
            if aspect < 2.0 {
                assert!((fl - margin).abs() < 1e-9 && (fr - (1.0 - margin)).abs() < 1e-9, "a wide box fills the width");
            }
        }
    }

    /// The sample's step carries the saved vorticity range its display is set to.
    #[test]
    fn the_cylinder_wake_step_carries_its_saved_vorticity_range() {
        let s = opened();
        let Some(step) = s.model.step("Flow") else { panic!("the sample's step") };
        let fieldcraft_model::Procedure::FluidFv(flow) = &step.procedure else { panic!("a finite-volume step") };
        assert_eq!(flow.vorticity_range, Some(VORTICITY_RANGE));
    }
    /// The sample's first 20 CPU steps stay finite and move the fluid (the inflow's start-up and the wall's no-slip hold).
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn the_cylinder_wake_starts_on_the_cpu() {
        let s = opened();
        let limits = fieldcraft_fv::Limits::default();
        let c = crate::fv::case::case(&s.model, "Flow", &limits).unwrap();
        let initial = |_: [f64; 3]| (c.fluid.density, c.initial_velocity);
        let mut solver = fieldcraft_fv::step::Solver::new(&c.mesh, &c.boundaries, c.fluid, c.dt.value, &initial, &limits).unwrap();
        for _ in 0..20 {
            solver.step().unwrap();
        }
        assert!(solver.mass().is_finite() && solver.kinetic_energy().is_finite() && solver.kinetic_energy() > 0.0);
    }

    /// The lift of the cylinder sheds at Williamson's Strouhal number: the lift's frequency over the second half of the
    /// run (past the inflow's start-up ramp) against [`strouhal`], within [`ST_TOLERANCE`]. The CPU run of the sample (2 h on
    /// an M4 Max): nightly.
    #[test]
    #[ignore = "heavy: cargo xtask test --nightly (an hour or more)"]
    fn nightly_the_cylinder_wake_sheds_at_williamsons_strouhal_number() {
        let s = opened();
        let run = crate::fv::run::solve(&s.model, "Flow", &crate::fv::run::Options::default()).unwrap();
        let r = run.result;
        let reference = r.reference.as_ref().unwrap();
        let [group] = r.history.groups.as_slice() else { panic!("one wall group (the cylinder)") };
        let lift: Vec<f64> = group.forces.iter().map(|f| f.iter().zip(reference.lift).map(|(a, b)| a * b).sum()).collect();
        let end = r.history.times.last().copied().unwrap();
        let magnitude: Vec<f64> = group.forces.iter().map(|f| f.iter().map(|a| a * a).sum::<f64>().sqrt()).collect();
        let c = crate::fv::case::case(&s.model, "Flow", &fieldcraft_fv::Limits::default()).unwrap();
        let limit = fieldcraft_fv::shedding::acoustic_limit(c.mesh.points(), c.fluid.sound_speed);
        let shed = fieldcraft_fv::shedding::shedding(&r.history.times, &lift, &magnitude, end / 2.0, limit).unwrap();
        let measured = shed.frequency * reference.length / reference.speed;
        let expected = strouhal(REYNOLDS);
        eprintln!("St {measured} against {expected} ({:+.2} %)", 100.0 * (measured / expected - 1.0));
        assert!((measured - expected).abs() <= ST_TOLERANCE * expected, "St {measured} against {expected}");
    }
}
