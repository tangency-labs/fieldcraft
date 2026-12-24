//! The absorbing layers (`fieldcraft_lbm::absorb`) against their design value: a layer built for the reflection R sends
//! back R of a long wave square to the face, and what linear theory gives at 30°. The packet
//! starts in the free part of a duct, crosses the layer in front of an open face (which reflects all of it), crosses it
//! again and is measured where it started.

mod common;

use common::*;
use fieldcraft_lbm::{Choice, Flow, Limits, Memory, Setup};
use fieldcraft_model::{AbsorbingLayer, BoxFace, Collision, FaceCondition, FluidDomain, Model, Outflow, Procedure, Profile, Refinement};
use std::f64::consts::PI;

const PRESSURE: FaceCondition = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };

fn inflow(u: f64) -> FaceCondition {
    FaceCondition::Velocity { velocity: [u, 0.0, 0.0], profile: Profile::Uniform }
}

fn layer(face: BoxFace, width: f64, reflection: f64, u: Option<f64>) -> AbsorbingLayer {
    AbsorbingLayer { face, width, reflection, reference_velocity: u.map(|u| [u, 0.0, 0.0]) }
}

/// A duct of unit cells along x with periodic sides.
fn duct(cells: [usize; 3], x_min: FaceCondition, x_max: FaceCondition, layers: Vec<AbsorbingLayer>) -> FluidDomain {
    let mut d = domain([0.0; 3], cells.map(|n| n as f64), 1.0);
    for f in [&mut d.faces.y_min, &mut d.faces.y_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Periodic {};
    }
    (d.faces.x_min, d.faces.x_max, d.layers) = (x_min, x_max, layers);
    d
}

/// The duct's model: TRT at τ⁺ = `tau`, a time step of 1.
fn duct_model(d: FluidDomain, tau: f64) -> Model {
    model(1.0, (tau - 0.5) / 3.0, d, collide(4000.0, 1.0, None, Collision::Trt))
}

/// A packet of sound: the wave vector (kx, ky) under the envelope e^(−((x − free/2)/spread)²).
struct Packet {
    free: usize,
    layer: usize,
    /// Cells across the duct.
    across: usize,
    spread: f64,
    wave: [f64; 2],
}

/// The packet's amplitude: its square stays below a reflection of 0.01, and rounding (1e-16 a cell and step) below both.
const AMPLITUDE: f64 = 1e-6;

/// What comes back of a packet, over what was sent.
struct Returned {
    /// The largest |ρ'|.
    amplitude: f64,
    /// Σ ρ' along the duct, over that of the envelope sent: the reflection of the packet's wave of zero wavenumber.
    area: f64,
}

impl Packet {
    /// What comes back from the face x_max held by `end`: the free part when the packet is back at its start.
    /// `reflection`: the layer's; None: no layer.
    fn returned(&self, end: FaceCondition, reflection: Option<f64>) -> Returned {
        let n = self.free + self.layer;
        // The far end is the other kind of open face, at rest, too far to matter.
        let pressure = matches!(end, FaceCondition::Pressure { .. });
        let far_end = if pressure { inflow(0.0) } else { PRESSURE };
        let layers = reflection.map(|r| layer(BoxFace::XMax, self.layer as f64, r, pressure.then_some(0.0))).into_iter().collect();
        let (_, mut flow) = prepare(&duct_model(duct([n, self.across, 1], far_end, end, layers), 0.51), &[]);
        let [kx, ky] = self.wave;
        let k = (kx * kx + ky * ky).sqrt();
        let direction = if k > 0.0 { [kx / k, ky / k] } else { [1.0, 0.0] };
        let (centre, cs) = (0.5 * self.free as f64, (1.0f64 / 3.0).sqrt());
        let grid = *flow.grid();
        flow.set_equilibrium(|cell| {
            let x = grid.centre(cell);
            let e = (x[0] - centre) / self.spread;
            let a = AMPLITUDE * libm::exp(-e * e) * libm::cos(kx * x[0] + ky * x[1]);
            (1.0 + a, [cs * a * direction[0], cs * a * direction[1], 0.0])
        });
        // Sound turns at the centre of the open cell.
        let travel = 2.0 * (n as f64 - 0.5 - centre) / direction[0];
        for _ in 0..(travel / cs).round() as usize {
            flow.step().unwrap();
        }
        let free = (0..grid.len()).filter(|c| grid.coords(*c)[0] < self.free);
        let (mut largest, mut sum) = (0.0f64, 0.0);
        for (rho, _) in free.filter_map(|c| flow.moments(c)) {
            largest = largest.max((rho - 1.0).abs());
            sum += rho - 1.0;
        }
        let sent = AMPLITUDE * self.spread * PI.sqrt() * self.across as f64;
        Returned { amplitude: largest / AMPLITUDE, area: sum / sent }
    }
}

/// Square on, R comes back, from a pressure face upside down. The design is for long waves, and a packet's area is its wave
/// of zero wavenumber (mass and momentum are conserved outside the layer), so the area is R whatever the packet's length.
/// What is left is the velocity face's own correction of its stress trace (`inlet.rs`), which the design leaves out:
/// 3e-4 of R at most in the linear lattice equations solved apart from this crate. The pressure faces are within 1e-5
/// there, and rounding and the squares of the amplitude are as small as the correction. The packet is not infinitely
/// long, so its largest value differs from R (by up to 2 % in the same solution); it is printed. Without the layer the
/// packet comes back whole.
#[test]
fn a_layer_sends_back_its_reflection() {
    let off_design = 1e-3;
    for (end, width, sign) in [(PRESSURE, 20, -1.0), (PRESSURE, 40, -1.0), (inflow(0.0), 20, 1.0), (inflow(0.0), 40, 1.0)] {
        let packet = Packet { free: 400, layer: width, across: 1, spread: 40.0, wave: [0.0; 2] };
        let whole = packet.returned(end, None);
        assert!((sign * whole.area - 1.0).abs() < off_design, "{end:?}: {} without a layer", whole.area);
        for r in [0.1, 0.01] {
            let got = packet.returned(end, Some(r));
            println!("{end:?}, {width} cells: {:.6} for {r}, largest {:.5}", got.area, got.amplitude);
            assert!((sign * got.area / r - 1.0).abs() < off_design, "{end:?}, {width} cells: {} for {r}", got.area);
        }
    }
}

/// At 30° a layer two wavelengths wide sends back what the linear wave equations give for its rate, ρ' and the momentum
/// both relaxing at σ(x) before a face at ρ' = 0. With k_y held, each sweep decays along the slanted path, R^(1/cos θ) in
/// all (0.0700 and 0.0049); the slope of σ adds the rest. The values below are the numerical solution of those equations
/// for the plane wave (Runge–Kutta, 4000 steps over the layer). The wave needs its 24 cells: at 12 the lattice's own error
/// sends back more than 0.01. The packet spreads on its way, so the amplitude is over that without the layer.
#[test]
fn an_oblique_wave_comes_back_as_linear_theory_has_it() {
    let (k, angle) = (2.0 * PI / 24.0, PI / 6.0);
    // Across the duct: one period of the wave, 24 / sin 30° cells.
    let packet = Packet { free: 320, layer: 48, across: 48, spread: 48.0, wave: [k * libm::cos(angle), k * libm::sin(angle)] };
    let whole = packet.returned(PRESSURE, None).amplitude;
    for (r, theory) in [(0.1, 0.07136), (0.01, 0.005445)] {
        let got = packet.returned(PRESSURE, Some(r)).amplitude / whole;
        println!("30°: {got:.5} for {r}, theory {theory}");
        assert!((got / theory - 1.0).abs() < 0.1, "{got} for {r}, theory {theory}");
    }
}

/// The largest departure of the flow's velocity from (u, 0, 0) and of its density from 1.
fn off_stream(flow: &Flow, u: f64) -> f64 {
    (0..flow.grid().len())
        .filter_map(|c| flow.moments(c))
        .fold(0.0, |m, (rho, v)| [rho - 1.0, v[0] - u, v[1], v[2]].into_iter().fold(m, |m: f64, x| m.max(x.abs())))
}

/// A uniform stream at the far field stays as it is. One started from rest under the inlets' ramp settles on it.
#[test]
fn a_stream_at_the_far_field_stays_uniform() {
    let u = 0.05;
    let layers = vec![layer(BoxFace::XMin, 16.0, 0.01, None), layer(BoxFace::XMax, 16.0, 0.01, Some(u))];
    let mut d = duct([64, 4, 4], inflow(u), PRESSURE, layers);
    let mut from_rest = duct_model(d.clone(), 0.55);
    d.initial_velocity = [u, 0.0, 0.0];
    let (_, mut flow) = prepare(&duct_model(d, 0.55), &[]);
    for _ in 0..300 {
        flow.step().unwrap();
    }
    let off = off_stream(&flow, u);
    assert!(off < 1e-12, "{off}");

    let mut s = from_rest.steps()[0].clone();
    if let Procedure::Fluid { inlet_ramp, .. } = &mut s.procedure {
        *inlet_ramp = Some(400.0);
    }
    let name = s.name.clone();
    from_rest.remove_step(&name).unwrap();
    from_rest.add_step(s, None).unwrap();
    let (_, mut flow) = prepare(&from_rest, &[]);
    for _ in 0..1500 {
        flow.step().unwrap();
    }
    let off = off_stream(&flow, u);
    println!("from rest: {off:.2e}");
    assert!(off < 0.01 * u, "{off}");
}

/// A layer too thin and too viscous for its target says so; one that holds it says nothing.
#[test]
fn a_layer_that_misses_its_reflection_warns() {
    let warned = |width: f64, reflection: f64, tau: f64| {
        let d = duct([64, 4, 4], inflow(0.05), PRESSURE, vec![layer(BoxFace::XMin, width, reflection, None)]);
        let s = Setup::new(&duct_model(d, tau), None, &[], &Limits::default()).unwrap();
        s.warnings.iter().any(|w| w.contains("absorbing layer on `x_min`") && w.contains("cannot hold"))
    };
    assert!(warned(2.0, 1e-4, 1.0));
    assert!(!warned(16.0, 0.01, 0.55));
}

/// The memory estimate counts the layers' cells as the flow holds them, 16 bytes each.
#[test]
fn the_memory_estimate_counts_the_layers() {
    let plain = duct_model(duct([64, 3, 3], inflow(0.05), PRESSURE, vec![]), 0.55);
    let layers = vec![layer(BoxFace::XMin, 5.0, 0.1, None), layer(BoxFace::XMax, 7.0, 0.01, Some(0.05))];
    let m = duct_model(duct([64, 3, 3], inflow(0.05), PRESSURE, layers), 0.55);
    let (without, with) = (Memory::estimate(&plain, None, Choice::Cpu).unwrap(), Memory::estimate(&m, None, Choice::Cpu).unwrap());
    let extra = 9 * (5 + 7) * 16;
    assert_eq!((with.setup - without.setup, with.state - without.state), (extra, extra));
    assert_eq!(prepare(&m, &[]).1.heap_bytes() - prepare(&plain, &[]).1.heap_bytes(), extra);
}

/// What a layer does not run with yet is refused by name.
#[test]
fn unsupported_combinations_are_refused() {
    let refused = |d: FluidDomain| Setup::new(&duct_model(d, 0.55), None, &[], &Limits::default()).unwrap_err().to_string();
    let out = || vec![layer(BoxFace::XMax, 8.0, 0.01, Some(0.05))];
    let characteristic = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Characteristic, sigma: None };
    let e = refused(duct([64, 4, 4], inflow(0.05), characteristic, out()));
    assert!(e.contains("not supported yet") && e.contains("characteristic"), "{e}");
    let mut refined = duct([64, 8, 8], inflow(0.05), PRESSURE, out());
    refined.refinement = vec![Refinement { level: 1, min: [20.0, 2.0, 2.0], max: [30.0, 6.0, 6.0] }];
    let e = Setup::levels(&duct_model(refined, 0.55), None, &[], &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("not supported yet") && e.contains("absorbing layers") && e.contains("refine"), "{e}");
    // The reference velocity is held to the lattice's Mach limit as an inlet's is.
    let fast = duct([64, 4, 4], inflow(0.05), PRESSURE, vec![layer(BoxFace::XMax, 8.0, 0.01, Some(10.0))]);
    let e = refused(fast);
    assert!(e.contains("Mach"), "{e}");
}
