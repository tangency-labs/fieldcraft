//! The absorbing layers (`fieldcraft_fv::absorb`) against their design value: a layer built for the reflection R sends
//! back R of the amplitude of sound that meets it squarely, at any acoustic time step, and less than R at 30° when it is
//! two wavelengths wide. The pulse starts in the free part of a tube, crosses the layer in front of a pressure outflow
//! (which reflects all of it), crosses it again and is measured where it started.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::absorb::{Layer, Layers};
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::Solver;
use fieldcraft_model::ElementKind;
use libm::{cos, exp, sin};
use std::f64::consts::PI;

const TUBE: Wrap = Wrap { x: false, y: true, z: true };

/// The layer in front of x = `length` with the far field at rest.
fn at_rest(length: f64, width: f64, reflection: f64) -> Layer {
    Layer { point: [length, 0.0, 0.0], normal: [1.0, 0.0, 0.0], width, reflection, velocity: [0.0; 3], pressure: 0.0 }
}

/// A packet of sound in cells of size 1 at c_s = 1: the wave vector (kx, ky) under the envelope e^(−((x − free/2)/spread)²).
struct Packet {
    free: usize,
    layer: usize,
    /// Cells across the tube.
    across: usize,
    /// Cells sound crosses in a step.
    cells_per_step: f64,
    spread: f64,
    wave: [f64; 2],
}

impl Packet {
    /// The amplitude that comes back, over the one sent: the largest |ρ'| in the free part when the packet is back at its
    /// start. `reflection`: the layer's; None: no layer.
    fn returned(&self, reflection: Option<f64>) -> f64 {
        let n = self.free + self.layer;
        let mesh = box_mesh(ElementKind::Hex8, [n as f64, self.across as f64, 1.0], [n, self.across, 1], TUBE, 0.0);
        let layers = reflection.map(|r| at_rest(n as f64, self.layer as f64, r)).into_iter().collect();
        let boundaries = Boundaries::new(&mesh, vec![(X0, Condition::wall([0.0; 3])), (X1, Condition::Outflow { pressure: 0.0 })])
            .and_then(|b| b.with_layers(Layers { layers, ramp: 0.0 }))
            .expect("boundaries");
        let [kx, ky] = self.wave;
        let k = (kx * kx + ky * ky).sqrt();
        let direction = if k > 0.0 { [kx / k, ky / k] } else { [1.0, 0.0] };
        let (centre, amplitude) = (0.5 * self.free as f64, 1e-6);
        let init = |x: [f64; 3]| {
            let e = (x[0] - centre) / self.spread;
            let a = amplitude * exp(-e * e) * cos(kx * x[0] + ky * x[1]);
            (1.0 + a, [a * direction[0], a * direction[1], 0.0])
        };
        let mut s = Solver::new(&mesh, &boundaries, fluid(1.0, 0.0), self.cells_per_step, &init, &Limits::default()).expect("solver");
        let travel = 2.0 * (n as f64 - centre) / direction[0];
        for _ in 0..(travel / self.cells_per_step).round() as usize {
            s.step().expect("step");
        }
        let free = mesh.centres().iter().zip(&s.state().density).filter(|(x, _)| x[0] < self.free as f64);
        max_abs(free.map(|(_, r)| r - 1.0)) / amplitude
    }
}

/// Square on, the returned amplitude is R: at a step sound crosses 0.6 cells in and at one it crosses 8 in, most of the
/// layer's width. The bound is 15 % of R; without the layer the pulse comes back whole.
#[test]
fn a_layer_sends_back_its_reflection() {
    for (free, layer, cells_per_step, spread) in [(240, 20, 0.577, 20.0), (480, 10, 8.0, 80.0)] {
        let pulse = Packet { free, layer, across: 1, cells_per_step, spread, wave: [0.0; 2] };
        let whole = pulse.returned(None);
        assert!((whole - 1.0).abs() < 0.02, "no layer, {cells_per_step} cells a step: {whole}");
        for r in [0.1, 0.01] {
            let got = pulse.returned(Some(r));
            assert!((got / r - 1.0).abs() < 0.15, "{cells_per_step} cells a step: {got} for {r}");
        }
    }
}

/// At 30° a layer two wavelengths (24 cells) wide sends back less than R.
#[test]
fn an_oblique_wave_comes_back_below_the_reflection() {
    let (k, angle) = (2.0 * PI / 12.0, PI / 6.0);
    let wave = [k * cos(angle), k * sin(angle)];
    // Across the tube: one period of the wave, 12 / sin 30° cells.
    let packet = Packet { free: 84, layer: 24, across: 24, cells_per_step: 0.577, spread: 12.0, wave };
    for r in [0.1, 0.01] {
        let got = packet.returned(Some(r));
        assert!(got < r, "{got} for {r}");
    }
}

/// A uniform stream at the far field's velocity and pressure passes through the layers of its inflow and its outflow
/// unchanged.
#[test]
fn a_stream_at_the_far_field_stays_uniform() {
    let u = [0.1, 0.0, 0.0];
    let mesh: Mesh = box_mesh(ElementKind::Hex8, [2.0, 1.0, 1.0], [16, 4, 4], TUBE, 0.2);
    let layer = |x: f64, normal: f64| Layer { velocity: u, normal: [normal, 0.0, 0.0], ..at_rest(x, 0.5, 1e-3) };
    let b = Boundaries::new(
        &mesh,
        vec![(X0, Condition::Inflow { velocity: Box::new(move |_| u), start: None }), (X1, Condition::Outflow { pressure: 0.0 })],
    )
    .and_then(|b| b.with_layers(Layers { layers: vec![layer(0.0, -1.0), layer(2.0, 1.0)], ramp: 0.0 }))
    .expect("boundaries");
    let mut s = Solver::new(&mesh, &b, fluid(1.0, 1e-3), 0.05, &|_| (1.0, u), &Limits::default()).expect("solver");
    for _ in 0..40 {
        s.step().expect("step");
    }
    let off = s.state().density.iter().zip(&s.state().momentum).flat_map(|(r, m)| [r - 1.0, m[0] - 0.1, m[1], m[2]]);
    let worst = max_abs(off);
    assert!(worst < 1e-12, "{worst}");
}
