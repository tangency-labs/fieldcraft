//! The acoustic checks: a plane sound wave and a Gaussian pulse at
//! c_s. The reference for the plane wave is the scheme's own von Neumann symbol, derived below; the
//! pulse's is the closed-form solution of the linear wave equation.
//!
//! **The symbol.** A plane wave e^{ikx} of small amplitude on a uniform periodic row of cells of size
//! h, φ = kh/2, s = sin²φ, no mean flow, no viscosity. The step's state is the cell density ρ, the cell momentum m
//! and the face flux F (faces half a cell on). The face flux interpolates m with cos φ (1 + s/2) (the transpose of the
//! Green–Gauss pressure integral with θ = ½, `flux::transposed_mass_flux_into`), its two-point pressure difference has
//! the symbol C = 2 sin φ/h with the filter's C s², and the Green–Gauss gradient averages the two extrapolations with
//! G = (sin 2φ/h)(1 + s/2). With p̂ = c_s²(ρ + δ̃/2) and the pressure increment ε solved per pass (Crank–Nicolson,
//! the Helmholtz matrix of the step), two passes give
//! - F* = cos φ (1 + s/2)(m − iΔt G p̂) − iΔt C s² p̂,
//! - ε = (−(Δt/2) i C (F* + F) − δ̃)/(1 + (Δt C c_s/2)²), δ = δ̃ + ε, F¹ = F* − (Δt/2) i C c_s² ε,
//! - δ₁ from δ̃ = 0; (δ₂, F¹) from δ̃ = δ₁; ρ¹ = ρ + δ₂, m¹ = m − iΔt G c_s² (ρ + δ₂/2).
//!
//! The right-moving eigenvalue λ of that 3 × 3 step gives the discrete speed −arg λ/(kΔt) and the loss 1 − |λ| per step.
//! With viscosity ν and the lattice's bulk viscosity ν_b = 2ν/3, the wave decays as e^(−νk²t)
//! ((4ν/3 + ν_b)k²/2 = νk²).

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::Solver;
use fieldcraft_model::ElementKind;
use libm::{atan2, cos, exp, j0, log, sin, sqrt};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
struct Cx(f64, f64);

impl Cx {
    fn add(self, o: Cx) -> Cx {
        Cx(self.0 + o.0, self.1 + o.1)
    }
    fn sub(self, o: Cx) -> Cx {
        Cx(self.0 - o.0, self.1 - o.1)
    }
    fn mul(self, o: Cx) -> Cx {
        Cx(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: Cx) -> Cx {
        let d = o.0 * o.0 + o.1 * o.1;
        Cx((self.0 * o.0 + self.1 * o.1) / d, (self.1 * o.0 - self.0 * o.1) / d)
    }
    fn abs(self) -> f64 {
        sqrt(self.0 * self.0 + self.1 * self.1)
    }
    fn arg(self) -> f64 {
        atan2(self.1, self.0)
    }
}

/// One step of the symbol applied to (ρ, m, F): two projection passes as the scheme runs them.
fn symbol_step(v: [Cx; 3], k: f64, h: f64, dt: f64, c: f64) -> [Cx; 3] {
    let phi = 0.5 * k * h;
    let sn = sin(phi) * sin(phi);
    let cc = 2.0 * sin(phi) / h;
    let g = sin(2.0 * phi) * (1.0 + 0.5 * sn) / h;
    let ib = Cx(cos(phi) * (1.0 + 0.5 * sn), 0.0);
    let fil = Cx(cc * sn * sn, 0.0);
    let (c2, i) = (c * c, Cx(0.0, 1.0));
    let [rho, m, f] = v;
    let half = Cx(0.5, 0.0);
    // One projection of the increment guess dg: the face flux F*, the new increment and the corrected flux.
    let project = |dg: Cx| -> (Cx, Cx) {
        let ph = rho.add(dg.mul(half)).mul(Cx(c2, 0.0));
        let fs = ib.mul(m.sub(i.mul(Cx(dt * g, 0.0)).mul(ph))).sub(i.mul(Cx(dt, 0.0)).mul(fil).mul(ph));
        let den = 1.0 + (dt * cc * c / 2.0) * (dt * cc * c / 2.0);
        let eps = i.mul(Cx(-dt / 2.0 * cc, 0.0)).mul(fs.add(f)).sub(dg).mul(Cx(1.0 / den, 0.0));
        (dg.add(eps), fs.sub(i.mul(Cx(dt / 2.0 * cc * c2, 0.0)).mul(eps)))
    };
    let d1 = project(Cx(0.0, 0.0)).0;
    let (d2, f1) = project(d1);
    let rho1 = rho.add(d2);
    let m1 = m.sub(i.mul(Cx(dt * g * c2, 0.0)).mul(rho.add(d2.mul(half))));
    [rho1, m1, f1]
}

/// The eigenvalue of the symbol nearest e^(−i c k Δt): the right-moving sound wave.
fn sound_eigenvalue(k: f64, h: f64, dt: f64, c: f64) -> Cx {
    let unit = |i: usize| -> [Cx; 3] { [0, 1, 2].map(|j| if i == j { Cx(1.0, 0.0) } else { Cx(0.0, 0.0) }) };
    let cols: Vec<[Cx; 3]> = (0..3).map(|i| symbol_step(unit(i), k, h, dt, c)).collect();
    let a = |r: usize, col: usize| cols[col][r];
    // Characteristic polynomial λ³ + p2 λ² + p1 λ + p0.
    let tr = a(0, 0).add(a(1, 1)).add(a(2, 2));
    let minor = |i: usize, j: usize| a(i, i).mul(a(j, j)).sub(a(i, j).mul(a(j, i)));
    let m2 = minor(0, 1).add(minor(0, 2)).add(minor(1, 2));
    let det = a(0, 0)
        .mul(a(1, 1).mul(a(2, 2)).sub(a(1, 2).mul(a(2, 1))))
        .sub(a(0, 1).mul(a(1, 0).mul(a(2, 2)).sub(a(1, 2).mul(a(2, 0)))))
        .add(a(0, 2).mul(a(1, 0).mul(a(2, 1)).sub(a(1, 1).mul(a(2, 0)))));
    let poly = |z: Cx| z.mul(z).mul(z).sub(tr.mul(z).mul(z)).add(m2.mul(z)).sub(det);
    // Durand–Kerner from the usual distinct starting points; converges in tens of sweeps here.
    let mut r = [Cx(0.4, 0.9), Cx(0.4, 0.9).mul(Cx(0.4, 0.9)), Cx(0.4, 0.9).mul(Cx(0.4, 0.9)).mul(Cx(0.4, 0.9))];
    for _ in 0..500 {
        for i in 0..3 {
            let mut den = Cx(1.0, 0.0);
            for j in 0..3 {
                if i != j {
                    den = den.mul(r[i].sub(r[j]));
                }
            }
            r[i] = r[i].sub(poly(r[i]).div(den));
        }
    }
    let target = -c * k * dt;
    *r.iter().min_by(|x, y| (x.arg() - target).abs().total_cmp(&(y.arg() - target).abs())).expect("three roots")
}

/// A row of `n` cells over one wavelength, one cell thick in y and z, periodic on every axis.
fn row(n: usize) -> Mesh {
    let h = 1.0 / n as f64;
    box_mesh(ElementKind::Hex8, [1.0, h, h], [n, 1, 1], ALL, 0.0)
}

/// Runs a right-moving plane wave of one wavelength in a unit box for `periods` periods at the
/// lattice's acoustic CFL 1/√3; returns the complex amplitude of the density's e^{ikx} part after
/// every step (index 0: the start) and Δt.
fn plane_wave(n: usize, nu: f64, periods: f64) -> (Vec<Cx>, f64) {
    let (c, amp) = (1.0, 1e-6);
    let k = 2.0 * PI;
    let mesh = row(n);
    let bounds = Boundaries::new(&mesh, vec![]).expect("boundaries");
    let h = 1.0 / n as f64;
    let dt = h / (sqrt(3.0) * c);
    let fluid = fluid(c, nu);
    let init = |x: [f64; 3]| (1.0 + amp * cos(k * x[0]), [c * amp * cos(k * x[0]), 0.0, 0.0]);
    let mut s = Solver::new(&mesh, &bounds, fluid, dt, &init, &Limits::default()).expect("solver");
    let project = |s: &Solver| {
        let mut z = Cx(0.0, 0.0);
        for (cell, x) in mesh.centres().iter().enumerate() {
            let d = s.state().density[cell] - 1.0;
            z = z.add(Cx(d * cos(k * x[0]), -d * sin(k * x[0])));
        }
        Cx(2.0 * z.0 / (n as f64 * amp), 2.0 * z.1 / (n as f64 * amp))
    };
    let steps = (periods / (c * dt)).round() as usize;
    let mut out = vec![project(&s)];
    for _ in 0..steps {
        s.step().expect("step");
        out.push(project(&s));
    }
    (out, dt)
}

/// Phase advanced per step, unwrapped, from a series of complex amplitudes (least squares through 0).
fn phase_per_step(z: &[Cx]) -> f64 {
    let mut total = 0.0;
    let mut phases = vec![0.0];
    for w in z.windows(2) {
        total += w[1].div(w[0]).arg();
        phases.push(total);
    }
    let (num, den) = phases.iter().enumerate().fold((0.0, 0.0), |(a, b), (i, p)| (a + i as f64 * p, b + (i * i) as f64));
    num / den
}

/// Least-squares slope of ln|z| per step: the amplitude's rate, which averages out the beating of the
/// right-moving wave with the left-moving and flux modes the initial state also excites.
fn log_rate_per_step(z: &[Cx]) -> f64 {
    let m = z.len() as f64;
    let (mut st, mut sl, mut stt, mut stl) = (0.0, 0.0, 0.0, 0.0);
    for (i, w) in z.iter().enumerate() {
        let (t, l) = (i as f64, log(w.abs()));
        st += t;
        sl += l;
        stt += t * t;
        stl += t * l;
    }
    (m * stl - st * sl) / (m * stt - st * st)
}

/// Inviscid plane wave at `n` points per wavelength, CFL 1/√3, over 40 periods: (measured speed, the symbol's
/// speed, measured loss per wavelength from the fitted rate, the symbol's loss per wavelength).
fn speed_and_loss(n: usize) -> (f64, f64, f64, f64) {
    let (c, k) = (1.0, 2.0 * PI);
    let (z, dt) = plane_wave(n, 0.0, 40.0);
    let h = 1.0 / n as f64;
    let lambda = sound_eigenvalue(k, h, dt, c);
    let steps_per_period = 1.0 / (c * dt);
    let loss = 1.0 - exp(log_rate_per_step(&z) * steps_per_period);
    let symbol_loss = 1.0 - lambda.abs().powf(steps_per_period);
    let (speed, predicted) = (-phase_per_step(&z) / (k * dt), -lambda.arg() / (k * dt));
    eprintln!(
        "plane wave, {n} points per wavelength, CFL 1/√3: speed {speed:.6} c_s, symbol {predicted:.6} ({:+.4} %), loss per wavelength {:.4} % (symbol {:.4} %)",
        100.0 * (speed / predicted - 1.0),
        100.0 * loss,
        100.0 * symbol_loss
    );
    (speed, predicted, loss, symbol_loss)
}

/// The sound speed of a plane wave at 25, 50 and 100 points per wavelength is the symbol's within 0.2 % and tends
/// to c_s at order 2, the error keeping its sign.
#[test]
fn plane_wave_speed_matches_the_symbol() {
    let mut errors = Vec::new();
    for n in [25, 50, 100] {
        let (speed, predicted, _, _) = speed_and_loss(n);
        assert!((speed / predicted - 1.0).abs() < 2e-3, "{n} PPW: speed {speed}, symbol {predicted}");
        errors.push(speed - 1.0);
    }
    assert!(errors.iter().all(|e| e.signum() == errors[0].signum()), "speed errors change sign: {errors:?}");
    let (p1, p2) = (order(errors[0].abs(), errors[1].abs()), order(errors[1].abs(), errors[2].abs()));
    eprintln!("speed error {errors:?}: order {p1:.3}, {p2:.3}");
    assert!(p1 >= 1.8 && p2 >= 1.8, "speed error {errors:?}: order {p1:.2}, {p2:.2}");
}

/// The inviscid loss per wavelength at 10 and 20 points per wavelength, from the amplitude rate fitted over 40
/// periods, is the symbol's within 1 % of it (the beat with the left-moving and flux modes biases the fit by about
/// 1/periods: 10 % over 4 periods, under 0.1 % over 40). At 10 points per wavelength it misses the 0.1 % bar: the
/// symbol's 0.94 % is the recorded miss, so a loss above it fails.
#[test]
fn plane_wave_loss_matches_the_symbol() {
    for n in [10, 20] {
        let (_, _, loss, symbol) = speed_and_loss(n);
        assert!((loss / symbol - 1.0).abs() < 0.01, "{n} PPW: loss {loss}, symbol {symbol}");
        if n == 10 {
            eprintln!("acoustic bar item 3 (loss < 0.1 % per wavelength at 10 PPW): missed, {:.3} %", 100.0 * loss);
            assert!(loss <= symbol * 1.01, "10 PPW: loss {loss} above the recorded miss {symbol}");
        }
    }
}

/// A viscous plane wave at 20 and 40 points per wavelength decays at νk² within 2 %.
#[test]
fn plane_wave_decays_at_nu_k_squared() {
    let k = 2.0 * PI;
    let periods = 5.0;
    // The amplitude halves over the run: e^(−νk²T) = ½ with T = 5 periods of c_s = 1.
    let nu = log(2.0) / (k * k * periods);
    for n in [20, 40] {
        let (z, dt) = plane_wave(n, nu, periods);
        // Least-squares slope of ln|amplitude| against time.
        let (mut st, mut sl, mut stt, mut stl) = (0.0, 0.0, 0.0, 0.0);
        for (i, w) in z.iter().enumerate() {
            let (t, l) = (i as f64 * dt, log(w.abs()));
            st += t;
            sl += l;
            stt += t * t;
            stl += t * l;
        }
        let m = z.len() as f64;
        let rate = -(m * stl - st * sl) / (m * stt - st * st);
        let exact = nu * k * k;
        eprintln!(
            "plane wave, {n} points per wavelength, ν = {nu:.5}: decay rate {rate:.6}, νk² {exact:.6} ({:+.3} %)",
            100.0 * (rate / exact - 1.0)
        );
        assert!((rate / exact - 1.0).abs() < 0.02, "{n} PPW: decay {rate}, νk² {exact}");
    }
}

/// The density of the linear wave equation's solution from ρ' = A e^(−r²/R²) at rest:
/// A ∫₀^∞ (R²/2) e^(−k²R²/4) cos(c k t) J₀(k r) k dk (the Hankel transform of the Gaussian), by
/// Simpson's rule to k = 12/R, where the integrand is below e^(−36).
fn pulse_exact(r: f64, t: f64, amp: f64, radius: f64, c: f64) -> f64 {
    let n = 2000;
    let top = 12.0 / radius;
    let dk = top / n as f64;
    let f = |k: f64| 0.5 * radius * radius * exp(-0.25 * k * k * radius * radius) * cos(c * k * t) * j0(k * r) * k;
    let mut sum = f(0.0) + f(top);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(i as f64 * dk);
    }
    amp * sum * dk / 3.0
}

/// Relative L² error of the density of Suss et al.'s Gaussian pulse (R = 0.1 L) after it has run
/// 0.5 L, on a periodic box 2L wide with `n` cells per L (the images' fronts are still outside it).
fn pulse_error(n: usize) -> f64 {
    let (c, amp, radius, end) = (1.0, 1e-5, 0.1, 0.5);
    let cells = 2 * n;
    let h = 1.0 / n as f64;
    let mesh = box_mesh(ElementKind::Hex8, [2.0, 2.0, h], [cells, cells, 1], ALL, 0.0);
    let bounds = Boundaries::new(&mesh, vec![]).expect("boundaries");
    let dt = h / (sqrt(3.0) * c);
    let fluid = fluid(c, 0.0);
    let r_of = |x: [f64; 3]| sqrt((x[0] - 1.0) * (x[0] - 1.0) + (x[1] - 1.0) * (x[1] - 1.0));
    let init = |x: [f64; 3]| (1.0 + amp * exp(-r_of(x) * r_of(x) / (radius * radius)), [0.0; 3]);
    let mut s = Solver::new(&mesh, &bounds, fluid, dt, &init, &Limits::default()).expect("solver");
    let steps = (end / dt).round() as usize;
    for _ in 0..steps {
        s.step().expect("step");
    }
    let t = s.state().time;
    let (mut err, mut norm) = (0.0, 0.0);
    for (cell, x) in mesh.centres().iter().enumerate() {
        let exact = pulse_exact(r_of(*x), t, amp, radius, c);
        let got = s.state().density[cell] - 1.0;
        err += (got - exact) * (got - exact);
        norm += exact * exact;
    }
    sqrt(err / norm)
}

/// Suss et al.'s Gaussian pulse at 25 and 50 cells per L: the L² density error falls at order 2.
#[test]
fn gaussian_pulse_is_second_order() {
    let (e25, e50) = (pulse_error(25), pulse_error(50));
    let p = order(e25, e50);
    eprintln!("Gaussian pulse: relative L² error {e25:.4e} (25 cells per L), {e50:.4e} (50): order {p:.3}");
    assert!(p >= 1.8, "Gaussian pulse: errors {e25}, {e50}, order {p}");
}

/// The same at 50 and 100 cells per L.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn gaussian_pulse_is_second_order_finer() {
    let (e50, e100) = (pulse_error(50), pulse_error(100));
    let p = order(e50, e100);
    eprintln!("Gaussian pulse: relative L² error {e50:.4e} (50 cells per L), {e100:.4e} (100): order {p:.3}");
    assert!(p >= 1.8, "Gaussian pulse: errors {e50}, {e100}, order {p}");
}
