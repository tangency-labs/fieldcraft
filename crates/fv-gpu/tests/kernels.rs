//! Each stencil kernel of the step against its Rust twin on every case, to the twin's tracked rounding bound.
mod common;
#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use common::cases;
use common::num::{Num, Tracked};
use common::open;
use common::twin::{self, Fields, View};
use fieldcraft_fv::Limits;
use fieldcraft_fv_gpu::native::{Device, Dispatch, Field, Options, Over};
use fieldcraft_fv_gpu::tables::{TAU, Tables};

/// The f32 unit round-off.
type TwinKernel = dyn Fn(&View, usize, &mut Fields<Tracked>);

/// Every field of the device, flat, by `Field`.
struct Inputs(Vec<(Field, Vec<f32>)>);

fn inputs(t: &Tables, seed: u64) -> Inputs {
    let mut r = common::Lcg(seed);
    let n = t.slots;
    let mut vec_of = |count: usize, scale: f32| (0..count).map(|_| scale * r.next_unit()).collect::<Vec<f32>>();
    let state = |v: &mut dyn FnMut(usize, f32) -> Vec<f32>| {
        let mut s = v(4 * n, 1.0);
        let rho = v(n, 0.05);
        for c in 0..n {
            s[4 * c + 3] = rho[c];
        }
        s
    };
    let mut f = |count: usize, scale: f32| vec_of(count, scale);
    let mut pred = f(16 * n, 1.0);
    let dp = f(n, 0.05);
    for c in 0..n {
        pred[16 * c + 7] = dp[c];
    }
    Inputs(vec![
        (Field::State(0), state(&mut |c, s| f(c, s))),
        (Field::State(1), state(&mut |c, s| f(c, s))),
        (Field::Flux(0), f(t.faces, 0.1)),
        (Field::Flux(1), f(t.faces, 0.1)),
        (Field::Grad, f(16 * n, 1.0)),
        (Field::Pred, pred),
        (Field::Own, f(16 * n, 1.0)),
        (Field::Rhs, f(n, 1.0)),
        (Field::Xa, f(n, 1.0)),
        (Field::Xb, f(n, 1.0)),
        (Field::Yy, f(n, 1.0)),
    ])
}

fn leaf4(v: &[f32]) -> Vec<[Tracked; 4]> {
    v.chunks(4).map(|q| [0, 1, 2, 3].map(|i| Tracked::leaf(f64::from(q[i])))).collect()
}

fn leaf1(v: &[f32]) -> Vec<Tracked> {
    v.iter().map(|&x| Tracked::leaf(f64::from(x))).collect()
}

fn twin_fields(inp: &Inputs, t: &Tables) -> Fields<Tracked> {
    let mut f = Fields::<Tracked>::zeros(t);
    for (field, v) in &inp.0 {
        match field {
            Field::State(i) => f.st[*i] = leaf4(v),
            Field::Flux(i) => f.fl[*i] = leaf1(v),
            Field::Grad => f.grad = leaf4(v),
            Field::Pred => f.pred = leaf4(v),
            Field::Own => f.own = leaf4(v),
            Field::Rhs => f.rhs = leaf1(v),
            Field::Xa => f.xa = leaf1(v),
            Field::Xb => f.xb = leaf1(v),
            Field::Yy => f.yy = leaf1(v),
            _ => {}
        }
    }
    f
}

/// The twin's field as the flat (value, error) pairs the device's field compares against.
fn flat(f: &Fields<Tracked>, field: Field) -> Vec<Tracked> {
    let v4 = |a: &Vec<[Tracked; 4]>| a.iter().flatten().copied().collect();
    match field {
        Field::State(i) => v4(&f.st[i]),
        Field::Flux(i) => f.fl[i].clone(),
        Field::Grad => v4(&f.grad),
        Field::Pred => v4(&f.pred),
        Field::Own => v4(&f.own),
        Field::Rhs => f.rhs.clone(),
        Field::Xa => f.xa.clone(),
        Field::Xb => f.xb.clone(),
        _ => f.yy.clone(),
    }
}

fn load(device: &Device, inp: &Inputs) {
    for (field, v) in &inp.0 {
        device.write(*field, v).expect("write");
    }
}

/// Runs `dispatch` on the device and `twin` on the tracked fields; every entry of every field must be within
/// u·e of the twin. Returns the largest |device − v| / (u e) over entries with e > 0 and the number of entries written.
fn compare(device: &Device, t: &Tables, inp: &Inputs, dispatch: Dispatch, twin: &dyn Fn(&mut Fields<Tracked>)) -> (f64, usize) {
    load(device, inp);
    device.run(&[dispatch]).expect("run");
    let mut f = twin_fields(inp, t);
    twin(&mut f);
    let (mut worst, mut written) = (0.0f64, 0usize);
    for (field, before) in &inp.0 {
        let got = device.read(*field).expect("read");
        let want = flat(&f, *field);
        assert_eq!(got.len(), want.len());
        for (i, (&g, w)) in got.iter().zip(&want).enumerate() {
            let diff = (f64::from(g) - w.v).abs();
            let bound = TAU * w.e;
            assert!(diff <= bound, "{} {field:?}[{i}]: device {g}, twin {}, e {} (input {})", dispatch.kernel, w.v, w.e, before[i]);
            if w.e > 0.0 {
                worst = worst.max(diff / bound);
                written += 1;
            }
        }
    }
    (worst, written)
}

/// Runs `body` on every case's device, with the clock of mid-ramp (rise ½, gust 1 of a started inflow).
fn each_case(mut body: impl FnMut(&str, &Tables, &Device, [f64; 4])) {
    for case in cases::all() {
        let boundaries = case.boundaries();
        let t = Tables::new(&case.mesh, &boundaries, case.fluid, case.dt, &Limits::default()).expect("tables");
        let Some(device) = open(&t, Options::default()) else { return };
        if case.name == "walls and outflow, Wedge6" {
            assert!(!t.paths.is_empty(), "the walled wedge case has no vertex paths for the kernel test to exercise");
        }
        let clock = t.clock(0.5 * t.ramp.unwrap_or(0.0));
        device.set_clock(&[clock.map(|x| x as f32)]).expect("clock");
        body(case.name, &t, &device, clock);
    }
}

/// One kernel on both parities (and both Adams–Bashforth weights where `ab`: the twin then gets the weights).
fn kernel_matches(kernel: &'static str, ab: bool, twin_kernel: &TwinKernel) {
    each_case(|name, t, device, clock| {
        let view = View { tables: t, rounded: true, clock };
        for s in 0..2 {
            for first in if ab { vec![true, false] } else { vec![false] } {
                device.set_first_step(first);
                let inp = inputs(t, 7 + s as u64);
                let d = Dispatch { kernel, bind: s, over: Over::Slots };
                let first_step = first;
                let (worst, written) = compare(device, t, &inp, d, &|f| {
                    if ab {
                        // The weights come from the device's parameters, the twin's from `weights`.
                        twin_with_weights(kernel, &view, s, first_step, f);
                    } else {
                        twin_kernel(&view, s, f);
                    }
                });
                println!("{kernel} {name} parity {s} first {first}: worst {worst:.3} of the bound, {written} entries");
            }
        }
    });
}

fn twin_with_weights(kernel: &str, v: &View, s: usize, first: bool, f: &mut Fields<Tracked>) {
    let ab = twin::weights(first);
    match kernel {
        "gradients" => twin::gradients(v, s, ab, f),
        _ => twin::forces(v, s, ab, f),
    }
}

#[test]
fn gradients_match_the_twin() {
    kernel_matches("gradients", true, &|v, s, f| twin::gradients(v, s, twin::weights(false), f));
}

#[test]
fn forces_match_the_twin() {
    kernel_matches("forces", true, &|v, s, f| twin::forces(v, s, twin::weights(false), f));
}

#[test]
fn flux_rhs_matches_the_twin() {
    kernel_matches("flux_rhs", false, &twin::flux_rhs);
}

#[test]
fn flux_moments_matches_the_twin() {
    kernel_matches("flux_moments", false, &|v, _, f| twin::flux_moments(v, f));
}

#[test]
fn pass_gradients_match_the_twin() {
    kernel_matches("pass_gradients", false, &twin::pass_gradients);
}

#[test]
fn pass_predict_matches_the_twin() {
    kernel_matches("pass_predict", false, &twin::pass_predict);
}

#[test]
fn pass_convect_matches_the_twin() {
    kernel_matches("pass_convect", false, &twin::pass_convect);
}

#[test]
fn final_flux_matches_the_twin() {
    kernel_matches("final_flux", false, &twin::final_flux);
}

#[test]
fn final_state_matches_the_twin() {
    kernel_matches("final_state", false, &twin::final_state);
}

/// Sweeps 0, 1 and the last, singly.
#[test]
fn a_sweep_matches_the_twin() {
    each_case(|name, t, device, clock| {
        let view = View { tables: t, rounded: true, clock };
        for i in [0, 1, t.iterations() - 1] {
            let inp = inputs(t, 31);
            let d = Dispatch { kernel: "sweep", bind: i, over: Over::Chunks };
            let (worst, written) = compare(device, t, &inp, d, &|f| twin::sweep(&view, i, f));
            println!("sweep {i} {name}: worst {worst:.3} of the bound, {written} entries");
        }
    });
}

const KERNELS: [&str; 9] =
    ["gradients", "forces", "flux_moments", "flux_rhs", "pass_gradients", "pass_predict", "pass_convect", "final_flux", "final_state"];

/// Two runs of a kernel on the same inputs leave every field bit-identical.
#[test]
fn each_kernel_twice_is_bit_identical() {
    each_case(|name, t, device, _clock| {
        let inp = inputs(t, 53);
        let fields: Vec<Field> = inp.0.iter().map(|(f, _)| *f).collect();
        for kernel in KERNELS {
            let mut runs = Vec::new();
            for _ in 0..2 {
                load(device, &inp);
                device.run(&[Dispatch { kernel, bind: 0, over: Over::Slots }]).expect("run");
                runs.push(fields.iter().map(|f| device.read(*f).expect("read")).collect::<Vec<_>>());
            }
            for (k, (a, b)) in runs[0].iter().zip(&runs[1]).enumerate() {
                assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()), "{kernel} {name} {:?} differs", fields[k]);
            }
        }
    });
}
