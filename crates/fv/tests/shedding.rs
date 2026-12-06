//! The shedding estimate on two solved lift histories of the cylinder wake at Re 100 (tests/data/shedding/README.md).

use fieldcraft_fv::shedding::{NotShedding, Shedding, acoustic_limit, shedding};

const GPU: &str = include_str!("data/shedding/cylinder-wake-gpu.csv");
const CPU: &str = include_str!("data/shedding/cylinder-wake-cpu-dec3.csv");
/// Sample intervals (D/U); the GPU's first sample is at 0, the CPU's at CPU_DT.
const GPU_DT: f64 = 0.018227161784275872;
const CPU_DT: f64 = 0.019796069831105413;
/// The end of the start-up ramp (D/U): where `results.fluid.forces` starts by default.
const RAMP: f64 = 21.6;
/// Williamson's fit at Re 100 is 0.164335 and the acceptance of the nightly test is 2.28 % (Behr et al. 1995).
const WILLIAMSON_ST: f64 = 0.164335;

struct Series {
    times: Vec<f64>,
    lift: Vec<f64>,
}

fn values(text: &str) -> Vec<f64> {
    text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.trim().parse::<f64>().unwrap()).collect()
}

fn gpu() -> Series {
    let lift = values(GPU);
    assert_eq!(lift.len(), 8230);
    Series { times: (0..lift.len()).map(|i| i as f64 * GPU_DT).collect(), lift }
}

fn cpu() -> Series {
    let lift = values(CPU);
    assert_eq!(lift.len(), 7577);
    Series { times: (0..lift.len()).map(|i| (i + 1) as f64 * CPU_DT).collect(), lift }
}

/// The estimate of `s` with a mean drag `total` from `from`, over the sample's acoustic limit (or none).
fn estimate(s: &Series, total: f64, from: f64, limit: f64) -> Result<Shedding, NotShedding> {
    shedding(&s.times, &s.lift, &vec![total; s.times.len()], from, limit)
}

/// The acoustic limit of the sample's box: 60 × 40 × 0.1 D at c = U/Ma = 100.
fn limit() -> f64 {
    acoustic_limit(&[[0.0; 3], [60.0, 40.0, 0.1]], 100.0)
}

/// The reference is located to the search's own bound, and the code likewise: each within 2√ε of the maximum.
fn pinned() -> f64 {
    4.0 * f64::EPSILON.sqrt()
}

/// Near Williamson's Strouhal number, within the nightly test's acceptance.
fn near(st: f64) -> bool {
    (st / WILLIAMSON_ST - 1.0).abs() < 0.0228
}

/// The GPU lift from the ramp's end: the line at 0.16487 with 21 whole periods and 74 % of the variance.
#[test]
fn the_gpu_lift_from_the_ramp_sheds_at_its_line() {
    let s = estimate(&gpu(), 1.3, RAMP, limit()).unwrap();
    assert_eq!(s.periods, 21);
    assert!((s.frequency / 0.164873287072 - 1.0).abs() < pinned(), "{}", s.frequency);
    assert!(near(s.frequency));
    assert!((s.power - 0.7368).abs() < 1e-3, "{}", s.power);
}

/// The GPU lift from 75 D/U, once saturated: 12 periods at 0.16547 with 99.8 % of the variance.
#[test]
fn the_gpu_lift_saturated() {
    let s = estimate(&gpu(), 1.3, 75.0, limit()).unwrap();
    assert_eq!(s.periods, 12);
    assert!((s.frequency / 0.165468699099 - 1.0).abs() < pinned(), "{}", s.frequency);
    assert!(s.power > 0.99, "{}", s.power);
}

/// The GPU lift before the shedding grows (21.6 to 40 D/U) is not shedding under the limit; without it the acoustic line
/// at 1.315 U/D is the answer, which the limit keeps out.
#[test]
fn the_gpu_lift_before_the_shedding_grows_is_not_shedding() {
    let g = gpu();
    let n = g.times.iter().take_while(|&&t| t <= 40.0).count();
    let head = Series { times: g.times[..n].to_vec(), lift: g.lift[..n].to_vec() };
    assert_eq!(estimate(&head, 1.3, RAMP, limit()), Err(NotShedding::FewPeriods));
    let s = estimate(&head, 1.3, RAMP, f64::INFINITY).unwrap();
    assert!((s.frequency / 1.3176 - 1.0).abs() < 5e-3, "{}", s.frequency);
}

/// The CPU lift (3 December) from 75 D/U: 12 periods at 0.16506, its line beside a grid-scale one.
#[test]
fn the_cpu_lift_with_a_grid_scale_line_sheds_at_its_line() {
    let s = estimate(&cpu(), 1.35, 75.0, limit()).unwrap();
    assert_eq!(s.periods, 12);
    assert!((s.frequency / 0.165060816435 - 1.0).abs() < pinned(), "{}", s.frequency);
    assert!(near(s.frequency));
}

/// The CPU lift from the ramp's end: 21 periods at 0.16448.
#[test]
fn the_cpu_lift_from_the_ramp() {
    let s = estimate(&cpu(), 1.35, RAMP, limit()).unwrap();
    assert_eq!(s.periods, 21);
    assert!((s.frequency / 0.164482596611 - 1.0).abs() < pinned(), "{}", s.frequency);
}
