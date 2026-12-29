//! Guided waves of plates against closed forms: the Rayleigh–Lamb and shear-horizontal frequency
//! equations, the bending wave of a thin plate, the shear waves of two bonded layers, and the slow
//! in-plane waves of a laminate.
//!
//! K. F. Graff, *Wave Motion in Elastic Solids*, Dover 1991, ch. 8; J. D. Achenbach, *Wave
//! Propagation in Elastic Solids*, North-Holland 1973, ch. 6; R. M. Jones, *Mechanics of Composite
//! Materials*, 2nd ed., Taylor & Francis 1999, ch. 4.

use std::f64::consts::PI;

use fieldcraft_fem::material::{Elasticity, isotropic, orthotropic};
use fieldcraft_solver::guided::rotated;
use fieldcraft_solver::{Error, GuidedInput, GuidedLayer, GuidedPoint, GuidedResult, solve_guided_waves};

const YOUNG: f64 = 70e9;
const POISSON: f64 = 0.33;
const DENSITY: f64 = 2700.0;
const THICKNESS: f64 = 1e-3;

fn layer(elasticity: Elasticity, density: f64, thickness: f64) -> GuidedLayer {
    GuidedLayer { elasticity, density, thickness }
}

fn plate() -> GuidedLayer {
    layer(isotropic(YOUNG, POISSON).unwrap(), DENSITY, THICKNESS)
}

/// The speeds of the longitudinal and the shear waves of [`plate`].
fn speeds() -> (f64, f64) {
    let d = plate().elasticity;
    ((d[0][0] / DENSITY).sqrt(), (d[3][3] / DENSITY).sqrt())
}

fn input(layers: &[GuidedLayer], max_frequency: f64) -> GuidedInput {
    GuidedInput { layers: layers.to_vec(), max_frequency, points: 24, max_branches: 200, frequency: None }
}

fn branch<'a>(r: &'a GuidedResult, name: &str) -> &'a [GuidedPoint] {
    &r.branches.iter().find(|b| b.name == name).unwrap_or_else(|| panic!("no branch {name}")).points
}

fn close(got: f64, want: f64, tolerance: f64, what: &str) {
    assert!((got - want).abs() <= tolerance * want.abs(), "{what}: {got}, not {want}");
}

/// cos √x and sin √x / √x, real for either sign of x.
fn trig(x: f64) -> (f64, f64) {
    let r = x.abs().sqrt();
    if r < 1e-8 {
        (1.0, 1.0)
    } else if x > 0.0 {
        (r.cos(), r.sin() / r)
    } else {
        (r.cosh(), r.sinh() / r)
    }
}

/// The Rayleigh–Lamb frequency equation, free of poles: zero on a branch.
fn rayleigh_lamb(frequency: f64, k: f64, symmetric: bool) -> f64 {
    let (cl, ct) = speeds();
    let (omega, half) = (2.0 * PI * frequency, 0.5 * THICKNESS);
    let kk = (k * half).powi(2);
    let pp = (omega * half / cl).powi(2) - kk;
    let qq = (omega * half / ct).powi(2) - kk;
    let ((cp, sp), (cq, sq)) = (trig(pp), trig(qq));
    let d = (qq - kk).powi(2);
    if symmetric { d * cp * sq + 4.0 * kk * pp * sp * cq } else { d * sp * cq + 4.0 * kk * qq * cp * sq }
}

/// Every Lamb wave up to 8 MHz·mm has a root of the Rayleigh–Lamb equation within 1e-5 of its
/// frequency, and every shear-horizontal one is ω² = c_T² (k² + (nπ/h)²).
#[test]
fn an_aluminium_plate_follows_rayleigh_and_lamb() {
    let (_, ct) = speeds();
    let r = solve_guided_waves(&input(&[plate()], 8e6)).unwrap();
    assert!(r.symmetric && !r.coupled);
    assert!(r.mesh_change <= 1e-6, "{}", r.mesh_change);
    let mut checked = 0;
    for b in &r.branches {
        for p in b.points.iter().filter(|p| p.wavenumber > 0.0) {
            if let Some(n) = b.name.strip_prefix("SH") {
                let n: f64 = n.parse().unwrap();
                let exact = ct * p.wavenumber.hypot(n * PI / THICKNESS) / (2.0 * PI);
                close(p.frequency, exact, 1e-5, &b.name);
                close(p.group_velocity.unwrap(), ct * ct * p.wavenumber / (2.0 * PI * exact), 1e-4, &b.name);
            } else {
                let symmetric = b.name.starts_with('S');
                let (low, high) = (p.frequency * (1.0 - 1e-5), p.frequency * (1.0 + 1e-5));
                let (a, c) = (rayleigh_lamb(low, p.wavenumber, symmetric), rayleigh_lamb(high, p.wavenumber, symmetric));
                assert!(a * c <= 0.0, "{} at k = {}: {} Hz is no root ({a:e}, {c:e})", b.name, p.wavenumber, p.frequency);
            }
            checked += 1;
        }
    }
    assert!(checked > 60, "{checked}");
}

/// The cut-off frequencies are the thickness resonances: n c_T / 2h and n c_L / 2h.
#[test]
fn the_cutoffs_are_thickness_resonances() {
    let (cl, ct) = speeds();
    let r = solve_guided_waves(&input(&[plate()], 8e6)).unwrap();
    let cutoffs = |sh: bool| -> Vec<f64> {
        r.branches.iter().filter(|b| b.name.starts_with("SH") == sh && b.cutoff > 0.0 && b.cutoff <= 8e6).map(|b| b.cutoff).collect()
    };
    let resonances = |c: f64| (1..100).map(move |n| f64::from(n) * c / (2.0 * THICKNESS)).take_while(|f| *f <= 8e6);
    let mut lamb: Vec<f64> = resonances(cl).chain(resonances(ct)).collect();
    lamb.sort_by(f64::total_cmp);
    let shear: Vec<f64> = resonances(ct).collect();
    for (got, want) in [(cutoffs(false), lamb), (cutoffs(true), shear)] {
        assert_eq!(got.len(), want.len(), "{got:?} {want:?}");
        for (g, w) in got.iter().zip(&want) {
            close(*g, *w, 1e-5, "cut-off");
        }
    }
}

/// Long waves: A0 is the bending wave ω = k² √(D/ρh), twice as fast in energy as in phase, and
/// S0 the plate wave √(E / ρ(1 − ν²)).
#[test]
fn long_waves_are_those_of_plate_theory() {
    let r = solve_guided_waves(&input(&[plate()], 2e3)).unwrap();
    let bending = (YOUNG * THICKNESS.powi(2) / (12.0 * (1.0 - POISSON * POISSON) * DENSITY)).sqrt();
    let p = branch(&r, "A0").last().unwrap();
    close(2.0 * PI * p.frequency, bending * p.wavenumber.powi(2), 2e-3, "A0");
    close(p.group_velocity.unwrap(), 2.0 * p.phase_velocity.unwrap(), 4e-3, "A0's group velocity");
    let p = *branch(&r, "S0").iter().rfind(|p| p.wavenumber > 0.0).unwrap();
    close(p.phase_velocity.unwrap(), (YOUNG / (DENSITY * (1.0 - POISSON * POISSON))).sqrt(), 1e-4, "S0");
}

/// The group velocity is the slope of the curve.
#[test]
fn the_group_velocity_is_the_slope() {
    let mut i = input(&[plate()], 5e6);
    i.points = 200;
    let r = solve_guided_waves(&i).unwrap();
    for name in ["A0", "S0", "A1", "S1"] {
        let curve = branch(&r, name);
        // The last wave is at the highest frequency, off the even steps.
        for w in curve[..curve.len() - 1].windows(3).skip(2) {
            let slope = 2.0 * PI * (w[2].frequency - w[0].frequency) / (w[2].wavenumber - w[0].wavenumber);
            let (_, ct) = speeds();
            assert!((slope - w[1].group_velocity.unwrap()).abs() < 5e-3 * ct, "{name}: {slope}, {:?}", w[1]);
        }
    }
}

/// The waves listed at one frequency lie on the same equations.
#[test]
fn the_waves_at_a_frequency_are_listed() {
    let (_, ct) = speeds();
    let mut i = input(&[plate()], 4e6);
    i.frequency = Some(2.5e6);
    let r = solve_guided_waves(&i).unwrap();
    let mut names: Vec<&str> = r.at_frequency.iter().map(|(n, _)| n.as_str()).collect();
    names.sort_unstable();
    // S1 starts at c_L or c_T over the thickness, above 2.5 MHz; A1 and SH1 at c_T / 2h = 1.56 MHz.
    assert_eq!(names, ["A0", "A1", "S0", "SH0", "SH1"]);
    for (name, p) in &r.at_frequency {
        close(p.frequency, 2.5e6, 1e-9, name);
        if let Some(n) = name.strip_prefix("SH") {
            let n: f64 = n.parse().unwrap();
            close(p.wavenumber, ((2.0 * PI * 2.5e6 / ct).powi(2) - (n * PI / THICKNESS).powi(2)).sqrt(), 1e-5, name);
        } else {
            let s = name.starts_with('S');
            let at = |f: f64| rayleigh_lamb(2.5e6, p.wavenumber * f, s);
            assert!(at(1.0 - 1e-5) * at(1.0 + 1e-5) <= 0.0, "{name}: {p:?}");
        }
    }
    assert!(r.at_frequency.windows(2).all(|w| w[0].1.wavenumber >= w[1].1.wavenumber));
}

/// At a wave's cutoff it is listed at no wavenumber; a hair above, at the small one it has there, by
/// k² = (ω² − ω₀²)/c_T²; and a hair below, where it has none, as at the cutoff.
#[test]
fn a_frequency_at_or_beside_a_cutoff_is_told_apart() {
    let (_, ct) = speeds();
    let cutoff = solve_guided_waves(&input(&[plate()], 4e6)).unwrap().branches.iter().find(|b| b.name == "SH1").unwrap().cutoff;
    let listed = |frequency: f64| {
        let r = solve_guided_waves(&GuidedInput { frequency: Some(frequency), ..input(&[plate()], 4e6) }).unwrap();
        let of: Vec<f64> = r.at_frequency.iter().filter(|(n, _)| n == "SH1").map(|(_, p)| p.wavenumber).collect();
        assert_eq!(of.len(), 1, "{of:?}");
        of[0]
    };
    assert_eq!(listed(cutoff), 0.0);
    assert_eq!(listed(cutoff * (1.0 - 5e-7)), 0.0);
    close(listed(cutoff * (1.0 + 5e-7)), 2.0 * PI * cutoff / ct * 1e-3, 1e-2, "above");
}

/// With λ = 2μ the second shear resonance of the symmetric waves is the first longitudinal one: S1 and S2 leave their common
/// cutoff c_L/2h with the slopes ∓2/π of the speed √(μ/ρ).
#[test]
fn two_waves_of_one_cutoff_leave_it_apart() {
    // λ = 2 and μ = 1: E = μ(3λ + 2μ)/(λ + μ) and ν = λ/(2(λ + μ)).
    let r = solve_guided_waves(&input(&[layer(isotropic(8.0 / 3.0, 1.0 / 3.0).unwrap(), 1.0, 1.0)], 1.5)).unwrap();
    for (name, slope) in [("S1", -2.0 / PI), ("S2", 2.0 / PI)] {
        let start = &branch(&r, name)[0];
        assert_eq!(start.wavenumber, 0.0);
        close(start.frequency, 1.0, 1e-6, name);
        close(start.group_velocity.unwrap(), slope, 1e-4, name);
    }
}

/// Waves tens of kilometres long, whose ω² is far below the round-off of the thickness resonances: still those of
/// lamination theory, without dispersion, and at the frequency asked for.
#[test]
fn very_long_waves_keep_their_speeds() {
    let mut d = [[0.0; 6]; 6];
    for (i, c) in [140e9, 10e9, 10e9, 5e9, 5e9, 3.8e9].into_iter().enumerate() {
        d[i][i] = c;
    }
    let at = |frequency: f64| {
        let input = GuidedInput { points: 24, frequency: Some(frequency), ..input(&[layer(rotated(&d, 0.5), 1600.0, 1e-3)], frequency) };
        solve_guided_waves(&input).unwrap().at_frequency
    };
    let (low, high) = (at(0.1), at(1000.0));
    for name in ["S0", "S1"] {
        let wave = |of: &[(String, GuidedPoint)]| of.iter().find(|(n, _)| n == name).unwrap().1;
        close(wave(&low).frequency, 0.1, 1e-6, name);
        close(wave(&low).phase_velocity.unwrap(), wave(&high).phase_velocity.unwrap(), 1e-4, name);
        close(wave(&low).group_velocity.unwrap(), wave(&high).group_velocity.unwrap(), 1e-4, name);
    }
}

/// Shear-horizontal waves of two bonded layers: μ₁ q₁ tan(q₁ h₁) + μ₂ q₂ tan(q₂ h₂) = 0, with
/// q² = (ω/c)² − k² (traction-free faces, displacement and traction continuous between).
#[test]
fn two_bonded_layers_shear_together() {
    let (steel, h1, h2) = (isotropic(210e9, 0.3).unwrap(), 0.4e-3, 0.6e-3);
    let aluminium = plate().elasticity;
    let r = solve_guided_waves(&input(&[layer(steel, 7800.0, h1), layer(aluminium, DENSITY, h2)], 5e6)).unwrap();
    assert!(!r.symmetric && !r.coupled);
    // Multiplied by both cosines, so that it has no poles.
    let residual = |f: f64, k: f64| {
        let term = |d: &Elasticity, rho: f64, h: f64| {
            let qq = rho * (2.0 * PI * f).powi(2) / d[3][3] - k * k;
            let (c, s) = trig(qq * h * h);
            (d[3][3] * qq * h * s, c)
        };
        let ((s1, c1), (s2, c2)) = (term(&steel, 7800.0, h1), term(&aluminium, DENSITY, h2));
        s1 * c2 + s2 * c1
    };
    let mut checked = 0;
    for b in r.branches.iter().filter(|b| b.name.starts_with("SH")) {
        for p in b.points.iter().filter(|p| p.wavenumber > 0.0) {
            let at = |f: f64| residual(p.frequency * f, p.wavenumber);
            assert!(at(1.0 - 1e-5) * at(1.0 + 1e-5) <= 0.0, "{}: {p:?}", b.name);
            checked += 1;
        }
    }
    assert!(checked > 20, "{checked}");
}

fn ply() -> Elasticity {
    orthotropic([140e9, 10e9, 10e9], [0.3, 0.3, 0.4], [5e9, 5e9, 3.8e9]).unwrap()
}

/// The in-plane (A), coupling (B) and bending (D) stiffnesses of a laminate, by classical
/// lamination theory: each ply's plane-stress stiffness of {xx, yy, xy}.
fn lamination(plies: &[(Elasticity, f64)]) -> [[[f64; 3]; 3]; 3] {
    let total: f64 = plies.iter().map(|p| p.1).sum();
    let mut out = [[[0.0; 3]; 3]; 3];
    let mut z = -0.5 * total;
    for (d, t) in plies {
        let top = z + t;
        for (i, a) in [0, 1, 3].into_iter().enumerate() {
            for (j, b) in [0, 1, 3].into_iter().enumerate() {
                let q = d[a][b] - d[a][2] * d[2][b] / d[2][2];
                for (power, m) in out.iter_mut().enumerate() {
                    let n = power as i32 + 1;
                    m[i][j] += q * (top.powi(n) - z.powi(n)) / f64::from(n);
                }
            }
        }
        z = top;
    }
    out
}

/// Long waves of the laminate [30/−60/−60/30]: the two in-plane speeds are the roots of
/// det([[A₁₁, A₁₆], [A₁₆, A₆₆]] − ρ h c²) = 0, and the bending wave has D₁₁.
#[test]
fn a_laminate_has_the_long_waves_of_lamination_theory() {
    let t = 0.125e-3;
    let plies: Vec<(Elasticity, f64)> = [30.0_f64, -60.0, -60.0, 30.0].iter().map(|a| (rotated(&ply(), a.to_radians()), t)).collect();
    let layers: Vec<GuidedLayer> = plies.iter().map(|(d, t)| layer(*d, 1600.0, *t)).collect();
    let r = solve_guided_waves(&input(&layers, 1e3)).unwrap();
    assert!(r.symmetric && r.coupled);
    let [a, _, d] = lamination(&plies);
    let mass = 1600.0 * 4.0 * t;
    let (mean, difference) = (0.5 * (a[0][0] + a[2][2]), 0.5 * (a[0][0] - a[2][2]));
    let spread = difference.hypot(a[0][2]);
    let last = |name: &str| *branch(&r, name).iter().rfind(|p| p.wavenumber > 0.0).unwrap();
    let speed = |name: &str| last(name).phase_velocity.unwrap();
    close(speed("S0"), ((mean - spread) / mass).sqrt(), 1e-4, "the slow in-plane wave");
    close(speed("S1"), ((mean + spread) / mass).sqrt(), 1e-4, "the fast in-plane wave");
    let bending = last("A0");
    close(2.0 * PI * bending.frequency, bending.wavenumber.powi(2) * (d[0][0] / mass).sqrt(), 1e-2, "the bending wave");
}

/// The layup [0/90] does not mirror about its midplane: bending takes D₁₁ − B₁₁²/A₁₁.
#[test]
fn an_unsymmetric_laminate_bends_on_its_neutral_axis() {
    let t = 0.25e-3;
    let plies: Vec<(Elasticity, f64)> = [0.0_f64, 90.0].iter().map(|a| (rotated(&ply(), a.to_radians()), t)).collect();
    let layers: Vec<GuidedLayer> = plies.iter().map(|(d, t)| layer(*d, 1600.0, *t)).collect();
    let r = solve_guided_waves(&input(&layers, 1e3)).unwrap();
    assert!(!r.symmetric && !r.coupled, "a quarter turn couples nothing");
    let [a, b, d] = lamination(&plies);
    let reduced = d[0][0] - b[0][0] * b[0][0] / a[0][0];
    let p = branch(&r, "L0").last().unwrap();
    close(2.0 * PI * p.frequency, p.wavenumber.powi(2) * (reduced / (1600.0 * 2.0 * t)).sqrt(), 1e-2, "L0");
}

/// A plate cut into layers of its own material, and a turned isotropic one, are the same plate.
#[test]
fn cutting_or_turning_an_isotropic_plate_changes_nothing() {
    let whole = solve_guided_waves(&input(&[plate()], 4e6)).unwrap();
    let mut slice = plate();
    slice.thickness = THICKNESS / 5.0;
    let sliced = solve_guided_waves(&input(&[slice; 5], 4e6)).unwrap();
    let mut turned = plate();
    turned.elasticity = rotated(&turned.elasticity, 0.7);
    let turned = solve_guided_waves(&input(&[turned], 4e6)).unwrap();
    for other in [sliced, turned] {
        assert!(other.symmetric && !other.coupled);
        assert_eq!(other.branches.len(), whole.branches.len());
        // By name: S2 and SH2 start at the same frequency, c_T/h, and round-off orders them.
        for a in &whole.branches {
            let (p, q) = (a.points.last().unwrap(), branch(&other, &a.name).last().unwrap());
            assert!((p.frequency - q.frequency).abs() < 1e-5 * 4e6, "{}: {p:?} {q:?}", a.name);
        }
    }
}

/// A symmetric layup solved whole (its symmetry hidden by a hair of thickness) has the waves of
/// the two halves.
#[test]
fn half_a_symmetric_plate_has_the_waves_of_the_whole() {
    let turned = |a: f64, t: f64| layer(rotated(&ply(), a), 1600.0, t);
    let half = solve_guided_waves(&input(&[turned(0.5, 0.2e-3), turned(-0.3, 0.3e-3), turned(0.5, 0.2e-3)], 2e6)).unwrap();
    let whole = solve_guided_waves(&input(&[turned(0.5, 0.2e-3), turned(-0.3, 0.3e-3), turned(0.5, 0.2e-3 * (1.0 + 1e-9))], 2e6)).unwrap();
    assert!(half.symmetric && !whole.symmetric);
    assert!(whole.branches.iter().all(|b| b.name.starts_with('M')));
    let cutoffs = |r: &GuidedResult| r.branches.iter().map(|b| b.cutoff).collect::<Vec<_>>();
    let (a, b) = (cutoffs(&half), cutoffs(&whole));
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert!((x - y).abs() < 1e-5 * 2e6, "{x} {y}");
    }
}

/// Bad input is refused, and a plate too thick for its frequency is a limit, at once.
#[test]
fn bad_input_is_refused() {
    let good = input(&[plate()], 1e6);
    let refused = |change: &dyn Fn(&mut GuidedInput)| {
        let mut i = good.clone();
        change(&mut i);
        solve_guided_waves(&i).unwrap_err()
    };
    let changes: [&dyn Fn(&mut GuidedInput); 13] = [
        &|i| i.layers.clear(),
        &|i| i.layers = vec![plate(); 65],
        &|i| i.layers[0].thickness = 0.0,
        &|i| i.layers[0].thickness = f64::INFINITY,
        &|i| i.layers[0].density = f64::NAN,
        &|i| i.layers[0].elasticity[4][4] = 0.0,
        // Not symmetric, then symmetric but not positive definite.
        &|i| i.layers[0].elasticity[0][1] = 0.0,
        &|i| (i.layers[0].elasticity[0][1], i.layers[0].elasticity[1][0]) = (1e13, 1e13),
        &|i| i.max_frequency = -1.0,
        &|i| i.frequency = Some(2e6),
        &|i| i.points = 1,
        &|i| i.max_branches = 0,
        &|i| i.layers.push(GuidedLayer { thickness: 1e-9, ..plate() }),
    ];
    for (n, change) in changes.iter().enumerate() {
        assert!(matches!(refused(*change), Error::Invalid(_)), "{n}");
    }
    assert!(matches!(refused(&|i| i.max_frequency = 1e300), Error::Limit(_)));
    assert!(matches!(refused(&|i| i.layers[0].thickness = 1e3), Error::Limit(_)));
    assert!(matches!(refused(&|i| (i.layers[0].elasticity[0][4], i.layers[0].elasticity[4][0]) = (1e9, 1e9)), Error::NotSupported(_)));
}
