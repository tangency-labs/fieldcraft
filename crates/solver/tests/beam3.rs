//! The three-node Timoshenko beam (beam3) against closed forms: straight cantilevers under end
//! loads (exact at the nodes, shear deformation included), the natural frequencies of a
//! simply supported Timoshenko beam, a quarter-circle cantilever under in-plane and out-of-plane
//! tip loads and a pinched ring (Castigliano on the linear Reissner beam, whose complementary
//! energy holds axial, shear and bending terms), with their convergence rates, and the planar
//! beam of a 2D model.
//!
//! Every expected value is a closed form; nothing comes from another program.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use fieldcraft_model::{
    BeamProfile, BoundaryCondition, Distribution, Elastic, ElementKind, Formulation, Load, Material, Model, Procedure, Section, SectionKind, Set,
    Step, Target,
};
use fieldcraft_solver::{FrequencyOptions, Limits, MassKind, StaticResult, solve_frequency, solve_static};

const FREE: Option<f64> = None;
const HELD: Option<f64> = Some(0.0);

/// A model of one beam section built node by node; one step.
struct Build {
    model: Model,
    elements: Vec<u32>,
}

impl Build {
    fn new(young: f64, poisson: f64, procedure: Procedure) -> Build {
        let mut model = Model::default();
        let elastic = Elastic::Isotropic { young, poisson };
        model.add_material("Mat", Material { elastic: Some(elastic), density: Some(7.85e-9), ..Material::default() }).unwrap();
        model.add_step(Step::new("Step", procedure), None).unwrap();
        Build { model, elements: Vec::new() }
    }

    /// `n` beam3 elements along x(s), s ∈ [0, 1]: nodes 1..=2n+1 in order along the axis (the
    /// middle nodes even), elements from 1.
    fn line(&mut self, n: usize, x: impl Fn(f64) -> [f64; 3]) {
        for i in 0..=2 * n {
            self.model.set_node(i as u32 + 1, x(i as f64 / (2 * n) as f64)).unwrap();
        }
        for e in 0..n as u32 {
            let label = 1000 + e;
            self.model.set_element(label, ElementKind::Beam3, vec![2 * e + 1, 2 * e + 3, 2 * e + 2]).unwrap();
            self.elements.push(label);
        }
    }

    fn section(&mut self, profile: BeamProfile, orientation: [f64; 3]) {
        self.model.add_set("beam", Set { elements: self.elements.clone(), ..Set::default() }).unwrap();
        let kind = SectionKind::Beam { profile, orientation };
        self.model
            .add_section(
                "beam",
                Section { set: "beam".into(), material: "Mat".into(), kind, formulation: Formulation::default(), reference_point: None },
            )
            .unwrap();
    }

    fn hold(&mut self, name: &str, nodes: Vec<u32>, values: [Option<f64>; 6]) {
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        self.model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
        self.model.set_boundary_condition_active("Step", name, true).unwrap();
    }

    fn load(&mut self, name: &str, node: u32, force: [f64; 3], moment: [f64; 3]) {
        self.model.add_set(name, Set { nodes: vec![node], ..Set::default() }).unwrap();
        for (suffix, vector, is_force) in [("f", force, true), ("m", moment, false)] {
            if vector == [0.0; 3] {
                continue;
            }
            let target = Target::Set(name.into());
            let load = if is_force {
                Load::Force { target, vector, distribution: Distribution::Total }
            } else {
                Load::Moment { target, vector, distribution: Distribution::Total }
            };
            let id = format!("{name}-{suffix}");
            self.model.add_load(&id, load).unwrap();
            self.model.set_load_active("Step", &id, true).unwrap();
        }
    }

    fn solve(&self) -> StaticResult {
        solve_static(&self.model, None, &Limits::default()).unwrap()
    }
}

fn at(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A stocky straight cantilever along a skew axis, 1 and 3 elements, under each end load: the
/// element is exact at its end nodes (quadratic rotation, constant shear, ∫ u′ ds exact at the
/// two tying points), so the closed forms hold to round-off; with L/h = 2 the shear deflection is
/// a sixth of the total, which an Euler–Bernoulli model would miss. Root section forces are the
/// reactions.
#[test]
fn a_straight_cantilever_is_exact_at_its_nodes() {
    let profile = BeamProfile::Rectangle { width: 100.0, height: 200.0 };
    let (e, nu, length, load): (f64, f64, f64, f64) = (210e3, 0.3, 400.0, 1000.0);
    let g = e / (2.0 * (1.0 + nu));
    let p = profile.properties(nu);
    let dir = [2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0];
    let orientation = [0.0, 0.0, 1.0];
    let y = {
        let v = [0, 1, 2].map(|k| orientation[k] - dir[2] * dir[k]);
        let n = dot(v, v).sqrt();
        v.map(|c| c / n)
    };
    let z = [dir[1] * y[2] - dir[2] * y[1], dir[2] * y[0] - dir[0] * y[2], dir[0] * y[1] - dir[1] * y[0]];
    let bending_z = load * length.powi(3) / (3.0 * e * p.iy);
    let shear_z = load * length / (g * p.shear_z);
    assert!(shear_z / (bending_z + shear_z) > 0.15, "a thick beam: shear {shear_z}, bending {bending_z}");
    for n in [1, 3] {
        let tip = 2 * n as u32 + 1;
        // (force, moment, measured vector, translation or rotation, closed form)
        let cases = [
            (dir.map(|c| load * c), [0.0; 3], dir, true, load * length / (e * p.area)),
            (y.map(|c| load * c), [0.0; 3], y, true, bending_z * p.iy / p.iz + load * length / (g * p.shear_y)),
            (z.map(|c| load * c), [0.0; 3], z, true, bending_z + shear_z),
            ([0.0; 3], dir.map(|c| load * c), dir, false, load * length / (g * p.torsion)),
            ([0.0; 3], y.map(|c| load * c), y, false, load * length / (e * p.iy)),
            ([0.0; 3], z.map(|c| load * c), z, false, load * length / (e * p.iz)),
        ];
        for (case, (force, moment, along, translation, want)) in cases.into_iter().enumerate() {
            let mut b = Build::new(e, nu, Procedure::Static { inertia_relief: false });
            b.line(n, |s| dir.map(|c| c * length * s));
            b.section(profile, orientation);
            b.hold("clamp", vec![1], [HELD; 6]);
            b.load("tip", tip, force, moment);
            let r = b.solve();
            let v = if translation { r.displacement[at(&r, tip)] } else { r.rotation[at(&r, tip)] };
            assert!(rel(dot(v, along), want) < 1e-9, "{n} elements, case {case}: {} vs {want}", dot(v, along));
            let root = r.beams[0].forces.ends[0];
            if case == 2 {
                // V_z = P and M_y = −P L at the clamp (the moment about y of a +z load at +x).
                assert!(rel(root[2], load) < 1e-9 && rel(root[4], -load * length) < 1e-9, "{root:?}");
            }
        }
    }
}

/// The lower root ω² of the Timoshenko beam's frequency equation for the simply supported mode
/// sin(kx): (κGA k² − ρA ω²)(EI k² + κGA − ρI ω²) = (κGA k)² (S. P. Timoshenko, *On the
/// correction for shear of the differential equation for transverse vibrations of prismatic
/// bars*, Phil. Mag. 41:744–746, 1921).
fn timoshenko_omega2(k: f64, ei: f64, gas: f64, rho_a: f64, rho_i: f64) -> f64 {
    let (a, b, c) = (rho_a * rho_i, -(rho_a * (ei * k * k + gas) + rho_i * gas * k * k), gas * k * k * ei * k * k);
    (-b - (b * b - 4.0 * a * c).sqrt()) / (2.0 * a)
}

/// A simply supported stocky beam (L/h = 5) bending in one plane: the first three frequencies
/// converge to Timoshenko's from above at fourth order, with the consistent and the lumped mass.
#[test]
fn simply_supported_frequencies_converge_to_timoshenko_beam_theory() {
    let profile = BeamProfile::Rectangle { width: 50.0, height: 100.0 };
    let (e, nu, rho, length): (f64, f64, f64, f64) = (210e3, 0.3, 7.85e-9, 500.0);
    let p = profile.properties(nu);
    let g = e / (2.0 * (1.0 + nu));
    let errors = |n: usize, mass: MassKind| -> [f64; 3] {
        let mut b = Build::new(e, nu, Procedure::Frequency { modes: 3, min_hz: None, max_hz: None });
        b.line(n, |s| [length * s, 0.0, 0.0]);
        // Orientation along Z: the height bends in the XY plane, with I_y and the shear area along z.
        b.section(profile, [0.0, 0.0, 1.0]);
        let all: Vec<u32> = (1..=2 * n as u32 + 1).collect();
        b.hold("plane", all, [HELD, FREE, HELD, HELD, HELD, FREE]);
        b.hold("pins", vec![1, 2 * n as u32 + 1], [HELD, HELD, HELD, HELD, HELD, FREE]);
        let r = solve_frequency(&b.model, None, &FrequencyOptions { mass, shift: None }, &Limits::default()).unwrap();
        std::array::from_fn(|m| {
            let k = (m + 1) as f64 * PI / length;
            let omega = timoshenko_omega2(k, e * p.iy, g * p.shear_z, rho * p.area, rho * p.iy).sqrt();
            r.modes[m].frequency / (omega / (2.0 * PI)) - 1.0
        })
    };
    let (coarse, fine) = (errors(8, MassKind::Consistent), errors(16, MassKind::Consistent));
    eprintln!("beam3 simply supported frequencies, consistent mass: 8 elements {coarse:?}, 16 elements {fine:?}");
    for m in 0..3 {
        let rate = (coarse[m] / fine[m]).log2();
        assert!(fine[m] > 0.0 && fine[m] < 2e-4, "mode {m}: {}", fine[m]);
        assert!((3.8..4.3).contains(&rate), "mode {m}: order {rate}");
    }
    let (coarse, fine) = (errors(8, MassKind::Lumped), errors(16, MassKind::Lumped));
    eprintln!("beam3 simply supported frequencies, lumped mass: 8 elements {coarse:?}, 16 elements {fine:?}");
    // HRZ lumping keeps the fourth order here too (measured 3.9–4.0), from above.
    for (m, (c, f)) in coarse.iter().zip(fine).enumerate() {
        assert!(f > 0.0 && f < 1e-4 && (3.8..4.3).contains(&(c / f).log2()), "mode {m}: {c} {f}");
    }
}

/// The quarter circle x = R(cos φ, sin φ, 0), φ from 0 (the clamp) to π/2 (the tip).
fn quarter(radius: f64) -> impl Fn(f64) -> [f64; 3] {
    move |s| {
        let phi = FRAC_PI_2 * s;
        [radius * phi.cos(), radius * phi.sin(), 0.0]
    }
}

/// Section stiffnesses of a rectangle `radial` deep in the plane and `thick` across it, with the
/// orientation along Z: (E A, G A_s in the plane, G A_s across it, G J, E I in the plane, E I
/// across it).
fn stiffnesses(profile: BeamProfile, e: f64, nu: f64) -> [f64; 6] {
    let p = profile.properties(nu);
    let g = e / (2.0 * (1.0 + nu));
    [e * p.area, g * p.shear_z, g * p.shear_y, g * p.torsion, e * p.iy, e * p.iz]
}

/// The tip displacements of the quarter-circle cantilever under a unit tip force along X, Y and
/// Z, by Castigliano on N, V, M (and T, out of the plane):
/// δx = R [π/4 (1/EA + 1/GA_s) + R² (3π/4 − 2)/EI], δy = R [π/4 (1/EA + 1/GA_s) + R² π/(4 EI)],
/// δz = R [R² (3π/4 − 2)/GJ + R² π/(4 EI_⊥) + π/(2 G A_s⊥)].
fn curved_cantilever(radius: f64, k: [f64; 6]) -> [f64; 3] {
    let [ea, gas, gas_out, gj, ei, ei_out] = k;
    let r2 = radius * radius;
    let membrane = FRAC_PI_4 * (1.0 / ea + 1.0 / gas);
    [
        radius * (membrane + r2 * (3.0 * FRAC_PI_4 - 2.0) / ei),
        radius * (membrane + r2 * FRAC_PI_4 / ei),
        radius * (r2 * (3.0 * FRAC_PI_4 - 2.0) / gj + r2 * FRAC_PI_4 / ei_out + FRAC_PI_2 / gas_out),
    ]
}

/// A quarter-circle cantilever under tip loads along X, Y and Z: the tip displacement against
/// Castigliano's on the Reissner beam, converging at fourth order, for a thick ring (R/h = 21, the
/// MacNeal–Harder curved beam) and a thin one (R/h = 1000), where a locking element would stall:
/// eight elements are within 2·10⁻⁵ for both (measured 9·10⁻⁶, the same at both slendernesses).
/// The clamp's section forces are the reaction.
#[test]
fn a_quarter_circle_cantilever_converges_without_locking() {
    let (e, nu) = (1e7, 0.25);
    for (radius, depth) in [(4.22, 0.2), (4.22, 0.004_22)] {
        let profile = BeamProfile::Rectangle { width: depth / 2.0, height: depth };
        let want = curved_cantilever(radius, stiffnesses(profile, e, nu));
        let errors = |n: usize| -> [f64; 3] {
            std::array::from_fn(|c| {
                let mut force = [0.0; 3];
                force[c] = 1.0;
                let mut b = Build::new(e, nu, Procedure::Static { inertia_relief: false });
                b.line(n, quarter(radius));
                b.section(profile, [0.0, 0.0, 1.0]);
                b.hold("clamp", vec![1], [HELD; 6]);
                let tip = 2 * n as u32 + 1;
                b.load("tip", tip, force, [0.0; 3]);
                let r = b.solve();
                if c == 1 {
                    // The clamp's section force, in the element's axes at its end (along the
                    // parabola's tangent there), is the unit load; its moment about the plane's
                    // normal is −R.
                    let (root, axes) = (r.beams[0].forces.ends[0], r.beams[0].forces.axes[0]);
                    let global: Vec<f64> = (0..3).map(|k| (0..3).map(|a| axes[a][k] * root[a]).sum()).collect();
                    // Round-off grows with the slenderness: the thin ring's system has a condition
                    // number of order (R/h)².
                    let tolerance = 100.0 * f64::EPSILON * (radius / depth).powi(2).max(1e5);
                    assert!((global[1] - 1.0).abs() < tolerance && global[0].abs() < tolerance && global[2].abs() < tolerance, "{root:?} {axes:?}");
                    assert!((root[4] + radius).abs() < tolerance * radius, "{root:?}");
                }
                r.displacement[at(&r, tip)][c] / want[c] - 1.0
            })
        };
        let results: Vec<[f64; 3]> = [2, 4, 8].iter().map(|&n| errors(n)).collect();
        eprintln!("beam3 quarter circle R/h = {:.0}: closed form {want:.6?}; errors at 2, 4, 8 elements {results:?}", radius / depth);
        for c in 0..3 {
            assert!(results[2][c].abs() < 2e-5, "load {c}: {results:?}");
            let rate = (results[1][c] / results[2][c]).abs().log2();
            assert!(rate > 3.5, "load {c}: order {rate} ({results:?})");
        }
    }
}

/// A ring of radius R pinched by two opposite forces P: its diameter shortens by
/// Δ = P R³/EI (π/4 − 2/π) + P R π/4 (1/EA + 1/GA_s) (Castigliano with the moment at the
/// symmetry section found from zero rotation there). Modelled as a quarter with symmetry.
#[test]
fn a_pinched_ring_converges_to_castigliano() {
    let (e, nu, radius, load): (f64, f64, f64, f64) = (210e3, 0.3, 100.0, 1000.0);
    let profile = BeamProfile::Rectangle { width: 10.0, height: 20.0 };
    let [ea, gas, ..] = stiffnesses(profile, e, nu);
    let ei = stiffnesses(profile, e, nu)[4];
    let want = load * radius.powi(3) / ei * (FRAC_PI_4 - 2.0 / PI) + load * radius * FRAC_PI_4 * (1.0 / ea + 1.0 / gas);
    let shortening = |n: usize| {
        let mut b = Build::new(e, nu, Procedure::Static { inertia_relief: false });
        b.line(n, quarter(radius));
        b.section(profile, [0.0, 0.0, 1.0]);
        let (side, top) = (1, 2 * n as u32 + 1);
        // Symmetry about y = 0 at the side, about x = 0 at the top; the plane holds the rest.
        b.hold("side", vec![side], [FREE, HELD, HELD, HELD, HELD, HELD]);
        b.hold("top", vec![top], [HELD, FREE, HELD, HELD, HELD, HELD]);
        b.load("pinch", top, [0.0, -load / 2.0, 0.0], [0.0; 3]);
        let r = b.solve();
        -2.0 * r.displacement[at(&r, top)][1]
    };
    let errors: Vec<f64> = [2, 4, 8].iter().map(|&n| shortening(n) / want - 1.0).collect();
    eprintln!("beam3 pinched ring: Δ = {want:.6e}; errors at 2, 4, 8 elements per quarter {errors:?}");
    assert!(errors[2].abs() < 2e-5, "{errors:?}");
    assert!((errors[1] / errors[2]).abs().log2() > 3.5, "{errors:?}");
}

/// The quarter-circle cantilever in a 2D model: three unknowns per node (Ux, Uy, Rz), the
/// in-plane block of the 3D element, so the tip displacement under the in-plane loads is the 3D
/// model's.
#[test]
fn a_planar_curved_beam_is_the_in_plane_block() {
    let (e, nu, radius) = (1e7, 0.25, 4.22);
    let profile = BeamProfile::Rectangle { width: 0.1, height: 0.2 };
    for c in 0..2 {
        let mut force = [0.0; 3];
        force[c] = 1.0;
        let tip = 9;
        let solve = |planar: bool| {
            let mut b = Build::new(e, nu, Procedure::Static { inertia_relief: false });
            b.line(4, quarter(radius));
            b.section(profile, [0.0, 0.0, 1.0]);
            b.hold("clamp", vec![1], [HELD; 6]);
            if planar {
                // A pinned plane stress plate makes the model 2D; it carries nothing.
                for (label, xy) in [(901, [5.0, -1.0]), (902, [6.0, -1.0]), (903, [6.0, 0.0])] {
                    b.model.set_node(label, [xy[0], xy[1], 0.0]).unwrap();
                }
                b.model.set_element(1, ElementKind::Quad4, vec![901, 902, 903, 1]).unwrap();
                b.model.add_set("plate", Set { elements: vec![1], ..Set::default() }).unwrap();
                let kind = SectionKind::PlaneStress { thickness: 0.1 };
                b.model
                    .add_section(
                        "plate",
                        Section { set: "plate".into(), material: "Mat".into(), kind, formulation: Formulation::default(), reference_point: None },
                    )
                    .unwrap();
                b.hold("ground", vec![901, 902, 903], [HELD; 6]);
            }
            b.load("tip", tip, force, [0.0; 3]);
            let r = b.solve();
            if planar {
                assert_eq!(r.stats.dofs, 3 * 9 + 2 * 3, "three unknowns per beam node");
            }
            r.displacement[at(&r, tip)]
        };
        let (flat, space) = (solve(true), solve(false));
        assert!((0..2).all(|k| (flat[k] - space[k]).abs() < 1e-10 * space[c].abs()), "{flat:?} {space:?}");
    }
}
