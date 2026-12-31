//! Driven steps in open space (docs/rfc/0001-phase4-open.md): sources in a box of tetrahedra
//! closed by a matched layer or an absorbing boundary, their far field from a Huygens box,
//! against the closed forms of `theory/open.rs`.

mod common;

mod theory {
    #![allow(dead_code)]
    include!("theory/open.rs");
}

use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::{DrivenResult, FarFieldPoint, FarFieldRequest, Limits, solve_driven_with};

/// One wavelength, 1 m.
const F: f64 = SPEED_OF_LIGHT;

/// The dipoles' moment, A·m.
const IL: f64 = 1e-3;

/// The faces on the grid's six sides.
fn box_faces(g: &Grid) -> Vec<ElementFace> {
    (0..3).flat_map(|k| [0.0, 1.0].map(|s| (k, s))).flat_map(|(k, s)| g.faces_where(|p| p[k] == s)).collect()
}

/// The elements whose centre (on the grid, before any map) lies beyond ±`inner` along an axis,
/// as the step's matched layer, on a perfect conductor over the grid's sides.
fn layer_on_conductor(g: &mut Grid, half: f64, inner: f64) {
    let tol = 1e-9 * half;
    let layer: Vec<u32> = g
        .model
        .elements()
        .iter()
        .filter(|(_, e)| {
            let c = e.nodes.iter().fold([0.0; 3], |c, n| {
                let p = g.param[n];
                [0, 1, 2].map(|k| c[k] + half * (2.0 * p[k] - 1.0) / 4.0)
            });
            c.iter().any(|x| x.abs() > inner + tol)
        })
        .map(|(l, _)| *l)
        .collect();
    let back = box_faces(g);
    g.model.add_set("back", Set { faces: back, ..Set::default() }).unwrap();
    g.model.add_set("layer", Set { elements: layer, ..Set::default() }).unwrap();
    g.bc("layer", BoundaryCondition::MatchedLayer { target: Target::Set("layer".into()), reflection: 1e-6 });
    g.bc("back", BoundaryCondition::PerfectConductor { target: Target::Set("back".into()) });
}

/// A vacuum cube [−half, half]³ of `cells` per axis, its elements beyond ±`inner` a matched layer
/// backed by a perfect conductor on the cube's faces (or, without a layer, an absorbing
/// boundary there), a driven step of `order` at `F`.
fn open_box(cells: usize, half: f64, inner: Option<f64>, order: u8) -> Grid {
    let mut g = grid([cells; 3], ElementKind::Tet4, |p| p.map(|x| half * (2.0 * x - 1.0)));
    let all: Vec<u32> = g.model.elements().keys().copied().collect();
    g.model.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    let em = Electromagnetic { permittivity: 1.0, permeability: 1.0, magnetization: [0.0, 0.0] };
    g.model.add_material("Air", Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
    g.model
        .add_section(
            "air",
            Section { set: "all".into(), material: "Air".into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None },
        )
        .unwrap();
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: F, stop_hz: F, points: 1, order }), None).unwrap();
    match inner {
        Some(inner) => layer_on_conductor(&mut g, half, inner),
        None => {
            let outside = box_faces(&g);
            g.model.add_set("outside", Set { faces: outside, ..Set::default() }).unwrap();
            g.bc("open", BoundaryCondition::Absorbing { target: Target::Set("outside".into()) });
        }
    }
    g
}

fn far(half: f64, panels: usize, angles: Vec<[f64; 2]>) -> FarFieldRequest {
    FarFieldRequest { min: [-half; 3], max: [half; 3], panels: [panels; 3], points: 4, angles }
}

fn solve(g: &Grid, request: &FarFieldRequest) -> DrivenResult {
    solve_driven_with(&g.model, None, &Limits::default(), Some(request)).unwrap()
}

/// The dipole of the tests: 1 mA·m along z, off the mesh's nodes and planes.
fn dipole(g: &mut Grid) {
    g.load("feed", Load::Dipole { point: [0.011, 0.007, 0.013], moment: [0.0, 0.0, IL] });
}

/// The pattern holds every direction asked for, in its order, each where it was asked.
fn assert_directions(ff: &FarFieldPoint, asked: &[[f64; 2]]) {
    let got: Vec<[f64; 2]> = ff.pattern.iter().map(|p| [p.theta, p.phi]).collect();
    assert_eq!(got, asked, "every direction asked for");
}

/// Broadside and 45° from the axis, in two planes.
fn directions() -> Vec<[f64; 2]> {
    vec![[PI / 2.0, 0.0], [PI / 2.0, PI / 2.0], [PI / 4.0, PI / 3.0]]
}

/// What the mesh gets of a Hertzian dipole: the power it radiates (Balanis, *Antenna Theory*
/// §4.2, P = η₀ (k I l)²/(12π)) and its directivity 1.5 sin²θ, from the Huygens box half an
/// element inside the layer.
fn dipole_errors(cells: usize, inner: Option<f64>) -> (f64, f64) {
    let half = 0.75;
    let mut g = open_box(cells, half, inner, 2);
    dipole(&mut g);
    let h = 2.0 * half / cells as f64;
    let r = solve(&g, &far(inner.unwrap_or(half) - 0.5 * h, 4, directions()));
    let ff = r.points[0].far_field.as_ref().unwrap();
    assert_directions(ff, &directions());
    let power = ff.power / theory::dipole_power(IL, F) - 1.0;
    let directivity = ff
        .pattern
        .iter()
        .map(|p| p.directivity.unwrap() / (1.5 * p.theta.sin().powi(2)) - 1.0)
        .inspect(|e| assert!(e.is_finite(), "a directivity error of {e}"))
        .fold(0.0f64, |m, e| if e.abs() > m.abs() { e } else { m });
    assert!(power.is_finite(), "a power error of {power}");
    (power, directivity)
}

/// A dipole in a box of order 2 elements λ/5.3 across, closed by a matched layer 3λ/8 thick on a
/// perfect conductor: its power and pattern within the mesh's error. That error falls with the
/// mesh (`a_dipole_converges`): power 2.6 % high and directivity 1 % low here, 0.9 % and 1.5 %
/// at λ/8, so the bounds are 5 % and 2.5 %, about twice what this mesh shows.
#[test]
fn a_dipole_radiates_as_balanis_says() {
    let (power, directivity) = dipole_errors(8, Some(0.375));
    assert!(power.abs() < 0.05 && directivity.abs() < 0.025, "{power} {directivity}");
}

/// The same at λ/8, with the layer and with an absorbing boundary in its place.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_dipole_converges() {
    for inner in [Some(0.5), None] {
        let (power, directivity) = dipole_errors(12, inner);
        assert!(power.abs() < 0.015 && directivity.abs() < 0.02, "{inner:?}: {power} {directivity}");
    }
}

/// A plane wave through vacuum scatters nothing: its load is zero, so is the field, the power
/// out and the cross-section, however small the wave; with no power there is no directivity.
#[test]
fn vacuum_scatters_nothing() {
    let mut g = open_box(4, 0.75, Some(0.375), 1);
    g.load("wave", Load::PlaneWave { direction: [1.0, 0.0, 0.0], field: [0.0, 0.0, 1.0] });
    let r = solve(&g, &far(0.2, 2, directions()));
    let ff = r.points[0].far_field.as_ref().unwrap();
    assert_eq!(ff.power, 0.0);
    assert_directions(ff, &directions());
    assert!(ff.pattern.iter().all(|p| p.directivity.is_none() && p.cross_section == Some(0.0)), "{ff:?}");
    // A field whose square underflows: still no cross-section, not one that is not a number.
    g.model.replace_load("wave", Load::PlaneWave { direction: [1.0, 0.0, 0.0], field: [0.0, 0.0, 1e-200] }).unwrap();
    let r = solve(&g, &far(0.2, 2, directions()));
    let ff = r.points[0].far_field.as_ref().unwrap();
    assert_directions(ff, &directions());
    assert!(ff.pattern.iter().all(|p| p.cross_section == Some(0.0)), "{ff:?}");
}

/// What the driven step refuses: a dipole outside the mesh or in the layer, a far field outside
/// the layer's inside, in no direction it can name or round less than every scatterer, a layer
/// of a medium, of every element or two of them, an absorbing boundary inside the model, a wall
/// in a plane wave's scattered field, inside the layer or not, and one inside it under a far field.
#[test]
fn open_problems_that_do_not_fit_are_refused() {
    let limits = Limits::default();
    let base = || {
        let mut g = open_box(4, 0.75, Some(0.375), 1);
        dipole(&mut g);
        g
    };
    let refused = |g: &Grid, request: Option<&FarFieldRequest>| solve_driven_with(&g.model, None, &limits, request).unwrap_err().to_string();

    let mut g = base();
    g.model.replace_load("feed", Load::Dipole { point: [2.0, 0.0, 0.0], moment: [0.0, 0.0, IL] }).unwrap();
    assert!(refused(&g, None).contains("in no element"));
    // A dipole in the layer, where its load would not be stretched as the matrices are.
    g.model.replace_load("feed", Load::Dipole { point: [0.6, 0.0, 0.0], moment: [0.0, 0.0, IL] }).unwrap();
    assert!(refused(&g, None).contains("in the matched layer"));

    // A layer of a medium: its stretch is graded for vacuum's k₀.
    let mut g = base();
    let medium = Electromagnetic { permittivity: 0.25, permeability: 1.0, magnetization: [0.0, 0.0] };
    g.model.replace_material("Air", Material { electromagnetic: Some(medium), ..Material::default() }).unwrap();
    assert!(refused(&g, None).contains("other than vacuum"));

    let g = base();
    assert!(refused(&g, Some(&far(0.5, 2, directions()))).contains("in no element"), "the box reaches into the layer");
    assert!(refused(&g, Some(&far(0.2, 2, vec![[f64::NAN, 0.0]]))).contains("not finite"));
    assert!(refused(&g, Some(&far(0.2, 2, vec![[0.0, 0.0]; fieldcraft_solver::driven::MAX_ANGLES + 1]))).contains("limit"));
    assert!(refused(&g, Some(&far(0.2, 0, directions()))).contains("panel"));

    // The box encloses every dipole, and the transformation's work and patterns are bounded.
    let aside = FarFieldRequest { min: [0.1; 3], max: [0.2; 3], ..far(0.2, 2, directions()) };
    assert!(refused(&g, Some(&aside)).contains("enclose"));
    let small = Limits { max_factor_entries: 5_000, ..Limits::default() };
    let refused_by_small = |request: &FarFieldRequest| solve_driven_with(&g.model, None, &small, Some(request)).unwrap_err().to_string();
    // 384 surface points: 100 directions are 38 400 units of work, 1 000 directions 10 000
    // entries of patterns.
    assert!(refused_by_small(&far(0.2, 2, vec![[0.3, 0.2]; 100])).contains("transformation"));
    assert!(refused_by_small(&far(0.2, 2, vec![[0.3, 0.2]; 1_000])).contains("patterns"));
    // A source pattern counts ten entries per point, not fourteen with the unused gains: at
    // exactly 10 000 entries the patterns fit and the work is what exceeds the cap.
    let exact_patterns = Limits { max_factor_entries: 10_000, ..Limits::default() };
    let error = solve_driven_with(&g.model, None, &exact_patterns, Some(&far(0.2, 2, vec![[0.3, 0.2]; 1_000]))).unwrap_err().to_string();
    assert!(error.contains("transformation") && !error.contains("patterns"), "{error}");
    // Counted before the surface is laid out: two million points are never made.
    let fine = FarFieldRequest { panels: [1000, 1000, 1], points: 1, ..far(0.2, 2, vec![[0.3, 0.2]]) };
    assert!(refused_by_small(&fine).contains("transformation"));

    // A box through a material, or in vacuum beside it: the free-space transformation assumes
    // vacuum outside the box.
    let glass = ball(8, 0.75, 0.375, 0.1875, 2.25, 1);
    assert!(refused(&glass, Some(&far(0.1, 2, directions()))).contains("other than vacuum"));
    let beside = FarFieldRequest { min: [0.22; 3], max: [0.32; 3], ..far(0.2, 2, directions()) };
    let message = refused(&glass, Some(&beside));
    assert!(message.contains("does not enclose element") && message.contains("other than vacuum"), "{message}");
    // A metal sheet across the inside, wider than the box: it scatters, though no element is
    // of a material.
    let mut g = base();
    g.face_set("sheet", |p| p[2] == 0.5 && (0.25..=0.75).contains(&p[0]) && (0.25..=0.75).contains(&p[1]));
    g.bc("sheet", BoundaryCondition::PerfectConductor { target: Target::Set("sheet".into()) });
    assert!(refused(&g, Some(&far(0.2, 2, directions()))).contains("conductor face"));

    let mut g = base();
    g.model.replace_boundary_condition("layer", BoundaryCondition::MatchedLayer { target: Target::Set("all".into()), reflection: 1e-6 }).unwrap();
    assert!(refused(&g, None).contains("every element"));

    let mut g = base();
    g.bc("again", BoundaryCondition::MatchedLayer { target: Target::Set("layer".into()), reflection: 1e-3 });
    assert!(refused(&g, None).contains("one matched layer"));

    let mut g = base();
    g.face_set("middle", |p| p[0] == 0.5);
    g.bc("inner", BoundaryCondition::Absorbing { target: Target::Set("middle".into()) });
    assert!(refused(&g, None).contains("inside the model"));

    // A perfect conductor round a cell of the inside: a scatterer, refused under a plane wave;
    // the perfect conductor behind the layer is not one.
    let mut g = base();
    g.model.set_load_active("Step", "feed", false).unwrap();
    g.load("wave", Load::PlaneWave { direction: [1.0, 0.0, 0.0], field: [0.0, 0.0, 1.0] });
    assert!(solve_driven_with(&g.model, None, &limits, None).is_ok());
    g.face_set("plate", |p| p[2] == 0.5 && (0.25..=0.75).contains(&p[0]) && (0.25..=0.75).contains(&p[1]));
    g.bc("plate", BoundaryCondition::PerfectConductor { target: Target::Set("plate".into()) });
    assert!(refused(&g, None).contains("scattered field"));
    // A sheet inside the layer, between two of its elements: the wave reaches it too.
    g.model.set_boundary_condition_active("Step", "plate", false).unwrap();
    assert!(solve_driven_with(&g.model, None, &limits, None).is_ok());
    g.face_set("buried", |p| p[2] == 0.5 && (0.0..=0.25).contains(&p[0]));
    g.bc("buried", BoundaryCondition::PerfectConductor { target: Target::Set("buried".into()) });
    assert!(refused(&g, None).contains("inside the matched layer"));
    // The same sheet under a dipole: it scatters outside any box a far field could sample on.
    g.model.set_load_active("Step", "wave", false).unwrap();
    g.model.set_load_active("Step", "feed", true).unwrap();
    assert!(solve_driven_with(&g.model, None, &limits, None).is_ok());
    let message = refused(&g, Some(&far(0.2, 2, directions())));
    assert!(message.contains("inside the matched layer") && message.contains("far field"), "{message}");
}

/// A dielectric ball of radius `a` and εᵣ = `eps` at the centre of a vacuum box of `cells`
/// per axis on [−half, half]³, closed by a matched layer beyond ±`inner` on a perfect
/// conductor. The grid's cube of half-side `a` is mapped onto the ball (each point scaled by
/// |q|∞/|q|₂, so the cube's faces land on the sphere), the map blending back to the identity at
/// ±`inner`: the ball's surface is the triangles of its boundary faces, within O(h²) of the
/// sphere.
fn ball(cells: usize, half: f64, inner: f64, a: f64, eps: f64, order: u8) -> Grid {
    let map = |p: [f64; 3]| {
        let q = p.map(|x| half * (2.0 * x - 1.0));
        let m = q.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        let r = q.iter().map(|x| x * x).sum::<f64>().sqrt();
        if m == 0.0 {
            return q;
        }
        let t = ((m - a) / (inner - a)).clamp(0.0, 1.0);
        let s = (1.0 - t) * m / r + t;
        q.map(|x| x * s)
    };
    let mut g = grid([cells; 3], ElementKind::Tet4, map);
    let tol = 1e-9 * half;
    let (mut inside, mut outside) = (Vec::new(), Vec::new());
    for (l, e) in g.model.elements() {
        // The element's place on the grid before the map.
        let c = e.nodes.iter().fold([0.0; 3], |c, n| {
            let p = g.param[n];
            [0, 1, 2].map(|k| c[k] + half * (2.0 * p[k] - 1.0) / 4.0)
        });
        if c.iter().all(|x| x.abs() < a - tol) {
            inside.push(*l);
        } else {
            outside.push(*l);
        }
    }
    for (set, elements, material, e) in [("ball", inside, "Glass", eps), ("air", outside, "Air", 1.0)] {
        let em = Electromagnetic { permittivity: e, permeability: 1.0, magnetization: [0.0, 0.0] };
        g.model.add_set(set, Set { elements, ..Set::default() }).unwrap();
        g.model.add_material(material, Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
        g.model
            .add_section(
                set,
                Section { set: set.into(), material: material.into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None },
            )
            .unwrap();
    }
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: F, stop_hz: F, points: 1, order }), None).unwrap();
    layer_on_conductor(&mut g, half, inner);
    g.load("wave", Load::PlaneWave { direction: [0.0, 0.0, 1.0], field: [1.0, 0.0, 0.0] });
    g
}

/// The ball's volume, the sum of its tetrahedra's.
fn volume(g: &Grid, set: &str) -> f64 {
    let elements = g.model.resolve_set_partial(set).unwrap().elements;
    elements
        .iter()
        .map(|l| {
            let n = &g.model.elements()[l].nodes;
            fieldcraft_mesh::tet::measure::volume6(&[0, 1, 2, 3].map(|i| g.model.nodes()[&n[i]].xyz)).abs() / 6.0
        })
        .sum()
}

/// A glass ball (εᵣ = 2.25) of radius 3λ/16 (ka ≈ 1.15) in a plane wave, order 2 elements λ/10.7
/// across: its scattered power and bistatic cross-section in the E- and H-planes, a cross-check
/// against the Mie series of a sphere (Bohren and Huffman §4.4, `theory::mie_*`). The mesh's ball
/// is a polyhedron inside the sphere, 7 % short of its volume, and no closed form covers the
/// polyhedron. The reference is the Mie series of the sphere of the polyhedron's volume: a
/// choice, not a derived equivalence (the volume-squared law of Bohren and Huffman §5.2 holds
/// for ka ≪ 1 only), so the comparison bounds the shape's difference and the discretisation's
/// together. On this mesh the power comes within 0.8 % and the cross-section within 4 % of it;
/// the bounds, 2 % and 6 %, are those with a margin, so a change that moves either past them
/// fails. The angles leave out θ = 90° in the
/// E-plane, where the scattered field nears its minimum and a relative error says little. The
/// solver's error against a closed form is the dipole's (`a_dipole_radiates_as_balanis_says`,
/// `a_dipole_converges`).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_dielectric_ball_scatters_as_mie_says() {
    let (cells, half, inner, a, eps) = (16, 0.75, 0.5625, 0.1875, 2.25);
    let g = ball(cells, half, inner, a, eps, 2);
    let k = 2.0 * PI * F / SPEED_OF_LIGHT;
    let a = (3.0 * volume(&g, "ball") / (4.0 * PI)).cbrt();
    let angles: Vec<[f64; 2]> = [0.0f64, 60.0, 120.0, 180.0].iter().flat_map(|t| [[t.to_radians(), 0.0], [t.to_radians(), PI / 2.0]]).collect();
    let r = solve(&g, &far(inner - 0.75 / cells as f64, 6, angles.clone()));
    let ff = r.points[0].far_field.as_ref().unwrap();
    assert_directions(ff, &angles);
    let ab = theory::mie_coefficients(k * a, Some(eps.sqrt()));
    // P = Q_sca π a² |E₀|² / (2η₀), |E₀| = 1 V/m.
    let mie = theory::mie_efficiencies(k * a, &ab).0 * PI * a * a / (2.0 * fieldcraft_solver::radiation::FREE_SPACE_IMPEDANCE);
    assert!((ff.power / mie - 1.0).abs() < 0.02, "{} {mie}", ff.power);
    for p in &ff.pattern {
        let mie = theory::sphere_rcs(&ab, k, p.theta, p.phi == 0.0);
        let got = p.cross_section.unwrap();
        assert!((got / mie - 1.0).abs() < 0.06, "θ {} φ {}: {got} {mie}", p.theta, p.phi);
    }
}
