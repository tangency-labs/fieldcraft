//! Mass, centre of mass and inertia tensor of a model ([`model_mass`]) against closed forms, and
//! against the values a frequency solve gives.
//!
//! References:
//! - J. L. Meriam, L. G. Kraige, *Engineering Mechanics: Dynamics*, Wiley, app. B (mass moments
//!   and products of inertia, transfer of axes) and table D/4 (homogeneous solids).
//! - P. G. Ciarlet, P.-A. Raviart, *Interpolation theory over curved elements*, Comput. Methods
//!   Appl. Mech. Eng. 1 (1972) 217–249: a boundary interpolated with polynomials of degree p is
//!   off by O(h^(p+1)).

mod common;

use common::{grid, iso};
use fieldcraft_fem::dense::det3;
use fieldcraft_fem::rotation::{Mat3, apply, mul};
use fieldcraft_model::*;
use fieldcraft_solver::{
    FrequencyOptions, ImplicitDynamicOptions, Limits, MassBy, MassKind, ModelMass, RigidMass, model_mass, solve_frequency, solve_implicit_dynamic,
};

type Vec3 = [f64; 3];

const PI: f64 = std::f64::consts::PI;
const RHO: f64 = 7850.0;

fn diagonal(d: Vec3) -> Mat3 {
    std::array::from_fn(|i| std::array::from_fn(|j| if i == j { d[i] } else { 0.0 }))
}

/// Q diag(d) Qᵀ, the columns of Q being the body's axes.
fn turned(d: Vec3, q: &Mat3) -> Mat3 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| q[i][k] * d[k] * q[j][k]).sum()))
}

/// J about a point `d` from the centre (the parallel axis theorem).
fn shifted(j: &Mat3, m: f64, d: Vec3) -> Mat3 {
    let dd: f64 = d.iter().map(|v| v * v).sum();
    std::array::from_fn(|a| std::array::from_fn(|b| j[a][b] + m * (if a == b { dd } else { 0.0 } - d[a] * d[b])))
}

fn cuboid(m: f64, [a, b, c]: Vec3) -> Vec3 {
    [m * (b * b + c * c) / 12.0, m * (a * a + c * c) / 12.0, m * (a * a + b * b) / 12.0]
}

/// A turn about Z, then one about X: the columns are the turned X, Y and Z, and the first has no
/// zero component.
fn skew() -> Mat3 {
    let (c, s) = (0.8, 0.6);
    let z = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let (c, s) = (12.0 / 13.0, 5.0 / 13.0);
    let x = [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]];
    mul(&x, &z)
}

#[track_caller]
fn check(got: &RigidMass, mass: f64, center: Vec3, inertia: &Mat3, tolerance: f64) {
    let scale = inertia.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let radius = (scale / mass).sqrt();
    assert!((got.mass() - mass).abs() <= tolerance * mass, "mass {} for {mass}", got.mass());
    let c = got.center();
    for k in 0..3 {
        assert!((c[k] - center[k]).abs() <= tolerance * radius, "centre {c:?} for {center:?}");
    }
    let j = got.inertia_about(c);
    for (r, row) in j.iter().enumerate() {
        for (k, v) in row.iter().enumerate() {
            assert!((v - inertia[r][k]).abs() <= tolerance * scale, "inertia {j:?} for {inertia:?}");
        }
    }
}

fn material(model: &mut Model, name: &str, density: Option<f64>) {
    model.add_material(name, Material { elastic: Some(iso(210e9, 0.3)), density, ..Material::default() }).unwrap();
}

fn section(model: &mut Model, name: &str, elements: Vec<u32>, material: &str, kind: SectionKind) {
    model.add_set(name, Set { elements, ..Set::default() }).unwrap();
    model
        .add_section(name, Section { set: name.into(), material: material.into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
}

/// `model`'s elements all in one section of steel.
fn steel(mut model: Model, kind: SectionKind) -> Model {
    let all = model.elements().keys().copied().collect();
    material(&mut model, "Steel", Some(RHO));
    section(&mut model, "all", all, "Steel", kind);
    model
}

/// Add the nodes and elements of `part`, on labels of their own.
fn append(model: &mut Model, part: &Model) {
    let (node, element) = (model.nodes().keys().last().copied().unwrap_or(0), model.elements().keys().last().copied().unwrap_or(0));
    for (l, n) in part.nodes() {
        model.set_node(node + l, n.xyz).unwrap();
    }
    for (l, e) in part.elements() {
        model.set_element(element + l, e.kind, e.nodes.iter().map(|n| node + n).collect()).unwrap();
    }
}

fn mass(model: &Model) -> ModelMass {
    model_mass(model, &[], MassKind::Consistent).unwrap()
}

/// The values a frequency solve gives are the mass check's, bit for bit, with either mass matrix.
/// `free`: the rigid motions the model has (a plane or axisymmetric one lacks some).
#[track_caller]
fn same_as_frequency(model: &Model, free: [bool; 6]) {
    let mut m = model.clone();
    m.add_step(Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None }), None).unwrap();
    for kind in [MassKind::Consistent, MassKind::Lumped] {
        let want = model_mass(model, &[], kind).unwrap().total;
        let got = solve_frequency(&m, None, &FrequencyOptions { mass: kind, shift: None }, &Limits::default()).unwrap();
        let j = want.inertia_about(want.center());
        assert_eq!((got.total_mass, got.center_of_mass), (want.mass(), want.center()), "{kind:?}");
        for d in 0..3 {
            assert_eq!(got.total_mass_axis[d], if free[d] { want.axis()[d] } else { 0.0 }, "{kind:?} {d}");
            assert_eq!(got.total_inertia[d], if free[d + 3] { j[d][d] } else { 0.0 }, "{kind:?} {d}");
        }
        // The modes of a rigid motion never hold more than the body.
        for f in got.total_cumulative_mass_fraction() {
            assert!((0.0..=100.0 + 1e-6).contains(&f), "{kind:?} {f}");
        }
    }
}

const FREE: [bool; 6] = [true; 6];

/// The block of the issue, 200 × 20 × 20 mm of steel, whole, turned, and 374 km from the origin.
#[test]
fn a_block_has_the_closed_form_mass_and_inertia_wherever_it_is() {
    let size = [0.2, 0.02, 0.02];
    let m = RHO * size[0] * size[1] * size[2];
    let q = skew();
    for kind in [ElementKind::Hex8, ElementKind::Hex20, ElementKind::Tet4, ElementKind::Tet10, ElementKind::Wedge6] {
        let at = |p: Vec3| [0, 1, 2].map(|k| size[k] * p[k]);
        let straight = steel(grid([4, 2, 2], kind, at).model, SectionKind::Solid {});
        let got = mass(&straight);
        check(&got.total, m, [0.1, 0.01, 0.01], &diagonal(cuboid(m, size)), 1e-13);
        assert!((got.volume - m / RHO).abs() < 1e-13 * m / RHO && got.is_complete());
        // Its square section has two equal moments; round-off does not turn their axes.
        let axes = got.total.principal().unwrap().axes;
        assert!(axes.iter().flatten().all(|v| [0.0, 1.0].contains(&v.abs())), "the block's own axes: {axes:?}");

        let origin = [1e5, -3e5, 2e5];
        let far = |p: Vec3| {
            let r = apply(&q, &at(p));
            [0, 1, 2].map(|k| origin[k] + r[k])
        };
        let model = steel(grid([4, 2, 2], kind, far).model, SectionKind::Solid {});
        let want = turned(cuboid(m, size), &q);
        assert!(want[0][1].abs() > 0.1 * want[0][0] && want[1][2].abs() > 0.1 * want[0][0], "the products are not zero: {want:?}");
        let c = apply(&q, &[0.1, 0.01, 0.01]);
        // The nodes themselves are rounded to 6e-11 m there, 3e-9 of the 20 mm side.
        check(&mass(&model).total, m, [0, 1, 2].map(|k| origin[k] + c[k]), &want, 1e-8);
        let p = mass(&model).total.principal().unwrap();
        let d = cuboid(m, size);
        assert!((0..3).all(|k| (p.moments[k] - d[k]).abs() < 1e-8 * d[2]), "{p:?} for {d:?}");
        assert!((0..3).all(|k| (p.axes[0][k].abs() - q[k][0].abs()).abs() < 1e-7), "the block's own X: {p:?}");
        let det = det3(&p.axes);
        assert!((det - 1.0).abs() < 1e-12, "a right-handed set: {det}");
        same_as_frequency(&straight, FREE);
    }
}

/// The transverse moments of a slender block can both disappear in trace(S) - Sxx.
/// Compare Ixx with its own closed form, independent of the much larger Iyy and Izz.
#[test]
fn a_slender_block_keeps_its_axial_inertia() {
    let size = [1.0, 1e-9, 1e-9];
    let block = grid([1, 1, 1], ElementKind::Hex8, |p| [0, 1, 2].map(|k| size[k] * p[k]));
    let body = mass(&steel(block.model, SectionKind::Solid {})).total;
    let want = cuboid(RHO * size.iter().product::<f64>(), size)[0];
    let got = body.inertia_about(body.center())[0][0];
    assert!((got - want).abs() < 1e-12 * want, "Ixx {got} for {want}");
}

/// The tensor about a point off the centre has the parallel axis terms, products included.
#[test]
fn the_inertia_moves_with_the_parallel_axis_theorem() {
    let size = [0.2, 0.02, 0.02];
    let m = RHO * size[0] * size[1] * size[2];
    let model = steel(grid([2, 1, 1], ElementKind::Hex8, |p| [0, 1, 2].map(|k| size[k] * p[k])).model, SectionKind::Solid {});
    let total = mass(&model).total;
    let point = [-0.3, 0.5, 0.07];
    let want = shifted(&diagonal(cuboid(m, size)), m, [0.1 - point[0], 0.01 - point[1], 0.01 - point[2]]);
    let got = total.inertia_about(point);
    for a in 0..3 {
        for b in 0..3 {
            assert!((got[a][b] - want[a][b]).abs() < 1e-13 * want[0][0], "{got:?} for {want:?}");
        }
    }
    assert!(want[0][1] > 0.0, "x and y have opposite signs from there, so −∫ x y dm > 0");
}

#[test]
fn a_block_in_two_sections_is_the_block() {
    let size = [0.2, 0.02, 0.02];
    let mut model = grid([4, 2, 2], ElementKind::Hex8, |p| [0, 1, 2].map(|k| size[k] * p[k])).model;
    let one = mass(&steel(model.clone(), SectionKind::Solid {}));
    let (left, right): (Vec<u32>, Vec<u32>) = model.elements().keys().partition(|l| (*l - 1) % 4 < 1);
    material(&mut model, "Steel", Some(RHO));
    material(&mut model, "Same", Some(RHO));
    section(&mut model, "left", left, "Steel", SectionKind::Solid {});
    section(&mut model, "right", right, "Same", SectionKind::Solid {});
    let two = model_mass(&model, &[MassBy::Section], MassKind::Consistent).unwrap();
    assert_eq!((&two.total, two.volume, two.elements), (&one.total, one.volume, 16));
    let names: Vec<_> = two.groups[&MassBy::Section].iter().map(|g| (g.name.as_deref(), g.elements)).collect();
    assert_eq!(names, [(Some("left"), 4), (Some("right"), 12)]);
    let m = one.total.mass();
    for (g, (share, x)) in two.groups[&MassBy::Section].iter().zip([(0.25, 0.025), (0.75, 0.125)]) {
        check(&g.mass, share * m, [x, 0.01, 0.01], &diagonal(cuboid(share * m, [share * 0.2, 0.02, 0.02])), 1e-13);
        assert!((g.volume - share * one.volume).abs() < 1e-13 * one.volume);
    }
}

/// A hollow cylinder revolved from its section is exact; in quadratic solids it is close.
#[test]
fn a_hollow_cylinder_has_the_closed_form_mass_and_inertia() {
    let (ri, ro, h) = (0.03, 0.05, 0.12);
    let m = RHO * PI * (ro * ro - ri * ri) * h;
    let polar = m * (ri * ri + ro * ro) / 2.0;
    let across = m * (3.0 * (ri * ri + ro * ro) + h * h) / 12.0;
    let mut half = Model::default();
    let (nr, ny) = (3u32, 4u32);
    for j in 0..=ny {
        for i in 0..=nr {
            let r = ri + (ro - ri) * f64::from(i) / f64::from(nr);
            half.set_node(1 + i + (nr + 1) * j, [r, 2.0 + h * f64::from(j) / f64::from(ny), 0.0]).unwrap();
        }
    }
    for j in 0..ny {
        for i in 0..nr {
            let a = 1 + i + (nr + 1) * j;
            half.set_element(1 + i + nr * j, ElementKind::Quad4, vec![a, a + 1, a + nr + 2, a + nr + 1]).unwrap();
        }
    }
    let want = diagonal([across, polar, across]);
    for twist in [false, true] {
        let model = steel(half.clone(), SectionKind::Axisymmetric { twist });
        check(&mass(&model).total, m, [0.0, 2.0 + h / 2.0, 0.0], &want, 1e-13);
        same_as_frequency(&model, [false, true, false, false, twist, false]);
    }

    let turn = |p: Vec3| {
        let (r, t) = (ri + (ro - ri) * p[0], 2.0 * PI * p[1]);
        [r * t.cos(), h * p[2], -r * t.sin()]
    };
    let solid = steel(grid([2, 24, 2], ElementKind::Hex20, |p| turn([p[0], p[1], p[2]])).model, SectionKind::Solid {});
    check(&mass(&solid).total, m, [0.0, h / 2.0, 0.0], &want, 2e-5);
}

/// A thin-walled cone and a flat ring of axisymmetric shells against the solid of revolution their
/// thickness makes.
#[test]
fn shells_of_revolution_count_their_thickness() {
    let (a, b, t) = ([0.3, 0.1], [0.5, 0.4], 0.004);
    let n = 32u32;
    let mut model = Model::default();
    for i in 0..=n {
        let s = f64::from(i) / f64::from(n);
        model.set_node(i + 1, [a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s, 0.0]).unwrap();
    }
    for i in 1..=n {
        model.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
    }
    let model = steel(model, SectionKind::AxisymmetricShell { thickness: t });
    let (dr, dy) = (b[0] - a[0], b[1] - a[1]);
    let length = (dr * dr + dy * dy).sqrt();
    let nr = dy / length;
    // ∫ over the meridian of r, r², r³ and of r y, r y², and the thickness's t²/12 along the normal
    // (its first moment about the mid-surface, of order t², is not in shell theory).
    let gauss = [(-(0.6f64.sqrt()), 5.0 / 18.0), (0.0, 8.0 / 18.0), (0.6f64.sqrt(), 5.0 / 18.0)];
    let along = |f: &dyn Fn(f64, f64) -> f64| -> f64 {
        gauss.iter().map(|(x, w)| (0.5 + 0.5 * x, w)).map(|(s, w)| w * f(a[0] + dr * s, a[1] + dy * s)).sum::<f64>() * 2.0 * PI * length * RHO * t
    };
    let m = along(&|r, _| r);
    let y = along(&|r, y| r * y) / m;
    let rr = along(&|r, _| r * r * r) + m * t * t / 12.0 * nr * nr;
    let yy = along(&|r, q| r * (q - y) * (q - y)) + m * t * t / 12.0 * (1.0 - nr * nr);
    check(&mass(&model).total, m, [0.0, y, 0.0], &diagonal([rr / 2.0 + yy, rr, rr / 2.0 + yy]), 1e-6);
    same_as_frequency(&model, [false, true, false, false, false, false]);
}

/// A plate in plane stress is a cuboid of its thickness, centred on the XY plane.
#[test]
fn plane_elements_count_their_thickness() {
    let (a, b, h) = (0.3, 0.2, 0.05);
    let m = RHO * a * b * h;
    for (kind, nodes) in [(ElementKind::Quad4, 4), (ElementKind::Quad8, 8)] {
        let points = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b], [a / 2.0, 0.0], [a, b / 2.0], [a / 2.0, b], [0.0, b / 2.0]];
        let mut model = Model::default();
        for (i, p) in points.iter().take(nodes).enumerate() {
            model.set_node(i as u32 + 1, [p[0] + 1.0, p[1] - 4.0, 0.0]).unwrap();
        }
        model.set_element(1, kind, (1..=nodes as u32).collect()).unwrap();
        for section in [SectionKind::PlaneStress { thickness: h }, SectionKind::PlaneStrain { thickness: h }] {
            let model = steel(model.clone(), section);
            check(&mass(&model).total, m, [1.0 + a / 2.0, b / 2.0 - 4.0, 0.0], &diagonal(cuboid(m, [a, b, h])), 1e-13);
            same_as_frequency(&model, [true, true, false, false, false, true]);
        }
    }
}

/// `n` × `n` shells over a × b, turned by `q`.
fn plate(kind: ElementKind, [a, b]: [f64; 2], n: u32, q: &Mat3) -> Model {
    let mut model = Model::default();
    let at = |i: u32, j: u32| 1 + i + (n + 1) * j;
    for j in 0..=n {
        for i in 0..=n {
            model.set_node(at(i, j), apply(q, &[a * f64::from(i) / f64::from(n), b * f64::from(j) / f64::from(n), 0.0])).unwrap();
        }
    }
    for j in 0..n {
        for i in 0..n {
            let quad = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            let next = model.elements().len() as u32 + 1;
            match kind {
                ElementKind::Quad4 => model.set_element(next, kind, quad.to_vec()).unwrap(),
                _ => {
                    model.set_element(next, kind, vec![quad[0], quad[1], quad[2]]).unwrap();
                    model.set_element(next + 1, kind, vec![quad[0], quad[2], quad[3]]).unwrap();
                }
            }
        }
    }
    model
}

/// A shell plate is a cuboid of its thickness, and an offset moves it off the nodes: with the nodes
/// on its top face (offset 0.5) the centre is half a thickness below them.
#[test]
fn a_shell_plate_has_its_thickness_at_its_offset() {
    let (a, b, t) = (0.4, 0.25, 0.03);
    let m = RHO * a * b * t;
    let q = skew();
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        for offset in [0.0, 0.5, -0.5, 0.2] {
            let model = steel(plate(kind, [a, b], 4, &q), SectionKind::Shell { thickness: t, offset, points: 5 });
            let center = apply(&q, &[a / 2.0, b / 2.0, -offset * t]);
            check(&mass(&model).total, m, center, &turned(cuboid(m, [a, b, t]), &q), 1e-12);
            same_as_frequency(&model, FREE);
        }
    }
}

/// A free offset plate's six rigid modes hold all of its mass and inertia, but for the drilling
/// inertia the element adds about its normal, which the offset does not change: a rigid turn about Z
/// moves I + I_d, I_d = m t²/12 of it no part of the body, so its mode holds the fraction
/// I / (I + I_d) of the body's.
#[test]
fn the_rigid_modes_of_an_offset_plate_hold_all_of_it() {
    let (a, b, t) = (0.4, 0.25, 0.03);
    let m = RHO * a * b * t;
    let q = diagonal([1.0; 3]);
    let mut model = steel(plate(ElementKind::Quad4, [a, b], 4, &q), SectionKind::Shell { thickness: t, offset: 0.5, points: 5 });
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None }), None).unwrap();
    let r = solve_frequency(&model, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert!((r.center_of_mass[2] + t / 2.0).abs() < 1e-12, "half a thickness below the nodes: {:?}", r.center_of_mass);
    let want = cuboid(m, [a, b, t]);
    assert!((0..3).all(|k| (r.total_inertia[k] - want[k]).abs() < 1e-11 * want[2]), "{:?} for {want:?}", r.total_inertia);
    let drilling = m * t * t / 12.0;
    let turn = 100.0 * want[2] / (want[2] + drilling);
    for (got, want) in r.total_cumulative_mass_fraction().iter().zip([100.0, 100.0, 100.0, 100.0, 100.0, turn]) {
        assert!((got - want).abs() < 1e-3, "{got} for {want}");
    }
}

/// A portal frame of tubes: two posts and a beam, each a hollow cylinder on its axis.
#[test]
fn a_beam_frame_is_the_sum_of_its_bars() {
    let (w, h, r, wall) = (3.0, 2.0, 0.05, 0.004);
    let profile = BeamProfile::Pipe { radius: r, thickness: wall };
    let ri: f64 = r - wall;
    let area = PI * (r * r - ri * ri);
    // About its own centre: along the axis m (r² + ri²)/2, across it m (3 (r² + ri²) + l²)/12.
    let bar = |l: f64, axis: usize, thick: bool| -> (f64, Vec3) {
        let m = RHO * area * l;
        let s = r * r + ri * ri;
        let across = if thick { m * (3.0 * s + l * l) / 12.0 } else { m * l * l / 12.0 };
        (m, std::array::from_fn(|k| if k == axis { m * s / 2.0 } else { across }))
    };
    let mut frame = Model::default();
    for (l, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [0.0, 0.0, h]), (3, [w, 0.0, h]), (4, [w, 0.0, 0.0])] {
        frame.set_node(l, xyz).unwrap();
    }
    for l in 1..=3 {
        frame.set_element(l, ElementKind::Beam2, vec![l, l + 1]).unwrap();
    }
    for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
        let mut model = frame.clone();
        material(&mut model, "Steel", Some(RHO));
        model.add_set("all", Set { elements: vec![1, 2, 3], ..Set::default() }).unwrap();
        model
            .add_section(
                "tubes",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
                    formulation: Formulation { beam_theory: theory, ..Formulation::default() },
                    reference_point: None,
                },
            )
            .unwrap();
        let thick = theory == BeamTheory::Timoshenko;
        let parts = [(bar(h, 2, thick), [0.0, 0.0, h / 2.0]), (bar(w, 0, thick), [w / 2.0, 0.0, h]), (bar(h, 2, thick), [w, 0.0, h / 2.0])];
        let m: f64 = parts.iter().map(|((m, _), _)| m).sum();
        let center: Vec3 = std::array::from_fn(|k| parts.iter().map(|((m, _), x)| m * x[k]).sum::<f64>() / m);
        let mut want = [[0.0; 3]; 3];
        for ((m, d), x) in &parts {
            let j = shifted(&diagonal(*d), *m, [0, 1, 2].map(|k| x[k] - center[k]));
            for a in 0..3 {
                for b in 0..3 {
                    want[a][b] += j[a][b];
                }
            }
        }
        check(&mass(&model).total, m, center, &want, 1e-13);
        same_as_frequency(&model, FREE);
    }
}

/// A rod is a line of mass, straight or on a quadratic truss.
#[test]
fn rods_count_their_area() {
    let (l, area) = (2.0, 3e-4);
    let m = RHO * area * l;
    let q = skew();
    for kind in [ElementKind::Rod2, ElementKind::Rod3] {
        let mut model = Model::default();
        for (i, s) in [0.0, 1.0, 0.5].iter().take(kind.node_count()).enumerate() {
            model.set_node(i as u32 + 1, apply(&q, &[s * l, 0.0, 0.0])).unwrap();
        }
        model.set_element(1, kind, (1..=kind.node_count() as u32).collect()).unwrap();
        let model = steel(model, SectionKind::Rod { area });
        let d = m * l * l / 12.0;
        check(&mass(&model).total, m, apply(&q, &[l / 2.0, 0.0, 0.0]), &turned([0.0, d, d], &q), 1e-13);
    }
}

/// A ball of a cube and six curved blocks around it, `n` elements along each edge.
fn ball(kind: ElementKind, radius: f64, n: usize) -> Model {
    let a = 0.5 * radius;
    let mut model = grid([n, n, n], kind, |p| p.map(|v| a * (2.0 * v - 1.0))).model;
    let sides: [fn(Vec3) -> Vec3; 6] = [
        |[x, y, z]| [x, y, z],
        |[x, y, z]| [-x, -y, z],
        |[x, y, z]| [-y, x, z],
        |[x, y, z]| [y, -x, z],
        |[x, y, z]| [-z, y, x],
        |[x, y, z]| [z, y, -x],
    ];
    for side in sides {
        let part = grid([n, n, n], kind, |p| {
            let t = [1.0, (PI / 4.0 * (2.0 * p[1] - 1.0)).tan(), (PI / 4.0 * (2.0 * p[2] - 1.0)).tan()];
            let length = t.iter().map(|v| v * v).sum::<f64>().sqrt();
            side(t.map(|v| v * ((1.0 - p[0]) * a + p[0] * radius / length)))
        });
        append(&mut model, &part.model);
    }
    model
}

/// The mass a mesh of a ball lacks falls with the order its elements' boundary interpolates the
/// sphere at: h² for straight edges, at least h³ for curved ones (Ciarlet & Raviart 1972), h⁴
/// with the mid-side nodes in the middle of their edges. So does what its inertia lacks of
/// 2/5 m r².
#[test]
fn a_ball_converges_with_the_order_of_its_elements() {
    let radius = 0.05;
    let m = RHO * 4.0 / 3.0 * PI * radius * radius * radius;
    let inertia = 0.4 * m * radius * radius;
    for (kind, order) in [(ElementKind::Hex8, 2.0), (ElementKind::Tet4, 2.0), (ElementKind::Hex20, 4.0), (ElementKind::Tet10, 4.0)] {
        let lacks = [2, 4, 8].map(|n| {
            let total = mass(&steel(ball(kind, radius, n), SectionKind::Solid {})).total;
            let (c, j) = (total.center(), total.inertia_about(total.center()));
            assert!(c.iter().all(|v| v.abs() < 1e-4 * radius), "{kind:?} {c:?}");
            (1.0 - total.mass() / m, 1.0 - j[0][0] / inertia)
        });
        for error in [lacks.map(|l| l.0), lacks.map(|l| l.1)] {
            assert!(error[0] > error[1] && error[1] > error[2] && error[2] > 0.0, "{kind:?}: {error:?}");
            let measured = (error[1] / error[2]).log2();
            assert!((measured - order).abs() < 0.1, "{kind:?}: order {measured} for {order} ({error:?})");
        }
    }
}

/// Point masses add their mass and inertia at every node of their target, in every direction's own
/// mass.
#[test]
fn point_masses_are_counted_apart_and_in_the_total() {
    let size = [0.2, 0.02, 0.02];
    let m = RHO * size[0] * size[1] * size[2];
    let mut model = steel(grid([2, 1, 1], ElementKind::Hex8, |p| [0, 1, 2].map(|k| size[k] * p[k])).model, SectionKind::Solid {});
    let block = mass(&model).total;
    model.add_reference_point("RP", ReferencePoint { xyz: [0.3, 0.01, 0.01], label: 0 }).unwrap();
    let own = [4e-3, 5e-3, 6e-3, -1e-3, 2e-4, 3e-4];
    model.add_mass("motor", PointMass { target: Target::ReferencePoint("RP".into()), mass: Some(Mass::Isotropic(1.5)), inertia: Some(own) }).unwrap();
    model.add_set("tip", Set { nodes: vec![1, 5], ..Set::default() }).unwrap();
    model.add_mass("bolts", PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Isotropic(0.25)), inertia: None }).unwrap();
    let got = mass(&model);
    let parts: Vec<_> = got.points.iter().map(|p| (p.name.as_str(), p.nodes, p.mass.mass())).collect();
    assert_eq!(parts, [("bolts", 2, 0.5), ("motor", 1, 1.5)]);
    assert!((got.total.mass() - (m + 2.0)).abs() < 1e-14 * m);
    let motor = got.points[1].mass;
    assert_eq!(motor.center(), [0.3, 0.01, 0.01]);
    assert_eq!(motor.inertia_about(motor.center()), fieldcraft_model::discrete::inertia_matrix(own));
    // The whole about the origin is the sum of the parts about it.
    let sum = [block, got.points[0].mass, motor].map(|p| p.inertia_about([0.0; 3]));
    let whole = got.total.inertia_about([0.0; 3]);
    for a in 0..3 {
        for b in 0..3 {
            let want: f64 = sum.iter().map(|j| j[a][b]).sum();
            assert!((whole[a][b] - want).abs() < 1e-13 * whole[1][1], "{whole:?}");
        }
    }
    // The reference point is on the solid for the solver.
    model.add_set("end", Set { nodes: vec![3], ..Set::default() }).unwrap();
    model
        .add_coupling(
            "hold",
            Coupling { reference_point: "RP".into(), set: "end".into(), kind: CouplingKind::Kinematic, dofs: Dofs::try_from(vec![1, 2, 3]).unwrap() },
        )
        .unwrap();
    same_as_frequency(&model, FREE);

    // A mass of its own per direction.
    let mut model = Model::default();
    model.set_node(1, [1.0, 2.0, 3.0]).unwrap();
    model.add_set("n", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_mass("added", PointMass { target: Target::Set("n".into()), mass: Some(Mass::Directional([1.0, 2.0, 6.0])), inertia: None }).unwrap();
    let total = mass(&model).total;
    assert_eq!((total.axis(), total.mass(), total.center()), ([1.0, 2.0, 6.0], 3.0, [1.0, 2.0, 3.0]));
    assert_eq!(total.inertia_about([0.0; 3])[0][0], 2.0 * 9.0 + 6.0 * 4.0);
}

/// Elements of every kind in one model, their labels interleaved, in 3D and in a plane: the sum is
/// taken in the solver's order whatever the labels, so it is the frequency solve's to the bit.
#[test]
fn a_mixed_model_weighs_the_same_in_a_frequency_solve() {
    let beam = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.03 }, orientation: [0.0, 0.0, 1.0] };
    let rod = SectionKind::Rod { area: 1e-4 };
    let weight = |model: &mut Model, node: u32| {
        model.add_set("tip", Set { nodes: vec![node], ..Set::default() }).unwrap();
        model.add_mass("tip", PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Isotropic(0.7)), inertia: None }).unwrap();
    };

    let mut model = Model::default();
    let block = grid([1, 1, 1], ElementKind::Hex8, |p| [0.3 * p[0], 0.2 * p[1], 0.1 * p[2]]);
    let corner = |p: Vec3| block.nodes_where(|x| x == p)[0];
    for (l, n) in block.model.nodes() {
        model.set_node(*l, n.xyz).unwrap();
    }
    model.set_element(5, ElementKind::Hex8, block.model.element(1).unwrap().nodes.clone()).unwrap();
    let (a, b, c, d) = (corner([1.0, 0.0, 0.0]), corner([1.0, 1.0, 0.0]), corner([1.0, 1.0, 1.0]), corner([1.0, 0.0, 1.0]));
    model.set_node(100, [0.7, 0.0, 0.03]).unwrap();
    model.set_node(101, [0.7, 0.2, 0.0]).unwrap();
    model.set_node(102, [0.9, 0.1, 0.4]).unwrap();
    model.set_element(2, ElementKind::Quad4, vec![a, 100, 101, b]).unwrap();
    model.set_element(1, ElementKind::Beam2, vec![100, 102]).unwrap();
    model.set_element(7, ElementKind::Rod2, vec![101, 102]).unwrap();
    model.set_element(3, ElementKind::Rod2, vec![c, 102]).unwrap();
    model.set_element(6, ElementKind::Rod2, vec![d, 102]).unwrap();
    material(&mut model, "Steel", Some(RHO));
    material(&mut model, "Light", Some(2700.0));
    section(&mut model, "z_block", vec![5], "Light", SectionKind::Solid {});
    section(&mut model, "plate", vec![2], "Steel", SectionKind::Shell { thickness: 0.004, offset: 0.3, points: 5 });
    section(&mut model, "beam", vec![1], "Steel", beam);
    section(&mut model, "rods", vec![3, 6, 7], "Steel", rod);
    weight(&mut model, 102);
    same_as_frequency(&model, FREE);

    let mut model = Model::default();
    for (l, x, y) in [(1, 0.0, 0.0), (2, 0.3, 0.0), (3, 0.3, 0.2), (4, 0.0, 0.2), (5, 0.8, 0.1)] {
        model.set_node(l, [x, y, 0.0]).unwrap();
    }
    model.set_element(9, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    model.set_element(2, ElementKind::Beam2, vec![2, 5]).unwrap();
    model.set_element(4, ElementKind::Rod2, vec![3, 5]).unwrap();
    material(&mut model, "Steel", Some(RHO));
    section(&mut model, "sheet", vec![9], "Steel", SectionKind::PlaneStress { thickness: 0.01 });
    section(&mut model, "beam", vec![2], "Steel", beam);
    section(&mut model, "rod", vec![4], "Steel", rod);
    weight(&mut model, 5);
    same_as_frequency(&model, [true, true, false, false, false, true]);
}

/// An implicit dynamic step names the same mass.
#[test]
fn an_implicit_dynamic_step_has_the_same_mass() {
    let mut model = steel(grid([2, 1, 1], ElementKind::Hex8, |p| [0.2 * p[0], 0.02 * p[1], 0.02 * p[2]]).model, SectionKind::Solid {});
    model.add_step(Step::new("Drop", Procedure::ImplicitDynamic(ImplicitDynamic::new(1e-3, 1e-4))), None).unwrap();
    for kind in [MassKind::Consistent, MassKind::Lumped] {
        let options = ImplicitDynamicOptions { mass: kind, ..ImplicitDynamicOptions::default() };
        let got = solve_implicit_dynamic(&model, None, &options, &Limits::default()).unwrap();
        assert_eq!(got.total_mass, model_mass(&model, &[], kind).unwrap().total.mass(), "{kind:?}");
    }
}

/// What cannot be counted is named and left out, and the sum says it is not complete.
#[test]
fn elements_without_density_or_section_are_named() {
    let size = [0.4, 0.02, 0.02];
    let mut model = grid([4, 1, 1], ElementKind::Hex8, |p| [0, 1, 2].map(|k| size[k] * p[k])).model;
    let quarter = RHO * 0.1 * 0.02 * 0.02;
    material(&mut model, "Steel", Some(RHO));
    material(&mut model, "Glue", None);
    section(&mut model, "a", vec![1, 2], "Steel", SectionKind::Solid {});
    section(&mut model, "b", vec![3], "Glue", SectionKind::Solid {});
    let got = model_mass(&model, &[MassBy::Section], MassKind::Consistent).unwrap();
    assert!(!got.is_complete());
    assert_eq!(got.without_section, [4]);
    assert_eq!(got.without_density.iter().collect::<Vec<_>>(), [(&"Glue".to_string(), &vec![3])]);
    assert!((got.total.mass() - 2.0 * quarter).abs() < 1e-13 * quarter);
    assert!((got.volume - 3.0 * quarter / RHO).abs() < 1e-13 * got.volume, "the glue's volume counts");
    let glue = &got.groups[&MassBy::Section][1];
    assert_eq!((glue.without_density, glue.mass.mass()), (1, 0.0));

    // An element of two sections is one element, in the first by name.
    section(&mut model, "c", vec![2, 4], "Steel", SectionKind::Solid {});
    let got = mass(&model);
    assert!(got.in_two_sections == [2] && !got.is_complete() && got.without_section.is_empty());
    assert!((got.total.mass() - 3.0 * quarter).abs() < 1e-13 * quarter);

    // Nothing at all.
    let empty = mass(&Model::default());
    assert_eq!((empty.total.mass(), empty.total.center(), empty.volume, empty.elements), (0.0, [0.0; 3], 0.0, 0));
    assert!(empty.is_complete() && empty.total.principal().unwrap().moments == [0.0; 3]);
}

/// What a set names and the mesh has not is not counted: the sum says so for a point mass's node and a
/// section's element, and a point mass without any node is refused. Other sets do not matter.
#[test]
fn members_that_are_not_on_the_mesh_are_named() {
    let base = steel(grid([2, 1, 1], ElementKind::Hex8, |p| p).model, SectionKind::Solid {});
    let on = |nodes: Vec<u32>| {
        let mut model = base.clone();
        model.add_set("tip", Set { nodes, ..Set::default() }).unwrap();
        model.add_set("unused", Set { nodes: vec![999], ..Set::default() }).unwrap();
        model.add_mass("bolts", PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Isotropic(0.25)), inertia: None }).unwrap();
        model_mass(&model, &[], MassKind::Consistent)
    };
    let all = on(vec![1, 5]).unwrap();
    assert!(all.is_complete() && all.missing_members.is_empty());

    let some = on(vec![1, 555]).unwrap();
    assert!(!some.is_complete());
    let (set, tip) = some.missing_members.iter().next().unwrap();
    assert_eq!((set.as_str(), some.missing_members.len()), ("tip", 1));
    assert_eq!((&tip.used_by[..], &tip.missing[..]), (&["point mass `bolts`".to_string()][..], &["node 555 is not in the mesh".to_string()][..]));
    assert!((all.total.mass() - some.total.mass() - 0.25).abs() < 1e-9);

    let error = on(vec![555, 556]).unwrap_err().to_string();
    assert!(error.contains("point mass `bolts`: set `tip` has no nodes on the mesh"), "{error}");

    let mut model = grid([2, 1, 1], ElementKind::Hex8, |p| p).model;
    material(&mut model, "Steel", Some(RHO));
    section(&mut model, "all", vec![1, 2, 3], "Steel", SectionKind::Solid {});
    let got = mass(&model);
    assert!(!got.is_complete() && got.elements == 2);
    assert_eq!(got.missing_members["all"].missing, ["element 3 is not in the mesh"]);
}

/// No elastic constants are needed, and an element turned inside out is refused by name.
#[test]
fn mass_needs_a_density_and_a_sound_mesh_only() {
    let mut model = plate(ElementKind::Quad4, [0.4, 0.2], 2, &diagonal([1.0; 3]));
    model.add_material("Paint", Material { density: Some(1200.0), ..Material::default() }).unwrap();
    section(&mut model, "all", vec![1, 2, 3, 4], "Paint", SectionKind::Shell { thickness: 1e-3, offset: 0.0, points: 5 });
    assert!((mass(&model).total.mass() - 1200.0 * 0.4 * 0.2 * 1e-3).abs() < 1e-15);

    let mut model = grid([2, 1, 1], ElementKind::Hex8, |p| p).model;
    let e = model.element(2).unwrap().clone();
    let flipped = [4, 5, 6, 7, 0, 1, 2, 3].map(|k| e.nodes[k]).to_vec();
    model.set_element(2, ElementKind::Hex8, flipped).unwrap();
    let error = model_mass(&steel(model, SectionKind::Solid {}), &[], MassKind::Consistent).unwrap_err().to_string();
    assert!(error.starts_with("element 2:"), "{error}");
}

/// The sum does not depend on the number of threads.
#[test]
fn the_sum_is_the_same_on_any_number_of_threads() {
    let model = steel(ball(ElementKind::Tet10, 0.05, 4), SectionKind::Solid {});
    let one = fieldcraft_parallel::with_threads(1, || mass(&model));
    assert_eq!(one, fieldcraft_parallel::with_threads(4, || mass(&model)));
}
