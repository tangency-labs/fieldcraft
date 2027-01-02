use super::*;
use fieldcraft_model::BeamProfile;

fn opts(size: f64) -> Options {
    Options { size, max_elements: 1_000_000, max_factor_entries: crate::Limits::default().max_factor_entries }
}

fn solve(loops: &[Vec<[f64; 2]>], size: f64) -> SectionProperties {
    compute(loops, &opts(size)).unwrap_or_else(|e| panic!("{e}"))
}

fn rect(y0: f64, z0: f64, y1: f64, z1: f64) -> Vec<[f64; 2]> {
    vec![[y0, z0], [y1, z0], [y1, z1], [y0, z1]]
}

fn relative(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

/// Area, ∫ y, ∫ z, ∫ y², ∫ z², ∫ y z about the origin, summed over parts.
#[derive(Default, Clone, Copy)]
struct Moments([f64; 6]);

impl Moments {
    /// An axis-parallel rectangle, by the rectangle's own closed forms.
    fn rect(self, y0: f64, z0: f64, y1: f64, z1: f64) -> Moments {
        let (b, h) = (y1 - y0, z1 - z0);
        let (a, yc, zc) = (b * h, 0.5 * (y0 + y1), 0.5 * (z0 + z1));
        self.add([a, a * yc, a * zc, h * b.powi(3) / 12.0 + a * yc * yc, b * h.powi(3) / 12.0 + a * zc * zc, a * yc * zc])
    }

    /// A triangle, by the vertex formulas ∫ y² dA = A/12 (Σ yᵢ² + (Σ yᵢ)²) and
    /// ∫ y z dA = A/12 (Σ yᵢ zᵢ + Σ yᵢ Σ zᵢ).
    fn triangle(self, p: [[f64; 2]; 3]) -> Moments {
        let a = 0.5 * ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1])).abs();
        let (sy, sz) = (p.iter().map(|q| q[0]).sum::<f64>(), p.iter().map(|q| q[1]).sum::<f64>());
        let syy: f64 = p.iter().map(|q| q[0] * q[0]).sum();
        let szz: f64 = p.iter().map(|q| q[1] * q[1]).sum();
        let syz: f64 = p.iter().map(|q| q[0] * q[1]).sum();
        self.add([a, a * sy / 3.0, a * sz / 3.0, a / 12.0 * (syy + sy * sy), a / 12.0 * (szz + sz * sz), a / 12.0 * (syz + sy * sz)])
    }

    fn add(mut self, m: [f64; 6]) -> Moments {
        for (s, v) in self.0.iter_mut().zip(m) {
            *s += v;
        }
        self
    }

    fn geometric(self) -> Geometric {
        let [a, qy, qz, iyy, izz, iyz] = self.0;
        let (yc, zc) = (qy / a, qz / a);
        Geometric { area: a, centroid: [yc, zc], iy: izz - a * zc * zc, iz: iyy - a * yc * yc, iyz: iyz - a * yc * zc }
    }
}

fn assert_geometric(got: &Geometric, want: &Geometric, what: &str) {
    let scale = want.iy.max(want.iz);
    let length = want.area.sqrt();
    assert!(relative(got.area, want.area) < 1e-12, "{what}: area {} vs {}", got.area, want.area);
    for d in 0..2 {
        assert!((got.centroid[d] - want.centroid[d]).abs() < 1e-12 * length, "{what}: centroid {:?} vs {:?}", got.centroid, want.centroid);
    }
    for (g, w, name) in [(got.iy, want.iy, "iy"), (got.iz, want.iz, "iz"), (got.iyz, want.iyz, "iyz")] {
        assert!((g - w).abs() < 1e-12 * scale, "{what}: {name} {g} vs {w}");
    }
}

/// Area, centroid and second moments of a rectangle, an L, a T and an asymmetric polygon (with
/// a product of inertia) are the closed forms of their parts to rounding, in either orientation,
/// far from the origin too; a hole subtracts.
#[test]
fn polygon_integrals_are_exact() {
    let (b, h, t) = (60.0, 100.0, 8.0);
    let cases: Vec<(&str, Vec<Vec<[f64; 2]>>, Moments)> = vec![
        ("rectangle", vec![rect(0.0, 0.0, 20.0, 60.0)], Moments::default().rect(0.0, 0.0, 20.0, 60.0)),
        ("L", vec![vec![[0.0, 0.0], [b, 0.0], [b, t], [t, t], [t, h], [0.0, h]]], Moments::default().rect(0.0, 0.0, t, h).rect(t, 0.0, b, t)),
        (
            "T",
            vec![vec![
                [-b / 2.0, h - t],
                [-t / 2.0, h - t],
                [-t / 2.0, 0.0],
                [t / 2.0, 0.0],
                [t / 2.0, h - t],
                [b / 2.0, h - t],
                [b / 2.0, h],
                [-b / 2.0, h],
            ]],
            Moments::default().rect(-b / 2.0, h - t, b / 2.0, h).rect(-t / 2.0, 0.0, t / 2.0, h - t),
        ),
        (
            "asymmetric",
            vec![vec![[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 5.0], [0.0, 5.0]]],
            Moments::default().rect(0.0, 0.0, 6.0, 2.0).rect(0.0, 2.0, 2.0, 5.0).triangle([[2.0, 2.0], [6.0, 2.0], [2.0, 5.0]]),
        ),
    ];
    for (what, loops, parts) in cases {
        let want = parts.geometric();
        let oriented = oriented_loops(&loops).unwrap();
        assert_geometric(&polygon_properties(&oriented).unwrap(), &want, what);
        // Given clockwise: the same once oriented.
        let reversed: Vec<Vec<[f64; 2]>> = loops.iter().map(|l| l.iter().rev().copied().collect()).collect();
        assert_geometric(&polygon_properties(&oriented_loops(&reversed).unwrap()).unwrap(), &want, what);
        // Far from the origin: the centroid moves, nothing else.
        let far: Vec<Vec<[f64; 2]>> = loops.iter().map(|l| l.iter().map(|p| [p[0] + 1e4, p[1] - 3e4]).collect()).collect();
        let moved = Geometric { centroid: [want.centroid[0] + 1e4, want.centroid[1] - 3e4], ..want };
        let got = polygon_properties(&oriented_loops(&far).unwrap()).unwrap();
        assert!(
            relative(got.area, moved.area) < 1e-12 && relative(got.iy, moved.iy) < 1e-11 && relative(got.iz, moved.iz) < 1e-11,
            "{what} far: {got:?}"
        );
    }
    // An asymmetric polygon has a product of inertia; its principal axes have none.
    let g = Moments::default().rect(0.0, 0.0, 6.0, 2.0).rect(0.0, 2.0, 2.0, 5.0).triangle([[2.0, 2.0], [6.0, 2.0], [2.0, 5.0]]).geometric();
    assert!(g.iyz.abs() > 0.1 * g.iy);
    let (theta, i11, i22) = g.principal();
    let (c, s) = (libm::cos(theta), libm::sin(theta));
    let product = (g.iy - g.iz) * s * c + g.iyz * (c * c - s * s);
    assert!(product.abs() < 1e-12 * i11 && i11 >= i22 && relative(i11 + i22, g.iy + g.iz) < 1e-14);
    assert!(relative(g.iz * s * s + g.iy * c * c - 2.0 * g.iyz * s * c, i11) < 1e-12, "I_11 is ∫ z′² dA about axis 1");
    // A hole subtracts: a 20 × 60 box with 2 mm walls.
    let boxed = vec![rect(0.0, 0.0, 20.0, 60.0), rect(2.0, 2.0, 18.0, 58.0)];
    let p = BeamProfile::Box { width: 20.0, height: 60.0, thickness: 2.0 }.properties(0.3);
    let g = polygon_properties(&oriented_loops(&boxed).unwrap()).unwrap();
    assert!(relative(g.area, p.area) < 1e-14 && relative(g.iy, p.iy) < 1e-14 && relative(g.iz, p.iz) < 1e-14, "{g:?} {p:?}");
}

/// Saint-Venant's rectangle at aspect ratios 1, 2 and 10: J from above at nearly fourth order, the shear centre at the centroid.
#[test]
fn rectangle_torsion_converges_to_saint_venants_series() {
    for (aspect, size) in [(1.0, 0.5), (2.0, 0.5), (10.0, 0.5)] {
        let (w, h) = (10.0 * aspect, 10.0);
        let exact = BeamProfile::Rectangle { width: w, height: h }.properties(0.3).torsion;
        let s = solve(&[rect(-3.0, 1.0, w - 3.0, h + 1.0)], size);
        let (fine, coarse) = (relative(s.fine.torsion, exact), relative(s.coarse.torsion, exact));
        assert!(s.fine.torsion > exact && s.coarse.torsion > s.fine.torsion, "aspect {aspect}: J from above, falling: {s:?}");
        // Measured 6.7·10⁻⁶, 2.2·10⁻⁶ and 3.4·10⁻⁷.
        assert!(fine < 1e-5, "aspect {aspect}: J error {fine:e} on {} elements", s.fine.elements);
        let rate = libm::log2(coarse / fine);
        assert!(rate > 3.5, "aspect {aspect}: order {rate} (errors {coarse:e} → {fine:e})");
        let c = s.geometric.centroid;
        assert!(libm::hypot(s.fine.shear_centre[0] - c[0], s.fine.shear_centre[1] - c[1]) < 1e-6 * h, "{s:?}");
    }
}

/// The equilateral triangle of side a: J = √3 a⁴/80 (Timoshenko & Goodier 1970, §110), the
/// shear centre at the centroid by symmetry.
#[test]
fn equilateral_triangle_torsion() {
    let a = 30.0;
    let tri = vec![vec![[0.0, 0.0], [a, 0.0], [0.5 * a, 0.5 * 3f64.sqrt() * a]]];
    let s = solve(&tri, 0.5);
    let exact = 3f64.sqrt() * a.powi(4) / 80.0;
    assert!(s.fine.torsion > exact && relative(s.fine.torsion, exact) < 1e-6, "{} vs {exact}", s.fine.torsion);
    let c = s.geometric.centroid;
    assert!(libm::hypot(s.fine.shear_centre[0] - c[0], s.fine.shear_centre[1] - c[1]) < 1e-6 * a, "{s:?}");
}

/// A channel's shear centre approaches e = 3 b² t_f/(h t_w + 6 b t_f) (Pilkey 2002; Trahair 1993) as t/b → 0.
#[test]
fn thin_walled_channel_shear_centre() {
    let (h, b) = (100.0, 50.0);
    let mut errors = Vec::new();
    for t in [5.0, 2.5, 1.25] {
        let (o, i) = (t / 2.0, h / 2.0);
        let outline = vec![vec![[-o, -i - o], [b, -i - o], [b, -i + o], [o, -i + o], [o, i - o], [b, i - o], [b, i + o], [-o, i + o]]];
        let s = solve(&outline, t / 2.0);
        let e = 3.0 * b * b / (h + 6.0 * b);
        assert!(s.fine.shear_centre[1].abs() < 1e-6 * h, "on the axis of symmetry: {s:?}");
        errors.push(relative(-s.fine.shear_centre[0], e));
    }
    assert!(errors.windows(2).all(|w| w[1] < 0.3 * w[0]), "towards the thin-wall limit at the second order: {errors:?}");
    assert!(errors.last().is_some_and(|e| *e < 1e-3), "{errors:?}");
}

/// An I's warping constant approaches t_f b³ h²/24 (Pilkey 2002; Trahair 1993) as t/b → 0, its shear centre at the centroid.
#[test]
fn thin_walled_i_warping_constant() {
    let (h, b) = (100.0, 50.0);
    let mut errors = Vec::new();
    for t in [5.0, 2.5, 1.25] {
        let (o, i, f) = (t / 2.0, h / 2.0, b / 2.0);
        let outline = vec![vec![
            [-f, -i - o],
            [f, -i - o],
            [f, -i + o],
            [o, -i + o],
            [o, i - o],
            [f, i - o],
            [f, i + o],
            [-f, i + o],
            [-f, i - o],
            [-o, i - o],
            [-o, -i + o],
            [-f, -i + o],
        ]];
        let s = solve(&outline, t / 2.0);
        let want = t * b.powi(3) * h * h / 24.0;
        errors.push(relative(s.fine.warping, want));
        assert!(libm::hypot(s.fine.shear_centre[0], s.fine.shear_centre[1]) < 1e-6 * h, "{s:?}");
    }
    assert!(errors.windows(2).all(|w| w[1] < 0.3 * w[0]), "towards the thin-wall limit at the second order: {errors:?}");
    assert!(errors.last().is_some_and(|e| *e < 5e-4), "{errors:?}");
}

/// An equal angle's shear centre approaches the legs' midline corner and its I_w the secondary warping b³ t³/18 (Vlasov 1961) as t/b → 0.
#[test]
fn thin_walled_angle_shear_centre_and_warping() {
    let b = 50.0;
    let (mut offsets, mut errors) = (Vec::new(), Vec::new());
    for t in [5.0, 2.5, 1.25] {
        let o = t / 2.0;
        let outline = vec![vec![[-o, -o], [b, -o], [b, o], [o, o], [o, b], [-o, b]]];
        let s = solve(&outline, t / 2.0);
        offsets.push(libm::hypot(s.fine.shear_centre[0], s.fine.shear_centre[1]) / b);
        let secondary = b.powi(3) * t.powi(3) / 18.0;
        assert!(s.fine.warping < secondary, "t = {t}: I_w {} above b³t³/18", s.fine.warping);
        errors.push(relative(s.fine.warping, secondary));
        assert!((s.fine.shear_centre[0] - s.fine.shear_centre[1]).abs() < 1e-6 * b, "on the axis of symmetry: {s:?}");
    }
    for v in [&offsets, &errors] {
        assert!(v.windows(2).all(|w| w[1] < 0.3 * w[0]), "towards the thin-wall limit at the second order: {v:?}");
    }
    assert!(offsets.last().is_some_and(|o| *o < 5e-4) && errors.last().is_some_and(|e| *e < 2e-3), "{offsets:?} {errors:?}");
}

/// A section moved and turned: its centroid and shear centre move with it; J, I_w and the
/// principal moments stay, to the meshes' differences.
#[test]
fn moving_and_turning_a_section_moves_its_centres_only() {
    let (h, b, t) = (100.0, 50.0, 5.0);
    let (o, i) = (t / 2.0, h / 2.0);
    let channel = vec![vec![[-o, -i - o], [b, -i - o], [b, -i + o], [o, -i + o], [o, i - o], [b, i - o], [b, i + o], [-o, i + o]]];
    let base = solve(&channel, 2.0);
    let (angle, shift) = (0.5235987755982988_f64, [120.0, -45.0]);
    let (c, s) = (libm::cos(angle), libm::sin(angle));
    let turn = |p: [f64; 2]| [c * p[0] - s * p[1] + shift[0], s * p[0] + c * p[1] + shift[1]];
    let moved: Vec<Vec<[f64; 2]>> = channel.iter().map(|l| l.iter().map(|p| turn(*p)).collect()).collect();
    let m = solve(&moved, 2.0);
    let tol = 1e-4;
    let (_, b11, b22) = base.geometric.principal();
    let (_, m11, m22) = m.geometric.principal();
    assert!(relative(m11, b11) < 1e-12 && relative(m22, b22) < 1e-12 && relative(m.geometric.area, base.geometric.area) < 1e-12);
    for (got, want) in [(m.geometric.centroid, turn(base.geometric.centroid)), (m.fine.shear_centre, turn(base.fine.shear_centre))] {
        assert!(libm::hypot(got[0] - want[0], got[1] - want[1]) < tol * h, "{got:?} vs {want:?}");
    }
    assert!(relative(m.fine.torsion, base.fine.torsion) < tol && relative(m.fine.warping, base.fine.warping) < tol, "{m:?} vs {base:?}");
}

/// The same outline gives the same numbers, bit for bit, on one thread and on many.
#[test]
fn sections_are_deterministic() {
    let outline = vec![rect(0.0, 0.0, 40.0, 30.0), vec![[10.0, 10.0], [25.0, 8.0], [20.0, 22.0]]];
    let one = fieldcraft_parallel::with_threads(1, || solve(&outline, 1.0));
    let many = fieldcraft_parallel::with_threads(8, || solve(&outline, 1.0));
    let again = fieldcraft_parallel::with_threads(1, || solve(&outline, 1.0));
    assert_eq!(one, many);
    assert_eq!(one, again);
}

/// Outlines that are not sections, and work beyond the caps, are refused by name.
#[test]
fn hostile_outlines_are_refused_by_name() {
    let square = rect(0.0, 0.0, 10.0, 10.0);
    let refused = |loops: Vec<Vec<[f64; 2]>>, o: Options| compute(&loops, &o).unwrap_err().to_string();
    let o = opts(1.0);
    assert!(refused(vec![vec![[0.0, 0.0], [1.0, 0.0]]], o).contains("at least 3"), "an open loop");
    assert!(refused(vec![vec![[0.0, 0.0], [2.0, 2.0], [2.0, 0.0], [0.0, 2.0]]], o).contains("cross"), "a self-intersection");
    assert!(refused(vec![vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]], o).contains("overlap"), "zero area");
    assert!(refused(vec![square.clone(), rect(20.0, 20.0, 21.0, 21.0)], o).contains("outside the outer loop"), "a hole outside");
    assert!(refused(vec![vec![[0.0, 0.0], [f64::NAN, 0.0], [0.0, 1.0]]], o).contains("loop 0 point 1"), "NaN");
    let many: Vec<[f64; 2]> =
        (0..=MAX_POINTS).map(|k| 2.0 * std::f64::consts::PI * k as f64 / (MAX_POINTS + 1) as f64).map(|a| [libm::cos(a), libm::sin(a)]).collect();
    assert!(refused(vec![many], o).contains("the limit is 100000"), "too many points");
    assert!(refused(vec![square.clone()], Options { max_elements: 100, ..o }).contains("triangles"), "the element cap, in the mesher's words");
    // A boundary no mesh within the cap can have: refused before its points are built.
    assert!(refused(vec![square.clone()], Options { size: 0.5, max_elements: 4, ..o }).contains("at least 10 segments"), "the boundary bound");
    assert!(refused(vec![square.clone()], opts(1e-12)).contains("divisions exceed the limit"), "one edge's divisions, in the mesher's words");
    assert!(refused(vec![square.clone()], Options { max_elements: 3, ..o }).contains("leaves none"), "a cap below four");
    assert!(refused(vec![square.clone()], Options { max_factor_entries: 10, ..o }).contains("limit"), "the factor cap");
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(refused(vec![square.clone()], opts(size)).contains("element size"), "size {size}");
    }
}

/// A strip far thinner one way than the other keeps its minor principal moment: the
/// mean-minus-radius difference rounds it to nothing below I_11 times machine epsilon.
#[test]
fn a_thin_strips_minor_principal_moment_survives_rounding() {
    let tiny = 2f64.powi(-60);
    let (angle, i11, i22) = Geometric { area: 1.0, centroid: [0.0; 2], iy: 1.0, iz: tiny, iyz: 0.0 }.principal();
    assert_eq!((angle, i11), (0.0, 1.0));
    assert!((i22 - tiny).abs() <= 1e-15 * tiny, "{i22:e}");
    // Turned by 30°: the same moments, from a product that nearly cancels the squares.
    let (c, s) = (libm::cos(std::f64::consts::FRAC_PI_6), libm::sin(std::f64::consts::FRAC_PI_6));
    let turned = Geometric { area: 1.0, centroid: [0.0; 2], iy: c * c + tiny * s * s, iz: s * s + tiny * c * c, iyz: (1.0 - tiny) * c * s };
    let (_, i11, i22) = turned.principal();
    assert!((i11 - 1.0).abs() < 1e-15 && (0.0..1e-15).contains(&i22), "{i11} {i22:e}");
    // Tiny and huge moments: scaled before their products, which would underflow or overflow.
    for m in [1e-200, 1e200] {
        let (_, i11, i22) = Geometric { area: 1.0, centroid: [0.0; 2], iy: m, iz: m, iyz: 0.0 }.principal();
        assert!(i11 == m && i22 == m, "{m:e}: {i11:e} {i22:e}");
    }
}

/// A section far from its axes' origin keeps its second moments: they are taken about the
/// centroid relative to a point of the outline, before the far-off offset is added back.
#[test]
fn a_far_off_sections_moments_are_its_own() {
    let at = |y: f64| polygon_properties(&[vec![[y, 0.0], [y + 4.0, 0.0], [y, 4.0]]]).unwrap();
    let (here, far) = (at(0.0), at(1e16));
    assert_eq!((far.area, far.iy, far.iz, far.iyz), (here.area, here.iy, here.iz, here.iyz));
    assert!((here.iz - 64.0 / 9.0).abs() < 1e-14 && (here.iyz + 32.0 / 9.0).abs() < 1e-14, "{here:?}");
}

/// A / A_s of a rectangle 2a wide and 2b deep for a shear force along its depth, exact: 6/5 from the
/// parabola of ν = 0, plus n² times the energy of the self-equilibrated stresses that the
/// anticlastic strain adds. Their stress function solves ∇²ψ = 2 y/I with ψ = 0 on the boundary
/// (Timoshenko & Goodier 1970, §124), here by its sine series across the width.
fn rectangle_shear_ratio(width: f64, depth: f64, poisson: f64) -> f64 {
    let (a, b) = (0.5 * width, 0.5 * depth);
    let inertia = width * depth.powi(3) / 12.0;
    let n = 0.5 * poisson / (1.0 + poisson);
    let energy: f64 = (1..400)
        .map(|m| {
            let l = f64::from(m) * std::f64::consts::PI / a;
            let f = 4.0 / (inertia * l);
            f * f / (l * l) * a * (2.0 * b - 2.0 * (l * b).tanh() / l)
        })
        .sum();
    1.2 + width * depth * n * n * energy
}

#[test]
fn rectangle_shear_areas_meet_the_exact_flexure() {
    for (w, h) in [(1.0, 1.0), (1.0, 4.0), (3.0, 1.0)] {
        let p = solve(&[rect(0.0, 0.0, w, h)], 0.05);
        for nu in [0.0, 0.3, 0.5] {
            let [y, z, yz] = p.fine.shear.ratios(nu);
            let (ey, ez) = (rectangle_shear_ratio(h, w, nu), rectangle_shear_ratio(w, h, nu));
            assert!(relative(y, ey) < 1e-3 && relative(z, ez) < 1e-3, "{w} × {h}, ν {nu}: {y} {z}, exact {ey} {ez}");
            assert!(yz.abs() < 1e-6, "{w} × {h}: coupling {yz}");
        }
        assert!(p.shear_change(0.3) < 1e-2);
        // The stress Poisson's ratio adds does no work on the one without it: both hold no load of their own.
        assert!([p.fine.shear.y, p.fine.shear.z].iter().all(|c| c[1].abs() < 1e-9 * c[0]), "{:?}", p.fine.shear);
    }
}

/// The strain energy of Love's flexure of a circle (Timoshenko & Goodier 1970, §122), integrated over
/// the disc: A / A_s = (7 + 14 ν + 8 ν²) / (6 (1 + ν)²) = 7/6 + 2 n²/3.
#[test]
fn circle_shear_area_meets_the_exact_flexure() {
    let sides = 128;
    let outline: Vec<[f64; 2]> = (0..sides)
        .map(|k| {
            let (s, c) = (std::f64::consts::TAU * f64::from(k) / f64::from(sides)).sin_cos();
            [c, s]
        })
        .collect();
    let p = solve(&[outline], 0.1);
    for nu in [0.0, 0.3, 0.5] {
        let [y, z, _] = p.fine.shear.ratios(nu);
        let exact = (7.0 + 14.0 * nu + 8.0 * nu * nu) / (6.0 * (1.0 + nu) * (1.0 + nu));
        assert!(relative(y, exact) < 2e-3 && relative(z, exact) < 2e-3, "ν {nu}: {y} {z}, exact {exact}");
    }
}

/// An I 100 wide and 200 high (web 6, flanges 10), a box 80 × 120 with walls of 5, and a channel 50 × 100 (web 6, flanges 10).
fn walled() -> [Vec<Vec<[f64; 2]>>; 3] {
    let half = [[50.0, -100.0], [50.0, -90.0], [3.0, -90.0], [3.0, 90.0], [50.0, 90.0], [50.0, 100.0]];
    let i = half.into_iter().chain(half.into_iter().map(|[y, z]| [-y, -z])).collect();
    let channel = vec![[0.0, 0.0], [50.0, 0.0], [50.0, 10.0], [6.0, 10.0], [6.0, 90.0], [50.0, 90.0], [50.0, 100.0], [0.0, 100.0]];
    [vec![i], vec![rect(0.0, 0.0, 80.0, 120.0), rect(5.0, 5.0, 75.0, 115.0)], vec![channel]]
}

fn stresses(loops: &[Vec<[f64; 2]>], size: f64) -> Solved {
    super::solve(loops, &opts(size)).unwrap_or_else(|e| panic!("{e}"))
}

/// The largest unit shear stresses of V_y, V_z and T away from the sharp corners against a separate solution: nine-node
/// rectangles on half-millimetre meshes, its stresses read inside each element and not averaged, the same zones left out.
#[test]
fn peaks_outside_the_corner_zones_meet_a_separate_solution() {
    let want = [[7.910e-4, 9.476e-4, 1.409e-4], [1.4658e-3, 1.0210e-3, 1.2808e-5], [1.666e-3, 1.9923e-3, 2.811e-4]];
    for ((outline, wall), want) in walled().iter().zip([6.0, 5.0, 6.0]).zip(want) {
        let s = stresses(outline, wall / 4.0);
        let got = s.field.with_poisson(0.3).unit_peaks();
        for (g, w) in got.into_iter().zip(want) {
            assert!(relative(g, w) < 0.03, "{got:?} vs {want:?}");
        }
        // The coarser mesh has one element between a corner and its zone's edge, so its stress there is too high.
        assert!(s.peak_change(0.3).iter().all(|c| *c < 0.15), "{:?}", s.peak_change(0.3));
        assert!(s.field.zones().iter().all(|z| relative(z.radius, 0.4 * wall) < 1e-9), "{:?}", s.field.zones());
    }
}

/// All six section forces together on sections without two axes of symmetry: an angle 60 × 100 with walls of 8, a channel and a
/// C with unequal flanges. The largest von Mises stress outside the zones, by the same separate solution on elements of a sixteenth
/// of the wall, which one of twice the size meets to 0.7 %. What is reported may be more, as a zone's nodes have their own normal
/// stress with the shear of its edge. The first forces of each put the peak beside a corner.
#[test]
fn combined_forces_on_asymmetric_sections_meet_a_separate_solution() {
    let [.., channel] = walled();
    let angle = vec![[0.0, 0.0], [60.0, 0.0], [60.0, 8.0], [8.0, 8.0], [8.0, 100.0], [0.0, 100.0]];
    let lopsided = vec![[0.0, 0.0], [70.0, 0.0], [70.0, 12.0], [8.0, 12.0], [8.0, 90.0], [30.0, 90.0], [30.0, 96.0], [0.0, 96.0]];
    // N, V_y, V_z, T, M_y, M_z and the largest stress.
    let cases = [
        (
            vec![angle],
            2.0,
            [
                ([150.0, 169.0, -295.0, -129.0, 4380.0, -133.0], 1.1798),
                ([742.0, 117.0, 9.79, -743.0, -12600.0, -1420.0], 1.3873),
                ([-223.0, -173.0, -288.0, 1730.0, 4320.0, -3230.0], 2.0380),
                ([-158.0, 180.0, 254.0, 1190.0, -3050.0, -84.9], 1.6525),
            ],
        ),
        (
            channel,
            1.5,
            [
                ([192.0, 314.0, 143.0, 795.0, -4810.0, -176.0], 1.6211),
                ([903.0, 213.0, 8.88, -880.0, -40800.0, -2660.0], 1.7343),
                ([-271.0, -315.0, -261.0, 2050.0, 14000.0, -6060.0], 2.1800),
                ([-193.0, 328.0, 230.0, 1410.0, -9850.0, -159.0], 2.1613),
            ],
        ),
        (
            vec![lopsided],
            1.5,
            [
                ([-744.0, 306.0, -258.0, -415.0, 7920.0, 11900.0], 1.3508),
                ([1000.0, 223.0, 10.5, -1070.0, -16800.0, -2910.0], 1.3148),
                ([-301.0, -329.0, -308.0, 2480.0, 5730.0, -6610.0], 1.8072),
                ([-214.0, 343.0, 272.0, 1710.0, -4040.0, -174.0], 1.6056),
            ],
        ),
    ];
    for (outline, size, mixtures) in cases {
        let solved = stresses(&outline, size).field.with_poisson(0.3);
        for (forces, want) in mixtures {
            let [most, _] = solved.equivalents(forces);
            assert!((0.98..1.06).contains(&(most.stress / want)), "{forces:?}: {most:?}, not {want}");
        }
    }
}

/// A bar 60 × 60 with a hole of 10 × 10 has its largest shear on the hole's sides, against the separate solution. Zones as
/// wide as its 25 thick walls ask would hide it and leave 5.138·10⁻⁴.
#[test]
fn a_small_hole_keeps_its_own_peak() {
    let s = stresses(&[rect(-30.0, -30.0, 30.0, 30.0), rect(-5.0, -5.0, 5.0, 5.0)], 1.25);
    let [_, vz, t] = s.field.with_poisson(0.3).unit_peaks();
    assert!(relative(vz, 5.686e-4) < 0.03 && relative(t, 2.226e-5) < 0.03, "{vz} {t}");
}

/// The corner's own peak grows with every finer mesh; what is reported does not.
#[test]
fn a_finer_mesh_does_not_raise_the_reported_peak() {
    let [i, ..] = walled();
    let raw = |size: f64| {
        let both = on_both_meshes(&i, &opts(size)).unwrap();
        both.fine.nodes.iter().map(|n| libm::hypot(n.base[0][1], n.base[1][1])).fold(0.0, f64::max)
    };
    let (coarse, fine) = (raw(3.0), raw(1.0));
    assert!(fine > 1.15 * coarse, "{coarse} {fine}");
    let kept = |size: f64| stresses(&i, size).field.with_poisson(0.0).unit_peaks()[1];
    let (coarse, fine) = (kept(3.0), kept(1.0));
    assert!(relative(coarse, fine) < 0.01, "{coarse} {fine}");
}

/// The stresses of a unit force add up to it, and the torque of one through the shear centre about the centroid is its arm: the
/// flexure for ν = 0 and Trefftz's shear centre, from the warping function alone, agree, and Poisson's part adds no torque.
#[test]
fn unit_stresses_add_up_to_their_forces() {
    // Poisson's part, left as solved, has a torque in the triangle, which has no axis of symmetry.
    let triangle = vec![vec![[0.0, 0.0], [50.0, 0.0], [0.0, 100.0]]];
    for outline in walled().into_iter().chain([triangle]) {
        let both = on_both_meshes(&outline, &opts(2.0)).unwrap();
        let (c, centre) = (both.properties.geometric.centroid, both.properties.fine.shear_centre);
        let (ys, zs) = (centre[0] - c[0], centre[1] - c[1]);
        // The last of each six-node triangle's four is on its mid-side nodes, whose equal weights integrate a quadratic.
        let (mut sums, mut poisson) = ([[0.0; 3]; 3], [[0.0; 3]; 2]);
        for four in both.fine.triangles.chunks(4) {
            let p = four[3].map(|v| both.fine.nodes[v as usize]);
            let side = |k: usize| [p[k].at[0] - p[0].at[0], p[k].at[1] - p[0].at[1]];
            let (a, b) = (side(1), side(2));
            let third = 4.0 * 0.5 * (a[0] * b[1] - a[1] * b[0]) / 3.0;
            for n in p {
                for (f, sum) in sums.iter_mut().enumerate() {
                    let (y, z) = (n.base[0][f], n.base[1][f]);
                    for (s, v) in sum.iter_mut().zip([y, z, n.at[0] * z - n.at[1] * y]) {
                        *s += third * v;
                    }
                }
                for (f, sum) in poisson.iter_mut().enumerate() {
                    let (y, z) = (n.anticlastic[0][f], n.anticlastic[1][f]);
                    for (s, v) in sum.iter_mut().zip([y, z, n.at[0] * z - n.at[1] * y]) {
                        *s += third * v;
                    }
                }
            }
        }
        for (sum, want) in sums.iter().zip([[1.0, 0.0, -zs], [0.0, 1.0, ys], [0.0, 0.0, 1.0]]) {
            assert!((sum[0] - want[0]).abs() < 2e-3 && (sum[1] - want[1]).abs() < 2e-3, "{sums:?}");
            assert!((sum[2] - want[2]).abs() < 2e-3 * (1.0 + want[2].abs()), "{sums:?}, shear centre {ys} {zs}");
        }
        let reach = both.properties.geometric.area.sqrt();
        assert!(poisson.iter().all(|[y, z, t]| y.abs() < 1e-2 && z.abs() < 1e-2 && t.abs() < 1e-2 * reach), "{poisson:?}");
    }
}

/// Closed forms of solid sections: a circle's shear at its centre and at the ends of the diameter across the force,
/// (3 + 2ν)/(2 (1 + ν)) and (1 + 2ν)/(1 + ν) of V/A (Timoshenko & Goodier 1970, §122), its torsion 2 T/(π R³), and an
/// equilateral triangle's at the middle of its sides, 20 T/a³ (§110). The circle is a regular polygon of n sides, whose stress
/// along the boundary is 2^(2/n) of the circle's at the middle of a side: the slope of the conformal map of the circle to the
/// polygon, ∫ (1 + ζⁿ)^(−2/n) dζ, is 2^(−2/n) there.
#[test]
fn solid_sections_have_their_closed_form_stresses() {
    let sides = 128;
    let circle: Vec<[f64; 2]> = (0..sides)
        .map(|k| {
            let (s, c) = (std::f64::consts::TAU * (f64::from(k) + 0.5) / f64::from(sides)).sin_cos();
            [c, s]
        })
        .collect();
    let (flat, side) = (2f64.powf(2.0 / f64::from(sides)), (std::f64::consts::PI / f64::from(sides)).cos());
    let s = stresses(&[circle], 0.08);
    assert!(s.field.zones().is_empty());
    for nu in [0.0, 0.3, 0.5] {
        let at = s.field.with_poisson(nu);
        let force = [0.0, 0.0, std::f64::consts::PI, 0.0, 0.0, 0.0];
        let (centre, end) = (at.shear(force, [0.0, 0.0]), at.shear(force, [side, 0.0]));
        assert!(relative(centre[1], (3.0 + 2.0 * nu) / (2.0 * (1.0 + nu))) < 5e-3, "ν {nu}: {centre:?}");
        assert!(relative(end[1], flat * (1.0 + 2.0 * nu) / (1.0 + nu)) < 5e-3, "ν {nu}: {end:?}");
        let peak = at.unit_peaks()[2];
        assert!(relative(peak, flat * std::f64::consts::FRAC_2_PI) < 5e-3, "{peak}");
    }
    let a = 30.0;
    let s = stresses(&[vec![[0.0, 0.0], [a, 0.0], [0.5 * a, 0.5 * 3f64.sqrt() * a]]], 1.0);
    assert!(relative(s.field.with_poisson(0.3).unit_peaks()[2], 20.0 / a.powi(3)) < 5e-3);
}

/// The built-in profiles' formulas (`fieldcraft_fem::beam_stress`) against the same shapes solved: the normal stress is one, the
/// largest shear of each force is within the formulas' own bounds of 3 % below and 8 % above, and its direction at points away from
/// the corners is the same, so both read forces and axes alike.
#[test]
fn outlines_of_the_built_in_profiles_have_their_formulas_stress() {
    use fieldcraft_fem::beam_stress::Fibres;

    let [i, tube, _] = walled();
    let cases = [
        (BeamProfile::Rectangle { width: 60.0, height: 90.0 }, vec![rect(0.0, 0.0, 60.0, 90.0)], 5.0, [[20.0, 30.0], [-30.0, 10.0]]),
        (BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 }, i, 1.5, [[2.0, 40.0], [30.0, 99.0]]),
        (BeamProfile::Box { width: 80.0, height: 120.0, thickness: 5.0 }, tube, 1.25, [[-39.0, 30.0], [20.0, 59.0]]),
    ];
    for (profile, outline, size, points) in cases {
        let solved = stresses(&outline, size).field.with_poisson(0.3);
        let formulas = Fibres::new(&profile, 0.3).unwrap();
        for force in 1..4 {
            let mut forces = [0.0; 6];
            forces[force] = 1.0;
            let (got, want) = (solved.equivalents(forces)[0].stress, formulas.worst(forces).stress);
            assert!((0.97..1.08).contains(&(want / got)), "{profile:?}, force {force}: {got} solved, {want}");
            for at in points {
                let (got, by) = (solved.shear(forces, at), formulas.shear(forces, at[0], at[1]));
                let off = libm::hypot(got[0] - by[0], got[1] - by[1]) * 3f64.sqrt();
                assert!(off < 0.05 * want, "{profile:?}, force {force} at {at:?}: {got:?} solved, {by:?}");
            }
        }
        let bending = [1e3, 0.0, 0.0, 0.0, 2e5, -3e5];
        for (got, want) in solved.extremes(bending).into_iter().zip(formulas.extremes(bending)) {
            assert!(relative(got.stress, want.stress) < 1e-9, "{profile:?}: {got:?} {want:?}");
        }
        // The share of an I's area in quarter circles of 0.4 of its web, three at each of its four corners.
        if matches!(profile, BeamProfile::I { .. }) {
            let share = 4.0 * 0.75 * std::f64::consts::PI * 2.4 * 2.4 / 3080.0;
            assert!(relative(solved.field().left_out(), share) < 0.35, "{} {share}", solved.field().left_out());
        }
    }
}
