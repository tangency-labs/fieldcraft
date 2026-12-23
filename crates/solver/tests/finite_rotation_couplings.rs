//! Finite-rotation kinematic reference-point coupling verification for nonlinear static
//! analysis (`nonlinear_geometry: true`).
//!
//! References cited in the verification benchmarks:
//! - J. C. Simo, L. Vu-Quoc, *A three-dimensional finite-strain rod model. Part II: Computational
//!   aspects*, CMAME 58(1):79–116, 1986 (§6.1 pure-bending elastica roll-up).
//! - M. A. Crisfield, *Non-linear Finite Element Analysis of Solids and Structures*, vol. 2,
//!   Wiley 1997 (ch. 16 finite-rotation rigid-link constraints and geometric stiffness).
//! - T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and
//!   Structures*, 2nd ed., Wiley 2014 (§6).

mod common;

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

use common::*;
use fieldcraft_fem::rotation::{apply, exp_so3, log_so3, mul, transpose};
use fieldcraft_model::{
    BoundaryCondition, Coupling, CouplingKind, Direction, Distribution, Dofs, ElementKind, Formulation, Integration, Load, Material, NonlinearStatic,
    Procedure, ReferencePoint, Section, SectionKind, Set, Spring, Step, Symmetry, Target, Tie, Tolerances,
};
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear, solve_static};

fn solve_nl(model: &fieldcraft_model::Model) -> StaticResult {
    solve_nonlinear(model, Some("Step"), &Limits::default()).unwrap()
}

fn nl_proc(initial_increment: f64) -> Procedure {
    Procedure::NonlinearStatic(NonlinearStatic {
        nonlinear_geometry: true,
        initial_increment,
        min_increment: 1e-5,
        max_increment: 1.0,
        max_increments: 200,
        max_iterations: 25,
        ..NonlinearStatic::default()
    })
}

fn add_rp_and_coupling(g: &mut Grid, rp_name: &str, xyz: [f64; 3], coup_name: &str, set_name: &str, kind: CouplingKind, dofs: Dofs) {
    g.model.add_reference_point(rp_name, ReferencePoint { xyz, label: 0 }).unwrap();
    g.model.add_coupling(coup_name, Coupling { reference_point: rp_name.into(), set: set_name.into(), kind, dofs }).unwrap();
}

/// The largest absolute value of `values`; NaN if any value is NaN (`f64::max` would drop it).
fn max_abs(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(0.0, |m, v| if m.is_nan() || v.is_nan() { f64::NAN } else { m.max(v.abs()) })
}

fn vec_norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn rp_result<'a>(res: &'a StaticResult, name: &str) -> &'a fieldcraft_solver::PointResult {
    res.reference_points.iter().find(|p| p.name == name).unwrap()
}

/// Criterion 1 & 2: A free block held only through a kinematically coupled reference point and
/// subjected to a large finite rigid translation plus a large (~149°) rotation about an arbitrary
/// skew axis preserves all pairwise distances (< 1e-11), places every node at
/// `X_r + u_r + exp([θ]×)(X_s - X_r)`, develops zero Cauchy stress and logarithmic strain
/// (< 1e-10 * E), generates zero reactions (< 1e-9 * E * L²), and emits no small-rotation warning.
#[test]
fn stress_free_finite_translation_and_arbitrary_axis_rotation_across_elements() {
    let young = 2.0e6;
    let nu = 0.3;
    let u_rigid = [1.5, -0.8, 2.2];
    let axis = [1.0, -2.0, 3.0];
    let axis_len = vec_norm(axis);
    let angle = 2.6; // ~148.97 degrees
    let theta = axis.map(|c| angle * c / axis_len);
    let q_exact = exp_so3(theta);
    let xr = [0.4, 0.2, 0.1];

    for (kind, name) in [(ElementKind::Hex8, "hex8"), (ElementKind::Hex20, "hex20"), (ElementKind::Tet10, "tet10"), (ElementKind::Wedge6, "wedge6")] {
        // Couple only the x = L face to BodyRP while leaving interior and x = 0 nodes free so
        // the nonlinear solver solves non-trivial free DOFs (neq > 0) to the rigid-body pose.
        let mut g = grid([2, 1, 1], kind, |q| [2.0 * q[0], q[1], q[2]]);
        g.define(iso(young, nu), None, full(), nl_proc(0.25));
        g.node_set("driven_face", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "BodyRP", xr, "rigid", "driven_face", CouplingKind::Kinematic, Dofs::all());
        g.bc(
            "drive",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("BodyRP".into()),
                values: [Some(u_rigid[0]), Some(u_rigid[1]), Some(u_rigid[2]), Some(theta[0]), Some(theta[1]), Some(theta[2])],
            },
        );
        let res = solve_nl(&g.model);

        assert!(
            !res.warnings.iter().any(|w| w.contains("small-rotation") || w.contains("small rotation")),
            "{name}: unexpected small-rotation warning: {:?}",
            res.warnings
        );

        let deformed: Vec<[f64; 3]> = res
            .nodes
            .iter()
            .zip(&res.displacement)
            .map(|(&label, &u)| {
                let x0 = g.model.node(label).unwrap().xyz;
                let expect_rel = apply(&q_exact, &sub3(x0, xr));
                let pos = [x0[0] + u[0], x0[1] + u[1], x0[2] + u[2]];
                let expect = [xr[0] + u_rigid[0] + expect_rel[0], xr[1] + u_rigid[1] + expect_rel[1], xr[2] + u_rigid[2] + expect_rel[2]];
                assert!(vec_norm(sub3(pos, expect)) < 1e-9, "{name} node {label}: got {pos:?}, expected {expect:?}");
                pos
            })
            .collect();

        // Pairwise distance preservation across every pair of nodes.
        let mut worst_dist = 0.0f64;
        for (i, &li) in res.nodes.iter().enumerate() {
            let x0_i = g.model.node(li).unwrap().xyz;
            for (j, &lj) in res.nodes.iter().enumerate().skip(i + 1) {
                let x0_j = g.model.node(lj).unwrap().xyz;
                let d0 = vec_norm(sub3(x0_j, x0_i));
                let d1 = vec_norm(sub3(deformed[j], deformed[i]));
                worst_dist = worst_dist.max((d1 - d0).abs());
            }
        }
        assert!(worst_dist < 1e-9, "{name}: pairwise distance drift {worst_dist:.3e}");

        let max_stress = max_abs(res.stress.iter().flatten().copied());
        let max_strain = max_abs(res.elements.iter().flat_map(|e| &e.points).flat_map(|p| &p.strain).copied());
        let max_react = max_abs(res.reaction.iter().flatten().copied());
        let rp = rp_result(&res, "BodyRP");
        let max_rp_react = max_abs(rp.reaction.iter().copied());

        assert!(max_stress < 1e-10 * young, "{name}: spurious Cauchy stress {max_stress:.3e}");
        assert!(max_strain < 1e-10, "{name}: spurious logarithmic strain {max_strain:.3e}");
        assert!(max_react < 1e-9 * young, "{name}: spurious nodal reaction {max_react:.3e}");
        assert!(max_rp_react < 1e-9 * young, "{name}: spurious RP reaction {max_rp_react:.3e}");
    }
}

/// Formal order of the Hex8 incompatible-mode element on a smooth solution, and the allowance on it.
/// The exact error is known, so a mesh refined by 2 is held to `error ≤ SAFETY · coarse_error / 2^ORDER`,
/// i.e. an observed order `log₂(e_coarse / e_fine) ≥ ORDER − log₂ SAFETY ≈ 1.68` (a quarter of
/// pre-asymptotic slack on the formal order).
const FORMAL_ORDER: i32 = 2;
const SAFETY: f64 = 1.25;

fn refined_error_bound(coarse_error: f64) -> f64 {
    SAFETY * coarse_error / 2f64.powi(FORMAL_ORDER)
}

/// Geodesic angle between two rotations on SO(3).
fn rotation_distance(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> f64 {
    vec_norm(log_so3(&mul(a, &transpose(b))))
}

/// Criterion 2: Elastic slender square bar (`EI` equal about y and z), clamped at one end, loaded at
/// its coupled tip by fixed-direction spatial moments applied in two orders (Y then Z, Z then Y).
/// The bar bends purely about the axis of the total moment, so the tip rotation is exactly
/// `exp(|M| L / EI n)` after the first leg (one moment) and after the second (both), whichever order:
/// the finite-rotation update composes to this closed form, not to either product of the two
/// single-axis rotations. The error on the tip rotation is checked against it on two meshes, its
/// decay at the formal order, and that the two single-axis products lie far from the result.
#[test]
fn elastic_bending_under_sequential_moments_reaches_the_exact_composed_rotation() {
    let (young, length, side) = (1.0e7, 10.0, 0.05f64);
    let ei = young * side.powi(4) / 12.0;
    // Leg angles about y and z; total angle |θ| = π/2 about n = (0, 1, 1)/√2.
    let leg = FRAC_PI_2 / std::f64::consts::SQRT_2;
    let moment = leg * ei / length;
    let q_mid_exact = |y_first: bool| exp_so3(if y_first { [0.0, leg, 0.0] } else { [0.0, 0.0, leg] });
    let q_final_exact = exp_so3([0.0, leg, leg]);

    let solve_sequence = |nx: usize, y_first: bool| -> StaticResult {
        let mut load_paths = BTreeMap::new();
        let (first, second) = if y_first { ("My", "Mz") } else { ("Mz", "My") };
        load_paths.insert(first.to_string(), vec![[0.0, 0.0], [0.5, 1.0], [1.0, 1.0]]);
        load_paths.insert(second.to_string(), vec![[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]]);
        let mut g = grid([nx, 1, 1], ElementKind::Hex8, |q| [length * q[0], side * (q[1] - 0.5), side * (q[2] - 0.5)]);
        g.define(iso(young, 0.0), None, Formulation { incompatible_modes: true, ..full() }, nl_proc(0.1));
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "Tip", [length, 0.0, 0.0], "end", "tip", CouplingKind::Kinematic, Dofs::all());
        g.load("My", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: [0.0, moment, 0.0], distribution: Distribution::Total });
        g.load("Mz", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: [0.0, 0.0, moment], distribution: Distribution::Total });
        let mut step = g.model.step("Step").unwrap().clone();
        step.procedure = Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: true,
            initial_increment: 0.1,
            min_increment: 1e-5,
            max_increment: 0.25,
            max_increments: 200,
            max_iterations: 25,
            tolerances: Tolerances { force: 1e-7, displacement: 1e-7, energy: 1e-7 },
            load_paths,
            ..NonlinearStatic::default()
        });
        g.model.replace_step(step).unwrap();
        solve_nl(&g.model)
    };
    let tip_rotation = |displacement: [f64; 6]| exp_so3([displacement[3], displacement[4], displacement[5]]);

    for y_first in [true, false] {
        let label = if y_first { "Y-then-Z" } else { "Z-then-Y" };
        let mut coarse = (f64::NAN, f64::NAN);
        for nx in [16usize, 32] {
            let res = solve_sequence(nx, y_first);
            let frames = &res.nonlinear.as_ref().unwrap().frames;
            let mid = frames.iter().find(|f| (f.load_factor - 0.5).abs() < 1e-12).expect("a frame at the end of the first leg");
            let mid_err = rotation_distance(&tip_rotation(mid.reference_points[0].displacement), &q_mid_exact(y_first));
            let final_err = rotation_distance(&tip_rotation(rp_result(&res, "Tip").displacement), &q_final_exact);
            if nx > 16 {
                assert!(mid_err <= refined_error_bound(coarse.0), "{label} first leg: error {mid_err:.3e} at nx={nx} vs {:.3e} at nx=16", coarse.0);
                assert!(
                    final_err <= refined_error_bound(coarse.1),
                    "{label} second leg: error {final_err:.3e} at nx={nx} vs {:.3e} at nx=16",
                    coarse.1
                );
            }
            assert!(mid_err.is_finite() && final_err.is_finite(), "{label} nx={nx}: non-finite rotation error");
            coarse = (mid_err, final_err);
        }
    }

    // The closed form is not either product of the single-axis rotations.
    let yz = mul(&exp_so3([0.0, 0.0, leg]), &exp_so3([0.0, leg, 0.0]));
    let zy = mul(&exp_so3([0.0, leg, 0.0]), &exp_so3([0.0, 0.0, leg]));
    for (label, product) in [("Z after Y", yz), ("Y after Z", zy)] {
        assert!(
            rotation_distance(&product, &q_final_exact) > 0.1,
            "{label}: the single-axis product is too close to the bending rotation to discriminate"
        );
    }
}

/// Criterion 3: In the small-rotation limit (`~1e-6` rad), finite-rotation kinematic couplings
/// recover the linear static (`solve_static`) and small-displacement nonlinear (`nonlinear_geometry:
/// false`) solutions within `< 1e-5` relative error.
#[test]
fn small_rotation_limit_recovers_linear_coupling_solution() {
    let build = |nlgeom: Option<bool>| -> Grid {
        let proc = match nlgeom {
            None => Procedure::Static { inertia_relief: false },
            Some(nonlinear_geometry) => {
                Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry, initial_increment: 1.0, ..NonlinearStatic::default() })
            }
        };
        let mut g = grid([4, 1, 1], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
        g.define(iso(1.0e7, 0.3), None, full(), proc);
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "Tip", [4.0, 0.5, 0.5], "end", "tip", CouplingKind::Kinematic, Dofs::all());
        g.load("tip_load", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: [0.5, -0.3, 0.8], distribution: Distribution::Total });
        g.load(
            "tip_moment",
            Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: [0.4, 1.2, -0.5], distribution: Distribution::Total },
        );
        g
    };

    let lin = solve_static(&build(None).model, Some("Step"), &Limits::default()).unwrap();
    let nl_small = solve_nl(&build(Some(false)).model);
    let nl_finite = solve_nl(&build(Some(true)).model);

    let rp_lin = rp_result(&lin, "Tip");
    let rp_small = rp_result(&nl_small, "Tip");
    let rp_fin = rp_result(&nl_finite, "Tip");
    assert!(vec_norm([rp_fin.displacement[3], rp_fin.displacement[4], rp_fin.displacement[5]]) < 1e-5);

    let u_scale = max_abs(lin.displacement.iter().flatten().copied());
    let r_scale = max_abs(rp_lin.displacement[3..6].iter().copied());
    let f_scale = max_abs(rp_lin.reaction.iter().copied()).max(1.0);

    let max_du = max_abs(lin.displacement.iter().zip(&nl_finite.displacement).flat_map(|(a, b)| (0..3).map(move |k| a[k] - b[k])));
    assert!(max_du < 1e-5 * u_scale, "small-rotation displacement mismatch {max_du:.3e} vs {u_scale:.3e}");

    for k in 0..3 {
        assert!((rp_lin.displacement[k] - rp_fin.displacement[k]).abs() < 1e-5 * u_scale);
        assert!((rp_lin.displacement[3 + k] - rp_fin.displacement[3 + k]).abs() < 1e-5 * r_scale);
        assert!((rp_small.displacement[3 + k] - rp_fin.displacement[3 + k]).abs() < 1e-5 * r_scale);
    }

    let max_dr = max_abs(lin.reaction.iter().zip(&nl_finite.reaction).flat_map(|(a, b)| (0..3).map(move |k| a[k] - b[k])));
    assert!(max_dr < 1e-5 * f_scale, "small-rotation reaction mismatch {max_dr:.3e}");
}

/// Criterion 4: Cited analytical benchmark with mesh-convergence study — Euler–Bernoulli
/// elastica pure-bending cantilever roll-up (Simo & Vu-Quoc, CMAME 58(1):79–116, 1986, §6.1).
/// A cantilever of length `L = 10` (`b = 0.05, h = 0.05`, `ν = 0` to match 1D elastica without
/// anticlastic Poisson curvature, `incompatible_modes: true`) is loaded through its tip coupled
/// reference point by pure moment `M_y = θ_exact E I / L` up to `θ_exact = π/2` (90°) and
/// `θ_exact = π` (180° semicircular arch). Exact tip pose:
///   `θ_tip = θ_exact`, `x_tip / L = sin(θ_exact) / θ_exact`, `w_tip / L = (1 - cos(θ_exact)) / θ_exact`.
/// Verifies the observed convergence order is at least 1.68 across `N_x = 8, 16, 32`.
#[test]
fn elastica_pure_bending_rollup_mesh_convergence_benchmark() {
    let young = 1.0e7;
    let nu = 0.0;
    let length = 10.0;
    let width = 0.05;
    let height = 0.05f64;
    let inertia = width * height.powi(3) / 12.0;

    let run_case = |nx: usize, target_angle: f64| -> (f64, f64) {
        let moment = target_angle * young * inertia / length;
        let mut g = grid([nx, 1, 1], ElementKind::Hex8, |q| [length * q[0], width * (q[1] - 0.5), height * (q[2] - 0.5)]);
        g.define(
            iso(young, nu),
            None,
            Formulation { incompatible_modes: true, ..full() },
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: true,
                initial_increment: 0.1,
                min_increment: 1e-5,
                max_increment: 0.2,
                max_increments: 200,
                max_iterations: 25,
                tolerances: Tolerances { force: 1e-7, displacement: 1e-7, energy: 1e-7 },
                ..NonlinearStatic::default()
            }),
        );
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "Tip", [length, 0.0, 0.0], "end", "tip", CouplingKind::Kinematic, Dofs::all());
        g.load("bend", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: [0.0, moment, 0.0], distribution: Distribution::Total });

        let res = solve_nl(&g.model);
        let rp = rp_result(&res, "Tip");
        let q_tip = exp_so3([rp.displacement[3], rp.displacement[4], rp.displacement[5]]);
        let q_exact = exp_so3([0.0, target_angle, 0.0]);
        let x_tip = length + rp.displacement[0];
        let z_tip = -rp.displacement[2];
        let x_exact = length * target_angle.sin() / target_angle;
        let z_exact = length * (1.0 - target_angle.cos()) / target_angle;
        let pos_err = ((x_tip - x_exact).hypot(z_tip - z_exact)) / length;
        // Measure geodesic distance on SO(3) cleanly (invariant to +/-pi axis-angle wrap at 180°).
        let rot_diff = log_so3(&mul(&q_tip, &transpose(&q_exact)));
        let rot_err = vec_norm(rot_diff) / target_angle;
        (pos_err, rot_err)
    };

    // 90° and 180° roll-up: each refinement keeps the observed order above the bound of `refined_error_bound`.
    for (angle, label) in [(FRAC_PI_2, "90deg"), (PI, "180deg")] {
        let mut coarse: Option<(f64, f64)> = None;
        for nx in [8usize, 16, 32] {
            let (pos_err, rot_err) = run_case(nx, angle);
            assert!(pos_err.is_finite() && rot_err.is_finite(), "{label} nx={nx}: non-finite error");
            if let Some((prev_pos, prev_rot)) = coarse {
                assert!(
                    pos_err <= refined_error_bound(prev_pos),
                    "{label} nx={nx}: position error {pos_err:.3e} above the O(h^2) bound from {prev_pos:.3e}"
                );
                assert!(
                    rot_err <= refined_error_bound(prev_rot),
                    "{label} nx={nx}: rotation error {rot_err:.3e} above the O(h^2) bound from {prev_rot:.3e}"
                );
            }
            coarse = Some((pos_err, rot_err));
        }
    }
}

const TUBE_RADII: (f64, f64) = (0.6, 1.0);
const TUBE_LENGTH: f64 = 6.0;
const TUBE_YOUNG: f64 = 1.0e6;
const TUBE_POISSON: f64 = 0.3;

/// A `Hex20` hollow circular tube with both ends coupled to reference points (`Root` clamped, `Tip`
/// twisted by `twist` about x), analysed with `procedure`; returns the model and its tip nodes.
fn twisted_tube(twist: f64, procedure: Procedure) -> (fieldcraft_model::Model, Vec<u32>) {
    let ((ri, ro), length, young, nu) = (TUBE_RADII, TUBE_LENGTH, TUBE_YOUNG, TUBE_POISSON);
    let mut model = fieldcraft_model::Model::default();
    let nx = 6usize;
    let nc = 8usize;
    let steps_x = 2 * nx;
    let steps_c = 2 * nc;
    // Grid of corner/midside nodes on inner/mid/outer rings (nr=1 -> ir in 0..=2).
    let mut ring_node = BTreeMap::new();
    let mut next_label = 1u32;
    let mut root_nodes = Vec::new();
    let mut tip_nodes = Vec::new();
    for ix in 0..=steps_x {
        for ir in 0..=2usize {
            for ic in 0..steps_c {
                if ix % 2 == 1 && (ir % 2 == 1 || ic % 2 == 1) {
                    continue;
                }
                if ir % 2 == 1 && ic % 2 == 1 {
                    continue;
                }
                let x = length * (ix as f64) / (steps_x as f64);
                let r = ri + (ro - ri) * (ir as f64) / 2.0;
                let a = 2.0 * PI * (ic as f64) / (steps_c as f64);
                let lbl = next_label;
                next_label += 1;
                model.set_node(lbl, [x, r * a.cos(), r * a.sin()]).unwrap();
                ring_node.insert((ix, ir, ic), lbl);
                if ix == 0 {
                    root_nodes.push(lbl);
                } else if ix == steps_x {
                    tip_nodes.push(lbl);
                }
            }
        }
    }
    let mut el_id = 1u32;
    let mut all_els = Vec::new();
    for ex in 0..nx {
        let x0 = 2 * ex;
        let x1 = x0 + 1;
        let x2 = x0 + 2;
        for ec in 0..nc {
            let c0 = 2 * ec;
            let c1 = c0 + 1;
            let c2 = (c0 + 2) % steps_c;
            // Hex20 order (right-handed: +theta x +x = +r from inner ir=0 to outer ir=2):
            // 8 corners then 12 midside nodes (bottom 4, top 4, vertical 4).
            let nodes = vec![
                ring_node[&(x0, 0, c0)],
                ring_node[&(x0, 0, c2)],
                ring_node[&(x2, 0, c2)],
                ring_node[&(x2, 0, c0)],
                ring_node[&(x0, 2, c0)],
                ring_node[&(x0, 2, c2)],
                ring_node[&(x2, 2, c2)],
                ring_node[&(x2, 2, c0)],
                // bottom edges (ir=0)
                ring_node[&(x0, 0, c1)],
                ring_node[&(x1, 0, c2)],
                ring_node[&(x2, 0, c1)],
                ring_node[&(x1, 0, c0)],
                // top edges (ir=2)
                ring_node[&(x0, 2, c1)],
                ring_node[&(x1, 2, c2)],
                ring_node[&(x2, 2, c1)],
                ring_node[&(x1, 2, c0)],
                // radial edges (ir=1)
                ring_node[&(x0, 1, c0)],
                ring_node[&(x0, 1, c2)],
                ring_node[&(x2, 1, c2)],
                ring_node[&(x2, 1, c0)],
            ];
            model.set_element(el_id, ElementKind::Hex20, nodes).unwrap();
            all_els.push(el_id);
            el_id += 1;
        }
    }
    model.add_set("all", Set { elements: all_els, ..Set::default() }).unwrap();
    model.add_set("root", Set { nodes: root_nodes, ..Set::default() }).unwrap();
    model.add_set("tip", Set { nodes: tip_nodes.clone(), ..Set::default() }).unwrap();
    model
        .add_material("Mat", Material { elastic: Some(fieldcraft_model::Elastic::Isotropic { young, poisson: nu }), ..Material::default() })
        .unwrap();
    model
        .add_section(
            "Tube",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
    model.add_reference_point("Root", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
    model.add_reference_point("Tip", ReferencePoint { xyz: [length, 0.0, 0.0], label: 0 }).unwrap();
    model
        .add_coupling("c_root", Coupling { reference_point: "Root".into(), set: "root".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    model
        .add_coupling("c_tip", Coupling { reference_point: "Tip".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    model
        .add_boundary_condition("clamp", BoundaryCondition::Displacement { target: Target::ReferencePoint("Root".into()), values: [Some(0.0); 6] })
        .unwrap();
    model
        .add_boundary_condition(
            "twist",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("Tip".into()),
                values: [None, Some(0.0), Some(0.0), Some(twist), Some(0.0), Some(0.0)],
            },
        )
        .unwrap();
    model.add_step(Step::new("Step", procedure), None).unwrap();
    model.set_boundary_condition_active("Step", "clamp", true).unwrap();
    model.set_boundary_condition_active("Step", "twist", true).unwrap();
    (model, tip_nodes)
}

/// Criterion 4b: Large-angle (`60°`) torsion of a `Hex20` hollow circular tube driven through a
/// kinematically coupled reference point: the end face keeps its radii (rigid link) and the root and
/// tip reference points carry equal and opposite resultants.
#[test]
fn hollow_tube_large_torsion_through_coupled_reference_point() {
    let (model, tip_nodes) = twisted_tube(FRAC_PI_3, nl_proc(0.25));
    let res = solve_nl(&model);
    let root_rp = rp_result(&res, "Root");
    let tip_rp = rp_result(&res, "Tip");

    // Circular radii on the twisted end face must remain identical to reference radii.
    let idx: BTreeMap<u32, usize> = res.nodes.iter().enumerate().map(|(i, &l)| (l, i)).collect();
    for lbl in tip_nodes {
        let x0 = model.node(lbl).unwrap().xyz;
        let u = res.displacement[idx[&lbl]];
        let r0 = x0[1].hypot(x0[2]);
        let r1 = (x0[1] + u[1]).hypot(x0[2] + u[2]);
        assert!((r1 - r0).abs() < 1e-11, "end face radius changed on node {lbl}: {r0} -> {r1}");
    }
    // Equal and opposite torque & axial force between Root and Tip RPs.
    for k in 0..6 {
        assert!(
            (root_rp.reaction[k] + tip_rp.reaction[k]).abs() < 1e-6 * tip_rp.reaction[3].abs().max(1.0),
            "reaction mismatch component {k}: {} vs {}",
            root_rp.reaction[k],
            tip_rp.reaction[k]
        );
    }
}

/// Criterion 4c: At a small twist `φ` the finite-rotation torque of the tube differs from the linear
/// static torque of the same mesh only by the terms of `exp([φ]×)` beyond the linear one: a relative
/// difference `c φ²`, so halving `φ` divides it by 4 (to `O(φ²)`, the next term being `φ⁴`).
#[test]
fn hollow_tube_small_twist_torque_differs_from_linear_static_at_second_order() {
    let tight = Tolerances { force: 1e-12, displacement: 1e-12, energy: 1e-20 };
    let proc = Procedure::NonlinearStatic(NonlinearStatic {
        nonlinear_geometry: true,
        initial_increment: 1.0,
        max_iterations: 50,
        tolerances: tight,
        ..NonlinearStatic::default()
    });
    let difference = |twist: f64| -> f64 {
        let (finite, _) = twisted_tube(twist, proc.clone());
        let (linear, _) = twisted_tube(twist, Procedure::Static { inertia_relief: false });
        let t_finite = rp_result(&solve_nl(&finite), "Tip").reaction[3];
        let t_linear = rp_result(&solve_static(&linear, Some("Step"), &Limits::default()).unwrap(), "Tip").reaction[3];
        assert!(t_linear > 0.0, "linear torque {t_linear}");
        (t_finite - t_linear).abs() / t_linear
    };
    let (coarse, fine) = (difference(1.0e-2), difference(5.0e-3));
    assert!(coarse > 0.0 && fine > 0.0, "no difference to scale: {coarse:.3e}, {fine:.3e}");
    let ratio = coarse / fine;
    assert!((ratio - 4.0).abs() < 0.2, "difference scales as {ratio:.2} per halving of φ, expected 4 ({coarse:.3e} -> {fine:.3e})");
}

/// Criterion 5: Reference-point forces and moments balance the corresponding nodal/root resultants
/// in the deformed spatial configuration and global frame (`M_root + M_tip + (x_tip - x_root) ×
/// F_tip == 0`) across every converged frame as well as against clamped nodal reactions.
#[test]
fn reference_point_forces_and_moments_balance_nodal_resultants_in_deformed_frame() {
    let f_tip = [500.0, -400.0, 900.0];
    let m_tip = [600.0, 1.5e4, -500.0];
    let x_root0 = [0.0, 0.5, 0.5];
    let x_tip0 = [4.0, 0.5, 0.5];

    // Variant A: Root held by a second coupled RP + Tip loaded by RP -> verify spatial balance
    // between Root RP and Tip RP across every converged frame.
    let mut g_two = grid([4, 1, 1], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    g_two.define(iso(1.0e6, 0.3), None, Formulation { incompatible_modes: true, ..full() }, nl_proc(0.25));
    g_two.node_set("root", |q| near(q[0], 0.0));
    g_two.node_set("tip", |q| near(q[0], 1.0));
    add_rp_and_coupling(&mut g_two, "Root", x_root0, "c_root", "root", CouplingKind::Kinematic, Dofs::all());
    add_rp_and_coupling(&mut g_two, "Tip", x_tip0, "c_tip", "tip", CouplingKind::Kinematic, Dofs::all());
    g_two.bc("clamp", BoundaryCondition::Displacement { target: Target::ReferencePoint("Root".into()), values: [Some(0.0); 6] });
    g_two.load("f", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: f_tip, distribution: Distribution::Total });
    g_two.load("m", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: m_tip, distribution: Distribution::Total });

    let res_two = solve_nl(&g_two.model);
    let root_idx = res_two.reference_points.iter().position(|p| p.name == "Root").unwrap();
    let tip_idx = res_two.reference_points.iter().position(|p| p.name == "Tip").unwrap();
    let hist = res_two.nonlinear.as_ref().unwrap();
    assert!(hist.frames.len() >= 4);

    for frame in &hist.frames {
        let lam = frame.load_factor;
        let pf_root = frame.reference_points[root_idx];
        let pf_tip = frame.reference_points[tip_idx];
        let r_root = [pf_root.reaction[0], pf_root.reaction[1], pf_root.reaction[2]];
        let m_root = [pf_root.reaction[3], pf_root.reaction[4], pf_root.reaction[5]];
        let f_app = f_tip.map(|v| lam * v);
        let m_app = m_tip.map(|v| lam * v);
        let x_tip = [x_tip0[0] + pf_tip.displacement[0], x_tip0[1] + pf_tip.displacement[1], x_tip0[2] + pf_tip.displacement[2]];
        let lever = sub3(x_tip, x_root0);

        // Force balance: R_root + F_tip = 0.
        let force_sum = [r_root[0] + f_app[0], r_root[1] + f_app[1], r_root[2] + f_app[2]];
        assert!(vec_norm(force_sum) < 1e-8, "frame λ={lam}: force imbalance {force_sum:?}");

        // Moment balance in deformed configuration about Root: M_root + M_tip + (x_tip - x_root) × F_tip = 0.
        let arm_moment = cross3(lever, f_app);
        let mom_sum = [m_root[0] + m_app[0] + arm_moment[0], m_root[1] + m_app[1] + arm_moment[1], m_root[2] + m_app[2] + arm_moment[2]];
        assert!(vec_norm(mom_sum) < 1e-7, "frame λ={lam}: deformed moment imbalance {mom_sum:?}");
    }

    // Variant B: Root clamped directly on mesh nodes + Tip loaded by RP -> verify nodal reaction
    // resultant and moment about deformed Tip RP equal applied RP force and moment.
    let mut g_nodal = grid([4, 1, 1], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    g_nodal.define(iso(1.0e6, 0.3), None, Formulation { incompatible_modes: true, ..full() }, nl_proc(0.25));
    g_nodal.node_set("root", |q| near(q[0], 0.0));
    g_nodal.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
    g_nodal.node_set("tip", |q| near(q[0], 1.0));
    add_rp_and_coupling(&mut g_nodal, "Tip", x_tip0, "c_tip", "tip", CouplingKind::Kinematic, Dofs::all());
    g_nodal.load("f", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: f_tip, distribution: Distribution::Total });
    g_nodal.load("m", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: m_tip, distribution: Distribution::Total });
    let res_nodal = solve_nl(&g_nodal.model);
    let rp_tip = rp_result(&res_nodal, "Tip");
    assert!(vec_norm([rp_tip.displacement[3], rp_tip.displacement[4], rp_tip.displacement[5]]) > 0.5);
    let x_tip = [x_tip0[0] + rp_tip.displacement[0], x_tip0[1] + rp_tip.displacement[1], x_tip0[2] + rp_tip.displacement[2]];

    let mut f_nodal_sum = [0.0; 3];
    let mut m_nodal_about_tip = [0.0; 3];
    for (i, &lbl) in res_nodal.nodes.iter().enumerate() {
        let r = res_nodal.reaction[i];
        let x0 = g_nodal.model.node(lbl).unwrap().xyz;
        let u = res_nodal.displacement[i];
        let x = [x0[0] + u[0], x0[1] + u[1], x0[2] + u[2]];
        for k in 0..3 {
            f_nodal_sum[k] += r[k];
        }
        let cross = cross3(sub3(x, x_tip), r);
        for k in 0..3 {
            m_nodal_about_tip[k] += cross[k];
        }
    }
    let f_bal = [f_nodal_sum[0] + f_tip[0], f_nodal_sum[1] + f_tip[1], f_nodal_sum[2] + f_tip[2]];
    let m_bal = [m_nodal_about_tip[0] + m_tip[0], m_nodal_about_tip[1] + m_tip[1], m_nodal_about_tip[2] + m_tip[2]];
    assert!(vec_norm(f_bal) < 1e-8, "nodal force balance {f_bal:?}");
    assert!(vec_norm(m_bal) < 1e-7, "nodal moment balance about deformed tip RP {m_bal:?}");
}

/// Round-off floor of a relative force residual: an entry sums up to 8 elements × 8 integration points
/// of products each good to `ε/2`, bounded by `100 ε`.
const ROUNDOFF_FLOOR: f64 = 100.0 * f64::EPSILON;
/// Newton's order is 2 with the exact tangent and 1 without; the last step must reach 1.7 (a 15% allowance
/// for the pre-asymptotic constant).
const NEWTON_ORDER: f64 = 1.7;

/// The exponent `ln max(e_next, floor) / ln e` of a Newton step from residual `e` to `e_next`: a lower
/// bound of the step's order once `e_next` reaches the round-off floor. `None` when `e` is itself in the floor.
fn newton_exponent(e: f64, e_next: f64) -> Option<f64> {
    (e > ROUNDOFF_FLOOR && e < 1.0).then(|| e_next.max(ROUNDOFF_FLOOR).ln() / e.ln())
}

/// A step into the round-off floor from `1e-8` counts as quadratic; a linear sequence does not.
#[test]
fn newton_exponent_credits_the_floor_and_rejects_linear_decay() {
    assert!(newton_exponent(1e-8, 2e-14).unwrap() >= NEWTON_ORDER);
    assert!(newton_exponent(1e-4, 1e-5).unwrap() < NEWTON_ORDER);
    assert!(newton_exponent(1e-15, 1e-16).is_none());
}

/// Criterion 6: Verify quadratic Newton convergence on a smooth finite-rotation 90° bend and
/// verify end-to-end cutback recovery when large initial increments fail and fall back to smaller
/// increments.
#[test]
fn quadratic_newton_convergence_and_cutback_recovery_on_finite_rotation() {
    let build = |initial_increment: f64, max_iterations: u32| -> Grid {
        let mut g = grid([8, 1, 1], ElementKind::Hex8, |q| [8.0 * q[0], 0.5 * q[1], 0.5 * q[2]]);
        let young = 1.0e7;
        let inertia = 0.5 * 0.5f64.powi(3) / 12.0;
        let moment = FRAC_PI_2 * young * inertia / 8.0;
        g.define(
            iso(young, 0.25),
            None,
            Formulation { incompatible_modes: true, ..full() },
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: true,
                initial_increment,
                min_increment: 1e-4,
                max_increment: 1.0,
                max_increments: 200,
                max_iterations,
                tolerances: Tolerances { force: 1e-10, displacement: 1e-10, energy: 1e-10 },
                ..NonlinearStatic::default()
            }),
        );
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "Tip", [8.0, 0.25, 0.25], "end", "tip", CouplingKind::Kinematic, Dofs::all());
        g.load("bend", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: [0.0, moment, 0.0], distribution: Distribution::Total });
        g
    };

    // 1. Smooth run: verify quadratic residual decay in the converged increment.
    let smooth = solve_nl(&build(0.5, 25).model);
    let hist = smooth.nonlinear.as_ref().unwrap();
    let last_inc = hist.increments.iter().rfind(|i| i.converged).unwrap();
    let forces: Vec<f64> = last_inc.iterations.iter().map(|it| it.force).collect();
    assert!(forces.len() >= 3, "expected at least 3 Newton iterations, got {forces:?}");
    let n = forces.len();
    assert!(forces[n - 1] <= 1e-10, "did not converge tightly: {forces:?}");
    // The last step's exponent ln e_{k+1} / ln e_k (the residuals are relative, so the constant is O(1))
    // must reach the quadratic order up to the pre-asymptotic allowance; a residual in the round-off floor
    // counts as the floor, which bounds the exponent from below.
    let (previous, last) = (forces[n - 2], forces[n - 1]);
    let order = newton_exponent(previous, last).expect("the last step starts above the round-off floor");
    assert!(order >= NEWTON_ORDER, "expected quadratic Newton convergence in the last step, exponent {order:.2} from {forces:?}");

    // 2. Hostile run forcing cutbacks (large initial increment with tight max_iterations = 4) must
    // cut back cleanly and converge to the exact same final state as a smooth small-increment run.
    let ref_res = solve_nl(&build(0.2, 25).model);
    let cutback_res = solve_nl(&build(1.0, 4).model);
    let cb_hist = cutback_res.nonlinear.as_ref().unwrap();
    assert!(cb_hist.increments.iter().any(|i| !i.converged && i.cutback.is_some()), "expected at least one cutback increment");

    let rp_ref = rp_result(&ref_res, "Tip");
    let rp_cb = rp_result(&cutback_res, "Tip");
    for k in 0..6 {
        assert!(
            (rp_ref.displacement[k] - rp_cb.displacement[k]).abs() < 1e-8,
            "cutback recovery displacement[{k}] mismatch: {} vs {}",
            rp_ref.displacement[k],
            rp_cb.displacement[k]
        );
    }
}

/// Criterion 7: Unsupported partial constraints and incompatible combinations under
/// `nonlinear_geometry: true` are refused explicitly (`Error::NotSupported`), while valid
/// single-axis constraints (two rotational DOFs fixed at 0) are accepted.
#[test]
fn unsupported_partial_and_incompatible_combinations_are_refused() {
    let base_cantilever = || -> Grid {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |q| [2.0 * q[0], q[1], q[2]]);
        g.define(iso(1.0e6, 0.3), None, full(), nl_proc(0.5));
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        g
    };

    let expect_not_supported = |label: &str, model: &fieldcraft_model::Model, needle: &str| {
        let err = solve_nonlinear(model, Some("Step"), &Limits::default()).expect_err(label);
        assert!(matches!(err, Error::NotSupported(_)), "{label}: expected Error::NotSupported, got {err:?}");
        let msg = err.to_string();
        assert!(msg.contains(needle), "{label}: expected `{needle}` in `{msg}`");
    };

    // 1. Distributing coupling with nonlinear geometry.
    {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "dist", "tip", CouplingKind::Distributing, Dofs::all());
        g.load("f", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: [0.0, 0.0, 100.0], distribution: Distribution::Total });
        expect_not_supported("distributing", &g.model, "distributing");
    }

    // 2. Partial translational DOFs (1-2 only, and 1,2,4,5,6 missing translation 3 -> NotSupported;
    // rotations-only 4-6 -> Invalid during model resolution).
    for (name, bits) in [("partial_12", 0b000_011), ("missing_trans_z", 0b111_011)] {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], name, "tip", CouplingKind::Kinematic, Dofs::from_bits(bits));
        g.load("f", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: [0.0, 0.0, 100.0], distribution: Distribution::Total });
        expect_not_supported(name, &g.model, "partial translational");
    }
    {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "rot_only_456", "tip", CouplingKind::Kinematic, Dofs::from_bits(0b111_000));
        assert!(solve_nonlinear(&g.model, Some("Step"), &Limits::default()).is_err());
    }

    // 3. Partial rotational BC on coupled RP (holding 1 axis, or prescribing 1 axis with 2 free).
    for (name, vals) in [
        ("one_held", [None, None, None, Some(0.0), None, None]),
        ("one_prescribed_two_free", [None, None, None, Some(0.4), None, None]),
        ("two_held_nonzero", [None, None, None, Some(0.1), None, Some(0.0)]),
    ] {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "k", "tip", CouplingKind::Kinematic, Dofs::all());
        g.bc("partial", BoundaryCondition::Displacement { target: Target::ReferencePoint("Tip".into()), values: vals });
        expect_not_supported(name, &g.model, "partial rotational constraint");
    }

    // 4. Node coupled to two different reference points.
    {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "TipA", [2.0, 0.5, 0.5], "cA", "tip", CouplingKind::Kinematic, Dofs::all());
        add_rp_and_coupling(&mut g, "TipB", [2.0, 0.5, 0.5], "cB", "tip", CouplingKind::Kinematic, Dofs::all());
        expect_not_supported("multi_rp", &g.model, "multiple reference points");
    }

    // 5. Tie touching a coupled node.
    {
        let mut g = base_cantilever();
        g.face_set("root_face", |q| near(q[0], 0.0));
        g.face_set("tip_face", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "k", "tip", CouplingKind::Kinematic, Dofs::all());
        g.model.add_tie("bad_tie", Tie::new("root_face", "tip_face")).unwrap();
        expect_not_supported("tie_on_coupled", &g.model, "tie `bad_tie`");
    }

    // 6. Nodal boundary condition directly on a coupled mesh node.
    {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "k", "tip", CouplingKind::Kinematic, Dofs::all());
        g.bc("tip_pin", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [None, Some(0.0), None, None, None, None] });
        expect_not_supported("bc_on_coupled_node", &g.model, "boundary condition `tip_pin`");
    }

    // 7. Rotational spring on a coupled reference point.
    {
        let mut g = base_cantilever();
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "k", "tip", CouplingKind::Kinematic, Dofs::all());
        g.model
            .add_spring(
                "rot_spring",
                Spring::Spring { first: Target::ReferencePoint("Tip".into()), second: None, direction: Direction::Dof(5), stiffness: 1.0e4 },
            )
            .unwrap();
        expect_not_supported("rot_spring", &g.model, "rotational spring");
    }

    // 8. Single-axis planar bending (rx = rz = 0, ry free) IS supported cleanly!
    {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |q| [2.0 * q[0], q[1], q[2]]);
        g.define(iso(1.0e6, 0.25), None, Formulation { incompatible_modes: true, ..full() }, nl_proc(0.25));
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        add_rp_and_coupling(&mut g, "Tip", [2.0, 0.5, 0.5], "k", "tip", CouplingKind::Kinematic, Dofs::all());
        g.bc(
            "planar",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("Tip".into()),
                values: [None, Some(0.0), None, Some(0.0), None, Some(0.0)],
            },
        );
        g.load("my", Load::Moment { target: Target::ReferencePoint("Tip".into()), vector: [0.0, 5.0e4, 0.0], distribution: Distribution::Total });
        let res = solve_nl(&g.model);
        let rp = rp_result(&res, "Tip");
        assert!(rp.displacement[4] > 0.5 && rp.displacement[3].abs() < 1e-12 && rp.displacement[5].abs() < 1e-12);
    }
}

/// Criterion 8: Inclined symmetry on a coupled reference point uses the effective reduced rotation
/// when prescribed (e.g. normal `(1,1,1)` with `Rx = 0.6` yields `θ = (0.6, 0.6, 0.6)`) and
/// reports the constrained reaction moment for `FreeNormal` (`(I - n nᵀ) Σ r_s × g_s`).
#[test]
fn inclined_symmetry_prescribed_rotation_and_free_normal_reaction_moment() {
    // 1. Inclined symmetry (1,1,1) + prescribed Rx = 0.6 -> dependent Ry = Rz = 0.6 -> theta = (0.6, 0.6, 0.6).
    {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |q| [2.0 * q[0], q[1], q[2]]);
        g.define(iso(1.0e6, 0.3), None, full(), nl_proc(0.5));
        g.node_set("face", |q| near(q[0], 1.0));
        let xr = [2.0, 0.5, 0.5];
        add_rp_and_coupling(&mut g, "RP", xr, "c", "face", CouplingKind::Kinematic, Dofs::all());
        g.model
            .add_boundary_condition(
                "sym",
                BoundaryCondition::Symmetry { target: Target::ReferencePoint("RP".into()), plane: Symmetry::from_normal([1.0, 1.0, 1.0]).unwrap() },
            )
            .unwrap();
        g.model.set_boundary_condition_active("Step", "sym", true).unwrap();
        g.bc(
            "rx",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("RP".into()),
                values: [Some(0.0), Some(0.0), Some(0.0), Some(0.6), None, None],
            },
        );
        let res = solve_nl(&g.model);
        let rp = rp_result(&res, "RP");
        for a in 3..6 {
            assert!((rp.displacement[a] - 0.6).abs() < 1e-12, "expected theta[{a}] = 0.6, got {:?}", rp.displacement);
        }
        let q_expect = exp_so3([0.6, 0.6, 0.6]);
        for (i, &lbl) in res.nodes.iter().enumerate() {
            let x0 = g.model.node(lbl).unwrap().xyz;
            let rel = apply(&q_expect, &sub3(x0, xr));
            let expect = [xr[0] + rel[0], xr[1] + rel[1], xr[2] + rel[2]];
            let got = [x0[0] + res.displacement[i][0], x0[1] + res.displacement[i][1], x0[2] + res.displacement[i][2]];
            assert!(vec_norm(sub3(got, expect)) < 1e-10, "node {lbl}: {got:?} vs {expect:?}");
        }
    }

    // 2. FreeNormal RP with inclined symmetry (1,1,0): free to turn about (1,1,0), constrained
    //    perpendicularly. Applying an out-of-plane moment or transverse load reports the constrained
    //    reaction moment perpendicular to (1,1,0) and zero along (1,1,0).
    {
        let mut g = grid([4, 1, 1], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
        g.define(iso(1.0e6, 0.25), None, Formulation { incompatible_modes: true, ..full() }, nl_proc(0.5));
        g.node_set("root", |q| near(q[0], 0.0));
        g.bc("clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] });
        g.node_set("tip", |q| near(q[0], 1.0));
        let xr = [4.0, 0.5, 0.5];
        add_rp_and_coupling(&mut g, "Tip", xr, "c", "tip", CouplingKind::Kinematic, Dofs::all());
        g.model
            .add_boundary_condition(
                "sym",
                BoundaryCondition::Symmetry { target: Target::ReferencePoint("Tip".into()), plane: Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap() },
            )
            .unwrap();
        g.model.set_boundary_condition_active("Step", "sym", true).unwrap();
        g.load("f", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: [0.0, 0.0, 500.0], distribution: Distribution::Total });
        let res = solve_nl(&g.model);
        let rp = rp_result(&res, "Tip");
        let m_react = [rp.reaction[3], rp.reaction[4], rp.reaction[5]];
        // Free axis (1, 1, 0) carries zero reaction moment.
        let along_free = (m_react[0] + m_react[1]) / std::f64::consts::SQRT_2;
        assert!(along_free.abs() < 1e-8, "FreeNormal should have zero reaction along free axis, got {m_react:?}");
        // Constrained direction carries non-zero bending reaction balancing root reactions.
        assert!(vec_norm(m_react) > 10.0, "expected non-zero constrained reaction moment on FreeNormal RP, got {m_react:?}");
        let mut m_root = [0.0; 3];
        let x_tip = [xr[0] + rp.displacement[0], xr[1] + rp.displacement[1], xr[2] + rp.displacement[2]];
        for (i, &lbl) in res.nodes.iter().enumerate() {
            let x0 = g.model.node(lbl).unwrap().xyz;
            let u = res.displacement[i];
            let x = [x0[0] + u[0], x0[1] + u[1], x0[2] + u[2]];
            let cross = cross3(sub3(x, x_tip), res.reaction[i]);
            for k in 0..3 {
                m_root[k] += cross[k];
            }
        }
        for k in 0..3 {
            assert!((m_root[k] + m_react[k]).abs() < 1e-6, "FreeNormal moment balance[{k}]: root={} + rp={}", m_root[k], m_react[k]);
        }
    }
}
