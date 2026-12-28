//! Integration and verification tests for Craig–Bampton component mode synthesis (CMS)
//! (`fieldcraft_solver::cms`).
//!
//! Reference solutions:
//! - R. R. Craig & M. C. C. Bampton, *Coupling of Substructures for Dynamic Analyses*, 1968.
//! - R. J. Guyan, *Reduction of stiffness and mass matrices*, AIAA J. 3(2):380, 1965,
//!   DOI 10.2514/3.2874.
//! - S. Timoshenko, D. H. Young & W. Weaver, *Vibration Problems in Engineering*, 1974
//!   (clamped–free and clamped–clamped Euler–Bernoulli beam eigenvalues).
//! - R. D. Blevins, *Formulas for Natural Frequency and Mode Shape*, 1979.

use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, Contact, ContactSurfaces, Coupling, CouplingKind, Distribution, Dofs, Elastic, ElementKind,
    Formulation, Load, Material, Model, Procedure, ReferencePoint, Section, SectionKind, Set, Step, Target,
};
use fieldcraft_solver::eigen::symmetric_eigen;
use fieldcraft_solver::{BoundaryKind, CmsInput, DofAxis, Error, FrequencyOptions, Limits, MassKind, solve_cms, solve_frequency, solve_static};

/// Bisection root of a continuous monotonic function on `[lo, hi]`.
fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let mut f_lo = f(lo);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        let f_mid = f(mid);
        if f_lo * f_mid <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
            f_lo = f_mid;
        }
    }
    0.5 * (lo + hi)
}

/// Exact Euler–Bernoulli beam natural frequencies `(clamped-free[0..4], clamped-clamped[0..4])`
/// in Hz (Timoshenko, Young & Weaver 1974; Blevins 1979).
fn euler_bernoulli_frequencies(young: f64, inertia: f64, density: f64, area: f64, length: f64) -> ([f64; 4], [f64; 4]) {
    let c = (young * inertia / (density * area)).sqrt() / (2.0 * std::f64::consts::PI * length * length);
    let cf_brackets = [(1.5, 2.0), (4.5, 5.0), (7.5, 8.2), (10.5, 11.5)];
    let cc_brackets = [(4.5, 5.0), (7.5, 8.2), (10.5, 11.5), (13.5, 14.5)];
    let cf = cf_brackets.map(|(a, b)| {
        let bl = bisect(|x| libm::cos(x) * libm::cosh(x) + 1.0, a, b);
        bl * bl * c
    });
    let cc = cc_brackets.map(|(a, b)| {
        let bl = bisect(|x| libm::cos(x) * libm::cosh(x) - 1.0, a, b);
        bl * bl * c
    });
    (cf, cc)
}

/// Build an Euler–Bernoulli beam along `+X` from `x0` to `x0 + length`, discretized into `elems`
/// two-node `beam2` elements constrained to planar XY bending (`Uy`, `Rz` free).
fn planar_eb_beam(x0: f64, length: f64, elems: usize, width: f64, height: f64, young: f64, density: f64, clamp_left: bool) -> Model {
    let mut model = Model::default();
    let n_nodes = elems + 1;
    let mut all_nodes = Vec::with_capacity(n_nodes);
    let mut all_elems = Vec::with_capacity(elems);
    for i in 0..n_nodes {
        let label = (i + 1) as u32;
        let x = x0 + length * (i as f64) / (elems as f64);
        model.set_node(label, [x, 0.0, 0.0]).unwrap();
        all_nodes.push(label);
    }
    for i in 0..elems {
        let e = (i + 1) as u32;
        model.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
        all_elems.push(e);
    }
    model.add_set("all_elems", Set { elements: all_elems, ..Set::default() }).unwrap();
    model.add_set("all_nodes", Set { nodes: all_nodes, ..Set::default() }).unwrap();
    model.add_set("left", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_set("right", Set { nodes: vec![n_nodes as u32], ..Set::default() }).unwrap();
    model.add_set("mid", Set { nodes: vec![(elems / 2 + 1) as u32], ..Set::default() }).unwrap();

    model
        .add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), density: Some(density), ..Material::default() })
        .unwrap();
    model
        .add_section(
            "beam",
            Section {
                set: "all_elems".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width, height }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
    model
        .add_boundary_condition(
            "xy_bending",
            BoundaryCondition::Displacement {
                target: Target::Set("all_nodes".into()),
                values: [Some(0.0), None, Some(0.0), Some(0.0), Some(0.0), None],
            },
        )
        .unwrap();
    if clamp_left {
        model.add_boundary_condition("clamp_left", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
    }
    model
}

/// Solve a small dense symmetric-definite generalized eigenproblem `K z = λ M z` for test assembly.
fn solve_dense_generalized(k: &[f64], m: &[f64], n: usize) -> Vec<f64> {
    let scale: Vec<f64> = (0..n).map(|j| 1.0 / m[j * n + j].sqrt()).collect();
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut s = 0.0;
        for p in 0..j {
            s += l[j * n + p] * l[j * n + p];
        }
        let diag = scale[j] * m[j * n + j] * scale[j] - s;
        assert!(diag > 1e-10, "singular test mass matrix at {j}: {diag}");
        l[j * n + j] = diag.sqrt();
        for i in j + 1..n {
            let mut off = 0.0;
            for p in 0..j {
                off += l[i * n + p] * l[j * n + p];
            }
            l[i * n + j] = (scale[i] * m[i * n + j] * scale[j] - off) / l[j * n + j];
        }
    }
    let mut ks = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            ks[i * n + j] = scale[i] * k[i * n + j] * scale[j];
        }
    }
    let mut y = vec![0.0; n * n];
    for c in 0..n {
        for r in 0..n {
            let mut s = ks[r * n + c];
            for p in 0..r {
                s -= l[r * n + p] * y[p * n + c];
            }
            y[r * n + c] = s / l[r * n + r];
        }
    }
    let mut c_mat = vec![0.0; n * n];
    for r in 0..n {
        for c in 0..n {
            let mut s = y[r * n + c];
            for p in 0..c {
                s -= l[c * n + p] * c_mat[r * n + p];
            }
            c_mat[r * n + c] = s / l[c * n + c];
        }
    }
    for i in 0..n {
        for j in i + 1..n {
            let avg = 0.5 * (c_mat[i * n + j] + c_mat[j * n + i]);
            c_mat[i * n + j] = avg;
            c_mat[j * n + i] = avg;
        }
    }
    symmetric_eigen(&c_mat, n).unwrap().0
}

#[test]
fn cantilever_beam_exact_condensation_modes_convergence_and_recovery() {
    let (length, width, height): (f64, f64, f64) = (10.0, 0.2, 0.2);
    let (young, density) = (2.1e11, 7850.0);
    let area = width * height;
    let inertia = width * height.powi(3) / 12.0;
    let ei = young * inertia;
    let m_per_len = density * area;

    let mut model = planar_eb_beam(0.0, length, 16, width, height, young, density, true);
    model
        .add_load("tip_shear", Load::Force { target: Target::Set("right".into()), vector: [0.0, 1000.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    model
        .add_load("mid_shear", Load::Force { target: Target::Set("mid".into()), vector: [0.0, 1000.0, 0.0], distribution: Distribution::Total })
        .unwrap();

    let mut freq_step = Step::new("Modes", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None });
    freq_step.boundary_conditions.insert("xy_bending".into());
    freq_step.boundary_conditions.insert("clamp_left".into());
    model.add_step(freq_step, None).unwrap();

    let mut static_mid = Step::new("StaticMid", Procedure::Static {});
    static_mid.boundary_conditions.insert("xy_bending".into());
    static_mid.boundary_conditions.insert("clamp_left".into());
    static_mid.loads.insert("mid_shear".into());
    model.add_step(static_mid, None).unwrap();

    let full_freq = solve_frequency(&model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let full_static_mid = solve_static(&model, Some("StaticMid"), &Limits::default()).unwrap();
    let (eb_cf, eb_cc) = euler_bernoulli_frequencies(young, inertia, density, area, length);

    let res = solve_cms(
        &model,
        &CmsInput {
            boundary: vec![Target::Set("right".into())],
            boundary_dofs: None,
            modes: 4,
            max_hz: None,
            step: None,
            boundary_conditions: vec!["xy_bending".into(), "clamp_left".into()],
            loads: vec!["tip_shear".into()],
            mass: MassKind::Consistent,
            check_modes: 4,
        },
        &Limits::default(),
    )
    .unwrap();

    // Exact partition and canonical interface DOF ordering: node 17 Uy, Rz.
    assert_eq!(res.boundary_dofs.len(), 2);
    assert_eq!(res.boundary_dofs[0].owner, BoundaryKind::Node { label: 17 });
    assert_eq!(res.boundary_dofs[0].axis, DofAxis::Uy);
    assert_eq!(res.boundary_dofs[1].owner, BoundaryKind::Node { label: 17 });
    assert_eq!(res.boundary_dofs[1].axis, DofAxis::Rz);
    assert_eq!(res.interior_dofs, 30);
    assert_eq!(res.fixed_interface_modes.len(), 4);
    assert_eq!(res.reduced_dofs, 6);

    // Exact block structure and dimensionless diagnostics.
    assert!(res.diagnostics.stiffness_coupling_error < 1e-10, "{:?}", res.diagnostics);
    assert!(res.diagnostics.mass_orthogonality_error < 1e-11, "{:?}", res.diagnostics);
    assert!(res.diagnostics.symmetry_error < 1e-11, "{:?}", res.diagnostics);

    let nr = res.reduced_dofs;
    // Exact K_bb^s = [12 EI / L^3, -6 EI / L^2; -6 EI / L^2, 4 EI / L].
    let k_expected = [[12.0 * ei / length.powi(3), -6.0 * ei / length.powi(2)], [-6.0 * ei / length.powi(2), 4.0 * ei / length]];
    for (a, k_row) in k_expected.iter().enumerate() {
        for (b, &exp) in k_row.iter().enumerate() {
            let got = res.k_reduced[a * nr + b];
            assert!((got - exp).abs() / exp.abs() < 1e-10, "K_bb^s[{a},{b}] = {got} vs {exp}");
        }
    }
    // Exact K_bm = 0 and M_mm = I.
    for a in 0..2 {
        for k in 0..4 {
            assert_eq!(res.k_reduced[a * nr + (2 + k)], 0.0);
            assert_eq!(res.k_reduced[(2 + k) * nr + a], 0.0);
        }
    }
    for j in 0..4 {
        for k in 0..4 {
            let exp_m = if j == k { 1.0 } else { 0.0 };
            assert_eq!(res.m_reduced[(2 + j) * nr + (2 + k)], exp_m);
        }
    }
    // Exact Guyan consistent mass M_bb^s = (rho A L / 420) * [156, -22 L; -22 L, 4 L^2].
    let m_factor = m_per_len * length / 420.0;
    let m_expected = [[m_factor * 156.0, -m_factor * 22.0 * length], [-m_factor * 22.0 * length, m_factor * 4.0 * length * length]];
    for (a, m_row) in m_expected.iter().enumerate() {
        for (b, &exp) in m_row.iter().enumerate() {
            let got = res.m_reduced[a * nr + b];
            assert!((got - exp).abs() / exp.abs() < 1e-10, "M_bb^s[{a},{b}] = {got} vs {exp}");
        }
    }

    // Fixed-interface frequencies vs analytical clamped-clamped Euler-Bernoulli.
    for (k, &exact_f) in eb_cc.iter().enumerate().take(4) {
        let rel = (res.fixed_interface_modes[k].frequency - exact_f).abs() / exact_f;
        assert!(rel < 1e-3, "fixed mode {}: got {} vs exact {} (rel {rel:.3e})", k + 1, res.fixed_interface_modes[k].frequency, exact_f);
    }
    // Reduced frequencies vs analytical clamped-free Euler-Bernoulli and full FE.
    for (k, &exact_cf) in eb_cf.iter().enumerate().take(4) {
        let f_r = res.reduced_modes[k].frequency;
        let rel_eb = (f_r - exact_cf).abs() / exact_cf;
        let rel_fe = (f_r - full_freq.modes[k].frequency).abs() / full_freq.modes[k].frequency;
        assert!(rel_eb < 2.5e-3, "reduced mode {} vs EB: {f_r} vs {exact_cf} (rel {rel_eb:.3e})", k + 1);
        assert!(rel_fe < 2.0e-3, "reduced mode {} vs full FE: {f_r} vs {} (rel {rel_fe:.3e})", k + 1, full_freq.modes[k].frequency);
        // Rayleigh-Ritz upper-bound property: reduced frequency >= full FE frequency (up to round-off).
        assert!(f_r >= full_freq.modes[k].frequency * (1.0 - 1e-10));
    }

    // Exact static tip recovery under boundary shear load F_y = 1000 N.
    let rec = res.static_recovery.as_ref().unwrap();
    let tip_w_exact = 1000.0 * length.powi(3) / (3.0 * ei);
    let tip_t_exact = 1000.0 * length.powi(2) / (2.0 * ei);
    assert_eq!(rec.max_displacement_node, Some(17));
    assert!((rec.max_displacement - tip_w_exact).abs() / tip_w_exact < 1e-10);
    assert!((rec.boundary_displacements[0] - tip_w_exact).abs() / tip_w_exact < 1e-10);
    assert!((rec.boundary_displacements[1] - tip_t_exact).abs() / tip_t_exact < 1e-10);
    assert!(rec.relative_residual < 1e-10, "boundary load residual {}", rec.relative_residual);

    // Monotonic Rayleigh-Ritz convergence from Guyan (n_m = 0) through full interior basis (n_m = 30).
    let mut prev_f2 = f64::INFINITY;
    for nm in [0usize, 1, 2, 4, 8, 30] {
        let r = solve_cms(
            &model,
            &CmsInput {
                boundary: vec![Target::Set("right".into())],
                boundary_dofs: None,
                modes: nm,
                max_hz: None,
                step: Some("Modes".into()),
                boundary_conditions: Vec::new(),
                loads: Vec::new(),
                mass: MassKind::Consistent,
                check_modes: 4.min(2 + nm),
            },
            &Limits::default(),
        )
        .unwrap();
        let f2 = r.reduced_modes[1].frequency;
        assert!(f2 <= prev_f2 * (1.0 + 1e-12), "mode 2 non-monotonic at nm={nm}: {f2} > {prev_f2}");
        prev_f2 = f2;
        if nm == 30 {
            for k in 0..4 {
                let rel = (r.reduced_modes[k].frequency - full_freq.modes[k].frequency).abs() / full_freq.modes[k].frequency;
                assert!(rel < 1e-9, "full interior basis nm=30 mode {}: rel={rel:.3e}", k + 1);
            }
        }
    }

    // Interior load static recovery converges to exact static solution at nm = n_i.
    let rec_guyan = solve_cms(
        &model,
        &CmsInput {
            boundary: vec![Target::Set("right".into())],
            boundary_dofs: None,
            modes: 0,
            max_hz: None,
            step: Some("StaticMid".into()),
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 0,
        },
        &Limits::default(),
    )
    .unwrap();
    let rec_full_basis = solve_cms(
        &model,
        &CmsInput {
            boundary: vec![Target::Set("right".into())],
            boundary_dofs: None,
            modes: 30,
            max_hz: None,
            step: Some("StaticMid".into()),
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 0,
        },
        &Limits::default(),
    )
    .unwrap();
    let g_rec = rec_guyan.static_recovery.unwrap();
    let f_rec = rec_full_basis.static_recovery.unwrap();
    assert!(g_rec.relative_residual > 1e-2, "Guyan misses interior bending load residual");
    assert!(f_rec.relative_residual < 1e-10, "full interior basis residual {}", f_rec.relative_residual);
    let tip_exact_mid = full_static_mid.displacement[16][1];
    assert!((f_rec.displacement[16][1] - tip_exact_mid).abs() / tip_exact_mid.abs() < 1e-10);
}

#[test]
fn two_substructure_craig_bampton_assembly_matches_monolithic_beam() {
    // Classic Craig & Bampton (1968) two-substructure coupling:
    // Substructure A spans [0, 5 m] (clamped at x=0, interface at x=5 m).
    // Substructure B spans [5 m, 10 m] (interface at x=5 m, free at x=10 m — free-free without interface!).
    let (length, width, height): (f64, f64, f64) = (10.0, 0.2, 0.2);
    let (young, density) = (2.1e11, 7850.0);
    let area = width * height;
    let inertia = width * height.powi(3) / 12.0;

    let sub_a = planar_eb_beam(0.0, 5.0, 8, width, height, young, density, true);
    let sub_b = planar_eb_beam(5.0, 5.0, 8, width, height, young, density, false);

    let nm = 4usize;
    let cms_a = solve_cms(
        &sub_a,
        &CmsInput {
            boundary: vec![Target::Set("right".into())],
            boundary_dofs: None,
            modes: nm,
            max_hz: None,
            step: None,
            boundary_conditions: vec!["xy_bending".into(), "clamp_left".into()],
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 0,
        },
        &Limits::default(),
    )
    .unwrap();

    let cms_b = solve_cms(
        &sub_b,
        &CmsInput {
            boundary: vec![Target::Set("left".into())],
            boundary_dofs: None,
            modes: nm,
            max_hz: None,
            step: None,
            boundary_conditions: vec!["xy_bending".into()],
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 0,
        },
        &Limits::default(),
    )
    .unwrap();

    assert_eq!(cms_a.boundary_dofs.len(), 2);
    assert_eq!(cms_b.boundary_dofs.len(), 2);

    // Coupled coordinate vector: [u_b (2), q_A (4), q_B (4)] => 10 DOFs total.
    let nb = 2;
    let n_tot = nb + nm + nm;
    let mut k_c = vec![0.0; n_tot * n_tot];
    let mut m_c = vec![0.0; n_tot * n_tot];

    let nr_a = cms_a.reduced_dofs;
    let nr_b = cms_b.reduced_dofs;
    for a in 0..nb {
        for b in 0..nb {
            k_c[a * n_tot + b] = cms_a.k_reduced[a * nr_a + b] + cms_b.k_reduced[a * nr_b + b];
            m_c[a * n_tot + b] = cms_a.m_reduced[a * nr_a + b] + cms_b.m_reduced[a * nr_b + b];
        }
        for k in 0..nm {
            let ma = cms_a.m_reduced[a * nr_a + (nb + k)];
            m_c[a * n_tot + (nb + k)] = ma;
            m_c[(nb + k) * n_tot + a] = ma;

            let mb = cms_b.m_reduced[a * nr_b + (nb + k)];
            m_c[a * n_tot + (nb + nm + k)] = mb;
            m_c[(nb + nm + k) * n_tot + a] = mb;
        }
    }
    for k in 0..nm {
        k_c[(nb + k) * n_tot + (nb + k)] = cms_a.fixed_interface_modes[k].eigenvalue;
        m_c[(nb + k) * n_tot + (nb + k)] = 1.0;

        k_c[(nb + nm + k) * n_tot + (nb + nm + k)] = cms_b.fixed_interface_modes[k].eigenvalue;
        m_c[(nb + nm + k) * n_tot + (nb + nm + k)] = 1.0;
    }

    let coupled_eigs = solve_dense_generalized(&k_c, &m_c, n_tot);
    let two_pi = 2.0 * std::f64::consts::PI;
    let (eb_cf, _) = euler_bernoulli_frequencies(young, inertia, density, area, length);

    for k in 0..4 {
        let f_coupled = coupled_eigs[k].max(0.0).sqrt() / two_pi;
        let rel = (f_coupled - eb_cf[k]).abs() / eb_cf[k];
        assert!(rel < 1e-3, "coupled mode {}: {f_coupled} Hz vs exact {} Hz (rel {rel:.3e})", k + 1, eb_cf[k]);
    }
}

#[test]
fn free_free_solid_hex8_with_reference_point_interface() {
    // 4x1x1 hex8 free-free solid bar with a kinematically coupled reference point at mid-span x = 2.
    let mut model = Model::default();
    let nx = 4usize;
    let label = |i: usize, j: usize, k: usize| (1 + i + (nx + 1) * (j + 2 * k)) as u32;
    let mut mid_nodes = Vec::new();
    for k in 0..=1 {
        for j in 0..=1 {
            for i in 0..=nx {
                let l = label(i, j, k);
                model.set_node(l, [i as f64, 0.5 * j as f64, 0.5 * k as f64]).unwrap();
                if i == nx / 2 {
                    mid_nodes.push(l);
                }
            }
        }
    }
    let mut elems = Vec::new();
    for i in 0..nx {
        let e = (i + 1) as u32;
        let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
        model.set_element(e, ElementKind::Hex8, corners.iter().map(|(a, b, c)| label(i + a, *b, *c)).collect()).unwrap();
        elems.push(e);
    }
    model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    model.add_set("mid_face", Set { nodes: mid_nodes, ..Set::default() }).unwrap();
    model
        .add_material(
            "Steel",
            Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
        )
        .unwrap();
    model
        .add_section(
            "solid",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    model.add_reference_point("Mount", ReferencePoint { xyz: [2.0, 0.25, 0.25], label: 0 }).unwrap();
    model
        .add_coupling(
            "mount_coup",
            Coupling { reference_point: "Mount".into(), set: "mid_face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
        )
        .unwrap();
    model.add_step(Step::new("FreeModes", Procedure::Frequency { modes: 10, min_hz: None, max_hz: None }), None).unwrap();

    let full = solve_frequency(&model, Some("FreeModes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let cms = solve_cms(
        &model,
        &CmsInput {
            boundary: vec![Target::ReferencePoint("Mount".into())],
            boundary_dofs: None,
            modes: 16,
            max_hz: None,
            step: Some("FreeModes".into()),
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 10,
        },
        &Limits::default(),
    )
    .unwrap();

    assert_eq!(cms.boundary_dofs.len(), 6);
    assert!(matches!(cms.boundary_dofs[0].owner, BoundaryKind::ReferencePoint { ref name, .. } if name == "Mount"));
    // First 6 modes of free-free reduced model must be zero rigid-body modes.
    let f_elastic = full.modes[6].frequency;
    assert!(f_elastic > 10.0);
    for (k, mode) in cms.reduced_modes.iter().enumerate().take(6) {
        assert!(mode.frequency < 1e-4 * f_elastic, "rigid mode {}: {} Hz", k + 1, mode.frequency);
    }
    // First elastic bending pair matches full free-free solve closely.
    for k in 6..8 {
        let rel = (cms.reduced_modes[k].frequency - full.modes[k].frequency).abs() / full.modes[k].frequency;
        assert!(rel < 5e-3, "elastic mode {}: {} vs {} (rel {rel:.3e})", k + 1, cms.reduced_modes[k].frequency, full.modes[k].frequency);
    }

    // Selecting the coupled slave face nodes as boundary must be refused by name.
    let slave_err = solve_cms(
        &model,
        &CmsInput {
            boundary: vec![Target::Set("mid_face".into())],
            boundary_dofs: None,
            modes: 4,
            max_hz: None,
            step: None,
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 0,
        },
        &Limits::default(),
    )
    .unwrap_err();
    assert!(matches!(slave_err, Error::Invalid(ref msg) if msg.contains("dependent (slave)")), "{slave_err}");
}

#[test]
fn micro_and_macro_scale_invariance_and_thread_determinism() {
    // Identical aspect ratio L/b = 50 at 2 µm (MEMS) and 20 m (macro): natural frequency scales
    // strictly as 1/L (f * L = constant across 7 orders of magnitude in length, 21 in mass).
    let micro = planar_eb_beam(0.0, 2e-6, 12, 4e-8, 4e-8, 2.1e11, 7850.0, true);
    let macro_m = planar_eb_beam(0.0, 20.0, 12, 0.4, 0.4, 2.1e11, 7850.0, true);
    let input = CmsInput {
        boundary: vec![Target::Set("right".into())],
        boundary_dofs: None,
        modes: 4,
        max_hz: None,
        step: None,
        boundary_conditions: vec!["xy_bending".into(), "clamp_left".into()],
        loads: Vec::new(),
        mass: MassKind::Consistent,
        check_modes: 4,
    };

    let r_micro = solve_cms(&micro, &input, &Limits::default()).unwrap();
    let r_macro = solve_cms(&macro_m, &input, &Limits::default()).unwrap();

    for k in 0..4 {
        let fl_micro = r_micro.reduced_modes[k].frequency * 2e-6;
        let fl_macro = r_macro.reduced_modes[k].frequency * 20.0;
        let rel = (fl_micro - fl_macro).abs() / fl_macro;
        assert!(rel < 1e-10, "mode {} scale invariance failed: micro f*L={fl_micro} vs macro f*L={fl_macro} (rel {rel:.3e})", k + 1);
    }

    // Bit-for-bit determinism across thread counts.
    let ref_1t = fieldcraft_parallel::with_threads(1, || solve_cms(&macro_m, &input, &Limits::default())).unwrap();
    for threads in [2, 4] {
        let got = fieldcraft_parallel::with_threads(threads, || solve_cms(&macro_m, &input, &Limits::default())).unwrap();
        assert_eq!(got.k_reduced.len(), ref_1t.k_reduced.len());
        for (i, (a, b)) in got.k_reduced.iter().zip(&ref_1t.k_reduced).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "K_r[{i}] differed on {threads} threads");
        }
        for (i, (a, b)) in got.m_reduced.iter().zip(&ref_1t.m_reduced).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "M_r[{i}] differed on {threads} threads");
        }
        for (k, (a, b)) in got.reduced_modes.iter().zip(&ref_1t.reduced_modes).enumerate() {
            assert_eq!(a.eigenvalue.to_bits(), b.eigenvalue.to_bits(), "reduced mode {k} differed on {threads} threads");
        }
    }
}

#[test]
fn hostile_and_refused_inputs_return_clear_errors() {
    let base = planar_eb_beam(0.0, 10.0, 4, 0.2, 0.2, 2.1e11, 7850.0, true);
    let default_in = || CmsInput {
        boundary: vec![Target::Set("right".into())],
        boundary_dofs: None,
        modes: 2,
        max_hz: None,
        step: None,
        boundary_conditions: vec!["xy_bending".into(), "clamp_left".into()],
        loads: Vec::new(),
        mass: MassKind::Consistent,
        check_modes: 2,
    };

    // Empty boundary target list.
    let mut bad = default_in();
    bad.boundary.clear();
    assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));

    // Missing boundary set.
    let mut bad = default_in();
    bad.boundary = vec![Target::Set("no_such_set".into())];
    assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));

    // Empty boundary_dofs mask.
    let mut bad = default_in();
    bad.boundary_dofs = Some(Dofs::none());
    assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));

    // Invalid max_hz.
    for hz in [0.0, -5.0, f64::NAN, f64::INFINITY] {
        let mut bad = default_in();
        bad.max_hz = Some(hz);
        assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));
    }

    // Both step and boundary_conditions given.
    let mut bad = default_in();
    bad.step = Some("S".into());
    assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));

    // Boundary contains all free DOFs (n_i == 0).
    let mut bad = default_in();
    bad.boundary = vec![Target::Set("all_nodes".into())];
    assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));

    // Boundary contains only held DOFs (n_b == 0).
    let mut bad = default_in();
    bad.boundary = vec![Target::Set("left".into())];
    assert!(matches!(solve_cms(&base, &bad, &Limits::default()), Err(Error::Invalid(_))));

    // Budget exceeded before dense allocation.
    let tight = Limits { max_result_values: 4, ..Limits::default() };
    assert!(matches!(solve_cms(&base, &default_in(), &tight), Err(Error::Limit(_))));

    // Singular K_ii: boundary only constrains Uy (not Rz) on an otherwise unrestrained beam -> rigid-body rotation left in interior!
    let free_beam = planar_eb_beam(0.0, 10.0, 4, 0.2, 0.2, 2.1e11, 7850.0, false);
    let singular_in = CmsInput {
        boundary: vec![Target::Set("right".into())],
        boundary_dofs: Some(Dofs::try_from(vec![2]).unwrap()),
        modes: 2,
        max_hz: None,
        step: None,
        boundary_conditions: vec!["xy_bending".into()],
        loads: Vec::new(),
        mass: MassKind::Consistent,
        check_modes: 0,
    };
    assert!(matches!(solve_cms(&free_beam, &singular_in, &Limits::default()), Err(Error::Singular(_))));

    // Nonzero prescribed displacement BC refused.
    let mut prescribed_model = base.clone();
    prescribed_model
        .add_boundary_condition(
            "move_mid",
            BoundaryCondition::Displacement { target: Target::Set("mid".into()), values: [None, Some(0.01), None, None, None, None] },
        )
        .unwrap();
    let mut bad = default_in();
    bad.boundary_conditions.push("move_mid".into());
    assert!(matches!(solve_cms(&prescribed_model, &bad, &Limits::default()), Err(Error::NotSupported(_))));

    // Contact pair in model refused.
    let mut contact_model = base.clone();
    contact_model.add_contact("c", Contact::new(ContactSurfaces::General { surface: None })).unwrap();
    assert!(matches!(solve_cms(&contact_model, &default_in(), &Limits::default()), Err(Error::NotSupported(_))));

    // Non-structural boundary condition refused by name.
    let mut thermal_bc_model = base.clone();
    thermal_bc_model.add_boundary_condition("hot", BoundaryCondition::Temperature { target: Target::Set("left".into()), value: 300.0 }).unwrap();
    let mut bad = default_in();
    bad.boundary_conditions.push("hot".into());
    assert!(matches!(solve_cms(&thermal_bc_model, &bad, &Limits::default()), Err(Error::NotSupported(ref m)) if m.contains("hot")));

    // Non-mechanical load refused by name.
    let mut thermal_load_model = base.clone();
    thermal_load_model.add_load("warm", Load::Temperature { target: Target::Set("all_nodes".into()), value: 320.0 }).unwrap();
    let mut bad = default_in();
    bad.loads.push("warm".into());
    assert!(matches!(solve_cms(&thermal_load_model, &bad, &Limits::default()), Err(Error::NotSupported(ref m)) if m.contains("warm")));

    // Static recovery on free-free substructure (singular K_bb^s) refused cleanly.
    let mut free_loaded = free_beam;
    free_loaded
        .add_load("push", Load::Force { target: Target::Set("right".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let free_static_in = CmsInput {
        boundary: vec![Target::Set("right".into())],
        boundary_dofs: None,
        modes: 2,
        max_hz: None,
        step: None,
        boundary_conditions: vec!["xy_bending".into()],
        loads: vec!["push".into()],
        mass: MassKind::Consistent,
        check_modes: 0,
    };
    assert!(matches!(solve_cms(&free_loaded, &free_static_in, &Limits::default()), Err(Error::Singular(_))));
}

#[test]
fn step_free_reduction_allows_unused_bcs_and_loads() {
    // Model has no steps, defines unused BCs (`xy_bending`, `clamp_left`) and an unused load.
    let mut model = planar_eb_beam(0.0, 10.0, 4, 0.2, 0.2, 2.1e11, 7850.0, true);
    model
        .add_load("unused_tip", Load::Force { target: Target::Set("right".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    assert!(model.steps().is_empty());

    let cms = solve_cms(
        &model,
        &CmsInput {
            boundary: vec![Target::Set("left".into())],
            boundary_dofs: None,
            modes: 2,
            max_hz: None,
            step: None,
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            mass: MassKind::Consistent,
            check_modes: 6,
        },
        &Limits::default(),
    )
    .unwrap();

    assert_eq!(cms.boundary_dofs.len(), 6);
    assert_eq!(cms.interior_dofs, 24);
    assert_eq!(cms.fixed_interface_modes.len(), 2);
    assert_eq!(cms.reduced_modes.len(), 6);
    assert!(cms.static_recovery.is_none());
}
