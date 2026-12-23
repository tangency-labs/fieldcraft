//! Verification of implicit displacement and heat-transfer ties on quadratic faces
//! (`tet10`/`tri6`, `hex20`/`quad8`, and mixed linear/quadratic pairs).
//!
//! References:
//! - M. A. Puso, T. A. Laursen, J. Solberg, "A segment-to-segment mortar contact method for
//!   quadratic elements and large deformations", *CMAME* 197:555–566, 2008.
//! - A. Popp, B. I. Wohlmuth, M. W. Gee, W. A. Wall, "Dual quadratic mortar finite element
//!   methods for 3D finite deformation contact", *SIAM J. Sci. Comput.* 34(4):B421–B446, 2012.
//! - S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.

use std::collections::BTreeMap;

use fieldcraft_model::*;
use fieldcraft_solver::{Limits, solve_heat, solve_static};

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

struct MeshBuilder {
    model: Model,
    xyz: BTreeMap<u32, [f64; 3]>,
    next_node: u32,
    next_elem: u32,
}

impl MeshBuilder {
    fn new() -> Self {
        Self { model: Model::default(), xyz: BTreeMap::new(), next_node: 0, next_elem: 0 }
    }

    fn add_node(&mut self, x: [f64; 3]) -> u32 {
        self.next_node += 1;
        self.model.set_node(self.next_node, x).unwrap();
        self.xyz.insert(self.next_node, x);
        self.next_node
    }

    /// Generate a structured block of `Hex8`, `Hex20`, `Tet4`, or `Tet10` elements over `[0, 1]^3`
    /// mapped by `map`.
    fn block(&mut self, kind: ElementKind, n: [usize; 3], map: impl Fn([f64; 3]) -> [f64; 3]) -> Vec<u32> {
        let linear = match kind {
            ElementKind::Hex20 => ElementKind::Hex8,
            ElementKind::Tet10 => ElementKind::Tet4,
            other => other,
        };
        let first = self.next_node + 1;
        let label = |i: [usize; 3]| first + (i[0] + (n[0] + 1) * (i[1] + (n[1] + 1) * i[2])) as u32;
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    let p = [i as f64 / n[0] as f64, j as f64 / n[1] as f64, k as f64 / n[2] as f64];
                    let x = map(p);
                    let l = label([i, j, k]);
                    self.model.set_node(l, x).unwrap();
                    self.xyz.insert(l, x);
                    self.next_node = self.next_node.max(l);
                }
            }
        }
        // Kuhn 6-tet subdivision of each hex cell.
        const KUHN: [[[usize; 3]; 4]; 6] = [
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]],
            [[0, 0, 0], [1, 1, 0], [0, 1, 0], [1, 1, 1]],
            [[0, 0, 0], [0, 1, 0], [0, 1, 1], [1, 1, 1]],
            [[0, 0, 0], [0, 1, 1], [0, 0, 1], [1, 1, 1]],
            [[0, 0, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1]],
            [[0, 0, 0], [1, 0, 1], [1, 0, 0], [1, 1, 1]],
        ];
        const HEX: [[usize; 3]; 8] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        let mut out = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let at = |d: [usize; 3]| label([i + d[0], j + d[1], k + d[2]]);
                    match linear {
                        ElementKind::Hex8 => {
                            self.next_elem += 1;
                            self.model.set_element(self.next_elem, ElementKind::Hex8, HEX.iter().map(|d| at(*d)).collect()).unwrap();
                            out.push(self.next_elem);
                        }
                        ElementKind::Tet4 => {
                            for tet in &KUHN {
                                self.next_elem += 1;
                                self.model.set_element(self.next_elem, ElementKind::Tet4, tet.iter().map(|d| at(*d)).collect()).unwrap();
                                out.push(self.next_elem);
                            }
                        }
                        _ => unreachable!(),
                    }
                }
            }
        }
        if linear != kind {
            let mut mids: BTreeMap<(u32, u32), u32> = BTreeMap::new();
            for &l in &out {
                let mut nodes = self.model.element(l).unwrap().nodes.clone();
                for e in kind.edges() {
                    let (a, b) = (nodes[e[0]], nodes[e[1]]);
                    let m = *mids.entry((a.min(b), a.max(b))).or_insert_with(|| {
                        let xa = self.xyz[&a];
                        let xb = self.xyz[&b];
                        self.add_node([0.5 * (xa[0] + xb[0]), 0.5 * (xa[1] + xb[1]), 0.5 * (xa[2] + xb[2])])
                    });
                    nodes.push(m);
                }
                self.model.set_element(l, kind, nodes).unwrap();
            }
        }
        out
    }

    fn face_set(&mut self, name: &str, elems: &[u32], pred: impl Fn([f64; 3]) -> bool) {
        let mut faces = Vec::new();
        for &e in elems {
            let el = self.model.element(e).unwrap();
            for f in 1..=el.kind.faces().len() as u8 {
                let fc = ElementFace { element: e, face: f };
                let nodes = self.model.face_nodes(fc).unwrap();
                if nodes.iter().all(|n| pred(self.xyz[n])) {
                    faces.push(fc);
                }
            }
        }
        assert!(!faces.is_empty(), "face set `{name}` is empty");
        self.model.add_set(name, Set { faces, ..Set::default() }).unwrap();
    }

    fn node_set(&mut self, name: &str, pred: impl Fn([f64; 3]) -> bool) {
        let nodes: Vec<u32> = self.xyz.iter().filter(|(_, x)| pred(**x)).map(|(id, _)| *id).collect();
        assert!(!nodes.is_empty(), "node set `{name}` is empty");
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
}

/// Uniaxial tension patch test across two non-matching tied blocks (`main_kind` on lower block,
/// `sec_kind` on upper block). Exact discrete solution: uniform σ_zz = 10.0, all other stresses
/// zero, u_z(z=1) = 0.01 at every corner and mid-side node.
fn run_uniaxial_patch(main_kind: ElementKind, sec_kind: ElementKind) {
    let mut b = MeshBuilder::new();
    let lower = b.block(main_kind, [3, 3, 2], |p| [p[0] * p[0] * 0.3 + 0.7 * p[0], p[1], p[2]]);
    let upper = b.block(sec_kind, [2, 2, 2], |p| [p[0], p[1], 1.0 + p[2]]);
    b.model.add_set("lower", Set { elements: lower.clone(), ..Set::default() }).unwrap();
    b.model.add_set("upper", Set { elements: upper.clone(), ..Set::default() }).unwrap();
    b.face_set("lower_top", &lower, |x| near(x[2], 1.0));
    b.face_set("upper_bottom", &upper, |x| near(x[2], 1.0));
    b.node_set("x0", |x| near(x[0], 0.0));
    b.node_set("y0", |x| near(x[1], 0.0));
    b.node_set("z0", |x| near(x[2], 0.0));
    b.node_set("top", |x| near(x[2], 2.0));

    b.model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1.0e9, poisson: 0.3 }), ..Material::default() }).unwrap();
    b.model
        .add_section(
            "lower",
            Section {
                set: "lower".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "upper",
            Section {
                set: "upper".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("glue", Tie::new("lower_top", "upper_bottom")).unwrap();

    b.model.add_step(Step::new("Pull", Procedure::Static { inertia_relief: false }), None).unwrap();
    for (name, set, vals) in [
        ("x0", "x0", [Some(0.0), None, None, None, None, None]),
        ("y0", "y0", [None, Some(0.0), None, None, None, None]),
        ("z0", "z0", [None, None, Some(0.0), None, None, None]),
        ("push", "top", [None, None, Some(0.02), None, None, None]),
    ] {
        b.model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values: vals }).unwrap();
        b.model.set_boundary_condition_active("Pull", name, true).unwrap();
    }

    let r = solve_static(&b.model, Some("Pull"), &Limits::default()).unwrap();
    assert!(r.warnings.is_empty(), "unexpected warnings for {main_kind:?}/{sec_kind:?}: {:?}", r.warnings);
    for (i, &label) in r.nodes.iter().enumerate() {
        let x = b.xyz[&label];
        let u = r.displacement[i];
        let expected_uz = 0.01 * x[2];
        assert!((u[2] - expected_uz).abs() < 1e-11, "{main_kind:?}/{sec_kind:?} node {label}: uz {} vs {expected_uz}", u[2]);
        let s = r.stress[i];
        assert!((s[2] - 1.0e7).abs() < 1e-2, "{main_kind:?}/{sec_kind:?} node {label}: szz {} vs 1e7", s[2]);
        for (c, &sv) in s.iter().enumerate() {
            if c != 2 {
                assert!(sv.abs() < 1e-2, "{main_kind:?}/{sec_kind:?} node {label}: stress[{c}] = {sv}");
            }
        }
    }
}

#[test]
fn quadratic_and_mixed_ties_pass_uniaxial_patch_test() {
    run_uniaxial_patch(ElementKind::Tet10, ElementKind::Tet10);
    run_uniaxial_patch(ElementKind::Hex20, ElementKind::Hex20);
    run_uniaxial_patch(ElementKind::Hex8, ElementKind::Tet10);
    run_uniaxial_patch(ElementKind::Tet10, ElementKind::Hex8);
    run_uniaxial_patch(ElementKind::Tet4, ElementKind::Hex20);
    run_uniaxial_patch(ElementKind::Hex20, ElementKind::Tet10);
}

/// Solve the two-block `tet10` cantilever in pure bending (`E = 100 000`, `ν = 0`, `M_y = 100`
/// via a distributing coupling on the tip) with `left_div` on `x ∈ [0, 5]` and `right_div` on
/// `x ∈ [5, 10]`. Returns `(rel_tip_uz, max_rel_top_sxx)` across all top-fibre nodes on `x = 5`.
fn solve_tet10_cantilever(left_div: [usize; 3], right_div: [usize; 3]) -> (f64, f64) {
    let (l, width, height, e_mod): (f64, f64, f64, f64) = (10.0, 1.0, 1.0, 1.0e5);
    let i_yy = width * height.powi(3) / 12.0;
    let moment = 100.0; // N·m about Y

    let mut b = MeshBuilder::new();
    let left = b.block(ElementKind::Tet10, left_div, |p| [0.5 * l * p[0], width * p[1], height * p[2]]);
    let right = b.block(ElementKind::Tet10, right_div, |p| [0.5 * l + 0.5 * l * p[0], width * p[1], height * p[2]]);
    b.model.add_set("left", Set { elements: left.clone(), ..Set::default() }).unwrap();
    b.model.add_set("right", Set { elements: right.clone(), ..Set::default() }).unwrap();
    b.face_set("left_mid", &left, |x| near(x[0], 0.5 * l));
    b.face_set("right_mid", &right, |x| near(x[0], 0.5 * l));
    b.face_set("tip", &right, |x| near(x[0], l));
    b.node_set("root", |x| near(x[0], 0.0));

    // ν = 0 gives exact beam pure-bending elasticity without anticlastic restraint at the root.
    b.model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: e_mod, poisson: 0.0 }), ..Material::default() }).unwrap();
    b.model
        .add_section(
            "left",
            Section {
                set: "left".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "right",
            Section {
                set: "right".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("mid_tie", Tie::new("left_mid", "right_mid")).unwrap();

    // Pure bending moment M about Y via distributing coupling at the tip centroid.
    b.model.add_reference_point("TipRP", ReferencePoint { xyz: [l, 0.5 * width, 0.5 * height], label: 0 }).unwrap();
    b.model
        .add_coupling("tip_c", Coupling { reference_point: "TipRP".into(), set: "tip".into(), kind: CouplingKind::Distributing, dofs: Dofs::all() })
        .unwrap();
    b.model.add_step(Step::new("Bend", Procedure::Static { inertia_relief: false }), None).unwrap();
    b.model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b.model
        .add_load(
            "moment",
            Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, moment, 0.0], distribution: Distribution::Total },
        )
        .unwrap();
    b.model.set_load_active("Bend", "moment", true).unwrap();

    let r = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
    let expected_uz = -moment * l * l / (2.0 * e_mod * i_yy);
    let rp = r.reference_points.iter().find(|p| p.name == "TipRP").unwrap();
    let rel_u = (rp.displacement[2] - expected_uz).abs() / expected_uz.abs();

    let expected_top_sxx = moment * (0.5 * height) / i_yy;
    let mut max_rel_sxx = 0.0_f64;
    let mut count = 0usize;
    for (i, label) in r.nodes.iter().enumerate() {
        let x = b.xyz[label];
        if near(x[0], 0.5 * l) && near(x[2], height) {
            count += 1;
            let sxx = r.stress[i][0];
            max_rel_sxx = max_rel_sxx.max((sxx - expected_top_sxx).abs() / expected_top_sxx);
        }
    }
    assert!(count >= 4, "expected top interface nodes on both sides");
    (rel_u, max_rel_sxx)
}

/// Two-block `tet10` cantilever tied at mid-span (x = L/2) under pure bending moment applied via a
/// distributing coupling at the tip: exact 3D elasticity solution has parabolic deflection
/// w(x) = -M x² / (2 E I) and linear stress σ_xx(z) = M (z - h/2) / I continuous across the tied
/// interface. A conforming tied mesh is exact to round-off; on the non-matching 2×2 / 3×3 oracle
/// mesh (where discontinuous dual multipliers do not contain continuous linear tractions globally),
/// tip deflection matches within 0.01% (measured 0.0009%) and every top-fibre interface node
/// matches within 0.5% (measured 0.28% worst corner), both shrinking under uniform h/2 refinement
/// (see `tests/oracle/tie-cantilever-tet10/README.md`).
#[test]
fn tet10_tied_cantilever_matches_exact_pure_bending() {
    let (u_conf, s_conf) = solve_tet10_cantilever([4, 2, 2], [3, 2, 2]);
    assert!(u_conf < 1e-10, "conforming tie tip deflection error {u_conf:.3e} exceeds 1e-10");
    assert!(s_conf < 1e-9, "conforming tie interface σ_xx error {s_conf:.3e} exceeds 1e-9");

    let (u_h, s_h) = solve_tet10_cantilever([4, 2, 2], [3, 3, 3]);
    assert!(u_h < 1e-4, "non-matching tip deflection error {:.5}% exceeds 0.01%", 100.0 * u_h);
    assert!(s_h < 0.005, "non-matching max interface σ_xx error {:.4}% exceeds 0.5%", 100.0 * s_h);

    let (u_h2, s_h2) = solve_tet10_cantilever([8, 4, 4], [6, 6, 6]);
    assert!(u_h2 < u_h / 10.0, "h/2 refinement should shrink tip deflection error >10x: {u_h2:.3e} vs {u_h:.3e}");
    assert!(s_h2 < s_h * 0.6, "h/2 refinement should halve max interface σ_xx error: {s_h2:.4e} vs {s_h:.4e}");
}

/// Series heat conduction across non-matching `tet10` and `hex20` tied blocks matches exact
/// composite-wall temperature and heat flux (Incropera & DeWitt §3.1) to < 1e-9.
#[test]
fn quadratic_heat_ties_match_series_conduction() {
    for (main_kind, sec_kind) in
        [(ElementKind::Tet10, ElementKind::Tet10), (ElementKind::Hex20, ElementKind::Hex20), (ElementKind::Hex8, ElementKind::Tet10)]
    {
        let mut b = MeshBuilder::new();
        let lower = b.block(main_kind, [3, 3, 2], |p| [p[0], p[1], p[2]]);
        let upper = b.block(sec_kind, [2, 2, 2], |p| [p[0], p[1], 1.0 + p[2]]);
        b.model.add_set("lower", Set { elements: lower.clone(), ..Set::default() }).unwrap();
        b.model.add_set("upper", Set { elements: upper.clone(), ..Set::default() }).unwrap();
        b.face_set("lower_top", &lower, |x| near(x[2], 1.0));
        b.face_set("upper_bottom", &upper, |x| near(x[2], 1.0));
        b.node_set("cold", |x| near(x[2], 0.0));
        b.node_set("hot", |x| near(x[2], 2.0));

        b.model
            .add_material(
                "Low",
                Material { thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(10.0)), ..Thermal::default() }), ..Material::default() },
            )
            .unwrap();
        b.model
            .add_material(
                "High",
                Material { thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(40.0)), ..Thermal::default() }), ..Material::default() },
            )
            .unwrap();
        b.model
            .add_section(
                "lower",
                Section {
                    set: "lower".into(),
                    material: "Low".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        b.model
            .add_section(
                "upper",
                Section {
                    set: "upper".into(),
                    material: "High".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        b.model.add_tie("glue", Tie::new("lower_top", "upper_bottom")).unwrap();

        b.model.add_step(Step::new("Heat", Procedure::HeatTransfer { transient: None }), None).unwrap();
        b.model.add_boundary_condition("cold", BoundaryCondition::Temperature { target: Target::Set("cold".into()), value: 20.0 }).unwrap();
        b.model.add_boundary_condition("hot", BoundaryCondition::Temperature { target: Target::Set("hot".into()), value: 100.0 }).unwrap();
        b.model.set_boundary_condition_active("Heat", "cold", true).unwrap();
        b.model.set_boundary_condition_active("Heat", "hot", true).unwrap();

        let r = solve_heat(&b.model, Some("Heat"), &Limits::default()).unwrap();
        assert!(r.warnings.is_empty(), "{main_kind:?}/{sec_kind:?} warnings: {:?}", r.warnings);
        let temps = r.frames.last().unwrap();
        for (i, &label) in r.nodes.iter().enumerate() {
            let z = b.xyz[&label][2];
            let expected_t = if z <= 1.0 { 20.0 + 64.0 * z } else { 84.0 + 16.0 * (z - 1.0) };
            assert!((temps[i] - expected_t).abs() < 1e-9, "{main_kind:?}/{sec_kind:?} node {label} z={z}: T={} vs {expected_t}", temps[i]);
            assert!((r.flux[i][2] - (-640.0)).abs() < 1e-6, "{main_kind:?}/{sec_kind:?} node {label}: qz={} vs -640", r.flux[i][2]);
        }
    }
}
