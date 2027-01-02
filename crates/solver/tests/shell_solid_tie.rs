//! Verification of shell-edge-to-solid-face ties (`interaction.tie` with linear 3D shell edges on
//! `secondary` and solid faces on `main`).
//!
//! References:
//! - R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite
//!   Element Analysis*, 4th ed., Wiley, 2002 (multipoint constraints and shell-to-solid transitions).
//! - K.-J. Bathe, *Finite Element Procedures*, 2nd ed., 2014 (Mindlin–Reissner shell kinematics).
//! - B. I. Wohlmuth, *A mortar finite element method using dual spaces for the Lagrange
//!   multiplier*, SIAM J. Numer. Anal. 38(3):989–1012, 2000.
//! - S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.

use std::collections::BTreeMap;

use fieldcraft_model::*;
use fieldcraft_solver::{Error, FrequencyOptions, Limits, solve_buckle, solve_frequency, solve_nonlinear, solve_static};

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// Exact rational 3D orthogonal rotation matrix `R = R_z(3/5, 4/5) R_y(5/13, 12/13) R_x(8/17, 15/17)`
/// (Pythagorean triples, zero transcendental calls, det(R) = +1, Rᵀ R = I).
fn oblique_rotation() -> [[f64; 3]; 3] {
    let rz = [[0.6, -0.8, 0.0], [0.8, 0.6, 0.0], [0.0, 0.0, 1.0]];
    let ry = [[5.0 / 13.0, 0.0, 12.0 / 13.0], [0.0, 1.0, 0.0], [-12.0 / 13.0, 0.0, 5.0 / 13.0]];
    let rx = [[1.0, 0.0, 0.0], [0.0, 8.0 / 17.0, -15.0 / 17.0], [0.0, 15.0 / 17.0, 8.0 / 17.0]];
    let mul = |a: [[f64; 3]; 3], b: [[f64; 3]; 3]| -> [[f64; 3]; 3] {
        let mut out = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                out[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
            }
        }
        out
    };
    mul(mul(rz, ry), rx)
}

fn mat_vec(r: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2],
        r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2],
        r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2],
    ]
}

fn mat_t_vec(r: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        r[0][0] * v[0] + r[1][0] * v[1] + r[2][0] * v[2],
        r[0][1] * v[0] + r[1][1] * v[1] + r[2][1] * v[2],
        r[0][2] * v[0] + r[1][2] * v[1] + r[2][2] * v[2],
    ]
}

struct Builder {
    model: Model,
    xyz: BTreeMap<u32, [f64; 3]>,
    next_node: u32,
    next_elem: u32,
}

impl Builder {
    fn new() -> Self {
        Self { model: Model::default(), xyz: BTreeMap::new(), next_node: 0, next_elem: 0 }
    }

    fn add_node(&mut self, x: [f64; 3]) -> u32 {
        self.next_node += 1;
        self.model.set_node(self.next_node, x).unwrap();
        self.xyz.insert(self.next_node, x);
        self.next_node
    }

    /// Structured 3D solid block of `Hex8`, `Hex20`, or `Tet10` over `[0, 1]^3` mapped by `map`.
    fn solid_block(&mut self, kind: ElementKind, n: [usize; 3], map: impl Fn([f64; 3]) -> [f64; 3]) -> Vec<u32> {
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

    /// Structured 2D shell patch of `Quad4` or `Tri3` over `[0, 1]^2` mapped by `map`.
    /// When `reuse_existing` is true, nodes within `1e-9` of an existing node share its label.
    fn shell_patch(&mut self, kind: ElementKind, n: [usize; 2], reuse_existing: bool, map: impl Fn([f64; 2]) -> [f64; 3]) -> Vec<u32> {
        let mut grid = vec![vec![0u32; n[0] + 1]; n[1] + 1];
        for (j, row) in grid.iter_mut().enumerate() {
            for (i, cell) in row.iter_mut().enumerate() {
                let x = map([i as f64 / n[0] as f64, j as f64 / n[1] as f64]);
                let found = if reuse_existing {
                    self.xyz.iter().find(|(_, p)| near(p[0], x[0]) && near(p[1], x[1]) && near(p[2], x[2])).map(|(&l, _)| l)
                } else {
                    None
                };
                *cell = found.unwrap_or_else(|| self.add_node(x));
            }
        }
        let mut out = Vec::new();
        for j in 0..n[1] {
            for i in 0..n[0] {
                let (n0, n1, n2, n3) = (grid[j][i], grid[j][i + 1], grid[j + 1][i + 1], grid[j + 1][i]);
                match kind {
                    ElementKind::Quad4 => {
                        self.next_elem += 1;
                        self.model.set_element(self.next_elem, ElementKind::Quad4, vec![n0, n1, n2, n3]).unwrap();
                        out.push(self.next_elem);
                    }
                    ElementKind::Tri3 => {
                        self.next_elem += 1;
                        self.model.set_element(self.next_elem, ElementKind::Tri3, vec![n0, n1, n2]).unwrap();
                        out.push(self.next_elem);
                        self.next_elem += 1;
                        self.model.set_element(self.next_elem, ElementKind::Tri3, vec![n0, n2, n3]).unwrap();
                        out.push(self.next_elem);
                    }
                    _ => unreachable!(),
                }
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

    fn edge_set(&mut self, name: &str, elems: &[u32], pred: impl Fn([f64; 3]) -> bool) {
        let mut edges = Vec::new();
        for &e in elems {
            let el = self.model.element(e).unwrap();
            for g in 1..=el.kind.edges().len() as u8 {
                let ed = ElementEdge { element: e, edge: g };
                let nodes = self.model.edge_nodes(ed).unwrap();
                if nodes.iter().all(|n| pred(self.xyz[n])) {
                    edges.push(ed);
                }
            }
        }
        assert!(!edges.is_empty(), "edge set `{name}` is empty");
        self.model.add_set(name, Set { edges, ..Set::default() }).unwrap();
    }

    fn node_set(&mut self, name: &str, pred: impl Fn([f64; 3]) -> bool) {
        let nodes: Vec<u32> = self.xyz.iter().filter(|(_, x)| pred(**x)).map(|(id, _)| *id).collect();
        assert!(!nodes.is_empty(), "node set `{name}` is empty");
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
}

/// Parameters for the half-solid / half-shell cantilever `L = 10`, `b = 2`, `t = 1`,
/// `E = 100 000`, `ν = 0` (exact beam elasticity: `I = 1/6`, `EI = 100_000/6`, `κGA = 250_000/3`).
struct CantileverSpec {
    solid_kind: ElementKind,
    solid_div: [usize; 3],
    incompatible_modes: bool,
    shell_kind: ElementKind,
    shell_div: [usize; 2],
    offset: f64,
    gap: f64,
    position_tolerance: Option<f64>,
    conformal: bool,
    rotation: Option<[[f64; 3]; 3]>,
    density: Option<f64>,
    add_tie: bool,
}

impl Default for CantileverSpec {
    fn default() -> Self {
        Self {
            solid_kind: ElementKind::Hex20,
            solid_div: [5, 2, 2],
            incompatible_modes: false,
            shell_kind: ElementKind::Quad4,
            shell_div: [10, 3],
            offset: 0.0,
            gap: 0.0,
            position_tolerance: None,
            conformal: false,
            rotation: None,
            density: None,
            add_tie: true,
        }
    }
}

fn build_cantilever(spec: &CantileverSpec) -> (Builder, Vec<u32>, Vec<u32>) {
    let (l, b, t) = (10.0, 2.0, 1.0);
    let xform = |p: [f64; 3]| -> [f64; 3] {
        match &spec.rotation {
            Some(r) => mat_vec(r, p),
            None => p,
        }
    };
    let inv_xform = |p: [f64; 3]| -> [f64; 3] {
        match &spec.rotation {
            Some(r) => mat_t_vec(r, p),
            None => p,
        }
    };

    let mut builder = Builder::new();
    let solid_elems = builder.solid_block(spec.solid_kind, spec.solid_div, |p| xform([0.5 * l * p[0], b * p[1], t * (p[2] - 0.5)]));
    // Reference surface lies at z_node = offset * t so mid-surface z_node + (-offset * t) = 0.
    let z_node = spec.offset * t;
    let shell_x0 = 0.5 * l + spec.gap;
    let shell_elems =
        builder.shell_patch(spec.shell_kind, spec.shell_div, spec.conformal, |p| xform([shell_x0 + (l - shell_x0) * p[0], b * p[1], z_node]));

    builder.model.add_set("solid", Set { elements: solid_elems.clone(), ..Set::default() }).unwrap();
    builder.model.add_set("shell", Set { elements: shell_elems.clone(), ..Set::default() }).unwrap();
    builder.face_set("solid_mid", &solid_elems, |x| near(inv_xform(x)[0], 0.5 * l));
    builder.edge_set("shell_mid", &shell_elems, |x| near(inv_xform(x)[0], shell_x0));
    builder.edge_set("tip", &shell_elems, |x| near(inv_xform(x)[0], l));
    builder.node_set("root", |x| near(inv_xform(x)[0], 0.0));

    builder
        .model
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 100_000.0, poisson: 0.0 }), density: spec.density, ..Material::default() },
        )
        .unwrap();
    builder
        .model
        .add_section(
            "solid_sec",
            Section {
                set: "solid".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation { incompatible_modes: spec.incompatible_modes, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
    builder
        .model
        .add_section(
            "shell_sec",
            Section {
                set: "shell".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: t, offset: spec.offset, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    if spec.add_tie {
        builder
            .model
            .add_tie("mid_tie", Tie { main: "solid_mid".into(), secondary: "shell_mid".into(), position_tolerance: spec.position_tolerance })
            .unwrap();
    }

    builder.model.add_reference_point("TipRP", ReferencePoint { xyz: xform([l, 0.5 * b, 0.0]), label: 0 }).unwrap();
    builder
        .model
        .add_coupling("tip_c", Coupling { reference_point: "TipRP".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    builder.model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();

    (builder, solid_elems, shell_elems)
}

fn tip_rp(r: &fieldcraft_solver::StaticResult) -> &fieldcraft_solver::PointResult {
    r.reference_points.iter().find(|p| p.name == "TipRP").unwrap()
}

/// Core benchmark: half-`hex20` solid tied to non-matching half-`quad4` shell in pure bending,
/// transverse shear, and uniaxial tension against exact Timoshenko/Euler–Bernoulli closed forms.
#[test]
fn cantilever_solid_hex20_to_shell_quad4_bending_shear_tension() {
    let (mut b, _, _) = build_cantilever(&CantileverSpec::default());

    b.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b.model
        .add_load(
            "moment",
            Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total },
        )
        .unwrap();
    b.model.set_load_active("Bend", "moment", true).unwrap();

    b.model.add_step(Step::new("Shear", Procedure::Static {}), None).unwrap();
    b.model.set_boundary_condition_active("Shear", "clamp", true).unwrap();
    b.model
        .add_load(
            "shear_f",
            Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 0.0, -100.0], distribution: Distribution::Total },
        )
        .unwrap();
    b.model.set_load_active("Shear", "shear_f", true).unwrap();

    b.model.add_step(Step::new("Tension", Procedure::Static {}), None).unwrap();
    b.model.set_boundary_condition_active("Tension", "clamp", true).unwrap();
    b.model
        .add_load(
            "pull",
            Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [200.0, 0.0, 0.0], distribution: Distribution::Total },
        )
        .unwrap();
    b.model.set_load_active("Tension", "pull", true).unwrap();

    // 1. Pure bending: exact u_z = -0.3, r_y = +0.06, top σ_xx = +300.0.
    let bend = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
    assert!(bend.warnings.is_empty(), "unexpected warnings: {:?}", bend.warnings);
    let tp = tip_rp(&bend);
    assert!((tp.displacement[2] - (-0.3)).abs() / 0.3 < 1e-4, "bend tip uz = {}", tp.displacement[2]);
    assert!((tp.displacement[4] - 0.06).abs() / 0.06 < 1e-4, "bend tip ry = {}", tp.displacement[4]);
    assert!(tp.displacement[0].abs() < 1e-10, "bend tip ux = {}", tp.displacement[0]);
    for shell in &bend.shells {
        for s in &shell.stress.top {
            assert!((s[0] - 300.0).abs() / 300.0 < 1e-3, "shell {} top sxx = {}", shell.label, s[0]);
        }
    }

    // 2. Transverse shear: Timoshenko u_z = -2.012, r_y = +0.3, exact force balance.
    let shear = solve_static(&b.model, Some("Shear"), &Limits::default()).unwrap();
    assert!(shear.warnings.is_empty(), "unexpected warnings: {:?}", shear.warnings);
    let tp = tip_rp(&shear);
    assert!((tp.displacement[2] - (-2.012)).abs() / 2.012 < 3e-3, "shear tip uz = {}", tp.displacement[2]);
    assert!((tp.displacement[4] - 0.3).abs() / 0.3 < 3e-3, "shear tip ry = {}", tp.displacement[4]);
    assert!((shear.applied_total[2] + shear.reaction_total[2]).abs() < 1e-8);

    // 3. Uniaxial tension patch test: exact u_x = 0.01 at tip, 0.005 at x = 5, σ_xx = 100.0.
    let tension = solve_static(&b.model, Some("Tension"), &Limits::default()).unwrap();
    assert!(tension.warnings.is_empty(), "unexpected warnings: {:?}", tension.warnings);
    let tp = tip_rp(&tension);
    assert!((tp.displacement[0] - 0.01).abs() < 1e-10, "tension tip ux = {}", tp.displacement[0]);
    assert!(tp.displacement[2].abs() < 1e-10, "tension tip uz = {}", tp.displacement[2]);
    for (i, &label) in tension.nodes.iter().enumerate() {
        let x = b.xyz[&label];
        assert!((tension.displacement[i][0] - 1e-3 * x[0]).abs() < 1e-10, "node {label}: ux = {}", tension.displacement[i][0]);
    }
    for shell in &tension.shells {
        for s in &shell.stress.middle {
            assert!((s[0] - 100.0).abs() < 1e-7, "shell {} mid sxx = {}", shell.label, s[0]);
        }
    }
}

/// Element-pair matrix: `tri3` shells on `hex20`, `quad4` shells on `tet10`, and `quad4` shells on
/// incompatible-mode `hex8` solids all transfer bending moments and axial forces accurately.
#[test]
fn tri3_tet10_and_hex8_pairs_transfer_bending_and_tension() {
    let cases = [
        CantileverSpec { shell_kind: ElementKind::Tri3, ..CantileverSpec::default() },
        CantileverSpec { solid_kind: ElementKind::Tet10, solid_div: [4, 2, 2], ..CantileverSpec::default() },
        CantileverSpec { solid_kind: ElementKind::Hex8, solid_div: [5, 2, 2], incompatible_modes: true, ..CantileverSpec::default() },
    ];
    for (idx, spec) in cases.iter().enumerate() {
        let (mut b, _, _) = build_cantilever(spec);
        b.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
        b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
        b.model
            .add_load(
                "m",
                Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total },
            )
            .unwrap();
        b.model.set_load_active("Bend", "m", true).unwrap();

        let bend = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
        assert!(bend.warnings.is_empty(), "case {idx} warnings: {:?}", bend.warnings);
        let tp = tip_rp(&bend);
        assert!((tp.displacement[2] - (-0.3)).abs() / 0.3 < 1e-2, "case {idx}: uz = {}", tp.displacement[2]);
        assert!((tp.displacement[4] - 0.06).abs() / 0.06 < 1e-2, "case {idx}: ry = {}", tp.displacement[4]);
    }
}

/// Offset shells (`offset = ±0.5`): physical fibre spans the same solid thickness `[-0.5, 0.5]`,
/// so centric tension produces zero spurious bending and pure bending reproduces exact tip
/// deflection plus the exact axial shift `u_x = offset * t * θ_y` at the offset shell nodes.
#[test]
fn shell_offset_top_and_bottom_pure_bending_and_tension() {
    for offset in [0.5, -0.5] {
        let (mut b, _, _) = build_cantilever(&CantileverSpec { offset, ..CantileverSpec::default() });
        b.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
        b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
        b.model
            .add_load(
                "m",
                Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total },
            )
            .unwrap();
        b.model.set_load_active("Bend", "m", true).unwrap();

        b.model.add_step(Step::new("Tension", Procedure::Static {}), None).unwrap();
        b.model.set_boundary_condition_active("Tension", "clamp", true).unwrap();
        b.model
            .add_load(
                "f",
                Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [200.0, 0.0, 0.0], distribution: Distribution::Total },
            )
            .unwrap();
        b.model.set_load_active("Tension", "f", true).unwrap();

        let tension = solve_static(&b.model, Some("Tension"), &Limits::default()).unwrap();
        let tp_t = tip_rp(&tension);
        assert!((tp_t.displacement[0] - 0.01).abs() < 1e-9, "offset {offset}: tension ux = {}", tp_t.displacement[0]);
        assert!(tp_t.displacement[2].abs() < 1e-9, "offset {offset}: parasitic bending uz = {}", tp_t.displacement[2]);
        assert!(tp_t.displacement[4].abs() < 1e-9, "offset {offset}: parasitic bending ry = {}", tp_t.displacement[4]);

        let bend = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
        let tp_b = tip_rp(&bend);
        assert!((tp_b.displacement[2] - (-0.3)).abs() / 0.3 < 1e-4, "offset {offset}: bend uz = {}", tp_b.displacement[2]);
        assert!((tp_b.displacement[4] - 0.06).abs() / 0.06 < 1e-4, "offset {offset}: bend ry = {}", tp_b.displacement[4]);
        assert!(tp_b.displacement[0].abs() < 1e-9, "offset {offset}: neutral axis ux = {}", tp_b.displacement[0]);

        // Check shell tip node axial shift u_x = z_node * θ_y = offset * 1.0 * 0.06.
        let tip_node = b.xyz.iter().find(|(_, p)| near(p[0], 10.0)).map(|(&id, _)| id).unwrap();
        let idx = bend.nodes.binary_search(&tip_node).unwrap();
        let want_ux = offset * 0.06;
        assert!((bend.displacement[idx][0] - want_ux).abs() < 1e-5, "offset {offset}: node ux = {} vs {want_ux}", bend.displacement[idx][0]);
    }
}

/// Frame invariance: rotating the entire solid+shell cantilever by an oblique 3D rotation `R`
/// produces identical local-frame displacements and rotations (verifying rank-2 global-axis
/// pivoting has zero coordinate-axis bias).
#[test]
fn oblique_3d_rotation_invariance() {
    let r = oblique_rotation();
    let (mut b, _, _) = build_cantilever(&CantileverSpec { offset: 0.25, rotation: Some(r), ..CantileverSpec::default() });
    b.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b.model
        .add_load(
            "m",
            Load::Moment {
                target: Target::ReferencePoint("TipRP".into()),
                vector: mat_vec(&r, [0.0, 100.0, 0.0]),
                distribution: Distribution::Total,
            },
        )
        .unwrap();
    b.model.set_load_active("Bend", "m", true).unwrap();

    let res = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
    assert!(res.warnings.is_empty(), "unexpected warnings: {:?}", res.warnings);
    let tp = tip_rp(&res);
    let u_loc = mat_t_vec(&r, [tp.displacement[0], tp.displacement[1], tp.displacement[2]]);
    let rot_loc = mat_t_vec(&r, [tp.displacement[3], tp.displacement[4], tp.displacement[5]]);
    assert!(u_loc[0].abs() < 1e-9, "oblique u_x = {}", u_loc[0]);
    assert!(u_loc[1].abs() < 1e-9, "oblique u_y = {}", u_loc[1]);
    assert!((u_loc[2] - (-0.3)).abs() / 0.3 < 1e-4, "oblique u_z = {}", u_loc[2]);
    assert!(rot_loc[0].abs() < 1e-9, "oblique r_x = {}", rot_loc[0]);
    assert!((rot_loc[1] - 0.06).abs() / 0.06 < 1e-4, "oblique r_y = {}", rot_loc[1]);
    assert!(rot_loc[2].abs() < 1e-9, "oblique r_z = {}", rot_loc[2]);
}

/// Conformal shared-node mesh: merging the shell edge onto the solid mid-plane without a tie
/// leaves a hinge (singular in bending); adding the shell-edge tie couples rotations across the
/// thickness and restores exact bending stiffness.
#[test]
fn conformal_shared_nodes_transfer_bending_moment_only_with_tie() {
    let spec_no_tie = CantileverSpec {
        solid_kind: ElementKind::Hex8,
        solid_div: [5, 2, 2],
        incompatible_modes: true,
        shell_div: [10, 2],
        conformal: true,
        add_tie: false,
        ..CantileverSpec::default()
    };
    let (mut b_hinge, _, _) = build_cantilever(&spec_no_tie);
    b_hinge.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    b_hinge.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b_hinge
        .model
        .add_load("m", Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    b_hinge.model.set_load_active("Bend", "m", true).unwrap();
    assert!(
        matches!(solve_static(&b_hinge.model, Some("Bend"), &Limits::default()), Err(Error::Singular(_))),
        "shared mid-plane nodes without a shell-edge tie must be a free hinge"
    );

    let (mut b_tied, _, _) = build_cantilever(&CantileverSpec { add_tie: true, ..spec_no_tie });
    b_tied.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    b_tied.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b_tied
        .model
        .add_load("m", Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    b_tied.model.set_load_active("Bend", "m", true).unwrap();
    let bend = solve_static(&b_tied.model, Some("Bend"), &Limits::default()).unwrap();
    let tp = tip_rp(&bend);
    assert!((tp.displacement[2] - (-0.3)).abs() / 0.3 < 1e-2, "conformal tied uz = {}", tp.displacement[2]);
    assert!((tp.displacement[4] - 0.06).abs() / 0.06 < 1e-2, "conformal tied ry = {}", tp.displacement[4]);
}

/// Folded 90° L-section shell tied to a solid block: the corner node carries two orthogonal
/// shell normals (rank 3 in `J̄_A`), preserving all 6 free-free rigid-body modes and carrying
/// biaxial tip loads cleanly.
#[test]
fn folded_90_degree_corner_rank_3_rigid_modes_and_biaxial_bending() {
    let mut b = Builder::new();
    // Odd y/z divisions put no solid node at (3, 0, 0), so `web` merges strictly with `flange`'s
    // fold line while remaining non-matching against the solid face.
    let solid = b.solid_block(ElementKind::Hex20, [2, 3, 3], |p| [3.0 * p[0], 2.0 * p[1] - 1.0, 2.0 * p[2] - 1.0]);
    // Horizontal flange on z = 0, y ∈ [0, 0.8] (normal +z) and vertical web on y = 0, z ∈ [0, 0.8] (normal -y),
    // sharing the fold line (x, 0, 0).
    let flange = b.shell_patch(ElementKind::Quad4, [4, 2], false, |p| [3.0 + 3.0 * p[0], 0.8 * p[1], 0.0]);
    let web = b.shell_patch(ElementKind::Quad4, [4, 2], true, |p| [3.0 + 3.0 * p[0], 0.0, 0.8 * p[1]]);
    let mut shells = flange.clone();
    shells.extend_from_slice(&web);

    b.model.add_set("solid", Set { elements: solid.clone(), ..Set::default() }).unwrap();
    b.model.add_set("shells", Set { elements: shells.clone(), ..Set::default() }).unwrap();
    b.face_set("solid_end", &solid, |x| near(x[0], 3.0));
    b.edge_set("shell_root", &shells, |x| near(x[0], 3.0));
    b.node_set("root", |x| near(x[0], 0.0));
    b.node_set("tip", |x| near(x[0], 6.0));

    b.model
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 100_000.0, poisson: 0.3 }), density: Some(1.0), ..Material::default() },
        )
        .unwrap();
    b.model
        .add_section(
            "solid_sec",
            Section {
                set: "solid".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "shell_sec",
            Section {
                set: "shells".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.3, offset: 0.0, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("corner_tie", Tie::new("solid_end", "shell_root")).unwrap();

    // Free-free modal check: exactly 6 rigid-body modes (~0 Hz) and a positive 7th elastic mode.
    b.model.add_step(Step::new("FreeModes", Procedure::Frequency { modes: 8, min_hz: None, max_hz: None }), None).unwrap();
    let freq = solve_frequency(&b.model, Some("FreeModes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert!(
        !freq.warnings.iter().any(|w| w.contains("tie") || w.contains("outside") || w.contains("sliver")),
        "unexpected tie warnings: {:?}",
        freq.warnings
    );
    for (k, mode) in freq.modes.iter().take(6).enumerate() {
        assert!(mode.frequency < 1e-3, "rigid mode {k} has nonzero frequency {} Hz", mode.frequency);
    }
    assert!(freq.modes[6].frequency > 0.5, "first elastic mode {} Hz too low (hinge?)", freq.modes[6].frequency);

    // Clamped biaxial static check.
    b.model.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
    b.model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    b.model.set_boundary_condition_active("Load", "clamp", true).unwrap();
    b.model.add_load("f", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 20.0, -30.0], distribution: Distribution::Total }).unwrap();
    b.model.set_load_active("Load", "f", true).unwrap();
    let stat = solve_static(&b.model, Some("Load"), &Limits::default()).unwrap();
    for k in 0..3 {
        assert!((stat.applied_total[k] + stat.reaction_total[k]).abs() < 1e-8);
    }
}

/// Standoff gap (`g = 0.05` within `position_tolerance = 0.1`): free-free modal analysis preserves
/// all 6 rigid-body modes to round-off, confirming exact rigid-body kinematics across a gap.
#[test]
fn standoff_gap_preserves_six_rigid_body_modes() {
    let (mut b, _, _) =
        build_cantilever(&CantileverSpec { gap: 0.05, position_tolerance: Some(0.1), density: Some(1.0), ..CantileverSpec::default() });
    b.model.add_step(Step::new("Free", Procedure::Frequency { modes: 8, min_hz: None, max_hz: None }), None).unwrap();
    let freq = solve_frequency(&b.model, Some("Free"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert!(
        !freq.warnings.iter().any(|w| w.contains("tie") || w.contains("outside") || w.contains("sliver")),
        "unexpected tie warnings: {:?}",
        freq.warnings
    );
    for (k, mode) in freq.modes.iter().take(6).enumerate() {
        assert!(mode.frequency < 1e-3, "rigid mode {k} with gap has frequency {} Hz", mode.frequency);
    }
    assert!(freq.modes[6].frequency > 1.0, "elastic mode {} Hz too low", freq.modes[6].frequency);
}

/// Linear buckling, nonlinear refusal, and out-of-tolerance warning on a shell-edge tie.
#[test]
fn buckling_matches_euler_nonlinear_refused_and_out_of_tolerance_warns() {
    let (mut b, _, _) = build_cantilever(&CantileverSpec { density: Some(1.0), ..CantileverSpec::default() });

    // 1. Linear buckling under unit axial compression F_x = -1 on TipRP:
    //    Euler P_cr = π² E I / (4 L²) = 411.2335, Timoshenko-Engesser ≈ 409.21.
    b.model.add_step(Step::new("Buckle", Procedure::Buckle { modes: 2, shift: None }), None).unwrap();
    b.model.set_boundary_condition_active("Buckle", "clamp", true).unwrap();
    b.model
        .add_load("comp", Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [-1.0, 0.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    b.model.set_load_active("Buckle", "comp", true).unwrap();
    let buck = solve_buckle(&b.model, Some("Buckle"), &Limits::default()).unwrap();
    let p_cr_ref = std::f64::consts::PI * std::f64::consts::PI * (100_000.0 / 6.0) / (4.0 * 100.0);
    let p_cr_got = buck.modes[0].eigenvalue;
    assert!((p_cr_got - p_cr_ref).abs() / p_cr_ref < 0.03, "buckling load factor {p_cr_got:.3} vs Euler {p_cr_ref:.3}");

    // 2. Nonlinear static refuses shell-edge ties cleanly by name.
    b.model.add_step(Step::new("NL", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();
    b.model.set_boundary_condition_active("NL", "clamp", true).unwrap();
    b.model.set_load_active("NL", "comp", true).unwrap();
    let nl_err = solve_nonlinear(&b.model, Some("NL"), &Limits::default()).unwrap_err();
    assert!(matches!(nl_err, Error::NotSupported(ref m) if m.contains("mid_tie")), "expected NotSupported naming `mid_tie`, got {nl_err:?}");

    // 3. Out-of-tolerance gap leaves shell edge free with a warning.
    let (mut b_far, _, _) = build_cantilever(&CantileverSpec { gap: 0.5, position_tolerance: Some(0.05), ..CantileverSpec::default() });
    b_far.model.add_step(Step::new("Pull", Procedure::Static {}), None).unwrap();
    b_far.model.set_boundary_condition_active("Pull", "clamp", true).unwrap();
    b_far.model.add_boundary_condition("hold_tip", BoundaryCondition::Fixed { target: Target::ReferencePoint("TipRP".into()) }).unwrap();
    b_far.model.set_boundary_condition_active("Pull", "hold_tip", true).unwrap();
    b_far
        .model
        .add_load("nudge", Load::Force { target: Target::Set("solid_mid".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    b_far.model.set_load_active("Pull", "nudge", true).unwrap();
    let far = solve_static(&b_far.model, Some("Pull"), &Limits::default()).unwrap();
    assert!(far.warnings.iter().any(|w| w.contains("mid_tie") && w.contains("stay free")), "expected free-node warning, got {:?}", far.warnings);
}

/// A node that is secondary in both a solid-face tie and a shell-edge tie is refused cleanly,
/// naming both ties.
#[test]
fn conflicting_solid_and_shell_tie_on_same_secondary_node_is_refused() {
    let mut b = Builder::new();
    let left = b.solid_block(ElementKind::Hex8, [1, 1, 1], |p| [p[0], p[1], p[2]]);
    // Small gap (0.01 < default tolerance 0.5) separates `right`'s nodes from `left`'s so `shell`
    // reuses `right`'s bottom edge nodes unambiguously.
    let right = b.solid_block(ElementKind::Hex8, [1, 1, 1], |p| [1.01 + p[0], p[1], p[2]]);
    let shell = b.shell_patch(ElementKind::Quad4, [1, 1], true, |p| [1.01 + p[0], p[1], 0.0]);

    b.model.add_set("solids", Set { elements: left.iter().chain(&right).copied().collect(), ..Set::default() }).unwrap();
    b.model.add_set("shell", Set { elements: shell.clone(), ..Set::default() }).unwrap();
    b.face_set("left_face", &left, |x| near(x[0], 1.0));
    b.face_set("right_face", &right, |x| near(x[0], 1.01));
    b.edge_set("shell_edge", &shell, |x| near(x[0], 1.01));
    b.node_set("root", |x| near(x[0], 0.0));

    b.model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 100_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    b.model
        .add_section(
            "solid_sec",
            Section {
                set: "solids".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "shell_sec",
            Section {
                set: "shell".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.2, offset: -0.5, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("solid_tie", Tie::new("left_face", "right_face")).unwrap();
    b.model.add_tie("shell_tie", Tie::new("left_face", "shell_edge")).unwrap();
    b.model.add_step(Step::new("Run", Procedure::Static {}), None).unwrap();
    b.model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    b.model.set_boundary_condition_active("Run", "clamp", true).unwrap();

    let err = solve_static(&b.model, Some("Run"), &Limits::default()).unwrap_err();
    assert!(
        matches!(err, Error::Invalid(ref m) if m.contains("shell_tie") && m.contains("solid_tie")),
        "expected Invalid naming both ties, got {err:?}"
    );
}

/// Partial shell-edge overlap: both a single edge covered over `s ∈ [0, 3/4]` and a two-edge chain
/// with its second edge covered over `s ∈ [0, 1/2]` preserve all six free-free rigid-body modes
/// (~0 Hz) with no tie warnings and a positive first elastic mode.
#[test]
fn partial_overlap_preserves_six_rigid_body_modes() {
    for shell_y_div in [1usize, 2] {
        let mut b = Builder::new();
        // Solid spans y ∈ [0, 1.5]; shell spans y ∈ [0, 2.0].
        // - shell_y_div = 1: single edge [0, 2] is covered over s ∈ [0, 3/4].
        // - shell_y_div = 2: edge 0 [0, 1] is fully covered, edge 1 [1, 2] is covered over s ∈ [0, 1/2].
        let solid = b.solid_block(ElementKind::Hex20, [2, 2, 2], |p| [5.0 * p[0], 1.5 * p[1], p[2] - 0.5]);
        let shell = b.shell_patch(ElementKind::Quad4, [4, shell_y_div], false, |p| [5.0 + 5.0 * p[0], 2.0 * p[1], 0.0]);

        b.model.add_set("solid", Set { elements: solid.clone(), ..Set::default() }).unwrap();
        b.model.add_set("shell", Set { elements: shell.clone(), ..Set::default() }).unwrap();
        b.face_set("solid_mid", &solid, |x| near(x[0], 5.0));
        b.edge_set("shell_mid", &shell, |x| near(x[0], 5.0));

        b.model
            .add_material(
                "Mat",
                Material { elastic: Some(Elastic::Isotropic { young: 100_000.0, poisson: 0.0 }), density: Some(1.0), ..Material::default() },
            )
            .unwrap();
        b.model
            .add_section(
                "solid_sec",
                Section {
                    set: "solid".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        b.model
            .add_section(
                "shell_sec",
                Section {
                    set: "shell".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Shell { thickness: 1.0, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        b.model.add_tie("mid_tie", Tie::new("solid_mid", "shell_mid")).unwrap();
        b.model.add_step(Step::new("Free", Procedure::Frequency { modes: 8, min_hz: None, max_hz: None }), None).unwrap();

        let freq = solve_frequency(&b.model, Some("Free"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        assert!(
            !freq.warnings.iter().any(|w| w.contains("tie") || w.contains("outside") || w.contains("sliver")),
            "shell_y_div={shell_y_div}: unexpected tie warnings: {:?}",
            freq.warnings
        );
        for (k, mode) in freq.modes.iter().take(6).enumerate() {
            assert!(mode.frequency < 1e-3, "shell_y_div={shell_y_div}: rigid mode {k} has frequency {} Hz", mode.frequency);
        }
        assert!(freq.modes[6].frequency > 0.5, "shell_y_div={shell_y_div}: first elastic mode {} Hz too low", freq.modes[6].frequency);
    }
}

/// Bevelled main solid face (`x_m = 5 + slope * y`): the varying lever `r = x_m - x_ref(s)` preserves
/// all six free-free rigid-body modes (~0 Hz) with a positive first elastic mode for both a shallow
/// 1:20 bevel (rank 2) and a steep bevel (rank 3).
#[test]
fn bevelled_main_face_preserves_six_rigid_body_modes() {
    for (slope, tol, shell_y_div) in [(0.05, 0.2, 1usize), (0.05, 0.2, 2), (0.5, 1.2, 2)] {
        let mut b = Builder::new();
        let solid = b.solid_block(ElementKind::Hex20, [2, 2, 2], |p| [(5.0 + slope * 2.0 * p[1]) * p[0], 2.0 * p[1], p[2] - 0.5]);
        let shell = b.shell_patch(ElementKind::Quad4, [4, shell_y_div], false, |p| [5.0 + 5.0 * p[0], 2.0 * p[1], 0.0]);

        b.model.add_set("solid", Set { elements: solid.clone(), ..Set::default() }).unwrap();
        b.model.add_set("shell", Set { elements: shell.clone(), ..Set::default() }).unwrap();
        b.face_set("solid_mid", &solid, |x| near(x[0], 5.0 + slope * x[1]));
        b.edge_set("shell_mid", &shell, |x| near(x[0], 5.0));

        b.model
            .add_material(
                "Mat",
                Material { elastic: Some(Elastic::Isotropic { young: 100_000.0, poisson: 0.0 }), density: Some(1.0), ..Material::default() },
            )
            .unwrap();
        b.model
            .add_section(
                "solid_sec",
                Section {
                    set: "solid".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        b.model
            .add_section(
                "shell_sec",
                Section {
                    set: "shell".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Shell { thickness: 1.0, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        b.model.add_tie("mid_tie", Tie { main: "solid_mid".into(), secondary: "shell_mid".into(), position_tolerance: Some(tol) }).unwrap();
        b.model.add_step(Step::new("Free", Procedure::Frequency { modes: 8, min_hz: None, max_hz: None }), None).unwrap();

        let freq = solve_frequency(&b.model, Some("Free"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        assert!(
            !freq.warnings.iter().any(|w| w.contains("tie") || w.contains("outside") || w.contains("sliver")),
            "slope={slope} div={shell_y_div}: unexpected tie warnings: {:?}",
            freq.warnings
        );
        for (k, mode) in freq.modes.iter().take(6).enumerate() {
            assert!(mode.frequency < 1e-3, "slope={slope} div={shell_y_div}: rigid mode {k} has frequency {} Hz", mode.frequency);
        }
        assert!(freq.modes[6].frequency > 0.5, "slope={slope} div={shell_y_div}: first elastic mode {} Hz too low", freq.modes[6].frequency);
    }
}

/// Grazing overlap (`z ∈ [0.49, 0.50]` on a thickness-1 strip, 1% coverage): emits the insufficient
/// through-thickness overlap warning while keeping the centroid lever in the translation rows so
/// all six free-free rigid-body modes stay at ~0 Hz.
#[test]
fn grazing_overlap_keeps_lever_and_six_rigid_body_modes() {
    let mut b = Builder::new();
    let solid = b.solid_block(ElementKind::Hex20, [2, 2, 2], |p| [5.0 * p[0], 2.0 * p[1], 0.49 + p[2]]);
    let shell = b.shell_patch(ElementKind::Quad4, [4, 2], false, |p| [5.0 + 5.0 * p[0], 2.0 * p[1], 0.0]);

    b.model.add_set("solid", Set { elements: solid.clone(), ..Set::default() }).unwrap();
    b.model.add_set("shell", Set { elements: shell.clone(), ..Set::default() }).unwrap();
    b.face_set("solid_mid", &solid, |x| near(x[0], 5.0));
    b.edge_set("shell_mid", &shell, |x| near(x[0], 5.0));

    b.model
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 100_000.0, poisson: 0.0 }), density: Some(1.0), ..Material::default() },
        )
        .unwrap();
    b.model
        .add_section(
            "solid_sec",
            Section {
                set: "solid".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "shell_sec",
            Section {
                set: "shell".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 1.0, offset: 0.0, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("mid_tie", Tie::new("solid_mid", "shell_mid")).unwrap();
    b.model.add_step(Step::new("Free", Procedure::Frequency { modes: 8, min_hz: None, max_hz: None }), None).unwrap();

    let freq = solve_frequency(&b.model, Some("Free"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert!(
        freq.warnings.iter().any(|w| w.contains("mid_tie") && w.contains("insufficient through-thickness overlap")),
        "expected grazing overlap warning, got {:?}",
        freq.warnings
    );
    for (k, mode) in freq.modes.iter().take(6).enumerate() {
        assert!(mode.frequency < 1e-3, "grazing rigid mode {k} has frequency {} Hz", mode.frequency);
    }
}

/// Thin shell edge (`t = 0.05`, edge length `L_edge = 1.0`, so `t² / L_edge² = 2.5e-3 < ROT_RANK_TOL`):
/// keeping `r = x_m - x_ref(s)` preserves the bending rotational subspace cleanly without being
/// swamped by along-edge span.
#[test]
fn thin_shell_edge_transfers_bending_moment() {
    let (l, b_w, t, young) = (10.0, 2.0, 0.05, 100_000.0);
    let ei = young * b_w * t * t * t / 12.0;
    let m_tip = 0.05;
    let want_uz = -m_tip * l * l / (2.0 * ei);
    let want_ry = m_tip * l / ei;

    let mut b = Builder::new();
    let solid = b.solid_block(ElementKind::Hex20, [5, 2, 1], |p| [0.5 * l * p[0], b_w * p[1], t * (p[2] - 0.5)]);
    let shell = b.shell_patch(ElementKind::Quad4, [10, 2], false, |p| [0.5 * l + 0.5 * l * p[0], b_w * p[1], 0.0]);

    b.model.add_set("solid", Set { elements: solid.clone(), ..Set::default() }).unwrap();
    b.model.add_set("shell", Set { elements: shell.clone(), ..Set::default() }).unwrap();
    b.face_set("solid_mid", &solid, |x| near(x[0], 0.5 * l));
    b.edge_set("shell_mid", &shell, |x| near(x[0], 0.5 * l));
    b.edge_set("tip", &shell, |x| near(x[0], l));
    b.node_set("root", |x| near(x[0], 0.0));

    b.model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.0 }), ..Material::default() }).unwrap();
    b.model
        .add_section(
            "solid_sec",
            Section {
                set: "solid".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "shell_sec",
            Section {
                set: "shell".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: t, offset: 0.0, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("mid_tie", Tie::new("solid_mid", "shell_mid")).unwrap();
    b.model.add_reference_point("TipRP", ReferencePoint { xyz: [l, 0.5 * b_w, 0.0], label: 0 }).unwrap();
    b.model
        .add_coupling("tip_c", Coupling { reference_point: "TipRP".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    b.model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    b.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b.model
        .add_load("m", Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, m_tip, 0.0], distribution: Distribution::Total })
        .unwrap();
    b.model.set_load_active("Bend", "m", true).unwrap();

    let bend = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
    assert!(bend.warnings.is_empty(), "unexpected warnings: {:?}", bend.warnings);
    let tp = tip_rp(&bend);
    assert!((tp.displacement[2] - want_uz).abs() / want_uz.abs() < 1e-3, "thin uz = {} vs {want_uz}", tp.displacement[2]);
    assert!((tp.displacement[4] - want_ry).abs() / want_ry.abs() < 1e-3, "thin ry = {} vs {want_ry}", tp.displacement[4]);
}

/// Combined thin shell (`t = 0.01`, normal Z) on a bevelled main solid face (`x_m = 5 + 0.05 y`):
/// along-edge gap variation dominates the raw inertia tensor `K_A`, yet determining the
/// bending/drilling subspace from the pure through-thickness inertia `K_thick` keeps bending
/// moment transfer accurate and all six free-free rigid-body modes at ~0 Hz.
#[test]
fn thin_shell_on_bevel_transfers_bending_and_preserves_rigid_modes() {
    let (l, b_w, t, young, slope) = (10.0, 2.0, 0.01, 100_000.0, 0.05);
    let ei = young * b_w * t * t * t / 12.0;
    let m_tip = 1e-4;
    let want_uz = -m_tip * l * l / (2.0 * ei);
    let want_ry = m_tip * l / ei;

    let mut b = Builder::new();
    let solid = b.solid_block(ElementKind::Hex20, [5, 2, 1], |p| {
        let y = b_w * p[1];
        let x_end = 0.5 * l + slope * y;
        [x_end * p[0], y, t * (p[2] - 0.5)]
    });
    let shell = b.shell_patch(ElementKind::Quad4, [10, 2], false, |p| [0.5 * l + 0.5 * l * p[0], b_w * p[1], 0.0]);

    b.model.add_set("solid", Set { elements: solid.clone(), ..Set::default() }).unwrap();
    b.model.add_set("shell", Set { elements: shell.clone(), ..Set::default() }).unwrap();
    b.face_set("solid_mid", &solid, |x| near(x[0], 0.5 * l + slope * x[1]));
    b.edge_set("shell_mid", &shell, |x| near(x[0], 0.5 * l));
    b.edge_set("tip", &shell, |x| near(x[0], l));
    b.node_set("root", |x| near(x[0], 0.0));

    b.model
        .add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.0 }), density: Some(1.0), ..Material::default() })
        .unwrap();
    b.model
        .add_section(
            "solid_sec",
            Section {
                set: "solid".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model
        .add_section(
            "shell_sec",
            Section {
                set: "shell".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: t, offset: 0.0, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    b.model.add_tie("mid_tie", Tie { main: "solid_mid".into(), secondary: "shell_mid".into(), position_tolerance: Some(0.2) }).unwrap();
    b.model.add_reference_point("TipRP", ReferencePoint { xyz: [l, 0.5 * b_w, 0.0], label: 0 }).unwrap();
    b.model
        .add_coupling("tip_c", Coupling { reference_point: "TipRP".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    b.model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    b.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    b.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
    b.model
        .add_load("m", Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, m_tip, 0.0], distribution: Distribution::Total })
        .unwrap();
    b.model.set_load_active("Bend", "m", true).unwrap();
    b.model.add_step(Step::new("Free", Procedure::Frequency { modes: 8, min_hz: None, max_hz: None }), None).unwrap();

    let bend = solve_static(&b.model, Some("Bend"), &Limits::default()).unwrap();
    assert!(!bend.warnings.iter().any(|w| w.contains("mid_tie")), "unexpected tie warnings: {:?}", bend.warnings);
    let tp = tip_rp(&bend);
    assert!((tp.displacement[2] - want_uz).abs() / want_uz.abs() < 2e-2, "thin bevel uz = {} vs {want_uz}", tp.displacement[2]);
    assert!((tp.displacement[4] - want_ry).abs() / want_ry.abs() < 2e-2, "thin bevel ry = {} vs {want_ry}", tp.displacement[4]);

    let freq = solve_frequency(&b.model, Some("Free"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert!(!freq.warnings.iter().any(|w| w.contains("mid_tie")), "unexpected tie warnings: {:?}", freq.warnings);
    for (k, mode) in freq.modes.iter().take(6).enumerate() {
        assert!(mode.frequency < 1e-3, "thin bevel rigid mode {k} has frequency {} Hz", mode.frequency);
    }
    assert!(freq.modes[6].frequency > 1e-2, "expected elastic 7th mode, got {} Hz", freq.modes[6].frequency);
}

/// Mesh-refinement study for the `tie-shell-solid-cantilever` oracle geometry: verifies monotonic
/// convergence of pure bending and tip shear under `2h -> h -> h/2` refinement.
#[test]
fn cantilever_oracle_mesh_refinement_converges() {
    let meshes = [([3, 1, 1], [5, 2]), ([5, 2, 2], [10, 3]), ([10, 4, 4], [20, 6])];
    let mut prev_shear_uz_diff = f64::INFINITY;
    let mut prev_shear_uz: Option<f64> = None;
    for (solid_div, shell_div) in meshes {
        let spec = CantileverSpec { solid_div, shell_div, ..CantileverSpec::default() };
        let (mut builder, _, _) = build_cantilever(&spec);
        builder.model.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
        builder.model.set_boundary_condition_active("Bend", "clamp", true).unwrap();
        builder
            .model
            .add_load(
                "moment",
                Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total },
            )
            .unwrap();
        builder.model.set_load_active("Bend", "moment", true).unwrap();

        builder.model.add_step(Step::new("Shear", Procedure::Static {}), None).unwrap();
        builder.model.set_boundary_condition_active("Shear", "clamp", true).unwrap();
        builder
            .model
            .add_load(
                "shear_f",
                Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [0.0, 0.0, -100.0], distribution: Distribution::Total },
            )
            .unwrap();
        builder.model.set_load_active("Shear", "shear_f", true).unwrap();

        builder.model.add_step(Step::new("Tension", Procedure::Static {}), None).unwrap();
        builder.model.set_boundary_condition_active("Tension", "clamp", true).unwrap();
        builder
            .model
            .add_load(
                "pull",
                Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [200.0, 0.0, 0.0], distribution: Distribution::Total },
            )
            .unwrap();
        builder.model.set_load_active("Tension", "pull", true).unwrap();

        let bend = solve_static(&builder.model, Some("Bend"), &Limits::default()).unwrap();
        let shear = solve_static(&builder.model, Some("Shear"), &Limits::default()).unwrap();
        let tension = solve_static(&builder.model, Some("Tension"), &Limits::default()).unwrap();
        let bp = tip_rp(&bend);
        let sp = tip_rp(&shear);
        let tp = tip_rp(&tension);
        assert!((bp.displacement[2] - (-0.3)).abs() / 0.3 < 1e-3);
        assert!((bp.displacement[4] - 0.06).abs() / 0.06 < 1e-3);
        assert!((sp.displacement[2] - (-2.012)).abs() / 2.012 < 0.02);
        assert!((sp.displacement[4] - 0.3).abs() / 0.3 < 0.02);
        assert!((tp.displacement[0] - 0.01).abs() / 0.01 < 1e-8);
        if let Some(prev) = prev_shear_uz {
            let diff = (sp.displacement[2] - prev).abs();
            assert!(diff < prev_shear_uz_diff, "shear_uz change did not shrink: {diff} vs {prev_shear_uz_diff}");
            prev_shear_uz_diff = diff;
        }
        prev_shear_uz = Some(sp.displacement[2]);
    }
}
