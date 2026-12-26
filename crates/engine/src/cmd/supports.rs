//! `model.boundary_condition.remote`: a remote displacement, the prescribed translations and
//! rotations of a point off the part that a region of it (element faces or nodes) follows, as one
//! command over the definitions that already exist: a reference point at the remote point (or
//! one given), a coupling of the region to it and a displacement boundary condition on it, each
//! named after the command's `name`. A rigid region follows the point through a kinematic
//! coupling (all six directions: the region moves as a rigid body); a deformable one through a
//! distributing coupling (the point moves with the region's best rigid fit, and the region stays
//! free to deform) of its translations and of the rotations the condition holds. Components left
//! `null` stay free; the coupling still ties the region to the point in them.
//!
//! The other supports of #980 are boundary condition types of their own
//! (`model.boundary_condition.create`): `"frictionless"` and `"cylindrical"`.

use fieldcraft_model::{BoundaryCondition, Coupling, CouplingKind, Dofs, ReferencePoint, Target};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const REMOTE: CommandSpec = CommandSpec {
    id: "model.boundary_condition.remote",
    label: "Remote Displacement",
    params: r#"{"name": "Remote", "set": "pad" (the region that follows the point: element faces or nodes), "values": [u1, u2, u3, ur1, ur2, ur3] (the point's translations along X, Y, Z and rotations about them; null leaves one free), "xyz"?: [x, y, z] (the remote point; default the centroid of the region's nodes), "reference_point"?: "RP" (an existing point instead of `xyz`), "behavior"?: "rigid" (default: the region moves rigidly with the point, a kinematic coupling) | "deformable" (the point follows the region's best rigid fit and the region stays free to deform, a distributing coupling)} — makes the reference point `name` (unless one is given), the coupling `name` and the displacement boundary condition `name` on the point, and reports their names; add the boundary condition to the steps (model.step.activate)"#,
    form: Some(super::forms::REMOTE),
    kind: CommandKind::Model,
    requires: &[Requirement::Set],
    run: remote,
};

/// The centroid of a set's nodes: the remote point when none is given.
fn centroid(s: &Session, set: &str) -> Result<[f64; 3]> {
    let nodes = s.model.resolve_set(set)?.nodes;
    let xyz: Vec<[f64; 3]> = nodes.iter().filter_map(|l| s.model.node(*l)).map(|n| n.xyz).collect();
    if xyz.is_empty() {
        return Err(EngineError::Params(format!("set `{set}` has no nodes to place the remote point at: mesh it first, or give `xyz`")));
    }
    let count = xyz.len() as f64;
    let mut sum = [0.0; 3];
    for x in &xyz {
        for k in 0..3 {
            sum[k] += x[k];
        }
    }
    Ok(sum.map(|c| c / count))
}

fn remote(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let set: String = super::req(p, "set")?;
    let values: [Option<f64>; 6] = super::req(p, "values")?;
    let behavior: Option<String> = super::opt(p, "behavior")?;
    let kind = match behavior.as_deref() {
        None | Some("rigid") => CouplingKind::Kinematic,
        Some("deformable") => CouplingKind::Distributing,
        Some(other) => return Err(EngineError::invalid("behavior", format!("is `{other}`: use \"rigid\" or \"deformable\""))),
    };
    let xyz: Option<[f64; 3]> = super::opt(p, "xyz")?;
    let given: Option<String> = super::opt(p, "reference_point")?;
    if s.model.set(&set).is_none() {
        return Err(EngineError::invalid("set", format!("names no set (`{set}`)")));
    }
    let point = match (given, xyz) {
        (Some(_), Some(_)) => return Err(EngineError::invalid("xyz", "give `xyz` or `reference_point`, not both")),
        (Some(rp), None) => {
            if s.model.reference_point(&rp).is_none() {
                return Err(EngineError::invalid("reference_point", format!("names no reference point (`{rp}`)")));
            }
            rp
        }
        (None, at) => {
            let at = match at {
                Some(at) => at,
                None => centroid(s, &set)?,
            };
            s.model.add_reference_point(&name, ReferencePoint { xyz: at, label: 0 })?;
            name.clone()
        }
    };
    // A rigid region follows all six motions; a deformable one is fitted in its translations and
    // in the rotations the condition holds (a region on one line carries no rotation about it).
    let dofs = match kind {
        CouplingKind::Kinematic => Dofs::all(),
        CouplingKind::Distributing => {
            Dofs::from_bits(values.iter().enumerate().fold(0b000_111, |m, (i, v)| if v.is_some() { m | (1 << i) } else { m }))
        }
    };
    s.model.add_coupling(&name, Coupling { reference_point: point.clone(), set, kind, dofs })?;
    s.model.add_boundary_condition(&name, BoundaryCondition::Displacement { target: Target::ReferencePoint(point.clone()), values })?;
    let behavior = if kind == CouplingKind::Kinematic { "rigid" } else { "deformable" };
    Ok(json!({"name": name, "reference_point": point, "coupling": name, "boundary_condition": name, "behavior": behavior}))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::define::tests::tagged_bar;

    /// The 2 × 1 × 1 mm bar of two hex8 elements (nodes 1–12, node (i, y, z) = 1 + 4i + 2y + z),
    /// steel, with the sets `all`, `root` (its x = 0 face), `end` (its x = 2 face), `bottom`
    /// (z = 0), `side` (y = 0) and a static step `Load`, in millimetres, newtons and megapascals.
    fn bar(s: &mut Session) {
        tagged_bar(s);
        let script = json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Bar", "face": "left"}]}},
            {"command": "model.set.create", "params": {"name": "end", "geometry": [{"body": "Bar", "face": "right"}]}},
            {"command": "model.set.create", "params": {"name": "bottom", "faces": [{"element": 1, "face": 1}, {"element": 2, "face": 1}]}},
            {"command": "model.set.create", "params": {"name": "side", "faces": [{"element": 1, "face": 3}, {"element": 2, "face": 3}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}}},
        ]);
        s.run_script(&script).unwrap();
    }

    /// Solve `Load` with `bcs` and `loads` active; every node's displacement (mm) by label, the
    /// largest von Mises stress (MPa) and the reply of the probe.
    fn solve(s: &mut Session, bcs: &[&str], loads: &[&str]) -> (Vec<[f64; 3]>, f64) {
        s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": bcs, "loads": loads, "active": true})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": (1..=12).collect::<Vec<u32>>()})).unwrap();
        let u = probe["nodes"].as_array().unwrap().iter().map(|n| [0, 1, 2].map(|k| n["displacement"][k].as_f64().unwrap())).collect();
        (u, probe["max_von_mises"]["value"].as_f64().unwrap())
    }

    /// The reaction (forces N, then moments N·mm) at reference point `name`.
    fn reaction(s: &mut Session, name: &str) -> [f64; 6] {
        let label = s.model.reference_point(name).unwrap().label;
        let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [label]})).unwrap();
        serde_json::from_value(probe["nodes"][0]["reaction"].clone()).unwrap()
    }

    /// The node (i, y, z) of the bar: its position in mm.
    fn position(label: usize) -> [f64; 3] {
        let n = label - 1;
        [(n / 4) as f64, ((n % 4) / 2) as f64, (n % 2) as f64]
    }

    /// The command makes a point at the region's centroid (or uses the one given), a kinematic or
    /// distributing coupling and a displacement condition, all named after it, in SI.
    #[test]
    fn a_remote_displacement_is_a_point_a_coupling_and_a_condition() {
        let mut s = Session::default();
        bar(&mut s);
        let r =
            s.execute("model.boundary_condition.remote", &json!({"name": "Grip", "set": "end", "values": [0.5, 0, 0, null, null, null]})).unwrap();
        assert_eq!(r, json!({"name": "Grip", "reference_point": "Grip", "coupling": "Grip", "boundary_condition": "Grip", "behavior": "rigid"}));
        // The end face x = 2 mm: its four nodes' centroid (2, 0.5, 0.5) mm, in metres.
        let at = s.model.reference_point("Grip").unwrap().xyz;
        for (got, want) in at.iter().zip([2e-3, 5e-4, 5e-4]) {
            assert!((got - want).abs() < 1e-15, "{at:?}");
        }
        let c = s.model.coupling("Grip").unwrap();
        assert_eq!((c.reference_point.as_str(), c.set.as_str(), c.kind, c.dofs), ("Grip", "end", CouplingKind::Kinematic, Dofs::all()));
        let Some(BoundaryCondition::Displacement { target, values }) = s.model.boundary_condition("Grip") else { panic!("a displacement") };
        assert_eq!(target, &Target::ReferencePoint("Grip".into()));
        assert!((values[0].unwrap() - 5e-4).abs() < 1e-18 && values[1] == Some(0.0) && values[3..].iter().all(Option::is_none), "{values:?}");

        // An existing point, deformable: the coupling ties the translations and the rotation held.
        s.execute("model.reference_point.create", &json!({"name": "Far", "xyz": [10, 0.5, 0.5]})).unwrap();
        let p =
            json!({"name": "Soft", "set": "end", "reference_point": "Far", "behavior": "deformable", "values": [null, null, 0.1, 0.01, null, null]});
        let r = s.execute("model.boundary_condition.remote", &p).unwrap();
        assert_eq!((r["reference_point"].as_str(), r["behavior"].as_str()), (Some("Far"), Some("deformable")));
        assert!(s.model.reference_point("Soft").is_none(), "no point of its own");
        let c = s.model.coupling("Soft").unwrap();
        assert_eq!((c.kind, c.dofs.list()), (CouplingKind::Distributing, vec![1, 2, 3, 4]));
        assert_eq!(s.model.boundary_condition("Soft").unwrap().target(), &Target::ReferencePoint("Far".into()));
    }

    /// Wrong parameters are refused and change nothing.
    #[test]
    fn hostile_params_change_nothing() {
        let mut s = Session::default();
        bar(&mut s);
        s.execute("model.reference_point.create", &json!({"name": "RP", "xyz": [3, 0.5, 0.5]})).unwrap();
        s.execute("model.boundary_condition.remote", &json!({"name": "Taken", "set": "end", "values": [0, 0, 0, 0, 0, 0]})).unwrap();
        let model = s.model.clone();
        let free = json!([0, 0, 0, null, null, null]);
        for p in [
            json!({"name": "R", "set": "end", "values": free, "xyz": [3, 0, 0], "reference_point": "RP"}),
            json!({"name": "R", "set": "end", "values": free, "reference_point": "Nope"}),
            json!({"name": "R", "set": "end", "values": free, "behavior": "floppy"}),
            json!({"name": "R", "set": "end", "values": [null, null, null, null, null, null]}),
            json!({"name": "R", "set": "nope", "values": free}),
            json!({"name": "R", "set": "end", "values": [0, 0, 0]}),
            json!({"name": "R", "set": "end", "values": free, "xyz": [1e300, 0, 0]}),
            json!({"name": "Taken", "set": "end", "values": free}),
            json!({"name": "1R", "set": "end", "values": free}),
            json!({"set": "end", "values": free}),
        ] {
            assert!(s.execute("model.boundary_condition.remote", &p).is_err(), "{p}");
            assert_eq!(s.model, model, "{p}");
        }
    }

    /// A rigid remote displacement of a body held by nothing else: a translation moves every node
    /// by it, with no stress and no reaction; a small rotation θ about the remote point moves
    /// every node by θ × (x − x_r). Here θ = 1e-3 rad about Z at x_r = (2, 0.5, 0.5) mm: node 1 at
    /// (0, 0, 0) moves by (0.5e-3, −2e-3, 0) mm.
    #[test]
    fn a_rigid_remote_displacement_moves_a_free_body_rigidly() {
        let mut s = Session::default();
        bar(&mut s);
        s.execute("model.boundary_condition.remote", &json!({"name": "Move", "set": "end", "values": [0.5, 0.2, -0.1, 0, 0, 0]})).unwrap();
        let (u, stress) = solve(&mut s, &["Move"], &[]);
        for (i, u) in u.iter().enumerate() {
            assert!((u[0] - 0.5).abs() < 1e-12 && (u[1] - 0.2).abs() < 1e-12 && (u[2] + 0.1).abs() < 1e-12, "node {}: {u:?}", i + 1);
        }
        assert!(stress < 1e-6, "{stress} MPa");
        assert!(reaction(&mut s, "Move").iter().all(|r| r.abs() < 1e-9), "{:?}", reaction(&mut s, "Move"));

        let mut s = Session::default();
        bar(&mut s);
        let theta = 1e-3;
        s.execute("model.boundary_condition.remote", &json!({"name": "Turn", "set": "end", "values": [0, 0, 0, 0, 0, theta]})).unwrap();
        let (u, stress) = solve(&mut s, &["Turn"], &[]);
        let xr = [2.0, 0.5, 0.5];
        for (i, u) in u.iter().enumerate() {
            let x = position(i + 1);
            // θ × r with θ = (0, 0, θ): (−θ r_y, θ r_x, 0).
            let want = [-theta * (x[1] - xr[1]), theta * (x[0] - xr[0]), 0.0];
            assert!((0..3).all(|k| (u[k] - want[k]).abs() < 1e-12), "node {}: {u:?} vs {want:?}", i + 1);
        }
        assert!((u[0][0] - 0.5e-3).abs() < 1e-12 && (u[0][1] + 2e-3).abs() < 1e-12, "{:?}", u[0]);
        assert!(stress < 1e-6, "{stress} MPa");
    }

    /// The end held in all six directions by a remote point, rigidly or deformably, the root
    /// pressed by 2 MPa over its 1 mm²: the point's reaction balances the 2 N push along X, and
    /// the push's line passes through the point (y = z = 0.5 mm), so no moment.
    #[test]
    fn a_remote_point_balances_the_load_rigid_or_deformable() {
        for behavior in ["rigid", "deformable"] {
            let mut s = Session::default();
            bar(&mut s);
            let p = json!({"name": "Hold", "set": "end", "behavior": behavior, "values": [0, 0, 0, 0, 0, 0]});
            s.execute("model.boundary_condition.remote", &p).unwrap();
            s.execute("model.load.create", &json!({"name": "Push", "type": "pressure", "set": "root", "magnitude": 2})).unwrap();
            solve(&mut s, &["Hold"], &["Push"]);
            let r = reaction(&mut s, "Hold");
            assert!((r[0] + 2.0).abs() < 1e-9 && r[1..].iter().all(|c| c.abs() < 1e-9), "{behavior}: {r:?}");
        }
    }

    /// Frictionless supports on the bar's x = 0, y = 0 and z = 0 faces and a pressure p = 2 MPa on
    /// its end: uniaxial stress, u_x = −p x / E, u_y = ν p y / E, u_z = ν p z / E (E = 210000 MPa,
    /// ν = 0.3): the end moves by −1.904762e-5 mm, the far side by 2.857143e-6 mm. A cylindrical
    /// support of the root about the bar's axis (X through (0, 0.5, 0.5)) holding all three
    /// components at zero clamps it as `fixed` does, to round-off.
    #[test]
    fn frictionless_and_cylindrical_supports_through_commands() {
        let (young, nu, p) = (210000.0, 0.3, 2.0);
        let mut s = Session::default();
        bar(&mut s);
        for (name, set) in [("SlideX", "root"), ("SlideY", "side"), ("SlideZ", "bottom")] {
            s.execute("model.boundary_condition.create", &json!({"name": name, "type": "frictionless", "target": {"set": set}})).unwrap();
        }
        s.execute("model.load.create", &json!({"name": "Pull", "type": "pressure", "set": "end", "magnitude": p})).unwrap();
        let (u, _) = solve(&mut s, &["SlideX", "SlideY", "SlideZ"], &["Pull"]);
        for (i, u) in u.iter().enumerate() {
            let x = position(i + 1);
            let want = [-p * x[0] / young, nu * p * x[1] / young, nu * p * x[2] / young];
            assert!((0..3).all(|k| (u[k] - want[k]).abs() < 1e-14), "node {}: {u:?} vs {want:?}", i + 1);
        }

        let clamped = |bc: Value| {
            let mut s = Session::default();
            bar(&mut s);
            s.execute("model.boundary_condition.create", &bc).unwrap();
            s.execute("model.load.create", &json!({"name": "Shear", "type": "pressure", "set": "bottom", "magnitude": 1})).unwrap();
            solve(&mut s, &["Root"], &["Shear"]).0
        };
        let fixed = clamped(json!({"name": "Root", "type": "fixed", "target": {"set": "root"}}));
        let pinned = clamped(json!({"name": "Root", "type": "cylindrical", "target": {"set": "root"}, "origin": [0, 0.5, 0.5], "axis": [1, 0, 0],
            "radial": 0, "axial": 0, "tangential": 0}));
        let scale = fixed.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        let diff = fixed.iter().flatten().zip(pinned.iter().flatten()).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(scale > 0.0 && diff < 1e-10 * scale, "{diff} of {scale}");
    }

    /// A one-sided support through the commands, in mm and N: the bar of #1849, 100 × 20 × 20, one
    /// end against the stop, the other on springs of 100 N/mm. Pulled with 1000 N it moves by 10 mm
    /// and leaves no reaction; pushed across a gap of 0.5 mm it presses with (1000 − 50) N less the
    /// springs' share, EA/L / (EA/L + 100). A static step refuses the support, and says what to use.
    #[test]
    fn a_one_sided_support_through_commands() {
        let model = |pressure: f64, gap: f64, procedure: &str| {
            let mut s = Session::default();
            let script = json!([
                {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
                {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8", "corners": [[0,0,0],[100,0,0],[100,20,0],[0,20,0],[0,0,20],[100,0,20],[100,20,20],[0,20,20]],
                    "divisions": [5, 2, 2], "faces": {"6": "root", "4": "tip", "3": "side", "1": "bottom"}}},
                {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Bar", "face": "root"}]}},
                {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Bar", "face": "tip"}]}},
                {"command": "model.set.create", "params": {"name": "side", "geometry": [{"body": "Bar", "face": "side"}]}},
                {"command": "model.set.create", "params": {"name": "bottom", "geometry": [{"body": "Bar", "face": "bottom"}]}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.0}}},
                {"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "SideY", "type": "frictionless", "target": {"set": "side"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "BottomZ", "type": "frictionless", "target": {"set": "bottom"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "Wall", "type": "one_sided", "target": {"set": "root"}, "gap": gap}},
                {"command": "model.spring.create", "params": {"name": "SpringX", "type": "spring", "stiffness": 100.0 / 9.0, "first": {"set": "tip"}, "direction": {"dof": 1}}},
                {"command": "model.load.create", "params": {"name": "Press", "type": "pressure", "set": "tip", "magnitude": pressure}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": procedure}, "boundary_conditions": ["SideY", "BottomZ", "Wall"], "loads": ["Press"]}},
            ]);
            s.run_script(&script).unwrap();
            s
        };
        let axial = 210_000.0 * 400.0 / 100.0;
        for (pressure, gap, moved, force) in [(-2.5, 0.0, 10.0, 0.0), (2.5, 0.5, -0.5, 950.0 * axial / (axial + 100.0))] {
            let mut s = model(pressure, gap, "nonlinear_static");
            let r = s.execute("solve.nonlinear", &json!({"step": "Load"})).unwrap();
            let wall = r["contacts"].as_array().unwrap().iter().find(|c| c["name"] == "Wall").unwrap();
            let total = wall["force"][0].as_f64().unwrap();
            assert!((total - force).abs() < 1e-2, "{total} vs {force}");
            let p = s.execute("solve.probe", &json!({"step": "Load", "set": "root"})).unwrap();
            let nodes = p["nodes"].as_array().unwrap();
            let held: f64 = nodes.iter().map(|n| n["reaction"][0].as_f64().unwrap()).sum();
            assert!((held - force).abs() < 1e-2, "{held} vs {force}");
            for n in nodes {
                assert!((n["displacement"][0].as_f64().unwrap() - moved).abs() < 1e-3, "{n}");
                assert_eq!(n["contact"][0]["status"], if force == 0.0 { "open" } else { "closed" }, "{n}");
            }
        }
        let e = model(2.5, 0.0, "static").execute("solve.static", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(e.contains("`Wall`") && e.contains("one-sided") && e.contains("nonlinear_static"), "{e}");
    }
}
