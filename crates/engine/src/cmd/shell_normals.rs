//! Shell normals (#1357, #1358): `mesh.shell.flip` reverses the normals of shell elements and
//! `mesh.shell.orient` makes them agree across shared edges and point one way (out of the volume
//! they enclose, towards a point or an axis, or like a reference element). A shell's normal
//! decides its face 1 and 2 (the sides pressures act on), the side a section's offset and a
//! layup's first ply are measured from, and which of a result's top and bottom is which.
//!
//! Both reverse each element's node order ([`fieldcraft_model::Model::flip_shells`]), keeping
//! mid-side nodes on their edges, and renumber what names its faces and edges (the element faces
//! and edges of sets, the geometry tags), so a pressure on a face stays on the same physical side.
//! Each is one undo step; results solved before go stale, as after any mesh edit. A remesh makes
//! new elements, which take the mesher's orientation again (`mesh.shell` aligns each with its
//! face).

use std::collections::BTreeSet;

use fieldcraft_model::{MAX_ELEMENTS, Model, ShellOrientation, ShellSide};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const ORIENT: CommandSpec = CommandSpec {
    id: "mesh.shell.orient",
    label: "Orient Shell Normals",
    params: r#"{"set"?: "Name" | "elements"?: [labels] (default: every shell element; the elements of plane stress, plane strain and axisymmetric sections are not shells), "normal"?: {"type": "outside"} | {"type": "inside"} | {"type": "towards", "point": [x, y, z]} | {"type": "away_from", "point": [x, y, z]} | {"type": "towards_axis", "point": [x, y, z], "direction": [dx, dy, dz]} | {"type": "away_from_axis", …}, "like"?: element label} — give `normal` or `like`. Makes the normals of the shell elements agree across the edges two of them share (a region stops at T-junctions) and point one way, decided per connected region: out of (`outside`) or into (`inside`) the volume they enclose (openings allowed; a flat region is refused), towards or away from a point or an axis (by the solid angle the region takes up seen from it; a closed region is refused when the point or axis is outside it), or like element `like`, which keeps its own (every region must be joined to it). Each element turned the other way has its node order reversed, mid-side nodes kept on their edges, and the faces and edges sets name are renumbered so loads stay on the same side. Refused, changing nothing, for a one-sided region (a Möbius strip) and when an element to flip has a section with an offset, which is measured along the normal. Reports `flipped` (count), `elements` (the labels flipped, the first 100), `shells` and `regions`"#,
    form: Some(super::forms::SHELL_ORIENT),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: orient,
};

pub const FLIP: CommandSpec = CommandSpec {
    id: "mesh.shell.flip",
    label: "Flip Shell Normals",
    params: r#"{"set"?: "Name" | "elements"?: [labels]} — give one: reverses the normal of each shell element of the set (or each listed element, which must be shells, not elements of plane stress, plane strain or axisymmetric sections): its node order reversed (tri3, quad4, tri6, quad8), mid-side nodes kept on their edges, and the element faces and edges sets name renumbered, so a pressure on a face stays on the same physical side (its face 1 becomes face 2) and the same nodes. Refused for an element whose section has an offset, which is measured along the normal: flipping would move the plate to the other side of its nodes. Flipping twice gives back the mesh as it was. Reports `flipped` (count) and `elements` (the first 100)"#,
    form: Some(super::forms::SHELL_FLIP),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: flip,
};

/// A 2D element that is not of a plane stress, plane strain or axisymmetric section (`planar`).
fn is_shell(model: &Model, planar: &BTreeSet<u32>, label: u32) -> bool {
    !planar.contains(&label) && model.element(label).is_some_and(|e| e.kind.dimension() == 2)
}

/// The shell elements the command acts on: those of `set` (its elements and the elements of its
/// faces, whatever its shell side), the listed `elements` (each must be a shell), or, when `all`
/// and neither is given, every shell element.
fn shells(s: &Session, p: &Value, all: bool) -> Result<Vec<u32>> {
    let set = super::opt::<String>(p, "set")?;
    let listed = p.get("elements").is_some_and(|v| !v.is_null());
    let planar = s.model.continuum_2d_elements();
    let shell = |l: u32| is_shell(&s.model, &planar, l);
    let mut shells: Vec<u32> = match (set, listed) {
        (Some(_), true) => return Err(EngineError::invalid("elements", "give a set or elements, not both")),
        (Some(name), false) => {
            // The set's members, not its side: the side need not be decidable to turn normals.
            let r = s.model.resolve_set_members(&name)?;
            let shells: Vec<u32> = r.elements.iter().copied().chain(r.faces.iter().map(|f| f.element)).filter(|&l| shell(l)).collect();
            if shells.is_empty() {
                return Err(EngineError::invalid("set", format!("set `{name}` holds no shell elements")));
            }
            shells
        }
        (None, true) => {
            let labels = super::labels(p, "elements", MAX_ELEMENTS)?;
            if let Some(l) = labels.iter().find(|&&l| !shell(l)) {
                let what = match s.model.element(*l) {
                    None => "not in the mesh".to_string(),
                    Some(e) if planar.contains(l) => {
                        format!("a {} of a plane stress, plane strain or axisymmetric section, not a shell", e.kind.name())
                    }
                    Some(e) => format!("a {}, not a shell", e.kind.name()),
                };
                return Err(EngineError::invalid("elements", format!("element {l} is {what}")));
            }
            labels
        }
        (None, false) if all => s.model.elements().keys().copied().filter(|&l| shell(l)).collect(),
        (None, false) => return Err(EngineError::Params("give one of `set` or `elements`: the shell elements to flip".into())),
    };
    shells.sort_unstable();
    shells.dedup();
    if shells.is_empty() {
        return Err(EngineError::Params("the mesh has no shell elements (tri3, quad4, tri6, quad8) to orient".into()));
    }
    Ok(shells)
}

/// The reply: what was flipped.
fn report(flipped: &[u32], summary: String) -> Value {
    json!({"flipped": flipped.len(), "elements": flipped.get(..super::LISTED).unwrap_or(flipped), "summary": summary})
}

fn plural(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

fn orient(s: &mut Session, p: &Value) -> Result<Value> {
    let normal = super::opt::<ShellSide>(p, "normal")?;
    let like = p.get("like").filter(|v| !v.is_null()).map(|_| super::label(p, "like")).transpose()?;
    let to = match (normal, like) {
        (Some(side), None) => ShellOrientation::Side(side),
        (None, Some(element)) => ShellOrientation::Like(element),
        (Some(_), Some(_)) => return Err(EngineError::invalid("like", "give `normal` or `like`, not both")),
        (None, None) => return Err(EngineError::Params("give one of `normal` or `like`: the way the normals should point".into())),
    };
    let shells = shells(s, p, true)?;
    let oriented = s.model.shells_to_orient(&shells, &to)?;
    s.model.flip_shells(&oriented.flip)?;
    let mut reply = report(
        &oriented.flip,
        format!(
            "flipped {} of {} shell element{} in {} region{}",
            oriented.flip.len(),
            shells.len(),
            plural(shells.len()),
            oriented.regions,
            plural(oriented.regions)
        ),
    );
    if let Some(o) = reply.as_object_mut() {
        o.insert("shells".into(), json!(shells.len()));
        o.insert("regions".into(), json!(oriented.regions));
    }
    Ok(reply)
}

fn flip(s: &mut Session, p: &Value) -> Result<Value> {
    let shells = shells(s, p, false)?;
    s.model.flip_shells(&shells)?;
    Ok(report(&shells, format!("flipped {} shell element{}", shells.len(), plural(shells.len()))))
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::ElementFace;
    use serde_json::json;

    use crate::Session;

    /// A flat strip of four quad4 shells, the second and fourth numbered the other way (normal
    /// down), and a set naming face 1 of each.
    fn strip(s: &mut Session) {
        for i in 0..5u32 {
            s.execute("mesh.node.add", &json!({"label": 2 * i + 1, "xyz": [i, 0, 0]})).unwrap();
            s.execute("mesh.node.add", &json!({"label": 2 * i + 2, "xyz": [i, 1, 0]})).unwrap();
        }
        for e in 1..=4u32 {
            let (a, b, c, d) = (2 * e - 1, 2 * e + 1, 2 * e + 2, 2 * e);
            let nodes = if e % 2 == 0 { [a, d, c, b] } else { [a, b, c, d] };
            s.execute("mesh.element.add", &json!({"label": e, "kind": "quad4", "nodes": nodes})).unwrap();
        }
        let faces: Vec<_> = (1..=4).map(|e| json!({"element": e, "face": 1})).collect();
        s.execute("model.set.create", &json!({"name": "top", "faces": faces})).unwrap();
    }

    fn face_nodes(s: &Session) -> Vec<Vec<u32>> {
        s.model.set("top").unwrap().faces.iter().map(|f| s.model.face_nodes(*f).unwrap()).collect()
    }

    /// Orienting the strip like its first element flips the second and fourth; the set's faces
    /// then name the same nodes (now as face 2 of those), and an undo puts everything back.
    #[test]
    fn orient_fixes_a_mixed_strip_and_undoes() {
        let mut s = Session::default();
        strip(&mut s);
        let before = s.model.clone();
        let nodes = face_nodes(&s);
        let r = s.execute("mesh.shell.orient", &json!({"like": 1})).unwrap();
        assert_eq!((r["flipped"].clone(), r["elements"].clone(), r["regions"].clone()), (json!(2), json!([2, 4]), json!(1)), "{r}");
        assert_eq!(face_nodes(&s), nodes);
        let faces = &s.model.set("top").unwrap().faces;
        assert!(faces.contains(&ElementFace { element: 2, face: 2 }) && faces.contains(&ElementFace { element: 1, face: 1 }), "{faces:?}");
        let oriented = s.model.clone();
        let r = s.execute("mesh.shell.orient", &json!({"normal": {"type": "towards", "point": [2, 0.5, 3]}})).unwrap();
        assert_eq!(r["flipped"], json!(0), "{r}");
        assert_eq!(s.model, oriented);
        let mut fresh = Session::default();
        strip(&mut fresh);
        fresh.execute("mesh.shell.orient", &json!({"like": 1})).unwrap();
        fresh.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(fresh.model, before, "one undo step");
    }

    /// Flipping a set's shells twice gives back the mesh and the set.
    #[test]
    fn flip_twice_is_the_identity() {
        let mut s = Session::default();
        strip(&mut s);
        let before = s.model.clone();
        let r = s.execute("mesh.shell.flip", &json!({"set": "top"})).unwrap();
        assert_eq!(r["flipped"], json!(4), "{r}");
        assert_ne!(s.model, before);
        s.execute("mesh.shell.flip", &json!({"elements": [1, 2, 3, 4]})).unwrap();
        assert_eq!(s.model, before);
    }

    /// A set whose side cannot be decided (inside a flat strip) still names its shells to flip;
    /// plane stress elements are not shells: orient leaves them out by default and flip refuses
    /// them.
    #[test]
    fn a_set_side_or_planar_elements_do_not_stop_or_join_a_flip() {
        let mut s = Session::default();
        strip(&mut s);
        s.execute("model.set.create", &json!({"name": "flat", "elements": [1, 2, 3, 4], "side": {"type": "inside"}})).unwrap();
        assert!(s.model.resolve_set("flat").is_err(), "a flat strip has no inside");
        let r = s.execute("mesh.shell.flip", &json!({"set": "flat"})).unwrap();
        assert_eq!(r["flipped"], json!(4), "{r}");
        s.execute("model.set.create", &json!({"name": "plate", "elements": [3, 4]})).unwrap();
        s.execute("model.material.create", &json!({"name": "steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute(
            "model.section.create",
            &json!({"name": "plate", "set": "plate", "material": "steel", "kind": {"type": "plane_stress", "thickness": 1}}),
        )
        .unwrap();
        let before = s.model.clone();
        assert!(s.execute("mesh.shell.flip", &json!({"elements": [1, 3]})).is_err());
        assert_eq!(s.model, before);
        let r = s.execute("mesh.shell.orient", &json!({"like": 1})).unwrap();
        assert_eq!((r["shells"].clone(), r["flipped"].clone()), (json!(2), json!(1)), "{r}");
    }

    /// Bad parameters are refused and change nothing.
    #[test]
    fn hostile_params_are_refused() {
        let mut s = Session::default();
        strip(&mut s);
        s.execute("mesh.node.add", &json!({"label": 99, "xyz": [0, 0, 5]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 9, "kind": "rod2", "nodes": [1, 99]})).unwrap();
        let before = s.model.clone();
        for bad in [
            json!({}),
            json!({"elements": []}),
            json!({"elements": [9]}),
            json!({"elements": [12345]}),
            json!({"elements": [0]}),
            json!({"elements": "1"}),
            json!({"elements": [-1]}),
            json!({"elements": [1e300]}),
            json!({"set": "missing"}),
            json!({"set": "top", "elements": [1]}),
            json!({"set": 7}),
        ] {
            assert!(s.execute("mesh.shell.flip", &bad).is_err(), "flip {bad}");
        }
        for bad in [
            json!({}),
            json!({"like": 0}),
            json!({"like": -1}),
            json!({"like": 9}),
            json!({"like": u64::MAX}),
            json!({"like": 1, "normal": {"type": "outside"}}),
            json!({"normal": {"type": "positive"}}),
            json!({"normal": {"type": "outside"}}),
            json!({"normal": {"type": "nope"}}),
            json!({"normal": {"type": "towards"}}),
            json!({"normal": {"type": "towards", "point": [1e308, 0, 0]}}),
            json!({"normal": {"type": "towards", "point": [9, 0.5, 0]}}),
            json!({"normal": {"type": "towards_axis", "point": [0, 0, 0], "direction": [0, 0, 0]}}),
            json!({"normal": "outside"}),
            json!({"like": 1, "elements": [1, 9]}),
        ] {
            assert!(s.execute("mesh.shell.orient", &bad).is_err(), "orient {bad}");
        }
        assert_eq!(s.model, before);
    }
}
