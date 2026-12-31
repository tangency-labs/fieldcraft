//! `model.coordinate_system.create|edit|delete`: named rectangular and cylindrical axes
//! (`fieldcraft_model::coordinate_systems`).
//!
//! A system is given by its origin and axis, or taken from a face of the open design: the axis of
//! a cylindrical face for a cylindrical system, the centre and outward normal of a flat face for a
//! rectangular one. The face is kept with the system: [`follow_design`] places it again whenever
//! the design is opened or cut again, and [`placed`], which whoever uses a system goes through,
//! refuses by name one whose face is gone or has another shape, instead of using it where it was.

use fieldcraft_geometry::{Design, FaceSurface, Shape, partition::base_name};
use fieldcraft_model::{CoordinateSystem, CoordinateSystemKind, Entity, GeometryRef, Model};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CREATE: CommandSpec = CommandSpec {
    id: "model.coordinate_system.create",
    label: "Coordinate System",
    params: r#"{"name": "Bore", "type": "rectangular" | "cylindrical", "origin"?: [0, 0, 0], "axis"?: [0, 0, 1] (axis 3, z; any length), "zero"?: [1, 0, 0] (axis 1, x, of a rectangular system; where θ = 0 is in a cylindrical one; only its part perpendicular to the axis counts; default: the first of X, Y, Z farthest from the axis), "face"?: {"body": "Hub", "face": "F3:bore"} (take the origin and the axis from a face of the open design: a cylindrical face for a cylindrical system, a flat one and its outward normal for a rectangular one; `origin` is then not used, and `axis`, when given, only says which way along the face's axis is positive)} — a named right-handed coordinate system, fixed in space: axes 1, 2, 3 are x, y, z, or r, θ, z with θ = z × r. One taken from a face is placed again when the design changes. Replies with its origin and its unit directions"#,
    form: Some(super::forms::COORDINATE_SYSTEM),
    kind: CommandKind::Model,
    requires: &[],
    run: |s, p| {
        let (name, system) = read(s, p)?;
        s.model.add_coordinate_system(&name, system)?;
        reply(s, &name)
    },
};

pub const EDIT: CommandSpec = CommandSpec {
    id: "model.coordinate_system.edit",
    label: "Edit Coordinate System",
    params: r#"{"name": "Bore", "type": …} — redefines a coordinate system (the parameters of model.coordinate_system.create)"#,
    form: Some(super::forms::COORDINATE_SYSTEM),
    kind: CommandKind::Model,
    requires: &[Requirement::CoordinateSystem],
    run: |s, p| {
        let (name, system) = read(s, p)?;
        s.model.replace_coordinate_system(&name, system)?;
        reply(s, &name)
    },
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "model.coordinate_system.delete",
    label: "Delete Coordinate System",
    params: r#"{"name": "Bore"} — deletes a coordinate system"#,
    form: Some(super::forms::COORDINATE_SYSTEM_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::CoordinateSystem],
    run: |s, p| {
        let name = super::name(p)?.to_string();
        s.model.remove_coordinate_system(&name)?;
        Ok(json!({ "name": name }))
    },
};

fn reply(s: &Session, name: &str) -> Result<Value> {
    let c = placed(s, name)?;
    Ok(json!({"name": name, "type": c.kind, "origin": c.origin, "axis": c.axis, "zero": c.zero, "face": c.face}))
}

/// A vector parameter; `None` when it is left out or null.
fn vector(p: &Value, key: &str) -> Result<Option<[f64; 3]>> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(_) => super::xyz(p, key).map(Some),
    }
}

fn read(s: &Session, p: &Value) -> Result<(String, CoordinateSystem)> {
    let name = super::name(p)?.to_string();
    let kind: CoordinateSystemKind = super::req(p, "type")?;
    let (origin, axis, zero) = (vector(p, "origin")?, vector(p, "axis")?, vector(p, "zero")?);
    let face: Option<GeometryRef> = super::opt::<Option<GeometryRef>>(p, "face")?.flatten();
    let Some(face) = face else {
        return Ok((name, CoordinateSystem::new(kind, origin.unwrap_or_default(), axis.unwrap_or([0.0, 0.0, 1.0]), zero)?));
    };
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design to take a coordinate system from a face".into()))?;
    let (at, along) = placement(design, kind, &face)?;
    let system = CoordinateSystem::new(kind, crate::units::geometry_point(at), sense(along, axis), zero)?;
    Ok((name, CoordinateSystem { face: Some(face), ..system }))
}

/// `along` or its reverse, whichever is on the side of `wanted`; on neither side, and with none,
/// `along`.
fn sense(along: [f64; 3], wanted: Option<[f64; 3]>) -> [f64; 3] {
    match wanted {
        Some(w) if (0..3).map(|k| along[k] * w[k]).sum::<f64>() < 0.0 => along.map(|c| -c),
        _ => along,
    }
}

/// The face `r` of the open design and the surface it lies on. A face a partition or a split cut
/// into pieces is its first piece: they all lie on one surface.
fn surface<'d>(design: &'d Design, r: &GeometryRef) -> Result<(&'d Shape, &'d str, Option<FaceSurface>)> {
    let Entity::Face(face) = &r.entity else {
        return Err(EngineError::Params(format!("a coordinate system is taken from a face, not from the {r}")));
    };
    for exact in [true, false] {
        for body in super::names::bodies_for(design, &r.body) {
            let named = |f: &str| if exact { f == face } else { base_name(f) == face };
            if let Some(i) = body.faces().iter().position(|f| named(&f.name)) {
                let name = body.faces().get(i).map_or("", |f| f.name.as_str());
                return Ok((body, name, body.face_surfaces()?.get(i).copied().flatten()));
            }
        }
    }
    Err(EngineError::Params(format!("the design has no {r}: pick the face again")))
}

/// A point on the axis and the axis's direction, as the surface of the face gives them for a
/// system of `kind`; the face is refused when it has no such axis.
fn axis_of(kind: CoordinateSystemKind, r: &GeometryRef, surface: Option<FaceSurface>) -> Result<([f64; 3], [f64; 3])> {
    match (kind, surface) {
        (CoordinateSystemKind::Cylindrical, Some(FaceSurface::Cylinder { origin, axis, .. })) => Ok((origin, axis)),
        (CoordinateSystemKind::Rectangular, Some(FaceSurface::Plane { point, normal })) => Ok((point, normal)),
        (CoordinateSystemKind::Cylindrical, _) => {
            Err(EngineError::Params(format!("the {r} is not cylindrical: a cylindrical system is taken from a cylindrical face")))
        }
        (CoordinateSystemKind::Rectangular, _) => {
            Err(EngineError::Params(format!("the {r} is not flat: a rectangular system is taken from a flat face")))
        }
    }
}

/// The origin (millimetres) and axis of a system of `kind` taken from the face `r`: a flat face's
/// centre, or the point of a cylinder's axis at the face's mid-depth, where `geometry.centre` puts
/// it. A cylinder's axis, which has no side of its own, points along its largest component's
/// positive direction.
fn placement(design: &Design, kind: CoordinateSystemKind, r: &GeometryRef) -> Result<([f64; 3], [f64; 3])> {
    let (body, face, surface) = surface(design, r)?;
    let (on, axis) = axis_of(kind, r, surface)?;
    if kind == CoordinateSystemKind::Rectangular {
        return Ok((body.face_centre(face)?, axis));
    }
    let mesh = body.tessellate((body.size()? * fieldcraft_geometry::EDGE_TOLERANCE).max(1e-4))?;
    let foot = body.face_index(face).and_then(|i| super::geometry::mid_depth(&mesh, i, on, axis)).unwrap_or(on);
    let largest = axis.iter().fold(0.0f64, |m, c| if c.abs() > m.abs() + SAME_SIZE { *c } else { m });
    Ok((foot, if largest < 0.0 { axis.map(|c| -c) } else { axis }))
}

/// Components of a unit vector closer than this have the same size, so round-off does not choose
/// between the two ways along a diagonal axis.
const SAME_SIZE: f64 = 1e-9; // unit-factors: a component of a unit vector

/// Place the systems taken from a face where `design` has it now, each keeping the way its axis
/// points and, as near as the new axis allows, where its axis 1 starts. `in_geometry_frame`:
/// `model` is in millimetres, as during a geometry command. One whose face is gone or has another
/// shape stays as it is, and [`placed`] refuses it; what is wrong with each is returned (a face
/// that is gone is reported with the design's other lost names: [`super::names`]).
pub(crate) fn follow_design(model: &mut Model, design: &Design, in_geometry_frame: bool) -> Vec<String> {
    let mut wrong = Vec::new();
    let taken: Vec<(String, CoordinateSystem)> =
        model.coordinate_systems().iter().filter(|(_, c)| c.face.is_some()).map(|(n, c)| (n.clone(), c.clone())).collect();
    for (name, old) in taken {
        let Some(face) = &old.face else { continue };
        let moved = placement(design, old.kind, face).and_then(|(at, along)| {
            let origin = if in_geometry_frame { at } else { crate::units::geometry_point(at) };
            let axis = sense(along, Some(old.axis));
            // A new axis along the old axis 1 leaves no direction to keep: the default.
            let new =
                CoordinateSystem::new(old.kind, origin, axis, Some(old.zero)).or_else(|_| CoordinateSystem::new(old.kind, origin, axis, None))?;
            let new = CoordinateSystem { face: Some(face.clone()), ..new };
            if new != old {
                model.replace_coordinate_system(&name, new)?;
            }
            Ok(())
        });
        if let Err(e) = moved
            && surface(design, face).is_ok()
        {
            wrong.push(format!("coordinate system `{name}`: {e}"));
        }
    }
    wrong
}

/// Coordinate system `name` where it is now. One taken from a face the open design no longer has,
/// or has with another shape, is refused.
pub(crate) fn placed<'s>(s: &'s Session, name: &str) -> Result<&'s CoordinateSystem> {
    let c = s.model.coordinate_system(name).ok_or_else(|| EngineError::Params(format!("no coordinate system `{name}`")))?;
    if let (Some(face), Some(design)) = (&c.face, s.design.as_deref()) {
        surface(design, face)
            .and_then(|(_, _, surface)| axis_of(c.kind, face, surface))
            .map_err(|e| EngineError::Params(format!("coordinate system `{name}`: {e}")))?;
    }
    Ok(c)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use fieldcraft_geometry::sample::{Plate, plate_design};

    use super::*;

    /// A plate with a round hole along z at x = y = `depth` / 2 (mm).
    fn plate(depth: f64) -> Design {
        fieldcraft_geometry::open_design(&plate_design(&Plate { depth, ..Plate::default() }).unwrap()).unwrap()
    }

    fn face(design: &Design, is: impl Fn(&FaceSurface) -> bool) -> Value {
        let b = &design.bodies[0];
        let i = b.face_surfaces().unwrap().iter().position(|s| s.as_ref().is_some_and(&is)).unwrap();
        json!({"body": b.name, "face": b.faces()[i].name})
    }

    fn bore(design: &Design) -> Value {
        face(design, |s| matches!(s, FaceSurface::Cylinder { .. }))
    }

    fn near(v: &Value, want: [f64; 3]) -> bool {
        let got: [f64; 3] = serde_json::from_value(v.clone()).unwrap();
        (0..3).all(|k| (got[k] - want[k]).abs() < 1e-9)
    }

    #[test]
    fn a_system_by_numbers_through_the_commands() {
        let mut s = Session::default();
        let r = s
            .execute("model.coordinate_system.create", &json!({"name": "C", "type": "cylindrical", "origin": [10, 0, 0], "axis": [0, 5, 0]}))
            .unwrap();
        assert!(near(&r["origin"], [10.0, 0.0, 0.0]) && near(&r["axis"], [0.0, 1.0, 0.0]) && near(&r["zero"], [1.0, 0.0, 0.0]), "{r}");
        // Stored in metres.
        assert!((s.model.coordinate_system("C").unwrap().origin[0] - 0.01).abs() < 1e-15);
        assert!(s.execute("model.coordinate_system.create", &json!({"name": "C", "type": "rectangular"})).is_err(), "the name is taken");
        let r = s.execute("model.coordinate_system.edit", &json!({"name": "C", "type": "rectangular", "zero": [0, 1, 1]})).unwrap();
        assert!(near(&r["origin"], [0.0; 3]) && near(&r["axis"], [0.0, 0.0, 1.0]) && near(&r["zero"], [0.0, 1.0, 0.0]), "{r}");
        s.execute("model.rename", &json!({"kind": "coordinate_system", "from": "C", "to": "Plate"})).unwrap();
        s.execute("model.coordinate_system.delete", &json!({"name": "Plate"})).unwrap();
        assert!(s.model.coordinate_systems().is_empty());
    }

    /// Taken from a bore, a system lies on its axis, and follows the bore when the design moves
    /// it. The wanted way along the axis is kept.
    #[test]
    fn a_system_taken_from_a_bore_follows_it() {
        let design = plate(30.0);
        let (bore, top) = (bore(&design), face(&design, |s| matches!(s, FaceSurface::Plane { normal, .. } if normal[2] > 0.5)));
        let mut s = Session { design: Some(Arc::new(design)), ..Session::default() };
        let r = s.execute("model.coordinate_system.create", &json!({"name": "Up", "type": "cylindrical", "face": bore})).unwrap();
        assert!(near(&r["origin"], [15.0, 15.0, 5.0]) && near(&r["axis"], [0.0, 0.0, 1.0]), "{r}");
        let r =
            s.execute("model.coordinate_system.create", &json!({"name": "Down", "type": "cylindrical", "face": bore, "axis": [0.2, 0, -1]})).unwrap();
        assert!(near(&r["axis"], [0.0, 0.0, -1.0]), "{r}");
        let r = s.execute("model.coordinate_system.create", &json!({"name": "Top", "type": "rectangular", "face": top})).unwrap();
        assert!(near(&r["axis"], [0.0, 0.0, 1.0]), "{r}");
        // A face of the wrong shape is refused, both ways.
        for (kind, face) in [("cylindrical", &top), ("rectangular", &bore)] {
            let e = s.execute("model.coordinate_system.create", &json!({"name": "No", "type": kind, "face": face})).unwrap_err().to_string();
            assert!(e.contains("is not"), "{e}");
        }

        let moved = plate(24.0);
        assert!(follow_design(&mut s.model, &moved, false).is_empty());
        s.design = Some(Arc::new(moved));
        for (name, z) in [("Up", 1.0), ("Down", -1.0)] {
            let c = placed(&s, name).unwrap();
            let at = c.origin.map(crate::units::to_geometry_length);
            assert!((at[0] - 12.0).abs() < 1e-9 && (at[1] - 12.0).abs() < 1e-9, "{name}: {at:?}");
            assert!((c.axis[2] - z).abs() < 1e-12, "{name}: {:?}", c.axis);
        }
    }

    /// Through a file: the design is written again with the bore elsewhere and opened again; then
    /// with no bore, and the system is refused by name.
    #[test]
    fn opening_the_design_again_moves_the_system_or_refuses_it() {
        let bytes = |depth: f64| plate_design(&Plate { depth, ..Plate::default() }).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes(30.0));
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let bore = bore(s.design.as_deref().unwrap());
        s.execute("model.coordinate_system.create", &json!({"name": "Bore", "type": "cylindrical", "face": bore})).unwrap();
        std::fs::write(&path, bytes(24.0)).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let x = placed(&s, "Bore").unwrap().origin[0];
        assert!((crate::units::to_geometry_length(x) - 12.0).abs() < 1e-9, "{x}");

        let block = json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 30, "height": 10, "body_name": bore["body"]}}]});
        std::fs::write(&path, fieldcraft_geometry::script_design(&block.to_string()).unwrap()).unwrap();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(r["warnings"].to_string().contains("coordinate system `Bore`"), "{r}");
        let e = placed(&s, "Bore").unwrap_err().to_string();
        assert!(e.contains("`Bore`") && e.contains("pick the face again"), "{e}");
    }

    /// A partition through the bore leaves the system on its axis.
    #[test]
    fn a_cut_bore_keeps_its_system() {
        let design = plate(30.0);
        let bore = bore(&design);
        let mut s = Session { design: Some(Arc::new(design)), ..Session::default() };
        s.execute("model.coordinate_system.create", &json!({"name": "Bore", "type": "cylindrical", "face": bore})).unwrap();
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 13}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "Half", "datum": "Mid"})).unwrap();
        let at = placed(&s, "Bore").unwrap().origin.map(crate::units::to_geometry_length);
        assert!((at[0] - 15.0).abs() < 1e-9 && (at[1] - 15.0).abs() < 1e-9, "{at:?}");
    }

    #[test]
    fn hostile_params_never_panic() {
        let mut s = Session { design: Some(Arc::new(plate(30.0))), ..Session::default() };
        for bad in [
            json!({}),
            json!({"name": "C"}),
            json!({"name": "C", "type": "spherical"}),
            json!({"name": "1C", "type": "cylindrical"}),
            json!({"name": "C", "type": "cylindrical", "axis": [0, 0, 0]}),
            json!({"name": "C", "type": "cylindrical", "axis": [0, 0]}),
            json!({"name": "C", "type": "cylindrical", "axis": "z"}),
            json!({"name": "C", "type": "cylindrical", "origin": [1e308, 0, 0]}),
            json!({"name": "C", "type": "cylindrical", "zero": [0, 0, 1]}),
            json!({"name": "C", "type": "cylindrical", "face": {"body": "Nope", "face": "F1"}}),
            json!({"name": "C", "type": "cylindrical", "face": {"body": "Nope"}}),
            json!({"name": "C", "type": "cylindrical", "face": 7}),
        ] {
            assert!(s.execute("model.coordinate_system.create", &bad).is_err(), "{bad}");
        }
        for id in ["model.coordinate_system.edit", "model.coordinate_system.delete"] {
            assert!(s.execute(id, &json!({"name": "None", "type": "cylindrical"})).is_err());
        }
        s.design = None;
        let e = s.execute("model.coordinate_system.create", &json!({"name": "C", "type": "cylindrical", "face": {"body": "B", "face": "F"}}));
        assert!(e.unwrap_err().to_string().contains("open a design"));
    }
}
