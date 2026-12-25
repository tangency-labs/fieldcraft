//! Results read in a named coordinate system (`"axes": "Bore"`): displacement and stress
//! components along its axes instead of the global ones.
//!
//! The nodal value is turned at the node: v′ = R v and σ′ = R σ Rᵀ, the rows of R being the
//! system's unit directions there (S. P. Timoshenko and J. N. Goodier, *Theory of Elasticity*, 3rd
//! ed., McGraw-Hill, 1970). Averaging between elements comes first, in global axes: averaging
//! turned components would mix different directions. Magnitudes, von Mises and principal stresses
//! do not depend on the axes and are read as they are.
//!
//! The directions are those at the node's undeformed position. A node on the axis of a cylindrical
//! system has no radial and no tangential direction: its components are NaN ("no value"), and the
//! replies count such nodes.
//!
//! Fields keep their place by axis number ([`Field::StressXx`] is component 11) and are named with
//! the system's letters: `stress_rr`, `stress_tt` (hoop), `stress_zz`, `stress_rt`…

use fieldcraft_model::{CoordinateSystem, CoordinateSystemKind, Model};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::{Field, Pick, StepResult, displacements, field_values, nodal_stresses, saved_frame};
use crate::{EngineError, Result, Session};

/// The system a view's contour is read in, with the kind it had when the contour was chosen.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ViewAxes {
    pub name: String,
    #[serde(rename = "type")]
    pub kind: CoordinateSystemKind,
}

/// The components in a cylindrical system: the field that holds each by axis number, its id and
/// its label.
pub const CYLINDRICAL: [(Field, &str, &str); 9] = [
    (Field::DisplacementX, "displacement_r", "Radial displacement"),
    (Field::DisplacementY, "displacement_t", "Tangential displacement"),
    (Field::DisplacementZ, "displacement_z", "Axial displacement"),
    (Field::StressXx, "stress_rr", "Radial stress RR"),
    (Field::StressYy, "stress_tt", "Hoop stress TT"),
    (Field::StressZz, "stress_zz", "Axial stress ZZ"),
    (Field::StressXy, "stress_rt", "Shear stress RT"),
    (Field::StressXz, "stress_rz", "Shear stress RZ"),
    (Field::StressYz, "stress_tz", "Shear stress TZ"),
];

/// What a field is a component of.
enum Component {
    Vector(usize),
    Tensor(usize, usize),
}

fn component(field: Field) -> Option<Component> {
    Some(match field {
        Field::DisplacementX => Component::Vector(0),
        Field::DisplacementY => Component::Vector(1),
        Field::DisplacementZ => Component::Vector(2),
        Field::StressXx => Component::Tensor(0, 0),
        Field::StressYy => Component::Tensor(1, 1),
        Field::StressZz => Component::Tensor(2, 2),
        Field::StressXy => Component::Tensor(0, 1),
        Field::StressXz => Component::Tensor(0, 2),
        Field::StressYz => Component::Tensor(1, 2),
        _ => return None,
    })
}

fn cylindrical(field: Field) -> Option<&'static (Field, &'static str, &'static str)> {
    CYLINDRICAL.iter().find(|(f, ..)| *f == field)
}

/// The field command id `id` names in `axes` (`None`: the global ones). The r, t, z ids need a
/// cylindrical system, which takes no x or y component.
pub fn parse(id: &str, axes: Option<&ViewAxes>) -> Result<Field> {
    let round = axes.filter(|a| a.kind == CoordinateSystemKind::Cylindrical);
    let local = CYLINDRICAL.iter().find(|(_, i, _)| *i == id).map(|(f, ..)| *f);
    let global = Field::parse(id);
    match (round, local, global) {
        (Some(_), Some(f), _) => Ok(f),
        (Some(a), None, Some(f)) if component(f).is_some() => {
            let wanted = cylindrical(f).map_or("", |(_, i, _)| i);
            Err(EngineError::invalid("field", format!("`{id}` is along global axes; coordinate system `{}` is cylindrical: use {wanted}", a.name)))
        }
        (_, _, Some(f)) => Ok(f),
        (None, Some(_), None) => Err(EngineError::invalid("field", format!("`{id}` needs a cylindrical coordinate system in `axes`"))),
        (_, None, None) => {
            let ids: Vec<&str> = Field::ALL.iter().map(|f| f.id()).chain(CYLINDRICAL.iter().map(|(_, i, _)| *i)).collect();
            Err(EngineError::Params(format!("unknown field `{id}` (one of {}, or none)", ids.join(", "))))
        }
    }
}

/// The id of `field` read in `axes`.
pub fn id(field: Field, axes: Option<&ViewAxes>) -> &'static str {
    match axes {
        Some(a) if a.kind == CoordinateSystemKind::Cylindrical => cylindrical(field).map_or_else(|| field.id(), |(_, i, _)| i),
        _ => field.id(),
    }
}

/// The label of `field` read in `axes`, naming the system for a component (`Hoop stress TT, Bore`).
pub fn label(field: Field, axes: Option<&ViewAxes>) -> String {
    let Some(a) = axes.filter(|_| component(field).is_some()) else { return field.label().to_string() };
    let own = match a.kind {
        CoordinateSystemKind::Cylindrical => cylindrical(field).map_or_else(|| field.label(), |(_, _, l)| l),
        CoordinateSystemKind::Rectangular => field.label(),
    };
    format!("{own}, {}", a.name)
}

/// [`Field::title`] of `field` read in `axes`.
pub fn title(field: Field, axes: Option<&ViewAxes>, r: &StepResult, display: &fieldcraft_model::DisplaySystem) -> String {
    if axes.is_none() || component(field).is_none() {
        return field.title(r, display);
    }
    if field.is_mode_shape(r) {
        return format!("{} (mode shape, normalised)", label(field, axes));
    }
    super::with_unit(&label(field, axes), field.unit(r, display).as_deref())
}

/// The optional `axes` parameter: the system it names, where it is now.
pub fn param(s: &Session, p: &Value) -> Result<Option<ViewAxes>> {
    match p.get("axes") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(name)) if name.is_empty() => Ok(None),
        Some(Value::String(name)) => {
            let system = crate::cmd::placed_coordinate_system(s, name)?;
            Ok(Some(ViewAxes { name: name.clone(), kind: system.kind }))
        }
        Some(_) => Err(EngineError::param("axes", crate::schema::ProblemKind::NotAName)),
    }
}

/// A coordinate system over a result: its directions at each node.
pub struct Axes<'s> {
    system: &'s CoordinateSystem,
    model: &'s Model,
    result: &'s StepResult,
    /// The largest radius among the result's nodes: what "on the axis" is relative to.
    largest: f64,
}

impl<'s> Axes<'s> {
    pub fn new(s: &'s Session, axes: &ViewAxes, result: &'s StepResult) -> Result<Axes<'s>> {
        let system = crate::cmd::placed_coordinate_system(s, &axes.name)?;
        if system.kind != axes.kind {
            return Err(EngineError::Params(format!(
                "coordinate system `{}` is {} now, not {}: choose the field again",
                axes.name,
                system.kind.name(),
                axes.kind.name()
            )));
        }
        let mut out = Axes { system, model: &s.model, result, largest: 0.0 };
        out.largest = result.nodes().iter().filter_map(|l| out.position(*l)).fold(0.0f64, |m, x| m.max(system.radius(x)));
        Ok(out)
    }

    /// Where the result's node `label` is, undeformed: on the surface a grid result was sampled
    /// on, else the model's node.
    fn position(&self, label: u32) -> Option<[f64; 3]> {
        match self.result.grid() {
            Some(g) => g.display.node_position(label).map(|p| [p.x, p.y, p.z]),
            None => self.model.node(label).map(|n| n.xyz),
        }
    }

    fn directions(&self, x: Option<[f64; 3]>) -> Option<[[f64; 3]; 3]> {
        self.system.directions_at(x?, self.largest)
    }

    /// `field`'s value at every node of the result ([`field_values`]), its components along the
    /// system's axes; NaN at a node without directions.
    pub fn values(&self, field: Field, pick: Pick) -> Result<Vec<f64>> {
        let turned = |value: &dyn Fn(usize, &[[f64; 3]; 3]) -> f64| {
            let nodes = self.result.nodes().iter().enumerate();
            nodes.map(|(i, l)| self.directions(self.position(*l)).map_or(f64::NAN, |r| value(i, &r))).collect()
        };
        match component(field) {
            None => field_values(self.model, self.result, field, pick),
            Some(Component::Vector(k)) => {
                let u = displacements(self.result, pick)?;
                Ok(turned(&|i, r| u.get(i).and_then(|v| vector(r, *v).get(k).copied()).unwrap_or(f64::NAN)))
            }
            Some(Component::Tensor(a, b)) => {
                let stress = nodal_stresses(self.model, self.result, field, pick, saved_frame(self.result, field, pick)?)?;
                Ok(turned(&|i, r| match (stress.get(i), r.get(a), r.get(b)) {
                    (Some(t), Some(ea), Some(eb)) => along(t, ea, eb),
                    _ => f64::NAN,
                }))
            }
        }
    }

    /// Turn the vectors and stresses of a probe reply's node entries (SI, global) into the system.
    /// Those of a node without directions become null; the reply says which nodes these are.
    pub fn turn_probe(&self, name: &str, out: &mut Value) {
        const VECTORS: [&str; 7] = ["displacement", "rotation", "reaction", "reaction_moment", "velocity", "shape", "heat_flux"];
        let mut without = Vec::new();
        for entry in out.get_mut("nodes").and_then(Value::as_array_mut).into_iter().flatten() {
            let Some(entry) = entry.as_object_mut() else { continue };
            let label = entry.get("node").and_then(Value::as_u64).and_then(|n| u32::try_from(n).ok());
            let point = entry.get("reference_point").and_then(Value::as_str).and_then(|n| self.model.reference_points().get(n));
            let at = point.map(|p| p.xyz).or_else(|| self.position(label?));
            let directions = self.directions(at);
            if directions.is_none() {
                without.push(label);
            }
            for (key, value) in entry.iter_mut() {
                let numbers: Option<Vec<f64>> = value.as_array().and_then(|a| a.iter().map(Value::as_f64).collect());
                let Some(numbers) = numbers else {
                    // The principal directions, a vector each.
                    if key == "principal_directions"
                        && let Some(rows) = value.as_array_mut()
                    {
                        for row in rows {
                            let v = serde_json::from_value::<[f64; 3]>(row.clone()).ok();
                            *row = json!(v.zip(directions).map(|(v, r)| vector(&r, v)));
                        }
                    }
                    continue;
                };
                if VECTORS.contains(&key.as_str()) {
                    // Translations then rotations, for a reference point.
                    let turned: Option<Vec<f64>> = directions.map(|r| numbers.as_chunks::<3>().0.iter().flat_map(|v| vector(&r, *v)).collect());
                    *value = json!(turned);
                } else if key == "stress"
                    && let Ok(t) = <[f64; 6]>::try_from(numbers)
                {
                    *value = json!(directions.map(|r| tensor(&r, &t)));
                }
            }
        }
        if let Some(o) = out.as_object_mut() {
            o.insert(
                "axes".into(),
                json!({"name": name, "type": self.system.kind, "components": self.system.kind.letters(), "without_directions": without}),
            );
        }
    }
}

/// R v.
fn vector(r: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    r.map(|e| e[0] * v[0] + e[1] * v[1] + e[2] * v[2])
}

/// a · σ b, σ as (xx, yy, zz, xy, xz, yz).
fn along(s: &[f64; 6], a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let [xx, yy, zz, xy, xz, yz] = *s;
    let t = [xx * b[0] + xy * b[1] + xz * b[2], xy * b[0] + yy * b[1] + yz * b[2], xz * b[0] + yz * b[1] + zz * b[2]];
    a[0] * t[0] + a[1] * t[1] + a[2] * t[2]
}

/// R σ Rᵀ, both as (11, 22, 33, 12, 13, 23).
fn tensor(r: &[[f64; 3]; 3], s: &[f64; 6]) -> [f64; 6] {
    let [a, b, c] = r;
    [along(s, a, a), along(s, b, b), along(s, c, c), along(s, a, b), along(s, a, c), along(s, b, c)]
}

/// `field` at every node of `result`, in `axes` or the global ones: what a view's contour shows.
pub fn values_in(s: &Session, result: &std::sync::Arc<StepResult>, field: Field, axes: Option<&ViewAxes>, pick: Pick) -> Result<Vec<f64>> {
    match axes {
        Some(a) if component(field).is_some() => Axes::new(s, a, result)?.values(field, pick),
        _ => s.field_values(result, field, pick),
    }
}

/// How many nodes of `result` have no directions in `axes` for `field` (none for a field that does
/// not depend on them).
pub fn without_directions(s: &Session, result: &StepResult, field: Field, axes: &ViewAxes) -> usize {
    if component(field).is_none() {
        return 0;
    }
    Axes::new(s, axes, result)
        .map_or(0, |a| result.nodes().iter().filter(|l| a.position(**l).is_some_and(|x| a.directions(Some(x)).is_none())).count())
}

/// Two principal stresses closer than this fraction of the largest are equal: every direction in
/// their plane is principal, so none is given.
const REPEATED: f64 = 1e-9; // unit-factors: relative to the largest principal stress

/// The unit directions of the principal stresses of `s`, largest stress first, in global axes:
/// the eigenvectors of the stress tensor, each with its first component of size at least 1/2
/// positive (a principal direction has no sense). `None` for one that is not unique.
pub fn principal_directions(s: &[f64; 6]) -> [Option<[f64; 3]>; 3] {
    let largest = s.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    if !(largest > 0.0 && largest.is_finite()) {
        return [None; 3];
    }
    let [xx, yy, zz, xy, xz, yz] = s.map(|c| c / largest);
    let Some((values, vectors)) = fieldcraft_model::linalg::symmetric_eigen(&[[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]) else { return [None; 3] };
    let mut order = [0usize, 1, 2];
    let value = |k: usize| values.get(k).copied().unwrap_or(f64::NAN);
    order.sort_by(|a, b| value(*b).total_cmp(&value(*a)));
    order.map(|k| {
        let unique = order.iter().all(|o| *o == k || (value(*o) - value(k)).abs() > REPEATED);
        let v = [0, 1, 2].map(|row| vectors.get(row).and_then(|r: &[f64; 3]| r.get(k)).copied().unwrap_or(f64::NAN));
        let flip = v.iter().find(|c| c.abs() >= 0.5).is_some_and(|c| *c < 0.0);
        unique.then(|| if flip { v.map(|c| -c) } else { v })
    })
}

#[cfg(test)]
mod tests;
