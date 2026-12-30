//! `results.cut`: a nodal field on a plane through the solid elements: the area cut, the field's
//! mean over it and its extremes there.
//!
//! The elements are sliced as a section view slices them ([`fieldcraft_render::section::mesh_caps`]:
//! each solid split into linear tetrahedra whose cut is a triangle or two), in the undeformed
//! geometry. The mean is the integral of the field over those triangles by the rule that takes
//! each triangle's edge midpoints with a third of its area, exact for a quadratic (G. Strang,
//! G. J. Fix, *An Analysis of the Finite Element Method*, 1973, table 4.1), over the area. At each
//! point the field is the element's own: its shape functions at the point, as `results.path`'s.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::locate::{Work, locate};
use fieldcraft_model::{ElementKind, Model};
use fieldcraft_render::Vec3;
use fieldcraft_render::section::{CapPoint, CapTri, Plane, mesh_caps_within};
use serde_json::{Value, json};

use super::path::{current_result, pick};
use super::results::{Cell, Table, Want, step_for};
use crate::requirement::Requirement;
use crate::results::{Field, Quantity};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most triangles a cut may have.
const MAX_TRIANGLES: usize = 200_000;
/// The most work the shape functions of one cut take ([`Work`]).
const MAX_WORK: usize = 60_000_000;
/// How near an edge's end, as a share of the edge, a corner of the cut counts as the node there: above the
/// round-off of a plane through nodes, far below any edge's own detail.
const AT_NODE: f64 = 1e-9; // unit-factors: a share of an edge's length, not a conversion

pub const CUT: CommandSpec = CommandSpec {
    id: "results.cut",
    label: "Cut",
    params: r#"{"step"?: "Load", "field": "von_mises", and the plane as view.section takes it: "plane": "x" | "y" | "z" with "at"?: 12.5 (along the axis; default the middle) and "flip"?: false, or "origin": [x, y, z] and "normal": [nx, ny, nz]; "set"?: "Bracket" (only this set's elements), "frame"?: 4, "mode"?: 1 (as results.path), "path"?: "cut.csv"} — a nodal field on a plane through the solid elements, in undeformed coordinates: replies `area` (of the material the plane crosses), `centroid`, `mean` (over the area, so mean × area is the field's integral over the cut), `min` and `max` (`value`, `at`, `element`), `elements` (how many are cut) and, where the field has no value on part of the cut, `area_without_value`, which the mean leaves out. The field is interpolated with each element's shape functions; a curved edge of a quadratic element is cut as its chords. A plane along element faces measures them. The view is cut there too (view.section; `{"off": true}` takes that away). The factors of safety and fatigue fields, infinite where nothing is stressed, have no mean and are refused. The CSV has a row per triangle of the cut: its middle, the field's mean on it, its area and its element"#,
    form: Some(super::forms::RESULTS_CUT),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: cut,
};

/// The field's smallest or largest value on the cut.
#[derive(Clone, Copy, Debug)]
struct Extreme {
    value: f64,
    at: Vec3,
    element: u32,
}

/// One triangle of the cut: its middle, area and element, and the field's mean on it.
#[derive(Clone, Copy, Debug)]
struct Piece {
    middle: Vec3,
    area: f64,
    element: u32,
    mean: Option<f64>,
}

/// The field at points of one element: linear along the mesh's edges at a tetrahedron's cut, the
/// shape functions' value elsewhere.
struct Interpolant<'a> {
    model: &'a Model,
    at: &'a dyn Fn(u32) -> f64,
    work: Work,
}

impl Interpolant<'_> {
    /// The field at `p`, a point of element `label` whose linear value is `linear`.
    fn value(&mut self, label: u32, kind: ElementKind, p: Vec3, linear: f64) -> Result<Option<f64>> {
        let finite = |v: f64| v.is_finite().then_some(v);
        if kind == ElementKind::Tet4 {
            return Ok(finite(linear));
        }
        let Some(e) = self.model.element(label) else { return Ok(None) };
        let xyz = e.nodes.iter().map(|n| self.model.node(*n).map(|n| n.xyz)).collect::<Option<Vec<_>>>();
        let Some(xyz) = xyz else { return Ok(None) };
        if self.work.remaining() < MAX_WORK / 100 {
            return Err(EngineError::invalid("plane", "the cut crosses too many elements to interpolate; cut a set of them"));
        }
        match locate(kind, &xyz, [p.x, p.y, p.z], &mut self.work) {
            Ok(Some(location)) => Ok(location.interpolate(&e.nodes.iter().map(|n| (self.at)(*n)).collect::<Vec<f64>>())),
            // Off a curved face by its chord's height, or in an element too distorted to search.
            Ok(None) | Err(_) => Ok(finite(linear)),
        }
    }
}

fn middle(a: Vec3, b: Vec3) -> Vec3 {
    (a + b) * 0.5
}

/// The pieces of the cut and the field's extremes on it; `at` is the field at a node.
fn measure(model: &Model, triangles: &[CapTri], at: &dyn Fn(u32) -> f64) -> Result<(Vec<Piece>, Option<[Extreme; 2]>)> {
    let mut field = Interpolant { model, at, work: Work::new(MAX_WORK) };
    let mut pieces = Vec::with_capacity(triangles.len());
    let mut ends: Option<[Extreme; 2]> = None;
    fieldcraft_model::progress::stage("Cutting elements", Some(triangles.len() as f64), "triangles");
    for (i, t) in triangles.iter().enumerate() {
        if i.is_multiple_of(256) {
            fieldcraft_model::progress::check()?;
            fieldcraft_model::progress::count(i as f64);
        }
        let [a, b, c] = t.p;
        let area = 0.5 * (b.p - a.p).cross(c.p - a.p).len();
        if !(area > 0.0) {
            continue;
        }
        let linear = |p: &CapPoint| p.value(&at);
        let mut seen = |p: Vec3, value: Option<f64>| {
            let Some(value) = value else { return };
            let here = Extreme { value, at: p, element: t.element };
            let [low, high] = ends.get_or_insert([here; 2]);
            if value < low.value {
                *low = here;
            }
            if value > high.value {
                *high = here;
            }
        };
        for p in [&a, &b, &c] {
            seen(p.p, field.value(t.element, t.kind, p.p, linear(p))?);
        }
        let mut sum = Some(0.0);
        for (p, q) in [(&a, &b), (&b, &c), (&c, &a)] {
            let m = middle(p.p, q.p);
            let value = field.value(t.element, t.kind, m, 0.5 * (linear(p) + linear(q)))?;
            seen(m, value);
            sum = sum.zip(value).map(|(s, v)| s + v);
        }
        pieces.push(Piece { middle: (a.p + b.p + c.p) * (1.0 / 3.0), area, element: t.element, mean: sum.map(|s| s / 3.0) });
    }
    Ok((pieces, ends))
}

/// The nodes' places at a triangle's three corners; `None` when one of them lies inside an edge.
/// Places, not labels: parts that meet on coincident nodes share a face too.
fn on_nodes(t: &CapTri, place: &impl Fn(u32) -> Option<Vec3>) -> Option<[[u64; 3]; 3]> {
    let corner = |p: &CapPoint| {
        let node = if p.t <= AT_NODE {
            p.a
        } else if p.t >= 1.0 - AT_NODE {
            p.b
        } else {
            return None;
        };
        // Adding 0 makes −0 the same place as 0.
        place(node).map(|x| [x.x, x.y, x.z].map(|c| (c + 0.0).to_bits()))
    };
    let [a, b, c] = &t.p;
    Some([corner(a)?, corner(b)?, corner(c)?])
}

/// The triangles `plane` cuts from the solid elements, the faces lying on it included, each once.
///
/// Slicing finds a face on the plane from one side only, its element being on the side taken away. The
/// other side is therefore sliced too, and only its faces on the plane are added: a cut through an
/// element's inside is whole already. A face that an element of the first side has is left out, known
/// by its nodes, for two elements may split a quadrilateral face along different diagonals.
fn triangles(model: &Model, place: &impl Fn(u32) -> Option<Vec3>, left_out: &BTreeSet<u32>, plane: &Plane) -> Vec<CapTri> {
    let mut out = mesh_caps_within(model, place, left_out, plane, MAX_TRIANGLES);
    let mut elements_at: BTreeMap<[u64; 3], BTreeSet<u32>> = BTreeMap::new();
    for t in &out {
        for corner in on_nodes(t, place).into_iter().flatten() {
            elements_at.entry(corner).or_default().insert(t.element);
        }
    }
    let other = mesh_caps_within(model, place, left_out, &Plane { normal: -plane.normal, ..*plane }, MAX_TRIANGLES);
    out.extend(other.into_iter().filter(|t| {
        on_nodes(t, place).is_some_and(|corners| {
            let [Some(a), Some(b), Some(c)] = corners.map(|k| elements_at.get(&k)) else { return true };
            !a.iter().any(|e| b.contains(e) && c.contains(e))
        })
    }));
    out
}

fn cut(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::Mesh("results.cut"))?;
    let result = current_result(s, &step)?;
    let field_id = p.get("field").filter(|v| !v.is_null()).ok_or_else(|| EngineError::param("field", crate::schema::ProblemKind::Required))?;
    let field = field_id.as_str().and_then(Field::parse).ok_or_else(|| EngineError::invalid("field", "use a supported nodal contour field id"))?;
    if field == Field::SafetyFactor || field.is_fatigue() {
        return Err(EngineError::invalid("field", "is infinite where nothing is stressed and has no mean over a cut; cut a stress field"));
    }
    let pick = pick(&s.model, &result, field, p)?;
    let plane = super::view::plane(s, p)?;
    // Slicing leaves out the elements it is told are hidden: all but the set's.
    let left_out: BTreeSet<u32> = match super::opt::<String>(p, "set")? {
        None => BTreeSet::new(),
        Some(name) => {
            let own: BTreeSet<u32> = s.model.resolve_set(&name)?.elements.iter().copied().collect();
            if own.is_empty() {
                return Err(EngineError::invalid("set", format!("set `{name}` has no elements")));
            }
            s.model.elements().keys().copied().filter(|l| !own.contains(l)).collect()
        }
    };
    let path = p.get("path").filter(|v| !v.is_null()).map(|_| super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)).transpose()?;
    if path.as_ref().is_some_and(|p| p.ends_with(['/', '\\'])) {
        return Err(EngineError::invalid("path", "name a CSV file, not a directory path ending in a separator"));
    }

    let values = s.field_values(&result, field, pick)?;
    let nodes = result.nodes();
    let at = |n: u32| nodes.binary_search(&n).ok().and_then(|k| values.get(k)).copied().unwrap_or(f64::NAN);
    let place = |n: u32| nodes.binary_search(&n).ok().and_then(|_| s.model.node(n)).map(|n| Vec3::from(n.xyz));
    let triangles = triangles(&s.model, &place, &left_out, &plane);
    if triangles.len() > MAX_TRIANGLES {
        return Err(EngineError::invalid(
            "plane",
            format!("the cut has {} triangles; at most {MAX_TRIANGLES}: cut a set of elements", triangles.len()),
        ));
    }
    let (pieces, ends) = measure(&s.model, &triangles, &at)?;
    let total: f64 = pieces.iter().map(|p| p.area).sum();
    if !(total > 0.0) {
        return Err(EngineError::Params(
            "the plane crosses no solid element of the solved step (a plane on the part's surface may miss it by round-off: move it inside)".into(),
        ));
    }
    let Some([low, high]) = ends else {
        return Err(EngineError::invalid("field", "has no value on the cut"));
    };
    let valued: f64 = pieces.iter().filter(|p| p.mean.is_some()).map(|p| p.area).sum();
    if !(valued > 0.0) {
        return Err(EngineError::invalid("field", "has no value on the cut"));
    }
    let mean = pieces.iter().filter_map(|p| p.mean.map(|m| m * p.area)).sum::<f64>() / valued;
    let centroid = pieces.iter().fold(Vec3::ZERO, |sum, p| sum + p.middle * (p.area / total));
    let elements = pieces.iter().map(|p| p.element).collect::<BTreeSet<u32>>().len();

    let units = s.units();
    let shown = |q, v| units.express(q, v).map_err(|e| EngineError::Params(e.to_string()));
    let point = |p: Vec3| Ok::<_, EngineError>([shown(Quantity::Length, p.x)?, shown(Quantity::Length, p.y)?, shown(Quantity::Length, p.z)?]);
    let value = |v: f64| {
        let v = field.shown(&result, v, units);
        if v.is_finite() { Ok(v) } else { Err(EngineError::invalid("field", "displayed field value overflows the selected units")) }
    };
    let extreme = |e: Extreme| Ok::<_, EngineError>(json!({"value": value(e.value)?, "at": point(e.at)?, "element": e.element}));
    let mut reply = json!({
        "step": step,
        "field": field.id(),
        "frame": pick.frame,
        "mode": result.kind().modes().map(|_| pick.mode),
        "origin": point(plane.origin)?,
        "normal": [plane.normal.x, plane.normal.y, plane.normal.z],
        "area": shown(Quantity::Area, total)?,
        "centroid": point(centroid)?,
        "mean": value(mean)?,
        "min": extreme(low)?,
        "max": extreme(high)?,
        "elements": elements,
        "units": {"length": units.symbol(Quantity::Length), "area": units.symbol(Quantity::Area), "value": field.unit(&result, units)},
        "field_title": field.title(&result, units),
        "configuration": "reference",
    });
    if valued < total {
        reply["area_without_value"] = json!(shown(Quantity::Area, total - valued)?);
    }
    if let Some(path) = path {
        fieldcraft_model::progress::check()?;
        let rows = pieces
            .iter()
            .map(|p| {
                let [x, y, z] = point(p.middle)?;
                let mean = p.mean.map(value).transpose()?.map_or(Cell::Empty, Cell::Number);
                let area = shown(Quantity::Area, p.area)?;
                Ok(vec![Cell::Number(x), Cell::Number(y), Cell::Number(z), mean, Cell::Number(area), Cell::Number(f64::from(p.element))])
            })
            .collect::<Result<Vec<_>>>()?;
        let table = Table { header: ["x", "y", "z", "value", "area", "element"].map(str::to_owned).to_vec(), rows };
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), table.csv().as_bytes())?;
        reply["path"] = json!(path);
    }
    s.section = Some(plane);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 10 × 1 × 1 mm bar of ten hex8 along x, solved, its stress_xx set to `f` of the node's
    /// place in millimetres, in MPa.
    fn bar(f: impl Fn([f64; 3]) -> f64) -> Session {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let mut result = s.result("Bend").unwrap().as_ref().clone();
        let crate::StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)) = &mut result else { panic!("static") };
        r.stress = r
            .nodes
            .iter()
            .map(|n| {
                let mm = s.model.node(*n).unwrap().xyz.map(|x| s.units().express(Quantity::Length, x).unwrap());
                [s.units().to_si(Quantity::Pressure, f(mm)).unwrap(), 0.0, 0.0, 0.0, 0.0, 0.0]
            })
            .collect();
        s.store_result(result);
        s
    }

    fn close(v: &Value, want: f64) {
        let v = v.as_f64().unwrap();
        assert!((v - want).abs() < 1e-9 * want.abs().max(1.0), "{v} {want}");
    }

    fn close3(v: &Value, want: [f64; 3]) {
        (0..3).for_each(|k| close(&v[k], want[k]));
    }

    #[test]
    fn a_linear_field_has_its_mean_at_the_centroid() {
        let mut s = bar(|[x, y, z]| 7.0 + 2.0 * x + 3.0 * y - z);
        let journal = s.journal.len();
        let r = s.execute("results.cut", &json!({"field": "stress_xx", "plane": "x", "at": 4.5})).unwrap();
        close(&r["area"], 1.0);
        close3(&r["centroid"], [4.5, 0.5, 0.5]);
        close(&r["mean"], 17.0);
        close(&r["min"]["value"], 15.0);
        close3(&r["min"]["at"], [4.5, 0.0, 1.0]);
        close(&r["max"]["value"], 19.0);
        close3(&r["max"]["at"], [4.5, 1.0, 0.0]);
        assert_eq!((r["elements"].as_u64(), r["max"]["element"].as_u64()), (Some(1), Some(5)), "{r}");
        assert_eq!(r["units"], json!({"length": "mm", "area": "mm²", "value": "MPa"}));
        assert!(r.get("area_without_value").is_none() && r["mode"].is_null(), "{r}");
        // The view shows the cut, and the model is not edited.
        assert!(s.section.is_some() && s.journal.len() == journal);
        // Across the bar at 45° the cut is √2 longer.
        let r = s.execute("results.cut", &json!({"field": "stress_xx", "origin": [5, 0.5, 0.5], "normal": [1, 0, 1]})).unwrap();
        close(&r["area"], 2f64.sqrt());
        close(&r["mean"], 18.0);
    }

    /// What `plane` cuts from `elements`, each a kind and the places of its nodes: the whole area, the same from
    /// either side. Nodes at one place are one node.
    fn area(elements: &[(ElementKind, Vec<[f64; 3]>)], origin: [f64; 3], normal: [f64; 3]) -> f64 {
        let mut m = Model::default();
        let mut places: Vec<[f64; 3]> = Vec::new();
        for (label, (kind, nodes)) in (1..).zip(elements) {
            let mut labels = Vec::new();
            for p in nodes {
                let k = places.iter().position(|q| q == p).unwrap_or_else(|| {
                    places.push(*p);
                    m.set_node(places.len() as u32, *p).unwrap();
                    places.len() - 1
                });
                labels.push(k as u32 + 1);
            }
            m.set_element(label, *kind, labels).unwrap();
        }
        let plane = Plane::new(Vec3::from(origin), Vec3::from(normal)).unwrap();
        let place = |n: u32| m.node(n).map(|n| Vec3::from(n.xyz));
        let of = |plane: &Plane| -> f64 {
            let found = triangles(&m, &place, &BTreeSet::new(), plane);
            found.iter().map(CapTri::positions).map(|[a, b, c]| 0.5 * (b - a).cross(c - a).len()).sum()
        };
        let (one, other) = (of(&plane), of(&Plane { normal: -plane.normal, ..plane }));
        assert!((one - other).abs() < 1e-12, "{one} {other}");
        one
    }

    /// Two unit cubes along x, the second turned a quarter about x: its slicing splits the face they share along the
    /// other diagonal.
    fn two_cubes() -> [(ElementKind, Vec<[f64; 3]>); 2] {
        let corners = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
        [(ElementKind::Hex8, corners.to_vec()), (ElementKind::Hex8, corners.map(|[x, y, z]| [1.0 + x, 1.0 - z, y]).to_vec())]
    }

    #[test]
    fn a_plane_through_elements_counts_each_once() {
        // Slanted planes, whose crossings round differently from either end of an edge.
        for x in [0.3, 0.43, 0.7, 0.97, 1.1, 1.37, 1.7] {
            let found = area(&two_cubes(), [x, 0.5, 0.5], [1.0, 0.3, 0.2]);
            assert!((found - 1.13f64.sqrt()).abs() < 1e-12, "{x}: {found}");
        }
    }

    #[test]
    fn faces_on_the_plane_count_once_whichever_side_they_are_on() {
        // Shared by two elements that split it differently, and each cube's own end.
        for x in [0.0, 1.0, 2.0] {
            let found = area(&two_cubes(), [x, 0.5, 0.5], [1.0, 0.0, 0.0]);
            assert!((found - 1.0).abs() < 1e-12, "{x}: {found}");
        }
        // Two parts, one on each side, with faces of 0.5 and 2.
        let parts = [
            (ElementKind::Tet4, vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]),
            (ElementKind::Tet4, vec![[0.0, 3.0, 0.0], [0.0, 3.0, 2.0], [0.0, 5.0, 0.0], [-1.0, 3.0, 0.0]]),
        ];
        let found = area(&parts, [0.0; 3], [1.0, 0.0, 0.0]);
        assert!((found - 2.5).abs() < 1e-12, "{found}");
    }

    /// y z on the unit square has the mean 1/4: the triangles' corners alone would give 1/3 or 1/6.
    #[test]
    fn the_shape_functions_carry_the_field_inside_an_element() {
        let mut s = bar(|[_, y, z]| y * z);
        let r = s.execute("results.cut", &json!({"field": "stress_xx", "plane": "x", "at": 4.25})).unwrap();
        close(&r["mean"], 0.25);
        close(&r["max"]["value"], 1.0);
        close(&r["min"]["value"], 0.0);
    }

    /// Planes along the elements' faces, inside the bar and at both its ends, measure the faces;
    /// beyond the end there is nothing to measure and the view stays as it was.
    #[test]
    fn a_plane_along_faces_measures_them_and_one_outside_is_refused() {
        let mut s = bar(|[x, ..]| x);
        for at in [0.0, 4.0, 10.0] {
            for flip in [false, true] {
                let r = s.execute("results.cut", &json!({"field": "stress_xx", "plane": "x", "at": at, "flip": flip})).unwrap();
                close(&r["area"], 1.0);
                close(&r["mean"], at);
            }
        }
        let shown = s.section;
        let e = s.execute("results.cut", &json!({"field": "stress_xx", "plane": "x", "at": 11})).unwrap_err().to_string();
        assert!(e.contains("crosses no solid element"), "{e}");
        assert_eq!(s.section, shown);
    }

    /// Along the bar, a set's elements alone; the CSV's rows add up to the reply.
    #[test]
    fn a_set_is_cut_alone_and_the_csv_adds_up() {
        let mut s = bar(|[x, ..]| x);
        s.execute("model.set.create", &json!({"name": "Half", "elements": [1, 2, 3, 4, 5]})).unwrap();
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let dir = crate::tests::TempDir::new();
        let file = dir.path().join("cut.csv");
        let p = json!({"field": "displacement_x", "plane": "z", "at": 0.5, "set": "Half", "path": file.to_str().unwrap()});
        let r = s.execute("results.cut", &p).unwrap();
        close(&r["area"], 5.0);
        assert_eq!(r["elements"], 5);
        let csv = std::fs::read_to_string(&file).unwrap();
        let mut lines = csv.lines();
        assert_eq!(lines.next(), Some("x,y,z,value,area,element"));
        let rows: Vec<Vec<f64>> = lines.map(|l| l.split(',').map(|c| c.parse().unwrap()).collect()).collect();
        close(&json!(rows.iter().map(|r| r[4]).sum::<f64>()), 5.0);
        let mean = rows.iter().map(|r| r[3] * r[4]).sum::<f64>() / 5.0;
        assert!((mean - r["mean"].as_f64().unwrap()).abs() < 1e-9, "{mean} {r}");
        assert!(rows.iter().all(|r| (1.0..=5.0).contains(&r[5])));
    }

    #[test]
    fn hostile_cuts_are_refused() {
        let mut s = bar(|_| 1.0);
        for bad in [
            json!({}),
            json!({"plane": "x"}),
            json!({"field": "stress_xx"}),
            json!({"field": "nope", "plane": "x"}),
            json!({"field": "safety_factor", "plane": "x"}),
            json!({"field": "stress_xx", "plane": "w"}),
            json!({"field": "stress_xx", "plane": "x", "at": 1e300}),
            json!({"field": "stress_xx", "origin": [0, 0, 0], "normal": [0, 0, 0]}),
            json!({"field": "stress_xx", "origin": [0, 0, 0]}),
            json!({"field": "stress_xx", "plane": "x", "set": "Nope"}),
            json!({"field": "stress_xx", "plane": "x", "set": "root"}),
            json!({"field": "stress_xx", "plane": "x", "frame": 3}),
            json!({"field": "stress_xx", "plane": "x", "step": "Nope"}),
        ] {
            assert!(s.execute("results.cut", &bad).is_err(), "{bad}");
            assert!(s.section.is_none(), "{bad}");
        }
    }
}
