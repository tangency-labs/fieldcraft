//! `model.section.outline.create` and `model.section.outline.edit`: a beam section of any shape,
//! from the points of its outline or from the closed curves of a sketch.
//!
//! The outline is brought to its centroid, its properties solved once (`fieldcraft_solver::section`)
//! and both kept with the section ([`fieldcraft_model::SectionOutline`]), so a later change of the
//! design or of the solver does not change a saved model.

use fieldcraft_geometry::{SketchCurve, SketchCurves};
use fieldcraft_mesh::quad::oriented_loops;
use fieldcraft_model::units::{Quantity, Typed};
use fieldcraft_model::{BeamProfile, Elastic, Formulation, OutlineAsymmetry, Section, SectionKind, SectionOutline};
use fieldcraft_solver::section;
use serde_json::{Value, json};

use super::define::{section_loops, solve_section, solve_section_within};
use super::line_mesh::{chosen, find_sketch};
use super::{name, opt, req};
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// The chord tolerance of a sketch's arcs and splines when none is given, as a fraction of the
/// profile's extent: a circle becomes 133 sides, whose polar moment is within 8·10⁻⁴ of the
/// circle's (a regular n-gon's falls short by about (2π/n)²/3).
const CHORD: f64 = 1e-4;
/// Ends of a profile's curves this close together, as a fraction of its extent, are one corner.
const JOIN: f64 = 1e-6; // unit-factors: a share of the profile's extent
/// Most curves of one profile (every pair of ends is compared).
pub(super) const MAX_PROFILE_CURVES: usize = 4000;
/// The change of the torsion constant or of a shear area from a mesh of twice the size above which the reply warns. J is never
/// below the exact one, so a coarse mesh makes the beam too stiff in torsion and its stress too low; the default size
/// stays below it.
const SETTLED: f64 = 0.01;
/// Elements through the mean wall, 2 A / perimeter, when no size is given.
const WALL_ELEMENTS: f64 = 4.0;
/// About how many elements a preview's shear centre is solved on, and the most: a form asks for it at every change.
const PREVIEW_ELEMENTS: f64 = 2000.0;
const MAX_PREVIEW_ELEMENTS: usize = 8000;
/// The most points of an outline whose shear centre a preview solves: each is a node of its mesh.
const MAX_PREVIEW_POINTS: usize = 1000;

macro_rules! outline_params {
    ($end:literal) => {
        concat!(
            r#"{"name": "rail", "set": "rails", "material": "Aluminium", "orientation": [x, y, z], "outline": [[y, z], ...] with "holes"?: [[[y, z], ...], ...], or "sketch": "Profile" (a sketch of the open design, by name or `F<id>`) or "dxf": "rail.dxf" (a drawing's file, in the units it names, else millimetres) with "curves"?: ["l1", ...] (default every drawn curve) and "chord_tolerance"? (how far a straight side may stray from an arc or a spline; default 1e-4 of the profile's extent), "size"? (element size of the section mesh; default a quarter of the mean wall, twice the area over the perimeter), "max_elements"?: 400000, "beam_theory"?: "timoshenko" (default) | "euler_bernoulli"} — a beam section of any shape: an outer loop and holes, in the section's local axes (y along local 1, the orientation vector made normal to the beam; z along local 2; a sketch's or a drawing's x and y). The beams' nodes are at the centroid, wherever the outline is drawn. Its area and second moments are exact; the torsion constant, shear centre, warping constant and the shear areas (of equal strain energy, for the material's Poisson's ratio) are solved by finite elements as in model.section.compute and, but for the warping constant, kept in the model with the outline, so they stay as they are until the section is edited. A sketch's or a drawing's curves must close into loops, the largest the outer one; it is read once, and a later change of it does not change the section. A channel, an angle or a tee bends sideways or twists under its load as it should (its product of inertia `iyz` and its shear centre): a force on the nodes acts at the centroid, so a channel carried by its web needs the torque of the distance as a moment. Restrained warping is left out: an end held against it stiffens the beam in torsion and adds a normal stress there, in a channel as large as the torsion's shear stress. Two-node beams in linear steps take such a section; three-node beams, explicit steps, 2D models it is not symmetric in and the decks refuse it by name. Refused by name: curves that leave a gap, branch or cross. Abaqus and Nastran decks carry a symmetric section by its properties, not its shape; LS-DYNA decks refuse one whose shear areas differ by direction. Replies the properties, `centroid` (in the outline's own coordinates), `shear_centre` (from the centroid), `points`, `mesh`, `convergence` (relative change of `torsion` and the shear areas from a mesh of twice the size), `skipped` (what of the sketch or the drawing is left out, with why) and `warnings` (a `size` too coarse for either to settle within 1 %; a section whose restrained warping matters)"#,
            $end
        )
    };
}

pub const SECTION_OUTLINE_CREATE: CommandSpec = CommandSpec {
    id: "model.section.outline.create",
    label: "New Outline Section",
    params: outline_params!(" — fails if the name is taken"),
    form: Some(super::forms::SECTION_OUTLINE),
    kind: CommandKind::Model,
    requires: &[Requirement::Material, Requirement::Set],
    run: |s: &mut Session, p: &Value| outline_section(s, p, false),
};

pub const SECTION_OUTLINE_EDIT: CommandSpec = CommandSpec {
    id: "model.section.outline.edit",
    label: "Edit Outline Section",
    params: outline_params!(" — replaces the existing section of that name, whatever its kind"),
    form: Some(super::forms::SECTION_OUTLINE),
    kind: CommandKind::Model,
    requires: &[Requirement::Section],
    run: |s: &mut Session, p: &Value| outline_section(s, p, true),
};

pub const SECTION_OUTLINE_PREVIEW: CommandSpec = CommandSpec {
    id: "model.section.outline.preview",
    label: "Preview Outline Section",
    params: r#"{"outline": [[y, z], ...] with "holes"?: [[[y, z], ...], ...], or "sketch": "Profile" or "dxf": "rail.dxf", with "curves"?: ["l1", ...] and "chord_tolerance"?, "size"?} — the shape model.section.outline.create would make of the same parameters, before it is made. Changes nothing in the model. Replies `loops` (the outline, then its holes, measured from the centroid), `points`, `width` and `height` (along y and z), `area`, `centroid` (in the outline's own coordinates), `iy`, `iz`, `iyz`, `principal` {`angle` from y to the major axis, `i11` ≥ `i22`}, `size` (the element size the section would be solved on), `shear_centre` (from the centroid, solved on a coarse mesh, so create's differs a little; null with a `note` saying why when a coarse mesh does not do) and `skipped` (what of the sketch or the drawing is left out, with why). Refuses what create refuses of the shape"#,
    form: Some(super::forms::SECTION_OUTLINE_PREVIEW),
    kind: CommandKind::Model,
    requires: &[],
    run: |s: &mut Session, p: &Value| previewed(s, p),
};

/// What `model.section.outline.preview` replies for `params` (typed in the session's input units), in the display units:
/// nothing journalled, undone or reported, for a form's live picture.
pub fn preview(s: &Session, params: &Value) -> Result<Value> {
    let params = crate::units::convert_params(super::forms::SECTION_OUTLINE_PREVIEW, params, s.input_units(), crate::units::si())?;
    let mut reply = previewed(s, &params)?;
    crate::units::convert_reply(SECTION_OUTLINE_PREVIEW.id, &mut reply, crate::units::si(), s.units())?;
    Ok(reply)
}

fn previewed(s: &Session, p: &Value) -> Result<Value> {
    let (loops, skipped) = drawn_loops(s, p)?;
    let Centred { loops, centroid, geometric: g } = centred(&loops)?;
    let size = element_size(p, &loops, g.area)?;
    let (lo, hi) = bounds(&loops);
    let points: usize = loops.iter().map(Vec::len).sum();
    let (shear_centre, note) = if points > MAX_PREVIEW_POINTS {
        (None, Some(format!("the shear centre of an outline of more than {MAX_PREVIEW_POINTS} points is solved when the section is made")))
    } else {
        // Equilateral triangles of side h cover √3 h²/4 each.
        let coarse = libm::sqrt(4.0 * g.area / (libm::sqrt(3.0) * PREVIEW_ELEMENTS));
        match solve_section_within(s, &loops, size.max(coarse), MAX_PREVIEW_ELEMENTS) {
            Ok(r) => (Some(r.fine.shear_centre), None),
            Err(e) => (None, Some(format!("the shear centre is not previewed: {e}"))),
        }
    };
    let (angle, i11, i22) = g.principal();
    Ok(json!({
        "loops": loops,
        "points": points,
        "width": hi[0] - lo[0],
        "height": hi[1] - lo[1],
        "area": g.area,
        "centroid": centroid,
        "iy": g.iy,
        "iz": g.iz,
        "iyz": g.iyz,
        "principal": {"angle": angle, "i11": i11, "i22": i22},
        "size": size,
        "shear_centre": shear_centre,
        "note": note,
        "skipped": skipped,
    }))
}

/// The section's loops as they are drawn, from the typed outline, the sketch or the DXF drawing, and what of it is left out.
fn drawn_loops(s: &Session, p: &Value) -> Result<(Vec<Vec<[f64; 2]>>, Vec<Value>)> {
    let given = |k: &str| p.get(k).filter(|v| !v.is_null());
    if ["outline", "sketch", "dxf"].into_iter().filter(|k| given(k).is_some()).count() > 1 {
        return Err(EngineError::Params("give one of `outline` (with `holes`), `sketch` and `dxf`".into()));
    }
    let no_holes = || match given("holes") {
        Some(_) => Err(EngineError::Params("`holes` are for an `outline`: the inner loops of a sketch or a drawing are its holes".into())),
        None => Ok(()),
    };
    match (given("outline"), given("sketch"), given("dxf")) {
        (Some(_), ..) => {
            if ["curves", "chord_tolerance"].into_iter().any(|k| given(k).is_some()) {
                return Err(EngineError::Params("`curves` and `chord_tolerance` are for a `sketch` or a `dxf`".into()));
            }
            Ok((section_loops(p)?, Vec::new()))
        }
        (None, Some(sketch), _) => {
            no_holes()?;
            let sketch = sketch.as_str().ok_or_else(|| EngineError::param("sketch", ProblemKind::NotText))?;
            from_sketch(s, sketch, p)
        }
        (None, None, Some(_)) => {
            no_holes()?;
            from_dxf(s, p)
        }
        (None, None, None) => {
            Err(EngineError::Params("give either the section's `outline`, the `sketch` it is drawn in or the `dxf` file of its drawing".into()))
        }
    }
}

/// A section's loops about its centroid, where the beams' nodes are.
struct Centred {
    loops: Vec<Vec<[f64; 2]>>,
    /// In the coordinates the outline is drawn in.
    centroid: [f64; 2],
    geometric: fieldcraft_model::outline::Geometric,
}

fn centred(loops: &[Vec<[f64; 2]>]) -> Result<Centred> {
    let mut loops = oriented_loops(loops)?;
    // From one of its points first, so that a section drawn far from the origin keeps its digits.
    let from = loops.first().and_then(|l| l.first()).copied().unwrap_or_default();
    shift(&mut loops, from);
    let geometric = section::polygon_properties(&loops).map_err(super::define::section_error)?;
    shift(&mut loops, geometric.centroid);
    let centroid = [from[0] + geometric.centroid[0], from[1] + geometric.centroid[1]];
    Ok(Centred { loops, centroid, geometric })
}

/// The element size given, else a share of the mean wall.
fn element_size(p: &Value, loops: &[Vec<[f64; 2]>], area: f64) -> Result<f64> {
    Ok(opt::<f64>(p, "size")?.unwrap_or_else(|| 2.0 * area / perimeter(loops) / WALL_ELEMENTS))
}

/// The lowest and the highest y and z of the loops.
fn bounds(loops: &[Vec<[f64; 2]>]) -> ([f64; 2], [f64; 2]) {
    loops
        .iter()
        .flatten()
        .fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |(lo, hi), p| ([0, 1].map(|k| lo[k].min(p[k])), [0, 1].map(|k| hi[k].max(p[k]))))
}

fn outline_section(s: &mut Session, p: &Value, replace: bool) -> Result<Value> {
    let n = name(p)?;
    // What the model refuses whatever the shape, before anything is solved.
    match s.model.section(n) {
        None if replace => return Err(fieldcraft_model::Error::NotFound(format!("section `{n}`")).into()),
        Some(_) if !replace => return Err(fieldcraft_model::Error::Invalid(format!("section `{n}` already exists")).into()),
        _ => {}
    }
    let (loops, skipped) = drawn_loops(s, p)?;
    let Centred { loops, centroid, geometric } = centred(&loops)?;
    let size = element_size(p, &loops, geometric.area)?;
    let r = solve_section(s, &loops, size, p)?;
    let (g, fine) = (r.geometric, r.fine);
    let (shear_y, shear_z) = (fine.shear.y, fine.shear.z);
    let asymmetry = OutlineAsymmetry::of(&g, fine.torsion, fine.shear_centre, [shear_y, shear_z, fine.shear.yz], r.coarse.shear.yz);
    let profile = BeamProfile::Outline { area: g.area, iy: g.iy, iz: g.iz, torsion: fine.torsion, shear_y, shear_z, asymmetry };
    let material: String = req(p, "material")?;
    let poisson = match s.model.material(&material).and_then(|m| m.elastic) {
        Some(Elastic::Isotropic { poisson, .. }) => Some(poisson),
        _ => None,
    };
    let section = Section {
        set: req(p, "set")?,
        material,
        kind: SectionKind::Beam { profile, orientation: super::xyz(p, "orientation")? },
        formulation: Formulation { beam_theory: opt(p, "beam_theory")?.unwrap_or_default(), ..Formulation::default() },
        reference_point: None,
    };
    let points: usize = loops.iter().map(Vec::len).sum();
    let (lo, hi) = bounds(&loops);
    let extent = libm::hypot(hi[0] - lo[0], hi[1] - lo[1]);
    let outline = SectionOutline { loops, size, shear_centre: fine.shear_centre };
    if replace {
        s.model.replace_outline_section(n, section, outline)?;
    } else {
        s.model.add_outline_section(n, section, outline)?;
    }
    let shear = poisson.map(|nu| profile.properties(nu));
    let change = [("torsion constant", r.torsion_change()), ("shear areas", r.shear_change(poisson.unwrap_or(0.0)))];
    let mut warnings: Vec<String> = change
        .iter()
        .filter(|(_, c)| *c > SETTLED)
        .map(|(what, c)| {
            format!(
                "section `{n}`: its {what} still changed by {:.1} % from a mesh of twice the size: give a smaller `size`, they are kept as they are",
                100.0 * c
            )
        })
        .collect();
    // The stress of restrained warping dies away from a held end over √(E I_w/(G J)) (Pilkey 2002, ch. 7): within a section's own
    // size that is an end effect like any other, beyond it the beam's stress misses it. Off its shear centre any force twists.
    let held = libm::sqrt(2.0 * (1.0 + poisson.unwrap_or(0.0)) * fine.warping / fine.torsion);
    if asymmetry.is_some_and(|a| a.shear_centre != [0.0; 2]) && held > extent {
        warnings.push(format!(
            "section `{n}`: a force at its centroid twists it, and where an end is held against warping the normal stress of that is left out: it may be as large as the torsion's shear stress, so the beam stresses and safety factors there are too favourable"
        ));
    }
    Ok(json!({
        "name": n,
        "area": g.area,
        "iy": g.iy,
        "iz": g.iz,
        "iyz": asymmetry.map_or(0.0, |a| a.iyz),
        "torsion": fine.torsion,
        "warping": fine.warping,
        // Without an isotropic material there is no Poisson's ratio to give them for.
        "shear_y": shear.map(|p| p.shear_y),
        "shear_z": shear.map(|p| p.shear_z),
        "centroid": centroid,
        "shear_centre": fine.shear_centre,
        "points": points,
        "mesh": {"size": size, "elements": fine.elements, "nodes": fine.nodes},
        "convergence": {"torsion": r.torsion_change(), "shear": r.shear_change(poisson.unwrap_or(0.0))},
        "skipped": skipped,
        "warnings": warnings,
    }))
}

/// The points measured from `origin`.
fn shift(loops: &mut [Vec<[f64; 2]>], origin: [f64; 2]) {
    for q in loops.iter_mut().flatten() {
        *q = [q[0] - origin[0], q[1] - origin[1]];
    }
}

fn perimeter(loops: &[Vec<[f64; 2]>]) -> f64 {
    loops.iter().flat_map(|l| l.iter().zip(l.iter().cycle().skip(1))).map(|(a, b)| libm::hypot(b[0] - a[0], b[1] - a[1])).sum()
}

/// The loops of sketch `sketch` of the open design (the outer one first), in metres, and the
/// curves SolidCraft could not give.
fn from_sketch(s: &Session, sketch: &str, p: &Value) -> Result<(Vec<Vec<[f64; 2]>>, Vec<Value>)> {
    let design = s.design.clone().ok_or_else(|| EngineError::Params("open a design first: `sketch` names one of its sketches".into()))?;
    let all = design.sketch_curves()?;
    drawn(find_sketch(&all, sketch)?, "sketch", p)
}

/// The loops of the DXF file `dxf`, as a sketch's.
fn from_dxf(s: &Session, p: &Value) -> Result<(Vec<Vec<[f64; 2]>>, Vec<Value>)> {
    let path = super::file_param(s, p, "dxf", fieldcraft_io::roots::Access::Read)?;
    let bytes = super::file::read_file(&path, fieldcraft_geometry::MAX_DXF_BYTES)?;
    let name = std::path::Path::new(&path).file_name().map_or_else(|| path.clone(), |n| n.to_string_lossy().into_owned());
    drawn(&fieldcraft_geometry::dxf_curves(&name, &bytes)?, "drawing", p)
}

/// The loops of a sketch's or a drawing's (`what`) chosen curves, the outer one first, in metres, and what is left out.
fn drawn(sketch: &SketchCurves, what: &str, p: &Value) -> Result<(Vec<Vec<[f64; 2]>>, Vec<Value>)> {
    let curves = chosen(sketch, p)?;
    // The geometry is in millimetres, the model in metres.
    let metres = Typed::new(1.0, "mm").si(Quantity::Length).map_err(|e| EngineError::Params(e.to_string()))?;
    let tolerance = match opt::<f64>(p, "chord_tolerance")? {
        Some(t) if t > 0.0 && t.is_finite() => Some(t / metres),
        Some(_) => return Err(EngineError::param("chord_tolerance", ProblemKind::NotPositive)),
        None => None,
    };
    let mut loops = closed_loops(sketch, what, &curves, tolerance)?;
    for q in loops.iter_mut().flatten() {
        *q = q.map(|v| v * metres);
    }
    Ok((loops, sketch.skipped.iter().map(|k| json!({"curve": k.curve, "why": k.why})).collect()))
}

/// `curves` of `sketch` flattened and joined end to end into closed loops, in the sketch's own x
/// and y (mm), the one enclosing the most first.
fn closed_loops(sketch: &SketchCurves, what: &str, curves: &[&SketchCurve], tolerance: Option<f64>) -> Result<Vec<Vec<[f64; 2]>>> {
    let refuse = |why: String| Err(EngineError::Params(format!("{what} `{}` is not a section: {why}", sketch.name)));
    if curves.is_empty() {
        return refuse("it has no drawn curve".into());
    }
    if curves.len() > MAX_PROFILE_CURVES {
        return refuse(format!("it has {} curves; a profile takes at most {MAX_PROFILE_CURVES}", curves.len()));
    }
    let (x, y) = (sketch.x_axis, sketch.y_axis);
    let normal = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let local = |p: &[f64; 3]| {
        let d = [p[0] - sketch.origin[0], p[1] - sketch.origin[1], p[2] - sketch.origin[2]];
        ([dot(d, x), dot(d, y)], dot(d, normal))
    };

    // The profile's extent, from eight spans of every curve.
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    let mut off = 0.0f64;
    for c in curves {
        for p in &c.points(8)? {
            let (q, height) = local(p);
            lo = [lo[0].min(q[0]), lo[1].min(q[1])];
            hi = [hi[0].max(q[0]), hi[1].max(q[1])];
            off = off.max(height.abs());
        }
    }
    let extent = libm::hypot(hi[0] - lo[0], hi[1] - lo[1]);
    if !(extent > 0.0 && extent.is_finite()) {
        return refuse("its curves have no extent".into());
    }
    if off > JOIN * extent {
        return refuse("its curves leave the sketch plane (a 3D sketch)".into());
    }

    let tolerance = tolerance.unwrap_or(CHORD * extent);
    let join = JOIN * extent;
    let mut loops: Vec<Vec<[f64; 2]>> = Vec::new();
    let mut open: Vec<(&str, Vec<[f64; 2]>)> = Vec::new();
    let mut total = 0usize;
    for c in curves {
        // Every point again: one between the samples above may be off the plane.
        let (mut points, heights): (Vec<[f64; 2]>, Vec<f64>) = c.flattened(tolerance)?.iter().map(local).unzip();
        if heights.iter().any(|h| h.abs() > join) {
            return refuse("its curves leave the sketch plane (a 3D sketch)".into());
        }
        total += points.len();
        if total > section::MAX_POINTS {
            return refuse(format!("it takes more than {} points at this chord tolerance", section::MAX_POINTS));
        }
        if c.closed {
            points.pop();
            loops.push(points);
        } else {
            open.push((c.id.as_str(), points));
        }
    }

    // Every open curve's ends, each meeting exactly one other.
    let ends: Vec<(usize, bool, [f64; 2])> =
        open.iter().enumerate().flat_map(|(i, (_, p))| [p.first().map(|q| (i, false, *q)), p.last().map(|q| (i, true, *q))]).flatten().collect();
    let apart = |a: [f64; 2], b: [f64; 2]| libm::hypot(a[0] - b[0], a[1] - b[1]);
    let mut partner: Vec<[Option<(usize, bool)>; 2]> = vec![[None; 2]; open.len()];
    for (k, &(i, last, at)) in ends.iter().enumerate() {
        let others = || ends.iter().enumerate().filter(move |(j, _)| *j != k).map(|(_, e)| e);
        let mut met = others().filter(|e| apart(e.2, at) <= join);
        let id = open.get(i).map_or("", |o| o.0);
        match (met.next(), met.next()) {
            (Some(&(j, end, _)), None) => {
                if let Some(slot) = partner.get_mut(i).and_then(|e| e.get_mut(usize::from(last))) {
                    *slot = Some((j, end));
                }
            }
            (Some(_), Some(_)) => {
                return refuse(format!(
                    "more than two curves meet at ({:.6}, {:.6}) mm, an end of curve `{id}`; choose the section's own with `curves`",
                    at[0], at[1]
                ));
            }
            (None, _) => {
                let gap = others().map(|e| apart(e.2, at)).fold(f64::INFINITY, f64::min);
                return refuse(format!(
                    "curve `{id}` ends at ({:.6}, {:.6}) mm without meeting another; the nearest end is {gap:.6} mm away",
                    at[0], at[1]
                ));
            }
        }
    }
    let mut used = vec![false; open.len()];
    for first in 0..open.len() {
        if used.get(first).copied().unwrap_or(true) {
            continue;
        }
        let mut ring = Vec::new();
        // Walk each curve from the end it is entered at; its last point is the next one's first.
        let (mut i, mut backwards) = (first, false);
        while let (Some(seen), Some((_, points)), Some(ends)) = (used.get_mut(i).filter(|u| !**u), open.get(i), partner.get(i)) {
            *seen = true;
            let n = points.len().saturating_sub(1);
            if backwards {
                ring.extend(points.iter().rev().take(n));
            } else {
                ring.extend(points.iter().take(n));
            }
            let Some((next, end)) = ends.get(usize::from(!backwards)).copied().flatten() else { break };
            (i, backwards) = (next, end);
        }
        loops.push(ring);
    }

    let area = |l: &Vec<[f64; 2]>| {
        let o = l.first().copied().unwrap_or_default();
        let twice: f64 = l.iter().zip(l.iter().cycle().skip(1)).map(|(a, b)| (a[0] - o[0]) * (b[1] - o[1]) - (b[0] - o[0]) * (a[1] - o[1])).sum();
        0.5 * twice.abs()
    };
    let areas: Vec<f64> = loops.iter().map(area).collect();
    let outer = areas.iter().enumerate().fold(0, |best, (k, a)| if Some(a) > areas.get(best) { k } else { best });
    loops.swap(0, outer);
    Ok(loops)
}

#[cfg(test)]
mod tests {
    use fieldcraft_geometry::{Piece, SketchCurve, SketchCurves};
    use serde_json::json;

    use super::{MAX_PREVIEW_POINTS, SectionKind, closed_loops, preview};
    use crate::Session;

    fn with_beam(mut s: Session) -> Session {
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "rails", "elements": [1]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
        ]))
        .unwrap();
        s
    }

    fn outline(extra: serde_json::Value) -> serde_json::Value {
        let mut p = json!({"name": "rail", "set": "rails", "material": "Steel", "orientation": [0, 1, 0]});
        for (k, v) in extra.as_object().unwrap() {
            p[k] = v.clone();
        }
        p
    }

    #[test]
    fn a_typed_outline_becomes_a_beam_section_about_its_centroid() {
        let mut s = with_beam(Session::default());
        // A 20 × 60 bar drawn away from the origin.
        let bar = outline(json!({"outline": [[100, 50], [120, 50], [120, 110], [100, 110]]}));
        let r = s.execute("model.section.outline.create", &bar).unwrap();
        let get = |k: &str| r.pointer(k).and_then(serde_json::Value::as_f64).unwrap();
        let close = |got: f64, want: f64, tol: f64| (got - want).abs() <= tol * want.abs();
        assert!(close(get("/area"), 1200.0, 1e-12) && close(get("/iy"), 360_000.0, 1e-12) && close(get("/iz"), 40_000.0, 1e-12), "{r}");
        assert!(close(get("/centroid/0"), 110.0, 1e-12) && close(get("/centroid/1"), 80.0, 1e-12), "{r}");
        let exact = fieldcraft_model::BeamProfile::Rectangle { width: 20.0, height: 60.0 }.properties(0.3);
        assert!(close(get("/torsion"), exact.torsion, 1e-3), "{r}");
        // The exact flexure's 6/5 and, along the short side, more for ν = 0.3.
        assert!(close(get("/shear_z"), 1000.0, 1e-3) && get("/shear_y") < 0.99 * 1000.0, "{r}");
        assert_eq!(r["units"]["area"], "mm²", "{r}");
        assert_eq!(r["warnings"], json!([]), "{r}");
        let coarse = outline(json!({"name": "coarse", "outline": [[0, 0], [20, 0], [20, 60], [0, 60]], "size": 20}));
        let coarse = s.execute("model.section.outline.create", &coarse).unwrap();
        assert!(coarse["warnings"][0].as_str().is_some_and(|w| w.contains("torsion constant") && w.contains("smaller `size`")), "{coarse}");
        // The mesh of a symmetric section is not symmetric: that does not make the section asymmetric, which the decks would refuse.
        let i = json!([[0, 0], [60, 0], [60, 8], [33, 8], [33, 92], [60, 92], [60, 100], [0, 100], [0, 92], [27, 92], [27, 8], [0, 8]]);
        s.execute("model.section.outline.create", &outline(json!({"name": "i", "outline": i}))).unwrap();
        for name in ["rail", "i"] {
            let SectionKind::Beam { profile, .. } = s.model.section(name).unwrap().kind else { panic!("a beam") };
            assert!(!profile.is_asymmetric(), "{name}: {profile:?}");
        }
        let kept = s.model.section_outline("rail").unwrap();
        assert!(kept.loops[0].iter().all(|p| close(p[0].abs(), 0.01, 1e-9) && close(p[1].abs(), 0.03, 1e-9)), "{kept:?}");

        // Far from the origin it is the same section.
        let far = outline(json!({"name": "far", "outline": [[1e7, 0], [10_000_070.0, 0], [10_000_070.0, 60], [1e7, 60]]}));
        let far = s.execute("model.section.outline.create", &far).unwrap();
        assert!(close(far["centroid"][0].as_f64().unwrap(), 10_000_035.0, 1e-12), "{far}");

        assert!(s.execute("model.section.outline.create", &bar).unwrap_err().to_string().contains("already exists"));
        s.execute("model.section.outline.edit", &outline(json!({"outline": [[0, 0], [30, 0], [30, 30], [0, 30]], "beam_theory": "euler_bernoulli"})))
            .unwrap();
        assert!(!s.model.section("rail").unwrap().formulation.beam_theory.is_timoshenko());
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.section_outline("rail").unwrap().loops[0].len(), 4);
        assert!(s.model.section("rail").unwrap().formulation.beam_theory.is_timoshenko());
    }

    #[test]
    fn what_is_not_an_outline_is_refused_and_changes_nothing() {
        let mut s = with_beam(Session::default());
        for (params, says) in [
            (json!({}), "outline"),
            (json!({"sketch": "A"}), "open a design"),
            (json!({"sketch": "A", "outline": [[0, 0], [1, 0], [0, 1]]}), "give one of"),
            (json!({"outline": [[0, 0], [1, 0], [0, 1]], "curves": ["l1"]}), "for a `sketch`"),
        ] {
            let e = s.execute("model.section.outline.create", &outline(params)).unwrap_err().to_string();
            assert!(e.contains(says), "{e}");
        }
        assert!(s.model.sections().is_empty());
    }

    /// A cantilever of an unequal angle, a channel and a tee under a force at its end's centroid: it bends by the inverse of the second moments'
    /// matrix, P L³/(3 E), and twists by the force's torque about the shear centre, T L/(G J), which also moves the centroid.
    #[test]
    fn asymmetric_outlines_bend_sideways_and_twist_by_their_closed_forms() {
        let (length, young, poisson) = (1000.0f64, 210_000.0f64, 0.3f64);
        // Only the channel's warping reaches beyond its own size: an angle's and a tee's walls meet in one point.
        for (points, warps) in [
            (json!([[0, 0], [50, 0], [50, 5], [5, 5], [5, 80], [0, 80]]), false),
            (json!([[0, 0], [50, 0], [50, 6], [6, 6], [6, 94], [50, 94], [50, 100], [0, 100]]), true),
            (json!([[-25, 0], [25, 0], [25, 5], [3, 5], [3, 60], [-3, 60], [-3, 5], [-25, 5]]), false),
        ] {
            let mut s = with_beam(Session::default());
            let made = s.execute("model.section.outline.create", &outline(json!({"outline": points, "beam_theory": "euler_bernoulli"}))).unwrap();
            let (fy, fz) = (100.0, -200.0);
            let replies = s
                .run_script(&json!([
                    {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
                    {"command": "model.set.create", "params": {"name": "tip", "nodes": [2]}},
                    {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
                    {"command": "model.load.create", "params": {"name": "force", "type": "force", "target": {"set": "tip"}, "vector": [0, fy, fz], "distribution": "per_node"}},
                    {"command": "model.step.create", "params": {"name": "Tip", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["force"]}},
                    {"command": "solve.static", "params": {"step": "Tip"}},
                    {"command": "solve.probe", "params": {"step": "Tip", "nodes": [2]}},
                ]))
                .unwrap();
            let number = |v: &serde_json::Value, pointer: &str| v.pointer(pointer).and_then(serde_json::Value::as_f64).unwrap();
            let [iy, iz, iyz, j, ys, zs] = ["/iy", "/iz", "/iyz", "/torsion", "/shear_centre/0", "/shear_centre/1"].map(|k| number(&made, k));
            let bend = length.powi(3) / (3.0 * young * (iy * iz - iyz * iyz));
            let twist = (zs * fy - ys * fz) * length / (young / (2.0 * (1.0 + poisson)) * j);
            let want = [twist, bend * (iy * fy - iyz * fz) + twist * zs, bend * (iz * fz - iyz * fy) - twist * ys];
            let probe = replies.last().unwrap();
            let got = ["rotation/0", "displacement/1", "displacement/2"].map(|k| number(probe, &format!("/nodes/0/{k}")));
            // The shear centre of a symmetric shape is taken to be on its axis, which its solution is on but for its error.
            for (g, w) in got.iter().zip(want) {
                assert!((g - w).abs() < 1e-3 * w.abs(), "{made}: {got:?} vs {want:?}");
            }
            assert!(s.model.section_outline("rail").is_some());
            let warned = made["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("warping"));
            assert_eq!(warned, warps, "{made}");
        }
    }

    #[test]
    fn a_skew_outlines_shear_is_coupled() {
        let mut s = with_beam(Session::default());
        // A parallelogram on its principal axes: its shear centre is its centroid, and only its shear is coupled.
        let skew = |turn: f64| {
            vec![
                [[27.0, 10.0], [-13.0, 10.0], [-27.0, -10.0], [13.0, -10.0]]
                    .into_iter()
                    .map(|[y, z]: [f64; 2]| [turn.cos() * y - turn.sin() * z, turn.sin() * y + turn.cos() * z])
                    .collect::<Vec<_>>(),
            ]
        };
        let turn = fieldcraft_model::outline::polygon_moments(&skew(0.0)).unwrap().turn();
        s.execute("model.section.outline.create", &outline(json!({"outline": skew(-turn)[0]}))).unwrap();
        let SectionKind::Beam { profile, .. } = s.model.section("rail").unwrap().kind else { panic!("a beam") };
        let coupled = profile.properties(0.3);
        let a = coupled.asymmetry.unwrap();
        assert!(a.iyz == 0.0 && a.shear_centre == [0.0; 2], "{a:?}");
        // 6 % of the two flexibilities' mean in a separate solution (numpy, a structured mesh of the parallelogram).
        let share = a.shear_yz.abs() * (coupled.shear_y * coupled.shear_z).sqrt() / coupled.area;
        assert!((share - 0.0615).abs() < 1e-3, "{share}");
    }

    #[test]
    fn a_preview_shows_what_create_makes_and_keeps_nothing() {
        let close = |got: f64, want: f64, tol: f64| (got - want).abs() <= tol * want.abs();
        let mut s = with_beam(Session::default());
        // A channel: its shear centre is off its centroid, outside the web.
        let channel = json!([[100, 0], [150, 0], [150, 5], [105, 5], [105, 95], [150, 95], [150, 100], [100, 100]]);
        let before = (s.revision(), s.journal.len(), s.undo_depth());
        let seen = preview(&s, &json!({"outline": channel})).unwrap();
        assert_eq!((s.revision(), s.journal.len(), s.undo_depth()), before, "the preview leaves no trace");
        let made = s.execute("model.section.outline.create", &outline(json!({"outline": channel}))).unwrap();
        assert_eq!(seen["points"], made["points"]);
        // To rounding: the moments are taken before and after the shift to the centroid.
        for (a, b) in [(&seen["area"], &made["area"]), (&seen["iy"], &made["iy"]), (&seen["iz"], &made["iz"]), (&seen["size"], &made["mesh"]["size"])]
        {
            assert!(close(a.as_f64().unwrap(), b.as_f64().unwrap(), 1e-9), "{seen} {made}");
        }
        assert!(close(seen["centroid"][0].as_f64().unwrap(), made["centroid"][0].as_f64().unwrap(), 1e-9), "{seen} {made}");
        let at = |v: &serde_json::Value, k: usize| v["shear_centre"][k].as_f64().unwrap();
        assert!(at(&made, 0) < -15.0, "{made}");
        assert!((0..2).all(|k| (at(&seen, k) - at(&made, k)).abs() < 1.0), "{seen} {made}");
        assert!(close(seen["width"].as_f64().unwrap(), 50.0, 1e-9) && close(seen["height"].as_f64().unwrap(), 100.0, 1e-9), "{seen}");
        // About the centroid, in the display units.
        let left = seen["loops"][0].as_array().unwrap().iter().map(|p| p[0].as_f64().unwrap()).fold(f64::INFINITY, f64::min);
        assert!(close(left, 100.0 - seen["centroid"][0].as_f64().unwrap(), 1e-9), "{seen}");
        // The command replies the same.
        assert_eq!(s.execute("model.section.outline.preview", &json!({"outline": channel})).unwrap()["loops"], seen["loops"]);
    }

    #[test]
    fn a_preview_refuses_the_shape_create_refuses_and_bounds_its_solve() {
        let s = Session::default();
        for (params, says) in [
            (json!({}), "give either the section's `outline`"),
            (json!({"outline": [[0, 0], [1, 0]]}), "at least 3"),
            (json!({"outline": [[0, 0], [10, 10], [10, 0], [0, 10]]}), "cross"),
            (json!({"outline": [[0, 0], [10, 0], [10, 10]], "sketch": "Bar"}), "give one of"),
            (json!({"sketch": "Bar"}), "open a design"),
        ] {
            let e = preview(&s, &params).unwrap_err().to_string();
            assert!(e.contains(says), "{params}: {e}");
        }
        // However fine the size asked for, the preview's own mesh is coarse.
        let fine = preview(&s, &json!({"outline": [[0, 0], [20, 0], [20, 60], [0, 60]], "size": 1e-4})).unwrap();
        assert!(fine["shear_centre"][0].as_f64().is_some_and(|y| y.abs() < 1e-3) && fine["note"].is_null(), "{fine}");
        let round: Vec<[f64; 2]> = (0..=MAX_PREVIEW_POINTS)
            .map(|k| std::f64::consts::TAU * k as f64 / (MAX_PREVIEW_POINTS + 1) as f64)
            .map(|a| [50.0 * a.cos(), 50.0 * a.sin()])
            .collect();
        let many = preview(&s, &json!({"outline": round})).unwrap();
        assert!(many["shear_centre"].is_null() && many["note"].as_str().is_some_and(|n| n.contains("when the section is made")), "{many}");
        assert!(many["area"].as_f64().is_some_and(|a| (a - std::f64::consts::PI * 2500.0).abs() < 1.0));
    }

    fn design(commands: serde_json::Value) -> (crate::tests::TempDir, Session) {
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, with_beam(s))
    }

    #[test]
    fn a_closed_sketch_becomes_a_section_with_its_inner_loops_as_holes() {
        // A 40 × 80 bar on a vertical plane, drawn as two open chains, with a 20 mm bore.
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Bar"}},
            {"command": "sketch.circle.center", "params": {"center": [20, 40], "radius": 10}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [40, 0], [40, 80]]}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [0, 80], [40, 80]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = s.execute("model.section.outline.create", &outline(json!({"sketch": "Bar"}))).unwrap();
        let area = 3200.0 - std::f64::consts::PI * 100.0;
        assert!((r["area"].as_f64().unwrap() - area).abs() < 1e-3 * area, "{r}");
        assert!(r["iy"].as_f64().unwrap() > r["iz"].as_f64().unwrap(), "the sketch's y is the height: {r}");
        let kept = &s.model.section_outline("rail").unwrap().loops;
        assert!(kept.len() == 2 && kept[0].len() == 4 && kept[1].len() > 50, "{kept:?}");
    }

    #[test]
    fn a_curve_off_the_sketch_plane_between_samples_is_refused() {
        let points =
            |up: f64| vec![[0.0, 0.0, 0.0], [1.0, 0.0, up], [2.0, 0.0, 0.0], [40.0, 0.0, 0.0], [40.0, 80.0, 0.0], [0.0, 80.0, 0.0], [0.0, 0.0, 0.0]];
        let sketch = |up: f64| SketchCurves {
            sketch: 1,
            name: "Wire".into(),
            origin: [0.0; 3],
            x_axis: [1.0, 0.0, 0.0],
            y_axis: [0.0, 1.0, 0.0],
            curves: vec![SketchCurve {
                id: "w1".into(),
                three_d: true,
                exact: false,
                closed: true,
                length: 238.0 + 2.0 * up.hypot(1.0),
                pieces: vec![Piece::Polyline { points: points(up) }],
            }],
            skipped: Vec::new(),
        };
        let loops = |s: &SketchCurves| closed_loops(s, "sketch", &s.curves.iter().collect::<Vec<_>>(), None);
        assert_eq!(loops(&sketch(0.0)).unwrap()[0].len(), 6);
        assert!(loops(&sketch(1.0)).unwrap_err().to_string().contains("leave the sketch plane"));
    }

    /// A DXF, in inches, of a 2 × 4 box: its outline a closed polyline, its hole four lines; `gap` opens the hole.
    fn box_dxf(gap: f64) -> String {
        let mut lines: Vec<String> =
            ["0", "SECTION", "2", "HEADER", "9", "$INSUNITS", "70", "1", "0", "ENDSEC", "0", "SECTION", "2", "ENTITIES"].map(String::from).to_vec();
        lines.extend(["0", "LWPOLYLINE", "8", "0", "90", "4", "70", "1"].map(String::from));
        for (x, y) in [(0.0, 0.0), (2.0, 0.0), (2.0, 4.0), (0.0, 4.0)] {
            lines.extend(["10".to_string(), x.to_string(), "20".to_string(), y.to_string()]);
        }
        let inner = [(0.25, 0.25), (1.75, 0.25), (1.75, 3.75), (0.25, 3.75)];
        for (k, (a, b)) in inner.iter().zip(inner.iter().cycle().skip(1)).enumerate() {
            let end = if k == 3 { b.1 + gap } else { b.1 };
            lines.extend(["0", "LINE", "8", "0"].map(String::from));
            for (code, v) in [("10", a.0), ("20", a.1), ("11", b.0), ("21", end)] {
                lines.extend([code.to_string(), v.to_string()]);
            }
        }
        lines.extend(["0", "ENDSEC", "0", "EOF"].map(String::from));
        lines.join("\n") + "\n"
    }

    #[test]
    fn a_dxf_drawing_becomes_a_section_with_its_inner_loops_as_holes() {
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("box.dxf");
        std::fs::write(&path, box_dxf(0.0)).unwrap();
        let mut s = with_beam(Session::default());
        let drawn = json!({"dxf": path.to_string_lossy()});
        let seen = preview(&s, &drawn).unwrap();
        let r = s.execute("model.section.outline.create", &outline(drawn.clone())).unwrap();
        // The file's inches, shown in millimetres: 2 × 4 less 1.5 × 3.5.
        let close = |v: &serde_json::Value, want: f64| (v.as_f64().unwrap() - want).abs() < 1e-9 * want;
        let area = (8.0 - 5.25) * 645.16;
        assert!(close(&r["area"], area) && close(&seen["area"], area), "{r}");
        assert!(close(&r["centroid"][0], 25.4) && close(&r["centroid"][1], 50.8), "{r}");
        assert_eq!(s.model.section_outline("rail").unwrap().loops.len(), 2);

        let refused = |p: serde_json::Value| preview(&s, &p).unwrap_err().to_string();
        let both = refused(json!({"dxf": path.to_string_lossy(), "sketch": "Bar"}));
        assert!(both.contains("give one of"), "{both}");
        let holes = refused(json!({"dxf": path.to_string_lossy(), "holes": [[[0, 0], [1, 0], [0, 1]]]}));
        assert!(holes.contains("its holes"), "{holes}");
        std::fs::write(&path, box_dxf(0.1)).unwrap();
        let open = refused(drawn);
        assert!(open.contains("drawing `box.dxf` is not a section") && open.contains("without meeting another"), "{open}");
        assert!(preview(&s, &json!({"dxf": dir.path().join("none.dxf").to_string_lossy()})).is_err());
    }

    /// The form's quiet preview reads only where the session may.
    #[test]
    fn a_preview_reads_no_drawing_outside_the_sessions_folder() {
        let (inside, outside) = (crate::tests::TempDir::new(), crate::tests::TempDir::new());
        let path = outside.path().join("box.dxf");
        std::fs::write(&path, box_dxf(0.0)).unwrap();
        let mut s = Session::default();
        let drawn = json!({"dxf": path.to_string_lossy()});
        assert!(preview(&s, &drawn).is_ok());
        s.file_access = fieldcraft_io::roots::Roots::new(Some(inside.path()), None).unwrap();
        assert!(preview(&s, &drawn).is_err());
    }

    #[test]
    fn a_sketch_with_a_gap_or_a_branch_is_refused_by_name() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Gap"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [40, 0], [40, 80], [0, 80], [0, 1]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Branch"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [40, 0], [40, 80]], "closed": true}},
            {"command": "sketch.line", "params": {"points": [[40, 80], [60, 90]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        for (sketch, says) in [("Gap", "without meeting another; the nearest end is 1.000000 mm"), ("Branch", "meet"), ("None", "no sketch")] {
            let e = s.execute("model.section.outline.create", &outline(json!({"sketch": sketch}))).unwrap_err().to_string();
            assert!(e.contains(says), "{sketch}: {e}");
        }
    }
}
